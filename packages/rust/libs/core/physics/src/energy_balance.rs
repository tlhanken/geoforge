//! Energy balance by latitude (Budyko–Sellers) on the body's own radiative properties.
//!
//! Absorbed starlight by latitude balances outgoing longwave from the gray atmosphere
//! ([`Greenhouse`]) and poleward heat transport, carried by the ocean where there is one and by
//! the air in proportion to its mass. On a turning wet world the transport is the diffusion of
//! the air's warmth and of the heat hidden in its vapour (the moist energy balance of Flannery
//! 1984 and Hwang & Frierson 2010): the vapour evens out the tropics and carries heat to the
//! poles, and its clouds turn away more of a low sun's light. Dry and locked worlds take
//! `C·(T − T̄)`. Frost brightens cold ground:
//! water ice and snow on wet worlds, seasonal CO₂ frost under thin CO₂ air (Mars). Heat transport and the damping of seasons grow with the mass of
//! the air column, so thick atmospheres (Venus, Titan) are nearly uniform and thin ones (Mars)
//! have strong gradients and large seasons. Transport also weakens as a world spins faster
//! (smaller eddies carry heat less far: the equator-to-pole contrast grows with rotation
//! rate, Kaspi & Showman 2015), as C ∝ (day / Earth's day)^(2/3), within a factor of four.
//!
//! The same balance gives the CO₂ thermostat its measure: the weathering temperature
//! ([`Radiation::weathering_temperature_c`]).

use crate::radiation::{Greenhouse, balance_temperature_c, open_albedo};
use geoforge_body::BodyContext;
use geoforge_body::Species;
use geoforge_body::derived::{daily_insolation, insolation_by_latitude};
use std::f64::consts::PI;

/// Earth's radiative damping, W/m²/K: converts the user's greenhouse offset to W/m².
const EARTH_OLR_SLOPE: f64 = 2.09;
/// How much an ocean damps the seasons of the whole air mass, interiors included; fitted so
/// Earth's continental interiors get 0.10 °C per W/m² of peak-to-peak insolation.
const OCEAN_MODERATION: f64 = 0.42;
/// Share of Earth's poleward heat transport carried by the ocean, which does not depend on
/// the air's pressure; the rest scales with the air column.
const OCEAN_TRANSPORT_SHARE: f64 = 0.4;
/// Sunlight Earth absorbs, W/m², and how transport by dry air grows with what a world absorbs:
/// less sunlight drives weaker winds, and temperature contrasts grow relative to it (Golitsyn
/// 1970's similarity theory, by which Titan's equator is 2–3 K warmer than its poles).
const EARTH_ABSORBS_W_M2: f64 = 240.0;
const TRANSPORT_BY_SUNLIGHT: f64 = 7.0 / 16.0;
/// Extra albedo of frost-covered ground, and of it under the bright clouds of a turning wet
/// world's poles (which with them reflect 0.68, as Antarctica does from space).
const FROST_ALBEDO: f64 = 0.32;
const CLOUDED_FROST_ALBEDO: f64 = 0.26;
/// Mean temperature over which frost comes in, K (the tanh's scale).
const FROST_WIDTH_K: f64 = 10.0;
/// Annual mean temperature at which half the ground is frosted, °C.
const WATER_FROST_C: f64 = -8.0;
const CO2_FROST_C: f64 = -75.0;
/// Earth's heat transport coefficient C, W/m²/K (the climate layer's default).
pub const EARTH_HEAT_TRANSPORT: f64 = 3.2;
/// Earth's sidereal day, hours: the reference for transport by spin.
const EARTH_DAY_H: f64 = 23.934;
/// Silicate weathering speeds up e-fold per this many kelvin (Walker et al. 1981's
/// temperature dependence, as used by Abbot et al. 2012).
pub const WEATHERING_E_FOLD_K: f64 = 13.7;

#[derive(Debug, Clone, Copy)]
pub struct Radiation {
    greenhouse: Greenhouse,
    open_albedo: f64,
    /// Annual mean temperature where frost covers half the ground, if any can form.
    frost_c: Option<f64>,
    frost_albedo: f64,
    /// Poleward heat transport coefficient C, W/m²/K, before the effect of spin.
    transport: f64,
    /// Transport multiplier from spin: 1 for Earth's day, less for faster spinners.
    spin: f64,
    /// Outgoing longwave removed by the user's greenhouse offset, W/m².
    olr_offset: f64,
    flux: f64,
    obliquity: f64,
    eccentricity: f64,
    /// Seasonal range, °C per W/m² of peak-to-peak insolation.
    seasonal_gain: f64,
    /// Heat in the air's vapour over its warmth, K per bar of vapour pressure: none where
    /// there is no water.
    vapour_k: f64,
    /// Mean over the sunlight of each latitude's share of it (see [`Self::low_sun_clouds`]).
    sun_evenness: f64,
    /// Radiative balance without ice or transport: the solver's starting point.
    start_c: f64,
}

impl Radiation {
    /// `heat_transport` is Earth's coefficient (scaled here with air mass);
    /// `greenhouse_offset_c` adds (or removes) warming on top of the atmosphere's own.
    #[must_use]
    pub fn for_body(body: &BodyContext, heat_transport: f64, greenhouse_offset_c: f64) -> Self {
        let air = &body.interior;
        let greenhouse = Greenhouse::of(body);
        let pressure = air.surface_pressure_bar();
        let start_c = balance_temperature_c(body);
        let wet = air.has_surface_liquid_water();
        let open_albedo = open_albedo(air);
        let damping = greenhouse.olr_slope(start_c).max(0.05);
        let impedance = seasonal_impedance(damping, column_heat_j_m2_k(pressure, body.gravity_m_s2()), body.irradiance.year_days);
        let moderation = if wet { OCEAN_MODERATION } else { 1.0 };
        let absorbed = 0.25 * body.irradiance.flux_w_m2 * (1.0 - open_albedo);
        let share = |l: f64| insolation_by_latitude(1.0, l, body.irradiance.obliquity_deg, body.irradiance.eccentricity).annual_w_m2 / 0.25;
        let bands = || (0..36).map(|i| -87.5 + 5.0 * f64::from(i)).map(|l| (l.to_radians().cos(), share(l)));
        let sun_evenness = if wet { bands().map(|(w, s)| w * s * s).sum::<f64>() / bands().map(|(w, s)| w * s).sum::<f64>() } else { 1.0 };
        let driven = if wet { 1.0 } else { (absorbed / EARTH_ABSORBS_W_M2).powf(TRANSPORT_BY_SUNLIGHT) };
        Self {
            greenhouse,
            open_albedo,
            frost_c: if wet {
                Some(WATER_FROST_C)
            } else if air.partial_pressure_bar(Species::CarbonDioxide) > 0.5 * pressure && pressure < 0.1 {
                Some(CO2_FROST_C)
            } else {
                None
            },
            frost_albedo: if wet && !body.is_tidally_locked() { CLOUDED_FROST_ALBEDO } else { FROST_ALBEDO },
            transport: heat_transport * (if wet { OCEAN_TRANSPORT_SHARE } else { 0.0 } + driven * (1.0 - OCEAN_TRANSPORT_SHARE) * (pressure / 1.013).sqrt()),
            spin: (body.exterior.rotation_h.abs().max(0.1) / EARTH_DAY_H).powf(2.0 / 3.0).clamp(0.25, 4.0),
            olr_offset: EARTH_OLR_SLOPE * greenhouse_offset_c,
            flux: body.irradiance.flux_w_m2,
            obliquity: body.irradiance.obliquity_deg,
            eccentricity: body.irradiance.eccentricity,
            seasonal_gain: (1.0 - open_albedo) * moderation / impedance,
            vapour_k: if wet { LATENT_K / pressure.max(1e-3) } else { 0.0 },
            sun_evenness,
            start_c,
        }
    }

    /// Bond albedo at surface temperature `t` (°C).
    #[must_use]
    pub fn albedo(&self, t: f64) -> f64 {
        self.albedo_over(t, FROST_WIDTH_K)
    }

    /// Bond albedo at `t` (°C) with frost coming in over `width` K.
    fn albedo_over(&self, t: f64, width: f64) -> f64 {
        let frost = self.frost_c.map_or(0.0, |f| 0.5 * self.frost_albedo * (1.0 - ((t - f) / width).tanh()));
        self.open_albedo + frost
    }

    fn olr(&self, t: f64) -> f64 {
        self.greenhouse.olr_w_m2(t) - self.olr_offset
    }

    /// Zonal sea-level mean temperatures (°C) at the given latitudes, and their global mean.
    #[must_use]
    pub fn zonal_temperature(&self, lats_deg: &[f64]) -> (Vec<f64>, f64) {
        self.zonal_balance(lats_deg, &[], 1e-4)
    }

    /// [`Self::zonal_temperature`] with `brought` W/m² of heat carried to each latitude (or away
    /// from it) by an ocean's overturning, on a wet, turning world.
    #[must_use]
    pub fn zonal_temperature_with(&self, lats_deg: &[f64], brought: &[f64]) -> (Vec<f64>, f64) {
        self.zonal_balance(lats_deg, brought, 1e-4)
    }

    fn zonal_balance(&self, lats_deg: &[f64], brought: &[f64], tolerance: f64) -> (Vec<f64>, f64) {
        let s: Vec<f64> = lats_deg.iter().map(|&l| insolation_by_latitude(self.flux, l, self.obliquity, self.eccentricity).annual_w_m2).collect();
        let c = self.transport * self.spin;
        if self.vapour_k > 0.0 && lats_deg.len() > 2 { self.moist_balance(lats_deg, &s, brought, c, tolerance) } else { self.balance(lats_deg, &s, &vec![0.0; lats_deg.len()], c, tolerance) }
    }

    /// How much more of the sunlight at a latitude the clouds of a wet, turning world reflect
    /// than the mean, for the sun standing lower there. The world as a whole reflects no more.
    #[must_use]
    pub fn low_sun_clouds(&self, lat_deg: f64) -> f64 {
        if self.vapour_k > 0.0 { LOW_SUN_CLOUDS * (self.sun_evenness - self.sun_share(lat_deg)) } else { 0.0 }
    }

    /// The year's sunlight at a latitude over the globe's mean.
    fn sun_share(&self, lat_deg: f64) -> f64 {
        insolation_by_latitude(self.flux, lat_deg, self.obliquity, self.eccentricity).annual_w_m2 / (0.25 * self.flux)
    }

    /// Energy balance of a wet, turning world by evenly spaced bands under sunlight `s`: what
    /// flows between two bands follows the difference of their air's warmth and vapour.
    fn moist_balance(&self, lats_deg: &[f64], s: &[f64], brought: &[f64], c: f64, tolerance: f64) -> (Vec<f64>, f64) {
        let n = lats_deg.len();
        let width = self.frost_width(c);
        let w: Vec<f64> = lats_deg.iter().map(|l| l.to_radians().cos().max(1e-3)).collect();
        let wsum: f64 = w.iter().sum();
        let between: Vec<f64> = lats_deg.windows(2).map(|p| DIFFUSED * c * (0.5 * (p[0] + p[1])).to_radians().cos() / (p[1] - p[0]).to_radians().powi(2)).collect();
        let clouds: Vec<f64> = lats_deg.iter().map(|&l| self.low_sun_clouds(l)).collect();
        let mut t: Vec<f64> = lats_deg.iter().map(|l| self.start_c + 40.0 * (1.0 / 3.0 - l.to_radians().sin().powi(2))).collect();
        for _ in 0..400 {
            let (warmth, grows): (Vec<f64>, Vec<f64>) = t.iter().map(|&ti| (vapour_bar(ti), ti)).map(|((e, de), ti)| (ti + self.vapour_k * e, 1.0 + self.vapour_k * de)).unzip();
            let (mut down, mut up) = (vec![0.0; n], vec![0.0; n]);
            let mut mid: Vec<f64> = t.iter().map(|&ti| self.greenhouse.olr_slope(ti).max(0.05)).collect();
            let mut net: Vec<f64> = (0..n).map(|i| s[i] * (1.0 - self.albedo_over(t[i], width) - clouds[i]) + brought.get(i).unwrap_or(&0.0) - self.olr(t[i])).collect();
            for (i, k) in between.iter().enumerate() {
                let flow = k * (warmth[i + 1] - warmth[i]);
                net[i] += flow / w[i];
                net[i + 1] -= flow / w[i + 1];
                mid[i] += k * grows[i] / w[i];
                up[i] = -k * grows[i + 1] / w[i];
                mid[i + 1] += k * grows[i + 1] / w[i + 1];
                down[i + 1] = -k * grows[i] / w[i + 1];
            }
            let worst = t.iter_mut().zip(tridiagonal(&down, &mid, &up, &net)).fold(0.0f64, |worst, (ti, step)| {
                let step = (0.7 * step).clamp(-8.0, 8.0);
                *ti += step;
                worst.max(step.abs())
            });
            if worst < tolerance {
                break;
            }
        }
        let mean = t.iter().zip(&w).map(|(a, b)| a * b).sum::<f64>() / wsum;
        (t, mean)
    }

    /// Range of mean temperature over which frost comes in, K, for transport `c`. It is
    /// [`FROST_WIDTH_K`] where transport is Earth's. Where spin weakens it the frost's feedback
    /// could outrun the damping, and the annual-mean balance would jump from open ground to ice
    /// between one band and the next (the small-ice-cap instability of such models); the seasons
    /// it leaves out smear a real ice edge over ~10° of latitude. So the range widens as the
    /// square of how much the damping (radiation plus transport, at the frost point) has
    /// weakened against Earth's, which keeps a fast spinner's ice edge as far from running away
    /// as Earth's is.
    fn frost_width(&self, c: f64) -> f64 {
        self.frost_c.map_or(FROST_WIDTH_K, |f| {
            let b = self.greenhouse.olr_slope(f).max(0.05);
            FROST_WIDTH_K * ((b + self.transport) / (b + c)).max(1.0).powi(2)
        })
    }

    /// Temperatures (°C) of a tidally locked world by "substellar latitude": 90° under the
    /// star, 0 on the terminator, −90° opposite (Koll & Abbot's tidally locked coordinates),
    /// and the global mean. Sunlight is the star's flux times the sine of that latitude by
    /// day, nothing by night; the same heat transport spreads it. On a wet world the rising
    /// air under the star builds a thick cloud deck that reflects much of the light and keeps
    /// the day side from running away (Yang, Cowan & Abbot 2013): up to 0.35 more albedo
    /// straight under the star, over water warmer than 30 °C (none below freezing).
    #[must_use]
    pub fn substellar_temperature(&self, lats_deg: &[f64]) -> (Vec<f64>, f64) {
        self.substellar_balance(lats_deg, 1e-4)
    }

    fn substellar_balance(&self, lats_deg: &[f64], tolerance: f64) -> (Vec<f64>, f64) {
        let s: Vec<f64> = lats_deg.iter().map(|&l| self.flux * l.to_radians().sin().max(0.0)).collect();
        let deck = if self.frost_c == Some(WATER_FROST_C) { SUBSTELLAR_CLOUDS } else { 0.0 };
        let clouds: Vec<f64> = lats_deg.iter().map(|&l| deck * l.to_radians().sin().max(0.0)).collect();
        // Day–night contrasts are what the whole circulation works on, with little rotation
        // to hold them apart: heat moves more readily than from equator to pole.
        self.balance(lats_deg, &s, &clouds, self.transport * LOCKED_TRANSPORT, tolerance)
    }

    /// The weathering temperature, °C: the temperature of a uniform world that would weather
    /// rock as fast as this one. Weathering speeds up e-fold per 13.7 K and stops under ice
    /// (below 0 °C), so it is set by the warm, unfrozen ground: Earth's tropics, a locked
    /// world's day side (Edson et al. 2012; Kite et al. 2011), a fast spinner's narrow warm
    /// belt. A world frozen over counts as −75 °C.
    #[must_use]
    pub fn weathering_temperature_c(&self, locked: bool) -> f64 {
        // Five-degree bands, solved to a hundredth of a degree: the thermostat calls this often.
        // Ten-degree bands are too coarse near the ice-albedo tipping point, where they hold
        // partly frozen states that finer bands (and the climate layer) collapse to snowball.
        let lats: Vec<f64> = (0..36).map(|i| -87.5 + 5.0 * f64::from(i)).collect();
        let (t, _) = if locked { self.substellar_balance(&lats, 0.01) } else { self.zonal_balance(&lats, &[], 0.01) };
        let area: f64 = lats.iter().map(|l| l.to_radians().cos()).sum();
        let rate: f64 = lats.iter().zip(&t).filter(|&(_, &ti)| ti > 0.0).map(|(l, &ti)| l.to_radians().cos() * ((ti - 15.0) / WEATHERING_E_FOLD_K).exp()).sum::<f64>() / area;
        15.0 + WEATHERING_E_FOLD_K * rate.max(1e-3).ln()
    }

    /// Energy balance by band: sunlight `s`, extra albedo `clouds`.
    fn balance(&self, lats_deg: &[f64], s: &[f64], clouds: &[f64], c: f64, tolerance: f64) -> (Vec<f64>, f64) {
        let width = self.frost_width(c);
        let w: Vec<f64> = lats_deg.iter().map(|l| l.to_radians().cos()).collect();
        let wsum: f64 = w.iter().sum();
        let mut t = vec![self.start_c; lats_deg.len()];
        let mut mean = self.start_c;
        for _ in 0..400 {
            mean = t.iter().zip(&w).map(|(a, b)| a * b).sum::<f64>() / wsum;
            // Newton step on absorbed − emitted − exported, damped by half.
            let mut worst: f64 = 0.0;
            for ((ti, &si), &ci) in t.iter_mut().zip(s).zip(clouds) {
                // Deep convective cloud needs warm water under it: none below 0 °C, full by 30.
                let deck = ci * (*ti / 30.0).clamp(0.0, 1.0);
                let net = si * (1.0 - self.albedo_over(*ti, width) - deck) - self.olr(*ti) - c * (*ti - mean);
                let step = 0.5 * net / (self.greenhouse.olr_slope(*ti).max(0.05) + c);
                *ti += step;
                worst = worst.max(step.abs());
            }
            if worst < tolerance {
                break;
            }
        }
        (t, mean)
    }

    /// Daily-mean sunlight at a latitude, W/m², at solar longitude `ls` (radians after the
    /// northern spring equinox).
    #[must_use]
    pub fn daily_sunlight(&self, lat_deg: f64, ls: f64) -> f64 {
        let lat = lat_deg.to_radians().clamp(-PI / 2.0 + 1e-6, PI / 2.0 - 1e-6);
        daily_insolation(at_distance(self.flux, self.eccentricity, ls), lat, (self.obliquity.to_radians().sin() * ls.sin()).asin())
    }

    /// How much more longwave the world sends out per degree, W/m²/K.
    #[must_use]
    pub fn damping_w_m2_k(&self) -> f64 {
        self.greenhouse.olr_slope(self.start_c).max(0.05)
    }

    /// Signed seasonal range at a latitude, °C: positive when the warm season is northern
    /// summer. Land in the continental interior gets all of it, the sea about an eighth.
    #[must_use]
    pub fn seasonal_range(&self, lat_deg: f64) -> f64 {
        seasonal_swing(self.flux, lat_deg, self.obliquity, self.eccentricity) * self.seasonal_gain
    }
}

/// Diffusion of the air's warmth and vapour between latitudes, as a share of `C`.
const DIFFUSED: f64 = 0.092;
/// Heat hidden in the vapour of air at 80% humidity over what warms it by a kelvin, times its
/// pressure over water's vapour pressure, K: 0.8 · 0.622 · L/cₚ.
const LATENT_K: f64 = 0.8 * 0.622 * 2.5e6 / 1004.0;
/// How much more clouds reflect where there is no sun to speak of, for its standing so low, than
/// where there is the globe's mean (Earth's poles 0.12 more than its middle latitudes).
const LOW_SUN_CLOUDS: f64 = 0.25;

/// Water's vapour pressure at `t` °C, bar, and how fast it grows, bar/K (Tetens). Hotter than
/// water boils on Earth it is taken as there.
fn vapour_bar(t: f64) -> (f64, f64) {
    let t = t.clamp(-90.0, 100.0);
    let e = 6.11e-3 * (17.27 * t / (t + 237.3)).exp();
    (e, e * 17.27 * 237.3 / (t + 237.3).powi(2))
}

/// `x` with `down[i]·x[i−1] + mid[i]·x[i] + up[i]·x[i+1] = b[i]` (Thomas).
fn tridiagonal(down: &[f64], mid: &[f64], up: &[f64], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let (mut c, mut x) = (vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        let (cp, xp) = if i > 0 { (c[i - 1], x[i - 1]) } else { (0.0, 0.0) };
        let m = mid[i] - down[i] * cp;
        c[i] = up[i] / m;
        x[i] = (b[i] - down[i] * xp) / m;
    }
    for i in (0..n.saturating_sub(1)).rev() {
        x[i] -= c[i] * x[i + 1];
    }
    x
}

/// Heat transport of a locked world relative to a rotating one.
const LOCKED_TRANSPORT: f64 = 1.6;

/// Extra albedo of the cloud deck straight under the star of a locked wet world.
const SUBSTELLAR_CLOUDS: f64 = 0.35;

/// Heat capacity of the air column, J/m²/K (cₚ ≈ 1000 J/kg/K).
fn column_heat_j_m2_k(pressure_bar: f64, gravity_m_s2: f64) -> f64 {
    pressure_bar * 1e5 / gravity_m_s2 * 1000.0
}

/// |B + iωC|: how strongly a column resists an annual forcing, W/m²/K.
fn seasonal_impedance(damping: f64, column_heat: f64, year_days: f64) -> f64 {
    let omega = 2.0 * PI / (year_days.max(1.0) * 86_400.0);
    damping.hypot(omega * column_heat)
}

/// Solar longitude at perihelion, radians after the northern spring equinox: early in the northern
/// winter, as on Earth (283°).
const PERIHELION: f64 = 4.94;

/// Starlight at solar longitude `ls` of an orbit of eccentricity `e`.
fn at_distance(flux: f64, e: f64, ls: f64) -> f64 {
    flux * (1.0 + 2.0 * e * (ls - PERIHELION).cos())
}

/// Peak-to-peak annual harmonic of daily insolation at a latitude (W/m²), positive when the
/// peak is in northern summer.
#[must_use]
pub fn seasonal_swing(flux: f64, lat_deg: f64, obliquity: f64, e: f64) -> f64 {
    let lat = lat_deg.to_radians().clamp(-PI / 2.0 + 1e-6, PI / 2.0 - 1e-6);
    let eps = obliquity.to_radians();
    let n = 48;
    let (mut re, mut im) = (0.0, 0.0);
    for i in 0..n {
        let ls = 2.0 * PI * (f64::from(i) + 0.5) / f64::from(n);
        let decl = (eps.sin() * ls.sin()).asin();
        let q = daily_insolation(at_distance(flux, e, ls), lat, decl);
        re += q * ls.sin();
        im += q * ls.cos();
    }
    let amp = 2.0 * (re * re + im * im).sqrt() / f64::from(n);
    2.0 * amp * re.signum()
}

#[cfg(test)]
mod tests {
    /// A world spinning three times faster than Earth carries less heat poleward; its ice edge
    /// must still come in over latitudes, not jump from open ground to ice between two bands.
    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-003"))]
    fn a_fast_spinner_has_no_ice_cliff() {
        let mut b = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(1), "e");
        b.exterior.rotation_h = 8.0;
        let lats: Vec<f64> = (0..180).map(|i| -89.5 + f64::from(i)).collect();
        let (t, _) = super::Radiation::for_body(&b, super::EARTH_HEAT_TRANSPORT, 0.0).zonal_temperature(&lats);
        let worst = t.windows(2).map(|w| (w[1] - w[0]).abs()).fold(0.0, f64::max);
        assert!(worst < 4.0, "largest step between 1° bands {worst} K");
    }

    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::key::Key;

    fn zonal(a: Archetype) -> (Vec<f64>, f64, Radiation) {
        let body = a.context(Key(1), a.slug());
        let r = Radiation::for_body(&body, 3.2, 0.0);
        let lats: Vec<f64> = (0..180).map(|i| 89.5 - f64::from(i)).collect();
        let (t, mean) = r.zonal_temperature(&lats);
        (t, mean, r)
    }

    #[test]
    /// Earth locked to the Sun: ~30 °C under the star and ~−40 °C opposite (locked aquaplanet
    /// GCMs: 300–310 K and 230–250 K), cooler overall than turning (Yang et al. 2013).
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-005"))]
    fn earth_locked() {
        let (_, mean_z, r) = zonal(Archetype::Earth);
        let lats: Vec<f64> = (0..180).map(|i| -89.5 + f64::from(i)).collect();
        let (t, mean) = r.substellar_temperature(&lats);
        assert!((20.0..45.0).contains(&t[179]) && t[0] < -30.0, "substellar {:.0} °C, antistellar {:.0} °C", t[179], t[0]);
        assert!((mean_z - 45.0..mean_z).contains(&mean), "locked worlds run cooler (clouds by day, ice by night): {mean} vs {mean_z}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-001"))]
    fn earth_zonal_means() {
        let (t, mean, _) = zonal(Archetype::Earth);
        let at = |l: f64| t[(89.5 - l) as usize];
        // Earth (sea-level, zonal, annual): ~14–15 °C global, ~26 °C equator, ~0 °C at 60°,
        // ~-20 °C near the poles.
        assert!((13.5..17.0).contains(&mean), "global {mean}");
        assert!((25.0..28.5).contains(&at(0.5)), "equator {}", at(0.5));
        assert!((8.0..13.0).contains(&at(45.5)), "45N {}", at(45.5));
        assert!((-5.0..3.0).contains(&at(60.5)), "60N {}", at(60.5));
        assert!((-22.0..-10.0).contains(&at(89.5)), "pole {}", at(89.5));
    }

    /// Averaged over the hemispheres, Earth's sea-level air cools by 0.5 °C from the equator to
    /// 16°, 12 °C to 40° and 23 °C to 56° (ERA-Interim). Vapour is what keeps the tropics even:
    /// a warmer world, with more of it, has less of a contrast.
    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-006"))]
    fn vapour_evens_out_the_tropics() {
        let (t, _, _) = zonal(Archetype::Earth);
        let drop = |t: &[f64], l: f64| t[89] - t[(89.5 - l) as usize];
        assert!(drop(&t, 16.5) < 2.5 && (10.0..15.0).contains(&drop(&t, 40.5)) && (21.0..28.0).contains(&drop(&t, 56.5)), "{:.1} {:.1} {:.1}", drop(&t, 16.5), drop(&t, 40.5), drop(&t, 56.5));
        let body = Archetype::Earth.context(Key(1), "warm");
        let lats: Vec<f64> = (0..180).map(|i| 89.5 - f64::from(i)).collect();
        let (warm, _) = Radiation::for_body(&body, 3.2, 8.0).zonal_temperature(&lats);
        assert!(drop(&warm, 40.5) < drop(&t, 40.5) - 1.0, "warm world {:.1} °C, Earth {:.1} °C", drop(&warm, 40.5), drop(&t, 40.5));
    }

    /// What the bands take in is what they send out: transport only moves heat.
    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-007"))]
    fn transport_makes_no_heat() {
        let (t, _, r) = zonal(Archetype::Earth);
        let width = r.frost_width(r.transport * r.spin);
        let (net, taken) = t.iter().enumerate().fold((0.0, 0.0), |(net, taken), (i, &ti)| {
            let lat = 89.5 - i as f64;
            let sun = insolation_by_latitude(r.flux, lat, r.obliquity, r.eccentricity).annual_w_m2 * (1.0 - r.albedo_over(ti, width) - r.low_sun_clouds(lat));
            let w = lat.to_radians().cos();
            (net + w * (sun - r.olr(ti)), taken + w * sun)
        });
        assert!((net / taken).abs() < 1e-3, "{:.4} of the sunlight is lost or made", net / taken);
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-002"))]
    fn other_worlds() {
        let span = |t: &[f64]| t.iter().copied().fold(f64::NEG_INFINITY, f64::max) - t.iter().copied().fold(f64::INFINITY, f64::min);
        // Venus: hot and nearly uniform, with no seasons.
        let (t, mean, r) = zonal(Archetype::Venus);
        assert!((430.0..490.0).contains(&mean), "Venus {mean}");
        assert!(span(&t) < 15.0, "Venus span {}", span(&t));
        assert!(r.seasonal_range(45.0).abs() < 1.0);
        // Mars: cold, steep gradient, big seasons.
        let (t, mean, r) = zonal(Archetype::Mars);
        assert!((-75.0..-50.0).contains(&mean), "Mars {mean}");
        assert!(span(&t) > 50.0, "Mars span {}", span(&t));
        assert!(r.seasonal_range(50.0) > 30.0, "Mars range {}", r.seasonal_range(50.0));
        // Titan: cold, thick air, small gradient.
        let (t, mean, _) = zonal(Archetype::Titan);
        assert!((-185.0..-173.0).contains(&mean), "Titan {mean}");
        assert!((0.8..8.0).contains(&span(&t)), "Titan span {}", span(&t));
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-BALANCE-004"))]
    fn seasons_follow_latitude() {
        let s0 = seasonal_swing(1361.0, 0.0, 23.44, 0.0).abs();
        let s60 = seasonal_swing(1361.0, 60.0, 23.44, 0.0);
        let s60s = seasonal_swing(1361.0, -60.0, 23.44, 0.0);
        assert!(s0 < 60.0, "{s0}");
        assert!(s60 > 380.0 && s60s < -380.0, "{s60} {s60s}");
        // No obliquity, no seasons.
        assert!(seasonal_swing(1361.0, 45.0, 0.0, 0.0).abs() < 1.0);
        // Earth's own gain is the reference.
        let (_, _, r) = zonal(Archetype::Earth);
        assert!((r.seasonal_range(60.0) / seasonal_swing(1361.0, 60.0, 23.44, 0.0167) - 0.10).abs() < 0.005);
    }
}
