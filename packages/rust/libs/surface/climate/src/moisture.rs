//! Water vapour carried by the winds, raining out where air rises or cools.
//!
//! Each step moves the column's vapour one grid step along the season's wind, rains out what
//! the column's humidity and the air's rising allow, and adds what the surface evaporates:
//! the sea by the bulk formula, land what its soil water gives (see [`soil_evaporation`]).
//! Eddies mix the vapour across the storm tracks.

use crate::circulation::WIND_REF_M_S;
use geoforge_atmosphere::flow;
use geoforge_atmosphere::transport::{carry, diffuse_rows, semi_lagrangian};
use geoforge_atmosphere::{Atmo, Season};
use rayon::prelude::*;

/// Saturation column water (precipitable water at saturation), mm, from temperature.
#[must_use]
pub fn w_sat(t: f64) -> f64 {
    (55.0 * (0.064 * (t - 27.0)).exp()).clamp(0.2, 90.0)
}

/// Share of the ground's seasonal swing the air column follows when its capacity for vapour
/// is reckoned: a winter inversion keeps the air aloft well above the frozen ground, and a hot
/// summer surface heats only the lowest kilometre (Yakutsk swings 57 K at the ground, about
/// 35 K at 850 hPa).
const COLUMN_SWING: f64 = 0.6;
/// Bulk transfer coefficient for evaporation over the sea (Large & Yeager: ~1.2–1.4 × 10⁻³).
const BULK_TRANSFER: f64 = 1.3e-3;
/// Scale height of water vapour, m: the column holds the surface air's humidity over about this
/// depth.
const VAPOUR_SCALE_HEIGHT_M: f64 = 2200.0;
/// Gusts and convection keep evaporating where the mean wind is calm, m/s.
const GUST_M_S: f64 = 4.0;
/// Eddy diffusivity of vapour, m²/s: weak in the tropics, ~10⁶ in the storm tracks (moist
/// energy-balance models take 1 × 10⁶ for the mid-latitudes).
const EDDY_TROPICS_M2_S: f64 = 3.0e4;
const EDDY_STORM_M2_S: f64 = 8.0e5;
/// Drying of the column under sinking air over land, s⁻¹ per unit of ln(1/ascent multiplier).
/// Reduced because synoptic horizontal divergence handles part of subtropical drying.
const SUBSIDENCE_DRYING_S: f64 = 2.0e-7;
/// Weight on synoptic horizontal wind divergence `−w (∇·u) Δt` in the vapour budget (reflects
/// the moisture-weighted column convergence relative to the 850 hPa wind).
const DIV_WEIGHT: f64 = 0.50;
/// Ceiling on smoothed synoptic divergence magnitude, s⁻¹.
const DIV_CLAMP_S: f64 = 6.0e-6;
/// Spread of the column's humidity within a cell and over the days, as a share of
/// saturation: the rain threshold is met that far below it now and then.
const SUBGRID_HUMIDITY: f64 = 0.06;
/// How strongly the sinking west of a monsoon ([`Season::descent`]) cuts the rain-out.
const MONSOON_DESCENT: f64 = 1.5;
/// Extra frontal rain-out over subpolar oceans poleward of the storm track.
const SUBPOLAR_SEA_FRONTS: f64 = 0.15;
/// Minimum advection wind speed in trade-wind units (low enough for calm subtropical interiors).
const MOISTURE_SPEED_FLOOR: f64 = 0.20;
/// How much more a windward slope wrings out at most: lifting rains out the vapour within a
/// scale height or so, so a 4 km rise rains little more than a 1.5 km one.
const OROGRAPHIC_GAIN: f64 = 0.85;
/// How far inland storms coming off the sea reach, km (an e-folding distance along the wind):
/// a cyclone draws on the sea's heat and moisture, and the storm tracks thin out over a
/// continent downstream of their ocean (the dry interiors of Asia and North America lie past
/// their ends).
const STORM_REACH_KM: f64 = 1000.0;

/// Seconds of one moisture step: a wind of [`WIND_REF_M_S`] crosses one grid cell.
#[must_use]
pub fn step_seconds(res_deg: f64, radius_km: f64) -> f64 {
    res_deg.to_radians() * radius_km * 1000.0 / WIND_REF_M_S
}

/// Steps in a year of 365.25 days.
#[must_use]
pub fn steps_per_year(res_deg: f64, radius_km: f64) -> f64 {
    365.25 * 86400.0 / step_seconds(res_deg, radius_km)
}

/// Synoptic horizontal wind divergence (s⁻¹), smoothed to suppress grid/coastline noise and
/// tapered above 500–2000 m elevation where orographic lift governs.
fn wind_divergence(a: &Atmo, wind: &[(f64, f64)], radius_km: f64) -> Vec<f64> {
    let g = &a.g;
    let wind_ms: Vec<(f64, f64)> = wind.iter().map(|&(u, v)| (u * WIND_REF_M_S, v * WIND_REF_M_S)).collect();
    let raw = flow::divergence(g, radius_km, &vec![true; g.len()], &vec![1.0; g.len()], &wind_ms);
    let smooth = g.blur(&raw, 1);
    smooth
        .iter()
        .enumerate()
        .map(|(i, &d)| {
            let flat = (1.0 - (a.elev[i] - 500.0) / 1500.0).clamp(0.0, 1.0);
            (d * flat).clamp(-DIV_CLAMP_S, DIV_CLAMP_S)
        })
        .collect()
}

/// Rain-out multiplier from large-scale vertical motion, per atmosphere cell:
/// - the season's cells and ITCZ (with prescribed Hadley sink dialled back because real
///   horizontal divergence now dries the subtropics);
/// - the subtropical highs: the eddy meridional wind `v − v̄(lat)` turns poleward on the
///   western side (rising, wet east coasts) and equatorward on the eastern side (sinking, dry
///   west coasts);
/// - tropical warm-SST convective enhancement and cold-water stabilization;
/// - the storm tracks (fading inland) and stronger frontal weather over subpolar oceans.
fn ascent(a: &Atmo, wind: &[(f64, f64)], season: &Season, sst_air: &[f64], radius_km: f64) -> Vec<f64> {
    let g = &a.g;
    let subtropics = |lat: f64| ((lat.abs() - 8.0) / 6.0).clamp(0.0, 1.0) * ((50.0 - lat.abs()) / 10.0).clamp(0.0, 1.0);
    let v_mean: Vec<f64> = (0..g.h).map(|y| wind[y * g.w..(y + 1) * g.w].iter().map(|w| w.1).sum::<f64>() / g.w as f64).collect();
    let mut highs_raw = vec![0.0; g.len()];
    for (i, h) in highs_raw.iter_mut().enumerate() {
        let lat = g.lat(i / g.w);
        *h = 1.1 * subtropics(lat) * lat.signum() * (wind[i].1 - v_mean[i / g.w]);
    }
    let highs = carry(a, wind, 800.0, radius_km, &highs_raw);
    let ashore = carry(a, wind, STORM_REACH_KM, radius_km, &vec![1.0; g.len()]);
    (0..g.len())
        .map(|i| {
            let (x, lat) = (i % g.w, g.lat(i / g.w));
            let own = highs_raw[i] * a.land[i];
            let sverdrup = (highs[i] + if own < 0.0 { 0.5 * own } else { 0.7 * own }).clamp(-1.4, 0.7).exp();
            let trop = (-(lat / 25.0).powi(2)).exp();
            let sst_conv = ((sst_air[i] / 3.5).clamp(-1.0, 0.5) * trop).exp() * (sst_air[i].min(0.0) / 2.5).exp();
            let inland = a.land[i] * (1.0 - ashore[i]).max(0.0);
            let base = season.convergence(x, lat, a.land[i], inland);
            // Dial back the prescribed Hadley sink (more over sea, where divergence already dries
            // the subtropics) and tropical ITCZ excess so they do not double-count wind divergence.
            let trop_itcz = (-(lat / 18.0).powi(2)).exp();
            let sink_keep = 0.45 + 0.25 * a.land[i];
            let adj_base = if base < 1.0 { 1.0 - sink_keep * (1.0 - base) } else { 1.0 + (1.0 - 0.45 * trop_itcz) * (base - 1.0) };
            let subpolar_boost = if season.cells.jets > 0 && lat.abs() > season.cells.hadley + 12.0 {
                SUBPOLAR_SEA_FRONTS * (1.0 - a.land[i]) * (season.cells.storminess(lat) - season.cells.storm_track(lat)).max(0.0) / 0.5
            } else {
                0.0
            };
            let sinking = season.descent.get(i).map_or(1.0, |d| (-MONSOON_DESCENT * d).exp());
            (adj_base + subpolar_boost).max(0.2) * sverdrup * sst_conv * sinking
        })
        .collect()
}

/// What one season's moisture run reads.
pub(super) struct SeasonAir<'a> {
    pub atmo: &'a Atmo,
    pub wind: &'a [(f64, f64)],
    pub season: &'a Season,
    /// The season's temperature, °C, and the year's mean, per cell.
    pub temp: &'a [f64],
    pub temp_mean: &'a [f64],
    /// Air warmed or chilled by the sea's currents, K.
    pub sst_air: &'a [f64],
    /// Rain-out rate per step.
    pub rainout: f64,
    pub radius_km: f64,
}

/// A season's moisture after a run: rain per step (mm) and the vapour left in each column (mm).
pub(super) struct Run {
    pub rain: Vec<f64>,
    pub vapour: Vec<f64>,
}

/// Run one season for `steps` steps, from `start`'s vapour or a guess, with land evaporating
/// `soil` (mm per step).
pub(super) fn moisture(air: &SeasonAir<'_>, soil: &[f64], start: Option<&[f64]>, steps: usize) -> Run {
    let a = air.atmo;
    let g = &a.g;
    let wind = air.wind;
    let column = |t: f64, m: f64, share: f64| w_sat(m + share * COLUMN_SWING * (t - m));
    let ws: Vec<f64> = air.temp.iter().zip(air.temp_mean).map(|(&t, &m)| column(t, m, 1.0)).collect();
    // Humidity for rain is judged against a slightly damped seasonal temperature (hot
    // continental summers still have convective rain where moist air reaches them).
    let s_rain: Vec<f64> = air.temp.iter().zip(air.temp_mean).map(|(&t, &m)| column(t, m, 0.8)).collect();
    let conv = ascent(a, wind, air.season, air.sst_air, air.radius_km);
    let dt = step_seconds(g.res, air.radius_km);
    let dx = g.res.to_radians() * air.radius_km * 1000.0;
    let div_syn = wind_divergence(a, wind, air.radius_km);
    let div_fac: Vec<f64> = div_syn.iter().map(|&d| (-DIV_WEIGHT * d * dt).clamp(-0.30, 0.30).exp()).collect();
    // Eddies carry vapour across the storm tracks, far into the continents.
    let eddies: Vec<f64> = (0..g.h).map(|y| 4.0 * (EDDY_TROPICS_M2_S + EDDY_STORM_M2_S * air.season.cells.storminess(g.lat(y))) * dt / (dx * dx)).collect();
    // The sea evaporates by the bulk formula, E = C_E |U| (q_sat − q), here on the column.
    let bulk = BULK_TRANSFER * dt / VAPOUR_SCALE_HEIGHT_M;
    let mut w: Vec<f64> = match start {
        Some(w0) => w0.to_vec(),
        None => ws.iter().zip(&a.land).map(|(s, l)| s * (0.75 - 0.4 * l)).collect(),
    };
    let mut p = vec![0.0; g.len()];
    let elev_up: Vec<f64> = semi_lagrangian(g, wind, &a.elev, 0.35);
    // Sinking air over land spreads out near the ground and carries its vapour away.
    let export: Vec<f64> = conv.iter().zip(&a.land).map(|(c, l)| l * SUBSIDENCE_DRYING_S * dt * (1.0 / c.max(0.05)).ln().max(0.0)).collect();
    for _ in 0..steps {
        let up = semi_lagrangian(g, wind, &w, MOISTURE_SPEED_FLOOR);
        let res: Vec<(f64, f64)> = (0..g.len())
            .into_par_iter()
            .map(|i| {
                let l = a.land[i];
                let s = ws[i];
                let mut wi = up[i] * div_fac[i] * (-export[i]).exp();
                // Lifting over terrain rains out; sinking air dries.
                let dz = (a.elev[i] - elev_up[i]) / 1000.0;
                let oro = if dz > 0.0 { 1.0 + OROGRAPHIC_GAIN * (1.0 - (-dz / 1.5).exp()) } else { (1.0 + 2.0 * dz).max(0.35) };
                let rate = (air.rainout * conv[i] * oro).min(0.6);
                // Rain needs humid air: rising air rains from ~30% of saturation, sinking air
                // only above ~70%; land triggers convection slightly earlier.
                let humid = (0.55 - 0.22 * (conv[i] - 1.0)).clamp(0.28, 0.72) - 0.03 * l;
                // The column's humidity varies within a cell and from day to day, so some of it
                // rains a little below the threshold too (deserts get their rare storms): the
                // excess is taken smoothly over a spread of SUBGRID_HUMIDITY of saturation.
                let spread = SUBGRID_HUMIDITY * s_rain[i];
                let excess = wi - humid * s_rain[i];
                let mut pi = rate * if excess > 4.0 * spread { excess } else { spread * (excess / spread).exp().ln_1p() };
                wi -= pi;
                // Air arriving over colder (or higher) ground than it left condenses its excess
                // over a few steps, not at once: the ground warms the air as it cools it.
                if wi > s {
                    let d = 0.2 * (wi - s);
                    pi += d;
                    wi -= d;
                }
                let speed = wind[i].0.hypot(wind[i].1) * WIND_REF_M_S;
                let e_sea = bulk * speed.max(GUST_M_S) * (s - wi).max(0.0);
                let e_land = soil[i].min((s - wi).max(0.0));
                wi += (1.0 - l) * e_sea + l * e_land;
                (wi.max(0.0), pi)
            })
            .collect();
        for (i, (wi, pi)) in res.into_iter().enumerate() {
            w[i] = wi;
            p[i] = pi;
        }
        diffuse_rows(g, &mut w, &eddies);
    }
    Run { rain: p, vapour: w }
}

/// Fu's form of the Budyko curve's shape parameter (2.6 is the global fit).
const BUDYKO_OMEGA: f64 = 2.6;

/// A year's evaporation from land, mm, from its rain and evaporative demand, mm: the Budyko
/// curve (Fu 1981). Dry land returns nearly all its rain, wet land nearly its demand.
#[must_use]
pub fn budyko_evaporation(rain_mm: f64, pet_mm: f64) -> f64 {
    if rain_mm <= 0.0 || pet_mm <= 0.0 {
        return 0.0;
    }
    let x = pet_mm / rain_mm;
    rain_mm * (1.0 + x - (1.0 + x.powf(BUDYKO_OMEGA)).powf(1.0 / BUDYKO_OMEGA))
}

/// Evaporation from land per moisture step in each season (northern summer, northern winter),
/// per cell: the year's Budyko evaporation from `annual_rain_mm`, spread over the seasons by
/// their evaporative demand `pet_mm` (mm/yr at each season's temperature). Soil water carries
/// the year's rain, winter snow included, into the summer, so a continental interior keeps
/// evaporating through a summer whose own rain could not feed it.
#[must_use]
pub fn soil_evaporation(annual_rain_mm: &[f64], pet_mm: &[[f64; 2]], steps_per_year: f64) -> [Vec<f64>; 2] {
    let season = |k: usize| -> Vec<f64> {
        annual_rain_mm
            .iter()
            .zip(pet_mm)
            .map(|(&pr, pet)| {
                let mean = 0.5 * (pet[0] + pet[1]);
                if mean <= 0.0 { 0.0 } else { budyko_evaporation(pr, mean) * pet[k] / mean / steps_per_year }
            })
            .collect()
    };
    [season(0), season(1)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circulation::{CirculationParams, season_winds};
    use geoforge_atmosphere::AtmoGrid;

    /// July's rain-out multiplier over a continent spanning 60°W–60°E and 20–72°N, sea
    /// elsewhere, read at (lat, lon).
    fn july_ascent() -> impl Fn(f64, f64) -> f64 {
        let g = AtmoGrid::new(1.0);
        let land: Vec<f64> = (0..g.len())
            .map(|i| {
                let (lat, lon) = (g.lat(i / g.w), g.lon(i % g.w));
                if (20.0..72.0).contains(&lat) && (-60.0..60.0).contains(&lon) { 1.0 } else { 0.0 }
            })
            .collect();
        let a = Atmo { g, wet: true, land, elev: vec![0.0; g.len()] };
        let p = CirculationParams::default();
        let season = Season::new(&a, 24.0, 6371.0, 23.0, 1.0, p.monsoon);
        let wind = season_winds(&a, &season, &p);
        let conv = ascent(&a, &wind, &season, &vec![0.0; g.len()], 6371.0);
        move |lat, lon| conv[g.index(lat, lon)]
    }

    /// July's storm track runs near 51°N: deep in the continent it rains out much less than
    /// on the west coast, where the westerlies bring it ashore.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-005"))]
    fn storms_fade_inland() {
        let conv = july_ascent();
        let (coast, interior) = (conv(51.5, -59.5), conv(51.5, 30.5));
        assert!(interior < coast - 0.4, "coast {coast:.2}, interior {interior:.2}");
    }

    /// Poleward of the storm track the fronts keep coming over the interior: it loses little
    /// of the coast's rain-out there.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-006"))]
    fn fronts_stay_over_land() {
        let conv = july_ascent();
        let loss = |lat: f64| conv(lat, -59.5) - conv(lat, 30.5);
        let (track, front) = (loss(51.5), loss(69.5));
        assert!(front < 0.2 * track, "lost at the track {track:.2}, poleward of it {front:.2}");
        assert!(conv(69.5, 30.5) > 1.3, "{:.2}", conv(69.5, 30.5));
    }

    /// The sea just east of the continent, downwind of it, has the open ocean's storm track.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-007"))]
    fn lee_seas_keep_their_storms() {
        let conv = july_ascent();
        let (lee, open) = (conv(51.5, 64.5), conv(51.5, -120.5));
        assert!((lee - open).abs() < 0.02, "lee {lee:.3}, open sea {open:.3}");
    }

    /// A strip of land at 20–30°N with the low-level flow blowing over it, and its season.
    fn strip(v: f64) -> (Atmo, Vec<(f64, f64)>, Season) {
        let g = AtmoGrid::new(2.0);
        let on = |i: usize| (20.0..30.0).contains(&g.lat(i / g.w)) && (0.0..60.0).contains(&g.lon(i % g.w));
        let land: Vec<f64> = (0..g.len()).map(|i| f64::from(u8::from(on(i)))).collect();
        let wind = (0..g.len()).map(|i| if on(i) { (0.0, v) } else { (0.0, 0.0) }).collect();
        let a = Atmo { g, wet: true, land, elev: vec![0.0; g.len()] };
        let season = Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 23.4, 1.0), 1.0, g.w);
        (a, wind, season)
    }

    /// Air flowing poleward over land rises, as over the sea (the vorticity balance): the
    /// monsoon lands rain out more under it than under air flowing toward the equator.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-010"))]
    fn poleward_flow_rises_over_land() {
        let at = |v: f64| {
            let (a, wind, season) = strip(v);
            let i = a.g.index(25.0, 30.0);
            ascent(&a, &wind, &season, &vec![0.0; a.g.len()], 6371.0)[i]
        };
        let (still, poleward, equatorward) = (at(0.0), at(0.5), at(-0.5));
        assert!(poleward > 1.2 * still && equatorward < still, "still {still:.2}, poleward {poleward:.2}, equatorward {equatorward:.2}");
    }

    /// Where air comes down west of a monsoon the rain-out falls.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-012"))]
    fn sinking_west_of_a_monsoon_dries() {
        let (a, wind, mut season) = strip(0.0);
        let i = a.g.index(25.0, 30.0);
        let open = ascent(&a, &wind, &season, &vec![0.0; a.g.len()], 6371.0)[i];
        season.descent = vec![0.0; a.g.len()];
        season.descent[i] = 0.5;
        let sunk = ascent(&a, &wind, &season, &vec![0.0; a.g.len()], 6371.0)[i];
        assert!(sunk < 0.6 * open, "{open:.2} → {sunk:.2}");
    }

    /// A column drier than the rain threshold still rains a little (a desert's rare storms),
    /// far less than one above it.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-011"))]
    fn dry_columns_rain_a_little() {
        let (a, wind, season) = strip(0.0);
        let n = a.g.len();
        let (temp, sst) = (vec![30.0; n], vec![0.0; n]);
        let air = SeasonAir { atmo: &a, wind: &wind, season: &season, temp: &temp, temp_mean: &temp, sst_air: &sst, rainout: 0.054, radius_km: 6371.0 };
        let i = a.g.index(25.0, 30.0);
        let rain = |share: f64| moisture(&air, &vec![0.0; n], Some(&vec![share * w_sat(30.0); n]), 1).rain[i];
        let (dry, humid) = (rain(0.25), rain(0.9));
        assert!(dry > 0.0 && dry < 0.02 * humid, "dry {dry:.4}, humid {humid:.3}");
    }

    /// Dry land gives back nearly all its rain, wet land nearly its demand, and neither more.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-004"))]
    fn budyko_limits() {
        let dry = budyko_evaporation(50.0, 2000.0);
        assert!(dry > 48.0 && dry <= 50.0, "{dry}");
        let wet = budyko_evaporation(3000.0, 600.0);
        assert!(wet > 570.0 && wet <= 600.0, "{wet}");
        for (p, e) in [(500.0, 500.0), (800.0, 1200.0), (1200.0, 800.0)] {
            let v = budyko_evaporation(p, e);
            assert!(v < p.min(e) && v > 0.5 * p.min(e), "{p} {e} {v}");
        }
        assert_eq!(budyko_evaporation(0.0, 1000.0), 0.0);
        assert_eq!(budyko_evaporation(800.0, 0.0), 0.0);
    }

    /// A season with all the demand gets all the evaporation, and the two seasons add up to
    /// the year's.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-004"))]
    fn soil_water_follows_demand() {
        let spy = 1000.0;
        let [summer, winter] = soil_evaporation(&[600.0, 600.0], &[[1200.0, 0.0], [600.0, 600.0]], spy);
        assert_eq!(winter[0], 0.0);
        for i in 0..2 {
            let year = 0.5 * (summer[i] + winter[i]) * spy;
            assert!((year - budyko_evaporation(600.0, 600.0)).abs() < 1e-9, "{year}");
        }
    }

    /// Horizontal wind convergence concentrates vapour and rainfall relative to divergence on
    /// flat ground, while high terrain tapers the synoptic divergence term.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-008"))]
    fn moisture_flux_convergence_concentrates_rain_and_tapers_over_mountains() {
        let g = AtmoGrid::new(3.0);
        let flat = Atmo { g, wet: true, land: vec![0.0; g.len()], elev: vec![0.0; g.len()] };
        // Zonal sinusoidal wind: converges at 0°E (∂u/∂x < 0), diverges at 180°E (∂u/∂x > 0).
        let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| (-0.8 * g.lon(i % g.w).to_radians().sin(), 0.0)).collect();
        let season = Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 0.0, 0.0), 0.0, g.w);
        let temp = vec![26.0; g.len()];
        let sst = vec![0.0; g.len()];
        let air = SeasonAir { atmo: &flat, wind: &wind, season: &season, temp: &temp, temp_mean: &temp, sst_air: &sst, rainout: 0.06, radius_km: 6371.0 };
        let run = moisture(&air, &vec![0.0; g.len()], None, 120);
        let (conv_i, div_i) = (g.index(0.0, 0.0), g.index(0.0, 179.0));
        assert!(run.vapour[conv_i] > run.vapour[div_i] + 5.0, "vapour conv {} div {}", run.vapour[conv_i], run.vapour[div_i]);
        assert!(run.rain[conv_i] > run.rain[div_i] * 1.5, "rain conv {} div {}", run.rain[conv_i], run.rain[div_i]);
        // High terrain (>= 2000 m) tapers the divergence term to zero.
        let high = Atmo { g, wet: true, land: vec![1.0; g.len()], elev: vec![2500.0; g.len()] };
        let d_flat = wind_divergence(&flat, &wind, 6371.0);
        let d_high = wind_divergence(&high, &wind, 6371.0);
        assert!(d_flat[conv_i] < -1e-6 && d_high[conv_i].abs() < 1e-12, "flat {} high {}", d_flat[conv_i], d_high[conv_i]);
    }
}
