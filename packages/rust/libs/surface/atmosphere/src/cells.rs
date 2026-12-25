//! The general circulation by rotation and size: Hadley cells, eddy-driven jets with the
//! cells between them, and monsoons.
//!
//! The Hadley cell narrows as rotation quickens (width ∝ Ω^(−2/3); Earth 30°). Poleward of
//! it, eddy-driven jets are spaced by the Rhines scale (Chemke & Kaspi 2015), so a world
//! that spins faster or is larger has more of them: at four times Earth's rotation, or with
//! a larger radius, idealized GCMs show about three per hemisphere (GFDL). Each jet has
//! surface westerlies under it and easterlies on its poleward side, so a hemisphere has
//! 1 + 2·jets cells: Earth one jet and three cells (Hadley, Ferrel, polar), a fast or big
//! world five or seven, and a slow one like Venus or Titan no jet and a Hadley cell reaching
//! to a polar cap.
//!
//! A world that turns once per orbit keeps one face to its star ([`Substellar`]): the air
//! rises over the substellar point and flows back toward it along the ground from every
//! side, the night side under sinking air; faster-turning ones add an equatorial
//! superrotating jet (Haqq-Misra et al. 2018: slow rotators beyond ~20-day periods, Rhines
//! rotators below).
//!
//! [`Cells`] is the zonal pattern of one season. [`Season`] adds the longitudes: the ITCZ
//! follows the sun over the oceans but is pulled far into the summer hemisphere over large
//! heated land masses (India in July, southern Africa and Australia in January). Between
//! the equator and such an ITCZ the trades cross the equator and turn into monsoon
//! westerlies.

use super::grid::Atmo;
use geoforge_body::BodyContext;
use std::f64::consts::PI;

/// Rain falls on the equatorward side of an ITCZ pulled over land: the West African rain
/// belt peaks ~8° south of the surface convergence, the Amazon's stays near the equator
/// while January's convergence reaches the Chaco.
const RAIN_LAG: f64 = 0.84;

/// Ground from which a summer heat low's heating counts as deep (heating the free air aloft
/// and feeding moist convection, as over Tibet), metres, reaching full depth over the ramp.
const DEEP_HEATING_FROM_M: f64 = 1500.0;
const DEEP_HEATING_RAMP_M: f64 = 2500.0;

/// How much more land's summer heating counts per km of ground (heating the free air higher
/// up), at most.
const LAND_HEAT_PER_KM: f64 = 0.5;
const LAND_HEAT_MAX: f64 = 3.0;
/// Where land's summer heating peaks, and its spread in latitude, degrees (on a world with
/// Earth's 30° Hadley cells).
const SUMMER_HEAT_LAT: f64 = 24.0;
const SUMMER_HEAT_WIDTH: f64 = 12.0;
/// How far the heating is spread around (σ, degrees), and the spread heating that pulls a
/// column's ITCZ all the way to its peak.
const HEAT_SPREAD_DEG: f64 = 8.0;
const HEAT_FULL: f64 = 0.8;

/// Land over which a monsoon's westerlies lose the momentum they gained crossing the equator
/// (e-folding), km.
const MONSOON_FETCH_KM: f64 = 600.0;

/// How much stronger a column's cross-equatorial cell blows per 10° its ITCZ is pulled
/// beyond the zonal one.
const MONSOON_GAIN: f64 = 1.0;

/// Hadley, Ferrel and polar cells of one season.
#[derive(Debug, Clone, Copy)]
pub struct Cells {
    /// Latitude of the ITCZ over open ocean, degrees, and its mean over the year.
    pub itcz: f64,
    pub lean: f64,
    /// Width of each Hadley cell, degrees from the ITCZ.
    pub hadley: f64,
    /// Poleward edge of the Ferrel cells, degrees.
    pub ferrel: f64,
    /// Eddy-driven jets per hemisphere ([`jets_for`]).
    pub jets: u32,
}

/// Eddy-driven jets per hemisphere: jet spacing follows the Rhines scale, ∝ (a·Ω)^(−1/2) at
/// fixed wind speed, and the winds themselves weaken with faster rotation; fitted as
/// round((a·Ω / a⊕·Ω⊕)^0.75) through Earth's one jet and the three of a world spinning four
/// times faster. Mars: 1; a 1.8 R⊕ world with Earth's day: 2; Venus and Titan: 0.
#[must_use]
pub fn jets_for(rotation_h: f64, radius_km: f64) -> u32 {
    let a_omega = (radius_km / 6371.0) * (24.0 / rotation_h.abs().max(1.0));
    a_omega.powf(0.75).round().min(12.0) as u32
}

/// 0 below `lo`, 1 inside, 0 above `hi`, with smooth shoulders `soft` wide.
fn plateau(x: f64, lo: f64, hi: f64, soft: f64) -> f64 {
    let s = |t: f64| {
        let t = t.clamp(0.0, 1.0);
        t * t * (3.0 - 2.0 * t)
    };
    s((x - lo) / soft + 0.5) * (1.0 - s((x - hi) / soft + 0.5))
}

impl Cells {
    #[must_use]
    pub fn for_body(rotation_h: f64, radius_km: f64, obliquity: f64, season: f64) -> Self {
        // Hadley width ~ Ω^(-2/3) (GCM scaling); Earth: 30°.
        let hadley = (30.0 * (rotation_h.abs().max(1.0) / 24.0).powf(2.0 / 3.0)).clamp(12.0, 80.0);
        let ferrel = (hadley * 2.0).min(85.0);
        Self { itcz: season * 0.3 * obliquity.min(45.0), lean: 0.0, hadley, ferrel, jets: jets_for(rotation_h, radius_km) }
    }

    /// These cells with the rain belt's year centred on `lean` degrees north: on the side of the
    /// equator that the sea keeps the warmer. The cells' subtropical edges and what lies beyond
    /// them stay where the season's sun puts them.
    #[must_use]
    pub fn leaning(self, lean: f64) -> Self {
        Self { itcz: self.itcz + lean, lean: self.lean + lean, ..self }
    }

    /// How far the season's sun has moved the ITCZ from its mean, degrees.
    #[must_use]
    pub fn swing(&self) -> f64 {
        self.itcz - self.lean
    }

    /// Cells per hemisphere: the Hadley cell, then a pair per jet; with no jet, a polar cap.
    #[must_use]
    pub fn count(&self) -> u32 {
        if self.jets == 0 { 2 } else { 1 + 2 * self.jets }
    }

    /// Where `lat` (poleward of the Hadley cell) falls among the jets: westerly band or not,
    /// position across the band (0–1), and the band's width (degrees). One jet's westerlies run
    /// from the Hadley edge to the polar front, as on Earth; more jets repeat that pair of
    /// bands, westerly and easterly, in the same proportions out to the pole; no jet leaves
    /// one easterly polar band.
    fn band(&self, lat: f64) -> (bool, f64, f64) {
        let e0 = self.edge(lat).abs();
        let span = (90.0 - e0).max(1.0);
        if self.jets == 0 {
            return (false, ((lat.abs() - e0) / span).clamp(0.0, 1.0), span);
        }
        let f = ((self.polar_front(lat) - e0) / span).clamp(0.2, 0.8);
        let pair = span / f64::from(self.jets);
        let r = (lat.abs() - e0).clamp(0.0, span - 1e-9);
        let q = r - (r / pair).floor() * pair;
        if q < f * pair { (true, q / (f * pair), f * pair) } else { (false, (q - f * pair) / ((1.0 - f) * pair), (1.0 - f) * pair) }
    }

    /// Centres of the westerly bands on the side of `lat` (where the storm tracks run), and
    /// the band width, degrees.
    fn storm_tracks(&self, lat: f64) -> (Vec<f64>, f64) {
        let e0 = self.edge(lat).abs();
        let span = (90.0 - e0).max(1.0);
        let f = ((self.polar_front(lat) - e0) / span).clamp(0.2, 0.8);
        let pair = span / f64::from(self.jets.max(1));
        ((0..self.jets).map(|k| e0 + f64::from(k) * pair + 0.5 * f * pair).collect(), f * pair)
    }

    /// Subtropical edge of the Hadley cell on the side of `lat`. Shifts ~0.35× as far as the
    /// ITCZ with the seasons so summer subtropics stay westerly.
    fn edge(&self, lat: f64) -> f64 {
        let shift = 0.35 * self.swing();
        if lat >= self.itcz { shift + self.hadley } else { shift - self.hadley }
    }

    /// Poleward edge of the Ferrel cell (the polar front) on the side of `lat`: it follows
    /// the sun like the rest of the pattern.
    fn polar_front(&self, lat: f64) -> f64 {
        let extra = if self.jets <= 1 { 8.0 } else { 4.0 };
        (self.ferrel + extra + 0.4 * self.swing() * lat.signum()).clamp((self.hadley + 10.0).min(88.0), 88.0)
    }

    /// Surface wind (east, north), in units of a typical trade wind, of the zonal pattern.
    #[must_use]
    pub fn wind(&self, lat: f64) -> (f64, f64) {
        self.wind_at(lat, self.itcz, self.itcz)
    }

    /// Surface wind where the column's ITCZ lies at `itcz` and its rain belt at `rain`.
    #[must_use]
    pub fn wind_at(&self, lat: f64, itcz: f64, rain: f64) -> (f64, f64) {
        let shift = 0.35 * self.swing();
        let (north, south) = (shift + self.hadley, shift - self.hadley);
        let itcz = itcz.clamp(south + 5.0, north - 5.0);
        let hemi = if lat >= 0.0 { 1.0 } else { -1.0 };
        if lat > south && lat < north {
            let side = if lat >= itcz { 1.0 } else { -1.0 };
            let edge = if side > 0.0 { north } else { south };
            let x = ((lat - itcz) / (edge - itcz)).clamp(0.0, 1.0);
            let s = (PI * x).sin().max(0.0);
            // Lindzen–Hou winter/summer Hadley asymmetry: the winter cross-equatorial cell is
            // strong while the summer cell is weak; symmetric at equinox.
            let winter_bias = (-side * self.itcz / 7.0).clamp(-1.0, 1.0);
            // A column whose rain belt (its deep convective heating) is pulled off the equator
            // over land drives a stronger cross-equatorial cell than the zonal one: its flow
            // crosses the equator faster and turns into stronger monsoon westerlies (angular
            // momentum gained on the way). A dry heat low's inflow is shallow and adds little.
            let cross = side * itcz < 0.0;
            let gain = if cross { 1.0 + MONSOON_GAIN * ((rain - self.itcz).abs() / 10.0).min(1.5) } else { 1.0 };
            let v_amp = (0.22 + 0.11 * winter_bias) * gain;
            // Trades blow toward the ITCZ, turned west where they flow toward the equator; once
            // across it, toward an ITCZ in the summer hemisphere, they turn east over ~10°.
            let poleward = lat * side < 0.0;
            let u = gain
                * if poleward {
                    let q = (lat.abs() / 10.0).min(1.0);
                    s * (0.75 * q - 0.85 * (1.0 - q))
                } else {
                    -(0.76 + 0.14 * winter_bias) * s * (lat.abs() / 5.0).min(1.0)
                };
            return (u, -v_amp * s * side);
        }
        if self.jets > 1 {
            // Where a westerly band's poleward drift meets the next easterly band's equatorward
            // one the flows converge on a line, and rain fell along it in one row. Eddies spread
            // that front over a storm track's width: the wind is averaged over a tenth of a
            // westerly–easterly pair either side.
            let pair = (90.0 - self.edge(lat).abs()).max(1.0) / f64::from(self.jets);
            let reach = 0.1 * pair;
            let weights = [1.0, 2.0, 3.0, 2.0, 1.0];
            let (mut u, mut v) = (0.0, 0.0);
            for (k, wt) in weights.iter().enumerate() {
                let l = lat + reach * (k as f64 - 2.0) / 2.0;
                // Stay on this side of the Hadley cell: its own branch handles the edge.
                let l = if (l - self.itcz).signum() == (lat - self.itcz).signum() && (l - self.itcz).abs() >= (self.edge(lat) - self.itcz).abs() { l } else { lat };
                let (bu, bv) = self.band_wind(l);
                (u, v) = (u + wt * bu, v + wt * bv);
            }
            return (u / 9.0, v / 9.0);
        }
        if self.jets == 0 {
            return self.band_wind(lat);
        }
        let edge = self.edge(lat);
        let front = self.polar_front(lat);
        let ferrel_w = (front - edge.abs()).max(5.0);
        let x2 = (lat.abs() - edge.abs()) / ferrel_w;
        if x2 < 1.0 {
            let s = (PI * x2.max(0.0)).sin();
            let jet_amp = 1.18 - 0.22 * (self.swing() * hemi / 7.0).clamp(-1.0, 1.0);
            return (jet_amp * s, 0.06 * s * hemi);
        }
        let x3 = ((lat.abs() - front) / (90.0 - front).max(1.0)).clamp(0.0, 1.0);
        let s = (PI * x3).sin();
        (-0.45 * s, -0.05 * s * hemi)
    }

    /// Wind of the jet bands at `lat`, poleward of the Hadley cell, unsmoothed.
    fn band_wind(&self, lat: f64) -> (f64, f64) {
        let hemi = if lat >= 0.0 { 1.0 } else { -1.0 };
        let (westerly, x, _) = self.band(lat);
        let s = (PI * x).sin();
        if westerly { (1.0 * s, 0.06 * s * hemi) } else { (-0.45 * s, -0.05 * s * hemi) }
    }

    /// Rain-out multiplier from large-scale vertical motion over open sea, zonal pattern.
    #[must_use]
    pub fn convergence(&self, lat: f64) -> f64 {
        self.convergence_at(lat, self.itcz, 0.0, 0.0)
    }

    /// Where the rain falls under a column ITCZ at `itcz`: the rain belt lags a dry lowland
    /// heat low by [`RAIN_LAG`] of its pull, and follows one heated from high ground
    /// (`deep`, 0–1, of the pull) all the way.
    #[must_use]
    pub fn rain_belt(&self, itcz: f64, deep: f64) -> f64 {
        itcz - RAIN_LAG * (1.0 - deep.clamp(0.0, 1.0)) * (itcz - self.itcz)
    }

    /// Rain-out multiplier from large-scale vertical motion where the column's rain belt
    /// lies at `rain_belt`, over ground with land fraction `land` (heated land spreads the
    /// tropical rain belt wider than over the sea), `inland` (0–1) of it beyond the reach of
    /// the storms coming off the sea: their tracks fade there, the frontal weather poleward
    /// of them does not.
    #[must_use]
    pub fn convergence_at(&self, lat: f64, rain_belt: f64, land: f64, inland: f64) -> f64 {
        let rel = (lat - rain_belt).abs();
        let ascent = 0.9 * (-(rel / (7.0 + 3.0 * land)).powi(2)).exp();
        // The sinking branch of each Hadley cell: a broad belt inside its subtropical edge,
        // strongest in the winter hemisphere (whose cell reaches across the equator). Each
        // cell's belt is judged on its own side, so the rain-out is continuous across the ITCZ.
        let belt = |poleward: f64, edge: f64, winter: f64| (0.525 + 0.225 * winter.clamp(-1.0, 1.0)) * plateau(poleward, edge - 0.55 * self.hadley, edge + 0.1 * self.hadley, 8.0);
        let north = belt(lat, self.swing() + self.hadley, -self.swing() / 7.0);
        let south = belt(-lat, self.hadley - self.swing(), self.swing() / 7.0);
        let mut sink = north.max(south);
        // With more jets, each easterly band hands over to the next westerlies under a high.
        if self.jets > 1 {
            let (tracks, w) = self.storm_tracks(lat);
            for c in tracks.iter().skip(1) {
                let high = c - 0.5 * w;
                sink = sink.max(0.4 * (-((lat.abs() - high) / (0.3 * w)).powi(2)).exp());
            }
        }
        (1.0 + ascent - sink + self.storminess(lat) - inland.clamp(0.0, 1.0) * self.storm_track(lat)).max(0.2)
    }

    /// Mid-latitude storm tracks, and frequent frontal weather poleward of them (0–1.3). The
    /// storm tracks follow the sun: poleward in summer, equatorward in winter, bringing winter
    /// rain to the subtropical west coasts.
    #[must_use]
    pub fn storminess(&self, lat: f64) -> f64 {
        if self.jets == 0 {
            return 0.0;
        }
        // Fronts come often poleward of the first track, fading in over ~12° (a step here drew
        // rain lines along the latitude circles).
        let (first, width) = if self.jets > 1 {
            let (tracks, w) = self.storm_tracks(lat);
            (tracks[0], 12.0 * w / 34.0)
        } else {
            (self.storm_lat(lat), 12.0)
        };
        self.storm_track(lat) + 0.5 * plateau(lat.abs(), first, 200.0, width)
    }

    /// The storm tracks themselves (0–0.8), the belts the cyclones run along, without the
    /// frontal weather poleward of them. No baroclinic eddies to speak of on a slow rotator.
    #[must_use]
    pub fn storm_track(&self, lat: f64) -> f64 {
        if self.jets == 0 {
            return 0.0;
        }
        if self.jets > 1 {
            let (tracks, w) = self.storm_tracks(lat);
            let scale = w / 34.0;
            return tracks.iter().map(|c| 0.8 * (-((lat.abs() - c) / (12.0 * scale)).powi(2)).exp()).fold(0.0, f64::max);
        }
        0.8 * (-((lat.abs() - self.storm_lat(lat)) / 12.0).powi(2)).exp()
    }

    /// Latitude of the one storm track on the side of `lat`.
    fn storm_lat(&self, lat: f64) -> f64 {
        ((self.hadley + 18.0).min(self.ferrel) + 0.5 * self.swing() * lat.signum()).max(self.hadley)
    }
}

/// The circulation of a tidally locked world, organised around the point under its star.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Substellar {
    /// Longitude of the substellar point (on the equator), degrees.
    pub lon: f64,
    /// Surface equatorial superrotation, in trade-wind units: none for periods over 20 days.
    pub superrotation: f64,
}

/// Longitude under the star of a locked world: the map is centred on its day side.
pub const SUBSTELLAR_LON: f64 = 0.0;

impl Substellar {
    /// `Some` when the body turns once per orbit (to within 1%).
    #[must_use]
    pub fn for_body(body: &BodyContext) -> Option<Self> {
        let locked = body.is_tidally_locked();
        let period_days = body.exterior.rotation_h / 24.0;
        locked.then(|| Self { lon: SUBSTELLAR_LON, superrotation: 0.4 * ((20.0 - period_days) / 15.0).clamp(0.0, 1.0) })
    }

    /// Angle from the substellar point, degrees (0 under the star, 180 opposite).
    #[must_use]
    pub fn zenith(&self, lat: f64, lon: f64) -> f64 {
        (lat.to_radians().cos() * (lon - self.lon).to_radians().cos()).clamp(-1.0, 1.0).acos().to_degrees()
    }

    /// Surface wind (east, north): toward the substellar point, fastest at the terminator,
    /// plus the equatorial jet.
    #[must_use]
    pub fn wind(&self, lat: f64, lon: f64) -> (f64, f64) {
        let (phi, dl) = (lat.to_radians(), (self.lon - lon).to_radians());
        let (e, n) = (dl.sin(), -phi.sin() * dl.cos());
        let norm = e.hypot(n);
        let speed = 0.9 * self.zenith(lat, lon).to_radians().sin();
        let jet = self.superrotation * (-(lat / 25.0).powi(2)).exp();
        if norm < 1e-9 {
            return (jet, 0.0);
        }
        (speed * e / norm + jet, speed * n / norm)
    }

    /// Rain-out multiplier: a wide convective region under the star, sinking air elsewhere.
    #[must_use]
    pub fn convergence(&self, lat: f64, lon: f64) -> f64 {
        0.3 + 1.5 * (-(self.zenith(lat, lon) / 55.0).powi(2)).exp()
    }
}

/// One solstice season: the zonal cells and the ITCZ in each column of the atmosphere grid.
#[derive(Debug, Clone)]
pub struct Season {
    pub cells: Cells,
    /// +1 northern summer (July), −1 northern winter (January), 0 equinox.
    pub sign: f64,
    /// ITCZ latitude in each grid column, degrees.
    pub itcz: Vec<f64>,
    /// The rain belt's latitude in each grid column, degrees.
    pub rain: Vec<f64>,
    /// Sinking west of the monsoons, per cell (0 = none): a rain belt pulled over land heats
    /// the air aloft, and the Rossby wave it sends west brings air down over the lands and
    /// seas there (Rodwell & Hoskins 1996: the Sahara and the Mediterranean west of the Asian
    /// monsoon, California west of the Mexican one).
    pub descent: Vec<f64>,
    /// A tidally locked world's pattern, which replaces the cells.
    pub locked: Option<Substellar>,
    /// Longitude of each grid column, degrees (used when locked).
    pub lon: Vec<f64>,
}

impl Season {
    /// The season of `body`: [`Season::new`], or for a tidally locked world one season all
    /// year round around its substellar point. The rain belt's year is centred on `lean` degrees
    /// north.
    #[must_use]
    pub fn for_body(a: &Atmo, body: &BodyContext, sign: f64, monsoon: f64, lean: f64) -> Self {
        let (rot, r, obl) = (body.exterior.rotation_h, body.exterior.radius_km, body.irradiance.obliquity_deg);
        match Substellar::for_body(body) {
            Some(s) => Self {
                cells: Cells::for_body(rot, r, 0.0, 0.0),
                sign: 0.0,
                itcz: vec![0.0; a.g.w],
                rain: vec![0.0; a.g.w],
                descent: vec![0.0; a.g.len()],
                locked: Some(s),
                lon: (0..a.g.w).map(|x| a.g.lon(x)).collect(),
            },
            None => Self::over(a, Cells::for_body(rot, r, obl, sign).leaning(lean), sign, monsoon),
        }
    }

    /// The ITCZ sits at the zonal latitude over open ocean and moves toward the strongest
    /// summer heating of the land near each column: the land heats most in the subtropics,
    /// and high land more (it heats the air higher up). The heating is spread over a few
    /// hundred kilometres, so a monsoon's trough reaches over the seas beside its land (the
    /// Arabian Sea, the Bay of Bengal) but not over open ocean. A column moves all the way
    /// only when the heating is a large land's; `monsoon` scales the pull (0 = zonal
    /// everywhere; 0.7 = Earth).
    #[must_use]
    pub fn new(a: &Atmo, rotation_h: f64, radius_km: f64, obliquity: f64, sign: f64, monsoon: f64) -> Self {
        Self::over(a, Cells::for_body(rotation_h, radius_km, obliquity, sign), sign, monsoon)
    }

    /// The season of `cells` over the world's ground.
    fn over(a: &Atmo, cells: Cells, sign: f64, monsoon: f64) -> Self {
        let g = &a.g;
        if sign == 0.0 || monsoon <= 0.0 {
            return Self::zonal(cells, sign, g.w);
        }
        let (peak, width) = (SUMMER_HEAT_LAT * cells.hadley / 30.0, SUMMER_HEAT_WIDTH * cells.hadley / 30.0);
        let deep_share = |z: f64| ((z - DEEP_HEATING_FROM_M) / DEEP_HEATING_RAMP_M).clamp(0.0, 1.0);
        let (heat_raw, deep_raw): (Vec<f64>, Vec<f64>) = (0..g.len())
            .map(|i| {
                let lat = g.lat(i / g.w) * sign;
                let w = (-((lat - peak) / width).powi(2)).exp() * ((lat + 5.0) / 10.0).clamp(0.0, 1.0);
                let h = a.land[i] * w * (1.0 + LAND_HEAT_PER_KM * a.elev[i].max(0.0) / 1000.0).min(LAND_HEAT_MAX);
                (h, h * deep_share(a.elev[i]))
            })
            .unzip();
        let r = (HEAT_SPREAD_DEG / g.res).round().max(1.0) as usize;
        let spread = |f: &[f64]| g.blur(&g.blur(&g.blur(f, r), r), r);
        let (heat, deep) = (spread(&heat_raw), spread(&deep_raw));
        let strength = (monsoon / 0.7).clamp(0.0, 2.0);
        let (mut itcz, mut rain) = (vec![cells.itcz; g.w], vec![cells.itcz; g.w]);
        for x in 0..g.w {
            let best = (0..g.h).filter(|&y| g.lat(y) * sign >= 0.0).max_by(|&p, &q| heat[p * g.w + x].total_cmp(&heat[q * g.w + x]));
            if let Some(y) = best {
                let i = y * g.w + x;
                let pull = (strength * heat[i] / HEAT_FULL).clamp(0.0, 1.0);
                itcz[x] = cells.itcz + pull * (g.lat(y) - cells.itcz);
                rain[x] = cells.rain_belt(itcz[x], if heat[i] > 0.0 { deep[i] / heat[i] } else { 0.0 });
            }
        }
        let descent = monsoon_descent(a, &cells, sign, &rain);
        Self { cells, sign, itcz, rain, descent, locked: None, lon: Vec::new() }
    }

    /// The zonal pattern alone (no land): for winds without a surface, and tests.
    #[must_use]
    pub fn zonal(cells: Cells, sign: f64, columns: usize) -> Self {
        Self { cells, sign, itcz: vec![cells.itcz; columns], rain: vec![cells.itcz; columns], descent: Vec::new(), locked: None, lon: Vec::new() }
    }

    #[must_use]
    pub fn wind(&self, x: usize, lat: f64) -> (f64, f64) {
        match &self.locked {
            Some(s) => s.wind(lat, self.lon[x]),
            None => self.cells.wind_at(lat, self.itcz[x], self.rain[x]),
        }
    }

    /// The wind in column `x` over ground with land fraction `land` (smoothed), `fetch_km`
    /// of land west of it before the sea: a monsoon's cross-equatorial flow gains its speed
    /// over open water and friction holds it back over land, and between the equator and the
    /// ITCZ its westerlies lose the momentum they gained crossing the equator over the land
    /// they have crossed since the sea (West Africa's, which come from the Atlantic, die
    /// away; India's, fresh off the Arabian Sea, do not).
    #[must_use]
    pub fn wind_over(&self, x: usize, lat: f64, land: f64, fetch_km: f64) -> (f64, f64) {
        match &self.locked {
            Some(s) => s.wind(lat, self.lon[x]),
            None => {
                let rain = self.rain[x] + land.clamp(0.0, 1.0) * (self.cells.itcz - self.rain[x]);
                let (u, v) = self.cells.wind_at(lat, self.itcz[x], rain);
                let monsoon = lat * (self.itcz[x] - lat) > 0.0;
                if monsoon && u > 0.0 { (u * (-fetch_km / MONSOON_FETCH_KM).exp(), v) } else { (u, v) }
            }
        }
    }

    /// Rain-out multiplier in column `x` (see [`Cells::convergence_at`]).
    #[must_use]
    pub fn convergence(&self, x: usize, lat: f64, land: f64, inland: f64) -> f64 {
        match &self.locked {
            Some(s) => s.convergence(lat, self.lon[x]),
            None => self.cells.convergence_at(lat, self.rain[x], land, inland),
        }
    }
}

/// How far west of a monsoon's heating its sinking reaches (e-folding), how far from the
/// heating it starts, and how far poleward of the rain belt it lies, degrees.
const DESCENT_WEST_DEG: f64 = 35.0;
const DESCENT_START_DEG: f64 = 15.0;
const DESCENT_POLEWARD_DEG: f64 = 10.0;

/// The sinking west of each monsoon ([`Season::descent`]): each column's rain belt, as far as
/// it is pulled beyond the zonal one (per 10°), sends sinking west along its latitude circle,
/// starting a little way west and fading over [`DESCENT_WEST_DEG`], poleward of the belt.
fn monsoon_descent(a: &Atmo, cells: &Cells, sign: f64, rain: &[f64]) -> Vec<f64> {
    let g = &a.g;
    let mut src = vec![0.0; g.len()];
    for x in 0..g.w {
        let pull = ((rain[x] - cells.itcz) * sign).max(0.0) / 10.0;
        if pull <= 0.0 {
            continue;
        }
        let centre = rain[x] + sign * DESCENT_POLEWARD_DEG;
        for y in 0..g.h {
            src[y * g.w + x] = pull * (-((g.lat(y) - centre) / 8.0).powi(2)).exp();
        }
    }
    let reach = (3.0 * DESCENT_WEST_DEG / g.res).ceil() as usize;
    let start = DESCENT_START_DEG / g.res;
    let kernel: Vec<f64> = (0..=reach).map(|k| (k as f64 / start).min(1.0) * (-(k as f64) * g.res / DESCENT_WEST_DEG).exp()).collect();
    let norm = g.res / DESCENT_WEST_DEG;
    let mut out = vec![0.0; g.len()];
    for y in 0..g.h {
        for x in 0..g.w {
            // Sinking here from the heating east of here.
            out[y * g.w + x] = norm * kernel.iter().enumerate().map(|(k, w)| w * src[y * g.w + (x + k) % g.w]).sum::<f64>();
        }
    }
    g.blur(&out, (4.0 / g.res).round().max(1.0) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::AtmoGrid;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-001"))]
    fn hadley_cell_scales_with_rotation() {
        let earth = Cells::for_body(24.0, 6371.0, 23.0, 0.0);
        let slow = Cells::for_body(240.0, 6371.0, 23.0, 0.0);
        assert_eq!(earth.count(), 3);
        assert!((earth.hadley - 30.0).abs() < 1e-9);
        assert!(slow.hadley > 60.0);
        // Trades in the tropics, westerlies in mid-latitudes.
        assert!(earth.wind(15.0).0 < -0.5 && earth.wind(-15.0).0 < -0.5);
        assert!(earth.wind(45.0).0 > 0.5 && earth.wind(-45.0).0 > 0.5);
        // Wet at the ITCZ, dry under the subtropical highs.
        assert!(earth.convergence(0.0) > 1.5 && earth.convergence(22.0) < 0.6 && earth.convergence(-22.0) < 0.6);
    }

    /// Cells by rotation and size: Earth three per hemisphere, Venus and Titan two (a wide
    /// Hadley cell and a polar cap), a world spinning four times faster seven, with
    /// alternating surface westerlies and easterlies, and a storm track under each jet.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-002"))]
    fn more_jets_on_faster_and_bigger_worlds() {
        assert_eq!(jets_for(24.6, 3390.0), 1, "Mars");
        assert_eq!(jets_for(5832.0, 6052.0), 0, "Venus");
        assert_eq!(jets_for(383.0, 2575.0), 0, "Titan");
        assert_eq!(jets_for(6.0, 6371.0), 3, "four times Earth's spin");
        assert_eq!(jets_for(24.0, 1.8 * 6371.0), 2, "a big super-Earth");
        let fast = Cells::for_body(6.0, 6371.0, 0.0, 0.0);
        assert_eq!(fast.count(), 7);
        let signs: Vec<bool> = (13..=89).map(|l| fast.wind(f64::from(l)).0 > 0.0).collect();
        let flips = signs.windows(2).filter(|w| w[0] != w[1]).count();
        assert!(flips >= 4, "alternating bands: {flips} flips");
        let peaks = (13..=88).filter(|&l| {
            let s = |x: i32| fast.storminess(f64::from(x));
            s(l) > s(l - 1) && s(l) >= s(l + 1)
        });
        assert_eq!(peaks.count(), 3, "a storm track per jet");
        let venus = Cells::for_body(5832.0, 6052.0, 0.0, 0.0);
        assert_eq!(venus.count(), 2, "Hadley cell to a polar cap");
        assert!(venus.wind(85.0).0 <= 0.0 && venus.storminess(50.0) == 0.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-004"))]
    fn locked_worlds_flow_to_the_substellar_point() {
        let s = Substellar { lon: 0.0, superrotation: 0.0 };
        let east_of = s.wind(0.0, 60.0);
        let north_of = s.wind(40.0, 0.0);
        assert!(east_of.0 < -0.5 && north_of.1 < -0.3, "{east_of:?} {north_of:?}");
        assert!(s.wind(0.0, 179.0).0.abs() < 0.1, "calm at the antistellar point");
        assert!(s.convergence(0.0, 0.0) > 1.7 && s.convergence(0.0, 120.0) < 0.5);
    }

    /// A continent filling the northern subtropics of half the globe pulls July's ITCZ north
    /// over it, and the trades that cross the equator to reach it blow from the west.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-003"))]
    fn monsoon_itcz_follows_land() {
        let g = AtmoGrid::new(2.0);
        let land: Vec<f64> = (0..g.len()).map(|i| if i % g.w < g.w / 2 && g.lat(i / g.w) > 5.0 && g.lat(i / g.w) < 40.0 { 1.0 } else { 0.0 }).collect();
        let a = Atmo { g, wet: true, land, elev: vec![0.0; g.len()] };
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let (over_land, over_sea) = (jul.itcz[g.w / 4], jul.itcz[3 * g.w / 4]);
        assert!(over_land > 15.0 && (over_sea - 7.0).abs() < 0.5, "land {over_land} sea {over_sea}");
        let (u, v) = jul.wind(g.w / 4, 8.0);
        assert!(u > 0.2 && v > 0.0, "monsoon westerlies {u} {v}");
        let jan = Season::new(&a, 24.0, 6371.0, 23.4, -1.0, 0.7);
        assert!((jan.itcz[g.w / 4] + 7.0).abs() < 0.5, "no southern land, zonal ITCZ in January");
    }

    /// A world with land at 10–40°N in the given longitudes, `elev` metres high.
    fn continents(spans: &[(f64, f64, f64)]) -> Atmo {
        let g = AtmoGrid::new(2.0);
        let at = |i: usize| {
            let (lat, lon) = (g.lat(i / g.w), g.lon(i % g.w));
            spans.iter().find(|(w, e, _)| (10.0..40.0).contains(&lat) && (*w..*e).contains(&lon)).map(|s| s.2)
        };
        Atmo { g, wet: true, land: (0..g.len()).map(|i| f64::from(u8::from(at(i).is_some()))).collect(), elev: (0..g.len()).map(|i| at(i).unwrap_or(0.0)).collect() }
    }

    /// July's ITCZ moves toward the land's strongest summer heating: far north over a
    /// subtropical continent, part way over the sea beside it, and not at all over open ocean.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-008"))]
    fn itcz_follows_the_strongest_heating() {
        let a = continents(&[(0.0, 60.0, 0.0)]);
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let col = |lon: f64| jul.itcz[a.g.index(0.0, lon) % a.g.w];
        let (inland, beside, open) = (col(30.0), col(66.0), col(-120.0));
        assert!(inland > 18.0, "over the continent {inland:.1}");
        assert!(beside > jul.cells.itcz + 2.0 && beside < inland - 4.0, "beside it {beside:.1}");
        assert!((open - jul.cells.itcz).abs() < 0.1, "open ocean {open:.1}");
    }

    /// The rain belt keeps to the equatorward side of a lowland heat low's ITCZ, but follows
    /// one heated from high ground (a plateau) nearly all the way.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-009"))]
    fn rain_follows_deep_heating() {
        let a = continents(&[(0.0, 60.0, 0.0), (120.0, 180.0, 3500.0)]);
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let lag = |lon: f64| {
            let x = a.g.index(0.0, lon) % a.g.w;
            (jul.itcz[x] - jul.rain[x]) / (jul.itcz[x] - jul.cells.itcz)
        };
        let (lowland, plateau) = (lag(30.0), lag(150.0));
        assert!(lowland > 0.6, "lowland rain lags by {lowland:.2} of the pull");
        assert!(plateau < 0.25, "plateau rain lags by {plateau:.2} of the pull");
    }

    /// A column whose rain belt is pulled far off the equator blows its cross-equatorial flow
    /// faster over open water, and turns it into stronger westerlies, than the zonal cell;
    /// over land friction holds it to the zonal strength.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-010"))]
    fn monsoon_flow_strengthens_with_the_pull() {
        let c = Cells::for_body(24.0, 6371.0, 23.4, 1.0);
        let (zonal, pulled) = (c.wind_at(10.0, 20.0, c.itcz), c.wind_at(10.0, 20.0, 20.0));
        assert!(zonal.0 > 0.0 && pulled.0 > 1.5 * zonal.0, "westerlies {:.2} → {:.2}", zonal.0, pulled.0);
        let (across, faster) = (c.wind_at(0.0, 20.0, c.itcz).1, c.wind_at(0.0, 20.0, 20.0).1);
        assert!(across > 0.0 && faster > 1.5 * across, "across the equator {across:.2} → {faster:.2}");
        let a = continents(&[(0.0, 60.0, 3500.0)]);
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let x = a.g.index(0.0, 30.0) % a.g.w;
        let (sea, land) = (jul.wind_over(x, 10.0, 0.0, 0.0), jul.wind_over(x, 10.0, 1.0, 0.0));
        assert!(sea.0 > 1.3 * land.0, "over sea {:.2}, over land {:.2}", sea.0, land.0);
        assert_eq!(land, jul.cells.wind_at(10.0, jul.itcz[x], jul.cells.itcz));
    }

    /// Between the equator and the ITCZ a monsoon's westerlies die away over the land they
    /// have crossed since the sea to the west, its southerlies do not, and the trades poleward
    /// of the ITCZ are left alone.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-012"))]
    fn monsoon_westerlies_fade_over_land() {
        let a = continents(&[(0.0, 60.0, 0.0)]);
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let x = a.g.index(0.0, 30.0) % a.g.w;
        let lat = 0.6 * jul.itcz[x];
        let (fresh, far) = (jul.wind_over(x, lat, 1.0, 0.0), jul.wind_over(x, lat, 1.0, 1500.0));
        assert!(fresh.0 > 0.0 && far.0 < 0.15 * fresh.0, "westerlies {:.2} → {:.2}", fresh.0, far.0);
        assert_eq!(far.1, fresh.1);
        let beyond = jul.itcz[x] + 5.0;
        assert_eq!(jul.wind_over(x, beyond, 1.0, 1500.0), jul.wind_over(x, beyond, 1.0, 0.0));
        // The land crossed: from the continent's western shore at 0°E.
        let fetch = a.land_west_km(6371.0);
        let across = 30.0_f64.to_radians() * 6371.0 * 21.0_f64.to_radians().cos();
        assert!((fetch[a.g.index(21.0, 31.0)] - across).abs() < 0.1 * across, "{}", fetch[a.g.index(21.0, 31.0)]);
        assert_eq!(fetch[a.g.index(21.0, 90.0)], 0.0);
    }

    /// A monsoon's rain belt pulled over land brings air down west of it, poleward of the
    /// belt, and not east of it; nothing comes down at an equinox.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-011"))]
    fn monsoons_bring_air_down_west_of_them() {
        let a = continents(&[(60.0, 120.0, 3500.0)]);
        let jul = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let x = a.g.index(0.0, 90.0) % a.g.w;
        let lat = jul.rain[x] + 10.0;
        let d = |lat: f64, lon: f64| jul.descent[a.g.index(lat, lon)];
        let (west, east) = (d(lat, 40.0), d(lat, 160.0));
        assert!(west > 0.3 && west > 10.0 * east, "west {west:.3}, east {east:.3}");
        assert!(d(lat, 40.0) > 3.0 * d(-lat, 40.0), "poleward of the belt");
        let equinox = Season::new(&a, 24.0, 6371.0, 23.4, 0.0, 0.7);
        assert!(equinox.descent.iter().all(|v| *v == 0.0));
    }

    /// At northern summer solstice the winter (southern) cross-equatorial Hadley cell drives
    /// much stronger meridional flow than the summer (northern) cell, and Ferrel/polar
    /// meridional drifts stay far weaker than the zonal winds.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-005"))]
    fn winter_hadley_is_stronger_and_ferrel_drift_is_weak() {
        let jul = Cells::for_body(24.0, 6371.0, 23.4, 1.0);
        let v_winter = jul.wind(-10.0).1.abs();
        let v_summer = jul.wind(20.0).1.abs();
        assert!(v_winter > 2.0 * v_summer, "winter {v_winter:.3} vs summer {v_summer:.3}");
        let eq = Cells::for_body(24.0, 6371.0, 23.4, 0.0);
        assert!((eq.wind(-15.0).1.abs() - eq.wind(15.0).1.abs()).abs() < 1e-9, "symmetric at equinox");
        let (u_ferrel, v_ferrel) = jul.wind(-45.0);
        assert!(u_ferrel > 0.5 && v_ferrel.abs() < 0.15 * u_ferrel.abs(), "Ferrel {u_ferrel:.3} {v_ferrel:.3}");
        let (u_polar, v_polar) = jul.wind(-80.0);
        assert!(u_polar < 0.0 && v_polar.abs() < 0.2 * u_polar.abs(), "polar {u_polar:.3} {v_polar:.3}");
    }
}
