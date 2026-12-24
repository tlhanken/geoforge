//! What the land feeds: the growing season month by month, and the people it keeps.

use crate::spread::Country;
use crate::technology::Means;
use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::{Soil, soil, timber};
use geoforge_physics::evaporation::pet_mm;

/// Crops start growing at this temperature and grow freely at the second, °C.
const GROWS_C: (f64, f64) = (5.0, 18.0);
/// Rain enough for a crop, as a share of what the air would take from wet ground.
const RAIN_ENOUGH: f64 = 0.6;
/// Water the soil holds over from month to month, mm.
const SOIL_WATER_MM: f64 = 100.0;
/// Months a crop is in the ground.
const CROP_MONTHS: usize = 5;
/// Warmth over a year below which no crop ripens and above which any does, degree-days over
/// 5 °C: barley needs about 1200.
const RIPENS: (f64, f64) = (700.0, 1700.0);
/// The flow that waters all the plain beside it, m³/s.
const WATERS_M3_S: f64 = 2000.0;
/// Rain in the driest month, as a share of what the air would take, under which a year has a
/// dry season and over which it has none.
const NO_DRY_SEASON: (f64, f64) = (0.2, 0.6);
/// Relief that takes away most of the fields, and most of the grazing, m.
const FIELDS_RELIEF_M: f64 = 3000.0;
const GRAZING_RELIEF_M: f64 = 1500.0;

/// A place's year for plants, each from 0 to 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Season {
    /// How well a first crop grows, on rain and on water led to it.
    pub crop: f64,
    pub crop_watered: f64,
    /// How much of a second crop the rest of the year grows, likewise.
    pub second: f64,
    pub second_watered: f64,
    /// Whether the year is warm enough for a crop to ripen.
    pub ripens: f64,
    /// How much of the whole year things grow, on rain.
    pub green: f64,
    /// Whether its driest month stays wet: no season to burn, ripen and store in, and none
    /// to rest the fevers and the rot.
    pub never_dry: f64,
}

/// The year at a place: mean temperature and seasonal range, °C, rain, mm, and its share
/// falling in the warm half.
#[must_use]
pub fn season(mean_c: f64, range_c: f64, rain_mm: f64, warm_share: f64) -> Season {
    let swing = (std::f64::consts::PI * (warm_share - 0.5)).clamp(-1.0, 1.0);
    let month = |m: usize| {
        let warm = (std::f64::consts::TAU * m as f64 / 12.0).cos();
        (mean_c + 0.5 * range_c * warm, rain_mm / 12.0 * (1.0 + swing * warm))
    };
    let share = |x: f64, (none, full): (f64, f64)| ((x - none) / (full - none)).clamp(0.0, 1.0);
    let (mut rainfed, mut watered) = ([0.0; 12], [0.0; 12]);
    let mut soil_mm = SOIL_WATER_MM / 2.0;
    // Twice round, so the soil's water has settled.
    for m in 0..24 {
        let (t, rain) = month(m % 12);
        let dries = pet_mm(t) / 12.0;
        watered[m % 12] = share(t, GROWS_C);
        rainfed[m % 12] = watered[m % 12] * ((rain + soil_mm) / (RAIN_ENOUGH * dries).max(1.0)).min(1.0);
        soil_mm = (soil_mm + rain - dries).clamp(0.0, SOIL_WATER_MM);
    }
    let crops = |year: &[f64; 12]| {
        let of = |m: usize| (0..CROP_MONTHS).map(|k| year[(m + k) % 12]).sum::<f64>() / CROP_MONTHS as f64;
        let first = (0..12).map(of).fold(0.0, f64::max);
        (first, (year.iter().sum::<f64>() / CROP_MONTHS as f64 - first).min(1.0))
    };
    let ((crop, second), (crop_watered, second_watered)) = (crops(&rainfed), crops(&watered));
    let degree_days: f64 = (0..12).map(|m| (month(m).0 - GROWS_C.0).max(0.0) * 365.25 / 12.0).sum();
    let driest = rain_mm * (1.0 - swing.abs()) / pet_mm(mean_c).max(1.0);
    Season { crop, crop_watered, second, second_watered, ripens: share(degree_days, RIPENS), green: rainfed.iter().sum::<f64>() / 12.0, never_dry: share(driest, NO_DRY_SEASON) }
}

/// The people a square kilometre at `c` keeps when it is full, by the best living `means`
/// knows: fields, herds or the wild. `relief_m` is the ground's relief within 20 km.
#[must_use]
pub fn keeps(g: &Ground, c: usize, relief_m: f64, warm_share: f64, means: &Means) -> f64 {
    let Some(ground) = soil(g, c) else { return 0.0 };
    let (mean, range, rain) = (f64::from(g.temperature[c]), f64::from(g.temperature_range[c]), f64::from(g.precipitation[c]));
    let s = season(mean, range, rain, warm_share);
    let led = if ground == Soil::Fluvisol { (g.silt_river_m3_s[c] / WATERS_M3_S).min(1.0) * means.irrigation } else { 0.0 };
    let between = |rain: f64, watered: f64| rain + (watered - rain) * led;
    let crops = s.ripens * between(s.crop, s.crop_watered) * (1.0 + between(s.second, s.second_watered));
    let fertility = if ground == Soil::Chernozem { means.sod } else { ground.fertility() };
    let soil_share = if fertility > 0.0 { fertility.powf(means.soil) } else { 0.0 };
    let hot = 1.0 / (1.0 + (-(g.coldest(c) - 18.0) / 1.5).exp());
    let healthy = 1.0 - means.fever * hot * s.never_dry;
    let fields = means.fields * crops * soil_share * healthy * (-relief_m / FIELDS_RELIEF_M).exp();
    let open = means.herds.max(means.wild) * (1.5 * s.green).min(1.0) * (-relief_m / GRAZING_RELIEF_M).exp();
    fields.max(open).max(means.anywhere)
}

/// What living at `c` is like, for telling how unlike another country it is: by its warmth, by
/// its water against what the air takes, and by its woods.
#[must_use]
pub fn country(g: &Ground, c: usize) -> Country {
    let (mean, rain) = (f64::from(g.temperature[c]), f64::from(g.precipitation[c]));
    let water = (rain / pet_mm(mean).max(100.0)).min(1.5);
    [(mean / 8.0) as f32, (water / 0.5) as f32, (timber(g, c).unwrap_or(0.0) / 0.5) as f32]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-001"))]
    fn seasons_follow_warmth_and_rain() {
        let (paris, bengal, cairo, yakutsk, tromso) =
            (season(11.0, 16.0, 640.0, 0.5), season(26.0, 10.0, 1800.0, 0.82), season(22.0, 15.0, 25.0, 0.1), season(-9.0, 60.0, 240.0, 0.75), season(3.0, 15.0, 1000.0, 0.45));
        assert!(paris.crop > 0.6 && paris.second < 0.4 && paris.ripens > 0.9, "one crop a year: {paris:?}");
        assert!(bengal.crop > 0.95 && bengal.second > 0.6, "two: {bengal:?}");
        assert!(bengal.never_dry < 0.01 && season(26.0, 1.0, 2300.0, 0.5).never_dry > 0.99, "Bengal has a dry season and Singapore none");
        assert!(cairo.crop < 0.15 && cairo.crop_watered > 0.95, "none without the river: {cairo:?}");
        assert!(yakutsk.ripens < 0.8 && yakutsk.green < 0.3 && tromso.ripens < 0.2, "too cold: {yakutsk:?} {tromso:?}");
    }
}
