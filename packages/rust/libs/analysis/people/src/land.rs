//! What the land feeds: the growing season month by month, and the people it keeps.

use crate::spread::Country;
use crate::technology::Means;
use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::{Soil, country_soil, timber};
use geoforge_core::Error;
use geoforge_core::product::ProductId;
use geoforge_physics::evaporation::pet_mm;
use geoforge_products::Products;
use geoforge_products::surface::Living;
use rayon::prelude::*;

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

/// The share of the beasts wanderers could keep that a settled people keeps on open grass.
const TIED: f64 = 0.5;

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

/// A place's twelve months, from its warmest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Months {
    pub warmth_c: [f64; 12],
    pub rain_mm: [f64; 12],
    /// How well things grow, 0 to 1, on rain and on water led to them.
    pub rainfed: [f64; 12],
    pub watered: [f64; 12],
}

/// The months at a place: mean temperature and seasonal range, °C, rain, mm, and its share
/// falling in the warm half.
#[must_use]
pub fn months(mean_c: f64, range_c: f64, rain_mm: f64, warm_share: f64) -> Months {
    let swing = swing(warm_share);
    let warm = |m: usize| (std::f64::consts::TAU * m as f64 / 12.0).cos();
    let warmth_c = std::array::from_fn(|m| mean_c + 0.5 * range_c * warm(m));
    let rain = std::array::from_fn(|m| rain_mm / 12.0 * (1.0 + swing * warm(m)));
    let watered = warmth_c.map(|t| share(t, GROWS_C));
    let mut rainfed = [0.0; 12];
    let mut soil_mm = SOIL_WATER_MM / 2.0;
    // Twice round, so the soil's water has settled.
    for m in (0..12).chain(0..12) {
        let dries = pet_mm(warmth_c[m]) / 12.0;
        rainfed[m] = watered[m] * ((rain[m] + soil_mm) / (RAIN_ENOUGH * dries).max(1.0)).min(1.0);
        soil_mm = (soil_mm + rain[m] - dries).clamp(0.0, SOIL_WATER_MM);
    }
    Months { warmth_c, rain_mm: rain, rainfed, watered }
}

/// How far the rain of the warmest and the coldest month is from the year's mean, of it.
fn swing(warm_share: f64) -> f64 {
    (std::f64::consts::PI * (warm_share - 0.5)).clamp(-1.0, 1.0)
}

fn share(x: f64, (none, full): (f64, f64)) -> f64 {
    ((x - none) / (full - none)).clamp(0.0, 1.0)
}

/// What the year at a place is to plants, by the same four as [`months`].
#[must_use]
pub fn season(mean_c: f64, range_c: f64, rain_mm: f64, warm_share: f64) -> Season {
    let Months { warmth_c, rainfed, watered, .. } = months(mean_c, range_c, rain_mm, warm_share);
    let crops = |year: &[f64; 12]| {
        let of = |m: usize| (0..CROP_MONTHS).map(|k| year[(m + k) % 12]).sum::<f64>() / CROP_MONTHS as f64;
        let first = (0..12).map(of).fold(0.0, f64::max);
        (first, (year.iter().sum::<f64>() / CROP_MONTHS as f64 - first).min(1.0))
    };
    let ((crop, second), (crop_watered, second_watered)) = (crops(&rainfed), crops(&watered));
    let degree_days: f64 = warmth_c.iter().map(|t| (t - GROWS_C.0).max(0.0) * 365.25 / 12.0).sum();
    let driest = rain_mm * (1.0 - swing(warm_share).abs()) / pet_mm(mean_c).max(1.0);
    Season { crop, crop_watered, second, second_watered, ripens: share(degree_days, RIPENS), green: rainfed.iter().sum::<f64>() / 12.0, never_dry: share(driest, NO_DRY_SEASON) }
}

/// What a place's ground, water and year give, whatever its people know.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gives {
    season: Season,
    /// Its soil beside its river's silt. Slopes' thin soil is in `level`.
    soil: Option<Soil>,
    /// The share of it that is a great river's silt.
    silt: f64,
    /// The share of a full great river there is to lead onto that.
    river: f64,
    /// The share of people its fevers would keep away.
    fevers: f64,
    /// How much of its fields its relief leaves.
    level: f64,
    /// How much of the best hunting it offers, and of the best grazing, which woods take away.
    pub open: f64,
    pub grass: f64,
}

/// What `c` gives; nothing at sea. `relief_m` is the ground's relief within 20 km.
#[must_use]
pub fn gives(g: &Ground, c: usize, relief_m: f64, warm_share: f64) -> Option<Gives> {
    let ground = country_soil(g, c)?;
    let (mean, range, rain) = (f64::from(g.temperature[c]), f64::from(g.temperature_range[c]), f64::from(g.precipitation[c]));
    let season = season(mean, range, rain, warm_share);
    let hot = 1.0 / (1.0 + (-(g.coldest(c) - 18.0) / 1.5).exp());
    let open = (1.5 * season.green).min(1.0) * (-relief_m / GRAZING_RELIEF_M).exp();
    Some(Gives {
        season,
        soil: Some(ground),
        silt: g.silt.share[c],
        river: (g.silt.river_m3_s[c] / WATERS_M3_S).min(1.0),
        fevers: hot * season.never_dry,
        level: (-relief_m / FIELDS_RELIEF_M).exp(),
        open,
        grass: open * (1.0 - timber(g, c).unwrap_or(0.0)),
    })
}

#[cfg(test)]
impl Gives {
    /// Even ground on which a full season's crop comes in by the share `crop` and grass by `open`.
    pub(crate) fn even(crop: f64, open: f64) -> Self {
        let season = Season { crop, ripens: 1.0, ..Self::NONE.season };
        Self { season, soil: Some(Soil::Fluvisol), level: 1.0, open, grass: open, ..Self::NONE }
    }
}

/// What every cell gives.
///
/// # Errors
/// If a product it reads is missing.
pub fn all(g: &Ground, inputs: &Products) -> Result<Vec<Gives>, Error> {
    let relief = inputs.relief().ok_or(Error::MissingInput(ProductId::Relief))?;
    let warm_share = inputs.precipitation_warm_share().ok_or(Error::MissingInput(ProductId::PrecipitationWarmShare))?;
    Ok((0..g.len()).into_par_iter().map(|c| gives(g, c, f64::from(relief.values[c]), f64::from(warm_share.values[c])).unwrap_or(Gives::NONE)).collect())
}

impl Gives {
    /// Ground that gives nothing: the sea.
    pub const NONE: Self = Self {
        season: Season { crop: 0.0, crop_watered: 0.0, second: 0.0, second_watered: 0.0, ripens: 0.0, green: 0.0, never_dry: 0.0 },
        soil: None,
        silt: 0.0,
        river: 0.0,
        fevers: 0.0,
        level: 0.0,
        open: 0.0,
        grass: 0.0,
    };

    /// The people fields feed on a square kilometre.
    #[must_use]
    pub fn fields(&self, means: &Means) -> f64 {
        let s = &self.season;
        let yields = |soil: Soil, led: f64| {
            let between = |rain: f64, watered: f64| rain + (watered - rain) * led;
            let crops = s.ripens * between(s.crop, s.crop_watered) * (1.0 + between(s.second, s.second_watered));
            let fertility = if soil == Soil::Chernozem { means.sod } else { soil.fertility() };
            if fertility > 0.0 { crops * fertility.powf(means.soil) } else { 0.0 }
        };
        let crops = self.soil.map_or(0.0, |soil| self.silt * yields(Soil::Fluvisol, self.river * means.irrigation) + (1.0 - self.silt) * yields(soil, 0.0));
        means.fields * crops * (1.0 - means.fever * self.fevers) * self.level
    }

    /// The people a square kilometre keeps when it is full, living as they do.
    #[must_use]
    pub fn keeps(&self, living: Living, means: &Means) -> f64 {
        let (herds, wild) = (means.herds * self.grass, means.wild * self.open);
        let anywhere = if self.soil.is_some() { means.anywhere } else { 0.0 };
        match living {
            // Those tied to their fields graze only what lies about them.
            Living::Farming => self.fields(means).max(TIED * herds).max(wild),
            Living::Herding => herds.max(wild),
            Living::Hunting => wild,
        }
        .max(anywhere)
    }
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

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-007"))]
    fn a_narrow_valley_feeds_by_its_share() {
        let means = crate::technology::means(&crate::technology::MEANS, 3.0);
        let nile = |silt: f64| Gives { season: season(22.0, 15.0, 25.0, 0.1), soil: Some(Soil::Aridisol), silt, river: 1.0, level: 1.0, ..Gives::NONE }.fields(&means);
        let (desert, valley, tenth) = (nile(0.0), nile(1.0), nile(0.1));
        assert!(valley > 10.0 * desert, "the river feeds a desert: {valley} against {desert}");
        assert!((tenth - (0.9 * desert + 0.1 * valley)).abs() < 1e-9, "a tenth of the ground a tenth as many: {tenth}");
    }
}
