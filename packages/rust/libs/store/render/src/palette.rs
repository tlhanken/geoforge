//! Colour ramps, palettes, deposit/index colours, and map legends.

use crate::towns;
use geoforge_core::product::ProductId;
use geoforge_products::surface::{Category, hsv};
use geoforge_products::{ProductData, Products};

/// Hypsometric tint (sea level = 0 m).
#[must_use]
pub fn elevation_color(e: f64) -> [u8; 3] {
    ramp(if e < 0.0 { &ELEVATION_SEA } else { &ELEVATION_LAND }, e)
}

const ELEVATION_SEA: [(f64, [u8; 3]); 6] = [(-11000.0, [8, 14, 48]), (-6000.0, [16, 32, 92]), (-4000.0, [28, 62, 132]), (-2000.0, [48, 98, 170]), (-200.0, [92, 150, 210]), (0.0, [150, 200, 235])];
const ELEVATION_LAND: [(f64, [u8; 3]); 8] = [
    (0.0, [70, 120, 60]),
    (200.0, [110, 150, 80]),
    (500.0, [170, 180, 105]),
    (1000.0, [200, 180, 120]),
    (2000.0, [170, 130, 90]),
    (3000.0, [140, 105, 85]),
    (4500.0, [190, 185, 180]),
    (6500.0, [250, 250, 250]),
];

/// Elevation tint for a world without seas (relative to the mean radius), after the
/// colouring of Mars laser-altimetry maps: blue lows to white highs.
#[must_use]
pub fn dry_elevation_color(e: f64) -> [u8; 3] {
    ramp(&DRY_ELEVATION, e)
}

/// How far the dry tint is shrunk to fit a world's own relief: not at all for relief like the
/// Moon's or Mars's (10 km or more between the 1st and 99th percentiles), down to a tenth for
/// an ice shell's few hundred metres, which would otherwise be one colour.
#[must_use]
pub fn dry_relief_scale(heights: &[f32]) -> f64 {
    let mut v: Vec<f32> = heights.iter().step_by((heights.len() / 20_000).max(1)).copied().collect();
    if v.len() < 2 {
        return 1.0;
    }
    v.sort_by(f32::total_cmp);
    let at = |q: f64| f64::from(v[((v.len() - 1) as f64 * q) as usize]);
    ((at(0.99) - at(0.01)) / 10_000.0).clamp(0.1, 1.0)
}

pub(crate) const DRY_ELEVATION: [(f64, [u8; 3]); 8] = [
    (-9000.0, [30, 20, 90]),
    (-5000.0, [50, 90, 190]),
    (-2000.0, [70, 170, 200]),
    (0.0, [110, 190, 110]),
    (2000.0, [220, 200, 90]),
    (5000.0, [200, 120, 60]),
    (9000.0, [150, 80, 60]),
    (16000.0, [250, 245, 240]),
];
pub(crate) const TEMPERATURE: [(f64, [u8; 3]); 8] =
    [(-45.0, [60, 0, 110]), (-25.0, [40, 70, 200]), (-10.0, [90, 160, 230]), (0.0, [210, 235, 250]), (10.0, [250, 240, 160]), (20.0, [250, 170, 60]), (28.0, [220, 70, 30]), (35.0, [130, 0, 20])];
pub(crate) const TEMPERATURE_RANGE: [(f64, [u8; 3]); 5] = [(0.0, [240, 240, 250]), (10.0, [150, 200, 240]), (25.0, [240, 200, 90]), (45.0, [200, 60, 40]), (70.0, [90, 0, 40])];
pub(crate) const PRECIPITATION: [(f64, [u8; 3]); 7] =
    [(0.0, [150, 90, 40]), (200.0, [220, 190, 120]), (500.0, [235, 235, 170]), (1000.0, [120, 200, 110]), (2000.0, [30, 140, 90]), (3500.0, [20, 90, 160]), (6000.0, [40, 20, 120])];
pub(crate) const CRUST_AGE: [(f64, [u8; 3]); 7] =
    [(0.0, [220, 40, 40]), (20.0, [250, 160, 40]), (60.0, [240, 230, 80]), (120.0, [80, 190, 110]), (180.0, [40, 110, 190]), (400.0, [70, 40, 130]), (2500.0, [40, 30, 60])];
pub(crate) const ROCK_AGE: [(f64, [u8; 3]); 7] =
    [(0.0, [230, 60, 50]), (66.0, [245, 170, 60]), (252.0, [240, 230, 90]), (541.0, [110, 190, 120]), (1000.0, [60, 150, 200]), (2500.0, [70, 70, 170]), (4000.0, [50, 30, 80])];
/// When the lithosphere was last heated or reworked, Ma: hot reds while it is still warm
/// (under ~150 Ma), pale as it cools, blues for old, cold lithosphere.
pub(crate) const THERMOTECTONIC_AGE: [(f64, [u8; 3]); 6] =
    [(0.0, [200, 30, 30]), (50.0, [240, 120, 50]), (150.0, [245, 215, 120]), (450.0, [235, 235, 225]), (1000.0, [120, 170, 210]), (2500.0, [40, 50, 130])];
/// Stretching (β): unstretched crust white, deepening purples as rifts thin it.
pub(crate) const STRETCHING: [(f64, [u8; 3]); 4] = [(1.0, [245, 245, 245]), (1.5, [200, 170, 220]), (2.5, [140, 90, 180]), (4.0, [70, 30, 110])];
/// How long plate edges have run, Myr: dark where none, bright where long.
pub(crate) const BOUNDARY_AGE: [(f64, [u8; 3]); 4] = [(0.0, [30, 30, 40]), (10.0, [80, 140, 200]), (40.0, [230, 200, 90]), (100.0, [200, 60, 40])];
/// Plumes and upwellings: dark ground, bright where one rises.
pub(crate) const PLUMES: [(f64, [u8; 3]); 3] = [(0.0, [30, 30, 40]), (0.5, [200, 80, 30]), (1.0, [255, 220, 80])];
pub(crate) const RELIEF: [(f64, [u8; 3]); 7] =
    [(0.0, [38, 66, 58]), (50.0, [94, 134, 88]), (150.0, [178, 188, 116]), (400.0, [222, 182, 104]), (1000.0, [190, 108, 66]), (2000.0, [126, 56, 60]), (4000.0, [244, 236, 236])];
/// People on a square kilometre: wastes, foragers and herders, farms, crowded farms, towns.
pub(crate) const POPULATION: [(f64, [u8; 3]); 8] =
    [(0.0, [232, 230, 222]), (0.1, [222, 218, 196]), (1.0, [236, 214, 142]), (5.0, [240, 176, 88]), (15.0, [222, 112, 58]), (40.0, [168, 44, 60]), (150.0, [96, 18, 74]), (1000.0, [30, 6, 40])];
pub(crate) const TECHNOLOGY: [(f64, [u8; 3]); 6] = [(1.0, [150, 170, 110]), (2.0, [206, 170, 90]), (3.0, [170, 96, 60]), (4.0, [110, 110, 120]), (5.0, [70, 130, 190]), (6.0, [130, 90, 210])];
pub(crate) const CRUST_THICKNESS: [(f64, [u8; 3]); 6] = [(5.0, [40, 70, 150]), (20.0, [120, 170, 210]), (32.0, [235, 230, 200]), (42.0, [200, 170, 110]), (55.0, [170, 80, 50]), (70.0, [90, 20, 40])];
pub(crate) const SST_ANOMALY: [(f64, [u8; 3]); 5] = [(-8.0, [30, 60, 160]), (-3.0, [120, 170, 225]), (0.0, [245, 245, 245]), (3.0, [245, 170, 120]), (8.0, [170, 30, 30])];
pub(crate) const WARM_SHARE: [(f64, [u8; 3]); 5] = [(0.15, [180, 90, 40]), (0.35, [235, 200, 120]), (0.5, [240, 240, 230]), (0.65, [140, 200, 150]), (0.85, [40, 110, 160])];
/// The sea on the maps of people.
pub(crate) const PEOPLED_SEA: [u8; 3] = [196, 210, 222];
/// Land nobody has come to.
pub(crate) const EMPTY: [u8; 3] = [232, 230, 222];
/// Years since people came: none, a frontier, long settled.
pub(crate) const SETTLED: [(f64, [u8; 3]); 7] =
    [(0.0, EMPTY), (1.0, [252, 236, 160]), (500.0, [246, 196, 100]), (1500.0, [226, 134, 90]), (3000.0, [184, 82, 104]), (6000.0, [112, 48, 112]), (12_000.0, [44, 22, 74])];
/// Lakes (open and closed) and rivers (smallest and largest drawn) over the land.
pub(crate) const LAKE: [u8; 3] = [50, 110, 200];
pub(crate) const SALT_LAKE: [u8; 3] = [120, 170, 190];
pub(crate) const STREAM: [u8; 3] = [110, 160, 230];
pub(crate) const GREAT_RIVER: [u8; 3] = [10, 40, 150];

/// Wind speed: calm white to dark blue at `top`, m/s.
pub(crate) fn speed_stops(top: f64) -> [(f64, [u8; 3]); 4] {
    [(0.0, [235, 238, 245]), (top * 0.3, [170, 200, 230]), (top * 0.7, [70, 120, 200]), (top, [40, 40, 140])]
}

/// Current speed, m/s: stretched at the slow end, where gyres' broad legs flow at a tenth of
/// their western boundary currents' speed.
pub(crate) const CURRENT_SPEED: [(f64, [u8; 3]); 4] = [(0.0, [235, 238, 245]), (0.08, [170, 200, 230]), (0.3, [70, 120, 200]), (1.0, [40, 40, 140])];

/// What a render's colours mean, for a key beside it.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Legend {
    /// The classes the map shows: name and colour.
    Classes(Vec<(String, [u8; 3])>),
    /// Colours at values, in `units`.
    Ramp { stops: Vec<(f64, [u8; 3])>, units: &'static str },
}

/// The key to [`crate::render`]'s colours for product `p` (`sea` as there); `None` where the colours
/// only tell areas apart (plates, watersheds) or the product is missing.
#[must_use]
pub fn legend(p: ProductId, ctx: &Products, sea: bool) -> Option<Legend> {
    let ramp_of = |stops: &[(f64, [u8; 3])], units| Some(Legend::Ramp { stops: stops.to_vec(), units });
    let classes = |named: Vec<(String, [u8; 3])>| {
        let mut seen = std::collections::BTreeMap::new();
        for (n, c) in named {
            seen.entry(n).or_insert(c);
        }
        Some(Legend::Classes(seen.into_iter().collect()))
    };
    match ctx.get(p)? {
        // The sea's shallowest stop and the land's lowest meet at 0 m.
        ProductData::Elevation(_) | ProductData::RoughElevation(_) if sea => ramp_of(&[&ELEVATION_SEA[1..5], &ELEVATION_LAND[..]].concat(), "m"),
        ProductData::Elevation(f) | ProductData::RoughElevation(f) => {
            let k = dry_relief_scale(&f.values);
            ramp_of(&DRY_ELEVATION.map(|(v, c)| (v * k, c)), "m from the mean radius")
        }
        ProductData::CrustAge(_) => ramp_of(&CRUST_AGE, "Ma (continents greyed)"),
        ProductData::Temperature(_) => ramp_of(&TEMPERATURE, "°C"),
        ProductData::TemperatureRange(_) => ramp_of(&TEMPERATURE_RANGE, "K, warmest to coldest month"),
        ProductData::Precipitation(_) => ramp_of(&PRECIPITATION, "mm a year"),
        ProductData::RockAge(_) => ramp_of(&ROCK_AGE, "Ma"),
        ProductData::ThermotectonicAge(_) => ramp_of(&THERMOTECTONIC_AGE, "Ma since last heated"),
        ProductData::Stretching(_) => ramp_of(&STRETCHING, "β"),
        ProductData::Relief(_) => ramp_of(&RELIEF, "m from valley floor to peak within 20 km"),
        ProductData::Population(_) => ramp_of(&POPULATION, "people per km²"),
        ProductData::SettledYears(_) => ramp_of(&SETTLED, "years since people came"),
        ProductData::Technology(_) => ramp_of(&TECHNOLOGY, "1 tribal, 2 ancient, 3 medieval, 4 industrial, 5 modern, 6 beyond"),
        ProductData::CrustThickness(_) => ramp_of(&CRUST_THICKNESS, "km"),
        ProductData::Plumes(_) | ProductData::Upwellings(_) => ramp_of(&PLUMES, ""),
        ProductData::BoundaryAge(_) => ramp_of(&BOUNDARY_AGE, "Ma"),
        ProductData::SstAnomaly(_) => ramp_of(&SST_ANOMALY, "K from the zonal mean"),
        ProductData::PrecipitationWarmShare(_) => ramp_of(&WARM_SHARE, "share falling in the warm half-year"),
        ProductData::WindJan(_) | ProductData::WindJul(_) => ramp_of(&speed_stops(15.0), "m/s"),
        ProductData::OceanCurrents(_) => ramp_of(&CURRENT_SPEED, "m/s"),
        ProductData::CrustType(_) => classes(<geoforge_products::surface::CrustType as Category>::ALL.iter().map(|c| (c.name().to_string(), c.color())).collect()),
        ProductData::Lithology(pt) => classes(pt.table.rows.values().map(|r| (r.name.clone(), r.color)).collect()),
        ProductData::Biome(pt) => classes(pt.table.rows.values().map(|r| (r.name.clone(), r.color)).collect()),
        // A colour a family; its cultures are shades of it.
        ProductData::Cultures(pt) => classes(pt.table.rows.values().filter(|r| r.name == r.family).map(|r| (r.family.clone(), r.color)).collect()),
        // The faiths that spread, by name; the old ways are as many as the peoples.
        ProductData::Faiths(pt) => {
            let spread = pt.table.rows.values().filter(|r| r.spreads).map(|r| (r.name.clone(), r.color));
            classes(spread.chain([("Holy place".into(), towns::HOLY)]).collect())
        }
        ProductData::Features(_) => classes(crate::features::kinds()),
        ProductData::Provinces(pt) => classes(pt.table.rows.values().map(|r| (r.kind.name().to_string(), r.kind.color())).collect()),
        ProductData::Blocks(pt) => classes(pt.table.rows.values().map(|r| (r.kind.name().to_string(), r.kind.color())).collect()),
        ProductData::Lakes(_) | ProductData::Rivers(_) => {
            Some(Legend::Classes(vec![("Lake".into(), LAKE), ("Salt lake (no outlet)".into(), SALT_LAKE), ("Stream".into(), STREAM), ("Great river".into(), GREAT_RIVER)]))
        }
        placed => classes(pins(placed)?),
    }
}

/// What the marks of the places in `data` are, if it has such.
fn pins(data: &ProductData) -> Option<Vec<(String, [u8; 3])>> {
    Some(match data {
        ProductData::States(_) => vec![("Capital".into(), towns::CITY)],
        ProductData::Landmarks(_) => vec![("Fort".into(), towns::FORT), ("Holy place".into(), towns::HOLY)],
        ProductData::Passes(_) => towns::PASSES.iter().map(|(h, colour)| (h.told().into(), *colour)).collect(),
        ProductData::Settlements(_) | ProductData::Roads(_) => towns::LEGEND.iter().map(|&(name, colour)| (name.into(), colour)).collect(),
        ProductData::Deposits(t) => t.rows.values().map(|d| (d.kind.replace('_', " "), deposit_color(&d.kind))).collect(),
        _ => return None,
    })
}

/// The colour of `x` on `stops`, ascending.
#[must_use]
pub fn ramp(stops: &[(f64, [u8; 3])], x: f64) -> [u8; 3] {
    if x <= stops[0].0 {
        return stops[0].1;
    }
    for w in stops.windows(2) {
        let ((a, ca), (b, cb)) = (w[0], w[1]);
        if x <= b {
            let t = (x - a) / (b - a);
            return [0, 1, 2].map(|i| (f64::from(ca[i]) + t * (f64::from(cb[i]) - f64::from(ca[i]))).round() as u8);
        }
    }
    stops[stops.len() - 1].1
}

pub(crate) fn temperature_color(t: f64) -> [u8; 3] {
    ramp(&TEMPERATURE, t)
}

pub(crate) fn precip_color(p: f64) -> [u8; 3] {
    ramp(&PRECIPITATION, p)
}

pub(crate) fn age_color(a: f64) -> [u8; 3] {
    ramp(&CRUST_AGE, a)
}

pub(crate) fn shade(c: [u8; 3], k: f64) -> [u8; 3] {
    c.map(|v| (f64::from(v) * k).clamp(0.0, 255.0) as u8)
}

pub(crate) fn blend(a: [u8; 3], b: [u8; 3], t: f64) -> [u8; 3] {
    [0, 1, 2].map(|i| (f64::from(a[i]) * (1.0 - t) + f64::from(b[i]) * t).round() as u8)
}

/// Marker colour of a deposit kind.
pub(crate) fn deposit_color(kind: &str) -> [u8; 3] {
    match kind {
        "iron" => [170, 60, 30],
        "copper" => [20, 150, 140],
        "tin" => [110, 110, 120],
        "lead_zinc_silver" => [120, 140, 200],
        "gold" => [230, 180, 0],
        "coal" => [20, 20, 20],
        "salt" => [250, 250, 250],
        "peat" => [100, 70, 40],
        "gemstones" => [200, 40, 200],
        "diamonds" => [170, 235, 255],
        "toolstone" => [70, 90, 80],
        "sulfur" => [235, 235, 60],
        "saltpeter" => [225, 200, 170],
        "petroleum" => [60, 40, 90],
        "uranium" => [90, 220, 40],
        "aluminium" => [220, 110, 80],
        "nickel_chromium_platinum" => [90, 160, 110],
        "rare_earths" => [255, 130, 170],
        "lithium" => [130, 60, 255],
        "phosphate" => [160, 170, 90],
        "potash" => [255, 170, 120],
        _ => [255, 0, 0],
    }
}

/// A legend-free colour for an arbitrary index (used by tools).
#[must_use]
pub fn index_color(i: usize) -> [u8; 3] {
    hsv((i as f64 * 0.618_033_988_749_895).fract(), 0.6, 0.9)
}
