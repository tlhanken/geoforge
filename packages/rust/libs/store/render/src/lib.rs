//! Preview renders (RGB PNG) of products, for looking at a world rather than editing it.
//! Renders use other products for context when present: hillshade from elevation under
//! biomes, rivers and lakes drawn over the land, plate outlines over plates.
//!
//! | Module | Renders |
//! |---|---|
//! | (here) | stored products |
//! | [`maps`] | derived views: class maps, chance maps, quantity maps with contours |
//! | [`overlay`] | coastlines, rivers and lakes, plate boundaries, to lay over any map |
//! | [`sky`] | star charts |
//! | [`weather`] | weather maps |

mod globe;
pub mod maps;
pub mod overlay;
pub mod sky;
pub mod weather;

pub use globe::render_globe;
pub use maps::{CLASS_SEA, Gray16, chance_legend, gray_chances, gray_quantity, quantity_legend, render_chances, render_classes, render_quantity};
pub use sky::{SkyChart, SkyPatch, SkyPoint, render_sky, render_sky_key, star_rgb};
pub use weather::render_weather;

mod towns;

use geoforge_body::BodyClass;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::product::ProductId;
use geoforge_products::surface::{Category, hsv, key_color};
use geoforge_products::{ProductData, Products};
use geoforge_store::{Result, StoreError};
use image::{Rgb, RgbImage};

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

const DRY_ELEVATION: [(f64, [u8; 3]); 8] = [
    (-9000.0, [30, 20, 90]),
    (-5000.0, [50, 90, 190]),
    (-2000.0, [70, 170, 200]),
    (0.0, [110, 190, 110]),
    (2000.0, [220, 200, 90]),
    (5000.0, [200, 120, 60]),
    (9000.0, [150, 80, 60]),
    (16000.0, [250, 245, 240]),
];
const TEMPERATURE: [(f64, [u8; 3]); 8] =
    [(-45.0, [60, 0, 110]), (-25.0, [40, 70, 200]), (-10.0, [90, 160, 230]), (0.0, [210, 235, 250]), (10.0, [250, 240, 160]), (20.0, [250, 170, 60]), (28.0, [220, 70, 30]), (35.0, [130, 0, 20])];
const TEMPERATURE_RANGE: [(f64, [u8; 3]); 5] = [(0.0, [240, 240, 250]), (10.0, [150, 200, 240]), (25.0, [240, 200, 90]), (45.0, [200, 60, 40]), (70.0, [90, 0, 40])];
const PRECIPITATION: [(f64, [u8; 3]); 7] =
    [(0.0, [150, 90, 40]), (200.0, [220, 190, 120]), (500.0, [235, 235, 170]), (1000.0, [120, 200, 110]), (2000.0, [30, 140, 90]), (3500.0, [20, 90, 160]), (6000.0, [40, 20, 120])];
const CRUST_AGE: [(f64, [u8; 3]); 7] =
    [(0.0, [220, 40, 40]), (20.0, [250, 160, 40]), (60.0, [240, 230, 80]), (120.0, [80, 190, 110]), (180.0, [40, 110, 190]), (400.0, [70, 40, 130]), (2500.0, [40, 30, 60])];
const ROCK_AGE: [(f64, [u8; 3]); 7] =
    [(0.0, [230, 60, 50]), (66.0, [245, 170, 60]), (252.0, [240, 230, 90]), (541.0, [110, 190, 120]), (1000.0, [60, 150, 200]), (2500.0, [70, 70, 170]), (4000.0, [50, 30, 80])];
/// When the lithosphere was last heated or reworked, Ma: hot reds while it is still warm
/// (under ~150 Ma), pale as it cools, blues for old, cold lithosphere.
const THERMOTECTONIC_AGE: [(f64, [u8; 3]); 6] = [(0.0, [200, 30, 30]), (50.0, [240, 120, 50]), (150.0, [245, 215, 120]), (450.0, [235, 235, 225]), (1000.0, [120, 170, 210]), (2500.0, [40, 50, 130])];
/// Stretching (β): unstretched crust white, deepening purples as rifts thin it.
const STRETCHING: [(f64, [u8; 3]); 4] = [(1.0, [245, 245, 245]), (1.5, [200, 170, 220]), (2.5, [140, 90, 180]), (4.0, [70, 30, 110])];
/// Crust thickness, km: ocean floor, stretched margins, plains, cratons, ranges, plateaus.
/// How long plate edges have run, Myr: dark where none, bright where long.
const BOUNDARY_AGE: [(f64, [u8; 3]); 4] = [(0.0, [30, 30, 40]), (10.0, [80, 140, 200]), (40.0, [230, 200, 90]), (100.0, [200, 60, 40])];
/// Plumes and upwellings: dark ground, bright where one rises.
const PLUMES: [(f64, [u8; 3]); 3] = [(0.0, [30, 30, 40]), (0.5, [200, 80, 30]), (1.0, [255, 220, 80])];
const RELIEF: [(f64, [u8; 3]); 7] =
    [(0.0, [38, 66, 58]), (50.0, [94, 134, 88]), (150.0, [178, 188, 116]), (400.0, [222, 182, 104]), (1000.0, [190, 108, 66]), (2000.0, [126, 56, 60]), (4000.0, [244, 236, 236])];
/// People on a square kilometre: wastes, foragers and herders, farms, crowded farms, towns.
const POPULATION: [(f64, [u8; 3]); 8] =
    [(0.0, [232, 230, 222]), (0.1, [222, 218, 196]), (1.0, [236, 214, 142]), (5.0, [240, 176, 88]), (15.0, [222, 112, 58]), (40.0, [168, 44, 60]), (150.0, [96, 18, 74]), (1000.0, [30, 6, 40])];
const TECHNOLOGY: [(f64, [u8; 3]); 6] = [(1.0, [150, 170, 110]), (2.0, [206, 170, 90]), (3.0, [170, 96, 60]), (4.0, [110, 110, 120]), (5.0, [70, 130, 190]), (6.0, [130, 90, 210])];
const CRUST_THICKNESS: [(f64, [u8; 3]); 6] = [(5.0, [40, 70, 150]), (20.0, [120, 170, 210]), (32.0, [235, 230, 200]), (42.0, [200, 170, 110]), (55.0, [170, 80, 50]), (70.0, [90, 20, 40])];
const SST_ANOMALY: [(f64, [u8; 3]); 5] = [(-8.0, [30, 60, 160]), (-3.0, [120, 170, 225]), (0.0, [245, 245, 245]), (3.0, [245, 170, 120]), (8.0, [170, 30, 30])];
const WARM_SHARE: [(f64, [u8; 3]); 5] = [(0.15, [180, 90, 40]), (0.35, [235, 200, 120]), (0.5, [240, 240, 230]), (0.65, [140, 200, 150]), (0.85, [40, 110, 160])];
/// The sea on the maps of people.
const PEOPLED_SEA: [u8; 3] = [196, 210, 222];
/// Land nobody has come to.
const EMPTY: [u8; 3] = [232, 230, 222];
/// Years since people came: none, a frontier, long settled.
const SETTLED: [(f64, [u8; 3]); 7] =
    [(0.0, EMPTY), (1.0, [252, 236, 160]), (500.0, [246, 196, 100]), (1500.0, [226, 134, 90]), (3000.0, [184, 82, 104]), (6000.0, [112, 48, 112]), (12_000.0, [44, 22, 74])];
/// Lakes (open and closed) and rivers (smallest and largest drawn) over the land.
const LAKE: [u8; 3] = [50, 110, 200];
const SALT_LAKE: [u8; 3] = [120, 170, 190];
const STREAM: [u8; 3] = [110, 160, 230];
const GREAT_RIVER: [u8; 3] = [10, 40, 150];

/// Wind speed: calm white to dark blue at `top`, m/s.
fn speed_stops(top: f64) -> [(f64, [u8; 3]); 4] {
    [(0.0, [235, 238, 245]), (top * 0.3, [170, 200, 230]), (top * 0.7, [70, 120, 200]), (top, [40, 40, 140])]
}

/// Current speed, m/s: stretched at the slow end, where gyres' broad legs flow at a tenth of
/// their western boundary currents' speed.
const CURRENT_SPEED: [(f64, [u8; 3]); 4] = [(0.0, [235, 238, 245]), (0.08, [170, 200, 230]), (0.3, [70, 120, 200]), (1.0, [40, 40, 140])];

/// What a render's colours mean, for a key beside it.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Legend {
    /// The classes the map shows: name and colour.
    Classes(Vec<(String, [u8; 3])>),
    /// Colours at values, in `units`.
    Ramp { stops: Vec<(f64, [u8; 3])>, units: &'static str },
}

/// The key to [`render`]'s colours for product `p` (`sea` as there); `None` where the colours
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
        ProductData::Provinces(pt) => classes(pt.table.rows.values().map(|r| (r.kind.name().to_string(), r.kind.color())).collect()),
        ProductData::Blocks(pt) => classes(pt.table.rows.values().map(|r| (r.kind.name().to_string(), r.kind.color())).collect()),
        ProductData::Lakes(_) | ProductData::Rivers(_) => {
            Some(Legend::Classes(vec![("Lake".into(), LAKE), ("Salt lake (no outlet)".into(), SALT_LAKE), ("Stream".into(), STREAM), ("Great river".into(), GREAT_RIVER)]))
        }
        ProductData::Settlements(_) | ProductData::Roads(_) => classes(towns::LEGEND.iter().map(|&(name, colour)| (name.into(), colour)).collect()),
        ProductData::Deposits(t) => classes(t.rows.values().map(|d| (d.kind.replace('_', " "), deposit_color(&d.kind))).collect()),
        _ => None,
    }
}

fn ramp(stops: &[(f64, [u8; 3])], x: f64) -> [u8; 3] {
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

fn temperature_color(t: f64) -> [u8; 3] {
    ramp(&TEMPERATURE, t)
}

fn precip_color(p: f64) -> [u8; 3] {
    ramp(&PRECIPITATION, p)
}

fn age_color(a: f64) -> [u8; 3] {
    ramp(&CRUST_AGE, a)
}

fn shade(c: [u8; 3], k: f64) -> [u8; 3] {
    c.map(|v| (f64::from(v) * k).clamp(0.0, 255.0) as u8)
}

fn blend(a: [u8; 3], b: [u8; 3], t: f64) -> [u8; 3] {
    [0, 1, 2].map(|i| (f64::from(a[i]) * (1.0 - t) + f64::from(b[i]) * t).round() as u8)
}

/// Hillshade factor per cell (≈0.6–1.25), light from the north-west.
fn hillshade(grid: &AnyGrid, elev: &[f32], radius_km: f64, exaggeration: f64) -> Vec<f64> {
    let Some(eq) = grid.as_equirect() else { return vec![1.0; elev.len()] };
    let (w, h) = (eq.width(), eq.height());
    let dy_m = eq.lat_res_deg().to_radians() * radius_km * 1000.0;
    let mut out = vec![1.0; elev.len()];
    for y in 0..h {
        let (lat, _) = eq.lat_lon_xy(0, y);
        let dx_m = (eq.lon_res_deg().to_radians() * radius_km * 1000.0 * lat.to_radians().cos()).max(dy_m * 0.05);
        for x in 0..w {
            let at = |xx: i64, yy: i64| {
                let yy = yy.clamp(0, i64::from(h) - 1) as u32;
                let xx = xx.rem_euclid(i64::from(w)) as u32;
                f64::from(elev[eq.cell(xx, yy) as usize].max(0.0))
            };
            let (xi, yi) = (i64::from(x), i64::from(y));
            let gx = (at(xi + 1, yi) - at(xi - 1, yi)) / (2.0 * dx_m) * exaggeration;
            let gy = (at(xi, yi + 1) - at(xi, yi - 1)) / (2.0 * dy_m) * exaggeration;
            // Normal (-gx, gy, 1) with y pointing south; light from NW, 45° up.
            let n = (gx * gx + gy * gy + 1.0).sqrt();
            let (lx, ly, lz) = (-0.5f64, -0.5f64, std::f64::consts::FRAC_1_SQRT_2);
            let d = (-gx * lx + gy * ly + lz) / n;
            out[eq.cell(x, y) as usize] = (0.35 + 0.9 * d).clamp(0.55, 1.25);
        }
    }
    out
}

/// `img` as a PNG, quickly compressed.
///
/// # Errors
/// If it cannot be encoded.
pub fn png(img: &image::DynamicImage) -> Result<Vec<u8>> {
    use image::ImageEncoder;
    let mut out = Vec::new();
    let fast = image::codecs::png::PngEncoder::new_with_quality(&mut out, image::codecs::png::CompressionType::Fast, image::codecs::png::FilterType::Sub);
    fast.write_image(img.as_bytes(), img.width(), img.height(), img.color())?;
    Ok(out)
}

fn image_of(grid: GridSpec, px: impl Fn(usize) -> [u8; 3]) -> Result<RgbImage> {
    let GridSpec::Equirect { width, height } = grid else {
        return Err(StoreError::Invalid("renders need an equirectangular grid".into()));
    };
    let mut img = RgbImage::new(width, height);
    for (i, p) in img.pixels_mut().enumerate() {
        *p = Rgb(px(i));
    }
    Ok(img)
}

/// Render one product, using `ctx` for context layers. `None` for products with no raster.
///
/// # Errors
/// For grids without a raster form.
/// Render a product. `sea`: the world has surface water, so ground below 0 m is sea; on a
/// dry world elevation is relative to the mean radius and every cell is land.
/// `class` picks the cloud palette of a giant.
pub fn render(p: ProductId, ctx: &Products, grid: &AnyGrid, radius_km: f64, sea: bool, class: BodyClass) -> Result<Option<RgbImage>> {
    // The rough heightmap is shaded by itself; everything else by the final heightmap.
    let elev = if p == ProductId::RoughElevation { ctx.rough_elevation() } else { ctx.elevation().or(ctx.rough_elevation()) }.map(|f| f.values.as_slice());
    let canvas = Canvas { grid, elev, shade: elev.map(|e| hillshade(grid, e, radius_km, 12.0)), sea };
    let Some(data) = ctx.get(p) else { return Ok(None) };
    let Some(mut img) = canvas.base(p, data, ctx, class)? else { return Ok(None) };
    // Overlays.
    if matches!(p, ProductId::Plates | ProductId::CrustAge | ProductId::Provinces)
        && let Some(pt) = ctx.plates()
    {
        outlines(&mut img, grid, |a, b| pt.owner.values[a as usize] != pt.owner.values[b as usize]);
    }
    if let ProductData::Cultures(pt) = data {
        outlines(&mut img, grid, |a, b| {
            let (a, b) = (pt.owner.values[a as usize], pt.owner.values[b as usize]);
            a != b && a != 0 && b != 0
        });
    }
    if matches!(p, ProductId::Biome | ProductId::Rivers | ProductId::Lakes | ProductId::Elevation | ProductId::Watersheds | ProductId::Precipitation) {
        water_overlay(&mut img, grid, ctx, if p == ProductId::Rivers { 1 } else { 3 });
    }
    Ok(Some(img))
}

/// A map being drawn: its grid, its heights and their hillshade, and whether low ground is sea.
struct Canvas<'a> {
    grid: &'a AnyGrid,
    elev: Option<&'a [f32]>,
    shade: Option<Vec<f64>>,
    sea: bool,
}

impl Canvas<'_> {
    fn is_sea(&self, i: usize) -> bool {
        self.sea && self.elev.is_some_and(|e| e[i] < 0.0)
    }

    /// Colour `c` hillshaded, on land.
    fn lit(&self, i: usize, c: [u8; 3]) -> [u8; 3] {
        match &self.shade {
            Some(s) if !self.is_sea(i) => shade(c, s[i]),
            _ => c,
        }
    }

    /// The product's own picture, before overlays; `None` for products with no raster.
    fn base(&self, p: ProductId, data: &ProductData, ctx: &Products, class: BodyClass) -> Result<Option<RgbImage>> {
        let spec = self.grid.spec();
        let img = match data {
            ProductData::Elevation(f) | ProductData::RoughElevation(f) => self.elevation(&f.values)?,
            ProductData::CrustAge(f) => crust_age(spec, &f.values, ctx)?,
            ProductData::Temperature(f) => image_of(spec, |i| self.lit(i, temperature_color(f64::from(f.values[i]))))?,
            ProductData::TemperatureRange(f) => image_of(spec, |i| self.lit(i, ramp(&TEMPERATURE_RANGE, f64::from(f.values[i]))))?,
            ProductData::Precipitation(f) => image_of(spec, |i| {
                let c = precip_color(f64::from(f.values[i]));
                if self.is_sea(i) { blend(c, [30, 40, 70], 0.55) } else { self.lit(i, c) }
            })?,
            ProductData::CrustType(f) => image_of(spec, |i| f.values[i].color())?,
            ProductData::Lithology(_) | ProductData::Biome(_) | ProductData::Plates(_) | ProductData::Blocks(_) | ProductData::Provinces(_) | ProductData::Watersheds(_) | ProductData::Cultures(_) => {
                return self.regions(data);
            }
            ProductData::RockAge(_)
            | ProductData::ThermotectonicAge(_)
            | ProductData::Stretching(_)
            | ProductData::CrustThickness(_)
            | ProductData::Plumes(_)
            | ProductData::Upwellings(_)
            | ProductData::BoundaryAge(_) => return self.plain(data),
            ProductData::Population(f) => image_of(spec, |i| if self.is_sea(i) { PEOPLED_SEA } else { ramp(&POPULATION, f64::from(f.values[i])) })?,
            ProductData::SettledYears(f) => image_of(spec, |i| if self.is_sea(i) { PEOPLED_SEA } else { ramp(&SETTLED, f64::from(f.values[i])) })?,
            ProductData::Technology(f) => image_of(spec, |i| {
                if self.is_sea(i) {
                    PEOPLED_SEA
                } else if ctx.settled_years().is_some_and(|y| y.values[i] <= 0.0) {
                    EMPTY
                } else {
                    ramp(&TECHNOLOGY, f64::from(f.values[i]))
                }
            })?,
            ProductData::Relief(f) => image_of(spec, |i| if self.is_sea(i) { [40, 50, 75] } else { ramp(&RELIEF, f64::from(f.values[i])) })?,
            ProductData::SstAnomaly(f) => image_of(spec, |i| if self.is_sea(i) { ramp(&SST_ANOMALY, f64::from(f.values[i])) } else { [215, 210, 200] })?,
            ProductData::PrecipitationWarmShare(f) => image_of(spec, |i| if self.is_sea(i) { [40, 50, 75] } else { self.lit(i, ramp(&WARM_SHARE, f64::from(f.values[i]))) })?,
            ProductData::WindJan(f) | ProductData::WindJul(f) | ProductData::OceanCurrents(f) => self.flow(&f.values, p == ProductId::OceanCurrents)?,
            // Drawn as an overlay on the elevation map. On a dry world ground under the
            // datum is land too (Titan's lowlands).
            ProductData::Lakes(_) | ProductData::Rivers(_) => self.backdrop([190, 205, 220], |v| blend(elevation_color(v), [235, 235, 235], 0.6))?,
            ProductData::CloudBands(f) => cloud_bands(spec, &f.values, class)?,
            ProductData::ZonalWind(f) => zonal_wind(spec, &f.values)?,
            ProductData::Deposits(t) => {
                // Markers over the land, coloured by what they yield.
                let mut img = self.backdrop([200, 212, 225], |v| blend(dry_elevation_color(v), [235, 235, 235], 0.5))?;
                deposit_markers(&mut img, t);
                img
            }
            // Roads under towns under cities, over the land.
            ProductData::Settlements(_) | ProductData::Roads(_) => {
                let mut img = self.backdrop([206, 217, 228], |v| blend(dry_elevation_color(v), [244, 243, 238], 0.72))?;
                towns::draw(&mut img, ctx, p == ProductId::Settlements);
                img
            }
            ProductData::TectonicEvents(_) | ProductData::GeologyEvents(_) | ProductData::PastEvents(_) | ProductData::DriftPast(_) => return Ok(None),
        };
        Ok(Some(img))
    }

    /// A field of the crust or the mantle: its ramp and nothing else.
    fn plain(&self, data: &ProductData) -> Result<Option<RgbImage>> {
        let (stops, f): (&[(f64, [u8; 3])], _) = match data {
            ProductData::RockAge(f) => (&ROCK_AGE, f),
            ProductData::ThermotectonicAge(f) => (&THERMOTECTONIC_AGE, f),
            ProductData::Stretching(f) => (&STRETCHING, f),
            ProductData::CrustThickness(f) => (&CRUST_THICKNESS, f),
            ProductData::Plumes(f) | ProductData::Upwellings(f) => (&PLUMES, f),
            ProductData::BoundaryAge(f) => (&BOUNDARY_AGE, f),
            _ => return Ok(None),
        };
        image_of(self.grid.spec(), |i| ramp(stops, f64::from(f.values[i]))).map(Some)
    }

    /// A partition's picture: each region or class in its colour.
    fn regions(&self, data: &ProductData) -> Result<Option<RgbImage>> {
        let spec = self.grid.spec();
        let img = match data {
            ProductData::Lithology(pt) => image_of(spec, |i| self.lit(i, pt.row_at(i as u32).map_or([30, 30, 30], |r| r.color))),
            ProductData::Biome(pt) => image_of(spec, |i| self.lit(i, pt.row_at(i as u32).map_or([30, 30, 30], |r| r.color))),
            ProductData::Plates(pt) => image_of(spec, |i| key_color(pt.owner.values[i])),
            // Each block in its kind's colour, tinted so neighbours tell apart; no block is sea.
            ProductData::Blocks(pt) => image_of(spec, |i| pt.row_at(i as u32).map_or([20, 30, 60], |b| blend(b.kind.color(), key_color(pt.owner.values[i]), 0.35))),
            ProductData::Provinces(pt) => image_of(spec, |i| pt.row_at(i as u32).map_or([30, 30, 30], |prov| prov.kind.color())),
            ProductData::Cultures(pt) => image_of(spec, |i| match pt.row_at(i as u32) {
                Some(r) => r.color,
                None if self.is_sea(i) => PEOPLED_SEA,
                None => EMPTY,
            }),
            ProductData::Watersheds(pt) => image_of(spec, |i| match pt.owner.values[i] {
                0 => [20, 30, 60],
                k => self.lit(i, key_color(k)),
            }),
            _ => return Ok(None),
        };
        img.map(Some)
    }

    /// Heights: by the sea's palette on a wet world, else relative to the world's own relief.
    fn elevation(&self, values: &[f32]) -> Result<RgbImage> {
        let spec = self.grid.spec();
        if self.sea {
            image_of(spec, |i| self.lit(i, elevation_color(f64::from(values[i]))))
        } else {
            let k = dry_relief_scale(values);
            image_of(spec, |i| self.lit(i, dry_elevation_color(f64::from(values[i]) / k)))
        }
    }

    /// A pale backdrop for markers and overlays: `sea` on the sea, the land as `land(height)`,
    /// hillshaded; plain pale grey without heights.
    fn backdrop(&self, sea: [u8; 3], land: impl Fn(f64) -> [u8; 3]) -> Result<RgbImage> {
        let spec = self.grid.spec();
        match self.elev {
            Some(e) => image_of(spec, |i| {
                let v = f64::from(e[i]);
                let c = if self.is_sea(i) { sea } else { land(v.max(0.0)) };
                self.lit(i, c)
            }),
            None => image_of(spec, |_| [235, 235, 235]),
        }
    }

    /// Winds or ocean currents: speed by colour (land muted), with arrows.
    fn flow(&self, values: &[[f32; 2]], ocean: bool) -> Result<RgbImage> {
        let top = if ocean { 1.0 } else { 15.0 };
        let mut img = image_of(self.grid.spec(), |i| {
            let v = values[i];
            let sp = f64::from(v[0]).hypot(f64::from(v[1]));
            let base = if ocean { ramp(&CURRENT_SPEED, sp) } else { ramp(&speed_stops(top), sp) };
            match (self.is_sea(i), ocean) {
                (true, _) => base,
                (false, true) => [200, 195, 180],
                (false, false) => blend(base, [180, 170, 150], 0.35),
            }
        })?;
        arrows(&mut img, self.grid, values, top);
        Ok(img)
    }
}

/// Crust age, continental crust greyed.
fn crust_age(spec: GridSpec, age: &[f32], ctx: &Products) -> Result<RgbImage> {
    let ct = ctx.crust_type();
    image_of(spec, |i| {
        let c = age_color(f64::from(age[i]));
        match ct {
            Some(ct) if ct.values[i].to_u8() == 1 => blend(c, [128, 128, 128], 0.55),
            _ => c,
        }
    })
}

/// A giant's cloud bands, in an ice giant's blues or a gas giant's browns.
fn cloud_bands(spec: GridSpec, bands: &[f32], class: BodyClass) -> Result<RgbImage> {
    let stops: &[(f64, [u8; 3])] = if class == BodyClass::IceGiant {
        &[(0.0, [60, 110, 175]), (0.5, [130, 190, 225]), (1.0, [215, 240, 250])]
    } else {
        &[(0.0, [120, 70, 45]), (0.35, [175, 120, 80]), (0.6, [220, 195, 160]), (1.0, [250, 245, 232])]
    };
    image_of(spec, |i| ramp(stops, f64::from(bands[i])))
}

/// Zonal wind, westward blue to eastward red, scaled to the fastest.
fn zonal_wind(spec: GridSpec, wind: &[f32]) -> Result<RgbImage> {
    let top = wind.iter().fold(1.0_f32, |m, v| m.max(v.abs()));
    image_of(spec, |i| ramp(&[(-1.0, [40, 70, 170]), (0.0, [240, 240, 240]), (1.0, [180, 40, 40])], f64::from(wind[i] / top)))
}

/// A marker at each deposit, coloured by what it yields, ringed in dark grey.
fn deposit_markers(img: &mut RgbImage, t: &geoforge_core::shapes::Table<geoforge_products::surface::GiantDeposit>) {
    let (w, h) = (img.width() as i64, img.height() as i64);
    let r = (w / 400).max(2);
    for d in t.rows.values() {
        let x0 = ((d.lon_deg + 180.0) / 360.0 * w as f64) as i64;
        let y0 = ((90.0 - d.lat_deg) / 180.0 * h as f64) as i64;
        for dy in -r - 1..=r + 1 {
            for dx in -r - 1..=r + 1 {
                let d2 = dx * dx + dy * dy;
                let y = y0 + dy;
                if d2 > (r + 1) * (r + 1) || !(0..h).contains(&y) {
                    continue;
                }
                let col = if d2 > r * r { [30, 30, 30] } else { deposit_color(&d.kind) };
                img.put_pixel((x0 + dx).rem_euclid(w) as u32, y as u32, Rgb(col));
            }
        }
    }
}

/// The lines between neighbours that are `apart`, drawn dark.
fn outlines(img: &mut RgbImage, grid: &AnyGrid, apart: impl Fn(Cell, Cell) -> bool) {
    for c in grid.cells() {
        if grid.neighbors(c).iter().any(|nb| nb > c && apart(c, nb)) {
            put(img, grid, c, [20, 20, 20]);
        }
    }
}

/// Lakes (salt lakes apart) and rivers of Strahler order `min_order` and up, larger ones
/// darker.
fn water_overlay(img: &mut RgbImage, grid: &AnyGrid, ctx: &Products, min_order: u8) {
    if let Some(lk) = ctx.lakes() {
        for (c, &o) in lk.owner.values.iter().enumerate() {
            if o != 0 {
                let col = match lk.table.get(geoforge_core::key::Key(u64::from(o))) {
                    Some(l) if l.endorheic => SALT_LAKE,
                    _ => LAKE,
                };
                put(img, grid, c as u32, col);
            }
        }
    }
    if let Some(rv) = ctx.rivers() {
        for e in &rv.edges {
            if e.attrs.strahler_order < min_order {
                continue;
            }
            let t = (f64::from(e.attrs.strahler_order) - f64::from(min_order)) / 6.0;
            let col = blend(STREAM, GREAT_RIVER, t.clamp(0.0, 1.0));
            for k in [e.from, e.to] {
                if let Some(n) = rv.nodes.get(k) {
                    put(img, grid, n.cell, col);
                }
            }
        }
    }
}

/// Marker colour of a deposit kind.
fn deposit_color(kind: &str) -> [u8; 3] {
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

/// Sparse direction arrows over a vector field.
fn arrows(img: &mut RgbImage, grid: &AnyGrid, v: &[[f32; 2]], top: f64) {
    let Some(eq) = grid.as_equirect() else { return };
    let (w, h) = (eq.width(), eq.height());
    let step = (w / 48).max(10);
    let mut y = step / 2;
    while y < h {
        let mut x = step / 2;
        while x < w {
            let c = eq.cell(x, y) as usize;
            let (u, n) = (f64::from(v[c][0]), f64::from(v[c][1]));
            let sp = u.hypot(n);
            if sp > top * 0.03 {
                let len = (f64::from(step) * 0.8) * (sp / top).clamp(0.45, 1.0);
                let (dx, dy) = (u / sp * len, -n / sp * len);
                let (x0, y0) = (f64::from(x) - dx / 2.0, f64::from(y) - dy / 2.0);
                let steps = len.ceil() as i32 * 2;
                for k in 0..=steps {
                    let t = f64::from(k) / f64::from(steps);
                    let (px, py) = (x0 + dx * t, y0 + dy * t);
                    if px >= 0.0 && py >= 0.0 && (px as u32) < w && (py as u32) < h {
                        img.put_pixel(px as u32, py as u32, Rgb([20, 20, 30]));
                    }
                }
                // Head: a small dot at the downstream end.
                let (hx, hy) = (x0 + dx, y0 + dy);
                for (ox, oy) in [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)] {
                    let (px, py) = (hx as i64 + ox, hy as i64 + oy);
                    if px >= 0 && py >= 0 && (px as u32) < w && (py as u32) < h {
                        img.put_pixel(px as u32, py as u32, Rgb([200, 30, 30]));
                    }
                }
            }
            x += step;
        }
        y += step;
    }
}

fn put(img: &mut RgbImage, grid: &AnyGrid, c: u32, col: [u8; 3]) {
    if let Some(eq) = grid.as_equirect() {
        let (x, y) = eq.xy(c);
        img.put_pixel(x, y, Rgb(col));
    }
}

/// A legend-free colour for an arbitrary index (used by tools).
#[must_use]
pub fn index_color(i: usize) -> [u8; 3] {
    hsv((i as f64 * 0.618_033_988_749_895).fract(), 0.6, 0.9)
}

/// Downscale an image by an integer factor (box filter), for quick looks.
#[must_use]
pub fn downscale(img: &RgbImage, f: u32) -> RgbImage {
    if f <= 1 {
        return img.clone();
    }
    let (w, h) = (img.width() / f, img.height() / f);
    let mut out = RgbImage::new(w, h);
    for y in 0..h {
        for x in 0..w {
            let mut s = [0u32; 3];
            for dy in 0..f {
                for dx in 0..f {
                    let p = img.get_pixel(x * f + dx, y * f + dy).0;
                    for i in 0..3 {
                        s[i] += u32::from(p[i]);
                    }
                }
            }
            out.put_pixel(x, y, Rgb(s.map(|v| (v / (f * f)) as u8)));
        }
    }
    out
}
