//! The ground of a local map: heights, streams, warmth, rain and what grows, some hundreds of
//! metres to a cell, drawn from what the world holds there and never stored.
//!
//! The [`guide`] tells the height at any point from the world's heights, relief and rivers. A
//! [`window`] of it is worn down by its rain ([`flow`]), so that valleys branch as real ones do,
//! and the world's climate is read off the heights that leaves.

pub mod flow;
pub mod guide;
pub mod reach;
pub mod window;

use geoforge_biomes::{BiomesParams, CellClimate, Earth, classify};
use geoforge_core::grid::Cell;
use geoforge_core::product::ProductId;
use geoforge_physics::runoff::{Year, runoff_mm};
use guide::Guide;
use rayon::prelude::*;
use window::Window;

/// More rain for each kilometre a place stands above the country about it, and the least and
/// most of it, against the country's.
const RAIN_PER_KM: f64 = 0.8;
const RAIN_RANGE: (f64, f64) = (0.6, 1.8);
/// From this flow a stream is drawn, m³/s.
pub const STREAM_M3_S: f32 = 0.05;
/// Flat ground this near water, m above it and km off, is wet.
const WET_M: f32 = 2.5;
const WET_SLOPE: f32 = 0.012;
const SECONDS_A_YEAR: f64 = 31_557_600.0;

/// What a cell is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Water {
    Dry,
    Sea,
    Lake,
    /// One of the world's rivers.
    River,
}

/// A map's ground, cell by cell.
pub struct Terrain {
    pub window: Window,
    /// Height, m; a lake's is its water's.
    pub height: Vec<f32>,
    pub water: Vec<Water>,
    /// Flow of the stream or river through each cell, m³/s.
    pub flow_m3_s: Vec<f32>,
    /// The next cell down for a stream's water.
    pub down: Vec<u32>,
    /// Steepest slope to a neighbour, rise over run.
    pub slope: Vec<f32>,
    /// How far the nearest water is, km: a stream, river or lake, not the sea.
    pub to_water_km: Vec<f32>,
    /// Mean temperature, °C, and the year's rain, mm.
    pub warmth: Vec<f32>,
    pub rain: Vec<f32>,
    /// What grows or would, were nobody there; `Ocean` and `Lake` on those.
    pub grows: Vec<Earth>,
    /// Flat ground beside a stream or river: marsh, or meadow where it is mown.
    pub wet: Vec<bool>,
    /// The world cell whose country each is ([`Guide::country`]).
    pub of: Vec<Cell>,
}

impl Terrain {
    /// The ground of `window`.
    #[must_use]
    pub fn make(guide: &Guide<'_>, window: Window) -> Self {
        let w = window;
        let n = w.len();
        let at: Vec<_> = (0..n).into_par_iter().map(|i| w.middle(i)).collect();
        let mut height: Vec<f32> = at.par_iter().map(|&p| guide.height(p) as f32).collect();
        let mut water: Vec<Water> = at
            .par_iter()
            .zip(&mut height)
            .map(|(&p, h)| {
                let lake = guide.lake(p);
                if let Some(level) = lake {
                    *h = level as f32;
                }
                if lake.is_some() {
                    Water::Lake
                } else if guide.wet && *h < 0.0 {
                    Water::Sea
                } else {
                    Water::Dry
                }
            })
            .collect();
        let rivers = run(guide, &w, &mut height, &mut water);
        let climate = Climate::read(guide, &at, &height);
        let area_m2 = (w.cell_km * 1000.0).powi(2);
        let runs_off: Vec<f32> = (0..n).into_par_iter().map(|i| if water[i] == Water::Dry { (climate.runs_off(i) / 1000.0 * area_m2 / SECONDS_A_YEAR) as f32 } else { 0.0 }).collect();
        let ends: std::collections::HashSet<usize> = guide.ends.iter().filter_map(|&p| w.cell(p)).collect();
        let mouth = |i: usize| water[i] != Water::Dry || ends.contains(&i);
        let drained = flow::wear(&w, &mut height, &mouth, &runs_off, &softness(guide, &at));
        let flow_m3_s: Vec<f32> = drained.flow_m3_s.iter().zip(&rivers).zip(&water).map(|((&own, &river), &is)| if is == Water::Dry { own } else { river }).collect();
        // Colder and wetter as high as it now stands.
        let climate = Climate::read(guide, &at, &height);
        let slope: Vec<f32> = (0..n).into_par_iter().map(|i| w.round(i).map(|(j, km)| (height[i] - height[j]).abs() / (1000.0 * km as f32)).fold(0.0, f32::max)).collect();
        let runs = |i: usize| matches!(water[i], Water::River | Water::Lake) || water[i] == Water::Dry && flow_m3_s[i] >= STREAM_M3_S;
        let to_water_km = w.distance(runs);
        let of: Vec<Cell> = at.par_iter().map(|&p| guide.country(p)).collect();
        let grows = (0..n).into_par_iter().map(|i| climate.grows(i, water[i], height[i], &at)).collect();
        let wet = bottoms(guide, &w, &height, &slope, &water, &flow_m3_s);
        Self {
            height,
            slope,
            to_water_km,
            warmth: climate.warmth.iter().map(|&t| t as f32).collect(),
            rain: climate.rain.iter().map(|&r| r as f32).collect(),
            grows,
            wet,
            of,
            flow_m3_s,
            down: drained.down,
            water,
            window: w,
        }
    }

    /// Whether cell `i` is dry land.
    #[must_use]
    pub fn land(&self, i: usize) -> bool {
        self.water[i] == Water::Dry
    }
}

/// Put the world's rivers on the map: each cell on a course is river at its bed. Returns their
/// flows.
fn run(guide: &Guide<'_>, w: &Window, height: &mut [f32], water: &mut [Water]) -> Vec<f32> {
    let mut flow = vec![0.0f32; w.len()];
    for course in &guide.courses {
        let spots: Vec<(f64, f64)> = course.reaches.iter().map(|r| w.position(r.at)).collect();
        for (k, pair) in spots.windows(2).enumerate() {
            let (a, b) = (pair[0], pair[1]);
            let far = |p: (f64, f64)| p.0 < -50.0 || p.1 < -50.0 || p.0 > w.width as f64 + 50.0 || p.1 > w.height as f64 + 50.0;
            if far(a) || far(b) {
                continue;
            }
            let steps = (2.0 * (a.0 - b.0).abs().max((a.1 - b.1).abs())).ceil().max(1.0) as usize;
            for s in 0..=steps {
                let t = s as f64 / steps as f64;
                let (x, y) = (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
                if x < 0.0 || y < 0.0 || x >= w.width as f64 || y >= w.height as f64 {
                    continue;
                }
                let i = y as usize * w.width + x as usize;
                let r = &course.reaches[k];
                if matches!(water[i], Water::Dry | Water::River) {
                    let first = water[i] == Water::Dry;
                    water[i] = Water::River;
                    height[i] = if first { r.bed_m as f32 } else { height[i].min(r.bed_m as f32) };
                    flow[i] = flow[i].max(r.flow_m3_s as f32);
                }
            }
        }
    }
    flow
}

/// How easily the rock at each point is worn, the middling rock 1.
fn softness(guide: &Guide<'_>, at: &[geoforge_core::geom::UnitVec3]) -> Vec<f32> {
    let Some(rocks) = guide.products.lithology() else { return vec![1.0; at.len()] };
    let soft = |c: Cell| rocks.row_at(c).map_or(1.0, |r| r.erodibility);
    let middling = {
        let mut all: Vec<f64> = rocks.table.rows.values().map(|r| r.erodibility).collect();
        all.sort_by(f64::total_cmp);
        all.get(all.len() / 2).copied().unwrap_or(1.0).max(1e-9)
    };
    at.par_iter().map(|&p| (soft(guide.country(p)) / middling).clamp(0.3, 3.0) as f32).collect()
}

/// Flat ground a little above the water it lies beside.
fn bottoms(guide: &Guide<'_>, w: &Window, height: &[f32], slope: &[f32], water: &[Water], flow: &[f32]) -> Vec<bool> {
    let uneven: Vec<f32> = (0..w.len()).into_par_iter().map(|i| guide.uneven(w.middle(i)) as f32).collect();
    // Within reach of the water by its size, spread cell by cell from it, here further and there less.
    let mut left: Vec<(f32, f32)> = (0..w.len())
        .map(|i| match water[i] {
            Water::River => (0.2 + 0.035 * flow[i].max(1.0).sqrt(), height[i]),
            Water::Dry if flow[i] >= STREAM_M3_S => (0.25 + 0.3 * flow[i].min(4.0).sqrt(), height[i]),
            Water::Lake => (0.5, height[i]),
            _ => (0.0, 0.0),
        })
        .collect();
    for i in (0..w.len()).chain((0..w.len()).rev()) {
        for (j, km) in w.round(i) {
            let (reach, level) = left[j];
            let km = km as f32 * uneven[i];
            if reach - km > left[i].0 && height[i] - level <= WET_M + 0.0005 * reach {
                left[i] = (reach - km, level);
            }
        }
    }
    (0..w.len()).map(|i| water[i] == Water::Dry && left[i].0 > 0.0 && slope[i] <= WET_SLOPE).collect()
}

/// The world's climate on a map's own heights.
struct Climate {
    warmth: Vec<f64>,
    range: Vec<f64>,
    rain: Vec<f64>,
    warm_share: Vec<f64>,
}

impl Climate {
    fn read(guide: &Guide<'_>, at: &[geoforge_core::geom::UnitVec3], height: &[f32]) -> Self {
        // Where the ground's heights are read, so that no border of the climate's runs straight.
        let at: Vec<_> = at.par_iter().map(|&p| guide.bent(p)).collect();
        let on = |id: ProductId, else_: f64| -> Vec<f64> { at.par_iter().map(|&p| guide.read_at(id, p, Some(false)).unwrap_or(else_)).collect() };
        let above = |stood: &[f64], i: usize| (f64::from(height[i]) - stood[i].max(0.0)).max(-stood[i].max(0.0)) / 1000.0;
        let lie = on(ProductId::Elevation, 0.0);
        // The world's warmth is told for its ground before the rivers cut it.
        let uncut = if guide.products.contains(ProductId::RoughElevation) { on(ProductId::RoughElevation, 0.0) } else { lie.clone() };
        let (mut warmth, mut rain) = (on(ProductId::Temperature, 0.0), on(ProductId::Precipitation, 0.0));
        for i in 0..at.len() {
            warmth[i] -= guide.lapse * above(&uncut, i);
            rain[i] *= (1.0 + RAIN_PER_KM * above(&lie, i)).clamp(RAIN_RANGE.0, RAIN_RANGE.1);
        }
        Self { warmth, rain, range: on(ProductId::TemperatureRange, 0.0), warm_share: on(ProductId::PrecipitationWarmShare, 0.5) }
    }

    /// What a year runs off at `i`, mm.
    fn runs_off(&self, i: usize) -> f64 {
        runoff_mm(&Year { mean_c: self.warmth[i], range_c: self.range[i], rain_mm: self.rain[i], warm_share: self.warm_share[i] })
    }

    fn grows(&self, i: usize, water: Water, height: f32, at: &[geoforge_core::geom::UnitVec3]) -> Earth {
        match water {
            Water::Sea => Earth::Ocean,
            Water::Lake => Earth::Lake,
            Water::Dry | Water::River => classify(
                &CellClimate {
                    t_mean: self.warmth[i],
                    t_range: self.range[i],
                    precip_mm: self.rain[i],
                    elevation_m: f64::from(height),
                    lat_deg: at[i].to_lat_lon().lat_deg,
                    warm_share: self.warm_share[i],
                },
                &BiomesParams::default(),
            ),
        }
    }
}
