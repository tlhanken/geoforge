//! The map as a picture: the lie of the land in light and shade, what grows and what is sown,
//! and the waters.

use crate::{LocalMap, Run, eased};
use geoforge_biomes::Earth;
use geoforge_core::seed::{mix, unit};
use geoforge_local_country::land::{Use, wooded};
use geoforge_local_country::ways::Rank;
use geoforge_local_terrain::{STREAM_M3_S, Water};
use geoforge_surface_common::noise::TerrainNoise;
use image::{Rgb, RgbImage};
use rayon::prelude::*;

/// Points of the picture to a cell of the map.
pub(crate) const FINE: usize = 3;
/// How far the edge of a field or wood strays, against a whole cell's say in what lies there.
const FRAYED: f64 = 0.45;
/// A field's width, cells.
const FIELD: f64 = 1.7;
/// A river's width, m for a flow of 1 m³/s: it widens with its root.
const RIVER_M: f64 = 7.0;

pub(crate) const SEA: [f64; 3] = [150.0, 184.0, 206.0];
const WATER: [f64; 3] = [104.0, 152.0, 190.0];
const ROAD: [f64; 3] = [120.0, 62.0, 40.0];
const LANE: [f64; 3] = [128.0, 100.0, 72.0];

/// What wild country looks like from above.
pub(crate) fn wild(e: Earth) -> [f64; 3] {
    match e {
        Earth::Ocean => SEA,
        Earth::Lake => WATER,
        Earth::IceSheet => [240.0, 245.0, 249.0],
        Earth::Tundra => [184.0, 186.0, 160.0],
        Earth::BorealForest => [100.0, 130.0, 104.0],
        Earth::TemperateRainforest => [88.0, 132.0, 96.0],
        Earth::TemperateForest => [116.0, 148.0, 92.0],
        Earth::TemperateGrassland => [204.0, 206.0, 148.0],
        Earth::Mediterranean => [184.0, 184.0, 124.0],
        Earth::ColdDesert => [212.0, 202.0, 176.0],
        Earth::HotDesert => [230.0, 212.0, 164.0],
        Earth::Savanna => [212.0, 202.0, 130.0],
        Earth::TropicalSeasonalForest => [126.0, 158.0, 84.0],
        Earth::TropicalRainforest => [78.0, 134.0, 78.0],
        Earth::Alpine => [186.0, 180.0, 168.0],
        Earth::Wetland => [136.0, 166.0, 142.0],
    }
}

/// The ground and waters rendered once at 3× supersampling, before optional ways are drawn.
pub(crate) struct Base {
    wide: usize,
    high: usize,
    dots: Vec<[f64; 3]>,
}

impl Base {
    pub(crate) fn image(self) -> RgbImage {
        let (wide, high, dots) = (self.wide, self.high, self.dots);
        RgbImage::from_fn(wide as u32, high as u32, |x, y| Rgb(dots[y as usize * wide + x as usize].map(|v| v.round().clamp(0.0, 255.0) as u8)))
    }

    pub(crate) fn with_ways(self, m: &LocalMap) -> RgbImage {
        let mut on = Paper { wide: self.wide, high: self.high, dots: self.dots };
        for way in m.country.ways.iter().rev() {
            let (colour, width) = match way.rank {
                Rank::Road => (ROAD, 1.9),
                Rank::Lane => (LANE, 0.95),
                Rank::Path => (LANE, 0.4),
            };
            on.line(&points(m, &eased(&m.terrain.window, &way.cells)), colour, |_| width);
        }
        Base { wide: on.wide, high: on.high, dots: on.dots }.image()
    }
}

pub(crate) fn base(m: &LocalMap) -> Base {
    let (cells_x, cells_y) = m.shown();
    let (wide, high) = (cells_x * FINE, cells_y * FINE);
    let ground = Ground::new(m);
    let rows: Vec<Vec<[f64; 3]>> = (0..high).into_par_iter().map(|y| (0..wide).map(|x| ground.at((x as f64 + 0.5) / FINE as f64, (y as f64 + 0.5) / FINE as f64)).collect()).collect();
    let mut on = Paper { wide, high, dots: rows.into_iter().flatten().collect() };
    waters(m, &mut on);
    Base { wide: on.wide, high: on.high, dots: on.dots }
}

impl Clone for Base {
    fn clone(&self) -> Self {
        Self { wide: self.wide, high: self.high, dots: self.dots.clone() }
    }
}

/// Points in cells of the window as points of the picture.
fn points(m: &LocalMap, line: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let margin = m.terrain.window.margin as f64;
    line.iter().map(|p| ((p.0 - margin) * FINE as f64, (p.1 - margin) * FINE as f64)).collect()
}

/// The waters: streams by how they gather, and the world's rivers along their courses.
fn waters(m: &LocalMap, on: &mut Paper) {
    let t = &m.terrain;
    let w = &t.window;
    let per_point = w.cell_km * 1000.0 / FINE as f64;
    let width = |flow: f64| (RIVER_M * flow.sqrt() / per_point).max(0.5 + 0.13 * (flow / 0.05).max(1.0).ln()).min(40.0);
    for run in streams(m, STREAM_M3_S) {
        let line: Vec<(f64, f64)> = run.iter().map(|p| (p.0, p.1)).collect();
        on.line(&points(m, &line), WATER, |k| width(run[k].2));
    }
    for run in m.rivers.iter().flat_map(|r| &r.runs) {
        let line: Vec<(f64, f64)> = run.iter().map(|p| (p.0, p.1)).collect();
        on.line(&points(m, &line), WATER, |k| width(run[k].2).max(2.2));
    }
}

/// Every stream of more than `least` m³/s from its head to where another takes it, in cells of the
/// window with its flow, corners eased.
pub(crate) fn streams(m: &LocalMap, least: f32) -> Vec<Run> {
    let t = &m.terrain;
    let w = &t.window;
    let runs = |i: usize| t.water[i] == Water::Dry && t.flow_m3_s[i] >= least;
    let mut fed = vec![false; w.len()];
    (0..w.len()).filter(|&i| runs(i)).for_each(|i| fed[t.down[i] as usize] = true);
    let mut heads: Vec<usize> = (0..w.len()).filter(|&i| runs(i) && !fed[i]).collect();
    // The longest water first keeps its name.
    heads.sort_by(|&a, &b| t.flow_m3_s[a].total_cmp(&t.flow_m3_s[b]).then(a.cmp(&b)));
    let mut done = vec![false; w.len()];
    let mut out = Vec::new();
    for head in heads {
        let mut cells = vec![head];
        let mut at = head;
        while !done[at] && runs(at) && t.down[at] as usize != at {
            done[at] = true;
            at = t.down[at] as usize;
            cells.push(at);
        }
        if cells.len() > 1 {
            // Where it joins another the join is that one's middle, and both are eased alike.
            let flow = |k: usize| f64::from(if runs(cells[k]) { t.flow_m3_s[cells[k]] } else { t.flow_m3_s[cells[k - 1]] });
            out.push(eased(w, &cells).into_iter().enumerate().map(|(k, p)| (p.0, p.1, flow(k))).collect());
        }
    }
    out
}

/// The dry ground's looks.
struct Ground<'a> {
    m: &'a LocalMap,
    noise: TerrainNoise,
    /// How much steeper than it is the ground is drawn: flat country shows its folds too.
    steeper: f64,
}

impl<'a> Ground<'a> {
    fn new(m: &'a LocalMap) -> Self {
        let t = &m.terrain;
        let mut slopes: Vec<f32> = (0..t.window.len()).filter(|&i| t.land(i) && t.window.shown(i)).map(|i| t.slope[i]).collect();
        slopes.sort_by(f32::total_cmp);
        let steep = slopes.get(slopes.len() * 9 / 10).copied().map_or(0.1, f64::from);
        Self { m, noise: TerrainNoise::new(m.seed.child(b"drawn").0), steeper: (0.42 / steep.max(1e-4)).clamp(0.7, 9.0) }
    }

    /// Colour at `x`, `y` in cells of the map shown.
    fn at(&self, x: f64, y: f64) -> [f64; 3] {
        let t = &self.m.terrain;
        let w = &t.window;
        let (x, y) = (x + w.margin as f64, y + w.margin as f64);
        let sea = self.between(x, y, |i| f32::from(u8::from(t.water[i] == Water::Sea)));
        if sea > 0.5 {
            // Shoal water along the shore.
            return blend(SEA, [178.0, 204.0, 216.0], (2.0 * (1.0 - sea)).min(1.0));
        }
        if self.between(x, y, |i| f32::from(u8::from(t.water[i] == Water::Lake))) > 0.5 {
            return WATER;
        }
        let p = w.at(x, y);
        let point = geoforge_core::geom::UnitVec3::from_lat_lon(p.0, p.1);
        let per_cell = self.m.radius_km / w.cell_km;
        let i = self.owner(x, y, FRAYED * self.noise.fbm(point, per_cell / 1.3, 2));
        let grain = self.noise.fbm(point, per_cell * 2.2, 2);
        let base = self.cover(i, (x, y), grain);
        let light = self.light(x, y);
        base.map(|c| c * light)
    }

    fn cell(&self, x: f64, y: f64) -> usize {
        let w = &self.m.terrain.window;
        let at = |v: f64, most: usize| v.clamp(0.0, most as f64 - 1.0) as usize;
        at(y, w.height) * w.width + at(x, w.width)
    }

    /// The cell whose cover lies at (`x`, `y`): of the four about it, one of the kind with the most say,
    /// so edges run smoothly between cells, a little `frayed`.
    fn owner(&self, x: f64, y: f64, frayed: f64) -> usize {
        let (x, y) = (x - 0.5, y - 0.5);
        let (fx, fy) = (x - x.floor(), y - y.floor());
        let four =
            [(0.0, 0.0, (1.0 - fx) * (1.0 - fy)), (1.0, 0.0, fx * (1.0 - fy)), (0.0, 1.0, (1.0 - fx) * fy), (1.0, 1.0, fx * fy)].map(|(dx, dy, say)| (self.cell(x.floor() + dx, y.floor() + dy), say));
        let kind = |i: usize| {
            let t = &self.m.terrain;
            (self.m.country.uses[i], t.grows[i], t.wet[i])
        };
        let say = |i: usize| {
            let all: f64 = four.iter().filter(|f| kind(f.0) == kind(i)).map(|f| f.1).sum();
            // Trees come out over the edge of a field, and draw back.
            all + if kind(i).0 == Use::Wild { frayed } else { 0.0 }
        };
        four.into_iter().max_by(|a, b| say(a.0).total_cmp(&say(b.0)).then(a.1.total_cmp(&b.1))).map_or(0, |f| f.0)
    }

    /// What covers cell `i`, drawn at (`x`, `y`) with its `grain`.
    fn cover(&self, i: usize, (x, y): (f64, f64), grain: f64) -> [f64; 3] {
        let (t, e) = (&self.m.terrain, self.m.terrain.grows[i]);
        let trees = |c: [f64; 3]| c.map(|v| v * (1.0 + 0.32 * grain));
        match self.m.country.uses[i] {
            Use::Field => {
                // One field and the next, sown, stubble or fallow, a little apart in colour.
                let tone = field(x, y, self.m.seed.0);
                let c = if tone < 0.33 {
                    [204.0, 176.0, 128.0]
                } else if tone < 0.7 {
                    [232.0, 208.0, 136.0]
                } else {
                    [222.0, 194.0, 116.0]
                };
                c.map(|v| v * (0.96 + 0.08 * tone))
            }
            Use::Meadow => [168.0, 196.0, 128.0].map(|v| v * (1.0 + 0.07 * grain)),
            Use::Pasture => blend([184.0, 200.0, 140.0], wild(Earth::TemperateGrassland), 0.2).map(|v| v * (1.0 + 0.05 * grain)),
            Use::Built => [168.0, 118.0, 98.0],
            Use::Wild if t.wet[i] && !matches!(e, Earth::IceSheet) => blend(wild(Earth::Wetland), wild(e), 0.35).map(|v| v * (1.0 + 0.2 * grain)),
            Use::Wild if wooded(e) => trees(wild(e)),
            Use::Wild => wild(e).map(|v| v * (1.0 + 0.06 * grain)),
        }
    }

    /// How light the ground lies under a sun in the north-west, 1 on the level.
    fn light(&self, x: f64, y: f64) -> f64 {
        let h = |x: f64, y: f64| self.between(x, y, |i| self.m.terrain.height[i].max(if self.m.terrain.water[i] == Water::Sea { 0.0 } else { f32::MIN }));
        let run = 2000.0 * 0.5 * self.m.terrain.window.cell_km;
        let k = self.steeper / run;
        let (gx, gy) = ((h(x + 0.5, y) - h(x - 0.5, y)) * k, (h(x, y + 0.5) - h(x, y - 0.5)) * k);
        let lit = (0.5 * gx + 0.5 * gy + std::f64::consts::FRAC_1_SQRT_2) / (gx * gx + gy * gy + 1.0).sqrt();
        (0.46 + 0.54 * lit / std::f64::consts::FRAC_1_SQRT_2).clamp(0.38, 1.22)
    }

    /// A value evenly between the middles of cells.
    fn between(&self, x: f64, y: f64, of: impl Fn(usize) -> f32) -> f64 {
        let (x, y) = (x - 0.5, y - 0.5);
        let (fx, fy) = (x - x.floor(), y - y.floor());
        let v = |dx: f64, dy: f64| f64::from(of(self.cell(x.floor() + dx, y.floor() + dy)));
        (v(0.0, 0.0) * (1.0 - fx) + v(1.0, 0.0) * fx) * (1.0 - fy) + (v(0.0, 1.0) * (1.0 - fx) + v(1.0, 1.0) * fx) * fy
    }
}

/// A number from 0 to 1 for the field (`x`, `y`) lies in: each point belongs to the nearest of
/// scattered middles.
fn field(x: f64, y: f64, seed: u64) -> f64 {
    let (gx, gy) = ((x / FIELD).floor(), (y / FIELD).floor());
    let middles = (-1..=1).flat_map(|dy| (-1..=1).map(move |dx| (gx + f64::from(dx), gy + f64::from(dy))));
    let of = |(cx, cy): (f64, f64)| {
        let s = mix(seed ^ mix(cx as i64 as u64 ^ mix(cy as i64 as u64)));
        let u = |n: u64| unit(geoforge_core::seed::Seed(s ^ n));
        ((cx + u(1)) * FIELD - x).hypot((cy + u(2)) * FIELD - y).mul_add(1e6, 0.0).floor() + u(3)
    };
    middles.map(of).fold(f64::INFINITY, f64::min).fract()
}

fn blend(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * t)
}

/// A picture being drawn.
struct Paper {
    wide: usize,
    high: usize,
    dots: Vec<[f64; 3]>,
}

impl Paper {
    /// Draw a line `width(k)` wide at its `k`th point, its edges smooth.
    fn line(&mut self, points: &[(f64, f64)], colour: [f64; 3], width: impl Fn(usize) -> f64) {
        for (k, pair) in points.windows(2).enumerate() {
            let ((ax, ay), (bx, by)) = (pair[0], pair[1]);
            let half = 0.5 * width(k).max(0.6);
            // A line thinner than a dot is drawn fainter.
            let ink = (width(k) / 1.0).min(1.0);
            let span = |a: f64, b: f64, most: usize| ((a.min(b) - half - 1.0).max(0.0) as usize, ((a.max(b) + half + 1.0).max(0.0) as usize).min(most.saturating_sub(1)));
            let ((x0, x1), (y0, y1)) = (span(ax, bx, self.wide), span(ay, by, self.high));
            let (dx, dy) = (bx - ax, by - ay);
            let long = (dx * dx + dy * dy).max(1e-12);
            for (y, x) in (y0..=y1).flat_map(|y| (x0..=x1).map(move |x| (y, x))) {
                let (px, py) = (x as f64 + 0.5 - ax, y as f64 + 0.5 - ay);
                let t = ((px * dx + py * dy) / long).clamp(0.0, 1.0);
                let far = (px - t * dx).hypot(py - t * dy);
                let cover = ink * (half + 0.5 - far).clamp(0.0, 1.0);
                if cover > 0.0 {
                    let dot = &mut self.dots[y * self.wide + x];
                    *dot = blend(*dot, colour, cover);
                }
            }
        }
    }
}
