//! Brush strokes on a world's maps: a tool, its settings, and the path of a round brush on the
//! globe. A [`Canvas`] draws them on the world's own grid, so a stroke means the same on a grid
//! of any size and is as round at the pole as at the equator.
//!
//! The canvas holds each map twice: as the world made it, and as it is with everything painted
//! so far. What a stroke erases goes back to the first.

mod ground;
mod plates;

pub use ground::{GROUNDS, Ground, Slider};
pub use plates::{Arrow, KM_PER_CM_YR, MOST_CM_YR, NewPlate, Plates};

use geoforge_core::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::Partition;
use geoforge_products::surface::{GeologicProvince, Province};
use geoforge_products::{ProductData, Products};
use geoforge_surface_common::blur::Blur;
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};

/// The maps strokes change, those others are made from first.
pub const PAINTED: [ProductId; 3] = [ProductId::Plates, ProductId::Provinces, ProductId::RoughElevation];
/// The brush's radius, km.
pub const RADIUS_KM: (f64, f64) = (20.0, 2000.0);
/// The most a stroke raises or lowers the ground, m, and how high and deep ground goes.
pub const MOST_RAISED_M: f64 = 6000.0;
const HEIGHTS_M: (f32, f32) = (-12_000.0, 12_000.0);
/// The most strokes taken at once, and points in them all.
pub const MOST_STROKES: usize = 1000;
pub const MOST_POINTS: usize = 100_000;
/// The share of the brush, from its middle, at its full strength where a tool shades off.
const FULL: f64 = 0.35;
/// How far in from the brush's edge the edge of painted ground wanders, as a share of its
/// radius, and how many times a radius it turns: no ground ends in a smooth arc.
const WANDERS: f64 = 0.4;
const TURNS: f64 = 1.5;
const EDGE_SEED: u64 = 0xB2A5_4ED6;
/// Painted plates' and provinces' keys start here, past any a world gives its own.
pub const FIRST_KEY: u32 = 1 << 30;

/// One stroke: what the brush does, how wide it is and the way it went.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stroke {
    #[serde(flatten)]
    pub tool: Tool,
    pub radius_km: f64,
    /// Latitudes and longitudes, degrees.
    pub path: Vec<(f64, f64)>,
}

/// What a brush does.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "tool", rename_all = "snake_case")]
pub enum Tool {
    /// Make the ground of a kind.
    Ground {
        kind: GeologicProvince,
        #[serde(default)]
        rate_cm_yr: f64,
        #[serde(default)]
        age_ma: f64,
    },
    /// Give the ground to a plate, or to the one the stroke begins on. A plate of a new key
    /// starts out moving as the one the stroke begins on does.
    Plate {
        #[serde(default)]
        plate: Option<u32>,
    },
    /// Set a plate moving from the path's first place toward its last, a centimetre a year for
    /// every [`KM_PER_CM_YR`].
    Drive { plate: u32 },
    /// Raise the ground by so many metres, or lower it.
    Raise { metres: f64 },
    /// Bring the ground to the height it has where the stroke began.
    Level,
    /// Take the bumps out of the ground.
    Smooth,
    /// Take the paint off, of every kind.
    Erase,
}

impl Stroke {
    /// # Errors
    /// What is wrong with it, in words.
    pub fn check(&self) -> Result<(), String> {
        let within = |v: f64, (lo, hi): (f64, f64), what: &str| if (lo..=hi).contains(&v) { Ok(()) } else { Err(format!("{what} must lie between {lo} and {hi}")) };
        within(self.radius_km, RADIUS_KM, "a brush's radius, km,")?;
        if self.path.is_empty() {
            return Err("a stroke goes nowhere".into());
        }
        for &(lat, lon) in &self.path {
            within(lat, (-90.0, 90.0), "a latitude")?;
            within(lon, (-360.0, 360.0), "a longitude")?;
        }
        match self.tool {
            Tool::Ground { kind, rate_cm_yr, age_ma } => {
                if !GROUNDS.iter().any(|g| g.kind == kind) {
                    return Err(format!("{kind:?} is no ground to paint with"));
                }
                within(rate_cm_yr, (0.0, 20.0), "a rate, cm a year,")?;
                within(age_ma, (0.0, 4500.0), "an age, million years,")
            }
            Tool::Raise { metres } => within(metres, (-MOST_RAISED_M, MOST_RAISED_M), "a rise, m,"),
            Tool::Plate { plate: Some(0) } | Tool::Drive { plate: 0 } => Err("no plate is numbered 0".into()),
            Tool::Drive { .. } if self.path.len() != 2 => Err("a plate is driven from one place toward another".into()),
            Tool::Plate { .. } | Tool::Drive { .. } => Ok(()),
            Tool::Level | Tool::Smooth | Tool::Erase => Ok(()),
        }
    }
}

/// Check `strokes`, each and together.
///
/// # Errors
/// What is wrong, in words.
pub fn check(strokes: &[Stroke]) -> Result<(), String> {
    if strokes.len() > MOST_STROKES || strokes.iter().map(|s| s.path.len()).sum::<usize>() > MOST_POINTS {
        return Err(format!("too much at once: at most {MOST_STROKES} strokes of {MOST_POINTS} points in all"));
    }
    strokes.iter().try_for_each(Stroke::check)
}

/// A world's maps being painted.
pub struct Canvas<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    /// The maps as the world made them.
    pub made: Products,
    /// The maps as painted.
    pub painted: Products,
}

impl Canvas<'_> {
    /// Draw `stroke`.
    pub fn draw(&mut self, stroke: &Stroke) {
        let under = self.under(stroke);
        match stroke.tool {
            Tool::Ground { kind, rate_cm_yr, age_ma } => {
                let ground = self.ragged(&under, stroke.radius_km);
                self.ground(&ground, kind, rate_cm_yr, age_ma);
            }
            Tool::Plate { plate } => {
                let ground = self.ragged(&under, stroke.radius_km);
                self.plate(&ground, plate, stroke.path[0]);
            }
            Tool::Drive { plate } => self.drive(plate, &stroke.path),
            Tool::Raise { metres } => self.heights(&under, |h, share, _| h + share * metres),
            Tool::Level => {
                let begins = stroke.path.first().map(|&(lat, lon)| self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize);
                let height = begins.and_then(|c| self.painted.rough_elevation().map(|f| f64::from(f.values[c])));
                self.heights(&under, |h, share, _| h + share * (height.unwrap_or(h) - h));
            }
            Tool::Smooth => {
                let blurred = self.painted.rough_elevation().map(|f| {
                    let heights: Vec<f64> = f.values.iter().map(|&v| f64::from(v)).collect();
                    Blur::new(self.grid, stroke.radius_km / 2.0, self.radius_km).apply(&heights)
                });
                self.heights(&under, |h, share, c| h + share * (blurred.as_ref().map_or(h, |b| b[c]) - h));
            }
            Tool::Erase => self.erase(&under),
        }
    }

    /// The cells under a stroke, each with how far it lies from the brush's way, as a share of
    /// the brush's radius.
    fn under(&self, stroke: &Stroke) -> Vec<(usize, f64)> {
        let reach = (stroke.radius_km / self.radius_km).min(std::f64::consts::PI);
        let way = way(&stroke.path, (reach / 8.0).max(self.grid.spacing_rad() / 2.0));
        // Every cell takes the point of the way nearest to it, handed on from cell to cell.
        let mut nearest: HashMap<Cell, f64> = HashMap::new();
        let mut open = BinaryHeap::new();
        let mut offer = |open: &mut BinaryHeap<_>, c: Cell, k: usize| {
            let d = self.grid.center(c).angle_to(way[k]);
            if nearest.get(&c).is_none_or(|&was| d < was) {
                nearest.insert(c, d);
                open.push((Reverse(Near(d)), c, k));
            }
        };
        for (k, &p) in way.iter().enumerate() {
            offer(&mut open, self.grid.locate(p), k);
        }
        while let Some((Reverse(Near(d)), c, k)) = open.pop() {
            if d <= reach {
                self.grid.neighbors(c).iter().for_each(|n| offer(&mut open, n, k));
            }
        }
        // The cell a dab falls in is painted however small the brush.
        let dabbed: HashSet<Cell> = way.iter().map(|&p| self.grid.locate(p)).collect();
        let mut under: Vec<(usize, f64)> = nearest.into_iter().filter(|(c, d)| *d <= reach || dabbed.contains(c)).map(|(c, d)| (c as usize, (d / reach).min(1.0))).collect();
        under.sort_unstable_by_key(|&(c, _)| c);
        under
    }

    /// The cells of a stroke that ground ending in no smooth arc takes.
    fn ragged(&self, under: &[(usize, f64)], radius_km: f64) -> Vec<usize> {
        let noise = TerrainNoise::new(EDGE_SEED);
        let finer = TURNS * self.radius_km / radius_km;
        let inside = |c: usize, away: f64| away < 1.0 - WANDERS * (0.5 + noise.fbm(self.grid.center(c as Cell), finer, 5)).clamp(0.0, 1.0);
        under.iter().filter(|&&(c, away)| under.len() == 1 || inside(c, away)).map(|&(c, _)| c).collect()
    }

    /// Change the heights under a stroke: `to(height, share of the brush's strength, cell)`.
    fn heights(&mut self, under: &[(usize, f64)], to: impl Fn(f64, f64, usize) -> f64) {
        let Some(ProductData::RoughElevation(mut f)) = self.painted.remove(ProductId::RoughElevation) else { return };
        for &(c, away) in under {
            let share = 1.0 - smoothstep(FULL, 1.0, away);
            f.values[c] = (to(f64::from(f.values[c]), share, c) as f32).clamp(HEIGHTS_M.0, HEIGHTS_M.1);
        }
        self.painted.insert(ProductData::RoughElevation(f));
    }

    /// Make the ground under a stroke of `kind`.
    fn ground(&mut self, under: &[usize], kind: GeologicProvince, rate_cm_yr: f64, age_ma: f64) {
        let province = Province { kind, elevation_intensity: 1.0, roughness: 0.5, width_km: 500.0, intensity: 0.5, convergence_rate_cm_yr: rate_cm_yr, boundary: None, age_ma, anchor: None };
        if let Some(ProductData::Provinces(mut p)) = self.painted.remove(ProductId::Provinces) {
            let key = key_of(&province);
            under.iter().for_each(|&c| p.owner.values[c] = key);
            p.table.rows.insert(Key(u64::from(key)), province);
            self.painted.insert(ProductData::Provinces(p));
        }
    }

    /// Give the cells under a stroke back what the world made there.
    fn erase(&mut self, under: &[(usize, f64)]) {
        for p in PAINTED {
            match (self.painted.remove(p), self.made.get(p)) {
                (Some(ProductData::RoughElevation(mut f)), Some(ProductData::RoughElevation(made))) => {
                    under.iter().for_each(|&(c, _)| f.values[c] = made.values[c]);
                    self.painted.insert(ProductData::RoughElevation(f));
                }
                (Some(ProductData::Provinces(mut p)), Some(ProductData::Provinces(made))) => {
                    give_back(&mut p, made, under);
                    self.painted.insert(ProductData::Provinces(p));
                }
                (Some(ProductData::Plates(mut p)), Some(ProductData::Plates(made))) => {
                    plates::undrive(self.grid, &mut p, made, under);
                    give_back(&mut p, made, under);
                    self.painted.insert(ProductData::Plates(p));
                }
                (Some(other), _) => {
                    self.painted.insert(other);
                }
                (None, _) => {}
            }
        }
    }
}

/// Give the cells under a stroke back to the regions `made` has there, and drop the painted
/// regions left with none.
fn give_back<E: Clone>(p: &mut Partition<E>, made: &Partition<E>, under: &[(usize, f64)]) {
    for &(c, _) in under {
        p.owner.values[c] = made.owner.values[c];
        if let Some((key, row)) = made.owner_of(c as Cell).and_then(|k| Some((k, made.table.get(k)?))) {
            p.table.rows.entry(key).or_insert_with(|| row.clone());
        }
    }
    let kept: HashSet<u32> = p.owner.values.iter().copied().collect();
    p.table.rows.retain(|k, _| kept.contains(&(k.0 as u32)) || made.table.rows.contains_key(k));
}

/// An angle, ordered.
#[derive(PartialEq)]
struct Near(f64);
impl Eq for Near {}
impl PartialOrd for Near {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Near {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&o.0)
    }
}

/// Points along a path's great circles, no further than `step` radians apart.
fn way(path: &[(f64, f64)], step: f64) -> Vec<UnitVec3> {
    let points: Vec<UnitVec3> = path.iter().map(|&(lat, lon)| UnitVec3::from_lat_lon(lat, lon)).collect();
    let mut way: Vec<UnitVec3> = points.first().copied().into_iter().collect();
    for (a, b) in points.iter().zip(points.iter().skip(1)) {
        let n = (a.angle_to(*b) / step).ceil().max(1.0);
        way.extend((1..=n as usize).filter_map(|k| (a.v() * (1.0 - k as f64 / n) + b.v() * (k as f64 / n)).normalized()));
    }
    way
}

/// A painted province's key: the same for the same ground, so its strokes join.
fn key_of(p: &Province) -> u32 {
    let h = [f64::from(p.kind as u8), p.convergence_rate_cm_yr, p.age_ma].iter().flat_map(|v| v.to_bits().to_le_bytes()).fold(0x811c_9dc5_u32, |h, b| (h ^ u32::from(b)).wrapping_mul(0x0100_0193));
    FIRST_KEY + (h >> 3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::EquirectGrid;
    use geoforge_core::shapes::{Field, Table};

    const R: f64 = 6371.0;

    fn map(width: u32) -> EquirectGrid {
        EquirectGrid::new(width, width / 2).unwrap()
    }

    /// A plain 100 m high, rising 10 m a degree of longitude.
    fn canvas(grid: &EquirectGrid) -> Canvas<'_> {
        let mut made = Products::new();
        let heights = grid.cells().map(|c| (100.0 + 10.0 * grid.center(c).to_lat_lon().lon_deg) as f32).collect();
        made.insert(ProductData::RoughElevation(Field::from_values(grid.spec(), heights)));
        let mut table = Table::new();
        table.insert(
            Key(1),
            Province {
                kind: GeologicProvince::Craton,
                elevation_intensity: 0.1,
                roughness: 0.1,
                width_km: 0.0,
                intensity: 0.1,
                convergence_rate_cm_yr: 0.0,
                boundary: None,
                age_ma: 2700.0,
                anchor: None,
            },
        );
        made.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table }));
        Canvas { grid, radius_km: R, painted: made.clone(), made }
    }

    fn stroke(tool: Tool, radius_km: f64, path: &[(f64, f64)]) -> Stroke {
        Stroke { tool, radius_km, path: path.to_vec() }
    }

    const RANGE: Tool = Tool::Ground { kind: GeologicProvince::CollisionOrogen, rate_cm_yr: 3.0, age_ma: 20.0 };

    impl Canvas<'_> {
        /// The painted ground's area, million km².
        fn area(&self) -> f64 {
            let p = self.painted.provinces().unwrap();
            self.grid.cells().filter(|&c| p.owner.values[c as usize] != 1).map(|c| self.grid.area_sr(c)).sum::<f64>() * R * R / 1e6
        }
        fn height(&self, lat: f64, lon: f64) -> f64 {
            f64::from(self.painted.rough_elevation().unwrap().values[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize])
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-001"))]
    fn a_dab_is_as_wide_anywhere_on_any_grid() {
        // A cap of 800 km covers 2.0 million km².
        let cap = std::f64::consts::TAU * R * R * (1.0 - (800.0 / R).cos()) / 1e6;
        for width in [256, 1024] {
            let grid = map(width);
            for at in [(0.0, 10.0), (55.0, 179.9), (89.0, 40.0), (-90.0, 0.0)] {
                let mut c = canvas(&grid);
                c.draw(&stroke(RANGE, 800.0, &[at]));
                let ground = c.area() / cap;
                assert!((0.45..0.9).contains(&ground), "{width} wide at {at:?}: {ground:.2} of the brush");
                // Its edge wanders, and never out of the brush.
                let p = c.painted.provinces().unwrap();
                let far = |c: Cell| grid.center(c).angle_to(UnitVec3::from_lat_lon(at.0, at.1)) * R / 800.0;
                let edge: Vec<f64> = grid.cells().filter(|&k| p.owner.values[k as usize] != 1 && grid.neighbors(k).iter().any(|n| p.owner.values[n as usize] == 1)).map(far).collect();
                let (nearest, farthest) = (edge.iter().copied().fold(9.0, f64::min), edge.iter().copied().fold(0.0, f64::max));
                assert!(farthest <= 1.0 && farthest - nearest > 0.1, "{width} wide at {at:?}: its edge lies {nearest:.2} to {farthest:.2} of the brush out");
                // Heights change over the whole brush.
                c.draw(&stroke(Tool::Raise { metres: 1000.0 }, 800.0, &[at]));
                let (now, was) = (&c.painted.rough_elevation().unwrap().values, &c.made.rough_elevation().unwrap().values);
                let raised = grid.cells().filter(|&k| now[k as usize] != was[k as usize]).map(|k| grid.area_sr(k)).sum::<f64>() * R * R / 1e6;
                assert!((raised / cap - 1.0).abs() < 0.08, "{width} wide at {at:?}: raised {raised:.2} of {cap:.2} million km²");
            }
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-002"))]
    fn a_stroke_follows_its_way() {
        let grid = map(720);
        let mut c = canvas(&grid);
        // Over the date line, its two ends far apart.
        c.draw(&stroke(RANGE, 200.0, &[(0.0, 170.0), (0.0, -170.0)]));
        let on = |lat: f64, lon: f64| c.painted.provinces().unwrap().row_at(grid.locate(UnitVec3::from_lat_lon(lat, lon))).unwrap().kind == GeologicProvince::CollisionOrogen;
        assert!([170.0, 175.0, 180.0, -175.0, -170.0].iter().all(|&lon| on(0.0, lon) && on(0.7, lon) && !on(2.5, lon)));
        assert!(!on(0.0, 165.0) && !on(0.0, 0.0));
        // One smaller than a cell still paints the cell it falls in.
        let mut small = canvas(&grid);
        small.draw(&stroke(RANGE, 20.0, &[(10.1, 10.1)]));
        assert!(small.area() > 0.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-003"))]
    fn heights_rise_level_and_smooth() {
        let grid = map(360);
        let mut c = canvas(&grid);
        let there = [(0.0, 20.0)];
        c.draw(&stroke(Tool::Raise { metres: 1000.0 }, 1000.0, &there));
        assert!((c.height(0.0, 20.0) - 1305.0).abs() < 10.0 && (c.height(0.0, 60.0) - 705.0).abs() < 1.0, "{} m", c.height(0.0, 20.0));
        let halfway = c.height(6.0, 20.0) - 305.0;
        assert!((100.0..900.0).contains(&halfway), "fades to its edge: {halfway:.0} m");
        c.draw(&stroke(Tool::Smooth, 1000.0, &there));
        assert!((500.0..1200.0).contains(&c.height(0.0, 20.0)), "smoothed: {} m", c.height(0.0, 20.0));
        c.draw(&stroke(Tool::Level, 800.0, &[(0.0, 60.0), (0.0, 20.0)]));
        assert!((c.height(0.0, 20.0) - 705.0).abs() < 1.0 && (c.height(0.0, 40.0) - 705.0).abs() < 1.0, "level with where it began: {} m", c.height(0.0, 20.0));
        c.draw(&stroke(Tool::Raise { metres: 6000.0 }, 800.0, &there));
        c.draw(&stroke(Tool::Raise { metres: 6000.0 }, 800.0, &there));
        assert!(c.height(0.0, 20.0) <= 12_000.0, "no higher than ground goes");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-004"))]
    fn erasing_gives_back_what_was_there() {
        let grid = map(360);
        let mut c = canvas(&grid);
        let path = [(40.0, 0.0), (50.0, 40.0)];
        c.draw(&stroke(RANGE, 300.0, &path));
        c.draw(&stroke(Tool::Raise { metres: -500.0 }, 300.0, &path));
        c.draw(&stroke(Tool::Erase, 400.0, &path[..1]));
        assert!(c.area() > 0.0 && c.height(40.0, 0.0) == 105.0, "erased where it went alone");
        c.draw(&stroke(Tool::Erase, 400.0, &path));
        assert_eq!(c.painted.provinces().unwrap().owner, c.made.provinces().unwrap().owner);
        assert_eq!(c.painted.rough_elevation(), c.made.rough_elevation());
    }

    /// The same ground painted twice is one province, its key past the world's own.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-005"))]
    fn the_same_ground_joins() {
        let grid = map(360);
        let mut c = canvas(&grid);
        c.draw(&stroke(RANGE, 300.0, &[(0.0, 0.0)]));
        c.draw(&stroke(RANGE, 300.0, &[(0.0, 5.0)]));
        c.draw(&stroke(Tool::Ground { kind: GeologicProvince::CollisionOrogen, rate_cm_yr: 5.0, age_ma: 20.0 }, 300.0, &[(0.0, 50.0)]));
        let keys: Vec<u64> = c.painted.provinces().unwrap().table.rows.keys().map(|k| k.0).collect();
        assert!(keys.len() == 3 && keys[1..].iter().all(|&k| k >= u64::from(FIRST_KEY)), "{keys:?}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-006"))]
    fn unsound_strokes_are_refused() {
        let sound = stroke(RANGE, 300.0, &[(0.0, 0.0)]);
        assert!(check(std::slice::from_ref(&sound)).is_ok());
        let unsound = [
            Stroke { path: vec![], ..sound.clone() },
            Stroke { path: vec![(91.0, 0.0)], ..sound.clone() },
            Stroke { path: vec![(0.0, f64::NAN)], ..sound.clone() },
            Stroke { radius_km: 1e9, ..sound.clone() },
            Stroke { tool: Tool::Raise { metres: f64::INFINITY }, ..sound.clone() },
            Stroke { tool: Tool::Ground { kind: GeologicProvince::OceanTrench, rate_cm_yr: 0.0, age_ma: 0.0 }, ..sound.clone() },
        ];
        assert!(unsound.iter().all(|s| s.check().is_err()));
        assert!(check(&vec![sound.clone(); MOST_STROKES + 1]).is_err());
        assert!(check(&[Stroke { path: vec![(0.0, 0.0); MOST_POINTS + 1], ..sound }]).is_err());
        let read: Stroke = serde_json::from_str(r#"{"tool":"ground","kind":"platform","radius_km":100,"path":[[1,2],[3,4]]}"#).unwrap();
        assert_eq!(read.path, [(1.0, 2.0), (3.0, 4.0)]);
    }
}
