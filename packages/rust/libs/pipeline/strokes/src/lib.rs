//! Brush strokes on a world's maps: a tool, its settings, and the path of a round brush on the
//! globe. A [`Canvas`] draws them on the world's own grid, so a stroke means the same on a grid
//! of any size and is as round at the pole as at the equator.
//!
//! They change the ground's kinds and plates, any map of one number a place ([`SHADES`]), whose
//! the land is and what its peoples are like, the towns, and whatever else is set down by hand
//! ([`geoforge_marks`]). [`world`] draws them on a made world
//! and keeps them as its edits.
//!
//! The canvas holds each map twice: as the world made it, and as it is with everything painted
//! so far. What a stroke erases goes back to the first.

mod animals;
mod ground;
mod maps;
mod marked;
mod peoples;
mod plates;
mod towns;
pub mod world;

pub use ground::{GROUNDS, Ground, Slider};
pub use maps::{SHADES, Shade, shade};
pub use peoples::{Folk, LONGEST_NAME, OF_ITS_LAND};
pub use plates::{Arrow, KM_PER_CM_YR, MOST_CM_YR, NewPlate, Plates};
pub use towns::PEOPLE;

use geoforge_core::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::Partition;
use geoforge_marks as marks;
pub use geoforge_marks::Said;
use geoforge_products::surface::{GeologicProvince, Province};
use geoforge_products::{ProductData, Products};
use geoforge_store::edit::Fill;
use geoforge_surface_common::blur::Blur;
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};

/// The maps strokes change, those others are made from first.
pub const PAINTED: [ProductId; 43] = [
    ProductId::Plates,
    ProductId::CrustType,
    ProductId::CrustAge,
    ProductId::Upwellings,
    ProductId::Plumes,
    ProductId::BoundaryAge,
    ProductId::Blocks,
    ProductId::Provinces,
    ProductId::CrustThickness,
    ProductId::Stretching,
    ProductId::ThermotectonicAge,
    ProductId::Lithology,
    ProductId::RockAge,
    ProductId::RoughElevation,
    ProductId::WindJan,
    ProductId::WindJul,
    ProductId::OceanCurrents,
    ProductId::SstAnomaly,
    ProductId::Temperature,
    ProductId::TemperatureRange,
    ProductId::Precipitation,
    ProductId::PrecipitationWarmShare,
    ProductId::Elevation,
    ProductId::Relief,
    ProductId::Lakes,
    ProductId::Rivers,
    ProductId::Watersheds,
    ProductId::Biome,
    ProductId::Creatures,
    ProductId::Deposits,
    ProductId::Cultures,
    ProductId::SettledYears,
    ProductId::Technology,
    ProductId::Population,
    ProductId::Passes,
    ProductId::Settlements,
    ProductId::Roads,
    ProductId::States,
    ProductId::Faiths,
    ProductId::Landmarks,
    ProductId::Features,
    ProductId::ZonalWind,
    ProductId::CloudBands,
];
/// The brush's radius, km.
pub const RADIUS_KM: (f64, f64) = (20.0, 2000.0);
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
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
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
    /// Raise a map by so much, or lower it. The heights' own, if none is told.
    Raise {
        by: f64,
        #[serde(default = "heights")]
        map: ProductId,
    },
    /// Make a map so much.
    Set {
        to: f64,
        #[serde(default = "heights")]
        map: ProductId,
    },
    /// Bring a map to what it is where the stroke began.
    Level {
        #[serde(default = "heights")]
        map: ProductId,
    },
    /// Take the bumps out of a map.
    Smooth {
        #[serde(default = "heights")]
        map: ProductId,
    },
    /// Give the land to a culture, or to the one the stroke begins on. One of a new key is made,
    /// like the folk told.
    Culture {
        #[serde(default)]
        culture: Option<u32>,
        #[serde(flatten)]
        folk: Folk,
    },
    /// Make the culture the stroke begins on, or with it all its family, like the folk told.
    People {
        #[serde(default)]
        family: bool,
        #[serde(flatten)]
        folk: Folk,
    },
    /// Found a town.
    Found {
        #[serde(default)]
        name: Option<String>,
        people: f64,
    },
    /// Move the town nearest to the path's first place to its last.
    MoveTown,
    /// Change the town nearest to where the stroke begins.
    ChangeTown {
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        people: Option<f64>,
    },
    /// Take away the town nearest to where the stroke begins.
    Raze,
    /// Make a map of kinds of one of them.
    Kind { map: ProductId, kind: u32 },
    /// Give land to a region of a map of them, or to the one the stroke begins in; to none, if it
    /// begins in none. One of a new key is made, with what is said of it.
    Region {
        map: ProductId,
        #[serde(default)]
        region: Option<u32>,
        #[serde(default)]
        said: Said,
    },
    /// Say something else of the region the stroke begins in, or of the place nearest to it.
    Change { map: ProductId, said: Said },
    /// Turn winds or currents the way the stroke goes, at so many m/s.
    Comb { map: ProductId, speed: f64 },
    /// Set down a place where the stroke begins.
    Put {
        map: ProductId,
        #[serde(default)]
        said: Said,
    },
    /// Move the place nearest to the path's first place to its last.
    Move { map: ProductId },
    /// Take away the place, or the road, nearest to where the stroke begins.
    Remove { map: ProductId },
    /// Lay a road along the path, between the towns nearest to its ends.
    Road,
    /// Let a river of so many m³/s run along the path, from its spring down.
    River { flow: f64 },
    /// Dry up the rivers under the stroke.
    Dry,
    /// Let the animal called so live on the ground under the stroke, or on none of it.
    Live { animal: String, here: bool },
    /// Take the paint off, of every kind.
    Erase,
}

fn heights() -> ProductId {
    ProductId::RoughElevation
}

impl Tool {
    /// The map it changes, but for erasing, which changes them all.
    #[must_use]
    pub fn map(&self) -> Option<ProductId> {
        Some(match self {
            Tool::Ground { .. } => ProductId::Provinces,
            Tool::Plate { .. } | Tool::Drive { .. } => ProductId::Plates,
            Tool::Raise { map, .. } | Tool::Set { map, .. } | Tool::Level { map } | Tool::Smooth { map } => *map,
            Tool::Kind { map, .. } | Tool::Region { map, .. } | Tool::Change { map, .. } | Tool::Comb { map, .. } | Tool::Put { map, .. } | Tool::Move { map } | Tool::Remove { map } => *map,
            Tool::Road => ProductId::Roads,
            Tool::River { .. } | Tool::Dry => ProductId::Rivers,
            Tool::Culture { .. } | Tool::People { .. } => ProductId::Cultures,
            Tool::Found { .. } | Tool::MoveTown | Tool::ChangeTown { .. } | Tool::Raze => ProductId::Settlements,
            Tool::Live { .. } => ProductId::Creatures,
            Tool::Erase => return None,
        })
    }
}

impl Tool {
    /// The other maps it looks at: whose a place is, and what stands in its way.
    fn reads(&self) -> &'static [ProductId] {
        match self {
            Tool::Found { .. } | Tool::MoveTown => &[ProductId::Cultures],
            Tool::Put { map: ProductId::Landmarks, .. } => &[ProductId::States, ProductId::Faiths],
            Tool::Put { map: ProductId::Features, .. } => &[ProductId::Cultures],
            Tool::Put { map: ProductId::Passes, .. } => &[ProductId::Elevation],
            Tool::Put { .. } => &[ProductId::RockAge],
            Tool::Road => &[ProductId::Settlements],
            Tool::River { .. } => &[ProductId::Lakes],
            _ => &[],
        }
    }
}

impl Stroke {
    /// # Errors
    /// What is wrong with it, in words.
    pub fn check(&self) -> Result<(), String> {
        within(self.radius_km, RADIUS_KM, "a brush's radius, km,")?;
        if self.path.is_empty() {
            return Err("a stroke goes nowhere".into());
        }
        for &(lat, lon) in &self.path {
            within(lat, (-90.0, 90.0), "a latitude")?;
            within(lon, (-360.0, 360.0), "a longitude")?;
        }
        let shade = |map: ProductId| shade(map).ok_or_else(|| format!("{map} is no map to paint"));
        let people = |n: f64| within(n, PEOPLE, "a town's people");
        match &self.tool {
            &Tool::Ground { kind, rate_cm_yr, age_ma } => {
                if !GROUNDS.iter().any(|g| g.kind == kind) {
                    return Err(format!("{kind:?} is no ground to paint with"));
                }
                within(rate_cm_yr, (0.0, 20.0), "a rate, cm a year,")?;
                within(age_ma, (0.0, 4500.0), "an age, million years,")
            }
            &Tool::Raise { by, map } => shade(map).and_then(|s| within(by, (s.low - s.high, s.high - s.low), "a rise")),
            &Tool::Set { to, map } => shade(map).and_then(|s| within(to, (s.low, s.high), s.name)),
            &Tool::Level { map } | &Tool::Smooth { map } => shade(map).map(drop),
            Tool::Culture { culture: Some(0), .. } => Err("no culture is numbered 0".into()),
            Tool::Culture { folk, .. } | Tool::People { folk, .. } => folk.check(),
            Tool::Found { name, people: n } => peoples::named(name.as_deref()).and_then(|()| people(*n)),
            Tool::ChangeTown { name, people: n } => peoples::named(name.as_deref()).and_then(|()| n.map_or(Ok(()), people)),
            Tool::Plate { plate: Some(0) } | Tool::Drive { plate: 0 } => Err("no plate is numbered 0".into()),
            _ => self.check_mark(),
        }
    }

    /// The same, of what is set down by hand.
    fn check_mark(&self) -> Result<(), String> {
        let among = |maps: &[ProductId], map: &ProductId, what: &str| if maps.contains(map) { Ok(()) } else { Err(format!("{map} is no map of {what}")) };
        match &self.tool {
            Tool::Road | Tool::River { .. } if self.path.len() < 2 => Err("a road or a river goes from one place to another".into()),
            Tool::Kind { map, .. } => among(&marks::KINDS, map, "kinds"),
            Tool::Region { region: Some(0), .. } => Err("no region is numbered 0".into()),
            Tool::Region { map, said, .. } => among(&marks::REGIONS, map, "regions").and_then(|()| marks::check(*map, said)),
            Tool::Change { map, said } => marks::check(*map, said),
            Tool::Comb { map, speed } => {
                let (_, fastest) = marks::FASTEST.into_iter().find(|f| f.0 == *map).ok_or_else(|| format!("{map} is no map of what flows"))?;
                within(*speed, (0.0, fastest), "a speed, m/s,")
            }
            Tool::Put { map, said } => among(&marks::PLACES, map, "places").and_then(|()| marks::check(*map, said)),
            Tool::Move { map } => among(&marks::PLACES, map, "places"),
            Tool::Remove { map } if *map == ProductId::Roads => Ok(()),
            Tool::Remove { map } => among(&marks::PLACES, map, "places"),
            Tool::River { flow } => within(*flow, (1.0, marks::MOST_M3_S), "a river's water, m³/s,"),
            Tool::Drive { .. } if self.path.len() != 2 => Err("a plate is driven from one place toward another".into()),
            _ => Ok(()),
        }
    }
}

fn within(v: f64, (lo, hi): (f64, f64), what: &str) -> Result<(), String> {
    if (lo..=hi).contains(&v) { Ok(()) } else { Err(format!("{what} must lie between {lo} and {hi}")) }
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
    /// What names and colours are drawn from.
    pub seed: Seed,
    /// Which cells are land.
    pub land: Vec<bool>,
    /// The maps as the world made them.
    pub made: Products,
    /// The maps as painted.
    pub painted: Products,
    /// What fills in a region painted where none was.
    pub fill: &'a Fill<'a>,
}

impl Canvas<'_> {
    /// Draw `stroke`.
    pub fn draw(&mut self, stroke: &Stroke) {
        let under = self.under(stroke);
        let (first, last) = (stroke.path[0], stroke.path[stroke.path.len() - 1]);
        match &stroke.tool {
            &Tool::Ground { kind, rate_cm_yr, age_ma } => {
                let ground = self.ragged(&under, stroke.radius_km);
                self.ground(&ground, kind, rate_cm_yr, age_ma);
            }
            &Tool::Plate { plate } => {
                let ground = self.ragged(&under, stroke.radius_km);
                self.plate(&ground, plate, first);
            }
            &Tool::Drive { plate } => self.drive(plate, &stroke.path),
            &Tool::Raise { by, map } => self.shade(map, &under, |v, share, _| v + share * by),
            &Tool::Set { to, map } => self.shade(map, &under, |v, share, _| v + share * (to - v)),
            &Tool::Level { map } => {
                let begins = self.grid.locate(UnitVec3::from_lat_lon(first.0, first.1)) as usize;
                let there = self.painted.get(map).and_then(ProductData::scalar).map(|f| f64::from(f.values[begins]));
                self.shade(map, &under, |v, share, _| v + share * (there.unwrap_or(v) - v));
            }
            &Tool::Smooth { map } => {
                let blurred = self.painted.get(map).and_then(ProductData::scalar).map(|f| {
                    let values: Vec<f64> = f.values.iter().map(|&v| f64::from(v)).collect();
                    Blur::new(self.grid, stroke.radius_km / 2.0, self.radius_km).apply(&values)
                });
                self.shade(map, &under, |v, share, c| v + share * (blurred.as_ref().map_or(v, |b| b[c]) - v));
            }
            Tool::Culture { culture, folk } => {
                let land = self.ragged(&under, stroke.radius_km);
                self.culture(&land, *culture, first, folk);
            }
            Tool::People { family, folk } => self.people(first, folk, *family),
            Tool::Found { name, people } => self.found(first, name.as_deref(), *people),
            Tool::MoveTown => self.move_town(first, last),
            Tool::ChangeTown { name, people } => self.change_town(first, name.as_deref(), *people),
            Tool::Raze => self.raze(first),
            Tool::Live { animal, here } => {
                let cells = self.ragged(&under, stroke.radius_km);
                self.live(animal, *here, cells);
            }
            Tool::Erase => self.erase(&under),
            mark => self.mark(mark, stroke, &under),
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

    /// Change a map of numbers under a stroke: `to(value, share of the brush's strength, cell)`.
    fn shade(&mut self, map: ProductId, under: &[(usize, f64)], to: impl Fn(f64, f64, usize) -> f64) {
        let (Some(mut data), Some(shade)) = (self.painted.remove(map), shade(map)) else { return };
        if let Some(f) = data.scalar_mut() {
            for &(c, away) in under {
                let share = 1.0 - smoothstep(FULL, 1.0, away);
                f.values[c] = to(f64::from(f.values[c]), share, c).clamp(shade.low, shade.high) as f32;
            }
        }
        self.painted.insert(data);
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
            let Some(mut data) = self.painted.remove(p) else { continue };
            match (&mut data, self.made.get(p)) {
                (ProductData::Provinces(p), Some(ProductData::Provinces(made))) => give_back(p, made, under),
                (ProductData::Cultures(p), Some(ProductData::Cultures(made))) => {
                    give_back(p, made, under);
                    as_made(p, made, under);
                }
                (ProductData::Plates(p), Some(ProductData::Plates(made))) => {
                    plates::undrive(self.grid, p, made, under);
                    give_back(p, made, under);
                }
                (data, Some(made)) => {
                    if let (Some(f), Some(made)) = (data.scalar_mut(), made.scalar()) {
                        under.iter().for_each(|&(c, _)| f.values[c] = made.values[c]);
                    }
                }
                (_, None) => {}
            }
            self.painted.insert(data);
        }
        self.give_back_towns(under);
        self.give_back_marks(under);
        self.give_back_animals(under);
    }
}

/// Give the cells under a stroke back to the regions `made` has there, and drop the painted
/// regions left with none.
pub(crate) fn give_back<E: Clone>(p: &mut Partition<E>, made: &Partition<E>, under: &[(usize, f64)]) {
    for &(c, _) in under {
        p.owner.values[c] = made.owner.values[c];
        if let Some((key, row)) = made.owner_of(c as Cell).and_then(|k| Some((k, made.table.get(k)?))) {
            p.table.rows.entry(key).or_insert_with(|| row.clone());
        }
    }
    let kept: HashSet<u32> = p.owner.values.iter().copied().collect();
    p.table.rows.retain(|k, _| kept.contains(&(k.0 as u32)) || made.table.rows.contains_key(k));
}

/// Make the regions under a stroke what they were: a changed people under the brush is so.
pub(crate) fn as_made<E: Clone>(p: &mut Partition<E>, made: &Partition<E>, under: &[(usize, f64)]) {
    let there: HashSet<Key> = under.iter().filter_map(|&(c, _)| made.owner_of(c as Cell)).collect();
    p.table.rows.extend(there.into_iter().filter_map(|k| Some((k, made.table.get(k)?.clone()))));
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
pub(crate) fn way(path: &[(f64, f64)], step: f64) -> Vec<UnitVec3> {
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
        Canvas { grid, radius_km: R, seed: Seed(5), land: vec![true; grid.len()], painted: made.clone(), made, fill: &|_, _, _| None }
    }

    fn stroke(tool: Tool, radius_km: f64, path: &[(f64, f64)]) -> Stroke {
        Stroke { tool, radius_km, path: path.to_vec() }
    }

    fn raise(by: f64) -> Tool {
        Tool::Raise { by, map: heights() }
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
                c.draw(&stroke(raise(1000.0), 800.0, &[at]));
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
        c.draw(&stroke(raise(1000.0), 1000.0, &there));
        assert!((c.height(0.0, 20.0) - 1305.0).abs() < 10.0 && (c.height(0.0, 60.0) - 705.0).abs() < 1.0, "{} m", c.height(0.0, 20.0));
        let halfway = c.height(6.0, 20.0) - 305.0;
        assert!((100.0..900.0).contains(&halfway), "fades to its edge: {halfway:.0} m");
        c.draw(&stroke(Tool::Smooth { map: heights() }, 1000.0, &there));
        assert!((500.0..1200.0).contains(&c.height(0.0, 20.0)), "smoothed: {} m", c.height(0.0, 20.0));
        c.draw(&stroke(Tool::Level { map: heights() }, 800.0, &[(0.0, 60.0), (0.0, 20.0)]));
        assert!((c.height(0.0, 20.0) - 705.0).abs() < 1.0 && (c.height(0.0, 40.0) - 705.0).abs() < 1.0, "level with where it began: {} m", c.height(0.0, 20.0));
        c.draw(&stroke(raise(6000.0), 800.0, &there));
        c.draw(&stroke(raise(6000.0), 800.0, &there));
        assert!(c.height(0.0, 20.0) <= 12_000.0, "no higher than ground goes");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-004"))]
    fn erasing_gives_back_what_was_there() {
        let grid = map(360);
        let mut c = canvas(&grid);
        let path = [(40.0, 0.0), (50.0, 40.0)];
        c.draw(&stroke(RANGE, 300.0, &path));
        c.draw(&stroke(raise(-500.0), 300.0, &path));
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
            Stroke { tool: raise(f64::INFINITY), ..sound.clone() },
            Stroke { tool: Tool::Ground { kind: GeologicProvince::OceanTrench, rate_cm_yr: 0.0, age_ma: 0.0 }, ..sound.clone() },
        ];
        assert!(unsound.iter().all(|s| s.check().is_err()));
        assert!(check(&vec![sound.clone(); MOST_STROKES + 1]).is_err());
        assert!(check(&[Stroke { path: vec![(0.0, 0.0); MOST_POINTS + 1], ..sound }]).is_err());
        let read: Stroke = serde_json::from_str(r#"{"tool":"ground","kind":"platform","radius_km":100,"path":[[1,2],[3,4]]}"#).unwrap();
        assert_eq!(read.path, [(1.0, 2.0), (3.0, 4.0)]);
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-011"))]
    fn any_map_is_painted_within_its_ends() {
        let grid = map(90);
        for shade in SHADES {
            let mut c = canvas(&grid);
            let mid = 0.5 * (shade.low + shade.high);
            let flat = ProductData::from_scalar(shade.map, Field::from_values(grid.spec(), vec![mid as f32; grid.len()])).unwrap();
            c.made.insert(flat.clone());
            c.painted.insert(flat);
            let mut now = |tool: Tool| {
                c.draw(&stroke(tool, 1500.0, &[(0.0, 0.0)]));
                f64::from(c.painted.get(shade.map).unwrap().scalar().unwrap().values[grid.locate(UnitVec3::from_lat_lon(0.0, 0.0)) as usize])
            };
            let near = |a: f64, b: f64| (a - b).abs() < 0.01 * (shade.high - shade.low);
            assert!(near(now(Tool::Raise { by: shade.by, map: shade.map }), mid + shade.by), "{}", shade.name);
            assert!(near(now(Tool::Set { to: shade.low, map: shade.map }), shade.low));
            assert!(now(Tool::Raise { by: shade.low - shade.high, map: shade.map }) >= shade.low - 1e-3, "no lower than it goes");
        }
        let sound = |tool: Tool| stroke(tool, 300.0, &[(0.0, 0.0)]).check();
        assert!(sound(Tool::Set { to: 99.0, map: ProductId::Technology }).is_err() && sound(Tool::Level { map: ProductId::Biome }).is_err());
        assert!(sound(Tool::People { family: false, folk: Folk { namer: Some("nurse".into()), ..Folk::default() } }).unwrap_err().contains("norse"));
        assert!(sound(Tool::Found { name: Some(" ".into()), people: 500.0 }).is_err() && sound(Tool::Found { name: None, people: 1.0 }).is_err());
        assert!(
            sound(Tool::Culture { culture: Some(0), folk: Folk::default() }).is_err()
                && sound(Tool::Culture { culture: Some(FIRST_KEY), folk: Folk { technology: Some(7.0), ..Folk::default() } }).is_err()
        );
    }
}
