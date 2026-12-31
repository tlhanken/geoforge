//! Old blocks of continental crust: each continent's cratons and the terranes welded to them.
//!
//! Blocks ride their plates: they are drawn inside each plate's continental crust and never
//! change the plates. Their count follows the world's history (how much its plate edges have
//! done, how old its continents are), not its gravity.

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::surface::{Block, BlockKind, BoundaryKind, BoundarySegment, CrustType};
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

/// A continent of area A holds about √(A / A₀) blocks; A₀ on Earth, km² (North America and
/// Eurasia 5–8 blocks, Australia 2–4).
pub const EARTH_BLOCK_AREA_KM2: f64 = 1_000_000.0;
/// Earth's tectonic activity: the length of its convergent and divergent plate edges times
/// their rate, per unit surface, cm/yr·km per km² (PB2002 on a half-degree grid).
pub const EARTH_ACTIVITY: f64 = 1.35e-3;
/// Mean age of Earth's continental crust in the model (PB2002 plates), Ma.
pub const EARTH_CONTINENT_AGE_MA: f64 = 1760.0;
/// How far the world's history can shrink or grow the blocks against Earth's.
pub const BLOCK_SCALE_RANGE: (f64, f64) = (0.3, 3.0);
/// Block edges are drawn in a warped space, so they wander instead of running straight: each
/// place moves by noise of this many cycles per radian (features ~600 km across on Earth,
/// down to ~160 km) and this strength (moves of up to ~400 km).
const WARP_FREQ: f64 = 10.0;
const WARP: f64 = 0.2;
/// How many points [`Ground::drawn_in`] draws before it gives up.
const DRAW_TRIES: usize = 100_000;

/// A new seed is drawn from the cells at least this share of the farthest cell's distance
/// from the blocks already placed.
const SEED_SPREAD: f64 = 0.75;

/// A terrane's strength by its age: young accreted crust is weak, old crust nearly as strong
/// as a craton.
#[must_use]
pub fn terrane_strength(age_ma: f64) -> f64 {
    0.2 + 0.5 * smoothstep(300.0, 2500.0, age_ma)
}

/// A terrane of this age: its row in the blocks table.
#[must_use]
pub fn terrane(age_ma: f64) -> Block {
    Block { kind: BlockKind::Terrane, age_ma, strength: terrane_strength(age_ma) }
}

/// An old mountain belt that last rose this long ago: its row in the blocks table, as weak as
/// a terrane of its age.
#[must_use]
pub fn belt(age_ma: f64) -> Block {
    Block { kind: BlockKind::Belt, age_ma, strength: terrane_strength(age_ma) }
}

/// A rigid lid or ice shell: one block, as old as the world, at full strength.
#[must_use]
pub fn lid(grid: &dyn Grid, age_ma: f64) -> Partition<Block> {
    let mut table = Table::new();
    table.insert(Key(1), Block { kind: BlockKind::Lid, age_ma, strength: 1.0 });
    Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table }
}

/// How much the world's plate edges do: convergent and divergent edge length times rate, per
/// unit surface (cm/yr·km per km²).
#[must_use]
pub fn activity(segments: &[BoundarySegment], radius_km: f64) -> f64 {
    let work: f64 = segments.iter().filter(|s| s.kind != BoundaryKind::Transform).map(|s| s.length_km * s.rate_cm_yr.abs()).sum();
    work / (4.0 * std::f64::consts::PI * radius_km * radius_km)
}

/// The area that sets block size (A₀): smaller for worlds whose plate edges do more and whose
/// continents are older, km².
#[must_use]
pub fn block_area_km2(activity: f64, continent_age_ma: f64) -> f64 {
    let vigour = (activity.max(1e-9) / EARTH_ACTIVITY).sqrt();
    let age = (continent_age_ma.max(1.0) / EARTH_CONTINENT_AGE_MA).sqrt();
    let (lo, hi) = BLOCK_SCALE_RANGE;
    EARTH_BLOCK_AREA_KM2 * (1.0 / (vigour * age)).clamp(lo, hi)
}

/// Each plate's cratons (its shields), each a set of cells, and their age.
pub type Cratons = BTreeMap<u32, (Vec<Vec<Cell>>, f64)>;

/// What blocks are drawn on.
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    /// Plate of each cell.
    pub owner: &'a [u32],
    pub crust: &'a [CrustType],
    pub age: Option<&'a [f32]>,
    pub radius_km: f64,
    pub cratons: &'a Cratons,
}

#[derive(PartialEq)]
struct Item(f64, Cell, u32);
impl Eq for Item {}
impl Ord for Item {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then_with(|| o.1.cmp(&self.1))
    }
}
impl PartialOrd for Item {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ground<'_> {
    fn area_km2(&self, cells: &[Cell]) -> f64 {
        cells.iter().map(|&c| self.grid.area_sr(c)).sum::<f64>() * self.radius_km * self.radius_km
    }

    /// Where each continental cell lies in the warped space block edges are drawn in (see
    /// [`WARP`]); other cells stay put.
    fn warped(&self, seed: u64) -> Vec<UnitVec3> {
        let n = [0x0B10_C5ED, 0x5EA1_ED6E, 0x7E44_A1E5].map(|k| TerrainNoise::new(seed ^ k));
        (0..self.grid.len() as Cell)
            .into_par_iter()
            .map(|c| {
                let p = self.grid.center(c);
                if self.crust[c as usize] != CrustType::Continental {
                    return p;
                }
                let [x, y, z] = [0, 1, 2].map(|i| WARP * n[i].fbm(p, WARP_FREQ, 3));
                (p.v() + Vec3::new(x, y, z)).normalized().unwrap_or(p)
            })
            .collect()
    }

    /// Grow labelled sources over `allowed` cells, measuring steps between `warped` places, so
    /// the fronts meet along wandering edges. Returns each reached cell's label and cost.
    fn grow(&self, sources: &[(Cell, u32)], allowed: &dyn Fn(Cell) -> bool, warped: &[UnitVec3]) -> BTreeMap<Cell, (u32, f64)> {
        let mut best = BTreeMap::new();
        self.grow_on(&mut best, sources, allowed, warped);
        best
    }

    /// Grow more sources over what others reached already, `best`, taking the ground nearer to
    /// them.
    fn grow_on(&self, best: &mut BTreeMap<Cell, (u32, f64)>, sources: &[(Cell, u32)], allowed: &dyn Fn(Cell) -> bool, warped: &[UnitVec3]) {
        let mut heap = BinaryHeap::new();
        for &(c, l) in sources {
            if best.insert(c, (l, 0.0)).is_none_or(|(_, d)| d > 0.0) {
                heap.push(Item(0.0, c, l));
            }
        }
        while let Some(Item(d, c, l)) = heap.pop() {
            if best.get(&c).is_some_and(|&(_, b)| d > b) {
                continue;
            }
            for n in self.grid.neighbors(c).iter() {
                if !allowed(n) {
                    continue;
                }
                let step = warped[c as usize].angle_to(warped[n as usize]) * self.radius_km;
                let nd = d + step;
                if best.get(&n).is_none_or(|&(_, b)| nd < b) {
                    best.insert(n, (l, nd));
                    heap.push(Item(nd, n, l));
                }
            }
        }
    }

    /// The blocks: every plate's continental crust divided into its cratons and terranes
    /// about `area_km2` (A₀) in size. Ocean floor is in no block (key 0).
    #[must_use]
    pub fn blocks(&self, area_km2: f64, seed: u64) -> Partition<Block> {
        let warped = self.warped(seed);
        let mut plates: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for c in self.grid.cells().filter(|&c| self.crust[c as usize] == CrustType::Continental && self.owner[c as usize] != 0) {
            plates.entry(self.owner[c as usize]).or_default().push(c);
        }
        let mut out = vec![0u32; self.grid.len()];
        let mut table = Table::new();
        let drawn: Vec<Vec<(Block, Vec<Cell>)>> = plates.par_iter().map(|(&k, cont)| self.plate_blocks(k, cont, area_km2, seed, &warped)).collect();
        for (row, cells) in drawn.into_iter().flatten() {
            let key = table.rows.len() as u32 + 1;
            for &c in &cells {
                out[c as usize] = key;
            }
            table.insert(Key(u64::from(key)), row);
        }
        Partition { owner: Field::from_values(self.grid.spec(), out), table }
    }

    /// One plate's blocks over its continental cells `cont`: cratons on their shields, then
    /// terranes grown from spread seeds over the rest, and any island no seed reaches.
    fn plate_blocks(&self, k: u32, cont: &[Cell], area_km2: f64, seed: u64, warped: &[UnitVec3]) -> Vec<(Block, Vec<Cell>)> {
        let (owner, crust) = (self.owner, self.crust);
        let allowed = |c: Cell| owner[c as usize] == k && crust[c as usize] == CrustType::Continental;
        let (shields, craton_age) = self.cratons.get(&k).cloned().unwrap_or_default();
        let mut sources: Vec<(Cell, u32)> = Vec::new();
        let mut rows: Vec<Block> = Vec::new();
        for shield in shields.iter().filter(|s| !s.is_empty()) {
            let l = rows.len() as u32;
            sources.extend(shield.iter().map(|&c| (c, l)));
            rows.push(Block { kind: BlockKind::Craton, age_ma: craton_age, strength: 1.0 });
        }
        let shield_cells = sources.len();
        // At least one terrane holds the ground beyond the shields.
        let n = ((self.area_km2(cont) / area_km2).sqrt().round() as usize).max(rows.len() + usize::from(shield_cells < cont.len()));
        // How far all of it lies from the blocks so far.
        let mut apart = self.grow(&sources, &allowed, warped);
        while rows.len() < n {
            // Each terrane's seed draws from its own stream (by plate and terrane), so one drawn
            // elsewhere at another resolution moves no other.
            let mut rng = StdRng::seed_from_u64(seed ^ u64::from(k).wrapping_mul(0x9E37_79B9_7F4A_7C15).rotate_left(23) ^ (rows.len() as u64 + 1).wrapping_mul(0xD1B5_4A32_D192_ED03));
            let Some(c) = self.terrane_seed(cont, &apart, &mut rng) else { break };
            sources.push((c, rows.len() as u32));
            self.grow_on(&mut apart, &[(c, rows.len() as u32)], &allowed, warped);
            rows.push(terrane(0.0));
        }
        // Cratons keep to their shields; the terranes grow over the rest.
        let in_shield: std::collections::BTreeSet<Cell> = sources[..shield_cells].iter().map(|&(c, _)| c).collect();
        let mut reached: BTreeMap<Cell, (u32, f64)> = sources[..shield_cells].iter().map(|&(c, l)| (c, (l, 0.0))).collect();
        reached.extend(self.grow(&sources[shield_cells..], &|c| allowed(c) && !in_shield.contains(&c), warped));
        let mut members: Vec<Vec<Cell>> = vec![Vec::new(); rows.len()];
        for (&c, &(l, _)) in &reached {
            members[l as usize].push(c);
        }
        // Ground no seed reaches (an island apart from the rest): a terrane of its own.
        let mut rest: Vec<Cell> = cont.iter().copied().filter(|c| !reached.contains_key(c)).collect();
        while let Some(&c0) = rest.first() {
            let piece = self.grow(&[(c0, 0)], &|c| allowed(c) && !reached.contains_key(&c), warped);
            members.push(piece.keys().copied().collect());
            rows.push(terrane(0.0));
            rest.retain(|c| !piece.contains_key(c));
        }
        // How far out each cell lies: from the cratons, or the first terrane where none.
        let out_from = self.grow(&sources[..shield_cells.max(1).min(sources.len())], &allowed, warped);
        rows.into_iter()
            .zip(members)
            .filter(|(_, cells)| !cells.is_empty())
            .map(|(row, cells)| (if row.kind == BlockKind::Terrane { terrane(self.terrane_age(&cells, &out_from, craton_age)) } else { row }, cells))
            .collect()
    }

    /// A terrane's seed, spread out: drawn from the cells far from every block so far (any
    /// cell when there is none); `None` when no ground is left far enough away.
    fn terrane_seed(&self, cont: &[Cell], apart: &BTreeMap<Cell, (u32, f64)>, rng: &mut StdRng) -> Option<Cell> {
        if apart.is_empty() {
            let on: std::collections::BTreeSet<Cell> = cont.iter().copied().collect();
            return self.drawn_in(rng, &|c| on.contains(&c)).or_else(|| cont.first().copied());
        }
        let far = apart.values().map(|&(_, v)| v).fold(0.0, f64::max);
        let pool: std::collections::BTreeSet<Cell> = apart.iter().filter(|(_, (_, v))| far > 0.0 && *v >= SEED_SPREAD * far).map(|(&c, _)| c).collect();
        self.drawn_in(rng, &|c| pool.contains(&c)).or_else(|| pool.first().copied())
    }

    /// The cell under a point drawn evenly over the sphere until one falls where `keep` holds
    /// (a few tries in ten thousand at most), so the same draw finds the same place at any
    /// resolution; `None` when none does.
    fn drawn_in(&self, rng: &mut StdRng, keep: &dyn Fn(Cell) -> bool) -> Option<Cell> {
        (0..DRAW_TRIES).find_map(|_| {
            let z: f64 = rng.gen_range(-1.0..1.0);
            let c = self.grid.locate(UnitVec3::from_lat_lon(z.asin().to_degrees(), rng.gen_range(-180.0..180.0)));
            keep(c).then_some(c)
        })
    }

    /// A terrane's age: its crust's mean age where crust ages are known, else younger the
    /// farther it lies from the cratons.
    fn terrane_age(&self, cells: &[Cell], out_from: &BTreeMap<Cell, (u32, f64)>, craton_age: f64) -> f64 {
        let n = cells.len().max(1) as f64;
        match self.age {
            Some(a) => cells.iter().map(|&c| f64::from(a[c as usize])).sum::<f64>() / n,
            None => {
                let d = cells.iter().map(|c| out_from.get(c).map_or(3000.0, |&(_, v)| v)).sum::<f64>() / n;
                (craton_age.max(1900.0) - 1600.0 * smoothstep(0.0, 3000.0, d)).max(300.0)
            }
        }
    }
}

/// Cells on a block's edge: next to a cell of another block.
#[must_use]
pub fn seams(grid: &dyn Grid, blocks: &Partition<Block>) -> Vec<Cell> {
    let o = &blocks.owner.values;
    grid.cells().filter(|&c| o[c as usize] != 0 && grid.neighbors(c).iter().any(|n| o[n as usize] != 0 && o[n as usize] != o[c as usize])).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::{AnyGrid, GridSpec};

    fn grid() -> AnyGrid {
        GridSpec::Equirect { width: 180, height: 90 }.build().unwrap()
    }

    /// Two plates split at the prime meridian, each with a continent: a cap 20° in radius
    /// centred on the equator at 60°E and at 60°W, with a craton at its middle.
    type World = (Vec<u32>, Vec<CrustType>, Cratons);

    fn world(g: &AnyGrid) -> World {
        use geoforge_core::geom::UnitVec3;
        let owner: Vec<u32> = g.cells().map(|c| if g.center(c).to_lat_lon().lon_deg >= 0.0 { 1 } else { 2 }).collect();
        let centre = |k: u32| UnitVec3::from_lat_lon(0.0, if k == 1 { 60.0 } else { -60.0 });
        let crust: Vec<CrustType> = g.cells().map(|c| if g.center(c).angle_to(centre(owner[c as usize])).to_degrees() < 20.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let mut cratons = BTreeMap::new();
        for k in [1, 2] {
            let shield: Vec<Cell> = g.cells().filter(|&c| owner[c as usize] == k && g.center(c).angle_to(centre(k)).to_degrees() < 6.0).collect();
            cratons.insert(k, (vec![shield], 2500.0));
        }
        (owner, crust, cratons)
    }

    fn ground<'a>(g: &'a AnyGrid, w: &'a World) -> Ground<'a> {
        Ground { grid: g, owner: &w.0, crust: &w.1, age: None, radius_km: 6371.0, cratons: &w.2 }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-BLOCKS-001"))]
    fn continents_are_mosaics_of_blocks() {
        let g = grid();
        let w = world(&g);
        let b = ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2 * 2.0, 7);
        for c in g.cells() {
            let in_block = b.owner.values[c as usize] != 0;
            assert_eq!(in_block, w.1[c as usize] == CrustType::Continental, "every continental cell and no ocean is in a block");
        }
        // Each continent (~15 million km², about 3 blocks of 2 million) has its craton and two terranes.
        let kinds: Vec<BlockKind> = b.table.rows.values().map(|r| r.kind).collect();
        assert_eq!(kinds.iter().filter(|&&k| k == BlockKind::Craton).count(), 2);
        assert_eq!(kinds.len(), 6, "{kinds:?}");
        for r in b.table.rows.values() {
            assert!((0.0..=1.0).contains(&r.strength) && r.age_ma > 0.0);
            if r.kind == BlockKind::Terrane {
                assert!(r.strength < 1.0 && r.age_ma < 2500.0, "terranes are younger and weaker than cratons: {r:?}");
            }
        }
        // The craton keeps its shield.
        let shield = &w.2[&1].0[0];
        let k = b.owner.values[shield[0] as usize];
        assert!(shield.iter().all(|&c| b.owner.values[c as usize] == k));
        assert_eq!(b.table.get(Key(u64::from(k))).unwrap().kind, BlockKind::Craton);
        // A terrane farther from the craton is younger and weaker: a long continent with its
        // craton at the west end, its terranes in a row eastward.
        let owner = vec![1u32; g.len()];
        let lon = |c: Cell| g.center(c).to_lat_lon().lon_deg;
        let crust: Vec<CrustType> =
            g.cells().map(|c| if g.center(c).to_lat_lon().lat_deg.abs() < 12.0 && (20.0..110.0).contains(&lon(c)) { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let shield: Vec<Cell> = g.cells().filter(|&c| crust[c as usize] == CrustType::Continental && lon(c) < 32.0).collect();
        let cratons = Cratons::from([(1, (vec![shield], 2500.0))]);
        let row = Ground { grid: &g, owner: &owner, crust: &crust, age: None, radius_km: 6371.0, cratons: &cratons }.blocks(EARTH_BLOCK_AREA_KM2 * 0.5, 7);
        let mut by_lon: Vec<(f64, f64)> = row
            .table
            .rows
            .iter()
            .filter(|(_, r)| r.kind == BlockKind::Terrane)
            .map(|(key, r)| {
                let cells: Vec<Cell> = g.cells().filter(|&c| u64::from(row.owner.values[c as usize]) == key.0).collect();
                (cells.iter().map(|&c| lon(c)).sum::<f64>() / cells.len() as f64, r.strength)
            })
            .collect();
        by_lon.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert!(by_lon.len() >= 4, "{by_lon:?}");
        assert!(by_lon.first().unwrap().1 > by_lon.last().unwrap().1, "{by_lon:?}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-BLOCKS-002"))]
    fn blocks_ride_their_plates() {
        let g = grid();
        let w = world(&g);
        let b = ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2, 3);
        let mut plate_of: BTreeMap<u32, u32> = BTreeMap::new();
        for c in g.cells() {
            let k = b.owner.values[c as usize];
            if k != 0 {
                assert_eq!(*plate_of.entry(k).or_insert(w.0[c as usize]), w.0[c as usize], "block {k} spans two plates");
            }
        }
        // A lid is one block over everything.
        let l = lid(&g, 4500.0);
        assert!(l.owner.values.iter().all(|&k| k == 1));
        assert_eq!(l.table.get(Key(1)).unwrap().kind, BlockKind::Lid);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-BLOCKS-003"))]
    fn blocks_are_deterministic() {
        let g = grid();
        let w = world(&g);
        let a = ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2, 11);
        assert_eq!(a, ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2, 11));
        assert_ne!(a.owner, ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2, 12).owner, "another seed, other blocks");
        // A grid half as fine draws the same blocks: most ground lies in the same one.
        let coarse: AnyGrid = GridSpec::Equirect { width: 90, height: 45 }.build().unwrap();
        let wc = world(&coarse);
        let alike = |seed: u64| {
            let (a, b) = (ground(&g, &w).blocks(EARTH_BLOCK_AREA_KM2, seed), ground(&coarse, &wc).blocks(EARTH_BLOCK_AREA_KM2, seed));
            let cont: Vec<Cell> = g.cells().filter(|&c| a.owner.values[c as usize] != 0 && b.owner.values[coarse.locate(g.center(c)) as usize] != 0).collect();
            // Each block's key on the coarse grid: the one most of its ground falls in.
            let mut votes: BTreeMap<(u32, u32), usize> = BTreeMap::new();
            for &c in &cont {
                *votes.entry((a.owner.values[c as usize], b.owner.values[coarse.locate(g.center(c)) as usize])).or_default() += 1;
            }
            let mut key: BTreeMap<u32, (u32, usize)> = BTreeMap::new();
            for (&(fine, coarse), &n) in &votes {
                let e = key.entry(fine).or_insert((coarse, n));
                if n > e.1 {
                    *e = (coarse, n);
                }
            }
            let same = cont.iter().filter(|&&c| key[&a.owner.values[c as usize]].0 == b.owner.values[coarse.locate(g.center(c)) as usize]).count();
            same as f64 / cont.len() as f64
        };
        let mean = (11..19).map(alike).sum::<f64>() / 8.0;
        assert!(mean > 0.7, "{mean:.2} of the ground is in the same block on a coarser grid");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-BLOCKS-004"))]
    fn block_edges_wander() {
        // Two terranes grown from seeds 24° apart north and south on one continent meet along
        // the equator; the edge between them bends at a few hundred km, so it strays from a
        // smooth line through it by tens of km (a straight edge on these 55 km cells strays
        // ~20 km, by its steps alone).
        let g: AnyGrid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let home = geoforge_core::geom::UnitVec3::from_lat_lon(0.0, 60.0);
        let crust: Vec<CrustType> = g.cells().map(|c| if g.center(c).angle_to(home).to_degrees() < 30.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let owner = vec![1u32; g.len()];
        let cratons = Cratons::new();
        let ground = Ground { grid: &g, owner: &owner, crust: &crust, age: None, radius_km: 6371.0, cratons: &cratons };
        let seed = |lat: f64| g.locate(geoforge_core::geom::UnitVec3::from_lat_lon(lat, 60.0));
        let grown = ground.grow(&[(seed(12.0), 0), (seed(-12.0), 1)], &|c| crust[c as usize] == CrustType::Continental, &ground.warped(5));
        // The edge's latitude along each column from 45°E to 75°E.
        let edge: Vec<(f64, f64)> = (0..g.len() as Cell)
            .filter(|&c| grown.get(&c).is_some_and(|&(l, _)| l == 0) && g.neighbors(c).iter().any(|n| grown.get(&n).is_some_and(|&(l, _)| l == 1)))
            .map(|c| g.center(c).to_lat_lon())
            .filter(|p| (45.0..75.0).contains(&p.lon_deg))
            .map(|p| (p.lon_deg, p.lat_deg))
            .collect();
        // Strays from its own 600 km running mean.
        let km = 111.2;
        let stray: Vec<f64> = edge
            .iter()
            .map(|&(x, y)| {
                let near: Vec<f64> = edge.iter().filter(|p| (p.0 - x).abs() * km < 300.0).map(|p| p.1).collect();
                (y - near.iter().sum::<f64>() / near.len() as f64) * km
            })
            .collect();
        let rms = (stray.iter().map(|s| s * s).sum::<f64>() / stray.len() as f64).sqrt();
        assert!(rms > 50.0, "the edge runs nearly straight: {rms:.1} km from its running mean");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-BLOCKS-005"))]
    fn block_sizes_follow_history() {
        // Earth's history gives Earth's size; busier plate edges and older continents give
        // smaller blocks, quieter and younger larger; never past the clamp.
        assert!((block_area_km2(EARTH_ACTIVITY, EARTH_CONTINENT_AGE_MA) - EARTH_BLOCK_AREA_KM2).abs() < 1.0);
        assert!(block_area_km2(2.0 * EARTH_ACTIVITY, EARTH_CONTINENT_AGE_MA) < EARTH_BLOCK_AREA_KM2);
        assert!(block_area_km2(0.5 * EARTH_ACTIVITY, EARTH_CONTINENT_AGE_MA) > EARTH_BLOCK_AREA_KM2);
        assert!(block_area_km2(EARTH_ACTIVITY, 2.0 * EARTH_CONTINENT_AGE_MA) < EARTH_BLOCK_AREA_KM2);
        assert!(block_area_km2(1e6, 1e6) >= EARTH_BLOCK_AREA_KM2 * BLOCK_SCALE_RANGE.0 - 1.0);
        // Activity counts convergent and divergent edges, by length and rate.
        let seg = |kind, rate| BoundarySegment { a: Key(1), b: Key(2), kind, cells: vec![], rate_cm_yr: rate, length_km: 1000.0, cell_rates_cm_yr: vec![] };
        let slow = activity(&[seg(BoundaryKind::Convergent, 2.0)], 6371.0);
        assert!(activity(&[seg(BoundaryKind::Convergent, 4.0)], 6371.0) > slow);
        assert!(activity(&[seg(BoundaryKind::Convergent, 2.0), seg(BoundaryKind::Divergent, 2.0)], 6371.0) > slow);
        assert_eq!(activity(&[seg(BoundaryKind::Transform, 9.0)], 6371.0), 0.0);
        // And so the same continent holds more blocks.
        let g = grid();
        let w = world(&g);
        let busy = ground(&g, &w).blocks(block_area_km2(3.0 * EARTH_ACTIVITY, EARTH_CONTINENT_AGE_MA), 5).table.rows.len();
        let quiet = ground(&g, &w).blocks(block_area_km2(0.3 * EARTH_ACTIVITY, EARTH_CONTINENT_AGE_MA), 5).table.rows.len();
        assert!(busy > quiet, "{busy} blocks on a busy world, {quiet} on a quiet one");
    }
}
