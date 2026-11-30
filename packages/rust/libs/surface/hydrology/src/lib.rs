//! Hydrology layer: river network, lakes and drainage basins.
//!
//! 1. **Runoff** from the climate's water balance: actual evaporation follows Budyko's curve
//!    (Fu's form), so arid land yields almost nothing and wet land most of its rain.
//! 2. **Drainage**: priority-flood from the sea (Barnes et al. 2014). Every land cell gets a
//!    downstream neighbour, depressions included, in one pass.
//! 3. **Lakes**: each closed depression is tested with its water balance. If inflow plus
//!    rain on the lake beats evaporation from the full lake, it fills to its sill and
//!    overflows. If not, it is endorheic: the lake shrinks until evaporation matches inflow,
//!    and nothing flows on (Caspian, Great Salt Lake, Chad); a basin with too little water is
//!    left as a dry pan. Overflowing lakes only last where something keeps the basin open
//!    against the river cutting its sill and sediment filling it: active rifting (Baikal,
//!    Tanganyika), great depth, or recent glaciation (cold regions). Elsewhere the
//!    depression is treated as an alluvial plain the river runs straight through.
//!    Depressions under ice (very cold) hold no lakes.
//! 4. **Rivers**: discharge accumulated downstream; reaches above a threshold form the
//!    network, ordered by Strahler number.
//! 5. **Watersheds**: each cell's terminal outlet, the sea or a closed lake. A desert basin
//!    yielding almost nothing has no river to the sea — its channels die out on the way — so
//!    it is closed even where its slope runs seaward.

pub mod erosion;
pub mod methane;

pub use erosion::Erosion;
pub use methane::MethaneCycle;

use geoforge_body::BodyContext;
use geoforge_climate::pet_mm;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Edge, Field, Network, Partition, Table};
use geoforge_products::surface::{Lake, RiverNode, RiverReach, Watershed};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Share of the river threshold a cell must receive from upstream to carry a river.
const RIVER_INFLOW_SHARE: f64 = 0.5;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct HydrologyParams {
    /// Shallowest depression kept as a lake basin, m.
    pub min_lake_depth_m: f64,
    /// Overflowing lakes at least this deep survive anywhere, m.
    pub deep_lake_m: f64,
    /// Overflowing lakes survive where the mean temperature is below this (glacial terrain), °C.
    pub glacial_lake_max_c: f64,
    /// No lakes where the mean temperature is below this (ice-covered), °C.
    pub ice_c: f64,
    /// Smallest mean discharge drawn as a river, m³/s.
    pub min_river_m3_s: f64,
    /// Smallest drainage basin given its own watershed key, km².
    pub min_basin_km2: f64,
    /// Fu's Budyko parameter (higher = more evaporation for the same aridity).
    pub budyko_w: f64,
    /// Open-water evaporation relative to land potential evapotranspiration.
    pub lake_evaporation_factor: f64,
    /// Fraction of a river's flow lost per 1000 km through fully arid land (seepage and
    /// evaporation from the channel, as on the Nile or Niger).
    pub arid_channel_loss_per_1000km: f64,
    /// Largest area an overflowing lake keeps; bigger basins are taken as partly filled with
    /// sediment and keep only their deepest part, km².
    pub max_open_lake_km2: f64,
    /// A basin of at least `min_basin_km2` whose land yields less than this on average, mm/yr,
    /// has no river to the sea: its channels die out in the desert and the basin is closed
    /// (the Sahara's, Arabia's and Central Asia's: Lake Eyre's basin yields ~3 mm/yr, while the
    /// Orange, at ~11, still reaches the sea). 0 to keep every basin open by its slope.
    pub dead_runoff_mm: f64,
}

impl Default for HydrologyParams {
    fn default() -> Self {
        Self {
            min_lake_depth_m: 15.0,
            deep_lake_m: 300.0,
            glacial_lake_max_c: 3.0,
            ice_c: -10.0,
            min_river_m3_s: 50.0,
            min_basin_km2: 20_000.0,
            budyko_w: 3.0,
            lake_evaporation_factor: 1.4,
            arid_channel_loss_per_1000km: 0.35,
            max_open_lake_km2: 80_000.0,
            dead_runoff_mm: 10.0,
        }
    }
}

/// Mean annual runoff (mm/yr) from precipitation and potential evaporation (Fu 1981).
#[must_use]
pub fn runoff_mm(p: f64, pet: f64, w: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    let phi = pet / p;
    let aet = p * (1.0 + phi - (1.0 + phi.powf(w)).powf(1.0 / w));
    (p - aet).max(0.0)
}

#[derive(PartialEq)]
struct Item(f64, u64, Cell);
impl Eq for Item {}
impl Ord for Item {
    fn cmp(&self, o: &Self) -> Ordering {
        // Min-heap on level, FIFO among equals.
        o.0.partial_cmp(&self.0).unwrap_or(Ordering::Equal).then_with(|| o.1.cmp(&self.1))
    }
}
impl PartialOrd for Item {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Drainage of a surface: downstream neighbour per land cell, filled levels and the order
/// cells were reached (downstream first).
pub struct Drainage {
    pub parent: Vec<u32>,
    pub filled: Vec<f64>,
    pub order: Vec<Cell>,
}

pub const NONE: u32 = u32::MAX;

/// Priority-flood from the sea. Cells with `elev < 0` are sea; `parent` of sea cells is NONE.
#[must_use]
pub fn drainage(grid: &dyn Grid, elev: &[f32]) -> Drainage {
    drainage_with(grid, elev, None)
}

/// Coherent micro-relief in [0, 1] for routing water across flats (sediment plains, filled
/// basins): without it, flow on a flat follows the grid in straight parallel lines.
#[must_use]
pub fn flat_jitter(grid: &dyn Grid, seed: u64) -> Vec<f32> {
    let noise = geoforge_surface_common::noise::TerrainNoise::new(seed);
    (0..grid.len() as Cell).map(|c| (0.5 + noise.fbm(grid.center(c), 30.0, 4)).clamp(0.0, 1.0) as f32).collect()
}

/// [`drainage`] with optional flat-routing jitter (see [`flat_jitter`]).
#[must_use]
pub fn drainage_with(grid: &dyn Grid, elev: &[f32], jitter: Option<&[f32]>) -> Drainage {
    let n = grid.len();
    let mut parent = vec![NONE; n];
    let mut filled: Vec<f64> = elev.iter().map(|&e| f64::from(e)).collect();
    let mut seen = vec![false; n];
    let mut heap = BinaryHeap::new();
    let mut tick = 0u64;
    for c in grid.cells() {
        if elev[c as usize] < 0.0 {
            seen[c as usize] = true;
            if grid.neighbors(c).iter().any(|nb| elev[nb as usize] >= 0.0) {
                heap.push(Item(filled[c as usize], tick, c));
                tick += 1;
            }
        }
    }
    let mut order = Vec::new();
    // No land touches the sea (a world of one ocean-free continent): drain to the lowest cell.
    if heap.is_empty() {
        if let Some(c) = grid.cells().min_by(|&a, &b| elev[a as usize].total_cmp(&elev[b as usize])) {
            seen[c as usize] = true;
            heap.push(Item(filled[c as usize], 0, c));
            order.push(c);
        }
    }
    while let Some(Item(level, _, c)) = heap.pop() {
        for nb in grid.neighbors(c).iter() {
            let i = nb as usize;
            if seen[i] {
                continue;
            }
            seen[i] = true;
            parent[i] = c;
            let eps = 1e-3 * (1.0 + 20.0 * jitter.map_or(0.0, |j| f64::from(j[i])));
            filled[i] = f64::from(elev[i]).max(level + eps);
            order.push(nb);
            heap.push(Item(filled[i], tick, nb));
            tick += 1;
        }
    }
    Drainage { parent, filled, order }
}

pub struct Hydrology;

struct Basin {
    cells: Vec<Cell>,
    remaining: usize,
    ext_inflow: f64,
    out: f64,
    exit: u32,
}

impl Generator for Hydrology {
    type Params = HydrologyParams;
    const NAME: &'static str = "hydrology";
    const VERSION: u32 = 3;
    const LAYER: LayerId = LayerId::Hydrology;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Elevation, ProductId::Precipitation, ProductId::Temperature]
    }
    fn wants() -> &'static [ProductId] {
        &[ProductId::Provinces, ProductId::RoughElevation]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::surface_water(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &HydrologyParams) -> Result<Products, Error> {
        if inputs.rivers().is_some() && inputs.lakes().is_some() && inputs.watersheds().is_some() {
            return Ok(Products::new());
        }
        let elev = &inputs.elevation().ok_or(Error::MissingInput(ProductId::Elevation))?.values;
        let precip = &inputs.precipitation().ok_or(Error::MissingInput(ProductId::Precipitation))?.values;
        let temp = &inputs.temperature().ok_or(Error::MissingInput(ProductId::Temperature))?.values;
        let temp = geoforge_climate::on_ground(temp, inputs.rough_elevation().map(|f| f.values.as_slice()), elev, ctx.body);
        let pet: Vec<f64> = temp.iter().map(|&t| pet_mm(f64::from(t))).collect();
        let precip: Vec<f64> = precip.iter().map(|&v| f64::from(v)).collect();
        let water = Water { elev, precip: &precip, pet: &pet, lake_temp: Some(&temp), sea: true, inventory_km3: None };
        Ok(drain(ctx, inputs, &water, p))
    }
}

/// What a world's liquid does on its ground: the heights, the rain and the evaporative demand
/// (mm/yr of the liquid), and the mean temperature that freezes or keeps lakes (`None`: a
/// liquid whose lakes neither freeze nor fill, every closed depression keeps its lake). `sea`:
/// ground below datum is sea; without one the world drains to its lowest point. A world with
/// little liquid fills only as many lakes as its `inventory_km3` holds.
pub(crate) struct Water<'a> {
    pub elev: &'a [f32],
    pub precip: &'a [f64],
    pub pet: &'a [f64],
    pub lake_temp: Option<&'a [f32]>,
    pub sea: bool,
    /// All the liquid the lakes may hold, km³ (`None`: no limit).
    pub inventory_km3: Option<f64>,
}

/// Rivers, lakes and watersheds of `w`, those `inputs` lack.
pub(crate) fn drain(ctx: &RunContext<'_>, inputs: &Products, w: &Water, p: &HydrologyParams) -> Products {
    let mut out = Products::new();
    let g = Ground::new(ctx, w, p);
    let mut basins = Basins::find(&g, inputs, w, p);
    let (acc, lake_cells) = basins.accumulate(&g, p);
    let (lake_owner, lake_table) = lakes(&g, lake_cells, w);
    let spec = ctx.grid.spec();
    if inputs.rivers().is_none() {
        out.insert(ProductData::Rivers(rivers(&g, &acc, &lake_owner, p)));
    }
    if inputs.lakes().is_none() {
        out.insert(ProductData::Lakes(Partition { owner: Field::from_values(spec, lake_owner), table: lake_table }));
    }
    if inputs.watersheds().is_none() {
        out.insert(ProductData::Watersheds(watersheds(&g, &basins, w, p)));
    }
    out
}

/// A world's ground as the water sees it: heights from the datum, cell areas, what runs off
/// each cell and what a lake on it loses, the share of flow kept crossing it, its drainage.
struct Ground<'a> {
    grid: &'a dyn Grid,
    /// Heights above the datum: sea level, or just under the lowest point of a world without a sea.
    elev: Vec<f32>,
    datum: f32,
    precip: &'a [f64],
    pet: &'a [f64],
    area_km2: Vec<f64>,
    runoff: Vec<f64>,
    e_lake: Vec<f64>,
    /// Fraction of flow kept crossing each cell (channel losses where the land is arid).
    keep: Vec<f64>,
    d: Drainage,
}

impl<'a> Ground<'a> {
    fn new(ctx: &RunContext<'a>, w: &Water<'a>, p: &HydrologyParams) -> Self {
        let grid = ctx.grid;
        let r = ctx.radius_km();
        let n = grid.len();
        // Without a sea, heights from just under the lowest point, which takes what reaches it.
        let datum = if w.sea { 0.0 } else { w.elev.iter().copied().fold(f32::INFINITY, f32::min) + 1e-3 };
        let elev: Vec<f32> = if w.sea { w.elev.to_vec() } else { w.elev.iter().map(|&e| e - datum).collect() };
        let (precip, pet) = (w.precip, w.pet);
        let area_km2: Vec<f64> = (0..n).map(|c| grid.area_sr(c as Cell) * r * r).collect();
        let runoff: Vec<f64> = (0..n).map(|c| runoff_mm(precip[c], pet[c], p.budyko_w)).collect();
        let e_lake: Vec<f64> = pet.iter().map(|v| v * p.lake_evaporation_factor).collect();
        let keep: Vec<f64> = (0..n)
            .map(|c| {
                let aridity = if pet[c] > 0.0 { (1.0 - precip[c] / pet[c]).clamp(0.0, 1.0) } else { 0.0 };
                let len_km = (area_km2[c]).sqrt();
                (1.0 - p.arid_channel_loss_per_1000km).max(1e-6).powf(aridity * len_km / 1000.0)
            })
            .collect();
        let jitter = flat_jitter(grid, ctx.seed(ProductId::Rivers).value());
        let d = drainage_with(grid, &elev, Some(&jitter));
        Self { grid, elev, datum, precip, pet, area_km2, runoff, e_lake, keep, d }
    }

    fn len(&self) -> usize {
        self.elev.len()
    }

    fn land(&self, c: usize) -> bool {
        self.elev[c] >= 0.0
    }

    /// Cells sorted from the lowest up.
    fn lowest_first(&self, cells: &[Cell]) -> Vec<Cell> {
        let mut cells = cells.to_vec();
        cells.sort_by(|a, b| self.elev[*a as usize].total_cmp(&self.elev[*b as usize]));
        cells
    }
}

/// A lake's cells: (basin, cells, endorheic, level).
type LakeCells = (usize, Vec<Cell>, bool, f64);

/// The depressions deep enough to hold a lake, and what flows through them.
struct Basins {
    basins: Vec<Basin>,
    /// Each cell's basin; `u32::MAX` outside any, `u32::MAX - 1` in one too shallow or frozen.
    comp: Vec<u32>,
    /// Whether a basin keeps open water when it overflows.
    open_ok: Vec<bool>,
    endorheic: Vec<bool>,
}

impl Basins {
    fn find(g: &Ground<'_>, inputs: &Products, w: &Water, p: &HydrologyParams) -> Self {
        let n = g.len();
        let raised: Vec<bool> = (0..n).map(|c| g.land(c) && g.d.filled[c] - f64::from(g.elev[c]) > 0.5).collect();
        let mut comp = vec![u32::MAX; n];
        let mut basins: Vec<Basin> = Vec::new();
        let mut open_ok: Vec<bool> = Vec::new();
        let rift_cell =
            |c: Cell| inputs.provinces().is_some_and(|pv| pv.owner_of(c).and_then(|k| pv.table.get(k)).is_some_and(|pr| pr.kind == geoforge_products::surface::GeologicProvince::ContinentalRift));
        for s in 0..n {
            if !raised[s] || comp[s] != u32::MAX {
                continue;
            }
            let id = basins.len() as u32;
            let cells = flood(g.grid, s as Cell, &raised, &mut comp, id);
            let depth = cells.iter().map(|&c| g.d.filled[c as usize] - f64::from(g.elev[c as usize])).fold(0.0, f64::max);
            let t_mean = w.lake_temp.map(|t| cells.iter().map(|&c| f64::from(t[c as usize])).sum::<f64>() / cells.len() as f64);
            let rift = cells.iter().any(|&c| rift_cell(c));
            let persistent = rift || depth >= p.deep_lake_m || t_mean.is_none_or(|t| t < p.glacial_lake_max_c);
            if depth < p.min_lake_depth_m || t_mean.is_some_and(|t| t < p.ice_c) {
                for &c in &cells {
                    comp[c as usize] = u32::MAX - 1; // shallow or frozen: ordinary land
                }
            }
            open_ok.push(persistent);
            basins.push(Basin { remaining: cells.len(), cells, ext_inflow: 0.0, out: 0.0, exit: NONE });
        }
        let endorheic = vec![false; basins.len()];
        Self { basins, comp, open_ok, endorheic }
    }

    fn of(&self, c: usize) -> Option<usize> {
        if self.comp[c] < u32::MAX - 1 { Some(self.comp[c] as usize) } else { None }
    }

    /// Accumulate upstream to downstream, resolving each lake when its last cell is done.
    /// Units: mm/yr × km² = 1000 m³/yr.
    fn accumulate(&mut self, g: &Ground<'_>, p: &HydrologyParams) -> (Vec<f64>, Vec<LakeCells>) {
        let mut acc = vec![0.0f64; g.len()];
        let mut lake_cells: Vec<LakeCells> = Vec::new();
        for &c in g.d.order.iter().rev() {
            let ci = c as usize;
            let b = self.of(ci);
            acc[ci] += match b {
                Some(_) => (g.precip[ci] - g.e_lake[ci]) * g.area_km2[ci],
                None => g.runoff[ci] * g.area_km2[ci],
            };
            let par = g.d.parent[ci];
            if par == NONE {
                continue;
            }
            self.pass_on(g, ci, par, &mut acc);
            if let Some(k) = b {
                self.basins[k].remaining -= 1;
                if self.basins[k].remaining == 0 {
                    lake_cells.extend(self.resolve(g, k, &mut acc, p));
                }
            }
        }
        (acc, lake_cells)
    }

    /// Hand cell `ci`'s flow to its downstream neighbour `par`, or to its basin's outflow.
    fn pass_on(&mut self, g: &Ground<'_>, ci: usize, par: u32, acc: &mut [f64]) {
        let b = self.of(ci);
        let pb = self.of(par as usize);
        match b {
            Some(k) if pb != Some(k) => {
                self.basins[k].out += acc[ci];
                self.basins[k].exit = par;
            }
            _ => {
                if b.is_none() && acc[ci] > 0.0 {
                    acc[ci] *= g.keep[ci];
                }
                if let (Some(k), true) = (pb, b.is_none()) {
                    self.basins[k].ext_inflow += acc[ci].max(0.0);
                }
                acc[par as usize] += acc[ci];
            }
        }
    }

    /// Basin `k`, all its cells done: it overflows (on to its exit, open water in its deepest
    /// part if it keeps any) or holds an endorheic lake as large as its inflow keeps wet.
    fn resolve(&mut self, g: &Ground<'_>, k: usize, acc: &mut [f64], p: &HydrologyParams) -> Option<LakeCells> {
        let bk = &self.basins[k];
        let level = bk.cells.iter().map(|&x| g.d.filled[x as usize]).fold(f64::NEG_INFINITY, f64::max);
        if bk.out < 0.0 {
            self.endorheic[k] = true;
            let cells = closed_lake(g, &self.basins[k]);
            let lvl = f64::from(g.elev[*cells.last()? as usize]);
            return Some((k, cells, true, lvl));
        }
        let (exit, outflow) = (bk.exit, bk.out);
        if exit != NONE {
            acc[exit as usize] += outflow;
            if let Some(k2) = self.of(exit as usize) {
                if k2 != k {
                    self.basins[k2].ext_inflow += outflow;
                }
            }
        }
        if !self.open_ok[k] {
            return None;
        }
        // Large basins keep only their deepest part as open water.
        let mut cells = g.lowest_first(&self.basins[k].cells);
        let mut a = 0.0;
        cells.retain(|&x| {
            a += g.area_km2[x as usize];
            a <= p.max_open_lake_km2 || a - g.area_km2[x as usize] == 0.0
        });
        Some((k, cells, false, level))
    }
}

/// The cells around `s` that `raised` marks, flooded from it and given `id` in `comp`.
fn flood(grid: &dyn Grid, s: Cell, raised: &[bool], comp: &mut [u32], id: u32) -> Vec<Cell> {
    let mut stack = vec![s];
    comp[s as usize] = id;
    let mut cells = Vec::new();
    while let Some(c) = stack.pop() {
        cells.push(c);
        for nb in grid.neighbors(c).iter() {
            if raised[nb as usize] && comp[nb as usize] == u32::MAX {
                comp[nb as usize] = id;
                stack.push(nb);
            }
        }
    }
    cells
}

/// A closed basin's lake: grown from its lowest cell while inflow still covers evaporation.
fn closed_lake(g: &Ground<'_>, bk: &Basin) -> Vec<Cell> {
    let mut cells = g.lowest_first(&bk.cells);
    let dry: f64 = cells.iter().map(|&x| g.runoff[x as usize] * g.area_km2[x as usize]).sum();
    let mut bal = bk.ext_inflow + dry;
    let mut j = 0;
    for &x in &cells {
        let xi = x as usize;
        let next = bal - g.runoff[xi] * g.area_km2[xi] + (g.precip[xi] - g.e_lake[xi]) * g.area_km2[xi];
        if next < 0.0 {
            break;
        }
        bal = next;
        j += 1;
    }
    cells.truncate(j);
    cells
}

/// The lakes partition, largest first. A world with only so much liquid fills its lakes
/// where evaporation asks least, the coldest first, until it runs out; the rest are dry pans.
fn lakes(g: &Ground<'_>, lake_cells: Vec<LakeCells>, w: &Water) -> (Vec<u32>, Table<Lake>) {
    let mut lakes_sorted: Vec<_> = lake_cells.iter().map(|(k, cs, endo, lvl)| (cs.iter().map(|&c| g.area_km2[c as usize]).sum::<f64>(), *k, cs, *endo, *lvl)).collect();
    if let Some(inventory_km3) = w.inventory_km3 {
        let demand = |cs: &[Cell]| cs.iter().map(|&c| g.pet[c as usize]).sum::<f64>() / cs.len().max(1) as f64;
        let volume = |cs: &[Cell], lvl: f64| cs.iter().map(|&c| (lvl - f64::from(g.elev[c as usize])).max(0.0) / 1000.0 * g.area_km2[c as usize]).sum::<f64>();
        lakes_sorted.sort_by(|a, b| demand(a.2).total_cmp(&demand(b.2)).then(a.1.cmp(&b.1)));
        let mut held = 0.0;
        lakes_sorted.retain(|l| {
            held += volume(l.2, l.4);
            held <= inventory_km3
        });
    }
    lakes_sorted.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut lake_owner = vec![0u32; g.len()];
    let mut lake_table = Table::new();
    for (i, (_, _, cs, endo, lvl)) in lakes_sorted.iter().enumerate() {
        let key = i as u32 + 1;
        for &c in cs.iter() {
            lake_owner[c as usize] = key;
        }
        lake_table.insert(Key(u64::from(key)), Lake { surface_elevation_m: *lvl + f64::from(g.datum), endorheic: *endo });
    }
    (lake_owner, lake_table)
}

/// Discharge of `acc` (1000 m³/yr), m³/s.
fn discharge(acc: f64) -> f64 {
    acc.max(0.0) * 1000.0 / 3.155_76e7
}

/// Rivers: land cells (not lake) above the threshold, plus their mouths. A cell's own runoff
/// runs off in many small streams, so a river also needs water from upstream: in a very wet
/// land every cell would otherwise count as one.
fn rivers(g: &Ground<'_>, acc: &[f64], lake_owner: &[u32], p: &HydrologyParams) -> Network<RiverNode, RiverReach> {
    let q = |c: usize| discharge(acc[c]);
    let own = |c: usize| g.runoff[c].max(0.0) * g.area_km2[c] * 1000.0 / 3.155_76e7;
    let is_river = |c: usize| g.land(c) && lake_owner[c] == 0 && q(c) >= p.min_river_m3_s && q(c) - own(c) >= RIVER_INFLOW_SHARE * p.min_river_m3_s;
    let strahler = strahler_orders(g, lake_owner, &is_river);
    let mut nodes = Table::new();
    let mut edges = Vec::new();
    for (c, &order) in strahler.iter().enumerate() {
        if !is_river(c) {
            continue;
        }
        nodes.insert(Key(c as u64 + 1), RiverNode { cell: c as Cell, discharge_m3_s: q(c) });
        let par = g.d.parent[c];
        if par == NONE {
            continue;
        }
        let pi = par as usize;
        if !is_river(pi) {
            nodes.insert(Key(pi as u64 + 1), RiverNode { cell: par, discharge_m3_s: q(c) });
        }
        edges.push(Edge { from: Key(c as u64 + 1), to: Key(pi as u64 + 1), attrs: RiverReach { strahler_order: order.max(1), discharge_m3_s: q(c) } });
    }
    Network { nodes, edges }
}

/// Each cell's Strahler order, upstream first; lakes pass on the order that enters them.
fn strahler_orders(g: &Ground<'_>, lake_owner: &[u32], is_river: &dyn Fn(usize) -> bool) -> Vec<u8> {
    let n = g.len();
    let mut strahler = vec![0u8; n];
    let mut best = vec![(0u8, 0u8); n]; // (max upstream order, how many have it)
    for &c in g.d.order.iter().rev() {
        let ci = c as usize;
        if !(is_river(ci) || lake_owner[ci] != 0) {
            continue;
        }
        let (m, k) = best[ci];
        strahler[ci] = if lake_owner[ci] != 0 {
            m
        } else if m == 0 {
            1
        } else if k >= 2 {
            m.saturating_add(1)
        } else {
            m
        };
        let par = g.d.parent[ci];
        if par != NONE && strahler[ci] > 0 {
            let e = &mut best[par as usize];
            match strahler[ci].cmp(&e.0) {
                Ordering::Greater => *e = (strahler[ci], 1),
                Ordering::Equal => e.1 = e.1.saturating_add(1),
                Ordering::Less => {}
            }
        }
    }
    strahler
}

/// Watersheds: the terminal outlet of each cell, downstream first; basins over the size
/// threshold get a key, largest first.
fn watersheds(g: &Ground<'_>, basins: &Basins, w: &Water, p: &HydrologyParams) -> Partition<Watershed> {
    let n = g.len();
    let (root, mut roots) = outlets(g, basins);
    let mut basin_area = vec![0.0; roots.len()];
    let mut basin_yield = vec![0.0; roots.len()];
    for c in 0..n {
        if root[c] != NONE {
            basin_area[root[c] as usize] += g.area_km2[c];
            basin_yield[root[c] as usize] += g.runoff[c].max(0.0) * g.area_km2[c];
        }
    }
    // A dry basin's channels die out before the sea: it drains nowhere.
    for (i, rt) in roots.iter_mut().enumerate() {
        if rt.1 && basin_area[i] >= p.min_basin_km2 && basin_yield[i] < p.dead_runoff_mm * basin_area[i] {
            rt.1 = false;
        }
    }
    let mut big: Vec<usize> = (0..roots.len()).filter(|&i| basin_area[i] >= p.min_basin_km2).collect();
    big.sort_by(|a, b| basin_area[*b].total_cmp(&basin_area[*a]).then(a.cmp(b)));
    let mut ws_key = vec![0u32; roots.len()];
    let mut ws_table = Table::new();
    for (i, &b) in big.iter().enumerate() {
        ws_key[b] = i as u32 + 1;
        ws_table.insert(Key(i as u64 + 1), Watershed { outlet: roots[b].0, reaches_sea: w.sea && roots[b].1 });
    }
    let ws_owner: Vec<u32> = (0..n).map(|c| if root[c] == NONE { 0 } else { ws_key[root[c] as usize] }).collect();
    Partition { owner: Field::from_values(g.grid.spec(), ws_owner), table: ws_table }
}

/// Each land cell's outlet (an index into the outlets) and the outlets: (cell, reaches sea).
fn outlets(g: &Ground<'_>, basins: &Basins) -> (Vec<u32>, Vec<(u32, bool)>) {
    let mut root = vec![NONE; g.len()];
    let mut roots: Vec<(u32, bool)> = Vec::new();
    for &c in &g.d.order {
        let ci = c as usize;
        if !g.land(ci) {
            continue;
        }
        let par = g.d.parent[ci];
        let b = basins.of(ci);
        let new_root = match (par, b) {
            (NONE, _) => Some((c, false)),
            (pp, _) if !g.land(pp as usize) => Some((pp, true)),
            (pp, Some(k)) if basins.endorheic[k] && basins.of(pp as usize) != Some(k) => {
                let low = basins.basins[k].cells.iter().copied().min_by(|a, b| g.elev[*a as usize].total_cmp(&g.elev[*b as usize])).unwrap_or(c);
                Some((low, false))
            }
            _ => None,
        };
        root[ci] = match new_root {
            Some(rt) => {
                roots.push(rt);
                (roots.len() - 1) as u32
            }
            None => root[par as usize],
        };
    }
    (root, roots)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-001"))]
    fn budyko_limits() {
        // Energy-limited (wet, cold): most rain runs off. Water-limited (hot, dry): almost none.
        assert!(runoff_mm(2000.0, 300.0, 2.6) > 1650.0);
        assert!(runoff_mm(200.0, 2000.0, 2.6) < 5.0);
        // Earth-like humid temperate: ~30–45% runoff.
        let r = runoff_mm(900.0, 750.0, 2.6) / 900.0;
        assert!((0.25..0.5).contains(&r), "{r}");
    }
}
