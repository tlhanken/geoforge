//! Hydrology layer: river network, lakes and drainage basins.
//!
//! 1. **Runoff** from the climate's water balance: actual evaporation follows Budyko's curve
//!    (Fu's form), so arid land yields almost nothing and wet land most of its rain.
//! 2. **Drainage**: priority-flood from the sea (Barnes et al. 2014), then from the floors of
//!    the basins whose lakes would dry before they spill (Chad, the Great Basin) and of seas
//!    shut in from the ocean (the Caspian): see `basins`. Every land cell gets a downstream
//!    neighbour, the hollows that spill included.
//! 3. **Lakes**: a closed basin's lake grows from its floor until the air takes what flows in;
//!    one with too little water is a dry pan. Overflowing lakes only last where something keeps the basin open
//!    against the river cutting its sill and sediment filling it: active rifting (Baikal,
//!    Tanganyika), great depth, or recent glaciation (cold regions). Elsewhere the
//!    depression is treated as an alluvial plain the river runs straight through.
//!    Depressions under ice (very cold) hold no lakes.
//! 4. **Rivers**: discharge accumulated downstream; reaches above a threshold form the
//!    network, ordered by Strahler number.
//! 5. **Watersheds**: each cell's terminal outlet, the sea or a closed lake. A desert basin
//!    yielding almost nothing has no river to the sea — its channels die out on the way — so
//!    it is closed even where its slope runs seaward.

mod basins;
pub mod erosion;
pub mod methane;
pub mod relief;

pub use erosion::Erosion;
pub use methane::MethaneCycle;

use basins::{Balance, Settled};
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

use geoforge_surface_common::heap::MinItem;

/// Drainage of a surface: downstream neighbour per land cell, filled levels and the order
/// cells were reached (downstream first).
pub struct Drainage {
    pub parent: Vec<u32>,
    pub filled: Vec<f64>,
    pub order: Vec<Cell>,
}

pub const NONE: u32 = u32::MAX;

/// Water this deep in a hollow is twice as easily crossed as its shallows, m.
const DEEP_WATER_M: f64 = 5.0;

/// Priority-flood from the sea. Cells with `elev < 0` are sea; `parent` of sea cells is NONE.
#[must_use]
pub fn drainage(grid: &dyn Grid, elev: &[f32]) -> Drainage {
    drain_to(grid, elev, None, &|c| elev[c as usize] < 0.0, &[])
}

/// Coherent micro-relief in [0, 1] for routing water across flats (sediment plains, filled
/// basins): without it, flow on a flat follows the grid in straight parallel lines.
#[must_use]
pub fn flat_jitter(grid: &dyn Grid, seed: u64) -> Vec<f32> {
    let noise = geoforge_surface_common::noise::TerrainNoise::new(seed);
    (0..grid.len() as Cell).map(|c| (0.5 + noise.fbm(grid.center(c), 30.0, 4)).clamp(0.0, 1.0) as f32).collect()
}

/// Priority-flood from the cells `sea` holds for and from `floors`, land cells water ends at:
/// every other cell drains to one of them, over the lowest rims, `jitter` (see
/// [`flat_jitter`]) breaking ties on flats.
#[must_use]
pub fn drain_to(grid: &dyn Grid, elev: &[f32], jitter: Option<&[f32]>, sea: &dyn Fn(Cell) -> bool, floors: &[Cell]) -> Drainage {
    let n = grid.len();
    let mut parent = vec![NONE; n];
    let mut filled: Vec<f64> = elev.iter().map(|&e| f64::from(e)).collect();
    let mut seen = vec![false; n];
    let mut heap = BinaryHeap::new();
    let mut tick = 0u64;
    let mut order = Vec::new();
    for c in grid.cells().filter(|&c| sea(c)) {
        seen[c as usize] = true;
        if grid.neighbors(c).iter().any(|nb| !sea(nb)) {
            heap.push(MinItem(filled[c as usize], (tick, c)));
            tick += 1;
        }
    }
    // No land touches the sea (a world of one ocean-free continent): drain to the lowest cell.
    let lowest = || grid.cells().min_by(|&a, &b| elev[a as usize].total_cmp(&elev[b as usize]));
    let floors = if heap.is_empty() && floors.is_empty() { lowest().into_iter().collect() } else { floors.to_vec() };
    for c in floors {
        seen[c as usize] = true;
        heap.push(MinItem(filled[c as usize], (tick, c)));
        tick += 1;
        order.push(c);
    }
    while let Some(MinItem(level, (_, c))) = heap.pop() {
        for nb in grid.neighbors(c).iter() {
            let i = nb as usize;
            if seen[i] {
                continue;
            }
            seen[i] = true;
            parent[i] = c;
            // Across a hollow the way out follows its deepest ground.
            let deep = (level - f64::from(elev[i])).max(0.0);
            let eps = 1e-3 * (1.0 + 60.0 * jitter.map_or(0.0, |j| f64::from(j[i]).powi(4))) / (1.0 + deep / DEEP_WATER_M);
            filled[i] = f64::from(elev[i]).max(level + eps);
            order.push(nb);
            heap.push(MinItem(filled[i], (tick, nb)));
            tick += 1;
        }
    }
    Drainage { parent, filled, order }
}

pub struct Hydrology;

impl Generator for Hydrology {
    type Params = HydrologyParams;
    const NAME: &'static str = "hydrology";
    const VERSION: u32 = 7;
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
    let open = open_lakes(&g, inputs, w, p);
    let flow = accumulate(&g, &open);
    let shut = closed_lakes(&g, &flow, &open);
    let (lake_owner, lake_table) = lakes(&g, open.into_iter().chain(shut).collect(), w);
    let spec = ctx.grid.spec();
    if inputs.rivers().is_none() {
        out.insert(ProductData::Rivers(rivers(&g, &flow, &lake_owner, p)));
    }
    if inputs.lakes().is_none() {
        out.insert(ProductData::Lakes(Partition { owner: Field::from_values(spec, lake_owner), table: lake_table }));
    }
    if inputs.watersheds().is_none() {
        out.insert(ProductData::Watersheds(watersheds(&g, w, p)));
    }
    out
}

/// What each cell's water does: what runs off dry ground and what a lake there gains or
/// loses, mm/yr, and the share of flow kept crossing it.
pub(crate) struct Budget {
    area_km2: Vec<f64>,
    runoff: Vec<f64>,
    lake: Vec<f64>,
    keep: Vec<f64>,
    radius_km: f64,
}

impl Budget {
    fn new(grid: &dyn Grid, radius_km: f64, (precip, pet): (&[f64], &[f64]), p: &HydrologyParams) -> Self {
        let area_km2: Vec<f64> = grid.cells().map(|c| grid.area_sr(c) * radius_km * radius_km).collect();
        let runoff = precip.iter().zip(pet).map(|(&r, &e)| runoff_mm(r, e, p.budyko_w)).collect();
        let lake = precip.iter().zip(pet).map(|(r, e)| r - e * p.lake_evaporation_factor).collect();
        let kept = (1.0 - p.arid_channel_loss_per_1000km).max(1e-6);
        let keep = area_km2
            .iter()
            .zip(precip.iter().zip(pet))
            .map(|(a, (r, e))| {
                let aridity = if *e > 0.0 { (1.0 - r / e).clamp(0.0, 1.0) } else { 0.0 };
                kept.powf(aridity * a.sqrt() / 1000.0)
            })
            .collect();
        Self { area_km2, runoff, lake, keep, radius_km }
    }

    /// Where the water of `elev` ends, `temp` (°C) freezing lakes.
    fn settle(&self, grid: &dyn Grid, elev: &[f32], jitter: &[f32], temp: Option<&[f32]>, p: &HydrologyParams) -> Settled {
        let holds = |cells: &[Cell], depth: f64| depth >= p.min_lake_depth_m && mean_over(cells, temp).is_none_or(|t| t >= p.ice_c);
        basins::settle(grid, elev, Some(jitter), &Balance { water: self, holds: &holds })
    }
}

/// A world's ground as the water sees it: heights from the datum, its water and its drainage.
struct Ground<'a> {
    grid: &'a dyn Grid,
    /// Heights above the datum: sea level, or just under the lowest point of a world without a sea.
    elev: Vec<f32>,
    datum: f32,
    pet: &'a [f64],
    water: Budget,
    d: Drainage,
    /// Where water ends short of the sea.
    floors: Vec<Cell>,
    /// Sea cells of the ocean.
    open: Vec<bool>,
    /// Sea cells of seas that lose all they get to the air.
    shut: Vec<bool>,
}

impl<'a> Ground<'a> {
    fn new(ctx: &RunContext<'a>, w: &Water<'a>, p: &HydrologyParams) -> Self {
        let grid = ctx.grid;
        // Without a sea, keep all cells as land above the datum so the deepest basin can hold a lake.
        let datum = if w.sea { 0.0 } else { w.elev.iter().copied().fold(f32::INFINITY, f32::min) - 1.0 };
        let elev: Vec<f32> = if w.sea { w.elev.to_vec() } else { w.elev.iter().map(|&e| e - datum).collect() };
        let water = Budget::new(grid, ctx.radius_km(), (w.precip, w.pet), p);
        let jitter = flat_jitter(grid, ctx.seed(ProductId::Rivers).value());
        let Settled { drainage: d, floors, open, shut } = water.settle(grid, &elev, &jitter, w.lake_temp, p);
        Self { grid, elev, datum, pet: w.pet, water, d, floors, open, shut }
    }

    fn len(&self) -> usize {
        self.elev.len()
    }

    /// Whether water runs on from `c`: not the ocean's, nor a closed sea's. A sea that spills
    /// is a lake on its river's way.
    fn land(&self, c: usize) -> bool {
        !self.open[c] && !self.shut[c]
    }

    /// Cells sorted from the lowest up.
    fn lowest_first(&self, cells: &[Cell]) -> Vec<Cell> {
        let mut cells = cells.to_vec();
        cells.sort_by(|a, b| self.elev[*a as usize].total_cmp(&self.elev[*b as usize]));
        cells
    }
}

/// A lake: its cells, whether it ends its river, and its level, m.
struct LakeCells {
    cells: Vec<Cell>,
    endorheic: bool,
    level: f64,
}

/// The mean of `field` over `cells`, if there is one.
fn mean_over(cells: &[Cell], field: Option<&[f32]>) -> Option<f64> {
    field.map(|f| cells.iter().map(|&c| f64::from(f[c as usize])).sum::<f64>() / cells.len().max(1) as f64)
}

/// Lakes on rivers' way: the hollows that spill keep open water in their deepest part where
/// they are deep, cold (cut by ice) or in a rift; the others are valley floors, but for ground
/// below sea level, which stays under water.
fn open_lakes(g: &Ground<'_>, inputs: &Products, w: &Water, p: &HydrologyParams) -> Vec<LakeCells> {
    let rift = |c: Cell| inputs.provinces().and_then(|pv| pv.row_at(c)).is_some_and(|pr| pr.kind == geoforge_products::surface::GeologicProvince::ContinentalRift);
    let (hollows, _) = basins::hollows(g.grid, &g.elev, &g.d);
    let mut out = Vec::new();
    for h in hollows {
        let t_mean = mean_over(&h.cells, w.lake_temp);
        let lasting = h.depth >= p.deep_lake_m || t_mean.is_none_or(|t| t < p.glacial_lake_max_c) || h.cells.iter().any(|&c| rift(c));
        let lasting = lasting && h.depth >= p.min_lake_depth_m && t_mean.is_none_or(|t| t >= p.ice_c);
        let drowned = |x: Cell| w.sea && g.elev[x as usize] < 0.0;
        let level = if lasting { h.cells.iter().map(|&x| g.d.filled[x as usize]).fold(f64::NEG_INFINITY, f64::max) } else { 0.0 };
        let mut cells = g.lowest_first(&h.cells);
        let mut a = 0.0;
        cells.retain(|&x| {
            a += g.water.area_km2[x as usize];
            drowned(x) || lasting && (a <= p.max_open_lake_km2 || a - g.water.area_km2[x as usize] == 0.0)
        });
        if !cells.is_empty() {
            out.push(LakeCells { cells, endorheic: false, level });
        }
    }
    out
}

/// What passes each cell, mm/yr · km² (1000 m³/yr), upstream to downstream: what runs off the
/// ground, less what `lakes` lose to the air and arid channels to their beds.
fn accumulate(g: &Ground<'_>, lakes: &[LakeCells]) -> Vec<f64> {
    let mut water = g.water.runoff.clone();
    for c in lakes.iter().flat_map(|l| &l.cells) {
        water[*c as usize] = g.water.lake[*c as usize];
    }
    let mut flow = vec![0.0f64; g.len()];
    for &c in g.d.order.iter().rev() {
        let i = c as usize;
        flow[i] = (flow[i] + water[i] * g.water.area_km2[i]).max(0.0);
        if g.d.parent[i] != NONE {
            flow[g.d.parent[i] as usize] += flow[i] * g.water.keep[i];
        }
    }
    flow
}

/// The lakes rivers end in: each grown over the lowest ground inside its own basin for as
/// long as what reaches it covers what the air takes.
fn closed_lakes(g: &Ground<'_>, flow: &[f64], open: &[LakeCells]) -> Vec<LakeCells> {
    let mut taken = vec![false; g.len()];
    open.iter().flat_map(|l| &l.cells).for_each(|&c| taken[c as usize] = true);
    let (root, roots) = outlets(g);
    let mut out = Vec::new();
    for &floor in &g.floors {
        let basin = root[floor as usize];
        let mut left = flow[floor as usize];
        let mut lake = LakeCells { cells: Vec::new(), endorheic: true, level: f64::from(g.elev[floor as usize]) };
        let mut heap = BinaryHeap::from([MinItem(lake.level, (0, floor))]);
        let mut met = std::collections::HashSet::from([floor]);
        while let Some(MinItem(z, (tick, c))) = heap.pop() {
            let i = c as usize;
            if basin == NONE || root[i] != basin || roots[basin as usize].1 {
                continue;
            }
            left += (g.water.lake[i] - g.water.runoff[i]) * g.water.area_km2[i];
            if left < 0.0 || taken[i] || !g.land(i) {
                break;
            }
            taken[i] = true;
            lake.cells.push(c);
            lake.level = lake.level.max(z);
            for nb in g.grid.neighbors(c).iter().filter(|&nb| met.insert(nb) && root[nb as usize] == basin) {
                heap.push(MinItem(f64::from(g.elev[nb as usize]), (tick + 1, nb)));
            }
        }
        if !lake.cells.is_empty() {
            out.push(lake);
        }
    }
    out
}

/// The lakes partition, largest first. A world with only so much liquid fills its lakes
/// where evaporation asks least, the coldest first, until it runs out; the rest are dry pans.
fn lakes(g: &Ground<'_>, mut lakes: Vec<LakeCells>, w: &Water) -> (Vec<u32>, Table<Lake>) {
    let area = |l: &LakeCells| l.cells.iter().map(|&c| g.water.area_km2[c as usize]).sum::<f64>();
    if let Some(inventory_km3) = w.inventory_km3 {
        let demand = |l: &LakeCells| l.cells.iter().map(|&c| g.pet[c as usize]).sum::<f64>() / l.cells.len().max(1) as f64;
        let volume = |l: &LakeCells| l.cells.iter().map(|&c| (l.level - f64::from(g.elev[c as usize])).max(0.0) / 1000.0 * g.water.area_km2[c as usize]).sum::<f64>();
        lakes.sort_by(|a, b| demand(a).total_cmp(&demand(b)).then(a.cells.cmp(&b.cells)));
        let mut held = 0.0;
        lakes.retain(|l| {
            held += volume(l);
            held <= inventory_km3
        });
    }
    lakes.sort_by(|a, b| area(b).total_cmp(&area(a)).then(a.cells.cmp(&b.cells)));
    let mut lake_owner = vec![0u32; g.len()];
    let mut lake_table = Table::new();
    for (key, l) in (1u32..).zip(&lakes) {
        l.cells.iter().for_each(|&c| lake_owner[c as usize] = key);
        lake_table.insert(Key(u64::from(key)), Lake { surface_elevation_m: l.level + f64::from(g.datum), endorheic: l.endorheic });
    }
    (lake_owner, lake_table)
}

/// Discharge of `acc` (1000 m³/yr), m³/s.
pub(crate) fn discharge(acc: f64) -> f64 {
    acc.max(0.0) * 1000.0 / 3.155_76e7
}

/// Rivers: land cells (not lake) above the threshold, plus their mouths. A cell's own runoff
/// runs off in many small streams, so a river also needs water from upstream: in a very wet
/// land every cell would otherwise count as one.
fn rivers(g: &Ground<'_>, acc: &[f64], lake_owner: &[u32], p: &HydrologyParams) -> Network<RiverNode, RiverReach> {
    let q = |c: usize| discharge(acc[c]);
    let own = |c: usize| g.water.runoff[c].max(0.0) * g.water.area_km2[c] * 1000.0 / 3.155_76e7;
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
fn watersheds(g: &Ground<'_>, w: &Water, p: &HydrologyParams) -> Partition<Watershed> {
    let n = g.len();
    let (root, mut roots) = outlets(g);
    let mut basin_area = vec![0.0; roots.len()];
    let mut basin_yield = vec![0.0; roots.len()];
    for c in 0..n {
        if root[c] != NONE {
            basin_area[root[c] as usize] += g.water.area_km2[c];
            basin_yield[root[c] as usize] += g.water.runoff[c].max(0.0) * g.water.area_km2[c];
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
fn outlets(g: &Ground<'_>) -> (Vec<u32>, Vec<(u32, bool)>) {
    let mut root = vec![NONE; g.len()];
    let mut roots: Vec<(u32, bool)> = Vec::new();
    for &c in g.d.order.iter().filter(|&&c| g.land(c as usize)) {
        let to = g.d.parent[c as usize];
        if to != NONE && g.land(to as usize) {
            root[c as usize] = root[to as usize];
            continue;
        }
        roots.push(if to == NONE { (c, false) } else { (to, !g.shut[to as usize]) });
        root[c as usize] = (roots.len() - 1) as u32;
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
