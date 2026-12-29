//! Geology layer: geologic provinces, the geology timeline, the old blocks and the crust's
//! thickness. Ported from geoforge v1 Stage 2 onto geodesic distances, with crust tested per
//! cell, asymmetric collisions (the smaller continent goes under; see
//! [`provinces::Collision`]), Andean margins built unlike island arcs, and plateaus and
//! inland ranges where convergent edges squeeze weak blocks; the crust's thickness, which
//! the elevation stands continents on, is in [`geoforge_crust`].

mod active;
mod foundation;
pub mod plumes;
/// Old blocks of continental crust, drawn with the past (`geoforge_history::blocks`).
pub use geoforge_history::blocks;
pub mod provinces;

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Event, EventKind, Field, Partition, Place, Table, Timeline};
use geoforge_crust::painted;
use geoforge_products::surface::{Block, BlockKind, BoundaryKind, BoundarySegment, CrustType, GeologicProvince, Plate, Province};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::easing::smoothstep;
use geoforge_tectonics::boundaries::{self, BoundaryParams};
use provinces as pc;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct GeologyParams {
    pub lip_probability: f64,
    pub boundaries: BoundaryParams,
    pub oceanic: bool,
    pub stable_regions: bool,
    pub arc_systems: bool,
    pub extensional: bool,
    /// Rocks added to Earth's catalog (see [`geoforge_lithology::RockDef`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub extra_rocks: Vec<geoforge_lithology::RockDef>,
}

impl Default for GeologyParams {
    fn default() -> Self {
        Self { lip_probability: pc::LIP_PROBABILITY, boundaries: BoundaryParams::default(), oceanic: true, stable_regions: true, arc_systems: true, extensional: true, extra_rocks: Vec::new() }
    }
}

/// What [`build`] makes.
const BUILT: [ProductId; 7] = [ProductId::Provinces, ProductId::GeologyEvents, ProductId::Blocks, ProductId::CrustThickness, ProductId::Plumes, ProductId::Upwellings, ProductId::BoundaryAge];

pub struct Geology;

impl Generator for Geology {
    type Params = GeologyParams;
    const NAME: &'static str = "geology";
    const VERSION: u32 = 45;
    const LAYER: LayerId = LayerId::Geology;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Plates, ProductId::CrustType]
    }
    fn wants() -> &'static [ProductId] {
        &[ProductId::CrustAge, ProductId::DriftPast]
    }
    /// The mantle and the past make the blocks; they, the provinces; and those, the crust and
    /// its rocks.
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::Upwellings, ProductId::Plumes, ProductId::PastEvents, ProductId::BoundaryAge, ProductId::Blocks, ProductId::Provinces]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::plate_tectonics(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &GeologyParams) -> Result<Products, Error> {
        let plates = inputs.plates().ok_or(Error::MissingInput(ProductId::Plates))?;
        let crust = inputs.crust_type().ok_or(Error::MissingInput(ProductId::CrustType))?;
        let mut out = Products::new();
        // With all it makes given, there is nothing to build.
        let given = BUILT.into_iter().all(|p| inputs.contains(p));
        let segments = if given && inputs.past_events().is_some() { Vec::new() } else { boundaries::analyze(ctx.grid, plates, ctx.radius_km(), &p.boundaries) };
        let ground = past_ground(ctx, inputs, &crust.values);
        let (plumes, upwellings, past) = mantle_and_past(ctx, inputs, &ground, (plates, &segments));
        let roots = geoforge_history::roots(&ground, &past);
        let beta = inputs.stretching().map_or_else(|| geoforge_history::stretching(&ground, &past), |f| f.values.clone());
        let mut paint = None;
        let provinces = if given {
            None
        } else {
            let given_past = &past;
            let past = geoforge_crust::Past { roots: &roots, beta: &beta, added_km: &geoforge_history::plume_crust(&ground, &past) };
            let built;
            (built, paint) = built_over(ctx, inputs, (plates, &crust.values, &segments), (&plumes, &upwellings, past, &geoforge_history::filled_sags(&ground, given_past)), p);
            if inputs.geology_events().is_none() {
                out.insert(ProductData::GeologyEvents(built.timeline));
            }
            if inputs.blocks().is_none() {
                out.insert(ProductData::Blocks(built.blocks));
            }
            if inputs.crust_thickness().is_none() {
                out.insert(ProductData::CrustThickness(Field::from_values(ctx.grid.spec(), built.thickness)));
            }
            if inputs.plumes().is_none() {
                out.insert(ProductData::Plumes(Field::from_values(ctx.grid.spec(), built.plumes)));
            }
            if inputs.upwellings().is_none() {
                out.insert(ProductData::Upwellings(Field::from_values(ctx.grid.spec(), built.upwellings)));
            }
            if inputs.boundary_age().is_none() {
                out.insert(ProductData::BoundaryAge(Field::from_values(ctx.grid.spec(), built.boundary_age)));
            }
            Some(built.provinces)
        };
        let provinces = match (inputs.provinces(), provinces) {
            (Some(pv), _) => pv.clone(),
            (None, Some(pv)) => {
                out.insert(ProductData::Provinces(pv.clone()));
                pv
            }
            (None, None) => unreachable!("built above when provinces are missing"),
        };
        let standing = paint.as_ref().map_or_else(|| crust.values.clone(), |p| p.standing(&crust.values));
        store_past(ctx, inputs, (&standing, &past, beta), paint.as_ref(), &mut out);
        if inputs.lithology().is_none() || inputs.rock_age().is_none() {
            let catalog = geoforge_lithology::Catalog::new(&p.extra_rocks)?;
            let (lith, age) = geoforge_lithology::build(ctx.grid, &provinces, &standing, inputs.crust_age().map(|f| f.values.as_slice()), ctx.seed(ProductId::Lithology).value(), &catalog);
            if inputs.lithology().is_none() {
                out.insert(ProductData::Lithology(lith));
            }
            if inputs.rock_age().is_none() {
                out.insert(ProductData::RockAge(Field::from_values(ctx.grid.spec(), age)));
            }
        }
        Ok(out)
    }
}

use geoforge_surface_common::heap::MinItem;
pub(crate) struct PlateInfo {
    area_km2: f64,
    cont: Vec<Cell>,
    ocean: Vec<Cell>,
    cont_area_km2: f64,
    kind: CrustType,
}

/// How far into a plate its side of a boundary is judged, km.
const SIDE_KM: f64 = 200.0;

/// How much more of its side's ground within [`SIDE_KM`] an island arc's plate has above
/// −2 km than the ocean floor sinking under it (Vanuatu's 0.33–0.42 against Australia's 0.16
/// and the Pacific's 0.04, Sumatra's 0.40 against 0.03); closer shares leave it to the floors'
/// ages (the Lesser Antilles' 0.27 against the Atlantic's 0.13).
const ARC_GROUND_MARGIN: f64 = 0.15;

/// The subduction margins on continents a generated past grows them outward from: each
/// convergent edge where one plate meets it with continental crust and the other with ocean
/// floor, the continental plate above.
fn margins(segments: &[BoundarySegment], owner: &[u32], crust: &[CrustType]) -> Vec<geoforge_history::Margin> {
    let share = |s: &BoundarySegment, k: Key| {
        let on: Vec<Cell> = s.cells.iter().copied().filter(|&c| u64::from(owner[c as usize]) == k.0).collect();
        let cont = on.iter().filter(|&&c| crust[c as usize] == CrustType::Continental).count();
        let share = cont as f64 / on.len().max(1) as f64;
        (on, share)
    };
    segments
        .iter()
        .filter(|s| s.kind == BoundaryKind::Convergent)
        .filter_map(|s| {
            let ((a, ca), (b, cb)) = (share(s, s.a), share(s, s.b));
            let (upper, cells) = match (ca >= 0.5, cb >= 0.5) {
                (true, false) => (s.a, a),
                (false, true) => (s.b, b),
                _ => return None,
            };
            Some(geoforge_history::Margin { upper: upper.0 as u32, cells })
        })
        .collect()
}

/// The ground a world's past is compiled onto (its blocks left for the caller to add).
/// The world's mantle (its plumes and upwellings) and its past, each given or drawn: the
/// mantle first, as the drawn past's plume heads rise round its upwellings.
fn mantle_and_past(
    ctx: &RunContext<'_>,
    inputs: &Products,
    ground: &geoforge_history::Ground<'_>,
    (plates, segments): (&Partition<Plate>, &[BoundarySegment]),
) -> (Vec<f32>, Vec<f32>, geoforge_products::history::PastEvents) {
    let (plumes, upwellings) = mantle_fields(
        ctx.grid,
        (inputs.plumes().map(|f| f.values.as_slice()), inputs.upwellings().map(|f| f.values.as_slice())),
        (ctx.seed(ProductId::Provinces).value() ^ MANTLE_SEED, largest_continent(ctx.grid, ground.crust)),
        ctx.radius_km(),
    );
    let past = inputs.past_events().cloned().unwrap_or_else(|| {
        let centres: Vec<UnitVec3> = ctx.grid.cells().filter(|&c| upwellings[c as usize] > 0.0).map(|c| ctx.grid.center(c)).collect();
        let vigour = geoforge_surface_common::relief::tectonic_vigour(ctx.body);
        let drawn = geoforge_history::drawn(ground, &plates.owner.values, &margins(segments, &plates.owner.values, ground.crust), (&centres, vigour), ctx.seed(ProductId::PastEvents).value());
        // A world whose plates ran forward keeps the run's past.
        match inputs.drift_past() {
            Some(run) => geoforge_history::drifted(drawn, run),
            None => drawn,
        }
    });
    (plumes, upwellings, past)
}

fn past_ground<'a>(ctx: &RunContext<'a>, inputs: &'a Products, crust: &'a [CrustType]) -> geoforge_history::Ground<'a> {
    geoforge_history::Ground { grid: ctx.grid, radius_km: ctx.radius_km(), crust, crust_age: inputs.crust_age().map(|f| f.values.as_slice()), blocks: None }
}

/// The geology built on what is given, and where its provinces were painted over: there the
/// crust is the paint's (see [`painted`]).
fn built_over<'a>(
    ctx: &RunContext<'_>,
    inputs: &'a Products,
    (plates, crust, segments): (&Partition<Plate>, &[CrustType], &[BoundarySegment]),
    (plumes, upwellings, past, sags): (&[f32], &[f32], geoforge_crust::Past<'_>, &[Option<f64>]),
    p: &GeologyParams,
) -> (Built, Option<painted::Paint<'a>>) {
    let relief = geoforge_surface_common::relief::relief_scale(ctx.body);
    let on = Plates {
        grid: ctx.grid,
        plates,
        crust,
        age: inputs.crust_age().map(|f| f.values.as_slice()),
        segments,
        plumes: Some(plumes),
        upwellings: Some(upwellings),
        boundary_age: inputs.boundary_age().map(|f| f.values.as_slice()),
        past: Some(past),
        sags: Some(sags),
        radius_km: ctx.radius_km(),
        relief,
    };
    let seeds = Seeds { provinces: ctx.seed(ProductId::Provinces).value(), blocks: ctx.seed(ProductId::Blocks).value() };
    let mut built = build(&on, &seeds, inputs.blocks(), p);
    // What is worked out is given ragged borders; what is given keeps its own.
    let strays = geoforge_crust::strays(ctx.grid, crust, ctx.radius_km(), ctx.seed(ProductId::CrustThickness).value());
    built.thickness = strays.iter().map(|&c| built.thickness[c as usize]).collect();
    if inputs.blocks().is_none() {
        built.blocks.owner.values = strays.iter().map(|&c| built.blocks.owner.values[c as usize]).collect();
    }
    let paint = inputs.provinces().and_then(|given| painted::Paint::of(given, &built.provinces));
    if let Some(paint) = &paint {
        let standing = paint.standing(crust);
        let ground = painted::Ground { grid: ctx.grid, owner: &plates.owner.values, crust: &standing, blocks: &built.blocks, radius_km: ctx.radius_km(), relief };
        paint.crust(&ground, &mut built.thickness);
    }
    (built, paint)
}

/// Store what the geology compiles from the world's past, where none is given: its
/// thermotectonic age, its stretching (`beta`, already compiled), both as painted provinces
/// leave them, and, to edit, the past drawn.
fn store_past(
    ctx: &RunContext<'_>,
    inputs: &Products,
    (crust, past, mut beta): (&[CrustType], &geoforge_products::history::PastEvents, Vec<f32>),
    paint: Option<&painted::Paint<'_>>,
    out: &mut Products,
) {
    if inputs.thermotectonic_age().is_none() {
        let ground = geoforge_history::Ground { blocks: inputs.blocks().or_else(|| out.blocks()), ..past_ground(ctx, inputs, crust) };
        let mut age = geoforge_history::thermotectonic_age(&ground, past);
        if let Some(paint) = paint {
            paint.reworked(&mut age);
        }
        out.insert(ProductData::ThermotectonicAge(Field::from_values(ctx.grid.spec(), age)));
    }
    if inputs.stretching().is_none() {
        if let Some(paint) = paint {
            paint.unstretched(&mut beta);
        }
        out.insert(ProductData::Stretching(Field::from_values(ctx.grid.spec(), beta)));
    }
    if inputs.past_events().is_none() {
        out.insert(ProductData::PastEvents(past.clone()));
    }
}

/// How far from an arc's trench the upper plate's crust counts as hot and weak (the
/// central Andes are 600–950 km across from the trench to the Subandean front, widest in
/// Bolivia's orocline).
pub(crate) const ARC_WEAKENED_KM: f64 = 1000.0;

/// A convergent edge pushing into, or stretching, the plate behind it.
struct Front<'s> {
    /// The edge's index among the segments.
    i: usize,
    s: &'s BoundarySegment,
    /// The plate behind the edge: a collision's upper plate, or the plate over a slab.
    plate: u32,
    /// The plate driving into it: the lower plate, or the slab's.
    driver: u32,
    /// The edge's cells where continent meets continent (empty over a slab).
    colliding: HashSet<Cell>,
    /// Whether the edge pushes: it has continent behind it.
    pushes: bool,
}

#[derive(Clone, Copy)]
pub(crate) struct Side {
    plate: u32,
    continental: bool,
    /// Share of its ground within [`SIDE_KM`] that is continental.
    share: f64,
    /// Mean age of its ocean floor within [`SIDE_KM`], Ma.
    ocean_age: f64,
}

/// What the convergent edges do to their continents (see [`B::push_field`]): their push,
/// each edge's shortening kept, km, and each retreating edge's back-arc stretching, km, with
/// the places it stretches.
pub(crate) struct Strain {
    push: BTreeMap<Cell, Push>,
    shortening: BTreeMap<usize, f64>,
    extension: BTreeMap<usize, f64>,
    stretch: Vec<geoforge_crust::Stretch>,
}

/// A push at a place (see [`B::push_field`]): how hard, the rate where it starts, whether a
/// collision drives it, and from which boundary.
pub(crate) struct Push {
    push: f64,
    rate: f64,
    collision: bool,
    segment: usize,
    /// The share of its edge's shortening the pushing stretch keeps (see [`pc::slab_anchor`]).
    share: f64,
}

/// A boundary's cells on one side (`keep`) and the normal convergence at each, cm/yr.
pub(crate) fn edge_rates(s: &BoundarySegment, keep: impl Fn(Cell) -> bool) -> BTreeMap<Cell, f64> {
    s.cells.iter().enumerate().filter(|&(_, &c)| keep(c)).map(|(k, &c)| (c, s.cell_rates_cm_yr.get(k).copied().unwrap_or(s.rate_cm_yr))).collect()
}

/// Collision belts come in steps of rate: a rate's step, and a step's rate.
pub(crate) fn rate_step(rate: f64) -> i64 {
    (rate / pc::FRONT_RATE_STEP_CM_PER_YEAR).round() as i64
}
pub(crate) fn step_rate(step: i64) -> f64 {
    step as f64 * pc::FRONT_RATE_STEP_CM_PER_YEAR
}

/// How long a collision at this rate has run, Ma.
pub(crate) fn collision_age(rate: f64) -> f64 {
    (1500.0 / (rate * 10.0).max(5.0)).clamp(5.0, 80.0)
}

/// How squarely a push from `from`, driven along `drive`, bears on `to`: 1 dead ahead,
/// falling to 0 square to the side and behind.
pub(crate) fn ahead(from: UnitVec3, to: UnitVec3, drive: geoforge_core::geom::Vec3) -> f64 {
    match (from.tangent(to.v() - from.v()).normalized(), drive.normalized()) {
        (Some(dir), Some(d)) => dir.v().dot(d.v()).max(0.0),
        _ => 1.0,
    }
}

pub(crate) fn nearest_from(grid: &dyn Grid, r: f64, sources: &[(Cell, f64)], max_km: f64, cost: impl Fn(Cell) -> Option<f64>) -> HashMap<Cell, (f64, Cell)> {
    let mut best: HashMap<Cell, (f64, Cell)> = HashMap::new();
    let mut heap = BinaryHeap::new();
    for &(s, d) in sources {
        if best.get(&s).is_none_or(|&(b, _)| d < b) {
            best.insert(s, (d, s));
            heap.push(MinItem(d, s));
        }
    }
    while let Some(MinItem(d, c)) = heap.pop() {
        let Some(&(b, src)) = best.get(&c) else { continue };
        if d > b {
            continue;
        }
        for n in grid.neighbors(c).iter() {
            let Some(k) = cost(n) else { continue };
            let nd = d + grid.center(c).angle_to(grid.center(n)) * r * k;
            if nd <= max_km && best.get(&n).is_none_or(|&(b, _)| nd < b) {
                best.insert(n, (nd, src));
                heap.push(MinItem(nd, n));
            }
        }
    }
    best
}

/// Each plate's side of a boundary, judged over the first 200 km into the plate: at an
/// active margin the trench lies offshore of a steep continental slope, so the cells on
/// the boundary itself can be deep water on a continental plate (Peru, Chile).
fn segment_sides(grid: &dyn Grid, owner: &[u32], crust: &[CrustType], age: Option<&[f32]>, r: f64, s: &BoundarySegment) -> (Side, Side) {
    let mk = |plate: u32| {
        let edge: Vec<(Cell, f64)> = s.cells.iter().copied().filter(|&c| owner[c as usize] == plate).map(|c| (c, 0.0)).collect();
        let near = nearest_from(grid, r, &edge, SIDE_KM, |c| (owner[c as usize] == plate).then_some(1.0));
        let mut cells: Vec<Cell> = near.into_keys().collect();
        cells.sort_unstable();
        let n = cells.len().max(1) as f64;
        let cont = cells.iter().filter(|&&c| crust[c as usize] == CrustType::Continental).count() as f64;
        let floor: Vec<f64> = age.map_or(vec![], |a| cells.iter().filter(|&&c| crust[c as usize] == CrustType::Oceanic).map(|&c| f64::from(a[c as usize])).collect());
        let ocean_age = floor.iter().sum::<f64>() / floor.len().max(1) as f64;
        Side { plate, continental: cont / n >= 0.5, share: cont / n, ocean_age }
    };
    (mk(s.a.0 as u32), mk(s.b.0 as u32))
}

pub(crate) struct B<'a> {
    pub(crate) grid: &'a dyn Grid,
    pub(crate) owner: &'a [u32],
    pub(crate) crust: &'a [CrustType],
    pub(crate) age: Option<&'a [f32]>,
    pub(crate) r: f64,
    pub(crate) plates: &'a Partition<Plate>,
    pub(crate) info: BTreeMap<u32, PlateInfo>,
    pub(crate) edge_dist_km: Vec<f64>,
    pub(crate) regions: Vec<(Vec<Cell>, Province)>,
    pub(crate) events: Vec<Event>,
    pub(crate) rng: StdRng,
    /// Smooth noise for varying belt widths along their length.
    pub(crate) width_noise: geoforge_surface_common::noise::TerrainNoise,
    /// Each plate's cratons: their middle and cells.
    pub(crate) cratons: BTreeMap<u32, (UnitVec3, Vec<Cell>)>,
    /// Each plate's shields (one per craton) and their age.
    pub(crate) shields: blocks::Cratons,
    /// Where convergent edges squeeze weak ground, and which edges are collisions.
    pub(crate) squeeze: Vec<geoforge_crust::Squeeze>,
    /// Each convergent edge's shortening kept in the crust, km.
    pub(crate) shortening: BTreeMap<usize, f64>,
    /// Where back-arcs stretch, and each retreating edge's stretching of its back-arc, km.
    pub(crate) stretch: Vec<geoforge_crust::Stretch>,
    pub(crate) extension: BTreeMap<usize, f64>,
    /// How long each edge has run as it runs today, Myr.
    pub(crate) edge_age_myr: Vec<f64>,
    /// Arc cells over a flat slab: no magma rises there.
    pub(crate) arc_gaps: BTreeSet<Cell>,
    /// Precomputed plate-side statistics for each boundary segment.
    pub(crate) sides: Vec<(Side, Side)>,
    /// Cached colliding cell sets keyed by `(segment_index, lower_plate, upper_plate)`.
    pub(crate) colliding_cache: RefCell<HashMap<(usize, u32, u32), HashSet<Cell>>>,
}

impl B<'_> {
    pub(crate) fn km(&self, a: Cell, b: Cell) -> f64 {
        self.grid.center(a).angle_to(self.grid.center(b)) * self.r
    }

    /// Cells within `max_km` (geodesic, along the grid) of `sources`, with distances.
    pub(crate) fn reach(&self, sources: &[Cell], max_km: f64, allow: impl Fn(Cell) -> bool) -> HashMap<Cell, f64> {
        self.nearest(sources, max_km, allow).into_iter().map(|(c, (d, _))| (c, d)).collect()
    }

    /// Like [`Self::reach`], but also returns each cell's nearest source.
    pub(crate) fn nearest(&self, sources: &[Cell], max_km: f64, allow: impl Fn(Cell) -> bool) -> HashMap<Cell, (f64, Cell)> {
        self.nearest_from(&sources.iter().map(|&c| (c, 0.0)).collect::<Vec<_>>(), max_km, |c| allow(c).then_some(1.0))
    }

    /// Like [`Self::nearest`], each source starting this far back, km, and each km into a
    /// cell counting `cost` km (`None`: not allowed).
    pub(crate) fn nearest_from(&self, sources: &[(Cell, f64)], max_km: f64, cost: impl Fn(Cell) -> Option<f64>) -> HashMap<Cell, (f64, Cell)> {
        nearest_from(self.grid, self.r, sources, max_km, cost)
    }

    pub(crate) fn cells_of(m: &HashMap<Cell, f64>, keep: impl Fn(Cell, f64) -> bool) -> Vec<Cell> {
        let mut v: Vec<Cell> = m.iter().filter(|(c, d)| keep(**c, **d)).map(|(c, _)| *c).collect();
        v.sort_unstable();
        v
    }

    pub(crate) fn push(&mut self, cells: Vec<Cell>, mut prov: Province, boundary: Option<usize>, age_ma: f64) {
        if cells.is_empty() {
            return;
        }
        prov.boundary = boundary;
        prov.age_ma = age_ma;
        self.regions.push((cells, prov));
    }

    pub(crate) fn area(&self, cells: &[Cell]) -> f64 {
        cells.iter().map(|&c| self.grid.area_sr(c)).sum::<f64>() * self.r * self.r
    }

    /// Each plate's side of a boundary, precomputed in parallel by [`build`].
    pub(crate) fn sides(&self, i: usize) -> (Side, Side) {
        self.sides[i]
    }

    /// A convergent boundary's cells where continent meets continent: on `lower`'s side those
    /// with mostly continental ground within [`SIDE_KM`], and on `upper`'s those facing them
    /// (Arabia collides in the Zagros, then takes ocean floor down in the Makran).
    pub(crate) fn colliding(&self, i: usize, s: &BoundarySegment, lower: u32, upper: u32) -> HashSet<Cell> {
        let key = (i, lower, upper);
        if let Some(cached) = self.colliding_cache.borrow().get(&key) {
            return cached.clone();
        }
        let on = |plate: u32| -> Vec<Cell> { s.cells.iter().copied().filter(|&c| self.owner[c as usize] == plate).collect() };
        let low: Vec<(Cell, bool)> = on(lower)
            .into_iter()
            .map(|c| {
                let near = self.reach(&[c], SIDE_KM, |n| self.owner[n as usize] == lower);
                let cont = near.keys().filter(|&&n| self.crust[n as usize] == CrustType::Continental).count();
                (c, 2 * cont >= near.len())
            })
            .collect();
        let facing = |c: Cell| low.iter().min_by(|a, b| self.grid.center(a.0).angle_to(self.grid.center(c)).total_cmp(&self.grid.center(b.0).angle_to(self.grid.center(c)))).is_some_and(|l| l.1);
        let out: HashSet<Cell> = low.iter().filter(|l| l.1).map(|l| l.0).chain(on(upper).into_iter().filter(|&c| facing(c))).collect();
        self.colliding_cache.borrow_mut().insert(key, out.clone());
        out
    }

    pub(crate) fn plate_area(&self, plate: u32) -> f64 {
        self.info.get(&plate).map_or(0.0, |i| i.area_km2)
    }
}

pub(crate) fn kind_name(k: GeologicProvince) -> &'static str {
    use geoforge_products::surface::Category;
    k.name()
}

/// What a geology is built on: the plates, their crust and its age, their boundaries, and
/// when given the mantle's plumes and upwellings (each one's strength at its cell) and how
/// long each plate edge has run (Ma, on its cells).
#[derive(Clone, Copy)]
pub struct Plates<'a> {
    pub grid: &'a dyn Grid,
    pub plates: &'a Partition<Plate>,
    pub crust: &'a [CrustType],
    pub age: Option<&'a [f32]>,
    pub segments: &'a [BoundarySegment],
    pub plumes: Option<&'a [f32]>,
    pub upwellings: Option<&'a [f32]>,
    pub boundary_age: Option<&'a [f32]>,
    /// What the world's past did to its crust.
    pub past: Option<geoforge_crust::Past<'a>>,
    /// When each cell's rift failed, Ma, where sediment has filled its sag.
    pub sags: Option<&'a [Option<f64>]>,
    pub radius_km: f64,
    /// The world's height scale against Earth's (its gravity's, see
    /// [`geoforge_surface_common::relief::relief_scale`]): crust piles thicker before it
    /// spreads where gravity is weaker.
    pub relief: f64,
}

/// The seed streams a geology is drawn from.
#[derive(Clone, Copy)]
pub struct Seeds {
    pub provinces: u64,
    pub blocks: u64,
}

/// What [`build`] makes.
pub struct Built {
    pub provinces: Partition<Province>,
    pub timeline: Timeline,
    pub blocks: Partition<Block>,
    /// The crust's thickness, km (see [`geoforge_crust`]).
    pub thickness: Vec<f32>,
    /// Each plume's strength at its cell, zero elsewhere (see [`plumes`]).
    pub plumes: Vec<f32>,
    /// Each upwelling's strength at the cell over its centre, zero elsewhere.
    pub upwellings: Vec<f32>,
    /// How long each convergent edge has run, Ma, on its cells; zero elsewhere.
    pub boundary_age: Vec<f32>,
}

/// Build provinces, the geology timeline and the blocks (v1's layer order: oldest first,
/// overlays last). Given `blocks` (edited) are used in place of drawing them.
#[must_use]
pub fn build(on: &Plates<'_>, seeds: &Seeds, blocks: Option<&Partition<Block>>, p: &GeologyParams) -> Built {
    let seed = seeds.provinces;
    let Plates { grid, plates, crust, age, segments, plumes, upwellings, boundary_age, past, sags, radius_km, relief } = *on;
    let edge_age_myr = edge_ages(segments, boundary_age, seed ^ 0xED6E_A6E5);
    let (plumes, upwellings) = mantle_fields(grid, (plumes, upwellings), (seed ^ MANTLE_SEED, largest_continent(grid, crust)), radius_km);
    let owner = &plates.owner.values;
    let info = plate_info(grid, owner, crust, radius_km);
    let edges: Vec<Cell> = grid.cells().filter(|&c| grid.neighbors(c).iter().any(|n| owner[n as usize] != owner[c as usize])).collect();
    let edge_dist_km: Vec<f64> = distance_field(grid, edges, std::f64::consts::PI, |_| true).into_iter().map(|d| d * radius_km).collect();
    let sides: Vec<(Side, Side)> = segments.par_iter().map(|s| segment_sides(grid, owner, crust, age, radius_km, s)).collect();

    let mut b = B {
        grid,
        owner,
        crust,
        age,
        r: radius_km,
        plates,
        info,
        edge_dist_km,
        regions: vec![],
        events: vec![],
        rng: StdRng::seed_from_u64(seed),
        width_noise: geoforge_surface_common::noise::TerrainNoise::new(seed ^ 0x0B1D_7A11),
        cratons: BTreeMap::new(),
        shields: BTreeMap::new(),
        squeeze: Vec::new(),
        shortening: BTreeMap::new(),
        stretch: Vec::new(),
        extension: BTreeMap::new(),
        edge_age_myr: edge_age_myr.clone(),
        arc_gaps: BTreeSet::new(),
        sides,
        colliding_cache: RefCell::new(HashMap::new()),
    };

    if p.oceanic {
        b.oceanic_base();
    }
    if p.stable_regions {
        b.stable_continental_base();
    }
    if p.extensional {
        b.passive_margins(segments);
    }
    let blocks = blocks.cloned().unwrap_or_else(|| {
        let ground = blocks::Ground { grid, owner, crust, age, radius_km, cratons: &b.shields };
        let cont: Vec<Cell> = grid.cells().filter(|&c| crust[c as usize] == CrustType::Continental).collect();
        let n = cont.len().max(1) as f64;
        let cont_age = age.map_or(blocks::EARTH_CONTINENT_AGE_MA, |a| cont.iter().map(|&c| f64::from(a[c as usize])).sum::<f64>() / n);
        ground.blocks(blocks::block_area_km2(blocks::activity(segments, radius_km), cont_age), seeds.blocks)
    });
    if p.stable_regions {
        b.paleo_orogens(&blocks, seeds.blocks);
        b.painted_belts(&blocks);
        b.inland_ranges(segments, &blocks);
        b.interior_basins(sags.unwrap_or_default());
    }
    b.collision_orogens(segments);
    if p.arc_systems {
        b.arc_systems(segments);
    }
    if p.oceanic {
        b.oceanic_overlays(segments);
    }
    if p.extensional {
        b.continental_rifts(segments);
    }
    b.large_igneous_provinces(p.lip_probability);
    if p.oceanic {
        b.hotspot_tracks(&plumes);
    }
    if p.arc_systems {
        b.flat_slabs(segments);
    }

    // Paint in order: later regions overwrite earlier ones.
    let mut owner_out = vec![0u32; grid.len()];
    let mut table = Table::new();
    for (i, (cells, prov)) in b.regions.into_iter().enumerate() {
        let key = i as u32 + 1;
        for c in cells {
            owner_out[c as usize] = key;
        }
        table.insert(Key(u64::from(key)), prov);
    }
    let mut part = Partition { owner: Field::from_values(grid.spec(), owner_out), table };
    part.prune();
    let thickness = geoforge_crust::Crust {
        grid,
        owner,
        crust,
        provinces: &part,
        blocks: &blocks,
        segments,
        squeeze: &b.squeeze,
        shortening: &b.shortening,
        stretch: &b.stretch,
        extension: &b.extension,
        edge_age_myr: &b.edge_age_myr,
        arc_gaps: &b.arc_gaps,
        past,
        radius_km,
        max_km: geoforge_crust::MAX_KM * relief,
    }
    .thickness();

    let mut events = Table::new();
    let mut evs = b.events;
    evs.sort_by(|a, b| b.t_ma.total_cmp(&a.t_ma).then(a.kind.cmp(&b.kind)));
    for (i, e) in evs.into_iter().enumerate() {
        events.insert(Key(i as u64 + 1), e);
    }
    let boundary_age = boundary_age.map_or_else(
        || {
            let mut v = vec![0.0f32; grid.len()];
            for (s, &t) in segments.iter().zip(&edge_age_myr).filter(|(s, _)| s.kind == BoundaryKind::Convergent) {
                s.cells.iter().for_each(|&c| v[c as usize] = t as f32);
            }
            v
        },
        <[f32]>::to_vec,
    );
    Built { provinces: part, timeline: Timeline { events }, blocks, thickness, plumes, upwellings, boundary_age }
}

/// The plume and upwelling fields: as given, or drawn from `seed` (each plume, and the
/// upwelling and its antipode, marked 1 at its cell).
/// Mixed into the provinces' seed to draw the mantle.
const MANTLE_SEED: u64 = 0x9_1D3E_5000;

fn mantle_fields(grid: &dyn Grid, (plumes, upwellings): (Option<&[f32]>, Option<&[f32]>), (seed, continent): (u64, Option<UnitVec3>), radius_km: f64) -> (Vec<f32>, Vec<f32>) {
    let mantle = plumes::draw(seed, radius_km, continent);
    let at = |points: &[UnitVec3]| {
        let mut v = vec![0.0f32; grid.len()];
        points.iter().for_each(|&q| v[grid.locate(q) as usize] = 1.0);
        v
    };
    let ll = mantle.upwelling.to_lat_lon();
    let antipode = UnitVec3::from_lat_lon(-ll.lat_deg, ll.lon_deg + 180.0);
    (plumes.map_or_else(|| at(&mantle.plumes), <[f32]>::to_vec), upwellings.map_or_else(|| at(&[mantle.upwelling, antipode]), <[f32]>::to_vec))
}

/// The middle of the largest continent (connected continental crust), by area.
fn largest_continent(grid: &dyn Grid, crust: &[CrustType]) -> Option<UnitVec3> {
    let mut seen = vec![false; grid.len()];
    let mut best: Option<(f64, geoforge_core::geom::Vec3)> = None;
    for c0 in grid.cells() {
        if seen[c0 as usize] || crust[c0 as usize] != CrustType::Continental {
            continue;
        }
        seen[c0 as usize] = true;
        let (mut stack, mut area, mut sum) = (vec![c0], 0.0, geoforge_core::geom::Vec3::default());
        while let Some(c) = stack.pop() {
            let a = grid.area_sr(c);
            area += a;
            sum = sum + grid.center(c).v() * a;
            for n in grid.neighbors(c).iter() {
                if !seen[n as usize] && crust[n as usize] == CrustType::Continental {
                    seen[n as usize] = true;
                    stack.push(n);
                }
            }
        }
        if best.is_none_or(|(b, _)| area > b) {
            best = Some((area, sum));
        }
    }
    best.and_then(|(_, sum)| sum.normalized())
}

/// Each plate's area, its continental and oceanic cells, and its kind (continental when
/// continent covers half of it or more).
fn plate_info(grid: &dyn Grid, owner: &[u32], crust: &[CrustType], radius_km: f64) -> BTreeMap<u32, PlateInfo> {
    let mut info: BTreeMap<u32, PlateInfo> = BTreeMap::new();
    for c in grid.cells().filter(|&c| owner[c as usize] != 0) {
        let e = info.entry(owner[c as usize]).or_insert(PlateInfo { area_km2: 0.0, cont: vec![], ocean: vec![], cont_area_km2: 0.0, kind: CrustType::Oceanic });
        let a = grid.area_sr(c) * radius_km * radius_km;
        e.area_km2 += a;
        if crust[c as usize] == CrustType::Continental {
            e.cont.push(c);
            e.cont_area_km2 += a;
        } else {
            e.ocean.push(c);
        }
    }
    for i in info.values_mut() {
        i.kind = if i.cont_area_km2 * 2.0 >= i.area_km2 { CrustType::Continental } else { CrustType::Oceanic };
    }
    info
}

/// How long each plate edge has run as it runs today, Myr: the mean of the given ages along it
/// (or [`geoforge_crust::EDGE_AGE_UNKNOWN_MYR`] where none is given), or drawn for its pair of plates.
fn edge_ages(segments: &[BoundarySegment], given: Option<&[f32]>, seed: u64) -> Vec<f64> {
    segments
        .iter()
        .map(|s| match given {
            Some(g) => {
                let ages: Vec<f64> = s.cells.iter().map(|&c| f64::from(g[c as usize])).filter(|&t| t > 0.0).collect();
                // An age on less than half an edge's cells is a neighbouring edge's, met at a
                // triple junction.
                if 2 * ages.len() < s.cells.len() { geoforge_crust::EDGE_AGE_UNKNOWN_MYR } else { ages.iter().sum::<f64>() / ages.len() as f64 }
            }
            None => {
                let (lo, hi) = pc::EDGE_AGE_MYR;
                StdRng::seed_from_u64(seed ^ (s.a.0.min(s.b.0) << 32) ^ s.a.0.max(s.b.0)).gen_range(lo..hi)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests;
