//! Geology layer: geologic provinces, the geology timeline, the old blocks and the crust's
//! thickness. Ported from geoforge v1 Stage 2 onto geodesic distances, with crust tested per
//! cell, asymmetric collisions (the smaller continent goes under; see
//! [`provinces::Collision`]), Andean margins built unlike island arcs, and plateaus and
//! inland ranges where convergent edges squeeze weak blocks; the crust's thickness, which
//! the elevation stands continents on, is in [`geoforge_crust`].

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
use std::cmp::Ordering;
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
    const VERSION: u32 = 44;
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
            let past = geoforge_crust::Past { roots: &roots, beta: &beta, added_km: &geoforge_history::plume_crust(&ground, &past) };
            let built;
            (built, paint) = built_over(ctx, inputs, (plates, &crust.values, &segments), (&plumes, &upwellings, past), p);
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

#[derive(PartialEq)]
struct Item(f64, Cell);
impl Eq for Item {}
impl Ord for Item {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.partial_cmp(&self.0).unwrap_or(Ordering::Equal).then_with(|| o.1.cmp(&self.1))
    }
}
impl PartialOrd for Item {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

struct PlateInfo {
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
    (plumes, upwellings, past): (&[f32], &[f32], geoforge_crust::Past<'_>),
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
const ARC_WEAKENED_KM: f64 = 1000.0;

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
struct Side {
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
struct Strain {
    push: BTreeMap<Cell, Push>,
    shortening: BTreeMap<usize, f64>,
    extension: BTreeMap<usize, f64>,
    stretch: Vec<geoforge_crust::Stretch>,
}

/// A push at a place (see [`B::push_field`]): how hard, the rate where it starts, whether a
/// collision drives it, and from which boundary.
struct Push {
    push: f64,
    rate: f64,
    collision: bool,
    segment: usize,
    /// The share of its edge's shortening the pushing stretch keeps (see [`pc::slab_anchor`]).
    share: f64,
}

/// A boundary's cells on one side (`keep`) and the normal convergence at each, cm/yr.
fn edge_rates(s: &BoundarySegment, keep: impl Fn(Cell) -> bool) -> BTreeMap<Cell, f64> {
    s.cells.iter().enumerate().filter(|&(_, &c)| keep(c)).map(|(k, &c)| (c, s.cell_rates_cm_yr.get(k).copied().unwrap_or(s.rate_cm_yr))).collect()
}

/// Collision belts come in steps of rate: a rate's step, and a step's rate.
fn rate_step(rate: f64) -> i64 {
    (rate / pc::FRONT_RATE_STEP_CM_PER_YEAR).round() as i64
}
fn step_rate(step: i64) -> f64 {
    step as f64 * pc::FRONT_RATE_STEP_CM_PER_YEAR
}

/// How long a collision at this rate has run, Ma.
fn collision_age(rate: f64) -> f64 {
    (1500.0 / (rate * 10.0).max(5.0)).clamp(5.0, 80.0)
}

/// How squarely a push from `from`, driven along `drive`, bears on `to`: 1 dead ahead,
/// falling to 0 square to the side and behind.
fn ahead(from: UnitVec3, to: UnitVec3, drive: geoforge_core::geom::Vec3) -> f64 {
    match (from.tangent(to.v() - from.v()).normalized(), drive.normalized()) {
        (Some(dir), Some(d)) => dir.v().dot(d.v()).max(0.0),
        _ => 1.0,
    }
}

fn nearest_from(grid: &dyn Grid, r: f64, sources: &[(Cell, f64)], max_km: f64, cost: impl Fn(Cell) -> Option<f64>) -> HashMap<Cell, (f64, Cell)> {
    let mut best: HashMap<Cell, (f64, Cell)> = HashMap::new();
    let mut heap = BinaryHeap::new();
    for &(s, d) in sources {
        if best.get(&s).is_none_or(|&(b, _)| d < b) {
            best.insert(s, (d, s));
            heap.push(Item(d, s));
        }
    }
    while let Some(Item(d, c)) = heap.pop() {
        let Some(&(b, src)) = best.get(&c) else { continue };
        if d > b {
            continue;
        }
        for n in grid.neighbors(c).iter() {
            let Some(k) = cost(n) else { continue };
            let nd = d + grid.center(c).angle_to(grid.center(n)) * r * k;
            if nd <= max_km && best.get(&n).is_none_or(|&(b, _)| nd < b) {
                best.insert(n, (nd, src));
                heap.push(Item(nd, n));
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

struct B<'a> {
    grid: &'a dyn Grid,
    owner: &'a [u32],
    crust: &'a [CrustType],
    age: Option<&'a [f32]>,
    r: f64,
    plates: &'a Partition<Plate>,
    info: BTreeMap<u32, PlateInfo>,
    edge_dist_km: Vec<f64>,
    regions: Vec<(Vec<Cell>, Province)>,
    events: Vec<Event>,
    rng: StdRng,
    /// Smooth noise for varying belt widths along their length.
    width_noise: geoforge_surface_common::noise::TerrainNoise,
    /// Each plate's cratons: their middle and cells.
    cratons: BTreeMap<u32, (UnitVec3, Vec<Cell>)>,
    /// Each plate's shields (one per craton) and their age.
    shields: blocks::Cratons,
    /// Where convergent edges squeeze weak ground, and which edges are collisions.
    squeeze: Vec<geoforge_crust::Squeeze>,
    /// Each convergent edge's shortening kept in the crust, km.
    shortening: BTreeMap<usize, f64>,
    /// Where back-arcs stretch, and each retreating edge's stretching of its back-arc, km.
    stretch: Vec<geoforge_crust::Stretch>,
    extension: BTreeMap<usize, f64>,
    /// How long each edge has run as it runs today, Myr.
    edge_age_myr: Vec<f64>,
    /// Arc cells over a flat slab: no magma rises there.
    arc_gaps: BTreeSet<Cell>,
    /// Precomputed plate-side statistics for each boundary segment.
    sides: Vec<(Side, Side)>,
    /// Cached colliding cell sets keyed by `(segment_index, lower_plate, upper_plate)`.
    colliding_cache: RefCell<HashMap<(usize, u32, u32), HashSet<Cell>>>,
}

impl B<'_> {
    fn km(&self, a: Cell, b: Cell) -> f64 {
        self.grid.center(a).angle_to(self.grid.center(b)) * self.r
    }

    /// Cells within `max_km` (geodesic, along the grid) of `sources`, with distances.
    fn reach(&self, sources: &[Cell], max_km: f64, allow: impl Fn(Cell) -> bool) -> HashMap<Cell, f64> {
        self.nearest(sources, max_km, allow).into_iter().map(|(c, (d, _))| (c, d)).collect()
    }

    /// Like [`Self::reach`], but also returns each cell's nearest source.
    fn nearest(&self, sources: &[Cell], max_km: f64, allow: impl Fn(Cell) -> bool) -> HashMap<Cell, (f64, Cell)> {
        self.nearest_from(&sources.iter().map(|&c| (c, 0.0)).collect::<Vec<_>>(), max_km, |c| allow(c).then_some(1.0))
    }

    /// Like [`Self::nearest`], each source starting this far back, km, and each km into a
    /// cell counting `cost` km (`None`: not allowed).
    fn nearest_from(&self, sources: &[(Cell, f64)], max_km: f64, cost: impl Fn(Cell) -> Option<f64>) -> HashMap<Cell, (f64, Cell)> {
        nearest_from(self.grid, self.r, sources, max_km, cost)
    }

    fn cells_of(m: &HashMap<Cell, f64>, keep: impl Fn(Cell, f64) -> bool) -> Vec<Cell> {
        let mut v: Vec<Cell> = m.iter().filter(|(c, d)| keep(**c, **d)).map(|(c, _)| *c).collect();
        v.sort_unstable();
        v
    }

    fn push(&mut self, cells: Vec<Cell>, mut prov: Province, boundary: Option<usize>, age_ma: f64) {
        if cells.is_empty() {
            return;
        }
        prov.boundary = boundary;
        prov.age_ma = age_ma;
        self.regions.push((cells, prov));
    }

    fn area(&self, cells: &[Cell]) -> f64 {
        cells.iter().map(|&c| self.grid.area_sr(c)).sum::<f64>() * self.r * self.r
    }

    /// Each plate's side of a boundary, precomputed in parallel by [`build`].
    fn sides(&self, i: usize) -> (Side, Side) {
        self.sides[i]
    }

    /// A convergent boundary's cells where continent meets continent: on `lower`'s side those
    /// with mostly continental ground within [`SIDE_KM`], and on `upper`'s those facing them
    /// (Arabia collides in the Zagros, then takes ocean floor down in the Makran).
    fn colliding(&self, i: usize, s: &BoundarySegment, lower: u32, upper: u32) -> HashSet<Cell> {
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

    fn plate_area(&self, plate: u32) -> f64 {
        self.info.get(&plate).map_or(0.0, |i| i.area_km2)
    }

    // ---------------------------------------------------------------- foundation layers

    fn oceanic_base(&mut self) {
        let items: Vec<(Vec<Cell>, f64)> = self.info.values().filter(|i| !i.ocean.is_empty()).map(|i| (i.ocean.clone(), i.area_km2)).collect();
        for (cells, area) in items {
            let age = self.age.map_or(80.0, |a| cells.iter().map(|&c| f64::from(a[c as usize])).sum::<f64>() / cells.len() as f64);
            self.push(cells, pc::abyssal_plain(area), None, age);
        }
    }

    fn stable_continental_base(&mut self) {
        let plates: Vec<u32> = self.info.iter().filter(|(_, i)| !i.cont.is_empty()).map(|(&k, _)| k).collect();
        for k in plates {
            let (cont, cont_area) = {
                let i = &self.info[&k];
                (i.cont.clone(), i.cont_area_km2)
            };
            self.push(cont.clone(), pc::platform(cont_area), None, 500.0);
            // Shields: noisy spherical caps around the continental centroid, or, on a large
            // continent, around points spread along its long axis, each keeping to its own side.
            let Some(centroid) = UnitVec3::centroid(cont.iter().map(|&c| self.grid.center(c))) else { continue };
            let nearest = |p: UnitVec3| self.grid.center(*cont.iter().min_by(|&&a, &&b| p.angle_to(self.grid.center(a)).total_cmp(&p.angle_to(self.grid.center(b)))).unwrap_or(&cont[0]));
            let n = if cont_area >= pc::THREE_CRATON_MIN_AREA_KM2 {
                3
            } else if cont_area >= pc::TWO_CRATON_MIN_AREA_KM2 {
                2
            } else {
                1
            };
            let centres: Vec<UnitVec3> = if n == 1 {
                vec![nearest(centroid)]
            } else {
                let far = |p: UnitVec3| cont.iter().map(|&c| self.grid.center(c)).max_by(|a, b| p.angle_to(*a).total_cmp(&p.angle_to(*b))).unwrap_or(p);
                let (a, b) = (far(centroid), far(far(centroid)));
                let span = a.angle_to(b);
                (0..n).map(|j| nearest(a.travel(a.bearing_to(b), span * (0.2 + 0.6 * j as f64 / (n - 1) as f64)))).collect()
            };
            let target = cont_area * pc::SHIELD_AREA_FRACTION / n as f64;
            let theta = (1.0 - target / (2.0 * std::f64::consts::PI * self.r * self.r)).clamp(-1.0, 1.0).acos();
            let max_age = self.age.map_or(2500.0, |a| cont.iter().map(|&c| f64::from(a[c as usize])).fold(0.0, f64::max));
            let mut all = Vec::new();
            let mut shields = Vec::new();
            for (j, &pc0) in centres.iter().enumerate() {
                let shield: Vec<Cell> = cont
                    .iter()
                    .copied()
                    .filter(|&c| {
                        let q = self.grid.center(c);
                        let b = pc0.bearing_to(q).to_radians();
                        let noise = (b * 3.0).sin() * 0.2 + (b * 7.0).cos() * 0.1;
                        let own = centres.iter().enumerate().all(|(o, other)| o == j || pc0.angle_to(q) <= other.angle_to(q));
                        own && pc0.angle_to(q) < theta * (1.0 + noise)
                    })
                    .collect();
                let mut prov = pc::craton(self.area(&shield));
                prov.anchor = Some(pc0);
                all.extend_from_slice(&shield);
                shields.push(shield.clone());
                self.push(shield, prov, None, max_age);
            }
            let middle = UnitVec3::centroid(centres.iter().copied()).unwrap_or(centres[0]);
            self.cratons.insert(k, (middle, all));
            self.shields.insert(k, (shields, max_age));
            // Intracratonic basin.
            if cont_area > pc::INTRACRATONIC_BASIN_MIN_AREA_KM2 && self.rng.r#gen::<f64>() < pc::INTRACRATONIC_BASIN_PROBABILITY {
                let c0 = cont[self.rng.gen_range(0..cont.len())];
                let basin = Self::cells_of(&self.reach(&[c0], pc::INTRACRATONIC_BASIN_RADIUS_KM, |c| self.owner[c as usize] == k && self.crust[c as usize] == CrustType::Continental), |_, _| true);
                let ba = self.area(&basin);
                self.push(basin, pc::intracratonic_basin(ba), None, 400.0);
            }
        }
    }

    fn passive_margins(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if !a.continental && !b.continental {
                continue;
            }
            let w = if s.kind == BoundaryKind::Divergent { pc::PASSIVE_MARGIN_DIVERGENT_WIDTH_KM } else { pc::PASSIVE_MARGIN_OTHER_WIDTH_KM };
            let m = self.reach(&s.cells, w, |_| true);
            let cells = Self::cells_of(&m, |c, _| self.crust[c as usize] == CrustType::Continental);
            self.push(cells, pc::extended_crust(s.length_km), Some(i), 150.0);
        }
        // Coastlines inside a plate (authored or mixed-crust plates) are passive margins too.
        let interior_edges: Vec<Cell> = self
            .grid
            .cells()
            .filter(|&c| {
                self.crust[c as usize] == CrustType::Continental
                    && self.grid.neighbors(c).iter().any(|n| self.owner[n as usize] == self.owner[c as usize] && self.crust[n as usize] == CrustType::Oceanic)
            })
            .collect();
        if !interior_edges.is_empty() {
            let m = self.reach(&interior_edges, 250.0, |c| self.crust[c as usize] == CrustType::Continental);
            let cells = Self::cells_of(&m, |_, _| true);
            let len = cells.len() as f64;
            self.push(cells, pc::extended_crust(len), None, 150.0);
        }
    }

    /// Old worn-down belts through the ground accreted to a craton, parallel to it and the
    /// coast (the Appalachians, the Tasmanides), on the side with most ground beyond the
    /// craton (a large continent's second elsewhere, older); they wander, swell, pinch and
    /// break, and never cross a craton or each other.
    fn paleo_orogens(&mut self, blocks: &Partition<Block>, seed: u64) {
        const BINS: usize = 72;
        let plates: Vec<(u32, f64)> = self.info.iter().filter(|(_, i)| i.cont_area_km2 >= pc::PALEO_OROGEN_MIN_AREA_KM2).map(|(&k, i)| (k, i.area_km2)).collect();
        self.midline_suture_draws();
        let mut taken: std::collections::HashSet<Cell> = std::collections::HashSet::new();
        self.sutures(blocks, seed, &mut taken);
        for (k, area) in plates {
            let Some((centre, craton)) = self.cratons.get(&k).cloned() else { continue };
            let in_craton: std::collections::HashSet<Cell> = craton.iter().copied().collect();
            let (owner, crust, grid) = (self.owner, self.crust, self.grid);
            let continental = |c: Cell| owner[c as usize] == k && crust[c as usize] == CrustType::Continental;
            let rim: Vec<Cell> = craton.iter().copied().filter(|&c| grid.neighbors(c).iter().any(|n| continental(n) && !in_craton.contains(&n))).collect();
            if rim.is_empty() {
                continue;
            }
            let out = self.reach(&rim, f64::INFINITY, |c| continental(c) && !in_craton.contains(&c));
            let bin = |c: Cell| ((centre.bearing_to(grid.center(c)).rem_euclid(360.0) / 360.0 * BINS as f64) as usize).min(BINS - 1);
            // How far the accreted ground reaches beyond the craton, by direction, smoothed.
            // Ground running out to an active margin is that margin's foreland (the Amazon
            // behind the Andes) and counts for little; old belts face passive coasts.
            let mut reach = [(0.0f64, Cell::MAX); BINS];
            for (&c, &d) in &out {
                let r = &mut reach[bin(c)];
                if d > r.0 || (d == r.0 && c < r.1) {
                    *r = (d, c);
                }
            }
            let reach: Vec<f64> = reach.iter().map(|&(d, c)| if c != Cell::MAX && self.edge_dist_km[c as usize] < pc::PALEO_OROGEN_ACTIVE_MARGIN_KM { d * 0.25 } else { d }).collect();
            let room: Vec<f64> = (0..BINS).map(|b| (0..5).map(|o| reach[(b + BINS + o - 2) % BINS]).sum::<f64>() / 5.0).collect();
            let n = if area > pc::HOTSPOT_LARGE_PLATE_THRESHOLD_KM2 { pc::PALEO_OROGEN_COUNT_LARGE } else { pc::PALEO_OROGEN_COUNT_MEDIUM };
            let mut used: Vec<usize> = Vec::new();
            for j in 0..n {
                let half = pc::PALEO_OROGEN_MIN_HALF_ARC_DEG + self.rng.r#gen::<f64>() * pc::PALEO_OROGEN_HALF_ARC_RANGE_DEG;
                let hb = (half / 360.0 * BINS as f64).round() as usize;
                let apart = |b: usize| used.iter().all(|&u| (b + BINS - u) % BINS > BINS / 4 && (u + BINS - b) % BINS > BINS / 4);
                let sector_room = |b: usize| (0..=2 * hb).map(|o| room[(b + BINS + o - hb) % BINS].min(pc::PALEO_OROGEN_MAX_ROOM_KM)).sum::<f64>();
                let Some(toward) = (0..BINS).filter(|&b| apart(b)).max_by(|&a, &b| sector_room(a).total_cmp(&sector_room(b)).then(b.cmp(&a))) else { break };
                used.push(toward);
                let toward_deg = (toward as f64 + 0.5) * 360.0 / BINS as f64;
                let (lo, hi) = if j == 0 { pc::PALEO_OROGEN_OUTER_SHARE } else { pc::PALEO_OROGEN_INNER_SHARE };
                let share = lo + self.rng.r#gen::<f64>() * (hi - lo);
                let width = pc::PALEO_OROGEN_MIN_WIDTH_KM + self.rng.r#gen::<f64>() * pc::PALEO_OROGEN_WIDTH_RANGE_KM;
                let age = if j == 0 { 300.0 + self.rng.r#gen::<f64>() * 400.0 } else { 700.0 + self.rng.r#gen::<f64>() * 500.0 };
                // Two smooth fields along the belt: where its axis lies, and how wide it is.
                let wander = geoforge_surface_common::noise::TerrainNoise::new(self.rng.r#gen());
                let swell = geoforge_surface_common::noise::TerrainNoise::new(self.rng.r#gen());
                let mut cells: Vec<Cell> = out
                    .iter()
                    .filter(|(c, _)| !taken.contains(*c))
                    .filter_map(|(&c, &d)| {
                        let q = grid.center(c);
                        let off = ((centre.bearing_to(q) - toward_deg + 540.0).rem_euclid(360.0) - 180.0).abs();
                        let r = room[bin(c)];
                        if off >= half || r < pc::PALEO_OROGEN_MIN_ROOM_KM {
                            return None;
                        }
                        let ends = smoothstep(0.0, 0.25, 1.0 - off / half).sqrt();
                        let axis = share * r * (1.0 + 0.4 * wander.fbm(q, 4.0, 2));
                        // Swells to half again its width, pinches to half (never wider than the
                        // ground allows), and breaks where the noise is lowest.
                        let sw = swell.fbm(q, 6.0, 2);
                        let w = if sw < -0.35 { 0.0 } else { (width * (1.0 + 1.5 * sw).clamp(0.5, 1.5)).min(0.6 * r) * ends };
                        ((d - axis).abs() <= w / 2.0).then_some(c)
                    })
                    .collect();
                cells.sort_unstable();
                if self.area(&cells) < 50_000.0 {
                    continue;
                }
                taken.extend(cells.iter().copied());
                let mid = UnitVec3::centroid(cells.iter().map(|&c| self.grid.center(c))).unwrap_or(UnitVec3::NORTH);
                self.events.push(Event {
                    t_ma: age.round(),
                    kind: EventKind::PaleoOrogeny,
                    at: Place::Point { at: mid },
                    magnitude: width,
                    causes: vec![],
                    note: "ancient mountain belt, now eroded".into(),
                });
                self.push(cells, pc::paleo_orogen(width), None, age);
            }
        }
    }

    /// A worn-down belt over each painted belt's continental ground, as old as the belt.
    fn painted_belts(&mut self, blocks: &Partition<Block>) {
        for (key, cells) in blocks.cells_by_owner() {
            let Some(row) = blocks.table.get(key).filter(|r| r.kind == BlockKind::Belt) else { continue };
            let cells: Vec<Cell> = cells.into_iter().filter(|&c| self.crust[c as usize] == CrustType::Continental).collect();
            // A band's width: its area over half its edge's length.
            let edge = cells.iter().filter(|&&c| self.grid.neighbors(c).iter().any(|n| blocks.owner.values[n as usize] != key.0 as u32)).count();
            let width = 2.0 * self.area(&cells) / (edge.max(1) as f64 * self.grid.spacing_rad() * self.r);
            self.push(cells, pc::paleo_orogen(width), None, row.age_ma);
        }
    }

    /// The midline sutures that block sutures replaced drew four numbers for each pair of
    /// neighbouring cratons from the province stream; they are drawn still, so every feature
    /// drawn after them (belts, hotspots, flood basalts, flat slabs) keeps its place.
    fn midline_suture_draws(&mut self) {
        let pairs: usize = self.shields.values().map(|(s, _)| s.len().saturating_sub(1)).sum();
        for _ in 0..pairs {
            let _: (f64, f64, u64, u64) = (self.rng.r#gen(), self.rng.r#gen(), self.rng.r#gen(), self.rng.r#gen());
        }
    }

    /// Where blocks were welded together, a worn-down belt runs along their shared edge, as
    /// old as the younger of the two (the Urals, the Trans-Hudson, the Grenville front). The
    /// belt swells, pinches and breaks along its length; it keeps off a craton's shield unless
    /// two cratons meet.
    fn sutures(&mut self, blocks: &Partition<Block>, seed: u64, taken: &mut std::collections::HashSet<Cell>) {
        let (grid, crust) = (self.grid, self.crust);
        let o = &blocks.owner.values;
        let mut seams: BTreeMap<(u32, u32), Vec<Cell>> = BTreeMap::new();
        for c in blocks::seams(grid, blocks) {
            for n in grid.neighbors(c).iter() {
                let (a, b) = (o[c as usize], o[n as usize]);
                if b != 0 && b != a {
                    seams.entry((a.min(b), a.max(b))).or_default().push(c);
                }
            }
        }
        let mut rng = StdRng::seed_from_u64(seed ^ 0x5u64.rotate_left(60));
        let row = |k: u32| blocks.table.get(Key(u64::from(k))).cloned();
        for ((a, b), mut seam) in seams {
            seam.sort_unstable();
            seam.dedup();
            let (Some(ra), Some(rb)) = (row(a), row(b)) else { continue };
            if ra.kind == BlockKind::Belt || rb.kind == BlockKind::Belt {
                continue;
            }
            let cratons = ra.kind == BlockKind::Craton && rb.kind == BlockKind::Craton;
            let (w0, w1) = pc::SUTURE_WIDTH_KM;
            let width = w0 + (w1 - w0) * rng.r#gen::<f64>();
            let (a0, a1) = pc::SUTURE_AGE_MA;
            let age = if cratons { a0 + (a1 - a0) * rng.r#gen::<f64>() } else { ra.age_ma.min(rb.age_ma).clamp(a0, a1) };
            let swell = geoforge_surface_common::noise::TerrainNoise::new(rng.r#gen());
            let allowed = |c: Cell| {
                let k = o[c as usize];
                crust[c as usize] == CrustType::Continental && (k == a || k == b) && (cratons || row(k).is_some_and(|r| r.kind != BlockKind::Craton))
            };
            let near = self.reach(&seam, w1 * 0.75, allowed);
            let cells = Self::cells_of(&near, |c, d| {
                let sw = swell.fbm(grid.center(c), 6.0, 2);
                allowed(c) && sw >= -0.35 && d <= width / 2.0 * (1.0 + 0.8 * sw).clamp(0.5, 1.5) && !taken.contains(&c)
            });
            if self.area(&cells) < 50_000.0 {
                continue;
            }
            taken.extend(cells.iter().copied());
            let mid = UnitVec3::centroid(cells.iter().map(|&c| grid.center(c))).unwrap_or(UnitVec3::NORTH);
            self.events.push(Event {
                t_ma: age.round(),
                kind: EventKind::PaleoOrogeny,
                at: Place::Point { at: mid },
                magnitude: width,
                causes: vec![],
                note: "two old blocks welded together; the belt is worn down".into(),
            });
            self.push(cells, pc::paleo_orogen(width), None, age);
        }
    }

    /// Where the push (see [`Self::push_field`]) exceeds a cell's strength (a seam's, else
    /// its block's), ranges, one per block; where a collision's exceeds it by
    /// [`pc::PLATEAU_EXCESS`], a plateau. Cratons never rise.
    fn inland_ranges(&mut self, segments: &[BoundarySegment], blocks: &Partition<Block>) {
        let o = &blocks.owner.values;
        let strain = self.push_field(segments, |c| blocks.table.get(Key(u64::from(o[c as usize]))).map_or(0.0, |r| r.strength));
        let push = strain.push;
        self.shortening = strain.shortening;
        self.extension = strain.extension;
        self.stretch = strain.stretch;
        let weak = |k: u32| blocks.table.get(Key(u64::from(k))).filter(|r| r.kind != BlockKind::Craton);
        let seams = self.reach(&blocks::seams(self.grid, blocks), pc::SEAM_WIDTH_KM, |c| o[c as usize] != 0);
        let mut ranges: BTreeMap<u32, Vec<(Cell, f64, f64)>> = BTreeMap::new();
        let mut plateaus: BTreeMap<(usize, i64, u32), Vec<Cell>> = BTreeMap::new();
        for (c, at) in push {
            let k = o[c as usize];
            let Some(row) = weak(k) else { continue };
            let strength = if seams.contains_key(&c) { row.strength.min(pc::SEAM_STRENGTH) } else { row.strength };
            let excess = at.push - strength;
            if excess > 0.0 {
                self.squeeze.push(geoforge_crust::Squeeze { cell: c, segment: at.segment, excess, share: at.share, collision: at.collision });
            }
            if at.collision && excess >= pc::PLATEAU_EXCESS {
                plateaus.entry((at.segment, rate_step(at.rate), pc::plateau_step(excess))).or_default().push(c);
            } else if excess > 0.0 {
                ranges.entry(k).or_default().push((c, excess, at.rate));
            }
        }
        for range in ranges.into_values() {
            self.inland_range(&range);
        }
        for ((i, step, lift), cells) in plateaus {
            let r = step_rate(step);
            let excess = pc::PLATEAU_EXCESS + (f64::from(lift) + 0.5) * pc::RANGE_STEP;
            self.push(cells, pc::squeezed_plateau(r, excess), Some(i), collision_age(r));
        }
    }

    /// Every convergent edge's push into the continent behind it, the strongest where several
    /// reach: the normal convergence at the edge over [`pc::PUSH_RATE_REF_CM_PER_YEAR`] (an
    /// ocean slab's by [`pc::SLAB_PUSH_SHARE`]), fading with distance as weak ground soaks it
    /// up and strong ground passes it on ([`pc::push_loss`] of `strength`), and with the
    /// angle off the way the edge drives, so a front pushes ahead and not past its ends.
    /// A plate pulling away from its trench over a slab instead stretches its back-arc.
    fn push_field(&self, segments: &[BoundarySegment], strength: impl Fn(Cell) -> f64) -> Strain {
        let arc_fronts = self.arc_fronts(segments);
        let (owner, crust) = (self.owner, self.crust);
        let mut shortening = BTreeMap::new();
        let mut extension = BTreeMap::new();
        let mut backarc: HashMap<Cell, (f64, geoforge_crust::Stretch)> = HashMap::new();
        let mut field: BTreeMap<Cell, Push> = BTreeMap::new();
        let fronts: Vec<Front> = segments
            .iter()
            .enumerate()
            .filter(|(_, s)| s.kind == BoundaryKind::Convergent && s.rate_cm_yr > 0.0)
            .map(|(i, s)| {
                let (a, b) = self.sides(i);
                match self.subduction(i) {
                    None => {
                        let (lower, upper) = self.lower_and_upper(s, a, b, &arc_fronts);
                        Front { i, s, plate: upper.plate, driver: lower.plate, colliding: self.colliding(i, s, lower.plate, upper.plate), pushes: true }
                    }
                    // Only a plate with continent at its edge pushes; any plate over a slab
                    // stretches its back-arc.
                    Some((under, over)) => Front { i, s, plate: over.plate, driver: under.plate, colliding: HashSet::new(), pushes: over.continental },
                }
            })
            .collect();
        let ends = self.slab_ends(&fronts);
        for Front { i, s, plate, driver, colliding, pushes } in fronts {
            let rates = self.front_rates(&edge_rates(s, |c| owner[c as usize] == plate));
            let p0 = |c: Cell| {
                let share = if colliding.contains(&c) { 1.0 } else { pc::SLAB_PUSH_SHARE };
                share * (rates[&c] / pc::PUSH_RATE_REF_CM_PER_YEAR).min(pc::PUSH_MAX)
            };
            let top = rates.keys().map(|&c| p0(c)).fold(0.0, f64::max);
            if top <= 0.0 {
                continue;
            }
            let reach = pc::push_reach_km(rates.values().copied().fold(0.0, f64::max), !colliding.is_empty());
            // Each edge cell starts as far back as its push falls short of the strongest, so
            // the nearest start is the strongest push.
            let starts: Vec<(Cell, f64)> = rates.keys().filter(|&&c| p0(c) > 0.0).map(|&c| (c, reach * (top / p0(c)).ln())).collect();
            let velocity = |k: u32, c: Cell| self.plates.table.get(Key(u64::from(k))).map_or(geoforge_core::geom::Vec3::default(), |pl| pl.velocity_km_per_myr(self.grid.center(c), self.r));
            // How well the slab anchors its trench along each stretch of a slab edge.
            let anchor: BTreeMap<Cell, f64> = rates.keys().map(|&c| (c, if colliding.is_empty() { self.slab_anchor(c, driver) * self.slab_middle(c, ends.get(&(driver, c))) } else { 1.0 })).collect();
            // The shortening kept in the crust over the edge's age: a collision's convergence,
            // or how fast the plate over a slab advances on its trench, as far as the slab
            // anchors it (km/Myr is 0.1 cm/yr).
            let kept = if colliding.is_empty() {
                // Averaged along the edge, each cell by its width, cm/yr (km/Myr is 0.1 cm/yr).
                let (mut sum, mut len) = (0.0, 0.0);
                for &c in rates.keys() {
                    let (v, w) = (velocity(plate, c), self.grid.area_sr(c).sqrt());
                    sum += w * anchor[&c] * (velocity(driver, c) - v).normalized().map_or(0.0, |d| -v.dot(d.v()));
                    len += w;
                }
                let advance = sum / len.max(f64::MIN_POSITIVE) / 10.0;
                if advance < 0.0 {
                    // A slab rolls back freely but barely advances, so all of the plate's
                    // retreat its slab anchors opens the back-arc, over its latest episode.
                    extension.insert(i, (-advance).min(s.rate_cm_yr) * 10.0 * self.edge_age_myr[i].min(pc::BACKARC_EPISODE_MYR));
                    let edge: Vec<(Cell, f64)> = rates.keys().map(|&c| (c, 0.0)).collect();
                    // Back-arc basins already opened take their share with the continent.
                    let ground = |c: Cell| (owner[c as usize] == plate).then_some(1.0);
                    for (c, (d, _)) in self.nearest_from(&edge, pc::BACKARC_KM.2, ground) {
                        let weight = pc::backarc_share(d);
                        if weight > 0.0 && backarc.get(&c).is_none_or(|&(e, _)| d < e) {
                            backarc.insert(c, (d, geoforge_crust::Stretch { cell: c, segment: i, weight }));
                        }
                    }
                }
                advance.clamp(0.0, s.rate_cm_yr) * pc::SLAB_KEPT_SHARE
            } else {
                s.rate_cm_yr * pc::KEPT_SHARE
            };
            if !pushes {
                continue;
            }
            // cm/yr is 10 km/Myr.
            shortening.insert(i, kept * 10.0 * self.edge_age_myr[i]);
            let cost = |c: Cell| (owner[c as usize] == plate && crust[c as usize] == CrustType::Continental).then(|| pc::push_loss(strength(c)));
            for (c, (d, src)) in self.nearest_from(&starts, 4.0 * reach, cost) {
                let push = top * (-d / reach).exp() * ahead(self.grid.center(src), self.grid.center(c), velocity(driver, src) - velocity(plate, src));
                if field.get(&c).is_none_or(|e| push > e.push) {
                    field.insert(c, Push { push, rate: rates[&src], collision: colliding.contains(&src), segment: i, share: anchor[&src] });
                }
            }
        }
        let mut stretch: Vec<geoforge_crust::Stretch> = backarc.into_values().map(|(_, s)| s).collect();
        stretch.sort_unstable_by_key(|s| s.cell);
        Strain { push: field, shortening, extension, stretch }
    }

    /// One block's range from its cells' excess and push rate: an event, and provinces in
    /// steps of excess (see [`pc::range_step`]), so its height falls away with the push.
    fn inland_range(&mut self, range: &[(Cell, f64, f64)]) {
        let cells: Vec<Cell> = range.iter().map(|r| r.0).collect();
        if self.area(&cells) < 50_000.0 {
            return;
        }
        let excess = range.iter().map(|r| r.1).sum::<f64>() / range.len() as f64;
        let rate = range.iter().map(|r| r.2).fold(0.0, f64::max);
        let at = UnitVec3::centroid(cells.iter().map(|&c| self.grid.center(c))).unwrap_or(UnitVec3::NORTH);
        self.events.push(Event {
            t_ma: 0.0,
            kind: EventKind::InlandUplift,
            at: Place::Point { at },
            magnitude: excess,
            causes: vec![],
            note: "a distant plate edge squeezes weak old blocks into ranges".into(),
        });
        let mut steps: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for &(c, e, _) in range {
            steps.entry(pc::range_step(e)).or_default().push(c);
        }
        for (step, cells) in steps {
            self.push(cells, pc::inland_range(rate, pc::step_excess(step)), None, 0.0);
        }
    }

    // ---------------------------------------------------------------- active features

    /// Of two colliding continents, the one that goes under: the smaller, which rode in
    /// behind ocean floor already subducting under the larger (India, Arabia), unless the
    /// other rides over an ocean slab nearby, hot and weak above it (Taiwan's Luzon arc).
    fn lower_and_upper(&self, s: &BoundarySegment, a: Side, b: Side, arc_fronts: &BTreeMap<u32, Vec<Cell>>) -> (Side, Side) {
        let weak = |side: Side| {
            let Some(front) = arc_fronts.get(&side.plate) else { return 0.0 };
            let near = self.reach(front, ARC_WEAKENED_KM, |c| self.owner[c as usize] == side.plate);
            let edge: Vec<Cell> = s.cells.iter().copied().filter(|&c| self.owner[c as usize] == side.plate).collect();
            edge.iter().filter(|c| near.contains_key(c)).count() as f64 / edge.len().max(1) as f64
        };
        let (wa, wb) = (weak(a), weak(b));
        if (wa - wb).abs() > 0.5 {
            return if wa > wb { (b, a) } else { (a, b) };
        }
        let size = |side: Side| (self.info.get(&side.plate).map_or(0.0, |i| i.cont_area_km2), side.plate);
        if size(a) < size(b) { (a, b) } else { (b, a) }
    }

    /// The overriding plate and its boundary cells at every subduction under it.
    fn arc_fronts(&self, segments: &[BoundarySegment]) -> BTreeMap<u32, Vec<Cell>> {
        let mut fronts: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for (i, s) in segments.iter().enumerate().filter(|(_, s)| s.kind == BoundaryKind::Convergent) {
            if let Some((_, over)) = self.subduction(i) {
                fronts.entry(over.plate).or_default().extend(s.cells.iter().copied().filter(|&c| self.owner[c as usize] == over.plate));
            }
        }
        fronts
    }

    /// The subducting and overriding sides of a convergent boundary with ocean floor on at
    /// least one side (`None` for two continents).
    fn subduction(&self, i: usize) -> Option<(Side, Side)> {
        let (a, b) = self.sides(i);
        match (a.continental, b.continental) {
            (true, true) => None,
            (false, true) => Some((a, b)),
            (true, false) => Some((b, a)),
            // An island arc's ground stays up; else the older (denser) ocean floor sinks.
            (false, false) if (a.share - b.share).abs() >= ARC_GROUND_MARGIN => Some(if a.share < b.share { (a, b) } else { (b, a) }),
            (false, false) => Some(if a.ocean_age > b.ocean_age || (a.ocean_age == b.ocean_age && a.plate < b.plate) { (a, b) } else { (b, a) }),
        }
    }

    fn collision_orogens(&mut self, segments: &[BoundarySegment]) {
        let arc_fronts = self.arc_fronts(segments);
        let (owner, crust, grid) = (self.owner, self.crust, self.grid);
        let continental_on = |plate: u32| move |c: Cell| owner[c as usize] == plate && crust[c as usize] == CrustType::Continental;
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent || s.rate_cm_yr < pc::COLLISION_MIN_RATE_CM_PER_YEAR {
                continue;
            }
            let (a, b) = self.sides(i);
            if !(a.continental && b.continental) {
                continue;
            }
            let (lower, upper) = self.lower_and_upper(s, a, b, &arc_fronts);
            // Where continent meets continent, a front range on the upper plate built from the
            // normal convergence where each place meets the front, and a foreland basin.
            let colliding = self.colliding(i, s, lower.plate, upper.plate);
            let rate = self.front_rates(&edge_rates(s, |c| owner[c as usize] == upper.plate && colliding.contains(&c)));
            let depth = rate.values().map(|&r| pc::Collision::at_rate(r).range_km).fold(0.0, f64::max);
            // Belts swell and pinch along their length, so their edges are not parallel to a
            // straight boundary.
            let swell = |c: Cell| (1.0 + 1.6 * self.width_noise.fbm(grid.center(c), 6.0, 3)).clamp(0.8, 1.2);
            let mut range: BTreeMap<i64, Vec<Cell>> = BTreeMap::new();
            for (c, (d, src)) in self.nearest(&rate.keys().copied().collect::<Vec<_>>(), depth * 1.2, continental_on(upper.plate)) {
                if d <= pc::Collision::at_rate(rate[&src]).range_km * swell(c) {
                    range.entry(rate_step(rate[&src])).or_default().push(c);
                }
            }
            let shape = pc::Collision::at_rate(s.rate_cm_yr);
            let lower_edge: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == lower.plate && colliding.contains(&c)).collect();
            let foreland = Self::cells_of(&self.reach(&lower_edge, shape.foreland_km, continental_on(lower.plate)), |_, _| true);
            self.push(foreland, pc::foreland_basin(s.rate_cm_yr, shape.foreland_km), Some(i), collision_age(s.rate_cm_yr) * 0.5);
            for (step, mut cells) in range {
                cells.sort_unstable();
                let r = step_rate(step);
                self.push(cells, pc::collision_orogen(r, pc::Collision::at_rate(r).range_km), Some(i), collision_age(r));
            }
        }
    }

    /// Each slab's two ends, for each of its edge cells keyed by the plate going down: a
    /// slab is one plate's trench cells under continents or arcs, chained where they lie
    /// within [`pc::SLAB_JOIN_KM`] (across the microplates over it: the Nazca slab runs
    /// under South America, the Altiplano and the North Andes), its ends the farthest-apart
    /// pair, found in two sweeps.
    fn slab_ends(&self, fronts: &[Front]) -> BTreeMap<(u32, Cell), (UnitVec3, UnitVec3)> {
        let mut by_plate: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for f in fronts.iter().filter(|f| f.colliding.is_empty()) {
            by_plate.entry(f.driver).or_default().extend(f.s.cells.iter().copied().filter(|&c| self.owner[c as usize] == f.plate));
        }
        let join = pc::SLAB_JOIN_KM / self.r;
        let mut out = BTreeMap::new();
        for (driver, mut cells) in by_plate {
            cells.sort_unstable();
            cells.dedup();
            let pts: Vec<UnitVec3> = cells.iter().map(|&c| self.grid.center(c)).collect();
            let mut seen = vec![false; pts.len()];
            for start in 0..pts.len() {
                if seen[start] {
                    continue;
                }
                // One slab: everything chained to `start`.
                seen[start] = true;
                let mut slab = vec![start];
                let mut k = 0;
                while k < slab.len() {
                    let p = pts[slab[k]];
                    for (q, pq) in pts.iter().enumerate() {
                        if !seen[q] && p.angle_to(*pq) <= join {
                            seen[q] = true;
                            slab.push(q);
                        }
                    }
                    k += 1;
                }
                let far = |from: UnitVec3| slab.iter().map(|&q| pts[q]).max_by(|a, b| from.angle_to(*a).total_cmp(&from.angle_to(*b))).unwrap_or(from);
                let a = far(pts[start]);
                let b = far(a);
                for &q in &slab {
                    out.insert((driver, cells[q]), (a, b));
                }
            }
        }
        out
    }

    /// How fully the middle of a wide slab holds its trench, 0 at a slab's end to 1 at
    /// [`pc::SLAB_EDGE_KM`] in: mantle flows round a slab's ends, so its trench rolls back
    /// there and stands still mid-slab, where the plate advancing on it shortens most
    /// (Schellart et al. 2007; the central Andes over the Nazca slab's middle).
    fn slab_middle(&self, c: Cell, ends: Option<&(UnitVec3, UnitVec3)>) -> f64 {
        let Some(&(a, b)) = ends else { return 1.0 };
        let p = self.grid.center(c);
        smoothstep(0.0, pc::SLAB_EDGE_KM / self.r, p.angle_to(a).min(p.angle_to(b)))
    }

    /// How well the slab of `under` anchors its trench at edge cell `c` ([`pc::slab_anchor`]
    /// of the oldest ocean floor of `under` within two cells); fully where no age is known.
    fn slab_anchor(&self, c: Cell, under: u32) -> f64 {
        let Some(age) = self.age else { return 1.0 };
        let mut near: Vec<Cell> = self.grid.neighbors(c).iter().collect();
        for n in near.clone() {
            near.extend(self.grid.neighbors(n).iter());
        }
        let slab = near.into_iter().filter(|&n| self.owner[n as usize] == under && self.crust[n as usize] == CrustType::Oceanic).map(|n| f64::from(age[n as usize])).fold(f64::NAN, f64::max);
        if slab.is_nan() { 1.0 } else { pc::slab_anchor(slab) }
    }

    /// Each edge cell's normal convergence averaged within [`pc::FRONT_RATE_KM`], cm/yr.
    fn front_rates(&self, at: &BTreeMap<Cell, f64>) -> BTreeMap<Cell, f64> {
        let pts: Vec<(Cell, UnitVec3, f64)> = at.iter().map(|(&c, &r)| (c, self.grid.center(c), r)).collect();
        let reach = pc::FRONT_RATE_KM / self.r;
        pts.iter()
            .map(|&(c, p, _)| {
                let near: Vec<f64> = pts.iter().filter(|q| q.1.angle_to(p) <= reach).map(|q| q.2).collect();
                (c, near.iter().sum::<f64>() / near.len() as f64)
            })
            .collect()
    }

    fn arc_systems(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent {
                continue;
            }
            let Some((sub, over)) = self.subduction(i) else { continue };
            let rate = s.rate_cm_yr;
            let age = (1500.0 / (rate * 10.0).max(5.0)).clamp(5.0, 120.0);
            // Trench: on the subducting plate, at the boundary.
            let t = self.reach(&s.cells, pc::OCEAN_TRENCH_WIDTH_KM / 2.0, |_| true);
            let trench = Self::cells_of(&t, |c, _| self.owner[c as usize] == sub.plate);
            self.push(trench, pc::ocean_trench(rate, s.length_km), Some(i), age);
            if over.continental {
                self.andean_margin(i, s, sub.plate, over.plate, age);
                continue;
            }
            // Wedge → forearc → arc → backarc, stepping into the overriding plate.
            let w1 = pc::rate_scaled(pc::ACCRETIONARY_WEDGE_BASE_WIDTH_KM, pc::ACCRETIONARY_WEDGE_WIDTH_FACTOR, pc::ACCRETIONARY_WEDGE_MAX_MULTIPLIER, rate);
            let w2 = pc::rate_scaled(pc::FOREARC_BASIN_BASE_WIDTH_KM, pc::FOREARC_BASIN_WIDTH_FACTOR, pc::FOREARC_BASIN_MAX_MULTIPLIER, rate);
            let w3 = pc::rate_scaled(pc::VOLCANIC_ARC_BASE_WIDTH_KM, pc::VOLCANIC_ARC_WIDTH_FACTOR, pc::VOLCANIC_ARC_MAX_MULTIPLIER, rate);
            let w4 = pc::rate_scaled(pc::BACKARC_BASIN_BASE_WIDTH_KM, pc::BACKARC_BASIN_WIDTH_FACTOR, pc::BACKARC_BASIN_MAX_MULTIPLIER, rate);
            let backarc = self.plate_area(sub.plate) > pc::BACKARC_BASIN_MIN_PLATE_AREA_KM2 || self.plate_area(over.plate) > pc::BACKARC_BASIN_MIN_PLATE_AREA_KM2;
            let total = w1 + w2 + w3 + if backarc { w4 } else { 0.0 };
            let sources: Vec<Cell> = s.cells.iter().copied().filter(|&c| self.owner[c as usize] == over.plate).collect();
            let m = self.reach(&sources, total, |c| self.owner[c as usize] == over.plate);
            let band = |lo: f64, hi: f64| Self::cells_of(&m, |_, d| d > lo && d <= hi);
            let wedge = Self::cells_of(&m, |_, d| d <= w1);
            let fore = band(w1, w1 + w2);
            let arc = band(w1 + w2, w1 + w2 + w3);
            self.push(wedge, pc::accretionary_wedge(rate, w1), Some(i), age);
            self.push(fore, pc::forearc_basin(s.length_km), Some(i), age);
            self.push(arc, pc::volcanic_arc(rate, s.length_km), Some(i), age);
            if backarc {
                let ba = band(w1 + w2 + w3, total);
                self.push(ba, pc::backarc_basin(s.length_km), Some(i), age * 0.5);
            }
        }
    }

    /// Wedge → forearc → cordillera → (plateau) → retroarc foreland, stepping into a
    /// continental upper plate (see [`pc::ANDEAN_WEDGE_BASE_WIDTH_KM`]). The plateau stands
    /// only where the slab entering the nearest stretch of trench is old, but not very old.
    /// Plateau and foreland are built on continental crust only.
    fn andean_margin(&mut self, i: usize, s: &BoundarySegment, sub: u32, over: u32, age: f64) {
        let rate = s.rate_cm_yr;
        let scaled = |base: f64| pc::rate_scaled(base, pc::ACCRETIONARY_WEDGE_WIDTH_FACTOR, pc::ACCRETIONARY_WEDGE_MAX_MULTIPLIER, rate);
        let (w1, w2, w3, w5) = (scaled(pc::ANDEAN_WEDGE_BASE_WIDTH_KM), scaled(pc::ANDEAN_FOREARC_BASE_WIDTH_KM), scaled(pc::ANDEAN_ARC_BASE_WIDTH_KM), scaled(pc::RETROARC_FORELAND_BASE_WIDTH_KM));
        let w4 = if rate >= pc::ANDEAN_PLATEAU_MIN_RATE_CM_PER_YEAR { scaled(pc::ANDEAN_PLATEAU_BASE_WIDTH_KM) } else { 0.0 };
        let arc_end = w1 + w2 + w3;
        let total = arc_end + 1.3 * w4 + w5;
        let (owner, crust) = (self.owner, self.crust);
        let on = |plate: u32| move |c: Cell| owner[c as usize] == plate;
        let edge = |plate: u32| -> Vec<Cell> { s.cells.iter().copied().filter(|&c| owner[c as usize] == plate).collect() };
        let continental = |c: Cell| crust[c as usize] == CrustType::Continental;
        let m = self.reach(&edge(over), total, on(over));
        // Slab age where it enters the trench, carried inland from the nearest trench cell.
        let slab: Vec<Cell> = edge(sub).into_iter().filter(|&c| !continental(c)).collect();
        let near = self.nearest(&slab, total + self.r * self.grid.spacing_rad(), on(over));
        let slab_age = |c: Cell| near.get(&c).zip(self.age).map(|(&(_, src), a)| f64::from(a[src as usize]));
        let old = |c: Cell| w4 > 0.0 && slab_age(c).is_some_and(|t| (pc::ANDEAN_PLATEAU_MIN_SLAB_AGE_MA..=pc::ANDEAN_PLATEAU_MAX_SLAB_AGE_MA).contains(&t));
        let (wn, grid) = (&self.width_noise, self.grid);
        let swell = |c: Cell| (1.0 + 1.6 * wn.fbm(grid.center(c), 6.0, 3)).clamp(0.7, 1.3);
        let back = |c: Cell| if old(c) { arc_end + w4 * swell(c) } else { arc_end };
        let band = |lo: f64, hi: f64| Self::cells_of(&m, |_, d| d > lo && d <= hi);
        let wedge = Self::cells_of(&m, |_, d| d <= w1);
        let fore = band(w1, w1 + w2);
        let arc = band(w1 + w2, arc_end);
        let plateau = Self::cells_of(&m, |c, d| d > arc_end && d <= back(c) && continental(c));
        let foreland = Self::cells_of(&m, |c, d| d > back(c) && d <= back(c) + w5 && continental(c));
        self.push(foreland, pc::foreland_basin(rate, w5), Some(i), age * 0.5);
        self.push(plateau, pc::andean_plateau(rate, w4), Some(i), age);
        self.push(wedge, pc::accretionary_wedge(rate, w1), Some(i), age);
        self.push(fore, pc::forearc_basin(w2), Some(i), age);
        self.push(arc, pc::volcanic_arc(rate, s.length_km), Some(i), age);
    }

    /// Block uplifts far inland of an Andean margin where the slab runs flat. Today's flat
    /// slabs lie where a ridge or plateau on the down-going plate reaches the trench (the
    /// Juan Fernández Ridge under the Sierras Pampeanas); a long margin with none arriving now
    /// may carry an older one's uplifts farther inland, standing for a history the model
    /// does not run (the Laramide Rockies).
    fn flat_slabs(&mut self, segments: &[BoundarySegment]) {
        let buoyant: Vec<Cell> =
            self.regions.iter().filter(|(_, p)| matches!(p.kind, GeologicProvince::OceanicHotspotTrack | GeologicProvince::OceanicPlateau)).flat_map(|(cells, _)| cells.iter().copied()).collect();
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent {
                continue;
            }
            let Some((sub, over)) = self.subduction(i) else { continue };
            if !over.continental {
                continue;
            }
            let (owner, crust) = (self.owner, self.crust);
            let trench: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == sub.plate).collect();
            let front: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == over.plate).collect();
            if trench.is_empty() || front.is_empty() {
                continue;
            }
            let arriving = self.reach(&buoyant.iter().copied().filter(|&c| owner[c as usize] == sub.plate).collect::<Vec<_>>(), pc::FLAT_SLAB_ARRIVAL_KM, |c| owner[c as usize] == sub.plate);
            let centres: Vec<Cell> = trench.iter().copied().filter(|c| arriving.contains_key(c)).collect();
            let (centres, half_length, near, far, age) = if !centres.is_empty() {
                (centres, pc::FLAT_SLAB_HALF_LENGTH_KM, pc::FLAT_SLAB_NEAR_KM, pc::FLAT_SLAB_FAR_KM, 0.0)
            } else if s.length_km >= pc::FOSSIL_FLAT_SLAB_MIN_MARGIN_KM && self.rng.r#gen::<f64>() < pc::FOSSIL_FLAT_SLAB_PROBABILITY {
                let centre = trench[self.rng.gen_range(0..trench.len())];
                let (h0, h1) = pc::FOSSIL_FLAT_SLAB_HALF_LENGTH_KM;
                let (a0, a1) = pc::FOSSIL_FLAT_SLAB_AGE_MA;
                (vec![centre], h0 + (h1 - h0) * self.rng.r#gen::<f64>(), pc::FOSSIL_FLAT_SLAB_NEAR_KM, pc::FOSSIL_FLAT_SLAB_FAR_KM, a0 + (a1 - a0) * self.rng.r#gen::<f64>())
            } else {
                continue;
            };
            let near_trench = self.nearest(&front, far, |c| owner[c as usize] == over.plate);
            // Far inland straight from the margin too: a bent margin brings its arc near.
            let cells: Vec<Cell> = near_trench
                .iter()
                .filter(|&(&c, &(d, src))| crust[c as usize] == CrustType::Continental && d > near && centres.iter().any(|&k| self.km(src, k) <= half_length))
                .map(|(&c, _)| c)
                .filter(|&c| s.cells.iter().all(|&m| self.km(c, m) > near))
                .collect();
            if cells.is_empty() {
                continue;
            }
            // Over a flat slab now, the arc dies: no slab lies under it at depth to melt.
            if age == 0.0 {
                let arc: BTreeSet<Cell> = self.regions.iter().filter(|(_, p)| p.kind == GeologicProvince::VolcanicArc && p.boundary == Some(i)).flat_map(|(cells, _)| cells.iter().copied()).collect();
                let gap = near_trench.iter().filter(|&(c, &(_, src))| arc.contains(c) && centres.iter().any(|&k| self.km(src, k) <= half_length)).map(|(&c, _)| c).collect::<Vec<Cell>>();
                self.arc_gaps.extend(gap);
            }
            let at = self.grid.center(centres[centres.len() / 2]);
            self.events.push(Event {
                t_ma: age,
                kind: EventKind::FlatSlab,
                at: Place::Point { at },
                magnitude: s.rate_cm_yr,
                causes: vec![],
                note: if age > 0.0 { "a past flat slab lifted these block ranges".into() } else { "a ridge or plateau arriving at the trench flattens the slab".into() },
            });
            self.push(cells, pc::basement_uplift(s.rate_cm_yr, far - near), Some(i), age);
        }
    }

    fn oceanic_overlays(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if s.kind == BoundaryKind::Divergent && !a.continental && !b.continental {
                let r = s.rate_cm_yr;
                let half = if r > pc::SPREADING_RATE_FAST {
                    pc::RIDGE_HALF_WIDTH_FAST_KM
                } else if r > pc::SPREADING_RATE_MEDIUM {
                    pc::RIDGE_HALF_WIDTH_MEDIUM_KM
                } else if r > pc::SPREADING_RATE_SLOW {
                    pc::RIDGE_HALF_WIDTH_SLOW_KM
                } else {
                    pc::RIDGE_HALF_WIDTH_ULTRASLOW_KM
                };
                let cells = Self::cells_of(&self.reach(&s.cells, half, |_| true), |_, _| true);
                self.push(cells, pc::mid_ocean_ridge(r, s.length_km), Some(i), 0.0);
            }
        }
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if s.kind == BoundaryKind::Transform && (!a.continental || !b.continental) {
                let cells = Self::cells_of(&self.reach(&s.cells, pc::FRACTURE_ZONE_HALF_WIDTH_KM, |_| true), |_, _| true);
                let age = (s.length_km * 0.3 / (s.rate_cm_yr * 10.0).max(5.0)).clamp(2.0, 60.0);
                self.push(cells, pc::oceanic_fracture_zone(s.length_km), Some(i), age);
            }
        }
    }

    /// Rifts open between continents, but do not cut across belts already built at a
    /// convergent margin: a short divergent stretch on an arc microplate's edge (PB2002's
    /// Altiplano) is not the East African rift.
    fn continental_rifts(&mut self, segments: &[BoundarySegment]) {
        use GeologicProvince as G;
        let active: std::collections::HashSet<Cell> = self
            .regions
            .iter()
            .filter(|(_, p)| matches!(p.kind, G::CollisionOrogen | G::OrogenicPlateau | G::ForelandBasin | G::VolcanicArc | G::ForearcBasin | G::AccretionaryWedge | G::OceanTrench))
            .flat_map(|(cells, _)| cells.iter().copied())
            .collect();
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Divergent {
                continue;
            }
            let (a, b) = self.sides(i);
            if a.continental && b.continental {
                let half = pc::RIFT_MIN_HALF_WIDTH_KM + self.rng.r#gen::<f64>() * pc::RIFT_HALF_WIDTH_RANGE_KM;
                let cells = Self::cells_of(&self.reach(&s.cells, half, |_| true), |c, _| !active.contains(&c));
                let age = (300.0 / (s.rate_cm_yr * 10.0).max(5.0)).clamp(2.0, 40.0);
                self.push(cells, pc::continental_rift(s.rate_cm_yr, s.length_km), Some(i), age);
            }
        }
    }

    fn large_igneous_provinces(&mut self, probability: f64) {
        let keys: Vec<u32> = self.info.keys().copied().collect();
        for k in keys {
            if self.rng.r#gen::<f64>() >= probability {
                continue;
            }
            let (kind, area, pool) = {
                let i = &self.info[&k];
                if i.kind == CrustType::Continental {
                    (GeologicProvince::ContinentalFloodBasalt, i.cont_area_km2 * pc::CONTINENTAL_FLOOD_BASALT_AREA_FRACTION, i.cont.clone())
                } else {
                    (GeologicProvince::OceanicPlateau, (i.area_km2 - i.cont_area_km2) * pc::OCEANIC_PLATEAU_AREA_FRACTION, i.ocean.clone())
                }
            };
            let area = area.min(pc::LIP_MAX_AREA_KM2);
            let interior: Vec<Cell> = pool.iter().copied().filter(|&c| self.edge_dist_km[c as usize] > 300.0).collect();
            let age = 15.0 + self.rng.r#gen::<f64>() * 235.0;
            if interior.is_empty() || area < 50_000.0 {
                continue;
            }
            let c0 = interior[self.rng.gen_range(0..interior.len())];
            let radius = (area / std::f64::consts::PI).sqrt();
            let crust0 = self.crust[c0 as usize];
            let m = self.reach(&[c0], radius * 1.3, |c| self.owner[c as usize] == k && self.crust[c as usize] == crust0);
            let p0 = self.grid.center(c0);
            let cells = Self::cells_of(&m, |c, d| {
                let b = p0.bearing_to(self.grid.center(c)).to_radians();
                d < radius * (1.0 + 0.25 * (b * 3.0 + 1.0).sin() + 0.1 * (b * 5.0).cos())
            });
            let a = self.area(&cells);
            let mut prov = if kind == GeologicProvince::ContinentalFloodBasalt { pc::continental_flood_basalt(a) } else { pc::oceanic_plateau(a) };
            prov.anchor = Some(p0);
            self.events.push(Event {
                t_ma: age.round(),
                kind: EventKind::LargeIgneousProvince,
                at: Place::Point { at: p0 },
                magnitude: a,
                causes: vec![],
                note: format!("{} erupts", kind_name(kind)),
            });
            self.push(cells, prov, None, age);
        }
    }

    /// A track behind every plume, on the plate passing over it (`plumes`: each plume's
    /// strength at its cell).
    fn hotspot_tracks(&mut self, plumes: &[f32]) {
        for h in self.grid.cells().filter(|&c| plumes[c as usize] > 0.0) {
            let k = self.owner[h as usize];
            let oceanic = self.crust[h as usize] == CrustType::Oceanic;
            let (t_span, max_len, half_w) = if oceanic {
                (pc::HOTSPOT_OCEANIC_MIN_AGE_MA + self.rng.r#gen::<f64>() * pc::HOTSPOT_OCEANIC_AGE_RANGE_MA, pc::HOTSPOT_OCEANIC_MAX_LENGTH_KM, pc::HOTSPOT_OCEANIC_HALF_WIDTH_KM)
            } else {
                (pc::HOTSPOT_CONTINENTAL_MIN_AGE_MA + self.rng.r#gen::<f64>() * pc::HOTSPOT_CONTINENTAL_AGE_RANGE_MA, pc::HOTSPOT_CONTINENTAL_MAX_LENGTH_KM, pc::HOTSPOT_CONTINENTAL_HALF_WIDTH_KM)
            };
            let Some(plate) = self.plates.table.get(Key(u64::from(k))) else { continue };
            let ph = self.grid.center(h);
            let speed_km_myr = plate.velocity_km_per_myr(ph, self.r).norm();
            let length = (speed_km_myr * t_span).min(max_len);
            if length < pc::HOTSPOT_MIN_VISIBLE_LENGTH_KM || speed_km_myr <= 0.0 {
                continue;
            }
            // Volcanoes formed t Myr ago have since ridden the plate's rotation away from
            // the fixed hotspot, so the track is the hotspot carried forward by the plate.
            let t_len = length / speed_km_myr;
            let step_myr = (self.grid.spacing_rad() * 0.5 * self.r / speed_km_myr).max(1e-3);
            let mut track = vec![h];
            let mut t = step_myr;
            while t <= t_len {
                let q = ph.rotate_about(plate.euler_pole, (plate.rate_deg_per_myr * t).to_radians());
                let c = self.grid.locate(q);
                if self.owner[c as usize] != k {
                    break;
                }
                if track.last() != Some(&c) {
                    track.push(c);
                }
                t += step_myr;
            }
            let cells = Self::cells_of(&self.reach(&track, half_w, |_| true), |_, _| true);
            let mut prov = if oceanic { pc::oceanic_hotspot_track(length) } else { pc::continental_hotspot_track(length) };
            prov.anchor = Some(ph);
            self.events.push(Event {
                t_ma: (t_len * 10.0).round() / 10.0,
                kind: EventKind::HotspotTrack,
                at: Place::Point { at: ph },
                magnitude: length,
                causes: vec![],
                note: "hotspot track begins; active end is the youngest".into(),
            });
            self.push(cells, prov, None, t_len);
        }
    }
}

fn kind_name(k: GeologicProvince) -> &'static str {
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
    let Plates { grid, plates, crust, age, segments, plumes, upwellings, boundary_age, past, radius_km, relief } = *on;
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
mod tests {
    use super::*;
    use geoforge_core::grid::{AnyGrid, GridSpec};

    const R: f64 = 6371.0;

    /// Two plates meeting at the prime meridian within 60° of the equator, in a still ocean
    /// plate, each carrying a continent across it within 55° of the equator (the eastern one
    /// 90° wide, the western 40°): the western plate drives east into the eastern at `cm_yr`
    /// on the equator (negative: they part).
    struct World {
        grid: AnyGrid,
        plates: Partition<Plate>,
        crust: Vec<CrustType>,
    }

    fn world(cm_yr: f64) -> World {
        world_with(cm_yr, 60.0, |lat, lon| lat.abs() < 55.0 && (-40.0..90.0).contains(&lon))
    }

    /// As [`world`], the western plate reaching `west_lat` from the equator and continents
    /// where `continental` (latitude, longitude).
    fn world_with(cm_yr: f64, west_lat: f64, continental: impl Fn(f64, f64) -> bool) -> World {
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let ll = |c: Cell| grid.center(c).to_lat_lon();
        let owner: Vec<u32> = grid
            .cells()
            .map(|c| {
                let l = ll(c);
                match (l.lat_deg.abs(), l.lon_deg) {
                    (lat, lon) if lat < 60.0 && (0.0..100.0).contains(&lon) => 1,
                    (lat, lon) if lat < west_lat && (-60.0..0.0).contains(&lon) => 2,
                    _ => 3,
                }
            })
            .collect();
        let crust = grid
            .cells()
            .map(|c| {
                let l = ll(c);
                if continental(l.lat_deg, l.lon_deg) { CrustType::Continental } else { CrustType::Oceanic }
            })
            .collect();
        let mut table = Table::new();
        let deg_per_myr = cm_yr * 10.0 / R;
        for (k, rate, lon) in [(1u64, 0.0, 45.0), (2, deg_per_myr.to_degrees(), -30.0), (3, 0.0, 180.0)] {
            table.insert(Key(k), Plate { name: format!("P{k}"), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: rate, seed_point: UnitVec3::from_lat_lon(0.0, lon) });
        }
        World { plates: Partition { owner: Field::from_values(grid.spec(), owner), table }, grid, crust }
    }

    /// The geology of `w`, every edge having run 40 Myr.
    fn geology(w: &World, blocks: Option<&Partition<Block>>) -> Built {
        geology_aged(w, blocks, Some(40.0))
    }

    /// The geology of `w`, every edge having run `age` Myr (drawn when `None`).
    fn geology_aged(w: &World, blocks: Option<&Partition<Block>>, age: Option<f32>) -> Built {
        geology_floored(w, blocks, age, None)
    }

    /// As [`geology_aged`], all ocean floor `floor_ma` old (unknown when `None`).
    fn geology_floored(w: &World, blocks: Option<&Partition<Block>>, age: Option<f32>, floor_ma: Option<f32>) -> Built {
        let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
        let given = age.map(|a| vec![a; w.grid.len()]);
        let floor = floor_ma.map(|a| vec![a; w.grid.len()]);
        build(
            &Plates {
                grid: &w.grid,
                plates: &w.plates,
                crust: &w.crust,
                age: floor.as_deref(),
                segments: &segments,
                plumes: None,
                upwellings: None,
                boundary_age: given.as_deref(),
                past: None,
                radius_km: R,
                relief: 1.0,
            },
            &Seeds { provinces: 1, blocks: 2 },
            blocks,
            &GeologyParams::default(),
        )
    }

    fn kind_at(b: &Built, c: Cell) -> Option<GeologicProvince> {
        b.provinces.row_at(c).map(|p| p.kind)
    }

    /// The eastern continent cut into blocks by `which`, each block a row.
    fn blocks_by(w: &World, which: impl Fn(f64, f64) -> u32, rows: &[Block]) -> Partition<Block> {
        let owner = w
            .grid
            .cells()
            .map(|c| {
                let l = w.grid.center(c).to_lat_lon();
                if w.crust[c as usize] == CrustType::Continental && l.lon_deg >= 0.0 { which(l.lat_deg, l.lon_deg) } else { 0 }
            })
            .collect();
        let mut table = Table::new();
        for (i, r) in rows.iter().enumerate() {
            table.insert(Key(i as u64 + 1), r.clone());
        }
        Partition { owner: Field::from_values(w.grid.spec(), owner), table }
    }

    /// Share of the cells within `km` of the line where `f` changes sign, between 25°E and
    /// 80°E, that are of `kind`.
    fn share_near(w: &World, b: &Built, kind: GeologicProvince, f: impl Fn(f64, f64) -> f64, km: f64) -> f64 {
        let cells: Vec<Cell> = w
            .grid
            .cells()
            .filter(|&c| {
                let l = w.grid.center(c).to_lat_lon();
                (25.0..80.0).contains(&l.lon_deg) && l.lat_deg.abs() < 45.0 && f(l.lat_deg, l.lon_deg).abs() * 111.0 < km
            })
            .collect();
        cells.iter().filter(|&&c| kind_at(b, c) == Some(kind)).count() as f64 / cells.len() as f64
    }

    fn uplift_cells(w: &World, b: &Built) -> Vec<Cell> {
        w.grid.cells().filter(|&c| kind_at(b, c) == Some(GeologicProvince::BasementUplift)).collect()
    }

    /// Share of the cells in a box (latitudes, longitudes) raised by the push, as ranges or a
    /// plateau.
    fn raised_share(w: &World, b: &Built, lat: std::ops::Range<f64>, lon: std::ops::Range<f64>) -> f64 {
        let cells: Vec<Cell> = w
            .grid
            .cells()
            .filter(|&c| {
                let l = w.grid.center(c).to_lat_lon();
                lat.contains(&l.lat_deg) && lon.contains(&l.lon_deg)
            })
            .collect();
        let raised = cells.iter().filter(|&&c| matches!(kind_at(b, c), Some(GeologicProvince::BasementUplift | GeologicProvince::OrogenicPlateau))).count();
        raised as f64 / cells.len() as f64
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-006"))]
    fn sutures_follow_block_boundaries() {
        // A quiet world (no push): blocks split north and south at the equator.
        let w = world(0.0);
        let halves = blocks_by(&w, |lat, _| if lat >= 0.0 { 1 } else { 2 }, &[blocks::terrane(1200.0), blocks::terrane(800.0)]);
        let b = geology(&w, Some(&halves));
        let on_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |lat, _| lat, 150.0);
        let off_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |lat, _| lat - 25.0, 150.0);
        assert!(on_seam > 0.4 && on_seam > 2.0 * off_seam, "belts along the seam: {on_seam:.2} on it, {off_seam:.2} away");
        // As old as the younger block.
        assert!(b.timeline.events.rows.values().any(|e| e.kind == EventKind::PaleoOrogeny && e.t_ma == 800.0));
        // The generated blocks come back as they were given.
        assert_eq!(b.blocks, halves);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-007"))]
    fn edited_blocks_feed_back() {
        let w = world(5.0);
        let generated = geology(&w, None);
        assert!(!generated.blocks.table.rows.is_empty());
        // Edited: a seam along 50°E instead, and the block nearer the collision made weak.
        let edited = blocks_by(&w, |_, lon| if lon < 50.0 { 1 } else { 2 }, &[blocks::terrane(300.0), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 }]);
        let b = geology(&w, Some(&edited));
        let near_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |_, lon| lon - 50.0, 150.0);
        assert!(near_seam > 0.3, "sutures on the edited seam: {near_seam:.2}");
        let lon = |c: Cell| w.grid.center(c).to_lat_lon().lon_deg;
        let up = uplift_cells(&w, &b);
        assert!(!up.is_empty() && up.iter().all(|&c| lon(c) < 50.0), "ranges only on the weak edited block");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-001"))]
    fn the_push_raises_weak_ground() {
        let w = world(5.0);
        let b = geology(&w, None);
        let up = uplift_cells(&w, &b);
        let lon = |c: Cell| w.grid.center(c).to_lat_lon().lon_deg;
        assert!(up.len() > 20, "{} cells of inland ranges", up.len());
        // On the pushed (upper) plate, inland of the collision belt, and on weak ground only.
        assert!(up.iter().all(|&c| w.plates.owner.values[c as usize] == 1 && lon(c) > 2.0));
        for &c in &up {
            let row = b.blocks.row_at(c).unwrap();
            assert!(row.kind != BlockKind::Craton);
        }
        assert!(b.timeline.events.rows.values().any(|e| e.kind == EventKind::InlandUplift));
        // A harder push raises the ranges higher (both too slow for a plateau).
        let mean_intensity = |b: &Built| {
            let rows: Vec<f64> = b.provinces.table.rows.values().filter(|p| p.kind == GeologicProvince::BasementUplift).map(|p| p.elevation_intensity).collect();
            rows.iter().sum::<f64>() / rows.len().max(1) as f64
        };
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let (slow, fast) = (geology(&world(1.5), Some(&weak)), geology(&world(2.0), Some(&weak)));
        assert!(mean_intensity(&fast) > mean_intensity(&slow), "{} vs {}", mean_intensity(&fast), mean_intensity(&slow));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-002"))]
    fn cratons_stay_low() {
        // However hard the push and however weak its strength reads, a craton does not rise.
        let w = world(9.0);
        let craton = blocks_by(&w, |_, _| 1, &[Block { kind: BlockKind::Craton, age_ma: 3000.0, strength: 0.0 }]);
        assert_eq!(raised_share(&w, &geology(&w, Some(&craton)), -60.0..60.0, 0.0..100.0), 0.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-003"))]
    fn no_push_no_ranges() {
        // Plates parting, or standing still: nothing pushes, nothing rises, however weak.
        for cm_yr in [0.0, -5.0] {
            let w = world(cm_yr);
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            assert!(uplift_cells(&w, &geology(&w, Some(&weak))).is_empty(), "{cm_yr} cm/yr");
        }
        // Pushed, the same ground rises only within reach of the edge.
        let w = world(5.0);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let reach_deg = 4.0 * pc::push_reach_km(5.0, true) / 111.0;
        assert!(uplift_cells(&w, &geology(&w, Some(&weak))).iter().all(|&c| w.grid.center(c).to_lat_lon().lon_deg < reach_deg));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-004"))]
    fn ranges_fade_with_the_push() {
        // One weak terrane pushed from its western edge: along the equator the range is
        // highest nearest the edge and falls away eastward, in many small steps.
        let w = world(5.0);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology(&w, Some(&weak));
        let mut row: Vec<(f64, f64)> = uplift_cells(&w, &b)
            .into_iter()
            .filter(|&c| w.grid.center(c).to_lat_lon().lat_deg.abs() < 1.5)
            .map(|c| (w.grid.center(c).to_lat_lon().lon_deg, b.provinces.row_at(c).unwrap().elevation_intensity))
            .collect();
        row.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert!(row.len() > 5, "{row:?}");
        assert!(row.windows(2).all(|p| p[1].1 <= p[0].1 + 1e-9), "falls away from the edge: {row:?}");
        let (near, far) = (row[0].1, row[row.len() - 1].1);
        assert!(far < 0.25 * near, "fades out: {near} near the edge, {far} at its end");
        let steps = row.windows(2).filter(|p| p[1].1 < p[0].1).count();
        assert!(steps >= 5, "graded, not one height: {steps} steps");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-005"))]
    fn a_hard_squeeze_makes_a_plateau() {
        // A fast collision into weak ground thickens it into a plateau behind the front range,
        // on the upper plate only; a slow one raises ranges and no plateau.
        let plateau = |cm_yr: f64| {
            let w = world(cm_yr);
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            let b = geology(&w, Some(&weak));
            let cells: Vec<f64> = w.grid.cells().filter(|&c| kind_at(&b, c) == Some(GeologicProvince::OrogenicPlateau)).map(|c| w.grid.center(c).to_lat_lon().lon_deg).collect();
            (cells, raised_share(&w, &b, -20.0..20.0, 2.0..8.0))
        };
        let (fast, _) = plateau(5.0);
        assert!(fast.len() > 20 && fast.iter().all(|&lon| lon > 0.0), "{} plateau cells", fast.len());
        let (slow, raised) = plateau(1.5);
        assert!(slow.is_empty() && raised > 0.2, "{} plateau cells, {raised:.2} raised", slow.len());
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-006"))]
    fn cratons_pass_the_push_on() {
        // A craton between 10°E and 30°E carries the push to the weak ground beyond it, which
        // the same width of weak ground would have soaked up.
        let w = world(5.0);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let strip = blocks_by(&w, |_, lon| if (10.0..30.0).contains(&lon) { 2 } else { 1 }, &[blocks::terrane(300.0), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 }]);
        let beyond = |b: &Built| raised_share(&w, b, -20.0..20.0, 31.0..36.0);
        let (through_weak, through_craton) = (beyond(&geology(&w, Some(&weak))), beyond(&geology(&w, Some(&strip))));
        assert!(through_weak < 0.1 && through_craton > 0.5, "raised beyond 30°E: {through_weak:.2} through weak ground, {through_craton:.2} through a craton");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-007"))]
    fn a_push_bears_ahead_of_its_front() {
        // The western plate reaches only 15° from the equator: its front pushes east, ahead of
        // itself, and not north or south past its ends.
        let w = world_with(5.0, 15.0, |lat, lon| (lon < 0.0 && lat.abs() < 15.0 && lon > -40.0) || (lon >= 0.0 && lat.abs() < 55.0 && lon < 90.0));
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology(&w, Some(&weak));
        let (ahead, beside) = (raised_share(&w, &b, -5.0..5.0, 8.0..14.0), raised_share(&w, &b, 25.0..32.0, 1.0..5.0));
        assert!(ahead > 0.8 && beside < 0.2, "raised {ahead:.2} ahead of the front, {beside:.2} beside its end");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-001"))]
    fn collisions_stop_where_ocean_goes_down() {
        // The western plate's continent reaches 42° from the equator, its ocean floor beyond:
        // the front range stands facing the continent, not facing the ocean floor.
        let w = world_with(5.0, 60.0, |lat, lon| (lon < 0.0 && lat.abs() < 42.0 && lon > -40.0) || (lon >= 0.0 && lat.abs() < 55.0 && lon < 90.0));
        let b = geology(&w, None);
        let range = |lat: std::ops::Range<f64>| {
            let cells: Vec<Cell> = w.grid.cells().filter(|&c| lat.contains(&w.grid.center(c).to_lat_lon().lat_deg.abs()) && (0.0..3.0).contains(&w.grid.center(c).to_lat_lon().lon_deg)).collect();
            cells.iter().filter(|&&c| kind_at(&b, c) == Some(GeologicProvince::CollisionOrogen)).count() as f64 / cells.len() as f64
        };
        let (facing_continent, facing_ocean) = (range(0.0..30.0), range(48.0..54.0));
        assert!(facing_continent > 0.8 && facing_ocean == 0.0, "front range: {facing_continent:.2} facing the continent, {facing_ocean:.2} facing ocean floor");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-004"))]
    fn island_arcs_ride_over_ocean_floor() {
        // Two ocean plates converge at 5 cm/yr, the eastern floor 100 Myr old and the western
        // 20: bare, the older eastern floor sinks; with islands on every third row near the
        // edge, the eastern plate stays up over the younger floor.
        let trench_on = |islands: bool| {
            let w = world_with(5.0, 60.0, |lat, lon| islands && (0.0..4.0).contains(&lon) && (lat / 2.0).floor().rem_euclid(3.0) == 0.0);
            let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
            let floor: Vec<f32> = w.grid.cells().map(|c| if w.plates.owner.values[c as usize] == 1 { 100.0 } else { 20.0 }).collect();
            let b = build(
                &Plates {
                    grid: &w.grid,
                    plates: &w.plates,
                    crust: &w.crust,
                    age: Some(&floor),
                    segments: &segments,
                    plumes: None,
                    upwellings: None,
                    boundary_age: None,
                    past: None,
                    radius_km: R,
                    relief: 1.0,
                },
                &Seeds { provinces: 1, blocks: 2 },
                None,
                &GeologyParams::default(),
            );
            let trench = |plate: u32| w.grid.cells().filter(|&c| w.plates.owner.values[c as usize] == plate && kind_at(&b, c) == Some(GeologicProvince::OceanTrench)).count();
            (trench(1), trench(2))
        };
        let ((east_bare, west_bare), (east_isl, west_isl)) = (trench_on(false), trench_on(true));
        assert!(east_bare > 10 && west_bare == 0, "bare: trench cells {east_bare} east, {west_bare} west");
        assert!(west_isl > 10 && east_isl == 0, "islands east: trench cells {east_isl} east, {west_isl} west");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-002"))]
    fn front_ranges_follow_the_local_convergence() {
        // The western plate turns about the pole: it converges at 5 cm/yr on the equator and
        // ~3.5 cm/yr at 45°, and the front range is built from the rate where it stands.
        let w = world(5.0);
        let b = geology(&w, None);
        let rate = |lat: f64| b.provinces.row_at(w.grid.locate(UnitVec3::from_lat_lon(lat, 1.0))).map(|p| (p.kind, p.convergence_rate_cm_yr));
        let (Some((GeologicProvince::CollisionOrogen, equator)), Some((GeologicProvince::CollisionOrogen, north))) = (rate(0.0), rate(45.0)) else { panic!("{:?} {:?}", rate(0.0), rate(45.0)) };
        assert!(equator >= 4.5 && north <= 4.0, "{equator} cm/yr on the equator, {north} at 45°N");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-001"))]
    fn squeezed_crust_thickens() {
        // A collision into weak ground thickens the upper plate's crust behind its front,
        // most near it; the lower plate's and the far interior's stay as they were; ocean
        // crust is thin.
        let w = world(5.0);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology(&w, Some(&weak));
        let at = |lon: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize]);
        let base = geoforge_crust::continental_km(300.0);
        assert!(at(4.0) > base + 10.0 && at(4.0) > at(20.0) && at(20.0) >= at(60.0), "{} near, {} farther, {} far", at(4.0), at(20.0), at(60.0));
        assert!((at(-20.0) - geoforge_crust::continental_km(0.0)).abs() < 1.0 && (at(120.0) - geoforge_crust::OCEAN_KM).abs() < 1e-6, "{} lower plate, {} ocean", at(-20.0), at(120.0));
        // Past 70 km the root founders.
        let fast = geology(&world(20.0), Some(&weak));
        assert!(fast.thickness.iter().all(|&t| f64::from(t) <= geoforge_crust::MAX_KM) && f64::from(fast.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize]) > at(4.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-002"))]
    fn advancing_plates_thicken_their_margin() {
        // Ocean floor sinks under a continent at 5 cm/yr: with the continent standing still,
        // its margin keeps its crust; advancing on the trench at 3 cm/yr, it thickens.
        let margin = |advance: f64| {
            let mut w = world_with(5.0 - advance, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
            let deg_per_myr = (-advance * 10.0 / R).to_degrees();
            w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            let b = geology(&w, Some(&weak));
            f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize])
        };
        let base = geoforge_crust::continental_km(300.0);
        assert!(margin(0.0) < base + 1.0 && margin(3.0) > base + 3.0, "{} standing, {} advancing, {base} base", margin(0.0), margin(3.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-010"))]
    fn retreating_plates_stretch_their_backarc() {
        // Ocean floor sinks under a continent at 5 cm/yr: with the continent standing still its
        // back-arc keeps its crust; pulling away from the trench at 3 cm/yr, the back-arc thins
        // while the forearc and the far interior stay as they were.
        let crust_at = |retreat: f64| {
            let mut w = world_with(5.0 + retreat, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
            let deg_per_myr = (retreat * 10.0 / R).to_degrees();
            w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            let b = geology_floored(&w, Some(&weak), Some(40.0), Some(70.0));
            let at = |lon: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize]);
            (at(1.0), at(6.0), at(30.0))
        };
        let ((fore0, back0, far0), (fore3, back3, far3)) = (crust_at(0.0), crust_at(3.0));
        assert!(back3 < back0 - 2.0, "back-arc {back3:.1} km pulling away, {back0:.1} standing");
        assert!((fore3 - fore0).abs() < 0.5 && (far3 - far0).abs() < 0.1, "forearc {fore3:.1} / {fore0:.1}, far {far3:.1} / {far0:.1}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-011"))]
    fn backarcs_open_over_one_episode() {
        // A continent pulling away from its trench at 3 cm/yr: a trench younger than an episode
        // stretches its back-arc less the younger it is; older ones all stretch it as one does.
        let back = |edge_ma: f32| {
            let mut w = world_with(8.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
            let deg_per_myr = (3.0 * 10.0 / R).to_degrees();
            w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            let b = geology_floored(&w, Some(&weak), Some(edge_ma), Some(70.0));
            f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 6.0)) as usize])
        };
        let (young, episode, old) = (back(5.0), back(pc::BACKARC_EPISODE_MYR as f32), back(200.0));
        assert!(young > episode + 1.0, "{young:.1} km behind a 5 Myr trench, {episode:.1} behind one an episode old");
        assert!((old - episode).abs() < 0.1, "{old:.1} km behind a 200 Myr trench, {episode:.1} behind one an episode old");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-007"))]
    fn young_slabs_anchor_less() {
        // A continent advancing at 3 cm/yr on a trench where ocean floor sinks at 5: over old,
        // thick slab its margin thickens; over young, buoyant slab it hardly does.
        let margin = |floor_ma: f32| {
            let mut w = world_with(2.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
            let deg_per_myr = (-3.0 * 10.0 / R).to_degrees();
            w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
            let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
            let b = geology_floored(&w, Some(&weak), Some(40.0), Some(floor_ma));
            f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize])
        };
        let base = geoforge_crust::continental_km(300.0);
        assert!(margin(70.0) > base + 3.0 && margin(10.0) < base + 0.5, "{} over old slab, {} over young, {base} base", margin(70.0), margin(10.0));
        assert!(pc::slab_anchor(10.0) == 0.0 && pc::slab_anchor(70.0) == 1.0 && pc::slab_anchor(40.0) > 0.3 && pc::slab_anchor(40.0) < 0.7);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-008"))]
    fn slabs_shorten_most_at_their_middle() {
        // A continent advancing at 3 cm/yr on a trench 12 000 km long over old slab: its
        // margin thickens most mid-slab and hardly within a few hundred km of the slab's ends.
        let mut w = world_with(2.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
        let deg_per_myr = (-3.0 * 10.0 / R).to_degrees();
        w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology_floored(&w, Some(&weak), Some(40.0), Some(70.0));
        let at = |lat: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(lat, 4.0)) as usize]);
        let base = geoforge_crust::continental_km(300.0);
        assert!(at(0.0) > base + 3.0 && at(51.0) - base < 0.5 * (at(0.0) - base), "{} mid-slab, {} by its end, {base} base", at(0.0), at(51.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-009"))]
    fn slab_pushes_reach_less_far() {
        // An ocean slab couples to the plate over it more weakly than a collision, and its
        // push fades within a belt a few hundred km wide.
        assert!(pc::push_reach_km(8.0, false) < pc::push_reach_km(2.0, true) && pc::push_reach_km(8.0, false) <= 600.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-002"))]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-003"))]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-004"))]
    fn plumes_leave_tracks() {
        // Two plumes under the western plate, moving east at 12 cm/yr: one under its ocean,
        // one under its continent. Each leaves a track anchored on it, and the given plumes
        // stand in for drawn ones.
        let w = world(12.0);
        let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
        let at = [w.grid.locate(UnitVec3::from_lat_lon(20.0, -50.0)), w.grid.locate(UnitVec3::from_lat_lon(-20.0, -25.0))];
        let mut given = vec![0.0f32; w.grid.len()];
        for c in at {
            given[c as usize] = 1.0;
        }
        let b = build(
            &Plates {
                grid: &w.grid,
                plates: &w.plates,
                crust: &w.crust,
                age: None,
                segments: &segments,
                plumes: Some(&given),
                upwellings: None,
                boundary_age: None,
                past: None,
                radius_km: R,
                relief: 1.0,
            },
            &Seeds { provinces: 1, blocks: 2 },
            None,
            &GeologyParams::default(),
        );
        assert_eq!(b.plumes, given);
        for (c, kind) in at.into_iter().zip([GeologicProvince::OceanicHotspotTrack, GeologicProvince::ContinentalHotspotTrack]) {
            assert!(b.provinces.table.rows.values().any(|p| p.kind == kind && p.anchor == Some(w.grid.center(c))), "{kind:?}");
        }
        // Drawn, a world Earth's size has about forty, and two upwellings at opposite ends.
        let drawn = geology(&w, None);
        assert!((35..=40).contains(&drawn.plumes.iter().filter(|&&v| v > 0.0).count()));
        let ups: Vec<UnitVec3> = w.grid.cells().filter(|&c| drawn.upwellings[c as usize] > 0.0).map(|c| w.grid.center(c)).collect();
        assert!(ups.len() == 2 && ups[0].angle_to(ups[1]).to_degrees() > 176.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-008"))]
    fn painted_belts_become_old_belts() {
        // Still plates; a belt painted from 20°E to 40°E across a terrane.
        let w = world(0.0);
        let painted = blocks_by(&w, |_, lon| if (20.0..40.0).contains(&lon) { 2 } else { 1 }, &[blocks::terrane(300.0), blocks::belt(60.0)]);
        let b = geology(&w, Some(&painted));
        let belt: Vec<Cell> = w.grid.cells().filter(|&c| painted.owner.values[c as usize] == 2).collect();
        let old = belt.iter().filter(|&&c| b.provinces.row_at(c).is_some_and(|p| p.kind == GeologicProvince::PaleoOrogen && p.age_ma == 60.0)).count();
        assert!(old * 10 >= belt.len() * 9, "{old} of {}", belt.len());
        // No suture runs along a belt's edges.
        assert!(b.timeline.events.rows.values().all(|e| !e.note.starts_with("two old blocks welded")));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-003"))]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-004"))]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-005"))]
    fn edge_ages_set_the_shortening() {
        // The same collision run 20 and 60 Myr: the longer adds more crust behind its front.
        let w = world(5.0);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let added = |b: &Built| w.grid.cells().filter(|&c| w.plates.owner.values[c as usize] == 1).map(|c| f64::from(b.thickness[c as usize]) * w.grid.area_sr(c)).sum::<f64>();
        let (young, old) = (geology_aged(&w, Some(&weak), Some(20.0)), geology_aged(&w, Some(&weak), Some(60.0)));
        assert!(added(&old) > added(&young) * 1.01, "{} after 60 Myr, {} after 20", added(&old), added(&young));
        assert!(young.boundary_age.iter().all(|&t| t == 20.0));
        // Given on a third of an edge's cells (a neighbouring pair's, met at a triple
        // junction), an age is not the edge's; on two-thirds it is.
        let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
        let on_share = |k: usize| {
            let mut given = vec![0.0f32; w.grid.len()];
            for s in &segments {
                for (j, &c) in s.cells.iter().enumerate() {
                    if j % 3 < k {
                        given[c as usize] = 10.0;
                    }
                }
            }
            edge_ages(&segments, Some(&given), 1)
        };
        assert!(on_share(1).iter().zip(&segments).filter(|(_, s)| s.cells.len() >= 6).all(|(&t, _)| t == geoforge_crust::EDGE_AGE_UNKNOWN_MYR));
        assert!(on_share(2).iter().all(|&t| t == 10.0));
        // Drawn, every convergent edge between the same two plates has run as long, within
        // the range.
        let drawn = geology_aged(&w, Some(&weak), None);
        let mut by_pair: BTreeMap<(u64, u64), Vec<f32>> = BTreeMap::new();
        for s in segments.iter().filter(|s| s.kind == BoundaryKind::Convergent) {
            by_pair.entry((s.a.0.min(s.b.0), s.a.0.max(s.b.0))).or_default().extend(s.cells.iter().map(|&c| drawn.boundary_age[c as usize]));
        }
        assert!(!by_pair.is_empty());
        for ages in by_pair.values() {
            let (lo, hi) = pc::EDGE_AGE_MYR;
            assert!(ages.iter().all(|&t| (lo..hi).contains(&f64::from(t)) && t == ages[0]), "{ages:?}");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-006"))]
    fn no_magma_over_a_flat_slab() {
        // Ocean floor sinks eastward under a continent at 6 cm/yr; a plume's track rides it to
        // the trench at the equator, flattening the slab there: the arc above loses its magma,
        // and the arc far from the track keeps it.
        let w = world_with(6.0, 60.0, |_, lon| (0.0..90.0).contains(&lon));
        let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
        let ages = vec![40.0f32; w.grid.len()];
        let build_with = |plume: bool| {
            let mut plumes = vec![0.0f32; w.grid.len()];
            if plume {
                plumes[w.grid.locate(UnitVec3::from_lat_lon(0.0, -6.0)) as usize] = 1.0;
            }
            build(
                &Plates {
                    grid: &w.grid,
                    plates: &w.plates,
                    crust: &w.crust,
                    age: None,
                    segments: &segments,
                    plumes: Some(&plumes),
                    upwellings: None,
                    boundary_age: Some(&ages),
                    past: None,
                    radius_km: R,
                    relief: 1.0,
                },
                &Seeds { provinces: 1, blocks: 2 },
                None,
                &GeologyParams::default(),
            )
        };
        let (flat, steep) = (build_with(true), build_with(false));
        let arc: Vec<Cell> = w.grid.cells().filter(|&c| steep.provinces.row_at(c).is_some_and(|p| p.kind == GeologicProvince::VolcanicArc)).collect();
        let lat = |c: Cell| w.grid.center(c).to_lat_lon().lat_deg.abs();
        let lost = |keep: &dyn Fn(f64) -> bool| {
            let cells: Vec<Cell> = arc.iter().copied().filter(|&c| keep(lat(c))).collect();
            cells.iter().map(|&c| f64::from(steep.thickness[c as usize] - flat.thickness[c as usize])).sum::<f64>() / cells.len().max(1) as f64
        };
        let (over, beyond) = (lost(&|l| l < 3.0), lost(&|l| l > 30.0));
        assert!(over > geoforge_crust::arc_km(6.0, 40.0) * 0.6 && beyond.abs() < 0.5, "the flat slab takes {over:.1} km over it, {beyond:.1} far from it ({} arc cells)", arc.len());
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-009"))]
    fn geology_compiles_the_past() {
        use geoforge_products::history::{EventKind, EventProperties, Geometry, PastEvent, PastEvents, TerraneOrigin};
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(1), "Test");
        let ctx = RunContext { root_seed: geoforge_core::seed::Seed(7), body: &body, grid: &grid };
        let mut all = Products::new();
        all.extend(geoforge_tectonics::Tectonics::run(&ctx, &all, &Default::default()).unwrap());
        let tectonics = all.clone();
        let drawn = Geology::run(&ctx, &tectonics, &GeologyParams::default()).unwrap();
        assert!(drawn.past_events().is_some_and(|p| !p.features.is_empty()), "a past drawn to edit");
        assert_eq!(drawn.past_events(), Geology::run(&ctx, &tectonics, &GeologyParams::default()).unwrap().past_events(), "the same past each time");
        let mut none = tectonics.clone();
        none.insert(ProductData::PastEvents(PastEvents::default()));
        let first = Geology::run(&ctx, &none, &GeologyParams::default()).unwrap();
        assert!(first.stretching().unwrap().values.iter().all(|&b| b == 1.0), "nothing stretched");
        let (blocks, crust) = (first.blocks().unwrap(), &tectonics.crust_type().unwrap().values);
        let c = grid.cells().find(|&c| crust[c as usize] == CrustType::Continental && blocks.row_at(c).is_some_and(|b| b.kind != BlockKind::Craton)).unwrap();
        let own = blocks.row_at(c).unwrap().age_ma;
        assert!((f64::from(first.thermotectonic_age().unwrap().values[c as usize]) - own).abs() < 1e-3, "no events: the block's age");
        let ll = grid.center(c).to_lat_lon();
        let head = PastEvent {
            geometry: Geometry::MultiPoint { coordinates: vec![[ll.lon_deg, ll.lat_deg]] },
            properties: EventProperties { name: String::new(), kind: EventKind::Terrane { age_ma: 10.0, origin: TerraneOrigin::Arc, radius_km: 300.0 } },
        };
        let mut edited = tectonics.clone();
        edited.insert(ProductData::PastEvents(PastEvents { features: vec![head] }));
        let second = Geology::run(&ctx, &edited, &GeologyParams::default()).unwrap();
        assert!((second.thermotectonic_age().unwrap().values[c as usize] - 10.0).abs() < 1e-3, "edited events compile");
        assert!(second.past_events().is_none(), "the given past is kept");
        let mut given = edited;
        given.insert(ProductData::ThermotectonicAge(Field::from_values(grid.spec(), vec![5.0; grid.len()])));
        assert!(Geology::run(&ctx, &given, &GeologyParams::default()).unwrap().thermotectonic_age().is_none(), "a given age stands");
    }
}
