//! Tectonics layer: plates, crust type, crust age and the inferred tectonic timeline.
//!
//! Plate geometry is a faithful port of geoforge v1 Stages 1.1–1.3 (same seed, same plates on
//! the same grid; see `tests/v1_parity.rs`). Motion, boundaries, crust and areas are
//! corrected and extended as described in each module.

pub mod boundaries;
pub mod crust;
pub mod electrostatic;
pub mod motion;
pub mod partition;

use crate::boundaries::BoundaryParams;
use crate::crust::CrustMode;
use crate::partition::{IslandStats, RefineParams};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::history::PastEvents;
use geoforge_products::surface::{CrustType, Plate};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use rand::SeedableRng;
use rand::rngs::StdRng;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TectonicsParams {
    pub plate_count: usize,
    /// How strongly a seed's electrostatic charge sets its plate's size: cells go to the seed
    /// minimising `distance / charge^size_weighting`. 0 reproduces v1 exactly (charge only
    /// affects where seeds settle); the default is tuned so plate sizes follow Earth's.
    pub size_weighting: f64,
    pub refine: RefineParams,
    pub min_speed_cm_yr: f64,
    pub max_speed_cm_yr: f64,
    pub boundaries: BoundaryParams,
    pub crust: CrustMode,
    /// How plates are made: run forward (the default) or drawn as a partition.
    pub method: PlateMethod,
    /// The forward run, when [`PlateMethod::Drift`] makes the plates.
    pub drift: geoforge_drift::DriftParams,
}

/// How a world's plates are made. Edits of a run's world keep the run; plates or continents
/// painted afresh are taken the partition's way, whichever is chosen.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PlateMethod {
    /// Today's plates drawn as a partition of the sphere, continents set on them.
    Partition,
    /// Plates run forward from a supercontinent (proposal 0009): its end gives the plates,
    /// their motions, the continental crust and the ocean floor's age.
    #[default]
    Drift,
}

impl Default for TectonicsParams {
    fn default() -> Self {
        Self {
            plate_count: 20,
            size_weighting: SIZE_WEIGHTING,
            refine: RefineParams::default(),
            min_speed_cm_yr: 1.0,
            max_speed_cm_yr: 10.0,
            boundaries: BoundaryParams::default(),
            crust: CrustMode::default(),
            method: PlateMethod::default(),
            drift: geoforge_drift::DriftParams::default(),
        }
    }
}

/// Plate ids per cell and seed points, exactly as v1 Stages 1.1–1.3 produce them for `seed`.
#[must_use]
pub fn v1_plate_partition(grid: &dyn Grid, plate_count: usize, seed: u64, refine: &RefineParams) -> (Vec<u32>, Vec<UnitVec3>, IslandStats) {
    let cfg = electrostatic::ElectrostaticConfig::default();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut charges = electrostatic::random_charges(plate_count, &mut rng, &cfg);
    electrostatic::simulate_equilibrium(&mut charges, &cfg);
    let seeds = electrostatic::seed_points(&charges);
    let owner = partition::voronoi(grid, &seeds);
    let mut owner = partition::domain_warp(grid, &owner, seed, refine);
    if refine.smoothing_iterations > 0 {
        partition::smooth(grid, &mut owner, refine.smoothing_iterations);
    }
    let stats = partition::remove_islands(grid, &mut owner);
    (owner, seeds, stats)
}

/// Default charge weighting (see [`TectonicsParams::size_weighting`]).
pub const SIZE_WEIGHTING: f64 = 0.22;

/// v1's plate pipeline with the partition weighted by charge; `alpha = 0` is
/// [`v1_plate_partition`].
#[must_use]
pub fn weighted_plate_partition(grid: &dyn Grid, plate_count: usize, seed: u64, refine: &RefineParams, alpha: f64) -> (Vec<u32>, Vec<UnitVec3>, IslandStats) {
    if alpha == 0.0 {
        return v1_plate_partition(grid, plate_count, seed, refine);
    }
    let cfg = electrostatic::ElectrostaticConfig::default();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut charges = electrostatic::random_charges(plate_count, &mut rng, &cfg);
    electrostatic::simulate_equilibrium(&mut charges, &cfg);
    let seeds = electrostatic::seed_points(&charges);
    let q: Vec<f64> = charges.iter().map(|c| c.charge).collect();
    let owner = partition::weighted_voronoi(grid, &seeds, &q, alpha);
    let mut owner = partition::domain_warp(grid, &owner, seed, refine);
    if refine.smoothing_iterations > 0 {
        partition::smooth(grid, &mut owner, refine.smoothing_iterations);
    }
    let stats = partition::remove_islands(grid, &mut owner);
    (owner, seeds, stats)
}

/// Generate the plates partition (geometry + Euler poles) for a seed.
#[must_use]
pub fn generate_plates(grid: &dyn Grid, seed: u64, radius_km: f64, p: &TectonicsParams) -> Partition<Plate> {
    let (owner, seeds, _) = weighted_plate_partition(grid, p.plate_count, seed, &p.refine, p.size_weighting);
    let motion = motion::v1_random_motion(seeds.len(), seed, p.min_speed_cm_yr, p.max_speed_cm_yr);
    let mut table = Table::new();
    for (i, (pt, (dir, speed))) in seeds.iter().zip(motion).enumerate() {
        let (axis, rate) = motion::euler_pole_for(*pt, dir, speed, radius_km);
        table.insert(Key(i as u64 + 1), Plate { name: format!("Plate {}", i + 1), euler_pole: axis, rate_deg_per_myr: rate, seed_point: *pt });
    }
    let mut plates = Partition { owner: Field::from_values(grid.spec(), owner), table };
    plates.prune();
    plates
}

/// The share of a run's map, by area, that given plates or continents must keep to be an edit
/// of the run rather than a map painted afresh.
pub const EDIT_SHARE: f64 = 0.5;

/// A forward run's world: its plates, today's crust and ocean floor, and its past.
type Run = (Partition<Plate>, geoforge_drift::Present, PastEvents);

/// The forward run's world, when the drift method is chosen and the given plates and
/// continents, if any, are edits of it.
fn kept_run(ctx: &RunContext<'_>, inputs: &Products, p: &TectonicsParams, vigour: f64) -> Option<Run> {
    if p.method != PlateMethod::Drift {
        return None;
    }
    let grid = ctx.grid;
    let d = geoforge_drift::run(ctx.seed(ProductId::Plates), ctx.radius_km(), vigour, &p.drift);
    let present = d.read(grid);
    let plates = d.plates(grid, &present);
    let plates_kept = inputs.plates().is_none_or(|g| same_plates(grid, &g.owner.values, &plates.owner.values) >= EDIT_SHARE);
    let crust_kept = inputs.crust_type().is_none_or(|g| shared_continent(grid, &g.values, &present.crust) >= EDIT_SHARE);
    (plates_kept && crust_kept).then(|| (plates, present, d.past()))
}

/// The share of the surface where two plate maps give a cell the same plate.
#[must_use]
pub fn same_plates(grid: &dyn Grid, a: &[u32], b: &[u32]) -> f64 {
    let same: f64 = grid.cells().filter(|&c| a[c as usize] == b[c as usize]).map(|c| grid.area_sr(c)).sum();
    same / (4.0 * std::f64::consts::PI)
}

/// The continental area two crust maps share, as a share of the area either holds (1 when
/// neither holds any).
#[must_use]
pub fn shared_continent(grid: &dyn Grid, a: &[CrustType], b: &[CrustType]) -> f64 {
    let (mut both, mut either) = (0.0, 0.0);
    for c in grid.cells() {
        let (x, y) = (a[c as usize] == CrustType::Continental, b[c as usize] == CrustType::Continental);
        if x || y {
            either += grid.area_sr(c);
        }
        if x && y {
            both += grid.area_sr(c);
        }
    }
    if either > 0.0 { both / either } else { 1.0 }
}

/// The layer from a kept run: what is given stands, the run fills the rest, and the ocean
/// floor keeps the run's ages where the run had ocean floor.
fn forward(ctx: &RunContext<'_>, inputs: &Products, p: &TectonicsParams, (run_plates, present, past): Run) -> Result<Products, Error> {
    let (grid, r) = (ctx.grid, ctx.radius_km());
    let mut out = Products::new();
    if inputs.drift_past().is_none() {
        out.insert(ProductData::DriftPast(past));
    }
    let plates = inputs.plates().cloned().unwrap_or(run_plates);
    plates.validate()?;
    if inputs.plates().is_none() {
        out.insert(ProductData::Plates(plates.clone()));
    }
    let crust = inputs.crust_type().map_or_else(|| present.crust.clone(), |f| f.values.clone());
    if inputs.crust_type().is_none() {
        out.insert(ProductData::CrustType(Field::from_values(grid.spec(), crust.clone())));
    }
    let segments = boundaries::analyze(grid, &plates, r, &p.boundaries);
    let (mut age, age_src) = crust::crust_age(grid, &plates.owner.values, &crust, &segments, r, ctx.body.epoch.system_age_gyr);
    for (i, a) in age.iter_mut().enumerate() {
        if crust[i] == CrustType::Oceanic && present.crust[i] == CrustType::Oceanic {
            *a = present.ocean_age_ma[i];
        }
    }
    let age = match inputs.crust_age() {
        Some(f) => f.values.clone(),
        None => {
            out.insert(ProductData::CrustAge(Field::from_values(grid.spec(), age.clone())));
            age
        }
    };
    if inputs.tectonic_events().is_none() {
        out.insert(ProductData::TectonicEvents(crust::infer_events(grid, &plates.owner.values, &crust, &age, &age_src, &segments)));
    }
    Ok(out)
}

pub struct Tectonics;

impl Generator for Tectonics {
    type Params = TectonicsParams;
    const NAME: &'static str = "tectonics";
    const VERSION: u32 = 15;
    const LAYER: LayerId = LayerId::Tectonics;

    fn needs() -> &'static [ProductId] {
        &[]
    }

    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::plate_tectonics(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &TectonicsParams) -> Result<Products, Error> {
        let grid = ctx.grid;
        let r = ctx.radius_km();
        let mut out = Products::new();

        let vigour = geoforge_surface_common::relief::tectonic_vigour(ctx.body);
        if let Some(run) = kept_run(ctx, inputs, p, vigour) {
            return forward(ctx, inputs, p, run);
        }
        let drawn = inputs.plates().is_none();
        let plates = inputs.plates().cloned().unwrap_or_else(|| generate_plates(grid, ctx.seed(ProductId::Plates).value(), r, p));
        plates.validate()?;
        let crust: Vec<CrustType> = match inputs.crust_type() {
            Some(f) => f.values.clone(),
            None => {
                let ridges = crust::ridges(grid, &plates.owner.values, &boundaries::analyze(grid, &plates, r, &p.boundaries));
                let v = crust::assign(grid, &plates.owner.values, p.crust, ctx.seed(ProductId::CrustType), r, &ridges);
                out.insert(ProductData::CrustType(Field::from_values(grid.spec(), v.clone())));
                v
            }
        };
        // Drawn plates move as their slabs pull them.
        let plates = if drawn {
            let pl = motion::pulled_by_slabs(&plates, &boundaries::analyze(grid, &plates, r, &p.boundaries), &crust, (vigour, p.max_speed_cm_yr), r);
            out.insert(ProductData::Plates(pl.clone()));
            pl
        } else {
            plates
        };
        let owner = &plates.owner.values;

        let segments = boundaries::analyze(grid, &plates, r, &p.boundaries);
        let (age, age_src) = crust::crust_age(grid, owner, &crust, &segments, r, ctx.body.epoch.system_age_gyr);
        let age = match inputs.crust_age() {
            Some(f) => f.values.clone(),
            None => {
                out.insert(ProductData::CrustAge(Field::from_values(grid.spec(), age.clone())));
                age
            }
        };
        if inputs.tectonic_events().is_none() {
            let tl = crust::infer_events(grid, owner, &crust, &age, &age_src, &segments);
            out.insert(ProductData::TectonicEvents(tl));
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;

    fn run_with(method: PlateMethod, inputs: &Products) -> Products {
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let body = geoforge_body::Archetype::Earth.context(Key(1), "Test");
        let ctx = RunContext { root_seed: geoforge_core::seed::Seed(7), body: &body, grid: &grid };
        let p = TectonicsParams { method, drift: geoforge_drift::DriftParams { resolution_deg: 2.0, ..Default::default() }, ..Default::default() };
        Tectonics::run(&ctx, inputs, &p).unwrap()
    }

    /// The forward run gives the plates, the continental crust (the run's share of the
    /// surface) and young ocean floor, made as the plates parted.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-006"))]
    fn plates_can_run_forward() {
        let out = run_with(PlateMethod::Drift, &Products::new());
        let plates = out.plates().expect("plates");
        assert!(plates.table.rows.len() >= 5, "{} plates", plates.table.rows.len());
        let crust = &out.crust_type().expect("crust").values;
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let share = grid.cells().filter(|&c| crust[c as usize] == CrustType::Continental).map(|c| grid.area_sr(c)).sum::<f64>() / (4.0 * std::f64::consts::PI);
        assert!((0.3..0.5).contains(&share), "continental on {share:.2} of the surface");
        let age = &out.crust_age().expect("ages").values;
        let young = crust.iter().zip(age).filter(|(c, a)| **c == CrustType::Oceanic && **a < 20.0).count();
        assert!(young > 0, "new floor at the ridges");
        assert_ne!(out.plates(), run_with(PlateMethod::Partition, &Products::new()).plates(), "another method");
    }

    /// A forward run stores the past it made; the partition stores none.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-008"))]
    fn a_run_stores_its_past() {
        let past = run_with(PlateMethod::Drift, &Products::new()).drift_past().cloned().expect("the run's past");
        assert!(!past.features.is_empty(), "events");
        assert!(run_with(PlateMethod::Partition, &Products::new()).drift_past().is_none(), "no run, no past");
    }

    /// Painted plates are used as given, with either method.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-007"))]
    fn painted_plates_skip_the_run() {
        let painted = run_with(PlateMethod::Partition, &Products::new());
        let mut inputs = Products::new();
        inputs.insert(ProductData::Plates(painted.plates().unwrap().clone()));
        let (partition, drift) = (run_with(PlateMethod::Partition, &inputs), run_with(PlateMethod::Drift, &inputs));
        assert!(partition.plates().is_none() && drift.plates().is_none(), "the painted plates stand");
        let run = run_with(PlateMethod::Drift, &Products::new());
        assert!(same_plates(&grid(), &painted.plates().unwrap().owner.values, &run.plates().unwrap().owner.values) < EDIT_SHARE, "a map painted afresh");
        assert!(partition == drift, "the method does not matter once plates are painted afresh");
    }

    fn grid() -> geoforge_core::grid::AnyGrid {
        GridSpec::Equirect { width: 180, height: 90 }.build().unwrap()
    }

    /// Default parameters run the plates forward.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-009"))]
    fn plates_run_forward_by_default() {
        assert_eq!(TectonicsParams::default().method, PlateMethod::Drift);
        assert!(run_with(TectonicsParams::default().method, &Products::new()).drift_past().is_some(), "a run, and its past");
    }

    /// Plates that keep most of the run's map keep its continents, ocean floor and past.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-010"))]
    fn edited_plates_keep_the_runs_world() {
        let run = run_with(PlateMethod::Drift, &Products::new());
        let mut plates = run.plates().unwrap().clone();
        let other = plates.owner.values[0];
        let moved = plates.owner.values.iter_mut().skip(4000).take(600).filter(|k| **k != other).map(|k| *k = other).count();
        assert!(moved > 0, "an edit");
        let mut inputs = Products::new();
        inputs.insert(ProductData::Plates(plates));
        let out = run_with(PlateMethod::Drift, &inputs);
        assert!(out.plates().is_none(), "the edited plates stand");
        assert_eq!(out.crust_type(), run.crust_type(), "the run's continents");
        assert_eq!(out.drift_past(), run.drift_past(), "the run's past");
        let (a, b) = (&out.crust_age().unwrap().values, &run.crust_age().unwrap().values);
        let ocean = &run.crust_type().unwrap().values;
        assert!((0..a.len()).filter(|&i| ocean[i] == CrustType::Oceanic && a[i] == b[i]).count() * 10 > ocean.iter().filter(|c| **c == CrustType::Oceanic).count() * 9, "the run's ocean floor");
    }

    /// Continents that keep most of the run's keep its plates and past; ocean floor the run
    /// had keeps its ages.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-011"))]
    fn edited_continents_keep_the_runs_plates() {
        let run = run_with(PlateMethod::Drift, &Products::new());
        let mut crust = run.crust_type().unwrap().clone();
        let flipped = crust.values.iter_mut().filter(|c| **c == CrustType::Continental).step_by(7).map(|c| *c = CrustType::Oceanic).count();
        assert!(flipped > 0, "an edit");
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(crust.clone()));
        let out = run_with(PlateMethod::Drift, &inputs);
        assert!(out.crust_type().is_none(), "the edited continents stand");
        assert_eq!(out.plates(), run.plates(), "the run's plates");
        assert_eq!(out.drift_past(), run.drift_past(), "the run's past");
        let (a, b, was) = (&out.crust_age().unwrap().values, &run.crust_age().unwrap().values, &run.crust_type().unwrap().values);
        assert!((0..a.len()).filter(|&i| was[i] == CrustType::Oceanic).all(|i| a[i] == b[i]), "the run's ocean floor ages");
    }

    /// Continents painted afresh get partition plates, and nothing of the run.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-012"))]
    fn painted_continents_get_partition_plates() {
        let painted = run_with(PlateMethod::Partition, &Products::new());
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(painted.crust_type().unwrap().clone()));
        let run = run_with(PlateMethod::Drift, &Products::new());
        assert!(shared_continent(&grid(), &painted.crust_type().unwrap().values, &run.crust_type().unwrap().values) < EDIT_SHARE, "another world's continents");
        let (partition, drift) = (run_with(PlateMethod::Partition, &inputs), run_with(PlateMethod::Drift, &inputs));
        assert!(drift.drift_past().is_none(), "no run's past");
        assert!(partition == drift, "the partition's way");
    }
}
