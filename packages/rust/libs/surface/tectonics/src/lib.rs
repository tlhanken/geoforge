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
    /// How plates are made when none are painted.
    pub method: PlateMethod,
    /// The forward run, when [`PlateMethod::Drift`] makes the plates.
    pub drift: geoforge_drift::DriftParams,
}

/// How a world's plates are made when none are painted.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PlateMethod {
    /// Today's plates drawn as a partition of the sphere, continents set on them.
    #[default]
    Partition,
    /// Plates run forward from a supercontinent (proposal 0009): its end gives the plates,
    /// their motions, the continental crust and the ocean floor's age.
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

pub struct Tectonics;

impl Generator for Tectonics {
    type Params = TectonicsParams;
    const NAME: &'static str = "tectonics";
    const VERSION: u32 = 14;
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
        // A forward run makes the plates and their crust only where neither is painted.
        let drift = (p.method == PlateMethod::Drift && inputs.plates().is_none() && inputs.crust_type().is_none()).then(|| {
            let d = geoforge_drift::run(ctx.seed(ProductId::Plates), r, vigour, &p.drift);
            let present = d.read(grid);
            (d.plates(grid, &present), present, d.past())
        });
        if let Some((plates, present, past)) = drift {
            plates.validate()?;
            if inputs.drift_past().is_none() {
                out.insert(ProductData::DriftPast(past));
            }
            out.insert(ProductData::Plates(plates.clone()));
            out.insert(ProductData::CrustType(Field::from_values(grid.spec(), present.crust.clone())));
            let segments = boundaries::analyze(grid, &plates, r, &p.boundaries);
            let (mut age, age_src) = crust::crust_age(grid, &plates.owner.values, &present.crust, &segments, r, ctx.body.epoch.system_age_gyr);
            for (a, (&c, &ocean)) in age.iter_mut().zip(present.crust.iter().zip(&present.ocean_age_ma)) {
                if c == CrustType::Oceanic {
                    *a = ocean;
                }
            }
            if inputs.crust_age().is_none() {
                out.insert(ProductData::CrustAge(Field::from_values(grid.spec(), age.clone())));
            }
            let age = inputs.crust_age().map_or(age, |f| f.values.clone());
            if inputs.tectonic_events().is_none() {
                out.insert(ProductData::TectonicEvents(crust::infer_events(grid, &plates.owner.values, &present.crust, &age, &age_src, &segments)));
            }
            return Ok(out);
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
        assert!(partition == drift, "the method does not matter once plates are painted");
    }
}
