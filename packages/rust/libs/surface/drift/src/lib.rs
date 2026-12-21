//! Plates run forward from a supercontinent to a world's present (proposal 0009).
//!
//! [`run`] starts a few hundred million years ago with the world's continental crust in one
//! supercontinent and the ocean cut into plates, on a grid of about 1° fixed by the body, and
//! steps forward. Each plate carries its crust in its own frame and turns about its Euler pole,
//! so a continent keeps its shape however far it travels; crust changes only at plate edges:
//! ridges make ocean floor, trenches take the older floor, and continents that press together
//! shorten and then join their plates. Slabs pull their plates and draw the plates above them;
//! large continents rift now and then, and ocean plates split while plates are few.
//! [`Drift::read`] reads the end, today, onto a world's grid.

mod events;
mod forces;
mod past;
mod read;
mod rift;
mod rot;
mod world;

use std::collections::BTreeMap;

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::surface::{CrustType, Plate};

use world::{Ctx, World};

/// A plate's speed with no slab, cm/yr, and what each share of its edge sinking as a slab
/// adds: slabs drive plates (Forsyth & Uyeda 1975). Fitted on Earth's plates over 5 million
/// km² (PB2002 in the hotspot frame HS3-NUVEL1A, r = 0.74): the Pacific, with 29% of its edge
/// sinking, moves 10.5 cm/yr; Eurasia, Africa and Antarctica, with almost none, 1.5–2.
pub const SLAB_FREE_CM_YR: f64 = 1.4;
pub const SLAB_PULL_CM_YR: f64 = 27.0;
/// What each share of a plate's edge over a neighbour's slab adds, cm/yr: trench suction,
/// weaker than slab pull (Conrad & Lithgow-Bertelloni 2002).
pub const SUCTION_CM_YR: f64 = 4.0;
/// No plate moves faster, cm/yr (India at its fastest, ~18; today's fastest, ~10).
pub const MAX_SPEED_CM_YR: f64 = 12.0;

/// How a run goes.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct DriftParams {
    /// How long ago the run starts, Myr (Pangaea had gathered by ~300 Ma, and broke up from
    /// ~200 Ma).
    pub duration_myr: f64,
    pub step_myr: f64,
    /// The run's grid, degrees: fixed by the body, never by the world's width.
    pub resolution_deg: f64,
    /// Share of the surface that is continental crust (Earth's, shelves included, ~0.36–0.4).
    pub continental_share: f64,
    /// Plates wanted: the start's, and what ocean plates split to keep.
    pub plates: usize,
}

impl Default for DriftParams {
    fn default() -> Self {
        Self { duration_myr: 250.0, step_myr: 5.0, resolution_deg: 1.0, continental_share: 0.4, plates: 12 }
    }
}

/// Two plates' continents met and the plates joined.
#[derive(Debug, Clone, PartialEq)]
pub struct Collision {
    /// When, Ma.
    pub ma: f64,
    /// The plate that took the other in, and the one taken.
    pub kept: u32,
    pub joined: u32,
    /// Where they met.
    pub at: UnitVec3,
}

/// A plate split in two.
#[derive(Debug, Clone, PartialEq)]
pub struct Rift {
    /// When, Ma.
    pub ma: f64,
    /// The plate split, and the new one split off.
    pub plate: u32,
    pub new: u32,
    /// The rift's middle.
    pub at: UnitVec3,
    /// A continent rifted (false: an ocean plate split).
    pub continental: bool,
}

/// A run's end on its own grid.
#[derive(Debug, Clone, PartialEq)]
pub struct Coarse {
    pub width: u32,
    pub owner: Vec<u32>,
    pub continental: Vec<bool>,
    /// A continent's edge stretched where a rift opened (a rifted margin, a failed rift).
    pub stretched: Vec<bool>,
    pub age_ma: Vec<f32>,
}

/// What a world's grid reads of a run's end.
#[derive(Debug, Clone, PartialEq)]
pub struct Present {
    /// Plate of each cell.
    pub owner: Vec<u32>,
    pub crust: Vec<CrustType>,
    /// The ocean floor's age, Ma; zero on continental crust.
    pub ocean_age_ma: Vec<f32>,
}

/// A world's plates over a run, and its end: today.
pub struct Drift {
    ctx: Ctx,
    world: World,
    /// Continental crust at the start, steradians.
    pub start_continental_sr: f64,
    pub collisions: Vec<Collision>,
    pub rifts: Vec<Rift>,
    warp: (u64, u64, u64),
    past_seed: Seed,
}

/// Run a world's plates forward from a supercontinent: `vigour` is the world's tectonic
/// vigour (Earth 1), which sets its plates' speeds as on Earth.
#[must_use]
pub fn run(seed: Seed, radius_km: f64, vigour: f64, p: &DriftParams) -> Drift {
    run_observed(seed, radius_km, vigour, p, &mut |_, _| {})
}

/// [`run`], showing `observe` the run after each step with the time, Ma (paleo-maps).
pub fn run_observed(seed: Seed, radius_km: f64, vigour: f64, p: &DriftParams, observe: &mut dyn FnMut(f64, &Drift)) -> Drift {
    let ctx = Ctx::new(p.resolution_deg, radius_km);
    let world = events::start(&ctx, seed, p);
    let start_continental_sr = continental_sr(&ctx, &world);
    let warp = (seed.child(b"read-warp-e").value(), seed.child(b"read-warp-n").value(), seed.child(b"read-edge").value());
    let mut d = Drift { ctx, world, start_continental_sr, collisions: Vec::new(), rifts: Vec::new(), warp, past_seed: seed.child(b"past") };
    observe(p.duration_myr, &d);
    let steps = (p.duration_myr / p.step_myr).round() as u64;
    let mut pressing = BTreeMap::new();
    for s in 0..steps {
        let ma = p.duration_myr - (s + 1) as f64 * p.step_myr;
        let (ctx, w) = (&d.ctx, &mut d.world);
        let contacts = w.step(ctx, p.step_myr);
        events::join_pressed(ctx, w, &contacts, &mut pressing, ma, &mut d.collisions);
        events::maybe_rift(ctx, w, seed.child_u64(b"rift", s), vigour, p.step_myr, ma, &mut d.rifts);
        events::split_ocean(ctx, w, seed.child_u64(b"split", s), p.plates, vigour, ma, &mut d.rifts);
        events::heal_pieces(ctx, w);
        events::absorb_small(ctx, w);
        forces::follow(ctx, w, vigour, p.step_myr);
        observe(ma, &d);
    }
    d
}

fn continental_sr(ctx: &Ctx, w: &World) -> f64 {
    (0..ctx.len()).filter(|&i| w.now.crust[i].continental).map(|i| ctx.area[i]).sum()
}

/// Continental crust's volume, steradians of crust of a continent's usual thickness.
fn continental_volume(ctx: &Ctx, w: &World) -> f64 {
    (0..ctx.len()).filter(|&i| w.now.crust[i].continental).map(|i| ctx.area[i] * f64::from(w.now.crust[i].thick)).sum()
}

impl Drift {
    /// Plates at the end of the run.
    #[must_use]
    pub fn plate_count(&self) -> usize {
        self.world.plates.len()
    }

    /// Continental crust at the end, steradians.
    #[must_use]
    pub fn continental_sr(&self) -> f64 {
        continental_sr(&self.ctx, &self.world)
    }

    /// Continental crust's volume at the end, in steradians of a continent's usual thickness:
    /// stretched edges count for less, collision belts for more.
    #[must_use]
    pub fn continental_volume(&self) -> f64 {
        continental_volume(&self.ctx, &self.world)
    }

    /// The run's own grid at its end: its width, each cell's plate, whether it is continental
    /// (and stretched), and the ocean floor's age, Myr.
    #[must_use]
    pub fn coarse(&self) -> Coarse {
        let w = &self.world;
        Coarse {
            width: self.ctx.g.width(),
            owner: w.now.owner.clone(),
            continental: w.now.crust.iter().map(|c| c.continental).collect(),
            stretched: w.now.crust.iter().map(|c| c.stretched()).collect(),
            age_ma: w.now.crust.iter().map(|c| if c.continental { 0.0 } else { (w.t - f64::from(c.born)).max(0.0) as f32 }).collect(),
        }
    }

    /// The past the run made, on today's map: its rifts, its ended collisions and the sutures
    /// its supercontinent was gathered along.
    #[must_use]
    pub fn past(&self) -> geoforge_products::history::PastEvents {
        past::past(&self.ctx, &self.world, self.past_seed, (self.warp.0, self.warp.1))
    }

    /// Each plate's centre now.
    #[must_use]
    pub fn plate_centres(&self) -> BTreeMap<u32, UnitVec3> {
        forces::centres(&self.ctx, &self.world)
    }

    /// Each plate's angular velocity now, rad/Myr.
    #[must_use]
    pub fn spins(&self) -> BTreeMap<u32, Vec3> {
        self.world.plates.iter().map(|p| (p.id, p.spin(self.world.t))).collect()
    }

    /// Each plate's share of edge where its floor sinks, and its speed at its centre, cm/yr.
    #[must_use]
    pub fn plate_slabs(&self) -> BTreeMap<u32, (f64, f64)> {
        let e = forces::edges(&self.ctx, &self.world);
        let centres = forces::centres(&self.ctx, &self.world);
        self.world
            .plates
            .iter()
            .filter_map(|p| {
                let (e, c) = (e.get(&p.id)?, centres.get(&p.id)?);
                let speed = p.spin(self.world.t).cross(c.v()).norm() * self.ctx.radius_km / 10.0;
                Some((p.id, (e.slab / e.edge.max(f64::MIN_POSITIVE), speed)))
            })
            .collect()
    }

    /// Today on a world's grid: each cell reads the run's end at a point bent slightly by
    /// noise, between the run's cells, so coasts and plate edges wander at the world's own
    /// resolution and a seed gives the same world at any width.
    #[must_use]
    pub fn read(&self, grid: &dyn Grid) -> Present {
        read::read(&self.ctx, &self.world, self.warp, grid)
    }

    /// Today's plates on a world's grid, with their motions, from what [`Drift::read`] gives.
    #[must_use]
    pub fn plates(&self, grid: &dyn Grid, present: &Present) -> Partition<Plate> {
        let mut sum: BTreeMap<u32, Vec3> = BTreeMap::new();
        for (c, &k) in present.owner.iter().enumerate() {
            let e = sum.entry(k).or_default();
            *e = *e + grid.center(c as Cell).v() * grid.area_sr(c as Cell);
        }
        let mut table = Table::new();
        for (&k, v) in &sum {
            let spin = self.world.plate(k).map_or(Vec3::default(), |p| p.spin(self.world.t));
            let (euler_pole, rate_deg_per_myr) = spin.normalized().map_or((UnitVec3::NORTH, 0.0), |pole| (pole, spin.norm().to_degrees()));
            table.insert(Key(u64::from(k)), Plate { name: format!("Plate {k}"), euler_pole, rate_deg_per_myr, seed_point: v.normalized().unwrap_or(UnitVec3::NORTH) });
        }
        Partition { owner: Field::from_values(grid.spec(), present.owner.clone()), table }
    }
}

#[cfg(test)]
mod tests;
