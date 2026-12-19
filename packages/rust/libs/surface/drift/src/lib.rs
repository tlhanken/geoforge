//! Plates run forward from a supercontinent to a world's present (proposal 0009).
//!
//! [`run`] starts a few hundred million years ago with the world's continental crust in one
//! mass cut by plates, on a grid of about 1° fixed by the body, and steps forward: each
//! plate turns about its Euler pole, ridges make ocean floor, trenches take the oldest,
//! slabs pull their plates, and continents that meet join their plates. [`Drift::read`]
//! reads the end of the run, today, onto a world's grid.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, EquirectGrid, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::{self, Seed};
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::surface::{CrustType, Plate};
use geoforge_surface_common::noise::TerrainNoise;
use rayon::prelude::*;

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// A plate's speed with no slab, cm/yr, and what each share of its edge sinking as a slab
/// adds: slabs drive plates (Forsyth & Uyeda 1975). Fitted on Earth's plates over 5 million
/// km² (PB2002 in the hotspot frame HS3-NUVEL1A, r = 0.74): the Pacific, with 29% of its edge
/// sinking, moves 10.5 cm/yr; Eurasia, Africa and Antarctica, with almost none, 1.5–2.
pub const SLAB_FREE_CM_YR: f64 = 1.4;
pub const SLAB_PULL_CM_YR: f64 = 27.0;
/// No plate moves faster, cm/yr (India at its fastest, ~18; today's fastest, ~10).
pub const MAX_SPEED_CM_YR: f64 = 12.0;
/// A ridge pushes against the plates either side of it by this much of a slab's pull: ridge
/// push is about a tenth of slab pull (Forsyth & Uyeda 1975).
const RIDGE_PUSH: f64 = 0.1;
/// A slab draws the plate above it toward the trench too (trench suction), by this much of
/// its pull on its own plate, and speeds it by [`SUCTION_CM_YR`] for the share of its edge
/// above slabs: weaker than slab pull (Conrad & Lithgow-Bertelloni 2002), so a large upper
/// plate (Eurasia) still moves slowly, but enough to draw a supercontinent's pieces outward
/// toward the subduction ringing it, as Pangaea's dispersed.
const TRENCH_SUCTION: f64 = 0.3;
pub const SUCTION_CM_YR: f64 = 6.0;
/// Ocean floor enclosed by one plate's continent, up to this share of the surface (~1 million
/// km²), fills and becomes continental: a remnant basin after a collision.
const TRAPPED_SHARE: f64 = 0.002;
/// How far the supercontinent's edge wanders, radians (it is never a round cap).
const SUPER_WANDER_RAD: f64 = 0.35;
/// How far a plate's start wanders from a seed's Voronoi cell, radians.
const PLATE_WANDER_RAD: f64 = 0.15;
/// Half the spreading rate that made the start's ocean floor, km/Myr (2.5 cm/yr).
const START_HALF_RATE: f64 = 25.0;
/// The oldest floor at the start, Ma (no floor much older survives on Earth).
const START_MAX_AGE_MA: f32 = 200.0;
/// Speeds at the start, cm/yr: the supercontinent's pieces part slowly; the ocean's plates
/// sink under its margins faster.
const START_SPEEDS_CM_YR: (f64, f64) = (2.0, 5.0);
/// Two plates' continents join once their overlap, kept up step after step, adds up to this
/// share of the surface (~0.5 million km² of shortened crust): a collision presses on until
/// its plates move as one, while a graze never gets there.
const JOIN_OVERLAP_SHARE: f64 = 0.001;
/// Continent meeting continent pushes the two plates apart by this much of a slab's pull:
/// buoyant crust resists the closing.
const COLLISION_RESIST: f64 = 1.0;
/// Steps after a split in which its halves keep parting whatever their edges say: a new
/// rift opens for tens of millions of years before it can close (40 Myr at 5 Myr a step).
const FRESH_RIFT_STEPS: usize = 8;
/// Only a plate larger than this share of the surface splits.
const SPLIT_SHARE: f64 = 0.1;
/// How far a split wanders from its great circle (in the circle's sine), and how fast its
/// halves start to part, cm/yr each.
const SPLIT_WANDER: f64 = 0.15;
const SPLIT_PARTING_CM_YR: f64 = 2.5;
/// How far past a rift's far end its halves' pole lies, radians.
const SPLIT_POLE_PAST_RAD: f64 = 0.1;
/// A plate smaller than this share of the surface joins its longest neighbour.
const SMALLEST_SHARE: f64 = 0.002;
/// How far a world's grid bends what it reads of the run, radians, and how finely: coasts
/// and plate edges wander at the world's resolution, not in the run's 1° steps.
const READ_WARP_RAD: f64 = 0.02;
const READ_WARP_CYCLES_PER_RAD: f64 = 10.0;
const READ_WARP_OCTAVES: u32 = 6;

/// How a run goes.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct DriftParams {
    /// How long ago the run starts, Myr (Pangaea had gathered by ~300 Ma).
    pub duration_myr: f64,
    pub step_myr: f64,
    /// The run's grid, degrees: fixed by the body, never by the world's width.
    pub resolution_deg: f64,
    /// Share of the surface that is continental crust.
    pub continental_share: f64,
    /// Plates at the start.
    pub plates: usize,
    /// Motions follow the plates' edges every this many steps.
    pub motion_every_steps: usize,
}

impl Default for DriftParams {
    fn default() -> Self {
        Self { duration_myr: 250.0, step_myr: 5.0, resolution_deg: 1.0, continental_share: 0.4, plates: 12, motion_every_steps: 2 }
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

/// A plate's turning: its Euler pole and rate, degrees per million years.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion {
    pub pole: UnitVec3,
    pub rate_deg_per_myr: f64,
}

impl Motion {
    fn omega(self) -> Vec3 {
        self.pole.v() * self.rate_deg_per_myr
    }

    fn from_omega(w: Vec3) -> Option<Self> {
        let rate = w.norm();
        Some(Self { pole: w.normalized()?, rate_deg_per_myr: rate })
    }
}

/// The crust a run carries on its grid.
#[derive(Debug, Clone, PartialEq)]
struct State {
    owner: Vec<u32>,
    continental: Vec<bool>,
    age_ma: Vec<f32>,
    motions: BTreeMap<u32, Motion>,
    /// Steps since each plate split off, and the parting it split with (plates of the start
    /// are absent: old).
    age_steps: BTreeMap<u32, (usize, Vec3)>,
    /// The overlap each pair of plates' continents has built up while pressing together,
    /// steradians.
    pressing: BTreeMap<(u32, u32), f64>,
}

/// A world's plates over a run, and the run's end: today.
#[derive(Debug, Clone)]
pub struct Drift {
    grid: EquirectGrid,
    state: State,
    /// Continental crust at the start, steradians.
    pub start_continental_sr: f64,
    pub collisions: Vec<Collision>,
    warp: (u64, u64),
}

/// What a world's grid reads of a run's end.
#[derive(Debug, Clone, PartialEq)]
pub struct Present {
    /// Plate of each cell (1-based).
    pub owner: Vec<u32>,
    pub crust: Vec<CrustType>,
    /// The ocean floor's age, Ma; zero on continental crust.
    pub ocean_age_ma: Vec<f32>,
}

struct Ctx<'a> {
    g: &'a EquirectGrid,
    centers: &'a [UnitVec3],
    area: &'a [f64],
    radius_km: f64,
}

/// Run a world's plates forward from a supercontinent: `vigour` is the world's tectonic
/// vigour (Earth 1), which sets its plates' speeds as on Earth.
///
/// # Panics
/// If `p.resolution_deg` makes no grid.
#[must_use]
pub fn run(seed: Seed, radius_km: f64, vigour: f64, p: &DriftParams) -> Drift {
    run_observed(seed, radius_km, vigour, p, &mut |_, _| {})
}

/// [`run`], showing `observe` the world after each step and the time, Ma (paleo-maps).
///
/// # Panics
/// If `p.resolution_deg` makes no grid.
pub fn run_observed(seed: Seed, radius_km: f64, vigour: f64, p: &DriftParams, observe: &mut dyn FnMut(f64, &Drift)) -> Drift {
    let w = ((360.0 / p.resolution_deg).round() as u32).max(8);
    let g = EquirectGrid::new(w, w / 2).expect("a drift grid");
    let centers: Vec<UnitVec3> = g.cells().map(|c| g.center(c)).collect();
    let area: Vec<f64> = g.cells().map(|c| g.area_sr(c)).collect();
    let ctx = Ctx { g: &g, centers: &centers, area: &area, radius_km };
    let mut state = start(&ctx, seed, p);
    let start_continental_sr = continental_sr(&ctx, &state);
    let steps = (p.duration_myr / p.step_myr).round() as usize;
    let warp = (seed.child(b"read-warp-e").value(), seed.child(b"read-warp-n").value());
    let mut d = Drift { grid: g.clone(), state: state.clone(), start_continental_sr, collisions: Vec::new(), warp };
    observe(p.duration_myr, &d);
    let mut collisions = Vec::new();
    for s in 0..steps {
        let ma = p.duration_myr - (s + 1) as f64 * p.step_myr;
        for a in state.age_steps.values_mut() {
            a.0 += 1;
        }
        let contacts = step(&ctx, &mut state, p.step_myr);
        join(&ctx, &mut state, &contacts, ma, &mut collisions);
        fill_trapped(&ctx, &mut state);
        absorb_small(&ctx, &mut state);
        if state.motions.len() < p.plates {
            split_largest(&ctx, &mut state, seed.child_u64(b"split", s as u64));
        }
        if (s + 1) % p.motion_every_steps.max(1) == 0 {
            state.motions = follow_edges(&ctx, &state, vigour);
        }
        d.state.clone_from(&state);
        d.collisions.clone_from(&collisions);
        observe(ma, &d);
    }
    d
}

fn continental_sr(ctx: &Ctx<'_>, s: &State) -> f64 {
    s.continental.iter().zip(ctx.area).filter(|(c, _)| **c).map(|(_, a)| a).sum()
}

fn random_point(s: Seed) -> UnitVec3 {
    let z = seed::range(s.child(b"z"), -1.0, 1.0);
    let lon = seed::range(s.child(b"lon"), -180.0, 180.0);
    UnitVec3::from_lat_lon(z.asin().to_degrees(), lon)
}

fn warped(p: UnitVec3, e: &TerrainNoise, n: &TerrainNoise, (amp, freq, octaves): (f64, f64, u32)) -> UnitVec3 {
    let d = p.east() * e.fbm(p, freq, octaves) + p.north() * n.fbm(p, freq, octaves);
    (p.v() + d * amp).normalized().unwrap_or(p)
}

/// The start: one supercontinent of the world's share, plates as Voronoi cells bent by
/// noise, ocean floor aging away from the plates' edges, and motions parting the
/// supercontinent's pieces while the ocean sinks under it.
fn start(ctx: &Ctx<'_>, seed: Seed, p: &DriftParams) -> State {
    let n = ctx.centers.len();
    let mid = random_point(seed.child(b"supercontinent"));
    let edge = TerrainNoise::new(seed.child(b"supercontinent-edge").value());
    let mut order: Vec<(f64, usize)> = ctx.centers.iter().enumerate().map(|(i, c)| (c.angle_to(mid) + SUPER_WANDER_RAD * edge.fbm(*c, 3.0, 5), i)).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let goal = p.continental_share * 4.0 * std::f64::consts::PI;
    let mut continental = vec![false; n];
    let mut acc = 0.0;
    for (_, i) in order {
        if acc >= goal {
            break;
        }
        continental[i] = true;
        acc += ctx.area[i];
    }
    let seeds: Vec<UnitVec3> = (0..p.plates.max(2)).map(|k| random_point(seed.child_u64(b"plate", k as u64))).collect();
    let (we, wn) = (TerrainNoise::new(seed.child(b"plate-warp-e").value()), TerrainNoise::new(seed.child(b"plate-warp-n").value()));
    let owner: Vec<u32> = ctx
        .centers
        .iter()
        .map(|c| {
            let q = warped(*c, &we, &wn, (PLATE_WANDER_RAD, 2.0, 4));
            let k = seeds.iter().enumerate().min_by(|a, b| q.angle_to(*a.1).total_cmp(&q.angle_to(*b.1))).map_or(0, |(k, _)| k);
            k as u32 + 1
        })
        .collect();
    // The supercontinent rides one plate, its old sutures long closed: the plate holding
    // most of it.
    let mut on: BTreeMap<u32, f64> = BTreeMap::new();
    for i in 0..n {
        if continental[i] {
            *on.entry(owner[i]).or_default() += ctx.area[i];
        }
    }
    let host = on.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))).map_or(1, |(&k, _)| k);
    let owner: Vec<u32> = owner.iter().zip(&continental).map(|(&k, &c)| if c { host } else { k }).collect();
    // The ocean floor ages away from the plates' edges, as from ridges.
    let edges: Vec<usize> = (0..n).filter(|&i| ctx.g.neighbors(i as Cell).iter().any(|j| owner[j as usize] != owner[i])).collect();
    let dist = distance_km(ctx, &edges);
    let age_ma: Vec<f32> = dist.iter().map(|d| ((d / START_HALF_RATE) as f32).min(START_MAX_AGE_MA)).collect();
    let mut state = State { owner, continental, age_ma, motions: BTreeMap::new(), age_steps: BTreeMap::new(), pressing: BTreeMap::new() };
    let (slow, fast) = START_SPEEDS_CM_YR;
    for (k, centre, cont_share) in plate_centres(ctx, &state) {
        let away = (centre.v() - mid.v() * centre.v().dot(mid.v())).normalized();
        let Some(away) = away else { continue };
        let (dir, speed) = if cont_share > 0.5 { (away.v(), slow) } else { (-away.v(), fast) };
        state.motions.insert(k, motion_moving(centre, dir, speed, ctx.radius_km));
    }
    for &k in &state.owner {
        state.motions.entry(k).or_insert(Motion { pole: UnitVec3::NORTH, rate_deg_per_myr: 0.0 });
    }
    state
}

/// The turning that moves `centre` along tangent `dir` at `speed_cm_yr`.
fn motion_moving(centre: UnitVec3, dir: Vec3, speed_cm_yr: f64, radius_km: f64) -> Motion {
    let pole = centre.v().cross(dir).normalized().unwrap_or(UnitVec3::NORTH);
    Motion { pole, rate_deg_per_myr: (speed_cm_yr * 10.0 / radius_km).to_degrees() }
}

/// Each plate's centre and the share of it that is continental.
fn plate_centres(ctx: &Ctx<'_>, s: &State) -> Vec<(u32, UnitVec3, f64)> {
    let mut sum: BTreeMap<u32, (Vec3, f64, f64)> = BTreeMap::new();
    for (i, &k) in s.owner.iter().enumerate() {
        let e = sum.entry(k).or_insert((ZERO, 0.0, 0.0));
        e.0 = e.0 + ctx.centers[i].v() * ctx.area[i];
        e.1 += ctx.area[i];
        if s.continental[i] {
            e.2 += ctx.area[i];
        }
    }
    sum.into_iter().filter_map(|(k, (v, a, c))| Some((k, v.normalized()?, c / a))).collect()
}

/// Distance from the nearest of `from`, km, along the grid.
fn distance_km(ctx: &Ctx<'_>, from: &[usize]) -> Vec<f64> {
    let n = ctx.centers.len();
    let mut d = vec![f64::INFINITY; n];
    let mut q = VecDeque::new();
    for &i in from {
        d[i] = 0.0;
        q.push_back(i);
    }
    // Breadth-first with relaxation: close enough to geodesic on a 1° grid.
    while let Some(i) = q.pop_front() {
        for j in ctx.g.neighbors(i as Cell).iter() {
            let j = j as usize;
            let nd = d[i] + ctx.centers[i].angle_to(ctx.centers[j]) * ctx.radius_km;
            if nd < d[j] - 1e-9 {
                d[j] = nd;
                q.push_back(j);
            }
        }
    }
    d
}

/// A plate and the cell whose material it brings.
type Claim = (u32, usize);
/// Two plates, the lower id first.
type Pair = (u32, u32);

/// One step: every plate turns, each cell takes the material that turns onto it, gaps fill
/// with new floor, and all crust ages. Returns how often each pair of plates' continents met.
fn step(ctx: &Ctx<'_>, s: &mut State, dt: f64) -> BTreeMap<(u32, u32), Vec<usize>> {
    let turns: Vec<(u32, UnitVec3, f64)> = s.motions.iter().map(|(&k, m)| (k, m.pole, -(m.rate_deg_per_myr * dt).to_radians())).collect();
    let prev = s.clone();
    let claims: Vec<(Option<Claim>, Option<Pair>)> = (0..ctx.centers.len())
        .into_par_iter()
        .map(|i| {
            let x = ctx.centers[i];
            let mut best: Option<(u32, usize)> = None;
            let mut met = None;
            for &(k, pole, angle) in &turns {
                let mut j = ctx.g.locate(x.rotate_about(pole, angle)) as usize;
                if prev.owner[j] != k {
                    // A sample one cell off the plate's material, inside the plate, is a
                    // miss of the sampling, not an edge.
                    let near = ctx.g.neighbors(j as Cell);
                    let own: Vec<usize> = near.iter().map(|c| c as usize).filter(|&c| prev.owner[c] == k).collect();
                    if own.len() * 8 < near.len() * 7 {
                        continue;
                    }
                    j = own[0];
                }
                best = Some(match best {
                    None => (k, j),
                    Some((bk, bj)) => {
                        let (ca, cb) = (prev.continental[bj], prev.continental[j]);
                        if ca && cb {
                            met = Some((bk.min(k), bk.max(k)));
                            if k == prev.owner[i] { (k, j) } else { (bk, bj) }
                        } else if ca != cb {
                            if cb { (k, j) } else { (bk, bj) }
                        } else if prev.age_ma[j] < prev.age_ma[bj] {
                            (k, j)
                        } else {
                            (bk, bj)
                        }
                    }
                });
            }
            (best, met)
        })
        .collect();
    let mut contacts: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    let mut open = Vec::new();
    for (i, (claim, met)) in claims.into_iter().enumerate() {
        if let Some(pair) = met {
            contacts.entry(pair).or_default().push(i);
        }
        match claim {
            Some((k, j)) => {
                s.owner[i] = k;
                s.continental[i] = prev.continental[j];
                s.age_ma[i] = prev.age_ma[j] + dt as f32;
            }
            None => {
                s.owner[i] = 0;
                open.push(i);
            }
        }
    }
    // Gaps between parting plates fill with new floor from the plates beside them.
    let mut q: VecDeque<usize> = VecDeque::new();
    for &i in &open {
        if ctx.g.neighbors(i as Cell).iter().any(|j| s.owner[j as usize] != 0) {
            q.push_back(i);
        }
    }
    while let Some(i) = q.pop_front() {
        if s.owner[i] != 0 {
            continue;
        }
        let Some(k) = ctx.g.neighbors(i as Cell).iter().map(|j| s.owner[j as usize]).filter(|&k| k != 0).min() else { continue };
        s.owner[i] = k;
        s.continental[i] = false;
        s.age_ma[i] = (dt / 2.0) as f32;
        for j in ctx.g.neighbors(i as Cell).iter() {
            if s.owner[j as usize] == 0 {
                q.push_back(j as usize);
            }
        }
    }
    contacts
}

/// Plates whose continents met join: the smaller takes the larger's id and motion.
fn join(ctx: &Ctx<'_>, s: &mut State, contacts: &BTreeMap<(u32, u32), Vec<usize>>, ma: f64, out: &mut Vec<Collision>) {
    let mut size: BTreeMap<u32, f64> = BTreeMap::new();
    for (i, &k) in s.owner.iter().enumerate() {
        *size.entry(k).or_default() += ctx.area[i];
    }
    let mut renamed: BTreeMap<u32, u32> = BTreeMap::new();
    let find = |r: &BTreeMap<u32, u32>, mut k: u32| {
        while let Some(&n) = r.get(&k) {
            k = n;
        }
        k
    };
    let pressing: BTreeMap<(u32, u32), f64> = contacts.iter().map(|(&pair, cells)| (pair, s.pressing.get(&pair).copied().unwrap_or(0.0) + cells.iter().map(|&i| ctx.area[i]).sum::<f64>())).collect();
    s.pressing = pressing;
    let most = JOIN_OVERLAP_SHARE * 4.0 * std::f64::consts::PI;
    let mut pairs: Vec<(&(u32, u32), &Vec<usize>)> = contacts.iter().filter(|(pair, _)| s.pressing.get(pair).copied().unwrap_or(0.0) >= most).collect();
    pairs.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then(a.0.cmp(b.0)));
    for (&(a, b), cells) in pairs {
        let (a, b) = (find(&renamed, a), find(&renamed, b));
        if a == b {
            continue;
        }
        let (kept, joined) = if size.get(&a).copied().unwrap_or(0.0) >= size.get(&b).copied().unwrap_or(0.0) { (a, b) } else { (b, a) };
        renamed.insert(joined, kept);
        *size.entry(kept).or_default() += size.get(&joined).copied().unwrap_or(0.0);
        let at = UnitVec3::centroid(cells.iter().map(|&i| ctx.centers[i])).unwrap_or(ctx.centers[cells[0]]);
        out.push(Collision { ma, kept, joined, at });
    }
    if renamed.is_empty() {
        return;
    }
    for k in &mut s.owner {
        *k = find(&renamed, *k);
    }
    s.motions.retain(|k, _| !renamed.contains_key(k));
}

/// Small pockets of ocean floor enclosed by one plate's continent fill and become continental.
fn fill_trapped(ctx: &Ctx<'_>, s: &mut State) {
    let n = s.owner.len();
    let mut seen = vec![false; n];
    let most = TRAPPED_SHARE * 4.0 * std::f64::consts::PI;
    for start in 0..n {
        if s.continental[start] || seen[start] {
            continue;
        }
        let k = s.owner[start];
        let (mut q, mut pocket, mut area, mut open) = (vec![start], Vec::new(), 0.0, false);
        seen[start] = true;
        while let Some(i) = q.pop() {
            pocket.push(i);
            area += ctx.area[i];
            for j in ctx.g.neighbors(i as Cell).iter() {
                let j = j as usize;
                if s.owner[j] != k {
                    open = true;
                } else if !s.continental[j] && !seen[j] {
                    seen[j] = true;
                    q.push(j);
                }
            }
        }
        if !open && area <= most {
            for i in pocket {
                s.continental[i] = true;
            }
        }
    }
}

/// Plates grown too small join the neighbour they share most edge with.
fn absorb_small(ctx: &Ctx<'_>, s: &mut State) {
    let mut size: BTreeMap<u32, f64> = BTreeMap::new();
    for (i, &k) in s.owner.iter().enumerate() {
        *size.entry(k).or_default() += ctx.area[i];
    }
    s.motions.retain(|k, _| size.contains_key(k));
    let small: BTreeSet<u32> = size.iter().filter(|(_, a)| **a < SMALLEST_SHARE * 4.0 * std::f64::consts::PI).map(|(&k, _)| k).collect();
    if small.is_empty() || size.len() <= 2 {
        return;
    }
    let mut border: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for i in 0..s.owner.len() {
        let a = s.owner[i];
        if !small.contains(&a) {
            continue;
        }
        for j in ctx.g.neighbors(i as Cell).iter() {
            let b = s.owner[j as usize];
            if b != a && !small.contains(&b) {
                *border.entry((a, b)).or_default() += 1;
            }
        }
    }
    let mut into: BTreeMap<u32, (usize, u32)> = BTreeMap::new();
    for (&(a, b), &n) in &border {
        let e = into.entry(a).or_insert((0, b));
        if n > e.0 {
            *e = (n, b);
        }
    }
    for k in &mut s.owner {
        if let Some(&(_, b)) = into.get(k) {
            *k = b;
        }
    }
    s.motions.retain(|k, _| !into.contains_key(k));
}

/// The largest plate splits in two along a bent great circle through its middle, and the
/// halves start to part: plates are made as well as consumed, so their number holds.
fn split_largest(ctx: &Ctx<'_>, s: &mut State, seed: Seed) {
    let mut size: BTreeMap<u32, f64> = BTreeMap::new();
    for (i, &k) in s.owner.iter().enumerate() {
        *size.entry(k).or_default() += ctx.area[i];
    }
    let Some((&k, &total)) = size.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))) else { return };
    if total < SPLIT_SHARE * 4.0 * std::f64::consts::PI {
        return;
    }
    let Some(centre) = UnitVec3::centroid((0..s.owner.len()).filter(|&i| s.owner[i] == k).map(|i| ctx.centers[i])) else { return };
    let bearing = seed::range(seed.child(b"bearing"), 0.0, 180.0).to_radians();
    let along = centre.east() * bearing.sin() + centre.north() * bearing.cos();
    let across = centre.v().cross(along);
    let bend = TerrainNoise::new(seed.child(b"bend").value());
    let on_plate = |i: usize| s.owner[i] == k;
    let side: Vec<bool> = (0..s.owner.len()).map(|i| on_plate(i) && ctx.centers[i].v().dot(across) + SPLIT_WANDER * bend.fbm(ctx.centers[i], 3.0, 4) > 0.0).collect();
    let reach = (0..s.owner.len()).filter(|&i| on_plate(i)).map(|i| ctx.centers[i].v().dot(along).atan2(ctx.centers[i].v().dot(centre.v()))).fold(0.0_f64, |m, a| m.max(a.abs()));
    let part: f64 = side.iter().zip(ctx.area).filter(|(s, _)| **s).map(|(_, a)| a).sum();
    if part < 0.15 * total || part > 0.85 * total {
        return;
    }
    let new = s.motions.keys().max().copied().unwrap_or(0).max(s.owner.iter().copied().max().unwrap_or(0)) + 1;
    for (i, &on) in side.iter().enumerate() {
        if on {
            s.owner[i] = new;
        }
    }
    let old = s.motions.get(&k).copied().unwrap_or(Motion { pole: UnitVec3::NORTH, rate_deg_per_myr: 0.0 });
    // The halves turn apart about a pole just past the rift's far end, so the whole rift
    // opens, widest at the other end (as the Atlantic opened from the south).
    let end = seed::range(seed.child(b"end"), 0.0, 1.0) < 0.5;
    let toward = if end { along } else { -along };
    let tilt = (reach + SPLIT_POLE_PAST_RAD).min(std::f64::consts::FRAC_PI_2);
    let pole = (centre.v() * tilt.cos() + toward * tilt.sin()).normalized().unwrap_or(UnitVec3::NORTH);
    let lever = pole.v().cross(centre.v()).norm().max(0.1);
    let sense = if pole.v().cross(centre.v()).dot(across) > 0.0 { 1.0 } else { -1.0 };
    let apart = pole.v() * (sense * (SPLIT_PARTING_CM_YR * 10.0 / (ctx.radius_km * lever)).to_degrees());
    s.age_steps.insert(new, (0, apart));
    s.age_steps.insert(k, (0, -apart));
    s.motions.insert(new, Motion::from_omega(old.omega() + apart).unwrap_or(old));
    s.motions.insert(k, Motion::from_omega(old.omega() - apart).unwrap_or(old));
}

/// The plates' edges, from both sides: per plate, the pull and push on it (a torque), its
/// edge and the share of that edge where its floor sinks.
struct Edges {
    torque: BTreeMap<u32, Vec3>,
    edge: BTreeMap<u32, f64>,
    slab: BTreeMap<u32, f64>,
    upper: BTreeMap<u32, f64>,
}

fn edges(ctx: &Ctx<'_>, s: &State) -> Edges {
    let mut e = Edges { torque: BTreeMap::new(), edge: BTreeMap::new(), slab: BTreeMap::new(), upper: BTreeMap::new() };
    let r = ctx.radius_km;
    for i in 0..s.owner.len() {
        let a = s.owner[i];
        for j in ctx.g.neighbors(i as Cell).iter() {
            let j = j as usize;
            let b = s.owner[j];
            if b == a || j < i {
                continue;
            }
            let (xi, xj) = (ctx.centers[i].v(), ctx.centers[j].v());
            let Some(x) = (xi + xj).normalized().map(UnitVec3::v) else { continue };
            // Across the edge from a to b.
            let Some(n) = ((xj - xi) - x * (xj - xi).dot(x)).normalized().map(UnitVec3::v) else { continue };
            let len = ctx.centers[i].angle_to(ctx.centers[j]) * r;
            let (ma, mb) = (s.motions.get(&a).map_or(ZERO, |m| m.omega()), s.motions.get(&b).map_or(ZERO, |m| m.omega()));
            let closing = (ma.cross(x) - mb.cross(x)).dot(n);
            *e.edge.entry(a).or_default() += len;
            *e.edge.entry(b).or_default() += len;
            let mut pull = |k: u32, dir: Vec3, f: f64| {
                let t = e.torque.entry(k).or_insert(ZERO);
                *t = *t + x.cross(dir) * (f * len);
            };
            if closing > 0.0 {
                let (ca, cb) = (s.continental[i], s.continental[j]);
                let sinks = match (ca, cb) {
                    (true, true) => {
                        pull(a, -n, COLLISION_RESIST);
                        pull(b, n, COLLISION_RESIST);
                        None
                    }
                    (false, true) => Some(a),
                    (true, false) => Some(b),
                    (false, false) => Some(if s.age_ma[i] >= s.age_ma[j] { a } else { b }),
                };
                if let Some(k) = sinks {
                    let (down, up, toward_up) = if k == a { (a, b, n) } else { (b, a, -n) };
                    pull(down, toward_up, 1.0);
                    pull(up, -toward_up, TRENCH_SUCTION);
                    *e.slab.entry(down).or_default() += len;
                    *e.upper.entry(up).or_default() += len;
                }
            } else {
                pull(a, -n, RIDGE_PUSH);
                pull(b, n, RIDGE_PUSH);
            }
        }
    }
    e
}

/// New motions from the plates' edges: each plate turns toward its slabs and away from its
/// ridges, at the slab-pull fit's speed for the share of its edge that sinks; half the way
/// from its old motion.
fn follow_edges(ctx: &Ctx<'_>, s: &State, vigour: f64) -> BTreeMap<u32, Motion> {
    let e = edges(ctx, s);
    let centres: BTreeMap<u32, UnitVec3> = plate_centres(ctx, s).into_iter().map(|(k, c, _)| (k, c)).collect();
    let mut out = BTreeMap::new();
    for (&k, old) in &s.motions {
        let Some(&centre) = centres.get(&k) else { continue };
        let edge = e.edge.get(&k).copied().unwrap_or(0.0).max(f64::MIN_POSITIVE);
        let (share, upper) = (e.slab.get(&k).copied().unwrap_or(0.0) / edge, e.upper.get(&k).copied().unwrap_or(0.0) / edge);
        let speed = ((SLAB_FREE_CM_YR + SLAB_PULL_CM_YR * share + SUCTION_CM_YR * upper) * vigour * vigour).min(MAX_SPEED_CM_YR);
        let new = e.torque.get(&k).and_then(|t| t.normalized()).map_or(old.omega(), |pole| {
            let lever = pole.v().cross(centre.v()).norm().max(0.3);
            pole.v() * (speed * 10.0 / (ctx.radius_km * lever)).to_degrees()
        });
        let parting = s.age_steps.get(&k).filter(|a| a.0 < FRESH_RIFT_STEPS).map_or(ZERO, |a| a.1);
        out.insert(k, Motion::from_omega((old.omega() + new) * 0.5 + parting).unwrap_or(*old));
    }
    out
}

impl Drift {
    /// Plates at the end of the run.
    #[must_use]
    pub fn plate_count(&self) -> usize {
        self.state.motions.len()
    }

    /// Continental crust at the end, steradians.
    #[must_use]
    pub fn continental_sr(&self) -> f64 {
        self.state.continental.iter().enumerate().filter(|(_, c)| **c).map(|(i, _)| self.grid.area_sr(i as Cell)).sum()
    }

    /// Each plate's motion at the end.
    #[must_use]
    pub fn motions(&self) -> &BTreeMap<u32, Motion> {
        &self.state.motions
    }

    /// Each plate's share of edge where its floor sinks, and its speed at its centre, cm/yr.
    #[must_use]
    pub fn plate_slabs(&self, radius_km: f64) -> BTreeMap<u32, (f64, f64)> {
        let centers: Vec<UnitVec3> = self.grid.cells().map(|c| self.grid.center(c)).collect();
        let area: Vec<f64> = self.grid.cells().map(|c| self.grid.area_sr(c)).collect();
        let ctx = Ctx { g: &self.grid, centers: &centers, area: &area, radius_km };
        let e = edges(&ctx, &self.state);
        plate_centres(&ctx, &self.state)
            .into_iter()
            .filter_map(|(k, c, _)| {
                let m = self.state.motions.get(&k)?;
                let share = e.slab.get(&k).copied().unwrap_or(0.0) / e.edge.get(&k).copied().unwrap_or(0.0).max(f64::MIN_POSITIVE);
                Some((k, (share, (m.omega() * 1f64.to_radians()).cross(c.v()).norm() * radius_km / 10.0)))
            })
            .collect()
    }

    /// Today on a world's grid: each cell reads the run's end at a point bent slightly by
    /// noise, so coasts and plate edges wander at the world's own resolution.
    #[must_use]
    pub fn read(&self, grid: &dyn Grid) -> Present {
        let (we, wn) = (TerrainNoise::new(self.warp.0), TerrainNoise::new(self.warp.1));
        let at: Vec<usize> =
            (0..grid.len()).into_par_iter().map(|c| self.grid.locate(warped(grid.center(c as Cell), &we, &wn, (READ_WARP_RAD, READ_WARP_CYCLES_PER_RAD, READ_WARP_OCTAVES))) as usize).collect();
        Present {
            owner: at.iter().map(|&j| self.state.owner[j]).collect(),
            crust: at.iter().map(|&j| if self.state.continental[j] { CrustType::Continental } else { CrustType::Oceanic }).collect(),
            ocean_age_ma: at.iter().map(|&j| if self.state.continental[j] { 0.0 } else { self.state.age_ma[j] }).collect(),
        }
    }

    /// Today's plates on a world's grid, with their motions, from what [`Drift::read`] gives.
    #[must_use]
    pub fn plates(&self, grid: &dyn Grid, present: &Present) -> Partition<Plate> {
        let mut table = Table::new();
        let mut sum: BTreeMap<u32, Vec3> = BTreeMap::new();
        for (c, &k) in present.owner.iter().enumerate() {
            let e = sum.entry(k).or_insert(ZERO);
            *e = *e + grid.center(c as Cell).v() * grid.area_sr(c as Cell);
        }
        for (&k, v) in &sum {
            let m = self.state.motions.get(&k).copied().unwrap_or(Motion { pole: UnitVec3::NORTH, rate_deg_per_myr: 0.0 });
            let seed_point = v.normalized().unwrap_or(UnitVec3::NORTH);
            table.insert(Key(u64::from(k)), Plate { name: format!("Plate {k}"), euler_pole: m.pole, rate_deg_per_myr: m.rate_deg_per_myr, seed_point });
        }
        Partition { owner: Field::from_values(grid.spec(), present.owner.clone()), table }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn coarse() -> DriftParams {
        DriftParams { resolution_deg: 2.0, ..DriftParams::default() }
    }

    fn continents(g: &EquirectGrid, continental: &[bool], min_sr: f64) -> usize {
        let mut seen = vec![false; continental.len()];
        let mut count = 0;
        for start in 0..continental.len() {
            if !continental[start] || seen[start] {
                continue;
            }
            let (mut q, mut area) = (vec![start], 0.0);
            seen[start] = true;
            while let Some(i) = q.pop() {
                area += g.area_sr(i as Cell);
                for j in g.neighbors(i as Cell).iter() {
                    let j = j as usize;
                    if continental[j] && !seen[j] {
                        seen[j] = true;
                        q.push(j);
                    }
                }
            }
            if area >= min_sr {
                count += 1;
            }
        }
        count
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-001"))]
    fn a_supercontinent_to_start() {
        let d = run(Seed(3), 6371.0, 1.0, &DriftParams { duration_myr: 0.0, ..coarse() });
        let share = d.continental_sr() / (4.0 * std::f64::consts::PI);
        assert!((share - 0.4).abs() < 0.02, "continental share {share:.3}");
        assert_eq!(continents(&d.grid, &d.state.continental, 0.01 * 4.0 * std::f64::consts::PI), 1, "one mass");
        let on: BTreeSet<u32> = d.state.owner.iter().zip(&d.state.continental).filter(|(_, c)| **c).map(|(k, _)| *k).collect();
        assert_eq!(on.len(), 1, "one plate carries it");
        assert!(d.plate_count() >= 3, "{} plates", d.plate_count());
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-002"))]
    fn continents_never_sink() {
        for s in [1, 2, 3] {
            let d = run(Seed(s), 6371.0, 1.0, &coarse());
            let kept = d.continental_sr() / d.start_continental_sr;
            assert!((kept - 1.0).abs() < 0.1, "seed {s}: {kept:.3} of the start's continental crust");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-003"))]
    fn the_supercontinent_breaks_up() {
        for s in [1, 2, 3] {
            let d = run(Seed(s), 6371.0, 1.0, &coarse());
            let n = continents(&d.grid, &d.state.continental, 0.005 * 4.0 * std::f64::consts::PI);
            assert!(n >= 3, "seed {s}: {n} continents");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-004"))]
    fn young_ocean_floor() {
        let p = coarse();
        for s in [1, 2, 3] {
            let d = run(Seed(s), 6371.0, 1.0, &p);
            let mut ages: Vec<(f32, f64)> = (0..d.state.owner.len()).filter(|&i| !d.state.continental[i]).map(|i| (d.state.age_ma[i], d.grid.area_sr(i as Cell))).collect();
            ages.sort_by(|a, b| a.0.total_cmp(&b.0));
            let total: f64 = ages.iter().map(|a| a.1).sum();
            let share_under = |ma: f32| ages.iter().filter(|a| a.0 < ma).map(|a| a.1).sum::<f64>() / total;
            let (young, younger) = (share_under(p.duration_myr as f32), share_under((p.duration_myr / 3.0) as f32));
            assert!(young > 0.5 && younger >= 0.5, "seed {s}: {young:.2} younger than the run, {younger:.2} than a third of it");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-005"))]
    fn slabs_drive_plates() {
        let mut plates: Vec<(f64, f64)> = Vec::new();
        for s in [1, 2, 3] {
            plates.extend(run(Seed(s), 6371.0, 1.0, &coarse()).plate_slabs(6371.0).into_values());
        }
        plates.sort_by(|a, b| a.0.total_cmp(&b.0));
        let third = plates.len() / 3;
        let mean = |v: &[(f64, f64)]| v.iter().map(|p| p.1).sum::<f64>() / v.len() as f64;
        let (least, most) = (mean(&plates[..third]), mean(&plates[plates.len() - third..]));
        assert!(most > 1.5 * least, "the third with most slab {most:.1} cm/yr, with least {least:.1}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-006"))]
    fn colliding_continents_join() {
        // Two continents on two plates on the equator, closing at 5 cm/yr each.
        let g = EquirectGrid::new(180, 90).unwrap();
        let centers: Vec<UnitVec3> = g.cells().map(|c| g.center(c)).collect();
        let area: Vec<f64> = g.cells().map(|c| g.area_sr(c)).collect();
        let ctx = Ctx { g: &g, centers: &centers, area: &area, radius_km: 6371.0 };
        let lon = |i: usize| centers[i].to_lat_lon().lon_deg;
        let owner: Vec<u32> = (0..centers.len()).map(|i| if lon(i) < 0.0 { 1 } else { 2 }).collect();
        let continental: Vec<bool> = (0..centers.len()).map(|i| centers[i].to_lat_lon().lat_deg.abs() < 20.0 && (lon(i).abs() - 10.0).abs() < 8.0).collect();
        let east = |l: f64, sign: f64| motion_moving(UnitVec3::from_lat_lon(0.0, l), UnitVec3::from_lat_lon(0.0, l).east() * sign, 5.0, 6371.0);
        let mut s = State {
            owner,
            continental,
            age_ma: vec![50.0; centers.len()],
            motions: BTreeMap::from([(1, east(-90.0, 1.0)), (2, east(90.0, -1.0))]),
            age_steps: BTreeMap::new(),
            pressing: BTreeMap::new(),
        };
        let mut out = Vec::new();
        for k in 0..20 {
            let contacts = step(&ctx, &mut s, 5.0);
            join(&ctx, &mut s, &contacts, 100.0 - 5.0 * f64::from(k), &mut out);
        }
        assert_eq!(out.len(), 1, "{out:?}");
        assert!(s.owner.iter().all(|&k| k == out[0].kept), "one plate left");
        assert!(out[0].at.to_lat_lon().lon_deg.abs() < 5.0 && out[0].ma < 100.0, "{:?}", out[0]);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-007"))]
    fn deterministic() {
        let (a, b) = (run(Seed(5), 6371.0, 1.0, &coarse()), run(Seed(5), 6371.0, 1.0, &coarse()));
        assert_eq!(a.state, b.state);
        assert_eq!(a.collisions, b.collisions);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-008"))]
    fn any_width() {
        let d = run(Seed(4), 6371.0, 1.0, &coarse());
        let (small, large) = (EquirectGrid::new(256, 128).unwrap(), EquirectGrid::new(512, 256).unwrap());
        let (a, b) = (d.read(&small), d.read(&large));
        let mut same = 0;
        for c in small.cells() {
            let (x, y) = (c as usize % 256, c as usize / 256);
            let block: Vec<usize> = [(0, 0), (1, 0), (0, 1), (1, 1)].iter().map(|(dx, dy)| (2 * y + dy) * 512 + 2 * x + dx).collect();
            let owner = block.iter().filter(|&&j| b.owner[j] == a.owner[c as usize]).count();
            let crust = block.iter().filter(|&&j| b.crust[j] == a.crust[c as usize]).count();
            if owner >= 2 && crust >= 2 {
                same += 1;
            }
        }
        let share = f64::from(same) / small.len() as f64;
        assert!(share >= 0.95, "{share:.3} of cells agree");
    }
}
