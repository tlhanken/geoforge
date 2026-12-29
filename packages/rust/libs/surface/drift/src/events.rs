//! What happens between steps: the start, continents joining, rifting, plates splitting and
//! small plates absorbed.

use std::collections::BTreeMap;

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::seed::{self, Seed};
use geoforge_surface_common::noise::TerrainNoise;

use crate::forces::{centres, turning};
use crate::world::{Contacts, Crust, Ctx, Snapshot, World, pieces, world_from};
use crate::{Collision, DriftParams, MAX_SPEED_CM_YR, Rift};

/// The supercontinent gathers this many continents, their middles up to this far from its
/// own (degrees), and its edge wanders this far (radians).
const SUPER_BLOCKS: u64 = 6;
const SUPER_SPREAD_DEG: f64 = 50.0;
const SUPER_WANDER_RAD: f64 = 0.25;
/// The supercontinent's embayment: its radius (degrees, drawn between), how far its middle
/// lies from the supercontinent's (degrees), and how strongly it keeps continent out.
const BAY_DEG: (f64, f64) = (15.0, 35.0);
const BAY_FROM_MIDDLE_DEG: f64 = 55.0;
const BAY_DEPTH: f64 = 3.0;
/// How far an ocean plate's start wanders from a seed's Voronoi cell, radians.
const PLATE_WANDER_RAD: f64 = 0.15;
/// Half the spreading rate that made the start's ocean floor, km/Myr (2.5 cm/yr), and its
/// oldest floor, Myr (little older survives on Earth).
const START_HALF_RATE: f64 = 25.0;
const START_MAX_AGE: f64 = 180.0;
/// The ocean's plates close on the supercontinent at the start, cm/yr.
const START_CLOSING_CM_YR: f64 = 4.0;
/// Two plates' continents join once the crust shortened between them adds up to this share of
/// the surface (~3 million km², about what India has shortened against Asia since they met):
/// a collision presses on, its plates apart and its crust piling up, until they move as one.
const JOIN_SHARE: f64 = 0.006;
/// Share of accumulated continental shortening retained after one step without contact, so a
/// single-step grid flicker does not erase a sustained collision.
const PRESSING_DECAY: f64 = 0.75;
/// A continent of at least this share of the surface (~20 million km²) can rift; a larger one
/// rifts sooner: on average after [`RIFT_EVERY_MYR`] × 100 million km² ÷ its area (Pangaea's
/// ~200 million km² within ~30 Myr; a continent of 50, ~120 Myr).
const RIFT_MIN_SHARE: f64 = 0.039;
const RIFT_EVERY_MYR: f64 = 60.0;
const RIFT_REF_SHARE: f64 = 0.196;
/// A rift cuts a continent into pieces of at least this share of it each.
const RIFT_BALANCE: f64 = 0.3;
/// How far a rift wanders from its great circle (in the circle's sine), from how coarsely,
/// through how many octaves: rifted margins bend at every scale, from Africa's bulge against
/// the Americas' embayment to promontories and embayments a few hundred km across (Guinea,
/// the Niger delta, the Grand Banks, Biscay).
const RIFT_WANDER: f64 = 0.55;
const RIFT_WANDER_CYCLES_PER_RAD: f64 = 2.0;
const RIFT_WANDER_OCTAVES: u32 = 6;
/// How far the seams between the supercontinent's continents wander, in the distance (for its
/// size) that sets which continent a place belongs to, and how finely: sutures meander round
/// their blocks' promontories.
const SEAM_WANDER: f64 = 0.15;
const SEAM_WANDER_CYCLES_PER_RAD: f64 = 3.0;
/// A fresh rift opens at this rate at its middle (cm/yr, the two sides together) for this
/// long (Myr), about a pole on its line this far (degrees) past the continent's end.
const RIFT_OPENING_CM_YR: f64 = 4.0;
const RIFT_OPENING_MYR: f64 = 50.0;
const RIFT_POLE_PAST_DEG: f64 = 25.0;
/// An ocean plate of at least this share of the surface splits while plates are fewer than
/// wanted (pure-ocean plates with at most [`SPLIT_MAX_CONTINENT`] continent are chosen first;
/// if none exist, a mixed plate up to [`SPLIT_FALLBACK_MAX_CONTINENT`] may split strictly
/// through its ocean).
const SPLIT_MIN_SHARE: f64 = 0.05;
const SPLIT_MAX_CONTINENT: f64 = 0.1;
const SPLIT_FALLBACK_MAX_CONTINENT: f64 = 0.6;
const SPLIT_OPENING_CM_YR: f64 = 2.0;
/// A plate under this share of the surface (~1 million km²) joins its longest neighbour.
const SMALLEST_SHARE: f64 = 0.002;

fn random_point(s: Seed) -> UnitVec3 {
    let z = seed::range(s.child(b"z"), -1.0, 1.0);
    let lon = seed::range(s.child(b"lon"), -180.0, 180.0);
    UnitVec3::from_lat_lon(z.asin().to_degrees(), lon)
}

fn warped(p: UnitVec3, e: &TerrainNoise, n: &TerrainNoise, (amp, freq, octaves): (f64, f64, u32)) -> UnitVec3 {
    let d = p.east() * e.fbm(p, freq, octaves) + p.north() * n.fbm(p, freq, octaves);
    (p.v() + d * amp).normalized().unwrap_or(p)
}

/// The start: the world's continental crust in one supercontinent on one plate, the ocean cut
/// into plates (Voronoi cells of seeds in it, bent by noise) closing on it, their floor aging
/// away from the plates' edges as from ridges.
pub(crate) fn start(ctx: &Ctx, seed: Seed, p: &DriftParams) -> World {
    let n = ctx.len();
    let mid = random_point(seed.child(b"supercontinent"));
    let edge = TerrainNoise::new(seed.child(b"supercontinent-edge").value());
    // The continents it gathered: blocks round its middle, each its own size.
    let blocks: Vec<(UnitVec3, f64)> = (0..SUPER_BLOCKS)
        .map(|k| {
            let s = seed.child_u64(b"block", k);
            let off = seed::range(s.child(b"off"), 0.0, SUPER_SPREAD_DEG).to_radians();
            (mid.travel(seed::range(s.child(b"bearing"), 0.0, 360.0), off), seed::range(s.child(b"size"), 0.6, 1.0))
        })
        .collect();
    // The ocean it closes round (Pangaea's Tethys): an embayment reaching in from its edge.
    let bay_rad = seed::range(seed.child(b"bay-size"), BAY_DEG.0, BAY_DEG.1).to_radians();
    let bay = mid.travel(seed::range(seed.child(b"bay-bearing"), 0.0, 360.0), BAY_FROM_MIDDLE_DEG.to_radians());
    let in_bay = |p: UnitVec3| (1.0 - p.angle_to(bay) / bay_rad).max(0.0);
    let key = |p: UnitVec3| blocks.iter().map(|(c, r)| p.angle_to(*c) / r).fold(f64::INFINITY, f64::min) + SUPER_WANDER_RAD * edge.fbm(p, 3.0, 5) + BAY_DEPTH * in_bay(p);
    let mut order: Vec<(f64, usize)> = (0..n).map(|i| (key(ctx.centers[i]), i)).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let goal = ctx.share(p.continental_share);
    let mut continental = vec![false; n];
    let mut acc = 0.0;
    for (_, i) in order {
        if acc >= goal {
            break;
        }
        continental[i] = true;
        acc += ctx.area[i];
    }
    // Seeds in the ocean, one per ocean plate.
    let mut seeds = Vec::new();
    for k in 0..4096_u64 {
        if seeds.len() + 2 >= p.plates.max(3) {
            break;
        }
        let q = random_point(seed.child_u64(b"plate", k));
        if !continental[ctx.locate(q)] {
            seeds.push(q);
        }
    }
    let (we, wn) = (TerrainNoise::new(seed.child(b"plate-warp-e").value()), TerrainNoise::new(seed.child(b"plate-warp-n").value()));
    // Its two halves either side of the embayment's axis are two plates (Laurasia and
    // Gondwana), welded at its back; the embayment's floor rides one of them and sinks under
    // the other's shore.
    let axis = mid.v().cross(bay.v()).normalized().map_or(mid.east(), UnitVec3::v);
    let halves = TerrainNoise::new(seed.child(b"halves").value());
    let half = |p: UnitVec3| if p.v().dot(axis) + SEAM_WANDER * halves.fbm(p, SEAM_WANDER_CYCLES_PER_RAD, 5) > 0.0 { 1 } else { 2 };
    let owner: Vec<u32> = (0..n)
        .map(|i| {
            let p = ctx.centers[i];
            if continental[i] || seeds.is_empty() {
                return half(p);
            }
            if in_bay(p) > 0.0 && half(p) == 2 {
                return 2;
            }
            let q = warped(p, &we, &wn, (PLATE_WANDER_RAD, 2.0, 4));
            let k = (0..seeds.len()).min_by(|&a, &b| q.angle_to(seeds[a]).total_cmp(&q.angle_to(seeds[b]))).unwrap_or(0);
            k as u32 + 3
        })
        .collect();
    let ridges: Vec<usize> = (0..n).filter(|&i| !continental[i] && ctx.neighbors(i).any(|j| owner[j] != owner[i] && !continental[j])).collect();
    let dist = crate::read::distance_km(ctx, &ridges, |i| !continental[i]);
    // Each continental cell belongs to the continent nearest it for that continent's size, the
    // seams between them wandering.
    let seams: Vec<TerrainNoise> = (0..SUPER_BLOCKS).map(|k| TerrainNoise::new(seed.child_u64(b"block-seam", k).value())).collect();
    let from = |p: UnitVec3, k: usize| p.angle_to(blocks[k].0) / blocks[k].1 + SEAM_WANDER * seams[k].fbm(p, SEAM_WANDER_CYCLES_PER_RAD, 5);
    let block = |p: UnitVec3| (0..blocks.len()).min_by(|&a, &b| from(p, a).total_cmp(&from(p, b))).map_or(1, |k| k as u8 + 1);
    let crust: Vec<Crust> =
        (0..n).map(|i| if continental[i] { Crust::continent(-1000.0, block(ctx.centers[i])) } else { Crust::floor(-(dist[i] / START_HALF_RATE).min(START_MAX_AGE) as f32) }).collect();
    let now = Snapshot { owner, crust };
    let mut w = world_from(ctx, now, &BTreeMap::new());
    let centres = centres(ctx, &w);
    for plate in &mut w.plates {
        let Some(&c) = centres.get(&plate.id) else { continue };
        if plate.id <= 2 {
            continue;
        }
        // Toward the supercontinent: about the pole that turns c toward mid.
        if let Some(pole) = c.v().cross(mid.v()).normalized() {
            plate.omega = turning(pole, c, START_CLOSING_CM_YR, ctx.radius_km);
        }
    }
    w
}

/// Plates whose continents have pressed together long enough join, the smaller into the
/// larger; the shortened crust built up so far is in `pressing`.
pub(crate) fn join_pressed(ctx: &Ctx, w: &mut World, contacts: &Contacts, pressing: &mut BTreeMap<(u32, u32), f64>, ma: f64, out: &mut Vec<Collision>) {
    pressing.retain(|pair, v| {
        if !contacts.contains_key(pair) {
            *v *= PRESSING_DECAY;
        }
        *v >= 1e-6
    });
    for (&pair, (a, _)) in contacts {
        *pressing.entry(pair).or_default() += a;
    }
    let most = ctx.share(JOIN_SHARE);
    let ready: Vec<((u32, u32), Vec<usize>)> = contacts.iter().filter(|(pair, _)| pressing.get(*pair).copied().unwrap_or(0.0) >= most).map(|(&pair, (_, cells))| (pair, cells.clone())).collect();
    for ((a, b), cells) in ready {
        let areas = w.areas(ctx);
        let (Some(&aa), Some(&ab)) = (areas.get(&a), areas.get(&b)) else { continue };
        let (kept, gone) = if aa >= ab { (a, b) } else { (b, a) };
        let at = UnitVec3::centroid(cells.iter().map(|&i| ctx.centers[i])).unwrap_or(ctx.centers[cells[0]]);
        w.join(ctx, kept, gone);
        pressing.retain(|&(x, y), _| x != gone && y != gone);
        out.push(Collision { ma, kept, joined: gone, at });
    }
}

/// Continents on each plate now: (plate, cells, area).
fn continents(ctx: &Ctx, w: &World) -> Vec<(u32, Vec<usize>, f64)> {
    let mut out: Vec<(u32, Vec<usize>, f64)> = Vec::new();
    for p in &w.plates {
        for (cells, area) in pieces(ctx, |i| w.now.owner[i] == p.id && w.now.crust[i].continental) {
            out.push((p.id, cells, area));
        }
    }
    out.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
    out
}

/// Fallback bent great-circle rift when a continent is too narrow or irregular for a
/// balanced triple-junction cut.
fn fallback_rift(ctx: &Ctx, w: &mut World, (plate, cells, area, mid): (u32, &[usize], f64, UnitVec3), open_cm_yr: f64, s: Seed) -> Option<u32> {
    let bend = TerrainNoise::new(s.child(b"bend").value());
    let base = seed::range(s.child(b"bearing"), 0.0, 180.0);
    let cut = |bearing: f64| {
        let b = bearing.to_radians();
        let along = mid.east() * b.sin() + mid.north() * b.cos();
        let across = mid.v().cross(along);
        move |x: UnitVec3| bent(x, across, &bend) > 0.0
    };
    let share = |bearing: f64| {
        let side = cut(bearing);
        cells.iter().filter(|&&i| side(ctx.centers[i])).map(|&i| ctx.area[i]).sum::<f64>() / area
    };
    let bearings: Vec<f64> = (0..12).map(|k| base + 15.0 * f64::from(k)).collect();
    let fair: Vec<f64> = bearings.iter().copied().filter(|&b| (RIFT_BALANCE..=1.0 - RIFT_BALANCE).contains(&share(b))).collect();
    let bearing = if fair.is_empty() {
        bearings.iter().copied().min_by(|a, b| (share(*a) - 0.5).abs().total_cmp(&(share(*b) - 0.5).abs())).unwrap_or(base)
    } else {
        fair[(seed::unit(s.child(b"pick")) * fair.len() as f64) as usize % fair.len()]
    };
    let b = bearing.to_radians();
    let along = mid.east() * b.sin() + mid.north() * b.cos();
    let toward = if seed::unit(s.child(b"end")) < 0.5 { along } else { -along };
    let reach = cells.iter().map(|&i| ctx.centers[i].v().dot(toward).atan2(ctx.centers[i].v().dot(mid.v()))).fold(0.0_f64, f64::max);
    let open = opening(mid, toward, mid.v().cross(along), (reach + RIFT_POLE_PAST_DEG.to_radians()).min(std::f64::consts::FRAC_PI_2), ctx.radius_km);
    w.split(ctx, plate, cut(bearing), open * open_cm_yr, RIFT_OPENING_MYR)
}

/// A large continent may rift this step (at most one does): the larger and more vigorous the
/// world, the likelier. Rifts follow low-cost sutures from an interior triple junction and
/// leave the third arm as a volume-conserving failed rift, falling back to a bent great circle
/// on narrow continents.
pub(crate) fn maybe_rift(ctx: &Ctx, w: &mut World, seed: Seed, vigour: f64, dt: f64, ma: f64, out: &mut Vec<Rift>) {
    let least = ctx.share(RIFT_MIN_SHARE);
    let vigour_scale = vigour.clamp(0.25, 4.0);
    let open_cm_yr = (RIFT_OPENING_CM_YR * vigour.clamp(0.5, 3.0)).min(MAX_SPEED_CM_YR);
    for (plate, cells, area) in continents(ctx, w) {
        if area < least {
            break;
        }
        let s = seed.child_u64(b"plate", u64::from(plate));
        let rate = vigour_scale * area / ctx.share(RIFT_REF_SHARE) / RIFT_EVERY_MYR;
        if seed::unit(s.child(b"happens")) >= 1.0 - (-rate * dt).exp() {
            continue;
        }
        let Some(mid) = UnitVec3::centroid(cells.iter().map(|&i| ctx.centers[i])) else { continue };
        if let Some(plan) = crate::rift::plan(ctx, w, &cells, area, mid, RIFT_BALANCE, s) {
            let toward = if seed::unit(s.child(b"end")) < 0.5 { plan.along } else { -plan.along };
            let reach = cells.iter().map(|&i| ctx.centers[i].v().dot(toward).atan2(ctx.centers[i].v().dot(plan.tj.v()))).fold(0.0_f64, f64::max);
            let open = opening(plan.tj, toward, plan.across, (reach + RIFT_POLE_PAST_DEG.to_radians()).min(std::f64::consts::FRAC_PI_2), ctx.radius_km);
            if let Some(new) = w.split(ctx, plate, |x| plan.side[ctx.locate(x)], open * open_cm_yr, RIFT_OPENING_MYR) {
                crate::rift::imprint_aulacogen(ctx, w, &plan.failed_arm, s);
                out.push(Rift { ma, plate, new, at: plan.tj, continental: true });
                return;
            }
        }
        if let Some(new) = fallback_rift(ctx, w, (plate, &cells, area, mid), open_cm_yr, s) {
            out.push(Rift { ma, plate, new, at: mid, continental: true });
            return;
        }
    }
}

/// Which side of a bent great circle (the one `across` is square to) `x` lies on, and how far
/// from it, in the circle's sine.
fn bent(x: UnitVec3, across: Vec3, bend: &TerrainNoise) -> f64 {
    x.v().dot(across) + RIFT_WANDER * bend.fbm(x, RIFT_WANDER_CYCLES_PER_RAD, RIFT_WANDER_OCTAVES)
}

/// The turning (rad/Myr per cm/yr of opening at `mid`, for the side `across` points to) that
/// opens a rift through `mid`: about a pole on the rift's line `pole_rad` from its middle
/// toward `toward`, past the continent's end there, so the whole rift opens, wider at the far
/// end from the pole (as the Atlantic opened from the south).
fn opening(mid: UnitVec3, toward: Vec3, across: Vec3, pole_rad: f64, radius_km: f64) -> Vec3 {
    let Some(pole) = (mid.v() * pole_rad.cos() + toward * pole_rad.sin()).normalized() else { return Vec3::default() };
    let w = turning(pole, mid, 0.5, radius_km);
    if w.cross(mid.v()).dot(across) >= 0.0 { w } else { -w }
}

/// Area-weighted centroid of plate `plate`'s oceanic cells.
fn ocean_centre(ctx: &Ctx, w: &World, plate: u32) -> Option<UnitVec3> {
    let mut sum = Vec3::default();
    for (i, &k) in w.now.owner.iter().enumerate() {
        if k == plate && !w.now.crust[i].continental {
            sum = sum + ctx.centers[i].v() * ctx.area[i];
        }
    }
    sum.normalized()
}

/// Try to split `plate` through `mid` along a bent great circle clear of continents; when
/// `strict_clear` is set, only a bearing that misses every continental cell and leaves at
/// least `min_half` area on both sides is accepted.
fn try_ocean_cut(ctx: &Ctx, w: &mut World, seed: Seed, plate: u32, mid: UnitVec3, open_cm_yr: f64, strict_clear: bool) -> Option<u32> {
    let bend = TerrainNoise::new(seed.child(b"bend").value());
    let line = |bearing: f64| {
        let b = bearing.to_radians();
        let along = mid.east() * b.sin() + mid.north() * b.cos();
        (along, mid.v().cross(along))
    };
    let land: Vec<UnitVec3> = (0..ctx.len()).filter(|&i| w.now.owner[i] == plate && w.now.crust[i].continental).map(|i| ctx.centers[i]).collect();
    let plate_cells: Vec<usize> = (0..ctx.len()).filter(|&i| w.now.owner[i] == plate).collect();
    let total_area: f64 = plate_cells.iter().map(|&i| ctx.area[i]).sum();
    let min_half = ctx.share(SPLIT_MIN_SHARE) * 0.4;
    let base = seed::range(seed.child(b"bearing"), 0.0, 180.0);
    let crossing = |bearing: f64| {
        let (_, across) = line(bearing);
        land.iter().filter(|x| bent(**x, across, &bend).abs() < 1.5 * ctx.cell_rad).count()
    };
    let single_side_land = |bearing: f64| {
        let (_, across) = line(bearing);
        let pos = land.iter().filter(|x| bent(**x, across, &bend) > 0.0).count();
        pos == 0 || pos == land.len()
    };
    let balanced = |bearing: f64| {
        let (_, across) = line(bearing);
        let pos: f64 = plate_cells.iter().filter(|&&i| bent(ctx.centers[i], across, &bend) > 0.0).map(|&i| ctx.area[i]).sum();
        pos >= min_half && total_area - pos >= min_half
    };
    let bearings: Vec<f64> = (0..12).map(|k| base + 15.0 * f64::from(k)).collect();
    let bearing =
        if strict_clear { bearings.into_iter().find(|&b| crossing(b) == 0 && single_side_land(b) && balanced(b))? } else { bearings.into_iter().min_by_key(|&b| crossing(b)).unwrap_or(base) };
    let (along, across) = line(bearing);
    let side = move |x: UnitVec3| bent(x, across, &bend) > 0.0;
    let open = opening(mid, along, across, std::f64::consts::FRAC_PI_2, ctx.radius_km) * open_cm_yr;
    w.split(ctx, plate, side, open, RIFT_OPENING_MYR)
}

/// While plates are fewer than wanted, the largest ocean plate splits in two along a bent
/// great circle through its middle, and the halves part: plates are made as well as joined.
/// If no pure-ocean plate exists, the largest mixed plate splits strictly through its ocean.
pub(crate) fn split_ocean(ctx: &Ctx, w: &mut World, seed: Seed, wanted: usize, vigour: f64, ma: f64, out: &mut Vec<Rift>) {
    if w.plates.len() >= wanted {
        return;
    }
    let areas = w.areas(ctx);
    let mut land: BTreeMap<u32, f64> = BTreeMap::new();
    for (i, &k) in w.now.owner.iter().enumerate() {
        if w.now.crust[i].continental {
            *land.entry(k).or_default() += ctx.area[i];
        }
    }
    let open_cm_yr = (SPLIT_OPENING_CM_YR * vigour.clamp(0.5, 3.0)).min(MAX_SPEED_CM_YR);
    let min_area = ctx.share(SPLIT_MIN_SHARE);
    let pure = areas.iter().filter(|(k, a)| **a >= min_area && land.get(k).copied().unwrap_or(0.0) <= SPLIT_MAX_CONTINENT * **a).max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))).map(|(&k, _)| k);
    if let Some(plate) = pure
        && let Some(&mid) = centres(ctx, w).get(&plate)
        && let Some(new) = try_ocean_cut(ctx, w, seed, plate, mid, open_cm_yr, false)
    {
        out.push(Rift { ma, plate, new, at: mid, continental: false });
        return;
    }
    let mut mixed: Vec<(u32, f64)> = areas
        .iter()
        .filter_map(|(&k, &a)| {
            let l = land.get(&k).copied().unwrap_or(0.0);
            (a >= min_area && l <= SPLIT_FALLBACK_MAX_CONTINENT * a).then_some((k, a - l))
        })
        .collect();
    mixed.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    for (plate, _) in mixed {
        let Some(mid) = ocean_centre(ctx, w, plate) else { continue };
        if let Some(new) = try_ocean_cut(ctx, w, seed.child_u64(b"mixed", u64::from(plate)), plate, mid, open_cm_yr, true) {
            out.push(Rift { ma, plate, new, at: mid, continental: false });
            return;
        }
    }
}

/// The neighbour plate a set of cells shares most edge with.
fn longest_neighbour(ctx: &Ctx, w: &World, cells: &[usize], k: u32) -> Option<u32> {
    let mut border: BTreeMap<u32, usize> = BTreeMap::new();
    for &i in cells {
        for j in ctx.neighbors(i) {
            let b = w.now.owner[j];
            if b != k && b != 0 {
                *border.entry(b).or_default() += 1;
            }
        }
    }
    border.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))).map(|(&b, _)| b)
}

/// A plate is one body: a piece of it apart from its largest, under [`SMALLEST_SHARE`] (a
/// sliver its turning left behind), goes to the plate it borders most.
pub(crate) fn heal_pieces(ctx: &Ctx, w: &mut World) {
    let ids: Vec<u32> = w.plates.iter().map(|p| p.id).collect();
    for k in ids {
        let mut parts = pieces(ctx, |i| w.now.owner[i] == k);
        parts.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.first().cmp(&b.0.first())));
        for (cells, area) in parts.into_iter().skip(1) {
            if area < ctx.share(SMALLEST_SHARE)
                && let Some(to) = longest_neighbour(ctx, w, &cells, k)
            {
                w.give(ctx, &cells, k, to);
            }
        }
    }
}

/// Plates grown too small join the neighbour they share most edge with.
pub(crate) fn absorb_small(ctx: &Ctx, w: &mut World) {
    let areas = w.areas(ctx);
    for (&k, &a) in &areas {
        if a == 0.0 {
            w.plates.retain(|p| p.id != k);
        }
    }
    let small: Vec<u32> = areas.iter().filter(|(_, a)| **a > 0.0 && **a < ctx.share(SMALLEST_SHARE)).map(|(&k, _)| k).collect();
    for k in small {
        if w.plates.len() <= 2 {
            return;
        }
        let cells: Vec<usize> = (0..ctx.len()).filter(|&i| w.now.owner[i] == k).collect();
        if let Some(into) = longest_neighbour(ctx, w, &cells, k) {
            w.join(ctx, into, k);
        }
    }
}
