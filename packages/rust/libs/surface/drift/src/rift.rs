//! Wilson-cycle continental rifting: triple junctions on weak sutures, cost-weighted shortest
//! paths routing around craton interiors, and volume-conserving failed arms (aulacogens).

use std::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap, VecDeque};

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::Cell;
use geoforge_core::seed::{self, Seed};
use geoforge_surface_common::noise::TerrainNoise;

use crate::world::{Ctx, MOST_THICK, NEVER, RUPTURE_THICK, STRETCHED, World};

/// Relative rift propagation cost along an old block suture or collision belt (Wilson 1966).
const SEAM_COST: f64 = 0.25;
/// Relative rift propagation cost in reworked mobile belts beside a seam.
const TERRANE_COST: f64 = 1.0;
/// Relative rift propagation cost across unbroken craton interiors (rifts route around them).
const CRATON_COST: f64 = 3.5;
/// Stretching factor of the failed third arm (aulacogen, e.g. Benue Trough / North Sea: β ≈ 1.4).
const AULACOGEN_BETA: f64 = 1.4;
/// Inland reach of a failed rift arm from the triple junction, km.
const AULACOGEN_KM: (f64, f64) = (600.0, 1200.0);
/// Cells skipped past the triple junction so the failed arm stays inland of the new ocean.
const AULACOGEN_SKIP_CELLS: usize = 3;
/// Maximum fractional crust thickness added onto immediate rift shoulders when banking the
/// displaced volume of a failed arm (without marking a collision).
const SHOULDER_MAX_ADD: f64 = 0.12;
/// Minimum cosine of the angular wedge for each triple-junction arm's Dijkstra search (~75°).
const WEDGE_COS: f64 = 0.259;
/// Minimum cosine for an arm's coastal endpoint sector (~60°).
const TARGET_COS: f64 = 0.5;

/// A planned Wilson-cycle continental rift: which side of the cut every cell lies on, the
/// triple junction and opening orientation, and the third arm to imprint as a failed rift.
pub(crate) struct RiftPlan {
    pub side: Vec<bool>,
    pub tj: UnitVec3,
    pub along: Vec3,
    pub across: Vec3,
    pub failed_arm: Vec<usize>,
}

/// Cardinal (4-connected) neighbours of cell `i` on the run's grid. A 4-connected rift path
/// cannot be leaked across by 8-connected components.
fn cardinal(ctx: &Ctx, i: usize) -> [usize; 4] {
    let (gw, gh) = (ctx.g.width(), ctx.g.height());
    let (x, y) = ctx.g.xy(i as Cell);
    let east = ctx.g.cell((x + 1) % gw, y) as usize;
    let west = ctx.g.cell((x + gw - 1) % gw, y) as usize;
    let north = if y > 0 { ctx.g.cell(x, y - 1) } else { ctx.g.cell((x + gw / 2) % gw, 0) } as usize;
    let south = if y + 1 < gh { ctx.g.cell(x, y + 1) } else { ctx.g.cell((x + gw / 2) % gw, gh - 1) } as usize;
    [east, west, north, south]
}

/// Multi-source BFS distance (grid hops, capped at `cap`) inside `in_cont` from `seeds`.
fn bfs_in(ctx: &Ctx, in_cont: &[bool], seeds: impl Iterator<Item = usize>, cap: u8) -> Vec<u8> {
    let mut dist = vec![cap; ctx.len()];
    let mut q = VecDeque::new();
    for s in seeds {
        if in_cont[s] && dist[s] == cap {
            dist[s] = 0;
            q.push_back(s);
        }
    }
    while let Some(u) = q.pop_front() {
        let next = dist[u] + 1;
        if next >= cap {
            continue;
        }
        for v in ctx.neighbors(u) {
            if in_cont[v] && dist[v] > next {
                dist[v] = next;
                q.push_back(v);
            }
        }
    }
    dist
}

/// Per-cell rift propagation cost and hop distance to the nearest weak seam (old block suture
/// or collision belt).
fn rift_costs(ctx: &Ctx, w: &World, cells: &[usize], in_cont: &[bool], noise: &TerrainNoise) -> (Vec<f64>, Vec<u8>) {
    let crust = &w.now.crust;
    let seams = cells.iter().copied().filter(|&i| crust[i].piled_at > NEVER || ctx.neighbors(i).any(|j| in_cont[j] && crust[j].block != crust[i].block));
    let sdist = bfs_in(ctx, in_cont, seams, 5);
    let mut cost = vec![CRATON_COST; ctx.len()];
    for &i in cells {
        let base = match sdist[i] {
            0..=1 => SEAM_COST,
            2..=3 => TERRANE_COST,
            _ => CRATON_COST,
        };
        let n = 1.0 + 0.35 * noise.fbm(ctx.centers[i], 3.0, 4);
        cost[i] = (base * n).max(0.1);
    }
    (cost, sdist)
}

/// Pick an interior triple junction on the continent, preferring weak suture seams near the
/// middle of the landmass.
fn pick_junction(ctx: &Ctx, cells: &[usize], mid: UnitVec3, cdist: &[u8], sdist: &[u8], noise: &TerrainNoise) -> usize {
    let max_r = cells.iter().map(|&i| mid.angle_to(ctx.centers[i])).fold(1e-6_f64, f64::max);
    let interior = cells.iter().copied().filter(|&i| cdist[i] >= 3 && mid.angle_to(ctx.centers[i]) <= 0.65 * max_r);
    interior
        .min_by(|&a, &b| {
            let score = |i: usize| {
                let seam = if sdist[i] <= 1 { 0.0 } else { 1.0 };
                seam + mid.angle_to(ctx.centers[i]) / max_r + 0.25 * noise.fbm(ctx.centers[i], 4.0, 2)
            };
            score(a).total_cmp(&score(b)).then(a.cmp(&b))
        })
        .unwrap_or_else(|| cells.iter().copied().min_by(|&a, &b| mid.angle_to(ctx.centers[a]).total_cmp(&mid.angle_to(ctx.centers[b]))).unwrap_or(cells[0]))
}

#[derive(PartialEq)]
struct Step(f64, usize);
impl Eq for Step {}
impl Ord for Step {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.partial_cmp(&self.0).unwrap_or(Ordering::Equal).then(self.1.cmp(&o.1))
    }
}
impl PartialOrd for Step {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Shortest cost-weighted 4-connected path from triple junction `tj` to the continent's coast
/// within the directional wedge around azimuth `az_rad`. Returns `(path, mean_cost)`.
fn trace_arm(ctx: &Ctx, in_cont: &[bool], cdist: &[u8], cost: &[f64], tj: usize, az_rad: f64) -> Option<(Vec<usize>, f64)> {
    let tj_p = ctx.centers[tj];
    let dir = tj_p.east() * az_rad.sin() + tj_p.north() * az_rad.cos();
    let near_rad = 2.5 * ctx.cell_rad;
    let align = |i: usize| {
        let t = tj_p.tangent(ctx.centers[i].v() - tj_p.v());
        let n = t.norm();
        if n < 1e-12 { 1.0 } else { t.dot(dir) / n }
    };
    let mut best = vec![f64::INFINITY; ctx.len()];
    let mut prev = vec![usize::MAX; ctx.len()];
    let mut heap = BinaryHeap::new();
    best[tj] = 0.0;
    heap.push(Step(0.0, tj));
    let mut hit = None;
    while let Some(Step(d, u)) = heap.pop() {
        if d > best[u] {
            continue;
        }
        if u != tj && cdist[u] == 0 && align(u) >= TARGET_COS {
            hit = Some((u, d));
            break;
        }
        for v in cardinal(ctx, u) {
            if !in_cont[v] {
                continue;
            }
            if ctx.centers[v].angle_to(tj_p) > near_rad && align(v) < WEDGE_COS {
                continue;
            }
            let step = ctx.centers[u].angle_to(ctx.centers[v]) * 0.5 * (cost[u] + cost[v]);
            let nd = d + step;
            if nd < best[v] {
                best[v] = nd;
                prev[v] = u;
                heap.push(Step(nd, v));
            }
        }
    }
    let (end, total_cost) = hit?;
    let mut path = Vec::new();
    let mut cur = end;
    while cur != usize::MAX {
        path.push(cur);
        if cur == tj {
            break;
        }
        cur = prev[cur];
    }
    path.reverse();
    let len_rad: f64 = path.windows(2).map(|w| ctx.centers[w[0]].angle_to(ctx.centers[w[1]])).sum();
    Some((path, total_cost / len_rad.max(1e-6)))
}

/// Partition `cells` across the 4-connected barrier `cut` into two continental halves,
/// returning `(side_map, share_of_true_side)`.
fn partition_continent(ctx: &Ctx, cells: &[usize], in_cont: &[bool], cut: &[usize], area: f64) -> Option<(Vec<Option<bool>>, f64)> {
    let mut on_cut = vec![false; ctx.len()];
    for &i in cut {
        on_cut[i] = true;
    }
    let mut seen = vec![false; ctx.len()];
    let mut parts: Vec<(Vec<usize>, f64)> = Vec::new();
    for &s in cells {
        if seen[s] || on_cut[s] {
            continue;
        }
        seen[s] = true;
        let (mut comp, mut a, mut k) = (vec![s], 0.0, 0);
        while k < comp.len() {
            let u = comp[k];
            k += 1;
            a += ctx.area[u];
            for v in ctx.neighbors(u) {
                if in_cont[v] && !on_cut[v] && !seen[v] {
                    seen[v] = true;
                    comp.push(v);
                }
            }
        }
        parts.push((comp, a));
    }
    if parts.len() < 2 {
        return None;
    }
    parts.sort_by(|a, b| b.1.total_cmp(&a.1));
    let c0 = UnitVec3::centroid(parts[0].0.iter().map(|&i| ctx.centers[i]))?;
    let c1 = UnitVec3::centroid(parts[1].0.iter().map(|&i| ctx.centers[i]))?;
    let mut side = vec![None; ctx.len()];
    let mut true_area = 0.0;
    for (idx, (comp, a)) in parts.into_iter().enumerate() {
        let pick = match idx {
            0 => true,
            1 => false,
            _ => UnitVec3::centroid(comp.iter().map(|&i| ctx.centers[i])).is_some_and(|c| c.angle_to(c0) <= c.angle_to(c1)),
        };
        if pick {
            true_area += a;
        }
        for i in comp {
            side[i] = Some(pick);
        }
    }
    for &i in cut {
        side[i] = Some(false);
    }
    Some((side, true_area / area))
}

/// Extend a continental side partition seamlessly across the sphere by 2-source BFS so ocean
/// cells on the rifting plate inherit the nearer continental half.
fn extend_side(ctx: &Ctx, cont_side: &[Option<bool>]) -> Vec<bool> {
    let mut out = cont_side.to_vec();
    let mut q: VecDeque<usize> = (0..ctx.len()).filter(|&i| out[i].is_some()).collect();
    while let Some(u) = q.pop_front() {
        let s = out[u];
        for v in ctx.neighbors(u) {
            if out[v].is_none() {
                out[v] = s;
                q.push_back(v);
            }
        }
    }
    out.into_iter().map(|s| s.unwrap_or(false)).collect()
}

/// Plan a suture-guided triple-junction rift across continental `cells` (with total area
/// `area` and centroid `mid`). Returns `None` if no balanced two-arm cut reaches the coast.
pub(crate) fn plan(ctx: &Ctx, w: &World, cells: &[usize], area: f64, mid: UnitVec3, balance: f64, seed: Seed) -> Option<RiftPlan> {
    let mut in_cont = vec![false; ctx.len()];
    for &i in cells {
        in_cont[i] = true;
    }
    let coast_seeds = cells.iter().copied().filter(|&i| ctx.neighbors(i).any(|j| !in_cont[j]));
    let cdist = bfs_in(ctx, &in_cont, coast_seeds, 10);
    let noise = TerrainNoise::new(seed.child(b"cost").value());
    let (cost, sdist) = rift_costs(ctx, w, cells, &in_cont, &noise);
    let tj = pick_junction(ctx, cells, mid, &cdist, &sdist, &noise);
    let base_az = seed::range(seed.child(b"az"), 0.0, 120.0);
    let arms: [Option<(Vec<usize>, f64)>; 3] = std::array::from_fn(|m| trace_arm(ctx, &in_cont, &cdist, &cost, tj, (base_az + 120.0 * m as f64).to_radians()));
    let pairs = [(0, 1, 2), (1, 2, 0), (2, 0, 1)];
    let mut best: Option<(f64, Vec<Option<bool>>, Vec<usize>)> = None;
    for (a, b, c) in pairs {
        let (Some((pa, ca)), Some((pb, cb))) = (&arms[a], &arms[b]) else { continue };
        let mut cut: Vec<usize> = pa.iter().rev().copied().collect();
        cut.extend(pb.iter().skip(1).copied());
        let Some((cont_side, share)) = partition_continent(ctx, cells, &in_cont, &cut, area) else { continue };
        if !(balance..=1.0 - balance).contains(&share) {
            continue;
        }
        let score = 0.5 * (ca + cb);
        if best.as_ref().is_none_or(|b| score < b.0) {
            let failed = arms[c].as_ref().map_or_else(Vec::new, |(p, _)| p.clone());
            best = Some((score, cont_side, failed));
        }
    }
    let (_, cont_side, failed_arm) = best?;
    let c_true = UnitVec3::centroid(cells.iter().copied().filter(|&i| cont_side[i] == Some(true)).map(|i| ctx.centers[i]))?;
    let c_false = UnitVec3::centroid(cells.iter().copied().filter(|&i| cont_side[i] == Some(false)).map(|i| ctx.centers[i]))?;
    let tj_p = ctx.centers[tj];
    let across = tj_p.tangent(c_true.v() - c_false.v()).normalized()?.v();
    let along = tj_p.v().cross(across).normalized()?.v();
    let side = extend_side(ctx, &cont_side);
    Some(RiftPlan { side, tj: tj_p, along, across, failed_arm })
}

/// Imprint the failed third arm of a triple junction as an inland failed rift (aulacogen),
/// thinning its crust by [`AULACOGEN_BETA`] and banking the displaced volume onto its
/// immediate rift shoulders so continental volume stays conserved.
pub(crate) fn imprint_aulacogen(ctx: &Ctx, w: &mut World, arm: &[usize], seed: Seed) {
    if arm.len() <= AULACOGEN_SKIP_CELLS + 1 {
        return;
    }
    let max_km = seed::range(seed.child(b"aulacogen-km"), AULACOGEN_KM.0, AULACOGEN_KM.1);
    let plate_id = w.now.owner[arm[AULACOGEN_SKIP_CELLS]];
    let Some(&pi) = w.index().get(&plate_id) else { return };
    let near_ocean = |i: usize| ctx.neighbors(i).any(|j| !w.now.crust[j].continental || ctx.neighbors(j).any(|m| !w.now.crust[m].continental));
    let mut spine = Vec::new();
    let mut dist_km = 0.0;
    for pair in arm[AULACOGEN_SKIP_CELLS..].windows(2) {
        dist_km += ctx.centers[pair[0]].angle_to(ctx.centers[pair[1]]) * ctx.radius_km;
        if dist_km > max_km {
            break;
        }
        let i = pair[0];
        if w.now.owner[i] == plate_id && w.now.crust[i].continental && !near_ocean(i) {
            spine.push(i);
        }
    }
    if spine.is_empty() {
        return;
    }
    let mut belt: BTreeSet<usize> = BTreeSet::new();
    for &i in &spine {
        belt.insert(i);
        for j in ctx.neighbors(i) {
            if w.now.owner[j] == plate_id && w.now.crust[j].continental && !near_ocean(j) {
                belt.insert(j);
            }
        }
    }
    let rot = w.plates[pi].rot;
    let t = w.t as f32;
    let mut thinned_frame = BTreeSet::new();
    let mut removed_vol = 0.0;
    for i in belt {
        for r in ctx.covered(rot, i) {
            if !thinned_frame.insert(r) {
                continue;
            }
            if let Some(c) = w.plates[pi].crust[r].as_mut().filter(|c| c.continental && c.thick >= STRETCHED && c.piled_at == NEVER) {
                let target = (f64::from(c.thick) / AULACOGEN_BETA).max(f64::from(RUPTURE_THICK)) as f32;
                removed_vol += ctx.area[r] * f64::from(c.thick - target);
                c.thick = target;
                c.stretched_at = t;
            }
        }
    }
    if removed_vol <= 1e-12 {
        return;
    }
    bank_shoulders(ctx, w, pi, &thinned_frame, removed_vol);
    let mut mask = vec![false; w.plates.len()];
    mask[pi] = true;
    w.refresh_thickened(ctx, &mask);
}

/// Spread `removed_vol` from a failed rift arm onto adjacent unstretched rift-shoulder frame
/// cells on plate `pi` without marking `piled_at`.
fn bank_shoulders(ctx: &Ctx, w: &mut World, pi: usize, thinned: &BTreeSet<usize>, mut left_vol: f64) {
    let p = &mut w.plates[pi];
    let mut seen: BTreeSet<usize> = thinned.clone();
    let mut q: VecDeque<usize> = thinned.iter().copied().collect();
    while let Some(u) = q.pop_front() {
        for v in ctx.neighbors(u) {
            if !seen.insert(v) {
                continue;
            }
            let Some(c) = p.crust[v].as_mut().filter(|c| c.continental) else { continue };
            if c.thick >= STRETCHED {
                let room = f64::from(MOST_THICK - c.thick).clamp(0.0, SHOULDER_MAX_ADD) * ctx.area[v];
                let take = room.min(left_vol);
                if take > 0.0 {
                    c.thick = (f64::from(c.thick) + take / ctx.area[v]).min(f64::from(MOST_THICK)) as f32;
                    left_vol -= take;
                }
            }
            if left_vol <= 1e-12 {
                return;
            }
            q.push_back(v);
        }
    }
}
