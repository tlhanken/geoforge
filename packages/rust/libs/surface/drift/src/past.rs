//! The past the run leaves: what it did, written where its crust lies today.

use std::collections::{BTreeMap, VecDeque};

use geoforge_core::seed::{self, Seed};
use geoforge_products::history::{EventKind, EventProperties, Geometry, PastEvent, PastEvents};

use crate::read::bend;
use crate::world::{Crust, Ctx, NEVER, World};

/// A collision whose piling went on this close to the end, Myr, is still pressing: today's
/// plate edge, which the geology builds as it builds any.
const ENDED_MYR: f32 = 10.0;
/// A rift with ocean floor within this many of the run's cells opened an ocean (a rifted
/// margin); else it failed.
const MARGIN_CELLS: u32 = 2;
/// How much older than the run the supercontinent's sutures are, Myr (drawn between for each
/// pair of its continents), and a suture's belt across, km.
const SUTURE_BEFORE_MYR: (f64, f64) = (10.0, 80.0);
const SUTURE_WIDTH_KM: f64 = 300.0;
/// A rift's or collision's points cover this much of a cell round each, across: the crust
/// the run moved, no wider.
const CELL_WIDTHS: f64 = 1.2;
/// Excess thickness above normal continental crust (34 km young crust) carried as a past
/// collision's crustal root, km, clamped between an old belt's 10 km and Tibet's ~30 km root.
const COLLISION_ROOT_SCALE_KM: f64 = 34.0;
const COLLISION_ROOT_KM: (f64, f64) = (10.0, 30.0);

/// What a cell's crust did, as an event: a rift (failed or not), a collision, or a suture
/// between two of the supercontinent's continents.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    Rift { failed: bool },
    Collision,
    Suture(u8, u8),
}

/// The run's past on today's map: its rifts, its ended collisions and the sutures its
/// supercontinent was gathered along (see the drift design, "The past it leaves").
/// `warp` is the read's: each event's points lie where the world reads its crust.
pub(crate) fn past(ctx: &Ctx, w: &World, seed: Seed, warp: (u64, u64)) -> PastEvents {
    let near_floor = within(ctx, (0..ctx.len()).filter(|&i| !w.now.crust[i].continental), MARGIN_CELLS);
    let near_edge = within(ctx, (0..ctx.len()).filter(|&i| ctx.neighbors(i).any(|j| w.now.owner[j] != w.now.owner[i])), MARGIN_CELLS);
    let crust = &w.now.crust;
    let end = w.t as f32;
    let kinds: Vec<Option<Kind>> = (0..ctx.len())
        .map(|i| {
            let c = crust[i];
            if !c.continental {
                None
            } else if c.stretched() && c.stretched_at > NEVER {
                Some(Kind::Rift { failed: !near_floor[i] })
            } else if c.piled_at > NEVER && (end - c.piled_at >= ENDED_MYR || !near_edge[i]) {
                Some(Kind::Collision)
            } else {
                // One side of a seam: beside unstretched, unpiled crust of a later continent.
                let whole = |c: Crust| c.continental && !c.stretched() && c.piled_at == NEVER && c.block > 0;
                ctx.neighbors(i).filter(|&j| whole(c) && whole(crust[j]) && crust[j].block > c.block).map(|j| Kind::Suture(c.block, crust[j].block)).min()
            }
        })
        .collect();
    let mut features = Vec::new();
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    let cell_km = ctx.cell_rad * ctx.radius_km;
    for ((kind, _), cells) in pieces(ctx, &kinds) {
        let mean = |f: &dyn Fn(Crust) -> f64| cells.iter().map(|&i| f(crust[i]) * ctx.area[i]).sum::<f64>() / cells.iter().map(|&i| ctx.area[i]).sum::<f64>();
        let (label, kind) = match kind {
            Kind::Rift { failed } => (
                if failed { "failed rift" } else { "rifted margin" },
                EventKind::Rift { age_ma: mean(&|c| f64::from(end - c.stretched_at)), beta: mean(&|c| 1.0 / f64::from(c.thick.max(0.1))), failed, width_km: CELL_WIDTHS * cell_km },
            ),
            Kind::Collision => {
                let root = ((mean(&|c| f64::from(c.thick)) - 1.0).max(0.0) * COLLISION_ROOT_SCALE_KM).clamp(COLLISION_ROOT_KM.0, COLLISION_ROOT_KM.1);
                ("collision", EventKind::Collision { age_ma: mean(&|c| f64::from(end - c.piled_at)), width_km: CELL_WIDTHS * cell_km, root_km: Some(root) })
            }
            Kind::Suture(a, b) => {
                let before = seed::range(seed.child_u64(b"suture", u64::from(a) << 8 | u64::from(b)), SUTURE_BEFORE_MYR.0, SUTURE_BEFORE_MYR.1);
                ("suture", EventKind::Collision { age_ma: w.t + before, width_km: SUTURE_WIDTH_KM, root_km: None })
            }
        };
        let n = counts.entry(label).or_default();
        *n += 1;
        let coordinates = cells
            .iter()
            .map(|&i| {
                // The place that reads cell i: where the world, bent, reaches its centre.
                let c = ctx.centers[i];
                let mut at = c;
                for _ in 0..12 {
                    at = (c.v() - bend(warp, at)).normalized().unwrap_or(c);
                }
                let ll = at.to_lat_lon();
                [(ll.lon_deg * 1e3).round() / 1e3, (ll.lat_deg * 1e3).round() / 1e3]
            })
            .collect();
        features.push(PastEvent { geometry: Geometry::MultiPoint { coordinates }, properties: EventProperties { name: format!("{label} {n}"), kind } });
    }
    PastEvents { features }
}

/// Whether any cell in `seeds` lies within `cells` steps of each cell on the run's grid.
fn within(ctx: &Ctx, seeds: impl Iterator<Item = usize>, cells: u32) -> Vec<bool> {
    let mut d: Vec<Option<u32>> = vec![None; ctx.len()];
    let mut q: VecDeque<usize> = VecDeque::new();
    for i in seeds {
        d[i] = Some(0);
        q.push_back(i);
    }
    while let Some(i) = q.pop_front() {
        let next = d[i].unwrap_or(0) + 1;
        if next > cells {
            continue;
        }
        for j in ctx.neighbors(i) {
            if d[j].is_none() {
                d[j] = Some(next);
                q.push_back(j);
            }
        }
    }
    d.iter().map(Option::is_some).collect()
}

/// Cells within 1 hop of `i`, or 2 hops when `bridge` is true (bridging single-cell coastal
/// gaps along a rifted margin so one rift does not split into overlapping events).
fn near_cells(ctx: &Ctx, i: usize, bridge: bool) -> Vec<usize> {
    let mut out: Vec<usize> = ctx.neighbors(i).collect();
    if bridge {
        let ring = out.clone();
        for j in ring {
            out.extend(ctx.neighbors(j));
        }
    }
    out
}

/// The cells of each kind, grouped into one connected component per event (never split into
/// overlapping tiles; rifts bridge 1-cell coastal gaps).
fn pieces(ctx: &Ctx, kinds: &[Option<Kind>]) -> BTreeMap<(Kind, usize), Vec<usize>> {
    let mut part: Vec<Option<usize>> = vec![None; ctx.len()];
    let mut next = 0;
    for s in 0..ctx.len() {
        let Some(k) = kinds[s] else { continue };
        if part[s].is_some() {
            continue;
        }
        let bridge = matches!(k, Kind::Rift { .. });
        part[s] = Some(next);
        let mut q = VecDeque::from([s]);
        while let Some(i) = q.pop_front() {
            for j in near_cells(ctx, i, bridge) {
                if part[j].is_none() && kinds[j] == Some(k) {
                    part[j] = Some(next);
                    q.push_back(j);
                }
            }
        }
        next += 1;
    }
    let mut out: BTreeMap<(Kind, usize), Vec<usize>> = BTreeMap::new();
    for i in 0..ctx.len() {
        if let (Some(k), Some(p)) = (kinds[i], part[i]) {
            out.entry((k, p)).or_default().push(i);
        }
    }
    out
}
