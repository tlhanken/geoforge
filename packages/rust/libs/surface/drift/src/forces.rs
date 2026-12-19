//! What moves the plates: slabs, ridges and continents meeting at their edges.

use std::collections::BTreeMap;

use geoforge_core::geom::{UnitVec3, Vec3};

use crate::world::{Ctx, World};
use crate::{MAX_SPEED_CM_YR, SLAB_FREE_CM_YR, SLAB_PULL_CM_YR, SUCTION_CM_YR};

/// A ridge pushes the plates either side of it apart by this much of a slab's pull (Forsyth
/// & Uyeda 1975: about a tenth).
const RIDGE_PUSH: f64 = 0.1;
/// A slab draws the plate above it toward its trench by this much of its pull on its own plate
/// (trench suction; Conrad & Lithgow-Bertelloni 2002): weaker than slab pull, but what draws a
/// supercontinent's pieces outward toward the subduction ringing it.
const TRENCH_SUCTION: f64 = 0.3;
/// Continents pressing together push their plates apart by this much of a slab's pull:
/// buoyant crust resists the closing.
const COLLISION_RESIST: f64 = 1.0;
/// Plates turn toward the motion their edges call for over this time, Myr: plate motions
/// reorganise over tens of millions of years.
const FOLLOW_MYR: f64 = 15.0;
/// A plate's centre at least this far from its pole, in the sine of the angle: a pole under a
/// plate turns it on the spot, which edges do not do.
const MIN_LEVER: f64 = 0.3;

/// The forces on each plate from its edges.
#[derive(Debug, Clone, Default)]
pub(crate) struct Edges {
    /// Net torque (Σ position × force × edge length).
    pub torque: Vec3,
    /// Σ |force| × edge length: what the torque would be if all pulled one way.
    pub pull: f64,
    /// Edge length, km: all of it, sinking under a neighbour, and over a neighbour's slab.
    pub edge: f64,
    pub slab: f64,
    pub upper: f64,
}

/// The forces on every plate now.
pub(crate) fn edges(ctx: &Ctx, w: &World) -> BTreeMap<u32, Edges> {
    let spins: BTreeMap<u32, Vec3> = w.plates.iter().map(|p| (p.id, p.spin(w.t))).collect();
    let mut out: BTreeMap<u32, Edges> = BTreeMap::new();
    let (owner, crust) = (&w.now.owner, &w.now.crust);
    for i in 0..ctx.len() {
        let a = owner[i];
        for j in ctx.neighbors(i) {
            let b = owner[j];
            if j < i || b == a || a == 0 || b == 0 {
                continue;
            }
            let (xi, xj) = (ctx.centers[i], ctx.centers[j]);
            let Some(x) = (xi.v() + xj.v()).normalized() else { continue };
            // Across the edge, from a toward b.
            let Some(n) = x.tangent(xj.v() - xi.v()).normalized().map(UnitVec3::v) else { continue };
            let len = xi.angle_to(xj) * ctx.radius_km;
            let rel = spins.get(&a).copied().unwrap_or_default() - spins.get(&b).copied().unwrap_or_default();
            let closing = rel.cross(x.v()).dot(n);
            let mut push = |k: u32, dir: Vec3, f: f64| {
                let e = out.entry(k).or_default();
                e.torque = e.torque + x.v().cross(dir) * (f * len);
                e.pull += f * len;
            };
            if closing <= 0.0 {
                push(a, -n, RIDGE_PUSH);
                push(b, n, RIDGE_PUSH);
            } else {
                let sinks = match (crust[i].continental, crust[j].continental) {
                    (true, true) => {
                        push(a, -n, COLLISION_RESIST);
                        push(b, n, COLLISION_RESIST);
                        None
                    }
                    (false, true) => Some(true),
                    (true, false) => Some(false),
                    (false, false) => Some(crust[i].born <= crust[j].born),
                };
                if let Some(a_sinks) = sinks {
                    // The sinking plate is pulled toward the trench; the one above is drawn too.
                    let (down, up, toward_up) = if a_sinks { (a, b, n) } else { (b, a, -n) };
                    push(down, toward_up, 1.0);
                    push(up, -toward_up, TRENCH_SUCTION);
                    out.entry(down).or_default().slab += len;
                    out.entry(up).or_default().upper += len;
                }
            }
            out.entry(a).or_default().edge += len;
            out.entry(b).or_default().edge += len;
        }
    }
    out
}

/// A plate's speed for its edges, cm/yr: the slab-pull fit on Earth's plates for the share of
/// its edge sinking, a little for the share over slabs, times the world's vigour squared; and
/// only as much of it as its edges pull one way.
pub(crate) fn speed(e: &Edges, vigour: f64) -> f64 {
    let edge = e.edge.max(f64::MIN_POSITIVE);
    let fit = (SLAB_FREE_CM_YR + SLAB_PULL_CM_YR * e.slab / edge + SUCTION_CM_YR * e.upper / edge) * vigour * vigour;
    let coherent = if e.pull > 0.0 { e.torque.norm() / e.pull } else { 0.0 };
    (fit * coherent).min(MAX_SPEED_CM_YR)
}

/// The angular velocity (rad/Myr) that moves a plate centred at `centre` at `speed_cm_yr`
/// about `pole`.
pub(crate) fn turning(pole: UnitVec3, centre: UnitVec3, speed_cm_yr: f64, radius_km: f64) -> Vec3 {
    let lever = pole.v().cross(centre.v()).norm().max(MIN_LEVER);
    pole.v() * (speed_cm_yr * 10.0 / (radius_km * lever))
}

/// Every plate turns a step's share of the way toward what its edges call for.
pub(crate) fn follow(ctx: &Ctx, w: &mut World, vigour: f64, dt: f64) {
    let e = edges(ctx, w);
    let centres = centres(ctx, w);
    let k = (dt / FOLLOW_MYR).min(1.0);
    for p in &mut w.plates {
        let (Some(e), Some(&c)) = (e.get(&p.id), centres.get(&p.id)) else { continue };
        let target = e.torque.normalized().map_or(Vec3::default(), |pole| turning(pole, c, speed(e, vigour), ctx.radius_km));
        p.omega = p.omega + (target - p.omega) * k;
    }
}

/// Each plate's centre now.
pub(crate) fn centres(ctx: &Ctx, w: &World) -> BTreeMap<u32, UnitVec3> {
    let mut sum: BTreeMap<u32, Vec3> = BTreeMap::new();
    for (i, &k) in w.now.owner.iter().enumerate() {
        let e = sum.entry(k).or_default();
        *e = *e + ctx.centers[i].v() * ctx.area[i];
    }
    sum.into_iter().filter_map(|(k, v)| Some((k, v.normalized()?))).collect()
}
