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
/// Edge-pull coherence (`|torque| / pull`) at which a plate reaches its full slab-pull speed:
/// a unidirectionally pulled plate with slab pull along one half of its perimeter has exact
/// analytical coherence `2 / π ≈ 0.64`, whereas a symmetrically ringed supercontinent sits
/// near zero.
const COHERENT_FULL: f64 = 2.0 / std::f64::consts::PI;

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

/// Contribute one shared primal edge of length `len_km` between adjacent cells `i` and `j`.
fn add_edge(ctx: &Ctx, w: &World, spins: &BTreeMap<u32, Vec3>, out: &mut BTreeMap<u32, Edges>, i: usize, j: usize, len_km: f64) {
    let (a, b) = (w.now.owner[i], w.now.owner[j]);
    if b == a || a == 0 || b == 0 {
        return;
    }
    let (xi, xj) = (ctx.centers[i], ctx.centers[j]);
    let Some(x) = (xi.v() + xj.v()).normalized() else { return };
    // Across the edge, from a toward b.
    let Some(n) = x.tangent(xj.v() - xi.v()).normalized().map(UnitVec3::v) else { return };
    let rel = spins.get(&a).copied().unwrap_or_default() - spins.get(&b).copied().unwrap_or_default();
    let closing = rel.cross(x.v()).dot(n);
    let mut push = |k: u32, dir: Vec3, f: f64| {
        let e = out.entry(k).or_default();
        e.torque = e.torque + x.v().cross(dir) * (f * len_km);
        e.pull += f * len_km;
    };
    if closing <= 0.0 {
        push(a, -n, RIDGE_PUSH);
        push(b, n, RIDGE_PUSH);
    } else {
        let (ci, cj) = (w.now.crust[i], w.now.crust[j]);
        let sinks = match (ci.continental, cj.continental) {
            (true, true) => {
                push(a, -n, COLLISION_RESIST);
                push(b, n, COLLISION_RESIST);
                None
            }
            (false, true) => Some(true),
            (true, false) => Some(false),
            (false, false) => Some(ci.born <= cj.born),
        };
        if let Some(a_sinks) = sinks {
            // The sinking plate is pulled toward the trench; the one above is drawn too.
            let (down, up, toward_up) = if a_sinks { (a, b, n) } else { (b, a, -n) };
            push(down, toward_up, 1.0);
            push(up, -toward_up, TRENCH_SUCTION);
            out.entry(down).or_default().slab += len_km;
            out.entry(up).or_default().upper += len_km;
        }
    }
    out.entry(a).or_default().edge += len_km;
    out.entry(b).or_default().edge += len_km;
}

/// The forces on every plate now, integrated over exact cardinal meridian and parallel edges.
pub(crate) fn edges(ctx: &Ctx, w: &World) -> BTreeMap<u32, Edges> {
    let spins: BTreeMap<u32, Vec3> = w.plates.iter().map(|p| (p.id, p.spin(w.t))).collect();
    let mut out: BTreeMap<u32, Edges> = BTreeMap::new();
    let (gw, gh) = (ctx.g.width(), ctx.g.height());
    let meridian_km = ctx.g.lat_res_deg().to_radians() * ctx.radius_km;
    let dlon = ctx.g.lon_res_deg().to_radians();
    for y in 0..gh {
        let parallel_km = if y + 1 < gh {
            let lat_edge = (90.0 - f64::from(y + 1) * ctx.g.lat_res_deg()).to_radians();
            dlon * lat_edge.cos() * ctx.radius_km
        } else {
            0.0
        };
        for x in 0..gw {
            let i = ctx.g.cell(x, y) as usize;
            let east = ctx.g.cell((x + 1) % gw, y) as usize;
            add_edge(ctx, w, &spins, &mut out, i, east, meridian_km);
            if y + 1 < gh {
                let south = ctx.g.cell(x, y + 1) as usize;
                add_edge(ctx, w, &spins, &mut out, i, south, parallel_km);
            }
        }
    }
    out
}

/// A plate's speed for its edges, cm/yr: the slab-pull fit on Earth's plates for the share of
/// its edge sinking, a little for the share over slabs, times the world's vigour squared; and
/// scaled by edge-pull coherence so ringed supercontinents stay slow while asymmetrically
/// pulled plates reach full slab-pull speed.
pub(crate) fn speed(e: &Edges, vigour: f64) -> f64 {
    let edge = e.edge.max(f64::MIN_POSITIVE);
    let fit = (SLAB_FREE_CM_YR + SLAB_PULL_CM_YR * e.slab / edge + SUCTION_CM_YR * e.upper / edge) * vigour * vigour;
    let coherent = if e.pull > 0.0 { e.torque.norm() / e.pull } else { 0.0 };
    (fit * (coherent / COHERENT_FULL).min(1.0)).min(MAX_SPEED_CM_YR)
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::world::{Crust, Snapshot, world_from};

    /// Edge integration uses exact spherical meridian and parallel lengths (no diagonal
    /// triple-counting and no high-latitude inversion).
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-015"))]
    fn edge_lengths_follow_sphere() {
        let r_km = 6371.0;
        let ctx = Ctx::new(2.0, r_km);
        // Polar cap north of 76°N: shared boundary is the 76°N parallel, length 2πR cos(76°).
        let cap_owner: Vec<u32> = (0..ctx.len()).map(|i| if ctx.centers[i].to_lat_lon().lat_deg > 76.0 { 1 } else { 2 }).collect();
        let cap_w = world_from(&ctx, Snapshot { owner: cap_owner, crust: vec![Crust::floor(0.0); ctx.len()] }, &BTreeMap::new());
        let cap_len = edges(&ctx, &cap_w)[&1].edge;
        let want_cap = 2.0 * std::f64::consts::PI * r_km * 76.0_f64.to_radians().cos();
        assert!((cap_len - want_cap).abs() / want_cap < 0.02, "polar cap edge {cap_len:.0} km, expected {want_cap:.0} km");
        // Western vs eastern hemisphere: shared boundary is the 0° and 180° meridians, 2πR total.
        let hemi_owner: Vec<u32> = (0..ctx.len()).map(|i| if ctx.centers[i].to_lat_lon().lon_deg < 0.0 { 1 } else { 2 }).collect();
        let hemi_w = world_from(&ctx, Snapshot { owner: hemi_owner, crust: vec![Crust::floor(0.0); ctx.len()] }, &BTreeMap::new());
        let hemi_len = edges(&ctx, &hemi_w)[&1].edge;
        let want_hemi = 2.0 * std::f64::consts::PI * r_km;
        assert!((hemi_len - want_hemi).abs() / want_hemi < 0.02, "hemisphere edge {hemi_len:.0} km, expected {want_hemi:.0} km");
    }
}
