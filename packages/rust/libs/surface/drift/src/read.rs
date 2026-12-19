//! Reading a run's end onto a world's grid.

use std::collections::{BTreeMap, VecDeque};

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_products::surface::CrustType;
use geoforge_surface_common::noise::TerrainNoise;
use rayon::prelude::*;

use crate::Present;
use crate::world::{Ctx, World};

/// How far a world's grid bends what it reads of the run, radians, and how finely: coasts
/// and plate edges wander at the world's resolution rather than following the run's cells.
const WARP_RAD: f64 = 0.02;
const WARP_CYCLES_PER_RAD: f64 = 8.0;
const WARP_OCTAVES: u32 = 5;
/// How far a coast's threshold wanders, in the share of continental crust it is cut at, and
/// how finely: the coast's fine detail.
const EDGE_NOISE: f64 = 0.25;
const EDGE_CYCLES_PER_RAD: f64 = 24.0;
const EDGE_OCTAVES: u32 = 5;

/// Distance from the nearest of `from` along the grid, km, through cells `allow` picks.
pub(crate) fn distance_km(ctx: &Ctx, from: &[usize], allow: impl Fn(usize) -> bool) -> Vec<f64> {
    let mut d = vec![f64::INFINITY; ctx.len()];
    let mut q = VecDeque::new();
    for &i in from {
        d[i] = 0.0;
        q.push_back(i);
    }
    while let Some(i) = q.pop_front() {
        for j in ctx.neighbors(i) {
            if !allow(j) {
                continue;
            }
            let nd = d[i] + ctx.centers[i].angle_to(ctx.centers[j]) * ctx.radius_km;
            if nd < d[j] - 1e-9 {
                d[j] = nd;
                q.push_back(j);
            }
        }
    }
    d
}

/// The four run cells around `p` and their bilinear weights.
fn around(ctx: &Ctx, p: UnitVec3) -> [(usize, f64); 4] {
    let (w, h) = (ctx.g.width() as i64, ctx.g.height() as i64);
    let ll = p.to_lat_lon();
    let fx = (ll.lon_deg + 180.0) / ctx.g.lon_res_deg() - 0.5;
    let fy = ((90.0 - ll.lat_deg) / ctx.g.lat_res_deg() - 0.5).clamp(0.0, (h - 1) as f64);
    let (x0, y0) = (fx.floor(), fy.floor());
    let (tx, ty) = (fx - x0, fy - y0);
    let (x0, y0) = (x0 as i64, y0 as i64);
    let x1 = x0 + 1;
    let y1 = (y0 + 1).min(h - 1);
    let at = |x: i64, y: i64| ctx.g.cell(x.rem_euclid(w) as u32, y as u32) as usize;
    [(at(x0, y0), (1.0 - tx) * (1.0 - ty)), (at(x1, y0), tx * (1.0 - ty)), (at(x0, y1), (1.0 - tx) * ty), (at(x1, y1), tx * ty)]
}

/// Continental crust, smoothed over a cell and its neighbours.
fn smoothed_land(ctx: &Ctx, w: &World) -> Vec<f64> {
    (0..ctx.len())
        .map(|i| {
            let own = f64::from(u8::from(w.now.crust[i].continental));
            let (sum, n) = ctx.neighbors(i).fold((0.0_f64, 0.0_f64), |(s, n), j| (s + f64::from(u8::from(w.now.crust[j].continental)), n + 1.0));
            0.5 * own + 0.5 * sum / n.max(1.0)
        })
        .collect()
}

/// The ocean floor's age at the run's end, Myr, carried onto continental cells from the
/// nearest ocean floor (so ages read near a coast are the floor's beside it).
fn floor_age(ctx: &Ctx, w: &World) -> Vec<f64> {
    let mut age: Vec<Option<f64>> = (0..ctx.len()).map(|i| (!w.now.crust[i].continental).then(|| (w.t - f64::from(w.now.crust[i].born)).max(0.0))).collect();
    let mut q: VecDeque<usize> = (0..ctx.len()).filter(|&i| age[i].is_some()).collect();
    while let Some(i) = q.pop_front() {
        let a = age[i];
        for j in ctx.neighbors(i) {
            if age[j].is_none() {
                age[j] = a;
                q.push_back(j);
            }
        }
    }
    age.into_iter().map(|a| a.unwrap_or(0.0)).collect()
}

/// Today on a world's grid: each cell reads the run's end at a point bent slightly by noise,
/// between the run's cells; continental where the smoothed continental crust there passes a
/// threshold that wanders finely.
pub(crate) fn read(ctx: &Ctx, w: &World, warp: (u64, u64, u64), grid: &dyn Grid) -> Present {
    let land = smoothed_land(ctx, w);
    let age = floor_age(ctx, w);
    let (we, wn, edge) = (TerrainNoise::new(warp.0), TerrainNoise::new(warp.1), TerrainNoise::new(warp.2));
    let cells: Vec<(u32, CrustType, f32)> = (0..grid.len())
        .into_par_iter()
        .map(|c| {
            let p = grid.center(c as Cell);
            let d = p.east() * we.fbm(p, WARP_CYCLES_PER_RAD, WARP_OCTAVES) + p.north() * wn.fbm(p, WARP_CYCLES_PER_RAD, WARP_OCTAVES);
            let q = (p.v() + d * WARP_RAD).normalized().unwrap_or(p);
            let near = around(ctx, q);
            let l: f64 = near.iter().map(|&(i, k)| land[i] * k).sum();
            let continental = l > 0.5 + EDGE_NOISE * edge.fbm(p, EDGE_CYCLES_PER_RAD, EDGE_OCTAVES);
            let mut weight: BTreeMap<u32, f64> = BTreeMap::new();
            for &(i, k) in &near {
                *weight.entry(w.now.owner[i]).or_default() += k;
            }
            let owner = weight.into_iter().max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))).map_or(0, |(k, _)| k);
            let a: f64 = near.iter().map(|&(i, k)| age[i] * k).sum();
            if continental { (owner, CrustType::Continental, 0.0) } else { (owner, CrustType::Oceanic, a as f32) }
        })
        .collect();
    Present { owner: cells.iter().map(|c| c.0).collect(), crust: cells.iter().map(|c| c.1).collect(), ocean_age_ma: cells.iter().map(|c| c.2).collect() }
}
