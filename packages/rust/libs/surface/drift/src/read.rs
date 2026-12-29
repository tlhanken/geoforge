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
/// and plate edges wander rather than follow the run's cells (by about a cell, so no cell's
/// step shows), never so sharply that the bending folds.
const WARP_RAD: f64 = 0.035;
const WARP_CYCLES_PER_RAD: f64 = 5.0;
const WARP_OCTAVES: u32 = 3;

/// How far the world's grid bends at `p` (see [`WARP_RAD`]): a world's place `p` reads the run
/// at `p` bent by this, and a place of the run lies in the world about as far back.
/// The bending is a smooth field on the sphere, poles and all: noise in three directions, its
/// part along the sphere.
pub(crate) fn bend(warp: (u64, u64), p: UnitVec3) -> geoforge_core::geom::Vec3 {
    let n = |seed: u64| TerrainNoise::new(seed).fbm(p, WARP_CYCLES_PER_RAD, WARP_OCTAVES);
    let d = geoforge_core::geom::Vec3::new(n(warp.0), n(warp.1), n(warp.0 ^ 0x0B3D_5EED));
    (d - p.v() * d.dot(p.v())) * WARP_RAD
}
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

/// The sixteen run cells around `p` and their cubic B-spline weights: wider than
/// [`around`], so a plate's lone cell or a cell's step never decides a place's plate.
fn around_wide(ctx: &Ctx, p: UnitVec3) -> [(usize, f64); 16] {
    let (w, h) = (ctx.g.width() as i64, ctx.g.height() as i64);
    let ll = p.to_lat_lon();
    let fx = (ll.lon_deg + 180.0) / ctx.g.lon_res_deg() - 0.5;
    let fy = (90.0 - ll.lat_deg) / ctx.g.lat_res_deg() - 0.5;
    let (x0, y0) = (fx.floor(), fy.floor());
    let basis = |t: f64| [(1.0 - t).powi(3) / 6.0, (3.0 * t.powi(3) - 6.0 * t * t + 4.0) / 6.0, (-3.0 * t.powi(3) + 3.0 * t * t + 3.0 * t + 1.0) / 6.0, t.powi(3) / 6.0];
    let (bx, by) = (basis(fx - x0), basis(fy - y0));
    let mut out = [(0, 0.0); 16];
    for (j, wy) in by.iter().enumerate() {
        for (i, wx) in bx.iter().enumerate() {
            let x = (x0 as i64 + i as i64 - 1).rem_euclid(w);
            let y = (y0 as i64 + j as i64 - 1).clamp(0, h - 1);
            out[j * 4 + i] = (ctx.g.cell(x as u32, y as u32) as usize, wx * wy);
        }
    }
    out
}

/// Today on a world's grid: each cell reads the run's end at a point bent slightly by noise,
/// between the run's cells (its plate by a wide vote round it); continental where the smoothed continental crust there passes a
/// threshold that wanders finely.
pub(crate) fn read(ctx: &Ctx, w: &World, warp: (u64, u64, u64), grid: &dyn Grid) -> Present {
    let land = smoothed_land(ctx, w);
    let age = floor_age(ctx, w);
    let edge = TerrainNoise::new(warp.2);
    let cells: Vec<(u32, CrustType, f32)> = (0..grid.len())
        .into_par_iter()
        .map(|c| {
            let p = grid.center(c as Cell);
            let q = (p.v() + bend((warp.0, warp.1), p)).normalized().unwrap_or(p);
            let near = around(ctx, q);
            let l: f64 = near.iter().map(|&(i, k)| land[i] * k).sum();
            let continental = l > 0.5 + EDGE_NOISE * edge.fbm(p, EDGE_CYCLES_PER_RAD, EDGE_OCTAVES);
            let mut weight = [(0u32, 0.0_f64); 16];
            let mut n_plates = 0usize;
            for (i, k) in around_wide(ctx, q) {
                let p = w.now.owner[i];
                if let Some(entry) = weight[..n_plates].iter_mut().find(|e| e.0 == p) {
                    entry.1 += k;
                } else {
                    weight[n_plates] = (p, k);
                    n_plates += 1;
                }
            }
            let owner = weight[..n_plates].iter().copied().max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))).map_or(0, |(k, _)| k);
            let a: f64 = near.iter().map(|&(i, k)| age[i] * k).sum();
            if continental { (owner, CrustType::Continental, 0.0) } else { (owner, CrustType::Oceanic, a as f32) }
        })
        .collect();
    let mut owner: Vec<u32> = cells.iter().map(|c| c.0).collect();
    // Where three plates meet, a cell can still read a plate none of its neighbours has: it
    // takes the plate most of them have.
    for c in grid.cells() {
        let ns = grid.neighbors(c);
        if ns.iter().all(|n| owner[n as usize] != owner[c as usize]) {
            let mut count: BTreeMap<u32, usize> = BTreeMap::new();
            for n in ns.iter() {
                *count.entry(owner[n as usize]).or_default() += 1;
            }
            if let Some((&k, _)) = count.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0))) {
                owner[c as usize] = k;
            }
        }
    }
    Present { owner, crust: cells.iter().map(|c| c.1).collect(), ocean_age_ma: cells.iter().map(|c| c.2).collect() }
}
