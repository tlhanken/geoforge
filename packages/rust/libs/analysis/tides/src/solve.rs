//! Laplace's tidal equations on a grid of one degree: heights at the cells' middles, eastward flow
//! on their eastern sides and northward flow on their northern ones (Arakawa's C grid), stepped
//! forward and backward in time.

use geoforge_body::BodyContext;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use rayon::prelude::*;

use crate::Pull;

const W: usize = 360;
const H: usize = 180;
const TURN: f64 = std::f64::consts::TAU;

/// Seas nearer the poles than this are left still, °: meridians crowd together there, and each
/// step would be short.
const TO_LAT_DEG: f64 = 75.0;
/// Looks taken at the ground along each side of a cell, and the share of them at sea that makes it sea.
const LOOKS: usize = 4;
const SEA_SHARE: f64 = 0.35;
/// The shallowest a cell's sea counts as, m.
const LEAST_DEPTH_M: f64 = 20.0;
/// Drag on the bed, by the square of the flow.
const BED_DRAG: f64 = 0.003;
/// What the waves inside the sea take from the flow, 1/s, where it is deeper than this, m.
const WAVE_DRAG_S: f64 = 5e-6;
const WAVES_FROM_M: f64 = 1000.0;
/// The raised water's own pull, as a share of its height.
const OWN_PULL: f64 = 0.1;
/// Tides stepped before the one that is read.
const SETTLES: usize = 8;

/// A sea's depths, m, 0 on land, rows from the south.
pub struct Sea {
    depth: Vec<f64>,
}

/// The latitude of row `j`'s middle, °.
fn lat(j: usize) -> f64 {
    j as f64 + 0.5 - 90.0
}

impl Sea {
    pub fn over(grid: &dyn Grid, elevation: &[f32]) -> Self {
        let depth = (0..W * H)
            .into_par_iter()
            .map(|k| {
                let (j, i) = (k / W, k % W);
                if lat(j).abs() > TO_LAT_DEG {
                    return 0.0;
                }
                let step = |n: usize| (n as f64 + 0.5) / LOOKS as f64;
                let looks = (0..LOOKS * LOOKS).map(|n| UnitVec3::from_lat_lon(j as f64 - 90.0 + step(n / LOOKS), i as f64 - 180.0 + step(n % LOOKS)));
                let deep: Vec<f64> = looks.map(|p| -f64::from(elevation[grid.locate(p) as usize])).filter(|&d| d > 0.0).collect();
                let n = deep.len() as f64;
                if n < SEA_SHARE * (LOOKS * LOOKS) as f64 { 0.0 } else { (deep.iter().sum::<f64>() / n).max(LEAST_DEPTH_M) }
            })
            .collect();
        Self { depth }
    }

    fn is_sea(&self, k: usize) -> bool {
        self.depth[k] > 0.0
    }

    /// How high the tide rises over the sea's level at each cell, m.
    pub fn tide(&self, pull: Pull, body: &BodyContext) -> Vec<f64> {
        let radius_m = body.exterior.radius_km * 1000.0;
        let (g, dy) = (body.gravity_m_s2(), radius_m * TURN / W as f64);
        let turning = 2.0 * TURN / (body.exterior.rotation_h * 3600.0);
        let period = pull.period_h * 3600.0;
        let deepest = self.depth.iter().copied().fold(LEAST_DEPTH_M, f64::max);
        // A wave crosses no more than part of the narrowest cell in a step.
        let longest = 0.6 * dy * TO_LAT_DEG.to_radians().cos() / (2.0 * g * deepest).sqrt();
        let steps = (period / longest).ceil().max(24.0) as usize;
        let dt = period / steps as f64;

        let east = |k: usize| if (k + 1).is_multiple_of(W) { k + 1 - W } else { k + 1 };
        let west = |k: usize| if k.is_multiple_of(W) { k + W - 1 } else { k - 1 };
        // The depth of the water at each cell's eastern side and its northern one, 0 where a shore shuts it.
        let side = |k: usize, n: usize| if self.is_sea(k) && self.is_sea(n) { 0.5 * (self.depth[k] + self.depth[n]) } else { 0.0 };
        let deep_e: Vec<f64> = (0..W * H).map(|k| side(k, east(k))).collect();
        let deep_n: Vec<f64> = (0..W * H).map(|k| if k + W < W * H { side(k, k + W) } else { 0.0 }).collect();
        let slowed = |depth: f64, speed: f64| 1.0 + dt * (BED_DRAG * speed / depth + if depth > WAVES_FROM_M { WAVE_DRAG_S } else { 0.0 });

        let zero = vec![0.0; W * H];
        let (mut z, mut u, mut v) = (zero.clone(), zero.clone(), zero.clone());
        let (mut push, mut cos_part, mut sin_part) = (zero.clone(), zero.clone(), zero);
        for s in 0..steps * (SETTLES + 1) {
            let phase = TURN * (s as f64 + 0.5) / steps as f64;
            let grown = (s as f64 / (2 * steps) as f64).min(1.0) * pull.height_m;
            push.par_chunks_mut(W).enumerate().for_each(|(j, row)| {
                let high = grown * lat(j).to_radians().cos().powi(2);
                for (i, p) in row.iter_mut().enumerate() {
                    let around = 2.0 * TURN * (i as f64 + 0.5) / W as f64;
                    *p = g * (z[j * W + i] * (1.0 - OWN_PULL) - high * (around + phase).cos());
                }
            });
            let north_at = |k: usize| if k >= W { v[k] + v[k - W] } else { v[k] };
            let mut next = u.clone();
            next.par_chunks_mut(W).enumerate().for_each(|(j, row)| {
                let (f, dx) = (turning * lat(j).to_radians().sin(), dy * lat(j).to_radians().cos());
                for (i, now) in row.iter_mut().enumerate() {
                    let k = j * W + i;
                    if deep_e[k] > 0.0 {
                        let across = 0.25 * (north_at(k) + north_at(east(k)));
                        *now = (*now + dt * (f * across - (push[east(k)] - push[k]) / dx)) / slowed(deep_e[k], now.hypot(across));
                    }
                }
            });
            u = next;
            v.par_chunks_mut(W).enumerate().for_each(|(j, row)| {
                let f = turning * (j as f64 - 89.0).to_radians().sin();
                for (i, now) in row.iter_mut().enumerate() {
                    let k = j * W + i;
                    if deep_n[k] > 0.0 {
                        let across = 0.25 * (u[k] + u[west(k)] + u[k + W] + u[west(k + W)]);
                        *now = (*now - dt * (f * across + (push[k + W] - push[k]) / dy)) / slowed(deep_n[k], now.hypot(across));
                    }
                }
            });
            z.par_chunks_mut(W).enumerate().for_each(|(j, row)| {
                let (cos, cos_n, cos_s) = (lat(j).to_radians().cos(), (j as f64 - 89.0).to_radians().cos(), (j as f64 - 90.0).to_radians().cos());
                for (i, now) in row.iter_mut().enumerate() {
                    let k = j * W + i;
                    let from_south = if k >= W { v[k - W] * deep_n[k - W] * cos_s } else { 0.0 };
                    *now -= dt * (u[k] * deep_e[k] - u[west(k)] * deep_e[west(k)] + v[k] * deep_n[k] * cos_n - from_south) / (dy * cos);
                }
            });
            if s >= steps * SETTLES {
                let share = 2.0 / steps as f64;
                for (k, &high) in z.iter().enumerate() {
                    cos_part[k] += share * high * phase.cos();
                    sin_part[k] += share * high * phase.sin();
                }
            }
        }
        cos_part.iter().zip(&sin_part).map(|(c, s)| c.hypot(*s)).collect()
    }
}

/// `high` with every cell that is not sea given its nearest sea's, and evened out about the poles.
pub fn filled(sea: &Sea, high: &[f64]) -> Vec<f64> {
    let mut out = high.to_vec();
    let mut known: Vec<bool> = (0..W * H).map(|k| sea.is_sea(k)).collect();
    let mut edge: Vec<usize> = (0..W * H).filter(|&k| known[k]).collect();
    while !edge.is_empty() {
        let mut next = Vec::new();
        for k in edge {
            let (j, i) = (k / W, k % W);
            for n in [Some(j * W + (i + 1) % W), Some(j * W + (i + W - 1) % W), (j + 1 < H).then_some(k + W), k.checked_sub(W)].into_iter().flatten() {
                if !std::mem::replace(&mut known[n], true) {
                    out[n] = out[k];
                    next.push(n);
                }
            }
        }
        edge = next;
    }
    // Poisson's integral: about a pole, each place takes the mean of the last row stepped, the nearer the more.
    let from_pole = |j: usize| ((90.0 - lat(j).abs()).to_radians() / 2.0).tan();
    for k in (0..W * H).filter(|k| lat(k / W).abs() > TO_LAT_DEG) {
        let last = if k / W < H / 2 { (90.0 - TO_LAT_DEG) as usize } else { (89.0 + TO_LAT_DEG) as usize };
        let r = from_pole(k / W) / from_pole(last);
        let share = |i: usize| (1.0 - r * r) / (1.0 - 2.0 * r * ((i as f64 - (k % W) as f64) * TURN / W as f64).cos() + r * r);
        out[k] = (0..W).map(|i| share(i) * out[last * W + i]).sum::<f64>() / (0..W).map(share).sum::<f64>();
    }
    out
}

/// `field` between its cells' middles.
pub fn between(field: &[f64], lat_deg: f64, lon_deg: f64) -> f64 {
    let (y, x) = ((lat_deg + 89.5).clamp(0.0, (H - 1) as f64), (lon_deg + 179.5).rem_euclid(W as f64));
    let (j, i) = ((y as usize).min(H - 2), x as usize % W);
    let (up, along) = (y - j as f64, x - x.floor());
    let row = |j: usize| field[j * W + i] * (1.0 - along) + field[j * W + (i + 1) % W] * along;
    row(j) * (1.0 - up) + row(j + 1) * up
}
