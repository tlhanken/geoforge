//! Winds near the ground turned by high ground, on a turning world.
//!
//! The moist air near the ground is a layer ([`LAYER_M`] deep over lowlands) that thins over
//! high ground, where drag also holds it back. The departure from the wind that would blow
//! over flat ground is the layer's own steady, linear answer (Matsuno 1966; Gill 1980): air
//! piles up against the slopes, the pressure it raises pushes back, and the planet's rotation
//! turns the outflow. So wind blowing at a high coast does not split evenly round it but runs
//! along it as a jet, as the Somali jet does along East Africa's highlands. Over flat ground
//! nothing changes. The rising and sinking that the large-scale pattern sets up stay, as far as
//! there is a layer to rise: a plateau's thin air does not draw in or put out what a full
//! column over the plains does.

use super::grid::{Atmo, AtmoGrid};
use super::stationary::TRADE_WIND_M_S;
use geoforge_surface_common::ring::{self, Stencil};

/// Depth of the layer over ground at sea level, m, and the least share of it left over the
/// highest ground.
const LAYER_M: f64 = 2620.0;
const LEAST_SHARE: f64 = 0.1;
/// Friction on the layer over flat ground, per day, and how much more there is of it per km
/// of ground.
const FRICTION_PER_DAY: f64 = 0.835;
const GROUND_DRAG_PER_KM: f64 = 3.13;
/// Speed of the layer's gravity waves, m/s, and how fast its pressure settles, per day.
const WAVE_M_S: f64 = 48.5;
const SETTLING_PER_DAY: f64 = 0.188;
/// Finest grid the layer is solved on, degrees: the turning is as wide as the highlands.
const SOLVED_DEG: f64 = 2.0;
const DAY_S: f64 = 86_400.0;

type Wind = (f64, f64);

/// `wind` (over flat ground, in trade-wind units) as it blows over the world's real ground.
#[must_use]
pub fn over_terrain(a: &Atmo, wind: &[Wind], radius_km: f64, rotation_h: f64) -> Vec<Wind> {
    let fine = &a.g;
    let g = AtmoGrid::new(fine.res.max(SOLVED_DEG));
    if a.elev.iter().all(|&z| z <= 0.0) {
        return wind.to_vec();
    }
    let part = |f: &dyn Fn(usize) -> f64| coarsen(fine, &g, f);
    let (z, u, v) = (part(&|i| a.elev[i].max(0.0)), part(&|i| wind[i].0 * TRADE_WIND_M_S), part(&|i| wind[i].1 * TRADE_WIND_M_S));
    let (du, dv) = Layer::new(g, &z, radius_km, rotation_h).turned(&u, &v);
    (0..fine.len())
        .map(|i| {
            let (lat, lon) = (fine.lat(i / fine.w), fine.lon(i % fine.w));
            (wind[i].0 + g.sample(&du, lat, lon) / TRADE_WIND_M_S, wind[i].1 + g.sample(&dv, lat, lon) / TRADE_WIND_M_S)
        })
        .collect()
}

/// Means of `f` over the fine cells centred in each cell of `g`.
fn coarsen(fine: &AtmoGrid, g: &AtmoGrid, f: &dyn Fn(usize) -> f64) -> Vec<f64> {
    let mut sums = vec![(0.0, 0.0); g.len()];
    for i in 0..fine.len() {
        let s = &mut sums[g.index(fine.lat(i / fine.w), fine.lon(i % fine.w))];
        *s = (s.0 + f(i), s.1 + 1.0);
    }
    sums.iter().map(|&(s, n)| s / f64::max(n, 1.0)).collect()
}

/// One face of a cell: the speed across it per unit of the pressure around the cell, the
/// layer's share left on it, and its length over the cell's area.
#[derive(Clone, Copy, Default)]
struct Face {
    push: Stencil,
    depth: f64,
    span: f64,
    /// Turning rate and friction there, 1/s.
    turn: f64,
    friction: f64,
}

impl Face {
    /// Speeds (along, to the left) that a force (along, to the left) keeps up against
    /// friction and turning: along the face's normal.
    fn along(&self, force: Wind) -> f64 {
        (self.friction * force.0 + self.turn * force.1) / (self.friction.powi(2) + self.turn.powi(2))
    }

    /// Speed across the face of cell (`y`, `x`) that the pressure `p` drives.
    fn speed(&self, g: &AtmoGrid, p: &[f64], y: usize, x: usize) -> f64 {
        let row = |k: usize| (y + k).saturating_sub(1).min(g.h - 1) * g.w;
        self.push.iter().enumerate().map(|(k, w)| (0..3).map(|j| w[j] * p[row(k) + (x + g.w + j - 1) % g.w]).sum::<f64>()).sum()
    }
}

/// The layer near the ground of one world: each cell's east and north face.
struct Layer {
    g: AtmoGrid,
    east: Vec<Face>,
    north: Vec<Face>,
    /// The layer's share left over each cell, and the high ground's extra drag, 1/s.
    share: Vec<f64>,
    drag: Vec<f64>,
}

impl Layer {
    fn new(g: AtmoGrid, z: &[f64], radius_km: f64, rotation_h: f64) -> Self {
        let step = g.res.to_radians();
        let dy = step * radius_km * 1000.0;
        let turn = |lat: f64| 4.0 * std::f64::consts::PI / (rotation_h * 3600.0) * lat.to_radians().sin();
        let share: Vec<f64> = z.iter().map(|z| (1.0 - z / LAYER_M).clamp(LEAST_SHARE, 1.0)).collect();
        let flat = FRICTION_PER_DAY / DAY_S;
        let drag: Vec<f64> = z.iter().map(|z| flat * GROUND_DRAG_PER_KM * z / 1000.0).collect();
        let face = |i: usize, j: usize, lat: f64, span: f64| Face { push: [[0.0; 3]; 3], depth: share[i].min(share[j]), span, turn: turn(lat), friction: flat + 0.5 * (drag[i] + drag[j]) };
        let east = (0..g.len())
            .map(|i| {
                let (y, lat) = (i / g.w, g.lat(i / g.w));
                let dx = dy * lat.to_radians().cos();
                let mut f = face(i, y * g.w + (i + 1) % g.w, lat, 1.0 / dx);
                let (down, side) = (f.along((1.0 / dx, 0.0)), f.along((0.0, 0.25 / dy)));
                f.push[1] = [0.0, down, -down];
                for x in 1..3 {
                    f.push[0][x] -= side;
                    f.push[2][x] += side;
                }
                f
            })
            .collect();
        let north = (0..g.len())
            .map(|i| {
                let y = i / g.w;
                if y == 0 {
                    return Face::default();
                }
                let lat = g.lat(y) + 0.5 * g.res;
                let wide = lat.to_radians().cos();
                let mut f = face(i, i - g.w, lat, wide / (dy * g.lat(y).to_radians().cos()));
                // North is to the left of east, so east is to the right of north.
                let (down, side) = (f.along((1.0 / dy, 0.0)), f.along((0.0, -0.25 / (dy * wide))));
                for (k, d) in [(0, -down), (1, down)] {
                    f.push[k] = [side, d, -side];
                }
                f
            })
            .collect();
        Self { g, east, north, share, drag }
    }

    /// The change to the wind (`u`, `v`, m/s) that the ground makes.
    fn turned(&self, u: &[f64], v: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let (g, n) = (&self.g, self.g.len());
        let east_of = |i: usize| i / g.w * g.w + (i + 1) % g.w;
        let mean = |f: &dyn Fn(usize) -> f64, i: usize, j: usize| 0.5 * (f(i) + f(j));
        let held = (|i: usize| -self.drag[i] * u[i], |i: usize| -self.drag[i] * v[i]);
        // What the ground's drag alone would change on each face.
        let slowed_east: Vec<f64> = (0..n).map(|i| self.east[i].along((mean(&held.0, i, east_of(i)), mean(&held.1, i, east_of(i))))).collect();
        let slowed_north: Vec<f64> = (0..n).map(|i| if i < g.w { 0.0 } else { self.north[i].along((mean(&held.1, i, i - g.w), -mean(&held.0, i, i - g.w))) }).collect();
        // The air that then piles up, beyond what the pattern raises, and pressure must drive off.
        let flat_east = |i: usize| mean(&|k| u[k], i, east_of(i));
        let flat_north = |i: usize| if i < g.w { 0.0 } else { mean(&|k| v[k], i, i - g.w) };
        let layer_east = |i: usize| self.east[i].depth * (slowed_east[i] + flat_east(i));
        let layer_north = |i: usize| self.north[i].depth * (slowed_north[i] + flat_north(i));
        let piled: Vec<f64> = (0..n).map(|i| self.share[i] * self.gathered(i, &flat_east, &flat_north) - self.gathered(i, &layer_east, &layer_north)).collect();
        let p = ring::solve(g.w, &self.balance(), &piled);
        let across_east: Vec<f64> = (0..n).map(|i| slowed_east[i] + self.east[i].speed(g, &p, i / g.w, i % g.w)).collect();
        let across_north: Vec<f64> = (0..n).map(|i| slowed_north[i] + self.north[i].speed(g, &p, i / g.w, i % g.w)).collect();
        let west_of = |i: usize| i / g.w * g.w + (i + g.w - 1) % g.w;
        let south = |i: usize| across_north.get(i + g.w).copied().unwrap_or(0.0);
        ((0..n).map(|i| 0.5 * (across_east[i] + across_east[west_of(i)])).collect(), (0..n).map(|i| 0.5 * (across_north[i] + south(i))).collect())
    }

    /// Net outflow of cell `i`, per second, of flows across the faces.
    fn gathered(&self, i: usize, east: &dyn Fn(usize) -> f64, north: &dyn Fn(usize) -> f64) -> f64 {
        let w = self.g.w;
        let west = i / w * w + (i + w - 1) % w;
        let below = if i + w < self.g.len() { north(i + w) * self.south_span(i) } else { 0.0 };
        (east(i) - east(west)) * self.east[i].span + north(i) * self.north[i].span - below
    }

    /// Length of cell `i`'s southern face over the cell's area, 1/m.
    fn south_span(&self, i: usize) -> f64 {
        let cos = |y: usize| self.g.lat(y).to_radians().cos();
        let y = i / self.g.w;
        self.north[i + self.g.w].span * cos(y + 1) / cos(y)
    }

    /// Each cell's outflow per unit of the pressure around it, with the pressure's settling.
    fn balance(&self) -> Vec<Stencil> {
        let g = &self.g;
        (0..g.len())
            .map(|i| {
                let (y, x) = (i / g.w, i % g.w);
                let mut s = [[0.0; 3]; 3];
                s[1][1] = SETTLING_PER_DAY / DAY_S / (WAVE_M_S * WAVE_M_S);
                let mut add = |f: &Face, by: f64, down: usize, left: usize| {
                    for k in 0..3 - down {
                        for j in left..3 {
                            s[k + down][j - left] += by * f.depth * f.push[k][j];
                        }
                    }
                };
                let west = &self.east[y * g.w + (x + g.w - 1) % g.w];
                add(&self.east[i], self.east[i].span, 0, 0);
                add(west, -self.east[i].span, 0, 1);
                add(&self.north[i], self.north[i].span, 0, 0);
                if y + 1 < g.h {
                    add(&self.north[i + g.w], -self.south_span(i), 1, 0);
                }
                // Past a pole the pressure is the polar row's own.
                for (edge, k) in [(y == 0, 0), (y + 1 == g.h, 2)] {
                    if edge {
                        let past = std::mem::take(&mut s[k]);
                        s[1].iter_mut().zip(past).for_each(|(own, w)| *own += w);
                    }
                }
                s
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn world(high: impl Fn(f64, f64) -> f64) -> Atmo {
        let g = AtmoGrid::new(3.0);
        let elev: Vec<f64> = (0..g.len()).map(|i| high(g.lat(i / g.w), g.lon(i % g.w))).collect();
        Atmo { land: elev.iter().map(|&z| f64::from(u8::from(z > 0.0))).collect(), elev, g, wet: true }
    }

    /// Trades blowing at a highland on the equator, on a world with a 24-hour day.
    fn trades_at_highlands(height: f64) -> (Atmo, Vec<Wind>, Vec<Wind>) {
        let a = world(|lat, lon| if lat.abs() < 30.0 && (20.0..40.0).contains(&lon) { height } else { 0.0 });
        let trades: Vec<Wind> = (0..a.g.len()).map(|i| (-(-(a.g.lat(i / a.g.w) / 25.0).powi(2)).exp(), 0.0)).collect();
        let turned = over_terrain(&a, &trades, 6371.0, 24.0);
        (a, trades, turned)
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-FLOW-002"))]
    fn flat_ground_changes_nothing() {
        let (_, trades, turned) = trades_at_highlands(0.0);
        assert_eq!(trades, turned);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-FLOW-002"))]
    fn wind_goes_round_high_ground() {
        let (a, trades, turned) = trades_at_highlands(2400.0);
        let at = |f: &[Wind], lat: f64, lon: f64| f[a.g.index(lat, lon)];
        assert!(at(&turned, 15.0, 30.0).0.abs() < 0.8 * at(&trades, 15.0, 30.0).0.abs(), "slow over it {:?}", at(&turned, 15.0, 30.0));
        assert!(at(&turned, 33.0, 30.0).0.abs() > 1.2 * at(&trades, 33.0, 30.0).0.abs(), "fast past its end {:?}", at(&turned, 33.0, 30.0));
        let far = (at(&turned, 0.0, -150.0), at(&trades, 0.0, -150.0));
        assert!((far.0.0 - far.1.0).abs() < 0.2, "little changed far away {far:?}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-FLOW-003"))]
    fn a_jet_runs_along_a_high_coast() {
        let (a, _, turned) = trades_at_highlands(2400.0);
        for lat in [24.0, -24.0] {
            let poleward = |lon: f64| turned[a.g.index(lat, lon)].1 * lat.signum();
            assert!(poleward(42.0) > 0.4, "poleward along the windward side at {lat}: {}", poleward(42.0));
            assert!(poleward(42.0) > 1.5 * poleward(14.0).abs(), "the lee has no such jet at {lat}: {}", poleward(14.0));
        }
    }
}
