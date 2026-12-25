//! How the winds and the storms' eddies carry the air's heat.

use super::{Budget, ramp};
use geoforge_atmosphere::TRADE_WIND_M_S;
use std::f64::consts::TAU;

/// Share of the low winds' speed at which heat is carried, and how fully their departure from
/// the latitude's mean carries warmth across the annual gradient.
const WIND_SHARE: f64 = 1.26;
const GRADIENT_SHARE: f64 = 1.33;
/// Latitudes between which it comes to: nearer the equator wind blowing out of the cold sinks
/// and warms as it goes.
const SINKING_LAT: f64 = 20.0;
const LEVEL_LAT: f64 = 50.0;
/// How far upwind high ground still holds back the warmth or cold that low winds bring, km.
const UPWIND_KM: f64 = 2200.0;
/// Eddy mixing of heat everywhere and what storm tracks add, m²/s.
const MIXING: f64 = 2.13e6;
const MIXING_STORMS: f64 = 4.19e6;
/// Poleward temperature gradients (°C per 1112 km) from which storms mix, and at which they do
/// so in full.
const STORMS_FROM: f64 = 0.722;
const STORMS_FULL: f64 = 6.1;
/// When the northern summer solstice's winds are at their height, as a share of the year after
/// the spring equinox.
pub(crate) const WIND_PEAK: f64 = 0.329;

/// What a few days share: the air's heat moved along each latitude and then from pole to pole,
/// each solved for the end of the step, so that any step is stable.
pub(crate) struct Flow {
    width: usize,
    /// Warmth the winds bring across the annual balance's gradient, °C a step.
    brought: Vec<f64>,
    round: Rings,
    across: Ladder,
}

impl Flow {
    /// The flow at `season`, a share of the year after the northern spring equinox, over the
    /// `air` as it is.
    pub(crate) fn new(b: &Budget<'_>, air: &[f64], season: f64) -> Self {
        let g = &b.heat.atmo.g;
        let (w, h) = (g.w, g.h);
        let summer = 0.5 * (1.0 + (TAU * (season - WIND_PEAK)).cos());
        let speed = |of: fn(&(f64, f64)) -> f64| -> Vec<f64> {
            let at = |jul: &(f64, f64), jan: &(f64, f64)| summer * of(jul) + (1.0 - summer) * of(jan);
            b.heat.wind[0].iter().zip(b.heat.wind[1]).map(|(jul, jan)| WIND_SHARE * TRADE_WIND_M_S * at(jul, jan)).collect()
        };
        let (u, v) = (speed(|w| w.0), speed(|w| w.1));
        let row_mean = |f: &dyn Fn(usize) -> f64, y: usize| (y * w..(y + 1) * w).map(f).sum::<f64>() / w as f64;
        let mixing = storm_mixing(b, &(0..h).map(|y| row_mean(&|i| b.balance[i] + air[i], y)).collect::<Vec<f64>>());
        let mut brought = vec![0.0; b.n];
        if b.seasonal {
            let reach = (UPWIND_KM * 1000.0 / b.dy).round() as usize;
            for (y, row) in brought.chunks_mut(w).enumerate() {
                let (north, south) = (y.saturating_sub(1), (y + 1).min(h - 1));
                let slope = (b.balance[north * w] - b.balance[south * w]) / ((south - north) as f64 * b.dy);
                let share = GRADIENT_SHARE * ramp(SINKING_LAT, LEVEL_LAT, g.lat(y).abs());
                let mean = row_mean(&|i| v[i], y);
                for (x, brought) in row.iter_mut().enumerate() {
                    let i = y * w + x;
                    let from = if v[i] > mean { y..=(y + reach).min(h - 1) } else { y.saturating_sub(reach)..=y };
                    let passes = from.map(|y| b.passes[y * w + x]).fold(1.0, f64::min);
                    *brought = -share * b.dt * (v[i] - mean) * passes * slope;
                }
            }
        }
        // What a cell takes in a step from its neighbour `j`: the wind blowing in over the edge
        // between them, and mixing.
        let taken = |i: usize, j: usize, blown_in: f64, mixed: f64, apart: f64| b.dt * b.passes[i].min(b.passes[j]) * (blown_in.max(0.0) / apart + mixed / (apart * apart));
        let mut sides = [(); 4].map(|()| vec![0.0; b.n]);
        for i in 0..b.n {
            let (y, x) = (i / w, i % w);
            let (west, east) = (y * w + (x + w - 1) % w, y * w + (x + 1) % w);
            let dx = b.dy * b.centre[y];
            sides[0][i] = taken(i, west, 0.5 * (u[i] + u[west]), mixing[y], dx);
            sides[1][i] = taken(i, east, -0.5 * (u[i] + u[east]), mixing[y], dx);
            let mixed = |other: usize, edge: usize| 0.5 * (mixing[y] + mixing[other]) * b.edge[edge] / b.centre[y];
            if y > 0 {
                sides[2][i] = taken(i, i - w, -0.5 * (v[i] + v[i - w]), mixed(y - 1, y), b.dy);
            }
            if y + 1 < h {
                sides[3][i] = taken(i, i + w, 0.5 * (v[i] + v[i + w]), mixed(y + 1, y + 1), b.dy);
            }
        }
        let [west, east, north, south] = sides;
        Self { width: w, brought, round: Rings::new(w, west, &east), across: Ladder::new(w, north, &south) }
    }

    pub(crate) fn carry(&self, air: &mut [f64]) {
        air.iter_mut().zip(&self.brought).for_each(|(a, b)| *a += b);
        for (y, row) in air.chunks_mut(self.width).enumerate() {
            self.round.solve(y, row);
        }
        self.across.solve(air);
    }
}

/// Eddy mixing at each latitude, m²/s, storms' where the sea-level temperature `zonal` falls
/// steeply toward the pole.
fn storm_mixing(b: &Budget<'_>, zonal: &[f64]) -> Vec<f64> {
    let h = zonal.len();
    let reach = (8.0 / b.heat.atmo.g.res).round() as usize;
    (0..h)
        .map(|y| {
            let (north, south) = (y.saturating_sub(reach), (y + reach).min(h - 1));
            let slope = (zonal[north] - zonal[south]).abs() / ((south - north) as f64 * b.dy) * 1.112e6;
            MIXING + MIXING_STORMS * ramp(STORMS_FROM, STORMS_FULL, slope)
        })
        .collect()
}

/// Latitude circles in which cell `x` ends a step at `t[x]`, where `(1 + before + after) t[x] −
/// before t[x − 1] − after t[x + 1]` is what it began with. Each is opened between its last cell
/// and its first, factored, and closed again by Sherman and Morrison's correction.
struct Rings {
    width: usize,
    before: Vec<f64>,
    pivot: Vec<f64>,
    next: Vec<f64>,
    join: Vec<f64>,
    /// For each ring, the last cell's weight in the correction, and its scale.
    close: Vec<(f64, f64)>,
}

impl Rings {
    fn new(width: usize, before: Vec<f64>, after: &[f64]) -> Self {
        let n = before.len();
        let (mut pivot, mut next, mut join) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut weights = Vec::with_capacity(n / width);
        for first in (0..n).step_by(width) {
            let last = first + width - 1;
            let whole = |i: usize| 1.0 + before[i] + after[i];
            let weight = before[first] / whole(first);
            for i in first..=last {
                let ends = if i == first { whole(first) } else { 0.0 } + if i == last { after[last] * weight } else { 0.0 };
                let gone = if i > first { before[i] * next[i - 1] } else { 0.0 };
                pivot[i] = 1.0 / (whole(i) + ends + gone);
                next[i] = if i < last { -after[i] * pivot[i] } else { 0.0 };
            }
            (join[first], join[last]) = (-whole(first), -after[last]);
            weights.push(weight);
        }
        let mut rings = Self { width, before, pivot, next, join: Vec::new(), close: Vec::new() };
        for (y, (row, weight)) in join.chunks_mut(width).zip(weights).enumerate() {
            rings.sweep(y, row);
            rings.close.push((weight, 1.0 / (1.0 + row[0] + weight * row[width - 1])));
        }
        rings.join = join;
        rings
    }

    /// Solve the opened ring `y` in place.
    fn sweep(&self, y: usize, t: &mut [f64]) {
        let ring = y * self.width..(y + 1) * self.width;
        let mut last = 0.0;
        for ((t, before), pivot) in t.iter_mut().zip(&self.before[ring.clone()]).zip(&self.pivot[ring.clone()]) {
            // The first cell's tie is to the last one, which the correction brings in.
            *t = (*t + before * last) * pivot;
            last = *t;
        }
        last = 0.0;
        for (t, next) in t.iter_mut().zip(&self.next[ring]).rev() {
            *t -= next * last;
            last = *t;
        }
    }

    fn solve(&self, y: usize, t: &mut [f64]) {
        self.sweep(y, t);
        let (weight, scale) = self.close[y];
        let k = (t[0] + weight * t[self.width - 1]) * scale;
        t.iter_mut().zip(&self.join[y * self.width..]).for_each(|(t, join)| *t -= k * join);
    }
}

/// The same from pole to pole, every column at once; the ends are open.
struct Ladder {
    width: usize,
    before: Vec<f64>,
    pivot: Vec<f64>,
    next: Vec<f64>,
}

impl Ladder {
    fn new(width: usize, before: Vec<f64>, after: &[f64]) -> Self {
        let n = before.len();
        let (mut pivot, mut next) = (vec![0.0; n], vec![0.0; n]);
        for i in 0..n {
            let gone = if i >= width { before[i] * next[i - width] } else { 0.0 };
            pivot[i] = 1.0 / (1.0 + before[i] + after[i] + gone);
            next[i] = -after[i] * pivot[i];
        }
        Self { width, before, pivot, next }
    }

    fn solve(&self, t: &mut [f64]) {
        let w = self.width;
        for i in 0..t.len() {
            let north = if i >= w { t[i - w] } else { 0.0 };
            t[i] = (t[i] + self.before[i] * north) * self.pivot[i];
        }
        for i in (0..t.len() - w).rev() {
            t[i] -= self.next[i] * t[i + w];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::YearHeat;
    use geoforge_atmosphere::{Atmo, AtmoGrid, Radiation};

    fn uneven(n: usize, k: f64) -> Vec<f64> {
        (0..n).map(|i| 1.5 + (i as f64 * k).sin()).collect()
    }

    /// Rings solve their own equation, and even warmth stays even.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-009"))]
    fn rings_close() {
        let (w, n) = (6, 12);
        let (before, after) = (uneven(n, 1.3), uneven(n, 2.1));
        let rings = Rings::new(w, before.clone(), &after);
        let was = uneven(w, 0.7);
        let mut t = was.clone();
        rings.solve(1, &mut t);
        for x in 0..w {
            let i = w + x;
            let back = (1.0 + before[i] + after[i]) * t[x] - before[i] * t[(x + w - 1) % w] - after[i] * t[(x + 1) % w];
            assert!((back - was[x]).abs() < 1e-4, "cell {x}: {back} for {}", was[x]);
        }
    }

    /// The same from pole to pole, where nothing lies beyond the ends.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-009"))]
    fn even_warmth_stays_even() {
        let (w, n) = (3, 15);
        let (mut before, mut after) = (uneven(n, 1.3), uneven(n, 2.1));
        before[..w].fill(0.0);
        after[n - w..].fill(0.0);
        let mut t = vec![7.0; n];
        Ladder::new(w, before, &after).solve(&mut t);
        assert!(t.iter().all(|t| (t - 7.0).abs() < 1e-4), "{t:?}");
    }

    /// A wind from the south brings a plain warmth, and less of it with mountains some way
    /// upwind; mountains as far downwind take none of it.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-015"))]
    fn mountains_upwind_hold_warmth_back() {
        let g = AtmoGrid::new(4.0);
        let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(1), "Earth");
        let radiation = Radiation::for_body(&body, 3.2, 0.0);
        let balance: Vec<f64> = (0..g.len()).map(|i| 27.0 - 0.5 * g.lat(i / g.w).abs()).collect();
        let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| if g.lon(i % g.w).abs() < 30.0 { (0.0, 0.5) } else { (0.0, 0.0) }).collect();
        let (none, rain) = (vec![0.0; g.len()], vec![500.0; g.len()]);
        let warmth = |ridge: f64| {
            let elev = (0..g.len()).map(|i| if (g.lat(i / g.w) - ridge).abs() < 3.0 { 4000.0 } else { 0.0 }).collect();
            let atmo = Atmo { g, wet: true, elev, land: vec![1.0; g.len()] };
            let heat = YearHeat { body: &body, radiation: &radiation, atmo: &atmo, wind: [&wind, &wind], balance: &balance, currents: &none, rain: [&rain, &rain], lapse: 6.5 };
            Flow::new(&Budget::new(&heat), &none, 0.0).brought[g.index(54.0, 0.0)]
        };
        let (open, behind, before) = (warmth(-60.0), warmth(42.0), warmth(66.0));
        assert!(open > 0.0 && behind < 0.7 * open, "over plains {open:.3} °C a step, behind mountains {behind:.3}");
        assert!((before - open).abs() < 1e-9, "before mountains {before:.3}");
    }
}
