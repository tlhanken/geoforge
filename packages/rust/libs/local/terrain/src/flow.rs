//! Rain running down the ground of a map, gathering into streams, and wearing it down.

use crate::window::Window;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// How far up a stream of 1 m³/s its cutting works in all, km, and the power of the flow it goes with.
const CUTS_KM: f64 = 9.0;
const BY_FLOW: f64 = 0.45;
/// The rain that runs off the ground in a year as it is worn, mm.
const WEARS_MM: f64 = 200.0;
/// Rounds of running and cutting.
const ROUNDS: usize = 10;
/// The share of the difference to the ground about it that a slope creeps away each round.
const CREEPS: f64 = 0.06;
/// How much of a lip's height above the hollow behind it is worn off each round.
const BREACHES: f32 = 0.6;
/// The least fall from cell to cell, m.
const LEAST_FALL_M: f64 = 0.02;

/// Where each cell's water goes, and how much there is.
pub struct Drainage {
    /// The next cell down; itself where water leaves the map or meets a river, lake or sea.
    pub down: Vec<u32>,
    /// Cells from the lowest up: each after the one it runs to.
    order: Vec<u32>,
    /// Flow through each cell, m³/s, of rain on the map alone.
    pub flow_m3_s: Vec<f32>,
}

/// A height waiting its turn, the lowest first, ties by cell.
struct Next(f32, u32);
impl PartialEq for Next {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Next {}
impl PartialOrd for Next {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Next {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then_with(|| o.1.cmp(&self.1))
    }
}

impl Drainage {
    /// The way water takes over `height` to the cells that are `mouth`s or the map's edge, over
    /// the lowest lip of any hollow. `runs_off` is each cell's rain that runs off, m³/s.
    #[must_use]
    pub fn new(w: &Window, height: &[f32], mouth: &(dyn Fn(usize) -> bool + Sync), runs_off: &[f32]) -> Self {
        let n = w.len();
        let mut down: Vec<u32> = (0..n as u32).collect();
        let mut seen: Vec<bool> = (0..n).map(|i| mouth(i) || w.edge(i)).collect();
        let mut waiting: BinaryHeap<Next> = (0..n).filter(|&i| seen[i]).map(|i| Next(height[i], i as u32)).collect();
        let mut order = Vec::with_capacity(n);
        while let Some(Next(level, i)) = waiting.pop() {
            order.push(i);
            for (j, _) in w.round(i as usize) {
                if !seen[j] {
                    seen[j] = true;
                    down[j] = i;
                    waiting.push(Next(height[j].max(level), j as u32));
                }
            }
        }
        steepest(w, height, &mut down, &order);
        let mut flow_m3_s = runs_off.to_vec();
        for &i in order.iter().rev() {
            let to = down[i as usize] as usize;
            if to != i as usize {
                flow_m3_s[to] += flow_m3_s[i as usize];
            }
        }
        Self { down, order, flow_m3_s }
    }

    /// Cut `height` along the streams: each round a stream eats its way up from where it runs to,
    /// faster the more water it has and the softer the rock ([`Drainage::cut`]).
    fn cut(&self, w: &Window, height: &mut [f32], soft: &[f32]) {
        let per_round = CUTS_KM / ROUNDS as f64;
        for &i in &self.order {
            let (i, to) = (i as usize, self.down[i as usize] as usize);
            if to != i {
                let km = if i.abs_diff(to) == 1 || i.abs_diff(to) == w.width { w.cell_km } else { std::f64::consts::SQRT_2 * w.cell_km };
                let c = per_round * f64::from(soft[i]) * f64::from(self.flow_m3_s[i]).powf(BY_FLOW) / km;
                height[i] = ((f64::from(height[i]) + c * f64::from(height[to])) / (1.0 + c)) as f32;
            }
        }
    }

    /// Where water spills over a lip it wears the lip down, not the hollow full.
    fn breach(&self, height: &mut [f32], mouth: &(dyn Fn(usize) -> bool + Sync)) {
        for &i in self.order.iter().rev() {
            let (i, to) = (i as usize, self.down[i as usize] as usize);
            if to != i && !mouth(to) && self.down[to] as usize != to && height[to] > height[i] {
                height[to] += BREACHES * (height[i] - height[to]);
            }
        }
    }

    /// Lift whatever would stand below the ground its water runs to.
    fn fall(&self, height: &mut [f32]) {
        for &i in &self.order {
            let (i, to) = (i as usize, self.down[i as usize] as usize);
            if to != i {
                height[i] = height[i].max(height[to] + LEAST_FALL_M as f32);
            }
        }
    }
}

/// Send each cell's water to the lowest of those round it that comes before it in `order`.
fn steepest(w: &Window, height: &[f32], down: &mut [u32], order: &[u32]) {
    let mut rank = vec![0u32; order.len()];
    order.iter().enumerate().for_each(|(k, &i)| rank[i as usize] = k as u32);
    for &i in order {
        let i = i as usize;
        if down[i] as usize == i {
            continue;
        }
        let fall = |(j, km): (usize, f64)| (f64::from(height[i] - height[j]) / km, j);
        let best = w.round(i).filter(|&(j, _)| rank[j] < rank[i]).map(fall).max_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
        if let Some((slope, j)) = best
            && slope > 0.0
        {
            down[i] = j as u32;
        }
    }
}

/// Wear `height` down by rain, leaving the cells that are `mouth`s as they are, and tell where
/// the water runs on what is left. All of it is worn as by [`WEARS_MM`] of rain: how much a wet
/// country's rain has worn it more than a dry one's is in the world's relief already.
#[must_use]
pub fn wear(w: &Window, height: &mut [f32], mouth: &(dyn Fn(usize) -> bool + Sync), runs_off: &[f32], soft: &[f32]) -> Drainage {
    let even = (WEARS_MM / 1000.0 * (1000.0 * w.cell_km).powi(2) / 31_557_600.0) as f32;
    let wears: Vec<f32> = (0..w.len()).map(|i| if mouth(i) { 0.0 } else { even }).collect();
    for _ in 0..ROUNDS {
        let d = Drainage::new(w, height, mouth, &wears);
        d.breach(height, mouth);
        d.cut(w, height, soft);
        creep(w, height, mouth);
    }
    let last = Drainage::new(w, height, mouth, runs_off);
    last.fall(height);
    last
}

/// Slopes creep towards the middling height of the ground about them.
fn creep(w: &Window, height: &mut [f32], mouth: &(dyn Fn(usize) -> bool + Sync)) {
    use rayon::prelude::*;
    let old = height.to_vec();
    height.par_iter_mut().enumerate().filter(|(i, _)| !mouth(*i) && !w.edge(*i)).for_each(|(i, h)| {
        let mean = w.round(i).map(|(j, _)| old[j]).sum::<f32>() / 8.0;
        *h += CREEPS as f32 * (mean - old[i]);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plain sloping north to a shore, with bumps on it.
    fn country() -> (Window, Vec<f32>) {
        let w = Window::new((45.0, 5.0), 20.0, 0.5, 6371.0).unwrap();
        let height = (0..w.len())
            .map(|i| {
                let (x, y) = ((i % w.width) as f32, (i / w.width) as f32);
                4.0 * (y - 3.0) + 30.0 * (0.9 * x).sin() * (0.7 * y).cos()
            })
            .collect();
        (w, height)
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WATER-001"))]
    fn all_rain_comes_down_to_a_mouth() {
        let (w, height) = country();
        let shore = |i: usize| i / w.width < 3;
        let d = Drainage::new(&w, &height, &shore, &vec![0.01; w.len()]);
        let out: f64 = (0..w.len()).filter(|&i| d.down[i] as usize == i).map(|i| f64::from(d.flow_m3_s[i])).sum();
        assert!((out - 0.01 * w.len() as f64).abs() < 1e-3 * out, "{out}");
        assert!((0..w.len()).filter(|&i| d.down[i] as usize == i).all(|i| shore(i) || w.edge(i)));
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WATER-002"))]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WATER-003"))]
    fn rain_cuts_valleys_that_only_fall() {
        let (w, before) = country();
        let shore = |i: usize| i / w.width < 3;
        let mut after = before.clone();
        let d = wear(&w, &mut after, &shore, &vec![0.01; w.len()], &vec![1.0; w.len()]);
        assert!((0..w.len()).filter(|&i| d.down[i] as usize != i).all(|i| after[i] > after[d.down[i] as usize]), "water never runs up");
        let busiest = (0..w.len()).filter(|&i| d.down[i] as usize != i).max_by(|&a, &b| d.flow_m3_s[a].total_cmp(&d.flow_m3_s[b])).unwrap();
        assert!(after[busiest] < before[busiest].max(5.0), "{} was {}", after[busiest], before[busiest]);
        // Hard rock is worn less.
        let mut hard = before.clone();
        let _ = wear(&w, &mut hard, &shore, &vec![0.01; w.len()], &vec![0.1; w.len()]);
        let lost = |now: &[f32]| before.iter().zip(now).map(|(b, n)| f64::from((b - n).abs())).sum::<f64>();
        assert!(lost(&hard) < lost(&after));
    }
}
