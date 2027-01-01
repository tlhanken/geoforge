//! How a kind spreads from where it began.

use geoforge_core::grid::{Cell, Grid};
use geoforge_products::creatures::Abundance;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Ground that does not feed it takes this many times as long.
const HUNGRY: f64 = 3.0;
/// Ground with few of it takes this many times as long.
const THIN: f64 = 1.5;

#[derive(PartialEq)]
struct Next(f64, Cell);
impl Eq for Next {}
impl Ord for Next {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then(o.1.cmp(&self.1))
    }
}
impl PartialOrd for Next {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// How far it has come to each cell from `home`, km of good ground, as far as `limit_km`; no
/// further over ground that does not feed it than that lets it (`bears`). A kilometre is as many as
/// its `toil`.
pub fn spread(grid: &dyn Grid, radius_km: f64, home: Cell, (suits, bears, toil): (&[Option<Abundance>], &[f64], &[f32]), limit_km: f64) -> Vec<f32> {
    let mut come = vec![f64::INFINITY; grid.len()];
    // How much of what it bears is used up since it last fed.
    let mut spent = vec![0.0f64; grid.len()];
    let mut heap = BinaryHeap::from([Next(0.0, home)]);
    come[home as usize] = 0.0;
    while let Some(Next(d, c)) = heap.pop() {
        if d > come[c as usize] {
            continue;
        }
        let here = grid.center(c);
        for n in grid.neighbors(c).iter() {
            let (i, km) = (n as usize, here.angle_to(grid.center(n)) * radius_km * f64::from(toil[n as usize]));
            let (used, cost) = match suits[i] {
                Some(Abundance::Rare) => (0.0, km * THIN),
                Some(_) => (0.0, km),
                None => (spent[c as usize] + km / bears[i], km * HUNGRY),
            };
            let next = d + cost;
            if used <= 1.0 && next <= limit_km && next < come[i] {
                (come[i], spent[i]) = (next, used);
                heap.push(Next(next, n));
            }
        }
    }
    come.into_iter().map(|d| d as f32).collect()
}
