//! The web of trade: which places deal with which, over what ways, and how much passes.

use crate::haul::{Nearest, Reached, Ways};
use geoforge_core::grid::{Cell, Grid};
use rayon::prelude::*;
use std::collections::{BTreeMap, BinaryHeap, HashMap};

/// A way between two places whose lands touch.
#[derive(Debug, Clone, PartialEq)]
pub struct Link {
    pub between: (usize, usize),
    pub cost: f64,
    /// Where it leaves the first's land for the second's.
    meet: (Cell, Cell),
}

/// Places and the links between neighbours.
pub struct Web {
    pub links: Vec<Link>,
    /// For each place, its links and the places at their other ends.
    pub of: Vec<Vec<(usize, usize)>>,
}

impl Web {
    /// The cheapest way between every two places whose lands touch, if it costs no more
    /// than `leg` or goes through peopled country, where there are inns if not towns.
    #[must_use]
    pub fn new(grid: &dyn Grid, ways: &Ways<'_>, near: &Nearest, places: usize, leg: f64, peopled: impl Fn(Cell) -> bool) -> Self {
        let mut cheapest: BTreeMap<(usize, usize), Link> = BTreeMap::new();
        for c in grid.cells() {
            let Some(a) = near.place[c as usize] else { continue };
            for n in grid.neighbors(c).iter().filter(|&n| n > c) {
                let Some(b) = near.place[n as usize].filter(|&b| b != a) else { continue };
                let cost = near.cost[c as usize] + ways.between(c, n) + near.cost[n as usize];
                let (between, meet) = if a < b { ((a as usize, b as usize), (c, n)) } else { ((b as usize, a as usize), (n, c)) };
                if cost.is_finite() && (cost <= leg || peopled(c) && peopled(n)) && cheapest.get(&between).is_none_or(|l| cost < l.cost) {
                    cheapest.insert(between, Link { between, cost, meet });
                }
            }
        }
        let links: Vec<Link> = cheapest.into_values().collect();
        let mut of = vec![Vec::new(); places];
        for (i, l) in links.iter().enumerate() {
            of[l.between.0].push((i, l.between.1));
            of[l.between.1].push((i, l.between.0));
        }
        Self { links, of }
    }

    /// Places in a row, each `apart` from the next.
    #[cfg(test)]
    pub(crate) fn row(places: usize, apart: f64) -> Self {
        let links: Vec<Link> = (1..places).map(|k| Link { between: (k - 1, k), cost: apart, meet: (0, 0) }).collect();
        let of = (0..places)
            .map(|k| links.iter().enumerate().filter_map(|(l, x)| if x.between.0 == k { Some((l, x.between.1)) } else { (x.between.1 == k).then_some((l, x.between.0)) }).collect())
            .collect();
        Self { links, of }
    }

    /// Every place within `reach` of `from`, nearest first: its cost, and the link and the place
    /// by which it is come to.
    #[must_use]
    pub fn within(&self, from: usize, reach: f64) -> Vec<Visit> {
        let mut best: HashMap<usize, (f64, Option<(usize, usize)>)> = HashMap::from([(from, (0.0, None))]);
        let mut heap = BinaryHeap::from([Reached(0.0, from as u32)]);
        let mut out = Vec::new();
        while let Some(Reached(d, i)) = heap.pop() {
            let (known, by) = best[&(i as usize)];
            if known < d {
                continue;
            }
            out.push(Visit { place: i as usize, cost: d, by });
            for &(link, other) in &self.of[i as usize] {
                let next = d + self.links[link].cost;
                if next <= reach && best.get(&other).is_none_or(|b| next < b.0) {
                    best.insert(other, (next, Some((link, i as usize))));
                    heap.push(Reached(next, other as u32));
                }
            }
        }
        out
    }

    /// What passes along each link when `traders` deal with one another, each two by their sizes
    /// and how near they are.
    #[must_use]
    pub fn traffic(&self, traders: &[usize], size: &[f64], reach: f64) -> Vec<f64> {
        let trades: Vec<bool> = {
            let mut t = vec![false; size.len()];
            traders.iter().for_each(|&i| t[i] = true);
            t
        };
        let from = |&i: &usize| {
            let visits = self.within(i, reach);
            let mut carried: HashMap<usize, f64> = HashMap::new();
            let mut on = Vec::new();
            for v in visits.iter().rev() {
                let ends = if trades[v.place] && v.place != i { size[i] * size[v.place] / (v.cost + 0.1 * reach) } else { 0.0 };
                let load = ends + carried.remove(&v.place).unwrap_or(0.0);
                if let Some((link, back)) = v.by.filter(|_| load > 0.0) {
                    *carried.entry(back).or_default() += load;
                    on.push((link, load));
                }
            }
            on
        };
        let mut all = vec![0.0; self.links.len()];
        for (link, load) in traders.par_iter().map(from).collect::<Vec<_>>().into_iter().flatten() {
            all[link] += load / 2.0;
        }
        all
    }

    /// The cells a link runs through, from its first place to its second.
    #[must_use]
    pub fn path(&self, link: usize, near: &Nearest) -> Vec<Cell> {
        let (a, b) = self.links[link].meet;
        let mut way = near.way(a);
        way.reverse();
        way.extend(near.way(b));
        way
    }
}

/// A place come to, at a cost, by a link from the place before.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Visit {
    pub place: usize,
    pub cost: f64,
    pub by: Option<(usize, usize)>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::haul::{HAULAGE, Terrain};
    use geoforge_core::geom::UnitVec3;
    use geoforge_core::grid::{AnyGrid, GridSpec};

    const WIDTH: usize = 144;

    fn at(x: usize) -> Cell {
        ((WIDTH / 4) * WIDTH + x) as Cell
    }

    /// An even land with a sea from 100 east and a great river along the row of [`at`] from 40 to 60.
    fn ways(grid: &AnyGrid, technology: f64) -> Ways<'_> {
        let n = grid.len();
        let sea: Vec<bool> = (0..n).map(|c| c % WIDTH >= 100).collect();
        let shore_km: Vec<f64> = (0..n).map(|c| if sea[c] { 278.0 * ((c % WIDTH - 99).min(WIDTH - c % WIDTH)) as f64 } else { 0.0 }).collect();
        let river_m3_s: Vec<f64> = (0..n).map(|c| if (at(40) as usize..=at(60) as usize).contains(&c) { 500.0 } else { 0.0 }).collect();
        Ways::new(&Terrain { grid, radius_km: 6371.0, sea: &sea, relief_m: &vec![0.0; n], river_m3_s: &river_m3_s, shore_km: &shore_km }, None, &HAULAGE, |_| technology)
    }

    fn grid() -> AnyGrid {
        GridSpec::Equirect { width: WIDTH as u32, height: WIDTH as u32 / 2 }.build().unwrap()
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-HAULAGE-001"))]
    fn water_is_cheaper_than_road_and_rail_than_carts() {
        let g = grid();
        let (medieval, industrial) = (ways(&g, 3.0), ways(&g, 4.0));
        let (road, river, sea) = (medieval.between(at(20), at(21)), medieval.between(at(50), at(51)), medieval.between(at(100), at(100) - WIDTH as Cell));
        assert!(sea < river && river < road, "{sea} {river} {road}");
        assert!(medieval.between(at(99), at(100)) > (road + sea) / 2.0, "ships must be loaded");
        assert!(industrial.between(at(20), at(21)) < 0.5 * road);
        assert!(medieval.between(at(120), at(121)).is_infinite(), "no medieval ship trades so far from land");
        assert!(industrial.between(at(120), at(121)).is_finite());
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-ROADS-001"))]
    fn trade_passes_through_what_lies_between() {
        let g = grid();
        let ways = ways(&g, 3.0);
        // Two cities, a village on the way between them, and one off it.
        let places = [at(10), at(30), at(20), (20 * WIDTH + 20) as Cell];
        let near = ways.nearest(&places);
        let web = Web::new(&g, &ways, &near, places.len(), 5000.0, |_| false);
        let traffic = web.traffic(&[0, 1], &[100.0, 100.0, 1.0, 1.0], 20_000.0);
        let through = |i: usize| web.of[i].iter().map(|&(l, _)| traffic[l]).sum::<f64>();
        assert!(through(2) > 0.0 && through(3) == 0.0, "{} {}", through(2), through(3));
        let link = web.of[0].iter().find(|l| l.1 == 2).unwrap().0;
        let path = web.path(link, &near);
        assert_eq!((path[0], *path.last().unwrap()), (at(10), at(20)));
        assert!(path.windows(2).all(|w| g.neighbors(w[0]).iter().any(|n| n == w[1])), "cell by cell");
        // Too far to go without a town on the way.
        assert!(Web::new(&g, &ways, &near, places.len(), 1000.0, |_| false).links.is_empty());
        assert!(!Web::new(&g, &ways, &near, places.len(), 1000.0, |_| true).links.is_empty());
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-ROADS-003"))]
    fn ships_sail_straight() {
        let g = grid();
        let cell = |row: usize, x: usize| (row * WIDTH + x) as Cell;
        // East over the sea, then south, cell by cell.
        let path: Vec<Cell> = (105..=125).map(|x| cell(30, x)).chain((31..=45).map(|row| cell(row, 125))).collect();
        let long = |at: &[UnitVec3]| at.windows(2).map(|w| w[0].angle_to(w[1])).sum::<f64>();
        let ends = |at: &[UnitVec3]| at[0].angle_to(*at.last().unwrap());
        let ways_of = |technology| ways(&g, technology).sailed(&path, |c| g.center(c));
        let ocean = ways_of(4.0);
        assert!(long(&ocean) < 1.001 * ends(&ocean));
        // Where ships keep to the coast they cannot cut the corner.
        assert!(long(&ways_of(3.0)) > 1.1 * ends(&ocean));
        // Nor do carts.
        let road: Vec<Cell> = (10..=30).map(|x| cell(30, x)).chain((31..=45).map(|row| cell(row, 30))).collect();
        assert_eq!(ways(&g, 4.0).sailed(&road, |c| g.center(c)), road.iter().map(|&c| g.center(c)).collect::<Vec<_>>());
    }
}
