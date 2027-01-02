//! What it costs to haul a load: over land, down a great river, along a coast. Everything is
//! told in kilometres of level road, so a day by cart is about 30 of them wherever it is.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_passes::divide::{Between, Walls};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

/// Relief that makes a road twice as long, m.
const HILLS_M: f64 = 400.0;
/// Cells of a sea way looked at past the last in sight.
const HEADLAND: usize = 12;
/// A river that carries boats, m³/s.
pub const BOATS_M3_S: f64 = 100.0;
/// Loading a ship or a boat and unloading it, km of road each.
const LOADING_KM: f64 = 15.0;

/// The cost of a kilometre at one step of technology, in kilometres of a medieval level road.
/// Diocletian's price edict has 1 by sea, 5 by river and 28 or more by cart.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Haulage {
    pub road: f64,
    pub river: f64,
    pub sea: f64,
    /// How far from land ships trade, km.
    pub offshore_km: f64,
}

/// Each whole step's costs: carriers, carts and coasters, the same a little better, railways and
/// steam, lorries, and nothing to speak of.
pub const HAULAGE: [Haulage; 6] = [
    Haulage { road: 2.0, river: 0.6, sea: 0.5, offshore_km: 50.0 },
    Haulage { road: 1.1, river: 0.65, sea: 0.1, offshore_km: 200.0 },
    Haulage { road: 1.0, river: 0.6, sea: 0.08, offshore_km: 400.0 },
    Haulage { road: 0.25, river: 0.15, sea: 0.02, offshore_km: 20_000.0 },
    Haulage { road: 0.12, river: 0.1, sea: 0.01, offshore_km: 20_000.0 },
    Haulage { road: 0.03, river: 0.03, sea: 0.01, offshore_km: 20_000.0 },
];

/// The ground loads are hauled over.
pub struct Ways<'a> {
    grid: &'a dyn Grid,
    radius_km: f64,
    /// A kilometre's cost on each cell; endless where nothing goes.
    cost: Vec<f32>,
    /// Cells gone over by water.
    afloat: Vec<bool>,
    /// Sea that ships keep to.
    open: Vec<bool>,
    walls: Option<Walls<'a>>,
}

/// What a [`Ways`] is made from, by cell.
pub struct Terrain<'a, 'g> {
    pub grid: &'g dyn Grid,
    pub radius_km: f64,
    pub sea: &'a [bool],
    pub relief_m: &'a [f32],
    pub river_m3_s: &'a [f64],
    pub shore_km: &'a [f64],
}

impl<'a> Ways<'a> {
    /// The ways over `t`, where `walls` stand, for people at `technology` on each cell.
    #[must_use]
    pub fn new(t: &Terrain<'_, 'a>, walls: Option<Walls<'a>>, haulage: &[Haulage; 6], technology: impl Fn(usize) -> f64 + Sync) -> Self {
        let (cost, afloat) = (0..t.grid.len())
            .into_par_iter()
            .map(|c| {
                let h = &haulage[(technology(c).round().clamp(1.0, 6.0) - 1.0) as usize];
                let by_road = h.road * (1.0 + f64::from(t.relief_m[c]) / HILLS_M);
                let boats = t.river_m3_s[c] >= BOATS_M3_S && h.river < by_road;
                let cost = if t.sea[c] {
                    if t.shore_km[c] <= h.offshore_km { h.sea } else { f64::INFINITY }
                } else if boats {
                    h.river
                } else {
                    by_road
                };
                (cost as f32, t.sea[c] || boats)
            })
            .unzip();
        let open = t.sea.iter().zip(&cost).map(|(&sea, cost): (_, &f32)| sea && cost.is_finite()).collect();
        Self { grid: t.grid, radius_km: t.radius_km, cost, afloat, open, walls }
    }

    /// The cost of going between two neighbours.
    #[must_use]
    pub fn between(&self, a: Cell, b: Cell) -> f64 {
        let (i, j) = (a as usize, b as usize);
        let km = self.grid.center(a).angle_to(self.grid.center(b)) * self.radius_km;
        km * f64::from(self.cost[i] + self.cost[j]) / 2.0 + if self.afloat[i] == self.afloat[j] { 0.0 } else { LOADING_KM } + self.walls.as_ref().map_or(0.0, |w| w.toll_km(a, b))
    }

    /// Whether `path` goes over a mountain pass.
    #[must_use]
    pub fn over_a_pass(&self, path: &[Cell]) -> bool {
        self.walls.as_ref().is_some_and(|walls| path.windows(2).any(|w| walls.between(w[0], w[1]) == Between::Pass))
    }

    /// The places along `path`, each cell's at its `spot`, ships sailing straight wherever the water lets them rather than from
    /// cell to neighbouring cell.
    #[must_use]
    pub fn sailed(&self, path: &[Cell], spot: impl Fn(Cell) -> UnitVec3) -> Vec<UnitVec3> {
        let at: Vec<UnitVec3> = path.iter().map(|&c| spot(c)).collect();
        // The places a straight course from one to another of the path passes, two a cell, if all
        // of them are open water.
        let course = |a: usize, b: usize| -> Option<Vec<UnitVec3>> {
            let steps = 2 * (b - a);
            let on = |k: usize| (at[a].v() * (1.0 - k as f64 / steps as f64) + at[b].v() * (k as f64 / steps as f64)).normalized();
            (1..=steps).map(|k| on(k).filter(|&p| self.open[self.grid.locate(p) as usize])).collect()
        };
        let (mut out, mut here) = (vec![at[0]], 0);
        while here + 1 < path.len() {
            // As far as can be seen; a headland may hide a stretch and not what lies past it.
            let mut best = (here + 1, vec![at[here + 1]]);
            let mut hidden = 0;
            for ahead in here + 2..path.len() {
                match course(here, ahead) {
                    Some(way) => (best, hidden) = ((ahead, way), 0),
                    None => hidden += 1,
                }
                if hidden > HEADLAND {
                    break;
                }
            }
            here = best.0;
            out.extend(best.1);
        }
        out
    }

    /// Every cell within `reach` of `from`, with its cost, nearest first.
    #[must_use]
    pub fn within(&self, from: Cell, reach: f64) -> Vec<(Cell, f64)> {
        let mut best = HashMap::from([(from, 0.0)]);
        let mut heap = BinaryHeap::from([Reached(0.0, from)]);
        let mut out = Vec::new();
        while let Some(Reached(d, c)) = heap.pop() {
            if best[&c] < d {
                continue;
            }
            out.push((c, d));
            for n in self.grid.neighbors(c).iter() {
                let next = d + self.between(c, n);
                if next <= reach && best.get(&n).is_none_or(|&b| next < b) {
                    best.insert(n, next);
                    heap.push(Reached(next, n));
                }
            }
        }
        out
    }

    /// The nearest of `places` to every cell that can be reached.
    #[must_use]
    pub fn nearest(&self, places: &[Cell]) -> Nearest {
        let n = self.grid.len();
        let mut near = Nearest { place: vec![None; n], cost: vec![f64::INFINITY; n], back: (0..n as Cell).collect() };
        let mut heap = BinaryHeap::new();
        for (i, &c) in places.iter().enumerate() {
            near.place[c as usize] = Some(i as u32);
            near.cost[c as usize] = 0.0;
            heap.push(Reached(0.0, c));
        }
        while let Some(Reached(d, c)) = heap.pop() {
            if near.cost[c as usize] < d {
                continue;
            }
            for n in self.grid.neighbors(c).iter() {
                let next = d + self.between(c, n);
                if next < near.cost[n as usize] {
                    near.cost[n as usize] = next;
                    near.place[n as usize] = near.place[c as usize];
                    near.back[n as usize] = c;
                    heap.push(Reached(next, n));
                }
            }
        }
        near
    }
}

/// Each cell's nearest place, the cost of getting there, and the next cell on the way.
pub struct Nearest {
    pub place: Vec<Option<u32>>,
    pub cost: Vec<f64>,
    pub back: Vec<Cell>,
}

impl Nearest {
    /// The way from `c` to its place, both ends in it.
    #[must_use]
    pub fn way(&self, c: Cell) -> Vec<Cell> {
        let mut out = vec![c];
        let mut at = c;
        while self.back[at as usize] != at {
            at = self.back[at as usize];
            out.push(at);
        }
        out
    }
}

/// A place reached at a cost: the least first out of a heap, ties by place.
pub struct Reached(pub f64, pub u32);
impl PartialEq for Reached {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Reached {}
impl PartialOrd for Reached {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Reached {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then_with(|| o.1.cmp(&self.1))
    }
}
