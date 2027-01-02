//! Where the ways up from two valleys meet: the divides of high ground, and the lowest ways over them.

use geoforge_core::grid::{Cell, Grid};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

/// Ground is high from this relief, m.
const HIGH_M: f32 = 400.0;
/// How far below a cell's mean height its valley floor lies, of its relief: the middle one on Earth.
const FLOOR: f32 = 0.45;
/// A metre of climbing in kilometres of the way.
const CLIMB_KM: f64 = 0.05;
/// Ways that climb less than this from the higher of their valleys cross nothing worth the name, m.
const CLIMB_M: f32 = 200.0;
/// Where a way round by low ground is no longer than this many times the way over, and this, km, nobody
/// needs to cross.
const ROUND: f64 = 2.0;
const ROUND_KM: f64 = 60.0;

/// The ground of a world as far as crossing it goes.
#[derive(Clone, Copy)]
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub elevation: &'a [f32],
    pub relief: &'a [f32],
}

impl Ground<'_> {
    fn land(&self, c: Cell) -> bool {
        self.elevation[c as usize] >= 0.0
    }

    fn high(&self, c: Cell) -> bool {
        self.land(c) && self.relief[c as usize] >= HIGH_M
    }

    /// The height of a cell's valley floors, m.
    fn floor(&self, c: Cell) -> f32 {
        self.elevation[c as usize] - FLOOR * self.relief[c as usize]
    }

    /// The kilometres between two cells.
    #[must_use]
    pub fn km(&self, a: Cell, b: Cell) -> f64 {
        self.grid.center(a).angle_to(self.grid.center(b)) * self.radius_km
    }

    fn cost(&self, a: Cell, b: Cell) -> f64 {
        self.km(a, b) + CLIMB_KM * f64::from((self.floor(a) - self.floor(b)).abs())
    }
}

/// A way over a divide.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Crossing {
    /// Its top, and the valley at the foot of each side.
    pub top: Cell,
    pub feet: [Cell; 2],
    /// How far its top is above the higher foot, m.
    pub climb_m: f32,
    cost: f64,
}

/// From which valley each cell of high ground is come to.
pub struct Divides {
    from: Vec<Option<Cell>>,
    cost: Vec<f64>,
}

/// The least first, ties by cell; costs in whole millionths, which have an order.
type Queue = BinaryHeap<(Reverse<i64>, Reverse<Cell>)>;

fn next(cost: f64, c: Cell) -> (Reverse<i64>, Reverse<Cell>) {
    (Reverse((cost * 1e6).round() as i64), Reverse(c))
}

impl Divides {
    #[must_use]
    pub fn of(g: &Ground) -> Self {
        let n = g.grid.len();
        let mut out = Self { from: vec![None; n], cost: vec![f64::INFINITY; n] };
        let foot = |c: &Cell| g.land(*c) && !g.high(*c) && g.grid.neighbors(*c).iter().any(|n| g.high(n));
        let mut heap = Queue::new();
        for c in g.grid.cells().filter(foot) {
            (out.from[c as usize], out.cost[c as usize]) = (Some(c), 0.0);
            heap.push(next(0.0, c));
        }
        while let Some((was, Reverse(c))) = heap.pop() {
            let cost = out.cost[c as usize];
            if next(cost, c).0 != was {
                continue;
            }
            for b in g.grid.neighbors(c).iter().filter(|&b| g.high(b)) {
                let there = cost + g.cost(c, b);
                if there < out.cost[b as usize] {
                    (out.from[b as usize], out.cost[b as usize]) = (out.from[c as usize], there);
                    heap.push(next(there, b));
                }
            }
        }
        out
    }

    /// The way over between two neighbours, if they lie on two sides of a divide.
    #[must_use]
    pub fn crossing(&self, g: &Ground, a: Cell, b: Cell) -> Option<Crossing> {
        let feet = [self.from[a as usize]?, self.from[b as usize]?];
        let top = if g.floor(a) >= g.floor(b) { a } else { b };
        let climb_m = g.floor(top) - g.floor(feet[0]).max(g.floor(feet[1]));
        (feet[0] != feet[1] && climb_m >= CLIMB_M).then(|| Crossing { top, feet, climb_m, cost: self.cost[a as usize] + self.cost[b as usize] + g.cost(a, b) })
    }

    /// The best ways over, `apart_km` or more from one another, where no way round is near: the easiest first.
    #[must_use]
    pub fn passes(&self, g: &Ground, apart_km: f64) -> Vec<Crossing> {
        let beside = |a: Cell| g.grid.neighbors(a).iter().filter(|&b| b > a).filter_map(|b| self.crossing(g, a, b)).collect::<Vec<_>>();
        let mut all: Vec<Crossing> = (0..g.grid.len() as Cell).into_par_iter().flat_map_iter(beside).collect();
        all.sort_by(|a, b| a.cost.total_cmp(&b.cost).then(a.top.cmp(&b.top)));
        let mut out: Vec<Crossing> = Vec::new();
        let mut taken: Vec<bool> = vec![false; g.grid.len()];
        let mut round: HashMap<Cell, (f64, HashMap<Cell, f64>)> = HashMap::new();
        for x in all {
            if taken[x.top as usize] {
                continue;
            }
            let most = ROUND * x.cost + ROUND_KM;
            let known = round.entry(x.feet[0]).or_default();
            if known.0 < most {
                *known = (most, within(g, x.feet[0], most, |c| g.land(c) && !g.high(c)));
            }
            if known.1.get(&x.feet[1]).is_none_or(|&way| way > most) {
                about(g, x.top, apart_km).for_each(|c| taken[c as usize] = true);
                out.push(x);
            }
        }
        out
    }
}

/// Each cell within `most` of `from` over the cells that are `open`, by what the way costs.
fn within(g: &Ground, from: Cell, most: f64, open: impl Fn(Cell) -> bool) -> HashMap<Cell, f64> {
    let mut best = HashMap::from([(from, 0.0)]);
    let mut heap = Queue::from([next(0.0, from)]);
    while let Some((was, Reverse(c))) = heap.pop() {
        let cost = best[&c];
        if next(cost, c).0 != was {
            continue;
        }
        for b in g.grid.neighbors(c).iter().filter(|&b| open(b)) {
            let there = cost + g.cost(c, b);
            if there <= most && best.get(&b).is_none_or(|&known| there < known) {
                best.insert(b, there);
                heap.push(next(there, b));
            }
        }
    }
    best
}

/// The cells less than `km` from `c`.
fn about(g: &Ground, c: Cell, km: f64) -> impl Iterator<Item = Cell> {
    let mut out = vec![c];
    let mut seen = std::collections::HashSet::from([c]);
    let mut i = 0;
    while i < out.len() {
        out.extend(g.grid.neighbors(out[i]).iter().filter(|&b| g.km(c, b) < km && seen.insert(b)));
        i += 1;
    }
    out.into_iter()
}

/// How far along a divide from a pass it is closed, km.
const SHUT_KM: f64 = 80.0;
/// What it costs to go over where it is closed, in kilometres of level road: further than anyone goes
/// round for a load, yet no valley is out of reach of all others.
const CLOSED_KM: f64 = 200.0;

/// What lies between two neighbouring cells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Between {
    /// Open country.
    Nothing,
    /// A pass.
    Pass,
    /// High ground that is closed.
    Wall,
}

/// The divides with their passes: where high ground may be crossed, and where it is closed.
pub struct Walls<'a> {
    ground: Ground<'a>,
    divides: Divides,
    /// Cells near a pass, where the divides are closed, and those at one.
    shut: Vec<bool>,
    gate: Vec<bool>,
}

impl<'a> Walls<'a> {
    /// Those of `ground` with `passes` at these cells.
    #[must_use]
    pub fn of(ground: Ground<'a>, passes: impl IntoIterator<Item = Cell>) -> Self {
        let n = ground.grid.len();
        let (mut shut, mut gate) = (vec![false; n], vec![false; n]);
        for top in passes {
            about(&ground, top, SHUT_KM).for_each(|c| shut[c as usize] = true);
            gate[top as usize] = true;
            ground.grid.neighbors(top).iter().for_each(|c| gate[c as usize] = true);
        }
        Self { divides: Divides::of(&ground), ground, shut, gate }
    }

    #[must_use]
    pub fn between(&self, a: Cell, b: Cell) -> Between {
        let (i, j) = (a as usize, b as usize);
        if !(self.shut[i] && self.shut[j]) || self.divides.from[i] == self.divides.from[j] || self.divides.crossing(&self.ground, a, b).is_none() {
            Between::Nothing
        } else if self.gate[i] && self.gate[j] {
            Between::Pass
        } else {
            Between::Wall
        }
    }

    /// What going from a cell to its neighbour costs more for a wall between them, km of level road.
    #[must_use]
    pub fn toll_km(&self, a: Cell, b: Cell) -> f64 {
        if self.between(a, b) == Between::Wall { CLOSED_KM } else { 0.0 }
    }
}
