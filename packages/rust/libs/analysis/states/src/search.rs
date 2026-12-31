//! The cheapest ways out from many starts at once, over the cells of a world or from town to town.

use geoforge_towns::haul::Reached;
use std::collections::BinaryHeap;

/// Who reached each place first, and at what cost.
pub struct Reach {
    pub by: Vec<Option<u32>>,
    pub cost: Vec<f64>,
}

/// From `starts` (a place, whose it is, and what it has cost already) as far as `limit` over `n`
/// places. `steps` tells where one can go from a place and what it costs. A start that another
/// has reached by then is the other's.
pub fn search(n: usize, starts: impl IntoIterator<Item = (u32, u32, f64)>, limit: f64, steps: impl Fn(u32, &mut dyn FnMut(u32, f64))) -> Reach {
    let mut reach = Reach { by: vec![None; n], cost: vec![f64::INFINITY; n] };
    let mut heap = BinaryHeap::new();
    for (at, whose, cost) in starts {
        if cost <= limit && cost < reach.cost[at as usize] {
            (reach.by[at as usize], reach.cost[at as usize]) = (Some(whose), cost);
            heap.push(Reached(cost, at));
        }
    }
    while let Some(Reached(cost, at)) = heap.pop() {
        if reach.cost[at as usize] < cost {
            continue;
        }
        let whose = reach.by[at as usize];
        steps(at, &mut |to, step| {
            let next = cost + step;
            if next <= limit && next < reach.cost[to as usize] {
                (reach.by[to as usize], reach.cost[to as usize]) = (whose, next);
                heap.push(Reached(next, to));
            }
        });
    }
    reach
}
