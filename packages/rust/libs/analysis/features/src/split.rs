//! Ground or water split at its narrows, as a map's reader sees seas and continents.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_surface_common::heap::MinItem;
use std::collections::BinaryHeap;

/// How far each cell of `inside` is from the nearest outside it, radians; zero outside.
///
/// The nearest is handed on from cell to cell, so the way is straight and not along the grid.
pub fn depth(grid: &dyn Grid, inside: &[bool]) -> Vec<f64> {
    let mut far = vec![f64::INFINITY; inside.len()];
    let at: Vec<UnitVec3> = grid.cells().map(|c| grid.center(c)).collect();
    let mut heap = BinaryHeap::new();
    for c in grid.cells().filter(|&c| !inside[c as usize]) {
        far[c as usize] = 0.0;
        if grid.neighbors(c).iter().any(|n| inside[n as usize]) {
            heap.push(MinItem(0.0, (c, c)));
        }
    }
    while let Some(MinItem(d, (cell, from))) = heap.pop() {
        if d > far[cell as usize] {
            continue;
        }
        for n in grid.neighbors(cell).iter() {
            let to = at[n as usize].angle_to(at[from as usize]);
            if to < far[n as usize] {
                far[n as usize] = to;
                heap.push(MinItem(to, (n, from)));
            }
        }
    }
    far
}

/// The parts of `inside` by the cell each is deepest at: basins of `depth`, two of them one where
/// the way between is at least `narrow` of the lesser's own greatest depth, or that is under `least`.
pub fn split(grid: &dyn Grid, inside: &[bool], depth: &[f64], narrow: f64, least: f64) -> Vec<Option<Cell>> {
    let mut order: Vec<Cell> = grid.cells().filter(|&c| inside[c as usize]).collect();
    order.sort_by(|a, b| depth[*b as usize].total_cmp(&depth[*a as usize]).then(a.cmp(b)));
    // Each part is known by its deepest cell; `into` leads from it to the part it has joined.
    let mut into: Vec<Cell> = grid.cells().collect();
    let mut part: Vec<Option<Cell>> = vec![None; inside.len()];
    let deep = |c: Cell| depth[c as usize];
    for c in order {
        let mut about: Vec<Cell> = grid.neighbors(c).iter().filter_map(|n| part[n as usize]).map(|p| last(&mut into, p)).collect();
        about.sort_by(|a, b| deep(*b).total_cmp(&deep(*a)).then(a.cmp(b)));
        about.dedup();
        let Some((&greatest, lesser)) = about.split_first() else {
            part[c as usize] = Some(c);
            continue;
        };
        part[c as usize] = Some(greatest);
        for &p in lesser {
            if deep(c) >= narrow * deep(p) || deep(p) < least {
                into[p as usize] = greatest;
            }
        }
    }
    part.into_iter().map(|p| p.map(|p| last(&mut into, p))).collect()
}

/// Where `into` leads from `p` in the end.
fn last(into: &mut [Cell], mut p: Cell) -> Cell {
    while into[p as usize] != p {
        into[p as usize] = into[into[p as usize] as usize];
        p = into[p as usize];
    }
    p
}
