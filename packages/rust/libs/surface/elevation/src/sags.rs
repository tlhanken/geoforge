//! Sags that sediment has filled: up to the country round them, whether that is dry land or a
//! shallow sea's floor.

use crate::SAG_FLOOR_M;
use geoforge_core::grid::{Cell, Grid};
use std::collections::BTreeSet;

/// The deepest shelf sediment builds a sag up to, m: its floor has a shelf's depth where a sag opens on
/// deeper water.
const SHELF_M: f64 = -130.0;

/// Fill the `sunk` cells of `heights` (m over the sea) to the level of the ground round each sag,
/// the nearest of it counting most, and no higher than [`SAG_FLOOR_M`]. Ground already higher keeps its height.
pub(crate) fn fill(grid: &dyn Grid, heights: &mut [f32], sunk: &[bool]) {
    let mut seen = vec![false; sunk.len()];
    for start in (0..sunk.len() as Cell).filter(|&c| sunk[c as usize]) {
        let (sag, rim) = around(grid, sunk, start, &mut seen);
        let rim: Vec<_> = rim.into_iter().map(|c| (grid.center(c), f64::from(heights[c as usize]).clamp(SHELF_M, f64::from(SAG_FLOOR_M)))).collect();
        for c in sag {
            let p = grid.center(c);
            let (sum, weight) = rim.iter().map(|(q, m)| (m, p.angle_to(*q).powi(-2))).fold((0.0, 0.0), |(s, w), (m, k)| (s + m * k, w + k));
            // A sag that is the whole of the land there is has nothing round it to fill to but its rivers' plain.
            let floor = if weight > 0.0 { (sum / weight) as f32 } else { SAG_FLOOR_M };
            heights[c as usize] = heights[c as usize].max(floor);
        }
    }
}

/// The sag `start` lies in, unless it has been `seen`, and the cells round it.
fn around(grid: &dyn Grid, sunk: &[bool], start: Cell, seen: &mut [bool]) -> (Vec<Cell>, BTreeSet<Cell>) {
    let (mut sag, mut rim) = (Vec::new(), BTreeSet::new());
    let mut open = vec![start];
    while let Some(c) = open.pop() {
        if !sunk[c as usize] {
            rim.insert(c);
        } else if !std::mem::replace(&mut seen[c as usize], true) {
            sag.push(c);
            open.extend(grid.neighbors(c).iter());
        }
    }
    (sag, rim)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-026"))]
    fn sags_fill_to_the_country_round_them() {
        // Land west of the middle at 300 m, a shallow sea at -80 m east of it; one sag in each and one across the coast.
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let at = |c: Cell| grid.center(c).to_lat_lon();
        let country = |c: Cell| if at(c).lon_deg < 0.0 { 300.0_f32 } else { -80.0 };
        let near = |c: Cell, lon: f64| (at(c).lon_deg - lon).abs() < 8.0 && at(c).lat_deg.abs() < 8.0;
        let sunk: Vec<bool> = grid.cells().map(|c| [-60.0, 0.0, 60.0].iter().any(|&l| near(c, l))).collect();
        let mut e: Vec<f32> = grid.cells().map(|c| if sunk[c as usize] { -900.0 } else { country(c) }).collect();
        fill(&grid, &mut e, &sunk);
        for c in grid.cells() {
            let z = e[c as usize];
            match () {
                () if !sunk[c as usize] => assert_eq!(z, country(c), "ground round a sag keeps its height"),
                () if near(c, -60.0) => assert!((z - SAG_FLOOR_M).abs() < 0.01, "a sag in dry land is filled above the sea: {z} m"),
                () if near(c, 60.0) => assert!((z + 80.0).abs() < 0.01, "one in a shallow sea is filled to its floor: {z} m"),
                () => assert!((-80.0..=SAG_FLOOR_M).contains(&z), "one across the coast lies between: {z} m"),
            }
        }
    }
}
