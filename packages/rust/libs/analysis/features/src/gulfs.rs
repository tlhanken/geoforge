//! Gulfs and bays: water with land most of the way round.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{EquirectGrid, Grid};
use rayon::prelude::*;

/// Ways looked from each place, and how far apart, radians, the looks along each are.
const WAYS: usize = 24;
const STEP: f64 = 0.012;
/// Water is looked over at places this far apart, radians.
const APART: f64 = 0.015;

/// Water of `ocean` from where land closes at least `closed` of the horizon within `reach` radians.
pub fn within(grid: &dyn Grid, sea: &[bool], ocean: &[bool], closed: f64, reach: f64) -> Result<Vec<bool>, geoforge_core::Error> {
    let wide = 2 * (std::f64::consts::PI / APART.max(grid.spacing_rad())).round() as u32;
    let coarse = EquirectGrid::new(wide, wide / 2)?;
    let shut: Vec<bool> = coarse.cells().into_par_iter().map(|c| is_shut(grid, sea, coarse.center(c), closed, reach)).collect();
    Ok(grid.cells().into_par_iter().map(|c| ocean[c as usize] && shut[coarse.locate(grid.center(c)) as usize]).collect())
}

fn is_shut(grid: &dyn Grid, sea: &[bool], from: UnitVec3, closed: f64, reach: f64) -> bool {
    let is_land = |p: UnitVec3| !sea[grid.locate(p) as usize];
    if is_land(from) {
        return false;
    }
    let open = (0..WAYS).filter(|&w| (1..=(reach / STEP) as usize).all(|i| !is_land(from.travel(360.0 * w as f64 / WAYS as f64, i as f64 * STEP))));
    (open.count() as f64) <= (1.0 - closed) * WAYS as f64
}
