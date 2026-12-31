//! Averaging a field over a distance, at a cost that does not grow with the grid's resolution.

use geoforge_core::LatLon;
use geoforge_core::grid::{Cell, EquirectGrid, Grid};
use rayon::prelude::*;

/// How fine, against the reach, a blur's grid need be: below this many cells per reach a
/// coarser grid does the passes.
const CELLS_PER_REACH: f64 = 2.0;
/// The fewest cells worth handing to another processor.
const CELLS_AT_ONCE: usize = 4096;

/// A blur over about a reach on one grid: `(reach / spacing)²` passes of neighbour averaging
/// (each cell and its neighbours alike). Where the grid's spacing is under half the reach, the
/// passes run on a latitude–longitude grid that coarse (area-weighted means of the cells in
/// each), and each cell reads it back bilinearly. Set up once, applied to any number of fields.
pub struct Blur<'a> {
    grid: &'a dyn Grid,
    passes: usize,
    coarse: Option<Coarse>,
}

struct Coarse {
    grid: EquirectGrid,
    /// Each cell's coarse cell.
    bin: Vec<Cell>,
    /// Each coarse cell's blurred area: the weights every field's blurred sums divide by.
    weight: Vec<f64>,
    /// Each cell's bilinear read: its north-west coarse corner (column, row) and the fractions
    /// of the way east and south.
    read: Vec<(u32, u32, f32, f32)>,
}

impl<'a> Blur<'a> {
    /// A blur over `reach_km` on `grid`, a world of `radius_km`.
    #[must_use]
    pub fn new(grid: &'a dyn Grid, reach_km: f64, radius_km: f64) -> Self {
        let passes_on = |g: &dyn Grid| (reach_km / (g.spacing_rad() * radius_km)).powi(2).ceil() as usize;
        let own = Self { grid, passes: passes_on(grid), coarse: None };
        if grid.spacing_rad() * radius_km * CELLS_PER_REACH >= reach_km {
            return own;
        }
        let width = ((std::f64::consts::TAU * radius_km * CELLS_PER_REACH / reach_km).round() as u32).max(8) & !1;
        let Ok(coarse) = EquirectGrid::new(width, width / 2) else { return own };
        let bin: Vec<Cell> = grid.cells().map(|c| coarse.locate(grid.center(c))).collect();
        let mut area = vec![0.0; coarse.len()];
        for (c, &k) in bin.iter().enumerate() {
            area[k as usize] += grid.area_sr(c as Cell);
        }
        let passes = passes_on(&coarse);
        let weight = run(&coarse, area, passes);
        let read = grid.cells().map(|c| corner(&coarse, grid.center(c).to_lat_lon())).collect();
        Self { grid, passes, coarse: Some(Coarse { grid: coarse, bin, weight, read }) }
    }

    /// `values` (one per cell of the grid) blurred.
    #[must_use]
    pub fn apply(&self, values: &[f64]) -> Vec<f64> {
        let Some(k) = &self.coarse else { return run(self.grid, values.to_vec(), self.passes) };
        // Means of the cells in each coarse cell, blurred as weighted sums so empty ones stay out.
        let mut sum = vec![0.0; k.grid.len()];
        for (c, &b) in k.bin.iter().enumerate() {
            sum[b as usize] += self.grid.area_sr(c as Cell) * values[c];
        }
        let sum = run(&k.grid, sum, self.passes);
        let mean: Vec<f64> = sum.iter().zip(&k.weight).map(|(s, w)| if *w > 0.0 { s / w } else { 0.0 }).collect();
        let (w, h) = (k.grid.width(), k.grid.height());
        let at = |x: u32, y: u32| mean[k.grid.cell(x, y) as usize];
        k.read
            .par_iter()
            .map(|&(x0, y0, tx, ty)| {
                let (x1, y1) = ((x0 + 1) % w, (y0 + 1).min(h - 1));
                let (tx, ty) = (f64::from(tx), f64::from(ty));
                let top = at(x0, y0) * (1.0 - tx) + at(x1, y0) * tx;
                let bottom = at(x0, y1) * (1.0 - tx) + at(x1, y1) * tx;
                top * (1.0 - ty) + bottom * ty
            })
            .collect()
    }
}

/// `values` blurred over `reach_km` on `grid`, a world of `radius_km` (see [`Blur`]).
#[must_use]
pub fn blur_km(grid: &dyn Grid, values: &[f64], reach_km: f64, radius_km: f64) -> Vec<f64> {
    Blur::new(grid, reach_km, radius_km).apply(values)
}

fn run(grid: &dyn Grid, mut v: Vec<f64>, n: usize) -> Vec<f64> {
    let mut next = vec![0.0; v.len()];
    for _ in 0..n {
        next.par_iter_mut().with_min_len(CELLS_AT_ONCE).enumerate().for_each(|(c, x)| {
            let nbs = grid.neighbors(c as Cell);
            *x = (v[c] + nbs.iter().map(|nb| v[nb as usize]).sum::<f64>()) / (1.0 + nbs.len() as f64);
        });
        std::mem::swap(&mut v, &mut next);
    }
    v
}

/// Where a point reads the coarse grid bilinearly: the north-west corner of the four cell
/// centres around it (wrapping in longitude, held at the polar rows) and how far east and
/// south of it the point lies.
fn corner(coarse: &EquirectGrid, ll: LatLon) -> (u32, u32, f32, f32) {
    let fx = (ll.lon_deg + 180.0) / coarse.lon_res_deg() - 0.5;
    let fy = ((90.0 - ll.lat_deg) / coarse.lat_res_deg() - 0.5).clamp(0.0, f64::from(coarse.height() - 1));
    let (x0, y0) = (fx.floor(), fy.floor());
    ((x0 as i64).rem_euclid(i64::from(coarse.width())) as u32, y0 as u32, (fx - x0) as f32, (fy - y0) as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-COMMON-BLUR-001"))]
    fn blurs_alike_at_any_resolution() {
        // A 1000 m step at the prime meridian, blurred over 300 km: on a grid fine enough to
        // need the coarse passes and on one that runs them itself, the profiles agree, keep the
        // mean and soften the step over a few hundred km.
        let step = |g: &EquirectGrid| -> Vec<f64> { g.cells().map(|c| if g.center(c).to_lat_lon().lon_deg.rem_euclid(360.0) < 180.0 { 1000.0 } else { 0.0 }).collect() };
        let at = |g: &EquirectGrid, v: &[f64], lon: f64| v[g.locate_lat_lon(0.1, lon) as usize];
        let (fine, own) = (EquirectGrid::new(1024, 512).unwrap(), EquirectGrid::new(256, 128).unwrap());
        let (a, b) = (blur_km(&fine, &step(&fine), 300.0, 6371.0), blur_km(&own, &step(&own), 300.0, 6371.0));
        for lon in [-4.0, -1.5, 0.0, 1.5, 4.0] {
            assert!((at(&fine, &a, lon) - at(&own, &b, lon)).abs() < 80.0, "{lon}°: {:.0} fine, {:.0} own", at(&fine, &a, lon), at(&own, &b, lon));
        }
        assert!(at(&fine, &a, 1.0) > 600.0 && at(&fine, &a, -1.0) < 400.0 && at(&fine, &a, 8.0) > 990.0);
        let mean = |g: &EquirectGrid, v: &[f64]| g.cells().map(|c| v[c as usize] * g.area_sr(c)).sum::<f64>() / (4.0 * std::f64::consts::PI);
        assert!((mean(&fine, &a) - 500.0).abs() < 5.0);
    }
}
