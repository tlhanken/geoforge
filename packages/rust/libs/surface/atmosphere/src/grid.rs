//! The atmosphere's own coarse latitude–longitude grid, and the world's surface on it.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;

/// A regular latitude–longitude grid for the atmosphere.
#[derive(Debug, Clone, Copy)]
pub struct AtmoGrid {
    pub w: usize,
    pub h: usize,
    pub res: f64,
}

impl AtmoGrid {
    #[must_use]
    pub fn new(res_deg: f64) -> Self {
        let res = 180.0 / (180.0 / res_deg.clamp(0.25, 5.0)).round();
        Self { w: (360.0 / res).round() as usize, h: (180.0 / res).round() as usize, res }
    }
    #[must_use]
    pub fn len(&self) -> usize {
        self.w * self.h
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    #[must_use]
    pub fn lat(&self, y: usize) -> f64 {
        90.0 - (y as f64 + 0.5) * self.res
    }
    #[must_use]
    pub fn lon(&self, x: usize) -> f64 {
        -180.0 + (x as f64 + 0.5) * self.res
    }
    #[must_use]
    pub fn index(&self, lat: f64, lon: f64) -> usize {
        let y = (((90.0 - lat) / self.res).floor().max(0.0) as usize).min(self.h - 1);
        let x = (((lon + 180.0) / self.res).floor().rem_euclid(self.w as f64) as usize).min(self.w - 1);
        y * self.w + x
    }
    /// Bilinear sample with longitude wrap and latitude clamp.
    #[must_use]
    pub fn sample(&self, f: &[f64], lat: f64, lon: f64) -> f64 {
        let fy = ((90.0 - lat) / self.res - 0.5).clamp(0.0, (self.h - 1) as f64);
        let fx = (lon + 180.0) / self.res - 0.5;
        let (y0, ty) = (fy.floor() as usize, fy.fract());
        let y1 = (y0 + 1).min(self.h - 1);
        let x0f = fx.floor();
        let tx = fx - x0f;
        let x0 = (x0f as i64).rem_euclid(self.w as i64) as usize;
        let x1 = (x0 + 1) % self.w;
        let a = f[y0 * self.w + x0] * (1.0 - tx) + f[y0 * self.w + x1] * tx;
        let b = f[y1 * self.w + x0] * (1.0 - tx) + f[y1 * self.w + x1] * tx;
        a * (1.0 - ty) + b * ty
    }
    /// A smooth blur of about the spread of a box blur of `radius` cells: three box blurs,
    /// close to a Gaussian, so the field's slopes have no straight edges.
    #[must_use]
    pub fn smooth(&self, f: &[f64], radius: usize) -> Vec<f64> {
        // Three boxes of radius r spread as far as one of radius R when r(r + 1) = R(R + 1)/3.
        let r = ((((radius * (radius + 1)) as f64 / 3.0 + 0.25).sqrt() - 0.5).round() as usize).max(1);
        self.blur(&self.blur(&self.blur(f, r), r), r)
    }
    /// Separable box blur, radius in cells (longitude radius widened toward the poles).
    #[must_use]
    pub fn blur(&self, f: &[f64], radius: usize) -> Vec<f64> {
        let (w, h) = (self.w, self.h);
        let mut tmp = vec![0.0; f.len()];
        for (y, (row, out)) in f.chunks_exact(w).zip(tmp.chunks_exact_mut(w)).enumerate() {
            let c = self.lat(y).to_radians().cos().max(0.05);
            let r = ((radius as f64 / c).round() as usize).min(w / 2);
            let n = (2 * r + 1) as f64;
            // A window sliding round the row: each cell's sum is the last one's with a cell
            // taken on ahead and one let go behind.
            let mut sum: f64 = (0..=2 * r).map(|dx| row[(w + dx - r) % w]).sum();
            for (x, out) in out.iter_mut().enumerate() {
                *out = sum / n;
                sum += row[(x + r + 1) % w] - row[(x + w - r) % w];
            }
        }
        // The same down the columns, a whole row at a time.
        let mut out = vec![0.0; f.len()];
        let mut sum = vec![0.0; w];
        let (mut from, mut to) = (0, 0);
        for (y, out) in out.chunks_exact_mut(w).enumerate() {
            let (lo, hi) = (y.saturating_sub(radius), (y + radius).min(h - 1));
            while to <= hi {
                sum.iter_mut().zip(&tmp[to * w..]).for_each(|(s, v)| *s += v);
                to += 1;
            }
            while from < lo {
                sum.iter_mut().zip(&tmp[from * w..]).for_each(|(s, v)| *s -= v);
                from += 1;
            }
            out.iter_mut().zip(&sum).for_each(|(o, s)| *o = s / (to - from) as f64);
        }
        out
    }
}

/// Sea: below datum on a world with surface water. A dry world has none.
#[must_use]
pub fn is_sea(wet: bool, elevation_m: f64) -> bool {
    wet && elevation_m < 0.0
}

/// Height of what the air sits on: sea level over the sea, the ground elsewhere, m.
#[must_use]
pub fn ground_m(wet: bool, elevation_m: f64) -> f64 {
    if is_sea(wet, elevation_m) { 0.0 } else { elevation_m }
}

/// The world's surface on the atmosphere grid.
pub struct Atmo {
    pub g: AtmoGrid,
    /// Surface water exists, so cells below datum are sea.
    pub wet: bool,
    /// Land fraction per atmosphere cell.
    pub land: Vec<f64>,
    /// Mean height of what the air sits on (see [`ground_m`]), m.
    pub elev: Vec<f64>,
}

impl Atmo {
    /// How far west each cell's land runs to the sea (0 over the sea), km: the land a westerly
    /// has crossed.
    #[must_use]
    pub fn land_west_km(&self, radius_km: f64) -> Vec<f64> {
        let g = &self.g;
        let step = g.res.to_radians() * radius_km;
        let mut out = vec![0.0; g.len()];
        for y in 0..g.h {
            let dx = step * g.lat(y).to_radians().cos().max(0.05);
            let land = |x: usize| self.land[y * g.w + x % g.w] >= 0.5;
            let Some(start) = (0..g.w).find(|&x| !land(x)) else {
                out[y * g.w..(y + 1) * g.w].fill(1e9);
                continue;
            };
            let mut run = 0.0;
            for k in 1..=g.w {
                let x = (start + k) % g.w;
                run = if land(x) { run + dx } else { 0.0 };
                out[y * g.w + x] = run;
            }
        }
        out
    }

    /// Aggregate a world-grid elevation onto an atmosphere grid.
    #[must_use]
    pub fn from_world(grid: &dyn Grid, elev: &[f32], res_deg: f64, wet: bool) -> Self {
        let g = AtmoGrid::new(res_deg);
        let mut sum_e = vec![0.0; g.len()];
        let mut sum_l = vec![0.0; g.len()];
        let mut sum_a = vec![0.0; g.len()];
        for c in grid.cells() {
            let ll = grid.center(c).to_lat_lon();
            let i = g.index(ll.lat_deg, ll.lon_deg);
            let a = grid.area_sr(c);
            let e = f64::from(elev[c as usize]);
            sum_e[i] += ground_m(wet, e) * a;
            sum_l[i] += if is_sea(wet, e) { 0.0 } else { a };
            sum_a[i] += a;
        }
        let mut land = vec![0.0; g.len()];
        let mut elev_c = vec![0.0; g.len()];
        for i in 0..g.len() {
            if sum_a[i] > 0.0 {
                land[i] = sum_l[i] / sum_a[i];
                elev_c[i] = sum_e[i] / sum_a[i];
            } else {
                let (x, y) = (i % g.w, i / g.w);
                let c = grid.locate(UnitVec3::from_lat_lon(g.lat(y), g.lon(x)));
                let e = f64::from(elev[c as usize]);
                land[i] = if is_sea(wet, e) { 0.0 } else { 1.0 };
                elev_c[i] = ground_m(wet, e);
            }
        }
        Self { g, wet, land, elev: elev_c }
    }

    /// Area-weighted mean of a world-grid vector field on the atmosphere grid.
    #[must_use]
    pub fn vectors_from_world(&self, grid: &dyn Grid, v: &[[f32; 2]], scale: f64) -> Vec<(f64, f64)> {
        let g = &self.g;
        let mut su = vec![0.0; g.len()];
        let mut sv = vec![0.0; g.len()];
        let mut sa = vec![0.0; g.len()];
        for c in grid.cells() {
            let ll = grid.center(c).to_lat_lon();
            let i = g.index(ll.lat_deg, ll.lon_deg);
            let a = grid.area_sr(c);
            su[i] += f64::from(v[c as usize][0]) * a;
            sv[i] += f64::from(v[c as usize][1]) * a;
            sa[i] += a;
        }
        (0..g.len())
            .map(|i| {
                if sa[i] > 0.0 {
                    (su[i] / sa[i] / scale, sv[i] / sa[i] / scale)
                } else {
                    let (x, y) = (i % g.w, i / g.w);
                    let c = grid.locate(UnitVec3::from_lat_lon(g.lat(y), g.lon(x))) as usize;
                    (f64::from(v[c][0]) / scale, f64::from(v[c][1]) / scale)
                }
            })
            .collect()
    }

    /// Area-weighted mean of a world-grid scalar over sea cells only (0 where no sea).
    #[must_use]
    pub fn sea_mean_from_world(&self, grid: &dyn Grid, f: &[f32], elev: &[f32]) -> Vec<f64> {
        let g = &self.g;
        let mut s = vec![0.0; g.len()];
        let mut a = vec![0.0; g.len()];
        for c in grid.cells() {
            if !is_sea(self.wet, f64::from(elev[c as usize])) {
                continue;
            }
            let ll = grid.center(c).to_lat_lon();
            let i = g.index(ll.lat_deg, ll.lon_deg);
            let w = grid.area_sr(c);
            s[i] += f64::from(f[c as usize]) * w;
            a[i] += w;
        }
        s.iter().zip(&a).map(|(s, a)| if *a > 0.0 { s / a } else { 0.0 }).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The mean of the cells within reach, taken cell by cell.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-FLOW-004"))]
    fn blur_is_the_mean_around_each_cell() {
        let g = AtmoGrid::new(5.0);
        let f: Vec<f64> = (0..g.len()).map(|i| ((i * 7919) % 101) as f64).collect();
        for radius in [0, 1, 4, 50] {
            let along = |x: usize, y: usize| -> f64 {
                let r = ((radius as f64 / g.lat(y).to_radians().cos().max(0.05)).round() as usize).min(g.w / 2);
                (0..=2 * r).map(|k| f[y * g.w + (x + g.w + k - r) % g.w]).sum::<f64>() / (2 * r + 1) as f64
            };
            let blurred = g.blur(&f, radius);
            for (y, x) in (0..g.h).flat_map(|y| (0..g.w).step_by(7).map(move |x| (y, x))) {
                let (from, to) = (y.saturating_sub(radius), (y + radius).min(g.h - 1));
                let mean = (from..=to).map(|y| along(x, y)).sum::<f64>() / (to - from + 1) as f64;
                assert!((blurred[y * g.w + x] - mean).abs() < 1e-9, "reach {radius} at {y}, {x}: {} and {mean}", blurred[y * g.w + x]);
            }
        }
    }
}
