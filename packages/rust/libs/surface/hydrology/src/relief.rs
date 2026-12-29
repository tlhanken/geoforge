//! The relief map: how many metres lie between the valley floors and the peaks within
//! [`WITHIN_KM`] of each place, which a heightmap of kilometres to a cell cannot show. A high
//! plateau and a range may stand equally high; their relief tells them apart.
//!
//! Land is rough at every scale alike: the heights within 20 km spread as those over 60, 120
//! or 500 km do, less by the ratio of the distances to a power near a half. So the relief
//! inside a cell is read from how the heights around it differ, whoever made them. Against
//! the relief inside Earth's cells (ETOPO1, 1.8 km) that alone tells 69% of its variance, and
//! the kind of ground, its age and its rock add nothing to it. Two things do: ice, which cuts
//! cold land deeper, and an ice sheet, which buries what is under it.

use geoforge_core::grid::{Cell, Grid};
use geoforge_surface_common::easing::smoothstep;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// How far across the ground whose highest and lowest points the relief lies between, km.
pub const WITHIN_KM: f64 = 20.0;
/// How far across the heights the law was measured over were taken, km.
const MEASURED_OVER_KM: f64 = 60.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ReliefParams {
    /// Relief for each metre the heights within 60 km spread (their standard deviation).
    pub gain: f64,
    /// The power of the distance the spread of heights grows with.
    pub roughness: f64,
    /// Spread the flattest ground has below what the heightmap tells, m.
    pub least_m: f64,
    /// How many times the relief is where frost and glaciers cut the land.
    pub frost: f64,
    /// The share of its relief land under an ice sheet shows.
    pub ice_sheet: f64,
}

impl Default for ReliefParams {
    fn default() -> Self {
        Self { gain: 2.7, roughness: 0.49, least_m: 5.0, frost: 1.5, ice_sheet: 0.45 }
    }
}

/// A place's year: its mean temperature and its warmest month's, °C.
#[derive(Debug, Clone, Copy)]
pub struct Warmth {
    pub mean: f64,
    pub warmest: f64,
}

/// The relief of every cell, m, from `heights` on a world of `radius_km`; land is weighed with
/// land and sea floor with sea floor where the world is `wet`. `warmth` is a cell's year on a
/// world whose water can freeze on its land.
#[must_use]
pub fn relief(grid: &dyn Grid, radius_km: f64, heights: &[f32], wet: bool, warmth: Option<&(dyn Fn(usize) -> Warmth + Sync)>, p: &ReliefParams) -> Vec<f32> {
    let apart_km = (grid.spacing_rad() * radius_km).max(WITHIN_KM);
    let over = (3.0 * apart_km / MEASURED_OVER_KM).powf(-p.roughness);
    let sea = |i: usize| wet && heights[i] < 0.0;
    (0..heights.len())
        .into_par_iter()
        .map(|i| {
            let alike: Vec<f64> = around(grid, i as Cell, apart_km / radius_km).map(|c| c as usize).filter(|&c| sea(c) == sea(i)).map(|c| f64::from(heights[c])).collect();
            let ice = warmth.filter(|_| !sea(i)).map_or(1.0, |w| worked_by_ice(w(i), p));
            (p.gain * over * (spread(&alike) + p.least_m) * ice) as f32
        })
        .collect()
}

/// The cells at `c` and `angle` radians from it to each of its eight sides, wherever on the
/// globe it lies.
fn around(grid: &dyn Grid, c: Cell, angle: f64) -> impl Iterator<Item = Cell> {
    let at = grid.center(c);
    let sides = (-1..=1).flat_map(|n| (-1..=1).map(move |e| (f64::from(e), f64::from(n))));
    sides.map(move |(e, n)| (at.v() + (at.east() * e + at.north() * n) * angle).normalized().map_or(c, |p| grid.locate(p)))
}

/// Standard deviation of `v`, which is not empty.
fn spread(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt()
}

/// How many times the relief is for the ice of a place's year: more where frost and glaciers
/// work, and little on a sheet that never melts.
fn worked_by_ice(w: Warmth, p: &ReliefParams) -> f64 {
    let sheet = 1.0 - smoothstep(-6.0, 2.0, w.warmest);
    let frost = (1.0 - smoothstep(-5.0, 15.0, w.mean)) * (1.0 - sheet);
    p.frost.powf(frost) * p.ice_sheet.powf(sheet)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::EquirectGrid;

    fn map(width: u32, height: impl Fn(f64, f64) -> f64) -> (EquirectGrid, Vec<f32>) {
        let g = EquirectGrid::new(width, width / 2).unwrap();
        let h = g.cells().map(|c| g.center(c).to_lat_lon()).map(|p| height(p.lat_deg, p.lon_deg) as f32).collect();
        (g, h)
    }

    fn of(g: &EquirectGrid, h: &[f32]) -> Vec<f32> {
        relief(g, 6371.0, h, true, None, &ReliefParams::default())
    }

    /// Ridges and valleys, four to a cell of the coarsest map used, about 4500 m.
    fn range(lat: f64, lon: f64) -> f64 {
        4500.0 + 900.0 * (lat * 2.1).sin() * (lon * 1.7).cos()
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-001"))]
    fn a_plateau_is_not_a_range() {
        let (g, h) = map(1024, |lat, lon| if lon < 0.0 { 4500.0 } else { range(lat, lon) });
        let r = of(&g, &h);
        let at = |lat, lon| r[g.locate(geoforge_core::UnitVec3::from_lat_lon(lat, lon)) as usize];
        assert!(at(30.0, -60.0) < 30.0, "plateau {:.0} m", at(30.0, -60.0));
        assert!(at(30.0, 60.0) > 500.0, "range {:.0} m", at(30.0, 60.0));
    }

    /// Noise whose spread grows as the root of the distance reads alike on maps of any size.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-002"))]
    fn the_map_s_size_does_not_change_it() {
        let rough = |lat: f64, lon: f64| -> f64 { 1500.0 + (0..9).map(|k| f64::from(1 << k)).map(|f| 400.0 / f.sqrt() * (lat * f * 0.35 + f).sin() * (lon * f * 0.35 + 2.0 * f).cos()).sum::<f64>() };
        let middle = |width: u32| {
            let (g, h) = map(width, rough);
            let r = of(&g, &h);
            let mut low: Vec<f32> = g.cells().filter(|&c| g.center(c).to_lat_lon().lat_deg.abs() < 50.0).map(|c| r[c as usize]).collect();
            low.sort_by(f32::total_cmp);
            low[low.len() / 2]
        };
        let (coarse, fine) = (middle(512), middle(2048));
        assert!((0.7..1.4).contains(&(coarse / fine)), "{coarse:.0} m at 512 wide, {fine:.0} m at 2048");
    }

    /// The same slope reads the same at the pole as at the equator, and a coast's cliff down
    /// to the sea floor is neither the land's relief nor the sea's.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-003"))]
    fn poles_and_coasts_are_like_other_places() {
        let g = EquirectGrid::new(512, 256).unwrap();
        // Heights rising along the x axis of the globe: as steep at the poles as at 90°E.
        let h: Vec<f32> = g.cells().map(|c| (3000.0 + 20_000.0 * g.center(c).v().x) as f32).collect();
        let r = relief(&g, 6371.0, &h, false, None, &ReliefParams::default());
        let at = |lat, lon| f64::from(r[g.locate(geoforge_core::UnitVec3::from_lat_lon(lat, lon)) as usize]);
        assert!((at(89.0, 10.0) / at(0.0, 90.0) - 1.0).abs() < 0.25, "pole {:.0} m, equator {:.0} m", at(89.0, 10.0), at(0.0, 90.0));

        let (g, h) = map(512, |_, lon| if lon < 0.0 { -4000.0 } else { 50.0 });
        assert!(of(&g, &h).iter().all(|&r| r < 30.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-004"))]
    fn ice_cuts_and_buries() {
        let (g, h) = map(256, range);
        let mean = |mean: f64, warmest: f64| {
            let year = move |_: usize| Warmth { mean, warmest };
            let r = relief(&g, 6371.0, &h, true, Some(&year), &ReliefParams::default());
            r.iter().map(|&x| f64::from(x)).sum::<f64>() / r.len() as f64
        };
        let (mild, cold, buried) = (mean(20.0, 28.0), mean(-5.0, 12.0), mean(-30.0, -12.0));
        assert!(cold > 1.4 * mild, "cold {cold:.0} m, mild {mild:.0} m");
        assert!(buried < 0.5 * mild, "under the ice {buried:.0} m, mild {mild:.0} m");
    }
}
