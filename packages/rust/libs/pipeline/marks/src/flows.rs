//! Winds and currents, combed the way a brush goes.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_core::product::ProductId;
use geoforge_products::ProductData;
use geoforge_surface_common::easing::smoothstep;

/// The fastest each map of what flows goes, m/s.
pub const FASTEST: [(ProductId, f64); 3] = [(ProductId::WindJan, 40.0), (ProductId::WindJul, 40.0), (ProductId::OceanCurrents, 3.0)];
/// The share of the brush, from its middle, at its full strength.
const FULL: f64 = 0.35;

/// Turn what flows on the cells `under` a brush the way it went along `path`, at `speed` m/s:
/// wholly at the brush's middle, and not at all at its edge. Each cell comes with how far out it
/// lies, as a share of the brush's radius. A dab stills it.
pub fn comb(grid: &dyn Grid, data: &mut ProductData, under: &[(usize, f64)], path: &[UnitVec3], speed: f64) {
    let Some(f) = data.vector_mut() else { return };
    for &(c, away) in under {
        let here = grid.center(c as u32);
        let [east, north] = heading(here, path);
        let share = 1.0 - smoothstep(FULL, 1.0, away);
        let to = |was: f32, now: f64| (f64::from(was) * (1.0 - share) + now * speed * share) as f32;
        f.values[c] = [to(f.values[c][0], east), to(f.values[c][1], north)];
    }
}

/// Which way `path` goes where it passes nearest to `here`: eastward and northward, of length 1,
/// or of none for a path that goes nowhere.
fn heading(here: UnitVec3, path: &[UnitVec3]) -> [f64; 2] {
    let near = |w: &&[UnitVec3]| here.angle_to(w[0]) + here.angle_to(w[1]);
    let Some(step) = path.windows(2).min_by(|a, b| near(a).total_cmp(&near(b))) else { return [0.0; 2] };
    let (sin, cos) = here.to_lat_lon().lon_deg.to_radians().sin_cos();
    let (z, way) = (here.v().z, step[1].v() - step[0].v());
    let flat = (1.0 - z * z).max(0.0).sqrt();
    let east = way.y * cos - way.x * sin;
    let north = way.z * flat - z * (way.x * cos + way.y * sin);
    let long = east.hypot(north);
    if long < 1e-12 { [0.0; 2] } else { [east / long, north / long] }
}
