//! Mantle plumes: columns of hot mantle rising from the core. They gather over two antipodal
//! upwellings (Earth's under Africa and the central Pacific); each lifts a swell over it and
//! leaves a hotspot track on the plate passing over it.

use geoforge_core::geom::UnitVec3;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Plumes on a world Earth's size: Earth's catalogues hold 40–50.
pub const EARTH_COUNT: f64 = 40.0;
/// How far from its upwelling's centre a plume rises, degrees (a Gaussian's width).
pub const SPREAD_DEG: f64 = 45.0;
/// The closest two plumes rise, km.
pub const MIN_APART_KM: f64 = 500.0;

fn point(rng: &mut StdRng) -> UnitVec3 {
    UnitVec3::from_lat_lon((2.0 * rng.r#gen::<f64>() - 1.0).asin().to_degrees(), 360.0 * rng.r#gen::<f64>() - 180.0)
}

/// A world's plumes, drawn from `seed` around two antipodal upwellings.
#[must_use]
pub fn draw(seed: u64, radius_km: f64) -> Vec<UnitVec3> {
    let mut rng = StdRng::seed_from_u64(seed);
    let n = (EARTH_COUNT * (radius_km / 6371.0).powi(2)).round() as usize;
    let pole = point(&mut rng);
    let mut out: Vec<UnitVec3> = Vec::new();
    for _ in 0..n * 100 {
        if out.len() >= n {
            break;
        }
        let q = point(&mut rng);
        let a = q.angle_to(pole);
        let theta = a.min(std::f64::consts::PI - a).to_degrees();
        if rng.r#gen::<f64>() < (-(theta / SPREAD_DEG).powi(2)).exp() && out.iter().all(|p| p.angle_to(q) * radius_km >= MIN_APART_KM) {
            out.push(q);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-001"))]
    fn plumes_gather_over_two_upwellings() {
        let p = draw(7, 6371.0);
        assert_eq!(p.len(), 40);
        assert!(p.iter().all(|a| p.iter().all(|b| a == b || a.angle_to(*b) * 6371.0 >= MIN_APART_KM)));
        assert_eq!(draw(7, 6371.0), p);
        // Spread evenly, a third of the plumes would lie within 50° of any axis; here most
        // gather within 50° of one axis's two ends.
        let near = |axis: UnitVec3| p.iter().filter(|q| q.angle_to(axis).min(std::f64::consts::PI - q.angle_to(axis)) < 50f64.to_radians()).count();
        let best = p.iter().map(|&a| near(a)).max().unwrap_or(0);
        assert!(best as f64 > 0.55 * p.len() as f64, "{best} of {}", p.len());
    }
}
