//! Mantle plumes: columns of hot mantle rising from the core. They gather over two antipodal
//! upwellings (Earth's under Africa and the central Pacific); each lifts a swell over it and
//! leaves a hotspot track on the plate passing over it. A supercontinent insulates the mantle
//! beneath it and subduction rings it, so one upwelling rises under the largest continent
//! (Anderson 1982; Zhong et al. 2007: Africa sits where Pangea's heart was), the other at its
//! antipode.

use geoforge_core::geom::UnitVec3;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Plumes on a world Earth's size: Earth's catalogues hold 40–50.
pub const EARTH_COUNT: f64 = 40.0;
/// How far from the largest continent's middle its upwelling rises, degrees (drawn up to).
pub const UNDER_CONTINENT_DEG: f64 = 15.0;
/// How far from its upwelling's centre a plume rises, degrees (a Gaussian's width).
pub const SPREAD_DEG: f64 = 45.0;
/// The closest two plumes rise, km.
pub const MIN_APART_KM: f64 = 500.0;

/// The point `angle` (radians) from `a` along the great circle toward `b`.
fn toward(a: UnitVec3, b: UnitVec3, angle: f64) -> UnitVec3 {
    let whole = a.angle_to(b);
    if whole < 1e-9 {
        return a;
    }
    let t = angle.min(whole) / whole;
    (a.v() * ((1.0 - t) * whole).sin() + b.v() * (t * whole).sin()).normalized().unwrap_or(a)
}

fn point(rng: &mut StdRng) -> UnitVec3 {
    UnitVec3::from_lat_lon((2.0 * rng.r#gen::<f64>() - 1.0).asin().to_degrees(), 360.0 * rng.r#gen::<f64>() - 180.0)
}

/// A world's mantle: two antipodal upwellings and the plumes rising round them.
pub struct Mantle {
    /// One upwelling's centre; the other's is its antipode.
    pub upwelling: UnitVec3,
    pub plumes: Vec<UnitVec3>,
}

/// A world's mantle, drawn from `seed`: one upwelling within [`UNDER_CONTINENT_DEG`] of the
/// largest continent's middle (`continent`), or anywhere on a world without one.
#[must_use]
pub fn draw(seed: u64, radius_km: f64, continent: Option<UnitVec3>) -> Mantle {
    let mut rng = StdRng::seed_from_u64(seed);
    let n = (EARTH_COUNT * (radius_km / 6371.0).powi(2)).round() as usize;
    let anywhere = point(&mut rng);
    let pole = continent.map_or(anywhere, |c| toward(c, anywhere, rng.gen_range(0.0..UNDER_CONTINENT_DEG.to_radians())));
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
    Mantle { upwelling: pole, plumes: out }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-001"))]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-004"))]
    fn plumes_gather_over_two_upwellings() {
        let m = draw(7, 6371.0, None);
        let p = &m.plumes;
        assert_eq!(p.len(), 40);
        assert!(p.iter().all(|a| p.iter().all(|b| a == b || a.angle_to(*b) * 6371.0 >= MIN_APART_KM)));
        assert_eq!(&draw(7, 6371.0, None).plumes, p);
        // Spread evenly, a third of the plumes would lie within 50° of an axis's two ends;
        // here most gather within 50° of the upwellings'.
        let a = |q: &UnitVec3| q.angle_to(m.upwelling).min(std::f64::consts::PI - q.angle_to(m.upwelling));
        let near = p.iter().filter(|q| a(q) < 50f64.to_radians()).count();
        assert!(near as f64 > 0.55 * p.len() as f64, "{near} of {}", p.len());
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-005"))]
    fn an_upwelling_rises_under_the_largest_continent() {
        let middle = UnitVec3::from_lat_lon(30.0, 60.0);
        for seed in 0..20 {
            let m = draw(seed, 6371.0, Some(middle));
            assert!(m.upwelling.angle_to(middle).to_degrees() <= UNDER_CONTINENT_DEG + 1e-6);
            assert_eq!(m.upwelling, draw(seed, 6371.0, Some(middle)).upwelling);
        }
    }
}
