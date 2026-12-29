//! Storm tracks, geometry, and surface weather effects (winds, pressure, rain, fronts).

use super::*;

/// The storms' effect at (`lat`, `lon`) on day `t`, on a planet `radius_km` turning at
/// `omega`.
#[must_use]
pub fn effect(storms: &[Storm], lat: f64, lon: f64, t: f64, radius_km: f64, omega: f64) -> Effect {
    let mut e = Effect::default();
    let (mut dry, mut strongest) = (1.0, 0.0);
    let hem = if lat >= 0.0 { 1.0 } else { -1.0 };
    for s in storms {
        let Some(fix) = s.at(t) else { continue };
        if fix.depth_hpa <= 0.5 {
            continue;
        }
        let (x, y) = local_km(fix, lat, lon, radius_km);
        let r = x.hypot(y).max(1.0);
        let q = r / fix.radius_km;
        if q > 3.0 {
            continue;
        }
        let gauss = (-q * q).exp();
        e.pressure_hpa -= fix.depth_hpa * gauss;
        // Gradient wind about the low, then friction and inflow.
        let (r_m, big_r) = (r * 1000.0, fix.radius_km * 1000.0);
        let dpdr = fix.depth_hpa * 100.0 * 2.0 * r_m / (big_r * big_r) * gauss;
        let f = 2.0 * omega * fix.lat.to_radians().sin().abs().max(5f64.to_radians().sin());
        let speed = 0.7 * (-f * r_m / 2.0 + ((f * r_m / 2.0).powi(2) + r_m / AIR_DENSITY * dpdr).sqrt());
        let turn = if fix.lat >= 0.0 { 1.0 } else { -1.0 };
        let (tx, ty) = (-y / r * turn, x / r * turn);
        let (inflow, along) = (20f64.to_radians().sin(), 20f64.to_radians().cos());
        let wind = [speed * (tx * along - x / r * inflow), speed * (ty * along - y / r * inflow)];
        e.wind = [e.wind[0] + wind[0], e.wind[1] + wind[1]];
        let strength = (fix.depth_hpa / 25.0).clamp(0.3, 1.4);
        let rain = match s.kind {
            StormKind::TropicalCyclone => (-(q / 1.5).powi(2)).exp() * (fix.depth_hpa / 30.0).min(1.0),
            StormKind::Low => {
                // Bearing from the centre, clockwise from poleward (mirrored in the south).
                let ys = y * hem;
                let bearing = x.atan2(ys).to_degrees().rem_euclid(360.0);
                let to_front = |b: f64, len: f64| segment_distance(x, ys, b, len * fix.radius_km);
                let (warm_front, cold_front) = (to_front(WARM_FRONT_DEG, WARM_FRONT_LENGTH), to_front(COLD_FRONT_DEG, COLD_FRONT_LENGTH));
                let warm_sector = (WARM_FRONT_DEG..COLD_FRONT_DEG).contains(&bearing) && q < 1.5;
                let behind = !warm_sector && (COLD_FRONT_DEG..360.0).contains(&bearing);
                let spread = (-(q / 1.5).powi(2)).exp() * strength;
                e.warmth += if warm_sector {
                    1.2 * spread
                } else if behind {
                    -spread
                } else {
                    -0.3 * spread
                };
                let ahead = if !(WARM_FRONT_DEG..=330.0).contains(&bearing) { (-(warm_front / 400.0).powi(2)).exp() * 0.75 } else { (-(warm_front / 150.0).powi(2)).exp() * 0.6 };
                let centre = 0.85 * (-(q / 0.6).powi(2)).exp();
                let cold = 0.85 * (-(cold_front / 200.0).powi(2)).exp();
                let sector = if warm_sector {
                    0.25
                } else if behind {
                    0.15 * gauss
                } else {
                    0.0
                };
                (centre.max(ahead).max(cold).max(sector) * strength).min(1.0)
            }
        };
        dry *= 1.0 - rain;
        let weight = speed + 20.0 * rain;
        if weight > strongest && (rain > 0.3 || speed > 12.0) {
            strongest = weight;
            e.storm = Some(s.name.clone());
            e.kind = Some(s.kind);
        }
    }
    e.rain = 1.0 - dry;
    e
}

/// East and north offsets (km) of (lat, lon) from a storm's centre.
pub(super) fn local_km(fix: Fix, lat: f64, lon: f64, radius_km: f64) -> (f64, f64) {
    let mid = (0.5 * (lat + fix.lat)).to_radians().cos();
    (wrap(lon - fix.lon).to_radians() * mid * radius_km, (lat - fix.lat).to_radians() * radius_km)
}

/// A point `dist` km from a storm's centre along `bearing` (degrees clockwise from poleward).
pub(super) fn offset(fix: Fix, bearing: f64, dist: f64, radius_km: f64) -> (f64, f64) {
    let hem = if fix.lat >= 0.0 { 1.0 } else { -1.0 };
    let (s, c) = bearing.to_radians().sin_cos();
    let lat = fix.lat + (dist * c * hem / radius_km).to_degrees();
    let lon = fix.lon + (dist * s / (radius_km * fix.lat.to_radians().cos().max(0.1))).to_degrees();
    (lat.clamp(-90.0, 90.0), wrap(lon))
}

/// Distance (km) from (x, y) to the segment from the origin along `bearing` for `len` km.
fn segment_distance(x: f64, y: f64, bearing: f64, len: f64) -> f64 {
    let (s, c) = bearing.to_radians().sin_cos();
    let along = (x * s + y * c).clamp(0.0, len);
    (x - along * s).hypot(y - along * c)
}

/// The point `dist` km from (lat, lon) along `bearing` (degrees clockwise from north).
pub(super) fn destination(lat: f64, lon: f64, bearing: f64, dist: f64, radius_km: f64) -> (f64, f64) {
    let (p1, l1, d, b) = (lat.to_radians(), lon.to_radians(), dist / radius_km, bearing.to_radians());
    let p2 = (p1.sin() * d.cos() + p1.cos() * d.sin() * b.cos()).clamp(-1.0, 1.0).asin();
    let l2 = l1 + (b.sin() * d.sin() * p1.cos()).atan2(d.cos() - p1.sin() * p2.sin());
    (p2.to_degrees(), wrap(l2.to_degrees()))
}

pub(super) fn great_circle_km(lat1: f64, lon1: f64, lat2: f64, lon2: f64, radius_km: f64) -> f64 {
    UnitVec3::from_lat_lon(lat1, lon1).angle_to(UnitVec3::from_lat_lon(lat2, lon2)) * radius_km
}

pub(super) fn wrap(lon: f64) -> f64 {
    (lon + 180.0).rem_euclid(360.0) - 180.0
}

pub(super) fn poisson(mean: f64, u: &mut impl FnMut() -> f64) -> usize {
    let (limit, mut p, mut k) = ((-mean).exp(), 1.0, 0);
    loop {
        p *= u();
        if p <= limit || k > 200 {
            return k;
        }
        k += 1;
    }
}

/// Distinct storms of `kind` passing within `reach_km` of (lat, lon) while deeper than
/// [`PASSING_HPA`].
#[must_use]
pub fn passes(storms: &[Storm], kind: StormKind, lat: f64, lon: f64, reach_km: f64, radius_km: f64) -> usize {
    storms.iter().filter(|s| s.kind == kind && s.track.iter().any(|f| f.depth_hpa > PASSING_HPA && great_circle_km(f.lat, f.lon, lat, lon, radius_km) <= reach_km)).count()
}
