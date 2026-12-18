//! Plate motion as rigid rotation about Euler poles.
//!
//! v1 gave each plate one velocity (direction + speed) at its seed. Here each plate gets the
//! Euler pole that reproduces exactly that velocity at the seed point, so v1's motions carry
//! over, but velocity now varies correctly across the plate as a rotation on a sphere.

use std::collections::BTreeMap;

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::shapes::Partition;
use geoforge_products::surface::{BoundaryKind, BoundarySegment, CrustType, Plate};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// v1's random motion draw: per plate, a direction (degrees counter-clockwise from east) and
/// a speed in cm/yr, uniformly distributed.
#[must_use]
pub fn v1_random_motion(n: usize, seed: u64, min_cm_yr: f64, max_cm_yr: f64) -> Vec<(f64, f64)> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| {
            let dir = rng.gen_range(0.0..360.0);
            let speed = rng.gen_range(min_cm_yr..=max_cm_yr);
            (dir, speed)
        })
        .collect()
}

/// The Euler pole and rate (deg/Myr) whose rotation moves point `p` at `speed_cm_yr` in
/// direction `dir_deg` (counter-clockwise from east).
#[must_use]
pub fn euler_pole_for(p: UnitVec3, dir_deg: f64, speed_cm_yr: f64, radius_km: f64) -> (UnitVec3, f64) {
    let d = dir_deg.to_radians();
    let v = p.east() * d.cos() + p.north() * d.sin();
    let axis = p.v().cross(v).normalized().unwrap_or(UnitVec3::NORTH);
    // 1 cm/yr = 10 km/Myr.
    let rate_rad_per_myr = speed_cm_yr * 10.0 / radius_km;
    (axis, rate_rad_per_myr.to_degrees())
}

/// A plate's speed with no slab, cm/yr, and what each share of its edge sinking as a slab
/// adds: slabs drive plates (Forsyth & Uyeda 1975). Fitted on Earth's plates over 5 million
/// km² (PB2002 in the hotspot frame HS3-NUVEL1A, r = 0.74): the Pacific, with 29% of its edge
/// sinking, moves 10.5 cm/yr; Eurasia, Africa and Antarctica, with almost none, 1.5–2.
pub const SLAB_FREE_CM_YR: f64 = 1.4;
pub const SLAB_PULL_CM_YR: f64 = 27.0;

/// `plates` with each plate's speed set by its slabs: [`SLAB_FREE_CM_YR`] plus
/// [`SLAB_PULL_CM_YR`] for the share of its edge (by length) where its ocean floor sinks
/// under its neighbour, times the square of the world's tectonic `vigour` (Earth 1), at most
/// `max_cm_yr`; each keeps its pole, so its direction. At a convergent edge the side with
/// less continental ground near it sinks; continent against continent, neither: the buoyant
/// crust resists as much as any slab still hanging there pulls (Earth's plates over 5
/// million km², on PB2002's own classes, fit r = 0.72 so and 0.70 with half the edge's pull
/// to each side; India–Asia closes at ~4 cm/yr, Arabia–Eurasia at ~2).
#[must_use]
pub fn pulled_by_slabs(plates: &Partition<Plate>, segments: &[BoundarySegment], crust: &[CrustType], (vigour, max_cm_yr): (f64, f64), radius_km: f64) -> Partition<Plate> {
    let owner = &plates.owner.values;
    let mut edge: BTreeMap<u64, f64> = BTreeMap::new();
    let mut slab: BTreeMap<u64, f64> = BTreeMap::new();
    for s in segments {
        *edge.entry(s.a.0).or_default() += s.length_km;
        *edge.entry(s.b.0).or_default() += s.length_km;
        if s.kind != BoundaryKind::Convergent {
            continue;
        }
        let ocean = |k: Key| {
            let side: Vec<Cell> = s.cells.iter().copied().filter(|&c| u64::from(owner[c as usize]) == k.0).collect();
            side.iter().filter(|&&c| crust[c as usize] == CrustType::Oceanic).count() as f64 / side.len().max(1) as f64
        };
        let (a, b) = (ocean(s.a), ocean(s.b));
        if a.max(b) >= 0.5 {
            *slab.entry(if a >= b { s.a.0 } else { s.b.0 }).or_default() += s.length_km;
        }
    }
    let mut out = plates.clone();
    for (key, plate) in &mut out.table.rows {
        let share = slab.get(&key.0).copied().unwrap_or(0.0) / edge.get(&key.0).copied().unwrap_or(0.0).max(f64::MIN_POSITIVE);
        let speed = ((SLAB_FREE_CM_YR + SLAB_PULL_CM_YR * share) * vigour * vigour).min(max_cm_yr);
        let now = plate.velocity_km_per_myr(plate.seed_point, radius_km).norm() / 10.0;
        if now > 0.0 {
            plate.rate_deg_per_myr *= speed / now;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_products::surface::Plate;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-004"))]
    fn slabs_set_plate_speeds() {
        // Ocean floor west of the meridian moves east at 5 cm/yr into a continent east of it,
        // moving west at 5: the western plate sinks along their whole edge, the eastern drags
        // none down.
        use geoforge_core::grid::{EquirectGrid, Grid};
        use geoforge_core::shapes::{Field, Table};
        let g = EquirectGrid::new(180, 90).unwrap();
        let west = |c: Cell| g.center(c).to_lat_lon().lon_deg < 0.0 && g.center(c).to_lat_lon().lon_deg > -90.0;
        let owner: Vec<u32> = g.cells().map(|c| if west(c) { 1 } else { 2 }).collect();
        let crust: Vec<CrustType> = owner.iter().map(|&o| if o == 1 { CrustType::Oceanic } else { CrustType::Continental }).collect();
        let plate = |lon: f64, dir: f64| {
            let p = UnitVec3::from_lat_lon(0.0, lon);
            let (axis, rate) = euler_pole_for(p, dir, 5.0, 6371.0);
            Plate { name: String::new(), euler_pole: axis, rate_deg_per_myr: rate, seed_point: p }
        };
        let mut table = Table::new();
        table.insert(Key(1), plate(-45.0, 0.0));
        table.insert(Key(2), plate(135.0, 180.0));
        let plates = Partition { owner: Field::from_values(g.spec(), owner), table };
        let segments = crate::boundaries::analyze(&g, &plates, 6371.0, &crate::boundaries::BoundaryParams::default());
        let pulled = pulled_by_slabs(&plates, &segments, &crust, (1.0, 10.0), 6371.0);
        let speed = |k: u64| {
            let p = &pulled.table.rows[&Key(k)];
            p.velocity_km_per_myr(p.seed_point, 6371.0).norm() / 10.0
        };
        assert!((speed(2) - SLAB_FREE_CM_YR).abs() < 1e-6, "the continent drags no slab: {:.2} cm/yr", speed(2));
        assert!(speed(1) > SLAB_FREE_CM_YR + 2.0, "the sinking plate is pulled: {:.2} cm/yr", speed(1));
        let dir = |p: &Plate| p.velocity_km_per_myr(p.seed_point, 6371.0).dot(p.seed_point.east());
        assert!(dir(&pulled.table.rows[&Key(1)]) > 0.0 && dir(&pulled.table.rows[&Key(2)]) < 0.0, "directions kept");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-005"))]
    fn colliding_continents_drag_no_slab() {
        // Two continents meeting along the meridian, each moving into the other at 5 cm/yr.
        use geoforge_core::grid::{EquirectGrid, Grid};
        use geoforge_core::shapes::{Field, Table};
        let g = EquirectGrid::new(180, 90).unwrap();
        let owner: Vec<u32> = g.cells().map(|c| if (-90.0..0.0).contains(&g.center(c).to_lat_lon().lon_deg) { 1 } else { 2 }).collect();
        let plate = |lon: f64, dir: f64| {
            let p = UnitVec3::from_lat_lon(0.0, lon);
            let (axis, rate) = euler_pole_for(p, dir, 5.0, 6371.0);
            Plate { name: String::new(), euler_pole: axis, rate_deg_per_myr: rate, seed_point: p }
        };
        let mut table = Table::new();
        table.insert(Key(1), plate(-45.0, 0.0));
        table.insert(Key(2), plate(135.0, 180.0));
        let plates = Partition { owner: Field::from_values(g.spec(), owner), table };
        let segments = crate::boundaries::analyze(&g, &plates, 6371.0, &crate::boundaries::BoundaryParams::default());
        let collided = pulled_by_slabs(&plates, &segments, &vec![CrustType::Continental; g.len()], (1.0, 10.0), 6371.0);
        for k in [1, 2] {
            let p = &collided.table.rows[&Key(k)];
            let speed = p.velocity_km_per_myr(p.seed_point, 6371.0).norm() / 10.0;
            assert!((speed - SLAB_FREE_CM_YR).abs() < 1e-6, "plate {k} at {speed:.2} cm/yr");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-PLATES-001"))]
    fn pole_reproduces_seed_velocity() {
        let p = UnitVec3::from_lat_lon(20.0, 40.0);
        let (axis, rate) = euler_pole_for(p, 30.0, 5.0, 6371.0);
        let plate = Plate { name: "t".into(), euler_pole: axis, rate_deg_per_myr: rate, seed_point: p };
        let v = plate.velocity_km_per_myr(p, 6371.0);
        let speed_cm_yr = v.norm() / 10.0;
        assert!((speed_cm_yr - 5.0).abs() < 1e-9);
        let east = v.dot(p.east());
        let north = v.dot(p.north());
        assert!((north.atan2(east).to_degrees() - 30.0).abs() < 1e-9);
        // Earth-like magnitude: 5 cm/yr is about 0.45°/Myr.
        assert!((rate - 0.45).abs() < 0.01, "{rate}");
    }
}
