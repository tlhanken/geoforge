//! Warm water that leaves an ocean's western tropics through gaps in the land.
//!
//! The trades pile a wide ocean's warm water up in its west. Where low-latitude straits lead out of
//! that pool, it runs down through them into the next ocean, and there on poleward along the eastern
//! shore, as raised water does along a coast: the Indonesian Throughflow, and the Leeuwin Current
//! down Western Australia. The warm layer is deep all along the way, so winds that would upwell
//! cold water there bring up warm.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use geoforge_atmosphere::{Atmo, AtmoGrid};
use geoforge_surface_common::easing::smoothstep;

use crate::circulation::Basins;

/// Narrowest ocean whose trades pile up a pool, km (Earth's Pacific alone is wide enough).
const POOL_OCEAN_KM: f64 = 11_000.0;
/// The pool: this near the ocean's western shore, km, and the equator, degrees.
const POOL_KM: f64 = 2500.0;
const POOL_DEG: f64 = 8.0;
/// Latitudes the straits lie within, degrees; poleward of them the water keeps to an eastern shore.
const STRAITS_DEG: f64 = 13.0;
/// How far off that shore it runs, km, and the furthest it goes poleward, degrees.
const SHORE_KM: f64 = 700.0;
const POLEWARD_DEG: f64 = 36.0;
/// How far it runs from the pool before it has begun to mix away, and before it is gone, km.
const KEEPS_KM: f64 = 1000.0;
const GONE_KM: f64 = 7000.0;
/// Speed at its fullest, m/s.
const SPEED_M_S: f64 = 0.2;

/// The eight cells round `i`, with how many cells east and north of it each lies.
fn around(g: &AtmoGrid, i: usize) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
    let (x, y) = ((i % g.w) as i64, (i / g.w) as i64);
    (-1..=1).flat_map(move |north| (-1..=1).map(move |east| (east, north))).filter(move |&(east, north)| (east, north) != (0, 0) && (0..g.h as i64).contains(&(y - north))).map(move |(east, north)| {
        let n = (y - north) as usize * g.w + (x + east).rem_euclid(g.w as i64) as usize;
        (n, east as f64, north as f64)
    })
}

/// What reaches each cell of the sea from the pools.
pub(crate) struct Passages {
    /// How much of the pool's deep warm layer is left (0–1).
    pub warm: Vec<f64>,
    /// The current it makes, m/s, east and north.
    pub flow: Vec<(f64, f64)>,
}

impl Passages {
    pub(crate) fn of(a: &Atmo, b: &Basins, radius_km: f64) -> Self {
        let g = &a.g;
        let width = |i: usize| b.west_km[i] + b.east_km[i];
        let sea = |i: usize| a.land[i] < 0.5 && !b.open_row[i / g.w];
        let lat = |i: usize| g.lat(i / g.w);
        let pool = |i: usize| sea(i) && lat(i).abs() <= POOL_DEG && width(i) >= POOL_OCEAN_KM && b.west_km[i] <= POOL_KM;
        let reaches = |i: usize| sea(i) && (lat(i).abs() <= STRAITS_DEG || (lat(i).abs() <= POLEWARD_DEG && b.east_km[i] <= SHORE_KM));
        let cell_km = g.res.to_radians() * radius_km;
        // Kilometres from the nearest pool by sea, and how many cells east of it that has come: water
        // leaves an ocean's western side westward, and to the east its own currents rule.
        let mut gone_east = vec![0.0; g.len()];
        let mut far = vec![f64::INFINITY; g.len()];
        let mut next: BinaryHeap<Reverse<(u64, usize)>> = (0..g.len()).filter(|&i| pool(i)).map(|i| Reverse((0, i))).collect();
        next.iter().for_each(|&Reverse((_, i))| far[i] = 0.0);
        while let Some(Reverse((_, i))) = next.pop() {
            let cos = lat(i).to_radians().cos();
            for (n, east, north) in around(g, i) {
                let to = far[i] + cell_km * (east * cos).hypot(north);
                if reaches(n) && gone_east[i] + east <= 0.0 && to < far[n] {
                    (far[n], gone_east[n]) = (to, gone_east[i] + east);
                    next.push(Reverse((to.to_bits(), n)));
                }
            }
        }
        let warm: Vec<f64> = far.iter().map(|&d| if d > 0.0 { 1.0 - smoothstep(KEEPS_KM, GONE_KM, d) } else { 0.0 }).collect();
        // Down the way it came, through narrow seas and along eastern shores.
        let run = |i: usize| {
            if warm[i] <= 0.0 {
                return (0.0, 0.0);
            }
            let cos = lat(i).to_radians().cos();
            let (u, v) = around(g, i).filter(|&(n, ..)| far[n].is_finite()).fold((0.0, 0.0), |(u, v), (n, east, north)| {
                let rise = (far[n] - far[i]) / (east * cos).hypot(north);
                (u + rise * east * cos, v + rise * north)
            });
            let along = SPEED_M_S * warm[i] * (-b.east_km[i].min(b.west_km[i]) / (0.5 * SHORE_KM)).exp() / u.hypot(v).max(1e-9);
            (along * u, along * v)
        };
        let flow = (0..g.len()).map(run).collect();
        Self { warm, flow }
    }
}
