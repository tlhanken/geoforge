//! Crust type and age, and the inferred tectonic timeline.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Event, EventKind, Place, Table, Timeline};
use geoforge_products::surface::{BoundaryKind, BoundarySegment, CrustType};
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

/// How crust type is generated when it is not authored.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum CrustMode {
    /// v1's rule: plates in the smallest `continental_percentile` by area are continental.
    PlateSize { continental_percentile: f64 },
    /// Continental crust covers about `target_fraction` of the surface, assembled from whole
    /// plates (never the largest; mid-sized plates preferred) until the target is reached.
    /// Earth: ~40% continental crust, ~29% land.
    TargetFraction { target_fraction: f64 },
    /// Continents ride inside plates, as on Earth: most plates carry a continent covering
    /// part of their area, with ocean floor between it and the plate's edges (passive
    /// margins); the largest plate, the smallest, and others until they cover about
    /// `oceanic_area_share` of the surface are purely oceanic (Earth's Pacific, Nazca, Cocos,
    /// Philippine Sea and Caribbean plates cover about a quarter). Continental crust totals
    /// about `target_fraction` of the surface, so a continent fills only part of its plate.
    Embedded { target_fraction: f64, oceanic_area_share: f64 },
}

impl Default for CrustMode {
    fn default() -> Self {
        CrustMode::Embedded { target_fraction: 0.40, oceanic_area_share: 0.3 }
    }
}

/// A continent whose plate's ridges lie at least this far (a share of the plate's radius)
/// off its middle keeps to the far side; nearer, its ridges surround it (Africa's) and it
/// sits anywhere.
const RIDGE_OFF_MIN: f64 = 0.1;

/// How far a continent's bearing strays from straight away from its ridges, degrees.
const AWAY_SPREAD_DEG: f64 = 30.0;

/// A continent's edge wanders by this share of its plate's radius, in noise from this many
/// cycles per radian (~1600 km) through so many octaves (to ~50 km): as ragged as Earth's,
/// whose ground above −2 km lies 34% within 300 km of its edge (peninsulas, gulfs and
/// inland seas; a rounder blob holds 30%).
const EDGE_WANDER: f64 = 0.5;
const EDGE_CYCLES_PER_RAD: f64 = 4.0;
const EDGE_OCTAVES: u32 = 6;

/// Where each plate's ridges lie: the middle of its cells along divergent boundaries.
#[must_use]
pub fn ridges(grid: &dyn Grid, owner: &[u32], segments: &[BoundarySegment]) -> BTreeMap<u32, UnitVec3> {
    let mut at: BTreeMap<u32, Vec<UnitVec3>> = BTreeMap::new();
    for s in segments.iter().filter(|s| s.kind == BoundaryKind::Divergent) {
        for &c in &s.cells {
            at.entry(owner[c as usize]).or_default().push(grid.center(c));
        }
    }
    at.into_iter().filter_map(|(k, pts)| UnitVec3::centroid(pts).map(|p| (k, p))).collect()
}

/// Crust type per cell for a plate partition; `ridges` (see [`ridges`]) say which side of its
/// plate each continent keeps away from.
#[must_use]
pub fn assign(grid: &dyn Grid, owner: &[u32], mode: CrustMode, seed: Seed, radius_km: f64, ridges: &BTreeMap<u32, UnitVec3>) -> Vec<CrustType> {
    match mode {
        CrustMode::PlateSize { .. } | CrustMode::TargetFraction { .. } => {
            let areas = super::partition::areas_km2(grid, owner, radius_km);
            let kinds = plate_kinds(&areas, mode, seed);
            owner.iter().map(|o| kinds.get(o).copied().unwrap_or(CrustType::Oceanic)).collect()
        }
        CrustMode::Embedded { target_fraction, oceanic_area_share } => embedded(grid, owner, (target_fraction, oceanic_area_share), ridges, seed),
    }
}

fn embedded(grid: &dyn Grid, owner: &[u32], (target, oceanic_share): (f64, f64), ridges: &BTreeMap<u32, UnitVec3>, seed: Seed) -> Vec<CrustType> {
    let n = grid.len();
    let area: Vec<f64> = (0..n as Cell).map(|c| grid.area_sr(c)).collect();
    let total: f64 = area.iter().sum();
    let mut cells: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
    for (c, &o) in owner.iter().enumerate() {
        cells.entry(o).or_default().push(c as Cell);
    }
    let plate_area: BTreeMap<u32, f64> = cells.iter().map(|(&k, cs)| (k, cs.iter().map(|&c| area[c as usize]).sum())).collect();
    let largest = plate_area.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))).map(|(&k, _)| k);
    let oceanic = oceanic_plates(&plate_area, largest, oceanic_share * total, seed);
    // Continental share of each plate: 0 for oceanic plates, otherwise a seeded draw.
    let mut share: BTreeMap<u32, f64> = BTreeMap::new();
    for &k in plate_area.keys() {
        let s = seed.child_u64(b"continent", u64::from(k));
        share.insert(k, if oceanic.contains(&k) { 0.0 } else { geoforge_core::seed::range(s.child(b"share"), 0.3, 0.9) });
    }
    // Scale shares to the target (capped at 95% of any plate).
    let want = target * total;
    for _ in 0..20 {
        let got: f64 = share.iter().map(|(k, s)| s * plate_area[k]).sum();
        if got <= 0.0 || (got - want).abs() / want < 0.005 {
            break;
        }
        let f = want / got;
        for s in share.values_mut() {
            *s = (*s * f).min(0.95);
        }
    }
    // Within each plate the continent is a noisy blob around a centre offset from the plate's
    // middle, so ocean floor sits on some sides and the continent reaches the edge on others:
    // away from its ridges, as a continent rifted from them, the ocean floor behind it opened
    // since (the Atlantic behind the Americas).
    let noise = geoforge_surface_common::noise::TerrainNoise::new(seed.child(b"continent-shape").value());
    let mut out = vec![CrustType::Oceanic; n];
    for (&k, cs) in &cells {
        let sh = share[&k];
        if sh <= 0.0 {
            continue;
        }
        let pts: Vec<UnitVec3> = cs.iter().map(|&c| grid.center(c)).collect();
        let Some(mid) = UnitVec3::centroid(pts.iter().copied()) else { continue };
        let radius = pts.iter().map(|p| p.angle_to(mid)).fold(0.0, f64::max).max(1e-6);
        let s = seed.child_u64(b"continent", u64::from(k));
        let bearing = match ridges.get(&k) {
            Some(&r) if r.angle_to(mid) > RIDGE_OFF_MIN * radius => mid.bearing_to(r) + 180.0 + geoforge_core::seed::range(s.child(b"bearing"), -AWAY_SPREAD_DEG, AWAY_SPREAD_DEG),
            _ => geoforge_core::seed::range(s.child(b"bearing"), 0.0, 360.0),
        };
        let off = geoforge_core::seed::range(s.child(b"offset"), 0.15, 0.5) * radius;
        let centre = mid.travel(bearing, off);
        let mut scored: Vec<(f64, Cell)> = cs.iter().zip(&pts).map(|(&c, p)| (p.angle_to(centre) / radius + EDGE_WANDER * noise.fbm(*p, EDGE_CYCLES_PER_RAD, EDGE_OCTAVES), c)).collect();
        scored.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let goal = sh * plate_area[&k];
        let mut acc = 0.0;
        for (_, c) in scored {
            if acc >= goal {
                break;
            }
            out[c as usize] = CrustType::Continental;
            acc += area[c as usize];
        }
    }
    out
}

/// Purely oceanic plates: the largest (Earth's Pacific) and the tiniest, then others in a
/// seeded order while they fit in `budget` (an area in steradians), the last one at least half.
fn oceanic_plates(plate_area: &BTreeMap<u32, f64>, largest: Option<u32>, budget: f64, seed: Seed) -> BTreeSet<u32> {
    let total: f64 = plate_area.values().sum();
    let mut oceanic: BTreeSet<u32> = plate_area.iter().filter(|&(&k, &a)| Some(k) == largest || a / total < 0.004).map(|(&k, _)| k).collect();
    let mut covered: f64 = oceanic.iter().map(|k| plate_area[k]).sum();
    let mut order: Vec<(f64, u32)> =
        plate_area.keys().filter(|k| !oceanic.contains(k)).map(|&k| (geoforge_core::seed::unit(seed.child_u64(b"continent", u64::from(k)).child(b"oceanic")), k)).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    // Stop at the first plate past the budget, so a plate's area read a little differently
    // on a coarser grid changes at most that one plate.
    for (_, k) in order {
        if covered + 0.5 * plate_area[&k] > budget {
            break;
        }
        oceanic.insert(k);
        covered += plate_area[&k];
    }
    oceanic
}

/// Dominant crust per plate.
#[must_use]
pub fn plate_kinds(areas: &BTreeMap<u32, f64>, mode: CrustMode, seed: Seed) -> BTreeMap<u32, CrustType> {
    let n = areas.len();
    let mode = match mode {
        CrustMode::Embedded { target_fraction, .. } => CrustMode::TargetFraction { target_fraction },
        m => m,
    };
    match mode {
        CrustMode::Embedded { .. } => unreachable!("mapped above"),
        CrustMode::PlateSize { continental_percentile } => areas
            .iter()
            .map(|(&id, &a)| {
                let smaller = areas.values().filter(|&&x| x < a).count();
                let pct = if n > 0 { smaller as f64 / n as f64 } else { 0.5 };
                (id, if pct > continental_percentile { CrustType::Oceanic } else { CrustType::Continental })
            })
            .collect(),
        CrustMode::TargetFraction { target_fraction } => {
            // Earth's largest plate (Pacific) is oceanic; continents ride on the rest. Rank the
            // other plates by a seeded draw weighted toward mid-sized plates, then take them
            // until the target is met.
            let total: f64 = areas.values().sum();
            let largest = areas.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))).map(|(&id, _)| id);
            let mut ranked: Vec<(f64, u32, f64)> = areas
                .iter()
                .filter(|(id, _)| Some(**id) != largest)
                .map(|(&id, &a)| {
                    let u = geoforge_core::seed::unit(seed.child_u64(b"continent", u64::from(id)));
                    let frac = a / total;
                    // Prefer plates of 3–25% of the surface; tiny and huge plates rank lower.
                    let size_pref = if frac < 0.03 {
                        0.5
                    } else if frac > 0.25 {
                        0.6
                    } else {
                        1.0
                    };
                    (u * size_pref, id, a)
                })
                .collect();
            ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            let mut out: BTreeMap<u32, CrustType> = areas.keys().map(|&id| (id, CrustType::Oceanic)).collect();
            let mut acc = 0.0;
            for (_, id, a) in ranked {
                if acc / total >= target_fraction {
                    break;
                }
                // Skip a plate that would overshoot badly if a smaller one could still fit.
                if (acc + a) / total > target_fraction + 0.12 && acc / total > target_fraction * 0.6 {
                    continue;
                }
                out.insert(id, CrustType::Continental);
                acc += a;
            }
            out
        }
    }
}

#[derive(PartialEq)]
struct Front(f64, Cell, f64, usize);
impl Eq for Front {}
impl Ord for Front {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.partial_cmp(&self.0).unwrap_or(Ordering::Equal).then_with(|| o.1.cmp(&self.1))
    }
}
impl PartialOrd for Front {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Oldest oceanic crust on Earth is ~180 Ma; older crust has been subducted.
pub const MAX_OCEANIC_AGE_MA: f64 = 180.0;

/// Half-spreading rate given to ocean floor whose plate has no ridge of its own, km/Myr.
const RIDGELESS_HALF_RATE: f64 = 20.0;

pub use geoforge_surface_common::relief::EARTH_SYSTEM_AGE_GYR;

/// Continental crust's age, Ma, by the share of its plate's continent (by area) nearer the
/// plate's edge, as Earth's continents divide: a quarter Phanerozoic at the edges, half
/// Proterozoic terranes (~1 Ga), a quarter old cores (the shields' cratons).
pub const CONTINENTAL_AGES_MA: [(f64, f64); 4] = [(0.0, 100.0), (0.25, 540.0), (0.75, 1700.0), (1.0, 3500.0)];

/// Crust age in Ma.
///
/// Oceanic crust ages away from divergent boundaries at the half-spreading rate (age =
/// distance / half rate) within its own plate, up to [`MAX_OCEANIC_AGE_MA`]. A plate with no
/// ridge of its own carries on the age of the ocean floor beside it, growing older inward
/// (its ridge has been subducted), so the ages run on across its edge rather than jumping.
/// Only an ocean with no aged floor around it at all ages from its plate's edges.
/// Continental crust ages inward from its plate's edges, by area (see [`continental_age_ma`]),
/// its ages scaled by `system_age_gyr` against Earth's: a younger world's continents are
/// younger, an older world's older.
#[must_use]
pub fn crust_age(grid: &dyn Grid, owner: &[u32], crust: &[CrustType], segments: &[BoundarySegment], radius_km: f64, system_age_gyr: f64) -> (Vec<f32>, Vec<Option<usize>>) {
    let n = grid.len();
    let mut age = vec![f64::INFINITY; n];
    let mut src = vec![None; n];
    let mut heap = BinaryHeap::new();
    for (si, s) in segments.iter().enumerate() {
        if s.kind != BoundaryKind::Divergent {
            continue;
        }
        // Half-spreading rate in km/Myr (1 cm/yr = 10 km/Myr), floored for ultra-slow ridges.
        let half = (s.rate_cm_yr * 10.0 / 2.0).max(5.0);
        for &c in &s.cells {
            if crust[c as usize] == CrustType::Oceanic && age[c as usize] > 0.0 {
                age[c as usize] = 0.0;
                src[c as usize] = Some(si);
                heap.push(Front(0.0, c, half, si));
            }
        }
    }
    while let Some(Front(a, c, half, si)) = heap.pop() {
        if a > age[c as usize] {
            continue;
        }
        let pc = grid.center(c);
        for nb in grid.neighbors(c).iter() {
            if owner[nb as usize] != owner[c as usize] || crust[nb as usize] != CrustType::Oceanic {
                continue;
            }
            let na = a + pc.angle_to(grid.center(nb)) * radius_km / half;
            if na < age[nb as usize] {
                age[nb as usize] = na;
                src[nb as usize] = Some(si);
                heap.push(Front(na, nb, half, si));
            }
        }
    }

    // Plates with no ridge: their floor goes on from the aged floor across their edge.
    let ridged: std::collections::BTreeSet<u32> = (0..n).filter(|&i| age[i].is_finite()).map(|i| owner[i]).collect();
    for c in grid.cells() {
        let i = c as usize;
        if crust[i] != CrustType::Oceanic || ridged.contains(&owner[i]) {
            continue;
        }
        let beside = grid.neighbors(c).iter().filter(|&nb| owner[nb as usize] != owner[i] && age[nb as usize].is_finite()).min_by(|a, b| age[*a as usize].total_cmp(&age[*b as usize]));
        if let Some(nb) = beside {
            let si = src[nb as usize].unwrap_or(usize::MAX);
            age[i] = age[nb as usize];
            src[i] = src[nb as usize];
            heap.push(Front(age[i], c, RIDGELESS_HALF_RATE, si));
        }
    }
    while let Some(Front(a, c, half, si)) = heap.pop() {
        if a > age[c as usize] {
            continue;
        }
        let pc = grid.center(c);
        for nb in grid.neighbors(c).iter() {
            if owner[nb as usize] != owner[c as usize] || crust[nb as usize] != CrustType::Oceanic || ridged.contains(&owner[nb as usize]) {
                continue;
            }
            let na = a + pc.angle_to(grid.center(nb)) * radius_km / half;
            if na < age[nb as usize] {
                age[nb as usize] = na;
                src[nb as usize] = (si != usize::MAX).then_some(si);
                heap.push(Front(na, nb, half, si));
            }
        }
    }

    // Distance from plate edges, used for ridge-less oceans and for continents.
    let edges: Vec<Cell> = grid.cells().filter(|&c| grid.neighbors(c).iter().any(|nb| owner[nb as usize] != owner[c as usize])).collect();
    let edge_dist = geoforge_core::grid::distance_field(grid, edges, std::f64::consts::PI, |_| true);
    let mut max_edge: BTreeMap<u32, f64> = BTreeMap::new();
    for c in grid.cells() {
        let d = edge_dist[c as usize];
        if d.is_finite() {
            let e = max_edge.entry(owner[c as usize]).or_insert(0.0);
            *e = e.max(d);
        }
    }

    let inward = continent_shares(grid, owner, crust, &edge_dist);
    let out = (0..n)
        .map(|i| {
            let o = owner[i];
            let rel = (edge_dist[i] / max_edge.get(&o).copied().unwrap_or(1.0).max(1e-9)).clamp(0.0, 1.0);
            match crust[i] {
                CrustType::Oceanic => {
                    if age[i].is_finite() {
                        age[i].min(MAX_OCEANIC_AGE_MA) as f32
                    } else {
                        // No ridge on this plate: old ocean, oldest in the middle.
                        (30.0 + 90.0 * rel) as f32
                    }
                }
                CrustType::Continental => (continental_age_ma(inward[i]) * system_age_gyr / EARTH_SYSTEM_AGE_GYR) as f32,
            }
        })
        .collect();
    (out, src)
}

/// Continental crust's age, Ma, at `share` of its plate's continent (by area) nearer the
/// plate's edge (see [`CONTINENTAL_AGES_MA`]).
#[must_use]
pub fn continental_age_ma(share: f64) -> f64 {
    let q = share.clamp(0.0, 1.0);
    let k = CONTINENTAL_AGES_MA.iter().rposition(|&(at, _)| at <= q).unwrap_or(0).min(CONTINENTAL_AGES_MA.len() - 2);
    let ((q0, a0), (q1, a1)) = (CONTINENTAL_AGES_MA[k], CONTINENTAL_AGES_MA[k + 1]);
    a0 + (a1 - a0) * (q - q0) / (q1 - q0)
}

/// Each continental cell's share of its plate's continental area lying nearer the plate's
/// edge than it (0 at the edge, 1 in the core); zero on ocean floor.
fn continent_shares(grid: &dyn Grid, owner: &[u32], crust: &[CrustType], edge_dist: &[f64]) -> Vec<f64> {
    let mut by_plate: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
    for c in grid.cells().filter(|&c| crust[c as usize] == CrustType::Continental) {
        by_plate.entry(owner[c as usize]).or_default().push(c);
    }
    let mut share = vec![0.0; grid.len()];
    for mut cells in by_plate.into_values() {
        cells.sort_by(|&a, &b| edge_dist[a as usize].total_cmp(&edge_dist[b as usize]).then(a.cmp(&b)));
        let total: f64 = cells.iter().map(|&c| grid.area_sr(c)).sum();
        let mut before = 0.0;
        for c in cells {
            let a = grid.area_sr(c);
            share[c as usize] = (before + 0.5 * a) / total.max(f64::MIN_POSITIVE);
            before += a;
        }
    }
    share
}

fn mid(grid: &dyn Grid, cells: &[Cell]) -> UnitVec3 {
    UnitVec3::centroid(cells.iter().map(|&c| grid.center(c))).unwrap_or(UnitVec3::NORTH)
}

/// The tectonic timeline inferred from the present-day snapshot.
#[must_use]
pub fn infer_events(grid: &dyn Grid, owner: &[u32], crust: &[CrustType], age: &[f32], age_src: &[Option<usize>], segments: &[BoundarySegment]) -> Timeline {
    let mut events = Table::new();
    let mut next = 0u64;
    let mut push = |e: Event, events: &mut Table<Event>| {
        next += 1;
        events.insert(Key(next), e);
    };

    // Ocean opening: the oldest crust each ridge produced.
    let mut ridge_max: BTreeMap<usize, f64> = BTreeMap::new();
    for (i, s) in age_src.iter().enumerate() {
        if let Some(si) = s {
            let e = ridge_max.entry(*si).or_insert(0.0);
            *e = e.max(f64::from(age[i]));
        }
    }

    for (si, s) in segments.iter().enumerate() {
        let at = Place::PlatePair { a: s.a, b: s.b, at: mid(grid, &s.cells) };
        let cont_frac = s.cells.iter().filter(|&&c| crust[c as usize] == CrustType::Continental).count() as f64 / s.cells.len() as f64;
        let rate_km_myr = (s.rate_cm_yr * 10.0).max(5.0);
        let (kind, t, note) = match s.kind {
            BoundaryKind::Divergent if cont_frac > 0.5 => (EventKind::RiftOnset, (300.0 / rate_km_myr).clamp(2.0, 40.0), "continental rift opens"),
            BoundaryKind::Divergent => (EventKind::OceanOpening, ridge_max.get(&si).copied().unwrap_or(10.0).max(1.0), "spreading ridge begins"),
            BoundaryKind::Convergent if cont_frac > 0.9 => (EventKind::ContinentalCollision, (1500.0 / rate_km_myr).clamp(5.0, 80.0), "continents collide"),
            BoundaryKind::Convergent => (EventKind::SubductionOnset, (1500.0 / rate_km_myr).clamp(5.0, 120.0), "subduction begins"),
            BoundaryKind::Transform => (EventKind::TransformInitiation, (s.length_km * 0.3 / rate_km_myr).clamp(2.0, 60.0), "transform fault forms"),
        };
        push(Event { t_ma: (t * 10.0).round() / 10.0, kind, at, magnitude: s.rate_cm_yr, causes: vec![], note: note.into() }, &mut events);
    }

    // Craton formation: the oldest continental crust on each continental plate.
    let mut oldest: BTreeMap<u32, (f32, Cell)> = BTreeMap::new();
    for c in grid.cells() {
        if crust[c as usize] == CrustType::Continental {
            let e = oldest.entry(owner[c as usize]).or_insert((0.0, c));
            if age[c as usize] > e.0 {
                *e = (age[c as usize], c);
            }
        }
    }
    for (_, (a, c)) in oldest {
        push(
            Event { t_ma: f64::from(a).round(), kind: EventKind::CratonFormation, at: Place::Point { at: grid.center(c) }, magnitude: 1.0, causes: vec![], note: "continental core stabilises".into() },
            &mut events,
        );
    }
    Timeline { events }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::EquirectGrid;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-CRUST-001"))]
    fn continents_fill_part_of_their_plates() {
        let g = EquirectGrid::new(360, 180).unwrap();
        // Twenty plates of uneven size round a Fibonacci spiral.
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let seeds: Vec<UnitVec3> = (0..20)
            .map(|i| {
                let z = 1.0 - 2.0 * (f64::from(i) + 0.5) / 20.0;
                UnitVec3::from_lat_lon(z.asin().to_degrees(), (golden * f64::from(i)).to_degrees() % 360.0 - 180.0)
            })
            .collect();
        let owner = crate::partition::voronoi(&g, &seeds);
        let area: Vec<f64> = g.cells().map(|c| g.area_sr(c)).collect();
        let total: f64 = area.iter().sum();
        for s in 1..6 {
            let crust = assign(&g, &owner, CrustMode::default(), Seed::new(s), 6371.0, &BTreeMap::new());
            let mut plate: BTreeMap<u32, (f64, f64)> = BTreeMap::new();
            for (c, &o) in owner.iter().enumerate() {
                let e = plate.entry(o).or_default();
                e.0 += area[c];
                if crust[c] == CrustType::Continental {
                    e.1 += area[c];
                }
            }
            let oceanic: f64 = plate.values().filter(|(_, cont)| *cont == 0.0).map(|(a, _)| a).sum::<f64>() / total;
            let continental: f64 = plate.values().map(|(_, cont)| cont).sum::<f64>() / total;
            assert!((0.22..=0.38).contains(&oceanic), "seed {s}: purely oceanic plates cover {oceanic:.2}");
            assert!((continental - 0.40).abs() < 0.02, "seed {s}: continental crust {continental:.2}");
            // A continent fills only part of its plate: ocean floor lies between it and most edges.
            let carrying: Vec<f64> = plate.values().filter(|(_, cont)| *cont > 0.0).map(|(a, cont)| cont / a).collect();
            let mean = carrying.iter().sum::<f64>() / carrying.len() as f64;
            assert!(mean < 0.65, "seed {s}: continents fill {mean:.2} of their plates");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-CRUST-004"))]
    fn continents_are_as_ragged_as_earths() {
        // Twenty plates round a Fibonacci spiral on a half-degree grid: over five seeds, the
        // share of continental crust within 300 km of its edge is Earth's 34% (its ground above
        // −2 km on ETOPO1 at half a degree).
        let g = EquirectGrid::new(720, 360).unwrap();
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let seeds: Vec<UnitVec3> = (0..20)
            .map(|i| {
                let z = 1.0 - 2.0 * (f64::from(i) + 0.5) / 20.0;
                UnitVec3::from_lat_lon(z.asin().to_degrees(), (golden * f64::from(i)).to_degrees() % 360.0 - 180.0)
            })
            .collect();
        let owner = crate::partition::voronoi(&g, &seeds);
        let (mut near, mut all) = (0.0, 0.0);
        for s in 1..6 {
            let crust = assign(&g, &owner, CrustMode::default(), Seed::new(s), 6371.0, &BTreeMap::new());
            let edge: Vec<Cell> = g.cells().filter(|&c| crust[c as usize] == CrustType::Continental && g.neighbors(c).iter().any(|n| crust[n as usize] == CrustType::Oceanic)).collect();
            let d = geoforge_core::grid::distance_field(&g, edge, std::f64::consts::PI, |_| true);
            for c in g.cells().filter(|&c| crust[c as usize] == CrustType::Continental) {
                let a = g.area_sr(c);
                all += a;
                if d[c as usize] * 6371.0 < 300.0 {
                    near += a;
                }
            }
        }
        let share = near / all;
        assert!((0.31..=0.37).contains(&share), "{share:.3} of continental crust within 300 km of its edge");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-CRUST-003"))]
    fn continents_keep_away_from_their_ridges() {
        // Twelve plates, each with its ridge on the edge north of its middle: their continents
        // lie south of their middles, and with no ridges they lie every way.
        let g = EquirectGrid::new(360, 180).unwrap();
        let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
        let seeds: Vec<UnitVec3> = (0..12)
            .map(|i| {
                let z = 0.8 - 1.6 * (f64::from(i) + 0.5) / 12.0;
                UnitVec3::from_lat_lon(z.asin().to_degrees(), (golden * f64::from(i)).to_degrees() % 360.0 - 180.0)
            })
            .collect();
        let owner = crate::partition::voronoi(&g, &seeds);
        let mid = |k: u32, crust: Option<&[CrustType]>| {
            UnitVec3::centroid(g.cells().filter(|&c| owner[c as usize] == k && crust.is_none_or(|v| v[c as usize] == CrustType::Continental)).map(|c| g.center(c)))
        };
        let north: BTreeMap<u32, UnitVec3> = (1..=12).map(|k| (k, mid(k, None).unwrap().travel(0.0, 0.3))).collect();
        let southward = |ridges: &BTreeMap<u32, UnitVec3>| {
            let mut n = (0, 0);
            for s in 1..4 {
                let crust = assign(&g, &owner, CrustMode::default(), Seed::new(s), 6371.0, ridges);
                for k in 1..=12 {
                    if let Some(c) = mid(k, Some(&crust)) {
                        n.1 += 1;
                        n.0 += usize::from(c.to_lat_lon().lat_deg < mid(k, None).unwrap().to_lat_lon().lat_deg);
                    }
                }
            }
            n.0 as f64 / f64::from(n.1)
        };
        let (away, anywhere) = (southward(&north), southward(&BTreeMap::new()));
        assert!(away > 0.9 && anywhere < 0.7, "continents south of their plates' middles: {away:.2} with ridges north, {anywhere:.2} with none");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-TECTONICS-CRUST-002"))]
    fn continental_crust_ages_inward() {
        // Two plates meeting at the prime meridian, each all continent: the crust is youngest
        // at their edges and oldest in their cores, a quarter of it by area Phanerozoic and a
        // quarter older than 1700 Ma.
        let g = EquirectGrid::new(180, 90).unwrap();
        let owner: Vec<u32> = g.cells().map(|c| if g.center(c).to_lat_lon().lon_deg < 0.0 { 1 } else { 2 }).collect();
        let crust = vec![CrustType::Continental; g.len()];
        let (age, _) = crust_age(&g, &owner, &crust, &[], 6371.0, EARTH_SYSTEM_AGE_GYR);
        let at = |lon: f64| f64::from(age[g.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize]);
        assert!(at(1.0) < 300.0 && at(-1.0) < 300.0 && at(90.0) > 2500.0 && at(-90.0) > 2500.0, "edge {:.0}, core {:.0}", at(1.0), at(90.0));
        let area: Vec<f64> = g.cells().map(|c| g.area_sr(c)).collect();
        let share = |keep: &dyn Fn(f64) -> bool| g.cells().filter(|&c| keep(f64::from(age[c as usize]))).map(|c| area[c as usize]).sum::<f64>() / area.iter().sum::<f64>();
        let (young, old) = (share(&|a| a < 540.0), share(&|a| a > 1700.0));
        assert!((young - 0.25).abs() < 0.02 && (old - 0.25).abs() < 0.02, "Phanerozoic {young:.2}, older than 1700 Ma {old:.2}");
        // A world half Earth's age has continents half as old.
        let (half, _) = crust_age(&g, &owner, &crust, &[], 6371.0, EARTH_SYSTEM_AGE_GYR / 2.0);
        assert!(g.cells().all(|c| (f64::from(half[c as usize]) - f64::from(age[c as usize]) / 2.0).abs() < 1.0));
    }
}
