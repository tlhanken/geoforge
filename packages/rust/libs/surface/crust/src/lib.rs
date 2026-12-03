//! The crust's thickness (proposal 0005, stage 2), which the elevation stands continents on:
//! a column per cell from the geology's blocks, provinces and the push of its convergent edges.

use geoforge_core::grid::{Cell, Grid};
use geoforge_core::shapes::Partition;
use geoforge_products::surface::{Block, BoundarySegment, CrustType, GeologicProvince as G, Province};
use geoforge_surface_common::easing::smoothstep;
use std::collections::{BTreeMap, BTreeSet};

/// Ocean crust, km; on oceanic plateaus and hotspot tracks.
pub const OCEAN_KM: f64 = 7.0;
pub const OCEAN_PLATEAU_KM: f64 = 18.0;
/// Continental crust, km, young and old, over these ages (CRUST1.0's platforms and shields).
pub const YOUNG_KM: f64 = 34.0;
pub const OLD_KM: f64 = 40.0;
pub const OLD_AGES_MA: (f64, f64) = (500.0, 2500.0);
/// The narrowest a squeezed belt is, km.
pub const BELT_MIN_KM: f64 = 100.0;
/// In a rift, this share; an old belt's root, km, fading over Myr.
pub const RIFT_SHARE: f64 = 0.9;
pub const PALEO_ROOT_KM: f64 = 10.0;
pub const PALEO_ROOT_MYR: f64 = 450.0;
/// An arc's magma adds this much crust a year per km of arc, km² per Myr, where the slab comes
/// down at this rate (faster brings more water down, within these shares), over an arc this
/// wide: ~6 km over 40 Myr (Earth's arcs grow 20–90 km³ per km per Myr, most of it lost).
pub const ARC_FLUX_KM2_PER_MYR: f64 = 15.0;
pub const ARC_FLUX_RATE_CM_YR: f64 = 5.0;
pub const ARC_FLUX_SHARES: (f64, f64) = (0.5, 1.5);
pub const ARC_WIDTH_KM: f64 = 100.0;
/// How long an edge whose age nobody gave has run as it runs today, Myr.
pub const EDGE_AGE_UNKNOWN_MYR: f64 = 40.0;
/// Crust thicker than this founders, its root turned to eclogite (Tibet's and the
/// central Andes' are about 70 km).
pub const MAX_KM: f64 = 70.0;
/// Crust flows faster the thicker it is over these thicknesses, km, levelling over ~this far.
pub const FLOW_KM: (f64, f64) = (45.0, 65.0);
pub const FLOW_REACH_KM: f64 = 500.0;

/// Continental crust of a block this old, km.
#[must_use]
pub fn continental_km(age_ma: f64) -> f64 {
    YOUNG_KM + (OLD_KM - YOUNG_KM) * smoothstep(OLD_AGES_MA.0, OLD_AGES_MA.1, age_ma)
}

/// How far a convergent edge's push exceeds the ground's strength at a place.
#[derive(Debug, Clone, Copy)]
pub struct Squeeze {
    pub cell: Cell,
    pub segment: usize,
    pub excess: f64,
}

/// What the thickness is made from; `shortening` is each convergent edge's shortening kept
/// in the crust over the edge's age, km.
pub struct Crust<'a> {
    pub grid: &'a dyn Grid,
    pub owner: &'a [u32],
    pub crust: &'a [CrustType],
    pub provinces: &'a Partition<Province>,
    pub blocks: &'a Partition<Block>,
    pub segments: &'a [BoundarySegment],
    pub squeeze: &'a [Squeeze],
    pub shortening: &'a BTreeMap<usize, f64>,
    /// How long each edge has run, Myr, and the arc cells over a flat slab, which get no magma.
    pub edge_age_myr: &'a [f64],
    pub arc_gaps: &'a BTreeSet<Cell>,
    pub radius_km: f64,
}

/// The crust an arc's magma has added, km, its slab coming down at `rate_cm_yr` for `myr`.
#[must_use]
pub fn arc_km(rate_cm_yr: f64, myr: f64) -> f64 {
    let (lo, hi) = ARC_FLUX_SHARES;
    ARC_FLUX_KM2_PER_MYR * (rate_cm_yr / ARC_FLUX_RATE_CM_YR).clamp(lo, hi) * myr / ARC_WIDTH_KM
}

impl Crust<'_> {
    /// The crust's thickness, km, per cell: its base, squeezed, then flowed, up to [`MAX_KM`].
    #[must_use]
    pub fn thickness(&self) -> Vec<f32> {
        let mut t: Vec<f64> = self.grid.cells().map(|c| self.base(c)).collect();
        self.squeezed(&mut t);
        self.flow(&mut t);
        t.into_iter().map(|v| v.min(MAX_KM) as f32).collect()
    }

    fn base(&self, c: Cell) -> f64 {
        let prov = self.provinces.row_at(c);
        if self.crust[c as usize] == CrustType::Oceanic {
            return if prov.is_some_and(|p| matches!(p.kind, G::OceanicPlateau | G::OceanicHotspotTrack)) { OCEAN_PLATEAU_KM } else { OCEAN_KM };
        }
        let t = continental_km(self.blocks.row_at(c).map_or(0.0, |b| b.age_ma));
        match prov {
            Some(p) if p.kind == G::VolcanicArc && !self.arc_gaps.contains(&c) => {
                t + arc_km(p.convergence_rate_cm_yr, p.boundary.and_then(|i| self.edge_age_myr.get(i)).copied().unwrap_or(EDGE_AGE_UNKNOWN_MYR))
            }
            Some(p) if p.kind == G::ContinentalRift => t * RIFT_SHARE,
            Some(p) if p.kind == G::PaleoOrogen => t + PALEO_ROOT_KM * (-p.age_ma / PALEO_ROOT_MYR).exp(),
            _ => t,
        }
    }

    /// Each edge's kept shortening thickens the continental ground
    /// its push deforms by the excess squared, over a belt at least [`BELT_MIN_KM`] wide.
    fn squeezed(&self, t: &mut [f64]) {
        let r2 = self.radius_km * self.radius_km;
        let squeeze: Vec<&Squeeze> = self.squeeze.iter().filter(|s| self.crust[s.cell as usize] == CrustType::Continental).collect();
        let (mut weight, mut top): (BTreeMap<usize, f64>, BTreeMap<usize, f64>) = (BTreeMap::new(), BTreeMap::new());
        for s in &squeeze {
            *weight.entry(s.segment).or_default() += s.excess * s.excess * self.grid.area_sr(s.cell) * r2;
            let t = top.entry(s.segment).or_default();
            *t = f64::max(*t, s.excess * s.excess);
        }
        // A belt is at least [`BELT_MIN_KM`] wide: shortening beyond what that holds escapes.
        for (seg, w) in &mut weight {
            *w = w.max(top[seg] * self.segments[*seg].length_km * BELT_MIN_KM);
        }
        for s in squeeze {
            let seg = &self.segments[s.segment];
            let volume = self.shortening.get(&s.segment).copied().unwrap_or(0.0) * YOUNG_KM * seg.length_km;
            t[s.cell as usize] += volume * s.excess * s.excess / weight[&s.segment];
        }
    }

    /// Thick crust flows toward thinner within its plate, conserving its volume.
    fn flow(&self, t: &mut [f64]) {
        let (start, joined) = self.joined();
        let hot = |t: &[f64], c: Cell| self.crust[c as usize] == CrustType::Continental && t[c as usize] > FLOW_KM.0;
        let passes = (FLOW_REACH_KM / (self.grid.spacing_rad() * self.radius_km)).powi(2).ceil() as usize;
        let (mut d, mut stamp, mut touched) = (vec![0.0; t.len()], vec![usize::MAX; t.len()], Vec::new());
        let mut hot_cells: Vec<Cell> = self.grid.cells().filter(|&c| hot(t, c)).collect();
        for pass in 0..passes {
            // Only crust thicker than the flow's start moves: each pair with such a side, once.
            touched.clear();
            let mut touch = |k: Cell| {
                if stamp[k as usize] != pass {
                    stamp[k as usize] = pass;
                    touched.push(k);
                }
            };
            for &c in &hot_cells {
                for &b in joined[start[c as usize]..start[c as usize + 1]].iter().filter(|&&b| b > c || !hot(t, b)) {
                    let (x, y) = (t[c as usize], t[b as usize]);
                    let q = 0.1 * smoothstep(FLOW_KM.0, FLOW_KM.1, x.max(y)) * (x - y);
                    d[c as usize] -= q;
                    d[b as usize] += q;
                    touch(c);
                    touch(b);
                }
            }
            if touched.is_empty() {
                break;
            }
            for &k in &touched {
                t[k as usize] += std::mem::take(&mut d[k as usize]);
            }
            // Crust turns hot only where it just took some in.
            hot_cells.clear();
            hot_cells.extend(touched.iter().copied().filter(|&k| hot(t, k)));
        }
    }

    /// Each continental cell's neighbours on its own plate's continental crust: cell `c`'s are
    /// `joined[start[c]..start[c + 1]]`.
    fn joined(&self) -> (Vec<usize>, Vec<Cell>) {
        let cont = |c: Cell| self.crust[c as usize] == CrustType::Continental;
        let mut start = vec![0usize; self.grid.len() + 1];
        let mut joined = Vec::new();
        for c in self.grid.cells() {
            if cont(c) {
                joined.extend(self.grid.neighbors(c).iter().filter(|&b| cont(b) && self.owner[b as usize] == self.owner[c as usize]));
            }
            start[c as usize + 1] = joined.len();
        }
        (start, joined)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table};

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-001"))]
    fn old_crust_is_thicker() {
        assert!((continental_km(0.0) - YOUNG_KM).abs() < 1e-9 && (continental_km(3000.0) - OLD_KM).abs() < 1e-9);
        assert!(continental_km(1000.0) > continental_km(400.0) && continental_km(2000.0) > continental_km(1000.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-002"))]
    fn thick_crust_flows_level() {
        // A step from 70 to 35 km across a continent on one plate: the thick side flows
        // toward the thin, the step shrinks, and the crust's total stays.
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let crust = vec![CrustType::Continental; grid.len()];
        let owner = vec![1; grid.len()];
        let mut table = Table::new();
        let platform = Province { kind: G::Platform, elevation_intensity: 0.0, roughness: 0.0, width_km: 0.0, intensity: 0.0, convergence_rate_cm_yr: 0.0, boundary: None, age_ma: 0.0, anchor: None };
        table.insert(Key(1), platform);
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let blocks = Partition { owner: Field::from_values(grid.spec(), vec![0; grid.len()]), table: Table::new() };
        let c = Crust {
            grid: &grid,
            owner: &owner,
            crust: &crust,
            provinces: &provinces,
            blocks: &blocks,
            segments: &[],
            squeeze: &[],
            shortening: &BTreeMap::new(),
            edge_age_myr: &[],
            arc_gaps: &BTreeSet::new(),
            radius_km: 6371.0,
        };
        let lon = |i: usize| grid.center(i as Cell).to_lat_lon().lon_deg;
        let mut t: Vec<f64> = (0..grid.len()).map(|i| if lon(i) < 0.0 { 70.0 } else { 35.0 }).collect();
        let before: f64 = t.iter().sum();
        c.flow(&mut t);
        let at = |lo: f64| t[grid.locate(geoforge_core::geom::UnitVec3::from_lat_lon(0.0, lo)) as usize];
        assert!(at(-1.0) < 69.0 && at(1.0) > 35.0 && at(-1.0) - at(1.0) < 30.0, "{} | {}", at(-1.0), at(1.0));
        assert!((t.iter().sum::<f64>() - before).abs() < 1e-6 * before);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-003"))]
    fn arcs_grow_with_their_magma() {
        // ~6 km over 40 Myr at 5 cm/yr; more the longer the arc runs and the faster its slab
        // comes down, within bounds.
        assert!((arc_km(5.0, 40.0) - 6.0).abs() < 1e-9);
        assert!(arc_km(5.0, 60.0) > arc_km(5.0, 20.0) && arc_km(7.0, 40.0) > arc_km(3.0, 40.0));
        assert_eq!(arc_km(20.0, 40.0), arc_km(10.0, 40.0));
    }
}
