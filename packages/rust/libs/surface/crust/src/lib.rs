//! The crust's thickness (proposal 0005, stage 2), which the elevation stands continents on:
//! a column per cell from the geology's blocks, provinces and the push of its convergent edges.

pub mod painted;
pub mod ranges;

use geoforge_core::grid::{Cell, Grid};
use geoforge_core::shapes::Partition;
use geoforge_products::surface::{Block, BlockKind, BoundarySegment, CrustType, GeologicProvince as G, Province};
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

/// Ocean crust, km; on oceanic plateaus and hotspot tracks.
pub const OCEAN_KM: f64 = 7.0;
pub const OCEAN_PLATEAU_KM: f64 = 18.0;
/// Continental crust, km, young and old, over these ages (CRUST1.0's platforms and shields).
pub const YOUNG_KM: f64 = 34.0;
pub const OLD_KM: f64 = 40.0;
pub const OLD_AGES_MA: (f64, f64) = (500.0, 2500.0);
/// Squeezed ground takes its edge's shortening by its excess to this power: more where the
/// push is hardest, less far off, so a plateau fills from its front and Tibet's crust reaches
/// 60–70 km 700–900 km behind the Himalayan front (CRUST1.0).
pub const EXCESS_POWER: f64 = 1.5;
/// The narrowest a squeezed belt is, km.
pub const BELT_MIN_KM: f64 = 100.0;
/// A collision's front is its wedge's thin toe: shortening thickens it at this share, rising
/// to all of it this far behind the front, km (Tibet's crust, ~50 km at the Himalayan front,
/// is thickest 200–450 km behind it; Iran's 100–300 km behind the Zagros front: CRUST1.0).
pub const COLLISION_TOE_SHARE: f64 = 0.3;
pub const COLLISION_TOE_KM: f64 = 300.0;
/// The cold forearc over a slab passes the push on to the hot arc and the ground behind it
/// (Hyndman et al. 2005): shortening thickens nothing this near the trench and all of it
/// this far behind it, km (the central Andes' crust, ~35 km at the coast, is thickest under
/// the Altiplano 300–450 km in: CRUST1.0).
pub const SLAB_TOE_KM: (f64, f64) = (50.0, 450.0);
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
/// Crust flows faster the thicker it is over these thicknesses, km, levelling over ~this far:
/// the squeeze itself spreads a plateau as CRUST1.0 has it, so flow only smooths it.
pub const FLOW_KM: (f64, f64) = (45.0, 65.0);
pub const FLOW_REACH_KM: f64 = 150.0;
/// Continental crust thins toward its edge with the ocean's: a rifted margin's necked crust,
/// an active margin's forearc wedge. At the edge it keeps this share of its thickness,
/// regaining it over this distance, km (an e-folding; CRUST1.0 against distance from Earth's
/// 2 km isobath: 0.31 over 176 km at passive margins, 0.45 over 191 km at active ones).
pub const MARGIN_EDGE_SHARE: f64 = 0.35;
pub const MARGIN_TAPER_KM: f64 = 180.0;

/// Continental crust of a block this old, km.
#[must_use]
pub fn continental_km(age_ma: f64) -> f64 {
    YOUNG_KM + (OLD_KM - YOUNG_KM) * smoothstep(OLD_AGES_MA.0, OLD_AGES_MA.1, age_ma)
}

/// The share of its thickness continental crust `d_km` inside its edge with the ocean keeps.
#[must_use]
pub fn margin_taper(d_km: f64) -> f64 {
    1.0 - (1.0 - MARGIN_EDGE_SHARE) * (-d_km.max(0.0) / MARGIN_TAPER_KM).exp()
}

/// How far a convergent edge's push exceeds the ground's strength at a place.
#[derive(Debug, Clone, Copy)]
pub struct Squeeze {
    pub cell: Cell,
    pub segment: usize,
    pub excess: f64,
    /// The share of its edge's shortening the stretch pushing it keeps (0–1): a young slab
    /// anchors its trench less.
    pub share: f64,
    /// Whether a colliding continent pushes it (else the plate over a slab does).
    pub collision: bool,
}

/// Where a back-arc stretches: its edge, and the share of the edge's extension the place
/// takes (0–1, against the rest of the back-arc).
#[derive(Debug, Clone, Copy)]
pub struct Stretch {
    pub cell: Cell,
    pub segment: usize,
    pub weight: f64,
}

/// A back-arc's stretching divides its crust by at most this.
pub const BACKARC_BETA_MAX: f64 = 2.0;

/// What the thickness is made from; `shortening` is each convergent edge's shortening kept
/// in the crust over the edge's age, km, and `extension` each retreating edge's stretching of
/// its back-arc, km.
pub struct Crust<'a> {
    pub grid: &'a dyn Grid,
    pub owner: &'a [u32],
    pub crust: &'a [CrustType],
    pub provinces: &'a Partition<Province>,
    pub blocks: &'a Partition<Block>,
    pub segments: &'a [BoundarySegment],
    pub squeeze: &'a [Squeeze],
    pub shortening: &'a BTreeMap<usize, f64>,
    pub stretch: &'a [Stretch],
    pub extension: &'a BTreeMap<usize, f64>,
    /// How long each edge has run, Myr, and the arc cells over a flat slab, which get no magma.
    pub edge_age_myr: &'a [f64],
    pub arc_gaps: &'a BTreeSet<Cell>,
    /// What the world's past did to its crust, if it has one.
    pub past: Option<Past<'a>>,
    pub radius_km: f64,
    /// The thickest crust can pile before it spreads, km: [`MAX_KM`] on Earth, more where
    /// gravity is weaker (strength against the crust's weight).
    pub max_km: f64,
}

/// What a world's past did to its crust (see `geoforge_history`): the roots its collisions
/// left and how far its rifts stretched it (β), per cell.
#[derive(Clone, Copy)]
pub struct Past<'a> {
    pub roots: &'a [Option<geoforge_history::Root>],
    pub beta: &'a [f32],
    /// Crust plume heads added, km.
    pub added_km: &'a [f32],
}

/// The crust an arc's magma has added, km, its slab coming down at `rate_cm_yr` for `myr`.
#[must_use]
pub fn arc_km(rate_cm_yr: f64, myr: f64) -> f64 {
    let (lo, hi) = ARC_FLUX_SHARES;
    ARC_FLUX_KM2_PER_MYR * (rate_cm_yr / ARC_FLUX_RATE_CM_YR).clamp(lo, hi) * myr / ARC_WIDTH_KM
}

impl Crust<'_> {
    /// The crust's thickness, km, per cell: its base, squeezed, then flowed, up to its
    /// `max_km`.
    #[must_use]
    pub fn thickness(&self) -> Vec<f32> {
        let edge = self.edge_km();
        let backarc = self.backarc_beta();
        let mut t: Vec<f64> = (0..self.grid.len() as Cell)
            .into_par_iter()
            .map(|c| self.base(c, margin_taper(edge[c as usize])) / if self.crust[c as usize] == CrustType::Continental { backarc[c as usize] } else { 1.0 })
            .collect();
        self.squeezed(&mut t);
        self.flow(&mut t);
        t.into_iter().map(|v| v.min(self.max_km) as f32).collect()
    }

    /// Cell `c`'s crust before squeezing, its block's share `taper` of it kept at a margin
    /// (what arcs, roots and plume heads add comes on top).
    fn base(&self, c: Cell, taper: f64) -> f64 {
        let prov = self.provinces.row_at(c);
        if self.crust[c as usize] == CrustType::Oceanic {
            return if prov.is_some_and(|p| matches!(p.kind, G::OceanicPlateau | G::OceanicHotspotTrack)) { OCEAN_PLATEAU_KM } else { OCEAN_KM };
        }
        let block = self.blocks.row_at(c);
        let t = continental_km(block.map_or(0.0, |b| b.age_ma)) * taper;
        let decay = |km: f64, age_ma: f64| km * (-age_ma / PALEO_ROOT_MYR).exp();
        let root = |age_ma: f64| decay(PALEO_ROOT_KM, age_ma);
        let past_root = self.past.and_then(|p| p.roots[c as usize]).map_or(0.0, |r| r.share * decay(r.root_km.unwrap_or(PALEO_ROOT_KM), r.age_ma));
        let beta = self.past.map_or(1.0, |p| f64::from(p.beta[c as usize]).max(1.0));
        let added = self.past.map_or(0.0, |p| f64::from(p.added_km[c as usize]).max(0.0));
        let base = match prov {
            Some(p) if p.kind == G::VolcanicArc && !self.arc_gaps.contains(&c) => {
                t + arc_km(p.convergence_rate_cm_yr, p.boundary.and_then(|i| self.edge_age_myr.get(i)).copied().unwrap_or(EDGE_AGE_UNKNOWN_MYR))
            }
            Some(p) if p.kind == G::ContinentalRift => t * RIFT_SHARE,
            Some(p) if p.kind == G::PaleoOrogen => t + root(p.age_ma).max(past_root),
            // A painted belt, like a past collision, keeps its root under whatever else its
            // ground now carries.
            _ => t + block.filter(|b| b.kind == BlockKind::Belt).map_or(0.0, |b| root(b.age_ma)).max(past_root),
        };
        // Avoid double-thinning rifted margins: inland (`taper == 1`) divides by `beta`, while
        // on a passive margin already necked by `taper`, take the deeper of `taper` and `1/beta`.
        let eff_beta = (beta * taper).max(1.0);
        // Stretched, with what plume heads added on top.
        base / eff_beta + added
    }

    /// Each edge's kept shortening thickens the continental ground its push deforms by the
    /// excess to [`EXCESS_POWER`], less at its toe ([`toe`]), over a belt at least
    /// [`BELT_MIN_KM`] wide; ground squeezed to its `max_km` takes no more, and the rest goes to
    /// the edge's other squeezed ground.
    fn squeezed(&self, t: &mut [f64]) {
        let r2 = self.radius_km * self.radius_km;
        let behind = self.behind_edges_km();
        let mut by_edge: BTreeMap<usize, Vec<(Cell, f64)>> = BTreeMap::new();
        for s in self.squeeze.iter().filter(|s| self.crust[s.cell as usize] == CrustType::Continental) {
            by_edge.entry(s.segment).or_default().push((s.cell, s.excess.powf(EXCESS_POWER) * s.share * toe(behind[s.cell as usize], s.collision)));
        }
        for (seg, cells) in by_edge {
            let area = |c: Cell| self.grid.area_sr(c) * r2;
            let weight: f64 = cells.iter().map(|&(c, w)| w * area(c)).sum();
            if weight <= 0.0 {
                continue;
            }
            let top = cells.iter().map(|&(_, w)| w).fold(0.0, f64::max);
            // A belt is at least [`BELT_MIN_KM`] wide: shortening beyond what that holds escapes.
            let volume = self.shortening.get(&seg).copied().unwrap_or(0.0) * YOUNG_KM * self.segments[seg].length_km;
            let placed = volume * weight / weight.max(top * self.segments[seg].length_km * BELT_MIN_KM);
            let k = fill(&cells.iter().map(|&(c, w)| (w, (self.max_km - t[c as usize]).max(0.0), area(c))).collect::<Vec<_>>(), placed);
            for (c, w) in cells {
                t[c as usize] = (t[c as usize] + k * w).min(self.max_km.max(t[c as usize]));
            }
        }
    }

    /// How far each stretching back-arc divides its crust, per cell (1 where none does): one
    /// plus its edge's extension over the back-arc's width (its shares' area over the edge's
    /// length), times the place's share, up to [`BACKARC_BETA_MAX`].
    fn backarc_beta(&self) -> Vec<f64> {
        let mut beta = vec![1.0_f64; self.grid.len()];
        let mut by_edge: BTreeMap<usize, Vec<Stretch>> = BTreeMap::new();
        for s in self.stretch {
            by_edge.entry(s.segment).or_default().push(*s);
        }
        let area = |c: Cell| self.grid.area_sr(c) * self.radius_km * self.radius_km;
        for (seg, cells) in by_edge {
            let extension = self.extension.get(&seg).copied().unwrap_or(0.0);
            let width = cells.iter().map(|s| s.weight * area(s.cell)).sum::<f64>() / self.segments[seg].length_km.max(1.0);
            if extension <= 0.0 || width <= 0.0 {
                continue;
            }
            for s in cells {
                let b = &mut beta[s.cell as usize];
                *b = b.max((1.0 + extension * s.weight / width).min(BACKARC_BETA_MAX));
            }
        }
        beta
    }

    /// How far each continental cell lies inside the crust's edge with the ocean, km (from the
    /// boundary between cells), out to where the taper has faded; infinite beyond and at sea.
    fn edge_km(&self) -> Vec<f64> {
        let ocean = |c: Cell| self.crust[c as usize] == CrustType::Oceanic;
        let edge = self.grid.cells().filter(|&c| ocean(c) && self.grid.neighbors(c).iter().any(|n| !ocean(n)));
        let half = 0.5 * self.grid.spacing_rad() * self.radius_km;
        let d = geoforge_core::grid::distance_field(self.grid, edge, 8.0 * MARGIN_TAPER_KM / self.radius_km, |c| !ocean(c));
        d.into_iter().enumerate().map(|(c, v)| if ocean(c as Cell) { f64::INFINITY } else { v * self.radius_km - half }).collect()
    }

    /// How far each cell lies from the nearest edge that squeezes ground, km, out to where
    /// no toe reaches; infinite beyond.
    fn behind_edges_km(&self) -> Vec<f64> {
        let edges: BTreeSet<usize> = self.squeeze.iter().map(|s| s.segment).collect();
        let cells: BTreeSet<Cell> = edges.iter().filter_map(|&i| self.segments.get(i)).flat_map(|s| s.cells.iter().copied()).collect();
        if cells.is_empty() {
            return vec![f64::INFINITY; self.grid.len()];
        }
        let reach = COLLISION_TOE_KM.max(SLAB_TOE_KM.1);
        geoforge_core::grid::distance_field(self.grid, cells, reach / self.radius_km, |_| true).into_iter().map(|d| d * self.radius_km).collect()
    }

    /// Thick crust flows toward thinner within its plate, conserving its volume; not into a
    /// forearc or accretionary wedge, cold over its slab.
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
                    // A volume, in units of the smaller cell's area, so the crust's volume keeps.
                    let (x, y, ac, ab) = (t[c as usize], t[b as usize], self.grid.area_sr(c), self.grid.area_sr(b));
                    let q = 0.1 * smoothstep(FLOW_KM.0, FLOW_KM.1, x.max(y)) * (x - y) * ac.min(ab);
                    d[c as usize] -= q / ac;
                    d[b as usize] += q / ab;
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

    /// Each continental cell's neighbours on its own plate's warm continental crust (no
    /// craton, forearc or accretionary wedge): cell `c`'s are `joined[start[c]..start[c + 1]]`.
    fn joined(&self) -> (Vec<usize>, Vec<Cell>) {
        let cold = |c: Cell| self.provinces.row_at(c).is_some_and(|p| matches!(p.kind, G::ForearcBasin | G::AccretionaryWedge));
        let cont = |c: Cell| self.crust[c as usize] == CrustType::Continental && self.blocks.row_at(c).is_none_or(|b| b.kind != BlockKind::Craton) && !cold(c);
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

/// The share of its squeeze ground `d_km` behind its edge takes: a collision's toe some,
/// a slab's forearc none (see [`COLLISION_TOE_KM`], [`SLAB_TOE_KM`]).
#[must_use]
pub fn toe(d_km: f64, collision: bool) -> f64 {
    if collision { COLLISION_TOE_SHARE + (1.0 - COLLISION_TOE_SHARE) * smoothstep(0.0, COLLISION_TOE_KM, d_km) } else { smoothstep(SLAB_TOE_KM.0, SLAB_TOE_KM.1, d_km) }
}

/// How much to add per unit of weight so `volume` fits: each `(weight, room, area)` takes
/// `k * weight` up to its room, and `k` is the least that places all of `volume`, or all the
/// room there is.
fn fill(cells: &[(f64, f64, f64)], volume: f64) -> f64 {
    let mut order: Vec<&(f64, f64, f64)> = cells.iter().filter(|c| c.0 > 0.0).collect();
    if order.is_empty() || volume <= 0.0 {
        return 0.0;
    }
    order.sort_by(|a, b| (a.1 / a.0).total_cmp(&(b.1 / b.0)));
    // Exact suffix sums prevent 1-ULP subtraction from driving `open` negative.
    let mut suffix = vec![0.0_f64; order.len()];
    let mut acc = 0.0;
    for (i, &&(w, _, area)) in order.iter().enumerate().rev() {
        acc += w * area;
        suffix[i] = acc;
    }
    let mut full = 0.0;
    for (i, &&(w, room, area)) in order.iter().enumerate() {
        let open = suffix[i];
        if open <= 0.0 {
            break;
        }
        let k = (volume - full) / open;
        if k <= room / w {
            return k.max(0.0);
        }
        full += room * area;
    }
    order.last().map_or(0.0, |c| (c.1 / c.0).max(0.0))
}

/// How far the border between two pieces of crust strays, km, and over what distance.
const BORDER_KM: f64 = 60.0;
const BORDER_LOBES_KM: f64 = 300.0;
const BORDER_OCTAVES: u32 = 5;

/// For each cell the one near by whose crust it has, so that borders drawn smooth are as ragged as
/// real ones, down to the size of a cell: its own at sea, and where the one near by is.
#[must_use]
pub fn strays(grid: &dyn Grid, crust: &[CrustType], radius_km: f64, seed: u64) -> Vec<Cell> {
    let noise = [0xB0_4DE4_u64, 0x00C4_A66E].map(|k| TerrainNoise::new(seed ^ k));
    let near = |c: Cell| {
        let p = grid.center(c);
        let [east, north] = [0, 1].map(|i| BORDER_KM / radius_km * noise[i].fbm(p, radius_km / BORDER_LOBES_KM, BORDER_OCTAVES));
        (p.v() + p.east() * east + p.north() * north).normalized().map_or(c, |q| grid.locate(q))
    };
    let on_land = |c: Cell| crust[c as usize] == CrustType::Continental;
    (0..grid.len() as Cell).into_par_iter().map(|c| if on_land(c) { Some(near(c)).filter(|&n| on_land(n)).unwrap_or(c) } else { c }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::geom::UnitVec3;
    use geoforge_core::grid::{AnyGrid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::surface::BoundaryKind;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-018"))]
    fn borders_are_ragged() {
        let grid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let at = |c: Cell| grid.center(c).to_lat_lon();
        // Two pieces of crust meet along the Greenwich meridian, and ocean lies south of 30°S.
        let crust: Vec<CrustType> = grid.cells().map(|c| if at(c).lat_deg < -30.0 { CrustType::Oceanic } else { CrustType::Continental }).collect();
        let whose = strays(&grid, &crust, 6371.0, 5);
        let strayed: Vec<(f64, bool)> =
            grid.cells().filter(|&c| (at(c).lon_deg < 0.0) != (at(whose[c as usize]).lon_deg < 0.0) && at(c).lon_deg.abs() < 90.0).map(|c| (at(c).lon_deg, at(c).lon_deg < 0.0)).collect();
        let (west, east) = (strayed.iter().filter(|s| s.1).count(), strayed.iter().filter(|s| !s.1).count());
        assert!(west > 20 && east > 20, "the border strays both ways: {west} {east}");
        for c in grid.cells() {
            let from = whose[c as usize];
            assert!(crust[from as usize] == crust[c as usize], "crust stays its own kind");
            assert!(crust[c as usize] == CrustType::Continental || from == c, "ocean floor is left");
            assert!(grid.center(c).angle_to(grid.center(from)) * 6371.0 < 2.0 * BORDER_KM + 60.0, "from near by");
        }
    }

    /// One continental plate of platform on a 2° grid, its blocks numbered by `block` from
    /// (lat, lon) into `rows` (0: none).
    struct World {
        grid: AnyGrid,
        crust: Vec<CrustType>,
        owner: Vec<u32>,
        provinces: Partition<Province>,
        blocks: Partition<Block>,
        gaps: BTreeSet<Cell>,
    }

    fn world(block: impl Fn(f64, f64) -> u32, rows: &[Block]) -> World {
        let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let platform = Province { kind: G::Platform, elevation_intensity: 0.0, roughness: 0.0, width_km: 0.0, intensity: 0.0, convergence_rate_cm_yr: 0.0, boundary: None, age_ma: 0.0, anchor: None };
        let mut table = Table::new();
        table.insert(Key(1), platform);
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let ids = grid.cells().map(|c| grid.center(c).to_lat_lon()).map(|ll| block(ll.lat_deg, ll.lon_deg)).collect();
        let mut table = Table::new();
        for (i, r) in rows.iter().enumerate() {
            table.insert(Key(i as u64 + 1), r.clone());
        }
        let blocks = Partition { owner: Field::from_values(grid.spec(), ids), table };
        World { crust: vec![CrustType::Continental; grid.len()], owner: vec![1; grid.len()], provinces, blocks, gaps: BTreeSet::new(), grid }
    }

    impl World {
        fn crust<'a>(&'a self, segments: &'a [BoundarySegment], squeeze: &'a [Squeeze], shortening: &'a BTreeMap<usize, f64>) -> Crust<'a> {
            Crust {
                grid: &self.grid,
                owner: &self.owner,
                crust: &self.crust,
                provinces: &self.provinces,
                blocks: &self.blocks,
                segments,
                squeeze,
                shortening,
                stretch: &[],
                extension: &NO_EXTENSION,
                edge_age_myr: &[],
                arc_gaps: &self.gaps,
                past: None,
                radius_km: 6371.0,
                max_km: MAX_KM,
            }
        }

        fn at(&self, t: &[f64], lat: f64, lon: f64) -> f64 {
            t[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize]
        }

        fn province(&mut self, kind: G, cells: impl Fn(f64, f64) -> bool) {
            let row = Province { kind, elevation_intensity: 0.0, roughness: 0.0, width_km: 0.0, intensity: 0.0, convergence_rate_cm_yr: 0.0, boundary: None, age_ma: 0.0, anchor: None };
            self.provinces.table.insert(Key(2), row);
            for c in self.grid.cells() {
                let ll = self.grid.center(c).to_lat_lon();
                if cells(ll.lat_deg, ll.lon_deg) {
                    self.provinces.owner.values[c as usize] = 2;
                }
            }
        }

        fn volume(&self, t: &[f64]) -> f64 {
            t.iter().enumerate().map(|(c, v)| v * self.grid.area_sr(c as Cell)).sum()
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-001"))]
    fn old_crust_is_thicker() {
        assert!((continental_km(0.0) - YOUNG_KM).abs() < 1e-9 && (continental_km(3000.0) - OLD_KM).abs() < 1e-9);
        assert!(continental_km(1000.0) > continental_km(400.0) && continental_km(2000.0) > continental_km(1000.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-013"))]
    fn crust_thins_toward_the_ocean() {
        // A continent west of 0°, ocean east: its crust thins toward the edge, keeping the
        // edge's share there and all of it far inland.
        assert!((margin_taper(0.0) - MARGIN_EDGE_SHARE).abs() < 1e-12 && (margin_taper(2000.0) - 1.0).abs() < 1e-4);
        let mut w = world(|_, _| 0, &[]);
        let ocean: Vec<bool> = w.grid.cells().map(|c| w.grid.center(c).to_lat_lon().lon_deg > 0.0).collect();
        for (k, o) in w.crust.iter_mut().zip(&ocean) {
            if *o {
                *k = CrustType::Oceanic;
            }
        }
        let t: Vec<f64> = w.crust(&[], &[], &BTreeMap::new()).thickness().into_iter().map(f64::from).collect();
        let inland: Vec<f64> = [-1.0, -3.0, -5.0, -7.0, -21.0].iter().map(|&lon| w.at(&t, 0.0, lon)).collect();
        assert!(inland.windows(2).all(|p| p[1] > p[0]), "{inland:?}");
        assert!(inland[0] < 0.75 * YOUNG_KM && (inland[4] - YOUNG_KM).abs() < 0.01, "{inland:?}");
        assert!((w.at(&t, 0.0, 1.0) - OCEAN_KM).abs() < 1e-6);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-002"))]
    fn thick_crust_flows_level() {
        // A step from 70 to 35 km across a continent on one plate: the thick side flows
        // toward the thin, the step shrinks, and the crust's total stays.
        let w = world(|_, _| 0, &[]);
        let mut t: Vec<f64> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg < 0.0 { 70.0 } else { 35.0 }).collect();
        let before = w.volume(&t);
        w.crust(&[], &[], &BTreeMap::new()).flow(&mut t);
        assert!(w.at(&t, 0.0, -1.0) < 69.0 && w.at(&t, 0.0, 1.0) > 35.0 && w.at(&t, 0.0, -1.0) - w.at(&t, 0.0, 1.0) < 30.0, "{} | {}", w.at(&t, 0.0, -1.0), w.at(&t, 0.0, 1.0));
        assert!((w.volume(&t) - before).abs() < 1e-6 * before);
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

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-004"))]
    fn full_crust_passes_shortening_on() {
        // An edge along the equator squeezes 0–20°N, hardest at the edge, with more
        // shortening than the ground nearest it can hold: that ground fills to the cap and
        // no further, the ground beyond takes the rest, and all of it stays in the crust.
        let w = world(|_, _| 0, &[]);
        let edge = BoundarySegment { a: Key(1), b: Key(2), kind: BoundaryKind::Convergent, cells: vec![], rate_cm_yr: 5.0, length_km: 40_000.0, cell_rates_cm_yr: vec![] };
        let squeeze: Vec<Squeeze> = w
            .grid
            .cells()
            .filter_map(|c| {
                let lat = w.grid.center(c).to_lat_lon().lat_deg;
                (0.0..20.0).contains(&lat).then(|| Squeeze { cell: c, segment: 0, excess: 1.0 - lat / 20.0, share: 1.0, collision: true })
            })
            .collect();
        let shortening = BTreeMap::from([(0, 1500.0)]);
        let crust = w.crust(std::slice::from_ref(&edge), &squeeze, &shortening);
        let mut t = vec![YOUNG_KM; w.grid.len()];
        let before = w.volume(&t);
        crust.squeezed(&mut t);
        assert!((w.at(&t, 1.0, 0.0) - MAX_KM).abs() < 1e-9 && t.iter().all(|&v| v <= MAX_KM + 1e-9));
        // Shared by the excess alone, ground at 15°N (a quarter of the edge's excess) would
        // gain an eighth of what ground at the edge would.
        let volume = 1500.0 * YOUNG_KM * edge.length_km;
        let weight: f64 = squeeze.iter().map(|s| s.excess.powf(EXCESS_POWER) * w.grid.area_sr(s.cell) * 6371.0 * 6371.0).sum();
        let alone = volume / weight * 0.25f64.powf(EXCESS_POWER);
        assert!(w.at(&t, 15.0, 0.0) - YOUNG_KM > 1.2 * alone, "{:.1} km at 15°N, {alone:.1} alone", w.at(&t, 15.0, 0.0) - YOUNG_KM);
        let added = (w.volume(&t) - before) * 6371.0 * 6371.0;
        assert!((added - volume).abs() < 1e-6 * volume, "{added:.3e} km³");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-015"))]
    fn crust_piles_thicker_under_weaker_gravity() {
        // The same squeeze under half Earth's gravity piles crust past Earth's limit, to twice it.
        let w = world(|_, _| 0, &[]);
        let edge = BoundarySegment { a: Key(1), b: Key(2), kind: BoundaryKind::Convergent, cells: vec![], rate_cm_yr: 5.0, length_km: 40_000.0, cell_rates_cm_yr: vec![] };
        let squeeze: Vec<Squeeze> =
            w.grid.cells().filter_map(|c| (0.0..20.0).contains(&w.grid.center(c).to_lat_lon().lat_deg).then_some(Squeeze { cell: c, segment: 0, excess: 1.0, share: 1.0, collision: true })).collect();
        let shortening = BTreeMap::from([(0, 6000.0)]);
        let thickest = |max_km: f64| {
            let crust = Crust { max_km, ..w.crust(std::slice::from_ref(&edge), &squeeze, &shortening) };
            let mut t = vec![YOUNG_KM; w.grid.len()];
            crust.squeezed(&mut t);
            t.iter().copied().fold(0.0, f64::max)
        };
        assert!((thickest(MAX_KM) - MAX_KM).abs() < 1e-9 && thickest(2.0 * MAX_KM) > MAX_KM + 10.0, "{:.0} km at Earth's gravity, {:.0} at half", thickest(MAX_KM), thickest(2.0 * MAX_KM));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-006"))]
    fn painted_belts_keep_their_roots() {
        // A belt painted east of 0° on ground that carries a platform: its crust keeps the
        // root of a belt its age, and the ground west of it, in no block, has none.
        let belt = Block { kind: BlockKind::Belt, age_ma: 150.0, strength: 0.2 };
        let w = world(|_, lon| u32::from(lon > 0.0), &[belt]);
        let none = BTreeMap::new();
        let crust = w.crust(&[], &[], &none);
        let at = |lon: f64| crust.base(w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)), 1.0);
        let root = PALEO_ROOT_KM * (-150.0 / PALEO_ROOT_MYR).exp();
        assert!((at(10.0) - continental_km(150.0) - root).abs() < 1e-9 && (at(-10.0) - continental_km(0.0)).abs() < 1e-9, "{} | {}", at(10.0), at(-10.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-005"))]
    fn thick_crust_flows_around_cratons() {
        // The same step with a craton east of 2°E: the thick crust flows up to it and the
        // craton's crust stays as it was.
        let craton = Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 };
        let w = world(|_, lon| u32::from(lon > 2.0), &[craton]);
        let mut t: Vec<f64> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg < 0.0 { 70.0 } else { 35.0 }).collect();
        w.crust(&[], &[], &BTreeMap::new()).flow(&mut t);
        assert!(w.at(&t, 0.0, 1.0) > 35.0 && w.at(&t, 0.0, 3.0) == 35.0 && w.at(&t, 0.0, 20.0) == 35.0, "{} | {}", w.at(&t, 0.0, 1.0), w.at(&t, 0.0, 3.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-007"))]
    fn past_collisions_root_old_crust() {
        // A collision 60 Myr ago across a 2500 Ma terrane east of 0°: the crust keeps the
        // terrane's base and gains a root that young, scaled by its share of the belt.
        let old = Block { kind: BlockKind::Terrane, age_ma: 2500.0, strength: 0.5 };
        let w = world(|_, lon| u32::from(lon > 0.0), &[old]);
        let roots: Vec<_> = w.grid.cells().map(|c| (w.grid.center(c).to_lat_lon().lon_deg.abs() < 20.0).then_some(geoforge_history::Root { age_ma: 60.0, share: 0.5, root_km: None })).collect();
        let beta = vec![1.0; w.grid.len()];
        let zero = vec![0.0; w.grid.len()];
        let none = BTreeMap::new();
        let crust = Crust { past: Some(Past { roots: &roots, beta: &beta, added_km: &zero }), ..w.crust(&[], &[], &none) };
        let at = |lon: f64| crust.base(w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)), 1.0);
        let root = 0.5 * PALEO_ROOT_KM * (-60.0 / PALEO_ROOT_MYR).exp();
        assert!((at(10.0) - OLD_KM - root).abs() < 1e-9, "{}", at(10.0));
        assert!((at(-10.0) - YOUNG_KM - root).abs() < 1e-9 && (at(40.0) - OLD_KM).abs() < 1e-9);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-008"))]
    fn stretched_crust_is_thinner() {
        let w = world(|_, _| 0, &[]);
        let roots = vec![None; w.grid.len()];
        let beta: Vec<f32> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg > 0.0 { 1.5 } else { 1.0 }).collect();
        let zero = vec![0.0; w.grid.len()];
        let none = BTreeMap::new();
        let crust = Crust { past: Some(Past { roots: &roots, beta: &beta, added_km: &zero }), ..w.crust(&[], &[], &none) };
        let at = |lon: f64| crust.base(w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)), 1.0);
        assert!((at(10.0) - YOUNG_KM / 1.5).abs() < 1e-9 && (at(-10.0) - YOUNG_KM).abs() < 1e-9);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-009"))]
    fn plume_heads_add_crust() {
        // 4 km added east of 0° on stretched ground: the addition sits on top of the thinned crust.
        let w = world(|_, _| 0, &[]);
        let roots = vec![None; w.grid.len()];
        let beta = vec![1.25; w.grid.len()];
        let added: Vec<f32> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg > 0.0 { 4.0 } else { 0.0 }).collect();
        let none = BTreeMap::new();
        let crust = Crust { past: Some(Past { roots: &roots, beta: &beta, added_km: &added }), ..w.crust(&[], &[], &none) };
        let at = |lon: f64| crust.base(w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)), 1.0);
        assert!((at(10.0) - (YOUNG_KM / 1.25 + 4.0)).abs() < 1e-9 && (at(-10.0) - YOUNG_KM / 1.25).abs() < 1e-9);
    }

    /// An edge along the equator squeezing 0–20°N, hardest at the edge, its cells on the
    /// equator, with this much shortening.
    static NO_EXTENSION: BTreeMap<usize, f64> = BTreeMap::new();

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-014"))]
    fn backarcs_thin_by_their_stretch() {
        // A back-arc north of an edge along the equator, its whole share to 5°N and half of it
        // to 10°N, about 830 km wide: 250 km of extension divides its crust by 1.3 and 1.15;
        // 5000 km by no more than two.
        let w = world(|_, _| 0, &[]);
        let cells: Vec<Cell> = w.grid.cells().filter(|&c| w.grid.center(c).to_lat_lon().lat_deg.abs() < 1.5).collect();
        let edge = BoundarySegment { a: Key(1), b: Key(2), kind: BoundaryKind::Convergent, cells, rate_cm_yr: 5.0, length_km: 40_030.0, cell_rates_cm_yr: vec![] };
        let stretch: Vec<Stretch> = w
            .grid
            .cells()
            .filter_map(|c| {
                let lat = w.grid.center(c).to_lat_lon().lat_deg;
                (0.0..10.0).contains(&lat).then_some(Stretch { cell: c, segment: 0, weight: if lat < 5.0 { 1.0 } else { 0.5 } })
            })
            .collect();
        let thick = |extension_km: f64| {
            let extension = BTreeMap::from([(0, extension_km)]);
            let crust = Crust { stretch: &stretch, extension: &extension, ..w.crust(std::slice::from_ref(&edge), &[], &NO_EXTENSION) };
            crust.thickness().into_iter().map(f64::from).collect::<Vec<f64>>()
        };
        let t = thick(250.0);
        let (near, half, far) = (w.at(&t, 3.0, 0.0), w.at(&t, 7.0, 0.0), w.at(&t, 15.0, 0.0));
        assert!((YOUNG_KM / near - 1.3).abs() < 0.03 && (YOUNG_KM / half - 1.15).abs() < 0.02 && (far - YOUNG_KM).abs() < 1e-3, "{near:.2} | {half:.2} | {far:.2}");
        assert!((YOUNG_KM / w.at(&thick(5000.0), 3.0, 0.0) - BACKARC_BETA_MAX).abs() < 1e-3);
    }

    fn squeezed_from_the_equator(w: &World, collision: bool, shortening_km: f64) -> Vec<f64> {
        let cells: Vec<Cell> = w.grid.cells().filter(|&c| w.grid.center(c).to_lat_lon().lat_deg.abs() < 1.5).collect();
        let edge = BoundarySegment { a: Key(1), b: Key(2), kind: BoundaryKind::Convergent, cells, rate_cm_yr: 5.0, length_km: 40_000.0, cell_rates_cm_yr: vec![] };
        let squeeze: Vec<Squeeze> = w
            .grid
            .cells()
            .filter_map(|c| {
                let lat = w.grid.center(c).to_lat_lon().lat_deg;
                (0.0..20.0).contains(&lat).then(|| Squeeze { cell: c, segment: 0, excess: 1.0 - lat / 20.0, share: 1.0, collision })
            })
            .collect();
        let shortening = BTreeMap::from([(0, shortening_km)]);
        let mut t = vec![YOUNG_KM; w.grid.len()];
        w.crust(std::slice::from_ref(&edge), &squeeze, &shortening).squeezed(&mut t);
        t
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-010"))]
    fn collision_fronts_are_thin_toes() {
        // A collision's front thickens, but less than the ground a few hundred km behind it,
        // where the push is weaker.
        let w = world(|_, _| 0, &[]);
        let t = squeezed_from_the_equator(&w, true, 200.0);
        let (front, behind, far) = (w.at(&t, 1.0, 0.0), w.at(&t, 3.0, 0.0), w.at(&t, 15.0, 0.0));
        assert!(front > YOUNG_KM + 1.0 && behind > front && far < behind, "{front:.1} | {behind:.1} | {far:.1}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-011"))]
    fn forearcs_pass_the_push_on() {
        // Over a slab the ground by the trench keeps its crust; the ground behind the arc
        // takes the shortening.
        let w = world(|_, _| 0, &[]);
        let t = squeezed_from_the_equator(&w, false, 200.0);
        let (trench, behind) = (w.at(&t, 1.0, 0.0), w.at(&t, 4.0, 0.0));
        assert!((trench - YOUNG_KM).abs() < 1e-9 && behind > YOUNG_KM + 2.0, "{trench:.1} | {behind:.1}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-012"))]
    fn cold_forearcs_take_no_flow() {
        // Thick crust beside a forearc flows into the warm ground beside it, not into the forearc.
        let mut w = world(|_, _| 0, &[]);
        w.province(G::ForearcBasin, |lat, lon| lat > 0.0 && (0.0..10.0).contains(&lon));
        let mut t: Vec<f64> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg < 0.0 { 70.0 } else { 35.0 }).collect();
        w.crust(&[], &[], &BTreeMap::new()).flow(&mut t);
        let (forearc, warm) = (w.at(&t, 21.0, 1.0), w.at(&t, -21.0, 1.0));
        assert!((forearc - 35.0).abs() < 1e-9 && warm > 35.0, "{forearc} forearc | {warm} warm");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-016"))]
    fn rifted_margins_are_not_double_thinned() {
        // At a passive margin edge (`taper = 0.35`) with rift `beta = 2.0`, crust stays at
        // `YOUNG_KM * 0.35` rather than double-thinning to `YOUNG_KM * 0.35 / 2.0`, while inland
        // (`taper = 1.0`) it still divides fully by `beta`.
        let w = world(|_, _| 0, &[]);
        let roots = vec![None; w.grid.len()];
        let beta = vec![2.0; w.grid.len()];
        let zero = vec![0.0; w.grid.len()];
        let none = BTreeMap::new();
        let crust = Crust { past: Some(Past { roots: &roots, beta: &beta, added_km: &zero }), ..w.crust(&[], &[], &none) };
        let cell = w.grid.locate(UnitVec3::from_lat_lon(0.0, 0.0));
        assert!((crust.base(cell, MARGIN_EDGE_SHARE) - YOUNG_KM * MARGIN_EDGE_SHARE).abs() < 1e-9);
        assert!((crust.base(cell, 0.75) - YOUNG_KM / 2.0).abs() < 1e-9);
        assert!((crust.base(cell, 1.0) - YOUNG_KM / 2.0).abs() < 1e-9);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-THICKNESS-017"))]
    fn past_collisions_use_carried_root_thickness() {
        // A past collision carrying a 24 km root adds 24 * exp(-age/PALEO_ROOT_MYR) km; one
        // with `root_km: None` falls back to `PALEO_ROOT_KM`.
        let w = world(|_, _| 0, &[]);
        let roots: Vec<_> = w
            .grid
            .cells()
            .map(|c| {
                let lon = w.grid.center(c).to_lat_lon().lon_deg;
                if lon > 0.0 { Some(geoforge_history::Root { age_ma: 20.0, share: 1.0, root_km: Some(24.0) }) } else { Some(geoforge_history::Root { age_ma: 20.0, share: 1.0, root_km: None }) }
            })
            .collect();
        let beta = vec![1.0; w.grid.len()];
        let zero = vec![0.0; w.grid.len()];
        let none = BTreeMap::new();
        let crust = Crust { past: Some(Past { roots: &roots, beta: &beta, added_km: &zero }), ..w.crust(&[], &[], &none) };
        let at = |lon: f64| crust.base(w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)), 1.0);
        let decay = (-20.0 / PALEO_ROOT_MYR).exp();
        assert!((at(10.0) - (YOUNG_KM + 24.0 * decay)).abs() < 1e-9);
        assert!((at(-10.0) - (YOUNG_KM + PALEO_ROOT_KM * decay)).abs() < 1e-9);
    }
}
