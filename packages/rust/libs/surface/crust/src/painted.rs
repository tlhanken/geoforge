//! The crust under painted provinces: the second of two routes to a crust.
//!
//! Where the provinces are the geology's own, their crust comes from the world's past: its
//! blocks, and what its plate edges have squeezed and stretched. Where they were painted, the
//! paint is all that is known of the past, so the crust is the one its kind of ground stands
//! on. A world can hold both: a cell takes the painted route only where its province is not
//! the one the geology draws there.

use crate::ranges::{ANDEAN_ARC_M, Collision};
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::shapes::Partition;
use geoforge_products::surface::{Block, CrustType, GeologicProvince as G, Province};
use geoforge_surface_common::easing::smoothstep;
use std::collections::{BTreeMap, BTreeSet};

/// The crust a young range's warm lithosphere holds at its plain's height, km, and how much
/// more each km above it takes (Airy; the elevation's isostasy turns it back into height).
pub const RANGE_FROM_KM: f64 = 37.0;
pub const ROOT_KM_PER_M: f64 = 1.0 / 150.0;
/// A painted range's root is whole this far inside its edge, km, or most of the way in where
/// it is narrower.
pub const EDGE_KM: f64 = 120.0;
/// A painted plateau stands at least as high as one built at this rate, cm/yr: slower
/// collisions build none of their own.
pub const PLATEAU_MIN_RATE_CM_YR: f64 = 3.0;
/// Blocks of basement pushed up inland stand about this high, m (the Rockies' Laramide ranges
/// and the basins between them), at the intensity the geology gives them.
pub const BASEMENT_M: f64 = 1200.0;
pub const BASEMENT_INTENSITY: f64 = 0.7;
/// The thickest crust under an old sag, a rifted margin and a back-arc, km (CRUST1.0), and
/// what a flood basalt adds.
pub const SAG_KM: f64 = 31.0;
pub const EXTENDED_KM: f64 = 28.0;
pub const BACKARC_KM: f64 = 18.0;
pub const FLOOD_BASALT_KM: f64 = 4.0;
/// Ground painted over thicker or thinner crust meets it over about this far, km.
pub const BLEND_KM: f64 = 60.0;

/// Land painted on ocean crust stands on at least this much, km, which no ocean floor under a
/// kind of ground only continents have reaches: it tells the paint from the geology's own.
pub const LAND_KM: f64 = 11.0;

/// The crust a kind of ground stands on, where it stands on only one.
#[must_use]
pub fn crust_of(kind: G) -> Option<CrustType> {
    match kind {
        G::AbyssalPlain | G::MidOceanRidge => Some(CrustType::Oceanic),
        G::Craton
        | G::Platform
        | G::PaleoOrogen
        | G::IntracratonicBasin
        | G::ContinentalFloodBasalt
        | G::ContinentalRift
        | G::ExtendedCrust
        | G::CollisionOrogen
        | G::OrogenicPlateau
        | G::ForelandBasin
        | G::BasementUplift => Some(CrustType::Continental),
        _ => None,
    }
}

/// The crust every place stands on: its plate's (`crust`), but for land painted on the ocean,
/// told by its `thickness` (km), and deep sea painted on a continent.
#[must_use]
pub fn standing(crust: &[CrustType], provinces: &Partition<Province>, thickness: &[f32]) -> Vec<CrustType> {
    let under = |(c, &own): (usize, &CrustType)| match provinces.row_at(c as Cell).map(|p| p.kind) {
        Some(G::AbyssalPlain) => CrustType::Oceanic,
        Some(kind) if own == CrustType::Oceanic && f64::from(thickness[c]) >= LAND_KM => crust_of(kind).unwrap_or(own),
        _ => own,
    };
    crust.iter().enumerate().map(under).collect()
}

/// What the painted crust is worked out from.
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub owner: &'a [u32],
    pub crust: &'a [CrustType],
    pub blocks: &'a Partition<Block>,
    pub radius_km: f64,
    /// Heights against Earth's (gravity).
    pub relief: f64,
}

/// The provinces given, and where they were painted.
pub struct Paint<'a> {
    provinces: &'a Partition<Province>,
    cells: Vec<bool>,
}

impl<'a> Paint<'a> {
    /// Where `given` differs from the provinces `drawn` here, if it does anywhere.
    #[must_use]
    pub fn of(given: &'a Partition<Province>, drawn: &Partition<Province>) -> Option<Self> {
        let cells: Vec<bool> = (0..given.owner.values.len() as Cell)
            .map(|c| match (given.row_at(c), drawn.row_at(c)) {
                (Some(a), Some(b)) => !same(a, b),
                (given, _) => given.is_some(),
            })
            .collect();
        cells.contains(&true).then_some(Self { provinces: given, cells })
    }

    fn row(&self, c: Cell) -> Option<&'a Province> {
        self.provinces.row_at(c).filter(|_| self.cells[c as usize])
    }

    /// The crust everything stands on once it is painted: what its kind of ground has, where
    /// that is only one, else its own.
    #[must_use]
    pub fn standing(&self, crust: &[CrustType]) -> Vec<CrustType> {
        let own = crust.iter().enumerate();
        own.map(|(c, &own)| self.row(c as Cell).and_then(|p| crust_of(p.kind)).unwrap_or(own)).collect()
    }

    /// Put the crust its painted kind of ground stands on under every painted continental
    /// cell of `thickness`, km.
    pub fn crust(&self, on: &Ground<'_>, thickness: &mut [f32]) {
        let none = (BTreeMap::new(), BTreeSet::new());
        let max_km = crate::MAX_KM * on.relief;
        // The columns of the blocks under the paint, their arcs, rifts and old roots, with no
        // edge's push on them.
        let plain = crate::Crust {
            grid: on.grid,
            owner: on.owner,
            crust: on.crust,
            provinces: self.provinces,
            blocks: on.blocks,
            segments: &[],
            squeeze: &[],
            shortening: &none.0,
            stretch: &[],
            extension: &none.0,
            edge_age_myr: &[],
            arc_gaps: &none.1,
            past: None,
            radius_km: on.radius_km,
            max_km,
        }
        .thickness();
        let inside = self.inside(on, &|c| self.provinces.row_at(c).is_some_and(|p| stands_m(p).is_some()));
        let continental = |c: Cell| on.crust[c as usize] == CrustType::Continental;
        // Plains raised from the sea, which have no block under them, stand as wide as they were
        // painted but for a coast's width.
        let ashore = self.inside(on, &continental);
        let raised = |c: Cell, kind: G| matches!(kind, G::Platform | G::Craton) && on.blocks.owner.values[c as usize] == 0;
        let mut open = Vec::new();
        for c in on.grid.cells().filter(|&c| continental(c)) {
            let Some(row) = self.row(c) else { continue };
            let base = f64::from(plain[c as usize]);
            let km = match stands_m(row) {
                Some(m) => {
                    let whole = (RANGE_FROM_KM + m * on.relief * ROOT_KM_PER_M).max(base);
                    base + (whole - base) * inside[c as usize]
                }
                None => {
                    open.push(c);
                    if raised(c, row.kind) { base + (RANGE_FROM_KM - base).max(0.0) * ashore[c as usize] } else { basin_km(row.kind, base) }
                }
            };
            thickness[c as usize] = km.min(max_km) as f32;
        }
        blend(on, &open, thickness);
        for c in on.grid.cells().filter(|&c| self.cells[c as usize]) {
            let km = &mut thickness[c as usize];
            *km = if continental(c) {
                km.max(LAND_KM as f32)
            } else if self.provinces.row_at(c).is_some_and(|p| crust_of(p.kind).is_some()) {
                crate::OCEAN_KM as f32
            } else {
                *km
            };
        }
    }

    /// How far into the painted ground that is `high` each cell stands: 0 at its edge, 1 inside.
    fn inside(&self, on: &Ground<'_>, high: &dyn Fn(Cell) -> bool) -> Vec<f64> {
        let edge = on.grid.cells().filter(|&c| !high(c) && on.grid.neighbors(c).iter().any(high));
        let d: Vec<f64> = distance_field(on.grid, edge, std::f64::consts::PI, high).into_iter().map(|d| d * on.radius_km).collect();
        let mut deepest: BTreeMap<u32, f64> = BTreeMap::new();
        let owner = &self.provinces.owner.values;
        for c in on.grid.cells().filter(|&c| self.row(c).is_some() && d[c as usize].is_finite()) {
            let most = deepest.entry(owner[c as usize]).or_default();
            *most = most.max(d[c as usize]);
        }
        d.iter().zip(owner).map(|(&d, o)| smoothstep(0.0, deepest.get(o).map_or(EDGE_KM, |&m| EDGE_KM.min(0.8 * m)), d)).collect()
    }

    /// Set when painted ground was last heated or reworked, Ma, by its province: new ranges,
    /// arcs and rifts are as warm as they are young; old, stable ground and margins that have
    /// cooled are at least as old as they were painted.
    pub fn reworked(&self, age_ma: &mut [f32]) {
        for (c, age) in age_ma.iter_mut().enumerate() {
            let Some(row) = self.row(c as Cell) else { continue };
            *age = match row.kind {
                G::Craton | G::Platform | G::IntracratonicBasin | G::ForelandBasin | G::ExtendedCrust => age.max(row.age_ma as f32),
                _ => row.age_ma as f32,
            };
        }
    }

    /// Painted ground keeps no stretching (β) of the past it replaces.
    pub fn unstretched(&self, beta: &mut [f32]) {
        beta.iter_mut().zip(&self.cells).filter(|(_, painted)| **painted).for_each(|(b, _)| *b = 1.0);
    }
}

/// Whether two provinces are the same ground (a stored row's numbers may differ in their last
/// digit from the one it was written from).
fn same(a: &Province, b: &Province) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * x.abs().max(y.abs());
    a.kind == b.kind && near(a.age_ma, b.age_ma) && near(a.convergence_rate_cm_yr, b.convergence_rate_cm_yr) && near(a.elevation_intensity, b.elevation_intensity)
}

/// How high a painted range or plateau stands over its plain, m at Earth's gravity; `None`
/// for ground that is neither.
#[must_use]
pub fn stands_m(row: &Province) -> Option<f64> {
    let share = row.elevation_intensity.max(0.0);
    let rate = row.convergence_rate_cm_yr;
    match row.kind {
        G::CollisionOrogen => Some(share * Collision::at_rate(rate).range_m),
        G::OrogenicPlateau => Some(share * Collision::at_rate(rate.max(PLATEAU_MIN_RATE_CM_YR)).plateau_m),
        G::VolcanicArc => Some(ANDEAN_ARC_M.0 + (ANDEAN_ARC_M.1 - ANDEAN_ARC_M.0) * smoothstep(2.0, 8.0, rate)),
        G::BasementUplift => Some(BASEMENT_M * share / BASEMENT_INTENSITY),
        _ => None,
    }
}

/// The crust under painted ground that is no range, from its block's `base`, km.
fn basin_km(kind: G, base: f64) -> f64 {
    match kind {
        G::IntracratonicBasin => base.min(SAG_KM),
        G::ExtendedCrust => base.min(EXTENDED_KM),
        G::BackarcBasin => base.min(BACKARC_KM),
        G::ContinentalFloodBasalt => base + FLOOD_BASALT_KM,
        _ => base,
    }
}

/// Smooth the painted `cells` into the crust round them, which keeps its own.
fn blend(on: &Ground<'_>, cells: &[Cell], thickness: &mut [f32]) {
    let passes = (BLEND_KM / (on.grid.spacing_rad() * on.radius_km)).powi(2).ceil() as usize;
    for _ in 0..passes {
        let next: Vec<f32> = cells
            .iter()
            .map(|&c| {
                let (sum, n) = on.grid.neighbors(c).iter().filter(|&b| on.crust[b as usize] == CrustType::Continental).fold((0.0, 0.0), |(sum, n), b| (sum + thickness[b as usize], n + 1.0));
                0.5 * (thickness[c as usize] + if n > 0.0 { sum / n } else { thickness[c as usize] })
            })
            .collect();
        cells.iter().zip(next).for_each(|(&c, v)| thickness[c as usize] = v);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::geom::UnitVec3;
    use geoforge_core::grid::{AnyGrid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::surface::BlockKind;

    fn row(kind: G, convergence_rate_cm_yr: f64, elevation_intensity: f64) -> Province {
        Province { kind, elevation_intensity, roughness: 0.5, width_km: 500.0, intensity: 0.5, convergence_rate_cm_yr, boundary: None, age_ma: 0.0, anchor: None }
    }

    const MIDDLE: (f64, f64) = (0.0, 0.0);
    const FAR: (f64, f64) = (0.0, 90.0);

    /// One old continent the size of the world, drawn as a platform.
    struct World {
        grid: AnyGrid,
        crust: Vec<CrustType>,
        owner: Vec<u32>,
        blocks: Partition<Block>,
        drawn: Partition<Province>,
    }

    impl World {
        fn new() -> Self {
            let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
            let one = || Field::from_values(grid.spec(), vec![1u32; grid.len()]);
            let mut blocks = Table::new();
            blocks.insert(Key(1), Block { kind: BlockKind::Terrane, age_ma: 1000.0, strength: 0.5 });
            let mut drawn = Table::new();
            drawn.insert(Key(1), row(G::Platform, 0.0, 0.15));
            Self {
                crust: vec![CrustType::Continental; grid.len()],
                owner: vec![1; grid.len()],
                blocks: Partition { owner: one(), table: blocks },
                drawn: Partition { owner: one(), table: drawn },
                grid,
            }
        }

        /// The drawn provinces with 40° by 40° in the middle painted over with `row`.
        fn painted(&self, row: Province) -> Partition<Province> {
            let mut given = self.drawn.clone();
            given.table.insert(Key(2), row);
            for c in self.grid.cells() {
                let l = self.grid.center(c).to_lat_lon();
                if l.lat_deg.abs() < 20.0 && l.lon_deg.abs() < 20.0 {
                    given.owner.values[c as usize] = 2;
                }
            }
            given
        }

        fn at(&self, v: &[f32], (lat, lon): (f64, f64)) -> f64 {
            f64::from(v[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize])
        }

        /// The crust in the middle of the paint and far from it, km, where the past left 45 km.
        fn crust(&self, row: Province, relief: f64) -> (f64, f64) {
            let given = self.painted(row);
            let on = Ground { grid: &self.grid, owner: &self.owner, crust: &self.crust, blocks: &self.blocks, radius_km: 6371.0, relief };
            let mut km = vec![45.0f32; self.grid.len()];
            Paint::of(&given, &self.drawn).expect("painted").crust(&on, &mut km);
            (self.at(&km, MIDDLE), self.at(&km, FAR))
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-001"))]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-002"))]
    fn painted_ground_stands_on_its_kinds_crust() {
        let w = World::new();
        let km = |painted| w.crust(painted, 1.0).0;
        let (alps, himalaya) = (km(row(G::CollisionOrogen, 0.5, 1.0)), km(row(G::CollisionOrogen, 4.5, 1.0)));
        let (tibet, uplift) = (km(row(G::OrogenicPlateau, 4.5, 1.0)), km(row(G::BasementUplift, 2.0, 0.7)));
        assert!((48.0..54.0).contains(&alps) && (60.0..66.0).contains(&himalaya) && (64.0..=70.0).contains(&tibet), "{alps} {himalaya} {tibet}");
        assert!(uplift > 43.0 && uplift < alps, "{uplift}");
        assert!(km(row(G::OrogenicPlateau, 0.5, 1.0)) > 50.0, "a painted plateau is one, whatever its rate");
        assert!(km(row(G::VolcanicArc, 8.0, 0.8)) > km(row(G::VolcanicArc, 2.0, 0.8)) + 10.0);
        // Ground painted plain stands on its block, what stood there gone.
        let plain = km(row(G::Craton, 0.0, 0.2));
        assert!((plain - crate::continental_km(1000.0)).abs() < 1.0, "{plain}");
        assert!(km(row(G::IntracratonicBasin, 0.0, 0.0)) < plain - 3.0 && km(row(G::ExtendedCrust, 0.0, 0.1)) < 30.0 && km(row(G::BackarcBasin, 0.0, -0.4)) < 22.0);
        // Far from the paint the past's crust stays, and heavier worlds hold less.
        assert_eq!(w.crust(row(G::OrogenicPlateau, 4.5, 1.0), 1.0).1, 45.0);
        assert!(w.crust(row(G::OrogenicPlateau, 4.5, 1.0), 0.65).0 <= 0.65 * crate::MAX_KM + 1e-3);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-002"))]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-003"))]
    fn only_paint_ages_the_ground() {
        let w = World::new();
        assert!(Paint::of(&w.drawn, &w.drawn).is_none());
        let mut stored = w.drawn.clone();
        stored.table.rows.values_mut().for_each(|p| p.elevation_intensity *= 1.0 + 1e-12);
        assert!(Paint::of(&stored, &w.drawn).is_none(), "a row read back from a file is still the one drawn");

        let given = w.painted(Province { age_ma: 20.0, ..row(G::CollisionOrogen, 4.5, 1.0) });
        let paint = Paint::of(&given, &w.drawn).unwrap();
        let (mut age, mut beta) = (vec![900.0f32; w.grid.len()], vec![1.5f32; w.grid.len()]);
        paint.reworked(&mut age);
        paint.unstretched(&mut beta);
        assert_eq!((w.at(&age, MIDDLE), w.at(&age, FAR)), (20.0, 900.0));
        assert_eq!((w.at(&beta, MIDDLE), w.at(&beta, FAR)), (1.0, 1.5));
        // Stable ground painted over older stays as old as it was.
        let given = w.painted(Province { age_ma: 500.0, ..row(G::Platform, 0.0, 0.15) });
        let mut age = vec![900.0f32; w.grid.len()];
        Paint::of(&given, &w.drawn).unwrap().reworked(&mut age);
        assert_eq!(w.at(&age, MIDDLE), 900.0);
    }

    /// Painted land stands on continental crust wherever it lies and painted sea floor on the
    /// ocean's, told afterwards by the thickness alone; ground the geology drew keeps its own.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-004"))]
    fn painted_ground_brings_its_crust() {
        let mut w = World::new();
        let one = |row: Province, crust: CrustType, w: &mut World| {
            w.crust = vec![crust; w.grid.len()];
            let given = w.painted(row);
            let paint = Paint::of(&given, &w.drawn).unwrap();
            let on_it = paint.standing(&w.crust);
            let on = Ground { grid: &w.grid, owner: &w.owner, crust: &on_it, blocks: &w.blocks, radius_km: 6371.0, relief: 1.0 };
            let mut thickness = vec![if crust == CrustType::Oceanic { crate::OCEAN_KM as f32 } else { 40.0 }; w.grid.len()];
            paint.crust(&on, &mut thickness);
            // What the geology drew: a sliver of continental kind over ocean floor stays ocean.
            assert!(standing(&w.crust, &given, &thickness)[..].iter().zip(&on_it).enumerate().all(|(c, (a, b))| !paint.cells[c] || a == b));
            let middle = w.grid.locate(UnitVec3::from_lat_lon(MIDDLE.0, MIDDLE.1)) as usize;
            (on_it[middle], thickness[middle], standing(&w.crust, &w.drawn, &vec![crate::OCEAN_KM as f32; w.grid.len()])[middle])
        };
        let (land, km, drawn) = one(row(G::CollisionOrogen, 3.0, 1.0), CrustType::Oceanic, &mut w);
        assert!(land == CrustType::Continental && km > 40.0 && drawn == CrustType::Oceanic, "{km} km");
        let (sea, km, _) = one(row(G::AbyssalPlain, 0.0, 1.0), CrustType::Continental, &mut w);
        assert!(sea == CrustType::Oceanic && (f64::from(km) - crate::OCEAN_KM).abs() < 0.1, "{km} km");
        assert_eq!(one(row(G::VolcanicArc, 6.0, 1.0), CrustType::Oceanic, &mut w).0, CrustType::Oceanic, "an island arc");
    }
}
