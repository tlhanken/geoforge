//! Geologic provinces of a rigid lid.
//!
//! The base is the crust's split: cratered highlands and volcanic plains (tesserae instead of
//! highlands on an episodic lid, cratered ice on a frozen body). On top, in order of age: impact basins (the largest
//! craters, more on older ground), volcanic rises with shield volcanoes, rifts radiating from
//! the largest rise, and, on an episodic lid, coronae. Each feature is a province row with
//! its centre (`anchor`), size (`width_km`) and strength (`intensity`), so the elevation
//! layer can draw it and an editor can move or resize it.

use super::landforms::{BASIN_MIN_KM, craters};
use geoforge_body::BodyContext;
use geoforge_body::{EARTH_MASS_KG, Species, TectonicRegime};
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, cells_within, components};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Event, EventKind, Field, Partition, Place, Table, Timeline};
use geoforge_lithology::{self as lithology, RockDef};
use geoforge_products::surface::{CrustType, GeologicProvince as G, Province};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::preconditions;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

/// Counts `None` = chosen from the body's mass and regime.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct LidGeologyParams {
    /// Broad volcanic rises (Tharsis, Elysium; Beta and Atla Regio).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volcanic_rises: Option<u32>,
    pub shields_per_rise: u32,
    /// Rift valleys (Valles Marineris; Venus's chasmata).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rifts: Option<u32>,
    /// Coronae (episodic lids only by default).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coronae: Option<u32>,
    /// Rocks added to the built-in catalog (see [`RockDef`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub extra_rocks: Vec<RockDef>,
}

impl Default for LidGeologyParams {
    fn default() -> Self {
        Self { volcanic_rises: None, shields_per_rise: 3, rifts: None, coronae: None, extra_rocks: Vec::new() }
    }
}

/// Feature counts for a body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    rises: u32,
    rifts: u32,
    coronae: u32,
}

impl LidGeologyParams {
    fn counts(&self, body: &BodyContext) -> Counts {
        // Long-lived mantle plumes need a big body: Mars has two rises; Mercury and the Moon
        // cooled too fast and have none.
        let mass = body.exterior.mass_kg / EARTH_MASS_KG;
        let episodic = body.interior.regime == TectonicRegime::Episodic;
        let rises = if episodic {
            (10.0 * mass).round().min(12.0)
        } else if mass < 0.07 {
            0.0
        } else {
            (20.0 * mass).round().min(4.0)
        } as u32;
        let rises = self.volcanic_rises.unwrap_or(rises);
        let rifts = self.rifts.unwrap_or(if episodic { rises.min(3) } else { rises.min(1) });
        let area_venus = 4.6e8;
        let coronae = self.coronae.unwrap_or(if episodic { (40.0 * body.surface_area_km2() / area_venus).round() as u32 } else { 0 });
        Counts { rises, rifts, coronae }
    }
}

pub struct LidGeology;

/// Provinces being painted, later ones over earlier ones.
pub(crate) struct Painter<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub owner: Vec<u32>,
    pub table: Table<Province>,
    pub events: Table<Event>,
}

impl<'a> Painter<'a> {
    pub(crate) fn new(grid: &'a dyn Grid, radius_km: f64) -> Self {
        Self { grid, radius_km, owner: vec![0; grid.len()], table: Table::new(), events: Table::new() }
    }

    /// The painted provinces, emptied of rows that lost every cell.
    pub(crate) fn finish(self) -> (Partition<Province>, Timeline) {
        let mut pv = Partition { owner: Field::from_values(self.grid.spec(), self.owner), table: self.table };
        pv.prune();
        (pv, Timeline { events: self.events })
    }

    pub(crate) fn province(kind: G, width_km: f64, intensity: f64, age_ma: f64, anchor: Option<UnitVec3>) -> Province {
        Province { kind, elevation_intensity: 0.0, roughness: 0.0, width_km, intensity, convergence_rate_cm_yr: 0.0, boundary: None, age_ma, anchor }
    }

    pub(crate) fn add(&mut self, prov: Province, cells: &[Cell], event: Option<EventKind>) -> Key {
        let key = Key(self.table.rows.len() as u64 + 1);
        for &c in cells {
            self.owner[c as usize] = key.0 as u32;
        }
        if let Some(kind) = event {
            let t_ma = prov.age_ma;
            let magnitude = prov.width_km;
            self.events
                .insert(Key(self.events.rows.len() as u64 + 1), Event { t_ma, kind, at: Place::Entity { product: ProductId::Provinces, key }, magnitude, causes: Vec::new(), note: String::new() });
        }
        self.table.insert(key, prov);
        key
    }

    /// Cells within `radius_km` of `at`.
    pub(crate) fn disk(&self, at: UnitVec3, radius_km: f64) -> Vec<Cell> {
        let r = (radius_km / self.radius_km).max(self.grid.spacing_rad() * 0.5);
        cells_within(self.grid, &[self.grid.locate(at)], r, |_| true)
    }

    /// A circular feature.
    pub(crate) fn circle(&mut self, kind: G, at: UnitVec3, radius_km: f64, intensity: f64, age_ma: f64, event: Option<EventKind>) {
        let cells = self.disk(at, radius_km);
        self.add(Self::province(kind, 2.0 * radius_km, intensity, age_ma, Some(at)), &cells, event);
    }
}

/// A random point at least `min_sep_rad` from every point in `taken` (best of a few tries).
pub(crate) fn spaced_point(rng: &mut StdRng, taken: &[(UnitVec3, f64)], radius_rad: f64) -> UnitVec3 {
    let mut best = (UnitVec3::from_lat_lon(0.0, 0.0), f64::NEG_INFINITY);
    for _ in 0..40 {
        let p = UnitVec3::from_lat_lon(rng.r#gen::<f64>().mul_add(2.0, -1.0).asin().to_degrees(), rng.gen_range(-180.0..180.0));
        let gap = taken.iter().map(|(q, r)| p.angle_to(*q) - r - radius_rad).fold(f64::INFINITY, f64::min);
        if gap > 0.0 {
            return p;
        }
        if gap > best.1 {
            best = (p, gap);
        }
    }
    best.0
}

impl Generator for LidGeology {
    type Params = LidGeologyParams;
    const NAME: &'static str = "lid_geology";
    const VERSION: u32 = 2;
    const LAYER: LayerId = LayerId::Geology;

    fn needs() -> &'static [ProductId] {
        &[ProductId::CrustType, ProductId::CrustAge]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        preconditions::rigid_lid(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &LidGeologyParams) -> Result<Products, Error> {
        let grid = ctx.grid;
        let crust = &inputs.crust_type().ok_or(Error::MissingInput(ProductId::CrustType))?.values;
        let age = &inputs.crust_age().ok_or(Error::MissingInput(ProductId::CrustAge))?.values;
        let mut out = Products::new();

        let provinces = match inputs.provinces() {
            Some(pv) => pv.clone(),
            None => {
                let (pv, events) = build(ctx, crust, age, p);
                if inputs.geology_events().is_none() {
                    out.insert(ProductData::GeologyEvents(events));
                }
                out.insert(ProductData::Provinces(pv.clone()));
                pv
            }
        };
        if inputs.lithology().is_none() || inputs.rock_age().is_none() {
            let catalog = lithology::Catalog::new(&p.extra_rocks)?;
            let (lith, rock_age) = lithology::build(grid, &provinces, crust, Some(age), ctx.seed(ProductId::Lithology).value(), &catalog);
            if inputs.lithology().is_none() {
                out.insert(ProductData::Lithology(lith));
            }
            if inputs.rock_age().is_none() {
                out.insert(ProductData::RockAge(Field::from_values(grid.spec(), rock_age)));
            }
        }
        if inputs.blocks().is_none() {
            out.insert(ProductData::Blocks(geoforge_geology::blocks::lid(grid, ctx.body.epoch.system_age_gyr * 1000.0)));
        }
        Ok(out)
    }
}

/// Paint the provinces and record their events.
fn build(ctx: &RunContext<'_>, crust: &[CrustType], age: &[f32], p: &LidGeologyParams) -> (Partition<Province>, Timeline) {
    let grid = ctx.grid;
    let body = ctx.body;
    let r = ctx.radius_km();
    let episodic = body.interior.regime == TectonicRegime::Episodic;
    let icy = body.interior.surface_shell().is_some_and(|s| s.composition.fraction(Species::Ice) > 0.5);
    let counts = p.counts(body);
    let mut lid = Lid { grid, r, age, episodic, rng: StdRng::seed_from_u64(ctx.seed(ProductId::Provinces).value()), paint: Painter::new(grid, r) };
    lid.regions(crust, icy);
    lid.impact_basins(ctx.seed(ProductId::Provinces).child(b"basins").value());
    let rises = lid.volcanic_rises(counts.rises);
    lid.rifts(counts.rifts, &rises);
    lid.coronae(counts.coronae);
    lid.shields(counts.rises, p.shields_per_rise, &rises);
    lid.paint.finish()
}

/// A rigid lid being painted, its features drawn in order from one stream.
struct Lid<'a> {
    grid: &'a dyn Grid,
    r: f64,
    age: &'a [f32],
    episodic: bool,
    rng: StdRng,
    paint: Painter<'a>,
}

impl Lid<'_> {
    fn mean_age(&self, cells: &[Cell]) -> f64 {
        cells.iter().map(|&c| f64::from(self.age[c as usize])).sum::<f64>() / cells.len().max(1) as f64
    }

    fn age_at(&self, at: UnitVec3) -> f64 {
        f64::from(self.age[self.grid.locate(at) as usize])
    }

    /// First, the crust's own regions.
    fn regions(&mut self, crust: &[CrustType], icy: bool) {
        let all: Vec<Cell> = self.grid.cells().collect();
        for high in [true, false] {
            let member = |c: Cell| (crust[c as usize] == CrustType::Continental) == high;
            for region in components(self.grid, &all, member) {
                let kind = match (high, self.episodic, icy) {
                    (true, _, true) => G::CrateredIce,
                    (true, true, false) => G::Tessera,
                    (true, false, false) => G::CrateredHighlands,
                    (false, ..) => G::VolcanicPlains,
                };
                let a = self.mean_age(&region);
                let width = (region.iter().map(|&c| self.grid.area_sr(c)).sum::<f64>()).sqrt() * self.r;
                self.paint.add(Painter::province(kind, width, 0.5, a, None), &region, None);
            }
        }
    }

    /// Impact basins, oldest (largest) first. The largest known (the Moon's South Pole–Aitken)
    /// is about 1.5 body radii across.
    fn impact_basins(&mut self, seed: u64) {
        let basins = craters(self.grid, self.age, self.r, BASIN_MIN_KM, 1.5 * self.r, seed);
        for b in &basins {
            let a = self.age_at(b.at) * self.rng.gen_range(0.9..1.0);
            self.paint.circle(G::ImpactBasin, b.at, b.diameter_km / 2.0, 1.0, a, Some(EventKind::ImpactBasin));
        }
    }

    /// Volcanic rises, each with shield volcanoes; the first is the largest. Returns each rise's
    /// centre and radius (radians).
    fn volcanic_rises(&mut self, count: u32) -> Vec<(UnitVec3, f64)> {
        let r = self.r;
        let mut rises: Vec<(UnitVec3, f64)> = Vec::new();
        for i in 0..count {
            let radius_km = if self.episodic {
                r * 0.12 * self.rng.gen_range(0.6..1.4)
            } else if i == 0 {
                r * 0.45 * self.rng.gen_range(0.8..1.1)
            } else {
                r * 0.2 * self.rng.gen_range(0.7..1.3)
            };
            let at = spaced_point(&mut self.rng, &rises, radius_km / r);
            let a = self.age_at(at).min(3700.0) * self.rng.gen_range(0.3..0.9);
            let intensity = self.rng.gen_range(0.6..1.0);
            self.paint.circle(G::VolcanicRise, at, radius_km, intensity, a, Some(EventKind::VolcanicRise));
            rises.push((at, radius_km / r));
        }
        rises
    }

    /// Rifts: from a rise's flank outward along a great circle.
    fn rifts(&mut self, count: u32, rises: &[(UnitVec3, f64)]) {
        let grid = self.grid;
        for i in 0..count as usize {
            let Some(&(centre, rise_rad)) = rises.get(i % rises.len().max(1)) else { break };
            let bearing = self.rng.gen_range(0.0..360.0);
            let start = centre.travel(bearing, rise_rad * 0.5);
            let length = self.rng.gen_range(0.6..1.0); // radians: 0.6–1.0 body radii
            let half_km = self.rng.gen_range(80.0..130.0);
            let steps = (length / grid.spacing_rad()).ceil().max(1.0) as usize;
            let spine: Vec<Cell> = (0..=steps).map(|k| grid.locate(start.travel(bearing, length * k as f64 / steps as f64))).collect();
            let cells = cells_within(grid, &spine, half_km / self.r, |_| true);
            let a = self.rng.gen_range(1500.0..3500.0_f64).min(f64::from(self.age[spine[0] as usize]));
            let intensity = self.rng.gen_range(0.6..1.0);
            self.paint.add(Painter::province(G::ContinentalRift, 2.0 * half_km, intensity, a, Some(start)), &cells, None);
        }
    }

    /// Coronae.
    fn coronae(&mut self, count: u32) {
        for _ in 0..count {
            let radius_km = self.rng.gen_range(80.0..300.0);
            let at = spaced_point(&mut self.rng, &[], 0.0);
            let a = self.age_at(at) * self.rng.gen_range(0.2..0.9);
            let intensity = self.rng.gen_range(0.5..1.0);
            self.paint.circle(G::Corona, at, radius_km, intensity, a, None);
        }
    }

    /// Shields: on their rises, plus a few scattered.
    fn shields(&mut self, count_rises: u32, per_rise: u32, rises: &[(UnitVec3, f64)]) {
        let scattered = count_rises / 2;
        for i in 0..count_rises * per_rise + scattered {
            let (at, rise_age) = match rises.get((i / per_rise.max(1)) as usize) {
                Some(&(c, rr)) if i < count_rises * per_rise => (c.travel(self.rng.gen_range(0.0..360.0), rr * 0.7 * self.rng.r#gen::<f64>().sqrt()), 3000.0),
                _ => (spaced_point(&mut self.rng, &[], 0.0), 2000.0),
            };
            let radius_km = self.rng.gen_range(80.0..300.0) * if self.episodic { 0.7 } else { 1.0 };
            let a = self.rng.gen_range(0.05..0.6) * rise_age;
            let intensity = self.rng.gen_range(0.4..1.0);
            self.paint.circle(G::ShieldVolcano, at, radius_km, intensity, a, None);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tectonics::{LidTectonics, LidTectonicsParams};
    use geoforge_body::Archetype;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::seed::Seed;

    fn run(a: Archetype) -> Products {
        let body = a.context(Key(1), a.slug());
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(5), body: &body, grid: &grid };
        let mut all = LidTectonics::run(&ctx, &Products::new(), &LidTectonicsParams::default()).unwrap();
        all.extend(LidGeology::run(&ctx, &all, &LidGeologyParams::default()).unwrap());
        all
    }

    fn kinds(pr: &Products) -> Vec<G> {
        pr.provinces().unwrap().table.rows.values().map(|p| p.kind).collect()
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-LID-LIDS-002"))]
    fn mars_moon_and_venus_differ() {
        let mars = run(Archetype::Mars);
        let k = kinds(&mars);
        assert!(k.contains(&G::CrateredHighlands) && k.contains(&G::VolcanicPlains));
        assert_eq!(k.iter().filter(|x| **x == G::VolcanicRise).count(), 2, "Tharsis and Elysium");
        assert!(k.contains(&G::ShieldVolcano) && k.contains(&G::ContinentalRift));
        assert!(k.contains(&G::ImpactBasin), "old ground keeps its basins");

        let moon = kinds(&run(Archetype::Moon));
        assert!(!moon.contains(&G::VolcanicRise) && !moon.contains(&G::ShieldVolcano));
        assert!(moon.iter().filter(|x| **x == G::ImpactBasin).count() >= 2);

        let venus = kinds(&run(Archetype::Venus));
        assert!(venus.contains(&G::Tessera) && venus.contains(&G::Corona));
        assert!(!venus.contains(&G::ImpactBasin) && !venus.contains(&G::CrateredHighlands), "young surface");

        // Lithology and rock ages come along, from the built-in catalog.
        let lith = mars.lithology().unwrap();
        lith.validate().unwrap();
        assert!(lith.owner.values.iter().all(|&o| o != 0));
        assert!(mars.rock_age().unwrap().values.iter().all(|a| (0.0..=4400.0).contains(a)));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-LID-LIDS-003"))]
    fn a_lid_is_one_block() {
        let b = run(Archetype::Mars);
        let blocks = b.blocks().unwrap();
        assert!(blocks.owner.values.iter().all(|&k| k == 1));
        let row = blocks.table.get(Key(1)).unwrap();
        assert_eq!(row.kind, geoforge_products::surface::BlockKind::Lid);
        assert!((row.age_ma - 4570.0).abs() < 1.0 && row.strength == 1.0, "{row:?}");
    }
}
