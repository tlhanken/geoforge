//! Names for what the land and the water are made of: oceans and seas, continents and islands,
//! mountains, lakes and great rivers, each named by the people who live by it.
//!
//! Water and land are split at their narrows and heights where they sink (`split`); rivers are
//! followed from the mouth up (`courses`).

mod courses;
mod split;

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, cells_within};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::Table;
use geoforge_people::People;
use geoforge_products::surface::{Feature, FeatureKind};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_states::Names;
use geoforge_surface_common::blur::blur_km;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Those who live this near a sea or mountains live by them, km.
const BESIDE_KM: f64 = 100.0;
/// Relief is taken over about this far to find mountains, km.
const RANGE_KM: f64 = 50.0;
/// Parts no broader than this, from the edge to the middle, are never their own, km.
const SHALLOW_KM: f64 = 60.0;
const SHALLOW_RANGE_KM: f64 = 40.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct FeaturesParams {
    /// A sea is its own where the way out is narrower than this share of its breadth.
    pub sea_narrows: f64,
    /// The same for land.
    pub land_narrows: f64,
    /// The same for mountains.
    pub range_narrows: f64,
    /// Ground that rises and falls this much within 20 km is mountains, m.
    pub mountain_relief_m: f64,
    /// Water from this size on is an ocean, km².
    pub ocean_km2: f64,
    /// Land from this size on is a continent, km².
    pub continent_km2: f64,
    /// The least that is named, km².
    pub sea_km2: f64,
    pub island_km2: f64,
    pub range_km2: f64,
    pub lake_km2: f64,
    /// The least river that is named, m³/s at its mouth, and km long.
    pub river_m3_s: f64,
    pub river_km: f64,
}

impl Default for FeaturesParams {
    fn default() -> Self {
        Self {
            sea_narrows: 0.8,
            land_narrows: 0.2,
            range_narrows: 0.7,
            mountain_relief_m: 400.0,
            ocean_km2: 14e6,
            continent_km2: 3e6,
            sea_km2: 1e5,
            island_km2: 1e4,
            range_km2: 2e4,
            lake_km2: 1000.0,
            river_m3_s: 300.0,
            river_km: 200.0,
        }
    }
}

pub struct Features;

impl Generator for Features {
    type Params = FeaturesParams;
    const NAME: &'static str = "features";
    const VERSION: u32 = 1;
    const LAYER: LayerId = LayerId::Names;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Relief, ProductId::Biome, ProductId::Lakes, ProductId::Rivers, ProductId::Cultures, ProductId::Population]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        People::applies(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &FeaturesParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.features().is_none() {
            let found = found(ctx, inputs, p)?;
            out.insert(ProductData::Features(named(ctx, inputs, found)?));
        }
        Ok(out)
    }
}

/// What is found on a map and not named yet.
struct Found {
    kind: FeatureKind,
    size: f64,
    /// Ascending, but a river's from its mouth up.
    cells: Vec<Cell>,
    /// Where its name goes.
    middle: Cell,
}

impl Found {
    /// The same for as long as it keeps its first cell, or a river its mouth.
    fn key(&self) -> Key {
        // A river's mouth lies in another's cells, or in a range's.
        let group = match self.kind {
            FeatureKind::Ocean | FeatureKind::Sea => 1,
            FeatureKind::Continent | FeatureKind::Island => 2,
            FeatureKind::Mountains => 3,
            FeatureKind::Lake => 4,
            FeatureKind::River => 5,
        };
        Key((group << 32) | u64::from(self.cells[0]))
    }
}

/// The land, water and heights of a world, taken apart.
fn found(ctx: &RunContext<'_>, p: &Products, params: &FeaturesParams) -> Result<Vec<Found>, Error> {
    let missing = Error::MissingInput;
    let biome = p.biome().ok_or(missing(ProductId::Biome))?;
    let relief = &p.relief().ok_or(missing(ProductId::Relief))?.values;
    let lakes = p.lakes().ok_or(missing(ProductId::Lakes))?;
    let rivers = p.rivers().ok_or(missing(ProductId::Rivers))?;
    let (grid, km) = (ctx.grid, ctx.radius_km());
    let sea: Vec<bool> = grid.cells().map(|c| biome.row_at(c).is_some_and(|b| b.slug == "ocean")).collect();
    let land: Vec<bool> = sea.iter().map(|s| !s).collect();
    let rough = roughness(ctx, relief, &land);
    let high: Vec<bool> = rough.iter().map(|&r| r > params.mountain_relief_m).collect();

    let mut out = Vec::new();
    let mut parts = |inside: &[bool], narrows: f64, shallow_km: f64, least: f64, kind: &dyn Fn(f64) -> FeatureKind| {
        let depth = split::depth(grid, inside);
        let part = split::split(grid, inside, &depth, narrows, shallow_km / km);
        let mut of: BTreeMap<Cell, Vec<Cell>> = BTreeMap::new();
        for (c, middle) in part.iter().enumerate().filter_map(|(c, p)| Some((c as Cell, (*p)?))) {
            of.entry(middle).or_default().push(c);
        }
        let sized = of.into_iter().map(|(middle, cells)| (area_km2(ctx, &cells), middle, cells));
        out.extend(sized.filter(|s| s.0 >= least).map(|(size, middle, cells)| Found { kind: kind(size), size, cells, middle }));
    };
    let or = |size: f64, least: f64, great, small| if size >= least { great } else { small };
    parts(&sea, params.sea_narrows, SHALLOW_KM, params.sea_km2, &|s| or(s, params.ocean_km2, FeatureKind::Ocean, FeatureKind::Sea));
    parts(&land, params.land_narrows, SHALLOW_KM, params.island_km2, &|s| or(s, params.continent_km2, FeatureKind::Continent, FeatureKind::Island));
    parts(&high, params.range_narrows, SHALLOW_RANGE_KM, params.range_km2, &|_| FeatureKind::Mountains);
    for cells in lakes.cells_by_owner().into_values() {
        let size = area_km2(ctx, &cells);
        if size >= params.lake_km2 {
            out.push(Found { kind: FeatureKind::Lake, size, middle: middle(grid, &cells), cells });
        }
    }
    for r in courses::rivers(grid, rivers) {
        if r.flow_m3_s >= params.river_m3_s && r.long * km >= params.river_km {
            // Named by its lower course, where it is greatest.
            out.push(Found { kind: FeatureKind::River, size: r.flow_m3_s, middle: r.cells[r.cells.len() / 3], cells: r.cells });
        }
    }
    Ok(out)
}

fn area_km2(ctx: &RunContext<'_>, cells: &[Cell]) -> f64 {
    cells.iter().map(|&c| ctx.grid.area_sr(c)).sum::<f64>() * ctx.radius_km().powi(2)
}

/// The cell of `cells` nearest their middle.
fn middle(grid: &dyn Grid, cells: &[Cell]) -> Cell {
    let to = UnitVec3::centroid(cells.iter().map(|&c| grid.center(c)));
    let near = |c: &Cell| to.map_or(0.0, |m| m.dot(grid.center(*c)));
    cells.iter().copied().max_by(|a, b| near(a).total_cmp(&near(b)).then(b.cmp(a))).unwrap_or(0)
}

/// How rough the land about each cell is, m: the relief of land alone, evened out as it is felt, by
/// how many times greater one is than another.
fn roughness(ctx: &RunContext<'_>, relief: &[f32], land: &[bool]) -> Vec<f64> {
    let blurred = |of: &dyn Fn(usize) -> f64| blur_km(ctx.grid, &(0..land.len()).map(|c| if land[c] { of(c) } else { 0.0 }).collect::<Vec<_>>(), RANGE_KM, ctx.radius_km());
    let (sum, share) = (blurred(&|c| f64::from(relief[c].max(1.0)).ln()), blurred(&|_| 1.0));
    (0..land.len()).map(|c| if land[c] { (sum[c] / share[c].max(0.05)).exp() } else { 0.0 }).collect()
}

/// Give each its name, the greatest of each kind first.
fn named(ctx: &RunContext<'_>, p: &Products, mut found: Vec<Found>) -> Result<Table<Feature>, Error> {
    let density = &p.population().ok_or(Error::MissingInput(ProductId::Population))?.values;
    let cultures = p.cultures().ok_or(Error::MissingInput(ProductId::Cultures))?;
    let names = Names::read(ctx, p)?;
    let seed = ctx.seed(ProductId::Features);
    found.sort_by(|a, b| a.kind.cmp(&b.kind).then(b.size.total_cmp(&a.size)).then(a.key().cmp(&b.key())));
    let mut used = BTreeSet::new();
    let mut out = Table::new();
    for f in found {
        let mut folk: BTreeMap<Key, f64> = BTreeMap::new();
        for c in beside(ctx, &f) {
            if let Some(k) = cultures.owner_of(c).filter(|_| density[c as usize] > 0.0) {
                *folk.entry(k).or_default() += f64::from(density[c as usize]) * ctx.grid.area_sr(c);
            }
        }
        let culture = folk.into_iter().max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))).map(|m| m.0);
        let key = f.key();
        let at = ctx.grid.center(f.middle).to_lat_lon();
        let name = names.word(culture, seed.child_u64(b"feature", key.0), &mut used, str::to_string);
        let (cells, course) = if f.kind == FeatureKind::River { (Vec::new(), f.cells) } else { (runs(&f.cells), Vec::new()) };
        out.insert(key, Feature { name, kind: f.kind, culture, size: f.size, lat_deg: at.lat_deg, lon_deg: at.lon_deg, cells, course });
    }
    Ok(out)
}

/// Where those who live by it live: on it, or for a sea and mountains round about.
fn beside(ctx: &RunContext<'_>, f: &Found) -> Vec<Cell> {
    if matches!(f.kind, FeatureKind::Continent | FeatureKind::Island | FeatureKind::River) {
        return f.cells.clone();
    }
    let on = |c: Cell| f.cells.binary_search(&c).is_ok();
    let edge: Vec<Cell> = f.cells.iter().copied().filter(|&c| ctx.grid.neighbors(c).iter().any(|n| !on(n))).collect();
    let mut out = cells_within(ctx.grid, &edge, BESIDE_KM / ctx.radius_km(), |c| !on(c));
    out.retain(|&c| !on(c));
    out.extend(&f.cells);
    out
}

/// Ascending cells as runs: where each starts, and how many follow on.
fn runs(cells: &[Cell]) -> Vec<[u32; 2]> {
    cells.chunk_by(|a, b| a + 1 == *b).map(|run| [run[0], run.len() as u32]).collect()
}
