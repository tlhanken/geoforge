//! Names for what the land and the water are made of: oceans and seas, continents and islands,
//! gulfs, mountains, deserts, plains and forests, lakes and great rivers, each named by the people who live by it.
//!
//! Water and land are split at their narrows and heights where they sink (`split`); rivers are
//! followed from the mouth up (`courses`); gulfs are looked for along the oceans' shores (`gulfs`),
//! and deserts, plains and forests by what grows (`country`).

mod country;
mod courses;
mod gulfs;
mod split;

use country::Country;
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
use rayon::prelude::*;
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
    /// The least that is named, km². What is less belongs to the sea or land it opens to.
    pub sea_km2: f64,
    pub island_km2: f64,
    pub range_km2: f64,
    /// For a sea that opens to no other too.
    pub lake_km2: f64,
    pub gulf_km2: f64,
    pub desert_km2: f64,
    pub plains_km2: f64,
    pub forest_km2: f64,
    /// Deserts, plains and forests are parted where the way between is narrower than this share.
    pub country_narrows: f64,
    /// A gulf is ocean with land in at least this share of the ways one can look, within so many km.
    pub gulf_closed: f64,
    pub gulf_reach_km: f64,
    /// Land no rougher than this is level, m.
    pub level_relief_m: f64,
    /// Woods with more people than this are fields by now, people per km².
    pub cleared_per_km2: f64,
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
            gulf_km2: 1e5,
            desert_km2: 1e5,
            plains_km2: 2e5,
            forest_km2: 2e5,
            country_narrows: 0.7,
            gulf_closed: 0.62,
            gulf_reach_km: 1200.0,
            level_relief_m: 120.0,
            cleared_per_km2: 10.0,
            river_m3_s: 300.0,
            river_km: 200.0,
        }
    }
}

pub struct Features;

impl Generator for Features {
    type Params = FeaturesParams;
    const NAME: &'static str = "features";
    const VERSION: u32 = 3;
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
            FeatureKind::Gulf => 6,
            FeatureKind::Desert | FeatureKind::Plains | FeatureKind::Forest => 7,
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

    let country = Country::of(ctx, p, params, &land, &rough)?;
    let plain = |inside, narrows, least, kind| Sort { inside, narrows, shallow_km: SHALLOW_KM, least, alone: least, joins: false, kind, great: None };
    let sorts = [
        Sort { great: Some((params.ocean_km2, FeatureKind::Ocean)), alone: params.lake_km2, joins: true, ..plain(&sea, params.sea_narrows, params.sea_km2, FeatureKind::Sea) },
        Sort { great: Some((params.continent_km2, FeatureKind::Continent)), joins: true, ..plain(&land, params.land_narrows, params.island_km2, FeatureKind::Island) },
        Sort { shallow_km: SHALLOW_RANGE_KM, ..plain(&high, params.range_narrows, params.range_km2, FeatureKind::Mountains) },
        plain(&country.desert, params.country_narrows, params.desert_km2, FeatureKind::Desert),
        plain(&country.plains, params.country_narrows, params.plains_km2, FeatureKind::Plains),
        plain(&country.forest, params.country_narrows, params.forest_km2, FeatureKind::Forest),
    ];
    let mut out: Vec<Found> = sorts.par_iter().flat_map(|s| s.parts(ctx)).collect();
    let mut open = vec![false; sea.len()];
    out.iter().filter(|f| f.kind == FeatureKind::Ocean).flat_map(|f| &f.cells).for_each(|&c| open[c as usize] = true);
    let gulf = gulfs::within(grid, &sea, &open, params.gulf_closed, params.gulf_reach_km / km)?;
    out.extend(plain(&gulf, params.sea_narrows, params.gulf_km2, FeatureKind::Gulf).parts(ctx));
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

/// Ground or water of one kind, to be taken apart at its narrows.
struct Sort<'a> {
    inside: &'a [bool],
    narrows: f64,
    shallow_km: f64,
    /// The least that has an entry, km².
    least: f64,
    /// The least that has one where it opens to no other part, km².
    alone: f64,
    /// Whether a lesser part belongs to the one it opens to.
    joins: bool,
    kind: FeatureKind,
    /// From what size on it is another kind.
    great: Option<(f64, FeatureKind)>,
}

impl Sort<'_> {
    fn parts(&self, ctx: &RunContext<'_>) -> Vec<Found> {
        let depth = split::depth(ctx.grid, self.inside);
        let part = split::split(ctx.grid, self.inside, &depth, self.narrows, self.shallow_km / ctx.radius_km());
        let mut of: BTreeMap<Cell, Vec<Cell>> = BTreeMap::new();
        for (c, middle) in part.iter().enumerate().filter_map(|(c, p)| Some((c as Cell, (*p)?))) {
            of.entry(middle).or_default().push(c);
        }
        let mut open = BTreeSet::new();
        if self.joins {
            open = self.join(ctx, &part, &mut of);
        }
        let sized = of.into_iter().map(|(middle, cells)| (area_km2(ctx, &cells), middle, cells));
        let kind = |size: f64| self.great.filter(|g| size >= g.0).map_or(self.kind, |g| g.1);
        let least = |middle: Cell| if open.contains(&middle) { self.least } else { self.alone };
        sized.filter(|s| s.0 >= least(s.1)).map(|(size, middle, cells)| Found { kind: kind(size), size, cells, middle }).collect()
    }

    /// Give each part too small for an entry to the one it shares most of its edge with, the least first.
    /// Returns those of any size that open to another.
    fn join(&self, ctx: &RunContext<'_>, part: &[Option<Cell>], of: &mut BTreeMap<Cell, Vec<Cell>>) -> BTreeSet<Cell> {
        let mut edges: BTreeMap<Cell, BTreeMap<Cell, u32>> = BTreeMap::new();
        for (c, own) in part.iter().enumerate().filter_map(|(c, p)| Some((c as Cell, (*p)?))) {
            for other in ctx.grid.neighbors(c).iter().filter_map(|n| part[n as usize]).filter(|&o| o != own) {
                *edges.entry(own).or_default().entry(other).or_default() += 1;
            }
        }
        let mut small: Vec<(f64, Cell)> = of.iter().map(|(&m, cells)| (area_km2(ctx, cells), m)).filter(|s| s.0 < self.least).collect();
        small.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (_, m) in small {
            // Others may have joined it since.
            if area_km2(ctx, &of[&m]) >= self.least {
                continue;
            }
            let Some(into) = edges.get(&m).and_then(|e| e.iter().max_by_key(|(k, n)| (**n, std::cmp::Reverse(**k)))).map(|e| *e.0) else { continue };
            let cells = of.remove(&m).unwrap_or_default();
            let to = of.entry(into).or_default();
            to.extend(cells);
            to.sort_unstable();
            for (other, n) in edges.remove(&m).unwrap_or_default() {
                if let Some(e) = edges.get_mut(&other) {
                    e.remove(&m);
                    if other != into {
                        *e.entry(into).or_default() += n;
                    }
                }
                if other != into {
                    *edges.entry(into).or_default().entry(other).or_default() += n;
                }
            }
        }
        edges.into_iter().filter(|(_, e)| !e.is_empty()).map(|e| e.0).collect()
    }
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
    if matches!(f.kind, FeatureKind::Continent | FeatureKind::Island | FeatureKind::River | FeatureKind::Plains) {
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
