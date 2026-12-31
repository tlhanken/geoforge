//! The waters on a map by name: the world's rivers where they cross it, its lakes and its seas, and
//! which of them a place stands by.

use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_local_country::here::Here;
use geoforge_local_terrain::Terrain;
use geoforge_local_terrain::Water;
use geoforge_local_terrain::guide::{Guide, Reach};
use geoforge_local_terrain::window::Window;
use geoforge_names::Naming;
use geoforge_products::surface::{FeatureKind, waters_by};
use std::collections::{BTreeMap, VecDeque};

/// A place stands by the water within this of it, km.
const BY_KM: f64 = 1.0;

/// A stretch of water, upstream to down: each point in cells from the north-west corner of the window,
/// and its flow there, m³/s.
pub type Run = Vec<(f64, f64, f64)>;

/// A river on the map.
pub struct River {
    pub name: String,
    pub runs: Vec<Run>,
    /// Its greatest flow on the map, m³/s.
    pub flow_m3_s: f64,
}

/// A lake, or what a map shows of a sea.
pub struct Sheet {
    /// With what it is: `Lake Orm`, `Pudas Sea`.
    pub name: String,
    /// As it is spoken of within a line.
    pub spoken: String,
    pub kind: FeatureKind,
    /// Its cell farthest from any shore and from the map's edge, where its name goes.
    pub middle: usize,
    /// How far that is, km.
    pub deep_km: f64,
}

/// The world's rivers where they cross the window, each named by those who live at its end.
pub(crate) fn rivers(here: &Here<'_>, guide: &Guide<'_>, w: &Window) -> Vec<River> {
    let mut by: BTreeMap<Cell, Vec<Run>> = BTreeMap::new();
    for course in &guide.courses {
        let spots = course.reaches.iter().map(|r: &Reach| {
            let (x, y) = w.position(r.at);
            (x, y, r.flow_m3_s)
        });
        let on = |p: &(f64, f64, f64)| p.0 >= -4.0 && p.1 >= -4.0 && p.0 < w.width as f64 + 4.0 && p.1 < w.height as f64 + 4.0;
        let spots: Vec<_> = spots.collect();
        by.entry(course.river).or_default().extend(spots.chunk_by(|a, b| on(a) && on(b)).filter(|run| run.len() > 1).map(<[_]>::to_vec));
    }
    // The great ones have their names on the world's map already.
    let great: BTreeMap<Cell, &str> = here.products.features().into_iter().flat_map(|t| t.rows.values()).filter_map(|f| Some((*f.course.first()?, f.name.as_str()))).collect();
    let named = by.into_iter().filter(|(_, runs)| !runs.is_empty()).map(|(c, runs)| {
        // Whoever holds the map's end of it names it, so it is one name on every map.
        let culture = here.products.cultures().and_then(|p| p.owner_of(c));
        let name = great.get(&c).map_or_else(|| here.name(culture, Naming::River, here.of_cell(b"river", c)), ToString::to_string);
        let flow_m3_s = runs.iter().flatten().map(|p| p.2).fold(0.0, f64::max);
        River { name, runs, flow_m3_s }
    });
    let mut out: Vec<River> = named.collect();
    out.sort_by(|a, b| b.flow_m3_s.total_cmp(&a.flow_m3_s));
    out
}

/// The lakes and the named seas in a window's part shown, the broadest first, and which each cell is of.
pub(crate) fn sheets(here: &Here<'_>, t: &Terrain) -> (Vec<Sheet>, Vec<Option<usize>>) {
    let w = &t.window;
    let mut known: BTreeMap<(Cell, bool), Option<(Key, FeatureKind)>> = BTreeMap::new();
    let mut of: Vec<Option<(Key, FeatureKind)>> = vec![None; w.len()];
    for i in (0..w.len()).filter(|&i| w.shown(i) && matches!(t.water[i], Water::Sea | Water::Lake)) {
        let (c, lake) = (here.grid.locate(w.middle(i)), t.water[i] == Water::Lake);
        of[i] = *known.entry((c, lake)).or_insert_with(|| if lake { lake_at(here, c) } else { sea_at(here, c) });
    }
    let depth = depths(w, &of);
    let mut deepest: BTreeMap<(Key, FeatureKind), usize> = BTreeMap::new();
    for (i, k) in of.iter().enumerate().filter_map(|(i, k)| Some((i, (*k)?))) {
        let at = deepest.entry(k).or_insert(i);
        if depth[i] > depth[*at] {
            *at = i;
        }
    }
    let mut named: Vec<_> = deepest.into_iter().map(|(k, i)| (k, sheet(here, k, i, f64::from(depth[i]) * w.cell_km))).collect();
    named.sort_by(|a, b| b.1.deep_km.total_cmp(&a.1.deep_km));
    let place: BTreeMap<_, usize> = named.iter().enumerate().map(|(n, s)| (s.0, n)).collect();
    (named.into_iter().map(|s| s.1).collect(), of.into_iter().map(|k| place.get(&k?).copied()).collect())
}

/// The lake whose water spreads over world cell `c`: its own, or one beside it.
fn lake_at(here: &Here<'_>, c: Cell) -> Option<(Key, FeatureKind)> {
    let lakes = here.products.lakes()?;
    std::iter::once(c).chain(here.grid.neighbors(c).iter()).find_map(|n| lakes.owner_of(n)).map(|k| (k, FeatureKind::Lake))
}

fn sea_at(here: &Here<'_>, c: Cell) -> Option<(Key, FeatureKind)> {
    let named = here.products.features()?;
    let sea = waters_by(named, here.grid, c).into_iter().find(|f| !matches!(f.kind, FeatureKind::River | FeatureKind::Lake))?;
    named.rows.iter().find(|(_, f)| std::ptr::eq(*f, sea)).map(|(k, f)| (*k, f.kind))
}

/// How many cells each is from the nearest that is not of the same water.
fn depths(w: &Window, of: &[Option<(Key, FeatureKind)>]) -> Vec<u32> {
    let beside = |i: usize| {
        let (x, y) = (i % w.width, i / w.width);
        [(x > 0).then(|| i - 1), (x + 1 < w.width).then(|| i + 1), (y > 0).then(|| i - w.width), (y + 1 < w.height).then(|| i + w.width)].into_iter().flatten()
    };
    let mut depth = vec![0; of.len()];
    let edge = |i: &usize| of[*i].is_some() && beside(*i).any(|n| of[n] != of[*i]);
    let mut next: VecDeque<usize> = (0..of.len()).filter(edge).collect();
    next.iter().for_each(|&i| depth[i] = 1);
    while let Some(i) = next.pop_front() {
        for n in beside(i).filter(|&n| of[n].is_some()) {
            if depth[n] == 0 {
                depth[n] = depth[i] + 1;
                next.push_back(n);
            }
        }
    }
    depth
}

fn sheet(here: &Here<'_>, (key, kind): (Key, FeatureKind), middle: usize, deep_km: f64) -> Sheet {
    let named = here.products.features();
    if kind != FeatureKind::Lake {
        let f = named.and_then(|t| t.get(key));
        return Sheet { name: f.map(|f| f.titled()).unwrap_or_default(), spoken: f.map(|f| f.spoken()).unwrap_or_default(), kind, middle, deep_km };
    }
    // A great lake has its name on the world's map; a lesser one is named by who lives at its first cell.
    let first = here.products.lakes().and_then(|l| here.grid.cells().find(|&c| l.owner_of(c) == Some(key))).unwrap_or_default();
    let great = named.into_iter().flat_map(|t| t.rows.values()).find(|f| f.kind == FeatureKind::Lake && f.covers(first));
    let name = great.map_or_else(
        || {
            let culture = here.products.cultures().and_then(|p| std::iter::once(first).chain(here.grid.neighbors(first).iter()).find_map(|c| p.owner_of(c)));
            format!("Lake {}", here.name(culture, Naming::Word, here.of_cell(b"lake", first)))
        },
        |f| f.titled(),
    );
    Sheet { spoken: name.clone(), name, kind, middle, deep_km }
}

/// The named waters a place in `cell` stands by, as they are spoken of: the greatest river, then the
/// lakes and seas.
pub(crate) fn by(cell: usize, w: &Window, rivers: &[River], sheets: &[Sheet], of: &[Option<usize>]) -> Vec<String> {
    let (x, y, reach) = ((cell % w.width) as f64 + 0.5, (cell / w.width) as f64 + 0.5, BY_KM / w.cell_km);
    let near = |p: &(f64, f64, f64)| (p.0 - x).hypot(p.1 - y) <= reach.max(1.5);
    let mut out: Vec<String> = rivers.iter().find(|r| r.runs.iter().flatten().any(near)).map(|r| format!("the River {}", r.name)).into_iter().collect();
    let r = reach.ceil() as usize;
    let (cx, cy) = (cell % w.width, cell / w.width);
    let about = (cy.saturating_sub(r)..=(cy + r).min(w.height - 1)).flat_map(|y| (cx.saturating_sub(r)..=(cx + r).min(w.width - 1)).map(move |x| y * w.width + x));
    let met: std::collections::BTreeSet<usize> = about.filter_map(|i| of[i]).collect();
    out.extend(met.into_iter().map(|s| sheets[s].spoken.clone()));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::seed::Seed;
    use geoforge_core::shapes::{Field, Partition, Table};
    use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
    use geoforge_products::ProductData;
    use geoforge_products::surface::Lake;

    /// A lake put in the middle of a made world's most crowded country has one name on every map.
    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-006"))]
    fn a_lake_has_one_name_on_every_map() {
        let dir = std::env::temp_dir().join(format!("geoforge-local-waters-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let grid = GridSpec::Equirect { width: 128, height: 64 };
        let new = NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: Seed(5), grid, body: Some(geoforge_body::Archetype::Earth.context(Key(1), "Earth")), system: None, focus: None };
        let mut world = pipe::create_world(&dir, &new).unwrap();
        pipe::generate(&mut world, &GenerateOptions::default(), |_| {}).unwrap();
        let mut w = world.snapshot().unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let people = &w.products.population().unwrap().values;
        let cell = w.grid.cells().max_by(|&a, &b| people[a as usize].total_cmp(&people[b as usize])).unwrap();
        let lake = Lake { surface_elevation_m: 50.0, endorheic: false };
        let owner = Field::from_values(w.grid.spec(), w.grid.cells().map(|c| u32::from(c == cell)).collect());
        w.products.insert(ProductData::Lakes(Partition { owner, table: Table { rows: [(Key(1), lake)].into() } }));
        let (seed, middle) = (world.manifest.root_seed, w.grid.center(cell).to_lat_lon());
        let on = |lon: f64| {
            let guide = Guide::read(&w.products, &w.grid, &w.body, seed).unwrap();
            let here = Here::read(&w.products, &w.grid, &w.body, seed).unwrap();
            let window = Window::new((middle.lat_deg, lon), 200.0, 4.0, w.body.exterior.radius_km).unwrap();
            let terrain = Terrain::make(&guide, window);
            let (sheets, of) = sheets(&here, &terrain);
            let k = sheets.iter().position(|s| s.kind == FeatureKind::Lake).unwrap();
            assert_eq!(of[sheets[k].middle], Some(k));
            assert_eq!(by(sheets[k].middle, &terrain.window, &[], &sheets, &of), [sheets[k].spoken.clone()]);
            sheets[k].name.clone()
        };
        let name = on(middle.lon_deg);
        assert!(name.starts_with("Lake ") && name.len() > 6 && name == on(middle.lon_deg + 0.4), "{name}");
    }
}
