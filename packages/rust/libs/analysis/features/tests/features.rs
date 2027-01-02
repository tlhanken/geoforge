//! Seas, lands, mountains, open country, lakes and rivers on a small world made for it.

use geoforge_body::Archetype;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Edge, Field, Network, Partition, Table};
use geoforge_features::{Features, FeaturesParams};
use geoforge_products::surface::{BiomeClass, Culture, Feature, FeatureKind, Lake, Living, RiverNode, RiverReach, waters_by};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use std::collections::BTreeSet;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 360, height: 180 }.build().unwrap()
}

fn cell(g: &AnyGrid, lat: f64, lon: f64) -> Cell {
    g.locate(UnitVec3::from_lat_lon(lat, lon))
}

/// Two lands 40° across with a neck `neck` degrees broad between them, the western rough about its
/// middle and peopled by the West, the eastern by the East, and an island far off with nobody.
fn world(g: &AnyGrid, neck: f64) -> Products {
    let at = |c: Cell| (g.center(c).to_lat_lon().lat_deg, g.center(c).to_lat_lon().lon_deg);
    let within = |(lat, lon): (f64, f64), middle: (f64, f64), half: (f64, f64)| (lat - middle.0).abs() < half.0 && (lon - middle.1).abs() < half.1;
    let lone = |p| within(p, (0.0, 120.0), (4.0, 4.0));
    let land = |c: Cell| within(at(c), (0.0, -30.0), (20.0, 20.0)) || within(at(c), (0.0, 30.0), (20.0, 20.0)) || within(at(c), (0.0, 0.0), (neck / 2.0, 11.0)) || lone(at(c));
    let of = |f: &dyn Fn(Cell) -> f32| Field::from_values(g.spec(), g.cells().map(f).collect());
    let mut p = Products::new();
    p.insert(ProductData::Relief(of(&|c| if within(at(c), (0.0, -30.0), (6.0, 6.0)) { 1500.0 } else { 50.0 })));
    p.insert(ProductData::Population(of(&|c| if land(c) && !lone(at(c)) { 20.0 } else { 0.0 })));
    let biome = |slug: &str| BiomeClass { slug: slug.into(), name: slug.into(), color: [0; 3], tags: Vec::new() };
    let owner = g.cells().map(|c| 1 + u32::from(land(c))).collect();
    p.insert(ProductData::Biome(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows: [(Key(1), biome("ocean")), (Key(2), biome("savanna"))].into() } }));
    let folk = |name: &str, namer: &str| Culture {
        name: name.into(),
        family: name.into(),
        color: [9; 3],
        mother: None,
        hearth: g.center(0),
        years: 5000.0,
        technology: 3.0,
        living: Living::Farming,
        kind: None,
        way: None,
        descent: Vec::new(),
        namer: namer.into(),
    };
    let owner = g.cells().map(|c| if land(c) && !lone(at(c)) { 1 + u32::from(at(c).1 > 0.0) } else { 0 }).collect();
    p.insert(ProductData::Cultures(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows: [(Key(1), folk("West", "norse")), (Key(2), folk("East", "japanese"))].into() } }));
    let owner = g.cells().map(|c| if within(at(c), (10.0, 30.0), (2.0, 2.0)) { 1 } else { u32::from(within(at(c), (-10.0, 30.0), (0.1, 0.1))) * 2 }).collect();
    let lake = || Lake { surface_elevation_m: 10.0, endorheic: false };
    p.insert(ProductData::Lakes(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows: [(Key(1), lake()), (Key(2), lake())].into() } }));
    // From the sea in the south up to a fork, the greater branch on to the north-east.
    let mut rivers = Network::default();
    let course = [(-19.5, 24.5, 5000.0), (-15.5, 24.5, 4900.0), (-11.5, 27.5, 3000.0), (-7.5, 30.5, 2000.0), (-11.5, 21.5, 1500.0), (-7.5, 18.5, 900.0)];
    for (i, &(lat, lon, discharge_m3_s)) in course.iter().enumerate() {
        rivers.nodes.insert(Key(i as u64 + 1), RiverNode { cell: cell(g, lat, lon), discharge_m3_s });
    }
    for (from, to) in [(2, 1), (3, 2), (4, 3), (5, 2), (6, 5)] {
        rivers.edges.push(Edge { from: Key(from), to: Key(to), attrs: RiverReach { strahler_order: 1, discharge_m3_s: 1.0 } });
    }
    p.insert(ProductData::Rivers(rivers));
    p
}

fn made(p: &Products) -> Products {
    let g = grid();
    let body = Archetype::Earth.context(Key(1), "Earth");
    Features::run(&RunContext { root_seed: Seed(3), body: &body, grid: &g }, p, &FeaturesParams::default()).unwrap()
}

fn all(p: &Products) -> Vec<Feature> {
    made(p).features().unwrap().rows.values().cloned().collect()
}

fn of(all: &[Feature], kinds: &[FeatureKind]) -> Vec<Feature> {
    all.iter().filter(|f| kinds.contains(&f.kind)).cloned().collect()
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-001"))]
fn a_narrow_neck_parts_two_lands_and_a_broad_one_does_not() {
    let g = grid();
    let lands = |neck| of(&all(&world(&g, neck)), &[FeatureKind::Continent, FeatureKind::Island]);
    let (narrow, broad) = (lands(3.0), lands(16.0));
    assert_eq!((narrow.len(), broad.len()), (3, 2));
    let holds = |fs: &[Feature], lat, lon| fs.iter().position(|f| f.covers(cell(&g, lat, lon)));
    assert!(holds(&narrow, 0.5, -30.5) != holds(&narrow, 0.5, 30.5) && holds(&broad, 0.5, -30.5) == holds(&broad, 0.5, 30.5));
    assert!(holds(&narrow, 60.5, 0.5).is_none(), "the sea is no land");
    // Every cell of land is in one land, and every label on its own.
    let mut cells = BTreeSet::new();
    assert!(narrow.iter().flat_map(|f| &f.cells).flat_map(|r| r[0]..r[0] + r[1]).all(|c| cells.insert(c)));
    assert!(narrow.iter().all(|f| f.covers(cell(&g, f.lat_deg, f.lon_deg))));
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-002"))]
fn rough_ground_is_mountains_and_great_lakes_have_names() {
    let g = grid();
    let all = all(&world(&g, 3.0));
    let ranges = of(&all, &[FeatureKind::Mountains]);
    assert_eq!(ranges.len(), 1);
    assert!(ranges[0].covers(cell(&g, 0.5, -30.5)) && !ranges[0].covers(cell(&g, 0.5, -15.5)));
    let lakes = of(&all, &[FeatureKind::Lake]);
    assert_eq!(lakes.len(), 1, "the least is too small");
    assert!(lakes[0].titled().starts_with("Lake "));
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-007"))]
fn a_bay_is_its_seas_and_a_closed_sea_its_own() {
    let g = grid();
    let mut p = world(&g, 3.0);
    let mut b = p.biome().unwrap().clone();
    for c in g.cells() {
        let at = g.center(c).to_lat_lon();
        let within = |lat: f64, lon: f64, half: f64| (at.lat_deg - lat).abs() < half && (at.lon_deg - lon).abs() < half;
        // A bay broad within and a cell wide at its mouth in the north, and a sea shut in.
        let mouth = (at.lon_deg - 20.5).abs() < 0.5 && (14.0..20.0).contains(&at.lat_deg);
        if within(12.5, 20.5, 2.5) || mouth || within(-12.5, 40.5, 2.5) {
            b.owner.values[c as usize] = 1;
        }
    }
    p.insert(ProductData::Biome(b));
    let body = Archetype::Earth.context(Key(1), "Earth");
    let params = FeaturesParams { sea_km2: 1e6, ..FeaturesParams::default() };
    let made = Features::run(&RunContext { root_seed: Seed(3), body: &body, grid: &g }, &p, &params).unwrap();
    let seas: Vec<&Feature> = made.features().unwrap().rows.values().filter(|f| matches!(f.kind, FeatureKind::Ocean | FeatureKind::Sea)).collect();
    let of = |lat, lon| seas.iter().find(|f| f.covers(cell(&g, lat, lon))).map(|f| (f.kind, &f.name));
    assert!(of(12.5, 20.5).is_some() && of(12.5, 20.5) == of(60.5, 0.5), "the bay is the ocean's");
    assert!(of(-12.5, 40.5).is_some_and(|f| f.0 == FeatureKind::Sea), "the closed sea has its own name");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-NAMES-004"))]
fn a_place_stands_by_its_river_lake_and_sea() {
    let g = grid();
    let made = made(&world(&g, 3.0));
    let by = |lat, lon| waters_by(made.features().unwrap(), &g, cell(&g, lat, lon)).iter().map(|f| f.kind).collect::<Vec<_>>();
    assert_eq!(by(-19.5, 24.5), [FeatureKind::River, FeatureKind::Ocean], "at the river's mouth");
    assert_eq!(by(-11.5, 27.5), [FeatureKind::River]);
    assert_eq!(by(10.5, 27.5), [FeatureKind::Lake], "beside the lake");
    assert_eq!(by(0.5, 35.5), []);
    let spoken: Vec<String> = waters_by(made.features().unwrap(), &g, cell(&g, -19.5, 24.5)).iter().map(|f| f.spoken()).collect();
    assert!(spoken[0].starts_with("the River ") && spoken[1].starts_with("the ") && spoken[1].ends_with(" Ocean"), "{spoken:?}");
}

/// `p` with what grows and lives at each latitude and longitude, where it is land.
fn grown(g: &AnyGrid, mut p: Products, grows: &dyn Fn(f64, f64) -> (&'static str, f32)) -> Products {
    let slugs = ["ocean", "savanna", "hot_desert", "boreal_forest"];
    let sea = p.biome().unwrap().owner.values.iter().map(|&o| o == 1).collect::<Vec<_>>();
    let on: Vec<(&str, f32)> = g.cells().map(|c| if sea[c as usize] { ("ocean", 0.0) } else { grows(g.center(c).to_lat_lon().lat_deg, g.center(c).to_lat_lon().lon_deg) }).collect();
    let owner = on.iter().map(|o| 1 + slugs.iter().position(|s| *s == o.0).unwrap() as u32).collect();
    let rows = slugs.iter().enumerate().map(|(i, s)| (Key(i as u64 + 1), BiomeClass { slug: (*s).into(), name: (*s).into(), color: [0; 3], tags: Vec::new() })).collect();
    p.insert(ProductData::Biome(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows } }));
    p.insert(ProductData::Population(Field::from_values(g.spec(), on.iter().map(|o| o.1).collect())));
    p
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-005"))]
fn deserts_forests_and_plains_are_told_apart() {
    let g = grid();
    // The east: desert in the south, a forest cleared in its western half in the north.
    let p = grown(&g, world(&g, 3.0), &|lat, lon| match (lat, lon) {
        (_, ..0.0) => ("savanna", 20.0),
        (..0.0, _) => ("hot_desert", 0.0),
        (_, ..30.0) => ("boreal_forest", 40.0),
        _ => ("boreal_forest", 1.0),
    });
    let all = all(&p);
    let what = |lat, lon| all.iter().find(|f| matches!(f.kind, FeatureKind::Desert | FeatureKind::Plains | FeatureKind::Forest) && f.covers(cell(&g, lat, lon))).map(|f| f.kind);
    assert_eq!(what(-10.5, 30.5), Some(FeatureKind::Desert));
    assert_eq!(what(10.5, 40.5), Some(FeatureKind::Forest));
    assert_eq!(what(10.5, 20.5), Some(FeatureKind::Plains), "cleared by those who live there");
    assert_eq!(what(-15.5, -40.5), Some(FeatureKind::Plains));
    assert_eq!(what(0.5, -30.5), None, "mountains are no plains");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-006"))]
fn a_gulf_is_ocean_with_land_most_of_the_way_round() {
    let g = grid();
    let mut p = world(&g, 3.0);
    // A bight into the eastern land from the north, 16° broad.
    let mut b = p.biome().unwrap().clone();
    for c in g.cells() {
        let at = g.center(c).to_lat_lon();
        if at.lat_deg > 2.0 && (at.lon_deg - 30.0).abs() < 8.0 {
            b.owner.values[c as usize] = 1;
        }
    }
    p.insert(ProductData::Biome(b));
    let gulfs = of(&all(&p), &[FeatureKind::Gulf]);
    let at = |lat, lon| gulfs.iter().find(|f| f.covers(cell(&g, lat, lon)));
    assert!(at(8.5, 30.5).is_some_and(|f| f.titled().starts_with("Gulf of ")));
    assert!(at(25.5, 30.5).is_none(), "it ends at its mouth");
    assert!(at(0.5, 52.5).is_none() && at(0.5, -52.5).is_none(), "a straight coast has none");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-003"))]
fn a_river_goes_up_its_greatest_branch() {
    let g = grid();
    let rivers = of(&all(&world(&g, 3.0)), &[FeatureKind::River]);
    let cells = |way: &[(f64, f64)]| way.iter().map(|p| cell(&g, p.0, p.1)).collect::<Vec<_>>();
    let main = cells(&[(-19.5, 24.5), (-15.5, 24.5), (-11.5, 27.5), (-7.5, 30.5)]);
    let branch = cells(&[(-11.5, 21.5), (-7.5, 18.5)]);
    let mut courses: Vec<_> = rivers.iter().map(|r| r.course.clone()).collect();
    courses.sort_by_key(|c| std::cmp::Reverse(c.len()));
    assert_eq!(courses, [main, branch]);
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-NAMES-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-NAMES-002"))]
fn those_beside_it_name_it() {
    let g = grid();
    let p = world(&g, 3.0);
    let all = all(&p);
    let by = |lat, lon, kind| all.iter().find(|f| f.kind == kind && f.covers(cell(&g, lat, lon))).unwrap().culture;
    assert_eq!(by(0.5, -30.5, FeatureKind::Mountains), Some(Key(1)));
    assert_eq!(by(10.5, 30.5, FeatureKind::Lake), Some(Key(2)));
    let lone = all.iter().find(|f| f.kind == FeatureKind::Island && f.covers(cell(&g, 0.5, 120.5))).unwrap();
    assert!(lone.culture.is_none() && !lone.name.is_empty());
    let names: BTreeSet<&str> = all.iter().map(|f| f.name.as_str()).collect();
    assert_eq!(names.len(), all.len());
    assert!(made(&p) == made(&p), "the same each time");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-NAMES-003"))]
fn names_given_stand() {
    let mut p = world(&grid(), 3.0);
    p.insert(ProductData::Features(Table::new()));
    assert!(made(&p).features().is_none());
}
