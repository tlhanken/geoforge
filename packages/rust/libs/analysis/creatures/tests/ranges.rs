//! Where animals come to, on a small world of two like lands with a broad sea between them.

use geoforge_body::{Archetype, BodyContext};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_creatures::kinds::KindFile;
use geoforge_creatures::{Creatures, CreaturesParams, Living, Presence, Season, key_of};
use geoforge_products::creatures::{Abundance, Creature, holds, runs};
use geoforge_products::surface::BiomeClass;
use geoforge_products::{Generator, ProductData, Products, RunContext};
use std::collections::BTreeMap;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 180, height: 90 }.build().unwrap()
}

fn earth() -> BodyContext {
    Archetype::Earth.context(Key(1), "Earth")
}

fn cell(lat: f64, lon: f64) -> Cell {
    grid().locate(UnitVec3::from_lat_lon(lat, lon))
}

/// Savanna to 20° north, and north of it forest with hard winters, on a western and an eastern
/// land; the west is crowded about its middle.
fn world() -> Products {
    let g = grid();
    let at = |c: Cell| (g.center(c).to_lat_lon().lat_deg, g.center(c).to_lat_lon().lon_deg);
    let land = |c: Cell| (-20.0..60.0).contains(&at(c).0) && (at(c).1.abs() - 60.0).abs() < 25.0;
    let of = |f: &dyn Fn(Cell) -> f32| Field::from_values(g.spec(), g.cells().map(f).collect());
    let mut p = Products::new();
    p.insert(ProductData::Elevation(of(&|c| if land(c) { 200.0 } else { -4000.0 })));
    p.insert(ProductData::Temperature(of(&|c| if at(c).0 < 20.0 { 25.0 } else { 5.0 })));
    p.insert(ProductData::TemperatureRange(of(&|c| if at(c).0 < 20.0 { 4.0 } else { 30.0 })));
    p.insert(ProductData::Population(of(&|c| if land(c) && (at(c).1 + 60.0).abs() < 5.0 { 1000.0 } else { 0.0 })));
    let biome = |slug: &str| BiomeClass { slug: slug.into(), name: slug.into(), color: [0; 3], tags: Vec::new() };
    let owner = g
        .cells()
        .map(|c| {
            if !land(c) {
                1
            } else if at(c).0 < 20.0 {
                2
            } else {
                3
            }
        })
        .collect();
    let table = Table { rows: [(Key(1), biome("ocean")), (Key(2), biome("savanna")), (Key(3), biome("temperate_deciduous_forest"))].into() };
    p.insert(ProductData::Biome(Partition { owner: Field::from_values(g.spec(), owner), table }));
    p
}

fn made(p: &Products, seed: u64, params: &CreaturesParams) -> Table<Creature> {
    let (g, body) = (grid(), earth());
    Creatures::run(&RunContext { root_seed: Seed(seed), body: &body, grid: &g }, p, params).unwrap().creatures().unwrap().clone()
}

/// No kind but those of `text`, and no land filled with more.
fn only(text: &str) -> CreaturesParams {
    let without = geoforge_creatures::kinds::all(&[]).unwrap().into_iter().map(|k| k.id).collect();
    let own = KindFile::read("own", text).unwrap();
    CreaturesParams {
        at_least: BTreeMap::new(),
        at_least_at_sea: BTreeMap::new(),
        added: vec![KindFile { kind: own.kind, without: Vec::new() }, KindFile { kind: Vec::new(), without }],
        ..CreaturesParams::default()
    }
}

fn living(p: &Products) -> Living {
    Living::of(p, &grid(), &earth()).unwrap()
}

/// How many of its cells lie in the west and in the east.
fn sides(c: &Creature) -> [usize; 2] {
    let g = grid();
    let (west, east): (Vec<Cell>, Vec<Cell>) = g.cells().filter(|&k| holds(&c.reach, k)).partition(|&k| g.center(k).to_lat_lon().lon_deg < 0.0);
    [west.len(), east.len()]
}

const RUNNER: &str = "[[kind]]\nid = \"runner\"\nlike = \"wolf\"\nlives = { savanna = \"common\" }\ncoldest_month_c = { from = 0, to = 40 }\n";

/// A walker keeps to the land it began on, and one that crosses any water has both.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-001"))]
fn the_sea_stops_them() {
    let p = world();
    let walker = made(&p, 1, &only(RUNNER));
    let [west, east] = sides(&walker.rows[&key_of("runner")]);
    assert!((west == 0) != (east == 0), "{west} and {east}");
    let flier = made(&p, 1, &only(&format!("{RUNNER}moves = \"flies\"\ncrosses_km = 20000\nspreads_km = 90000")));
    assert!(sides(&flier.rows[&key_of("runner")]).iter().all(|&n| n > 0));
}

/// Of two with one way of life no place has both, though each has some.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-002"))]
fn rivals_share_no_ground() {
    let p = world();
    let all = made(&p, 2, &CreaturesParams::default());
    let mut has: BTreeMap<(&str, &str, Cell), &str> = BTreeMap::new();
    for c in all.rows.values() {
        for k in grid().cells().filter(|&k| holds(&c.reach, k)) {
            assert_eq!(has.insert((&c.kind.group, &c.kind.niche, k), &c.kind.id), None, "{} at {k}", c.kind.id);
        }
    }
}

/// Both lands have hunters and grazers, and not all the same ones.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-003"))]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-008"))]
fn no_land_is_left_empty() {
    let p = world();
    let params = CreaturesParams::default();
    let all = made(&p, 3, &params);
    let at = |lat: f64, lon: f64| -> Vec<&str> {
        let cell = cell(lat, lon);
        all.rows.values().filter(|c| holds(&c.reach, cell)).map(|c| c.kind.id.as_str()).collect()
    };
    let of = |ids: &[&str], group: &str| all.rows.values().filter(|c| c.kind.group == group && ids.contains(&c.kind.id.as_str())).count();
    let (west, east) = (at(0.0, -60.0), at(0.0, 60.0));
    for side in [&west, &east] {
        assert!(of(side, "hunter") >= 2 && of(side, "grazer") >= 2, "{side:?}");
    }
    assert_ne!(west, east);
    assert_eq!(all, made(&p, 3, &params), "the same seed makes the same");
    assert_ne!(all, made(&p, 4, &params));
}

/// Two ice-bound seas far apart, and the open one between them, each have beasts, fish and birds.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-009"))]
fn no_sea_is_left_empty() {
    let (g, mut p) = (grid(), world());
    let lat = |c: Cell| g.center(c).to_lat_lon().lat_deg;
    let icy = |f: [f32; 2]| Field::from_values(g.spec(), g.cells().map(|c| if lat(c).abs() > 62.0 { f[0] } else { f[1] }).collect());
    p.insert(ProductData::Temperature(icy([-12.0, 18.0])));
    p.insert(ProductData::TemperatureRange(icy([30.0, 6.0])));
    for seed in 1..4 {
        let all = made(&p, seed, &CreaturesParams::default());
        for (lat, lon) in [(75.0, 0.0), (-75.0, 120.0), (-50.0, -150.0)] {
            let here = cell(lat, lon);
            let of = |group: &str| all.rows.values().filter(|c| c.kind.group == group && holds(&c.reach, here)).count();
            assert!(of("sea beast") >= 1 && of("fish") >= 1 && of("bird") >= 1, "seed {seed} at {lat}: {:?}", ["sea beast", "fish", "bird"].map(of));
        }
    }
}

/// One that nests in the north winters in the south, and is between them in neither.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-004"))]
fn migrants_have_summers_and_winters() {
    let p = world();
    let text = "[[kind]]\nid = \"goose\"\nlike = \"wolf\"\nmoves = \"flies\"\nlives = { temperate_deciduous_forest = \"common\" }\nroams = { how = \"migrates\", km = 5, journey_km = 3000 }\nwinters = { lives = { savanna = \"uncommon\" }, above_c = 5 }\n";
    let all = made(&p, 5, &only(text));
    let goose = &all.rows[&key_of("goose")];
    let lon = if sides(goose)[0] > 0 { -40.0 } else { 40.0 };
    let living = living(&p);
    let at = |lat: f64| living.at([goose], cell(lat, lon)).first().map(|r| r.1);
    assert_eq!(at(40.0), Some(Presence::Lives(Abundance::Common, Season::Summer)));
    assert_eq!(at(10.0), Some(Presence::Lives(Abundance::Uncommon, Season::Winter)));
    assert_eq!(at(-15.0), None, "farther than it goes");
}

/// Crowds drive it out, but not from where it was put by hand; and such ground need not suit it.
/// Ranges given with a world are not made again.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-005"))]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-006"))]
fn people_drive_them_out_but_not_what_is_set() {
    let mut p = world();
    let params = only(&format!("{RUNNER}crosses_km = 20000\nspreads_km = 90000"));
    let mut all = made(&p, 6, &params);
    let (crowded, wild, forest) = (cell(0.0, -60.0), cell(0.0, 60.0), cell(50.0, 60.0));
    let here = living(&p);
    let what = |c: &Creature, k: Cell| here.everywhere(c)[k as usize];
    let c = all.rows.get_mut(&key_of("runner")).unwrap();
    assert_eq!([what(c, crowded), what(c, wild), what(c, forest)], [Some(Presence::DrivenOut), Some(Presence::Lives(Abundance::Common, Season::AllYear)), None]);
    c.placed = runs(grid().len(), |k| k == crowded || k == forest);
    assert_eq!([what(c, crowded), what(c, forest)], [Some(Presence::Lives(Abundance::Common, Season::AllYear)), Some(Presence::Lives(Abundance::Uncommon, Season::AllYear))]);
    p.insert(ProductData::Creatures(all));
    let (g, body) = (grid(), earth());
    assert!(Creatures::run(&RunContext { root_seed: Seed(9), body: &body, grid: &g }, &p, &params).unwrap().creatures().is_none());
}
