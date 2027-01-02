//! Towns on a plain world whose people, waters and deposits are set by hand.

mod common;

use common::even_land;
use geoforge_body::{Archetype, BodyContext};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Edge, Field, Network, Partition, Table};
use geoforge_products::surface::{Culture, GiantDeposit, Living, RiverNode, RiverReach, Settlement};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_towns::{Towns, TownsParams};
use std::collections::BTreeSet;

const WIDTH: u32 = 360;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: WIDTH, height: WIDTH / 2 }.build().unwrap()
}

fn cell(g: &AnyGrid, lat: f64, lon: f64) -> Cell {
    g.locate(UnitVec3::from_lat_lon(lat, lon))
}

/// Towns are named as the people there name things, and for what stands there.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-008"))]
fn towns_are_named_in_their_culture_s_style() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let named = |namer: &str| {
        let mut p = world(&g);
        let mut folk = p.cultures().unwrap().clone();
        folk.table.rows.values_mut().for_each(|r| r.namer = namer.into());
        p.insert(ProductData::Cultures(folk));
        Towns::run(&RunContext { root_seed: Seed(11), body: &body, grid: &g }, &p, &TownsParams::default())
    };
    let made = |namer| named(namer).unwrap().settlements().unwrap().rows.values().cloned().collect::<Vec<Settlement>>();
    assert!(made("hawaiian").iter().all(|t| t.name.to_lowercase().chars().all(|c| "aeiouhklmnpw'".contains(c))));
    assert!(made("name moonfolk; starts l; vowels a i; ends -; syllables 3*5 4 5 6").iter().all(|t| t.name.to_lowercase().chars().all(|c| "lai".contains(c))));
    let norse = made("norse");
    let names: std::collections::BTreeSet<&str> = norse.iter().map(|t| t.name.as_str()).collect();
    assert_eq!(names.len(), norse.len(), "no two alike");
    let mine = |t: &&Settlement| t.stands[0].ends_with(" mine");
    let berg = |t: &&Settlement| t.name.ends_with("berg") || t.name.ends_with("fjell");
    assert!(norse.iter().any(|t| t.stands[0] == "river port" && t.name.ends_with("os")) && norse.iter().filter(berg).all(|t| mine(&t)));
    assert!(named("nurse").unwrap_err().to_string().contains("Folk"), "it says whose");
}

/// Medieval farmers, 20 to a square kilometre within 25° of the equator and the prime meridian,
/// nobody elsewhere; a great river runs along 10° north; copper lies in the south.
fn world(g: &AnyGrid) -> Products {
    let mut p = even_land(g);
    let peopled = |c: Cell| {
        let at = g.center(c).to_lat_lon();
        at.lat_deg.abs() < 25.0 && at.lon_deg.abs() < 25.0
    };
    let of = |v: f32| Field::from_values(g.spec(), g.cells().map(|c| if peopled(c) { v } else { 0.0 }).collect());
    p.insert(ProductData::Population(of(20.0)));
    p.insert(ProductData::Technology(Field::filled(g.spec(), 3.0)));
    let folk = Culture {
        name: "Folk".into(),
        family: "Folk".into(),
        color: [9; 3],
        mother: None,
        hearth: g.center(0),
        years: 5000.0,
        technology: 3.0,
        living: Living::Farming,
        kind: None,
        way: None,
        descent: Vec::new(),
        namer: "norse".into(),
    };
    let owner = Field::from_values(g.spec(), g.cells().map(|c| u32::from(peopled(c))).collect());
    p.insert(ProductData::Cultures(Partition { owner, table: Table { rows: [(Key(1), folk)].into() } }));
    let mut rivers: Network<RiverNode, RiverReach> = Network::default();
    for i in 0..40u64 {
        rivers.nodes.insert(Key(i + 1), RiverNode { cell: cell(g, 10.5, i as f64 - 19.5), discharge_m3_s: 900.0 });
        if i > 0 {
            rivers.edges.push(Edge { from: Key(i), to: Key(i + 1), attrs: RiverReach { strahler_order: 6, discharge_m3_s: 900.0 } });
        }
    }
    p.insert(ProductData::Rivers(rivers));
    let ore = |lat_deg, depth_m| GiantDeposit { kind: "copper".into(), setting: "porphyry".into(), lat_deg, lon_deg: 0.5, ore_mt: 100.0, depth_m, age_ma: 50.0 };
    p.insert(ProductData::Deposits(Table { rows: [(Key(1), ore(-15.5, 20.0)), (Key(2), ore(-5.5, 900.0))].into() }));
    p
}

fn run(g: &AnyGrid, body: &BodyContext, p: &Products) -> Products {
    let ctx = RunContext { root_seed: Seed(11), body, grid: g };
    Towns::run(&ctx, p, &TownsParams::default()).unwrap()
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-002"))]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-003"))]
fn towns_stand_among_people_by_water_and_by_ore() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let made = run(&g, &body, &world(&g));
    assert_eq!(made, run(&g, &body, &world(&g)), "the same each time");
    let towns: Vec<&Settlement> = made.towns();
    assert!(towns.len() > 100 && towns.iter().all(|t| t.people >= 2000.0 && t.lat_deg.abs() < 25.0 && t.lon_deg.abs() < 25.0));

    // Few are great and many small, and about a tenth of all live in them.
    assert!(towns.windows(2).all(|w| w[0].people >= w[1].people), "the greatest first");
    assert!(towns[0].people > 5.0 * towns[towns.len() / 2].people);
    let all = 20.0 * (50.0f64 * 111.2).powi(2);
    let share = towns.iter().map(|t| t.people).sum::<f64>() / all;
    assert!((0.05..0.15).contains(&share), "{share}");
    assert_eq!(towns.iter().map(|t| &t.name).collect::<BTreeSet<_>>().len(), towns.len(), "no two of a name");

    // More of them, and the greatest, on the river's row than on another's.
    let in_row = |t: &Settlement, lat: f64| t.lat_deg.floor() + 0.5 == lat;
    let on = |lat: f64| towns.iter().filter(|t| in_row(t, lat)).map(|t| t.people).sum::<f64>();
    assert!(on(10.5) > 1.5 * on(0.5), "{} {}", on(10.5), on(0.5));
    assert!(towns.iter().filter(|t| in_row(t, 10.5) && t.lon_deg.abs() < 19.0).all(|t| t.stands[0] == "river port"));

    // The copper men can reach has its town; that a kilometre down has none for it.
    let mines: Vec<&&Settlement> = towns.iter().filter(|t| t.stands.iter().any(|s| s == "copper mine")).collect();
    assert!(mines.len() == 1 && in_row(mines[0], -15.5), "{mines:?}");
    // They do not stand in rows, but where the river runs.
    assert!(towns.iter().filter(|t| t.lat_deg.fract().abs() == 0.5).count() < towns.len() / 4);
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-004"))]
fn a_town_is_known_for_what_its_country_makes() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let made = run(&g, &body, &world(&g));
    let towns = made.settlements().unwrap();
    assert!(towns.rows.values().all(|t| (1..=3).contains(&t.makes.len()) && t.serves > 0.0));
    let miners = towns.rows.values().find(|t| t.stands.iter().any(|s| s == "copper mine")).unwrap();
    assert_eq!(miners.makes[0], "copper", "{miners:?}");
}

/// A wall of mountains runs north and south through a peopled plain: where a busy road crosses it a
/// town stands at each foot, and none far off is told as at a pass.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-010"))]
fn towns_stand_at_the_feet_of_mountain_passes() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let mut p = world(&g);
    let at_pass = |p: &Products| -> Vec<f64> { run(&g, &body, p).towns().iter().filter(|t| t.stands.iter().any(|s| s == "mountain pass")).map(|t| t.lon_deg).collect() };
    assert!(at_pass(&p).is_empty(), "a plain has no passes");
    let wall = |c: Cell| (5.0..7.0).contains(&g.center(c).to_lat_lon().lon_deg);
    let raised = |of: &Field<f32>, by: f32| Field::from_values(g.spec(), g.cells().map(|c| of.get(c) + if wall(c) { by } else { 0.0 }).collect());
    let (high, steep) = (raised(p.elevation().unwrap(), 1500.0), raised(p.relief().unwrap(), 900.0));
    p.insert(ProductData::Elevation(high));
    p.insert(ProductData::Relief(steep));
    let empty = Field::from_values(g.spec(), g.cells().map(|c| if wall(c) { 0.0 } else { *p.population().unwrap().get(c) }).collect());
    p.insert(ProductData::Population(empty));
    assert!(at_pass(&p).is_empty(), "nor have hills that no pass is told of");
    let passes = geoforge_passes::Passes::run(&RunContext { root_seed: Seed(1), body: &body, grid: &g }, &p, &geoforge_passes::PassesParams::default()).unwrap();
    p.extend(passes);
    let made = at_pass(&p);
    assert!(made.len() >= 2 && made.iter().any(|&lon| lon < 5.0) && made.iter().any(|&lon| lon > 7.0) && made.iter().all(|lon| (2.0..10.0).contains(lon) && !(5.0..7.0).contains(lon)), "{made:?}");
}

/// The one country with copper sells it to those about it, by the roads that lead there, and no
/// further than copper is worth hauling.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-DEALS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-DEALS-002"))]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-DEALS-003"))]
fn what_one_country_has_its_neighbours_buy() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let made = run(&g, &body, &world(&g));
    let towns = &made.settlements().unwrap().rows;
    let (mine, miners) = towns.iter().find(|(_, t)| t.stands.iter().any(|s| s == "copper mine")).unwrap();
    assert!(miners.sells.contains(&"copper".to_owned()), "{miners:?}");
    let far = |t: &Settlement| UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg).angle_to(UnitVec3::from_lat_lon(miners.lat_deg, miners.lon_deg)) * 6371.0;
    let buyers: Vec<f64> = towns.values().filter(|t| t.buys.iter().any(|b| b.good == "copper" && b.from == *mine)).map(far).collect();
    assert!(buyers.len() > 10 && buyers.iter().all(|&km| km < 700.0), "{buyers:?}");
    assert!(towns.values().filter(|t| far(t) > 1500.0).all(|t| t.buys.iter().all(|b| b.from != *mine)));
    let carry = made.roads().unwrap().rows.values().filter(|r| r.carries.iter().any(|c| c == "copper")).count();
    assert!(carry > 5, "{carry}");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-005"))]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-ROADS-002"))]
fn towns_set_by_hand_stand_and_roads_join_them() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let mut p = world(&g);
    let town = |name: &str, people, lat_deg, lon_deg| Settlement {
        name: name.into(),
        people,
        lat_deg,
        lon_deg,
        sells: Vec::new(),
        buys: Vec::new(),
        culture: None,
        stands: vec![],
        makes: vec![],
        serves: 0.0,
    };
    let rows = [(Key(1), town("Westing", 40_000.0, 0.5, -9.5)), (Key(2), town("Middle", 3000.0, 0.5, 0.5)), (Key(3), town("Easting", 30_000.0, 0.5, 9.5))];
    p.insert(ProductData::Settlements(Table { rows: rows.into() }));
    let made = run(&g, &body, &p);
    assert!(made.settlements().is_none(), "they stand as they were set");
    let roads: Vec<_> = made.roads().unwrap().rows.values().collect();
    let joins: BTreeSet<(u64, u64)> = roads.iter().map(|r| (r.from.0.min(r.to.0), r.from.0.max(r.to.0))).collect();
    assert!(joins.contains(&(1, 2)) && joins.contains(&(2, 3)), "{joins:?}");
    assert!(roads.iter().all(|r| r.by == "road" && (0.0..=1.0).contains(&r.trade) && r.path.len() > 5));
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-001"))]
fn where_nobody_lives_there_are_no_towns() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let mut p = world(&g);
    p.insert(ProductData::Population(Field::filled(g.spec(), 0.0)));
    let made = run(&g, &body, &p);
    assert!(made.settlements().unwrap().rows.is_empty() && made.roads().unwrap().rows.is_empty());
}
