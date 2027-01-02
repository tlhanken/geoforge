//! States, faiths, forts and holy places on a small world whose towns and people are set by hand.

use geoforge_body::{Archetype, BodyContext};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Edge, Field, Network, Partition, Table};
use geoforge_products::surface::{Culture, Hauled, Living, Pass, RiverNode, RiverReach, Road, Settlement};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_states::{States, StatesParams, painted_faith, painted_state, titled};
use std::collections::BTreeSet;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 720, height: 360 }.build().unwrap()
}

fn cell(g: &AnyGrid, lat: f64, lon: f64) -> Cell {
    g.locate(UnitVec3::from_lat_lon(lat, lon))
}

/// Which town stands where, and how many live in it.
type Towns<'a> = &'a [(f64, f64, f64)];

/// Level land within 15° of the equator and the prime meridian and sea about it, 20 people to a
/// square kilometre, East folk east of the meridian and West folk west of it.
fn world(g: &AnyGrid, towns: Towns) -> Products {
    let at = |c: Cell| g.center(c).to_lat_lon();
    let land = |c: Cell| at(c).lat_deg.abs() < 15.0 && at(c).lon_deg.abs() < 15.0;
    let of = |f: &dyn Fn(Cell) -> f32| Field::from_values(g.spec(), g.cells().map(f).collect());
    let mut p = Products::new();
    p.insert(ProductData::Elevation(of(&|c| if land(c) { 100.0 } else { -3000.0 })));
    p.insert(ProductData::Relief(of(&|_| 0.0)));
    p.insert(ProductData::Technology(of(&|_| 3.0)));
    p.insert(ProductData::Population(of(&|c| if land(c) { 20.0 } else { 0.0 })));
    p.insert(ProductData::Rivers(Network::default()));
    let folk = |name: &str| Culture {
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
        namer: "norse".into(),
    };
    let owner = g.cells().map(|c| if land(c) { 1 + u32::from(at(c).lon_deg > 0.0) } else { 0 }).collect();
    p.insert(ProductData::Cultures(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows: [(Key(1), folk("West")), (Key(2), folk("East"))].into() } }));
    let row = |&(lat_deg, lon_deg, people): &(f64, f64, f64)| Settlement {
        name: format!("Town {lat_deg} {lon_deg}"),
        people,
        lat_deg,
        lon_deg,
        culture: None,
        stands: vec!["harbour".into()],
        makes: Vec::new(),
        sells: Vec::new(),
        buys: Vec::new(),
        serves: 0.0,
    };
    p.insert(ProductData::Settlements(Table { rows: towns.iter().map(|t| (key(g, t.0, t.1), row(t))).collect() }));
    // Each town has a road to the next.
    let road =
        |w: &[(f64, f64, f64)]| Road { from: key(g, w[0].0, w[0].1), to: key(g, w[1].0, w[1].1), by: "road".into(), trade: 0.5, carries: Vec::new(), path: vec![[w[0].0, w[0].1], [w[1].0, w[1].1]] };
    p.insert(ProductData::Roads(Table { rows: towns.windows(2).enumerate().map(|(i, w)| (Key(i as u64 + 1), road(w))).collect() }));
    p
}

fn key(g: &AnyGrid, lat: f64, lon: f64) -> Key {
    Key(u64::from(cell(g, lat, lon)) + 1)
}

fn run(g: &AnyGrid, body: &BodyContext, p: &Products, params: &StatesParams) -> Products {
    States::run(&RunContext { root_seed: Seed(3), body, grid: g }, p, params).unwrap()
}

fn made(p: &Products) -> Products {
    let g = grid();
    run(&g, &Archetype::Earth.context(Key(1), "Earth"), p, &StatesParams::default())
}

/// Whose land a place is.
fn holds(g: &AnyGrid, p: &Products, lat: f64, lon: f64) -> Option<Key> {
    p.states().unwrap().owner_of(cell(g, lat, lon))
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-002"))]
fn a_great_town_rules_those_about_it_and_a_far_one_itself() {
    let g = grid();
    let world = world(&g, &[(0.25, 4.25, 200_000.0), (0.25, 6.25, 5000.0), (0.25, 8.25, 5000.0), (-12.25, -12.25, 60_000.0)]);
    let p = made(&world);
    assert_eq!(p, made(&world), "the same each time");
    let great = key(&g, 0.25, 4.25);
    assert!(holds(&g, &p, 0.25, 6.25) == Some(great) && holds(&g, &p, 0.25, 8.25) == Some(great));
    assert_eq!(p.states().unwrap().table.get(great).unwrap().capital, Some(great));
    // Nobody rules where no town is near.
    assert!(holds(&g, &p, 12.25, -12.25).is_none() && holds(&g, &p, 0.25, 40.25).is_none());

    // With no reach to speak of, every town rules itself.
    let p = run(&g, &Archetype::Earth.context(Key(1), "Earth"), &world, &StatesParams { reach_km: 1.0, ..StatesParams::default() });
    assert_eq!(p.states().unwrap().table.len(), 4);
}

/// Two towns alike, one of each people, and the border between the peoples off the middle.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-008"))]
fn a_border_settles_where_peoples_meet() {
    let g = grid();
    let p = world(&g, &[(0.25, -1.25, 20_000.0), (0.25, 2.25, 20_000.0)]);
    let earth = Archetype::Earth.context(Key(1), "Earth");
    let west = |tongues_km: f64| {
        let made = run(&g, &earth, &p, &StatesParams { reach_km: 1.0, tongues_km, ..StatesParams::default() });
        holds(&g, &made, 0.25, 0.25) == Some(key(&g, 0.25, -1.25))
    };
    assert!(west(0.0) && !west(StatesParams::default().tongues_km), "halfway without the peoples, and theirs with them");
}

/// Two towns alike, 440 km apart, and a great river nearer one of them than the middle.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-003"))]
fn a_border_settles_on_a_great_river_near_it() {
    let g = grid();
    let mut p = world(&g, &[(0.25, 1.25, 20_000.0), (0.25, 5.25, 20_000.0)]);
    let side = |p: &Products, lon: f64| holds(&g, p, 0.25, lon) == Some(key(&g, 0.25, 1.25));
    let apart = StatesParams { reach_km: 1.0, ..StatesParams::default() };
    let earth = Archetype::Earth.context(Key(1), "Earth");
    let plain = run(&g, &earth, &p, &apart);
    assert!(side(&plain, 2.75) && !side(&plain, 3.75), "halfway where nothing parts them");
    let mut rivers: Network<RiverNode, RiverReach> = Network::default();
    for i in 0..60u64 {
        rivers.nodes.insert(Key(i + 1), RiverNode { cell: cell(&g, 14.75 - i as f64 / 2.0, 3.75), discharge_m3_s: 4000.0 });
        if i > 0 {
            rivers.edges.push(Edge { from: Key(i), to: Key(i + 1), attrs: RiverReach { strahler_order: 7, discharge_m3_s: 4000.0 } });
        }
    }
    p.insert(ProductData::Rivers(rivers));
    let parted = run(&g, &earth, &p, &apart);
    assert!(side(&parted, 3.25) && !side(&parted, 4.25), "the river's bank");
    // The road between them has a fort by the river.
    assert!(parted.landmarks().unwrap().rows.values().any(|l| l.kind == "fort" && l.stands == "river crossing"));
}

/// Two towns with no road between them, a state each, and a ridge with one pass.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-LANDMARKS-004"))]
fn a_pass_between_two_states_has_its_forts() {
    let g = grid();
    let mut p = world(&g, &[(0.25, 1.25, 20_000.0), (0.25, 5.25, 20_000.0)]);
    p.insert(ProductData::Roads(Table::new()));
    let ridge = |low: f32, high: f32| Field::from_values(g.spec(), g.cells().map(|c| if (g.center(c).to_lat_lon().lon_deg - 3.25).abs() < 0.3 { high } else { low }).collect());
    p.insert(ProductData::Relief(ridge(20.0, 900.0)));
    let forts = |p: &Products| {
        let made = run(&g, &Archetype::Earth.context(Key(1), "Earth"), p, &StatesParams { reach_km: 1.0, ..StatesParams::default() });
        let all = made.landmarks().unwrap().rows.values().filter(|l| l.kind == "fort").cloned().collect::<Vec<_>>();
        all.iter().map(|l| (l.stands.clone(), l.state)).collect::<BTreeSet<_>>()
    };
    assert!(forts(&p).is_empty(), "no road, and no pass known");
    let pass = Pass { name: "Gap".into(), lat_deg: 0.25, lon_deg: 3.25, height_m: 900.0, climb_m: 500.0, joins: [[0.25, 2.25], [0.25, 4.25]], hauled: Hauled::Carts, snowed_up: 0 };
    p.insert(ProductData::Passes(Table { rows: [(Key(1), pass)].into() }));
    let of = |lon: f64| ("pass".to_owned(), Some(key(&g, 0.25, lon)));
    assert_eq!(forts(&p), BTreeSet::from([of(1.25), of(5.25)]));
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-005"))]
fn a_state_is_called_by_its_people_or_its_capital_and_its_rule() {
    let g = grid();
    let p = made(&world(&g, &[(0.25, 4.25, 200_000.0), (0.25, 6.25, 5000.0), (-12.25, -12.25, 60_000.0)]));
    let names: Vec<String> = p.states().unwrap().table.rows.values().map(titled).collect();
    assert!(names.iter().any(|n| n.ends_with(" of East")), "{names:?}");
    assert!(names.contains(&"Town -12.25 -12.25 city-state".into()), "{names:?}");
    let colours: BTreeSet<[u8; 3]> = p.states().unwrap().table.rows.values().map(|s| s.color).collect();
    assert_eq!(colours.len(), names.len());
}

/// A state painted by hand stays, and what comes after follows it.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-006"))]
fn painted_states_are_kept_and_the_forts_follow() {
    let g = grid();
    let mut p = world(&g, &[(0.25, 1.25, 200_000.0), (0.25, 5.25, 5000.0)]);
    let forts = |p: &Products| p.landmarks().unwrap().rows.values().filter(|l| l.kind == "fort").count();
    let first = made(&p);
    assert_eq!(forts(&first), 0, "one state has no border");
    let mut states = first.states().unwrap().clone();
    let mut other = states.table.rows.values().next().unwrap().clone();
    other.name = "Other".into();
    states.table.insert(Key(7), other);
    for (c, owner) in states.owner.values.iter_mut().enumerate() {
        if *owner != 0 && g.center(c as Cell).to_lat_lon().lon_deg > 3.0 {
            *owner = 7;
        }
    }
    p.insert(ProductData::States(states));
    let then = made(&p);
    assert!(then.states().is_none(), "what is given is not made again");
    let marks = then.landmarks().unwrap();
    assert!(forts(&then) == 2 && marks.rows.values().filter(|l| l.kind == "fort").all(|l| (l.lon_deg - 3.0).abs() < 1.0), "{marks:?}");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-007"))]
fn a_state_drawn_from_nothing_is_ruled_from_its_greatest_town() {
    let g = grid();
    let p = world(&g, &[(0.25, 1.25, 9000.0), (0.25, 5.25, 5000.0), (0.25, 9.25, 90_000.0)]);
    let west: Vec<Cell> = g.cells().filter(|&c| g.center(c).to_lat_lon().lon_deg < 7.0).collect();
    let drawn = painted_state(&p, &g, &west, Seed(1));
    assert_eq!((drawn.capital, drawn.name.as_str()), (Some(key(&g, 0.25, 1.25)), "Town 0.25 1.25"));
    assert!(painted_state(&p, &g, &[], Seed(1)).capital.is_none());
    assert!(painted_faith(g.center(0), Seed(1)).name.starts_with("Way of "));
}

/// Seventy towns of farmers, 60 million people in and about them.
fn crowded(g: &AnyGrid) -> Products {
    let towns: Vec<(f64, f64, f64)> = (0..7).flat_map(|i| (0..10).map(move |j| (f64::from(i) * 4.0 - 11.75, f64::from(j) * 3.0 - 13.25, 8000.0))).collect();
    let mut p = world(g, &towns);
    let dense = p.population().unwrap().values.iter().map(|d| d * 5.0).collect();
    p.insert(ProductData::Population(Field::from_values(g.spec(), dense)));
    p
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-FAITHS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-FAITHS-002"))]
fn faiths_go_out_from_crowded_lands_and_the_old_ways_stay_elsewhere() {
    let g = grid();
    let p = made(&crowded(&g));
    let faiths = p.faiths().unwrap();
    assert!(faiths.table.rows.values().any(|f| f.spreads), "{:?}", faiths.table);
    // It has gone over to the other people too.
    let won = |west: bool| g.cells().any(|c| faiths.row_at(c).is_some_and(|f| f.spreads) && (g.center(c).to_lat_lon().lon_deg < 0.0) == west);
    assert!(won(true) && won(false));

    // Tribes keep to the ways of their fathers, each family its own.
    let mut p = crowded(&g);
    p.insert(ProductData::Technology(Field::filled(g.spec(), 1.0)));
    let old = made(&p);
    let names: BTreeSet<&str> = old.faiths().unwrap().table.rows.values().map(|f| f.name.as_str()).collect();
    assert_eq!(names, ["East old ways", "West old ways"].into());
    assert!(old.faiths().unwrap().owner_of(cell(&g, 0.25, 40.25)).is_none(), "nobody believes at sea");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-LANDMARKS-002"))]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-LANDMARKS-003"))]
fn a_faith_has_as_many_holy_places_as_its_people_call_for() {
    let g = grid();
    let mut p = crowded(&g);
    // A lone mountain in the west.
    let peak = cell(&g, 2.25, -6.25);
    let (mut high, mut steep) = (p.elevation().unwrap().clone(), p.relief().unwrap().clone());
    (high.values[peak as usize], steep.values[peak as usize]) = (2500.0, 1500.0);
    p.insert(ProductData::Elevation(high));
    p.insert(ProductData::Relief(steep));
    let holy = |p: &Products| made(p).landmarks().unwrap().rows.values().filter(|l| l.kind == "holy place").cloned().collect::<Vec<_>>();
    let many = holy(&p);
    assert!(many.len() > 20, "{}", many.len());
    assert!(many.iter().any(|l| l.stands == "mountain" && l.name.starts_with("Mount ")), "{many:?}");
    let began: Vec<_> = many.iter().filter(|l| l.stands == "where it began").collect();
    assert!(!began.is_empty() && began.iter().all(|l| many.iter().all(|m| m.faith != l.faith || m.serves <= l.serves)), "all its faithful look there");
    let few = holy(&world(&g, &[(0.25, 4.25, 9000.0)]));
    assert!(!few.is_empty() && few.len() < many.len());
    assert_eq!(many.iter().map(|l| &l.name).collect::<BTreeSet<_>>().len(), many.len(), "no two of a name");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-LANDMARKS-001"))]
fn forts_stand_on_the_busiest_roads_over_a_border() {
    let g = grid();
    let p = crowded(&g);
    let made = made(&p);
    let (states, marks) = (made.states().unwrap(), made.landmarks().unwrap());
    let forts: Vec<_> = marks.rows.values().filter(|l| l.kind == "fort").collect();
    assert!(!forts.is_empty());
    for f in forts {
        let at = cell(&g, f.lat_deg, f.lon_deg);
        assert_eq!(states.owner_of(at), f.state, "on its own state's land");
        assert!(g.neighbors(at).iter().any(|n| states.owner_of(n) != f.state), "by the border: {f:?}");
    }
}
