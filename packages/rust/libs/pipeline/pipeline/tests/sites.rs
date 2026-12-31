//! Castles, abbeys and ruins on a plain world set by hand, against medieval England's.

mod common;
mod country;

use country::{RADIUS_KM, ROOT, grid, peopled, set, shown};
use geoforge_body::Archetype;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_local_country::here::Here;
use geoforge_local_country::ways::Rank;
use geoforge_local_country::{Country, Place};
use geoforge_local_marks::{Hand, Mark, Marks, id};
use geoforge_local_sites::{Site, Stands, monks};
use geoforge_local_terrain::Terrain;
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::window::Window;
use geoforge_products::surface::{Faith, Landmark, Living, Road, Settlement, State};
use geoforge_products::{ProductData, Products};
use std::collections::BTreeMap;

fn raised(g: &AnyGrid, p: &Products, at: (f64, f64), km: f64) -> (Terrain, Country, Vec<Site>) {
    marked(g, p, at, km, &Marks::default())
}

fn marked(g: &AnyGrid, p: &Products, (lat, lon): (f64, f64), km: f64, marks: &Marks) -> (Terrain, Country, Vec<Site>) {
    let body = Archetype::Earth.context(Key(1), "Earth");
    let guide = Guide::read(p, g, &body, ROOT).unwrap();
    let here = Here::read(p, g, &body, ROOT).unwrap();
    let terrain = Terrain::make(&guide, Window::new((lat, lon), km, 0.25, RADIUS_KM).unwrap());
    let hand = Hand::on(marks, &terrain.window);
    let mut country = Country::settle(&here, &guide, &terrain, &hand);
    let sites = geoforge_local_sites::raise(&here, &guide, &terrain, &mut country, &hand);
    (terrain, country, sites)
}

/// A world as full as England, its people all of one faith: of one with monks or without.
fn faithful(g: &AnyGrid, with_monks: bool) -> Products {
    let mut p = peopled(g, |_, _| 35.0, Living::Farming);
    set(&mut p, ProductId::Relief, g, |_, _| 250.0);
    let body = Archetype::Earth.context(Key(1), "Earth");
    let of = |k: u32| {
        let faith = Faith { name: "Way".into(), color: [9; 3], spreads: true, hearth: g.center(0), years: 1000.0 };
        let mut p = p.clone();
        p.insert(ProductData::Faiths(Partition { owner: Field::filled(g.spec(), k), table: Table { rows: [(Key(u64::from(k)), faith)].into() } }));
        p
    };
    (1..50).map(of).find(|p| monks(&Here::read(p, g, &body, ROOT).unwrap(), 0) == with_monks).unwrap()
}

fn standing<'a>(t: &'a Terrain, sites: &'a [Site], kind: Stands) -> Vec<&'a Site> {
    sites.iter().filter(|s| s.kind == kind && t.window.shown(s.cell)).collect()
}

fn with(places: &[&Place], what: &str) -> f64 {
    places.iter().filter(|p| p.has.iter().any(|h| h == what)).count() as f64
}

/// A country as full as England has its castles and abbeys, alone and in its market towns, each
/// where the ground suits it.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-SITES-CASTLES-001"))]
#[cfg_attr(any(), bloomery("LOCAL-SITES-CASTLES-002"))]
#[cfg_attr(any(), bloomery("LOCAL-SITES-ABBEYS-001"))]
fn castles_and_abbeys_stand_as_thick_as_englands() {
    let g = grid();
    let (t, c, s) = raised(&g, &faithful(&g, true), (45.0, 5.0), 150.0);
    let places = shown(&t, &c);
    let of = |kind| standing(&t, &s, kind);
    let (castles, abbeys, ruins) = (of(Stands::Castle), of(Stands::Abbey), of(Stands::RuinedCastle));
    let km2 = |alone: usize, what: &str| 22_500.0 / (alone as f64 + with(&places, what));
    let (castle, abbey, ruin) = (km2(castles.len(), "castle"), km2(abbeys.len(), "abbey"), km2(ruins.len(), "none"));
    println!("km² to a castle {castle:.0} (England 325), to an abbey {abbey:.0} (130), to a ruin {ruin:.0} (650 to 1300)");
    assert!((230.0..450.0).contains(&castle) && (90.0..190.0).contains(&abbey) && (600.0..1500.0).contains(&ruin));

    // Castles look down on the country, and abbeys lie low, by water and off from the villages.
    let over = |s: &&Site| {
        let near: Vec<usize> = (0..t.window.len()).filter(|&i| t.window.middle(i).angle_to(t.window.middle(s.cell)) * RADIUS_KM < 1.0).collect();
        t.height[s.cell] - near.iter().map(|&i| t.height[i]).sum::<f32>() / near.len() as f32
    };
    let mean = |of: &[&Site], v: &dyn Fn(&&Site) -> f32| of.iter().map(v).sum::<f32>() / of.len() as f32;
    let lived = t.window.distance(|i| c.places.iter().any(|p| p.spot.cell == i));
    assert!(mean(&castles, &over) > 5.0 && mean(&abbeys, &over) < 0.0, "{} {}", mean(&castles, &over), mean(&abbeys, &over));
    assert!(mean(&abbeys, &|s| t.to_water_km[s.cell]) < 0.6 && mean(&abbeys, &|s| lived[s.cell]) > 0.8);
}

/// Where the faith has no monks there are no abbeys, and where few know how nobody builds castles.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-SITES-ABBEYS-001"))]
#[cfg_attr(any(), bloomery("LOCAL-SITES-CASTLES-003"))]
fn only_those_who_would_build_castles_and_abbeys() {
    let g = grid();
    let mut p = faithful(&g, false);
    let (t, c, s) = raised(&g, &p, (45.0, 5.0), 60.0);
    assert!(standing(&t, &s, Stands::Abbey).is_empty() && with(&shown(&t, &c), "abbey") == 0.0);
    assert!(!standing(&t, &s, Stands::Castle).is_empty());
    set(&mut p, ProductId::Technology, &g, |_, _| 2.0);
    let (_, c, s) = raised(&g, &p, (45.0, 5.0), 60.0);
    assert!(s.is_empty() && c.places.iter().all(|p| !p.has.contains(&"castle".to_owned())));
}

/// Two maps that overlap show the same castles, abbeys and ruins, but for a few whose ground each
/// sees a little differently.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-SITES-CASTLES-004"))]
fn a_castle_is_the_same_on_every_map() {
    let g = grid();
    let p = faithful(&g, true);
    let told = |at| {
        let (t, _, s) = raised(&g, &p, at, 90.0);
        s.iter().map(|s| (s.seed.0, (s.kind, s.name.clone(), t.window.middle(s.cell)))).collect::<BTreeMap<_, _>>()
    };
    let (one, other) = (told((45.0, 5.0)), told((45.2, 5.2)));
    let both: Vec<_> = one.iter().filter(|(_, s)| s.2.angle_to(UnitVec3::from_lat_lon(45.1, 5.1)) * RADIUS_KM < 28.0).collect();
    let same = both.iter().filter(|(k, s)| other.get(*k).is_some_and(|o| (o.0, &o.1) == (s.0, &s.1) && o.2.angle_to(s.2) * RADIUS_KM < 1.7)).count();
    println!("{same} of {} in one place", both.len());
    assert!(both.len() > 15 && same as f64 > 0.9 * both.len() as f64, "{same} of {}", both.len());
}

/// More castles stand where two states meet, the world's fort there holds its road, and its shrine
/// in a town is that town's.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-SITES-CASTLES-002"))]
#[cfg_attr(any(), bloomery("LOCAL-SITES-LANDMARKS-001"))]
fn the_worlds_forts_and_shrines_stand_on_the_map() {
    let g = grid();
    let mut p = faithful(&g, false);
    let realm = |name: &str| State { name: name.into(), color: [9; 3], rule: "kingdom".into(), capital: None };
    // In stripes a cell wide every cell is a border's.
    let owner = g.cells().map(|c| 1 + c % 2).collect();
    let count = |p: &Products| {
        let (t, _, s) = raised(&g, p, (45.0, 5.0), 100.0);
        standing(&t, &s, Stands::Castle).len()
    };
    let without = count(&p);
    p.insert(ProductData::States(Partition { owner: Field::from_values(g.spec(), owner), table: Table { rows: [(Key(1), realm("One")), (Key(2), realm("Other"))].into() } }));
    let town = |lon_deg: f64| Settlement {
        name: "Town".into(),
        people: 5000.0,
        lat_deg: 45.0,
        lon_deg,
        culture: Some(Key(1)),
        stands: Vec::new(),
        makes: Vec::new(),
        sells: Vec::new(),
        buys: Vec::new(),
        serves: 0.0,
    };
    p.insert(ProductData::Settlements(Table { rows: [(Key(1), town(4.6)), (Key(2), town(5.4))].into() }));
    let road = Road { from: Key(1), to: Key(2), by: "road".into(), trade: 1.0, carries: Vec::new(), path: vec![[45.0, 4.6], [45.0, 5.4]] };
    p.insert(ProductData::Roads(Table { rows: [(Key(1), road)].into() }));
    let mark =
        |kind: &str, lon_deg: f64, stands: &str| Landmark { name: format!("The {kind}"), kind: kind.into(), lat_deg: 45.0, lon_deg, stands: stands.into(), state: None, faith: None, serves: 0.0 };
    p.insert(ProductData::Landmarks(Table { rows: [(Key(1), mark("fort", 5.0, "road")), (Key(2), mark("holy place", 5.4, "town"))].into() }));
    let (t, c, s) = raised(&g, &p, (45.0, 5.0), 100.0);
    let castles = standing(&t, &s, Stands::Castle).len();
    assert!(castles as f64 > 1.3 * without as f64, "{castles} on the border, {without} within a state");
    let of = |k| s.iter().find(|s| s.landmark == Some(Key(k))).unwrap();
    let road = t.window.distance(|i| c.ways.iter().any(|w| w.rank == Rank::Road && w.cells.contains(&i)));
    assert!(of(1).kind == Stands::Fort && of(1).name == "The fort" && road[of(1).cell] < 1.0, "{} km off", road[of(1).cell]);
    assert_eq!((of(2).kind, of(2).cell), (Stands::HolyPlace, c.town(Key(2)).unwrap().spot.cell));
}

/// A castle is added, another renamed and made a ruin, a third taken away.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-SITES-HAND-001"))]
fn castles_change_as_marked() {
    let g = grid();
    let p = faithful(&g, false);
    let (at, km) = ((45.0, 5.0), 100.0);
    let (t, _, before) = raised(&g, &p, at, km);
    let castles = standing(&t, &before, Stands::Castle);
    let of = |m: Mark| Mark { at: [45.0, 5.0], ..m };
    let changed = Mark { id: id(castles[0].seed), name: Some("Old Keep".into()), kind: Some("ruined castle".into()), ..Mark::default() };
    let gone = Mark { id: id(castles[1].seed), gone: true, ..Mark::default() };
    let mut marks = Marks::default();
    marks.add(Marks { sites: vec![of(changed), of(gone), of(Mark { kind: Some("abbey".into()), ..Mark::default() })], ..Marks::default() }).unwrap();
    let (_, _, after) = marked(&g, &p, at, km, &marks);
    let keep = after.iter().find(|s| s.seed == castles[0].seed).unwrap();
    assert_eq!((keep.name.as_str(), keep.kind), ("Old Keep", Stands::RuinedCastle));
    assert!(after.iter().all(|s| s.seed != castles[1].seed));
    let new: Vec<&Site> = after.iter().filter(|s| s.kind == Stands::Abbey).collect();
    assert!(new.len() == 1 && new[0].name.ends_with(" Abbey") && new[0].name.len() > 7, "{new:?}");
}
