//! What a hand sets down on small maps made for it.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{EquirectGrid, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Network, Partition, Table};
use geoforge_marks::{Ground, NEAR_KM, Said, check};
use geoforge_products::surface::{BiomeClass, Settlement, State};
use geoforge_products::{ProductData, Products};
use serde_json::json;

const R: f64 = 6371.0;

fn grid() -> EquirectGrid {
    EquirectGrid::new(360, 180).unwrap()
}

fn said(v: serde_json::Value) -> Said {
    serde_json::from_value(v).unwrap()
}

/// The world west of the 100th meridian east is land.
fn land(g: &EquirectGrid) -> Vec<bool> {
    g.cells().map(|c| g.center(c).to_lat_lon().lon_deg < 100.0).collect()
}

fn ground<'a>(g: &'a EquirectGrid, land: &'a [bool]) -> Ground<'a> {
    let row = |_, k: Key, _: &[u32]| serde_json::to_value(State { name: format!("New {}", k.0), color: [9; 3], rule: "kingdom".into(), capital: None }).ok();
    Ground { grid: g, radius_km: R, seed: Seed(4), land, fill: Box::leak(Box::new(row)) }
}

fn at(g: &EquirectGrid, lat: f64, lon: f64) -> usize {
    g.locate(UnitVec3::from_lat_lon(lat, lon)) as usize
}

fn way(points: &[(f64, f64)]) -> Vec<UnitVec3> {
    points.iter().map(|p| UnitVec3::from_lat_lon(p.0, p.1)).collect()
}

/// One state holds the north, and nobody the south.
fn states(g: &EquirectGrid) -> ProductData {
    let owner = g.cells().map(|c| u32::from(g.center(c).to_lat_lon().lat_deg > 0.0)).collect();
    let mut table = Table::new();
    table.insert(Key(1), State { name: "Old".into(), color: [1; 3], rule: "empire".into(), capital: None });
    ProductData::States(Partition { owner: Field::from_values(g.spec(), owner), table })
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-REGIONS-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-REGIONS-002"))]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-REGIONS-003"))]
fn land_goes_to_a_region_or_to_none() {
    let g = grid();
    let land = land(&g);
    let ground = ground(&g, &land);
    let mut data = states(&g);
    let cells = [at(&g, -10.5, 90.5), at(&g, -10.5, 110.5)];
    // From the north the state takes the south, and no sea.
    geoforge_marks::region(ground, &mut data, &cells, None, (10.5, 90.5), &Said::new());
    let holds = |d: &ProductData, c: usize| d.owners().unwrap()[c];
    assert_eq!(cells.map(|c| holds(&data, c)), [1, 0]);
    // From where nobody rules, the brush takes the land from whoever has it.
    geoforge_marks::region(ground, &mut data, &cells, None, (-40.5, 90.5), &Said::new());
    assert_eq!(holds(&data, cells[0]), 0);
    // A new one is filled in as its layer would, but for what is said of it.
    let new = geoforge_marks::next(&data).unwrap();
    assert!(new >= geoforge_marks::FIRST_KEY);
    geoforge_marks::region(ground, &mut data, &cells, Some(new), (0.5, 0.5), &said(json!({"rule": "republic"})));
    let ProductData::States(p) = &data else { panic!("states") };
    let row = p.row_at(cells[0] as u32).unwrap();
    assert_eq!((row.name.as_str(), row.rule.as_str()), (format!("New {new}").as_str(), "republic"));
    // Said anew, and read back: what may be said of it, and nothing else.
    geoforge_marks::change(ground, &mut data, (-10.5, 90.5), &said(json!({"name": "Mine"})));
    assert_eq!(geoforge_marks::read(ground, &data, (-10.5, 90.5)).unwrap(), said(json!({"name": "Mine", "rule": "republic"})));
    assert!(geoforge_marks::read(ground, &data, (-40.5, 90.5)).is_none());
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-REGIONS-004"))]
fn a_map_of_kinds_takes_only_its_own() {
    let g = grid();
    let mut table = Table::new();
    for (k, name) in [(1, "Steppe"), (2, "Taiga")] {
        table.insert(Key(k), BiomeClass { slug: name.to_lowercase(), name: name.into(), color: [k as u8; 3], tags: Vec::new() });
    }
    let mut data = ProductData::Biome(Partition { owner: Field::from_values(g.spec(), vec![1; g.len()]), table });
    assert_eq!(geoforge_marks::kinds(&data).iter().map(|k| (k.kind, k.name.as_str())).collect::<Vec<_>>(), [(1, "Steppe"), (2, "Taiga")]);
    geoforge_marks::set_kind(&mut data, &[5, 6], 2);
    geoforge_marks::set_kind(&mut data, &[7], 3);
    assert_eq!(data.owners().unwrap()[4..8], [1, 2, 2, 1]);
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-FLOWS-001"))]
fn winds_go_the_way_they_are_combed() {
    let g = grid();
    for (lat, lon, to, heads) in [(0.5, 10.5, (0.5, 20.5), [1.0, 0.0]), (45.5, 170.5, (55.5, 170.5), [0.0, 1.0]), (-60.5, 100.5, (-60.5, 99.5), [-1.0, 0.0])] {
        let mut data = ProductData::WindJan(Field::from_values(g.spec(), vec![[1.0, 1.0]; g.len()]));
        let c = at(&g, lat, lon);
        geoforge_marks::comb(&g, &mut data, &[(c, 0.0), (0, 1.0)], &way(&[(lat, lon), to]), 12.0);
        let f = &data.vector().unwrap().values;
        assert!((f64::from(f[c][0]) - 12.0 * heads[0]).abs() < 0.3 && (f64::from(f[c][1]) - 12.0 * heads[1]).abs() < 0.3, "{:?} at {lat}, {lon}", f[c]);
        assert_eq!(f[0], [1.0, 1.0], "nothing at the brush's edge");
    }
}

fn flow(data: &ProductData, cell: usize) -> Option<f64> {
    let ProductData::Rivers(net) = data else { panic!("rivers") };
    net.nodes.get(Key(cell as u64 + 1)).map(|n| n.discharge_m3_s)
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-LINES-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-LINES-002"))]
fn a_river_runs_to_the_sea_or_into_another() {
    let g = grid();
    let land = land(&g);
    let ground = ground(&g, &land);
    let still = |c: u32| !land[c as usize];
    let line = |from: (f64, f64), to: (f64, f64)| way(&(0..=60).map(|k| (from.0 + (to.0 - from.0) * f64::from(k) / 60.0, from.1 + (to.1 - from.1) * f64::from(k) / 60.0)).collect::<Vec<_>>());
    let none = ProductData::Rivers(Network::default());
    let mut data = none.clone();
    geoforge_marks::river(ground, &mut data, &line((0.5, 80.5), (0.5, 110.5)), 1000.0, still);
    let one = data.clone();
    assert_eq!((flow(&data, at(&g, 0.5, 80.5)), flow(&data, at(&g, 0.5, 100.5)), flow(&data, at(&g, 0.5, 102.5))), (Some(1000.0), Some(1000.0), None), "to its mouth and no further");
    // Another runs into it, and is carried down with it.
    geoforge_marks::river(ground, &mut data, &line((20.5, 90.5), (-20.5, 90.5)), 500.0, still);
    assert_eq!((flow(&data, at(&g, 0.5, 85.5)), flow(&data, at(&g, 0.5, 95.5)), flow(&data, at(&g, -5.5, 90.5))), (Some(1000.0), Some(1500.0), None));
    // Dried up along its lower half, and given back.
    let dried = |c: u32| (c as usize).abs_diff(at(&g, 0.5, 97.5)) < 5;
    let mut dry = one.clone();
    geoforge_marks::dry(&mut dry, dried);
    assert!(flow(&dry, at(&g, 0.5, 97.5)).is_none() && flow(&dry, at(&g, 0.5, 85.5)).is_some());
    let ProductData::Rivers(net) = &dry else { panic!("rivers") };
    assert!(net.edges.iter().all(|e| net.nodes.get(e.to).is_some()), "no stretch goes nowhere");
    geoforge_marks::give_back_rivers(&mut dry, &one, dried);
    assert!(g.cells().all(|c| flow(&dry, c as usize) == flow(&one, c as usize)));
}

fn towns() -> Table<Settlement> {
    let mut t = Table::new();
    for (k, lon) in [(1, 0.5), (2, 40.5)] {
        let town = Settlement { name: format!("Town {k}"), people: 1e4, lat_deg: 0.5, lon_deg: lon, culture: None, stands: vec![], makes: vec![], sells: vec![], buys: vec![], serves: 1e4 };
        t.insert(Key(k), town);
    }
    t
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-LINES-003"))]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-LINES-004"))]
fn a_road_joins_two_towns_and_is_taken_up() {
    let g = grid();
    let land = land(&g);
    let ground = ground(&g, &land);
    let mut data = ProductData::Roads(Table::new());
    let count = |d: &ProductData| if let ProductData::Roads(t) = d { t.len() } else { 0 };
    geoforge_marks::road(ground, &mut data, &towns(), &way(&[(0.0, 0.0), (0.0, 1.0)]));
    geoforge_marks::road(ground, &mut data, &towns(), &way(&[(0.0, 0.0), (60.0, 60.0)]));
    assert_eq!(count(&data), 0, "from a town to itself, or to none");
    geoforge_marks::road(ground, &mut data, &towns(), &way(&[(1.0, 1.0), (5.0, 20.0), (1.0, 40.0)]));
    let ProductData::Roads(t) = &data else { panic!("roads") };
    let road = t.rows.values().next().unwrap();
    assert_eq!((road.from, road.to, road.by.as_str(), road.path.len()), (Key(1), Key(2), "road", 3));
    assert_eq!((road.path[0], road.path[2]), ([0.5, 0.5], [0.5, 40.5]), "from the one to the other");
    geoforge_marks::remove(ground, &mut data, (40.0, 20.0));
    assert_eq!(count(&data), 1, "too far off to mean it");
    geoforge_marks::remove(ground, &mut data, (5.5, 20.0));
    assert_eq!(count(&data), 0);
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-PLACES-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-PLACES-002"))]
fn places_are_put_moved_changed_and_removed() {
    let g = grid();
    let land = land(&g);
    let ground = ground(&g, &land);
    let mut about = Products::new();
    about.insert(states(&g));
    for (empty, first) in [
        (ProductData::Landmarks(Table::new()), json!({"name": "Keep"})),
        (ProductData::Passes(Table::new()), json!({"name": "High Gap", "hauled": "pack_beasts"})),
        (ProductData::Deposits(Table::new()), json!({"kind": "iron"})),
    ] {
        let mut data = empty.clone();
        geoforge_marks::put(ground, &mut data, &about, (10.0, 120.0), &said(first.clone()));
        assert!(geoforge_marks::places(&data).is_empty(), "none stands in the sea");
        geoforge_marks::put(ground, &mut data, &about, (10.0, 20.0), &said(first.clone()));
        if let ProductData::Landmarks(t) = &data {
            assert_eq!(t.rows.values().next().unwrap().state, Some(Key(1)), "the fort of whose land it is");
        }
        let was = data.clone();
        geoforge_marks::move_place(ground, &mut data, (10.5, 20.0), (10.0, 120.0));
        assert!(data == was, "nor is it moved there");
        geoforge_marks::move_place(ground, &mut data, (10.5, 20.0), (30.0, 40.0));
        let places = geoforge_marks::places(&data);
        assert_eq!(places[0].0, (30.0, 40.0));
        assert!(first.as_object().unwrap().iter().all(|(k, v)| &places[0].1[k] == v));
        let off = 30.0 + 1.1 * (NEAR_KM / R).to_degrees();
        geoforge_marks::remove(ground, &mut data, (off, 40.0));
        assert_eq!(geoforge_marks::places(&data).len(), 1);
        // What the world made on the land it left and on that it went to is given back.
        geoforge_marks::give_back_places(ground, &mut data, &was, |_| true);
        assert!(data == was);
        geoforge_marks::remove(ground, &mut data, (10.0, 20.0));
        assert!(data == empty);
    }
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-PLACES-003"))]
fn a_name_is_set_down_at_sea_too() {
    let g = grid();
    let land = land(&g);
    let ground = ground(&g, &land);
    let mut data = ProductData::Features(Table::new());
    for (lon, name) in [(120.0, "Lonely"), (20.0, "Bare")] {
        geoforge_marks::put(ground, &mut data, &Products::new(), (10.0, lon), &said(json!({"name": name})));
    }
    let ProductData::Features(t) = &data else { panic!("names") };
    let mut told: Vec<_> = t.rows.values().map(|f| f.titled()).collect();
    told.sort();
    assert_eq!(told, ["Bare Mountains", "Lonely Sea"]);
    assert!(t.rows.values().all(|f| f.covers(at(&g, f.lat_deg, f.lon_deg) as u32)));
    geoforge_marks::change(ground, &mut data, (10.0, 120.0), &said(json!({"kind": "ocean"})));
    assert_eq!(geoforge_marks::read(ground, &data, (10.0, 120.0)).unwrap()["kind"], "ocean");
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-MARKS-REGIONS-005"))]
fn only_what_may_be_said_is_taken() {
    assert!(check(ProductId::States, &said(json!({"name": "Alland", "rule": "duchy"}))).is_ok());
    assert!(check(ProductId::Lakes, &said(json!({"endorheic": true, "surface_elevation_m": 12}))).is_ok());
    let refused = [
        (ProductId::States, json!({"rule": "mob"}), "kingdom"),
        (ProductId::States, json!({"name": " "}), "letters"),
        (ProductId::States, json!({"capital": 3}), "no capital"),
        (ProductId::Deposits, json!({"ore_mt": -1}), "between"),
        (ProductId::Lakes, json!({"endorheic": "yes"}), "so or not"),
        (ProductId::Elevation, json!({"name": "x"}), "no name"),
    ];
    for (map, v, why) in refused {
        let e = check(map, &said(v)).unwrap_err();
        assert!(e.contains(why), "{e}");
    }
}
