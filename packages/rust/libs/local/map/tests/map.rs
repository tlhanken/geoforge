//! A map of a place on a small generated world: what its page and files hold.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_local_map::{LocalMap, Marks, Options, make, mark, take_back};
use geoforge_local_terrain::Water;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::surface::{FeatureKind, Living, Settlement, waters_by};
use geoforge_store::World;
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::OnceLock;

const OPTIONS: Options = Options { km: 40.0, cell_km: 0.4 };

/// A generated world, and the middle of its most crowded country.
fn world() -> (World, f64, f64) {
    static MADE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!("geoforge-local-map-{}-{}", std::process::id(), MADE.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
    let _ = std::fs::remove_dir_all(&dir);
    let new = NewWorld {
        recipe: geoforge_systems::Recipe::Habitable,
        seed: Seed(5),
        grid: GridSpec::Equirect { width: 128, height: 64 },
        body: Some(geoforge_body::Archetype::Earth.context(Key(1), "Earth")),
        system: None,
        focus: None,
    };
    let mut world = pipe::create_world(&dir, &new).unwrap();
    pipe::generate(&mut world, &GenerateOptions::default(), |_| {}).unwrap();
    let w = world.snapshot().unwrap();
    let people = &w.products.population().unwrap().values;
    let fullest = w.grid.cells().max_by(|&a, &b| people[a as usize].total_cmp(&people[b as usize])).unwrap();
    let at = w.grid.center(fullest).to_lat_lon();
    (world, at.lat_deg, at.lon_deg)
}

/// The files of one map of it, and the map.
fn mapped() -> &'static (LocalMap, BTreeMap<&'static str, Vec<u8>>) {
    static MAP: OnceLock<(LocalMap, BTreeMap<&'static str, Vec<u8>>)> = OnceLock::new();
    MAP.get_or_init(|| {
        let (world, lat, lon) = world();
        let map = make(&world, lat, lon, OPTIONS).unwrap();
        let again = make(&world, lat, lon, OPTIONS).unwrap();
        assert_eq!(map.terrain.height, again.terrain.height);
        let files: BTreeMap<_, _> = map.files().unwrap().into_iter().collect();
        assert!(files == again.files().unwrap().into_iter().collect(), "the same each time");
        let _ = std::fs::remove_dir_all(&world.root);
        (map, files)
    })
}

fn read(name: &str) -> Value {
    serde_json::from_slice(&mapped().1[name]).unwrap()
}

#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-001"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-002"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-004"))]
fn the_page_stands_alone_and_tells_every_place() {
    let (map, files) = mapped();
    let page = std::str::from_utf8(&files["map.html"]).unwrap();
    assert!(!page.contains("http://") && !page.contains("https://"), "it asks nothing of the web");
    assert!(["@TITLE@", "@PICTURE@", "@KNOWN@"].iter().all(|mark| !page.contains(mark)));
    let known = page.split("type=\"application/json\">").nth(1).unwrap().split("</script>").next().unwrap();
    assert!(!known.contains('<'), "no name can end the script");
    let known: Value = serde_json::from_str(known).unwrap();
    let shown = map.country.places.iter().filter(|p| map.terrain.window.shown(p.spot.cell)).count();
    let places = known["places"].as_array().unwrap();
    assert!(shown > 20 && places.len() == shown, "{shown}");
    assert!(places.iter().all(|p| !p["told"]["name"].as_str().unwrap().is_empty() && !p["told"]["households"].as_array().unwrap().is_empty()));
    let sites = known["sites"].as_array().unwrap();
    assert!(!sites.is_empty() && sites.len() == map.sites.iter().filter(|s| map.terrain.window.shown(s.cell)).count());
    assert!(sites.iter().all(|s| ["name", "kind", "why"].iter().all(|k| !s["stands"][k].as_str().unwrap().is_empty())));
    assert!((known["people"].as_f64().unwrap() - map.people()).abs() <= 0.5);
}

#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-005"))]
fn great_rivers_are_called_as_on_the_worlds_map() {
    let (world, ..) = world();
    let w = world.snapshot().unwrap();
    let greatest = w.products.features().unwrap().rows.values().filter(|f| !f.course.is_empty() && f.lat_deg.abs() < 60.0).max_by(|a, b| a.size.total_cmp(&b.size)).unwrap();
    // A cell of so small a world is wide, and the river bends within it.
    let map = make(&world, greatest.lat_deg, greatest.lon_deg, Options { km: 200.0, cell_km: 2.0 }).unwrap();
    let _ = std::fs::remove_dir_all(&world.root);
    let called: Vec<&str> = map.rivers.iter().map(|r| r.name.as_str()).collect();
    assert!(called.contains(&greatest.name.as_str()), "{} is not among {called:?}", greatest.name);
}

#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-008"))]
fn camps_are_told_by_season_and_counted_once() {
    let (world, ..) = world();
    let w = world.snapshot().unwrap();
    let (people, folk) = (&w.products.population().unwrap().values, w.products.cultures().unwrap());
    let herding = w.grid.cells().filter(|&c| w.grid.center(c).to_lat_lon().lat_deg.abs() < 60.0 && folk.row_at(c).is_some_and(|k| k.living == Living::Herding));
    let at = w.grid.center(herding.max_by(|&a, &b| people[a as usize].total_cmp(&people[b as usize])).expect("herders live there")).to_lat_lon();
    let map = make(&world, at.lat_deg, at.lon_deg, Options { km: 80.0, cell_km: 0.8 }).unwrap();
    let _ = std::fs::remove_dir_all(&world.root);
    let places: Value = serde_json::from_slice(&map.files().unwrap().into_iter().find(|f| f.0 == "places.geojson").unwrap().1).unwrap();
    let told: Vec<&Value> = places["features"].as_array().unwrap().iter().map(|f| &f["properties"]).filter(|p| !p["moves"].is_null()).collect();
    let (away, home): (Vec<&Value>, Vec<&Value>) = told.iter().partition(|p| p["away"] == true);
    assert!(!away.is_empty() && !home.is_empty(), "{} and {}", away.len(), home.len());
    for p in &told {
        let seasons = [&p["season"], &p["moves"]["season"]].map(|s| s.as_str().unwrap());
        assert!(seasons == ["summer", "winter"] || seasons == ["winter", "summer"], "{seasons:?}");
        assert!(p["moves"]["km"].as_f64().unwrap() > 0.0 && p["moves"]["to"].as_array().unwrap().len() == 2);
    }
    assert!(away.iter().all(|p| p["id"].is_null()), "they are changed where they are counted");
    let counted: f64 = places["features"].as_array().unwrap().iter().map(|f| &f["properties"]).filter(|p| p["away"] != true).map(|p| p["people"].as_f64().unwrap()).sum();
    assert!((counted - map.people()).abs() < 1.0);
}

#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-006"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-007"))]
fn seas_are_named_and_places_told_by_them() {
    let (world, ..) = world();
    let w = world.snapshot().unwrap();
    let named = w.products.features().unwrap();
    let sea = |s: &Settlement| waters_by(named, &w.grid, w.grid.locate(UnitVec3::from_lat_lon(s.lat_deg, s.lon_deg))).into_iter().find(|f| f.kind != FeatureKind::River && f.kind != FeatureKind::Lake);
    let (port, sea) = w.products.towns().into_iter().filter(|s| s.lat_deg.abs() < 60.0).find_map(|s| Some((s, sea(s)?))).unwrap();
    let map = make(&world, port.lat_deg, port.lon_deg, Options { km: 400.0, cell_km: 4.0 }).unwrap();
    assert!(map.sheets.iter().any(|s| s.name == sea.titled()), "{} is not on its map", sea.titled());
    let _ = std::fs::remove_dir_all(&world.root);
    let waters: Value = serde_json::from_slice(&map.files().unwrap().into_iter().find(|f| f.0 == "waters.geojson").unwrap().1).unwrap();
    assert_eq!(waters["features"].as_array().unwrap().iter().filter(|f| f["geometry"]["type"] == "Point").count(), map.sheets.len());
    assert!(map.sheets.iter().all(|s| matches!(map.terrain.water[s.middle], Water::Sea | Water::Lake)), "each name lies on its water");
    assert_eq!(map.by.len(), map.country.places.len());
    let river = |b: &String| map.rivers.iter().any(|r| *b == format!("the River {}", r.name));
    let told: Vec<&String> = map.by.iter().flatten().collect();
    assert!(told.iter().any(|b| river(b)) && told.iter().all(|b| river(b) || map.sheets.iter().any(|s| s.spoken == **b)));
}

#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-FILES-001"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-FILES-002"))]
fn other_programs_can_place_the_files_on_the_globe() {
    let (map, files) = mapped();
    let (lat, lon) = map.centre;
    let near = |p: &Value| (p[1].as_f64().unwrap() - lat).abs() < 0.4 && ((p[0].as_f64().unwrap() - lon + 540.0).rem_euclid(360.0) - 180.0).abs() < 0.7 / lat.to_radians().cos();
    for name in ["places.geojson", "ways.geojson", "waters.geojson", "deposits.geojson", "sites.geojson"] {
        let all = read(name);
        assert_eq!(all["type"], "FeatureCollection", "{name}");
        for f in all["features"].as_array().unwrap() {
            let at = &f["geometry"]["coordinates"];
            assert!(if f["geometry"]["type"] == "Point" { near(at) } else { at.as_array().unwrap().len() > 1 && near(&at[0]) }, "{name}: {at}");
        }
    }
    let about = read("map.json");
    let height = image::load_from_memory(&files["height.png"]).unwrap().into_luma16();
    assert_eq!((height.width(), height.height()), (100, 100));
    let (least, most) = (about["height_png"]["metres_at_0"].as_f64().unwrap(), about["height_png"]["metres_at_65535"].as_f64().unwrap());
    let w = &map.terrain.window;
    let i = (w.margin + 50) * w.width + w.margin + 50;
    let read = least + f64::from(height.get_pixel(50, 50).0[0]) / 65535.0 * (most - least);
    assert!((read - f64::from(map.terrain.height[i])).abs() < 0.1);
    let cover = image::load_from_memory(&files["cover.png"]).unwrap().into_luma8();
    assert!(cover.pixels().all(|p| about["cover_png"].get(p.0[0].to_string()).is_some()), "every grey is told of");
    let placed: Vec<f64> = std::str::from_utf8(&files["height.pgw"]).unwrap().lines().map(|l| l.parse().unwrap()).collect();
    assert!((placed[5] + 50.0 * placed[3] - lat).abs() < 0.01 && (placed[4] + 50.0 * placed[0] - lon).abs() < 0.01, "{placed:?}");
}

/// What is changed is kept among the world's edits, shown on every map there, and taken back.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-MAP-CHANGE-001"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-CHANGE-002"))]
#[cfg_attr(any(), bloomery("LOCAL-MAP-CHANGE-003"))]
fn a_map_is_changed_and_given_back() {
    let (world, lat, lon) = world();
    let before = make(&world, lat, lon, OPTIONS).unwrap();
    let w = &before.terrain.window;
    let at = |i: usize| w.at((i % w.width) as f64 + 0.5, (i / w.width) as f64 + 0.5);
    let near = |i: usize| (at(i).0 - lat).hypot(at(i).1 - lon);
    let home = before.country.places.iter().filter(|p| p.spot.town.is_none()).min_by(|a, b| near(a.spot.cell).total_cmp(&near(b.spot.cell))).unwrap().spot.clone();
    let at = at(home.cell);
    let elsewhere = [if lat > 0.0 { lat - 30.0 } else { lat + 30.0 }, lon];
    let marks = |name: &str| -> Marks {
        serde_json::from_value(serde_json::json!({ "places": [
            { "id": format!("{:016x}", home.seed.0), "at": [at.0, at.1], "name": name },
            { "at": elsewhere, "name": "Farby" },
        ] }))
        .unwrap()
    };
    assert!(mark(&world, marks(" ")).is_err() && !world.edits_dir().join("local.json").exists(), "nothing kept of what cannot be");
    mark(&world, marks("Ashby")).unwrap();
    let called = |m: &LocalMap| m.country.places.iter().find(|p| p.spot.seed == home.seed).unwrap().spot.name.clone();
    let beside = make(&world, lat + 0.05, lon, OPTIONS).unwrap();
    assert_eq!((called(&beside).as_str(), beside.changes), ("Ashby", 1));
    let page = beside.page_to_change("/keep", "/back").unwrap();
    assert!(page.contains("id=\"change\"") && page.contains("\"/keep\"") && page.contains("Ashby"));
    assert!(!beside.page().unwrap().contains("id=\"change\""));
    take_back(&world, lat, lon, OPTIONS).unwrap();
    let after = make(&world, lat, lon, OPTIONS).unwrap();
    assert_eq!((called(&after), after.changes, after.country.places.len()), (home.name.clone(), 0, before.country.places.len()));
    let left = geoforge_local_map::marks(&world).unwrap();
    let _ = std::fs::remove_dir_all(&world.root);
    assert_eq!(left.places.iter().map(|p| p.name.as_deref()).collect::<Vec<_>>(), [Some("Farby")]);
}
