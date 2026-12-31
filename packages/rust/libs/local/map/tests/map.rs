//! A map of a place on a small generated world: what its page and files hold.

use geoforge_core::grid::{Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_local_map::{LocalMap, Options, make};
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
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
