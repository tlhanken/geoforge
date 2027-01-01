//! The menu of a world's maps.

use geoforge_core::product::ProductId;
use geoforge_pipeline::views::View;
use geoforge_report::menu::{Item, listed, menu};

/// Every map there is has its place in the menu, once, and no two one label.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-REPORT-REPORT-006"))]
fn every_map_has_its_place() {
    let not_maps = [ProductId::TectonicEvents, ProductId::GeologyEvents, ProductId::Deposits].map(ProductId::name);
    let all: Vec<&str> = View::all().into_iter().map(View::name).chain(ProductId::ALL.into_iter().map(ProductId::name)).filter(|n| !not_maps.contains(n)).collect();
    let shown = menu(&all);
    let unlisted: Vec<&str> = shown.iter().filter(|i| i.group == "Other").map(|i| i.name).collect();
    assert!(unlisted.is_empty(), "no place for {unlisted:?}");
    let listed: Vec<Item> = listed().collect();
    for (k, Item { name, label, .. }) in listed.iter().enumerate() {
        assert!(all.contains(name), "{name} is no map");
        assert!(listed[..k].iter().all(|i| i.name != *name && i.label != *label), "{name} twice");
    }
}

/// A menu holds only the maps there are, in its order, whatever order they come in.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-REPORT-REPORT-006"))]
fn a_menu_keeps_its_order() {
    let got: Vec<(&str, &str)> = menu(&["gold", "mystery", "rivers", "elevation", "appearance"]).iter().map(|i| (i.name, i.group)).collect();
    assert_eq!(got, [("appearance", "Overview"), ("elevation", "Overview"), ("rivers", "Land and rivers"), ("gold", "Metals"), ("mystery", "Other")]);
}

/// One map tells of all the animals: how many live where, or with an id where that one does, each
/// with its key; an animal the world has not is refused.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-REPORT-REPORT-007"))]
fn animals_have_one_map() {
    use geoforge_core::grid::GridSpec;
    use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld, loaded::Loaded};
    use geoforge_render::Legend;
    use geoforge_render::animals::{asked, drawn};
    assert_eq!([asked("creatures"), asked("creatures/wolf"), asked("biome")], [Some(None), Some(Some("wolf")), None]);
    let dir = std::env::temp_dir().join(format!("geoforge-animals-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let new = NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: geoforge_core::seed::Seed(7), grid: GridSpec::Equirect { width: 64, height: 32 }, body: None, system: None, focus: None };
    let mut w = pipe::create_world(&dir, &new).unwrap();
    pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    let l = Loaded::load(w).unwrap();
    let map = |id| drawn(id, l.living().unwrap(), (&l.products, &l.grid, l.body.exterior.radius_km));
    assert!(matches!(map(None).unwrap().unwrap().1, Legend::Ramp { units: "kinds of animal", .. }));
    let widest = l.products.creatures().unwrap().rows.values().max_by_key(|c| c.reach.iter().map(|r| r[1]).sum::<u32>()).unwrap();
    assert!(matches!(map(Some(&widest.kind.id)).unwrap().unwrap().1, Legend::Classes(key) if !key.is_empty()));
    assert!(map(Some("gryphon")).unwrap_err().to_string().contains("no gryphon lives"));
    std::fs::remove_dir_all(&dir).unwrap();
}
