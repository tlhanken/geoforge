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
