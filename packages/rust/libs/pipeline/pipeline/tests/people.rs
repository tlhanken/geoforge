//! People end to end: a new world is medieval all over; half of it painted modern holds more
//! people there and as many elsewhere, and knows its deposits; a painted density stands.

use geoforge_analysis::ground::Ground;
use geoforge_body::{Archetype, Species};
use geoforge_core::grid::{Grid, GridSpec};
use geoforge_core::product::{LayerId, ProductId};
use geoforge_core::seed::Seed;
use geoforge_people::People;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::Generator;
use geoforge_store::World;

const WIDTH: u32 = 128;

/// Paint the west half of a product's map with one 16-bit value.
fn paint_west(w: &mut World, product: ProductId, value: u16) {
    let folder = pipe::edit_folder(w);
    pipe::export(w, &[product], &folder, &Default::default()).unwrap();
    let png = folder.join(format!("{}.png", product.name()));
    let mut img = image::open(&png).unwrap().into_luma16();
    img.enumerate_pixels_mut().filter(|(x, _, _)| *x < WIDTH / 2).for_each(|(_, _, px)| px.0[0] = value);
    img.save(&png).unwrap();
    pipe::import(w, product, &folder, false).unwrap();
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-004"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-TECHNOLOGY-002"))]
fn the_density_follows_a_painted_technology() {
    let dir = std::env::temp_dir().join(format!("geoforge-people-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let grid = GridSpec::Equirect { width: WIDTH, height: WIDTH / 2 };
    let mut w = pipe::create_world(&dir, &NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: Seed(7), grid, body: None, system: None, focus: None }).unwrap();
    let (before, _) = pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    assert!(before.technology().unwrap().values.iter().all(|&t| t == 3.0));

    // Half way up the technology map's 0 to 10: modern.
    paint_west(&mut w, ProductId::Technology, 32_768);
    let (after, _) = pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    let body = w.load_body().unwrap();
    let cells = grid.build().unwrap();
    let ground = Ground::read(&after, &cells, &body).unwrap();
    let west = |c: usize| c as u32 % WIDTH < WIDTH / 2;
    let count = |p: &geoforge_products::Products, side: bool| -> f64 { (0..cells.len()).filter(|&c| west(c) == side).map(|c| f64::from(p.population().unwrap().values[c]) * ground.area_km2(c)).sum() };
    assert!(count(&after, true) > 5.0 * count(&before, true), "modern land feeds many times more: {} {}", count(&before, true), count(&after, true));
    assert!((count(&after, false) / count(&before, false) - 1.0).abs() < 1e-6, "the rest is as it was");

    // Uranium is known where the people are modern, and flint everywhere.
    let place = |lon: f64| pipe::place::report(&w, 10.0, lon, 300.0, 0.0, 30.0).unwrap();
    let (modern, medieval) = (place(-60.0), place(60.0));
    assert_eq!((modern.technology, medieval.technology), (Some("modern"), Some("medieval")));
    let knows = |r: &pipe::place::PlaceReport, late: bool| r.deposits.iter().filter(|d| ["uranium", "aluminium", "lithium", "rare_earths"].contains(&d.kind) == late).all(|d| d.known);
    assert!(knows(&modern, true) && knows(&modern, false));
    assert!(medieval.deposits.iter().all(|d| d.kind != "uranium" || !d.known));

    // 10 to a square kilometre, painted.
    paint_west(&mut w, ProductId::Population, 100);
    let (painted, _) = pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    let off: Vec<f32> = (0..cells.len()).filter(|&c| west(c)).map(|c| painted.population().unwrap().values[c]).filter(|v| (v - 10.0).abs() > 0.051).collect();
    assert!(off.is_empty(), "a painted density stands: {off:?}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-005"))]
fn nobody_lives_where_nobody_can_breathe() {
    assert_eq!(People::LAYER, LayerId::People);
    let mut world = Archetype::Earth.context(geoforge_core::key::Key(1), "Earth");
    assert!(People::applies(&world).is_ok());
    for shell in &mut world.interior.shells {
        if shell.kind == geoforge_body::ShellKind::Atmosphere {
            shell.composition = geoforge_body::Composition::from_moles(&[(Species::Nitrogen, 0.99), (Species::CarbonDioxide, 0.01)]);
        }
    }
    assert!(People::applies(&world).unwrap_err().0.contains("breathe"));
    assert!(People::applies(&Archetype::Mars.context(geoforge_core::key::Key(1), "Mars")).is_err(), "no open water");
}
