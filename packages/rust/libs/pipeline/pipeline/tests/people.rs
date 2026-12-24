//! People end to end: a new world is medieval all over; half of it painted modern holds more
//! people there and as many elsewhere, and knows its deposits; a painted density stands.

use geoforge_analysis::ground::Ground;
use geoforge_body::{Archetype, Species};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, ProductId};
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Network, Partition, Table};
use geoforge_people::homelands::Homeland;
use geoforge_people::{People, PeopleParams};
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::{Generator, ProductData, Products, RunContext};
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
    let crowded = |side: bool| (0..cells.len()).filter(|&c| west(c) == side).max_by(|&a, &b| after.population().unwrap().values[a].total_cmp(&after.population().unwrap().values[b])).unwrap();
    let place = |side: bool| {
        let at = cells.center(crowded(side) as u32).to_lat_lon();
        pipe::place::report(&w, at.lat_deg, at.lon_deg, 300.0, 0.0, 30.0).unwrap()
    };
    let (modern, medieval) = (place(true), place(false));
    assert!(modern.culture.is_some() && modern.people.is_some_and(|n| n > 0.0));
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
    let mut world = Archetype::Earth.context(Key(1), "Earth");
    assert!(People::applies(&world).is_ok());
    for shell in &mut world.interior.shells {
        if shell.kind == geoforge_body::ShellKind::Atmosphere {
            shell.composition = geoforge_body::Composition::from_moles(&[(Species::Nitrogen, 0.99), (Species::CarbonDioxide, 0.01)]);
        }
    }
    assert!(People::applies(&world).unwrap_err().0.contains("breathe"));
    assert!(People::applies(&Archetype::Mars.context(Key(1), "Mars")).is_err(), "no open water");
}

/// Two peoples set by hand: each family lives round its homeland, its cultures have mothers
/// among it, and a culture given another step of technology holds more people.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-005"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-006"))]
fn peoples_part_into_families_of_cultures() {
    let grid = GridSpec::Equirect { width: 2 * WIDTH, height: WIDTH }.build().unwrap();
    let body = Archetype::Earth.context(Key(1), "Earth");
    let mut p = even_land(&grid);
    let ctx = RunContext { root_seed: Seed(5), body: &body, grid: &grid };
    let home = |name: &str, lat, lon, years| Homeland { name: Some(name.into()), lat, lon, years, technology: None };
    let params = PeopleParams { peoples: vec![home("Ost", 40.0, 60.0, 9000.0), home("Vael", 40.0, -60.0, 7000.0)], breadth_km: 1500.0, luck: 0.0, ..PeopleParams::default() };
    let made = People::run(&ctx, &p, &params).unwrap();
    assert_eq!(made, People::run(&ctx, &p, &params).unwrap(), "the same each time");

    let cultures = made.cultures().unwrap();
    let at = |lat, lon| cultures.row_at(grid.locate(UnitVec3::from_lat_lon(lat, lon))).unwrap();
    assert_eq!((at(40.0, 60.0).name.as_str(), at(40.0, -60.0).name.as_str()), ("Ost", "Vael"));
    assert!(cultures.table.rows.len() > 6);
    for (key, c) in &cultures.table.rows {
        match c.mother {
            None => assert_eq!(c.name, c.family),
            Some(m) => {
                let mother = cultures.table.get(m).unwrap();
                assert!(mother.family == c.family && mother.years >= c.years, "{key}: {c:?} of {mother:?}");
            }
        }
    }

    // Vael's first culture is given machines.
    let vael = cultures.owner_of(grid.locate(UnitVec3::from_lat_lon(40.0, -60.0))).unwrap();
    let mut abler = cultures.clone();
    abler.table.rows.get_mut(&vael).unwrap().technology = 4.0;
    p.insert(ProductData::Cultures(abler));
    let after = People::run(&ctx, &p, &params).unwrap();
    for (c, &owner) in cultures.owner.values.iter().enumerate() {
        let (was, is) = (made.population().unwrap().values[c], after.population().unwrap().values[c]);
        assert!(if u64::from(owner) == vael.0 { is > was || was == 0.0 } else { is == was }, "{was} {is}");
    }

    // With none set by hand they are drawn, apart, on ground that feeds them.
    let drawn = People::run(&ctx, &even_land(&grid), &PeopleParams { homelands: 5, ..PeopleParams::default() }).unwrap();
    let hearths: Vec<UnitVec3> = drawn.cultures().unwrap().table.rows.values().filter(|c| c.mother.is_none()).map(|c| c.hearth).collect();
    assert_eq!(hearths.len(), 5);
    assert!(hearths.iter().enumerate().all(|(i, a)| hearths[..i].iter().all(|b| a.angle_to(*b) * 6371.0 > 2000.0)));
}

/// Land all over, grass, mild and moist.
fn even_land(grid: &AnyGrid) -> Products {
    let field = |v: f32| Field::filled(grid.spec(), v);
    let mut p = Products::new();
    for (id, v) in [
        (ProductId::RockAge, 500.0),
        (ProductId::ThermotectonicAge, 500.0),
        (ProductId::Elevation, 200.0),
        (ProductId::Relief, 60.0),
        (ProductId::Temperature, 12.0),
        (ProductId::TemperatureRange, 15.0),
        (ProductId::Precipitation, 800.0),
        (ProductId::PrecipitationWarmShare, 0.5),
    ] {
        p.insert(ProductData::from_scalar(id, field(v)).unwrap());
    }
    let owner = |k| Field::filled(grid.spec(), k);
    let forest = geoforge_biomes::Earth::TemperateForest;
    p.insert(ProductData::Biome(Partition { owner: owner(forest.key().0 as u32), table: Table { rows: [(forest.key(), forest.class())].into() } }));
    p.insert(ProductData::Provinces(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Lithology(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Lakes(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Watersheds(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Rivers(Network::default()));
    p
}
