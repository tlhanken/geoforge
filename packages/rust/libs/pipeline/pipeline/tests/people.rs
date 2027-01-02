//! People end to end: a new world is medieval all over; half of it painted modern holds more
//! people there and as many elsewhere, and knows its deposits; a painted density stands.

mod common;

use common::even_land;
use geoforge_analysis::ground::Ground;
use geoforge_body::{Archetype, Species};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, ProductId};
use geoforge_core::seed::Seed;
use geoforge_core::shapes::Field;
use geoforge_folk::Folk;
use geoforge_folk::ways::{Way, Ways};
use geoforge_people::homelands::Homeland;
use geoforge_people::kinds;
use geoforge_people::{People, PeopleParams};
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::surface::Living;
use geoforge_products::{Generator, ProductData, RunContext};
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
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-006"))]
fn the_density_follows_a_painted_technology() {
    let dir = std::env::temp_dir().join(format!("geoforge-people-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let grid = GridSpec::Equirect { width: WIDTH, height: WIDTH / 2 };
    let mut w = pipe::create_world(&dir, &NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: Seed(7), grid, body: None, system: None, focus: None }).unwrap();
    let (before, _) = pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    assert!(before.technology().unwrap().values.iter().all(|t| (1.0..=3.0).contains(t)), "none beyond what the world can do");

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
    let towns: Vec<f64> = modern.towns.iter().map(|t| t.town.people).collect();
    assert!(!towns.is_empty() && towns.is_sorted_by(|a, b| a >= b) && modern.towns.iter().all(|t| t.km <= 300.0));
    assert!(modern.countryside.is_some_and(|c| c.villages > 0.0));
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
    let home = |name: &str, lat, lon, years| Homeland { name: Some(name.into()), lat, lon, years, technology: None, kind: None, living: Living::Farming, namer: None };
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
    let drawn = People::run(&ctx, &even_land(&grid), &PeopleParams { homelands: 5, herders: 0, hunters: 0, ..PeopleParams::default() }).unwrap();
    let hearths: Vec<UnitVec3> = drawn.cultures().unwrap().table.rows.values().filter(|c| c.mother.is_none()).map(|c| c.hearth).collect();
    assert_eq!(hearths.len(), 5);
    assert!(hearths.iter().enumerate().all(|(i, a)| hearths[..i].iter().all(|b| a.angle_to(*b) * 6371.0 > 2000.0)));
}

/// A plain with highlands in the west, and dwarves whose land those are.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-KINDS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-KINDS-002"))]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-WAYS-002"))]
fn another_kind_keeps_to_its_own_land() {
    let grid = GridSpec::Equirect { width: 2 * WIDTH, height: WIDTH }.build().unwrap();
    let body = Archetype::Earth.context(Key(1), "Earth");
    let mut p = even_land(&grid);
    let high = |c: u32| grid.center(c).to_lat_lon().lon_deg < -90.0;
    p.insert(ProductData::Relief(Field::from_values(grid.spec(), grid.cells().map(|c| if high(c) { 800.0 } else { 20.0 }).collect())));
    let ctx = RunContext { root_seed: Seed(5), body: &body, grid: &grid };
    let run = |text: &str, peoples: Vec<Homeland>| {
        let kinds = kinds::read(&[("own.toml".into(), text.into())])?;
        People::run(&ctx, &p, &PeopleParams { kinds, peoples, luck: 0.0, ..PeopleParams::default() })
    };
    let dwarves = "[[people]]\nid = \"dwarf\"\nhomelands = 2\nnamers = [\"delver\"]\nfeeds = 60\nrelief_m = { from = 500, to = 9000 }\n";
    let (humans, both) = (run("", vec![]).unwrap(), run(dwarves, vec![]).unwrap());
    assert!(humans.cultures().unwrap().table.rows.values().all(|r| r.kind.is_none()), "none but humans unless a file says so");

    let cultures = both.cultures().unwrap();
    let theirs: Vec<_> = cultures.table.rows.values().filter(|r| r.kind.as_deref() == Some("dwarf")).collect();
    assert!(theirs.len() > 2 && theirs.iter().any(|r| r.mother.is_some()), "its daughters are of its kind");
    assert!(theirs.iter().filter(|r| r.mother.is_none()).all(|r| high(grid.locate(r.hearth)) && r.namer.starts_with("name delver")));
    let held = |c: u32| cultures.row_at(c).is_some_and(|r| r.kind.is_some());
    let share = |there: bool| grid.cells().filter(|&c| high(c) == there && held(c)).count() as f64 / grid.cells().filter(|&c| high(c) == there).count() as f64;
    assert!(share(true) > 0.5 && share(false) < 0.05, "{} of their own land, {} of the rest", share(true), share(false));

    // Theirs is the way of life their file gives them; the humans' land tells theirs.
    let mut named = p.clone();
    named.extend(run(&format!("{dwarves}way = \"Deep holds\""), vec![]).unwrap());
    let ground = Ground::read(&named, &grid, &body).unwrap();
    let folk = Folk::of(&named, &grid, 6371.0).unwrap();
    let ways = Ways::of(&named, &ground, &folk).unwrap();
    for (key, row) in named.cultures().unwrap().table.iter() {
        let Some((way, _)) = ways.way(key) else { continue };
        assert!((way.code == "deep_holds" && way.name == "Deep holds") == row.kind.is_some(), "{} are {}", row.name, way.name);
    }
    assert_eq!(ways.all().len(), Way::ALL.len() + 1);
    let over = ways.over(&folk, &grid);
    assert!(grid.cells().all(|c| over[c as usize].is_some() == named.cultures().unwrap().row_at(c).is_some()));

    let home = |kind: &str| Homeland { name: None, lat: 40.0, lon: -120.0, years: 9000.0, technology: None, kind: Some(kind.into()), living: Living::Farming, namer: None };
    let set = run(dwarves, vec![home("dwarf")]).unwrap();
    assert!(set.cultures().unwrap().table.rows.values().all(|r| r.kind.as_deref() == Some("dwarf")));
    assert!(run(dwarves, vec![home("elf")]).unwrap_err().to_string().contains("elf"));
    assert!(run(&format!("{dwarves}lives = [\"moors\"]"), vec![]).unwrap_err().to_string().contains("no such biome"));
}
