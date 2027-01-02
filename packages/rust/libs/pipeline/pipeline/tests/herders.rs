//! Herders through the year, on a plain world warm to the south and snowy to the north.

mod common;
mod country;

use country::{RADIUS_KM, ROOT, grid, peopled, set, shown};
use geoforge_analysis::ground::Ground;
use geoforge_body::{Archetype, BodyContext};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_local_country::Country;
use geoforge_local_country::here::Here;
use geoforge_local_country::places::{Kind, Spot};
use geoforge_local_marks::Hand;
use geoforge_local_terrain::Terrain;
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::window::Window;
use geoforge_people::herds::{FURTHEST_KM, Herds};
use geoforge_products::Products;
use geoforge_products::surface::{Living, Season};

fn body() -> BodyContext {
    Archetype::Earth.context(Key(1), "Earth")
}

/// Herders' steppe, 2.5 °C colder for each degree north of 45°.
fn steppe(g: &AnyGrid) -> Products {
    let mut p = peopled(g, |_, _| 0.8, Living::Herding);
    set(&mut p, ProductId::Temperature, g, |lat, _| (10.0 - 2.5 * (lat - 45.0)).clamp(-5.0, 25.0) as f32);
    set(&mut p, ProductId::TemperatureRange, g, |_, _| 26.0);
    set(&mut p, ProductId::Precipitation, g, |_, _| 400.0);
    p
}

fn lat(g: &AnyGrid, c: u32) -> f64 {
    g.center(c).to_lat_lon().lat_deg
}

/// They winter where less snow lies and summer where it is cooler, as far as they can drive their beasts.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-HERDS-001"))]
fn herders_winter_in_the_warm_and_summer_in_the_cool() {
    let (g, body) = (grid(), body());
    let p = steppe(&g);
    let herds = Herds::of(&p, &Ground::read(&p, &g, &body).unwrap()).unwrap();
    let journeys: Vec<_> = g.cells().filter(|&c| (40.0..50.0).contains(&lat(&g, c))).filter_map(|c| Some((lat(&g, c), herds.journey(c)?))).collect();
    assert!(journeys.len() > 1000, "{}", journeys.len());
    for (from, j) in journeys {
        assert!(j.km <= FURTHEST_KM && (lat(&g, j.to) > from) == (j.here == Season::Winter), "{from} to {}: {j:?}", lat(&g, j.to));
    }
}

/// From the coldest country too, nobody leaves for a hotter summer with no more rain, nor for a place their
/// camps reach anyway.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-HERDS-005"))]
fn nobody_goes_to_a_hotter_summer() {
    let (g, body) = (grid(), body());
    let p = steppe(&g);
    let (herds, warmth) = (Herds::of(&p, &Ground::read(&p, &g, &body).unwrap()).unwrap(), p.temperature().unwrap());
    let journeys: Vec<_> = g.cells().filter_map(|c| Some((c, herds.journey(c)?))).collect();
    assert!(journeys.len() > 1000, "{}", journeys.len());
    for (c, j) in journeys {
        let (summer, winter) = if j.here == Season::Summer { (c, j.to) } else { (j.to, c) };
        assert!(j.km >= 40.0 && warmth.values[summer as usize] <= warmth.values[winter as usize], "{}: {j:?}", lat(&g, c));
    }
}

/// Nobody goes anywhere on even ground, and farmers never do; each place a journey ends at has herders in
/// the season they come for.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-HERDS-002"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-HERDS-004"))]
fn herders_leave_only_for_better_grazing() {
    let (g, body) = (grid(), body());
    let seasons = |p: &Products| Herds::of(p, &Ground::read(p, &g, &body).unwrap()).unwrap().seasons();
    // Woods end towards the poles.
    let even = seasons(&peopled(&g, |lat, _| if lat.abs() < 50.0 { 0.8 } else { 0.0 }, Living::Herding));
    assert!(even.iter().flatten().all(|&s| s == Season::AllYear) && even.iter().flatten().count() > 1000);
    assert!(seasons(&peopled(&g, |_, _| 0.8, Living::Farming)).iter().all(Option::is_none));
    let p = steppe(&g);
    let herds = Herds::of(&p, &Ground::read(&p, &g, &body).unwrap()).unwrap();
    let seasons = herds.seasons();
    for j in g.cells().filter_map(|c| herds.journey(c)) {
        let there = seasons[j.to as usize].unwrap();
        assert!(there == j.here.other() || there == Season::AllYear);
    }
}

/// Every camp of herders has a summer site and a winter site, and the maps of both tell the same of it.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-007"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-008"))]
fn a_camp_is_on_the_maps_of_both_its_sites() {
    let (g, body) = (grid(), body());
    let p = steppe(&g);
    let (guide, here) = (Guide::read(&p, &g, &body, ROOT).unwrap(), Here::read(&p, &g, &body, ROOT).unwrap());
    let map = |at: UnitVec3| {
        let at = at.to_lat_lon();
        let t = Terrain::make(&guide, Window::new((at.lat_deg, at.lon_deg), 40.0, 0.25, RADIUS_KM).unwrap());
        let c = Country::settle(&here, &guide, &t, &Hand::default());
        shown(&t, &c).into_iter().map(|p| (t.window.middle(p.spot.cell), p.spot.clone())).collect::<Vec<(UnitVec3, Spot)>>()
    };
    let first = map(UnitVec3::from_lat_lon(45.0, 5.0));
    let camps: Vec<&(UnitVec3, Spot)> = first.iter().filter(|(_, s)| s.kind == Kind::Camp && !s.away()).collect();
    assert!(camps.len() > 10 && camps.iter().all(|(_, s)| s.round.is_some_and(|r| r.here != Season::AllYear)), "{}", camps.len());
    let (at, camp) = camps.iter().max_by(|a, b| a.1.round.unwrap().km.total_cmp(&b.1.round.unwrap().km)).unwrap();
    let round = camp.round.unwrap();
    let there = map(round.to);
    let (_, same) = there.iter().find(|(_, s)| s.seed == camp.seed).expect("it is on the map of its other site");
    let back = same.round.unwrap();
    assert!(same.away() && back.here == round.here.other() && (&same.name, same.people) == (&camp.name, camp.people));
    assert!(back.to.angle_to(*at) * RADIUS_KM < 2.0 && (back.km - round.km).abs() < 1e-9, "{}", back.to.angle_to(*at) * RADIUS_KM);
}
