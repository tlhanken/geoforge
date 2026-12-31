//! Local maps on a plain world whose people, rivers and heights are set by hand, against the
//! world they are read from and against the England of Domesday.

mod common;

use common::even_land;
use geoforge_body::Archetype;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Edge, Field, Network, Partition, Table};
use geoforge_deposits::Deposit;
use geoforge_local_country::here::Here;
use geoforge_local_country::land::Use;
use geoforge_local_country::mines::{Size, State};
use geoforge_local_country::places::Kind;
use geoforge_local_country::sites::{Site, Stands, monks};
use geoforge_local_country::ways::Rank;
use geoforge_local_country::{Country, Place};
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::window::Window;
use geoforge_local_terrain::{Terrain, Water};
use geoforge_products::surface::{Culture, Faith, GiantDeposit, Landmark, Living, RiverNode, RiverReach, Road, Settlement, State as Realm};
use geoforge_products::{ProductData, Products};
use std::collections::BTreeMap;

const RADIUS_KM: f64 = 6371.0;
const ROOT: Seed = Seed(11);

/// Cells of 39 km.
fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 1024, height: 512 }.build().unwrap()
}

fn set(p: &mut Products, id: ProductId, g: &AnyGrid, of: impl Fn(f64, f64) -> f32) {
    let at = |c| {
        let ll = g.center(c).to_lat_lon();
        of(ll.lat_deg, ll.lon_deg)
    };
    p.insert(ProductData::from_scalar(id, Field::from_values(g.spec(), g.cells().map(at).collect())).unwrap());
}

/// Medieval people of one culture, `density` of them on each square kilometre.
fn peopled(g: &AnyGrid, density: impl Fn(f64, f64) -> f32, living: Living) -> Products {
    let mut p = even_land(g);
    set(&mut p, ProductId::Population, g, density);
    set(&mut p, ProductId::Technology, g, |_, _| 3.0);
    let folk = Culture { name: "Folk".into(), family: "Folk".into(), color: [9; 3], mother: None, hearth: g.center(0), years: 5000.0, technology: 3.0, living, namer: "norse".into() };
    p.insert(ProductData::Cultures(Partition { owner: Field::filled(g.spec(), 1), table: Table { rows: [(Key(1), folk)].into() } }));
    p
}

fn mapped(g: &AnyGrid, p: &Products, (lat, lon): (f64, f64), km: f64) -> (Terrain, Country) {
    let body = Archetype::Earth.context(Key(1), "Earth");
    let guide = Guide::read(p, g, &body, ROOT).unwrap();
    let here = Here::read(p, g, &body, ROOT).unwrap();
    let terrain = Terrain::make(&guide, Window::new((lat, lon), km, 0.25, RADIUS_KM).unwrap());
    let country = Country::settle(&here, &guide, &terrain);
    (terrain, country)
}

fn shown<'a>(t: &'a Terrain, c: &'a Country) -> Vec<&'a Place> {
    c.places.iter().filter(|p| t.window.shown(p.spot.cell)).collect()
}

/// Domesday's country, 11 people to a square kilometre with those of its towns: as many places,
/// as far apart, of such sizes, and with a mill and a church as often.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-001"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-002"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-001"))]
fn a_country_as_full_as_domesdays_is_settled_like_it() {
    let g = grid();
    let (t, c) = mapped(&g, &peopled(&g, |_, _| 11.0, Living::Farming), (45.0, 5.0), 120.0);
    let places = shown(&t, &c);
    let per_100_km2 = places.len() as f64 / 144.0;
    assert!((8.0..12.5).contains(&per_100_km2), "Domesday: 10 on 100 km²; {per_100_km2}");
    let people: f64 = places.iter().map(|p| p.spot.people).sum::<f64>() / 14_400.0;
    assert!((8.5..11.5).contains(&people), "{people} on each km²");

    let mut households: Vec<f64> = places.iter().map(|p| p.spot.households()).collect();
    households.sort_by(f64::total_cmp);
    let at = |share: f64| households[(share * households.len() as f64) as usize];
    assert!((2.0..6.0).contains(&at(0.1)) && (9.0..19.0).contains(&at(0.5)) && (32.0..70.0).contains(&at(0.9)), "3, 15 and 48 in Domesday: {} {} {}", at(0.1), at(0.5), at(0.9));

    let w = &t.window;
    let spots: Vec<(f64, f64)> = places.iter().map(|p| ((p.spot.cell % w.width) as f64 * w.cell_km, (p.spot.cell / w.width) as f64 * w.cell_km)).collect();
    let mut nearest: Vec<f64> =
        spots.iter().enumerate().map(|(i, a)| spots.iter().enumerate().filter(|(j, _)| *j != i).map(|(_, b)| (a.0 - b.0).hypot(a.1 - b.1)).fold(f64::INFINITY, f64::min)).collect();
    nearest.sort_by(f64::total_cmp);
    let middling = nearest[nearest.len() / 2];
    assert!((1.0..2.1).contains(&middling), "1.4 km in Domesday; {middling}");

    let has = |what: &str| places.iter().filter(|p| p.has.iter().any(|h| h.contains(what))).count() as f64 / places.len() as f64;
    println!(
        "on 100 km²: {per_100_km2:.1} places (Domesday 10); households 10/50/90%: {:.0}/{:.0}/{:.0} (3/15/48); nearest {middling:.2} km (1.4); mills {:.2}, churches {:.2}",
        at(0.1),
        at(0.5),
        at(0.9),
        has("mill"),
        has("church")
    );
    assert!((0.2..0.42).contains(&has("mill")) && (0.22..0.48).contains(&has("church")), "{} {}", has("mill"), has("church"));
}

/// Two maps that overlap show the same villages, of the same names and sizes, and the same mines.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-003"))]
fn a_village_is_the_same_on_every_map() {
    let g = grid();
    let p = peopled(&g, |_, _| 11.0, Living::Farming);
    // Two of one name stand on many a map, as Nortons do: they are told apart by their people.
    let told =
        |(t, c): (Terrain, Country)| -> BTreeMap<(String, i64), UnitVec3> { shown(&t, &c).into_iter().map(|p| ((p.spot.name.clone(), p.spot.people as i64), t.window.middle(p.spot.cell))).collect() };
    let (one, other) = (told(mapped(&g, &p, (45.0, 5.0), 50.0)), told(mapped(&g, &p, (45.2, 5.2), 50.0)));
    let inside = |p: UnitVec3, (lat, lon): (f64, f64)| {
        let at = p.to_lat_lon();
        (at.lat_deg - lat).abs() < 0.2 && (at.lon_deg - lon).abs() * 45f64.to_radians().cos() < 0.2
    };
    let both: Vec<_> = one.iter().filter(|(_, p)| inside(**p, (45.0, 5.0)) && inside(**p, (45.2, 5.2))).collect();
    let near = both.iter().filter(|(k, p)| other.get(*k).is_some_and(|q| p.angle_to(*q) * RADIUS_KM < 1.7)).count();
    assert!(both.len() > 40 && near as f64 > 0.96 * both.len() as f64, "{near} of {}", both.len());
}

/// Nobody lives where the world has nobody, herders live in few camps, and the world's towns stand
/// on the map as large as they are.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-004"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-005"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-PLACES-006"))]
fn the_wild_is_empty_and_herders_camp() {
    let g = grid();
    let mut p = peopled(&g, |lat, _| if lat > 45.0 { 0.0 } else { 0.8 }, Living::Herding);
    let town = Settlement {
        name: "Market".into(),
        people: 6000.0,
        lat_deg: 44.5,
        lon_deg: 5.0,
        culture: Some(Key(1)),
        stands: Vec::new(),
        makes: Vec::new(),
        sells: vec!["salt".into()],
        buys: Vec::new(),
        serves: 0.0,
    };
    p.insert(ProductData::Settlements(Table { rows: [(Key(9), town)].into() }));
    let (t, c) = mapped(&g, &p, (45.0, 5.0), 100.0);
    let town = c.town(Key(9)).unwrap();
    assert_eq!((town.spot.name.as_str(), town.spot.people, town.spot.kind, &town.sells), ("Market", 6000.0, Kind::Town, &vec!["salt".to_owned()]));
    let rest: Vec<&Place> = shown(&t, &c).into_iter().filter(|p| p.spot.town.is_none()).collect();
    assert!((60..220).contains(&rest.len()), "{}", rest.len());
    assert!(rest.iter().all(|p| p.spot.kind == Kind::Camp && p.does.iter().any(|d| d.0 == "herders")));
    let row = |i: usize| t.window.middle(i).to_lat_lon().lat_deg;
    assert!(rest.iter().all(|p| row(p.spot.cell) < 45.2), "the wild is empty");
    let ploughed = c.uses.iter().filter(|&&u| u == Use::Field).count() as f64 / 16.0;
    assert!(ploughed <= town.land.fields + 1e-9, "only the town ploughs: {ploughed} km²");
}

/// Where more live more is ploughed and less left to woods: about England's shares at England's
/// numbers of 1086 and 1300.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-LAND-001"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-LAND-002"))]
fn people_make_fields_of_the_woods() {
    let g = grid();
    let shares = |density: f32| {
        let (t, c) = mapped(&g, &peopled(&g, move |_, _| density, Living::Farming), (45.0, 5.0), 60.0);
        let of = |what: &dyn Fn(usize) -> bool| {
            let shown: Vec<usize> = (0..t.window.len()).filter(|&i| t.window.shown(i)).collect();
            shown.iter().filter(|&&i| what(i)).count() as f64 / shown.len() as f64
        };
        (of(&|i| c.uses[i] == Use::Field), of(&|i| c.uses[i] == Use::Wild && geoforge_local_country::land::wooded(t.grows[i])))
    };
    let ((few_fields, few_woods), (fields, woods), (more, less)) = (shares(1.0), shares(12.0), shares(30.0));
    assert!(few_fields < 0.05 && few_woods > 0.7, "{few_fields} {few_woods}");
    assert!(few_fields < fields && fields < more && few_woods > woods && woods > less);
    assert!((0.2..0.5).contains(&more) && (0.05..0.3).contains(&less), "36% and 10% in 1300: {more} {less}");
}

/// The ground is as high as the world says, rough where it is rough, and the same whichever map
/// asks; its rivers come in as full as the world's, and only fall.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-GROUND-001"))]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-GROUND-002"))]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-GROUND-003"))]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-GROUND-004"))]
fn the_ground_is_the_worlds() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let mut p = even_land(&g);
    set(&mut p, ProductId::Elevation, &g, |_, lon| if lon > 20.0 { 1500.0 } else { 300.0 });
    set(&mut p, ProductId::Relief, &g, |lat, _| if lat > 0.0 { 1200.0 } else { 40.0 });
    let mut rivers: Network<RiverNode, RiverReach> = Network::default();
    let row = g.as_equirect().unwrap().xy(g.locate(UnitVec3::from_lat_lon(-20.0, 0.0))).1;
    for x in 0..40u32 {
        rivers.nodes.insert(Key(u64::from(x) + 1), RiverNode { cell: g.as_equirect().unwrap().cell(500 + x, row), discharge_m3_s: 400.0 + f64::from(x) });
        if x > 0 {
            rivers.edges.push(Edge { from: Key(u64::from(x)), to: Key(u64::from(x) + 1), attrs: RiverReach { strahler_order: 5, discharge_m3_s: 400.0 } });
        }
    }
    p.insert(ProductData::Rivers(rivers));
    let guide = Guide::read(&p, &g, &body, ROOT).unwrap();
    let made = |lat: f64, lon: f64| Terrain::make(&guide, Window::new((lat, lon), 60.0, 0.25, RADIUS_KM).unwrap());
    let spread = |t: &Terrain| {
        let mut h: Vec<f32> = (0..t.window.len()).filter(|&i| t.window.shown(i)).map(|i| t.height[i]).collect();
        h.sort_by(f32::total_cmp);
        let mean = h.iter().sum::<f32>() / h.len() as f32;
        (f64::from(mean), f64::from(h[h.len() * 99 / 100] - h[h.len() / 100]))
    };
    let (hills, plain, high) = (made(30.0, 0.0), made(-40.0, 0.0), made(-40.0, 40.0));
    let ((h, rough), (l, flat), (up, _)) = (spread(&hills), spread(&plain), spread(&high));
    assert!((l - 300.0).abs() < 30.0 && (up - 1500.0).abs() < 30.0 && (h - 300.0).abs() < 350.0, "{h} {l} {up}");
    assert!((450.0..2400.0).contains(&rough) && flat < 90.0, "{rough} {flat}");
    // The same point is as high whichever map holds it.
    let at = UnitVec3::from_lat_lon(30.1, 0.1);
    assert_eq!(guide.height(at).to_bits(), Guide::read(&p, &g, &body, ROOT).unwrap().height(at).to_bits());

    let by_river = made(-20.0, 0.0);
    let river: Vec<usize> = (0..by_river.window.len()).filter(|&i| by_river.water[i] == Water::River && by_river.window.shown(i)).collect();
    assert!(river.len() > 200 && river.iter().all(|&i| (400.0..440.0).contains(&by_river.flow_m3_s[i])), "{}", river.len());
    for course in &guide.courses {
        assert!(course.reaches.windows(2).all(|r| r[1].bed_m <= r[0].bed_m && r[0].at.angle_to(r[1].at) * RADIUS_KM < 4.0));
    }
}

/// Steep country cut by many rivers stands as high on the whole as the world says, whether much
/// rain falls on it or little.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-GROUND-001"))]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WATER-004"))]
fn cut_country_keeps_its_height() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let stands = |rain: f32| {
        let mut p = even_land(&g);
        set(&mut p, ProductId::Elevation, &g, |_, _| 1200.0);
        set(&mut p, ProductId::Relief, &g, |_, _| 1400.0);
        set(&mut p, ProductId::Precipitation, &g, |_, _| rain);
        // A river down every other row of cells.
        let mut rivers: Network<RiverNode, RiverReach> = Network::default();
        let cells = g.as_equirect().unwrap();
        let (x0, y0) = cells.xy(g.locate(UnitVec3::from_lat_lon(20.0, 0.0)));
        for (row, y) in (y0 - 6..=y0 + 6).step_by(2).enumerate() {
            for x in 0..14u32 {
                let key = 100 * row as u64 + u64::from(x) + 1;
                rivers.nodes.insert(Key(key), RiverNode { cell: cells.cell(x0 - 7 + x, y), discharge_m3_s: 200.0 });
                if x > 0 {
                    rivers.edges.push(Edge { from: Key(key - 1), to: Key(key), attrs: RiverReach { strahler_order: 4, discharge_m3_s: 200.0 } });
                }
            }
        }
        p.insert(ProductData::Rivers(rivers));
        let guide = Guide::read(&p, &g, &body, ROOT).unwrap();
        let t = Terrain::make(&guide, Window::new((20.0, 0.0), 100.0, 0.25, RADIUS_KM).unwrap());
        let h: Vec<f64> = (0..t.window.len()).filter(|&i| t.window.shown(i)).map(|i| f64::from(t.height[i])).collect();
        h.iter().sum::<f64>() / h.len() as f64
    };
    let (dry, wet) = (stands(300.0), stands(2500.0));
    assert!((dry - 1200.0).abs() < 180.0 && (wet - 1200.0).abs() < 180.0, "{dry:.0} m dry, {wet:.0} m wet");
    assert!((dry - wet).abs() < 40.0, "{dry:.0} m dry, {wet:.0} m wet");
}

/// High ground is colder and wetter than the low beside it, and trees stop where it is too cold.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-CLIMATE-001"))]
#[cfg_attr(any(), bloomery("LOCAL-TERRAIN-CLIMATE-002"))]
fn heights_have_their_own_climate() {
    let (g, body) = (grid(), Archetype::Earth.context(Key(1), "Earth"));
    let mut p = even_land(&g);
    set(&mut p, ProductId::Elevation, &g, |_, _| 1500.0);
    set(&mut p, ProductId::Relief, &g, |_, _| 2600.0);
    set(&mut p, ProductId::Temperature, &g, |_, _| 3.0);
    let t = Terrain::make(&Guide::read(&p, &g, &body, ROOT).unwrap(), Window::new((46.0, 8.0), 60.0, 0.25, RADIUS_KM).unwrap());
    let mut by_height: Vec<usize> = (0..t.window.len()).filter(|&i| t.window.shown(i)).collect();
    by_height.sort_by(|&a, &b| t.height[a].total_cmp(&t.height[b]));
    let tenth = by_height.len() / 10;
    let (low, high) = (&by_height[..tenth], &by_height[9 * tenth..]);
    let mean = |of: &[usize], v: &[f32]| of.iter().map(|&i| f64::from(v[i])).sum::<f64>() / of.len() as f64;
    let fall = (mean(low, &t.warmth) - mean(high, &t.warmth)) / (mean(high, &t.height) - mean(low, &t.height)) * 1000.0;
    assert!((fall - 6.5).abs() < 0.2, "{fall} °C a km");
    assert!(mean(high, &t.rain) > 1.3 * mean(low, &t.rain));
    let trees = |of: &[usize]| of.iter().filter(|&&i| geoforge_local_country::land::wooded(t.grows[i])).count() as f64 / of.len() as f64;
    assert!(trees(low) > 0.25 && trees(high) < 0.05, "{} {}", trees(low), trees(high));
}

/// The deposits a place's report counts lie on its map, ten small ones to each, worked by those
/// about them who know what they are and can dig so deep.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-MINES-001"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-MINES-002"))]
fn people_dig_what_they_know_and_can_reach() {
    let g = grid();
    let mut p = peopled(&g, |_, _| 11.0, Living::Farming);
    let ore = |kind: &str, lat_deg: f64, depth_m: f64| GiantDeposit { kind: kind.into(), setting: "porphyry".into(), lat_deg, lon_deg: 5.0, ore_mt: 100.0, depth_m, age_ma: 50.0 };
    p.insert(ProductData::Deposits(Table { rows: [(Key(1), ore("copper", 45.0, 20.0)), (Key(2), ore("copper", 45.2, 900.0)), (Key(3), ore("uranium", 44.8, 0.0))].into() }));
    let (t, c) = mapped(&g, &p, (45.0, 5.0), 100.0);
    let giants: BTreeMap<(i64, Deposit), State> =
        c.mines.iter().filter(|m| m.size == Size::Giant).map(|m| (((t.window.middle(m.cell).to_lat_lon().lat_deg * 10.0).round() as i64, m.kind), m.state)).collect();
    assert_eq!(giants, BTreeMap::from([((450, Deposit::Copper), State::Worked), ((452, Deposit::Copper), State::Known), ((448, Deposit::Uranium), State::Unknown)]));
    let mine = c.mines.iter().find(|m| m.state == State::Worked && m.size == Size::Giant).unwrap();
    let place = &c.places[mine.by.unwrap()];
    assert!(place.does.iter().any(|d| d.0 == "miners") && place.sells.contains(&"copper".to_owned()), "{:?} {:?}", place.does, place.sells);

    // Those of world cell upon world cell are as many as the reports draw.
    let body = Archetype::Earth.context(Key(1), "Earth");
    let here = Here::read(&p, &g, &body, ROOT).unwrap();
    let inside = |c| g.center(c).angle_to(UnitVec3::from_lat_lon(45.0, 5.0)) * RADIUS_KM < 35.0;
    let mut drawn = 0;
    let mut found = 0;
    for kind in Deposit::ALL {
        let likely = geoforge_deposits::prospectivity(&here.ground, kind);
        let seed = ROOT.child(b"deposits").child(kind.slug().as_bytes());
        for cell in here.cells(&t.window).into_iter().filter(|&c| inside(c)) {
            drawn += geoforge_deposits::draw_count(likely[cell as usize] * here.area_km2(cell) / 1e4, seed.child_u64(b"cell", u64::from(cell)));
            found += c.mines.iter().filter(|m| m.size == Size::Common && m.kind == kind && g.locate(t.window.middle(m.cell)) == cell).count() as u32;
        }
    }
    assert_eq!(drawn, found);
}

/// Every place has a way to a market, and lanes run together on the way.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-002"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-003"))]
fn every_village_can_get_to_market() {
    let g = grid();
    let (t, c) = mapped(&g, &peopled(&g, |_, _| 20.0, Living::Farming), (45.0, 5.0), 60.0);
    let country: Vec<&Place> = shown(&t, &c).into_iter().filter(|p| !p.spot.kind.market()).collect();
    assert!(!country.is_empty() && country.iter().all(|p| p.market.is_some_and(|(m, _)| c.places[m].spot.kind.market())));
    let mut met = vec![0u8; t.window.len()];
    c.ways.iter().for_each(|w| w.cells.iter().for_each(|&i| met[i] = 1));
    assert!(country.iter().all(|p| met[p.spot.cell] == 1), "a way leaves every place");
    let laid = met.iter().map(|&m| f64::from(m)).sum::<f64>() * t.window.cell_km;
    let alone: f64 = c.places.iter().filter_map(|p| p.market.map(|m| m.1)).sum();
    assert!(laid < 0.6 * alone, "{laid} km of ways serve {alone} km of going");
}

/// A road between two towns goes through most of the villages it passes, not beside them.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-004"))]
fn a_road_runs_through_the_villages_it_passes() {
    let g = grid();
    let mut p = peopled(&g, |_, _| 11.0, Living::Farming);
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
    let (t, c) = mapped(&g, &p, (45.0, 5.0), 80.0);
    let mut on = vec![false; t.window.len()];
    c.ways.iter().filter(|w| w.rank == Rank::Road).for_each(|w| w.cells.iter().for_each(|&i| on[i] = true));
    let far = t.window.distance(|i| on[i]);
    let passed: Vec<f32> = c.places.iter().filter(|p| p.spot.kind == Kind::Village).map(|p| far[p.spot.cell]).filter(|&km| km < 0.8).collect();
    let through = passed.iter().filter(|&&km| km == 0.0).count();
    assert!(passed.len() > 5 && 2 * through > passed.len(), "through {through} of {}", passed.len());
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

fn standing<'a>(t: &'a Terrain, c: &'a Country, kind: Stands) -> Vec<&'a Site> {
    c.sites.iter().filter(|s| s.kind == kind && t.window.shown(s.cell)).collect()
}

fn with(places: &[&Place], what: &str) -> f64 {
    places.iter().filter(|p| p.has.iter().any(|h| h == what)).count() as f64
}

/// A country as full as England has its castles and abbeys, alone and in its market towns, each
/// where the ground suits it.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-001"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-002"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-003"))]
fn castles_and_abbeys_stand_as_thick_as_englands() {
    let g = grid();
    let (t, c) = mapped(&g, &faithful(&g, true), (45.0, 5.0), 150.0);
    let places = shown(&t, &c);
    let of = |kind| standing(&t, &c, kind);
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
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-003"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-004"))]
fn only_those_who_would_build_castles_and_abbeys() {
    let g = grid();
    let mut p = faithful(&g, false);
    let (t, c) = mapped(&g, &p, (45.0, 5.0), 60.0);
    assert!(standing(&t, &c, Stands::Abbey).is_empty() && with(&shown(&t, &c), "abbey") == 0.0);
    assert!(!standing(&t, &c, Stands::Castle).is_empty());
    set(&mut p, ProductId::Technology, &g, |_, _| 2.0);
    let (_, c) = mapped(&g, &p, (45.0, 5.0), 60.0);
    assert!(c.sites.is_empty() && c.places.iter().all(|p| !p.has.contains(&"castle".to_owned())));
}

/// Two maps that overlap show the same castles, abbeys and ruins, but for a few whose ground each
/// sees a little differently.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-005"))]
fn a_castle_is_the_same_on_every_map() {
    let g = grid();
    let p = faithful(&g, true);
    let told = |at| {
        let (t, c) = mapped(&g, &p, at, 90.0);
        c.sites.iter().map(|s| (s.seed.0, (s.kind, s.name.clone(), t.window.middle(s.cell)))).collect::<BTreeMap<_, _>>()
    };
    let (one, other) = (told((45.0, 5.0)), told((45.2, 5.2)));
    let both: Vec<_> = one.iter().filter(|(_, s)| s.2.angle_to(UnitVec3::from_lat_lon(45.1, 5.1)) * RADIUS_KM < 28.0).collect();
    for (k, s) in &both {
        println!("{:?} {} {:.1}", s.0, s.1, other.get(*k).map_or(-1.0, |o| o.2.angle_to(s.2) * RADIUS_KM));
    }
    let same = both.iter().filter(|(k, s)| other.get(*k).is_some_and(|o| (o.0, &o.1) == (s.0, &s.1) && o.2.angle_to(s.2) * RADIUS_KM < 1.7)).count();
    println!("{same} of {} in one place", both.len());
    assert!(both.len() > 15 && same as f64 > 0.9 * both.len() as f64, "{same} of {}", both.len());
}

/// More castles stand where two states meet, the world's fort there holds its road, and its shrine
/// in a town is that town's.
#[test]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-002"))]
#[cfg_attr(any(), bloomery("LOCAL-COUNTRY-SITES-006"))]
fn the_worlds_forts_and_shrines_stand_on_the_map() {
    let g = grid();
    let mut p = faithful(&g, false);
    let realm = |name: &str| Realm { name: name.into(), color: [9; 3], rule: "kingdom".into(), capital: None };
    // In stripes a cell wide every cell is a border's.
    let owner = g.cells().map(|c| 1 + c % 2).collect();
    let count = |p: &Products| {
        let (t, c) = mapped(&g, p, (45.0, 5.0), 100.0);
        standing(&t, &c, Stands::Castle).len()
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
    let (t, c) = mapped(&g, &p, (45.0, 5.0), 100.0);
    let castles = standing(&t, &c, Stands::Castle).len();
    assert!(castles as f64 > 1.3 * without as f64, "{castles} on the border, {without} within a state");
    let of = |k| c.sites.iter().find(|s| s.landmark == Some(Key(k))).unwrap();
    let road = t.window.distance(|i| c.ways.iter().any(|w| w.rank == Rank::Road && w.cells.contains(&i)));
    assert!(of(1).kind == Stands::Fort && of(1).name == "The fort" && road[of(1).cell] < 1.0, "{} km off", road[of(1).cell]);
    assert_eq!((of(2).kind, of(2).cell), (Stands::HolyPlace, c.town(Key(2)).unwrap().spot.cell));
}
