//! Sister cultures, minorities and mixed faiths on a small world set by hand.

use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::shapes::{Field, Network, Partition, Table};
use geoforge_folk::Folk;
use geoforge_folk::ways::{Land, Way};
use geoforge_products::surface::{BiomeClass, Culture, Descent, Faith, Living, State};
use geoforge_products::{ProductData, Products};

const KM: f64 = 6371.0;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 1440, height: 720 }.build().unwrap()
}

fn cell(g: &AnyGrid, lon: f64) -> Cell {
    g.locate(UnitVec3::from_lat_lon(0.1, lon))
}

/// Land within 15° of the equator and the prime meridian, 20 people to a square kilometre. The
/// West's people hold it as far as 9° E and the East's beyond, both of one faith but for the far
/// east's. Two states of a kind meet at 0°, where the ground rises `relief` metres.
fn world(g: &AnyGrid, rule: &str, relief: f32) -> Products {
    let at = |c: Cell| g.center(c).to_lat_lon();
    let land = |c: Cell| at(c).lat_deg.abs() < 15.0 && at(c).lon_deg.abs() < 15.0;
    let of = |f: &dyn Fn(Cell) -> f32| Field::from_values(g.spec(), g.cells().map(f).collect());
    let split = |lon: f64| Field::from_values(g.spec(), g.cells().map(|c| if land(c) { 1 + u32::from(at(c).lon_deg > lon) } else { 0 }).collect());
    let culture = |name: &str| Culture {
        name: name.into(),
        family: name.into(),
        color: [120; 3],
        mother: None,
        hearth: g.center(0),
        years: 5000.0,
        technology: 3.0,
        living: Living::Farming,
        kind: Some("dwarf".into()),
        way: None,
        descent: Vec::new(),
        namer: "norse".into(),
    };
    let state = |name: &str| State { name: name.into(), color: [9; 3], rule: rule.into(), capital: None };
    let faith = |name: &str| Faith { name: name.into(), color: [9; 3], spreads: true, hearth: g.center(0), years: 1000.0 };
    let mut p = Products::new();
    p.insert(ProductData::Elevation(of(&|c| if land(c) { 100.0 } else { -3000.0 })));
    p.insert(ProductData::Relief(of(&|c| if at(c).lon_deg.abs() < 1.0 { relief } else { 0.0 })));
    p.insert(ProductData::Population(of(&|c| if land(c) { 20.0 } else { 0.0 })));
    p.insert(ProductData::Rivers(Network::default()));
    p.insert(ProductData::Cultures(Partition { owner: split(9.0), table: Table { rows: [(Key(1), culture("West")), (Key(2), culture("East"))].into() } }));
    p.insert(ProductData::States(Partition { owner: split(0.0), table: Table { rows: [(Key(1), state("Near")), (Key(2), state("Far"))].into() } }));
    p.insert(ProductData::Faiths(Partition { owner: split(12.0), table: Table { rows: [(Key(1), faith("Old")), (Key(2), faith("New"))].into() } }));
    p
}

/// A border between two kingdoms among heights has made two peoples of one.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-SISTERS-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-SISTERS-002"))]
fn an_old_border_makes_sisters_of_one_people() {
    let g = grid();
    let p = world(&g, "kingdom", 900.0);
    let folk = Folk::of(&p, &g, KM).unwrap();
    let [sister] = folk.sisters() else { panic!("{:?}", folk.sisters()) };
    // The greater half is west of the border and keeps its name.
    assert_eq!((sister.of, sister.state), (Key(1), Key(2)));
    assert_eq!((folk.culture_of(cell(&g, -5.0)), folk.culture_of(cell(&g, 5.0)), folk.culture_of(cell(&g, 12.0))), (Some(Key(1)), Some(sister.key), Some(Key(2))));
    let (one, half) = (folk.culture(Key(1)).unwrap(), folk.culture(sister.key).unwrap());
    assert!(half.name != one.name && half.color != one.color && half.namer != one.namer, "{half:?}");
    assert_eq!((&half.family, &half.kind, half.mother, half.living), (&one.family, &one.kind, Some(Key(1)), one.living));
    assert_eq!(folk.sisters(), Folk::of(&p, &g, KM).unwrap().sisters(), "the same each time");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-SISTERS-001"))]
fn a_border_that_does_not_last_parts_nobody() {
    let g = grid();
    for (rule, relief) in [("kingdom", 0.0), ("duchy", 900.0)] {
        let p = world(&g, rule, relief);
        assert!(Folk::of(&p, &g, KM).unwrap().sisters().is_empty(), "{rule} over {relief} m");
    }
    let mut p = world(&g, "kingdom", 900.0);
    p.remove(geoforge_core::product::ProductId::States);
    assert!(Folk::of(&p, &g, KM).unwrap().sisters().is_empty(), "nor is there any without states");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-002"))]
fn peoples_live_among_each_other_where_they_meet() {
    let g = grid();
    let p = world(&g, "duchy", 0.0);
    let folk = Folk::of(&p, &g, KM).unwrap();
    let others = |lon: f64| 1.0 - folk.cultures_at(cell(&g, lon))[0].share;
    assert!(others(8.85) > others(8.35) && others(8.35) > 0.01, "fewer the further off: {} {}", others(8.85), others(8.35));
    assert_eq!(folk.cultures_at(cell(&g, 5.0)).len(), 1, "none far inside");
    let at = folk.cultures_at(cell(&g, 9.1));
    assert!(at[0].of == Key(2) && at[1].of == Key(1) && at[0].share > 0.5 && (at[0].share + at[1].share - 1.0).abs() < 1e-9, "{at:?}");
    assert!(folk.cultures_at(cell(&g, 40.0)).is_empty(), "nobody lives at sea");
    // The map tells the same as each place.
    let mixed = folk.mixed();
    for lon in [5.0, 8.35, 8.85, 9.1] {
        assert!((mixed[cell(&g, lon) as usize].unwrap() - others(lon)).abs() < 1e-12);
    }
    assert_eq!(mixed[cell(&g, 40.0) as usize], None);
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-ANCESTRY-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-ANCESTRY-002"))]
fn descent_is_kept_apart_from_culture() {
    let g = grid();
    let mut p = world(&g, "duchy", 0.0);
    let mut cultures = p.cultures().unwrap().clone();
    let of = |family: &str, share| Descent { family: family.into(), hearth: g.center(9), share };
    cultures.table.rows.get_mut(&Key(2)).unwrap().descent = vec![of("East", 0.7), of("Gone", 0.3)];
    p.insert(ProductData::Cultures(cultures));
    let folk = Folk::of(&p, &g, KM).unwrap();
    let at = |lon: f64| folk.ancestry_at(cell(&g, lon)).into_iter().map(|d| (d.family, d.share)).collect::<Vec<_>>();
    assert_eq!(at(5.0), [("West".to_string(), 1.0)], "of one family where a row tells of no other");
    assert_eq!(at(14.0), [("East".to_string(), 0.7), ("Gone".to_string(), 0.3)]);
    let met = at(9.1);
    let strangers = folk.cultures_at(cell(&g, 9.1))[1].share;
    let share = |family: &str| met.iter().find(|d| d.0 == family).unwrap().1;
    assert!((share("West") - strangers).abs() < 1e-9 && (share("Gone") - 0.3 * (1.0 - strangers)).abs() < 1e-9, "{met:?}");
    // The map tells the same as each place.
    let others = folk.from_others();
    for (lon, own) in [(5.0, 1.0), (14.0, 0.7), (9.1, share("East"))] {
        assert!((others[cell(&g, lon) as usize].unwrap() - (1.0 - own)).abs() < 1e-9);
    }
    assert!(others[cell(&g, 40.0) as usize].is_none() && at(40.0).is_empty(), "nobody lives at sea");
    let told = geoforge_folk::told::told(&folk, &p, cell(&g, 14.0));
    assert!(told.contains(&("Whom they descend from", "East 70%, Gone 30%".into())), "{told:?}");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-003"))]
fn faiths_mix_as_peoples_do() {
    let g = grid();
    let p = world(&g, "duchy", 0.0);
    let folk = Folk::of(&p, &g, KM).unwrap();
    let at = folk.faiths_at(cell(&g, 11.75));
    assert!(at.len() == 2 && at[0].of == Key(1) && at[1].share > 0.05, "{at:?}");
    assert!(folk.faiths_at(cell(&g, 9.1)).len() == 1, "one faith on both sides of two peoples' border");
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-004"))]
fn who_lives_at_a_place_is_told() {
    let g = grid();
    let p = world(&g, "kingdom", 900.0);
    let folk = Folk::of(&p, &g, KM).unwrap();
    let told = |lon: f64| geoforge_folk::told::told(&folk, &p, cell(&g, lon));
    assert!(told(-10.0).is_empty(), "nobody else");
    let [(parted, whom), (who, shares), _] = &told(8.75)[..] else { panic!("{:?}", told(8.75)) };
    assert!(*parted == "Parted by a border" && whom.ends_with(", who were one with the West"), "{whom}");
    assert!(*who == "Who lives there" && shares.contains("%, East "), "{shares}");
    let faiths = told(11.75);
    assert!(faiths.iter().any(|(of, said)| *of == "What they believe" && said.starts_with("Old ") && said.contains("%, New ")), "{faiths:?}");
}

/// The country a people lives in is where most of them are, not most of its land.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-WAYS-003"))]
fn a_peoples_country_is_told() {
    let g = grid();
    let mut p = world(&g, "duchy", 0.0);
    let west = |c: Cell| g.center(c).to_lat_lon().lon_deg < -10.0;
    let biome = |name: &str| BiomeClass { slug: name.to_lowercase(), name: name.into(), color: [0; 3], tags: Vec::new() };
    let owner = Field::from_values(g.spec(), g.cells().map(|c| 1 + u32::from(west(c))).collect());
    p.insert(ProductData::Biome(Partition { owner, table: Table { rows: [(Key(1), biome("Savanna")), (Key(2), biome("Wetland"))].into() } }));
    let mut people = p.population().unwrap().clone();
    g.cells().filter(|&c| west(c)).for_each(|c| people.values[c as usize] *= 20.0);
    p.insert(ProductData::Population(people));
    let folk = Folk::of(&p, &g, KM).unwrap();
    let told = geoforge_folk::told::told(&folk, &p, cell(&g, -5.0));
    assert_eq!(told[0], ("Its people live", "West, mostly in wetland".to_string()));
}

/// What tells each way of life from the next.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-WAYS-001"))]
fn a_land_tells_its_peoples_way() {
    let plain = Land { people_km2: 20.0, temperature_c: 11.0, rain_mm: 700.0, height_m: 150.0, relief_m: 60.0, ..Land::default() };
    let wooded = |biome: &str| [(biome.to_string(), 1.0)].into();
    let empty = Land { people_km2: 1.0, biomes: wooded("temperate_deciduous_forest"), ..plain.clone() };
    let hot = Land { temperature_c: 25.0, rain_mm: 900.0, biomes: wooded("savanna"), ..empty.clone() };
    let arid = Land { rain_mm: 80.0, biomes: wooded("hot_desert"), ..hot.clone() };
    let high = Land { height_m: 3500.0, ..empty.clone() };
    let coast = Land { by_sea: 0.6, ..plain.clone() };
    let valley = Land { by_river: 0.9, ..plain.clone() };
    use Living::{Farming, Herding, Hunting};
    for (land, living, way) in [
        (plain.clone(), Farming, Way::FieldLords),
        (valley.clone(), Farming, Way::River),
        (Land { by_river: 0.9, by_sea: 0.6, ..arid.clone() }, Farming, Way::River),
        (Land { by_river: 0.9, ..coast.clone() }, Farming, Way::Mariners),
        (coast.clone(), Farming, Way::Mariners),
        (empty.clone(), Farming, Way::Woodland),
        (Land { relief_m: 800.0, ..plain.clone() }, Farming, Way::HillClans),
        (Land { relief_m: 200.0, temperature_c: 3.0, ..plain.clone() }, Farming, Way::HillClans),
        (Land { biomes: wooded("tropical_rainforest"), ..hot.clone() }, Farming, Way::JungleGardeners),
        (hot.clone(), Farming, Way::SavannaCattle),
        (arid.clone(), Farming, Way::Desert),
        (high.clone(), Farming, Way::HighlandHerders),
        (high.clone(), Herding, Way::HighlandHerders),
        (empty.clone(), Herding, Way::Nomads),
        (hot.clone(), Herding, Way::SavannaCattle),
        (arid, Herding, Way::Desert),
        (Land { on_islands: 0.9, ..coast.clone() }, Farming, Way::IslandVoyagers),
        (coast, Hunting, Way::Fishers),
        (empty, Hunting, Way::Hunters),
    ] {
        assert_eq!(land.way(living), way, "{living:?} on {land:?}");
    }
    assert!(Way::ALL.iter().all(|w| Way::named(w.info().0) == Some(*w) && Way::named(w.info().1) == Some(*w)), "each is known by its code and its name");
    assert_eq!(Way::named("Deep holds"), None);
}

/// A few of the ruling people live among those they rule, more than of any other as near.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-002"))]
fn rulers_settle_among_the_ruled() {
    let g = grid();
    let mut p = world(&g, "duchy", 0.0);
    let share = |p: &Products| Folk::of(p, &g, KM).unwrap().cultures_at(cell(&g, 8.75))[1].share;
    let before = share(&p);
    let seat = g.center(cell(&g, 12.0)).to_lat_lon();
    let town = geoforge_products::surface::Settlement {
        name: "Seat".into(),
        people: 9000.0,
        lat_deg: seat.lat_deg,
        lon_deg: seat.lon_deg,
        culture: None,
        stands: Vec::new(),
        makes: Vec::new(),
        sells: Vec::new(),
        buys: Vec::new(),
        serves: 0.0,
    };
    p.insert(ProductData::Settlements(Table { rows: [(Key(7), town)].into() }));
    let Some(ProductData::States(mut states)) = p.remove(geoforge_core::product::ProductId::States) else { panic!() };
    states.table.rows.get_mut(&Key(2)).unwrap().capital = Some(Key(7));
    p.insert(ProductData::States(states));
    assert!(share(&p) > before, "{} after {before}", share(&p));
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-MIXING-001"))]
fn what_is_missing_is_named() {
    let g = grid();
    assert!(matches!(Folk::of(&Products::new(), &g, KM), Err(Error::MissingInput(_))));
}
