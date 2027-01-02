//! Painting a finished world: any map of one number a place, its peoples, homelands and towns.
//! What is made from each follows it, and paint taken off leaves the world as it was.

use geoforge_core::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::product::{LayerId, ProductId as P};
use geoforge_core::seed::Seed;
use geoforge_people::homelands::Homeland;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::Products;
use geoforge_products::surface::{Living, Settlement};
use geoforge_store::World;
use geoforge_strokes::world::{self as paint, Painting};
use geoforge_strokes::{Folk, SHADES, Stroke, Tool};

struct Studio {
    dir: std::path::PathBuf,
    world: World,
    grid: AnyGrid,
    first: Products,
}

impl Drop for Studio {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

impl Studio {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("geoforge-peoples-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let spec = GridSpec::Equirect { width: 96, height: 48 };
        let new = NewWorld { seed: Seed(7), grid: spec, recipe: geoforge_systems::Recipe::Habitable, body: None, system: None, focus: None };
        let mut world = pipe::create_world(&dir, &new).unwrap();
        let first = pipe::generate(&mut world, &GenerateOptions::default(), |_| {}).unwrap().0;
        Self { dir, world, grid: spec.build().unwrap(), first }
    }

    fn made(&mut self) -> Products {
        pipe::generate(&mut self.world, &GenerateOptions::default(), |_| {}).unwrap().0
    }

    fn at(&self, c: Cell) -> (f64, f64) {
        let p = self.grid.center(c).to_lat_lon();
        (p.lat_deg, p.lon_deg)
    }

    /// Where the most people live.
    fn crowded(&self) -> Cell {
        let n = &self.first.population().unwrap().values;
        self.grid.cells().filter(|&c| self.at(c).0.abs() < 60.0).max_by(|&a, &b| n[a as usize].total_cmp(&n[b as usize])).unwrap()
    }

    fn paint(&mut self, tool: Tool, radius_km: f64, path: &[(f64, f64)]) {
        paint::paint(&mut self.world, &[Stroke { tool, radius_km, path: path.to_vec() }]).unwrap();
    }
}

fn near(towns: &[&Settlement], at: (f64, f64), km: f64) -> Vec<Settlement> {
    let here = UnitVec3::from_lat_lon(at.0, at.1);
    towns.iter().filter(|t| here.angle_to(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)) * 6371.0 < km).map(|t| (*t).clone()).collect()
}

/// Whatever map is painted, a map made from it follows there, and with the paint off all is as
/// it was.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-001"))]
fn what_is_made_from_a_painted_map_follows() {
    let mut s = Studio::new("maps");
    let solid = SHADES.into_iter().filter(|m| !matches!(m.map, P::ZonalWind | P::CloudBands));
    assert_eq!(paint::brushes(&s.world).unwrap().maps, solid.collect::<Vec<_>>());
    // The last made first, so each run makes no more than follows from it; what each map leads to.
    let runs: [&[(P, f64, P)]; 4] = [
        &[(P::Population, 100.0, P::Settlements)],
        &[(P::RockAge, -3000.0, P::Population), (P::Technology, -1.5, P::Population), (P::SettledYears, -30_000.0, P::Population)],
        &[
            (P::TemperatureRange, 40.0, P::Biome),
            (P::SstAnomaly, 10.0, P::Temperature),
            (P::Precipitation, -2000.0, P::Biome),
            (P::Temperature, -15.0, P::Biome),
            (P::PrecipitationWarmShare, 0.6, P::Biome),
        ],
        &[
            (P::CrustAge, 150.0, P::RoughElevation),
            (P::BoundaryAge, 100.0, P::RoughElevation),
            (P::CrustThickness, 15.0, P::RoughElevation),
            (P::Stretching, 2.0, P::RoughElevation),
            (P::ThermotectonicAge, 1500.0, P::RoughElevation),
            (P::Plumes, 1.5, P::RoughElevation),
            (P::Upwellings, 1.5, P::RoughElevation),
            (P::RoughElevation, 2000.0, P::Elevation),
            (P::Elevation, 2000.0, P::Population),
            (P::Relief, 2000.0, P::Population),
        ],
    ];
    assert!(paint::brushes(&s.world).unwrap().maps.iter().all(|m| runs.concat().iter().any(|r| r.0 == m.map)), "every map there is to paint");
    // Where each map tells: seasons where it is cool and wet, rain's season in dry summers' woods, the sea's maps at sea, the edges'
    // age by an edge, and the rock's on old lava with rain; the others wherever the most people live.
    let first = s.first.clone();
    let value = |m: P, c: Cell| f64::from(first.get(m).unwrap().scalar().unwrap().values[c as usize]);
    let (plates, rocks) = (&first.plates().unwrap().owner.values, first.lithology().unwrap());
    let tells = |m: P, c: Cell| match m {
        P::TemperatureRange => value(P::Precipitation, c) > 700.0 && (3.0..11.0).contains(&value(P::Temperature, c)),
        P::PrecipitationWarmShare => value(m, c) < 0.35 && first.biome().unwrap().row_at(c).is_some_and(|b| b.slug == "mediterranean_woodland"),
        P::CrustAge | P::SstAnomaly => value(P::Elevation, c) < -2000.0,
        P::BoundaryAge => value(P::Elevation, c) > 0.0 && s.grid.neighbors(c).iter().any(|n| plates[n as usize] != plates[c as usize]),
        P::RockAge => {
            value(m, c) > 10.0 && value(P::Precipitation, c) > 700.0 && value(P::Population, c) > 0.0 && rocks.row_at(c).is_some_and(|r| matches!(r.slug.as_str(), "arc_volcanic" | "flood_basalt"))
        }
        _ => value(P::Elevation, c) > 0.0,
    };
    let mut cells: Vec<Cell> = s.grid.cells().filter(|&c| s.at(c).0.abs() < 60.0).collect();
    cells.sort_by(|&a, &b| value(P::Population, b).total_cmp(&value(P::Population, a)));
    let places = runs.map(|run| {
        run.iter().fold(Vec::<Cell>::new(), |mut had, r| {
            let far = |c: Cell| had.iter().all(|&p| s.grid.center(p).angle_to(s.grid.center(c)) > 0.5);
            had.push(*cells.iter().find(|&&c| tells(r.0, c) && far(c)).unwrap_or_else(|| panic!("nowhere for {}", r.0)));
            had
        })
    });
    let mut stays = Vec::new();
    let mut before = s.first.clone();
    for (run, places) in runs.into_iter().zip(&places) {
        let strokes: Vec<Stroke> = run.iter().zip(places).map(|(&(map, by, _), &at)| Stroke { tool: Tool::Raise { by, map }, radius_km: 1500.0, path: vec![s.at(at)] }).collect();
        paint::paint(&mut s.world, &strokes).unwrap();
        let now = s.made();
        for (&(map, _, follower), &at) in run.iter().zip(places) {
            let here: Vec<usize> = s.grid.cells().filter(|&c| s.grid.center(c).angle_to(s.grid.center(at)) < 0.2).map(|c| c as usize).collect();
            let of = |p: &Products, m: P| match p.get(m).unwrap() {
                geoforge_products::ProductData::Settlements(_) => p.towns().iter().map(|t| format!("{t:?}")).collect::<Vec<_>>(),
                d => here.iter().map(|&c| d.scalar().map_or_else(|| d.owners().unwrap()[c].to_string(), |f| f.values[c].to_string())).collect(),
            };
            if !(of(&now, map) != of(&before, map) && of(&now, follower) != of(&before, follower)) {
                stays.push(format!("{map} is painted, and {follower} stays"));
            }
        }
        before = now;
    }
    assert!(stays.is_empty(), "{stays:?}");
    paint::unpaint(&mut s.world).unwrap();
    assert!(s.made() == s.first);
}

/// A new people settles, its towns named its own way; another with its kin is made herders who
/// name things another way; erased, all are as they were.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-002"))]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-003"))]
fn peoples_are_painted() {
    let mut s = Studio::new("cultures");
    let there = s.at(s.crowded());
    let key = paint::brushes(&s.world).unwrap().new_culture;
    let folk = Folk { name: Some("Moonfolk".into()), namer: Some("hawaiian".into()), living: None, way: Some("Deep holds".into()), technology: Some(4.0) };
    s.paint(Tool::Culture { culture: key, folk }, 1500.0, &[there]);
    let p = s.made();
    let cell = s.grid.locate(UnitVec3::from_lat_lon(there.0, there.1));
    let row = p.cultures().unwrap().row_at(cell).unwrap();
    assert_eq!((row.name.as_str(), row.family.as_str(), row.technology, p.technology().unwrap().values[cell as usize]), ("Moonfolk", "Moonfolk", 4.0, 4.0));
    assert_eq!(row.way.as_deref(), Some("Deep holds"));
    let z = &p.elevation().unwrap().values;
    assert!(s.grid.cells().filter(|&c| p.cultures().unwrap().owner.values[c as usize] == key.unwrap()).all(|c| z[c as usize] > 0.0), "none at sea");
    let own: Vec<Settlement> = near(&p.towns(), there, 700.0);
    assert!(!own.is_empty() && own.iter().all(|t| t.name.to_lowercase().chars().all(|c| "aeiouhklmnpw'".contains(c))), "{own:?}");
    // Its next stroke is its own again, and another people's key is not taken.
    assert!(paint::brushes(&s.world).unwrap().new_culture > key);

    s.paint(Tool::Erase, 2000.0, &[there]);
    let was = s.first.cultures().unwrap().row_at(cell).unwrap().clone();
    s.paint(
        Tool::People { family: true, folk: Folk { namer: Some("norse".into()), living: Some(Living::Herding), way: Some(geoforge_strokes::OF_ITS_LAND.into()), ..Folk::default() } },
        100.0,
        &[there],
    );
    let p = s.made();
    let kin: Vec<_> = p.cultures().unwrap().table.rows.iter().filter(|(k, _)| s.first.cultures().unwrap().table.get(**k).is_some_and(|r| r.family == was.family)).map(|(_, r)| r).collect();
    assert!(!kin.is_empty() && kin.iter().all(|r| r.living == Living::Herding && r.way.is_none() && r.namer.starts_with("name norse")), "{:?}", kin.iter().map(|r| &r.name).collect::<Vec<_>>());
    assert!(p.cultures().unwrap().owner == s.first.cultures().unwrap().owner, "their land is as it was");
    paint::unpaint(&mut s.world).unwrap();
    assert!(s.made() == s.first);
}

/// A town founded, one moved, one made great and one razed: the rest stay, roads follow, and
/// each keeps its place when the world is made again.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-004"))]
fn towns_are_set_by_hand() {
    let mut s = Studio::new("towns");
    let first: Vec<Settlement> = s.first.towns().into_iter().cloned().collect();
    let at = |t: &Settlement| (t.lat_deg, t.lon_deg);
    let (great, moved, gone) = (&first[0], &first[1], &first[2]);
    // Land without a town, away from those.
    let land = |c: Cell| s.first.elevation().unwrap().values[c as usize] > 0.0;
    let free: Vec<(f64, f64)> = s.grid.cells().filter(|&c| land(c)).map(|c| s.at(c)).filter(|&p| near(&s.first.towns(), p, 200.0).is_empty()).collect();
    let (here, there) = (free[0], free[free.len() / 2]);
    let sea = s.at(s.grid.cells().find(|&c| s.first.elevation().unwrap().values[c as usize] < -3000.0).unwrap());
    s.paint(Tool::Found { name: Some("Newhaven".into()), people: 40_000.0 }, 100.0, &[here]);
    s.paint(Tool::Found { name: None, people: 9000.0 }, 100.0, &[sea]);
    s.paint(Tool::MoveTown, 100.0, &[at(moved), there]);
    s.paint(Tool::ChangeTown { name: Some("Alltown".into()), people: Some(2e6) }, 100.0, &[at(great)]);
    s.paint(Tool::Raze, 100.0, &[at(gone)]);
    let p = s.made();
    let towns = p.towns();
    assert_eq!(towns.len(), first.len(), "one more, one fewer, and none at sea");
    assert_eq!((towns[0].name.as_str(), towns[0].people), ("Alltown", 2e6));
    let of = |name: &str| towns.iter().find(|t| t.name == name);
    assert!(of("Newhaven").is_some_and(|t| at(t) == here) && of(&moved.name).is_some_and(|t| at(t) == there) && of(&gone.name).is_none());
    assert!(p.roads() != s.first.roads());
    s.paint(Tool::Erase, 300.0, &[at(great)]);
    s.paint(Tool::Erase, 300.0, &[at(gone)]);
    let p = s.made();
    assert!([great, gone].iter().all(|t| p.towns().contains(t)) && p.towns().iter().any(|t| t.name == "Newhaven"));
    paint::unpaint(&mut s.world).unwrap();
    assert!(s.made() == s.first);
}

/// Homelands are told as the world drew them, moved, and drawn afresh.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-005"))]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-006"))]
fn homelands_are_set() {
    let mut s = Studio::new("homelands");
    let told = paint::brushes(&s.world).unwrap();
    assert!(!told.homelands_by_hand && told.homelands.len() > 5 && told.homelands.iter().all(|h| h.name.is_some() && h.namer.is_some()));
    let there = s.at(s.crowded());
    let only = Homeland { name: Some("Firstfolk".into()), lat: there.0, lon: there.1, years: 9000.0, technology: Some(3.0), kind: None, living: Living::Farming, namer: Some("silvan".into()) };
    let send = |w: &mut World, homelands: &[Homeland]| Painting::read(&serde_json::to_vec(&serde_json::json!({ "homelands": homelands })).unwrap()).unwrap().keep(w);
    send(&mut s.world, std::slice::from_ref(&only)).unwrap();
    let p = s.made();
    let rows: Vec<_> = p.cultures().unwrap().table.rows.values().collect();
    assert!(rows.iter().all(|r| r.family == "Firstfolk" && r.namer.starts_with("name silvan")) && rows.iter().any(|r| r.name == "Firstfolk"));
    let now = paint::brushes(&s.world).unwrap();
    assert!(now.homelands_by_hand && now.homelands == [only.clone()]);
    for bad in [Homeland { lat: 95.0, ..only.clone() }, Homeland { years: 0.0, ..only.clone() }, Homeland { namer: Some("nurse".into()), ..only.clone() }] {
        let stamp = s.world.stamp();
        assert!(send(&mut s.world, &[bad]).is_err() && s.world.stamp() == stamp);
    }
    send(&mut s.world, &[]).unwrap();
    assert!(pipe::plan(&s.world).unwrap().layers.iter().any(|l| l.layer == LayerId::People));
    assert!(s.made() == s.first, "drawn again as they were");
}

/// Kinds, regions, winds, rivers, roads and places set down on a finished world stand once it is
/// made again, as told; erased, it is as it was.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-007"))]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-008"))]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-WORLDS-009"))]
fn whatever_is_set_down_by_hand_stands() {
    let mut s = Studio::new("marks");
    let has = paint::brushes(&s.world).unwrap();
    assert!(has.rivers && has.roads && has.kinds.len() == 3 && has.regions.len() == 5 && has.flows.len() == 3 && has.places.len() == 4);
    assert_eq!(has.places[0].list.len(), s.first.landmarks().unwrap().len());
    let new = has.regions.iter().find(|r| r.map == P::States).unwrap().new.unwrap();
    let rock = has.kinds.iter().find(|k| k.map == P::Lithology).unwrap().kinds.iter().find(|k| k.name.contains("asalt")).unwrap().kind;

    let c = s.crowded();
    let at = s.at(c);
    let far = s.first.settlements().unwrap().rows.values().map(|t| (t.lat_deg, t.lon_deg)).filter(|t| near(&[], *t, 0.0).is_empty()).max_by(|a, b| {
        let km = |p: &(f64, f64)| UnitVec3::from_lat_lon(p.0, p.1).angle_to(s.grid.center(c));
        km(a).total_cmp(&km(b))
    });
    let far = far.unwrap();
    let said = |v: serde_json::Value| serde_json::from_value::<geoforge_marks::Said>(v).unwrap();
    let one = |tool: Tool, path: &[(f64, f64)]| Stroke { tool, radius_km: 900.0, path: path.to_vec() };
    let sea = s.grid.cells().filter(|&c| s.first.elevation().unwrap().values[c as usize] < -1000.0 && s.at(c).0.abs() < 40.0).map(|c| s.at(c)).next().unwrap();
    let strokes = vec![
        one(Tool::Kind { map: P::Lithology, kind: rock }, &[at]),
        one(Tool::Comb { map: P::WindJan, speed: 20.0 }, &[sea, (sea.0, sea.1 + 5.0)]),
        one(Tool::Region { map: P::States, region: Some(new), said: said(serde_json::json!({"name": "Alland", "rule": "republic"})) }, &[at]),
        one(Tool::Road, &[at, far]),
        one(Tool::Put { map: P::Landmarks, said: said(serde_json::json!({"name": "High Keep"})) }, &[at]),
        one(Tool::Put { map: P::Deposits, said: said(serde_json::json!({"kind": "tin", "ore_mt": 77.0})) }, &[at]),
    ];
    let edited = paint::paint(&mut s.world, &strokes).unwrap();
    assert!(edited.iter().all(|e| e.1 > 0), "{edited:?}");
    assert_eq!(paint::told(&s.world, P::States, at).unwrap().unwrap()["name"], "Alland", "told before it is made again");
    let p = s.made();
    let state = p.states().unwrap();
    assert_eq!((state.row_at(c).unwrap().name.as_str(), state.row_at(c).unwrap().rule.as_str()), ("Alland", "republic"));
    assert_eq!(p.lithology().unwrap().owner.values[c as usize], rock);
    let wind = p.wind_jan().unwrap().values[s.grid.locate(UnitVec3::from_lat_lon(sea.0, sea.1)) as usize];
    assert!((f64::from(wind[0]) - 20.0).abs() < 0.5 && wind[1].abs() < 1.0, "{wind:?}");
    assert!(p.roads().unwrap().rows.keys().any(|k| k.0 > u64::from(geoforge_marks::FIRST_KEY)));
    let keep = p.landmarks().unwrap().rows.values().find(|l| l.name == "High Keep").unwrap();
    assert_eq!(keep.state.and_then(|k| state.table.get(k)).map(|r| r.name.as_str()), Some("Alland"));
    assert!(p.deposits().unwrap().rows.values().any(|d| d.kind == "tin" && d.ore_mt == 77.0));

    // Changed again on top, and then taken off.
    paint::paint(&mut s.world, &[one(Tool::Change { map: P::States, said: said(serde_json::json!({"name": "Newland"})) }, &[at])]).unwrap();
    assert_eq!(paint::told(&s.world, P::States, at).unwrap().unwrap()["name"], "Newland");
    let erased: Vec<Stroke> = [at, sea].map(|p| Stroke { tool: Tool::Erase, radius_km: 1800.0, path: vec![p, (p.0, p.1 + 5.0)] }).into();
    paint::paint(&mut s.world, &erased).unwrap();
    let again = s.made();
    for map in [P::Lithology, P::WindJan, P::States, P::Roads, P::Landmarks, P::Deposits] {
        assert!(again.get(map) == s.first.get(map), "{map} is as it was");
    }
}

/// An animal is let live at a pole it never came to and taken from ground it has, and both stay when
/// the world is made again; erased, its range is the world's own; one the world has not is refused.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-012"))]
fn animals_are_let_live() {
    use geoforge_products::creatures::{Creature, holds};
    let mut s = Studio::new("animals");
    let of = |p: &Products, id: &str| -> Creature { p.creatures().unwrap().rows.values().find(|c| c.kind.id == id).unwrap().clone() };
    let pole = s.grid.cells().find(|&c| s.at(c).0 > 85.0).unwrap();
    let elsewhere = s.first.creatures().unwrap().rows.values().filter(|c| !holds(&c.reach, pole));
    let widest = elsewhere.max_by_key(|c| c.reach.iter().map(|r| r[1]).sum::<u32>()).unwrap().clone();
    let id = widest.kind.id.clone();
    let has = s.grid.cells().filter(|&c| holds(&widest.reach, c) && s.at(c).0.abs() < 70.0).nth(5).unwrap();
    let (at_has, at_pole) = (s.at(has), s.at(pole));
    s.paint(Tool::Live { animal: id.clone(), here: false }, 600.0, &[at_has]);
    s.paint(Tool::Live { animal: id.clone(), here: true }, 600.0, &[at_pole]);
    let now = of(&s.made(), &id);
    assert!(!holds(&now.reach, has) && holds(&now.placed, pole) && !holds(&now.placed, has));
    s.paint(Tool::Erase, 1500.0, &[at_has]);
    s.paint(Tool::Erase, 1500.0, &[at_pole]);
    assert!(of(&s.made(), &id) == widest);
    let gryphon = Stroke { tool: Tool::Live { animal: "gryphon".into(), here: true }, radius_km: 300.0, path: vec![at_has] };
    assert!(paint::paint(&mut s.world, &[gryphon]).unwrap_err().to_string().contains("gryphon"));
}
