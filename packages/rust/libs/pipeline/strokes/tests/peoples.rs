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
    assert_eq!(paint::brushes(&s.world).unwrap().maps, SHADES);
    // Three crowded places far from each other, the first cool and wet enough
    // for hard winters to tell in what grows.
    let (rain, warmth) = (&s.first.precipitation().unwrap().values, &s.first.temperature().unwrap().values);
    let cool = |c: Cell| rain[c as usize] > 700.0 && (3.0..11.0).contains(&warmth[c as usize]);
    let n = &s.first.population().unwrap().values;
    let mut cells: Vec<Cell> = s.grid.cells().filter(|&c| s.at(c).0.abs() < 60.0).collect();
    cells.sort_by(|&a, &b| n[b as usize].total_cmp(&n[a as usize]));
    let mut places: Vec<Cell> = Vec::new();
    for c in cells.iter().copied().find(|&c| cool(c)).into_iter().chain(cells.iter().copied()) {
        if places.iter().all(|&p| s.grid.center(p).angle_to(s.grid.center(c)) > 0.5) {
            places.push(c);
        }
    }
    // The last made first, so each run makes no more than follows from it; what each map leads to.
    let runs: [&[(P, f64, P)]; 4] = [
        &[(P::Population, 100.0, P::Settlements)],
        &[(P::Technology, -1.5, P::Population)],
        &[(P::TemperatureRange, 40.0, P::Biome), (P::Precipitation, -2000.0, P::Biome), (P::Temperature, -15.0, P::Biome)],
        &[(P::CrustThickness, 15.0, P::RoughElevation), (P::RoughElevation, 2000.0, P::Elevation), (P::Relief, 2000.0, P::Population)],
    ];
    assert!(SHADES.iter().all(|m| runs.concat().iter().any(|r| r.0 == m.map)), "every map there is to paint");
    let mut before = s.first.clone();
    for run in runs {
        let strokes: Vec<Stroke> = run.iter().zip(&places).map(|(&(map, by, _), &at)| Stroke { tool: Tool::Raise { by, map }, radius_km: 1500.0, path: vec![s.at(at)] }).collect();
        paint::paint(&mut s.world, &strokes).unwrap();
        let now = s.made();
        for (&(map, _, follower), &at) in run.iter().zip(&places) {
            let here: Vec<usize> = s.grid.cells().filter(|&c| s.grid.center(c).angle_to(s.grid.center(at)) < 0.2).map(|c| c as usize).collect();
            let of = |p: &Products, m: P| match p.get(m).unwrap() {
                geoforge_products::ProductData::Settlements(_) => p.towns().iter().map(|t| format!("{t:?}")).collect::<Vec<_>>(),
                d => here.iter().map(|&c| d.scalar().map_or_else(|| d.owners().unwrap()[c].to_string(), |f| f.values[c].to_string())).collect(),
            };
            assert!(of(&now, map) != of(&before, map) && of(&now, follower) != of(&before, follower), "{map} is painted, and {follower} stays");
        }
        before = now;
    }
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
    let folk = Folk { name: Some("Moonfolk".into()), namer: Some("hawaiian".into()), living: None, technology: Some(4.0) };
    s.paint(Tool::Culture { culture: key, folk }, 1500.0, &[there]);
    let p = s.made();
    let cell = s.grid.locate(UnitVec3::from_lat_lon(there.0, there.1));
    let row = p.cultures().unwrap().row_at(cell).unwrap();
    assert_eq!((row.name.as_str(), row.family.as_str(), row.technology, p.technology().unwrap().values[cell as usize]), ("Moonfolk", "Moonfolk", 4.0, 4.0));
    let z = &p.elevation().unwrap().values;
    assert!(s.grid.cells().filter(|&c| p.cultures().unwrap().owner.values[c as usize] == key.unwrap()).all(|c| z[c as usize] > 0.0), "none at sea");
    let own: Vec<Settlement> = near(&p.towns(), there, 700.0);
    assert!(!own.is_empty() && own.iter().all(|t| t.name.to_lowercase().chars().all(|c| "aeiouhklmnpw'".contains(c))), "{own:?}");
    // Its next stroke is its own again, and another people's key is not taken.
    assert!(paint::brushes(&s.world).unwrap().new_culture > key);

    s.paint(Tool::Erase, 2000.0, &[there]);
    let was = s.first.cultures().unwrap().row_at(cell).unwrap().clone();
    s.paint(Tool::People { family: true, folk: Folk { namer: Some("norse".into()), living: Some(Living::Herding), ..Folk::default() } }, 100.0, &[there]);
    let p = s.made();
    let kin: Vec<_> = p.cultures().unwrap().table.rows.iter().filter(|(k, _)| s.first.cultures().unwrap().table.get(**k).is_some_and(|r| r.family == was.family)).map(|(_, r)| r).collect();
    assert!(!kin.is_empty() && kin.iter().all(|r| r.living == Living::Herding && r.namer.starts_with("name norse")), "{:?}", kin.iter().map(|r| &r.name).collect::<Vec<_>>());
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
    let only = Homeland { name: Some("Firstfolk".into()), lat: there.0, lon: there.1, years: 9000.0, technology: Some(3.0), living: Living::Farming, namer: Some("silvan".into()) };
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
