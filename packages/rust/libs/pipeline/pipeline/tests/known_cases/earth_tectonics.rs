//! Known cases, tectonics → geology → elevation: Earth's real plates (Bird's PB2002 outlines
//! and Euler poles) and crust (continental where ETOPO1's one-degree means stand above
//! −2000 m) go in; boundary
//! types, crust ages, provinces and the heightmap come out and are checked against PB2002's
//! boundary classes and ETOPO1. Half-degree grid: arcs and ridge offsets need ~50 km cells.
//!
//! `cargo test --test known_cases earth_tectonics:: -- --nocapture` prints the scorecard;
//! `cargo test --test known_cases earth_tectonics:: -- --ignored` asserts the known gaps.

use geoforge_core::product::LayerId;

use crate::known::{Scorecard, at, cells_in, mean};
use geoforge_body::Archetype;
use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::surface::{Block, BlockKind, BoundaryKind, CrustType, GeologicProvince as G, Plate};
use geoforge_products::{ProductData, Products};
use geoforge_tectonics::boundaries;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

/// PB2002's poles are relative to the Pacific plate; adding the Pacific's own motion over
/// the hotspots (HS3-NUVEL1A, Gripp & Gordon 2002) gives every plate its motion over the
/// mantle, which hotspot tracks need.
const PACIFIC_OVER_HOTSPOTS: (f64, f64, f64) = (-61.467, 90.326, 1.0613);

fn rotation(lat: f64, lon: f64, deg_per_myr: f64) -> Vec3 {
    UnitVec3::from_lat_lon(lat, lon).v() * deg_per_myr
}

struct Earth {
    grid: geoforge_core::grid::AnyGrid,
    products: Products,
    /// PB2002 plate code per partition key.
    codes: BTreeMap<u32, String>,
    etopo: Vec<f32>,
}

fn earth() -> &'static Earth {
    static E: OnceLock<Earth> = OnceLock::new();
    E.get_or_init(|| {
        let g = crate::known::grid_of(720, 360);
        // Heights are checked against ETOPO1's half-degree means.
        let etopo = crate::known::etopo_fine(&g);
        let (inputs, codes) = inputs(&g);
        let body = Archetype::Earth.context(Key(1), "Earth");
        let products = crate::known::run(&body, &g, inputs, &[LayerId::Tectonics, LayerId::Geology, LayerId::Elevation, LayerId::Circulation, LayerId::Climate, LayerId::Erosion]);
        Earth { grid: g, products, codes, etopo }
    })
}

/// Earth's inputs on grid `g` (720×360): PB2002's plates and motions, the crust (continental
/// where ETOPO1's one-degree means, as the model's inputs always have been, stand above
/// −2000 m), Earth's old blocks, its hotspots and upwellings, and how long its main
/// collisions have run; and each plate's PB2002 code by partition key.
pub fn inputs(g: &geoforge_core::grid::AnyGrid) -> (Products, BTreeMap<u32, String>) {
    let idx = crate::known::plate_index(g);
    let coarse = crate::known::etopo(g);
    let rows = crate::known::csv("pb2002_plates.csv");
    let (plat, plon, prate) = PACIFIC_OVER_HOTSPOTS;
    let pacific = rotation(plat, plon, prate);
    let mut table = Table::new();
    let mut codes = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        let w = rotation(r[2].parse().unwrap(), r[3].parse().unwrap(), r[4].parse().unwrap()) + pacific;
        let cells: Vec<UnitVec3> = g.cells().filter(|&c| usize::from(idx[c as usize]) == i).map(|c| g.center(c)).collect();
        let Some(home) = UnitVec3::centroid(cells) else {
            continue;
        };
        let pole = w.normalized().unwrap();
        table.insert(Key(i as u64 + 1), Plate { name: r[1].clone(), euler_pole: pole, rate_deg_per_myr: w.norm(), seed_point: home });
        codes.insert(i as u32 + 1, r[0].clone());
    }
    let owner = Field::from_values(g.spec(), idx.iter().map(|&i| u32::from(i) + 1).collect());
    let crust: Vec<CrustType> = coarse.iter().map(|&e| if e > -2000.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
    let mut inputs = Products::new();
    inputs.insert(ProductData::Blocks(blocks(g, &crust)));
    inputs.insert(ProductData::BoundaryAge(edge_ages(g, &owner.values, &codes)));
    inputs.insert(ProductData::Plates(Partition { owner, table }));
    inputs.insert(ProductData::CrustType(Field::from_values(g.spec(), crust)));
    inputs.insert(ProductData::Plumes(crate::known::points(g, "earth_plumes.csv")));
    inputs.insert(ProductData::Upwellings(crate::known::points(g, "earth_upwellings.csv")));
    (inputs, codes)
}

/// How long Earth's plate edges have run as they run today (`earth_edge_ages.csv`, by plate
/// pair), Ma, on the cells of each plate touching the other; zero where unlisted.
fn edge_ages(g: &geoforge_core::grid::AnyGrid, owner: &[u32], codes: &BTreeMap<u32, String>) -> Field<f32> {
    let key = |code: &str| codes.iter().find(|(_, c)| c.as_str() == code).map(|(&k, _)| k).unwrap();
    let mut v = vec![0.0f32; g.len()];
    for r in crate::known::csv("earth_edge_ages.csv") {
        let (a, b, age) = (key(&r[0]), key(&r[1]), r[2].parse::<f32>().unwrap());
        for c in g.cells() {
            let o = owner[c as usize];
            let other = if o == a {
                b
            } else if o == b {
                a
            } else {
                continue;
            };
            if g.neighbors(c).iter().any(|n| owner[n as usize] == other) {
                v[c as usize] = age;
            }
        }
    }
    Field::from_values(g.spec(), v)
}

/// Continental crust in none of Earth's mapped blocks: a middle-aged terrane, Ma.
const UNMAPPED_TERRANE_AGE_MA: f64 = 1000.0;

/// Earth's old blocks (`earth_blocks.csv`) on its continental crust; the crust in none of
/// them is one middle-aged terrane.
fn blocks(g: &geoforge_core::grid::AnyGrid, crust: &[CrustType]) -> Partition<Block> {
    let rows = crate::known::csv("earth_blocks.csv");
    let mut table = Table::new();
    table.insert(Key(1), geoforge_geology::blocks::terrane(UNMAPPED_TERRANE_AGE_MA));
    for r in &rows {
        let age: f64 = r[3].parse().unwrap();
        let row = match r[2].as_str() {
            "craton" => Block { kind: BlockKind::Craton, age_ma: age, strength: 1.0 },
            "belt" => geoforge_geology::blocks::belt(age),
            _ => geoforge_geology::blocks::terrane(age),
        };
        table.insert(Key(r[0].parse::<u64>().unwrap() + 1), row);
    }
    let idx = crate::known::block_index(g);
    let owner = idx.iter().zip(crust).map(|(&i, &c)| if c == CrustType::Continental { u32::from(i) + 1 } else { 0 }).collect();
    Partition { owner: Field::from_values(g.spec(), owner), table }
}

/// A PB2002 boundary step: midpoint, class, the two plates, length.
struct Step {
    lat: f64,
    lon: f64,
    class: String,
    plates: (String, String),
    km: f64,
}

fn steps() -> Vec<Step> {
    crate::known::csv("pb2002_steps.csv")
        .into_iter()
        .map(|r| {
            let (a, b) = r[3].split_at(2);
            Step { lat: r[0].parse().unwrap(), lon: r[1].parse().unwrap(), class: r[2].clone(), plates: (a.into(), b[1..].into()), km: r[4].parse().unwrap() }
        })
        .collect()
}

/// What the model calls each PB2002 class.
fn expected_kind(class: &str) -> BoundaryKind {
    match class {
        "SUB" | "OCB" | "CCB" => BoundaryKind::Convergent,
        "OSR" | "CRB" => BoundaryKind::Divergent,
        _ => BoundaryKind::Transform,
    }
}

/// Cells within `km` of a place.
fn around(e: &Earth, lat: f64, lon: f64, km: f64) -> Vec<Cell> {
    let here = UnitVec3::from_lat_lon(lat, lon);
    let step = 0.25;
    let n = (km / 111.2 / step).ceil() as i32 + 1;
    let mut v = BTreeSet::new();
    for dy in -n..=n {
        for dx in -n..=n {
            let la = (lat + f64::from(dy) * step).clamp(-89.9, 89.9);
            let lo = lon + f64::from(dx) * step / la.to_radians().cos().max(0.05);
            let c = at(&e.grid, la, lo);
            if e.grid.center(c).angle_to(here) * 6371.0 <= km {
                v.insert(c);
            }
        }
    }
    v.insert(at(&e.grid, lat, lon));
    v.into_iter().collect()
}

fn province_kinds_near(e: &Earth, lat: f64, lon: f64, km: f64) -> BTreeSet<G> {
    let p = e.products.provinces().unwrap();
    around(e, lat, lon, km).into_iter().filter_map(|c| p.row_at(c).map(|row| row.kind)).collect()
}

fn province_at(e: &Earth, lat: f64, lon: f64) -> String {
    let p = e.products.provinces().unwrap();
    p.row_at(at(&e.grid, lat, lon)).map_or("none".into(), |row| format!("{:?}", row.kind))
}

/// The model's boundary type per (cell, plate code, plate code), both orders.
fn boundary_kinds(e: &Earth) -> BTreeMap<(Cell, String, String), BoundaryKind> {
    let plates = e.products.plates().unwrap();
    let segs = boundaries::analyze(&e.grid, plates, 6371.0, &geoforge_tectonics::TectonicsParams::default().boundaries);
    let mut kind_at = BTreeMap::new();
    for seg in &segs {
        let (a, b) = (&e.codes[&(seg.a.0 as u32)], &e.codes[&(seg.b.0 as u32)]);
        for &c in &seg.cells {
            kind_at.insert((c, a.clone(), b.clone()), seg.kind);
            kind_at.insert((c, b.clone(), a.clone()), seg.kind);
        }
    }
    kind_at
}

/// Each PB2002 step against the model's boundary type there, by length.
fn boundary_types(s: &mut Scorecard, e: &Earth, steps: &[Step], kind_at: &BTreeMap<(Cell, String, String), BoundaryKind>) {
    let mut by_class: BTreeMap<&str, (f64, f64, f64)> = BTreeMap::new(); // (agree, found, total) km
    for st in steps {
        let found = around(e, st.lat, st.lon, 80.0).into_iter().find_map(|c| kind_at.get(&(c, st.plates.0.clone(), st.plates.1.clone())).copied());
        let t = by_class.entry(&st.class).or_default();
        t.2 += st.km;
        if let Some(k) = found {
            t.1 += st.km;
            if k == expected_kind(&st.class) {
                t.0 += st.km;
            }
        }
    }
    let (agree, found, total) = by_class.values().fold((0.0, 0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2));
    s.range("boundaries", "PB2002 boundary length found on the grid", found / total, 0.8..=1.0, "");
    s.range("boundaries", "type agrees with PB2002 (of length found)", agree / found, 0.7..=1.0, "");
    for (class, what) in [
        ("SUB", "subduction → convergent"),
        ("OSR", "spreading ridge → divergent"),
        ("OTF", "oceanic transform → transform"),
        ("CCB", "continental collision → convergent"),
        ("CRB", "continental rift → divergent"),
    ] {
        let (a, f, _) = by_class[class];
        s.range("boundaries", format!("{class}: {what}"), a / f, 0.6..=1.0, "");
        if class == "OTF" {
            s.gap("ridge–transform staircases read as oblique ridge: the boundary normal is fitted over 150 km and stretches under 100 km merge");
        }
    }
}

fn crust_age(s: &mut Scorecard, e: &Earth, steps: &[Step]) {
    let g = &e.grid;
    let age = crate::known::scalar(&e.products, Products::crust_age);
    let crust = e.products.crust_type().unwrap();
    let ocean: Vec<Cell> = g.cells().filter(|&c| *crust.get(c) == CrustType::Oceanic).collect();
    s.range("crust age", "mean ocean-floor age", mean(g, &ocean, |c| age[c as usize]), 45.0..=85.0, "Ma");
    s.range("crust age", "oldest ocean floor", ocean.iter().map(|&c| age[c as usize]).fold(0.0, f64::max), 150.0..=280.0, "Ma");
    let mut ridge_ages: Vec<f64> = steps.iter().filter(|st| st.class == "OSR").map(|st| at(g, st.lat, st.lon)).filter(|&c| *crust.get(c) == CrustType::Oceanic).map(|c| age[c as usize]).collect();
    ridge_ages.sort_by(f64::total_cmp);
    s.range("crust age", "median age at PB2002 spreading ridges", ridge_ages[ridge_ages.len() / 2], 0.0..=10.0, "Ma");
}

/// Provinces at places with a known geology.
fn provinces(s: &mut Scorecard, e: &Earth, steps: &[Step]) {
    let g = &e.grid;
    let near_share = |class: &str, kind: &[G], km: f64| {
        let st: Vec<&Step> = steps.iter().filter(|st| st.class == class).collect();
        let hit = st.iter().filter(|st| kind.iter().any(|k| province_kinds_near(e, st.lat, st.lon, km).contains(k))).map(|st| st.km).sum::<f64>();
        hit / st.iter().map(|st| st.km).sum::<f64>()
    };
    s.range("provinces", "spreading ridges with a mid-ocean ridge nearby", near_share("OSR", &[G::MidOceanRidge], 100.0), 0.8..=1.0, "");
    s.range("provinces", "subduction zones with a trench nearby", near_share("SUB", &[G::OceanTrench], 150.0), 0.7..=1.0, "");
    s.range("provinces", "subduction zones with a volcanic arc within 350 km", near_share("SUB", &[G::VolcanicArc], 350.0), 0.6..=1.0, "");
    s.range("provinces", "continental collisions with an orogen nearby", near_share("CCB", &[G::CollisionOrogen], 200.0), 0.6..=1.0, "");
    s.range("provinces", "continental rifts with a rift nearby", near_share("CRB", &[G::ContinentalRift], 200.0), 0.5..=1.0, "");
    // Arc–trench gap: from each subduction step to the nearest arc cell within 800 km.
    let prov = e.products.provinces().unwrap();
    let mut gaps_km: Vec<f64> = steps
        .iter()
        .filter(|st| st.class == "SUB")
        .filter_map(|st| {
            let here = UnitVec3::from_lat_lon(st.lat, st.lon);
            around(e, st.lat, st.lon, 800.0).into_iter().filter(|&c| prov.row_at(c).is_some_and(|r| r.kind == G::VolcanicArc)).map(|c| g.center(c).angle_to(here) * 6371.0).reduce(f64::min)
        })
        .collect();
    gaps_km.sort_by(f64::total_cmp);
    s.range("provinces", "median arc–trench distance (Earth 150–300)", gaps_km[gaps_km.len() / 2], 120.0..=320.0, "km");
    let stable = ["Craton", "Platform", "IntracratonicBasin", "PaleoOrogen"];
    for (name, lat, lon) in [("Canadian Shield", 58.0, -95.0), ("Siberian platform", 63.0, 105.0), ("West Africa", 15.0, -5.0), ("Western Australia", -26.0, 122.0), ("Amazon craton", -8.0, -55.0)] {
        s.one_of("provinces", format!("{name} is a stable interior"), &province_at(e, lat, lon), &stable);
    }
    let arc = ["VolcanicArc", "ForearcBasin", "BackarcBasin", "AccretionaryWedge", "CollisionOrogen", "OrogenicPlateau"];
    s.one_of("provinces", "central Andes (20°S 68°W)", &province_at(e, -20.0, -68.0), &arc);
    s.one_of("provinces", "Himalaya (29°N 84°E)", &province_at(e, 29.0, 84.0), &["CollisionOrogen"]);
    s.one_of("provinces", "Zagros (32°N 50°E)", &province_at(e, 32.0, 50.0), &["CollisionOrogen"]);
    // India and Arabia go under Asia: the plateau grows on Asia, the foreland on them.
    for (name, lat, lon, want) in
        [("Tibet (33°N 88°E)", 33.0, 88.0, "OrogenicPlateau"), ("Ganges plain (26°N 82°E)", 26.0, 82.0, "ForelandBasin"), ("Mesopotamia (32°N 45°E)", 32.0, 45.0, "ForelandBasin")]
    {
        s.one_of("provinces", name, &province_at(e, lat, lon), &[want]);
    }
}

/// The heightmap against ETOPO1.
fn elevation(s: &mut Scorecard, e: &Earth, steps: &[Step]) {
    let g = &e.grid;
    let z = crate::known::scalar(&e.products, Products::elevation);
    let real: Vec<f64> = e.etopo.iter().map(|&v| f64::from(v)).collect();
    let all: Vec<Cell> = g.cells().collect();
    let land_share = |v: &[f64]| mean(g, &all, |c| f64::from(u8::from(v[c as usize] >= 0.0)));
    s.range("elevation", format!("land share of the surface (ETOPO1 {:.2})", land_share(&real)), land_share(&z), 0.25..=0.33, "");
    let corr = |cells: &[Cell]| {
        let (mx, my) = (mean(g, cells, |c| z[c as usize]), mean(g, cells, |c| real[c as usize]));
        let cov = mean(g, cells, |c| (z[c as usize] - mx) * (real[c as usize] - my));
        let sx = mean(g, cells, |c| (z[c as usize] - mx).powi(2)).sqrt();
        let sy = mean(g, cells, |c| (real[c as usize] - my).powi(2)).sqrt();
        cov / (sx * sy)
    };
    let mid: Vec<Cell> = all.iter().copied().filter(|&c| crate::known::lat_lon(g, c).0.abs() < 60.0).collect();
    let land: Vec<Cell> = mid.iter().copied().filter(|&c| real[c as usize] >= 0.0).collect();
    let deep: Vec<Cell> = mid.iter().copied().filter(|&c| real[c as usize] < -2000.0).collect();
    s.range("elevation", "correlation with ETOPO1, 60°S–60°N", corr(&mid), 0.85..=1.0, "");
    s.range("elevation", "correlation over land", corr(&land), 0.4..=1.0, "");
    s.range("elevation", "correlation over the deep ocean", corr(&deep), 0.5..=1.0, "");

    // Each statistic for the model and for ETOPO1.
    let both = |f: &dyn Fn(&[f64]) -> f64| (f(&z), f(&real));
    let where_mean = |v: &[f64], cells: &[Cell], keep: &dyn Fn(f64) -> bool| mean(g, &cells.iter().copied().filter(|&c| keep(v[c as usize])).collect::<Vec<_>>(), |c| v[c as usize]);
    let (m, r) = both(&|v| where_mean(v, &all, &|x| x < 0.0));
    s.range("elevation", format!("mean ocean depth (ETOPO1 {r:.0})"), m, -4200.0..=-3200.0, "m");
    let (m, r) = both(&|v| where_mean(v, &mid, &|x| x >= 0.0));
    s.range("elevation", format!("mean land height, 60°S–60°N (ETOPO1 {r:.0})"), m, 450.0..=950.0, "m");
    let (m, r) = both(&|v| mean(g, &land, |c| f64::from(u8::from(v[c as usize] > 1000.0))));
    s.range("elevation", format!("land above 1000 m, 60°S–60°N (ETOPO1 {r:.2})"), m, 0.13..=0.30, "")
        .gap("inland ranges rise only within reach of a fast collision: no wide plate-edge deformation (the Rockies), no plume domes (Ethiopia), no high-standing basins (the Tarim)");
    let (m, r) = both(&|v| mean(g, &land, |c| f64::from(u8::from(v[c as usize] > 2000.0))));
    s.range("elevation", format!("land above 2000 m, 60°S–60°N (ETOPO1 {r:.2})"), m, 0.03..=0.10, "");
    let ridge: Vec<Cell> = steps.iter().filter(|st| st.class == "OSR").map(|st| at(g, st.lat, st.lon)).collect();
    let (m, r) = both(&|v| mean(g, &ridge, |c| v[c as usize]));
    s.range("elevation", format!("depth at spreading ridges (ETOPO1 {r:.0})"), m, -3300.0..=-2200.0, "m");
    let subs: Vec<&Step> = steps.iter().filter(|st| st.class == "SUB" && st.lat.abs() < 60.0).collect();
    let trench = |v: &[f64]| subs.iter().map(|st| around(e, st.lat, st.lon, 200.0).into_iter().map(|c| v[c as usize]).fold(f64::INFINITY, f64::min)).sum::<f64>() / subs.len() as f64;
    let (m, r) = both(&trench);
    s.range("elevation", format!("deepest point near subduction zones (ETOPO1 {r:.0})"), m, -7000.0..=-4500.0, "m")
        .gap("trenches are cut to their full depth on half-degree cells, ~2 km deeper than Earth's cell means");
    for (name, lat, lon0, lon1, want, gap) in [
        ("Tibet, 30–35°N 80–95°E", 30.0..=35.0, 80.0, 95.0, 3500.0..=5500.0, None),
        ("Himalaya, 27.5–29.5°N 80–90°E", 27.5..=29.5, 80.0, 90.0, 2500.0..=5500.0, None),
        ("Ganges plain, 24–27°N 78–88°E", 24.0..=27.0, 78.0, 88.0, 0.0..=500.0, None),
        (
            "Iranian plateau, 30–35°N 52–60°E",
            30.0..=35.0,
            52.0,
            60.0,
            800.0..=1800.0,
            Some(
                "PB2002's Arabia converges at 3.4–3.7 cm/yr against Eurasia (~2.2 by GPS): over its 25 Myr the squeeze thickens Iran's weak terranes to ~53 km (CRUST1.0 ~44) and lifts a plateau, not ranges and basins",
            ),
        ),
        ("Mesopotamia, 30–34°N 43–47°E", 30.0..=34.0, 43.0, 47.0, -100.0..=400.0, None),
        ("central Andes, 15–25°S 70–65°W", -25.0..=-15.0, -70.0, -65.0, 2000.0..=4000.0, None),
        ("Peruvian Andes, 8–12°S 78–74°W", -12.0..=-8.0, -78.0, -74.0, 1200.0..=3000.0, None),
        (
            "Pampean ranges, 28–34°S 68–64°W",
            -34.0..=-28.0,
            -68.0,
            -64.0,
            200.0..=1500.0,
            Some("no flat-slab segments: the model's slab is as old here as under the Altiplano, so the plateau runs on to 37°S"),
        ),
        ("Cascades, 43–48°N 123–120°W", 43.0..=48.0, -123.0, -120.0, 400.0..=1500.0, None),
        (
            "Amazon basin, 5°S–0 65–55°W",
            -5.0..=0.0,
            -65.0,
            -55.0,
            0.0..=300.0,
            Some("plains stand by isostasy at ~350 m, and the Andean slab sags them only 150 m; the real basin sank ~400 m and filled with sediment"),
        ),
        (
            "Rocky Mountains, 38–42°N 110–105°W",
            38.0..=42.0,
            -110.0,
            -105.0,
            1500.0..=3000.0,
            Some(
                "the painted Laramide belt keeps a 9 km root (41 km of crust; CRUST1.0 has 46) and Yellowstone's plume lifts it ~600 m; the Cordillera's hot mantle lifts it ~1 km more (the crust case, on CRUST1.0, reaches 1.7 km)",
            ),
        ),
        (
            "Tian Shan, 40–44°N 74–88°E",
            40.0..=44.0,
            74.0,
            88.0,
            1500.0..=2500.0,
            Some("the squeeze beyond the Tarim thickens the Tian Shan's crust to ~45 km where CRUST1.0 has ~50, and the Tarim sits low"),
        ),
        (
            "Mongolian plateau, 44–50°N 95–110°E",
            44.0..=50.0,
            95.0,
            110.0,
            800.0..=2500.0,
            Some("Tibet's weak terranes soak up India's push before it reaches Mongolia's; Mongolia's height owes much to the mantle beneath it (the Hangay dome), which the model has no plume for"),
        ),
        (
            "Central Australian ranges, 25–22°S 128–136°E",
            -25.0..=-22.0,
            128.0,
            136.0,
            300.0..=900.0,
            Some("intraplate orogenies thickened central Australia's crust to ~42 km (CRUST1.0); the blocks map has it as 35 km unmapped terrane, and the mantle's random basins sink it further"),
        ),
        ("Canadian Shield, 50–60°N 100–80°W", 50.0..=60.0, -100.0, -80.0, 0.0..=500.0, None),
        ("Siberian craton, 60–70°N 95–115°E", 60.0..=70.0, 95.0, 115.0, 0.0..=700.0, None),
        (
            "West Siberian plain, 55–65°N 65–80°E",
            55.0..=65.0,
            65.0,
            80.0,
            -100.0..=300.0,
            Some("far from every slab and slow over the mantle, the interior swell lifts it as it lifts Africa; the real plain sank over a Triassic rift and filled with sediment"),
        ),
        (
            "Ethiopian highlands, 5–10°N 36–40°E",
            5.0..=10.0,
            36.0,
            40.0,
            1000.0..=2600.0,
            Some("Afar's plume lifts ~600 m, but the rift thins the crust to ~32 km where CRUST1.0 has ~38 (the flood basalts thickened it)"),
        ),
    ] {
        let cells = cells_in(g, lat, lon0, lon1);
        let (m, r) = both(&|v| mean(g, &cells, |c| v[c as usize]));
        s.range("elevation", format!("{name} (ETOPO1 {r:.0})"), m, want, "m");
        if let Some(why) = gap {
            s.gap(why);
        }
    }
}

/// With `KNOWN_CASES_DUMP` set, the fields for a look at the map.
/// Earthquake rates on PB2002's plates against the USGS catalogue: ~140 magnitude 6+ quakes
/// a year worldwide (1900–2023), dense at subduction zones, rare in stable interiors.
fn earthquakes(s: &mut Scorecard, e: &Earth) {
    let (rate, corner) = geoforge_analysis::hazards::earthquakes(&e.grid, 6371.0, &e.products);
    let per_year: f64 = e.grid.cells().map(|c| rate[c as usize] * e.grid.area_sr(c) * 6371f64.powi(2) / 1e4).sum();
    s.range("hazards", "magnitude 6+ quakes a year, worldwide (USGS ~140)", per_year, 70.0..=300.0, "");
    let region = |lat: f64, lon: f64| mean(&e.grid, &around(e, lat, lon, 300.0), |c| rate[c as usize]);
    for (name, lat, lon, want) in [
        // JMA: ~17 a year over the 2.6×10⁶ km² round Japan; Chile and Sumatra a few a year
        // along ~4000 km of coast.
        ("Japan (36°N 140°E)", 36.0, 140.0, 0.03..=1.0),
        ("central Chile (33°S 72°W)", -33.0, -72.0, 0.01..=1.0),
        ("Sumatra (2°S 100°E)", -2.0, 100.0, 0.01..=1.0),
        ("central Australia (25°S 134°E)", -25.0, 134.0, 0.0..=0.002),
        ("Siberian craton (65°N 100°E)", 65.0, 100.0, 0.0..=0.002),
        ("Brazilian shield (10°S 50°W)", -10.0, -50.0, 0.0..=0.002),
    ] {
        s.range("hazards", format!("magnitude 6+ a year per 10,000 km², {name}"), region(lat, lon), want, "");
    }
    let largest = |lat: f64, lon: f64| around(e, lat, lon, 300.0).into_iter().map(|c| corner[c as usize]).fold(0.0, f64::max);
    s.range("hazards", "largest magnitude, Chile (Valdivia 1960: 9.5)", largest(-38.0, -73.0), 9.0..=9.6, "");
    s.range("hazards", "largest magnitude, Himalaya (Assam 1950: 8.6)", largest(28.0, 85.0), 8.0..=9.0, "");
    s.range("hazards", "largest magnitude, San Andreas (Fort Tejon 1857: 7.9)", largest(35.5, -120.5), 7.5..=8.5, "");
}

fn dump(e: &Earth, kind_at: &BTreeMap<(Cell, String, String), BoundaryKind>) {
    let prov = e.products.provinces().unwrap();
    crate::known::dump("tectonics_elevation", crate::known::scalar(&e.products, Products::elevation));
    crate::known::dump("tectonics_rough_elevation", crate::known::scalar(&e.products, Products::rough_elevation));
    crate::known::dump("tectonics_precipitation", crate::known::scalar(&e.products, Products::precipitation));
    crate::known::dump("tectonics_temperature", crate::known::scalar(&e.products, Products::temperature));
    crate::known::dump("tectonics_crust_age", crate::known::scalar(&e.products, Products::crust_age));
    crate::known::dump("tectonics_crust_thickness", crate::known::scalar(&e.products, Products::crust_thickness));
    if let Some(b) = e.products.blocks() {
        crate::known::dump("tectonics_blocks", b.owner.values.iter().map(|&k| f64::from(k)));
        crate::known::dump("tectonics_block_strength", e.grid.cells().map(|c| b.row_at(c).map_or(-1.0, |r| r.strength)));
    }
    crate::known::dump("tectonics_provinces", e.grid.cells().map(|c| prov.row_at(c).map_or(-1.0, |r| f64::from(r.kind as u8))));
    crate::known::dump("tectonics_province_rate", e.grid.cells().map(|c| prov.row_at(c).map_or(-1.0, |r| r.convergence_rate_cm_yr)));
    crate::known::dump("tectonics_province_lift", e.grid.cells().map(|c| prov.row_at(c).map_or(-1.0, |r| r.elevation_intensity)));
    let mut kinds = vec![-1.0; e.grid.len()];
    for ((c, _, _), k) in kind_at {
        kinds[*c as usize] = f64::from(*k as u8);
    }
    crate::known::dump("tectonics_boundary_kind", kinds);
}

/// The shape of the heights: coasts, land by height, roughness, overlap, Tibet.
fn shape(s: &mut Scorecard, e: &Earth) {
    let model = crate::known::scalar(&e.products, Products::elevation);
    let real: Vec<f64> = e.etopo.iter().map(|&v| f64::from(v)).collect();
    let crust: Vec<CrustType> = e.products.crust_type().unwrap().values.clone();
    let age_ma = crate::known::scalar(&e.products, Products::crust_age);
    let h = crate::earth_shape::Heights { grid: &e.grid, model: &model, real: &real, crust: &crust, age_ma: &age_ma };
    crate::earth_shape::coasts(s, &h);
    crate::earth_shape::heights(s, &h);
    crate::earth_shape::tibet(s, &h);
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let steps = steps();
        let kind_at = boundary_kinds(e);
        dump(e, &kind_at);
        let mut s = Scorecard::default();
        boundary_types(&mut s, e, &steps, &kind_at);
        crust_age(&mut s, e, &steps);
        provinces(&mut s, e, &steps);
        elevation(&mut s, e, &steps);
        shape(&mut s, e);
        earthquakes(&mut s, e);
        s
    })
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-002"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-003"))]
fn tectonics_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_tectonics");
}

#[test]
#[ignore = "known gaps: run with --ignored"]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-004"))]
fn tectonics_known_gaps() {
    scorecard().assert_gaps();
}
