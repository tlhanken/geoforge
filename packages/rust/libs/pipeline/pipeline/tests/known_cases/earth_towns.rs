//! Known cases, towns: the towns of `earth_cultures`' peoples in 1500, on `earth_deposits`'
//! Earth, checked against Europe's cities of 1500 (de Vries 1984: 95 of 10,000 people or more
//! between 36° and 60° north and 10° west and 24° east; the rivers beside them the model's) and
//! England's towns of about 1300 (Britnell 1994; Dyer 2000).
//!
//! `cargo test --release --test known_cases earth_towns:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::Scorecard;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::seed::Seed;
use geoforge_passes::{Passes, PassesParams};
use geoforge_products::surface::Settlement;
use geoforge_products::{Generator, Products, RunContext};
use geoforge_towns::{Towns, TownsParams};
use std::collections::BTreeSet;
use std::sync::OnceLock;

/// South, north, west and east.
const EUROPE: [f64; 4] = [36.0, 60.0, -10.0, 24.0];
const ENGLAND: [f64; 4] = [50.0, 55.2, -5.5, 1.7];

const GAPS: &[(&str, &str)] = &[
    ("England's towns of 2000 and more (about 50)", "at half a degree a cell is wider than a market's reach, so there is room for few (33 at a third of a degree)"),
    ("Those of 40,000 by such a river (0.7)", "at the edge of its range, and over it on some seeds: real cities as great as often lived by the sea, a small river or a court"),
];

/// Earth with its peoples of 1500 and their towns.
pub fn peopled() -> &'static Products {
    static P: OnceLock<Products> = OnceLock::new();
    P.get_or_init(|| settled(1))
}

/// Earth with its peoples, their towns drawn by `seed`.
fn settled(seed: u64) -> Products {
    let e = earth();
    let mut p = e.p.clone();
    p.extend(crate::earth_cultures::peoples().clone());
    let ctx = RunContext { root_seed: Seed(seed), body: &e.body, grid: &e.grid };
    p.extend(Passes::run(&ctx, &p, &PassesParams::default()).unwrap());
    let made = Towns::run(&ctx, &p, &TownsParams::default()).unwrap();
    p.extend(made);
    p
}

/// What is held against the record: its name, the range it may lie in, and its unit.
type Case = (String, std::ops::RangeInclusive<f64>, &'static str);

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        // Luck picks among the places a city may stand: one draw's forty greatest say little.
        let draws: Vec<Vec<(Case, f64)>> = std::iter::once(measured(peopled())).chain((2..=DRAWS).map(|seed| measured(&settled(seed)))).collect();
        let mut s = Scorecard::default();
        for (i, ((name, want, unit), _)) in draws[0].iter().enumerate() {
            let mean = draws.iter().map(|d| d[i].1).sum::<f64>() / draws.len() as f64;
            s.range("towns", name.clone(), mean, want.clone(), unit).gap_if_listed(name, GAPS);
        }
        s
    })
}

/// How many times the towns are drawn.
const DRAWS: u64 = 4;

fn measured(p: &Products) -> Vec<(Case, f64)> {
    let e = earth();
    let people = p.population().unwrap();
    let everyone: f64 = e.grid.cells().map(|c| f64::from(people.values[c as usize]) * e.grid.area_sr(c) * 6371.0f64.powi(2)).sum();
    let towns: Vec<&Settlement> = p.towns();
    let within = |[south, north, west, east]: [f64; 4], least: f64| -> Vec<&Settlement> {
        towns.iter().copied().filter(|t| (south..north).contains(&t.lat_deg) && (west..east).contains(&t.lon_deg) && t.people >= least).collect()
    };
    let mut s = Vec::new();
    let mut case = |name: String, got: f64, want: std::ops::RangeInclusive<f64>, unit: &'static str| {
        s.push(((name, want, unit), got));
    };
    case("In towns of 2000 and more (some 10)".into(), 100.0 * towns.iter().map(|t| t.people).sum::<f64>() / everyone, 6.0..=15.0, "%");
    for (least, real, want) in [(1e4, 95, 60.0..=150.0), (2e4, 43, 25.0..=70.0), (4e4, 18, 9.0..=30.0), (1e5, 4, 2.0..=9.0)] {
        case(format!("Europe's cities of {least:.0} and more ({real})"), within(EUROPE, least).len() as f64, want, "");
    }
    case("The greatest city (Beijing, 0.67)".into(), towns[0].people / 1e6, 0.3..=1.2, "million");
    case("England's towns of 2000 and more (about 50)".into(), within(ENGLAND, 2e3).len() as f64, 25.0..=90.0, "");

    // By the sea, by a river that carries boats, or by neither.
    let boats: BTreeSet<Cell> = p.rivers().unwrap().nodes.rows.values().filter(|n| n.discharge_m3_s >= 100.0).map(|n| n.cell).collect();
    let beside = |t: &Settlement, what: &dyn Fn(Cell) -> bool| {
        let c = e.grid.locate(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg));
        what(c) || e.grid.neighbors(c).iter().any(what)
    };
    let sea = |t: &Settlement| beside(t, &|c| *p.elevation().unwrap().get(c) < 0.0);
    let river = |t: &Settlement| beside(t, &|c| boats.contains(&c));
    // How much oftener than its people: a coarser grid puts more of both beside water.
    let folk: Vec<(Settlement, f64)> = crate::known::cells_in(&e.grid, EUROPE[0]..=EUROPE[1], EUROPE[2], EUROPE[3])
        .into_iter()
        .map(|c| {
            let at = e.grid.center(c).to_lat_lon();
            let here = Settlement { lat_deg: at.lat_deg, lon_deg: at.lon_deg, ..towns[0].clone() };
            (here, f64::from(people.values[c as usize]) * e.grid.area_sr(c))
        })
        .collect();
    let oftener = |cities: &[&Settlement], f: &dyn Fn(&Settlement) -> bool| {
        let of_people = folk.iter().filter(|(t, _)| f(t)).map(|p| p.1).sum::<f64>() / folk.iter().map(|p| p.1).sum::<f64>();
        cities.iter().filter(|t| f(t)).count() as f64 / cities.len().max(1) as f64 / of_people
    };
    let (cities, great) = (within(EUROPE, 1e4), within(EUROPE, 4e4));
    case("Europe's cities by the sea, against its people (1.6)".into(), oftener(&cities, &sea), 1.2..=2.2, "times");
    case("By a river of 100 m³/s (1.1)".into(), oftener(&cities, &river), 0.8..=1.5, "times");
    case("By neither (0.5)".into(), oftener(&cities, &|t| !sea(t) && !river(t)), 0.25..=0.75, "times");
    case("Those of 40,000 by such a river (0.7)".into(), oftener(&great, &river), 0.4..=1.1, "times");
    s
}

/// Earth's towns of 1500 are as many and as great as they were, and stand by water as often.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-007"))]
fn towns_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_towns");
}

/// What the towns do not yet show; asserts it all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-007"))]
fn towns_known_gaps() {
    scorecard().assert_gaps();
}
