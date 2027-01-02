//! Known cases, people: the land of `earth_deposits`' Earth, its climate and rivers the
//! model's, and the people it feeds at each step of technology, checked against how many
//! lived there. Every land is taken as full, with no luck drawn, so a crowded country should
//! come out near what it held and an unsettled one at more.
//!
//! `cargo test --release --test known_cases earth_people:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::{Earth, earth};
use crate::known::{Scorecard, cells_in};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_people::{People, PeopleParams};
use geoforge_products::surface::{Culture, Living};
use geoforge_products::{Generator, ProductData, RunContext};
use std::collections::BTreeMap;
use std::ops::RangeInclusive;
use std::sync::OnceLock;

/// A land as a box (south, north, west, east), and the people a square kilometre of it should
/// feed at the medieval step.
type Land = (&'static str, [f64; 4], RangeInclusive<f64>);

/// Bounds from what the land held about 1500 (McEvedy and Jones by way of Clio-Infra; England
/// counted in 1086 and 1290) up to a few times that where it stood half empty.
const LANDS: &[Land] = &[
    ("England", [51.0, 53.5, -3.0, 1.0], 13.0..=40.0),
    ("France", [44.0, 49.5, -1.0, 6.0], 18.0..=60.0),
    ("The Po plain", [44.8, 45.6, 8.0, 12.0], 25.0..=90.0),
    ("The Nile delta", [30.2, 31.4, 30.2, 32.2], 40.0..=200.0),
    ("The Ganges plain", [25.0, 27.5, 79.0, 86.0], 30.0..=120.0),
    ("The North China plain", [34.0, 38.0, 114.0, 118.0], 25.0..=100.0),
    ("The Deccan", [14.0, 20.0, 75.0, 79.0], 12.0..=60.0),
    ("Java", [-8.0, -6.5, 107.0, 112.0], 15.0..=80.0),
    ("The Ukrainian steppe", [47.0, 49.0, 32.0, 38.0], 2.0..=20.0),
    ("Mongolia", [44.0, 48.0, 98.0, 112.0], 0.2..=3.0),
    ("The Sahara", [20.0, 26.0, 0.0, 20.0], 0.0..=0.5),
    ("Arabia's interior", [18.0, 24.0, 45.0, 53.0], 0.0..=1.0),
    ("Central Australia", [-26.0, -20.0, 125.0, 135.0], 0.0..=1.5),
    ("Tibet", [31.0, 36.0, 82.0, 92.0], 0.0..=1.0),
    ("Yakutia", [62.0, 68.0, 110.0, 140.0], 0.0..=0.3),
    ("The Amazon", [-7.0, -2.0, -70.0, -58.0], 0.0..=5.0),
    ("The Congo basin", [-3.0, 3.0, 17.0, 26.0], 0.5..=8.0),
];

/// Everyone on Earth at each step were its land full, millions: at least those there were
/// (tribal: 2000 BCE; 1 CE; 1300; 1900; 2000) and not over six times as many.
const EVERYONE: [(f64, &str, RangeInclusive<f64>); 5] =
    [(1.0, "tribal", 33.0..=200.0), (2.0, "ancient", 230.0..=1400.0), (3.0, "medieval", 430.0..=2600.0), (4.0, "industrial", 1650.0..=9900.0), (5.0, "modern", 6100.0..=36_600.0)];

/// Lands off their range, and what each has on the observed climate at a third of a degree.
const GAPS: &[(&str, &str)] = &[
    ("The Nile delta", "just under its range (37): the modelled Nile lost some of its rain when East Africa, twice too wet, got nearer the real one"),
    ("The Ganges plain", "its rain is a third of the real (410 mm, observed 1170)"),
    ("The Sahara", "its southern edge gets a little rain that it should not (85 mm in the middle, observed 33)"),
    ("The North China plain", "a little short of growing season (28 on the observed climate)"),
    ("The Ukrainian steppe", "the modelled steppe is wet enough for forest soil and a second crop (21 on the observed climate, just over)"),
    ("Mongolia", "the modelled steppe is too wet and mild (3.1 on the observed climate, just over)"),
    ("Arabia's interior", "herds are counted by the year's growth, and there it comes in a few weeks (1.3 on the observed climate)"),
    ("Central Australia", "a crop is counted by its mean year, and there most years fail (5.3 on the observed climate)"),
    ("The Amazon", "most of it is taken for river silt, better ground than it is (6.7 on the observed climate)"),
    ("The Congo basin", "the modelled Congo has a dry season (6.3 on the observed climate, in its range)"),
];

/// How many each cell feeds: Earth held by one people for longer than it takes to fill.
fn full(e: &Earth, technology: f64) -> Vec<f64> {
    let ctx = RunContext { root_seed: Seed(1), body: &e.body, grid: &e.grid };
    let everywhere = Culture {
        name: "All".into(),
        family: "All".into(),
        color: [0; 3],
        mother: None,
        hearth: e.grid.center(0),
        years: 1e5,
        technology,
        living: Living::Farming,
        kind: None,
        way: None,
        descent: Vec::new(),
        namer: "norse".into(),
    };
    let table = Table { rows: BTreeMap::from([(Key(1), everywhere)]) };
    let mut p = e.p.clone();
    p.insert(ProductData::Cultures(Partition { owner: Field::filled(e.grid.spec(), 1), table }));
    p.insert(ProductData::SettledYears(Field::filled(e.grid.spec(), 1e5)));
    let made = People::run(&ctx, &p, &PeopleParams { settled: 1.0, luck: 0.0, ..PeopleParams::default() }).unwrap();
    crate::known::scalar(&made, |p| p.population())
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let area = |c: Cell| e.grid.area_sr(c) * 6371.0 * 6371.0;
        let mut s = Scorecard::default();
        let medieval = full(e, 3.0);
        crate::known::dump("people", medieval.iter().copied());
        for (name, [south, north, west, east], want) in LANDS {
            let land: Vec<Cell> = cells_in(&e.grid, *south..=*north, *west, *east).into_iter().filter(|&c| *e.p.elevation().unwrap().get(c) >= 0.0).collect();
            s.range("people", *name, crate::known::mean(&e.grid, &land, |c| medieval[c as usize]), want.clone(), "/km²").gap_if_listed(name, GAPS);
        }
        for (step, name, want) in EVERYONE {
            let density = full(e, step);
            s.range("people", format!("Everyone, {name}"), e.grid.cells().map(|c| density[c as usize] * area(c) / 1e6).sum(), want, "million").gap_if_listed(name, GAPS);
        }
        s
    })
}

/// Earth's crowded lands feed the many who lived there, its deserts, ice and cold next to none.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-003"))]
fn people_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_people");
}

/// The lands the model feeds too many or too few on; asserts them all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-003"))]
fn people_known_gaps() {
    scorecard().assert_gaps();
}
