//! Known cases, cultures: Earth's peoples set out from where its farming and its herding began, and
//! its hunters from where they were (`earth_homelands.csv`), and spread over `earth_deposits`' Earth to the year 1500, checked
//! against when farming came to places all over it (`earth_farmers.csv`) and how many lived there.
//!
//! How people lived at 64 places in 1500 (`earth_livings.csv`) was drawn up from general knowledge of the
//! ethnographic record, not taken from a data set.
//!
//! `cargo test --release --test known_cases earth_cultures:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::{Scorecard, cells_in, csv};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::seed::Seed;
use geoforge_people::homelands::Homeland;
use geoforge_people::{People, PeopleParams};
use geoforge_products::surface::Living;
use geoforge_products::{Generator, Products, RunContext};
use std::sync::OnceLock;

const GAPS: &[(&str, &str)] = &[
    (
        "reached",
        "most Pacific islands are smaller than a half-degree cell, so there are no steps to Fiji, Samoa, Hawaii and New Zealand (31 of 36 on the observed climate at a third of a degree); herders hold Zambia",
    ),
    (
        "told",
        "farmers reach the pampas 3400 years early, Korea and Japan 2200 to 2600, and the Indus 3800 late (0.80 on the observed climate; 0.77 here before South America's farmers began in the lowlands, where the oldest crops are)",
    ),
    ("herding", "7 of 13: the modelled steppe is too wet, so farmers have Mongolia and Kazakhstan; the lower Rift too"),
    ("hunting", "7 of 17: much of Australia, the pampas and Patagonia could be farmed, and were not because farmers never came"),
    ("off", "the same places, and western Europe 2500 years late (1160 on the observed climate)"),
];

/// Earth's peoples in 1500, all their land as full as its past has made it.
pub fn peoples() -> &'static Products {
    static P: OnceLock<Products> = OnceLock::new();
    P.get_or_init(|| {
        let e = earth();
        let number = |s: &str| s.parse::<f64>().unwrap();
        let living = |s: &str| match s {
            "herding" => Living::Herding,
            "hunting" => Living::Hunting,
            _ => Living::Farming,
        };
        let peoples = csv("earth_homelands.csv")
            .iter()
            .map(|r| Homeland {
                kind: None,
                name: Some(r[0].clone()),
                lat: number(&r[1]),
                lon: number(&r[2]),
                years: number(&r[3]),
                technology: Some(number(&r[4])),
                living: living(&r[5]),
                namer: Some(r[6].clone()),
            })
            .collect();
        let ctx = RunContext { root_seed: Seed(1), body: &e.body, grid: &e.grid };
        People::run(&ctx, &e.p, &PeopleParams { peoples, luck: 0.0, ..PeopleParams::default() }).unwrap()
    })
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let number = |s: &str| s.parse::<f64>().unwrap();
        let made = peoples();
        let people = crate::known::scalar(made, |p| p.population());
        // Hunters were there before any farmer.
        let (cultures, settled) = (made.cultures().unwrap(), crate::known::scalar(made, |p| p.settled_years()));
        let farmed = |c: usize| cultures.row_at(c as Cell).is_some_and(|r| r.living == Living::Farming);
        let years: Vec<f64> = settled.iter().enumerate().map(|(c, &y)| if farmed(c) { y } else { 0.0 }).collect();
        let mut s = Scorecard::default();

        // The first to come within a degree or so of each place.
        let came: Vec<(String, f64, f64)> = csv("earth_farmers.csv")
            .into_iter()
            .map(|r| {
                let (lat, lon) = (number(&r[1]), number(&r[2]));
                let first = cells_in(&e.grid, lat - 1.2..=lat + 1.2, lon - 1.2, lon + 1.2).into_iter().map(|c| years[c as usize]).fold(0.0, f64::max);
                (r[0].clone(), number(&r[3]), first)
            })
            .collect();
        for (place, real, model) in &came {
            println!("{place:22} farmers came {real:6.0} years before 1500; the model's {model:6.0}");
        }
        let reached: Vec<(f64, f64)> = came.iter().filter(|c| c.2 > 0.0).map(|c| (c.1, c.2)).collect();
        let mut off: Vec<f64> = reached.iter().map(|(real, model)| (model - real).abs()).collect();
        off.sort_by(f64::total_cmp);
        let bias = reached.iter().map(|(real, model)| model - real).sum::<f64>() / reached.len() as f64;
        s.range("cultures", "places farmers reached, of 36", reached.len() as f64, 32.0..=36.0, "").gap_if_listed("reached", GAPS);
        s.range("cultures", "how well told apart, early from late (correlation)", correlation(&reached), 0.75..=1.0, "").gap_if_listed("told", GAPS);
        s.range("cultures", "how far off, for half of them", off[off.len() / 2], 0.0..=1200.0, "years").gap_if_listed("off", GAPS);
        s.range("cultures", "too early on the whole (too late, below 0)", bias, -750.0..=750.0, "years");

        // Who farmed, herded and hunted where.
        let lives = |r: &[String]| cultures.row_at(crate::known::at(&e.grid, number(&r[1]), number(&r[2]))).map(|r| r.living);
        for (called, living, least) in [("farming", Living::Farming, 25.0), ("herding", Living::Herding, 8.0), ("hunting", Living::Hunting, 10.0)] {
            let places: Vec<Vec<String>> = csv("earth_livings.csv").into_iter().filter(|r| r[3] == called).collect();
            let (right, wrong): (Vec<_>, Vec<_>) = places.iter().partition(|r| lives(r) == Some(living));
            println!("{called} in 1500, not in the model: {}", wrong.iter().map(|r| r[0].as_str()).collect::<Vec<_>>().join(", "));
            s.range("cultures", format!("places of {called} in 1500 that are, of {}", places.len()), right.len() as f64, least..=places.len() as f64, "").gap_if_listed(called, GAPS);
        }

        let million = |cells: &[Cell]| cells.iter().map(|&c| people[c as usize] * e.grid.area_sr(c) * 6371.0f64.powi(2) / 1e6).sum::<f64>();
        let all: Vec<Cell> = e.grid.cells().collect();
        let americas = cells_in(&e.grid, -56.0..=72.0, -170.0, -34.0);
        s.range("cultures", "people alive in 1500 (some 460 million)", million(&all), 300.0..=700.0, "million");
        s.range("cultures", "in the Americas (40 to 60 million)", million(&americas), 20.0..=100.0, "million");
        s
    })
}

fn correlation(pairs: &[(f64, f64)]) -> f64 {
    let n = pairs.len() as f64;
    let (ma, mb) = (pairs.iter().map(|p| p.0).sum::<f64>() / n, pairs.iter().map(|p| p.1).sum::<f64>() / n);
    let sum = |f: &dyn Fn(f64, f64) -> f64| pairs.iter().map(|&(a, b)| f(a - ma, b - mb)).sum::<f64>();
    sum(&|a, b| a * b) / (sum(&|a, _| a * a) * sum(&|_, b| b * b)).sqrt()
}

/// Farming's peoples, given where and when they began, come to places all over Earth about
/// when they did, and hold about as many people in 1500.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-007"))]
fn cultures_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_cultures");
}

/// What the spread does not yet show; asserts it all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-007"))]
fn cultures_known_gaps() {
    scorecard().assert_gaps();
}
