//! Known cases, ways of life: whether the rule that tells a people's way from its land tells those of Earth's peoples
//! of about 1500 (`earth_ways.csv`), on `earth_deposits`' Earth, given how each lived.
//!
//! The list was drawn up from general knowledge. The rule's limits were set by eye on the places marked `set`; those
//! marked `aside` were written down afterwards, and the rule was not changed to suit them.
//!
//! `cargo test --release --test known_cases earth_ways:: -- --nocapture` prints them all.

use crate::earth_cultures::peoples;
use crate::earth_deposits::earth;
use crate::known::{Scorecard, at, csv};
use geoforge_analysis::ground::Ground;
use geoforge_core::grid::cells_within;
use geoforge_folk::ways::Lands;
use geoforge_products::ProductData;
use geoforge_products::surface::Living;

/// A people's land is taken to lie this near its place.
const LAND_KM: f64 = 250.0;

const GAPS: &[(&str, &str)] = &[
    ("set", "62 of 80: rivers and rain the model has wrong (Mesopotamia, the Ganges, the Punjab, the inner Niger, the Congo) hide five; steep coasts are all told as mariners'"),
    ("aside", "28 of 42, and of its farmers 11 of 22: the steep coasts again (Montenegro, Kabylia, Yemen), and hot woods where many live (the Xingu)"),
];

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FOLK-WAYS-004"))]
fn earths_peoples_live_their_way() {
    let e = earth();
    let ground = Ground::read(&e.p, &e.grid, &e.body).unwrap();
    let mut p = e.p.clone();
    p.insert(ProductData::Population(peoples().population().unwrap().clone()));
    let lands = Lands::of(&p, &ground).unwrap();
    let mut s = Scorecard::default();
    for list in ["set", "aside"] {
        let mut right = Vec::new();
        for r in csv("earth_ways.csv").iter().filter(|r| r[5] == list) {
            let living = match r[3].as_str() {
                "herding" => Living::Herding,
                "hunting" => Living::Hunting,
                _ => Living::Farming,
            };
            let place = at(&e.grid, r[1].parse().unwrap(), r[2].parse().unwrap());
            let land = lands.mean(cells_within(&e.grid, &[place], LAND_KM / ground.radius_km, |_| true).into_iter());
            let told = land.way(living).info().0;
            println!("{:<30} {:<18} told as {told}", r[0], r[4]);
            right.push(told == r[4]);
        }
        let share = right.iter().filter(|r| **r).count() as f64 / right.len() as f64;
        s.range("ways", format!("peoples told as they lived, of {} {list}", right.len()), share, 0.8..=1.0, "").gap_if_listed(list, GAPS);
    }
    println!("{}", s.report());
    s.assert_cases("earth_ways");
}
