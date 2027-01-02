//! Known cases, ancestry: how much of the descent of Earth's farmers is of the peoples they found as
//! they spread, against what has been read from people's genes.
//!
//! Farmers' share round the Mediterranean and in the Baltic: Lazaridis and others 2014. Jomon share in
//! Japan: Cooke and others 2021. Khoe-San share by people in southern Africa: Sengupta and others 2021.
//! South Asian hunters' share in southern India: no less than Narasimhan and others 2019 allow.
//! `JOIN_KM` was tuned to the first four, so they do not test it; the others were not looked at.
//!
//! `cargo test --release --test known_cases earth_ancestry:: -- --nocapture` prints the scorecard.

use crate::earth_cultures::peoples;
use crate::earth_deposits::earth;
use crate::known::{Scorecard, at};
use std::ops::RangeInclusive;

/// A place, the forebears asked about, and the share of descent that is theirs.
type Case = (&'static str, &'static str, [f64; 2], &'static [&'static str], RangeInclusive<f64>);

const HUNTERS: &[&str] = &["First Africans", "First Siberians", "First Americans", "First Australians"];
const CASES: &[Case] = &[
    ("sardinia", "Sardinia: first farmers (some 90%)", [40.0, 9.0], &["Fertile Crescent"], 0.8..=1.0),
    ("spain", "Spain: first farmers (some 90% at the most)", [40.0, -4.0], &["Fertile Crescent"], 0.7..=0.95),
    ("japan", "Japan: hunters (15%, ± 4)", [35.5, 138.0], HUNTERS, 0.09..=0.2),
    ("natal", "Natal: hunters (Zulu 14%, ± 5)", [-28.5, 31.0], HUNTERS, 0.07..=0.21),
    ("mozambique", "southern Mozambique: hunters (Tsonga 2%, ± 2)", [-24.0, 34.5], HUNTERS, 0.0..=0.05),
    ("baltic", "the Baltic: first farmers (some 30%)", [55.5, 24.0], &["Fertile Crescent"], 0.2..=0.4),
    ("india", "southern India: hunters (a quarter or more)", [10.5, 76.5], HUNTERS, 0.25..=0.75),
];

const GAPS: &[(&str, &str)] = &[
    ("mozambique", "9%: one culture holds the coast from there to the north, and its mean is told"),
    ("baltic", "farmers never reach it in the model, where herders from Mongolia hold it"),
    ("india", "2%: farming begins in the Deccan itself, among hunters whom the model has few of"),
];

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-013"))]
fn ancestry_known_cases() {
    let cultures = peoples().cultures().unwrap();
    let mut s = Scorecard::default();
    for (id, what, [lat, lon], whom, range) in CASES {
        let row = cultures.row_at(at(&earth().grid, *lat, *lon)).unwrap();
        let share = row.forebears().iter().filter(|d| whom.contains(&d.family.as_str())).map(|d| d.share).fold(0.0, |a, b| a + b);
        s.range("ancestry", *what, share, range.clone(), "").gap_if_listed(id, GAPS);
    }
    println!("{}", s.report());
    s.assert_cases("earth_ancestry");
}
