//! Known cases, soils: `earth_deposits`' Earth, its climate and rivers the model's, and the
//! share of a land under the soil it is known for (the FAO's and ISRIC's soil maps).
//!
//! `cargo test --release --test known_cases earth_soils:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::{Scorecard, cells_in};
use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::{Soil, soil};
use geoforge_core::grid::Cell;
use std::ops::RangeInclusive;
use std::sync::OnceLock;

/// A land as a box (south, north, west, east), and the share of it that a soil should cover.
type Land = (&'static str, [f64; 4], Soil, RangeInclusive<f64>);

const LANDS: &[Land] = &[
    ("The Nile delta: river silt", [30.2, 31.4, 30.2, 32.2], Soil::Fluvisol, 0.4..=1.0),
    ("The lower Ganges and Brahmaputra: river silt", [22.5, 25.5, 88.0, 91.0], Soil::Fluvisol, 0.4..=1.0),
    ("Lower Mesopotamia: river silt", [30.5, 33.0, 44.5, 47.5], Soil::Fluvisol, 0.3..=1.0),
    ("The Deccan: soils of a dry season", [14.0, 20.0, 75.0, 79.0], Soil::Lixisol, 0.5..=1.0),
    ("The Congo basin: leached soils", [-3.0, 3.0, 17.0, 26.0], Soil::Ferralsol, 0.4..=1.0),
    ("The Ukrainian steppe: black soils", [47.0, 49.0, 32.0, 38.0], Soil::Chernozem, 0.5..=1.0),
    ("The Sahara: desert soils", [20.0, 26.0, 0.0, 20.0], Soil::Aridisol, 0.7..=1.0),
    ("The Amazon: river silt", [-7.0, -2.0, -70.0, -58.0], Soil::Fluvisol, 0.05..=0.3),
    ("The Alps: thin mountain soil", [45.5, 47.5, 6.5, 12.0], Soil::Leptosol, 0.4..=0.9),
    ("The Ganges plain: thin mountain soil", [25.0, 27.0, 80.0, 86.0], Soil::Leptosol, 0.0..=0.1),
    ("Western Siberia: peat", [57.0, 64.0, 66.0, 86.0], Soil::Histosol, 0.4..=0.9),
    ("The Hudson Bay lowlands: peat", [51.0, 56.0, -92.0, -80.0], Soil::Histosol, 0.6..=1.0),
    ("Southern Borneo: peat", [-3.0, -1.3, 111.0, 115.0], Soil::Histosol, 0.2..=0.7),
    ("Karelia and Finland: peat", [61.0, 66.0, 24.0, 35.0], Soil::Histosol, 0.15..=0.5),
    ("The middle Congo: peat", [-2.0, 2.0, 16.5, 18.5], Soil::Histosol, 0.3..=0.9),
    ("The Amazon: peat", [-7.0, -1.0, -68.0, -52.0], Soil::Histosol, 0.0..=0.15),
    ("Germany: peat", [49.0, 54.0, 8.0, 14.0], Soil::Histosol, 0.0..=0.15),
    ("All land but Antarctica: peat", [-60.0, 84.0, -180.0, 180.0], Soil::Histosol, 0.02..=0.045),
    ("The Philippines: bare rock", [6.0, 18.5, 120.0, 126.5], Soil::BareRockAndIce, 0.0..=0.1),
];

const GAPS: &[(&str, &str)] = &[
    ("Lower Mesopotamia: river silt", "the modelled Tigris and Euphrates carry too little water to lay a plain (half of it silt on the observed climate)"),
    ("The Deccan: soils of a dry season", "the modelled Deccan is cooler than 18 °C in its coldest month (0.89 on the observed climate)"),
    ("The Congo basin: leached soils", "the modelled Congo has a dry season (0.49 on the observed climate)"),
    ("Karelia and Finland: peat", "a third of it is bog, in patches between low hills that seldom fill most of a cell"),
    ("The middle Congo: peat", "its swamps lie 300 m up, and are too dry in the model (peat needs the sea's level in the tropics here)"),
    ("The Ukrainian steppe: black soils", "the steppe is given forest, on the observed climate too (720 mm of rain there, stations have 500)"),
];

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let g = Ground::read(&e.p, &e.grid, &e.body).unwrap();
        let mut s = Scorecard::default();
        for (name, [south, north, west, east], want, share) in LANDS {
            let land: Vec<Cell> = cells_in(&e.grid, *south..=*north, *west, *east).into_iter().filter(|&c| !g.sea[c as usize]).collect();
            let here = |k: Soil| crate::known::mean(&e.grid, &land, |c| f64::from(u8::from(soil(&g, c as usize) == Some(k))));
            println!("{name}: {}", Soil::ALL.into_iter().filter(|&k| here(k) >= 0.05).map(|k| format!("{} {:.0}%", k.code(), 100.0 * here(k))).collect::<Vec<_>>().join(", "));
            s.range("soils", *name, here(*want), share.clone(), "").gap_if_listed(name, GAPS);
        }
        s
    })
}

/// River plains are silt, the tropics' soils go by their dry season, and islands are not
/// bare rock for the depth of the sea beside them.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-VIEWS-RESOURCES-004"))]
#[cfg_attr(any(), bloomery("ANALYSIS-VIEWS-RESOURCES-005"))]
#[cfg_attr(any(), bloomery("ANALYSIS-VIEWS-RESOURCES-006"))]
fn soils_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_soils");
}

/// The lands whose soil the model does not give; asserts them all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("ANALYSIS-VIEWS-RESOURCES-004"))]
fn soils_known_gaps() {
    scorecard().assert_gaps();
}
