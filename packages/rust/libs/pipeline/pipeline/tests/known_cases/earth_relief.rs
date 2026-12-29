//! Known cases for the relief map: Earth's real heights at half a degree (ETOPO1's means) go
//! in, and the relief worked out from them is checked against the relief ETOPO1 shows within
//! 20 km at 1.8 km a cell. Between 60°S and 60°N, where no ice sheet lies on the land but
//! Greenland's tip, so the climate is left out.
//!
//! `cargo test --test known_cases earth_relief:: -- --nocapture` prints the scorecard;
//! `cargo test --test known_cases earth_relief:: -- --ignored` asserts the known gaps.

use crate::known::{self, Scorecard, at, lat_lon};
use geoforge_core::grid::{Cell, Grid};
use geoforge_hydrology::relief::{ReliefParams, relief};

/// Places by name, latitude and longitude, all of them told apart by height alone or not at
/// all: plateaus as high as ranges, plains as low as hill country.
#[rustfmt::skip]
const PLACES: &[(&str, f64, f64)] = &[
    ("the Himalaya at Everest", 27.9, 86.9), ("Tibet's interior", 33.5, 88.0), ("the Altiplano", -18.5, -68.0), ("the Andes of Ancash", -9.4, -77.4),
    ("the Alps", 46.5, 9.5), ("the Tarim", 39.0, 83.0), ("Kansas", 38.5, -98.0), ("the Ganges plain", 26.0, 84.0), ("the Amazon lowland", -4.0, -62.0),
    ("the Appalachians", 37.5, -80.5), ("the Deccan", 17.0, 77.0), ("the Yilgarn", -29.0, 121.0), ("the Drakensberg", -29.3, 29.3),
];

const GAPS: &[(&str, &str)] = &[("Tibet's interior", "165 m, observed 598: its ranges stand 30–60 km apart, and half-degree means level them")];

fn scorecard() -> Scorecard {
    let g = known::grid_of(720, 360);
    let heights = known::etopo_fine(&g);
    let model = relief(&g, 6371.0, &heights, true, None, &ReliefParams::default());
    let real = known::relief(&g);
    known::dump("relief", model.iter().map(|&r| f64::from(r)));
    let mut s = Scorecard::default();
    let land: Vec<Cell> = g.cells().filter(|&c| real[c as usize] > 0.0 && heights[c as usize] > 0.0 && lat_lon(&g, c).0.abs() < 60.0).collect();
    let mean = |f: &dyn Fn(usize) -> f64| known::mean(&g, &land, |c| f(c as usize));
    let off = |i: usize| (f64::from(model[i]) / real[i]).ln();

    let (all, told) = (mean(&|i| real[i].ln()), mean(&|i| off(i)));
    s.range("relief", "how far off it is on the whole (1: not at all)", told.exp(), 0.85..=1.18, "");
    let explained = 1.0 - mean(&|i| (off(i) - told).powi(2)) / mean(&|i| (real[i].ln() - all).powi(2));
    s.range("relief", "share of the variance of its logarithm told", explained, 0.6..=1.0, "");
    s.range("relief", "land told within a factor of two", mean(&|i| f64::from(u8::from(off(i).abs() < 2f64.ln()))), 0.667..=1.0, "");
    s.gap("66% of land at half a degree: the heights' spread over 170 km tells the relief within 20 km less well than on finer maps (R² 0.65 here, 0.83 at 20 km a cell)");
    for (name, lat, lon) in PLACES {
        // The middle of the nine cells about the place: a name is not a cell.
        let about = |v: &dyn Fn(usize) -> f64| {
            let mut v: Vec<f64> = (-1..=1).flat_map(|y| (-1..=1).map(move |x| (y, x))).map(|(y, x)| v(at(&g, lat + 0.5 * f64::from(y), lon + 0.5 * f64::from(x)) as usize)).collect();
            v.sort_by(f64::total_cmp);
            v[4]
        };
        let (r, m) = (about(&|i| real[i]), about(&|i| f64::from(model[i])));
        s.range("places", format!("{name} (ETOPO1 {r:.0} m)"), m, 0.4 * r..=2.5 * r, "m").gap_if_listed(name, GAPS);
    }
    s
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-006"))]
fn relief_of_earth_from_its_heights() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_relief");
}

#[test]
#[ignore = "known gaps: run with --ignored"]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-004"))]
fn relief_known_gaps() {
    scorecard().assert_gaps();
}
