//! Known cases, herders: whether Earth's climate sends its herding peoples the way they went, on `earth_deposits`'
//! Earth.

use crate::earth_deposits::earth;
use crate::known::Scorecard;
use geoforge_analysis::ground::Ground;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_people::herds::grazing;

/// Peoples who kept to a summer and a winter pasture, and about where each was: latitude and longitude of
/// winter's (the dry season's in the tropics), then summer's (the rains').
#[rustfmt::skip]
const PEOPLES: &[(&str, [f64; 2], [f64; 2])] = &[
    ("Bakhtiari", [32.0, 49.0], [32.5, 50.3]),
    ("Qashqai", [28.8, 52.6], [30.8, 51.6]),
    ("Kazakhs", [44.0, 68.0], [49.5, 68.0]),
    ("Yoruk of the Taurus", [36.9, 31.0], [37.6, 32.0]),
    ("The Mesta of Leon", [39.0, -6.0], [42.8, -5.5]),
    ("Provence and the Alps", [43.5, 4.9], [44.7, 6.5]),
    ("Sarakatsani", [39.5, 22.4], [40.0, 21.0]),
    ("Abruzzo and Apulia", [41.5, 15.5], [42.0, 13.8]),
    ("Tusheti", [41.5, 46.0], [42.4, 45.6]),
    ("Fulani of the Niger's inland delta", [14.5, -4.0], [16.5, -5.0]),
    ("Fulani of Nigeria", [8.5, 7.5], [12.5, 8.0]),
    ("Rwala", [30.5, 40.0], [33.5, 36.8]),
    ("Kyrgyz", [42.8, 75.0], [42.2, 74.5]),
    ("Gaddi", [31.8, 76.0], [32.6, 77.0]),
    ("Navajo", [36.5, -109.5], [36.2, -109.0]),
    ("Nuer", [8.3, 30.5], [8.0, 32.0]),
    ("Sami", [68.5, 23.0], [69.5, 19.5]),
];

const GAPS: &[(&str, &str)] = &[
    ("Fulani of the Niger's inland delta", "no river floods its plain and leaves it green for the dry season: winter's grazing leans 0.1 the wrong way"),
    ("Nuer", "the same of the Nile's swamps"),
    ("Sami", "the modelled climate lays snow on the coast they summer on all year: nothing grows there"),
];

fn scorecard() -> Scorecard {
    let e = earth();
    let ground = Ground::read(&e.p, &e.grid, &e.body).unwrap();
    let warm_share = e.p.precipitation_warm_share().unwrap();
    // How much better summer's grazing is than winter's on the land within a cell or so.
    let leans = |[lat, lon]: [f64; 2]| {
        let about = (-1..=1).flat_map(|y| (-1..=1).map(move |x| (y, x))).map(|(y, x)| e.grid.locate(UnitVec3::from_lat_lon(lat + 0.5 * f64::from(y), lon + 0.5 * f64::from(x))) as usize);
        let land: Vec<f64> = about.filter(|&c| !ground.sea[c]).map(|c| grazing(&ground, c, f64::from(warm_share.values[c]))).map(|[summer, winter]| summer - winter).collect();
        land.iter().sum::<f64>() / land.len() as f64
    };
    let mut s = Scorecard::default();
    for &(name, winter, summer) in PEOPLES {
        let (w, h) = (leans(winter), leans(summer));
        println!("{name:<36} winter's {w:+.2} summer's {h:+.2}");
        s.one_of("herders", name.to_string(), if h > w { "their way" } else { "the other way" }, &["their way"]).gap_if_listed(name, GAPS);
    }
    s
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-HERDS-003"))]
fn earths_herders_go_their_way() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_herders");
}
