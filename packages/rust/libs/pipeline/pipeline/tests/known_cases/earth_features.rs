//! Known cases, names: how many of Earth's well-known seas, lands, mountains, gulfs, deserts,
//! plains and forests are told apart on
//! its own map, each looked for at a place in it.
//!
//! `cargo test --release --test known_cases earth_features:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::earth_towns::peopled;
use crate::known::{Scorecard, at};
use geoforge_core::grid::cells_within;
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_features::{Features, FeaturesParams};
use geoforge_products::surface::{Feature, FeatureKind};
use geoforge_products::{Generator, RunContext};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// A range may lie this far from where it is looked for, radians.
const OFF: f64 = 0.03;

type Known = (&'static str, f64, f64);
/// What is looked for, among which kinds, how many should stand alone and the most there should be.
type Looked = (&'static str, &'static [Known], &'static [FeatureKind], f64, f64);

const SEAS: [Known; 31] = [
    ("North Atlantic", 30.0, -45.0),
    ("South Atlantic", -25.0, -15.0),
    ("North Pacific", 10.0, -150.0),
    ("South Pacific", -30.0, -120.0),
    ("Indian Ocean", -20.0, 80.0),
    ("Arctic Ocean", 85.0, 0.0),
    ("Mediterranean", 34.0, 20.0),
    ("Black Sea", 43.0, 34.0),
    ("Baltic", 58.0, 20.0),
    ("North Sea", 56.0, 3.0),
    ("Red Sea", 20.0, 38.5),
    ("Persian Gulf", 27.0, 51.0),
    ("Arabian Sea", 15.0, 63.0),
    ("Bay of Bengal", 14.0, 88.0),
    ("Caribbean", 15.0, -73.0),
    ("Gulf of Mexico", 25.0, -90.0),
    ("Hudson Bay", 60.0, -86.0),
    ("Sea of Japan", 40.0, 135.0),
    ("Okhotsk", 53.0, 150.0),
    ("Bering Sea", 58.0, -177.0),
    ("South China Sea", 14.0, 115.0),
    ("East China Sea", 30.0, 125.0),
    ("Tasman Sea", -38.0, 160.0),
    ("Baffin Bay", 73.0, -67.0),
    ("Labrador Sea", 57.0, -52.0),
    ("Norwegian Sea", 68.0, 2.0),
    ("Caspian", 42.0, 50.5),
    ("Barents Sea", 74.0, 37.0),
    ("Celebes Sea", 3.0, 122.0),
    ("Banda Sea", -5.5, 127.0),
    ("Philippine Sea", 18.0, 132.0),
];
const LANDS: [Known; 15] = [
    ("Europe", 50.0, 15.0),
    ("Asia", 45.0, 95.0),
    ("Africa", 5.0, 22.0),
    ("North America", 45.0, -100.0),
    ("South America", -10.0, -58.0),
    ("Australia", -25.0, 135.0),
    ("Antarctica", -85.0, 90.0),
    ("Greenland", 72.0, -40.0),
    ("India", 22.0, 79.0),
    ("Arabia", 23.0, 46.0),
    ("Borneo", 1.0, 114.0),
    ("New Guinea", -5.5, 142.0),
    ("Madagascar", -19.0, 46.5),
    ("Britain", 52.5, -1.5),
    ("Japan", 36.0, 138.0),
];
const RANGES: [Known; 30] = [
    ("Himalaya", 29.0, 84.0),
    ("Karakoram", 36.0, 75.0),
    ("Tian Shan", 42.5, 80.0),
    ("Altai", 49.0, 88.0),
    ("Kunlun", 36.0, 82.0),
    ("Alps", 46.5, 10.0),
    ("Pyrenees", 42.7, 0.8),
    ("Carpathians", 45.6, 24.5),
    ("Caucasus", 42.8, 44.0),
    ("Zagros", 32.0, 50.0),
    ("Urals", 61.0, 59.5),
    ("Atlas", 32.0, -5.0),
    ("Ethiopia", 9.5, 39.0),
    ("Drakensberg", -29.3, 29.3),
    ("Northern Andes", 4.0, -75.0),
    ("Central Andes", -13.0, -73.0),
    ("Southern Andes", -34.0, -70.0),
    ("Rockies", 39.5, -106.5),
    ("Sierra Nevada", 37.5, -119.0),
    ("Coast Mountains", 52.0, -126.0),
    ("Alaska Range", 63.0, -151.0),
    ("Appalachians", 36.0, -82.5),
    ("Sierra Madre", 25.0, -106.0),
    ("Scandes", 62.0, 8.0),
    ("Great Dividing Range", -36.5, 148.0),
    ("Southern Alps", -43.5, 170.5),
    ("Verkhoyansk", 65.0, 129.0),
    ("New Guinea's", -5.0, 142.0),
    ("Japan's", 36.2, 137.7),
    ("Western Ghats", 10.2, 77.0),
];
const GULFS: [Known; 11] = [
    ("Bay of Bengal", 17.0, 89.0),
    ("Gulf of Alaska", 58.5, -146.0),
    ("Biscay", 45.0, -4.0),
    ("Carpentaria", -14.0, 139.0),
    ("Gulf of California", 27.0, -111.0),
    ("Gulf of Aden", 12.3, 47.0),
    ("St Lawrence", 48.0, -62.0),
    ("Great Australian Bight", -33.5, 131.0),
    ("Gulf of Guinea", 3.0, 7.0),
    ("Gulf of Tonkin", 20.0, 108.0),
    ("Anadyr", 64.0, -178.0),
];
const DESERTS: [Known; 19] = [
    ("Sahara", 23.0, 10.0),
    ("Arabian", 20.0, 50.0),
    ("Syrian", 33.0, 39.0),
    ("Gobi", 43.0, 105.0),
    ("Taklamakan", 39.0, 82.0),
    ("Karakum", 40.0, 60.0),
    ("Iranian", 34.0, 55.0),
    ("Thar", 27.0, 71.0),
    ("Kalahari", -24.0, 21.0),
    ("Namib", -23.0, 15.0),
    ("Great Victoria", -29.0, 128.0),
    ("Great Sandy", -21.0, 124.0),
    ("Simpson", -25.0, 137.0),
    ("Atacama", -23.0, -69.0),
    ("Patagonian", -45.0, -69.0),
    ("Sonoran", 32.0, -113.0),
    ("Great Basin", 40.0, -117.0),
    ("Chihuahuan", 28.0, -104.0),
    ("Ogaden", 6.0, 46.0),
];
const PLAINS: [Known; 13] = [
    ("Great Plains", 42.0, -101.0),
    ("North European", 52.5, 18.0),
    ("East European", 52.0, 38.0),
    ("Kazakh steppe", 53.0, 67.0),
    ("Pampas", -35.0, -62.0),
    ("Llanos", 7.0, -69.0),
    ("North China", 36.0, 116.0),
    ("Ganges", 26.0, 82.0),
    ("Hungarian", 47.0, 20.0),
    ("Sahel", 13.0, 5.0),
    ("Mississippi", 33.0, -90.5),
    ("Mesopotamia", 32.0, 46.0),
    ("Manchurian", 45.0, 125.0),
];
const FORESTS: [Known; 12] = [
    ("Amazon", -4.0, -63.0),
    ("Congo", 0.0, 22.0),
    ("West Siberian taiga", 60.0, 75.0),
    ("East Siberian taiga", 62.0, 110.0),
    ("Canadian taiga", 52.0, -88.0),
    ("North Russian", 61.0, 45.0),
    ("Swedish", 63.0, 16.0),
    ("Borneo", 1.0, 114.0),
    ("New Guinea", -6.0, 142.0),
    ("Pacific Northwest", 47.0, -122.0),
    ("Upper Guinea", 6.0, -7.0),
    ("Indochina", 15.0, 107.0),
];

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let ctx = RunContext { root_seed: Seed(1), body: &e.body, grid: &e.grid };
        let made = Features::run(&ctx, peopled(), &FeaturesParams::default()).unwrap();
        let all: Vec<(Key, &Feature)> = made.features().unwrap().iter().collect();
        let mut s = Scorecard::default();
        use FeatureKind as K;
        let lists: [Looked; 7] = [
            ("seas", &SEAS, &[K::Ocean, K::Sea, K::Lake], 17.0, 80.0),
            ("lands", &LANDS, &[K::Continent, K::Island], 10.0, 200.0),
            ("ranges", &RANGES, &[K::Mountains], 20.0, 150.0),
            ("gulfs", &GULFS, &[K::Gulf], 7.0, 50.0),
            ("deserts", &DESERTS, &[K::Desert], 3.0, 40.0),
            ("plains", &PLAINS, &[K::Plains], 6.0, 40.0),
            ("forests", &FORESTS, &[K::Forest], 8.0, 50.0),
        ];
        for (what, known, kinds, alone, most) in lists {
            let mut found: BTreeMap<Option<Key>, Vec<&str>> = BTreeMap::new();
            for &(name, lat, lon) in known {
                let here = at(&e.grid, lat, lon);
                let on = |c| all.iter().find(|(_, f)| kinds.contains(&f.kind) && f.covers(c)).map(|f| f.0);
                let key = on(here).or_else(|| cells_within(&e.grid, &[here], OFF, |_| true).into_iter().find_map(on));
                found.entry(key).or_default().push(name);
            }
            for (key, names) in found.iter().filter(|(k, v)| k.is_none() || v.len() > 1) {
                println!("{what} {}: {}", if key.is_some() { "in one" } else { "not found" }, names.join(", "));
            }
            let own = found.iter().filter(|(k, v)| k.is_some() && v.len() == 1).count();
            s.range("names", format!("Of {} {what}, on their own", known.len()), own as f64, alone..=known.len() as f64, "");
            let count = all.iter().filter(|(_, f)| kinds.contains(&f.kind) && f.kind != K::Lake).count();
            s.range("names", format!("Named {what}"), count as f64, 0.5 * known.len() as f64..=most, "");
        }
        s
    })
}

/// Most of the seas, lands and ranges a schoolbook names stand alone, and not many more do; so do
/// most gulfs, plains and forests, and the deserts the climate has.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-FEATURES-PARTS-004"))]
fn features_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_features");
}
