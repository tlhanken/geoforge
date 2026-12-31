//! What people believe.
//!
//! Every family of cultures has its old ways. In lands of cities, now and then, a teacher's faith
//! wins over other peoples: it goes from town to town along the ways between them, more slowly
//! where another tongue is spoken, and a country takes up the one that comes to it first. What a
//! state's capital believes comes easier to its other towns.

use crate::land::Land;
use crate::search::search;
use geoforge_core::seed::Seed;

/// One faith that spreads to this many people able to build cities: some four of the world's 450
/// million of 1500.
const PEOPLE_A_FAITH: f64 = 1.1e8;
/// What people can do where such faiths begin and take hold.
const CITIES: f32 = 1.75;
/// How far one spreads, km of level road, and the spread of the logarithm of that and of how likely
/// places alike in all else are to begin one.
const SPREADS_KM: f64 = 4500.0;
const LUCK: f64 = 0.4;
/// How much further a town of another family of cultures is, and one of another state, km.
const STRANGERS_KM: f64 = 400.0;
const FOREIGN_KM: f64 = 150.0;
/// Founders are at least this far apart, km.
const APART_KM: f64 = 2500.0;

/// The towns where faiths that spread began, the first of them the furthest reaching.
pub fn founders(land: &Land, ruler: &[u32], seed: Seed) -> Vec<u32> {
    let able: Vec<usize> = (0..land.towns.len()).filter(|&i| land.technology[land.towns[i].cell as usize] >= CITIES).collect();
    let people: f64 = able.iter().map(|&i| land.towns[i].folk).sum();
    // A great state's favour carries a faith: Ashoka's, Rome's, the caliphs'.
    let mut subjects = vec![0.0f64; land.towns.len()];
    for (t, &r) in land.towns.iter().zip(ruler) {
        subjects[r as usize] += t.folk;
    }
    let mut ranked: Vec<(f64, usize)> = able.iter().map(|&i| (subjects[ruler[i] as usize].max(1.0).ln() + LUCK * crate::normal(seed.child(b"founder"), land.towns[i].key.0), i)).collect();
    ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<u32> = Vec::new();
    for (_, i) in ranked {
        if out.len() as f64 >= (people / PEOPLE_A_FAITH).round() {
            break;
        }
        if out.iter().all(|&o| land.km(land.towns[o as usize].cell, land.towns[i].cell) >= APART_KM) {
            out.push(i as u32);
        }
    }
    out
}

/// The founder whose faith each town holds; `None` where people keep to the old ways.
pub fn spread(land: &Land, founders: &[u32], ruler: &[u32], seed: Seed) -> Vec<Option<u32>> {
    let reach = |i: u32| SPREADS_KM * (LUCK * crate::normal(seed.child(b"spreads"), land.towns[i as usize].key.0)).exp();
    let furthest = founders.iter().map(|&i| reach(i)).fold(0.0, f64::max);
    let family: Vec<Option<&str>> = land.towns.iter().map(|t| land.family(t.culture)).collect();
    search(land.towns.len(), founders.iter().map(|&i| (i, i, furthest - reach(i))), furthest, |a, go| {
        for &(b, km) in &land.links[a as usize] {
            let (i, j) = (a as usize, b as usize);
            let strange = if family[i] == family[j] { 0.0 } else { STRANGERS_KM };
            let foreign = if ruler[i] == ruler[j] { 0.0 } else { FOREIGN_KM };
            if land.technology[land.towns[j].cell as usize] >= CITIES {
                go(b, km + strange + foreign);
            }
        }
    })
    .by
}
