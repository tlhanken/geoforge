//! Which countries make up each state, and where its borders settle.
//!
//! A great town's rule reaches further than a small one's, and every town claims what lies within
//! its reach. The strongest claim holds a country, and a claim passes only over countries it holds,
//! so a town that another holds rules nobody. The borders then settle: near them the land goes to
//! whoever comes to it more easily, so they come to rest on the great rivers, along the heights and
//! where one people's land ends.

use crate::StatesParams;
use crate::land::Land;
use crate::search::search;
use geoforge_core::grid::Cell;
use geoforge_core::seed::{Seed, unit};

/// A town of this many people has the reach the parameters tell.
const TOWN: f64 = 50_000.0;
/// The spread of the logarithm of reach between towns alike in all else: a dynasty's luck.
const LUCK: f64 = 0.3;
/// Borders move this far as they settle, km.
const SETTLES_KM: f64 = 100.0;
/// What crossing a river of 1000 m³/s is worth as they do, km of level road.
const MOAT_KM: f64 = 300.0;

/// The town, by place in `land.towns`, that rules each of them.
pub fn rule(land: &Land, p: &StatesParams, seed: Seed) -> Vec<u32> {
    let n = land.towns.len();
    let reach: Vec<f64> = land.towns.iter().map(|t| p.reach_km * (t.row.people.max(1.0) / TOWN).powf(p.reach_by_size) * (LUCK * crate::normal(seed.child(b"reach"), t.key.0)).exp()).collect();
    let furthest = reach.iter().copied().fold(0.0, f64::max);
    let starts = reach.iter().enumerate().map(|(i, r)| (i as u32, i as u32, furthest - r));
    let ruled = search(n, starts, f64::INFINITY, |a, go| {
        for &(b, km) in &land.links[a as usize] {
            let strange = if land.towns[a as usize].culture == land.towns[b as usize].culture { 0.0 } else { p.strangers_km };
            go(b, km + strange);
        }
    });
    ruled.by.iter().enumerate().map(|(i, by)| by.unwrap_or(i as u32)).collect()
}

/// Whose each cell is, by the town that rules it.
pub fn borders(land: &Land, ruler: &[u32], tongues_km: f64) -> Vec<Option<u32>> {
    let drawn: Vec<Option<u32>> = land.country.iter().map(|c| c.map(|c| ruler[c as usize])).collect();
    let held = |c: Cell| drawn[c as usize].is_some();
    let next_to_another = |a: Cell| land.grid.neighbors(a).iter().any(|b| held(b) && drawn[b as usize] != drawn[a as usize]);
    let edge = land.grid.cells().filter(|&c| held(c) && next_to_another(c)).map(|c| (c, 0, 0.0));
    let mut loose: Vec<bool> = search(drawn.len(), edge, SETTLES_KM, |a, go| land.about(a, |b| held(b).then(|| land.km(a, b)), go)).by.iter().map(Option::is_some).collect();
    for &r in ruler {
        loose[land.towns[r as usize].cell as usize] = false;
    }
    let firm = land.grid.cells().filter(|&c| !loose[c as usize]).filter_map(|c| Some((c, drawn[c as usize]?, 0.0)));
    let taken = search(drawn.len(), firm, f64::INFINITY, |a, go| {
        land.about(a, |b| loose[b as usize].then(|| land.between(a, b, MOAT_KM) + if land.cultures.owner_of(a) == land.cultures.owner_of(b) { 0.0 } else { tongues_km }), go)
    });
    taken.by.into_iter().zip(drawn).map(|(t, d)| t.or(d)).collect()
}

/// What kind of rule a state is, by its size, its people's ways and what they can do.
pub fn kind(of: &Realm, seed: Seed) -> &'static str {
    let luck = unit(seed.child(b"rule"));
    match of {
        r if r.technology < 1.5 => "chiefdom",
        r if r.herding && r.towns > 1 => "khanate",
        r if r.towns > 1 && r.cultures >= 3 && r.people >= 1.2e7 => "empire",
        r if r.technology >= 3.5 && luck < 0.5 => "republic",
        r if r.towns == 1 && r.capital >= 10_000.0 => "city-state",
        r if r.towns == 1 => "lordship",
        r if r.port && r.people < 3e6 && luck < 0.4 => "republic",
        r if r.people < 5e5 => "duchy",
        _ => "kingdom",
    }
}

/// What a state is made of.
#[derive(Debug, Clone, Default)]
pub struct Realm {
    pub towns: usize,
    pub people: f64,
    /// The people of its capital.
    pub capital: f64,
    /// Cultures whose towns it holds.
    pub cultures: usize,
    pub technology: f64,
    /// Whether those who rule it live by their herds.
    pub herding: bool,
    /// Whether it is ruled from a harbour.
    pub port: bool,
}
