//! Homelands: where peoples begin, and how long ago.

use crate::spread::{Land, Start};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Cell;
use geoforge_core::seed::{Seed, unit};
use serde::{Deserialize, Serialize};

/// A people's beginning, set by hand.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Homeland {
    /// What its first culture is called; drawn if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    pub lat: f64,
    pub lon: f64,
    /// Years ago.
    pub years: f64,
    /// What it can do today, 1 to 6; the world's if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub technology: Option<f64>,
}

/// Homelands drawn lie at least this far apart, km, while there is land for it.
const APART_KM: f64 = 3000.0;
/// Places tried, all over the world alike.
const SITES: u64 = 4000;
/// The youngest people drawn is this share of the oldest's age: maize, rice and wheat were all
/// first sown within some 5000 years of each other.
const YOUNGEST: f64 = 0.5;

/// The start of a homeland set by hand: its place, or the nearest land within 500 km.
#[must_use]
pub fn placed(land: &Land<'_>, h: &Homeland, technology: f64) -> Option<Start> {
    let at = UnitVec3::from_lat_lon(h.lat, h.lon);
    let near = geoforge_core::grid::cells_within(land.grid, &[land.grid.locate(at)], 500.0 / land.radius_km, |_| true);
    let cell = near.into_iter().filter(|&c| !land.sea[c as usize]).min_by(|&a, &b| at.angle_to(land.grid.center(a)).total_cmp(&at.angle_to(land.grid.center(b))))?;
    Some(Start { cell, years: h.years.max(1.0), technology: h.technology.unwrap_or(technology) })
}

/// `count` homelands drawn on ground that feeds people well, apart from each other; the first
/// is the oldest, `years` ago.
#[must_use]
pub fn drawn(land: &Land<'_>, count: usize, years: f64, technology: f64, seed: Seed) -> Vec<Start> {
    // Drawn as Efraimidis and Spirakis do, by u^(1/weight): the most first, each by its worth.
    let mut ranked: Vec<(f64, Cell)> = (0..SITES)
        .filter_map(|i| {
            let u = |label: &[u8]| unit(seed.child_u64(label, i));
            let cell = land.grid.locate(UnitVec3::from_lat_lon((2.0 * u(b"lat") - 1.0).asin().to_degrees(), 360.0 * u(b"lon") - 180.0));
            let feeds = if land.sea[cell as usize] { 0.0 } else { f64::from(land.feeds[1][cell as usize]) };
            (feeds > 0.0).then(|| (-u(b"homeland").max(1e-300).ln() / feeds.powi(2), cell))
        })
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out: Vec<Start> = Vec::new();
    let mut apart = APART_KM / land.radius_km;
    while out.len() < count.min(ranked.len()) && apart > 1e-4 {
        let clear = |c: Cell| out.iter().all(|s| land.grid.center(s.cell).angle_to(land.grid.center(c)) > apart);
        match ranked.iter().find(|&&(_, c)| clear(c)) {
            Some(&(_, cell)) => {
                let age = if out.is_empty() { 1.0 } else { YOUNGEST + (1.0 - YOUNGEST) * unit(seed.child_u64(b"age", out.len() as u64)) };
                out.push(Start { cell, years: years * age, technology });
            }
            None => apart *= 0.7,
        }
    }
    out
}
