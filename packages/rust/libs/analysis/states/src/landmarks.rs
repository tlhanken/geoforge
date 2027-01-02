//! Forts where the roads cross the borders, and the holy places of every faith.

use crate::land::Land;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::Table;
use geoforge_products::Products;
use geoforge_products::surface::{Pass, Road};
use std::collections::{BTreeMap, BTreeSet};

/// No fort stands nearer another than two days' march, km.
const FORTS_KM: f64 = 60.0;
/// A pass with no road is worth as much as a road with this share of the busiest one's trade: a middling one.
const TRACK: f64 = 0.05;
/// A state keeps up a fort on its borders for so many people.
const KEEPS_A_FORT: f64 = 5e5;
/// Ground this steep is twice as well worth holding as the plain, m of relief.
const STEEP_M: f64 = 300.0;
/// One great holy place to this many people. Christian western Europe has over 6000 shrines that
/// still draw pilgrims (Nolan and Nolan 1989); these are the greatest one in a hundred or so.
const PILGRIMS: f64 = 1e6;
/// Holy places of one faith are this far apart, km.
const HOLY_KM: f64 = 80.0;
/// Heights that rise this far above the land about them are holy, m.
const MOUNTAIN_M: f32 = 400.0;
/// The spread of the logarithm of how holy places alike in all else are.
const LUCK: f64 = 0.7;

/// Where a landmark may stand.
#[derive(Debug, Clone)]
pub struct Site {
    pub at: UnitVec3,
    pub cell: Cell,
    pub stands: &'static str,
    /// Whose it is: a state's, or a faith's.
    pub whose: Key,
    pub worth: f64,
}

/// Take the worthiest sites, `most` of each owner's, none within `apart_km` of another of its own.
fn chosen(land: &Land, mut sites: Vec<Site>, apart_km: f64, most: impl Fn(Key) -> usize) -> Vec<Site> {
    sites.sort_by(|a, b| b.worth.total_cmp(&a.worth).then(a.cell.cmp(&b.cell)));
    let mut out: BTreeMap<Key, Vec<Site>> = BTreeMap::new();
    for s in sites {
        let own = out.entry(s.whose).or_default();
        if own.len() < most(s.whose) && own.iter().all(|o| o.at.angle_to(s.at) * land.radius_km >= apart_km) {
            own.push(s);
        }
    }
    out.into_values().flatten().collect()
}

/// Where a road or a pass leads from one state into another, the last ground on each side: the busier the
/// road and the steeper the ground, the better worth holding. An army comes over a pass where no road does.
pub fn forts(land: &Land, roads: &Table<Road>, passes: Option<&Table<Pass>>, states: &impl Fn(Cell) -> Option<Key>) -> Vec<Site> {
    let mut sites = Vec::new();
    for road in roads.rows.values().filter(|r| r.by != "sea") {
        let mut last: Option<(Cell, Key)> = None;
        for cell in along(land, &road.path) {
            let Some(whose) = states(cell) else {
                last = None;
                continue;
            };
            if let Some((before, other)) = last.filter(|l| l.1 != whose) {
                let river = land.crossed(before, cell).max(land.crossed(cell, before)) > 0.0;
                for (at, whose) in [(before, other), (cell, whose)] {
                    let stands = if river {
                        "river crossing"
                    } else if land.over_a_pass(before, cell) {
                        "pass"
                    } else {
                        "road"
                    };
                    let worth = f64::from(road.trade) * (steep(land, at) + if river { 1.0 } else { 0.0 });
                    sites.push(Site { at: land.grid.center(at), cell: at, stands, whose, worth });
                }
            }
            last = Some((cell, whose));
        }
    }
    for pass in passes.into_iter().flat_map(|t| t.rows.values()) {
        let on = |[lat, lon]: [f64; 2]| land.grid.locate(UnitVec3::from_lat_lon(lat, lon));
        let top = on([pass.lat_deg, pass.lon_deg]);
        let sides = pass.joins.map(|foot| states(on(foot)).map(|whose| (if states(top) == Some(whose) { top } else { on(foot) }, whose)));
        if let [Some(a), Some(b)] = sides
            && a.1 != b.1
        {
            sites.extend([a, b].map(|(cell, whose)| Site { at: land.grid.center(cell), cell, stands: "pass", whose, worth: TRACK * steep(land, top) }));
        }
    }
    let of = held(land, states);
    chosen(land, sites, FORTS_KM, |s| (of.get(&s).copied().unwrap_or(0.0) / KEEPS_A_FORT).ceil() as usize)
}

/// How much better worth holding a cell is for its steepness.
fn steep(land: &Land, c: Cell) -> f64 {
    1.0 + f64::from(land.relief[c as usize]) / STEEP_M
}

/// How many live on each owner's land.
fn held(land: &Land, owner: &impl Fn(Cell) -> Option<Key>) -> BTreeMap<Key, f64> {
    let mut of: BTreeMap<Key, f64> = BTreeMap::new();
    for c in land.grid.cells() {
        if let Some(k) = owner(c) {
            *of.entry(k).or_default() += f64::from(land.people[c as usize]);
        }
    }
    of
}

/// The cells a road runs through, first to last.
fn along(land: &Land, path: &[[f64; 2]]) -> Vec<Cell> {
    let at: Vec<UnitVec3> = path.iter().map(|p| UnitVec3::from_lat_lon(p[0], p[1])).collect();
    let step = land.grid.spacing_rad() / 2.0;
    let mut out: Vec<Cell> = Vec::new();
    for (a, b) in at.iter().zip(at.iter().skip(1)) {
        let steps = (a.angle_to(*b) / step).ceil().max(1.0) as usize;
        for k in 0..=steps {
            let t = k as f64 / steps as f64;
            if let Some(c) = (a.v() * (1.0 - t) + b.v() * t).normalized().map(|p| land.grid.locate(p)).filter(|c| out.last() != Some(c)) {
                out.push(c);
            }
        }
    }
    out
}

/// The holy places of every faith, each with how many of its people look to it: mountains, springs
/// and towns, as many as its people call for, and where each faith that spread began.
pub fn holy(land: &Land, p: &Products, faiths: &impl Fn(Cell) -> Option<Key>, seed: Seed) -> Vec<(Site, f64)> {
    let of = held(land, faiths);
    let about = |c: Cell| land.country[c as usize].map_or(0.0, |t| land.towns[t as usize].folk) + f64::from(land.people[c as usize]);
    let worth = |c: Cell, pull: f64| pull * about(c).sqrt() * (LUCK * crate::normal(seed.child(b"holy"), u64::from(c))).exp();
    let site = |at: UnitVec3, cell: Cell, stands, pull: f64| Some(Site { at, cell, stands, whose: faiths(cell)?, worth: worth(cell, pull) });
    let peak = |c: &Cell| {
        let high = land.elevation[*c as usize];
        !land.sea[*c as usize] && land.relief[*c as usize] >= MOUNTAIN_M && land.grid.neighbors(*c).iter().all(|n| land.elevation[n as usize] <= high)
    };
    let mut sites: Vec<Site> = land.grid.cells().filter(peak).filter_map(|c| site(land.grid.center(c), c, "mountain", 4.0)).collect();
    if let Some(rivers) = p.rivers() {
        let fed: BTreeSet<Key> = rivers.edges.iter().map(|e| e.to).collect();
        sites.extend(rivers.nodes.iter().filter(|(k, _)| !fed.contains(k)).filter_map(|(_, n)| site(land.grid.center(n.cell), n.cell, "spring", 1.0)));
    }
    sites.extend(land.towns.iter().filter_map(|t| site(UnitVec3::from_lat_lon(t.row.lat_deg, t.row.lon_deg), t.cell, "town", 1.0)));
    // Where a faith that spread began, before all others.
    for (key, faith) in p.faiths().into_iter().flat_map(|f| f.table.iter()).filter(|(_, f)| f.spreads) {
        sites.push(Site { at: faith.hearth, cell: land.grid.locate(faith.hearth), stands: "where it began", whose: key, worth: f64::INFINITY });
    }
    let picked = chosen(land, sites, HOLY_KM, |f| (of.get(&f).copied().unwrap_or(0.0) / PILGRIMS).ceil() as usize);
    serving(land, picked, &of, faiths)
}

/// How many look to each: those of its faith nearest it, and to where a faith began all who hold it.
fn serving(land: &Land, sites: Vec<Site>, of: &BTreeMap<Key, f64>, faiths: &impl Fn(Cell) -> Option<Key>) -> Vec<(Site, f64)> {
    let mut serves: Vec<f64> = sites.iter().map(|s| if s.worth.is_finite() { 0.0 } else { of.get(&s.whose).copied().unwrap_or(0.0) }).collect();
    for t in &land.towns {
        let whose = faiths(t.cell);
        let near = |s: &Site| s.at.dot(land.grid.center(t.cell));
        let nearest = sites.iter().enumerate().filter(|(_, s)| Some(s.whose) == whose && s.worth.is_finite()).max_by(|a, b| near(a.1).total_cmp(&near(b.1)));
        if let Some((i, _)) = nearest {
            serves[i] += t.folk;
        }
    }
    sites.into_iter().zip(serves).collect()
}
