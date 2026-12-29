//! The ways: the world's roads found their way over the ground, and the lanes by which each
//! place goes to market.

use crate::here::Here;
use crate::land::{CLIMBS, Land, Use, going};
use crate::places::{Kind, Spot};
use crate::reach::Reach;
use geoforge_core::geom::UnitVec3;
use geoforge_core::key::Key;
use geoforge_local_terrain::{STREAM_M3_S, Terrain, Water};
use std::collections::BTreeMap;

/// Going over ground a road already runs on costs this share of open ground.
const TRODDEN: f32 = 0.45;
/// What crossing water costs, km of level ground: a stream, and a river by the root of its flow.
const FORDS: f64 = 0.15;
const BRIDGES: (f64, f64) = (0.8, 0.15);
/// How soon a lane is worn by those who use it, how often it is trodden anew, and the places
/// that make a path one.
const WEARS: f32 = 0.35;
const TREADS: usize = 3;
const LANE: u32 = 4;
/// Lanes bring people to market from this far, km of level ground.
const TO_MARKET_KM: f32 = 60.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Rank {
    /// Between the world's towns.
    Road,
    /// To market, by several places.
    Lane,
    /// From a place or two to a lane.
    Path,
}

/// A stretch of road or lane, cell by cell.
#[derive(Debug, Clone)]
pub struct Way {
    pub rank: Rank,
    pub cells: Vec<usize>,
    /// Of a road: the towns it joins.
    pub joins: Option<(Key, Key)>,
    /// How much passes, against the busiest of its rank: 0 to 1.
    pub trade: f32,
    /// Of a road: what it carries most of.
    pub carries: Vec<String>,
}

/// The ways of a map, and where each place takes what it sells.
pub struct Ways {
    pub ways: Vec<Way>,
    /// Each place's market among the places, and the way there, km of level ground.
    pub market: Vec<Option<(usize, f64)>>,
    /// Which cells have a road, and which a road or lane.
    pub road: Vec<bool>,
    pub lane: Vec<bool>,
}

/// Lay the ways between `places`.
#[must_use]
pub fn lay(here: &Here<'_>, t: &Terrain, places: &[Spot], land: &Land) -> Ways {
    let w = &t.window;
    let radius_km = w.cell_km / w.lat_step.to_radians();
    let going = going(here, radius_km, t);
    let ground = |a: usize, b: usize, km: f64| -> Option<f32> {
        let climb = CLIMBS * f64::from((t.height[a] - t.height[b]).abs()) / 1000.0;
        // Zigzags make a steep slope longer still.
        let over = (km + climb + 0.02 * climb * climb / km) * f64::from(going[b]);
        let water = match t.water[b] {
            Water::Sea | Water::Lake => return None,
            Water::River if t.water[a] != Water::River => BRIDGES.0 + BRIDGES.1 * f64::from(t.flow_m3_s[b]).sqrt(),
            // Nor does a road run along a river's bed.
            Water::River => 4.0 * km,
            Water::Dry if t.flow_m3_s[b] >= STREAM_M3_S => FORDS,
            Water::Dry => 0.0,
        };
        Some((over + water) as f32)
    };
    let mut out = Ways { ways: Vec::new(), market: vec![None; places.len()], road: vec![false; w.len()], lane: vec![false; w.len()] };
    roads(here, t, places, &ground, &mut out);
    lanes(t, places, land, &ground, &mut out);
    out
}

/// The world's roads: the greatest first, later ones joining them where it is shorter.
fn roads(here: &Here<'_>, t: &Terrain, places: &[Spot], ground: &dyn Fn(usize, usize, f64) -> Option<f32>, out: &mut Ways) {
    let w = &t.window;
    let at: BTreeMap<Key, usize> = places.iter().filter_map(|p| Some((p.town?, p.cell))).collect();
    let mut all: Vec<_> = here.products.roads().map(|r| r.rows.iter()).into_iter().flatten().collect();
    all.sort_by(|a, b| b.1.trade.total_cmp(&a.1.trade).then(a.0.cmp(b.0)));
    for (_, r) in all {
        if r.by == "sea" {
            continue;
        }
        let last = r.path.len().saturating_sub(1);
        let stops: Vec<(f64, f64)> = r.path.iter().map(|&[lat, lon]| w.position(UnitVec3::from_lat_lon(lat, lon))).collect();
        let near = |p: (f64, f64)| p.0 > -400.0 && p.1 > -400.0 && p.0 < w.width as f64 + 400.0 && p.1 < w.height as f64 + 400.0;
        for k in 0..last {
            if !near(stops[k]) || !near(stops[k + 1]) {
                continue;
            }
            let Some((mut a, mut b)) = clipped(w, stops[k], stops[k + 1]) else { continue };
            // A road ends at its town, wherever by the water that stands.
            if k == 0 {
                a = at.get(&r.from).copied().unwrap_or(a);
            }
            if k + 1 == last {
                b = at.get(&r.to).copied().unwrap_or(b);
            }
            let Some((a, b)) = ashore(t, a).zip(ashore(t, b)) else { continue };
            let trodden = &out.road;
            let reach = Reach::until(w, &[a], f32::INFINITY, |i, j, km| ground(i, j, km).map(|c| if trodden[j] { c * TRODDEN } else { c }), |i| i == b);
            let cells = reach.way(b);
            // Only what no road runs on yet is another road's.
            for run in cells.chunk_by(|&i, &j| !(out.road[i] && out.road[j])) {
                if run.len() > 1 {
                    out.ways.push(Way { rank: Rank::Road, cells: run.to_vec(), joins: Some((r.from, r.to)), trade: r.trade, carries: r.carries.iter().map(|g| g.replace('_', " ")).collect() });
                }
            }
            cells.iter().for_each(|&i| out.road[i] = true);
        }
    }
}

/// Where the line from `a` to `b`, in cells, runs inside the map: its ends.
fn clipped(w: &geoforge_local_terrain::window::Window, a: (f64, f64), b: (f64, f64)) -> Option<(usize, usize)> {
    let (wide, high) = (w.width as f64, w.height as f64);
    let at = |t: f64| (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
    let inside = |p: (f64, f64)| p.0 >= 1.0 && p.1 >= 1.0 && p.0 < wide - 1.0 && p.1 < high - 1.0;
    let steps = 400;
    let within = |k: &i32| inside(at(f64::from(*k) / f64::from(steps)));
    let (first, last) = ((0..=steps).find(within)?, (0..=steps).rev().find(within)?);
    let cell = |k: i32| {
        let p = at(f64::from(k) / f64::from(steps));
        p.1 as usize * w.width + p.0 as usize
    };
    (first < last).then(|| (cell(first), cell(last)))
}

/// The land nearest `i`, if any is near.
fn ashore(t: &Terrain, i: usize) -> Option<usize> {
    if t.land(i) {
        return Some(i);
    }
    let mut best: Option<(f64, usize)> = None;
    crate::places::round(t, i, 8.0, |j, km| {
        if t.land(j) && best.is_none_or(|(b, _)| km < b) {
            best = Some((km, j));
        }
    });
    best.map(|b| b.1)
}

/// A lane from each place to the market town least far off. Where many go the same way they
/// tread one lane, and others turn off to it, so the ways branch as streams do.
fn lanes(t: &Terrain, places: &[Spot], land: &Land, ground: &dyn Fn(usize, usize, f64) -> Option<f32>, out: &mut Ways) {
    let markets: Vec<usize> = (0..places.len()).filter(|&k| places[k].kind.market()).collect();
    let from: Vec<usize> = markets.iter().map(|&k| places[k].cell).collect();
    let going: Vec<usize> = (0..places.len()).filter(|&k| !places[k].kind.market() && places[k].kind != Kind::Camp).collect();
    let mut used: Vec<u32> = vec![0; t.window.len()];
    let spread = |used: &[u32]| {
        Reach::from(&t.window, &from, TO_MARKET_KM, |a, b, km| {
            let worn = if out.road[b] { TRODDEN } else { TRODDEN + (1.0 - TRODDEN) / (1.0 + WEARS * used[b] as f32) };
            // They keep to the edges of fields.
            ground(a, b, km).map(|c| c * worn * if land.uses[b] == Use::Field { 1.15 } else { 1.0 })
        })
    };
    let mut reach = spread(&used);
    for _ in 0..TREADS {
        used.fill(0);
        going.iter().for_each(|&k| reach.way(places[k].cell).into_iter().for_each(|i| used[i] += 1));
        reach = spread(&used);
    }
    used.fill(0);
    going.iter().for_each(|&k| reach.way(places[k].cell).into_iter().for_each(|i| used[i] += 1));
    let mut done: Vec<bool> = out.road.clone();
    for (k, p) in places.iter().enumerate() {
        if !p.kind.market() && reach.nearest[p.cell] != u32::MAX {
            out.market[k] = Some((markets[reach.nearest[p.cell] as usize], f64::from(reach.cost[p.cell])));
        }
    }
    let most = used.iter().copied().max().unwrap_or(1).max(1) as f32;
    for k in going {
        let way = reach.way(places[k].cell);
        let met = way.iter().position(|&i| done[i]).unwrap_or(way.len().saturating_sub(1));
        if met == 0 {
            continue;
        }
        way[..met].iter().for_each(|&i| done[i] = true);
        // A path is a lane from where a few others join it.
        for run in way[..=met].chunk_by(|&a, &b| (used[a] >= LANE) == (used[b] >= LANE)) {
            let end = way[..=met].iter().position(|&i| i == run[run.len() - 1]).map_or(met, |e| (e + 1).min(met));
            let mut cells = run.to_vec();
            if way[end] != run[run.len() - 1] {
                cells.push(way[end]);
            }
            let rank = if used[run[0]] >= LANE { Rank::Lane } else { Rank::Path };
            if cells.len() > 1 {
                out.ways.push(Way { rank, trade: used[run[0]] as f32 / most, cells, joins: None, carries: Vec::new() });
            }
        }
    }
    out.lane = done;
}
