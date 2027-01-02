//! The ways: the world's roads found their way over the ground, and the lanes by which each
//! place goes to market.

use crate::here::Here;
use crate::land::{CLIMBS, Land, Use, going};
use crate::places::{Kind, Spot, ashore};
use geoforge_core::geom::UnitVec3;
use geoforge_core::key::Key;
use geoforge_local_marks::Hand;
use geoforge_local_terrain::reach::Reach;
use geoforge_local_terrain::{STREAM_M3_S, Terrain, Water};
use std::collections::BTreeMap;

/// Going over ground a road already runs on costs this share of open ground.
const TRODDEN: f32 = 0.45;
/// What crossing water costs, km of level ground, by the root of its flow, m³/s: wading a
/// stream, and a bridge or ferry where that is less.
const FORDS: f64 = 0.67;
const BRIDGES: (f64, f64) = (0.8, 0.15);
/// A road is drawn to a village from this far, km, and going at its middle costs this share of
/// going round it.
const DRAWS_KM: f64 = 1.0;
const DRAWN: f32 = 0.05;
/// How many times as hard going is where a hand has ways keep off.
const KEPT_OFF: f32 = 30.0;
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

/// Lay the ways between `places`, and those set down by `hand`: lanes turn off to both alike.
#[must_use]
pub fn lay(here: &Here<'_>, t: &Terrain, places: &[Spot], land: &Land, hand: &Hand) -> Ways {
    let w = &t.window;
    let radius_km = w.cell_km / w.lat_step.to_radians();
    let going = going(here, radius_km, t);
    let ground = |a: usize, b: usize, km: f64, eased: f32| -> Option<f32> {
        let climb = CLIMBS * f64::from((t.height[a] - t.height[b]).abs()) / 1000.0;
        // Zigzags make a steep slope longer still.
        let over = (km + climb + 0.02 * climb * climb / km) * f64::from(going[b]);
        let kept_off = if hand.kept(b) { KEPT_OFF } else { 1.0 };
        Some((over * f64::from(eased) + water(t, a, b, km)?) as f32 * kept_off)
    };
    let mut out = Ways { ways: Vec::new(), market: vec![None; places.len()], road: vec![false; w.len()], lane: vec![false; w.len()] };
    roads(here, t, places, &ground, &mut out);
    for way in &hand.ways {
        way.cells.iter().for_each(|&i| out.road[i] = true);
        let rank = if way.road { Rank::Road } else { Rank::Lane };
        out.ways.push(Way { rank, cells: way.cells.clone(), joins: None, trade: 0.5, carries: Vec::new() });
    }
    lanes(t, places, land, &ground, &mut out);
    out
}

/// What water adds to a step from `a` to `b`, km of level ground; none can be made into the sea
/// or a lake.
fn water(t: &Terrain, a: usize, b: usize, km: f64) -> Option<f64> {
    let runs = |i: usize| t.water[i] == Water::River || t.water[i] == Water::Dry && t.flow_m3_s[i] >= STREAM_M3_S;
    let cross = |i: usize| {
        let root = f64::from(t.flow_m3_s[i]).sqrt();
        (FORDS * root).min(BRIDGES.0 + BRIDGES.1 * root)
    };
    let wide = t.window.width;
    // A step aslant between two cells of a stream that itself runs aslant crosses it too.
    let sides = [a / wide * wide + b % wide, b / wide * wide + a % wide];
    Some(match (runs(a), runs(b)) {
        _ if matches!(t.water[b], Water::Sea | Water::Lake) => return None,
        // No way runs along a bed.
        (true, true) => 4.0 * km,
        (false, true) => cross(b),
        (false, false) if sides.iter().all(|&i| runs(i)) => cross(sides[0]).max(cross(sides[1])),
        _ => 0.0,
    })
}

/// How much going is eased near each village and market town, for the roads they draw.
fn drawn(t: &Terrain, places: &[Spot]) -> Vec<f32> {
    let mut eased = vec![1.0_f32; t.window.len()];
    for p in places.iter().filter(|p| p.kind <= Kind::Village) {
        crate::places::round(t, p.cell, DRAWS_KM, |i, km| eased[i] = eased[i].min(DRAWN + (1.0 - DRAWN) * (km / DRAWS_KM) as f32));
    }
    eased
}

/// The world's roads: the greatest first, later ones joining them where it is shorter.
fn roads(here: &Here<'_>, t: &Terrain, places: &[Spot], ground: &dyn Fn(usize, usize, f64, f32) -> Option<f32>, out: &mut Ways) {
    let w = &t.window;
    let at: BTreeMap<Key, usize> = places.iter().filter_map(|p| Some((p.town?, p.cell))).collect();
    let eased = drawn(t, places);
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
            let Some((a, b)) = ashore(t, a, 8.0).zip(ashore(t, b, 8.0)) else { continue };
            let trodden = &out.road;
            let reach = Reach::finely(w, &[a], f32::INFINITY, |i, j, km| ground(i, j, km, eased[j]).map(|c| if trodden[j] { c * TRODDEN } else { c }), |i| i == b);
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

/// A lane from each place to the market town least far off. Where many go the same way they
/// tread one lane, and others turn off to it, so the ways branch as streams do.
fn lanes(t: &Terrain, places: &[Spot], land: &Land, ground: &dyn Fn(usize, usize, f64, f32) -> Option<f32>, out: &mut Ways) {
    let markets: Vec<usize> = (0..places.len()).filter(|&k| places[k].kind.market()).collect();
    let from: Vec<usize> = markets.iter().map(|&k| places[k].cell).collect();
    let going: Vec<usize> = (0..places.len()).filter(|&k| !places[k].kind.market() && places[k].kind != Kind::Camp).collect();
    let mut used: Vec<u32> = vec![0; t.window.len()];
    let spread = |used: &[u32]| {
        Reach::finely(
            &t.window,
            &from,
            TO_MARKET_KM,
            |a, b, km| {
                let worn = if out.road[b] { TRODDEN } else { TRODDEN + (1.0 - TRODDEN) / (1.0 + WEARS * used[b] as f32) };
                // They keep to the edges of fields.
                ground(a, b, km, 1.0).map(|c| c * worn * if land.uses[b] == Use::Field { 1.15 } else { 1.0 })
            },
            |_| false,
        )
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

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_biomes::Earth;
    use geoforge_local_terrain::window::Window;

    /// Dry level ground with `flow` in the cells `runs` holds of, by their column and row.
    fn ground(flow: f32, runs: impl Fn(usize, usize) -> bool) -> Terrain {
        let window = Window::new((0.0, 0.0), 6.0, 0.2, 6371.0).unwrap();
        let (n, wide) = (window.len(), window.width);
        let flow_m3_s = (0..n).map(|i| if runs(i % wide, i / wide) { flow } else { 0.0 }).collect();
        let level = || vec![0.0; n];
        Terrain {
            window,
            height: level(),
            water: vec![Water::Dry; n],
            flow_m3_s,
            down: (0..n as u32).collect(),
            slope: level(),
            to_water_km: level(),
            warmth: level(),
            rain: level(),
            grows: vec![Earth::TemperateForest; n],
            wet: vec![false; n],
            of: vec![0; n],
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-005"))]
    fn a_greater_stream_costs_more_to_cross() {
        let price = |flow: f32| {
            let t = ground(flow, |x, _| x == 10);
            let w = t.window.width;
            water(&t, 5 * w + 9, 5 * w + 10, 0.2).unwrap()
        };
        let prices: Vec<f64> = [0.05, 0.5, 5.0, 50.0, 5000.0].into_iter().map(price).collect();
        assert!(prices.is_sorted_by(|a, b| a < b), "{prices:?}");
        assert!((0.1..0.2).contains(&prices[0]) && prices[3] < 2.0, "a brook is waded, a river bridged: {prices:?}");
        assert!(price(0.01) == 0.0, "too little to matter");
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-005"))]
    fn no_way_slips_between_the_cells_of_a_stream_or_runs_along_it() {
        // A stream aslant: the step across its line touches none of its cells.
        let t = ground(5.0, |x, y| x == y);
        let w = t.window.width;
        let (a, b) = (5 * w + 6, 6 * w + 5);
        assert_eq!(water(&t, a, b, 0.28), water(&t, 5 * w + 4, 5 * w + 5, 0.2));
        assert!(water(&t, 5 * w + 5, 6 * w + 6, 0.28).unwrap() > 1.0, "along the bed");
        assert_eq!(water(&t, 5 * w + 6, 5 * w + 7, 0.2), Some(0.0), "beside it");
    }
}
