//! Rivers and roads, drawn along a path.

use crate::{FIRST_KEY, Ground, NEAR_KM};
use geoforge_core::geom::UnitVec3;
use geoforge_core::key::Key;
use geoforge_core::shapes::{Edge, Network, Table};
use geoforge_products::ProductData;
use geoforge_products::surface::{RiverNode, RiverReach, Road, Settlement};
use std::collections::BTreeSet;

/// The greatest river there is to draw, m³/s: about the Amazon's.
pub const MOST_M3_S: f64 = 200_000.0;
/// How busy a road drawn by hand is, against the world's busiest.
const TRADE: f32 = 0.3;

/// A river's order by its water, m³/s: 1 for a stream of 10 or less, 9 for the greatest.
fn order(flow: f64) -> u8 {
    (1.0 + (flow / 10.0).max(1.0).log10() * 2.0).round().clamp(1.0, 9.0) as u8
}

/// A river's key: its cell's.
fn key(cell: u32) -> Key {
    Key(u64::from(cell) + 1)
}

/// Let a river of `flow` m³/s run along `way`, from its spring to where it comes to `still`
/// water or to another river, which then carries that much more down to its own mouth.
pub fn river(ground: Ground<'_>, data: &mut ProductData, way: &[UnitVec3], flow: f64, still: impl Fn(u32) -> bool) {
    let ProductData::Rivers(net) = data else { return };
    let mut cells: Vec<u32> = way.iter().map(|&p| ground.grid.locate(p)).collect();
    cells.dedup();
    let mut before: Option<u32> = None;
    for cell in cells {
        if before.is_none() && still(cell) {
            continue;
        }
        let joins = net.nodes.get(key(cell)).is_some();
        if !joins {
            net.nodes.insert(key(cell), RiverNode { cell, discharge_m3_s: flow });
        }
        if let Some(b) = before {
            net.edges.push(Edge { from: key(b), to: key(cell), attrs: RiverReach { strahler_order: order(flow), discharge_m3_s: flow } });
        }
        if joins {
            swell(net, key(cell), flow);
            return;
        }
        if still(cell) {
            return;
        }
        before = Some(cell);
    }
}

/// Add `flow` to a river from place `from` down.
fn swell(net: &mut Network<RiverNode, RiverReach>, from: Key, flow: f64) {
    let ways: std::collections::BTreeMap<Key, usize> = net.edges.iter().enumerate().map(|(i, e)| (e.from, i)).collect();
    let (mut here, mut been) = (Some(from), BTreeSet::new());
    while let Some(k) = here.filter(|&k| been.insert(k)) {
        if let Some(n) = net.nodes.get_mut(k) {
            n.discharge_m3_s += flow;
        }
        here = ways.get(&k).map(|&i| {
            let e = &mut net.edges[i];
            e.attrs.discharge_m3_s += flow;
            e.attrs.strahler_order = e.attrs.strahler_order.max(order(e.attrs.discharge_m3_s));
            e.to
        });
    }
}

/// Dry up the rivers on the cells `on`.
pub fn dry(data: &mut ProductData, on: impl Fn(u32) -> bool) {
    if let ProductData::Rivers(net) = data {
        net.nodes.rows.retain(|_, n| !on(n.cell));
        net.edges.retain(|e| net.nodes.rows.contains_key(&e.from) && net.nodes.rows.contains_key(&e.to));
    }
}

/// Give the cells `on` back the rivers the world `made` there.
pub fn give_back_rivers(data: &mut ProductData, made: &ProductData, on: impl Fn(u32) -> bool) {
    let (ProductData::Rivers(net), ProductData::Rivers(made)) = (data, made) else { return };
    let there = |k: Key| on((k.0 - 1) as u32);
    net.nodes.rows.retain(|k, _| !there(*k));
    net.nodes.rows.extend(made.nodes.rows.iter().filter(|(k, _)| there(**k)).map(|(k, n)| (*k, n.clone())));
    let touches = |e: &Edge<RiverReach>| there(e.from) || there(e.to);
    net.edges.retain(|e| !touches(e));
    net.edges.extend(made.edges.iter().filter(|e| touches(e)).cloned());
    net.edges.retain(|e| net.nodes.rows.contains_key(&e.from) && net.nodes.rows.contains_key(&e.to));
}

/// Lay a road along `way` between the `towns` nearest to its ends, by sea if most of it is sea;
/// none, if both ends lie by one town or either by none.
pub fn road(ground: Ground<'_>, data: &mut ProductData, towns: &Table<Settlement>, way: &[UnitVec3]) {
    let (ProductData::Roads(roads), Some(&first), Some(&last)) = (data, way.first(), way.last()) else { return };
    let town = |p: UnitVec3| {
        let away = |t: &Settlement| p.angle_to(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)) * ground.radius_km;
        towns.iter().map(|(k, t)| (away(t), k, t)).filter(|n| n.0 <= NEAR_KM).min_by(|a, b| a.0.total_cmp(&b.0))
    };
    let (Some((_, from, a)), Some((_, to, b))) = (town(first), town(last)) else { return };
    if from == to {
        return;
    }
    let sea = way.iter().filter(|&&p| !ground.land[ground.grid.locate(p) as usize]).count();
    let inner = way.iter().skip(1).take(way.len().saturating_sub(2)).map(|p| p.to_lat_lon()).map(|p| [p.lat_deg, p.lon_deg]);
    let path = std::iter::once([a.lat_deg, a.lon_deg]).chain(inner).chain([[b.lat_deg, b.lon_deg]]).collect();
    let by = if 2 * sea > way.len() { "sea" } else { "road" };
    let next = roads.max_key().0.max(u64::from(FIRST_KEY)) + 1;
    roads.insert(Key(next), Road { from, to, by: by.into(), trade: TRADE, carries: Vec::new(), path });
}
