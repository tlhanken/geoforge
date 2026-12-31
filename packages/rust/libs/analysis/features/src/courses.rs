//! Rivers one by one, from the mouth up by the greater branch.

use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::shapes::Network;
use geoforge_products::surface::{RiverNode, RiverReach};
use std::collections::BTreeMap;

/// One river: its cells from its mouth to its spring.
#[derive(Debug, Clone, PartialEq)]
pub struct River {
    pub cells: Vec<Cell>,
    pub long: f64,
    /// Its flow at its mouth, m³/s.
    pub flow_m3_s: f64,
}

/// Every river of `net`; its length in radians.
pub fn rivers(grid: &dyn Grid, net: &Network<RiverNode, RiverReach>) -> Vec<River> {
    let node = |k: Key| net.nodes.get(k);
    let mut above: BTreeMap<Key, Vec<Key>> = BTreeMap::new();
    let mut below: BTreeMap<Key, Key> = BTreeMap::new();
    for e in net.edges.iter().filter(|e| node(e.to).is_some()) {
        // Where water parts, it is one river with the first way down.
        if below.insert(e.from, e.to).is_none() {
            above.entry(e.to).or_default().push(e.from);
        }
    }
    let mut mouths: Vec<Key> = net.nodes.iter().map(|(k, _)| k).filter(|k| !below.contains_key(k)).collect();
    let mut out = Vec::new();
    while let Some(mouth) = mouths.pop() {
        let (mut cells, mut long, mut here) = (Vec::new(), 0.0, Some(mouth));
        while let Some((k, n)) = here.and_then(|k| Some((k, node(k)?))) {
            if let Some(&last) = cells.last() {
                long += grid.center(last).angle_to(grid.center(n.cell));
            }
            cells.push(n.cell);
            let mut from = above.remove(&k).unwrap_or_default();
            from.sort_by(|a, b| flow(net, *b).total_cmp(&flow(net, *a)).then(a.cmp(b)));
            here = from.first().copied();
            mouths.extend(from.into_iter().skip(1));
        }
        out.push(River { cells, long, flow_m3_s: flow(net, mouth) });
    }
    out
}

fn flow(net: &Network<RiverNode, RiverReach>, k: Key) -> f64 {
    net.nodes.get(k).map_or(0.0, |n| n.discharge_m3_s)
}
