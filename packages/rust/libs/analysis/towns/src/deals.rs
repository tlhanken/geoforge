//! What towns sell and buy: each country's surplus goes to those that lack it, from the nearest
//! that has it and no further than such a load pays its way.

use crate::goods::Goods;
use crate::haul::Reached;
use crate::trade::Web;
use rayon::prelude::*;
use std::collections::BinaryHeap;

/// How far each good is worth hauling, km of level road, and how much of what people live by it is,
/// bread the most: what is heavy and cheap goes far only by water. Guesses, put in the order that
/// medieval cargoes tell; the rest are as [`OTHERS`].
const HAULED: [(&str, f64, f64); 18] = [
    ("grain", 70.0, 10.0),
    ("salt", 400.0, 5.0),
    ("iron", 350.0, 5.0),
    ("livestock", 250.0, 4.0),
    ("fish", 150.0, 3.0),
    ("timber", 60.0, 2.0),
    ("coal", 60.0, 1.5),
    ("petroleum", 2500.0, 5.0),
    ("peat", 25.0, 0.5),
    ("copper", 700.0, 1.2),
    ("tin", 1200.0, 1.0),
    ("lead_zinc_silver", 800.0, 1.0),
    ("gold", 4000.0, 0.8),
    ("gemstones", 4000.0, 0.3),
    ("diamonds", 4000.0, 0.2),
    ("toolstone", 200.0, 0.3),
    ("sulfur", 900.0, 0.3),
    ("saltpeter", 900.0, 0.3),
];
const OTHERS: (f64, f64) = (900.0, 0.4);
/// A country buys what it makes under this share of its needs of, and sells what it makes this many times over.
const LACKS: f64 = 0.5;
const SPARES: f64 = 1.3;
/// The most goods told of a town's selling, its buying and a road's loads.
const TOLD: usize = 4;

/// Something bought, and the place it comes from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Buys {
    pub good: usize,
    pub from: usize,
}

/// Who sells what to whom, and by which ways.
pub struct Deals {
    /// What each place sells, and what it buys, first what most people live by.
    pub sells: Vec<Vec<usize>>,
    pub buys: Vec<Vec<Buys>>,
    /// What each link of the web carries, first what serves most people.
    pub carries: Vec<Vec<usize>>,
}

impl Deals {
    /// The deals of places joined by `web`, whose `land` each cell is, where so many `heads` live by each.
    #[must_use]
    pub fn new(goods: &Goods, land: &[Option<u32>], heads: &[f64], web: &Web) -> Self {
        let places = web.of.len();
        // By good: who buys from whom, and the people served over each link.
        let by_good: Vec<Exchange> = (0..goods.names().len()).into_par_iter().map(|g| exchange(web, &goods.balance(g, land, heads), heads, hauled(goods.names()[g]).0)).collect();
        let mut sold: Vec<Vec<(f64, usize)>> = vec![Vec::new(); places];
        let mut buys: Vec<Vec<Buys>> = vec![Vec::new(); places];
        let mut loads: Vec<Vec<(f64, usize)>> = vec![Vec::new(); web.links.len()];
        for (good, Exchange { bought, served }) in by_good.into_iter().enumerate() {
            let worth = hauled(goods.names()[good]).1;
            let mut by = vec![0.0; places];
            for (to, from) in bought {
                by[from] += heads[to];
                buys[to].push(Buys { good, from });
            }
            by.into_iter().enumerate().filter(|(_, n)| *n > 0.0).for_each(|(i, n)| sold[i].push((n * worth, good)));
            served.into_iter().enumerate().filter(|(_, n)| *n > 0.0).for_each(|(l, n)| loads[l].push((n * worth, good)));
        }
        let most = |all: Vec<Vec<(f64, usize)>>| -> Vec<Vec<usize>> {
            let first = |mut of: Vec<(f64, usize)>| {
                of.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
                of.into_iter().take(TOLD).map(|x| x.1).collect()
            };
            all.into_iter().map(first).collect()
        };
        for b in &mut buys {
            b.sort_by(|a, b| hauled(goods.names()[b.good]).1.total_cmp(&hauled(goods.names()[a.good]).1).then(a.good.cmp(&b.good)));
            b.truncate(TOLD);
        }
        Self { sells: most(sold), buys, carries: most(loads) }
    }
}

/// How far a good is hauled, and how much people live by it.
fn hauled(good: &str) -> (f64, f64) {
    HAULED.iter().find(|h| h.0 == good).map_or(OTHERS, |h| (h.1, h.2))
}

/// The dealing in one good: who buys from whom, and the people served over each link.
struct Exchange {
    bought: Vec<(usize, usize)>,
    served: Vec<f64>,
}

/// How a place is best supplied with a good.
#[derive(Clone, Copy)]
struct Supply {
    cost: f64,
    from: usize,
    /// The link and the place it comes by.
    by: Option<(usize, usize)>,
}

/// Who buys one good from whom, given what share of its needs each place's country makes.
fn exchange(web: &Web, balance: &[f64], heads: &[f64], reach: f64) -> Exchange {
    let n = balance.len();
    let mut best = vec![Supply { cost: f64::INFINITY, from: usize::MAX, by: None }; n];
    let mut open = BinaryHeap::new();
    for i in (0..n).filter(|&i| balance[i] >= SPARES) {
        best[i] = Supply { cost: 0.0, from: i, by: None };
        open.push(Reached(0.0, i as u32));
    }
    while let Some(Reached(d, i)) = open.pop() {
        let i = i as usize;
        if d > best[i].cost {
            continue;
        }
        for &(link, other) in &web.of[i] {
            let next = d + web.links[link].cost;
            if next <= reach && next < best[other].cost {
                best[other] = Supply { cost: next, from: best[i].from, by: Some((link, i)) };
                open.push(Reached(next, other as u32));
            }
        }
    }
    let mut served = vec![0.0; web.links.len()];
    let mut bought = Vec::new();
    for i in (0..n).filter(|&i| balance[i] <= LACKS && best[i].from != usize::MAX && heads[i] > 0.0) {
        bought.push((i, best[i].from));
        let mut at = i;
        while let Some((link, back)) = best[at].by {
            served[link] += heads[i];
            at = back;
        }
    }
    Exchange { bought, served }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-DEALS-001"))]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-DEALS-002"))]
    fn a_lack_is_met_from_the_nearest_surplus_that_pays_its_way() {
        // Places in a row, 100 km apart: the first and last have salt.
        let web = Web::row(6, 100.0);
        let balance = [5.0, 0.0, 0.0, 1.0, 0.2, 9.0];
        let heads = [1e4; 6];
        let Exchange { bought, served } = exchange(&web, &balance, &heads, 400.0);
        assert_eq!(bought, [(1, 0), (2, 0), (4, 5)], "who has enough buys none");
        assert_eq!(served, [2e4, 1e4, 0.0, 0.0, 1e4]);
        assert_eq!(exchange(&web, &balance, &heads, 120.0).bought, [(1, 0), (4, 5)], "too far for so cheap a load");
        assert!(hauled("grain").0 < hauled("salt").0 && hauled("salt").0 < hauled("gold").0);
    }
}
