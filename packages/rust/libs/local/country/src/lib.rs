//! The country of a local map: where its people live and what they do there, what they put the
//! land to, what they dig, and the ways between them.
//!
//! What has a name or a place is drawn from the world cell it lies in, so every map that shows
//! it tells the same of it. What lies between (fields, woods, lanes) follows from those and from
//! the ground.

pub mod here;
pub mod land;
pub mod mines;
pub mod places;
pub mod reach;
pub mod sites;
pub mod ways;
pub mod work;

use geoforge_core::key::Key;
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::{STREAM_M3_S, Terrain, Water};
use geoforge_products::surface::Living;
use here::Here;
use land::{Acres, Use};
use mines::{Mine, State};
use places::{Spot, round};
use sites::Site;
use ways::Way;
use work::About;

/// A place on the map.
#[derive(Debug, Clone)]
pub struct Place {
    pub spot: Spot,
    pub land: Acres,
    /// What its people do, by households, the most first, and what it has: a mill, a church.
    pub does: Vec<(String, u32)>,
    pub has: Vec<String>,
    /// What it sends to market, the most first; a town of the world's, what it sells to others.
    pub sells: Vec<String>,
    /// What one of the world's towns buys, and from where.
    pub buys: Vec<(String, String)>,
    /// The place it sells at, and the way there, km of level ground.
    pub market: Option<(usize, f64)>,
}

/// Everything people have made of a map's ground.
pub struct Country {
    pub places: Vec<Place>,
    pub uses: Vec<Use>,
    pub mines: Vec<Mine>,
    pub ways: Vec<Way>,
    /// What stands by itself: castles, abbeys, ruins, forts and holy places.
    pub sites: Vec<Site>,
}

impl Country {
    /// Settle the ground of a map.
    #[must_use]
    pub fn settle(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain) -> Self {
        let spots = places::settle(here, guide, t);
        let land = land::put_to_use(here, guide, t, &spots);
        let near = |i: usize| (land.nearest.nearest[i] != u32::MAX).then(|| (land.nearest.nearest[i] as usize, f64::from(land.nearest.cost[i])));
        let mines = mines::dig(here, t, &spots, &near);
        let ways = ways::lay(here, t, &spots, &land);
        let sites = sites::raise(here, guide, t, &spots, &ways);
        let mut miners = vec![0.0; spots.len()];
        for m in mines.iter().filter(|m| m.state == State::Worked) {
            if let Some(p) = m.by {
                miners[p] += m.households;
            }
        }
        let places = spots
            .into_iter()
            .enumerate()
            .map(|(k, spot)| {
                let about = About { miners: miners[k], acres: land.acres[k], ..about(here, t, &ways, &spot) };
                let mut work = work::work(&spot, &about);
                work.has.extend(sites::within(here, &spot));
                let digs = mines.iter().filter(|m| m.by == Some(k)).map(|m| m.kind.slug());
                let sells = sells(&spot, &about, digs).into_iter().map(str::to_owned).collect();
                let place = Place { land: land.acres[k], sells, buys: Vec::new(), does: work.does, has: work.has, market: ways.market[k], spot };
                deals(here, place)
            })
            .collect();
        Self { places, uses: land.uses, mines, ways: ways.ways, sites }
    }

    /// The place that is the world's town `key`.
    #[must_use]
    pub fn town(&self, key: Key) -> Option<&Place> {
        self.places.iter().find(|p| p.spot.town == Some(key))
    }
}

/// A place with what the world knows of its trade, if it is one of the world's towns.
fn deals(here: &Here<'_>, place: Place) -> Place {
    let Some(all) = here.products.settlements() else { return place };
    let Some(town) = place.spot.town.and_then(|k| all.rows.get(&k)) else { return place };
    let plain = |good: &String| good.replace('_', " ");
    let buys = town.buys.iter().map(|b| (plain(&b.good), all.rows.get(&b.from).map_or_else(String::new, |t| t.name.clone()))).collect();
    let sells: Vec<String> = town.sells.iter().map(plain).collect();
    Place { sells: if sells.is_empty() { place.sells } else { sells }, buys, ..place }
}

/// What lies within reach of a place.
fn about(here: &Here<'_>, t: &Terrain, ways: &ways::Ways, spot: &Spot) -> About {
    let mut a = About::default();
    let mut flat = 0;
    round(t, spot.cell, 1.5, |i, km| match t.water[i] {
        Water::Sea => a.sea = true,
        Water::Lake => a.fishing = true,
        Water::River => {
            a.fishing = true;
            a.stream = true;
            a.ferry |= km <= 1.0 && ways.road[i];
        }
        Water::Dry => {
            a.stream |= km <= 1.0 && t.flow_m3_s[i] >= STREAM_M3_S;
            a.road |= km <= 0.7 && ways.road[i];
            flat += usize::from(t.slope[i] < 0.01 && t.height[i] < 8.0);
        }
    });
    let g = &here.ground;
    let c = spot.home as usize;
    // Sun and wind must take more water than the rain brings.
    let dries = geoforge_people::land::season(f64::from(g.temperature[c]), f64::from(g.temperature_range[c]), f64::from(g.precipitation[c]), 0.5).never_dry < 1.0;
    a.salt = a.sea && dries && flat > 10;
    a
}

/// What a place has more of than it uses.
fn sells(p: &Spot, a: &About, digs: impl Iterator<Item = &'static str>) -> Vec<&'static str> {
    let hh = p.households();
    // A place eats of its grain first; the best of what it digs all goes to market.
    let mut goods: Vec<(f64, &'static str)> = digs.enumerate().map(|(n, k)| (if n == 0 { f64::INFINITY } else { 3.0 }, k)).collect();
    if p.living == Living::Hunting {
        goods.push((1.0, "furs"));
    } else if p.living == Living::Herding {
        goods.push((2.0, "livestock"));
    } else if !p.kind.market() {
        // Against what a household of its own needs of each, km².
        goods.push((a.acres.fields / hh / 0.05, "grain"));
        goods.push((a.acres.pasture / hh / 0.06, "wool and livestock"));
        goods.push((a.acres.woods / hh / 0.09, "timber"));
        goods.push((a.acres.meadow / hh / 0.03, "hay"));
    } else {
        goods.push((1.0, "cloth and wares"));
    }
    if a.sea {
        goods.push((1.6, "fish"));
    }
    goods.sort_by(|a, b| b.0.total_cmp(&a.0));
    goods.dedup_by_key(|g| g.1);
    let some = goods.iter().filter(|g| g.0 >= 0.8).take(3).count().max(1);
    goods.into_iter().take(some).map(|g| g.1).collect()
}
