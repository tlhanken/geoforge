//! Cities and towns: where they stand, how big they are, what each makes, and the roads between
//! them.
//!
//! A town lives by those who deal in it. Every country has market towns a day's haul apart; some
//! of those serve the towns about them too, some of these a whole region, and a few a realm. Each
//! tier feeds on its share of all the people it serves, so sizes fall away by rank as real ones
//! do, and a crowded country's cities are bigger than an empty one's. Which place wins each tier
//! follows from the people within its reach by road, river and sea ([`haul`]), and from its waters
//! ([`sites`]). A great deposit its people can work makes a town of its own. What passes along the
//! ways between ([`trade`]) makes some grow and leaves others behind.
//!
//! Villages and hamlets are only counted ([`countryside`]): there are hundreds to a cell, for a map
//! of a smaller place to put down.

pub mod deals;
pub mod goods;
pub mod haul;
pub mod sites;
pub mod trade;
pub mod villages;

use deals::Deals;
use geoforge_analysis::ground::Ground;
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::Table;
use geoforge_deposits::Deposit;
use geoforge_names::{Naming, Style};
use geoforge_people::land::Gives;
use geoforge_people::{People, land, technology};
use geoforge_products::surface::{Feature, Purchase, Road, Settlement, waters_by};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use goods::{Country, Goods};
use haul::{HAULAGE, Haulage, Nearest, Terrain, Ways};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sites::Sites;
use trade::Web;

/// How far each tier of town is dealt in from, km of level road: a market, a region's, a realm's
/// and an empire's.
const REACH_KM: [f64; 4] = [30.0, 110.0, 400.0, 1500.0];
/// What the luck of each tier above the first is drawn by.
const SEATS: [&[u8]; 3] = [b"region", b"realm", b"empire"];
/// How the people of towns are shared among the tiers.
const SHARES: [f64; 4] = [0.48, 0.34, 0.165, 0.015];
/// Trade is reckoned between this many of the greatest towns; what the rest add goes little way.
const TRADERS: usize = 1000;
/// The spread of the logarithm of how likely a market is to be held at places alike in all else.
const LUCK: f64 = 0.35;
/// That of which town a wider country looks to: a court, a bishop's see or a fair goes where it
/// will. With the next, fitted to Europe's cities of 1500, how many of each size and by what water.
const SEAT: f64 = 0.8;
/// That of the sizes of towns alike in all else.
const FORTUNE: f64 = 0.75;
/// How far a road climbs over a pass from the towns at its feet, m, by the mean height of cells.
const CLIMB_M: f64 = 300.0;
/// The relief of the ground at the top of one, m.
const STEEP_M: f32 = 400.0;
/// Links with less trade than this share of all make no town at a pass.
const PASSED: f64 = 0.9;
/// How much bigger a town at a pass grows.
const PASS: f64 = 1.3;
/// The people a great deposit draws to the town that works it, and the spread of its logarithm.
const MINERS: f64 = 5000.0;
const MINES_DIFFER: f64 = 0.7;
/// How deep each whole step of technology mines, m.
const DIGS_M: [f64; 6] = [10.0, 60.0, 150.0, 1000.0, 3000.0, 1e9];
/// A place with fewer people than this within a market's reach keeps neither market nor mine.
const KEEPS_A_MARKET: f64 = 1000.0;
/// The people no city can be fed much past at each whole step of technology: Rome, Baghdad and
/// Hangzhou came to about a million.
const FED: [f64; 6] = [2e4, 1e6, 1.2e6, 1e7, 4e7, 1e8];
/// Nobody hauls further than this through empty country or over the sea without a town on the way, km of level road: ten days by cart, or
/// some 3700 km by a medieval ship.
const LEG_KM: f64 = 300.0;
/// People to a square kilometre who keep inns on a road.
const INNS: f64 = 1.0;
/// From this many people a town is a city.
pub const CITY: f64 = 10_000.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TownsParams {
    /// Towns with fewer people are left to closer maps.
    pub smallest: f64,
    /// The share of all people who live in towns of 2000 and more, at each whole step of technology.
    pub in_towns: [f64; 6],
    /// What hauling costs at each whole step.
    pub haulage: [Haulage; 6],
}

impl Default for TownsParams {
    fn default() -> Self {
        Self { smallest: 2000.0, in_towns: [0.0, 0.07, 0.1, 0.4, 0.6, 0.85], haulage: HAULAGE }
    }
}

pub struct Towns;

/// What the towns layer reads.
const READS: [ProductId; 17] = {
    let mut all = [ProductId::Population; 17];
    let mut i = 0;
    while i < geoforge_analysis::ground::READS.len() {
        all[i] = geoforge_analysis::ground::READS[i];
        i += 1;
    }
    all[14] = ProductId::Cultures;
    all[15] = ProductId::Technology;
    // The last is the population already there.
    all
};

impl Generator for Towns {
    type Params = TownsParams;
    const NAME: &'static str = "towns";
    const VERSION: u32 = 6;
    const LAYER: LayerId = LayerId::Towns;

    fn needs() -> &'static [ProductId] {
        &READS
    }
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::Settlements]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        People::applies(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &TownsParams) -> Result<Products, Error> {
        let mut out = Products::new();
        let world = World::read(ctx, inputs, p)?;
        let goods = world.goods();
        let settlements = inputs.settlements().cloned().unwrap_or_else(|| world.settle(p, &goods));
        if inputs.roads().is_none() {
            out.insert(ProductData::Roads(world.roads(&settlements, &goods)));
        }
        if inputs.settlements().is_none() {
            out.insert(ProductData::Settlements(settlements));
        }
        Ok(out)
    }
}

/// Everything towns come of.
struct World<'a> {
    grid: &'a dyn Grid,
    seed: Seed,
    ground: Ground<'a>,
    gives: Vec<Gives>,
    sites: Sites,
    ways: Ways<'a>,
    inputs: &'a Products,
    density: &'a [f32],
    technology: &'a [f32],
    /// How each culture's names sound.
    styles: std::collections::BTreeMap<Key, Style>,
    /// People on each cell.
    people: Vec<f64>,
}

/// A place a town may stand, as its size is worked out.
#[derive(Clone)]
struct Place {
    cell: Cell,
    size: f64,
    /// The kinds of great deposit it works.
    mines: Vec<Deposit>,
    /// It stands at the foot of a mountain pass.
    pass: bool,
}

impl<'a> World<'a> {
    fn read(ctx: &'a RunContext<'_>, inputs: &'a Products, p: &TownsParams) -> Result<Self, Error> {
        let missing = Error::MissingInput;
        let ground = Ground::read(inputs, ctx.grid, ctx.body).ok_or(missing(ProductId::Biome))?;
        let relief = inputs.relief().ok_or(missing(ProductId::Relief))?;
        let density = &inputs.population().ok_or(missing(ProductId::Population))?.values;
        let technology = &inputs.technology().ok_or(missing(ProductId::Technology))?.values;
        let gives = land::all(&ground, inputs)?;
        let sites = Sites::new(&ground, inputs.rivers().ok_or(missing(ProductId::Rivers))?);
        let shore = distance_field(ctx.grid, ctx.grid.cells().filter(|&c| !ground.sea[c as usize]), f64::INFINITY, |_| true);
        let shore_km: Vec<f64> = shore.into_iter().map(|d| d * ctx.radius_km()).collect();
        // Ships are those of the ablest sailors about.
        let best = technology.iter().zip(density.iter()).filter(|(_, d)| **d > 0.0).map(|(t, _)| f64::from(*t)).fold(1.0, f64::max);
        let terrain = Terrain { grid: ctx.grid, radius_km: ctx.radius_km(), sea: &ground.sea, relief_m: &relief.values, river_m3_s: &sites.river_m3_s, shore_km: &shore_km };
        let ways = Ways::new(&terrain, &p.haulage, |c| if ground.sea[c] { best } else { f64::from(technology[c]) });
        let people = (0..ground.len()).map(|c| f64::from(density[c]) * ground.area_km2(c)).collect();
        let seed = ctx.seed(ProductId::Settlements);
        let styled = inputs.cultures().map(|p| p.table.rows.iter()).into_iter().flatten().filter(|(_, r)| !r.namer.is_empty());
        let styles = styled.map(|(k, r)| Ok((*k, Style::of(&r.namer, seed.0).map_err(|e| Error::Invalid(format!("the namer of {}: {e}", r.name)))?))).collect::<Result<_, Error>>()?;
        Ok(Self { grid: ctx.grid, seed, gives, sites, ways, inputs, density, technology, styles, people, ground })
    }

    /// The great deposits people know how to reach, by cell.
    fn mines(&self) -> Vec<(Deposit, Cell)> {
        let rows = self.inputs.deposits().map(|t| t.rows.values()).into_iter().flatten();
        rows.filter_map(|d| {
            let kind = Deposit::from_slug(&d.kind)?;
            let cell = self.grid.locate(UnitVec3::from_lat_lon(d.lat_deg, d.lon_deg));
            let can = f64::from(self.technology[cell as usize]);
            (self.density[cell as usize] > 0.0 && can + 0.5 >= kind.known_from() && d.depth_m <= digs_m(can)).then_some((kind, cell))
        })
        .collect()
    }

    /// The towns of a world, the greatest first.
    fn settle(&self, p: &TownsParams, goods: &Goods) -> Table<Settlement> {
        let luck = |label: &[u8], c: Cell, spread: f64| (spread * normal(self.seed.child(label), c)).exp();
        let mut places = self.markets(&luck);
        let cells: Vec<Cell> = places.iter().map(|p| p.cell).collect();
        let near = self.ways.nearest(&cells);
        let web = self.web(&near, places.len());
        let great = self.grow(&mut places, &near, &web, p, &luck);
        let traffic = traffic(&web, &great, &places);
        let passes = self.passes(&web, &near, &traffic, &cells);
        for ((place, busy), pass) in places.iter_mut().zip(busy(&web, &traffic)).zip(passes) {
            // Half of all towns lie on more of the trade than the rest, and take of theirs.
            let mines: f64 = place.mines.iter().map(|&k| MINERS * luck(k.slug().as_bytes(), place.cell, MINES_DIFFER)).sum();
            place.pass = pass;
            let grown = place.size * self.sites.thrives(place.cell as usize) * (0.6 + 0.8 * busy) * if pass { PASS } else { 1.0 } * luck(b"size", place.cell, FORTUNE) + mines;
            let fed = between(&FED, f64::from(self.technology[place.cell as usize]));
            place.size = grown * fed / (grown + fed);
        }
        places.retain(|t| t.size >= p.smallest);
        places.sort_by(|a, b| b.size.total_cmp(&a.size).then(a.cell.cmp(&b.cell)));
        self.told(&places, goods)
    }

    /// What every cell makes of every good.
    fn goods(&self) -> Goods {
        let steps = &geoforge_people::technology::MEANS;
        let means = |c: usize| technology::means(steps, f64::from(self.technology[c]));
        Goods::new(&Country { ground: &self.ground, gives: &self.gives, people: self.density, means: &means, technology: self.technology, giants: &self.mines() })
    }

    /// How many live by each place's `country`: its people outside towns, and the town.
    fn heads(&self, country: &[Option<u32>], places: &[Place]) -> Vec<f64> {
        let mut heads: Vec<f64> = places.iter().map(|p| p.size).collect();
        for (c, p) in country.iter().enumerate() {
            if let Some(p) = p {
                heads[*p as usize] += self.people[c] * (1.0 - in_towns(f64::from(self.technology[c])));
            }
        }
        heads
    }

    /// Whose land each cell is: only what lies within a couple of days' haul is a town's country.
    fn country(near: &Nearest) -> Vec<Option<u32>> {
        near.place.iter().zip(&near.cost).map(|(p, &d)| p.filter(|_| d <= 2.0 * REACH_KM[0])).collect()
    }

    /// Market towns: where the great deposits are worked, then wherever most people can come to
    /// market, none within a market's reach of another.
    fn markets(&self, luck: &(impl Fn(&[u8], Cell, f64) -> f64 + Sync)) -> Vec<Place> {
        let around = |c: Cell| self.ways.within(c, REACH_KM[0]).into_iter().map(|(n, d)| self.people[n as usize] * (1.0 - d / REACH_KM[0])).sum::<f64>();
        let mut ranked: Vec<(f64, Cell)> = self
            .grid
            .cells()
            .collect::<Vec<_>>()
            .into_par_iter()
            .filter(|&c| self.people[c as usize] > 0.0 && !self.ground.sea[c as usize])
            .map(|c| (around(c), c))
            .filter(|a| a.0 >= KEEPS_A_MARKET)
            .map(|(people, c)| (people * self.sites.pull(c as usize) * luck(b"site", c, LUCK), c))
            .collect();
        ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut mined: std::collections::BTreeMap<Cell, Vec<Deposit>> = std::collections::BTreeMap::new();
        for (kind, c) in self.mines() {
            if around(c) >= KEEPS_A_MARKET {
                mined.entry(c).or_default().push(kind);
            }
        }
        let mut taken = vec![false; self.grid.len()];
        let mut places: Vec<Place> = mined.into_iter().map(|(cell, mines)| Place { cell, size: 0.0, mines, pass: false }).collect();
        for m in &places {
            taken[m.cell as usize] = true;
        }
        for (_, cell) in ranked {
            if !taken[cell as usize] {
                self.ways.within(cell, REACH_KM[0]).into_iter().for_each(|(n, _)| taken[n as usize] = true);
                places.push(Place { cell, size: 0.0, mines: Vec::new(), pass: false });
            }
        }
        places
    }

    /// Grow the places by all they serve, tier by tier, each tier's towns chosen among the last's.
    /// Returns those above the first.
    fn grow(&self, places: &mut [Place], near: &Nearest, web: &Web, p: &TownsParams, luck: &(impl Fn(&[u8], Cell, f64) -> f64 + Sync)) -> Vec<usize> {
        // Those who live far from any market seldom come to it.
        let mut deals = vec![0.0; places.len()];
        for (c, place) in near.place.iter().enumerate() {
            if let Some(i) = place {
                deals[*i as usize] += self.people[c] * (1.0 - near.cost[c] / (3.0 * REACH_KM[0])).max(0.0);
            }
        }
        let in_towns: Vec<f64> = places.iter().map(|t| between(&p.in_towns, f64::from(self.technology[t.cell as usize]))).collect();
        for (i, t) in places.iter_mut().enumerate() {
            t.size = SHARES[0] * in_towns[i] * deals[i];
        }
        let mut last: Vec<usize> = (0..places.len()).collect();
        let mut great = Vec::new();
        for tier in 1..REACH_KM.len() {
            let reach = REACH_KM[tier];
            let mut ranked: Vec<(f64, usize)> = last
                .par_iter()
                .map(|&i| {
                    let about: f64 = web.within(i, reach).iter().map(|v| deals[v.place] * (1.0 - v.cost / reach)).sum();
                    (about * self.sites.pull(places[i].cell as usize).sqrt() * places[i].size.max(1.0).powf(0.25) * luck(SEATS[tier - 1], places[i].cell, SEAT), i)
                })
                .collect();
            ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            let mut nearest: Vec<(f64, usize)> = vec![(f64::INFINITY, 0); places.len()];
            let mut chosen = Vec::new();
            for (_, i) in ranked {
                if nearest[i].0 < reach {
                    continue;
                }
                chosen.push(i);
                for v in web.within(i, 2.0 * reach) {
                    if v.cost < nearest[v.place].0 {
                        nearest[v.place] = (v.cost, i);
                    }
                }
            }
            for (j, &(cost, i)) in nearest.iter().enumerate().filter(|(_, n)| n.0.is_finite()) {
                places[i].size += SHARES[tier] * in_towns[i] * deals[j] * (1.0 - cost / (3.0 * reach));
            }
            if tier == 1 {
                great.clone_from(&chosen);
            }
            last = chosen;
        }
        great
    }

    /// The towns' names, why each stands where it does, and what its country makes.
    fn told(&self, places: &[Place], goods: &Goods) -> Table<Settlement> {
        let cells: Vec<Cell> = places.iter().map(|p| p.cell).collect();
        let near = self.ways.nearest(&cells);
        let web = self.web(&near, places.len());
        let traffic = traffic(&web, &(0..places.len().min(TRADERS)).collect::<Vec<_>>(), places);
        let busy = busy(&web, &traffic);
        let country = Self::country(&near);
        let deals = Deals::new(goods, &country, &self.heads(&country, places), &web);
        let steps = &geoforge_people::technology::MEANS;
        let means = |c: usize| technology::means(steps, f64::from(self.technology[c]));
        let makes = goods.known_for(&country, &self.people, places.len());
        let mut serves = vec![0.0; places.len()];
        for (c, p) in country.iter().enumerate() {
            if let Some(p) = p {
                serves[*p as usize] += self.people[c];
            }
        }
        let mut used = std::collections::BTreeSet::new();
        let rows = places.iter().zip(makes).enumerate().map(|(i, (t, makes))| {
            let c = t.cell as usize;
            let mut stands: Vec<String> = t.mines.iter().map(|k| format!("{} mine", k.slug().replace('_', " "))).collect();
            stands.extend(self.sites.draw[c].map(|d| d.name().to_owned()));
            if t.pass {
                stands.push("mountain pass".into());
            }
            if busy[i] >= CROSSROADS {
                stands.push("crossroads of trade".into());
            }
            if stands.is_empty() {
                stands.push(if self.gives[c].fields(&means(c)) > f64::from(self.density[c]).min(1.0) { "market of a farming country" } else { "market of a pastoral country" }.into());
            }
            let [lat_deg, lon_deg] = hundredths(self.spot(t.cell));
            let row = Settlement {
                name: self.name(t, &mut used),
                people: two_figures(t.size),
                lat_deg,
                lon_deg,
                culture: self.inputs.cultures().and_then(|p| p.owner_of(t.cell)),
                stands,
                makes,
                sells: deals.sells[i].iter().map(|&g| goods.names()[g].to_owned()).collect(),
                buys: deals.buys[i].iter().map(|b| Purchase { good: goods.names()[b.good].to_owned(), from: key(places[b.from].cell) }).collect(),
                serves: two_figures(serves[i]),
            };
            // By its place, so a town keeps its key while others come and go.
            (key(t.cell), row)
        });
        Table { rows: rows.collect() }
    }

    /// How `places` are joined, `near` them.
    fn web(&self, near: &Nearest, places: usize) -> Web {
        Web::new(self.grid, &self.ways, near, places, LEG_KM, |c| f64::from(self.density[c as usize]) >= INNS)
    }

    /// Which places stand at the foot of a mountain pass: a road among those that carry the most
    /// climbs from them over steep ground.
    fn passes(&self, web: &Web, near: &Nearest, traffic: &[f64], places: &[Cell]) -> Vec<bool> {
        let mut sorted: Vec<f64> = traffic.to_vec();
        sorted.sort_by(f64::total_cmp);
        let least = sorted.get((PASSED * sorted.len() as f64) as usize).copied().unwrap_or(0.0).max(f64::MIN_POSITIVE);
        let height = |c: Cell| self.ground.elevation[c as usize];
        let mut out = vec![false; places.len()];
        for (l, link) in web.links.iter().enumerate().filter(|(l, _)| traffic[*l] >= least) {
            let path = web.path(l, near);
            if path.iter().any(|&c| self.ground.sea[c as usize]) {
                continue;
            }
            let top = path.iter().filter(|&&c| self.ground.relief[c as usize] >= STEEP_M).map(|&c| height(c)).fold(f64::NEG_INFINITY, f64::max);
            for end in [link.between.0, link.between.1] {
                out[end] |= top - height(places[end]) >= CLIMB_M;
            }
        }
        out
    }

    /// Where in a cell its town stands and its roads meet: on a river, or at sea, the middle, where the
    /// maps draw the water; elsewhere anywhere well inside, so that towns do not stand in rows.
    fn spot(&self, c: Cell) -> UnitVec3 {
        let (centre, i) = (self.grid.center(c), c as usize);
        if self.ground.sea[i] || self.sites.river_m3_s[i] >= haul::BOATS_M3_S {
            return centre;
        }
        let own = self.seed.child_u64(b"spot", u64::from(c));
        let off = unit(own.child(b"off")).sqrt() * WITHIN_CELL * self.grid.area_sr(c).sqrt();
        Some(centre.travel(360.0 * unit(own.child(b"way")), off)).filter(|&p| self.grid.locate(p) == c).unwrap_or(centre)
    }

    /// A name as whoever lives there would give for what the town stands by, that no greater one has.
    fn name(&self, t: &Place, used: &mut std::collections::BTreeSet<String>) -> String {
        let c = t.cell;
        let style = self.inputs.cultures().and_then(|p| p.owner_of(c)).and_then(|k| self.styles.get(&k));
        let own = self.seed.child_u64(b"name", u64::from(c));
        let naming = if t.mines.is_empty() { self.sites.draw[c as usize].map_or(Naming::Town, sites::Draw::naming) } else { Naming::Mine };
        let name = |s: u64| style.map_or_else(|| geoforge_names::name(s), |style| style.name(naming, s));
        (0..50).map(|k| name(own.child_u64(b"try", k).0)).find(|n| used.insert(n.clone())).unwrap_or_else(|| name(own.0))
    }

    /// The ways between towns that carry the most, and each town's best.
    fn roads(&self, towns: &Table<Settlement>, goods: &Goods) -> Table<Road> {
        // The greatest first: they are the ones that trade.
        let mut keys: Vec<Key> = towns.rows.keys().copied().collect();
        keys.sort_by(|a, b| towns.rows[b].people.total_cmp(&towns.rows[a].people));
        let places: Vec<Place> =
            keys.iter().map(|k| &towns.rows[k]).map(|t| Place { cell: self.grid.locate(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)), size: t.people, mines: Vec::new(), pass: false }).collect();
        let cells: Vec<Cell> = places.iter().map(|p| p.cell).collect();
        let near = self.ways.nearest(&cells);
        let web = self.web(&near, places.len());
        let size: Vec<f64> = places.iter().map(|p| p.size).collect();
        let traffic = web.traffic(&(0..places.len().min(TRADERS)).collect::<Vec<_>>(), &size, REACH_KM[3]);
        let country = Self::country(&near);
        let deals = Deals::new(goods, &country, &self.heads(&country, &places), &web);
        let mut sorted = traffic.clone();
        sorted.sort_by(f64::total_cmp);
        let (busy, most) = (sorted.get(sorted.len() / 2).copied().unwrap_or(0.0), sorted.last().copied().unwrap_or(1.0).max(1e-300));
        let best: std::collections::BTreeSet<usize> = web.of.iter().filter_map(|of| of.iter().map(|&(l, _)| l).max_by(|&a, &b| traffic[a].total_cmp(&traffic[b]))).collect();
        let kept = (0..web.links.len()).filter(|&l| traffic[l] > 0.0 && (traffic[l] >= busy || best.contains(&l)));
        let rows = kept.enumerate().map(|(i, l)| {
            let path = web.path(l, &near);
            let (a, b) = web.links[l].between;
            let mut way: Vec<[f64; 2]> = self.ways.sailed(&path, |c| self.spot(c)).into_iter().map(hundredths).collect();
            // From town to town, though one was set by hand.
            for (end, town) in [(0, a), (way.len() - 1, b)] {
                let t = &towns.rows[&keys[town]];
                way[end] = [t.lat_deg, t.lon_deg];
            }
            let by = |what: &dyn Fn(usize) -> bool| path.iter().filter(|&&c| what(c as usize)).count() * 2 > path.len();
            let by = if by(&|c| self.ground.sea[c]) {
                "sea"
            } else if by(&|c| self.sites.river_m3_s[c] >= haul::BOATS_M3_S) {
                "river"
            } else {
                "road"
            };
            (
                Key(i as u64 + 1),
                Road {
                    from: keys[a],
                    to: keys[b],
                    by: by.into(),
                    trade: (traffic[l] / most).sqrt() as f32,
                    carries: deals.carries[l].iter().map(|&g| goods.names()[g].to_owned()).collect(),
                    path: way,
                },
            )
        });
        Table { rows: rows.collect() }
    }
}

/// The key of the town that stands in a cell.
fn key(cell: Cell) -> Key {
    Key(u64::from(cell) + 1)
}

/// How far from the middle of its cell a town may stand, of the cell's width.
const WITHIN_CELL: f64 = 0.42;

/// A place's latitude and longitude, to a kilometre or so.
fn hundredths(p: UnitVec3) -> [f64; 2] {
    let p = p.to_lat_lon();
    [(p.lat_deg * 100.0).round() / 100.0, (p.lon_deg * 100.0).round() / 100.0]
}

/// Towns busier than this share of all lie at a crossroads.
const CROSSROADS: f64 = 0.9;

/// The trade among `traders` that goes by each link of `web`.
fn traffic(web: &Web, traders: &[usize], places: &[Place]) -> Vec<f64> {
    let size: Vec<f64> = places.iter().map(|p| p.size).collect();
    web.traffic(traders, &size, REACH_KM[2])
}

/// How much of `traffic` passes each place, by rank: 0 the least, 1 the most.
fn busy(web: &Web, traffic: &[f64]) -> Vec<f64> {
    let mut order: Vec<(f64, usize)> = web.of.iter().enumerate().map(|(i, of)| (of.iter().map(|&(l, _)| traffic[l]).sum(), i)).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out = vec![0.0; web.of.len()];
    for (k, (_, i)) in order.iter().enumerate() {
        out[*i] = (k as f64 + 0.5) / web.of.len() as f64;
    }
    out
}

/// A number known at each whole step of technology, at `level`.
fn between(at: &[f64; 6], level: f64) -> f64 {
    let x = level.clamp(technology::LEAST, technology::MOST) - 1.0;
    let i = (x as usize).min(4);
    at[i] + (at[i + 1] - at[i]) * (x - i as f64)
}

/// A normal draw for `c`.
fn normal(seed: Seed, c: Cell) -> f64 {
    let u = |label: &[u8]| unit(seed.child_u64(label, u64::from(c))).max(1e-300);
    (-2.0 * u(b"r").ln()).sqrt() * (std::f64::consts::TAU * u(b"a")).cos()
}

/// A count to two figures: more would claim too much.
fn two_figures(n: f64) -> f64 {
    let unit = 10f64.powf(n.max(1.0).log10().floor() - 1.0).max(1.0);
    (n / unit).round() * unit
}

/// A town in a line: the waters it stands `by`, why it stands there, what its country makes, and its trade.
#[must_use]
pub fn told(t: &Settlement, by: &[String]) -> String {
    let goods = |of: Vec<&str>| of.join(", ").replace('_', " ");
    let trade = |does: &str, of: Vec<&str>| if of.is_empty() { String::new() } else { format!("; {does} {}", goods(of)) };
    let sells = trade("sells", t.sells.iter().map(String::as_str).collect());
    let buys = trade("buys", t.buys.iter().map(|b| b.good.as_str()).collect());
    let by = by.iter().map(|w| format!("on {w}; ")).collect::<String>().replace("; on ", " and ");
    format!("{by}{}; known for {}{sells}{buys}", t.stands.join(", "), goods(t.makes.iter().map(String::as_str).collect()))
}

/// How the people of a country outside its towns live.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Countryside {
    /// Boroughs and market towns too small for the map, some 800 people each.
    pub small_towns: f64,
    /// Places of 20 households and more.
    pub villages: f64,
    /// Smaller ones.
    pub hamlets: f64,
}

/// A town, and how far off it is.
#[derive(Debug, Clone, Serialize)]
pub struct TownHere {
    pub town: Settlement,
    /// The named waters it stands by, as they are spoken of.
    pub by: Vec<String>,
    pub km: f64,
}

/// The named waters a town stands by, as they are spoken of.
#[must_use]
pub fn waters(p: &Products, grid: &dyn Grid, t: &Settlement) -> Vec<String> {
    let Some(named) = p.features() else { return Vec::new() };
    waters_by(named, grid, grid.locate(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg))).into_iter().map(Feature::spoken).collect()
}

/// The towns within `radius_km` of a place on a world of `world_km`, the greatest first.
#[must_use]
pub fn within(p: &Products, grid: &dyn Grid, here: UnitVec3, (radius_km, world_km): (f64, f64)) -> Vec<TownHere> {
    let off = |t: &Settlement| here.angle_to(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)) * world_km;
    p.towns().into_iter().filter(|t| off(t) <= radius_km).map(|t| TownHere { town: t.clone(), by: waters(p, grid, t), km: off(t) }).collect()
}

/// The small towns, villages and hamlets of `people` who live outside towns of 2000 on `area_km2`,
/// by the law of [`villages::gather`]: plains gather in villages and hills, by their `relief_m`, live
/// scattered.
#[must_use]
pub fn countryside(people: f64, area_km2: f64, relief_m: f64) -> Countryside {
    let small = villages::IN_SMALL_TOWNS * people;
    let (places, households) = villages::gather((people - small) / area_km2.max(1e-9), relief_m);
    let (villages, _) = villages::villages(households);
    let places = places * area_km2;
    Countryside { small_towns: small / villages::SMALL_TOWN, villages: places * villages, hamlets: places * (1.0 - villages) }
}

/// The share of all people who live in towns of 2000 and more where they can do as much as `level`.
#[must_use]
pub fn in_towns(level: f64) -> f64 {
    between(&TownsParams::default().in_towns, level)
}

/// How deep people who can do as much as `level` mine, m.
#[must_use]
pub fn digs_m(level: f64) -> f64 {
    DIGS_M[(level.round().clamp(technology::LEAST, technology::MOST) - technology::LEAST) as usize]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-006"))]
    fn plains_gather_in_villages_and_hills_scatter() {
        let (plain, hills) = (countryside(1e6, 5e4, 0.0), countryside(1e6, 5e4, 600.0));
        assert!(plain.villages > hills.villages && hills.hamlets > 1.5 * plain.hamlets);
        // England in 1300: some 4.5 million, 13,000 vills, 600 boroughs and more small markets.
        let england = countryside(4.05e6, 1.3e5, 120.0);
        assert!((6000.0..14_000.0).contains(&england.villages) && (200.0..600.0).contains(&england.small_towns), "{england:?}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-011"))]
    fn a_town_is_told_with_its_waters() {
        let words = |all: &[&str]| all.iter().map(ToString::to_string).collect::<Vec<_>>();
        let t = Settlement {
            name: "Orm".into(),
            people: 3000.0,
            lat_deg: 0.0,
            lon_deg: 0.0,
            culture: None,
            stands: words(&["harbour"]),
            makes: words(&["fish"]),
            sells: Vec::new(),
            buys: Vec::new(),
            serves: 0.0,
        };
        assert_eq!(told(&t, &[]), "harbour; known for fish");
        assert_eq!(told(&t, &words(&["the River Tey", "the Pudas Sea"])), "on the River Tey and the Pudas Sea; harbour; known for fish");
    }
}
