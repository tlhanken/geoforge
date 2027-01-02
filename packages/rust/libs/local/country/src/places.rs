//! Where people live: the world's towns, and the market towns, villages and hamlets of the
//! country between them, by the law Domesday's places keep.
//!
//! Each world cell's places are drawn from that cell alone, block by block, so a village is the same one on every
//! map that shows it.

use crate::here::{Block, Folk, Here, normal, whole};
use crate::rounds;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::{Seed, unit};
use geoforge_local_marks::Hand;
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::{Terrain, Water};
use geoforge_names::Naming;
use geoforge_physics::evaporation::pet_mm;
use geoforge_products::surface::{Living, Season};
use geoforge_towns::villages::{HOUSEHOLD, IN_SMALL_TOWNS, SIZES_DIFFER, SMALL_TOWN, VILLAGE, gather};
use rayon::prelude::*;

/// Spots looked at for each place: the best is taken.
const TRIES: u64 = 9;
/// Rain enough to live by, as a share of what the air would take, and how hard its lack draws
/// people to a river.
const ENOUGH_RAIN: f64 = 0.35;
const BY_WATER: f64 = 9.0;
/// Points a block's people are reckoned at.
const LOOKS: u64 = 64;
/// Places stand at least this far apart, km, and a small market town this far from a greater.
const APART_KM: f64 = 0.7;
const MARKETS_APART_KM: f64 = 7.0;
/// How far a place shifts from its spot to good ground, km; a town to its river or shore.
const SHIFTS_KM: f64 = 0.8;
const TOWN_SHIFTS_KM: f64 = 16.0;
/// How far from land something may be set down by hand and stand on it, km.
const BANK_KM: f64 = 1.5;
/// The people of a camp of herders or hunters.
const CAMP: f64 = 30.0;
/// The spread of the logarithm of the size of small towns, and of camps.
const ALIKE: f64 = 0.35;
/// The deepest slope anyone builds on.
const TOO_STEEP: f32 = 0.35;

/// What kind of place.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    City,
    Town,
    /// Too small for the world's map.
    MarketTown,
    Village,
    Hamlet,
    /// Of people who move about.
    Camp,
}

impl Kind {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Kind::City => "city",
            Kind::Town => "town",
            Kind::MarketTown => "market town",
            Kind::Village => "village",
            Kind::Hamlet => "hamlet",
            Kind::Camp => "camp",
        }
    }

    /// The kind called `name`.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        [Kind::City, Kind::Town, Kind::MarketTown, Kind::Village, Kind::Hamlet, Kind::Camp].into_iter().find(|k| k.name() == name)
    }

    /// Whether the country about comes to it to buy and sell.
    #[must_use]
    pub fn market(self) -> bool {
        self <= Kind::MarketTown
    }
}

/// A herders' camp through the year: they have a site for its warm half and one for its cold, and
/// go back to both each year.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Round {
    /// When they are here.
    pub here: Season,
    /// Their other site, and how far off it is as the crow flies, km.
    pub to: UnitVec3,
    pub km: f64,
    /// Whether this is the site other than where they are counted among the world's people.
    pub away: bool,
}

/// A place as it is put down, before what its people do is worked out.
#[derive(Debug, Clone)]
pub struct Spot {
    pub kind: Kind,
    pub name: String,
    pub people: f64,
    pub culture: Option<Key>,
    pub technology: f64,
    pub living: Living,
    /// The world cell whose people it is of.
    pub home: Cell,
    /// The map's cell it stands on.
    pub cell: usize,
    pub seed: Seed,
    /// The world's town it is.
    pub town: Option<Key>,
    /// Where its people are through the year, if they are herders.
    pub round: Option<Round>,
}

impl Spot {
    #[must_use]
    pub fn households(&self) -> f64 {
        (self.people / HOUSEHOLD).max(1.0)
    }

    /// Whether its people are counted elsewhere: a camp's other site.
    #[must_use]
    pub fn away(&self) -> bool {
        self.round.is_some_and(|r| r.away)
    }
}

/// Everyone's places on a map, its margin among it: the greatest first.
#[must_use]
pub fn settle(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain) -> Vec<Spot> {
    let towns = towns(here, t);
    let blocks = here.blocks(&t.window);
    let km = |a: UnitVec3, b: UnitVec3| a.angle_to(b) * guide.radius_km;
    let at_towns: Vec<UnitVec3> = here.products.towns().into_iter().map(|t| UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)).collect();
    let free = |p| at_towns.iter().all(|&q| km(p, q) > MARKETS_APART_KM);
    let country: Vec<Vec<(UnitVec3, Spot)>> = blocks.into_par_iter().map(|b| of_block(here, guide, b, &free)).collect();
    let mut taken: Vec<bool> = vec![false; t.window.len()];
    for s in &towns {
        round(t, s.cell, APART_KM + (s.people / 1.5e4 / std::f64::consts::PI).sqrt(), |i, _| taken[i] = true);
    }
    let mut all = towns;
    let mut rural: Vec<(UnitVec3, Spot)> = country.into_iter().flatten().collect();
    rural.sort_by(|a, b| a.1.kind.cmp(&b.1.kind).then(b.1.people.total_cmp(&a.1.people)));
    // Camps come to their other site last, so no place moves for them.
    rural.extend(rounds::coming(here, guide, t, &free));
    for (p, mut s) in rural {
        let Some(cell) = t.window.cell(p).and_then(|i| good(t, i, SHIFTS_KM, &taken)) else { continue };
        round(t, cell, 0.6 * APART_KM, |i, _| taken[i] = true);
        s.cell = cell;
        all.push(s);
    }
    all
}

/// Change the places of a map as marked by hand: the world's own towns stay as its map has them.
pub fn mark(here: &Here<'_>, t: &Terrain, hand: &Hand, spots: &mut Vec<Spot>) {
    for m in &hand.places {
        let seed = m.seed();
        if m.gone {
            spots.retain(|s| s.town.is_some() || s.seed != seed);
            continue;
        }
        if m.new {
            let Some(cell) = stand(t, m.at) else { continue };
            let home = t.of[cell];
            let folk = here.folk(home);
            let culture = folk.as_ref().and_then(|f| f.culture).map(|c| c.0);
            let name = here.name(culture, Naming::Town, seed.child(b"name"));
            let (technology, living) = folk.map_or((3.0, Living::Farming), |f| (f.technology, f.living));
            spots.push(Spot { kind: Kind::Village, name, people: 200.0, culture, technology, living, home, cell, seed, town: None, round: None });
        }
        let kind = m.kind.as_deref().and_then(Kind::from_name);
        // Those who settle down leave their other site.
        spots.retain(|s| s.seed != seed || !s.away() || kind.is_none_or(|k| k == Kind::Camp));
        // A camp may have both its sites on the map.
        for s in spots.iter_mut().filter(|s| s.town.is_none() && s.seed == seed) {
            s.name = m.name.clone().unwrap_or_else(|| std::mem::take(&mut s.name));
            s.people = m.people.unwrap_or(s.people);
            let Some(kind) = kind else { continue };
            s.kind = kind;
            // Only a camp's people move about.
            if (s.living == Living::Farming) == (kind == Kind::Camp) {
                s.living = if kind == Kind::Camp { Living::Herding } else { Living::Farming };
            }
            s.round = s.round.filter(|_| kind == Kind::Camp);
        }
    }
}

/// Do something with each cell within `km` of `i`, and how far off it is.
pub fn round(t: &Terrain, i: usize, km: f64, mut f: impl FnMut(usize, f64)) {
    let w = &t.window;
    let r = (km / w.cell_km).ceil() as i64;
    let (x, y) = ((i % w.width) as i64, (i / w.width) as i64);
    for (ny, nx) in (y - r..=y + r).flat_map(|ny| (x - r..=x + r).map(move |nx| (ny, nx))) {
        let far = ((nx - x).pow(2) as f64 + (ny - y).pow(2) as f64).sqrt() * w.cell_km;
        if nx >= 0 && ny >= 0 && nx < w.width as i64 && ny < w.height as i64 && far <= km {
            f(ny as usize * w.width + nx as usize, far);
        }
    }
}

/// The land nearest cell `i`, within `most` km.
#[must_use]
pub fn ashore(t: &Terrain, i: usize, most: f64) -> Option<usize> {
    let mut best: Option<(f64, usize)> = None;
    round(t, i, most, |j, km| {
        if t.land(j) && best.is_none_or(|(b, _)| km < b) {
            best = Some((km, j));
        }
    });
    best.map(|b| b.1)
}

/// Where what is set down by hand at `at` stands: there, or on the bank beside it.
#[must_use]
pub fn stand(t: &Terrain, at: geoforge_local_marks::At) -> Option<usize> {
    let i = t.window.cell(UnitVec3::from_lat_lon(at[0], at[1]))?;
    ashore(t, i, BANK_KM).filter(|&i| !t.window.edge(i))
}

/// The best ground to live on within `km` of cell `i`: dry, level, and near water but not in it.
fn good(t: &Terrain, i: usize, km: f64, taken: &[bool]) -> Option<usize> {
    let mut best: Option<(f64, usize)> = None;
    round(t, i, km, |j, far| {
        if !t.land(j) || taken[j] || t.slope[j] > TOO_STEEP || t.window.edge(j) {
            return;
        }
        let cost = 8.0 * f64::from(t.slope[j]) + 0.8 * (f64::from(t.to_water_km[j]) - 0.3).abs().min(2.0) + if t.wet[j] { 1.0 } else { 0.0 } + 0.4 * far / km;
        if best.is_none_or(|(b, _)| cost < b) {
            best = Some((cost, j));
        }
    });
    best.map(|b| b.1)
}

/// The world's own towns on the map, by their river or shore if they have one.
fn towns(here: &Here<'_>, t: &Terrain) -> Vec<Spot> {
    let Some(all) = here.products.settlements() else { return Vec::new() };
    let mut out = Vec::new();
    for (key, s) in &all.rows {
        let p = UnitVec3::from_lat_lon(s.lat_deg, s.lon_deg);
        let Some(i) = t.window.cell(p) else { continue };
        let c = here.grid.locate(p);
        let on_river = here.ground.river_order[c as usize] > 0;
        let by_sea = here.ground.grid.neighbors(c).iter().any(|n| here.ground.sea[n as usize]) && s.stands.iter().any(|w| w.contains("harbour") || w.contains("coast"));
        let water = |j: usize| if by_sea { t.water[j] == Water::Sea } else { on_river && t.water[j] == Water::River };
        let mut best: Option<(f64, usize)> = None;
        round(t, i, TOWN_SHIFTS_KM, |j, far| {
            if t.land(j) && !t.window.edge(j) {
                let banks = t.window.round(j).any(|(k, _)| water(k));
                let cost = far + 20.0 * f64::from(t.slope[j]) + if (on_river || by_sea) && !banks { TOWN_SHIFTS_KM } else { 0.0 };
                if best.is_none_or(|(b, _)| cost < b) {
                    best = Some((cost, j));
                }
            }
        });
        let Some((_, cell)) = best else { continue };
        let folk = here.folk(c);
        out.push(Spot {
            kind: if s.people >= geoforge_towns::CITY { Kind::City } else { Kind::Town },
            name: s.name.clone(),
            people: s.people,
            culture: s.culture,
            technology: folk.map_or(3.0, |f| f.technology),
            living: Living::Farming,
            home: c,
            cell,
            seed: here.seed.child_u64(b"town", key.0),
            town: Some(*key),
            round: None,
        });
    }
    out.sort_by(|a, b| b.people.total_cmp(&a.people).then(a.town.cmp(&b.town)));
    out
}

/// The places of a block outside its towns, where they would stand if the map let them. A
/// small market town stands only where it is `free` of a greater one's market.
pub(crate) fn of_block(here: &Here<'_>, guide: &Guide<'_>, b: Block, free: &dyn Fn(UnitVec3) -> bool) -> Vec<(UnitVec3, Spot)> {
    let own = here.of_cell(b"places", b.cell).child_u64(b"block", u64::from(b.y * b.of + b.x));
    let area = here.area_km2(b.cell) / f64::from(b.of * b.of);
    let looks: Vec<Crowd> = (0..LOOKS).filter_map(|n| b.within(here, own.child_u64(b"look", n))).filter(|&p| !guide.at_sea(p)).filter_map(|p| Crowd::at(here, guide.country(p))).collect();
    let mean = |of: fn(&Crowd) -> f64| looks.iter().map(of).sum::<f64>() / LOOKS as f64 * area;
    let (small, people) = (mean(|c| c.in_small_towns), mean(|c| c.folk.rural));
    // No place is smaller than a farm or two, so where few live there are fewer.
    let count = whole(mean(|c| c.places * (c.households / 2.0).min(1.0)), own.child(b"count"));
    let markets = whole(small / SMALL_TOWN, own.child(b"markets"));
    let mut stood: Vec<UnitVec3> = Vec::with_capacity(count + markets);
    let mut out: Vec<(UnitVec3, Spot)> = Vec::with_capacity(count + markets);
    for k in 0..markets + count {
        let seed = own.child_u64(b"place", k as u64);
        let market = k < markets;
        let tries = (0..TRIES * if market { 3 } else { 1 }).map(|n| seed.child_u64(b"try", n));
        let looked = tries.filter_map(|s| {
            let p = b.within(here, s)?;
            let crowd = Crowd::at(here, guide.country(p))?;
            let clear = stood.iter().all(|&q| p.angle_to(q) * guide.radius_km > APART_KM) && (!market || crowd.in_small_towns > 0.0 && free(p));
            let thick = if market { crowd.in_small_towns } else { crowd.places };
            clear.then(|| Some((suits(guide, p)? + thick.max(1e-9).ln() + luck(s), p, crowd))).flatten()
        });
        let Some((_, p, c)) = looked.max_by(|a, b| a.0.total_cmp(&b.0)) else { continue };
        stood.push(p);
        let farming = c.folk.living == Living::Farming;
        let spread = (if market || !farming { ALIKE } else { SIZES_DIFFER } * normal(seed.child(b"size"))).exp();
        let size = spread * if market { SMALL_TOWN } else { c.households * HOUSEHOLD };
        let kind = if market { Kind::MarketTown } else { Kind::Hamlet };
        out.push((
            p,
            Spot {
                kind,
                name: String::new(),
                people: size,
                culture: c.folk.culture.map(|c| c.0),
                technology: c.folk.technology,
                living: c.folk.living,
                home: guide.country(p),
                cell: 0,
                seed,
                town: None,
                round: rounds::of(here, guide, b.cell, p, &c.folk, seed),
            },
        ));
    }
    share(&mut out, true, small);
    share(&mut out, false, people - small);
    let mut used = std::collections::BTreeSet::new();
    for (p, s) in &mut out {
        if s.kind != Kind::MarketTown {
            s.kind = if s.living != Living::Farming {
                Kind::Camp
            } else if s.households() >= VILLAGE {
                Kind::Village
            } else {
                Kind::Hamlet
            };
        }
        let naming = if guide.by_sea(*p) {
            Naming::Harbour
        } else if guide.nearest(*p).is_some_and(|(km, _)| km < 1.5) {
            Naming::River
        } else {
            Naming::Town
        };
        let name = |n: u64| here.name(s.culture, naming, s.seed.child_u64(b"name", n));
        s.name = (0..30).map(name).find(|n| used.insert(n.clone())).unwrap_or_else(|| name(31));
    }
    out
}

/// How a world cell's people gather outside its towns.
struct Crowd<'a> {
    folk: Folk<'a>,
    /// Places on a square kilometre, and the households of one, but for market towns.
    places: f64,
    households: f64,
    /// The people on it who live in small market towns.
    in_small_towns: f64,
}

impl<'a> Crowd<'a> {
    fn at(here: &Here<'a>, c: Cell) -> Option<Self> {
        let folk = here.folk(c)?;
        let farming = folk.living == Living::Farming;
        let in_small_towns = if farming && folk.technology >= 1.5 { IN_SMALL_TOWNS * folk.rural } else { 0.0 };
        let relief = here.products.relief().map_or(0.0, |r| f64::from(r.values[c as usize]));
        let (places, households) = if farming { gather(folk.rural - in_small_towns, relief) } else { (folk.rural / CAMP, CAMP / HOUSEHOLD) };
        Some(Self { folk, places, households, in_small_towns })
    }
}

/// Share `people` among the market towns or the others by their sizes.
fn share(places: &mut [(UnitVec3, Spot)], markets: bool, people: f64) {
    let is = |s: &Spot| (s.kind == Kind::MarketTown) == markets;
    let sum: f64 = places.iter().filter(|(_, s)| is(s)).map(|(_, s)| s.people).sum();
    places.iter_mut().filter(|(_, s)| is(s)).for_each(|(_, s)| s.people = (s.people * people / sum).round().max(3.0));
}

/// How well a point suits a village, by what every map knows of it: level ground near a river.
/// `None` in water.
pub(crate) fn suits(guide: &Guide<'_>, p: UnitVec3) -> Option<f64> {
    let h = guide.height(p);
    if guide.wet && h <= 0.0 || guide.lake(p).is_some() {
        return None;
    }
    let step = 0.5 / guide.radius_km;
    let steep = [0.0, 90.0, 180.0, 270.0].iter().map(|&way| (guide.height(p.travel(way, step)) - h).abs() / 500.0).sum::<f64>() / 4.0;
    let river = guide.nearest(p).map_or(0.0, |(km, _)| (-km / 2.5).exp());
    // Where little rain falls they live by the river and off it.
    let read = |id| guide.read_at(id, p, Some(false)).unwrap_or(0.0);
    let needs = ENOUGH_RAIN * pet_mm(read(ProductId::Temperature));
    let dry = (1.0 - read(ProductId::Precipitation) / needs.max(1.0)).clamp(0.0, 1.0);
    Some((0.6 + BY_WATER * dry) * river - 9.0 * steep)
}

/// What takes a place to one spot and not the next, for no reason a map shows.
fn luck(s: Seed) -> f64 {
    -0.8 * (-unit(s.child(b"luck")).max(1e-300).ln()).max(1e-300).ln()
}
