//! Castles, abbeys and ruins that stand by themselves, where the ground and the ways give them
//! a reason to; and the forts and great holy places of the world's map, each on its own spot.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::Table;
use geoforge_local_country::here::{Block, Folk, Here, whole};
use geoforge_local_country::places::{Kind, Spot, round, stand as stand_at};
use geoforge_local_country::ways::Rank;
use geoforge_local_country::{Country, Place};
use geoforge_local_marks::Hand;
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::{Terrain, Water};
use geoforge_names::Naming;
use geoforge_products::surface::{Landmark, Living};
use rayon::prelude::*;

/// The people of the country on a square kilometre whom the numbers below are for: England's.
/// Four times the people have twice as many, as they have twice the villages.
const ENGLANDS: f64 = 35.0;
/// Castles outside towns to a square kilometre. England had some 400 in 1216, one to 325 km²
/// with those of its towns.
const CASTLES: f64 = 1.0 / 450.0;
/// Those left in ruins: it had had 500 to 600.
const RUINS: f64 = 1.0 / 900.0;
/// Abbeys outside towns: it had about a thousand, one to 130 km² with those of its towns.
const ABBEYS: f64 = 1.0 / 160.0;
/// How many times as many castles stand, and have fallen, along a border.
const MARCHES: f64 = 2.0;
/// The share of market towns with a castle, and with an abbey; every greater town has both.
const IN_MARKET_TOWNS: (f64, f64) = (0.2, 0.25);
/// The technology that first builds castles and abbeys, and that which leaves them.
const BUILT: std::ops::Range<f64> = 2.5..4.5;
/// The share of castles and abbeys kept up after.
const KEPT_UP: f64 = 0.3;
/// The share of faiths that spread which have monks: Christians, Buddhists, Hindus and Jains have
/// had them, Muslims and Jews not.
const MONKS: f64 = 0.7;

/// How far one looks for its ground, km, at how many spots, how far it shifts to the best of the
/// ground there, and how far it stands from another, from houses and from a town.
const LOOKS_KM: f64 = 4.0;
const SPOTS: u64 = 40;
const SHIFTS_KM: f64 = 0.8;
const APART_KM: f64 = 1.5;
const HOUSES_KM: f64 = 0.5;
const TOWNS_KM: f64 = 3.0;
/// Ground this near a road or river holds it, km.
const HOLDS_KM: f64 = 0.6;
/// A stream this full is a river to an army, m³/s.
const RIVER_M3_S: f32 = 3.0;
/// A pass has heights within `PASS_KM` that rise this far above it, m.
const PASS_M: f32 = 150.0;
const PASS_KM: f64 = 2.0;
/// A hilltop stands this far over the ground within a kilometre, m.
const HILL_M: f64 = 15.0;
/// Points a block is reckoned at.
const LOOKS: u64 = 16;
/// Points of a block tried for each.
const TRIES: u64 = 4;

/// What stands there.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Stands {
    /// A fort of the world's map, on a state's border.
    Fort,
    /// A holy place of the world's map.
    HolyPlace,
    Castle,
    Abbey,
    RuinedCastle,
}

impl Stands {
    /// The kind called `name`.
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        [Stands::Fort, Stands::HolyPlace, Stands::Castle, Stands::Abbey, Stands::RuinedCastle].into_iter().find(|k| k.name() == name)
    }

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Stands::Fort => "fort",
            Stands::HolyPlace => "holy place",
            Stands::Castle => "castle",
            Stands::Abbey => "abbey",
            Stands::RuinedCastle => "ruined castle",
        }
    }
}

/// Something that stands by itself on the map.
#[derive(Debug, Clone)]
pub struct Site {
    pub kind: Stands,
    pub name: String,
    pub cell: usize,
    /// Why there: `river crossing`, `pass`, `hilltop`, `road`, `riverside`,
    /// `lord's land`, `quiet valley`; for the world's landmarks, what its map says.
    pub why: String,
    /// Which of the world's landmarks it is.
    pub landmark: Option<Key>,
    pub seed: Seed,
}

/// Raise the castles, abbeys and ruins of a map: those in a town are told among what it has, and
/// all that stand by themselves come back, those of the map's margin among them, as `hand` has changed them.
#[must_use]
pub fn raise(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain, country: &mut Country, hand: &Hand) -> Vec<Site> {
    for p in &mut country.places {
        p.has.extend(within(here, &p.spot));
    }
    let places = &country.places;
    let lie = Lie::new(t, country);
    let mut taken = vec![false; t.window.len()];
    places.iter().for_each(|p| round(t, p.spot.cell, HOUSES_KM, |i, _| taken[i] = true));
    let mut out = known(here, &lie, places, &taken);
    out.extend(set(here, t, hand));
    out.iter().for_each(|s| round(t, s.cell, APART_KM, |i, _| taken[i] = true));
    for p in places.iter().filter(|p| p.spot.kind.market()) {
        round(t, p.spot.cell, TOWNS_KM, |i, _| taken[i] = true);
    }
    let blocks = here.blocks(&t.window);
    for kind in [Stands::Castle, Stands::Abbey, Stands::RuinedCastle] {
        let drawn: Vec<Drawn> = blocks.par_iter().flat_map_iter(|&b| of_block(here, guide, b, kind)).collect();
        for Drawn { at, culture, seed } in drawn {
            let Some((cell, why)) = lie.look(guide, kind, at, seed).and_then(|i| lie.best(kind, i, SHIFTS_KM, &taken)) else { continue };
            round(t, cell, APART_KM, |i, _| taken[i] = true);
            let name = named(here, culture, kind, seed);
            out.push(Site { kind, name, cell, why: why.into(), landmark: None, seed });
        }
    }
    for m in hand.sites.iter().filter(|m| !m.new) {
        out.retain(|s| !m.gone || s.seed != m.seed());
        if let Some(s) = out.iter_mut().find(|s| s.landmark.is_none() && s.seed == m.seed()) {
            s.kind = m.kind.as_deref().and_then(Stands::from_name).unwrap_or(s.kind);
            s.name = m.name.clone().unwrap_or_else(|| std::mem::take(&mut s.name));
        }
    }
    out
}

/// Those set down by hand on a map's land.
fn set(here: &Here<'_>, t: &Terrain, hand: &Hand) -> Vec<Site> {
    let one = |m: &geoforge_local_marks::Mark| {
        let cell = stand_at(t, m.at)?;
        let kind = m.kind.as_deref().and_then(Stands::from_name).unwrap_or(Stands::Castle);
        let seed = m.seed();
        let name = m.name.clone().unwrap_or_else(|| named(here, here.folk(t.of[cell]).and_then(|f| f.culture).map(|c| c.0), kind, seed));
        Some(Site { kind, name, cell, why: "set down by hand".into(), landmark: None, seed })
    };
    hand.sites.iter().filter(|m| m.new).filter_map(one).collect()
}

fn named(here: &Here<'_>, culture: Option<Key>, kind: Stands, seed: Seed) -> String {
    let word = here.name(culture, Naming::Word, seed.child(b"name"));
    format!("{word} {}", if kind == Stands::Abbey { "Abbey" } else { "Castle" })
}

/// What of these a town has within it.
fn within(here: &Here<'_>, p: &Spot) -> Vec<String> {
    if !p.kind.market() || p.living != Living::Farming {
        return Vec::new();
    }
    let has = |label: &[u8], in_markets: f64| unit(p.seed.child(label)) < stand(p.technology) * if p.kind == Kind::MarketTown { in_markets } else { 1.0 };
    let all = [("castle", has(b"castle", IN_MARKET_TOWNS.0)), ("abbey", monks(here, p.home) && has(b"abbey", IN_MARKET_TOWNS.1))];
    all.into_iter().filter(|h| h.1).map(|h| h.0.to_owned()).collect()
}

/// The share of castles and abbeys that stand and are lived in at a level of technology.
fn stand(technology: f64) -> f64 {
    if technology < BUILT.start {
        0.0
    } else if technology < BUILT.end {
        1.0
    } else {
        KEPT_UP
    }
}

/// Whether those of world cell `c` hold a faith that has monks.
#[must_use]
pub fn monks(here: &Here<'_>, c: Cell) -> bool {
    let faith = here.products.faiths().and_then(|f| Some((f.owner_of(c)?, f.row_at(c)?)));
    faith.is_some_and(|(k, f)| f.spreads && unit(here.seed.child_u64(b"monks", k.0)) < MONKS)
}

/// Whether another state's land lies beside world cell `c`.
fn on_a_border(here: &Here<'_>, c: Cell) -> bool {
    let Some(states) = here.products.states() else { return false };
    let own = states.owner_of(c);
    own.is_some() && here.grid.neighbors(c).iter().any(|n| states.owner_of(n).is_some_and(|o| Some(o) != own))
}

/// How many of `kind` stand on a square kilometre of world cell `c`.
fn thick(here: &Here<'_>, f: &Folk<'_>, c: Cell, kind: Stands) -> f64 {
    if f.living != Living::Farming || f.technology < BUILT.start {
        return 0.0;
    }
    let marches = if on_a_border(here, c) { MARCHES } else { 1.0 };
    let stands = stand(f.technology);
    let on_englands = match kind {
        Stands::Castle => CASTLES * marches * stands,
        Stands::RuinedCastle => (RUINS + CASTLES * (1.0 - stands)) * marches,
        Stands::Abbey if monks(here, c) => ABBEYS * stands,
        _ => 0.0,
    };
    on_englands * (f.rural / ENGLANDS).sqrt()
}

/// One of a block's, where it would stand if the map let it.
struct Drawn {
    at: UnitVec3,
    culture: Option<Key>,
    seed: Seed,
}

/// Those of `kind` in a block of a world cell, more where there are more to a square kilometre.
fn of_block(here: &Here<'_>, guide: &Guide<'_>, b: Block, kind: Stands) -> Vec<Drawn> {
    let own = here.of_cell(kind.name().as_bytes(), b.cell).child_u64(b"block", u64::from(b.y * b.of + b.x));
    let look = |s: Seed| {
        let at = b.within(here, s).filter(|&p| !guide.at_sea(p))?;
        let c = guide.country(at);
        let folk = here.folk(c)?;
        Some((thick(here, &folk, c, kind), at, folk.culture.map(|f| f.0)))
    };
    let all: f64 = (0..LOOKS).filter_map(|n| look(own.child_u64(b"look", n))).map(|l| l.0).sum();
    let expected = all / LOOKS as f64 * here.area_km2(b.cell) / f64::from(b.of * b.of);
    let one = |k: usize| {
        let seed = own.child_u64(b"site", k as u64);
        let looked = (0..TRIES).filter_map(|n| look(seed.child_u64(b"try", n))).filter(|l| l.0 > 0.0);
        looked.max_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, at, culture)| Drawn { at, culture, seed })
    };
    (0..whole(expected, own.child(b"count"))).filter_map(one).collect()
}

/// The world's forts and holy places on the map: a fort holds the road over the border, and a
/// shrine in a town is that town's.
fn known(here: &Here<'_>, lie: &Lie<'_>, places: &[Place], taken: &[bool]) -> Vec<Site> {
    let w = &lie.t.window;
    let reach = here.grid.spacing_rad().to_degrees() * w.cell_km / w.lat_step / 2.0;
    let one = |(key, l): (Key, &Landmark)| {
        let i = w.cell(UnitVec3::from_lat_lon(l.lat_deg, l.lon_deg))?;
        let kind = if l.kind == "fort" { Stands::Fort } else { Stands::HolyPlace };
        let far = |p: &Place| w.middle(p.spot.cell).angle_to(w.middle(i));
        let town = || places.iter().filter(|p| p.spot.town.is_some()).min_by(|a, b| far(a).total_cmp(&far(b))).map(|p| p.spot.cell);
        let cell = match l.stands.as_str() {
            "town" | "where it began" => town()?,
            "mountain" => lie.highest(i, reach)?,
            "spring" => lie.best(Stands::HolyPlace, i, reach, taken)?.0,
            _ => lie.best(Stands::Fort, i, reach, taken)?.0,
        };
        Some(Site { kind, name: l.name.clone(), cell, why: l.stands.clone(), landmark: Some(key), seed: here.seed.child_u64(b"landmark", key.0) })
    };
    here.products.landmarks().into_iter().flat_map(Table::iter).filter_map(one).collect()
}

/// How a map's ground lies to roads, rivers and places.
struct Lie<'a> {
    t: &'a Terrain,
    road: Vec<f32>,
    river: Vec<f32>,
    place: Vec<f32>,
}

impl<'a> Lie<'a> {
    fn new(t: &'a Terrain, country: &Country) -> Self {
        let (mut lived, mut road) = (vec![false; t.window.len()], vec![false; t.window.len()]);
        country.places.iter().for_each(|p| lived[p.spot.cell] = true);
        country.ways.iter().filter(|w| w.rank == Rank::Road).flat_map(|w| &w.cells).for_each(|&i| road[i] = true);
        let to = |of: &dyn Fn(usize) -> bool| t.window.distance(of);
        Self { t, road: to(&|i| road[i]), river: to(&|i| t.water[i] == Water::River || t.water[i] == Water::Dry && t.flow_m3_s[i] >= RIVER_M3_S), place: to(&|i| lived[i]) }
    }

    /// Of a few spots about `p`, the cell of the one that promises `kind` most by the lie of the
    /// world, which every map tells alike.
    fn look(&self, guide: &Guide<'_>, kind: Stands, p: UnitVec3, seed: Seed) -> Option<usize> {
        let step = 1.0 / guide.radius_km;
        let spot = |n: u64| {
            let s = seed.child_u64(b"spot", n);
            let at = p.travel(360.0 * unit(s.child(b"way")), LOOKS_KM * unit(s.child(b"far")).sqrt() * step);
            let i = self.t.window.cell(at).filter(|&i| self.t.land(i))?;
            let about = (0..8).map(|k| guide.height(at.travel(45.0 * f64::from(k), step))).sum::<f64>() / 8.0;
            let rises = guide.height(at) - about;
            let rises = rises / HILL_M;
            let by = guide.nearest(at).is_some_and(|(km, _)| km <= HOLDS_KM);
            let worth = if kind == Stands::Abbey { f64::from(u8::from(by)) - rises.max(-1.0) } else { rises.min(3.0) + self.holds(i, kind != Stands::RuinedCastle, by) };
            Some((worth, i))
        };
        (0..SPOTS).filter_map(spot).max_by(|a, b| a.0.total_cmp(&b.0)).map(|b| b.1)
    }

    /// The best free ground for `kind` within `km` of cell `i`, and what makes it so.
    fn best(&self, kind: Stands, i: usize, km: f64, taken: &[bool]) -> Option<(usize, &'static str)> {
        let mut best: Option<(f64, usize, &'static str)> = None;
        round(self.t, i, km, |j, far| {
            if !self.t.land(j) || self.t.window.edge(j) || taken[j] {
                return;
            }
            let (worth, why) = match kind {
                Stands::Abbey => (self.quiet(j, self.rises(j)), "quiet valley"),
                Stands::HolyPlace => (-f64::from(self.t.to_water_km[j]), "spring"),
                Stands::Fort => {
                    let (worth, why) = self.strong(j, self.rises(j), true);
                    (worth - f64::from(self.road[j]).min(LOOKS_KM), why)
                }
                _ => self.strong(j, self.rises(j), kind == Stands::Castle),
            };
            let worth = worth - far / km;
            if best.is_none_or(|(b, ..)| worth > b) {
                best = Some((worth, j, why));
            }
        });
        best.map(|(_, j, why)| (j, why))
    }

    /// The highest ground within `km` of cell `i`.
    fn highest(&self, i: usize, km: f64) -> Option<usize> {
        let mut best: Option<usize> = None;
        round(self.t, i, km, |j, _| {
            if self.t.land(j) && best.is_none_or(|b| self.t.height[j] > self.t.height[b]) {
                best = Some(j);
            }
        });
        best
    }

    /// How far cell `i` stands over the ground within a kilometre, m.
    fn rises(&self, i: usize) -> f64 {
        let (mut sum, mut n) = (0.0, 0.0);
        round(self.t, i, 1.0, |j, _| {
            sum += f64::from(self.t.height[j]);
            n += 1.0;
        });
        f64::from(self.t.height[i]) - sum / n
    }

    /// What a road by cell `i` is worth to a castle there, and a river too, if one is `by` it.
    fn holds(&self, i: usize, today: bool, by: bool) -> f64 {
        match (today && f64::from(self.road[i]) <= HOLDS_KM, by) {
            (true, true) => 2.0,
            (true, false) => 0.8,
            (false, true) => 0.5,
            _ => 0.0,
        }
    }

    /// How well a castle on cell `i`, which `rises` over what is about it, would hold the country, and by what: old ones were built
    /// before `today`'s roads.
    fn strong(&self, i: usize, rises: f64, today: bool) -> (f64, &'static str) {
        let near = |to: &[f32]| f64::from(to[i]) <= HOLDS_KM;
        let (road, river) = (today && near(&self.road), near(&self.river));
        let mut above = 0.0_f32;
        if road && !river {
            round(self.t, i, PASS_KM, |j, _| above = above.max(self.t.height[j] - self.t.height[i]));
        }
        let pass = above >= PASS_M;
        let why = match (road, river) {
            (true, true) => "river crossing",
            _ if pass => "pass",
            _ if rises >= HILL_M => "hilltop",
            (true, false) => "road",
            (false, true) => "riverside",
            _ => "lord's land",
        };
        let holds = if pass { 1.5 } else { self.holds(i, today, river) };
        // It lives off the villages under it.
        let fed = 1.0 - f64::from(self.place[i]).min(4.0) / 4.0;
        (holds + (rises / HILL_M).clamp(-1.0, 3.0) + fed, why)
    }

    /// How well cell `i` suits monks: low, level ground by water, away from everyone.
    fn quiet(&self, i: usize, rises: f64) -> f64 {
        let alone = |to: &[f32], km: f64| (f64::from(to[i]) / km).min(1.0);
        let t = self.t;
        2.0 * alone(&self.place, 1.5) + alone(&self.road, 1.5)
            - (rises / HILL_M).clamp(-1.0, 1.0)
            - 2.0 * f64::from(t.to_water_km[i] - 0.3).abs().min(2.0)
            - 8.0 * f64::from(t.slope[i])
            - f64::from(u8::from(t.wet[i]))
    }
}
