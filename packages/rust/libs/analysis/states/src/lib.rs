//! States and their borders, what people believe, and the forts and holy places that come of both.
//!
//! Every town has the ground nearest it by land for its country (`land`). Great towns' rule
//! reaches far, and the countries it holds are a state (`realms`). Faiths go from town to town
//! (`faiths`). Forts stand where roads cross borders, and holy places among the faithful
//! (`landmarks`).

mod faiths;
mod land;
mod landmarks;
mod realms;
mod search;

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_names::{Naming, Style};
use geoforge_people::People;
use geoforge_products::surface::{Faith, Landmark, Living, State};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use land::Land;
use realms::Realm;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct StatesParams {
    /// How far a town of 50,000 holds what it rules, km of level road.
    pub reach_km: f64,
    /// The power of a town's size its reach grows by.
    pub reach_by_size: f64,
    /// How much further off those of another culture are to rule, km.
    pub strangers_km: f64,
    /// What stepping from one culture's land to another's is worth as borders settle, km.
    pub tongues_km: f64,
}

impl Default for StatesParams {
    fn default() -> Self {
        Self { reach_km: 1200.0, reach_by_size: 0.5, strangers_km: 300.0, tongues_km: 200.0 }
    }
}

pub struct States;

impl Generator for States {
    type Params = StatesParams;
    const NAME: &'static str = "states";
    const VERSION: u32 = 3;
    const LAYER: LayerId = LayerId::States;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Elevation, ProductId::Relief, ProductId::Rivers, ProductId::Cultures, ProductId::Technology, ProductId::Population, ProductId::Settlements, ProductId::Roads, ProductId::Passes]
    }
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::States, ProductId::Faiths]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        People::applies(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &StatesParams) -> Result<Products, Error> {
        let land = Land::read(ctx, inputs)?;
        let names = Names::read(ctx, inputs)?;
        let mut all = inputs.clone();
        let mut out = Products::new();
        let mut made = |data: ProductData, all: &mut Products| {
            all.insert(data.clone());
            out.insert(data);
        };
        if inputs.states().is_none() {
            made(ProductData::States(states(&land, p, ctx.seed(ProductId::States), &names)), &mut all);
        }
        if inputs.faiths().is_none() {
            made(ProductData::Faiths(believed(&land, &all, ctx.seed(ProductId::Faiths), &names)), &mut all);
        }
        if inputs.landmarks().is_none() {
            made(ProductData::Landmarks(landmarks(&land, &all, ctx.seed(ProductId::Landmarks), &names)?), &mut all);
        }
        Ok(out)
    }
}

/// How each culture's names sound.
pub struct Names(BTreeMap<Key, Style>);

impl Names {
    /// # Errors
    /// If a culture's namer is no namer.
    pub fn read(ctx: &RunContext<'_>, p: &Products) -> Result<Self, Error> {
        let seed = ctx.seed(ProductId::Settlements);
        let named = p.cultures().map(|p| p.table.iter()).into_iter().flatten().filter(|(_, r)| !r.namer.is_empty());
        named.map(|(k, r)| Ok((k, Style::of(&r.namer, seed.0).map_err(|e| Error::Invalid(format!("the namer of {}: {e}", r.name)))?))).collect::<Result<_, _>>().map(Self)
    }

    /// A word of `culture`'s that is not `used` yet once `told`.
    pub fn word(&self, culture: Option<Key>, seed: Seed, used: &mut BTreeSet<String>, told: impl Fn(&str) -> String) -> String {
        let another = |k: u64| {
            let seed = seed.child_u64(b"name", k).0;
            told(&culture.and_then(|c| self.0.get(&c)).map_or_else(|| geoforge_names::name(seed), |s| s.name(Naming::Word, seed)))
        };
        (0..50).map(another).find(|n| used.insert(n.clone())).unwrap_or_else(|| another(0))
    }
}

/// The states of a world: who rules where, what kind of rule it is, and what it is called.
fn states(land: &Land, p: &StatesParams, seed: Seed, names: &Names) -> Partition<State> {
    let ruler = realms::rule(land, p, seed);
    let whose = realms::borders(land, &ruler, p.tongues_km);
    let mut realms: BTreeMap<u32, (Realm, BTreeSet<Key>)> = BTreeMap::new();
    for (i, &r) in ruler.iter().enumerate() {
        let t = &land.towns[i];
        let (realm, cultures) = realms.entry(r).or_default();
        realm.towns += 1;
        realm.people += t.folk;
        cultures.extend(t.culture);
    }
    // The greatest state of a culture bears its name; the rest are named for their capitals.
    let mut order: Vec<u32> = realms.keys().copied().collect();
    order.sort_by(|a, b| realms[b].0.people.total_cmp(&realms[a].0.people).then(a.cmp(b)));
    let mut bears: BTreeSet<Key> = BTreeSet::new();
    let next = beside(land, &whose);
    let mut colours: BTreeMap<u32, [u8; 3]> = BTreeMap::new();
    let mut table = Table::default();
    for r in order {
        let town = &land.towns[r as usize];
        let culture = town.culture.and_then(|c| land.cultures.table.get(c));
        let (mut realm, cultures) = realms.remove(&r).unwrap_or_default();
        realm.cultures = cultures.len();
        realm.capital = town.row.people;
        realm.technology = f64::from(land.technology[town.cell as usize]);
        realm.herding = culture.is_some_and(|c| c.living == Living::Herding);
        realm.port = town.row.stands.iter().any(|s| s == "harbour" || s == "river mouth");
        let own = seed.child_u64(b"state", town.key.0);
        let first = realm.towns > 1 && town.culture.is_some_and(|c| bears.insert(c));
        let name = culture.filter(|_| first).map_or_else(|| town.row.name.clone(), |c| c.name.clone());
        let about: Vec<[u8; 3]> = next.get(&r).into_iter().flatten().filter_map(|o| colours.get(o).copied()).collect();
        let color = unlike(&about, own);
        colours.insert(r, color);
        let name = if name.is_empty() { names.word(town.culture, own, &mut BTreeSet::new(), str::to_owned) } else { name };
        table.rows.insert(town.key, State { name, color, rule: realms::kind(&realm, own).into(), capital: Some(town.key) });
    }
    let owner = whose.iter().map(|w| w.map_or(0, |w| land.towns[w as usize].key.0 as u32)).collect();
    let mut made = Partition { owner: Field::from_values(land.grid.spec(), owner), table };
    made.prune();
    made
}

/// The states that touch each.
fn beside(land: &Land, whose: &[Option<u32>]) -> BTreeMap<u32, BTreeSet<u32>> {
    let mut next: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    for a in land.grid.cells() {
        let Some(x) = whose[a as usize] else { continue };
        for y in land.grid.neighbors(a).iter().filter_map(|b| whose[b as usize]).filter(|&y| y != x) {
            next.entry(x).or_default().insert(y);
        }
    }
    next
}

/// Of a few colours, the one least like any of `about`.
fn unlike(about: &[[u8; 3]], seed: Seed) -> [u8; 3] {
    let tried = (0..12u64).map(|k| {
        let u = |label: &[u8]| unit(seed.child_u64(label, k));
        hsl(u(b"hue"), 0.35 + 0.35 * u(b"strong"), 0.45 + 0.3 * u(b"light"))
    });
    let off = |c: &[u8; 3]| about.iter().map(|o| c.iter().zip(o).map(|(a, b)| (i32::from(*a) - i32::from(*b)).pow(2)).sum::<i32>()).min().unwrap_or(0);
    tried.max_by_key(off).unwrap_or([128; 3])
}

/// A colour by its hue, strength and lightness, each from 0 to 1.
fn hsl(hue: f64, strong: f64, light: f64) -> [u8; 3] {
    let reach = strong * light.min(1.0 - light);
    [0.0, 8.0, 4.0].map(|n: f64| {
        let k = (n + 12.0 * hue).rem_euclid(12.0);
        (255.0 * (light - reach * (k - 3.0).min(9.0 - k).clamp(-1.0, 1.0))).round() as u8
    })
}

/// What people believe on every cell where anyone lives.
fn believed(land: &Land, p: &Products, seed: Seed, names: &Names) -> Partition<Faith> {
    let state = |c: Cell| p.states().and_then(|s| s.owner_of(c));
    // A town no state holds is its own.
    let keys: BTreeMap<Key, u32> = land.towns.iter().enumerate().rev().filter_map(|(i, t)| Some((state(t.cell)?, i as u32))).collect();
    let ruler: Vec<u32> = land.towns.iter().enumerate().map(|(i, t)| state(t.cell).and_then(|s| keys.get(&s).copied()).unwrap_or(i as u32)).collect();
    let founders = faiths::founders(land, &ruler, seed);
    let holds = faiths::spread(land, &founders, &ruler, seed);
    let mut table = Table::default();
    // The old ways go by the first culture of each family that holds land.
    let mut old: BTreeMap<&str, Key> = BTreeMap::new();
    for (k, c) in land.cultures.table.iter() {
        let root = old.entry(&c.family).or_insert(k);
        if c.name == c.family {
            *root = k;
        }
    }
    for (family, k) in &old {
        if let Some(c) = land.cultures.table.get(*k) {
            table.rows.insert(*k, Faith { name: format!("{family} old ways"), color: c.color, spreads: false, hearth: c.hearth, years: c.years });
        }
    }
    let after = table.max_key().0 + 1;
    let mut used = BTreeSet::new();
    let mut about = Vec::new();
    for (i, &f) in founders.iter().enumerate() {
        let (t, own) = (&land.towns[f as usize], seed.child_u64(b"faith", land.towns[f as usize].key.0));
        let color = unlike(&about, own);
        about.push(color);
        let name = names.word(t.culture, own, &mut used, |w| format!("Way of {w}"));
        // The great ones of 1500 were some 900 to 2000 years old.
        let years = (900.0 + 1600.0 * unit(own.child(b"years"))).round();
        table.rows.insert(Key(after + i as u64), Faith { name, color, spreads: true, hearth: UnitVec3::from_lat_lon(t.row.lat_deg, t.row.lon_deg), years });
    }
    let of = |founder: u32| founders.iter().position(|&f| f == founder).map(|i| Key(after + i as u64));
    let owner = land.grid.cells().map(|c| {
        let i = c as usize;
        let old = || old.get(land.family(land.cultures.owner_of(c))?).copied();
        let won = land.country[i].and_then(|t| holds[t as usize]).and_then(of);
        let anyone = !land.sea[i] && land.people[i] > 0.0;
        won.or_else(old).filter(|_| anyone).map_or(0, |k| k.0 as u32)
    });
    let mut made = Partition { owner: Field::from_values(land.grid.spec(), owner.collect()), table };
    made.prune();
    made
}

/// The forts and holy places, each named in the tongue of those who live about it.
fn landmarks(land: &Land, p: &Products, seed: Seed, names: &Names) -> Result<Table<Landmark>, Error> {
    let (states, faiths) = (p.states().ok_or(Error::MissingInput(ProductId::States))?, p.faiths().ok_or(Error::MissingInput(ProductId::Faiths))?);
    let roads = p.roads().ok_or(Error::MissingInput(ProductId::Roads))?;
    let forts = landmarks::forts(land, roads, p.passes(), &|c| states.owner_of(c)).into_iter().map(|s| ("fort", s, 0.0));
    let holy = landmarks::holy(land, p, &|c| faiths.owner_of(c), seed).into_iter().map(|(s, serves)| ("holy place", s, serves));
    let mut used = BTreeSet::new();
    let rows = forts.chain(holy).enumerate().map(|(i, (kind, s, serves))| {
        let at = s.at.to_lat_lon();
        let own = seed.child(kind.as_bytes()).child_u64(b"landmark", u64::from(s.cell));
        let name = names.word(land.cultures.owner_of(s.cell), own, &mut used, |w| match (kind, s.stands) {
            ("fort", _) => format!("Fort {w}"),
            (_, "mountain") => format!("Mount {w}"),
            (_, "spring") => format!("{w} Spring"),
            _ => format!("Shrine of {w}"),
        });
        let hundredths = |v: f64| (v * 100.0).round() / 100.0;
        let fort = kind == "fort";
        let row = Landmark {
            name,
            kind: kind.into(),
            lat_deg: hundredths(at.lat_deg),
            lon_deg: hundredths(at.lon_deg),
            stands: s.stands.into(),
            state: fort.then_some(s.whose),
            faith: (!fort).then_some(s.whose),
            serves: serves.round(),
        };
        (Key(i as u64 + 1), row)
    });
    Ok(Table { rows: rows.collect() })
}

/// A state painted where none was, ruled from the greatest town in it.
#[must_use]
pub fn painted_state(p: &Products, grid: &dyn Grid, cells: &[Cell], seed: Seed) -> State {
    let own: BTreeSet<Cell> = cells.iter().copied().collect();
    let within = |lat, lon| own.contains(&grid.locate(UnitVec3::from_lat_lon(lat, lon)));
    let towns = p.settlements().into_iter().flat_map(Table::iter).filter(|(_, t)| within(t.lat_deg, t.lon_deg));
    let capital = towns.max_by(|a, b| a.1.people.total_cmp(&b.1.people).then(b.0.cmp(&a.0)));
    State { name: capital.map_or_else(|| geoforge_names::name(seed.0), |c| c.1.name.clone()), color: unlike(&[], seed), rule: "kingdom".into(), capital: capital.map(|c| c.0) }
}

/// A faith painted where none was, begun in the middle of its land.
#[must_use]
pub fn painted_faith(hearth: UnitVec3, seed: Seed) -> Faith {
    Faith { name: format!("Way of {}", geoforge_names::name(seed.0)), color: unlike(&[], seed), spreads: true, hearth, years: 1000.0 }
}

/// What a state is called in full.
#[must_use]
pub fn titled(s: &State) -> String {
    match s.rule.as_str() {
        "" => s.name.clone(),
        "city-state" | "khanate" | "chiefdom" => format!("{} {}", s.name, s.rule),
        rule => format!("{}{} of {}", rule[..1].to_uppercase(), &rule[1..], s.name),
    }
}

/// A normal draw for `key`.
fn normal(seed: Seed, key: u64) -> f64 {
    let u = |label: &[u8]| unit(seed.child_u64(label, key)).max(1e-300);
    (-2.0 * u(b"r").ln()).sqrt() * (std::f64::consts::TAU * u(b"a")).cos()
}
