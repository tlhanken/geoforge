//! People: what they can do, and how many live where.
//!
//! **Who** ([`homelands`], [`spread`], [`cultures`]): peoples begin at homelands, some thousands
//! of years ago, and spread, fastest over ground like that they know. As they go they part into
//! cultures, one family from each homeland.
//!
//! **What they can do** ([`technology`]) is a dial and not a date: tribal, ancient, medieval,
//! industrial, modern and beyond, with everything between, the same for a whole world, set
//! for each homeland or painted place by place.
//!
//! **How many** follows from what the land feeds ([`land`]) people who can do that much, from how
//! long they have been there to fill it, and from how full it is for no reason a map shows.
//! Lands as good as each other do not hold as many: that is drawn, seeded, as broad regions
//! that prospered or did not, and within them neighbours that differ as those on Domesday's
//! map do.
//!
//! **Where herders go** ([`herds`]) through the year is worked out from all that when it is asked for.

pub mod cultures;
pub mod herds;
pub mod homelands;
pub mod kinds;
pub mod land;
pub mod namers;
pub mod spread;
pub mod technology;

use cultures::Peoples;
use geoforge_analysis::ground::{Ground, READS};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition};
use geoforge_products::surface::{Culture, Living};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::noise::TerrainNoise;
use homelands::Homeland;
use kinds::{Kind, Own};
use land::Gives;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use spread::{Country, Land, Start};
use std::collections::HashMap;
use technology::{MEANS, Means};

/// The spread of the logarithm of fullness between regions, time apart, and between neighbours.
const REGIONS: f64 = 0.97;
const NEIGHBOURS: f64 = 0.5;
/// How far apart regions and neighbours prosper alike, km from crest to crest.
const REGION_KM: f64 = 3000.0;
const NEIGHBOUR_KM: f64 = 150.0;
/// A region holds no more than this many times what its land feeds.
const FULLEST: f64 = 1.6;
/// The share of a land its first comers fill, and how fast they grow after, a year: fitted to the
/// countries of 1500 by how long the model has them settled. After 1000 to 2000 years they held 3%
/// of what they could feed, after 4000 to 5000 43%, after 5000 and more 55 to 90%.
const FEW: f64 = 0.0085;
const GROWS: f64 = 0.0013;
/// How unevenly peoples get on for no reason a map shows, and over what distance, km.
const GOING: f64 = 0.8;
const GOING_KM: f64 = 1200.0;
/// The youngest farming people drawn is this share of the oldest's age: maize, rice and wheat
/// were all first sown within some 5000 years of each other.
const YOUNGEST: f64 = 0.5;
/// Herding peoples begin this far through the world's past from now, and hunters this many times
/// as long ago as farmers.
const HERDING: f64 = 0.5;
const HUNTERS_FIRST: f64 = 2.0;
/// What a people half as old as the oldest lacks of what that one can do beyond the tribal is half
/// this share, and what a land just reached lacks of its people's this.
const YOUNGER_LAGS: f64 = 0.6;
const FRONTIER_LAGS: f64 = 0.4;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PeopleParams {
    /// What the world's peoples can do, from 1 (tribal) to 6 (beyond); 3 is about 1300.
    pub technology: f64,
    /// How many years ago the oldest people began.
    pub years: f64,
    /// How many homelands of farmers are drawn, of herders, and of hunters, who came first;
    /// Earth's farming began in some eight places.
    pub homelands: u32,
    pub herders: u32,
    pub hunters: u32,
    /// How far younger peoples and new lands lag behind what the world can do: 1 as a rule, 0 not
    /// at all. Homelands set by hand do not lag.
    pub lag: f64,
    /// How far a culture reaches from its hearth over good ground, km.
    pub breadth_km: f64,
    /// How full the middling region is once long settled, against what its land feeds.
    pub settled: f64,
    /// How much regions differ in fullness beyond what their land and past explain: 1 as on
    /// Earth, 0 not at all.
    pub luck: f64,
    /// The naming styles its peoples' names are drawn from, by name or as text; all there are if
    /// empty.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub namers: Vec<String>,
    /// What each whole step of technology means.
    pub steps: [Means; 6],
    /// The homelands, set by hand; none are drawn if there are any here.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub peoples: Vec<Homeland>,
    /// The kinds of people there are beside humans: a universe's files of peoples add them.
    pub kinds: Vec<Kind>,
}

impl Default for PeopleParams {
    fn default() -> Self {
        Self {
            technology: 3.0,
            years: 10_000.0,
            homelands: 8,
            herders: 3,
            hunters: 2,
            lag: 1.0,
            breadth_km: 2500.0,
            settled: 0.7,
            luck: 1.0,
            namers: Vec::new(),
            steps: MEANS,
            peoples: Vec::new(),
            kinds: Vec::new(),
        }
    }
}

pub struct People;

impl Generator for People {
    type Params = PeopleParams;
    const NAME: &'static str = "people";
    const VERSION: u32 = 9;
    const LAYER: LayerId = LayerId::People;

    fn needs() -> &'static [ProductId] {
        &READS
    }
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::Cultures, ProductId::SettledYears, ProductId::Technology]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::breathable(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &PeopleParams) -> Result<Products, Error> {
        let spec = ctx.grid.spec();
        let g = Ground::read(inputs, ctx.grid, ctx.body).ok_or(Error::MissingInput(ProductId::Biome))?;
        let relief = inputs.relief().ok_or(Error::MissingInput(ProductId::Relief))?;
        let gives = land::all(&g, inputs)?;
        let biomes = inputs.biome().ok_or(Error::MissingInput(ProductId::Biome))?;
        let own = p.kinds.iter().map(|k| k.land(&g, biomes.table.rows.values().map(|b| b.slug.as_str()))).collect::<Result<Vec<Own>, _>>()?;
        let mut out = Products::new();

        let (cultures, settled) = match (inputs.cultures(), inputs.settled_years()) {
            (Some(c), Some(y)) => (c.clone(), y.clone()),
            (given, years) => {
                let (made, first) = spread_out(ctx, &g, relief, &gives, &own, p)?;
                let cultures = given.cloned().unwrap_or(made);
                let years = years.cloned().unwrap_or_else(|| Field::from_values(spec, first.iter().enumerate().map(|(c, &y)| since(&cultures, c, y)).collect()));
                (cultures, years)
            }
        };
        let technology = inputs.technology().cloned().unwrap_or_else(|| {
            let of = |c| cultures.row_at(c).map_or(p.technology, |r| r.technology).clamp(technology::LEAST, technology::MOST) as f32;
            Field::from_values(spec, ctx.grid.cells().map(of).collect())
        });
        if inputs.population().is_none() {
            let full = fullness(ctx.grid, ctx.radius_km(), ctx.seed(ProductId::Population), p);
            // Of a kind the files no longer tell of there are as many as of humans.
            let kinds: HashMap<&str, &Own> = p.kinds.iter().map(|k| k.id.as_str()).zip(&own).collect();
            let people = (0..g.len())
                .into_par_iter()
                .map(|c| {
                    let since = f64::from(settled.values[c]);
                    let row = cultures.row_at(c as Cell);
                    let means = technology::means(&p.steps, f64::from(technology.values[c]));
                    if since <= 0.0 {
                        return 0.0;
                    }
                    let humans = gives[c].keeps(row.map_or(Living::Farming, |r| r.living), &means);
                    let keeps = row.and_then(|r| kinds.get(r.kind.as_deref()?)).map_or(humans, |own| own.keeps(c, humans));
                    (keeps * full[c] * filled(since)) as f32
                })
                .collect();
            out.insert(ProductData::Population(Field::from_values(spec, people)));
        }
        for made in [ProductData::Cultures(cultures), ProductData::SettledYears(settled), ProductData::Technology(technology)] {
            if !inputs.contains(made.id()) {
                out.insert(made);
            }
        }
        Ok(out)
    }
}

/// Years since people came to `c`, `first` by the spread: a culture painted where no one had come
/// has been there half its age, and where none is painted there is nobody.
fn since(cultures: &Partition<Culture>, c: usize, first: f64) -> f32 {
    match cultures.row_at(c as Cell) {
        Some(_) if first > 0.0 => first as f32,
        Some(r) => (0.5 * r.years) as f32,
        None => 0.0,
    }
}

/// How much of a land its people have filled after `years` there, from the few who came first.
fn filled(years: f64) -> f64 {
    1.0 / (1.0 + (1.0 / FEW - 1.0) * (-GROWS * years).exp())
}

/// Peoples spread from their homelands and parted into cultures; and the years since anyone came
/// to each cell.
fn spread_out(ctx: &RunContext<'_>, g: &Ground<'_>, relief: &Field<f32>, gives: &[Gives], own: &[Own], p: &PeopleParams) -> Result<(Partition<Culture>, Vec<f64>), Error> {
    let radius_km = ctx.radius_km();
    let seed = ctx.seed(ProductId::Cultures);
    let country: Vec<Country> = (0..g.len()).into_par_iter().map(|c| land::country(g, c)).collect();
    let noise = TerrainNoise::new(seed.child(b"going").0);
    let going: Vec<f64> = (0..g.len()).into_par_iter().map(|c| (GOING * noise.fbm(ctx.grid.center(c as Cell), radius_km / GOING_KM, 4)).exp()).collect();
    let shore = distance_field(ctx.grid, ctx.grid.cells().filter(|&c| !g.sea[c as usize]), f64::INFINITY, |_| true);
    let shore_km: Vec<f64> = shore.into_iter().map(|d| d * radius_km).collect();
    let land = Land { grid: ctx.grid, radius_km, sea: &g.sea, relief_m: &relief.values, country: &country, gives, steps: &p.steps, shore_km: &shore_km, going: &going, kinds: own };
    let by_hand = !p.peoples.is_empty();
    let kind_of = |id: &str| p.kinds.iter().position(|k| k.id == id).ok_or_else(|| Error::Invalid(format!("a homeland's kind is {id:?}, and no file of peoples tells of it")));
    let given: Vec<(Start, Option<&Homeland>)> = if by_hand {
        let kinds = p.peoples.iter().map(|h| h.kind.as_deref().map(kind_of).transpose()).collect::<Result<Vec<_>, _>>()?;
        p.peoples.iter().zip(kinds).filter_map(|(h, kind)| Some((homelands::placed(&land, h, kind, p.technology)?, Some(h)))).collect()
    } else {
        first_peoples(&land, p, seed).into_iter().map(|s| (s, None)).collect()
    };
    let named = seed.child(b"namers");
    let count = |kind| given.iter().filter(|(s, _)| s.kind == kind).count();
    let mut humans = namers::dealt(&p.namers, count(None), named)?.into_iter();
    let mut others = p.kinds.iter().enumerate().map(|(i, k)| Ok(namers::dealt(&k.namers, count(Some(i)), named.child(k.id.as_bytes()))?.into_iter())).collect::<Result<Vec<_>, Error>>()?;
    let styles = given
        .iter()
        .filter_map(|(s, h)| Some((h, s.kind.map_or(&mut humans, |k| &mut others[k]).next()?)))
        .map(|(h, drawn)| h.and_then(|h| h.namer.as_deref()).map_or(Ok(drawn), |own| geoforge_names::Style::of(own, named.0).map_err(|e| Error::Invalid(format!("a homeland's namer: {e}")))))
        .collect::<Result<_, Error>>()?;
    let names = given.iter().map(|(_, h)| h.and_then(|h| h.name.clone())).collect();
    let starts = given.into_iter().map(|g| g.0).collect::<Vec<_>>();
    let kinds = starts.iter().map(|s| s.kind.map(|k| p.kinds[k].id.clone())).collect();
    let settled = land.settle(&starts);
    let peoples = Peoples { starts, names, kinds, styles, breadth_km: p.breadth_km, lag: if by_hand { 0.0 } else { FRONTIER_LAGS * p.lag } };
    Ok((cultures::cultures(&land, &settled, &peoples, seed), settled.first))
}

/// What a people `age` times as old as the oldest can do today.
fn younger(p: &PeopleParams, age: f64) -> f64 {
    1.0 + (p.technology - 1.0) * (1.0 - p.lag * YOUNGER_LAGS * (1.0 - age))
}

/// The peoples a world draws: farmers, the first as old as the world's peoples are said to be;
/// herders, who came later; hunters, who were there before them all; and every other kind of people.
fn first_peoples(land: &Land<'_>, p: &PeopleParams, seed: Seed) -> Vec<Start> {
    let farmers = |i: usize, u: f64| {
        let age = if i == 0 { 1.0 } else { YOUNGEST + (1.0 - YOUNGEST) * u };
        (p.years * age, younger(p, age))
    };
    let herders = |_: usize, u: f64| {
        let age = HERDING + 0.1 * u;
        (p.years * age, younger(p, age))
    };
    let of = |living, count: u32, beginning: &dyn Fn(usize, f64) -> (f64, f64), label: &[u8]| homelands::drawn(land, (living, None), count as usize, beginning, seed.child(label));
    let mut all = of(Living::Farming, p.homelands, &farmers, b"farmers");
    all.extend(of(Living::Herding, p.herders, &herders, b"herders"));
    all.extend(of(Living::Hunting, p.hunters, &|_, _| (p.years * HUNTERS_FIRST, technology::LEAST), b"hunters"));
    for (i, k) in p.kinds.iter().enumerate() {
        let beginning = |_: usize, u: f64| {
            let (years, technology) = match k.living {
                Living::Farming => farmers(1, u),
                Living::Herding => herders(0, u),
                Living::Hunting => (p.years * HUNTERS_FIRST, technology::LEAST),
            };
            (years, k.technology.unwrap_or(technology))
        };
        all.extend(homelands::drawn(land, (k.living, Some(i)), k.homelands as usize, beginning, seed.child(b"kind").child(k.id.as_bytes())));
    }
    all
}

/// How full each place is, against what its land feeds.
fn fullness(grid: &dyn Grid, radius_km: f64, seed: Seed, p: &PeopleParams) -> Vec<f64> {
    let spread = |name: &[u8], km: f64, octaves: u32| {
        let noise = TerrainNoise::new(seed.child(name).0);
        let v: Vec<f64> = (0..grid.len()).into_par_iter().map(|c| noise.fbm(grid.center(c as Cell), radius_km / km, octaves)).collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        let sd = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / v.len() as f64).sqrt().max(1e-9);
        v.into_iter().map(|x| (x - mean) / sd).collect::<Vec<f64>>()
    };
    let (regions, neighbours) = (spread(b"regions", REGION_KM, 3), spread(b"neighbours", NEIGHBOUR_KM, 2));
    // Neighbours' luck moves people about and makes none.
    let even = (0.5 * (p.luck * NEIGHBOURS).powi(2)).exp();
    regions.iter().zip(neighbours).map(|(r, n)| (p.settled * (p.luck * REGIONS * r).exp()).min(FULLEST.max(p.settled)) * (p.luck * NEIGHBOURS * n).exp() / even).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-TECHNOLOGY-003"))]
    fn younger_peoples_lag() {
        let of = |technology, lag| {
            let p = PeopleParams { technology, lag, ..PeopleParams::default() };
            (younger(&p, 1.0), younger(&p, 0.5))
        };
        assert_eq!(of(3.0, 0.0), (3.0, 3.0));
        assert_eq!(of(3.0, 1.0), (3.0, 2.4));
        assert_eq!(of(1.0, 1.0), (1.0, 1.0), "there is nothing to lack");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-006"))]
    fn land_fills_with_time() {
        assert!(filled(100.0) < 0.02 && (0.3..0.7).contains(&filled(3700.0)) && filled(9000.0) > 0.99);
        assert!((0..100).all(|k| filled(f64::from(k + 1) * 100.0) > filled(f64::from(k) * 100.0)));
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-POPULATION-002"))]
    fn fullness_is_drawn_about_its_middle() {
        let grid = GridSpec::Equirect { width: 256, height: 128 }.build().unwrap();
        let draw = |seed, p: &PeopleParams| fullness(&grid, 6371.0, Seed(seed), p);
        let p = PeopleParams::default();
        let (a, b) = (draw(1, &p), draw(2, &p));
        assert!(a == draw(1, &p) && a != b, "the same each time, another for another world");
        let mut sorted = a.clone();
        sorted.sort_by(f64::total_cmp);
        let share = |s: f64| sorted[(s * sorted.len() as f64) as usize];
        assert!((0.45..0.85).contains(&share(0.5)) && share(0.1) < 0.35 && share(0.9) > 0.9, "{} {} {}", share(0.1), share(0.5), share(0.9));
        assert!(draw(1, &PeopleParams { luck: 0.0, settled: 1.0, ..p }).iter().all(|&f| (f - 1.0).abs() < 1e-12), "no luck, all full");
    }
}
