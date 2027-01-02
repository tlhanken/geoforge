//! Which animals live where in a world. Every kind begins somewhere that suits it and spreads over
//! ground that does, until the sea, ground that does not feed it or another with its way of life
//! stops it. So two lands with one climate have animals of their own.
//!
//! The kinds are data ([`kinds`]): Earth's, and any a world adds.

mod ground;
pub mod kinds;
mod living;
mod spread;

pub use geoforge_products::surface::Season;
pub use ground::SEAS;
pub use living::{Living, Presence};

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec, components, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::Table;
use geoforge_products::creatures::{Abundance, Creature, Kind, Moves, RoamsHow, Runs, runs};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::noise::TerrainNoise;
use ground::Ground;
use kinds::KindFile;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The grid kinds spread over is no finer than this, cells round the equator.
const WIDEST: u32 = 720;
/// How far a kind gets from where it began, km, unless its file says.
const SPREADS_KM: f64 = 16_000.0;
/// What a kind had to come before it was at home where it began, km: it evens out arrivals close by.
const HEAD_START_KM: f64 = 300.0;
/// A kind seldom begins where another with its way of life has come, this often for 1 elsewhere.
const CROWDED: f64 = 0.02;

/// Ground higher than this is the harder to cross the higher it is, m.
const HIGH_M: f32 = 1000.0;
/// How uneven the ways are, doublings, and how many times round a radius that changes.
const LUCK: f64 = 1.6;
const LUCK_TURNS: f64 = 6.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct CreaturesParams {
    /// How many kinds of each group a land has at least, where its climate has that many.
    pub at_least: BTreeMap<String, u32>,
    /// The same for a sea.
    pub at_least_at_sea: BTreeMap<String, u32>,
    /// Land or sea this large with fewer gets another, km².
    pub land_km2: f64,
    /// Kinds added to Earth's, or changed, file by file. Those of the universe's `creatures`
    /// folder come after these.
    pub added: Vec<KindFile>,
}

impl Default for CreaturesParams {
    fn default() -> Self {
        let at_least = [("hunter", 3), ("grazer", 3), ("small", 2), ("bird", 5), ("reptile", 1), ("fish", 1)];
        let at_sea = [("sea beast", 3), ("fish", 2), ("bird", 1)];
        let by_group = |of: &[(&str, u32)]| of.iter().map(|&(g, n)| (g.to_string(), n)).collect();
        Self { at_least: by_group(&at_least), at_least_at_sea: by_group(&at_sea), land_km2: 2e5, added: Vec::new() }
    }
}

pub struct Creatures;

impl Generator for Creatures {
    type Params = CreaturesParams;
    const NAME: &'static str = "creatures";
    const VERSION: u32 = 2;
    const LAYER: LayerId = LayerId::Creatures;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Biome, ProductId::Temperature, ProductId::TemperatureRange, ProductId::Elevation]
    }

    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::breathable(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &CreaturesParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.creatures().is_none() {
            out.insert(ProductData::Creatures(live(ctx, inputs, p, &BTreeMap::new())?));
        }
        Ok(out)
    }
}

/// A kind's key, the same in every world.
#[must_use]
pub fn key_of(id: &str) -> Key {
    Key(Seed(0).child(id.as_bytes()).0 >> 1)
}

/// The animals of a world. Those with `homes` (latitude and longitude) begin there, and the rest
/// where their luck has it; with any given, no kind begins a second time.
///
/// # Errors
/// If a kind does not hold up, or the world has no climate or biomes yet.
pub fn live(ctx: &RunContext<'_>, inputs: &Products, p: &CreaturesParams, homes: &BTreeMap<String, [f64; 2]>) -> Result<Table<Creature>, Error> {
    let kinds = kinds::all(&p.added)?;
    let coarse = coarse(ctx.grid)?;
    let ground = Ground::of(inputs, ctx.grid, &coarse, ctx.body)?;
    let seed = ctx.root_seed.for_product(ProductId::Creatures, Key(0));
    let world = World { grid: &coarse, ground: &ground, km: ctx.radius_km(), seed, toil: toil(&coarse, &ground, seed) };
    let mut sorts: BTreeMap<(&str, &str), Vec<Spreading>> = BTreeMap::new();
    for kind in &kinds {
        sorts.entry((&kind.group, &kind.niche)).or_default().push(world.ready(kind));
    }
    let mut niches: Vec<Vec<Spreading>> = sorts.into_values().collect();
    niches.par_iter_mut().for_each(|n| world.begin(n, homes));
    if homes.is_empty() {
        let mut groups: BTreeMap<&str, Vec<Vec<Spreading>>> = BTreeMap::new();
        for n in niches {
            groups.entry(&n[0].kind.group).or_default().push(n);
        }
        groups.par_iter_mut().for_each(|(group, n)| {
            for (at_sea, least) in [(false, &p.at_least), (true, &p.at_least_at_sea)] {
                world.fill(n, at_sea, least.get(*group).copied().unwrap_or(0), p.land_km2);
            }
        });
        niches = groups.into_values().flatten().collect();
    }
    let on: Vec<Cell> = ctx.grid.cells().into_par_iter().map(|c| coarse.locate(ctx.grid.center(c))).collect();
    let rows = niches.par_iter().flat_map(|n| world.settled(n, &on)).collect::<Vec<_>>();
    Ok(Table { rows: rows.into_iter().map(|c| (key_of(&c.kind.id), c)).collect() })
}

fn coarse(grid: &dyn Grid) -> Result<AnyGrid, Error> {
    match grid.spec() {
        GridSpec::Equirect { width, .. } if width > WIDEST => GridSpec::Equirect { width: WIDEST, height: WIDEST / 2 }.build(),
        own => own.build(),
    }
}

/// How many kilometres one is worth: more over high ground, for those that walk, and a little more
/// here than there for all, as luck has it.
fn toil(grid: &AnyGrid, ground: &Ground, seed: Seed) -> [Vec<f32>; 2] {
    let noise = TerrainNoise::new(seed.child(b"toil").value());
    let luck: Vec<f32> = grid.cells().into_par_iter().map(|c| (LUCK * noise.fbm(grid.center(c), LUCK_TURNS, 4)).exp2() as f32).collect();
    let climbs = |m: f32| 1.0 + (m - HIGH_M).max(0.0) / HIGH_M;
    let walked = luck.iter().zip(&ground.elevation_m).map(|(l, &m)| l * climbs(m)).collect();
    [luck, walked]
}

/// A kind on its way over the world.
struct Spreading<'a> {
    kind: &'a Kind,
    suits: Vec<Option<Abundance>>,
    bears: Vec<f64>,
    homes: Vec<Cell>,
    /// How far it has come to each cell, km.
    come: Vec<f32>,
}

impl Spreading<'_> {
    fn lives(&self, c: usize) -> bool {
        self.suits[c].is_some() && self.come[c].is_finite()
    }
}

struct World<'a> {
    grid: &'a AnyGrid,
    ground: &'a Ground,
    km: f64,
    seed: Seed,
    /// How many kilometres each is worth to those that fly or swim, and to those that walk.
    toil: [Vec<f32>; 2],
}

impl World<'_> {
    fn ready<'a>(&self, kind: &'a Kind) -> Spreading<'a> {
        Spreading { suits: self.ground.suits(kind), bears: self.ground.bears(kind), homes: Vec::new(), come: vec![f32::INFINITY; self.grid.len()], kind }
    }

    fn luck(&self, kind: &Kind, label: &[u8], n: usize) -> f64 {
        unit(self.seed.child(kind.id.as_bytes()).child_u64(label, n as u64))
    }

    fn goes(&self, s: &mut Spreading<'_>, home: Cell) {
        let limit = s.kind.spreads_km.unwrap_or(SPREADS_KM);
        let come = spread::spread(self.grid, self.km, home, (&s.suits, &s.bears, &self.toil[usize::from(s.kind.moves == Moves::Walks)]), limit);
        s.come.iter_mut().zip(come).for_each(|(a, b)| *a = a.min(b));
        s.homes.push(home);
    }

    /// Somewhere among the cells `worth` something, the likelier the more they are.
    fn somewhere(&self, worth: impl Fn(usize) -> f64, luck: f64) -> Option<Cell> {
        let all: f64 = (0..self.grid.len()).map(&worth).sum();
        let mut left = luck * all;
        (all > 0.0).then(|| {
            let found = (0..self.grid.len()).filter(|&c| worth(c) > 0.0).find(|&c| {
                left -= worth(c);
                left <= 0.0
            });
            found.unwrap_or_default() as Cell
        })
    }

    /// How good a cell is to begin in: a kind seldom does where it is rare.
    fn worth(&self, s: &Spreading<'_>, c: usize) -> f64 {
        s.suits[c].map_or(0.0, |a| share(a).powi(2) * self.ground.area_km2[c])
    }

    /// One after another, those of one way of life each begin where it suits them, and rather
    /// where no other has come.
    fn begin(&self, niche: &mut [Spreading<'_>], homes: &BTreeMap<String, [f64; 2]>) {
        let mut order: Vec<usize> = (0..niche.len()).collect();
        order.sort_by(|&a, &b| self.luck(niche[a].kind, b"turn", 0).total_cmp(&self.luck(niche[b].kind, b"turn", 0)));
        let mut taken = vec![false; self.grid.len()];
        for i in order {
            let s = &niche[i];
            let home = match homes.get(&s.kind.id) {
                Some(&at) => self.nearest(ground::cell_at(self.grid, at), |c| s.suits[c].is_some()),
                None if homes.is_empty() => self.somewhere(|c| self.worth(s, c) * if taken[c] { CROWDED } else { 1.0 }, self.luck(s.kind, b"home", 0)),
                None => None,
            };
            if let Some(home) = home {
                self.goes(&mut niche[i], home);
                taken.iter_mut().zip(&niche[i].come).for_each(|(t, c)| *t |= c.is_finite());
            }
        }
    }

    fn nearest(&self, from: Cell, suits: impl Fn(usize) -> bool) -> Option<Cell> {
        let here = self.grid.center(from);
        self.grid.cells().filter(|&c| suits(c as usize)).min_by(|&a, &b| here.angle_to(self.grid.center(a)).total_cmp(&here.angle_to(self.grid.center(b))))
    }

    /// Give lands, or seas, with fewer than `want` kinds of a group more of them: cousins of those that live
    /// elsewhere, each from a home of its own.
    fn fill(&self, niches: &mut [Vec<Spreading<'_>>], at_sea: bool, want: u32, land_km2: f64) {
        let n = self.grid.len();
        let could = |s: &Spreading<'_>, c: usize| self.ground.is_sea(c) == at_sea && s.suits[c].is_some();
        let mut lacks: Vec<u32> = (0..n).into_par_iter().map(|c| want.min(niches.iter().filter(|k| k.iter().any(|s| could(s, c))).count() as u32)).collect();
        let has = |k: &[Spreading<'_>], c: usize| k.iter().any(|s| s.lives(c));
        for (c, lack) in lacks.iter_mut().enumerate() {
            *lack = lack.saturating_sub(niches.iter().filter(|k| has(k, c)).count() as u32);
        }
        loop {
            let cells: Vec<Cell> = self.grid.cells().filter(|&c| lacks[c as usize] > 0).collect();
            let lands = components(self.grid, &cells, |c| lacks[c as usize] > 0);
            let area = |cells: &[Cell]| cells.iter().map(|&c| self.ground.area_km2[c as usize]).sum::<f64>();
            let Some(land) = lands.into_iter().max_by(|a, b| area(a).total_cmp(&area(b))).filter(|l| area(l) >= land_km2) else { return };
            // Who would have the most of it, the less often it has begun already.
            let gain = |k: &[Spreading<'_>], s: &Spreading<'_>| {
                let room: f64 = land.iter().map(|&c| c as usize).filter(|&c| !has(k, c)).map(|c| self.worth(s, c)).sum();
                room * (0.5 + 0.5 * self.luck(s.kind, b"again", s.homes.len())) / ((1 + s.homes.len()) as f64).powi(2)
            };
            let best = niches.iter().enumerate().flat_map(|(i, k)| k.iter().enumerate().map(move |(j, s)| (i, j, gain(k, s)))).max_by(|a, b| a.2.total_cmp(&b.2));
            let Some((i, j, _)) = best.filter(|b| b.2 > land_km2 / 100.0) else {
                land.iter().for_each(|&c| lacks[c as usize] = 0);
                continue;
            };
            let mut inside = vec![false; n];
            land.iter().for_each(|&c| inside[c as usize] = !has(&niches[i], c as usize));
            let had: Vec<bool> = (0..n).map(|c| has(&niches[i], c)).collect();
            let s = &niches[i][j];
            let home = self.somewhere(|c| if inside[c] { self.worth(s, c) } else { 0.0 }, self.luck(s.kind, b"home", s.homes.len()));
            self.goes(&mut niches[i][j], home.unwrap_or(land[0]));
            for (c, lack) in lacks.iter_mut().enumerate().filter(|(c, _)| !had[*c]) {
                *lack = lack.saturating_sub(u32::from(has(&niches[i], c)));
            }
        }
    }

    /// Who has which ground in the end. `on` is the cell of this grid each of the world's lies on.
    fn settled(&self, niche: &[Spreading<'_>], on: &[Cell]) -> Vec<Creature> {
        let strength = |s: &Spreading<'_>, c: usize| (f64::from(s.come[c]) + HEAD_START_KM) / s.suits[c].map_or(0.01, share).sqrt();
        let owner: Vec<Option<usize>> = (0..self.grid.len())
            .into_par_iter()
            .map(|c| {
                let came = niche.iter().enumerate().filter(|(_, s)| s.come[c].is_finite());
                came.min_by(|a, b| strength(a.1, c).total_cmp(&strength(b.1, c))).map(|(i, _)| i)
            })
            .collect();
        // A shore or an island too small for this grid goes with what lies next to it.
        let near: Vec<Option<usize>> = self.grid.cells().into_par_iter().map(|c| owner[c as usize].or_else(|| self.grid.neighbors(c).iter().find_map(|n| owner[n as usize]))).collect();
        niche
            .par_iter()
            .enumerate()
            .filter(|(_, s)| !s.homes.is_empty())
            .map(|(i, s)| Creature {
                kind: s.kind.clone(),
                homes: s.homes.iter().map(|&h| self.grid.center(h).to_lat_lon()).map(|at| [at.lat_deg, at.lon_deg].map(|d| (d * 100.0).round() / 100.0)).collect(),
                reach: runs(on.len(), |c| near[on[c as usize] as usize] == Some(i)),
                placed: Runs::new(),
                winter_reach: self.winters(s, |c| owner[c] == Some(i) && s.lives(c)).map(|w| runs(on.len(), |c| w[on[c as usize] as usize])).unwrap_or_default(),
            })
            .collect()
    }

    /// Where a kind that migrates from where it `summers` spends the winter.
    fn winters(&self, s: &Spreading<'_>, summers: impl Fn(usize) -> bool) -> Option<Vec<bool>> {
        let winters = s.kind.winters.as_ref().filter(|_| s.kind.roams.how == RoamsHow::Migrates)?;
        let far = s.kind.roams.journey_km.unwrap_or(s.kind.roams.km) / self.km;
        let may = |c: Cell| s.kind.moves == Moves::Flies || s.come[c as usize].is_finite() || s.bears[c as usize] >= 1000.0;
        let way = distance_field(self.grid, self.grid.cells().filter(|&c| summers(c as usize)), far, may);
        let suits = self.ground.winters(winters);
        Some(way.iter().zip(&suits).map(|(d, s)| d.is_finite() && s.is_some()).collect())
    }
}

/// How full ground is where a kind is that common.
fn share(a: Abundance) -> f64 {
    match a {
        Abundance::Common => 1.0,
        Abundance::Uncommon => 0.5,
        Abundance::Rare => 0.15,
    }
}
