//! The ground states are made of: what crossing it costs, the country of each town, and how far
//! one country is from the next.

use crate::search::{Reach, search};
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_passes::divide::{Between, Walls};
use geoforge_products::surface::{Culture, Settlement};
use geoforge_products::{Products, RunContext};
use geoforge_towns::haul::HAULAGE;
use std::collections::BTreeMap;

/// Relief that makes a road twice as long, m.
const HILLS_M: f64 = 400.0;
/// A country reaches no further from its town than this, km of level road: some eight days by cart.
const COUNTRY_KM: f64 = 250.0;
/// Countries further apart than this do not know each other, km of level road.
const APART_KM: f64 = 2500.0;
/// Fewer people to a square kilometre than this neither feed nor lodge an army, and it goes at
/// half the pace.
const BARE: f32 = 0.3;
/// A kilometre by sea for an army or an envoy, in kilometres of road, and taking ship and landing.
const SEA: f64 = 0.3;
const LANDING_KM: f64 = 75.0;
/// The least river that is hard to cross, m³/s, and what one of 1000 m³/s costs, km of road.
const GREAT_RIVER_M3_S: f64 = 300.0;
const FORD_KM: f64 = 60.0;

/// A town and all that is known of its country.
pub struct Town<'a> {
    pub key: Key,
    pub cell: Cell,
    pub row: &'a Settlement,
    pub culture: Option<Key>,
    /// All who live in its country, itself included.
    pub folk: f64,
}

pub struct Land<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub sea: Vec<bool>,
    pub elevation: &'a [f32],
    pub relief: &'a [f32],
    /// The greatest river through each cell, m³/s.
    pub river: Vec<f32>,
    pub people: Vec<f32>,
    pub technology: &'a [f32],
    pub cultures: &'a geoforge_core::shapes::Partition<Culture>,
    /// The greatest first.
    pub towns: Vec<Town<'a>>,
    /// Whose country each cell is, by place in `towns`.
    pub country: Vec<Option<u32>>,
    /// The countries about each, and how far off, km of level road.
    pub links: Vec<Vec<(u32, f64)>>,
    /// A kilometre's cost on each cell.
    cost: Vec<f32>,
    walls: Walls<'a>,
}

impl<'a> Land<'a> {
    pub fn read(ctx: &'a RunContext<'_>, p: &'a Products) -> Result<Self, Error> {
        let missing = Error::MissingInput;
        let (grid, n) = (ctx.grid, ctx.grid.len());
        let elevation = &p.elevation().ok_or(missing(ProductId::Elevation))?.values;
        let relief = &p.relief().ok_or(missing(ProductId::Relief))?.values;
        let density = &p.population().ok_or(missing(ProductId::Population))?.values;
        let technology = &p.technology().ok_or(missing(ProductId::Technology))?.values;
        let cultures = p.cultures().ok_or(missing(ProductId::Cultures))?;
        let settlements = p.settlements().ok_or(missing(ProductId::Settlements))?;
        let sea: Vec<bool> = elevation.iter().map(|&e| e < 0.0).collect();
        let mut river = vec![0.0f32; n];
        for node in p.rivers().ok_or(missing(ProductId::Rivers))?.nodes.rows.values() {
            let r = &mut river[node.cell as usize];
            *r = r.max(node.discharge_m3_s as f32);
        }
        let area = ctx.radius_km() * ctx.radius_km();
        let people = density.iter().enumerate().map(|(c, &d)| d * (grid.area_sr(c as Cell) * area) as f32).collect();
        // The best sailors about carry everyone.
        let best = technology.iter().zip(density).filter(|(_, d)| **d > 0.0).map(|(t, _)| *t).fold(1.0, f32::max);
        let road = |t: f32| HAULAGE[(t.round().clamp(1.0, 6.0) - 1.0) as usize].road;
        let cost = (0..n)
            .map(|c| {
                let empty = if density[c] < BARE { 2.0 } else { 1.0 };
                (if sea[c] { SEA * road(best) } else { road(technology[c]) * empty * (1.0 + f64::from(relief[c]) / HILLS_M) }) as f32
            })
            .collect();
        let mut land = Self {
            grid,
            radius_km: ctx.radius_km(),
            sea,
            elevation,
            relief,
            river,
            people,
            technology,
            cultures,
            towns: Vec::new(),
            country: Vec::new(),
            links: Vec::new(),
            cost,
            walls: geoforge_passes::walls(p, grid, ctx.radius_km())?,
        };
        land.settle(settlements.iter());
        Ok(land)
    }

    /// Give each town its country, and find the countries about it.
    fn settle(&mut self, towns: impl Iterator<Item = (Key, &'a Settlement)>) {
        let mut all: Vec<(Key, &Settlement)> = towns.collect();
        all.sort_by(|a, b| b.1.people.total_cmp(&a.1.people).then(a.0.cmp(&b.0)));
        // Of towns that share a cell, the greatest speaks for it.
        let mut taken = std::collections::BTreeSet::new();
        for (key, row) in all {
            let cell = self.grid.locate(UnitVec3::from_lat_lon(row.lat_deg, row.lon_deg));
            if !self.sea[cell as usize] && taken.insert(cell) {
                self.towns.push(Town { key, cell, row, culture: self.cultures.owner_of(cell), folk: 0.0 });
            }
        }
        let starts = || self.towns.iter().enumerate().map(|(i, t)| (t.cell, i as u32, 0.0));
        let n = self.grid.len();
        self.country = search(n, starts(), COUNTRY_KM, |a, go| self.about(a, |b| if self.sea[b as usize] { None } else { Some(self.between(a, b, FORD_KM)) }, go)).by;
        let near = search(n, starts(), APART_KM, |a, go| self.about(a, |b| Some(self.between(a, b, FORD_KM)), go));
        self.links = self.linked(&near);
        self.share_rivers();
        for (c, t) in self.country.iter().enumerate().filter_map(|(c, t)| Some((c, (*t)?))) {
            self.towns[t as usize].folk += f64::from(self.people[c]);
        }
    }

    /// A river out of every town's reach is the country's on its bank, or land would lie bare along it.
    fn share_rivers(&mut self) {
        let bank = |c: Cell| self.grid.neighbors(c).iter().find_map(|n| self.country[n as usize]);
        let free = |c: &Cell| self.country[*c as usize].is_none() && !self.sea[*c as usize] && f64::from(self.river[*c as usize]) >= GREAT_RIVER_M3_S;
        let shared: Vec<(Cell, u32)> = self.grid.cells().filter(free).filter_map(|c| Some((c, bank(c)?))).collect();
        for (c, t) in shared {
            self.country[c as usize] = Some(t);
        }
    }

    /// Each cell about `a` that `cost` lets one into.
    pub fn about(&self, a: Cell, cost: impl Fn(Cell) -> Option<f64>, go: &mut dyn FnMut(u32, f64)) {
        for b in self.grid.neighbors(a).iter() {
            if let Some(c) = cost(b) {
                go(b, c);
            }
        }
    }

    /// The least way between every two countries that touch, by land or by sea.
    fn linked(&self, near: &Reach) -> Vec<Vec<(u32, f64)>> {
        let mut least: BTreeMap<(u32, u32), f64> = BTreeMap::new();
        for a in self.grid.cells() {
            let Some(x) = near.by[a as usize] else { continue };
            for b in self.grid.neighbors(a).iter().filter(|&b| b > a) {
                let Some(y) = near.by[b as usize].filter(|&y| y != x) else { continue };
                let km = near.cost[a as usize] + self.between(a, b, FORD_KM) + near.cost[b as usize];
                let best = least.entry((x.min(y), x.max(y))).or_insert(f64::INFINITY);
                *best = best.min(km);
            }
        }
        let mut links = vec![Vec::new(); self.towns.len()];
        for ((x, y), km) in least {
            links[x as usize].push((y, km));
            links[y as usize].push((x, km));
        }
        links
    }

    /// The kilometres from one cell to a neighbour.
    pub fn km(&self, a: Cell, b: Cell) -> f64 {
        self.grid.center(a).angle_to(self.grid.center(b)) * self.radius_km
    }

    /// The cost of going from a cell to a neighbour where a river of 1000 m³/s costs `ford_km` to
    /// cross, km of level road.
    pub fn between(&self, a: Cell, b: Cell, ford_km: f64) -> f64 {
        let (i, j) = (a as usize, b as usize);
        let going = self.km(a, b) * f64::from(self.cost[i] + self.cost[j]) / 2.0;
        let river = if self.sea[i] || self.sea[j] { 0.0 } else { self.crossed(a, b) };
        going + if self.sea[i] == self.sea[j] { 0.0 } else { LANDING_KM } + ford_km * (river / 1000.0).sqrt().min(2.0) + self.walls.toll_km(a, b)
    }

    /// Whether a mountain pass leads from a cell to a neighbour.
    pub fn over_a_pass(&self, a: Cell, b: Cell) -> bool {
        self.walls.between(a, b) == Between::Pass
    }

    /// The great river one crosses from a cell to a neighbour, m³/s: one it steps into, or one that
    /// slips by the corner between them.
    pub fn crossed(&self, a: Cell, b: Cell) -> f64 {
        let great = |c: Cell| Some(f64::from(self.river[c as usize])).filter(|&q| q >= GREAT_RIVER_M3_S);
        match (great(a), great(b)) {
            (Some(_), _) => 0.0,
            (None, Some(q)) => q,
            (None, None) => {
                let (from, beside) = (self.grid.neighbors(a), self.grid.neighbors(b));
                let mut between = from.iter().filter_map(|n| Some((n, great(n)?))).filter(|(n, _)| beside.iter().any(|m| m == *n)).map(|(_, q)| q);
                match (between.next(), between.next()) {
                    (Some(q), Some(r)) => q.min(r),
                    _ => 0.0,
                }
            }
        }
    }

    /// The family a culture comes from.
    pub fn family(&self, culture: Option<Key>) -> Option<&'a str> {
        Some(self.cultures.table.get(culture?)?.family.as_str())
    }
}
