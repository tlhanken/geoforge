//! How peoples, faiths and kingdoms part and mix.
//!
//! Three maps lie over each other: whose culture, whose faith and whose rule each place is. Where
//! two kingdoms have long parted one people, the halves are sister cultures ([`sisters`]). Where
//! peoples meet, some of each live among the other ([`Folk::cultures_at`]). Nothing here is
//! stored: it follows from the three maps and where people live.

pub mod sisters;
pub mod told;
pub mod ways;

use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::Partition;
use geoforge_products::Products;
use geoforge_products::surface::Culture;
use rayon::prelude::*;
use sisters::Sister;
use std::collections::{BTreeMap, HashSet};

/// The products folk are worked out from.
pub const READS: [ProductId; 7] = [ProductId::Elevation, ProductId::Relief, ProductId::Rivers, ProductId::Population, ProductId::Cultures, ProductId::States, ProductId::Faiths];

/// Those who settle among others go e times fewer for every so many km, and none further than that.
const SETTLE_KM: f64 = 30.0;
const FURTHEST_KM: f64 = 100.0;
/// How many times as many come from across a border as from as near within a state, and of the
/// people of the capital.
const FOREIGN: f64 = 0.5;
const RULERS: f64 = 2.0;
/// Others are this much of a place's people at the most: its culture is that of most who live there.
const MOST: f64 = 0.45;

/// Some of a place's people.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Part {
    /// Their culture, or their faith.
    pub of: Key,
    /// How many they are, of all who live there.
    pub share: f64,
}

/// Who lives where in a world, among whom.
pub struct Folk<'a> {
    grid: &'a dyn Grid,
    radius_km: f64,
    /// How many live on each cell.
    people: Vec<f32>,
    cultures: &'a Partition<Culture>,
    faith: Vec<u32>,
    state: Vec<u32>,
    /// The culture of each state's capital.
    rules: BTreeMap<u32, u32>,
    sisters: Vec<Sister>,
    /// Each cell's culture, sisters told apart.
    culture: Vec<u32>,
}

impl<'a> Folk<'a> {
    /// # Errors
    /// If `p` lacks cultures, people, rivers, heights or relief. Without states there are no
    /// sisters, and without faiths none to tell of.
    pub fn of(p: &'a Products, grid: &'a dyn Grid, radius_km: f64) -> Result<Self, Error> {
        let missing = Error::MissingInput;
        let cultures = p.cultures().ok_or(missing(ProductId::Cultures))?;
        let density = &p.population().ok_or(missing(ProductId::Population))?.values;
        let people: Vec<f32> = density.iter().enumerate().map(|(c, &d)| (f64::from(d) * grid.area_sr(c as Cell) * radius_km * radius_km) as f32).collect();
        let none = || vec![0; grid.len()];
        let state = p.states().map_or_else(none, |s| s.owner.values.clone());
        let sisters = sisters::all(p, grid, &people)?;
        let mut culture = cultures.owner.values.clone();
        for s in &sisters {
            for (c, k) in culture.iter_mut().enumerate() {
                if u64::from(*k) == s.of.0 && u64::from(state[c]) == s.state.0 {
                    *k = s.key.0 as u32;
                }
            }
        }
        let capital = |s: &geoforge_products::surface::State| p.settlements()?.get(s.capital?);
        let seat = |t: &geoforge_products::surface::Settlement| grid.locate(geoforge_core::geom::UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg));
        let rules = p.states().into_iter().flat_map(|s| s.table.iter()).filter_map(|(k, s)| Some((k.0 as u32, culture[seat(capital(s)?) as usize]))).collect();
        Ok(Self { grid, radius_km, people, cultures, faith: p.faiths().map_or_else(none, |f| f.owner.values.clone()), state, rules, sisters, culture })
    }

    /// The cultures that a border has made of halves of others.
    #[must_use]
    pub fn sisters(&self) -> &[Sister] {
        &self.sisters
    }

    /// The culture `k`, a sister's included.
    #[must_use]
    pub fn culture(&self, k: Key) -> Option<&Culture> {
        self.cultures.table.get(k).or_else(|| self.sisters.iter().find(|s| s.key == k).map(|s| &s.row))
    }

    /// Whose land `c` is, sisters told apart.
    #[must_use]
    pub fn culture_of(&self, c: Cell) -> Option<Key> {
        Some(self.culture[c as usize]).filter(|k| *k != 0).map(|k| Key(k.into()))
    }

    /// The biome most of culture `k` live in, by name.
    #[must_use]
    pub fn country<'b>(&self, p: &'b Products, k: Key) -> Option<&'b str> {
        let biomes = p.biome()?;
        let mut live: BTreeMap<u32, f64> = BTreeMap::new();
        for c in (0..self.grid.len()).filter(|&c| u64::from(self.culture[c]) == k.0) {
            *live.entry(biomes.owner.values[c]).or_default() += f64::from(self.people[c]);
        }
        let most = live.into_iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
        Some(&biomes.table.get(Key(most.0.into()))?.name)
    }

    /// The cultures of those who live at `c`, its own first and then the most; none where nobody lives.
    #[must_use]
    pub fn cultures_at(&self, c: Cell) -> Vec<Part> {
        let ruler = self.rules.get(&self.state[c as usize]);
        self.among(c, &self.culture, |k| if Some(&k) == ruler { RULERS } else { 1.0 })
    }

    /// What those who live at `c` believe, likewise.
    #[must_use]
    pub fn faiths_at(&self, c: Cell) -> Vec<Part> {
        self.among(c, &self.faith, |_| 1.0)
    }

    /// The share of each cell's people who are of another culture than its own; `None` where nobody lives.
    #[must_use]
    pub fn mixed(&self) -> Vec<Option<f64>> {
        let near = self.near_others();
        let at = |c: Cell| {
            let own = || self.cultures_at(c).first().map(|own| 1.0 - own.share);
            if near[c as usize] { own() } else { (self.culture[c as usize] != 0 && self.people[c as usize] > 0.0).then_some(0.0) }
        };
        (0..self.grid.len() as Cell).into_par_iter().map(at).collect()
    }

    /// The cells near enough to another culture's land for some of it to settle there.
    fn near_others(&self) -> Vec<bool> {
        let meets = |c: &Cell| {
            let own = self.culture[*c as usize];
            own != 0 && self.grid.neighbors(*c).iter().any(|b| ![0, own].contains(&self.culture[b as usize]))
        };
        ways::within(self.grid, self.grid.cells().filter(meets), FURTHEST_KM / self.radius_km).into_iter().map(|f| f.is_some()).collect()
    }

    /// Who lives at `c`, by whose land each cell is: its own, and those who came from others' near by.
    fn among(&self, c: Cell, whose: &[u32], pull: impl Fn(u32) -> f64) -> Vec<Part> {
        let own = whose[c as usize];
        if own == 0 || self.people[c as usize] <= 0.0 {
            return Vec::new();
        }
        let mut from: BTreeMap<u32, f64> = BTreeMap::new();
        let (at, mut seen, mut known) = (self.grid.center(c), vec![c], HashSet::from([c]));
        let mut next = 0;
        while let Some(&a) = seen.get(next) {
            next += 1;
            let (i, km) = (a as usize, at.angle_to(self.grid.center(a)) * self.radius_km);
            if whose[i] != 0 {
                let border = if self.state[i] == self.state[c as usize] { 1.0 } else { FOREIGN };
                *from.entry(whose[i]).or_default() += f64::from(self.people[i]) * (-km / SETTLE_KM).exp() * border * if whose[i] == own { 1.0 } else { pull(whose[i]) };
            }
            for b in self.grid.neighbors(a).iter() {
                // On a coarse grid the nearest cells are those next to it, however far.
                if (a == c || at.angle_to(self.grid.center(b)) * self.radius_km <= FURTHEST_KM) && known.insert(b) {
                    seen.push(b);
                }
            }
        }
        let all: f64 = from.values().sum();
        let others = 1.0 - from.remove(&own).unwrap_or(0.0) / all;
        let held = if others > MOST { MOST / others } else { 1.0 };
        let mut parts: Vec<Part> = from.into_iter().map(|(k, n)| Part { of: Key(k.into()), share: held * n / all }).collect();
        parts.sort_by(|a, b| b.share.total_cmp(&a.share).then(a.of.cmp(&b.of)));
        parts.insert(0, Part { of: Key(own.into()), share: 1.0 - held * others });
        parts
    }
}
