//! Who lives at a place, and how many.

use crate::ground::Ground;
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::shapes::Table;
use geoforge_products::Products;
use geoforge_products::creatures::{Abundance, Creature, holds};
use rayon::prelude::*;
use serde::Serialize;

/// Whether a kind is there all year.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Season {
    AllYear,
    Summer,
    Winter,
}

/// What a kind is to a place.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Presence {
    Lives(Abundance, Season),
    /// It lived there before people were so many.
    DrivenOut,
}

/// A world as its animals find it.
pub struct Living {
    ground: Ground,
    people_per_km2: Option<Vec<f32>>,
}

impl Living {
    /// # Errors
    /// If the world has no climate or biomes yet.
    pub fn of(p: &Products, grid: &dyn Grid, body: &BodyContext) -> Result<Self, Error> {
        Ok(Self { ground: Ground::of(p, grid, grid, body)?, people_per_km2: p.population().map(|f| f.values.clone()) })
    }

    /// What `creature` is to each cell; `None` where it never lived.
    #[must_use]
    pub fn everywhere(&self, creature: &Creature) -> Vec<Option<Presence>> {
        let summers = self.ground.suits(&creature.kind);
        let winters = creature.kind.winters.as_ref().filter(|_| !creature.winter_reach.is_empty()).map(|w| self.ground.winters(w));
        let cells = 0..summers.len() as Cell;
        cells.map(|c| self.presence(creature, c, summers[c as usize], winters.as_ref().and_then(|w| w[c as usize]))).collect()
    }

    #[must_use]
    pub fn is_sea(&self, c: usize) -> bool {
        self.ground.is_sea(c)
    }

    fn presence(&self, creature: &Creature, c: Cell, summer: Option<Abundance>, winter: Option<Abundance>) -> Option<Presence> {
        let placed = holds(&creature.placed, c).then(|| summer.unwrap_or(Abundance::Uncommon));
        let summer = placed.or_else(|| summer.filter(|_| holds(&creature.reach, c)));
        let winter = winter.filter(|_| holds(&creature.winter_reach, c));
        let (abundance, season) = match (summer, winter) {
            (None, None) => return None,
            // One that goes nowhere for the winter is there all year.
            (Some(s), None) if creature.winter_reach.is_empty() => (s, Season::AllYear),
            (Some(s), None) => (s, Season::Summer),
            (None, Some(w)) => (w, Season::Winter),
            (Some(s), Some(w)) => (s.max(w), Season::AllYear),
        };
        let crowded = self.people_per_km2.as_ref().is_some_and(|p| f64::from(p[c as usize]) > creature.kind.people_per_km2);
        Some(if crowded && placed.is_none() { Presence::DrivenOut } else { Presence::Lives(abundance, season) })
    }

    /// How many of `creatures` live at each cell.
    #[must_use]
    pub fn how_many(&self, creatures: &Table<Creature>) -> Vec<u16> {
        let n = self.ground.habitat.len();
        let rows: Vec<&Creature> = creatures.rows.values().collect();
        let add = |mut a: Vec<u16>, b: Vec<u16>| {
            a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
            a
        };
        let count = |mut all: Vec<u16>, k: &&Creature| {
            for (c, p) in self.everywhere(k).iter().enumerate() {
                all[c] += u16::from(matches!(p, Some(Presence::Lives(..))));
            }
            all
        };
        rows.par_iter().fold(|| vec![0; n], count).reduce(|| vec![0; n], add)
    }

    /// The land and sea, km², over which `creature` lives.
    #[must_use]
    pub fn km2(&self, creature: &Creature) -> f64 {
        self.everywhere(creature).iter().zip(&self.ground.area_km2).filter(|(p, _)| matches!(p, Some(Presence::Lives(..)))).map(|(_, a)| a).sum()
    }

    /// Every one of `creatures` that lives at `cell` or did, those most common first.
    #[must_use]
    pub fn at<'a>(&self, creatures: impl IntoIterator<Item = &'a Creature>, cell: Cell) -> Vec<(&'a Creature, Presence)> {
        let mut out: Vec<(&Creature, Presence)> =
            creatures.into_iter().filter_map(|k| Some((k, self.presence(k, cell, self.ground.at(&k.kind, cell), self.ground.winter_at(&k.kind, cell))?))).collect();
        out.sort_by_key(|(_, p)| match p {
            Presence::Lives(a, _) => (0, std::cmp::Reverse(*a)),
            Presence::DrivenOut => (1, std::cmp::Reverse(Abundance::Common)),
        });
        out
    }
}
