//! Kinds of animal, and where each lives.

use geoforge_core::grid::Cell;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// How many of a kind there are where it lives.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Abundance {
    Rare,
    Uncommon,
    Common,
}

impl Abundance {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Rare => "rare",
            Self::Uncommon => "uncommon",
            Self::Common => "common",
        }
    }
}

/// Its best way of getting about.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Moves {
    Walks,
    Swims,
    Flies,
}

/// What it does with its ground through its life.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RoamsHow {
    /// Keeps to one small place.
    Stays,
    /// Holds ground against its own kind.
    Territory,
    /// Drifts after food, with no ground of its own.
    Wanders,
    /// Goes between a summer and a winter place.
    Migrates,
}

/// How far it travels.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Roams {
    pub how: RoamsHow,
    /// How wide the ground is that one group uses over a season.
    pub km: f64,
    /// From the summer place to the winter one, for those that migrate.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub journey_km: Option<f64>,
}

/// Where a kind that migrates spends the winter.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Winters {
    pub lives: BTreeMap<String, Abundance>,
    /// The coldest month is at least this warm there, °C.
    pub above_c: f64,
}

/// From one temperature to a warmer one, °C.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Span {
    pub from: f64,
    pub to: f64,
}

/// A kind of animal: what it is, and what it needs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Kind {
    /// Small letters with dashes, never changed: `snow-leopard`.
    pub id: String,
    pub name: String,
    pub plural: String,
    /// What it is listed with: `hunter`, `grazer`, `bird`.
    pub group: String,
    /// Its way of life. Where two kinds of one group share one, each place has only the one that
    /// suits it better or came first.
    pub niche: String,
    pub moves: Moves,
    pub weight_kg: f64,
    /// The biomes it lives in, by slug, and the seas: `cold_coast`, `coast`, `warm_coast`,
    /// `cold_ocean`, `ocean` and `warm_ocean`.
    pub lives: BTreeMap<String, Abundance>,
    /// The mean temperature of the coldest month it bears, from and to, °C.
    pub coldest_month_c: Span,
    /// Where more people live than this, they have driven it out.
    pub people_per_km2: f64,
    pub roams: Roams,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub winters: Option<Winters>,
    /// The widest water it crosses, km; for a beast of the sea there is none too wide.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub crosses_km: Option<f64>,
    /// The widest ground it crosses that does not feed it, km.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub barren_km: Option<f64>,
    /// How far it has come from where it began, km.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spreads_km: Option<f64>,
}

/// Cells in runs, ascending: where each starts, and how many it holds.
pub type Runs = Vec<[u32; 2]>;

/// The runs of the cells for which `inside` holds, of `n`.
#[must_use]
pub fn runs(n: usize, inside: impl Fn(Cell) -> bool) -> Runs {
    let mut out = Runs::new();
    for c in (0..n as Cell).filter(|&c| inside(c)) {
        match out.last_mut() {
            Some([from, len]) if *from + *len == c => *len += 1,
            _ => out.push([c, 1]),
        }
    }
    out
}

/// Whether `runs` hold cell `c`.
#[must_use]
pub fn holds(runs: &[[u32; 2]], c: Cell) -> bool {
    runs.partition_point(|r| r[0] <= c).checked_sub(1).is_some_and(|i| c - runs[i][0] < runs[i][1])
}

/// A kind of animal in a world.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Creature {
    #[serde(flatten)]
    pub kind: Kind,
    /// Where it began, latitude and longitude, and where others like it did.
    pub homes: Vec<[f64; 2]>,
    /// The ground it has come to. It lives there wherever that suits it.
    pub reach: Runs,
    /// Where it was set by hand, whether that suits it or not.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub placed: Runs,
    /// Where those that migrate spend the winter.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub winter_reach: Runs,
}
