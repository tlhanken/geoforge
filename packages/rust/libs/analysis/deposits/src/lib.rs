//! Where ores, fuels, salts and stones are likely, worked out from the stored geology, climate
//! and rivers (derived views, never stored), and the giant deposits.
//!
//! A global map cannot place individual mines, so each deposit kind gets λ, the expected
//! number of deposits per 10,000 km² (a 100 × 100 km region), summed over the settings it
//! forms in ([`Deposit::settings`]). Exported as P = 1 − e^(−λ), the chance such a region holds at least
//! one; a region zoomed into for local work draws its deposits as a Poisson process with that
//! λ, seeded by place ([`draw_count`]). The rates are orders of magnitude, scaled to Earth's
//! known significant deposits; the settings follow deposit geology (porphyry copper in arcs,
//! banded iron in Archean–Paleoproterozoic cratons, tin in collisional granites, orogenic gold
//! in greenstone belts) and Artifexian's Logs 45–48 (peat, bog iron, salt flats, supergene
//! enrichment where winters stay above 6 °C).
//!
//! Coal, and the plants that hold uranium in sandstone, need life on land: on Earth, the last
//! ~360 Myr. Other worlds are given the same window.
//!
//! The one stored part is the **giant deposits** ([`GiantDeposits`], the resources layer): a
//! few per kind, as many as one in 50 of the kind's expected deposits, placed where the ground
//! favours the kind, with a size (log-normal about the kind's typical giant), a depth and the
//! host rock's age. Edit them like any table.

mod kinds;

pub use kinds::{Deposit, Setting};

use geoforge_analysis::ground::{Ground, READS};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::Table;
use geoforge_products::surface::GiantDeposit;
use geoforge_products::{Generator, ProductData, Products, RunContext};
use serde::{Deserialize, Serialize};

/// Placers lie in rivers up to this far from their source, km.
pub const PLACER_KM: f64 = 300.0;

/// λ for `kind` at every cell: expected deposits per 10,000 km².
#[must_use]
pub fn prospectivity(g: &Ground, kind: Deposit) -> Vec<f64> {
    let mut lambda: Vec<f64> = (0..g.len()).map(|c| kind.settings().iter().map(|s| s.rate * (s.applies)(g, c)).sum()).collect();
    // What washes out of its hills lies in the rivers below: placers.
    if kind.washes_out() {
        let sources: Vec<Cell> = (0..g.len()).filter(|&c| lambda[c] > 0.0).map(|c| c as Cell).collect();
        let near = g.distance_over_land_km(sources, PLACER_KM);
        for c in 0..g.len() {
            if g.river_order[c] >= 3 && near[c].is_finite() {
                lambda[c] += PLACER_RATE * (1.0 - near[c] / PLACER_KM);
            }
        }
    }
    lambda
}

/// λ for `kind` at each cell in `cells` only: expected deposits per 10,000 km².
#[must_use]
pub fn prospectivity_at(g: &Ground, kind: Deposit, cells: &[Cell]) -> Vec<f64> {
    let rate_at = |c: usize| kind.settings().iter().map(|s| s.rate * (s.applies)(g, c)).sum();
    let mut lambda: Vec<f64> = cells.iter().map(|&c| rate_at(c as usize)).collect();
    if kind.washes_out() {
        let river_cells: Vec<Cell> = cells.iter().copied().filter(|&c| g.river_order[c as usize] >= 3).collect();
        if !river_cells.is_empty() {
            // Distance is symmetric: search only within PLACER_KM of the requested river cells.
            let near = g.distance_over_land_km(river_cells, PLACER_KM);
            let mut best: Vec<(Cell, f64)> = Vec::new();
            for (c, &d) in near.iter().enumerate() {
                if d.is_finite() && rate_at(c) > 0.0 {
                    best.push((c as Cell, d));
                }
            }
            if !best.is_empty() {
                for (slot, &c) in lambda.iter_mut().zip(cells) {
                    if g.river_order[c as usize] < 3 {
                        continue;
                    }
                    let d = best.iter().map(|&(s, _)| g.distance_over_land_km(vec![c], PLACER_KM)[s as usize]).fold(f64::INFINITY, f64::min);
                    if d.is_finite() {
                        *slot += PLACER_RATE * (1.0 - d / PLACER_KM);
                    }
                }
            }
        }
    }
    lambda
}

/// Placers right below their source, fading to nothing [`PLACER_KM`] downstream.
pub const PLACER_RATE: f64 = 0.4;

/// The settings that apply at a cell and their λ (placers not included).
#[must_use]
pub fn settings_at(g: &Ground, kind: Deposit, c: usize) -> Vec<(&'static str, f64)> {
    kind.settings().iter().map(|s| (s.name, s.rate * (s.applies)(g, c))).filter(|s| s.1 > 0.0).collect()
}

/// How many deposits a region holds: a Poisson draw with mean `mean`, seeded by `seed` (the
/// world's seed, the kind and the place), so every zoom into the same place agrees.
#[must_use]
pub fn draw_count(mean: f64, seed: Seed) -> u32 {
    // Knuth's method: fine for the small means of a region.
    let limit = (-mean.max(0.0)).exp();
    let (mut k, mut p) = (0u32, 1.0);
    loop {
        p *= geoforge_core::seed::unit(seed.child_u64(b"poisson", u64::from(k)));
        if p <= limit || k > 1000 {
            return k;
        }
        k += 1;
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DepositsParams {
    /// One giant per this many expected deposits of a kind.
    pub deposits_per_giant: f64,
    /// At most this many giants per kind.
    pub most_per_kind: u32,
}

impl Default for DepositsParams {
    fn default() -> Self {
        Self { deposits_per_giant: 50.0, most_per_kind: 12 }
    }
}

/// The settings that lie at the surface; the others lie at some depth.
const AT_THE_SURFACE: [&str; 17] = [
    "placer",
    "salt flats",
    "sea salt by the sun",
    "peatland",
    "fen and bog in wetlands",
    "laterite",
    "bog iron",
    "flint and chert",
    "obsidian",
    "volcanic sulfur",
    "desert nitrate",
    "soils with a hot dry season",
    "lateritic bauxite",
    "nickel laterite",
    "clay on weathered granite",
    "heavy beach sand",
    "guano",
];

/// Whether a setting lies at the surface: people walk on it.
#[must_use]
pub fn at_the_surface(setting: &str) -> bool {
    AT_THE_SURFACE.contains(&setting)
}

/// The resources layer: the giant deposits.
pub struct GiantDeposits;

impl Generator for GiantDeposits {
    type Params = DepositsParams;
    const NAME: &'static str = "giant_deposits";
    const VERSION: u32 = 3;
    const LAYER: LayerId = LayerId::Resources;

    fn needs() -> &'static [ProductId] {
        &READS
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::surface_water(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &DepositsParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.deposits().is_some() {
            return Ok(out);
        }
        let g = Ground::read(inputs, ctx.grid, ctx.body).ok_or(Error::MissingInput(ProductId::Biome))?;
        let mut table = Table::new();
        let seed = ctx.seed(ProductId::Deposits);
        for kind in Deposit::ALL {
            for d in giants(&g, kind, seed.child(kind.slug().as_bytes()), p) {
                table.insert(Key(table.rows.len() as u64 + 1), d);
            }
        }
        out.insert(ProductData::Deposits(table));
        Ok(out)
    }
}

/// The giant deposits of `kind`: placed cell by cell in proportion to λ × area.
fn giants(g: &Ground, kind: Deposit, seed: Seed, p: &DepositsParams) -> Vec<GiantDeposit> {
    let lambda = prospectivity(g, kind);
    let weight: Vec<f64> = (0..g.len()).map(|c| lambda[c] * g.area_km2(c) / 1e4).collect();
    let total: f64 = weight.iter().sum();
    let count = draw_count(total / p.deposits_per_giant.max(1.0), seed.child(b"count")).min(p.most_per_kind);
    let mut cumulative = Vec::with_capacity(weight.len());
    let mut run = 0.0;
    for w in &weight {
        run += w;
        cumulative.push(run);
    }
    (0..count)
        .map(|i| {
            let s = seed.child_u64(b"giant", u64::from(i));
            let target = unit(s.child(b"where")) * total;
            let c = cumulative.partition_point(|&x| x < target).min(g.len() - 1);
            let ll = g.grid.center(c as Cell).to_lat_lon();
            let setting = settings_at(g, kind, c).into_iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or("placer", |s| s.0);
            // Box–Muller for the log-normal size.
            let normal = (-2.0 * unit(s.child(b"size-a")).max(1e-12).ln()).sqrt() * (std::f64::consts::TAU * unit(s.child(b"size-b"))).cos();
            let surface = at_the_surface(setting);
            GiantDeposit {
                kind: kind.slug().into(),
                setting: setting.into(),
                lat_deg: ll.lat_deg,
                lon_deg: ll.lon_deg,
                ore_mt: kind.giant_ore_mt() * normal.exp(),
                depth_m: if surface { 0.0 } else { -300.0 * unit(s.child(b"depth")).max(1e-12).ln() },
                age_ma: f64::from(g.rock_age[c]),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-DEPOSITS-KINDS-001"))]
    fn poisson_draws_are_seeded_and_average_right() {
        assert_eq!(draw_count(2.0, Seed(9)), draw_count(2.0, Seed(9)));
        let mean: f64 = (0..4000u64).map(|s| f64::from(draw_count(1.5, Seed(s)))).sum::<f64>() / 4000.0;
        assert!((mean - 1.5).abs() < 0.08, "{mean}");
        assert_eq!(draw_count(0.0, Seed(1)), 0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-DEPOSITS-KINDS-002"))]
    fn kinds_round_trip() {
        for d in Deposit::ALL {
            assert_eq!(Deposit::from_slug(d.slug()), Some(d));
            assert!(!d.settings().is_empty() && d.giant_ore_mt() > 0.0);
        }
        let named = |s: &&str| *s == "placer" || Deposit::ALL.iter().any(|d| d.settings().iter().any(|x| x.name == *s));
        assert!(AT_THE_SURFACE.iter().all(named), "a setting that is none");
    }
}
