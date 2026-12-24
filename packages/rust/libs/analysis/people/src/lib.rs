//! People: what they can do, and how many live where.
//!
//! **What they can do** ([`technology`]) is a dial and not a date: tribal, ancient, medieval,
//! industrial, modern and beyond, with everything between, the same for a whole world or
//! painted place by place.
//!
//! **How many** follows from what the land feeds ([`land`]) people who can do that much, and
//! from how full it is. Lands as good as each other do not hold as many: against what they
//! could, the countries of 1500 stood at half, spread by a factor of 2.6 either way, few over
//! 1.6 times. So a land's fullness is drawn, seeded: broad regions that prospered or did not,
//! and within them neighbours that differ as those on Domesday's map do.

pub mod land;
pub mod technology;

use geoforge_analysis::ground::{Ground, READS};
use geoforge_body::{BodyContext, Species};
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::Seed;
use geoforge_core::shapes::Field;
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::noise::TerrainNoise;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use technology::{MEANS, Means};

/// The spread of the logarithm of fullness between regions, and between neighbours.
const REGIONS: f64 = 0.97;
const NEIGHBOURS: f64 = 0.5;
/// How far apart regions and neighbours prosper alike, km from crest to crest.
const REGION_KM: f64 = 3000.0;
const NEIGHBOUR_KM: f64 = 150.0;
/// A region holds no more than this many times what its land feeds.
const FULLEST: f64 = 1.6;
/// The least oxygen people can live on, bar: the highest towns' (5100 m).
const LEAST_OXYGEN_BAR: f64 = 0.11;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PeopleParams {
    /// What a new world's people can do, from 1 (tribal) to 6 (beyond); 3 is about 1300.
    pub technology: f64,
    /// How full the middling region is, against what its land feeds.
    pub settled: f64,
    /// How much regions differ in fullness beyond what their land explains: 1 as on Earth,
    /// 0 not at all.
    pub luck: f64,
    /// What each whole step of technology means.
    pub steps: [Means; 6],
}

impl Default for PeopleParams {
    fn default() -> Self {
        Self { technology: 3.0, settled: 0.5, luck: 1.0, steps: MEANS }
    }
}

pub struct People;

impl Generator for People {
    type Params = PeopleParams;
    const NAME: &'static str = "people";
    const VERSION: u32 = 1;
    const LAYER: LayerId = LayerId::People;

    fn needs() -> &'static [ProductId] {
        &READS
    }
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::Technology]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::surface_water(body)?;
        if body.interior.partial_pressure_bar(Species::Oxygen) >= LEAST_OXYGEN_BAR { Ok(()) } else { Err(Precondition("needs air to breathe".into())) }
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &PeopleParams) -> Result<Products, Error> {
        let mut out = Products::new();
        let spec = ctx.grid.spec();
        let technology = inputs.technology().cloned().unwrap_or_else(|| {
            let same = Field::from_values(spec, vec![p.technology.clamp(technology::LEAST, technology::MOST) as f32; ctx.grid.len()]);
            out.insert(ProductData::Technology(same.clone()));
            same
        });
        if inputs.population().is_none() {
            let g = Ground::read(inputs, ctx.grid, ctx.body).ok_or(Error::MissingInput(ProductId::Biome))?;
            let relief = inputs.relief().ok_or(Error::MissingInput(ProductId::Relief))?;
            let warm_share = inputs.precipitation_warm_share().ok_or(Error::MissingInput(ProductId::PrecipitationWarmShare))?;
            let full = fullness(ctx.grid, ctx.radius_km(), ctx.seed(ProductId::Population), p);
            let people = (0..g.len())
                .into_par_iter()
                .map(|c| {
                    let means = technology::means(&p.steps, f64::from(technology.values[c]));
                    (land::keeps(&g, c, f64::from(relief.values[c]), f64::from(warm_share.values[c]), &means) * full[c]) as f32
                })
                .collect();
            out.insert(ProductData::Population(Field::from_values(spec, people)));
        }
        Ok(out)
    }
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
        assert!((0.3..0.65).contains(&share(0.5)) && share(0.1) < 0.25 && share(0.9) > 0.9, "{} {} {}", share(0.1), share(0.5), share(0.9));
        assert!(draw(1, &PeopleParams { luck: 0.0, settled: 1.0, ..p }).iter().all(|&f| (f - 1.0).abs() < 1e-12), "no luck, all full");
    }
}
