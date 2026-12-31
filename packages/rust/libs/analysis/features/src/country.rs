//! Open country: deserts, plains and forests.

use crate::{FeaturesParams, RANGE_KM};
use geoforge_core::Error;
use geoforge_core::grid::Cell;
use geoforge_core::product::ProductId;
use geoforge_products::{Products, RunContext};
use geoforge_surface_common::blur::blur_km;
use rayon::prelude::*;

/// Land by what grows on it, evened out so that a country is broad.
pub struct Country {
    pub desert: Vec<bool>,
    pub plains: Vec<bool>,
    pub forest: Vec<bool>,
}

impl Country {
    pub fn of(ctx: &RunContext<'_>, p: &Products, params: &FeaturesParams, land: &[bool], rough: &[f64]) -> Result<Self, Error> {
        let biome = p.biome().ok_or(Error::MissingInput(ProductId::Biome))?;
        let density = &p.population().ok_or(Error::MissingInput(ProductId::Population))?.values;
        let is = |c: usize, what: &str| biome.row_at(c as Cell).is_some_and(|b| b.slug.contains(what));
        // The share of the land about each cell that is any, desert, forest or bare.
        let kinds: [&(dyn Fn(usize) -> bool + Sync); 4] =
            [&|_| true, &|c| is(c, "desert"), &|c| is(c, "forest") && f64::from(density[c]) < params.cleared_per_km2, &|c| is(c, "ice") || is(c, "tundra")];
        let shares: Vec<Vec<f64>> =
            kinds.into_par_iter().map(|of| blur_km(ctx.grid, &(0..land.len()).map(|c| if land[c] && of(c) { 1.0 } else { 0.0 }).collect::<Vec<_>>(), RANGE_KM, ctx.radius_km())).collect();
        let most = |kind: usize| (0..land.len()).map(|c| land[c] && shares[kind][c] > 0.5 * shares[0][c]).collect::<Vec<_>>();
        let (desert, forest, bare) = (most(1), most(2), most(3));
        let plains = (0..land.len()).map(|c| land[c] && rough[c] < params.level_relief_m && !(desert[c] || forest[c] || bare[c])).collect();
        Ok(Self { desert, plains, forest })
    }
}
