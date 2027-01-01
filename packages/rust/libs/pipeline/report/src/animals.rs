//! Maps of a world's animals: how many kinds live where, and where one of them does.

use geoforge_core::grid::AnyGrid;
use geoforge_creatures::{Living, Presence, Season};
use geoforge_pipeline::{PipelineError, Result};
use geoforge_products::Products;
use geoforge_products::creatures::{Abundance, Creature};
use geoforge_render::{Legend, ramp, render_classes};
use image::RgbImage;

/// The map of them all; that of one is called `creatures/` and its id.
pub const MAP: &str = "creatures";

const LAND: [u8; 3] = [232, 230, 220];
const SEA: [u8; 3] = [203, 214, 224];
const DRIVEN_OUT: [u8; 3] = [214, 150, 140];
/// How many kinds, from few to many.
const KINDS: [(f64, [u8; 3]); 5] = [(0.0, [238, 235, 222]), (8.0, [200, 214, 150]), (16.0, [124, 176, 104]), (28.0, [44, 120, 84]), (45.0, [16, 62, 66])];

/// What `name` is a map of: `None` if of no animals, and no id if of them all.
#[must_use]
pub fn asked(name: &str) -> Option<Option<&str>> {
    let rest = name.strip_prefix(MAP)?;
    if rest.is_empty() { Some(None) } else { rest.strip_prefix('/').map(Some) }
}

/// The world's animal called `id`.
///
/// # Errors
/// If it has none.
pub fn called<'a>(products: &'a Products, id: &str) -> Result<&'a Creature> {
    let found = products.creatures().and_then(|t| t.rows.values().find(|c| c.kind.id == id));
    found.ok_or_else(|| PipelineError::Invalid(format!("no {id} lives on this world")))
}

/// How a kind's range is told: all its year, its summers or its winters, the darker the more.
fn colour(p: Presence) -> (&'static str, [u8; 3]) {
    match p {
        Presence::DrivenOut => ("Driven out by people", DRIVEN_OUT),
        Presence::Lives(Abundance::Common, Season::AllYear) => ("Common", [22, 104, 70]),
        Presence::Lives(Abundance::Uncommon, Season::AllYear) => ("Uncommon", [92, 166, 104]),
        Presence::Lives(Abundance::Rare, Season::AllYear) => ("Rare", [172, 210, 150]),
        Presence::Lives(Abundance::Common | Abundance::Uncommon, Season::Summer) => ("In summer", [226, 148, 40]),
        Presence::Lives(Abundance::Rare, Season::Summer) => ("In summer, rare", [240, 200, 130]),
        Presence::Lives(Abundance::Common | Abundance::Uncommon, Season::Winter) => ("In winter", [58, 108, 186]),
        Presence::Lives(Abundance::Rare, Season::Winter) => ("In winter, rare", [150, 180, 220]),
    }
}

/// The map of how many kinds live where, or of where the one called `id` does, with its key.
///
/// # Errors
/// If there is no such kind, or on a grid without a raster form.
pub fn drawn(id: Option<&str>, living: &Living, (products, grid, radius_km): (&Products, &AnyGrid, f64)) -> Result<Option<(RgbImage, Legend)>> {
    let Some(all) = products.creatures() else { return Ok(None) };
    let draw = |cells: Vec<[u8; 3]>| render_classes(&cells.into_iter().map(Some).collect::<Vec<_>>(), grid, Some((products, radius_km)));
    let Some(id) = id else {
        let many = living.how_many(all);
        return Ok(Some((draw(many.iter().map(|&n| ramp(&KINDS, f64::from(n))).collect())?, Legend::Ramp { stops: KINDS.to_vec(), units: "kinds of animal" })));
    };
    let lives = living.everywhere(called(products, id)?);
    let cells = lives.iter().enumerate().map(|(c, p)| p.map_or(if living.is_sea(c) { SEA } else { LAND }, |p| colour(p).1)).collect();
    // The key tells only what the map has.
    let all = [Abundance::Common, Abundance::Uncommon, Abundance::Rare].into_iter();
    let told = [Season::AllYear, Season::Summer, Season::Winter].into_iter().flat_map(|s| all.clone().map(move |a| Presence::Lives(a, s))).chain([Presence::DrivenOut]);
    let mut key: Vec<(String, [u8; 3])> = told.filter(|p| lives.contains(&Some(*p))).map(|p| (colour(p).0.to_string(), colour(p).1)).collect();
    key.dedup();
    Ok(Some((draw(cells)?, Legend::Classes(key))))
}
