//! What a hand has changed on a world's local maps, kept among the world's edits.

use crate::Options;
use geoforge_core::geom::UnitVec3;
use geoforge_core::seed::Seed;
use geoforge_local_marks::{At, Marks};
use geoforge_local_terrain::window::Window;
use geoforge_store::{Result, StoreError, World};
use std::collections::BTreeSet;

const FILE: &str = "local.json";

fn path(world: &World) -> String {
    let file = world.edits_dir().join(FILE);
    file.strip_prefix(&world.root).unwrap_or(&file).to_string_lossy().into_owned()
}

/// Everything changed on the local maps of `world`.
///
/// # Errors
/// If what is kept cannot be read.
pub fn marks(world: &World) -> Result<Marks> {
    Ok(world.load_doc(&path(world))?.unwrap_or_default())
}

/// Change the local maps of `world` by `more`.
///
/// # Errors
/// If something in it cannot be, when nothing changes, or the world cannot be written.
pub fn mark(world: &World, more: Marks) -> Result<()> {
    change(world, |all| all.add(more).map_err(StoreError::Invalid))
}

/// Take back every change on the map of (`lat`, `lon`).
///
/// # Errors
/// If there is no such map, or the world cannot be written.
pub fn take_back(world: &World, lat: f64, lon: f64, options: Options) -> Result<()> {
    let w = Window::new((lat, lon), options.km, options.cell_km, world.load_body()?.exterior.radius_km)?;
    change(world, |all| {
        all.take_back(|p| on(&w, p));
        Ok(())
    })
}

/// Whether `p` is on the part of `w` that is shown.
fn on(w: &Window, p: At) -> bool {
    w.cell(UnitVec3::from_lat_lon(p[0], p[1])).is_some_and(|i| w.shown(i))
}

/// How many of the changes in `all` a map of `w` shows.
pub(crate) fn shown(all: &Marks, w: &Window) -> usize {
    let begin = all.places.iter().chain(&all.sites).map(|m| m.at).chain(all.ground.iter().map(|s| s.line[0])).chain(all.ways.iter().map(|w| w.line[0]));
    begin.filter(|&p| on(w, p)).count()
}

/// What is new on a map of `w` and does not stand there.
pub(crate) fn adrift(all: &Marks, w: &Window, stands: &BTreeSet<Seed>) -> Vec<String> {
    let new = all.places.iter().chain(&all.sites).filter(|m| m.new && on(w, m.at) && !stands.contains(&m.seed()));
    new.map(|m| m.name.clone().or_else(|| m.kind.clone()).unwrap_or_default()).collect()
}

fn change(world: &World, how: impl FnOnce(&mut Marks) -> Result<()>) -> Result<()> {
    let _lock = world.lock()?;
    let mut all = marks(world)?;
    how(&mut all)?;
    std::fs::create_dir_all(world.edits_dir())?;
    world.save_doc(&path(world), &all)
}
