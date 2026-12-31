//! A map of a place on a made world: the ground ([`geoforge_local_terrain`]) and the country on
//! it ([`geoforge_local_country`]), as a page to look at and as files for other programs.
//!
//! Only what a hand changes is stored ([`mark`]): the same place on the same world gives the same map.

mod draw;
mod geo;
mod marked;
mod page;

pub use geoforge_local_marks::Marks;
pub use marked::{mark, marks, take_back};

use geoforge_core::grid::Cell;
use geoforge_core::seed::Seed;
use geoforge_local_country::Country;
use geoforge_local_country::here::Here;
use geoforge_local_marks::Hand;
use geoforge_local_sites::Site;
use geoforge_local_terrain::Terrain;
use geoforge_local_terrain::guide::{Guide, Reach};
use geoforge_local_terrain::window::Window;
use geoforge_names::Naming;
use geoforge_store::{Result, World};
use std::collections::{BTreeMap, BTreeSet};

/// How large a map, and how fine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// Its width and height, km.
    pub km: f64,
    /// A cell's width, km.
    pub cell_km: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self { km: 80.0, cell_km: 0.2 }
    }
}

/// A stretch of water, upstream to down: each point in cells from the north-west corner of the window,
/// and its flow there, m³/s.
pub type Run = Vec<(f64, f64, f64)>;

/// A river on the map.
pub struct River {
    pub name: String,
    pub runs: Vec<Run>,
    /// Its greatest flow on the map, m³/s.
    pub flow_m3_s: f64,
}

/// A map of a place.
pub struct LocalMap {
    pub world: String,
    pub centre: (f64, f64),
    pub options: Options,
    pub terrain: Terrain,
    pub country: Country,
    /// The castles, abbeys, ruins, forts and holy places that stand by themselves.
    pub sites: Vec<Site>,
    pub rivers: Vec<River>,
    /// The name of each culture on it, by key.
    pub cultures: BTreeMap<u64, String>,
    /// How many changes by hand are on it.
    pub changes: usize,
    /// The new places and castles that found no land to stand on.
    pub adrift: Vec<String>,
    seed: Seed,
    radius_km: f64,
}

/// Map the country about (`lat`, `lon`) on a generated world.
///
/// # Errors
/// If its layers up to the towns are not made, or the place is too near a pole or the map too large.
pub fn make(world: &World, lat: f64, lon: f64, options: Options) -> Result<LocalMap> {
    let w = world.snapshot()?;
    let root = world.manifest.root_seed;
    let radius_km = w.body.exterior.radius_km;
    let window = Window::new((lat, lon), options.km, options.cell_km, radius_km)?;
    let guide = Guide::read_near(&w.products, &w.grid, &w.body, root, geoforge_core::geom::UnitVec3::from_lat_lon(lat, lon), options.km * 0.8)?;
    let here = Here::read(&w.products, &w.grid, &w.body, root)?;
    let mut terrain = Terrain::make(&guide, window);
    let marks = marks(world)?;
    let hand = Hand::on(&marks, &terrain.window);
    geoforge_local_country::land::plant(&mut terrain, &hand);
    let mut country = Country::settle(&here, &guide, &terrain, &hand);
    let sites = geoforge_local_sites::raise(&here, &guide, &terrain, &mut country, &hand);
    let cultures = w.products.cultures().map(|p| p.table.rows.iter().map(|(k, c)| (k.0, c.name.clone())).collect()).unwrap_or_default();
    let rivers = rivers(&here, &guide, &terrain.window);
    let changes = marked::shown(&marks, &terrain.window);
    let stands: BTreeSet<Seed> = country.places.iter().map(|p| p.spot.seed).chain(sites.iter().map(|s| s.seed)).collect();
    let adrift = marked::adrift(&marks, &terrain.window, &stands);
    Ok(LocalMap { world: world.manifest.focus_name.clone(), centre: (lat, lon), options, rivers, terrain, country, sites, cultures, changes, adrift, seed: root.child(b"local"), radius_km })
}

/// The world's rivers where they cross the window, each named by those who live at its end.
fn rivers(here: &Here<'_>, guide: &Guide<'_>, w: &Window) -> Vec<River> {
    let mut by: BTreeMap<Cell, Vec<Run>> = BTreeMap::new();
    for course in &guide.courses {
        let spots = course.reaches.iter().map(|r: &Reach| {
            let (x, y) = w.position(r.at);
            (x, y, r.flow_m3_s)
        });
        let on = |p: &(f64, f64, f64)| p.0 >= -4.0 && p.1 >= -4.0 && p.0 < w.width as f64 + 4.0 && p.1 < w.height as f64 + 4.0;
        let spots: Vec<_> = spots.collect();
        by.entry(course.river).or_default().extend(spots.chunk_by(|a, b| on(a) && on(b)).filter(|run| run.len() > 1).map(<[_]>::to_vec));
    }
    // The great ones have their names on the world's map already.
    let great: BTreeMap<Cell, &str> = here.products.features().into_iter().flat_map(|t| t.rows.values()).filter_map(|f| Some((*f.course.first()?, f.name.as_str()))).collect();
    let named = by.into_iter().filter(|(_, runs)| !runs.is_empty()).map(|(c, runs)| {
        // Whoever holds the map's end of it names it, so it is one name on every map.
        let culture = here.products.cultures().and_then(|p| p.owner_of(c));
        let name = great.get(&c).map_or_else(|| here.name(culture, Naming::River, here.of_cell(b"river", c)), ToString::to_string);
        let flow_m3_s = runs.iter().flatten().map(|p| p.2).fold(0.0, f64::max);
        River { name, runs, flow_m3_s }
    });
    let mut out: Vec<River> = named.collect();
    out.sort_by(|a, b| b.flow_m3_s.total_cmp(&a.flow_m3_s));
    out
}

impl LocalMap {
    /// The map as one self-contained page: it pans, zooms, and tells of each place.
    ///
    /// # Errors
    /// If the picture cannot be encoded.
    pub fn page(&self) -> Result<String> {
        page::page(self, None)
    }

    /// The page with tools to change the map, which sends what is changed to `keep` ([`Marks`] as
    /// JSON), and asks `back` to take back all changes on it.
    ///
    /// # Errors
    /// If the picture cannot be encoded.
    pub fn page_to_change(&self, keep: &str, back: &str) -> Result<String> {
        page::page(self, Some((keep, back)))
    }

    /// Everything to write in a map's directory: each file's name and what it holds.
    ///
    /// # Errors
    /// If a picture cannot be encoded.
    pub fn files(&self) -> Result<Vec<(&'static str, Vec<u8>)>> {
        let base = draw::base(self);
        let html = page::page_with(self, base.clone().image(), None)?;
        let png = geoforge_render::png(&base.with_ways(self).into())?;
        let mut out = vec![("map.html", html.into_bytes()), ("map.png", png)];
        out.extend(geo::files(self)?);
        Ok(out)
    }

    /// Write its files in a directory.
    ///
    /// # Errors
    /// If a picture cannot be encoded or a file cannot be written.
    pub fn write(&self, dir: &std::path::Path) -> Result<()> {
        std::fs::create_dir_all(dir)?;
        self.files()?.into_iter().try_for_each(|(name, bytes)| Ok(geoforge_files::write_whole(&dir.join(name), bytes)?))
    }

    /// The size of the part shown, in cells.
    fn shown(&self) -> (usize, usize) {
        let w = &self.terrain.window;
        (w.width - 2 * w.margin, w.height - 2 * w.margin)
    }

    /// The people who live on the map.
    #[must_use]
    pub fn people(&self) -> f64 {
        self.country.places.iter().filter(|p| self.terrain.window.shown(p.spot.cell)).map(|p| p.spot.people).sum()
    }
}

/// A way of cells as points in cells, its corners eased.
fn eased(w: &Window, cells: &[usize]) -> Vec<(f64, f64)> {
    let mut p: Vec<(f64, f64)> = cells.iter().map(|&i| ((i % w.width) as f64 + 0.5, (i / w.width) as f64 + 0.5)).collect();
    for _ in 0..3 {
        let old = p.clone();
        for k in 1..p.len().saturating_sub(1) {
            let mean = |of: fn(&(f64, f64)) -> f64| 0.25 * of(&old[k - 1]) + 0.5 * of(&old[k]) + 0.25 * of(&old[k + 1]);
            p[k] = (mean(|p| p.0), mean(|p| p.1));
        }
    }
    p
}
