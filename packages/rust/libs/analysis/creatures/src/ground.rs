//! What a world offers animals, cell by cell.

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::product::ProductId;
use geoforge_products::Products;
use geoforge_products::creatures::{Abundance, Kind, Moves, Span, Winters};
use rayon::prelude::*;
use std::collections::BTreeMap;

/// Sea this near to land is coast, km.
const COAST_KM: f64 = 150.0;
/// Sea no deeper than this was dry land in an ice age, m.
const SHELF_M: f32 = -120.0;
/// A strait that animals have crossed when it was dry, or frozen, km.
const BRIDGE_KM: f64 = 400.0;
/// The sea freezes over where its coldest month is below this, °C.
const FROZEN_C: f32 = -12.0;

/// The seas, as a kind's `lives` calls them, coast and open, from the cold ones on.
pub const SEAS: [&str; 6] = ["cold_coast", "coast", "warm_coast", "cold_ocean", "ocean", "warm_ocean"];

/// What is at each cell.
pub struct Ground {
    /// Which of `habitats`.
    pub habitat: Vec<u16>,
    /// The biomes' slugs and then [`SEAS`].
    pub habitats: Vec<String>,
    pub coldest_c: Vec<f32>,
    pub elevation_m: Vec<f32>,
    pub area_km2: Vec<f64>,
}

impl Ground {
    /// The ground of `on`'s cells, read from a world made on `grid`.
    ///
    /// # Errors
    /// If the world has no climate or biomes yet.
    pub fn of(p: &Products, grid: &dyn Grid, on: &dyn Grid, body: &BodyContext) -> Result<Self, Error> {
        let missing = Error::MissingInput;
        let biome = p.biome().ok_or(missing(ProductId::Biome))?;
        let t = &p.temperature().ok_or(missing(ProductId::Temperature))?.values;
        let range = &p.temperature_range().ok_or(missing(ProductId::TemperatureRange))?.values;
        let elevation = &p.elevation().ok_or(missing(ProductId::Elevation))?.values;
        let km = body.exterior.radius_km;
        let from: Vec<usize> = on.cells().into_par_iter().map(|c| grid.locate(on.center(c)) as usize).collect();
        let mut habitats: Vec<String> = Vec::new();
        let mut number: BTreeMap<u32, u16> = BTreeMap::new();
        for (key, row) in biome.table.iter() {
            number.insert(key.0 as u32, habitats.len() as u16);
            habitats.push(row.slug.clone());
        }
        let ocean = habitats.iter().position(|h| h == "ocean").map(|i| i as u16);
        let first_sea = habitats.len() as u16;
        habitats.extend(SEAS.map(String::from));
        let mut habitat: Vec<u16> = from.iter().map(|&c| number.get(&biome.owner.values[c]).copied().unwrap_or(0)).collect();
        let is_sea: Vec<bool> = habitat.iter().map(|&h| Some(h) == ocean).collect();
        let shore = on.cells().filter(|&c| !is_sea[c as usize]);
        let off = distance_field(on, shore, COAST_KM / km, |_| true);
        for (c, h) in habitat.iter_mut().enumerate().filter(|(c, _)| is_sea[*c]) {
            let (coast, t) = (off[c].is_finite(), t[from[c]]);
            let warmth = |cold: f32| if t < cold { 0 } else { 1 + u16::from(t >= 20.0) };
            *h = first_sea + if coast { warmth(10.0) } else { 3 + warmth(8.0) };
        }
        Ok(Self {
            habitat,
            habitats,
            coldest_c: from.iter().map(|&c| t[c] - range[c] / 2.0).collect(),
            elevation_m: from.iter().map(|&c| elevation[c]).collect(),
            area_km2: on.cells().map(|c| on.area_sr(c) * km * km).collect(),
        })
    }

    pub fn is_sea(&self, c: usize) -> bool {
        usize::from(self.habitat[c]) + SEAS.len() >= self.habitats.len()
    }

    /// How many of `kind` one cell can hold.
    pub fn at(&self, kind: &Kind, c: Cell) -> Option<Abundance> {
        let Span { from: low, to: high } = kind.coldest_month_c;
        self.one(&kind.lives, low, high, c)
    }

    /// The same for its winters.
    pub fn winter_at(&self, kind: &Kind, c: Cell) -> Option<Abundance> {
        kind.winters.as_ref().and_then(|w| self.one(&w.lives, w.above_c, f64::INFINITY, c))
    }

    fn one(&self, lives: &BTreeMap<String, Abundance>, low: f64, high: f64, c: Cell) -> Option<Abundance> {
        let c = c as usize;
        lives.get(&self.habitats[usize::from(self.habitat[c])]).copied().filter(|_| (low..=high).contains(&f64::from(self.coldest_c[c])))
    }

    fn of_habitats(&self, lives: &BTreeMap<String, Abundance>) -> Vec<Option<Abundance>> {
        self.habitats.iter().map(|h| lives.get(h).copied()).collect()
    }

    /// How many of `kind` each cell can hold.
    pub fn suits(&self, kind: &Kind) -> Vec<Option<Abundance>> {
        let Span { from: low, to: high } = kind.coldest_month_c;
        self.within(&kind.lives, low, high)
    }

    /// The same for its winters.
    pub fn winters(&self, winters: &Winters) -> Vec<Option<Abundance>> {
        self.within(&winters.lives, winters.above_c, f64::INFINITY)
    }

    fn within(&self, lives: &BTreeMap<String, Abundance>, low: f64, high: f64) -> Vec<Option<Abundance>> {
        let by = self.of_habitats(lives);
        self.habitat.iter().zip(&self.coldest_c).map(|(&h, &t)| by[usize::from(h)].filter(|_| (low..=high).contains(&f64::from(t)))).collect()
    }

    /// How far `kind` gets over each cell's ground where that does not feed it, km.
    pub fn bears(&self, kind: &Kind) -> Vec<f64> {
        let flies = kind.moves == Moves::Flies;
        let of_the_sea = !kind.lives.keys().any(|h| !SEAS.contains(&h.as_str()));
        let barren = kind.barren_km.unwrap_or(if flies { 1500.0 } else { 500.0 });
        let crosses = kind.crosses_km.unwrap_or(if flies { 600.0 } else { 25.0 });
        let on_ice = if kind.coldest_month_c.from < -30.0 { crosses.max(BRIDGE_KM) } else { crosses };
        let ice = self.habitats.iter().position(|h| h == "ice_sheet");
        (0..self.habitat.len())
            .map(|c| match (of_the_sea, self.is_sea(c)) {
                (true, true) => kind.crosses_km.unwrap_or(1e6),
                (true, false) => {
                    if flies {
                        300.0
                    } else {
                        0.001
                    }
                }
                (false, true) if self.elevation_m[c] > SHELF_M => crosses.max(BRIDGE_KM),
                (false, true) if self.coldest_c[c] < FROZEN_C => on_ice,
                (false, true) => crosses,
                (false, false) if Some(usize::from(self.habitat[c])) == ice => barren / 2.0,
                (false, false) => barren,
            })
            .collect()
    }
}

/// Where `at` (latitude, longitude) is on `grid`.
pub fn cell_at(grid: &dyn Grid, at: [f64; 2]) -> Cell {
    grid.locate(UnitVec3::from_lat_lon(at[0].clamp(-90.0, 90.0), at[1]))
}
