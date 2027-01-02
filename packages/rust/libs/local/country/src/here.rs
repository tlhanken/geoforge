//! What a local map's country reads of the world it lies in.

use geoforge_analysis::ground::Ground;
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, cells_within};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::{Seed, unit};
use geoforge_local_terrain::window::Window;
use geoforge_names::{Naming, Style};
use geoforge_people::herds::Herds;
use geoforge_people::land::{self, Gives};
use geoforge_people::technology::{self, MEANS};
use geoforge_products::Products;
use geoforge_products::surface::{Culture, Living};
use std::collections::BTreeMap;

/// World cells wider than this are settled block by block, km.
const BLOCK_KM: f64 = 45.0;

/// The world about a map.
pub struct Here<'a> {
    pub products: &'a Products,
    pub grid: &'a AnyGrid,
    pub ground: Ground<'a>,
    /// Where its herders go through the year.
    pub herds: Herds,
    pub seed: Seed,
    /// The seed whose draws the place reports count deposits by.
    pub deposits: Seed,
    gives: Vec<Gives>,
    styles: BTreeMap<Key, Style>,
}

/// What a world cell's people are like.
#[derive(Debug, Clone, Copy)]
pub struct Folk<'a> {
    /// People on a square kilometre, townspeople among them.
    pub density: f64,
    /// Those outside towns the world map shows.
    pub rural: f64,
    pub technology: f64,
    pub living: Living,
    pub culture: Option<(Key, &'a Culture)>,
    /// The people its fields could feed on a square kilometre.
    pub fields: f64,
}

impl<'a> Here<'a> {
    /// Read the people of a generated world, and what they live by.
    ///
    /// # Errors
    /// If its layers up to the people are not made.
    pub fn read(products: &'a Products, grid: &'a AnyGrid, body: &BodyContext, root: Seed) -> Result<Self, Error> {
        let need = |id: ProductId| if products.contains(id) { Ok(()) } else { Err(Error::MissingInput(id)) };
        [ProductId::Population, ProductId::Technology].into_iter().try_for_each(need)?;
        let ground = Ground::read(products, grid, body).ok_or(Error::MissingInput(ProductId::Biome))?;
        let gives = land::all(&ground, products)?;
        let seed = root.child(b"local");
        let named = products.cultures().map(|p| p.table.rows.iter()).into_iter().flatten().filter(|(_, c)| !c.namer.is_empty());
        let styles = named.map(|(k, c)| Ok((*k, Style::of(&c.namer, seed.0).map_err(|e| Error::Invalid(format!("the namer of {}: {e}", c.name)))?))).collect::<Result<_, Error>>()?;
        Ok(Self { herds: Herds::of(products, &ground)?, products, grid, gives, styles, seed, deposits: root.child(b"deposits"), ground })
    }

    /// The people of world cell `c`; none at sea or where nobody has come.
    #[must_use]
    pub fn folk(&self, c: Cell) -> Option<Folk<'a>> {
        let i = c as usize;
        let of = |id: ProductId| self.products.get(id).and_then(|p| p.scalar()).map_or(0.0, |f| f64::from(f.values[i]));
        let density = of(ProductId::Population);
        if density <= 0.0 || self.ground.sea[i] {
            return None;
        }
        let technology = of(ProductId::Technology);
        let culture = self.products.cultures().and_then(|p| Some((p.owner_of(c)?, p.row_at(c)?)));
        Some(Folk {
            density,
            rural: density * (1.0 - geoforge_towns::in_towns(technology)),
            technology,
            living: culture.map(|(_, c)| c.living).unwrap_or_default(),
            culture,
            fields: self.gives[i].fields(&technology::means(&MEANS, technology)),
        })
    }

    /// A world cell's height and width, degrees.
    fn steps(&self) -> (f64, f64) {
        self.grid.as_equirect().map_or((1.0, 1.0), |g| (g.lat_res_deg(), g.lon_res_deg()))
    }

    /// World cell `c`'s area, km².
    #[must_use]
    pub fn area_km2(&self, c: Cell) -> f64 {
        self.ground.area_km2(c as usize)
    }

    /// The seed of what lies in world cell `c`, whichever map shows it.
    #[must_use]
    pub fn of_cell(&self, label: &[u8], c: Cell) -> Seed {
        self.seed.child(label).child_u64(b"cell", u64::from(c))
    }

    /// A name the people of a culture would give.
    #[must_use]
    pub fn name(&self, culture: Option<Key>, naming: Naming, seed: Seed) -> String {
        culture.and_then(|k| self.styles.get(&k)).map_or_else(|| geoforge_names::name(seed.0), |s| s.name(naming, seed.0))
    }

    /// The world cells a map touches.
    #[must_use]
    pub fn cells(&self, w: &Window) -> Vec<Cell> {
        let met: std::collections::BTreeSet<Cell> = self.blocks(w).into_iter().map(|b| b.cell).collect();
        met.into_iter().collect()
    }

    /// The blocks of world cells a map touches.
    #[must_use]
    pub fn blocks(&self, w: &Window) -> Vec<Block> {
        // A point every kilometre or so is enough to meet each block.
        let step = (1.0 / w.cell_km).max(1.0);
        let of = self.across(w);
        let along = |cells: usize| (0..=(cells as f64 / step).ceil() as usize).map(move |k| (k as f64 * step).min(cells as f64));
        let point = |x: f64, y: f64| {
            let (lat, lon) = w.at(x, y);
            UnitVec3::from_lat_lon(lat.clamp(-89.9, 89.9), lon)
        };
        let met: std::collections::BTreeSet<Block> = along(w.height).flat_map(|y| along(w.width).map(move |x| (x, y))).map(|(x, y)| Block::at(self, point(x, y), of)).collect();
        met.into_iter().collect()
    }

    /// The blocks of every world cell within `km` of a map.
    #[must_use]
    pub fn blocks_about(&self, w: &Window, km: f64) -> Vec<Block> {
        let of = self.across(w);
        let (lat, lon) = w.at(w.width as f64 / 2.0, w.height as f64 / 2.0);
        let corner = (w.width as f64).hypot(w.height as f64) / 2.0 * w.cell_km;
        let middle = self.grid.locate(UnitVec3::from_lat_lon(lat, lon));
        let cells = cells_within(self.grid, &[middle], (corner + km) / self.ground.radius_km + self.grid.spacing_rad(), |_| true);
        cells.into_iter().flat_map(|cell| (0..of * of).map(move |n| Block { cell, of, x: n % of, y: n / of })).collect()
    }

    /// How many blocks a world cell is across.
    fn across(&self, w: &Window) -> u32 {
        (self.grid.spacing_rad().to_degrees() * w.cell_km / w.lat_step / BLOCK_KM).ceil().max(1.0) as u32
    }
}

/// A piece of a world cell, whose places are drawn together: the `x`th from the west and `y`th
/// from the north of `of` each way.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Block {
    pub cell: Cell,
    pub of: u32,
    pub x: u32,
    pub y: u32,
}

impl Block {
    /// A world cell all in one.
    #[must_use]
    pub fn whole(cell: Cell) -> Self {
        Self { cell, of: 1, x: 0, y: 0 }
    }

    /// The one a point lies in, where each cell is `of` across.
    fn at(here: &Here<'_>, p: UnitVec3, of: u32) -> Self {
        let cell = here.grid.locate(p);
        let (middle, at) = (here.grid.center(cell).to_lat_lon(), p.to_lat_lon());
        let (high, wide) = here.steps();
        let part = |off: f64, step: f64| (((off / step + 0.5) * f64::from(of)) as u32).min(of - 1);
        let east = (at.lon_deg - middle.lon_deg + 540.0).rem_euclid(360.0) - 180.0;
        Self { cell, of, x: part(east, wide), y: part(middle.lat_deg - at.lat_deg, high) }
    }

    /// Somewhere in it.
    #[must_use]
    pub fn within(self, here: &Here<'_>, s: Seed) -> Option<UnitVec3> {
        let middle = here.grid.center(self.cell).to_lat_lon();
        let (high, wide) = here.steps();
        let along = |k: u32, label: &[u8]| (f64::from(k) + unit(s.child(label))) / f64::from(self.of) - 0.5;
        let lat = middle.lat_deg - along(self.y, b"y") * high;
        (lat.abs() < 90.0).then(|| UnitVec3::from_lat_lon(lat, middle.lon_deg + along(self.x, b"x") * wide))
    }
}

/// A normal draw.
#[must_use]
pub fn normal(seed: Seed) -> f64 {
    (-2.0 * unit(seed.child(b"r")).max(1e-300).ln()).sqrt() * (std::f64::consts::TAU * unit(seed.child(b"a"))).cos()
}

/// `x` as a whole number, up as often as it is past the last one.
#[must_use]
pub fn whole(x: f64, seed: Seed) -> usize {
    (x + unit(seed)).floor().max(0.0) as usize
}
