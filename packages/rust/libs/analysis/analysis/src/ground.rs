//! What the rule-based views (resources, soils, hazards) read from a generated world, per
//! cell, gathered once from the stored products.

use crate::koppen::{self, Koppen, KoppenRules};
use geoforge_body::BodyContext;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::product::ProductId;
use geoforge_physics::energy_balance::{EARTH_HEAT_TRANSPORT, Radiation};
use geoforge_products::Products;
use geoforge_products::surface::GeologicProvince;
pub use geoforge_silt::Silt;
use std::borrow::Cow;

/// A world's ground, cell by cell.
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    /// Below sea level on a world with seas.
    pub sea: Vec<bool>,
    pub elevation: Vec<f64>,
    pub lat: Vec<f64>,
    pub province: Vec<Option<GeologicProvince>>,
    /// Rock slug, "" where none.
    pub rock: Vec<&'a str>,
    /// Rock age, Ma.
    pub rock_age: &'a [f32],
    /// How long the crust under it has stood unworked, Ma; the rock's age where not known.
    pub basement_age: &'a [f32],
    /// Whether the climate layer ran; if not, temperatures are the energy balance's, with no
    /// rain, no Köppen class, and no soil, timber or weather hazards.
    pub climate: bool,
    /// Whether the world has surface liquid water: soil is worked by water and life, regolith
    /// where none ever was.
    pub wet: bool,
    pub temperature: Cow<'a, [f32]>,
    pub temperature_range: Cow<'a, [f32]>,
    pub precipitation: Cow<'a, [f32]>,
    pub koppen: Vec<Option<Koppen>>,
    /// Highest Strahler order of a river through the cell, 0 for none.
    pub river_order: Vec<u8>,
    /// A closed (salt) lake.
    pub salt_lake: Vec<bool>,
    /// In a basin with no outlet to the sea.
    pub closed_basin: Vec<bool>,
    /// Biome slug, "" where none.
    pub biome: Vec<&'a str>,
    /// Steepest drop to a neighbour, m per km; to the water's edge, not the sea floor.
    pub slope: Vec<f64>,
    /// Relief within 20 km, m; 0 where not known.
    pub relief: Cow<'a, [f32]>,
    /// The plains great rivers laid down.
    pub silt: Silt,
}

/// The products a [`Ground`] reads.
pub const READS: [ProductId; 14] = [
    ProductId::Provinces,
    ProductId::Lithology,
    ProductId::RockAge,
    ProductId::ThermotectonicAge,
    ProductId::Elevation,
    ProductId::Relief,
    ProductId::Temperature,
    ProductId::TemperatureRange,
    ProductId::Precipitation,
    ProductId::PrecipitationWarmShare,
    ProductId::Rivers,
    ProductId::Lakes,
    ProductId::Watersheds,
    ProductId::Biome,
];

impl<'a> Ground<'a> {
    /// `None` until every product in [`READS`] is stored.
    #[must_use]
    pub fn read(p: &'a Products, grid: &'a dyn Grid, body: &BodyContext) -> Option<Self> {
        if READS.iter().all(|&id| p.contains(id)) { Self::read_partial(p, grid, body) } else { None }
    }

    /// The ground of whatever layers the body has: `None` until its solid surface (elevation,
    /// provinces, lithology, rock age) is stored. Where hydrology or biomes did not run there
    /// are no rivers, lakes, closed basins or biomes; where the climate did not run, each
    /// latitude has the temperature and seasons of the body's energy balance, no rain and no
    /// Köppen class.
    #[must_use]
    pub fn read_partial(p: &'a Products, grid: &'a dyn Grid, body: &BodyContext) -> Option<Self> {
        let elev: Vec<f64> = p.elevation()?.values.iter().map(|&v| f64::from(v)).collect();
        let n = grid.len();
        let (provinces, lithology) = (p.provinces()?, p.lithology()?);
        let rock_age = &p.rock_age()?.values;
        let radius_km = body.exterior.radius_km;
        let sea_world = body.interior.has_surface_liquid_water();
        let lat: Vec<f64> = (0..n).map(|c| grid.center(c as Cell).to_lat_lon().lat_deg).collect();
        let spacing_km = grid.spacing_rad() * radius_km;
        // Land stands above the water, not above the sea floor under it.
        let foot = |e: f64| if sea_world { e.max(0.0) } else { e };
        let slope = (0..n).map(|c| grid.neighbors(c as Cell).iter().map(|nb| (elev[c] - foot(elev[nb as usize])).max(0.0)).fold(0.0, f64::max) / spacing_km).collect();
        let (climate, temperature, temperature_range, precipitation) = match (p.temperature(), p.temperature_range(), p.precipitation()) {
            (Some(t), Some(r), Some(w)) => (true, Cow::Borrowed(t.values.as_slice()), Cow::Borrowed(r.values.as_slice()), Cow::Borrowed(w.values.as_slice())),
            _ => {
                let (t, r) = balance_climate(body, &lat);
                (false, Cow::Owned(t), Cow::Owned(r), Cow::Owned(vec![0.0; n]))
            }
        };
        let (river_order, salt_lake, closed_basin) = waters(p, n);
        let relief = p.relief().map_or_else(|| Cow::Owned(vec![0.0; n]), |r| Cow::Borrowed(r.values.as_slice()));
        // With no relief there is no telling plains.
        let silt = p.rivers().filter(|_| p.relief().is_some()).map_or_else(|| Silt::none(n), |rivers| Silt::laid(grid, radius_km, (&elev, &relief), rivers));
        Some(Self {
            grid,
            radius_km,
            sea: elev.iter().map(|&e| sea_world && e < 0.0).collect(),
            province: (0..n).map(|c| provinces.row_at(c as Cell).map(|r| r.kind)).collect(),
            rock: (0..n).map(|c| lithology.row_at(c as Cell).map_or("", |r| r.slug.as_str())).collect(),
            rock_age,
            basement_age: p.thermotectonic_age().map_or(rock_age, |f| &f.values),
            climate,
            wet: sea_world,
            temperature,
            temperature_range,
            precipitation,
            koppen: koppen::map(p, sea_world, &KoppenRules::default()).unwrap_or_else(|| vec![None; n]),
            river_order,
            salt_lake,
            closed_basin,
            biome: p.biome().map_or_else(|| vec![""; n], |biome| (0..n).map(|c| biome.row_at(c as Cell).map_or("", |r| r.slug.as_str())).collect()),
            lat,
            elevation: elev,
            slope,
            relief,
            silt,
        })
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.sea.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.sea.is_empty()
    }

    /// The cell's Köppen group letter ('B' for arid), or ' ' at sea.
    #[must_use]
    pub fn group(&self, c: usize) -> char {
        self.koppen[c].map_or(' ', |k| k.code().as_bytes()[0] as char)
    }

    #[must_use]
    pub fn code(&self, c: usize) -> &'static str {
        self.koppen[c].map_or("", Koppen::code)
    }

    #[must_use]
    pub fn province_is(&self, c: usize, kinds: &[GeologicProvince]) -> bool {
        self.province[c].is_some_and(|p| kinds.contains(&p))
    }

    /// Coldest month, °C.
    #[must_use]
    pub fn coldest(&self, c: usize) -> f64 {
        f64::from(self.temperature[c]) - 0.5 * f64::from(self.temperature_range[c])
    }

    /// Warmest month, °C.
    #[must_use]
    pub fn warmest(&self, c: usize) -> f64 {
        f64::from(self.temperature[c]) + 0.5 * f64::from(self.temperature_range[c])
    }

    /// The cell or a neighbour has rock `slug`.
    #[must_use]
    pub fn touches_rock(&self, c: usize, slug: &str) -> bool {
        self.rock[c] == slug || self.grid.neighbors(c as Cell).iter().any(|n| self.rock[n as usize] == slug)
    }

    /// Land next to the sea.
    #[must_use]
    pub fn coast(&self, c: usize) -> bool {
        !self.sea[c] && self.grid.neighbors(c as Cell).iter().any(|n| self.sea[n as usize])
    }

    /// Cell area, km².
    #[must_use]
    pub fn area_km2(&self, c: usize) -> f64 {
        self.grid.area_sr(c as Cell) * self.radius_km * self.radius_km
    }

    /// Geodesic distance from `sources` over land, km, up to `max_km` (beyond: infinity).
    #[must_use]
    pub fn distance_over_land_km(&self, sources: impl IntoIterator<Item = Cell>, max_km: f64) -> Vec<f64> {
        geoforge_core::grid::distance_field(self.grid, sources, max_km / self.radius_km, |c| !self.sea[c as usize]).into_iter().map(|d| d * self.radius_km).collect()
    }

    /// Geodesic distance from `sources` over land and sea, km, up to `max_km`.
    #[must_use]
    pub fn distance_over_land_or_sea_km(&self, sources: impl IntoIterator<Item = Cell>, max_km: f64) -> Vec<f64> {
        geoforge_core::grid::distance_field(self.grid, sources, max_km / self.radius_km, |_| true).into_iter().map(|d| d * self.radius_km).collect()
    }
}

/// Each cell's river order, closed lakes and closed basins; none where hydrology did not run.
fn waters(p: &Products, n: usize) -> (Vec<u8>, Vec<bool>, Vec<bool>) {
    let mut river_order = vec![0u8; n];
    if let Some(rivers) = p.rivers() {
        for e in &rivers.edges {
            for k in [e.from, e.to] {
                if let Some(node) = rivers.nodes.get(k) {
                    let o = &mut river_order[node.cell as usize];
                    *o = (*o).max(e.attrs.strahler_order);
                }
            }
        }
    }
    let salt_lake = p.lakes().map_or_else(|| vec![false; n], |lakes| (0..n).map(|c| lakes.row_at(c as Cell).is_some_and(|l| l.endorheic)).collect());
    let closed_basin = p.watersheds().map_or_else(|| vec![false; n], |w| (0..n).map(|c| w.row_at(c as Cell).is_some_and(|w| !w.reaches_sea)).collect());
    (river_order, salt_lake, closed_basin)
}

/// Annual mean temperature (°C) and seasonal range (°C) at each latitude from the body's
/// energy balance, for a body whose climate layer did not run.
fn balance_climate(body: &BodyContext, lat: &[f64]) -> (Vec<f32>, Vec<f32>) {
    let radiation = Radiation::for_body(body, EARTH_HEAT_TRANSPORT, 0.0);
    let degrees: Vec<f64> = (-90..=90).map(f64::from).collect();
    let (zonal, _) = radiation.zonal_temperature(&degrees);
    let at = |l: f64| {
        let x = (l + 90.0).clamp(0.0, 180.0);
        let (i, f) = (x.floor().min(179.0) as usize, x - x.floor().min(179.0));
        zonal[i] + f * (zonal[i + 1] - zonal[i])
    };
    lat.iter().map(|&l| (at(l) as f32, radiation.seasonal_range(l).abs() as f32)).unzip()
}
