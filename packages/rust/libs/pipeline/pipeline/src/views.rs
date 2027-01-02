//! Derived views: maps that are pure functions of stored products (and the body). They are
//! worked out when rendered or exported and never stored, so they cannot go stale and cost
//! nothing to keep.
//!
//! Three kinds: **class maps** (Köppen, soils, lightning tiers), exported as exact-colour PNGs
//! with a legend; **chance maps** (each deposit kind, each hazard, fertility, timber),
//! exported as 8-bit grayscale PNGs, 0–255 for 0–1, with a note of what 1 means; and
//! **quantity maps** (sea-level pressure), exported as 16-bit grayscale PNGs with the range
//! and units.

use geoforge_analysis::dunes::Dunes;
use geoforge_analysis::ground::{self, Ground};
use geoforge_analysis::hazards::{self, Hazard, Lightning, Measure};
use geoforge_analysis::koppen::{self, Koppen, KoppenRules};
use geoforge_analysis::oceans::{Reef, SeaIce};
use geoforge_analysis::resources::{self, Soil};
use geoforge_body::BodyContext;
use geoforge_core::grid::{AnyGrid, Cell, Grid};
use geoforge_core::product::ProductId;
use geoforge_deposits::Deposit;
use geoforge_folk::Folk;
use geoforge_folk::ways::{self, Ways};
use geoforge_people::herds::{self, Herds};
use geoforge_products::Products;
use geoforge_tides::TideRange;
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum View {
    /// True colour from space, without clouds.
    Appearance,
    /// Köppen–Geiger climate classes.
    Koppen,
    /// Soil classes.
    Soil,
    /// Soil fertility for farming.
    Fertility,
    /// Standing timber.
    Timber,
    /// Chance a 10,000 km² region holds a deposit of this kind.
    Deposit(Deposit),
    /// Chance of this hazard in a 10,000 km² region in a year.
    Hazard(Hazard),
    /// Lightning tiers.
    Lightning,
    /// Sea-level pressure in January (`false`) or July (`true`).
    Pressure { july: bool },
    /// Sand seas by their dunes' form.
    Dunes,
    /// Sea ice: none, seasonal or perennial.
    SeaIce,
    /// Coral reefs and atolls.
    Reefs,
    /// The sea's productivity.
    Productivity,
    /// How far the sea rises from low water to high at the springs.
    Tides,
    /// Where herders are in summer and in winter.
    Herding,
    /// The share of a place's people who live among those of another culture.
    Mixing,
    /// How much of a place's people's descent is from other peoples than its culture's.
    Ancestry,
    /// What each people is, by how it lives and where.
    Ways,
}

impl View {
    /// Every view.
    #[must_use]
    pub fn all() -> Vec<Self> {
        let mut v = vec![Self::Appearance, Self::Koppen, Self::Soil, Self::Fertility, Self::Timber];
        v.extend(Deposit::ALL.map(Self::Deposit));
        v.extend(Hazard::ALL.map(Self::Hazard));
        v.push(Self::Lightning);
        v.extend([Self::Pressure { july: false }, Self::Pressure { july: true }, Self::Dunes]);
        v.extend([Self::SeaIce, Self::Reefs, Self::Productivity, Self::Tides, Self::Herding, Self::Mixing, Self::Ancestry, Self::Ways]);
        v
    }

    /// Views by group name: `appearance` (true colour), `climate_maps` (Köppen, pressure, dunes),
    /// `oceans` (sea ice, reefs, productivity, tides), `resources` (deposits, soils, fertility,
    /// timber), `hazards` or `peoples` (herding, mixing, ancestry, ways).
    #[must_use]
    pub fn group(name: &str) -> Option<Vec<Self>> {
        match name {
            "appearance" => Some(vec![Self::Appearance]),
            "climate_maps" => Some(Self::all().into_iter().filter(|v| matches!(v, Self::Koppen | Self::Pressure { .. } | Self::Dunes)).collect()),
            "oceans" => Some(vec![Self::SeaIce, Self::Reefs, Self::Productivity, Self::Tides]),
            "resources" => Some(Self::all().into_iter().filter(|v| matches!(v, Self::Soil | Self::Fertility | Self::Timber | Self::Deposit(_))).collect()),
            "hazards" => Some(Self::all().into_iter().filter(|v| matches!(v, Self::Hazard(_) | Self::Lightning)).collect()),
            "peoples" => Some(vec![Self::Herding, Self::Mixing, Self::Ancestry, Self::Ways]),
            _ => None,
        }
    }

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Appearance => "appearance",
            Self::Koppen => "koppen",
            Self::Soil => "soil",
            Self::Fertility => "fertility",
            Self::Timber => "timber",
            Self::Deposit(d) => d.slug(),
            Self::Hazard(h) => h.slug(),
            Self::Lightning => "lightning",
            Self::Pressure { july: false } => "pressure_jan",
            Self::Pressure { july: true } => "pressure_jul",
            Self::Dunes => "dunes",
            Self::SeaIce => "sea_ice",
            Self::Reefs => "reefs",
            Self::Productivity => "productivity",
            Self::Tides => "tides",
            Self::Herding => "herding",
            Self::Mixing => "mixing",
            Self::Ancestry => "ancestry",
            Self::Ways => "ways",
        }
    }

    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        Self::all().into_iter().find(|v| v.name() == name)
    }

    /// The products the view is worked out from.
    #[must_use]
    pub fn reads(self) -> &'static [ProductId] {
        match self {
            Self::Appearance => &[ProductId::Elevation, ProductId::Temperature, ProductId::TemperatureRange, ProductId::SstAnomaly, ProductId::Biome, ProductId::Lithology],
            Self::Koppen => &[ProductId::Temperature, ProductId::TemperatureRange, ProductId::Precipitation, ProductId::PrecipitationWarmShare],
            Self::Pressure { july: false } => &[ProductId::WindJan, ProductId::Temperature, ProductId::TemperatureRange, ProductId::Elevation],
            Self::Pressure { july: true } => &[ProductId::WindJul, ProductId::Temperature, ProductId::TemperatureRange, ProductId::Elevation],
            Self::Dunes => &[ProductId::WindJan, ProductId::WindJul, ProductId::Precipitation, ProductId::Elevation, ProductId::Rivers, ProductId::Lakes],
            Self::SeaIce | Self::Reefs | Self::Productivity => &[ProductId::Elevation, ProductId::Temperature, ProductId::TemperatureRange, ProductId::SstAnomaly],
            Self::Tides => &[ProductId::Elevation],
            Self::Herding => &herds::READS,
            Self::Mixing | Self::Ancestry => &geoforge_folk::READS,
            Self::Ways => &ways::READS,
            _ => &ground::READS,
        }
    }
}

/// One class of a class map, with its share of the mapped area (the land, for land maps).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Class {
    pub code: String,
    pub name: String,
    pub color: [u8; 3],
    pub area_share: f64,
}

/// A class map: each cell's class (an index into `legend`), `None` at sea.
#[derive(Debug, Clone, PartialEq)]
pub struct Classes {
    pub cells: Vec<Option<usize>>,
    pub legend: Vec<Class>,
}

impl Classes {
    /// Each cell's colour, `None` at sea.
    #[must_use]
    pub fn colors(&self) -> Vec<Option<[u8; 3]>> {
        self.cells.iter().map(|c| c.map(|k| self.legend[k].color)).collect()
    }
}

/// A chance map: each cell's value, 0–1, `None` where it does not apply (sea, mostly).
#[derive(Debug, Clone, PartialEq)]
pub struct Chances {
    pub cells: Vec<Option<f64>>,
    /// What a value of 1 means, and how the value is made.
    pub meaning: String,
}

/// A quantity map: each cell's value in `units`.
#[derive(Debug, Clone, PartialEq)]
pub struct Quantity {
    pub cells: Vec<f64>,
    pub units: &'static str,
    /// Contour spacing for previews, in `units`.
    pub contour: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Map {
    Classes(Classes),
    Chances(Chances),
    Quantity(Quantity),
    /// Each cell's colour, sRGB.
    Colours(Vec<[u8; 3]>),
}

/// What views are worked out from; the per-cell ground is read once, on first need.
pub struct Source<'a> {
    pub products: &'a Products,
    pub grid: &'a AnyGrid,
    pub body: &'a BodyContext,
    /// The storm field, for the tropical cyclone map; without it the hazard layer's own
    /// cyclone model is used.
    pub storms: Option<&'a geoforge_weather::storms::Atmosphere>,
    ground: std::cell::OnceCell<Option<Ground<'a>>>,
}

impl<'a> Source<'a> {
    #[must_use]
    pub fn new(products: &'a Products, grid: &'a AnyGrid, body: &'a BodyContext) -> Self {
        Self { products, grid, body, storms: None, ground: std::cell::OnceCell::new() }
    }

    /// Count tropical cyclones from the storm field's tracks.
    #[must_use]
    pub fn with_storms(mut self, atm: &'a geoforge_weather::storms::Atmosphere) -> Self {
        self.storms = Some(atm);
        self
    }

    fn sea_world(&self) -> bool {
        self.body.interior.has_surface_liquid_water()
    }

    fn ground(&self) -> Option<&Ground<'a>> {
        self.ground.get_or_init(|| Ground::read(self.products, self.grid, self.body)).as_ref()
    }

    /// Cells below sea level on a world with seas.
    #[must_use]
    pub fn sea(&self) -> Vec<bool> {
        let wet = self.sea_world();
        self.products.elevation().or(self.products.rough_elevation()).map_or_else(|| vec![false; self.grid.len()], |e| e.values.iter().map(|&v| wet && v < 0.0).collect())
    }
}

/// Work out a view; `None` while the products it reads are missing.
#[must_use]
pub fn compute(view: View, s: &Source) -> Option<Map> {
    let sea = s.sea_world();
    let soils = |g: &Ground| (0..g.len()).map(|c| resources::soil(g, c)).collect::<Vec<_>>();
    let chances = |cells: Vec<Option<f64>>, meaning: String| Map::Chances(Chances { cells, meaning });
    Some(match view {
        View::Appearance => Map::Colours(geoforge_analysis::appearance::surface(s.products, s.grid, s.body)?),
        View::Koppen => Map::Classes(tally(s.grid, &koppen::map(s.products, sea, &KoppenRules::default())?, |k| (k.code(), k.name(), k.color()), &Koppen::ALL)),
        View::Soil => Map::Classes(tally(s.grid, &soils(s.ground()?), |k| (k.code(), k.name(), k.color()), &Soil::ALL)),
        View::Lightning => Map::Classes(tally(s.grid, &hazards::lightning(s.ground()?), |k| k.info(), &Lightning::ALL)),
        View::Fertility => chances(soils(s.ground()?).into_iter().map(|k| k.map(Soil::fertility)).collect(), "soil fertility for farming, 0 (none) to 1 (floodplain, black earth)".into()),
        View::Timber => {
            let g = s.ground()?;
            chances((0..g.len()).map(|c| resources::timber(g, c)).collect(), "standing timber, 0 (none) to 1 (rainforest), below the tree line".into())
        }
        View::Deposit(d) => {
            let g = s.ground()?;
            let lambda = geoforge_deposits::prospectivity(g, d);
            let name = d.name().to_lowercase();
            // Oil and gas lie under shallow seas too.
            chances(
                (0..g.len()).map(|c| (!g.sea[c] || lambda[c] > 0.0).then(|| 1.0 - (-lambda[c]).exp())).collect(),
                format!("chance a 10,000 km² region holds at least one deposit of {name}, 1 − e^(−λ)"),
            )
        }
        View::Hazard(h) => {
            let g = s.ground()?;
            let lambda = match (h, s.storms) {
                (Hazard::Cyclones, Some(atm)) => {
                    let rates = atm.cyclone_rates(geoforge_weather::storms::CYCLONE_YEARS);
                    (0..g.len())
                        .map(|c| {
                            let ll = s.grid.center(c as geoforge_core::grid::Cell).to_lat_lon();
                            atm.sample(&rates, ll.lat_deg, ll.lon_deg)
                        })
                        .collect()
                }
                _ => hazards::rate(g, &hazards::Setting::new(s.products, hazards::aurora_of(s.body)), h),
            };
            let m = h.measure();
            let meaning = match m {
                Measure::Window(1.0) => format!("chance of {} in a 10,000 km² region in a year, 1 − e^(−λ)", h.event()),
                Measure::Window(years) => format!("chance of {} in a 10,000 km² region in {years} years, 1 − e^(−λT)", h.event()),
                Measure::Days => format!("share of the year's days with {}", h.event()),
            };
            chances((0..g.len()).map(|c| (h.at_sea() || !g.sea[c]).then(|| m.value(lambda[c]))).collect(), meaning)
        }
        View::Dunes => Map::Classes(tally(s.grid, &geoforge_analysis::dunes::map(s.products, s.grid, s.body.exterior.radius_km, sea)?, Dunes::info, &Dunes::ALL)),
        View::Pressure { july } => Map::Quantity(Quantity { cells: geoforge_analysis::pressure::seasonal(s.products, s.grid, s.body, july)?, units: "hPa", contour: 4.0 }),
        View::Herding => Map::Classes(tally(s.grid, &Herds::of(s.products, s.ground()?).ok()?.over(s.ground()?), herds::class, &herds::CLASSES)),
        View::Mixing | View::Ancestry | View::Ways => of_its_folk(view, s)?,
        View::SeaIce | View::Reefs | View::Productivity | View::Tides => of_the_sea(view, s).filter(|_| sea)?,
    })
}

/// The views of who lives among whom.
fn of_its_folk(view: View, s: &Source) -> Option<Map> {
    let folk = Folk::of(s.products, s.grid, s.body.exterior.radius_km).ok()?;
    let (cells, meaning) = match view {
        View::Mixing => (folk.mixed(), "share of those who live there who are of another culture than most"),
        View::Ancestry => (folk.from_others(), "share of the descent of those who live there that is from other peoples than the one their culture began with"),
        _ => {
            let ways = Ways::of(s.products, s.ground()?, &folk)?;
            let told = |w: usize| (ways.all()[w].code.as_str(), ways.all()[w].name.as_str(), ways.all()[w].color);
            return Some(Map::Classes(tally(s.grid, &ways.over(&folk, s.grid), told, &(0..ways.all().len()).collect::<Vec<_>>())));
        }
    };
    Some(Map::Chances(Chances { cells, meaning: meaning.into() }))
}

/// The views of the sea itself.
fn of_the_sea(view: View, s: &Source) -> Option<Map> {
    if view == View::Tides {
        let ground = s.products.elevation().or(s.products.rough_elevation())?;
        let range = geoforge_tides::spring_range_m(s.grid, &ground.values, s.body);
        let classes: Vec<_> = range.into_iter().map(|r| r.map(TideRange::of)).collect();
        return Some(Map::Classes(tally(s.grid, &classes, TideRange::info, &TideRange::ALL)));
    }
    let sea = geoforge_analysis::oceans::Sea::read(s.products, s.grid, s.body.exterior.radius_km, s.sea_world())?;
    Some(match view {
        View::SeaIce => Map::Classes(tally(s.grid, &sea.ice().into_iter().map(Some).collect::<Vec<_>>(), SeaIce::info, &SeaIce::ALL)),
        View::Reefs => Map::Classes(tally(s.grid, &sea.reefs().into_iter().map(Some).collect::<Vec<_>>(), Reef::info, &Reef::ALL)),
        _ => Map::Chances(Chances { cells: sea.productivity(), meaning: "how much life the sea holds, 0 (gyre desert) to 1 (upwelling coast)".into() }),
    })
}

/// Index cells into a legend of the classes present (in `order`), with area shares.
fn tally<'n, T: Copy + PartialEq>(grid: &AnyGrid, cells: &[Option<T>], info: impl Fn(T) -> (&'n str, &'n str, [u8; 3]), order: &[T]) -> Classes {
    let mut area = vec![0.0; order.len()];
    let index: Vec<Option<usize>> = cells.iter().map(|c| c.map(|v| order.iter().position(|&o| o == v).expect("every class is in the order"))).collect();
    for (c, k) in index.iter().enumerate() {
        if let Some(k) = *k {
            area[k] += grid.area_sr(c as Cell);
        }
    }
    let land: f64 = area.iter().sum();
    let present: Vec<usize> = (0..order.len()).filter(|&k| area[k] > 0.0).collect();
    let legend = present
        .iter()
        .map(|&k| {
            let (code, name, color) = info(order[k]);
            Class { code: code.into(), name: name.into(), color, area_share: area[k] / land }
        })
        .collect();
    let cells = index.into_iter().map(|c| c.map(|k| present.iter().position(|&p| p == k).expect("present"))).collect();
    Classes { cells, legend }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RESULTS-004"))]
    fn names_round_trip() {
        let all = View::all();
        for v in &all {
            assert_eq!(View::from_name(v.name()), Some(*v));
        }
        let names: std::collections::BTreeSet<&str> = all.iter().map(|v| v.name()).collect();
        assert_eq!(names.len(), all.len(), "names are unique");
        let grouped: usize = ["appearance", "climate_maps", "oceans", "resources", "hazards", "peoples"].iter().map(|g| View::group(g).unwrap().len()).sum();
        assert_eq!(grouped, all.len(), "every view is in one group");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RESULTS-005"))]
    fn tally_shares_land_by_area() {
        let grid = GridSpec::Equirect { width: 4, height: 2 }.build().unwrap();
        // North row: two of one class, one of another, one sea; south row all the first class.
        let cells = [Some(1), Some(1), Some(2), None, Some(1), Some(1), Some(1), Some(1)];
        let c = tally(&grid, &cells, |v: i32| (["0", "1", "2"][v as usize], "", [0; 3]), &[0, 1, 2]);
        assert_eq!(c.legend.iter().map(|x| x.code.as_str()).collect::<Vec<_>>(), ["1", "2"]);
        assert!((c.legend[0].area_share - 6.0 / 7.0).abs() < 1e-9 && c.cells[3].is_none() && c.cells[2] == Some(1));
    }
}
