//! What a hand sets down on a world's maps besides ground and numbers: the kinds of a map of
//! kinds, the regions of a map of regions, the way winds and currents go, rivers, roads, and the
//! places a map is a list of. Each changes one product, and is checked by what may be said of
//! it ([`asked`]).

mod asked;
mod flows;
mod lines;
mod places;
mod regions;

pub use asked::{Ask, Asked, Said, asked, check};
pub use flows::{FASTEST, comb};
pub use lines::{MOST_M3_S, dry, give_back_rivers, river, road};
pub use places::{give_back_places, move_place, places, put, remove};
pub use regions::{Kind, kinds, next, region, set_kind};

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_products::ProductData;
use geoforge_store::edit::Fill;
use serde::Serialize;
use serde::de::DeserializeOwned;

/// Maps of kinds.
pub const KINDS: [ProductId; 3] = [ProductId::CrustType, ProductId::Lithology, ProductId::Biome];
/// Maps of regions, but for the plates, provinces and cultures, which have tools of their own.
pub const REGIONS: [ProductId; 5] = [ProductId::States, ProductId::Faiths, ProductId::Lakes, ProductId::Watersheds, ProductId::Blocks];
/// Maps of what flows.
pub const FLOWS: [ProductId; 3] = [ProductId::WindJan, ProductId::WindJul, ProductId::OceanCurrents];
/// Lists of places.
pub const PLACES: [ProductId; 4] = [ProductId::Landmarks, ProductId::Passes, ProductId::Deposits, ProductId::Features];
/// The keys of what is made by hand start here, past any a world gives its own.
pub const FIRST_KEY: u32 = 1 << 30;
/// How far from a place a stroke may begin and still mean it, km.
pub const NEAR_KM: f64 = 300.0;

/// The world a mark is set down on.
#[derive(Clone, Copy)]
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    /// What names are drawn from.
    pub seed: Seed,
    /// Which cells are land.
    pub land: &'a [bool],
    /// What fills in a new region.
    pub fill: &'a Fill<'a>,
}

impl Ground<'_> {
    fn cell(&self, at: (f64, f64)) -> u32 {
        self.grid.locate(UnitVec3::from_lat_lon(at.0, at.1))
    }
    fn km(&self, a: (f64, f64), b: (f64, f64)) -> f64 {
        UnitVec3::from_lat_lon(a.0, a.1).angle_to(UnitVec3::from_lat_lon(b.0, b.1)) * self.radius_km
    }
}

/// `row` with what is `said` of it.
fn told<E: Serialize + DeserializeOwned + Clone>(row: &E, said: &Said) -> E {
    let Ok(serde_json::Value::Object(mut fields)) = serde_json::to_value(row) else { return row.clone() };
    fields.extend(said.clone());
    serde_json::from_value(fields.into()).unwrap_or_else(|_| row.clone())
}

/// Say `said` of the region at `at`, or of the place nearest to it.
pub fn change(ground: Ground<'_>, data: &mut ProductData, at: (f64, f64), said: &Said) {
    if !places::change(ground, data, at, said) {
        regions::change(ground, data, at, said);
    }
}

/// What there is now to say of the region at `at` or the place nearest to it: its fields, by
/// name; `None` where there is none.
#[must_use]
pub fn read(ground: Ground<'_>, data: &ProductData, at: (f64, f64)) -> Option<Said> {
    places::read(ground, data, at).or_else(|| regions::read(ground, data, at))
}

/// What there is to say of `row`, of `map`: what may be said of it, as it is.
fn said<E: Serialize>(map: ProductId, row: &E) -> Said {
    let Ok(serde_json::Value::Object(mut fields)) = serde_json::to_value(row) else { return Said::new() };
    let asked = asked(map);
    fields.retain(|k, _| asked.iter().any(|a| a.name == k));
    fields
}
