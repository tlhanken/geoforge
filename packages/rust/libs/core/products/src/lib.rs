//! What a product holds ([`ProductData`]), a bag of them ([`Products`]), and the contract a
//! generator fills ([`Generator`]).

pub mod history;
pub mod surface;

use crate::surface::{BiomeClass, Block, CrustType, Culture, GiantDeposit, Lake, Plate, Province, RiverNode, RiverReach, Rock, Watershed};
use geoforge_body::BodyContext;
use geoforge_core::grid::Grid;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Network, Partition, Table, Timeline};
use serde::{Serialize, de::DeserializeOwned};
use std::collections::BTreeMap;

/// A product's data, typed.
#[derive(Debug, Clone, PartialEq)]
pub enum ProductData {
    Plates(Partition<Plate>),
    CrustType(Field<CrustType>),
    CrustAge(Field<f32>),
    TectonicEvents(Timeline),
    Provinces(Partition<Province>),
    GeologyEvents(Timeline),
    Lithology(Partition<Rock>),
    RockAge(Field<f32>),
    /// The crust's thickness, sediments and crystalline crust together, km.
    CrustThickness(Field<f32>),
    /// Where mantle plumes rise: each plume's strength at its cell, zero elsewhere.
    Plumes(Field<f32>),
    /// Where the mantle wells up beneath the plumes: each upwelling's strength at the cell over
    /// its centre, zero elsewhere.
    Upwellings(Field<f32>),
    /// How long each convergent plate edge has run as it runs today, Ma, on its cells; zero
    /// elsewhere.
    BoundaryAge(Field<f32>),
    Blocks(Partition<Block>),
    /// The world's past: events on today's map (see [`history`]).
    PastEvents(history::PastEvents),
    /// The past a forward run of the plates made: its events on today's map.
    DriftPast(history::PastEvents),
    /// When each cell's lithosphere was last heated or reworked, Ma.
    ThermotectonicAge(Field<f32>),
    /// How far rifts stretched the continental crust (β, 1 where none did).
    Stretching(Field<f32>),
    RoughElevation(Field<f32>),
    WindJan(Field<[f32; 2]>),
    WindJul(Field<[f32; 2]>),
    OceanCurrents(Field<[f32; 2]>),
    SstAnomaly(Field<f32>),
    Temperature(Field<f32>),
    TemperatureRange(Field<f32>),
    Precipitation(Field<f32>),
    PrecipitationWarmShare(Field<f32>),
    Elevation(Field<f32>),
    Relief(Field<f32>),
    Rivers(Network<RiverNode, RiverReach>),
    Lakes(Partition<Lake>),
    Watersheds(Partition<Watershed>),
    Biome(Partition<BiomeClass>),
    ZonalWind(Field<f32>),
    CloudBands(Field<f32>),
    Deposits(Table<GiantDeposit>),
    Cultures(Partition<Culture>),
    SettledYears(Field<f32>),
    Technology(Field<f32>),
    Population(Field<f32>),
}

impl ProductData {
    #[must_use]
    pub fn id(&self) -> ProductId {
        match self {
            ProductData::Plates(_) => ProductId::Plates,
            ProductData::CrustType(_) => ProductId::CrustType,
            ProductData::CrustAge(_) => ProductId::CrustAge,
            ProductData::TectonicEvents(_) => ProductId::TectonicEvents,
            ProductData::Provinces(_) => ProductId::Provinces,
            ProductData::GeologyEvents(_) => ProductId::GeologyEvents,
            ProductData::Lithology(_) => ProductId::Lithology,
            ProductData::RockAge(_) => ProductId::RockAge,
            ProductData::CrustThickness(_) => ProductId::CrustThickness,
            ProductData::Plumes(_) => ProductId::Plumes,
            ProductData::Upwellings(_) => ProductId::Upwellings,
            ProductData::BoundaryAge(_) => ProductId::BoundaryAge,
            ProductData::Blocks(_) => ProductId::Blocks,
            ProductData::PastEvents(_) => ProductId::PastEvents,
            ProductData::DriftPast(_) => ProductId::DriftPast,
            ProductData::ThermotectonicAge(_) => ProductId::ThermotectonicAge,
            ProductData::Stretching(_) => ProductId::Stretching,
            ProductData::RoughElevation(_) => ProductId::RoughElevation,
            ProductData::Elevation(_) => ProductId::Elevation,
            ProductData::Relief(_) => ProductId::Relief,
            ProductData::WindJan(_) => ProductId::WindJan,
            ProductData::WindJul(_) => ProductId::WindJul,
            ProductData::OceanCurrents(_) => ProductId::OceanCurrents,
            ProductData::SstAnomaly(_) => ProductId::SstAnomaly,
            ProductData::Temperature(_) => ProductId::Temperature,
            ProductData::TemperatureRange(_) => ProductId::TemperatureRange,
            ProductData::Precipitation(_) => ProductId::Precipitation,
            ProductData::PrecipitationWarmShare(_) => ProductId::PrecipitationWarmShare,
            ProductData::Rivers(_) => ProductId::Rivers,
            ProductData::Lakes(_) => ProductId::Lakes,
            ProductData::Watersheds(_) => ProductId::Watersheds,
            ProductData::Biome(_) => ProductId::Biome,
            ProductData::ZonalWind(_) => ProductId::ZonalWind,
            ProductData::CloudBands(_) => ProductId::CloudBands,
            ProductData::Deposits(_) => ProductId::Deposits,
            ProductData::Cultures(_) => ProductId::Cultures,
            ProductData::SettledYears(_) => ProductId::SettledYears,
            ProductData::Technology(_) => ProductId::Technology,
            ProductData::Population(_) => ProductId::Population,
        }
    }

    /// Each cell's owner in a partition or catalog product.
    #[must_use]
    pub fn owners(&self) -> Option<&[u32]> {
        let owner = match self {
            ProductData::Biome(p) => &p.owner,
            ProductData::Lithology(p) => &p.owner,
            ProductData::Plates(p) => &p.owner,
            ProductData::Blocks(p) => &p.owner,
            ProductData::Provinces(p) => &p.owner,
            ProductData::Lakes(p) => &p.owner,
            ProductData::Watersheds(p) => &p.owner,
            ProductData::Cultures(p) => &p.owner,
            _ => return None,
        };
        Some(&owner.values)
    }

    /// The values of a continuous (f32) field product.
    #[must_use]
    pub fn scalar(&self) -> Option<&Field<f32>> {
        match self {
            ProductData::CrustAge(f)
            | ProductData::RockAge(f)
            | ProductData::ThermotectonicAge(f)
            | ProductData::Stretching(f)
            | ProductData::CrustThickness(f)
            | ProductData::Plumes(f)
            | ProductData::Upwellings(f)
            | ProductData::BoundaryAge(f)
            | ProductData::RoughElevation(f)
            | ProductData::Elevation(f)
            | ProductData::Relief(f)
            | ProductData::SstAnomaly(f)
            | ProductData::Temperature(f)
            | ProductData::TemperatureRange(f)
            | ProductData::Precipitation(f)
            | ProductData::PrecipitationWarmShare(f)
            | ProductData::ZonalWind(f)
            | ProductData::CloudBands(f)
            | ProductData::SettledYears(f)
            | ProductData::Technology(f)
            | ProductData::Population(f) => Some(f),
            _ => None,
        }
    }

    #[must_use]
    pub fn scalar_mut(&mut self) -> Option<&mut Field<f32>> {
        match self {
            ProductData::CrustAge(f)
            | ProductData::RockAge(f)
            | ProductData::ThermotectonicAge(f)
            | ProductData::Stretching(f)
            | ProductData::CrustThickness(f)
            | ProductData::Plumes(f)
            | ProductData::Upwellings(f)
            | ProductData::BoundaryAge(f)
            | ProductData::RoughElevation(f)
            | ProductData::Elevation(f)
            | ProductData::Relief(f)
            | ProductData::SstAnomaly(f)
            | ProductData::Temperature(f)
            | ProductData::TemperatureRange(f)
            | ProductData::Precipitation(f)
            | ProductData::PrecipitationWarmShare(f)
            | ProductData::ZonalWind(f)
            | ProductData::CloudBands(f)
            | ProductData::SettledYears(f)
            | ProductData::Technology(f)
            | ProductData::Population(f) => Some(f),
            _ => None,
        }
    }

    /// Build a continuous field product from its id.
    #[must_use]
    pub fn from_scalar(id: ProductId, f: Field<f32>) -> Option<Self> {
        Some(match id {
            ProductId::CrustAge => ProductData::CrustAge(f),
            ProductId::RockAge => ProductData::RockAge(f),
            ProductId::ThermotectonicAge => ProductData::ThermotectonicAge(f),
            ProductId::Stretching => ProductData::Stretching(f),
            ProductId::CrustThickness => ProductData::CrustThickness(f),
            ProductId::Plumes => ProductData::Plumes(f),
            ProductId::Upwellings => ProductData::Upwellings(f),
            ProductId::BoundaryAge => ProductData::BoundaryAge(f),
            ProductId::RoughElevation => ProductData::RoughElevation(f),
            ProductId::Elevation => ProductData::Elevation(f),
            ProductId::Relief => ProductData::Relief(f),
            ProductId::SstAnomaly => ProductData::SstAnomaly(f),
            ProductId::Temperature => ProductData::Temperature(f),
            ProductId::TemperatureRange => ProductData::TemperatureRange(f),
            ProductId::Precipitation => ProductData::Precipitation(f),
            ProductId::PrecipitationWarmShare => ProductData::PrecipitationWarmShare(f),
            ProductId::ZonalWind => ProductData::ZonalWind(f),
            ProductId::CloudBands => ProductData::CloudBands(f),
            ProductId::SettledYears => ProductData::SettledYears(f),
            ProductId::Technology => ProductData::Technology(f),
            ProductId::Population => ProductData::Population(f),
            _ => return None,
        })
    }

    /// The values of a vector field product.
    #[must_use]
    pub fn vector(&self) -> Option<&Field<[f32; 2]>> {
        match self {
            ProductData::WindJan(f) | ProductData::WindJul(f) | ProductData::OceanCurrents(f) => Some(f),
            _ => None,
        }
    }

    #[must_use]
    pub fn vector_mut(&mut self) -> Option<&mut Field<[f32; 2]>> {
        match self {
            ProductData::WindJan(f) | ProductData::WindJul(f) | ProductData::OceanCurrents(f) => Some(f),
            _ => None,
        }
    }

    /// Build a vector field product from its id.
    #[must_use]
    pub fn from_vector(id: ProductId, f: Field<[f32; 2]>) -> Option<Self> {
        Some(match id {
            ProductId::WindJan => ProductData::WindJan(f),
            ProductId::WindJul => ProductData::WindJul(f),
            ProductId::OceanCurrents => ProductData::OceanCurrents(f),
            _ => return None,
        })
    }

    /// Grid of a field or partition product.
    #[must_use]
    pub fn grid(&self) -> Option<geoforge_core::grid::GridSpec> {
        if let Some(f) = self.scalar() {
            return Some(f.grid);
        }
        if let Some(f) = self.vector() {
            return Some(f.grid);
        }
        match self {
            ProductData::CrustType(f) => Some(f.grid),
            ProductData::Plates(p) => Some(p.owner.grid),
            ProductData::Lithology(p) => Some(p.owner.grid),
            ProductData::Blocks(p) => Some(p.owner.grid),
            ProductData::Biome(p) => Some(p.owner.grid),
            ProductData::Provinces(p) => Some(p.owner.grid),
            ProductData::Lakes(p) => Some(p.owner.grid),
            ProductData::Watersheds(p) => Some(p.owner.grid),
            ProductData::Cultures(p) => Some(p.owner.grid),
            _ => None,
        }
    }
}

/// A bag of products by id.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Products {
    map: BTreeMap<ProductId, ProductData>,
}

macro_rules! getters {
    ($($fn:ident => $var:ident : $ty:ty),+ $(,)?) => {
        impl Products {
            $(
                #[must_use]
                pub fn $fn(&self) -> Option<&$ty> {
                    match self.map.get(&ProductId::$var) { Some(ProductData::$var(x)) => Some(x), _ => None }
                }
            )+
        }
    };
}

getters! {
    plates => Plates: Partition<Plate>,
    crust_type => CrustType: Field<CrustType>,
    crust_age => CrustAge: Field<f32>,
    tectonic_events => TectonicEvents: Timeline,
    drift_past => DriftPast: history::PastEvents,
    provinces => Provinces: Partition<Province>,
    geology_events => GeologyEvents: Timeline,
    lithology => Lithology: Partition<Rock>,
    rock_age => RockAge: Field<f32>,
    crust_thickness => CrustThickness: Field<f32>,
    plumes => Plumes: Field<f32>,
    upwellings => Upwellings: Field<f32>,
    boundary_age => BoundaryAge: Field<f32>,
    blocks => Blocks: Partition<Block>,
    past_events => PastEvents: history::PastEvents,
    thermotectonic_age => ThermotectonicAge: Field<f32>,
    stretching => Stretching: Field<f32>,
    rough_elevation => RoughElevation: Field<f32>,
    elevation => Elevation: Field<f32>,
    relief => Relief: Field<f32>,
    wind_jan => WindJan: Field<[f32; 2]>,
    wind_jul => WindJul: Field<[f32; 2]>,
    ocean_currents => OceanCurrents: Field<[f32; 2]>,
    sst_anomaly => SstAnomaly: Field<f32>,
    temperature => Temperature: Field<f32>,
    temperature_range => TemperatureRange: Field<f32>,
    precipitation => Precipitation: Field<f32>,
    precipitation_warm_share => PrecipitationWarmShare: Field<f32>,
    rivers => Rivers: Network<RiverNode, RiverReach>,
    lakes => Lakes: Partition<Lake>,
    watersheds => Watersheds: Partition<Watershed>,
    biome => Biome: Partition<BiomeClass>,
    zonal_wind => ZonalWind: Field<f32>,
    cloud_bands => CloudBands: Field<f32>,
    deposits => Deposits: Table<GiantDeposit>,
    cultures => Cultures: Partition<Culture>,
    settled_years => SettledYears: Field<f32>,
    technology => Technology: Field<f32>,
    population => Population: Field<f32>,
}

impl Products {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }
    pub fn insert(&mut self, data: ProductData) {
        self.map.insert(data.id(), data);
    }
    #[must_use]
    pub fn get(&self, id: ProductId) -> Option<&ProductData> {
        self.map.get(&id)
    }
    pub fn remove(&mut self, id: ProductId) -> Option<ProductData> {
        self.map.remove(&id)
    }
    #[must_use]
    pub fn contains(&self, id: ProductId) -> bool {
        self.map.contains_key(&id)
    }
    pub fn extend(&mut self, other: Products) {
        self.map.extend(other.map);
    }
    pub fn iter(&self) -> impl Iterator<Item = (&ProductId, &ProductData)> {
        self.map.iter()
    }
    pub fn into_values(self) -> impl Iterator<Item = ProductData> {
        self.map.into_values()
    }
}

/// What a generator gets when it runs.
pub struct RunContext<'a> {
    pub root_seed: Seed,
    pub body: &'a BodyContext,
    pub grid: &'a dyn Grid,
}

impl RunContext<'_> {
    /// The seed for one of this generator's products.
    #[must_use]
    pub fn seed(&self, product: ProductId) -> Seed {
        self.root_seed.for_product(product, self.body.key)
    }
    /// Kilometres per radian on this body.
    #[must_use]
    pub fn radius_km(&self) -> f64 {
        self.body.exterior.radius_km
    }
}

/// One implementation of a layer: declares inputs and applicability, and fills the layer's
/// products. A layer can have several implementations (plate tectonics, a rigid lid, …); the
/// pipeline runs the first whose [`applies`](Self::applies) holds for the body.
pub trait Generator {
    type Params: Default + Serialize + DeserializeOwned;
    /// Unique name; keys the implementation's parameters (`[params.<name>]`) and provenance.
    const NAME: &'static str;
    /// Bump when the algorithm changes output for the same inputs: stored products of this
    /// implementation, and everything downstream, then go stale.
    const VERSION: u32;
    const LAYER: LayerId;

    /// Required inputs.
    fn needs() -> &'static [ProductId];
    /// Optional inputs, used when present.
    fn wants() -> &'static [ProductId] {
        &[]
    }
    /// Products of this layer that others of it are made from, first to last: an edit to one
    /// is made before those after it are drawn, so they follow it.
    fn edit_order() -> &'static [ProductId] {
        &[]
    }
    /// # Errors
    /// Explains why the layer does not apply to this body.
    fn applies(body: &BodyContext) -> Result<(), Precondition>;
    /// Produce every product of [`Self::LAYER`] that is not already in `inputs`
    /// (authored or patched products are passed in and must be respected).
    ///
    /// # Errors
    /// Missing required inputs or invalid parameters.
    fn run(ctx: &RunContext<'_>, inputs: &Products, params: &Self::Params) -> Result<Products, geoforge_core::Error>;
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::grid::EquirectGrid;
    use geoforge_core::key::Key;

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PRODUCTS-PRODUCTS-001"))]
    fn a_bag_holds_one_product_per_kind() {
        let g = EquirectGrid::new(8, 4).unwrap();
        let mut bag = Products::new();
        bag.insert(ProductData::CrustAge(Field::filled(g.spec(), 10.0)));
        bag.insert(ProductData::CrustAge(Field::filled(g.spec(), 20.0)));
        assert_eq!(bag.iter().count(), 1);
        assert_eq!(bag.crust_age().map(|f| f.values[0]), Some(20.0));
        assert!(bag.remove(ProductId::CrustAge).is_some() && !bag.contains(ProductId::CrustAge));
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PRODUCTS-PRODUCTS-002"))]
    fn each_product_has_its_own_seed() {
        let g = EquirectGrid::new(8, 4).unwrap();
        let body = Archetype::Earth.context(Key(3), "Earth");
        let ctx = RunContext { root_seed: Seed(42), body: &body, grid: &g };
        assert_eq!(ctx.seed(ProductId::Plates), Seed(42).for_product(ProductId::Plates, Key(3)));
        assert_ne!(ctx.seed(ProductId::Plates), ctx.seed(ProductId::Provinces));
        assert!((ctx.radius_km() - body.exterior.radius_km).abs() < 1e-12);
    }
}
