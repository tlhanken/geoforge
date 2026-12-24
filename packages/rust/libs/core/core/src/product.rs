//! Products: their identities, sources and provenance.
//!
//! The unit that is declared, stored, injected, exported and hashed is a *product*: one
//! field, table, partition, network or timeline. Each product records where it comes from.
//! What a product holds, and the generator contract, are in the `geoforge-products` crate.

use serde::{Deserialize, Serialize};
use std::fmt;

/// Layers, in canonical order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LayerId {
    Tectonics,
    Geology,
    Elevation,
    Circulation,
    Climate,
    Erosion,
    Hydrology,
    Biomes,
    /// The giant ore deposits, drawn from where the ground favours them.
    Resources,
    /// What the people can do, and how many live where.
    People,
    /// The banded cloud tops of a world without a surface (giants).
    Bands,
}

impl LayerId {
    pub const ALL: [LayerId; 11] = [
        LayerId::Tectonics,
        LayerId::Geology,
        LayerId::Elevation,
        LayerId::Circulation,
        LayerId::Climate,
        LayerId::Erosion,
        LayerId::Hydrology,
        LayerId::Biomes,
        LayerId::Resources,
        LayerId::People,
        LayerId::Bands,
    ];
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            LayerId::Tectonics => "tectonics",
            LayerId::Geology => "geology",
            LayerId::Elevation => "elevation",
            LayerId::Circulation => "circulation",
            LayerId::Climate => "climate",
            LayerId::Erosion => "erosion",
            LayerId::Hydrology => "hydrology",
            LayerId::Biomes => "biomes",
            LayerId::Resources => "resources",
            LayerId::People => "people",
            LayerId::Bands => "bands",
        }
    }
    #[must_use]
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|l| l.name() == s)
    }
    #[must_use]
    pub fn products(self) -> Vec<ProductId> {
        ProductId::ALL.into_iter().filter(|p| p.layer() == self).collect()
    }
}

/// The data shape of a product.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Shape {
    Table,
    Field,
    Partition,
    Network,
    Timeline,
}

/// Element type of a field (or a partition's owner field).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ValueType {
    F32,
    U8,
    U32,
    /// Two f32 per cell: an (east, north) vector.
    V2F32,
}

/// Every primary product. Derived values (boundaries, slope, sea level, flow) are not here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProductId {
    Plates,
    CrustType,
    CrustAge,
    TectonicEvents,
    DriftPast,
    Provinces,
    GeologyEvents,
    Lithology,
    RockAge,
    Blocks,
    PastEvents,
    ThermotectonicAge,
    Stretching,
    CrustThickness,
    Plumes,
    Upwellings,
    BoundaryAge,
    RoughElevation,
    WindJan,
    WindJul,
    OceanCurrents,
    SstAnomaly,
    Temperature,
    TemperatureRange,
    Precipitation,
    PrecipitationWarmShare,
    Elevation,
    Relief,
    Rivers,
    Lakes,
    Watersheds,
    Biome,
    ZonalWind,
    CloudBands,
    Deposits,
    Cultures,
    SettledYears,
    Technology,
    Population,
}

impl ProductId {
    pub const ALL: [ProductId; 39] = [
        ProductId::Plates,
        ProductId::CrustType,
        ProductId::CrustAge,
        ProductId::TectonicEvents,
        ProductId::DriftPast,
        ProductId::Provinces,
        ProductId::GeologyEvents,
        ProductId::Lithology,
        ProductId::RockAge,
        ProductId::Blocks,
        ProductId::PastEvents,
        ProductId::ThermotectonicAge,
        ProductId::Stretching,
        ProductId::CrustThickness,
        ProductId::Plumes,
        ProductId::Upwellings,
        ProductId::BoundaryAge,
        ProductId::RoughElevation,
        ProductId::WindJan,
        ProductId::WindJul,
        ProductId::OceanCurrents,
        ProductId::SstAnomaly,
        ProductId::Temperature,
        ProductId::TemperatureRange,
        ProductId::Precipitation,
        ProductId::PrecipitationWarmShare,
        ProductId::Elevation,
        ProductId::Relief,
        ProductId::Rivers,
        ProductId::Lakes,
        ProductId::Watersheds,
        ProductId::Biome,
        ProductId::ZonalWind,
        ProductId::CloudBands,
        ProductId::Deposits,
        ProductId::Cultures,
        ProductId::SettledYears,
        ProductId::Technology,
        ProductId::Population,
    ];

    /// Stable name: used in file names and seed derivation. Frozen.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            ProductId::Plates => "plates",
            ProductId::CrustType => "crust_type",
            ProductId::CrustAge => "crust_age",
            ProductId::TectonicEvents => "tectonic_events",
            ProductId::DriftPast => "drift_past",
            ProductId::Provinces => "provinces",
            ProductId::GeologyEvents => "geology_events",
            ProductId::Lithology => "lithology",
            ProductId::RockAge => "rock_age",
            ProductId::Blocks => "blocks",
            ProductId::PastEvents => "past_events",
            ProductId::ThermotectonicAge => "thermotectonic_age",
            ProductId::Stretching => "stretching",
            ProductId::CrustThickness => "crust_thickness",
            ProductId::Plumes => "plumes",
            ProductId::Upwellings => "upwellings",
            ProductId::BoundaryAge => "boundary_age",
            ProductId::RoughElevation => "rough_elevation",
            ProductId::Elevation => "elevation",
            ProductId::Relief => "relief",
            ProductId::WindJan => "wind_jan",
            ProductId::WindJul => "wind_jul",
            ProductId::OceanCurrents => "ocean_currents",
            ProductId::SstAnomaly => "sst_anomaly",
            ProductId::Temperature => "temperature",
            ProductId::TemperatureRange => "temperature_range",
            ProductId::Precipitation => "precipitation",
            ProductId::PrecipitationWarmShare => "precipitation_warm_share",
            ProductId::Rivers => "rivers",
            ProductId::Lakes => "lakes",
            ProductId::Watersheds => "watersheds",
            ProductId::Biome => "biome",
            ProductId::ZonalWind => "zonal_wind",
            ProductId::CloudBands => "cloud_bands",
            ProductId::Deposits => "deposits",
            ProductId::Cultures => "cultures",
            ProductId::SettledYears => "settled_years",
            ProductId::Technology => "technology",
            ProductId::Population => "population",
        }
    }

    #[must_use]
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|p| p.name() == s)
    }

    #[must_use]
    pub fn layer(self) -> LayerId {
        match self {
            ProductId::Plates | ProductId::CrustType | ProductId::CrustAge | ProductId::TectonicEvents | ProductId::DriftPast => LayerId::Tectonics,
            ProductId::Provinces
            | ProductId::GeologyEvents
            | ProductId::Lithology
            | ProductId::RockAge
            | ProductId::Blocks
            | ProductId::PastEvents
            | ProductId::ThermotectonicAge
            | ProductId::Stretching
            | ProductId::CrustThickness
            | ProductId::Plumes
            | ProductId::Upwellings
            | ProductId::BoundaryAge => LayerId::Geology,
            ProductId::RoughElevation => LayerId::Elevation,
            ProductId::Elevation | ProductId::Relief => LayerId::Erosion,
            ProductId::WindJan | ProductId::WindJul | ProductId::OceanCurrents | ProductId::SstAnomaly => LayerId::Circulation,
            ProductId::Temperature | ProductId::TemperatureRange | ProductId::Precipitation | ProductId::PrecipitationWarmShare => LayerId::Climate,
            ProductId::Rivers | ProductId::Lakes | ProductId::Watersheds => LayerId::Hydrology,
            ProductId::Biome => LayerId::Biomes,
            ProductId::ZonalWind | ProductId::CloudBands => LayerId::Bands,
            ProductId::Deposits => LayerId::Resources,
            ProductId::Cultures | ProductId::SettledYears | ProductId::Technology | ProductId::Population => LayerId::People,
        }
    }

    #[must_use]
    pub fn shape(self) -> Shape {
        match self {
            ProductId::Plates | ProductId::Provinces | ProductId::Lithology | ProductId::Blocks | ProductId::Lakes | ProductId::Watersheds | ProductId::Biome | ProductId::Cultures => Shape::Partition,
            ProductId::CrustType
            | ProductId::CrustAge
            | ProductId::RockAge
            | ProductId::ThermotectonicAge
            | ProductId::Stretching
            | ProductId::CrustThickness
            | ProductId::Plumes
            | ProductId::Upwellings
            | ProductId::BoundaryAge
            | ProductId::RoughElevation
            | ProductId::Elevation
            | ProductId::Relief
            | ProductId::WindJan
            | ProductId::WindJul
            | ProductId::OceanCurrents
            | ProductId::SstAnomaly
            | ProductId::Temperature
            | ProductId::TemperatureRange
            | ProductId::Precipitation
            | ProductId::PrecipitationWarmShare
            | ProductId::ZonalWind
            | ProductId::CloudBands
            | ProductId::SettledYears
            | ProductId::Technology
            | ProductId::Population => Shape::Field,
            ProductId::TectonicEvents | ProductId::GeologyEvents => Shape::Timeline,
            ProductId::Rivers => Shape::Network,
            ProductId::Deposits | ProductId::PastEvents | ProductId::DriftPast => Shape::Table,
        }
    }

    /// A product its layer may leave out: the crust's thickness, the mantle's plumes and
    /// upwellings, how long the plate edges have run and the world's past, which only a
    /// plate-tectonic geology makes, and the past a forward run of the plates made, which only
    /// that method makes; given or edited, they stand in for the made ones.
    #[must_use]
    pub fn optional(self) -> bool {
        matches!(
            self,
            ProductId::CrustThickness
                | ProductId::Plumes
                | ProductId::Upwellings
                | ProductId::BoundaryAge
                | ProductId::PastEvents
                | ProductId::ThermotectonicAge
                | ProductId::Stretching
                | ProductId::DriftPast
        )
    }

    /// A partition whose table is a catalog of kinds (rocks, biomes) rather than of regions:
    /// every row is kept even when no cell uses it, and each row carries its own colour.
    #[must_use]
    pub fn is_catalog(self) -> bool {
        matches!(self, ProductId::Lithology | ProductId::Biome)
    }

    /// Element type for fields and partition owners.
    #[must_use]
    pub fn value_type(self) -> Option<ValueType> {
        match self.shape() {
            Shape::Partition => Some(ValueType::U32),
            Shape::Field => Some(match self {
                ProductId::CrustType => ValueType::U8,
                ProductId::WindJan | ProductId::WindJul | ProductId::OceanCurrents => ValueType::V2F32,
                _ => ValueType::F32,
            }),
            _ => None,
        }
    }

    /// Unit of a continuous field.
    #[must_use]
    pub fn unit(self) -> &'static str {
        match self {
            ProductId::CrustAge | ProductId::RockAge | ProductId::BoundaryAge | ProductId::ThermotectonicAge => "Ma",
            ProductId::RoughElevation | ProductId::Elevation | ProductId::Relief => "m",
            ProductId::CrustThickness => "km",
            ProductId::WindJan | ProductId::WindJul | ProductId::OceanCurrents => "m/s",
            ProductId::Temperature | ProductId::TemperatureRange | ProductId::SstAnomaly => "degC",
            ProductId::Precipitation => "mm/yr",
            ProductId::PrecipitationWarmShare => "fraction",
            ProductId::ZonalWind => "m/s",
            ProductId::Population => "people/km²",
            ProductId::SettledYears => "years",
            _ => "",
        }
    }
}

impl fmt::Display for ProductId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// 32-byte content hash, hex-encoded in files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct Hash(pub [u8; 32]);

impl fmt::Display for Hash {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for b in self.0 {
            write!(f, "{b:02x}")?;
        }
        Ok(())
    }
}

impl Serialize for Hash {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&self.to_string())
    }
}

impl<'de> Deserialize<'de> for Hash {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let s = String::deserialize(d)?;
        Hash::from_hex(&s).ok_or_else(|| serde::de::Error::custom("hash must be 64 hex digits"))
    }
}

impl Hash {
    #[must_use]
    pub fn from_hex(s: &str) -> Option<Self> {
        if s.len() != 64 {
            return None;
        }
        let mut out = [0u8; 32];
        for (i, b) in out.iter_mut().enumerate() {
            *b = u8::from_str_radix(&s[2 * i..2 * i + 2], 16).ok()?;
        }
        Some(Self(out))
    }
}

/// Where a product comes from. Recorded per product in the world manifest.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Source {
    /// Seed only, or seed plus settings.
    Generate {
        #[serde(default, skip_serializing_if = "serde_json::Value::is_null")]
        params: serde_json::Value,
    },
    /// Generate, then apply your stored edits. `base` is the hash of the generated product
    /// the patch was made against.
    Patched {
        #[serde(default, skip_serializing_if = "serde_json::Value::is_null")]
        params: serde_json::Value,
        base: Hash,
        patch: String,
    },
    /// Your data replaces the product; the generator is skipped.
    Authored { file: String },
}

impl Source {
    #[must_use]
    pub fn generate() -> Self {
        Source::Generate { params: serde_json::Value::Null }
    }
    #[must_use]
    pub fn is_user_made(&self) -> bool {
        !matches!(self, Source::Generate { .. })
    }
    #[must_use]
    pub fn params(&self) -> &serde_json::Value {
        static NULL: serde_json::Value = serde_json::Value::Null;
        match self {
            Source::Generate { params } | Source::Patched { params, .. } => params,
            Source::Authored { .. } => &NULL,
        }
    }
    #[must_use]
    pub fn label(&self) -> &'static str {
        match self {
            Source::Generate { .. } => "generate",
            Source::Patched { .. } => "patched",
            Source::Authored { .. } => "authored",
        }
    }
}

/// Wrapper around every stored product document.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Envelope<T> {
    pub schema_version: u32,
    pub kind: ProductId,
    /// Hash of everything this product was built from.
    pub provenance: Hash,
    pub body: T,
}

/// Why a layer does not apply to a body.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Precondition(pub String);

impl fmt::Display for Precondition {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// State of a product in a world.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "state", rename_all = "snake_case")]
pub enum Status {
    Fresh,
    Stale,
    /// A patch was re-applied to a regenerated base.
    Rebased,
    /// Some of a patch's edits refer to cells or keys that no longer exist.
    Orphaned {
        count: usize,
    },
    NotApplicable {
        reason: String,
    },
    Missing,
}
