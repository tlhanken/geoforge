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
    /// Which animals live where.
    Creatures,
    /// The giant ore deposits, drawn from where the ground favours them.
    Resources,
    /// What the people can do, and how many live where.
    People,
    /// The ways over the mountains.
    Passes,
    /// Cities, towns and the roads between them.
    Towns,
    /// Who rules where and believes what, their strongholds and holy places.
    States,
    /// What the seas, lands, mountains, lakes and rivers are called.
    Names,
    /// The banded cloud tops of a world without a surface (giants).
    Bands,
}

impl LayerId {
    pub const ALL: [LayerId; 16] = [
        LayerId::Tectonics,
        LayerId::Geology,
        LayerId::Elevation,
        LayerId::Circulation,
        LayerId::Climate,
        LayerId::Erosion,
        LayerId::Hydrology,
        LayerId::Biomes,
        LayerId::Creatures,
        LayerId::Resources,
        LayerId::People,
        LayerId::Passes,
        LayerId::Towns,
        LayerId::States,
        LayerId::Names,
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
            LayerId::Creatures => "creatures",
            LayerId::Resources => "resources",
            LayerId::People => "people",
            LayerId::Passes => "passes",
            LayerId::Towns => "towns",
            LayerId::States => "states",
            LayerId::Names => "names",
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

macro_rules! define_products {
    (
        $(
            $variant:ident => {
                name: $name:literal,
                layer: $layer:ident,
                shape: $shape:ident
                $(, optional: $opt:tt)?
                $(, catalog: $cat:tt)?
                $(, value_type: $vt:ident)?
                $(, unit: $unit:literal)?
            },
        )+
    ) => {
        /// Every primary product. Derived values (boundaries, slope, sea level, flow) are not here.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
        #[serde(rename_all = "snake_case")]
        pub enum ProductId {
            $($variant,)+
        }

        impl ProductId {
            pub const ALL: [ProductId; <[()]>::len(&[$(define_products!(@unit $variant),)+])] = [$(ProductId::$variant,)+];
            /// Their stable names, in the same order: used in file names and seed derivation. Frozen.
            const NAMES: [&str; Self::ALL.len()] = [$($name,)+];

            /// Stable name: used in file names and seed derivation. Frozen.
            #[must_use]
            pub fn name(self) -> &'static str {
                Self::NAMES[self as usize]
            }

            #[must_use]
            pub fn from_name(s: &str) -> Option<Self> {
                Self::ALL.into_iter().find(|p| p.name() == s)
            }

            #[must_use]
            pub fn layer(self) -> LayerId {
                match self { $(ProductId::$variant => LayerId::$layer,)+ }
            }

            #[must_use]
            pub fn shape(self) -> Shape {
                match self { $(ProductId::$variant => Shape::$shape,)+ }
            }

            /// A product its layer may leave out: the crust's thickness, the mantle's plumes and
            /// upwellings, how long the plate edges have run and the world's past, which only a
            /// plate-tectonic geology makes, and the past a forward run of the plates made, which only
            /// that method makes; given or edited, they stand in for the made ones.
            #[must_use]
            pub fn optional(self) -> bool {
                match self { $(ProductId::$variant => define_products!(@bool $($opt)?),)+ }
            }

            /// A partition whose table is a catalog of kinds (rocks, biomes) rather than of regions:
            /// every row is kept even when no cell uses it, and each row carries its own colour.
            #[must_use]
            pub fn is_catalog(self) -> bool {
                match self { $(ProductId::$variant => define_products!(@bool $($cat)?),)+ }
            }

            /// Element type for fields and partition owners.
            #[must_use]
            pub fn value_type(self) -> Option<ValueType> {
                match self { $(ProductId::$variant => define_products!(@vt $shape $(, $vt)?),)+ }
            }

            /// Unit of a continuous field.
            #[must_use]
            pub fn unit(self) -> &'static str {
                match self { $(ProductId::$variant => define_products!(@unit_str $($unit)?),)+ }
            }
        }
    };
    (@unit $v:ident) => { () };
    (@bool true) => { true };
    (@bool) => { false };
    (@vt Partition) => { Some(ValueType::U32) };
    (@vt Field, $vt:ident) => { Some(ValueType::$vt) };
    (@vt Field) => { Some(ValueType::F32) };
    (@vt $other:ident) => { None };
    (@unit_str $u:literal) => { $u };
    (@unit_str) => { "" };
}

define_products! {
    Plates => { name: "plates", layer: Tectonics, shape: Partition },
    CrustType => { name: "crust_type", layer: Tectonics, shape: Field, value_type: U8 },
    CrustAge => { name: "crust_age", layer: Tectonics, shape: Field, unit: "Ma" },
    TectonicEvents => { name: "tectonic_events", layer: Tectonics, shape: Timeline },
    DriftPast => { name: "drift_past", layer: Tectonics, shape: Table, optional: true },
    Provinces => { name: "provinces", layer: Geology, shape: Partition },
    GeologyEvents => { name: "geology_events", layer: Geology, shape: Timeline },
    Lithology => { name: "lithology", layer: Geology, shape: Partition, catalog: true },
    RockAge => { name: "rock_age", layer: Geology, shape: Field, unit: "Ma" },
    Blocks => { name: "blocks", layer: Geology, shape: Partition },
    PastEvents => { name: "past_events", layer: Geology, shape: Table, optional: true },
    ThermotectonicAge => { name: "thermotectonic_age", layer: Geology, shape: Field, optional: true, unit: "Ma" },
    Stretching => { name: "stretching", layer: Geology, shape: Field, optional: true },
    CrustThickness => { name: "crust_thickness", layer: Geology, shape: Field, optional: true, unit: "km" },
    Plumes => { name: "plumes", layer: Geology, shape: Field, optional: true },
    Upwellings => { name: "upwellings", layer: Geology, shape: Field, optional: true },
    BoundaryAge => { name: "boundary_age", layer: Geology, shape: Field, optional: true, unit: "Ma" },
    RoughElevation => { name: "rough_elevation", layer: Elevation, shape: Field, unit: "m" },
    WindJan => { name: "wind_jan", layer: Circulation, shape: Field, value_type: V2F32, unit: "m/s" },
    WindJul => { name: "wind_jul", layer: Circulation, shape: Field, value_type: V2F32, unit: "m/s" },
    OceanCurrents => { name: "ocean_currents", layer: Circulation, shape: Field, value_type: V2F32, unit: "m/s" },
    SstAnomaly => { name: "sst_anomaly", layer: Circulation, shape: Field, unit: "degC" },
    Temperature => { name: "temperature", layer: Climate, shape: Field, unit: "degC" },
    TemperatureRange => { name: "temperature_range", layer: Climate, shape: Field, unit: "degC" },
    Precipitation => { name: "precipitation", layer: Climate, shape: Field, unit: "mm/yr" },
    PrecipitationWarmShare => { name: "precipitation_warm_share", layer: Climate, shape: Field, unit: "fraction" },
    Elevation => { name: "elevation", layer: Erosion, shape: Field, unit: "m" },
    Relief => { name: "relief", layer: Erosion, shape: Field, unit: "m" },
    Rivers => { name: "rivers", layer: Hydrology, shape: Network },
    Lakes => { name: "lakes", layer: Hydrology, shape: Partition },
    Watersheds => { name: "watersheds", layer: Hydrology, shape: Partition },
    Biome => { name: "biome", layer: Biomes, shape: Partition, catalog: true },
    ZonalWind => { name: "zonal_wind", layer: Bands, shape: Field, unit: "m/s" },
    CloudBands => { name: "cloud_bands", layer: Bands, shape: Field },
    Creatures => { name: "creatures", layer: Creatures, shape: Table },
    Deposits => { name: "deposits", layer: Resources, shape: Table },
    Cultures => { name: "cultures", layer: People, shape: Partition },
    SettledYears => { name: "settled_years", layer: People, shape: Field, unit: "years" },
    Technology => { name: "technology", layer: People, shape: Field },
    Population => { name: "population", layer: People, shape: Field, unit: "people/km²" },
    Passes => { name: "passes", layer: Passes, shape: Table },
    Settlements => { name: "settlements", layer: Towns, shape: Table },
    Roads => { name: "roads", layer: Towns, shape: Table },
    States => { name: "states", layer: States, shape: Partition },
    Faiths => { name: "faiths", layer: States, shape: Partition },
    Landmarks => { name: "landmarks", layer: States, shape: Table },
    Features => { name: "features", layer: Names, shape: Table },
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
        if s.len() != 64 || !s.is_ascii() {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("CORE-FOUNDATION-IDENTITIES-005"))]
    fn a_product_has_one_name() {
        for (i, p) in ProductId::ALL.into_iter().enumerate() {
            assert_eq!(p as usize, i);
            assert_eq!(serde_json::to_value(p).unwrap(), p.name());
            assert_eq!(ProductId::from_name(p.name()), Some(p));
        }
    }
}
