//! Every generator the pipeline knows, and how each layer picks one for a body.
//!
//! A layer is a slot. Its implementations are listed in order of preference; the first whose
//! preconditions hold for the body fills it. Implementations of one layer produce the same
//! products, so later layers never care which one ran.

use geoforge_body::BodyContext;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_products::{Generator, Products, RunContext};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Implementation {
    Tectonics,
    LidTectonics,
    Geology,
    LidGeology,
    Elevation,
    LidElevation,
    IceShellTectonics,
    IceShellGeology,
    IceShellElevation,
    Circulation,
    Climate,
    Erosion,
    Hydrology,
    MethaneCycle,
    Biomes,
    Creatures,
    GiantDeposits,
    People,
    Passes,
    Towns,
    States,
    Features,
    GiantBands,
}

/// Run `$body` with `$g` bound to the generator type of implementation `$i`.
macro_rules! dispatch {
    ($i:expr, $g:ident => $body:expr) => {
        dispatch!($i, $g => $body;
            Tectonics: geoforge_tectonics::Tectonics,
            LidTectonics: geoforge_lid::LidTectonics,
            Geology: geoforge_geology::Geology,
            LidGeology: geoforge_lid::LidGeology,
            Elevation: geoforge_elevation::Elevation,
            LidElevation: geoforge_lid::LidElevation,
            IceShellTectonics: geoforge_lid::shell::IceShellTectonics,
            IceShellGeology: geoforge_lid::shell::IceShellGeology,
            IceShellElevation: geoforge_lid::shell::IceShellElevation,
            Circulation: geoforge_climate::Circulation,
            Climate: geoforge_climate::Climate,
            Erosion: geoforge_hydrology::erosion::Erosion,
            Hydrology: geoforge_hydrology::Hydrology,
            MethaneCycle: geoforge_hydrology::methane::MethaneCycle,
            Biomes: geoforge_biomes::Biomes,
            Creatures: geoforge_creatures::Creatures,
            GiantDeposits: geoforge_deposits::GiantDeposits,
            People: geoforge_people::People,
            Passes: geoforge_passes::Passes,
            Towns: geoforge_towns::Towns,
            States: geoforge_states::States,
            Features: geoforge_features::Features,
            GiantBands: geoforge_bands::GiantBands,
        )
    };
    ($i:expr, $g:ident => $body:expr; $($name:ident: $generator:ty,)*) => {
        match $i {
            $(Implementation::$name => {
                type $g = $generator;
                $body
            })*
        }
    };
}

impl Implementation {
    /// In order of preference within each layer.
    pub const ALL: [Self; 23] = [
        Self::Tectonics,
        Self::LidTectonics,
        Self::IceShellTectonics,
        Self::Geology,
        Self::LidGeology,
        Self::IceShellGeology,
        Self::Elevation,
        Self::LidElevation,
        Self::IceShellElevation,
        Self::Circulation,
        Self::Climate,
        Self::Erosion,
        Self::Hydrology,
        Self::MethaneCycle,
        Self::Biomes,
        Self::Creatures,
        Self::GiantDeposits,
        Self::People,
        Self::Passes,
        Self::Towns,
        Self::States,
        Self::Features,
        Self::GiantBands,
    ];

    #[must_use]
    pub fn name(self) -> &'static str {
        dispatch!(self, G => G::NAME)
    }
    #[must_use]
    pub fn version(self) -> u32 {
        dispatch!(self, G => G::VERSION)
    }
    #[must_use]
    pub fn layer(self) -> LayerId {
        dispatch!(self, G => G::LAYER)
    }
    #[must_use]
    pub fn needs(self) -> &'static [ProductId] {
        dispatch!(self, G => G::needs())
    }
    #[must_use]
    pub fn wants(self) -> &'static [ProductId] {
        dispatch!(self, G => G::wants())
    }
    /// Where product `p` comes in the order this implementation's edits are made: those
    /// others are made from first, then all the rest together.
    #[must_use]
    pub fn edit_rank(self, p: ProductId) -> usize {
        let order = dispatch!(self, G => G::edit_order());
        order.iter().position(|&q| q == p).unwrap_or(order.len())
    }
    /// # Errors
    /// Why this implementation does not apply to the body.
    pub fn applies(self, body: &BodyContext) -> Result<(), Precondition> {
        dispatch!(self, G => G::applies(body))
    }
    #[must_use]
    pub fn default_params(self) -> serde_json::Value {
        strip_nulls(dispatch!(self, G => serde_json::to_value(<G as Generator>::Params::default()).expect("params serialize")))
    }
    /// Stored parameters with defaults filled in, normalised.
    ///
    /// # Errors
    /// If the stored value does not parse as this implementation's parameters, even with what
    /// it does not say as this build has it (an older build's world may lack a part).
    pub fn resolve_params(self, stored: Option<&serde_json::Value>) -> crate::Result<serde_json::Value> {
        dispatch!(self, G => {
            let read = |v| serde_json::from_value::<<G as Generator>::Params>(v);
            let p = match stored {
                Some(v) => read(v.clone())
                    .or_else(|_| read(crate::settings::over(&self.default_params(), v)))
                    .map_err(|e| crate::PipelineError::Invalid(format!("[params.{}] of the world's world.toml: {e}", self.name())))?,
                None => Default::default(),
            };
            Ok(serde_json::to_value(p)?)
        })
    }
    /// # Errors
    /// From the generator.
    pub fn run(self, ctx: &RunContext<'_>, inputs: &Products, params: &serde_json::Value) -> crate::Result<Products> {
        dispatch!(self, G => {
            let p: <G as Generator>::Params = serde_json::from_value(params.clone())?;
            Ok(G::run(ctx, inputs, &p)?)
        })
    }
}

/// The implementations of `layer`, in order of preference.
pub fn candidates(layer: LayerId) -> impl Iterator<Item = Implementation> {
    Implementation::ALL.into_iter().filter(move |i| i.layer() == layer)
}

/// The implementation that fills `layer` on this body.
///
/// # Errors
/// Why none applies, one reason per candidate.
pub fn select(layer: LayerId, body: &BodyContext) -> Result<Implementation, Precondition> {
    let mut why = Vec::new();
    for i in candidates(layer) {
        match i.applies(body) {
            Ok(()) => return Ok(i),
            Err(p) => why.push(format!("{} {}", i.name(), p.0)),
        }
    }
    Err(Precondition(why.join("; ")))
}

/// TOML has no null: drop null members (they mean "default").
#[must_use]
pub fn strip_nulls(v: serde_json::Value) -> serde_json::Value {
    match v {
        serde_json::Value::Object(m) => serde_json::Value::Object(m.into_iter().filter(|(_, v)| !v.is_null()).map(|(k, v)| (k, strip_nulls(v))).collect()),
        serde_json::Value::Array(a) => serde_json::Value::Array(a.into_iter().map(strip_nulls).collect()),
        o => o,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::key::Key;

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-REGISTRY-001"))]
    fn names_are_unique_and_match_serde() {
        let mut seen = std::collections::BTreeSet::new();
        for i in Implementation::ALL {
            assert!(seen.insert(i.name()), "duplicate name {}", i.name());
            assert_eq!(serde_json::to_value(i).unwrap(), serde_json::Value::from(i.name()));
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-REGISTRY-002"))]
    fn every_layer_has_an_implementation() {
        for l in LayerId::ALL {
            assert!(candidates(l).next().is_some(), "{} has no implementation", l.name());
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-REGISTRY-003"))]
    fn selection_follows_the_body() {
        let earth = Archetype::Earth.context(Key(1), "Earth");
        for l in LayerId::ALL {
            assert_eq!(select(l, &earth).is_ok(), l != LayerId::Bands, "{} on Earth", l.name());
        }
        let mars = Archetype::Mars.context(Key(1), "Mars");
        assert_eq!(select(LayerId::Tectonics, &mars), Ok(Implementation::LidTectonics));
        assert_eq!(select(LayerId::Elevation, &mars), Ok(Implementation::LidElevation));
        assert_eq!(select(LayerId::Climate, &mars), Ok(Implementation::Climate));
        assert!(select(LayerId::Hydrology, &mars).is_err(), "no surface water");
        let giant = Archetype::GasGiant.context(Key(1), "Jove");
        let why = select(LayerId::Tectonics, &giant).unwrap_err();
        assert!(why.0.contains("tectonics"), "{why}");
        assert_eq!(select(LayerId::Bands, &giant), Ok(Implementation::GiantBands));
    }
}
