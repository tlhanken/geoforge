//! Geoforge core: keys, seeds and addresses, geometry and grids, the five data shapes, and
//! product identities and provenance. Data only: generation algorithms live in other crates.

pub mod address;
pub mod galactic;
pub mod geom;
pub mod grid;
pub mod key;
pub mod product;
pub mod seed;
pub mod shapes;

pub use address::{Address, GalaxyRef, Level, StarRef};
pub use geom::{LatLon, UnitVec3, Vec3};
pub use grid::{AnyGrid, Cell, EquirectGrid, Grid, GridSpec};
pub use key::{Key, KeyAllocator};
pub use product::{LayerId, ProductId, Source, Status};
pub use seed::Seed;
pub use shapes::{Edge, Event, EventKind, Field, Network, Partition, Place, Table, Timeline};

/// Current schema version of every stored document.
pub const SCHEMA_VERSION: u32 = 1;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid: {0}")]
    Invalid(String),
    #[error("missing input: {0}")]
    MissingInput(ProductId),
    #[error("not applicable: {0}")]
    NotApplicable(product::Precondition),
    #[error("unsupported: {0}")]
    Unsupported(String),
}
