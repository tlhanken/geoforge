//! The energy balance by latitude lives in the core crate, so the solar-system layer's CO₂
//! thermostat can use it too.

pub use geoforge_physics::energy_balance::{Radiation, seasonal_swing};
