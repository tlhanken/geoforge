//! The atmosphere model shared by the circulation and climate layers.
//!
//! | Module | Concern |
//! |---|---|
//! | [`grid`] | the coarse latitude–longitude grid and the world's surface on it |
//! | [`transport`] | carrying quantities with the wind |
//! | [`cells`] | Hadley, Ferrel and polar cells; the ITCZ by longitude; monsoons |
//! | [`stationary`] | thermal pressure waves, equatorial Walker cell, continental drag |
//! | [`terrain`] | winds near the ground turned by high ground |
//! | [`radiation`] | energy balance by latitude, seasons |

pub mod cells;
pub mod flow;
pub mod grid;
pub mod radiation;
pub mod stationary;
pub mod terrain;
pub mod transport;

pub use cells::{Cells, Season, Substellar};
pub use grid::{Atmo, AtmoGrid};
pub use radiation::Radiation;
pub use stationary::{Stationary, TRADE_WIND_M_S, apply_land_drag, stationary_winds};
