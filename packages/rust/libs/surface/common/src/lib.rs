//! What the geoforge surface layers share: deterministic noise, the preconditions that pick
//! a layer's generator, relief scaled by gravity, smooth ramps, and
//! linear systems on a grid that closes round the world.

pub mod blur;
pub mod easing;
pub mod heap;
pub mod noise;
pub mod preconditions;
pub mod relief;
pub mod ring;
