//! A world's weather, derived from its stored climate and seeded by date: the storms crossing
//! its map, the weather day by day at a place and its phenomena, droughts, and the hazards
//! near a place.

pub mod drought;
pub mod exposure;
pub mod outlook;
pub mod storms;
pub mod weather;
pub mod year;

/// Box–Muller standard normal draw from uniform samples `u1`, `u2` in `[0, 1)`.
pub(crate) fn box_muller(u1: f64, u2: f64) -> f64 {
    (-2.0 * u1.max(1e-12).ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}
