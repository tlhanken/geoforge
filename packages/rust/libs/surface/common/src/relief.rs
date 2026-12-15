//! How tall topography a body holds.
//!
//! Rock at the foot of a mountain or plateau bears a load of `ρ g h`. When that exceeds what
//! the crust can carry, it flows or breaks until the load fits, so the tallest relief scales
//! as `1/g` (Mars at 0.38 g holds Olympus Mons, 2.5× Mauna Loa). Landform heights are set
//! for Earth and multiplied by [`relief_scale`]; widths stay in km.

use geoforge_body::BodyContext;

/// Relief multiplier from gravity, Earth = 1: weaker gravity holds taller topography.
#[must_use]
pub fn relief_scale(body: &BodyContext) -> f64 {
    (9.81 / body.gravity_m_s2()).clamp(0.5, 3.0)
}

/// Earth's solar system's age, Gyr.
pub const EARTH_SYSTEM_AGE_GYR: f64 = 4.57;
/// How fast a rocky planet's heat production falls, Gyr: Earth's made about twice today's
/// heat 3 Gyr ago (its uranium, thorium and potassium decaying).
pub const HEAT_DECAY_GYR: f64 = 4.3;

/// How vigorous a body's tectonics is against Earth's, Earth = 1: its surface heat flow,
/// estimated from its size and age. Rock of Earth's make produces heat in proportion to its
/// mass and loses it through its surface, so the flow goes as M / R² (its gravity), falling
/// as its heat sources decay. Event rates per area and time go with it; plates' speeds go
/// with its square, as a plate's heat flow goes with the square root of its speed.
#[must_use]
pub fn tectonic_vigour(body: &BodyContext) -> f64 {
    (body.gravity_m_s2() / 9.81 * (-(body.epoch.system_age_gyr - EARTH_SYSTEM_AGE_GYR) / HEAT_DECAY_GYR).exp()).clamp(0.2, 5.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::presets::Archetype;
    use geoforge_core::key::Key;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-COMMON-SCALING-001"))]
    fn tectonic_vigour_follows_heat_flow() {
        // Earth runs at 1; Mars, at 0.38 g, at about that; a younger Earth harder, an older
        // one more gently.
        let earth = Archetype::Earth.context(Key(1), "Earth");
        assert!((tectonic_vigour(&earth) - 1.0).abs() < 0.01);
        let mars = Archetype::Mars.context(Key(2), "Mars");
        assert!((tectonic_vigour(&mars) - mars.gravity_m_s2() / 9.81).abs() < 0.01);
        let at = |gyr: f64| tectonic_vigour(&BodyContext { epoch: geoforge_body::system::Epoch { system_age_gyr: gyr }, ..earth.clone() });
        assert!(at(1.57) > 1.9 && at(1.57) < 2.1 && at(7.57) < 0.55);
    }
}
