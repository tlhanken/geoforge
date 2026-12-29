//! A planet's rings, as they are drawn.

use geoforge_body::{NodeKind, SolarSystem};
use geoforge_core::key::Key;
use serde::Serialize;

/// A planet's rings, in its radii, tilted with its equator.
#[derive(Debug, Clone, Serialize)]
pub struct Ring {
    pub parent: u64,
    pub inner_r: f64,
    pub outer_r: f64,
    /// Normal optical depth: ~0.4 for Saturn's, ~10⁻⁶ for Jupiter's dust.
    pub depth: f64,
    /// Ice (bright) rather than dust.
    pub icy: bool,
    pub tilt_deg: f64,
}

/// The rings of `system`'s node `parent`, if any.
#[must_use]
pub fn of(system: &SolarSystem, parent: Key) -> Option<Ring> {
    let NodeKind::Body(planet) = &system.node(parent)?.node else { return None };
    system.nodes.iter().filter(|n| n.parent == Some(parent)).find_map(|n| match &n.node {
        NodeKind::Ring(p) => {
            let r_au = planet.radius_km / geoforge_body::AU_KM;
            Some(Ring {
                parent: parent.0,
                inner_r: p.inner_au / r_au,
                outer_r: p.outer_au / r_au,
                depth: p.optical_depth(),
                icy: p.composition.fraction(geoforge_body::Species::Ice) > 0.5,
                tilt_deg: planet.obliquity_deg,
            })
        }
        _ => None,
    })
}
