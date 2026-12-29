//! Nebulae and globular clusters as something to draw and tell about.

use crate::exotics::in_nebula;
use crate::resolve::GalaxyAt;
use geoforge_body::exotics::Exotics;
use geoforge_core::address::Address;
use geoforge_deep_sky::nebulae::Nebula;
use serde::Serialize;

/// A nebula or globular cluster to draw and tell about.
#[derive(Debug, Clone, Serialize)]
pub struct DeepSkyDot {
    pub id: String,
    /// emission, reflection, dark, planetary, supernova_remnant or globular.
    pub kind: &'static str,
    pub name: String,
    /// Where it is in the galaxy, kpc, and from the centre asked about, pc.
    pub position_kpc: [f64; 3],
    pub offset_pc: [f64; 3],
    pub distance_pc: f64,
    pub radius_pc: f64,
    pub facts: Vec<[String; 2]>,
    /// The system of the star that lights it or left it.
    pub star: Option<String>,
    /// The fictional materials it holds.
    pub materials: Vec<String>,
}

/// Nebula `n` as seen from `centre` (pc), with the address and name of its `star`, if it has one.
#[must_use]
pub fn nebula(n: &Nebula, centre: [f64; 3], star: Option<(Address, String)>, exotics: &Exotics) -> DeepSkyDot {
    let mut facts = n.facts();
    if let (Some((_, name)), Some(stage)) = (&star, n.star_stage) {
        facts.push(["Its star".into(), format!("{name} ({})", stage.label())]);
    }
    let materials: Vec<String> = in_nebula(exotics, n).into_iter().map(|m| m.name.clone()).collect();
    facts.extend(materials.iter().map(|m| [format!("{m} (fictional)"), "found here".into()]));
    DeepSkyDot {
        id: n.id.to_string(),
        kind: n.kind.code(),
        name: n.name.clone(),
        position_kpc: n.centre_pc.map(|v| v / 1000.0),
        offset_pc: [0, 1, 2].map(|k| n.centre_pc[k] - centre[k]),
        distance_pc: n.distance_pc(centre),
        radius_pc: n.radius_pc,
        facts,
        star: star.map(|(a, _)| a.to_string()),
        materials,
    }
}

/// `galaxy`'s globular clusters, their distances from `centre` (pc).
#[must_use]
pub fn globulars(galaxy: &GalaxyAt, centre: [f64; 3]) -> Vec<DeepSkyDot> {
    galaxy
        .globulars()
        .into_iter()
        .map(|g| DeepSkyDot {
            id: format!("gc{}", g.index),
            kind: "globular",
            name: g.name.clone(),
            position_kpc: g.position_pc.map(|v| v / 1000.0),
            offset_pc: [0, 1, 2].map(|k| g.position_pc[k] - centre[k]),
            distance_pc: g.distance_pc(centre),
            radius_pc: 3.0 * g.half_light_pc,
            facts: g.facts(),
            star: None,
            materials: Vec::new(),
        })
        .collect()
}
