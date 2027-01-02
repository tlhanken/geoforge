//! Nebulae and globular clusters as something to draw and tell about.

use crate::exotics::in_nebula;
use crate::resolve::GalaxyAt;
use geoforge_body::exotics::Exotics;
use geoforge_body::{NodeKind, OrbitalNode, SolarSystem};
use geoforge_core::address::{Address, GalaxyRef};
use geoforge_deep_sky::nebulae::{Nebula, NebulaKind};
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

impl DeepSkyDot {
    /// Whether `q`, in small letters, is in its name or that of a material it holds.
    #[must_use]
    pub fn goes_by(&self, q: &str) -> bool {
        self.name.to_lowercase().contains(q) || self.materials.iter().any(|m| m.to_lowercase().contains(q))
    }

    /// What kind it is, and what it holds or how far off it is.
    #[must_use]
    pub fn told(&self) -> String {
        let kind = NebulaKind::ALL.into_iter().find(|k| k.code() == self.kind).map_or("nebula", NebulaKind::label);
        if self.materials.is_empty() { format!("{kind}, {:.0} ly off", self.distance_pc * 3.2616) } else { format!("{kind}: holds {} (fictional)", self.materials.join(", ")) }
    }
}

/// A fictional material found in a system.
#[derive(Debug, Serialize)]
pub struct ExoticFind {
    pub material: String,
    pub place: String,
    pub address: Option<String>,
}

/// Where `system`, at the address `at`, holds `exotics`.
#[must_use]
pub fn finds(exotics: &Exotics, system: &SolarSystem, at: &Address) -> Vec<ExoticFind> {
    let found = crate::exotics::in_system(exotics, system, true).into_iter();
    found.map(|f| ExoticFind { material: f.material, place: f.place, address: f.body.map(|k| at.body(k).to_string()) }).collect()
}

/// A belt of small bodies to draw and tell about.
#[derive(Debug, Serialize)]
pub struct Belt {
    pub name: String,
    pub parent: Option<u64>,
    pub inner_au: f64,
    pub outer_au: f64,
    /// Its members' types, "C 45%, S 30%, …".
    pub mix: Option<String>,
}

/// The belts of `system`.
#[must_use]
pub fn belts(system: &SolarSystem) -> Vec<Belt> {
    let belt = |n: &OrbitalNode| match &n.node {
        NodeKind::Belt(p) => Some(Belt { name: n.name.clone(), parent: n.parent.map(|k| k.0), inner_au: p.inner_au, outer_au: p.outer_au, mix: geoforge_bodies::asteroids::mix_line(system, n.key) }),
        _ => None,
    };
    system.nodes.iter().filter_map(belt).collect()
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

/// A galaxy to draw.
#[derive(Debug, Clone, Serialize)]
pub struct GalaxyDot {
    pub address: Option<String>,
    pub name: String,
    pub kind: String,
    /// From the home galaxy, Mpc.
    pub position_mpc: [f32; 3],
    pub stellar_msun: f64,
    pub radius_kpc: f64,
    pub colour: [u8; 3],
    pub home: bool,
    /// What its active nucleus is, if it is active ("Seyfert nucleus", "quasar").
    pub active: Option<String>,
}

/// The real universe's galaxies: the Milky Way and those its sky lists, placed from the
/// Sun's sky (distance and direction).
pub fn real_galaxies(universe: &Address) -> Vec<GalaxyDot> {
    let mut out = vec![GalaxyDot {
        address: Some(universe.galaxy(GalaxyRef::MilkyWay).to_string()),
        name: "Milky Way".into(),
        kind: "SBbc".into(),
        position_mpc: [0.0; 3],
        stellar_msun: geoforge_galaxy::Galaxy::milky_way().mass_msun(),
        radius_kpc: 15.0,
        colour: geoforge_galaxy::Galaxy::milky_way().morphology.colour(),
        home: true,
        active: None,
    }];
    let sol = geoforge_bodies::sol::archetype(crate::resolve::REAL_SEED, geoforge_body::Archetype::Earth).0;
    let observer = geoforge_starfield::sky::Observer::of_system(&sol, 8.2);
    if let Some(site) = &sol.root.site {
        for g in crate::sky::seen(site, None, sol.root.seed, &geoforge_galaxy::Galaxy::milky_way(), &observer, 12.0) {
            let p = [0, 1, 2].map(|k| ((observer.position_pc[k] + g.direction[k] * g.distance_pc) / 1e6) as f32);
            let luminosity = 10f64.powf(-0.4 * (g.absolute_v - 4.83));
            out.push(GalaxyDot {
                address: None,
                name: g.name,
                kind: g.kind,
                position_mpc: p,
                stellar_msun: 2.0 * luminosity,
                radius_kpc: g.scale_deg.to_radians() * g.distance_pc * 7.0 / 1000.0,
                colour: [200, 210, 230],
                home: false,
                // The real galaxies' nuclei are not modelled.
                active: None,
            });
        }
    }
    out
}
