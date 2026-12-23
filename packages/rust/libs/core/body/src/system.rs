//! The orbital tree: what each parent knows about its children.

use super::SOLAR_MASS_KG;
use super::matter::Composition;
use geoforge_core::address::Address;
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use serde::{Deserialize, Serialize};

/// The world's present moment.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Epoch {
    /// Age of the system at the present, billions of years.
    pub system_age_gyr: f64,
}

/// Root of a thin world: one solar system with its own key and seed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SystemRoot {
    pub key: Key,
    pub seed: Seed,
    pub name: String,
    pub epoch: Epoch,
    /// Where the system is in its universe (its address, to the system's level); `None` for
    /// systems made before addresses and hand-made ones. Never affects seeds.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub placement: Option<Address>,
    /// The stellar population the system was drawn from, when it was drawn from a galaxy.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub site: Option<GalacticSite>,
    /// The present as a Julian date (Terrestrial Time), for a system with a real calendar
    /// (the Solar System).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub present_jd_tt: Option<f64>,
}

/// Where a system is in its galaxy: the roster's "location".
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GalacticSite {
    /// The galaxy model's name, e.g. "Milky Way".
    pub galaxy: String,
    /// Distance from the galaxy's centre, kpc (the Sun: 8.2).
    pub radius_kpc: f64,
    /// Position in the galaxy, pc from its centre, z toward its north pole. `None` (systems
    /// made before positions): at `radius_kpc` in the plane, at an azimuth from the system's
    /// seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub position_pc: Option<[f64; 3]>,
    /// The seed of the galaxy's stars. `None`: drawn from the system's seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub galaxy_seed: Option<geoforge_core::seed::Seed>,
    /// The star the system was made at, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub star: Option<geoforge_core::galactic::StarId>,
    /// How the system's frame sits in the galaxy: its rows are the system frame's axes in
    /// galactic coordinates as seen from the system (x toward the galaxy's centre, z toward
    /// its north pole). `None`: a rotation from the system's seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub orientation: Option<[[f64; 3]; 3]>,
    /// The universe around the galaxy. `None`: one seeded from the galaxy's seed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub universe: Option<geoforge_core::galactic::UniverseSite>,
}

/// Keplerian orbital elements. The period is derived from `a_au` and the parent's mass.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Elements {
    pub a_au: f64,
    pub e: f64,
    pub i_deg: f64,
    pub lan_deg: f64,
    pub argp_deg: f64,
    pub m0_deg: f64,
}

impl Elements {
    /// These elements `t_days` later under `p`: the node and periapsis turned, the mean
    /// anomaly held back by the periapsis's advance so the mean longitude keeps its pace.
    #[must_use]
    pub fn precessed(&self, p: Precession, t_days: f64) -> Self {
        let (node, peri) = (p.node_deg_day * t_days, p.periapsis_deg_day * t_days);
        Self { lan_deg: self.lan_deg + node, argp_deg: self.argp_deg + peri - node, m0_deg: self.m0_deg - peri, ..*self }
    }

    /// Position relative to the parent at mean anomaly `mean_deg`, in `a_au`'s units, in the
    /// plane the elements are measured from (x toward the reference direction).
    #[must_use]
    pub fn position_at(&self, mean_deg: f64) -> [f64; 3] {
        let mean = mean_deg.to_radians().rem_euclid(std::f64::consts::TAU);
        let ecc = self.e.clamp(0.0, 0.99);
        // Kepler's equation, E − e·sin E = M, by Newton's method.
        let mut big_e = if ecc > 0.8 { std::f64::consts::PI } else { mean };
        for _ in 0..50 {
            let step = (big_e - ecc * big_e.sin() - mean) / (1.0 - ecc * big_e.cos());
            big_e -= step;
            if step.abs() < 1e-13 {
                break;
            }
        }
        let nu = 2.0 * ((1.0 + ecc).sqrt() * (big_e / 2.0).sin()).atan2((1.0 - ecc).sqrt() * (big_e / 2.0).cos());
        let r = self.a_au * (1.0 - ecc * big_e.cos());
        let u = self.argp_deg.to_radians() + nu;
        let (node, inc) = (self.lan_deg.to_radians(), self.i_deg.to_radians());
        [r * (node.cos() * u.cos() - node.sin() * u.sin() * inc.cos()), r * (node.sin() * u.cos() + node.cos() * u.sin() * inc.cos()), r * u.sin() * inc.sin()]
    }
}

/// A star as it is now. A remnant (white dwarf, neutron star, black hole) is a star here too:
/// it is what the system's bodies orbit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Star {
    pub mass_solar: f64,
    pub luminosity_solar: f64,
    pub radius_solar: f64,
    pub temperature_k: f64,
    pub age_gyr: f64,
    pub metallicity_dex: f64,
    pub spectral_class: String,
    #[serde(default, skip_serializing_if = "StellarStage::is_main_sequence")]
    pub stage: StellarStage,
    /// Mass on the zero-age main sequence, M☉. `None`: the star has lost no mass to speak of
    /// and this is `mass_solar`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_mass_solar: Option<f64>,
}

impl Star {
    /// Mass on the zero-age main sequence, M☉.
    #[must_use]
    pub fn initial_mass(&self) -> f64 {
        self.initial_mass_solar.unwrap_or(self.mass_solar)
    }
}

/// Where a star is in its life.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StellarStage {
    /// Burning hydrogen in its core: a dwarf (luminosity class V).
    #[default]
    MainSequence,
    /// Core hydrogen spent, swelling toward a giant (IV).
    Subgiant,
    /// A red giant: burning hydrogen in a shell, then helium (III).
    Giant,
    /// A massive star after the main sequence, blue to red (I).
    Supergiant,
    /// The carbon–oxygen core left by a star under ~8 M☉, cooling.
    WhiteDwarf,
    /// Left by a core-collapse supernova of a star of ~8–20 M☉.
    NeutronStar,
    /// Left by the collapse of a star over ~20 M☉.
    BlackHole,
    /// Too light to burn hydrogen (under ~0.08 M☉): glowing from its birth heat, cooling.
    BrownDwarf,
}

impl StellarStage {
    #[must_use]
    pub fn is_main_sequence(&self) -> bool {
        *self == Self::MainSequence
    }
    /// A white dwarf, neutron star or black hole.
    #[must_use]
    pub fn is_remnant(&self) -> bool {
        matches!(self, Self::WhiteDwarf | Self::NeutronStar | Self::BlackHole)
    }
    /// What it is to look at: a star, or which kind of remnant or brown dwarf.
    #[must_use]
    pub fn kind(&self) -> &'static str {
        match self {
            Self::WhiteDwarf => "white_dwarf",
            Self::BrownDwarf => "brown_dwarf",
            Self::NeutronStar => "neutron_star",
            Self::BlackHole => "black_hole",
            _ => "star",
        }
    }
    #[must_use]
    pub fn label(&self) -> &'static str {
        match self {
            Self::MainSequence => "main-sequence star",
            Self::Subgiant => "subgiant",
            Self::Giant => "red giant",
            Self::Supergiant => "supergiant",
            Self::WhiteDwarf => "white dwarf",
            Self::NeutronStar => "neutron star",
            Self::BlackHole => "black hole",
            Self::BrownDwarf => "brown dwarf",
        }
    }
}

/// Physical class of a body. "Moon" is a role (its parent is a body), not a class.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BodyClass {
    /// Solid and massive enough to be round: rocky planets and large moons, rocky or icy.
    Terrestrial,
    GasGiant,
    IceGiant,
    /// Not round: asteroids, comets, small moons.
    SmallBody,
}

impl BodyClass {
    /// Its name in a sentence: rocky, gas giant, ice giant or small body.
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::Terrestrial => "rocky",
            Self::GasGiant => "gas giant",
            Self::IceGiant => "ice giant",
            Self::SmallBody => "small body",
        }
    }
}

/// What a parent knows about a body.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BodyExterior {
    pub class: BodyClass,
    pub mass_kg: f64,
    pub radius_km: f64,
    pub rotation_h: f64,
    pub obliquity_deg: f64,
}

/// Size distribution of a belt or ring population: dN/dD ∝ D^−q from `min_km` to `max_km`,
/// steepening past a knee if it has one (the Kuiper belt's and Trojans' largest bodies are
/// far fewer than one power law gives: Fraser et al. 2014).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PowerLaw {
    pub min_km: f64,
    pub max_km: f64,
    /// Differential exponent q in dN/dD ∝ D^-q.
    pub exponent: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub knee: Option<Knee>,
}

/// Where a size distribution steepens, and its differential exponent beyond.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Knee {
    pub km: f64,
    pub exponent: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Population {
    pub inner_au: f64,
    pub outer_au: f64,
    pub count_estimate: f64,
    pub size_law: PowerLaw,
    pub composition: Composition,
}

impl PowerLaw {
    /// One power law, no knee.
    #[must_use]
    pub fn new(min_km: f64, max_km: f64, exponent: f64) -> Self {
        Self { min_km, max_km, exponent, knee: None }
    }

    /// This law, steepening to differential `exponent` past `km`.
    #[must_use]
    pub fn with_knee(self, km: f64, exponent: f64) -> Self {
        Self { knee: Some(Knee { km, exponent }), ..self }
    }

    /// Mean of D² over the distribution, km².
    #[must_use]
    pub fn mean_square_km2(&self) -> f64 {
        // ∫ D^k · n(D) dD over each piece, n continuous at the knee.
        let span = |a: f64, b: f64, k: f64| {
            if b <= a {
                0.0
            } else if (k + 1.0).abs() < 1e-9 {
                (b / a).ln()
            } else {
                (b.powf(k + 1.0) - a.powf(k + 1.0)) / (k + 1.0)
            }
        };
        let moment = |m: f64| match self.knee.filter(|k| k.km > self.min_km && k.km < self.max_km) {
            None => span(self.min_km, self.max_km, m - self.exponent),
            Some(k) => span(self.min_km, k.km, m - self.exponent) + k.km.powf(k.exponent - self.exponent) * span(k.km, self.max_km, m - k.exponent),
        };
        moment(2.0) / moment(0.0)
    }

    /// How many of `total` bodies (all over `min_km`) are larger than `d_km`.
    #[must_use]
    pub fn count_above(&self, total: f64, d_km: f64) -> f64 {
        let d = d_km.max(self.min_km);
        if d >= self.max_km {
            return 0.0;
        }
        let plain = |d: f64| total * (d / self.min_km).powf(1.0 - self.exponent);
        match self.knee {
            Some(k) if d > k.km && k.km > self.min_km => plain(k.km) * (d / k.km).powf(1.0 - k.exponent),
            _ => plain(d),
        }
    }

    /// The diameter of the `rank`-th largest (1 the largest) of `total` bodies, km.
    #[must_use]
    pub fn diameter_at_rank(&self, total: f64, rank: f64) -> f64 {
        let plain = self.min_km * (total / rank).powf(1.0 / (self.exponent - 1.0));
        let d = match self.knee {
            Some(k) if k.km > self.min_km && plain > k.km => {
                let at_knee = total * (k.km / self.min_km).powf(1.0 - self.exponent);
                k.km * (at_knee / rank).powf(1.0 / (k.exponent - 1.0))
            }
            _ => plain,
        };
        d.min(self.max_km)
    }
}

impl Population {
    /// For a ring, its normal optical depth: the particles' cross-section over the annulus
    /// they fill. Saturn's rings, 1.6×10¹⁹ particles of 1 cm–10 m, average ~0.4 (the B ring is
    /// 1–5, the C ring ~0.1); Jupiter's main ring ~10⁻⁶.
    #[must_use]
    pub fn optical_depth(&self) -> f64 {
        let area = std::f64::consts::PI * (self.outer_au.powi(2) - self.inner_au.powi(2)) * super::AU_KM.powi(2);
        self.count_estimate * std::f64::consts::FRAC_PI_4 * self.size_law.mean_square_km2() / area.max(1e-30)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum NodeKind {
    Barycenter,
    Star(Star),
    Body(BodyExterior),
    Belt(Population),
    Ring(Population),
}

/// A node of a system's orbital tree.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OrbitalNode {
    pub key: Key,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parent: Option<Key>,
    pub node: NodeKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elements: Option<Elements>,
    /// How the orbit turns, when it does enough to matter (the Moon's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub precession: Option<Precession>,
}

/// An orbit turning at steady rates, degrees per day: its node (negative: regressing, as the
/// Moon's does once in 18.6 years under the Sun's pull) and its periapsis longitude. The
/// mean longitude keeps the sidereal period.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Precession {
    pub node_deg_day: f64,
    pub periapsis_deg_day: f64,
}

/// `system.json`: the root plus the orbital tree (exteriors only).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SolarSystem {
    pub root: SystemRoot,
    pub nodes: Vec<OrbitalNode>,
}

impl SolarSystem {
    #[must_use]
    pub fn node(&self, key: Key) -> Option<&OrbitalNode> {
        self.nodes.iter().find(|n| n.key == key)
    }
    #[must_use]
    pub fn children(&self, key: Key) -> Vec<&OrbitalNode> {
        self.nodes.iter().filter(|n| n.parent == Some(key)).collect()
    }
    #[must_use]
    pub fn by_name(&self, name: &str) -> Option<&OrbitalNode> {
        self.nodes.iter().find(|n| n.name.eq_ignore_ascii_case(name))
    }
    /// Total mass orbited by `key` (its parent's mass, or the barycentre's members' masses).
    #[must_use]
    pub fn central_mass_kg(&self, key: Key) -> f64 {
        let Some(parent) = self.node(key).and_then(|n| n.parent) else { return 0.0 };
        self.mass_of(parent)
    }
    #[must_use]
    pub fn mass_of(&self, key: Key) -> f64 {
        match self.node(key).map(|n| &n.node) {
            Some(NodeKind::Star(s)) => s.mass_solar * SOLAR_MASS_KG,
            Some(NodeKind::Body(b)) => b.mass_kg,
            Some(NodeKind::Barycenter) => self.children(key).iter().map(|c| self.mass_of(c.key)).sum(),
            _ => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Kuiper belt's sizes: 10⁹ over 1 km and 10⁵ over 100 km by D⁻³, then D⁻⁵ to ~10
    /// over 1000 km; ranks and counts agree, the law is continuous at the knee, and steepening
    /// lowers the mean square.
    #[test]
    #[cfg_attr(any(), bloomery("CORE-BODY-SYSTEM-001"))]
    fn a_knee_steepens_the_largest() {
        let plain = PowerLaw::new(1.0, 2400.0, 3.0);
        let kuiper = plain.with_knee(100.0, 5.0);
        assert!((kuiper.count_above(1e9, 100.0) / 1e5 - 1.0).abs() < 1e-9);
        assert!((kuiper.count_above(1e9, 1000.0) - 10.0).abs() < 1e-6 && (plain.count_above(1e9, 1000.0) - 1000.0).abs() < 1e-6);
        assert!((kuiper.diameter_at_rank(1e9, 10.0) - 1000.0).abs() < 1e-6);
        assert!((kuiper.diameter_at_rank(1e9, 1e5) - 100.0).abs() < 1e-6 && (kuiper.diameter_at_rank(1e9, 1e7) - 10.0).abs() < 1e-6);
        assert_eq!(kuiper.diameter_at_rank(1e9, 1.0), 2400.0_f64.min(kuiper.diameter_at_rank(1e9, 1.0)));
        assert!(kuiper.mean_square_km2() < plain.mean_square_km2());
        assert_eq!(kuiper.count_above(1e9, 3000.0), 0.0);
    }
    use crate::{AU_KM, Species};

    /// Saturn's rings, as the Solar System gives them: an optical depth of ~0.4 on average.
    #[test]
    #[cfg_attr(any(), bloomery("CORE-BODY-SYSTEM-002"))]
    fn saturns_rings_are_opaque_enough() {
        let rings = Population {
            inner_au: 74_658.0 / AU_KM,
            outer_au: 136_775.0 / AU_KM,
            count_estimate: 1.6e19,
            size_law: PowerLaw { min_km: 1e-5, max_km: 0.01, exponent: 3.0, knee: None },
            composition: Composition::from_weights(&[(Species::Ice, 1.0)]),
        };
        let tau = rings.optical_depth();
        assert!((0.3..0.6).contains(&tau), "{tau}");
        // A flat law's mean square is (max² + max·min + min²)/3.
        let flat = PowerLaw { min_km: 1.0, max_km: 2.0, exponent: 0.0, knee: None };
        assert!((flat.mean_square_km2() - 7.0 / 3.0).abs() < 1e-12);
    }
}
