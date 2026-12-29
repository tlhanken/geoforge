//! Systems drawn from a galaxy: any star, living or dead, alone or in a multiple, with the
//! planets it formed and kept. The focus is the most Earth-like solid body, if there is one.
//!
//! The tree: a single star at the root; a wide binary as the primary with its companion in
//! orbit (planets around each star, inside its stable zone: the companion's named "B I", "B
//! II"); a close binary (under 1 AU) as a barycentre with both stars and the planets around
//! both; a triple's outer star orbits whichever of these is the root. A supernova that blows
//! off more than half a pair's mass unbinds it, and the companion is gone. A pair close enough
//! to touch lives through it ([`geoforge_stars::binary`]): it may now be a white dwarf with a red dwarf
//! days apart, round which the primary's planets, formed before, now orbit, or one star.
//!
//! Planets close to their star are tidally locked: within 0.35 AU·M^(1/3)·(age/4.5 Gyr)^(1/6)
//! (Mercury's distance for the Sun; the whole habitable zone of a red dwarf). An eccentric one
//! settles into Mercury's 3:2 resonance instead, and one with enough air may be held off by
//! its thermal tide ([`geoforge_bodies::spin`]). A rocky world's tilt wanders unless a big moon steadies
//! it. Giants keep their Trojans where no heavier neighbour clears them.

use crate::dynamics;
use crate::moons;
use crate::planets::{self, Architecture, Belt, Disk, binary_survival, p_type_limit, s_type_limit};
use crate::system::{Generated, MOON_HILL_SHARE, ROMAN, hill_km, planet_radius_earth};
use geoforge_bodies::context::{belt_member, body_context};
use geoforge_bodies::spin::{self, set_body};
use geoforge_bodies::worlds::{Habitability, habitability};
use geoforge_body::derived::orbital_period_days;
use geoforge_body::{
    AU_KM, BodyClass, BodyContext, BodyExterior, Composition, EARTH_MASS_KG, EARTH_RADIUS_KM, Elements, Epoch, NodeKind, OrbitalNode, Population, PowerLaw, SOLAR_MASS_KG, SolarSystem, Species, Star,
    StellarStage, SystemRoot, TectonicRegime,
};
use geoforge_core::key::{Key, KeyAllocator};
use geoforge_core::seed::Seed;
use geoforge_draw::Draw;
use geoforge_galaxy::Galaxy;
use geoforge_starfield::population::{Companion, Phenotype, draw as draw_phenotype};
use geoforge_stars::binary;
use geoforge_stars::{birth_luminosity, evolve};
use std::fmt;

/// A system with nothing solid in it to make a world of.
#[derive(Debug, Clone, PartialEq)]
pub struct Barren {
    pub system: Box<SolarSystem>,
    /// What it is, in a sentence.
    pub reason: String,
}

impl fmt::Display for Barren {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.reason)
    }
}

impl std::error::Error for Barren {}

/// Binaries closer than this at birth (AU) are orbited as a pair.
const CLOSE_PAIR_AU: f64 = 1.0;

/// A system drawn from `galaxy`, or [`Barren`] when it has no solid body (a black hole, say).
///
/// # Errors
/// When the system has no solid body to focus on.
pub fn galactic_system(seed: Seed, galaxy: &Galaxy) -> Result<Generated, Barren> {
    build(seed, &draw_phenotype(galaxy, seed))
}

/// The system at star `id` of `field`, seeded by the star's identity; `None` if the field
/// has no such star.
///
/// # Errors
/// When the system has no solid body to focus on.
pub fn system_at(field: &geoforge_starfield::Starfield, id: &geoforge_core::galactic::StarId) -> Option<Result<Generated, Barren>> {
    let star = field.star(id)?;
    let seed = id.seed(field.galaxy_seed());
    Some(build(seed, &geoforge_starfield::population::of_star(&star, field.galaxy(), field.galaxy_seed(), seed)))
}

/// The system of phenotype `ph`.
///
/// # Errors
/// When the system has no solid body to focus on.
pub fn build(seed: Seed, ph: &Phenotype) -> Result<Generated, Barren> {
    let mut b = Builder { seed, ph, d: Draw::new(seed.child(b"galactic-system")), keys: KeyAllocator::starting_at(0), sys_name: geoforge_names::name(seed.0), nodes: Vec::new() };
    let root_key = b.keys.fresh();
    let stars = b.stars();
    let hosts = b.hosts(&stars);
    let planets = b.planets(&hosts);
    b.moons(&planets, &hosts);
    for (h, host) in hosts.iter().enumerate() {
        let names: Vec<&str> = planets.iter().filter(|p| p.host == h).map(|p| p.name.as_str()).collect();
        for (i, belt) in dynamics::trojans(&host.arch.planets, host.mass) {
            b.nodes.push(trojans(&mut b.d, b.keys.fresh(), host.key, names[i], belt));
        }
    }
    let Builder { sys_name, nodes, mut keys, .. } = b;
    let age = ph.age_gyr;
    let root = SystemRoot { key: root_key, seed, name: sys_name.clone(), epoch: Epoch { system_age_gyr: age }, placement: None, site: Some(ph.site.clone()), present_jd_tt: None };
    let mut system = SolarSystem { root, nodes };
    // A locked rocky world with enough air may be held off one face by its thermal tide.
    let locked: Vec<(Key, f64)> = planets.iter().filter(|p| p.ext.class == BodyClass::Terrestrial && p.a_au < tidal_lock_au(p.host_mass, age)).map(|p| (p.key, p.host_mass)).collect();
    spin::thermal_tides(&mut system, &locked);
    add_rings(&mut system, &planets, &mut keys, seed);
    match focus(&system) {
        Some(focus) => Ok(Generated { system, focus }),
        None => Err(Barren { reason: format!("{sys_name} is {} with nothing solid in orbit", describe_star(&stars.primary)), system: Box::new(system) }),
    }
}

/// Rings, by how cold each giant is.
fn add_rings(system: &mut SolarSystem, planets: &[Placed], keys: &mut KeyAllocator, seed: Seed) {
    let mut ring_draw = Draw::new(seed.child(b"rings"));
    for p in planets.iter().filter(|p| matches!(p.ext.class, BodyClass::GasGiant | BodyClass::IceGiant)) {
        let Some(ctx) = body_context(system, p.key) else { continue };
        let teq = geoforge_body::derived::equilibrium_temperature_k(ctx.irradiance.flux_w_m2, 0.3);
        let host = moons::Host { key: p.key, name: &p.name, ext: &p.ext, hill_km: hill_km(p.a_au, p.ext.mass_kg, p.host_mass), locked: false, belt_ratio: None };
        let key = keys.fresh();
        system.nodes.extend(moons::rings(&mut ring_draw, key, &host, teq));
    }
}

/// A system of a phenotype being built, its nodes drawn in order from one stream.
struct Builder<'a> {
    seed: Seed,
    ph: &'a Phenotype,
    d: Draw,
    keys: KeyAllocator,
    sys_name: String,
    nodes: Vec<OrbitalNode>,
}

/// The system's stars as they are now.
struct Stars {
    primary: Star,
    /// The inner companion, if still bound: what it is, its birth orbit, and today's
    /// separation and eccentricity.
    companion: Option<(Star, Companion, (f64, f64))>,
    /// Whether the pair is close (planets around both) now, and was at birth.
    close: bool,
    born_close: bool,
    /// What the primary's planets orbit: the primary, or the close pair's barycentre.
    host_key: Key,
    /// The wide companion's key.
    b_key: Option<Key>,
    /// The inner pair's mass at birth and now, M☉.
    pair_birth: f64,
    pair_now: f64,
}

impl Builder<'_> {
    fn lettered(&self, l: &str) -> String {
        if self.ph.companions.is_empty() { self.sys_name.clone() } else { format!("{} {l}", self.sys_name) }
    }

    /// The stars, as they lived: the inner pair lives as a pair (close enough, one star's
    /// envelope goes to the other or swallows it; see `binary`); the outer star of a triple
    /// lives as if alone. Companions a supernova unbound are gone.
    fn stars(&mut self) -> Stars {
        let ph = self.ph;
        let (age, feh) = (ph.age_gyr, ph.metallicity_dex);
        let pair = ph.companions.first().map(|c| binary::evolve_pair(ph.primary_mass, c.initial_mass, c.a_au, c.e, age, feh));
        let primary = pair.as_ref().map_or_else(|| evolve(ph.primary_mass, age, feh), |p| p.primary.clone());
        // With its birth orbit, and today's separation and eccentricity.
        let companion = pair.as_ref().zip(ph.companions.first()).and_then(|(p, c)| p.companion.clone().map(|s| (s, *c, (p.a_au, p.e))));
        let outer = ph.companions.get(1).map(|c| (evolve(c.initial_mass, age, feh), *c));
        let pair_birth = ph.primary_mass + ph.companions.first().map_or(0.0, |c| c.initial_mass);
        let pair_now = primary.mass_solar + companion.as_ref().map_or(0.0, |c| c.0.mass_solar);
        // Planets formed around the pair as it was born.
        let born_close = ph.companions.first().is_some_and(|c| c.a_au < CLOSE_PAIR_AU);
        let companion = companion.filter(|(s, _, _)| bound(&[&primary, s], pair_birth, pair_now));
        let close = companion.as_ref().is_some_and(|(_, _, (a, _))| *a < CLOSE_PAIR_AU);
        let (host_key, b_key) = self.pair_nodes(&primary, companion.as_ref(), close, pair_now);
        let total_birth = pair_birth + ph.companions.get(1).map_or(0.0, |c| c.initial_mass);
        let total_now = pair_now + outer.as_ref().map_or(0.0, |o| o.0.mass_solar);
        let merged = pair.as_ref().is_some_and(|p| matches!(p.history, binary::History::Merged { .. }));
        let outer = outer.filter(|(s, _)| (companion.is_some() || merged) && bound(&[&primary, s], total_birth, total_now));
        if let Some((c_star, c)) = &outer {
            let el = orbit(&mut self.d, c.a_au * total_birth / total_now, c.e);
            let node = star_node(self.keys.fresh(), self.lettered("C"), Some(host_key), c_star.clone(), Some(el));
            self.nodes.push(node);
        }
        Stars { primary, companion, close, born_close, host_key, b_key, pair_birth, pair_now }
    }

    /// The primary and its inner companion: around a barycentre when close, else the
    /// companion around the primary. Returns the planets' host and the wide companion's key.
    fn pair_nodes(&mut self, primary: &Star, companion: Option<&(Star, Companion, (f64, f64))>, close: bool, pair_now: f64) -> (Key, Option<Key>) {
        let a_key = self.keys.fresh();
        match companion {
            Some((b, _, (a, e))) if close => {
                // A barycentre with both stars around it.
                let host_key = self.keys.fresh();
                self.nodes.push(OrbitalNode { key: host_key, name: self.sys_name.clone(), parent: None, node: NodeKind::Barycenter, elements: None, precession: None });
                let share_b = b.mass_solar / pair_now;
                // One orbit seen from the barycentre: B mirrors A, opposite it at every moment.
                let orbit_a = orbit(&mut self.d, a * share_b, *e);
                let orbit_b = Elements { a_au: a * (1.0 - share_b), argp_deg: (orbit_a.argp_deg + 180.0) % 360.0, ..orbit_a };
                self.nodes.push(star_node(a_key, self.lettered("A"), Some(host_key), primary.clone(), Some(orbit_a)));
                let node = star_node(self.keys.fresh(), self.lettered("B"), Some(host_key), b.clone(), Some(orbit_b));
                self.nodes.push(node);
                (host_key, None)
            }
            _ => {
                self.nodes.push(star_node(a_key, self.lettered("A"), None, primary.clone(), None));
                let mut b_key = None;
                if let Some((b, _, (a, e))) = companion {
                    let key = self.keys.fresh();
                    b_key = Some(key);
                    let el = orbit(&mut self.d, *a, *e);
                    self.nodes.push(star_node(key, self.lettered("B"), Some(a_key), b.clone(), Some(el)));
                }
                (a_key, b_key)
            }
        }
    }

    /// Planets form around each host as it was born, then live through what its star became:
    /// the primary (or the close pair), and a wide companion in its own stable zone.
    fn hosts(&mut self, stars: &Stars) -> Vec<Host> {
        let ph = self.ph;
        let disk = birth_disk(ph, stars.born_close);
        let host_now = if stars.close { stars.pair_now } else { stars.primary.mass_solar };
        let host_birth = if stars.born_close { stars.pair_birth } else { ph.primary_mass };
        let formed = planets::form(&mut self.d, &disk);
        let mut hosts = vec![Host { key: stars.host_key, mass: host_now, arch: planets::fate(&mut self.d, formed, &stars.primary, host_now, host_birth), prefix: self.sys_name.clone() }];
        if let (Some(key), Some((b, c, _))) = (stars.b_key, &stars.companion) {
            let mut db = Draw::new(self.seed.child(b"companion planets"));
            let formed = planets::form(&mut db, &companion_disk(ph, c));
            hosts.push(Host { key, mass: b.mass_solar, arch: planets::fate(&mut db, formed, b, b.mass_solar, c.initial_mass), prefix: format!("{} B", self.sys_name) });
        }
        hosts
    }

    /// Each host's planets and belts as nodes.
    fn planets(&mut self, hosts: &[Host]) -> Vec<Placed> {
        let age = self.ph.age_gyr;
        let mut planets = Vec::new();
        for (h, host) in hosts.iter().enumerate() {
            for (i, p) in host.arch.planets.iter().enumerate() {
                let key = self.keys.fresh();
                let nm = format!("{} {}", host.prefix, ROMAN.get(i).copied().unwrap_or("+"));
                let d = &mut self.d;
                let ext = planet(d, p, host.mass, age);
                let el = Elements { a_au: p.a_au, e: p.e, i_deg: d.range(0.0, 3.5), lan_deg: d.range(0.0, 360.0), argp_deg: d.range(0.0, 360.0), m0_deg: d.range(0.0, 360.0) };
                self.nodes.push(OrbitalNode { key, name: nm.clone(), parent: Some(host.key), node: NodeKind::Body(ext), elements: Some(el), precession: None });
                planets.push(Placed { key, name: nm, ext, a_au: p.a_au, host_mass: host.mass, host: h });
            }
            let belt_nodes = belts(&mut self.d, &mut self.keys, host.key, &host.prefix, &host.arch);
            self.nodes.extend(belt_nodes);
        }
        planets
    }

    /// Each planet's moons, kept only well inside its Hill sphere; a rocky world's tilt
    /// wanders unless a big moon steadies it.
    fn moons(&mut self, planets: &[Placed], hosts: &[Host]) {
        let age = self.ph.age_gyr;
        let mut spin_draw = Draw::new(self.seed.child(b"spin"));
        for p in planets {
            let (ext, hill) = (&p.ext, hill_km(p.a_au, p.ext.mass_kg, p.host_mass));
            let locked = p.a_au < tidal_lock_au(p.host_mass, age);
            let belt_ratio = hosts[p.host].arch.asteroid_belt.map(|b| p.a_au / b.0);
            let (moons, irregular) = moons::moons(&mut self.d, &mut self.keys, &moons::Host { key: p.key, name: &p.name, ext, hill_km: hill, locked, belt_ratio }, moons::BIG_MOON_CHANCE);
            self.nodes.extend(irregular);
            let moons: Vec<OrbitalNode> = moons.into_iter().filter(|m| m.elements.is_some_and(|e| e.a_au * AU_KM < MOON_HILL_SHARE * hill)).collect();
            if ext.class == BodyClass::Terrestrial && !locked {
                let steadied = moons.iter().any(|m| match (&m.node, m.elements) {
                    (NodeKind::Body(b), Some(e)) => spin::moon_steadies(b.mass_kg, e.a_au * AU_KM, p.host_mass * SOLAR_MASS_KG, p.a_au * AU_KM),
                    _ => false,
                });
                if !steadied {
                    set_body(&mut self.nodes, p.key, |b| b.obliquity_deg = spin::wandered_tilt(&mut spin_draw, b.obliquity_deg));
                }
            }
            self.nodes.extend(moons);
        }
    }
}

/// Whether stars stay bound: not if a supernova among them blew off over half the mass
/// (`birth` to `now`, M☉).
fn bound(stars: &[&Star], birth: f64, now: f64) -> bool {
    let exploded = |s: &Star| matches!(s.stage, StellarStage::NeutronStar | StellarStage::BlackHole);
    !(stars.iter().any(|s| exploded(s)) && birth - now > 0.5 * birth)
}

/// "a red dwarf (M3V, 0.31 M☉)", "a black hole (12.3 M☉)".
#[must_use]
pub fn describe_star(s: &Star) -> String {
    let what = match s.stage {
        StellarStage::MainSequence if s.temperature_k < 3_700.0 => "red dwarf",
        StellarStage::MainSequence if s.temperature_k > 10_000.0 => "blue star",
        stage => stage.label(),
    };
    match s.stage {
        StellarStage::NeutronStar | StellarStage::BlackHole => format!("a {what} ({:.1} M☉)", s.mass_solar),
        _ => format!("a {what} ({}, {:.2} M☉)", s.spectral_class, s.mass_solar),
    }
}

fn star_node(key: Key, name: String, parent: Option<Key>, star: Star, elements: Option<Elements>) -> OrbitalNode {
    OrbitalNode { key, name, parent, node: NodeKind::Star(star), elements, precession: None }
}

/// A host of planets: a star, or a close pair's barycentre.
struct Host {
    key: Key,
    /// Mass now, M☉.
    mass: f64,
    arch: Architecture,
    /// What its planets' names start with.
    prefix: String,
}

/// A planet given its node.
struct Placed {
    key: Key,
    name: String,
    ext: BodyExterior,
    a_au: f64,
    host_mass: f64,
    /// Index of its host.
    host: usize,
}

/// The Trojan swarms at a giant's L4 and L5, as one belt: dark, icy rock, the largest a
/// hundred to 250 km (Jupiter's Hektor, 225 km); about as many as a main belt for a gas giant,
/// up to ten times more for an ice giant's (Sheppard & Trujillo 2006). Past 50 km the sizes
/// steepen to D^−5.5, so a gas giant's swarm has a score over 100 km (Jupiter's: ~20).
pub(crate) fn trojans(d: &mut Draw, key: Key, host: Key, giant: &str, (inner_au, outer_au): Belt) -> OrbitalNode {
    let count = if inner_au > 10.0 { d.range(5.5, 7.0) } else { d.range(5.0, 6.0) };
    let pop = Population {
        inner_au,
        outer_au,
        count_estimate: 10f64.powf(count),
        size_law: PowerLaw::new(1.0, d.range(100.0, 250.0), 3.0).with_knee(50.0, 5.5),
        composition: Composition::from_weights(&[(Species::Silicate, 0.6), (Species::Ice, 0.4)]),
    };
    OrbitalNode { key, name: format!("{giant} Trojans"), parent: Some(host), node: NodeKind::Belt(pop), elements: None, precession: None }
}

fn orbit(d: &mut Draw, a_au: f64, e: f64) -> Elements {
    Elements { a_au, e, i_deg: d.range(0.0, 10.0), lan_deg: 0.0, argp_deg: d.range(0.0, 360.0), m0_deg: d.range(0.0, 360.0) }
}

/// The disk the planets formed in: around the primary inside a wide companion's reach, or
/// around a close pair outside its stars' orbits, and inside a triple's outer star.
fn birth_disk(ph: &Phenotype, close: bool) -> Disk {
    let m1 = ph.primary_mass;
    let reach = |c: &Companion, inner: f64| s_type_limit(c.initial_mass / (inner + c.initial_mass), c.e) * c.a_au;
    let outer_limit = ph.companions.get(1).map_or(f64::INFINITY, |c| reach(c, m1 + ph.companions[0].initial_mass));
    match ph.companions.first() {
        Some(c) if close => {
            let mu = c.initial_mass / (m1 + c.initial_mass);
            Disk {
                mass: m1 + c.initial_mass,
                luminosity: birth_luminosity(m1) + birth_luminosity(c.initial_mass),
                metallicity: ph.metallicity_dex,
                inner_au: p_type_limit(mu, c.e) * c.a_au,
                outer_au: outer_limit,
                survival: 1.0,
            }
        }
        Some(c) => Disk { mass: m1, luminosity: birth_luminosity(m1), metallicity: ph.metallicity_dex, inner_au: 0.0, outer_au: reach(c, m1).min(outer_limit), survival: binary_survival(c.a_au) },
        None => Disk { mass: m1, luminosity: birth_luminosity(m1), metallicity: ph.metallicity_dex, inner_au: 0.0, outer_au: f64::INFINITY, survival: 1.0 },
    }
}

/// The disk around a wide companion `c`: inside its own stable zone, the primary its perturber
/// (and inside a triple's outer star, from the pair's centre).
fn companion_disk(ph: &Phenotype, c: &Companion) -> Disk {
    let (m1, m2) = (ph.primary_mass, c.initial_mass);
    let outer = ph.companions.get(1).map_or(f64::INFINITY, |o| s_type_limit(o.initial_mass / (m1 + m2 + o.initial_mass), o.e) * o.a_au - c.a_au);
    Disk {
        mass: m2,
        luminosity: birth_luminosity(m2),
        metallicity: ph.metallicity_dex,
        inner_au: 0.0,
        outer_au: (s_type_limit(m1 / (m1 + m2), c.e) * c.a_au).min(outer.max(0.0)),
        survival: binary_survival(c.a_au),
    }
}

/// Orbits closer than this to a host of `mass` M☉ (AU) are tidally locked after `age_gyr`.
#[must_use]
pub fn tidal_lock_au(mass: f64, age_gyr: f64) -> f64 {
    0.35 * mass.cbrt() * (age_gyr.max(0.01) / 4.5).powf(1.0 / 6.0)
}

fn planet(d: &mut Draw, p: &planets::Formed, host_mass: f64, age: f64) -> BodyExterior {
    let period_h = orbital_period_days(p.a_au, host_mass * SOLAR_MASS_KG) * 24.0;
    let locked = p.a_au < tidal_lock_au(host_mass, age);
    let giant = matches!(p.class, BodyClass::GasGiant | BodyClass::IceGiant);
    let turn = if giant { d.range(9.0, 18.0) } else { d.range(14.0, 40.0) };
    let tilt = d.range(0.0, 35.0);
    let rotation_h = if locked { spin::locked_rotation_h(period_h, p.e) } else { turn };
    BodyExterior {
        class: p.class,
        mass_kg: p.mass_earth * EARTH_MASS_KG,
        radius_km: planet_radius_earth(p.class, p.mass_earth) * EARTH_RADIUS_KM,
        rotation_h,
        obliquity_deg: if locked { tilt / 35.0 } else { tilt },
    }
}

fn belts(d: &mut Draw, keys: &mut KeyAllocator, host: Key, sys_name: &str, arch: &Architecture) -> Vec<OrbitalNode> {
    let make = |keys: &mut KeyAllocator, name: String, (inner, outer): Belt, pop: Population| OrbitalNode {
        key: keys.fresh(),
        name,
        parent: Some(host),
        node: NodeKind::Belt(Population { inner_au: inner, outer_au: outer, ..pop }),
        elements: None,
        precession: None,
    };
    let mut out = Vec::new();
    if let Some(b) = arch.asteroid_belt {
        let pop = Population {
            inner_au: 0.0,
            outer_au: 0.0,
            count_estimate: 10f64.powf(d.range(5.5, 6.5)),
            size_law: PowerLaw { min_km: 1.0, max_km: d.range(400.0, 950.0), exponent: 3.5, knee: None },
            composition: Composition::from_weights(&[(Species::Silicate, 0.75), (Species::Iron, 0.15), (Species::Ice, 0.10)]),
        };
        out.push(make(keys, format!("{sys_name} Belt"), b, pop));
    }
    if let Some(b) = arch.outer_belt {
        let pop = Population {
            inner_au: 0.0,
            outer_au: 0.0,
            count_estimate: 10f64.powf(d.range(8.0, 9.0)),
            // Steepening past 100 km as the Kuiper belt does: ~10 over 1000 km per 10⁹.
            size_law: PowerLaw::new(1.0, d.range(1000.0, 2500.0), 3.0).with_knee(100.0, 5.0),
            composition: Composition::from_weights(&[(Species::Ice, 0.6), (Species::Silicate, 0.4)]),
        };
        out.push(make(keys, format!("{sys_name} Outer Belt"), b, pop));
    }
    out
}

/// How Earth-like a body is: liquid water at the surface above all, then a temperate climate
/// (or at least open water: [`habitability`]), then plates and air, then starlight and mass
/// near Earth's. `None` for bodies without a solid surface.
#[must_use]
pub fn earthlike_score(ctx: &BodyContext) -> Option<f64> {
    let i = &ctx.interior;
    if !i.has_solid_surface() {
        return None;
    }
    let s = (ctx.irradiance.flux_w_m2 / 1361.0).max(1e-9);
    let m = ctx.exterior.mass_kg / EARTH_MASS_KG;
    let mut score = -s.ln().abs() - 0.5 * m.ln().abs();
    if i.has_surface_liquid_water() {
        score += 5.0;
    }
    score += match habitability(ctx) {
        Habitability::Temperate => 3.0,
        Habitability::Habitable => 1.5,
        Habitability::None => 0.0,
    };
    if i.regime == TectonicRegime::Plates {
        score += 1.0;
    }
    if i.regime == TectonicRegime::IceShell {
        score += 0.5;
    }
    if i.has_atmosphere() {
        score += 1.0;
    }
    Some(score)
}

/// The most Earth-like round body; else a belt's largest member; else `None`.
fn focus(system: &SolarSystem) -> Option<Key> {
    let best = system
        .nodes
        .iter()
        .filter(|n| matches!(n.node, NodeKind::Body(b) if b.class == BodyClass::Terrestrial))
        .filter_map(|n| body_context(system, n.key).and_then(|c| earthlike_score(&c)).map(|s| (n.key, s)))
        .max_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((key, _)) = best {
        return Some(key);
    }
    // A belt round a star, not a giant's irregular moons.
    let round_a_star = |b: &OrbitalNode| b.parent.and_then(|p| system.node(p)).is_some_and(|p| !matches!(p.node, NodeKind::Body(_)));
    system.nodes.iter().filter(|n| matches!(n.node, NodeKind::Belt(_)) && round_a_star(n)).find_map(|b| belt_member(system, b.key, 0)).map(|c| c.key)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_bodies::context::any_body;
    use geoforge_body::derived::flux_w_m2;

    #[test]
    #[cfg_attr(any(), bloomery("COSMOS-SYSTEMS-SYSTEMS-003"))]
    #[cfg_attr(any(), bloomery("COSMOS-SYSTEMS-SYSTEMS-004"))]
    fn deterministic_and_complete() {
        let g = Galaxy::milky_way();
        let mut barren = 0;
        for s in 0..300u64 {
            let a = galactic_system(Seed(s), &g);
            assert_eq!(a, galactic_system(Seed(s), &g));
            match a {
                Ok(made) => {
                    assert!(any_body(&made.system, made.focus).is_some(), "seed {s}: focus has a context");
                    for n in &made.system.nodes {
                        if let NodeKind::Body(_) = n.node {
                            let c = body_context(&made.system, n.key).unwrap_or_else(|| panic!("seed {s}: {}", n.name));
                            assert!(c.irradiance.flux_w_m2.is_finite() && c.irradiance.year_days.is_finite());
                        }
                    }
                }
                Err(_) => barren += 1,
            }
        }
        assert!(barren < 150, "most systems have something solid: {barren} of 300 barren");
    }

    /// An Alpha Centauri: each star's planets get the other star's light as well, at the pair's
    /// separation (1.5 L☉ at 23.4 AU, e 0.52, gives B's ~1/300 of what Earth gets).
    #[test]
    #[cfg_attr(any(), bloomery("COSMOS-SYSTEMS-PLANETS-008"))]
    fn a_companion_lights_the_other_stars_planets() {
        let g = Galaxy::milky_way();
        let mut checked = 0;
        for s in 0..40u64 {
            let mut ph = geoforge_starfield::population::draw(&g, Seed(s));
            (ph.primary_mass, ph.age_gyr, ph.metallicity_dex) = (1.1, 5.0, 0.2);
            ph.companions = vec![Companion { initial_mass: 0.9, a_au: 23.4, e: 0.52 }];
            let Ok(made) = build(Seed(s), &ph) else { continue };
            let stars: Vec<&OrbitalNode> = made.system.nodes.iter().filter(|n| matches!(n.node, NodeKind::Star(_))).collect();
            let [a, b] = stars[..] else { panic!("seed {s}: two stars") };
            let lum = |n: &OrbitalNode| if let NodeKind::Star(st) = &n.node { st.luminosity_solar } else { 0.0 };
            let sep = b.elements.expect("B orbits A");
            let extra = |other: &OrbitalNode| flux_w_m2(lum(other), sep.a_au) / (1.0 - sep.e * sep.e).sqrt();
            for n in made.system.nodes.iter().filter(|n| matches!(n.node, NodeKind::Body(_)) && (n.parent == Some(a.key) || n.parent == Some(b.key))) {
                let (own, other) = if n.parent == Some(a.key) { (a, b) } else { (b, a) };
                let c = body_context(&made.system, n.key).unwrap();
                let bare = flux_w_m2(lum(own), n.elements.unwrap().a_au);
                assert!((c.irradiance.flux_w_m2 - bare - extra(other)).abs() < 1e-6 * c.irradiance.flux_w_m2, "seed {s} {}: {} vs {bare}", n.name, c.irradiance.flux_w_m2);
                checked += 1;
            }
        }
        assert!(checked > 0, "some planets around either star");
        assert!((flux_w_m2(1.52, 23.4) / (1.0 - 0.52f64.powi(2)).sqrt() / 1361.0 - 1.0 / 300.0).abs() < 1.0 / 1000.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("COSMOS-SYSTEMS-DYNAMICS-008"))]
    fn red_dwarf_worlds_are_locked() {
        let g = Galaxy::milky_way();
        let mut checked = 0;
        for s in 0..400u64 {
            let Ok(made) = galactic_system(Seed(s), &g) else { continue };
            let ctx = any_body(&made.system, made.focus).unwrap();
            let host = made.system.nodes.iter().find_map(|n| if let NodeKind::Star(st) = &n.node { Some(st.clone()) } else { None }).unwrap();
            // Locking takes time: worlds of young systems may still turn.
            let old = made.system.root.epoch.system_age_gyr > 1.0;
            if old
                && host.stage.is_main_sequence()
                && host.mass_solar < 0.4
                && ctx.interior.has_surface_liquid_water()
                && made.system.nodes.iter().filter(|n| matches!(n.node, NodeKind::Star(_))).count() == 1
            {
                let period_h = orbital_period_days(ctx.orbit.a_au, host.mass_solar * SOLAR_MASS_KG) * 24.0;
                assert!((ctx.exterior.rotation_h / period_h - 1.0).abs() < 0.34, "seed {s}: day {} h, year {period_h} h", ctx.exterior.rotation_h);
                checked += 1;
            }
        }
        assert!(checked > 0, "some red dwarf has a wet world");
    }
}
