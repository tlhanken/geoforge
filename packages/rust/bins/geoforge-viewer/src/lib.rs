//! The viewer: a universe directory seen at any level, generated as it is looked at.
//!
//! [`Viewer`] answers by address: the scene there ([`scene`]: the universe's galaxies, a
//! galaxy's shape and the systems made in it, the stars around one, a system's orbits, a
//! body's maps), the maps of a body as images (true colour for every body; every layer and
//! view of one generated here), a search over what is made or near it ([`search`]), and
//! making a body or generating its layers. [`server`] puts it behind a local web server for
//! the page in `web/` (three.js draws it); everything the page shows is worked out here.

pub mod cache;
pub mod here;
pub mod nebulae;
pub mod paint;
pub mod scene;
pub mod search;
pub mod server;

use geoforge_bodies::worlds::{Habitability, habitability};
use geoforge_body::SolarSystem;
use geoforge_body::exotics::Exotics;
use geoforge_core::address::{Address, GalaxyRef, Level, StarRef};
use geoforge_core::key::Key;
use geoforge_http::held::{changing, held, read};
use geoforge_starfield::Starfield;
use geoforge_store::{UniverseDir, World};
use geoforge_universe::resolve::{self, GalaxyAt};
use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, Mutex, RwLock};

/// Why the viewer cannot answer.
#[derive(Debug)]
pub struct ViewError(pub String);

impl std::fmt::Display for ViewError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ViewError {}

macro_rules! from_error {
    ($($t:ty),+) => {$(
        impl From<$t> for ViewError {
            fn from(e: $t) -> Self {
                Self(e.to_string())
            }
        }
    )+};
}
from_error!(geoforge_store::StoreError, geoforge_ephemeris::Error, geoforge_pipeline::PipelineError, geoforge_core::Error, resolve::Unresolved, image::ImageError, String);

pub type Result<T> = std::result::Result<T, ViewError>;

/// A galaxy and its stars (with the universe's edits), worked out once.
pub struct Galaxy {
    pub at: GalaxyAt,
    pub field: Starfield,
    /// Its shape as drawn stars, old and young, once asked for ([`scene`]).
    pub cloud: std::sync::OnceLock<(Vec<f32>, Vec<f32>)>,
    /// The nebulae round its home star, once asked for ([`nebulae`]).
    pub nebulae: std::sync::OnceLock<Vec<geoforge_deep_sky::nebulae::Nebula>>,
}

/// A system as the viewer shows it: its tree, and its most Earth-like body if it has a solid
/// one (a lone black hole's system has none).
#[derive(Debug, Clone)]
pub struct Sys {
    pub system: SolarSystem,
    pub focus: Option<Key>,
}

/// The most worlds lined up to be generated.
const MOST_JOBS: usize = 8;

/// A universe directory being viewed.
pub struct Viewer {
    universe: RwLock<UniverseDir>,
    galaxies: Mutex<HashMap<Address, Arc<Galaxy>>>,
    /// Generation of bodies' layers under way or done: what it says now.
    pub jobs: Mutex<HashMap<Address, String>>,
    /// Held while a world is generated: one at a time, the rest waiting their turn.
    at_work: Mutex<()>,
    /// The names search looks among, gathered on first need ([`search`]).
    index: Mutex<Option<Vec<search::Hit>>>,
    /// How habitable each system's most Earth-like body is, once worked out.
    habitable: Mutex<HashMap<Address, Habitability>>,
    /// The fictional materials in each system, once worked out, for the list as it was then.
    exotic: Mutex<(Exotics, HashMap<Address, Vec<String>>)>,
    /// Made worlds loaded and maps drawn ([`cache`]).
    kept: Mutex<cache::Kept>,
}

impl Viewer {
    /// # Errors
    /// If `dir` holds no universe.
    pub fn open(dir: &Path) -> Result<Self> {
        Ok(Self {
            universe: RwLock::new(UniverseDir::open(dir)?),
            galaxies: Mutex::new(HashMap::new()),
            jobs: Mutex::new(HashMap::new()),
            at_work: Mutex::new(()),
            index: Mutex::new(None),
            habitable: Mutex::new(HashMap::new()),
            exotic: Mutex::new((Exotics::default(), HashMap::new())),
            kept: Mutex::new(cache::Kept::default()),
        })
    }

    /// The universe (an address at its level) and the focus body, if any.
    #[must_use]
    pub fn start(&self) -> (Address, Option<Address>) {
        let u = read(&self.universe);
        (u.doc.universe, u.doc.focus)
    }

    /// `text` as an address of this universe (its universe part may be left out).
    ///
    /// # Errors
    /// If it is no address, or one of another universe.
    pub fn parse(&self, text: &str) -> Result<Address> {
        let universe = self.start().0;
        let a = text.parse::<Address>().or_else(|e| format!("{universe}/{}", text.trim_start_matches('/')).parse::<Address>().map_err(|_| e))?;
        if a.universe != universe.universe {
            return Err(ViewError(format!("{a} is not in this universe ({universe})")));
        }
        Ok(a)
    }

    /// The galaxy at `address` with its stars, as the universe keeps them.
    ///
    /// # Errors
    /// If the address names no galaxy.
    pub fn galaxy(&self, address: &Address) -> Result<Arc<Galaxy>> {
        let key = address.up_to(Level::Galaxy);
        if let Some(g) = held(&self.galaxies).get(&key) {
            return Ok(Arc::clone(g));
        }
        let u = read(&self.universe);
        let mut at = resolve::galaxy(&key)?;
        if let Some(model) = u.galaxy_model(&key)? {
            at.model = model;
        }
        let field = at.starfield(u.star_edits(&key)?);
        drop(u);
        let g = Arc::new(Galaxy { at, field, cloud: std::sync::OnceLock::new(), nebulae: std::sync::OnceLock::new() });
        held(&self.galaxies).insert(key, Arc::clone(&g));
        Ok(g)
    }

    /// The world made for body `address`, if any.
    ///
    /// # Errors
    /// On unreadable manifests.
    pub fn world(&self, address: &Address) -> Result<Option<World>> {
        Ok(read(&self.universe).world(address)?)
    }

    /// Every body made in the universe.
    ///
    /// # Errors
    /// On unreadable directories.
    pub fn worlds(&self) -> Result<Vec<World>> {
        Ok(read(&self.universe).worlds()?)
    }

    /// Make the world of body `address` (completed to a body by the default rule), at a
    /// grid of `width` cells round, and make it the universe's focus.
    ///
    /// # Errors
    /// If the address names nothing or the world cannot be written.
    pub fn make(&self, address: &Address, width: u32) -> Result<World> {
        let mut u = changing(&self.universe);
        let w = geoforge_pipeline::create_at(&mut u, address, None, geoforge_core::grid::GridSpec::Equirect { width, height: width / 2 })?;
        *held(&self.index) = None;
        Ok(w)
    }

    /// Line `address` up to be generated: whether it was not lined up or under way already.
    ///
    /// # Errors
    /// If too many are waiting.
    pub fn queue(&self, address: &Address) -> Result<bool> {
        let mut jobs = held(&self.jobs);
        let under_way = |s: &String| s != "done" && !s.starts_with("failed");
        if jobs.get(address).is_some_and(under_way) {
            return Ok(false);
        }
        if jobs.values().filter(|s| under_way(s)).count() >= MOST_JOBS {
            return Err(ViewError(format!("{MOST_JOBS} worlds are waiting to be generated already: try again when one is done")));
        }
        jobs.insert(*address, "queued".into());
        Ok(true)
    }

    /// Generate every layer of the world of body `address` (made first if need be), noting
    /// progress in [`Self::jobs`].
    ///
    /// # Errors
    /// If the body cannot be made or a layer fails.
    pub fn generate(&self, address: &Address, width: u32) -> Result<()> {
        struct PanicGuard<'a> {
            jobs: &'a Mutex<HashMap<Address, String>>,
            address: Address,
            done: bool,
        }
        impl Drop for PanicGuard<'_> {
            fn drop(&mut self) {
                if !self.done {
                    held(self.jobs).insert(self.address, "failed: internal panic".into());
                }
            }
        }
        let note = |s: String| {
            held(&self.jobs).insert(*address, s);
        };
        let _turn = held(&self.at_work);
        let mut guard = PanicGuard { jobs: &self.jobs, address: *address, done: false };
        note("starting".into());
        let made = self.world(address).and_then(|w| w.map_or_else(|| self.make(address, width), Ok));
        // The heights first, stored so they can be looked at while the rest is made.
        let steps = [Some(geoforge_core::product::LayerId::Elevation), None];
        let r = made.and_then(|mut w| {
            steps.into_iter().try_for_each(|until| {
                let opts = geoforge_pipeline::GenerateOptions { until, ..Default::default() };
                geoforge_pipeline::generate(&mut w, &opts, |r| note(format!("{} done", r.layer.name())))?;
                Ok(())
            })
        });
        note(match &r {
            Ok(_) => "done".into(),
            Err(e) => format!("failed: {e}"),
        });
        guard.done = true;
        r
    }

    /// The system at `address`: as stored, if a body of it is made; else generated from its
    /// star, with the universe's edits.
    ///
    /// # Errors
    /// If the address stops above a system or names nothing.
    pub fn system(&self, address: &Address) -> Result<Sys> {
        system_in(address, &self.worlds()?, || self.galaxy(address))
    }

    /// What parallel work over `systems` reads: the worlds made and the systems' galaxies,
    /// gathered first, so the work itself takes no lock (a body being made holds the universe
    /// while its own parallel work runs).
    fn gathered(&self, systems: &[Address]) -> (Vec<World>, HashMap<Address, Arc<Galaxy>>) {
        let galaxies = systems.iter().map(|a| a.up_to(Level::Galaxy)).collect::<std::collections::HashSet<_>>();
        (self.worlds().unwrap_or_default(), galaxies.into_iter().filter_map(|g| self.galaxy(&g).ok().map(|x| (g, x))).collect())
    }

    /// How habitable the most Earth-like body of each system is ([`habitability`]), the
    /// systems generated in parallel the first time they are asked about; a system that cannot
    /// be generated counts as having none.
    pub fn habitability(&self, systems: &[Address]) -> Vec<Habitability> {
        use rayon::prelude::*;
        let missing: Vec<Address> = {
            let known = held(&self.habitable);
            systems.iter().map(|a| a.up_to(Level::System)).filter(|a| !known.contains_key(a)).collect()
        };
        let (made, galaxies) = self.gathered(&missing);
        let found: Vec<(Address, Habitability)> = missing
            .par_iter()
            .map(|a| {
                let sys = system_in(a, &made, || galaxies.get(&a.up_to(Level::Galaxy)).cloned().ok_or_else(|| ViewError(format!("no galaxy for {a}"))));
                let h = sys.ok().and_then(|g| scene::body_of(&a.body(g.focus?), &g.system).ok()).map_or(Habitability::None, |b| habitability(&b));
                (*a, h)
            })
            .collect();
        let mut known = held(&self.habitable);
        known.extend(found);
        systems.iter().map(|a| known.get(&a.up_to(Level::System)).copied().unwrap_or(Habitability::None)).collect()
    }

    /// The universe's fictional materials, read afresh so edits show at once.
    ///
    /// # Errors
    /// If `exotics.toml` is unreadable or fails its checks.
    pub fn exotics(&self) -> Result<Exotics> {
        Ok(read(&self.universe).exotics()?)
    }

    /// The fictional materials of each of `systems` ([`geoforge_universe::exotics::names_in`]),
    /// worked out in parallel the first time they are asked about while the list is the same;
    /// none if the list is unreadable.
    pub fn exotics_in(&self, systems: &[Address]) -> Vec<Vec<String>> {
        use rayon::prelude::*;
        let list = self.exotics().unwrap_or_default();
        if list.is_empty() {
            return vec![Vec::new(); systems.len()];
        }
        let missing: Vec<Address> = {
            let mut known = held(&self.exotic);
            if known.0 != list {
                *known = (list.clone(), HashMap::new());
            }
            systems.iter().map(|a| a.up_to(Level::System)).filter(|a| !known.1.contains_key(a)).collect()
        };
        let (made, galaxies) = self.gathered(&missing);
        let found: Vec<(Address, Vec<String>)> = missing
            .par_iter()
            .map(|a| {
                let sys = system_in(a, &made, || galaxies.get(&a.up_to(Level::Galaxy)).cloned().ok_or_else(|| ViewError(format!("no galaxy for {a}"))));
                (*a, sys.map(|g| geoforge_universe::exotics::names_in(&list, &g.system)).unwrap_or_default())
            })
            .collect();
        let mut known = held(&self.exotic);
        if known.0 == list {
            known.1.extend(found);
        }
        systems.iter().map(|a| known.1.get(&a.up_to(Level::System)).cloned().unwrap_or_default()).collect()
    }

    /// Work out ahead what is slow the first time and likely asked for first: the home
    /// galaxy's view and nebulae, the stars around the focus and their habitability, and the
    /// focus world's layers with the derived maps read at its places, and its sky.
    pub fn warm(&self) {
        let home = self.home();
        let _ = self.scene(&home, false);
        let (_, focus) = self.start();
        // A sky takes longest, and is a click away.
        if let Some(l) = focus.and_then(|f| self.loaded(&f).ok().flatten()) {
            let _ = l.sky();
            for v in here::READ_AT_PLACES {
                let _ = l.view(v);
            }
        }
        let _ = self.nebulae(&home);
        if let Some(focus) = focus {
            let _ = self.sky_glow(&focus);
            if let Ok(scene::Scene::Stars(st)) = self.scene(&focus, true) {
                let around: Vec<Address> = st.stars.iter().filter_map(|s| s.address.parse().ok()).collect();
                let _ = self.habitability(&around);
            }
        }
    }

    /// The universe's default galaxy, or the focus body's.
    #[must_use]
    pub fn home(&self) -> Address {
        let (universe, focus) = self.start();
        focus.map_or_else(
            || match universe.universe {
                geoforge_core::galactic::UniverseSite::Real => universe.galaxy(GalaxyRef::MilkyWay),
                geoforge_core::galactic::UniverseSite::Seeded(s) => universe.galaxy(GalaxyRef::Generated(geoforge_universe::Universe::new(s).home(&geoforge_galaxy::Galaxy::milky_way()).id)),
            },
            |f| f.up_to(Level::Galaxy),
        )
    }

    /// The star a galaxy view centres on: the focus body's, else the default star's.
    #[must_use]
    pub fn home_star(&self, galaxy: &Address) -> Option<Address> {
        let (_, focus) = self.start();
        focus
            .filter(|f| f.up_to(Level::Galaxy) == galaxy.up_to(Level::Galaxy))
            .map(|f| f.up_to(Level::System))
            .or_else(|| resolve::complete(&galaxy.up_to(Level::Galaxy)).ok().map(|a| a.up_to(Level::System)))
    }
}

/// The system at `address` among the `made` worlds: as stored, if a body of it is made; else
/// generated from its star in the galaxy `galaxy` gives. Takes no lock.
fn system_in(address: &Address, made: &[World], galaxy: impl FnOnce() -> Result<Arc<Galaxy>>) -> Result<Sys> {
    let sys = address.up_to(Level::System);
    if let Some(w) = made.iter().find(|w| w.manifest.address.map(|a| a.up_to(Level::System)) == Some(sys))
        && let Some(system) = w.load_system()?
    {
        return Ok(Sys { focus: Some(w.manifest.focus), system });
    }
    let g = galaxy()?;
    let (system, focus) = resolve::system_or_barren(address, &g.field)?;
    Ok(Sys { system, focus })
}

/// The star of a system address, if it is one of the galaxy's generated or added stars.
#[must_use]
pub fn star_id(address: &Address) -> Option<geoforge_core::galactic::StarId> {
    match address.star {
        Some(StarRef::Star(id)) => Some(id),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scene::Scene;
    use geoforge_core::seed::Seed;

    /// Every level of universe 7 around its default body: the scenes, a map, the way down,
    /// search, and an address given without its universe.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-001"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-002"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-003"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-001"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-002"))]
    fn a_universe_seen_level_by_level() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        let v = Viewer::open(&dir).unwrap();
        assert_eq!(v.home(), body.up_to(Level::Galaxy));

        let Scene::Universe(un) = v.scene(&body.up_to(Level::Universe), false).unwrap() else { panic!("universe") };
        assert!(un.galaxies.iter().any(|g| g.home) && un.galaxies.len() > 10, "{} galaxies", un.galaxies.len());
        let Scene::Galaxy(g) = v.scene(&body.up_to(Level::Galaxy), false).unwrap() else { panic!("galaxy") };
        assert!(g.cloud.len() == 6 * 20_000 && !g.young.is_empty());
        assert!(g.systems.iter().any(|s| s.made && s.address == body.up_to(Level::System).to_string()));
        let Scene::Stars(st) = v.scene(&body, true).unwrap() else { panic!("stars") };
        assert_eq!(st.stars.iter().filter(|s| s.centre).count(), 1);
        // The default body is temperate, and its star is flagged among its neighbours'.
        let around: Vec<Address> = st.stars.iter().map(|s| s.address.parse().unwrap()).collect();
        let flags = v.habitability(&around);
        let centre = st.stars.iter().position(|s| s.centre).unwrap();
        assert_eq!(flags[centre], Habitability::Temperate);
        assert_eq!(flags, v.habitability(&around), "cached the same");
        let Scene::System(sys) = v.scene(&body.up_to(Level::System), false).unwrap() else { panic!("system") };
        assert!(sys.bodies.iter().any(|b| b.made && b.focus && b.orbit_au.len() == 96));
        let Scene::Body(b) = v.scene(&body, false).unwrap() else { panic!("body") };
        assert!(b.made && b.layers == ["appearance"], "{:?}", b.layers);

        let png = v.drawn(&body, "appearance", 128).unwrap().png.clone();
        let img = image::load_from_memory(&png).unwrap();
        assert_eq!((img.width(), img.height()), (128, 64));
        assert!(v.drawn(&body, "koppen", 128).is_err(), "not generated yet");
        let other = sys.bodies.iter().find(|x| !x.made).unwrap();
        assert!(v.drawn(&other.address.parse().unwrap(), "appearance", 64).is_ok(), "any body has a face");
        // A belt's members tell what they are made of; the belt its mix.
        let generated = v.system(&body.up_to(Level::System)).unwrap().system;
        let belt = generated.nodes.iter().find(|n| matches!(n.node, geoforge_body::NodeKind::Belt(_)) && geoforge_bodies::context::belt_member(&generated, n.key, 0).is_some()).unwrap();
        let member = body.up_to(Level::System).body(geoforge_core::key::Key((belt.key.0 << 32) | 20));
        let Scene::Body(m) = v.scene(&member, false).unwrap() else { panic!("member") };
        let fact = |k: &str| m.facts.iter().find(|f| f[0] == k).map(|f| f[1].clone());
        assert!(fact("Type").is_some() && fact("Makeup").is_some_and(|x| x.contains('%')) && fact("Density").is_some(), "{:?}", m.facts);
        assert!(sys.belts.iter().any(|b| b.name == belt.name && b.mix.is_some()));

        let crumbs = v.crumbs(&body).unwrap();
        assert_eq!(crumbs.len(), 5);
        assert_eq!(crumbs[4].name, w.manifest.focus_name);
        let hits = v.search(&w.manifest.focus_name).unwrap();
        assert_eq!(hits[0].address, body.to_string());
        let short = body.to_string().split_once('/').unwrap().1.to_string();
        assert_eq!(v.parse(&short).unwrap(), body);
        assert!(v.parse("8").is_err(), "another universe");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(test)]
pub(crate) mod testing {
    use super::*;
    use geoforge_core::seed::Seed;

    /// Universe 7's default body made and generated once on a 64-cell grid, copied per test.
    pub fn generated(name: &str) -> (std::path::PathBuf, Viewer, Address) {
        use std::sync::OnceLock;
        static BASE: OnceLock<(std::path::PathBuf, Address)> = OnceLock::new();
        let (base_dir, body) = BASE.get_or_init(|| {
            let dir = std::env::temp_dir().join(format!("geoforge-viewer-base-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
            let mut w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
            geoforge_pipeline::generate(&mut w, &geoforge_pipeline::GenerateOptions::default(), |_| {}).unwrap();
            (dir, w.manifest.address.unwrap())
        });
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        copy_dir(base_dir, &dir);
        (dir.clone(), Viewer::open(&dir).unwrap(), *body)
    }

    fn copy_dir(from: &std::path::Path, to: &std::path::Path) {
        std::fs::create_dir_all(to).unwrap();
        for entry in std::fs::read_dir(from).unwrap() {
            let entry = entry.unwrap();
            let dst = to.join(entry.file_name());
            if entry.file_type().unwrap().is_dir() {
                copy_dir(&entry.path(), &dst);
            } else {
                std::fs::copy(entry.path(), dst).unwrap();
            }
        }
    }
}

#[cfg(test)]
mod warm {
    use super::*;
    use geoforge_core::seed::Seed;

    /// Warmed, the viewer has the home galaxy's view and nebulae, the habitability of the
    /// stars around the focus and the focus world's layers in hand.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-010"))]
    fn warm_start_works_out_ahead() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-warm-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        let v = Viewer::open(&dir).unwrap();
        v.warm();
        let g = v.galaxy(&v.home()).unwrap();
        assert!(g.cloud.get().is_some() && g.nebulae.get().is_some());
        assert!(v.habitable.lock().unwrap().len() > 100, "the stars around the focus");
        let loaded = v.loaded(&body).unwrap().unwrap();
        assert!(Arc::ptr_eq(&loaded, &v.loaded(&body).unwrap().unwrap()), "kept from the start");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(test)]
mod every_kind {
    use super::*;
    use crate::scene::Scene;
    use geoforge_body::StellarStage;
    use geoforge_core::seed::Seed;

    /// Around universe 7's default star every kind of star is there to see, in about the
    /// numbers near the Sun (a brown dwarf to four stars; white dwarfs a few per cent;
    /// neutron stars and black holes about one in a thousand), and each one's system opens,
    /// a lone remnant's too, with its spin or horizon told.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-004"))]
    fn every_kind_of_star_opens() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-kinds-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        let v = Viewer::open(&dir).unwrap();
        let g = v.galaxy(&body).unwrap();
        let Some(StarRef::Star(id)) = body.star else { panic!("a generated star") };
        let all = g.field.near(g.field.star(&id).unwrap().position_pc, 40.0, f64::INFINITY);
        let share = |stage: StellarStage| all.iter().filter(|s| s.star.stage == stage).count() as f64 / all.len() as f64;
        assert!((0.15..0.25).contains(&share(StellarStage::BrownDwarf)), "brown dwarfs {}", share(StellarStage::BrownDwarf));
        assert!((0.01..0.06).contains(&share(StellarStage::WhiteDwarf)), "white dwarfs {}", share(StellarStage::WhiteDwarf));
        assert!((2e-4..5e-3).contains(&share(StellarStage::NeutronStar)) && (1e-4..3e-3).contains(&share(StellarStage::BlackHole)));
        for stage in [StellarStage::BrownDwarf, StellarStage::WhiteDwarf, StellarStage::NeutronStar, StellarStage::BlackHole] {
            let s = all.iter().find(|s| s.star.stage == stage && s.kind.companion_mass.is_none()).unwrap();
            let a = body.up_to(Level::Galaxy).star(StarRef::Star(s.id));
            let Scene::System(sys) = v.scene(&a, false).unwrap() else { panic!("{stage:?}: a system") };
            assert!(serde_json::to_string(&sys).is_ok());
            let star = &sys.stars[0];
            match stage {
                StellarStage::NeutronStar => assert!(star.kind == "neutron_star" && star.notes.iter().any(|n| n.contains("every")), "{:?}", star.notes),
                StellarStage::BlackHole => assert!(star.kind == "black_hole" && star.notes.iter().any(|n| n.contains("horizon")), "{:?}", star.notes),
                StellarStage::BrownDwarf => assert_eq!(star.kind, "brown_dwarf"),
                _ => assert_eq!(star.kind, "white_dwarf"),
            }
        }
        // The star view shows them all, dark ones without a magnitude.
        let Scene::Stars(st) = v.scene(&body, true).unwrap() else { panic!("stars") };
        for k in ["brown_dwarf", "white_dwarf"] {
            assert!(st.stars.iter().any(|s| s.kind == k), "{k} in 15 pc");
        }
        assert!(st.stars.iter().filter(|s| matches!(s.kind, "neutron_star" | "black_hole")).all(|s| s.absolute_v.is_none()));
        assert!(serde_json::to_string(&st).is_ok());
    }
}

#[cfg(test)]
mod fictional {
    use super::*;
    use crate::scene::Scene;
    use geoforge_core::seed::Seed;

    /// A universe's fictional materials show where they are: deposits pinned on a world and
    /// told in its facts, finds listed in its system, flags on the stars around, search
    /// finding the systems; a faulty list is reported, not fatal.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-006"))]
    fn fictional_materials_show_where_they_are() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-exotics-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        std::fs::write(dir.join("exotics.toml"), "[[material]]\nname = \"Aurorite\"\nnote = \"a glowing crystal\"\ncolour = \"#ff40a0\"\n[[material.found]]\nin = \"world\"\nchance = 1.0\n").unwrap();
        let v = Viewer::open(&dir).unwrap();
        let Scene::Body(b) = v.scene(&body, false).unwrap() else { panic!("body") };
        assert!(b.facts.iter().any(|f| f[0] == "Aurorite (fictional)" && f[1].contains("glowing")), "{:?}", b.facts);
        assert!(!b.deposits.is_empty() && b.deposits.iter().all(|d| d.colour == [0xff, 0x40, 0xa0]));
        let Scene::System(sys) = v.scene(&body.up_to(Level::System), false).unwrap() else { panic!("system") };
        assert!(sys.exotics.iter().any(|f| f.material == "Aurorite" && f.address.as_deref() == Some(body.to_string().as_str())));
        let Scene::Stars(st) = v.scene(&body, true).unwrap() else { panic!("stars") };
        let around: Vec<Address> = st.stars.iter().take(40).filter_map(|s| s.address.parse().ok()).collect();
        let found = v.exotics_in(&around);
        assert!(found.iter().filter(|m| !m.is_empty()).count() >= 10, "most systems have a world");
        let hits = v.search("auror").unwrap();
        assert!(hits.iter().any(|h| h.note.contains("Aurorite") && h.address == body.up_to(Level::System).to_string()));
        std::fs::write(dir.join("exotics.toml"), "[[material]]\nname = \"\"\n").unwrap();
        assert!(v.exotics().is_err() && v.exotics_in(&around).iter().all(Vec::is_empty));
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(test)]
mod nebulae_seen {
    use super::*;
    use geoforge_core::seed::Seed;

    /// Round universe 7's home star: nebulae of several kinds in its galaxy's view, the
    /// nearest round its system within the reach, nearest first, each leading to a star (dark
    /// clouds aside); search finds one by name; a fictional material in emission nebulae shows
    /// in their facts.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SCENES-005"))]
    fn nebulae_round_home() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-nebulae-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        std::fs::write(dir.join("exotics.toml"), "[[material]]\nname = \"Glimmer\"\n[[material.found]]\nin = \"nebula\"\nkinds = [\"emission\"]\nchance = 1.0\n").unwrap();
        let v = Viewer::open(&dir).unwrap();
        let wide = v.nebulae(&body.up_to(Level::Galaxy)).unwrap();
        let kinds: std::collections::BTreeSet<&str> = wide.iter().map(|n| n.kind).collect();
        assert!(kinds.len() >= 4 && wide.len() > 50, "{kinds:?}, {}", wide.len());
        assert!(wide.iter().all(|n| (n.kind == "dark") == n.star.is_none() && n.distance_pc <= nebulae::GALAXY_REACH_PC));
        assert!(wide.iter().filter(|n| n.kind == "emission").all(|n| n.materials == ["Glimmer"] && n.facts.iter().any(|f| f[0] == "Glimmer (fictional)")));
        let near = v.nebulae(&body.up_to(Level::System)).unwrap();
        assert!(near.windows(2).all(|p| p[0].distance_pc <= p[1].distance_pc) && near.iter().all(|n| n.distance_pc <= nebulae::STARS_REACH_PC));
        // Its centre and globular clusters; active nuclei among the universe's galaxies.
        let crate::scene::Scene::Galaxy(gs) = v.scene(&body.up_to(Level::Galaxy), false).unwrap() else { panic!("galaxy") };
        assert!(gs.centre.starts_with("black hole of") && gs.globulars.len() > 20, "{} with {} globulars", gs.centre, gs.globulars.len());
        let crate::scene::Scene::Universe(un) = v.scene(&body.up_to(Level::Universe), false).unwrap() else { panic!("universe") };
        assert!(un.galaxies.iter().any(|g| g.active.is_some()) && un.galaxies.iter().filter(|g| g.active.is_some()).count() < un.galaxies.len() / 2);
        let first = wide.iter().find(|n| n.star.is_some()).unwrap();
        let hits = v.search(&first.name.to_lowercase()).unwrap();
        assert!(hits.iter().any(|h| h.kind == "nebula" && Some(&h.address) == first.star.as_ref()));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
