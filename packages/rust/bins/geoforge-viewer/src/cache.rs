//! What the viewer keeps between requests: made worlds' stored layers, loaded once and kept
//! while they stay the same, and their maps as served.
//!
//! A world's stamp names its stored layers as they are ([`geoforge_store::World::stamp`]), so
//! anything worked out from them is kept under it and a generated or edited world is loaded
//! afresh ([`Loaded`]). Maps are drawn no wider than the world
//! (a browser magnifies as well as a resampler would) and kept, by body, map, width and
//! stamp, until the cache's bytes run over.

use crate::{Result, ViewError, Viewer};
use geoforge_core::address::Address;
use geoforge_ephemeris::date::On;
use geoforge_http::held::held;
use geoforge_http::shelf::Shelf;
pub use geoforge_pipeline::loaded::Loaded;
use geoforge_render::Legend;
use geoforge_render::animals;
use std::collections::VecDeque;
use std::sync::Arc;

/// Worlds kept loaded at once: the one looked at and the one before it.
const WORLDS_KEPT: usize = 2;
/// The most bytes of maps kept.
const MAP_BYTES: usize = 192 << 20;

/// A map as served: its picture and its key.
pub struct Drawn {
    pub png: Vec<u8>,
    pub legend: Option<Legend>,
}

/// A drawn map's key: its body, map, width and the body's stamp.
type MapKey = (Address, String, u32, String);

/// The loaded worlds, newest last, and the drawn maps.
pub struct Kept {
    worlds: VecDeque<(Address, Arc<Loaded>)>,
    maps: Shelf<MapKey, Drawn>,
}

impl Default for Kept {
    fn default() -> Self {
        Self { worlds: VecDeque::new(), maps: Shelf::new(MAP_BYTES) }
    }
}

/// `img` as served, without a key.
fn png(img: impl Into<image::DynamicImage>) -> Result<Drawn> {
    Ok(Drawn { png: geoforge_render::png(&img.into())?, legend: None })
}

impl Viewer {
    /// The made world of body `address`, its layers loaded (once while they stay the same);
    /// `None` if the body is not made.
    ///
    /// # Errors
    /// On unreadable files.
    pub fn loaded(&self, address: &Address) -> Result<Option<Arc<Loaded>>> {
        let Some(world) = self.world(address)? else { return Ok(None) };
        let now = world.stamp();
        if let Some(l) = held(&self.kept).worlds.iter().find(|(a, l)| a == address && l.stamp == now).map(|(_, l)| Arc::clone(l)) {
            return Ok(Some(l));
        }
        let loaded = Arc::new(Loaded::load(world)?);
        let mut kept = held(&self.kept);
        kept.worlds.retain(|(a, _)| a != address);
        kept.worlds.push_back((*address, Arc::clone(&loaded)));
        while kept.worlds.len() > WORLDS_KEPT {
            kept.worlds.pop_front();
        }
        Ok(Some(loaded))
    }

    /// Body `address`'s made world, loaded.
    ///
    /// # Errors
    /// If the body is not made.
    pub fn layers(&self, address: &Address) -> Result<Arc<Loaded>> {
        self.loaded(address)?.ok_or_else(|| ViewError(format!("{address} is not made: make it first")))
    }

    /// The map kept under `key`, drawn by `draw` if it is not.
    fn kept(&self, key: MapKey, draw: impl FnOnce() -> Result<Drawn>) -> Result<Arc<Drawn>> {
        if let Some(d) = held(&self.kept).maps.find(&key) {
            return Ok(d);
        }
        let d = draw()?;
        let bytes = d.png.len();
        Ok(held(&self.kept).maps.keep(key, d, bytes))
    }

    /// Body `address`'s map `layer` as served, at most `width` pixels wide and never wider
    /// than its world; true colour of a body not made (or not generated) at `width`.
    ///
    /// # Errors
    /// If the body or map does not exist.
    pub fn drawn(&self, address: &Address, layer: &str, width: u32) -> Result<Arc<Drawn>> {
        let width = width.clamp(64, 4096);
        let loaded = self.loaded(address)?;
        self.kept((*address, layer.to_string(), width, loaded.as_ref().map_or_else(String::new, |l| l.stamp.clone())), || {
            let map = match &loaded {
                Some(l) if animals::asked(layer).is_some() => {
                    animals::drawn(animals::asked(layer).flatten(), l.living()?, (&l.products, &l.grid, l.body.exterior.radius_km))?.map(|(img, key)| (img, Some(key)))
                }
                Some(l) => geoforge_report::map_with_key(layer, &l.products, &l.grid, &l.body)?,
                None => None,
            };
            let (img, legend) = match map {
                Some((img, legend)) if img.width() > width => (image::imageops::resize(&img, width, width / 2, image::imageops::FilterType::Triangle), legend),
                Some(found) => found,
                None if layer == "appearance" => (self.face(address, width)?, None),
                None => return Err(ViewError(format!("{address} has no {layer} map yet"))),
            };
            Ok(Drawn { legend, ..png(img)? })
        })
    }

    /// Body `address`'s overlay `name` ([`geoforge_render::overlay`], or `painted`, where it is
    /// painted), kept as its maps are.
    ///
    /// # Errors
    /// If the body is not made or lacks what the overlay is drawn from.
    pub fn overlay(&self, address: &Address, name: &str) -> Result<Arc<Drawn>> {
        let l = self.layers(address)?;
        self.kept((*address, format!("overlay {name}"), 0, l.stamp.clone()), || {
            if name == "painted" {
                return self.painted(address);
            }
            png(geoforge_render::overlay::overlay(name, &l.products, &l.grid).ok_or_else(|| ViewError(format!("{address} has no {name} overlay")))?)
        })
    }

    /// Body `address`'s weather map on the date `on`, no wider than `width`, kept as its maps are.
    ///
    /// # Errors
    /// If the body has no climate, or `on` is no date there.
    pub fn weather_map(&self, address: &Address, on: On, width: u32) -> Result<Arc<Drawn>> {
        let (l, width) = (self.layers(address)?, width.clamp(64, 2048));
        let day = l.outlook()?.date(on)?.day;
        self.kept((*address, format!("weather {day}"), width, l.stamp.clone()), || png(l.outlook()?.map(&l.world, &l, day, width)?))
    }

    /// The glow of body `address`'s sky, 1024 by 512 in right ascension and declination.
    ///
    /// # Errors
    /// If the body is not made or has no system.
    pub fn sky_glow(&self, address: &Address) -> Result<Arc<Drawn>> {
        let l = self.layers(address)?;
        self.kept((*address, "sky glow".into(), 1024, l.stamp.clone()), || {
            let glow = l.sky()?.glow(1024);
            png(image::RgbImage::from_fn(1024, 512, |x, y| image::Rgb(glow[(y * 1024 + x) as usize])))
        })
    }

    /// The true colour of body `address`, drawn from what it is.
    fn face(&self, address: &Address, width: u32) -> Result<image::RgbImage> {
        let sys = self.system(address)?.system;
        let body = crate::scene::body_of(address, &sys)?;
        let pixels = geoforge_analysis::appearance::body(&body, sys.root.seed.child_u64(b"look", body.key.0), width as usize);
        Ok(image::RgbImage::from_fn(width, width / 2, |x, y| image::Rgb(pixels[(y * width + x) as usize])))
    }
}

#[cfg(test)]
mod tests {
    use crate::Viewer;
    use crate::testing::generated;
    use geoforge_core::address::Address;
    use geoforge_core::seed::Seed;
    use geoforge_store::UniverseDir;
    use std::sync::Arc;

    /// A made world's map is drawn no wider than the world, however wide it is asked for,
    /// and kept: asked again, it is what was drawn.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-006"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-007"))]
    fn maps_are_no_wider_than_their_world_and_kept() {
        let (dir, v, body) = generated("maps");
        let a = v.drawn(&body, "elevation", 2048).unwrap();
        let img = image::load_from_memory(&a.png).unwrap();
        assert_eq!((img.width(), img.height()), (64, 32));
        assert!(a.legend.is_some(), "a heightmap has a key");
        assert!(Arc::ptr_eq(&a, &v.drawn(&body, "elevation", 2048).unwrap()), "kept");
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        let face = image::load_from_memory(&v.drawn(&other, "appearance", 256).unwrap().png).unwrap();
        assert_eq!(face.width(), 256, "a body not made is drawn as wide as asked");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A world's layers are loaded once while they stay the same, and afresh, with its maps,
    /// once they change.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-008"))]
    fn a_changed_world_is_loaded_afresh() {
        let (dir, v, body) = generated("afresh");
        let first = v.loaded(&body).unwrap().unwrap();
        assert!(Arc::ptr_eq(&first, &v.loaded(&body).unwrap().unwrap()), "loaded once");
        let map = v.drawn(&body, "biome", 64).unwrap();
        let mut w = v.world(&body).unwrap().unwrap();
        w.remove_product(geoforge_core::product::ProductId::Biome).unwrap();
        w.manifest.provenance.remove("biome");
        w.save_manifest().unwrap();
        let after = v.loaded(&body).unwrap().unwrap();
        assert!(!Arc::ptr_eq(&first, &after) && first.stamp != after.stamp && after.products.biome().is_none());
        assert!(v.drawn(&body, "biome", 64).is_err() && !Arc::ptr_eq(&map, &v.drawn(&body, "elevation", 64).unwrap()), "drawn anew");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A made world's overlays are transparent pictures as wide as its grid (the coast and
    /// the roads twice as wide), kept; one it has no such overlay for is refused.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-016"))]
    fn overlays_are_served() {
        let (dir, v, body) = generated("overlays");
        for name in ["clouds", "coast", "rivers", "plates", "roads"] {
            let d = v.overlay(&body, name).unwrap();
            let img = image::load_from_memory(&d.png).unwrap().to_rgba8();
            let k = if matches!(name, "clouds" | "coast" | "roads") { 2 } else { 1 };
            assert_eq!((img.width(), img.height()), (64 * k, 32 * k), "{name}");
            let clear = img.pixels().filter(|p| p[3] == 0).count();
            // A 64-cell world's rivers may all be too small to draw, and its towns too few to trade.
            assert!(clear > 0 && (matches!(name, "rivers" | "roads") || clear < (64 * 32 * k * k) as usize), "{name}: drawn here and there");
            assert!(Arc::ptr_eq(&d, &v.overlay(&body, name).unwrap()), "kept");
        }
        assert!(v.overlay(&body, "winds").is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A generated world's scene tells the longitude that shows its most land; a body not
    /// generated tells none.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-018"))]
    fn a_generated_world_faces_its_land() {
        let (dir, v, body) = generated("facing");
        let facing = |a: &Address| match v.scene(a, false).unwrap() {
            crate::scene::Scene::Body(b) => b.facing,
            _ => unreachable!(),
        };
        let at = facing(&body).expect("a generated world faces its land");
        assert!((-180.0..180.0).contains(&at));
        assert_eq!(facing(&body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3))), None);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A made world's sky on any day, charted once while it is kept, with its glow; a body
    /// not made has none.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-017"))]
    fn a_made_worlds_sky() {
        let (dir, v, body) = generated("sky");
        let l = v.layers(&body).unwrap();
        let sky = l.sky().unwrap();
        assert!(std::ptr::eq(sky, v.layers(&body).unwrap().sky().unwrap()), "charted once");
        let (now, later) = (sky.chart(0.0), sky.chart(100.0));
        assert!(now.stars.len() > 4000 && now.stars == later.stars && now.bodies.iter().any(|b| b.kind == geoforge_ephemeris::sky::Kind::Sun));
        let glow = image::load_from_memory(&v.sky_glow(&body).unwrap().png).unwrap();
        assert_eq!((glow.width(), glow.height()), (1024, 512));
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        assert!(v.layers(&other).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Making a body while the systems around are worked out in parallel finishes both.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-011"))]
    fn making_a_body_during_parallel_work_finishes() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-locks-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(9))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(9)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let body = w.manifest.address.unwrap();
        let v = Arc::new(Viewer::open(&dir).unwrap());
        let crate::scene::Scene::Stars(st) = v.scene(&body, true).unwrap() else { panic!("stars") };
        let around: Vec<Address> = st.stars.iter().filter_map(|s| s.address.parse().ok()).collect();
        let (done, finished) = std::sync::mpsc::channel();
        let (a, b) = (Arc::clone(&v), Arc::clone(&v));
        let (d1, d2) = (done.clone(), done);
        let elsewhere = around[around.len() / 2].up_to(geoforge_core::address::Level::System);
        std::thread::spawn(move || d1.send(a.habitability(&around).len()).unwrap());
        std::thread::spawn(move || d2.send(usize::from(b.make(&elsewhere, 64).is_ok())).unwrap());
        for _ in 0..2 {
            finished.recv_timeout(std::time::Duration::from_secs(240)).expect("both finish");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
