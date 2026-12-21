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
use geoforge_ephemeris::chart::Charted;
pub use geoforge_pipeline::loaded::Loaded;
use geoforge_render::Legend;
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

/// The loaded worlds and drawn maps, newest last.
#[derive(Default)]
pub struct Kept {
    worlds: VecDeque<(Address, Arc<Loaded>)>,
    maps: VecDeque<(MapKey, Arc<Drawn>)>,
    bytes: usize,
    skies: VecDeque<(Address, String, Arc<Charted>)>,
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
        if let Some(l) = self.kept.lock().expect("kept").worlds.iter().find(|(a, l)| a == address && l.stamp == now).map(|(_, l)| Arc::clone(l)) {
            return Ok(Some(l));
        }
        let loaded = Arc::new(Loaded::load(world)?);
        let mut kept = self.kept.lock().expect("kept");
        kept.worlds.retain(|(a, _)| a != address);
        kept.worlds.push_back((*address, Arc::clone(&loaded)));
        while kept.worlds.len() > WORLDS_KEPT {
            kept.worlds.pop_front();
        }
        Ok(Some(loaded))
    }

    /// Body `address`'s map `layer` as served, at most `width` pixels wide and never wider
    /// than its world; true colour of a body not made (or not generated) at `width`.
    ///
    /// # Errors
    /// If the body or map does not exist.
    pub fn drawn(&self, address: &Address, layer: &str, width: u32) -> Result<Arc<Drawn>> {
        let width = width.clamp(64, 4096);
        let loaded = self.loaded(address)?;
        let key = (*address, layer.to_string(), width, loaded.as_ref().map_or_else(String::new, |l| l.stamp.clone()));
        if let Some(d) = self.kept.lock().expect("kept").maps.iter().find(|(k, _)| *k == key).map(|(_, d)| Arc::clone(d)) {
            return Ok(d);
        }
        let map = match &loaded {
            Some(l) => geoforge_report::map_with_key(layer, &l.products, &l.grid, &l.body)?,
            None => None,
        };
        let (img, legend) = match map {
            Some((img, legend)) if img.width() > width => (image::imageops::resize(&img, width, width / 2, image::imageops::FilterType::Triangle), legend),
            Some(found) => found,
            None if layer == "appearance" => (self.face(address, width)?, None),
            None => return Err(ViewError(format!("{address} has no {layer} map yet"))),
        };
        Ok(self.keep(key, Drawn { png: png(&image::DynamicImage::ImageRgb8(img))?, legend }))
    }

    /// Body `address`'s overlay `name` ([`geoforge_render::overlay`]), kept as its maps are.
    ///
    /// # Errors
    /// If the body is not made or lacks what the overlay is drawn from.
    pub fn overlay(&self, address: &Address, name: &str) -> Result<Arc<Drawn>> {
        let l = self.loaded(address)?.ok_or_else(|| ViewError(format!("{address} is not made")))?;
        let key = (*address, format!("overlay {name}"), 0, l.stamp.clone());
        if let Some(d) = self.kept.lock().expect("kept").maps.iter().find(|(k, _)| *k == key).map(|(_, d)| Arc::clone(d)) {
            return Ok(d);
        }
        let img = geoforge_render::overlay::overlay(name, &l.products, &l.grid).ok_or_else(|| ViewError(format!("{address} has no {name} overlay")))?;
        Ok(self.keep(key, Drawn { png: png(&image::DynamicImage::ImageRgba8(img))?, legend: None }))
    }

    /// Body `address`'s sky, its unchanging part worked out once while its world is kept.
    ///
    /// # Errors
    /// If the body is not made or has no system.
    pub fn sky(&self, address: &Address) -> Result<Arc<Charted>> {
        let l = self.loaded(address)?.ok_or_else(|| ViewError(format!("{address} is not made: make it to see its sky")))?;
        if let Some(c) = self.kept.lock().expect("kept").skies.iter().find(|(a, s, _)| a == address && *s == l.stamp).map(|(_, _, c)| Arc::clone(c)) {
            return Ok(c);
        }
        let c = Arc::new(Charted::of(&l.world).map_err(|e| ViewError(e.to_string()))?);
        let mut kept = self.kept.lock().expect("kept");
        kept.skies.push_back((*address, l.stamp.clone(), Arc::clone(&c)));
        while kept.skies.len() > WORLDS_KEPT {
            kept.skies.pop_front();
        }
        Ok(c)
    }

    /// The glow of body `address`'s sky, 1024 by 512 in right ascension and declination.
    ///
    /// # Errors
    /// As [`Viewer::sky`].
    pub fn sky_glow(&self, address: &Address) -> Result<Arc<Drawn>> {
        let sky = self.sky(address)?;
        let glow = sky.glow(1024);
        let img = image::RgbImage::from_fn(1024, 512, |x, y| image::Rgb(glow[(y * 1024 + x) as usize]));
        Ok(self.keep((*address, "sky glow".into(), 1024, String::new()), Drawn { png: png(&image::DynamicImage::ImageRgb8(img))?, legend: None }))
    }

    /// Keep `drawn` under `key`, the oldest let go past the cache's bytes.
    fn keep(&self, key: MapKey, drawn: Drawn) -> Arc<Drawn> {
        let drawn = Arc::new(drawn);
        let mut kept = self.kept.lock().expect("kept");
        kept.bytes += drawn.png.len();
        kept.maps.push_back((key, Arc::clone(&drawn)));
        while kept.bytes > MAP_BYTES {
            let Some((_, old)) = kept.maps.pop_front() else { break };
            kept.bytes -= old.png.len();
        }
        drawn
    }

    /// The true colour of body `address`, drawn from what it is.
    fn face(&self, address: &Address, width: u32) -> Result<image::RgbImage> {
        let sys = self.system(address)?.system;
        let body = crate::scene::body_of(address, &sys)?;
        let pixels = geoforge_analysis::appearance::body(&body, sys.root.seed.child_u64(b"look", body.key.0), width as usize);
        Ok(image::RgbImage::from_fn(width, width / 2, |x, y| image::Rgb(pixels[(y * width + x) as usize])))
    }
}

/// `img` as a PNG, quickly compressed.
fn png(img: &image::DynamicImage) -> Result<Vec<u8>> {
    use image::ImageEncoder;
    let mut out = Vec::new();
    let fast = image::codecs::png::PngEncoder::new_with_quality(&mut out, image::codecs::png::CompressionType::Fast, image::codecs::png::FilterType::Sub);
    fast.write_image(img.as_bytes(), img.width(), img.height(), img.color())?;
    Ok(out)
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

    /// A made world's overlays are transparent pictures as wide as its grid (the coast twice
    /// as wide), kept; one it has no such overlay for is refused.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-016"))]
    fn overlays_are_served() {
        let (dir, v, body) = generated("overlays");
        for name in geoforge_render::overlay::OVERLAYS {
            let d = v.overlay(&body, name).unwrap();
            let img = image::load_from_memory(&d.png).unwrap().to_rgba8();
            let k = if name == "coast" { 2 } else { 1 };
            assert_eq!((img.width(), img.height()), (64 * k, 32 * k), "{name}");
            let clear = img.pixels().filter(|p| p[3] == 0).count();
            // A 64-cell world's rivers may all be too small to draw.
            assert!(clear > 0 && (name == "rivers" || clear < (64 * 32 * k * k) as usize), "{name}: drawn here and there");
            assert!(Arc::ptr_eq(&d, &v.overlay(&body, name).unwrap()), "kept");
        }
        assert!(v.overlay(&body, "roads").is_err());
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
        let sky = v.sky(&body).unwrap();
        assert!(Arc::ptr_eq(&sky, &v.sky(&body).unwrap()), "charted once");
        let (now, later) = (sky.chart(0.0), sky.chart(100.0));
        assert!(now.stars.len() > 4000 && now.stars == later.stars && now.bodies.iter().any(|b| b.kind == geoforge_ephemeris::sky::Kind::Sun));
        let glow = image::load_from_memory(&v.sky_glow(&body).unwrap().png).unwrap();
        assert_eq!((glow.width(), glow.height()), (1024, 512));
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        assert!(v.sky(&other).is_err());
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
