//! What the viewer keeps between requests: made worlds' stored layers, loaded once and kept
//! while they stay the same, and their maps as served.
//!
//! A world's stamp names its stored layers as they are (a hash of its manifest's provenance,
//! sources and layers that do not apply), so anything worked out from them is kept under it
//! and a generated or edited world is loaded afresh. Maps are drawn no wider than the world
//! (a browser magnifies as well as a resampler would) and kept, by body, map, width and
//! stamp, until the cache's bytes run over.

use crate::{Result, ViewError, Viewer};
use geoforge_body::BodyContext;
use geoforge_core::address::Address;
use geoforge_core::grid::AnyGrid;
use geoforge_products::Products;
use geoforge_render::Legend;
use geoforge_store::World;
use std::collections::VecDeque;
use std::sync::Arc;

/// Worlds kept loaded at once: the one looked at and the one before it.
const WORLDS_KEPT: usize = 2;
/// The most bytes of maps kept.
const MAP_BYTES: usize = 192 << 20;

/// A made world's stored layers, loaded.
pub struct Loaded {
    pub stamp: String,
    pub world: World,
    pub products: Products,
    pub grid: AnyGrid,
    pub body: BodyContext,
}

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
}

/// The stamp of `world`'s stored layers.
#[must_use]
pub fn stamp(world: &World) -> String {
    let m = &world.manifest;
    let text = serde_json::to_string(&(&m.provenance, &m.sources, &m.not_applicable)).unwrap_or_default();
    geoforge_store::hash_parts(&[text.as_bytes()]).to_string().chars().take(16).collect()
}

impl Viewer {
    /// The made world of body `address`, its layers loaded (once while they stay the same);
    /// `None` if the body is not made.
    ///
    /// # Errors
    /// On unreadable files.
    pub fn loaded(&self, address: &Address) -> Result<Option<Arc<Loaded>>> {
        let Some(world) = self.world(address)? else { return Ok(None) };
        let now = stamp(&world);
        if let Some(l) = self.kept.lock().expect("kept").worlds.iter().find(|(a, l)| a == address && l.stamp == now).map(|(_, l)| Arc::clone(l)) {
            return Ok(Some(l));
        }
        let loaded = Arc::new(Loaded { stamp: now, products: world.load_products()?, grid: world.manifest.grid.build()?, body: world.load_body()?, world });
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
        let drawn = Arc::new(Drawn { png: png(&img)?, legend });
        let mut kept = self.kept.lock().expect("kept");
        kept.bytes += drawn.png.len();
        kept.maps.push_back((key, Arc::clone(&drawn)));
        while kept.bytes > MAP_BYTES {
            let Some((_, old)) = kept.maps.pop_front() else { break };
            kept.bytes -= old.png.len();
        }
        Ok(drawn)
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
fn png(img: &image::RgbImage) -> Result<Vec<u8>> {
    use image::ImageEncoder;
    let mut out = Vec::new();
    image::codecs::png::PngEncoder::new_with_quality(&mut out, image::codecs::png::CompressionType::Fast, image::codecs::png::FilterType::Sub).write_image(
        img,
        img.width(),
        img.height(),
        image::ColorType::Rgb8,
    )?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use crate::Viewer;
    use geoforge_core::address::Address;
    use geoforge_core::seed::Seed;
    use geoforge_store::UniverseDir;
    use std::sync::Arc;

    /// Universe 7's default body made and generated on a 64-cell grid, and its viewer.
    fn generated(name: &str) -> (std::path::PathBuf, Viewer, Address) {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(7))).unwrap();
        let mut w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(7)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        geoforge_pipeline::generate(&mut w, &geoforge_pipeline::GenerateOptions::default(), |_| {}).unwrap();
        let body = w.manifest.address.unwrap();
        (dir.clone(), Viewer::open(&dir).unwrap(), body)
    }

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
