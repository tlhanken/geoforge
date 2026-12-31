//! Painting a made world from the page: what it can be painted with, its strokes, and where it
//! is painted.

use crate::cache::Drawn;
use crate::{Result, ViewError, Viewer};
use geoforge_core::address::Address;
use geoforge_core::product::ProductId;
use geoforge_http::held::held;
use geoforge_store::World;
use geoforge_strokes::world::{self as paint, Brushes, Painting};
use geoforge_strokes::{Plates, Said};
use std::sync::Arc;

impl Viewer {
    /// What the made world of body `address` can be painted with.
    ///
    /// # Errors
    /// If it is not made, or on unreadable files.
    pub fn brushes(&self, address: &Address) -> Result<Brushes> {
        Ok(paint::brushes(&self.made(address)?)?)
    }

    /// What is said of the region of the map called `map`, or of the place on it, at (`lat`,
    /// `lon`) on body `address`, with its edits; `None` where there is none.
    ///
    /// # Errors
    /// If it is not made, there is no such map, or on unreadable files.
    pub fn told(&self, address: &Address, map: &str, lat: f64, lon: f64) -> Result<Option<Said>> {
        let map = ProductId::from_name(map).ok_or_else(|| ViewError(format!("there is no map {map}")))?;
        Ok(paint::told(&self.made(address)?, map, (lat.clamp(-90.0, 90.0), lon))?)
    }

    /// Which way the plates of body `address` go under the strokes in `body` (JSON), which are
    /// not kept.
    ///
    /// # Errors
    /// If it is not made or has no plates, or the strokes are not sound.
    pub fn plates(&self, address: &Address, body: &[u8]) -> Result<Plates> {
        Ok(paint::plates(&self.made(address)?, &Painting::read(body)?.strokes)?)
    }

    /// Paint the world of body `address` by the painting in `body` (JSON), and line it up to be
    /// generated.
    ///
    /// # Errors
    /// If it is not made or is being generated, or the strokes are not sound.
    pub fn paint(&self, address: &Address, body: &[u8]) -> Result<()> {
        let painting = Painting::read(body)?;
        self.change(address, |w| painting.keep(w))
    }

    /// Take all paint off the world of body `address`, and line it up to be generated.
    ///
    /// # Errors
    /// If it is not made or is being generated, or on IO errors.
    pub fn unpaint(&self, address: &Address) -> Result<()> {
        self.change(address, paint::unpaint)
    }

    fn made(&self, address: &Address) -> Result<World> {
        self.world(address)?.ok_or_else(|| ViewError(format!("{address} is not made")))
    }

    /// Change a made world and line it up to be generated: lined up first, so nothing else
    /// begins on it, and let go again if the change fails.
    fn change(&self, address: &Address, how: impl FnOnce(&mut World) -> geoforge_pipeline::Result<()>) -> Result<()> {
        let mut world = self.made(address)?;
        if !self.queue(address)? {
            return Err(ViewError("this world is being generated: paint it when that is done".into()));
        }
        how(&mut world).map_err(|e| {
            held(&self.jobs).remove(address);
            e.into()
        })
    }

    /// Where the made world of body `address` is painted, as a transparent picture.
    ///
    /// # Errors
    /// If it is not made, or on unreadable files.
    pub(crate) fn painted(&self, address: &Address) -> Result<Drawn> {
        let world = self.made(address)?;
        let img = geoforge_render::overlay::marked(&paint::painted(&world)?, world.manifest.grid).ok_or_else(|| ViewError("only a map of latitude and longitude is painted".into()))?;
        Ok(Drawn { png: geoforge_render::png(&image::DynamicImage::ImageRgba8(img))?, legend: None })
    }

    /// Generate the world of body `address` on a thread of its own, ready to be read at its places.
    pub fn begin(self: &Arc<Self>, address: Address, width: u32) {
        let viewer = Arc::clone(self);
        std::thread::spawn(move || {
            let _ = viewer.generate(&address, width);
            if let Ok(Some(l)) = viewer.loaded(&address) {
                crate::here::ready(&l);
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::generated;
    use geoforge_core::grid::Grid;

    /// Strokes sent by the page change the world, once it is generated again, and show on the
    /// overlay; taken off, the ground is as it was.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-023"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-024"))]
    fn a_world_is_painted_from_the_page() {
        let (dir, v, body) = generated("painted");
        assert!(v.brushes(&body).unwrap().heights && !v.brushes(&body).unwrap().grounds.is_empty());
        let before = v.loaded(&body).unwrap().unwrap();
        let marked = |v: &Viewer| image::load_from_memory(&v.overlay(&body, "painted").unwrap().png).unwrap().to_rgba8().pixels().filter(|p| p[3] > 0).count();
        assert_eq!(marked(&v), 0);
        v.paint(&body, br#"{"strokes":[{"tool":"ground","kind":"collision_orogen","rate_cm_yr":4,"age_ma":20,"radius_km":900,"path":[[10,20],[10,40]]}]}"#).unwrap();
        assert!(v.paint(&body, b"{}").is_err(), "it is about to be generated");
        v.generate(&body, 64).unwrap();
        let after = v.loaded(&body).unwrap().unwrap();
        assert!(after.stamp != before.stamp && after.products.rough_elevation() != before.products.rough_elevation() && after.products.biome() != before.products.biome());
        assert!(marked(&v) > 5);
        v.unpaint(&body).unwrap();
        // The ground is the world's own at once; what is made from it waits in line.
        assert!(v.loaded(&body).unwrap().unwrap().products.provinces() == before.products.provinces() && marked(&v) == 0);
        assert!(!v.queue(&body).unwrap(), "lined up to be generated");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// What is said of a region is told where it lies, with the edits; nothing where there is
    /// none, and no such map says so.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-029"))]
    fn what_a_region_is_is_told() {
        let (dir, v, body) = generated("told");
        let l = v.loaded(&body).unwrap().unwrap();
        let blocks = l.products.blocks().unwrap();
        let cell = l.grid.cells().find(|&c| blocks.owner.values[c as usize] != 0).unwrap();
        let at = l.grid.center(cell).to_lat_lon();
        let age = |v: &Viewer| v.told(&body, "blocks", at.lat_deg, at.lon_deg).unwrap().unwrap()["age_ma"].as_f64().unwrap();
        assert!((age(&v) - blocks.row_at(cell).unwrap().age_ma).abs() < 1e-9);
        let change = format!(r#"{{"strokes":[{{"tool":"change","map":"blocks","said":{{"age_ma":1234}},"radius_km":100,"path":[[{},{}]]}}]}}"#, at.lat_deg, at.lon_deg);
        v.paint(&body, change.as_bytes()).unwrap();
        assert!((age(&v) - 1234.0).abs() < 1e-9);
        assert!(v.told(&body, "elevation", 0.0, 0.0).unwrap().is_none() && v.told(&body, "nonsense", 0.0, 0.0).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The page is told which way the plates go under a stroke, and the world stays as it is.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-026"))]
    fn plates_are_told_and_left_alone() {
        let (dir, v, body) = generated("plates");
        let stamp = v.world(&body).unwrap().unwrap().stamp();
        let had = v.plates(&body, b"{}").unwrap();
        let a = &had.plates[0];
        let drive = format!(r#"{{"strokes":[{{"tool":"drive","plate":{},"radius_km":100,"path":[[{},{}],[0,0]]}}]}}"#, a.plate, a.from.0, a.from.1);
        assert!(v.brushes(&body).unwrap().plates && v.plates(&body, drive.as_bytes()).unwrap().plates[0] != had.plates[0]);
        assert!(v.plates(&body, b"nonsense").is_err());
        assert_eq!(v.world(&body).unwrap().unwrap().stamp(), stamp);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// What is not strokes is refused, and leaves the world free to be painted.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-025"))]
    fn unsound_paint_is_refused() {
        let (dir, v, body) = generated("unsound");
        let stamp = v.loaded(&body).unwrap().unwrap().stamp.clone();
        for bad in [
            &b"nonsense"[..],
            br#"{"strokes":[{"tool":"dig","radius_km":100,"path":[[0,0]]}]}"#,
            br#"{"strokes":[{"tool":"raise","by":1e9,"radius_km":100,"path":[[0,0]]}]}"#,
            br#"{"strokes":[{"tool":"smooth","radius_km":100,"path":[]}]}"#,
        ] {
            assert!(v.paint(&body, bad).is_err());
        }
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        assert!(v.brushes(&other).is_err() && v.paint(&other, b"{}").is_err(), "a body not made");
        assert_eq!(v.world(&body).unwrap().unwrap().stamp(), stamp);
        assert!(v.queue(&body).unwrap(), "nothing under way");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
