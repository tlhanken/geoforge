//! What a made world holds at a place and in lists, and its maps' keys.
//!
//! A place's readings are every stored layer's value at its cell ([`geoforge_report::readings`])
//! and the derived maps that tell most about a place: its Köppen climate, soil, fertility and
//! timber, and the map shown, if it is a derived one.

use crate::cache::Loaded;
use crate::{Result, ViewError, Viewer};
use geoforge_core::address::Address;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_core::product::ProductId;
use geoforge_lists::{Listed, Telling};
use geoforge_pipeline::views::View;
use geoforge_render::Legend;
use rayon::prelude::*;
use serde::Serialize;

/// The derived maps read at every place.
pub const READ_AT_PLACES: [View; 4] = [View::Koppen, View::Soil, View::Fertility, View::Timber];

/// Work out ahead the maps read at every place of a world.
pub(crate) fn ready(l: &Loaded) {
    READ_AT_PLACES.into_par_iter().for_each(|v| drop(l.view(v)));
}

/// What is at a place.
#[derive(Debug, Serialize)]
pub struct Here {
    /// The centre of the cell the place falls in, degrees.
    pub lat: f64,
    pub lon: f64,
    pub readings: Vec<geoforge_report::readings::Reading>,
}

impl Viewer {
    /// What body `address`'s world holds at (`lat`, `lon`), with the derived map `layer` read
    /// there too if it is one.
    ///
    /// # Errors
    /// If the body is not made.
    pub fn here(&self, address: &Address, lat: f64, lon: f64, layer: Option<&str>) -> Result<Here> {
        let l = self.layers(address)?;
        let cell = l.grid.locate(UnitVec3::from_lat_lon(lat.clamp(-90.0, 90.0), lon));
        let shown = layer.and_then(View::from_name).filter(|v| !READ_AT_PLACES.contains(v));
        let maps: Vec<_> = READ_AT_PLACES.into_par_iter().chain(shown).filter_map(|v| l.view(v).map(|m| (v, m))).collect();
        let views: Vec<_> = maps.iter().map(|(v, m)| (*v, m.as_ref())).collect();
        let centre = l.grid.center(cell).to_lat_lon();
        Ok(Here { lat: centre.lat_deg, lon: centre.lon_deg, readings: geoforge_report::readings::readings(&l.products, &l.grid, &l.body, cell, &views) })
    }

    /// What body `address`'s world tells of its past ([`geoforge_lists`]).
    ///
    /// # Errors
    /// If the body is not made.
    pub fn past(&self, address: &Address) -> Result<Vec<Telling>> {
        Ok(geoforge_lists::past(&self.layers(address)?.products))
    }

    /// The places the map called `map` lists on body `address`: its landmarks or its deposits.
    ///
    /// # Errors
    /// If the body is not made, or there is no such map.
    pub fn places(&self, address: &Address, map: &str) -> Result<Vec<Listed>> {
        let map = ProductId::from_name(map).ok_or_else(|| ViewError(format!("there is no map {map}")))?;
        Ok(geoforge_lists::places(&self.layers(address)?.products, map))
    }

    /// A map of the country about (`lat`, `lon`) on body `address`, as a page ([`geoforge_local_map`]).
    ///
    /// # Errors
    /// If the body is not made up to its towns, or the place lies too near a pole.
    pub fn local(&self, address: &Address, lat: f64, lon: f64) -> Result<String> {
        let world = self.world(address)?.ok_or_else(|| ViewError(format!("{address} is not made: make it to map its country")))?;
        Ok(geoforge_local_map::make(&world, lat, lon, geoforge_local_map::Options::default())?.page()?)
    }

    /// The key to body `address`'s map `layer` as drawn `width` wide ([`Viewer::drawn`]):
    /// `{"classes": [[name, colour]…]}` or `{"ramp": {"stops": [[value, colour]…], "units"}}`;
    /// `None` for a map whose colours only tell areas apart.
    ///
    /// # Errors
    /// If the body or map does not exist.
    pub fn key(&self, address: &Address, layer: &str, width: u32) -> Result<Option<Legend>> {
        Ok(self.drawn(address, layer, width)?.legend.clone())
    }
}

#[cfg(test)]
mod tests {
    use crate::testing::generated;
    use geoforge_core::grid::Grid;
    use geoforge_render::Legend;

    /// At a place on land: every stored layer, its Köppen climate and soil, and the derived
    /// map shown; a body not made says so.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-012"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-013"))]
    fn what_is_at_a_place() {
        let (dir, v, body) = generated("here");
        let l = v.loaded(&body).unwrap().unwrap();
        let land = l.grid.cells().find(|&c| l.products.elevation().is_some_and(|e| e.values[c as usize] > 200.0)).unwrap();
        let at = l.grid.center(land).to_lat_lon();
        let h = v.here(&body, at.lat_deg, at.lon_deg, Some("pressure_jan")).unwrap();
        let maps: Vec<&str> = h.readings.iter().map(|r| r.map).collect();
        for m in ["plates", "provinces", "lithology", "elevation", "temperature", "precipitation", "biome", "koppen", "soil", "pressure_jan"] {
            assert!(maps.contains(&m), "{m} in {maps:?}");
        }
        assert!((h.lat - at.lat_deg).abs() < 1e-9 && (h.lon - at.lon_deg).abs() < 1e-9, "the cell's centre");
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        assert!(v.here(&other, 0.0, 0.0, None).unwrap_err().0.contains("not made"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Keys: a ramp with its units for heights, swatches for climates, none for plates; a
    /// body's maps come with their captions and headings.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-014"))]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-015"))]
    fn maps_come_with_keys_captions_and_headings() {
        let (dir, v, body) = generated("keys");
        assert!(matches!(v.key(&body, "elevation", 64).unwrap(), Some(Legend::Ramp { units: "m", .. })));
        assert!(matches!(v.key(&body, "koppen", 64).unwrap(), Some(Legend::Classes(items)) if !items.is_empty()));
        assert!(v.key(&body, "plates", 64).unwrap().is_none());
        let crate::scene::Scene::Body(b) = v.scene(&body, false).unwrap() else { panic!("body") };
        let koppen = b.maps.iter().find(|m| m.name == "koppen").unwrap();
        assert_eq!((koppen.title.as_str(), koppen.label.as_str(), koppen.group), ("Köppen–Geiger climates", "Climate types (Köppen)", "Overview"));
        assert!(b.maps.iter().all(|m| !m.title.is_empty() && m.group != "Other"), "{:?}", b.maps.iter().filter(|m| m.group == "Other").map(|m| &m.name).collect::<Vec<_>>());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A place on a made world is mapped as a page of its own, and a place by the pole says why not.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-027"))]
    fn the_country_about_a_place_is_a_page() {
        let (dir, v, body) = generated("local");
        let page = v.local(&body, 10.0, 20.0).unwrap();
        assert!(page.starts_with("<!DOCTYPE html>") && page.contains("id=\"known\""));
        assert!(v.local(&body, 89.0, 0.0).unwrap_err().to_string().contains("equator"));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A generated world tells its past and lists its deposits, and names only the overlays it
    /// can draw; a body not made names none.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-030"))]
    fn lists_and_overlays_are_told() {
        let (dir, v, body) = generated("lists");
        let overlays = |a: &geoforge_core::address::Address| match v.scene(a, false).unwrap() {
            crate::scene::Scene::Body(b) => (b.overlays, b.past),
            _ => panic!("body"),
        };
        let (has, past) = overlays(&body);
        assert!(past && has.starts_with(&["coast", "rivers", "plates"]) && has.contains(&"deposits"), "{has:?}");
        for name in has.iter().filter(|n| geoforge_render::overlay::OVERLAYS.contains(n)) {
            assert!(v.overlay(&body, name).is_ok(), "{name}");
        }
        assert!(v.past(&body).unwrap().iter().all(|t| !t.events.is_empty()));
        let l = v.loaded(&body).unwrap().unwrap();
        assert_eq!(v.places(&body, "deposits").unwrap().len(), l.products.deposits().unwrap().rows.len());
        assert!(v.places(&body, "nonsense").is_err());
        let other = body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3));
        assert_eq!(overlays(&other), (Vec::new(), false));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
