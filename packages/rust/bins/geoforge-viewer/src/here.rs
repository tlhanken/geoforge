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
use geoforge_lists::animals::{Resident, residents};
use geoforge_lists::{Listed, Telling};
use geoforge_pipeline::views::View;
use geoforge_render::Legend;
use rayon::prelude::*;
use serde::Serialize;

/// The derived maps read at every place.
pub const READ_AT_PLACES: [View; 5] = [View::Koppen, View::Soil, View::Fertility, View::Timber, View::Ways];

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
    /// The animals that live there.
    pub animals: Vec<Resident>,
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
        Ok(Here {
            lat: centre.lat_deg,
            lon: centre.lon_deg,
            readings: geoforge_report::readings::readings(&l.products, &l.grid, &l.body, cell, &views),
            animals: if l.products.creatures().is_some() { residents(&l.products, l.living()?, cell) } else { Vec::new() },
        })
    }

    /// What body `address`'s world tells of its past ([`geoforge_lists`]).
    ///
    /// # Errors
    /// If the body is not made.
    pub fn past(&self, address: &Address) -> Result<Vec<Telling>> {
        Ok(geoforge_lists::past(&self.layers(address)?.products))
    }

    /// The places the map called `map` lists on body `address`: its landmarks, its passes, its deposits, or
    /// whose land is where.
    ///
    /// # Errors
    /// If the body is not made, or there is no such map.
    pub fn places(&self, address: &Address, map: &str) -> Result<Vec<Listed>> {
        let map = ProductId::from_name(map).ok_or_else(|| ViewError(format!("there is no map {map}")))?;
        let l = self.layers(address)?;
        Ok(geoforge_lists::places(&l.products, (&l.grid, l.body.exterior.radius_km), map))
    }

    /// A map of the country about (`lat`, `lon`) on body `address`, as a page ([`geoforge_local_map`]).
    ///
    /// # Errors
    /// If the body is not made up to its towns, or the place lies too near a pole.
    pub fn local(&self, address: &Address, lat: f64, lon: f64) -> Result<String> {
        let map = geoforge_local_map::make(&self.country(address)?, lat, lon, geoforge_local_map::Options::default())?;
        let here = format!("at={address}&lat={lat}&lon={lon}");
        Ok(map.page_to_change(&format!("/api/localmark?{here}"), &format!("/api/localback?{here}"))?)
    }

    /// Change the local maps of body `address` by the marks in `body` ([`geoforge_local_map::Marks`] as JSON).
    ///
    /// # Errors
    /// If the body is not made, or the marks are not sound.
    pub fn mark_local(&self, address: &Address, body: &[u8]) -> Result<()> {
        let marks = serde_json::from_slice(body).map_err(|e| ViewError(format!("not marks: {e}")))?;
        Ok(geoforge_local_map::mark(&self.country(address)?, marks)?)
    }

    /// Take back every change on the map of (`lat`, `lon`) of body `address`.
    ///
    /// # Errors
    /// If the body is not made, or there is no such map.
    pub fn take_back_local(&self, address: &Address, lat: f64, lon: f64) -> Result<()> {
        Ok(geoforge_local_map::take_back(&self.country(address)?, lat, lon, geoforge_local_map::Options::default())?)
    }

    fn country(&self, address: &Address) -> Result<geoforge_store::World> {
        self.world(address)?.ok_or_else(|| ViewError(format!("{address} is not made: make it to map its country")))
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

    /// The country is changed and given back, and what cannot be is refused.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-031"))]
    fn the_country_about_a_place_is_changed() {
        let (dir, v, body) = generated("marked");
        let kept = || geoforge_local_map::marks(&v.world(&body).unwrap().unwrap()).unwrap();
        assert!(v.mark_local(&body, b"{\"hills\": []}").unwrap_err().0.contains("not marks"));
        assert!(v.mark_local(&body, br#"{"sites": [{"at": [10, 20], "kind": "palace"}]}"#).unwrap_err().0.contains("castle"));
        assert!(kept().is_empty());
        v.mark_local(&body, br#"{"sites": [{"at": [10, 20], "kind": "castle"}], "ground": [{"ground": "woods", "km": 1, "line": [[-40, 20]]}]}"#).unwrap();
        v.take_back_local(&body, 10.0, 20.0).unwrap();
        let left = kept();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!((left.sites.len(), left.ground.len()), (0, 1));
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
        assert!(past && has.starts_with(&["clouds", "coast", "rivers", "plates"]) && has.contains(&"deposits"), "{has:?}");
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
