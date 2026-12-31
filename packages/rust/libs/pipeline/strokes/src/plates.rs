//! Plates: whose the ground is, and which way each goes.

use crate::{Canvas, FIRST_KEY};
use geoforge_core::UnitVec3;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::Partition;
use geoforge_products::ProductData;
use geoforge_products::surface::{Plate, key_color};
use geoforge_tectonics::motion::euler_pole_for;
use geoforge_tectonics::{EDIT_SHARE, same_plates};
use serde::Serialize;
use std::collections::BTreeMap;

/// How long a plate's arrow is, km, for each centimetre it goes in a year.
pub const KM_PER_CM_YR: f64 = 400.0;
/// The fastest a plate is driven, cm a year.
pub const MOST_CM_YR: f64 = 15.0;

/// Which way the plates of a map go.
#[derive(Debug, Clone, Serialize)]
pub struct Plates {
    pub plates: Vec<Arrow>,
    /// The next plate to be painted.
    pub new: NewPlate,
    pub km_per_cm_yr: f64,
    pub most_cm_yr: f64,
    /// So much of the surface has changed hands that the world's past no longer fits it.
    pub afresh: bool,
}

/// A plate not painted yet: its key, and its colour on the maps.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct NewPlate {
    pub plate: u32,
    pub colour: [u8; 3],
}

/// A plate's arrow: from its middle toward where it goes, latitudes and longitudes in degrees.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Arrow {
    pub plate: u32,
    pub name: String,
    pub from: (f64, f64),
    pub to: (f64, f64),
    pub cm_yr: f64,
}

/// The middle of each plate: its cell farthest from any other plate, where its arrow stands.
fn centres(grid: &dyn Grid, owner: &[u32]) -> BTreeMap<u32, Cell> {
    let own = |c: Cell| owner[c as usize];
    let edges = grid.cells().filter(|&c| grid.neighbors(c).iter().any(|n| own(n) != own(c)));
    let depth = distance_field(grid, edges, std::f64::consts::PI, |_| true);
    let mut middle: BTreeMap<u32, Cell> = BTreeMap::new();
    for c in grid.cells().filter(|&c| own(c) != 0) {
        let at = middle.entry(own(c)).or_insert(c);
        if depth[c as usize] > depth[*at as usize] {
            *at = c;
        }
    }
    middle
}

impl Canvas<'_> {
    /// Which way the painted plates go; `None` if the world has none.
    #[must_use]
    pub fn plates(&self) -> Option<Plates> {
        let (p, made) = (self.painted.plates()?, self.made.plates()?);
        let arrow = |(plate, middle): (u32, Cell)| {
            let (row, from) = (p.table.get(Key(u64::from(plate)))?, self.grid.center(middle));
            let velocity = row.velocity_km_per_myr(from, self.radius_km);
            let cm_yr = velocity.norm() / 10.0;
            let bearing = velocity.dot(from.east()).atan2(velocity.dot(from.north())).to_degrees();
            let to = from.travel(bearing, cm_yr * KM_PER_CM_YR / self.radius_km);
            let [from, to] = [from, to].map(|p| p.to_lat_lon()).map(|p| (p.lat_deg, p.lon_deg));
            Some(Arrow { plate, name: row.name.clone(), from, to, cm_yr })
        };
        let next = p.table.rows.keys().next_back().map_or(0, |k| k.0 as u32 + 1).max(FIRST_KEY);
        Some(Plates {
            plates: centres(self.grid, &p.owner.values).into_iter().filter_map(arrow).collect(),
            new: NewPlate { plate: next, colour: key_color(next) },
            km_per_cm_yr: KM_PER_CM_YR,
            most_cm_yr: MOST_CM_YR,
            afresh: same_plates(self.grid, &made.owner.values, &p.owner.values) < EDIT_SHARE,
        })
    }

    /// Give `ground` to plate `key`, or to the one at `begins`; one there is not yet moves as
    /// the one at `begins` does.
    pub(crate) fn plate(&mut self, ground: &[usize], key: Option<u32>, begins: (f64, f64)) {
        let Some(ProductData::Plates(mut p)) = self.painted.remove(ProductId::Plates) else { return };
        let start = UnitVec3::from_lat_lon(begins.0, begins.1);
        let key = key.unwrap_or(p.owner.values[self.grid.locate(start) as usize]);
        let from = p.row_at(self.grid.locate(start)).cloned();
        if let (false, Some(from)) = (p.table.rows.contains_key(&Key(u64::from(key))), from) {
            // A name no other plate has: one of so many and one more is free.
            let free = |name: &String| p.table.rows.values().all(|r| r.name != *name);
            let name = (1..=p.table.rows.len() + 1).map(|n| format!("Plate {n}")).find(free).unwrap_or_default();
            p.table.rows.insert(Key(u64::from(key)), Plate { name, seed_point: start, ..from });
        }
        if p.table.rows.contains_key(&Key(u64::from(key))) {
            ground.iter().for_each(|&c| p.owner.values[c] = key);
        }
        self.painted.insert(ProductData::Plates(p));
    }

    /// Set plate `key` moving along `way`, from its first place toward its last.
    pub(crate) fn drive(&mut self, key: u32, way: &[(f64, f64)]) {
        let Some(ProductData::Plates(mut p)) = self.painted.remove(ProductId::Plates) else { return };
        if let (Some(plate), [from, .., to]) = (p.table.rows.get_mut(&Key(u64::from(key))), way) {
            let [from, to] = [from, to].map(|&(lat, lon)| UnitVec3::from_lat_lon(lat, lon));
            let speed = (from.angle_to(to) * self.radius_km / KM_PER_CM_YR).min(MOST_CM_YR);
            (plate.euler_pole, plate.rate_deg_per_myr) = euler_pole_for(from, 90.0 - from.bearing_to(to), speed, self.radius_km);
        }
        self.painted.insert(ProductData::Plates(p));
    }
}

/// Give plates whose middle lies under a stroke their own way back.
pub(crate) fn undrive(grid: &dyn Grid, p: &mut Partition<Plate>, made: &Partition<Plate>, under: &[(usize, f64)]) {
    for (key, middle) in centres(grid, &p.owner.values) {
        let key = Key(u64::from(key));
        if let (Some(plate), Some(own)) = (p.table.rows.get_mut(&key), made.table.get(key))
            && under.binary_search_by_key(&(middle as usize), |&(c, _)| c).is_ok()
        {
            plate.clone_from(own);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Stroke, Tool};
    use geoforge_core::grid::EquirectGrid;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::Products;

    const R: f64 = 6371.0;

    /// Two plates, west and east of Greenwich, both going north.
    fn canvas(grid: &EquirectGrid) -> Canvas<'_> {
        let mut table = Table::new();
        for (k, lon) in [(1, -90.0), (2, 90.0)] {
            let seed_point = UnitVec3::from_lat_lon(0.0, lon);
            let (euler_pole, rate_deg_per_myr) = euler_pole_for(seed_point, 90.0, 4.0, R);
            table.insert(Key(k), Plate { name: format!("Plate {}", 2 * k - 1), euler_pole, rate_deg_per_myr, seed_point });
        }
        let owner = grid.cells().map(|c| if grid.center(c).to_lat_lon().lon_deg < 0.0 { 1 } else { 2 }).collect();
        let mut made = Products::new();
        made.insert(ProductData::Plates(Partition { owner: Field::from_values(grid.spec(), owner), table }));
        Canvas { grid, radius_km: R, seed: geoforge_core::seed::Seed(5), land: Vec::new(), painted: made.clone(), made, fill: &|_, _, _| None }
    }

    fn grid() -> EquirectGrid {
        EquirectGrid::new(360, 180).unwrap()
    }

    fn stroke(tool: Tool, path: &[(f64, f64)]) -> Stroke {
        Stroke { tool, radius_km: 800.0, path: path.to_vec() }
    }

    impl Canvas<'_> {
        fn owner(&self, lat: f64, lon: f64) -> u32 {
            self.painted.plates().unwrap().owner.values[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize]
        }
        fn arrow(&self, plate: u32) -> Arrow {
            self.plates().unwrap().plates.into_iter().find(|a| a.plate == plate).unwrap()
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-007"))]
    fn ground_goes_to_the_plate_first_touched() {
        let grid = grid();
        let mut c = canvas(&grid);
        c.draw(&stroke(Tool::Plate { plate: None }, &[(0.0, -10.0), (0.0, 20.0)]));
        assert!(c.owner(0.0, 20.0) == 1 && c.owner(30.0, 20.0) == 2 && c.owner(0.0, 40.0) == 2);
        // Most of the map given away is a map painted afresh.
        assert!(!c.plates().unwrap().afresh);
        c.draw(&Stroke { radius_km: 2000.0, ..stroke(Tool::Plate { plate: Some(3) }, &[(0.0, -170.0), (0.0, -90.0), (0.0, 0.0), (0.0, 90.0), (0.0, 170.0)]) });
        c.draw(&Stroke { radius_km: 2000.0, ..stroke(Tool::Plate { plate: Some(3) }, &[(40.0, -170.0), (40.0, -90.0), (40.0, 0.0), (40.0, 90.0), (40.0, 170.0)]) });
        c.draw(&Stroke { radius_km: 2000.0, ..stroke(Tool::Plate { plate: Some(3) }, &[(-40.0, -170.0), (-40.0, -90.0), (-40.0, 0.0), (-40.0, 90.0), (-40.0, 170.0)]) });
        assert!(c.plates().unwrap().afresh);
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-008"))]
    fn a_new_plate_moves_as_the_one_it_is_cut_from() {
        let grid = grid();
        let mut c = canvas(&grid);
        let new = c.plates().unwrap().new;
        assert!(new.plate >= FIRST_KEY && new.colour == key_color(new.plate));
        c.draw(&stroke(Tool::Plate { plate: Some(new.plate) }, &[(0.0, 80.0), (0.0, 100.0)]));
        c.draw(&stroke(Tool::Plate { plate: Some(new.plate) }, &[(0.0, -80.0)]));
        assert!(c.owner(0.0, 90.0) == new.plate && c.owner(0.0, -80.0) == new.plate);
        let p = c.painted.plates().unwrap();
        let row = |k: u32| p.table.get(Key(u64::from(k))).unwrap();
        assert!(row(new.plate).euler_pole == row(2).euler_pole && row(new.plate).name == "Plate 2", "as the plate it was first cut from, by a name of its own: {}", row(new.plate).name);
        assert_eq!(c.plates().unwrap().new.plate, new.plate + 1);
    }

    /// An arrow dragged any way comes back the same, and the plate goes that way.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-009"))]
    fn plates_go_where_their_arrows_point() {
        let grid = grid();
        let mut c = canvas(&grid);
        let from = c.arrow(2).from;
        assert!(from.0.abs() < 2.0 && (from.1 - 90.0).abs() < 2.0 && (c.arrow(2).cm_yr - 4.0).abs() < 0.01 && c.arrow(2).to.0 > 5.0, "{:?}", c.arrow(2));
        let at = |(lat, lon): (f64, f64)| UnitVec3::from_lat_lon(lat, lon);
        for bearing in [0.0, 45.0, 90.0, 180.0, 270.0] {
            let to = at(from).travel(bearing, 6.0 * KM_PER_CM_YR / R);
            c.draw(&stroke(Tool::Drive { plate: 2 }, &[from, (to.to_lat_lon().lat_deg, to.to_lat_lon().lon_deg)]));
            let a = c.arrow(2);
            assert!((a.cm_yr - 6.0).abs() < 1e-6 && at(a.to).angle_to(to) < 1e-6, "toward {bearing}°: {a:?}");
        }
        c.draw(&stroke(Tool::Drive { plate: 2 }, &[from, (from.0, from.1 + 85.0)]));
        assert!((c.arrow(2).cm_yr - MOST_CM_YR).abs() < 1e-6, "no faster than plates go");
        assert!((c.arrow(1).cm_yr - 4.0).abs() < 0.01, "the other plate goes as it did");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-010"))]
    fn erased_plates_go_their_own_way() {
        let grid = grid();
        let mut c = canvas(&grid);
        let from = c.arrow(2).from;
        c.draw(&stroke(Tool::Drive { plate: 2 }, &[from, (from.0, from.1 + 85.0)]));
        c.draw(&stroke(Tool::Plate { plate: Some(FIRST_KEY) }, &[(0.0, -80.0)]));
        c.draw(&stroke(Tool::Erase, &[(50.0, 90.0)]));
        assert!(c.arrow(2).cm_yr > 14.0, "erased away from its middle, it goes on");
        c.draw(&stroke(Tool::Erase, &[from]));
        c.draw(&stroke(Tool::Erase, &[(0.0, -80.0)]));
        assert!(c.painted.plates() == c.made.plates(), "as the world made them");
    }

    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-PAINTING-STROKES-006"))]
    fn unsound_plates_are_refused() {
        for bad in [stroke(Tool::Plate { plate: Some(0) }, &[(0.0, 0.0)]), stroke(Tool::Drive { plate: 1 }, &[(0.0, 0.0)]), stroke(Tool::Drive { plate: 0 }, &[(0.0, 0.0), (1.0, 1.0)])] {
            assert!(bad.check().is_err(), "{bad:?}");
        }
        let read: Stroke = serde_json::from_str(r#"{"tool":"plate","radius_km":100,"path":[[1,2]]}"#).unwrap();
        assert!(read.tool == Tool::Plate { plate: None } && read.check().is_ok());
    }
}
