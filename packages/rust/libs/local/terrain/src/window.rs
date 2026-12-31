//! The piece of a world a local map covers, cell by cell.
//!
//! Its cells lie on one lattice that goes round the whole world, as wide for a belt of latitudes,
//! so two maps of one belt that overlap look at the same points.

use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;

/// Country round the map that is worked out and not shown, km: what the map's edges upset.
const MARGIN_KM: f64 = 16.0;
/// A map's most cells, with its margin, and the furthest from the equator it may lie, degrees.
const MOST_CELLS: usize = 4_000_000;
const FURTHEST_DEG: f64 = 85.0;
/// How much narrower the world is at one belt of latitudes than at the last: a cell is as wide as it
/// is high to half of this.
const BELT: f64 = 0.95;

/// A map's cells, west to east from the north-west corner, its margin among them.
#[derive(Debug, Clone, PartialEq)]
pub struct Window {
    pub width: usize,
    pub height: usize,
    /// Cells of margin on each side.
    pub margin: usize,
    pub cell_km: f64,
    /// A cell's height and width, degrees.
    pub lat_step: f64,
    pub lon_step: f64,
    /// The north and west edges, degrees.
    north: f64,
    west: f64,
}

impl Window {
    /// The window `km` across about (`lat`, `lon`) on a world of `radius_km`, in cells of `cell_km`.
    ///
    /// # Errors
    /// If it is too near a pole, or has no cells or too many.
    pub fn new((lat, lon): (f64, f64), km: f64, cell_km: f64, radius_km: f64) -> Result<Self, Error> {
        if !(lat.abs() <= FURTHEST_DEG && lon.is_finite()) {
            return Err(Error::Invalid(format!("no local map at {lat}°, {lon}°: it must lie within {FURTHEST_DEG}° of the equator")));
        }
        if !(cell_km > 0.0 && km >= 4.0 * cell_km && km < 0.5 * radius_km) {
            return Err(Error::Invalid(format!("a local map {km} km across in cells of {cell_km} km")));
        }
        let (inside, margin) = ((km / cell_km).round() as usize, (MARGIN_KM / cell_km).ceil() as usize);
        let across = inside + 2 * margin;
        if across * across > MOST_CELLS {
            return Err(Error::Invalid(format!("a local map {km} km across needs cells larger than {cell_km} km")));
        }
        let lat_step = (cell_km / radius_km).to_degrees();
        let belt = BELT.powf(lat.to_radians().cos().log(BELT).round());
        // A whole number of them go round.
        let lon_step = 360.0 / (360.0 * belt / lat_step).round();
        let edge = |at: f64, step: f64| (at / step - across as f64 / 2.0).round() * step;
        Ok(Self { width: across, height: across, margin, cell_km, lat_step, lon_step, north: -edge(-lat, lat_step), west: edge(lon, lon_step) })
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.width * self.height
    }
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Latitude and longitude at `x` cells from the west edge and `y` from the north, degrees.
    #[must_use]
    pub fn at(&self, x: f64, y: f64) -> (f64, f64) {
        let lon = self.west + x * self.lon_step;
        (self.north - y * self.lat_step, (lon + 180.0).rem_euclid(360.0) - 180.0)
    }

    /// The middle of cell `i`.
    #[must_use]
    pub fn middle(&self, i: usize) -> UnitVec3 {
        let (lat, lon) = self.at((i % self.width) as f64 + 0.5, (i / self.width) as f64 + 0.5);
        UnitVec3::from_lat_lon(lat, lon)
    }

    /// Cells from the west and north edges to a place, on the map or off it.
    #[must_use]
    pub fn position(&self, p: UnitVec3) -> (f64, f64) {
        let p = p.to_lat_lon();
        let middle = self.west + self.width as f64 / 2.0 * self.lon_step;
        let east = (p.lon_deg - middle + 180.0).rem_euclid(360.0) - 180.0;
        (east / self.lon_step + self.width as f64 / 2.0, (self.north - p.lat_deg) / self.lat_step)
    }

    /// The cell a place falls in, margin and all.
    #[must_use]
    pub fn cell(&self, p: UnitVec3) -> Option<usize> {
        let (x, y) = self.position(p);
        (x >= 0.0 && y >= 0.0 && x < self.width as f64 && y < self.height as f64).then(|| y as usize * self.width + x as usize)
    }

    /// Whether cell `i` is shown, or lies in the margin.
    #[must_use]
    pub fn shown(&self, i: usize) -> bool {
        let inside = |k: usize, of: usize| (self.margin..of - self.margin).contains(&k);
        inside(i % self.width, self.width) && inside(i / self.width, self.height)
    }

    /// Whether `i` lies on the window's outermost ring.
    #[must_use]
    pub fn edge(&self, i: usize) -> bool {
        let (x, y) = (i % self.width, i / self.width);
        x == 0 || y == 0 || x + 1 == self.width || y + 1 == self.height
    }

    /// The up to eight cells round `i`, and how far off each is, km.
    pub fn round(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        const SIDES: [(i64, i64); 8] = [(-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (1, -1), (-1, 1), (1, 1)];
        let (x, y) = ((i % self.width) as i64, (i / self.width) as i64);
        SIDES.into_iter().filter_map(move |(dx, dy)| {
            let (nx, ny) = (x + dx, y + dy);
            let inside = nx >= 0 && ny >= 0 && nx < self.width as i64 && ny < self.height as i64;
            inside.then(|| (ny as usize * self.width + nx as usize, if dx != 0 && dy != 0 { std::f64::consts::SQRT_2 * self.cell_km } else { self.cell_km }))
        })
    }

    /// The cells two steps from `i` by way of `next`, one straight and one aslant, and how far each is
    /// from `next`, km.
    pub fn beyond(&self, i: usize, next: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let of = |i: usize| ((i % self.width) as i64, (i / self.width) as i64);
        let from = of(i);
        self.round(next).filter(move |&(k, _)| {
            let (x, y) = of(k);
            let (dx, dy) = ((x - from.0).abs(), (y - from.1).abs());
            dx + dy == 3 && dx.max(dy) == 2
        })
    }

    /// How far each cell is from the nearest of those `from` holds, km.
    #[must_use]
    pub fn distance(&self, from: impl Fn(usize) -> bool) -> Vec<f32> {
        let mut far: Vec<f32> = (0..self.len()).map(|i| if from(i) { 0.0 } else { f32::INFINITY }).collect();
        // Down the map and back up it.
        for i in (0..self.len()).chain((0..self.len()).rev()) {
            far[i] = self.round(i).map(|(n, km)| far[n] + km as f32).fold(far[i], f32::min);
        }
        far
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn window(lat: f64, lon: f64) -> Window {
        Window::new((lat, lon), 40.0, 0.5, 6371.0).unwrap()
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WINDOW-001"))]
    fn cells_and_places_agree() {
        for w in [window(51.3, -0.4), window(-33.0, 179.95), window(0.0, 0.0)] {
            for i in [0, 57, w.len() / 2, w.len() - 1] {
                assert_eq!(w.cell(w.middle(i)), Some(i));
            }
            let (a, b) = (w.middle(w.len() / 2 + w.width / 2), w.middle(w.len() / 2 + w.width / 2 + 1));
            assert!((a.angle_to(b) * 6371.0 - 0.5).abs() < 0.02, "{}", a.angle_to(b) * 6371.0);
        }
        let shown = window(51.3, -0.4);
        assert_eq!((0..shown.len()).filter(|&i| shown.shown(i)).count(), 80 * 80);
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WINDOW-002"))]
    fn overlapping_windows_share_their_cells() {
        let (a, b) = (window(51.3, -0.4), window(51.42, -0.1));
        let place = |w: &Window, p: UnitVec3| w.middle(w.cell(p).unwrap()).to_lat_lon();
        let shared = UnitVec3::from_lat_lon(51.35, -0.25);
        let (p, q) = (place(&a, shared), place(&b, shared));
        assert!((p.lat_deg - q.lat_deg).abs() < 1e-9 && (p.lon_deg - q.lon_deg).abs() < 1e-9);
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WINDOW-005"))]
    fn one_lattice_serves_a_belt_and_goes_round() {
        let step = |lat: f64| window(lat, 0.0).lon_step;
        assert!(step(-12.0) == step(12.0) && step(12.0) != step(15.0) && step(50.4) == step(50.6));
        let round = 360.0 / step(50.0);
        assert!((round - round.round()).abs() < 1e-6, "{round}");
        for lat in 0..=85 {
            let wide = step(f64::from(lat)) * f64::from(lat).to_radians().cos().abs() / window(0.0, 0.0).lat_step;
            assert!((wide - 1.0).abs() < 0.03, "{lat}°: {wide:.3} as wide as high");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WINDOW-003"))]
    fn windows_that_cannot_be_are_refused() {
        for (at, km, cell) in [((88.0, 0.0), 80.0, 0.2), ((f64::NAN, 0.0), 80.0, 0.2), ((10.0, 0.0), 1000.0, 0.1), ((10.0, 0.0), 80.0, 0.0), ((10.0, 0.0), 1e9, 1.0)] {
            assert!(Window::new(at, km, cell, 6371.0).is_err(), "{at:?} {km} {cell}");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-TERRAIN-WINDOW-004"))]
    fn distances_grow_from_their_source() {
        let w = window(10.0, 10.0);
        let at = w.len() / 2 + w.width / 2;
        let far = w.distance(|i| i == at);
        assert_eq!((far[at], far[at + 4]), (0.0, 2.0));
        assert!((far[at + 3 * w.width + 3] - 3.0 * std::f32::consts::SQRT_2 * 0.5).abs() < 1e-4);
    }
}
