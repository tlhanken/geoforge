//! The tides a world's moons and star raise in its seas: how far the water rises at the springs,
//! when they all pull together (a derived view, never stored).
//!
//! Two bulges run round the world under each body that pulls on it. Seas are too shallow for the
//! bulges to keep up, so the water sloshes in its basins: Laplace's tidal equations, stepped on
//! a grid of one degree until every tide is like the last. Drag on the bed and the waves the
//! tide raises inside a deep sea wear it down. Bays under a degree wide are not seen, nor are
//! the once-a-day tides that rule a few small seas.

mod solve;

use geoforge_body::BodyContext;
use geoforge_body::derived::G;
use geoforge_core::grid::{Cell, Grid};

/// What pulls a world's seas about.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pull {
    /// How high the bulge would stand over a still sea's level at the equator, m, all pulling together.
    pub height_m: f64,
    /// Between one high water and the next, h, under the strongest of them.
    pub period_h: f64,
}

/// The share of the pull the sea feels, the ground giving way to it too (1 + k − h, Earth's).
const GROUND_YIELDS: f64 = 0.693;
/// A body that turns against the ground slower than this share of the ground's spin raises no tide:
/// its bulge stands still.
const LOCKED: f64 = 0.01;
/// The sea keeps up with a pull slower than this, h.
const KEEPS_UP_H: f64 = 72.0;

impl Pull {
    /// What `body`'s moons (or planet) and star raise; `None` where nothing moves over it.
    #[must_use]
    pub fn on(body: &BodyContext) -> Option<Self> {
        let radius_m = body.exterior.radius_km * 1000.0;
        let spin = std::f64::consts::TAU / (body.exterior.rotation_h * 3600.0);
        let raised = body.tides.iter().filter(|t| t.distance_km > 0.0).filter_map(|t| {
            let d = t.distance_km * 1000.0;
            let orbit = (G * (body.exterior.mass_kg + t.mass_kg) / d.powi(3)).sqrt();
            let over = (spin - orbit).abs();
            let height = 0.75 * (t.mass_kg / body.exterior.mass_kg) * (radius_m / d).powi(3) * radius_m;
            (over > LOCKED * spin.abs()).then(|| (height, std::f64::consts::PI / over / 3600.0))
        });
        // They pass overhead north and south of the equator, by the axis's tilt.
        let tilt = (body.exterior.obliquity_deg.to_radians() / 2.0).cos().powi(4);
        let (sum, strongest) = raised.fold((0.0, (0.0, 0.0)), |(sum, best), r| (sum + r.0, if r.0 > best.0 { r } else { best }));
        (sum > 0.0).then_some(Self { height_m: GROUND_YIELDS * tilt * sum, period_h: strongest.1 })
    }
}

/// Seas by how far their water rises at the springs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TideRange {
    Slight,
    Small,
    Moderate,
    Middling,
    Large,
    Great,
}

impl TideRange {
    pub const ALL: [Self; 6] = [Self::Slight, Self::Small, Self::Moderate, Self::Middling, Self::Large, Self::Great];

    /// The class of a range of `m`.
    #[must_use]
    pub fn of(m: f64) -> Self {
        match m {
            _ if m < 0.5 => Self::Slight,
            _ if m < 1.0 => Self::Small,
            _ if m < 2.0 => Self::Moderate,
            _ if m < 4.0 => Self::Middling,
            _ if m < 6.0 => Self::Large,
            _ => Self::Great,
        }
    }

    #[must_use]
    pub fn info(self) -> (&'static str, &'static str, [u8; 3]) {
        match self {
            Self::Slight => ("under_0.5m", "Under 0.5 m", [222, 235, 247]),
            Self::Small => ("0.5-1m", "0.5 to 1 m", [178, 208, 232]),
            Self::Moderate => ("1-2m", "1 to 2 m", [123, 174, 214]),
            Self::Middling => ("2-4m", "2 to 4 m", [69, 132, 188]),
            Self::Large => ("4-6m", "4 to 6 m", [28, 88, 150]),
            Self::Great => ("over_6m", "Over 6 m", [8, 42, 92]),
        }
    }
}

/// How far the sea rises from low water to high at the springs, m, at every cell of `elevation` (m
/// from the sea's level); `None` on land, and everywhere where nothing raises tides.
#[must_use]
pub fn spring_range_m(grid: &dyn Grid, elevation: &[f32], body: &BodyContext) -> Vec<Option<f64>> {
    let at_sea = |c: usize| elevation[c] < 0.0;
    let Some(pull) = Pull::on(body).filter(|_| elevation.iter().any(|&z| z < 0.0)) else {
        return vec![None; elevation.len()];
    };
    if pull.period_h > KEEPS_UP_H {
        let range = |c: usize| 2.0 * pull.height_m * grid.center(c as Cell).to_lat_lon().lat_deg.to_radians().cos().powi(2);
        return (0..elevation.len()).map(|c| at_sea(c).then(|| range(c))).collect();
    }
    let sea = solve::Sea::over(grid, elevation);
    let high = solve::filled(&sea, &sea.tide(pull, body));
    (0..elevation.len())
        .map(|c| {
            at_sea(c).then(|| {
                let p = grid.center(c as Cell).to_lat_lon();
                2.0 * solve::between(&high, p.lat_deg, p.lon_deg)
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::geom::UnitVec3;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::key::Key;

    fn earth() -> BodyContext {
        Archetype::Earth.context(Key(1), "Earth")
    }

    /// The range by place on a grid `width` cells round, over ground of `depth_m` at each latitude and longitude.
    fn tides(width: u32, body: &BodyContext, depth_m: impl Fn(f64, f64) -> f64) -> impl Fn(f64, f64) -> Option<f64> {
        let grid = GridSpec::Equirect { width, height: width / 2 }.build().unwrap();
        let ground = |c: Cell| {
            let p = grid.center(c).to_lat_lon();
            -depth_m(p.lat_deg, p.lon_deg) as f32
        };
        let elevation: Vec<f32> = grid.cells().map(ground).collect();
        let range = spring_range_m(&grid, &elevation, body);
        move |lat, lon| range[grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize]
    }

    /// Two oceans between two continents, a shelf 100 m deep off the eastern shore of one, and a small sea shut in the other.
    fn world(lat: f64, lon: f64) -> f64 {
        match lon {
            _ if lat.abs() > 60.0 => -500.0,
            _ if (100.0..110.0).contains(&lon) && (0.0..10.0).contains(&lat) => 1000.0,
            _ if (90.0..150.0).contains(&lon) || (-70.0..-30.0).contains(&lon) => -500.0,
            _ if (-30.0..-20.0).contains(&lon) => 100.0,
            _ => 4000.0,
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-001"))]
    fn the_moon_and_the_sun_pull_on_earth() {
        let pull = Pull::on(&earth()).unwrap();
        assert!((pull.period_h - 12.42).abs() < 0.02, "{} h", pull.period_h);
        // The Moon's 0.27 m and the Sun's 0.12, less what the ground gives way.
        assert!((0.22..0.29).contains(&pull.height_m), "{} m", pull.height_m);
        // The Moon shows Earth one face: the Sun alone, once in half a month.
        let moon = Pull::on(&Archetype::Moon.context(Key(1), "Moon"));
        assert!(moon.is_none_or(|p| p.period_h > 300.0), "{moon:?}");
        let alone = BodyContext { tides: Vec::new(), ..earth() };
        assert_eq!(Pull::on(&alone), None);
        assert!(tides(90, &alone, world)(0.0, 0.0).is_none());
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-002"))]
    #[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-003"))]
    fn shelves_have_the_highest_tides_and_shut_seas_the_least() {
        let body = earth();
        let range = tides(360, &body, world);
        let highest = |lon: f64| (-55..55).filter_map(|lat| range(f64::from(lat), lon)).fold(0.0, f64::max);
        let (shore, ocean, shut) = (highest(-29.5), highest(20.0), range(5.0, 105.0).unwrap());
        assert!(shore > 1.5 * ocean, "{shore:.2} m on the shelf, {ocean:.2} m in mid-ocean");
        assert!((0.2..3.0).contains(&ocean), "{ocean:.2} m in mid-ocean");
        assert!(shut < 0.3 * ocean, "{shut:.2} m in a sea shut in");
        assert_eq!(range(0.0, 120.0), None, "dry land has no tide");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-004"))]
    fn a_slow_pull_is_followed() {
        let mut body = earth();
        body.exterior.rotation_h = 1500.0;
        body.tides.retain(|t| t.name == "Sun");
        let (range, pull) = (tides(90, &body, world), Pull::on(&body).unwrap());
        assert!(pull.period_h > KEEPS_UP_H, "{} h", pull.period_h);
        assert!((range(2.0, 20.0).unwrap() - 2.0 * pull.height_m).abs() < 0.01 && range(50.0, 20.0) < range(2.0, 20.0));
    }

    /// Each is read at its own cell's middle, up to a degree from the other's.
    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-005"))]
    fn coarse_and_fine_worlds_have_the_same_tides() {
        let body = earth();
        let (coarse, fine) = (tides(180, &body, world), tides(720, &body, world));
        for (lat, lon) in [(0.0, 20.0), (30.0, 60.0), (-40.0, -100.0), (15.0, -27.0)] {
            let (a, b) = (coarse(lat, lon).unwrap(), fine(lat, lon).unwrap());
            assert!((a - b).abs() < 0.25 * b.max(0.3), "{a:.2} and {b:.2} m at {lat}, {lon}");
        }
    }
}
