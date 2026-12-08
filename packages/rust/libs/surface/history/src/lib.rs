//! A world's past: events on today's map ([`PastEvents`]) and the fields compiled from them.
//!
//! Events stay where their ground is now. [`thermotectonic_age`] compiles them into when each
//! cell's lithosphere was last heated or reworked; nothing downstream reads the events.

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::shapes::Partition;
use geoforge_products::history::{EventKind, Geometry, PastEvent, PastEvents, Side};
use geoforge_products::surface::{Block, BlockKind, CrustType};
use geoforge_surface_common::easing::smoothstep;

/// An event's heat fades over this distance past its edge, km: about a lithosphere's
/// thickness, so heated ground grades into cold rather than stepping.
pub const HEAT_EDGE_KM: f64 = 200.0;
/// Continental crust in no block is this old, Ma (the elevation layer's default too).
pub const UNBLOCKED_AGE_MA: f64 = 500.0;

/// The ground the past is compiled onto.
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub crust: &'a [CrustType],
    /// Ocean floor's age, Ma; zero where none is given.
    pub crust_age: Option<&'a [f32]>,
    pub blocks: Option<&'a Partition<Block>>,
}

/// When each cell's lithosphere was last heated or reworked, Ma: the youngest event covering
/// it, blended into the ground around over [`HEAT_EDGE_KM`] past the event's edge, and its
/// block's age where no event reaches. Cratons keep their block's age; ocean floor carries
/// its crust's age.
#[must_use]
pub fn thermotectonic_age(ground: &Ground<'_>, past: &PastEvents) -> Vec<f32> {
    let footprints: Vec<Footprint> = past.features.iter().filter_map(|e| Footprint::of(e, ground.radius_km)).collect();
    let edge = HEAT_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .map(|c| {
            let i = c as usize;
            if ground.crust[i] == CrustType::Oceanic {
                return ground.crust_age.map_or(0.0, |a| a[i]);
            }
            let block = ground.blocks.and_then(|b| b.row_at(c));
            let own = block.map_or(UNBLOCKED_AGE_MA, |b| b.age_ma);
            if block.is_some_and(|b| b.kind == BlockKind::Craton) {
                return own as f32;
            }
            let p = ground.grid.center(c);
            let age = footprints.iter().filter_map(|f| f.outside(p).map(|d| f.age + (own - f.age) * smoothstep(0.0, edge, d))).fold(own, f64::min);
            age as f32
        })
        .collect()
}

/// Where an event heats, and when.
struct Footprint {
    age: f64,
    shape: Shape,
}

enum Shape {
    /// Inside the outer ring and out of the holes.
    Area(Vec<Vec<UnitVec3>>),
    /// Within `half` (radians) of a point or line.
    Near(Vec<UnitVec3>, f64),
    /// On one side of a line, within `reach` (radians).
    Beside(Vec<UnitVec3>, Side, f64),
}

impl Footprint {
    fn of(e: &PastEvent, radius_km: f64) -> Option<Self> {
        let pt = |c: &[f64; 2]| UnitVec3::from_lat_lon(c[1], c[0]);
        let line = |cs: &[[f64; 2]]| cs.iter().map(pt).collect::<Vec<_>>();
        let rad = |km: f64| km / radius_km;
        let age = e.properties.kind.heated_ma();
        let shape = match (&e.geometry, &e.properties.kind) {
            (Geometry::Polygon { coordinates }, _) => Shape::Area(coordinates.iter().map(|r| line(r)).collect()),
            (Geometry::LineString { coordinates }, EventKind::Subduction { upper, reach_km, .. }) => Shape::Beside(line(coordinates), *upper, rad(*reach_km)),
            (Geometry::LineString { coordinates }, EventKind::Collision { width_km, .. } | EventKind::Rift { width_km, .. }) => Shape::Near(line(coordinates), rad(width_km / 2.0)),
            (Geometry::Point { coordinates }, EventKind::PlumeHead { radius_km, .. }) => Shape::Near(vec![pt(coordinates)], rad(*radius_km)),
            _ => return None,
        };
        Some(Self { age, shape })
    }

    /// How far (radians) `p` lies outside the footprint: zero inside, `None` where the event
    /// does not reach at all (the far side of a subduction line).
    fn outside(&self, p: UnitVec3) -> Option<f64> {
        match &self.shape {
            Shape::Area(rings) => {
                let inside = rings.first().is_some_and(|r| winds(r, p)) && !rings[1..].iter().any(|r| winds(r, p));
                Some(if inside { 0.0 } else { rings.iter().map(|r| ring_distance(r, p)).fold(f64::INFINITY, f64::min) })
            }
            Shape::Near(pts, half) => Some((nearest(pts, p).0 - half).max(0.0)),
            Shape::Beside(pts, side, reach) => {
                let (d, left) = nearest(pts, p);
                (left == (*side == Side::Left)).then_some((d - reach).max(0.0))
            }
        }
    }
}

/// Whether the closed ring winds around `p` (its angles about `p` sum to a full turn).
fn winds(ring: &[UnitVec3], p: UnitVec3) -> bool {
    let pv = p.v();
    let turn: f64 = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(a, b)| {
            let (a, b) = (a.v(), b.v());
            pv.dot(a.cross(b)).atan2(a.dot(b) - pv.dot(a) * pv.dot(b))
        })
        .sum();
    turn.abs() > std::f64::consts::PI
}

fn ring_distance(ring: &[UnitVec3], p: UnitVec3) -> f64 {
    let mut closed = ring.to_vec();
    closed.extend(ring.first().copied());
    nearest(&closed, p).0
}

/// The angle (radians) from `p` to the nearest point of the line through `pts`, and whether
/// `p` lies left of the line there, looking along it.
fn nearest(pts: &[UnitVec3], p: UnitVec3) -> (f64, bool) {
    if pts.len() == 1 {
        return (pts[0].angle_to(p), true);
    }
    pts.windows(2).map(|w| to_segment(w[0], w[1], p)).fold((f64::INFINITY, true), |best, s| if s.0 < best.0 { s } else { best })
}

/// The angle from `p` to the great-circle arc from `a` to `b`, and whether `p` lies left of it.
fn to_segment(a: UnitVec3, b: UnitVec3, p: UnitVec3) -> (f64, bool) {
    let Some(n) = a.v().cross(b.v()).normalized() else {
        return (a.angle_to(p), true);
    };
    let s = p.v().dot(n.v());
    let foot = (p.v() - n.v() * s).normalized();
    let within = foot.is_some_and(|q| a.v().cross(q.v()).dot(n.v()) >= 0.0 && q.v().cross(b.v()).dot(n.v()) >= 0.0);
    let d = if within { s.abs().clamp(0.0, 1.0).asin() } else { a.angle_to(p).min(b.angle_to(p)) };
    (d, s > 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::{AnyGrid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::history::EventProperties;

    const R: f64 = 6371.0;

    /// A continent on a 1° grid, west of 0° a craton (2500 Ma) and east a terrane (1000 Ma),
    /// with ocean floor (80 Ma) south of 30°S.
    struct World {
        grid: AnyGrid,
        crust: Vec<CrustType>,
        age: Vec<f32>,
        blocks: Partition<Block>,
    }

    fn world() -> World {
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ll: Vec<_> = grid.cells().map(|c| grid.center(c).to_lat_lon()).collect();
        let crust = ll.iter().map(|l| if l.lat_deg < -30.0 { CrustType::Oceanic } else { CrustType::Continental }).collect();
        let mut table = Table::new();
        table.insert(Key(1), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 });
        table.insert(Key(2), Block { kind: BlockKind::Terrane, age_ma: 1000.0, strength: 0.5 });
        let owner = ll
            .iter()
            .map(|l| {
                if l.lat_deg < -30.0 {
                    0
                } else if l.lon_deg < 0.0 {
                    1
                } else {
                    2
                }
            })
            .collect();
        let blocks = Partition { owner: Field::from_values(grid.spec(), owner), table };
        World { age: vec![80.0; grid.len()], grid, crust, blocks }
    }

    impl World {
        fn compile(&self, events: Vec<PastEvent>) -> Vec<f32> {
            let ground = Ground { grid: &self.grid, radius_km: R, crust: &self.crust, crust_age: Some(&self.age), blocks: Some(&self.blocks) };
            thermotectonic_age(&ground, &PastEvents { features: events })
        }
        fn at(&self, ages: &[f32], lat: f64, lon: f64) -> f64 {
            f64::from(ages[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize])
        }
    }

    fn event(geometry: Geometry, kind: EventKind) -> PastEvent {
        PastEvent { geometry, properties: EventProperties { name: String::new(), kind } }
    }

    fn plume(lat: f64, lon: f64, age_ma: f64, radius_km: f64) -> PastEvent {
        event(Geometry::Point { coordinates: [lon, lat] }, EventKind::PlumeHead { age_ma, radius_km, added_km: 0.0 })
    }

    /// The point `km` north of (lat, lon).
    fn north(lat: f64, km: f64) -> f64 {
        lat + (km / R).to_degrees()
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-001"))]
    fn the_past_is_geojson() {
        let text = r#"{"type": "FeatureCollection", "features": [
            {"type": "Feature", "geometry": {"type": "LineString", "coordinates": [[-124, 40], [-117, 32]]},
             "properties": {"name": "Farallon", "kind": "subduction", "from_ma": 80, "to_ma": 20, "upper": "left", "reach_km": 1500}},
            {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [10, 0], [10, 10], [0, 0]]]},
             "properties": {"kind": "rift", "age_ma": 30, "beta": 1.5}}]}"#;
        let past: PastEvents = serde_json::from_str(text).unwrap();
        assert_eq!(past.features.len(), 2);
        assert_eq!(past.features[0].properties.name, "Farallon");
        assert!(matches!(past.features[0].properties.kind, EventKind::Subduction { upper: Side::Left, .. }));
        assert!(matches!(past.features[1].properties.kind, EventKind::Rift { failed: false, .. }));
        let back = serde_json::to_value(&past).unwrap();
        assert_eq!(back["type"], "FeatureCollection");
        assert_eq!(back["features"][0]["type"], "Feature");
        assert_eq!(back["features"][0]["geometry"]["type"], "LineString");
        assert_eq!(back["features"][0]["properties"]["kind"], "subduction");
        assert_eq!(serde_json::from_value::<PastEvents>(back).unwrap(), past);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-002"))]
    fn the_youngest_event_sets_the_age() {
        let w = world();
        let ages = w.compile(vec![plume(20.0, 40.0, 100.0, 800.0), plume(20.0, 40.0, 30.0, 400.0)]);
        assert!((w.at(&ages, 20.0, 40.0) - 30.0).abs() < 1e-3, "{}", w.at(&ages, 20.0, 40.0));
        assert!((w.at(&ages, north(20.0, 600.0), 40.0) - 100.0).abs() < 1e-3, "beyond the young head");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-003"))]
    fn without_events_lithosphere_is_as_old_as_its_block() {
        let w = world();
        let ages = w.compile(Vec::new());
        assert_eq!(w.at(&ages, 20.0, 40.0), 1000.0);
        assert_eq!(w.at(&ages, 20.0, -40.0), 2500.0);
        assert_eq!(w.at(&ages, -50.0, 40.0), 80.0, "ocean floor carries its crust's age");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-004"))]
    fn heat_fades_past_an_events_edge() {
        let w = world();
        // On cell centres, a degree (~111 km) apart.
        let ages = w.compile(vec![plume(0.5, 40.5, 30.0, 300.0)]);
        let at = |deg: f64| w.at(&ages, 0.5 + deg, 40.5);
        assert!((at(2.0) - 30.0).abs() < 1e-3, "inside {}", at(2.0));
        let (near, far) = (at(3.0), at(4.0));
        assert!(30.0 < near && near < far && far < 1000.0, "{near} {far}");
        assert_eq!(at(5.0), 1000.0, "past the edge");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-005"))]
    fn cratons_keep_their_age() {
        let w = world();
        let ages = w.compile(vec![plume(20.0, 0.0, 30.0, 1500.0)]);
        assert_eq!(w.at(&ages, 20.0, -5.0), 2500.0);
        assert!((w.at(&ages, 20.0, 5.0) - 30.0).abs() < 1e-3);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-006"))]
    fn subduction_heats_its_upper_plate() {
        let w = world();
        let trench = Geometry::LineString { coordinates: vec![[20.0, 0.0], [60.0, 0.0]] };
        let ages = w.compile(vec![event(trench, EventKind::Subduction { from_ma: 80.0, to_ma: 20.0, upper: Side::Left, reach_km: 1000.0 })]);
        assert!((w.at(&ages, north(0.0, 800.0), 40.0) - 20.0).abs() < 1e-3, "north, the upper plate, within reach");
        assert_eq!(w.at(&ages, north(0.0, -800.0), 40.0), 1000.0, "south, the plate that went down");
        assert_eq!(w.at(&ages, north(0.0, 1000.0 + HEAT_EDGE_KM + 60.0), 40.0), 1000.0, "beyond the reach");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-002"))]
    fn areas_heat_inside_their_ring() {
        let w = world();
        let ring = vec![vec![[20.0, 10.0], [60.0, 10.0], [60.0, 30.0], [20.0, 30.0]]];
        let ages = w.compile(vec![event(Geometry::Polygon { coordinates: ring }, EventKind::Rift { age_ma: 40.0, beta: 1.5, failed: true, width_km: 0.0 })]);
        assert!((w.at(&ages, 20.0, 40.0) - 40.0).abs() < 1e-3);
        assert_eq!(w.at(&ages, 0.0, 40.0), 1000.0);
    }
}
