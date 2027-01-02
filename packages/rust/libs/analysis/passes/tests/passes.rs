//! Passes over a ridge set by hand, between two plains.

use geoforge_body::Archetype;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_passes::divide::Between;
use geoforge_passes::{Passes, PassesParams, walls};
use geoforge_products::surface::{Hauled, Pass};
use geoforge_products::{Generator, ProductData, Products, RunContext};

const RADIUS_KM: f64 = 6371.0;

fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 1440, height: 720 }.build().unwrap()
}

/// The saddles of a ridge: latitude, height and relief of each.
type Saddles<'a> = &'a [(f64, f32, f32)];

/// A plain 100 m high with a ridge along the prime meridian, a degree and a half wide, to `reach` degrees north and
/// south of the equator, 4000 m high with 2600 m of relief but for its `saddles`; all of it at 10 °C at the
/// plain's height, with summers and winters.
fn world(g: &AnyGrid, reach: f64, saddles: Saddles) -> Products {
    let ground = |c: Cell| {
        let at = g.center(c).to_lat_lon();
        if at.lon_deg.abs() > 0.75 || at.lat_deg.abs() > reach {
            return (100.0, 20.0);
        }
        saddles.iter().find(|s| (s.0 - at.lat_deg).abs() < 0.2).map_or((4000.0, 2600.0), |s| (s.1, s.2))
    };
    let of = |f: &dyn Fn(Cell) -> f32| Field::from_values(g.spec(), g.cells().map(f).collect());
    let mut p = Products::new();
    p.insert(ProductData::Elevation(of(&|c| ground(c).0)));
    p.insert(ProductData::Relief(of(&|c| ground(c).1)));
    p.insert(ProductData::Temperature(of(&|c| 10.0 - 0.006 * ground(c).0)));
    p.insert(ProductData::TemperatureRange(of(&|_| 20.0)));
    p.insert(ProductData::Precipitation(of(&|_| 1500.0)));
    p.insert(ProductData::PrecipitationWarmShare(of(&|_| 0.5)));
    p.insert(ProductData::Cultures(Partition { owner: of_none(g), table: Table::new() }));
    p
}

fn of_none(g: &AnyGrid) -> Field<u32> {
    Field::filled(g.spec(), 0)
}

fn made(g: &AnyGrid, p: &Products) -> Products {
    let body = Archetype::Earth.context(Key(1), "Earth");
    Passes::run(&RunContext { root_seed: Seed(3), body: &body, grid: g }, p, &PassesParams::default()).unwrap()
}

/// The pass over the equator, if there is one.
fn over_the_middle(p: &Products) -> Option<&Pass> {
    p.passes().unwrap().rows.values().find(|x| x.lat_deg.abs() < 0.3)
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-001"))]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-006"))]
fn a_pass_lies_at_the_saddle_between_two_valleys() {
    let g = grid();
    let world = world(&g, 12.0, &[(0.0, 1500.0, 800.0)]);
    let p = made(&g, &world);
    assert_eq!(p, made(&g, &world), "the same each time");
    let pass = over_the_middle(&p).unwrap();
    assert!(pass.lon_deg.abs() < 0.75);
    let [a, b] = pass.joins.map(|f| f[1]);
    assert!(a * b < 0.0 && a.abs().min(b.abs()) > 0.75, "a valley on each side: {:?}", pass.joins);
    let all: Vec<&Pass> = p.passes().unwrap().rows.values().collect();
    let at = |x: &Pass| UnitVec3::from_lat_lon(x.lat_deg, x.lon_deg);
    for (i, x) in all.iter().enumerate() {
        for y in &all[..i] {
            assert!(at(x).angle_to(at(y)) * RADIUS_KM > 55.0, "{x:?} and {y:?}");
            assert_ne!(x.name, y.name);
        }
    }
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-002"))]
fn a_ridge_one_walks_round_has_no_pass() {
    let g = grid();
    assert!(made(&g, &world(&g, 0.4, &[])).passes().unwrap().is_empty());
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-003"))]
fn a_pass_tells_its_height_its_snow_and_what_goes_over() {
    let g = grid();
    let low = made(&g, &world(&g, 12.0, &[(0.0, 900.0, 500.0)]));
    let low = over_the_middle(&low).unwrap();
    assert_eq!(low.height_m, 900.0);
    // From the floor of the plain, 91 m, to that of the saddle.
    assert_eq!(low.climb_m, 580.0);
    let high = made(&g, &world(&g, 12.0, &[(0.0, 2600.0, 1400.0)]));
    let high = over_the_middle(&high).unwrap();
    assert!(low.snowed_up < high.snowed_up && high.snowed_up < 12, "{low:?} {high:?}");
    assert!(low.hauled <= high.hauled && high.hauled == Hauled::PackBeasts, "{low:?} {high:?}");
    assert!(high.told().contains("2600 m high: pack beasts can cross, and no carts; snow closes it for"), "{}", high.told());
}

/// A pass set by hand stands, and no other is found.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-005"))]
fn passes_set_by_hand_stand() {
    let g = grid();
    let mut p = world(&g, 12.0, &[(0.0, 1500.0, 800.0)]);
    p.insert(ProductData::Passes(Table::new()));
    assert!(made(&g, &p).passes().is_none());
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-WALLS-001"))]
fn a_ridge_is_closed_but_at_its_pass() {
    let g = grid();
    let mut p = world(&g, 12.0, &[(0.0, 1500.0, 800.0)]);
    let found = made(&g, &p);
    let mut one = found.passes().unwrap().clone();
    one.rows.retain(|_, x| x.lat_deg.abs() < 0.3);
    p.insert(ProductData::Passes(one));
    let walls = walls(&p, &g, RADIUS_KM).unwrap();
    // What a row of cells from one plain to the other goes through.
    let row = |lat: f64| {
        let cells: Vec<Cell> = (-8..=8).map(|i| g.locate(UnitVec3::from_lat_lon(lat, 0.125 + 0.25 * f64::from(i)))).collect();
        let met: Vec<Between> = cells.windows(2).map(|w| walls.between(w[0], w[1])).filter(|b| *b != Between::Nothing).collect();
        (met, cells.windows(2).map(|w| walls.toll_km(w[0], w[1])).sum::<f64>())
    };
    assert_eq!(row(0.125), (vec![Between::Pass], 0.0));
    assert_eq!(row(0.625), (vec![Between::Wall], 200.0));
    assert_eq!(row(8.125), (vec![], 0.0), "nothing is said of it far from a pass");
}
