//! Earth's tides, from its real sea floor, its Moon and its Sun, against ports' spring ranges.

use crate::known::{self, Scorecard};
use geoforge_body::Archetype;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;

/// The American Cyclopaedia's "Tide Table for some of the Principal Ports and Headlands of the World"
/// (1873–76): name, latitude, longitude and rise at the springs, feet (the middle where it gives two). Ports up
/// rivers and in harbours far inside a coast are left out.
#[rustfmt::skip]
const PORTS: &[(&str, f64, f64, f64)] = &[
    ("Simons Bay", -34.2, 18.4, 5.25),
    ("St Helena", -15.9, -5.7, 3.0),
    ("Luanda", -8.8, 13.2, 5.0),
    ("Sierra Leone", 8.5, -13.3, 8.0),
    ("Cape Verde", 14.7, -17.5, 5.0),
    ("Gibraltar", 36.1, -5.4, 3.5),
    ("Faial", 38.5, -28.6, 4.0),
    ("Finisterre", 42.9, -9.3, 15.0),
    ("Brest", 48.4, -4.5, 19.0),
    ("Cherbourg", 49.7, -1.6, 17.0),
    ("Le Havre", 49.5, 0.1, 22.0),
    ("Calais", 51.0, 1.8, 19.5),
    ("Dover", 51.1, 1.3, 18.25),
    ("Plymouth", 50.3, -4.1, 15.5),
    ("Scilly", 49.9, -6.3, 16.0),
    ("Liverpool", 53.4, -3.1, 26.0),
    ("Stromness", 58.96, -3.3, 10.0),
    ("Aberdeen", 57.1, -2.1, 12.0),
    ("Cape Clear", 51.4, -9.5, 9.0),
    ("Cork", 51.8, -8.3, 12.75),
    ("Dublin", 53.3, -6.1, 13.0),
    ("Galway", 53.2, -9.1, 14.75),
    ("Ostend", 51.2, 2.9, 19.0),
    ("Texel", 53.0, 4.7, 4.0),
    ("Heligoland", 54.2, 7.9, 9.5),
    ("Lofoten", 68.2, 14.0, 9.0),
    ("Cape Horn Is", -55.8, -67.5, 8.5),
    ("Santa Cruz", -50.1, -68.3, 40.0),
    ("Rio", -23.0, -43.1, 4.0),
    ("Sao Roque", -5.5, -35.2, 9.0),
    ("Maranhao", -2.4, -44.2, 17.5),
    ("Cartagena", 10.4, -75.6, 1.5),
    ("Bermuda", 32.3, -64.8, 4.0),
    ("Vera Cruz", 19.2, -96.1, 2.0),
    ("Cape Sable", 43.4, -65.6, 9.0),
    ("Halifax", 44.6, -63.5, 6.0),
    ("St Johns NL", 47.6, -52.6, 7.0),
    ("Upernavik", 72.8, -56.2, 8.0),
    ("Mozambique", -15.0, 40.8, 12.0),
    ("Suez", 29.8, 32.5, 6.0),
    ("Surat", 21.1, 72.6, 19.0),
    ("Bombay", 18.9, 72.8, 14.5),
    ("Maldives", 4.2, 73.5, 4.0),
    ("Trincomalee", 8.6, 81.3, 2.0),
    ("Madras", 13.1, 80.3, 3.5),
    ("Singapore", 1.2, 103.9, 10.0),
    ("Batavia", -6.1, 106.8, 2.0),
    ("Nagasaki", 32.7, 129.8, 6.25),
    ("Sydney", -33.9, 151.3, 4.75),
    ("Tahiti", -17.5, -149.5, 1.0),
    ("Honolulu", 21.3, -157.9, 2.0),
    ("Cabo Virgenes", -52.3, -68.3, 39.0),
    ("Valparaiso", -33.0, -71.7, 5.0),
    ("Callao", -12.1, -77.2, 4.0),
    ("Panama", 8.9, -79.5, 18.5),
    ("La Union", 13.2, -87.8, 10.75),
    ("Mazatlan", 23.2, -106.4, 7.0),
];

fn scorecard() -> Scorecard {
    let g = known::grid_of(720, 360);
    let heights = known::etopo_fine(&g);
    let range = geoforge_tides::spring_range_m(&g, &heights, &Archetype::Earth.context(Key(1), "Earth"));
    known::dump("tides", range.iter().map(|r| r.unwrap_or(0.0)));
    let sea: Vec<Cell> = g.cells().filter(|&c| range[c as usize].is_some()).collect();
    // Each port's nearest sea, against what was seen there, m.
    let ports: Vec<(f64, f64)> = PORTS
        .iter()
        .map(|&(name, lat, lon, feet)| {
            let at = UnitVec3::from_lat_lon(lat, lon);
            let near = *sea.iter().min_by(|&&a, &&b| g.center(a).angle_to(at).total_cmp(&g.center(b).angle_to(at))).unwrap();
            let (told, seen) = (range[near as usize].unwrap(), feet * 0.3048);
            println!("{name:16} {told:5.2} m, seen {seen:5.2}");
            (told, seen)
        })
        .collect();
    let n = ports.len() as f64;
    let mean = |f: &dyn Fn(f64, f64) -> f64| ports.iter().map(|&(a, b)| f(a, b)).sum::<f64>() / n;
    let mut s = Scorecard::default();
    // Tides under 0.3 m apart are told, however small.
    s.range("tides", "ports told within a factor of two, share", mean(&|a, b| f64::from(u8::from((a - b).abs() < 0.3 || (a / b).ln().abs() < 2f64.ln()))), 0.7..=1.0, "");
    let (ma, mb) = (mean(&|a, _| a), mean(&|_, b| b));
    let together = mean(&|a, b| (a - ma) * (b - mb)) / (mean(&|a, _| (a - ma).powi(2)) * mean(&|_, b| (b - mb).powi(2))).sqrt();
    s.range("tides", "correlation over the ports", together, 0.7..=1.0, "");
    s.range("tides", format!("mean over the ports (seen {mb:.2} m)"), ma, 0.7 * mb..=1.3 * mb, "m");
    s
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-TIDES-RANGE-006"))]
fn tides_of_earth_at_its_ports() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_tides");
}
