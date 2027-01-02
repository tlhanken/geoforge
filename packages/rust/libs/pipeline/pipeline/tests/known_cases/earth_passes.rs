//! Known cases, mountain passes: where they are found on Earth's own ground, drawn as finely as a world's, and
//! what is told of them, against 47 that armies, traders and pilgrims took.
//!
//! `cargo test --release --test known_cases earth_passes:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::{Scorecard, at, csv, fixture, grid_of, lat_lon};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid};
use geoforge_core::product::LayerId;
use geoforge_core::shapes::{Field, Partition};
use geoforge_products::surface::{Hauled, Pass};
use geoforge_products::{ProductData, Products};
use std::sync::OnceLock;

/// The air cools by this much for each metre up, °C.
const LAPSE: f32 = 0.006;

/// Earth's heights and relief as finely as a world's (`earth_mountains_2048x1024.png`), its climate as
/// `earth_deposits` has it, cooler the higher a cell is above what that was made for.
fn mountains() -> &'static (AnyGrid, Products) {
    static M: OnceLock<(AnyGrid, Products)> = OnceLock::new();
    M.get_or_init(|| {
        let img = image::open(fixture("earth_mountains_2048x1024.png")).unwrap().to_luma8();
        let (w, h) = (img.width(), img.height() / 2);
        let g = grid_of(w, h);
        let pixel = |c: Cell, below: u32| {
            let (lat, lon) = lat_lon(&g, c);
            f32::from(img.get_pixel(((lon + 180.0) / 360.0 * f64::from(w)) as u32 % w, ((90.0 - lat) / 180.0 * f64::from(h)) as u32 + below).0[0])
        };
        let heights: Vec<f32> = g.cells().map(|c| if pixel(c, 0) > 0.0 { 35.0 * (pixel(c, 0) - 1.0) } else { -1000.0 }).collect();
        let relief = g.cells().map(|c| if pixel(c, h) > 0.0 { (pixel(c, h) / 28.0).exp() } else { 0.0 }).collect();
        let e = earth();
        let coarse = |f: &Field<f32>| -> Vec<f32> { g.cells().map(|c| f.values[e.grid.locate(g.center(c)) as usize]).collect() };
        let made_for = coarse(e.p.elevation().unwrap());
        let warmth = coarse(e.p.temperature().unwrap()).iter().zip(heights.iter().zip(&made_for)).map(|(t, (z, was))| t - LAPSE * (z - was.max(0.0))).collect();
        let mut p = Products::new();
        let field = |v: Vec<f32>| Field::from_values(g.spec(), v);
        p.insert(ProductData::Elevation(field(heights)));
        p.insert(ProductData::Relief(field(relief)));
        p.insert(ProductData::Temperature(field(warmth)));
        p.insert(ProductData::TemperatureRange(field(coarse(e.p.temperature_range().unwrap()))));
        p.insert(ProductData::Precipitation(field(coarse(e.p.precipitation().unwrap()))));
        p.insert(ProductData::PrecipitationWarmShare(field(coarse(e.p.precipitation_warm_share().unwrap()))));
        p.insert(ProductData::Cultures(Partition { owner: Field::filled(g.spec(), 0), table: geoforge_core::shapes::Table::new() }));
        let p = crate::known::run(&e.body, &g, p, &[LayerId::Passes]);
        (g, p)
    })
}

/// A real pass: its name, place, height and, where known, months under snow before ploughs and what was hauled over it.
struct Real {
    name: String,
    at: UnitVec3,
    height_m: f64,
    snow: Option<f64>,
    carts: Option<bool>,
}

fn real() -> Vec<Real> {
    let number = |s: &String| s.parse::<f64>().ok();
    csv("earth_passes.csv")
        .iter()
        .map(|r| Real {
            name: r[0].clone(),
            at: UnitVec3::from_lat_lon(number(&r[1]).unwrap(), number(&r[2]).unwrap()),
            height_m: number(&r[3]).unwrap(),
            snow: number(&r[4]),
            carts: (!r[5].is_empty()).then(|| r[5] == "carts"),
        })
        .collect()
}

fn scorecard() -> Scorecard {
    let (g, p) = mountains();
    let found: Vec<&Pass> = p.passes().unwrap().rows.values().collect();
    let km = |a: UnitVec3, x: &Pass| 6371.0 * a.angle_to(UnitVec3::from_lat_lon(x.lat_deg, x.lon_deg));
    let nearest = |a: UnitVec3| found.iter().map(|x| (km(a, x), *x)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    let share = |v: &[f64], within: f64| v.iter().filter(|d| **d < within).count() as f64 / v.len() as f64;
    let (elevation, relief) = (&p.elevation().unwrap().values, &p.relief().unwrap().values);
    let real = real();
    let (mut off, mut chance, mut snow, mut hauled, mut heights) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for r in &real {
        let (d, x) = nearest(r.at);
        off.push(d);
        let ll = r.at.to_lat_lon();
        // High ground about it, any of which might have been called the pass.
        for (y, e) in (-6..=6).flat_map(|y| (-6..=6).map(move |e| (y, e))) {
            let c = at(g, ll.lat_deg + 0.176 * f64::from(y), ll.lon_deg + 0.176 * f64::from(e) / ll.lat_deg.to_radians().cos());
            if elevation[c as usize] >= 0.0 && relief[c as usize] >= 500.0 {
                chance.push(nearest(g.center(c)).0);
            }
        }
        if d < 60.0 {
            println!("{:<18} {d:3.0} km off: {} ({} m, climb {}), really {} m, snow {:?}, carts {:?}", r.name, x.told(), x.height_m, x.climb_m, r.height_m, r.snow, r.carts);
            heights.push((x.height_m - r.height_m).abs());
            snow.extend(r.snow.map(|s| (f64::from(x.snowed_up), s)));
            hauled.extend(r.carts.map(|c| (x.hauled == Hauled::Carts) == c));
        }
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let middle = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let of = |h: Hauled| found.iter().filter(|x| x.hauled == h).count();
    println!(
        "{} passes: carts {} beasts {} foot {}; {} near; chance within 30/50 km {:.2} {:.2}",
        found.len(),
        of(Hauled::Carts),
        of(Hauled::PackBeasts),
        of(Hauled::OnFoot),
        heights.len(),
        share(&chance, 30.0),
        share(&chance, 50.0)
    );
    let mut s = Scorecard::default();
    s.range("passes", "real passes with one within 50 km", share(&off, 50.0), 0.5..=1.0, "");
    s.range("passes", "the same within 30 km, to ground about them", share(&off, 30.0) / share(&chance, 30.0), 1.5..=9.0, "×");
    s.range("passes", "how far off their heights are, the middle one", middle(heights), 0.0..=600.0, "m");
    let (model, truth): (Vec<f64>, Vec<f64>) = snow.iter().copied().unzip();
    s.range("passes", "months of snow, over the real ones", mean(&model) - mean(&truth), -1.0..=1.0, "");
    s.range("passes", "how far off each is, months", mean(&snow.iter().map(|(a, b)| (a - b).abs()).collect::<Vec<_>>()), 0.0..=2.5, "");
    s.range("passes", "told right whether carts crossed", hauled.iter().filter(|x| **x).count() as f64 / hauled.len() as f64, 0.65..=1.0, "");
    s
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-PASSES-FOUND-004"))]
fn earths_passes_are_found() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_passes");
}
