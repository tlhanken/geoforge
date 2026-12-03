//! Known cases, heights from the crust (proposal 0005, stage 1): Earth's inputs and CRUST1.0's
//! crust thickness go in, and the rough heightmap stands by isostasy. Checked against ETOPO1 on
//! the model's half-degree cells, 60°S–60°N, before erosion.
//!
//! `cargo test --test known_cases earth_crust:: -- --nocapture` prints the scorecard.

use crate::earth_shape::Heights;
use crate::known::{Scorecard, cells_in, mean};
use geoforge_body::Archetype;
use geoforge_core::grid::{AnyGrid, Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::LayerId;
use geoforge_core::shapes::Field;
use geoforge_products::surface::CrustType;
use geoforge_products::{ProductData, Products};
use std::sync::OnceLock;

struct Crust {
    grid: AnyGrid,
    products: Products,
    etopo: Vec<f64>,
    thickness: Vec<f32>,
}

fn crust() -> &'static Crust {
    static C: OnceLock<Crust> = OnceLock::new();
    C.get_or_init(|| {
        let g = crate::known::grid_of(720, 360);
        let (mut inputs, _) = crate::earth_tectonics::inputs(&g);
        let thickness = crate::known::crust_thickness(&g);
        inputs.insert(ProductData::CrustThickness(Field::from_values(g.spec(), thickness.clone())));
        let body = Archetype::Earth.context(Key(1), "Earth");
        let products = crate::known::run(&body, &g, inputs, &[LayerId::Tectonics, LayerId::Geology, LayerId::Elevation]);
        let etopo = crate::known::etopo_fine(&g).into_iter().map(f64::from).collect();
        Crust { grid: g, products, etopo, thickness }
    })
}

/// Why heights stand off their crust's: the mantle's heat, which has no term yet.
const HEAT: &str =
    "the mantle lifts only plume swells (~600 m over ~800 km) and rift axes: hot mantle under wide uplands (thin lithosphere, Africa's superswell) lifts them 1–1.5 km above what their crust holds up";
const SUNK: &str = "a slab sags the ground behind it by 150 m at most: this sits ~400 m below what its crust holds up, over a sinking slab or a cold rift filled with sediment";

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = crust();
        let g = &e.grid;
        let z = crate::known::scalar(&e.products, Products::rough_elevation);
        crate::known::dump("crust_rough_elevation", z.iter().copied());
        let kinds: Vec<CrustType> = e.products.crust_type().unwrap().values.clone();
        let age = crate::known::scalar(&e.products, Products::crust_age);
        let h = Heights { grid: g, model: &z, real: &e.etopo, crust: &kinds, age_ma: &age };
        let mut s = Scorecard::default();
        let all = h.cells(|_| true);
        let land = h.cells(|c| e.etopo[c as usize] >= 0.0);
        s.range("crust", "land and sea where Earth has them, 60°S–60°N", h.share(&all, |c| (z[c as usize] >= 0.0) == (e.etopo[c as usize] >= 0.0)), 0.9..=1.0, "");
        s.range("crust", "skill over flat continents at 400 m, Earth's land", h.skill(&land), 0.3..=1.0, "");
        let corr = {
            let (mx, my) = (mean(g, &land, |c| z[c as usize]), mean(g, &land, |c| e.etopo[c as usize]));
            let cov = mean(g, &land, |c| (z[c as usize] - mx) * (e.etopo[c as usize] - my));
            cov / (mean(g, &land, |c| (z[c as usize] - mx).powi(2)) * mean(g, &land, |c| (e.etopo[c as usize] - my).powi(2))).sqrt()
        };
        s.range("crust", "correlation over land", corr, 0.75..=1.0, "");
        s.range("crust", "overlap of land above 1 km with Earth's", h.overlap(1000.0, &all), 0.45..=1.0, "")
            .gap("most of Earth's 1–2 km uplands stand on hot mantle (the North American west, East and southern Africa, Iran), which has no term yet");
        s.range("crust", "overlap of land above 3 km with Earth's", h.overlap(3000.0, &all), 0.6..=1.0, "");
        let on = |lo: f64, hi: f64, old: bool| -> Vec<Cell> {
            h.cells(|c| kinds[c as usize] == CrustType::Continental && (lo..hi).contains(&f64::from(e.thickness[c as usize])) && (age[c as usize] >= 1500.0) == old)
        };
        let thick = on(60.0, 90.0, false);
        let both = |cells: &[Cell], v: &[f64]| median(cells.iter().map(|&c| v[c as usize]).collect());
        s.range("crust", format!("median height on young crust over 60 km (ETOPO1 {:.0})", both(&thick, &e.etopo)), both(&thick, &z), 3800.0..=5000.0, "m");
        let craton = on(35.0, 45.0, true);
        s.range("crust", format!("median height on old crust of 35–45 km (ETOPO1 {:.0})", both(&craton, &e.etopo)), both(&craton, &z), 0.0..=600.0, "m");
        for (name, lat, lon0, lon1, want, gap) in [
            ("Tibet, 30–35°N 80–95°E", 30.0..=35.0, 80.0, 95.0, 4000.0..=5500.0, None),
            ("central Andes, 15–25°S 70–65°W", -25.0..=-15.0, -70.0, -65.0, 2500.0..=4000.0, None),
            ("Iranian plateau, 30–35°N 52–60°E", 30.0..=35.0, 52.0, 60.0, 800.0..=1800.0, None),
            ("Tian Shan, 40–44°N 74–88°E", 40.0..=44.0, 74.0, 88.0, 1500.0..=2500.0, None),
            ("Rocky Mountains, 38–42°N 110–105°W", 38.0..=42.0, -110.0, -105.0, 1500.0..=3000.0, None),
            ("Mongolian plateau, 44–50°N 95–110°E", 44.0..=50.0, 95.0, 110.0, 800.0..=2500.0, None),
            ("Basin and Range, 37–41°N 119–113°W", 37.0..=41.0, -119.0, -113.0, 1000.0..=2500.0, Some(HEAT)),
            ("Ethiopian highlands, 5–10°N 36–40°E", 5.0..=10.0, 36.0, 40.0, 1000.0..=2600.0, None),
            ("southern Africa, 30–20°S 20–32°E", -30.0..=-20.0, 20.0, 32.0, 700.0..=1600.0, Some(HEAT)),
            ("Canadian Shield, 50–60°N 100–80°W", 50.0..=60.0, -100.0, -80.0, 0.0..=500.0, None),
            ("Siberian craton, 60–70°N 95–115°E", 60.0..=70.0, 95.0, 115.0, 0.0..=700.0, None),
            ("West Siberian plain, 55–65°N 65–80°E", 55.0..=65.0, 65.0, 80.0, -100.0..=300.0, Some(SUNK)),
            ("Amazon basin, 5°S–0 65–55°W", -5.0..=0.0, -65.0, -55.0, 0.0..=300.0, Some(SUNK)),
            ("Sunda shelf, 0–8°N 102–112°E", 0.0..=8.0, 102.0, 112.0, -300.0..=0.0, None),
        ] {
            let cells = cells_in(g, lat, lon0, lon1);
            let (m, r) = (mean(g, &cells, |c| z[c as usize]), mean(g, &cells, |c| e.etopo[c as usize]));
            s.range("crust", format!("{name} (ETOPO1 {r:.0})"), m, want, "m");
            if let Some(why) = gap {
                s.gap(why);
            }
        }
        s
    })
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-005"))]
fn crust_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_crust");
}

#[test]
#[ignore = "known gaps: run with --ignored"]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-004"))]
fn crust_known_gaps() {
    scorecard().assert_gaps();
}
