//! Where generated worlds' heights come from, before erosion: `cargo run --release -p
//! geoforge-elevation --example province_report -- SEED...` (`METHOD=partition` for plates
//! drawn as a partition, `W` the grid's width, 512 by default). Over the seeds' land: each province kind's
//! share, mean height, share of the mean height, convergence rate, crust and block age; how
//! fast the plates move; and the past events per world.

use std::collections::BTreeMap;

use geoforge_body::Archetype;
use geoforge_core::grid::{EquirectGrid, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_elevation::Elevation;
use geoforge_geology::Geology;
use geoforge_products::surface::CrustType;
use geoforge_products::{Generator, Products, RunContext};
use geoforge_tectonics::{PlateMethod, Tectonics, TectonicsParams};

/// Per province kind: land area and its sums of height, convergence rate, crust and block age.
#[derive(Default)]
struct Kind {
    area: f64,
    height: f64,
    rate: f64,
    crust_km: f64,
    block_ma: f64,
}

fn main() {
    let w: u32 = std::env::var("W").ok().and_then(|v| v.parse().ok()).unwrap_or(512);
    let method = if std::env::var("METHOD").as_deref() == Ok("partition") { PlateMethod::Partition } else { PlateMethod::Drift };
    let grid = EquirectGrid::new(w, w / 2).expect("a grid");
    let body = Archetype::Earth.context(Key(1), "Earth");
    let seeds: Vec<u64> = std::env::args().skip(1).filter_map(|a| a.parse().ok()).collect();
    let mut kinds: BTreeMap<String, Kind> = BTreeMap::new();
    let mut events: BTreeMap<String, usize> = BTreeMap::new();
    let (mut land, mut speed2, mut area, mut cont_speed2, mut cont_area) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &seed in &seeds {
        let ctx = RunContext { root_seed: Seed(seed), body: &body, grid: &grid };
        let mut all = Products::new();
        all.extend(Tectonics::run(&ctx, &all, &TectonicsParams { method, ..Default::default() }).expect("tectonics"));
        all.extend(Geology::run(&ctx, &all, &Default::default()).expect("geology"));
        all.extend(Elevation::run(&ctx, &all, &Default::default()).expect("elevation"));
        let (Some(height), Some(prov), Some(plates), Some(crust), Some(thickness), Some(blocks), Some(past)) =
            (all.rough_elevation(), all.provinces(), all.plates(), all.crust_type(), all.crust_thickness(), all.blocks(), all.past_events())
        else {
            continue;
        };
        for e in &past.features {
            let name = format!("{:?}", e.properties.kind);
            *events.entry(name.split([' ', '{']).next().unwrap_or("?").to_string()).or_default() += 1;
        }
        for c in grid.cells() {
            let (i, a, x) = (c as usize, grid.area_sr(c), grid.center(c));
            if let Some(p) = plates.row_at(c) {
                let v = p.velocity_km_per_myr(x, 6371.0).norm() / 10.0;
                (speed2, area) = (speed2 + a * v * v, area + a);
                if crust.values[i] == CrustType::Continental {
                    (cont_speed2, cont_area) = (cont_speed2 + a * v * v, cont_area + a);
                }
            }
            let z = f64::from(height.values[i]);
            if z < 0.0 {
                continue;
            }
            land += a;
            let row = prov.row_at(c);
            let k = kinds.entry(row.map_or("none".into(), |p| format!("{:?}", p.kind))).or_default();
            k.area += a;
            k.height += a * z;
            k.rate += a * row.map_or(0.0, |p| p.convergence_rate_cm_yr);
            k.crust_km += a * f64::from(thickness.values[i]);
            k.block_ma += a * blocks.row_at(c).map_or(0.0, |b| b.age_ma);
        }
    }
    let mut rows: Vec<(String, Kind)> = kinds.into_iter().collect();
    rows.sort_by(|a, b| b.1.area.total_cmp(&a.1.area));
    println!("{method:?}, {} worlds at {w}: land by province (share, mean height, share of the mean, rate, crust, block age)", seeds.len());
    for (name, k) in rows.iter().filter(|(_, k)| k.area > 0.0) {
        let a = k.area;
        println!("  {name:24} {:5.1}%  {:5.0} m  {:4.0} m  {:4.1} cm/yr  {:4.1} km  {:5.0} Ma", 100.0 * a / land, k.height / a, k.height / land, k.rate / a, k.crust_km / a, k.block_ma / a);
    }
    println!("  plates' rms speed {:.2} cm/yr, on continents {:.2}", (speed2 / area).sqrt(), (cont_speed2 / cont_area.max(f64::MIN_POSITIVE)).sqrt());
    println!("  past events a world: {:?}", events.iter().map(|(k, n)| (k.as_str(), (*n as f64 / seeds.len().max(1) as f64 * 10.0).round() / 10.0)).collect::<Vec<_>>());
}
