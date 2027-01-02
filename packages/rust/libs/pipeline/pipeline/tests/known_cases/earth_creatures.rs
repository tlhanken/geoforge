//! Known cases, animals: Earth's kinds set down where each lived, or began, on `earth_deposits`'
//! Earth, and where they come to checked against where they lived before people drove them out.
//!
//! `cargo test --release --test known_cases earth_creatures:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::{Scorecard, fixture};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::seed::Seed;
use geoforge_creatures::{CreaturesParams, Living, key_of, live};
use geoforge_products::RunContext;
use std::collections::BTreeMap;
use std::sync::OnceLock;

const GAPS: &[(&str, &str)] = &[];

/// Lines of a fixture, its first one apart.
fn lines(name: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let text = std::fs::read_to_string(fixture(name)).unwrap();
    let mut rows = text.lines().map(|l| l.split(',').map(String::from).collect::<Vec<_>>());
    (rows.next().unwrap(), rows.collect())
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let homes: BTreeMap<String, [f64; 2]> = lines("earth_creature_homes.csv").1.into_iter().map(|r| (r[0].clone(), [r[1].parse().unwrap(), r[2].parse().unwrap()])).collect();
        let ctx = RunContext { root_seed: Seed(1), body: &e.body, grid: &e.grid };
        let t = std::time::Instant::now();
        let creatures = live(&ctx, &e.p, &CreaturesParams::default(), &homes).unwrap();
        println!("made in {:?}", t.elapsed());
        let living = Living::of(&e.p, &e.grid, &e.body).unwrap();
        let score = |file: &str| {
            let (head, rows) = lines(file);
            // Each place is the seven cells by seven about it.
            let places: Vec<(&str, Vec<Cell>)> = head[1..]
                .iter()
                .map(|p| {
                    let mut w = p.split(' ');
                    let (name, lat, lon): (&str, f64, f64) = (w.next().unwrap(), w.next().unwrap().parse().unwrap(), w.next().unwrap().parse().unwrap());
                    let about = |d: i32| f64::from(d) * 0.5;
                    (
                        name,
                        (-3..=3)
                            .flat_map(|y| (-3..=3).map(move |x| (y, x)))
                            .map(|(y, x)| geoforge_core::geom::UnitVec3::from_lat_lon(lat + about(y), lon + about(x)))
                            .map(|v| e.grid.locate(v))
                            .collect(),
                    )
                })
                .collect();
            let (mut there, mut away) = ([0.0, 0.0], [0.0, 0.0]);
            for row in &rows {
                let map = living.everywhere(creatures.get(key_of(&row[0])).unwrap());
                let (mut missing, mut wrong) = (Vec::new(), Vec::new());
                for ((name, cells), truth) in places.iter().zip(&row[1..]).filter(|(_, truth)| *truth != "-") {
                    let found = cells.iter().any(|&c| map[c as usize].is_some());
                    let (side, list) = if truth == "1" { (&mut there, &mut missing) } else { (&mut away, &mut wrong) };
                    side[1] += 1.0;
                    if found == (truth == "1") { side[0] += 1.0 } else { list.push(*name) }
                }
                println!("{:<18} missing {missing:?} wrongly {wrong:?}", row[0]);
            }
            let share = |[right, all]: [f64; 2]| 100.0 * right / all;
            [share(there), share(away)]
        };
        let (land, sea) = (score("earth_creatures.csv"), score("earth_sea_creatures.csv"));
        let mut s = Scorecard::default();
        s.range("animals", "Places where a kind lived that it comes to", land[0], 80.0..=100.0, "%").gap_if_listed("there", GAPS);
        s.range("animals", "Places where it did not that it keeps out of", land[1], 90.0..=100.0, "%").gap_if_listed("away", GAPS);
        s.range("seas", "Places where a kind lived that it comes to", sea[0], 75.0..=100.0, "%").gap_if_listed("sea there", GAPS);
        s.range("seas", "Places where it did not that it keeps out of", sea[1], 85.0..=100.0, "%").gap_if_listed("sea away", GAPS);
        s
    })
}

#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-RANGES-007"))]
fn creatures_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_creatures");
}
