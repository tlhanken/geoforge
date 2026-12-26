//! Known cases, deposits: Earth's plates, old blocks and hotspots make its geology, its real
//! heights its climate and rivers, and each kind of deposit is rated. Checked against where
//! its great deposits lie (`earth_deposits.csv`, placed to a tenth of a degree or so).
//!
//! A half-degree cell holds one rock, drawn from its province's mix, so a deposit is looked for
//! within 300 km: its score is the share of land whose surroundings rate lower. Chance is 0.5.
//! What a draw of the rocks happens to put beside a deposit is luck: the score is the mean of
//! [`DRAWS`] worlds' geology on the same plates.
//!
//! `cargo test --test known_cases earth_deposits:: -- --nocapture` prints the scorecard.

use crate::known::Scorecard;
use geoforge_analysis::ground::Ground;
use geoforge_body::{Archetype, BodyContext};
use geoforge_core::grid::{AnyGrid, Cell, Grid, cells_within};
use geoforge_core::key::Key;
use geoforge_core::product::LayerId as L;
use geoforge_core::shapes::Field;
use geoforge_deposits::{Deposit, prospectivity};
use geoforge_products::{ProductData, Products};
use std::sync::OnceLock;

/// How far round a deposit its ground is rated, km.
const ROUND_KM: f64 = 300.0;

/// How many draws of Earth's geology the scores are the mean of.
const DRAWS: u64 = 5;

/// Kinds whose great deposits do not stand out.
const GAPS: &[(&str, &str)] = &[
    ("lead_zinc_silver", "Missouri, northern Alaska and Mexico, where Earth has shelf limestone and old rifts, are given bare shield"),
    ("toolstone", "the chalk of England and Belgium is given bare shield; Yellowstone has no young lava"),
    ("nickel_chromium_platinum", "New Caledonia and Sulawesi have no slab of ocean floor thrust over them"),
    ("coal", "0.55: Witbank, the Bowen Basin and Kuznetsk rate 0.3–0.4"),
    ("gold", "0.50, no better than chance: Carlin and Muruntau rate a third, Obuasi and Timmins half"),
    ("potash", "0.47: Saskatchewan, Solikamsk and Soligorsk, salts of old seas on plains wet today, rate 0.3–0.4"),
    ("sulfur", "0.55: volcanoes' rates 0.7–0.9; Sicily's, Poland's and the Gulf Coast's, made from gypsum, a third"),
    ("tin", "0.57: the Kinta Valley rates 0.25, Cornwall and the Ore Mountains half"),
    ("uranium", "0.56: Grants rates a third, Rossing, Jabiluka and Olympic Dam half"),
    ("lithium", "Greenbushes lies under rift fill and Nevada's basins drain to the sea"),
];

/// Earth at half a degree, with everything the analyses read.
pub struct Earth {
    pub grid: AnyGrid,
    pub body: BodyContext,
    pub p: Products,
}

pub fn earth() -> &'static Earth {
    static E: OnceLock<Earth> = OnceLock::new();
    E.get_or_init(|| {
        let g = crate::known::grid_of(720, 360);
        let (inputs, _) = crate::earth_tectonics::inputs(&g);
        let body = Archetype::Earth.context(Key(1), "Earth");
        let mut p = crate::known::run(&body, &g, inputs, &[L::Tectonics, L::Geology]);
        let heights = crate::known::etopo_fine(&g);
        p.insert(crate::known::elevation_product(&g, heights.clone()));
        p.insert(crate::known::rough_elevation_product(&g, heights));
        p.insert(ProductData::Relief(Field::from_values(g.spec(), crate::known::relief(&g).into_iter().map(|r| r as f32).collect())));
        let p = crate::known::run(&body, &g, p, &[L::Circulation, L::Climate, L::Hydrology, L::Biomes]);
        Earth { grid: g, body, p }
    })
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let Earth { grid: g, body, p } = earth();
        let drawn: Vec<Products> = (1..=DRAWS)
            .map(|seed| {
                let mut drawn = p.clone();
                drawn.extend(crate::known::run_seeded(seed, body, g, crate::earth_tectonics::inputs(g).0, &[L::Tectonics, L::Geology]));
                drawn
            })
            .collect();
        let grounds: Vec<Ground> = drawn.iter().map(|p| Ground::read(p, g, body).unwrap()).collect();
        let ground = &grounds[0];
        let r = ROUND_KM / ground.radius_km;
        let round: Vec<(Cell, Vec<Cell>)> = g.cells().filter(|&c| !ground.sea[c as usize] && c % 7 == 0).map(|c| (c, cells_within(g, &[c], r, |_| true))).collect();
        let listed = crate::known::csv("earth_deposits.csv");
        let mut s = Scorecard::default();
        for kind in Deposit::ALL {
            let rated: Vec<Vec<f64>> = grounds.iter().map(|ground| prospectivity(ground, kind)).collect();
            let spots: Vec<(&str, Vec<Cell>)> = listed
                .iter()
                .filter(|row| row[0] == kind.slug())
                .map(|row| (row[1].as_str(), cells_within(g, &[crate::known::at(g, row[2].parse().unwrap(), row[3].parse().unwrap())], r, |_| true)))
                .collect();
            // Each deposit's score in each draw.
            let scores: Vec<Vec<f64>> = rated
                .iter()
                .map(|lambda| {
                    let mean = |cells: &[Cell]| crate::known::mean(g, cells, |c| lambda[c as usize]);
                    let mut land: Vec<f64> = round.iter().map(|(_, near)| mean(near)).collect();
                    land.sort_by(f64::total_cmp);
                    let score = |v: f64| (land.partition_point(|&x| x < v) + land.partition_point(|&x| x <= v)) as f64 / (2 * land.len()) as f64;
                    spots.iter().map(|(_, near)| score(mean(near))).collect()
                })
                .collect();
            let great: Vec<(&str, f64)> = spots.iter().enumerate().map(|(k, (name, _))| (*name, scores.iter().map(|s| s[k]).sum::<f64>() / scores.len() as f64)).collect();
            let lambda = &rated[0];
            let expected: f64 = g.cells().map(|c| lambda[c as usize] * ground.area_km2(c as usize) / 1e4).sum();
            println!("{:26} {expected:6.0} on Earth  {}", kind.slug(), great.iter().map(|(n, v)| format!("{n} {v:.2}")).collect::<Vec<_>>().join(", "));
            s.range("deposits", format!("{}: land rated below its great deposits", kind.name()), great.iter().map(|g| g.1).sum::<f64>() / great.len() as f64, 0.6..=1.0, "")
                .gap_if_listed(kind.slug(), GAPS);
        }
        s
    })
}

/// Earth's great deposits lie on ground rated above most land.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-DEPOSITS-KINDS-003"))]
fn deposits_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_deposits");
}

/// The kinds whose great deposits the ground does not yet show; asserts them all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("ANALYSIS-DEPOSITS-KINDS-003"))]
fn deposits_known_gaps() {
    scorecard().assert_gaps();
}
