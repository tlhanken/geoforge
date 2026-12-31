//! Known cases, rivers: `earth_deposits`' Earth, its climate the model's, and what its great
//! rivers carry to the sea against the real ones before dams (Dai & Trenberth 2002; Milliman &
//! Farnsworth 2011).
//!
//! `cargo test --release --test known_cases earth_rivers:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::known::{Scorecard, at};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use std::sync::OnceLock;

/// A river, a place in its basin, its flow (m³/s) and its basin (1000 km²).
type River = (&'static str, f64, f64, f64, f64);

const RIVERS: &[River] = &[
    ("Amazon", -3.5, -62.0, 200_000.0, 6100.0),
    ("Congo", 0.5, 21.0, 41_000.0, 3700.0),
    ("Orinoco", 7.8, -66.0, 36_000.0, 1000.0),
    ("Yangtze", 30.5, 112.0, 30_000.0, 1800.0),
    ("Ganges and Brahmaputra", 25.6, 84.0, 38_000.0, 1650.0),
    ("Mississippi", 38.5, -91.0, 18_400.0, 3200.0),
    ("Yenisei", 61.0, 90.0, 19_600.0, 2550.0),
    ("Lena", 62.0, 129.0, 16_800.0, 2450.0),
    ("Parana", -25.0, -54.0, 20_000.0, 2700.0),
    ("Mekong", 16.0, 105.0, 15_000.0, 795.0),
    ("Ob", 58.0, 80.0, 12_700.0, 2950.0),
    ("Amur", 50.0, 128.0, 11_000.0, 1850.0),
    ("Mackenzie", 61.5, -120.0, 9900.0, 1750.0),
    ("Volga", 56.0, 46.0, 8100.0, 1380.0),
    ("Danube", 46.0, 19.0, 6500.0, 800.0),
    ("Columbia", 47.0, -119.0, 7500.0, 670.0),
    ("Indus", 30.5, 71.0, 6000.0, 1080.0),
    ("Niger", 12.0, 4.0, 6000.0, 2100.0),
    ("Nile", 15.6, 32.5, 2800.0, 3100.0),
    ("Tigris and Euphrates", 35.0, 43.0, 2500.0, 880.0),
    ("Zambezi", -15.0, 24.0, 3800.0, 1350.0),
    ("Murray", -34.0, 145.0, 750.0, 1060.0),
    ("Orange", -28.5, 24.5, 360.0, 970.0),
    ("Dnieper", 51.0, 31.0, 1700.0, 500.0),
];

const GAPS: &[(&str, &str)] = &[
    ("Amazon", "0.45: a fifth less rain than the real basin's (1640 mm, 2150), and its south has too long a dry season"),
    ("Congo", "0.41: a fifth less rain (1170 mm, 1500)"),
    ("Yangtze", "0.41: only its middle and upper course is in the basin, and the modelled rain there is a third short"),
    ("Ganges and Brahmaputra", "0.07: the modelled monsoon rains out over Burma and the Deccan and leaves the plain a fifth of its rain"),
    ("Mississippi", "0.39: the eastern United States get half their rain"),
    ("Parana", "0.31: a third less rain (760 mm, 1150)"),
    ("Mekong", "2.7: nearly twice the rain (2800 mm, 1600)"),
    ("Ob", "2.2: the Yenisei joins it on this grid, and both get a third too much rain"),
    ("Indus", "0.02: a quarter of its rain (120 mm, 480)"),
    ("Nile", "4.5: half again the rain (880 mm, 600), and no Sudd to lose it in"),
    ("Tigris and Euphrates", "0.07: under half the rain (140 mm, 320)"),
    ("Zambezi", "0.45: closed inland, short of its wetter lower course"),
    ("Murray", "2.2: a little more rain than the real basin on land that yields a twentieth of it"),
    ("typical error of a basin's yield", "3.7 times, nearly all of it the rain's: given real rain and warmth, 31 basins are typically off by 1.8"),
];

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        let (sheds, rivers) = (e.p.watersheds().unwrap(), e.p.rivers().unwrap());
        let mut s = Scorecard::default();
        let mut off = Vec::new();
        for &(name, lat, lon, flow, basin) in RIVERS {
            let shed = sheds.owner.values[at(&e.grid, lat, lon) as usize];
            let inside = |c: Cell| shed != 0 && sheds.owner.values[c as usize] == shed;
            let area = e.grid.cells().filter(|&c| inside(c)).map(|c| e.grid.area_sr(c)).sum::<f64>() * 6371.0 * 6371.0 / 1000.0;
            // Only the cells that belong to it: its mouth is the sea's.
            let carries = rivers.nodes.rows.values().filter(|n| inside(n.cell)).map(|n| n.discharge_m3_s).fold(0.0, f64::max);
            let sea = sheds.table.rows.get(&Key(u64::from(shed))).is_some_and(|w| w.reaches_sea);
            println!("{name}: {carries:.0} m³/s ({flow:.0}) from {area:.0} thousand km² ({basin:.0}), {}", if sea { "to the sea" } else { "closed" });
            // By the yield of its land, since a basin's bounds hang on single cells.
            let times = (carries / area.max(1.0)) / (flow / basin);
            off.push(times.max(0.02).ln());
            s.range("rivers", name, times, 0.5..=2.0, "times").gap_if_listed(name, GAPS);
        }
        let n = off.len() as f64;
        s.range("rivers", "typical error of a basin's yield", (off.iter().map(|o| o * o).sum::<f64>() / n).sqrt().exp(), 1.0..=2.0, "times").gap_if_listed("typical error of a basin's yield", GAPS);
        s
    })
}

/// Great rivers carry about what real ones do.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-019"))]
fn rivers_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_rivers");
}

/// The rivers the model gets wrong; asserts them all.
#[test]
#[ignore = "known gaps"]
#[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-019"))]
fn rivers_known_gaps() {
    scorecard().assert_gaps();
}
