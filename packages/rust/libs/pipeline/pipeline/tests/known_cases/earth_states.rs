//! Known cases, states and faiths: who rules and what is believed among `earth_towns`' towns,
//! checked against the states of 1500, today's borders (Natural Earth's, by the same cells) and
//! the faiths of 1500.
//!
//! `cargo test --release --test known_cases earth_states:: -- --nocapture` prints the scorecard.

use crate::earth_deposits::earth;
use crate::earth_towns::peopled;
use crate::known::Scorecard;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_folk::Folk;
use geoforge_products::{Generator, Products, RunContext};
use geoforge_states::{States, StatesParams};
use std::collections::BTreeMap;
use std::sync::OnceLock;

const GAPS: &[(&str, &str)] = &[];
/// Means of this many draws: one great state more or less moves any single one.
const DRAWS: u64 = 4;

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let (e, p) = (earth(), peopled());
        let folk: Vec<f64> = e.grid.cells().map(|c| f64::from(p.population().unwrap().values[c as usize]) * e.grid.area_sr(c) * 6371.0f64.powi(2)).collect();
        let everyone: f64 = folk.iter().sum();
        let mut river = vec![0.0f64; e.grid.len()];
        for n in p.rivers().unwrap().nodes.rows.values() {
            river[n.cell as usize] = river[n.cell as usize].max(n.discharge_m3_s);
        }
        let mut got: BTreeMap<&str, f64> = BTreeMap::new();
        for seed in 1..=DRAWS {
            let ctx = RunContext { root_seed: Seed(seed), body: &e.body, grid: &e.grid };
            let made = States::run(&ctx, p, &StatesParams::default()).unwrap();
            let mut add = |name, v: f64| *got.entry(name).or_default() += v / DRAWS as f64;
            let ruled = ranked(&made.states().unwrap().owner.values, &folk);
            let first = |n: usize| 100.0 * ruled.iter().take(n).sum::<f64>() / everyone;
            add("states", ruled.len() as f64);
            add("one", first(1));
            add("ten", first(10));
            add("thirty", first(30));
            add("ruled", first(usize::MAX));
            let owner = &made.states().unwrap().owner.values;
            add("river", follows(&e.grid, owner, |c| river[c] >= 300.0));
            add("hills", follows(&e.grid, owner, |c| p.relief().unwrap().values[c] >= 600.0));
            let tongue = &p.cultures().unwrap().owner.values;
            add("tongues", parted(&e.grid, owner, tongue));
            add("kin", 100.0 * kin(&ruled_by(p, &made), &e.grid, &folk));
            let faiths = made.faiths().unwrap();
            let spread: Vec<u32> = faiths.owner.values.iter().map(|&o| if faiths.table.rows.get(&geoforge_core::key::Key(o.into())).is_some_and(|f| f.spreads) { o } else { 0 }).collect();
            let believed = ranked(&spread, &folk);
            add("faiths", believed.len() as f64);
            add("greatest", 100.0 * believed.first().copied().unwrap_or(0.0) / everyone);
            add("won", 100.0 * believed.iter().sum::<f64>() / everyone);
            let marks = made.landmarks().unwrap();
            add("forts", marks.rows.values().filter(|l| l.kind == "fort").count() as f64);
            add("holy", marks.rows.values().filter(|l| l.kind != "fort").count() as f64);
            if seed == 1 {
                told(&made, &folk);
            }
        }
        let mut s = Scorecard::default();
        let mut case = |name: &str, key: &str, want: std::ops::RangeInclusive<f64>, unit: &'static str| {
            s.range("states", name, got[key], want, unit).gap_if_listed(name, GAPS);
        };
        case("States", "states", 100.0..=500.0, "");
        case("Of all people, in the greatest state (Ming China, some 24)", "one", 10.0..=30.0, "%");
        case("In the ten greatest (some 63)", "ten", 45.0..=75.0, "%");
        case("In the thirty greatest (some 81)", "thirty", 65.0..=92.0, "%");
        case("Under some state", "ruled", 85.0..=100.0, "%");
        case("Borders on rivers of 300 m³/s, against the land about (1.05)", "river", 0.95..=1.5, "times");
        case("Borders among heights of 600 m, against the land about (1.27)", "hills", 1.0..=1.6, "times");
        case("Borders where one people's land ends", "tongues", 25.0..=60.0, "%");
        case("Of a state's people, of its greatest people, minorities counted (65 in 1990, Fearon 2003)", "kin", 50.0..=80.0, "%");
        case("Faiths that spread", "faiths", 2.0..=6.0, "");
        case("Of all people, of the greatest", "greatest", 12.0..=32.0, "%");
        case("Of any", "won", 35.0..=75.0, "%");
        case("Forts", "forts", 100.0..=3000.0, "");
        case("Great holy places", "holy", 100.0..=1500.0, "");
        s
    })
}

/// How many live under each owner but 0, the most first.
fn ranked(owner: &[u32], folk: &[f64]) -> Vec<f64> {
    let mut of: BTreeMap<u32, f64> = BTreeMap::new();
    for (&o, f) in owner.iter().zip(folk).filter(|(o, _)| **o != 0) {
        *of.entry(o).or_default() += f;
    }
    let mut all: Vec<f64> = of.into_values().collect();
    all.sort_by(|a, b| b.total_cmp(a));
    all
}

/// How much oftener a border has `what` on one side of it than any two cells of ruled land do.
fn follows(grid: &dyn Grid, owner: &[u32], what: impl Fn(usize) -> bool) -> f64 {
    let (mut border, mut with, mut all, mut any) = (0.0, 0.0, 0.0, 0.0);
    for a in grid.cells() {
        for b in [a + 1, grid.neighbors(a).iter().max().unwrap_or(a + 1)] {
            let (i, j) = (a as usize, b as usize);
            if j >= owner.len() || owner[i] == 0 || owner[j] == 0 || !grid.neighbors(a).iter().any(|n: Cell| n == b) {
                continue;
            }
            let has = f64::from(u8::from(what(i) || what(j)));
            (all, any) = (all + 1.0, any + has);
            if owner[i] != owner[j] {
                (border, with) = (border + 1.0, with + has);
            }
        }
    }
    with / border / (any / all)
}

fn ruled_by(p: &Products, made: &Products) -> Products {
    let mut all = p.clone();
    all.extend(made.clone());
    all
}

/// The share of the borders of states that part two cultures, %.
fn parted(grid: &dyn Grid, owner: &[u32], tongue: &[u32]) -> f64 {
    let sides = grid.cells().flat_map(|a| grid.neighbors(a).iter().filter(move |&b| b > a).map(move |b| (a as usize, b as usize)).collect::<Vec<_>>());
    let borders: Vec<bool> = sides.filter(|&(i, j)| owner[i] != owner[j] && [owner[i], owner[j], tongue[i], tongue[j]].iter().all(|o| *o != 0)).map(|(i, j)| tongue[i] != tongue[j]).collect();
    100.0 * borders.iter().filter(|b| **b).count() as f64 / borders.len() as f64
}

/// The mean share, over states of a million and more, of those who are of its greatest people,
/// with the strangers who live among them.
fn kin(p: &Products, grid: &dyn Grid, folk: &[f64]) -> f64 {
    let lives = Folk::of(p, grid, 6371.0).unwrap();
    let mut of: BTreeMap<u32, BTreeMap<Key, f64>> = BTreeMap::new();
    for (i, &o) in p.states().unwrap().owner.values.iter().enumerate().filter(|(_, o)| **o != 0) {
        lives.cultures_at(i as Cell).iter().for_each(|part| *of.entry(o).or_default().entry(part.of).or_default() += part.share * folk[i]);
    }
    let whole = of.values().map(|m| (m.values().sum::<f64>(), m.values().copied().fold(0.0, f64::max))).filter(|(all, _)| *all >= 1e6);
    let share: Vec<f64> = whole.map(|(all, most)| most / all).collect();
    share.iter().sum::<f64>() / share.len() as f64
}

/// The greatest states and faiths of a draw, for whoever reads the scorecard.
fn told(made: &Products, folk: &[f64]) {
    let (states, faiths) = (made.states().unwrap(), made.faiths().unwrap());
    let mut of: BTreeMap<u32, f64> = BTreeMap::new();
    for (&o, f) in states.owner.values.iter().zip(folk) {
        *of.entry(o).or_default() += f;
    }
    let mut kinds: BTreeMap<&str, usize> = BTreeMap::new();
    states.table.rows.values().for_each(|s| *kinds.entry(&s.rule).or_default() += 1);
    let mut rows: Vec<_> = states.table.iter().map(|(k, s)| (of[&(k.0 as u32)], geoforge_states::titled(s))).collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    println!("{kinds:?}");
    rows.iter().take(15).for_each(|(n, s)| println!("  {:6.1} million  {s}", n / 1e6));
    faiths.table.rows.values().filter(|f| f.spreads).for_each(|f| println!("  {} from {:?}", f.name, f.hearth.to_lat_lon()));
}

/// Earth's peoples of 1500 make states about as many and as great as there were, with borders by
/// rivers and heights as often as real ones, and faiths that win about as many.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-STATES-REALMS-004"))]
fn states_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_states");
}
