use std::sync::OnceLock;

use geoforge_core::grid::{EquirectGrid, Grid};

use super::*;
use crate::read::distance_km;
use crate::rot::Rot;
use crate::world::{Crust, Snapshot, pieces, world_from};
use geoforge_products::history::{EventKind, Geometry};

const SEEDS: [u64; 4] = [1, 2, 3, 4];

fn params() -> DriftParams {
    DriftParams::default()
}

/// Runs on a few seeds, shared by the tests.
fn runs() -> &'static [Drift] {
    use rayon::prelude::*;
    static RUNS: OnceLock<Vec<Drift>> = OnceLock::new();
    RUNS.get_or_init(|| SEEDS.par_iter().map(|&s| run(Seed(s), 6371.0, 1.0, &params())).collect())
}

/// Continental masses at a run's end (their unstretched crust, as Earth's are counted by crust
/// thicker than 20–25 km), km², largest first.
fn masses(d: &Drift) -> Vec<f64> {
    let km2 = d.ctx.radius_km * d.ctx.radius_km;
    let mut m: Vec<f64> = pieces(&d.ctx, |i| d.world.now.crust[i].continental && !d.world.now.crust[i].stretched()).into_iter().map(|(_, a)| a * km2).collect();
    m.sort_by(|a, b| b.total_cmp(a));
    m
}

/// The run starts with one supercontinent of the world's share, its two halves on two plates
/// either side of the ocean it closes round, among ocean plates.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-001"))]
fn a_supercontinent_to_start() {
    let p = params();
    let mut first = None;
    let _ = run_observed(Seed(1), 6371.0, 1.0, &DriftParams { duration_myr: 5.0, ..p.clone() }, &mut |ma, d| {
        if ma >= 5.0 {
            first = Some((
                masses(d),
                d.continental_sr(),
                d.plate_count(),
                (0..d.ctx.len()).filter(|&i| d.world.now.crust[i].continental).map(|i| d.world.now.owner[i]).collect::<std::collections::BTreeSet<u32>>(),
            ));
        }
    });
    let (m, sr, plates, on) = first.expect("the start");
    let share = sr / (4.0 * std::f64::consts::PI);
    assert!((share - p.continental_share).abs() < 0.02, "continental on {share:.3}");
    assert!(m[0] > 0.95 * m.iter().sum::<f64>(), "one mass: {:?}", &m[..m.len().min(4)]);
    assert_eq!(on.len(), 2, "on two plates");
    assert_eq!(plates, p.plates, "the plates wanted");
}

/// Continental crust is neither lost nor made as continents ride, rift and collide: rifts
/// stretch it thinner over more ground, collisions pile it thicker on less.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-002"))]
fn continents_never_sink() {
    for d in runs() {
        let change = d.continental_volume() / d.start_continental_sr - 1.0;
        assert!(change.abs() <= 0.02, "continental crust changed by {change:+.3}");
    }
}

/// The supercontinent breaks up. Continents that meet again weld, so a supercontinent can
/// gather anew (Pangaea from Gondwana and Laurussia): most runs, not all, end with it broken.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-003"))]
fn the_supercontinent_breaks_up() {
    let big: Vec<usize> = runs().iter().map(|d| masses(d).iter().filter(|&&a| a > 1e6).count()).collect();
    assert!(4 * big.iter().filter(|&&n| n >= 2).count() >= 3 * big.len(), "continents over a million km² by run: {big:?}");
}

/// Ridges make floor and trenches take the oldest: most floor is younger than the run, half
/// of it younger than a third of the run.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-004"))]
fn young_ocean_floor() {
    let dur = params().duration_myr;
    for d in runs() {
        let Coarse { continental: cont, age_ma: age, .. } = d.coarse();
        let mut ages: Vec<(f32, f64)> = (0..cont.len()).filter(|&i| !cont[i]).map(|i| (age[i], d.ctx.area[i])).collect();
        ages.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total: f64 = ages.iter().map(|a| a.1).sum();
        let older: f64 = ages.iter().filter(|a| f64::from(a.0) > dur).map(|a| a.1).sum();
        let mut acc = 0.0;
        let median = ages.iter().find(|a| {
            acc += a.1;
            acc >= total / 2.0
        });
        assert!(older < 0.2 * total, "{:.2} older than the run", older / total);
        assert!(median.is_some_and(|m| f64::from(m.0) < dur / 3.0), "median {:?}", median.map(|m| m.0));
    }
}

/// The more of a plate's edge sinks, the faster it moves: speed follows slab share across the
/// plates of a few runs (on Earth's plates, r = 0.74).
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-005"))]
fn slabs_drive_plates() {
    let all: Vec<(f64, f64)> = runs().iter().flat_map(|d| d.plate_slabs().into_values()).collect();
    let n = all.len() as f64;
    let (ms, mv) = (all.iter().map(|a| a.0).sum::<f64>() / n, all.iter().map(|a| a.1).sum::<f64>() / n);
    let cov: f64 = all.iter().map(|(s, v)| (s - ms) * (v - mv)).sum();
    let (vs, vv): (f64, f64) = (all.iter().map(|(s, _)| (s - ms).powi(2)).sum(), all.iter().map(|(_, v)| (v - mv).powi(2)).sum());
    let r = cov / (vs * vv).sqrt();
    assert!(r > 0.4, "speed against slab share: r = {r:.2} over {n} plates");
}

/// Plates whose continents meet join, and the meeting is kept with its date.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-006"))]
fn colliding_continents_join() {
    let dur = params().duration_myr;
    let joined: usize = runs().iter().map(|d| d.collisions.len()).sum();
    assert!(joined > 0, "no collision on {} runs", runs().len());
    for d in runs() {
        for c in &d.collisions {
            assert!((0.0..dur).contains(&c.ma), "dated {}", c.ma);
            assert!(d.world.plate(c.joined).is_none(), "plate {} still stands", c.joined);
        }
    }
}

/// The same seed and body give the same run.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-007"))]
fn deterministic() {
    let again = run(Seed(SEEDS[0]), 6371.0, 1.0, &params());
    assert_eq!(again.coarse(), runs()[0].coarse());
}

/// A world reads the same plates and crust at any width: each cell of a coarse grid agrees
/// with most of the fine grid's cells within it, nineteen in twenty.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-008"))]
fn any_width() {
    let d = &runs()[1];
    let (coarse, fine) = (EquirectGrid::new(90, 45).unwrap(), EquirectGrid::new(360, 180).unwrap());
    let (a, b) = (d.read(&coarse), d.read(&fine));
    let (mut owner, mut crust) = (0, 0);
    for c in coarse.cells() {
        let (x, y) = coarse.xy(c);
        let fine = &fine;
        let within: Vec<usize> = (0..4).flat_map(|dy| (0..4).map(move |dx| fine.cell(x * 4 + dx, y * 4 + dy) as usize)).collect();
        let most = |f: &dyn Fn(usize) -> bool| within.iter().filter(|&&i| f(i)).count() * 2 > within.len();
        let i = c as usize;
        owner += usize::from(most(&|j| b.owner[j] == a.owner[i]));
        crust += usize::from(most(&|j| b.crust[j] == a.crust[i]));
    }
    let n = coarse.len();
    assert!(owner * 20 >= n * 19, "plates agree on {owner} of {n}");
    assert!(crust * 20 >= n * 19, "crust agrees on {crust} of {n}");
}

/// A plate ends as one body: any piece of it apart from its largest is over a million km².
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-014"))]
fn a_plate_is_one_body() {
    for d in runs() {
        for p in &d.world.plates {
            let mut parts = pieces(&d.ctx, |i| d.world.now.owner[i] == p.id);
            parts.sort_by(|a, b| b.1.total_cmp(&a.1));
            for (_, area) in parts.iter().skip(1) {
                assert!(*area >= d.ctx.share(0.002), "a sliver of plate {} left apart", p.id);
            }
        }
    }
}

/// A world's plates have no stray cells: every cell shares its plate with a neighbour.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-013"))]
fn no_stray_plate_cells() {
    let grid = EquirectGrid::new(512, 256).unwrap();
    for d in runs() {
        let owner = d.read(&grid).owner;
        let stray = grid.cells().filter(|&c| grid.neighbors(c).iter().all(|n| owner[n as usize] != owner[c as usize])).count();
        assert_eq!(stray, 0, "stray plate cells");
    }
}

/// A plate turning far, with nothing at its edges, carries its continent unchanged.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-009"))]
fn plates_carry_their_crust_whole() {
    let ctx = Ctx::new(2.0, 6371.0);
    let mid = UnitVec3::from_lat_lon(20.0, 30.0);
    let land: Vec<bool> = ctx.centers.iter().map(|c| c.angle_to(mid) < 0.5).collect();
    let now = Snapshot { owner: vec![1; ctx.len()], crust: land.iter().map(|&l| if l { Crust::continent(0.0, 1) } else { Crust::floor(0.0) }).collect() };
    let spin = UnitVec3::from_lat_lon(60.0, -40.0).v() * 0.02;
    let mut w = world_from(&ctx, now, &BTreeMap::from([(1, spin)]));
    for _ in 0..20 {
        w.step(&ctx, 5.0);
    }
    let turn = Rot::spin(spin, 100.0);
    let want: Vec<bool> = ctx.centers.iter().map(|&c| land[ctx.locate(turn.unturn(c))]).collect();
    let (mut both, mut either) = (0.0, 0.0);
    for (i, (&a, c)) in want.iter().zip(&w.now.crust).enumerate() {
        let b = c.continental;
        both += if a && b { ctx.area[i] } else { 0.0 };
        either += if a || b { ctx.area[i] } else { 0.0 };
    }
    assert!(both / either > 0.97, "the continent kept {:.3} of its shape", both / either);
}

/// The continental crust stays in a few compact masses, as Earth's (4 over a million km², 40–44%
/// of it within 500 km of the ocean, on 1° and 2° grids): its unstretched crust in at most ten,
/// and at most half of it, stretched edges and all, within 500 km of ocean floor.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-010"))]
fn continents_stay_whole() {
    for d in runs() {
        let big = masses(d).iter().filter(|&&a| a > 1e6).count();
        assert!(big <= 10, "{big} continents");
        let cont = |i: usize| d.world.now.crust[i].continental;
        let ocean: Vec<usize> = (0..d.ctx.len()).filter(|&i| !cont(i)).collect();
        let dist = distance_km(&d.ctx, &ocean, |_| true);
        let (near, all) = (0..d.ctx.len()).filter(|&i| cont(i)).fold((0.0, 0.0), |(n, a), i| (n + if dist[i] < 500.0 { d.ctx.area[i] } else { 0.0 }, a + d.ctx.area[i]));
        assert!(near / all <= 0.5, "{:.2} of the continental crust near the ocean", near / all);
    }
}

/// Continents rift a few times a run (Earth since Pangaea's break-up: about seven).
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-011"))]
fn continents_rift_rarely() {
    for d in runs() {
        let n = d.rifts.iter().filter(|r| r.continental).count();
        assert!((2..=12).contains(&n), "{n} continental rifts");
    }
}

/// Ocean plates split while plates are few, along a line clear of continents, so a run ends
/// near the plates wanted.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-012"))]
fn ocean_plates_split_to_keep_the_count() {
    let p = params();
    for d in runs() {
        assert!((p.plates - 3..=p.plates + 4).contains(&d.plate_count()), "{} plates", d.plate_count());
    }
    let ctx = Ctx::new(p.resolution_deg, 6371.0);
    let mut w = events::start(&ctx, Seed(1), &p);
    let before = w.now.owner.clone();
    let mut rifts = Vec::new();
    events::split_ocean(&ctx, &mut w, Seed(9), p.plates + 1, 1.0, 0.0, &mut rifts);
    assert_eq!(w.plates.len(), p.plates + 1, "a plate more");
    assert!(rifts.len() == 1 && !rifts[0].continental, "an ocean plate split");
    assert!((0..ctx.len()).all(|i| !w.now.crust[i].continental || w.now.owner[i] == before[i]), "no continent cut");
}

/// The cell of the run the world reads at an event's point.
fn under(d: &Drift, at: [f64; 2]) -> usize {
    let p = UnitVec3::from_lat_lon(at[1], at[0]);
    d.ctx.locate((p.v() + crate::read::bend((d.warp.0, d.warp.1), p)).normalized().unwrap_or(p))
}

/// Each event of `kind` the run's past holds, with its points.
fn events_of(d: &Drift, pick: impl Fn(&EventKind) -> bool) -> Vec<(EventKind, Vec<[f64; 2]>)> {
    d.past()
        .features
        .into_iter()
        .filter(|e| pick(&e.properties.kind))
        .map(|e| match e.geometry {
            Geometry::MultiPoint { coordinates } => (e.properties.kind, coordinates),
            other => panic!("points expected, not {other:?}"),
        })
        .collect()
}

/// A rift's stretched crust stays a rift where it lies today: its β how far the crust thinned,
/// its age when it stretched, failed where no ocean opened beside it.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-PAST-001"))]
fn rifts_stay_where_their_crust_stretched() {
    for d in runs() {
        let rifts = events_of(d, |k| matches!(k, EventKind::Rift { .. }));
        assert!(rifts.iter().any(|(k, _)| matches!(k, EventKind::Rift { failed: false, .. })), "rifted margins");
        for (k, at) in rifts {
            let EventKind::Rift { age_ma, beta, failed, .. } = k else { unreachable!() };
            assert!((0.0..=params().duration_myr).contains(&age_ma), "age {age_ma}");
            assert!((1.2..=4.0).contains(&beta), "β {beta}");
            for p in at {
                let i = under(d, p);
                assert!(d.world.now.crust[i].stretched(), "stretched crust under a rift");
                let floor_near = (0..d.ctx.len()).any(|j| !d.world.now.crust[j].continental && d.ctx.centers[i].angle_to(d.ctx.centers[j]) <= 3.0 * d.ctx.cell_rad);
                assert!(failed || floor_near, "a rifted margin beside the ocean it opened");
            }
        }
    }
}

/// The crust an ended or already-joined collision piled stays a collision where it lies today,
/// carrying its piled root thickness; collisions still pressing along a plate edge are left to
/// today's plate edges.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-PAST-002"))]
fn ended_collisions_stay_where_their_crust_piled() {
    let mut seen = 0;
    for d in runs() {
        let near_edge = |i: usize| {
            let k = d.world.now.owner[i];
            d.ctx.neighbors(i).any(|j| d.world.now.owner[j] != k || d.ctx.neighbors(j).any(|m| d.world.now.owner[m] != k))
        };
        for (k, at) in events_of(d, |k| matches!(k, EventKind::Collision { width_km, .. } if *width_km < 300.0)) {
            let EventKind::Collision { age_ma, root_km, .. } = k else { unreachable!() };
            assert!((0.0..=params().duration_myr).contains(&age_ma), "age {age_ma}");
            assert!(root_km.is_some_and(|r| (10.0..=30.0).contains(&r)), "carried root_km {root_km:?}");
            for p in at {
                let i = under(d, p);
                let c = d.world.now.crust[i];
                assert!(c.continental && c.piled_at > world::NEVER && (d.world.t as f32 - c.piled_at >= 10.0 || !near_edge(i)), "crust piled, and either ended or already joined");
                seen += 1;
            }
        }
    }
    assert!(seen > 0, "collisions in the runs");
    // A collision whose plates joined < 10 Myr before the end is still emitted with its root.
    let ctx = Ctx::new(2.0, 6371.0);
    let mut crust = vec![Crust::continent(-500.0, 1); ctx.len()];
    for (i, c) in crust.iter_mut().enumerate() {
        let ll = ctx.centers[i].to_lat_lon();
        if ll.lat_deg.abs() < 4.0 && ll.lon_deg.abs() < 10.0 {
            c.thick = 1.6;
            c.piled_at = 96.0;
        }
    }
    let mut w = world_from(&ctx, Snapshot { owner: vec![1; ctx.len()], crust }, &BTreeMap::new());
    w.t = 100.0;
    let ev = past::past(&ctx, &w, Seed(1), (1, 2));
    let cols: Vec<_> = ev.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Collision { .. })).collect();
    assert_eq!(cols.len(), 1, "joined <10 Ma collision must still be emitted");
    let EventKind::Collision { age_ma, root_km, .. } = cols[0].properties.kind else { unreachable!() };
    assert!((age_ma - 4.0).abs() < 0.1 && root_km.is_some_and(|r| (18.0..=23.0).contains(&r)), "age {age_ma}, root {root_km:?}");
}

/// Each connected rift emits a single past event rather than overlapping tiles, so its
/// stretching factor β never multiplies against itself across tile borders.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-PAST-004"))]
fn connected_rifts_emit_one_event() {
    let ctx = Ctx::new(2.0, 6371.0);
    let mut crust = vec![Crust::continent(-500.0, 1); ctx.len()];
    // A single connected stretched strip spanning 70° of longitude across multiple 15° cells.
    for (i, c) in crust.iter_mut().enumerate() {
        let ll = ctx.centers[i].to_lat_lon();
        if ll.lat_deg > 72.0 && ll.lat_deg < 78.0 && (-35.0..=35.0).contains(&ll.lon_deg) {
            c.thick = 0.5;
            c.stretched_at = 50.0;
        }
    }
    let mut w = world_from(&ctx, Snapshot { owner: vec![1; ctx.len()], crust }, &BTreeMap::new());
    w.t = 100.0;
    let ev = past::past(&ctx, &w, Seed(1), (1, 2));
    let rifts: Vec<_> = ev.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Rift { .. })).collect();
    assert_eq!(rifts.len(), 1, "one connected polar rift must emit 1 event, got {}", rifts.len());
}

/// The seams of the supercontinent's gathering stay sutures, older than the run.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-PAST-003"))]
fn the_supercontinent_s_sutures() {
    let span = params().duration_myr;
    for d in runs() {
        let sutures = events_of(d, |k| matches!(k, EventKind::Collision { width_km, .. } if *width_km >= 300.0));
        assert!(!sutures.is_empty(), "sutures");
        for (k, at) in sutures {
            let EventKind::Collision { age_ma, .. } = k else { unreachable!() };
            assert!((span + 10.0..=span + 80.0).contains(&age_ma), "age {age_ma}");
            for p in at {
                let i = under(d, p);
                let c = d.world.now.crust[i];
                assert!(c.continental && !c.stretched() && c.piled_at == world::NEVER, "whole crust on a suture");
                assert!(d.ctx.neighbors(i).any(|j| d.world.now.crust[j].continental && d.world.now.crust[j].block != c.block), "another continent beside it");
            }
        }
    }
}

/// High-vigour worlds keep their plates instead of collapsing, and polar continental collisions
/// conserve continental crust volume across latitudes.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-016"))]
fn high_vigour_keeps_plates_and_volume() {
    let p = DriftParams { resolution_deg: 2.0, ..params() };
    let d = run(Seed(7), 7349.0, 3.5, &p);
    assert!(d.plate_count() >= 8, "high-vigour run collapsed to {} plates", d.plate_count());
    let change = d.continental_volume() / d.start_continental_sr - 1.0;
    assert!(change.abs() <= 0.02, "high-vigour continental volume changed by {change:+.3}");
    // Polar collision test: two continents colliding across 75–85°N conserve crust volume.
    let ctx = Ctx::new(2.0, 6371.0);
    let owner: Vec<u32> = (0..ctx.len()).map(|i| if ctx.centers[i].to_lat_lon().lon_deg < 0.0 { 1 } else { 2 }).collect();
    let crust: Vec<Crust> = (0..ctx.len())
        .map(|i| {
            let ll = ctx.centers[i].to_lat_lon();
            if ll.lat_deg > 65.0 && ll.lat_deg < 86.0 && ll.lon_deg.abs() < 40.0 { Crust::continent(-500.0, owner[i] as u8) } else { Crust::floor(0.0) }
        })
        .collect();
    let spin_1 = UnitVec3::from_lat_lon(0.0, 90.0).v() * 0.02;
    let spin_2 = UnitVec3::from_lat_lon(0.0, -90.0).v() * 0.02;
    let mut w = world_from(&ctx, Snapshot { owner, crust }, &BTreeMap::from([(1, spin_1), (2, spin_2)]));
    let before = continental_volume(&ctx, &w);
    for _ in 0..8 {
        w.step(&ctx, 5.0);
    }
    let after = continental_volume(&ctx, &w);
    let polar_change = after / before - 1.0;
    assert!(polar_change.abs() <= 0.02, "polar collision changed volume by {polar_change:+.3}");
}

/// Continental rifts route from an interior triple junction preferentially along weak sutures
/// around craton interiors and imprint the third arm as a volume-conserving failed rift.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-017"))]
fn rifts_follow_weak_sutures_with_failed_arms() {
    let ctx = Ctx::new(2.0, 6371.0);
    let mid = UnitVec3::from_lat_lon(0.0, 0.0);
    // Circular continent of radius 35° with a north–south suture at lon = 6°.
    let crust: Vec<Crust> = (0..ctx.len())
        .map(|i| {
            if ctx.centers[i].angle_to(mid).to_degrees() < 35.0 {
                let block = if ctx.centers[i].to_lat_lon().lon_deg < 6.0 { 1 } else { 2 };
                Crust::continent(-500.0, block)
            } else {
                Crust::floor(0.0)
            }
        })
        .collect();
    let mut w = world_from(&ctx, Snapshot { owner: vec![1; ctx.len()], crust }, &BTreeMap::new());
    w.t = 100.0;
    let cells: Vec<usize> = (0..ctx.len()).filter(|&i| w.now.crust[i].continental).collect();
    let area: f64 = cells.iter().map(|&i| ctx.area[i]).sum();
    let plan = rift::plan(&ctx, &w, &cells, area, mid, 0.3, Seed(42)).expect("triple-junction plan");
    // Most of the rift cut should hug the weak suture seam (lon ≈ 6°) instead of crossing craton cores.
    let cut_cells: Vec<usize> = cells.iter().copied().filter(|&i| ctx.neighbors(i).any(|j| w.now.crust[j].continental && plan.side[j] != plan.side[i])).collect();
    let near_seam = cut_cells.iter().filter(|&&i| (ctx.centers[i].to_lat_lon().lon_deg - 6.0).abs() <= 6.0).count();
    assert!(!cut_cells.is_empty() && near_seam * 2 >= cut_cells.len(), "only {near_seam} of {} cut cells followed the weak seam", cut_cells.len());
    assert!(plan.failed_arm.len() > 5, "expected a failed third arm, len {}", plan.failed_arm.len());
    let vol_before = continental_volume(&ctx, &w);
    let _new = w.split(&ctx, 1, |x| plan.side[ctx.locate(x)], Vec3::default(), 50.0).expect("split");
    rift::imprint_aulacogen(&ctx, &mut w, &plan.failed_arm, Seed(42));
    let vol_after = continental_volume(&ctx, &w);
    assert!((vol_after / vol_before - 1.0).abs() < 0.005, "aulacogen changed volume by {:+.4}", vol_after / vol_before - 1.0);
    let ev = past::past(&ctx, &w, Seed(1), (1, 2));
    let failed: Vec<_> = ev.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Rift { failed: true, .. })).collect();
    assert!(!failed.is_empty(), "aulacogen should emit a failed rift event");
    // Every full drift run also produces at least one failed rift arm.
    for d in runs() {
        let has_failed = d.past().features.iter().any(|e| matches!(e.properties.kind, EventKind::Rift { failed: true, .. }));
        assert!(has_failed, "drift run left no failed rift");
    }
}
