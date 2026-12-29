use super::*;
use geoforge_core::grid::{AnyGrid, GridSpec};

const R: f64 = 6371.0;

/// Two plates meeting at the prime meridian within 60° of the equator, in a still ocean
/// plate, each carrying a continent across it within 55° of the equator (the eastern one
/// 90° wide, the western 40°): the western plate drives east into the eastern at `cm_yr`
/// on the equator (negative: they part).
struct World {
    grid: AnyGrid,
    plates: Partition<Plate>,
    crust: Vec<CrustType>,
}

fn world(cm_yr: f64) -> World {
    world_with(cm_yr, 60.0, |lat, lon| lat.abs() < 55.0 && (-40.0..90.0).contains(&lon))
}

/// As [`world`], the western plate reaching `west_lat` from the equator and continents
/// where `continental` (latitude, longitude).
fn world_with(cm_yr: f64, west_lat: f64, continental: impl Fn(f64, f64) -> bool) -> World {
    let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
    let ll = |c: Cell| grid.center(c).to_lat_lon();
    let owner: Vec<u32> = grid
        .cells()
        .map(|c| {
            let l = ll(c);
            match (l.lat_deg.abs(), l.lon_deg) {
                (lat, lon) if lat < 60.0 && (0.0..100.0).contains(&lon) => 1,
                (lat, lon) if lat < west_lat && (-60.0..0.0).contains(&lon) => 2,
                _ => 3,
            }
        })
        .collect();
    let crust = grid
        .cells()
        .map(|c| {
            let l = ll(c);
            if continental(l.lat_deg, l.lon_deg) { CrustType::Continental } else { CrustType::Oceanic }
        })
        .collect();
    let mut table = Table::new();
    let deg_per_myr = cm_yr * 10.0 / R;
    for (k, rate, lon) in [(1u64, 0.0, 45.0), (2, deg_per_myr.to_degrees(), -30.0), (3, 0.0, 180.0)] {
        table.insert(Key(k), Plate { name: format!("P{k}"), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: rate, seed_point: UnitVec3::from_lat_lon(0.0, lon) });
    }
    World { plates: Partition { owner: Field::from_values(grid.spec(), owner), table }, grid, crust }
}

/// The geology of `w`, every edge having run 40 Myr.
fn geology(w: &World, blocks: Option<&Partition<Block>>) -> Built {
    geology_aged(w, blocks, Some(40.0))
}

/// The geology of `w`, every edge having run `age` Myr (drawn when `None`).
fn geology_aged(w: &World, blocks: Option<&Partition<Block>>, age: Option<f32>) -> Built {
    geology_floored(w, blocks, age, None)
}

/// As [`geology_aged`], all ocean floor `floor_ma` old (unknown when `None`).
fn geology_floored(w: &World, blocks: Option<&Partition<Block>>, age: Option<f32>, floor_ma: Option<f32>) -> Built {
    geology_sagged(w, blocks, (age, floor_ma), None)
}

/// As [`geology_floored`], with filled sags where rifts failed (Ma).
fn geology_sagged(w: &World, blocks: Option<&Partition<Block>>, (age, floor_ma): (Option<f32>, Option<f32>), sags: Option<&[Option<f64>]>) -> Built {
    let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
    let given = age.map(|a| vec![a; w.grid.len()]);
    let floor = floor_ma.map(|a| vec![a; w.grid.len()]);
    build(
        &Plates {
            grid: &w.grid,
            plates: &w.plates,
            crust: &w.crust,
            age: floor.as_deref(),
            segments: &segments,
            plumes: None,
            upwellings: None,
            boundary_age: given.as_deref(),
            past: None,
            sags,
            radius_km: R,
            relief: 1.0,
        },
        &Seeds { provinces: 1, blocks: 2 },
        blocks,
        &GeologyParams::default(),
    )
}

fn kind_at(b: &Built, c: Cell) -> Option<GeologicProvince> {
    b.provinces.row_at(c).map(|p| p.kind)
}

/// The eastern continent cut into blocks by `which`, each block a row.
fn blocks_by(w: &World, which: impl Fn(f64, f64) -> u32, rows: &[Block]) -> Partition<Block> {
    let owner = w
        .grid
        .cells()
        .map(|c| {
            let l = w.grid.center(c).to_lat_lon();
            if w.crust[c as usize] == CrustType::Continental && l.lon_deg >= 0.0 { which(l.lat_deg, l.lon_deg) } else { 0 }
        })
        .collect();
    let mut table = Table::new();
    for (i, r) in rows.iter().enumerate() {
        table.insert(Key(i as u64 + 1), r.clone());
    }
    Partition { owner: Field::from_values(w.grid.spec(), owner), table }
}

/// Share of the cells within `km` of the line where `f` changes sign, between 25°E and
/// 80°E, that are of `kind`.
fn share_near(w: &World, b: &Built, kind: GeologicProvince, f: impl Fn(f64, f64) -> f64, km: f64) -> f64 {
    let cells: Vec<Cell> = w
        .grid
        .cells()
        .filter(|&c| {
            let l = w.grid.center(c).to_lat_lon();
            (25.0..80.0).contains(&l.lon_deg) && l.lat_deg.abs() < 45.0 && f(l.lat_deg, l.lon_deg).abs() * 111.0 < km
        })
        .collect();
    cells.iter().filter(|&&c| kind_at(b, c) == Some(kind)).count() as f64 / cells.len() as f64
}

fn uplift_cells(w: &World, b: &Built) -> Vec<Cell> {
    w.grid.cells().filter(|&c| kind_at(b, c) == Some(GeologicProvince::BasementUplift)).collect()
}

/// Share of the cells in a box (latitudes, longitudes) raised by the push, as ranges or a
/// plateau.
fn raised_share(w: &World, b: &Built, lat: std::ops::Range<f64>, lon: std::ops::Range<f64>) -> f64 {
    let cells: Vec<Cell> = w
        .grid
        .cells()
        .filter(|&c| {
            let l = w.grid.center(c).to_lat_lon();
            lat.contains(&l.lat_deg) && lon.contains(&l.lon_deg)
        })
        .collect();
    let raised = cells.iter().filter(|&&c| matches!(kind_at(b, c), Some(GeologicProvince::BasementUplift | GeologicProvince::OrogenicPlateau))).count();
    raised as f64 / cells.len() as f64
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-006"))]
fn sutures_follow_block_boundaries() {
    // A quiet world (no push): blocks split north and south at the equator.
    let w = world(0.0);
    let halves = blocks_by(&w, |lat, _| if lat >= 0.0 { 1 } else { 2 }, &[blocks::terrane(1200.0), blocks::terrane(800.0)]);
    let b = geology(&w, Some(&halves));
    let on_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |lat, _| lat, 150.0);
    let off_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |lat, _| lat - 25.0, 150.0);
    assert!(on_seam > 0.4 && on_seam > 2.0 * off_seam, "belts along the seam: {on_seam:.2} on it, {off_seam:.2} away");
    // As old as the younger block.
    assert!(b.timeline.events.rows.values().any(|e| e.kind == EventKind::PaleoOrogeny && e.t_ma == 800.0));
    // The generated blocks come back as they were given.
    assert_eq!(b.blocks, halves);
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-007"))]
fn edited_blocks_feed_back() {
    let w = world(5.0);
    let generated = geology(&w, None);
    assert!(!generated.blocks.table.rows.is_empty());
    // Edited: a seam along 50°E instead, and the block nearer the collision made weak.
    let edited = blocks_by(&w, |_, lon| if lon < 50.0 { 1 } else { 2 }, &[blocks::terrane(300.0), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 }]);
    let b = geology(&w, Some(&edited));
    let near_seam = share_near(&w, &b, GeologicProvince::PaleoOrogen, |_, lon| lon - 50.0, 150.0);
    assert!(near_seam > 0.3, "sutures on the edited seam: {near_seam:.2}");
    let lon = |c: Cell| w.grid.center(c).to_lat_lon().lon_deg;
    let up = uplift_cells(&w, &b);
    assert!(!up.is_empty() && up.iter().all(|&c| lon(c) < 50.0), "ranges only on the weak edited block");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-001"))]
fn the_push_raises_weak_ground() {
    let w = world(5.0);
    let b = geology(&w, None);
    let up = uplift_cells(&w, &b);
    let lon = |c: Cell| w.grid.center(c).to_lat_lon().lon_deg;
    assert!(up.len() > 20, "{} cells of inland ranges", up.len());
    // On the pushed (upper) plate, inland of the collision belt, and on weak ground only.
    assert!(up.iter().all(|&c| w.plates.owner.values[c as usize] == 1 && lon(c) > 2.0));
    for &c in &up {
        let row = b.blocks.row_at(c).unwrap();
        assert!(row.kind != BlockKind::Craton);
    }
    assert!(b.timeline.events.rows.values().any(|e| e.kind == EventKind::InlandUplift));
    // A harder push raises the ranges higher (both too slow for a plateau).
    let mean_intensity = |b: &Built| {
        let rows: Vec<f64> = b.provinces.table.rows.values().filter(|p| p.kind == GeologicProvince::BasementUplift).map(|p| p.elevation_intensity).collect();
        rows.iter().sum::<f64>() / rows.len().max(1) as f64
    };
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let (slow, fast) = (geology(&world(1.5), Some(&weak)), geology(&world(2.0), Some(&weak)));
    assert!(mean_intensity(&fast) > mean_intensity(&slow), "{} vs {}", mean_intensity(&fast), mean_intensity(&slow));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-002"))]
fn cratons_stay_low() {
    // However hard the push and however weak its strength reads, a craton does not rise.
    let w = world(9.0);
    let craton = blocks_by(&w, |_, _| 1, &[Block { kind: BlockKind::Craton, age_ma: 3000.0, strength: 0.0 }]);
    assert_eq!(raised_share(&w, &geology(&w, Some(&craton)), -60.0..60.0, 0.0..100.0), 0.0);
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-003"))]
fn no_push_no_ranges() {
    // Plates parting, or standing still: nothing pushes, nothing rises, however weak.
    for cm_yr in [0.0, -5.0] {
        let w = world(cm_yr);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        assert!(uplift_cells(&w, &geology(&w, Some(&weak))).is_empty(), "{cm_yr} cm/yr");
    }
    // Pushed, the same ground rises only within reach of the edge.
    let w = world(5.0);
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let reach_deg = 4.0 * pc::push_reach_km(5.0, true) / 111.0;
    assert!(uplift_cells(&w, &geology(&w, Some(&weak))).iter().all(|&c| w.grid.center(c).to_lat_lon().lon_deg < reach_deg));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-004"))]
fn ranges_fade_with_the_push() {
    // One weak terrane pushed from its western edge: along the equator the range is
    // highest nearest the edge and falls away eastward, in many small steps.
    let w = world(5.0);
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let b = geology(&w, Some(&weak));
    let mut row: Vec<(f64, f64)> = uplift_cells(&w, &b)
        .into_iter()
        .filter(|&c| w.grid.center(c).to_lat_lon().lat_deg.abs() < 1.5)
        .map(|c| (w.grid.center(c).to_lat_lon().lon_deg, b.provinces.row_at(c).unwrap().elevation_intensity))
        .collect();
    row.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert!(row.len() > 5, "{row:?}");
    assert!(row.windows(2).all(|p| p[1].1 <= p[0].1 + 1e-9), "falls away from the edge: {row:?}");
    let (near, far) = (row[0].1, row[row.len() - 1].1);
    assert!(far < 0.25 * near, "fades out: {near} near the edge, {far} at its end");
    let steps = row.windows(2).filter(|p| p[1].1 < p[0].1).count();
    assert!(steps >= 5, "graded, not one height: {steps} steps");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-005"))]
fn a_hard_squeeze_makes_a_plateau() {
    // A fast collision into weak ground thickens it into a plateau behind the front range,
    // on the upper plate only; a slow one raises ranges and no plateau.
    let plateau = |cm_yr: f64| {
        let w = world(cm_yr);
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology(&w, Some(&weak));
        let cells: Vec<f64> = w.grid.cells().filter(|&c| kind_at(&b, c) == Some(GeologicProvince::OrogenicPlateau)).map(|c| w.grid.center(c).to_lat_lon().lon_deg).collect();
        (cells, raised_share(&w, &b, -20.0..20.0, 2.0..8.0))
    };
    let (fast, _) = plateau(5.0);
    assert!(fast.len() > 20 && fast.iter().all(|&lon| lon > 0.0), "{} plateau cells", fast.len());
    let (slow, raised) = plateau(1.5);
    assert!(slow.is_empty() && raised > 0.2, "{} plateau cells, {raised:.2} raised", slow.len());
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-006"))]
fn cratons_pass_the_push_on() {
    // A craton between 10°E and 30°E carries the push to the weak ground beyond it, which
    // the same width of weak ground would have soaked up.
    let w = world(5.0);
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let strip = blocks_by(&w, |_, lon| if (10.0..30.0).contains(&lon) { 2 } else { 1 }, &[blocks::terrane(300.0), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 }]);
    let beyond = |b: &Built| raised_share(&w, b, -20.0..20.0, 31.0..36.0);
    let (through_weak, through_craton) = (beyond(&geology(&w, Some(&weak))), beyond(&geology(&w, Some(&strip))));
    assert!(through_weak < 0.1 && through_craton > 0.5, "raised beyond 30°E: {through_weak:.2} through weak ground, {through_craton:.2} through a craton");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-RANGES-007"))]
fn a_push_bears_ahead_of_its_front() {
    // The western plate reaches only 15° from the equator: its front pushes east, ahead of
    // itself, and not north or south past its ends.
    let w = world_with(5.0, 15.0, |lat, lon| (lon < 0.0 && lat.abs() < 15.0 && lon > -40.0) || (lon >= 0.0 && lat.abs() < 55.0 && lon < 90.0));
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let b = geology(&w, Some(&weak));
    let (ahead, beside) = (raised_share(&w, &b, -5.0..5.0, 8.0..14.0), raised_share(&w, &b, 25.0..32.0, 1.0..5.0));
    assert!(ahead > 0.8 && beside < 0.2, "raised {ahead:.2} ahead of the front, {beside:.2} beside its end");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-001"))]
fn collisions_stop_where_ocean_goes_down() {
    // The western plate's continent reaches 42° from the equator, its ocean floor beyond:
    // the front range stands facing the continent, not facing the ocean floor.
    let w = world_with(5.0, 60.0, |lat, lon| (lon < 0.0 && lat.abs() < 42.0 && lon > -40.0) || (lon >= 0.0 && lat.abs() < 55.0 && lon < 90.0));
    let b = geology(&w, None);
    let range = |lat: std::ops::Range<f64>| {
        let cells: Vec<Cell> = w.grid.cells().filter(|&c| lat.contains(&w.grid.center(c).to_lat_lon().lat_deg.abs()) && (0.0..3.0).contains(&w.grid.center(c).to_lat_lon().lon_deg)).collect();
        cells.iter().filter(|&&c| kind_at(&b, c) == Some(GeologicProvince::CollisionOrogen)).count() as f64 / cells.len() as f64
    };
    let (facing_continent, facing_ocean) = (range(0.0..30.0), range(48.0..54.0));
    assert!(facing_continent > 0.8 && facing_ocean == 0.0, "front range: {facing_continent:.2} facing the continent, {facing_ocean:.2} facing ocean floor");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-004"))]
fn island_arcs_ride_over_ocean_floor() {
    // Two ocean plates converge at 5 cm/yr, the eastern floor 100 Myr old and the western
    // 20: bare, the older eastern floor sinks; with islands on every third row near the
    // edge, the eastern plate stays up over the younger floor.
    let trench_on = |islands: bool| {
        let w = world_with(5.0, 60.0, |lat, lon| islands && (0.0..4.0).contains(&lon) && (lat / 2.0).floor().rem_euclid(3.0) == 0.0);
        let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
        let floor: Vec<f32> = w.grid.cells().map(|c| if w.plates.owner.values[c as usize] == 1 { 100.0 } else { 20.0 }).collect();
        let b = build(
            &Plates {
                grid: &w.grid,
                plates: &w.plates,
                crust: &w.crust,
                age: Some(&floor),
                segments: &segments,
                plumes: None,
                upwellings: None,
                boundary_age: None,
                past: None,
                sags: None,
                radius_km: R,
                relief: 1.0,
            },
            &Seeds { provinces: 1, blocks: 2 },
            None,
            &GeologyParams::default(),
        );
        let trench = |plate: u32| w.grid.cells().filter(|&c| w.plates.owner.values[c as usize] == plate && kind_at(&b, c) == Some(GeologicProvince::OceanTrench)).count();
        (trench(1), trench(2))
    };
    let ((east_bare, west_bare), (east_isl, west_isl)) = (trench_on(false), trench_on(true));
    assert!(east_bare > 10 && west_bare == 0, "bare: trench cells {east_bare} east, {west_bare} west");
    assert!(west_isl > 10 && east_isl == 0, "islands east: trench cells {east_isl} east, {west_isl} west");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-002"))]
fn front_ranges_follow_the_local_convergence() {
    // The western plate turns about the pole: it converges at 5 cm/yr on the equator and
    // ~3.5 cm/yr at 45°, and the front range is built from the rate where it stands.
    let w = world(5.0);
    let b = geology(&w, None);
    let rate = |lat: f64| b.provinces.row_at(w.grid.locate(UnitVec3::from_lat_lon(lat, 1.0))).map(|p| (p.kind, p.convergence_rate_cm_yr));
    let (Some((GeologicProvince::CollisionOrogen, equator)), Some((GeologicProvince::CollisionOrogen, north))) = (rate(0.0), rate(45.0)) else { panic!("{:?} {:?}", rate(0.0), rate(45.0)) };
    assert!(equator >= 4.5 && north <= 4.0, "{equator} cm/yr on the equator, {north} at 45°N");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-001"))]
fn squeezed_crust_thickens() {
    // A collision into weak ground thickens the upper plate's crust behind its front,
    // most near it; the lower plate's and the far interior's stay as they were; ocean
    // crust is thin.
    let w = world(5.0);
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let b = geology(&w, Some(&weak));
    let at = |lon: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize]);
    let base = geoforge_crust::continental_km(300.0);
    assert!(at(4.0) > base + 10.0 && at(4.0) > at(20.0) && at(20.0) >= at(60.0), "{} near, {} farther, {} far", at(4.0), at(20.0), at(60.0));
    assert!((at(-20.0) - geoforge_crust::continental_km(0.0)).abs() < 1.0 && (at(120.0) - geoforge_crust::OCEAN_KM).abs() < 1e-6, "{} lower plate, {} ocean", at(-20.0), at(120.0));
    // Past 70 km the root founders.
    let fast = geology(&world(20.0), Some(&weak));
    assert!(fast.thickness.iter().all(|&t| f64::from(t) <= geoforge_crust::MAX_KM) && f64::from(fast.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize]) > at(4.0));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-002"))]
fn advancing_plates_thicken_their_margin() {
    // Ocean floor sinks under a continent at 5 cm/yr: with the continent standing still,
    // its margin keeps its crust; advancing on the trench at 3 cm/yr, it thickens.
    let margin = |advance: f64| {
        let mut w = world_with(5.0 - advance, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
        let deg_per_myr = (-advance * 10.0 / R).to_degrees();
        w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology(&w, Some(&weak));
        f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize])
    };
    let base = geoforge_crust::continental_km(300.0);
    assert!(margin(0.0) < base + 1.0 && margin(3.0) > base + 3.0, "{} standing, {} advancing, {base} base", margin(0.0), margin(3.0));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-010"))]
fn retreating_plates_stretch_their_backarc() {
    // Ocean floor sinks under a continent at 5 cm/yr: with the continent standing still its
    // back-arc keeps its crust; pulling away from the trench at 3 cm/yr, the back-arc thins
    // while the forearc and the far interior stay as they were.
    let crust_at = |retreat: f64| {
        let mut w = world_with(5.0 + retreat, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
        let deg_per_myr = (retreat * 10.0 / R).to_degrees();
        w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology_floored(&w, Some(&weak), Some(40.0), Some(70.0));
        let at = |lon: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize]);
        (at(1.0), at(6.0), at(30.0))
    };
    let ((fore0, back0, far0), (fore3, back3, far3)) = (crust_at(0.0), crust_at(3.0));
    assert!(back3 < back0 - 2.0, "back-arc {back3:.1} km pulling away, {back0:.1} standing");
    assert!((fore3 - fore0).abs() < 0.5 && (far3 - far0).abs() < 0.1, "forearc {fore3:.1} / {fore0:.1}, far {far3:.1} / {far0:.1}");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-011"))]
fn backarcs_open_over_one_episode() {
    // A continent pulling away from its trench at 3 cm/yr: a trench younger than an episode
    // stretches its back-arc less the younger it is; older ones all stretch it as one does.
    let back = |edge_ma: f32| {
        let mut w = world_with(8.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
        let deg_per_myr = (3.0 * 10.0 / R).to_degrees();
        w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology_floored(&w, Some(&weak), Some(edge_ma), Some(70.0));
        f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 6.0)) as usize])
    };
    let (young, episode, old) = (back(5.0), back(pc::BACKARC_EPISODE_MYR as f32), back(200.0));
    assert!(young > episode + 1.0, "{young:.1} km behind a 5 Myr trench, {episode:.1} behind one an episode old");
    assert!((old - episode).abs() < 0.1, "{old:.1} km behind a 200 Myr trench, {episode:.1} behind one an episode old");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-007"))]
fn young_slabs_anchor_less() {
    // A continent advancing at 3 cm/yr on a trench where ocean floor sinks at 5: over old,
    // thick slab its margin thickens; over young, buoyant slab it hardly does.
    let margin = |floor_ma: f32| {
        let mut w = world_with(2.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
        let deg_per_myr = (-3.0 * 10.0 / R).to_degrees();
        w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
        let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
        let b = geology_floored(&w, Some(&weak), Some(40.0), Some(floor_ma));
        f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(0.0, 4.0)) as usize])
    };
    let base = geoforge_crust::continental_km(300.0);
    assert!(margin(70.0) > base + 3.0 && margin(10.0) < base + 0.5, "{} over old slab, {} over young, {base} base", margin(70.0), margin(10.0));
    assert!(pc::slab_anchor(10.0) == 0.0 && pc::slab_anchor(70.0) == 1.0 && pc::slab_anchor(40.0) > 0.3 && pc::slab_anchor(40.0) < 0.7);
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-008"))]
fn slabs_shorten_most_at_their_middle() {
    // A continent advancing at 3 cm/yr on a trench 12 000 km long over old slab: its
    // margin thickens most mid-slab and hardly within a few hundred km of the slab's ends.
    let mut w = world_with(2.0, 60.0, |lat, lon| lat.abs() < 55.0 && (0.0..90.0).contains(&lon));
    let deg_per_myr = (-3.0 * 10.0 / R).to_degrees();
    w.plates.table.insert(Key(1), Plate { name: "P1".into(), euler_pole: UnitVec3::NORTH, rate_deg_per_myr: deg_per_myr, seed_point: UnitVec3::from_lat_lon(0.0, 45.0) });
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let b = geology_floored(&w, Some(&weak), Some(40.0), Some(70.0));
    let at = |lat: f64| f64::from(b.thickness[w.grid.locate(UnitVec3::from_lat_lon(lat, 4.0)) as usize]);
    let base = geoforge_crust::continental_km(300.0);
    assert!(at(0.0) > base + 3.0 && at(51.0) - base < 0.5 * (at(0.0) - base), "{} mid-slab, {} by its end, {base} base", at(0.0), at(51.0));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-009"))]
fn slab_pushes_reach_less_far() {
    // An ocean slab couples to the plate over it more weakly than a collision, and its
    // push fades within a belt a few hundred km wide.
    assert!(pc::push_reach_km(8.0, false) < pc::push_reach_km(2.0, true) && pc::push_reach_km(8.0, false) <= 600.0);
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-002"))]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-003"))]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PLUMES-004"))]
fn plumes_leave_tracks() {
    // Two plumes under the western plate, moving east at 12 cm/yr: one under its ocean,
    // one under its continent. Each leaves a track anchored on it, and the given plumes
    // stand in for drawn ones.
    let w = world(12.0);
    let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
    let at = [w.grid.locate(UnitVec3::from_lat_lon(20.0, -50.0)), w.grid.locate(UnitVec3::from_lat_lon(-20.0, -25.0))];
    let mut given = vec![0.0f32; w.grid.len()];
    for c in at {
        given[c as usize] = 1.0;
    }
    let b = build(
        &Plates {
            grid: &w.grid,
            plates: &w.plates,
            crust: &w.crust,
            age: None,
            segments: &segments,
            plumes: Some(&given),
            upwellings: None,
            boundary_age: None,
            past: None,
            sags: None,
            radius_km: R,
            relief: 1.0,
        },
        &Seeds { provinces: 1, blocks: 2 },
        None,
        &GeologyParams::default(),
    );
    assert_eq!(b.plumes, given);
    for (c, kind) in at.into_iter().zip([GeologicProvince::OceanicHotspotTrack, GeologicProvince::ContinentalHotspotTrack]) {
        assert!(b.provinces.table.rows.values().any(|p| p.kind == kind && p.anchor == Some(w.grid.center(c))), "{kind:?}");
    }
    // Drawn, a world Earth's size has about forty, and two upwellings at opposite ends.
    let drawn = geology(&w, None);
    assert!((35..=40).contains(&drawn.plumes.iter().filter(|&&v| v > 0.0).count()));
    let ups: Vec<UnitVec3> = w.grid.cells().filter(|&c| drawn.upwellings[c as usize] > 0.0).map(|c| w.grid.center(c)).collect();
    assert!(ups.len() == 2 && ups[0].angle_to(ups[1]).to_degrees() > 176.0);
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-008"))]
fn painted_belts_become_old_belts() {
    // Still plates; a belt painted from 20°E to 40°E across a terrane.
    let w = world(0.0);
    let painted = blocks_by(&w, |_, lon| if (20.0..40.0).contains(&lon) { 2 } else { 1 }, &[blocks::terrane(300.0), blocks::belt(60.0)]);
    let b = geology(&w, Some(&painted));
    let belt: Vec<Cell> = w.grid.cells().filter(|&c| painted.owner.values[c as usize] == 2).collect();
    let old = belt.iter().filter(|&&c| b.provinces.row_at(c).is_some_and(|p| p.kind == GeologicProvince::PaleoOrogen && p.age_ma == 60.0)).count();
    assert!(old * 10 >= belt.len() * 9, "{old} of {}", belt.len());
    // No suture runs along a belt's edges.
    assert!(b.timeline.events.rows.values().all(|e| !e.note.starts_with("two old blocks welded")));
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-003"))]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-004"))]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-005"))]
fn edge_ages_set_the_shortening() {
    // The same collision run 20 and 60 Myr: the longer adds more crust behind its front.
    let w = world(5.0);
    let weak = blocks_by(&w, |_, _| 1, &[blocks::terrane(300.0)]);
    let added = |b: &Built| w.grid.cells().filter(|&c| w.plates.owner.values[c as usize] == 1).map(|c| f64::from(b.thickness[c as usize]) * w.grid.area_sr(c)).sum::<f64>();
    let (young, old) = (geology_aged(&w, Some(&weak), Some(20.0)), geology_aged(&w, Some(&weak), Some(60.0)));
    assert!(added(&old) > added(&young) * 1.01, "{} after 60 Myr, {} after 20", added(&old), added(&young));
    assert!(young.boundary_age.iter().all(|&t| t == 20.0));
    // Given on a third of an edge's cells (a neighbouring pair's, met at a triple
    // junction), an age is not the edge's; on two-thirds it is.
    let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
    let on_share = |k: usize| {
        let mut given = vec![0.0f32; w.grid.len()];
        for s in &segments {
            for (j, &c) in s.cells.iter().enumerate() {
                if j % 3 < k {
                    given[c as usize] = 10.0;
                }
            }
        }
        edge_ages(&segments, Some(&given), 1)
    };
    assert!(on_share(1).iter().zip(&segments).filter(|(_, s)| s.cells.len() >= 6).all(|(&t, _)| t == geoforge_crust::EDGE_AGE_UNKNOWN_MYR));
    assert!(on_share(2).iter().all(|&t| t == 10.0));
    // Drawn, every convergent edge between the same two plates has run as long, within
    // the range.
    let drawn = geology_aged(&w, Some(&weak), None);
    let mut by_pair: BTreeMap<(u64, u64), Vec<f32>> = BTreeMap::new();
    for s in segments.iter().filter(|s| s.kind == BoundaryKind::Convergent) {
        by_pair.entry((s.a.0.min(s.b.0), s.a.0.max(s.b.0))).or_default().extend(s.cells.iter().map(|&c| drawn.boundary_age[c as usize]));
    }
    assert!(!by_pair.is_empty());
    for ages in by_pair.values() {
        let (lo, hi) = pc::EDGE_AGE_MYR;
        assert!(ages.iter().all(|&t| (lo..hi).contains(&f64::from(t)) && t == ages[0]), "{ages:?}");
    }
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-THICKNESS-006"))]
fn no_magma_over_a_flat_slab() {
    // Ocean floor sinks eastward under a continent at 6 cm/yr; a plume's track rides it to
    // the trench at the equator, flattening the slab there: the arc above loses its magma,
    // and the arc far from the track keeps it.
    let w = world_with(6.0, 60.0, |_, lon| (0.0..90.0).contains(&lon));
    let segments = boundaries::analyze(&w.grid, &w.plates, R, &BoundaryParams::default());
    let ages = vec![40.0f32; w.grid.len()];
    let build_with = |plume: bool| {
        let mut plumes = vec![0.0f32; w.grid.len()];
        if plume {
            plumes[w.grid.locate(UnitVec3::from_lat_lon(0.0, -6.0)) as usize] = 1.0;
        }
        build(
            &Plates {
                grid: &w.grid,
                plates: &w.plates,
                crust: &w.crust,
                age: None,
                segments: &segments,
                plumes: Some(&plumes),
                upwellings: None,
                boundary_age: Some(&ages),
                past: None,
                sags: None,
                radius_km: R,
                relief: 1.0,
            },
            &Seeds { provinces: 1, blocks: 2 },
            None,
            &GeologyParams::default(),
        )
    };
    let (flat, steep) = (build_with(true), build_with(false));
    let arc: Vec<Cell> = w.grid.cells().filter(|&c| steep.provinces.row_at(c).is_some_and(|p| p.kind == GeologicProvince::VolcanicArc)).collect();
    let lat = |c: Cell| w.grid.center(c).to_lat_lon().lat_deg.abs();
    let lost = |keep: &dyn Fn(f64) -> bool| {
        let cells: Vec<Cell> = arc.iter().copied().filter(|&c| keep(lat(c))).collect();
        cells.iter().map(|&c| f64::from(steep.thickness[c as usize] - flat.thickness[c as usize])).sum::<f64>() / cells.len().max(1) as f64
    };
    let (over, beyond) = (lost(&|l| l < 3.0), lost(&|l| l > 30.0));
    assert!(over > geoforge_crust::arc_km(6.0, 40.0) * 0.6 && beyond.abs() < 0.5, "the flat slab takes {over:.1} km over it, {beyond:.1} far from it ({} arc cells)", arc.len());
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-BLOCKS-009"))]
fn geology_compiles_the_past() {
    use geoforge_products::history::{EventKind, EventProperties, Geometry, PastEvent, PastEvents, TerraneOrigin};
    let grid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
    let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(1), "Test");
    let ctx = RunContext { root_seed: geoforge_core::seed::Seed(7), body: &body, grid: &grid };
    let mut all = Products::new();
    all.extend(geoforge_tectonics::Tectonics::run(&ctx, &all, &Default::default()).unwrap());
    let tectonics = all.clone();
    let drawn = Geology::run(&ctx, &tectonics, &GeologyParams::default()).unwrap();
    assert!(drawn.past_events().is_some_and(|p| !p.features.is_empty()), "a past drawn to edit");
    assert_eq!(drawn.past_events(), Geology::run(&ctx, &tectonics, &GeologyParams::default()).unwrap().past_events(), "the same past each time");
    let mut none = tectonics.clone();
    none.insert(ProductData::PastEvents(PastEvents::default()));
    let first = Geology::run(&ctx, &none, &GeologyParams::default()).unwrap();
    assert!(first.stretching().unwrap().values.iter().all(|&b| b == 1.0), "nothing stretched");
    let (blocks, crust) = (first.blocks().unwrap(), &tectonics.crust_type().unwrap().values);
    let c = grid.cells().find(|&c| crust[c as usize] == CrustType::Continental && blocks.row_at(c).is_some_and(|b| b.kind != BlockKind::Craton)).unwrap();
    let own = blocks.row_at(c).unwrap().age_ma;
    assert!((f64::from(first.thermotectonic_age().unwrap().values[c as usize]) - own).abs() < 1e-3, "no events: the block's age");
    let ll = grid.center(c).to_lat_lon();
    let head = PastEvent {
        geometry: Geometry::MultiPoint { coordinates: vec![[ll.lon_deg, ll.lat_deg]] },
        properties: EventProperties { name: String::new(), kind: EventKind::Terrane { age_ma: 10.0, origin: TerraneOrigin::Arc, radius_km: 300.0 } },
    };
    let mut edited = tectonics.clone();
    edited.insert(ProductData::PastEvents(PastEvents { features: vec![head] }));
    let second = Geology::run(&ctx, &edited, &GeologyParams::default()).unwrap();
    assert!((second.thermotectonic_age().unwrap().values[c as usize] - 10.0).abs() < 1e-3, "edited events compile");
    assert!(second.past_events().is_none(), "the given past is kept");
    let mut given = edited;
    given.insert(ProductData::ThermotectonicAge(Field::from_values(grid.spec(), vec![5.0; grid.len()])));
    assert!(Geology::run(&ctx, &given, &GeologyParams::default()).unwrap().thermotectonic_age().is_none(), "a given age stands");
}

#[test]
#[cfg_attr(any(), bloomery("SURFACE-GEOLOGY-PROVINCES-005"))]
fn filled_sags_are_interior_basins() {
    // The plates part, so the eastern continent's edges are rifted margins and its inside is
    // still; two sags of 300 Ma, one there and one from the margin in, and one of 150 Ma
    // across the belt (200 Ma) painted between 15°N and 25°N.
    let w = world(-3.0);
    let ll = |c: Cell| w.grid.center(c).to_lat_lon();
    let rows = [Block { kind: BlockKind::Terrane, age_ma: 1000.0, strength: 0.5 }, Block { kind: BlockKind::Belt, age_ma: 200.0, strength: 0.5 }];
    let blocks = blocks_by(&w, |lat, _| 1 + u32::from((15.0..25.0).contains(&lat)), &rows);
    let sag = |lat: f64, lon: f64| match lat {
        lat if (-30.0..-10.0).contains(&lat) && (0.0..60.0).contains(&lon) => Some(300.0),
        lat if (10.0..30.0).contains(&lat) && (50.0..60.0).contains(&lon) => Some(150.0),
        lat if (10.0..30.0).contains(&lat) && (30.0..40.0).contains(&lon) => Some(300.0),
        _ => None,
    };
    let sags: Vec<Option<f64>> = w.grid.cells().map(|c| sag(ll(c).lat_deg, ll(c).lon_deg)).collect();
    let (plain, b) = (geology(&w, Some(&blocks)), geology_sagged(&w, Some(&blocks), (Some(40.0), None), Some(&sags)));
    let mut kept = 0;
    for c in w.grid.cells() {
        let (was, is) = (plain.provinces.row_at(c).unwrap(), b.provinces.row_at(c).unwrap());
        let still = match was.kind {
            GeologicProvince::Craton | GeologicProvince::Platform => true,
            GeologicProvince::PaleoOrogen => sags[c as usize].is_some_and(|failed| was.age_ma > failed),
            _ => false,
        };
        match sags[c as usize] {
            Some(failed) if still => assert_eq!((is.kind, is.age_ma), (GeologicProvince::IntracratonicBasin, failed), "a basin as old as its rift at {:?}", ll(c)),
            sag => {
                assert_eq!(is.kind, was.kind, "other ground keeps its province at {:?}", ll(c));
                kept += usize::from(sag.is_some());
            }
        }
    }
    let basins = b.provinces.table.rows.values().filter(|p| p.kind == GeologicProvince::IntracratonicBasin).count();
    assert!(basins >= 3 && kept > 20, "{basins} basins, {kept} cells of sag left to margins and the younger belt");
}
