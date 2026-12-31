//! A world's past: events on today's map ([`PastEvents`]) and the fields compiled from them.
//!
//! Events stay where their ground is now. [`thermotectonic_age`] compiles them into when each
//! cell's lithosphere was last heated or reworked, [`roots`] into the roots past collisions
//! left and [`stretching`] into how far rifts thinned the crust; nothing downstream reads the
//! events. [`blocks`] divides the continents into the old blocks the past is drawn on.

pub mod blocks;

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::seed::mix;
use geoforge_core::shapes::Partition;
use geoforge_products::history::{EventKind, EventProperties, Geometry, PastEvent, PastEvents, Side, TerraneOrigin};
use geoforge_products::surface::{Block, BlockKind, CrustType};
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

/// An event's heat fades over this distance past its edge, km: about a lithosphere's
/// thickness, so heated ground grades into cold rather than stepping.
pub const HEAT_EDGE_KM: f64 = 200.0;
/// A collision's root and a rift's stretching fade over this distance past their edge, km:
/// about the width over which crust flexes.
pub const CRUST_EDGE_KM: f64 = 100.0;
/// Continental crust in no block is this old, Ma (the elevation layer's default too).
pub const UNBLOCKED_AGE_MA: f64 = 500.0;

/// The ground the past is compiled onto.
pub struct Ground<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub crust: &'a [CrustType],
    /// Ocean floor's age, Ma; zero where none is given.
    pub crust_age: Option<&'a [f32]>,
    pub blocks: Option<&'a Partition<Block>>,
}

/// When each cell's lithosphere was last reworked, Ma: the youngest event covering it that
/// rebuilt the lithosphere (an orogeny, an accreted terrane, a subducting slab's heat, an
/// active rift), blended into the ground around over [`HEAT_EDGE_KM`] past the event's edge,
/// and its block's age where no event reaches. A plume head and a failed rift leave the
/// lithosphere's age alone: their heat is gone in ~60 Myr (McKenzie 1978), and young plume
/// heads stand over plumes still rising (Ethiopia over Afar, the Columbia River over
/// Yellowstone). Cratons keep their block's age; ocean floor carries its crust's age.
#[must_use]
pub fn thermotectonic_age(ground: &Ground<'_>, past: &PastEvents) -> Vec<f32> {
    let footprints = footprints(past, ground.radius_km, reworks);
    let edge = HEAT_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .into_par_iter()
        .map(|c| {
            let i = c as usize;
            if ground.crust[i] == CrustType::Oceanic {
                return ground.crust_age.map_or(0.0, |a| a[i]);
            }
            let block = ground.blocks.and_then(|b| b.row_at(c));
            let own = block.map_or(UNBLOCKED_AGE_MA, |b| b.age_ma);
            if block.is_some_and(|b| b.kind == BlockKind::Craton) {
                return own as f32;
            }
            let p = ground.grid.center(c);
            let age = footprints.iter().filter_map(|f| f.outside(p).map(|d| f.age + (own - f.age) * smoothstep(0.0, edge, d))).fold(own, f64::min);
            age as f32
        })
        .collect()
}

/// A subduction margin of today's plates on a continent: the upper plate's key and its cells
/// along the trench.
pub struct Margin {
    pub upper: u32,
    pub cells: Vec<Cell>,
}

/// How long ago the terranes a margin accreted were welded on, Ma (drawn between): within
/// the present supercontinent cycle, as the Cordillera's, the Andes' and Tibet's were.
pub const ACCRETED_AGE_MA: (f64, f64) = (100.0, 250.0);
/// How far inland of its trench a margin's accreted terranes reach, km (drawn between): from
/// an arc's own width to a broad accretionary orogen's.
pub const ACCRETED_REACH_KM: (f64, f64) = (500.0, 1500.0);
/// Drawn areas are written as points this far apart, each covering as far round it.
pub const DRAWN_SPACING_KM: f64 = 150.0;

/// A generated world's past where none is given, drawn backward from its present:
/// continents grow outward at their subduction margins, so the upper plate's continental
/// ground within a drawn reach of each trench is a terrane accreted within the present
/// cycle (a drawn age), written as points [`DRAWN_SPACING_KM`] apart. `owner` is each cell's
/// plate; `upwellings` are the centres of the mantle's upwellings (none: plume heads fall
/// anywhere); `vigour` is the world's tectonic vigour against Earth's (its interior's events
/// come that much more often); the same `seed` draws the same past.
#[must_use]
pub fn drawn(ground: &Ground<'_>, owner: &[u32], margins: &[Margin], (upwellings, vigour): (&[UnitVec3], f64), seed: u64) -> PastEvents {
    let grid = ground.grid;
    let mut features = Vec::new();
    for m in margins {
        let mut rng = stream(seed, STREAM_MARGIN, u64::from(m.upper));
        let age_ma = rng.gen_range(ACCRETED_AGE_MA.0..ACCRETED_AGE_MA.1);
        let reach = rng.gen_range(ACCRETED_REACH_KM.0..ACCRETED_REACH_KM.1) / ground.radius_km;
        let on = |c: Cell| owner[c as usize] == m.upper && ground.crust[c as usize] == CrustType::Continental;
        let d = distance_field(grid, m.cells.iter().copied().filter(|&c| on(c)), reach, on);
        let cells: Vec<Cell> = (0..grid.len() as Cell).filter(|&c| d[c as usize] <= reach && on(c)).collect();
        let coordinates = lattice(grid, &cells, DRAWN_SPACING_KM / ground.radius_km);
        if !coordinates.is_empty() {
            let kind = EventKind::Terrane { age_ma, origin: TerraneOrigin::Arc, radius_km: DRAWN_SPACING_KM };
            features.push(PastEvent { geometry: Geometry::MultiPoint { coordinates }, properties: EventProperties { name: format!("accreted margin of plate {}", m.upper), kind } });
        }
    }
    features.extend(interior(ground, upwellings, vigour, seed));
    PastEvents { features }
}

/// A drifted world's past: the forward run's own events (`run`: its rifts, aulacogens,
/// collisions and the sutures its supercontinent was gathered along), with the `drawn` past's
/// events the run does not give (accreted margins, plume heads, young domes, and the failed
/// rifts older than the run: every drawn one is, see [`SAG_AGE_MA`]); the sutures come from
/// the run.
#[must_use]
pub fn drifted(drawn: PastEvents, run: &PastEvents) -> PastEvents {
    let mut features: Vec<PastEvent> = drawn.features.into_iter().filter(|e| !matches!(e.properties.kind, EventKind::Collision { .. })).collect();
    features.extend(run.features.iter().cloned());
    PastEvents { features }
}

/// Each drawn event's own random stream, from the world's seed, the kind of event and which
/// one it is: an event drawn differently at another resolution (a coast a cell over) moves
/// none of the others, so the same seed draws the same past at any resolution.
fn stream(seed: u64, kind: u64, which: u64) -> StdRng {
    const MIX: u64 = 0x9E37_79B9_7F4A_7C15;
    StdRng::seed_from_u64(seed ^ kind.wrapping_mul(MIX).rotate_left(17) ^ which.wrapping_add(1).wrapping_mul(MIX))
}
const STREAM_MARGIN: u64 = 1;
const STREAM_PLUME_HEAD: u64 = 2;
const STREAM_SAG: u64 = 3;
const STREAM_COLLISION: u64 = 4;
const STREAM_DOME: u64 = 5;
/// The stream that settles how many of a kind there are.
const COUNT: u64 = u64::MAX;

/// How far from the nearest upwelling's centre a plume head erupts, degrees (a Gaussian's
/// width): plume heads rise where plumes do, round the upwellings (Earth's large igneous
/// provinces erupted over the edges of the deep mantle's two hot piles: Burke & Torsvik 2004;
/// its young domes all stand on the African one: Afar, Kenya, Arabia's harrats, Morocco).
pub const PLUME_HEAD_SPREAD_DEG: f64 = 45.0;
/// How fast plates carry a plume head away from where it rose, degrees per Myr (~2.5 cm/yr,
/// a continent's pace): an older head's place says less about today's upwellings.
pub const PLUME_HEAD_DRIFT_DEG_PER_MYR: f64 = 0.25;

/// The chance a plume head of `age_ma` is kept at `p`: a Gaussian in the angle to the nearest
/// upwelling, widening as the plates carry heads away; even where there are none.
#[must_use]
pub fn plume_head_weight(p: UnitVec3, upwellings: &[UnitVec3], age_ma: f64) -> f64 {
    let width = PLUME_HEAD_SPREAD_DEG + PLUME_HEAD_DRIFT_DEG_PER_MYR * age_ma;
    upwellings.iter().map(|u| (-(p.angle_to(*u).to_degrees() / width).powi(2)).exp()).fold(if upwellings.is_empty() { 1.0 } else { 0.0 }, f64::max)
}

/// How much continental crust one plume head reaches within [`PLUME_HEAD_AGE_MA`], km²: about
/// ten large igneous provinces erupted on Earth's ~190 million km² of continental crust in
/// the last 300 Myr (Siberia, Emeishan, the Central Atlantic, Karoo, Paraná, Rajmahal,
/// Deccan, Ethiopia, the Columbia River).
pub const PLUME_HEAD_EVERY_KM2: f64 = 19e6;
/// When drawn plume heads arrived, Ma (drawn between).
pub const PLUME_HEAD_AGE_MA: (f64, f64) = (0.0, 300.0);
/// How much crust a drawn plume head adds across its reach, km (drawn between): a flood
/// basalt's 1–2 km of lava and the magma ponded under the crust.
pub const PLUME_HEAD_ADDED_KM: (f64, f64) = (2.0, 6.0);
/// How far round its centre a plume head heats the lithosphere, km (drawn between): a head
/// some 1000 km across flattens to twice that under a plate (Campbell & Griffiths 1990).
pub const PLUME_HEAD_RADIUS_KM: (f64, f64) = (500.0, 1000.0);
/// How much continental crust one young dome reaches within [`DOME_AGE_MA`], km²: four
/// heated Earth's ~190 million km² of continental crust in the last 20 Myr, plume heads that
/// spread under lithosphere thinned to 60–80 km and erupted little (Mongolia's Hangay,
/// Arabia's harrats, the Kenya dome, the Moroccan hot line).
pub const DOME_EVERY_KM2: f64 = 47.5e6;
/// When drawn young domes rose, Ma (drawn between).
pub const DOME_AGE_MA: (f64, f64) = (5.0, 20.0);
/// How far round its centre a young dome heats the lithosphere, km (drawn between).
pub const DOME_RADIUS_KM: (f64, f64) = (500.0, 700.0);
/// How much continental crust one interior sag reaches, km²: Earth's large intracratonic
/// basins, most over failed Palaeozoic or early Mesozoic rifts (West Siberia, Dniepr–Donets,
/// Michigan, Illinois, Amazonas, Paraná, Congo, Taoudeni, Canning, Tarim).
pub const SAG_EVERY_KM2: f64 = 13e6;
/// When drawn interior rifts failed, Ma (drawn between): old enough that their heat has
/// gone and only the thinned crust's sag is left, and before a drifted world's run starts.
pub const SAG_AGE_MA: (f64, f64) = (250.0, 550.0);
/// How far a drawn interior rift stretched its crust (β, drawn between).
pub const SAG_BETA: (f64, f64) = (1.2, 1.6);
/// A drawn interior rift's width and length, km (each drawn between).
pub const SAG_WIDTH_KM: (f64, f64) = (250.0, 500.0);
pub const SAG_LENGTH_KM: (f64, f64) = (600.0, 1800.0);
/// The most either half of a drawn interior rift turns off a straight line along its length, °.
pub const SAG_TURN_DEG: f64 = 60.0;

/// How much continental crust carries one belt of an ocean closed within [`COLLISION_AGE_MA`],
/// km²: Earth's continents (~205 million km² of crust) hold eleven from 60 to 250 Ma (the
/// Sevier and Laramide, Mongol–Okhotsk, Verkhoyansk–Kolyma, Qinling–Dabie, the Cimmerian, the
/// Cape Fold Belt...) and about as many again per Myr from 250 to 540 Ma (the Variscan,
/// Alleghenian, Uralian, Caledonian, Tien Shan and Lachlan belts...), ~27 in all.
pub const COLLISION_EVERY_KM2: f64 = 7.5e6;
/// When a drawn suture's collision ended, Ma: since the Cambrian.
pub const COLLISION_AGE_MA: (f64, f64) = (60.0, 540.0);
/// A drawn suture's belt across, km (Earth's 200–600).
pub const COLLISION_WIDTH_KM: (f64, f64) = (200.0, 600.0);
/// A drawn suture's length, km (Earth's 300–2700).
pub const COLLISION_LENGTH_KM: (f64, f64) = (500.0, 2500.0);

/// The interior of a generated world's continents: plume heads that heated them (Africa's
/// swells, the Deccan) and failed rifts whose thinned crust sagged into broad basins (the
/// Congo, West Siberia), each placed at random on continental crust (a point drawn evenly
/// over the sphere until one falls on it), as many as Earth's rates give for the continental
/// area.
fn interior(ground: &Ground<'_>, upwellings: &[UnitVec3], vigour: f64, seed: u64) -> Vec<PastEvent> {
    let grid = ground.grid;
    let continental = |c: Cell| ground.crust[c as usize] == CrustType::Continental;
    let area_km2 = grid.cells().filter(|&c| continental(c)).map(|c| grid.area_sr(c)).sum::<f64>() * ground.radius_km * ground.radius_km;
    let mut out = Vec::new();
    if area_km2 <= 0.0 {
        return out;
    }
    let count = |every: f64, kind: u64| {
        let n = area_km2 * vigour / every;
        n.floor() as usize + usize::from(stream(seed, kind, COUNT).gen_range(0.0..1.0) < n.fract())
    };
    // A point drawn evenly over the sphere, kept on continental crust with chance `weight`.
    // Bounded so small continents far from upwellings fall back to weighted continental selection.
    let cont_cells: Vec<Cell> = grid.cells().filter(|&c| continental(c)).collect();
    let place_by = |rng: &mut StdRng, weight: &dyn Fn(UnitVec3) -> f64| {
        for _ in 0..10_000 {
            let z: f64 = rng.gen_range(-1.0..1.0);
            let p = UnitVec3::from_lat_lon(z.asin().to_degrees(), rng.gen_range(-180.0..180.0));
            if continental(grid.locate(p)) && rng.gen_range(0.0..1.0) < weight(p) {
                return p;
            }
        }
        let weights: Vec<f64> = cont_cells.iter().map(|&c| (grid.area_sr(c) * weight(grid.center(c))).max(0.0)).collect();
        let total: f64 = weights.iter().sum();
        if total > 0.0 {
            let mut pick = rng.gen_range(0.0..total);
            for (&c, &w) in cont_cells.iter().zip(&weights) {
                pick -= w;
                if pick <= 0.0 {
                    return grid.center(c);
                }
            }
        }
        grid.center(cont_cells[rng.gen_range(0..cont_cells.len())])
    };
    let place = |rng: &mut StdRng| place_by(rng, &|_| 1.0);
    let lon_lat = |p: UnitVec3| {
        let ll = p.to_lat_lon();
        [(ll.lon_deg * 1e3).round() / 1e3, (ll.lat_deg * 1e3).round() / 1e3]
    };
    for i in 0..count(PLUME_HEAD_EVERY_KM2, STREAM_PLUME_HEAD) {
        let rng = &mut stream(seed, STREAM_PLUME_HEAD, i as u64);
        let age_ma = rng.gen_range(PLUME_HEAD_AGE_MA.0..PLUME_HEAD_AGE_MA.1);
        let at = place_by(rng, &|p| plume_head_weight(p, upwellings, age_ma));
        let kind = EventKind::PlumeHead { age_ma, radius_km: rng.gen_range(PLUME_HEAD_RADIUS_KM.0..PLUME_HEAD_RADIUS_KM.1), added_km: rng.gen_range(PLUME_HEAD_ADDED_KM.0..PLUME_HEAD_ADDED_KM.1) };
        out.push(PastEvent { geometry: Geometry::Point { coordinates: lon_lat(at) }, properties: EventProperties { name: format!("plume head {}", i + 1), kind } });
    }
    for i in 0..count(DOME_EVERY_KM2, STREAM_DOME) {
        let rng = &mut stream(seed, STREAM_DOME, i as u64);
        let age_ma = rng.gen_range(DOME_AGE_MA.0..DOME_AGE_MA.1);
        let at = place_by(rng, &|p| plume_head_weight(p, upwellings, age_ma));
        let kind = EventKind::PlumeHead { age_ma, radius_km: rng.gen_range(DOME_RADIUS_KM.0..DOME_RADIUS_KM.1), added_km: 0.0 };
        out.push(PastEvent { geometry: Geometry::Point { coordinates: lon_lat(at) }, properties: EventProperties { name: format!("young dome {}", i + 1), kind } });
    }
    // A line through a point drawn on the continent, `length` km long, each half turning
    // evenly by up to `turn`° off straight.
    let line = |rng: &mut StdRng, (shortest, longest): (f64, f64), turn: f64| {
        let mid = place(rng);
        let bearing = rng.gen_range(0.0..360.0);
        let half = rng.gen_range(shortest..longest) / 2.0 / ground.radius_km;
        let steps = (half.to_degrees().ceil() as usize).max(1);
        let turns = if turn > 0.0 { [rng.gen_range(-turn..turn), rng.gen_range(-turn..turn)] } else { [0.0; 2] };
        // How far along its half a point lies sets how far it has swung off the line's bearing.
        let at = |t: f64| mid.travel(bearing + turns[usize::from(t > 0.0)] * t.abs() / 2.0, half * t);
        // Longitudes run on past ±180° rather than jump, so the line stays short.
        let mut coordinates: Vec<[f64; 2]> = (0..=2 * steps).map(|k| lon_lat(at(k as f64 / steps as f64 - 1.0))).collect();
        for k in 1..coordinates.len() {
            let prev = coordinates[k - 1][0];
            coordinates[k][0] += 360.0 * ((prev - coordinates[k][0]) / 360.0).round();
        }
        Geometry::LineString { coordinates }
    };
    for i in 0..count(SAG_EVERY_KM2, STREAM_SAG) {
        let rng = &mut stream(seed, STREAM_SAG, i as u64);
        let geometry = line(rng, SAG_LENGTH_KM, SAG_TURN_DEG);
        let kind =
            EventKind::Rift { age_ma: rng.gen_range(SAG_AGE_MA.0..SAG_AGE_MA.1), beta: rng.gen_range(SAG_BETA.0..SAG_BETA.1), failed: true, width_km: rng.gen_range(SAG_WIDTH_KM.0..SAG_WIDTH_KM.1) };
        out.push(PastEvent { geometry, properties: EventProperties { name: format!("failed rift {}", i + 1), kind } });
    }
    for i in 0..count(COLLISION_EVERY_KM2, STREAM_COLLISION) {
        let rng = &mut stream(seed, STREAM_COLLISION, i as u64);
        let geometry = line(rng, COLLISION_LENGTH_KM, 0.0);
        let kind = EventKind::Collision { age_ma: rng.gen_range(COLLISION_AGE_MA.0..COLLISION_AGE_MA.1), width_km: rng.gen_range(COLLISION_WIDTH_KM.0..COLLISION_WIDTH_KM.1), root_km: None };
        out.push(PastEvent { geometry, properties: EventProperties { name: format!("suture {}", i + 1), kind } });
    }
    out
}

/// One cell's longitude and latitude per lattice square `step` (radians) across, the first
/// cell met in each.
fn lattice(grid: &dyn Grid, cells: &[Cell], step: f64) -> Vec<[f64; 2]> {
    let mut seen = std::collections::BTreeSet::new();
    cells
        .iter()
        .filter_map(|&c| {
            let ll = grid.center(c).to_lat_lon();
            let row = (ll.lat_deg.to_radians() / step).floor() as i64;
            let across = step / ll.lat_deg.to_radians().cos().max(0.05);
            let col = (ll.lon_deg.to_radians() / across).floor() as i64;
            seen.insert((row, col)).then_some([(ll.lon_deg * 1e3).round() / 1e3, (ll.lat_deg * 1e3).round() / 1e3])
        })
        .collect()
}

/// A past collision's root under a cell: when the crust was thickened, how much of the
/// belt's full root it carries (0–1), and its carried root thickness (km, if given).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Root {
    pub age_ma: f64,
    pub share: f64,
    pub root_km: Option<f64>,
}

/// The roots past collisions left in continental crust: at each cell the collision whose
/// belt covers it most (the youngest of equals), its share fading over [`CRUST_EDGE_KM`] past
/// the belt's edge; `None` where none reaches and under the ocean.
#[must_use]
pub fn roots(ground: &Ground<'_>, past: &PastEvents) -> Vec<Option<Root>> {
    let belts: Vec<(Footprint, Option<f64>)> = past
        .features
        .iter()
        .filter_map(|e| match e.properties.kind {
            EventKind::Collision { root_km, .. } => Footprint::of(e, ground.radius_km).map(|f| (f, root_km)),
            _ => None,
        })
        .collect();
    let edge = CRUST_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .into_par_iter()
        .map(|c| {
            if ground.crust[c as usize] == CrustType::Oceanic {
                return None;
            }
            let p = ground.grid.center(c);
            belts
                .iter()
                .filter_map(|(f, root_km)| f.outside(p).map(|d| Root { age_ma: f.age, share: 1.0 - smoothstep(0.0, edge, d), root_km: *root_km }))
                .filter(|r| r.share > 0.0)
                .reduce(|a, b| if b.share > a.share || (b.share == a.share && b.age_ma < a.age_ma) { b } else { a })
        })
        .collect()
}

/// How far rifts stretched continental crust (β, 1 where none did): the product of each rift's
/// factor over the cells it covers, fading to 1 over [`CRUST_EDGE_KM`] past its edge.
#[must_use]
pub fn stretching(ground: &Ground<'_>, past: &PastEvents) -> Vec<f32> {
    let rifts: Vec<(Footprint, f64)> = past
        .features
        .iter()
        .filter_map(|e| match e.properties.kind {
            EventKind::Rift { beta, .. } => Footprint::of(e, ground.radius_km).map(|f| (f, beta.max(1.0))),
            _ => None,
        })
        .collect();
    let edge = CRUST_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .into_par_iter()
        .map(|c| {
            if ground.crust[c as usize] == CrustType::Oceanic {
                return 1.0;
            }
            let p = ground.grid.center(c);
            rifts.iter().filter_map(|(f, beta)| f.outside(p).map(|d| 1.0 + (beta - 1.0) * (1.0 - smoothstep(0.0, edge, d)))).product::<f64>() as f32
        })
        .collect()
}

/// A plume head's heat fades as stretched lithosphere's does, Myr (McKenzie 1978): Ethiopia's
/// 30 Ma traps keep three-fifths of it, the Paraná's 134 Ma basalts an eighth.
pub const PLUME_HEAT_MYR: f64 = 62.8;

/// How much of its lithosphere's full warmth each cell still holds from plume heads (0–1):
/// `exp(−age / PLUME_HEAT_MYR)` under a head, fading over [`HEAT_EDGE_KM`] past its reach; the
/// most where heads overlap. Ocean floor holds none.
#[must_use]
pub fn plume_heat(ground: &Ground<'_>, past: &PastEvents) -> Vec<f32> {
    let heads = footprints(past, ground.radius_km, |k| matches!(k, EventKind::PlumeHead { .. }));
    let edge = HEAT_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .into_par_iter()
        .map(|c| {
            if ground.crust[c as usize] == CrustType::Oceanic {
                return 0.0;
            }
            let p = ground.grid.center(c);
            heads.iter().filter_map(|f| f.outside(p).map(|d| (-f.age.max(0.0) / PLUME_HEAT_MYR).exp() * (1.0 - smoothstep(0.0, edge + f.fades, d)))).fold(0.0, f64::max) as f32
        })
        .collect()
}

/// How long a failed rift's sag takes to fill with sediment to its outlet, Myr: sediment fills
/// space below its base level, the sea, as fast as the sag cools and sinks.
pub const SAG_FILL_MYR: f64 = 20.0;

/// How long ago each continental cell's rift failed, Ma, where it lies in a failed rift's sag
/// older than [`SAG_FILL_MYR`], or in the thinned ground within [`CRUST_EDGE_KM`] past it (the
/// oldest where sags overlap: its basin took the first of the fill), whose floor sediment has
/// filled: Earth's intracratonic basins stand on land (the Congo, the Paraná, West Siberia),
/// however deep their crust sank.
#[must_use]
pub fn filled_sags(ground: &Ground<'_>, past: &PastEvents) -> Vec<Option<f64>> {
    let sags = footprints(past, ground.radius_km, |k| matches!(k, EventKind::Rift { failed: true, age_ma, .. } if *age_ma >= SAG_FILL_MYR));
    let edge = CRUST_EDGE_KM / ground.radius_km;
    let sag = |c: Cell| sags.iter().filter(|f| f.outside(ground.grid.center(c)).is_some_and(|d| d < edge)).map(|f| f.age).reduce(f64::max);
    (0..ground.grid.len() as Cell).into_par_iter().map(|c| if ground.crust[c as usize] == CrustType::Continental { sag(c) } else { None }).collect()
}

/// The crust plume heads added, km: each head's `added_km` (flood basalts and the magma
/// ponded under the crust) across its reach, fading over [`CRUST_EDGE_KM`] past it; heads
/// that overlap add up.
#[must_use]
pub fn plume_crust(ground: &Ground<'_>, past: &PastEvents) -> Vec<f32> {
    let heads: Vec<(Footprint, f64)> = past
        .features
        .iter()
        .filter_map(|e| match e.properties.kind {
            EventKind::PlumeHead { added_km, .. } if added_km > 0.0 => Footprint::of(e, ground.radius_km).map(|f| (f, added_km)),
            _ => None,
        })
        .collect();
    let edge = CRUST_EDGE_KM / ground.radius_km;
    (0..ground.grid.len() as Cell)
        .into_par_iter()
        .map(|c| {
            if ground.crust[c as usize] == CrustType::Oceanic {
                return 0.0;
            }
            let p = ground.grid.center(c);
            heads.iter().filter_map(|(f, km)| f.outside(p).map(|d| km * (1.0 - smoothstep(0.0, edge + f.fades, d)))).sum::<f64>() as f32
        })
        .collect()
}

/// Whether an event rebuilds the lithosphere, setting its thermotectonic age.
fn reworks(kind: &EventKind) -> bool {
    !matches!(kind, EventKind::PlumeHead { .. } | EventKind::Rift { failed: true, .. })
}

fn footprints(past: &PastEvents, radius_km: f64, keep: impl Fn(&EventKind) -> bool) -> Vec<Footprint> {
    past.features.iter().filter(|e| keep(&e.properties.kind)).filter_map(|e| Footprint::of(e, radius_km)).collect()
}

/// How far an event's edge strays from its reach on either side, against the reach, and how many
/// lobes it has to a reach: no plume head is a disc, and no belt as wide all along. A polygon is an outline
/// somebody drew, and is kept.
const RAGGED: f64 = 1.1;
const LOBES: f64 = 0.9;
const LOBE_OCTAVES: u32 = 5;
/// A plume head is a dome: whole within this share of its reach, it fades over as much more
/// ground as the second.
const HEAD_WHOLE: f64 = 0.6;
const HEAD_FADES: f64 = 0.75;

/// Where an event heats, and when.
struct Footprint {
    age: f64,
    shape: Shape,
    /// What its edge strays by.
    ragged: TerrainNoise,
    /// How much further than others' its edge fades, radians.
    fades: f64,
    /// A cap holding the footprint and the widest fade past it: its centre and angular radius.
    cap: (UnitVec3, f64),
}

/// Angular bucket size (degrees) for spatial sub-caps inside a `MultiPoint` footprint.
const CLUSTER_DEG: f64 = 15.0;

enum Shape {
    /// Inside the outer ring and out of the holes.
    Area(Vec<Vec<UnitVec3>>),
    /// Within `half` (radians) of a point or line.
    Near(Vec<UnitVec3>, f64),
    /// Within `half` (radians) of any of several points, grouped into internal spatial caps
    /// `(centre, cap_radius, points)` so one large event evaluates fast without tiling.
    Scattered(Vec<(UnitVec3, f64, Vec<UnitVec3>)>, f64),
    /// On one side of a line, within `reach` (radians).
    Beside(Vec<UnitVec3>, Side, f64),
}

/// Group `MultiPoint` points into spatial caps of ~[`CLUSTER_DEG`] width (polar-aware in
/// longitude) for fast per-cell rejection inside a single [`Footprint`].
fn cluster_points(pts: &[UnitVec3], half: f64, fade: f64) -> Vec<(UnitVec3, f64, Vec<UnitVec3>)> {
    let mut buckets: std::collections::BTreeMap<(i64, i64), Vec<UnitVec3>> = std::collections::BTreeMap::new();
    for &p in pts {
        let ll = p.to_lat_lon();
        let row = (ll.lat_deg / CLUSTER_DEG).floor() as i64;
        let lon_step = CLUSTER_DEG / ll.lat_deg.to_radians().cos().max(0.1);
        let col = (ll.lon_deg / lon_step).floor() as i64;
        buckets.entry((row, col)).or_default().push(p);
    }
    buckets
        .into_values()
        .map(|group| {
            let sum = group.iter().fold(geoforge_core::geom::Vec3::default(), |a, q| a + q.v());
            let (centre, cap_r) = match sum.normalized() {
                Some(c) => (c, group.iter().map(|q| c.angle_to(*q)).fold(0.0, f64::max) + half + fade),
                None => (group[0], std::f64::consts::PI),
            };
            (centre, cap_r, group)
        })
        .collect()
}

impl Footprint {
    fn of(e: &PastEvent, radius_km: f64) -> Option<Self> {
        let pt = |c: &[f64; 2]| UnitVec3::from_lat_lon(c[1], c[0]);
        let line = |cs: &[[f64; 2]]| densified(cs).iter().map(pt).collect::<Vec<_>>();
        let rad = |km: f64| km / radius_km;
        let fade = rad(HEAT_EDGE_KM.max(CRUST_EDGE_KM));
        let age = e.properties.kind.heated_ma();
        let (shape, cap_pts, width) = match (&e.geometry, &e.properties.kind) {
            (Geometry::Polygon { coordinates }, _) => {
                let rings: Vec<Vec<UnitVec3>> = coordinates.iter().map(|r| line(&r.iter().chain(r.first()).copied().collect::<Vec<_>>())).collect();
                let outer = rings.first()?.clone();
                (Shape::Area(rings), outer, 0.0)
            }
            (Geometry::LineString { coordinates }, EventKind::Subduction { upper, reach_km, .. }) => {
                let pts = line(coordinates);
                let w = rad(*reach_km);
                (Shape::Beside(pts.clone(), *upper, w), pts, w)
            }
            (Geometry::LineString { coordinates }, EventKind::Collision { width_km, .. } | EventKind::Rift { width_km, .. }) => {
                let pts = line(coordinates);
                let w = rad(width_km / 2.0);
                (Shape::Near(pts.clone(), w), pts, w)
            }
            (Geometry::Point { coordinates }, EventKind::PlumeHead { radius_km, .. }) => {
                let pts = vec![pt(coordinates)];
                let w = rad(*radius_km);
                (Shape::Near(pts.clone(), HEAD_WHOLE * w), pts, w)
            }
            (Geometry::MultiPoint { coordinates }, kind) => {
                let pts: Vec<UnitVec3> = coordinates.iter().map(pt).collect();
                let w = rad(kind.reach_km());
                let clusters = cluster_points(&pts, (1.0 + RAGGED) * w, fade);
                (Shape::Scattered(clusters, w), pts, w)
            }
            _ => return None,
        };
        let first = *cap_pts.first()?;
        let fades = if matches!((&e.geometry, &e.properties.kind), (Geometry::Point { .. }, EventKind::PlumeHead { .. })) { HEAD_FADES * width } else { 0.0 };
        // An event strays the same way whichever layer reads it.
        let [x, y, z] = [first.x, first.y, first.z].map(f64::to_bits);
        let ragged = TerrainNoise::new(mix(x ^ mix(y ^ mix(z ^ age.to_bits()))));
        // An outline wrapping the globe has no useful centre: then nothing is culled.
        let cap = match cap_pts.iter().fold(geoforge_core::geom::Vec3::default(), |a, q| a + q.v()).normalized() {
            Some(centre) => (centre, cap_pts.iter().map(|q| centre.angle_to(*q)).fold(0.0, f64::max) + (1.0 + RAGGED) * width + fades + fade),
            None => (first, std::f64::consts::PI),
        };
        Some(Self { age, shape, ragged, fades, cap })
    }

    /// How far (radians) `p` lies outside the footprint: zero inside, `None` where the event
    /// does not reach at all (the far side of a subduction line, or outside every spatial cap).
    fn outside(&self, p: UnitVec3) -> Option<f64> {
        if self.cap.0.angle_to(p) > self.cap.1 {
            return None;
        }
        // The reach at `p`, for one of `half`.
        let strays = |half: f64| half * (1.0 + RAGGED * self.ragged.fbm(p, LOBES / half.max(1e-6), LOBE_OCTAVES)).max(0.1);
        match &self.shape {
            Shape::Area(rings) => {
                let inside = rings.first().is_some_and(|r| winds(r, p)) && !rings[1..].iter().any(|r| winds(r, p));
                Some(if inside { 0.0 } else { rings.iter().map(|r| ring_distance(r, p)).fold(f64::INFINITY, f64::min) })
            }
            Shape::Near(pts, half) => Some((nearest(pts, p).0 - strays(*half)).max(0.0)),
            Shape::Scattered(clusters, half) => {
                let mut best = f64::INFINITY;
                for (c, cap_r, pts) in clusters {
                    if c.angle_to(p) > *cap_r {
                        continue;
                    }
                    for q in pts {
                        best = best.min(q.angle_to(p));
                    }
                }
                best.is_finite().then_some((best - strays(*half)).max(0.0))
            }
            Shape::Beside(pts, side, reach) => {
                let (d, left) = nearest(pts, p);
                (left == (*side == Side::Left)).then_some((d - strays(*reach)).max(0.0))
            }
        }
    }
}

/// The vertices with points added at most a degree apart, straight in longitude and latitude,
/// so lines and rings follow the shapes a GIS draws rather than great circles.
fn densified(cs: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = cs
        .windows(2)
        .flat_map(|w| {
            let n = (w[1][0] - w[0][0]).abs().max((w[1][1] - w[0][1]).abs()).ceil().max(1.0) as usize;
            (0..n).map(move |i| {
                let t = i as f64 / n as f64;
                [w[0][0] + (w[1][0] - w[0][0]) * t, w[0][1] + (w[1][1] - w[0][1]) * t]
            })
        })
        .collect();
    out.extend(cs.last().copied());
    out
}

/// Whether the closed ring winds around `p` (its angles about `p` sum to a full turn).
fn winds(ring: &[UnitVec3], p: UnitVec3) -> bool {
    let pv = p.v();
    let turn: f64 = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(a, b)| {
            let (a, b) = (a.v(), b.v());
            pv.dot(a.cross(b)).atan2(a.dot(b) - pv.dot(a) * pv.dot(b))
        })
        .sum();
    turn.abs() > std::f64::consts::PI
}

fn ring_distance(ring: &[UnitVec3], p: UnitVec3) -> f64 {
    let mut closed = ring.to_vec();
    closed.extend(ring.first().copied());
    nearest(&closed, p).0
}

/// The angle (radians) from `p` to the nearest point of the line through `pts`, and whether
/// `p` lies left of the line there, looking along it.
fn nearest(pts: &[UnitVec3], p: UnitVec3) -> (f64, bool) {
    if pts.len() == 1 {
        return (pts[0].angle_to(p), true);
    }
    pts.windows(2).map(|w| to_segment(w[0], w[1], p)).fold((f64::INFINITY, true), |best, s| if s.0 < best.0 { s } else { best })
}

/// The angle from `p` to the great-circle arc from `a` to `b`, and whether `p` lies left of it.
fn to_segment(a: UnitVec3, b: UnitVec3, p: UnitVec3) -> (f64, bool) {
    let Some(n) = a.v().cross(b.v()).normalized() else {
        return (a.angle_to(p), true);
    };
    let s = p.v().dot(n.v());
    let foot = (p.v() - n.v() * s).normalized();
    let within = foot.is_some_and(|q| a.v().cross(q.v()).dot(n.v()) >= 0.0 && q.v().cross(b.v()).dot(n.v()) >= 0.0);
    let d = if within { s.abs().clamp(0.0, 1.0).asin() } else { a.angle_to(p).min(b.angle_to(p)) };
    (d, s > 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::{AnyGrid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::history::EventProperties;

    const R: f64 = 6371.0;

    /// A continent on a 1° grid, west of 0° a craton (2500 Ma) and east a terrane (1000 Ma),
    /// with ocean floor (80 Ma) south of 30°S.
    struct World {
        grid: AnyGrid,
        crust: Vec<CrustType>,
        age: Vec<f32>,
        blocks: Partition<Block>,
    }

    fn world() -> World {
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ll: Vec<_> = grid.cells().map(|c| grid.center(c).to_lat_lon()).collect();
        let crust = ll.iter().map(|l| if l.lat_deg < -30.0 { CrustType::Oceanic } else { CrustType::Continental }).collect();
        let mut table = Table::new();
        table.insert(Key(1), Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 });
        table.insert(Key(2), Block { kind: BlockKind::Terrane, age_ma: 1000.0, strength: 0.5 });
        let owner = ll
            .iter()
            .map(|l| {
                if l.lat_deg < -30.0 {
                    0
                } else if l.lon_deg < 0.0 {
                    1
                } else {
                    2
                }
            })
            .collect();
        let blocks = Partition { owner: Field::from_values(grid.spec(), owner), table };
        World { age: vec![80.0; grid.len()], grid, crust, blocks }
    }

    impl World {
        fn compile(&self, events: Vec<PastEvent>) -> Vec<f32> {
            let ground = Ground { grid: &self.grid, radius_km: R, crust: &self.crust, crust_age: Some(&self.age), blocks: Some(&self.blocks) };
            thermotectonic_age(&ground, &PastEvents { features: events })
        }
        fn at(&self, ages: &[f32], lat: f64, lon: f64) -> f64 {
            f64::from(ages[self.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize])
        }
    }

    fn event(geometry: Geometry, kind: EventKind) -> PastEvent {
        PastEvent { geometry, properties: EventProperties { name: String::new(), kind } }
    }

    /// A terrane welded on `age_ma` ago within `radius_km` of (lat, lon): it reworks the lithosphere.
    fn welded(lat: f64, lon: f64, age_ma: f64, radius_km: f64) -> PastEvent {
        event(Geometry::MultiPoint { coordinates: vec![[lon, lat]] }, EventKind::Terrane { age_ma, origin: TerraneOrigin::Arc, radius_km })
    }

    /// The point `km` north of (lat, lon).
    fn north(lat: f64, km: f64) -> f64 {
        lat + (km / R).to_degrees()
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-001"))]
    fn the_past_is_geojson() {
        let text = r#"{"type": "FeatureCollection", "features": [
            {"type": "Feature", "geometry": {"type": "LineString", "coordinates": [[-124, 40], [-117, 32]]},
             "properties": {"name": "Farallon", "kind": "subduction", "from_ma": 80, "to_ma": 20, "upper": "left", "reach_km": 1500}},
            {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [10, 0], [10, 10], [0, 0]]]},
             "properties": {"kind": "rift", "age_ma": 30, "beta": 1.5}}]}"#;
        let past: PastEvents = serde_json::from_str(text).unwrap();
        assert_eq!(past.features.len(), 2);
        assert_eq!(past.features[0].properties.name, "Farallon");
        assert!(matches!(past.features[0].properties.kind, EventKind::Subduction { upper: Side::Left, .. }));
        assert!(matches!(past.features[1].properties.kind, EventKind::Rift { failed: false, .. }));
        let back = serde_json::to_value(&past).unwrap();
        assert_eq!(back["type"], "FeatureCollection");
        assert_eq!(back["features"][0]["type"], "Feature");
        assert_eq!(back["features"][0]["geometry"]["type"], "LineString");
        assert_eq!(back["features"][0]["properties"]["kind"], "subduction");
        assert_eq!(serde_json::from_value::<PastEvents>(back).unwrap(), past);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-002"))]
    fn the_youngest_event_sets_the_age() {
        let w = world();
        let ages = w.compile(vec![welded(20.0, 40.0, 100.0, 800.0), welded(20.0, 40.0, 30.0, 400.0)]);
        assert!((w.at(&ages, 20.0, 40.0) - 30.0).abs() < 1e-3, "{}", w.at(&ages, 20.0, 40.0));
        assert!((w.at(&ages, north(20.0, 600.0), 40.0) - 100.0).abs() < 1e-3, "beyond the young terrane");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-003"))]
    fn without_events_lithosphere_is_as_old_as_its_block() {
        let w = world();
        let ages = w.compile(Vec::new());
        assert_eq!(w.at(&ages, 20.0, 40.0), 1000.0);
        assert_eq!(w.at(&ages, 20.0, -40.0), 2500.0);
        assert_eq!(w.at(&ages, -50.0, 40.0), 80.0, "ocean floor carries its crust's age");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-004"))]
    fn heat_fades_past_an_events_edge() {
        let w = world();
        let (middle, reach) = (UnitVec3::from_lat_lon(0.5, 40.5), 600.0);
        let ages = w.compile(vec![welded(0.5, 40.5, 30.0, reach)]);
        assert!((w.at(&ages, 0.5, 40.5) - 30.0).abs() < 1e-3, "inside");
        let on = |km: f64, bearing: f64| w.at(&ages, middle.travel(bearing, km / R).to_lat_lon().lat_deg, middle.travel(bearing, km / R).to_lat_lon().lon_deg);
        let bearings = || (0..72).map(|k| 5.0 * f64::from(k));
        assert!(bearings().all(|b| on(2.1 * reach + HEAT_EDGE_KM + 60.0, b) == 1000.0), "beyond the edge at its furthest");
        assert!(bearings().filter(|&b| (1..40).map(|k| on(50.0 * f64::from(k), b)).any(|a| 60.0 < a && a < 950.0)).count() > 60, "fading all round");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-016"))]
    fn no_events_edge_is_a_circle() {
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: None };
        let head = PastEvents { features: vec![event(Geometry::Point { coordinates: [40.5, 20.5] }, EventKind::PlumeHead { age_ma: 5.0, radius_km: 900.0, added_km: 4.0 })] };
        let (added, middle) = (plume_crust(&ground, &head), UnitVec3::from_lat_lon(20.5, 40.5));
        // How far out half the crust it added is left, by bearing.
        let edge: Vec<f64> = (0..36).map(|k| (1..80).map(|i| 25.0 * f64::from(i)).find(|km| added[w.grid.locate(middle.travel(10.0 * f64::from(k), km / R)) as usize] < 2.0).unwrap()).collect();
        let mean = edge.iter().sum::<f64>() / 36.0;
        let (least, most) = (edge.iter().copied().fold(f64::INFINITY, f64::min), edge.iter().copied().fold(0.0, f64::max));
        assert!((mean - 900.0).abs() < 250.0, "near its reach on the whole: {mean:.0} km");
        assert!(most > 1.25 * least, "from {least:.0} to {most:.0} km");
        assert_eq!(added, plume_crust(&ground, &head), "the same each time");
        // An outline somebody drew is kept.
        let drawn = Geometry::Polygon { coordinates: vec![vec![[30.0, 0.0], [50.0, 0.0], [50.0, 20.0], [30.0, 20.0], [30.0, 0.0]]] };
        let ages = w.compile(vec![event(drawn, EventKind::Terrane { age_ma: 30.0, origin: TerraneOrigin::Arc, radius_km: 0.0 })]);
        assert!((1..19).all(|k| w.at(&ages, f64::from(k) + 0.5, 49.5) < 31.0 && w.at(&ages, f64::from(k) + 0.5, 52.5) == 1000.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-005"))]
    fn cratons_keep_their_age() {
        let w = world();
        let ages = w.compile(vec![welded(20.0, 0.0, 30.0, 1500.0)]);
        assert_eq!(w.at(&ages, 20.0, -5.0), 2500.0);
        assert!((w.at(&ages, 20.0, 5.0) - 30.0).abs() < 1e-3);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-006"))]
    fn subduction_heats_its_upper_plate() {
        let w = world();
        let trench = Geometry::LineString { coordinates: vec![[20.0, 0.0], [60.0, 0.0]] };
        let ages = w.compile(vec![event(trench, EventKind::Subduction { from_ma: 80.0, to_ma: 20.0, upper: Side::Left, reach_km: 1000.0 })]);
        assert!((w.at(&ages, north(0.0, 800.0), 40.0) - 20.0).abs() < 1e-3, "north, the upper plate, within reach");
        assert_eq!(w.at(&ages, north(0.0, -800.0), 40.0), 1000.0, "south, the plate that went down");
        assert_eq!(w.at(&ages, north(0.0, 1000.0 + HEAT_EDGE_KM + 60.0), 40.0), 1000.0, "beyond the reach");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-002"))]
    fn areas_heat_inside_their_ring() {
        let w = world();
        let ring = vec![vec![[20.0, 10.0], [60.0, 10.0], [60.0, 30.0], [20.0, 30.0]]];
        let ages = w.compile(vec![event(Geometry::Polygon { coordinates: ring }, EventKind::Rift { age_ma: 40.0, beta: 1.5, failed: false, width_km: 0.0 })]);
        assert!((w.at(&ages, 20.0, 40.0) - 40.0).abs() < 1e-3);
        assert_eq!(w.at(&ages, 0.0, 40.0), 1000.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-007"))]
    fn collisions_leave_roots() {
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let belt = |age_ma: f64| event(Geometry::LineString { coordinates: (0..=61).map(|i| [-10.5 + f64::from(i), 20.5]).collect() }, EventKind::Collision { age_ma, width_km: 200.0, root_km: None });
        let roots = roots(&ground, &PastEvents { features: vec![belt(300.0), belt(60.0)] });
        let at = |lat: f64, lon: f64| roots[w.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize];
        assert_eq!(at(20.5, 40.5), Some(Root { age_ma: 60.0, share: 1.0, root_km: None }), "the youngest of equals");
        assert_eq!(at(20.5, -5.5).map(|r| r.share), Some(1.0), "over a craton too");
        let flank = (0..50).filter_map(|k| at(21.5, f64::from(k) + 0.5)).filter(|r| 0.0 < r.share && r.share < 1.0).count();
        assert!(flank > 5, "fading past the edge: {flank}");
        assert_eq!(at(24.5, 40.5), None, "beyond the fade");
        assert_eq!(at(-50.0, 40.0), None, "not under the ocean");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-008"))]
    fn rifts_stretch_the_crust() {
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let rift = |beta: f64, lon1: f64| {
            event(Geometry::Polygon { coordinates: vec![vec![[20.0, 0.0], [lon1, 0.0], [lon1, 20.0], [20.0, 20.0]]] }, EventKind::Rift { age_ma: 20.0, beta, failed: false, width_km: 0.0 })
        };
        let beta = stretching(&ground, &PastEvents { features: vec![rift(2.0, 60.0), rift(1.5, 30.0)] });
        let at = |lat: f64, lon: f64| beta[w.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize];
        assert!((at(10.5, 50.5) - 2.0).abs() < 1e-6);
        assert!((at(10.5, 25.5) - 3.0).abs() < 1e-6, "overlapping rifts multiply");
        let flank = at(10.5, 60.5);
        assert!(1.0 < flank && flank < 2.0, "fading past the edge: {flank}");
        assert_eq!(at(10.5, 65.5), 1.0);
        assert_eq!(at(-50.0, 50.0), 1.0, "ocean floor is not stretched");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-009"))]
    fn margins_grow_continents_outward() {
        // A trench along 0°E on the eastern plate (2, continental east of 0°): its past is a
        // young terrane over the upper plate's ground near the trench, and none beyond.
        let w = world();
        let owner: Vec<u32> = w.grid.cells().map(|c| if w.grid.center(c).to_lat_lon().lon_deg >= 0.0 { 2 } else { 1 }).collect();
        let trench: Vec<Cell> = w
            .grid
            .cells()
            .filter(|&c| {
                let l = w.grid.center(c).to_lat_lon();
                (0.0..1.0).contains(&l.lon_deg) && l.lat_deg.abs() < 20.0
            })
            .collect();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let margins = [Margin { upper: 2, cells: trench }];
        let past = drawn(&ground, &owner, &margins, (&[], 1.0), 7);
        assert_eq!(past, drawn(&ground, &owner, &margins, (&[], 1.0), 7), "the same seed draws the same past");
        let terranes: Vec<&PastEvent> = past.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Terrane { .. })).collect();
        assert_eq!(terranes.len(), 1);
        let EventKind::Terrane { age_ma, .. } = terranes[0].properties.kind else { panic!() };
        assert!((ACCRETED_AGE_MA.0..ACCRETED_AGE_MA.1).contains(&age_ma));
        let Geometry::MultiPoint { coordinates } = &terranes[0].geometry else { panic!() };
        let reach_deg = (ACCRETED_REACH_KM.1 / R).to_degrees() + 1.0;
        assert!(coordinates.iter().all(|p| (0.0..reach_deg).contains(&p[0]) && p[1].abs() < 20.0 + reach_deg), "on the upper plate, within reach");
        // The margin's terrane alone: the interior's plume heads fall at random.
        let terrane = PastEvents { features: terranes.into_iter().cloned().collect() };
        let ages = thermotectonic_age(&ground, &terrane);
        let at = |lat: f64, lon: f64| f64::from(ages[w.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize]);
        assert!((at(10.5, 1.5) - age_ma).abs() < 1.0 && at(10.5, 40.5) == 1000.0, "young by the trench, its block's age far off");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-013"))]
    fn plume_heads_rise_round_the_upwellings() {
        // A young head keeps to an upwelling; an old one, carried away since, may lie anywhere;
        // with no upwelling, anywhere at all.
        let up = [UnitVec3::from_lat_lon(0.0, 0.0), UnitVec3::from_lat_lon(0.0, 180.0)];
        let (near, far) = (UnitVec3::from_lat_lon(10.0, 10.0), UnitVec3::from_lat_lon(0.0, 90.0));
        assert!(plume_head_weight(near, &up, 0.0) > 0.9 && plume_head_weight(far, &up, 0.0) < 0.05);
        assert!(plume_head_weight(far, &up, 300.0) > 0.5);
        assert!((plume_head_weight(far, &[], 0.0) - 1.0).abs() < 1e-12);
        // Drawn over a world all continent, young heads gather round the upwellings.
        let g = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let crust = vec![CrustType::Continental; g.len()];
        let ground = Ground { grid: &g, radius_km: R, crust: &crust, crust_age: None, blocks: None };
        let angle = |e: &PastEvent| match &e.geometry {
            Geometry::Point { coordinates } => up.iter().map(|u| u.angle_to(UnitVec3::from_lat_lon(coordinates[1], coordinates[0])).to_degrees()).fold(180.0, f64::min),
            _ => unreachable!(),
        };
        let (mut young, mut anywhere) = (Vec::new(), Vec::new());
        for seed in 0..12 {
            for (out, mantle) in [(&mut young, &up[..]), (&mut anywhere, &[][..])] {
                for e in drawn(&ground, &vec![0; g.len()], &[], (mantle, 1.0), seed).features {
                    if matches!(e.properties.kind, EventKind::PlumeHead { age_ma, .. } if age_ma < 60.0) {
                        out.push(angle(&e));
                    }
                }
            }
        }
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
        assert!(young.len() > 20 && mean(&young) + 10.0 < mean(&anywhere), "young heads {:.0}° from an upwelling, drawn anywhere {:.0}°", mean(&young), mean(&anywhere));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-010"))]
    fn interiors_hold_plume_heads_and_sags() {
        // The test continent covers ~380 million km²: Earth's rates give it ~20 plume heads,
        // ~29 failed rifts and ~20 sutures, all on its crust, heating, thinning and rooting it
        // where they fall.
        let w = world();
        let owner = vec![0; w.grid.len()];
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let past = drawn(&ground, &owner, &[], (&[], 1.0), 11);
        // A grid four times coarser draws the same events in the same places.
        let coarse = GridSpec::Equirect { width: 90, height: 45 }.build().unwrap();
        let crust: Vec<CrustType> = coarse.cells().map(|c| if coarse.center(c).to_lat_lon().lat_deg < -30.0 { CrustType::Oceanic } else { CrustType::Continental }).collect();
        let again = drawn(&Ground { grid: &coarse, radius_km: R, crust: &crust, crust_age: None, blocks: None }, &vec![0; coarse.len()], &[], (&[], 1.0), 11);
        let same = past.features.iter().zip(&again.features).filter(|(a, b)| a == b).count();
        assert!(same + 2 >= past.features.len().max(again.features.len()), "{same} of {} events the same on a coarser grid", past.features.len());
        let area_km2: f64 = w.grid.cells().filter(|&c| w.crust[c as usize] == CrustType::Continental).map(|c| w.grid.area_sr(c) * R * R).sum();
        let heads: Vec<&PastEvent> = past.features.iter().filter(|e| matches!(e.properties.kind, EventKind::PlumeHead { added_km, .. } if added_km > 0.0)).collect();
        let sags: Vec<&PastEvent> = past.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Rift { failed: true, .. })).collect();
        assert!((heads.len() as f64 - area_km2 / PLUME_HEAD_EVERY_KM2).abs() <= 1.0, "{} plume heads", heads.len());
        assert!((sags.len() as f64 - area_km2 / SAG_EVERY_KM2).abs() <= 1.0, "{} sags", sags.len());
        let sutures: Vec<&PastEvent> = past.features.iter().filter(|e| matches!(e.properties.kind, EventKind::Collision { .. })).collect();
        assert!((sutures.len() as f64 - area_km2 / COLLISION_EVERY_KM2).abs() <= 1.0, "{} sutures", sutures.len());
        for e in &sutures {
            let (Geometry::LineString { coordinates }, EventKind::Collision { age_ma, width_km, .. }) = (&e.geometry, &e.properties.kind) else { panic!() };
            assert!(coordinates[coordinates.len() / 2][1] > -30.0, "centred on the continent");
            assert!((COLLISION_AGE_MA.0..COLLISION_AGE_MA.1).contains(age_ma) && (COLLISION_WIDTH_KM.0..COLLISION_WIDTH_KM.1).contains(width_km));
        }
        // A suture's belt keeps a root.
        let belt_roots = roots(&ground, &past);
        assert!(sutures.iter().all(|e| match &e.geometry {
            Geometry::LineString { coordinates } => belt_roots[w.grid.locate(UnitVec3::from_lat_lon(coordinates[coordinates.len() / 2][1], coordinates[coordinates.len() / 2][0])) as usize].is_some(),
            _ => false,
        }));
        for e in &heads {
            let (Geometry::Point { coordinates }, EventKind::PlumeHead { age_ma, radius_km, .. }) = (&e.geometry, &e.properties.kind) else { panic!() };
            assert!(coordinates[1] > -30.0, "on the continent");
            assert!((PLUME_HEAD_AGE_MA.0..PLUME_HEAD_AGE_MA.1).contains(age_ma) && (PLUME_HEAD_RADIUS_KM.0..PLUME_HEAD_RADIUS_KM.1).contains(radius_km));
            let EventKind::PlumeHead { added_km, .. } = &e.properties.kind else { panic!() };
            assert!((PLUME_HEAD_ADDED_KM.0..PLUME_HEAD_ADDED_KM.1).contains(added_km));
        }
        let mut bent = 0;
        for e in &sags {
            let (Geometry::LineString { coordinates }, EventKind::Rift { age_ma, beta, width_km, .. }) = (&e.geometry, &e.properties.kind) else { panic!() };
            assert!(coordinates[coordinates.len() / 2][1] > -30.0, "centred on the continent");
            assert!(coordinates.windows(2).all(|p| (p[1][0] - p[0][0]).abs() < 180.0), "no jump across the date line");
            let bearing = |a: [f64; 2], b: [f64; 2]| UnitVec3::from_lat_lon(a[1], a[0]).bearing_to(UnitVec3::from_lat_lon(b[1], b[0]));
            let (first, last) = (bearing(coordinates[0], coordinates[1]), bearing(coordinates[coordinates.len() - 2], coordinates[coordinates.len() - 1]));
            bent += usize::from(((last - first + 540.0).rem_euclid(360.0) - 180.0).abs() > 15.0);
            assert!((SAG_AGE_MA.0..SAG_AGE_MA.1).contains(age_ma) && (SAG_BETA.0..SAG_BETA.1).contains(beta) && (SAG_WIDTH_KM.0..SAG_WIDTH_KM.1).contains(width_km));
        }
        assert!(bent > sags.len() / 2, "{bent} of {} sags bend", sags.len());
        // A plume head warms the ground under it for a while; a sag's middle is stretched and,
        // being old, filled.
        let (heat, beta, filled) = (plume_heat(&ground, &past), stretching(&ground, &past), filled_sags(&ground, &past));
        let cell = |c: [f64; 2]| w.grid.locate(UnitVec3::from_lat_lon(c[1], c[0])) as usize;
        assert!(heads.iter().all(|e| match (&e.geometry, &e.properties.kind) {
            (Geometry::Point { coordinates }, EventKind::PlumeHead { age_ma, .. }) => f64::from(heat[cell(*coordinates)]) >= (-age_ma / PLUME_HEAT_MYR).exp() - 1e-6,
            _ => false,
        }));
        assert!(sags.iter().all(|e| match &e.geometry {
            Geometry::LineString { coordinates } => beta[cell(coordinates[coordinates.len() / 2])] > 1.1 && filled[cell(coordinates[coordinates.len() / 2])].is_some(),
            _ => false,
        }));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-015"))]
    fn a_drifted_world_keeps_its_run_s_past() {
        // The drawn past's sutures give way to the run's; the failed rifts, all older than the
        // run, plume heads, domes and accreted margins stay.
        let w = world();
        let owner = vec![0; w.grid.len()];
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let drawn_past = drawn(&ground, &owner, &[], (&[], 1.0), 11);
        let retired = |e: &PastEvent| matches!(e.properties.kind, EventKind::Collision { .. });
        assert!(drawn_past.features.iter().any(|e| matches!(e.properties.kind, EventKind::Collision { .. })), "the drawn past has sutures");
        assert!(drawn_past.features.iter().any(|e| matches!(e.properties.kind, EventKind::Rift { .. })), "the drawn past has failed rifts");
        let rift = PastEvent {
            geometry: Geometry::MultiPoint { coordinates: vec![[10.0, 10.0], [11.0, 10.0]] },
            properties: EventProperties { name: "rifted margin 1".into(), kind: EventKind::Rift { age_ma: 120.0, beta: 2.0, failed: false, width_km: 130.0 } },
        };
        let belt = PastEvent {
            geometry: Geometry::MultiPoint { coordinates: vec![[20.0, 0.0]] },
            properties: EventProperties { name: "collision 1".into(), kind: EventKind::Collision { age_ma: 40.0, width_km: 130.0, root_km: None } },
        };
        let run = PastEvents { features: vec![rift.clone(), belt.clone()] };
        let past = drifted(drawn_past.clone(), &run);
        let kept: Vec<&PastEvent> = drawn_past.features.iter().filter(|e| !retired(e)).collect();
        assert_eq!(past.features.len(), kept.len() + 2, "the drawn past less its sutures, plus the run's");
        assert!(kept.iter().all(|e| past.features.contains(e)), "the rest of the drawn past stays");
        assert!(past.features.contains(&rift) && past.features.contains(&belt), "the run's events");
        assert_eq!(past.features.iter().filter(|e| retired(e)).count(), 1, "the only collision is the run's");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-014"))]
    fn interiors_hold_young_domes() {
        // The test continent's ~380 million km² holds ~8 young domes at Earth's rate, each on
        // its crust, young, adding no crust and warming the ground under it.
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let past = drawn(&ground, &vec![0; w.grid.len()], &[], (&[], 1.0), 11);
        let area_km2: f64 = w.grid.cells().filter(|&c| w.crust[c as usize] == CrustType::Continental).map(|c| w.grid.area_sr(c) * R * R).sum();
        let domes: Vec<&PastEvent> = past.features.iter().filter(|e| matches!(e.properties.kind, EventKind::PlumeHead { added_km, .. } if added_km == 0.0)).collect();
        assert!((domes.len() as f64 - area_km2 / DOME_EVERY_KM2).abs() <= 1.0, "{} young domes", domes.len());
        let heat = plume_heat(&ground, &past);
        for e in &domes {
            let (Geometry::Point { coordinates }, EventKind::PlumeHead { age_ma, radius_km, .. }) = (&e.geometry, &e.properties.kind) else { panic!() };
            assert!(coordinates[1] > -30.0, "on the continent");
            assert!((DOME_AGE_MA.0..DOME_AGE_MA.1).contains(age_ma) && (DOME_RADIUS_KM.0..DOME_RADIUS_KM.1).contains(radius_km));
            assert!(heat[w.grid.locate(UnitVec3::from_lat_lon(coordinates[1], coordinates[0])) as usize] > 0.7, "a young dome's ground is warm");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-012"))]
    fn plume_heads_and_failed_rifts_leave_the_lithosphere_its_age() {
        // On the 1000 Ma terrane: a plume head and a failed rift leave its age; an active rift
        // and a collision rework it. The head's heat fades with McKenzie's time; an old failed
        // rift's sag is filled, a young one's not yet.
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let line = |lat: f64| Geometry::LineString { coordinates: vec![[20.0, lat], [40.0, lat]] };
        let rift = |lat: f64, age_ma: f64, failed: bool| event(line(lat), EventKind::Rift { age_ma, beta: 1.4, failed, width_km: 300.0 });
        let past = PastEvents {
            features: vec![
                event(Geometry::Point { coordinates: [30.0, 10.0] }, EventKind::PlumeHead { age_ma: PLUME_HEAT_MYR, radius_km: 300.0, added_km: 0.0 }),
                rift(25.0, 300.0, true),
                rift(35.0, 10.0, true),
                rift(45.0, 50.0, false),
                event(line(-20.0), EventKind::Collision { age_ma: 80.0, width_km: 300.0, root_km: None }),
            ],
        };
        let (ages, heat, filled) = (thermotectonic_age(&ground, &past), plume_heat(&ground, &past), filled_sags(&ground, &past));
        let at = |lat: f64| w.grid.locate(UnitVec3::from_lat_lon(lat, 30.0)) as usize;
        assert_eq!((ages[at(10.0)], ages[at(25.0)], ages[at(35.0)]), (1000.0, 1000.0, 1000.0), "a head and failed rifts leave the age");
        assert!((ages[at(45.0)] - 50.0).abs() < 1.0 && (ages[at(-20.0)] - 80.0).abs() < 1.0, "an active rift and a collision rework");
        assert!((f64::from(heat[at(10.0)]) - (-1.0f64).exp()).abs() < 1e-3 && heat[at(-50.0)] == 0.0, "heat fades with McKenzie's time");
        assert!(filled[at(25.0)] == Some(300.0) && [35.0, 45.0, 10.0].iter().all(|&lat| filled[at(lat)].is_none()), "old failed sags filled");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HISTORY-EVENTS-011"))]
    fn plume_heads_add_crust() {
        // A head adding 4 km within 500 km of (10°N, 20°E), and one adding none.
        let w = world();
        let ground = Ground { grid: &w.grid, radius_km: R, crust: &w.crust, crust_age: None, blocks: Some(&w.blocks) };
        let head = |lon: f64, added_km: f64| event(Geometry::Point { coordinates: [lon, 10.0] }, EventKind::PlumeHead { age_ma: 60.0, radius_km: 500.0, added_km });
        let added = plume_crust(&ground, &PastEvents { features: vec![head(20.0, 4.0), head(60.0, 0.0)] });
        let at = |lat: f64, lon: f64| f64::from(added[w.grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize]);
        assert!((at(10.5, 20.5) - 4.0).abs() < 1e-6, "full inside");
        let flank = at(north(10.0, 550.0), 20.0);
        assert!(0.0 < flank && flank < 4.0, "fading past the edge: {flank}");
        assert_eq!(at(10.5, 60.5), 0.0);
        assert_eq!(at(-50.0, 20.0), 0.0, "none on ocean floor");
    }
}
