//! Elevation layer: the rough heightmap, metres above sea level, before rivers cut it.
//! The erosion layer (`erosion`) cuts valleys into it once the climate says where the rain
//! falls, and writes the final `elevation`.
//!
//! - Ocean floor depth follows crust age (GDH1, Stein & Stein 1992): 2600 m at the ridge
//!   crest, deepening as the plate cools to ~5650 m.
//! - Continents sit at a freeboard of a few hundred metres; provinces add their relief
//!   (plateaus behind collisions, narrow trenches, rift valleys with shoulders, seamount
//!   chains that sink as they age).
//! - Continental collisions are asymmetric: a foreland basin on the plate going under, a
//!   steep front range across the boundary, and a plateau behind it whose interior barely
//!   erodes (see `geology::provinces::Collision`). Their heights scale with gravity
//!   (`relief`).
//! - Ocean–continent margins rise from the trench to a coastal range, a volcanic cordillera
//!   (higher where convergence is fast) and, behind an old slab, an Andean plateau; their
//!   coasts run straight along the trench, with a narrow shelf.
//! - Continental crust near the continent–ocean edge is submerged as shelf and slope, so
//!   land is less than the continental-crust area, as on Earth.
//! - Sea level is set so the oceans hold exactly the body's water (ocean global-equivalent
//!   layer × surface area); the stored field is then shifted so sea level is 0.

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Field, Partition};
use geoforge_products::surface::{GeologicProvince, Province};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_tectonics::boundaries::BoundaryParams;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

mod sags;
mod shaper;
use shaper::Shaper;

/// Island arcs: the submarine ridge, the tallest volcanoes on it (m), and their spacing (km).
const ARC_RIDGE_M: f64 = -1800.0;
/// Block uplifts over a flat slab: the regional rise, the ranges' height above it, the
/// ranges' spacing and the taper at the province's edge.
const BASEMENT_RISE_M: f64 = 1200.0;
const BASEMENT_RANGE_M: f64 = 2200.0;
const BASEMENT_BLOCK_KM: f64 = 180.0;
const BASEMENT_EDGE_KM: f64 = 120.0;
/// A flat slab's basement uplift's elevation intensity: the full height above. Inland ranges
/// stand higher or lower by their own intensity against it.
const BASEMENT_INTENSITY: f64 = 0.7;
/// Peaks of an island arc's strongest stretches: the Aleutians' reach 2.9 km, the Lesser
/// Antilles' 1.5 km, the Marianas' 1 km.
const ARC_PEAK_M: f64 = 2400.0;
/// A plume lifts the continent round it in a swell this high at most and this wide (1/e
/// radius); neighbouring plumes' swells merge, never passing the height. Fitted to Earth's
/// hotspots against ETOPO1 on CRUST1.0's thickness, land and shelves (least squares: 550–600
/// m over 750–1050 km).
const PLUME_SWELL_M: f64 = 600.0;
const PLUME_SWELL_KM: f64 = 800.0;
/// An upwelling lifts the continents over it in a superswell this high and this wide (1/e
/// radius, degrees): Africa's stands southern and eastern Africa ~1 km high, the dynamic
/// topography of the mantle rising over the African LLSVP (Lithgow-Bertelloni & Silver
/// 1998; Nyblade & Robinson 1994).
const SUPERSWELL_M: f64 = 1000.0;
const SUPERSWELL_DEG: f64 = 20.0;
const ARC_VOLCANO_SPACING_KM: f64 = 70.0;
/// Length of the stretches an arc's height varies over.
const ARC_SEGMENT_KM: f64 = 900.0;
/// Flood basalts younger than this still sit on their plume's dome (Ethiopia's are 30 Ma).
const PLUME_HEAD_MAX_AGE_MA: f64 = 45.0;
/// Dynamic topography: continents are lowest within the first distance behind an active
/// margin's arc or orogen and highest beyond the second, km; `DYNAMIC_LOW_SHARE` of the swell is below
/// the base; and smooth noise adds or takes this much, m.
const DYNAMIC_NEAR_KM: f64 = 1000.0;
const DYNAMIC_FAR_KM: f64 = 3500.0;
const DYNAMIC_LOW_SHARE: f64 = 0.0;
const DYNAMIC_NOISE_M: f64 = 300.0;
/// The broad swell under orogens and arcs, m.
const OROGEN_SWELL_M: f64 = 600.0;
/// Plates faster than the first speed lose swell, up to `DYNAMIC_FAST_CUT` of it at the
/// second, cm/yr (Australia moves 7 cm/yr, Africa 2).
const DYNAMIC_SLOW_CM_YR: f64 = 3.0;
const DYNAMIC_FAST_CM_YR: f64 = 7.0;
const DYNAMIC_FAST_CUT: f64 = 0.7;
/// An orogenic plateau rises to full height over this far in from its outer edges, km.
const PLATEAU_EDGE_KM: f64 = 120.0;
/// Within this distance of a convergent boundary coastlines are not roughened: an active
/// margin's coast runs straight along its trench.
const STRAIGHT_COAST_KM: f64 = 800.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ElevationParams {
    /// Continental freeboard: base elevation of stable continental crust, m.
    pub continental_base_m: f64,
    /// Scale of terrain noise (1 = Earth-like relief).
    pub roughness_scale: f64,
    /// Dynamic topography: how much higher a continent stands far from every convergent
    /// boundary than right behind one, m (mantle flow drags continents down above sinking
    /// slabs and lifts them far from any: Africa and Brazil's highlands stand high, the
    /// Amazon and Mesopotamia low). With the basins and swells on top, 1200 m keeps a quarter
    /// of the land above 1000 m, as on Earth.
    pub plateau_m: f64,
    /// Width of the continental slope, km.
    pub slope_width_km: f64,
    /// Basins and swells of stable continents where no crust thickness is given (with one, a
    /// world's past and plumes make them): how far the broad sags and rises stand from
    /// the mean, m (fractal noise peak; its spread is about a quarter of this). Africa is
    /// a mosaic of them a thousand kilometres or so across — the Congo, Chad, Taoudeni and
    /// Kalahari basins between the Ahaggar, Tibesti, Darfur and Bié swells (Burke 1996) — and
    /// every old continent has its own (Michigan, Williston, Paris, Eyre). They part the
    /// continents into basins nearer Earth's: with them the five largest drain 19% of the land
    /// (Earth's 14%), not 28%, and the largest is 1.2× the Amazon's share, not 2×.
    pub basin_swell_m: f64,
    /// Their size, km.
    pub basin_swell_km: f64,
    pub boundaries: BoundaryParams,
}

impl Default for ElevationParams {
    fn default() -> Self {
        Self { continental_base_m: 250.0, roughness_scale: 1.0, plateau_m: 1200.0, slope_width_km: 90.0, basin_swell_m: 500.0, basin_swell_km: 1200.0, boundaries: BoundaryParams::default() }
    }
}

/// Isostasy of continental crust, fitted to CRUST1.0's thickness against ETOPO1 (continental
/// crust 60°S–60°N; see proposal 0005): cooled crust stands near the plains' height, sinking
/// below `ISOSTASY_THIN_REF_KM`; thicker crust climbs smoothly above the knee at Airy's
/// ~150 m/km; an old craton's cold, dense root shifts that knee upward without pulling
/// normal shields underwater; and young, tectonically reworked lithosphere stands warmer
/// and higher until it cools over a few hundred Myr.
const ISOSTASY_PLAIN_M: f64 = 240.0;
const ISOSTASY_THIN_REF_KM: f64 = 34.0;
const ISOSTASY_THIN_M_PER_KM: f64 = 65.0;
const ISOSTASY_AIRY_M_PER_KM: f64 = 150.0;
const ISOSTASY_AIRY_KNEE_KM: f64 = 41.0;
const ISOSTASY_AIRY_SOFTNESS_KM: f64 = 3.0;
const ISOSTASY_ROOT_KM: f64 = 7.0;
pub(crate) const ISOSTASY_ROOT_AGE_MA: (f64, f64) = (900.0, 1700.0);
const ISOSTASY_WARM_M: f64 = 650.0;
const ISOSTASY_WARM_AGE_MA: (f64, f64) = (150.0, 450.0);
/// Lithosphere behind an active arc is heated now, whatever its rocks' age: fully to the first
/// distance and fading by the second, km (back-arcs run 250–900 km wide and end at craton
/// edges; Hyndman & Currie 2011). Heated through, it stands this share as warm as new
/// lithosphere (fitted on CRUST1.0's crust against ETOPO1 over Earth's back-arcs: 0.73).
/// A rift's heat is its own swell (see `rift_lift_m`).
pub const BACK_ARC_HOT_KM: (f64, f64) = (400.0, 700.0);
pub const BACK_ARC_HEAT: f64 = 0.75;
/// Under the sea, the water's weight presses crust further down: ρm / (ρm − ρw).
const WATER_LOAD: f64 = 3.3 / (3.3 - 1.03);

/// The height continental crust of `thickness_km`, its lithosphere last heated or reworked
/// `age_ma` ago (old enough, it has a craton's cold root; young, it stands warm) and a share
/// `hot` (0–1) of it heated now, stands at by isostasy, m from sea level, at Earth's gravity.
#[must_use]
pub fn isostatic_height_m(thickness_km: f64, age_ma: f64, hot: f64) -> f64 {
    let (r0, r1) = ISOSTASY_ROOT_AGE_MA;
    let craton = geoforge_surface_common::easing::smoothstep(r0, r1, age_ma);
    let t_root = thickness_km - ISOSTASY_ROOT_KM * craton;
    let x = (t_root - ISOSTASY_AIRY_KNEE_KM) / ISOSTASY_AIRY_SOFTNESS_KM;
    let thick_km = ISOSTASY_AIRY_SOFTNESS_KM * (x.max(0.0) + (-x.abs()).exp().ln_1p());
    let thin_m = ISOSTASY_THIN_M_PER_KM * (thickness_km - ISOSTASY_THIN_REF_KM).min(0.0);
    let (w0, w1) = ISOSTASY_WARM_AGE_MA;
    let warm_m = ISOSTASY_WARM_M * (1.0 - geoforge_surface_common::easing::smoothstep(w0, w1, age_ma)).max(hot);
    let dry = ISOSTASY_PLAIN_M + thin_m + ISOSTASY_AIRY_M_PER_KM * thick_km + warm_m;
    if dry < 0.0 { dry * WATER_LOAD } else { dry }
}

/// A filled sag's floor stands this high, m: sediment has filled it to the sea, and its rivers'
/// plain a little above.
pub const SAG_FLOOR_M: f32 = 10.0;
/// How high the floor of a hollow stands at least, of the height of the ground it lies in, up to [`SAG_FLOOR_M`].
const HOLLOW_FLOOR: f64 = 0.2;
/// How deep a hollow's floor lies at most under a sea, of its floor's depth on the whole.
const HOLLOW_AT_SEA: f64 = 1.5;

/// What the past leaves a continent's lithosphere: when it was last reworked (`heated`, Ma),
/// how far it was stretched (`beta`), and the share of full warmth plume heads still give it.
pub(crate) struct Past<'a> {
    pub heated: Option<&'a [f32]>,
    pub beta: Option<&'a [f32]>,
    pub plume_heat: Option<&'a [f32]>,
}

/// McKenzie's (1978) thermal lift of stretched lithosphere, m per unit of `1 − 1/β`: a
/// lithosphere 125 km thick, its base at 1333 °C, α = 3.28e-5 /K, stands αTmL / 2(1 − αTm)
/// higher once stretched, before it cools.
pub const STRETCH_LIFT_M: f64 = 125_000.0 * 3.28e-5 * 1333.0 / (2.0 * (1.0 - 3.28e-5 * 1333.0));
/// The stretched lithosphere's cooling time, Myr (McKenzie 1978).
pub const STRETCH_COOLING_MYR: f64 = 62.8;

/// How much higher lithosphere stretched by `beta` stands, its heat `heated_ma` old, m.
#[must_use]
pub fn stretch_lift_m(beta: f64, heated_ma: f64) -> f64 {
    STRETCH_LIFT_M * (1.0 - 1.0 / beta.max(1.0)) * (-heated_ma.max(0.0) / STRETCH_COOLING_MYR).exp()
}

/// How much of a continent's lithosphere is heated now (0–[`BACK_ARC_HEAT`]): behind an
/// active arc, `behind_arc_km` from it, off cratons.
#[must_use]
pub fn lithosphere_heat(behind_arc_km: f64, craton: bool) -> f64 {
    let (near, far) = BACK_ARC_HOT_KM;
    if craton { 0.0 } else { BACK_ARC_HEAT * (1.0 - geoforge_surface_common::easing::smoothstep(near, far, behind_arc_km)) }
}

/// Ocean depth (positive, m) for crust age `t` Ma, GDH1.
#[must_use]
pub fn gdh1_depth_m(t: f64) -> f64 {
    let t = t.max(0.0);
    if t < 20.0 { 2600.0 + 365.0 * t.sqrt() } else { 5651.0 - 2473.0 * (-0.0278 * t).exp() }
}

pub struct Elevation;

impl Generator for Elevation {
    type Params = ElevationParams;
    const NAME: &'static str = "elevation";
    const VERSION: u32 = 37;
    const LAYER: LayerId = LayerId::Elevation;

    fn needs() -> &'static [ProductId] {
        &[ProductId::CrustType, ProductId::Provinces]
    }
    fn wants() -> &'static [ProductId] {
        &[
            ProductId::CrustAge,
            ProductId::Plates,
            ProductId::Lithology,
            ProductId::CrustThickness,
            ProductId::Blocks,
            ProductId::ThermotectonicAge,
            ProductId::Stretching,
            ProductId::PastEvents,
            ProductId::Plumes,
            ProductId::Upwellings,
        ]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::plate_tectonics(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &ElevationParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.rough_elevation().is_some() {
            return Ok(out);
        }
        let crust = inputs.crust_type().ok_or(Error::MissingInput(ProductId::CrustType))?;
        let provinces = inputs.provinces().ok_or(Error::MissingInput(ProductId::Provinces))?;
        // Land painted on the ocean, and deep sea on a continent, stand on their own crust.
        let standing = inputs.crust_thickness().map_or_else(|| crust.values.clone(), |t| geoforge_crust::painted::standing(&crust.values, provinces, &t.values));
        let shaper = Shaper::new(ctx, inputs, &standing, provinces, p);
        // Given the crust's thickness, continents stand by isostasy (proposal 0005).
        if let Some(thickness) = inputs.crust_thickness() {
            // What the past still holds: plume heads' fading heat, and failed rifts' sags
            // sediment has filled.
            let ground = geoforge_history::Ground { grid: ctx.grid, radius_km: ctx.radius_km(), crust: &standing, crust_age: inputs.crust_age().map(|f| f.values.as_slice()), blocks: inputs.blocks() };
            let (plume_heat, filled) = inputs
                .past_events()
                .map_or_else(Default::default, |past| (geoforge_history::plume_heat(&ground, past), geoforge_history::filled_sags(&ground, past).iter().map(Option::is_some).collect::<Vec<bool>>()));
            let past = Past {
                heated: inputs.thermotectonic_age().map(|f| f.values.as_slice()),
                beta: inputs.stretching().map(|f| f.values.as_slice()),
                plume_heat: (!plume_heat.is_empty()).then_some(plume_heat.as_slice()),
            };
            let (mut e, level) = shaper.isostatic(&thickness.values, inputs.blocks(), &past);
            shaper.cut_trenches(&mut e);
            let margin = shaper.margins();
            let (mut field, sea) = shaper.sea_level(e, &margin);
            // Hollows in ground that stands above the sea are filled above it, and in a shallow
            // sea's floor to near it; ocean trenches keep their depth.
            for (c, ((z, level), m)) in field.iter_mut().zip(&level).zip(&margin).enumerate() {
                if m.is_some() || provinces.row_at(c as Cell).is_some_and(|p| p.kind == GeologicProvince::OceanTrench) {
                    continue;
                }
                let over = level - sea;
                *z = z.max((if over > 0.0 { HOLLOW_FLOOR * over } else { HOLLOW_AT_SEA * over }).min(f64::from(SAG_FLOOR_M)) as f32);
            }
            sags::fill(ctx.grid, &mut field, &filled);
            out.insert(ProductData::RoughElevation(Field::from_values(ctx.grid.spec(), field)));
            return Ok(out);
        }
        // 1. Base + province relief (smooth part).
        let mut e = shaper.base();
        // 2. Soften province edges (two diffusion passes), then cut trenches.
        shaper.soften(&mut e);
        shaper.cut_trenches(&mut e);
        let margin = shaper.margins();
        // 3. Terrain detail scaled by province roughness (quiet on shelves).
        let e = shaper.detail(&e, &margin);
        // 4. Sea level from ocean volume, with shelves planed to sea level.
        let (field, _) = shaper.sea_level(e, &margin);
        out.insert(ProductData::RoughElevation(Field::from_values(ctx.grid.spec(), field)));
        Ok(out)
    }
}

/// Depth (km) inside the plateaus, from their outer edges (not the edge against a front
/// range or arc), so a plateau rises from its back and sides and meets the range at full
/// height. Neighbouring plateaus (a front's steps of convergence) are one plateau. Cells more
/// than twice the edge width inside read as that width.
pub fn plateau_interior_km(grid: &dyn Grid, provinces: &Partition<Province>, r: f64) -> HashMap<Cell, f64> {
    use GeologicProvince as G;
    let cells: Vec<Cell> = grid.cells().filter(|&c| provinces.row_at(c).is_some_and(|p| p.kind == G::OrogenicPlateau)).collect();
    let set: std::collections::HashSet<Cell> = cells.iter().copied().collect();
    let outside = |n: Cell| !set.contains(&n) && provinces.row_at(n).is_none_or(|pr| !matches!(pr.kind, G::CollisionOrogen | G::VolcanicArc));
    let rim: Vec<Cell> = cells.iter().copied().filter(|&c| grid.neighbors(c).iter().any(outside)).collect();
    let d = sparse_dist(grid, &rim, 2.0 * PLATEAU_EDGE_KM / r);
    cells.iter().map(|&c| (c, d.get(&c).map_or(2.0 * PLATEAU_EDGE_KM, |v| v * r))).collect()
}

/// How far a plateau's crust flows to level its top, km: its steps of push and rate blend
/// into one surface (Tibet stands within a few hundred metres of 5 km across 1000 km).
const PLATEAU_LEVEL_KM: f64 = 250.0;

/// Each plateau cell's top above the continental base, m: its province's height (see
/// [`geoforge_geology::provinces::Collision`]) levelled across the plateau over
/// `PLATEAU_LEVEL_KM`.
pub fn plateau_tops(grid: &dyn Grid, provinces: &Partition<Province>, r: f64, relief: f64) -> HashMap<Cell, f64> {
    use GeologicProvince as G;
    let mut top: HashMap<Cell, f64> = grid
        .cells()
        .filter_map(|c| {
            provinces
                .row_at(c)
                .filter(|p| p.kind == G::OrogenicPlateau)
                .map(|p| (c, geoforge_geology::provinces::Collision::at_rate(p.convergence_rate_cm_yr).plateau_m * relief * p.elevation_intensity))
        })
        .collect();
    let mut cells: Vec<Cell> = top.keys().copied().collect();
    cells.sort_unstable();
    // Each pass of neighbour means spreads a cell's height by ~0.6 cells: enough passes for
    // a spread of half the levelling distance.
    let passes = (0.5 * PLATEAU_LEVEL_KM / (grid.spacing_rad() * r) / 0.6).powi(2).ceil() as usize;
    for _ in 0..passes {
        let prev = top.clone();
        for &c in &cells {
            let (sum, n) = grid.neighbors(c).iter().filter_map(|nb| prev.get(&nb)).fold((prev[&c], 1.0), |(s, n), v| (s + v, n + 1.0));
            top.insert(c, sum / n);
        }
    }
    top
}

/// Plateau interiors deeper than this sit in their front range's rain shadow and drain into
/// their own basins: rivers cut only their rims.
pub const PLATEAU_INTERIOR_KM: f64 = PLATEAU_EDGE_KM;

fn sparse_dist(grid: &dyn Grid, sources: &[Cell], max_rad: f64) -> HashMap<Cell, f64> {
    use geoforge_surface_common::heap::MinItem;
    use std::collections::BinaryHeap;
    let mut best: HashMap<Cell, f64> = HashMap::new();
    let mut heap = BinaryHeap::new();
    for &s in sources {
        if best.insert(s, 0.0).is_none() {
            heap.push(MinItem(0.0, s));
        }
    }
    while let Some(MinItem(d, c)) = heap.pop() {
        if best.get(&c).is_some_and(|&b| d > b) {
            continue;
        }
        let pc = grid.center(c);
        for nb in grid.neighbors(c).iter() {
            let nd = d + pc.angle_to(grid.center(nb));
            if nd <= max_rad && best.get(&nb).is_none_or(|&b| nd < b) {
                best.insert(nb, nd);
                heap.push(MinItem(nd, nb));
            }
        }
    }
    best
}

/// The sea level (same datum as `e`) at which water of global-equivalent depth `gel_m`
/// fills exactly the cells below it.
#[must_use]
pub fn sea_level_for_volume(e: &[f64], area_sr: &[f64], gel_m: f64) -> f64 {
    let total: f64 = area_sr.iter().sum();
    let target = gel_m * total;
    let vol = |s: f64| e.iter().zip(area_sr).map(|(&z, &a)| if z < s { (s - z) * a } else { 0.0 }).sum::<f64>();
    let (mut lo, mut hi) = (e.iter().cloned().fold(f64::INFINITY, f64::min), e.iter().cloned().fold(f64::NEG_INFINITY, f64::max) + gel_m * 2.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if vol(mid) < target { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Derived: is this cell under the sea? (Elevation is stored relative to sea level.)
#[must_use]
pub fn is_ocean(elevation_m: f32) -> bool {
    elevation_m < 0.0
}

/// Derived: slope magnitude (rise over run, dimensionless) at a cell.
#[must_use]
pub fn slope(grid: &dyn Grid, elev: &[f32], c: Cell, radius_km: f64) -> f64 {
    let pc = grid.center(c);
    grid.neighbors(c).iter().map(|n| (f64::from(elev[n as usize]) - f64::from(elev[c as usize])).abs() / (pc.angle_to(grid.center(n)) * radius_km * 1000.0)).fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-001"))]
    fn gdh1_matches_published_values() {
        assert!((gdh1_depth_m(0.0) - 2600.0).abs() < 1.0);
        assert!((gdh1_depth_m(10.0) - 3754.0).abs() < 5.0);
        assert!((gdh1_depth_m(100.0) - 5498.0).abs() < 10.0);
        assert!(gdh1_depth_m(180.0) < 5652.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-002"))]
    fn sea_level_holds_volume() {
        let e = vec![-4000.0, -2000.0, 0.0, 1000.0];
        let a = vec![1.0; 4];
        let s = sea_level_for_volume(&e, &a, 1000.0);
        let v: f64 = e.iter().map(|z| (s - z).max(0.0)).sum();
        assert!((v - 4000.0).abs() < 1e-6, "{s} {v}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-008"))]
    fn plateau_tops_are_level() {
        // A plateau 20° across in two provinces, the western half built half as high: the
        // step between them is levelled out, and each half keeps its height far from it.
        use geoforge_core::geom::UnitVec3;
        use geoforge_core::grid::GridSpec;
        use geoforge_core::key::Key;
        use geoforge_core::shapes::{Field, Table};
        let grid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let ll = |c: Cell| grid.center(c).to_lat_lon();
        let owner: Vec<u32> = grid.cells().map(|c| if grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees() < 10.0 { if ll(c).lon_deg < 0.0 { 1 } else { 2 } } else { 3 }).collect();
        let mut table = Table::new();
        let mut low = geoforge_geology::provinces::orogenic_plateau(4.5, 0.0);
        low.elevation_intensity = 0.5;
        table.insert(Key(1), low);
        table.insert(Key(2), geoforge_geology::provinces::orogenic_plateau(4.5, 0.0));
        table.insert(Key(3), geoforge_geology::provinces::platform(1e7));
        let top = plateau_tops(&grid, &Partition { owner: Field::from_values(grid.spec(), owner), table }, 6371.0, 1.0);
        let at = |lon: f64| top[&grid.locate(UnitVec3::from_lat_lon(0.0, lon))];
        let full = geoforge_geology::provinces::Collision::at_rate(4.5).plateau_m;
        let step = at(0.25) - at(-0.25);
        assert!(step < 0.1 * full, "{step} m across the seam, of {} raw", full / 2.0);
        assert!((at(-8.0) - full / 2.0).abs() < 0.05 * full && (at(8.0) - full).abs() < 0.05 * full, "{} and {} far from the seam", at(-8.0), at(8.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-006"))]
    fn crust_stands_by_isostasy() {
        // Cooled middle-aged crust climbs monotonically from thin sea floor through the plains
        // onto Airy's ~150 m/km slope above the knee, without a steep cliff.
        let cooled = |t: f64| isostatic_height_m(t, 500.0, 0.0);
        let heights: Vec<f64> = (20..=80).step_by(5).map(|t| cooled(f64::from(t))).collect();
        assert!(heights.windows(2).all(|w| w[1] > w[0]), "{heights:?}");
        assert!((150.0..=300.0).contains(&cooled(35.0)) && (4200.0..=5200.0).contains(&cooled(70.0)), "{} {}", cooled(35.0), cooled(70.0));
        let slope = (cooled(60.0) - cooled(50.0)) / 10.0;
        assert!((130.0..=165.0).contains(&slope), "slope {slope:.1} m/km");
        // An old craton's root holds thickened crust lower while keeping normal shields above sea level.
        assert!(isostatic_height_m(50.0, 2700.0, 0.0) < cooled(50.0) - 500.0);
        assert!(isostatic_height_m(36.0, 2700.0, 0.0) > 0.0, "shield {} m", isostatic_height_m(36.0, 2700.0, 0.0));
        // Thin crust sinks under the sea, the deeper for the water's weight.
        let dry = ISOSTASY_PLAIN_M + ISOSTASY_THIN_M_PER_KM * (25.0 - ISOSTASY_THIN_REF_KM);
        assert!(cooled(25.0) < dry && cooled(25.0) < 0.0, "{} under the sea, {dry} dry", cooled(25.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-013"))]
    fn young_lithosphere_stands_warm() {
        for t in [35.0, 45.0] {
            let hot = isostatic_height_m(t, 100.0, 0.0);
            let mid = isostatic_height_m(t, 250.0, 0.0);
            let cool = isostatic_height_m(t, 500.0, 0.0);
            assert!(hot > cool + 400.0 && hot > mid && mid > cool, "at {t} km: {hot:.0} / {mid:.0} / {cool:.0}");
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-014"))]
    fn back_arcs_stand_warm() {
        // Heated through, middle-aged lithosphere stands as warm as young; just behind an arc
        // it is three-quarters heated, fading farther back, and a craton stays cold.
        assert!((isostatic_height_m(40.0, 500.0, 1.0) - isostatic_height_m(40.0, 0.0, 0.0)).abs() < 1e-9);
        let behind = isostatic_height_m(40.0, 500.0, lithosphere_heat(100.0, false)) - isostatic_height_m(40.0, 500.0, 0.0);
        assert!(behind > 400.0 && behind < 550.0, "{behind:.0} m");
        assert!(lithosphere_heat(550.0, false) > 0.1 && lithosphere_heat(550.0, false) < 0.6);
        assert!(lithosphere_heat(800.0, false) == 0.0 && lithosphere_heat(100.0, true) == 0.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-018"))]
    fn stretched_lithosphere_stands_warm() {
        // McKenzie: stretched by 2 its lithosphere stands ~1.4 km warmer at once, fading with
        // its cooling time; unstretched it stands as it was.
        assert!((stretch_lift_m(2.0, 0.0) - STRETCH_LIFT_M / 2.0).abs() < 1e-9 && (1_300.0..1_500.0).contains(&stretch_lift_m(2.0, 0.0)));
        assert!((stretch_lift_m(2.0, STRETCH_COOLING_MYR) - stretch_lift_m(2.0, 0.0) / std::f64::consts::E).abs() < 1e-9);
        assert_eq!(stretch_lift_m(1.0, 10.0), 0.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-007"))]
    fn continents_stand_on_their_crust() {
        // A continent 30° across, its crust 35 km thick in the west and 70 in the east.
        use geoforge_body::Archetype;
        use geoforge_core::geom::UnitVec3;
        use geoforge_core::grid::GridSpec;
        use geoforge_core::key::Key;
        use geoforge_core::seed::Seed;
        use geoforge_core::shapes::{Field, Table};
        use geoforge_products::surface::CrustType;
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let land = |c: Cell| grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees() < 30.0;
        let lon = |c: Cell| grid.center(c).to_lat_lon().lon_deg;
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        table.insert(Key(2), geoforge_geology::provinces::abyssal_plain(1e8));
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(Field::from_values(grid.spec(), grid.cells().map(|c| if land(c) { CrustType::Continental } else { CrustType::Oceanic }).collect())));
        inputs.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), grid.cells().map(|c| if land(c) { 1 } else { 2 }).collect()), table }));
        inputs.insert(ProductData::CrustThickness(Field::from_values(
            grid.spec(),
            grid.cells()
                .map(|c| {
                    if !land(c) {
                        7.0
                    } else if lon(c) < 0.0 {
                        35.0
                    } else {
                        70.0
                    }
                })
                .collect(),
        )));
        let out = Elevation::run(&ctx, &inputs, &ElevationParams::default()).unwrap();
        let z = &out.rough_elevation().unwrap().values;
        // Box means, so the roughening before erosion averages out.
        let at = |lo: f64| {
            let cells: Vec<Cell> = grid.cells().filter(|&c| (grid.center(c).to_lat_lon().lon_deg - lo).abs() < 10.0 && grid.center(c).to_lat_lon().lat_deg.abs() < 10.0).collect();
            cells.iter().map(|&c| f64::from(z[c as usize])).sum::<f64>() / cells.len() as f64
        };
        let want = isostatic_height_m(70.0, 500.0, 0.0) - isostatic_height_m(35.0, 500.0, 0.0);
        assert!((at(15.0) - at(-15.0) - want).abs() < 0.1 * want, "{} east, {} west", at(15.0), at(-15.0));
        assert!(at(60.0) < at(-15.0) - 2000.0, "ocean floor {} m", at(60.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-019"))]
    fn plume_heat_lifts_and_old_sags_fill() {
        // A continent 60° in radius (a quarter of the sphere, so the sea stands near Earth's) on 35 km crust. Given a past, a fresh plume head west of its
        // middle warms the ground under it, and a failed rift 300 Myr old east of it, its crust
        // thinned to 8 km so its floor sank below the sea, is filled with sediment to the sea.
        use geoforge_body::Archetype;
        use geoforge_core::geom::UnitVec3;
        use geoforge_core::grid::GridSpec;
        use geoforge_core::key::Key;
        use geoforge_core::seed::Seed;
        use geoforge_core::shapes::{Field, Table};
        use geoforge_products::history::{EventKind, EventProperties, Geometry, PastEvent, PastEvents};
        use geoforge_products::surface::CrustType;
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let land = |c: Cell| grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees() < 60.0;
        let in_sag = |c: Cell| land(c) && (grid.center(c).to_lat_lon().lon_deg - 15.0).abs() < 2.0 && grid.center(c).to_lat_lon().lat_deg.abs() < 12.0;
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        table.insert(Key(2), geoforge_geology::provinces::abyssal_plain(1e8));
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(Field::from_values(grid.spec(), grid.cells().map(|c| if land(c) { CrustType::Continental } else { CrustType::Oceanic }).collect())));
        inputs.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), grid.cells().map(|c| if land(c) { 1 } else { 2 }).collect()), table }));
        inputs.insert(ProductData::CrustThickness(Field::from_values(
            grid.spec(),
            grid.cells()
                .map(|c| {
                    if !land(c) {
                        7.0
                    } else if in_sag(c) {
                        8.0
                    } else {
                        35.0
                    }
                })
                .collect(),
        )));
        let smooth = ElevationParams { roughness_scale: 0.0, ..ElevationParams::default() };
        let bare = Elevation::run(&ctx, &inputs, &smooth).unwrap().rough_elevation().unwrap().values.clone();
        let event = |geometry, kind| PastEvent { geometry, properties: EventProperties { name: String::new(), kind } };
        inputs.insert(ProductData::PastEvents(PastEvents {
            features: vec![
                event(Geometry::Point { coordinates: [-15.0, 0.0] }, EventKind::PlumeHead { age_ma: 0.0, radius_km: 1000.0, added_km: 0.0 }),
                event(Geometry::LineString { coordinates: vec![[15.0, -12.0], [15.0, 12.0]] }, EventKind::Rift { age_ma: 300.0, beta: 2.0, failed: true, width_km: 300.0 }),
            ],
        }));
        let past = Elevation::run(&ctx, &inputs, &smooth).unwrap().rough_elevation().unwrap().values.clone();
        let mean = |z: &[f32], f: &dyn Fn(Cell) -> bool| {
            let cells: Vec<Cell> = grid.cells().filter(|&c| f(c)).collect();
            cells.iter().map(|&c| f64::from(z[c as usize])).sum::<f64>() / cells.len() as f64
        };
        let head = |c: Cell| grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, -15.0)).to_degrees() < 2.0;
        let lift = mean(&past, &head) - mean(&bare, &head);
        assert!((lift - ISOSTASY_WARM_M).abs() < 0.15 * ISOSTASY_WARM_M, "a fresh head lifts {lift} m");
        let sunk = grid.cells().filter(|&c| in_sag(c) && bare[c as usize] < 0.0).count();
        assert!(sunk > 0, "the sag sank below the sea: {} m, {} m on the rest", mean(&bare, &in_sag), mean(&bare, &|c| land(c) && !in_sag(c)));
        assert!(grid.cells().filter(|&c| in_sag(c)).all(|c| past[c as usize] >= 0.99 * SAG_FLOOR_M), "filled to the sea");
    }

    /// Round continents: some hills of the drowned shelf stand out of the sea as islands, and a world with no roughness has none.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-028"))]
    fn drowned_hills_are_islands() {
        use geoforge_body::Archetype;
        use geoforge_core::geom::UnitVec3;
        use geoforge_core::grid::GridSpec;
        use geoforge_core::key::Key;
        use geoforge_core::seed::Seed;
        use geoforge_core::shapes::{Field, Table};
        use geoforge_products::surface::CrustType;
        let (body, grid) = (Archetype::Earth.context(Key(1), "Earth"), GridSpec::Equirect { width: 1440, height: 720 }.build().unwrap());
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let inland_deg = |c: Cell| 50.0 - grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees();
        let of = |f: &dyn Fn(bool) -> f32| Field::from_values(grid.spec(), grid.cells().map(|c| f(inland_deg(c) > 0.0)).collect());
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(Field::from_values(grid.spec(), grid.cells().map(|c| if inland_deg(c) > 0.0 { CrustType::Continental } else { CrustType::Oceanic }).collect())));
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        table.insert(Key(2), geoforge_geology::provinces::abyssal_plain(1e8));
        inputs.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), grid.cells().map(|c| if inland_deg(c) > 0.0 { 1 } else { 2 }).collect()), table }));
        inputs.insert(ProductData::CrustThickness(of(&|land| if land { 36.0 } else { 7.0 })));
        // Dry cells that no dry ground joins to the continent's middle.
        let islands = |roughness_scale: f64| {
            let z = Elevation::run(&ctx, &inputs, &ElevationParams { roughness_scale, ..ElevationParams::default() }).unwrap().rough_elevation().unwrap().values.clone();
            let middle = grid.cells().find(|&c| inland_deg(c) > 49.0 && z[c as usize] > 0.0).unwrap();
            let (mut joined, mut from) = (vec![false; z.len()], vec![middle]);
            joined[middle as usize] = true;
            while let Some(c) = from.pop() {
                for n in grid.neighbors(c).as_slice().iter().copied() {
                    if z[n as usize] > 0.0 && !std::mem::replace(&mut joined[n as usize], true) {
                        from.push(n);
                    }
                }
            }
            grid.cells().filter(|&c| z[c as usize] > 0.0 && !joined[c as usize]).map(inland_deg).collect::<Vec<_>>()
        };
        let (rough, smooth) = (islands(1.0), islands(0.0));
        assert!(rough.len() >= 20, "{} cells of islands", rough.len());
        assert!(rough.iter().all(|&d| (0.0..12.0).contains(&d)), "on the shelf");
        assert!(smooth.is_empty(), "{} cells of islands with no hills", smooth.len());
    }

    /// A continent of three countries on ever thicker crust, each one block: hills are higher the
    /// higher the country, none is lifted or sunk by them, and no hollow in dry ground is flooded.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-025"))]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-027"))]
    fn hills_grow_with_the_ground() {
        use geoforge_body::Archetype;
        use geoforge_core::grid::GridSpec;
        use geoforge_core::key::Key;
        use geoforge_core::seed::Seed;
        use geoforge_core::shapes::{Field, Table};
        use geoforge_products::surface::{Block, BlockKind, CrustType};
        let (body, grid) = (Archetype::Earth.context(Key(1), "Earth"), GridSpec::Equirect { width: 720, height: 360 }.build().unwrap());
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        // Long countries side by side, 40° from the Greenwich meridian to either side.
        let country = |c: Cell| {
            let at = grid.center(c).to_lat_lon();
            (at.lat_deg.abs() < 50.0 && at.lon_deg.abs() < 60.0).then(|| 1 + ((at.lon_deg + 60.0) / 40.0) as u32)
        };
        let of = |f: &dyn Fn(Option<u32>) -> f32| Field::from_values(grid.spec(), grid.cells().map(|c| f(country(c))).collect());
        let mut inputs = Products::new();
        inputs.insert(ProductData::CrustType(Field::from_values(grid.spec(), grid.cells().map(|c| if country(c).is_some() { CrustType::Continental } else { CrustType::Oceanic }).collect())));
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        table.insert(Key(2), geoforge_geology::provinces::abyssal_plain(1e8));
        inputs.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), grid.cells().map(|c| if country(c).is_some() { 1 } else { 2 }).collect()), table }));
        inputs.insert(ProductData::CrustThickness(of(&|k| k.map_or(7.0, |k| [0.0, 18.0, 22.0, 26.0][k as usize]))));
        let mut blocks = Table::new();
        for k in 1..=3 {
            blocks.insert(Key(k), Block { kind: BlockKind::Terrane, age_ma: 1000.0, strength: 0.5 });
        }
        inputs.insert(ProductData::Blocks(Partition { owner: Field::from_values(grid.spec(), grid.cells().map(|c| country(c).unwrap_or(0)).collect()), table: blocks }));
        let run = |roughness_scale: f64| Elevation::run(&ctx, &inputs, &ElevationParams { roughness_scale, ..ElevationParams::default() }).unwrap().rough_elevation().unwrap().values.clone();
        let (rough, smooth) = (run(1.0), run(0.0));
        // Well inside each country.
        let inside = |k: u32| -> Vec<usize> {
            let at = |c: Cell| grid.center(c).to_lat_lon();
            grid.cells().filter(|&c| at(c).lat_deg.abs() < 38.0 && (at(c).lon_deg + 80.0 - 40.0 * f64::from(k)).abs() < 13.0).map(|c| c as usize).collect()
        };
        let mut last = 0.0;
        for k in 1..=3 {
            let cells = inside(k);
            let off: Vec<f64> = cells.iter().map(|&c| f64::from(rough[c] - smooth[c])).collect();
            let n = off.len() as f64;
            let (mean, stands) = (off.iter().sum::<f64>() / n, cells.iter().map(|&c| f64::from(smooth[c])).sum::<f64>() / n);
            let spread = (off.iter().map(|d| (d - mean).powi(2)).sum::<f64>() / n).sqrt();
            assert!(spread > last, "country {k} at {stands:.0} m: {spread:.0} m of hills, {last:.0} in the last");
            assert!(mean.abs() < 0.12 * stands.max(200.0), "country {k} at {stands:.0} m keeps its level: {mean:.0} m");
            assert!(cells.iter().all(|&c| smooth[c] <= 0.0 || rough[c] > 0.0), "no hollow is flooded");
            last = spread;
        }
    }
}
