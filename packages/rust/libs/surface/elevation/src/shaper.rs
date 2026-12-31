//! The rough heightmap, step by step: what each cell stands on (crust age, distance to the
//! continent's edge and to the axes of its province's boundary, plate speed, plumes), then
//! the base and province relief, softened edges and trenches, terrain detail, and sea level
//! with its shelves.

use super::{
    ARC_PEAK_M, ARC_RIDGE_M, ARC_SEGMENT_KM, ARC_VOLCANO_SPACING_KM, BACK_ARC_HOT_KM, BASEMENT_BLOCK_KM, BASEMENT_EDGE_KM, BASEMENT_INTENSITY, BASEMENT_RANGE_M, BASEMENT_RISE_M, DYNAMIC_FAR_KM,
    DYNAMIC_FAST_CM_YR, DYNAMIC_FAST_CUT, DYNAMIC_LOW_SHARE, DYNAMIC_NEAR_KM, DYNAMIC_NOISE_M, DYNAMIC_SLOW_CM_YR, ElevationParams, ISOSTASY_ROOT_AGE_MA, OROGEN_SWELL_M, PLATEAU_EDGE_KM,
    PLUME_HEAD_MAX_AGE_MA, PLUME_SWELL_KM, PLUME_SWELL_M, STRAIGHT_COAST_KM, SUPERSWELL_DEG, SUPERSWELL_M, gdh1_depth_m, isostatic_height_m, lithosphere_heat, plateau_interior_km, plateau_tops,
    sea_level_for_volume, sparse_dist, stretch_lift_m,
};
use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::Partition;
use geoforge_geology::provinces as pc;
use geoforge_products::surface::{Block, BlockKind, BoundarySegment as Segment, CrustType, GeologicProvince as G, Province};
use geoforge_products::{Products, RunContext};
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use geoforge_tectonics::boundaries;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};

/// A continental margin cell: (distance to the crust's edge, slope width, shelf width), km.
pub(crate) type Margin = Option<(f64, f64, f64)>;

/// Everything the heightmap is shaped from, worked out once.
pub(crate) struct Shaper<'a> {
    grid: &'a dyn Grid,
    r: f64,
    p: &'a ElevationParams,
    crust: &'a [CrustType],
    provinces: &'a Partition<Province>,
    age: Vec<f32>,
    noise: TerrainNoise,
    plateau_noise: TerrainNoise,
    basin_noise: TerrainNoise,
    /// Distance to the continent–ocean crust edge, both sides, km; the same perturbed (the
    /// continental rise's sediment varies along it); and how much wider or narrower than
    /// usual the shelf is at each place along a passive margin.
    edge_raw: Vec<f64>,
    edge_km: Vec<f64>,
    /// How far inland its landmass's deepest ground lies, km (0 at sea).
    core_km: Vec<f64>,
    shelf_factor: Vec<f64>,
    behind_margin_km: Vec<f64>,
    /// Distance behind the nearest arc, km (to [`BACK_ARC_HOT_KM`]'s far end).
    behind_arc_km: Vec<f64>,
    plate_speed_cm_yr: Vec<f64>,
    by_owner: BTreeMap<Key, Vec<Cell>>,
    axis_km: BTreeMap<G, HashMap<Cell, f64>>,
    interior_km: HashMap<Cell, f64>,
    plateau_top: HashMap<Cell, f64>,
    spacing_km: f64,
    relief: f64,
    /// The depth of the body's surface water if spread evenly, m, and each cell's area, sr.
    gel_m: f64,
    areas: Vec<f64>,
    /// Plumes and their strengths.
    plumes: Vec<(UnitVec3, f64)>,
    /// Upwellings and their strengths.
    upwellings: Vec<(UnitVec3, f64)>,
}

impl<'a> Shaper<'a> {
    pub(crate) fn new(ctx: &RunContext<'a>, inputs: &Products, crust: &'a [CrustType], provinces: &'a Partition<Province>, p: &'a ElevationParams) -> Self {
        // Randomness is drawn from the `elevation` seed, as before the heightmap was split
        // into rough and eroded layers, so the split changed no existing world.
        let grid = ctx.grid;
        let r = ctx.radius_km();
        let n = grid.len();
        let mut age: Vec<f32> = inputs.crust_age().map_or_else(|| vec![80.0; n], |f| f.values.clone());
        // Sea floor painted on a continent is as old as it was painted.
        for (c, own) in inputs.crust_type().iter().flat_map(|f| f.values.iter().enumerate()) {
            if *own == CrustType::Continental && crust[c] == CrustType::Oceanic {
                age[c] = provinces.row_at(c as Cell).map_or(age[c], |p| p.age_ma as f32);
            }
        }
        let seed = ctx.seed(ProductId::Elevation).value();
        let segments = inputs.plates().map(|pl| boundaries::analyze(grid, pl, r, &p.boundaries)).unwrap_or_default();
        let (edge_raw, edge_km, shelf_factor) = coast_edges(grid, crust, r, &segments, &TerrainNoise::new(seed ^ 0xC0A57));
        let core_km = landmass_cores(grid, crust, &edge_raw);
        let by_owner = provinces.cells_by_owner();
        let axis_km = axis_distances(grid, provinces, &by_owner, &segments, r);
        let mut interior_km = belt_interiors(grid, provinces, &by_owner, r);
        interior_km.extend(plateau_interior_km(grid, provinces, r));
        let relief = geoforge_surface_common::relief::relief_scale(ctx.body);
        Self {
            grid,
            r,
            p,
            crust,
            provinces,
            age,
            noise: TerrainNoise::new(seed),
            plateau_noise: TerrainNoise::new(seed ^ 0x0071_A7EA),
            basin_noise: TerrainNoise::new(seed ^ 0xBA51_5E11),
            edge_raw,
            edge_km,
            core_km,
            shelf_factor,
            behind_margin_km: behind_margins(grid, provinces, r),
            behind_arc_km: behind_arcs(grid, provinces, inputs.plates().map(|pl| pl.owner.values.as_slice()), r),
            plate_speed_cm_yr: plate_speeds(grid, inputs, r),
            by_owner,
            axis_km,
            interior_km,
            plateau_top: plateau_tops(grid, provinces, r, relief),
            spacing_km: grid.spacing_rad() * r,
            relief,
            gel_m: ctx.body.interior.surface_ocean_gel_km() * 1000.0,
            areas: grid.cells().map(|c| grid.area_sr(c)).collect(),
            plumes: plumes(grid, inputs, provinces),
            upwellings: inputs.upwellings().map_or_else(Vec::new, |f| grid.cells().filter(|&c| f.values[c as usize] > 0.0).map(|c| (grid.center(c), f64::from(f.values[c as usize]))).collect()),
        }
    }

    /// Distance (km) from the nearest source boundary of cell `c`'s province's own kind.
    fn bdist(&self, c: Cell) -> Option<f64> {
        let kind = self.provinces.row_at(c)?.kind;
        Some(self.axis_km.get(&kind)?.get(&c).map_or(f64::INFINITY, |v| v * self.r))
    }

    fn collision(&self, prov: &Province) -> pc::Collision {
        let c = pc::Collision::at_rate(prov.convergence_rate_cm_yr);
        pc::Collision { range_m: c.range_m * self.relief, plateau_m: c.plateau_m * self.relief, foreland_m: c.foreland_m * self.relief, ..c }
    }

    /// Arcs rise and fall along their length, in stretches of several hundred km: the
    /// central Andes stand 2 km above the northern; volcano-free gaps open where the
    /// factor is lowest.
    fn along_arc(&self, pt: UnitVec3) -> f64 {
        (0.85 + 1.4 * self.plateau_noise.fbm(pt, self.r / ARC_SEGMENT_KM, 2)).clamp(0.35, 1.3)
    }

    /// The mantle's rise at `pt`, m: the plumes' swells (each a Gaussian by its strength,
    /// merged) and the upwellings' superswells.
    fn rise(&self, pt: UnitVec3) -> f64 {
        let swell = 1.0 - (-self.plumes.iter().map(|(a, s)| s * (-(a.angle_to(pt) * self.r / PLUME_SWELL_KM).powi(2)).exp()).sum::<f64>()).exp();
        let superswell: f64 = self.upwellings.iter().map(|(a, s)| s * (-(a.angle_to(pt).to_degrees() / SUPERSWELL_DEG).powi(2)).exp()).sum();
        PLUME_SWELL_M * swell + SUPERSWELL_M * superswell
    }

    /// Heights by isostasy from the crust's `thickness` (km): continents stand as their
    /// crust, its lithosphere's age (its thermotectonic age, Ma, where given, else its
    /// block's), its stretching and the heat plume heads left hold them (see
    /// [`isostatic_height_m`]); ocean floor as in
    /// [`Self::base`].
    pub(crate) fn isostatic(&self, thickness: &[f32], blocks: Option<&Partition<Block>>, past: &crate::Past<'_>) -> (Vec<f64>, Vec<f64>) {
        let (heated, beta) = (past.heated, past.beta);
        let grains = blocks.map(|b| grains(self.grid, b)).unwrap_or_default();
        let along = |c: Cell| {
            let pt = self.grid.center(c);
            blocks.and_then(|b| b.owner_of(c)).and_then(|k| grains.get(&k)).map_or(pt.v(), |g| g.along(pt))
        };
        let (level, rough): (Vec<f64>, Vec<f64>) = (0..self.grid.len() as Cell)
            .into_par_iter()
            .map(|c| {
                if self.crust[c as usize] == CrustType::Oceanic {
                    return (self.base_at(c) + self.oceanic_peaks_m(c, self.provinces.row_at(c)), 0.0);
                }
                let block = blocks.and_then(|b| b.row_at(c));
                let age = rooted_only_on_cratons(block, lithosphere_age(block, heated.map(|h| f64::from(h[c as usize]))));
                let stretched = beta.map_or(0.0, |b| stretch_lift_m(f64::from(b[c as usize]), age));
                let plume = past.plume_heat.map_or(0.0, |h| f64::from(h[c as usize]));
                let hot = lithosphere_heat(self.behind_arc_km[c as usize], block.is_some_and(|b| b.kind == BlockKind::Craton)).max(plume);
                // A range's load bends the plate beside it down into a foreland basin.
                let moat = match self.provinces.row_at(c) {
                    Some(prov) if prov.kind == G::ForelandBasin => {
                        let shape = self.collision(prov);
                        -shape.foreland_m * (1.0 - smoothstep(0.0, shape.foreland_km, self.bdist(c).unwrap_or(0.0)))
                    }
                    _ => 0.0,
                };
                // A little roughness for the rivers to find their way by (erosion makes the
                // relief), and ranges and basins where the crust has been thickened, as rough
                // as it is thickened (Tibet's ~1 km between its ranges and its lakes).
                let (pt, t) = (self.grid.center(c), f64::from(thickness[c as usize]));
                let faulted = SQUEEZED_RELIEF_M_PER_KM * (t - SQUEEZED_FROM_KM).max(0.0) * (self.noise.ridged_at(along(c), DETAIL_FREQ * 3.0, 5) - 0.5);
                let rough = self.p.roughness_scale * (SEED_ROUGHNESS_M * self.noise.fbm(pt, DETAIL_FREQ, 5) + faulted);
                // Isostasy holds whatever the gravity; gravity sets how thick the crust piles
                // (the crust's own limit) and how high the mantle lifts it.
                let level = isostatic_height_m(t, age, hot) + stretched + self.mantle(c) + moat;
                (level, rough)
            })
            .unzip();
        let sea = self.sea_over(&level);
        let heights = (0..self.grid.len() as Cell)
            .into_par_iter()
            .map(|c| {
                let i = c as usize;
                let fabric = if self.crust[i] == CrustType::Oceanic { 0.0 } else { self.fabric((self.grid.center(c), along(c)), level[i] - sea) };
                level[i] + rough[i] + self.p.roughness_scale * fabric
            })
            .collect();
        (heights, level)
    }

    /// The hills and hollows of old rock, m, on ground that stands `level` over the sea: folds, faults and
    /// hard beds that ages of wear have left, as rough once rivers have worn it as Earth's land is there, in some
    /// countries many times what it is in others.
    fn fabric(&self, (p, along): (UnitVec3, Vec3), level: f64) -> f64 {
        let stands = FABRIC_M.0 + FABRIC_M.1 * level.clamp(0.0, FABRIC_TOP_M.0);
        // Higher ground is as rough as its rivers make it, and a shallow sea's floor is planed.
        let own = stands * (1.0 - smoothstep(FABRIC_TOP_M.0, FABRIC_TOP_M.1, level)) * smoothstep(-PLANED_M, 0.0, level);
        let rugged = (FABRIC_DIFFERS * self.basin_noise.fbm(p, self.r / FABRIC_COUNTRY_KM, 3)).exp();
        let sizes = std::iter::successors(Some(FABRIC_KM), |km| Some(km / 2.0)).take_while(|km| *km >= 2.0 * self.spacing_km);
        let hills = own * rugged * sizes.map(|km| self.noise.fbm_at(along, self.r / km + 0.37, 1)).sum::<f64>();
        // Hollows fill as they sink, so none goes down to the sea; hills stand no higher over their
        // country than hollows lie under it, so the country keeps its level.
        let room = HOLLOWS * level.max(HOLLOWS_LEAST_M);
        room * (hills / room).tanh()
    }

    /// How far a hill of old rock stands out of the shelf at `c`, m: the sea has drowned the country and
    /// planed what lies between, so hilly coasts have islands off them and flat ones none.
    fn drowned_hill(&self, c: Cell) -> f64 {
        let p = self.grid.center(c);
        if self.crust[c as usize] == CrustType::Oceanic { 0.0 } else { (self.fabric((p, p.v()), DROWNED_COUNTRY_M) - SWEPT_M).max(0.0) }
    }

    /// The mantle's lift or sag under a continent, m: plume swells and superswells; hot mantle
    /// under a rift, lifting its flanks while its axis drops; and a sinking slab dragging the
    /// interior behind its margin down (the Amazon). A world's basins and swells come from its
    /// past (failed rifts, plume heads) and its plumes, not from noise.
    fn mantle(&self, c: Cell) -> f64 {
        let kind = self.provinces.row_at(c).map(|p| p.kind);
        let swell = self.rise(self.grid.center(c));
        let rift = if kind == Some(G::ContinentalRift) { rift_lift_m(self.bdist(c).unwrap_or(f64::INFINITY)) } else { 0.0 };
        let d = self.behind_margin_km[c as usize];
        let sag = -SLAB_SAG_M * smoothstep(0.0, SLAB_SAG_INSET_KM, d) * (1.0 - smoothstep(DYNAMIC_NEAR_KM, DYNAMIC_FAR_KM, d));
        self.relief * (swell + rift + sag)
    }

    /// Step 1: base and province relief, the smooth part.
    pub(crate) fn base(&self) -> Vec<f64> {
        (0..self.grid.len() as Cell).into_par_iter().map(|c| self.base_at(c)).collect()
    }

    fn base_at(&self, c: Cell) -> f64 {
        let i = c as usize;
        let ocean = self.crust[i] == CrustType::Oceanic;
        let base_cont = self.continental_base(c, ocean);
        let z = if ocean {
            // Sediment fill (isostatically compensated) thickens with age and toward
            // continents (the continental rise).
            let a = f64::from(self.age[i]);
            let sediment = 380.0 * (a / 100.0).sqrt().min(1.4) + 1400.0 * (-self.edge_km[i] / 280.0).exp();
            -gdh1_depth_m(a) + sediment
        } else {
            let pt = self.grid.center(c);
            base_cont + 650.0 * self.noise.fbm(pt, 1.6, 3) + 280.0 * self.noise.fbm(pt, 5.0, 3) + self.relief * self.rise(pt)
        };
        let Some(key) = self.provinces.owner_of(c) else { return z };
        let Some(prov) = self.provinces.table.get(key) else { return z };
        self.province_height(c, prov, z, base_cont, ocean)
    }

    /// The level continental crust stands at before its province's relief: broad plateaus
    /// lift every continental province alike (Africa, Iran, Tibet).
    fn continental_base(&self, c: Cell, ocean: bool) -> f64 {
        let (p, i) = (self.p, c as usize);
        let base_cont = p.continental_base_m;
        let kind = self.provinces.row_at(c).map(|p| p.kind);
        if ocean {
            base_cont
        } else if matches!(kind, Some(G::CollisionOrogen | G::OrogenicPlateau | G::VolcanicArc)) {
            // Orogens and arcs stand on their own crustal roots; only a broad, smooth
            // swell lifts some of them further (calibrated with their heights).
            base_cont + OROGEN_SWELL_M * smoothstep(0.0, 0.3, self.plateau_noise.fbm(self.grid.center(c), 1.1, 2))
        } else {
            // Far from any slab and slow over the mantle (Africa) stands high; behind an
            // active margin (the Amazon) or racing over old slabs (Australia, India), low.
            let far = smoothstep(DYNAMIC_NEAR_KM, DYNAMIC_FAR_KM, self.behind_margin_km[i]);
            let slow = 1.0 - DYNAMIC_FAST_CUT * smoothstep(DYNAMIC_SLOW_CM_YR, DYNAMIC_FAST_CM_YR, self.plate_speed_cm_yr[i]);
            // Upwellings are patchy: the swell covers part of a far, slow interior
            // (southern and eastern Africa, not the Sahara).
            let up = (0.65 + 0.45 * self.plateau_noise.fbm(self.grid.center(c), 1.1, 3) / 0.3).clamp(0.3, 1.0);
            let swell = (self.plateau_noise.fbm(self.grid.center(c), 2.3, 3) / 0.3).clamp(-0.2, 1.5);
            // Basins and swells on old, stable crust; subdued where a sinking slab
            // drags the whole interior down (the Amazon), absent in flexural forelands
            // (Mesopotamia) and rifts, which have their own shapes.
            let stable = matches!(kind, Some(G::Craton | G::Platform | G::PaleoOrogen | G::IntracratonicBasin) | None);
            let basins = if stable { p.basin_swell_m * (0.4 + 0.6 * far) * self.basin_noise.fbm(self.grid.center(c), self.r / p.basin_swell_km.max(1.0), 3) } else { 0.0 };
            base_cont + p.plateau_m * (far * slow * up - DYNAMIC_LOW_SHARE) + DYNAMIC_NOISE_M * swell + basins
        }
    }

    /// Cell `c`'s height in its province `prov`, from `z` (its height before the province)
    /// and `base_cont` (its continental base).
    fn province_height(&self, c: Cell, prov: &Province, z: f64, base_cont: f64, ocean: bool) -> f64 {
        let d = self.bdist(c).unwrap_or(0.0);
        match prov.kind {
            G::CollisionOrogen | G::OrogenicPlateau | G::ForelandBasin | G::VolcanicArc => self.collision_height(c, prov, z, base_cont, ocean, d),
            G::AccretionaryWedge => {
                if ocean {
                    z * 0.45
                } else {
                    base_cont + 300.0
                }
            }
            // Onshore at an Andean margin: the coastal range and central valley.
            G::ForearcBasin => {
                if ocean {
                    z.max(-3200.0)
                } else {
                    base_cont + 300.0 * self.relief
                }
            }
            G::BackarcBasin => {
                if ocean {
                    z.min(-2800.0)
                } else {
                    base_cont - 300.0
                }
            }
            G::MidOceanRidge | G::OceanicPlateau | G::OceanicHotspotTrack => self.oceanic_height(c, prov, z, d),
            G::ContinentalHotspotTrack => base_cont + 1100.0,
            G::ContinentalFloodBasalt => base_cont + 600.0,
            G::Craton => base_cont + 120.0,
            G::Platform => base_cont - 60.0,
            G::IntracratonicBasin => base_cont - 230.0,
            G::ContinentalRift => base_cont + 900.0 * (1.0 - (-(d / 90.0).powi(2)).exp()) - 1300.0 * (-(d / 30.0).powi(2)).exp() + 250.0,
            G::PaleoOrogen | G::BasementUplift => self.old_belt_height(c, prov, base_cont),
            G::OceanTrench | G::ExtendedCrust | G::AbyssalPlain | G::OceanicFractureZone | G::HotspotTrack => z,
            // Rigid-lid kinds: drawn by `lid::LidElevation`.
            G::CrateredHighlands
            | G::CrateredIce
            | G::VolcanicPlains
            | G::ImpactBasin
            | G::VolcanicRise
            | G::ShieldVolcano
            | G::Corona
            | G::Tessera
            | G::RidgedPlains
            | G::ChaosTerrain
            | G::DilationalBand
            | G::RidgeLinea
            | G::GroovedTerrain => z,
        }
    }

    /// Ranges, plateaus, forelands and arcs where plates converge.
    fn collision_height(&self, c: Cell, prov: &Province, z: f64, base_cont: f64, ocean: bool, d: f64) -> f64 {
        match prov.kind {
            // Steep front from the foreland up to the crest, then down the back to the
            // plateau (or to the plain behind, where there is none). The crest rises and
            // falls along the range by a fifth either way, as a cordillera's does.
            G::CollisionOrogen => {
                let shape = self.collision(prov);
                let crest = 0.4 * shape.range_km;
                let range_m = shape.range_m * (1.0 + 0.6 * (self.along_arc(self.grid.center(c)) - 0.85)).clamp(0.8, 1.2);
                if d < crest { base_cont + range_m * smoothstep(0.0, crest, d) } else { base_cont + range_m + (shape.plateau_m - range_m) * smoothstep(crest, shape.range_km, d) }
            }
            G::OrogenicPlateau => {
                // Ragged margins: the edge ramp, half done at the edge on average, starts
                // early or late along it.
                let inside = self.interior_km.get(&c).copied().unwrap_or(2.0 * PLATEAU_EDGE_KM) + 0.5 * PLATEAU_EDGE_KM * (1.0 + self.noise.fbm(self.grid.center(c), 12.0, 3));
                base_cont + self.plateau_top.get(&c).copied().unwrap_or(0.0) * smoothstep(0.0, PLATEAU_EDGE_KM, inside)
            }
            // Bent down under the range's load and filled with its debris.
            G::ForelandBasin => {
                let shape = self.collision(prov);
                base_cont - shape.foreland_m * (1.0 - smoothstep(0.0, shape.foreland_km, d))
            }
            _ => {
                let seg = self.along_arc(self.grid.center(c));
                if ocean {
                    // The submarine ridge an island arc's volcanoes stand on (step 3);
                    // its strongest stretches have thickened into larger islands.
                    z.max(ARC_RIDGE_M + 600.0 * prov.intensity + 1600.0 * smoothstep(0.9, 1.3, seg))
                } else {
                    // A continental cordillera: ~1.5 km on a slow margin (the
                    // Cascades), ~4 km where convergence is fast (the Andes).
                    // Cordilleras vary less along strike than island arcs (±20%).
                    let (slow_m, fast_m) = geoforge_geology::provinces::ANDEAN_ARC_M;
                    let fast = smoothstep(2.0, 8.0, prov.convergence_rate_cm_yr);
                    base_cont + self.relief * (slow_m + (fast_m - slow_m) * fast) * (1.0 + 0.6 * (seg - 0.85)).clamp(0.75, 1.15)
                }
            }
        }
    }

    /// Slow ridges' axial valleys, oceanic plateaus and seamount chains.
    fn oceanic_height(&self, c: Cell, prov: &Province, z: f64, d: f64) -> f64 {
        let pa = prov.anchor.map(|a| a.angle_to(self.grid.center(c)) * self.r);
        match prov.kind {
            G::MidOceanRidge => {
                if prov.convergence_rate_cm_yr.abs() < 5.0 {
                    z - 900.0 * (-(d / 18.0).powi(2)).exp()
                } else {
                    z
                }
            }
            G::OceanicPlateau => {
                let rad = (prov.width_km / std::f64::consts::PI.sqrt()).max(self.spacing_km);
                z + 2400.0 * smoothstep(0.0, 1.0, 1.0 - pa.unwrap_or(0.0) / rad).max(0.25)
            }
            // A chain of seamounts, ~SEAMOUNT_SPACING_KM apart, sinking as they age (they ride
            // away from the hotspot).
            _ => {
                let along = pa.unwrap_or(0.0);
                let age_ma = along / 80.0;
                let cone = smoothstep(0.1, 0.55, self.noise.fbm(self.grid.center(c), self.r / SEAMOUNT_SPACING_KM, 2));
                z + (2400.0 * (-age_ma / 22.0).exp() + 600.0) * cone
            }
        }
    }

    /// Old belts and basement uplifts, rounded from their edges inward.
    fn old_belt_height(&self, c: Cell, prov: &Province, base_cont: f64) -> f64 {
        let inside = self.interior_km.get(&c).copied().unwrap_or(0.0);
        if prov.kind == G::PaleoOrogen {
            let s = smoothstep(0.0, (prov.width_km * 0.5).max(self.spacing_km), inside);
            // Higher and lower stretches along the belt (the Appalachians reach 2 km in
            // the Smokies and 600 m in Pennsylvania's ridges).
            let along = (0.6 + 1.6 * self.plateau_noise.fbm(self.grid.center(c), 9.0, 2)).clamp(0.25, 1.4);
            base_cont + (250.0 + 1400.0 * (-prov.age_ma / 450.0).exp()) * s * along
        } else {
            // Block ranges of old basement ~100–200 km long between broad basins
            // (the Wind River and Bighorn ranges), on a gentle regional rise.
            let s = smoothstep(0.0, BASEMENT_EDGE_KM.max(self.spacing_km), inside);
            let blocks = smoothstep(0.45, 0.8, self.plateau_noise.ridged(self.grid.center(c), self.r / BASEMENT_BLOCK_KM, 2));
            let height = prov.elevation_intensity / BASEMENT_INTENSITY;
            base_cont + self.relief * (BASEMENT_RISE_M + BASEMENT_RANGE_M * blocks) * s * height
        }
    }

    /// Step 2: two diffusion passes soften province edges.
    pub(crate) fn soften(&self, e: &mut Vec<f64>) {
        let grid = self.grid;
        for _ in 0..2 {
            let prev = e.clone();
            *e = (0..grid.len() as Cell)
                .into_par_iter()
                .map(|c| {
                    let nb = grid.neighbors(c);
                    let m: f64 = nb.iter().map(|x| prev[x as usize]).sum::<f64>() / nb.len() as f64;
                    0.5 * prev[c as usize] + 0.5 * m
                })
                .collect();
        }
    }

    /// Step 2, then: trenches cut along their axes.
    pub(crate) fn cut_trenches(&self, e: &mut [f64]) {
        for (key, cells) in &self.by_owner {
            let Some(prov) = self.provinces.table.get(*key) else { continue };
            if prov.kind != G::OceanTrench {
                continue;
            }
            let depth = 7000.0 + 2500.0 * prov.intensity;
            for &c in cells {
                let d = self.bdist(c).unwrap_or(0.0);
                let z = -depth * (-(d / 35.0).powi(2)).exp().max(0.55);
                e[c as usize] = e[c as usize].min(z);
            }
        }
    }

    /// Continental margin zone: continental crust within slope + shelf width of the
    /// continent–ocean edge. The slope keeps to the crust's edge; the shelf beyond it is
    /// wider or narrower along the margin, so bays are shallow shelf seas and capes reach to
    /// the slope. Shelves are built relative to sea level (step 4).
    pub(crate) fn margins(&self) -> Vec<Margin> {
        self.grid
            .cells()
            .map(|c| {
                let i = c as usize;
                let (slope, shelf, varies) = self.margin_widths(c);
                let shelf = if varies { shelf * self.shelf_factor[i] } else { shelf };
                // A shelf is a landmass's drowned edge: past its slope it reaches at most halfway
                // to the deepest ground (Madagascar keeps its highlands).
                let shelf = shelf.min((SHELF_MAX_CORE_SHARE * self.core_km[i] - slope).max(0.0));
                let d = self.edge_raw[i];
                (self.crust[i] == CrustType::Continental && d < slope + shelf).then_some((d, slope, shelf))
            })
            .collect()
    }

    /// Slope and usual shelf widths (km), and whether the shelf's width varies along the
    /// margin: at an active margin the slope drops straight from a shelf only a few tens of
    /// km wide into the trench (Chile's is 5–30 km, and the land ~50 km from the 2 km
    /// isobath already stands 1–2 km high); stretched crust has wide shelves. Thickened crust
    /// (ranges, plateaus) keeps a narrow shelf along the true edge.
    fn margin_widths(&self, c: Cell) -> (f64, f64, bool) {
        let sw = self.p.slope_width_km;
        match self.provinces.owner_of(c).and_then(|k| self.provinces.table.get(k)).map(|p| p.kind) {
            Some(G::ExtendedCrust) => (sw, 2.0 * SHELF_KM, true),
            Some(G::VolcanicArc | G::AccretionaryWedge | G::ForearcBasin) => (0.3 * sw, 15.0, false),
            Some(G::CollisionOrogen | G::OrogenicPlateau) => (0.5 * sw, 50.0, false),
            _ => (sw, SHELF_KM, true),
        }
    }

    /// Step 3: terrain detail scaled by province roughness, quiet on shelves.
    pub(crate) fn detail(&self, e: &[f64], margin: &[Margin]) -> Vec<f64> {
        (0..self.grid.len() as Cell).into_par_iter().map(|c| self.detail_at(c, e[c as usize], margin[c as usize].is_some())).collect()
    }

    fn detail_at(&self, c: Cell, e: f64, on_margin: bool) -> f64 {
        let (i, rs) = (c as usize, self.p.roughness_scale);
        let pt = self.grid.center(c);
        let prov = self.provinces.owner_of(c).and_then(|k| self.provinces.table.get(k));
        let rough = prov.map_or(0.2, |p| p.roughness);
        let kind = prov.map(|p| p.kind);
        let base = self.noise.fbm(pt, DETAIL_FREQ, 7);
        let land = self.crust[i] == CrustType::Continental;
        let amp = if on_margin {
            60.0
        } else if land {
            120.0 + 900.0 * rough
        } else {
            120.0 + 350.0 * rough
        };
        let mut z = e + rs * amp * base;
        if matches!(kind, Some(G::CollisionOrogen | G::OrogenicPlateau | G::VolcanicArc | G::PaleoOrogen | G::ContinentalRift)) {
            let ridges = self.noise.ridged(pt, DETAIL_FREQ * 3.0, 6);
            z += rs * self.mountain_amplitude(prov, self.crust[i] == CrustType::Oceanic) * (ridges - 0.35);
        }
        // Volcanic island cones along oceanic arcs and seamount ridges on hotspot tracks.
        if !land {
            z += self.oceanic_peaks_m(c, prov);
        }
        z
    }

    /// Volcanic cones on oceanic island arcs (~70 km apart, a few reaching above the sea) and
    /// seamount ridges on oceanic hotspot tracks, m.
    fn oceanic_peaks_m(&self, c: Cell, prov: Option<&Province>) -> f64 {
        let (pt, rs) = (self.grid.center(c), self.p.roughness_scale);
        let mut add = 0.0;
        if prov.is_some_and(|p| p.kind == G::VolcanicArc) {
            let cone = smoothstep(0.1, 0.55, self.noise.fbm(pt, self.r / ARC_VOLCANO_SPACING_KM, 2));
            // Stretches with few or no volcanoes where the arc is weakest.
            let seg = smoothstep(0.45, 1.2, self.along_arc(pt));
            add += rs * (ARC_PEAK_M - ARC_RIDGE_M) * cone * seg * prov.map_or(0.6, |p| 0.6 + 0.4 * p.intensity);
        }
        if prov.is_some_and(|p| p.kind == G::OceanicHotspotTrack) {
            add += rs * 900.0 * (self.noise.ridged(pt, DETAIL_FREQ * 8.0, 3) - 0.5);
        }
        add
    }

    /// How far a mountain province's ridges stand above and below its smooth relief, m.
    fn mountain_amplitude(&self, prov: Option<&Province>, oceanic: bool) -> f64 {
        match prov.map(|p| p.kind) {
            Some(G::CollisionOrogen) => 2600.0 * prov.map_or(0.0, |p| 0.5 + 0.5 * p.intensity),
            // Ranges and basins across the plateau (Tibet's ~1 km internal relief).
            Some(G::OrogenicPlateau) => 1100.0,
            Some(G::VolcanicArc) => {
                if oceanic {
                    300.0
                } else {
                    1800.0
                }
            }
            Some(G::PaleoOrogen) => 700.0,
            _ => 500.0,
        }
    }

    /// The level the body's water fills ground `e` to: 0 without any.
    fn sea_over(&self, e: &[f64]) -> f64 {
        if self.gel_m > 0.0 { sea_level_for_volume(e, &self.areas, self.gel_m) } else { 0.0 }
    }

    /// Step 4: sea level from the ocean's volume, with shelves planed to sea level (wave
    /// base), iterating shelves ↔ sea level to a fixed point; heights then from sea level.
    pub(crate) fn sea_level(&self, mut e: Vec<f64>, margin: &[Margin]) -> (Vec<f32>, f64) {
        let grid = self.grid;
        let rs = self.p.roughness_scale;
        let cell_km: Vec<f64> = self.areas.iter().map(|&a| a.sqrt() * self.r).collect();
        let interior = e.clone();
        let on_shelf = |c: Cell| if margin[c as usize].is_some() { self.drowned_hill(c) } else { 0.0 };
        let detail: Vec<f64> = grid.cells().map(|c| rs * (60.0 * self.noise.fbm(grid.center(c), DETAIL_FREQ * 2.0, 4) + on_shelf(c))).collect();
        let mut sea = self.sea_over(&e);
        for _ in 0..6 {
            for (i, m) in margin.iter().enumerate() {
                if let Some(m) = *m {
                    e[i] = cell_margin_height(m, cell_km[i], sea, interior[i], detail[i]);
                } else if self.crust[i] == CrustType::Continental && self.edge_raw[i] < COASTAL_PLAIN_REACH_KM {
                    // Sediment shed from the land fills the necked crust behind the shelf
                    // to about the sea's level: a coastal plain.
                    e[i] = interior[i].max(sea + COASTAL_PLAIN_M);
                }
            }
            if self.gel_m <= 0.0 {
                break;
            }
            let next = self.sea_over(&e);
            let done = (next - sea).abs() < 1.0;
            sea = next;
            if done {
                break;
            }
        }
        (e.iter().map(|z| (z - sea) as f32).collect(), sea)
    }
}

/// A margin cell's height: on the slope, from [`EDGE_DEPTH_M`] below the sea at the crust's
/// edge up to the shelf break [`SHELF_BREAK_M`] down; on the shelf, rising to the coast, where
/// the interior's own height takes over.
fn margin_height((d, sw, shelf): (f64, f64, f64), sea: f64, interior: f64, detail: f64) -> f64 {
    if d < sw {
        let t = smoothstep(0.0, sw, d);
        sea - EDGE_DEPTH_M + (EDGE_DEPTH_M - SHELF_BREAK_M) * t + detail
    } else {
        let t = (d - sw) / shelf;
        let shelf_z = sea - SHELF_BREAK_M + (SHELF_BREAK_M + 10.0) * t + detail;
        let w = smoothstep(0.75, 1.0, t);
        shelf_z * (1.0 - w) + interior.max(shelf_z) * w
    }
}

/// Average the margin profile across a cell of width `cell_km` centred at `d`, so coarse
/// cells wider than the slope and shelf are not plunged wholly to the slope's foot.
fn cell_margin_height((d, sw, shelf): (f64, f64, f64), cell_km: f64, sea: f64, interior: f64, detail: f64) -> f64 {
    const SAMPLES: usize = 4;
    let total = sw + shelf;
    let mut sum = 0.0;
    for k in 0..SAMPLES {
        let x = (d + ((k as f64 + 0.5) / SAMPLES as f64 - 0.5) * cell_km).max(0.0);
        sum += if x < total { margin_height((x, sw, shelf), sea, interior, detail) } else { interior };
    }
    sum / SAMPLES as f64
}

/// Continental ground this near its crust's edge, km, past its margin, stands no lower than
/// this, m from the sea: sediment shed from the land fills necked crust to the sea's mean level
/// over its glacial cycles, ~50 m down (the plains the sea's last rise drowned are the shelves).
const COASTAL_PLAIN_REACH_KM: f64 = 540.0;
const COASTAL_PLAIN_M: f64 = -50.0;

/// Frequency of the terrain detail noise, per radian.
const DETAIL_FREQ: f64 = 6.0;

/// A hotspot track's seamounts stand about this far apart, km.
const SEAMOUNT_SPACING_KM: f64 = 150.0;
/// How far a sinking slab drags the interior behind its margin down, m, tapering in over this
/// distance from active belts, km.
const SLAB_SAG_M: f64 = 150.0;
const SLAB_SAG_INSET_KM: f64 = 300.0;
/// Default age for continental crust without a `blocks` partition (cooled platform), Ma.
const DEFAULT_CONTINENTAL_AGE_MA: f64 = 500.0;

/// Hot mantle's lift `d_km` from a rift's axis, m: a swell ~600 m high and ~200 km wide,
/// its axis a graben 700 m below it.
fn rift_lift_m(d_km: f64) -> f64 {
    600.0 * (-(d_km / 200.0).powi(2)).exp() - 700.0 * (-(d_km / 30.0).powi(2)).exp()
}

/// How rough isostatic heights are before erosion, m; and how much rougher thickened crust
/// is, m per km thicker than this.
const SEED_ROUGHNESS_M: f64 = 150.0;
/// Old rock's hills: their height on ground at the sea's level, m, and how much more for each metre
/// it stands; the levels at which that stops growing and at which rivers alone make the relief, m; the widest,
/// km (smaller ones start as high, for rivers wear them more); and by what factor (its logarithm) one country's
/// differ from another's, over what distance, km.
const FABRIC_M: (f64, f64) = (60.0, 0.45);
const FABRIC_TOP_M: (f64, f64) = (1500.0, 3000.0);
const FABRIC_KM: f64 = 260.0;
/// How far under the sea the waves and the mud have planed the ground, m: as far as ice ages draw it down.
const PLANED_M: f64 = 120.0;
/// A shelf's hills are those of ground this high, m, before the sea came in.
const DROWNED_COUNTRY_M: f64 = 250.0;
/// How much of a shelf's hill the waves have planed away, m.
const SWEPT_M: f64 = 40.0;
/// The deepest hollow, of the height its ground stands at, and of the least height reckoned, m.
const HOLLOWS: f64 = 0.8;
const HOLLOWS_LEAST_M: f64 = 90.0;
/// How much longer than wide hills are along a block's grain: in a belt, and in others.
const DRAWN_OUT: (f64, f64) = (3.5, 2.0);
const FABRIC_DIFFERS: f64 = 3.0;
const FABRIC_COUNTRY_KM: f64 = 900.0;
const SQUEEZED_RELIEF_M_PER_KM: f64 = 40.0;
const SQUEEZED_FROM_KM: f64 = 40.0;

/// Continental crust ends where its slope passes this depth below the sea, m: Earth's ground
/// above 2 km down covers 40% of its surface, as its continental crust does, and the slope's
/// foot and the rise beyond lie on the ocean's crust. A slope that ended 3 km down at the
/// crust's edge drowned the first ~100 km of every continent's edge a kilometre too deep.
const EDGE_DEPTH_M: f64 = 2000.0;
/// The shelf break, m below the sea.
const SHELF_BREAK_M: f64 = 130.0;
/// The usual width of a passive margin's shelf beyond its slope, km: with the spread below,
/// the share of sea at each distance inside Earth's 2 km isobath comes out near Earth's
/// (94% in the first 100 km, about half at 150–200, a tenth beyond 400).
const SHELF_KM: f64 = 55.0;
/// How far a shelf's width strays along its margin: it is its usual width times
/// e^(spread × noise), from a few tens of km at capes to several hundred in broad bays
/// (Earth's run from ~10 km to over 1000), capped at `SHELF_MAX_FACTOR` times.
const SHELF_SPREAD: f64 = 7.0;
const SHELF_MAX_FACTOR: f64 = 10.0;
/// A shelf reaches, slope included, at most this share of the way to its landmass's deepest
/// ground (the slope itself, the drop at the crust's edge, always stands).
const SHELF_MAX_CORE_SHARE: f64 = 0.5;

/// Distance to the continent–ocean crust edge, both sides (km), raw and perturbed, and the
/// shelf width's factor along margins.
///
/// Coastlines are fractal: shelves widen into bays and narrow at capes along a margin
/// instead of following the smooth plate boundary, and the continental rise's sediment
/// varies along it. Not at active margins: there the coast runs straight along the trench
/// (Chile, Peru, Sumatra).
fn coast_edges(grid: &dyn Grid, crust: &[CrustType], r: f64, segments: &[Segment], coast_noise: &TerrainNoise) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let coast: Vec<Cell> = grid.cells().filter(|&c| grid.neighbors(c).iter().any(|nb| crust[nb as usize] != crust[c as usize])).collect();
    let edge_raw: Vec<f64> = distance_field(grid, coast, 1.0, |_| true).into_iter().map(|d| d * r).collect();
    let convergent: Vec<Cell> = segments.iter().filter(|s| s.kind == geoforge_products::surface::BoundaryKind::Convergent).flat_map(|s| s.cells.iter().copied()).collect();
    let near_trench = sparse_dist(grid, &convergent, STRAIGHT_COAST_KM / r);
    let (mut edge_km, mut shelf_factor) = (Vec::with_capacity(grid.len()), Vec::with_capacity(grid.len()));
    for c in grid.cells() {
        let pt = grid.center(c);
        // fbm is roughly ±0.3: features at ~800 km scale with detail at ~250 km.
        let n1 = coast_noise.fbm(pt, 8.0, 3);
        let n2 = coast_noise.fbm(pt, 25.0, 4);
        let open = near_trench.get(&c).map_or(1.0, |d| smoothstep(0.5 * STRAIGHT_COAST_KM, STRAIGHT_COAST_KM, d * r));
        edge_km.push((edge_raw[c as usize] + open * 1000.0 * n1 + (0.3 + 0.7 * open) * 300.0 * n2).max(0.0));
        shelf_factor.push((SHELF_SPREAD * open * (0.7 * n1 + 0.3 * n2)).exp().min(SHELF_MAX_FACTOR));
    }
    (edge_raw, edge_km, shelf_factor)
}

/// Each continental cell's landmass (continental crust joined cell to cell): how far inland
/// its deepest ground lies, km; 0 on oceanic crust.
fn landmass_cores(grid: &dyn Grid, crust: &[CrustType], edge_raw: &[f64]) -> Vec<f64> {
    let mut core = vec![0.0; grid.len()];
    let mut seen = vec![false; grid.len()];
    for start in grid.cells().filter(|&c| crust[c as usize] == CrustType::Continental) {
        if seen[start as usize] {
            continue;
        }
        let (mut stack, mut cells) = (vec![start], Vec::new());
        seen[start as usize] = true;
        while let Some(c) = stack.pop() {
            cells.push(c);
            for n in grid.neighbors(c).iter() {
                if crust[n as usize] == CrustType::Continental && !seen[n as usize] {
                    seen[n as usize] = true;
                    stack.push(n);
                }
            }
        }
        let deepest = cells.iter().map(|&c| edge_raw[c as usize]).fold(0.0, f64::max);
        for c in cells {
            core[c as usize] = deepest;
        }
    }
    core
}

/// Distance behind the nearest active margin's upper plate (its arc or orogen), where the
/// sinking slab drags the surface down, km. A range painted with no plate edge has no slab.
fn behind_margins(grid: &dyn Grid, provinces: &Partition<Province>, r: f64) -> Vec<f64> {
    let upper: Vec<Cell> = grid.cells().filter(|&c| provinces.row_at(c).is_some_and(|p| p.boundary.is_some() && matches!(p.kind, G::VolcanicArc | G::CollisionOrogen | G::OrogenicPlateau))).collect();
    if upper.is_empty() { vec![DYNAMIC_FAR_KM; grid.len()] } else { distance_field(grid, upper, 1.05 * DYNAMIC_FAR_KM / r, |_| true).into_iter().map(|d| (d * r).min(DYNAMIC_FAR_KM)).collect() }
}

/// How long ago a continent's lithosphere was last heated or reworked, Ma: its thermotectonic
/// age where one is given, else its block's age.
fn lithosphere_age(block: Option<&Block>, heated: Option<f64>) -> f64 {
    heated.unwrap_or_else(|| block.map_or(DEFAULT_CONTINENTAL_AGE_MA, |r| r.age_ma))
}

/// The age the isostasy reads for a block's lithosphere: a craton's own, while any other
/// block's stops short of the age at which a craton's root begins, since only cratons keep
/// one (terranes, however old, were accreted and reworked). Warmth is gone by then, so it
/// reads the same.
fn rooted_only_on_cratons(block: Option<&Block>, age: f64) -> f64 {
    if block.is_some_and(|b| b.kind == BlockKind::Craton) { age } else { age.min(ISOSTASY_ROOT_AGE_MA.0) }
}

/// Distance behind the nearest arc, across the plate that carries it (the slab's side stays
/// cold), km, out to where its heat ends.
fn behind_arcs(grid: &dyn Grid, provinces: &Partition<Province>, owner: Option<&[u32]>, r: f64) -> Vec<f64> {
    let far = BACK_ARC_HOT_KM.1;
    let plate = |c: Cell| owner.map_or(0, |o| o[c as usize]);
    let mut arcs: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
    for c in grid.cells().filter(|&c| provinces.row_at(c).is_some_and(|p| p.kind == G::VolcanicArc)) {
        arcs.entry(plate(c)).or_default().push(c);
    }
    let mut d = vec![far; grid.len()];
    for (upper, cells) in arcs {
        for (c, v) in distance_field(grid, cells, 1.05 * far / r, |c| plate(c) == upper).into_iter().enumerate() {
            d[c] = d[c].min(v * r);
        }
    }
    d
}

/// Which way a block's rock runs, and how far it is drawn out that way.
struct Grain {
    axis: Vec3,
    drawn: f64,
}

impl Grain {
    /// `p` with distances along the grain shortened, so what is drawn round there comes out long.
    fn along(&self, p: UnitVec3) -> Vec3 {
        p.v() - self.axis * (p.v().dot(self.axis) * (1.0 - 1.0 / self.drawn))
    }
}

/// Each block's grain: along its own length, as its folds and faults were when it was
/// squeezed and stretched into its shape.
fn grains(grid: &dyn Grid, blocks: &Partition<Block>) -> BTreeMap<Key, Grain> {
    blocks
        .cells_by_owner()
        .into_iter()
        .filter_map(|(key, cells)| {
            let middle = cells.iter().fold(Vec3::default(), |a, &c| a + grid.center(c).v()) * (1.0 / cells.len() as f64);
            let off: Vec<Vec3> = cells.iter().map(|&c| grid.center(c).v() - middle).collect();
            // Drawn again and again through the block's spread, any direction turns to its longest.
            let mut axis = Vec3::new(0.61, 0.53, 0.59);
            for _ in 0..24 {
                axis = off.iter().fold(Vec3::default(), |a, &d| a + d * d.dot(axis)).normalized()?.v();
            }
            let drawn = if blocks.table.get(key).is_some_and(|b| b.kind == BlockKind::Belt) { DRAWN_OUT.0 } else { DRAWN_OUT.1 };
            Some((key, Grain { axis, drawn }))
        })
        .collect()
}

/// How fast each cell's plate moves, cm/yr.
fn plate_speeds(grid: &dyn Grid, inputs: &Products, r: f64) -> Vec<f64> {
    match inputs.plates() {
        Some(pl) => grid.cells().map(|c| pl.table.get(Key(u64::from(pl.owner.values[c as usize]))).map_or(0.0, |p| p.velocity_km_per_myr(grid.center(c), r).norm() / 10.0)).collect(),
        None => vec![0.0; grid.len()],
    }
}

/// Distance (km) from the nearest source boundary of each province kind. Measured per kind
/// rather than per province so that where rifts or belts meet at a junction their valleys
/// and crests merge, instead of one branch's flank crossing another's axis.
fn axis_distances(grid: &dyn Grid, provinces: &Partition<Province>, by_owner: &BTreeMap<Key, Vec<Cell>>, segments: &[Segment], r: f64) -> BTreeMap<G, HashMap<Cell, f64>> {
    let mut axes: BTreeMap<G, (Vec<Cell>, f64)> = BTreeMap::new();
    for key in by_owner.keys() {
        let Some(prov) = provinces.table.get(*key) else { continue };
        let Some(seg) = prov.boundary.and_then(|si| segments.get(si)) else { continue };
        let reach_km = match prov.kind {
            G::CollisionOrogen | G::ForelandBasin => prov.width_km * 1.2 + 50.0,
            G::ContinentalRift => 450.0,
            G::MidOceanRidge => 200.0,
            G::OceanTrench => 80.0,
            _ => continue,
        };
        let axis = axes.entry(prov.kind).or_default();
        axis.0.extend_from_slice(&seg.cells);
        axis.1 = axis.1.max(reach_km);
    }
    axes.into_iter().map(|(kind, (cells, reach_km))| (kind, sparse_dist(grid, &cells, reach_km / r))).collect()
}

/// Depth inside each paleo-orogen (distance from the belt's edge) and inside the uplifted
/// ground (distance from the edge of all basement uplifts together, so neighbouring
/// uplifts, such as a graded range's steps, rise as one), km, for a rounded profile.
fn belt_interiors(grid: &dyn Grid, provinces: &Partition<Province>, by_owner: &BTreeMap<Key, Vec<Cell>>, r: f64) -> HashMap<Cell, f64> {
    let mut interior_km: HashMap<Cell, f64> = HashMap::new();
    let mut depth = |cells: &[Cell], width_km: f64| {
        let set: std::collections::HashSet<Cell> = cells.iter().copied().collect();
        let rim: Vec<Cell> = cells.iter().copied().filter(|&c| grid.neighbors(c).iter().any(|n| !set.contains(&n))).collect();
        let d = sparse_dist(grid, &rim, width_km / r);
        for &c in cells {
            interior_km.insert(c, d.get(&c).map_or(width_km, |v| v * r));
        }
    };
    let (mut uplifted, mut uplift_width) = (Vec::new(), 0.0_f64);
    for (key, cells) in by_owner {
        match provinces.table.get(*key) {
            Some(prov) if prov.kind == G::PaleoOrogen => depth(cells, prov.width_km),
            Some(prov) if prov.kind == G::BasementUplift => {
                uplifted.extend_from_slice(cells);
                uplift_width = uplift_width.max(prov.width_km);
            }
            _ => {}
        }
    }
    depth(&uplifted, uplift_width);
    interior_km
}

/// The plumes under a world, with their strengths: the given ones (or, without them, one
/// under every hotspot track) and a plume head under every young flood basalt.
fn plumes(grid: &dyn Grid, inputs: &Products, provinces: &Partition<Province>) -> Vec<(UnitVec3, f64)> {
    let rows = || provinces.table.rows.values();
    let given: Vec<(UnitVec3, f64)> = match inputs.plumes() {
        Some(f) => grid.cells().filter(|&c| f.values[c as usize] > 0.0).map(|c| (grid.center(c), f64::from(f.values[c as usize]))).collect(),
        None => rows().filter(|p| matches!(p.kind, G::ContinentalHotspotTrack | G::OceanicHotspotTrack)).filter_map(|p| p.anchor).map(|a| (a, 1.0)).collect(),
    };
    let heads = rows().filter(|p| p.kind == G::ContinentalFloodBasalt && p.age_ma < PLUME_HEAD_MAX_AGE_MA).filter_map(|p| p.anchor);
    given.into_iter().chain(heads.map(|a| (a, 1.0))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::grid::{AnyGrid, GridSpec};
    use geoforge_core::seed::Seed;
    use geoforge_core::shapes::{Field, Table};
    use geoforge_products::ProductData;

    /// The height of the cell nearest (0°, 0°) inside basement uplifts filling a cap 15° in
    /// radius, cut into provinces by `cut` (each with `uplift`'s row), on a platform.
    fn uplift_height(uplift: &Province, cut: impl Fn(f64) -> u32) -> f64 {
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 180, height: 90 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let centre = UnitVec3::from_lat_lon(0.0, 0.0);
        let crust = vec![CrustType::Continental; grid.len()];
        let owner: Vec<u32> = grid.cells().map(|c| if grid.center(c).angle_to(centre).to_degrees() < 15.0 { cut(grid.center(c).to_lat_lon().lon_deg) } else { 9 }).collect();
        let mut table = Table::new();
        for k in owner.iter().filter(|&&k| k != 9) {
            table.insert(Key(u64::from(*k)), uplift.clone());
        }
        table.insert(Key(9), geoforge_geology::provinces::platform(1e7));
        let provinces = Partition { owner: Field::from_values(grid.spec(), owner), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        let c = grid.cells().min_by(|&a, &b| grid.center(a).angle_to(centre).total_cmp(&grid.center(b).angle_to(centre))).unwrap();
        s.old_belt_height(c, uplift, 0.0)
    }

    /// A shaper over a continent filling a cap 30° in radius, on a platform.
    fn margins_of_a_continent() -> (Vec<Margin>, Vec<f64>, f64) {
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let centre = UnitVec3::from_lat_lon(0.0, 0.0);
        let crust: Vec<CrustType> = grid.cells().map(|c| if grid.center(c).angle_to(centre).to_degrees() < 30.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        (s.margins(), s.edge_raw.clone(), p.slope_width_km)
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-004"))]
    fn bays_are_shallow() {
        // However wide a bay's shelf, continental crust drops below the shelf only on the
        // slope at the crust's edge.
        let (margins, edge, sw) = margins_of_a_continent();
        let mut on_shelf = 0;
        for (i, m) in margins.iter().enumerate() {
            let Some(m) = *m else { continue };
            assert_eq!(m.0, edge[i], "a margin is measured from the true edge");
            let z = margin_height(m, 0.0, 300.0, 0.0);
            if edge[i] >= sw {
                on_shelf += 1;
                assert!(z >= -130.0, "{z} m on the shelf {:.0} km in", edge[i]);
            }
        }
        assert!(on_shelf > 100);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-022"))]
    fn coastal_plains_fill_to_the_sea() {
        // A continent whose crust stands 400 m under the sea everywhere (on a body whose sea
        // level is its datum): past its margin, the ground near its edge is filled to just
        // under the sea, the far interior is not.
        let body = Archetype::Mars.context(Key(1), "Mars");
        let grid: AnyGrid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let centre = UnitVec3::from_lat_lon(0.0, 0.0);
        let crust: Vec<CrustType> = grid.cells().map(|c| if grid.center(c).angle_to(centre).to_degrees() < 30.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e7));
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        let margin = s.margins();
        let e: Vec<f64> = crust.iter().map(|&k| if k == CrustType::Continental { -400.0 } else { -4000.0 }).collect();
        let z = s.sea_level(e, &margin).0;
        let (mut near, mut far) = (Vec::new(), Vec::new());
        for c in grid.cells().filter(|&c| crust[c as usize] == CrustType::Continental && margin[c as usize].is_none()) {
            if s.edge_raw[c as usize] < COASTAL_PLAIN_REACH_KM { near.push(z[c as usize]) } else { far.push(z[c as usize]) }
        }
        let lowest_near = near.iter().copied().fold(f32::INFINITY, f32::min);
        let highest_far = far.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        assert!(!near.is_empty() && !far.is_empty() && (lowest_near - COASTAL_PLAIN_M as f32).abs() < 1.0, "near {lowest_near:.0} m");
        assert!(highest_far < lowest_near - 100.0, "far {highest_far:.0} m, near {lowest_near:.0} m");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-021"))]
    fn the_crust_ends_2_km_down() {
        // The slope runs from 2 km down at the crust's edge, rising all the way, to the shelf
        // break, and the coarse cell on the edge is no deeper than the edge itself.
        let sw = ElevationParams::default().slope_width_km;
        assert!((margin_height((0.0, sw, 55.0), 0.0, 300.0, 0.0) + 2000.0).abs() < 1e-9);
        assert!((margin_height((sw, sw, 55.0), 0.0, 300.0, 0.0) + 130.0).abs() < 1e-9);
        let slope: Vec<f64> = (0..=20).map(|k| margin_height((sw * f64::from(k) / 20.0, sw, 55.0), 0.0, 300.0, 0.0)).collect();
        assert!(slope.windows(2).all(|w| w[1] > w[0]), "{slope:?}");
        let edge_cell = cell_margin_height((0.0, sw, 55.0), 55.0, 0.0, 300.0, 0.0);
        assert!((-2000.0..-1500.0).contains(&edge_cell), "{edge_cell:.0} m on the edge cell");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-016"))]
    fn shelves_leave_a_landmass_its_core() {
        // A microcontinent 4° across, its margins stretched (the widest shelves): wherever its
        // shelf falls, it ends by halfway to the middle, which stays above the sea.
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 720, height: 360 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let centre = UnitVec3::from_lat_lon(-20.0, 47.0);
        let crust: Vec<CrustType> = grid.cells().map(|c| if grid.center(c).angle_to(centre).to_degrees() < 2.0 { CrustType::Continental } else { CrustType::Oceanic }).collect();
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::extended_crust(1e3));
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        let margins = s.margins();
        let deepest = s.edge_raw.iter().zip(&crust).filter(|(_, k)| **k == CrustType::Continental).map(|(d, _)| *d).fold(0.0, f64::max);
        assert!(deepest > 100.0, "deepest {deepest:.0} km");
        for (c, m) in margins.iter().enumerate() {
            if let Some((d, slope, shelf)) = m {
                assert!(*shelf <= (0.5 * deepest - slope).max(0.0) + 1e-9, "cell {c}: {d:.0} km in, slope {slope:.0} + shelf {shelf:.0}, deepest {deepest:.0}");
            }
        }
        let middle = grid.locate(centre) as usize;
        assert!(margins[middle].is_none());
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-005"))]
    fn shelves_vary_along_a_margin() {
        // Along the continent's edge the shelf is narrow at capes and wide in bays.
        let (margins, edge, _) = margins_of_a_continent();
        let mut widths: Vec<f64> = margins.iter().zip(&edge).filter_map(|(m, &d)| m.filter(|_| d < 60.0).map(|m| m.2)).collect();
        widths.sort_by(f64::total_cmp);
        let median = widths[widths.len() / 2];
        let (narrow, wide) = (widths[widths.len() / 10], widths[widths.len() * 9 / 10]);
        assert!((30.0..=120.0).contains(&median), "median shelf {median:.0} km");
        assert!(narrow < 0.5 * median && wide > 2.0 * median, "shelves from {narrow:.0} to {wide:.0} km, median {median:.0}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-003"))]
    fn basement_uplifts_follow_intensity() {
        let height = |intensity: f64| {
            let mut uplift = geoforge_geology::provinces::basement_uplift(5.0, 600.0);
            uplift.elevation_intensity = intensity;
            uplift_height(&uplift, |_| 1)
        };
        let (low, full, high) = (height(0.35), height(BASEMENT_INTENSITY), height(1.05));
        assert!(full > 0.0 && (low - full / 2.0).abs() < 1e-6 && (high - full * 1.5).abs() < 1e-6, "{low} {full} {high}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-009"))]
    fn neighbouring_uplifts_are_one_rise() {
        // Cut in two along the meridian through the middle, the rise does not dip there.
        let uplift = geoforge_geology::provinces::basement_uplift(5.0, 600.0);
        let whole = uplift_height(&uplift, |_| 1);
        let halves = uplift_height(&uplift, |lon| if lon < 0.0 { 1 } else { 2 });
        assert!(whole > 0.0 && (halves - whole).abs() < 1e-6, "{halves} cut, {whole} whole");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-020"))]
    fn only_cratons_keep_roots() {
        // A 2500 Ma craton is rooted; a terrane as old reads as root-free; young ground of
        // either kind reads its own age.
        let craton = Block { kind: BlockKind::Craton, age_ma: 2500.0, strength: 1.0 };
        let terrane = Block { kind: BlockKind::Terrane, age_ma: 2500.0, strength: 0.5 };
        assert_eq!(rooted_only_on_cratons(Some(&craton), 2500.0), 2500.0);
        assert_eq!(rooted_only_on_cratons(Some(&terrane), 2500.0), ISOSTASY_ROOT_AGE_MA.0);
        assert_eq!(rooted_only_on_cratons(Some(&terrane), 300.0), 300.0);
        assert_eq!(rooted_only_on_cratons(None, 500.0), 500.0);
        assert!(isostatic_height_m(40.0, rooted_only_on_cratons(Some(&terrane), 2500.0), 0.0) > isostatic_height_m(40.0, 2500.0, 0.0) + 150.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-017"))]
    fn warmth_follows_the_thermotectonic_age() {
        // A 2000 Ma terrane heated 30 Myr ago stands as warm and rootless as crust that young;
        // without a thermotectonic age it keeps its block's age, and crust in no block the
        // default.
        let old = Block { kind: BlockKind::Terrane, age_ma: 2000.0, strength: 0.5 };
        assert_eq!(lithosphere_age(Some(&old), Some(30.0)), 30.0);
        assert_eq!(lithosphere_age(Some(&old), None), 2000.0);
        assert_eq!(lithosphere_age(None, None), DEFAULT_CONTINENTAL_AGE_MA);
        assert!(isostatic_height_m(45.0, 30.0, 0.0) > isostatic_height_m(45.0, 2000.0, 0.0) + 1000.0, "warm and rootless");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-015"))]
    fn only_the_upper_plate_heats() {
        // An arc along 90°W on plate 1, which runs east of it; plate 2, west of the arc, goes
        // down beneath it: the back-arc distance grows east across plate 1 and plate 2 has none.
        let grid: AnyGrid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ll = |c: Cell| grid.center(c).to_lat_lon();
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::volcanic_arc(5.0, 5000.0));
        table.insert(Key(2), geoforge_geology::provinces::platform(1e8));
        let arc = grid.cells().map(|c| if (-91.0..-89.0).contains(&ll(c).lon_deg) { 1 } else { 2 }).collect();
        let provinces = Partition { owner: Field::from_values(grid.spec(), arc), table };
        let plates: Vec<u32> = grid.cells().map(|c| if ll(c).lon_deg > -91.0 { 1 } else { 2 }).collect();
        let d = behind_arcs(&grid, &provinces, Some(&plates), 6371.0);
        let at = |lon: f64| d[grid.locate(UnitVec3::from_lat_lon(0.0, lon)) as usize];
        assert!(at(-90.5) < 1.0 && at(-87.0) > 200.0 && at(-87.0) < 400.0 && at(-80.0) == BACK_ARC_HOT_KM.1, "{} {} {}", at(-90.5), at(-87.0), at(-80.0));
        assert!(at(-93.0) == BACK_ARC_HOT_KM.1, "{} on the plate going down", at(-93.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-010"))]
    fn the_mantle_lifts_and_sags() {
        // A rift's swell lifts its flanks above its graben, and fades far from its axis.
        assert!(rift_lift_m(0.0) < rift_lift_m(60.0) - 300.0 && rift_lift_m(60.0) > 300.0 && rift_lift_m(800.0).abs() < 1.0);
        // A platform with an arc along 90°W: stable ground just behind the arc sags below
        // the far interior, which no noise roughens.
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let crust = vec![CrustType::Continental; grid.len()];
        let ll = |c: Cell| grid.center(c).to_lat_lon();
        let mut table = Table::new();
        table.insert(Key(1), Province { boundary: Some(0), ..geoforge_geology::provinces::volcanic_arc(5.0, 5000.0) });
        table.insert(Key(2), geoforge_geology::provinces::platform(1e8));
        let owner = grid.cells().map(|c| if (-91.0..-89.0).contains(&ll(c).lon_deg) { 1 } else { 2 }).collect();
        let mut provinces = Partition { owner: Field::from_values(grid.spec(), owner), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        let at = |lon: f64| s.mantle(grid.locate(UnitVec3::from_lat_lon(0.0, lon)));
        assert!(at(-90.0).abs() < 1.0 && at(-88.0) < at(-90.0) && at(-88.0) > at(-85.0), "{} on arc, {} transition, {} behind", at(-90.0), at(-88.0), at(-85.0));
        assert!(at(-85.0) < at(0.0) - 100.0, "{} behind the arc, {} far", at(-85.0), at(0.0));
        let far: Vec<f64> = grid.cells().filter(|&c| ll(c).lon_deg > 0.0 && ll(c).lat_deg.abs() < 45.0).map(|c| s.mantle(c)).collect();
        assert!(far.iter().all(|v| v.abs() < 1.0), "far interior spans {:.0}..{:.0} m", far.iter().copied().fold(f64::INFINITY, f64::min), far.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        // An arc painted by hand has no slab under it.
        provinces.table.insert(Key(1), geoforge_geology::provinces::volcanic_arc(5.0, 5000.0));
        let painted = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        assert!(grid.cells().all(|c| painted.mantle(c).abs() < 1.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-011"))]
    fn plumes_lift_swells() {
        // A platform with `plumes` plumes at (0°, 0°): the ground over them against the
        // ground 4000 km away.
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let crust = vec![CrustType::Continental; grid.len()];
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e8));
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let flat = ElevationParams { basin_swell_m: 0.0, ..ElevationParams::default() };
        let lift = |strength: f32| {
            let mut v = vec![0.0f32; grid.len()];
            v[grid.locate(UnitVec3::from_lat_lon(0.0, 0.0)) as usize] = strength;
            let mut inputs = Products::new();
            inputs.insert(ProductData::Plumes(Field::from_values(grid.spec(), v)));
            let s = Shaper::new(&ctx, &inputs, &crust, &provinces, &flat);
            let at = |lon: f64| s.mantle(grid.locate(UnitVec3::from_lat_lon(0.0, lon)));
            (at(0.5) - at(36.0), at(7.0) - at(36.0))
        };
        // One plume lifts ~(1 − 1/e) of the swell over it, less 800 km off; five merged never
        // pass the full swell.
        let ((one, off), (five, _)) = (lift(1.0), lift(5.0));
        assert!((one - PLUME_SWELL_M * (1.0 - (-1.0f64).exp())).abs() < 30.0 && off < 0.6 * one, "{one:.0} over, {off:.0} off");
        assert!(five > one && five <= PLUME_SWELL_M, "{five:.0}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-012"))]
    fn upwellings_lift_superswells() {
        // A platform over an upwelling at (0°, 0°): the full superswell over it, 1/e of it
        // 20° off, none 60° off.
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let crust = vec![CrustType::Continental; grid.len()];
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::platform(1e8));
        let provinces = Partition { owner: Field::from_values(grid.spec(), vec![1; grid.len()]), table };
        let mut v = vec![0.0f32; grid.len()];
        v[grid.locate(UnitVec3::from_lat_lon(0.0, 0.0)) as usize] = 1.0;
        let mut inputs = Products::new();
        inputs.insert(ProductData::Upwellings(Field::from_values(grid.spec(), v)));
        let flat = ElevationParams { basin_swell_m: 0.0, ..ElevationParams::default() };
        let s = Shaper::new(&ctx, &inputs, &crust, &provinces, &flat);
        let at = |lon: f64| s.mantle(grid.locate(UnitVec3::from_lat_lon(0.0, lon)));
        let (over, off) = (at(0.5) - at(60.0), at(20.0) - at(60.0));
        assert!((over - SUPERSWELL_M).abs() < 10.0 && (off - SUPERSWELL_M / std::f64::consts::E).abs() < 15.0, "{over:.0} over, {off:.0} 20° off");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-023"))]
    fn oceanic_arcs_and_hotspots_build_volcanic_peaks() {
        // Under isostasy (crust thickness given), an oceanic volcanic arc builds emergent
        // volcanic peaks well above its submarine ridge, and an oceanic hotspot track adds
        // ridged seamount relief on top of its smooth base height.
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid: AnyGrid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let crust = vec![CrustType::Oceanic; grid.len()];
        let ll = |c: Cell| grid.center(c).to_lat_lon();
        let mut table = Table::new();
        let mut arc = geoforge_geology::provinces::volcanic_arc(7.0, 5000.0);
        arc.intensity = 1.0;
        let hotspot = Province {
            kind: G::OceanicHotspotTrack,
            elevation_intensity: 0.7,
            roughness: 0.5,
            width_km: 200.0,
            intensity: 0.8,
            convergence_rate_cm_yr: 0.0,
            boundary: None,
            age_ma: 0.0,
            anchor: Some(UnitVec3::from_lat_lon(0.0, 60.0)),
        };
        table.insert(Key(1), arc);
        table.insert(Key(2), hotspot);
        table.insert(Key(3), geoforge_geology::provinces::abyssal_plain(1e8));
        let owner: Vec<u32> = grid
            .cells()
            .map(|c| {
                let l = ll(c);
                if l.lat_deg.abs() < 20.0 && (-5.0..5.0).contains(&l.lon_deg) {
                    1
                } else if l.lat_deg.abs() < 4.0 && (55.0..75.0).contains(&l.lon_deg) {
                    2
                } else {
                    3
                }
            })
            .collect();
        let provinces = Partition { owner: Field::from_values(grid.spec(), owner.clone()), table };
        let p = ElevationParams::default();
        let s = Shaper::new(&ctx, &Products::new(), &crust, &provinces, &p);
        let thick = vec![7.0_f32; grid.len()];
        let past = crate::Past { heated: None, beta: None, plume_heat: None };
        let (iso, _) = s.isostatic(&thick, None, &past);
        let base = s.base();
        let arc_max_diff = grid.cells().filter(|&c| owner[c as usize] == 1).map(|c| iso[c as usize] - base[c as usize]).fold(0.0_f64, f64::max);
        let arc_max_iso = grid.cells().filter(|&c| owner[c as usize] == 1).map(|c| iso[c as usize]).fold(f64::NEG_INFINITY, f64::max);
        let hs_max_diff = grid.cells().filter(|&c| owner[c as usize] == 2).map(|c| (iso[c as usize] - base[c as usize]).abs()).fold(0.0_f64, f64::max);
        assert!(arc_max_diff > 1000.0 && arc_max_iso > 500.0, "arc peaks +{arc_max_diff:.0} m, max {arc_max_iso:.0} m");
        assert!(hs_max_diff > 250.0, "hotspot seamount relief {hs_max_diff:.0} m");
    }
}
