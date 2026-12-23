//! Erosion layer: rivers cut valleys into the rough heightmap, and the result is the final
//! `elevation`.
//!
//! It runs after the climate, so rivers cut where the rain actually runs off: deep valleys
//! on wet windward ranges, little in the deserts. Without rain data (a rough heightmap with
//! no climate behind it) water is spread evenly, and a world with no liquid water keeps its
//! rough heightmap unchanged.
//!
//! Stream-power incision, `dh/dt = −K·A^m·S^n` with n = 1, solved with Braun & Willett's
//! (2013) implicit scheme: each step routes water down the steepest descent of the
//! depression-filled surface, accumulates drainage area, and lowers every cell toward its
//! receiver in one downstream-first pass. The scheme is stable for any step length, so a few
//! long steps are enough. Big rivers incise while ridges (small drainage
//! area) barely change, which carves dendritic valleys, breaches shallow basins and lets
//! drainage networks merge as they do on real land. Eroded rock rebounds isostatically, all
//! of it, spread over the plate's flexural reach (in active belts, over their own
//! neighbours, as their tectonics keep them up), so valleys deepen while peaks rise and a
//! region's mean height stands: the crust its heights stand on is today's, already thinned by
//! the erosion that cut today's valleys, so cutting them again must not lower it twice.
//!
//! Erodibility `K` scales with lithology (soft sediment wears fastest, cratonic basement and
//! granite slowest). Sea cells are base level and do not change.

use crate::relief::{ReliefParams, Warmth, relief};
use crate::{Budget, HydrologyParams, NONE, drain_to};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::{Field, Partition};
use geoforge_products::surface::{GeologicProvince as G, Province};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use geoforge_surface_common::blur::Blur;
use geoforge_surface_common::easing::smoothstep;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ErosionParams {
    /// Erodibility of the softest rock, 1/yr (for m = 0.5). 0 disables erosion.
    pub k: f64,
    /// Drainage-area exponent m (n = 1).
    pub m: f64,
    /// Total erosion time, Myr.
    pub duration_myr: f64,
    /// Implicit steps (routing is recomputed each step).
    pub steps: usize,
    /// Hillslope diffusion per step (fraction toward the neighbour mean, land only).
    pub hillslope: f64,
    /// Runoff at which a cell counts as much as its area, mm/yr (about Earth's land mean).
    pub reference_runoff_mm: f64,
    /// How strongly a cell's runoff scales its share of drainage area: weight =
    /// (runoff / reference)^exponent. Below 1 because erosion depends only weakly on mean
    /// runoff: deserts erode in rare floods, and wet slopes are held by forest.
    pub runoff_exponent: f64,
    /// Fu's Budyko parameter for runoff from rain and potential evaporation (as hydrology).
    pub budyko_w: f64,
    /// What rivers carry settles on the way: each land cell keeps this times its share of the
    /// drainage area of the sediment passing through (Yuan et al. 2019's G), a closed hollow
    /// all it can hold up to its spill level. 0 carries it all to the sea.
    pub deposition: f64,
    /// Extra sediment fill of closed land depressions after erosion, m (rifts excepted).
    /// Erosion already breaches sills where rivers are big, so the default is 0.
    pub sediment_fill_m: f64,
    /// Eroded load rebounds isostatically: this share of the rock rivers remove comes back
    /// as uplift, spread over the lithosphere's flexural reach (km), so cutting valleys
    /// keeps a region's mean and lifts its peaks. All of it: the crust thickness the heights
    /// stand on is today's (as CRUST1.0's is), already thinned by the erosion that cut
    /// today's valleys. Airy's ρc/ρm, four-fifths, would lower the land twice (on Earth's
    /// plates it took land at 0.5–2 km down by 270–430 m on average).
    pub rebound: f64,
    pub rebound_km: f64,
    /// The tallest a peak stands at Earth's gravity, m (scaled by `relief::relief_scale`);
    /// 0 for no limit. Ranges rising while they erode would otherwise stand 10–11.5 km high:
    /// Earth's tallest is 8.85 km, Venus's 10.8 km at 0.9 g.
    pub peak_limit_m: f64,
    /// The relief map's.
    pub relief: ReliefParams,
}

impl Default for ErosionParams {
    fn default() -> Self {
        Self {
            k: 3e-6,
            m: 0.5,
            duration_myr: 3.0,
            steps: 16,
            hillslope: 0.02,
            reference_runoff_mm: 300.0,
            runoff_exponent: 0.5,
            budyko_w: 3.0,
            deposition: 1.0,
            sediment_fill_m: 0.0,
            peak_limit_m: 9000.0,
            rebound: 1.0,
            rebound_km: 150.0,
            relief: ReliefParams::default(),
        }
    }
}

/// Heights above three-quarters of `limit` bend over toward `limit`, which none passes: a
/// range's summits are held by the strength of its rock (and the glaciers that cut them), not
/// by how fast it rises.
#[must_use]
pub fn hold_peak(h: f64, limit: f64) -> f64 {
    let knee = 0.75 * limit;
    if limit <= 0.0 || h <= knee {
        return h;
    }
    knee + (limit - knee) * ((h - knee) / (limit - knee)).tanh()
}

/// What erosion works on, per cell.
#[derive(Clone, Copy)]
pub(crate) struct Terrain<'a> {
    /// Scales `k` per cell (1 = softest).
    pub erodibility: &'a [f64],
    /// How actively each cell is being thickened, 0 to 1: an active belt's tectonics
    /// replace all the rock its rivers remove, so it keeps its mean height as they cut it.
    pub active: &'a [f64],
    /// Weights each cell's share of drainage area (1 = the reference runoff; `None` = even rain).
    pub water: Option<&'a [f64]>,
    /// Breaks ties on flats (see `hydrology::flat_jitter`).
    pub jitter: &'a [f32],
    /// What decides which hollows keep their water, with the temperature, °C (`None`: every
    /// one spills).
    pub budget: Option<(&'a Budget, &'a [f32])>,
}

/// Erode `h` (m above sea level; cells below 0 are sea) in place.
pub(crate) fn erode(grid: &dyn Grid, h: &mut [f32], t: &Terrain<'_>, radius_km: f64, p: &ErosionParams) {
    let Terrain { erodibility, active, water, jitter, budget } = *t;
    if p.k <= 0.0 || p.steps == 0 || p.duration_myr <= 0.0 {
        return;
    }
    let n = grid.len();
    let r_m = radius_km * 1000.0;
    let cell_m2: Vec<f64> = (0..n as Cell).map(|c| grid.area_sr(c) * r_m * r_m).collect();
    let area_m2: Vec<f64> = (0..n).map(|c| cell_m2[c] * water.map_or(1.0, |w| w[c])).collect();
    let dt = p.duration_myr * 1e6 / p.steps as f64;
    let mut receiver = vec![NONE; n];
    let mut dist = vec![1.0f64; n];
    let blurs = (p.rebound > 0.0).then(|| (Blur::new(grid, p.rebound_km, radius_km), Blur::new(grid, SOURCE_KM, radius_km)));
    let mut floors: Vec<Cell> = Vec::new();
    for step in 0..p.steps {
        // Route on the depression-filled surface, so water crosses the hollows it fills and
        // cuts their rims; those whose lakes dry first keep theirs. Which they are is looked
        // at again as the ground changes.
        if let Some((b, temp)) = budget.filter(|_| step.is_multiple_of(BASIN_STEPS)) {
            floors = b.settle(grid, h, jitter, Some(temp), &HydrologyParams::default()).floors;
        }
        let sea: Vec<bool> = h.iter().map(|&z| z < 0.0).collect();
        let d = drain_to(grid, h, Some(jitter), &|c| sea[c as usize], &floors);
        let rims = if floors.is_empty() { None } else { Some(drain_to(grid, h, Some(jitter), &|c| sea[c as usize], &[]).filled) };
        for c in 0..n {
            receiver[c] = NONE;
            if h[c] < 0.0 {
                continue;
            }
            let pc = grid.center(c as Cell);
            let mut best = 0.0;
            for nb in grid.neighbors(c as Cell).iter() {
                let dd = pc.angle_to(grid.center(nb)) * r_m;
                let s = (d.filled[c] - d.filled[nb as usize]) / dd;
                if s > best {
                    best = s;
                    receiver[c] = nb;
                    dist[c] = dd;
                }
            }
            if receiver[c] == NONE {
                receiver[c] = d.parent[c];
                if receiver[c] != NONE {
                    dist[c] = pc.angle_to(grid.center(receiver[c])) * r_m;
                }
            }
        }
        // Drainage area, upstream first (reverse of the flood order, which is by filled level).
        let mut acc = area_m2.clone();
        for &c in d.order.iter().rev() {
            let r = receiver[c as usize];
            if r != NONE {
                acc[r as usize] += acc[c as usize];
            }
        }
        // Implicit incision, downstream first.
        let before = h.to_vec();
        for &c in &d.order {
            let ci = c as usize;
            let r = receiver[ci];
            if r == NONE || h[ci] < 0.0 {
                continue;
            }
            let hr = f64::from(h[r as usize]);
            let hi = f64::from(h[ci]);
            if hi <= hr {
                continue; // in a depression: left for sediment fill
            }
            let f = p.k * erodibility[ci] * acc[ci].powf(p.m) * dt / dist[ci];
            h[ci] = ((hi + f * hr) / (1.0 + f)).max(0.0) as f32;
        }
        if p.deposition > 0.0 {
            deposit(h, &before, (&d, rims.as_deref().unwrap_or(&d.filled)), (&receiver, &dist), (&acc, &area_m2, &cell_m2), p.deposition);
        }
        if let Some((reach, source)) = &blurs {
            rebound(grid, h, &before, active, (reach, source), p.rebound);
        }
        // Hillslope diffusion (land only), so valley sides are slopes rather than steps.
        if p.hillslope > 0.0 {
            let prev = h.to_vec();
            for c in 0..n {
                if prev[c] <= 0.0 {
                    continue;
                }
                let nbs = grid.neighbors(c as Cell);
                let (mut s, mut k) = (0.0f64, 0.0f64);
                for nb in nbs.iter() {
                    s += f64::from(prev[nb as usize].max(0.0));
                    k += 1.0;
                }
                if k > 0.0 {
                    let v = f64::from(prev[c]) + p.hillslope * (s / k - f64::from(prev[c]));
                    h[c] = v.max(0.0) as f32;
                }
            }
        }
    }
}

/// Carry the rock removed since `before` downstream, upstream first (`down`: each cell's
/// receiver and the distance to it, m): each land cell on a gentle slope keeps `g` times its
/// share of the drainage area of what passes (`areas`: drainage and own area, alike weighted
/// by runoff, and the cell's own area), all of it where no water runs, and a closed hollow all
/// it can hold up to its spill level; steep channels pass it on, and what reaches the sea
/// leaves the land.
fn deposit(h: &mut [f32], before: &[f32], (d, rims): (&crate::Drainage, &[f64]), down: (&[u32], &[f64]), areas: (&[f64], &[f64], &[f64]), g: f64) {
    let ((receiver, dist), (acc, wet, cell)) = (down, areas);
    let mut flux = vec![0.0f64; h.len()];
    for &c in d.order.iter().rev() {
        let ci = c as usize;
        if h[ci] < 0.0 {
            continue;
        }
        let a = cell[ci];
        let passing = flux[ci];
        // A hollow on the surface the water was routed over, not a channel just cut.
        let room = (rims[ci] - f64::from(before[ci])).max(0.0) * a;
        let slope = if receiver[ci] == NONE { 0.0 } else { (f64::from(h[ci]) - f64::from(h[receiver[ci] as usize])).max(0.0) / dist[ci] };
        let gentle = 1.0 - smoothstep(DEPOSIT_SLOPES.0, DEPOSIT_SLOPES.1, slope);
        let share = gentle * if acc[ci] > 0.0 { (g * wet[ci] / acc[ci]).min(1.0) } else { 1.0 };
        let keep = if room > 0.0 { passing.min(room) } else { passing * share };
        let eroded = f64::from(before[ci] - h[ci]).max(0.0) * a;
        // A closed basin sinks as it fills: its floor is today's already, as the crust is.
        let closed = room > 0.0 && d.filled[ci] - f64::from(before[ci]) <= 0.0;
        if !closed {
            h[ci] += (keep / a) as f32;
        }
        if receiver[ci] != NONE {
            flux[receiver[ci] as usize] += passing - keep + eroded;
        }
    }
}

/// Which basins are closed is settled every this many steps.
const BASIN_STEPS: usize = 4;

/// Rivers drop their load on slopes gentler than the first (plains, 2 m per km) and carry
/// it all down slopes steeper than the second.
const DEPOSIT_SLOPES: (f64, f64) = (0.002, 0.01);

/// Sediment sinks under its own weight by this share of what is laid down: Airy's
/// ρ_sediment / ρ_mantle (2.3 / 3.3); the plate under a plain gives way as it fills.
const SEDIMENT_SINK: f64 = 2.3 / 3.3;

/// How near rock must have been lost (or laid down) to a cell for the plate under it to
/// answer, km: the plate rises under the range that wore down, not under the plain beside it.
const SOURCE_KM: f64 = 50.0;

/// Lift land by `share` of the rock removed since `before` and sink it by [`SEDIMENT_SINK`]
/// of what was laid down, each spread over [`ErosionParams::rebound_km`] (`blurs.0`) among the
/// land cells round about by how much was lost or laid within [`SOURCE_KM`] of each
/// (`blurs.1`), all of it whatever the coasts and the sea's level take; active belts rise by
/// all they lose, on average over their active neighbours, and so unload nothing.
fn rebound(grid: &dyn Grid, h: &mut [f32], before: &[f32], active: &[f64], blurs: (&Blur<'_>, &Blur<'_>), share: f64) {
    let (reach, source) = blurs;
    // What each land cell lost (deposits negative).
    let local: Vec<f64> = before.iter().zip(h.iter()).map(|(&b, &a)| if b >= 0.0 { f64::from(b - a) } else { 0.0 }).collect();
    // The plate answers wherever it is not being rebuilt by its own tectonics, under the sea
    // beside a coastal range too (lifting a shelf this layer leaves as it is).
    let takes: Vec<f64> = active.iter().map(|a| 1.0 - a).collect();
    // Each cell's `x` shared among the cells round it in proportion to how much of `x` lies
    // near each.
    let spread = |x: &[f64]| -> Vec<f64> {
        let near: Vec<f64> = source.apply(x).iter().zip(&takes).map(|(v, t)| v * t).collect();
        let room = reach.apply(&near);
        let per: Vec<f64> = x.iter().zip(&room).map(|(x, r)| if *r > 0.0 { x / r } else { 0.0 }).collect();
        reach.apply(&per).iter().zip(&near).map(|(p, n)| p * n).collect()
    };
    let unload: Vec<f64> = local.iter().zip(active).map(|(l, a)| l.max(0.0) * (1.0 - a)).collect();
    let laid: Vec<f64> = local.iter().zip(active).map(|(l, a)| (-l).max(0.0) * (1.0 - a)).collect();
    let (up, down) = (spread(&unload), spread(&laid));
    // Active belts rise as fast as they wear down on average over their own neighbours.
    let near = |c: usize| {
        let (sum, weight) = grid.neighbors(c as Cell).iter().fold((local[c], 1.0), |(s, w), nb| (s + active[nb as usize] * local[nb as usize], w + active[nb as usize]));
        sum / weight
    };
    let rebuild: Vec<f64> = (0..h.len()).map(|c| if h[c] >= 0.0 && active[c] > 0.0 { active[c] * near(c) } else { 0.0 }).collect();
    // The spreading loses a little on the way: the plate gives back all of it.
    let volume = |f: &[f64]| f.iter().enumerate().map(|(c, v)| v * grid.area_sr(c as Cell)).sum::<f64>();
    let whole = |want: f64, got: f64| if got > 0.0 && want > 0.0 { want / got } else { 1.0 };
    let lift = whole(share * volume(&unload), volume(&up));
    let sink = whole(SEDIMENT_SINK * volume(&laid), volume(&down));
    let active_loss: Vec<f64> = local.iter().zip(active).map(|(l, a)| l * a).collect();
    let rebuilt = whole(volume(&active_loss), volume(&rebuild));
    for (c, z) in h.iter_mut().enumerate() {
        if *z >= 0.0 && before[c] >= 0.0 {
            *z = (f64::from(*z) + up[c] * lift - down[c] * sink + rebuild[c] * rebuilt).max(0.0) as f32;
        }
    }
}

pub struct Erosion;

impl Generator for Erosion {
    type Params = ErosionParams;
    const NAME: &'static str = "erosion";
    const VERSION: u32 = 12;
    const LAYER: LayerId = LayerId::Erosion;

    fn needs() -> &'static [ProductId] {
        &[ProductId::RoughElevation]
    }
    fn wants() -> &'static [ProductId] {
        &[ProductId::Precipitation, ProductId::Temperature, ProductId::TemperatureRange, ProductId::Lithology, ProductId::Provinces]
    }
    fn edit_order() -> &'static [ProductId] {
        &[ProductId::Elevation]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        // Ice shells too: without surface water the heightmap passes through unchanged.
        geoforge_surface_common::preconditions::solid_surface(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &ErosionParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.elevation().is_none() {
            out.insert(ProductData::Elevation(eroded(ctx, inputs, p)?));
        }
        if inputs.relief().is_none()
            && let Some(heights) = inputs.elevation().or(out.elevation())
        {
            let wet = ctx.body.interior.has_surface_liquid_water();
            let year = inputs.temperature().zip(inputs.temperature_range()).filter(|_| wet);
            let warmth = year.map(|(mean, range)| |i: usize| Warmth { mean: f64::from(mean.values[i]), warmest: f64::from(mean.values[i] + 0.5 * range.values[i]) });
            let map = relief(ctx.grid, ctx.radius_km(), &heights.values, wet, warmth.as_ref().map(|w| w as _), &p.relief);
            out.insert(ProductData::Relief(Field::from_values(heights.grid, map)));
        }
        Ok(out)
    }
}

/// The rough heightmap with its valleys cut.
fn eroded(ctx: &RunContext<'_>, inputs: &Products, p: &ErosionParams) -> Result<Field<f32>, Error> {
    let rough = inputs.rough_elevation().ok_or(Error::MissingInput(ProductId::RoughElevation))?;
    let mut field = rough.values.clone();
    if ctx.body.interior.has_surface_liquid_water() && p.k > 0.0 {
        let grid = ctx.grid;
        let n = grid.len();
        let mut erodibility = inputs.lithology().map_or_else(|| vec![0.6; n], geoforge_lithology::erodibility);
        let mut active = vec![0.0; n];
        let mut dry = vec![false; n];
        if let Some(provinces) = inputs.provinces() {
            let interior = geoforge_elevation::plateau_interior_km(grid, provinces, ctx.radius_km());
            for (i, (k, a)) in erodibility.iter_mut().zip(active.iter_mut()).enumerate() {
                let c = i as Cell;
                let kind = provinces.row_at(c).map(|pr| pr.kind);
                // Plateau interiors sit in their front range's rain shadow and drain into
                // their own basins: no river crosses Tibet's interior to the sea.
                let deep = interior.get(&c).is_some_and(|&d| d >= geoforge_elevation::PLATEAU_INTERIOR_KM);
                if kind == Some(G::OrogenicPlateau) && deep {
                    *k = 0.0;
                    dry[i] = true;
                }
                // Active belts keep rising while they erode, a plateau's rim among them
                // (the Kunlun stands sheer above the Tarim), and arcs, whose magma
                // rebuilds what wears away.
                let belt = match kind {
                    Some(G::CollisionOrogen | G::VolcanicArc) => 1.0,
                    Some(G::OrogenicPlateau) if !deep => 1.0,
                    Some(G::ContinentalRift | G::ContinentalHotspotTrack) => 0.4,
                    _ => 0.0,
                };
                *a = belt;
            }
        }
        // The climate's water: what it runs off, as a weight on drainage area.
        let budget = inputs.precipitation().zip(inputs.temperature()).map(|(rain, temp)| {
            let rain: Vec<f64> = rain.values.iter().map(|&r| f64::from(r)).collect();
            let pet: Vec<f64> = temp.values.iter().map(|&t| geoforge_climate::pet_mm(f64::from(t))).collect();
            (Budget::new(grid, ctx.radius_km(), (&rain, &pet), &HydrologyParams { budyko_w: p.budyko_w, ..Default::default() }), &temp.values[..])
        });
        let water: Option<Vec<f64>> = budget.as_ref().map(|(b, _)| b.runoff.iter().map(|r| (r / p.reference_runoff_mm).powf(p.runoff_exponent).min(10.0)).collect());
        // Their water stays in their basins, so no river gathers a whole plateau and
        // cuts its rim through.
        let water = if dry.contains(&true) {
            let mut w = water.unwrap_or_else(|| vec![1.0; n]);
            w.iter_mut().zip(&dry).filter(|(_, d)| **d).for_each(|(w, _)| *w = 0.0);
            Some(w)
        } else {
            water
        };
        let jitter = crate::flat_jitter(grid, ctx.seed(ProductId::Elevation).value() ^ 0xE205);
        erode(grid, &mut field, &Terrain { erodibility: &erodibility, active: &active, water: water.as_deref(), jitter: &jitter, budget: budget.as_ref().map(|(b, t)| (b, *t)) }, ctx.radius_km(), p);
        let limit = p.peak_limit_m * geoforge_surface_common::relief::relief_scale(ctx.body);
        for h in &mut field {
            *h = hold_peak(f64::from(*h), limit) as f32;
        }
        if p.sediment_fill_m > 0.0 {
            sediment_fill(grid, &mut field, inputs.provinces(), p.sediment_fill_m);
        }
    }
    Ok(Field::from_values(rough.grid, field))
}

/// Closed land basins fill up (or their sills are cut) by up to `fill` m, except in active
/// rifts.
fn sediment_fill(grid: &dyn Grid, field: &mut [f32], provinces: Option<&Partition<Province>>, fill: f64) {
    let d = crate::drainage(grid, field);
    for (i, h) in field.iter_mut().enumerate() {
        if *h < 0.0 {
            continue;
        }
        let depth = d.filled[i] - f64::from(*h);
        if depth <= 0.0 {
            continue;
        }
        let rift = provinces.and_then(|pv| pv.row_at(i as Cell)).is_some_and(|pr| pr.kind == G::ContinentalRift);
        if !rift {
            *h = (f64::from(*h) + depth.min(fill)) as f32;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::EquirectGrid;

    /// Peaks under three-quarters of the limit stand as they are; taller ones bend toward the
    /// limit, keep their order and never pass it; no limit leaves them alone.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-005"))]
    fn peaks_are_held() {
        assert_eq!(hold_peak(6000.0, 9000.0), 6000.0);
        assert_eq!(hold_peak(12_000.0, 0.0), 12_000.0);
        let held: Vec<f64> = [6750.0, 8000.0, 9500.0, 11_500.0, 20_000.0].iter().map(|&h| hold_peak(h, 9000.0)).collect();
        assert!(held.windows(2).all(|w| w[0] < w[1]) && held.iter().all(|&h| h < 9000.0), "{held:?}");
        assert!((8500.0..9000.0).contains(&hold_peak(9500.0, 9000.0)));
    }

    /// A tilted plateau draining to a sea strip: erosion cuts valleys but never below sea
    /// level, never raises land, and leaves the sea alone.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-002"))]
    fn incision_is_bounded() {
        let g = EquirectGrid::new(128, 64).unwrap();
        let n = g.len();
        let mut h: Vec<f32> = (0..n as u32)
            .map(|c| {
                let (x, y) = g.xy(c);
                if x < 8 { -500.0 } else { 3000.0 * (f64::from(x) / 128.0) as f32 + 50.0 * ((x * 7 + y * 13) % 5) as f32 }
            })
            .collect();
        let before = h.clone();
        let jitter = vec![0.5f32; n];
        erode(
            &g,
            &mut h,
            &Terrain { erodibility: &vec![1.0; n], active: &vec![0.0; n], water: None, jitter: &jitter, budget: None },
            6371.0,
            &ErosionParams { hillslope: 0.0, rebound: 0.0, ..ErosionParams::default() },
        );
        let mut lowered = 0;
        for c in 0..n {
            if before[c] < 0.0 {
                assert_eq!(h[c], before[c]);
            } else {
                assert!(h[c] >= 0.0);
                assert!(h[c] <= before[c] + 1e-3, "raised at {c}");
                if h[c] < before[c] - 10.0 {
                    lowered += 1;
                }
            }
        }
        assert!(lowered > n / 20, "erosion should lower a good share of land: {lowered}");
    }

    /// A desert basin among hills keeps its rim and its floor as the hills wear down; the same
    /// ground under rain is cut through and drained.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-013"))]
    fn closed_basins_last() {
        let g = EquirectGrid::new(128, 64).unwrap();
        let n = g.len();
        let bowl = |c: u32| {
            let (x, y) = g.xy(c);
            let d = (f64::from(x) - 64.0).hypot(f64::from(y) - 32.0) as f32;
            if d > 26.0 { -2000.0 } else { 200.0 + 900.0 * (-((d - 14.0) / 5.0).powi(2)).exp() + 3.0 * ((x * 7 + y * 13) % 5) as f32 }
        };
        let before: Vec<f32> = (0..n as u32).map(bowl).collect();
        let jitter = vec![0.5f32; n];
        let middle = g.cell(64, 32) as usize;
        let hollow_after = |rain: f64| {
            let budget = Budget::new(&g, 6371.0, (&vec![rain; n], &vec![1500.0; n]), &HydrologyParams::default());
            let (warm, mut h) = (vec![20.0f32; n], before.clone());
            let water: Vec<f64> = budget.runoff.iter().map(|r| (r / 300.0).sqrt()).collect();
            erode(
                &g,
                &mut h,
                &Terrain { erodibility: &vec![1.0; n], active: &vec![0.0; n], water: Some(&water), jitter: &jitter, budget: Some((&budget, &warm)) },
                6371.0,
                &ErosionParams { duration_myr: 12.0, ..ErosionParams::default() },
            );
            crate::drainage(&g, &h).filled[middle] - f64::from(h[middle])
        };
        let first = crate::drainage(&g, &before).filled[middle] - f64::from(before[middle]);
        let (dry, wet) = (hollow_after(200.0), hollow_after(2500.0));
        assert!(dry > 0.75 * first && wet < 0.5 * first, "the hollow's depth {first} m: {dry} dry, {wet} wet");
    }

    /// A plateau 4.5 km high and 20° across, its rim dropping to a lowland that runs to the
    /// sea: eroded as a plateau, its rim stands higher than when eroded as bare ground, where
    /// rivers gathering the whole top cut it down.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-003"))]
    fn plateau_rims_stand() {
        use geoforge_body::Archetype;
        use geoforge_core::geom::UnitVec3;
        use geoforge_core::grid::{Grid, GridSpec};
        use geoforge_core::key::Key;
        use geoforge_core::seed::Seed;
        use geoforge_core::shapes::{Field, Partition, Table};
        use geoforge_products::{Generator, ProductData, Products, RunContext};
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let off = |c: u32| grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees();
        let rough: Vec<f32> = grid
            .cells()
            .map(|c| {
                if off(c) < 10.0 {
                    4500.0
                } else if off(c) < 40.0 {
                    300.0
                } else {
                    -3000.0
                }
            })
            .collect();
        let owner: Vec<u32> = grid.cells().map(|c| if off(c) < 10.0 { 1 } else { 2 }).collect();
        let mut table = Table::new();
        table.insert(Key(1), geoforge_geology::provinces::orogenic_plateau(4.5, 0.0));
        table.insert(Key(2), geoforge_geology::provinces::platform(1e7));
        let rim: Vec<usize> = grid.cells().filter(|&c| (9.0..10.0).contains(&off(c))).map(|c| c as usize).collect();
        let eroded = |provinces: bool| {
            let mut inputs = Products::new();
            inputs.insert(ProductData::RoughElevation(Field::from_values(grid.spec(), rough.clone())));
            if provinces {
                inputs.insert(ProductData::Provinces(Partition { owner: Field::from_values(grid.spec(), owner.clone()), table: table.clone() }));
            }
            let out = Erosion::run(&ctx, &inputs, &ErosionParams { duration_myr: 1.0, steps: 8, ..ErosionParams::default() }).unwrap();
            let h = &out.elevation().unwrap().values;
            rim.iter().map(|&c| f64::from(h[c])).sum::<f64>() / rim.len() as f64
        };
        let (plateau, bare) = (eroded(true), eroded(false));
        assert!(plateau > bare + 150.0, "rim stands at {plateau:.0} m as a plateau, {bare:.0} m as bare ground");
    }

    /// The tilted plateau of `incision_is_bounded`, eroded with and without rebound: with it
    /// the land's mean falls less and its peaks stand higher, as cutting valleys unloads the
    /// plate; with all of it, as by default, the mean stands.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-004"))]
    fn eroded_rock_rebounds() {
        let g = EquirectGrid::new(128, 64).unwrap();
        let n = g.len();
        let start: Vec<f32> = (0..n as u32)
            .map(|c| {
                let (x, y) = g.xy(c);
                if x < 8 { -500.0 } else { 3000.0 * (f64::from(x) / 128.0) as f32 + 50.0 * ((x * 7 + y * 13) % 5) as f32 }
            })
            .collect();
        let jitter = vec![0.5f32; n];
        let eroded = |rebound: f64, active: f64| {
            let mut h = start.clone();
            erode(
                &g,
                &mut h,
                &Terrain { erodibility: &vec![1.0; n], active: &vec![active; n], water: None, jitter: &jitter, budget: None },
                6371.0,
                &ErosionParams { rebound, ..ErosionParams::default() },
            );
            let land: Vec<f64> = h.iter().filter(|&&z| z > 0.0).map(|&z| f64::from(z)).collect();
            (land.iter().sum::<f64>() / land.len() as f64, land.iter().copied().fold(0.0, f64::max))
        };
        let ((mean0, top0), (mean1, top1)) = (eroded(0.0, 0.0), eroded(0.8, 0.0));
        assert!(mean1 > mean0 && top1 > top0, "mean {mean0:.0} → {mean1:.0}, top {top0:.0} → {top1:.0}");
        let land: Vec<f64> = start.iter().filter(|&&z| z > 0.0).map(|&z| f64::from(z)).collect();
        let start_mean = land.iter().sum::<f64>() / land.len() as f64;
        let (all, top) = eroded(ErosionParams::default().rebound, 0.0);
        assert!(all > mean1 && top > top1 && (all - start_mean).abs() < 0.05 * start_mean, "all {all:.0} of {start_mean:.0}, 0.8 {mean1:.0}");
        // An active belt rises by all it loses.
        let (active, _) = eroded(0.8, 1.0);
        assert!(active > mean1 && (active - start_mean).abs() < 0.05 * start_mean, "active {active:.0} of {start_mean:.0}");
    }

    /// One rebound after a step on a small world (cells ~49 km) of land at 1000 m, sea in the
    /// west, whose cells in `xs` changed by `by` m: the mean change over `at` after it.
    fn rebound_after(xs: std::ops::Range<u32>, by: f32, at: std::ops::Range<u32>) -> f64 {
        let g = EquirectGrid::new(128, 64).unwrap();
        let n = g.len();
        let before: Vec<f32> = (0..n as u32).map(|c| if g.xy(c).0 < 8 { -500.0 } else { 1000.0 }).collect();
        let mut h: Vec<f32> = (0..n as u32).map(|c| before[c as usize] + if xs.contains(&g.xy(c).0) { by } else { 0.0 }).collect();
        let (reach, source) = (Blur::new(&g, ErosionParams::default().rebound_km, 1000.0), Blur::new(&g, SOURCE_KM, 1000.0));
        rebound(&g, &mut h, &before, &vec![0.0; n], (&reach, &source), 1.0);
        let v: Vec<f64> = (0..n as u32).filter(|&c| at.contains(&g.xy(c).0)).map(|c| f64::from(h[c as usize] - before[c as usize])).collect();
        v.iter().sum::<f64>() / v.len() as f64
    }

    /// A range 800 km wide worn down by 100 m rises by about all of it, and the plain
    /// 150–300 km from its foot by almost none.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-008"))]
    fn plain_beside_a_range_stays() {
        let range = rebound_after(64..80, -100.0, 64..80);
        let plain = rebound_after(64..80, -100.0, 58..61);
        assert!(range > -10.0 && plain < 5.0, "range {range:.1} m, plain beside it {plain:+.1} m");
    }

    /// A plain 1000 km wide that gained 10 m of sediment keeps a third of it as the plate
    /// sinks under the load (ρ_sediment / ρ_mantle).
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-009"))]
    fn deposits_sink_as_they_load() {
        let kept = rebound_after(30..50, 10.0, 30..50);
        assert!((kept / 10.0 - (1.0 - SEDIMENT_SINK)).abs() < 0.05, "kept {kept:.2} m of 10");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-007"))]
    fn rivers_drop_their_load() {
        // A range in the east sheds rock over a plain sloping gently west to the sea, with a
        // closed hollow 60 m deep in it: with deposition the plain aggrades and the hollow
        // fills, never above its rim.
        let g = EquirectGrid::new(128, 64).unwrap();
        let n = g.len();
        let hollow = |x: u32, y: u32| (40..44).contains(&x) && (30..34).contains(&y);
        let start: Vec<f32> = (0..n as u32)
            .map(|c| {
                let (x, y) = g.xy(c);
                match x {
                    0..8 => -500.0,
                    8..90 => 20.0 + 2.0 * (x - 8) as f32 - if hollow(x, y) { 60.0 } else { 0.0 },
                    _ => 200.0 + 100.0 * (x - 90) as f32 + 30.0 * ((x * 7 + y * 13) % 5) as f32,
                }
            })
            .collect();
        let jitter = vec![0.5f32; n];
        let eroded = |deposition: f64| {
            let mut h = start.clone();
            let terrain = Terrain { erodibility: &vec![1.0; n], active: &vec![0.0; n], water: None, jitter: &jitter, budget: None };
            erode(&g, &mut h, &terrain, 6371.0, &ErosionParams { deposition, rebound: 0.0, ..ErosionParams::default() });
            h
        };
        let (bare, laden) = (eroded(0.0), eroded(1.0));
        let mean = |h: &[f32], keep: &dyn Fn(u32, u32) -> bool| {
            let v: Vec<f64> = (0..n as u32).filter(|&c| keep(g.xy(c).0, g.xy(c).1)).map(|c| f64::from(h[c as usize])).collect();
            v.iter().sum::<f64>() / v.len() as f64
        };
        let plain = |x: u32, y: u32| (20..85).contains(&x) && !hollow(x, y);
        assert!(mean(&laden, &plain) > mean(&bare, &plain) + 1.0, "plain {:.1} m laden, {:.1} bare", mean(&laden, &plain), mean(&bare, &plain));
        let (filled, rim) = (mean(&laden, &|x, y| hollow(x, y)), mean(&laden, &|x, y| (38..46).contains(&x) && (28..36).contains(&y) && !hollow(x, y)));
        assert!(filled > mean(&bare, &|x, y| hollow(x, y)) + 1.0 && filled <= rim + 1.0, "hollow {filled:.1} m, rim {rim:.1}");
    }
}
