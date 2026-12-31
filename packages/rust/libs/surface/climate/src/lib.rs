//! Climate layer: mean annual temperature, annual temperature range (warmest minus coldest
//! month) and annual precipitation.
//!
//! The model is deliberately physical in structure and cheap to run:
//!
//! 1. **Zonal energy balance** (Budyko–Sellers) on the body's own atmosphere: absorbed
//!    starlight by latitude against gray-atmosphere longwave (greenhouse from composition
//!    and pressure) and poleward heat transport, with an ice-albedo feedback on wet worlds.
//! 2. **Heat through the year** (`geoforge_heat`): every place's departure from that balance,
//!    stepped through the year in the air, the ground and the sea, and carried by the winds and
//!    storms. Mild west coasts, cold interiors and hot dry land come out of it.
//! 3. **Circulation** from rotation and size: a Hadley cell (wider on slow rotators) and as
//!    many eddy-driven jets as the Rhines scale allows (Earth one: Ferrel and polar cells),
//!    shifted seasonally with the ITCZ, which moves further over large heated land; plus
//!    monsoon flow into the summer heat lows. A tidally locked world is balanced and
//!    circulated around its substellar point instead, without seasons.
//! 4. **Moisture**: a closed budget of the air's water, stepped through the year on a coarse
//!    atmosphere grid: carried along the winds and mixed by the storm tracks' eddies, fed by
//!    the sea's evaporation and by the soil's water on land, and rained out where the winds
//!    bring it together, where air rises or cools and on windward slopes. Sinking air needs to
//!    be more humid before it rains. Worlds without surface water get none.
//! 5. **Downscaling** to the world grid: lapse rate on the cell's own elevation, the sea's
//!    mildness along the shore, local orographic enhancement.
//!
//! Radiation, grids, transport and the circulation cells live in `geoforge-atmosphere`,
//! shared with the circulation layer.

pub mod circulation;
mod overturning;
mod passages;

pub use circulation::Circulation;

pub use geoforge_rain::w_sat;

use crate::overturning::Latitudes;
use geoforge_atmosphere::grid::{ground_m, is_sea};
use geoforge_atmosphere::transport::carry;
use geoforge_atmosphere::{Atmo, AtmoGrid, Radiation, Season, Substellar};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::grid::{Cell, distance_field};
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::Field;
pub use geoforge_physics::evaporation::pet_mm;
use geoforge_products::{Generator, ProductData, Products, RunContext};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ClimateParams {
    /// Atmosphere grid spacing, degrees.
    pub resolution_deg: f64,
    /// `None` = from gravity: moist adiabat on wet worlds, near-dry elsewhere.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lapse_rate_c_per_km: Option<f64>,
    /// Extra greenhouse warming (or cooling, negative) on top of the atmosphere's own, °C.
    pub greenhouse_offset_c: f64,
    /// Earth's poleward heat transport coefficient C, W/m²/K; scaled with the air column.
    pub heat_transport: f64,
    /// Global mean precipitation, mm/yr. `None` = what the water budget gives.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub global_precip_mm: Option<f64>,
}

impl Default for ClimateParams {
    fn default() -> Self {
        Self { resolution_deg: 1.0, lapse_rate_c_per_km: None, greenhouse_offset_c: 0.0, heat_transport: geoforge_physics::energy_balance::EARTH_HEAT_TRANSPORT, global_precip_mm: None }
    }
}

impl ClimateParams {
    /// Cooling with height, °C/km: g/cₚ times 0.66 for a moist adiabat or 0.8 for dry air
    /// (Earth 6.5, Mars 3.0, Venus 7.1, Titan 1.1).
    #[must_use]
    pub fn lapse_rate(&self, body: &BodyContext) -> f64 {
        let moist = if body.interior.has_surface_liquid_water() { 0.66 } else { 0.8 };
        self.lapse_rate_c_per_km.unwrap_or(moist * body.gravity_m_s2())
    }
}

pub struct Climate;

/// Grid the heat budget runs on, at the finest, degrees.
const HEAT_GRID_DEG: f64 = 2.0;
/// Rain that all land is taken to have for the first reckoning of the rain, mm a year.
const FIRST_RAIN_MM: f64 = 540.0;
/// How far inland air warmed over warm currents keeps its warmth, and air chilled over cold
/// upwelling its chill (a shallow marine layer that the first hills stop), km.
const WARM_AIR_REACH_KM: f64 = 1500.0;
const COLD_AIR_REACH_KM: f64 = 300.0;
/// Freezing point of seawater, °C.
const SEA_FREEZE_C: f64 = -1.8;
/// Warm anomaly at which a current keeps a sea open all winter, °C.
const OPEN_SEA_ANOMALY_C: f64 = 2.0;
/// How far inland the sea's own temperature is felt at the shore, km (sea breezes), and its
/// share there.
const SHORE_KM: f64 = 60.0;
const SHORE_SHARE: f64 = 0.3;

/// Everything the climate layer computes on its coarse grids.
pub struct Coarse {
    /// The atmosphere grid the rain is worked out on, and its smooth ground.
    pub grid: AtmoGrid,
    pub elev: Vec<f64>,
    /// Rain, mm/yr: the year's, and at the northern summer's and winter's rate.
    pub precip: Vec<f64>,
    pub precip_jul: Vec<f64>,
    pub precip_jan: Vec<f64>,
    /// The grid the heat is worked out on, and the year's temperatures there.
    pub heat_grid: AtmoGrid,
    pub heat: geoforge_heat::Year,
    pub global_mean_t: f64,
    /// The annual balance's contrast between its warmest and coldest latitudes, as a share of
    /// Earth's: regional weather can make no more of a difference than there is to stir.
    pub contrast: f64,
}

/// Earth's contrast between its warmest and coldest latitudes, °C.
const EARTH_CONTRAST_C: f64 = 41.0;

/// The air over the world on one grid: its ground, the two solstices' winds and seasons (the
/// northern summer's first), and the warmth its seas lend it.
struct Sky {
    atmo: Atmo,
    winds: Vec<Wind>,
    seasons: [Season; 2],
    /// Sea-surface temperature the currents bring, and the air it warms or chills, K.
    currents: Vec<f64>,
    sst_air: Vec<f64>,
    /// The annual balance, °C, and its global mean.
    balance: Vec<f64>,
    global_mean_t: f64,
}

impl Sky {
    /// The sky on a grid of `res` degrees. Winds and the sea-surface temperature anomaly come
    /// from the circulation layer when present.
    fn new(ctx: &RunContext<'_>, inputs: &Products, elev: &[f32], res: f64, radiation: &Radiation) -> Self {
        let (body, r) = (ctx.body, ctx.radius_km());
        let atmo = Atmo::from_world(ctx.grid, elev, res, body.interior.has_surface_liquid_water());
        let g = atmo.g;
        // The rain belt and monsoons follow the circulation layer's defaults.
        let circulation = crate::circulation::CirculationParams::default();
        let winds = winds(ctx, inputs, &atmo, &circulation);
        let lats: Vec<f64> = (0..g.h).map(|y| g.lat(y)).collect();
        // A tidally locked world: by angle from the substellar point, with no seasons.
        let locked = Substellar::for_body(body);
        let annual: Wind = winds[0].iter().zip(&winds[1]).map(|(a, b)| (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1))).collect();
        let given = inputs.sst_anomaly().map_or_else(|| vec![0.0; g.len()], |a| atmo.sea_mean_from_world(ctx.grid, &a.values, elev));
        let (tz, global_mean_t, lean, currents) = if locked.is_some() {
            let (tz, mean) = radiation.substellar_temperature(&lats);
            (tz, mean, 0.0, given)
        } else {
            let sea = Latitudes::new(&atmo, radiation, &given);
            let currents = sea.departures(&atmo, &given);
            (sea.t, sea.mean, sea.lean, currents)
        };
        let base = Baseline::new(&g, &lats, &tz, locked.as_ref());
        let sst = open_water_sst(&atmo, &base, &currents);
        let lent = |part: fn(f64) -> f64, reach: f64| carry(&atmo, &annual, reach, r, &sst.iter().map(|&v| part(v)).collect::<Vec<f64>>());
        let sst_air = lent(|v| v.max(0.0), WARM_AIR_REACH_KM).iter().zip(lent(|v| v.min(0.0), COLD_AIR_REACH_KM)).map(|(w, c)| w + c).collect();
        let seasons = [1.0, -1.0].map(|sign| Season::for_body(&atmo, body, sign, circulation.monsoon, lean));
        Self { winds, seasons, currents, sst_air, balance: base.t, global_mean_t, atmo }
    }

    /// Temperatures of the northern summer and winter on this grid's ground, from the heat
    /// budget's `heat` on the grid `from`.
    fn ground(&self, from: &AtmoGrid, heat: &geoforge_heat::Year, lapse: f64) -> [Vec<f64>; 2] {
        let g = &self.atmo.g;
        let at = |i: usize, summer: f64| {
            let (lat, lon) = (g.lat(i / g.w), g.lon(i % g.w));
            let part = |m: &geoforge_heat::Months| from.sample(&m.mean, lat, lon) + 0.5 * summer * lat.signum() * from.sample(&m.range, lat, lon);
            let land = self.atmo.land[i];
            land * part(&heat.land) + (1.0 - land) * part(&heat.sea) - lapse * self.atmo.elev[i] / 1000.0
        };
        [1.0, -1.0].map(|summer| (0..g.len()).map(|i| at(i, summer)).collect())
    }

    /// Rain at the northern summer's and winter's rate, mm/yr, over ground at `temp`.
    fn rain(&self, body: &BodyContext, temp: &[Vec<f64>; 2], lapse: f64) -> [Vec<f64>; 2] {
        if !self.atmo.wet {
            return [(); 2].map(|()| vec![0.0; self.atmo.g.len()]);
        }
        geoforge_rain::year(&geoforge_rain::YearAir {
            atmo: &self.atmo,
            wind: [&self.winds[0], &self.winds[1]],
            seasons: &self.seasons,
            temp: [&temp[0], &temp[1]],
            sst_air: &self.sst_air,
            lapse,
            radius_km: body.exterior.radius_km,
            year_days: body.irradiance.year_days,
        })
        .rain
    }
}

impl Climate {
    /// Run the atmosphere on the coarse grids. How wet the land is sets how hot its summers
    /// get, and the heat sets the rain: a first rain, on the heat's own coarser grid, settles
    /// how wet the land is, unless the rain is given.
    fn coarse(ctx: &RunContext<'_>, inputs: &Products, elev: &[f32], p: &ClimateParams) -> Coarse {
        let (body, lapse) = (ctx.body, p.lapse_rate(ctx.body));
        let radiation = Radiation::for_body(body, p.heat_transport, p.greenhouse_offset_c);
        let sky = |res: f64| Sky::new(ctx, inputs, elev, res, &radiation);
        let low = sky(p.resolution_deg.max(HEAT_GRID_DEG));
        let heat = |rain: &[Vec<f64>; 2]| {
            geoforge_heat::year(&geoforge_heat::YearHeat {
                body,
                radiation: &radiation,
                atmo: &low.atmo,
                wind: [&low.winds[0], &low.winds[1]],
                balance: &low.balance,
                currents: &low.currents,
                rain: [&rain[0], &rain[1]],
                lapse,
            })
        };
        let n = low.atmo.g.len();
        let rain = if let Some(painted) = inputs.precipitation() {
            // Painted rain falls all year alike unless its warm season's share is given too.
            let warm = |i: usize| f64::from(inputs.precipitation_warm_share().map_or(0.5, |w| w.values[i]));
            let halves: Vec<[f32; 2]> = painted
                .values
                .iter()
                .enumerate()
                .map(|(i, &mm)| {
                    let north = ctx.grid.center(i as Cell).to_lat_lon().lat_deg >= 0.0;
                    let summer = 2.0 * if north { warm(i) } else { 1.0 - warm(i) };
                    [(f64::from(mm) * summer) as f32, (f64::from(mm) * (2.0 - summer)) as f32]
                })
                .collect();
            let (jul, jan) = low.atmo.vectors_from_world(ctx.grid, &halves, 1.0).into_iter().unzip();
            [jul, jan]
        } else {
            low.rain(body, &low.ground(&low.atmo.g, &heat(&[(); 2].map(|()| vec![FIRST_RAIN_MM; n])), lapse), lapse)
        };
        let year = heat(&rain);
        let high = sky(p.resolution_deg);
        let [precip_jul, precip_jan] = high.rain(body, &high.ground(&low.atmo.g, &year, lapse), lapse);
        Coarse {
            grid: high.atmo.g,
            elev: high.atmo.elev,
            precip: precip_jul.iter().zip(&precip_jan).map(|(a, b)| 0.5 * (a + b)).collect(),
            precip_jul,
            precip_jan,
            heat_grid: low.atmo.g,
            heat: year,
            global_mean_t: high.global_mean_t,
            contrast: {
                let (coldest, warmest) = low.balance.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(c, w), t| (c.min(*t), w.max(*t)));
                (warmest - coldest) / EARTH_CONTRAST_C
            },
        }
    }
}

/// A season's wind on the coarse grid, (east, north) m/s by cell.
type Wind = Vec<(f64, f64)>;

/// The two solstice seasons' winds on the coarse grid (from the circulation layer, or worked
/// out here).
fn winds(ctx: &RunContext<'_>, inputs: &Products, atmo: &Atmo, circulation: &crate::circulation::CirculationParams) -> Vec<Wind> {
    let (grid, body) = (ctx.grid, ctx.body);
    match (inputs.wind_jul(), inputs.wind_jan()) {
        (Some(jul), Some(jan)) => vec![atmo.vectors_from_world(grid, &jul.values, crate::circulation::WIND_REF_M_S), atmo.vectors_from_world(grid, &jan.values, crate::circulation::WIND_REF_M_S)],
        _ => [1.0, -1.0].into_iter().map(|sign| crate::circulation::season_winds_for_body(atmo, body, sign, (None, 0.0), circulation)).collect(),
    }
}

/// The sea-surface temperature anomaly on the coarse grid. Open water cannot be colder than
/// freezing: where a warm current keeps a high-latitude sea open, it stands above a zonal mean
/// pulled down by frozen land and ice by that much more (the Norwegian Sea).
fn open_water_sst(atmo: &Atmo, base: &Baseline, sst: &[f64]) -> Vec<f64> {
    sst.iter()
        .enumerate()
        .map(|(i, &a)| {
            let t0 = base.t[i];
            let open = (a / OPEN_SEA_ANOMALY_C).clamp(0.0, 1.0);
            a + (SEA_FREEZE_C - t0).max(0.0) * open * (1.0 - atmo.land[i])
        })
        .collect()
}

impl Generator for Climate {
    type Params = ClimateParams;
    const NAME: &'static str = "climate";
    const VERSION: u32 = 23;
    const LAYER: LayerId = LayerId::Climate;

    fn needs() -> &'static [ProductId] {
        &[ProductId::RoughElevation]
    }
    fn wants() -> &'static [ProductId] {
        &[ProductId::WindJan, ProductId::WindJul, ProductId::SstAnomaly]
    }
    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        geoforge_surface_common::preconditions::surface_air(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &ClimateParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.temperature().is_some() && inputs.temperature_range().is_some() && inputs.precipitation().is_some() && inputs.precipitation_warm_share().is_some() {
            return Ok(out);
        }
        let elev = &inputs.rough_elevation().ok_or(Error::MissingInput(ProductId::RoughElevation))?.values;
        let grid = ctx.grid;
        let r = ctx.radius_km();
        let co = Self::coarse(ctx, inputs, elev, p);
        let g = co.grid;
        let wet = ctx.body.interior.has_surface_liquid_water();
        let lapse = p.lapse_rate(ctx.body);
        let sea = |i: usize| is_sea(wet, f64::from(elev[i]));

        // Fine coast distance (km), land side and sea side.
        let coast: Vec<Cell> = grid
            .cells()
            .filter(|&c| {
                let s = sea(c as usize);
                grid.neighbors(c).iter().any(|n| sea(n as usize) != s)
            })
            .collect();
        let coast_km: Vec<f64> = distance_field(grid, coast, 1500.0 / r, |_| true).into_iter().map(|d| (d * r).min(1500.0)).collect();
        let e_smooth = g.blur(&co.elev, 1);

        let n = grid.len();
        // Stationary waves and regional weather regimes: smooth anomalies so climate zones
        // meander instead of following parallels (±~0.3 °C, ±~25% precipitation).
        let wave_t = geoforge_surface_common::noise::TerrainNoise::new(ctx.seed(ProductId::Temperature).value());
        let wave_p = geoforge_surface_common::noise::TerrainNoise::new(ctx.seed(ProductId::Precipitation).value());
        let fine: Vec<(f32, f32, f32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let pt = grid.center(i as Cell);
                let ll = pt.to_lat_lon();
                let e = f64::from(elev[i]);
                let is_land = !sea(i);
                let year = |of: fn(&geoforge_heat::Months) -> &Vec<f64>| {
                    let at = |m: &geoforge_heat::Months| co.heat_grid.sample(of(m), ll.lat_deg, ll.lon_deg);
                    let by_the_sea = if is_land { SHORE_SHARE * (-coast_km[i] / SHORE_KM).exp() } else { 1.0 };
                    at(&co.heat.land) + by_the_sea * (at(&co.heat.sea) - at(&co.heat.land))
                };
                let t = year(|m| &m.mean) + co.contrast * wave_t.fbm(pt, 3.0, 3) - lapse * ground_m(wet, e) / 1000.0;
                let range = year(|m| &m.range);
                let mut pr = g.sample(&co.precip, ll.lat_deg, ll.lon_deg).max(0.0) * (0.25 * wave_p.fbm(pt, 4.0, 3)).exp();
                if is_land {
                    // Local relief above the atmosphere grid's smooth surface catches more rain,
                    // up to half as much again (a plateau's top behind its rim is not wetter
                    // than the slope that faces the wind).
                    let rel = (e - g.sample(&e_smooth, ll.lat_deg, ll.lon_deg)) / 1000.0;
                    pr *= (1.0 + 0.3 * rel).clamp(0.6, 1.5);
                }
                (t as f32, range as f32, pr as f32)
            })
            .collect();
        // The water budget sets the world's rain, unless the parameters give its mean.
        let area: Vec<f64> = (0..n).map(|i| grid.area_sr(i as Cell)).collect();
        let total_a: f64 = area.iter().sum();
        let raw_mean = fine.iter().zip(&area).map(|(f, a)| f64::from(f.2) * a).sum::<f64>() / total_a;
        let k = p.global_precip_mm.map_or(1.0, |target| if raw_mean > 0.0 { target / raw_mean } else { 0.0 });

        let spec = grid.spec();
        if inputs.temperature().is_none() {
            out.insert(ProductData::Temperature(Field::from_values(spec, (0..n).map(|i| fine[i].0).collect())));
        }
        if inputs.temperature_range().is_none() {
            out.insert(ProductData::TemperatureRange(Field::from_values(spec, (0..n).map(|i| fine[i].1).collect())));
        }
        if inputs.precipitation_warm_share().is_none() {
            let share: Vec<f32> = (0..n)
                .into_par_iter()
                .map(|i| {
                    let ll = grid.center(i as Cell).to_lat_lon();
                    let jul = g.sample(&co.precip_jul, ll.lat_deg, ll.lon_deg).max(0.0);
                    let jan = g.sample(&co.precip_jan, ll.lat_deg, ll.lon_deg).max(0.0);
                    let warm = if ll.lat_deg >= 0.0 { jul } else { jan };
                    if jul + jan > 0.0 { (warm / (jul + jan)) as f32 } else { 0.5 }
                })
                .collect();
            out.insert(ProductData::PrecipitationWarmShare(Field::from_values(spec, share)));
        }
        if inputs.precipitation().is_none() {
            out.insert(ProductData::Precipitation(Field::from_values(spec, fine.iter().map(|f| (f64::from(f.2) * k) as f32).collect())));
        }
        Ok(out)
    }
}

/// Temperature on the final heightmap. The climate ran on the rough heightmap, so ground the
/// erosion layer has cut lower since is warmer by the lapse rate (Earth's moist 6.5 °C/km;
/// a `lapse_rate_c_per_km` override in the climate's parameters is not seen here).
#[must_use]
pub fn on_ground(temperature: &[f32], rough: Option<&[f32]>, elevation: &[f32], body: &BodyContext) -> Vec<f32> {
    let Some(rough) = rough else { return temperature.to_vec() };
    let lapse = ClimateParams::default().lapse_rate(body) / 1000.0;
    temperature.iter().zip(rough.iter().zip(elevation)).map(|(&t, (&r, &e))| if e >= 0.0 && r >= 0.0 { t + (lapse * f64::from(r - e)) as f32 } else { t }).collect()
}

/// The sea-level temperature before currents and the band each cell belongs to: by latitude,
/// or on a tidally locked world by angle from the point under its star ("substellar latitude",
/// Koll & Abbot 2015), whose rings play the latitude circles' part.
pub(crate) struct Baseline {
    /// °C, per atmosphere cell.
    pub t: Vec<f64>,
    /// The cell's band, as a row index: its own row, or the row at its substellar latitude.
    pub band: Vec<usize>,
}

impl Baseline {
    /// From the energy balance's profile `tz` at `lats` (by substellar latitude when `locked`).
    pub(crate) fn new(g: &AtmoGrid, lats: &[f64], tz: &[f64], locked: Option<&Substellar>) -> Self {
        let (t, band) = (0..g.len())
            .map(|i| {
                let y = i / g.w;
                match locked {
                    Some(s) => {
                        let sub = 90.0 - s.zenith(g.lat(y), g.lon(i % g.w));
                        (interpolate(lats, tz, sub), (((90.0 - sub) / g.res - 0.5).round().max(0.0) as usize).min(g.h - 1))
                    }
                    None => (tz[y], y),
                }
            })
            .unzip();
        Self { t, band }
    }
}

/// `f` at `x` by linear interpolation between samples `f[k]` at `xs[k]` (any order).
fn interpolate(xs: &[f64], f: &[f64], x: f64) -> f64 {
    let mut idx: Vec<usize> = (0..xs.len()).collect();
    idx.sort_by(|&a, &b| xs[a].total_cmp(&xs[b]));
    let (first, last) = (idx[0], idx[idx.len() - 1]);
    if x <= xs[first] {
        return f[first];
    }
    if x >= xs[last] {
        return f[last];
    }
    let k = idx.windows(2).find(|w| x <= xs[w[1]]).expect("x inside the samples");
    let (a, b) = (k[0], k[1]);
    f[a] + (f[b] - f[a]) * (x - xs[a]) / (xs[b] - xs[a])
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::grid::{Grid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::seed::Seed;

    /// Painted rain stays as painted, and the temperatures follow it: a land painted dry has
    /// hotter summers than the same land painted wet.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-016"))]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CLIMATE-017"))]
    fn temperatures_follow_painted_rain() {
        let body = Archetype::Earth.context(Key(1), "Earth");
        let grid = GridSpec::Equirect { width: 90, height: 45 }.build().expect("a grid");
        let ctx = RunContext { root_seed: Seed(3), body: &body, grid: &grid };
        let place = |c: Cell| {
            let ll = grid.center(c).to_lat_lon();
            (ll.lat_deg, ll.lon_deg)
        };
        let ground: Vec<f32> = grid.cells().map(|c| if (20.0..60.0).contains(&place(c).0) && place(c).1.abs() < 50.0 { 200.0 } else { -3000.0 }).collect();
        let params = ClimateParams { resolution_deg: 4.0, ..ClimateParams::default() };
        let summer = |rain_mm: f32| {
            let mut inputs = Products::new();
            inputs.insert(ProductData::RoughElevation(Field::from_values(grid.spec(), ground.clone())));
            inputs.insert(ProductData::Precipitation(Field::from_values(grid.spec(), vec![rain_mm; grid.len()])));
            let out = Climate::run(&ctx, &inputs, &params).expect("a climate");
            assert!(out.precipitation().is_none(), "painted rain is not made again");
            let here = grid.cells().min_by(|&a, &b| {
                let off = |c: Cell| (place(c).0 - 36.0).hypot(place(c).1);
                off(a).total_cmp(&off(b))
            });
            let i = here.expect("a cell") as usize;
            out.temperature().expect("temperature").values[i] + 0.5 * out.temperature_range().expect("range").values[i]
        };
        assert!(summer(50.0) > summer(1500.0) + 2.0, "dry {:.1} °C, wet {:.1} °C", summer(50.0), summer(1500.0));
    }
}
