//! The year's temperatures from a budget of heat (proposal 0011): sunlight warms the ground and
//! the sea, they trade heat with the air above them, the air radiates it away, and winds and
//! storms carry it about.
//!
//! The annual balance by latitude ([`geoforge_atmosphere::Radiation`]) is given; what is
//! stepped through the year is every place's departure from it, in three stores: the air, and
//! under it the cell's land and its sea. The seasons, the mildness of coasts the wind reaches
//! from the sea, the cold of interiors and of the shores downwind of them, and the heat of dry
//! land all come out of the budget:
//!
//! - land stores little heat and swings with the sun; the sea stores much and hardly moves,
//!   until it freezes and swings like land;
//! - ground warmer than the air stirs it and sheds its heat; ground colder than the air lies
//!   under it undisturbed, and the colder (so the drier and clearer) the air, the less it warms
//!   the ground: that is a continental winter;
//! - snow brightens cold ground where enough falls, and ice sheets more; dry land has clear
//!   skies and no water to evaporate;
//! - broad high ground holds the air apart, and warms the thin air over it unless an ice sheet
//!   lies there.
//!
//! Temperatures are at sea level throughout; the caller takes them up to the ground.

mod flow;

use flow::Flow;
use geoforge_atmosphere::{Atmo, Radiation, Substellar};
use geoforge_body::BodyContext;
use geoforge_surface_common::easing::smoothstep;
use rayon::prelude::*;

/// Height over which high ground shuts the air's heat out, km.
const BLOCKED_KM: f64 = 7.38;
/// Heat stored: by the air (as a share of its column's), and by ground, dry ground, sea and sea
/// ice, as metres of water.
const AIR_STORE: f64 = 0.972;
const GROUND_STORE_M: f64 = 0.929;
const DRY_GROUND_STORE_M: f64 = 0.4;
const SEA_STORE_M: f64 = 45.3;
const ICE_STORE_M: f64 = 4.08;
/// Extra store of a sea half frozen over, m of water: freezing gives up heat and melting takes
/// it, which holds the polar summer near freezing while the ice lasts.
const MELT_STORE_M: f64 = 40.0;
/// Share of the open sea's store that a sea shut in by land has (it is shallow, and fresh on
/// top).
const SHUT_IN_STORE: f64 = 0.333;
/// Heat passed from ground warmer than the air, from ground colder than mild and than bitterly
/// cold air, and from open water, W/m²/K.
const STIRRED: f64 = 9.05;
const STILL_MILD: f64 = 7.3;
const STILL_COLD: f64 = 1.51;
const OPEN_WATER: f64 = 28.1;
/// Air temperatures between which the still air's exchange grows, °C.
const BITTER_C: f64 = -14.1;
const MILD_C: f64 = 21.7;
/// Damping of the air's temperature as a multiple of the body's own radiation's.
const DAMPING: f64 = 1.73;
/// Air column, as a share of Earth's, at which half the ground's warmth escapes straight to
/// space.
const CLEAR_COLUMN: f64 = 0.01;
/// Sunlight absorbed by the air rather than the ground.
const AIR_ABSORBS: f64 = 0.226;
/// Pull of the deep sea and its currents on open water, W/m²/K.
const SEA_HOLDS: f64 = 32.8;
/// Current (K above the balance) from which water stays above the ice, twice which keeps a sea
/// open however cold the air (fainter warmth sinks under the ice and leaves it be), and the heat its
/// deep water brings up once the surface is at freezing, W/m²/K.
const KEEPS_OPEN_K: f64 = 2.0;
const WELLS_UP: f64 = 100.0;
/// Where between the air's and the surface's temperature the air at head height lies, over land
/// and over sea.
const NEAR_GROUND: f64 = 0.292;
const NEAR_SEA: f64 = 0.755;
/// Extra reflection of the whole planet's sunlight by its weather, of snow, of ice sheets and of
/// sea ice; and how much more open water and dry land absorb than the average.
///
/// With the open planet's 0.3, an ice sheet comes to 0.68, about what Antarctica shows from space:
/// whiter ones fit Earth no worse and freeze whole continents of other worlds.
const WEATHER: f64 = 0.0337;
const SNOW: f64 = 0.214;
const ICE_SHEET: f64 = 0.0298;
const SEA_ICE: f64 = 0.147;
const DARK_SEA: f64 = 0.0182;
const CLEAR_SKY: f64 = 0.116;
/// Snowpack: what a warm day melts, mm of water a day per °C (glaciers' and basins' degree-days
/// run 3–6; Hock 2003), the depth that covers all but 1/e of the ground, mm, and the deepest kept.
const MELTS_MM: f64 = 4.0;
const COVERS_MM: f64 = 15.0;
const DEEPEST_MM: f64 = 2000.0;
/// Ground temperature at which half of what falls is snow, and how much warmer and colder places
/// a cell mixes, °C.
const SNOW_FALLS_C: f64 = 1.0;
const MIXED_C: f64 = 1.46;
/// Bitter ground, °C, is as white as an ice sheet.
const ICE_SHEET_C: f64 = -20.0;
const ICE_SHEET_SPREAD_C: f64 = 6.0;
/// Rain that keeps land as wet as evaporation can use, mm a year, and how long the soil lags
/// behind the season's rain, as a share of the year.
const WET_LAND_MM: f64 = 900.0;
const SOIL_LAGS: f64 = 45.0 / 365.0;
/// Heat that evaporation takes from wet ground at 25 °C and spares dry ground, W/m² from one to
/// the other; the wetness the annual balance has in it; and its growth with warmth, per °C, up
/// to so many degrees more.
const EVAPORATED: f64 = 31.9;
const MEAN_WETNESS: f64 = 0.562;
const VAPOUR_GROWS: f64 = 0.064;
const HOTTEST_K: f64 = 12.0;
/// Heat that slips to space through the driest air, W/m².
const DRY_SKY: f64 = 21.9;
/// How much more heat wet ground gives up than dry (by evaporation).
const EVAPORATION: f64 = 0.0;
/// Warmth broad high ground gives the thin air over it, W/m² per km, where no ice sheet lies.
const HIGH_GROUND: f64 = 38.7;
/// Sea-water freezes here, and is wholly under ice at the second, °C.
const FREEZES_C: f64 = -1.8;
const FROZEN_C: f64 = -6.0;
/// Heat capacity of a metre of water, and of Earth's column of air, J/m²/K.
const WATER_J: f64 = 4.18e6;
const EARTH_COLUMN_J: f64 = 1.0e7;
/// Steps a year, and how many share the same winds.
const STEPS: usize = 365;
const SAME_WINDS: usize = 10;
/// Rows worked on together, by one of the processor's cores.
const ROWS: usize = 8;
/// The budget is run until the sea ends a year within this of where it began, °C, for at least
/// this many years and at most so many days.
const SETTLED_C: f64 = 0.05;
const FEWEST_YEARS: usize = 3;
const SETTLES_DAYS: f64 = 6000.0;

/// What the year's heat budget reads.
pub struct YearHeat<'a> {
    pub body: &'a BodyContext,
    pub radiation: &'a Radiation,
    pub atmo: &'a Atmo,
    /// Winds of the northern summer and winter solstices, in units of
    /// [`geoforge_atmosphere::TRADE_WIND_M_S`].
    pub wind: [&'a [(f64, f64)]; 2],
    /// The annual balance's sea-level temperature, °C, per cell.
    pub balance: &'a [f64],
    /// Sea-surface temperature brought by the currents, K above the balance (0 on land).
    pub currents: &'a [f64],
    /// Rain of the northern summer's and winter's half-years, mm at a year's rate.
    pub rain: [&'a [f64]; 2],
    /// Cooling with height, °C/km.
    pub lapse: f64,
}

/// A surface's temperatures at sea level through the year, °C, per cell: the mean, and the
/// warmest month less the coldest.
pub struct Months {
    pub mean: Vec<f64>,
    pub range: Vec<f64>,
}

/// The year's temperatures at head height over each cell's land and over its sea (both are
/// worked out everywhere, whichever the cell has).
pub struct Year {
    pub land: Months,
    pub sea: Months,
}

/// Step the budget until it repeats, and read off its last year.
#[must_use]
pub fn year(heat: &YearHeat<'_>) -> Year {
    // On one of the pool's own threads, as handing it each step's rows from outside is slow.
    rayon::scope(|_| run(heat))
}

fn run(heat: &YearHeat<'_>) -> Year {
    let budget = Budget::new(heat);
    let longest = (SETTLES_DAYS / heat.body.irradiance.year_days.max(0.1)).ceil().clamp(FEWEST_YEARS as f64, 400.0) as usize;
    let mut stores = Stores::new(&budget);
    let mut months = budget.no_months();
    for round in 1..=longest {
        let before = stores.sea.clone();
        months = budget.no_months();
        for day in 0..STEPS {
            if day % SAME_WINDS == 0 {
                stores.flow = Flow::new(&budget, &stores.air, (day as f64 + 0.5) / STEPS as f64);
            }
            stores.step(&budget, day);
            let month = day * 12 / STEPS;
            for (i, air) in stores.air.iter().enumerate() {
                months[0][i][month] += air + NEAR_GROUND * (stores.land[i] - air);
                months[1][i][month] += air + NEAR_SEA * (stores.sea[i] - air);
            }
        }
        stores.keep_what_lasted();
        let moved = stores.sea.iter().zip(&before).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / budget.n as f64;
        if round >= FEWEST_YEARS && moved.sqrt() < SETTLED_C {
            break;
        }
    }
    let days_in = days_in_months();
    let [land, sea] = months.map(|cells| {
        let (mean, range) = cells
            .iter()
            .zip(heat.balance)
            .map(|(sums, balance)| {
                let monthly = |k: usize| sums[k] / days_in[k];
                let (low, high) = (0..12).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), k| (l.min(monthly(k)), h.max(monthly(k))));
                (balance + (0..12).map(monthly).sum::<f64>() / 12.0, high - low)
            })
            .unzip();
        Months { mean, range }
    });
    Year { land, sea }
}

/// Steps in each twelfth of the year.
fn days_in_months() -> [f64; 12] {
    let mut days = [0.0f64; 12];
    (0..STEPS).for_each(|day| days[day * 12 / STEPS] += 1.0);
    days
}

/// Departures from the annual balance, °C, of the air and of each cell's land and sea, and how
/// the air is moving.
struct Stores {
    air: Vec<f64>,
    land: Vec<f64>,
    sea: Vec<f64>,
    /// Snow on each cell's land, mm of water: now, the least there has been this year, and the
    /// least there was last year (an ice sheet, where there was any).
    snow: Vec<[f64; 3]>,
    flow: Flow,
}

/// One surface's part in a step: what it would come to without the air, and how closely it
/// follows the air.
struct Surface {
    alone: f64,
    follows: f64,
    passes: f64,
}

impl Surface {
    /// From its heat store per step, the heat it keeps and gains, the exchange with the air and
    /// its own damping, all W/m² (per K).
    fn new(store: f64, was: f64, gains: f64, passes: f64, damping: f64) -> Self {
        let total = store + passes + damping;
        Self { alone: (store * was + gains) / total, follows: passes / total, passes }
    }
}

impl Stores {
    fn new(b: &Budget<'_>) -> Self {
        let air = vec![0.0; b.n];
        Self { flow: Flow::new(b, &air, 0.0), land: air.clone(), sea: b.water.clone(), snow: (0..b.n).map(|i| b.old_snow(i)).map(|mm| [mm, f64::INFINITY, mm]).collect(), air }
    }

    /// Close a year of snow.
    fn keep_what_lasted(&mut self) {
        for snow in &mut self.snow {
            *snow = [snow[0], f64::INFINITY, snow[1]];
        }
    }

    fn step(&mut self, b: &Budget<'_>, day: usize) {
        let g = &b.heat.atmo.g;
        self.flow.carry(&mut self.air);
        let air_store = AIR_STORE * b.column * EARTH_COLUMN_J / b.dt;
        let rows = ROWS * g.w;
        let soaked = Budget::soaked(day - day % SAME_WINDS);
        self.air.par_chunks_mut(rows).zip(self.land.par_chunks_mut(rows)).zip(self.sea.par_chunks_mut(rows)).zip(self.snow.par_chunks_mut(rows)).enumerate().for_each(
            |(k, (((air, land), sea), snow))| {
                for (i, (((air, land), sea), snow)) in (k * rows..).zip(air.iter_mut().zip(land).zip(sea).zip(snow)) {
                    let sun = b.sun[day * g.h + i / g.w];
                    let (on_land, land_sun) = b.land_part(i, &Day { sun, wet: b.wetness(i, soaked) }, snow, *land, *air);
                    let (at_sea, sea_sun) = b.sea_part(i, sun, *sea, *air);
                    let share = b.land[i];
                    // The air's own balance with both surfaces as they will be at the end of the step.
                    let from = |s: &Surface| s.passes * s.alone;
                    let tied = |s: &Surface| s.passes * (1.0 - s.follows);
                    let gains = air_store * *air + AIR_ABSORBS * (share * land_sun + (1.0 - share) * sea_sun) + share * from(&on_land) + (1.0 - share) * from(&at_sea);
                    *air = gains / (air_store + b.air_damping + share * tied(&on_land) + (1.0 - share) * tied(&at_sea));
                    *land = on_land.alone + on_land.follows * *air;
                    *sea = at_sea.alone + at_sea.follows * *air;
                }
            },
        );
    }
}

/// What a day brings a cell's land: sunlight, W/m², and how wet its soil is (0–1).
struct Day {
    sun: f64,
    wet: f64,
}

/// Sums of a year's temperatures by cell and month.
type Sums = Vec<[f64; 12]>;

/// Everything about the world that the budget needs and the year does not change.
struct Budget<'a> {
    heat: &'a YearHeat<'a>,
    n: usize,
    /// Seconds a step.
    dt: f64,
    /// Metres between rows, and the cosines of each row's centre and northern edge.
    dy: f64,
    centre: Vec<f64>,
    edge: Vec<f64>,
    /// Whether the world has water to freeze, snow and cloud over.
    wet_world: bool,
    /// Whether the sun comes and goes with the year.
    seasonal: bool,
    /// The air column as a share of Earth's.
    column: f64,
    /// The air's radiative damping, and the ground's own past thin air, W/m²/K.
    air_damping: f64,
    ground_damping: f64,
    balance: Vec<f64>,
    /// Sunlight by step and row, and what the annual balance absorbs by cell, W/m².
    sun: Vec<f64>,
    absorbed: Vec<f64>,
    /// Reflection of open ground, by row.
    open: Vec<f64>,
    /// °C per km.
    lapse: f64,
    land: Vec<f64>,
    height_km: Vec<f64>,
    /// Snow and rain a day, mm.
    falls: Vec<f64>,
    /// How wet the land is in the year's mean, and how much wetter in the northern summer.
    wet: Vec<(f64, f64)>,
    /// Open water's own temperature above the balance, and how open its sea is (0–1).
    water: Vec<f64>,
    openness: Vec<f64>,
    /// How surely warm currents keep the cell's sea from freezing (0–1).
    kept: Vec<f64>,
    /// Share of the air's flow left over each cell.
    passes: Vec<f64>,
}

impl<'a> Budget<'a> {
    fn new(heat: &'a YearHeat<'a>) -> Self {
        let (a, body, r) = (heat.atmo, heat.body, heat.radiation);
        let g = &a.g;

        let seasonal = Substellar::for_body(body).is_none();
        let sun: Vec<f64> = (0..STEPS)
            .flat_map(|d| {
                let ls = std::f64::consts::TAU * (d as f64 + 0.5) / STEPS as f64;
                (0..g.h).map(move |y| if seasonal { r.daily_sunlight(g.lat(y), ls) } else { 0.0 })
            })
            .collect();
        let annual: Vec<f64> = (0..g.h).map(|y| (0..STEPS).map(|d| sun[d * g.h + y]).sum::<f64>() / STEPS as f64).collect();
        let wet_world = a.wet;
        let column = (body.interior.surface_pressure_bar() * 1e5 / body.gravity_m_s2() * 1000.0) / EARTH_COLUMN_J;
        let trapped = column / (column + CLEAR_COLUMN);
        let damping = DAMPING * r.damping_w_m2_k();
        let height_km: Vec<f64> = a.elev.iter().map(|z| z.max(0.0) / 1000.0).collect();
        let near = g.blur(&a.land, (8.0 / g.res).round() as usize);
        let balance = heat.balance.to_vec();
        Self {
            heat,
            n: g.len(),
            dt: (body.irradiance.year_days * 86_400.0) / STEPS as f64,
            dy: (g.res.to_radians() * body.exterior.radius_km * 1000.0),
            centre: (0..g.h).map(|y| g.lat(y).to_radians().cos()).collect(),
            edge: (0..=g.h).map(|y| if y == 0 || y == g.h { 0.0 } else { (90.0 - y as f64 * g.res).to_radians().cos() }).collect(),
            wet_world,
            seasonal,
            column,
            air_damping: damping * trapped,
            ground_damping: damping * (1.0 - trapped),
            sun,
            absorbed: (0..g.len()).map(|i| if seasonal { annual[i / g.w] * (1.0 - r.albedo(heat.balance[i]) - r.low_sun_clouds(g.lat(i / g.w)) - WEATHER) } else { 0.0 }).collect(),
            open: (0..g.h).map(|y| r.albedo(1000.0) + r.low_sun_clouds(g.lat(y)) + WEATHER).collect(),
            falls: heat.rain[0].iter().zip(heat.rain[1]).map(|(a, b)| 0.5 * (a + b) / 365.0).collect(),
            lapse: heat.lapse,
            land: a.land.clone(),
            wet: heat.rain[0].iter().zip(heat.rain[1]).map(|(a, b)| (0.5 * (a + b) / WET_LAND_MM, 0.5 * (a - b) / WET_LAND_MM)).collect(),
            water: heat.currents.iter().zip(&balance).map(|(c, b)| *c + (FREEZES_C - b).max(0.0)).collect(),
            kept: heat.currents.iter().map(|c| (*c / KEEPS_OPEN_K - 1.0).clamp(0.0, 1.0)).collect(),
            openness: near.iter().map(|l| smoothstep(0.45, 0.85, 1.0 - l)).collect(),
            passes: height_km.iter().map(|z| (-z / BLOCKED_KM).exp()).collect(),
            height_km,
            balance,
        }
    }

    /// Empty sums for the land and the sea.
    fn no_months(&self) -> [Sums; 2] {
        [vec![[0.0; 12]; self.n], vec![[0.0; 12]; self.n]]
    }

    /// How far the northern summer's rain is in the soil on a day of the year that starts at the
    /// northern spring equinox, −1 to 1.
    fn soaked(day: usize) -> f64 {
        (std::f64::consts::TAU * ((day as f64 + 0.5) / STEPS as f64 - flow::WIND_PEAK - SOIL_LAGS)).cos()
    }

    fn wetness(&self, i: usize, soaked: f64) -> f64 {
        let (mean, summer) = self.wet[i];
        (mean + summer * soaked).clamp(0.0, 1.0)
    }

    /// Snow on cell `i`'s ground from the ages before the first year, mm: a year that began bare
    /// would melt what falls in the driest and coldest places, where ice has all of time to build.
    fn old_snow(&self, i: usize) -> f64 {
        let ground = self.balance[i] - self.lapse * self.height_km[i];
        if self.wet_world && self.falls[i] > 0.0 && ground < ICE_SHEET_C { DEEPEST_MM } else { 0.0 }
    }

    /// The snow on cell `i`'s ground, `mm` deep, after a step at `t` °C.
    fn snowed(&self, i: usize, mm: f64, t: f64) -> f64 {
        let days = self.dt / 86_400.0;
        let warmth = match t / MIXED_C {
            x if x > 20.0 => t,
            x => MIXED_C * x.exp().ln_1p(),
        };
        (mm + days * (self.falls[i] * cold(t, SNOW_FALLS_C, MIXED_C) - MELTS_MM * warmth)).clamp(0.0, DEEPEST_MM)
    }

    /// What still air `air` °C passes to colder ground, W/m²/K: warm air is moist and cloudy and
    /// sends much of the ground's warmth back, bitter air is dry and clear.
    /// Without water the air's clearness does not follow its warmth.
    fn still(&self, air: f64) -> f64 {
        if !self.wet_world {
            return STIRRED;
        }
        STILL_COLD + (STILL_MILD - STILL_COLD) * ramp(BITTER_C, MILD_C, air)
    }

    /// The land of cell `i` on a `day`, `was` K above the balance, with its `snow`, which the day
    /// adds to or melts; and the heat it takes in beyond the balance's sunlight.
    fn land_part(&self, i: usize, day: &Day, snow: &mut [f64; 3], was: f64, air: f64) -> (Surface, f64) {
        let (wet, up) = (day.wet, self.height_km[i]);
        let own = |stirred: f64| self.passed(was - air, self.still(self.balance[i] + air), stirred);
        let (gained, passes, store) = if self.wet_world {
            let t = self.balance[i] + was - self.lapse * up;
            snow[0] = self.snowed(i, snow[0], t);
            snow[1] = snow[1].min(snow[0]);
            let covered = |mm: f64| 1.0 - (-mm / COVERS_MM).exp();
            let sheet = cold(t, ICE_SHEET_C, ICE_SHEET_SPREAD_C).max(covered(snow[2]));
            let snowy = covered(snow[0]).max(sheet);
            let (dry, bare) = (1.0 - wet, 1.0 - snowy);
            let sunlight = day.sun * (1.0 - self.open[i / self.heat.atmo.g.w] - SNOW * snowy - ICE_SHEET * sheet + CLEAR_SKY * dry * bare) - self.absorbed[i];
            let high = HIGH_GROUND * up * (1.0 - sheet);
            let spared = EVAPORATED * (MEAN_WETNESS - wet) * (VAPOUR_GROWS * (t - 25.0).min(HOTTEST_K)).exp();
            (sunlight + high + spared - DRY_SKY * dry, own(STIRRED * (1.0 + EVAPORATION * wet * bare)), GROUND_STORE_M)
        } else {
            (day.sun * (1.0 - self.open[i / self.heat.atmo.g.w]) - self.absorbed[i], own(STIRRED), DRY_GROUND_STORE_M)
        };
        (Surface::new(store * WATER_J / self.dt, was, (1.0 - AIR_ABSORBS) * gained, passes, self.ground_damping), gained)
    }

    /// The same for the cell's sea.
    fn sea_part(&self, i: usize, sun: f64, was: f64, air: f64) -> (Surface, f64) {
        let freezing = 1.0 - ramp(FROZEN_C, FREEZES_C, self.balance[i] + was);
        let ice = freezing * (1.0 - self.kept[i]);
        let water = 1.0 - ice;
        let gained = sun * (1.0 - self.open[i / self.heat.atmo.g.w] - SEA_ICE * ice + DARK_SEA * water) - self.absorbed[i];
        let passes = OPEN_WATER * water + ice * self.passed(was - air, self.still(self.balance[i] + air), STIRRED);
        let store = SEA_STORE_M * (SHUT_IN_STORE + (1.0 - SHUT_IN_STORE) * self.openness[i]) * water + ICE_STORE_M * ice + MELT_STORE_M * 4.0 * freezing * (1.0 - freezing);
        let held = SEA_HOLDS * self.openness[i] * water;
        let welling = WELLS_UP * self.kept[i] * freezing;
        (
            Surface::new(store * WATER_J / self.dt, was, (1.0 - AIR_ABSORBS) * gained + held * self.water[i] + welling * (FREEZES_C - self.balance[i]), passes, self.ground_damping + held + welling),
            gained,
        )
    }

    /// Heat passed between air and a surface `warmer` than it by that much, W/m²/K, where the
    /// still air passes `still` and stirred air `stirred`.
    fn passed(&self, warmer: f64, still: f64, stirred: f64) -> f64 {
        let turbulent = |k: f64| STILL_COLD + (k - STILL_COLD) * self.column.min(1.0);
        turbulent(still) + (turbulent(stirred) - turbulent(still)) * ramp(-3.0, 3.0, warmer)
    }
}

/// How surely a temperature `t` is below `at`, 0–1, over a `spread`. Far from the edge it is all
/// or none, which is quicker told than worked out.
fn cold(t: f64, at: f64, spread: f64) -> f64 {
    match (t - at) / spread {
        x if x > 20.0 => 0.0,
        x if x < -20.0 => 1.0,
        x => 0.5 * (1.0 - x.tanh()),
    }
}

fn ramp(from: f64, to: f64, x: f64) -> f64 {
    let t = ((x - from) / (to - from)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_atmosphere::AtmoGrid;
    use geoforge_body::Archetype;
    use geoforge_core::key::Key;

    /// A test world: its body, and by latitude and longitude where it is land, how wet that is
    /// and what the currents bring; westerlies blow everywhere poleward of 25°.
    struct World {
        body: BodyContext,
        land: fn(f64, f64) -> bool,
        wet: f64,
        current: f64,
        /// Height of the land, m, and the air's cooling with height, °C/km.
        high: f64,
        lapse: f64,
    }

    /// One continent, 80° wide, in the northern westerlies.
    fn continent(lat: f64, lon: f64) -> bool {
        (30.0..72.0).contains(&lat) && (0.0..80.0).contains(&lon)
    }

    impl World {
        fn earth(land: fn(f64, f64) -> bool) -> Self {
            Self { body: Archetype::Earth.context(Key(1), "Earth"), land, wet: 0.7, current: 0.0, high: 0.0, lapse: 6.5 }
        }

        fn year(&self) -> (AtmoGrid, Year, Vec<f64>) {
            let g = AtmoGrid::new(4.0);
            let at = |i: usize| (g.lat(i / g.w), g.lon(i % g.w));
            let land: Vec<f64> = (0..g.len()).map(|i| f64::from(u8::from((self.land)(at(i).0, at(i).1)))).collect();
            let atmo = Atmo { g, wet: self.body.interior.has_surface_liquid_water(), elev: land.iter().map(|l| l * self.high).collect(), land };
            let radiation = Radiation::for_body(&self.body, 3.2, 0.0);
            let lats: Vec<f64> = (0..g.h).map(|y| g.lat(y)).collect();
            let (rows, _) = radiation.zonal_temperature(&lats);
            let balance: Vec<f64> = (0..g.len()).map(|i| rows[i / g.w]).collect();
            let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| if at(i).0.abs() > 25.0 { (0.8, 0.0) } else { (-0.6, 0.0) }).collect();
            let (currents, rain) = (vec![self.current; g.len()], vec![self.wet * WET_LAND_MM; g.len()]);
            let heat = YearHeat { body: &self.body, radiation: &radiation, atmo: &atmo, wind: [&wind, &wind], balance: &balance, currents: &currents, rain: [&rain, &rain], lapse: self.lapse };
            (g, year(&heat), balance)
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-001"))]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-002"))]
    fn interiors_swing_most_and_lee_shores_more_than_windward_ones() {
        let (g, year, _) = World::earth(continent).year();
        let land = |lon: f64| year.land.range[g.index(54.0, lon)];
        let sea = year.sea.range[g.index(54.0, -120.0)];
        assert!(land(50.0) > 2.0 * sea, "interior {:.1}, sea {sea:.1}", land(50.0));
        assert!(land(50.0) > land(2.0) + 4.0, "interior {:.1}, windward shore {:.1}", land(50.0), land(2.0));
        assert!(land(78.0) > land(2.0) + 3.0, "lee shore {:.1}, windward shore {:.1}", land(78.0), land(2.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-010"))]
    fn threads_do_not_change_the_temperatures() {
        let on = |threads: usize| rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| World::earth(continent).year().1);
        let (one, three) = (on(1), on(3));
        assert!(one.land.range == three.land.range && one.sea.range == three.sea.range);
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-003"))]
    fn no_seasons_no_swing() {
        let mut world = World::earth(continent);
        (world.body.irradiance.obliquity_deg, world.body.irradiance.eccentricity) = (0.0, 0.0);
        let (_, year, _) = world.year();
        // An ice edge may still be creeping a little; nothing else moves.
        let all: Vec<f64> = year.land.range.iter().chain(&year.sea.range).copied().collect();
        let (mean, most) = (all.iter().sum::<f64>() / all.len() as f64, all.iter().copied().fold(0.0, f64::max));
        assert!(mean < 0.1 && most < 1.5, "range {mean:.2} °C, at most {most:.2}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-004"))]
    fn dry_land_has_hotter_summers() {
        let summer = |wet: f64| {
            let (g, year, _) = World { wet, ..World::earth(continent) }.year();
            let i = g.index(34.0, 50.0);
            year.land.mean[i] + 0.5 * year.land.range[i]
        };
        assert!(summer(0.0) > summer(1.0) + 3.0, "dry {:.1} °C, wet {:.1} °C", summer(0.0), summer(1.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-011"))]
    fn snow_does_not_tip_a_high_plain_into_an_ice_age() {
        // A heavy world that hardly tilts: its air cools fast with height, and its high plains
        // stay near freezing all year.
        let inland = |high: f64| {
            let plain = |lat: f64, lon: f64| (-48.0..-16.0).contains(&lat) && (0.0..80.0).contains(&lon);
            let mut world = World { wet: 0.5, high, lapse: 10.2, ..World::earth(plain) };
            world.body.irradiance.obliquity_deg = 8.5;
            let (g, year, _) = world.year();
            year.land.mean[g.index(-32.0, 40.0)]
        };
        let (low, high) = (inland(0.0), inland(2300.0));
        assert!(high > low - 8.0, "at sea level the low plain has {low:.1} °C, the high one {high:.1} °C");
    }

    /// A place whose months swing by 30 °C keeps its snow all year where it averages −25 °C,
    /// loses it by early summer at −5 °C, and is bare in June and white in January.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-012"))]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-013"))]
    fn snow_piles_up_melts_and_where_it_lasts_is_ice() {
        let world = World::earth(|_, _| true);
        let g = AtmoGrid::new(8.0);
        let atmo = Atmo { g, wet: true, elev: vec![0.0; g.len()], land: vec![1.0; g.len()] };
        let (calm, none, rain) = (vec![(0.0, 0.0); g.len()], vec![0.0; g.len()], vec![200.0; g.len()]);
        let radiation = Radiation::for_body(&world.body, 3.2, 0.0);
        let heat = YearHeat { body: &world.body, radiation: &radiation, atmo: &atmo, wind: [&calm, &calm], balance: &none, currents: &none, rain: [&rain, &rain], lapse: 6.5 };
        let budget = Budget::new(&heat);
        let year = |mean: f64| {
            let on = |day: usize| mean - 15.0 * (std::f64::consts::TAU * day as f64 / STEPS as f64).cos();
            (0..2 * STEPS)
                .scan(0.0, |mm, day| {
                    *mm = budget.snowed(0, *mm, on(day));
                    Some(*mm)
                })
                .skip(STEPS)
                .collect::<Vec<f64>>()
        };
        let (ice, taiga) = (year(-25.0), year(-5.0));
        assert!(ice.iter().all(|mm| *mm > 5.0 * COVERS_MM), "ice melts");
        // Bitter ground begins under old snow, milder ground without.
        let bitter = YearHeat { balance: &vec![-30.0; g.len()], ..heat };
        assert!(Budget::new(&bitter).old_snow(0) > ice[0] && budget.old_snow(0) == 0.0, "old snow");
        assert!(taiga[15] > 2.0 * COVERS_MM && taiga[165] < 0.1 * COVERS_MM, "January {:.0} mm, June {:.0} mm", taiga[15], taiga[165]);
    }

    /// Land that is dry in one half of the year and wet in the other is hotter in the dry half
    /// than land with the same rain all year.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-014"))]
    fn a_dry_season_is_hot() {
        let world = World::earth(|_, _| true);
        let g = AtmoGrid::new(8.0);
        let atmo = Atmo { g, wet: true, elev: vec![0.0; g.len()], land: vec![1.0; g.len()] };
        let (calm, none) = (vec![(0.0, 0.0); g.len()], vec![0.0; g.len()]);
        let radiation = Radiation::for_body(&world.body, 3.2, 0.0);
        let balance = vec![25.0; g.len()];
        let gains = |rain: [f64; 2]| {
            let [a, b] = rain.map(|mm| vec![mm; g.len()]);
            let heat = YearHeat { body: &world.body, radiation: &radiation, atmo: &atmo, wind: [&calm, &calm], balance: &balance, currents: &none, rain: [&a, &b], lapse: 6.5 };
            let budget = Budget::new(&heat);
            let i = g.index(12.0, 0.0);
            [345, 165].map(|day| budget.land_part(i, &Day { sun: 400.0, wet: budget.wetness(i, Budget::soaked(day)) }, &mut [0.0; 3], 0.0, 0.0).1)
        };
        let (seasonal, even) = (gains([800.0, 0.0]), gains([400.0, 400.0]));
        assert!(seasonal[0] > even[0] + 5.0 && seasonal[1] < even[1] - 5.0, "with a dry season {seasonal:?} W/m², without {even:?}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-005"))]
    fn warm_currents_keep_a_polar_sea_open() {
        let coldest = |current: f64| {
            let (g, year, _) = World { current, ..World::earth(|_, _| false) }.year();
            let i = g.index(74.0, 0.0);
            year.sea.mean[i] - 0.5 * year.sea.range[i]
        };
        assert!(coldest(3.0) > coldest(0.0) + 5.0, "with a warm current {:.1} °C, without {:.1} °C", coldest(3.0), coldest(0.0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-006"))]
    fn melting_ice_keeps_the_polar_summer_from_passing_freezing() {
        let (g, year, _) = World::earth(continent).year();
        let i = g.index(86.0, 0.0);
        let (summer, winter) = (year.sea.mean[i] + 0.5 * year.sea.range[i], year.sea.mean[i] - 0.5 * year.sea.range[i]);
        assert!((-12.0..2.0).contains(&summer) && winter < -15.0, "summer {summer:.1} °C, winter {winter:.1} °C");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-007"))]
    fn thin_air_lets_the_seasons_swing_and_thick_air_none() {
        let range = |a: Archetype| {
            let (g, year, _) = World { body: a.context(Key(1), a.slug()), ..World::earth(|_, _| true) }.year();
            year.land.range[g.index(-50.0, 0.0)]
        };
        let (mars, venus) = (range(Archetype::Mars), range(Archetype::Venus));
        assert!(mars > 30.0 && venus < 2.0, "Mars {mars:.1} °C, Venus {venus:.2} °C");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-008"))]
    fn any_year_settles_and_longer_ones_swing_more() {
        let mut last = 0.0;
        for days in [5.0, 60.0, 365.0, 4000.0] {
            let mut world = World::earth(continent);
            world.body.irradiance.year_days = days;
            let (g, year, balance) = world.year();
            assert!(year.land.mean.iter().zip(&balance).all(|(t, b)| (t - b).abs() < 60.0), "a year of {days} days stays near the balance");
            let swing = year.land.range[g.index(54.0, 50.0)];
            assert!(swing > last, "a year of {days} days swings {swing:.1} °C, a shorter one {last:.1}");
            last = swing;
        }
    }
}
