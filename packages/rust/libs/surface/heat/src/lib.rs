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
const BLOCKED_KM: f64 = 8.0;
/// Heat stored: by the air (as a share of its column's), and by ground, dry ground, sea and sea
/// ice, as metres of water.
const AIR_STORE: f64 = 0.647;
const GROUND_STORE_M: f64 = 4.11;
const DRY_GROUND_STORE_M: f64 = 0.4;
const SEA_STORE_M: f64 = 64.5;
const ICE_STORE_M: f64 = 4.08;
/// Extra store of a sea half frozen over, m of water: freezing gives up heat and melting takes
/// it, which holds the polar summer near freezing while the ice lasts.
const MELT_STORE_M: f64 = 40.0;
/// Share of the open sea's store that a sea shut in by land has (it is shallow, and fresh on
/// top).
const SHUT_IN_STORE: f64 = 0.333;
/// Heat passed from ground warmer than the air, from ground colder than mild and than bitterly
/// cold air, and from open water, W/m²/K.
const STIRRED: f64 = 6.81;
const STILL_MILD: f64 = 15.1;
const STILL_COLD: f64 = 0.342;
const OPEN_WATER: f64 = 28.9;
/// Air temperatures between which the still air's exchange grows, °C.
const BITTER_C: f64 = -19.6;
const MILD_C: f64 = 15.9;
/// Damping of the air's temperature as a multiple of the body's own radiation's.
const DAMPING: f64 = 1.28;
/// Air column, as a share of Earth's, at which half the ground's warmth escapes straight to
/// space.
const CLEAR_COLUMN: f64 = 0.01;
/// Sunlight absorbed by the air rather than the ground.
const AIR_ABSORBS: f64 = 0.289;
/// Pull of the deep sea and its currents on open water, W/m²/K.
const SEA_HOLDS: f64 = 39.7;
/// Current (K above the balance) that keeps a sea open however cold the air, and the heat its
/// deep water brings up once the surface is at freezing, W/m²/K.
const KEEPS_OPEN_K: f64 = 2.0;
const WELLS_UP: f64 = 100.0;
/// Where between the air's and the surface's temperature the air at head height lies, over land
/// and over sea.
const NEAR_GROUND: f64 = 0.587;
const NEAR_SEA: f64 = 0.36;
/// Extra reflection of the whole planet's sunlight by its weather, of snow, of ice sheets and of
/// sea ice; and how much more open water and dry land absorb than the average.
///
/// With the open planet's 0.3, an ice sheet comes to 0.68, about what Antarctica shows from space:
/// whiter ones fit Earth no worse and freeze whole continents of other worlds.
const WEATHER: f64 = 0.0219;
const SNOW: f64 = 0.205;
const ICE_SHEET: f64 = 0.151;
const SEA_ICE: f64 = 0.349;
const DARK_SEA: f64 = 0.0361;
const CLEAR_SKY: f64 = 0.0304;
/// Ground temperature at which half of it is snowed over and the spread of that, °C, and the
/// wetness (see [`YearHeat::wet`]) that keeps cold ground covered.
const SNOW_C: f64 = 1.55;
const SNOW_SPREAD_C: f64 = 6.71;
const SNOW_NEEDS: f64 = 0.35;
/// The same for ice sheets, which need no snowfall to stay white.
const ICE_SHEET_C: f64 = -20.0;
const ICE_SHEET_SPREAD_C: f64 = 6.0;
/// … and those that last: where the year's warmest month stays below this, °C.
const LASTS_C: f64 = -14.0;
const LASTS_SPREAD_C: f64 = 3.0;
/// How much more heat wet ground gives up than dry (by evaporation).
const EVAPORATION: f64 = 3.41;
/// Warmth broad high ground gives the thin air over it, W/m² per km, where no ice sheet lies.
const HIGH_GROUND: f64 = 27.7;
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
    /// How wet the land is, 0 (desert) to 1 (900 mm of rain a year or more).
    pub wet: &'a [f64],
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
        stores.lasting = budget.lasting(&months[0]);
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
    /// How much of an ice sheet outlasted last year's warmest month on each cell's land (0–1).
    lasting: Vec<f64>,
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
        Self { flow: Flow::new(b, &air, 0.0), land: air.clone(), sea: b.water.clone(), lasting: air.clone(), air }
    }

    fn step(&mut self, b: &Budget<'_>, day: usize) {
        let g = &b.heat.atmo.g;
        self.flow.carry(&mut self.air);
        let air_store = AIR_STORE * b.column * EARTH_COLUMN_J / b.dt;
        let rows = ROWS * g.w;
        let lasting = &self.lasting;
        self.air.par_chunks_mut(rows).zip(self.land.par_chunks_mut(rows)).zip(self.sea.par_chunks_mut(rows)).enumerate().for_each(|(k, ((air, land), sea))| {
            for (i, ((air, land), sea)) in (k * rows..).zip(air.iter_mut().zip(land).zip(sea)) {
                let sun = b.sun[day * g.h + i / g.w];
                let (on_land, land_sun) = b.land_part(i, (sun, lasting[i]), *land, *air);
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
        });
    }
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
    /// Reflection of open ground.
    open: f64,
    /// °C per km.
    lapse: f64,
    land: Vec<f64>,
    height_km: Vec<f64>,
    wet: Vec<f64>,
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
            absorbed: (0..g.len()).map(|i| if seasonal { annual[i / g.w] * (1.0 - r.albedo(heat.balance[i]) - WEATHER) } else { 0.0 }).collect(),
            open: r.albedo(1000.0) + WEATHER,
            lapse: heat.lapse,
            land: a.land.clone(),
            wet: heat.wet.iter().map(|w| w.clamp(0.0, 1.0)).collect(),
            water: heat.currents.iter().zip(&balance).map(|(c, b)| *c + (FREEZES_C - b).max(0.0)).collect(),
            kept: heat.currents.iter().map(|c| (*c / KEEPS_OPEN_K).clamp(0.0, 1.0)).collect(),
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

    /// How much of an ice sheet lasts the year on each cell's land, from its months.
    fn lasting(&self, land: &Sums) -> Vec<f64> {
        let days = days_in_months();
        let warmest = |sums: &[f64; 12]| sums.iter().zip(days).map(|(sum, n)| sum / n).fold(f64::NEG_INFINITY, f64::max);
        let ground = |i: usize| self.balance[i] + warmest(&land[i]) - self.lapse * self.height_km[i];
        (0..self.n).map(|i| if self.wet_world { cold(ground(i), LASTS_C, LASTS_SPREAD_C) } else { 0.0 }).collect()
    }

    /// Snow (0–1) on ground at `t` °C, `wet`, where so much of an ice sheet is `lasting`; and how
    /// much of a sheet it is.
    fn snow(&self, t: f64, wet: f64, lasting: f64) -> (f64, f64) {
        if !self.wet_world {
            return (0.0, 0.0);
        }
        let sheet = cold(t, ICE_SHEET_C, ICE_SHEET_SPREAD_C).max(lasting);
        ((cold(t, SNOW_C, SNOW_SPREAD_C) * (wet / SNOW_NEEDS).min(1.0)).max(sheet), sheet)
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

    /// The land of cell `i` under sunlight `sun`, with so much of a `lasting` ice sheet, `was` K
    /// above the balance, and the sunlight it takes in beyond the balance's.
    fn land_part(&self, i: usize, (sun, lasting): (f64, f64), was: f64, air: f64) -> (Surface, f64) {
        let (wet, up) = (self.wet[i], self.height_km[i]);
        let (snow, sheet) = self.snow(self.balance[i] + was - self.lapse * up, wet, lasting);
        let (bare, high) = if self.wet_world { (1.0 - snow, up * (1.0 - sheet)) } else { (0.0, 0.0) };
        let gained = sun * (1.0 - self.open - SNOW * snow - ICE_SHEET * sheet + CLEAR_SKY * (1.0 - wet) * bare) - self.absorbed[i] + HIGH_GROUND * high;
        let passes = self.passed(was - air, self.still(self.balance[i] + air), STIRRED * (1.0 + EVAPORATION * wet * bare));
        let store = if self.wet_world { GROUND_STORE_M } else { DRY_GROUND_STORE_M };
        (Surface::new(store * WATER_J / self.dt, was, (1.0 - AIR_ABSORBS) * gained, passes, self.ground_damping), gained)
    }

    /// The same for the cell's sea.
    fn sea_part(&self, i: usize, sun: f64, was: f64, air: f64) -> (Surface, f64) {
        let freezing = 1.0 - ramp(FROZEN_C, FREEZES_C, self.balance[i] + was);
        let ice = freezing * (1.0 - self.kept[i]);
        let water = 1.0 - ice;
        let gained = sun * (1.0 - self.open - SEA_ICE * ice + DARK_SEA * water) - self.absorbed[i];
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
            let (currents, wet) = (vec![self.current; g.len()], vec![self.wet; g.len()]);
            let heat = YearHeat { body: &self.body, radiation: &radiation, atmo: &atmo, wind: [&wind, &wind], balance: &balance, currents: &currents, wet: &wet, lapse: self.lapse };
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

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HEAT-BUDGET-012"))]
    fn an_ice_sheet_outlasts_a_mild_spell() {
        let world = World::earth(|_, _| true);
        let g = AtmoGrid::new(4.0);
        let atmo = Atmo { g, wet: true, elev: vec![3000.0; g.len()], land: vec![1.0; g.len()] };
        let (_, _, balance) = world.year();
        let still = vec![(0.0, 0.0); g.len()];
        let heat = YearHeat {
            body: &world.body,
            radiation: &Radiation::for_body(&world.body, 3.2, 0.0),
            atmo: &atmo,
            wind: [&still, &still],
            balance: &balance,
            currents: &vec![0.0; g.len()],
            wet: &vec![0.1; g.len()],
            lapse: 6.5,
        };
        let budget = Budget::new(&heat);
        // Each month as warm as `t` on the ground at the pole.
        let i = g.index(-86.0, 0.0);
        let lasting = |t: f64| {
            let days = days_in_months();
            let mut months = vec![[0.0; 12]; g.len()];
            months[i] = days.map(|n| n * (t + 6.5 * 3.0 - balance[i]));
            budget.lasting(&months)[i]
        };
        let (deep, mild) = (lasting(-28.0), lasting(5.0));
        assert!(deep > 0.99 && mild < 0.01, "after a warmest month of −28 °C {deep:.2}, of 5 °C {mild:.2}");
        let sheet = |lasting: f64| budget.snow(-8.0, 0.1, lasting).1;
        assert!(sheet(deep) > 0.99 && sheet(mild) < 0.05, "at −8 °C {:.2} of the sheet stays, {:.2} without one", sheet(deep), sheet(mild));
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
