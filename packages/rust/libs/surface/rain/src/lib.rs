//! The air's water through the year: a closed budget.
//!
//! Vapour leaves one cell only by entering the next, so what the winds bring together piles up
//! and rains, what they spread out dries, and no water is made or lost on the way. Each step
//! moves the vapour along the season's wind, mixes it across the storm tracks, rains out what
//! the column holds beyond its threshold, and adds what the surface evaporates: the sea by the
//! bulk formula, land from its soil water. The seasons pass smoothly between the solstices.
//!
//! The constants were fitted to Earth's rain on observed and modelled winds together, on half
//! the globe's longitudes, and checked on the other half (`docs/V2_REALISM.md`).

use geoforge_atmosphere::transport::carry;
use geoforge_atmosphere::{Atmo, AtmoGrid, Season, TRADE_WIND_M_S};
use geoforge_surface_common::easing::smoothstep;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Saturation column water (precipitable water at saturation), mm, from temperature.
#[must_use]
pub fn w_sat(t: f64) -> f64 {
    (55.0 * (0.064 * (t - 27.0)).exp()).clamp(0.2, 90.0)
}

/// The column's water travels at this share of the low-level wind.
const WIND_SHARE: f64 = 0.779;
/// … and across latitudes, inside the tropical cells, at this share of that: their return flow
/// aloft carries some back.
const MERIDIONAL_SHARE: f64 = 0.724;
/// How far either side of the cells' edge, in degrees, that return flow fades out.
const CELL_EDGE_DEG: f64 = 7.5;
/// Days a column takes to rain out what it holds beyond its threshold.
const RAIN_DAYS: f64 = 2.88;
/// Water a still column holds before it rains, as a share of saturation; less in the storm
/// tracks (whose fronts lift part of it) and over land (heated from below).
const RAIN_FROM: f64 = 0.675;
const RAIN_FROM_STORMS: f64 = 0.25;
const RAIN_FROM_LAND: f64 = 0.118;
/// How much slower fronts rain out the excess than convection does.
const STORM_SLOWING: f64 = 0.255;
/// Spread of humidity within a cell and over the days, as a share of saturation: the threshold
/// is met that far below it now and then (a desert's rare storms).
const HUMIDITY_SPREAD: f64 = 0.406;
/// Rain falling through dry air evaporates on the way: none lands from a column less full than
/// the first share of saturation, all of it from one fuller than the second.
const NONE_LANDS: f32 = 0.256;
const ALL_LANDS: f32 = 0.824;
/// How much faster rising air rains, as a power of the rising air's multiplier.
const RISING_RATE: f64 = 3.92;
/// Share of the ground's seasonal swing the air column follows when its capacity for vapour
/// is reckoned.
const COLUMN_SWING: f64 = 0.567;
/// How far the tropics' even upper air, rather than the ground's own temperature, sets the
/// rain threshold (gravity waves smooth it out where the planet's turning is weak).
const EVEN_TROPICS: f64 = 0.477;
/// Eddy mixing of vapour in the tropics and in the storm tracks, m²/s.
const MIXING_TROPICS: f64 = 1.46e6;
const MIXING_STORMS: f64 = 3.62e6;
/// Poleward temperature gradients (°C per 111 km) from which storm tracks form, and at which
/// they are at full strength.
const STORMS_FROM: f64 = 0.168;
const STORMS_FULL: f64 = 1.45;
/// Bulk transfer coefficient for evaporation over the sea (Large & Yeager: 1.2–1.4 × 10⁻³ at
/// 10 m; the wind here is the stronger one above).
const BULK_TRANSFER: f64 = 1.42e-3;
/// Scale height of water vapour in still air, m.
const VAPOUR_SCALE_HEIGHT_M: f64 = 2200.0;
/// … and over rising ground, m: broad uplands lift the moist layer with them.
const OVER_GROUND_M: f64 = 3750.0;
/// Gusts keep the sea evaporating where the mean wind is calm, m/s.
const GUST_M_S: f64 = 6.18;
/// Extra rain-out of air climbing one vapour scale height.
const OROGRAPHIC_GAIN: f64 = 0.217;
/// Soil water a place can hold, mm, and the share of rain that runs off at once.
const SOIL_MM: f64 = 180.0;
const RUNOFF_SHARE: f64 = 0.259;
/// Evaporative demand, mm a day per °C (Holdridge's 58.9 mm a year).
const DEMAND_MM: f64 = 58.9 * 0.898 / 365.0;
/// Weights of what makes the air rise or sink, on the logarithm of each multiplier: the
/// season's cells and storm tracks, warm or cold water, and the sinking
/// west of a monsoon.
const RISE_CELLS: f64 = 0.317;
const RISE_SEA: f64 = 0.081;
const RISE_MONSOON: f64 = 0.438;

/// How strongly the sinking west of a monsoon ([`Season::descent`]) cuts the rain-out.
const MONSOON_DESCENT: f64 = 1.5;
/// Extra frontal rain-out over subpolar oceans poleward of the storm track.
const SUBPOLAR_SEA_FRONTS: f64 = 0.15;
/// How far inland storms coming off the sea reach, km (an e-folding distance along the wind).
const STORM_REACH_KM: f64 = 1000.0;

/// How strongly the air rises (positive) or sinks, per atmosphere cell, as a logarithm:
/// - the season's cells and ITCZ (their sink and ascent dialled back, because the winds' own
///   convergence does part of it);
/// - tropical warm-SST convective enhancement and cold-water stabilization;
/// - the storm tracks (fading inland) and stronger frontal weather over subpolar oceans.
fn rising(a: &Atmo, wind: &[(f64, f64)], season: &Season, sst_air: &[f64], radius_km: f64) -> Vec<f64> {
    let g = &a.g;
    let ashore = carry(a, wind, STORM_REACH_KM, radius_km, &vec![1.0; g.len()]);
    (0..g.len())
        .map(|i| {
            let (x, lat) = (i % g.w, g.lat(i / g.w));
            let trop = (-(lat / 25.0).powi(2)).exp();
            let sea_here = (sst_air[i] / 3.5).clamp(-1.0, 0.5) * trop + sst_air[i].min(0.0) / 2.5;
            let inland = a.land[i] * (1.0 - ashore[i]).max(0.0);
            let base = season.convergence(x, lat, a.land[i], inland);
            // Dial back the prescribed Hadley sink (more over sea, where divergence already dries
            // the subtropics) and tropical ITCZ excess so they do not double-count wind divergence.
            let trop_itcz = (-(lat / 18.0).powi(2)).exp();
            let sink_keep = 0.45 + 0.25 * a.land[i];
            let adj_base = if base < 1.0 { 1.0 - sink_keep * (1.0 - base) } else { 1.0 + (1.0 - 0.45 * trop_itcz) * (base - 1.0) };
            let subpolar_boost = if season.cells.jets > 0 && lat.abs() > season.cells.hadley + 12.0 {
                SUBPOLAR_SEA_FRONTS * (1.0 - a.land[i]) * (season.cells.storminess(lat) - season.cells.storm_track(lat)).max(0.0) / 0.5
            } else {
                0.0
            };
            let sinking = season.descent.get(i).map_or(0.0, |d| MONSOON_DESCENT * d);
            RISE_CELLS * (adj_base + subpolar_boost).max(0.2).ln() + RISE_SEA * sea_here - RISE_MONSOON * sinking
        })
        .collect()
}

/// What the year's water budget reads: the northern-summer and northern-winter solstices' winds
/// (in units of [`TRADE_WIND_M_S`]), seasons and ground temperatures.
pub struct YearAir<'a> {
    pub atmo: &'a Atmo,
    pub wind: [&'a [(f64, f64)]; 2],
    pub seasons: &'a [Season; 2],
    /// °C, per cell.
    pub temp: [&'a [f64]; 2],
    /// Air warmed or chilled by the sea's currents, K.
    pub sst_air: &'a [f64],
    /// Cooling with height, °C/km.
    pub lapse: f64,
    pub radius_km: f64,
    pub year_days: f64,
}

/// A year's rain, mm/yr at the rate of the northern-summer and northern-winter half-years.
pub struct Year {
    pub rain: [Vec<f64>; 2],
}

/// Share of the wind across `lat` that carries water there, for tropical cells that end at
/// `hadley` degrees: beyond them no overturning brings it back.
fn across_share(lat: f64, hadley: f64) -> f64 {
    MERIDIONAL_SHARE + (1.0 - MERIDIONAL_SHARE) * smoothstep(hadley - CELL_EDGE_DEG, hadley + CELL_EDGE_DEG, lat.abs())
}

/// Cells of margin round the budget's arrays: columns wrap, rows end at the poles.
const MARGIN: usize = 2;

/// The budget's arrays: the atmosphere grid with a margin, single precision.
#[derive(Clone, Copy)]
struct Frame {
    g: AtmoGrid,
    q: usize,
}

impl Frame {
    fn new(g: AtmoGrid) -> Self {
        Self { g, q: g.w + 2 * MARGIN }
    }
    fn at(self, y: usize, x: usize) -> usize {
        (y + MARGIN) * self.q + x + MARGIN
    }
    /// Row `r` of `a`, counted with the margin.
    fn row(self, a: &[f32], r: usize) -> &[f32] {
        &a[r * self.q..][..self.q]
    }
    fn zeros(self) -> Vec<f32> {
        vec![0.0; (self.g.h + 2 * MARGIN) * self.q]
    }
    /// Fill from a function of (row, column), margins included.
    fn fill(self, f: impl Fn(usize, usize) -> f64 + Sync) -> Vec<f32> {
        let mut out = self.zeros();
        out.par_chunks_mut(self.q).enumerate().skip(MARGIN).take(self.g.h).for_each(|(r, row)| {
            for x in 0..self.g.w {
                row[x + MARGIN] = f(r - MARGIN, x) as f32;
            }
        });
        self.wrap(&mut out);
        out
    }
    /// The rows of `a` within its margins, [`ROWS`] at a time.
    fn blocks(self, a: &mut [f32]) -> rayon::slice::ChunksMut<'_, f32> {
        a[MARGIN * self.q..(self.g.h + MARGIN) * self.q].par_chunks_mut(ROWS * self.q)
    }
    /// Copy the edges into the margins.
    fn wrap(self, a: &mut [f32]) {
        let (w, h, q) = (self.g.w, self.g.h, self.q);
        for row in a.chunks_mut(q).skip(MARGIN).take(h) {
            row.copy_within(w..w + MARGIN, 0);
            row.copy_within(MARGIN..2 * MARGIN, w + MARGIN);
        }
        for k in 0..MARGIN {
            a.copy_within(MARGIN * q..(MARGIN + 1) * q, k * q);
            a.copy_within((h + MARGIN - 1) * q..(h + MARGIN) * q, (h + MARGIN + k) * q);
        }
    }
}

/// Cells taken at once, as the processor's registers do.
const LANE: usize = 8;

/// The `L` values of `a` from `x`.
fn lane<const L: usize>(a: &[f32], x: usize) -> [f32; L] {
    let mut out = [0.0; L];
    out.copy_from_slice(&a[x..x + L]);
    out
}

/// Do `n` cells, [`LANE`] at a time and what is left over one by one.
macro_rules! lanes {
    ($n:expr, |$x:ident, $l:ident| $body:block) => {{
        let whole = $n - $n % LANE;
        let mut $x = 0;
        while $x < whole {
            const $l: usize = LANE;
            $body
            $x += LANE;
        }
        while $x < $n {
            const $l: usize = 1;
            $body
            $x += 1;
        }
    }};
}

/// Rows worked on together, by one of the processor's cores.
const ROWS: usize = 32;

/// Turn `from`, `lines` rows of `along` values starting every `from.1`, on its side into `to`,
/// whose rows start every `to.1`: a small square at a time, which keeps to the processor's
/// cache and registers.
fn turn(from: (&[f32], usize), to: (&mut [f32], usize), (lines, along): (usize, usize)) {
    const SIDE: usize = 8;
    let ((from, every), (to, apart)) = (from, to);
    let (whole, across) = (lines - lines % SIDE, along - along % SIDE);
    let mut square = [[0.0f32; SIDE]; SIDE];
    for y0 in (0..whole).step_by(SIDE) {
        for x0 in (0..across).step_by(SIDE) {
            for (k, row) in square.iter_mut().enumerate() {
                row.copy_from_slice(&from[(y0 + k) * every + x0..][..SIDE]);
            }
            for k in 0..SIDE {
                let side: [f32; SIDE] = std::array::from_fn(|y| square[y][k]);
                to[(x0 + k) * apart + y0..][..SIDE].copy_from_slice(&side);
            }
        }
        for x in across..along {
            (y0..y0 + SIDE).for_each(|y| to[x * apart + y] = from[y * every + x]);
        }
    }
    for y in whole..lines {
        (0..along).for_each(|x| to[x * apart + y] = from[y * every + x]);
    }
}

/// One over each value (0 where there is none).
fn per(a: &[f32]) -> Vec<f32> {
    a.iter().map(|v| if *v > 0.0 { 1.0 / v } else { 0.0 }).collect()
}

/// Lengths and steps of the grid on a body.
struct Steps {
    /// Seconds a step, and steps a year.
    dt: f64,
    per_year: usize,
    spin_up: usize,
    record: usize,
    /// Metres between rows, and the cosines at each row's centre and northern edge.
    dy: f64,
    centre: Vec<f64>,
    edge: Vec<f64>,
}

impl Steps {
    fn new(g: &AtmoGrid, radius_km: f64, year_days: f64) -> Self {
        let dt = 1800.0 * g.res * radius_km / 6371.0;
        // A year longer than two of Earth's changes the seasons no more; many short ones are
        // needed before the soil settles.
        let days = year_days.clamp(20.0, 730.0);
        let per_year = (days * 86_400.0 / dt).round().max(1.0) as usize;
        let edge = (0..=g.h).map(|y| if y == 0 || y == g.h { 0.0 } else { (90.0 - y as f64 * g.res).to_radians().cos() }).collect();
        let spin_up = (365.0 / days).ceil() as usize;
        Self { dt, per_year, spin_up, record: (60.0 / days).ceil() as usize, dy: g.res.to_radians() * radius_km * 1000.0, centre: (0..g.h).map(|y| g.lat(y).to_radians().cos()).collect(), edge }
    }
    /// Metres between columns, no less than at 72° so that the polar rows stay stable.
    fn dx(&self, y: usize) -> f64 {
        self.dy * self.centre[y].max(0.3)
    }
}

/// What a few days share: how the vapour moves and what rains and evaporates.
struct Weather {
    /// Share of a cell carried east (over its western edge) and north (over its northern
    /// edge) in a step.
    east: Vec<f32>,
    north: Vec<f32>,
    /// Mixing along each row, and between the rows.
    along: Vec<Rings>,
    across: Ladder,
    /// Rain: the threshold, its spread, and the share of the excess that falls in a step.
    from: Vec<f32>,
    spread: Vec<f32>,
    per_spread: Vec<f32>,
    rate: Vec<f32>,
    /// Evaporation: saturation, the sea's share of the deficit and land's demand in a step, mm.
    full: Vec<f32>,
    per_full: Vec<f32>,
    sea: Vec<f32>,
    demand: Vec<f32>,
}

/// The parts of the budget that do not change with the seasons.
struct Budget<'a> {
    air: &'a YearAir<'a>,
    f: Frame,
    steps: Steps,
    /// Rising air at each solstice.
    rise: [Vec<f64>; 2],
    /// Share of the vapour column above the ground.
    column: Vec<f32>,
    per_column: Vec<f32>,
    land: Vec<f32>,
}

impl<'a> Budget<'a> {
    fn new(air: &'a YearAir<'a>) -> Self {
        let (a, g) = (air.atmo, air.atmo.g);
        let f = Frame::new(g);
        let column = f.fill(|y, x| (-a.elev[y * g.w + x].max(0.0) / OVER_GROUND_M).exp());
        Self {
            air,
            f,
            steps: Steps::new(&g, air.radius_km, air.year_days),
            rise: [0, 1].map(|k| rising(a, air.wind[k], &air.seasons[k], air.sst_air, air.radius_km)),
            per_column: per(&column),
            column,
            land: f.fill(|y, x| a.land[y * g.w + x]),
        }
    }

    /// Storm tracks (0–1): where the sea-level temperature falls steeply toward the pole, on a
    /// world that turns fast enough to have them.
    fn storms(&self, sea_level: &[f64]) -> Vec<f64> {
        let g = &self.f.g;
        if self.air.seasons[0].cells.jets == 0 {
            return vec![0.0; g.len()];
        }
        let rows = (6.0 / g.res).round() as usize;
        let smooth = g.blur(sea_level, (4.0 / g.res).round() as usize);
        let tropics = self.air.seasons[0].cells.hadley / 30.0;
        let raw: Vec<f64> = (0..g.len())
            .map(|i| {
                let (y, x) = (i / g.w, i % g.w);
                let (n, s) = (y.saturating_sub(rows), (y + rows).min(g.h - 1));
                let slope = (smooth[n * g.w + x] - smooth[s * g.w + x]).abs() / ((s - n) as f64 * g.res) * 6371.0 / self.air.radius_km;
                smoothstep(STORMS_FROM, STORMS_FULL, slope) * smoothstep(12.0 * tropics, 25.0 * tropics, g.lat(y).abs())
            })
            .collect();
        let half = (4.0 / g.res).round() as usize;
        (0..g.len())
            .map(|i| {
                let (y, x) = (i / g.w, i % g.w);
                let (n, s) = (y.saturating_sub(half), (y + half).min(g.h - 1));
                (n..=s).map(|r| raw[r * g.w + x]).sum::<f64>() / (s - n + 1) as f64
            })
            .collect()
    }

    /// The weather when the northern summer is `summer` (0–1) under way.
    fn weather(&self, summer: f64) -> Weather {
        let (air, f, a) = (self.air, self.f, self.air.atmo);
        let g = f.g;
        let mix = |v: [&[f64]; 2], i: usize| summer * v[0][i] + (1.0 - summer) * v[1][i];
        let ground: Vec<f64> = (0..g.len()).map(|i| mix(air.temp, i)).collect();
        let up = |i: usize| air.lapse * a.elev[i].max(0.0) / 1000.0;
        let sea_level: Vec<f64> = (0..g.len()).map(|i| ground[i] + up(i)).collect();
        let storms = self.storms(&sea_level);
        let tropics = air.seasons[0].cells.hadley / 30.0;
        let (sum, n) = (0..g.len()).filter(|&i| g.lat(i / g.w).abs() < 22.0 * tropics).fold((0.0, 0.0), |(s, n), i| (s + sea_level[i] * self.steps.centre[i / g.w], n + self.steps.centre[i / g.w]));
        let aloft = if n > 0.0 { sum / n } else { 0.0 };
        let wind: Vec<(f64, f64)> = (0..g.len())
            .map(|i| (TRADE_WIND_M_S * (summer * air.wind[0][i].0 + (1.0 - summer) * air.wind[1][i].0), TRADE_WIND_M_S * (summer * air.wind[0][i].1 + (1.0 - summer) * air.wind[1][i].1)))
            .collect();
        let column = |i: usize| w_sat(0.5 * (air.temp[0][i] + air.temp[1][i]) * (1.0 - COLUMN_SWING) + COLUMN_SWING * ground[i]);
        let id = |y: usize, x: usize| y * g.w + x;
        let west = |y: usize, x: usize| id(y, (x + g.w - 1) % g.w);
        let dt = self.steps.dt;
        let thin = |i: usize, j: usize| f64::from(self.column[f.at(i / g.w, i % g.w)].min(self.column[f.at(j / g.w, j % g.w)]));
        let mixing = |i: usize, j: usize, d: f64| (MIXING_TROPICS + (MIXING_STORMS - MIXING_TROPICS) * 0.5 * (storms[i] + storms[j])) * dt / (d * d);
        let (full, spread) = (f.fill(|y, x| column(id(y, x))), f.fill(|y, x| HUMIDITY_SPREAD * column(id(y, x))));
        Weather {
            east: f.fill(|y, x| {
                let (i, j) = (id(y, x), west(y, x));
                thin(i, j) * (WIND_SHARE * 0.5 * (wind[i].0 + wind[j].0) * dt / self.steps.dx(y)).clamp(-0.35, 0.35)
            }),
            north: f.fill(|y, x| {
                let (i, j) = (id(y, x), id(y.saturating_sub(1), x));
                self.steps.edge[y]
                    * thin(i, j)
                    * (WIND_SHARE * across_share(g.lat(y) + 0.5 * g.res, air.seasons[0].cells.hadley) * 0.5 * (wind[i].1 + wind[j].1) * dt / self.steps.dy).clamp(-0.35, 0.35)
            }),
            along: (0..g.h)
                .into_par_iter()
                .map(|y| {
                    let dx = self.steps.dy * self.steps.centre[y];
                    let over: Vec<f64> = (0..g.w).map(|x| thin(id(y, x), west(y, x)) * mixing(id(y, x), west(y, x), dx)).collect();
                    let column: Vec<f64> = (0..g.w).map(|x| f64::from(self.column[f.at(y, x)])).collect();
                    (column, over)
                })
                .collect::<Vec<_>>()
                .chunks(ROWS)
                .map(Rings::new)
                .collect(),
            across: Ladder::new(
                f,
                f.fill(|y, x| f64::from(self.column[f.at(y, x)]) * self.steps.centre[y]),
                f.fill(|y, x| {
                    let (i, j) = (id(y, x), id(y.saturating_sub(1), x));
                    self.steps.edge[y] * thin(i, j) * mixing(i, j, self.steps.dy)
                }),
            ),
            from: f.fill(|y, x| {
                let i = id(y, x);
                let even = EVEN_TROPICS * (1.0 - smoothstep(12.0 * tropics, 30.0 * tropics, g.lat(y).abs()));
                let here = 0.5 * (air.temp[0][i] + air.temp[1][i]) * (1.0 - COLUMN_SWING) + COLUMN_SWING * ground[i];
                let share = RAIN_FROM - RAIN_FROM_STORMS * storms[i] - RAIN_FROM_LAND * a.land[i] - mix([&self.rise[0], &self.rise[1]], i);
                w_sat((1.0 - even) * here + even * (aloft - up(i))) * share.clamp(0.1, 1.1)
            }),
            per_spread: per(&spread),
            spread,
            rate: f.fill(|y, x| {
                let i = id(y, x);
                let k = (1.0 - STORM_SLOWING * storms[i]) * (RISING_RATE * mix([&self.rise[0], &self.rise[1]], i)).exp() / (RAIN_DAYS * 86_400.0)
                    + self.climb(i, wind[i]) * OROGRAPHIC_GAIN / VAPOUR_SCALE_HEIGHT_M;
                k * dt / (1.0 + k * dt)
            }),
            per_full: per(&full),
            full,
            sea: f.fill(|y, x| {
                let i = id(y, x);
                let speed = wind[i].0.hypot(wind[i].1).hypot(GUST_M_S);
                (1.0 - a.land[i]) * BULK_TRANSFER * speed / VAPOUR_SCALE_HEIGHT_M * dt * if ground[i] < -3.0 { 0.1 } else { 1.0 }
            }),
            demand: f.fill(|y, x| DEMAND_MM * ground[id(y, x)].clamp(0.0, 32.0) * dt / 86_400.0),
        }
    }

    /// How fast the wind `(u, v)` climbs at cell `i`, m/s (0 when it descends).
    fn climb(&self, i: usize, (u, v): (f64, f64)) -> f64 {
        let (g, z) = (self.f.g, &self.air.atmo.elev);
        let (y, x) = (i / g.w, i % g.w);
        let (w, e) = (y * g.w + (x + g.w - 1) % g.w, y * g.w + (x + 1) % g.w);
        let (n, s) = (y.saturating_sub(1) * g.w + x, (y + 1).min(g.h - 1) * g.w + x);
        let dx = if u > 0.0 { z[i] - z[w] } else { z[e] - z[i] };
        let dy = if v > 0.0 { z[i] - z[s] } else { z[n] - z[i] };
        (u * dx / self.steps.dx(y) + v * dy / self.steps.dy).max(0.0)
    }
}

/// Mixing round every latitude circle, solved for the end of the step rather than its start, so
/// it stays stable however strong the storms' eddies are against the narrow cells of high
/// latitudes. Cell `x` ends with `v[x]`, where `column[x] v[x] + over[x] (v[x] − v[x − 1]) −
/// over[x + 1] (v[x + 1] − v[x])` is the water it began with: a tridiagonal ring, factored once
/// and closed by Sherman and Morrison's correction. The rings are solved side by side, their
/// arrays a column of the grid at a time.
struct Rings {
    /// Rows, and cells round each.
    h: usize,
    w: usize,
    /// Mixing over each cell's western edge, and the factors of the elimination.
    over: Vec<f32>,
    pivot: Vec<f32>,
    next: Vec<f32>,
    /// The correction that joins the last cell to the first, and by row its weight and scale.
    join: Vec<f32>,
    weight: Vec<f32>,
    scale: Vec<f32>,
}

impl Rings {
    /// From each row's columns and mixing over their western edges.
    fn new(rows: &[(Vec<f64>, Vec<f64>)]) -> Self {
        let (h, w) = (rows.len(), rows[0].0.len());
        let blank = || vec![0.0f32; h * w];
        let mut rings = Self { h, w, over: blank(), pivot: blank(), next: blank(), join: blank(), weight: vec![0.0; h], scale: vec![0.0; h] };
        for (y, (column, over)) in rows.iter().enumerate() {
            let total = |x: usize| column[x] + over[x] + over[(x + 1) % w];
            let corner = -over[0];
            let lead = -total(0);
            let mut last = 0.0;
            for x in 0..w {
                let end = if x == 0 { -lead } else { 0.0 } - if x == w - 1 { corner * corner / lead } else { 0.0 };
                let below = if x > 0 { -over[x] * last } else { 0.0 };
                let pivot = 1.0 / (total(x) + end - below);
                last = if x < w - 1 { -over[x + 1] * pivot } else { 0.0 };
                (rings.over[x * h + y], rings.pivot[x * h + y], rings.next[x * h + y]) = (over[x] as f32, pivot as f32, last as f32);
            }
            rings.weight[y] = (corner / lead) as f32;
            (rings.join[y], rings.join[(w - 1) * h + y]) = (lead as f32, corner as f32);
        }
        let mut join = std::mem::take(&mut rings.join);
        rings.sweep(&mut join);
        for y in 0..h {
            rings.scale[y] = 1.0 / (1.0 + join[y] + rings.weight[y] * join[(w - 1) * h + y]);
        }
        // What reaches a cell hardly at all reaches it not at all: numbers that small are slow.
        join.iter_mut().filter(|j| j.abs() < 1e-12).for_each(|j| *j = 0.0);
        rings.join = join;
        rings
    }

    /// Solve the open chains in place.
    fn sweep(&self, v: &mut [f32]) {
        let h = self.h;
        v[..h].iter_mut().zip(&self.pivot[..h]).for_each(|(v, p)| *v *= p);
        for x in 1..self.w {
            let (done, rest) = v.split_at_mut(x * h);
            let (last, here) = (&done[(x - 1) * h..], &mut rest[..h]);
            for (((v, last), over), pivot) in here.iter_mut().zip(last).zip(&self.over[x * h..]).zip(&self.pivot[x * h..]) {
                *v = (*v + *over * last) * *pivot;
            }
        }
        for x in (0..self.w - 1).rev() {
            let (here, after) = v[x * h..].split_at_mut(h);
            for ((v, after), next) in here.iter_mut().zip(&after[..h]).zip(&self.next[x * h..]) {
                *v -= *next * after;
            }
        }
    }

    /// From the water in each cell to its vapour after mixing.
    fn mix(&self, v: &mut [f32]) {
        self.sweep(v);
        let h = self.h;
        let last = (self.w - 1) * h;
        let k: Vec<f32> = (0..h).map(|y| (v[y] + self.weight[y] * v[last + y]) * self.scale[y]).collect();
        for (v, join) in v.chunks_exact_mut(h).zip(self.join.chunks_exact(h)) {
            for ((v, join), k) in v.iter_mut().zip(join).zip(&k) {
                *v -= k * join;
            }
        }
    }
}

/// The same between the rows: an open chain from pole to pole, the water in each cell counted
/// with the cell's width (its cosine), whole rows at a time.
struct Ladder {
    /// Mixing over each cell's northern edge, and the factors of the elimination.
    over: Vec<f32>,
    pivot: Vec<f32>,
    next: Vec<f32>,
}

impl Ladder {
    fn new(f: Frame, holds: Vec<f32>, over: Vec<f32>) -> Self {
        let (mut pivot, mut next, q) = (f.zeros(), f.zeros(), f.q);
        for i in f.at(0, 0)..f.at(f.g.h - 1, f.g.w) {
            let below = if i + q < f.at(f.g.h, 0) { over[i + q] } else { 0.0 };
            let d = holds[i] + over[i] + below + over[i] * next[i - q];
            if d > 0.0 {
                (pivot[i], next[i]) = (1.0 / d, -below / d);
            }
        }
        Self { over, pivot, next }
    }

    /// From the water in each cell to its vapour after mixing.
    fn mix(&self, f: Frame, v: &mut [f32]) {
        let q = f.q;
        for r in MARGIN + 1..f.g.h + MARGIN {
            let (done, rest) = v.split_at_mut(r * q);
            let (last, here) = (&mut done[(r - 1) * q..], &mut rest[..q]);
            let (over, pivot) = (f.row(&self.over, r), f.row(&self.pivot, r - 1));
            for x in 0..q {
                last[x] *= pivot[x];
                here[x] += over[x] * last[x];
            }
        }
        let end = (f.g.h + MARGIN - 1) * q;
        v[end..end + q].iter_mut().zip(f.row(&self.pivot, f.g.h + MARGIN - 1)).for_each(|(v, p)| *v *= p);
        for r in (MARGIN..f.g.h + MARGIN - 1).rev() {
            let (here, below) = v[r * q..].split_at_mut(q);
            for ((here, next), below) in here.iter_mut().zip(f.row(&self.next, r)).zip(&below[..q]) {
                *here -= next * below;
            }
        }
    }
}

/// How far the value at a cell's far edge stands from its own, by the steps up to it (`p`) and
/// on from it (`q`): between its two neighbours without overshooting (van Leer 1974), which
/// keeps fronts sharp. At its near edge it stands as far the other way.
fn slope(p: f32, q: f32) -> f32 {
    let sum = p + q;
    (p * q).max(0.0) * sum / (sum * sum + f32::MIN_POSITIVE)
}

/// Each cell of a row's [`slope`] into `out`, from the rows (or the row shifted) before it, on
/// it and after it.
fn slopes(out: &mut [f32], before: &[f32], on: &[f32], after: &[f32]) {
    lanes!(on.len(), |x, L| {
        let (a, b, c) = (lane::<L>(before, x), lane::<L>(on, x), lane::<L>(after, x));
        let s: [f32; L] = std::array::from_fn(|k| slope(b[k] - a[k], c[k] - b[k]));
        out[x..x + L].copy_from_slice(&s);
    });
}

/// What `share` carries over each cell's edge into `out`: from the cell behind it, vapour and
/// slope, where it is positive, and from the one ahead where not.
fn carried(out: &mut [f32], share: &[f32], behind: (&[f32], &[f32]), ahead: (&[f32], &[f32])) {
    lanes!(out.len(), |x, L| {
        let c = lane::<L>(share, x);
        let (v, s, w, t) = (lane::<L>(behind.0, x), lane::<L>(behind.1, x), lane::<L>(ahead.0, x), lane::<L>(ahead.1, x));
        let flow: [f32; L] = std::array::from_fn(|k| c[k].max(0.0) * (v[k] + s[k]) + c[k].min(0.0) * (w[k] - t[k]));
        out[x..x + L].copy_from_slice(&flow);
    });
}

/// The budget's state: vapour as a sea-level column and soil water (0–1), with the step's
/// flows over the western and northern edges.
struct State {
    vapour: Vec<f32>,
    soil: Vec<f32>,
    flow_east: Vec<f32>,
    flow_north: Vec<f32>,
    /// Each block of rows' vapour, a column of the grid at a time, for the mixing round them.
    turned: Vec<Vec<f32>>,
    /// Each block's slopes along a row, across it, and across the row above.
    slopes: Vec<[Vec<f32>; 3]>,
}

impl State {
    /// Columns 60% full and moist soil.
    fn new(b: &Budget<'_>, w: &Weather) -> Self {
        let vapour = w.full.iter().zip(&b.column).map(|(s, c)| if *c > 0.0 { 0.6 * s / c } else { 0.0 }).collect();
        Self {
            vapour,
            soil: vec![0.4; w.full.len()],
            flow_east: b.f.zeros(),
            flow_north: b.f.zeros(),
            turned: w.along.iter().map(|rings| vec![0.0; rings.h * rings.w]).collect(),
            slopes: w.along.iter().map(|_| [(); 3].map(|()| vec![0.0; b.f.q])).collect(),
        }
    }

    /// Vapour crossing each cell's western and northern edges in a step.
    fn flows(&mut self, f: Frame, w: &Weather) {
        f.wrap(&mut self.vapour);
        let (v, q) = (&self.vapour, f.q);
        f.blocks(&mut self.flow_east).zip(f.blocks(&mut self.flow_north)).zip(&mut self.slopes).enumerate().for_each(|(k, ((east, north), [round, across, above_it]))| {
            let first = k * ROWS + MARGIN;
            slopes(above_it, f.row(v, first), f.row(v, first - 1), f.row(v, first - 2));
            for (r, (east, north)) in (first..).zip(east.chunks_exact_mut(q).zip(north.chunks_exact_mut(q))) {
                let (above, here, below) = (f.row(v, r - 1), f.row(v, r), f.row(v, r + 1));
                slopes(&mut round[1..q - 1], &here[..q - 2], &here[1..q - 1], &here[2..]);
                slopes(across, below, here, above);
                let n = q - 1 - MARGIN;
                let (ce, east, west, at) = (&f.row(&w.east, r)[MARGIN..][..n], &mut east[MARGIN..][..n], &here[MARGIN - 1..][..n], &here[MARGIN..][..n]);
                let (from_west, from_at) = (&round[MARGIN - 1..][..n], &round[MARGIN..][..n]);
                carried(east, ce, (west, from_west), (at, from_at));
                let (cn, north, above, from_below, from_above) = (&f.row(&w.north, r)[..q], &mut north[..q], &above[..q], &across[..q], &above_it[..q]);
                carried(north, cn, (here, from_below), (above, from_above));
                std::mem::swap(across, above_it);
            }
        });
    }

    /// One step: move the vapour, rain and evaporate, adding the step's rain (mm)
    /// to `rain`.
    fn step(&mut self, b: &Budget<'_>, w: &Weather, rain: &mut [f32]) {
        let (f, n, q) = (b.f, b.f.g.w, b.f.q);
        self.flows(f, w);
        let (flow_east, flow_north) = (&self.flow_east, &self.flow_north);
        f.blocks(&mut self.vapour).zip(&mut self.turned).zip(&w.along).enumerate().for_each(|(k, ((block, turned), rings))| {
            for (y, vapour) in (k * ROWS..).zip(block.chunks_exact_mut(q)) {
                let (at, narrow) = (f.at(y, 0), 1.0 / b.steps.centre[y] as f32);
                let (east, after) = (&flow_east[at..at + n], &flow_east[at + 1..at + 1 + n]);
                let (north, south, column) = (&flow_north[at..at + n], &flow_north[at + q..at + q + n], &b.column[at..at + n]);
                let vapour = &mut vapour[MARGIN..MARGIN + n];
                lanes!(n, |x, L| {
                    let (v, c, e, a) = (lane::<L>(vapour, x), lane::<L>(column, x), lane::<L>(east, x), lane::<L>(after, x));
                    let (n, s) = (lane::<L>(north, x), lane::<L>(south, x));
                    let water: [f32; L] = std::array::from_fn(|k| (v[k] * c[k] - (a[k] - e[k]) - (n[k] - s[k]) * narrow).max(0.0));
                    vapour[x..x + L].copy_from_slice(&water);
                });
            }
            turn((&block[MARGIN..], q), (turned, rings.h), (rings.h, n));
            rings.mix(turned);
            turn((turned, rings.h), (&mut block[MARGIN..], q), (n, rings.h));
            for (y, vapour) in (k * ROWS..).zip(block.chunks_exact_mut(q)) {
                let (at, cos) = (f.at(y, 0), b.steps.centre[y] as f32);
                vapour[MARGIN..].iter_mut().zip(&b.column[at..at + n]).for_each(|(v, c)| *v *= c * cos);
            }
        });
        w.across.mix(f, &mut self.vapour);
        f.blocks(&mut self.vapour).zip(f.blocks(&mut self.soil)).zip(f.blocks(rain)).enumerate().for_each(|(k, ((vapour, soil), rain))| {
            for (y, ((vapour, soil), rain)) in (k * ROWS..).zip(vapour.chunks_exact_mut(q).zip(soil.chunks_exact_mut(q)).zip(rain.chunks_exact_mut(q))) {
                let at = f.at(y, 0);
                let (column, land, from, spread) = (&b.column[at..at + n], &b.land[at..at + n], &w.from[at..at + n], &w.spread[at..at + n]);
                let (rate, full, sea, demand) = (&w.rate[at..at + n], &w.full[at..at + n], &w.sea[at..at + n], &w.demand[at..at + n]);
                let (per_full, per_spread, per_column) = (&w.per_full[at..at + n], &w.per_spread[at..at + n], &b.per_column[at..at + n]);
                let (vapour, soil, rain) = (&mut vapour[MARGIN..MARGIN + n], &mut soil[MARGIN..MARGIN + n], &mut rain[MARGIN..MARGIN + n]);
                lanes!(n, |x, L| {
                    let (v, water, c, per_c) = (lane::<L>(vapour, x), lane::<L>(soil, x), lane::<L>(column, x), lane::<L>(per_column, x));
                    let (from, spread, per_spread, rate) = (lane::<L>(from, x), lane::<L>(spread, x), lane::<L>(per_spread, x), lane::<L>(rate, x));
                    let (full, per_full, sea) = (lane::<L>(full, x), lane::<L>(per_full, x), lane::<L>(sea, x));
                    let (land, demand, so_far) = (lane::<L>(land, x), lane::<L>(demand, x), lane::<L>(rain, x));
                    let held: [f32; L] = std::array::from_fn(|k| v[k] * c[k]);
                    let fall: [f32; L] = std::array::from_fn(|k| (excess(held[k] - from[k], spread[k], per_spread[k]) * rate[k] * lands(held[k] * per_full[k])).min(held[k]));
                    let given: [f32; L] = std::array::from_fn(|k| drink(water[k], fall[k], demand[k]).0);
                    let left: [f32; L] = std::array::from_fn(|k| drink(water[k], fall[k], demand[k]).1);
                    let after: [f32; L] = std::array::from_fn(|k| (held[k] - fall[k] + sea[k] * (full[k] - held[k] + fall[k]).max(0.0) + land[k] * given[k]) * per_c[k]);
                    let total: [f32; L] = std::array::from_fn(|k| so_far[k] + fall[k]);
                    vapour[x..x + L].copy_from_slice(&after);
                    soil[x..x + L].copy_from_slice(&left);
                    rain[x..x + L].copy_from_slice(&total);
                });
            }
        });
    }
}

/// What a column holds beyond its threshold, taken smoothly over `spread` either side of it.
fn excess(over: f32, spread: f32, per_spread: f32) -> f32 {
    let near = (over + spread).max(0.0).min(2.0 * spread);
    near * near * 0.25 * per_spread + (over - spread).max(0.0)
}

/// The share of falling rain that lands from a column holding `full` of what it could.
fn lands(full: f32) -> f32 {
    const PER_SHARE: f32 = 1.0 / (ALL_LANDS - NONE_LANDS);
    ((full - NONE_LANDS) * PER_SHARE).clamp(0.0, 1.0)
}

/// Soil water (0–1 of what the ground holds) after `rain` and an evaporative `demand`, mm, and
/// the evaporation it gave: all the demand while at least half full, less as it dries, and
/// never more than there is.
fn drink(soil: f32, rain: f32, demand: f32) -> (f32, f32) {
    const HOLDS: f32 = SOIL_MM as f32;
    const PER_HOLDS: f32 = 1.0 / HOLDS;
    let water = soil * HOLDS + rain * (1.0 - RUNOFF_SHARE as f32);
    let given = (demand * (2.0 * soil).min(1.0)).min(water);
    (given, ((water - given) * PER_HOLDS).min(1.0))
}

/// Run the budget until it settles, and return a year of rain.
#[must_use]
pub fn year(air: &YearAir<'_>) -> Year {
    // On one of the pool's own threads: handing it each step's rows from outside would cost
    // more than the rows do.
    rayon::scope(|_| run(air))
}

fn run(air: &YearAir<'_>) -> Year {
    let b = Budget::new(air);
    let (f, g, steps) = (b.f, b.f.g, &b.steps);
    // The northern summer is fullest a month after its solstice, at 200/365 of the year.
    let summer = |k: usize| 0.5 * (1.0 + (TAU * ((k % steps.per_year) as f64 / steps.per_year as f64) - 2.0 * PI * 200.0 / 365.0).cos());
    let (read_from, end) = (steps.spin_up * steps.per_year, (steps.spin_up + steps.record) * steps.per_year);
    let (mut halves, mut idle) = ([f.zeros(), f.zeros()], f.zeros());
    let mut counts = [0usize; 2];
    let refresh = (steps.per_year / 48).max(1);
    let mut weather = b.weather(summer(0));
    let mut state = State::new(&b, &weather);
    for k in 0..end {
        let now = summer(k);
        if k % refresh == 0 {
            weather = b.weather(now);
        }
        if k < read_from {
            state.step(&b, &weather, &mut idle);
        } else {
            let half = usize::from(now < 0.5);
            counts[half] += 1;
            state.step(&b, &weather, &mut halves[half]);
        }
    }
    let year = 365.25 * 86_400.0 / steps.dt;
    let read = |v: &[f32], n: usize| -> Vec<f64> { (0..g.len()).map(|i| f64::from(v[f.at(i / g.w, i % g.w)]) * year / n.max(1) as f64).collect() };
    Year { rain: [read(&halves[0], counts[0]), read(&halves[1], counts[1])] }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// July's rising air (as a multiplier) over a continent spanning 60°W–60°E and 20–72°N,
    /// sea elsewhere, read at (lat, lon).
    fn july_rising() -> impl Fn(f64, f64) -> f64 {
        let a = continent(1.0, |lat, lon| (20.0..72.0).contains(&lat) && (-60.0..60.0).contains(&lon), 0.0);
        let g = a.g;
        let season = Season::new(&a, 24.0, 6371.0, 23.0, 1.0, 0.7);
        let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| season.wind(i % g.w, g.lat(i / g.w))).collect();
        let rise = rising(&a, &wind, &season, &vec![0.0; g.len()], 6371.0);
        move |lat, lon| (rise[g.index(lat, lon)] / RISE_CELLS).exp()
    }

    /// A world on a grid of `res` degrees with land `elev` metres high where `on(lat, lon)`.
    fn continent(res: f64, on: impl Fn(f64, f64) -> bool, elev: f64) -> Atmo {
        let g = AtmoGrid::new(res);
        let land: Vec<f64> = (0..g.len()).map(|i| f64::from(u8::from(on(g.lat(i / g.w), g.lon(i % g.w))))).collect();
        Atmo { g, wet: true, elev: land.iter().map(|l| l * elev).collect(), land }
    }

    /// A year of rain on `a` under one wind and one temperature all year, no cells or storms.
    fn steady(a: &Atmo, wind: &[(f64, f64)], temp: f64) -> Vec<f64> {
        let n = a.g.len();
        let seasons = [1.0, -1.0].map(|_| Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 0.0, 0.0), 0.0, a.g.w));
        let (t, sst) = (vec![temp; n], vec![0.0; n]);
        year(&YearAir { atmo: a, wind: [wind, wind], seasons: &seasons, temp: [&t, &t], sst_air: &sst, lapse: 6.5, radius_km: 6371.0, year_days: 100.0 }).rain[0].clone()
    }

    /// The return flow aloft belongs to the tropical cells: past their edge the wind carries all
    /// its water across latitudes, and on a world that is one cell from pole to pole, hardly anywhere.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-012"))]
    fn water_crosses_latitudes_freely_beyond_the_tropical_cells() {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(near(across_share(0.0, 30.0), MERIDIONAL_SHARE) && near(across_share(-45.0, 30.0), 1.0));
        assert!((MERIDIONAL_SHARE..1.0).contains(&across_share(30.0, 30.0)));
        assert!(near(across_share(80.0, 90.0), MERIDIONAL_SHARE));
    }

    /// July's storm track runs near 51°N: deep in the continent the air rises much less than
    /// on the west coast, where the westerlies bring it ashore.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-002"))]
    fn storms_fade_inland() {
        let rise = july_rising();
        let (coast, interior) = (rise(51.5, -59.5), rise(51.5, 30.5));
        assert!(interior < coast - 0.4, "coast {coast:.2}, interior {interior:.2}");
    }

    /// Poleward of the storm track the fronts keep coming over the interior: it loses little
    /// of the coast's rising air there.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-003"))]
    fn fronts_stay_over_land() {
        let rise = july_rising();
        let loss = |lat: f64| rise(lat, -59.5) - rise(lat, 30.5);
        let (track, front) = (loss(51.5), loss(69.5));
        assert!(front < 0.2 * track, "lost at the track {track:.2}, poleward of it {front:.2}");
        assert!(rise(69.5, 30.5) > 1.3, "{:.2}", rise(69.5, 30.5));
    }

    /// The sea just east of the continent, downwind of it, has the open ocean's storm track.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-004"))]
    fn lee_seas_keep_their_storms() {
        let rise = july_rising();
        let (lee, open) = (rise(51.5, 64.5), rise(51.5, -120.5));
        assert!((lee - open).abs() < 0.02, "lee {lee:.3}, open sea {open:.3}");
    }

    /// Air comes down west of a monsoon, and less rises there.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-007"))]
    fn sinking_west_of_a_monsoon_dries() {
        let a = continent(2.0, |lat, lon| (20.0..30.0).contains(&lat) && (0.0..60.0).contains(&lon), 0.0);
        let n = a.g.len();
        let mut season = Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 23.4, 1.0), 1.0, a.g.w);
        let i = a.g.index(25.0, 30.0);
        let at = |s: &Season| rising(&a, &vec![(0.0, 0.0); n], s, &vec![0.0; n], 6371.0)[i];
        let open = at(&season);
        season.descent = vec![0.0; n];
        season.descent[i] = 0.5;
        assert!(at(&season) < open - 0.2, "{open:.2} → {:.2}", at(&season));
    }

    /// A column drier than the rain threshold still rains a little (a desert's rare storms),
    /// far less than one above it, and nothing far below it.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-006"))]
    fn dry_columns_rain_a_little() {
        let (dry, humid) = (excess(-6.0, 10.0, 0.1), excess(20.0, 10.0, 0.1));
        assert!(dry > 0.0 && dry < 0.05 * humid, "dry {dry:.4}, humid {humid:.3}");
        assert_eq!(excess(-11.0, 10.0, 0.1), 0.0);
        assert!(lands(NONE_LANDS) == 0.0 && lands(ALL_LANDS) == 1.0 && lands(0.5) < lands(0.6), "rain dries up in dry air");
        assert!((excess(9.999, 10.0, 0.1) - 10.0).abs() < 0.01 && (excess(-9.999, 10.0, 0.1)).abs() < 0.01, "smooth at both ends");
    }

    /// Wet ground gives all its demand, dry ground less, and never more than it holds.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-001"))]
    fn soil_gives_what_it_holds() {
        let holds = SOIL_MM as f32;
        let (wet, left) = drink(0.8, 0.0, 4.0);
        assert!((wet - 4.0).abs() < 1e-6 && ((0.8 - left) * holds - 4.0).abs() < 1e-3);
        let (half, _) = drink(0.25, 0.0, 4.0);
        assert!((half - 2.0).abs() < 1e-6);
        let (last, empty) = drink(0.001, 0.0, 1.0e6);
        assert!((last - 0.001 * holds).abs() < 1e-4 && empty.abs() < 1e-6, "{last} {empty}");
        assert!((drink(0.0, 10.0, 0.0).1 * holds - 10.0 * (1.0 - RUNOFF_SHARE as f32)).abs() < 1e-3);
        assert!(drink(1.0, 500.0, 0.0).1 <= 1.0);
    }

    /// Mixing evens the vapour out and leaves even vapour as it is, over mountains and at the
    /// poles.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-008"))]
    fn mixing_evens_out() {
        let column = [1.0, 0.4, 0.2, 0.7, 1.0, 1.0];
        let over = vec![3.0, 0.5, 9.0, 2.0, 0.1, 4.0];
        let rings = Rings::new(&[(column.to_vec(), over.clone()), (vec![1.0; 6], over)]);
        // The rows lie side by side: the first even, the second all in one cell.
        let mut v: Vec<f32> = column.iter().enumerate().flat_map(|(x, c)| [20.0 * *c as f32, if x == 5 { 60.0 } else { 0.0 }]).collect();
        rings.mix(&mut v);
        assert!(v.iter().step_by(2).all(|v| (v - 20.0).abs() < 1e-3), "{v:?}");
        let second: Vec<f32> = v.iter().skip(1).step_by(2).copied().collect();
        assert!((second.iter().sum::<f32>() - 60.0).abs() < 1e-3 && second.iter().all(|v| *v > 0.0 && *v < 60.0), "{second:?}");

        let f = Frame::new(AtmoGrid { w: 6, h: 5, res: 36.0 });
        let holds = f.fill(|y, x| 0.2 + 0.1 * (y + x) as f64);
        let ladder = Ladder::new(f, holds.clone(), f.fill(|y, _| if y == 0 { 0.0 } else { 2.0 }));
        let mut v = f.fill(|y, x| f64::from(holds[f.at(y, x)]) * if y == 2 { 50.0 } else { 0.0 });
        ladder.mix(f, &mut v);
        for x in 0..6 {
            let kept: f32 = (0..5).map(|y| v[f.at(y, x)] * holds[f.at(y, x)]).sum();
            assert!((kept - 50.0 * holds[f.at(2, x)]).abs() < 1e-3, "column {x} keeps its water: {kept}");
            assert!((0..5).all(|y| v[f.at(y, x)] > 0.0 && v[f.at(y, x)] < 50.0), "column {x} evens out");
        }
    }

    /// Moving and mixing the vapour over mountains and across the poles neither makes water nor
    /// loses it: what rains is what the columns lost.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-008"))]
    fn water_is_conserved() {
        let a = continent(4.0, |lat, lon| lat.abs() < 60.0 && (0.0..90.0).contains(&lon), 2500.0);
        let g = a.g;
        let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| (g.lat(i / g.w).to_radians().cos(), 0.7 * g.lon(i % g.w).to_radians().sin())).collect();
        let seasons = [1.0, -1.0].map(|s| Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 23.4, s), s, g.w));
        let (t, sst) = ((0..g.len()).map(|i| 27.0 - 45.0 * g.lat(i / g.w).to_radians().sin().powi(2)).collect::<Vec<_>>(), vec![0.0; g.len()]);
        let air = YearAir { atmo: &a, wind: [&wind, &wind], seasons: &seasons, temp: [&t, &t], sst_air: &sst, lapse: 6.5, radius_km: 6371.0, year_days: 365.0 };
        let b = Budget::new(&air);
        let mut w = b.weather(0.5);
        w.sea.fill(0.0);
        w.demand.fill(0.0);
        let mut s = State::new(&b, &w);
        let area = |y: usize| b.steps.centre[y];
        let total = |v: &[f32], c: Option<&[f32]>| -> f64 {
            (0..g.len())
                .map(|i| {
                    let k = b.f.at(i / g.w, i % g.w);
                    area(i / g.w) * f64::from(v[k]) * c.map_or(1.0, |c| f64::from(c[k]))
                })
                .sum()
        };
        let before = total(&s.vapour, Some(&b.column));
        let mut rain = b.f.zeros();
        for _ in 0..500 {
            s.step(&b, &w, &mut rain);
        }
        let (after, fell) = (total(&s.vapour, Some(&b.column)), total(&rain, None));
        assert!(fell > 0.2 * before, "it rained: {fell:.0} of {before:.0}");
        assert!((before - after - fell).abs() < 0.002 * before, "{before:.1} = {after:.1} + {fell:.1}");
    }

    /// Winds that bring air together concentrate its vapour and rain there; where they spread
    /// it out it is dry.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-005"))]
    fn converging_winds_rain() {
        let a = continent(4.0, |_, _| false, 0.0);
        let g = a.g;
        // Blowing toward 0°, 90° and 180°E and away from the meridians between.
        let wind: Vec<(f64, f64)> = (0..g.len()).map(|i| (-0.5 * (4.0 * g.lon(i % g.w).to_radians()).sin(), 0.0)).collect();
        let rain = steady(&a, &wind, 26.0);
        let (together, apart) = (rain[g.index(2.0, 0.0)], rain[g.index(2.0, 46.0)]);
        assert!(together > 1.5 * apart, "together {together:.0}, apart {apart:.0} mm");
    }

    /// A range across the wind is wet on the side the wind climbs and dry behind.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-009"))]
    fn ranges_cast_rain_shadows() {
        let mut a = continent(2.0, |lat, lon| lat.abs() < 60.0 && (0.0..60.0).contains(&lon), 0.0);
        let g = a.g;
        for i in (0..g.len()).filter(|&i| a.land[i] > 0.0 && (18.0..24.0).contains(&g.lon(i % g.w))) {
            a.elev[i] = 3000.0;
        }
        let rain = steady(&a, &vec![(0.8, 0.0); g.len()], 24.0);
        let (windward, lee) = (rain[g.index(1.0, 15.0)], rain[g.index(1.0, 31.0)]);
        assert!(windward > 1.5 * lee, "windward {windward:.0}, lee {lee:.0} mm");
    }

    /// Short years and long ones, small worlds and large, all settle to finite rain that is
    /// about what a warm ocean gives.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-010"))]
    fn other_years_and_sizes_settle() {
        let a = continent(5.0, |_, _| false, 0.0);
        let n = a.g.len();
        let seasons = [1.0, -1.0].map(|s| Season::zonal(geoforge_atmosphere::Cells::for_body(24.0, 6371.0, 23.4, s), s, a.g.w));
        let (wind, t, sst) = (vec![(-0.6, 0.0); n], vec![20.0; n], vec![0.0; n]);
        for (radius_km, year_days) in [(6371.0, 3.0), (6371.0, 5000.0), (2000.0, 365.0), (12_000.0, 365.0)] {
            let rain = year(&YearAir { atmo: &a, wind: [&wind, &wind], seasons: &seasons, temp: [&t, &t], sst_air: &sst, lapse: 6.5, radius_km, year_days }).rain;
            let mean = rain.iter().flatten().sum::<f64>() / (2 * n) as f64;
            assert!(rain.iter().flatten().all(|v| v.is_finite() && *v >= 0.0) && (300.0..3000.0).contains(&mean), "{radius_km} km, {year_days} d: {mean:.0} mm");
        }
    }

    /// One thread and several give the same rain, bit for bit, on a grid whose rows do not fill
    /// their blocks.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-011"))]
    fn threads_do_not_change_the_rain() {
        let a = continent(4.0, |lat, lon| lat.abs() < 50.0 && (0.0..80.0).contains(&lon), 800.0);
        let wind = vec![(-0.6, 0.2); a.g.len()];
        let on = |threads: usize| rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| steady(&a, &wind, 22.0));
        assert!(on(1) == on(3));
    }

    /// Rows turned on their side and back are what they were, whatever their number and length.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-RAIN-BUDGET-008"))]
    fn turning_loses_nothing() {
        for (lines, along) in [(8, 16), (13, 21), (3, 5)] {
            let from: Vec<f32> = (0..lines * along).map(|i| i as f32).collect();
            let (mut side, mut back) = (vec![0.0; from.len()], vec![0.0; from.len()]);
            turn((&from, along), (&mut side, lines), (lines, along));
            assert!((0..from.len()).all(|i| side[(i % along) * lines + i / along] == from[i]), "{lines}x{along}");
            turn((&side, lines), (&mut back, along), (along, lines));
            assert!(back == from, "{lines}x{along}");
        }
    }
}
