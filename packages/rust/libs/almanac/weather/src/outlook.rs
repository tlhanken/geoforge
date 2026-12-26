//! A world's weather for asking again and again: what all its days and places share worked out
//! once ([`Outlook`]), and from it a place's days ([`Outlook::forecast`]), a day's storms
//! ([`Outlook::storms`]) and its weather map ([`Outlook::map`]).

use crate::drought::{Basin, Wetness, equatorial_basin};
use crate::exposure::hazards_near;
use crate::storms::{self, Atmosphere, Fix, Storm, StormKind};
use crate::weather::{Enso, Forecast, NEAR_KM, Phenomenon, SPIN_UP, Steps, Storminess, Weather, atmosphere, climate_at, simulate};
use geoforge_analysis::hazards::Hazard;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_ephemeris::Calendar;
use geoforge_ephemeris::date::{Dated, On, Reckoning};
use geoforge_ephemeris::{Error, Result};
use geoforge_store::{Snapshot, World};
use serde::Serialize;
use std::sync::OnceLock;

/// Bump when the seasons' pressures change for the same world.
const PRESSURE_VERSION: u32 = 1;

/// A world's weather, what its days and places share worked out once.
pub struct Outlook {
    atm: Atmosphere,
    calendar: Calendar,
    reckoning: Reckoning,
    /// The widest equatorial basin, which sets the slow wet and dry years.
    basin: Option<Basin>,
    /// The storms places' storminess is measured by.
    reference: OnceLock<Vec<Storm>>,
    /// January's and July's sea-level pressures on every cell, hPa; empty without a climate for them.
    pressures: OnceLock<[Vec<f64>; 2]>,
}

/// A storm on the weather map.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StormNow {
    pub name: String,
    pub kind: StormKind,
    pub lat: f64,
    pub lon: f64,
    pub depth_hpa: f64,
    /// Days since it formed.
    pub age_days: f64,
}

/// The weather on a date: the storms on its map, and a place's days from it.
#[derive(Debug, Clone, Serialize)]
pub struct Told {
    pub when: Dated,
    pub storms: Vec<StormNow>,
    pub forecast: Option<Forecast>,
}

/// How many days of a place's weather are told from a date.
const DAYS_TOLD: usize = 10;

/// The storms with a centre deep enough to draw on `day`, each with where it is.
fn drawn(storms: &[Storm], day: f64) -> Vec<(&Storm, Fix)> {
    storms.iter().filter_map(|s| s.at(day).map(|f| (s, f))).filter(|(_, f)| f.depth_hpa > 2.0).collect()
}

impl Outlook {
    /// The weather of `world`, whose layers are `w`.
    ///
    /// # Errors
    /// If the climate is not generated yet.
    pub fn of(world: &World, w: &Snapshot) -> Result<Self> {
        let atm = atmosphere(world, &w.products, &w.grid, &w.body)?;
        let basin = w
            .products
            .elevation()
            .filter(|_| w.body.interior.has_surface_liquid_water())
            .and_then(|e| equatorial_basin(|la, lo| e.values[w.grid.locate(UnitVec3::from_lat_lon(la, lo)) as usize] < 0.0, w.body.exterior.radius_km));
        let reckoning = Reckoning::of(&w.body, world.load_system()?.as_ref());
        Ok(Self { atm, calendar: Calendar::new(&w.body, &[]), reckoning, basin, reference: OnceLock::new(), pressures: OnceLock::new() })
    }

    /// The date `on`, told every way.
    ///
    /// # Errors
    /// If it is no date here ([`Reckoning::day`]).
    pub fn date(&self, on: On) -> Result<Dated> {
        Ok(self.reckoning.date(self.reckoning.day(on)?))
    }

    /// `count` days of weather at (`lat`, `lon`) from `from_day` (Earth days from the present).
    ///
    /// # Errors
    /// If the world has no surface to stand on.
    pub fn forecast(&self, world: &World, w: &Snapshot, (lat, lon): (f64, f64), from_day: f64, count: usize) -> Result<Forecast> {
        let (atm, year) = (&self.atm, self.calendar.year_days);
        let (climate, c) = climate_at(&w.products, &w.grid, &w.body, lat, lon)?;
        let step_days = self.calendar.solar_day_h.map_or(1.0, |h| h / 24.0);
        let near = hazards_near(world, w, lat, lon, NEAR_KM)?;
        let rates: Vec<(Phenomenon, f64)> = std::iter::once((Phenomenon::Thunderstorm, near.thunder_days))
            .chain(near.hazards.iter().filter_map(|h| Hazard::from_slug(h.hazard).map(|k| (Phenomenon::Hazard(k), h.per_year))))
            .filter(|(p, r)| *r > 0.0 && *p != Phenomenon::Hazard(Hazard::Cyclones))
            .collect();
        let passing = atm.storms(from_day - step_days * SPIN_UP as f64, from_day + count as f64 * step_days);
        let place = Storminess::of(atm, self.reference.get_or_init(|| Storminess::reference(atm, year)), lat, lon, year);
        let storms_at = |t: f64| storms::effect(&passing, lat, lon, t, atm.radius_km, atm.omega);
        let wet = Wetness::of(world, lat, lon, &climate, year, self.basin);
        let enso = self.basin.filter(|_| wet.cycle_share() != 0.0).map(|basin| Enso { basin, periods_years: wet.periods_years(), share_here: wet.cycle_share() });
        let seed = world.manifest.root_seed.child(b"weather").child_u64(b"cell", c as u64);
        let mut days = simulate(
            &Weather { climate: &climate, season: &|t| atm.season(t), year, storms: &storms_at, place: &place, rates: &rates, slow: &|t| wet.factor(t) },
            &Steps { step_days, from_day, count, seed },
        );
        for d in &mut days {
            (d.year, d.local_day) = self.calendar.date(d.day);
        }
        let dates = days.iter().map(|d| self.reckoning.date(d.day)).collect();
        Ok(Forecast { lat, lon, at_sea: climate.at_sea, step_days, days, dates, enso })
    }

    /// The weather on the date `on`, with the days from it at `place` (latitude, longitude).
    ///
    /// # Errors
    /// As [`Self::date`] and [`Self::forecast`].
    pub fn tell(&self, world: &World, w: &Snapshot, on: On, place: Option<(f64, f64)>) -> Result<Told> {
        let when = self.date(on)?;
        let forecast = place.map(|at| self.forecast(world, w, at, when.day, DAYS_TOLD)).transpose()?;
        Ok(Told { storms: self.storms(when.day), when, forecast })
    }

    /// The storms on the map of day `day`.
    #[must_use]
    pub fn storms(&self, day: f64) -> Vec<StormNow> {
        drawn(&self.atm.storms(day, day), day)
            .into_iter()
            .map(|(s, f)| StormNow { name: s.name.clone(), kind: s.kind, lat: f.lat, lon: f.lon, depth_hpa: f.depth_hpa, age_days: day - s.born_day })
            .collect()
    }

    /// The weather map of day `day`, `width` wide: the season's sea-level pressure plus the
    /// storms, isobars every 4 hPa, rain, fronts and storm centres.
    ///
    /// # Errors
    /// If the ground's heights are not generated.
    pub fn map(&self, world: &World, w: &Snapshot, day: f64, width: u32) -> Result<image::RgbImage> {
        use rayon::prelude::*;
        let Snapshot { body, grid, products } = w;
        let atm = &self.atm;
        let storms = atm.storms(day, day);
        // The season's pressure: January's and July's blended, a month behind the star.
        // Worked out once and kept with the world: on a wide grid it takes many seconds.
        let pressures = self.pressures.get_or_init(|| {
            let of = |july| {
                let name = if july { "pressure_jul" } else { "pressure_jan" };
                geoforge_store::cache::field(world, name, PRESSURE_VERSION, || geoforge_analysis::pressure::seasonal(products, grid, body, july).unwrap_or_default())
            };
            let (jan, jul) = rayon::join(|| of(false), || of(true));
            [jan, jul]
        });
        let mix = 0.5 * (1.0 + atm.season(day - self.calendar.year_days / 12.0));
        let elevation = &products.elevation().ok_or_else(|| Error::Invalid("the heights are not generated yet: run generate".into()))?.values;
        let sea_world = body.interior.has_surface_liquid_water();
        let height = width / 2;
        let pixels: Vec<([u8; 3], f32, f32)> = (0..(width * height) as usize)
            .into_par_iter()
            .map(|i| {
                let (lat, lon) = (90.0 - ((i / width as usize) as f64 + 0.5) * 180.0 / f64::from(height), -180.0 + ((i % width as usize) as f64 + 0.5) * 360.0 / f64::from(width));
                let c = grid.locate(UnitVec3::from_lat_lon(lat, lon)) as usize;
                let e = f64::from(elevation[c]);
                let base = if sea_world && e < 0.0 { [24, 52, 96] } else { geoforge_render::elevation_color(e.max(0.0)).map(|v| (f64::from(v) * 0.75) as u8) };
                let seasonal = match pressures {
                    [jan, jul] if !jan.is_empty() && !jul.is_empty() => jan[c] * (1.0 - mix) + jul[c] * mix,
                    _ => 1013.0,
                };
                let fx = storms::effect(&storms, lat, lon, day, atm.radius_km, atm.omega);
                (base, (seasonal + fx.pressure_hpa) as f32, fx.rain as f32)
            })
            .collect();
        let now = drawn(&storms, day);
        let fronts: Vec<(Vec<(f64, f64)>, bool)> = now.iter().filter_map(|(s, f)| s.fronts(*f, atm.radius_km)).flat_map(|[warm, cold]| [(warm, true), (cold, false)]).collect();
        let centres: Vec<(f64, f64, bool)> = now.iter().map(|(s, f)| (f.lat, f.lon, s.kind == StormKind::TropicalCyclone)).collect();
        let base: Vec<[u8; 3]> = pixels.iter().map(|p| p.0).collect();
        let pressure: Vec<f32> = pixels.iter().map(|p| p.1).collect();
        let rain: Vec<f32> = pixels.iter().map(|p| p.2).collect();
        Ok(geoforge_render::render_weather(width, &base, &pressure, &rain, &fronts, &centres))
    }
}

/// `count` days of weather at (`lat`, `lon`) from `from_day` (Earth days from the present).
///
/// # Errors
/// If the world's climate is not generated yet.
pub fn forecast(world: &World, lat: f64, lon: f64, from_day: f64, count: usize) -> Result<Forecast> {
    let w = world.snapshot()?;
    Outlook::of(world, &w)?.forecast(world, &w, (lat, lon), from_day, count)
}

/// Draw the weather map of day `day` ([`Outlook::map`], `width` wide) to `to`. Returns the
/// storms on it.
///
/// # Errors
/// If the climate is not generated, or on IO errors.
pub fn weather_map(world: &World, day: f64, width: u32, to: &std::path::Path) -> Result<Vec<StormNow>> {
    let w = world.snapshot()?;
    let outlook = Outlook::of(world, &w)?;
    outlook.map(world, &w, day, width)?.save(to).map_err(geoforge_store::StoreError::from)?;
    Ok(outlook.storms(day))
}
