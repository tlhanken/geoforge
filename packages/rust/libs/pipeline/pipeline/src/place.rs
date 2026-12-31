//! What is at a place: its climate and soil, the deposits likely within reach (and how many a
//! local map would hold), and the chance of each hazard over a stretch of days.
//!
//! Hazards come from [`geoforge_weather::exposure`], which the daily weather shares.
//!
//! Deposits are drawn cell by cell, each a Poisson draw seeded by the world, the kind and the
//! cell, so any region's count is the sum of its cells' and every zoom agrees.

use crate::Result;
use geoforge_analysis::resources;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid, cells_within};
use geoforge_deposits::Deposit;
use geoforge_store::World;
use geoforge_weather::exposure::{self, HazardHere};
use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
pub struct DepositHere {
    pub kind: &'static str,
    /// Whether the people at the centre know how to work it; so on a world without people.
    pub known: bool,
    /// Expected deposits in the area.
    pub expected: f64,
    /// Chance the area holds at least one.
    pub chance: f64,
    /// How many a local map of the area holds (seeded).
    pub drawn: u32,
    /// The settings at the centre and their rates per 10,000 km².
    pub settings: Vec<(&'static str, f64)>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PlaceReport {
    pub lat: f64,
    pub lon: f64,
    pub radius_km: f64,
    pub area_km2: f64,
    pub elevation_m: f64,
    pub at_sea: bool,
    pub koppen: Option<&'static str>,
    pub soil: Option<&'static str>,
    pub fertility: Option<f64>,
    pub timber: Option<f64>,
    /// What the people at the centre can do, and how many live in the area; `None` where the
    /// people layer did not run.
    pub technology: Option<&'static str>,
    /// Whose land the centre is.
    pub culture: Option<geoforge_products::surface::Culture>,
    /// The state that rules it, called in full, and what is believed there.
    pub state: Option<String>,
    pub faith: Option<String>,
    pub people: Option<f64>,
    /// The area's cities and towns, the greatest first, and about how many smaller places its other
    /// people live in.
    pub towns: Vec<geoforge_towns::TownHere>,
    pub countryside: Option<geoforge_towns::Countryside>,
    pub from_day: f64,
    pub days: f64,
    pub deposits: Vec<DepositHere>,
    /// The giant deposits within the area, and how far each is, km.
    pub giants: Vec<(geoforge_products::surface::GiantDeposit, f64)>,
    pub hazards: Vec<HazardHere>,
    /// Chance of a quake of magnitude 7 and 8 or more in the window, and the largest likely.
    pub quake_7: f64,
    pub quake_8: f64,
    pub largest_quake: f64,
    /// Droughts at the centre over the 20 years up to the window's start, and the drought
    /// index then; `None` at sea.
    pub droughts: Option<DroughtsHere>,
}

/// A place's droughts, without the month-by-month record.
#[derive(Debug, Clone, Serialize)]
pub struct DroughtsHere {
    pub years: usize,
    pub moderate_share: f64,
    pub severe_share: f64,
    pub longest_months: usize,
    pub dry_soil_share: Option<f64>,
    /// SPI-3 of the month the window starts in.
    pub spi_now: Option<f64>,
    /// The soil's water as the window starts, a share of the 150 mm it holds, and the snow
    /// lying then, mm of water.
    pub soil_now: f64,
    pub snowpack_now_mm: f64,
    /// The world's ENSO-like cycle as the place feels it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub enso: Option<geoforge_weather::weather::Enso>,
}

/// Report on the area within `radius_km` of (`lat`, `lon`) over `days` Earth days from
/// `from_day` (days from the present).
///
/// # Errors
/// If the world's layers are not generated yet.
pub fn report(world: &World, lat: f64, lon: f64, radius_km: f64, from_day: f64, days: f64) -> Result<PlaceReport> {
    let w = world.snapshot()?;
    let g = exposure::ground(&w)?;
    let centre = w.grid.locate(UnitVec3::from_lat_lon(lat, lon));
    let area: Vec<Cell> = cells_within(&w.grid, &[centre], radius_km / w.body.exterior.radius_km, |_| true);
    let area_km2: f64 = area.iter().map(|&c| g.area_km2(c as usize)).sum();
    let c = centre as usize;
    let sum = |field: &[f64]| area.iter().map(|&k| field[k as usize] * g.area_km2(k as usize) / 1e4).sum::<f64>();

    // Where nobody has come there is no one to know anything.
    let peopled = w.products.settled_years().is_some_and(|y| y.values[c] > 0.0);
    let technology = w.products.technology().filter(|_| peopled).map(|f| f64::from(f.values[c]));
    let deposit_seed = world.manifest.root_seed.child(b"deposits");
    let deposits = Deposit::ALL
        .into_iter()
        .map(|d| {
            let lambda = geoforge_deposits::prospectivity(&g, d);
            let kind_seed = deposit_seed.child(d.slug().as_bytes());
            let drawn = area.iter().map(|&k| geoforge_deposits::draw_count(lambda[k as usize] * g.area_km2(k as usize) / 1e4, kind_seed.child_u64(b"cell", u64::from(k)))).sum();
            let expected = sum(&lambda);
            DepositHere {
                kind: d.slug(),
                known: technology.is_none_or(|t| t + 0.5 >= d.known_from()),
                expected,
                chance: 1.0 - (-expected).exp(),
                drawn,
                settings: geoforge_deposits::settings_at(&g, d, c),
            }
        })
        .filter(|d| d.expected > 0.0)
        .collect();
    let near = exposure::hazards_in(world, &w, &g, &exposure::Near { lat, lon, radius_km, from_day, days }, true)?;
    let here = UnitVec3::from_lat_lon(lat, lon);
    let giants = w
        .products
        .deposits()
        .map(|t| t.rows.values().map(|d| (d.clone(), here.angle_to(UnitVec3::from_lat_lon(d.lat_deg, d.lon_deg)) * w.body.exterior.radius_km)).filter(|(_, km)| *km <= radius_km).collect())
        .unwrap_or_default();
    let people: Option<f64> = w.products.population().map(|f| area.iter().map(|&k| f64::from(f.values[k as usize]) * g.area_km2(k as usize)).sum());
    let towns = geoforge_towns::within(&w.products, &w.grid, here, (radius_km, w.body.exterior.radius_km));
    let in_towns: f64 = towns.iter().map(|t| t.town.people).sum();
    let relief_m = w.products.relief().map_or(0.0, |r| f64::from(r.values[c]));
    Ok(PlaceReport {
        lat,
        lon,
        radius_km,
        area_km2,
        elevation_m: g.elevation[c],
        at_sea: g.sea[c],
        koppen: g.koppen[c].map(|k| k.code()),
        soil: resources::soil(&g, c).map(|s| s.name()),
        fertility: resources::soil(&g, c).map(|s| s.fertility()),
        timber: resources::timber(&g, c),
        technology: technology.map(geoforge_people::technology::name),
        state: w.products.states().and_then(|p| p.row_at(centre)).map(geoforge_states::titled),
        faith: w.products.faiths().and_then(|p| p.row_at(centre)).map(|f| f.name.clone()),
        culture: w.products.cultures().and_then(|p| p.row_at(centre)).cloned(),
        people,
        countryside: people.map(|n| geoforge_towns::countryside((n - in_towns).max(0.0), area_km2, relief_m)),
        towns,
        from_day,
        days,
        deposits,
        giants,
        hazards: near.hazards,
        quake_7: near.quake_7,
        quake_8: near.quake_8,
        largest_quake: near.largest_quake,
        // Droughts are of water: none at sea, nor on a world without liquid water or rain.
        droughts: if g.sea[c] || !w.body.interior.has_surface_liquid_water() || w.products.precipitation().is_none() {
            None
        } else {
            let d = geoforge_weather::drought::droughts(world, lat, lon, from_day, geoforge_weather::year::DROUGHT_YEARS)?;
            let spi_now = d.months.last().and_then(|m| m.spi3);
            Some(DroughtsHere {
                years: d.years,
                moderate_share: d.moderate_share,
                severe_share: d.severe_share,
                longest_months: d.longest_months,
                dry_soil_share: d.dry_soil_share,
                spi_now,
                soil_now: d.soil_now,
                snowpack_now_mm: d.snowpack_now_mm,
                enso: d.enso,
            })
        },
    })
}
