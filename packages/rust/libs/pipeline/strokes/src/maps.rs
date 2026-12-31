//! The maps of one number a place there are to paint, and how a brush changes them.

use geoforge_core::product::ProductId as P;
use serde::Serialize;

/// A map of one number a place, as a painter knows it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Shade {
    pub map: P,
    pub name: &'static str,
    /// What follows from it.
    pub note: &'static str,
    pub unit: &'static str,
    /// The least and the most it is.
    pub low: f64,
    pub high: f64,
    /// What a stroke raises or lowers it by at first, and in what steps.
    pub by: f64,
    pub step: f64,
}

/// The maps, those others are made from first.
pub const SHADES: [Shade; 21] = [
    Shade { map: P::CrustAge, name: "Age of the ocean floor", note: "Old floor lies deeper", unit: "Myr", low: 0.0, high: 4500.0, by: 50.0, step: 10.0 },
    Shade { map: P::CrustThickness, name: "Crust thickness", note: "Thick crust stands high and thin crust low", unit: "km", low: 5.0, high: 80.0, by: 5.0, step: 1.0 },
    Shade { map: P::Stretching, name: "Stretching by rifts", note: "How many times its first width the crust has been drawn out: it sinks", unit: "times", low: 1.0, high: 5.0, by: 0.5, step: 0.1 },
    Shade { map: P::ThermotectonicAge, name: "When last heated or reworked", note: "Crust heated lately stands higher", unit: "Myr", low: 0.0, high: 4500.0, by: 100.0, step: 50.0 },
    Shade { map: P::Plumes, name: "Mantle plumes", note: "Volcanoes and swells rise over them", unit: "", low: 0.0, high: 2.0, by: 0.5, step: 0.1 },
    Shade { map: P::Upwellings, name: "Mantle upwellings", note: "Where plumes may rise from", unit: "", low: 0.0, high: 2.0, by: 0.5, step: 0.1 },
    Shade { map: P::BoundaryAge, name: "Age of the plate edges", note: "Ranges grow along an edge for as long as it has run", unit: "Myr", low: 0.0, high: 200.0, by: 20.0, step: 5.0 },
    Shade { map: P::RockAge, name: "Age of the rock", note: "Young volcanic rock makes rich soil", unit: "Myr", low: 0.0, high: 4500.0, by: 200.0, step: 50.0 },
    Shade { map: P::RoughElevation, name: "Heights", note: "Climate, rivers and all else follow", unit: "m", low: -12_000.0, high: 12_000.0, by: 500.0, step: 100.0 },
    Shade {
        map: P::Elevation,
        name: "Heights after rivers",
        note: "The ground as it is seen: climate stays, and rivers and all after them follow",
        unit: "m",
        low: -12_000.0,
        high: 12_000.0,
        by: 300.0,
        step: 50.0,
    },
    Shade { map: P::Relief, name: "Relief", note: "How hilly it is: hills slow peoples and roads", unit: "m", low: 0.0, high: 8000.0, by: 300.0, step: 50.0 },
    Shade { map: P::Temperature, name: "Temperature", note: "The year's mean: rivers, biomes and peoples follow", unit: "°C", low: -80.0, high: 60.0, by: 5.0, step: 1.0 },
    Shade { map: P::TemperatureRange, name: "Seasons", note: "How far the warmest month is from the coldest", unit: "°C", low: 0.0, high: 75.0, by: 5.0, step: 1.0 },
    Shade { map: P::SstAnomaly, name: "Warm and cold seas", note: "How much warmer currents leave the sea than its latitude", unit: "°C", low: -20.0, high: 20.0, by: 3.0, step: 0.5 },
    Shade { map: P::Precipitation, name: "Rain", note: "The year's: rivers, biomes and peoples follow", unit: "mm", low: 0.0, high: 12_000.0, by: 500.0, step: 100.0 },
    Shade { map: P::PrecipitationWarmShare, name: "Rain in the warm half", note: "The share that falls in the warmer half of the year", unit: "", low: 0.0, high: 1.0, by: 0.2, step: 0.05 },
    Shade { map: P::SettledYears, name: "Years settled", note: "How long people have lived there", unit: "years", low: 0.0, high: 65_000.0, by: 2000.0, step: 500.0 },
    Shade { map: P::Technology, name: "Technology", note: "From 1 tribal, 3 medieval and 5 modern to 6: how many live there follows", unit: "", low: 1.0, high: 6.0, by: 1.0, step: 0.5 },
    Shade { map: P::Population, name: "People", note: "To a square kilometre: towns and roads follow", unit: "/km²", low: 0.0, high: 6000.0, by: 20.0, step: 5.0 },
    Shade { map: P::ZonalWind, name: "Winds by latitude", note: "Eastward: bands of cloud follow", unit: "m/s", low: -200.0, high: 200.0, by: 30.0, step: 5.0 },
    Shade { map: P::CloudBands, name: "Cloud bands", note: "From dark belts at 0 to bright zones at 1", unit: "", low: 0.0, high: 1.0, by: 0.2, step: 0.05 },
];

/// What there is to know of `map`, if it is one to paint.
#[must_use]
pub fn shade(map: P) -> Option<&'static Shade> {
    SHADES.iter().find(|s| s.map == map)
}
