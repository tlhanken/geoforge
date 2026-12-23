//! The kinds of ground there are to paint with.

use geoforge_products::surface::GeologicProvince as G;
use serde::Serialize;

/// A setting of a kind of ground, and what it starts at.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Slider {
    pub low: f64,
    pub high: f64,
    pub start: f64,
}

/// A kind of ground, as a painter knows it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Ground {
    pub kind: G,
    pub name: &'static str,
    /// What comes of it.
    pub note: &'static str,
    /// How fast the ground is squeezed, cm a year, where that sets its height.
    pub rate: Option<Slider>,
    /// Its age, million years, where that shows, and the age it has where it does not.
    pub age: Option<Slider>,
    pub age_ma: f64,
}

const fn slider(low: f64, high: f64, start: f64) -> Option<Slider> {
    Some(Slider { low, high, start })
}

/// Heights in the notes are above a plain's, as they come out at Earth's gravity.
pub const GROUNDS: [Ground; 9] = [
    Ground { kind: G::CollisionOrogen, name: "Mountain range", note: "Stands 2 to 4 km over a plain, more the faster it is squeezed", rate: slider(0.5, 6.0, 3.0), age: None, age_ma: 20.0 },
    Ground { kind: G::OrogenicPlateau, name: "High plateau", note: "Stands 2 to 4.5 km over a plain, and is level on top", rate: slider(3.0, 4.5, 4.5), age: None, age_ma: 30.0 },
    Ground { kind: G::VolcanicArc, name: "Volcanic arc", note: "A range of volcanoes 1 to 4 km over a plain; islands at sea", rate: slider(2.0, 8.0, 6.0), age: None, age_ma: 20.0 },
    Ground { kind: G::BasementUplift, name: "Block mountains", note: "Stand about 1.5 km over a plain", rate: None, age: None, age_ma: 60.0 },
    Ground { kind: G::PaleoOrogen, name: "Worn-down range", note: "Old hills about 500 m over a plain, lower the older they are", rate: None, age: slider(100.0, 1000.0, 300.0), age_ma: 300.0 },
    Ground { kind: G::Platform, name: "Plain", note: "Low, flat, stable land; at sea its shelf takes the outer 250 km", rate: None, age: None, age_ma: 1000.0 },
    Ground { kind: G::ContinentalRift, name: "Rift valley", note: "Land pulled apart, its flanks lifted about 400 m", rate: None, age: None, age_ma: 20.0 },
    Ground { kind: G::ExtendedCrust, name: "Continental shelf", note: "About 500 m lower than a plain: shallow sea, unless the ground there is lifted", rate: None, age: None, age_ma: 150.0 },
    Ground { kind: G::AbyssalPlain, name: "Deep sea", note: "Ocean floor, about 4 km down", rate: None, age: None, age_ma: 80.0 },
];
