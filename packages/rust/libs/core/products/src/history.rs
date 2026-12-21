//! A world's past (`past_events`): events on today's map, stored as a GeoJSON
//! FeatureCollection so any GIS opens and edits it. Data only; the history layer compiles them.

use serde::{Deserialize, Serialize};

/// A world's past: its events, in no particular order.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(tag = "type", rename = "FeatureCollection")]
pub struct PastEvents {
    pub features: Vec<PastEvent>,
}

/// One event: where it lies on today's map and what it was.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename = "Feature")]
pub struct PastEvent {
    pub geometry: Geometry,
    pub properties: EventProperties,
}

/// A GeoJSON geometry: longitude and latitude in degrees.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type")]
pub enum Geometry {
    Point {
        coordinates: [f64; 2],
    },
    /// Points standing for an area, each covering the event's radius or width round it.
    MultiPoint {
        coordinates: Vec<[f64; 2]>,
    },
    LineString {
        coordinates: Vec<[f64; 2]>,
    },
    /// The outer ring first; any later rings are holes.
    Polygon {
        coordinates: Vec<Vec<[f64; 2]>>,
    },
}

/// An event's properties: an optional name and what it was.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EventProperties {
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub name: String,
    #[serde(flatten)]
    pub kind: EventKind,
}

/// What an event was, with its dates (Ma before the world's present).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EventKind {
    /// An old block, strong and cold (an area).
    Craton { age_ma: f64 },
    /// Crust welded on: an area, or points each covering `radius_km` round it.
    Terrane {
        age_ma: f64,
        origin: TerraneOrigin,
        #[serde(default)]
        radius_km: f64,
    },
    /// Two continents met: a belt along the line, its lithosphere reworked across the width,
    /// carrying an optional piled crustal root thickness (`root_km`) when known.
    Collision {
        age_ma: f64,
        width_km: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        root_km: Option<f64>,
    },
    /// An ocean slab went down the line (the former trench) from `from_ma` to `to_ma`, under
    /// the plate on the `upper` side, heating it out to `reach_km`.
    Subduction { from_ma: f64, to_ma: f64, upper: Side, reach_km: f64 },
    /// Continental crust stretched by `beta` (an area, or a line `width_km` wide).
    Rift {
        age_ma: f64,
        beta: f64,
        #[serde(default)]
        failed: bool,
        #[serde(default)]
        width_km: f64,
    },
    /// A plume's head arrived (a point), adding `added_km` of crust within `radius_km`.
    PlumeHead { age_ma: f64, radius_km: f64, added_km: f64 },
}

/// Where a terrane came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TerraneOrigin {
    Arc,
    Ocean,
    Microcontinent,
}

/// A side of a line, looking along it from its first point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Side {
    Left,
    Right,
}

impl EventKind {
    /// How far round each of its points the event reaches, km, where it is given as points.
    #[must_use]
    pub fn reach_km(&self) -> f64 {
        match *self {
            EventKind::Craton { .. } => 0.0,
            EventKind::Terrane { radius_km, .. } | EventKind::PlumeHead { radius_km, .. } => radius_km,
            EventKind::Collision { width_km, .. } | EventKind::Rift { width_km, .. } => width_km / 2.0,
            EventKind::Subduction { reach_km, .. } => reach_km,
        }
    }

    /// When the event last heated or reworked the lithosphere it covers, Ma.
    #[must_use]
    pub fn heated_ma(&self) -> f64 {
        match *self {
            EventKind::Craton { age_ma } | EventKind::Terrane { age_ma, .. } | EventKind::Collision { age_ma, .. } | EventKind::Rift { age_ma, .. } | EventKind::PlumeHead { age_ma, .. } => age_ma,
            EventKind::Subduction { to_ma, .. } => to_ma,
        }
    }
}
