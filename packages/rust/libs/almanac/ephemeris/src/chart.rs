//! A world's sky for drawing it from any place at any hour: what does not change from night to
//! night (the stars, constellations, other galaxies, nebulae, globular clusters and the
//! galaxy's glow) worked out once ([`Charted`]), and what does on any day (the system's stars,
//! planets and moons, and the world's clock) on asking ([`Charted::chart`]).
//!
//! Positions are the world's right ascension and declination ([`crate::sky`]). Where they
//! stand in a place's sky follows from the local sidereal angle: the Sun's right ascension
//! plus its hour angle, which grows by a full turn each solar day and is a half turn at local
//! noon. The world's clock gives the day's fraction at the prime meridian (`of_day`); a
//! place's is that plus its longitude's share of a turn.

use crate::date::{Dated, On, Reckoning};
use crate::sky::{self, Figure, Kind, Sky};
use crate::{Calendar, Result};
use geoforge_body::SolarSystem;
use geoforge_core::key::Key;
use geoforge_store::World;
use serde::Serialize;

/// Nebulae and clusters fainter than this are left off.
const DEEP_LIMIT: f64 = 9.0;
/// Stars this bright and named are labelled.
const NAMED_TO: f64 = 2.0;

/// A world's sky, its unchanging part worked out.
pub struct Charted {
    sky: Sky,
    figures: Vec<Figure>,
    deep: Vec<Deep>,
    system: SolarSystem,
    world: Key,
    calendar: Calendar,
    reckoning: Reckoning,
}

/// Something of the system in the sky on a day.
#[derive(Debug, Clone, Serialize)]
pub struct Body {
    pub name: String,
    /// sun, planet or moon.
    pub kind: Kind,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub v: f64,
    /// For its colour: the star's, or the light it reflects.
    pub temperature_k: f64,
    /// Share of its face lit (planets and moons).
    pub lit: Option<f64>,
}

/// A galaxy, nebula or globular cluster in the sky.
#[derive(Debug, Clone, Serialize)]
pub struct Deep {
    pub name: String,
    /// galaxy, globular, or a nebula's kind (emission, reflection, dark, planetary,
    /// supernova_remnant).
    pub kind: String,
    pub ra_deg: f64,
    pub dec_deg: f64,
    /// `None` for a dark cloud.
    pub v: Option<f64>,
    pub radius_deg: f64,
}

/// A world's sky on a day.
#[derive(Debug, Clone, Serialize)]
pub struct Chart {
    /// Earth days from the present.
    pub day: f64,
    /// Its date.
    pub when: Dated,
    /// The share of the local day passed at the prime meridian (0 midnight, 0.5 noon), and
    /// the solar day's length; `None` for a world that keeps one face to its star.
    pub of_day: f64,
    pub solar_day_h: Option<f64>,
    /// The naked-eye stars, brightest first: right ascension, declination (degrees), visual
    /// magnitude and temperature (K), four numbers each.
    pub stars: Vec<f32>,
    /// The named stars brighter than second magnitude: their place in `stars`, and name.
    pub named: Vec<(usize, String)>,
    pub figures: Vec<Figure>,
    pub bodies: Vec<Body>,
    pub deep: Vec<Deep>,
    /// The yearly path of the brightest of the system's stars, every 5°.
    pub ecliptic: Vec<(f64, f64)>,
}

impl Charted {
    /// The sky of `world`.
    ///
    /// # Errors
    /// If the world has no system or its galaxy's documents do not read.
    pub fn of(world: &World) -> Result<Self> {
        let system = world.load_system()?.ok_or_else(|| crate::Error::Invalid("this world has no solar system, so no sky".into()))?;
        let field = sky::starfield(world)?;
        let key = world.manifest.focus;
        let sky = sky::sky(&system, key, 0.0, 0.0, &field).map_err(crate::Error::Invalid)?;
        let body = world.load_body()?;
        let figures = sky.figures(&sky.constellations_or_automatic(world.load_constellations()?), &field);
        let galaxy = system.root.placement.and_then(|a| geoforge_universe::resolve::galaxy(&a).ok());
        let patch = |name: String, kind: String, ra_deg, dec_deg, v, radius_deg| Deep { name, kind, ra_deg, dec_deg, v, radius_deg };
        let mut deep: Vec<Deep> = sky.galaxies.iter().map(|g| patch(g.name.clone(), "galaxy".into(), g.ra_deg, g.dec_deg, Some(g.v), g.size_deg / 2.0)).collect();
        deep.extend(sky.nebulae(&field, DEEP_LIMIT).into_iter().map(|n| patch(n.name, n.kind, n.ra_deg, n.dec_deg, n.v, n.radius_deg)));
        if let Some(g) = &galaxy {
            deep.extend(sky.globulars(g, &field, DEEP_LIMIT).into_iter().map(|c| patch(c.name, "globular".into(), c.ra_deg, c.dec_deg, Some(c.v), c.radius_deg)));
        }
        Ok(Self { sky, figures, deep, calendar: Calendar::of_body(&body), reckoning: Reckoning::of(&body, Some(&system)), system, world: key })
    }

    /// The sky on the date `on`.
    ///
    /// # Errors
    /// If it is no date here ([`Reckoning::day`]).
    pub fn chart_on(&self, on: On) -> Result<Chart> {
        Ok(self.chart(self.reckoning.day(on)?))
    }

    /// The sky on `day` (Earth days from the present).
    #[must_use]
    pub fn chart(&self, day: f64) -> Chart {
        let s = &self.sky;
        let of_day = self.calendar.solar_day_h.map_or(0.5, |h| (day * 24.0 / h).rem_euclid(1.0));
        let named = s.stars.iter().enumerate().filter(|(_, o)| o.v <= NAMED_TO).filter_map(|(i, o)| o.name.clone().map(|n| (i, n))).collect();
        let bodies = sky::bodies_on(&self.system, self.world, day, &s.frame.equatorial)
            .into_iter()
            .filter(|b| b.visible() || b.kind == Kind::Sun)
            .map(|b| Body { name: b.name.unwrap_or_default(), kind: b.kind, ra_deg: b.ra_deg, dec_deg: b.dec_deg, v: b.v, temperature_k: b.temperature_k, lit: b.lit })
            .collect();
        Chart {
            day,
            when: self.reckoning.date(day),
            of_day,
            solar_day_h: self.calendar.solar_day_h,
            stars: s.stars.iter().flat_map(|o| [o.ra_deg, o.dec_deg, o.v, o.temperature_k].map(|x| x as f32)).collect(),
            named,
            figures: self.figures.clone(),
            bodies,
            deep: self.deep.clone(),
            ecliptic: s.ecliptic.iter().step_by(5).copied().collect(),
        }
    }

    /// The galaxy's glow and the zodiacal light, `width` by half as tall in right ascension
    /// (360° at the left edge) and declination (+90° at the top), as sRGB: a cool white for
    /// the starlight, warm for the dust's.
    #[must_use]
    pub fn glow(&self, width: usize) -> Vec<[u8; 3]> {
        let h = width / 2;
        let (glow, dust) = (self.sky.glow(width, h), self.sky.zodiacal(width, h));
        glow.iter()
            .zip(&dust)
            .map(|(&g, &z)| {
                let (g, z) = (f64::from(g).powf(0.7), f64::from(z).min(1.0).powf(0.7));
                [g * 150.0 + z * 120.0, g * 160.0 + z * 105.0, g * 185.0 + z * 80.0].map(|c| c.min(255.0) as u8)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::seed::Seed;

    /// Earth's sky as the Solar System archetype has it: thousands of stars, the bright ones
    /// named, the Sun and the Moon on the day, constellations, other galaxies; the day's
    /// fraction and the glow as wide as asked.
    #[test]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-SKY-006"))]
    fn a_sky_charted() {
        let dir = std::env::temp_dir().join(format!("geoforge-chart-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (system, body) = geoforge_bodies::sol::archetype(Seed(1), geoforge_body::Archetype::Earth);
        let grid = geoforge_core::grid::GridSpec::Equirect { width: 32, height: 16 };
        let manifest = geoforge_store::Manifest {
            schema_version: geoforge_core::SCHEMA_VERSION,
            code_version: String::new(),
            root_seed: Seed(1),
            focus: body.key,
            focus_name: body.name.clone(),
            grid,
            params: Default::default(),
            sources: Default::default(),
            provenance: Default::default(),
            not_applicable: Default::default(),
            address: None,
            made_with: None,
        };
        let world = World::create(&dir, manifest, Some(&system), &body).unwrap();
        let c = Charted::of(&world).unwrap();
        let chart = c.chart(10.25);
        assert!(chart.stars.len() / 4 > 2000, "{} stars", chart.stars.len() / 4);
        assert!(!chart.named.is_empty() && chart.named.iter().all(|&(i, _)| chart.stars[4 * i + 2] <= 2.0), "named stars are bright");
        assert!(chart.bodies.iter().any(|b| b.kind == Kind::Sun) && chart.bodies.iter().any(|b| b.kind == Kind::Moon));
        assert!(!chart.figures.is_empty() && chart.deep.iter().any(|d| d.kind == "galaxy"));
        assert!((0.0..1.0).contains(&chart.of_day) && chart.solar_day_h.is_some_and(|h| (h - 24.0).abs() < 0.1));
        assert_eq!(c.glow(64).len(), 64 * 32);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
