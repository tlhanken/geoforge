//! Heat that the sea's overturning carries from latitude to latitude.
//!
//! Gyres only move a band's warmth about within it, but an overturning brings water from far
//! equatorward and gives its heat up in the band where it sinks. The cold water that sank rises
//! again through the rest of the world's sea, which pays for that heat. So a world whose
//! overturning sinks in one hemisphere has that hemisphere the warmer, as Earth's north is, and
//! its rain belt standing on the warmer side of the equator (Frierson et al. 2013).

use geoforge_atmosphere::{Atmo, Radiation};

/// Heat the sea gives the air per degree that its water comes warmer than its band, W/m²/K.
/// Earth's Atlantic gives up about 0.45 PW so, near the 0.5 PW measured crossing 47°N.
const GIVEN_UP: f64 = 15.0;
/// How many times further the rain belt moves than the latitude where the balance is warmest:
/// most of the heat the tropics take in goes into the sea, and only the air's own share of it
/// stands against the flow across the equator (Bischoff & Schneider 2014).
const RAIN_FOLLOWS: f64 = 3.5;
/// The rain belt's furthest mean latitude from the equator, degrees.
const FURTHEST_DEG: f64 = 8.0;
/// Latitudes that tell where near the equator the balance is warmest, degrees.
const TROPICS_DEG: f64 = 10.0;

/// The annual balance by latitude with the overturning's heat in it.
pub(crate) struct Latitudes {
    /// Sea-level temperature by row and its global mean, °C.
    pub t: Vec<f64>,
    pub mean: f64,
    /// Mean latitude of the rain belt over the year, degrees.
    pub lean: f64,
    /// How much of the warmth brought to each row's sea its balance already has, K.
    had: Vec<f64>,
}

impl Latitudes {
    /// From the sea-surface departures `sst` that the currents bring, K above the balance: a
    /// band's mean departure is heat from other bands.
    pub(crate) fn new(a: &Atmo, radiation: &Radiation, sst: &[f64]) -> Self {
        let g = &a.g;
        let lats: Vec<f64> = (0..g.h).map(|y| g.lat(y)).collect();
        let (sea, brought): (Vec<f64>, Vec<f64>) = (0..g.h)
            .map(|y| {
                let row = y * g.w..(y + 1) * g.w;
                let (area, sum) = row.filter(|&i| a.land[i] < 0.5).fold((0.0, 0.0), |(n, s), i| (n + 1.0, s + sst[i]));
                (area / g.w as f64, if area > 0.0 { sum / area } else { 0.0 })
            })
            .unzip();
        let over_sea = |f: &dyn Fn(usize) -> f64| lats.iter().enumerate().map(|(y, l)| l.to_radians().cos() * sea[y] * f(y)).sum::<f64>();
        let paid = over_sea(&|y| brought[y]) / over_sea(&|_| 1.0).max(1e-9);
        let heat: Vec<f64> = brought.iter().zip(&sea).map(|(b, s)| GIVEN_UP * s * (b - paid)).collect();
        let (before, _) = radiation.zonal_temperature(&lats);
        let (t, mean) = radiation.zonal_temperature_with(&lats, &heat);
        // Water is never colder than freezing: a band still below it has none of the warmth.
        let water = |t: f64| t.max(crate::SEA_FREEZE_C);
        let had = (0..g.h)
            .map(|y| {
                let (low, high) = (brought[y].min(0.0), brought[y].max(0.0));
                (water(t[y]) - water(before[y])).clamp(low, high)
            })
            .collect();
        Self { lean: lean(&lats, &t), t, mean, had }
    }

    /// `sst` as departures from this balance.
    pub(crate) fn departures(&self, a: &Atmo, sst: &[f64]) -> Vec<f64> {
        sst.iter().enumerate().map(|(i, v)| if a.land[i] < 0.5 { v - self.had[i / a.g.w] } else { *v }).collect()
    }
}

/// Mean latitude of the rain belt under a balance `t` at `lats`: on the side of the equator that
/// is warmer.
fn lean(lats: &[f64], t: &[f64]) -> f64 {
    let at = |lat: f64| crate::interpolate(lats, t, lat);
    let (north, south) = (at(TROPICS_DEG), at(-TROPICS_DEG));
    let bulge = 2.0 * at(0.0) - north - south;
    // A world lit mostly at its poles has no such belt.
    if bulge < 0.1 { 0.0 } else { (RAIN_FOLLOWS * 0.5 * TROPICS_DEG * (north - south) / bulge).clamp(-FURTHEST_DEG, FURTHEST_DEG) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_atmosphere::AtmoGrid;

    /// Water brought into the far north warms the north, cools the south by what it cost, leaves
    /// the world about as warm, and draws the rain belt north; none brought changes nothing.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CURRENTS-009"))]
    #[cfg_attr(any(), bloomery("SURFACE-CLIMATE-CURRENTS-010"))]
    fn overturning_warms_one_hemisphere_at_the_others_cost() {
        let g = AtmoGrid::new(2.0);
        let a = Atmo { g, wet: true, land: vec![0.0; g.len()], elev: vec![0.0; g.len()] };
        let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(1), "Earth");
        let radiation = Radiation::for_body(&body, 3.2, 0.0);
        let even = Latitudes::new(&a, &radiation, &vec![0.0; g.len()]);
        let sst: Vec<f64> = (0..g.len()).map(|i| if (55.0..70.0).contains(&g.lat(i / g.w)) && g.lon(i % g.w).abs() < 30.0 { 8.0 } else { 0.0 }).collect();
        let drawn = Latitudes::new(&a, &radiation, &sst);
        assert!(even.lean.abs() < 1e-3, "an even world's rain belt at {:.3}", even.lean);
        let change = |lat: f64| {
            let y = g.index(lat, 0.0) / g.w;
            drawn.t[y] - even.t[y]
        };
        assert!(change(61.0) > 1.0 && change(-61.0) < -0.2, "61°N {:+.2}, 61°S {:+.2}", change(61.0), change(-61.0));
        assert!((drawn.mean - even.mean).abs() < 0.5, "the world {:+.2}", drawn.mean - even.mean);
        assert!((0.5..FURTHEST_DEG).contains(&drawn.lean), "rain belt at {:.2}", drawn.lean);
    }
}
