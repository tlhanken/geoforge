//! How much water the air would take from wet ground.

/// Potential evapotranspiration, mm/yr, from mean annual temperature (Thornthwaite-like,
/// calibrated to ~1650 mm at 25 °C, ~720 mm at 10 °C and ~190 mm at 0 °C).
#[must_use]
pub fn pet_mm(t: f64) -> f64 {
    if t <= -5.0 { 0.0 } else { 28.0 * (t + 5.0).powf(1.2) }
}

#[cfg(test)]
mod tests {
    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-EVAPORATION-001"))]
    fn warm_air_dries_more() {
        let pet = super::pet_mm;
        assert!((pet(25.0) - 1650.0).abs() < 80.0 && (pet(10.0) - 720.0).abs() < 30.0 && pet(-5.0) == 0.0);
    }
}
