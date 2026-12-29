//! How high the ground stands where plates converge, by how fast they do.

/// How high the cordillera stands over its plain, m, where convergence is slow (the Cascades)
/// and fast (the Andes).
pub const ANDEAN_ARC_M: (f64, f64) = (1000.0, 4000.0);

/// The shape of a continent–continent collision, across the boundary.
///
/// One plate goes under the other: its upper crust is stacked into a steep **front range**
/// across the boundary (the Himalaya, the Zagros, the Alps), whose load bends the lower
/// plate into a **foreland basin** (the Ganges plain, Mesopotamia). Behind the range the
/// push may squeeze weak ground into a **plateau**  this high.
///
/// Faster convergence builds higher. On Earth at half a degree, with PB2002's normal rates:
/// the Alps (~0.5 cm/yr) a 2 km range, the Himalaya (~4.5 cm/yr) a 4 km range before Tibet,
/// 4.5 km above the continental base. Peaks rise above these means. Heights are for Earth's
/// gravity; multiply by [`geoforge_surface_common::relief::relief_scale`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Collision {
    /// Width of the front range on the upper plate, km.
    pub range_km: f64,
    /// Width of the foreland basin on the lower plate, km.
    pub foreland_km: f64,
    /// Crest of the front range above the continental base, m.
    pub range_m: f64,
    /// Plateau surface above the continental base (itself 0.3–0.9 km), m.
    pub plateau_m: f64,
    /// Deepest point of the foreland basin below the continental base, m (sediment-filled).
    pub foreland_m: f64,
}

impl Collision {
    #[must_use]
    pub fn at_rate(rate_cm_yr: f64) -> Self {
        let r = rate_cm_yr.max(0.0);
        let ramp = |lo: f64, hi: f64| ((r - lo) / (hi - lo)).clamp(0.0, 1.0);
        Self {
            range_km: (100.0 + 25.0 * r).min(250.0),
            foreland_km: (150.0 + 30.0 * r).min(350.0),
            range_m: 2000.0 + 2000.0 * ramp(0.5, 4.0),
            plateau_m: 4500.0 * smooth(ramp(2.0, 4.0)),
            foreland_m: 250.0,
        }
    }
}

fn smooth(t: f64) -> f64 {
    t * t * (3.0 - 2.0 * t)
}
