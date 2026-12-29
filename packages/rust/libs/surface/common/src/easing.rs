//! Smooth ramps between two edges.

/// 0 below `0`, 1 above `1`, and the cubic Hermite step between.
#[must_use]
pub fn smoothstep01(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// 0 below `e0`, 1 above `e1`, and the cubic Hermite step between.
#[must_use]
pub fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    smoothstep01((x - e0) / (e1 - e0))
}

/// d[`smoothstep`]/dx.
#[must_use]
pub fn smoothstep_slope(e0: f64, e1: f64, x: f64) -> f64 {
    let t = (x - e0) / (e1 - e0);
    if (0.0..=1.0).contains(&t) { 6.0 * t * (1.0 - t) / (e1 - e0) } else { 0.0 }
}
