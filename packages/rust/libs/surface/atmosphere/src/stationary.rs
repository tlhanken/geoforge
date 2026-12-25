//! Stationary planetary waves, the equatorial Walker circulation and broad-scale continental
//! surface drag.
//!
//! Seasonal land–sea heating contrasts raise planetary geopotential anomalies: summer
//! continental lows (amplified over elevated plateaus), winter continental highs, compensating
//! subtropical ocean anticyclones (intensified over cooler eastern waters) and winter subpolar
//! ocean lows. Turning the anomaly into a streamfunction keeps the stationary eddies strictly
//! non-divergent (`flow::from_streamfunction`), avoiding the equatorial beta-divergence blowup
//! of linear friction balance. A small cross-isobaric Ekman flow is added and damped over dry
//! shallow summer lowlands. Along the equator, SST and lowland heating contrasts drive a
//! Gill (1980) zonal Walker overturning circulation.

use super::cells::Season;
use super::flow::from_streamfunction;
use super::grid::{Atmo, AtmoGrid};
use std::f64::consts::PI;

/// Reference trade-wind speed, m/s (matches the climate layer's `WIND_REF_M_S`).
pub const TRADE_WIND_M_S: f64 = 8.0;

/// Earth's sidereal rotation rate, rad/s.
const OMEGA_EARTH: f64 = 2.0 * PI / (23.934 * 3600.0);
/// Geopotential anomaly scales, m²/s² (≈ 10–20 hPa at sea level).
const SUMMER_LOW_M2_S2: f64 = 1650.0;
const WINTER_HIGH_M2_S2: f64 = 1700.0;
const SUBTROPICAL_HIGH_M2_S2: f64 = 1050.0;
const SUBTROPICAL_SST_M2_S2_K: f64 = 250.0;
/// Planetary smoothing scale for thermal pressure, degrees.
const PRESSURE_SMOOTH_DEG: f64 = 15.0;
/// Equatorial smoothing latitude for the streamfunction, sin(22°).
const PSI_EQ_FLOOR: f64 = 0.375;
/// Small cross-isobaric Ekman mobility relative to geostrophic flow.
const EKMAN_MOBILITY: f64 = 0.08;
/// Equatorial Walker divergence coupling per unit heating anomaly, s⁻¹ (Gill 1980).
const WALKER_ALPHA_S: f64 = 1.0e-6;
/// Highest zonal wavenumber solved in the Walker DFT.
const WALKER_MODES: usize = 12;
/// Continental surface drag strength and smoothing scale (broad scale prevents coastal spikes).
const LAND_DRAG_SHARE: f64 = 0.28;
const LAND_DRAG_SMOOTH_DEG: f64 = 6.0;

/// Stationary eddy winds and their rotational meridional component, in trade-wind units.
#[derive(Debug, Clone)]
pub struct Stationary {
    pub wind: Vec<(f64, f64)>,
    pub v_rot: Vec<f64>,
}

/// Three passes of `blur` with radius `sigma_deg / res`, matching a Gaussian of standard
/// deviation ≈ `sigma_deg` (each discrete box has variance `r(r+1)/3`, so three sum to `r(r+1)`).
fn gauss_smooth(g: &AtmoGrid, f: &[f64], sigma_deg: f64) -> Vec<f64> {
    let r = (sigma_deg / g.res).round().max(1.0) as usize;
    g.blur(&g.blur(&g.blur(f, r), r), r)
}

/// Remove the zonal mean from each latitude row so waves reflect zonal contrast only.
fn remove_zonal_mean(g: &AtmoGrid, f: &mut [f64]) {
    for y in 0..g.h {
        let row = &mut f[y * g.w..(y + 1) * g.w];
        let mean = row.iter().sum::<f64>() / g.w as f64;
        for v in row {
            *v -= mean;
        }
    }
}

/// Summer land-heating weight (0–1), peaking around 28° in the summer hemisphere.
fn summer_weight(lat: f64, sign: f64) -> f64 {
    let lat_s = lat * sign;
    (-((lat_s - 28.0) / 15.0).powi(2)).exp() * ((lat_s + 5.0) / 10.0).clamp(0.0, 1.0)
}

/// Winter land-cooling weight (0–1), peaking around 50° in the winter hemisphere.
fn winter_weight(lat: f64, sign: f64) -> f64 {
    let lat_s = lat * sign;
    (-((lat_s + 50.0) / 20.0).powi(2)).exp() * ((5.0 - lat_s) / 10.0).clamp(0.0, 1.0)
}

/// Spherical gradient `(∂f/∂x, ∂f/∂y)` in units of `f` per metre.
fn sph_grad(g: &AtmoGrid, radius_km: f64, f: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let r = radius_km * 1000.0;
    let dphi = g.res.to_radians();
    let (mut gx, mut gy) = (vec![0.0; g.len()], vec![0.0; g.len()]);
    for y in 0..g.h {
        let cosl = g.lat(y).to_radians().cos().max(0.05);
        let (yn, ys) = (y.saturating_sub(1), (y + 1).min(g.h - 1));
        let dy = (ys - yn).max(1) as f64 * dphi * r;
        for x in 0..g.w {
            let i = y * g.w + x;
            let (xw, xe) = ((x + g.w - 1) % g.w, (x + 1) % g.w);
            gx[i] = (f[y * g.w + xe] - f[y * g.w + xw]) / (2.0 * dphi * r * cosl);
            gy[i] = (f[yn * g.w + x] - f[ys * g.w + x]) / dy;
        }
    }
    (gx, gy)
}

/// Planetary thermal geopotential anomaly `P*` (m²/s²), zero zonal mean per latitude row.
#[must_use]
pub fn thermal_pressure(a: &Atmo, season: &Season, sst: Option<&[f64]>, monsoon: f64, subtropical_highs: f64) -> Vec<f64> {
    let g = &a.g;
    if season.locked.is_some() {
        return vec![0.0; g.len()];
    }
    let monsoon_scale = (monsoon / 0.7).clamp(0.0, 2.0);
    let seas_scale = (season.cells.swing().abs() / 7.0).clamp(0.0, 1.5);
    let sub_scale = (subtropical_highs / 0.5).max(0.0);
    let sub_lat = season.cells.hadley + 1.0;
    let p_raw: Vec<f64> = (0..g.len())
        .map(|i| {
            let lat = g.lat(i / g.w);
            let land = a.land[i];
            let lift = 1.0 + 0.85 * (a.elev[i].max(0.0) / 1000.0).min(4.5);
            let land_p = if season.sign == 0.0 {
                0.0
            } else {
                let w_sum = summer_weight(lat, season.sign);
                let w_win = winter_weight(lat, season.sign);
                (-SUMMER_LOW_M2_S2 * w_sum * lift + WINTER_HIGH_M2_S2 * w_win) * monsoon_scale * seas_scale * land
            };
            let sst_i = sst.map_or(0.0, |s| s[i]);
            let sub_lat_here = sub_lat + 0.5 * season.cells.swing() * lat.signum();
            let sub_seas = if season.sign == 0.0 { 1.0 } else { 0.95 + 0.30 * (lat * season.sign / 25.0).clamp(-1.0, 1.0) };
            let sub_band = (-((lat.abs() - sub_lat_here) / 10.0).powi(2)).exp();
            let ocean_p = (SUBTROPICAL_HIGH_M2_S2 - SUBTROPICAL_SST_M2_S2_K * sst_i) * sub_scale * sub_seas * sub_band * (1.0 - land);
            land_p + ocean_p
        })
        .collect();
    let mut p_star = gauss_smooth(g, &p_raw, PRESSURE_SMOOTH_DEG);
    remove_zonal_mean(g, &mut p_star);
    p_star
}

/// Non-divergent geostrophic eddies from `P*` via `flow::from_streamfunction`, in trade units.
#[must_use]
pub fn rotational_flow(g: &AtmoGrid, radius_km: f64, rotation_h: f64, p_star: &[f64]) -> Vec<(f64, f64)> {
    let omega = 2.0 * PI / (rotation_h.abs().max(1.0) * 3600.0);
    let spin_taper = (omega / OMEGA_EARTH).min(1.0);
    let f0 = 2.0 * omega.max(OMEGA_EARTH);
    let s0_sq = PSI_EQ_FLOOR * PSI_EQ_FLOOR;
    let psi_km: Vec<f64> = (0..g.len())
        .map(|i| {
            let sinl = g.lat(i / g.w).to_radians().sin();
            p_star[i] * sinl / (f0 * (sinl * sinl + s0_sq)) * spin_taper / 1000.0
        })
        .collect();
    let open = vec![true; g.len()];
    from_streamfunction(g, radius_km, &open, &psi_km).into_iter().map(|(u, v)| (u / TRADE_WIND_M_S, v / TRADE_WIND_M_S)).collect()
}

/// Small cross-isobaric Ekman flow down `P*`, damped over dry shallow summer lowlands, in trade units.
#[must_use]
pub fn ekman_flow(a: &Atmo, season: &Season, radius_km: f64, rotation_h: f64, p_star: &[f64]) -> Vec<(f64, f64)> {
    let g = &a.g;
    let omega = 2.0 * PI / (rotation_h.abs().max(1.0) * 3600.0);
    let spin_taper = (omega / OMEGA_EARTH).min(1.0);
    let f0 = 2.0 * omega.max(OMEGA_EARTH);
    let seas_on = (season.cells.swing().abs() / 7.0).clamp(0.0, 1.0);
    let (gx, gy) = sph_grad(g, radius_km, p_star);
    (0..g.len())
        .map(|i| {
            let lat = g.lat(i / g.w);
            let sinl = lat.to_radians().sin();
            let ek = EKMAN_MOBILITY * spin_taper / (f0 * (sinl.abs() + 0.35));
            let w_sum = if season.sign == 0.0 { 0.0 } else { summer_weight(lat, season.sign) * seas_on };
            let shallow = 1.0 - 0.70 * w_sum * a.land[i] * (1.0 - a.elev[i].max(0.0) / 2000.0).clamp(0.0, 1.0);
            let s = -ek * shallow / TRADE_WIND_M_S;
            (s * gx[i], s * gy[i])
        })
        .collect()
}

/// Equatorial Walker zonal overturning flow (Gill 1980), in trade-wind units.
/// Converges over warm equatorial SST and lowland tropical continents; diverges over cold
/// tongues and high equatorial plateaus. Zero on dry or tidally locked worlds.
#[must_use]
pub fn walker_flow(a: &Atmo, season: &Season, radius_km: f64, sst: Option<&[f64]>) -> Vec<(f64, f64)> {
    let g = &a.g;
    if season.locked.is_some() || !a.wet {
        return vec![(0.0, 0.0); g.len()];
    }
    let width = 15.0 * (season.cells.hadley / 30.0).clamp(0.5, 2.0);
    let eq_center = 0.30 * season.cells.itcz;
    let eq_wt_row: Vec<f64> = (0..g.h).map(|y| (-((g.lat(y) - eq_center) / width).powi(2)).exp()).collect();
    let q_eq: Vec<f64> = (0..g.len())
        .map(|i| {
            let w = eq_wt_row[i / g.w];
            let sst_i = sst.map_or(0.0, |s| s[i]);
            let land = a.land[i];
            let low = (1.0 - a.elev[i].max(0.0) / 1500.0).clamp(0.0, 1.0);
            let high = ((a.elev[i].max(0.0) - 900.0) / 1400.0).clamp(0.0, 1.0);
            w * (2.0 * sst_i * (1.0 - land) + 0.25 * land * low - 0.8 * land * high)
        })
        .collect();
    let mut q_anom = gauss_smooth(g, &q_eq, 14.0);
    remove_zonal_mean(g, &mut q_anom);
    let r = radius_km * 1000.0;
    let modes = WALKER_MODES.min(g.w / 2);
    let mut out = vec![(0.0, 0.0); g.len()];
    for y in 0..g.h {
        let wt = eq_wt_row[y];
        if wt < 1e-3 {
            continue;
        }
        let cosl = g.lat(y).to_radians().cos().max(0.05);
        let scale = wt * WALKER_ALPHA_S * r * cosl / TRADE_WIND_M_S;
        let row = &q_anom[y * g.w..(y + 1) * g.w];
        for m in 1..=modes {
            let mf = m as f64;
            let (mut am, mut bm) = (0.0, 0.0);
            for (x, &qv) in row.iter().enumerate() {
                let th = 2.0 * PI * x as f64 / g.w as f64;
                am += qv * (mf * th).cos();
                bm += qv * (mf * th).sin();
            }
            let coef = (2.0 / g.w as f64) * scale / (mf + 0.5 / mf);
            for x in 0..g.w {
                let th = 2.0 * PI * x as f64 / g.w as f64;
                out[y * g.w + x].0 += coef * (bm * (mf * th).cos() - am * (mf * th).sin());
            }
        }
    }
    out
}

/// Combined stationary planetary waves (rotational + Ekman + Walker), in trade-wind units.
#[must_use]
pub fn stationary_winds(a: &Atmo, season: &Season, radius_km: f64, rotation_h: f64, sst: Option<&[f64]>, monsoon: f64, subtropical_highs: f64) -> Stationary {
    let g = &a.g;
    if season.locked.is_some() {
        return Stationary { wind: vec![(0.0, 0.0); g.len()], v_rot: vec![0.0; g.len()] };
    }
    let p_star = thermal_pressure(a, season, sst, monsoon, subtropical_highs);
    let rot = rotational_flow(g, radius_km, rotation_h, &p_star);
    let ek = ekman_flow(a, season, radius_km, rotation_h, &p_star);
    let walker = walker_flow(a, season, radius_km, sst);
    let wind = (0..g.len()).map(|i| (rot[i].0 + ek[i].0 + walker[i].0, rot[i].1 + ek[i].1 + walker[i].1)).collect();
    let v_rot = rot.into_iter().map(|(_, v)| v).collect();
    Stationary { wind, v_rot }
}

/// Smooth broad-scale surface roughness drag over continents, quadratic in smoothed land
/// fraction so coastal oceans stay near full speed without sharp coastline spikes.
#[must_use]
pub fn apply_land_drag(a: &Atmo, wind: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let land_s = gauss_smooth(&a.g, &a.land, LAND_DRAG_SMOOTH_DEG);
    wind.iter()
        .zip(&land_s)
        .map(|(&(u, v), &l)| {
            let k = 1.0 - LAND_DRAG_SHARE * l * l;
            (u * k, v * k)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cells::Cells;
    use crate::flow::divergence;

    fn rms(xs: &[f64]) -> f64 {
        (xs.iter().map(|v| v * v).sum::<f64>() / xs.len().max(1) as f64).sqrt()
    }

    /// Relative vorticity on the grid, s⁻¹.
    fn vorticity(g: &AtmoGrid, radius_km: f64, wind: &[(f64, f64)]) -> Vec<f64> {
        let r = radius_km * 1000.0;
        let dphi = g.res.to_radians();
        let mut out = vec![0.0; g.len()];
        for y in 1..g.h - 1 {
            let cosl = g.lat(y).to_radians().cos().max(0.05);
            let cn = g.lat(y - 1).to_radians().cos();
            let cs = g.lat(y + 1).to_radians().cos();
            for x in 0..g.w {
                let (xw, xe) = ((x + g.w - 1) % g.w, (x + 1) % g.w);
                let dv = (wind[y * g.w + xe].1 - wind[y * g.w + xw].1) / (2.0 * dphi);
                let du = (wind[(y - 1) * g.w + x].0 * cn - wind[(y + 1) * g.w + x].0 * cs) / (2.0 * dphi);
                out[y * g.w + x] = (dv - du) / (r * cosl);
            }
        }
        out
    }

    /// A continent spanning 60°W–60°E in northern summer produces a cyclonic summer low over
    /// land, an anticyclonic subtropical ocean high, and keeps eddy divergence RMS well below
    /// eddy vorticity RMS.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-006"))]
    fn stationary_waves_are_predominantly_rotational() {
        let g = AtmoGrid::new(3.0);
        let land: Vec<f64> = (0..g.len())
            .map(|i| {
                let (lat, lon) = (g.lat(i / g.w), g.lon(i % g.w));
                if (10.0..70.0).contains(&lat) && (-60.0..60.0).contains(&lon) { 1.0 } else { 0.0 }
            })
            .collect();
        let a = Atmo { g, wet: true, land, elev: vec![0.0; g.len()] };
        let season = Season::new(&a, 24.0, 6371.0, 23.4, 1.0, 0.7);
        let st = stationary_winds(&a, &season, 6371.0, 24.0, None, 0.7, 0.5);
        // Subtropical ocean anticyclone (ocean spans 60°E–180°–60°W): poleward on west flank (90°E), equatorward on east flank (90°W).
        let v_west = st.wind[g.index(30.0, 90.0)].1;
        let v_east = st.wind[g.index(30.0, -90.0)].1;
        assert!(v_west > 0.0 && v_east < 0.0, "ocean anticyclone: west {v_west:.3} east {v_east:.3}");
        // Summer continent low (around 30°N, 0°E): equatorward on west flank, poleward on east flank.
        let c_west = st.wind[g.index(30.0, -35.0)].1;
        let c_east = st.wind[g.index(30.0, 35.0)].1;
        assert!(c_west < 0.0 && c_east > 0.0, "summer low: west {c_west:.3} east {c_east:.3}");
        // Eddy divergence RMS must stay much smaller than eddy vorticity RMS.
        let open = vec![true; g.len()];
        let depth = vec![1.0; g.len()];
        let wind_ms: Vec<(f64, f64)> = st.wind.iter().map(|&(u, v)| (u * TRADE_WIND_M_S, v * TRADE_WIND_M_S)).collect();
        let div = divergence(&g, 6371.0, &open, &depth, &wind_ms);
        let vort = vorticity(&g, 6371.0, &wind_ms);
        let mid: Vec<usize> = (0..g.len()).filter(|&i| g.lat(i / g.w).abs() < 65.0).collect();
        let div_rms = rms(&mid.iter().map(|&i| div[i]).collect::<Vec<_>>());
        let vort_rms = rms(&mid.iter().map(|&i| vort[i]).collect::<Vec<_>>());
        assert!(vort_rms > 1e-7 && div_rms < 0.35 * vort_rms, "div {div_rms:.2e} vs vort {vort_rms:.2e}");
    }

    /// An equatorial warm-west / cold-east SST dipole drives westward Walker winds between the
    /// poles, converging over the warm pool and diverging over the cold tongue, and vanishes
    /// for uniform SST or tidally locked bodies.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-ATMOSPHERE-CELLS-007"))]
    fn walker_converges_on_warm_pool_and_diverges_on_cold_tongue() {
        let g = AtmoGrid::new(3.0);
        let a = Atmo { g, wet: true, land: vec![0.0; g.len()], elev: vec![0.0; g.len()] };
        let season = Season::zonal(Cells::for_body(24.0, 6371.0, 0.0, 0.0), 0.0, g.w);
        let sst: Vec<f64> = (0..g.len()).map(|i| -2.0 * g.lon(i % g.w).to_radians().sin()).collect();
        let w = walker_flow(&a, &season, 6371.0, Some(&sst));
        // Warm pool at −90°E, cold tongue at +90°E: westward wind at 0°E between them.
        let u_mid = w[g.index(0.0, 0.0)].0;
        assert!(u_mid < -0.1, "easterly Walker wind between cold and warm poles: {u_mid:.3}");
        let open = vec![true; g.len()];
        let depth = vec![1.0; g.len()];
        let w_ms: Vec<(f64, f64)> = w.iter().map(|&(u, v)| (u * TRADE_WIND_M_S, v * TRADE_WIND_M_S)).collect();
        let div = divergence(&g, 6371.0, &open, &depth, &w_ms);
        assert!(div[g.index(0.0, -90.0)] < -2.5e-7, "convergence over warm pool: {}", div[g.index(0.0, -90.0)]);
        assert!(div[g.index(0.0, 90.0)] > 2.5e-7, "divergence over cold tongue: {}", div[g.index(0.0, 90.0)]);
        // Vanishes on uniform SST.
        let flat = walker_flow(&a, &season, 6371.0, Some(&vec![0.0; g.len()]));
        assert!(flat.iter().all(|&(u, v)| u.abs() < 1e-12 && v.abs() < 1e-12));
        // Vanishes on a tidally locked world.
        let mut locked = season;
        locked.locked = Some(crate::cells::Substellar { lon: 0.0, superrotation: 0.0 });
        let wl = walker_flow(&a, &locked, 6371.0, Some(&sst));
        assert!(wl.iter().all(|&(u, v)| u == 0.0 && v == 0.0));
    }
}
