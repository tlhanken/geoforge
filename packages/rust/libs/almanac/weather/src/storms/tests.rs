use super::*;

/// An Earth-like zonal climate: oceans everywhere but a band of land, westerlies at
/// 35–65°, trades in the tropics.
pub(crate) fn earthlike(seed: u64) -> Atmosphere {
    let season = Box::new(|t: f64| (std::f64::consts::TAU * t / 365.25).sin());
    Atmosphere::from_fn(6371.0, 24.0, 365.25, season, Seed(seed), |lat, lon| {
        let a = lat.abs();
        let wind = if a < 30.0 {
            [-6.0, -2.0 * lat.signum()]
        } else if a < 65.0 {
            [7.0, 0.5 * lat.signum()]
        } else {
            [-3.0, 0.0]
        };
        Local { mean_c: 30.0 - 0.0055 * a * a, range_c: 2.0 + a * 0.4, land: (0.0..40.0).contains(&lon) && a < 60.0, height_m: 0.0, wind_jan: wind, wind_jul: wind }
    })
}

/// The same with a 3000 m north–south range at 0–6°E from 35° to 65°N.
fn with_range(seed: u64) -> Atmosphere {
    let base = earthlike(seed);
    let season = Box::new(|t: f64| (std::f64::consts::TAU * t / 365.25).sin());
    Atmosphere::from_fn(6371.0, 24.0, 365.25, season, Seed(seed), |lat, lon| {
        let i = base.cell(lat, lon);
        let high = (0.0..6.0).contains(&lon) && (35.0..65.0).contains(&lat);
        Local { mean_c: base.mean_c[i], range_c: base.range_c[i], land: base.land[i] || high, height_m: if high { 3000.0 } else { 0.0 }, wind_jan: base.wind_jan[i], wind_jul: base.wind_jul[i] }
    })
}

/// A range turns lows aside: far fewer cross it still deep, and more form in its lee.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-STORMS-002"))]
fn mountains_steer_storms() {
    let crossing = |atm: &Atmosphere| {
        let storms = atm.storms(0.0, 365.0);
        let crossed = storms.iter().filter(|s| s.kind == StormKind::Low && s.track.iter().any(|f| (1.0..5.0).contains(&f.lon) && (38.0..62.0).contains(&f.lat) && f.depth_hpa > 8.0)).count();
        let lee = storms.iter().filter(|s| s.kind == StormKind::Low && (6.0..12.0).contains(&s.track[0].lon) && (35.0..65.0).contains(&s.track[0].lat)).count();
        (crossed, lee)
    };
    let (flat, ridge) = (crossing(&earthlike(3)), crossing(&with_range(3)));
    assert!(ridge.0 * 3 < flat.0, "crossing deep: {} flat, {} with the range", flat.0, ridge.0);
    assert!(ridge.1 > flat.1, "born in the lee: {} flat, {} with the range", flat.1, ridge.1);
}

/// About 5 lows a day across both hemispheres and tens of tropical cyclones a year;
/// lows drift east, tropical cyclones start west.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-STORMS-001"))]
fn storms_are_born_and_move() {
    let atm = earthlike(5);
    let storms = atm.storms(0.0, 365.0);
    let lows: Vec<_> = storms.iter().filter(|s| s.kind == StormKind::Low).collect();
    let tropical: Vec<_> = storms.iter().filter(|s| s.kind == StormKind::TropicalCyclone).collect();
    let per_day = lows.len() as f64 / 375.0;
    assert!((2.5..8.0).contains(&per_day), "{per_day} lows a day");
    // Nearly all ocean and warmer than Earth's tropics: more than Earth's 85.
    assert!((30..400).contains(&tropical.len()), "{} tropical cyclones", tropical.len());
    let east = |s: &&Storm| wrap(s.track.last().unwrap().lon - s.track[0].lon);
    let mean_east = lows.iter().map(east).sum::<f64>() / lows.len() as f64;
    assert!(mean_east > 20.0, "lows drift {mean_east}° east");
    let first_day = |s: &&Storm| wrap(s.track[4].lon - s.track[0].lon);
    assert!(tropical.iter().map(first_day).sum::<f64>() < 0.0, "tropical cyclones start westward");
    assert!(lows.iter().all(|s| (23.5..71.5).contains(&s.track[0].lat.abs())));
}

/// Storms make neighbours' rain alike and distant places' rain unrelated; a deep low
/// brings strong cyclonic winds.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-STORMS-003"))]
fn storms_are_shared_by_neighbours() {
    let atm = earthlike(8);
    let storms = atm.storms(0.0, 200.0);
    let series = |lat: f64, lon: f64| (0..800).map(|k| effect(&storms, lat, lon, f64::from(k) * 0.25, 6371.0, atm.omega).rain).collect::<Vec<_>>();
    let (a, near, far) = (series(50.0, -30.0), series(50.5, -29.0), series(50.0, 60.0));
    let near_r = correlation(&a, &near);
    let far_r = correlation(&a, &far);
    assert!(near_r > 0.7 && far_r < 0.3, "near {near_r}, far {far_r}");
    let fix = Fix { lat: 50.0, lon: 0.0, depth_hpa: 30.0, radius_km: 1000.0 };
    let deep = Storm { name: "Test".into(), kind: StormKind::Low, born_day: 0.0, track: vec![fix, fix] };
    // South of a northern low the wind blows from the west.
    let e = effect(std::slice::from_ref(&deep), 45.0, 0.0, 0.1, 6371.0, atm.omega);
    assert!(e.wind[0] > 8.0 && e.pressure_hpa < -15.0, "{e:?}");
}

/// Cyclone rates come out where the storms go: none in high latitudes, some in the
/// tropics; fast enough for ten years.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-STORMS-004"))]
fn cyclone_rates_follow_tracks() {
    let atm = earthlike(6);
    let start = std::time::Instant::now();
    let rates = atm.cyclone_rates(10.0);
    assert!(start.elapsed().as_secs_f64() < 60.0, "{:?}", start.elapsed());
    assert_eq!(atm.at(&rates, 70.0, -60.0), 0.0);
    let tropics: f64 = (-170..170).step_by(10).map(|lon| atm.at(&rates, 18.0, f64::from(lon))).sum();
    assert!(tropics > 1.0, "{tropics}");
}

/// A coarse field read between its cells: exact at their centres, halfway between two
/// halfway in value, and across the date line too.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-STORMS-005"))]
fn coarse_fields_are_read_between_cells() {
    let atm = earthlike(6);
    let f: Vec<f64> = (0..atm.rows * atm.cols).map(|i| (i % atm.cols) as f64 + 100.0 * (i / atm.cols) as f64).collect();
    let i = 20 * atm.cols + 7;
    let (lat, lon) = atm.centre(i);
    assert!((atm.sample(&f, lat, lon) - f[i]).abs() < 1e-9);
    assert!((atm.sample(&f, lat, lon + COARSE_DEG / 2.0) - (f[i] + 0.5)).abs() < 1e-9);
    assert!((atm.sample(&f, lat - COARSE_DEG / 2.0, lon) - (f[i] + 50.0)).abs() < 1e-9);
    let edge = atm.sample(&f, lat, 180.0);
    assert!((edge - (f[20 * atm.cols] + f[20 * atm.cols + atm.cols - 1]) / 2.0).abs() < 1e-9, "{edge}");
}

pub(crate) fn correlation(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let cov: f64 = a.iter().zip(b).map(|(x, y)| (x - ma) * (y - mb)).sum();
    let (va, vb) = (a.iter().map(|x| (x - ma).powi(2)).sum::<f64>(), b.iter().map(|y| (y - mb).powi(2)).sum::<f64>());
    cov / (va * vb).sqrt().max(1e-12)
}
