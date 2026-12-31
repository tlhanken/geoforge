//! What runs off the ground: a balance of rain, snow, soil and air, month by month.
//!
//! The year's totals alone make Siberia a swamp, whose mean is below freezing though its summers
//! are dry and warm, and leave nothing in lands whose rain comes in one season, or in winter when
//! the air takes little. So each month's rain wets the soil or lies as snow till the thaw, the air
//! takes what it can from the soil, and the wetter the soil the more runs off (Bergström's HBV).
//!
//! The constants were fitted to the yield of 31 of Earth's river basins under observed rain and
//! warmth (`docs/V2_REALISM.md`).

use crate::evaporation::pet_mm;
use std::f64::consts::{PI, TAU};

/// Water the soil holds, mm, and the share of it from which the air takes all it can.
const SOIL_MM: f64 = 250.0;
const FREELY_FROM: f64 = 0.7;
/// Share of what the air would take that plants and ground give it.
const GIVEN: f64 = 0.95;
/// All precipitation is rain above `SNOW.1` °C and snow below `SNOW.0`.
const SNOW: (f64, f64) = (-2.0, 2.0);
/// Snow a month melts, mm for every °C over the cold at which it starts.
const MELT_MM: f64 = 60.0;
const MELT_FROM: f64 = -1.0;
/// Months, and the years run for soil and snow to settle.
const MONTHS: usize = 12;
const YEARS: usize = 4;
/// Steps a month is taken in.
const STEPS: usize = 2;

/// A place's year.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Year {
    /// Mean temperature, °C, and warmest month less coldest.
    pub mean_c: f64,
    pub range_c: f64,
    /// Rain and snow, mm, and the share of it that falls in the warm half.
    pub rain_mm: f64,
    pub warm_share: f64,
}

/// What a year of `y` runs off, mm.
#[must_use]
pub fn runoff_mm(y: &Year) -> f64 {
    if y.rain_mm <= 0.0 {
        return 0.0;
    }
    let swing = PI * (y.warm_share.clamp(0.02, 0.98) - 0.5);
    let warmth: [f64; MONTHS] = std::array::from_fn(|m| (TAU * m as f64 / MONTHS as f64).cos());
    let falls = warmth.map(|w| (1.0 + swing * w).max(0.0));
    let each = y.rain_mm / falls.iter().sum::<f64>();
    // Each month's snow, what could thaw, rain, and what the air would take.
    let months: [[f64; 4]; MONTHS] = std::array::from_fn(|m| {
        let (t, p) = (y.mean_c + 0.5 * y.range_c * warmth[m], each * falls[m]);
        let snow = p * ((SNOW.1 - t) / (SNOW.1 - SNOW.0)).clamp(0.0, 1.0);
        [snow, MELT_MM * (t - MELT_FROM).max(0.0), p - snow, GIVEN * pet_mm(t) / MONTHS as f64]
    });
    let (mut soil, mut lying, mut runs) = (0.5 * SOIL_MM, 0.0, 0.0);
    for _ in 0..YEARS {
        // What snow the year's thaw leaves goes with the ice sooner or later.
        runs = -lying;
        for [snow, thaws, rain, dries] in months {
            lying += snow;
            let melts = thaws.min(lying);
            lying -= melts;
            let (wets, dries) = ((rain + melts) / STEPS as f64, dries / STEPS as f64);
            for _ in 0..STEPS {
                // The share that runs off at once grows as the soil's fill to the power 1.5.
                let fill = soil / SOIL_MM;
                let quick = wets * fill * fill.sqrt();
                soil += wets - quick;
                let spills = (soil - SOIL_MM).max(0.0);
                soil -= spills;
                soil -= (dries * (soil / (FREELY_FROM * SOIL_MM)).min(1.0)).min(soil);
                runs += quick + spills;
            }
        }
        runs += lying;
    }
    runs.clamp(0.0, y.rain_mm)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Earth's river basins: warmth and its range (°C), rain (mm) and its warm half's share
    /// (ERA-Interim, GPCP), and what they yield (mm; Dai & Trenberth 2002).
    const BASINS: &[(&str, [f64; 4], f64)] = &[
        ("Amazon", [24.0, 2.0, 2245.0, 0.66], 1035.0),
        ("Orinoco", [24.0, 2.0, 2449.0, 0.72], 1136.0),
        ("Ganges and Brahmaputra", [10.0, 18.0, 1045.0, 0.87], 727.0),
        ("Lena", [-8.0, 49.0, 415.0, 0.69], 216.0),
        ("Parana", [21.0, 9.0, 1247.0, 0.76], 234.0),
        ("Mackenzie", [-3.0, 37.0, 425.0, 0.67], 179.0),
        ("Volga", [5.0, 29.0, 724.0, 0.47], 185.0),
        ("Columbia", [7.0, 22.0, 624.0, 0.39], 353.0),
        ("Danube", [10.0, 22.0, 859.0, 0.55], 256.0),
        ("Yukon", [-4.0, 35.0, 510.0, 0.57], 238.0),
        ("Indus", [17.0, 21.0, 477.0, 0.70], 175.0),
        ("Niger", [27.0, 11.0, 654.0, 0.90], 90.0),
        ("Nile", [25.0, 9.0, 614.0, 0.76], 29.0),
        ("Tigris and Euphrates", [22.0, 26.0, 251.0, 0.20], 90.0),
        ("Rhine", [10.0, 16.0, 1093.0, 0.45], 392.0),
        ("Murray", [18.0, 16.0, 491.0, 0.54], 22.0),
        ("Orange", [19.0, 15.0, 360.0, 0.79], 12.0),
        ("Po", [9.0, 19.0, 1214.0, 0.52], 667.0),
        ("Magdalena", [22.0, 1.0, 2538.0, 0.61], 884.0),
        ("Irrawaddy", [18.0, 12.0, 1563.0, 0.84], 1001.0),
        ("Dnieper", [8.0, 23.0, 786.0, 0.54], 107.0),
        ("Godavari", [28.0, 10.0, 1142.0, 0.79], 334.0),
        ("Krishna", [27.0, 13.0, 1185.0, 0.88], 268.0),
        ("São Francisco", [24.0, 4.0, 1095.0, 0.83], 145.0),
        ("Tocantins", [25.0, 3.0, 1725.0, 0.84], 495.0),
        ("Volta", [28.0, 6.0, 1088.0, 0.85], 95.0),
        ("Senegal", [29.0, 11.0, 574.0, 0.92], 74.0),
        ("Loire", [12.0, 15.0, 932.0, 0.45], 229.0),
        ("Vistula", [8.0, 20.0, 764.0, 0.57], 176.0),
        ("Elbe", [8.0, 18.0, 1141.0, 0.52], 186.0),
        ("Ural", [6.0, 33.0, 461.0, 0.43], 48.0),
    ];

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-RUNOFF-003"))]
    fn real_basins_yield_about_what_they_do() {
        let off: Vec<f64> = BASINS
            .iter()
            .map(|&(name, [t, range, rain, share], real)| {
                let ours = year(t, range, rain, share);
                println!("{name}: {ours:.0} mm ({real:.0})");
                ((ours + 5.0) / (real + 5.0)).ln()
            })
            .collect();
        let n = off.len() as f64;
        let (mean, spread) = ((off.iter().sum::<f64>() / n).exp(), (off.iter().map(|o| o * o).sum::<f64>() / n).sqrt().exp());
        println!("{mean:.2} times on the whole, typically off by {spread:.2} times");
        assert!((0.8..1.25).contains(&mean) && spread < 2.0, "{mean:.2}, {spread:.2}");
    }

    fn year(mean_c: f64, range_c: f64, rain_mm: f64, warm_share: f64) -> f64 {
        runoff_mm(&Year { mean_c, range_c, rain_mm, warm_share })
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-RUNOFF-001"))]
    fn wet_land_runs_and_dry_land_does_not() {
        // The Amazon, a desert, and a mild humid land.
        assert!((0.25..0.65).contains(&(year(26.0, 2.0, 2200.0, 0.5) / 2200.0)));
        assert!(year(25.0, 15.0, 200.0, 0.5) < 5.0 && year(20.0, 10.0, 0.0, 0.5) == 0.0);
        assert!((0.2..0.5).contains(&(year(9.0, 17.0, 900.0, 0.5) / 900.0)));
        // Greenland's snow all leaves as ice.
        assert!((year(-25.0, 20.0, 400.0, 0.5) - 400.0).abs() < 1.0);
    }

    #[test]
    #[cfg_attr(any(), bloomery("CORE-PHYSICS-RUNOFF-002"))]
    fn the_seasons_decide_what_runs() {
        // Winter's rain runs where summer's dries, and a monsoon's where an even year's does not.
        assert!(year(14.0, 24.0, 500.0, 0.15) > 2.0 * year(14.0, 24.0, 500.0, 0.7));
        assert!(year(25.0, 6.0, 1100.0, 0.9) > 1.2 * year(25.0, 6.0, 1100.0, 0.5));
        // Yakutia: below freezing on the whole, but its warm summer takes about half.
        assert!((0.3..0.7).contains(&(year(-10.0, 50.0, 380.0, 0.75) / 380.0)));
    }
}
