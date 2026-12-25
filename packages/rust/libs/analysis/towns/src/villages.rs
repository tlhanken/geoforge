//! How people outside the towns gather, by the law Domesday's 12,099 placed places keep (1086):
//! ten places on 100 km² where ten people live on each, and twice the people make 1.4 times as many
//! places, each 1.4 times as large.

/// People to a household.
pub const HOUSEHOLD: f64 = 5.0;
/// From this many households a place is a village.
pub const VILLAGE: f64 = 20.0;
/// The spread of the logarithm of size between places of one country: a tenth hold under 3
/// households, half under 15 and a tenth over 48.
pub const SIZES_DIFFER: f64 = 1.0;
/// The share of a country's people outside towns of 2000 who live in small market towns, and the
/// people of one: half as many lived in England's small boroughs in 1300 as in its towns.
pub const IN_SMALL_TOWNS: f64 = 0.055;
pub const SMALL_TOWN: f64 = 800.0;
/// The country the law is measured on: people and places to a square kilometre.
const MEASURED: (f64, f64) = (10.0, 0.1);
/// Relief at which a country's people live scattered, m, and how many more places they make there.
const HILLS_M: f64 = 600.0;
const SCATTERS: f64 = 0.7;

/// Places on a square kilometre of a country where `per_km2` people live on each outside its towns,
/// and the mean households of one. `relief_m` is the ground's within 20 km.
#[must_use]
pub fn gather(per_km2: f64, relief_m: f64) -> (f64, f64) {
    let (people, places) = MEASURED;
    let scattered = 1.0 + SCATTERS * (relief_m / HILLS_M).clamp(0.0, 1.0);
    let places = places * (per_km2.max(0.0) / people).sqrt() * scattered;
    (places, if places > 0.0 { per_km2 / places / HOUSEHOLD } else { 0.0 })
}

/// The share of places of `mean` households that are villages, and the share of the people who live in them.
#[must_use]
pub fn villages(mean: f64) -> (f64, f64) {
    let past = ((mean / VILLAGE).max(1e-12).ln()) / SIZES_DIFFER;
    // The normal law's upper tail, nearly.
    let tail = |x: f64| 1.0 / (1.0 + (-1.702 * x).exp());
    (tail(past - 0.5 * SIZES_DIFFER), tail(past + 0.5 * SIZES_DIFFER))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-TOWNS-TOWNS-009"))]
    fn twice_the_people_make_more_places_and_larger() {
        let ((few, small), (many, large)) = (gather(10.0, 0.0), gather(20.0, 0.0));
        assert!((few - 0.1).abs() < 1e-9 && (small - 20.0).abs() < 1e-9);
        assert!((many / few - 2f64.sqrt()).abs() < 1e-9 && (large / small - 2f64.sqrt()).abs() < 1e-9);
        assert_eq!(gather(0.0, 0.0), (0.0, 0.0));
    }
}
