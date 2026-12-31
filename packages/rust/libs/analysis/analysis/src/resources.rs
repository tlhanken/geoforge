//! Soils, peat ground, the tree line and timber, worked out from the stored geology, climate
//! and rivers (derived views, never stored). Ores and fuels are `geoforge-deposits`'.

use crate::ground::Ground;
use geoforge_physics::evaporation::pet_mm;
use geoforge_products::surface::GeologicProvince as P;

/// Peat: cold or cool, wet, flat ground (Artifexian keys it to non-dry-summer temperate and
/// continental climates and to ground glaciated in the last ice age, which we do not store).
#[must_use]
pub fn peaty(g: &Ground, c: usize) -> bool {
    let wet_enough = if g.group(c) == 'C' { 700.0 } else { 400.0 };
    !g.sea[c] && g.elevation[c] < 600.0 && g.slope[c] < 2.0 && f64::from(g.precipitation[c]) > wet_enough && matches!(g.code(c), "Dfb" | "Dfc" | "Dfd" | "Dwc" | "Dwd" | "Cfb" | "Cfc" | "ET")
}

/// Rain beyond what the air can take from cold ground, and from the tropics', that keeps flat land
/// waterlogged all year, mm.
const BOG_SURPLUS_MM: [f64; 2] = [150.0, 200.0];
/// Relief within 20 km below which that water stands, m, in the same order: with them 3% of
/// Earth's land outside Antarctica is peat, as it is mapped.
const BOG_RELIEF_M: [f32; 2] = [50.0, 40.0];

/// Whether most of a cell is peat: ground so wet and flat that dead plants pile up unrotted, in
/// the cold where rot is slow, or in the tropics on lowlands the sea's level holds full.
#[must_use]
pub fn bog(g: &Ground, c: usize) -> bool {
    let (t, height) = (f64::from(g.temperature[c]), g.elevation[c]);
    let Some(kind) = [(-7.0..7.0).contains(&t) && height < 500.0, t > 18.0 && height < 40.0].iter().position(|&here| here) else {
        return false;
    };
    g.relief[c] < BOG_RELIEF_M[kind] && f64::from(g.precipitation[c]) - pet_mm(t) > BOG_SURPLUS_MM[kind]
}

/// Soil classes (after the WRB's reference groups), with fertility for farming (0–1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Soil {
    BareRockAndIce,
    Cryosol,
    Histosol,
    Andosol,
    Fluvisol,
    Aridisol,
    Chernozem,
    Ferralsol,
    Podzol,
    ForestSoil,
    Regolith,
    Lixisol,
    Leptosol,
}

impl Soil {
    pub const ALL: [Self; 13] = [
        Self::BareRockAndIce,
        Self::Leptosol,
        Self::Cryosol,
        Self::Histosol,
        Self::Andosol,
        Self::Fluvisol,
        Self::Aridisol,
        Self::Chernozem,
        Self::Ferralsol,
        Self::Lixisol,
        Self::Podzol,
        Self::ForestSoil,
        Self::Regolith,
    ];

    #[must_use]
    pub fn code(self) -> &'static str {
        self.info().0
    }

    #[must_use]
    pub fn name(self) -> &'static str {
        self.info().1
    }

    #[must_use]
    pub fn color(self) -> [u8; 3] {
        self.info().2
    }

    /// Fertility for farming, 0–1.
    #[must_use]
    pub fn fertility(self) -> f64 {
        self.info().3
    }

    fn info(self) -> (&'static str, &'static str, [u8; 3], f64) {
        match self {
            Self::BareRockAndIce => ("rock_ice", "Bare rock and ice", [225, 225, 230], 0.0),
            Self::Leptosol => ("leptosol", "Leptosol (thin mountain soil)", [185, 165, 145], 0.2),
            Self::Cryosol => ("cryosol", "Cryosol (permafrost)", [170, 185, 200], 0.05),
            Self::Histosol => ("histosol", "Histosol (peat)", [90, 70, 60], 0.3),
            Self::Andosol => ("andosol", "Andosol (young volcanic)", [140, 40, 40], 0.9),
            Self::Fluvisol => ("fluvisol", "Fluvisol (floodplain alluvium)", [60, 150, 200], 1.0),
            Self::Aridisol => ("aridisol", "Aridisol (desert)", [235, 210, 160], 0.1),
            Self::Chernozem => ("chernozem", "Chernozem (black grassland soil)", [40, 35, 30], 1.0),
            Self::Ferralsol => ("ferralsol", "Ferralsol (leached tropical)", [200, 90, 40], 0.3),
            Self::Lixisol => ("lixisol", "Lixisol and vertisol (tropics with a dry season)", [215, 140, 80], 0.5),
            Self::Podzol => ("podzol", "Podzol (acid forest soil)", [150, 150, 130], 0.3),
            Self::ForestSoil => ("luvisol", "Luvisol and cambisol (temperate forest soils)", [150, 110, 70], 0.7),
            Self::Regolith => ("regolith", "Regolith (dust and broken rock)", [160, 150, 140], 0.0),
        }
    }
}

/// Relief within 20 km over which slopes shed their soil as fast as it forms, m: with bare rock
/// and ice, 12% of Earth's land outside Antarctica (the FAO's Leptosols).
const THIN_M: f32 = 700.0;

/// The soil of most of a cell, `None` at sea: a great river's silt, thin soil on mountains, or
/// [`country_soil`].
#[must_use]
pub fn soil(g: &Ground, c: usize) -> Option<Soil> {
    use Soil::{Andosol, BareRockAndIce, Cryosol, Fluvisol, Leptosol, Regolith};
    Some(match country_soil(g, c)? {
        same @ (BareRockAndIce | Cryosol | Andosol | Regolith) => same,
        _ if g.silt.share[c] >= 0.5 => Fluvisol,
        _ if g.relief[c] > THIN_M => Leptosol,
        same => same,
    })
}

/// Whether a cell is young volcanic ground: an arc's, or lava only just laid.
fn young_ash(g: &Ground, c: usize) -> bool {
    (g.rock[c] == "arc_volcanic" && g.province_is(c, &[P::VolcanicArc]))
        || (matches!(g.rock[c], "arc_volcanic" | "flood_basalt") && f64::from(g.rock_age[c]) < 10.0)
        || (g.province_is(c, &[P::VolcanicArc, P::HotspotTrack, P::ContinentalHotspotTrack]) && f64::from(g.rock_age[c]) < 5.0)
}

/// The soil a cell's climate and rock make, whatever its rivers lay down and its slopes shed;
/// `None` at sea. Regolith on a world without liquid water: no water or life has worked its
/// ground.
#[must_use]
pub fn country_soil(g: &Ground, c: usize) -> Option<Soil> {
    if g.sea[c] {
        return None;
    }
    if !g.wet {
        return Some(Soil::Regolith);
    }
    if !g.climate {
        return None;
    }
    let code = g.code(c);
    Some(match code {
        "EF" => Soil::BareRockAndIce,
        _ if g.biome[c] == "ice_sheet" || g.slope[c] > 60.0 => Soil::BareRockAndIce,
        "ET" => Soil::Cryosol,
        _ if bog(g, c) => Soil::Histosol,
        _ if g.temperature[c] < -2.0 => Soil::Cryosol,
        _ if young_ash(g, c) => Soil::Andosol,
        _ if g.group(c) == 'B' => Soil::Aridisol,
        _ if g.biome[c] == "temperate_grassland" => Soil::Chernozem,
        // Rain that outruns the sun's drying washes the ground poor; a dry season spares it.
        _ if g.group(c) == 'A' && f64::from(g.precipitation[c]) > 0.9 * pet_mm(f64::from(g.temperature[c])) => Soil::Ferralsol,
        _ if g.group(c) == 'A' => Soil::Lixisol,
        _ if g.biome[c] == "boreal_forest" || matches!(code, "Dfc" | "Dfd" | "Dwc" | "Dwd" | "Dsc" | "Dsd" | "Cfc") => Soil::Podzol,
        _ => Soil::ForestSoil,
    })
}

/// Tree line, m (Artifexian, Log 45): 4000 m to 30° latitude, falling 130 m a degree to 50°,
/// then 75 m a degree to sea level near 69°.
#[must_use]
pub fn tree_line_m(lat_deg: f64) -> f64 {
    let l = lat_deg.abs();
    if l <= 30.0 {
        4000.0
    } else if l <= 50.0 {
        4000.0 - 130.0 * (l - 30.0)
    } else {
        (1400.0 - 75.0 * (l - 50.0)).max(0.0)
    }
}

/// Standing timber, 0–1, by biome, below the tree line and outside dry and polar climates;
/// `None` at sea or where no climate ran.
#[must_use]
pub fn timber(g: &Ground, c: usize) -> Option<f64> {
    if g.sea[c] || !g.climate {
        return None;
    }
    let treeless = matches!(g.group(c), 'B' | 'E') || g.elevation[c] > tree_line_m(g.lat[c]);
    let density = match g.biome[c] {
        "tropical_rainforest" | "temperate_rainforest" => 1.0,
        "tropical_seasonal_forest" | "temperate_deciduous_forest" => 0.8,
        "boreal_forest" => 0.7,
        "mediterranean_woodland" => 0.4,
        "wetland" => 0.3,
        "savanna" => 0.2,
        "temperate_grassland" => 0.1,
        _ => 0.0,
    };
    Some(if treeless { 0.0 } else { density })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-VIEWS-RESOURCES-003"))]
    fn tree_line() {
        assert_eq!(tree_line_m(10.0), 4000.0);
        assert!((tree_line_m(46.0) - 1920.0).abs() < 1e-9, "the Alps: ~2000 m");
        assert_eq!(tree_line_m(-75.0), 0.0);
    }
}
