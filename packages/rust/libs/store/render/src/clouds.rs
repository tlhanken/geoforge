//! A world's clouds as they might lie on a day: where it rains more there are more, and more over sea
//! than land, in the streaks and swirls the air draws them out in.

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{EquirectGrid, Grid};
use geoforge_products::Products;
use geoforge_surface_common::noise::{TerrainNoise, uniform_ranks};
use image::{Rgba, RgbaImage};
use rayon::prelude::*;

/// The widest picture of them, pixels.
const WIDEST: u32 = 2048;
/// Share of the sky clouded where it never rains, and how much more where it always does: with rain as
/// Earth's, its deserts come out at a fifth and its rainy land at three quarters.
const DRY: f64 = 0.12;
const WET: f64 = 0.65;
/// The rain a year that gives two thirds of [`WET`], mm.
const RAIN_MM: f64 = 700.0;
/// How much more of the sky is clouded over sea: Earth's seas are at 0.72, its land at 0.55.
const SEA: f64 = 0.15;
/// How gradually a cloud thins at its edge, as a share of the sky.
const EDGE: f64 = 0.7;

/// The clouds of a world on `grid`, white and as opaque as they are thick.
#[must_use]
pub fn over(products: &Products, grid: &EquirectGrid) -> RgbaImage {
    let w = (2 * grid.width()).min(WIDEST);
    let h = w / 2;
    let rain = products.precipitation().map_or(&[][..], |f| &f.values);
    let height = products.elevation().map_or(&[][..], |f| &f.values);
    // The same world has the same clouds.
    let noise = TerrainNoise::new(rain.iter().fold(0, |s, v| geoforge_core::seed::mix(s ^ u64::from(v.to_bits()))));
    let at: Vec<UnitVec3> = (0..h)
        .flat_map(|y| (0..w).map(move |x| (x, y)))
        .map(|(x, y)| UnitVec3::from_lat_lon(90.0 - 180.0 * (f64::from(y) + 0.5) / f64::from(h), 360.0 * (f64::from(x) + 0.5) / f64::from(w) - 180.0))
        .collect();
    let (thick, ragged): (Vec<f64>, Vec<f64>) = at.par_iter().map(|&p| drawn_out(&noise, p)).unzip();
    let thick = uniform_ranks(&thick);
    RgbaImage::from_fn(w, h, |x, y| {
        let i = (y * w + x) as usize;
        let cell = grid.locate(at[i]) as usize;
        let share = clouded(f64::from(rain.get(cell).copied().unwrap_or(0.0)), height.get(cell).is_some_and(|&h| h < 0.0));
        let cloud = ((thick[i] - (1.0 - share)) / EDGE + 0.5).clamp(0.0, 1.0);
        let opaque = cloud * cloud * (3.0 - 2.0 * cloud) * (0.8 + 0.7 * ragged[i]).clamp(0.3, 1.0);
        Rgba([255, 255, 255, (240.0 * opaque) as u8])
    })
}

/// The share of the sky clouded where `rain` mm fall in a year.
fn clouded(rain: f64, sea: bool) -> f64 {
    DRY + WET * (1.0 - (-rain / RAIN_MM).exp()) + if sea { SEA } else { 0.0 }
}

/// How thick cloud would be at `p`, drawn out as the air stirs it, and how ragged it is there.
fn drawn_out(noise: &TerrainNoise, p: UnitVec3) -> (f64, f64) {
    let v = p.v();
    let stir = |k: f64| noise.fbm_at(Vec3 { x: v.x + k, y: v.y - k, z: v.z + 2.0 * k }, 3.0, 3);
    let (a, b, c) = (stir(11.0), stir(23.0), stir(37.0));
    let to = Vec3 { x: v.x + 0.3 * a, y: v.y + 0.3 * b, z: 1.6 * v.z + 0.3 * c };
    (noise.fbm_at(to, 6.0, 5), noise.fbm_at(to, 45.0, 4))
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::shapes::Field;
    use geoforge_products::ProductData;

    /// Half a world wet and half dry, all land, then all sea: more cloud where it rains, and over sea; the
    /// same each time.
    #[test]
    #[cfg_attr(any(), bloomery("STORE-RENDER-OVERLAYS-003"))]
    fn clouds_lie_where_it_rains() {
        let grid = EquirectGrid::new(128, 64).unwrap();
        let world = |height: f32| {
            let mut p = Products::new();
            p.insert(ProductData::Precipitation(Field::from_values(grid.spec(), grid.cells().map(|c| if grid.center(c).to_lat_lon().lon_deg < 0.0 { 3000.0 } else { 0.0 }).collect())));
            p.insert(ProductData::Elevation(Field::filled(grid.spec(), height)));
            over(&p, &grid)
        };
        let share = |img: &RgbaImage, wet: bool| {
            let of: Vec<f64> = img.enumerate_pixels().filter(|(x, y, _)| (*x < 128) == wet && (32..96).contains(y)).map(|(_, _, p)| f64::from(p[3]) / 240.0).collect();
            of.iter().sum::<f64>() / of.len() as f64
        };
        let (land, sea) = (world(100.0), world(-100.0));
        assert_eq!(land.dimensions(), (256, 128));
        assert!(share(&land, true) > 0.45 && share(&land, false) < 0.2, "{} {}", share(&land, true), share(&land, false));
        assert!(share(&sea, false) > share(&land, false) + 0.05);
        assert!(land == world(100.0) && land.pixels().any(|p| p[3] == 0));
    }
}
