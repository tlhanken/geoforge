//! Overlays: transparent pictures of a world's coastlines, its rivers and lakes, and its plate
//! boundaries, one pixel a cell, to lay over any of its maps.

use geoforge_core::grid::{AnyGrid, Grid, GridSpec};
use geoforge_products::Products;
use image::{Rgba, RgbaImage};

/// The overlays a world can have, by name.
pub const OVERLAYS: [&str; 3] = ["coast", "rivers", "plates"];

/// The overlay `name` of a world's `products` on its equirectangular `grid`; `None` if the
/// world lacks what it is drawn from (or the grid is not equirectangular).
#[must_use]
pub fn overlay(name: &str, products: &Products, grid: &AnyGrid) -> Option<RgbaImage> {
    let GridSpec::Equirect { width, height } = grid.spec() else { return None };
    let eq = grid.as_equirect()?;
    let mut img = RgbaImage::new(width, height);
    let mut put = |c: u32, col: [u8; 4]| {
        let (x, y) = eq.xy(c);
        img.put_pixel(x, y, Rgba(col));
    };
    // Cells on the edge of a region: one with a neighbour of another.
    let edges = |of: &dyn Fn(u32) -> u32| grid.cells().filter(move |&c| grid.neighbors(c).iter().any(|nb| of(nb) != of(c))).collect::<Vec<_>>();
    match name {
        "coast" => {
            let h = products.elevation().or_else(|| products.rough_elevation())?;
            let land = |c: u32| u32::from(h.values[c as usize] >= 0.0);
            edges(&land).into_iter().filter(|&c| land(c) == 1).for_each(|c| put(c, [245, 245, 240, 235]));
        }
        "plates" => {
            let p = products.plates()?;
            edges(&|c: u32| p.owner.values[c as usize]).into_iter().for_each(|c| put(c, [255, 90, 60, 235]));
        }
        "rivers" => {
            let rivers = products.rivers()?;
            if let Some(lakes) = products.lakes() {
                grid.cells().filter(|&c| lakes.owner.values[c as usize] != 0).for_each(|c| put(c, [70, 150, 255, 210]));
            }
            for e in rivers.edges.iter().filter(|e| e.attrs.strahler_order >= 2) {
                let t = (f64::from(e.attrs.strahler_order) - 2.0) / 5.0;
                let a = (150.0 + 105.0 * t.clamp(0.0, 1.0)) as u8;
                for n in [e.from, e.to].iter().filter_map(|&k| rivers.nodes.get(k)) {
                    put(n.cell, [80, 170, 255, a]);
                }
            }
        }
        _ => return None,
    }
    Some(img)
}

#[cfg(test)]
mod tests {
    use super::overlay;
    use geoforge_core::grid::{Grid, GridSpec};
    use geoforge_core::shapes::{Field, Partition, Table};
    use geoforge_products::{ProductData, Products};

    /// A coast is drawn on the land's edge and nothing else; plate boundaries on both sides of
    /// a plate's edge; a world without rivers has no river overlay; an unknown name none.
    #[test]
    #[cfg_attr(any(), bloomery("STORE-RENDER-OVERLAYS-001"))]
    fn overlays_draw_edges_only() {
        let spec = GridSpec::Equirect { width: 16, height: 8 };
        let grid = spec.build().unwrap();
        let mut p = Products::new();
        // Land in the west half, sea in the east; plate 1 north of the equator, 2 south.
        let height: Vec<f32> = grid.cells().map(|c| if grid.center(c).to_lat_lon().lon_deg < 0.0 { 100.0 } else { -100.0 }).collect();
        p.insert(ProductData::Elevation(Field::from_values(spec, height)));
        let owner: Vec<u32> = grid.cells().map(|c| if grid.center(c).to_lat_lon().lat_deg > 0.0 { 1 } else { 2 }).collect();
        p.insert(ProductData::Plates(Partition { owner: Field::from_values(spec, owner), table: Table::<geoforge_products::surface::Plate>::new() }));
        let coast = overlay("coast", &p, &grid).unwrap();
        let drawn: Vec<(u32, u32)> = coast.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).map(|(x, y, _)| (x, y)).collect();
        // Away from the poles (where neighbours meet across the pole), the land's edge: the
        // dateline's column and the meridian's.
        let away: Vec<_> = drawn.iter().filter(|&&(_, y)| (1..7).contains(&y)).collect();
        assert!(away.len() == 12 && away.iter().all(|&&(x, _)| x == 0 || x == 7), "{drawn:?}");
        let plates = overlay("plates", &p, &grid).unwrap();
        assert!(plates.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).all(|(_, y, _)| y == 3 || y == 4));
        assert_eq!(plates.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).count(), 32);
        assert!(overlay("rivers", &p, &grid).is_none() && overlay("roads", &p, &grid).is_none());
    }
}
