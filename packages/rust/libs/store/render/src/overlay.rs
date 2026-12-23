//! Overlays: transparent pictures of a world's coastlines, its rivers and lakes, and its plate
//! boundaries, to lay over any of its maps: rivers, lakes and plates one pixel a cell, the
//! coast at twice that, traced on the heights smoothed between cells so it does not step.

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
        "coast" => return Some(coast(&products.elevation().or_else(|| products.rough_elevation())?.values, width, height)),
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

/// The cells that are `on`, tinted; `None` on a grid that is not equirectangular.
#[must_use]
pub fn marked(on: &[bool], grid: GridSpec) -> Option<RgbaImage> {
    let GridSpec::Equirect { width, height } = grid else { return None };
    let tint = |x: u32, y: u32| if on.get((y * width + x) as usize) == Some(&true) { Rgba([255, 196, 64, 130]) } else { Rgba([0; 4]) };
    Some(RgbaImage::from_fn(width, height, tint))
}

/// The coast of heights `h` on a `w` by `h` equirectangular grid, at twice its width: the land
/// pixels, heights taken bilinearly between cells' centres, with sea beside them.
fn coast(heights: &[f32], w: u32, h: u32) -> RgbaImage {
    let at = |x: i64, y: i64| f64::from(heights[(y.clamp(0, i64::from(h) - 1) * i64::from(w) + x.rem_euclid(i64::from(w))) as usize]);
    let land = |px: u32, py: u32| {
        let (fx, fy) = ((f64::from(px) + 0.5) / 2.0 - 0.5, (f64::from(py) + 0.5) / 2.0 - 0.5);
        let (x0, y0) = (fx.floor() as i64, fy.floor() as i64);
        let (tx, ty) = (fx - fx.floor(), fy - fy.floor());
        let top = at(x0, y0) * (1.0 - tx) + at(x0 + 1, y0) * tx;
        let bottom = at(x0, y0 + 1) * (1.0 - tx) + at(x0 + 1, y0 + 1) * tx;
        top * (1.0 - ty) + bottom * ty >= 0.0
    };
    let (w2, h2) = (2 * w, 2 * h);
    let grid: Vec<bool> = (0..h2).flat_map(|y| (0..w2).map(move |x| (x, y))).map(|(x, y)| land(x, y)).collect();
    let is = |x: i64, y: i64| grid[(y.clamp(0, i64::from(h2) - 1) * i64::from(w2) + x.rem_euclid(i64::from(w2))) as usize];
    RgbaImage::from_fn(w2, h2, |x, y| {
        let (x, y) = (i64::from(x), i64::from(y));
        let edge = is(x, y) && [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|(dx, dy)| !is(x + dx, y + dy));
        Rgba(if edge { [245, 245, 240, 235] } else { [0; 4] })
    })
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
        assert_eq!((coast.width(), coast.height()), (32, 16), "the coast at twice the grid");
        let drawn: Vec<(u32, u32)> = coast.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).map(|(x, y, _)| (x, y)).collect();
        // The land's edge in every row: beside the meridian and the dateline, one pixel each.
        assert!(drawn.len() == 32 && drawn.iter().all(|&(x, _)| x == 0 || x == 15), "{drawn:?}");
        let plates = overlay("plates", &p, &grid).unwrap();
        assert!(plates.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).all(|(_, y, _)| y == 3 || y == 4));
        assert_eq!(plates.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).count(), 32);
        assert!(overlay("rivers", &p, &grid).is_none() && overlay("roads", &p, &grid).is_none());
    }
}
