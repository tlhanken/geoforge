//! Overlays: transparent pictures of a world's coastlines, its rivers and lakes, its plate
//! boundaries, its states' borders, the ways between its towns and its clouds, to lay over any of its maps:
//! one pixel a cell, but the coast, the ways and the clouds at twice that, the coast traced on the heights
//! smoothed between cells so it does not step.

use geoforge_core::grid::{AnyGrid, Grid, GridSpec};
use geoforge_core::product::ProductId;
use geoforge_products::Products;
use image::{Rgba, RgbaImage};

/// The overlays a world can have, by name.
pub const OVERLAYS: [&str; 6] = ["clouds", "coast", "rivers", "plates", "borders", "roads"];

/// What the overlay `name` is drawn from, any of them; nothing, if there is no such overlay.
#[must_use]
pub fn drawn_from(name: &str) -> &'static [ProductId] {
    match name {
        "clouds" => &[ProductId::Precipitation],
        "coast" => &[ProductId::Elevation, ProductId::RoughElevation],
        "rivers" => &[ProductId::Rivers],
        "plates" => &[ProductId::Plates],
        "borders" => &[ProductId::States],
        "roads" => &[ProductId::Roads],
        _ => &[],
    }
}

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
        "clouds" => return products.precipitation().map(|_| crate::clouds::over(products, eq)),
        "coast" => return Some(coast(&products.elevation().or_else(|| products.rough_elevation())?.values, width, height)),
        "plates" => {
            let p = products.plates()?;
            edges(&|c: u32| p.owner.values[c as usize]).into_iter().for_each(|c| put(c, [255, 90, 60, 235]));
        }
        "borders" => {
            let p = products.states()?;
            edges(&|c: u32| p.owner.values[c as usize]).into_iter().filter(|&c| p.owner.values[c as usize] != 0).for_each(|c| put(c, [255, 236, 150, 235]));
        }
        "roads" => return products.roads().map(|_| ways(products, 2 * width, 2 * height)),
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

/// The ways between towns, the busier the stronger.
fn ways(products: &Products, w: u32, h: u32) -> RgbaImage {
    let mut img = RgbaImage::new(w, h);
    crate::towns::ways(products, (f64::from(w), f64::from(h)), |x, y, [r, g, b], strength| {
        if (0..i64::from(h)).contains(&y) {
            img.put_pixel(x.rem_euclid(i64::from(w)) as u32, y as u32, Rgba([r, g, b, (255.0 * strength.clamp(0.0, 1.0)) as u8]));
        }
    });
    img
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
    use super::{OVERLAYS, drawn_from, overlay};
    use geoforge_core::grid::{Grid, GridSpec};
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Partition, Table};
    use geoforge_products::surface::Road;
    use geoforge_products::{ProductData, Products};

    /// A coast is drawn on the land's edge and nothing else; plate boundaries on both sides of
    /// a plate's edge; what a world lacks it has no overlay of; an unknown name none.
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
        assert!(OVERLAYS.iter().all(|o| !drawn_from(o).is_empty() && overlay(o, &p, &grid).is_some() == drawn_from(o).iter().any(|&from| p.get(from).is_some())));
        assert!(overlay("winds", &p, &grid).is_none() && drawn_from("winds").is_empty());
    }

    /// Borders are drawn within the states on both sides (over the pole too), and none about land no one rules; a
    /// road along its path, over the date line, the busier the stronger.
    #[test]
    #[cfg_attr(any(), bloomery("STORE-RENDER-OVERLAYS-002"))]
    fn borders_and_roads_are_drawn() {
        let spec = GridSpec::Equirect { width: 16, height: 8 };
        let grid = spec.build().unwrap();
        let mut p = Products::new();
        // State 1 west of the meridian, 2 east of it, no one's north of 45.
        let owner = grid.cells().map(|c| grid.center(c).to_lat_lon()).map(|at| if at.lat_deg > 45.0 { 0 } else { 1 + u32::from(at.lon_deg > 0.0) }).collect();
        p.insert(ProductData::States(Partition { owner: Field::from_values(spec, owner), table: Table::new() }));
        let borders = overlay("borders", &p, &grid).unwrap();
        assert!(borders.enumerate_pixels().filter(|p| p.1 < 7).all(|(x, y, px)| (px[3] > 0) == (y >= 2 && (y == 2 || matches!(x, 0 | 7 | 8 | 15)))));
        let road = |lat: f64, trade| Road { from: Key(1), to: Key(2), carries: Vec::new(), trade, by: "land".into(), path: vec![[lat, 170.0], [lat, 180.0], [lat, -180.0], [lat, -170.0]] };
        let mut ways = Table::new();
        ways.insert(Key(1), road(40.0, 1.0));
        ways.insert(Key(2), road(-40.0, 0.0));
        p.insert(ProductData::Roads(ways));
        let roads = overlay("roads", &p, &grid).unwrap();
        let on: Vec<(u32, u8)> = roads.enumerate_pixels().filter(|(_, _, px)| px[3] > 0).map(|(_, y, px)| (y, px[3])).collect();
        assert!(on.iter().all(|&(y, a)| (y < 8) == (a == 255)) && on.iter().any(|o| o.0 < 8) && on.iter().any(|o| o.0 > 8), "{on:?}");
    }
}
