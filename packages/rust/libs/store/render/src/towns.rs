//! Cities, towns and the ways between them, drawn over a map.

use geoforge_core::product::ProductId;
use geoforge_products::Products;
use geoforge_products::surface::Hauled;
use image::{Rgb, RgbImage};

pub(crate) const CITY: [u8; 3] = [150, 20, 30];
pub(crate) const FORT: [u8; 3] = [196, 52, 40];
pub(crate) const HOLY: [u8; 3] = [250, 214, 70];
/// Passes by what is hauled over them.
pub(crate) const PASSES: [(Hauled, [u8; 3]); 3] = [(Hauled::Carts, [60, 170, 120]), (Hauled::PackBeasts, [222, 140, 28]), (Hauled::OnFoot, [150, 100, 180])];
const TOWN: [u8; 3] = [60, 50, 50];
const ROAD: [u8; 3] = [176, 120, 62];
const RIVER_WAY: [u8; 3] = [44, 120, 180];
const SEA_WAY: [u8; 3] = [120, 158, 196];

pub(crate) const LEGEND: [(&str, [u8; 3]); 5] = [("City (10,000 and more)", CITY), ("Town", TOWN), ("Road", ROAD), ("River way", RIVER_WAY), ("Sea way", SEA_WAY)];
/// From this many people a town is a city.
const CITY_PEOPLE: f64 = 10_000.0;

/// The ways between towns by how much passes on them, and on the towns' own map the towns by their
/// size. Maps of landmarks and passes have neither.
pub(crate) fn draw(img: &mut RgbImage, ctx: &Products, map: ProductId) {
    if matches!(map, ProductId::Landmarks | ProductId::Passes) {
        return;
    }
    let (w, h) = (f64::from(img.width()), f64::from(img.height()));
    let at = |lat: f64, lon: f64| ((lon + 180.0) / 360.0 * w, (90.0 - lat) / 180.0 * h);
    ways(ctx, (w, h), |x, y, colour, strength| blot(img, x, y, colour, strength));
    if map == ProductId::Settlements {
        for t in ctx.towns().into_iter().rev() {
            let (x, y) = at(t.lat_deg, t.lon_deg);
            let city = t.people >= CITY_PEOPLE;
            // Area by people, so the eye adds them up.
            let radius = (t.people / CITY_PEOPLE).sqrt().clamp(0.5, 7.0) * w / 2000.0;
            disc(img, (x, y), radius, if city { CITY } else { TOWN });
        }
    }
}

/// Mark every pixel of the ways between towns on a map of `size`: its place, colour and strength,
/// the least travelled first.
pub(crate) fn ways(ctx: &Products, (w, h): (f64, f64), mut mark: impl FnMut(i64, i64, [u8; 3], f64)) {
    let at = |[lat, lon]: [f64; 2]| ((lon + 180.0) / 360.0 * w, (90.0 - lat) / 180.0 * h);
    let mut roads: Vec<_> = ctx.roads().map(|t| t.rows.values().collect()).unwrap_or_default();
    roads.sort_by(|a, b| a.trade.total_cmp(&b.trade));
    for r in roads {
        let colour = match r.by.as_str() {
            "sea" => SEA_WAY,
            "river" => RIVER_WAY,
            _ => ROAD,
        };
        for ends in r.path.windows(2) {
            let (a, b) = (at(ends[0]), at(ends[1]));
            // Not right across the map where a way passes its edge.
            if (b.0 - a.0).abs() < w / 2.0 {
                line(a, b, |x, y| mark(x, y, colour, 0.35 + 0.65 * f64::from(r.trade)));
            }
        }
    }
}

/// The capitals on a map of states, the holy places on one of faiths, and on their own map those
/// and the forts.
pub(crate) fn landmarks(img: &mut RgbImage, ctx: &Products, map: ProductId) {
    let (w, h) = (f64::from(img.width()), f64::from(img.height()));
    let at = |lat: f64, lon: f64| ((lon + 180.0) / 360.0 * w, (90.0 - lat) / 180.0 * h);
    let mut mark = |place: (f64, f64), size: f64, colour| spot(img, at(place.0, place.1), size * w / 2000.0, colour);
    if map == ProductId::States {
        for s in ctx.states().into_iter().flat_map(|p| p.table.rows.values()) {
            if let Some(t) = s.capital.and_then(|k| ctx.settlements()?.get(k)) {
                mark((t.lat_deg, t.lon_deg), (t.people / 50_000.0).sqrt().clamp(0.6, 3.0), CITY);
            }
        }
        return;
    }
    for l in ctx.landmarks().into_iter().flat_map(|t| t.rows.values()) {
        match (l.kind.as_str(), map) {
            ("fort", ProductId::Landmarks) => mark((l.lat_deg, l.lon_deg), 0.8, FORT),
            ("fort", _) => {}
            _ => mark((l.lat_deg, l.lon_deg), (l.serves / 1e6).cbrt().clamp(0.8, 4.0), HOLY),
        }
    }
}

/// The passes, those that carts go over the largest and on top.
pub(crate) fn passes(img: &mut RgbImage, ctx: &Products) {
    let (w, h) = (f64::from(img.width()), f64::from(img.height()));
    for (k, (hauled, colour)) in PASSES.iter().enumerate().rev() {
        for p in ctx.passes().into_iter().flat_map(|t| t.rows.values()).filter(|p| p.hauled == *hauled) {
            spot(img, ((p.lon_deg + 180.0) / 360.0 * w, (90.0 - p.lat_deg) / 180.0 * h), (2.0 - 0.5 * k as f64) * w / 2000.0, *colour);
        }
    }
}

/// A disc, dark about its edge, so that it shows on any colour.
fn spot(img: &mut RgbImage, at: (f64, f64), radius: f64, colour: [u8; 3]) {
    disc(img, at, radius + 1.0, [30, 28, 34]);
    disc(img, at, radius, colour);
}

fn line(a: (f64, f64), b: (f64, f64), mut mark: impl FnMut(i64, i64)) {
    let steps = (b.0 - a.0).abs().max((b.1 - a.1).abs()).ceil().max(1.0);
    for k in 0..steps as u32 {
        let t = f64::from(k) / steps;
        mark((a.0 + t * (b.0 - a.0)) as i64, (a.1 + t * (b.1 - a.1)) as i64);
    }
}

fn disc(img: &mut RgbImage, at: (f64, f64), radius: f64, colour: [u8; 3]) {
    let r = radius.ceil() as i64;
    let (x, y) = (at.0 as i64, at.1 as i64);
    for dy in -r..=r {
        for dx in -r..=r {
            // Soft at the edge.
            let inside = (radius + 0.5 - (dx as f64).hypot(dy as f64)).clamp(0.0, 1.0);
            blot(img, x + dx, y + dy, colour, inside);
        }
    }
}

/// Mix `colour` into a pixel by `strength`; the map joins at its sides.
fn blot(img: &mut RgbImage, x: i64, y: i64, colour: [u8; 3], strength: f64) {
    let (w, h) = (i64::from(img.width()), i64::from(img.height()));
    if (0..h).contains(&y) && strength > 0.0 {
        let Rgb(p) = img.get_pixel_mut(x.rem_euclid(w) as u32, y as u32);
        *p = crate::blend(*p, colour, strength);
    }
}
