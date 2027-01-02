//! A map's files for other programs: GeoJSON of what is on it, and its heights and cover as
//! pictures with their place on the globe.

use crate::{LocalMap, draw, eased};
use geoforge_biomes::Earth;
use geoforge_core::geom::UnitVec3;
use geoforge_local_country::land::Use;
use geoforge_local_country::ways::Rank;
use geoforge_local_sites::Site;
use geoforge_store::Result;
use image::{DynamicImage, ImageBuffer, Luma};
use serde_json::{Value, json};

/// The streams told of, m³/s.
const TOLD_M3_S: f32 = 0.2;

pub(crate) fn files(m: &LocalMap) -> Result<Vec<(&'static str, Vec<u8>)>> {
    let text = |v: &Value| serde_json::to_vec_pretty(v).map_err(|e| geoforge_store::StoreError::Invalid(e.to_string()));
    let (heights, least, most) = heights(m);
    let about = json!({
        "world": m.world,
        "latitude": m.centre.0,
        "longitude": m.centre.1,
        "km": m.options.km,
        "cell_km": m.options.cell_km,
        "people": m.people().round(),
        "height_png": { "metres_at_0": least, "metres_at_65535": most },
        "cover_png": covers(),
        "pictures": "map.png is north up; a .pgw beside a picture places it in degrees of longitude and latitude",
    });
    let cell = m.terrain.window.lon_step;
    Ok(vec![
        ("map.json", text(&about)?),
        ("places.geojson", text(&places(m))?),
        ("ways.geojson", text(&ways(m))?),
        ("waters.geojson", text(&waters(m))?),
        ("deposits.geojson", text(&deposits(m))?),
        ("sites.geojson", text(&sites(m))?),
        ("height.png", geoforge_render::png(&heights)?),
        ("cover.png", geoforge_render::png(&cover(m))?),
        ("map.pgw", placed(m, cell / draw::FINE as f64)),
        ("height.pgw", placed(m, cell)),
        ("cover.pgw", placed(m, cell)),
    ])
}

/// Longitude and latitude of a point in cells of the window, to a metre or so.
pub(crate) fn degrees(m: &LocalMap, (x, y): (f64, f64)) -> [f64; 2] {
    let (lat, lon) = m.terrain.window.at(x, y);
    spoken(UnitVec3::from_lat_lon(lat, lon))
}

/// Longitude and latitude, to a metre or so.
fn spoken(p: UnitVec3) -> [f64; 2] {
    let at = p.to_lat_lon();
    [at.lon_deg, at.lat_deg].map(|v| (v * 1e5).round() / 1e5)
}

fn collection(features: Vec<Value>) -> Value {
    json!({ "type": "FeatureCollection", "features": features })
}

fn feature(kind: &str, coordinates: &Value, properties: &Value) -> Value {
    json!({ "type": "Feature", "geometry": { "type": kind, "coordinates": coordinates }, "properties": properties })
}

/// The middle of cell `i`.
fn middle(m: &LocalMap, i: usize) -> [f64; 2] {
    let w = &m.terrain.window;
    degrees(m, ((i % w.width) as f64 + 0.5, (i / w.width) as f64 + 0.5))
}

/// What is told of a place, for files and page alike.
pub(crate) fn told(m: &LocalMap, k: usize) -> Value {
    let p = &m.country.places[k];
    let s = &p.spot;
    let km2 = |v: f64| (v * 100.0).round() / 100.0;
    json!({
        // What may be changed on a local map; its towns are the world's.
        "id": (s.town.is_none() && !s.away()).then(|| geoforge_local_marks::id(s.seed)),
        "name": s.name,
        "kind": s.kind.name(),
        "people": s.people.round(),
        "culture": s.culture.and_then(|c| m.cultures.get(&c.0)),
        "technology": geoforge_people::technology::name(s.technology),
        "by": m.by[k],
        "has": p.has,
        "households": p.does.iter().map(|(what, n)| json!([what, n])).collect::<Vec<_>>(),
        "sells": p.sells,
        "buys": p.buys,
        "market": p.market.map(|(k, _)| &m.country.places[k].spot.name),
        "market_km": p.market.map(|(_, km)| km.round()),
        "land_km2": { "fields": km2(p.land.fields), "meadow": km2(p.land.meadow), "pasture": km2(p.land.pasture), "woods": km2(p.land.woods) },
        "season": s.round.map(|r| r.here.name()),
        "moves": s.round.map(|r| json!({ "season": r.here.other().name(), "to": spoken(r.to), "km": r.km.round(), "bearing": m.terrain.window.middle(s.cell).bearing_to(r.to).round() })),
        "away": s.away(),
        "height_m": m.terrain.height[s.cell].round(),
    })
}

fn places(m: &LocalMap) -> Value {
    let all = (0..m.country.places.len()).filter(|&k| m.terrain.window.shown(m.country.places[k].spot.cell));
    collection(all.map(|k| feature("Point", &json!(middle(m, m.country.places[k].spot.cell)), &told(m, k))).collect())
}

fn ways(m: &LocalMap) -> Value {
    let line = |cells: &[usize]| eased(&m.terrain.window, cells).into_iter().map(|p| degrees(m, p)).collect::<Vec<_>>();
    let shown = m.country.ways.iter().filter(|w| w.cells.iter().any(|&i| m.terrain.window.shown(i)));
    collection(
        shown
            .map(|w| {
                feature(
                    "LineString",
                    &json!(line(&w.cells)),
                    &json!({ "kind": match w.rank { Rank::Road => "road", Rank::Lane => "lane", Rank::Path => "path" }, "trade": w.trade, "carries": w.carries }),
                )
            })
            .collect(),
    )
}

fn waters(m: &LocalMap) -> Value {
    let line = |run: &[(f64, f64, f64)]| run.iter().map(|p| degrees(m, (p.0, p.1))).collect::<Vec<_>>();
    let flow = |run: &[(f64, f64, f64)]| run.iter().map(|p| p.2).fold(0.0, f64::max);
    let mut all = Vec::new();
    for r in &m.rivers {
        all.extend(r.runs.iter().map(|run| feature("LineString", &json!(line(run)), &json!({ "kind": "river", "name": r.name, "flow_m3_s": flow(run).round() }))));
    }
    all.extend(draw::streams(m, TOLD_M3_S).iter().map(|run| feature("LineString", &json!(line(run)), &json!({ "kind": "stream", "flow_m3_s": (flow(run) * 100.0).round() / 100.0 }))));
    all.extend(m.sheets.iter().map(|s| feature("Point", &json!(middle(m, s.middle)), &json!({ "kind": s.kind.name(), "name": s.name }))));
    collection(all)
}

fn deposits(m: &LocalMap) -> Value {
    let shown = m.country.mines.iter().filter(|d| m.terrain.window.shown(d.cell));
    let by = |k: Option<usize>| k.map(|k| &m.country.places[k].spot.name);
    collection(
        shown
            .map(|d| {
                let told = json!({ "kind": d.kind.name(), "setting": d.setting, "depth_m": d.depth_m.round(), "size": d.size.name(), "state": d.state.name(), "worked_by": by(d.by) });
                feature("Point", &json!(middle(m, d.cell)), &told)
            })
            .collect(),
    )
}

/// What is told of something that stands by itself.
pub(crate) fn standing(s: &Site) -> Value {
    json!({ "id": s.landmark.is_none().then(|| geoforge_local_marks::id(s.seed)), "name": s.name, "kind": s.kind.name(), "why": s.why })
}

fn sites(m: &LocalMap) -> Value {
    let shown = m.sites.iter().filter(|s| m.terrain.window.shown(s.cell));
    collection(shown.map(|s| feature("Point", &json!(middle(m, s.cell)), &standing(s))).collect())
}

/// The cells shown, row by row from the north-west.
fn cells(m: &LocalMap) -> impl Iterator<Item = usize> + '_ {
    let w = &m.terrain.window;
    (0..w.len()).filter(|&i| w.shown(i))
}

/// Heights as grey of 16 bits, and what its ends stand for, m.
fn heights(m: &LocalMap) -> (DynamicImage, f32, f32) {
    let h: Vec<f32> = cells(m).map(|i| m.terrain.height[i]).collect();
    let (least, most) = h.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    let (wide, high) = m.shown();
    let grey = ImageBuffer::from_fn(wide as u32, high as u32, |x, y| Luma([((h[y as usize * wide + x as usize] - least) / (most - least).max(1e-3) * 65535.0).round() as u16]));
    (DynamicImage::ImageLuma16(grey), least, most)
}

/// What each grey of the cover stands for.
fn covers() -> Value {
    let wild = Earth::ALL.iter().enumerate().map(|(k, e)| (k.to_string(), json!(e.class().slug)));
    let used = [(Use::Field, "fields"), (Use::Meadow, "meadow"), (Use::Pasture, "pasture"), (Use::Built, "houses")].map(|(u, name)| (grey(u, 0).to_string(), json!(name)));
    Value::Object(wild.chain(used).collect())
}

fn grey(u: Use, wild: usize) -> u8 {
    match u {
        Use::Wild => wild as u8,
        Use::Field => 100,
        Use::Meadow => 101,
        Use::Pasture => 102,
        Use::Built => 103,
    }
}

fn cover(m: &LocalMap) -> DynamicImage {
    let (wide, high) = m.shown();
    let of = |i: usize| grey(m.country.uses[i], Earth::ALL.iter().position(|&e| e == m.terrain.grows[i]).unwrap_or(0));
    let all: Vec<u8> = cells(m).map(of).collect();
    DynamicImage::ImageLuma8(ImageBuffer::from_fn(wide as u32, high as u32, |x, y| Luma([all[y as usize * wide + x as usize]])))
}

/// A world file: where a picture of points `lon_step` degrees wide lies.
fn placed(m: &LocalMap, lon_step: f64) -> Vec<u8> {
    let w = &m.terrain.window;
    let lat_step = lon_step * w.lat_step / w.lon_step;
    let (lat, lon) = w.at(w.margin as f64, w.margin as f64);
    format!("{lon_step}\n0\n0\n{}\n{}\n{}\n", -lat_step, lon + lon_step / 2.0, lat - lat_step / 2.0).into_bytes()
}
