//! The map as one page that opens anywhere: a picture of the ground, with the ways, places and
//! deposits drawn over it as it is panned and zoomed, and what is known of each.

use crate::{LocalMap, draw, eased, geo};
use geoforge_local_country::mines::State;
use geoforge_local_country::ways::Rank;
use geoforge_store::Result;
use serde_json::{Value, json};

const PAGE: &str = include_str!("page.html");
/// The tools to change a map.
const CHANGE: &str = include_str!("change.html");

/// The page; with tools to change the map if it is told where to send changes and take them back.
pub(crate) fn page(m: &LocalMap, change: Option<(&str, &str)>) -> Result<String> {
    page_with(m, draw::base(m).image(), change)
}

pub(crate) fn page_with(m: &LocalMap, img: image::RgbImage, change: Option<(&str, &str)>) -> Result<String> {
    let picture = geoforge_render::png(&img.into())?;
    // Nothing in the names can end the script they stand in.
    let mut known = known(m);
    if let Some((keep, back)) = change {
        let w = &m.terrain.window;
        // Degrees at the north-west corner, and to a kilometre south and east.
        let (lat, lon) = w.at(w.margin as f64, w.margin as f64);
        known["change"] = json!({ "keep": keep, "back": back, "changes": m.changes, "adrift": m.adrift, "corner": [lat, lon], "to_a_km": [-w.lat_step / w.cell_km, w.lon_step / w.cell_km] });
    }
    let known = serde_json::to_string(&known)?.replace('<', "\\u003c");
    let title = title(m).replace('&', "&amp;").replace('<', "&lt;");
    Ok(PAGE.replace("@TITLE@", &title).replace("@PICTURE@", &base64(&picture)).replace("@CHANGE@", if change.is_some() { CHANGE } else { "" }).replace("@KNOWN@", &known))
}

/// Named for the greatest place near its middle.
fn title(m: &LocalMap) -> String {
    let w = &m.terrain.window;
    let greatest = m.country.places.iter().filter(|p| w.shown(p.spot.cell)).max_by(|a, b| a.spot.people.total_cmp(&b.spot.people));
    greatest.map_or_else(|| format!("Wild country, {}", m.world), |p| format!("The country about {}, {}", p.spot.name, m.world))
}

/// What the page draws and tells, places by kilometres from the map's north-west corner.
fn known(m: &LocalMap) -> Value {
    let w = &m.terrain.window;
    let km = |v: f64| ((v - w.margin as f64) * w.cell_km * 100.0).round() / 100.0;
    let at = |i: usize| [km((i % w.width) as f64 + 0.5), km((i / w.width) as f64 + 0.5)];
    let line = |p: Vec<(f64, f64)>| p.into_iter().map(|p| [km(p.0), km(p.1)]).collect::<Vec<_>>();
    let mut places: Vec<usize> = (0..m.country.places.len()).filter(|&k| w.shown(m.country.places[k].spot.cell)).collect();
    places.sort_by(|&a, &b| m.country.places[b].spot.people.total_cmp(&m.country.places[a].spot.people));
    let ways = |rank: Rank| m.country.ways.iter().filter(move |w| w.rank == rank).map(|way| line(eased(w, &way.cells))).collect::<Vec<_>>();
    let rivers =
        m.rivers.iter().map(|r| json!({ "name": r.name, "flow": r.flow_m3_s.round(), "runs": r.runs.iter().map(|run| line(run.iter().step_by(4).map(|p| (p.0, p.1)).collect())).collect::<Vec<_>>() }));
    let mines = m.country.mines.iter().filter(|d| w.shown(d.cell)).map(|d| {
        json!({ "at": at(d.cell), "kind": d.kind.name(), "setting": d.setting, "depth": d.depth_m.round(), "size": d.size.name(), "state": d.state.name(), "worked": d.state == State::Worked, "by": d.by.map(|k| &m.country.places[k].spot.name) })
    });
    json!({
        "world": m.world,
        "centre": geo::degrees(m, (w.width as f64 / 2.0, w.height as f64 / 2.0)),
        "km": m.shown().0 as f64 * w.cell_km,
        "people": m.people().round(),
        "places": places.into_iter().map(|k| json!({ "at": at(m.country.places[k].spot.cell), "told": geo::told(m, k) })).collect::<Vec<_>>(),
        "roads": ways(Rank::Road),
        "lanes": ways(Rank::Lane),
        "paths": ways(Rank::Path),
        "waters": m.sheets.iter().map(|s| json!({ "name": s.name, "at": at(s.middle), "deep": (s.deep_km * 100.0).round() / 100.0 })).collect::<Vec<_>>(),
        "rivers": rivers.collect::<Vec<_>>(),
        "sites": m.sites.iter().filter(|s| w.shown(s.cell)).map(|s| json!({ "at": at(s.cell), "stands": geo::standing(s) })).collect::<Vec<_>>(),
        "mines": mines.collect::<Vec<_>>(),
    })
}

/// Bytes as text a page can hold.
fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for three in bytes.chunks(3) {
        let n = three.iter().fold(0u32, |n, &b| n << 8 | u32::from(b)) << (8 * (3 - three.len()));
        for k in 0..4 {
            out.push(if k <= three.len() { LETTERS[(n >> (18 - 6 * k) & 63) as usize] as char } else { '=' });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MAP-PAGE-003"))]
    fn bytes_are_written_as_base64_is() {
        let of = |s: &str| super::base64(s.as_bytes());
        assert_eq!([of(""), of("f"), of("fo"), of("foo"), of("foobar")], ["", "Zg==", "Zm8=", "Zm9v", "Zm9vYmFy"]);
    }
}
