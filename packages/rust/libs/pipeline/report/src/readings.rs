//! What a world's layers hold at one place, in words: each stored layer read at the place's
//! cell, by layer in the pipeline's order, then the derived maps given read there too.

use crate::{GROUPS, heading, num};
use geoforge_body::BodyContext;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, Grid};
use geoforge_core::key::Key;
use geoforge_folk::{Folk, Part};
use geoforge_pipeline::views::{Map, View};
use geoforge_products::surface::Category;
use geoforge_products::{ProductData, Products};
use serde::Serialize;

/// One layer's value at a place.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Reading {
    /// The layer's heading ([`GROUPS`]).
    pub group: &'static str,
    /// The map's name, as the maps are named.
    pub map: &'static str,
    pub name: String,
    pub value: String,
}

/// What `products` hold at `cell`, and what the derived `views` read there.
#[must_use]
pub fn readings(products: &Products, grid: &AnyGrid, body: &BodyContext, cell: Cell, views: &[(View, &Map)]) -> Vec<Reading> {
    let mut out: Vec<Reading> = products.iter().filter_map(|(p, d)| read(d, (products, grid), cell, body.exterior.radius_km).map(|(name, value)| reading(p.name(), name, value))).collect();
    for (v, map) in views {
        if let Some(value) = view_value(map, cell as usize) {
            out.push(reading(v.name(), crate::caption(v.name()), value));
        }
    }
    out.extend(among(products, grid, body, cell));
    let order = |r: &Reading| GROUPS.iter().position(|(_, h, _)| *h == r.group).unwrap_or(GROUPS.len());
    out.sort_by_key(order);
    out
}

/// Those who live at `cell` beside its own culture and faith, and the people its own were once one with.
fn among(products: &Products, grid: &AnyGrid, body: &BodyContext, cell: Cell) -> Vec<Reading> {
    let Ok(folk) = Folk::of(products, grid, body.exterior.radius_km) else { return Vec::new() };
    let told = |parts: Vec<Part>, called: &dyn Fn(Key) -> Option<String>| {
        let some = parts.iter().filter(|p| p.share >= 0.01).filter_map(|p| Some(format!("{} {:.0}%", called(p.of)?, 100.0 * p.share)));
        some.collect::<Vec<_>>().join(", ")
    };
    let mut out = Vec::new();
    let cultures = folk.cultures_at(cell);
    let sister = folk.sisters().iter().find(|s| folk.culture_of(cell) == Some(s.key));
    if let Some((s, one)) = sister.and_then(|s| Some((s, folk.culture(s.of)?))) {
        out.push(reading("mixing", "Parted by a border".into(), format!("{}, who were one with the {}", s.row.name, one.name)));
    }
    if cultures.len() > 1 {
        out.push(reading("mixing", "Who lives there".into(), told(cultures, &|k| folk.culture(k).map(|c| c.name.clone()))));
    }
    let faiths = folk.faiths_at(cell);
    if faiths.len() > 1 {
        out.push(reading("mixing", "What they believe".into(), told(faiths, &|k| products.faiths()?.table.get(k).map(|f| f.name.clone()))));
    }
    out
}

fn reading(map: &'static str, name: String, value: String) -> Reading {
    Reading { group: heading(map).unwrap_or("Other"), map, name, value }
}

/// A product's name and value at `cell`, `None` where it holds nothing to tell there.
fn read(data: &ProductData, (products, grid): (&Products, &AnyGrid), cell: Cell, radius_km: f64) -> Option<(String, String)> {
    let at = grid.center(cell);
    solid(data, at, cell, radius_km).or_else(|| fluid(data, at, cell)).or_else(|| peopled(data, (products, grid), cell))
}

/// The plates', crust's and rocks' layers at `cell`.
fn solid(data: &ProductData, at: UnitVec3, cell: Cell, radius_km: f64) -> Option<(String, String)> {
    let c = cell as usize;
    let caption = || crate::caption(data.id().name());
    let ma = |x: f32| format!("{} Ma", num(f64::from(x)));
    Some(match data {
        ProductData::Plates(p) => {
            let plate = p.row_at(cell)?;
            let v = plate.velocity_km_per_myr(at, radius_km);
            let (speed, bearing) = along(at, [v.x, v.y, v.z]);
            ("Plate".into(), format!("{}, moving {:.1} cm/yr toward {}", plate.name, speed / 10.0, compass(bearing)))
        }
        ProductData::CrustType(f) => ("Crust".into(), f.values[c].name().to_lowercase()),
        ProductData::CrustAge(f) => ("Crust age".into(), ma(f.values[c])),
        ProductData::Provinces(p) => {
            let row = p.row_at(cell)?;
            let rate = if row.convergence_rate_cm_yr > 0.0 { format!(", closing at {:.1} cm/yr", row.convergence_rate_cm_yr) } else { String::new() };
            ("Province".into(), format!("{}{rate}", row.kind.name()))
        }
        ProductData::Lithology(p) => ("Surface rock".into(), p.row_at(cell)?.name.clone()),
        ProductData::Blocks(p) => {
            let b = p.row_at(cell)?;
            ("Old block".into(), format!("{}, {} Ma", b.kind.name(), num(b.age_ma)))
        }
        ProductData::RockAge(f) | ProductData::ThermotectonicAge(f) => (caption(), ma(f.values[c])),
        ProductData::BoundaryAge(f) if f.values[c] > 0.0 => (caption(), ma(f.values[c])),
        ProductData::CrustThickness(f) => (caption(), format!("{:.1} km", f.values[c])),
        ProductData::Stretching(f) if f.values[c] > 1.001 => (caption(), format!("β {:.2}", f.values[c])),
        ProductData::Plumes(f) | ProductData::Upwellings(f) if f.values[c] > 0.0 => (caption(), format!("strength {:.2}", f.values[c])),
        _ => return None,
    })
}

/// A town is read out this near it, radians: some 30 km on Earth.
const BESIDE: f64 = 0.005;

/// People on a square kilometre, in words where there are few.
fn people(on_a_km2: f32) -> String {
    match on_a_km2 {
        d if d <= 0.0 => "nobody".into(),
        d if d < 1.0 => format!("one on every {} km²", num(1.0 / f64::from(d))),
        d => num(f64::from(d)),
    }
}

/// The people's layers at `cell`.
fn peopled(data: &ProductData, (products, grid): (&Products, &AnyGrid), cell: Cell) -> Option<(String, String)> {
    let at = grid.center(cell);
    let c = cell as usize;
    let caption = || crate::caption(data.id().name());
    Some(match data {
        ProductData::Cultures(p) => {
            let r = p.row_at(cell)?;
            let kin = if r.name == r.family { String::new() } else { format!(", of the {} family", r.family) };
            let sound = r.namer.trim_start_matches("name ").split([';', '\n', ' ']).next().filter(|n| !n.is_empty()).map(|n| format!("; {n} names")).unwrap_or_default();
            ("Culture".into(), format!("{}{kin}, {}, {} years old{sound}", r.name, r.living.people(), num(r.years)))
        }
        ProductData::Settlements(t) => {
            let s = t.rows.values().filter(|s| at.angle_to(UnitVec3::from_lat_lon(s.lat_deg, s.lon_deg)) < BESIDE).max_by(|a, b| a.people.total_cmp(&b.people))?;
            ("Town".into(), format!("{}, {} people; {}", s.name, num(s.people), geoforge_towns::told(s, &geoforge_towns::waters(products, grid, s))))
        }
        ProductData::States(p) => ("State".into(), geoforge_states::titled(p.row_at(cell)?)),
        ProductData::Faiths(p) => ("Faith".into(), p.row_at(cell)?.name.clone()),
        ProductData::Landmarks(t) => {
            let off = |lat, lon| at.angle_to(UnitVec3::from_lat_lon(lat, lon));
            let l = t.rows.values().filter(|l| off(l.lat_deg, l.lon_deg) < BESIDE).min_by(|a, b| off(a.lat_deg, a.lon_deg).total_cmp(&off(b.lat_deg, b.lon_deg)))?;
            ("Landmark".into(), format!("{}, a {}: {}", l.name, l.kind, l.stands))
        }
        ProductData::Passes(t) => {
            let p = t.rows.values().find(|p| at.angle_to(UnitVec3::from_lat_lon(p.lat_deg, p.lon_deg)) < BESIDE)?;
            ("Pass".into(), p.told())
        }
        ProductData::Features(t) => {
            let mut here: Vec<_> = t.rows.values().filter(|f| f.covers(cell)).collect();
            // What is within another comes before it.
            here.sort_by_key(|f| std::cmp::Reverse(f.kind));
            (!here.is_empty()).then(|| ("Named".into(), here.iter().map(|f| f.titled()).collect::<Vec<_>>().join(", ")))?
        }
        ProductData::SettledYears(f) if f.values[c] > 0.0 => ("Settled".into(), format!("{} years ago", num(f64::from(f.values[c])))),
        ProductData::Technology(f) => (caption(), format!("{} ({:.1})", geoforge_people::technology::name(f64::from(f.values[c])), f.values[c])),
        ProductData::Population(f) => (caption(), people(f.values[c])),
        _ => return None,
    })
}

/// The heights', air's and water's layers at `cell`.
fn fluid(data: &ProductData, at: UnitVec3, cell: Cell) -> Option<(String, String)> {
    let c = cell as usize;
    let caption = || crate::caption(data.id().name());
    Some(match data {
        ProductData::RoughElevation(f) | ProductData::Elevation(f) => (caption(), height(f.values[c])),
        ProductData::Relief(f) => ("Relief within 20 km".into(), format!("{} m", num(f64::from(f.values[c])))),
        ProductData::WindJan(f) | ProductData::WindJul(f) => {
            let (speed, bearing) = along(at, east_north(at, f.values[c]));
            (caption(), format!("{speed:.1} m/s from the {}", compass(bearing + 180.0)))
        }
        ProductData::OceanCurrents(f) => {
            let (speed, bearing) = along(at, east_north(at, f.values[c]));
            (caption(), format!("{speed:.2} m/s toward {}", compass(bearing)))
        }
        ProductData::SstAnomaly(f) => (caption(), format!("{:+.1} °C", f.values[c])),
        ProductData::Temperature(f) | ProductData::TemperatureRange(f) => (caption(), format!("{:.1} °C", f.values[c])),
        ProductData::Precipitation(f) => (caption(), format!("{} mm a year", num(f64::from(f.values[c])))),
        ProductData::PrecipitationWarmShare(f) => ("Rain in the warm half-year".into(), format!("{:.0}%", 100.0 * f.values[c])),
        ProductData::Rivers(n) => {
            let flow = n.nodes.rows.values().filter(|r| r.cell == cell).map(|r| r.discharge_m3_s).fold(0.0, f64::max);
            if flow <= 0.0 {
                return None;
            }
            ("River".into(), format!("{} m³/s", num(flow)))
        }
        ProductData::Lakes(p) => {
            let l = p.row_at(cell)?;
            ("Lake".into(), format!("surface {} m{}", num(l.surface_elevation_m), if l.endorheic { ", no outlet" } else { "" }))
        }
        ProductData::Watersheds(p) => ("Drains to".into(), if p.row_at(cell)?.reaches_sea { "the sea" } else { "a closed basin" }.into()),
        ProductData::Biome(p) => ("Biome".into(), p.row_at(cell)?.name.clone()),
        ProductData::ZonalWind(f) => ("Zonal wind".into(), format!("{:+.0} m/s", f.values[c])),
        ProductData::CloudBands(f) => ("Cloud bands".into(), format!("{:.2}", f.values[c])),
        _ => return None,
    })
}

/// A derived map's value at cell `c`.
fn view_value(map: &Map, c: usize) -> Option<String> {
    match map {
        Map::Classes(k) => k.cells[c].map(|i| told(&k.legend[i])),
        Map::Chances(k) => k.cells[c].map(|x| format!("{:.0}%", 100.0 * x)),
        Map::Quantity(k) => Some(format!("{} {}", num(k.cells[c]), k.units)),
        Map::Colours(_) => None,
    }
}

/// Elevation as height above the sea or depth below it.
fn height(m: f32) -> String {
    if m < 0.0 { format!("{} m below the sea", num(f64::from(-m))) } else { format!("{} m", num(f64::from(m))) }
}

/// A field's east and north components at `at`, as a vector in space.
fn east_north(at: UnitVec3, v: [f32; 2]) -> [f64; 3] {
    let (e, n) = frame(at);
    [0, 1, 2].map(|k| e[k] * f64::from(v[0]) + n[k] * f64::from(v[1]))
}

/// East and north at `at`.
fn frame(at: UnitVec3) -> ([f64; 3], [f64; 3]) {
    let ll = at.to_lat_lon();
    let (lat, lon) = (ll.lat_deg.to_radians(), ll.lon_deg.to_radians());
    ([-lon.sin(), lon.cos(), 0.0], [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()])
}

/// A tangent vector's length and bearing (degrees east of north) at `at`.
fn along(at: UnitVec3, v: [f64; 3]) -> (f64, f64) {
    let (e, n) = frame(at);
    let (ve, vn) = (v[0] * e[0] + v[1] * e[1] + v[2] * e[2], v[0] * n[0] + v[1] * n[1] + v[2] * n[2]);
    (ve.hypot(vn), ve.atan2(vn).to_degrees().rem_euclid(360.0))
}

/// The compass point nearest a bearing.
#[must_use]
pub fn compass(deg: f64) -> &'static str {
    const POINTS: [&str; 16] = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"];
    POINTS[((deg.rem_euclid(360.0) / 22.5).round() as usize) % 16]
}

/// A class in a key: its name, behind its code where that is a symbol people use (`Cfb`), not a mere handle (`all_year`).
pub(crate) fn told(k: &geoforge_pipeline::views::Class) -> String {
    if k.code.starts_with(|c: char| c.is_uppercase()) { format!("{} {}", k.code, k.name) } else { k.name.clone() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::shapes::{Field, Partition, Table};
    use geoforge_pipeline::views::{Class, Classes, Quantity};
    use geoforge_products::surface::Plate;

    /// An 8 by 4 world: one plate turning eastward about the north pole, a sea 200 m deep,
    /// 12.5 °C, a westerly of 5 m/s.
    fn world() -> (Products, AnyGrid, BodyContext, Cell) {
        let spec = GridSpec::Equirect { width: 8, height: 4 };
        let grid = spec.build().unwrap();
        let n = grid.len();
        let mut table = Table::new();
        table.insert(Key(1), Plate { name: "Plate 1".into(), euler_pole: UnitVec3::from_lat_lon(90.0, 0.0), rate_deg_per_myr: 0.5, seed_point: UnitVec3::from_lat_lon(0.0, 0.0) });
        let mut p = Products::new();
        p.insert(ProductData::Plates(Partition { owner: Field::filled(spec, 1), table }));
        p.insert(ProductData::Elevation(Field::filled(spec, -200.0)));
        p.insert(ProductData::Temperature(Field::filled(spec, 12.5)));
        p.insert(ProductData::WindJan(Field::filled(spec, [5.0, 0.0])));
        let body = geoforge_body::Archetype::Earth.context(Key(1), "Earth");
        let cell = grid.locate(UnitVec3::from_lat_lon(10.0, 20.0));
        assert!(n > cell as usize);
        (p, grid, body, cell)
    }

    /// Each stored layer is told in words under its map's heading, in the pipeline's order.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-REPORT-REPORT-003"))]
    fn every_layer_is_read_in_words() {
        let (p, grid, body, cell) = world();
        let r = readings(&p, &grid, &body, cell, &[]);
        let value = |map: &str| r.iter().find(|x| x.map == map).map(|x| x.value.clone()).unwrap();
        assert!(value("plates").starts_with("Plate 1, moving") && value("plates").ends_with("toward E"), "{}", value("plates"));
        assert_eq!(value("elevation"), "200 m below the sea");
        assert_eq!(value("temperature"), "12.5 °C");
        assert_eq!(value("wind_jan"), "5.0 m/s from the W");
        let groups: Vec<&str> = r.iter().map(|x| x.group).collect();
        assert_eq!(groups, ["Tectonics", "Circulation", "Climate", "Erosion"]);
    }

    /// Derived maps given are read too: a class by code and name, a quantity in its units.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-REPORT-REPORT-004"))]
    fn derived_maps_are_read() {
        let (p, grid, body, cell) = world();
        let n = grid.len();
        let class = |code: &str| told(&Class { code: code.into(), name: "Grazed all year".into(), color: [0; 3], area_share: 1.0 });
        assert_eq!((class("all_year").as_str(), class("BSk").as_str()), ("Grazed all year", "BSk Grazed all year"), "only a symbol is told");
        let classes = Map::Classes(Classes { cells: vec![Some(0); n], legend: vec![Class { code: "Cfb".into(), name: "Oceanic".into(), color: [0, 0, 0], area_share: 1.0 }] });
        let quantity = Map::Quantity(Quantity { cells: vec![1234.0; n], units: "m³ a year", contour: 100.0 });
        let r = readings(&p, &grid, &body, cell, &[(View::Koppen, &classes), (View::Timber, &quantity)]);
        assert!(r.iter().any(|x| x.map == "koppen" && x.value == "Cfb Oceanic" && x.group == "Climate"));
        assert!(r.iter().any(|x| x.map == "timber" && x.value == "1,234 m³ a year" && x.group == "Biomes and soils"));
    }
}
