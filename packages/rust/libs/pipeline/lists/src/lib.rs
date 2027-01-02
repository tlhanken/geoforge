//! What a world holds in lists, in words: its past as its layers tell it, and the places on it.

pub mod animals;

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Grid;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::{Event, EventKind, Partition, Place};
use geoforge_products::history::{self, Geometry, TerraneOrigin};
use geoforge_products::{ProductData, Products};
use serde::Serialize;

/// Something that happened.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Happened {
    /// When, million years ago; what lasted began then.
    pub ma: f64,
    /// When it ended, if it lasted.
    pub to_ma: Option<f64>,
    pub what: String,
    /// The middle of where, degrees.
    pub lat: f64,
    pub lon: f64,
}

/// One layer's telling of the past.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Telling {
    pub product: &'static str,
    pub title: &'static str,
    /// The oldest first.
    pub events: Vec<Happened>,
}

/// The past of a world, as each layer that keeps one tells it.
#[must_use]
pub fn past(products: &Products) -> Vec<Telling> {
    TOLD.into_iter()
        .filter_map(|(p, title)| {
            let mut events: Vec<Happened> = match products.get(p)? {
                ProductData::PastEvents(e) | ProductData::DriftPast(e) => e.features.iter().filter_map(old).collect(),
                ProductData::TectonicEvents(t) | ProductData::GeologyEvents(t) => t.events.rows.values().filter_map(recent).collect(),
                _ => return None,
            };
            events.sort_by(|a, b| b.ma.total_cmp(&a.ma));
            (!events.is_empty()).then(|| Telling { product: p.name(), title, events })
        })
        .collect()
}

/// What tells of the past, by what it tells of.
pub const TOLD: [(ProductId, &str); 4] = [
    (ProductId::DriftPast, "The plates' journey"),
    (ProductId::TectonicEvents, "The edges of the plates now"),
    (ProductId::PastEvents, "How the continents were put together"),
    (ProductId::GeologyEvents, "How the ground was shaped"),
];

/// An event on today's map.
fn old(e: &history::PastEvent) -> Option<Happened> {
    let points: Vec<[f64; 2]> = match &e.geometry {
        Geometry::Point { coordinates } => vec![*coordinates],
        Geometry::MultiPoint { coordinates } | Geometry::LineString { coordinates } => coordinates.clone(),
        Geometry::Polygon { coordinates } => coordinates.first()?.clone(),
    };
    let at = UnitVec3::centroid(points.iter().map(|&[lon, lat]| UnitVec3::from_lat_lon(lat, lon)))?.to_lat_lon();
    use history::EventKind as K;
    let (ma, to_ma, what) = match &e.properties.kind {
        K::Craton { age_ma } => (*age_ma, None, "an old block forms".to_string()),
        K::Terrane { age_ma, origin, .. } => {
            let from = match origin {
                TerraneOrigin::Arc => "an island arc",
                TerraneOrigin::Ocean => "a piece of ocean floor",
                TerraneOrigin::Microcontinent => "a small continent",
            };
            (*age_ma, None, format!("{from} is welded on"))
        }
        K::Collision { age_ma, .. } => (*age_ma, None, "continents collide, and mountains rise".into()),
        K::Subduction { from_ma, to_ma, .. } => (*from_ma, Some(*to_ma), "an ocean floor goes down under a continent".into()),
        K::Rift { age_ma, beta, failed, .. } => (*age_ma, None, format!("a continent is stretched {beta:.1} times as wide{}", if *failed { ", and does not part" } else { "" })),
        K::PlumeHead { age_ma, added_km, .. } => (*age_ma, None, format!("a plume pours out lava, {added_km:.0} km of crust")),
    };
    // One only numbered has no name of its own.
    let name = &e.properties.name;
    let what = if name.is_empty() || name.ends_with(|c: char| c.is_ascii_digit()) { what } else { format!("{name}: {what}") };
    Some(Happened { ma, to_ma, what, lat: at.lat_deg, lon: at.lon_deg })
}

/// An event of a timeline; `None` if its place is only another layer's row.
fn recent(e: &Event) -> Option<Happened> {
    let (Place::Point { at } | Place::PlatePair { at, .. }) = &e.at else { return None };
    let at = at.to_lat_lon();
    let what = if e.note.is_empty() { kind(e.kind).to_string() } else { e.note.clone() };
    Some(Happened { ma: e.t_ma, to_ma: None, what, lat: at.lat_deg, lon: at.lon_deg })
}

fn kind(k: EventKind) -> &'static str {
    match k {
        EventKind::CratonFormation => "an old block forms",
        EventKind::PaleoOrogeny => "mountains, since worn down",
        EventKind::RiftOnset => "a rift opens",
        EventKind::OceanOpening => "an ocean opens",
        EventKind::SubductionOnset => "subduction begins",
        EventKind::ContinentalCollision => "continents collide",
        EventKind::LargeIgneousProvince => "lava floods the land",
        EventKind::HotspotTrack => "a hotspot leaves its track",
        EventKind::TransformInitiation => "a transform fault forms",
        EventKind::FlatSlab => "a flat slab lifts ranges far inland",
        EventKind::CrustalDichotomy => "the crust splits into highlands and lowlands",
        EventKind::GlobalResurfacing => "the whole surface is renewed",
        EventKind::ImpactBasin => "an impact digs a basin",
        EventKind::VolcanicRise => "a volcanic rise swells",
        EventKind::ShellRenewal => "the ice is renewed from below",
        EventKind::InlandUplift => "old blocks are squeezed into ranges",
    }
}

/// A place in a list of them.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Listed {
    pub lat: f64,
    pub lon: f64,
    pub kind: String,
    pub told: String,
    /// About how far across it is, km, and so how large its name is written; zero for a place.
    pub across_km: f64,
}

/// The places `map` lists on a grid and a body's radius in km, each in words: forts and holy places, passes, giant
/// deposits, what is named, or whose land is where, the greatest first.
#[must_use]
pub fn places(products: &Products, (grid, radius_km): (&dyn Grid, f64), map: ProductId) -> Vec<Listed> {
    match map {
        ProductId::Landmarks => products
            .landmarks()
            .into_iter()
            .flat_map(|t| t.rows.values())
            .map(|l| Listed { lat: l.lat_deg, lon: l.lon_deg, kind: l.kind.clone(), told: format!("{}, a {}: {}", l.name, l.kind, l.stands), across_km: 0.0 })
            .collect(),
        ProductId::Passes => {
            products.passes().into_iter().flat_map(|t| t.rows.values()).map(|p| Listed { lat: p.lat_deg, lon: p.lon_deg, kind: p.hauled.name().into(), told: p.told(), across_km: 0.0 }).collect()
        }
        ProductId::Deposits => products.deposits().into_iter().flat_map(|t| t.rows.values()).map(deposit).collect(),
        ProductId::Features => {
            let mut out: Vec<Listed> = products.features().into_iter().flat_map(|t| t.rows.values()).map(feature).collect();
            out.sort_by(|a, b| b.across_km.total_cmp(&a.across_km));
            out
        }
        ProductId::Cultures => products.cultures().map_or_else(Vec::new, |p| held(p, grid, radius_km, map, |c| &c.name)),
        ProductId::States => products.states().map_or_else(Vec::new, |p| held(p, grid, radius_km, map, |s| &s.name)),
        ProductId::Faiths => products.faiths().map_or_else(Vec::new, |p| held(p, grid, radius_km, map, |f| &f.name)),
        _ => Vec::new(),
    }
}

/// Whose land is where: each owner by name at the middle of its land.
fn held<E>(of: &Partition<E>, grid: &dyn Grid, radius_km: f64, map: ProductId, name: impl Fn(&E) -> &String) -> Vec<Listed> {
    let mut out: Vec<Listed> = of
        .cells_by_owner()
        .into_iter()
        .filter_map(|(k, cells)| {
            let middle = UnitVec3::centroid(cells.iter().map(|&c| grid.center(c)))?;
            // On its own land, though it lies round another's or round a sea.
            let at = cells.iter().map(|&c| grid.center(c)).max_by(|a, b| a.dot(middle).total_cmp(&b.dot(middle)))?.to_lat_lon();
            let across_km = radius_km * cells.iter().map(|&c| grid.area_sr(c)).sum::<f64>().sqrt();
            Some(Listed { lat: at.lat_deg, lon: at.lon_deg, kind: map.name().into(), told: name(of.table.get(k)?).clone(), across_km })
        })
        .collect();
    out.sort_by(|a, b| b.across_km.total_cmp(&a.across_km));
    out
}

/// Its name with what it is; its size is for its label.
fn feature(f: &geoforge_products::surface::Feature) -> Listed {
    // A river's basin is about as wide as this share of the square root of its water.
    let across_km = if f.kind == geoforge_products::surface::FeatureKind::River { 8.0 * f.size.sqrt() } else { f.size.sqrt() };
    Listed { lat: f.lat_deg, lon: f.lon_deg, kind: f.kind.name().into(), told: f.titled(), across_km }
}

fn deposit(d: &geoforge_products::surface::GiantDeposit) -> Listed {
    let depth = if d.depth_m < 1.0 { "at the surface".into() } else { format!("{} m down", num(d.depth_m)) };
    let mut kind = d.kind.replace('_', " ");
    kind[..1].make_ascii_uppercase();
    Listed { lat: d.lat_deg, lon: d.lon_deg, told: format!("{kind}, {}: {} Mt of ore, {depth}", d.setting, num(d.ore_mt)), kind: d.kind.clone(), across_km: 0.0 }
}

/// A number to read: thousands apart, and no more places than it needs.
#[must_use]
pub fn num(x: f64) -> String {
    if x.abs() >= 1000.0 {
        let s = format!("{:.0}", x.abs());
        let mut out = String::new();
        for (i, ch) in s.chars().enumerate() {
            if i > 0 && (s.len() - i) % 3 == 0 {
                out.push(',');
            }
            out.push(ch);
        }
        format!("{}{out}", if x < 0.0 { "−" } else { "" })
    } else if x.abs() >= 10.0 || x == x.round() {
        format!("{x:.0}").replace('-', "−")
    } else if x.abs() >= 1.0 {
        format!("{x:.1}").replace('-', "−")
    } else {
        format!("{x:.2}").replace('-', "−")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::key::Key;
    use geoforge_core::shapes::{Field, Table, Timeline};
    use geoforge_products::history::{EventProperties, PastEvent, PastEvents};
    use geoforge_products::surface::{GiantDeposit, Hauled, Landmark, Pass};

    fn grid() -> geoforge_core::grid::EquirectGrid {
        geoforge_core::grid::EquirectGrid::new(72, 36).unwrap()
    }

    fn table<T>(rows: impl IntoIterator<Item = T>) -> Table<T> {
        let mut out = Table::new();
        rows.into_iter().zip(1..).for_each(|(r, k)| {
            out.insert(Key(k), r);
        });
        out
    }

    /// Each layer's events are told oldest first, in words, at the middle of where they lie; a
    /// layer that tells nothing is left out.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-LISTS-TOLD-001"))]
    fn the_past_is_told_in_words() {
        let event = |kind, coordinates| PastEvent { geometry: Geometry::MultiPoint { coordinates }, properties: EventProperties { name: String::new(), kind } };
        let across = vec![[170.0, 0.0], [-170.0, 0.0]];
        let features = vec![
            event(history::EventKind::Collision { age_ma: 300.0, width_km: 100.0, root_km: None }, across.clone()),
            event(history::EventKind::Subduction { from_ma: 700.0, to_ma: 500.0, upper: history::Side::Left, reach_km: 100.0 }, across),
        ];
        let row = |t_ma, note: &str| Event { t_ma, kind: EventKind::RiftOnset, at: Place::Point { at: UnitVec3::from_lat_lon(10.0, 20.0) }, magnitude: 1.0, causes: Vec::new(), note: note.into() };
        let mut p = Products::new();
        p.insert(ProductData::PastEvents(PastEvents { features }));
        p.insert(ProductData::GeologyEvents(Timeline { events: table([row(5.0, ""), row(9.0, "a crack")]) }));
        p.insert(ProductData::TectonicEvents(Timeline { events: Table::new() }));
        let told = past(&p);
        assert_eq!(told.iter().map(|t| t.product).collect::<Vec<_>>(), ["past_events", "geology_events"]);
        let first = &told[0].events[0];
        assert!((first.ma, first.to_ma) == (700.0, Some(500.0)) && first.lat.abs() < 1e-9 && (first.lon.abs() - 180.0).abs() < 1e-9, "{first:?}");
        assert_eq!(told[1].events.iter().map(|e| e.what.as_str()).collect::<Vec<_>>(), ["a crack", "a rift opens"]);
    }

    /// Who holds land is named on it, the greatest first, though the middle of its land is another's.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-LISTS-TOLD-003"))]
    fn holders_are_named_on_their_land() {
        let grid = grid();
        let state = |name: &str| geoforge_products::surface::State { name: name.into(), color: [0; 3], rule: String::new(), capital: None };
        // One round about the other.
        let ring = |c| {
            let away = grid.center(c).angle_to(UnitVec3::from_lat_lon(0.0, 0.0)).to_degrees();
            if away < 15.0 { 2 } else { u32::from(away < 50.0) }
        };
        let owner = Field::from_values(grid.spec(), grid.cells().map(ring).collect());
        let mut p = Products::new();
        p.insert(ProductData::States(Partition { owner, table: table([state("Round"), state("Within")]) }));
        let told = places(&p, (&grid, 6371.0), ProductId::States);
        assert_eq!(told.iter().map(|l| l.told.as_str()).collect::<Vec<_>>(), ["Round", "Within"]);
        let states = p.states().unwrap();
        assert!(told.iter().zip(1..).all(|(l, k)| states.owner_of(grid.locate(UnitVec3::from_lat_lon(l.lat, l.lon))) == Some(Key(k))), "{told:?}");
        assert!((told[1].across_km - 2947.0).abs() < 300.0, "{told:?}");
        assert!(places(&p, (&grid, 6371.0), ProductId::Biome).is_empty());
    }

    /// Forts, holy places, passes and giant deposits are listed in words where they lie; no other map is.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-LISTS-TOLD-002"))]
    fn places_are_listed_in_words() {
        let mut p = Products::new();
        let fort = Landmark { name: "Hold".into(), kind: "fort".into(), lat_deg: 1.0, lon_deg: 2.0, stands: "a pass".into(), state: None, faith: None, serves: 0.0 };
        let ore = GiantDeposit { kind: "rare_earths".into(), setting: "carbonatite".into(), lat_deg: 3.0, lon_deg: 4.0, ore_mt: 1200.0, depth_m: 0.0, age_ma: 90.0 };
        p.insert(ProductData::Landmarks(table([fort])));
        let pass = Pass { name: "High Gap".into(), lat_deg: 5.0, lon_deg: 6.0, height_m: 2100.0, climb_m: 700.0, joins: [[5.0, 5.0], [5.0, 7.0]], hauled: Hauled::PackBeasts, snowed_up: 4 };
        p.insert(ProductData::Passes(table([pass])));
        p.insert(ProductData::Deposits(table([ore])));
        assert_eq!(places(&p, (&grid(), 6371.0), ProductId::Landmarks), [Listed { lat: 1.0, lon: 2.0, kind: "fort".into(), told: "Hold, a fort: a pass".into(), across_km: 0.0 }]);
        assert_eq!(places(&p, (&grid(), 6371.0), ProductId::Passes)[0].told, "High Gap, 2100 m high: pack beasts can cross, and no carts; snow closes it for 4 months");
        assert_eq!(places(&p, (&grid(), 6371.0), ProductId::Deposits)[0].told, "Rare earths, carbonatite: 1,200 Mt of ore, at the surface");
        assert!(places(&p, (&grid(), 6371.0), ProductId::Biome).is_empty());
    }
}
