//! What the tests of local maps share: a plain world whose people are set by hand.

use crate::common::even_land;
use geoforge_core::grid::{AnyGrid, Grid, GridSpec};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_local_country::{Country, Place};
use geoforge_local_terrain::Terrain;
use geoforge_products::surface::{Culture, Living};
use geoforge_products::{ProductData, Products};

pub const RADIUS_KM: f64 = 6371.0;
pub const ROOT: Seed = Seed(11);

/// Cells of 39 km.
pub fn grid() -> AnyGrid {
    GridSpec::Equirect { width: 1024, height: 512 }.build().unwrap()
}

pub fn set(p: &mut Products, id: ProductId, g: &AnyGrid, of: impl Fn(f64, f64) -> f32) {
    let at = |c| {
        let ll = g.center(c).to_lat_lon();
        of(ll.lat_deg, ll.lon_deg)
    };
    p.insert(ProductData::from_scalar(id, Field::from_values(g.spec(), g.cells().map(at).collect())).unwrap());
}

/// Medieval people of one culture, `density` of them on each square kilometre.
pub fn peopled(g: &AnyGrid, density: impl Fn(f64, f64) -> f32, living: Living) -> Products {
    let mut p = even_land(g);
    set(&mut p, ProductId::Population, g, density);
    set(&mut p, ProductId::Technology, g, |_, _| 3.0);
    let folk = Culture {
        name: "Folk".into(),
        family: "Folk".into(),
        color: [9; 3],
        mother: None,
        hearth: g.center(0),
        years: 5000.0,
        technology: 3.0,
        living,
        kind: None,
        way: None,
        descent: Vec::new(),
        namer: "norse".into(),
    };
    p.insert(ProductData::Cultures(Partition { owner: Field::filled(g.spec(), 1), table: Table { rows: [(Key(1), folk)].into() } }));
    p
}

pub fn shown<'a>(t: &'a Terrain, c: &'a Country) -> Vec<&'a Place> {
    c.places.iter().filter(|p| t.window.shown(p.spot.cell)).collect()
}
