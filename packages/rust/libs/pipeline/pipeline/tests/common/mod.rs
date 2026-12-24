//! What the tests of people and towns share.

use geoforge_core::grid::{AnyGrid, Grid};
use geoforge_core::product::ProductId;
use geoforge_core::shapes::{Field, Network, Partition, Table};
use geoforge_products::{ProductData, Products};

/// Land all over, grass, mild and moist.
pub fn even_land(grid: &AnyGrid) -> Products {
    let field = |v: f32| Field::filled(grid.spec(), v);
    let mut p = Products::new();
    for (id, v) in [
        (ProductId::RockAge, 500.0),
        (ProductId::ThermotectonicAge, 500.0),
        (ProductId::Elevation, 200.0),
        (ProductId::Relief, 60.0),
        (ProductId::Temperature, 12.0),
        (ProductId::TemperatureRange, 15.0),
        (ProductId::Precipitation, 800.0),
        (ProductId::PrecipitationWarmShare, 0.5),
    ] {
        p.insert(ProductData::from_scalar(id, field(v)).unwrap());
    }
    let owner = |k| Field::filled(grid.spec(), k);
    let forest = geoforge_biomes::Earth::TemperateForest;
    p.insert(ProductData::Biome(Partition { owner: owner(forest.key().0 as u32), table: Table { rows: [(forest.key(), forest.class())].into() } }));
    p.insert(ProductData::Provinces(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Lithology(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Lakes(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Watersheds(Partition { owner: owner(0), table: Table::default() }));
    p.insert(ProductData::Rivers(Network::default()));
    p
}
