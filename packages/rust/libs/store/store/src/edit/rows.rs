//! Products edited row by row: tables, a partition's regions, and rivers, each stretch told with
//! the place it leaves.

use super::*;
use geoforge_core::shapes::{Edge, Network, Table};
use geoforge_products::surface::{RiverNode, RiverReach};

/// A place on a river, and where the water goes from it.
#[derive(Serialize, Deserialize)]
struct Place {
    #[serde(flatten)]
    node: RiverNode,
    to: Vec<(Key, RiverReach)>,
}

/// Whether a product's rows are edited on their own, with no cells.
#[must_use]
pub fn by_row(p: ProductId) -> bool {
    matches!(p, ProductId::Settlements | ProductId::Roads | ProductId::Landmarks | ProductId::Passes | ProductId::Features | ProductId::Creatures | ProductId::Deposits | ProductId::Rivers)
}

/// The rows of `data` by key, if it is edited by them.
///
/// # Errors
/// On serialization errors.
pub(super) fn rows(data: &ProductData) -> Result<Option<BTreeMap<Key, serde_json::Value>>> {
    if let ProductData::Rivers(net) = data {
        let mut places: BTreeMap<Key, Place> = net.nodes.iter().map(|(k, n)| (k, Place { node: n.clone(), to: Vec::new() })).collect();
        for e in &net.edges {
            if let Some(from) = places.get_mut(&e.from) {
                from.to.push((e.to, e.attrs.clone()));
            }
        }
        return places.into_iter().map(|(k, p)| Ok((k, serde_json::to_value(p)?))).collect::<Result<_>>().map(Some);
    }
    if !by_row(data.id()) && data.owners().is_none() {
        return Ok(None);
    }
    let rows: BTreeMap<String, serde_json::Value> = serde_json::from_value(codec::encode(data)?.1.unwrap_or_default())?;
    Ok(Some(rows.into_iter().filter_map(|(k, row)| Some((Key(k.parse().ok()?), row))).collect()))
}

/// Set the rivers a patch has and drop those it says are no more; no stretch is left going
/// where no river is.
pub(super) fn set_rivers(net: &mut Network<RiverNode, RiverReach>, patch: &Patch) -> Result<()> {
    let mut ways: BTreeMap<Key, Vec<Edge<RiverReach>>> = BTreeMap::new();
    for e in std::mem::take(&mut net.edges) {
        ways.entry(e.from).or_default().push(e);
    }
    for (&k, row) in &patch.rows {
        ways.remove(&k);
        let Some(row) = row else {
            net.nodes.rows.remove(&k);
            continue;
        };
        let place: Place = serde_json::from_value(row.clone())?;
        net.nodes.insert(k, place.node);
        ways.insert(k, place.to.into_iter().map(|(to, attrs)| Edge { from: k, to, attrs }).collect());
    }
    net.edges = ways.into_values().flatten().filter(|e| net.nodes.get(e.to).is_some()).collect();
    Ok(())
}

/// Set the rows of a table a patch has, and drop those it says are no more.
pub(super) fn set_table<E: serde::de::DeserializeOwned>(table: &mut Table<E>, patch: &Patch) -> Result<()> {
    for (k, row) in &patch.rows {
        match row {
            Some(row) => drop(table.rows.insert(*k, serde_json::from_value(row.clone())?)),
            None => drop(table.rows.remove(k)),
        }
    }
    Ok(())
}
