//! Maps of regions and of kinds: whose each cell is.

use crate::{FIRST_KEY, Ground, Said, told};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_products::surface::{Category, CrustType};
use geoforge_products::{ProductData, with_partition};
use serde::Serialize;

/// A kind a map of kinds has: its key, its name and its colour on the maps.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Kind {
    pub kind: u32,
    pub name: String,
    pub colour: [u8; 3],
}

/// The kinds `data` has, if it is a map of kinds.
#[must_use]
pub fn kinds(data: &ProductData) -> Vec<Kind> {
    let kind = |k: Key, name: &str, colour| Kind { kind: k.0 as u32, name: name.into(), colour };
    match data {
        ProductData::CrustType(_) => CrustType::ALL.iter().map(|c| kind(Key(u64::from(c.to_u8())), c.name(), c.color())).collect(),
        ProductData::Lithology(p) => p.table.iter().map(|(k, r)| kind(k, &r.name, r.color)).collect(),
        ProductData::Biome(p) => p.table.iter().map(|(k, b)| kind(k, &b.name, b.color)).collect(),
        _ => Vec::new(),
    }
}

/// Make `cells` of a map of kinds of kind `to`, if it has one.
pub fn set_kind(data: &mut ProductData, cells: &[usize], to: u32) {
    if let ProductData::CrustType(f) = data {
        if let Some(kind) = u8::try_from(to).ok().and_then(CrustType::from_u8) {
            cells.iter().for_each(|&c| f.values[c] = kind);
        }
        return;
    }
    if data.id().is_catalog() {
        with_partition!(data, p => if p.table.get(Key(u64::from(to))).is_some() {
            cells.iter().for_each(|&c| p.owner.values[c] = to);
        }, else ());
    }
}

/// Give `cells` to region `key` of a map of regions, or to the one at `from`: to none, where
/// there is none. A region of a new key is made as its layer would make it, but for what is
/// `said` of it. States, faiths and lakes take land alone.
pub fn region(ground: Ground<'_>, data: &mut ProductData, cells: &[usize], key: Option<u32>, from: (f64, f64), said: &Said) {
    let map = data.id();
    let begins = ground.cell(from) as usize;
    let dry = matches!(map, ProductId::States | ProductId::Faiths | ProductId::Lakes);
    let taken: Vec<u32> = cells.iter().filter(|&&c| !dry || ground.land[c]).map(|&c| c as u32).collect();
    with_partition!(data, p => {
        let key = key.unwrap_or(p.owner.values[begins]);
        if key != 0 && !p.table.rows.contains_key(&Key(u64::from(key))) {
            let made = (ground.fill)(map, Key(u64::from(key)), &taken).and_then(|row| serde_json::from_value(row).ok());
            let Some(row) = made.filter(|_| !taken.is_empty()) else { return };
            p.table.insert(Key(u64::from(key)), told(&row, said));
        }
        taken.iter().for_each(|&c| p.owner.values[c as usize] = key);
    }, else ());
}

/// The key the next region painted on `data` takes; none, if its layer makes none by hand.
#[must_use]
pub fn next(data: &ProductData) -> Option<u32> {
    if data.id() == ProductId::Watersheds {
        return None;
    }
    with_partition!(data, p => p.table.rows.keys().next_back().map(|k| (k.0 as u32 + 1).max(FIRST_KEY)).or(Some(FIRST_KEY)), else None)
}

pub(crate) fn change(ground: Ground<'_>, data: &mut ProductData, at: (f64, f64), said: &Said) {
    let cell = ground.cell(at);
    with_partition!(data, p => if let Some(row) = p.owner_of(cell).and_then(|k| p.table.rows.get_mut(&k)) {
        *row = told(row, said);
    }, else ());
}

pub(crate) fn read(ground: Ground<'_>, data: &ProductData, at: (f64, f64)) -> Option<Said> {
    let map = data.id();
    with_partition!(data, p => Some(crate::said(map, p.row_at(ground.cell(at))?)), else None)
}
