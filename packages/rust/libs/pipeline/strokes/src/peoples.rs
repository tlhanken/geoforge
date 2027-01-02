//! Peoples: whose the land is, and what they are like.

use crate::{Canvas, FIRST_KEY};
use geoforge_core::UnitVec3;
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_names::{Naming, Style};
use geoforge_products::ProductData;
use geoforge_products::surface::{Culture, Living};
use serde::{Deserialize, Serialize};

/// The most letters of a name.
pub const LONGEST_NAME: usize = 60;

/// The way of life a people's land tells.
pub const OF_ITS_LAND: &str = "As its land makes it";

/// What a people is like, as far as it is said.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Folk {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// How its names sound: a naming style, by name or as text.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub namer: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub living: Option<Living>,
    /// Its way of life, by name; with [`OF_ITS_LAND`] its land tells it again.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<String>,
    /// What it can do, from 1 to 6.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub technology: Option<f64>,
}

impl Folk {
    pub(crate) fn check(&self) -> Result<(), String> {
        named(self.name.as_deref())?;
        named(self.way.as_deref())?;
        if self.technology.is_some_and(|t| !(1.0..=6.0).contains(&t)) {
            return Err("what a people can do lies between 1 and 6".into());
        }
        self.namer.as_deref().map_or(Ok(()), |n| Style::of(n, 0).map(drop))
    }
}

/// Whether a name can be given.
pub(crate) fn named(name: Option<&str>) -> Result<(), String> {
    let sound = |n: &str| !n.trim().is_empty() && n.chars().count() <= LONGEST_NAME && !n.chars().any(char::is_control);
    if name.is_none_or(sound) { Ok(()) } else { Err(format!("a name has from 1 to {LONGEST_NAME} letters")) }
}

impl Canvas<'_> {
    /// Give the land under a stroke to culture `key`, or to the one at `from`; a new one is made
    /// as `folk` says, as able as the people there were.
    pub(crate) fn culture(&mut self, under: &[usize], key: Option<u32>, from: (f64, f64), folk: &Folk) {
        let Some(ProductData::Cultures(mut p)) = self.painted.remove(ProductId::Cultures) else { return };
        let hearth = UnitVec3::from_lat_lon(from.0, from.1);
        let there = p.owner.values[self.grid.locate(hearth) as usize];
        let key = key.unwrap_or(there);
        if key != 0 {
            let able = p.table.rows.get(&Key(u64::from(there))).map(|r| r.technology);
            p.table.rows.entry(Key(u64::from(key))).or_insert_with(|| {
                let seed = self.seed.for_product(ProductId::Cultures, Key(u64::from(key)));
                let mut row = geoforge_people::cultures::painted(hearth, seed);
                row.technology = able.unwrap_or(row.technology);
                make(&mut row, folk, seed.0);
                row.family.clone_from(&row.name);
                row
            });
            under.iter().filter(|&&c| self.land[c]).for_each(|&c| p.owner.values[c] = key);
        }
        self.painted.insert(ProductData::Cultures(p));
    }

    /// Make the culture at `at`, or with `family` all of its family, as `folk` says.
    pub(crate) fn people(&mut self, at: (f64, f64), folk: &Folk, family: bool) {
        let Some(ProductData::Cultures(mut p)) = self.painted.remove(ProductId::Cultures) else { return };
        let key = Key(u64::from(p.owner.values[self.grid.locate(UnitVec3::from_lat_lon(at.0, at.1)) as usize]));
        if let Some(was) = p.table.rows.get(&key).cloned() {
            let seed = |k: &Key| self.seed.for_product(ProductId::Cultures, *k).child(b"changed").0;
            for (k, row) in &mut p.table.rows {
                if *k == key {
                    make(row, folk, seed(k));
                } else if family && row.family == was.family {
                    // Its kin speak much alike, and each keeps a name of its own.
                    let namer = folk.namer.as_deref().and_then(|n| Style::of(n, seed(&key)).ok()).map(|s| s.daughter(seed(k)).to_string());
                    make(row, &Folk { name: None, namer, ..folk.clone() }, seed(k));
                }
            }
            // A family is called as its first culture is.
            if was.name == was.family {
                let now = p.table.rows[&key].name.clone();
                p.table.rows.values_mut().filter(|r| r.family == was.family).for_each(|r| r.family.clone_from(&now));
            }
        }
        self.painted.insert(ProductData::Cultures(p));
    }
}

/// The key the next culture painted takes.
pub(crate) fn next(cultures: &ProductData) -> u32 {
    let ProductData::Cultures(p) = cultures else { return FIRST_KEY };
    p.table.rows.keys().next_back().map_or(FIRST_KEY, |k| (k.0 as u32 + 1).max(FIRST_KEY))
}

/// Make `row` as `folk` says; one that names things another way gets a new name of its own.
fn make(row: &mut Culture, folk: &Folk, seed: u64) {
    if let Some(style) = folk.namer.as_deref().and_then(|n| Style::of(n, seed).ok()) {
        row.name = style.name(Naming::People, seed);
        row.namer = style.to_string();
    }
    if let Some(name) = &folk.name {
        row.name = name.trim().into();
    }
    if let Some(way) = &folk.way {
        row.way = Some(way.trim().to_string()).filter(|w| w != OF_ITS_LAND);
    }
    row.living = folk.living.unwrap_or(row.living);
    row.technology = folk.technology.unwrap_or(row.technology);
}
