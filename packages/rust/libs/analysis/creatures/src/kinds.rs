//! The kinds of animal a world has: Earth's, which are files in this crate, and those added to them.

use geoforge_core::Error;
use geoforge_products::creatures::{Kind, Span};
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::BTreeMap;

const FILES: [(&str, &str); 8] = [
    ("hunters", include_str!("kinds/hunters.toml")),
    ("grazers", include_str!("kinds/grazers.toml")),
    ("small", include_str!("kinds/small.toml")),
    ("apes", include_str!("kinds/apes.toml")),
    ("birds", include_str!("kinds/birds.toml")),
    ("reptiles", include_str!("kinds/reptiles.toml")),
    ("fish", include_str!("kinds/fish.toml")),
    ("sea", include_str!("kinds/sea.toml")),
];

/// What a file of kinds says of each: every line of a new kind, or of one there is only what changes.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct KindFile {
    #[serde(default)]
    pub kind: Vec<toml::Table>,
    /// Kinds this world does without.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub without: Vec<String>,
}

impl KindFile {
    /// # Errors
    /// If it is not a file of kinds; the text names `called`.
    pub fn read(called: &str, text: &str) -> Result<Self, Error> {
        toml::from_str(text).map_err(|e| Error::Invalid(format!("{called}: {e}")))
    }

    /// Those of `files` (what each is called, and its text) that say anything.
    ///
    /// # Errors
    /// As [`KindFile::read`].
    pub fn read_all(files: &[(String, String)]) -> Result<Vec<Self>, Error> {
        let read: Vec<Self> = files.iter().map(|(called, text)| Self::read(called, text)).collect::<Result<_, _>>()?;
        Ok(read.into_iter().filter(|f| *f != Self::default()).collect())
    }
}

/// Earth's kinds, and `added` over them, file by file: a kind with an id there is already changes
/// it, `like = "wolf"` starts a new one as the wolf is, and `without` takes some away.
///
/// # Errors
/// If a kind lacks a line or has one that makes no sense; the text says which.
pub fn all(added: &[KindFile]) -> Result<Vec<Kind>, Error> {
    let mut rows: BTreeMap<String, toml::Table> = BTreeMap::new();
    let mut order: Vec<String> = Vec::new();
    let own = FILES.iter().map(|(name, text)| KindFile::read(name, text)).collect::<Result<Vec<_>, _>>()?;
    for file in own.iter().chain(added) {
        for said in &file.kind {
            let id = said.get("id").and_then(|v| v.as_str()).ok_or_else(|| Error::Invalid("a kind of animal has no id".into()))?;
            let mut row = match said.get("like").map(|v| v.as_str().unwrap_or_default()) {
                Some(like) => rows.get(like).cloned().ok_or_else(|| Error::Invalid(format!("{id} is like {like}, and there is no such kind")))?,
                None => rows.get(id).cloned().unwrap_or_default(),
            };
            row.extend(said.iter().filter(|(k, _)| *k != "like").map(|(k, v)| (k.clone(), v.clone())));
            if rows.insert(id.to_string(), row).is_none() {
                order.push(id.to_string());
            }
        }
        for id in &file.without {
            rows.remove(id).ok_or_else(|| Error::Invalid(format!("there is no kind {id} to do without")))?;
            order.retain(|o| o != id);
        }
    }
    order.into_iter().map(|id| sound(&id, rows.remove(&id).unwrap_or_default())).collect()
}

const LINES: [&str; 16] =
    ["id", "name", "plural", "group", "niche", "moves", "weight_kg", "lives", "coldest_month_c", "people_per_km2", "roams", "winters", "crosses_km", "barren_km", "spreads_km", "about"];

fn sound(id: &str, mut row: toml::Table) -> Result<Kind, Error> {
    let wrong = |what: String| Error::Invalid(format!("the animal {id}: {what}"));
    if let Some(line) = row.keys().find(|k| !LINES.contains(&k.as_str())) {
        return Err(wrong(format!("there is no line called {line}")));
    }
    row.remove("about");
    let kind: Kind = row.try_into().map_err(|e: toml::de::Error| wrong(e.message().to_string()))?;
    if kind.id.is_empty() || !kind.id.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'-') {
        return Err(wrong("an id is small letters, digits and dashes".into()));
    }
    let Span { from: low, to: high } = kind.coldest_month_c;
    if low.partial_cmp(&high) != Some(Ordering::Less) {
        return Err(wrong("coldest_month_c goes from the coldest to the warmest".into()));
    }
    let lengths = [Some(kind.roams.km), kind.roams.journey_km, kind.crosses_km, kind.barren_km, kind.spreads_km];
    if kind.lives.is_empty() || kind.weight_kg.partial_cmp(&0.0) != Some(Ordering::Greater) || kind.people_per_km2 < 0.0 || lengths.into_iter().flatten().any(|km| km < 0.0 || km.is_nan()) {
        return Err(wrong("it needs somewhere to live, a weight, and no number below nothing".into()));
    }
    Ok(kind)
}
