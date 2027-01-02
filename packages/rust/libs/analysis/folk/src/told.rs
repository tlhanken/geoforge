//! Who lives at a place, in words.

use crate::{Folk, Part};
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_products::Products;

/// Fewer than this share of a place's people are not told of.
const FEW: f64 = 0.01;

/// Those who live at `c` beside its own culture and faith, whom they descend from, the people its own were once one with, and
/// what country most of its own live in: what each line is of, and what it says.
#[must_use]
pub fn told(folk: &Folk, p: &Products, c: Cell) -> Vec<(&'static str, String)> {
    let sister = folk.sisters().iter().find(|s| folk.culture_of(c) == Some(s.key));
    let parted = sister.and_then(|s| Some(format!("{}, who were one with the {}", s.row.name, folk.culture(s.of)?.name)));
    let people = shares(&folk.cultures_at(c), |k| Some(&folk.culture(k)?.name));
    let faiths = shares(&folk.faiths_at(c), |k| Some(&p.faiths()?.table.get(k)?.name));
    let ancestry: Vec<String> = folk.ancestry_at(c).iter().filter(|d| d.share >= FEW).map(|d| format!("{} {:.0}%", d.family, 100.0 * d.share)).collect();
    let ancestry = (ancestry.len() > 1).then(|| ancestry.join(", "));
    let country = folk.culture_of(c).and_then(|k| Some(format!("{}, mostly in {}", folk.culture(k)?.name, folk.country(p, k)?.to_lowercase())));
    [("Its people live", country), ("Parted by a border", parted), ("Who lives there", people), ("Whom they descend from", ancestry), ("What they believe", faiths)]
        .into_iter()
        .filter_map(|(of, said)| Some((of, said?)))
        .collect()
}

fn shares<'a>(parts: &[Part], called: impl Fn(Key) -> Option<&'a String>) -> Option<String> {
    let some: Vec<String> = parts.iter().filter(|x| x.share >= FEW).filter_map(|x| Some(format!("{} {:.0}%", called(x.of)?, 100.0 * x.share))).collect();
    (some.len() > 1).then(|| some.join(", "))
}
