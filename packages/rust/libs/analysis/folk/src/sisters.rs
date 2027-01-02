//! Peoples that a border has long cut in two.
//!
//! States have no age, so an old border is told by what it is: one between two kingdoms or
//! empires that stands on a great river or among heights, where borders last.

use geoforge_core::Error;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::{Seed, unit};
use geoforge_names::{Naming, Style};
use geoforge_products::Products;
use geoforge_products::surface::Culture;
use std::collections::{BTreeMap, BTreeSet};

/// Each half has this much of a people at the least.
const HALF: f64 = 0.2;
/// This much of the border between them lasts.
const LASTING: f64 = 0.5;
/// A river of so many m³/s keeps a border where it is, and heights that rise so many m do.
const GREAT_RIVER_M3_S: f64 = 300.0;
const HEIGHTS_M: f32 = 600.0;

/// A culture parted from another by a border.
#[derive(Debug, Clone, PartialEq)]
pub struct Sister {
    pub key: Key,
    /// The culture it was one with, and the state whose land it holds of that one's.
    pub of: Key,
    pub state: Key,
    pub row: Culture,
}

/// The lesser halves of the cultures that an old border cuts in two, each as a culture of its own.
///
/// # Errors
/// If `p` lacks cultures, rivers or relief, or a culture's namer is none.
pub fn all(p: &Products, grid: &dyn Grid, people: &[f32]) -> Result<Vec<Sister>, Error> {
    let missing = Error::MissingInput;
    let cultures = p.cultures().ok_or(missing(ProductId::Cultures))?;
    let Some(states) = p.states() else { return Ok(Vec::new()) };
    let (culture, state) = (&cultures.owner.values, &states.owner.values);
    let mut lasts: Vec<bool> = p.relief().ok_or(missing(ProductId::Relief))?.values.iter().map(|&m| m >= HEIGHTS_M).collect();
    for n in p.rivers().ok_or(missing(ProductId::Rivers))?.nodes.rows.values().filter(|n| n.discharge_m3_s >= GREAT_RIVER_M3_S) {
        lasts[n.cell as usize] = true;
    }
    let old = |s: u32| states.table.get(Key(s.into())).is_some_and(|s| matches!(s.rule.as_str(), "kingdom" | "empire"));
    // How many of each culture live in each state, and where most of them do.
    let mut held: BTreeMap<(u32, u32), (f64, Cell)> = BTreeMap::new();
    let mut whole: BTreeMap<u32, f64> = BTreeMap::new();
    // The sides of cells on the border between two states within a culture, and those that last.
    let mut borders: BTreeMap<(u32, u32, u32), (usize, usize)> = BTreeMap::new();
    for a in grid.cells().filter(|&a| culture[a as usize] != 0) {
        let (i, n) = (a as usize, f64::from(people[a as usize]));
        *whole.entry(culture[i]).or_default() += n;
        let (all, most) = held.entry((culture[i], state[i])).or_insert((0.0, a));
        *all += n;
        if people[*most as usize] < people[i] {
            *most = a;
        }
        for j in grid.neighbors(a).iter().map(|b| b as usize).filter(|&j| culture[j] == culture[i] && state[i] < state[j]) {
            let (sides, lasting) = borders.entry((culture[i], state[i], state[j])).or_default();
            *sides += 1;
            *lasting += usize::from(lasts[i] || lasts[j]);
        }
    }
    let mut used: BTreeSet<Key> = cultures.table.rows.keys().copied().collect();
    let mut out = Vec::new();
    for (&c, all) in &whole {
        let mut halves: Vec<(u32, f64, Cell)> = held.range((c, 1)..=(c, u32::MAX)).filter(|(k, v)| old(k.1) && v.0 >= HALF * all).map(|(k, v)| (k.1, v.0, v.1)).collect();
        halves.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        let Some((first, rest)) = halves.split_first() else { continue };
        for &(s, _, seat) in rest {
            let (sides, lasting) = borders.get(&(c, s.min(first.0), s.max(first.0))).copied().unwrap_or_default();
            if sides == 0 || (lasting as f64) < LASTING * sides as f64 {
                continue;
            }
            let of = Key(c.into());
            let Some(one) = cultures.table.get(of) else { continue };
            // Cultures go by the cell they began at.
            let Some(key) = (u64::from(seat) + 1..).map(Key).find(|k| used.insert(*k)) else { continue };
            out.push(Sister { key, of, state: Key(s.into()), row: parted(one, of, grid, seat)? });
        }
    }
    Ok(out)
}

/// The half of `one` about `seat`: kin, with a tongue, a name and a shade of its own.
fn parted(one: &Culture, of: Key, grid: &dyn Grid, seat: Cell) -> Result<Culture, Error> {
    let own = Seed(of.0).child(one.name.as_bytes()).child_u64(b"sister", seat.into());
    let tongue = Style::of(&one.namer, own.0).map_err(|e| Error::Invalid(format!("the namer of {}: {e}", one.name)))?.daughter(own.0);
    let shade = |k: u64| 0.72 + 0.56 * unit(own.child_u64(b"shade", k));
    let mut color = one.color;
    color.iter_mut().zip(0..).for_each(|(c, k)| *c = (f64::from(*c) * shade(k)).round().min(255.0) as u8);
    Ok(Culture { name: tongue.name(Naming::People, own.0), color, mother: Some(of), hearth: grid.center(seat), namer: tongue.to_string(), ..one.clone() })
}
