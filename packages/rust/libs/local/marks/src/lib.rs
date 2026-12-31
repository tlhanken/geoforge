//! What a hand changes on a world's local maps, kept over what is worked out: places and castles
//! added, changed and taken away, what the ground is put to, and ways. Each is kept by where on
//! the globe it lies, so every map that shows the ground tells the same of it.

mod hand;

pub use hand::{Hand, Laid};

use geoforge_core::seed::Seed;
use serde::{Deserialize, Serialize};

/// The kinds a place and a site set by hand may be; greater places are the world's own.
pub const PLACES: [&str; 4] = ["market town", "village", "hamlet", "camp"];
pub const SITES: [&str; 3] = ["castle", "abbey", "ruined castle"];
/// The most people of such a place, marks of a kind, points of a line, and letters of a name.
pub const MOST_PEOPLE: f64 = 5000.0;
const MOST: usize = 5000;
const MOST_POINTS: usize = 2000;
const LETTERS: usize = 80;
/// How wide a brush may be to either side, km.
const WIDTHS: std::ops::RangeInclusive<f64> = 0.1..=10.0;

/// A point, degrees north and east.
pub type At = [f64; 2];

/// A place or a site, changed or new.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Mark {
    /// What the map calls it ([`id`]); empty for a new one, until it is kept.
    pub id: String,
    /// Where it stands, or stood.
    pub at: At,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub new: bool,
    /// Taken off the map.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub gone: bool,
    /// What is said of it; the rest stays as worked out.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
    /// Of a place.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub people: Option<f64>,
}

/// What ground is put to by hand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Ground {
    Fields,
    Meadow,
    Pasture,
    Woods,
    Houses,
    /// Left to what grows there.
    Wild,
    /// As the map works it out.
    Made,
}

/// Ground painted along a line, `km` to either side.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stroke {
    pub ground: Ground,
    pub km: f64,
    pub line: Vec<At>,
}

/// A way set down, or ground ways keep off.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Lay {
    Road,
    Lane,
    /// Ways go round it where they can.
    Keep,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Way {
    pub lay: Lay,
    /// How far to either side ways keep off.
    pub km: f64,
    pub line: Vec<At>,
}

/// All that is changed on a world's local maps, in the order it was.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Marks {
    pub places: Vec<Mark>,
    pub sites: Vec<Mark>,
    pub ground: Vec<Stroke>,
    pub ways: Vec<Way>,
    /// How many new ones there have been.
    pub made: u64,
}

/// What a map calls the place or site drawn from `seed`.
#[must_use]
pub fn id(seed: Seed) -> String {
    format!("{:016x}", seed.0)
}

impl Mark {
    /// The seed of what it marks.
    #[must_use]
    pub fn seed(&self) -> Seed {
        Seed(u64::from_str_radix(&self.id, 16).unwrap_or(0))
    }

    fn check(&self, kinds: &[&str]) -> Result<(), String> {
        on_the_globe(&[self.at])?;
        if self.name.as_ref().is_some_and(|n| n.trim().is_empty() || n.chars().count() > LETTERS || n.chars().any(char::is_control)) {
            return Err(format!("a name has 1 to {LETTERS} letters"));
        }
        if self.kind.as_ref().is_some_and(|k| !kinds.contains(&k.as_str())) {
            return Err(format!("it may be a {}", kinds.join(", ")));
        }
        if self.people.is_some_and(|p| !(1.0..=MOST_PEOPLE).contains(&p)) {
            return Err(format!("such a place has 1 to {MOST_PEOPLE} people: a greater one belongs on the world's map"));
        }
        if !self.id.is_empty() && u64::from_str_radix(&self.id, 16).is_err() {
            return Err(format!("nothing is called {}", self.id));
        }
        Ok(())
    }
}

fn on_the_globe(line: &[At]) -> Result<(), String> {
    let on = |p: &At| (-90.0..=90.0).contains(&p[0]) && (-360.0..=360.0).contains(&p[1]);
    if !line.is_empty() && line.len() <= MOST_POINTS && line.iter().all(on) { Ok(()) } else { Err(format!("a line has 1 to {MOST_POINTS} points on the globe")) }
}

fn sound(line: &[At], km: f64) -> Result<(), String> {
    on_the_globe(line)?;
    if WIDTHS.contains(&km) { Ok(()) } else { Err(format!("a brush is {} to {} km wide to either side", WIDTHS.start(), WIDTHS.end())) }
}

impl Marks {
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.places.is_empty() && self.sites.is_empty() && self.ground.is_empty() && self.ways.is_empty()
    }

    /// Add what `more` changes: what it says of a place marked already takes over what was said.
    ///
    /// # Errors
    /// If something in it cannot be; nothing is then added.
    pub fn add(&mut self, more: Marks) -> Result<(), String> {
        more.places.iter().try_for_each(|m| m.check(&PLACES))?;
        more.sites.iter().try_for_each(|m| m.check(&SITES))?;
        more.ground.iter().try_for_each(|s| sound(&s.line, s.km))?;
        more.ways.iter().try_for_each(|w| sound(&w.line, w.km))?;
        let full = |a: usize, b: usize| a + b > MOST;
        if full(self.places.len(), more.places.len()) || full(self.sites.len(), more.sites.len()) || full(self.ground.len(), more.ground.len()) || full(self.ways.len(), more.ways.len()) {
            return Err(format!("a world keeps {MOST} changes of a kind"));
        }
        more.places.into_iter().for_each(|m| lay(&mut self.places, &mut self.made, m));
        more.sites.into_iter().for_each(|m| lay(&mut self.sites, &mut self.made, m));
        self.ground.extend(more.ground);
        self.ways.extend(more.ways);
        Ok(())
    }

    /// Take back every change that lies, or begins, where `there` holds.
    pub fn take_back(&mut self, there: impl Fn(At) -> bool) {
        self.places.retain(|m| !there(m.at));
        self.sites.retain(|m| !there(m.at));
        self.ground.retain(|s| !there(s.line[0]));
        self.ways.retain(|w| !there(w.line[0]));
    }
}

/// Lay `m` over what is marked already.
fn lay(all: &mut Vec<Mark>, made: &mut u64, mut m: Mark) {
    if m.id.is_empty() {
        *made += 1;
        all.push(Mark { id: id(Seed(*made).child(b"set by hand")), new: true, ..m });
        return;
    }
    m.new = false;
    let Some(k) = all.iter().position(|o| o.id == m.id) else { return all.push(m) };
    if m.gone && all[k].new {
        // It was never there but by hand.
        all.remove(k);
        return;
    }
    let old = &mut all[k];
    old.gone = m.gone;
    old.name = m.name.or(old.name.take());
    old.kind = m.kind.or(old.kind.take());
    old.people = m.people.or(old.people);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn named(id: &str, name: &str) -> Mark {
        Mark { id: id.into(), at: [1.0, 2.0], name: Some(name.into()), ..Mark::default() }
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MARKS-KEPT-001"))]
    fn what_is_said_later_takes_over() {
        let mut all = Marks::default();
        all.add(Marks { places: vec![named("ab", "Old"), Mark { people: Some(90.0), ..named("", "New") }], ..Marks::default() }).unwrap();
        all.add(Marks { places: vec![Mark { people: Some(50.0), name: None, ..named("ab", "") }], ..Marks::default() }).unwrap();
        assert_eq!((all.places[0].name.as_deref(), all.places[0].people, all.places[0].new), (Some("Old"), Some(50.0), false));
        let new = all.places[1].clone();
        assert!(new.new && !new.id.is_empty() && new.id == id(new.seed()));
        all.add(Marks { places: vec![Mark { gone: true, ..named(&new.id, "New") }, Mark { gone: true, ..named("ab", "Old") }], ..Marks::default() }).unwrap();
        assert!(all.places.len() == 1 && all.places[0].gone, "a new one goes without a trace: {:?}", all.places);
        all.take_back(|p| p[0] > 5.0);
        assert_eq!(all.places.len(), 1);
        all.take_back(|p| p[0] < 5.0);
        assert!(all.is_empty());
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MARKS-KEPT-002"))]
    fn what_cannot_be_is_refused_whole() {
        let mut all = Marks::default();
        let mark = |m: Mark| Marks { places: vec![named("", "Sound"), m], ..Marks::default() };
        let stroke = |km: f64, line: Vec<At>| Marks { ground: vec![Stroke { ground: Ground::Woods, km, line }], ..Marks::default() };
        let wrong = [
            mark(named("", " ")),
            mark(named("not hex", "A")),
            mark(Mark { at: [91.0, 0.0], ..named("", "A") }),
            mark(Mark { people: Some(1e6), ..named("", "A") }),
            mark(Mark { kind: Some("castle".into()), ..named("", "A") }),
            stroke(50.0, vec![[0.0, 0.0]]),
            stroke(1.0, vec![]),
            stroke(1.0, vec![[f64::NAN, 0.0]]),
        ];
        for w in wrong {
            assert!(all.add(w.clone()).is_err(), "{w:?}");
        }
        assert!(all.is_empty());
    }
}
