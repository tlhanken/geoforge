//! Kinds of people beside humans: none come with Geoforge, and a universe's own files add them.
//!
//! A kind has land of its own, which it lives on better than elsewhere, and begins there. In all
//! else its peoples spread, part into cultures and give way as others do.

use geoforge_analysis::ground::Ground;
use geoforge_core::Error;
use geoforge_products::creatures::Span;
use geoforge_products::surface::Living;
use serde::{Deserialize, Serialize};

/// How many of a kind other land than its own feeds, as a share of the humans it would.
const ABROAD: f64 = 0.25;

/// A kind of people.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Kind {
    /// Small letters, digits and dashes, never changed: `dwarf`.
    pub id: String,
    /// How many homelands of it a world gets.
    pub homelands: u32,
    /// The naming styles its peoples' names are drawn from, by name or as text.
    pub namers: Vec<String>,
    #[serde(default)]
    pub living: Living,
    /// Its peoples' way of life, by name; told from their land if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<String>,
    /// What its peoples can do today, 1 to 6; as others of their age if left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub technology: Option<f64>,
    /// The biomes of its own land; any if left out.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub lives: Vec<String>,
    /// How high its own land lies, m, and how rough it is: the relief within 20 km, m.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub height_m: Option<Span>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relief_m: Option<Span>,
    /// People a square kilometre its own land feeds, whatever the soil and the harvest.
    #[serde(default)]
    pub feeds: f64,
}

/// What a file of kinds of people says.
#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
struct KindFile {
    #[serde(default)]
    people: Vec<Kind>,
}

/// The kinds that `files` (what each is called, and its text) tell of; of two with one id the later stands.
///
/// # Errors
/// If a file is not one of kinds, or a kind makes no sense; the text says which.
pub fn read(files: &[(String, String)]) -> Result<Vec<Kind>, Error> {
    let mut all: Vec<Kind> = Vec::new();
    for (called, text) in files {
        let wrong = |what: &dyn std::fmt::Display| Error::Invalid(format!("{called}: {what}"));
        for kind in toml::from_str::<KindFile>(text).map_err(|e| wrong(&e))?.people {
            kind.check().map_err(|e| wrong(&e))?;
            all.retain(|k| k.id != kind.id);
            all.push(kind);
        }
    }
    Ok(all)
}

impl Kind {
    fn check(&self) -> Result<(), Error> {
        let wrong = |what: &str| Err(Error::Invalid(format!("the people {:?}: {what}", self.id)));
        if self.id.is_empty() || !self.id.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'-') {
            return wrong("an id is small letters, digits and dashes");
        }
        if self.namers.is_empty() {
            return wrong("it needs a naming style in namers");
        }
        if [self.height_m, self.relief_m].into_iter().flatten().any(|s| s.from.partial_cmp(&s.to) != Some(std::cmp::Ordering::Less)) {
            return wrong("height_m and relief_m go from the least to the most");
        }
        if !(0.0..1e4).contains(&self.feeds) {
            return wrong("feeds is people per km², and not below nothing");
        }
        Ok(())
    }

    /// Its own land in a world whose biomes are `known`.
    ///
    /// # Errors
    /// If it lives in a biome the world does not know.
    pub fn land<'s>(&self, g: &Ground<'_>, known: impl Iterator<Item = &'s str>) -> Result<Own, Error> {
        let known: Vec<&str> = known.collect();
        if let Some(b) = self.lives.iter().find(|b| !known.contains(&b.as_str())) {
            return Err(Error::Invalid(format!("the people {:?} live in {b:?}, and there is no such biome; there are {}", self.id, known.join(", "))));
        }
        let within = |s: Option<Span>, v: f64| s.is_none_or(|s| (s.from..=s.to).contains(&v));
        let own =
            |c: usize| !g.sea[c] && (self.lives.is_empty() || self.lives.iter().any(|b| b == g.biome[c])) && within(self.height_m, g.elevation[c]) && within(self.relief_m, f64::from(g.relief[c]));
        Ok(Own { here: (0..g.len()).map(own).collect(), feeds: self.feeds })
    }
}

/// The land that is a kind's own.
pub struct Own {
    pub here: Vec<bool>,
    feeds: f64,
}

impl Own {
    /// The people a square kilometre at `c` feeds of this kind, where it feeds `humans` of them.
    #[must_use]
    pub fn keeps(&self, c: usize, humans: f64) -> f64 {
        if self.here[c] { humans.max(self.feeds) } else { ABROAD * humans }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-KINDS-003"))]
    fn files_tell_of_kinds() {
        let file = |name: &str, text: &str| (name.to_string(), text.to_string());
        let dwarf = "[[people]]\nid = \"dwarf\"\nhomelands = 2\nnamers = [\"delver\"]\n";
        let all = read(&[file("a", dwarf), file("b", &format!("{dwarf}feeds = 4\nliving = \"herding\"")), file("c", "# nothing")]).unwrap();
        assert!(all.len() == 1 && all[0].feeds == 4.0 && all[0].living == Living::Herding, "the later file stands: {all:?}");
        let fault = |text: &str| read(&[file("own.toml", text)]).unwrap_err().to_string();
        for (text, says) in [
            (dwarf.replace("dwarf", "Dwarf"), "small letters"),
            (dwarf.replace("\"delver\"", ""), "naming style"),
            (format!("{dwarf}relief_m = {{ from = 9, to = 2 }}"), "from the least"),
            (format!("{dwarf}feeds = -1"), "feeds"),
            (format!("{dwarf}beard = true"), "beard"),
        ] {
            let told = fault(&text);
            assert!(told.contains("own.toml") && told.contains(says), "{told}");
        }
    }
}
