//! Styles: what a people's names are made of, told in a few lines anyone can write.
//!
//! ```text
//! name norse
//! starts h*2 b br sk*2 -*2; joins r*2 rn nd; vowels a*4 o ei; ends r*3 n -; syllables 1*2 2*3
//! harbour -vik*4 -havn; mine -berg; town -by*3 -stad
//! shifts au>o k>g
//! ```
//!
//! A word starts with one of `starts`, a vowel follows, then for each further syllable one of
//! `joins` and a vowel, and one of `ends` closes it. `-` alone is no sound, and `*3` makes one
//! three times as common. `harbour`, `river`, `mine`, `town` and `people` are said of those: `-vik`
//! ends a name, `wai-` begins it, and `_` is a space (`wadi_-`). `shifts` are what sounds may turn
//! into among a people's daughters, and `spelling` how some letters are written together.

use crate::themes::{NOBODYS, THEMES};
use crate::{child, child_u64, unit};
use std::collections::BTreeMap;
use std::fmt::{self, Display, Write};
use std::str::FromStr;

/// The share of places called for what they are, and of peoples with an ending for peoples.
const CALLED_FOR: f64 = 0.55;
/// The share of the sounds that can shift that do so in a daughter.
const SHIFTED: f64 = 0.35;
/// Sounds written with more letters than one, which no shift takes apart.
const TOGETHER: [&str; 20] = ["tch", "sch", "ch", "sh", "th", "kh", "gh", "ph", "dh", "bh", "mh", "ng", "zh", "rh", "ts", "tl", "ll", "gb", "tz", "wh"];
/// The most letters of a style's text, and of one of its sounds.
const LONGEST_TEXT: usize = 4000;
const LONGEST_SOUND: usize = 16;

/// What stands for a style drawn afresh.
pub(crate) const INVENTED: &str = "invented";

/// What a name is for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Naming {
    /// Nothing in particular: a word.
    Word,
    People,
    Harbour,
    River,
    Mine,
    Town,
}

impl Naming {
    const CALLED: [(&'static str, Naming); 5] = [("harbour", Naming::Harbour), ("river", Naming::River), ("mine", Naming::Mine), ("town", Naming::Town), ("people", Naming::People)];
}

/// Sounds, or parts of names, each with how common it is.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Sounds(Vec<(String, f64)>);

impl Sounds {
    /// From each sound and how common it is.
    pub(crate) fn from_parts<S: Into<String>>(parts: impl IntoIterator<Item = (S, f64)>) -> Self {
        Self(parts.into_iter().map(|(s, w)| (s.into(), w)).collect())
    }

    /// One of them, for `u` from 0 to 1. Nothing if there are none.
    fn pick(&self, u: f64) -> &str {
        let mut left = u * self.0.iter().map(|s| s.1).sum::<f64>();
        for (sound, weight) in &self.0 {
            left -= weight;
            if left < 0.0 {
                return sound;
            }
        }
        self.0.last().map_or("", |s| &s.0)
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = &str> {
        self.0.iter().map(|s| s.0.as_str())
    }

    fn map(&self, f: impl Fn(&str) -> String) -> Self {
        Self(self.0.iter().map(|(s, w)| (f(s), *w)).collect())
    }
}

/// `k*4 h -`, where `-` alone is no sound.
impl FromStr for Sounds {
    type Err = String;

    fn from_str(text: &str) -> Result<Self, String> {
        text.split_whitespace()
            .map(|part| {
                let (sound, weight) = part.split_once('*').map_or(Ok((part, 1.0)), |(s, w)| w.parse::<f64>().map(|w| (s, w)).map_err(|_| format!("{part:?}: after * comes a number")))?;
                if !(weight > 0.0 && weight <= 1e6) {
                    return Err(format!("{part:?}: how common a sound is lies above 0"));
                }
                if sound.is_empty() || sound.chars().count() > LONGEST_SOUND || !sound.chars().all(|c| c.is_alphanumeric() || "'-_".contains(c)) {
                    return Err(format!("{part:?} is not a sound: up to {LONGEST_SOUND} letters, ' or -"));
                }
                Ok((if sound == "-" { String::new() } else { sound.to_lowercase() }, weight))
            })
            .collect::<Result<_, _>>()
            .map(Self)
    }
}

impl Display for Sounds {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (k, (sound, weight)) in self.0.iter().enumerate() {
            let (gap, sound) = (if k > 0 { " " } else { "" }, if sound.is_empty() { "-" } else { sound });
            write!(f, "{gap}{sound}")?;
            if (weight - 1.0).abs() > 1e-9 {
                write!(f, "*{weight}")?;
            }
        }
        Ok(())
    }
}

/// How one people's names sound.
#[derive(Debug, Clone, PartialEq)]
pub struct Style {
    pub name: String,
    pub starts: Sounds,
    pub vowels: Sounds,
    pub joins: Sounds,
    pub ends: Sounds,
    /// How many syllables a word has, 1 to 6.
    pub syllables: Sounds,
    /// What names for something begin or end with.
    pub called: BTreeMap<Naming, Sounds>,
    pub shifts: Vec<(String, String)>,
    pub spelling: Vec<(String, String)>,
}

impl Style {
    /// The names of the styles that come with the crate, the plain one first.
    pub fn names() -> impl Iterator<Item = &'static str> {
        THEMES.iter().filter_map(|t| t.split_whitespace().nth(1))
    }

    /// The names of those that sound like languages of Earth.
    pub fn earths() -> impl Iterator<Item = &'static str> {
        Self::names().take(THEMES.len() - NOBODYS).skip(1)
    }

    /// The style that comes with the crate under this name.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        let at = Self::names().position(|n| n == name)?;
        Self::read(THEMES[at]).ok()
    }

    /// The style `text` tells: the name of one that comes with the crate, `invented` for one
    /// drawn from `seed`, or a style's own text.
    ///
    /// # Errors
    /// Says what is wrong with it.
    pub fn of(text: &str, seed: u64) -> Result<Self, String> {
        let text = text.trim();
        if text == INVENTED {
            return Ok(Self::invented(seed));
        }
        if !text.contains(char::is_whitespace) && Self::named(text).is_none() {
            return Err(format!("no naming style is called {text:?}; there are {INVENTED}, {}", Self::names().collect::<Vec<_>>().join(", ")));
        }
        text.parse()
    }

    /// A style read from its text.
    fn read(text: &str) -> Result<Self, String> {
        if text.len() > LONGEST_TEXT {
            return Err(format!("a style is at most {LONGEST_TEXT} letters"));
        }
        let mut lines: BTreeMap<&str, &str> = BTreeMap::new();
        for line in text.split([';', '\n']).map(str::trim).filter(|l| !l.is_empty()) {
            let (key, rest) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            if lines.insert(key, rest.trim()).is_some() {
                return Err(format!("{key} is told twice"));
            }
        }
        let mut sounds = |key: &str| lines.remove(key).map_or(Ok(None), |v| v.parse::<Sounds>().map(Some).map_err(|e| format!("{key}: {e}")));
        let said = |key: &str, s: Option<Sounds>| s.filter(|s| !s.0.is_empty()).ok_or_else(|| format!("no {key}"));
        let (starts, vowels) = (said("starts", sounds("starts")?)?, said("vowels", sounds("vowels")?)?);
        let (joins, ends) = (sounds("joins")?.unwrap_or_else(|| starts.clone()), sounds("ends")?.unwrap_or_default());
        let syllables = sounds("syllables")?.unwrap_or_else(|| Sounds::from_parts([("2", 1.0), ("3", 1.0)]));
        if vowels.iter().any(str::is_empty) {
            return Err("vowels: - is no vowel".into());
        }
        if syllables.0.is_empty() || !syllables.iter().all(|s| s.parse::<u8>().is_ok_and(|n| (1..=6).contains(&n))) {
            return Err("syllables: from 1 to 6".into());
        }
        let mut called = BTreeMap::new();
        for (key, naming) in Naming::CALLED {
            if let Some(parts) = sounds(key)? {
                if let Some(bad) = parts.iter().find(|p| p.starts_with('-') == p.ends_with('-')) {
                    return Err(format!("{key}: {bad:?} neither begins a name (wai-) nor ends one (-vik)"));
                }
                called.insert(naming, parts);
            }
        }
        let mut turns = |key: &str, by: char| -> Result<Vec<(String, String)>, String> {
            let pairs = lines.remove(key).unwrap_or_default().split_whitespace().map(|p| p.split_once(by).filter(|(a, _)| !a.is_empty()).map(|(a, b)| (a.to_lowercase(), b.to_lowercase())));
            pairs.map(|p| p.ok_or_else(|| format!("{key}: one sound, {by} and another, as k{by}t"))).collect()
        };
        let (shifts, spelling) = (turns("shifts", '>')?, turns("spelling", '>')?);
        let name = lines.remove("name").unwrap_or("own").to_string();
        match lines.keys().next() {
            Some(key) => Err(format!("{key:?} is no part of a style")),
            None => Ok(Self { name, starts, vowels, joins, ends, syllables, called, shifts, spelling }),
        }
    }

    /// The style this one becomes among those who moved away: some of the sounds that can shift do.
    #[must_use]
    pub fn daughter(&self, seed: u64) -> Self {
        let now: Vec<(String, String)> = self.shifts.iter().filter(|(old, _)| unit(child(seed, old.as_bytes())) < SHIFTED).cloned().collect();
        let of = |s: &Sounds| s.map(|x| turned(x, &now, true));
        Self { starts: of(&self.starts), vowels: of(&self.vowels), joins: of(&self.joins), ends: of(&self.ends), called: self.called.iter().map(|(k, s)| (*k, of(s))).collect(), ..self.clone() }
    }

    /// A name in this style, for `seed`: a word, or often one that says what it is for.
    #[must_use]
    pub fn name(&self, naming: Naming, seed: u64) -> String {
        let mut n = 0;
        let mut u = || {
            n += 1;
            unit(child_u64(seed, b"word", n))
        };
        let part = self.called.get(&naming).filter(|_| u() < CALLED_FOR).map_or("", |s| s.pick(u()));
        let syllables = self.syllables.pick(u()).parse::<usize>().unwrap_or(2);
        let ending = part.strip_prefix('-');
        // What ends a name takes the place of a syllable.
        let syllables = if ending.is_some() { syllables.saturating_sub(1).max(1) } else { syllables };
        let mut word = format!("{}{}", self.starts.pick(u()), self.vowels.pick(u()));
        for _ in 1..syllables {
            let _ = write!(word, "{}{}", self.joins.pick(u()), self.vowels.pick(u()));
        }
        join(&mut word, self.ends.pick(u()));
        join(&mut word, ending.unwrap_or_default());
        let word = turned(&word, &self.spelling, false);
        let whole = part.strip_suffix('-').map_or(word.clone(), |before| format!("{before}{word}"));
        written(&whole)
    }
}

/// The text of a style, or the name of one that comes with the crate.
impl FromStr for Style {
    type Err = String;

    fn from_str(text: &str) -> Result<Self, String> {
        Self::named(text.trim()).map_or_else(|| Self::read(text), Ok)
    }
}

impl Display for Style {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "name {}; starts {}; vowels {}; joins {}; ends {}; syllables {}", self.name, self.starts, self.vowels, self.joins, self.ends, self.syllables)?;
        for (key, naming) in Naming::CALLED {
            if let Some(parts) = self.called.get(&naming) {
                write!(f, "; {key} {parts}")?;
            }
        }
        for (key, turns) in [("shifts", &self.shifts), ("spelling", &self.spelling)] {
            if !turns.is_empty() {
                write!(f, "; {key} {}", turns.iter().map(|(a, b)| format!("{a}>{b}")).collect::<Vec<_>>().join(" "))?;
            }
        }
        Ok(())
    }
}

fn vowel(c: char) -> bool {
    "aeiou".contains(c)
}

/// Put `end` after `word`: an ending that begins with a vowel takes the place of the word's last.
fn join(word: &mut String, end: &str) {
    if end.starts_with(vowel) {
        let kept = word.trim_end_matches(vowel).len();
        if kept > 0 {
            word.truncate(kept);
        }
    }
    word.push_str(end);
}

/// `text` with each `old` sound turned to its `new`, the longest that fits first; `whole` keeps
/// sounds of several letters whole.
fn turned(text: &str, turns: &[(String, String)], whole: bool) -> String {
    let (mut out, mut rest) = (String::new(), text);
    while let Some(first) = rest.chars().next() {
        let turn = turns.iter().filter(|(old, _)| rest.starts_with(old.as_str())).max_by_key(|(old, _)| old.len());
        let together = TOGETHER.iter().filter(|t| whole && rest.starts_with(**t)).map(|t| t.len()).max().unwrap_or(0);
        let step = match turn {
            Some((old, new)) if old.len() >= together => {
                out.push_str(new);
                old.len()
            }
            _ => {
                let step = together.max(first.len_utf8());
                out.push_str(&rest[..step]);
                step
            }
        };
        rest = &rest[step..];
    }
    out
}

/// A name as it is written: capitals after spaces and at the start, and no letter three times.
fn written(word: &str) -> String {
    let (mut out, mut start) = (String::new(), true);
    let mut last = [' '; 2];
    for c in word.chars().map(|c| if c == '_' { ' ' } else { c }) {
        if last == [c; 2] {
            continue;
        }
        last = [last[1], c];
        if start && c.is_alphabetic() {
            out.extend(c.to_uppercase());
            start = false;
        } else {
            out.push(c);
        }
        start |= c == ' ';
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all() -> Vec<Style> {
        Style::names().map(|n| Style::named(n).unwrap_or_else(|| panic!("{n}"))).chain((0..60).map(Style::invented)).collect()
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-001"))]
    fn names_are_the_same_each_time_and_can_be_said() {
        for s in all() {
            for (k, naming) in (0..300).zip([Naming::Word, Naming::People, Naming::Harbour, Naming::River, Naming::Mine, Naming::Town].into_iter().cycle()) {
                let n = s.name(naming, k);
                assert_eq!(n, s.name(naming, k));
                assert!((2..=26).contains(&n.chars().count()) && n.chars().next().is_some_and(char::is_uppercase), "{}: {n}", s.name);
                let low: Vec<char> = n.to_lowercase().chars().collect();
                assert!(low.iter().any(|c| "aeiouy".contains(*c)) && !low.windows(3).any(|w| w[0] == w[1] && w[1] == w[2]), "{}: {n}", s.name);
            }
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-002"))]
    fn daughters_sound_like_their_mother() {
        let sounds = |s: &Style| -> std::collections::BTreeSet<String> { [&s.starts, &s.vowels, &s.joins, &s.ends].into_iter().flat_map(Sounds::iter).map(str::to_owned).collect() };
        let shared = |a: &Style, b: &Style| sounds(a).intersection(&sounds(b)).count() as f64 / sounds(a).len() as f64;
        let mean = |f: &dyn Fn(u64) -> f64| (0..200).map(f).sum::<f64>() / 200.0;
        let kin = mean(&|s| shared(&Style::invented(s), &Style::invented(s).daughter(s + 1)));
        let strangers = mean(&|s| shared(&Style::invented(s), &Style::invented(s + 1000)));
        assert!(kin > 0.75 && kin < 0.999 && strangers < 0.55, "{kin} {strangers}");
        // An islander's k turns to t, and l to r, as from Hawaii to Tahiti.
        let islands = Style::named("hawaiian").unwrap();
        assert!((0..20).any(|k| islands.daughter(k).starts.iter().all(|s| s != "k")));
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-003"))]
    fn a_style_keeps_to_its_sounds() {
        let islands = Style::named("hawaiian").unwrap();
        for k in 0..500 {
            let n = islands.name(Naming::Town, k).to_lowercase();
            assert!(n.chars().all(|c| "aeiouhklmnpw'".contains(c)) && n.ends_with(['a', 'e', 'i', 'o', 'u']), "{n}");
        }
        let mine: Style = "name moonfolk; starts l m*2; vowels a*3 i; ends -; syllables 2".parse().unwrap();
        assert!((0..100).map(|k| mine.name(Naming::Town, k)).all(|n| n.len() == 4 && n.to_lowercase().chars().all(|c| "lmai".contains(c))));
    }

    /// How the letters of names follow one another tells which style they are in.
    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-004"))]
    fn styles_can_be_told_apart() {
        type Pairs = BTreeMap<[char; 2], f64>;
        let pairs = |n: &str| -> Vec<[char; 2]> { std::iter::once(' ').chain(n.to_lowercase().chars()).zip(n.to_lowercase().chars().chain(" ".chars())).map(|(a, b)| [a, b]).collect() };
        let styles: Vec<Style> = Style::names().map(|n| Style::named(n).unwrap()).collect();
        let learned: Vec<Pairs> = styles
            .iter()
            .map(|s| {
                let mut count = Pairs::new();
                let seen: Vec<_> = (0..2000).flat_map(|k| pairs(&s.name(Naming::Word, k))).collect();
                for p in &seen {
                    *count.entry(*p).or_default() += 1.0 / seen.len() as f64;
                }
                count
            })
            .collect();
        // Ten names, as a few towns of a country.
        let mut right = 0;
        for (i, s) in styles.iter().enumerate() {
            for t in 0..20 {
                let seen: Vec<_> = (0..10).flat_map(|k| pairs(&s.name(Naming::Word, 10_000 + 10 * t + k))).collect();
                let likely = |l: &Pairs| seen.iter().map(|p| l.get(p).copied().unwrap_or(1e-5).ln()).sum::<f64>();
                right += usize::from(learned.iter().enumerate().max_by(|a, b| likely(a.1).total_cmp(&likely(b.1))).is_some_and(|b| b.0 == i));
            }
        }
        let share = right as f64 / (20 * styles.len()) as f64;
        assert!(share > 0.95, "{share}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-005"))]
    fn places_are_called_for_what_they_are() {
        let norse = Style::named("norse").unwrap();
        let share = |naming, ends: &[&str]| (0..1000).filter(|&k| ends.iter().any(|e| norse.name(naming, k).ends_with(e))).count();
        assert!(share(Naming::Harbour, &["vik", "havn", "fjord", "nes"]) > 450 && share(Naming::Word, &["vik", "havn", "fjord", "nes"]) < 20);
        let arabic = Style::named("arabic").unwrap();
        assert!((0..100).any(|k| arabic.name(Naming::River, k).starts_with("Wadi ")));
        for s in all().iter().filter(|s| s.name != "plain") {
            assert!([Naming::Harbour, Naming::River, Naming::Mine, Naming::Town].iter().all(|n| s.called.contains_key(n)), "{}", s.name);
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-006"))]
    fn a_style_is_written_as_text() {
        for s in all() {
            for s in [s.daughter(3), s] {
                assert_eq!(s.to_string().parse::<Style>().as_ref(), Ok(&s), "{s}");
            }
        }
        let says = |text: &str| text.parse::<Style>().unwrap_err();
        for (text, why) in [
            ("starts k", "no vowels"),
            ("vowels a", "no starts"),
            ("starts k; vowels a -", "no vowel"),
            ("starts k*x; vowels a", "number"),
            ("starts k*0; vowels a", "above 0"),
            ("starts k%; vowels a", "not a sound"),
            ("starts k; vowels a; syllables 9", "1 to 6"),
            ("starts k; vowels a; harbour vik", "neither begins"),
            ("starts k; vowels a; shifts k", "k>t"),
            ("starts k; starts t; vowels a", "twice"),
            ("starts k; vowels a; tunes b", "no part"),
        ] {
            assert!(says(text).contains(why), "{text}: {}", says(text));
        }
        assert!(says(&format!("starts k; vowels {}", "a ".repeat(4000))).contains("at most"));
    }
}
