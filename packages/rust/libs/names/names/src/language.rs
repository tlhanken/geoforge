//! Languages: a few sounds and a shape of word, so that names of one people sound alike and
//! those of its daughters nearly so.

use crate::{child, child_u64, unit};

const ONSETS: [&str; 30] = ["p", "b", "t", "d", "k", "g", "m", "n", "s", "z", "f", "v", "h", "l", "r", "w", "y", "sh", "ch", "th", "kh", "j", "ts", "br", "tr", "kr", "dr", "gl", "st", "sk"];
const VOWELS: [&str; 5] = ["a", "e", "i", "o", "u"];
const GLIDES: [&str; 8] = ["aa", "ei", "ai", "au", "ou", "ia", "ea", "oe"];
const CODAS: [&str; 16] = ["n", "r", "l", "s", "m", "k", "t", "sh", "th", "ng", "rn", "nd", "x", "g", "d", "v"];

/// What a sound turns into as a language ages.
const SHIFTS: [(&str, &str); 26] = [
    ("p", "f"),
    ("b", "v"),
    ("t", "th"),
    ("d", "z"),
    ("k", "kh"),
    ("g", "h"),
    ("s", "sh"),
    ("kh", "h"),
    ("w", "v"),
    ("y", "j"),
    ("ts", "s"),
    ("ch", "sh"),
    ("r", "l"),
    ("tr", "ch"),
    ("sk", "sh"),
    ("st", "ts"),
    ("gl", "l"),
    ("a", "o"),
    ("e", "i"),
    ("o", "u"),
    ("aa", "a"),
    ("ei", "e"),
    ("ai", "ei"),
    ("au", "o"),
    ("ou", "u"),
    ("ng", "n"),
];
/// The share of its sounds a daughter language changes.
const CHANGED: f64 = 0.2;

/// The sounds a people's words are made of.
#[derive(Debug, Clone, PartialEq)]
pub struct Language {
    onsets: Vec<&'static str>,
    vowels: Vec<&'static str>,
    codas: Vec<&'static str>,
    /// How often a syllable closes, and how often a word has a third.
    closed: f64,
    long: f64,
}

impl Language {
    /// A language like no other, for `seed`.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        let share = |label: &[u8], least: f64, most: f64| least + (most - least) * unit(child(seed, label));
        Self {
            onsets: some(seed, b"onsets", &ONSETS, share(b"onset count", 7.0, 14.0) as usize),
            vowels: [some(seed, b"vowels", &VOWELS, share(b"vowel count", 3.0, 5.99) as usize), some(seed, b"glides", &GLIDES, share(b"glide count", 0.0, 2.5) as usize)].concat(),
            codas: some(seed, b"codas", &CODAS, share(b"coda count", 2.0, 7.0) as usize),
            closed: share(b"closed", 0.05, 0.75),
            long: share(b"long", 0.1, 0.7),
        }
    }

    /// The language `past` tells: the first of it a mother's seed, each after a daughter's.
    #[must_use]
    pub fn of(past: &[u64]) -> Self {
        let (first, later) = past.split_first().map_or((0, past), |(f, l)| (*f, l));
        later.iter().fold(Self::new(first), |l, &seed| l.daughter(seed))
    }

    /// The language this one becomes among those who moved away: a few sounds shift.
    #[must_use]
    pub fn daughter(&self, seed: u64) -> Self {
        let shifted = |sounds: &[&'static str]| {
            let mut out: Vec<&'static str> = Vec::new();
            for &s in sounds {
                let now = SHIFTS.iter().find(|(old, _)| *old == s && unit(child(seed, old.as_bytes())) < CHANGED).map_or(s, |(_, new)| new);
                if !out.contains(&now) {
                    out.push(now);
                }
            }
            out
        };
        Self { onsets: shifted(&self.onsets), vowels: shifted(&self.vowels), codas: shifted(&self.codas), ..*self }
    }

    /// A capitalised name in this language, for `seed`.
    #[must_use]
    pub fn name(&self, seed: u64) -> String {
        let mut n = 0;
        let mut u = || {
            n += 1;
            unit(child_u64(seed, b"word", n))
        };
        let mut word = String::new();
        let mut shut = false;
        let syllables = if u() < self.long { 3 } else { 2 };
        for k in 0..syllables {
            // One word in four opens on a vowel.
            if k > 0 || u() < 0.75 {
                // After a closed syllable a cluster keeps its first letter, or it can't be said.
                let onset = pick(&self.onsets, u());
                word.push_str(if shut { &onset[..1] } else { onset });
            }
            // The first vowels are the common ones.
            word.push_str(pick(&self.vowels, u().powf(1.5)));
            shut = u() < if k + 1 == syllables { self.closed } else { 0.3 * self.closed };
            if shut {
                word.push_str(pick(&self.codas, u()));
            }
        }
        crate::capitalised(&word)
    }
}

fn pick(from: &[&'static str], u: f64) -> &'static str {
    from[((u * from.len() as f64) as usize).min(from.len() - 1)]
}

/// `count` of `all`, drawn without putting back.
fn some(seed: u64, label: &[u8], all: &[&'static str], count: usize) -> Vec<&'static str> {
    let mut ranked: Vec<(u64, &'static str)> = all.iter().enumerate().map(|(i, &s)| (child_u64(seed, label, i as u64), s)).collect();
    ranked.sort_unstable();
    ranked.truncate(count);
    ranked.into_iter().map(|(_, s)| s).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn letters(l: &Language) -> std::collections::BTreeSet<&'static str> {
        l.onsets.iter().chain(&l.vowels).chain(&l.codas).copied().collect()
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-001"))]
    fn a_language_is_the_same_each_time_and_can_be_said() {
        for s in 0..200 {
            let l = Language::new(s);
            assert_eq!(l, Language::new(s));
            for k in 0..20 {
                let n = l.name(k);
                assert_eq!(n, l.name(k));
                assert!((2..=20).contains(&n.len()) && n.chars().next().is_some_and(char::is_uppercase), "{n}");
            }
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("NAMES-GENERATOR-LANGUAGES-002"))]
    fn daughters_sound_like_their_mother() {
        let shared = |a: &Language, b: &Language| letters(a).intersection(&letters(b)).count() as f64 / letters(a).len() as f64;
        let mean = |f: &dyn Fn(u64) -> f64| (0..200).map(f).sum::<f64>() / 200.0;
        let kin = mean(&|s| shared(&Language::new(s), &Language::new(s).daughter(s + 1)));
        let strangers = mean(&|s| shared(&Language::new(s), &Language::new(s + 1000)));
        assert!(kin > 0.8 && kin < 0.999 && strangers < 0.55, "{kin} {strangers}");
    }
}
