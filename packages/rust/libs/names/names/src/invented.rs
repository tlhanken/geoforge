//! Styles like no other, drawn from a seed.

use crate::style::{INVENTED, Naming, Sounds, Style};
use crate::{child, child_u64, unit};

const STARTS: [&str; 30] = ["p", "b", "t", "d", "k", "g", "m", "n", "s", "z", "f", "v", "h", "l", "r", "w", "y", "sh", "ch", "th", "kh", "j", "ts", "br", "tr", "kr", "dr", "gl", "st", "sk"];
/// How many of the first starts are one sound, that can follow another.
const SINGLE: usize = 23;
const VOWELS: [&str; 5] = ["a", "e", "i", "o", "u"];
const GLIDES: [&str; 8] = ["aa", "ei", "ai", "au", "ou", "ia", "ea", "oe"];
const ENDS: [&str; 16] = ["n", "r", "l", "s", "m", "k", "t", "sh", "th", "ng", "rn", "nd", "x", "g", "d", "v"];
/// What a sound turns into as a language ages.
const SHIFTS: &str = "p>f b>v t>th d>z k>kh g>h s>sh kh>h w>v y>j ts>s ch>sh r>l tr>ch sk>sh st>ts gl>l a>o e>i o>u aa>a ei>e ai>ei au>o ou>u ng>n";
/// Shifts a style can have.
const CAN_SHIFT: usize = 9;

impl Style {
    /// A style like no other, for `seed`.
    #[must_use]
    pub fn invented(seed: u64) -> Self {
        let share = |label: &[u8], least: f64, most: f64| least + (most - least) * unit(child(seed, label));
        let starts = some(seed, b"starts", &STARTS, share(b"start count", 7.0, 14.0) as usize);
        let vowels = [some(seed, b"vowels", &VOWELS, share(b"vowel count", 3.0, 5.99) as usize), some(seed, b"glides", &GLIDES, share(b"glide count", 0.0, 2.5) as usize)].concat();
        let ends = some(seed, b"ends", &ENDS, share(b"end count", 2.0, 7.0) as usize);
        let mut singles: Vec<&str> = starts.iter().copied().filter(|s| STARTS[..SINGLE].contains(s)).collect();
        if singles.is_empty() {
            singles.push("n");
        }
        // Between vowels, one sound or two that both belong to the language.
        let of = |from: &[&'static str], label: &[u8], k: u64| from[(unit(child_u64(seed, label, k)) * from.len() as f64) as usize % from.len()];
        let pairs = (0..share(b"pairs", 0.0, 7.0) as u64).map(|k| (format!("{}{}", &of(&ends, b"pair end", k)[..1], of(&singles, b"pair start", k)), 1.0));
        let joins = singles.iter().enumerate().map(|(k, s)| ((*s).to_string(), common(k))).chain(pairs);
        let closed = share(b"closed", 0.05, 0.75);
        let shut: f64 = (0..ends.len()).map(common).sum();
        let long = (100.0 * share(b"long", 0.1, 0.7)).round();
        let part = |label: &[u8]| Sounds::from_parts((0..2).map(|k| (format!("-{}{}{}", of(&singles, label, k), of(&vowels, label, k + 10), of(&ends, label, k + 20)), 2.0 - k as f64)));
        let shifts = some(seed, b"shifts", &SHIFTS.split(' ').collect::<Vec<_>>(), CAN_SHIFT);
        Self {
            name: INVENTED.into(),
            starts: weighed(&starts, [("", 0.25 * (0..starts.len()).map(common).sum::<f64>())]),
            vowels: weighed(&vowels, []),
            joins: Sounds::from_parts(joins),
            ends: weighed(&ends, [("", shut * (1.0 - closed) / closed)]),
            syllables: Sounds::from_parts([("2", 100.0 - long), ("3", long)]),
            called: [(Naming::Harbour, b"harbour".as_slice()), (Naming::River, b"river"), (Naming::Mine, b"mine"), (Naming::Town, b"town")].map(|(n, label)| (n, part(label))).into(),
            shifts: shifts.iter().filter_map(|s| s.split_once('>')).map(|(a, b)| (a.to_string(), b.to_string())).collect(),
            spelling: Vec::new(),
        }
    }
}

/// How common the `k`th sound of a language is: a few do most of the work.
fn common(k: usize) -> f64 {
    (30.0 / (k as f64 + 2.0)).round() / 10.0
}

fn weighed<const N: usize>(sounds: &[&str], more: [(&str, f64); N]) -> Sounds {
    let hundredths = |w: f64| (100.0 * w).round().max(1.0) / 100.0;
    Sounds::from_parts(sounds.iter().enumerate().map(|(k, s)| (*s, common(k))).chain(more).map(|(s, w)| (s, hundredths(w))))
}

/// `count` of `all`, drawn without putting back.
fn some<'a>(seed: u64, label: &[u8], all: &[&'a str], count: usize) -> Vec<&'a str> {
    let mut ranked: Vec<(u64, &str)> = all.iter().enumerate().map(|(i, &s)| (child_u64(seed, label, i as u64), s)).collect();
    ranked.sort_unstable();
    ranked.truncate(count);
    ranked.into_iter().map(|(_, s)| s).collect()
}
