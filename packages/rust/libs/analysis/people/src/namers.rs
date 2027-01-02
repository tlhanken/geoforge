//! Which naming style each people has: dealt out so that no two sound alike while there are styles
//! left, whether a world names its own or takes those that come with `geoforge-names`.

use geoforge_core::Error;
use geoforge_core::seed::Seed;
use geoforge_names::Style;

/// The style that is drawn afresh for each people it falls to.
const INVENTED: &str = "invented";

fn style(text: &str, seed: Seed) -> Result<Style, Error> {
    Style::of(text, seed.0).map_err(|e| Error::Invalid(format!("a naming style: {e}")))
}

/// `count` styles dealt from `among`; from Earth's and the invented, if it is empty.
///
/// # Errors
/// If one of `among` is not a style.
pub fn dealt(among: &[String], count: usize, seed: Seed) -> Result<Vec<Style>, Error> {
    let all: Vec<String> = if among.is_empty() { Style::earths().chain([INVENTED]).map(str::to_owned).collect() } else { among.to_vec() };
    // Each round of dealing in an order of its own; who gets one a second time is that people's cousin.
    let round = |k: usize| {
        let mut order: Vec<usize> = (0..all.len()).collect();
        order.sort_by_key(|&i| seed.child_u64(b"round", k as u64).child_u64(b"style", i as u64).0);
        order
    };
    for s in &all {
        style(s, seed)?;
    }
    (0..count.div_ceil(all.len()))
        .flat_map(|k| round(k).into_iter().map(move |i| (k, i)))
        .take(count)
        .enumerate()
        .map(|(n, (k, i))| {
            let own = seed.child_u64(b"people", n as u64);
            style(&all[i], own).map(|s| if k > 0 && all[i].trim() != INVENTED { s.daughter(own.0) } else { s })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-009"))]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-KINDS-001"))]
    fn peoples_sound_unlike_each_other() {
        let names = |styles: &[Style]| styles.iter().map(|s| s.name.clone()).collect::<Vec<_>>();
        let of = |among: &[&str], count, seed| dealt(&among.iter().map(|s| (*s).to_string()).collect::<Vec<_>>(), count, Seed(seed)).unwrap();
        let all = names(&of(&[], 13, 1));
        assert!(all.iter().enumerate().all(|(i, n)| !all[..i].contains(n) && n != "plain"), "{all:?}");
        let everyone = names(&of(&[], 30, 1));
        assert!(["silvan", "delver", "harsh", "hissing"].iter().all(|n| !everyone.iter().any(|e| e == n)), "humans sound like Earth's or like nobody: {everyone:?}");
        assert!(all == names(&of(&[], 13, 1)) && all != names(&of(&[], 13, 2)));
        // A world's own few, all used before any comes again, and then as cousins.
        let few = of(&["norse", "name own; starts k; vowels a o; shifts a>e"], 4, 3);
        let mut first = names(&few[..2]);
        first.sort();
        assert_eq!(first, ["norse", "own"]);
        let invented = of(&["invented"], 2, 4);
        assert_ne!(invented[0], invented[1]);
        let wrong = |s: &str| dealt(&[s.to_string()], 1, Seed(1)).unwrap_err().to_string();
        assert!(wrong("nurse").contains("norse") && wrong("starts k").contains("no vowels"));
    }
}
