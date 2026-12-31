//! What a world's lands and waters are called, each in a colour of its own.

use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::Table;
use geoforge_products::surface::{Feature, FeatureKind};

/// The colour each kind's are shades of.
pub(crate) fn colour(kind: FeatureKind) -> [u8; 3] {
    match kind {
        FeatureKind::Ocean | FeatureKind::Sea => [126, 164, 198],
        FeatureKind::Continent | FeatureKind::Island => [214, 208, 178],
        FeatureKind::Mountains => [166, 134, 108],
        FeatureKind::Lake => [70, 130, 190],
        FeatureKind::River => [44, 104, 176],
        FeatureKind::Gulf => [104, 146, 190],
        FeatureKind::Desert => [232, 208, 146],
        FeatureKind::Plains => [194, 206, 134],
        FeatureKind::Forest => [112, 152, 104],
    }
}

/// The kinds, as the map's key tells them.
pub(crate) fn kinds() -> Vec<(String, [u8; 3])> {
    let kinds = [
        ("Seas", FeatureKind::Sea),
        ("Lands", FeatureKind::Continent),
        ("Gulfs", FeatureKind::Gulf),
        ("Mountains", FeatureKind::Mountains),
        ("Deserts", FeatureKind::Desert),
        ("Plains", FeatureKind::Plains),
        ("Forests", FeatureKind::Forest),
        ("Lakes", FeatureKind::Lake),
        ("Great rivers", FeatureKind::River),
    ];
    kinds.map(|(name, k)| (name.into(), colour(k))).into()
}

/// How far a shade may be from its kind's colour.
const APART: f64 = 26.0;

/// Each cell's colour on a map of `n`; `None` where nothing is named.
pub(crate) fn colours(t: &Table<Feature>, n: usize) -> Vec<Option<[u8; 3]>> {
    let mut out = vec![None; n];
    // Country and mountains over the land they are in, gulfs over their ocean, and rivers over all.
    let order = |k: FeatureKind| match k {
        FeatureKind::Gulf | FeatureKind::Desert | FeatureKind::Plains | FeatureKind::Forest => 1,
        FeatureKind::Mountains => 2,
        FeatureKind::Lake => 3,
        FeatureKind::River => 4,
        _ => 0,
    };
    let mut rows: Vec<(Key, &Feature)> = t.iter().collect();
    rows.sort_by_key(|(k, f)| (order(f.kind), *k));
    for (key, f) in rows {
        let shade = shade(f.kind, key);
        let cells = f.cells.iter().flat_map(|&[from, len]| from..from.saturating_add(len)).chain(f.course.iter().copied());
        cells.for_each(|c: Cell| {
            if let Some(slot) = out.get_mut(c as usize) {
                *slot = Some(shade);
            }
        });
    }
    out
}

fn shade(kind: FeatureKind, key: Key) -> [u8; 3] {
    let base = colour(kind);
    if kind == FeatureKind::River {
        return base;
    }
    let seed = Seed(key.0);
    [0, 1, 2].map(|i| (f64::from(base[i]) + APART * (2.0 * unit(seed.child_u64(b"shade", i as u64)) - 1.0)).clamp(0.0, 255.0) as u8)
}
