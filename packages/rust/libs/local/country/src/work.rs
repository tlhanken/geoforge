//! What the people of a place do, household by household: how many mills and churches a place
//! has by its size, from Domesday; the shares of crafts and services from the tax rolls after it; and what
//! the land and water about it give work to.

use crate::here::whole;
use crate::land::Acres;
use crate::places::{Kind, Spot};
use geoforge_core::seed::{Seed, unit};
use geoforge_products::surface::Living;

/// Domesday's mills: the size at which most places have one, households, and how it grows.
const MILL_AT: f64 = 55.0;
const MILL_GROWS: f64 = 0.75;
/// Households to a mill in all.
const TO_A_MILL: f64 = 60.0;
/// The size at which most places have a church, households.
const CHURCH_AT: f64 = 40.0;
/// Households to a church in a place that has several.
const TO_A_CHURCH: f64 = 250.0;
/// Past this many households a town keeps mills and inns for one in ten more.
const BUSY_TOWN: f64 = 400.0;
/// The technology that first builds mills.
const MILLS_FROM: f64 = 2.5;
/// The chance of salt-pans on a shore that suits them: Domesday's larger places.
const SALT_CHANCE: f64 = 0.16;
/// The most of a place's households that what lies about it takes from the fields.
const SPARES: f64 = 0.5;
/// Of those who work the land, how many have land of their own: half of Domesday's rural households
/// held some, a third had little more than a garden, and a tenth were not free.
const OWN_LAND: f64 = 0.6;

/// The shares of households in crafts and in services, at each whole step of technology: in
/// villages, and in towns.
const VILLAGERS: [(f64, f64); 6] = [(0.01, 0.01), (0.07, 0.05), (0.12, 0.10), (0.27, 0.20), (0.22, 0.48), (0.1, 0.6)];
const TOWNSPEOPLE: [(f64, f64); 6] = [(0.1, 0.1), (0.35, 0.35), (0.42, 0.38), (0.55, 0.38), (0.28, 0.67), (0.1, 0.85)];
/// The size, households, at which a place has half the crafts and services its people use.
const TOO_SMALL_FOR: f64 = 9.0;

/// Crafts and services by how many live by each: up to the medieval, and from the industrial on.
const CRAFTS: [(&str, f64); 9] = [
    ("weavers and tailors", 26.0),
    ("brewers and bakers", 20.0),
    ("smiths", 14.0),
    ("carpenters and coopers", 13.0),
    ("leather-workers", 11.0),
    ("butchers", 6.0),
    ("builders", 5.0),
    ("potters and tilers", 3.0),
    ("fullers and dyers", 2.0),
];
const SERVICES: [(&str, f64); 5] = [("servants", 50.0), ("carters", 16.0), ("traders", 14.0), ("stewards and clerks", 8.0), ("healers and midwives", 5.0)];
const MAKERS: [(&str, f64); 6] = [("mill and factory hands", 45.0), ("builders", 20.0), ("smiths and fitters", 15.0), ("tailors and shoemakers", 12.0), ("bakers and brewers", 8.0), ("printers", 1.0)];
const SERVERS: [(&str, f64); 6] = [("shopkeepers", 28.0), ("servants and cleaners", 22.0), ("carriers", 18.0), ("clerks", 16.0), ("teachers", 9.0), ("doctors and nurses", 7.0)];

/// What lies about a place that gives work.
#[derive(Debug, Clone, Copy, Default)]
pub struct About {
    pub acres: Acres,
    /// Whether the sea is near, a great river or lake, and any stream.
    pub sea: bool,
    pub fishing: bool,
    pub stream: bool,
    /// Whether the shore is flat, warm and dry enough to make salt.
    pub salt: bool,
    /// Whether one of the world's roads passes, and whether it crosses a river there.
    pub road: bool,
    pub ferry: bool,
    /// Households working mines.
    pub miners: f64,
}

/// What a place has and what its people do.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Work {
    pub does: Vec<(String, u32)>,
    /// Buildings and such: `mill`, `church`.
    pub has: Vec<String>,
}

/// The chance that a place of so many households has a mill: 41% at 20 to 30 of them, 67% at 80 to 130.
#[must_use]
pub fn mill_chance(households: f64) -> f64 {
    1.0 - (-(households / MILL_AT).powf(MILL_GROWS)).exp()
}

/// The chance that it has a church: 28% at 10 to 15, 65% at 50 to 80.
#[must_use]
pub fn church_chance(households: f64) -> f64 {
    1.0 - (-households / CHURCH_AT).exp()
}

/// What the people of `p` do.
#[must_use]
pub fn work(p: &Spot, about: &About) -> Work {
    let seed = p.seed.child(b"work");
    let hh = p.households().round();
    if p.kind == Kind::Camp {
        return Work { does: share_out(hh as u32, &camp(p, about, hh), seed), has: Vec::new() };
    }
    let kept = Kept::draw(p, about, hh, seed);
    let has = kept.told(p, about, hh, seed);
    let step = step(p);
    let mut parts = by_the_ground(about, hh, step, seed);
    parts.extend([("millers", kept.mills), ("priests", kept.churches), ("innkeepers", kept.inns)]);
    if has.iter().any(|h| h == "ferry") {
        parts.push(("ferrymen", 1.0));
    }
    let busy: f64 = parts.iter().map(|x| x.1).sum();
    let (made, share) = trades(p, hh, step);
    parts.extend(made);
    parts.extend(tillers(step, (hh * (1.0 - share) - busy).max(0.0)));
    Work { does: share_out(hh as u32, &parts, seed), has }
}

/// What a place's people live by, and how many households by each.
type Parts = Vec<(&'static str, f64)>;

/// The whole step of technology a place is at, from 0.
fn step(p: &Spot) -> usize {
    (p.technology.round().clamp(1.0, 6.0) - 1.0) as usize
}

/// Of herders and hunters.
fn camp(p: &Spot, about: &About, hh: f64) -> Parts {
    let hunts = p.living == Living::Hunting;
    let (most, some) = if hunts { ("hunters and gatherers", "fishers") } else { ("herders", "weavers and tanners") };
    let few = if !hunts {
        0.1
    } else if about.fishing || about.sea {
        0.4
    } else {
        0.0
    };
    vec![(some, few * hh), (most, (1.0 - few) * hh)]
}

/// How many of each a place keeps.
struct Kept {
    mills: f64,
    churches: f64,
    inns: f64,
}

impl Kept {
    fn draw(p: &Spot, about: &About, hh: f64, seed: Seed) -> Self {
        // One if the chance says so, and more in a place large enough for them.
        let some = |label: &[u8], chance: f64, in_all: f64| if unit(seed.child(label)) < chance { 1.0 + whole((in_all / chance - 1.0).max(0.0), seed.child(label).child(b"more")) as f64 } else { 0.0 };
        // A large town's corn is ground in the country about it, and its inns are larger.
        let served = hh.min(BUSY_TOWN) + (hh - BUSY_TOWN).max(0.0) / 10.0;
        let inns = if p.kind.market() {
            served / 60.0
        } else if about.road {
            0.6 + hh / 80.0
        } else {
            0.0
        };
        Self {
            mills: if p.technology >= MILLS_FROM { some(b"mill", mill_chance(hh), served / TO_A_MILL) } else { 0.0 },
            churches: some(b"church", church_chance(hh), hh / TO_A_CHURCH * church_chance(hh)),
            inns: whole(inns, seed.child(b"inns")) as f64,
        }
    }

    /// The buildings and such a place has.
    fn told(&self, p: &Spot, about: &About, hh: f64, seed: Seed) -> Vec<String> {
        let draw = |label: &[u8], of: f64| unit(seed.child(label)) < of;
        let town = p.kind.market();
        let several = |n: f64, one: &str, many: &str| if n < 2.0 { one.to_owned() } else { format!("{n} {many}") };
        let (mill, mills) = if about.stream { ("watermill", "watermills") } else { ("windmill", "windmills") };
        let crossing = if step(p) >= 3 || hh > 200.0 || draw(b"bridge", 0.5) { "bridge" } else { "ferry" };
        let all = [
            (self.mills > 0.0, several(self.mills, mill, mills)),
            (self.churches > 0.0, several(self.churches, "church", "churches")),
            (town, "market".into()),
            (about.sea && (town || draw(b"harbour", 0.5)), "harbour".into()),
            (self.inns > 0.0, several(self.inns, "inn", "inns")),
            (about.ferry, crossing.into()),
            (about.miners >= 1.0, "mine".into()),
        ];
        all.into_iter().filter(|h| h.0).map(|h| h.1).collect()
    }
}

/// Those whom the ground and the water about a place give work, of as many as it can spare.
fn by_the_ground(about: &About, hh: f64, step: usize, seed: Seed) -> Parts {
    let salt = about.salt && unit(seed.child(b"salt")) < SALT_CHANCE;
    let all = [
        ("miners", about.miners),
        (
            "fishers",
            hh * if about.sea {
                0.18
            } else if about.fishing {
                0.05
            } else {
                0.0
            },
        ),
        ("salt-makers", if salt { 0.12 * hh } else { 0.0 }),
        ("shepherds and herdsmen", (0.35 * about.acres.pasture).min(0.14 * hh)),
        ("woodcutters", (0.16 * about.acres.woods).min(0.07 * hh)),
        ("charcoal burners", if step < 4 { (0.07 * about.acres.woods).min(0.03 * hh) } else { 0.0 }),
    ];
    let wants: f64 = all.iter().map(|x| x.1).sum();
    let given = if wants > SPARES * hh { SPARES * hh / wants } else { 1.0 };
    all.into_iter().map(|(name, n)| (name, n * given)).collect()
}

/// Those in crafts and services, and their share of all.
fn trades(p: &Spot, hh: f64, step: usize) -> (Parts, f64) {
    let town = p.kind.market();
    let (crafts, services) = if town { TOWNSPEOPLE[step] } else { VILLAGERS[step] };
    // Small places send out for what they cannot keep anyone busy with; larger ones serve them.
    let kept = if town { 1.0 } else { 1.35 * hh / (hh + TOO_SMALL_FOR) };
    let (making, serving) = if step >= 3 { (&MAKERS[..], &SERVERS[..]) } else { (&CRAFTS[..], &SERVICES[..]) };
    let part = |trades: &[(&'static str, f64)], share: f64| -> Parts {
        let all: f64 = trades.iter().map(|t| t.1).sum();
        trades.iter().map(|&(name, n)| (name, n / all * share * kept * hh)).collect()
    };
    let mut out = part(making, crafts);
    out.extend(part(serving, services));
    (out, (crafts + services) * kept)
}

/// Those who work the land.
fn tillers(step: usize, hh: f64) -> Parts {
    match step {
        0 => vec![("farmers", hh)],
        1 | 2 => vec![("farmers with land of their own", OWN_LAND * hh), ("cottagers who work for others", (1.0 - OWN_LAND) * hh)],
        _ => vec![("farmers", 0.4 * hh), ("farm hands", 0.6 * hh)],
    }
}

/// Share out whole households by `parts`, each as often as its share says over many places.
fn share_out(households: u32, parts: &[(&'static str, f64)], seed: Seed) -> Vec<(String, u32)> {
    let all: f64 = parts.iter().map(|p| p.1).sum();
    let u = unit(seed.child(b"share"));
    let mut run = 0.0;
    let mut out: Vec<(String, u32)> = Vec::new();
    for (name, n) in parts {
        let before = (run + u).floor();
        run += *n / all * f64::from(households);
        let got = ((run + u + 1e-9).floor() - before) as u32;
        if got > 0 {
            out.push(((*name).to_owned(), got));
        }
    }
    out.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn place(households: f64, technology: f64, n: u64) -> Spot {
        let kind = if households >= 20.0 { Kind::Village } else { Kind::Hamlet };
        Spot { kind, name: String::new(), people: 5.0 * households, culture: None, technology, living: Living::Farming, home: 0, cell: 0, seed: Seed(n), town: None, round: None }
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-001"))]
    fn mills_and_churches_come_as_often_as_domesday_counts_them() {
        for (households, mill, church) in [(8.0, 0.17, 0.15), (25.0, 0.41, 0.48), (65.0, 0.61, 0.65), (110.0, 0.67, 0.70)] {
            assert!((mill_chance(households) - mill).abs() < 0.16, "{households}: {}", mill_chance(households));
            assert!((church_chance(households) - church).abs() < 0.25, "{households}: {}", church_chance(households));
        }
        let had = |what: &str| (0..2000).filter(|&n| work(&place(25.0, 3.0, n), &About::default()).has.iter().any(|h| h.contains(what))).count() as f64 / 2000.0;
        assert!((had("mill") - mill_chance(25.0)).abs() < 0.04 && (had("church") - church_chance(25.0)).abs() < 0.04);
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-002"))]
    fn a_city_does_not_grind_all_its_own_corn() {
        let city = work(&Spot { kind: Kind::City, ..place(40_000.0, 3.0, 1) }, &About::default());
        let of = |what: &str| city.does.iter().find(|d| d.0 == what).map_or(0, |d| d.1);
        assert!(of("millers") < 120 && of("innkeepers") < 120 && of("weavers and tailors") > 3000, "{:?}", city.does);
        assert_eq!(city.does.iter().map(|d| d.1).sum::<u32>(), 40_000);
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-002"))]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-003"))]
    fn every_household_has_work_and_most_farm_in_the_middle_ages() {
        let about = About { acres: Acres { fields: 2.0, meadow: 0.3, pasture: 2.0, woods: 1.0 }, stream: true, ..About::default() };
        let count = |technology: f64, what: &[&str]| -> f64 {
            let all: Vec<(String, u32)> = (0..500).flat_map(|n| work(&place(30.0, technology, n), &about).does).collect();
            assert_eq!(all.iter().map(|d| d.1).sum::<u32>(), 500 * 30);
            f64::from(all.iter().filter(|d| what.iter().any(|w| d.0.contains(w))).map(|d| d.1).sum::<u32>()) / 15_000.0
        };
        let farm = ["farm", "cottagers", "shepherds"];
        assert!((0.6..0.85).contains(&count(3.0, &farm)), "{}", count(3.0, &farm));
        assert!(count(1.0, &farm) > 0.9 && count(4.0, &farm) < 0.6 && count(5.0, &farm) < 0.45);
        assert!((0.005..0.05).contains(&count(3.0, &["smiths"])));
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WORK-004"))]
    fn what_lies_about_a_place_gives_it_work() {
        let does = |about: &About, what: &str| (0..200).flat_map(|n| work(&place(40.0, 3.0, n), about).does).filter(|d| d.0 == what).map(|d| d.1).sum::<u32>();
        let none = About::default();
        assert_eq!([does(&none, "fishers"), does(&none, "miners"), does(&none, "woodcutters")], [0, 0, 0]);
        assert!(does(&About { sea: true, ..none }, "fishers") > 1000);
        assert!(does(&About { miners: 8.0, ..none }, "miners") > 1000);
        assert!(does(&About { acres: Acres { woods: 20.0, ..none.acres }, ..none }, "woodcutters") > 200);
    }
}
