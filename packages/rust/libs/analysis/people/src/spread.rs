//! How peoples spread: each from its homeland, from the year it began, over the ground it
//! can live on and the seas it can cross.
//!
//! The front goes at a pace of its own on ground like that its people know. Unlike ground
//! slows them until they have learned to live on it: Bantu farmers kept to savannah corridors
//! and lost some 300 years going into rainforest (Grollemund and others 2015). Steep and
//! barren ground slows everyone; boats are faster than feet.

use crate::kinds::Own;
use crate::land::Gives;
use crate::technology::{Means, means};
use geoforge_core::grid::{Cell, Grid};
use geoforge_products::surface::Living;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashSet};

/// The front's pace over good ground its people know, km a year: Fort (2026) lists 0.5 to 2.5
/// inland for twenty spreads of farming, 1 to 1.3 for the most, unlike ground and all.
const PACE_KM_YR: f64 = 1.3;
/// How many times faster those go who have no fields: herders came to southern Africa at 1.4 to
/// 3.3 km a year; hunters filled the Americas in some two thousand.
const HERDS_GO: f64 = 2.5;
const HUNTERS_GO: f64 = 4.0;
/// The pace by boat, km a year: 7.5 to 10.6 round the western Mediterranean, over 8 for the
/// Lapita.
const BOAT_KM_YR: f64 = 7.0;
/// Relief that takes away most of the pace, m: 0.1 km a year in the Alps.
const STEEP_M: f64 = 900.0;
/// The pace on ground that feeds nobody, and on ground quite unlike home, as shares.
const BARREN: f64 = 0.12;
const STRANGE: f64 = 0.12;
/// Years to learn most of a new country: fitted, with the pace, the boats and nothing else, to
/// when farming came to 36 places on Earth.
const LEARNS_YR: f64 = 1500.0;
/// Open water a people without sails crosses, km, and how many times farther it goes for each
/// step of technology: 100 km to Australia, 900 to Fiji, 2600 to New Zealand.
const CROSSES_KM: f64 = 100.0;
const FARTHER: f64 = 4.0;
/// The fewest people a square kilometre must feed for farmers, herders and hunters to live on it:
/// a village alone in a hundred is no country of farmers, and ice, the highest plateaus and the
/// barest desert keep nobody.
const FARMERS_NEED: f64 = 0.3;
const HERDERS_NEED: f64 = 0.015;
const HUNTERS_NEED: f64 = 0.004;
/// The least harvest farmers make a country of theirs for, as a share of good ground's, where
/// others live: on less they pass through, a village here and there, and leave it to herders and
/// hunters. Fitted to who lived how at 64 places on Earth in 1500.
const HARVEST: f64 = 0.25;
/// How often a people barred from land tries again, years.
const TRIES_YR: f64 = 500.0;
/// A later people takes land on which it can feed this many times those living there, at this
/// share of the pace. Hunters do not slow them.
const OUTNUMBERS: f64 = 1.5;
const TAKING: f64 = 0.5;

/// Newcomers marry those they find: where the land feeds as many of them as of the others, they come
/// to be e times less of the descent they set out with in twice so many km. Tuned to what is known of
/// Europe's, Japan's and southern Africa's farmers.
const JOIN_KM: f64 = 100.0;

/// What living somewhere is like: warmth, water and woods, each in units of a clear
/// difference (8 °C; half of what the air could take; half a full canopy).
pub type Country = [f32; 3];

/// The ground peoples spread over.
pub struct Land<'a> {
    pub grid: &'a dyn Grid,
    pub radius_km: f64,
    pub sea: &'a [bool],
    pub relief_m: &'a [f32],
    pub country: &'a [Country],
    /// What each cell gives, and what each whole step of technology makes of it.
    pub gives: &'a [Gives],
    pub steps: &'a [Means; 6],
    /// How far each sea cell is from land, km.
    pub shore_km: &'a [f64],
    /// How easy going each cell is for no reason a map shows, about 1.
    pub going: &'a [f64],
    /// The land of each kind of people that is not human.
    pub kinds: &'a [Own],
}

/// A people at its beginning.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Start {
    pub cell: Cell,
    /// Years ago.
    pub years: f64,
    /// What it can do today.
    pub technology: f64,
    pub living: Living,
    /// Its kind, by its place in [`Land::kinds`]; `None` for humans.
    pub kind: Option<usize>,
}

/// Who lives on each cell, and since when.
pub struct Settled {
    /// The people, by its place in the list of starts.
    pub people: Vec<Option<u16>>,
    /// Years since they came.
    pub years: Vec<f64>,
    /// Years since the first came who live as those there now do; 0 where nobody has.
    pub first: Vec<f64>,
    /// Where they came from: the cell before.
    pub from: Vec<Cell>,
    /// Every time a people took a cell, in order.
    pub comings: Vec<Coming>,
    /// The last of them for each cell, by its place in the list.
    pub last: Vec<Option<u32>>,
}

/// A people taking a cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coming {
    pub people: u16,
    /// The coming of theirs they set out from, and that of those who held the cell before.
    pub via: Option<u32>,
    pub after: Option<u32>,
    /// How much of their descent is of those they found there and not of those they set out with.
    pub joined: f32,
}

/// A front arriving, soonest first; ties by cell and people, so a world is always the same.
struct Arrival {
    /// Years ago.
    ago: f64,
    cell: Cell,
    from: Cell,
    people: u16,
    /// The coming it set out from.
    via: Option<u32>,
    /// The country its people know.
    knows: Country,
}

impl PartialEq for Arrival {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Arrival {}
impl PartialOrd for Arrival {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Arrival {
    fn cmp(&self, o: &Self) -> Ordering {
        self.ago.total_cmp(&o.ago).then_with(|| (o.cell, o.people).cmp(&(self.cell, self.people)))
    }
}

/// What a people that can do `technology` today could do `ago` years ago: the world learns
/// steadily from the least there is, `oldest` years ago and before.
fn could(technology: f64, ago: f64, oldest: f64) -> f64 {
    1.0 + (technology - 1.0) * (1.0 - ago / oldest).max(0.0)
}

/// The fewest people a square kilometre must feed for those living so to settle it.
fn needs(living: Living) -> f64 {
    match living {
        Living::Farming => FARMERS_NEED,
        Living::Herding => HERDERS_NEED,
        Living::Hunting => HUNTERS_NEED,
    }
}

/// How alike two countries are, from 1 (the same) to 0.
fn alike(a: &Country, b: &Country) -> f64 {
    let apart: f64 = a.iter().zip(b).map(|(x, y)| f64::from(x - y).powi(2)).sum();
    (-0.5 * apart).exp()
}

impl Land<'_> {
    /// People like `own` a square kilometre at `c` feeds, at `level` of technology.
    pub(crate) fn feeds(&self, c: usize, own: &Start, level: f64) -> f64 {
        let humans = self.gives[c].keeps(own.living, &means(self.steps, level));
        own.kind.map_or(humans, |k| self.kinds[k].keeps(c, humans))
    }

    /// Whether farmers at `level` find the harvest at `c` too poor to make it their country.
    fn poor(&self, c: usize, own: &Start, level: f64) -> bool {
        let m = means(self.steps, level);
        !self.sea[c] && own.kind.is_none_or(|k| !self.kinds[k].here[c]) && own.living == Living::Farming && self.gives[c].fields(&m) < HARVEST * m.fields
    }

    /// How well the ground at `c` lets people at `level` in, whatever they know: 1 where it is
    /// good and even.
    fn welcomes(&self, c: usize, own: &Start, level: f64) -> f64 {
        let m = means(self.steps, level);
        let best = match own.living {
            Living::Farming => 2.0 * m.fields,
            Living::Herding => m.herds,
            Living::Hunting => m.wild,
        };
        // Ground that feeds a tenth of what the best does is ground enough for a village.
        let bears = (self.feeds(c, own, level) / (0.1 * best)).clamp(BARREN, 1.0);
        // Nobody is slowed by hills that are their own.
        let steep = if own.kind.is_some_and(|k| self.kinds[k].here[c]) { 0.0 } else { f64::from(self.relief_m[c]) };
        bears * (-steep / STEEP_M).exp()
    }

    /// The pace at which people at `level` who know `knows` come to `c`, km a year. By boat they go
    /// from shore to shore, so an unlike coast slows them too.
    fn pace(&self, c: usize, own: &Start, knows: &Country, level: f64) -> f64 {
        if self.sea[c] {
            let shore = [self.country[c][0], self.country[c][1], knows[2]];
            return BOAT_KM_YR * ((level - 1.0) / 1.5).powf(2.5).clamp(0.05, 1.0) * alike(knows, &shore).max(STRANGE);
        }
        let goes = match own.living {
            Living::Farming => 1.0,
            Living::Herding => HERDS_GO,
            Living::Hunting => HUNTERS_GO,
        };
        PACE_KM_YR * goes * self.welcomes(c, own, level) * alike(knows, &self.country[c]).max(STRANGE) * self.going[c]
    }

    /// When those of `a`, a people like `own`, try again to settle land they could not: once it can
    /// feed them, and where they have `passed` through it, once its harvest is worth staying for.
    fn next_try(&self, a: &Arrival, own: &Start, oldest: f64, passed: bool) -> Option<Arrival> {
        let c = a.cell as usize;
        let in_vain = |ago: f64| {
            let level = could(own.technology, ago, oldest);
            self.feeds(c, own, level) < needs(own.living) || passed && self.poor(c, own, level)
        };
        let ago = (1..).map(|k| a.ago - f64::from(k) * TRIES_YR).find(|&ago| ago <= 0.0 || !in_vain(ago))?;
        (ago > 0.0).then_some(Arrival { ago, ..*a })
    }

    /// How long ago, as a share of the world's past, people who can do `technology` today had boats
    /// for the water at `c`: 0 if they have none yet, without end if they always had.
    fn boats(&self, c: usize, technology: f64) -> f64 {
        // A strait is as wide as twice the way from its middle to land.
        let needs = (2.0 * self.shore_km[c] / CROSSES_KM).max(1.0).ln() / FARTHER.ln();
        if needs <= 0.0 { f64::INFINITY } else { (1.0 - needs / (technology - 1.0).max(1e-9)).max(0.0) }
    }

    /// How much of the descent of those who come with `a` is of those they find, of whom the ground
    /// feeds `found` where it feeds `came` of them.
    fn joined(&self, a: &Arrival, found: f64, came: f64) -> f64 {
        let km = self.grid.center(a.cell).angle_to(self.grid.center(a.from)) * self.radius_km;
        1.0 - (-km / JOIN_KM * found / (found + came).max(1e-9)).exp()
    }

    /// Every people spread from its start to the present.
    #[must_use]
    pub fn settle(&self, starts: &[Start]) -> Settled {
        let n = self.grid.len();
        let mut s = Settled { people: vec![None; n], years: vec![0.0; n], first: vec![0.0; n], from: (0..n as Cell).collect(), comings: Vec::new(), last: vec![None; n] };
        // Hunters came before the world began to learn.
        let oldest = starts.iter().filter(|s| s.living != Living::Hunting).map(|s| s.years).fold(1.0, f64::max);
        let mut heap: BinaryHeap<Arrival> =
            starts.iter().enumerate().map(|(i, b)| Arrival { ago: b.years, cell: b.cell, from: b.cell, people: i as u16, via: None, knows: self.country[b.cell as usize] }).collect();
        // Where farmers have gone through country they left to others.
        let mut passed: HashSet<(Cell, u16)> = HashSet::new();
        while let Some(a) = heap.pop() {
            let c = a.cell as usize;
            let (own, there) = (&starts[usize::from(a.people)], s.people[c].map(|p| &starts[usize::from(p)]));
            if s.people[c] == Some(a.people) {
                continue;
            }
            let feeds = |of: &Start| self.feeds(c, of, could(of.technology, a.ago, oldest));
            let barred = if self.sea[c] {
                // Settled peoples keep hunters off their water, and the abler the less able: of any
                // two one gives way, or they would take it from each other for ever.
                let holds = |of: &Start| (of.living != Living::Hunting, could(of.technology, a.ago, oldest));
                // Herds go by land.
                own.living == Living::Herding || there.is_some_and(|p| holds(own) <= holds(p))
            } else {
                feeds(own) < there.map_or(0.0, |p| OUTNUMBERS * feeds(p)).max(needs(own.living))
            };
            // A homeland is its people's whatever it is like.
            if barred && a.from != a.cell {
                // What cannot be lived on or taken now may be when they know more.
                if !self.sea[c] {
                    heap.extend(self.next_try(&a, own, oldest, passed.contains(&(a.cell, a.people))));
                }
                continue;
            }
            let mut via = a.via;
            if a.from != a.cell && there.is_some() && self.poor(c, own, could(own.technology, a.ago, oldest)) {
                heap.extend(self.next_try(&a, own, oldest, true));
                if !passed.insert((a.cell, a.people)) {
                    continue;
                }
            } else {
                if there.is_none_or(|p| p.living != own.living) {
                    s.first[c] = a.ago;
                }
                let joined = match there {
                    Some(p) if !self.sea[c] && p.kind == own.kind => self.joined(&a, feeds(p), feeds(own)),
                    _ => 0.0,
                };
                s.comings.push(Coming { people: a.people, via: a.via, after: s.last[c], joined: joined as f32 });
                via = Some(s.comings.len() as u32 - 1);
                s.last[c] = via;
                s.people[c] = Some(a.people);
                s.years[c] = a.ago;
                s.from[c] = a.from;
            }
            let here = self.grid.center(a.cell);
            for next in self.grid.neighbors(a.cell).iter() {
                let k = next as usize;
                if s.people[k] == Some(a.people) {
                    continue;
                }
                let km = here.angle_to(self.grid.center(next)) * self.radius_km;
                // Wide water waits for the boats that can cross it.
                let sets_out = if self.sea[k] { a.ago.min(oldest * self.boats(k, own.technology)) } else { a.ago };
                if sets_out <= 0.0 {
                    continue;
                }
                let held = !self.sea[k] && s.people[k].is_some_and(|p| starts[usize::from(p)].living != Living::Hunting);
                let pace = self.pace(k, own, &a.knows, could(own.technology, sets_out, oldest));
                let ago = sets_out - km / (pace * if held { TAKING } else { 1.0 });
                if ago <= 0.0 {
                    continue;
                }
                let learned = if self.sea[k] { 0.0 } else { 1.0 - (-(a.ago - ago) / LEARNS_YR).exp() };
                let knows = std::array::from_fn(|i| a.knows[i] + (self.country[k][i] - a.knows[i]) * learned as f32);
                heap.push(Arrival { ago, cell: next, from: a.cell, people: a.people, via, knows });
            }
        }
        for c in (0..n).filter(|&c| self.sea[c]) {
            s.people[c] = None;
            s.first[c] = 0.0;
            s.last[c] = None;
        }
        s
    }
}

impl Settled {
    /// How much of the descent of those on each cell is from the people that set out `start`-th.
    #[must_use]
    pub fn descent(&self, start: u16) -> Vec<f32> {
        let mut of: Vec<f32> = Vec::with_capacity(self.comings.len());
        for k in &self.comings {
            let own = k.via.map_or(f32::from(k.people == start), |v| of[v as usize]);
            let found = k.after.map_or(own, |v| of[v as usize]);
            of.push(own + (found - own) * k.joined);
        }
        self.last.iter().map(|l| l.map_or(0.0, |l| of[l as usize])).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::{AnyGrid, GridSpec};

    const WIDTH: usize = 72;
    const SAVANNA: Country = [3.1, 1.2, 0.4];
    const RAINFOREST: Country = [3.1, 2.8, 2.0];

    /// An even world, all good savanna, for a test to change.
    struct Even {
        grid: AnyGrid,
        sea: Vec<bool>,
        relief_m: Vec<f32>,
        country: Vec<Country>,
        gives: Vec<Gives>,
        shore_km: Vec<f64>,
        going: Vec<f64>,
    }

    impl Even {
        fn new() -> Self {
            let n = WIDTH * WIDTH / 2;
            let grid = GridSpec::Equirect { width: WIDTH as u32, height: WIDTH as u32 / 2 }.build().unwrap();
            Self { grid, sea: vec![false; n], relief_m: vec![0.0; n], country: vec![SAVANNA; n], gives: vec![Gives::even(0.5, 0.5); n], shore_km: vec![0.0; n], going: vec![1.0; n] }
        }

        fn settle(&self, starts: &[Start]) -> Settled {
            Land {
                grid: &self.grid,
                radius_km: 6371.0,
                sea: &self.sea,
                relief_m: &self.relief_m,
                country: &self.country,
                gives: &self.gives,
                steps: &crate::MEANS,
                shore_km: &self.shore_km,
                going: &self.going,
                kinds: &[],
            }
            .settle(starts)
        }
    }

    /// The cell on the row just north of the equator, `x` cells east of the west edge.
    fn at(x: usize) -> usize {
        (WIDTH / 4 - 1) * WIDTH + x
    }

    fn start(x: usize, years: f64, technology: f64) -> Start {
        Start { cell: at(x) as Cell, years, technology, living: Living::Farming, kind: None }
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-002"))]
    fn peoples_go_faster_through_country_like_their_own() {
        let mut w = Even::new();
        // Rainforest to the east, savanna to the west, mountains beyond it.
        for c in 0..w.country.len() {
            match c % WIDTH {
                38.. => w.country[c] = RAINFOREST,
                20..26 => w.relief_m[c] = 1200.0,
                _ => {}
            }
        }
        let s = w.settle(&[start(36, 10_000.0, 3.0)]);
        let took = |x: usize| 10_000.0 - s.years[at(x)];
        let (savanna, forest) = (took(28), took(44));
        assert!((2500.0..4500.0).contains(&savanna), "4400 km of its own country at 1.3 km a year: {savanna}");
        assert!(forest > savanna + 300.0, "as far through forest takes longer: {forest}");
        assert!((took(24) - took(25)) > 3.0 * (took(28) - took(29)), "a range is slow");
        assert_eq!(s.people[at(36)], Some(0));
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-003"))]
    fn seas_are_crossed_when_boats_are_good_enough() {
        let mut w = Even::new();
        // One continent from 10 to 29, another from 33: a strait of three cells, 1700 km.
        for c in 0..w.sea.len() {
            let x = c % WIDTH;
            w.sea[c] = !(10..30).contains(&x) && !(33..50).contains(&x);
            w.shore_km[c] = if (30..33).contains(&x) {
                850.0
            } else if w.sea[c] {
                9000.0
            } else {
                0.0
            };
        }
        let reached = |technology| w.settle(&[start(27, 10_000.0, technology)]).first[at(35)] > 0.0;
        assert!(!reached(2.0) && reached(4.0), "ancient boats do not, industrial ships do");
        assert!(w.settle(&[start(27, 10_000.0, 4.0)]).people[at(31)].is_none(), "nobody lives at sea");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-003"))]
    fn hunters_who_meet_at_sea_settle_who_has_it() {
        let mut w = Even::new();
        // Two peoples of hunters, each on an island in a wide water all of which boats can cross.
        for c in 0..w.sea.len() {
            w.sea[c] = c != at(20) && c != at(40);
            w.shore_km[c] = 40.0;
        }
        let hunters = |x, technology| Start { living: Living::Hunting, ..start(x, 120_000.0, technology) };
        // Were each to take the water back from the other, this would not end.
        for abler in [2.0, 2.5] {
            let s = w.settle(&[hunters(20, 2.0), hunters(40, abler)]);
            assert_eq!((s.people[at(20)], s.people[at(40)]), (Some(0), Some(1)));
        }
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-004"))]
    fn an_abler_people_takes_the_good_land() {
        let mut w = Even::new();
        // From 40 east the ground is pasture, which a better plough does not help.
        for c in (0..w.sea.len()).filter(|c| c % WIDTH >= 40) {
            w.gives[c] = Gives::even(0.0, 1.0);
        }
        let s = w.settle(&[start(34, 12_000.0, 2.0), start(26, 6000.0, 3.0)]);
        assert_eq!(s.people[at(30)], Some(1), "land the first had long held");
        assert_eq!(s.people[at(41)], Some(0), "but not the pasture beyond");
        assert!(s.first[at(30)] > s.years[at(30)], "people have been there since the first");
        let alike = w.settle(&[start(34, 12_000.0, 3.0), start(26, 6000.0, 3.0)]);
        assert_eq!(alike.people[at(30)], Some(0), "no one gives way to their equals");
    }

    /// Farmers who set out through the land of `found`, and how much of their descent is theirs at
    /// `km` from home, on a grid `fine` times finer.
    fn joined(found: Living, km: f64, fine: usize) -> f64 {
        let n = fine * WIDTH;
        let grid = GridSpec::Equirect { width: n as u32, height: n as u32 / 2 }.build().unwrap();
        let cells = n * n / 2;
        let land = Land {
            grid: &grid,
            radius_km: 6371.0,
            sea: &vec![false; cells],
            relief_m: &vec![0.0; cells],
            country: &vec![SAVANNA; cells],
            gives: &vec![Gives::even(0.5, 0.5); cells],
            steps: &crate::MEANS,
            shore_km: &vec![0.0; cells],
            going: &vec![1.0; cells],
            kinds: &[],
        };
        let at = |lon: f64| grid.locate(geoforge_core::geom::UnitVec3::from_lat_lon(1.0, lon));
        let before = Start { cell: at(90.0), years: 60_000.0, technology: 1.0, living: found, kind: None };
        let s = land.settle(&[before, Start { cell: at(0.0), ..start(0, 9000.0, 3.0) }]);
        let there = at(km / 111.2) as usize;
        assert_eq!(s.people[there], Some(1), "the farmers have it");
        let (old, new) = (f64::from(s.descent(0)[there]), f64::from(s.descent(1)[there]));
        assert!((old + new - 1.0).abs() < 1e-5, "all descend from one or the other");
        old
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-012"))]
    fn newcomers_marry_those_they_find() {
        let (near, far) = (joined(Living::Hunting, 700.0, 2), joined(Living::Hunting, 2800.0, 2));
        assert!(0.0 < near && near < far && far < 0.8, "more the further they have come: {near} {far}");
        assert!(joined(Living::Farming, 700.0, 2) > 1.5 * near, "more where more lived: {}", joined(Living::Farming, 700.0, 2));
        let finer = joined(Living::Hunting, 2800.0, 4);
        assert!((finer - far).abs() < 0.25 * far, "whatever the grid: {far} {finer}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-008"))]
    fn farmers_herders_and_hunters_each_keep_their_ground() {
        let mut w = Even::new();
        // Farmland to 34, open steppe to 44, then forest, then ice.
        for c in 0..w.sea.len() {
            w.gives[c] = match c % WIDTH {
                20..34 => Gives::even(0.5, 0.5),
                34..44 => Gives::even(0.02, 1.0),
                44..50 => {
                    let mut woods = Gives::even(0.0, 0.2);
                    woods.grass = 0.01;
                    woods
                }
                _ => Gives::even(0.0, 0.0),
            };
        }
        let of = |living, x, years, technology| Start { living, ..start(x, years, technology) };
        let s = w.settle(&[of(Living::Farming, 24, 10_000.0, 3.0), of(Living::Herding, 40, 5000.0, 3.0), of(Living::Hunting, 30, 20_000.0, 1.0)]);
        assert_eq!([26, 32, 37, 42, 47, 55].map(|x| s.people[at(x)]), [Some(0), Some(0), Some(1), Some(1), Some(2), None]);
        assert!(s.first[at(26)] <= 10_000.0, "farmers fill land from when they come, not from when hunters did");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-010"))]
    fn farmers_pass_through_poor_country_and_leave_it_to_others() {
        let mut w = Even::new();
        // Farmland but for a belt from 34 to 37, where a crop hardly grows.
        for c in (0..w.sea.len()).filter(|c| (34..38).contains(&(c % WIDTH))) {
            w.gives[c] = Gives::even(0.1, 1.0);
        }
        let hunters = Start { living: Living::Hunting, ..start(36, 20_000.0, 1.0) };
        let s = w.settle(&[start(26, 10_000.0, 3.0), hunters]);
        assert_eq!([30, 36, 40].map(|x| s.people[at(x)]), [Some(0), Some(1), Some(0)], "beyond it they farm again");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-CULTURES-011"))]
    fn herds_go_by_land() {
        let mut w = Even::new();
        // Two lands with a strait of one cell between, open to the west only over the far side.
        for c in 0..w.sea.len() {
            let x = c % WIDTH;
            w.sea[c] = !(20..30).contains(&x) && !(31..41).contains(&x);
        }
        let reached = |living| w.settle(&[Start { living, ..start(25, 10_000.0, 3.0) }]).people[at(35)].is_some();
        assert!(reached(Living::Farming) && !reached(Living::Herding));
    }
}
