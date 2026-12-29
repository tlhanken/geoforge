//! What the land about a town makes: the living of its people, and what lies under it.

use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::timber;
use geoforge_core::grid::Cell;
use geoforge_deposits::{Deposit, prospectivity};
use geoforge_people::land::Gives;
use geoforge_people::technology::Means;
use rayon::prelude::*;

/// The goods a country lives by, before what is dug: their names.
const LIVING: [&str; 4] = ["grain", "livestock", "timber", "fish"];
/// What makes a place known for one good over another it makes as much more of than most: what
/// people carry far, and pay for.
const RENOWN: [(&str, f64); 10] =
    [("gold", 1.3), ("timber", 0.7), ("fish", 0.8), ("coal", 0.5), ("peat", 0.25), ("toolstone", 0.25), ("saltpeter", 0.3), ("sulfur", 0.4), ("diamonds", 0.7), ("gemstones", 0.8)];
/// Making more than this many times the world's share a head makes a place no better known.
const PLENTY: f64 = 8.0;
/// A giant deposit counts as this many common ones.
const GIANT: f64 = 50.0;
/// A place is known for what it makes this many times as much of a head as the world does.
const KNOWN_FOR: f64 = 1.5;
/// At most this many goods are told of a place.
const TOLD: usize = 3;

/// How much each cell makes of each good, in units of its own.
pub struct Goods {
    names: Vec<&'static str>,
    made: Vec<Vec<f32>>,
    /// The people each cell's fields could feed, whoever is there.
    feeds: Vec<f32>,
}

/// What [`Goods`] is worked out from.
pub struct Country<'a> {
    pub ground: &'a Ground<'a>,
    pub gives: &'a [Gives],
    pub people: &'a [f32],
    /// What the people of each cell can do.
    pub means: &'a (dyn Fn(usize) -> Means + Sync),
    pub technology: &'a [f32],
    /// Giant deposits: the kind and the cell.
    pub giants: &'a [(Deposit, Cell)],
}

impl Goods {
    #[must_use]
    pub fn new(at: &Country<'_>) -> Self {
        let g = at.ground;
        let peopled = |c: usize| at.people[c] > 0.0;
        let all = |f: &(dyn Fn(usize) -> f64 + Sync)| (0..g.len()).into_par_iter().map(|c| if peopled(c) { (f(c) * g.area_km2(c)) as f32 } else { 0.0 }).collect::<Vec<f32>>();
        let mut made = vec![
            all(&|c| at.gives[c].fields(&(at.means)(c)).min(f64::from(at.people[c]))),
            all(&|c| (at.means)(c).herds * at.gives[c].grass),
            all(&|c| timber(g, c).unwrap_or(0.0)),
            all(&|c| g.grid.neighbors(c as Cell).iter().filter(|&n| g.sea[n as usize] || g.biome[n as usize] == "lake").count() as f64),
        ];
        let mut names = LIVING.to_vec();
        for kind in Deposit::ALL {
            let known = |c: usize| f64::from(at.technology[c]) + 0.5 >= kind.known_from();
            let likely = prospectivity(g, kind);
            let mut dug = all(&|c| if known(c) { likely[c] } else { 0.0 });
            for &(_, c) in at.giants.iter().filter(|d| d.0 == kind) {
                if known(c as usize) {
                    // Prospectivity is deposits on 10,000 km².
                    dug[c as usize] += (GIANT * 1e4) as f32;
                }
            }
            names.push(kind.slug());
            made.push(dug);
        }
        let feeds = all(&|c| at.gives[c].fields(&(at.means)(c)));
        Self { names, made, feeds }
    }

    /// The names of the goods.
    #[must_use]
    pub fn names(&self) -> &[&'static str] {
        &self.names
    }

    /// How many times over each place's country makes what its `heads` need of a good: as much bread as
    /// they eat, and of the rest as much as people have the world over. `place` tells whose land
    /// each cell is.
    #[must_use]
    pub fn balance(&self, good: usize, place: &[Option<u32>], heads: &[f64]) -> Vec<f64> {
        let made = if good == 0 { &self.feeds } else { &self.made[good] };
        let mut here = vec![0.0; heads.len()];
        for (p, &m) in place.iter().zip(made) {
            if let Some(p) = p {
                here[*p as usize] += f64::from(m);
            }
        }
        let each = if good == 0 { 1.0 } else { here.iter().sum::<f64>() / heads.iter().sum::<f64>().max(1.0) };
        if each <= 0.0 {
            return vec![1.0; heads.len()];
        }
        here.iter().zip(heads).map(|(h, n)| h / (each * n).max(1e-9)).collect()
    }

    /// What each of `places` is known for, the most outstanding first: the goods its land makes
    /// far more of a head than the whole world does, or else the one it makes most so. `place`
    /// tells whose land each cell is.
    #[must_use]
    pub fn known_for(&self, place: &[Option<u32>], people: &[f64], places: usize) -> Vec<Vec<String>> {
        let everyone: f64 = people.iter().sum();
        let mut heads = vec![0.0; places];
        for (p, n) in place.iter().zip(people) {
            if let Some(p) = p {
                heads[*p as usize] += n;
            }
        }
        let mut ranked: Vec<Vec<(f64, f64, usize)>> = vec![Vec::new(); places];
        for (good, made) in self.made.iter().enumerate() {
            let world: f64 = made.iter().map(|&m| f64::from(m)).sum::<f64>() / everyone.max(1.0);
            if world <= 0.0 {
                continue;
            }
            let renown = RENOWN.iter().find(|r| r.0 == self.names[good]).map_or(1.0, |r| r.1);
            let mut here = vec![0.0; places];
            for (p, &m) in place.iter().zip(made) {
                if let Some(p) = p {
                    here[*p as usize] += f64::from(m);
                }
            }
            for (i, h) in here.into_iter().enumerate().filter(|(_, h)| *h > 0.0) {
                let times = h / heads[i].max(1.0) / world;
                if times >= KNOWN_FOR || good < LIVING.len() {
                    ranked[i].push((times.min(PLENTY) * renown, times, good));
                }
            }
        }
        ranked
            .into_iter()
            .map(|mut r| {
                r.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.2.cmp(&b.2)));
                let many = r.iter().take(TOLD).filter(|g| g.1 >= KNOWN_FOR).count().max(1);
                r.iter().take(many).map(|&(_, _, good)| self.names[good].to_owned()).collect()
            })
            .collect()
    }
}
