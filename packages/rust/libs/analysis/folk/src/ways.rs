//! Ways of life: what a people is, told from how it lives and the land it lives on.
//!
//! Nothing here is stored. A culture that says what its way is, because a universe's file or a
//! hand gave it one, is believed.

use crate::Folk;
use geoforge_analysis::ground::{self, Ground};
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::seed::{Seed, unit};
use geoforge_products::Products;
use geoforge_products::surface::Living;
use std::collections::{BTreeMap, VecDeque};

/// The products ways of life are worked out from.
pub const READS: [ProductId; 16] = {
    let mut all = [ProductId::Cultures; 16];
    let mut i = 0;
    while i < ground::READS.len() {
        all[i] = ground::READS[i];
        i += 1;
    }
    all[15] = ProductId::Population;
    all
};

/// A way of life there is among humans.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Way {
    FieldLords,
    River,
    Woodland,
    HillClans,
    JungleGardeners,
    Nomads,
    HighlandHerders,
    SavannaCattle,
    Mariners,
    IslandVoyagers,
    Fishers,
    Desert,
    Hunters,
}

impl Way {
    pub const ALL: [Self; 13] = [
        Self::FieldLords,
        Self::River,
        Self::Woodland,
        Self::HillClans,
        Self::JungleGardeners,
        Self::Nomads,
        Self::HighlandHerders,
        Self::SavannaCattle,
        Self::Mariners,
        Self::IslandVoyagers,
        Self::Fishers,
        Self::Desert,
        Self::Hunters,
    ];

    /// The one of this name or code.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        let code = code(name);
        Self::ALL.into_iter().find(|w| w.info().0 == code || code == self::code(w.info().1))
    }

    /// Its code, its name and its colour on a map.
    #[must_use]
    pub fn info(self) -> (&'static str, &'static str, [u8; 3]) {
        match self {
            Self::FieldLords => ("field_lords", "Field lords", [226, 196, 92]),
            Self::River => ("river", "River people", [64, 132, 196]),
            Self::Woodland => ("woodland", "Woodland people", [62, 124, 72]),
            Self::HillClans => ("hill_clans", "Hill clans", [140, 104, 84]),
            Self::JungleGardeners => ("jungle_gardeners", "Jungle gardeners", [26, 88, 60]),
            Self::Nomads => ("nomads", "Nomads", [176, 198, 120]),
            Self::HighlandHerders => ("highland_herders", "Highland herders", [150, 130, 176]),
            Self::SavannaCattle => ("savanna_cattle", "Savanna cattle people", [214, 140, 60]),
            Self::Mariners => ("mariners", "Mariners", [36, 76, 128]),
            Self::IslandVoyagers => ("island_voyagers", "Island voyagers", [68, 184, 186]),
            Self::Fishers => ("fishers", "Fishers", [122, 176, 214]),
            Self::Desert => ("desert", "Desert people", [232, 214, 172]),
            Self::Hunters => ("hunters", "Hunters", [170, 72, 62]),
        }
    }
}

/// The land a people lives on: the mean of where its people are.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Land {
    pub people_km2: f64,
    /// The year's mean, °C, and its rain, mm.
    pub temperature_c: f64,
    pub rain_mm: f64,
    pub height_m: f64,
    /// How rough it is: the relief within 20 km.
    pub relief_m: f64,
    /// The shares that live by the sea, by a great lake, by a great river, and on islands.
    pub by_sea: f64,
    pub by_lake: f64,
    pub by_river: f64,
    pub on_islands: f64,
    /// The share in each biome.
    pub biomes: BTreeMap<String, f64>,
}

impl Land {
    fn share(&self, biomes: &[&str]) -> f64 {
        biomes.iter().filter_map(|&b| self.biomes.get(b)).sum()
    }

    /// The biome most of them live in.
    #[must_use]
    pub fn biome(&self) -> Option<&str> {
        self.biomes.iter().max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0))).map(|b| b.0.as_str())
    }

    /// The way of life of a people living so on it.
    #[must_use]
    pub fn way(&self, living: Living) -> Way {
        let high = self.height_m > HIGH_M || (self.relief_m > 700.0 && self.temperature_c > 0.0);
        match living {
            _ if self.on_islands > 0.6 => Way::IslandVoyagers,
            Living::Farming => self.farmers(),
            Living::Hunting if self.by_sea > 0.2 || self.by_lake + self.by_river > 0.5 => Way::Fishers,
            Living::Hunting => Way::Hunters,
            Living::Herding if self.dry() => Way::Desert,
            Living::Herding if self.hot() && self.height_m <= HIGH_M => Way::SavannaCattle,
            Living::Herding if high => Way::HighlandHerders,
            Living::Herding => Way::Nomads,
        }
    }

    fn farmers(&self) -> Way {
        // Many people clear the woods and plough the grass.
        let few = self.people_km2 < CROWDED;
        if few && self.height_m > HIGH_M {
            Way::HighlandHerders
        } else if self.by_river > 0.5 && (self.dry() || self.by_sea <= 0.3) {
            // In a dry land only its river feeds many, by the sea or not.
            Way::River
        } else if self.by_sea > 0.3 {
            Way::Mariners
        } else if self.hot() && few && self.share(&WOODS) > 0.5 {
            Way::JungleGardeners
        } else if self.relief_m > 500.0 || (self.temperature_c < 5.0 && self.relief_m > 150.0) {
            Way::HillClans
        } else if self.dry() {
            Way::Desert
        } else if self.hot() && few {
            Way::SavannaCattle
        } else if few && self.share(&WOODS) > 0.8 {
            Way::Woodland
        } else {
            Way::FieldLords
        }
    }

    fn hot(&self) -> bool {
        self.temperature_c > 17.0
    }

    fn dry(&self) -> bool {
        self.hot() && self.rain_mm < 100.0 + 15.0 * self.temperature_c
    }
}

const WOODS: [&str; 5] = ["boreal_forest", "temperate_rainforest", "temperate_deciduous_forest", "tropical_seasonal_forest", "tropical_rainforest"];
/// So many people to a km² leave little wild land, and land so high is the herders'.
const CROWDED: f64 = 5.0;
const HIGH_M: f64 = 2300.0;

/// The sea is near within so many km, and a great river or lake: two days' walk.
const NEAR_KM: f64 = 60.0;
/// A river of so many m³/s is great, and a lake of so many km²; less land than this is an island.
const GREAT_RIVER_M3_S: f64 = 2000.0;
const GREAT_LAKE_KM2: f64 = 6000.0;
const ISLAND_KM2: f64 = 200_000.0;
/// Land where nobody lives counts as this many people to a km².
const EMPTY: f64 = 0.001;

/// What lands are to those who live on them.
pub struct Lands<'a> {
    ground: &'a Ground<'a>,
    people: &'a [f32],
    by: [Vec<bool>; 3],
    island: Vec<bool>,
}

impl<'a> Lands<'a> {
    /// `None` without rivers or people.
    #[must_use]
    pub fn of(p: &'a Products, ground: &'a Ground<'a>) -> Option<Self> {
        let g = ground.grid;
        let mut great = vec![false; g.len()];
        p.rivers()?.nodes.rows.values().filter(|n| n.discharge_m3_s >= GREAT_RIVER_M3_S).for_each(|n| great[n.cell as usize] = true);
        let of_size = |within: &dyn Fn(usize) -> bool, wanted: &dyn Fn(f64) -> bool| {
            let mut out = vec![false; g.len()];
            bodies(ground, within).into_iter().filter(|(km2, _)| wanted(*km2)).for_each(|(_, cells)| cells.into_iter().for_each(|c| out[c as usize] = true));
            out
        };
        let lakes = of_size(&|c| ground.biome[c] == "lake", &|km2| km2 >= GREAT_LAKE_KM2);
        let near = |of: &[bool]| {
            let from = g.cells().filter(|&c| of[c as usize]);
            within(g, from, NEAR_KM / ground.radius_km).into_iter().map(|f| f.is_some()).collect::<Vec<bool>>()
        };
        Some(Self { ground, people: &p.population()?.values, by: [near(&ground.sea), near(&lakes), near(&great)], island: of_size(&|c| !ground.sea[c], &|km2| km2 < ISLAND_KM2) })
    }

    /// The mean of those of `cells` that are land, by who lives there.
    #[must_use]
    pub fn mean(&self, cells: impl Iterator<Item = Cell>) -> Land {
        let (g, mut land, mut all, mut km2) = (self.ground, Land::default(), 0.0, 0.0);
        for c in cells.map(|c| c as usize).filter(|&c| !g.sea[c]) {
            let w = (f64::from(self.people[c]) + EMPTY) * g.area_km2(c);
            all += w;
            km2 += g.area_km2(c);
            let Land { temperature_c, rain_mm, height_m, relief_m, by_sea, by_lake, by_river, on_islands, biomes, .. } = &mut land;
            let is = |b: &[bool]| f64::from(u8::from(b[c]));
            let [sea, lake, river] = &self.by;
            let here = [f64::from(g.temperature[c]), f64::from(g.precipitation[c]), g.elevation[c], f64::from(g.relief[c]), is(sea), is(lake), is(river), is(&self.island)];
            for (sum, v) in [temperature_c, rain_mm, height_m, relief_m, by_sea, by_lake, by_river, on_islands].into_iter().zip(here) {
                *sum += w * v;
            }
            *biomes.entry(g.biome[c].to_string()).or_default() += w;
        }
        let Land { temperature_c, rain_mm, height_m, relief_m, by_sea, by_lake, by_river, on_islands, biomes, .. } = &mut land;
        [temperature_c, rain_mm, height_m, relief_m, by_sea, by_lake, by_river, on_islands].into_iter().chain(biomes.values_mut()).for_each(|v| *v /= f64::max(all, f64::MIN_POSITIVE));
        land.people_km2 = all / f64::max(km2, f64::MIN_POSITIVE);
        land
    }
}

/// The stretches of cells `within` passes that hang together, and the area of each, km².
fn bodies(g: &Ground<'_>, within: &dyn Fn(usize) -> bool) -> Vec<(f64, Vec<Cell>)> {
    let mut seen = vec![false; g.len()];
    let mut out = Vec::new();
    for start in g.grid.cells() {
        if seen[start as usize] || !within(start as usize) {
            continue;
        }
        seen[start as usize] = true;
        let (mut cells, mut next) = (vec![start], 0);
        while let Some(&a) = cells.get(next) {
            next += 1;
            for b in g.grid.neighbors(a).iter().filter(|&b| within(b as usize)) {
                if !std::mem::replace(&mut seen[b as usize], true) {
                    cells.push(b);
                }
            }
        }
        out.push((cells.iter().map(|&c| g.area_km2(c as usize)).sum(), cells));
    }
    out
}

/// The cells within `reach` radians of one of `from`, or next to one, each with the one it was reached from.
pub(crate) fn within(grid: &dyn Grid, from: impl Iterator<Item = Cell>, reach: f64) -> Vec<Option<Cell>> {
    let mut by: Vec<Option<Cell>> = vec![None; grid.len()];
    let mut next: VecDeque<Cell> = from.collect();
    next.iter().for_each(|&c| by[c as usize] = Some(c));
    while let Some(a) = next.pop_front() {
        let Some(start) = by[a as usize] else { continue };
        for b in grid.neighbors(a).iter() {
            if by[b as usize].is_none() && (a == start || grid.center(start).angle_to(grid.center(b)) <= reach) {
                by[b as usize] = Some(start);
                next.push_back(b);
            }
        }
    }
    by
}

/// A way of life as a map tells it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Told {
    pub code: String,
    pub name: String,
    pub color: [u8; 3],
}

/// The way of life of each culture of a world.
pub struct Ways {
    told: Vec<Told>,
    /// Each culture's, in `told`, and its land.
    of: BTreeMap<Key, (usize, Land)>,
}

impl Ways {
    /// `None` without rivers or people.
    #[must_use]
    pub fn of(p: &Products, ground: &Ground<'_>, folk: &Folk<'_>) -> Option<Self> {
        let lands = Lands::of(p, ground)?;
        let mut told: Vec<Told> = Way::ALL.iter().map(|w| w.info()).map(|(code, name, color)| Told { code: code.into(), name: name.into(), color }).collect();
        let mut cells: BTreeMap<Key, Vec<Cell>> = BTreeMap::new();
        ground.grid.cells().filter_map(|c| Some((folk.culture_of(c)?, c))).for_each(|(k, c)| cells.entry(k).or_default().push(c));
        let mut of = BTreeMap::new();
        for (key, cells) in cells {
            let Some(row) = folk.culture(key) else { continue };
            let land = lands.mean(cells.into_iter());
            let given = row.way.as_deref().map(|name| Way::named(name).map_or_else(|| own(name), |w| told[w as usize].clone()));
            let way = given.unwrap_or_else(|| told[land.way(row.living) as usize].clone());
            let at = told.iter().position(|t| t.code == way.code).unwrap_or_else(|| {
                told.push(way);
                told.len() - 1
            });
            of.insert(key, (at, land));
        }
        Some(Self { told, of })
    }

    /// Every way there is: humans' and then those given by name.
    #[must_use]
    pub fn all(&self) -> &[Told] {
        &self.told
    }

    /// The way of life of culture `k`, and the land it lives on.
    #[must_use]
    pub fn way(&self, k: Key) -> Option<(&Told, &Land)> {
        self.of.get(&k).map(|(at, land)| (&self.told[*at], land))
    }

    /// The way of life on each cell, an index into [`all`](Self::all); `None` where nobody's land is.
    #[must_use]
    pub fn over(&self, folk: &Folk<'_>, grid: &dyn Grid) -> Vec<Option<usize>> {
        grid.cells().map(|c| Some(self.of.get(&folk.culture_of(c)?)?.0)).collect()
    }
}

/// A way of life that is none of humans', in a colour of its own.
fn own(name: &str) -> Told {
    let seed = Seed(0).child(name.as_bytes());
    let color = [b"red".as_slice(), b"green", b"blue"].map(|k| (64.0 + 160.0 * unit(seed.child(k))) as u8);
    Told { code: code(name), name: name.into(), color }
}

/// `Deep holds` as `deep_holds`.
fn code(name: &str) -> String {
    name.trim().to_lowercase().replace([' ', '-'], "_")
}
