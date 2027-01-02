//! Where herders take their beasts through the year: to summer grazing and back to winter's.
//!
//! Nothing here is stored: it follows from who lives where and the climate there.

use crate::land::months;
use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::timber;
use geoforge_core::Error;
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_products::Products;
use geoforge_products::surface::{Living, Season};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// The products herds are worked out from: the ground's and who lives there.
pub const READS: [ProductId; 16] = [
    ProductId::Provinces,
    ProductId::Lithology,
    ProductId::RockAge,
    ProductId::ThermotectonicAge,
    ProductId::Elevation,
    ProductId::Relief,
    ProductId::Temperature,
    ProductId::TemperatureRange,
    ProductId::Precipitation,
    ProductId::PrecipitationWarmShare,
    ProductId::Rivers,
    ProductId::Lakes,
    ProductId::Watersheds,
    ProductId::Biome,
    ProductId::Cultures,
    ProductId::Population,
];

/// How much of what grew in one half of the year is left to graze in the other.
const CURED: f64 = 0.35;
/// The winter's snow that keeps beasts from most of the grass under it, mm of water.
const SNOW_MM: f64 = 80.0;
/// A month's rain falls as snow below the first and as rain above the second, °C.
const SNOWS_C: (f64, f64) = (1.0, -3.0);
/// Winters colder than the first wear beasts down, most of them by the second below it, °C.
const COLD_C: (f64, f64) = (-15.0, 12.0);
/// Summers hotter than the first do, likewise.
const HOT_C: (f64, f64) = (24.0, 8.0);
/// How much of the grass full woods take away. In a frost they shelter as much as they take.
const SHADE: f64 = 0.5;
/// The least grazing that counts for anything, of the best.
const LEAST: f64 = 0.003;
/// The furthest herders go between summer and winter, km, and the way that must make grazing
/// e times better.
pub const FURTHEST_KM: f64 = 300.0;
const WORTH_KM: f64 = 150.0;
/// How much better, as a logarithm, grazing must be elsewhere after the way there to leave for it.
const WORTH_LEAVING: f64 = 0.2;
/// Nearer than this they do as well by moving camp near by, km.
const NEAREST_KM: f64 = 40.0;
/// How much more summer rain is worth following into a hotter summer.
const RAINS: f64 = 1.2;
/// The warmer and the colder months; the warmest comes first in a year.
const HALVES: [[usize; 6]; 2] = [[9, 10, 11, 0, 1, 2], [3, 4, 5, 6, 7, 8]];

/// What a land can be to herders, by when they are there.
pub const CLASSES: [Option<Season>; 4] = [Some(Season::Summer), Some(Season::Winter), Some(Season::AllYear), None];

/// A class's code, name and colour on a map.
#[must_use]
pub fn class(s: Option<Season>) -> (&'static str, &'static str, [u8; 3]) {
    match s {
        Some(Season::Summer) => ("summer", "Summer grazing", [226, 148, 40]),
        Some(Season::Winter) => ("winter", "Winter grazing", [58, 108, 186]),
        Some(Season::AllYear) => ("all_year", "Grazed all year, camps moving near by", [92, 166, 104]),
        None => ("none", "No herders", [232, 230, 220]),
    }
}

/// A herding people's year, from where they live.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Journey {
    /// When they are there.
    pub here: Season,
    /// Where they are the rest of the year, and how far off, km.
    pub to: Cell,
    pub km: f64,
}

/// A world's herding country.
pub struct Herds {
    /// Whose herding country each cell is.
    owners: Vec<Option<Key>>,
    /// Where its herders go, if they leave it for half the year.
    journeys: Vec<Option<Journey>>,
}

impl Herds {
    /// The herding country of a world: none of it if its people have no cultures.
    ///
    /// # Errors
    /// If the world has no people or climate yet.
    pub fn of(p: &Products, ground: &Ground<'_>) -> Result<Self, Error> {
        let cultures = p.cultures();
        let people = p.population().ok_or(Error::MissingInput(ProductId::Population))?;
        let warm_share = p.precipitation_warm_share().ok_or(Error::MissingInput(ProductId::PrecipitationWarmShare))?;
        let owner = |c: usize| {
            let (key, culture) = cultures.and_then(|p| Some((p.owner_of(c as Cell)?, p.row_at(c as Cell)?)))?;
            (people.values[c] > 0.0 && !ground.sea[c] && culture.living == Living::Herding).then_some(key)
        };
        let owners: Vec<Option<Key>> = (0..ground.sea.len()).map(owner).collect();
        let grazing: Vec<[f64; 2]> = owners.par_iter().enumerate().map(|(c, o)| o.map_or([0.0; 2], |_| grazing(ground, c, f64::from(warm_share.values[c])))).collect();
        let summers: Vec<[f64; 2]> = owners.par_iter().enumerate().map(|(c, o)| o.map_or([0.0; 2], |_| summer(ground, c, f64::from(warm_share.values[c])))).collect();
        let (summer, winter) = rayon::join(|| best(ground, &owners, &|c| grazing[c][0]), || best(ground, &owners, &|c| grazing[c][1]));
        let journey = |c: usize| {
            // Those who leave for summer grazing are here in winter.
            let ways = [(&summer, 0, Season::Winter), (&winter, 1, Season::Summer)];
            let gains = ways.map(|(best, half, here)| (best[c].worth - grazing[c][half], Journey { here, to: best[c].to, km: best[c].km }));
            // Summer is spent where it is cooler, or where the rains are.
            let sound = |j: &Journey| {
                let (s, w) = if j.here == Season::Summer { (c, j.to as usize) } else { (j.to as usize, c) };
                j.km >= NEAREST_KM && (summers[s][0] <= summers[w][0] || summers[s][1] >= RAINS * summers[w][1])
            };
            let (_, j) = gains.into_iter().filter(|(gain, j)| *gain > WORTH_LEAVING && sound(j)).max_by(|a, b| a.0.total_cmp(&b.0))?;
            owners[c].map(|_| j)
        };
        let journeys = (0..owners.len()).map(journey).collect();
        Ok(Self { owners, journeys })
    }

    /// Whether herders live at `c`.
    #[must_use]
    pub fn live_at(&self, c: Cell) -> bool {
        self.owners[c as usize].is_some()
    }

    /// Where the herders of `c` go for half the year: the best of their people's country within
    /// reach across it. `None` if nobody herds there, or they do as well by moving about near by.
    #[must_use]
    pub fn journey(&self, c: Cell) -> Option<Journey> {
        self.journeys[c as usize]
    }

    /// When herders are at each cell, their own and those who come from elsewhere: `None` where
    /// there are none. Those who make no journey are there all year, moving about near by.
    #[must_use]
    pub fn seasons(&self) -> Vec<Option<Season>> {
        let mut out: Vec<Option<Season>> = self.journeys.iter().zip(&self.owners).map(|(j, o)| o.map(|_| j.map_or(Season::AllYear, |j| j.here))).collect();
        for j in self.journeys.iter().flatten() {
            let there = &mut out[j.to as usize];
            if *there != Some(j.here.other()) {
                *there = Some(Season::AllYear);
            }
        }
        out
    }

    /// What each cell of land is to herders; nothing at sea.
    #[must_use]
    pub fn over(&self, ground: &Ground<'_>) -> Vec<Option<Option<Season>>> {
        self.seasons().into_iter().zip(&ground.sea).map(|(s, sea)| (!sea).then_some(s)).collect()
    }
}

/// The best grazing in reach of a cell: what it is worth after the way there, and where.
#[derive(Clone, Copy)]
struct Best {
    worth: f64,
    to: Cell,
    km: f64,
}

/// The best of `grazing` in reach of each cell, over the country of its own people: word of each
/// good place spreads from it, worth less the further it goes.
fn best(g: &Ground<'_>, owners: &[Option<Key>], grazing: &dyn Fn(usize) -> f64) -> Vec<Best> {
    let mut all: Vec<Best> = (0..owners.len()).map(|c| Best { worth: grazing(c), to: c as Cell, km: 0.0 }).collect();
    // The best worth first, in whole billionths, which have an order.
    let order = |worth: f64| (worth * 1e9).round() as i64;
    let mut heap: BinaryHeap<(i64, Reverse<Cell>)> = all.iter().zip(owners).filter(|(_, o)| o.is_some()).map(|(b, _)| (order(b.worth), Reverse(b.to))).collect();
    while let Some((was, Reverse(c))) = heap.pop() {
        let Best { worth, to, km } = all[c as usize];
        if was < order(worth) {
            continue;
        }
        let at = g.grid.center(c);
        for n in g.grid.neighbors(c).iter().filter(|&n| owners[n as usize] == owners[c as usize]) {
            let step = at.angle_to(g.grid.center(n)) * g.radius_km;
            let told = Best { worth: worth - step / WORTH_KM, to, km: km + step };
            if told.km <= FURTHEST_KM && told.worth > all[n as usize].worth {
                all[n as usize] = told;
                heap.push((order(told.worth), Reverse(n)));
            }
        }
    }
    all
}

/// How warm the warmer half of the year is at `c`, °C, and the rain that falls in it, mm a month.
fn summer(g: &Ground, c: usize, warm_share: f64) -> [f64; 2] {
    let year = months(f64::from(g.temperature[c]), f64::from(g.temperature_range[c]), f64::from(g.precipitation[c]), warm_share);
    [&year.warmth_c, &year.rain_mm].map(|of| HALVES[0].iter().map(|&m| of[m]).sum::<f64>() / 6.0)
}

/// The logarithm of what beasts find at `c` in summer and in winter.
#[must_use]
pub fn grazing(g: &Ground, c: usize, warm_share: f64) -> [f64; 2] {
    let year = months(f64::from(g.temperature[c]), f64::from(g.temperature_range[c]), f64::from(g.precipitation[c]), warm_share);
    let [warm, cold] = HALVES;
    let mean = |of: &[f64; 12], half: [usize; 6]| half.iter().map(|&m| of[m]).sum::<f64>() / 6.0;
    let (grows, left) = (mean(&year.rainfed, warm), mean(&year.rainfed, cold));
    let (summer_c, winter_c) = (mean(&year.warmth_c, warm), mean(&year.warmth_c, cold));
    let snows = |t: f64| ((SNOWS_C.0 - t) / (SNOWS_C.0 - SNOWS_C.1)).clamp(0.0, 1.0);
    let snow: f64 = cold.iter().map(|&m| year.rain_mm[m] * snows(year.warmth_c[m])).sum();
    let past = |over: f64, by: f64| (-over.max(0.0) / by).exp();
    let open = 1.0 - SHADE * timber(g, c).unwrap_or(0.0);
    let summer = (grows + CURED * left) * past(summer_c - HOT_C.0, HOT_C.1) * open;
    let winter = (left + CURED * grows) * past(snow, SNOW_MM) * past(COLD_C.0 - winter_c, COLD_C.1) * if winter_c < 0.0 { 1.0 } else { open };
    [summer, winter].map(|x| (x + LEAST).ln())
}
