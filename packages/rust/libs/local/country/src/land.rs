//! What the land is put to: each place's fields on the best ground nearest it, meadow by the
//! water, grazing beyond, and woods on what is furthest and steepest.

use crate::here::Here;
use crate::places::{Kind, Spot, round};
use geoforge_biomes::Earth;
use geoforge_core::grid::Cell;
use geoforge_core::product::ProductId;
use geoforge_local_marks::{Ground, Hand};
use geoforge_local_terrain::guide::Guide;
use geoforge_local_terrain::reach::Reach;
use geoforge_local_terrain::{Terrain, Water};
use geoforge_people::land::season;
use geoforge_products::surface::Living;
use geoforge_surface_common::noise::TerrainNoise;
use std::collections::HashMap;

/// The share of a full country under the plough: England's in 1300, fallow and all, was 36%.
const PLOUGHED: f64 = 0.36;
/// The most of a place's land its fields may take.
const MOST_FIELDS: f64 = 0.62;
/// Nobody farms further than this from home, km of level ground, nor steeper.
const FARMS_KM: f64 = 6.0;
const TOO_STEEP: f32 = 0.22;
/// A place's land reaches at most this far; a camp's herds further.
const LAND_KM: f32 = 16.0;
const RANGE_KM: f32 = 25.0;
/// How uneven the going is, and over what distance, km.
const UNEVEN: f64 = 2.2;
const UNEVEN_KM: f64 = 1.6;
/// How far a slope lengthens the way: a rise of one in ten doubles it.
pub const CLIMBS: f64 = 10.0;
/// The least crop, against the country's, that is worth a field.
const WORTH: f64 = 0.25;
/// How much better land draws a field, km of way for the best over the worst.
const GOOD_LAND_KM: f64 = 2.5;
/// How much further a field is worth going to than wet ground by the water, which must be drained, km.
const DRAINED_KM: f64 = 1.8;
/// Patches fields and woods come in, km, and how much they stray by.
const PATCH_KM: f64 = 1.2;
const PATCHES: f64 = 1.6;
const WOODS_KM: f64 = 5.0;
const WOODS: f64 = 12.0;
/// The share of woodland kept where nobody presses on it, and at least, and the people on a
/// square kilometre who fell all but a third of the rest: 15% of England in 1086, 10% in 1300.
const LEAST_WOODS: f64 = 0.1;
const FELLED_AT: f64 = 7.0;
/// People to a square kilometre in a town of 2000, and how the crowding grows with its people.
const IN_TOWN: f64 = 9000.0;
const CROWDS: f64 = 0.17;
/// Dry country is watered from a river this far off, km.
const LED_KM: f32 = 6.0;

/// What a cell is put to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Use {
    /// Left as it grows.
    Wild,
    Field,
    Meadow,
    /// Cleared or open, and grazed.
    Pasture,
    Built,
}

/// The land of a place, km².
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Acres {
    pub fields: f64,
    pub meadow: f64,
    pub pasture: f64,
    pub woods: f64,
}

/// Who has each cell, and what for.
pub struct Land {
    pub uses: Vec<Use>,
    /// The place each cell is nearest to, and the cost of the way there.
    pub nearest: Reach,
    pub acres: Vec<Acres>,
}

/// Put a place's houses down: a town spreads along the level and easy ground from its middle.
fn build(t: &Terrain, p: &Spot, going: &[f32], hand: &Hand, uses: &mut [Use]) {
    let w = &t.window;
    let crowded = IN_TOWN * (p.people / 2000.0).max(0.1).powf(CROWDS);
    let cells = (p.people / crowded / (w.cell_km * w.cell_km)).round() as usize;
    uses[p.cell] = Use::Built;
    if cells < 2 {
        return;
    }
    let mut about: Vec<(f64, usize)> = Vec::new();
    round(t, p.cell, 1.0 + 2.2 * (p.people / crowded / std::f64::consts::PI).sqrt(), |i, km| {
        if t.land(i) && hand.ground(i).is_none() {
            about.push((km * f64::from(going[i]).sqrt() * (1.0 + 12.0 * f64::from(t.slope[i])), i));
        }
    });
    about.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    about.iter().take(cells).for_each(|&(_, i)| uses[i] = Use::Built);
}

/// How hard the going is from field to field, 1 middling: no way runs quite straight.
#[must_use]
pub fn going(here: &Here<'_>, radius_km: f64, t: &Terrain) -> Vec<f32> {
    use rayon::prelude::*;
    let rough = TerrainNoise::new(here.seed.child(b"going").0);
    (0..t.window.len()).into_par_iter().map(|i| (UNEVEN * rough.fbm(t.window.middle(i), radius_km / UNEVEN_KM, 3)).exp() as f32 * if t.wet[i] { 1.5 } else { 1.0 }).collect()
}

/// Whether trees grow there.
#[must_use]
pub fn wooded(e: Earth) -> bool {
    matches!(e, Earth::BorealForest | Earth::TemperateRainforest | Earth::TemperateForest | Earth::TropicalSeasonalForest | Earth::TropicalRainforest)
}

/// Plant the woods set down by hand, of trees that stand the cold there.
pub fn plant(t: &mut Terrain, hand: &Hand) {
    for i in 0..t.window.len() {
        if hand.ground(i) == Some(Ground::Woods) && t.land(i) && !wooded(t.grows[i]) {
            t.grows[i] = match t.warmth[i] {
                w if w < 4.0 => Earth::BorealForest,
                w if w < 20.0 => Earth::TemperateForest,
                _ => Earth::TropicalSeasonalForest,
            };
        }
    }
}

/// What cell `i` is put to by hand, if it is land.
fn set(t: &Terrain, hand: &Hand, i: usize) -> Option<Use> {
    let ground = hand.ground(i).filter(|_| t.land(i))?;
    Some(match ground {
        Ground::Fields => Use::Field,
        Ground::Meadow => Use::Meadow,
        Ground::Pasture => Use::Pasture,
        Ground::Houses => Use::Built,
        Ground::Woods | Ground::Wild | Ground::Made => Use::Wild,
    })
}

/// Put the land of a map to use by its `places`, but for what is set down by `hand`: a place with
/// fields there already breaks fewer elsewhere.
#[must_use]
pub fn put_to_use(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain, places: &[Spot], hand: &Hand) -> Land {
    let w = &t.window;
    let homes: Vec<usize> = places.iter().map(|p| p.cell).collect();
    let going = going(here, guide.radius_km, t);
    let climb = |a: usize, b: usize, km: f64| f64::from(going[b]) * km * (1.0 + CLIMBS * f64::from((t.height[a] - t.height[b]).abs()) / (1000.0 * km));
    let nearest = Reach::from(w, &homes, RANGE_KM, |a, b, km| match t.water[b] {
        Water::Sea | Water::Lake => None,
        Water::River => Some(1.5 + climb(a, b, km) as f32),
        Water::Dry => Some(climb(a, b, km) as f32),
    });
    let mut uses: Vec<Use> = (0..w.len()).map(|i| set(t, hand, i).unwrap_or(Use::Wild)).collect();
    for p in places {
        build(t, p, &going, hand, &mut uses);
    }
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); places.len()];
    for (i, put) in uses.iter().enumerate() {
        let k = nearest.nearest[i] as usize;
        if t.land(i) && *put != Use::Built && k < places.len() && (nearest.cost[i] <= LAND_KM || places[k].kind == Kind::Camp) {
            of[k].push(i);
        }
    }
    let crops = Crops::read(here, guide, t);
    let patches = TerrainNoise::new(here.seed.child(b"patches").0);
    let patch = |i: usize| PATCHES * patches.fbm(w.middle(i), guide.radius_km / PATCH_KM, 3);
    let cell_km2 = w.cell_km * w.cell_km;
    let mut acres = Vec::with_capacity(places.len());
    for (k, mine) in of.iter().enumerate() {
        let far = |i: usize| f64::from(nearest.cost[i]);
        let village = &places[k];
        let mut own = Acres::default();
        let mut left: Vec<usize> = Vec::with_capacity(mine.len());
        if village.living == Living::Farming {
            let quality: HashMap<usize, f64> = mine.iter().map(|&i| (i, crops.at(t, i))).collect();
            let mut best: Vec<(f64, usize)> = mine
                .iter()
                .filter(|&&i| hand.ground(i).is_none() && t.slope[i] <= TOO_STEEP && far(i) <= FARMS_KM && quality[&i] > WORTH)
                .map(|&i| (far(i) - GOOD_LAND_KM * quality[&i].min(1.5) + 8.0 * f64::from(t.slope[i]) + if t.wet[i] { DRAINED_KM } else { 0.0 } + patch(i), i))
                .collect();
            best.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut wants = crops.wants_km2(here, village);
            for i in mine.iter().filter(|&&i| uses[i] == Use::Field) {
                wants -= cell_km2 * quality[i].clamp(0.3, 1.3);
            }
            let most = MOST_FIELDS * mine.len() as f64 * cell_km2;
            let mut broken = 0.0;
            for (_, i) in best {
                if wants <= 0.5 * cell_km2 || broken >= most {
                    break;
                }
                // Better land feeds as many from less of it.
                wants -= cell_km2 * quality[&i].clamp(0.3, 1.3);
                broken += cell_km2;
                uses[i] = Use::Field;
            }
        }
        for &i in mine {
            if uses[i] == Use::Wild && hand.ground(i).is_none() && far(i) <= f64::from(LAND_KM) {
                left.push(i);
            }
        }
        // Those about press on its woods as much as its own.
        let density = here.folk(village.home).map_or(0.0, |f| f.rural);
        fell(t, &mut uses, &mut left, village, density, &|i| 0.5 * far(i) + 12.0 * f64::from(t.slope[i]) + WOODS * patches.fbm(w.middle(i), guide.radius_km / WOODS_KM, 3));
        for &i in mine {
            match uses[i] {
                Use::Field => own.fields += cell_km2,
                Use::Meadow => own.meadow += cell_km2,
                Use::Pasture => own.pasture += cell_km2,
                Use::Wild if wooded(t.grows[i]) => own.woods += cell_km2,
                Use::Wild if grass(t.grows[i]) => own.pasture += cell_km2,
                _ => {}
            }
        }
        acres.push(own);
    }
    Land { uses, nearest, acres }
}

/// Whether beasts graze it as it is.
fn grass(e: Earth) -> bool {
    matches!(e, Earth::TemperateGrassland | Earth::Savanna | Earth::Mediterranean | Earth::Alpine | Earth::Tundra)
}

/// Clear what a place's farmers graze and mow of what is `left`: wet ground by the water is
/// meadow, and of the woods the nearest and most level go.
fn fell(t: &Terrain, uses: &mut [Use], left: &mut [usize], place: &Spot, density: f64, keeps: &dyn Fn(usize) -> f64) {
    if place.living != Living::Farming {
        return;
    }
    left.iter().filter(|&&i| t.wet[i] && f64::from(t.slope[i]) < 0.05).for_each(|&i| uses[i] = Use::Meadow);
    let mut woods: Vec<(f64, usize)> = left.iter().filter(|&&i| uses[i] == Use::Wild && wooded(t.grows[i])).map(|&i| (keeps(i), i)).collect();
    woods.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let kept = LEAST_WOODS + (1.0 - LEAST_WOODS) * (-density / FELLED_AT).exp();
    // Of all its land, not of what the fields left.
    let whole = left.len() as f64 * (1.0 + 0.5 * density / (density + 10.0));
    let fells = (woods.len() as f64 - kept * whole).max(0.0) as usize;
    woods.iter().take(fells).for_each(|&(_, i)| uses[i] = Use::Pasture);
}

/// How well crops do over a map, against the world's reading of the country.
struct Crops {
    local: Vec<f32>,
    /// What each world cell's own climate gives a crop.
    of: HashMap<Cell, f64>,
}

impl Crops {
    fn read(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain) -> Self {
        use rayon::prelude::*;
        let year = |mean: f64, range: f64, rain: f64, share: f64| {
            let s = season(mean, range, rain, share);
            s.ripens * s.crop * (1.0 + s.second)
        };
        let local = (0..t.window.len())
            .into_par_iter()
            .map(|i| {
                let p = t.window.middle(i);
                let of = |id: ProductId, none: f64| guide.read_at(id, p, Some(false)).unwrap_or(none);
                year(f64::from(t.warmth[i]), of(ProductId::TemperatureRange, 0.0), f64::from(t.rain[i]), of(ProductId::PrecipitationWarmShare, 0.5)) as f32
            })
            .collect();
        let g = &here.ground;
        let shares = here.products.precipitation_warm_share();
        let of = here.cells(&t.window).into_iter().map(|c| {
            let i = c as usize;
            let share = shares.map_or(0.5, |s| f64::from(s.values[i]));
            (c, year(f64::from(g.temperature[i]), f64::from(g.temperature_range[i]), f64::from(g.precipitation[i]), share))
        });
        Self { of: of.collect(), local }
    }

    /// How well a crop does at `i`, 1 as well as its country's: on rain, or water led from a river.
    fn at(&self, t: &Terrain, i: usize) -> f64 {
        let country = self.of.get(&t.of[i]).copied().unwrap_or(1.0);
        let rain = f64::from(self.local[i]) / country.max(0.5);
        let led = if country < 0.3 && t.to_water_km[i] <= LED_KM && t.slope[i] < 0.02 { 1.0 - 0.6 * f64::from(t.to_water_km[i] / LED_KM) } else { 0.0 };
        rain.max(led)
    }

    /// The fields a place wants, km² of its country's middling land: enough for its people and their
    /// share of the towns'.
    fn wants_km2(&self, here: &Here<'_>, place: &Spot) -> f64 {
        let Some(f) = here.folk(place.home) else { return 0.0 };
        let feeds = place.people * f.density / f.rural.max(1e-9);
        if place.kind == Kind::City || place.kind == Kind::Town {
            return 0.15 * place.people * PLOUGHED / f.fields.max(1.0);
        }
        // Where fields feed fewer than there are, the rest live by their beasts and the wild.
        feeds * (f.fields / f.density).min(1.0) * PLOUGHED / f.fields.max(1.0)
    }
}
