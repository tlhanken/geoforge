//! The passes over a world's mountains: where the ways up from two valleys meet lowest, how high they
//! are, what can be taken over them and when snow closes them. The high ground between them is closed.

pub mod divide;

use divide::{Crossing, Divides, Ground, Walls};
use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, Precondition, ProductId};
use geoforge_core::shapes::Table;
use geoforge_names::{Naming, Style};
use geoforge_people::People;
use geoforge_people::land::{Months, months};
use geoforge_products::surface::{Hauled, Pass};
use geoforge_products::{Generator, ProductData, Products, RunContext};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Carts are taken over where the relief about the top is no more than the first, m, pack beasts where it is no more
/// than the second. The first tells best which of 43 real passes were carted over; past the second nothing is known.
const CARTS_M: f32 = 1200.0;
const BEASTS_M: f32 = 2500.0;
/// A month's rain falls as snow below the first and as rain above the second, °C.
const SNOWS_C: (f64, f64) = (-1.0, 3.0);
/// The snow a month's mean warmth melts, mm of water for each °C.
const MELTS_MM: f64 = 90.0;
/// Snow that closes a pass, mm of water.
const CLOSES_MM: f64 = 200.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PassesParams {
    /// Passes are this far from one another or more, km.
    pub apart_km: f64,
}

impl Default for PassesParams {
    fn default() -> Self {
        Self { apart_km: 60.0 }
    }
}

pub struct Passes;

impl Generator for Passes {
    type Params = PassesParams;
    const NAME: &'static str = "passes";
    const VERSION: u32 = 1;
    const LAYER: LayerId = LayerId::Passes;

    fn needs() -> &'static [ProductId] {
        &[ProductId::Elevation, ProductId::Relief, ProductId::Temperature, ProductId::TemperatureRange, ProductId::Precipitation, ProductId::PrecipitationWarmShare, ProductId::Cultures]
    }

    fn applies(body: &BodyContext) -> Result<(), Precondition> {
        People::applies(body)
    }

    fn run(ctx: &RunContext<'_>, inputs: &Products, p: &PassesParams) -> Result<Products, Error> {
        let mut out = Products::new();
        if inputs.passes().is_none() {
            let ground = ground(inputs, ctx.grid, ctx.radius_km())?;
            out.insert(ProductData::Passes(told(ctx, inputs, &ground, &Divides::of(&ground).passes(&ground, p.apart_km))?));
        }
        Ok(out)
    }
}

/// The ground of a made world.
///
/// # Errors
/// If it has no heights or relief yet.
pub fn ground<'a>(p: &'a Products, grid: &'a dyn Grid, radius_km: f64) -> Result<Ground<'a>, Error> {
    let of = |f: Option<&'a geoforge_core::shapes::Field<f32>>, id| f.map(|f| f.values.as_slice()).ok_or(Error::MissingInput(id));
    Ok(Ground { grid, radius_km, elevation: of(p.elevation(), ProductId::Elevation)?, relief: of(p.relief(), ProductId::Relief)? })
}

/// The closed divides of a made world, and the passes through them.
///
/// # Errors
/// If it has no heights or relief yet.
pub fn walls<'a>(p: &'a Products, grid: &'a dyn Grid, radius_km: f64) -> Result<Walls<'a>, Error> {
    let tops = p.passes().into_iter().flat_map(|t| t.rows.values()).map(|x| grid.locate(UnitVec3::from_lat_lon(x.lat_deg, x.lon_deg)));
    Ok(Walls::of(ground(p, grid, radius_km)?, tops))
}

/// The passes in words and numbers, each named in the tongue of those who live by it.
fn told(ctx: &RunContext<'_>, p: &Products, g: &Ground, passes: &[Crossing]) -> Result<Table<Pass>, Error> {
    let missing = Error::MissingInput;
    let cultures = p.cultures().ok_or(missing(ProductId::Cultures))?;
    let warm_share = p.precipitation_warm_share().ok_or(missing(ProductId::PrecipitationWarmShare))?;
    let climate = [
        p.temperature().ok_or(missing(ProductId::Temperature))?,
        p.temperature_range().ok_or(missing(ProductId::TemperatureRange))?,
        p.precipitation().ok_or(missing(ProductId::Precipitation))?,
        warm_share,
    ];
    let sounds = ctx.seed(ProductId::Settlements);
    let style = |c: Cell| cultures.row_at(c).filter(|r| !r.namer.is_empty()).map(|r| Style::of(&r.namer, sounds.0).map_err(|e| Error::Invalid(format!("the namer of {}: {e}", r.name)))).transpose();
    let mut styles: BTreeMap<Option<Key>, Option<Style>> = BTreeMap::new();
    let mut used = BTreeSet::new();
    let mut rows = BTreeMap::new();
    for x in passes {
        let c = x.top as usize;
        let owner = cultures.owner_of(x.top);
        if let std::collections::btree_map::Entry::Vacant(new) = styles.entry(owner) {
            new.insert(style(x.top)?);
        }
        let seed = ctx.seed(ProductId::Passes).child_u64(b"pass", u64::from(x.top));
        let word = |k: u64| {
            let s = seed.child_u64(b"name", k).0;
            format!("{} Pass", styles[&owner].as_ref().map_or_else(|| geoforge_names::name(s), |st| st.name(Naming::Word, s)))
        };
        let name = (0..50).map(word).find(|n| used.insert(n.clone())).unwrap_or_else(|| word(0));
        let at = |c: Cell| {
            let p = g.grid.center(c).to_lat_lon();
            [p.lat_deg, p.lon_deg].map(|v| (v * 100.0).round() / 100.0)
        };
        let [lat_deg, lon_deg] = at(x.top);
        let [mean, range, rain, share] = climate.map(|f| f64::from(f.values[c]));
        let about = g.grid.neighbors(x.top).iter().chain([x.top]).map(|c| g.relief[c as usize]).collect::<Vec<_>>();
        let steep = about.iter().sum::<f32>() / about.len() as f32;
        let hauled = if steep <= CARTS_M {
            Hauled::Carts
        } else if steep <= BEASTS_M {
            Hauled::PackBeasts
        } else {
            Hauled::OnFoot
        };
        let tens = |v: f32| (f64::from(v) / 10.0).round() * 10.0;
        let row = Pass { name, lat_deg, lon_deg, height_m: tens(g.elevation[c]), climb_m: tens(x.climb_m), joins: x.feet.map(at), hauled, snowed_up: snowed_up(&months(mean, range, rain, share)) };
        rows.insert(Key(u64::from(x.top) + 1), row);
    }
    Ok(Table { rows })
}

/// How many months of a year snow lies too deep to cross.
#[must_use]
pub fn snowed_up(year: &Months) -> u8 {
    let mut lies = 0.0f64;
    let mut month = |m: usize| {
        let t = year.warmth_c[m];
        let snows = ((SNOWS_C.1 - t) / (SNOWS_C.1 - SNOWS_C.0)).clamp(0.0, 1.0);
        lies = (lies + year.rain_mm[m] * snows - MELTS_MM * t.max(0.0)).max(0.0);
        lies >= CLOSES_MM
    };
    // Once round first, so that the winter's snow lies from its start.
    (0..12).for_each(|m| {
        month(m);
    });
    (0..12).filter(|&m| month(m)).count() as u8
}
