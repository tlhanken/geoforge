//! What lies under the country: the same deposits a report of the place counts, each at a spot
//! of its own, and the giants the world's map shows.

use crate::here::{Block, Here, normal};
use crate::places::{Kind, Spot};
use geoforge_core::geom::UnitVec3;
use geoforge_core::seed::{Seed, unit};
use geoforge_deposits::{Deposit, at_the_surface, draw_count, prospectivity_at, settings_at};
use geoforge_local_terrain::Terrain;

/// Common deposits that crop out, and the mean depth of the others, m.
const CROPS_OUT: f64 = 0.4;
const DEPTH_M: f64 = 120.0;
/// A deposit is worked by people within this far, km, by ground.
const WALKS_KM: f64 = 12.0;
/// The households a deposit worth a report keeps, and the spread of its logarithm.
const MINERS: f64 = 7.0;
const MINES_DIFFER: f64 = 0.8;
/// Small ones to each that a place's report counts: deposits come by sizes as earthquakes do, ten times as
/// many a tenth as large.
const SMALL_ONES: f64 = 10.0;

/// What people make of a deposit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    Worked,
    /// They know what it is, and it lies too deep or too far for them.
    Known,
    /// They walk over it unknowing.
    Unknown,
}

impl State {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            State::Worked => "worked",
            State::Known => "known, not worked",
            State::Unknown => "not known to its people",
        }
    }
}

/// How large a deposit is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Size {
    /// A few pits.
    Small,
    /// One that a report of the place counts.
    Common,
    /// One the world's map shows.
    Giant,
}

impl Size {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Size::Small => "small",
            Size::Common => "middling",
            Size::Giant => "giant",
        }
    }

    /// The households it keeps, against a middling one.
    fn keeps(self) -> f64 {
        match self {
            Size::Small => 0.3,
            Size::Common => 1.0,
            Size::Giant => 15.0,
        }
    }
}

/// A deposit on the map.
#[derive(Debug, Clone)]
pub struct Mine {
    pub kind: Deposit,
    pub setting: String,
    pub cell: usize,
    pub depth_m: f64,
    pub size: Size,
    pub state: State,
    /// The place whose people work it, and how many of their households.
    pub by: Option<usize>,
    pub households: f64,
}

/// The deposits of a map, worked by those of `places` who can reach them and know how.
/// `near` tells the place a cell is nearest to and how far it is, km.
#[must_use]
pub fn dig(here: &Here<'_>, t: &Terrain, places: &[Spot], near: &dyn Fn(usize) -> Option<(usize, f64)>) -> Vec<Mine> {
    let w = &t.window;
    let cells = here.cells(w);
    let ground = |p: UnitVec3| w.cell(p).filter(|&i| t.land(i) && !w.edge(i));
    let mut found: Vec<(Mine, Seed)> = Vec::new();
    for kind in Deposit::ALL {
        let likely = prospectivity_at(&here.ground, kind, &cells);
        let of_kind = here.deposits.child(kind.slug().as_bytes());
        for (&c, &lam) in cells.iter().zip(&likely) {
            let (expected, of_cell) = (lam * here.area_km2(c) / 1e4, of_kind.child_u64(b"cell", u64::from(c)));
            let common = draw_count(expected, of_cell);
            let small = draw_count(SMALL_ONES * expected, of_cell.child(b"small"));
            for n in 0..common + small {
                let size = if n < common { Size::Common } else { Size::Small };
                let s = of_cell.child_u64(if n < common { b"spot" } else { b"pits" }, u64::from(n));
                let Some(cell) = Block::whole(c).within(here, s).and_then(ground) else { continue };
                let setting = pick(&settings_at(&here.ground, kind, c as usize), unit(s.child(b"setting")));
                let deep = !at_the_surface(setting) && unit(s.child(b"out")) > CROPS_OUT;
                let depth_m = if deep { (-DEPTH_M * unit(s.child(b"depth")).max(1e-12).ln()).round() } else { 0.0 };
                found.push((Mine { kind, setting: setting.into(), cell, depth_m, size, state: State::Unknown, by: None, households: 0.0 }, s));
            }
        }
    }
    for (k, d) in here.products.deposits().map(|t| t.rows.iter()).into_iter().flatten() {
        let Some((kind, cell)) = Deposit::from_slug(&d.kind).zip(ground(UnitVec3::from_lat_lon(d.lat_deg, d.lon_deg))) else { continue };
        let mine = Mine { kind, setting: d.setting.clone(), cell, depth_m: d.depth_m, size: Size::Giant, state: State::Unknown, by: None, households: 0.0 };
        found.push((mine, here.seed.child_u64(b"giant", k.0)));
    }
    found.into_iter().map(|(mine, s)| worked(here, t, places, near, mine, s)).collect()
}

/// `mine` as its neighbours have it.
fn worked(here: &Here<'_>, t: &Terrain, places: &[Spot], near: &dyn Fn(usize) -> Option<(usize, f64)>, mine: Mine, s: Seed) -> Mine {
    let by = near(mine.cell).filter(|&(p, km)| km <= WALKS_KM && places[p].kind != Kind::Camp);
    let level = by.map(|(p, _)| places[p].technology).or_else(|| here.folk(t.of[mine.cell]).map(|f| f.technology));
    if level.is_none_or(|l| l + 0.5 < mine.kind.known_from()) {
        return mine;
    }
    match by {
        Some((p, _)) if mine.depth_m <= geoforge_towns::digs_m(places[p].technology) => {
            let households = (MINERS * (MINES_DIFFER * normal(s.child(b"size"))).exp() * mine.size.keeps()).max(1.0);
            Mine { state: State::Worked, by: Some(p), households, ..mine }
        }
        _ => Mine { state: State::Known, ..mine },
    }
}

/// One of a kind's settings, by how common each is there: a placer where none is.
fn pick(settings: &[(&'static str, f64)], u: f64) -> &'static str {
    let mut left = u * settings.iter().map(|s| s.1).sum::<f64>();
    for (name, rate) in settings {
        left -= rate;
        if left <= 0.0 {
            return name;
        }
    }
    "placer"
}
