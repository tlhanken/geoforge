//! Where herders' camps stand through the year: each has a site for summer and one for winter.
//!
//! Every place keeps the spot it is drawn at as one of its two, and its other site is drawn from
//! the camp's own seed and what every map knows of the ground, so all maps tell the same of both.

use crate::here::{Block, Folk, Here};
use crate::places::{Kind, Round, Spot, of_block, suits};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::seed::{Seed, unit};
use geoforge_local_terrain::Terrain;
use geoforge_local_terrain::guide::Guide;
use geoforge_people::herds::FURTHEST_KM;
use geoforge_products::surface::{Living, Season};
use rayon::prelude::*;

/// Spots looked at for a camp's other site: the best is taken.
const TRIES: u64 = 9;
/// How far those go who find both their seasons near by, km. Mongolia's herders move their camps
/// some 10 to 40 km at a time.
const NEAR_KM: (f64, f64) = (8.0, 40.0);
/// The height between two sites worth as much as level ground by a river, m.
const CLIMB_M: f64 = 150.0;

/// The year of a camp at `p` in world cell `c`; none but herders' have one.
pub(crate) fn of(here: &Here<'_>, guide: &Guide<'_>, c: Cell, p: UnitVec3, folk: &Folk<'_>, seed: Seed) -> Option<Round> {
    if folk.living != Living::Herding {
        return None;
    }
    let seed = seed.child(b"round");
    let km = |q: UnitVec3| p.angle_to(q) * guide.radius_km;
    let tries = (0..TRIES).map(|n| seed.child_u64(b"try", n));
    let best = |spots: &mut dyn Iterator<Item = (f64, UnitVec3, Season)>| spots.max_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, to, here)| Round { here, to, km: km(to), away: false });
    if let Some(j) = here.herds.journey(c) {
        let there = Block::whole(j.to);
        return best(&mut tries.filter_map(|s| there.within(here, s)).filter_map(|q| Some((suits(guide, q)?, q, j.here))));
    }
    // Near by, summer's site is the higher.
    let herders = |q: UnitVec3| here.herds.live_at(guide.country(q));
    best(&mut tries.filter_map(|s| {
        let far = NEAR_KM.0 + (NEAR_KM.1 - NEAR_KM.0) * unit(s.child(b"far"));
        let q = p.travel(360.0 * unit(s.child(b"way")), far / guide.radius_km);
        let climb = guide.lie(q) - guide.lie(p);
        Some((suits(guide, q).filter(|_| herders(q))? + climb.abs() / CLIMB_M, q, if climb > 0.0 { Season::Winter } else { Season::Summer }))
    }))
}

/// The camps whose other site is on a map.
pub(crate) fn coming(here: &Here<'_>, guide: &Guide<'_>, t: &Terrain, free: &(dyn Fn(UnitVec3) -> bool + Sync)) -> Vec<(UnitVec3, Spot)> {
    let w = &t.window;
    let (lat, lon) = w.at(w.width as f64 / 2.0, w.height as f64 / 2.0);
    let middle = UnitVec3::from_lat_lon(lat, lon);
    let corner = (w.width as f64).hypot(w.height as f64) / 2.0 * w.cell_km + guide.cell_km();
    let near = |c: Cell, km: f64| here.grid.center(c).angle_to(middle) * guide.radius_km < corner + km;
    let blocks = here.blocks_about(w, FURTHEST_KM).into_par_iter().filter(|b| here.herds.live_at(b.cell));
    blocks
        .filter(|b| here.herds.journey(b.cell).map_or_else(|| near(b.cell, NEAR_KM.1), |j| near(j.to, 0.0)))
        .flat_map_iter(|b| of_block(here, guide, b, free))
        .filter_map(|(p, mut s)| {
            let r = s.round.filter(|r| s.kind == Kind::Camp && w.cell(r.to).is_some())?;
            s.round = Some(Round { here: r.here.other(), to: p, away: true, ..r });
            Some((r.to, s))
        })
        .collect()
}
