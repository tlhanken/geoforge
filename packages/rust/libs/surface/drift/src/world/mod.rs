//! The run's state: plates carrying their crust in their own frames, and what lies where.

use std::collections::{BTreeMap, BTreeSet};

use geoforge_core::geom::{UnitVec3, Vec3};
use geoforge_core::grid::{Cell, EquirectGrid, Grid};
use rayon::prelude::*;

use crate::rot::Rot;

/// Crust: continental or ocean floor, when it formed (run time, Myr since the start; before
/// the start is negative), and a continent's thickness, in its usual thickness: less at a
/// stretched edge, thinned where a rift opened (a rifted margin, or a failed rift's basin), more
/// where continents met and shortened. A continent also keeps which of the supercontinent's
/// continents it came from (from 1; 0 for floor) and when it was last stretched and last
/// piled ([`NEVER`] if not).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crust {
    pub continental: bool,
    pub born: f32,
    pub thick: f32,
    pub block: u8,
    pub stretched_at: f32,
    pub piled_at: f32,
}

/// The run time of what never happened.
pub(crate) const NEVER: f32 = f32::NEG_INFINITY;

/// Continental crust thickens to at most this, in its usual thickness (Tibet's ~70 km to the
/// usual ~35).
pub(crate) const MOST_THICK: f32 = 2.0;
/// Continental crust thinner than this is a stretched edge: a rift halves what it stretches.
pub(crate) const STRETCHED: f32 = 0.75;
/// Continental crust ruptures into oceanic spreading before thinning below this share of its
/// usual thickness (~10 km of ~35 km, β ≈ 3.3; McKenzie 1978).
pub(crate) const RUPTURE_THICK: f32 = 0.3;

impl Crust {
    pub const fn floor(born: f32) -> Self {
        Self { continental: false, born, thick: 0.0, block: 0, stretched_at: NEVER, piled_at: NEVER }
    }

    /// A continent of the supercontinent's continent `block`.
    pub const fn continent(born: f32, block: u8) -> Self {
        Self { continental: true, born, thick: 1.0, block, stretched_at: NEVER, piled_at: NEVER }
    }

    /// A continent's stretched edge.
    pub fn stretched(self) -> bool {
        self.continental && self.thick < STRETCHED
    }
}

/// A plate: its crust where it lay when the plate's frame was set, and the turning since.
#[derive(Debug, Clone)]
pub(crate) struct Plate {
    pub id: u32,
    /// From the plate's frame to now.
    pub rot: Rot,
    /// Angular velocity from the plate's edges, rad/Myr.
    pub omega: Vec3,
    /// Extra turning while a fresh rift opens: (extra rad/Myr, start run time, end run time).
    pub parting: (Vec3, f64, f64),
    /// Crust by cell of the run's grid, in the plate's frame.
    pub crust: Vec<Option<Crust>>,
}

impl Plate {
    /// How the plate turns at run time `t`, rad/Myr: its edges' pull, plus a fresh rift's
    /// opening tapering linearly to zero by its end.
    pub fn spin(&self, t: f64) -> Vec3 {
        let (extra, start, until) = self.parting;
        if t < until && until > start {
            let frac = ((until - t) / (until - start)).clamp(0.0, 1.0);
            self.omega + extra * frac
        } else {
            self.omega
        }
    }
}

/// The run's grid and what is fixed about it.
pub(crate) struct Ctx {
    pub g: EquirectGrid,
    pub centers: Vec<UnitVec3>,
    pub area: Vec<f64>,
    pub radius_km: f64,
    /// A cell's width, radians (along a meridian).
    pub cell_rad: f64,
    /// How far a cell reaches from its centre, radians (half its diagonal).
    pub reach: Vec<f64>,
}

impl Ctx {
    pub fn new(resolution_deg: f64, radius_km: f64) -> Self {
        let w = (((360.0 / resolution_deg).round() as u32) / 2 * 2).max(8);
        let g = EquirectGrid::new(w, w / 2).expect("a drift grid");
        let centers: Vec<UnitVec3> = g.cells().map(|c| g.center(c)).collect();
        let area = g.cells().map(|c| g.area_sr(c)).collect();
        let cell_rad = (180.0 / f64::from(w / 2)).to_radians();
        let reach = centers.iter().map(|c: &UnitVec3| 0.5 * cell_rad.hypot(cell_rad * c.z.abs().mul_add(-c.z.abs(), 1.0).sqrt())).collect();
        Self { g, centers, area, radius_km, cell_rad, reach }
    }

    /// The cells of a frame turned by `rot` that lie in cell `i`: the one `i`'s centre lands
    /// in, then every other whose centre, turned, falls in `i` (near the frame's poles one cell
    /// holds several of the frame's).
    pub fn covered(&self, rot: Rot, i: usize) -> Vec<usize> {
        let at = rot.unturn(self.centers[i]);
        let start = self.locate(at);
        let reach = self.reach[i] * 1.05;
        let (mut seen, mut k) = (vec![start], 0);
        while k < seen.len() && seen.len() < 64 {
            let c = seen[k];
            k += 1;
            for j in self.neighbors(c) {
                if !seen.contains(&j) && self.centers[j].angle_to(at) <= reach {
                    seen.push(j);
                }
            }
        }
        let mut out = vec![start];
        out.extend(seen.into_iter().skip(1).filter(|&r| self.locate(rot.turn(self.centers[r])) == i));
        out
    }

    pub fn len(&self) -> usize {
        self.centers.len()
    }

    pub fn neighbors(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        struct Iter {
            n: geoforge_core::grid::Neighbors,
            at: usize,
        }
        impl Iterator for Iter {
            type Item = usize;
            fn next(&mut self) -> Option<usize> {
                let s = self.n.as_slice();
                if self.at < s.len() {
                    let v = s[self.at] as usize;
                    self.at += 1;
                    Some(v)
                } else {
                    None
                }
            }
        }
        Iter { n: self.g.neighbors(i as Cell), at: 0 }
    }

    pub fn locate(&self, p: UnitVec3) -> usize {
        self.g.locate(p) as usize
    }

    /// A share of the sphere in steradians.
    pub fn share(&self, s: f64) -> f64 {
        s * 4.0 * std::f64::consts::PI
    }
}

/// What lies where now: each cell's plate (0: none) and crust.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Snapshot {
    pub owner: Vec<u32>,
    pub crust: Vec<Crust>,
}

/// A gap of at most this many cells is treated as a turning-skipped hole unless the plates
/// across it pull strongly apart (divergent share above [`DIVERGENT_RATIO`]).
pub(crate) const HOLE_CELLS: usize = 3;
/// Minimum ratio of opening projection to total relative motion across a small inter-plate gap
/// before it fills as new floor rather than a skipped-cell hole (filters transform staircases).
pub(crate) const DIVERGENT_RATIO: f64 = 0.3;

/// Everything a step changes.
#[derive(Debug, Clone)]
pub(crate) struct World {
    pub plates: Vec<Plate>,
    pub now: Snapshot,
    /// Run time, Myr since the start.
    pub t: f64,
    pub next_id: u32,
}

mod gaps;
mod transfer;

/// Two plates' claims on one cell: which crust stays. Ocean floor against ocean floor follows
/// the pair's trench (`sinks`: which of the two plates goes down along it).
fn wins(a: (u32, Crust), b: (u32, Crust), incumbent: u32, sinks: &BTreeMap<(u32, u32), u32>) -> bool {
    match (a.1.continental, b.1.continental) {
        (true, false) => true,
        (false, true) => false,
        // Continents shorten against each other: the one already there holds.
        (true, true) => a.0 == incumbent || (b.0 != incumbent && a.0 < b.0),
        (false, false) => sinks.get(&(a.0.min(b.0), a.0.max(b.0))).is_some_and(|&k| k == b.0),
    }
}

/// Where two plates' ocean floors overlap, the plate whose floor there is older on average
/// sinks along the whole of their trench: older floor is denser, and a trench keeps its
/// polarity along its length.
fn trenches(claims: &[Vec<(usize, usize, Crust)>], plates: &[Plate]) -> BTreeMap<(u32, u32), u32> {
    let mut older: BTreeMap<(u32, u32), f64> = BTreeMap::new();
    for cl in claims {
        for (x, a) in cl.iter().enumerate() {
            for b in &cl[x + 1..] {
                if a.2.continental || b.2.continental {
                    continue;
                }
                let (ia, ib) = (plates[a.0].id, plates[b.0].id);
                let (lo, hi, d) = if ia < ib { (ia, ib, b.2.born - a.2.born) } else { (ib, ia, a.2.born - b.2.born) };
                *older.entry((lo, hi)).or_default() += f64::from(d);
            }
        }
    }
    // A positive sum: the lower id's floor is the older.
    older.into_iter().map(|((lo, hi), d)| ((lo, hi), if d >= 0.0 { lo } else { hi })).collect()
}

/// What a step met on the way: continents pressing together, by pair of plates (area,
/// steradians, and the cells).
pub(crate) type Contacts = BTreeMap<(u32, u32), (f64, Vec<usize>)>;

impl World {
    pub fn plate(&self, id: u32) -> Option<&Plate> {
        self.plates.iter().find(|p| p.id == id)
    }

    pub fn index(&self) -> BTreeMap<u32, usize> {
        self.plates.iter().enumerate().map(|(k, p)| (p.id, k)).collect()
    }

    /// Each plate's area now, steradians.
    pub fn areas(&self, ctx: &Ctx) -> BTreeMap<u32, f64> {
        let mut a: BTreeMap<u32, f64> = self.plates.iter().map(|p| (p.id, 0.0)).collect();
        for (i, &k) in self.now.owner.iter().enumerate() {
            if let Some(v) = a.get_mut(&k) {
                *v += ctx.area[i];
            }
        }
        a
    }

    /// Each plate's reach now: its centre and the angle that holds all its cells (a plate
    /// with no centre to speak of, as one round the whole sphere, reaches everywhere).
    fn caps(&self, ctx: &Ctx) -> BTreeMap<u32, (UnitVec3, f64)> {
        let mut sum: BTreeMap<u32, (Vec3, f64)> = BTreeMap::new();
        for (i, &k) in self.now.owner.iter().enumerate() {
            let e = sum.entry(k).or_default();
            e.0 = e.0 + ctx.centers[i].v() * ctx.area[i];
            e.1 += ctx.area[i];
        }
        let mut everywhere = Vec::new();
        let centre: BTreeMap<u32, UnitVec3> = sum
            .into_iter()
            .filter_map(|(k, (v, a))| match v.normalized() {
                Some(c) if v.norm() > 0.05 * a => Some((k, c)),
                _ => {
                    everywhere.push(k);
                    None
                }
            })
            .collect();
        let mut reach: BTreeMap<u32, f64> = BTreeMap::new();
        for (i, &k) in self.now.owner.iter().enumerate() {
            if let Some(c) = centre.get(&k) {
                let r = reach.entry(k).or_default();
                *r = r.max(c.angle_to(ctx.centers[i]));
            }
        }
        let mut caps: BTreeMap<u32, (UnitVec3, f64)> = centre.into_iter().map(|(k, c)| (k, (c, reach.get(&k).copied().unwrap_or(0.0)))).collect();
        caps.extend(everywhere.into_iter().map(|k| (k, (UnitVec3::NORTH, std::f64::consts::PI))));
        caps
    }

    /// One step of `dt` Myr: every plate turns, each cell takes the crust that turns onto it,
    /// crust overlapping crust that stays sinks or shortens, and gaps fill.
    pub fn step(&mut self, ctx: &Ctx, dt: f64) -> Contacts {
        let caps = self.caps(ctx);
        let t0 = self.t;
        let reach: Vec<(usize, UnitVec3, f64)> = self
            .plates
            .iter()
            .enumerate()
            .filter_map(|(k, p)| {
                let (c, r) = caps.get(&p.id)?;
                let moved = p.spin(t0).norm() * dt;
                let rot = Rot::spin(p.spin(t0), dt);
                Some((k, rot.turn(*c), (r + moved + 3.0 * ctx.cell_rad).min(std::f64::consts::PI)))
            })
            .collect();
        for p in &mut self.plates {
            p.rot = p.rot.then(Rot::spin(p.spin(t0), dt));
        }
        self.t += dt;
        let plates = &self.plates;
        let claims: Vec<Vec<(usize, usize, Crust)>> = (0..ctx.len())
            .into_par_iter()
            .map(|i| {
                let x = ctx.centers[i];
                reach
                    .iter()
                    .filter(|(_, c, r)| x.angle_to(*c) <= *r)
                    .filter_map(|&(k, _, _)| {
                        let r = ctx.locate(plates[k].rot.unturn(x));
                        plates[k].crust[r].map(|c| (k, r, c))
                    })
                    .collect()
            })
            .collect();
        let sinks = trenches(&claims, plates);
        let prev = std::mem::replace(&mut self.now.owner, vec![0; ctx.len()]);
        let spins: Vec<Vec3> = plates.iter().map(|p| p.spin(t0)).collect();
        let mut sunk: BTreeSet<(usize, usize)> = BTreeSet::new();
        let mut piled: Vec<(usize, usize, f64)> = Vec::new();
        let mut contacts = Contacts::new();
        for (i, cl) in claims.iter().enumerate() {
            let Some(&first) = cl.first() else { continue };
            let best = cl.iter().copied().fold(first, |b, c| if wins((plates[c.0].id, c.2), (plates[b.0].id, b.2), prev[i], &sinks) { c } else { b });
            self.now.owner[i] = plates[best.0].id;
            self.now.crust[i] = best.2;
            for &c in cl.iter().filter(|c| c.0 != best.0) {
                // Floor under another plate's crust is gone. Continent shortens only where the
                // plates close; where they slide past or part, a cell both continents reach is
                // the sampling's, and the crust beneath stays.
                let is_closing = !c.2.continental || closing(ctx, &prev, i, (plates[c.0].id, spins[c.0]), (plates[best.0].id, spins[best.0]));
                if !is_closing {
                    continue;
                }
                let mut add_vol = 0.0;
                for r in ctx.covered(plates[c.0].rot, i) {
                    let Some(cr) = plates[c.0].crust[r] else { continue };
                    if cr.continental && !c.2.continental {
                        continue;
                    }
                    if sunk.insert((c.0, r)) && cr.continental && best.2.continental {
                        add_vol += ctx.area[r] * f64::from(cr.thick);
                    }
                }
                if add_vol > 0.0 {
                    piled.push((best.0, best.1, add_vol));
                }
                if c.2.continental && best.2.continental {
                    let (a, b) = (plates[c.0].id.min(plates[best.0].id), plates[c.0].id.max(plates[best.0].id));
                    let e = contacts.entry((a, b)).or_default();
                    e.0 += ctx.area[i];
                    e.1.push(i);
                }
            }
        }
        for (k, r) in sunk {
            self.plates[k].crust[r] = None;
        }
        let mut thickened = vec![false; self.plates.len()];
        for (k, r, add_vol) in piled {
            thickened[k] = true;
            self.thicken(ctx, k, r, add_vol);
        }
        if thickened.iter().any(|&b| b) {
            self.refresh_thickened(ctx, &thickened);
        }
        self.fill_gaps(ctx, dt);
        contacts
    }

    /// Refresh world-grid crust views for plates whose frame crust thickened this step, so
    /// polar world cells sharing one frame cell all see the updated thickness.
    pub(crate) fn refresh_thickened(&mut self, ctx: &Ctx, thickened: &[bool]) {
        let index = self.index();
        for i in 0..ctx.len() {
            let Some(&k) = index.get(&self.now.owner[i]) else { continue };
            if !thickened[k] {
                continue;
            }
            let r = ctx.locate(self.plates[k].rot.unturn(ctx.centers[i]));
            if let Some(c) = self.plates[k].crust[r] {
                self.now.crust[i] = c;
            }
        }
    }
}

/// Whether plate `a` closes on plate `b` at cell `i`: their relative motion there points from
/// `a`'s side toward `b`'s, the sides as the cells around held them before the step (with no
/// side to go by, they close).
fn closing(ctx: &Ctx, prev: &[u32], i: usize, (a, wa): (u32, Vec3), (b, wb): (u32, Vec3)) -> bool {
    let x = ctx.centers[i];
    let mut toward_b = Vec3::default();
    for j in ctx.neighbors(i) {
        let d = x.tangent(ctx.centers[j].v() - x.v());
        if prev[j] == b {
            toward_b = toward_b + d;
        } else if prev[j] == a {
            toward_b = toward_b - d;
        }
    }
    if toward_b.norm() == 0.0 {
        return true;
    }
    (wa - wb).cross(x.v()).dot(toward_b) > 0.0
}

/// Connected pieces of the cells `member` picks, with their areas.
pub(crate) fn pieces(ctx: &Ctx, member: impl Fn(usize) -> bool) -> Vec<(Vec<usize>, f64)> {
    let n = ctx.len();
    let mut seen = vec![false; n];
    let mut out = Vec::new();
    for s in 0..n {
        if seen[s] || !member(s) {
            continue;
        }
        seen[s] = true;
        let (mut cells, mut area, mut k) = (vec![s], 0.0, 0);
        while k < cells.len() {
            let i = cells[k];
            k += 1;
            area += ctx.area[i];
            for j in ctx.neighbors(i) {
                if !seen[j] && member(j) {
                    seen[j] = true;
                    cells.push(j);
                }
            }
        }
        out.push((cells, area));
    }
    out
}

/// A world whose plates hold the crust `now` shows, each in a frame set now.
pub(crate) fn world_from(ctx: &Ctx, now: Snapshot, omega: &BTreeMap<u32, Vec3>) -> World {
    let mut plates: BTreeMap<u32, Plate> = BTreeMap::new();
    for (i, &k) in now.owner.iter().enumerate() {
        let p = plates.entry(k).or_insert_with(|| Plate {
            id: k,
            rot: Rot::IDENTITY,
            omega: omega.get(&k).copied().unwrap_or_default(),
            parting: (Vec3::default(), 0.0, 0.0),
            crust: vec![None; ctx.len()],
        });
        p.crust[i] = Some(now.crust[i]);
    }
    let next_id = plates.keys().max().copied().unwrap_or(0) + 1;
    World { plates: plates.into_values().collect(), now, t: 0.0, next_id }
}
