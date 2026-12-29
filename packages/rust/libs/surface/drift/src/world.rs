//! The run's state: plates carrying their crust in their own frames, and what lies where.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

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
const HOLE_CELLS: usize = 3;
/// Minimum ratio of opening projection to total relative motion across a small inter-plate gap
/// before it fills as new floor rather than a skipped-cell hole (filters transform staircases).
const DIVERGENT_RATIO: f64 = 0.3;

/// Everything a step changes.
#[derive(Debug, Clone)]
pub(crate) struct World {
    pub plates: Vec<Plate>,
    pub now: Snapshot,
    /// Run time, Myr since the start.
    pub t: f64,
    pub next_id: u32,
}

/// The gap cells joined to gap cell `s`, marked `seen`.
fn gap(ctx: &Ctx, s: usize, near: &[Option<(u32, u32, Crust)>], seen: &mut [bool]) -> Vec<usize> {
    let mut cells = vec![s];
    seen[s] = true;
    let mut k = 0;
    while k < cells.len() {
        let i = cells[k];
        k += 1;
        for j in ctx.neighbors(i) {
            if !seen[j] && near[j].is_some() {
                seen[j] = true;
                cells.push(j);
            }
        }
    }
    cells
}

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

    /// Shortened continental crust volume `add_vol` (steradians × usual thickness) piles onto
    /// plate `k`'s continent at frame cell `r`: crust thickens to at most [`MOST_THICK`], and
    /// what more comes spreads outward through the plate's continent, conserving volume by area.
    fn thicken(&mut self, ctx: &Ctx, k: usize, r: usize, add_vol: f64) {
        let t = self.t as f32;
        let p = &mut self.plates[k];
        let mut left_vol = add_vol;
        let mut seen = BTreeSet::from([r]);
        let mut q = VecDeque::from([(r, 0u8)]);
        while let Some((x, hops)) = q.pop_front() {
            let is_cont = if let Some(c) = p.crust[x].as_mut().filter(|c| c.continental) {
                let cap_vol = f64::from((MOST_THICK - c.thick).max(0.0)) * ctx.area[x];
                let take_vol = cap_vol.min(left_vol);
                if take_vol > 0.0 {
                    c.thick = (f64::from(c.thick) + take_vol / ctx.area[x]).min(f64::from(MOST_THICK)) as f32;
                    c.piled_at = t;
                    left_vol -= take_vol;
                }
                true
            } else {
                false
            };
            if left_vol <= 1e-12 {
                return;
            }
            // If `r` itself was sunk at another cell (or an island filled), allow stepping a
            // couple of cells across non-continental gaps to reach adjacent continent.
            let next_hops = if is_cont { 0 } else { hops + 1 };
            if next_hops > 3 {
                continue;
            }
            for y in ctx.neighbors(x) {
                let want = p.crust[y].is_some_and(|c| c.continental) || next_hops <= 2;
                if want && seen.insert(y) {
                    q.push_back((y, next_hops));
                }
            }
        }
    }

    /// Classify a connected gap component: whether the plates across it are parting, and the
    /// maximum depth (cells from held crust) per neighbouring plate.
    fn gap_motion(&self, ctx: &Ctx, cells: &[usize], near: &[Option<(u32, u32, Crust)>], spins: &BTreeMap<u32, Vec3>) -> (bool, BTreeMap<u32, u32>) {
        let label = |i: usize| if self.now.owner[i] != 0 { Some(self.now.owner[i]) } else { near[i].map(|x| x.0) };
        let (mut opening, mut cross_norm) = (0.0, 0.0);
        let mut deepest: BTreeMap<u32, u32> = BTreeMap::new();
        for &i in cells {
            let (a, d, _) = near[i].expect("a gap");
            let e = deepest.entry(a).or_default();
            *e = (*e).max(d);
            let x = ctx.centers[i];
            for j in ctx.neighbors(i) {
                if let Some(b) = label(j)
                    && b != a
                {
                    let toward = x.tangent(ctx.centers[j].v() - x.v());
                    let rel = spins.get(&a).copied().unwrap_or_default() - spins.get(&b).copied().unwrap_or_default();
                    let vel = rel.cross(x.v());
                    opening -= vel.dot(toward);
                    cross_norm += vel.norm() * toward.norm();
                }
            }
        }
        let opens = opening > 0.0 && (cells.len() > HOLE_CELLS || opening > DIVERGENT_RATIO * cross_norm);
        (opens, deepest)
    }

    /// Cells no plate's crust reached. Between parting plates they fill with new floor of the
    /// nearer plate, aged by how far from the old edge they lie; elsewhere (a cell the
    /// turning skipped, or plates closing) they take the crust beside them.
    fn fill_gaps(&mut self, ctx: &Ctx, dt: f64) {
        let n = ctx.len();
        let near = self.gap_edges(ctx);
        if near.iter().all(Option::is_none) {
            return;
        }
        let spins: BTreeMap<u32, Vec3> = self.plates.iter().map(|p| (p.id, p.spin(self.t - dt))).collect();
        let mut seen = vec![false; n];
        let mut fills: Vec<(usize, u32, Crust)> = Vec::new();
        let mut stretch: Vec<(usize, u32, usize)> = Vec::new();
        let mut shown: Vec<(usize, u32, Crust)> = Vec::new();
        for s in 0..n {
            if seen[s] || near[s].is_none() {
                continue;
            }
            let cells = gap(ctx, s, &near, &mut seen);
            let (opens, deepest) = self.gap_motion(ctx, &cells, &near, &spins);
            for &i in &cells {
                let (a, d, edge) = near[i].expect("a gap");
                if opens && d == 1 {
                    // A continent rifting stretches before it breaks: its edge beside the first
                    // cell of opening thins to fill both, and floor forms beyond.
                    if let Some(j) = ctx
                        .neighbors(i)
                        .filter(|&j| self.now.owner[j] == a && self.now.crust[j].continental)
                        .max_by(|&x, &y| self.now.crust[x].thick.total_cmp(&self.now.crust[y].thick).then(y.cmp(&x)))
                    {
                        stretch.push((i, a, j));
                        continue;
                    }
                }
                if opens {
                    let deep = f64::from(deepest.get(&a).copied().unwrap_or(1));
                    let formed = (f64::from(d) - 0.5) / deep;
                    fills.push((i, a, Crust::floor((self.t - dt + dt * formed) as f32)));
                } else {
                    // A skipped cell shows the crust beside it, but is not made: its plate's
                    // frame keeps only what it holds, so no crust is copied into being.
                    let (a, crust) = self.nearest_beside(ctx, i, &near).unwrap_or((a, edge));
                    shown.push((i, a, crust));
                }
            }
        }
        for (i, a, j) in stretch {
            let crust = self.stretch(ctx, a, i, j).unwrap_or(Crust::floor((self.t - dt / 2.0) as f32));
            fills.push((i, a, crust));
        }
        for (i, a, c) in shown {
            self.now.owner[i] = a;
            self.now.crust[i] = c;
        }
        let index = self.index();
        for (i, a, c) in fills {
            self.now.owner[i] = a;
            self.now.crust[i] = c;
            if let Some(&k) = index.get(&a) {
                let p = &mut self.plates[k];
                for r in ctx.covered(p.rot, i) {
                    if p.crust[r].is_none() {
                        p.crust[r] = Some(c);
                    }
                }
            }
        }
    }

    /// For each cell no plate holds: the nearest plate, how many cells away, and the crust at
    /// its edge there, spreading from the cells held.
    fn gap_edges(&self, ctx: &Ctx) -> Vec<Option<(u32, u32, Crust)>> {
        let mut near: Vec<Option<(u32, u32, Crust)>> = vec![None; ctx.len()];
        let mut q = VecDeque::new();
        for (i, slot) in near.iter_mut().enumerate() {
            if self.now.owner[i] == 0 && ctx.neighbors(i).any(|j| self.now.owner[j] != 0) {
                *slot = Some(self.held_beside(ctx, i));
                q.push_back(i);
            }
        }
        while let Some(i) = q.pop_front() {
            let (k, d, c) = near[i].expect("queued");
            for j in ctx.neighbors(i) {
                if self.now.owner[j] == 0 && near[j].is_none() {
                    near[j] = Some((k, d + 1, c));
                    q.push_back(j);
                }
            }
        }
        near
    }

    /// Plate `a`'s continent at cell `j`, of its usual thickness or more, stretches into the
    /// rift opening cell `i` beside it, conserving continental volume across the frame cells
    /// covered by both. None if `j` is already stretched or `i` has no empty frame cells.
    fn stretch(&mut self, ctx: &Ctx, a: u32, i: usize, j: usize) -> Option<Crust> {
        let edge = self.now.crust[j];
        if edge.thick < STRETCHED {
            return None;
        }
        let p = self.plates.iter_mut().find(|p| p.id == a)?;
        let src: Vec<usize> = ctx.covered(p.rot, j).into_iter().filter(|&r| p.crust[r].is_some_and(|c| c.continental && c.thick >= STRETCHED)).collect();
        let dst: Vec<usize> = ctx.covered(p.rot, i).into_iter().filter(|&r| p.crust[r].is_none()).collect();
        if src.is_empty() || dst.is_empty() {
            return None;
        }
        let src_area: f64 = src.iter().map(|&r| ctx.area[r]).sum();
        let dst_area: f64 = dst.iter().map(|&r| ctx.area[r]).sum();
        if dst_area > 3.0 * src_area {
            return None;
        }
        let src_vol: f64 = src.iter().map(|&r| ctx.area[r] * f64::from(p.crust[r].expect("checked").thick)).sum();
        let new_thick = (src_vol / (src_area + dst_area)) as f32;
        if new_thick < RUPTURE_THICK {
            return None;
        }
        let thinned = Crust { thick: new_thick, stretched_at: self.t as f32, ..edge };
        for r in src {
            p.crust[r] = Some(thinned);
        }
        for r in dst {
            p.crust[r] = Some(thinned);
        }
        self.now.crust[j] = thinned;
        Some(thinned)
    }

    /// The plate most of a gap cell's held neighbours belong to, at depth 1, with the crust most
    /// of that plate's neighbours there have: the youngest such floor, or a continental
    /// neighbour's crust (a stretched one if any, so a rift beyond a stretched edge opens into
    /// floor).
    fn held_beside(&self, ctx: &Ctx, i: usize) -> (u32, u32, Crust) {
        // Per plate: neighbours, the continental crust among them (stretched first), the youngest floor.
        let mut count: BTreeMap<u32, (usize, usize, Option<Crust>, Option<Crust>)> = BTreeMap::new();
        for j in ctx.neighbors(i) {
            let k = self.now.owner[j];
            if k == 0 {
                continue;
            }
            let e = count.entry(k).or_insert((0, 0, None, None));
            e.0 += 1;
            let c = self.now.crust[j];
            if c.continental {
                e.1 += 1;
                if e.2.is_none_or(|old: Crust| c.stretched() && !old.stretched()) {
                    e.2 = Some(c);
                }
            } else if e.3.is_none_or(|old| c.born > old.born) {
                e.3 = Some(c);
            }
        }
        let (k, (n, land, continent, floor)) = count.into_iter().max_by(|a, b| a.1.0.cmp(&b.1.0).then(b.0.cmp(&a.0))).expect("a neighbour held");
        let crust = match (continent, floor) {
            (Some(c), _) if 2 * land > n => c,
            (_, Some(f)) => f,
            (Some(c), None) => c,
            (None, None) => unreachable!("a neighbour held has crust"),
        };
        (k, 1, crust)
    }

    /// Of the plates beside gap cell `i` (held, or reaching the gap first), the one whose crust
    /// lies nearest `i`'s place in its own frame, with that crust: the plate whose crust the
    /// turning skipped there.
    fn nearest_beside(&self, ctx: &Ctx, i: usize, near: &[Option<(u32, u32, Crust)>]) -> Option<(u32, Crust)> {
        let mut beside: Vec<u32> = ctx.neighbors(i).filter_map(|j| if self.now.owner[j] != 0 { Some(self.now.owner[j]) } else { near[j].map(|x| x.0) }).collect();
        beside.extend(near[i].map(|x| x.0));
        beside.sort_unstable();
        beside.dedup();
        beside.into_iter().filter_map(|k| self.plate(k).and_then(|p| nearest_held(ctx, p, i)).map(|(d, c)| (d, k, c))).min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))).map(|(_, k, c)| (k, c))
    }

    /// Plate `gone` joins `kept`: its crust now is written into `kept`'s frame, any remaining
    /// overlapped continental crust of `gone` is piled onto `kept` so volume is conserved, and
    /// `kept` turns as the two did together, weighed by area.
    pub fn join(&mut self, ctx: &Ctx, kept: u32, gone: u32) {
        let areas = self.areas(ctx);
        let index = self.index();
        let (Some(&ki), Some(&gi)) = (index.get(&kept), index.get(&gone)) else { return };
        let (ak, ag) = (areas.get(&kept).copied().unwrap_or(0.0), areas.get(&gone).copied().unwrap_or(0.0));
        let (wk, wg) = (self.plates[ki].spin(self.t), self.plates[gi].spin(self.t));
        let total = (ak + ag).max(f64::MIN_POSITIVE);
        let cells: Vec<usize> = (0..ctx.len()).filter(|&i| self.now.owner[i] == gone).collect();
        self.give(ctx, &cells, gone, kept);
        // Any continental frame cells of `gone` hidden under another plate at `!closing` still
        // hold real crust volume: pile them onto `kept` before removing `gone`.
        let (rg, rk) = (self.plates[gi].rot, self.plates[ki].rot);
        let hidden: Vec<(usize, f64)> = self.plates[gi]
            .crust
            .iter()
            .enumerate()
            .filter_map(|(r, slot)| {
                let c = (*slot)?;
                c.continental.then(|| (ctx.locate(rk.unturn(rg.turn(ctx.centers[r]))), ctx.area[r] * f64::from(c.thick)))
            })
            .collect();
        if !hidden.is_empty() {
            for (r, vol) in hidden {
                self.thicken(ctx, ki, r, vol);
            }
            let mut mask = vec![false; self.plates.len()];
            mask[ki] = true;
            self.refresh_thickened(ctx, &mask);
        }
        let p = &mut self.plates[ki];
        p.omega = wk * (ak / total) + wg * (ag / total);
        p.parting = (Vec3::default(), 0.0, 0.0);
        self.plates.remove(gi);
    }

    /// Cells of plate `from` go to plate `to`: their crust, as it shows now, is written into
    /// `to`'s frame and taken out of `from`'s, keeping exact continental frame volume across
    /// latitude changes and seam overlaps.
    pub fn give(&mut self, ctx: &Ctx, cells: &[usize], from: u32, to: u32) {
        let index = self.index();
        let (Some(&fi), Some(&ti)) = (index.get(&from), index.get(&to)) else { return };
        let (rf, rt) = (self.plates[fi].rot, self.plates[ti].rot);
        let (mut removed_vol, mut overwritten_vol, mut written_vol) = (0.0, 0.0, 0.0);
        let mut written_cont: Vec<usize> = Vec::new();
        let mut written_all: BTreeSet<usize> = BTreeSet::new();
        for &i in cells {
            self.now.owner[i] = to;
            let c = self.now.crust[i];
            for r in ctx.covered(rf, i) {
                if let Some(old) = self.plates[fi].crust[r].take()
                    && old.continental
                {
                    removed_vol += ctx.area[r] * f64::from(old.thick);
                }
            }
            for (n, r) in ctx.covered(rt, i).into_iter().enumerate() {
                let slot = &mut self.plates[ti].crust[r];
                if !(slot.is_none() || (n == 0 && c.continental)) {
                    continue;
                }
                if written_all.insert(r) {
                    if let Some(old) = *slot
                        && old.continental
                    {
                        overwritten_vol += ctx.area[r] * f64::from(old.thick);
                    }
                    if c.continental {
                        written_vol += ctx.area[r] * f64::from(c.thick);
                        written_cont.push(r);
                    }
                } else if let Some(prev) = *slot {
                    if prev.continental {
                        written_vol -= ctx.area[r] * f64::from(prev.thick);
                    }
                    if c.continental {
                        written_vol += ctx.area[r] * f64::from(c.thick);
                        written_cont.push(r);
                    }
                }
                *slot = Some(c);
            }
        }
        let delta = removed_vol + overwritten_vol - written_vol;
        if delta.abs() > 1e-12 && !written_cont.is_empty() {
            self.reconcile_give(ctx, ti, &written_cont, delta);
        }
    }

    /// Reconcile a continental volume difference `delta` after transferring cells into plate
    /// `ti`: positive `delta` piles onto the transferred crust; negative `delta` (polar
    /// resampling inflation) trims thickness back uniformly across the transferred cells.
    fn reconcile_give(&mut self, ctx: &Ctx, ti: usize, written_cont: &[usize], delta: f64) {
        if delta > 0.0 {
            self.thicken(ctx, ti, written_cont[0], delta);
        } else {
            let p = &mut self.plates[ti];
            let floor = f64::from(RUPTURE_THICK);
            let spare: f64 = written_cont.iter().filter_map(|&r| p.crust[r].filter(|c| c.continental).map(|c| ctx.area[r] * (f64::from(c.thick) - floor).max(0.0))).sum();
            if spare > 0.0 {
                let keep = ((spare + delta) / spare).clamp(0.0, 1.0);
                for &r in written_cont {
                    if let Some(c) = p.crust[r].as_mut().filter(|c| c.continental) {
                        let above = (f64::from(c.thick) - floor).max(0.0);
                        c.thick = (floor + above * keep) as f32;
                    }
                }
            }
        }
        let mut mask = vec![false; self.plates.len()];
        mask[ti] = true;
        self.refresh_thickened(ctx, &mask);
    }

    /// Split plate `id` in two by `side` (true: the new plate's), each side kept whole (a
    /// side's stray pieces go to the other), the halves turning apart by `parting` (rad/Myr,
    /// for the new plate; the old turns the other way) for `for_myr`. Returns the new id.
    pub fn split(&mut self, ctx: &Ctx, id: u32, side: impl Fn(UnitVec3) -> bool, parting: Vec3, for_myr: f64) -> Option<u32> {
        let k = self.index().get(&id).copied()?;
        let mut on: Vec<Option<bool>> = (0..ctx.len()).map(|i| (self.now.owner[i] == id).then(|| side(ctx.centers[i]))).collect();
        for s in [true, false] {
            let mut parts = pieces(ctx, |i| on[i] == Some(s));
            parts.sort_by(|a, b| b.1.total_cmp(&a.1));
            for (cells, _) in parts.iter().skip(1) {
                for &i in cells {
                    on[i] = Some(!s);
                }
            }
        }
        let new = self.next_id;
        let rot = self.plates[k].rot;
        let mut crust = vec![None; ctx.len()];
        for (r, slot) in self.plates[k].crust.iter_mut().enumerate() {
            if slot.is_none() {
                continue;
            }
            let x = rot.turn(ctx.centers[r]);
            let i = ctx.locate(x);
            if on[i].unwrap_or_else(|| side(x)) {
                crust[r] = slot.take();
            }
        }
        if crust.iter().all(Option::is_none) {
            return None;
        }
        self.next_id += 1;
        for (owner, &side) in self.now.owner.iter_mut().zip(&on) {
            if side == Some(true) {
                *owner = new;
            }
        }
        let start = self.t;
        let until = start + for_myr;
        let omega = self.plates[k].spin(start);
        let old = &mut self.plates[k];
        old.omega = omega;
        old.parting = (-parting, start, until);
        self.plates.push(Plate { id: new, rot, omega, parting: (parting, start, until), crust });
        Some(new)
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

/// The crust plate `p` holds nearest cell `i`'s place in its frame, and how far from it, within
/// a ring of the frame's cells.
fn nearest_held(ctx: &Ctx, p: &Plate, i: usize) -> Option<(f64, Crust)> {
    let at = p.rot.unturn(ctx.centers[i]);
    let start = ctx.locate(at);
    std::iter::once(start).chain(ctx.neighbors(start)).filter_map(|r| p.crust[r].map(|c| (ctx.centers[r].angle_to(at), c))).min_by(|a, b| a.0.total_cmp(&b.0))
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
