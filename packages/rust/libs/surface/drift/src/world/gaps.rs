//! Gap detection, classification, opening-rift stretching, and skipped-cell fallback.

use std::collections::{BTreeMap, VecDeque};

use geoforge_core::geom::Vec3;

use super::{Crust, Ctx, DIVERGENT_RATIO, HOLE_CELLS, Plate, RUPTURE_THICK, STRETCHED, World};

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

impl World {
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
    pub(super) fn fill_gaps(&mut self, ctx: &Ctx, dt: f64) {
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
}

/// The crust plate `p` holds nearest cell `i`'s place in its frame, and how far from it, within
/// a ring of the frame's cells.
fn nearest_held(ctx: &Ctx, p: &Plate, i: usize) -> Option<(f64, Crust)> {
    let at = p.rot.unturn(ctx.centers[i]);
    let start = ctx.locate(at);
    std::iter::once(start).chain(ctx.neighbors(start)).filter_map(|r| p.crust[r].map(|c| (ctx.centers[r].angle_to(at), c))).min_by(|a, b| a.0.total_cmp(&b.0))
}
