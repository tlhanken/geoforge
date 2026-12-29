//! Crust thickening, plate joining, cell transfer with volume reconciliation, and splitting.

use std::collections::{BTreeSet, VecDeque};

use geoforge_core::geom::{UnitVec3, Vec3};

use super::{Ctx, MOST_THICK, Plate, RUPTURE_THICK, World, pieces};

impl World {
    /// Shortened continental crust volume `add_vol` (steradians × usual thickness) piles onto
    /// plate `k`'s continent at frame cell `r`: crust thickens to at most [`MOST_THICK`], and
    /// what more comes spreads outward through the plate's continent, conserving volume by area.
    pub(super) fn thicken(&mut self, ctx: &Ctx, k: usize, r: usize, add_vol: f64) {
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
