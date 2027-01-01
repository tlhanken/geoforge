//! Where animals are let live, or taken away, by hand.

use crate::Canvas;
use geoforge_core::grid::Cell;
use geoforge_core::product::ProductId;
use geoforge_products::ProductData;
use geoforge_products::creatures::{Runs, holds, runs};
use std::collections::HashSet;

/// `was` with the `cells` in it or out of it, each as `inside` has it.
fn with(was: &Runs, n: usize, cells: &HashSet<usize>, inside: impl Fn(Cell) -> bool) -> Runs {
    runs(n, |c| if cells.contains(&(c as usize)) { inside(c) } else { holds(was, c) })
}

impl Canvas<'_> {
    /// Let the kind called `id` live on `cells`, or on none of them.
    pub(crate) fn live(&mut self, id: &str, here: bool, cells: impl IntoIterator<Item = usize>) {
        let Some(ProductData::Creatures(mut all)) = self.painted.remove(ProductId::Creatures) else { return };
        let (n, cells) = (self.grid.len(), cells.into_iter().collect());
        if let Some(c) = all.rows.values_mut().find(|c| c.kind.id == id) {
            c.placed = with(&c.placed, n, &cells, |_| here);
            if !here {
                c.reach = with(&c.reach, n, &cells, |_| false);
                c.winter_reach = with(&c.winter_reach, n, &cells, |_| false);
            }
        }
        self.painted.insert(ProductData::Creatures(all));
    }

    /// Give the cells under a stroke back to the animals the world made there.
    pub(crate) fn give_back_animals(&mut self, under: &[(usize, f64)]) {
        let Some(ProductData::Creatures(mut all)) = self.painted.remove(ProductId::Creatures) else { return };
        let (n, cells) = (self.grid.len(), under.iter().map(|u| u.0).collect());
        for (key, made) in self.made.creatures().into_iter().flat_map(|t| &t.rows) {
            let Some(row) = all.rows.get_mut(key).filter(|row| *row != made) else { continue };
            let back = |now: &mut Runs, was: &Runs| *now = with(now, n, &cells, |c| holds(was, c));
            back(&mut row.reach, &made.reach);
            back(&mut row.placed, &made.placed);
            back(&mut row.winter_reach, &made.winter_reach);
        }
        self.painted.insert(ProductData::Creatures(all));
    }
}
