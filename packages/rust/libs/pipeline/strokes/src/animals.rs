//! Where animals are let live, or taken away, by hand.

use crate::Canvas;
use geoforge_core::grid::Cell;
use geoforge_core::product::ProductId;
use geoforge_products::ProductData;
use geoforge_products::creatures::{Creature, Runs, holds, runs};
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
        let parts: [(fn(&mut Creature) -> &mut Runs, fn(&Creature) -> &Runs); 3] =
            [(|c| &mut c.reach, |c| &c.reach), (|c| &mut c.placed, |c| &c.placed), (|c| &mut c.winter_reach, |c| &c.winter_reach)];
        for (key, made) in self.made.creatures().into_iter().flat_map(|t| &t.rows) {
            let Some(row) = all.rows.get_mut(key).filter(|row| *row != made) else { continue };
            for (part, of) in parts {
                *part(row) = with(part(row), n, &cells, |c| holds(of(made), c));
            }
        }
        self.painted.insert(ProductData::Creatures(all));
    }
}
