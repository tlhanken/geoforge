//! What is set down by hand on a canvas, and given back.

use crate::{Canvas, Stroke, Tool, give_back, way};
use geoforge_core::product::ProductId;
use geoforge_marks as marks;
use geoforge_products::ProductData;

impl Canvas<'_> {
    pub(crate) fn mark(&mut self, tool: &Tool, stroke: &Stroke, under: &[(usize, f64)]) {
        let Some(mut data) = tool.map().and_then(|map| self.painted.remove(map)) else { return };
        let ragged = || self.ragged(under, stroke.radius_km);
        let path = || way(&stroke.path, self.grid.spacing_rad() / 2.0);
        let on = |c: u32| under.binary_search_by_key(&(c as usize), |u| u.0).is_ok();
        let (ground, first, last) = (self.ground_under(), stroke.path[0], stroke.path[stroke.path.len() - 1]);
        match tool {
            Tool::Kind { map, kind } => {
                // What lives on land lives on no sea.
                let cells: Vec<usize> = ragged().into_iter().filter(|&c| *map != ProductId::Biome || self.land[c]).collect();
                marks::set_kind(&mut data, &cells, *kind);
            }
            Tool::Region { region, said, .. } => marks::region(ground, &mut data, &ragged(), *region, first, said),
            Tool::Change { said, .. } => marks::change(ground, &mut data, first, said),
            Tool::Comb { speed, .. } => marks::comb(self.grid, &mut data, under, &path(), *speed),
            Tool::Put { said, .. } => marks::put(ground, &mut data, &self.painted, first, said),
            Tool::Move { .. } => marks::move_place(ground, &mut data, first, last),
            Tool::Remove { .. } => marks::remove(ground, &mut data, first),
            Tool::Road => {
                if let Some(towns) = self.painted.settlements() {
                    marks::road(ground, &mut data, towns, &way(&stroke.path, 2.0 * self.grid.spacing_rad()));
                }
            }
            Tool::River { flow } => {
                let lakes = self.painted.lakes().map(|l| &l.owner.values);
                marks::river(ground, &mut data, &path(), *flow, |c| !self.land[c as usize] || lakes.is_some_and(|l| l[c as usize] != 0));
            }
            Tool::Dry => marks::dry(&mut data, on),
            _ => {}
        }
        self.painted.insert(data);
    }

    fn ground_under(&self) -> marks::Ground<'_> {
        marks::Ground { grid: self.grid, radius_km: self.radius_km, seed: self.seed, land: &self.land, fill: self.fill }
    }

    /// Give the cells under a stroke back what the world made there of what is set down by hand.
    pub(crate) fn give_back_marks(&mut self, under: &[(usize, f64)]) {
        let on = |c: u32| under.binary_search_by_key(&(c as usize), |u| u.0).is_ok();
        let listed = [ProductId::CrustType, ProductId::Lithology, ProductId::Biome, ProductId::Rivers, ProductId::Roads];
        for map in listed.into_iter().chain(marks::REGIONS).chain(marks::FLOWS).chain(marks::PLACES) {
            let (Some(mut data), Some(made)) = (self.painted.remove(map), self.made.get(map)) else { continue };
            match (&mut data, made) {
                (ProductData::CrustType(f), ProductData::CrustType(made)) => under.iter().for_each(|&(c, _)| f.values[c] = made.values[c]),
                (data @ ProductData::Rivers(_), made) => marks::give_back_rivers(data, made, on),
                (data, made) => {
                    if let (Some(f), Some(made)) = (data.vector_mut(), made.vector()) {
                        under.iter().for_each(|&(c, _)| f.values[c] = made.values[c]);
                    }
                    marks::give_back_places(self.ground_under(), data, made, on);
                    give_back_regions(data, made, under);
                }
            }
            self.painted.insert(data);
        }
    }

}

/// Give the cells under a stroke back to the regions `made` has there, as they were.
fn give_back_regions(data: &mut ProductData, made: &ProductData, under: &[(usize, f64)]) {
    macro_rules! back {
        ($($kind:ident),+) => {
            match (data, made) {
                $((ProductData::$kind(p), ProductData::$kind(made)) => {
                    give_back(p, made, under);
                    crate::as_made(p, made, under);
                })+
                _ => {}
            }
        };
    }
    back!(Lithology, Biome, States, Faiths, Lakes, Watersheds, Blocks);
}
