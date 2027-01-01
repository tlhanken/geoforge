//! A made world's animals, for the page.

use crate::{Result, ViewError, Viewer};
use geoforge_core::address::Address;
use geoforge_lists::animals::{About, Animal, about, listed};

impl Viewer {
    /// The animals of body `address`'s world, by name.
    ///
    /// # Errors
    /// If the body is not made.
    pub fn animals(&self, address: &Address) -> Result<Vec<Animal>> {
        Ok(listed(&self.layers(address)?.products))
    }

    /// What the animal `id` of body `address`'s world is like.
    ///
    /// # Errors
    /// If the body is not made or has no such animal.
    pub fn animal(&self, address: &Address, id: &str) -> Result<About> {
        let l = self.layers(address)?;
        about(&l.products, l.living()?, id).ok_or_else(|| ViewError(format!("no {id} lives on this world")))
    }
}

#[cfg(test)]
mod tests {
    use crate::testing::generated;
    use geoforge_core::grid::Grid;

    /// A world's animals are listed by name, one is told of, and a place tells who lives there;
    /// one the world has not is refused.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-032"))]
    #[cfg_attr(any(), bloomery("PIPELINE-LISTS-TOLD-004"))]
    fn animals_are_told() {
        let (dir, v, body) = generated("animals");
        let all = v.animals(&body).unwrap();
        assert!(all.len() >= 100 && all.is_sorted_by(|a, b| a.name <= b.name));
        let about = v.animal(&body, &all[0].id).unwrap();
        assert!(about.animal.name == all[0].name && about.facts.iter().any(|f| f[0] == "Travels"));
        assert!(v.animal(&body, "gryphon").unwrap_err().0.contains("gryphon"));
        let l = v.loaded(&body).unwrap().unwrap();
        let here = |cell| {
            let at = l.grid.center(cell).to_lat_lon();
            v.here(&body, at.lat_deg, at.lon_deg, None).unwrap().animals
        };
        let lives = l.living().unwrap().how_many(l.products.creatures().unwrap());
        let most = l.grid.cells().max_by_key(|&c| lives[c as usize]).unwrap();
        let there = here(most).iter().filter(|r| !r.told.is_empty() && r.told != "driven out").count();
        assert!(there > 5 && there == usize::from(lives[most as usize]), "{there}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
