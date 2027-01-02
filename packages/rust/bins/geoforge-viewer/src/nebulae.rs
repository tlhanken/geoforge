//! Nebulae as the viewer shows them ([`geoforge_deep_sky::nebulae`]): round a galaxy's home star
//! for its view, round a system for the stars around it. They are not places of their own:
//! each is named by what makes it and leads to the star that lights or left it. A galaxy's
//! globular clusters are drawn the same way ([`dots::globulars`]).

use crate::{Result, ViewError, Viewer, star_id};
use geoforge_core::address::{Address, Level, StarRef};
use geoforge_deep_sky::nebulae;
use geoforge_universe::dots::{self, DeepSkyDot};

/// How far round a galaxy's home star its view shows nebulae, pc.
pub const GALAXY_REACH_PC: f64 = 3000.0;
/// How far round a system the stars around it list nebulae, pc.
pub const STARS_REACH_PC: f64 = 500.0;

impl Viewer {
    /// The nebulae round `address`: within [`GALAXY_REACH_PC`] of a galaxy's home star for a
    /// galaxy, within [`STARS_REACH_PC`] of a system (or body) for anything deeper; nearest
    /// first.
    ///
    /// # Errors
    /// If the galaxy or system cannot be generated, or has no place.
    pub fn nebulae(&self, address: &Address) -> Result<Vec<DeepSkyDot>> {
        let g = self.galaxy(address)?;
        let galaxy = address.up_to(Level::Galaxy);
        let (centre, reach) = if address.level() == Level::Galaxy {
            let Some(home) = self.home_star(&galaxy) else { return Ok(Vec::new()) };
            (self.place_of(&home)?, GALAXY_REACH_PC)
        } else {
            (self.place_of(&address.up_to(Level::System))?, STARS_REACH_PC)
        };
        let found = if reach == GALAXY_REACH_PC { g.nebulae.get_or_init(|| nebulae::near(g.field.sectors(), centre, reach)).clone() } else { nebulae::near(g.field.sectors(), centre, reach) };
        let exotics = self.exotics().unwrap_or_default();
        Ok(found
            .iter()
            .map(|n| {
                let star = n.star.map(|id| (galaxy.star(StarRef::Star(id)), g.field.name_of(&id)));
                dots::nebula(n, centre, star, &exotics)
            })
            .collect())
    }

    /// Where system `address`'s star is in its galaxy, pc.
    fn place_of(&self, address: &Address) -> Result<[f64; 3]> {
        let g = self.galaxy(address)?;
        match star_id(address) {
            Some(id) => Ok(g.field.star(&id).ok_or_else(|| ViewError(format!("no star {id}")))?.position_pc),
            None => self.system(address)?.system.root.site.and_then(|s| s.position_pc).ok_or_else(|| ViewError("the system has no place".into())),
        }
    }
}
