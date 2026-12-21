//! A world's stored layers loaded once, with the derived maps worked out from them kept, for
//! whatever reads a world again and again (the viewer).
//!
//! Its stamp names the stored layers as they were loaded ([`World::stamp`]): anything worked
//! out from them may be kept under it, and a world whose stamp has changed is loaded afresh.

use crate::Result;
use crate::views::{self, Map, View};
use geoforge_body::BodyContext;
use geoforge_core::grid::AnyGrid;
use geoforge_products::Products;
use geoforge_store::World;
use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

/// Derived maps kept, newest last.
const VIEWS_KEPT: usize = 8;

/// A world's stored layers, loaded.
pub struct Loaded {
    pub stamp: String,
    pub world: World,
    pub products: Products,
    pub grid: AnyGrid,
    pub body: BodyContext,
    views: Mutex<VecDeque<(View, Arc<Map>)>>,
}

impl Loaded {
    /// Load `world`'s stored layers.
    ///
    /// # Errors
    /// On unreadable files.
    pub fn load(world: World) -> Result<Self> {
        Ok(Self { stamp: world.stamp(), products: world.load_products()?, grid: world.manifest.grid.build()?, body: world.load_body()?, world, views: Mutex::default() })
    }

    /// The derived map `view`, worked out once while this is kept; `None` if the world lacks
    /// what it is read from.
    pub fn view(&self, view: View) -> Option<Arc<Map>> {
        if let Some(m) = self.views.lock().expect("views").iter().find(|(v, _)| *v == view).map(|(_, m)| Arc::clone(m)) {
            return Some(m);
        }
        let map = Arc::new(views::compute(view, &views::Source::new(&self.products, &self.grid, &self.body))?);
        let mut kept = self.views.lock().expect("views");
        kept.push_back((view, Arc::clone(&map)));
        while kept.len() > VIEWS_KEPT {
            kept.pop_front();
        }
        Some(map)
    }
}
