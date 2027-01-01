//! A world's stored layers loaded once, with the derived maps, sky and weather worked out from them kept, for
//! whatever reads a world again and again (the viewer).
//!
//! Its stamp names the stored layers as they were loaded ([`World::stamp`]): anything worked
//! out from them may be kept under it, and a world whose stamp has changed is loaded afresh.

use crate::views::{self, Map, View};
use crate::{PipelineError, Result};
use geoforge_creatures::Living;
use geoforge_ephemeris::chart::Charted;
use geoforge_store::{Snapshot, World};
use geoforge_weather::outlook::Outlook;
use std::collections::VecDeque;
use std::sync::{Arc, Mutex, OnceLock};

/// Derived maps kept, newest last.
const VIEWS_KEPT: usize = 8;

/// A world's stored layers, loaded: its [`Snapshot`], with what is worked out from it.
pub struct Loaded {
    pub stamp: String,
    pub world: World,
    layers: Snapshot,
    views: Mutex<VecDeque<(View, Arc<Map>)>>,
    sky: Once<Charted>,
    outlook: Once<Outlook>,
    living: Once<Living>,
}

/// What is worked out the first time it is asked for, or tried again if it could not be;
/// whoever asks meanwhile waits for it rather than working it out too.
struct Once<T> {
    made: OnceLock<T>,
    making: Mutex<()>,
}

impl<T> Default for Once<T> {
    fn default() -> Self {
        Self { made: OnceLock::new(), making: Mutex::new(()) }
    }
}

impl<T> Once<T> {
    fn get<E: Into<PipelineError>>(&self, make: impl FnOnce() -> std::result::Result<T, E>) -> Result<&T> {
        if let Some(made) = self.made.get() {
            return Ok(made);
        }
        let _making = self.making.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(made) = self.made.get() {
            return Ok(made);
        }
        let made = make().map_err(Into::into)?;
        Ok(self.made.get_or_init(|| made))
    }
}

impl std::ops::Deref for Loaded {
    type Target = Snapshot;
    fn deref(&self) -> &Snapshot {
        &self.layers
    }
}

impl Loaded {
    /// Load `world`'s stored layers.
    ///
    /// # Errors
    /// On unreadable files.
    pub fn load(world: World) -> Result<Self> {
        Ok(Self { stamp: world.stamp(), layers: world.snapshot()?, world, views: Mutex::default(), sky: Once::default(), outlook: Once::default(), living: Once::default() })
    }

    /// The world's sky, its unchanging part charted once while this is kept.
    ///
    /// # Errors
    /// If the world has no system.
    pub fn sky(&self) -> Result<&Charted> {
        self.sky.get(|| Charted::of(&self.world))
    }

    /// The world's weather, what its days share worked out once while this is kept.
    ///
    /// # Errors
    /// If its climate is not generated.
    pub fn outlook(&self) -> Result<&Outlook> {
        self.outlook.get(|| Outlook::of(&self.world, &self.layers))
    }

    /// The world as its animals find it, worked out once while this is kept.
    ///
    /// # Errors
    /// If its climate or its biomes are not generated.
    pub fn living(&self) -> Result<&Living> {
        self.living.get(|| Living::of(&self.products, &self.grid, &self.body))
    }

    /// The derived map `view`, worked out once while this is kept; `None` if the world lacks
    /// what it is read from.
    pub fn view(&self, view: View) -> Option<Arc<Map>> {
        if let Some(m) = self.views.lock().unwrap_or_else(std::sync::PoisonError::into_inner).iter().find(|(v, _)| *v == view).map(|(_, m)| Arc::clone(m)) {
            return Some(m);
        }
        let map = Arc::new(views::compute(view, &views::Source::new(&self.products, &self.grid, &self.body))?);
        let mut kept = self.views.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        kept.push_back((view, Arc::clone(&map)));
        while kept.len() > VIEWS_KEPT {
            kept.pop_front();
        }
        Some(map)
    }
}
