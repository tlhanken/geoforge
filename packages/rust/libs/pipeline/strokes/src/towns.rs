//! Cities and towns: founded, moved, renamed, made greater or smaller, and razed.

use crate::{Canvas, FIRST_KEY};
use geoforge_core::UnitVec3;
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_names::{Naming, Style};
use geoforge_products::ProductData;
use geoforge_products::surface::Settlement;

/// The people a town can have.
pub const PEOPLE: (f64, f64) = (100.0, 1e9);
/// What a town set by hand is said to stand by.
const BY_HAND: &str = "where it was set by hand";
/// How far from a town a stroke may begin and still mean it, km.
const NEAR_KM: f64 = 300.0;

impl Canvas<'_> {
    /// Found a town at `at` on land, called as those who live there would call it if it has no `name`.
    pub(crate) fn found(&mut self, at: (f64, f64), name: Option<&str>, people: f64) {
        let Some((cell, culture)) = self.site(at) else { return };
        let row = culture.and_then(|k| self.painted.cultures()?.table.get(k));
        let seed = self.seed.for_product(ProductId::Settlements, Key(u64::from(cell))).0;
        let name = name.map(|n| n.trim().to_owned()).or_else(|| Some(Style::of(&row?.namer, seed).ok()?.name(Naming::Town, seed))).unwrap_or_else(|| geoforge_names::name(seed));
        let town = Settlement { name, people, lat_deg: at.0, lon_deg: at.1, culture, stands: vec![BY_HAND.into()], makes: Vec::new(), sells: Vec::new(), buys: Vec::new(), serves: people };
        self.towns(|rows| {
            rows.insert(Key(u64::from(FIRST_KEY) + u64::from(cell)), town);
        });
    }

    /// Move the town nearest to `from` to `to`, if that is land.
    pub(crate) fn move_town(&mut self, from: (f64, f64), to: (f64, f64)) {
        let (Some(key), Some((_, culture))) = (self.town_at(from), self.site(to)) else { return };
        self.towns(|rows| {
            if let Some(t) = rows.get_mut(&key) {
                (t.lat_deg, t.lon_deg, t.culture) = (to.0, to.1, culture);
                t.stands = vec![BY_HAND.into()];
            }
        });
    }

    /// Give the town nearest to `at` a name, and so many people.
    pub(crate) fn change_town(&mut self, at: (f64, f64), name: Option<&str>, people: Option<f64>) {
        let Some(key) = self.town_at(at) else { return };
        self.towns(|rows| {
            if let Some(t) = rows.get_mut(&key) {
                t.people = people.unwrap_or(t.people);
                if let Some(name) = name {
                    t.name = name.trim().into();
                }
            }
        });
    }

    /// Take away the town nearest to `at`.
    pub(crate) fn raze(&mut self, at: (f64, f64)) {
        if let Some(key) = self.town_at(at) {
            self.towns(|rows| drop(rows.remove(&key)));
        }
    }

    /// Give back the towns under `under`: those there now that the world did not set there go,
    /// and those it set there return.
    pub(crate) fn give_back_towns(&mut self, under: &[(usize, f64)]) {
        let Some(made) = self.made.settlements().cloned() else { return };
        let grid = self.grid;
        let on = |t: &Settlement| under.binary_search_by_key(&(grid.locate(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)) as usize), |u| u.0).is_ok();
        self.towns(|rows| {
            rows.retain(|_, t| !on(t));
            rows.extend(made.rows.into_iter().filter(|(_, t)| on(t)));
        });
    }

    fn towns(&mut self, change: impl FnOnce(&mut std::collections::BTreeMap<Key, Settlement>)) {
        if let Some(ProductData::Settlements(mut t)) = self.painted.remove(ProductId::Settlements) {
            change(&mut t.rows);
            self.painted.insert(ProductData::Settlements(t));
        }
    }

    /// The town a stroke that begins at `at` means.
    fn town_at(&self, at: (f64, f64)) -> Option<Key> {
        let at = UnitVec3::from_lat_lon(at.0, at.1);
        let away = |t: &Settlement| at.angle_to(UnitVec3::from_lat_lon(t.lat_deg, t.lon_deg)) * self.radius_km;
        let rows = &self.painted.settlements()?.rows;
        rows.iter().map(|(k, t)| (away(t), *k)).filter(|t| t.0 <= NEAR_KM).min_by(|a, b| a.0.total_cmp(&b.0)).map(|t| t.1)
    }

    /// The cell at `at`, and whose land it is; `None` at sea.
    fn site(&self, at: (f64, f64)) -> Option<(u32, Option<Key>)> {
        let cell = self.grid.locate(UnitVec3::from_lat_lon(at.0, at.1));
        self.land[cell as usize].then(|| (cell, self.painted.cultures().and_then(|p| p.owner_of(cell))))
    }
}
