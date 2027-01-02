//! Lists of places: forts and holy places, mountain passes, giant deposits, and what is named.

use crate::{FIRST_KEY, Ground, NEAR_KM, Said, told};
use geoforge_core::key::Key;
use geoforge_core::product::ProductId;
use geoforge_core::shapes::Table;
use geoforge_products::surface::{Feature, FeatureKind, GiantDeposit, Hauled, Landmark, Pass};
use geoforge_products::{ProductData, Products};

/// Something that stands at a place.
trait Placed {
    fn at(&self) -> (f64, f64);
    fn stand(&mut self, at: (f64, f64));
}

macro_rules! placed {
    ($($t:ty),+) => {$(
        impl Placed for $t {
            fn at(&self) -> (f64, f64) {
                (self.lat_deg, self.lon_deg)
            }
            fn stand(&mut self, at: (f64, f64)) {
                (self.lat_deg, self.lon_deg) = at;
            }
        }
    )+};
}
placed!(Landmark, GiantDeposit, Feature, Pass);

/// Do the same with a list of places, whatever they are; `else` for data that is none.
macro_rules! with_places {
    ($data:expr, $t:ident => $do:expr, else $other:expr) => {
        match $data {
            ProductData::Landmarks($t) => $do,
            ProductData::Passes($t) => $do,
            ProductData::Deposits($t) => $do,
            ProductData::Features($t) => $do,
            _ => $other,
        }
    };
}

fn nearest<E: Placed>(ground: Ground<'_>, t: &Table<E>, at: (f64, f64)) -> Option<Key> {
    t.iter().map(|(k, e)| (ground.km(at, e.at()), k)).filter(|n| n.0 <= NEAR_KM).min_by(|a, b| a.0.total_cmp(&b.0)).map(|n| n.1)
}

/// Every place of a list, where it stands and what is said of it.
#[must_use]
pub fn places(data: &ProductData) -> Vec<((f64, f64), Said)> {
    let map = data.id();
    with_places!(data, t => t.rows.values().map(|e| (e.at(), crate::said(map, e))).collect(), else Vec::new())
}

/// Whether a place of `map` may stand on `cell`: seas have names too, but all else is on land.
fn may_stand(ground: Ground<'_>, map: ProductId, cell: u32) -> bool {
    map == ProductId::Features || ground.land[cell as usize]
}

/// Set down a place at `at`, on land unless it is a name: `said` of it, and for the rest as the world `about` it is.
pub fn put(ground: Ground<'_>, data: &mut ProductData, about: &Products, at: (f64, f64), said: &Said) {
    let cell = ground.cell(at);
    if !may_stand(ground, data.id(), cell) {
        return;
    }
    let key = Key(u64::from(FIRST_KEY) + u64::from(cell));
    match data {
        ProductData::Landmarks(t) => {
            let plain = Landmark {
                name: geoforge_names::name(ground.seed.for_product(ProductId::Landmarks, key).0),
                kind: "fort".into(),
                lat_deg: at.0,
                lon_deg: at.1,
                stands: "where it was set by hand".into(),
                state: None,
                faith: None,
                serves: 0.0,
            };
            let mut made = told(&plain, said);
            if made.kind == "fort" {
                made.state = about.states().and_then(|p| p.owner_of(cell));
            } else {
                made.faith = about.faiths().and_then(|p| p.owner_of(cell));
            }
            t.insert(key, made);
        }
        ProductData::Passes(t) => {
            let plain = Pass {
                name: format!("{} Pass", geoforge_names::name(ground.seed.for_product(ProductId::Passes, key).0)),
                lat_deg: at.0,
                lon_deg: at.1,
                height_m: about.elevation().map_or(0.0, |e| f64::from(e.values[cell as usize]).round()),
                climb_m: 0.0,
                joins: [[at.0, at.1]; 2],
                hauled: Hauled::Carts,
                snowed_up: 0,
            };
            t.insert(key, told(&plain, said));
        }
        ProductData::Deposits(t) => {
            let age_ma = about.rock_age().map_or(500.0, |a| f64::from(a.values[cell as usize]));
            let plain = GiantDeposit { kind: "gold".into(), setting: "set by hand".into(), lat_deg: at.0, lon_deg: at.1, ore_mt: 100.0, depth_m: 0.0, age_ma };
            t.insert(key, told(&plain, said));
        }
        // A name for the one cell it is set on.
        ProductData::Features(t) => {
            let plain = Feature {
                name: geoforge_names::name(ground.seed.for_product(ProductId::Features, key).0),
                kind: if ground.land[cell as usize] { FeatureKind::Mountains } else { FeatureKind::Sea },
                culture: about.cultures().and_then(|p| p.owner_of(cell)),
                size: ground.grid.area_sr(cell) * ground.radius_km.powi(2),
                lat_deg: at.0,
                lon_deg: at.1,
                cells: vec![[cell, 1]],
                course: Vec::new(),
            };
            t.insert(key, told(&plain, said));
        }
        _ => {}
    }
}

/// Move the place nearest to `from` to `to`, if it may stand there.
pub fn move_place(ground: Ground<'_>, data: &mut ProductData, from: (f64, f64), to: (f64, f64)) {
    if may_stand(ground, data.id(), ground.cell(to)) {
        with_places!(data, t => if let Some(e) = nearest(ground, t, from).and_then(|k| t.get_mut(k)) { e.stand(to) }, else ());
    }
}

/// Take away the place nearest to `at`, or the road.
pub fn remove(ground: Ground<'_>, data: &mut ProductData, at: (f64, f64)) {
    if let ProductData::Roads(t) = data {
        let away = |path: &[[f64; 2]]| path.iter().map(|p| ground.km(at, (p[0], p[1]))).fold(f64::INFINITY, f64::min);
        let near = t.iter().map(|(k, r)| (away(&r.path), k)).filter(|n| n.0 <= NEAR_KM).min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, k)) = near {
            t.rows.remove(&k);
        }
        return;
    }
    with_places!(data, t => if let Some(k) = nearest(ground, t, at) { t.rows.remove(&k); }, else ());
}

/// Give back what the world `made` on the cells `on`, of places or of roads that pass there.
pub fn give_back_places(ground: Ground<'_>, data: &mut ProductData, made: &ProductData, on: impl Fn(u32) -> bool) {
    if let (ProductData::Roads(t), ProductData::Roads(made)) = (&mut *data, made) {
        let passes = |path: &[[f64; 2]]| path.iter().any(|p| on(ground.cell((p[0], p[1]))));
        t.rows.retain(|_, r| !passes(&r.path));
        t.rows.extend(made.rows.iter().filter(|(_, r)| passes(&r.path)).map(|(k, r)| (*k, r.clone())));
        return;
    }
    macro_rules! back {
        ($($kind:ident),+) => {
            match (data, made) {
                $((ProductData::$kind(t), ProductData::$kind(made)) => {
                    t.rows.retain(|_, e| !on(ground.cell(e.at())));
                    t.rows.extend(made.rows.iter().filter(|(_, e)| on(ground.cell(e.at()))).map(|(k, e)| (*k, e.clone())));
                })+
                _ => {}
            }
        };
    }
    back!(Landmarks, Passes, Deposits, Features);
}

/// Whether `data` is a list of places; the one nearest to `at`, if any, then has `said` of it.
pub(crate) fn change(ground: Ground<'_>, data: &mut ProductData, at: (f64, f64), said: &Said) -> bool {
    with_places!(data, t => {
        if let Some(e) = nearest(ground, t, at).and_then(|k| t.get_mut(k)) {
            *e = told(e, said);
        }
        true
    }, else false)
}

pub(crate) fn read(ground: Ground<'_>, data: &ProductData, at: (f64, f64)) -> Option<Said> {
    let map = data.id();
    with_places!(data, t => Some(crate::said(map, t.get(nearest(ground, t, at)?)?)), else None)
}
