//! Painting a made world: strokes drawn on its maps, peoples and towns and kept as edits, the
//! same as those an exported map brings back; and its homelands, which are a setting.

use crate::{Canvas, GROUNDS, Ground, PAINTED, Plates, SHADES, Shade, Stroke, Tool};
use geoforge_core::grid::Grid;
use geoforge_core::product::{Hash, LayerId, ProductId, Source};
use geoforge_files::write_whole;
use geoforge_marks::{self as marks, Asked, Said};
use geoforge_people::homelands::Homeland;
use geoforge_pipeline::{Implementation, PipelineError, Result, bases_dir, filler, load_patch, registry, reset};
use geoforge_products::surface::Category;
use geoforge_products::{ProductData, Products};
use geoforge_store::edit::{self, View};
use geoforge_store::{World, codec};
use std::collections::BTreeSet;

/// What there is to paint a world with.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Brushes {
    /// The kinds of ground, where the ground is shaped by plates.
    pub grounds: Vec<Offered>,
    pub heights: bool,
    pub plates: bool,
    /// The maps of one number a place.
    pub maps: Vec<Shade>,
    /// The key the next culture painted takes, where there are peoples.
    pub new_culture: Option<u32>,
    /// The naming styles there are for one.
    pub namers: Vec<&'static str>,
    /// The ways of life there are for one, beside any other name.
    pub ways: Vec<&'static str>,
    /// Where its peoples begin, set by hand or as the world drew them.
    pub homelands: Vec<Homeland>,
    pub homelands_by_hand: bool,
    pub towns: bool,
    /// The maps of kinds.
    pub kinds: Vec<Kinds>,
    /// The maps of regions, but for the plates and the peoples.
    pub regions: Vec<Regions>,
    /// The maps of what flows, and how fast it may go, m/s.
    pub flows: Vec<(ProductId, f64)>,
    /// The lists of places.
    pub places: Vec<Places>,
    /// The animals, by id and name.
    pub animals: Vec<[String; 2]>,
    pub rivers: bool,
    pub roads: bool,
    /// The world's radius, which a brush's size is measured against.
    pub radius_km: f64,
}

/// A kind of ground, and its colour on the maps.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Offered {
    #[serde(flatten)]
    pub ground: Ground,
    pub colour: [u8; 3],
}

/// A map of kinds, and the kinds it has.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Kinds {
    pub map: ProductId,
    pub kinds: Vec<marks::Kind>,
}

/// A map of regions: what may be said of one, and the key the next one painted takes, if one may
/// be made.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Regions {
    pub map: ProductId,
    pub new: Option<u32>,
    pub asked: Vec<Asked>,
}

/// A list of places, as it is with its edits: what may be said of one, and what is said of each.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Places {
    pub map: ProductId,
    pub asked: Vec<Asked>,
    pub list: Vec<Place>,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct Place {
    pub lat: f64,
    pub lon: f64,
    pub said: Said,
}

/// What `world` can be painted with: nothing until it is generated.
///
/// # Errors
/// On unreadable files.
pub fn brushes(world: &World) -> Result<Brushes> {
    let body = world.load_body()?;
    let plates = registry::select(LayerId::Geology, &body).is_ok_and(|i| i == Implementation::Geology);
    let has = |p| plates && world.has_product(p);
    let grounds = if has(ProductId::Provinces) { GROUNDS.map(|ground| Offered { ground, colour: ground.kind.color() }).to_vec() } else { Vec::new() };
    let maps = SHADES.into_iter().filter(|s| world.has_product(s.map)).collect();
    let peopled = world.has_product(ProductId::Cultures);
    let cultures = if peopled { under_paint(world, ProductId::Cultures, &edit::no_fill())? } else { None };
    let new_culture = cultures.as_ref().map(|(_, painted)| crate::peoples::next(painted));
    let by_hand = homelands_set(world);
    Ok(Brushes {
        grounds,
        heights: world.has_product(ProductId::RoughElevation),
        plates: has(ProductId::Plates),
        maps,
        new_culture,
        namers: geoforge_names::Style::names().collect(),
        ways: std::iter::once(crate::OF_ITS_LAND).chain(geoforge_folk::ways::Way::ALL.iter().map(|w| w.info().1)).collect(),
        homelands_by_hand: !by_hand.is_empty(),
        homelands: if by_hand.is_empty() { cultures.as_ref().map(|(made, _)| begun(made)).unwrap_or_default() } else { by_hand },
        towns: world.has_product(ProductId::Settlements),
        kinds: now(world, &marks::KINDS, |map, data| Kinds { map, kinds: marks::kinds(data) })?,
        regions: now(world, &marks::REGIONS, |map, data| Regions { map, new: marks::next(data), asked: marks::asked(map) })?,
        flows: marks::FASTEST.into_iter().filter(|f| world.has_product(f.0)).collect(),
        places: now(world, &marks::PLACES, |map, data| Places { map, asked: marks::asked(map), list: marks::places(data).into_iter().map(|((lat, lon), said)| Place { lat, lon, said }).collect() })?,
        animals: animals(world)?,
        rivers: world.has_product(ProductId::Rivers),
        roads: world.has_product(ProductId::Roads) && world.has_product(ProductId::Settlements),
        radius_km: body.exterior.radius_km,
    })
}

/// The world's animals, by name.
fn animals(world: &World) -> Result<Vec<[String; 2]>> {
    let Some(ProductData::Creatures(all)) = world.load_product(ProductId::Creatures)? else { return Ok(Vec::new()) };
    let mut named: Vec<[String; 2]> = all.rows.into_values().map(|c| [c.kind.id, c.kind.name]).collect();
    named.sort_by(|a, b| a[1].cmp(&b[1]));
    Ok(named)
}

/// Tell something of those of `maps` that `world` has, as they are with their edits.
fn now<T>(world: &World, maps: &[ProductId], tell: impl Fn(ProductId, &ProductData) -> T) -> Result<Vec<T>> {
    let (body, grid, ctx) = (world.load_body()?, world.manifest.grid.build()?, Products::new());
    let fill = filler(world.manifest.root_seed, &body, &grid, &ctx);
    let mut out = Vec::new();
    for &map in maps.iter().filter(|&&p| world.has_product(p)) {
        out.extend(under_paint(world, map, &fill)?.map(|(_, painted)| tell(map, &painted)));
    }
    Ok(out)
}

/// What may be said of the region of `map` at a place, or of the place on it nearest by, and
/// what is said now: by name; `None` where there is neither.
///
/// # Errors
/// On unreadable files.
pub fn told(world: &World, map: ProductId, at: (f64, f64)) -> Result<Option<Said>> {
    let (body, grid, none) = (world.load_body()?, world.manifest.grid.build()?, Products::new());
    let fill = filler(world.manifest.root_seed, &body, &grid, &none);
    let ground = marks::Ground { grid: &grid, radius_km: body.exterior.radius_km, seed: world.manifest.root_seed, land: &[], fill: &fill };
    Ok(under_paint(world, map, &fill)?.and_then(|(_, painted)| marks::read(ground, &painted, at)))
}

/// Draw `strokes` on `world`'s maps and keep them as edits, on top of those it has. Returns the
/// edited maps and how many cells and rows of each differ from what the world makes; the world follows
/// when it is generated again.
///
/// # Errors
/// If a stroke is not sound, the world has nothing to paint, or on IO errors.
pub fn paint(world: &mut World, strokes: &[Stroke]) -> Result<Vec<(ProductId, usize)>> {
    crate::check(strokes).map_err(PipelineError::Invalid)?;
    let has = brushes(world)?;
    let possible = |t: &Tool| match t.map() {
        Some(ProductId::Provinces) => !has.grounds.is_empty(),
        Some(ProductId::Plates) => has.plates,
        Some(map) => world.has_product(map),
        None => true,
    };
    if let Some(Tool::Live { animal, .. }) = strokes.iter().map(|s| &s.tool).find(|t| matches!(t, Tool::Live { animal, .. } if !has.animals.iter().any(|a| a[0] == *animal))) {
        return Err(PipelineError::Invalid(format!("no {animal} lives on this world")));
    }
    if let Some(s) = strokes.iter().find(|s| !possible(&s.tool)) {
        return Err(PipelineError::Invalid(format!("this world has no {} to paint: generate it first", s.tool.map().map_or("map", ProductId::name))));
    }
    let _lock = world.lock()?;
    let (body, grid, ctx) = (world.load_body()?, world.manifest.grid.build()?, world.load_products()?);
    let fill = filler(world.manifest.root_seed, &body, &grid, &ctx);
    let land = ctx.elevation().map_or_else(|| vec![true; grid.len()], |z| z.values.iter().map(|&z| z > 0.0).collect());
    let mut canvas = Canvas { grid: &grid, radius_km: body.exterior.radius_km, seed: world.manifest.root_seed, land, made: Products::new(), painted: Products::new(), fill: &fill };
    let changed: BTreeSet<ProductId> = strokes.iter().filter_map(|s| s.tool.map()).collect();
    let read: BTreeSet<ProductId> = strokes.iter().flat_map(|s| s.tool.reads().iter().copied()).collect();
    // Only what is painted already can be erased.
    let erases = strokes.iter().any(|s| s.tool == Tool::Erase);
    let changed: Vec<ProductId> = PAINTED.into_iter().filter(|&p| changed.contains(&p) || erases && world.manifest.source(p).is_user_made()).collect();
    for p in PAINTED.into_iter().filter(|p| changed.contains(p) || read.contains(p)) {
        if let Some((made, painted)) = under_paint(world, p, &fill)? {
            canvas.made.insert(made);
            canvas.painted.insert(painted);
        }
    }
    strokes.iter().for_each(|s| canvas.draw(s));
    let mut edited = Vec::new();
    for p in changed {
        if let (Some(made), Some(painted)) = (canvas.made.get(p), canvas.painted.get(p)) {
            edited.push((p, keep(world, made, painted)?));
        }
    }
    world.save_manifest()?;
    Ok(edited)
}

/// Which way `world`'s plates go once `strokes` are drawn on them; the world stays as it is.
///
/// # Errors
/// If a stroke is not sound, the world has no plates, or on unreadable files.
pub fn plates(world: &World, strokes: &[Stroke]) -> Result<Plates> {
    crate::check(strokes).map_err(PipelineError::Invalid)?;
    let (body, grid, none) = (world.load_body()?, world.manifest.grid.build()?, Products::new());
    let fill = filler(world.manifest.root_seed, &body, &grid, &none);
    let mut canvas = Canvas { grid: &grid, radius_km: body.exterior.radius_km, seed: world.manifest.root_seed, land: Vec::new(), made: Products::new(), painted: Products::new(), fill: &fill };
    if let Some((made, painted)) = under_paint(world, ProductId::Plates, &fill)? {
        canvas.made.insert(made);
        canvas.painted.insert(painted);
    }
    strokes.iter().filter(|s| matches!(s.tool, Tool::Plate { .. } | Tool::Drive { .. } | Tool::Erase)).for_each(|s| canvas.draw(s));
    canvas.plates().ok_or_else(|| PipelineError::Invalid("this world has no plates".into()))
}

/// Map `p` of `world` as it was made, and as it is with its edits; `None` if it is not stored.
fn under_paint(world: &World, p: ProductId, fill: &edit::Fill) -> Result<Option<(ProductData, ProductData)>> {
    let Some(stored) = world.load_product(p)? else { return Ok(None) };
    let rel = match world.manifest.source(p) {
        Source::Generate { .. } => return Ok(Some((stored.clone(), stored))),
        Source::Authored { .. } => {
            let own = codec::read_canonical(&world.edits_dir(), p, world.manifest.grid)?;
            return Ok(Some((own.clone(), own)));
        }
        Source::Patched { patch, .. } => patch,
    };
    let patch = load_patch(world, &rel)?;
    // Until the world is generated with the edit, what is stored is what was made.
    let made = if codec::content_hash(&stored)? == patch.base {
        stored
    } else {
        codec::read_canonical(&bases_dir(world), p, world.manifest.grid)
            .map_err(|e| PipelineError::Invalid(format!("{p} as it was before its edits is not at hand ({e}): generate the world from its {} layer", p.layer().name())))?
    };
    let mut painted = made.clone();
    edit::apply(&mut painted, &patch, fill)?;
    Ok(Some((made, painted)))
}

/// Keep `painted` as the edit of what the world `made`: how many of its cells and rows differ.
fn keep(world: &mut World, made: &ProductData, painted: &ProductData) -> Result<usize> {
    let p = made.id();
    let patch = edit::diff(made, &View::of(painted)?)?;
    // A plate may have only its way changed, and no ground.
    let changed = patch.cell_count() + patch.rows.len();
    let edits = world.edits_dir();
    std::fs::create_dir_all(&edits)?;
    let file = edits.join(format!("{}.patch.json", p.name()));
    let source = match world.manifest.source(p) {
        Source::Authored { .. } => {
            if changed > 0 {
                codec::write_canonical(&edits, painted, Hash([0; 32]))?;
            }
            return Ok(changed);
        }
        Source::Generate { params } | Source::Patched { params, .. } if changed == 0 => {
            let _ = std::fs::remove_file(&file);
            // What is stored is at once what was made, or the next stroke would take the paint for it.
            if let Some(provenance) = world.manifest.provenance.get(p.name()) {
                world.save_product(made, *provenance)?;
            }
            Source::Generate { params }
        }
        Source::Generate { params } | Source::Patched { params, .. } => {
            write_whole(&file, serde_json::to_string(&patch)?)?;
            Source::Patched { params, base: patch.base, patch: format!("edits/{}.patch.json", p.name()) }
        }
    };
    world.manifest.sources.insert(p.name().into(), source);
    Ok(changed)
}

/// The maps of `world` that are painted: edited over what it makes, not given whole.
fn painted_maps(world: &World) -> Vec<(ProductId, String)> {
    PAINTED
        .into_iter()
        .filter_map(|p| match world.manifest.source(p) {
            Source::Patched { patch, .. } => Some((p, patch)),
            _ => None,
        })
        .collect()
}

/// Which cells of `world` are painted, on any map.
///
/// # Errors
/// On unreadable files.
pub fn painted(world: &World) -> Result<Vec<bool>> {
    let mut on = vec![false; world.manifest.grid.build()?.len()];
    for (_, rel) in painted_maps(world) {
        for c in load_patch(world, &rel)?.cells() {
            if let Some(on) = on.get_mut(c as usize) {
                *on = true;
            }
        }
    }
    Ok(on)
}

/// Take all paint off `world`; maps given whole and homelands stay.
///
/// # Errors
/// On IO errors.
pub fn unpaint(world: &mut World) -> Result<()> {
    for (p, _) in painted_maps(world) {
        reset(world, p)?;
    }
    Ok(())
}

/// What the page sends: strokes, and the homelands if they changed.
#[derive(Debug, Clone, Default, PartialEq, serde::Deserialize)]
pub struct Painting {
    #[serde(default)]
    pub strokes: Vec<Stroke>,
    #[serde(default)]
    pub homelands: Option<Vec<Homeland>>,
}

impl Painting {
    /// From JSON.
    ///
    /// # Errors
    /// If it is not a painting.
    pub fn read(body: &[u8]) -> Result<Self> {
        serde_json::from_slice(body).map_err(|e| PipelineError::Invalid(format!("not strokes: {e}")))
    }

    /// Paint `world` by it: all of it or, if any is not sound, none.
    ///
    /// # Errors
    /// As [`paint`] and [`settle`].
    pub fn keep(&self, world: &mut World) -> Result<()> {
        if let Some(homelands) = &self.homelands {
            check_homelands(homelands)?;
        }
        paint(world, &self.strokes)?;
        self.homelands.as_ref().map_or(Ok(()), |h| settle(world, h))
    }
}

/// The most homelands a world has.
const MOST_HOMELANDS: usize = 100;
/// The setting they are.
const SETTING: &str = "peoples";

/// The homelands set by hand.
fn homelands_set(world: &World) -> Vec<Homeland> {
    let set = world.manifest.params.get(Implementation::People.name()).and_then(|p| p.get(SETTING));
    set.and_then(|h| serde_json::from_value(h.clone()).ok()).unwrap_or_default()
}

/// The homelands the cultures a world `made` began at.
fn begun(made: &ProductData) -> Vec<Homeland> {
    let ProductData::Cultures(p) = made else { return Vec::new() };
    let first = p.table.rows.values().filter(|r| r.mother.is_none() && r.name == r.family);
    first
        .map(|r| {
            let at = r.hearth.to_lat_lon();
            Homeland {
                name: Some(r.name.clone()),
                lat: at.lat_deg,
                lon: at.lon_deg,
                years: r.years,
                technology: Some(r.technology),
                kind: r.kind.clone(),
                living: r.living,
                namer: Some(r.namer.clone()),
            }
        })
        .collect()
}

fn check_homelands(homelands: &[Homeland]) -> Result<()> {
    let sound = |h: &Homeland| {
        let folk = crate::Folk { name: h.name.clone(), namer: h.namer.clone(), living: None, way: None, technology: h.technology };
        folk.check()?;
        let within = |v: f64, most: f64| (-most..=most).contains(&v);
        if within(h.lat, 90.0) && within(h.lon, 360.0) && (1.0..=1e6).contains(&h.years) { Ok(()) } else { Err("a homeland lies on the globe and began from 1 to a million years ago".to_string()) }
    };
    if homelands.len() > MOST_HOMELANDS {
        return Err(PipelineError::Invalid(format!("at most {MOST_HOMELANDS} homelands")));
    }
    homelands.iter().try_for_each(sound).map_err(PipelineError::Invalid)
}

/// Set where `world`'s peoples begin; with none, the world draws them again.
///
/// # Errors
/// If a homeland is not sound, or on IO errors.
pub fn settle(world: &mut World, homelands: &[Homeland]) -> Result<()> {
    check_homelands(homelands)?;
    let _lock = world.lock()?;
    let own = world.manifest.params.entry(Implementation::People.name().into()).or_insert_with(|| serde_json::json!({}));
    if let Some(own) = own.as_object_mut() {
        if homelands.is_empty() {
            own.remove(SETTING);
        } else {
            own.insert(SETTING.into(), serde_json::to_value(homelands)?);
        }
    }
    world.save_manifest()?;
    Ok(())
}
