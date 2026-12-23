//! Painting a world: brush strokes ([`geoforge_strokes`]) drawn on its ground and heights and
//! kept as edits, the same as those an exported map brings back.

use crate::{Implementation, PipelineError, Result, bases_dir, filler, load_patch, registry, reset};
use geoforge_core::grid::Grid;
use geoforge_core::product::{Hash, LayerId, ProductId, Source};
use geoforge_files::write_whole;
use geoforge_products::surface::Category;
use geoforge_products::{ProductData, Products};
use geoforge_store::edit::{self, View};
use geoforge_store::{World, codec};
pub use geoforge_strokes::Stroke;
use geoforge_strokes::{Canvas, GROUNDS, Ground, PAINTED, Tool};

/// What there is to paint a world with.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Brushes {
    /// The kinds of ground, where the ground is shaped by plates.
    pub grounds: Vec<Offered>,
    pub heights: bool,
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

/// What `world` can be painted with: nothing until it is generated.
///
/// # Errors
/// On unreadable files.
pub fn brushes(world: &World) -> Result<Brushes> {
    let body = world.load_body()?;
    let plates = registry::select(LayerId::Geology, &body).is_ok_and(|i| i == Implementation::Geology);
    let grounds = if plates && world.has_product(ProductId::Provinces) { GROUNDS.map(|ground| Offered { ground, colour: ground.kind.color() }).to_vec() } else { Vec::new() };
    Ok(Brushes { grounds, heights: world.has_product(ProductId::RoughElevation), radius_km: body.exterior.radius_km })
}

/// Draw `strokes` on `world`'s maps and keep them as edits, on top of those it has. Returns the
/// edited maps and how many cells of each differ from what the world makes; the world follows
/// when it is generated again.
///
/// # Errors
/// If a stroke is not sound, the world has nothing to paint, or on IO errors.
pub fn paint(world: &mut World, strokes: &[Stroke]) -> Result<Vec<(ProductId, usize)>> {
    geoforge_strokes::check(strokes).map_err(PipelineError::Invalid)?;
    let has = brushes(world)?;
    let possible = |t: &Tool| match t {
        Tool::Ground { .. } => !has.grounds.is_empty(),
        Tool::Raise { .. } | Tool::Level | Tool::Smooth => has.heights,
        Tool::Erase => true,
    };
    if !strokes.iter().all(|s| possible(&s.tool)) {
        return Err(PipelineError::Invalid("this world has no such ground or heights to paint: generate it first".into()));
    }
    let _lock = world.lock()?;
    let (body, grid, ctx) = (world.load_body()?, world.manifest.grid.build()?, world.load_products()?);
    let fill = filler(world.manifest.root_seed, &body, &grid, &ctx);
    let mut canvas = Canvas { grid: &grid, radius_km: body.exterior.radius_km, made: Products::new(), painted: Products::new() };
    for p in PAINTED {
        if let Some((made, painted)) = under_paint(world, p, &fill)? {
            canvas.made.insert(made);
            canvas.painted.insert(painted);
        }
    }
    strokes.iter().for_each(|s| canvas.draw(s));
    let mut edited = Vec::new();
    for p in PAINTED {
        if let (Some(made), Some(painted)) = (canvas.made.get(p), canvas.painted.get(p)) {
            edited.push((p, keep(world, made, painted)?));
        }
    }
    world.save_manifest()?;
    Ok(edited)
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

/// Keep `painted` as the edit of what the world `made`: how many of its cells differ.
fn keep(world: &mut World, made: &ProductData, painted: &ProductData) -> Result<usize> {
    let p = made.id();
    let patch = edit::diff(made, &View::of(painted)?)?;
    let cells = patch.cell_count();
    let edits = world.edits_dir();
    std::fs::create_dir_all(&edits)?;
    let file = edits.join(format!("{}.patch.json", p.name()));
    let source = match world.manifest.source(p) {
        Source::Authored { .. } => {
            if cells > 0 {
                codec::write_canonical(&edits, painted, Hash([0; 32]))?;
            }
            return Ok(cells);
        }
        Source::Generate { params } | Source::Patched { params, .. } if cells == 0 => {
            let _ = std::fs::remove_file(&file);
            Source::Generate { params }
        }
        Source::Generate { params } | Source::Patched { params, .. } => {
            write_whole(&file, serde_json::to_string(&patch)?)?;
            Source::Patched { params, base: patch.base, patch: format!("edits/{}.patch.json", p.name()) }
        }
    };
    world.manifest.sources.insert(p.name().into(), source);
    Ok(cells)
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

/// Take all paint off `world`'s ground and heights; maps given whole stay.
///
/// # Errors
/// On IO errors.
pub fn unpaint(world: &mut World) -> Result<()> {
    for (p, _) in painted_maps(world) {
        reset(world, p)?;
    }
    Ok(())
}
