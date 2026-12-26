//! Painting geologic ground on exported maps moves the heightmap, as a person would do it:
//! export, add a row to the table, paint with its colour, import, generate.

use geoforge_body::Archetype;
use geoforge_core::UnitVec3;
use geoforge_core::grid::{Cell, Grid, GridSpec, distance_field};
use geoforge_core::key::Key;
use geoforge_core::product::{LayerId, ProductId};
use geoforge_core::seed::Seed;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_products::Products;
use geoforge_products::surface::{CrustType, GeologicProvince as G};
use geoforge_store::World;
use geoforge_strokes::{GROUNDS, Stroke, Tool, world as paint};
use serde_json::{Value, json};
use std::path::Path;

const W: usize = 256;
/// The paint's size, cells.
const SIZE: (usize, usize) = (20, 10);

struct Studio {
    dir: std::path::PathBuf,
    world: World,
    first: Products,
    /// The paint's corner: old, plain ground away from the poles.
    at: (usize, usize),
}

impl Drop for Studio {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn heights(world: &mut World) -> Products {
    pipe::generate(world, &GenerateOptions { until: Some(LayerId::Elevation), ..Default::default() }, |_| {}).unwrap().0
}

impl Studio {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("geoforge-paint-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let earth = Archetype::Earth.context(Key(3), "Earth");
        let new = NewWorld { seed: Seed(3), grid: GridSpec::Equirect { width: 256, height: 128 }, recipe: geoforge_systems::Recipe::Habitable, body: Some(earth), system: None, focus: None };
        let mut world = pipe::create_world(&dir, &new).unwrap();
        let first = heights(&mut world);
        let (crust, provinces) = (first.crust_type().unwrap(), first.provinces().unwrap());
        let plain = |x: usize, y: usize| {
            let c = y * W + x;
            crust.values[c] == CrustType::Continental && provinces.row_at(c as u32).is_some_and(|p| matches!(p.kind, G::Craton | G::Platform))
        };
        let at = (20..98)
            .flat_map(|y| (0..W - SIZE.0).map(move |x| (x, y)))
            .max_by_key(|&(x, y)| (0..SIZE.1).flat_map(|j| (0..SIZE.0).map(move |i| (i, j))).filter(|&(i, j)| plain(x + i, y + j)).count())
            .unwrap();
        Self { dir, world, first, at }
    }

    fn cells(&self, inset: usize) -> Vec<usize> {
        let (x, y) = self.at;
        (y + inset..y + SIZE.1 - inset).flat_map(|y| (x + inset..x + SIZE.0 - inset).map(move |x| y * W + x)).collect()
    }

    /// Paint `p` with a new row, `row`, and import it.
    fn paint(&mut self, p: ProductId, row: &Value) {
        let edit = pipe::edit_folder(&self.world);
        pipe::export(&self.world, &[p], &edit, &Default::default()).unwrap();
        let table = edit.join(format!("{}.table.json", p.name()));
        let mut rows: Vec<Value> = read(&table);
        let key = rows.iter().filter_map(|r| r["key"].as_u64()).max().unwrap_or(0) + 1;
        rows.push(json!({ "key": key, "color": "#ff00fe", "row": row }));
        std::fs::write(&table, serde_json::to_vec(&rows).unwrap()).unwrap();
        let png = edit.join(format!("{}.png", p.name()));
        let mut img = image::open(&png).unwrap().into_rgb8();
        for c in self.cells(0) {
            img.put_pixel((c % W) as u32, (c / W) as u32, image::Rgb([255, 0, 254]));
        }
        img.save(&png).unwrap();
        pipe::import(&mut self.world, p, &edit, false).unwrap();
    }

    fn mean(&self, p: &Products, inset: usize) -> f64 {
        let (z, cells) = (&p.rough_elevation().unwrap().values, self.cells(inset));
        cells.iter().map(|&c| f64::from(z[c])).sum::<f64>() / cells.len() as f64
    }

    /// The middle of the paint's height with its provinces painted as `kind`, m.
    fn painted(&mut self, kind: &str, rate: f64, age_ma: f64) -> f64 {
        self.paint(ProductId::Provinces, &province(kind, rate, age_ma));
        let p = heights(&mut self.world);
        let z = self.mean(&p, 3);
        // The other side of the world stays put (but for the sea finding its level).
        let (x, y) = self.at;
        let far = y * W + (x + W / 2) % W;
        let moved = (p.rough_elevation().unwrap().values[far] - self.first.rough_elevation().unwrap().values[far]).abs();
        assert!(moved < 20.0, "{kind}: the far side moved {moved} m");
        pipe::reset(&mut self.world, ProductId::Provinces).unwrap();
        z
    }
}

fn read(path: &Path) -> Vec<Value> {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

fn province(kind: &str, rate: f64, age_ma: f64) -> Value {
    json!({ "kind": kind, "age_ma": age_ma, "convergence_rate_cm_yr": rate, "elevation_intensity": 1.0, "intensity": 0.5, "roughness": 0.5, "width_km": 500.0 })
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-003"))]
fn painted_provinces_shape_the_heightmap() {
    let mut s = Studio::new("provinces");
    let plain = s.mean(&s.first, 3);
    let (alps, himalaya, tibet) = (s.painted("collision_orogen", 0.5, 20.0), s.painted("collision_orogen", 4.5, 20.0), s.painted("orogenic_plateau", 4.5, 30.0));
    assert!(alps > plain + 1300.0, "a slow range: {plain} -> {alps} m");
    assert!((3000.0..5000.0).contains(&(himalaya - plain)) && himalaya > alps + 1000.0, "a fast one: {plain} -> {himalaya} m, the slow {alps} m");
    assert!((3500.0..5500.0).contains(&(tibet - plain)), "a plateau: {plain} -> {tibet} m");
    let (shelf, stable) = (s.painted("extended_crust", 0.0, 150.0), s.painted("craton", 0.0, 2700.0));
    assert!(shelf < plain - 200.0, "a rifted margin: {plain} -> {shelf} m");
    assert!((stable - plain).abs() < 300.0, "stable ground stays plain: {plain} -> {stable} m");
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-002"))]
fn edits_of_one_layer_add_up() {
    let mut s = Studio::new("layered");
    s.paint(ProductId::Provinces, &province("collision_orogen", 4.5, 20.0));
    let range = heights(&mut s.world);
    // The blocks under the paint, edited after it, are drawn before it.
    s.paint(ProductId::Blocks, &json!({ "kind": "belt", "age_ma": 300.0, "strength": 0.3 }));
    let both = heights(&mut s.world);
    let c = s.cells(4)[0];
    assert_eq!(both.provinces().unwrap().row_at(c as u32).map(|p| p.kind), Some(G::CollisionOrogen));
    assert_eq!(both.blocks().unwrap().row_at(c as u32).map(|b| b.age_ma), Some(300.0));
    assert!((s.mean(&both, 3) - s.mean(&range, 3)).abs() < 600.0, "the painted range still stands");

    // The crust, painted over part of the range, holds there; the range stands beside it.
    let edit = pipe::edit_folder(&s.world);
    pipe::export(&s.world, &[ProductId::CrustThickness], &edit, &Default::default()).unwrap();
    let png = edit.join("crust_thickness.png");
    let mut img = image::open(&png).unwrap().into_luma16();
    let least = *img.pixels().min_by_key(|p| p.0[0]).unwrap();
    let (x, y) = s.at;
    for j in 0..SIZE.1 {
        for i in 0..SIZE.0 / 2 {
            img.put_pixel((x + i) as u32, (y + j) as u32, least);
        }
    }
    img.save(&png).unwrap();
    pipe::import(&mut s.world, ProductId::CrustThickness, &edit, false).unwrap();
    let all = heights(&mut s.world);
    let z = &all.rough_elevation().unwrap().values;
    let row = (y + SIZE.1 / 2) * W + x;
    assert!(z[row + 4] < 0.0 && z[row + SIZE.0 - 5] > 2500.0, "thin crust {} m, range {} m", z[row + 4], z[row + SIZE.0 - 5]);
}

/// A stored map damaged on disk is told, and made again as it was.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-008"))]
fn damaged_products_are_made_again() {
    let mut s = Studio::new("damaged");
    let bin = s.world.products_dir().join("crust_thickness.bin");
    let whole = std::fs::read(&bin).unwrap();
    let mut bytes = whole.clone();
    bytes[5000] ^= 0x40;
    std::fs::write(&bin, bytes).unwrap();
    let state = |w: &World| {
        let plan = pipe::plan(w).unwrap();
        plan.layers.iter().flat_map(|l| &l.products).find(|p| p.product == ProductId::CrustThickness).unwrap().state.clone()
    };
    assert_eq!(state(&s.world), pipe::State::Damaged);
    let again = heights(&mut s.world);
    assert_eq!(state(&s.world), pipe::State::Fresh);
    assert_eq!((std::fs::read(&bin).unwrap(), &again), (whole, &s.first));
}

/// Heights painted into ridges and valleys make rough ground of a plain, and relief painted
/// over part of it stays as painted.
#[test]
#[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-RELIEF-005"))]
fn relief_follows_painted_heights() {
    let mut s = Studio::new("relief");
    let made = |w: &mut World| pipe::generate(w, &GenerateOptions { until: Some(LayerId::Erosion), ..Default::default() }, |_| {}).unwrap().0;
    let plain = made(&mut s.world);
    let (x, y) = s.at;
    // Every other column of the paint takes one value, the rest the other.
    let paint = |w: &mut World, p: ProductId, wide: usize, values: [u16; 2]| {
        let edit = pipe::edit_folder(w);
        pipe::export(w, &[p], &edit, &Default::default()).unwrap();
        let png = edit.join(format!("{}.png", p.name()));
        let mut img = image::open(&png).unwrap().into_luma16();
        for (i, j) in (0..wide).flat_map(|i| (0..SIZE.1).map(move |j| (i, j))) {
            img.put_pixel((x + i) as u32, (y + j) as u32, image::Luma([values[i % 2]]));
        }
        img.save(&png).unwrap();
        pipe::import(w, p, &edit, false).unwrap();
        made(w)
    };
    let of = |p: &Products, i: usize| p.relief().unwrap().values[(y + SIZE.1 / 2) * W + x + i];
    // Heights run from -12 to 12 km over 16 bits: ridges at about 3000 m, valleys at 1000.
    let ridged = paint(&mut s.world, ProductId::Elevation, SIZE.0, [40_960, 35_500]);
    assert!(of(&ridged, 5) > 4.0 * of(&plain, 5), "{} -> {} m", of(&plain, 5), of(&ridged, 5));
    // Relief runs from 0 to 12 km: 733 m over half of it.
    let smoothed = paint(&mut s.world, ProductId::Relief, SIZE.0 / 2, [4_000; 2]);
    assert!((of(&smoothed, 5) - 732.4).abs() < 1.0 && (of(&smoothed, 15) - of(&ridged, 15)).abs() < 1.0, "{} and {} m", of(&smoothed, 5), of(&smoothed, 15));
    assert_eq!(smoothed.elevation(), ridged.elevation());
}

/// The painter's strokes: ground of `kind` 700 km about `at`.
fn ground(kind: G, rate_cm_yr: f64, at: (f64, f64)) -> Stroke {
    Stroke { tool: Tool::Ground { kind, rate_cm_yr, age_ma: 100.0 }, radius_km: 700.0, path: vec![at] }
}

impl Studio {
    /// The middle of the paint's plain, and the ocean's farthest place from land.
    fn land_and_sea(&self) -> ((f64, f64), (f64, f64)) {
        let g = self.world.manifest.grid.build().unwrap();
        let place = |c: Cell| {
            let p = g.center(c).to_lat_lon();
            (p.lat_deg, p.lon_deg)
        };
        let z = &self.first.rough_elevation().unwrap().values;
        let off = distance_field(&g, g.cells().filter(|&c| z[c as usize] > -1000.0), 9.0, |_| true);
        let sea = g.cells().filter(|&c| place(c).0.abs() < 50.0).max_by(|&a, &b| off[a as usize].total_cmp(&off[b as usize])).unwrap();
        (place(((self.at.1 + SIZE.1 / 2) * W + self.at.0 + SIZE.0 / 2) as Cell), place(sea))
    }

    /// The mean height within 350 km of `at`, and how far the sea's level and, over that, the
    /// ground moved at most 3000 km and more away.
    fn after(&self, p: &Products, at: (f64, f64)) -> (f64, (f64, f64)) {
        let g = self.world.manifest.grid.build().unwrap();
        let (z, was) = (&p.rough_elevation().unwrap().values, &self.first.rough_elevation().unwrap().values);
        let away = |c: Cell| g.center(c).angle_to(UnitVec3::from_lat_lon(at.0, at.1)) * 6371.0;
        let near: Vec<f64> = g.cells().filter(|&c| away(c) < 350.0).map(|c| f64::from(z[c as usize])).collect();
        let mut far: Vec<f64> = g.cells().filter(|&c| away(c) > 3000.0).map(|c| f64::from(z[c as usize] - was[c as usize])).collect();
        far.sort_by(f64::total_cmp);
        // The deep sea moves by as much as its surface does.
        let sea = far[far.len() / 2];
        let moved = (far[0] - sea).abs().max(far[far.len() - 1] - sea);
        (near.iter().sum::<f64>() / near.len() as f64, (sea.abs(), moved))
    }
}

/// Ground brushed on land and out at sea stands as its kind does, and the rest of the world
/// stays, but for the sea finding its level, and hills on low ground with it.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-003"))]
#[cfg_attr(any(), bloomery("SURFACE-CRUST-PAINTED-004"))]
#[cfg_attr(any(), bloomery("SURFACE-ELEVATION-HEIGHTS-024"))]
fn brushed_ground_stands_on_land_and_at_sea() {
    let mut s = Studio::new("brushed");
    let (land, sea) = s.land_and_sea();
    let mut brushed = |kind: G, rate: f64, at: (f64, f64)| {
        let edited = paint::paint(&mut s.world, &[ground(kind, rate, at)]).unwrap();
        assert!(matches!(edited[..], [(ProductId::Provinces, cells)] if cells > 25), "{edited:?}");
        let p = heights(&mut s.world);
        let (height, (sea, moved)) = s.after(&p, at);
        assert!(sea < 40.0 && moved < 40.0, "{kind:?} at {at:?}: the sea moved {sea:.0} m and the far side {moved:.0} m over that");
        assert_eq!((p.plates(), p.crust_type()), (s.first.plates(), s.first.crust_type()), "the plates and their crust stay");
        paint::unpaint(&mut s.world).unwrap();
        height
    };
    let (plain, range, sunk) = (brushed(G::Platform, 0.0, land), brushed(G::CollisionOrogen, 3.0, land), brushed(G::AbyssalPlain, 0.0, land));
    assert!((2500.0..4000.0).contains(&(range - plain)), "a range on land: {plain:.0} -> {range:.0} m");
    assert!(sunk < -3000.0, "a sea dug in land: {sunk:.0} m");
    let (isle, range) = (brushed(G::Platform, 0.0, sea), brushed(G::CollisionOrogen, 3.0, sea));
    assert!((0.0..1000.0).contains(&isle), "a plain raised from the sea: {isle:.0} m");
    assert!((2500.0..4500.0).contains(&(range - isle)), "a range at sea: {isle:.0} -> {range:.0} m");
    // With its paint off, the world is the one it was.
    assert!(heights(&mut s.world) == s.first);
}

/// Strokes go on top of the edits a world has, whether it was generated with them or not, and
/// erasing them all leaves no edit.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-004"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-005"))]
fn strokes_add_to_a_worlds_edits() {
    let mut s = Studio::new("strokes");
    let (land, _) = s.land_and_sea();
    let raise = |metres: f64, at: (f64, f64)| Stroke { tool: Tool::Raise { by: metres, map: ProductId::RoughElevation }, radius_km: 500.0, path: vec![at] };
    let at = |p: &Products, (lat, lon): (f64, f64)| {
        let g = p.rough_elevation().unwrap().grid.build().unwrap();
        f64::from(p.rough_elevation().unwrap().values[g.locate(UnitVec3::from_lat_lon(lat, lon)) as usize])
    };
    let was = at(&s.first, land);
    // Twice before the world is generated, once after.
    paint::paint(&mut s.world, &[raise(500.0, land)]).unwrap();
    paint::paint(&mut s.world, &[raise(200.0, land)]).unwrap();
    let up = heights(&mut s.world);
    assert!((at(&up, land) - was - 700.0).abs() < 1.0, "{was} -> {} m", at(&up, land));
    paint::paint(&mut s.world, &[raise(-300.0, land)]).unwrap();
    let down = heights(&mut s.world);
    assert!((at(&down, land) - was - 400.0).abs() < 1.0, "{was} -> {} m", at(&down, land));
    assert!(paint::painted(&s.world).unwrap().iter().filter(|&&on| on).count() > 20);
    // Erased, there is no edit, and the world is the one it was.
    let edited = paint::paint(&mut s.world, &[Stroke { tool: Tool::Erase, radius_km: 900.0, path: vec![land] }]).unwrap();
    assert!(edited.iter().all(|&(_, cells)| cells == 0), "{edited:?}");
    assert!(!paint::painted(&s.world).unwrap().contains(&true));
    assert!(heights(&mut s.world) == s.first);
}

/// Reset before the world is generated again, a product is at once what the world made.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-006"))]
fn reset_forgets_an_edit_at_once() {
    let mut s = Studio::new("reset");
    let (land, _) = s.land_and_sea();
    paint::paint(&mut s.world, &[Stroke { tool: Tool::Raise { by: 900.0, map: ProductId::RoughElevation }, radius_km: 500.0, path: vec![land] }]).unwrap();
    assert!(heights(&mut s.world) != s.first);
    pipe::reset(&mut s.world, ProductId::RoughElevation).unwrap();
    assert_eq!(s.world.load_products().unwrap().rough_elevation(), s.first.rough_elevation());
}

/// A world of another making offers no ground to brush, and refuses strokes of it.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-007"))]
fn a_world_offers_what_it_can_be_painted_with() {
    let s = Studio::new("offers");
    let offered = paint::brushes(&s.world).unwrap();
    assert!(offered.heights && offered.plates && offered.grounds.len() == GROUNDS.len());
    let dir = std::env::temp_dir().join(format!("geoforge-paint-moon-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let new = NewWorld {
        seed: Seed(3),
        grid: GridSpec::Equirect { width: 64, height: 32 },
        recipe: geoforge_systems::Recipe::Habitable,
        body: Some(Archetype::Moon.context(Key(3), "Moon")),
        system: None,
        focus: None,
    };
    let mut moon = pipe::create_world(&dir, &new).unwrap();
    assert!(!paint::brushes(&moon).unwrap().heights, "nothing until it is generated");
    heights(&mut moon);
    let offered = paint::brushes(&moon).unwrap();
    assert!(offered.heights && !offered.plates && offered.grounds.is_empty());
    assert!(paint::paint(&mut moon, &[ground(G::Platform, 0.0, (0.0, 0.0))]).is_err());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Which way a plate goes under strokes not kept, a plate driven the other way and a new one
/// cut from it: the ground by them changes, the continents stay, and erased it is as it was.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-008"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PAINTING-009"))]
fn plates_change_hands_and_ways() {
    let mut s = Studio::new("plates");
    let had = paint::plates(&s.world, &[]).unwrap();
    assert!(had.plates.len() > 4 && !had.afresh, "{had:?}");
    let grid = s.world.manifest.grid.build().unwrap();
    let there = |(lat, lon): (f64, f64)| UnitVec3::from_lat_lon(lat, lon);
    // The plate with the longest arrow turns back, and loses ground to a new one.
    let a = had.plates.iter().max_by(|a, b| a.cm_yr.total_cmp(&b.cm_yr)).unwrap();
    let back = there(a.from).travel(there(a.from).bearing_to(there(a.to)) + 180.0, 1500.0 / 6371.0).to_lat_lon();
    let strokes = [
        Stroke { tool: Tool::Drive { plate: a.plate }, radius_km: 100.0, path: vec![a.from, (back.lat_deg, back.lon_deg)] },
        Stroke { tool: Tool::Plate { plate: Some(had.new.plate) }, radius_km: 900.0, path: vec![a.from] },
    ];
    let stamp = s.world.stamp();
    let told = paint::plates(&s.world, &strokes).unwrap();
    assert!(told.plates.len() == had.plates.len() + 1 && s.world.stamp() == stamp, "told, and nothing kept");
    // A way alone is an edit, though no cell changes hands.
    assert_eq!(paint::paint(&mut s.world, &strokes[..1]).unwrap()[0], (ProductId::Plates, 1));
    paint::paint(&mut s.world, &strokes[1..]).unwrap();
    assert_eq!(format!("{:?}", paint::plates(&s.world, &[]).unwrap()), format!("{told:?}"), "kept as told");
    let p = heights(&mut s.world);
    assert_eq!(format!("{:?}", paint::plates(&s.world, &[]).unwrap()), format!("{told:?}"), "and as generated");
    assert!(p.crust_type() == s.first.crust_type(), "the continents stay");
    let (z, was) = (&p.rough_elevation().unwrap().values, &s.first.rough_elevation().unwrap().values);
    let old = &s.first.plates().unwrap().owner.values;
    let near = distance_field(&grid, grid.cells().filter(|&c| old[c as usize] == a.plate), 9.0, |_| true);
    let moved = |on: &dyn Fn(f64) -> bool| {
        let d: Vec<f64> = grid.cells().filter(|&c| on(near[c as usize] * 6371.0)).map(|c| f64::from((z[c as usize] - was[c as usize]).abs())).collect();
        d.iter().sum::<f64>() / d.len() as f64
    };
    let (by, far) = (moved(&|km| km < 500.0), moved(&|km| km > 2000.0));
    assert!(by > 100.0 && far < 60.0, "the ground moved {by:.0} m by the plate and {far:.0} m far from it");
    paint::unpaint(&mut s.world).unwrap();
    assert!(heights(&mut s.world) == s.first, "as if never painted");
}
