use geoforge_core::grid::GridSpec;
use geoforge_core::key::Key;
use geoforge_core::product::{Hash, ProductId};
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_products::ProductData;
use geoforge_products::surface::{BiomeClass, Lake};
use geoforge_store::codec;
use geoforge_store::edit::{self, BodyRef};

const G: GridSpec = GridSpec::Equirect { width: 64, height: 32 };

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("geoforge-store-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn elevation() -> ProductData {
    ProductData::Elevation(Field::from_values(G, (0..G.cell_count()).map(|i| (i as f32 * 7.3) % 9000.0 - 4500.0).collect()))
}

fn lakes() -> ProductData {
    let mut t = Table::new();
    t.insert(Key(1), Lake { surface_elevation_m: 120.0, endorheic: false });
    t.insert(Key(2), Lake { surface_elevation_m: -20.0, endorheic: true });
    let owner = (0..G.cell_count() as u32)
        .map(|i| {
            if i % 50 == 0 {
                1
            } else if i % 77 == 0 {
                2
            } else {
                0
            }
        })
        .collect();
    ProductData::Lakes(Partition { owner: Field::from_values(G, owner), table: t })
}

/// A catalog: three kinds, the third unused.
fn biomes() -> ProductData {
    let class = |slug: &str, color| BiomeClass { slug: slug.into(), name: slug.into(), color, tags: Vec::new() };
    let mut t = Table::new();
    t.insert(Key(1), class("ocean", [28, 62, 120]));
    t.insert(Key(2), class("savanna", [200, 180, 80]));
    t.insert(Key(3), class("glowcap", [90, 58, 138]));
    let owner = (0..G.cell_count() as u32).map(|i| if i % 3 == 0 { 1 } else { 2 }).collect();
    ProductData::Biome(Partition { owner: Field::from_values(G, owner), table: t })
}

#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-001"))]
fn canonical_roundtrip_is_lossless() {
    let d = tmp("canon");
    for data in [elevation(), lakes(), biomes()] {
        let h = codec::write_canonical(&d, &data, Hash([7; 32])).unwrap();
        let back = codec::read_canonical(&d, data.id(), G).unwrap();
        assert_eq!(back, data);
        assert_eq!(codec::content_hash(&back).unwrap(), h);
        assert_eq!(codec::read_provenance(&d, data.id()), Some(Hash([7; 32])));
    }
    // A different grid is refused.
    assert!(codec::read_canonical(&d, ProductId::Elevation, GridSpec::Equirect { width: 32, height: 16 }).is_err());
}

#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-001"))]
fn untouched_export_imports_as_empty_patch() {
    let d = tmp("noop");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    for data in [elevation(), lakes(), biomes()] {
        edit::export_view(&d, &data, &body, &Default::default()).unwrap();
        let v = edit::read_view(&d, data.id(), G, None).unwrap();
        let p = edit::diff(&data, &v).unwrap();
        assert_eq!(p.cell_count(), 0, "{}", data.id());
        assert!(p.rows.is_empty());
    }
    assert!(d.join("elevation.pgw").exists() && d.join("elevation.prj").exists());
}

#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-002"))]
fn painted_edits_become_a_patch_that_rebases() {
    let d = tmp("paint");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let base = elevation();
    edit::export_view(&d, &base, &body, &Default::default()).unwrap();
    // "Paint" a 4x4 block 1000 m higher.
    let mut img = image::open(d.join("elevation.png")).unwrap().into_luma16();
    let step = 24000.0 / 65535.0;
    for y in 10..14 {
        for x in 20..24 {
            let p = img.get_pixel_mut(x, y);
            p.0[0] = (f64::from(p.0[0]) + 1000.0 / step).round() as u16;
        }
    }
    img.save(d.join("elevation.png")).unwrap();
    let v = edit::read_view(&d, ProductId::Elevation, G, None).unwrap();
    let patch = edit::diff(&base, &v).unwrap();
    assert_eq!(patch.cell_count(), 16);
    assert_eq!(patch.runs.len(), 4);

    // Same base: applies exactly.
    let mut same = base.clone();
    let a = edit::apply(&mut same, &patch, &edit::no_fill()).unwrap();
    assert!(!a.rebased && a.orphaned == 0);
    let (ProductData::Elevation(b), ProductData::Elevation(s)) = (&base, &same) else { unreachable!() };
    let c = 12 * 64 + 21;
    assert!((s.values[c] - b.values[c] - 1000.0).abs() < 0.5);
    assert_eq!(s.values[0], b.values[0]);

    // Regenerated base (everything shifted 50 m): the edit rides on top.
    let ProductData::Elevation(mut moved) = base.clone() else { unreachable!() };
    moved.values.iter_mut().for_each(|v| *v += 50.0);
    let mut moved = ProductData::Elevation(moved);
    let a = edit::apply(&mut moved, &patch, &edit::no_fill()).unwrap();
    assert!(a.rebased);
    let ProductData::Elevation(m) = &moved else { unreachable!() };
    assert!((m.values[c] - b.values[c] - 1050.0).abs() < 0.5);
}

#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-003"))]
fn partition_paint_with_new_key() {
    let d = tmp("part");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let base = lakes();
    edit::export_view(&d, &base, &body, &Default::default()).unwrap();
    // Add a lake: new table row with a new colour, painted over a block.
    let mut rows: Vec<edit::TableRow> = serde_json::from_str(&std::fs::read_to_string(d.join("lakes.table.json")).unwrap()).unwrap();
    rows.push(edit::TableRow { key: Key(9), color: "#ff00ff".into(), row: Some(serde_json::json!({"surface_elevation_m": 300.0, "endorheic": false})) });
    std::fs::write(d.join("lakes.table.json"), serde_json::to_string(&rows).unwrap()).unwrap();
    let mut img = image::open(d.join("lakes.png")).unwrap().into_rgb8();
    for y in 2..5 {
        for x in 2..5 {
            img.put_pixel(x, y, image::Rgb([255, 0, 255]));
        }
    }
    // An anti-aliased edge pixel snaps to the nearest palette colour.
    img.put_pixel(5, 3, image::Rgb([250, 4, 250]));
    img.save(d.join("lakes.png")).unwrap();
    let v = edit::read_view(&d, ProductId::Lakes, G, None).unwrap();
    assert_eq!(v.snapped, 1);
    let patch = edit::diff(&base, &v).unwrap();
    assert_eq!(patch.rows.len(), 1);
    let mut out = base.clone();
    edit::apply(&mut out, &patch, &edit::no_fill()).unwrap();
    let ProductData::Lakes(l) = &out else { unreachable!() };
    l.validate().unwrap();
    assert_eq!(l.owner.values[3 * 64 + 3], 9);
    assert_eq!(l.owner.values[3 * 64 + 5], 9);
    assert!(l.table.get(Key(9)).is_some());

    // Authored from the same view.
    let authored = edit::view_to_product(&v, G, &edit::no_fill()).unwrap();
    assert_eq!(authored, out);
}

#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-002"))]
fn vector_field_views_round_trip() {
    let d = tmp("vec");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let v: Vec<[f32; 2]> = (0..G.cell_count()).map(|i| [((i % 17) as f32 - 8.0) * 1.5, ((i % 11) as f32 - 5.0) * 2.0]).collect();
    let data = ProductData::WindJul(Field::from_values(G, v));
    let h = codec::write_canonical(&d, &data, Hash([1; 32])).unwrap();
    assert_eq!(codec::read_canonical(&d, ProductId::WindJul, G).unwrap(), data);
    assert_eq!(codec::content_hash(&data).unwrap(), h);
    edit::export_view(&d, &data, &body, &Default::default()).unwrap();
    let view = edit::read_view(&d, ProductId::WindJul, G, None).unwrap();
    let patch = edit::diff(&data, &view).unwrap();
    assert_eq!(patch.cell_count(), 0);
    // Turn the wind around in one cell: a two-component delta.
    let mut img = image::open(d.join("wind_jul.png")).unwrap().into_rgb16();
    let px = img.get_pixel_mut(5, 5);
    px.0[0] = 65535 - px.0[0];
    img.save(d.join("wind_jul.png")).unwrap();
    let view = edit::read_view(&d, ProductId::WindJul, G, None).unwrap();
    let patch = edit::diff(&data, &view).unwrap();
    assert_eq!(patch.cell_count(), 1);
    let mut out = data.clone();
    edit::apply(&mut out, &patch, &edit::no_fill()).unwrap();
    let (ProductData::WindJul(a), ProductData::WindJul(b)) = (&data, &out) else { unreachable!() };
    let c = 5 * 64 + 5;
    assert!((a.values[c][0] + b.values[c][0]).abs() < 0.01, "{:?} {:?}", a.values[c], b.values[c]);
    assert_eq!(a.values[c][1], b.values[c][1]);
}

/// Catalog views paint in each row's own colour, keep unused rows, and take new kinds from
/// added rows.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-004"))]
fn catalog_views_keep_and_add_kinds() {
    let d = tmp("catalog");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let base = biomes();
    edit::export_view(&d, &base, &body, &Default::default()).unwrap();
    let side: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(d.join("biome.edit.json")).unwrap()).unwrap();
    let entries = side["encoding"]["entries"].as_array().unwrap();
    assert!(entries.iter().any(|e| e["color"] == "#5a3a8a" && e["name"] == "glowcap"), "row colour is the palette colour");

    // Add a kind and paint the first row with it.
    let table_path = d.join("biome.table.json");
    let mut rows: Vec<serde_json::Value> = serde_json::from_str(&std::fs::read_to_string(&table_path).unwrap()).unwrap();
    rows.push(serde_json::json!({ "key": 101, "color": "#ff00aa", "row": { "slug": "ashlands", "name": "Ashlands", "color": "#ff00aa" } }));
    std::fs::write(&table_path, serde_json::to_string(&rows).unwrap()).unwrap();
    let png = d.join("biome.png");
    let mut img = image::open(&png).unwrap().into_rgb8();
    for x in 0..64 {
        img.put_pixel(x, 0, image::Rgb([0xff, 0x00, 0xaa]));
    }
    img.save(&png).unwrap();

    let v = edit::read_view(&d, ProductId::Biome, G, None).unwrap();
    let edited = edit::view_to_product(&v, G, &edit::no_fill()).unwrap();
    let ProductData::Biome(pt) = &edited else { panic!() };
    assert_eq!(pt.table.rows.len(), 4, "unused glowcap kept, ashlands added");
    assert_eq!(pt.owner.values[0], 101);
    assert_eq!(pt.table.rows[&Key(101)].color, [0xff, 0x00, 0xaa]);

    // As a patch on the original, the unused row survives too.
    let patch = edit::diff(&base, &v).unwrap();
    assert_eq!(patch.cell_count(), 64);
    let mut again = base.clone();
    edit::apply(&mut again, &patch, &edit::no_fill()).unwrap();
    let ProductData::Biome(pt) = &again else { panic!() };
    assert!(pt.table.rows.contains_key(&Key(3)) && pt.table.rows.contains_key(&Key(101)));
}

/// Views exported larger than the grid and with polar caps come back unchanged when left
/// alone; a view resized to any 2:1 size still imports; other shapes are refused.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-005"))]
fn scaled_views_and_caps_round_trip() {
    let d = tmp("scaled");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let opts = edit::ViewOptions { scale: 3, caps: true };
    for data in [elevation(), lakes(), biomes()] {
        let files = edit::export_view(&d, &data, &body, &opts).unwrap();
        let name = data.id().name();
        assert!(files.contains(&format!("{name}.north.png")) && d.join(format!("{name}.south.prj")).exists());
        let v = edit::read_view(&d, data.id(), G, Some(&data)).unwrap();
        assert_eq!(v.resampled_from, Some((192, 96)));
        assert_eq!((v.cap_cells, edit::diff(&data, &v).unwrap().cell_count()), (0, 0), "{name}");
    }
    // Caps need the export's baseline.
    assert!(edit::read_view(&d, ProductId::Elevation, G, None).is_err());
    std::fs::remove_file(d.join("elevation.north.png")).unwrap();
    std::fs::remove_file(d.join("elevation.south.png")).unwrap();
    let img = image::open(d.join("elevation.png")).unwrap();
    img.resize_exact(256, 128, image::imageops::FilterType::Nearest).save(d.join("elevation.png")).unwrap();
    let base = elevation();
    let v = edit::read_view(&d, ProductId::Elevation, G, None).unwrap();
    assert_eq!(edit::diff(&base, &v).unwrap().cell_count(), 0);
    img.resize_exact(200, 128, image::imageops::FilterType::Nearest).save(d.join("elevation.png")).unwrap();
    assert!(edit::read_view(&d, ProductId::Elevation, G, None).is_err());
}

/// Painting a new kind around the north pole in its cap view patches only the cells there.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-009"))]
fn painting_the_pole_in_a_cap() {
    let d = tmp("cap");
    let body = BodyRef { name: "Test".into(), radius_km: 6371.0 };
    let base = biomes();
    edit::export_view(&d, &base, &body, &edit::ViewOptions { scale: 1, caps: true }).unwrap();
    let path = d.join("biome.north.png");
    let mut img = image::open(&path).unwrap().into_rgb8();
    let n = img.width();
    let r = f64::from(n) / 2.0;
    for y in 0..n {
        for x in 0..n {
            // Within 10° of the pole: a third of the cap's radius.
            if (f64::from(x) + 0.5 - r).hypot(f64::from(y) + 0.5 - r) < r / 3.0 {
                img.put_pixel(x, y, image::Rgb([90, 58, 138]));
            }
        }
    }
    img.save(&path).unwrap();
    let v = edit::read_view(&d, ProductId::Biome, G, Some(&base)).unwrap();
    assert!(v.cap_cells >= 64, "{}", v.cap_cells); // at least the top row
    let mut out = base.clone();
    edit::apply(&mut out, &edit::diff(&base, &v).unwrap(), &edit::no_fill()).unwrap();
    let (ProductData::Biome(a), ProductData::Biome(b)) = (&base, &out) else { unreachable!() };
    for (c, (x, y)) in a.owner.values.iter().zip(&b.owner.values).enumerate() {
        let lat = 90.0 - ((c / 64) as f64 + 0.5) * 180.0 / 32.0;
        // Cells well inside the disc take the paint; cells well outside keep their kind (the
        // cap's pixels are coarse at this grid size, so the rim may go either way).
        if lat > 83.0 {
            assert_eq!(*y, 3, "cell {c} at {lat}°");
        } else if lat < 78.0 {
            assert_eq!(x, y, "cell {c} at {lat}° changed");
        }
    }
}

/// A new universe's exotics.toml is a commented template that lists nothing; written, it is
/// read and checked; a fault is named.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-002"))]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-003"))]
fn fictional_materials_are_read_and_checked() {
    let dir = tmp("exotics");
    let u = geoforge_store::UniverseDir::create(&dir, geoforge_core::address::Address::universe(geoforge_core::seed::Seed(3))).unwrap();
    assert!(u.exotics().unwrap().materials.is_empty(), "the template lists nothing");
    let template = std::fs::read_to_string(dir.join("exotics.toml")).unwrap();
    // Its example, its '#' marks removed.
    let example = &template[template.find("# [[material]]").unwrap()..];
    let uncommented: String = example.lines().map(|l| l.strip_prefix('#').unwrap_or(l).trim_start()).map(|l| format!("{l}\n")).collect();
    std::fs::write(dir.join("exotics.toml"), &uncommented).unwrap();
    let list = u.exotics().unwrap();
    assert_eq!(list.materials[0].name, "Xylarium");
    assert_eq!(list.materials[0].found[0].stars, [geoforge_body::StellarStage::NeutronStar]);
    std::fs::write(dir.join("exotics.toml"), uncommented.replace("\"M\"", "\"Q\"")).unwrap();
    assert!(u.exotics().unwrap_err().to_string().contains("'Q'"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A few bytes changed in a stored product's cells or its document are noticed.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-004"))]
fn damage_is_found() {
    let d = tmp("damage");
    for data in [elevation(), lakes()] {
        codec::write_canonical(&d, &data, Hash([7; 32])).unwrap();
        assert!(codec::intact(&d, data.id()));
    }
    let bin = d.join("elevation.bin");
    let mut bytes = std::fs::read(&bin).unwrap();
    bytes[1000] ^= 1;
    std::fs::write(&bin, bytes).unwrap();
    let doc = d.join("lakes.json");
    let text = std::fs::read_to_string(&doc).unwrap();
    std::fs::write(&doc, text.replace("120.0", "121.0")).unwrap();
    for p in [ProductId::Elevation, ProductId::Lakes] {
        assert!(!codec::intact(&d, p));
        let said = codec::read_canonical(&d, p, G).unwrap_err().to_string();
        assert!(said.contains("damaged") && said.contains(p.name()), "{said}");
    }
}

/// Paint software that saves 8 bits a channel: ground nobody painted stays as exported, the
/// painted square comes in, and the import tells the step.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-010"))]
fn eight_bit_images_change_only_what_was_painted() {
    let d = tmp("eight");
    let base = elevation();
    let body = BodyRef { name: "t".into(), radius_km: 6371.0 };
    edit::export_view(&d, &base, &body, &Default::default()).unwrap();
    let png = d.join("elevation.png");
    let mut small = image::open(&png).unwrap().into_luma8();
    for y in 4..8 {
        for x in 10..20 {
            small.put_pixel(x, y, image::Luma([250]));
        }
    }
    small.save(&png).unwrap();
    let view = edit::read_view(&d, ProductId::Elevation, G, Some(&base)).unwrap();
    let (step, unit) = view.coarse.clone().expect("told");
    assert!((step - 24000.0 / 255.0).abs() < 0.1 && unit == "m", "{step} {unit}");
    assert_eq!(edit::diff(&base, &view).unwrap().cell_count(), 40);
}

/// Rivers, roads and deposits changed row by row become a patch of those rows alone, and it
/// brings the change back on what was made; a stretch going where no river is left goes too.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-EDITS-011"))]
fn rows_changed_one_by_one_are_a_patch() {
    use geoforge_core::shapes::{Edge, Network};
    use geoforge_products::surface::{GiantDeposit, RiverNode, RiverReach, Road};
    use geoforge_store::edit::View;
    fn table<T>(rows: impl IntoIterator<Item = T>) -> Table<T> {
        let mut out = Table::new();
        rows.into_iter().zip(1..).for_each(|(r, k)| out.insert(Key(k), r));
        out
    }
    let reach = |from, to| Edge { from: Key(from), to: Key(to), attrs: RiverReach { strahler_order: 1, discharge_m3_s: 5.0 } };
    let rivers = |edges| Network { nodes: table((0..4).map(|cell| RiverNode { cell, discharge_m3_s: 5.0 })), edges };
    let road = |trade| Road { from: Key(1), to: Key(2), by: "road".into(), trade, carries: Vec::new(), path: vec![[0.0, 0.0], [1.0, 1.0]] };
    let ore = |ore_mt| GiantDeposit { kind: "gold".into(), setting: "veins".into(), lat_deg: 1.0, lon_deg: 2.0, ore_mt, depth_m: 0.0, age_ma: 9.0 };
    // The second place dries up, and the third runs on to the fourth's place instead of ending.
    let mut dried = rivers(vec![reach(3, 4)]);
    dried.nodes.rows.remove(&Key(2));
    for (made, edited, rows) in [
        (ProductData::Rivers(rivers(vec![reach(1, 2), reach(2, 3)])), ProductData::Rivers(dried), 3),
        (ProductData::Roads(table([road(0.1), road(0.2)])), ProductData::Roads(table([road(0.1), road(0.9)])), 1),
        (ProductData::Deposits(table([ore(1.0), ore(2.0)])), ProductData::Deposits(table([ore(1.0)])), 1),
    ] {
        let patch = edit::diff(&made, &View::of(&edited).unwrap()).unwrap();
        assert_eq!((patch.rows.len(), patch.cell_count()), (rows, 0), "{}", made.id());
        let mut again = made.clone();
        edit::apply(&mut again, &patch, &edit::no_fill()).unwrap();
        assert_eq!(again, edited);
        assert!(edit::diff(&made, &View::of(&made).unwrap()).unwrap().rows.is_empty());
    }
}

/// A new universe has folders for animals and peoples of its own, whose one file lists none; its example is
/// read once its marks are off, and every `.toml` file beside it in the order of their names.
#[test]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-005"))]
#[cfg_attr(any(), bloomery("STORE-WORLD-PRODUCTS-006"))]
fn animals_and_peoples_come_from_folders() {
    let dir = tmp("creatures");
    geoforge_store::UniverseDir::create(&dir, geoforge_core::address::Address::universe(geoforge_core::seed::Seed(3))).unwrap();
    let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(4), "Earth");
    let manifest = geoforge_store::Manifest {
        schema_version: geoforge_core::SCHEMA_VERSION,
        code_version: String::new(),
        root_seed: geoforge_core::seed::Seed(3),
        focus: body.key,
        focus_name: body.name.clone(),
        grid: G,
        params: Default::default(),
        sources: Default::default(),
        provenance: Default::default(),
        not_applicable: Default::default(),
        address: None,
        made_with: None,
    };
    let mut world = geoforge_store::World::create(&dir.join("bodies/g/s/4"), manifest, None, &body).unwrap();
    world.universe = Some(dir.clone());
    let files = world.added_files(geoforge_store::CREATURES).unwrap();
    assert_eq!(files[0].0, "creatures/own.toml");
    assert!(files[0].1.lines().all(|l| l.is_empty() || l.starts_with('#')), "the template lists none");
    std::fs::write(dir.join("creatures/a.toml"), "without = []").unwrap();
    std::fs::write(dir.join("creatures/notes.txt"), "no animals").unwrap();
    let names: Vec<String> = world.added_files(geoforge_store::CREATURES).unwrap().into_iter().map(|f| f.0).collect();
    assert_eq!(names, ["creatures/a.toml", "creatures/own.toml"]);
    let peoples = world.added_files(geoforge_store::PEOPLES).unwrap();
    assert!(peoples.len() == 1 && peoples[0].0 == "peoples/own.toml" && peoples[0].1.lines().all(|l| l.starts_with('#')));
    let _ = std::fs::remove_dir_all(&dir);
}
