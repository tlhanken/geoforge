//! Clearing a directory away takes what geoforge made and leaves what is yours.

use geoforge_clear::{ClearError, clear, clear_each, holds_world, make_way, own_work};
use geoforge_core::address::Address;
use geoforge_core::grid::GridSpec;
use geoforge_core::seed::Seed;
use geoforge_store::{Manifest, UniverseDir, World};
use std::path::{Path, PathBuf};

/// A universe with a world in it, settings and all.
fn universe(name: &str) -> (PathBuf, World) {
    let dir = std::env::temp_dir().join(format!("geoforge-clear-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let u = UniverseDir::create(&dir, Address::universe(Seed(1))).unwrap();
    let body = geoforge_body::Archetype::Earth.context(geoforge_core::key::Key(4), "Earth");
    let settings = serde_json::json!({ "base_m": 250.0, "small": 0.000_003, "whole": 3, "of": { "mode": "one" } });
    let manifest = Manifest {
        schema_version: geoforge_core::SCHEMA_VERSION,
        code_version: String::new(),
        root_seed: Seed(1),
        focus: body.key,
        focus_name: body.name.clone(),
        grid: GridSpec::Equirect { width: 32, height: 16 },
        params: [("elevation".to_string(), settings)].into(),
        sources: Default::default(),
        provenance: Default::default(),
        not_applicable: Default::default(),
        address: None,
        made_with: None,
    };
    let w = World::create(&u.root.join("bodies").join("g").join("s").join("4"), manifest, None, &body).unwrap();
    for made in ["products/plates.bin", "renders/x.png"] {
        put(&w.body_dir().join(made));
    }
    put(&dir.join("renders").join("elevation.png"));
    (dir, w)
}

fn put(file: &Path) {
    std::fs::create_dir_all(file.parent().unwrap()).unwrap();
    std::fs::write(file, "x").unwrap();
}

/// A world nobody worked on goes, and its directory with it, even one this build cannot read;
/// a directory that is no world, and files geoforge did not put there, stay.
#[test]
#[cfg_attr(any(), bloomery("STORE-CLEARING-CLEARING-001"))]
#[cfg_attr(any(), bloomery("STORE-CLEARING-CLEARING-003"))]
fn what_was_made_goes() {
    let (dir, _) = universe("made");
    assert_eq!(own_work(&dir).unwrap(), Vec::<PathBuf>::new());
    assert_eq!(clear(&dir, false).unwrap(), Vec::<PathBuf>::new());
    assert!(!dir.exists());

    let (dir, w) = universe("unreadable");
    std::fs::write(w.root.join("world.toml"), "schema_version = 0\nfrom = \"another build\"").unwrap();
    put(&dir.join("notes.txt"));
    assert_eq!(clear(&dir, false).unwrap(), vec![dir.join("notes.txt")]);
    assert!(dir.join("notes.txt").exists() && !holds_world(&dir) && !dir.join("bodies").exists());
    assert!(clear(&dir, true).unwrap_err().to_string().contains("no universe or world"));
    assert!(dir.join("notes.txt").exists() && !make_way(&dir).unwrap());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Work of yours is named and keeps everything in place, whatever kind it is, until it is
/// told to go too.
#[test]
#[cfg_attr(any(), bloomery("STORE-CLEARING-CLEARING-002"))]
fn your_own_work_stays() {
    let (dir, mut w) = universe("own");
    let (edits, exports) = (w.edits_dir().join("elevation.patch.json"), w.root.join("edit/plates.png"));
    for file in [edits, exports, w.body_dir().join("calendar.json"), dir.join("galaxies/g/stars.json"), w.root.join("constellations.json")] {
        put(&file);
        // Folders of edits are named whole.
        let named = if file.extension().is_some_and(|e| e == "png") || file.ends_with("edits/elevation.patch.json") { file.parent().unwrap() } else { &file };
        assert_eq!(own_work(&dir).unwrap(), vec![named.strip_prefix(&dir).unwrap().to_path_buf()]);
        let refused = clear(&dir, false).unwrap_err();
        assert!(matches!(refused, ClearError::OwnWork { .. }) && refused.to_string().contains(&*named.file_name().unwrap().to_string_lossy()), "{refused}");
        std::fs::remove_file(&file).unwrap();
    }
    let template = std::fs::read_to_string(dir.join("exotics.toml")).unwrap();
    std::fs::write(dir.join("exotics.toml"), format!("{template}\n[[material]]\nname = \"Aurorite\"\n")).unwrap();
    let animals = dir.join("creatures/own.toml");
    let left_off = std::fs::read_to_string(&animals).unwrap();
    std::fs::write(&animals, "without = [\"wolf\"]").unwrap();
    assert_eq!(own_work(&dir).unwrap().len(), 2, "animals of your own are work");
    std::fs::write(&animals, left_off).unwrap();
    w = World::open(&w.root).unwrap();
    w.save_manifest().unwrap();
    assert_eq!(own_work(&dir).unwrap(), vec![PathBuf::from("exotics.toml")], "settings as they were made are nobody's work");
    w.manifest.params.get_mut("elevation").unwrap()["base_m"] = serde_json::json!(300.0);
    w.save_manifest().unwrap();
    assert_eq!(own_work(&dir).unwrap().len(), 2, "changed settings are");
    assert!(clear(&dir, false).is_err() && w.root.join("world.toml").exists() && w.products_dir().join("plates.bin").exists());
    // A world being changed is left whole, too.
    let busy = w.lock().unwrap();
    assert!(clear(&dir, true).is_err() && w.products_dir().join("plates.bin").exists());
    drop(busy);
    assert!(clear(&dir, true).unwrap().is_empty() && !dir.exists());
}

/// Of several, those that can go do; the rest are left, each with what to do about it.
#[test]
#[cfg_attr(any(), bloomery("STORE-CLEARING-CLEARING-001"))]
#[cfg_attr(any(), bloomery("STORE-CLEARING-CLEARING-002"))]
fn each_is_told() {
    let ((a, _), (b, w), (c, _)) = (universe("each-a"), universe("each-b"), universe("each-c"));
    put(&w.edits_dir().join("plates.patch.json"));
    let (told, kept) = clear_each(&[a.clone(), b.clone()], false);
    assert_eq!((told.len(), kept, a.exists(), b.exists()), (2, 1, false, true));
    assert!(told[0].starts_with("cleared") && ["earth/edits", "geoforge generate", "--edits"].iter().all(|say| told[1].contains(say)), "{told:?}");
    assert!(make_way(&b).is_err() && make_way(&c).unwrap() && !c.exists());
    assert_eq!(clear_each(std::slice::from_ref(&b), true).1, 0);
    assert!(!b.exists());
}
