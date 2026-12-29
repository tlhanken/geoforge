//! A generator whose output changes carries a new version, or worlds already made would keep
//! the old output and be told they are up to date.
//!
//! `fixtures/generator_outputs.txt` holds what each generator made of what when it was last
//! recorded. `GEOFORGE_RECORD=1 cargo test --release -p geoforge-pipeline --test versions`
//! records it again.
//!
//! Compilers and platforms round sines and powers otherwise in their last digits, so numbers are
//! compared to about four.

use geoforge_body::Archetype;
use geoforge_core::grid::GridSpec;
use geoforge_core::key::Key;
use geoforge_core::product::{Hash, LayerId, ProductId};
use geoforge_core::seed::Seed;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_store::{World, hash_parts};
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// A generator's version, and the hashes of all it read and of all it made.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Made {
    version: u32,
    read: String,
    made: String,
}

/// By the world and the generator.
type Record = BTreeMap<(String, String), Made>;

/// What a record says of the generators as they are.
#[derive(Debug, PartialEq, Eq)]
enum Verdict {
    Same,
    /// Other output of the same inputs, under the same version.
    Unversioned,
    /// The version or the inputs are others, so stored worlds are told: only the record is old.
    Outdated,
}

fn verdict(was: Option<&Made>, is: &Made) -> Verdict {
    match was {
        Some(was) if was == is => Verdict::Same,
        Some(was) if was.version == is.version && was.read == is.read => Verdict::Unversioned,
        _ => Verdict::Outdated,
    }
}

fn read(text: &str) -> Record {
    let line = |l: &str| {
        let [world, generator, version, read, made] = l.split_whitespace().collect::<Vec<_>>()[..] else { panic!("not a record: {l}") };
        ((world.to_owned(), generator.to_owned()), Made { version: version.parse().unwrap(), read: read.to_owned(), made: made.to_owned() })
    };
    text.lines().filter(|l| !l.starts_with('#')).map(line).collect()
}

fn write(record: &Record) -> String {
    let mut text = String::from("# world generator version read made (see tests/versions.rs)\n");
    for ((world, generator), m) in record {
        writeln!(text, "{world} {generator} {} {} {}", m.version, m.read, m.made).unwrap();
    }
    text
}

/// Small worlds that between them run every generator, plates by both methods, and how far each
/// is made.
fn worlds() -> Vec<(String, World, Option<LayerId>)> {
    let make = |name: &str, archetype: Option<Archetype>, width: u32, until: Option<LayerId>| {
        let dir = std::env::temp_dir().join(format!("geoforge-versions-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let body = archetype.map(|a| a.context(Key(1), a.name()));
        let grid = GridSpec::Equirect { width, height: width / 2 };
        let new = NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: Seed(11), grid, body, system: None, focus: None };
        (name.to_owned(), pipe::create_world(&dir, &new).unwrap(), until)
    };
    let mut partition = make("partition", None, 128, Some(LayerId::Elevation));
    partition.1.manifest.params.entry("tectonics".into()).or_insert_with(|| serde_json::json!({}))["method"] = "partition".into();
    partition.1.save_manifest().unwrap();
    let kinds = [Archetype::Mars, Archetype::Moon, Archetype::Europa, Archetype::Titan, Archetype::GasGiant];
    [make("habitable", None, 256, None), partition].into_iter().chain(kinds.map(|a| make(a.slug(), Some(a), 128, None))).collect()
}

/// A number without its last digits, for those that computed it another way to agree on: steps of
/// some 1/8000 of it, and nothing under a millionth.
fn coarse(v: f32) -> u32 {
    if v.abs() < 1e-6 { 0 } else { (v.to_bits() + (1 << 9)) >> 10 }
}

/// A document's values, its fractions coarse.
fn coarse_text(v: &serde_json::Value, out: &mut String) {
    match v {
        serde_json::Value::Array(all) => all.iter().for_each(|v| coarse_text(v, out)),
        serde_json::Value::Object(all) => all.iter().for_each(|(k, v)| {
            write!(out, "{k}:").unwrap();
            coarse_text(v, out);
        }),
        serde_json::Value::Number(n) if n.is_f64() => write!(out, "{:x},", coarse(n.as_f64().unwrap() as f32)).unwrap(),
        plain => write!(out, "{plain},").unwrap(),
    }
}

/// What a stored product says, coarsely; empty when it is not there.
fn content(w: &World, p: ProductId) -> Vec<u8> {
    let file = |ending: &str| std::fs::read(w.products_dir().join(format!("{}.{ending}", p.name())));
    let Ok(doc) = file("json") else { return Vec::new() };
    let body = serde_json::from_slice::<serde_json::Value>(&doc).unwrap()["body"].take();
    let mut text = String::new();
    coarse_text(&body["data"], &mut text);
    let mut said = text.into_bytes();
    let cells = file("bin").unwrap_or_default();
    if body["value_type"].as_str().is_some_and(|t| t.ends_with("f32")) {
        said.extend(cells.as_chunks().0.iter().flat_map(|&b| coarse(f32::from_le_bytes(b)).to_le_bytes()));
    } else {
        said.extend(cells);
    }
    said
}

/// What each generator reads and makes of a world.
fn made(name: &str, mut w: World, until: Option<LayerId>) -> Record {
    pipe::generate(&mut w, &GenerateOptions { until, ..Default::default() }, |_| {}).unwrap();
    let short = |h: Hash| h.0[..8].iter().fold(String::new(), |s, b| s + &format!("{b:02x}"));
    let all = |start: Vec<Vec<u8>>, ps: &[ProductId]| {
        let parts: Vec<Vec<u8>> = start.into_iter().chain(ps.iter().flat_map(|&p| [p.name().into(), content(&w, p)])).collect();
        short(hash_parts(&parts.iter().map(Vec::as_slice).collect::<Vec<_>>()))
    };
    let body = serde_json::to_vec(&w.load_body().unwrap()).unwrap();
    let ran = pipe::plan(&w).unwrap().layers.into_iter().filter(|l| l.not_applicable.is_none() && until.is_none_or(|last| l.layer <= last));
    let record = ran
        .filter_map(|l| Some((l.layer, l.implementation?)))
        .map(|(layer, i)| {
            let params = serde_json::to_vec(&pipe::params_of(&w, i).unwrap()).unwrap();
            let inputs: Vec<ProductId> = i.needs().iter().chain(i.wants()).copied().collect();
            let made = Made { version: i.version(), read: all(vec![body.clone(), params], &inputs), made: all(Vec::new(), &layer.products()) };
            ((name.to_owned(), i.name().to_owned()), made)
        })
        .collect();
    let _ = std::fs::remove_dir_all(&w.root);
    record
}

/// The record is one platform's, the one GitHub checks on.
#[test]
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-010"))]
fn output_changes_only_with_its_version() {
    let was = read(include_str!("fixtures/generator_outputs.txt"));
    let is: Record = worlds().into_iter().flat_map(|(name, w, until)| made(&name, w, until)).collect();
    let judged = |v: Verdict| is.iter().filter(|(k, m)| verdict(was.get(k), m) == v).map(|((world, generator), _)| format!("{generator} ({world})")).collect::<Vec<_>>();
    let unversioned = judged(Verdict::Unversioned);
    assert!(unversioned.is_empty(), "these make something else of the same inputs; raise their VERSION, so stored worlds are made again: {unversioned:?}");
    if std::env::var_os("GEOFORGE_RECORD").is_some() {
        std::fs::write(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/generator_outputs.txt"), write(&is)).unwrap();
        return;
    }
    assert!(is == was, "the record is out of date for {:?}; run with GEOFORGE_RECORD=1, or make tests/fixtures/generator_outputs.txt:\n{}", judged(Verdict::Outdated), write(&is));
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-010"))]
fn a_change_under_the_same_version_is_told_from_a_new_one() {
    let made = |version, read: &str, made: &str| Made { version, read: read.into(), made: made.into() };
    let was = made(3, "a", "b");
    assert_eq!(verdict(Some(&was), &was), Verdict::Same);
    assert_eq!(verdict(Some(&was), &made(3, "a", "c")), Verdict::Unversioned);
    for is in [made(4, "a", "c"), made(3, "d", "c")] {
        assert_eq!(verdict(Some(&was), &is), Verdict::Outdated);
    }
    assert_eq!(verdict(None, &was), Verdict::Outdated);
    let record: Record = [(("earth".into(), "erosion".into()), was)].into();
    assert_eq!(read(&write(&record)), record);
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-010"))]
fn last_digits_are_no_change() {
    let text = |v: serde_json::Value| {
        let mut out = String::new();
        coarse_text(&v, &mut out);
        out
    };
    let (was, next) = (12.345_f32, 12.345_f32.next_up());
    assert_eq!(coarse(was), coarse(next));
    assert_eq!(coarse(0.0), coarse(-1e-9));
    assert_ne!(coarse(was), coarse(was * 1.001));
    assert_ne!(coarse(was), coarse(-was));
    let doc = |age: f64, id: u32| text(serde_json::json!({ "age": age, "ids": [id] }));
    assert_eq!(doc(51.316_417_864_534_856, 7), doc(51.316_417_864_534_86, 7));
    assert_ne!(doc(51.3, 7), doc(51.4, 7));
    assert_ne!(doc(51.3, 7), doc(51.3, 8));
}
