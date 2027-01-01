//! The kinds of animal there are: Earth's, and those a world adds or changes.

use geoforge_creatures::SEAS;
use geoforge_creatures::kinds::{KindFile, all};
use geoforge_products::creatures::{Abundance, Kind, Moves, RoamsHow};

fn with(text: &str) -> Result<Vec<Kind>, String> {
    let file = KindFile::read("creatures/own.toml", text).map_err(|e| e.to_string())?;
    all(&[file]).map_err(|e| e.to_string())
}

fn called<'a>(kinds: &'a [Kind], id: &str) -> &'a Kind {
    kinds.iter().find(|k| k.id == id).unwrap()
}

/// Every biome but water has hunters, grazers and birds on land, and every sea has some animal.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-KINDS-001"))]
fn every_climate_has_animals() {
    let kinds = all(&[]).unwrap();
    assert!(kinds.len() >= 100);
    let lives = |group: &str, in_: &str| kinds.iter().any(|k| (group.is_empty() || k.group == group) && k.lives.contains_key(in_));
    let lands = [
        "tundra",
        "boreal_forest",
        "temperate_grassland",
        "temperate_deciduous_forest",
        "temperate_rainforest",
        "mediterranean_woodland",
        "cold_desert",
        "hot_desert",
        "savanna",
        "tropical_seasonal_forest",
        "tropical_rainforest",
        "wetland",
        "alpine",
    ];
    for land in lands {
        assert!(["hunter", "grazer", "bird"].iter().all(|g| lives(g, land)), "{land}");
    }
    assert!(SEAS.iter().all(|sea| lives("", sea)));
}

/// Each says how far it travels, and only those that migrate have a journey, or winters elsewhere.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-KINDS-004"))]
fn every_kind_says_how_far_it_travels() {
    let kinds = all(&[]).unwrap();
    for k in &kinds {
        let migrates = k.roams.how == RoamsHow::Migrates;
        assert!(k.roams.km > 0.0 && k.roams.journey_km.is_some() == migrates && (migrates || k.winters.is_none()), "{}", k.id);
    }
    assert!([RoamsHow::Stays, RoamsHow::Territory, RoamsHow::Wanders, RoamsHow::Migrates].iter().all(|h| kinds.iter().any(|k| k.roams.how == *h)));
}

/// One like another is that one but for what it says; one there already changes only what is
/// said; and those done without are gone.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-KINDS-002"))]
fn kinds_are_added_changed_and_left_out() {
    let kinds = with(
        r#"
without = ["lion"]
[[kind]]
id = "frost-wyrm"
like = "wolf"
name = "Frost wyrm"
group = "monster"
moves = "flies"
lives = { ice_sheet = "rare" }
[[kind]]
id = "wolf"
weight_kg = 90
"#,
    )
    .unwrap();
    let (wyrm, wolf, was) = (called(&kinds, "frost-wyrm"), called(&kinds, "wolf"), all(&[]).unwrap());
    let old = called(&was, "wolf");
    assert_eq!((wyrm.group.as_str(), wyrm.moves, wyrm.weight_kg, wyrm.lives.len()), ("monster", Moves::Flies, old.weight_kg, 1));
    assert_eq!(wyrm.lives["ice_sheet"], Abundance::Rare);
    assert_eq!(wolf, &Kind { weight_kg: 90.0, ..old.clone() });
    assert!(kinds.iter().all(|k| k.id != "lion") && kinds.len() == was.len());
}

/// What is wrong is told with the kind or the file it is in.
#[test]
#[cfg_attr(any(), bloomery("ANALYSIS-CREATURES-KINDS-003"))]
fn unsound_kinds_are_refused() {
    let wrong = [
        ("[[kind]]\nid = \"wolf\"\nwings = 2", ["wolf", "wings"]),
        ("[[kind]]\nid = \"griffin\"\nname = \"Griffin\"", ["griffin", "missing"]),
        ("[[kind]]\nid = \"wolf\"\nweight_kg = -3", ["wolf", "weight"]),
        ("[[kind]]\nid = \"wolf\"\ncoldest_month_c = { from = 10, to = -10 }", ["wolf", "coldest_month_c"]),
        ("[[kind]]\nid = \"Big Wolf\"\nlike = \"wolf\"", ["Big Wolf", "small letters"]),
        ("[[kind]]\nid = \"x\"\nlike = \"gryphon\"", ["x", "gryphon"]),
        ("without = [\"gryphon\"]", ["gryphon", "no kind"]),
        ("[[beast]]\nid = \"wolf\"", ["creatures/own.toml", "beast"]),
    ];
    for (text, says) in wrong {
        let said = with(text).unwrap_err();
        assert!(says.iter().all(|s| said.contains(s)), "{text}: {said}");
    }
}
