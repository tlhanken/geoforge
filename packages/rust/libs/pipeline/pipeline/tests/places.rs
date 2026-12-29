//! A place on any solid world reports what its layers hold, and only that: a world without a
//! climate has no climate readings, droughts are of water, and a giant has no ground.

use geoforge_body::Archetype;
use geoforge_core::grid::GridSpec;
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_pipeline::place::{self, PlaceReport};
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use std::sync::atomic::{AtomicUsize, Ordering};

/// A generated 128-cell world of `a`, and its place report at 10° N, 20° E.
fn place_on(a: Archetype) -> geoforge_pipeline::Result<PlaceReport> {
    // Tests run side by side, and two of them make the same world.
    static MADE: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!("geoforge-places-{}-{}-{}", a.slug(), std::process::id(), MADE.fetch_add(1, Ordering::Relaxed)));
    let _ = std::fs::remove_dir_all(&dir);
    let new = NewWorld {
        recipe: geoforge_systems::Recipe::Habitable,
        seed: Seed(11),
        grid: GridSpec::Equirect { width: 128, height: 64 },
        body: Some(a.context(Key(1), a.name())),
        system: None,
        focus: None,
    };
    let mut world = pipe::create_world(&dir, &new).unwrap();
    pipe::generate(&mut world, &GenerateOptions::default(), |_| {}).unwrap();
    let report = place::report(&world, 10.0, 20.0, 100.0, 0.0, 365.0);
    let _ = std::fs::remove_dir_all(&dir);
    report
}

/// Worlds with a climate but no liquid water report their climate and ground, without
/// droughts.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-003"))]
fn dry_worlds_report_without_droughts() {
    for a in [Archetype::Mars, Archetype::Venus, Archetype::Titan] {
        let p = place_on(a).unwrap_or_else(|e| panic!("{a}: {e}"));
        assert!(p.area_km2 > 0.0 && p.elevation_m.is_finite() && !p.at_sea, "{a}");
        assert!(p.koppen.is_some(), "{a}: a climate is read");
        assert!(p.droughts.is_none(), "{a}: no water, no droughts");
    }
}

/// Worlds whose climate layer did not run report their ground and quakes, and nothing that
/// needs a climate.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-001"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-002"))]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-003"))]
fn worlds_without_a_climate_report_their_ground() {
    for a in [Archetype::Moon, Archetype::Europa] {
        let p = place_on(a).unwrap_or_else(|e| panic!("{a}: {e}"));
        assert!(p.area_km2 > 0.0 && p.elevation_m.is_finite(), "{a}");
        assert!(p.hazards.iter().any(|h| h.hazard == "earthquakes"), "{a}: quakes are read");
        assert_eq!((p.koppen, p.timber), (None, None), "{a}");
        assert!(p.droughts.is_none(), "{a}");
        let weather = ["wildfire", "blizzards", "dust_storms", "fog", "floods", "tornadoes"];
        assert!(p.hazards.iter().all(|h| !weather.contains(&h.hazard)), "{a}: {:?}", p.hazards.iter().map(|h| h.hazard).collect::<Vec<_>>());
    }
}

/// No water or life has worked the ground of a world without liquid water: regolith, which
/// nothing grows in.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-004"))]
fn dry_ground_is_regolith() {
    for a in [Archetype::Venus, Archetype::Moon] {
        let p = place_on(a).unwrap_or_else(|e| panic!("{a}: {e}"));
        assert_eq!((p.soil, p.fertility), (Some("Regolith (dust and broken rock)"), Some(0.0)), "{a}");
    }
}

/// A giant has no ground to report on, and says so.
#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-PLACES-005"))]
fn a_giant_has_no_ground() {
    let err = place_on(Archetype::GasGiant).expect_err("a giant has no ground");
    assert!(err.to_string().contains("no solid surface"), "{err}");
}
