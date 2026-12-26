//! A world's weather kept for asking again ([`Outlook`]) is the weather asked for alone.

use geoforge_core::grid::GridSpec;
use geoforge_core::seed::Seed;
use geoforge_ephemeris::date::On;
use geoforge_pipeline::{self as pipe, GenerateOptions, NewWorld};
use geoforge_weather::outlook::{self, Outlook};

#[test]
#[cfg_attr(any(), bloomery("ALMANAC-WEATHER-DAYS-006"))]
fn a_kept_world_tells_the_same_weather() {
    let dir = std::env::temp_dir().join(format!("geoforge-kept-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let new = NewWorld { recipe: geoforge_systems::Recipe::Habitable, seed: Seed(7), grid: GridSpec::Equirect { width: 128, height: 64 }, body: None, system: None, focus: None };
    let mut w = pipe::create_world(&dir, &new).unwrap();
    pipe::generate(&mut w, &GenerateOptions::default(), |_| {}).unwrap();
    let layers = w.snapshot().unwrap();
    let kept = Outlook::of(&w, &layers).unwrap();
    // Asked in one order and another, of near days and far.
    for (day, at) in [(0.0, (45.0, 10.0)), (400.0, (-20.0, 100.0)), (90.0, (10.0, -60.0)), (0.0, (45.0, 10.0))] {
        let told = kept.tell(&w, &layers, On::Day(day), Some(at)).unwrap();
        let alone = outlook::forecast(&w, at.0, at.1, day, 10).unwrap();
        assert_eq!(told.forecast.map(|f| (f.days, f.dates)), Some((alone.days, alone.dates)), "day {day}");
        let png = dir.join("alone.png");
        assert_eq!(told.storms, outlook::weather_map(&w, day, 96, &png).unwrap(), "day {day}");
        assert!(kept.map(&w, &layers, day, 96).unwrap() == image::open(&png).unwrap().into_rgb8(), "the map of day {day}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
