//! Eclipses and meteor showers as places on the real Earth see them, and a drawn world's showers.

use geoforge_bodies::sol;
use geoforge_body::{Archetype, SolarSystem};
use geoforge_core::key::Key;
use geoforge_core::seed::Seed;
use geoforge_ephemeris::{Coverage, Eclipse, EclipseKind, eclipses};
use geoforge_nights::{Place, Seen, SkyEvent, by_day, eclipse_at, showers};
use geoforge_physics::time::Clock;

fn earth() -> (SolarSystem, Key, Clock) {
    let (s, body) = sol::archetype(Seed(1), Archetype::Earth);
    let context = Archetype::Earth.context(Key(1), "Earth");
    (s, body.key, Clock::of_body(&context))
}

/// Every fifteen degrees of the world, and what each place sees of `e`.
fn seen_round_the_world(e: &Eclipse) -> Vec<(Place, Option<Seen>)> {
    let (s, world, clock) = earth();
    let places = (-5..=5).flat_map(|j| (0..24).map(move |i| Place { lat: 15.0 * f64::from(j), lon: 15.0 * f64::from(i) - 180.0 }));
    places.map(|p| (p, eclipse_at(&s, world, &clock, p, e))).collect()
}

fn the_first(kind: EclipseKind, coverage: Coverage) -> Eclipse {
    let (s, world, _) = earth();
    eclipses(&s, world, -40.0, 400.0).into_iter().find(|e| (e.kind, e.coverage) == (kind, coverage)).unwrap()
}

#[test]
#[cfg_attr(any(), bloomery("ALMANAC-NIGHTS-SEEN-001"))]
fn a_solar_eclipse_is_seen_from_part_of_the_world() {
    let e = the_first(EclipseKind::Solar, Coverage::Total);
    let all = seen_round_the_world(&e);
    let seen: Vec<Seen> = all.iter().filter_map(|x| x.1).collect();
    let share = seen.len() as f64 / all.len() as f64;
    assert!((0.05..0.6).contains(&share), "seen from {share:.2} of the places");
    assert!(seen.iter().all(|x| x.magnitude <= e.magnitude + 0.01 && (x.day - e.day).abs() < 0.2), "none sees more than the most there is");
    let part = seen.iter().filter(|x| x.coverage == Coverage::Partial).count();
    assert!(part * 10 > seen.len() * 9, "the track is narrow: {part} of {} see part", seen.len());
    // Somewhere on the track it is whole.
    let (s, world, clock) = earth();
    let (at, _) = all.iter().filter_map(|(p, x)| x.map(|x| (*p, x.magnitude))).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let near = (-30..=30).flat_map(|j| (-60..=60).map(move |i| Place { lat: (at.lat + 0.5 * f64::from(j)).clamp(-90.0, 90.0), lon: at.lon + 0.5 * f64::from(i) }));
    assert!(near.filter_map(|p| eclipse_at(&s, world, &clock, p, &e)).any(|x| x.coverage == Coverage::Total), "no track near {at:?}");
}

#[test]
#[cfg_attr(any(), bloomery("ALMANAC-NIGHTS-SEEN-002"))]
fn a_lunar_eclipse_is_the_same_wherever_the_moon_is_up() {
    let e = the_first(EclipseKind::Lunar, Coverage::Total);
    let all = seen_round_the_world(&e);
    let seen: Vec<Seen> = all.iter().filter_map(|x| x.1).collect();
    assert!((0.4..0.6).contains(&(seen.len() as f64 / all.len() as f64)), "{} of {}", seen.len(), all.len());
    assert!(seen.iter().all(|x| x.magnitude == e.magnitude && x.coverage == Coverage::Total));
}

/// A year's events at a place on the Earth.
fn year_at(lat: f64) -> Vec<SkyEvent> {
    let (s, world, clock) = earth();
    by_day(&s, world, &clock, Place { lat, lon: 0.0 }, 0.0, 365).concat()
}

/// Peaks of 2026, days after the March equinox (20 March, 14:46 UTC), from the International
/// Meteor Organization's calendar.
#[test]
#[cfg_attr(any(), bloomery("ALMANAC-NIGHTS-SEEN-003"))]
fn the_earths_showers_come_on_their_nights() {
    let (north, south) = (year_at(50.0), year_at(-45.0));
    let find = |of: &[SkyEvent], name: &str| of.iter().find(|e| e.what.starts_with(name)).cloned();
    for (name, day) in [("Lyrids", 33.1), ("Eta Aquariids", 46.7), ("Perseids", 145.8), ("Orionids", 215.0), ("Geminids", 268.9), ("Quadrantids", 289.5)] {
        let e = find(&north, name).unwrap_or_else(|| panic!("no {name} at 50°N: {north:#?}"));
        assert!((e.day - day).abs() < 1.6, "{name} on day {:.1}, really {day}", e.day);
        assert!(!(7.0..17.0).contains(&e.hour), "{name} by day, at {:.1} h", e.hour);
    }
    assert!(find(&south, "Perseids").is_none() && find(&south, "Quadrantids").is_none(), "the far north's showers stay under the horizon: {south:#?}");
    assert!(find(&south, "Eta Aquariids").is_some());
    assert_eq!(north, year_at(50.0));
}

#[test]
#[cfg_attr(any(), bloomery("ALMANAC-NIGHTS-SEEN-004"))]
fn a_drawn_world_has_showers_of_its_own() {
    let draw = |seed: u64| {
        let (mut s, world, _) = earth();
        (s.root.present_jd_tt, s.root.seed) = (None, Seed(seed));
        showers(&s, world)
    };
    let drawn: Vec<_> = (0..40).map(draw).collect();
    let mean = drawn.iter().map(Vec::len).sum::<usize>() as f64 / 40.0;
    assert!((6.0..12.0).contains(&mean), "{mean} showers a year under the Sun's dust");
    assert!(drawn.iter().flatten().all(|x| x.name.is_none() && (11.0..=74.0).contains(&x.speed_km_s) && (5.0..=200.0).contains(&x.an_hour)));
    assert!(drawn[0] != drawn[1] && drawn[0] == draw(0));
    // Without belts there is no dust to cross.
    let (mut s, world, _) = earth();
    s.root.present_jd_tt = None;
    s.nodes.retain(|n| !matches!(n.node, geoforge_body::NodeKind::Belt(_)));
    assert!(showers(&s, world).is_empty());
}
