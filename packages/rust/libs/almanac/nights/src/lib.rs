//! What a place's sky does through the year: the eclipses seen from it, and its meteor showers.
//!
//! An eclipse is worked out for the place itself, set off from the world's centre by its radius,
//! so one that is total in one country is partial in the next and missed beyond the horizon.
//!
//! A shower comes each year when the world crosses the dust a comet left along its orbit. Its
//! meteors come from one point of the sky, where the comet's motion and the world's own add up;
//! the Earth's are the known ones (the International Meteor Organization's working list), a drawn
//! system's are drawn, more where more dust is lit as zodiacal light.

use geoforge_body::{NodeKind, SolarSystem};
use geoforge_core::key::Key;
use geoforge_draw::Draw;
use geoforge_ephemeris::{Coverage, Eclipse, EclipseKind, Equatorial, eclipses, light_source, period_days, position_of, star_radius_au};
use geoforge_physics::time::Clock;
use serde::Serialize;

/// A place on a world, degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    pub lat: f64,
    pub lon: f64,
}

/// Something to look up for, from one place.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SkyEvent {
    /// Earth days from the present.
    pub day: f64,
    /// Local solar time, hours from midnight.
    pub hour: f64,
    pub what: String,
}

/// An eclipse as one place sees it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Seen {
    /// Earth days from the present, when it is greatest there.
    pub day: f64,
    pub coverage: Coverage,
    pub magnitude: f64,
}

/// A yearly meteor shower.
#[derive(Debug, Clone, PartialEq)]
pub struct Shower {
    /// `None` for a drawn system's.
    pub name: Option<&'static str>,
    /// Where the star stands along its yearly path at the peak, degrees from the northern spring equinox.
    pub star_at_deg: f64,
    /// Where in the sky the meteors come from: right ascension and declination, degrees.
    pub from_deg: (f64, f64),
    /// Meteors an hour in a dark sky with that point overhead.
    pub an_hour: f64,
    pub speed_km_s: f64,
}

/// The Earth's: name, the Sun's longitude at the peak, right ascension and declination, meteors an hour, km/s.
#[rustfmt::skip]
const EARTHS: [(&str, f64, f64, f64, f64, f64); 9] = [
    ("Quadrantids", 283.15, 230.0, 49.0, 110.0, 41.0),
    ("Lyrids", 32.32, 271.0, 34.0, 18.0, 49.0),
    ("Eta Aquariids", 45.5, 338.0, -1.0, 50.0, 66.0),
    ("Southern Delta Aquariids", 127.0, 340.0, -16.0, 25.0, 41.0),
    ("Perseids", 140.0, 48.0, 58.0, 100.0, 59.0),
    ("Orionids", 208.0, 95.0, 16.0, 20.0, 66.0),
    ("Leonids", 235.27, 152.0, 22.0, 10.0, 71.0),
    ("Geminids", 262.2, 112.0, 33.0, 150.0, 35.0),
    ("Ursids", 270.7, 217.0, 76.0, 10.0, 33.0),
];

/// Showers worth naming in a year of the Earth's.
const A_YEAR: f64 = 9.0;
/// The middle one's meteors an hour, and how widely they spread (in natural logarithms).
const MIDDLING_AN_HOUR: f64 = 25.0;
const SPREAD: f64 = 1.0;
/// Least of the star or moon covered that anyone would notice.
const LEAST_COVERED: f64 = 0.01;
/// What meteors slower than so many km a second are called.
const PACES: [(f64, &str); 2] = [(25.0, "slow "), (50.0, "")];
/// Fewest meteors an hour, as seen from a place, that make a shower there.
const LEAST_AN_HOUR: f64 = 5.0;
/// How far below the horizon the star leaves the sky dark, degrees.
const DARK_DEG: f64 = 12.0;
/// Times of day tried for a shower, and moments of an eclipse.
const HOURS_TRIED: usize = 96;
const MOMENTS_TRIED: usize = 60;

impl std::fmt::Display for SkyEvent {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let minutes = (self.hour * 60.0).round() as i64;
        write!(f, "{} at {:02}:{:02}", self.what, minutes / 60, minutes % 60)
    }
}

/// A place that turns with its world.
struct Watcher<'a> {
    system: &'a SolarSystem,
    world: Key,
    star: Key,
    frame: Equatorial,
    clock: &'a Clock,
    place: Place,
    radius_au: f64,
}

impl<'a> Watcher<'a> {
    /// `None` on a world without days, or that orbits nothing.
    fn of(system: &'a SolarSystem, world: Key, clock: &'a Clock, place: Place) -> Option<Self> {
        clock.day?;
        let NodeKind::Body(body) = &system.node(world)?.node else { return None };
        let radius_au = body.radius_km / geoforge_body::AU_KM;
        Some(Self { system, world, star: light_source(system, world)?, frame: Equatorial::of(system, world)?, clock, place, radius_au })
    }

    /// Local solar time, as a share of the day from midnight.
    fn of_day(&self, t: f64) -> f64 {
        (t / self.clock.day_len().earth_days() + self.place.lon / 360.0).rem_euclid(1.0)
    }

    fn to(&self, body: Key, t: f64) -> [f64; 3] {
        sub(position_of(self.system, body, t), position_of(self.system, self.world, t))
    }

    /// Straight up from the place, in the system's frame.
    fn up(&self, t: f64) -> [f64; 3] {
        self.frame.direction(self.frame.ra_dec(self.to(self.star, t)).0 + 360.0 * (self.of_day(t) - 0.5), self.place.lat)
    }

    /// The sine of how high `v` stands over the horizon.
    fn height(&self, v: [f64; 3], t: f64) -> f64 {
        dot(v, self.up(t)) / norm(v).max(1e-300)
    }

    fn eclipse(&self, e: &Eclipse) -> Option<Seen> {
        let (body, star) = (self.system.by_name(&e.body)?.key, self.system.by_name(&e.star)?.key);
        match e.kind {
            // A moon in the shadow is dark for everyone who has it above the horizon.
            EclipseKind::Lunar => (self.height(self.to(body, e.day), e.day) > 0.0).then_some(Seen { day: e.day, coverage: e.coverage, magnitude: e.magnitude }),
            EclipseKind::Solar => self.solar(body, star, e.day),
        }
    }

    fn solar(&self, body: Key, star: Key, greatest: f64) -> Option<Seen> {
        let radius = |k: Key| match &self.system.node(k)?.node {
            NodeKind::Body(b) => Some(b.radius_km / geoforge_body::AU_KM),
            NodeKind::Star(s) => Some(star_radius_au(s)),
            _ => None,
        };
        let (body_r, star_r) = (radius(body)?, radius(star)?);
        let db = norm(self.to(body, greatest));
        // While the body's disc and the world's width of view pass the star's.
        let pace = [body, self.world].into_iter().filter_map(|k| period_days(self.system, k)).fold(f64::MAX, f64::min) / std::f64::consts::TAU;
        let half = 1.5 * pace * (self.radius_au / db + body_r / db + star_r / norm(self.to(star, greatest)));
        let at = |t: f64| {
            let here = scale(self.up(t), self.radius_au);
            let (to_b, to_s) = (sub(self.to(body, t), here), sub(self.to(star, t), here));
            let (db, ds) = (norm(to_b), norm(to_s));
            let sep = norm(cross(to_b, to_s)).atan2(dot(to_b, to_s));
            let (coverage, magnitude) = covered(sep, (body_r / db).asin(), (star_r / ds).asin())?;
            (self.height(to_s, t) > 0.0).then_some(Seen { day: t, coverage, magnitude })
        };
        // The best of moments spread over the whole pass, then of moments ever closer about it.
        let best = |about: f64, half: f64| {
            let moments = (0..=MOMENTS_TRIED).map(|i| about + half * (2.0 * i as f64 / MOMENTS_TRIED as f64 - 1.0));
            moments.filter_map(at).max_by(|a, b| a.magnitude.total_cmp(&b.magnitude))
        };
        let step = 2.0 / MOMENTS_TRIED as f64;
        let near = best(greatest, half)?;
        let nearer = best(near.day, half * step)?;
        best(nearer.day, half * step * step)
    }

    /// How far along its yearly path the star stands, degrees from the northern spring equinox.
    fn star_at_deg(&self, t: f64) -> f64 {
        let v = self.to(self.star, t);
        let tilt = match &self.system.node(self.world).map(|n| &n.node) {
            Some(NodeKind::Body(b)) => b.obliquity_deg.to_radians(),
            _ => 0.0,
        };
        let (x, y, z) = (dot(v, self.frame.x), dot(v, self.frame.y), dot(v, self.frame.z));
        (y * tilt.cos() + z * tilt.sin()).atan2(x).to_degrees().rem_euclid(360.0)
    }

    /// When in the dark of the day about `t` most of `shower` is seen, and how many an hour.
    fn best(&self, shower: &Shower, t: f64) -> Option<(f64, f64)> {
        let from = self.frame.direction(shower.from_deg.0, shower.from_deg.1);
        let dark = -DARK_DEG.to_radians().sin();
        let day = self.clock.day_len().earth_days();
        (0..HOURS_TRIED)
            .map(|i| t + day * (i as f64 / HOURS_TRIED as f64 - 0.5))
            .filter(|&t| self.height(self.to(self.star, t), t) < dark)
            .map(|t| (t, shower.an_hour * self.height(from, t)))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .filter(|b| b.1 >= LEAST_AN_HOUR)
    }
}

/// `eclipse` as `place` sees it, if it does.
#[must_use]
pub fn eclipse_at(system: &SolarSystem, world: Key, clock: &Clock, place: Place, eclipse: &Eclipse) -> Option<Seen> {
    Watcher::of(system, world, clock, place)?.eclipse(eclipse)
}

/// The meteor showers of `world`'s year.
#[must_use]
pub fn showers(system: &SolarSystem, world: Key) -> Vec<Shower> {
    let Some(node) = system.node(world) else { return Vec::new() };
    if system.root.present_jd_tt.is_some() && node.name == "Earth" {
        return EARTHS.map(|(name, at, ra, dec, an_hour, speed_km_s)| Shower { name: Some(name), star_at_deg: at, from_deg: (ra, dec), an_hour, speed_km_s }).to_vec();
    }
    let (NodeKind::Body(body), Some(year)) = (&node.node, light_source(system, world).and_then(|_| period_days(system, world))) else { return Vec::new() };
    let tilt = body.obliquity_deg.to_radians();
    let au_day = node.elements.map_or(0.0, |e| e.a_au) * std::f64::consts::TAU / year;
    let own_km_s = au_day * geoforge_body::AU_KM / 86_400.0;
    let escape_km_s = (2.0 * 6.674e-11 * body.mass_kg / (body.radius_km * 1000.0)).sqrt() / 1000.0;
    let mut draw = Draw::new(system.root.seed.child_u64(b"meteor-showers", world.0));
    let count = draw.poisson(A_YEAR * geoforge_ephemeris::sky::zodiacal_dust(system));
    let mut out: Vec<Shower> = (0..count)
        .map(|_| {
            let star_at_deg = draw.range(0.0, 360.0);
            // A comet on a long orbit goes √2 as fast as the world; the world moves toward 90° behind its star.
            let (comet, ahead) = (scale(draw.direction(), std::f64::consts::SQRT_2 * 0.97), (star_at_deg - 90.0).to_radians());
            let from = sub([ahead.cos(), ahead.sin(), 0.0], comet);
            let speed_km_s = (own_km_s * norm(from)).hypot(escape_km_s);
            let (y, z) = (from[1] * tilt.cos() - from[2] * tilt.sin(), from[1] * tilt.sin() + from[2] * tilt.cos());
            let from_deg = (y.atan2(from[0]).to_degrees().rem_euclid(360.0), z.atan2(from[0].hypot(y)).to_degrees());
            Shower { name: None, star_at_deg, from_deg, an_hour: (draw.normal(MIDDLING_AN_HOUR.ln(), SPREAD)).exp().clamp(LEAST_AN_HOUR, 200.0), speed_km_s }
        })
        .collect();
    out.sort_by(|a, b| a.star_at_deg.total_cmp(&b.star_at_deg));
    out
}

/// `e` as someone tells it who saw `s` of it.
fn told(e: &Eclipse, s: &Seen) -> String {
    let percent = (100.0 * s.magnitude).round();
    match (e.kind, s.coverage) {
        (EclipseKind::Solar, Coverage::Total) => format!("{} wholly covers {}", e.body, e.star),
        (EclipseKind::Solar, Coverage::Annular) => format!("{} covers {} but for a ring", e.body, e.star),
        (EclipseKind::Solar, Coverage::Partial) => format!("{} covers {percent:.0}% of {}", e.body, e.star),
        (EclipseKind::Lunar, Coverage::Total) => format!("{} wholly in shadow", e.body),
        (EclipseKind::Lunar, _) => format!("{} {percent:.0}% in shadow", e.body),
    }
}

impl Shower {
    /// The shower as a place tells it that sees `an_hour` of its meteors.
    fn told(&self, an_hour: f64) -> String {
        let name = self.name.map_or(String::new(), |n| format!("{n}: "));
        let pace = PACES.iter().find(|p| self.speed_km_s < p.0).map_or("swift ", |p| p.1);
        format!("{name}{pace}meteors, up to {an_hour:.0} an hour")
    }
}

/// What there is to look up for at `place` on each of `days` local days, the first from `from_day`.
#[must_use]
pub fn by_day(system: &SolarSystem, world: Key, clock: &Clock, place: Place, from_day: f64, days: usize) -> Vec<Vec<SkyEvent>> {
    let mut out = vec![Vec::new(); days];
    let Some(here) = Watcher::of(system, world, clock, place) else { return out };
    let step = clock.day_len().earth_days();
    let eclipses = eclipses(system, world, from_day, days as f64 * step);
    let eclipses = eclipses.iter().filter_map(|e| here.eclipse(e).filter(|s| s.magnitude >= LEAST_COVERED).map(|s| (s.day, told(e, &s))));
    // The day the star passes each shower's place on its path.
    let showers = showers(system, world);
    let path: Vec<f64> = (0..=days).map(|i| here.star_at_deg(from_day + i as f64 * step)).collect();
    let passes = path.windows(2).enumerate().flat_map(|(i, w)| showers.iter().filter_map(move |s| Some((s, i as f64 + share_between(w[0], w[1], s.star_at_deg)?))));
    let showers = passes.filter_map(|(s, at)| here.best(s, from_day + at * step).map(|(t, an_hour)| (t, s.told(an_hour))));
    for (day, what) in eclipses.chain(showers) {
        if let Some(of_day) = out.get_mut(((day - from_day) / step).floor() as usize) {
            of_day.push(SkyEvent { day, hour: here.of_day(day) * clock.day_len().hours(), what });
        }
    }
    out.iter_mut().for_each(|d| d.sort_by(|a, b| a.day.total_cmp(&b.day)));
    out
}

/// How far on the way from angle `a` forward to `b` angle `at` is met, if it is.
fn share_between(a: f64, b: f64, at: f64) -> Option<f64> {
    let (gone, into) = ((b - a).rem_euclid(360.0), (at - a).rem_euclid(360.0));
    (gone < 180.0 && into < gone).then_some(into / gone)
}

/// How a disc of radius `body` covers one of radius `star` when their middles are `sep` apart, and
/// the share of the star's width it hides (over 1 where there is some to spare).
fn covered(sep: f64, body: f64, star: f64) -> Option<(Coverage, f64)> {
    if sep >= body + star {
        return None;
    }
    Some(if sep > (body - star).abs() {
        (Coverage::Partial, (body + star - sep) / (2.0 * star))
    } else if body >= star {
        (Coverage::Total, (body + star - sep) / (2.0 * star))
    } else {
        (Coverage::Annular, body / star)
    })
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|x| x * k)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}
