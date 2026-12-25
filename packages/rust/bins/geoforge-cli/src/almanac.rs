//! A place and a day: `place`, `weather`, `almanac`, `weather-map`, `sky`.

use crate::R;
use crate::system::calendar_of;
use geoforge_pipeline as pipe;
use geoforge_store::World;
use std::path::{Path, PathBuf};

pub fn place(dir: &Path, lat: f64, lon: f64, radius_km: f64, from_day: f64, days: Option<f64>, json: bool) -> R<()> {
    let w = World::open(dir)?;
    let days = days.unwrap_or_else(|| w.load_body().map_or(365.25, |b| b.irradiance.year_days));
    let r = pipe::place::report(&w, lat, lon, radius_km, from_day, days)?;
    if json {
        println!("{}", serde_json::to_string_pretty(&r)?);
    } else {
        print_place(&r);
    }
    Ok(())
}

pub fn local(dir: &Path, lat: f64, lon: f64, options: geoforge_local_map::Options, to: Option<PathBuf>) -> R<()> {
    let w = World::open(dir)?;
    let map = geoforge_local_map::make(&w, lat, lon, options)?;
    let to = to.unwrap_or_else(|| w.root.join("renders").join(format!("local_{lat:.2}_{lon:.2}")));
    map.write(&to)?;
    println!("{:.0} people on {:.0} km about {lat:.2}°, {lon:.2}°: open {}", map.people(), options.km, to.join("map.html").display());
    Ok(())
}

pub fn weather(dir: &Path, lat: f64, lon: f64, day: f64, days: usize, json: bool) -> R<()> {
    let f = geoforge_weather::weather::forecast(&World::open(dir)?, lat, lon, day, days)?;
    if json {
        println!("{}", serde_json::to_string_pretty(&f)?);
    } else {
        print_weather(&f);
    }
    Ok(())
}

pub fn almanac(dir: &Path, lat: f64, lon: f64, year: i64, calendar: &geoforge_ephemeris::calendar::Choice, json: bool) -> R<()> {
    let w = World::open(dir)?;
    let calendar = geoforge_ephemeris::calendar::of_world(&w, calendar)?;
    let a = geoforge_weather::year::year(&w, lat, lon, year, calendar.as_ref())?;
    if json {
        println!("{}", serde_json::to_string_pretty(&a)?);
        return Ok(());
    }
    let hm = |h: f64| format!("{:02}:{:02}", h.floor() as i64, ((h.fract()) * 60.0).floor() as i64);
    println!("Almanac of {:.2}°, {:.2}°, {} ({}; dates at the prime meridian)", a.lat, a.lon, a.year_name, a.calendar);
    let moons: Vec<&str> = a.days.first().map_or_else(Vec::new, |d| d.moons.iter().map(|m| m.0.as_str()).collect());
    let mut month = usize::MAX;
    for d in &a.days {
        if d.date.month != month {
            month = d.date.month;
            println!("{}", a.calendar_months.get(month).map_or("", |m| m.name.as_str()));
            println!(
                "  {:>6} {:>5} {:>5} {:>6} {:>6} {:>8} {:>5} {:>5}  {}sky",
                "day",
                "rise",
                "set",
                "low",
                "high",
                "precip",
                "soil",
                "snow",
                moons.iter().map(|m| format!("{:>7} ", trim(m, 7))).collect::<String>()
            );
        }
        let w = &d.weather;
        let (rise, set) = match (d.sun, a.day_h) {
            (Some((r, s)), Some(h)) if s - r >= h - 1e-6 => ("sun".into(), "up".into()),
            (Some((r, s)), _) => (hm(r), hm(s)),
            (None, Some(_)) => ("—".into(), "—".into()),
            (None, None) => (String::new(), String::new()),
        };
        let precip = if w.precipitation_mm > 0.0 { format!("{:.1}", w.precipitation_mm) } else { "—".into() };
        let lit: String = d.moons.iter().map(|m| format!("{:>6.0}% ", 100.0 * m.1)).collect();
        let mut sky = w.storm.as_ref().map_or_else(|| w.sky.to_string(), |name| format!("{} ({name})", w.sky));
        for e in w.events.iter().filter(|e| e.kind != "thunderstorm" || w.sky != "thunderstorm") {
            sky += &format!("; {}", e.what);
        }
        let snow = if w.snowpack_mm >= 1.0 { format!("{:.0}", w.snowpack_mm) } else { "—".into() };
        println!("  {:>6} {rise:>5} {set:>5} {:>6.1} {:>6.1} {precip:>8} {:>4.0}% {snow:>5}  {lit}{sky}", d.date.day + 1, w.low_c, w.high_c, 100.0 * w.soil);
    }
    println!("the year's twelfths: rain, drought index (SPI-3, against the {} years before), soil water", a.droughts.years);
    for m in &a.months {
        let spi = m.spi3.map_or("  too dry".to_string(), |s| format!("{s:>+9.2}"));
        println!(
            "  day {:>7.0} {:>7.0} mm {spi} {:>5.0}%{}",
            m.day,
            m.rain_mm,
            100.0 * m.soil,
            m.spi3.filter(|&s| s <= geoforge_weather::drought::MODERATE_SPI).map_or("", |s| if s <= geoforge_weather::drought::SEVERE_SPI { "  severe drought" } else { "  drought" })
        );
    }
    print_droughts(&a.droughts.years, a.droughts.moderate_share, a.droughts.severe_share, a.droughts.longest_months, a.droughts.dry_soil_share);
    Ok(())
}

fn trim(s: &str, n: usize) -> String {
    s.chars().take(n).collect()
}

fn print_droughts(years: &usize, moderate: f64, severe: f64, longest: usize, dry_soil: Option<f64>) {
    println!(
        "droughts over {years} years: {:.0}% of months moderate (SPI-3 ≤ −1), {:.0}% severe (≤ −1.5), longest {longest} months{}",
        100.0 * moderate,
        100.0 * severe,
        dry_soil.map_or(String::new(), |s| format!("; soil under a quarter full in {:.0}% of growing-season months", 100.0 * s))
    );
}

pub fn weather_map(dir: &Path, day: f64, to: Option<PathBuf>, width: u32) -> R<()> {
    let w = World::open(dir)?;
    let to = to.unwrap_or_else(|| w.root.join("renders").join(format!("weather_day{day}.png")));
    if let Some(parent) = to.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let storms = geoforge_weather::weather::weather_map(&w, day, width, &to)?;
    println!("{} storms on day {day}:", storms.len());
    for s in &storms {
        let kind = if s.kind == geoforge_weather::storms::StormKind::Low { "low" } else { "tropical cyclone" };
        println!("  {:<12} {kind:<16} {:>6.1}° {:>7.1}°  {:>4.0} hPa deep, {:.1} days old", s.name, s.lat, s.lon, s.depth_hpa, s.age_days);
    }
    println!("written {}", to.display());
    Ok(())
}

/// A count to two figures: more would claim too much.
fn rounded(n: f64) -> String {
    let unit = 10f64.powf(n.max(1.0).log10().floor() - 1.0).max(1.0);
    let mut s = format!("{:.0}", (n / unit).round() * unit);
    for at in (1..s.len()).rev().filter(|i| (s.len() - i) % 3 == 0).collect::<Vec<_>>() {
        s.insert(at, ',');
    }
    s
}

fn print_place(r: &pipe::place::PlaceReport) {
    println!("{:.2}°, {:.2}° within {:.0} km ({:.0} km²): {} {:.0} m", r.lat, r.lon, r.radius_km, r.area_km2, if r.at_sea { "sea," } else { "land," }, r.elevation_m);
    if let Some(k) = r.koppen {
        let soil = r.soil.unwrap_or("—");
        println!("climate {k}; soil {soil} (fertility {:.1}); timber {:.1}", r.fertility.unwrap_or(0.0), r.timber.unwrap_or(0.0));
    }
    if let (Some(t), Some(n)) = (r.technology, r.people) {
        println!("people: about {} in {:.0} km², {:.1} on a km² ({t})", rounded(n), r.area_km2, n / r.area_km2);
    }
    if let Some(c) = &r.culture {
        let kin = if c.name == c.family { String::new() } else { format!(" of the {} family", c.family) };
        println!("culture: {}{kin}, {}, {} years old", c.name, c.living.people(), rounded(c.years));
    }
    for t in &r.towns {
        println!("  {:<18} {:>9} people, {:>4.0} km off: {}", t.town.name, rounded(t.town.people), t.km, geoforge_towns::told(&t.town));
    }
    if let Some(c) = r.countryside.filter(|c| c.villages >= 1.0) {
        println!("  about it some {} small market towns, {} villages and {} hamlets", rounded(c.small_towns), rounded(c.villages), rounded(c.hamlets));
    }
    if !r.deposits.is_empty() {
        println!("deposits: expected here, chance of any, how many a local map holds; settings at the centre");
        for d in &r.deposits {
            let settings = d.settings.iter().map(|(n, l)| format!("{n} {l:.2}")).collect::<Vec<_>>().join(", ");
            let known = if d.known { "" } else { " (not known to its people)" };
            println!("  {:<24} {:>6.2} {:>5.0}% {:>3}  {settings}{known}", d.kind, d.expected, 100.0 * d.chance, d.drawn);
        }
    }
    for (d, km) in &r.giants {
        println!("  giant {} deposit ({}), {:.0} Mt of ore, {:.0} m down, host rock {:.0} Ma, {km:.0} km away", d.kind, d.setting, d.ore_mt, d.depth_m, d.age_ma);
    }
    println!("hazards over {:.0} days from day {:.0}: a year, in the window, chance of any", r.days, r.from_day);
    for h in &r.hazards {
        println!("  {:<12} {:>9.3} {:>9.3} {:>5.1}%  ({})", h.hazard, h.per_year, h.expected, 100.0 * h.chance, h.event);
    }
    println!("  magnitude 7+: {:.2}%, 8+: {:.3}%; largest likely {:.1}", 100.0 * r.quake_7, 100.0 * r.quake_8, r.largest_quake);
    if let Some(d) = &r.droughts {
        print_droughts(&d.years, d.moderate_share, d.severe_share, d.longest_months, d.dry_soil_share);
        let snow = if d.snowpack_now_mm >= 1.0 { format!(", {:.0} mm of water lying as snow", d.snowpack_now_mm) } else { String::new() };
        println!("  soil water as the window starts: {:.0}% of the 150 mm it holds{snow}", 100.0 * d.soil_now);
        if let Some(e) = &d.enso {
            let felt = match e.share_here {
                s if s.abs() < 0.05 => "barely felt here".to_string(),
                s => format!("{:.0}% of the wet and dry years here, its warm phase {}", 100.0 * s.abs(), if s > 0.0 { "wetter" } else { "drier" }),
            };
            println!(
                "  ENSO-like cycle: periods of {:.1} and {:.1} Earth years, from the {:.0} km equatorial sea ({:.0}° to {:.0}°); {felt}",
                e.periods_years[0], e.periods_years[1], e.basin.width_km, e.basin.west_lon, e.basin.east_lon
            );
        }
        if let Some(spi) = d.spi_now {
            println!("  drought index (SPI-3) as the window starts: {spi:+.2}");
        }
    }
}

fn print_weather(f: &geoforge_weather::weather::Forecast) {
    let step = if (f.step_days - 1.0).abs() < 1e-9 { "Earth day".to_string() } else { format!("local day of {:.1} h", 24.0 * f.step_days) };
    println!("Weather at {:.2}°, {:.2}°{}, one row per {step}", f.lat, f.lon, if f.at_sea { " (at sea)" } else { "" });
    println!("  {:>9} {:>12} {:>6} {:>6} {:>6} {:>8} {:>10} {:>5} {:>5}  sky", "day", "date", "low", "mean", "high", "precip", "wind", "soil", "snow");
    for d in &f.days {
        let precip = if d.precipitation_mm > 0.0 { format!("{:.1} mm", d.precipitation_mm) } else { "—".into() };
        println!(
            "  {:>9.2} {:>12} {:>6.1} {:>6.1} {:>6.1} {precip:>8} {:>4.0} m/s {:>3} {:>5} {:>5}  {}",
            d.day,
            format!("y{} d{:.0}", d.year, (d.local_day + 1e-6).floor()),
            d.low_c,
            d.mean_c,
            d.high_c,
            d.wind_m_s,
            compass(d.wind_from_deg),
            if f.at_sea { String::new() } else { format!("{:.0}%", 100.0 * d.soil) },
            if d.snowpack_mm >= 1.0 { format!("{:.0}", d.snowpack_mm) } else { "—".into() },
            {
                let mut sky = d.storm.as_ref().map_or_else(|| d.sky.to_string(), |name| format!("{} ({name}, {:.0} hPa)", d.sky, d.pressure_hpa));
                for e in d.events.iter().filter(|e| e.kind != "thunderstorm" || d.sky != "thunderstorm") {
                    sky += &format!("; {}", e.what);
                }
                sky
            }
        );
    }
}

/// "NNE" for 22.5°.
fn compass(deg: f64) -> &'static str {
    const POINTS: [&str; 16] = ["N", "NNE", "NE", "ENE", "E", "ESE", "SE", "SSE", "S", "SSW", "SW", "WSW", "W", "WNW", "NW", "NNW"];
    POINTS[((deg.rem_euclid(360.0) / 22.5).round() as usize) % 16]
}

/// The sky on `day`, printed, and with `to` charted and catalogued.
pub fn sky(w: &World, day: f64, to: Option<&Path>, width: u32) -> R<()> {
    let sys = w.load_system()?.ok_or("this world has no solar system (a hand-made body)")?;
    let body = w.load_body()?;
    let calendar = calendar_of(&body);
    let field = geoforge_ephemeris::sky::starfield(w)?;
    let s = geoforge_ephemeris::sky::sky(&sys, w.manifest.focus, day, calendar.year_days, &field)?;
    let figures = s.figures(&s.constellations_or_automatic(w.load_constellations()?), &field);
    let (year, local) = calendar.date(day);
    let date = |t: f64| geoforge_ephemeris::real_date(&sys, t).map_or(String::new(), |d| format!(", {d}"));
    println!("The sky of {} on day {day} (year {year}, day {local:.1}{}): {} naked-eye stars; {} {:.1} kpc from its centre", body.name, date(day), s.stars.len(), s.galaxy, s.radius_kpc);
    print_stars(&s);
    print_galaxies(&s);
    // Nebulae to binoculars' reach (and the dark clouds over a degree).
    let nebulae = s.nebulae(&field, NEBULA_LIMIT);
    print_nebulae(&nebulae);
    // The home galaxy's globular clusters.
    let galaxy = sys.root.placement.and_then(|a| geoforge_universe::resolve::galaxy(&a).ok());
    let clusters = galaxy.as_ref().map(|g| s.globulars(g, &field, NEBULA_LIMIT)).unwrap_or_default();
    print_globulars(&clusters);
    print_bodies(&s);
    print_eclipses(&s, day, &|t| calendar.date(t), &date, &body.name);
    for f in &figures {
        println!("Constellation {}: {} lines", f.name, f.lines.len());
    }
    if let Some(dir) = to {
        chart_sky(dir, width, &s, &figures, &nebulae, &clusters)?;
    }
    Ok(())
}

fn radec(o: &geoforge_ephemeris::sky::Object) -> String {
    format!("RA {:>5.1}° Dec {:>+5.1}°", o.ra_deg, o.dec_deg)
}

fn print_stars(s: &geoforge_ephemeris::sky::Sky) {
    println!("Brightest stars:");
    for o in s.stars.iter().take(12) {
        let name = o.name.clone().unwrap_or_default();
        println!("  {name:<12} {:>5.2}  {:<7} {:>6.0} ly  {}", o.v, o.spectral_class.as_deref().unwrap_or(""), o.distance, radec(o));
    }
}

fn print_galaxies(s: &geoforge_ephemeris::sky::Sky) {
    if s.galaxies.is_empty() {
        return;
    }
    println!("Other galaxies (to magnitude {:.0}):", geoforge_ephemeris::sky::GALAXY_LIMIT);
    for g in &s.galaxies {
        println!(
            "  {:<24} {:<9} {:>5.1}  {:>7.2} Mly  {:>5.2}° across  RA {:>5.1}° Dec {:>+5.1}°  {:.1} mag/″²: {}",
            g.name,
            g.kind,
            g.v,
            g.distance_mly,
            g.size_deg,
            g.ra_deg,
            g.dec_deg,
            g.surface_brightness,
            g.seen_with()
        );
    }
}

fn print_nebulae(nebulae: &[geoforge_ephemeris::sky::NebulaObject]) {
    if nebulae.is_empty() {
        return;
    }
    println!("Nebulae (to magnitude {NEBULA_LIMIT:.0}, and dark clouds over a degree):");
    for n in nebulae.iter().take(16) {
        let v = n.v.map_or("dark".to_string(), |v| format!("{v:>5.1}"));
        println!("  {:<32} {:<17} {v:>5}  {:>7.0} ly  {:>5.2}° across  RA {:>5.1}° Dec {:>+5.1}°", n.name, n.kind, n.distance_ly, 2.0 * n.radius_deg, n.ra_deg, n.dec_deg);
    }
}

fn print_globulars(clusters: &[geoforge_ephemeris::sky::ClusterObject]) {
    if clusters.is_empty() {
        return;
    }
    println!("Globular clusters (to magnitude {NEBULA_LIMIT:.0}):");
    for c in clusters.iter().take(12) {
        println!("  {:<24} {:>5.1}  {:>7.0} ly  {:.1e} M☉  [Fe/H] {:>+5.2}  RA {:>5.1}° Dec {:>+5.1}°", c.name, c.v, c.distance_ly, c.mass_msun, c.metallicity_dex, c.ra_deg, c.dec_deg);
    }
}

/// The system's own bodies in the sky, and whether each is seen.
fn print_bodies(s: &geoforge_ephemeris::sky::Sky) {
    use geoforge_ephemeris::sky::Kind;
    println!("The system:");
    for o in &s.bodies {
        let name = o.name.clone().unwrap_or_default();
        let kind = match o.kind {
            Kind::Sun => "star",
            Kind::Planet => "planet",
            Kind::Moon => "moon",
            Kind::Star => "",
        };
        let seen = match (o.kind, o.elongation_deg) {
            (Kind::Sun, None) => "the sun".to_string(),
            _ if o.v > geoforge_starfield::sky::NAKED_EYE => "too faint".to_string(),
            _ if !o.visible() => "lost in the glare".to_string(),
            _ => "in view at night".to_string(),
        };
        let elong = o.elongation_deg.map_or(String::new(), |e| format!(", {e:.0}° from the sun"));
        let lit = o.lit.map_or(String::new(), |l| format!(", {:.0}% lit", 100.0 * l));
        println!("  {name:<12} {kind:<6} {:>7.2}  {}{elong}{lit}: {seen}", o.v, radec(o));
    }
}

/// The year's eclipses from `day`, dated by `local` (year, day of year) and `date` (a real
/// calendar's, if any), as seen from `world`.
fn print_eclipses(s: &geoforge_ephemeris::sky::Sky, day: f64, local: &dyn Fn(f64) -> (i64, f64), date: &dyn Fn(f64) -> String, world: &str) {
    if s.eclipses.is_empty() {
        println!("No eclipses in the year from day {day}.");
        return;
    }
    println!("Eclipses in the year from day {day}:");
    for e in &s.eclipses {
        let (y, d) = local(e.day);
        let solar = e.kind == geoforge_ephemeris::EclipseKind::Solar;
        println!(
            "  day {:>8.2} (year {y}, day {d:.1}{}): {:?} {:?} eclipse of {} by {}, magnitude {:.2}",
            e.day,
            date(e.day),
            e.coverage,
            e.kind,
            if solar { &e.star } else { &e.body },
            if solar { &e.body } else { world },
            e.magnitude
        );
    }
}

/// The sky chart (`sky.png`) and catalogue (`sky.json`) in `dir`.
fn chart_sky(
    dir: &Path,
    width: u32,
    s: &geoforge_ephemeris::sky::Sky,
    figures: &[geoforge_ephemeris::sky::Figure],
    nebulae: &[geoforge_ephemeris::sky::NebulaObject],
    clusters: &[geoforge_ephemeris::sky::ClusterObject],
) -> R<()> {
    use geoforge_ephemeris::sky::Kind;
    std::fs::create_dir_all(dir)?;
    let (gw, gh) = (720, 360);
    let glow = s.glow(gw, gh);
    let lines: Vec<[(f64, f64); 2]> = figures.iter().flat_map(|f| f.lines.iter().copied()).collect();
    let points: Vec<geoforge_render::SkyPoint> = s
        .stars
        .iter()
        .chain(s.bodies.iter().filter(|b| b.v <= geoforge_starfield::sky::NAKED_EYE))
        .map(|o| geoforge_render::SkyPoint { ra_deg: o.ra_deg, dec_deg: o.dec_deg, v: o.v, temperature_k: o.temperature_k, ring: matches!(o.kind, Kind::Planet | Kind::Moon) })
        .collect();
    let zodiacal = s.zodiacal(gw, gh);
    let mut patches: Vec<geoforge_render::SkyPatch> = nebulae.iter().filter_map(sky_patch).collect();
    patches.extend(clusters.iter().map(cluster_patch));
    let chart = geoforge_render::SkyChart { glow: &glow, zodiacal: &zodiacal, glow_width: gw, patches: &patches, points: &points, path: &s.ecliptic, lines: &lines };
    let img = geoforge_render::render_sky(width, &chart);
    let png = dir.join("sky.png");
    img.save(&png)?;
    let json = dir.join("sky.json");
    std::fs::write(&json, serde_json::to_string_pretty(s)?)?;
    println!("written {} and {}", png.display(), json.display());
    Ok(())
}

/// How globular cluster `c` is drawn on a chart: by its surface brightness, as for nebulae.
fn cluster_patch(c: &geoforge_ephemeris::sky::ClusterObject) -> geoforge_render::SkyPatch {
    let arcsec = c.radius_deg * 3600.0;
    let sb = c.v + 2.5 * (std::f64::consts::PI * arcsec * arcsec).log10();
    geoforge_render::SkyPatch { ra_deg: c.ra_deg, dec_deg: c.dec_deg, radius_deg: c.radius_deg, colour: [255, 225, 170], strength: 10f64.powf(-0.4 * (sb - 21.0)).min(1.5) as f32, shell: false }
}

/// Nebulae fainter than this are left off the sky's list and chart.
const NEBULA_LIMIT: f64 = 9.0;

/// How nebula `n` is drawn on a chart: lit ones by kind, brighter for a higher surface
/// brightness (full at 21 mag/″², the Milky Way's), dark ones not at all (the glow already
/// has their dust).
fn sky_patch(n: &geoforge_ephemeris::sky::NebulaObject) -> Option<geoforge_render::SkyPatch> {
    let sb = n.surface_brightness?;
    let strength = 10f64.powf(-0.4 * (sb - 21.0)).min(1.2) as f32;
    let colour = match n.kind.as_str() {
        "emission" => [255, 70, 110],
        "reflection" => [90, 140, 255],
        "planetary" => [80, 230, 200],
        "supernova_remnant" => [255, 130, 150],
        _ => return None,
    };
    (strength >= 0.03).then_some(geoforge_render::SkyPatch { ra_deg: n.ra_deg, dec_deg: n.dec_deg, radius_deg: n.radius_deg, colour, strength, shell: n.kind == "supernova_remnant" })
}
