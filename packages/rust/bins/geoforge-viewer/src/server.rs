//! The viewer behind a local web server: the page and its script, and an API by address.
//!
//! ```text
//! GET  /                                   the page
//! GET  /api/start                          the universe, its focus body and home galaxy
//! GET  /api/scene?at=ADDRESS[&stars=1]     a scene (scene::Scene as JSON)
//! GET  /api/search?q=TEXT                  hits (search::Hit)
//! GET  /api/habitable?at=ADDRESS          the systems around it with a habitable or
//!                                         temperate world: [{address, habitability}]
//! GET  /api/exotics?at=ADDRESS            the systems around it holding fictional materials:
//!                                         {materials: [{name, colour}], systems: [{address,
//!                                         materials}]}, or {error} if exotics.toml is faulty
//! GET  /api/nebulae?at=ADDRESS            the nebulae round a galaxy's home star or round a
//!                                         system (geoforge_universe::dots::DeepSkyDot), nearest first
//! GET  /api/texture?at=ADDRESS&layer=NAME&width=W[&v=STAMP]    a map as PNG (no wider than
//!                                         its world); with the body's stamp the browser
//!                                         may keep it
//! GET  /api/legend?at=ADDRESS&layer=NAME&width=W[&v=STAMP]     its key (Viewer::key), or null
//! GET  /api/here?at=ADDRESS&lat=D&lon=D[&layer=NAME]   what a made world holds there (here::Here)
//! GET  /api/local?at=ADDRESS&lat=D&lon=D     a map of the country about a place, a page of its own
//! GET  /api/overlay?at=ADDRESS&name=clouds|coast|rivers|plates|borders|roads|painted[&v=STAMP]   an
//!                                         overlay, transparent PNG
//! GET  /api/places?at=ADDRESS&map=landmarks|passes|deposits   what stands or lies where (geoforge_lists::Listed)
//! GET  /api/animals?at=ADDRESS             its animals, by name (geoforge_lists::animals::Animal); the map of where one
//!                                         lives is `creatures/ID`, of them all `creatures`
//! GET  /api/animal?at=ADDRESS&id=ID        what one is like (geoforge_lists::animals::About)
//! GET  /api/past?at=ADDRESS                what its layers tell of its past (geoforge_lists::Telling)
//! GET  /api/sky?at=ADDRESS[&on=DATE]        a made world's sky on a date (date::On; the present
//!                                         if left out) (chart::Chart)
//! GET  /api/weather?at=ADDRESS[&on=DATE][&lat=D&lon=D]   its storms, and a place's days from it
//!                                         (outlook::Told)
//! GET  /api/weathermap?at=ADDRESS[&on=DATE]&width=W[&v=STAMP]   the date's weather map as PNG
//! GET  /api/skyglow?at=ADDRESS[&v=STAMP]   its galaxy's glow and zodiacal light as PNG
//! POST /api/localmark?at=ADDRESS           change its local maps by what is sent (geoforge_local_map::Marks)
//! POST /api/localback?at=ADDRESS&lat=D&lon=D   take back every change on the local map there
//! POST /api/make?at=ADDRESS                make the body's world (and focus it)
//! POST /api/generate?at=ADDRESS            generate its layers, in the background
//! GET  /api/brushes?at=ADDRESS             what a made world is painted with (world::Brushes)
//! GET  /api/told?at=ADDRESS&map=NAME&lat=D&lon=D   what is said of the region or place there
//! POST /api/plates?at=ADDRESS              which way its plates go under the strokes sent
//!                                         (strokes::Plates); the world stays as it is
//! POST /api/paint?at=ADDRESS               paint it by what is sent (world::Painting), and
//!                                         generate it
//! POST /api/unpaint?at=ADDRESS             take all its paint off, and generate it
//! ```
//!
//! Each connection carries one request and is closed once it is answered, so no request
//! waits behind a connection a browser keeps open. Only the viewer's own page may ask: a
//! request naming another site, or sent by another site's page, is refused ([`geoforge_http`]).
//! As it starts, the server works out ahead
//! what is slow the first time ([`Viewer::warm`]).

use crate::{Result, ViewError, Viewer, scene};
use geoforge_core::address::Address;
use geoforge_ephemeris::date::On;
use geoforge_http::{Answer, Request, json, refusal, text};
use std::net::TcpListener;
use std::sync::Arc;

const PAGE: &str = include_str!("../web/index.html");
/// The page's modules, by path.
const MODULES: [(&str, &str); 16] = [
    ("/app.js", include_str!("../web/app.js")),
    ("/core.js", include_str!("../web/core.js")),
    ("/geo.js", include_str!("../web/geo.js")),
    ("/levels.js", include_str!("../web/levels.js")),
    ("/animals.js", include_str!("../web/animals.js")),
    ("/picker.js", include_str!("../web/picker.js")),
    ("/body.js", include_str!("../web/body.js")),
    ("/paint.js", include_str!("../web/paint.js")),
    ("/marks.js", include_str!("../web/marks.js")),
    ("/past.js", include_str!("../web/past.js")),
    ("/pins.js", include_str!("../web/pins.js")),
    ("/plates.js", include_str!("../web/plates.js")),
    ("/sky.js", include_str!("../web/sky.js")),
    ("/dates.js", include_str!("../web/dates.js")),
    ("/weather.js", include_str!("../web/weather.js")),
    ("/three.js", include_str!("../web/three.js")),
];

/// Grid width of a body made from the viewer, cells.
const MAKE_WIDTH: u32 = 1024;
/// Serve `viewer` at `address` (e.g. `127.0.0.1:8137`) until the process ends, each
/// connection on its own thread.
///
/// # Errors
/// If the address cannot be listened on.
pub fn serve(viewer: Viewer, address: &str) -> Result<()> {
    let listener = TcpListener::bind(address).map_err(|e| ViewError(format!("cannot listen on {address}: {e}")))?;
    serve_on(&listener, viewer);
    Ok(())
}

/// Answer every connection `listener` accepts, until the process ends.
fn serve_on(listener: &TcpListener, viewer: Viewer) {
    let viewer = Arc::new(viewer);
    let warming = Arc::clone(&viewer);
    std::thread::spawn(move || warming.warm());
    geoforge_http::answer(listener, move |request| handle(&viewer, request));
}

/// The systems round an address with a habitable or temperate body.
fn habitable(viewer: &Viewer, a: &Address) -> Result<Answer> {
    let systems = systems(viewer, a)?;
    let found: Vec<serde_json::Value> =
        systems.iter().zip(viewer.habitability(&systems)).filter_map(|(a, h)| Some(serde_json::json!({ "address": a.to_string(), "habitability": h.name()? }))).collect();
    Ok(json(&found))
}

/// The systems round an address that hold fictional materials, and the materials.
fn exotics(viewer: &Viewer, a: &Address) -> Result<Answer> {
    let list = match viewer.exotics() {
        Ok(l) => l,
        Err(e) => return Ok(json(&serde_json::json!({ "error": e.to_string() }))),
    };
    let systems = systems(viewer, a)?;
    let found: Vec<serde_json::Value> =
        systems.iter().zip(viewer.exotics_in(&systems)).filter(|(_, m)| !m.is_empty()).map(|(a, m)| serde_json::json!({ "address": a.to_string(), "materials": m })).collect();
    let materials: Vec<serde_json::Value> = list.materials.iter().map(|m| serde_json::json!({ "name": m.name, "colour": m.rgb(), "note": m.note })).collect();
    Ok(json(&serde_json::json!({ "materials": materials, "systems": found })))
}

fn handle(viewer: &Arc<Viewer>, request: &Request) -> Answer {
    let path = request.path();
    let arg = |k: &str| request.arg(k);
    let width = || request.number("width").unwrap_or(1024);
    let degrees = |k: &str| request.number(k).filter(|v: &f64| v.is_finite()).ok_or_else(|| ViewError(format!("give {k}=degrees")));
    let on = || arg("on").map_or(Ok(On::Day(0.0)), |d| d.parse());
    // What is named by the body's current stamp stays the same.
    let lasting_for = |a: &Address| arg("v").filter(|v| !v.is_empty()).is_some_and(|v| viewer.world(a).ok().flatten().is_some_and(|w| w.stamp() == v));
    let picture = |d: std::sync::Arc<crate::cache::Drawn>, lasting: bool| Answer { status: 200, kind: "image/png", body: d.png.clone(), lasting };
    let answer = match (request.method.as_str(), path) {
        ("GET", "/") => Ok(text(PAGE, "text/html; charset=utf-8")),
        ("GET", m) if MODULES.iter().any(|(p, _)| *p == m) => Ok(text(MODULES.iter().find(|(p, _)| *p == m).map_or("", |(_, js)| js), "text/javascript; charset=utf-8")),
        ("GET", "/api/start") => {
            let (universe, focus) = viewer.start();
            Ok(json(&serde_json::json!({ "universe": universe.to_string(), "focus": focus.map(|f| f.to_string()), "home": viewer.home().to_string() })))
        }
        ("GET", "/api/scene") => at(viewer, arg("at")).and_then(|a| {
            let mut v = serde_json::to_value(viewer.scene(&a, arg("stars").is_some())?).map_err(|e| ViewError(e.to_string()))?;
            v["crumbs"] = serde_json::to_value(viewer.crumbs(&a)?).map_err(|e| ViewError(e.to_string()))?;
            Ok(json(&v))
        }),
        ("GET", "/api/habitable") => at(viewer, arg("at")).and_then(|a| habitable(viewer, &a)),
        ("GET", "/api/exotics") => at(viewer, arg("at")).and_then(|a| exotics(viewer, &a)),
        ("GET", "/api/nebulae") => at(viewer, arg("at")).and_then(|a| viewer.nebulae(&a)).map(|n| json(&n)),
        ("GET", "/api/search") => viewer.search(&arg("q").unwrap_or_default()).map(|h| json(&h)),
        ("GET", "/api/texture") => at(viewer, arg("at")).and_then(|a| viewer.drawn(&a, &arg("layer").unwrap_or_else(|| "appearance".into()), width()).map(|d| picture(d, lasting_for(&a)))),
        ("GET", "/api/legend") => at(viewer, arg("at")).and_then(|a| {
            let lasting = lasting_for(&a);
            viewer.key(&a, &arg("layer").unwrap_or_else(|| "appearance".into()), width()).map(|k| Answer { lasting, ..json(&k) })
        }),
        ("GET", "/api/overlay") => at(viewer, arg("at")).and_then(|a| viewer.overlay(&a, &arg("name").unwrap_or_default()).map(|d| picture(d, lasting_for(&a)))),
        ("GET", "/api/sky") => at(viewer, arg("at")).and_then(|a| Ok(json(&viewer.layers(&a)?.sky()?.chart_on(on()?)?))),
        ("GET", "/api/weather") => at(viewer, arg("at")).and_then(|a| {
            let place = arg("lat").map(|_| Ok::<_, ViewError>((degrees("lat")?.clamp(-90.0, 90.0), degrees("lon")?))).transpose()?;
            let l = viewer.layers(&a)?;
            Ok(json(&l.outlook()?.tell(&l.world, &l, on()?, place)?))
        }),
        ("GET", "/api/weathermap") => at(viewer, arg("at")).and_then(|a| viewer.weather_map(&a, on()?, width()).map(|d| picture(d, false))),
        ("GET", "/api/skyglow") => at(viewer, arg("at")).and_then(|a| viewer.sky_glow(&a).map(|d| picture(d, lasting_for(&a)))),
        ("GET", "/api/here") => at(viewer, arg("at")).and_then(|a| viewer.here(&a, degrees("lat")?, degrees("lon")?, arg("layer").as_deref())).map(|h| json(&h)),
        ("GET", "/api/places") => at(viewer, arg("at")).and_then(|a| viewer.places(&a, &arg("map").unwrap_or_default())).map(|l| json(&l)),
        ("GET", "/api/animals") => at(viewer, arg("at")).and_then(|a| viewer.animals(&a)).map(|l| json(&l)),
        ("GET", "/api/animal") => at(viewer, arg("at")).and_then(|a| viewer.animal(&a, &arg("id").unwrap_or_default())).map(|l| json(&l)),
        ("GET", "/api/past") => at(viewer, arg("at")).and_then(|a| viewer.past(&a)).map(|p| json(&p)),
        ("GET", "/api/told") => at(viewer, arg("at")).and_then(|a| viewer.told(&a, &arg("map").unwrap_or_default(), degrees("lat")?, degrees("lon")?)).map(|t| json(&t)),
        ("GET", "/api/local") => at(viewer, arg("at")).and_then(|a| viewer.local(&a, degrees("lat")?, degrees("lon")?)).map(|page| text(&page, "text/html; charset=utf-8")),
        ("POST", "/api/localmark") => at(viewer, arg("at")).and_then(|a| viewer.mark_local(&a, &request.body)).map(|()| json(&serde_json::json!({}))),
        ("POST", "/api/localback") => at(viewer, arg("at")).and_then(|a| viewer.take_back_local(&a, degrees("lat")?, degrees("lon")?)).map(|()| json(&serde_json::json!({}))),
        ("POST", "/api/make") => at(viewer, arg("at")).and_then(|a| viewer.make(&a, MAKE_WIDTH)).map(|w| json(&serde_json::json!({ "address": w.manifest.address.map(|a| a.to_string()) }))),
        ("POST", "/api/generate") => at(viewer, arg("at")).and_then(|a| {
            if viewer.queue(&a)? {
                viewer.begin(a, MAKE_WIDTH);
            }
            Ok(json(&serde_json::json!({ "address": a.to_string(), "job": "queued" })))
        }),
        ("POST", "/api/plates") => at(viewer, arg("at")).and_then(|a| viewer.plates(&a, &request.body)).map(|p| json(&p)),
        ("GET", "/api/brushes") => at(viewer, arg("at")).and_then(|a| viewer.brushes(&a)).map(|b| json(&b)),
        ("POST", "/api/paint" | "/api/unpaint") => at(viewer, arg("at")).and_then(|a| {
            if path == "/api/paint" {
                viewer.paint(&a, &request.body)?
            } else {
                viewer.unpaint(&a)?
            }
            viewer.begin(a, MAKE_WIDTH);
            Ok(json(&serde_json::json!({ "address": a.to_string(), "job": "queued" })))
        }),
        _ => Err(ViewError(format!("nothing at {path}"))),
    };
    answer.unwrap_or_else(|e| refusal(400, &e.0))
}

fn at(viewer: &Viewer, text: Option<String>) -> Result<Address> {
    viewer.parse(&text.ok_or_else(|| ViewError("give an address: at=…".into()))?)
}

/// The systems among the stars round `a`.
fn systems(viewer: &Viewer, a: &Address) -> Result<Vec<Address>> {
    let scene::Scene::Stars(st) = viewer.scene(a, true)? else { return Err(ViewError("no stars there".into())) };
    Ok(st.stars.iter().filter_map(|s| s.address.parse().ok()).collect())
}

#[cfg(test)]
mod tests {
    use crate::Viewer;
    use geoforge_core::address::Address;
    use geoforge_core::seed::Seed;
    use geoforge_store::UniverseDir;
    use std::io::{Read, Write};
    use std::net::{TcpListener, TcpStream};
    use std::time::Duration;

    /// A world asked for twice is generated once, and only so many wait.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-020"))]
    fn worlds_wait_their_turn() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-queue-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        UniverseDir::create(&dir, Address::universe(Seed(3))).unwrap();
        let viewer = Viewer::open(&dir).unwrap();
        let bodies: Vec<Address> = (0..9).map(|k| format!("3/h6:0,0,-1:17.0/f12:3,-4,0:5/{k}").parse().unwrap()).collect();
        assert!(viewer.queue(&bodies[0]).unwrap() && !viewer.queue(&bodies[0]).unwrap());
        assert!(bodies[1..8].iter().all(|b| viewer.queue(b).unwrap()));
        assert!(viewer.queue(&bodies[8]).is_err());
        viewer.jobs.lock().unwrap().insert(bodies[0], "done".into());
        assert!(viewer.queue(&bodies[8]).unwrap() && viewer.queue(&bodies[0]).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Many connections at once, some left idle: every request is answered and its
    /// connection closed.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-004"))]
    fn every_connection_is_answered() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-serve-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        UniverseDir::create(&dir, Address::universe(Seed(3))).unwrap();
        let viewer = Viewer::open(&dir).unwrap();
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        std::thread::spawn(move || super::serve_on(&listener, viewer));
        let idle: Vec<TcpStream> = (0..8).map(|_| TcpStream::connect(("127.0.0.1", port)).unwrap()).collect();
        let asking: Vec<_> = (0..12)
            .map(|_| {
                std::thread::spawn(move || {
                    let mut s = TcpStream::connect(("127.0.0.1", port)).unwrap();
                    s.set_read_timeout(Some(Duration::from_secs(20))).unwrap();
                    s.write_all(b"GET /api/start HTTP/1.1\r\nHost: localhost\r\n\r\n").unwrap();
                    let mut answer = String::new();
                    s.read_to_string(&mut answer).unwrap();
                    answer
                })
            })
            .collect();
        for answer in asking.into_iter().map(|h| h.join().unwrap()) {
            assert!(answer.starts_with("HTTP/1.1 200 OK\r\n") && answer.contains("Connection: close") && answer.contains("\"universe\":\"3\""), "{answer}");
        }
        drop(idle);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A made world's weather on a date, however the date is given: its map, its storms and a
    /// place's ten days; what is no date, and a body not made, say why not.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-028"))]
    fn the_weather_on_a_date() {
        let (dir, v, body) = crate::testing::generated("weather");
        let viewer = std::sync::Arc::new(v);
        let at = |a: &Address| a.to_string().replace('/', "%2F");
        let ask =
            |path: &str, a: &Address, extra: &str| super::handle(&viewer, &geoforge_http::Request { method: "GET".into(), target: format!("/api/{path}?at={}{extra}", at(a)), ..Default::default() });
        let told = |extra: &str| serde_json::from_slice::<serde_json::Value>(&ask("weather", &body, extra).body).unwrap();
        let there = told("&on=local:0:40&lat=20&lon=30");
        assert_eq!((&there["when"]["local"]["day"], there["forecast"]["days"].as_array().unwrap().len()), (&serde_json::json!(40), 10));
        assert_eq!(there["forecast"]["dates"][1]["local"]["day"], 41);
        // The same moment by its Earth days, and without a place only the storms.
        let same = told(&format!("&on={}", there["when"]["day"]));
        assert!(same["forecast"].is_null() && same["storms"] == there["storms"]);
        let map = ask("weathermap", &body, "&on=earth:0:91&width=128");
        let img = image::load_from_memory(&map.body).unwrap();
        assert_eq!((map.kind, img.width(), img.height()), ("image/png", 128, 64));
        assert_ne!(map.body, ask("weathermap", &body, "&on=earth:0:200&width=128").body, "another day, other weather");
        for (path, a, extra, why) in [
            ("weather", body, "&on=soon", "no date"),
            ("weathermap", body, "&on=real:2026-01-01", "Solar System"),
            ("sky", body, "&on=earth:0", "no date"),
            ("weather", body.up_to(geoforge_core::address::Level::System).body(geoforge_core::key::Key(3)), "", "not made"),
        ] {
            let refused = ask(path, &a, extra);
            assert!(refused.status == 400 && String::from_utf8_lossy(&refused.body).contains(why), "{path} {extra}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A map asked for with its body's stamp may be kept by the browser; one without may not.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-009"))]
    fn stamped_maps_may_be_kept() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-lasting-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(3))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(3)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let at = geoforge_http::decode(&w.manifest.address.unwrap().to_string()).replace('/', "%2F");
        let viewer = std::sync::Arc::new(Viewer::open(&dir).unwrap());
        let ask =
            |extra: &str| super::handle(&viewer, &geoforge_http::Request { method: "GET".into(), target: format!("/api/texture?at={at}&layer=appearance&width=64{extra}"), ..Default::default() });
        let stamp = w.stamp();
        let (kept, stale, fresh) = (ask(&format!("&v={stamp}")), ask("&v=0123abcd"), ask(""));
        assert!(kept.status == 200 && kept.lasting && kept.kind == "image/png");
        assert!(stale.status == 200 && !stale.lasting);
        assert!(fresh.status == 200 && !fresh.lasting);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
