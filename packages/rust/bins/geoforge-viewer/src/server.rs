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
//!                                         system (nebulae::DeepSkyDot), nearest first
//! GET  /api/texture?at=ADDRESS&layer=NAME&width=W[&v=STAMP]    a map as PNG (no wider than
//!                                         its world); with the body's stamp the browser
//!                                         may keep it
//! GET  /api/legend?at=ADDRESS&layer=NAME&width=W[&v=STAMP]     its key (Viewer::key), or null
//! GET  /api/here?at=ADDRESS&lat=D&lon=D[&layer=NAME]   what a made world holds there (here::Here)
//! GET  /api/overlay?at=ADDRESS&name=coast|rivers|plates[&v=STAMP]   an overlay, transparent PNG
//! GET  /api/sky?at=ADDRESS&day=D            a made world's sky on day D (chart::Chart)
//! GET  /api/skyglow?at=ADDRESS[&v=STAMP]   its galaxy's glow and zodiacal light as PNG
//! POST /api/make?at=ADDRESS                make the body's world (and focus it)
//! POST /api/generate?at=ADDRESS            generate its layers, in the background
//! ```
//!
//! Each connection carries one request and is closed once it is answered, so no request
//! waits behind a connection a browser keeps open. As it starts, the server works out ahead
//! what is slow the first time ([`Viewer::warm`]).

use crate::{Result, ViewError, Viewer, scene};
use geoforge_bodies::worlds::Habitability;
use std::io::{BufRead, BufReader, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::sync::Arc;
use std::time::Duration;

const PAGE: &str = include_str!("../web/index.html");
/// The page's modules, by path.
const MODULES: [(&str, &str); 6] = [
    ("/app.js", include_str!("../web/app.js")),
    ("/core.js", include_str!("../web/core.js")),
    ("/levels.js", include_str!("../web/levels.js")),
    ("/body.js", include_str!("../web/body.js")),
    ("/sky.js", include_str!("../web/sky.js")),
    ("/three.js", include_str!("../web/three.js")),
];

/// Grid width of a body made from the viewer, cells.
const MAKE_WIDTH: u32 = 1024;
/// How long a connection may take to send its request.
const READ_TIMEOUT: Duration = Duration::from_secs(30);
/// The largest request body read (the API's requests carry none).
const MAX_BODY: usize = 1 << 16;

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
    for stream in listener.incoming().flatten() {
        let viewer = Arc::clone(&viewer);
        std::thread::spawn(move || exchange(&viewer, &stream));
    }
}

/// An answer: its status, content type and body.
struct Answer {
    status: u16,
    kind: &'static str,
    body: Vec<u8>,
    /// What a browser may keep: what is named by a stamp stays the same.
    lasting: bool,
}

/// Read one request from `stream`, answer it and close the connection.
fn exchange(viewer: &Arc<Viewer>, stream: &TcpStream) {
    let _ = stream.set_read_timeout(Some(READ_TIMEOUT));
    let Some((method, target)) = read_request(&mut BufReader::new(stream)) else { return };
    let answer = handle(viewer, &method, &target);
    let reason = if answer.status == 200 { "OK" } else { "Bad Request" };
    let keep = if answer.lasting { "public, max-age=31536000, immutable" } else { "no-cache" };
    let head = format!("HTTP/1.1 {} {reason}\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: {keep}\r\nConnection: close\r\n\r\n", answer.status, answer.kind, answer.body.len());
    let mut out = stream;
    let _ = out.write_all(head.as_bytes()).and_then(|()| out.write_all(&answer.body)).and_then(|()| out.flush());
    let _ = stream.shutdown(Shutdown::Both);
}

/// A request's method and target (path and query), its headers read and any body skipped;
/// `None` if the connection closes or sends something else.
fn read_request(reader: &mut impl BufRead) -> Option<(String, String)> {
    let mut line = String::new();
    reader.read_line(&mut line).ok()?;
    let mut parts = line.split_whitespace();
    let (method, target) = (parts.next()?.to_owned(), parts.next()?.to_owned());
    let mut length = 0;
    loop {
        let mut header = String::new();
        if reader.read_line(&mut header).ok()? == 0 {
            return None;
        }
        let header = header.trim_end();
        if header.is_empty() {
            break;
        }
        match header.split_once(':') {
            Some((name, value)) if name.eq_ignore_ascii_case("content-length") => length = value.trim().parse().ok()?,
            _ => {}
        }
    }
    let mut body = vec![0; length.min(MAX_BODY)];
    reader.read_exact(&mut body).ok()?;
    Some((method, target))
}

fn handle(viewer: &Arc<Viewer>, method: &str, url: &str) -> Answer {
    let (path, query) = url.split_once('?').unwrap_or((url, ""));
    let arg = |k: &str| query.split('&').filter_map(|kv| kv.split_once('=')).find(|(key, _)| *key == k).map(|(_, v)| decode(v));
    // What is named by a stamp stays the same.
    let lasting = arg("v").is_some_and(|v| !v.is_empty());
    let picture = |d: std::sync::Arc<crate::cache::Drawn>| Answer { status: 200, kind: "image/png", body: d.png.clone(), lasting };
    let answer = match (method, path) {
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
        ("GET", "/api/habitable") => at(viewer, arg("at")).and_then(|a| {
            let scene::Scene::Stars(st) = viewer.scene(&a, true)? else { return Err(ViewError("no stars there".into())) };
            let systems: Vec<geoforge_core::address::Address> = st.stars.iter().filter_map(|s| s.address.parse().ok()).collect();
            let found: Vec<serde_json::Value> = systems
                .iter()
                .zip(viewer.habitability(&systems))
                .filter(|(_, h)| *h != Habitability::None)
                .map(|(a, h)| serde_json::json!({ "address": a.to_string(), "habitability": if h == Habitability::Temperate { "temperate" } else { "habitable" } }))
                .collect();
            Ok(json(&found))
        }),
        ("GET", "/api/exotics") => at(viewer, arg("at")).and_then(|a| {
            let list = match viewer.exotics() {
                Ok(l) => l,
                Err(e) => return Ok(json(&serde_json::json!({ "error": e.to_string() }))),
            };
            let scene::Scene::Stars(st) = viewer.scene(&a, true)? else { return Err(ViewError("no stars there".into())) };
            let systems: Vec<geoforge_core::address::Address> = st.stars.iter().filter_map(|s| s.address.parse().ok()).collect();
            let found: Vec<serde_json::Value> =
                systems.iter().zip(viewer.exotics_in(&systems)).filter(|(_, m)| !m.is_empty()).map(|(a, m)| serde_json::json!({ "address": a.to_string(), "materials": m })).collect();
            let materials: Vec<serde_json::Value> = list.materials.iter().map(|m| serde_json::json!({ "name": m.name, "colour": m.rgb(), "note": m.note })).collect();
            Ok(json(&serde_json::json!({ "materials": materials, "systems": found })))
        }),
        ("GET", "/api/nebulae") => at(viewer, arg("at")).and_then(|a| viewer.nebulae(&a)).map(|n| json(&n)),
        ("GET", "/api/search") => viewer.search(&arg("q").unwrap_or_default()).map(|h| json(&h)),
        ("GET", "/api/texture") => at(viewer, arg("at")).and_then(|a| {
            let width = arg("width").and_then(|w| w.parse().ok()).unwrap_or(1024);
            viewer.drawn(&a, &arg("layer").unwrap_or_else(|| "appearance".into()), width).map(picture)
        }),
        ("GET", "/api/legend") => at(viewer, arg("at")).and_then(|a| {
            let width = arg("width").and_then(|w| w.parse().ok()).unwrap_or(1024);
            viewer.key(&a, &arg("layer").unwrap_or_else(|| "appearance".into()), width).map(|k| Answer { lasting, ..json(&k) })
        }),
        ("GET", "/api/overlay") => at(viewer, arg("at")).and_then(|a| viewer.overlay(&a, &arg("name").unwrap_or_default())).map(picture),
        ("GET", "/api/sky") => at(viewer, arg("at")).and_then(|a| Ok(json(&viewer.sky(&a)?.chart(arg("day").and_then(|d| d.parse().ok()).unwrap_or(0.0))))),
        ("GET", "/api/skyglow") => at(viewer, arg("at")).and_then(|a| viewer.sky_glow(&a)).map(picture),
        ("GET", "/api/here") => at(viewer, arg("at")).and_then(|a| {
            let degrees = |k: &str| arg(k).and_then(|v| v.parse::<f64>().ok()).filter(|v| v.is_finite()).ok_or_else(|| ViewError(format!("give {k}=degrees")));
            viewer.here(&a, degrees("lat")?, degrees("lon")?, arg("layer").as_deref()).map(|h| json(&h))
        }),
        ("POST", "/api/make") => at(viewer, arg("at")).and_then(|a| viewer.make(&a, MAKE_WIDTH)).map(|w| json(&serde_json::json!({ "address": w.manifest.address.map(|a| a.to_string()) }))),
        ("POST", "/api/generate") => at(viewer, arg("at")).map(|a| {
            let v = Arc::clone(viewer);
            v.jobs.lock().expect("jobs").insert(a, "queued".into());
            std::thread::spawn(move || {
                let _ = v.generate(&a, MAKE_WIDTH);
            });
            json(&serde_json::json!({ "address": a.to_string(), "job": "queued" }))
        }),
        _ => Err(ViewError(format!("nothing at {path}"))),
    };
    answer.unwrap_or_else(|e| Answer { status: 400, kind: "application/json", body: serde_json::json!({ "error": e.0 }).to_string().into_bytes(), lasting: false })
}

fn at(viewer: &Viewer, text: Option<String>) -> Result<geoforge_core::address::Address> {
    viewer.parse(&text.ok_or_else(|| ViewError("give an address: at=…".into()))?)
}

fn text(s: &str, kind: &'static str) -> Answer {
    Answer { status: 200, kind, body: s.as_bytes().to_vec(), lasting: false }
}

fn json<T: serde::Serialize>(v: &T) -> Answer {
    Answer { status: 200, kind: "application/json", body: serde_json::to_vec(v).unwrap_or_default(), lasting: false }
}

/// A URL query value: `+` and `%XX` decoded.
fn decode(v: &str) -> String {
    let bytes = v.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'+' => out.push(b' '),
            b'%' if i + 2 < bytes.len() => {
                if let Ok(b) = u8::from_str_radix(std::str::from_utf8(&bytes[i + 1..i + 3]).unwrap_or("zz"), 16) {
                    out.push(b);
                    i += 2;
                } else {
                    out.push(b'%');
                }
            }
            b => out.push(b),
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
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

    /// A request's method and target are read, its headers and body passed over; a
    /// connection that closes early gives nothing.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-005"))]
    fn requests_are_read() {
        let mut rq: &[u8] = b"POST /api/make?at=7 HTTP/1.1\r\nHost: x\r\nContent-Length: 3\r\n\r\nabc";
        assert_eq!(super::read_request(&mut rq), Some(("POST".into(), "/api/make?at=7".into())));
        let mut cut: &[u8] = b"GET / HTTP/1.1\r\nHost: x\r\n";
        assert_eq!(super::read_request(&mut cut), None);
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
                    s.write_all(b"GET /api/start HTTP/1.1\r\nHost: x\r\n\r\n").unwrap();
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

    /// A map asked for with its body's stamp may be kept by the browser; one without may not.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-009"))]
    fn stamped_maps_may_be_kept() {
        let dir = std::env::temp_dir().join(format!("geoforge-viewer-lasting-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut u = UniverseDir::create(&dir, Address::universe(Seed(3))).unwrap();
        let w = geoforge_pipeline::create_at(&mut u, &Address::universe(Seed(3)), None, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 }).unwrap();
        let at = super::decode(&w.manifest.address.unwrap().to_string()).replace('/', "%2F");
        let viewer = std::sync::Arc::new(Viewer::open(&dir).unwrap());
        let ask = |extra: &str| super::handle(&viewer, "GET", &format!("/api/texture?at={at}&layer=appearance&width=64{extra}"));
        let (kept, fresh) = (ask("&v=0123abcd"), ask(""));
        assert!(kept.status == 200 && kept.lasting && kept.kind == "image/png");
        assert!(fresh.status == 200 && !fresh.lasting);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-003"))]
    fn queries_decode() {
        assert_eq!(super::decode("7%2Fh5%3A0%2C-1%2C0%3A37.0+x"), "7/h5:0,-1,0:37.0 x");
        assert_eq!(super::decode("100%"), "100%");
    }
}
