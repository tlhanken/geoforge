//! A small HTTP server for a page and its API on this computer: each connection carries one
//! request and is closed once it is answered, on its own thread. Only the page itself and
//! programs may ask ([`Request::ours`]), and what one request may cost is limited.

pub mod held;
pub mod shelf;

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::sync::Arc;
use std::time::Duration;

/// How long a connection may take to send its request.
const READ_TIMEOUT: Duration = Duration::from_secs(10);
/// How long an answer may wait for its reader.
const WRITE_TIMEOUT: Duration = Duration::from_secs(60);
/// The longest request line and headers read, bytes.
const MAX_HEAD: u64 = 1 << 15;
/// The most connections answered at once.
const MAX_CONNECTIONS: usize = 64;
/// The largest request body taken, bytes.
const MAX_BODY: usize = 1 << 20;

/// Answer every connection `listener` accepts by `handle`, until the process ends.
pub fn answer(listener: &TcpListener, handle: impl Fn(&Request) -> Answer + Send + Sync + 'static) {
    let handle = Arc::new(handle);
    // Each connection holds a share of this while it lasts.
    let open = Arc::new(());
    for stream in listener.incoming().flatten() {
        if Arc::strong_count(&open) > MAX_CONNECTIONS {
            continue; // Dropped, which closes it.
        }
        let (handle, share) = (Arc::clone(&handle), Arc::clone(&open));
        std::thread::spawn(move || {
            exchange(&*handle, &stream);
            drop(share);
        });
    }
}

/// An answer: its status, content type and body.
pub struct Answer {
    pub status: u16,
    pub kind: &'static str,
    pub body: Vec<u8>,
    /// What a browser may keep: what is named by a stamp stays the same.
    pub lasting: bool,
}

/// Read one request from `stream`, answer it and close the connection.
fn exchange(handle: &impl Fn(&Request) -> Answer, stream: &TcpStream) {
    let _ = stream.set_read_timeout(Some(READ_TIMEOUT));
    let _ = stream.set_write_timeout(Some(WRITE_TIMEOUT));
    let Some(request) = read_request(&mut BufReader::new(stream)) else { return };
    let answer = if !request.ours() {
        refusal(403, "this viewer answers only its own page, at localhost or an IP address")
    } else if request.too_long {
        refusal(413, "that is too much at once")
    } else {
        handle(&request)
    };
    let reason = match answer.status {
        200 => "OK",
        403 => "Forbidden",
        413 => "Content Too Large",
        _ => "Bad Request",
    };
    let keep = if answer.lasting { "public, max-age=31536000, immutable" } else { "no-cache" };
    let head = format!(
        "HTTP/1.1 {} {reason}\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: {keep}\r\nX-Content-Type-Options: nosniff\r\nCross-Origin-Resource-Policy: same-origin\r\nX-Frame-Options: DENY\r\nConnection: close\r\n\r\n",
        answer.status,
        answer.kind,
        answer.body.len()
    );
    let mut out = stream;
    let _ = out.write_all(head.as_bytes()).and_then(|()| out.write_all(&answer.body)).and_then(|()| out.flush());
    let _ = stream.shutdown(Shutdown::Both);
}

/// A request: what it asks, and whom its sender says it is asking and from where.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct Request {
    pub method: String,
    /// Path and query.
    pub target: String,
    pub host: String,
    pub origin: Option<String>,
    pub body: Vec<u8>,
    /// Whether its body was longer than is taken, and so was not read whole.
    pub too_long: bool,
}

impl Request {
    /// What is asked for, without its arguments.
    #[must_use]
    pub fn path(&self) -> &str {
        self.target.split_once('?').map_or(&self.target, |(path, _)| path)
    }

    /// The argument `name`, decoded.
    #[must_use]
    pub fn arg(&self, name: &str) -> Option<String> {
        let (_, query) = self.target.split_once('?')?;
        query.split('&').filter_map(|kv| kv.split_once('=')).find(|(k, _)| *k == name).map(|(_, v)| decode(v))
    }

    /// The argument `name` as a number, if it is one.
    #[must_use]
    pub fn number<T: std::str::FromStr>(&self, name: &str) -> Option<T> {
        self.arg(name)?.parse().ok()
    }

    /// Whether it comes from the viewer's own page (or a program, which names no origin). A
    /// page of another site can send requests here, so one that changes something must have
    /// been sent by a page of this address; and another site can point its own name here to
    /// read the answers, so the host asked for must be this computer or an address, not a name.
    #[must_use]
    pub fn ours(&self) -> bool {
        let name = self.host.rsplit_once(':').filter(|(_, port)| port.bytes().all(|b| b.is_ascii_digit())).map_or(self.host.as_str(), |(name, _)| name);
        let address = name.trim_start_matches('[').trim_end_matches(']').parse::<std::net::IpAddr>().is_ok();
        let here = name.eq_ignore_ascii_case("localhost") || address;
        here && self.origin.as_ref().is_none_or(|o| o.strip_prefix("http://").is_some_and(|o| o.eq_ignore_ascii_case(&self.host)))
    }
}

/// Read a request, its headers and its body; `None` if the connection closes,
/// sends something else or never ends its headers.
fn read_request(reader: &mut impl BufRead) -> Option<Request> {
    let mut head = reader.by_ref().take(MAX_HEAD);
    let mut line = String::new();
    head.read_line(&mut line).ok()?;
    let mut parts = line.split_whitespace();
    let mut request = Request { method: parts.next()?.to_owned(), target: parts.next()?.to_owned(), ..Default::default() };
    let mut length = 0;
    loop {
        let mut header = String::new();
        if head.read_line(&mut header).ok()? == 0 {
            return None;
        }
        let header = header.trim_end();
        if header.is_empty() {
            break;
        }
        let Some((name, value)) = header.split_once(':') else { continue };
        let value = value.trim();
        match name.to_ascii_lowercase().as_str() {
            "content-length" => length = value.parse().ok()?,
            "host" => value.clone_into(&mut request.host),
            "origin" => request.origin = Some(value.to_owned()),
            _ => {}
        }
    }
    request.too_long = length > MAX_BODY;
    request.body = vec![0; length.min(MAX_BODY)];
    reader.read_exact(&mut request.body).ok()?;
    Some(request)
}

/// A URL query value: `+` and `%XX` decoded.
#[must_use]
pub fn decode(v: &str) -> String {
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

/// An answer in text of `kind`.
#[must_use]
pub fn text(s: &str, kind: &'static str) -> Answer {
    Answer { status: 200, kind, body: s.as_bytes().to_vec(), lasting: false }
}

/// `v` as a JSON answer.
pub fn json<T: serde::Serialize>(v: &T) -> Answer {
    Answer { status: 200, kind: "application/json", body: serde_json::to_vec(v).unwrap_or_default(), lasting: false }
}

/// A refusal, saying why.
#[must_use]
pub fn refusal(status: u16, why: &str) -> Answer {
    Answer { status, ..json(&serde_json::json!({ "error": why })) }
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    /// A request's method, target and body are read, its headers passed over; a
    /// connection that closes early gives nothing.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-001"))]
    fn requests_are_read() {
        let mut rq: &[u8] = b"POST /api/make?at=7 HTTP/1.1\r\nHost: x\r\nContent-Length: 3\r\n\r\nabc";
        let request = super::read_request(&mut rq).unwrap();
        assert_eq!((request.method.as_str(), request.target.as_str(), request.host.as_str(), request.body.as_slice()), ("POST", "/api/make?at=7", "x", b"abc".as_slice()));
        let mut cut: &[u8] = b"GET / HTTP/1.1\r\nHost: x\r\n";
        assert_eq!(super::read_request(&mut cut), None);
    }

    /// Headers without end are given up on, having been read only so far.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-002"))]
    fn endless_headers_are_given_up_on() {
        let mut endless = std::io::BufReader::new(b"GET /".chain(std::io::repeat(b'a')));
        assert_eq!(super::read_request(&mut endless), None);
        let mut many = std::io::BufReader::new(b"GET / HTTP/1.1\r\n".chain(std::io::repeat(b'\n')));
        assert!(super::read_request(&mut many).is_some_and(|r| !r.ours()), "a request naming no host");
    }

    /// The viewer's own page and programs are answered; another site's page, or another
    /// site's name pointed at this computer, is not.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-003"))]
    fn other_sites_are_refused() {
        let ours = |host: &str, origin: Option<&str>| super::Request { host: host.into(), origin: origin.map(Into::into), ..Default::default() }.ours();
        for host in ["localhost:8137", "127.0.0.1:8137", "192.168.1.20:8137", "[::1]:8137", "LOCALHOST"] {
            assert!(ours(host, None) && ours(host, Some(&format!("http://{host}"))), "{host}");
            assert!(!ours(host, Some("https://evil.example")) && !ours(host, Some("null")) && !ours(host, Some("http://localhost:3000")), "{host}");
        }
        for host in ["evil.example", "evil.example:8137", "127.0.0.1.evil.example:8137", "localhost.evil.example", ""] {
            assert!(!ours(host, None), "{host}");
        }
    }

    /// A body longer than is taken is read no further, and the request is known for it.
    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-005"))]
    fn long_bodies_are_not_taken() {
        let of = |n: usize| {
            let head = format!("POST /api/paint HTTP/1.1\r\nHost: localhost\r\nContent-Length: {n}\r\n\r\n");
            super::read_request(&mut std::io::BufReader::new(std::io::Cursor::new(head).chain(std::io::repeat(b'x')))).unwrap()
        };
        assert!(!of(super::MAX_BODY).too_long);
        let long = of(usize::MAX);
        assert!(long.too_long && long.body.len() == super::MAX_BODY);
    }

    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-004"))]
    fn queries_decode() {
        assert_eq!(super::decode("7%2Fh5%3A0%2C-1%2C0%3A37.0+x"), "7/h5:0,-1,0:37.0 x");
        assert_eq!(super::decode("100%"), "100%");
        let r = super::Request { target: "/api/here?at=7%2Fh5&lat=-1.5&v".into(), ..Default::default() };
        assert!(r.path() == "/api/here" && r.arg("at").as_deref() == Some("7/h5") && r.number("lat") == Some(-1.5));
        assert!(r.arg("v").is_none() && r.number::<f64>("at").is_none());
    }
}
