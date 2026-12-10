//! The small HTTP/1.1 layer of `kt gui`: one request per connection, read with fixed limits, and the checks every
//! request must pass before it is answered ([`authorise`]). Written on the standard library alone: the server only
//! ever talks to one browser on this computer, so a full HTTP crate would add code and dependencies for nothing.

use std::io::{BufRead, Read, Write};

/// The largest request head (request line and headers) read, in bytes.
pub const MAX_HEAD: usize = 16 * 1024;
/// The largest request body read, in bytes.
pub const MAX_BODY: usize = 64 * 1024;

/// A request as read from the connection.
#[derive(Debug, Default)]
pub struct Request {
    pub method: String,
    /// The path, without the query, as sent (not decoded).
    pub path: String,
    /// The query's pairs, percent-decoded.
    pub query: Vec<(String, String)>,
    /// The headers, names in lower case.
    pub headers: Vec<(String, String)>,
    pub body: Vec<u8>,
}

impl Request {
    /// The value of a header (the name in lower case); the first one if it is repeated.
    pub fn header(&self, name: &str) -> Option<&str> {
        self.headers.iter().find(|(n, _)| n == name).map(|(_, v)| v.as_str())
    }

    /// The value of a query parameter.
    pub fn query(&self, name: &str) -> Option<&str> {
        self.query.iter().find(|(n, _)| n == name).map(|(_, v)| v.as_str())
    }

    /// The number of headers named `name` (a repeated Host or token header is refused).
    fn count(&self, name: &str) -> usize {
        self.headers.iter().filter(|(n, _)| n == name).count()
    }
}

/// `%41` and `+` decoded; a malformed escape is kept as it is.
pub fn percent_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'+' => out.push(b' '),
            b'%' if i + 2 < b.len() => {
                let hex = |c: u8| (c as char).to_digit(16);
                match (hex(b[i + 1]), hex(b[i + 2])) {
                    (Some(h), Some(l)) => {
                        out.push((h * 16 + l) as u8);
                        i += 3;
                        continue;
                    }
                    _ => out.push(b'%'),
                }
            }
            c => out.push(c),
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Reads one request: the head up to its empty line (at most [`MAX_HEAD`] bytes), then a body of the
/// Content-Length given (at most [`MAX_BODY`] bytes). Chunked bodies are refused.
pub fn read_request(r: &mut impl BufRead) -> Result<Request, String> {
    let mut head = Vec::new();
    loop {
        let mut line = Vec::new();
        let room = (MAX_HEAD - head.len()) as u64 + 1;
        let n = r.by_ref().take(room).read_until(b'\n', &mut line).map_err(|e| e.to_string())?;
        if n == 0 {
            return Err("the connection closed before the request ended".into());
        }
        head.extend_from_slice(&line);
        if head.len() > MAX_HEAD {
            return Err("request head too large".into());
        }
        if line == b"\r\n" || line == b"\n" {
            break;
        }
    }
    let text = std::str::from_utf8(&head).map_err(|_| "request head is not UTF-8")?;
    let mut lines = text.lines();
    let first = lines.next().unwrap_or("");
    let mut parts = first.split(' ');
    let (method, target, version) = (parts.next().unwrap_or(""), parts.next().unwrap_or(""), parts.next().unwrap_or(""));
    if method.is_empty() || !target.starts_with('/') || !version.starts_with("HTTP/1.") || parts.next().is_some() {
        return Err(format!("bad request line: {first}"));
    }
    let (path, query) = target.split_once('?').unwrap_or((target, ""));
    let query = query
        .split('&')
        .filter(|p| !p.is_empty())
        .map(|p| {
            let (k, v) = p.split_once('=').unwrap_or((p, ""));
            (percent_decode(k), percent_decode(v))
        })
        .collect();
    let mut headers = Vec::new();
    for l in lines {
        if l.is_empty() {
            break;
        }
        let (n, v) = l.split_once(':').ok_or_else(|| format!("bad header line: {l}"))?;
        headers.push((n.trim().to_ascii_lowercase(), v.trim().to_string()));
    }
    let mut req = Request { method: method.to_string(), path: path.to_string(), query, headers, body: Vec::new() };
    if req.header("transfer-encoding").is_some() {
        return Err("chunked request bodies are not taken".into());
    }
    if let Some(len) = req.header("content-length") {
        let len: usize = len.parse().map_err(|_| "bad Content-Length")?;
        if len > MAX_BODY {
            return Err("request body too large".into());
        }
        let mut body = vec![0; len];
        r.read_exact(&mut body).map_err(|e| e.to_string())?;
        req.body = body;
    }
    Ok(req)
}

/// Equal strings in a time that does not depend on where they first differ.
pub fn same_secret(a: &str, b: &str) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    a.len() == b.len() && a.iter().zip(b).fold(0u8, |acc, (x, y)| acc | (x ^ y)) == 0
}

/// Why a request was refused (the text of the 403 or 405 answer).
#[derive(Debug, PartialEq, Eq)]
pub enum Refusal {
    Host,
    Origin,
    Site,
    Token,
    Method,
    ContentType,
}

impl Refusal {
    pub fn status(&self) -> u16 {
        match self {
            Refusal::Method => 405,
            Refusal::ContentType => 415,
            _ => 403,
        }
    }

    pub fn text(&self) -> &'static str {
        match self {
            Refusal::Host => "refused: this server answers only http://127.0.0.1 or http://localhost at its own port",
            Refusal::Origin => "refused: the request came from another page",
            Refusal::Site => "refused: the request came from another site",
            Refusal::Token => "refused: the address's token is missing or wrong; open kt gui again",
            Refusal::Method => "refused: only GET and POST are answered",
            Refusal::ContentType => "refused: a POST must carry application/json",
        }
    }
}

/// The checks every request must pass, in this order:
///
/// 1. exactly one Host header, and it names this server: `127.0.0.1:<port>` or `localhost:<port>` (so a page of
///    another site that has its name pointed at 127.0.0.1, "DNS rebinding", is refused);
/// 2. an Origin header, if the browser sends one, is this server's own origin (so another page open in the browser
///    cannot use the API);
/// 3. a `Sec-Fetch-Site` header, if sent, is `same-origin` or `none` (a typed or launched address);
/// 4. the method is GET or POST; a POST goes to the API and carries `application/json` (a form of another page
///    cannot send that without a preflight, which is refused);
/// 5. the run's token: in the `X-KT-Token` header for the API (`/api/...`), in the query (`?t=`) for the page and
///    its files. It is compared in constant time.
pub fn authorise(req: &Request, port: u16, token: &str) -> Result<(), Refusal> {
    let own_hosts = [format!("127.0.0.1:{port}"), format!("localhost:{port}")];
    match req.header("host") {
        Some(h) if req.count("host") == 1 && own_hosts.iter().any(|o| o.eq_ignore_ascii_case(h)) => {}
        _ => return Err(Refusal::Host),
    }
    if let Some(o) = req.header("origin") {
        if req.count("origin") != 1 || !own_hosts.iter().any(|h| format!("http://{h}").eq_ignore_ascii_case(o)) {
            return Err(Refusal::Origin);
        }
    }
    if let Some(s) = req.header("sec-fetch-site") {
        if s != "same-origin" && s != "none" {
            return Err(Refusal::Site);
        }
    }
    let api = req.path.starts_with("/api/");
    match req.method.as_str() {
        "GET" => {}
        "POST" if api => {
            let ct = req.header("content-type").unwrap_or("");
            if !ct.split(';').next().unwrap_or("").trim().eq_ignore_ascii_case("application/json") {
                return Err(Refusal::ContentType);
            }
        }
        _ => return Err(Refusal::Method),
    }
    let given = if api {
        if req.count("x-kt-token") != 1 {
            return Err(Refusal::Token);
        }
        req.header("x-kt-token")
    } else {
        req.query("t")
    };
    match given {
        Some(t) if same_secret(t, token) => Ok(()),
        _ => Err(Refusal::Token),
    }
}

/// An answer.
pub struct Response {
    pub status: u16,
    pub content_type: &'static str,
    pub body: Vec<u8>,
}

impl Response {
    pub fn json(status: u16, v: &serde_json::Value) -> Response {
        Response { status, content_type: "application/json; charset=utf-8", body: v.to_string().into_bytes() }
    }

    pub fn text(status: u16, t: &str) -> Response {
        Response { status, content_type: "text/plain; charset=utf-8", body: t.as_bytes().to_vec() }
    }

    /// Writes the answer with the headers that keep the page to itself: no caching, no sniffing, no framing, no
    /// referrer, and a content security policy that allows only this server's own files and requests.
    pub fn write_to(&self, w: &mut impl Write) -> std::io::Result<()> {
        let reason = match self.status {
            200 => "OK",
            400 => "Bad Request",
            403 => "Forbidden",
            404 => "Not Found",
            405 => "Method Not Allowed",
            409 => "Conflict",
            415 => "Unsupported Media Type",
            _ => "Error",
        };
        let head = format!(
            "HTTP/1.1 {} {reason}\r\nContent-Type: {}\r\nContent-Length: {}\r\nCache-Control: no-store\r\n\
             X-Content-Type-Options: nosniff\r\nX-Frame-Options: DENY\r\nReferrer-Policy: no-referrer\r\n\
             Cross-Origin-Resource-Policy: same-origin\r\nContent-Security-Policy: {CSP}\r\nConnection: close\r\n\r\n",
            self.status,
            self.content_type,
            self.body.len()
        );
        w.write_all(head.as_bytes())?;
        w.write_all(&self.body)?;
        w.flush()
    }
}

/// The page may load and ask only its own server; nothing from the internet, no inline script, no frames.
pub const CSP: &str = "default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self' data:; \
                       connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'";

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(s: &str) -> Result<Request, String> {
        read_request(&mut std::io::BufReader::new(s.as_bytes()))
    }

    fn req(method: &str, path: &str, headers: &[(&str, &str)]) -> Request {
        let (p, q) = path.split_once('?').unwrap_or((path, ""));
        Request {
            method: method.into(),
            path: p.into(),
            query: q.split('&').filter(|x| !x.is_empty()).map(|x| {
                let (k, v) = x.split_once('=').unwrap_or((x, ""));
                (k.to_string(), v.to_string())
            }).collect(),
            headers: headers.iter().map(|(n, v)| (n.to_string(), v.to_string())).collect(),
            body: Vec::new(),
        }
    }

    #[test]
    fn reads_a_request_with_query_headers_and_body() {
        let r = parse("POST /api/x?tag=a%20b&n=1+2 HTTP/1.1\r\nHost: 127.0.0.1:5\r\nContent-Length: 4\r\nX-KT-Token: abc\r\n\r\nbodyEXTRA")
            .unwrap();
        assert_eq!((r.method.as_str(), r.path.as_str()), ("POST", "/api/x"));
        assert_eq!(r.query("tag"), Some("a b"));
        assert_eq!(r.query("n"), Some("1 2"));
        assert_eq!(r.header("x-kt-token"), Some("abc"));
        assert_eq!(r.body, b"body");
    }

    #[test]
    fn refuses_bad_and_oversized_requests() {
        assert!(parse("GET\r\n\r\n").is_err());
        assert!(parse("GET http://x/ HTTP/1.1\r\n\r\n").is_err());
        assert!(parse("GET / HTTP/1.1\r\nHost: a\r\n").is_err(), "no end of head");
        let big = format!("GET / HTTP/1.1\r\nX: {}\r\n\r\n", "a".repeat(MAX_HEAD));
        assert!(parse(&big).is_err());
        let body = format!("POST /api/x HTTP/1.1\r\nContent-Length: {}\r\n\r\n", MAX_BODY + 1);
        assert!(parse(&body).is_err());
        assert!(parse("POST /api/x HTTP/1.1\r\nTransfer-Encoding: chunked\r\n\r\n").is_err());
    }

    #[test]
    fn percent_decoding() {
        assert_eq!(percent_decode("a%2Fb%zz%4"), "a/b%zz%4");
        assert_eq!(percent_decode("%C3%A9"), "é");
    }

    #[test]
    fn authorises_only_its_own_host_origin_and_token() {
        let t = "0123456789abcdef";
        let ok = |m: &str, p: &str, h: &[(&str, &str)]| authorise(&req(m, p, h), 4000, t);
        let host = ("host", "127.0.0.1:4000");
        let tok = ("x-kt-token", t);
        let json = ("content-type", "application/json");
        assert_eq!(ok("GET", "/?t=0123456789abcdef", &[host]), Ok(()));
        assert_eq!(ok("GET", "/", &[("host", "localhost:4000")]), Err(Refusal::Token));
        assert_eq!(ok("GET", "/?t=0123456789abcdeX", &[host]), Err(Refusal::Token));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok]), Ok(()));
        assert_eq!(ok("GET", "/api/kinds?t=0123456789abcdef", &[host]), Err(Refusal::Token), "the API wants the header");
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, tok]), Err(Refusal::Token));
        assert_eq!(ok("GET", "/api/kinds", &[("host", "evil.example:4000"), tok]), Err(Refusal::Host));
        assert_eq!(ok("GET", "/api/kinds", &[("host", "127.0.0.1:4001"), tok]), Err(Refusal::Host));
        assert_eq!(ok("GET", "/api/kinds", &[tok]), Err(Refusal::Host));
        assert_eq!(ok("GET", "/api/kinds", &[host, host, tok]), Err(Refusal::Host));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("origin", "http://127.0.0.1:4000")]), Ok(()));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("origin", "http://evil.example")]), Err(Refusal::Origin));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("origin", "null")]), Err(Refusal::Origin));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("sec-fetch-site", "cross-site")]), Err(Refusal::Site));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("sec-fetch-site", "same-site")]), Err(Refusal::Site));
        assert_eq!(ok("GET", "/api/kinds", &[host, tok, ("sec-fetch-site", "same-origin")]), Ok(()));
        assert_eq!(ok("POST", "/api/hunt/stop", &[host, tok, json]), Ok(()));
        assert_eq!(ok("POST", "/api/hunt/stop", &[host, tok, ("content-type", "text/plain")]), Err(Refusal::ContentType));
        assert_eq!(ok("POST", "/?t=0123456789abcdef", &[host, json]), Err(Refusal::Method));
        assert_eq!(ok("OPTIONS", "/api/kinds", &[host, tok]), Err(Refusal::Method));
        assert_eq!(ok("PUT", "/api/kinds", &[host, tok, json]), Err(Refusal::Method));
    }

    #[test]
    fn constant_time_comparison() {
        assert!(same_secret("abc", "abc"));
        assert!(!same_secret("abc", "abd"));
        assert!(!same_secret("abc", "abcd"));
    }

    #[test]
    fn answers_carry_the_protective_headers() {
        let mut out = Vec::new();
        Response::text(403, "no").write_to(&mut out).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.starts_with("HTTP/1.1 403 Forbidden\r\n"), "{s}");
        for h in ["Content-Security-Policy: default-src 'none'", "X-Frame-Options: DENY", "Referrer-Policy: no-referrer", "Cache-Control: no-store", "Content-Length: 2"] {
            assert!(s.contains(h), "{h}: {s}");
        }
        assert!(s.ends_with("\r\n\r\nno"));
    }
}
