//! `kt gui --no-open`, run from the built program and driven over HTTP as the page drives it: the token, the Host,
//! Origin and Sec-Fetch-Site checks, the address bound to 127.0.0.1 only, the API's answers against the commands
//! they wrap (`kt kinds --json`, `kt devices --json`, `kt estimate --json`), a hunt started, followed, stopped,
//! continued and listed through the API, a locked hunt shown as locked, a second `kt gui` opening the first, and the
//! server ending when no page has asked for a while. Every hunt runs on the processor: the card is ruled out by the
//! hook KT_GPU_OPENCL_LIBRARY, which the server's child processes inherit.

use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

const NO_LIBRARY: &str = "kt-no-such-opencl-library";

fn temp(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("gui_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn kt(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kt")).args(args).env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY).output().unwrap()
}

/// A `kt gui --no-open` of its own settings and results folders.
struct Gui {
    child: Child,
    port: u16,
    token: String,
    results: PathBuf,
    settings: PathBuf,
    /// Tags of hunts started, stopped through their control file when the test ends early.
    started: Vec<String>,
}

impl Gui {
    fn start(name: &str, extra: &[&str]) -> Gui {
        let base = temp(name);
        let (results, settings) = (base.join("results"), base.join("settings"));
        let mut child = Command::new(env!("CARGO_BIN_EXE_kt"))
            .args(["gui", "--no-open", "--results", results.to_str().unwrap()])
            .args(extra)
            .env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY)
            .env("KT_GUI_DIR", &settings)
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let mut first = String::new();
        BufReader::new(child.stdout.take().unwrap()).read_line(&mut first).unwrap();
        let url = first.trim().strip_prefix("kt gui: ").unwrap_or_else(|| panic!("first line: {first}")).to_string();
        let rest = url.strip_prefix("http://127.0.0.1:").unwrap_or_else(|| panic!("not on 127.0.0.1: {url}"));
        let (port, token) = rest.split_once("/?t=").unwrap();
        Gui { child, port: port.parse().unwrap(), token: token.to_string(), results, settings, started: Vec::new() }
    }

    fn host(&self) -> String {
        format!("127.0.0.1:{}", self.port)
    }

    /// A request with the given headers: (status, body).
    fn raw(&self, method: &str, path: &str, headers: &[(&str, &str)], body: &str) -> (u16, String) {
        let mut s = TcpStream::connect(("127.0.0.1", self.port)).unwrap();
        s.set_read_timeout(Some(Duration::from_secs(300))).unwrap();
        let mut req = format!("{method} {path} HTTP/1.1\r\n");
        for (n, v) in headers {
            req.push_str(&format!("{n}: {v}\r\n"));
        }
        req.push_str(&format!("Content-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len()));
        s.write_all(req.as_bytes()).unwrap();
        let mut out = String::new();
        s.read_to_string(&mut out).unwrap();
        let status = out[9..12].parse().unwrap();
        let body = out.split_once("\r\n\r\n").map(|(_, b)| b.to_string()).unwrap_or_default();
        (status, body)
    }

    /// An API request as the page makes it: own Host and Origin, the token header, JSON.
    fn api(&self, method: &str, path: &str, body: Option<Value>) -> (u16, Value) {
        let host = self.host();
        let origin = format!("http://{host}");
        let mut h = vec![("Host", host.as_str()), ("Origin", origin.as_str()), ("X-KT-Token", self.token.as_str()), ("Sec-Fetch-Site", "same-origin")];
        if body.is_some() {
            h.push(("Content-Type", "application/json"));
        }
        let (st, b) = self.raw(method, path, &h, &body.map(|b| b.to_string()).unwrap_or_default());
        (st, serde_json::from_str(&b).unwrap_or_else(|e| panic!("{method} {path}: {st} not JSON ({e}): {b}")))
    }

    fn get(&self, path: &str) -> Value {
        let (st, v) = self.api("GET", path, None);
        assert_eq!(st, 200, "{path}: {v}");
        v
    }

    fn post(&self, path: &str, body: Value) -> (u16, Value) {
        self.api("POST", path, Some(body))
    }

    /// Follows a hunt's events from byte `from` of its events file (the `offset` of its start) until `stop` says
    /// enough (panics after `secs`).
    fn follow(&self, tag: &str, from: u64, secs: u64, stop: &dyn Fn(&[Value]) -> bool) -> Vec<Value> {
        let end = Instant::now() + Duration::from_secs(secs);
        let mut seen = Vec::new();
        let mut from = from;
        loop {
            let v = self.get(&format!("/api/hunt?tag={tag}&from={from}"));
            seen.extend(v["events"].as_array().unwrap().iter().cloned());
            from = v["next"].as_u64().unwrap();
            if stop(&seen) {
                return seen;
            }
            let names: Vec<&str> = seen.iter().filter_map(|e| e["event"].as_str()).collect();
            assert!(Instant::now() < end, "{tag}: not there in {secs} s: {names:?} {v}");
            std::thread::sleep(Duration::from_millis(300));
        }
    }

    /// Waits until the hunt's process, started by this server, has ended; its exit code.
    fn wait_ended(&self, tag: &str, secs: u64) -> Option<i64> {
        let end = Instant::now() + Duration::from_secs(secs);
        loop {
            let v = self.get(&format!("/api/hunt?tag={tag}"));
            if v["process"]["running"] == false {
                return v["process"]["exit_code"].as_i64();
            }
            assert!(Instant::now() < end, "{tag} still running after {secs} s");
            std::thread::sleep(Duration::from_millis(300));
        }
    }
}

impl Drop for Gui {
    fn drop(&mut self) {
        for t in &self.started {
            let _ = std::fs::write(self.results.join(format!("{t}.control")), "stop\n");
        }
        let _ = self.child.kill();
        let _ = self.child.wait();
        // Give a hunt left running the time to read its control file and end.
        let end = Instant::now() + Duration::from_secs(60);
        while self.started.iter().any(|t| self.results.join(format!("{t}.lock")).exists()) && Instant::now() < end {
            std::thread::sleep(Duration::from_millis(200));
        }
    }
}

fn has(ev: &[Value], name: &str) -> bool {
    ev.iter().any(|e| e["event"] == name)
}

fn form(tag: &str) -> Value {
    json!({ "kind": "riesel", "digits": 300, "device": "cpu", "card": 0, "stop_minutes": null, "stop_finds": null,
            "tag": tag, "seed": 7, "k_bits": 40, "exact_digits": true, "threads": null })
}

/// The page and the API answer only with the token, only to their own Host and Origin, and only on 127.0.0.1.
#[test]
fn refuses_without_token_other_hosts_and_origins() {
    let g = Gui::start("refuse", &[]);
    let host = g.host();
    let tok = g.token.clone();
    // The page and its files: only with the token in the address.
    let (st, page) = g.raw("GET", &format!("/?t={tok}"), &[("Host", &host)], "");
    assert_eq!(st, 200, "{page}");
    assert!(page.contains(&format!("app.js?t={tok}")) && !page.contains("http://") && !page.contains("https://"), "{page}");
    assert_eq!(g.raw("GET", "/", &[("Host", &host)], "").0, 403);
    assert_eq!(g.raw("GET", "/?t=0000", &[("Host", &host)], "").0, 403);
    assert_eq!(g.raw("GET", &format!("/app.js?t={tok}"), &[("Host", &host)], "").0, 200);
    assert_eq!(g.raw("GET", "/app.js", &[("Host", &host)], "").0, 403);
    // The API: only with the token header.
    assert_eq!(g.raw("GET", "/api/kinds", &[("Host", &host)], "").0, 403);
    assert_eq!(g.raw("GET", &format!("/api/kinds?t={tok}"), &[("Host", &host)], "").0, 403);
    assert_eq!(g.raw("GET", "/api/ping", &[("Host", &host), ("X-KT-Token", &tok)], "").0, 200);
    assert_eq!(g.raw("GET", "/api/ping", &[("Host", &host), ("X-KT-Token", "wrong")], "").0, 403);
    // Another Host (DNS rebinding), another Origin, another site: refused even with the token.
    let other_port = format!("127.0.0.1:{}", g.port.wrapping_add(1));
    for bad_host in ["evil.example", &other_port] {
        let bad = format!("{bad_host}:{}", g.port);
        let h = if bad_host.contains(':') { bad_host.to_string() } else { bad };
        assert_eq!(g.raw("GET", "/api/ping", &[("Host", &h), ("X-KT-Token", &tok)], "").0, 403, "{h}");
    }
    assert_eq!(g.raw("GET", "/api/ping", &[("X-KT-Token", &tok)], "").0, 403, "no Host");
    assert_eq!(g.raw("GET", "/api/ping", &[("Host", &host), ("X-KT-Token", &tok), ("Origin", "http://evil.example")], "").0, 403);
    assert_eq!(g.raw("GET", "/api/ping", &[("Host", &host), ("X-KT-Token", &tok), ("Sec-Fetch-Site", "cross-site")], "").0, 403);
    assert_eq!(g.raw("GET", "/api/ping", &[("Host", &format!("localhost:{}", g.port)), ("X-KT-Token", &tok)], "").0, 200);
    // A POST must be JSON (a form of another page cannot send that), and no other method is answered.
    let stop = r#"{"tag":"x"}"#;
    assert_eq!(g.raw("POST", "/api/hunt/stop", &[("Host", &host), ("X-KT-Token", &tok), ("Content-Type", "text/plain")], stop).0, 415);
    assert_eq!(g.raw("OPTIONS", "/api/ping", &[("Host", &host), ("X-KT-Token", &tok)], "").0, 405);
    // Bound to 127.0.0.1 only: not on IPv6's loopback, nor on this computer's network address.
    assert!(TcpStream::connect_timeout(&format!("[::1]:{}", g.port).parse().unwrap(), Duration::from_secs(1)).is_err());
    if let Ok(u) = std::net::UdpSocket::bind("0.0.0.0:0") {
        if u.connect("192.0.2.1:9").is_ok() {
            if let Ok(a) = u.local_addr() {
                if !a.ip().is_loopback() && !a.ip().is_unspecified() {
                    let there = std::net::SocketAddr::new(a.ip(), g.port);
                    assert!(TcpStream::connect_timeout(&there, Duration::from_secs(1)).is_err(), "reachable at {there}");
                    println!("not reachable at {there}");
                }
            }
        }
    }
}

/// The kinds and devices are those of the commands; the estimate equals `kt estimate` with the same rate; without
/// a measured rate the panel says so; a measured rate is kept and scaled to another size.
#[test]
fn kinds_devices_and_estimate_through_the_api() {
    let g = Gui::start("estimate", &[]);
    let kinds: Value = serde_json::from_slice(&kt(&["kinds", "--json"]).stdout).unwrap();
    assert_eq!(g.get("/api/kinds"), kinds);
    let devices: Value = serde_json::from_slice(&kt(&["devices", "--json"]).stdout).unwrap();
    assert_eq!(g.get("/api/devices"), devices);
    let (st, s) = g.post("/api/selftest", json!({ "card": 0 }));
    assert_eq!((st, s["passed"].as_bool(), s["error"]["code"].as_str()), (200, Some(false), Some("no_card")), "{s}");
    // The same estimate as the command at a given rate and depth.
    let ask = json!({ "kind": "riesel", "digits": 300, "device": "cpu", "stop_minutes": 120, "stop_finds": null, "rate": 50.0, "depth": "1e5" });
    let (st, v) = g.post("/api/estimate", ask);
    assert_eq!(st, 200, "{v}");
    let o = kt(&["estimate", "--kind", "riesel", "--digits", "300", "--exact-digits", "--hours", "2", "--depth", "1e5", "--rate", "50", "--device", "cpu", "--json"]);
    let want: Value = serde_json::from_slice(&o.stdout).unwrap();
    for key in ["tests_per_find", "seconds_per_find", "chance", "depth", "rate", "m", "candidates"] {
        assert_eq!(v["estimate"][key], want[key], "{key}");
    }
    // No rate measured yet: said so, nothing run.
    let ask = json!({ "kind": "riesel", "digits": 300, "device": "cpu" });
    let (_, v) = g.post("/api/estimate", ask.clone());
    assert_eq!((v["basis"].as_str(), v["estimate"].is_null()), (Some("none"), true), "{v}");
    // Measured now: kept in the rate file, then used as measured at this size and scaled at another.
    let mut m = ask.clone();
    m["measure"] = json!(true);
    let (st, v) = g.post("/api/estimate", m);
    assert_eq!((st, v["basis"].as_str()), (200, Some("measured")), "{v}");
    let rate = v["estimate"]["rate"].as_f64().unwrap();
    assert!(rate > 0.0 && v["estimate"]["seconds_per_find"].as_f64().unwrap() > 0.0, "{v}");
    let file: Value = serde_json::from_str(&std::fs::read_to_string(g.settings.join("rates.json")).unwrap()).unwrap();
    assert_eq!(file["rates"][0]["rate"].as_f64(), Some(rate));
    assert_eq!((file["rates"][0]["device"].as_str(), file["rates"][0]["sign"].as_str()), (Some("cpu"), Some("-1")));
    let (_, v) = g.post("/api/estimate", ask);
    assert_eq!((v["basis"].as_str(), v["estimate"]["rate"].as_f64()), (Some("measured"), Some(rate)), "{v}");
    let (_, v) = g.post("/api/estimate", json!({ "kind": "twin", "digits": 600, "device": "auto" }));
    assert_eq!((v["basis"].as_str(), v["basis_digits"].as_u64()), (Some("scaled"), Some(300)), "{v}");
    assert!(v["estimate"]["rate"].as_f64().unwrap() < rate, "{v}");
    // A kind whose first number is K*2^m+1 has no measured rate yet.
    let (_, v) = g.post("/api/estimate", json!({ "kind": "proth", "digits": 300, "device": "auto" }));
    assert_eq!(v["basis"], "none", "{v}");
}

/// A Riesel hunt of 300 digits started through the API runs as its own process: its progress and a find with its
/// certificate come; a second start is refused while it runs; Stop ends it through the control file; Continue goes
/// on from its record; the hunts list shows each state; the find's members are given.
#[test]
fn hunt_start_progress_find_stop_continue() {
    let mut g = Gui::start("hunt", &[]);
    // The plan of the form: the command the window will run, and a wrong name refused.
    let (st, p) = g.post("/api/plan", form("r300"));
    assert_eq!((st, p["ok"].as_bool()), (200, Some(true)), "{p}");
    assert_eq!(
        p["command"].as_str().unwrap(),
        format!("kt hunt record --kind riesel --digits 300 --exact-digits --seed 7 --device cpu --finds none --tag r300 --results {}", g.results.display())
    );
    let mut bad = form("bad name");
    bad["digits"] = json!(1);
    let (_, p) = g.post("/api/plan", bad.clone());
    assert_eq!(p["ok"], false);
    assert_eq!(p["errors"].as_array().unwrap().len(), 2, "{p}");
    assert_eq!(g.post("/api/hunt/start", bad).0, 400);
    // Start: a process of its own.
    let (st, s) = g.post("/api/hunt/start", form("r300"));
    assert_eq!(st, 200, "{s}");
    g.started.push("r300".into());
    let pid = s["pid"].as_u64().unwrap();
    assert_eq!(s["offset"], 0);
    let ev = g.follow("r300", 0, 180, &|ev| has(ev, "find") && has(ev, "progress"));
    assert_eq!(ev[0]["event"], "started");
    assert_eq!(ev[0]["pid"].as_u64(), Some(pid));
    let find = ev.iter().find(|e| e["event"] == "find").unwrap();
    assert_eq!(find["kind"], "riesel");
    assert_eq!(find["rechecked"], true);
    assert!(Path::new(find["certificate_path"].as_str().unwrap()).is_file(), "{find}");
    let st = g.get("/api/state");
    assert_eq!((st["hunts"][0]["tag"].as_str(), st["hunts"][0]["running"].as_bool()), (Some("r300"), Some(true)), "{st}");
    let view = g.get("/api/hunt?tag=r300&log=1");
    assert_eq!(view["status"]["state"], "running", "{view}");
    assert!(view["log"].as_array().is_some_and(|l| !l.is_empty()), "{view}");
    // One hunt at a time; and the same name is taken.
    let (st, e) = g.post("/api/hunt/start", form("r300b"));
    assert_eq!((st, e["error"]["code"].as_str()), (409, Some("busy")), "{e}");
    let (st, e) = g.post("/api/hunt/start", form("r300"));
    assert_eq!((st, e["error"]["code"].as_str()), (409, Some("name_used")), "{e}");
    let list = g.get("/api/hunts");
    let h = &list["hunts"][0];
    assert_eq!((h["tag"].as_str(), h["state"].as_str(), h["ours"].as_bool()), (Some("r300"), Some("running"), Some(true)), "{list}");
    // Stop through the API.
    let (st, v) = g.post("/api/hunt/stop", json!({ "tag": "r300" }));
    assert_eq!(st, 200, "{v}");
    let ev = g.follow("r300", 0, 120, &|ev| has(ev, "stopped"));
    let stopped = ev.iter().find(|e| e["event"] == "stopped").unwrap();
    assert_eq!((stopped["code"].as_str(), stopped["by"].as_str()), (Some("interrupted"), Some("control file")), "{stopped}");
    assert_eq!(g.wait_ended("r300", 60), Some(0));
    let finds = stopped["finds"].as_u64().unwrap();
    assert!(finds >= 1);
    let list = g.get("/api/hunts");
    assert_eq!((list["hunts"][0]["state"].as_str(), list["hunts"][0]["reason"].as_str()), (Some("stopped"), Some("interrupted")), "{list}");
    assert_eq!(g.post("/api/hunt/stop", json!({ "tag": "r300" })).0, 409, "not running");
    // Continue with a target of one more find: it goes on from the record and finishes.
    let (st, c) = g.post("/api/hunt/continue", json!({ "tag": "r300", "device": "cpu", "stop_finds": finds + 1 }));
    assert_eq!(st, 200, "{c}");
    assert!(c["command"].as_str().unwrap().contains(&format!("--finds {}", finds + 1)), "{c}");
    let offset = c["offset"].as_u64().unwrap();
    assert!(offset > 0);
    let ev = g.follow("r300", offset, 180, &|ev| has(ev, "stopped"));
    assert_eq!(ev[0]["event"], "started");
    assert_eq!(ev[0]["resume"], true, "{}", ev[0]);
    assert_eq!(ev.last().unwrap()["code"], "target_reached");
    assert_eq!(g.wait_ended("r300", 60), Some(0));
    let list = g.get("/api/hunts");
    assert_eq!((list["hunts"][0]["state"].as_str(), list["hunts"][0]["finds"].as_u64()), (Some("finished"), Some(finds + 1)), "{list}");
    // The finds of the record, each member with its digits and proof.
    let f = g.get("/api/finds?tag=r300");
    let all = f["finds"].as_array().unwrap();
    assert_eq!(all.len() as u64, finds + 1);
    let m = &all[0]["members"][0];
    assert!(m["text"].as_str().unwrap().ends_with("-1") && m["digits"].as_u64().unwrap() >= 299, "{m}");
    assert!(m["proof"].as_str().unwrap().contains("Riesel"), "{m}");
    assert!(Path::new(all[0]["certificate_path"].as_str().unwrap()).is_file());
}

/// A hunt locked by kt on another computer is listed as such and cannot be continued or started from the window.
/// A hunt made from the command line is continued from its record.
#[test]
fn locked_record_shown_as_locked() {
    let g = Gui::start("locked", &[]);
    let r = g.results.to_str().unwrap();
    for tag in ["x", "y"] {
        let o = kt(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--exact-digits", "--depth", "1e5", "--max-tests", "4", "--tag", tag, "--results", r, "--device", "cpu"]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }
    let lock = json!({ "program": "kt", "host": "another-computer", "pid": 4242, "started_utc": "2026-12-10T10:42:00Z", "started_unix": 1.0 });
    std::fs::write(g.results.join("x.lock"), lock.to_string()).unwrap();
    let list = g.get("/api/hunts");
    let x = list["hunts"].as_array().unwrap().iter().find(|h| h["tag"] == "x").unwrap().clone();
    assert_eq!((x["state"].as_str(), x["host"].as_str()), (Some("locked_elsewhere"), Some("another-computer")), "{x}");
    let (st, e) = g.post("/api/hunt/continue", json!({ "tag": "x", "device": "cpu" }));
    assert_eq!((st, e["error"]["code"].as_str()), (409, Some("locked")), "{e}");
    assert!(e["error"]["message"].as_str().unwrap().contains("another-computer"), "{e}");
    assert_eq!(std::fs::read_to_string(g.results.join("x.lock")).unwrap(), lock.to_string(), "the lock is not touched");
    // y, made from the command line (no events file), is continued from its record.
    let (st, c) = g.post("/api/hunt/continue", json!({ "tag": "y", "device": "cpu", "stop_finds": 1 }));
    assert_eq!(st, 200, "{c}");
    let ev = g.follow("y", c["offset"].as_u64().unwrap(), 180, &|ev| has(ev, "stopped") || has(ev, "error"));
    assert_eq!(ev.last().unwrap()["code"], "target_reached", "{:?}", ev.last());
    assert_eq!(ev[0]["resume"], true);
    assert_eq!(g.wait_ended("y", 60), Some(0));
}

/// A second `kt gui` of the same settings folder opens the first instead of starting another server; a server
/// with no page asking ends after its idle time.
#[test]
fn second_start_and_idle_end() {
    let mut g = Gui::start("second", &["--idle-minutes", "0.05"]);
    g.get("/api/ping");
    let o = Command::new(env!("CARGO_BIN_EXE_kt"))
        .args(["gui", "--no-open"])
        .env("KT_GUI_DIR", &g.settings)
        .output()
        .unwrap();
    let out = String::from_utf8_lossy(&o.stdout);
    assert!(o.status.success(), "{out}");
    assert!(out.contains("already running") && out.contains(&format!("http://127.0.0.1:{}/?t={}", g.port, g.token)), "{out}");
    // No request for 3 s: the server ends by itself and removes its file.
    let end = Instant::now() + Duration::from_secs(30);
    loop {
        if g.child.try_wait().unwrap().is_some() {
            break;
        }
        assert!(Instant::now() < end, "the server did not end");
        std::thread::sleep(Duration::from_millis(200));
    }
    assert!(!g.settings.join("gui.json").exists());
}
