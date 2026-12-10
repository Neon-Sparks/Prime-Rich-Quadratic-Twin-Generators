//! `kt gui`: the window front end. It serves one page on this computer only and opens it as a window of its own
//! (see docs/superpowers/specs/2026-12-11-window-front-end-design.md). The page and its two files are built into
//! the program; it loads nothing from anywhere else and works offline.
//!
//! The page can do nothing the command line cannot: every action runs `kt` itself as a child process, with the
//! options a user would type (`kt kinds --json`, `kt devices --json`, `kt hunts --json`, `kt estimate --json`,
//! `kt selftest --json`, `kt hunt ... --progress json`). A hunt is started as a separate process that does not
//! depend on this one: closing the window or ending this server does not stop it. Its events go to
//! `<results>/<tag>.events.jsonl` and its lines for people to `<results>/<tag>.gui.log`; the page follows the first
//! and the status file `<tag>.status.json`, and stops a hunt by writing `stop` into `<tag>.control`.
//!
//! # Who may use the server (the threat model)
//!
//! The server is meant for one person: the user who started it, through the page it opened. What it guards
//! against:
//!
//! - **Other computers.** It listens on 127.0.0.1 only, never on another interface, so nothing on the network or a
//!   phone can reach it. A connection whose peer is not the loopback address is dropped.
//! - **Other web pages in the same browser** (cross-site requests, and "DNS rebinding", where a site points its own
//!   name at 127.0.0.1). Every request must name this server in its Host header (`127.0.0.1:<port>` or
//!   `localhost:<port>`); an Origin header, if sent, must be this server's own origin; a `Sec-Fetch-Site` header,
//!   if sent, must be `same-origin` or `none`; the API takes only GET and POST, a POST only as
//!   `application/json`, and every API request must carry the run's token in the `X-KT-Token` header, which a page
//!   of another origin cannot add without a preflight request (refused).
//! - **Other programs and other users of this computer** that connect to the port. Every request, the page's own
//!   files included, must carry the run's token: 128 random bits from the operating system, made at start, compared
//!   in constant time. Without it the answer is 403.
//!
//! What it does not guard against: a program running as the same user, which can read the token from the
//! command line of the browser window or from the file `gui.json` in the front end's settings folder (that file
//! lets a second `kt gui` open the running one). Such a program could equally run `kt` itself.
//!
//! The answers forbid caching, framing and referrers, and carry a content security policy that allows only this
//! server's own files and requests.

mod http;
mod open;
pub(crate) mod plan;
mod rates;

use http::{Request, Response};
use kt_core::lockfile::{lock_state, LockState};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::io::{BufReader, Read, Seek, SeekFrom, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

const INDEX: &str = include_str!("page/index.html");
const CSS: &str = include_str!("page/app.css");
const JS: &str = include_str!("page/app.js");

/// The options of `kt gui`.
pub struct GuiOptions {
    /// The port; 0 picks a free one.
    pub port: u16,
    /// Open the window (false: only print the address).
    pub open: bool,
    /// The results folder for the session (default: Documents\kt-results on Windows, ~/kt-results elsewhere).
    pub results: Option<PathBuf>,
    /// End the server this many minutes after the last request of a page; 0: never.
    pub idle_minutes: f64,
}

/// On Windows, no console window for a program started from here (the window front end may run without one).
pub(crate) fn quiet(c: &mut Command) -> &mut Command {
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        c.creation_flags(CREATE_NO_WINDOW);
    }
    c
}

/// A hunt started apart from this process: on Windows with no console window and in a process group of its own
/// (so the console `kt gui` was started from, and its Ctrl+C, do not reach it); elsewhere in a process group of its
/// own. It reads nothing from standard input.
fn detached(c: &mut Command) -> &mut Command {
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        const CREATE_NEW_PROCESS_GROUP: u32 = 0x0000_0200;
        c.creation_flags(CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        c.process_group(0);
    }
    c.stdin(Stdio::null())
}

/// The front end's settings folder: `KT_GUI_DIR` if set; else `%APPDATA%\kt` on Windows; else
/// `$XDG_CONFIG_HOME/kt`, or `~/.config/kt`.
pub fn gui_dir(env: &dyn Fn(&str) -> Option<String>, windows: bool) -> PathBuf {
    let get = |v: &str| env(v).filter(|s| !s.is_empty());
    if let Some(d) = get("KT_GUI_DIR") {
        return PathBuf::from(d);
    }
    if windows {
        if let Some(a) = get("APPDATA") {
            return PathBuf::from(a).join("kt");
        }
    }
    if let Some(x) = get("XDG_CONFIG_HOME") {
        return PathBuf::from(x).join("kt");
    }
    match get("HOME").or_else(|| get("USERPROFILE")) {
        Some(h) => PathBuf::from(h).join(".config").join("kt"),
        None => PathBuf::from("kt-settings"),
    }
}

/// The default results folder of the window: `Documents\kt-results` in the user's folder on Windows (the user's
/// folder itself when it has no Documents), `~/kt-results` elsewhere, `kt-results` in the working folder when
/// neither is known.
pub fn default_results_dir(env: &dyn Fn(&str) -> Option<String>, windows: bool, is_dir: &dyn Fn(&Path) -> bool) -> PathBuf {
    let get = |v: &str| env(v).filter(|s| !s.is_empty());
    let home = if windows { get("USERPROFILE").or_else(|| get("HOME")) } else { get("HOME") };
    match home {
        Some(h) => {
            let h = PathBuf::from(h);
            let docs = h.join("Documents");
            if windows && is_dir(&docs) {
                docs.join("kt-results")
            } else {
                h.join("kt-results")
            }
        }
        None => PathBuf::from("kt-results"),
    }
}

/// The file a hunt started from the window writes its events to.
pub fn events_file(results: &Path, tag: &str) -> PathBuf {
    results.join(format!("{tag}.events.jsonl"))
}

/// The file a hunt started from the window writes its lines for people to.
pub fn log_file(results: &Path, tag: &str) -> PathBuf {
    results.join(format!("{tag}.gui.log"))
}

/// The largest part of an events file read at once.
const EVENTS_CHUNK: u64 = 4 << 20;

/// The events of a file from byte `from` to its last complete line, and the byte after that line (where the next
/// read starts). A line still being written is left for the next read. A `from` past the end (a file made anew)
/// starts again from the beginning.
pub fn read_events(path: &Path, from: u64) -> (Vec<Value>, u64) {
    let Ok(mut f) = std::fs::File::open(path) else { return (Vec::new(), 0) };
    let len = f.metadata().map(|m| m.len()).unwrap_or(0);
    let from = if from > len { 0 } else { from };
    if f.seek(SeekFrom::Start(from)).is_err() {
        return (Vec::new(), from);
    }
    let mut buf = Vec::new();
    let _ = f.take(EVENTS_CHUNK).read_to_end(&mut buf);
    let Some(end) = buf.iter().rposition(|&b| b == b'\n') else { return (Vec::new(), from) };
    let events = buf[..end]
        .split(|&b| b == b'\n')
        .filter_map(|l| serde_json::from_slice::<Value>(l.strip_suffix(b"\r").unwrap_or(l)).ok())
        .collect();
    (events, from + end as u64 + 1)
}

/// The byte where the last session of an events file starts (its last `started` event), or 0.
pub fn last_session(path: &Path) -> u64 {
    let Ok(bytes) = std::fs::read(path) else { return 0 };
    let mut start = 0;
    let mut pos = 0u64;
    for line in bytes.split_inclusive(|&b| b == b'\n') {
        if line.ends_with(b"\n") {
            if let Ok(v) = serde_json::from_slice::<Value>(line) {
                if v["event"] == "started" {
                    start = pos;
                }
            }
        }
        pos += line.len() as u64;
    }
    start
}

/// The arguments (without the program's path) of the first `started` event of an events file.
pub fn first_command(path: &Path) -> Option<Vec<String>> {
    let text = std::fs::read_to_string(path).ok()?;
    let v: Value = text.lines().filter_map(|l| serde_json::from_str::<Value>(l).ok()).find(|v| v["event"] == "started")?;
    let c = v["command"].as_array()?;
    Some(c.iter().skip(1).filter_map(|s| s.as_str().map(String::from)).collect())
}

/// The last `n` lines of a text file (read from its last 32 KB).
pub fn tail_lines(path: &Path, n: usize) -> Vec<String> {
    let Ok(mut f) = std::fs::File::open(path) else { return Vec::new() };
    let len = f.metadata().map(|m| m.len()).unwrap_or(0);
    let _ = f.seek(SeekFrom::Start(len.saturating_sub(32 << 10)));
    let mut buf = Vec::new();
    let _ = f.read_to_end(&mut buf);
    let text = String::from_utf8_lossy(&buf);
    let lines: Vec<&str> = text.lines().collect();
    lines[lines.len().saturating_sub(n)..].iter().map(|s| s.to_string()).collect()
}

/// A token of 128 random bits from the operating system, as 32 hexadecimal digits.
pub fn new_token() -> Result<String, String> {
    let mut b = [0u8; 16];
    getrandom::fill(&mut b).map_err(|e| format!("no random numbers from the system ({e})"))?;
    Ok(b.iter().map(|x| format!("{x:02x}")).collect())
}

/// Today's date in UTC, `YYYY-MM-DD`.
fn today() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    kt_core::proof::iso_utc(secs)[..10].to_string()
}

/// The answer of an error: `{"error": {"code", "message"}}`.
fn error(status: u16, code: &str, message: impl Into<String>) -> Response {
    Response::json(status, &json!({ "error": { "code": code, "message": message.into() } }))
}

/// Why a hunt's tag cannot be run from here: its lock is held by a running kt on this computer, by kt on another
/// computer, or by a holder that cannot be read. The words are those of the design (X4, X6).
fn lock_refusal(results: &Path, tag: &str) -> Option<Response> {
    let msg = match lock_state(&results.join(format!("{tag}.lock"))) {
        LockState::Live(h) => format!("This hunt is running in another kt (process {}, started {}).", h.pid, h.started_utc),
        LockState::Elsewhere(h) => format!("This hunt is locked by kt on another computer ({}). It is not touched from here.", h.host),
        LockState::Unknown(_) => "This hunt is locked, and the program holding the lock cannot be read.".to_string(),
        _ => return None,
    };
    Some(error(409, "locked", msg))
}

/// A hunt this server started.
struct Hunt {
    child: Child,
    started: Instant,
}

impl Hunt {
    /// (running, exit code).
    fn poll(&mut self) -> (bool, Option<i32>) {
        match self.child.try_wait() {
            Ok(Some(st)) => (false, st.code()),
            Ok(None) => (true, None),
            Err(_) => (false, None),
        }
    }
}

struct Gui {
    port: u16,
    token: String,
    exe: PathBuf,
    dir: PathBuf,
    results: Mutex<PathBuf>,
    hunts: Mutex<HashMap<String, Hunt>>,
    last_request: Mutex<Instant>,
    seen_page: AtomicBool,
}

impl Gui {
    fn results(&self) -> PathBuf {
        self.results.lock().unwrap().clone()
    }

    /// Runs `kt` with `args` and waits: (exit code, standard output, the error message of its last
    /// `kt: error:` line, or its standard error).
    fn kt(&self, args: &[String]) -> Result<(Option<i32>, Vec<u8>, String), String> {
        let o = quiet(Command::new(&self.exe).args(args).stdin(Stdio::null()))
            .output()
            .map_err(|e| format!("could not run {} ({e})", self.exe.display()))?;
        let err = String::from_utf8_lossy(&o.stderr);
        let msg = err.lines().rev().find_map(|l| l.strip_prefix("kt: error: ")).map(String::from).unwrap_or_else(|| err.trim().to_string());
        Ok((o.status.code(), o.stdout, msg))
    }

    /// Runs `kt` and answers with the JSON document it printed (also on exit code 1, as `kt selftest` gives), or
    /// with its error and the error's code.
    fn kt_json(&self, args: &[String]) -> Response {
        match self.kt(args) {
            Ok((_, out, msg)) => match serde_json::from_slice::<Value>(&out) {
                Ok(v) => Response::json(200, &v),
                Err(_) => error(500, kt_core::progress::error_code(&msg), msg),
            },
            Err(e) => error(500, "other", e),
        }
    }

    fn handle(&self, req: &Request) -> Response {
        let body: Value = serde_json::from_slice(&req.body).unwrap_or(Value::Null);
        match (req.method.as_str(), req.path.as_str()) {
            ("GET", "/") | ("GET", "/index.html") => {
                let html = INDEX.replace("{{TOKEN}}", &self.token).replace("{{VERSION}}", env!("CARGO_PKG_VERSION"));
                Response { status: 200, content_type: "text/html; charset=utf-8", body: html.into_bytes() }
            }
            ("GET", "/app.css") => Response { status: 200, content_type: "text/css; charset=utf-8", body: CSS.as_bytes().to_vec() },
            ("GET", "/app.js") => Response { status: 200, content_type: "text/javascript; charset=utf-8", body: JS.as_bytes().to_vec() },
            ("GET", "/api/ping") => Response::json(200, &json!({ "app": "kt-gui", "version": env!("CARGO_PKG_VERSION") })),
            ("GET", "/api/state") => self.state(),
            ("GET", "/api/kinds") => self.kt_json(&["kinds".into(), "--json".into()]),
            ("GET", "/api/devices") => self.kt_json(&["devices".into(), "--json".into()]),
            ("POST", "/api/selftest") => {
                let card = body["card"].as_u64().unwrap_or(0).to_string();
                self.kt_json(&["selftest".into(), "--device".into(), "gpu".into(), "--card".into(), card, "--json".into()])
            }
            ("POST", "/api/estimate") => self.estimate(&body),
            ("POST", "/api/plan") => self.plan(&body),
            ("POST", "/api/hunt/start") => self.start(&body),
            ("POST", "/api/hunt/stop") => self.stop(&body),
            ("POST", "/api/hunt/continue") => self.resume(&body),
            ("GET", "/api/hunt") => self.hunt_view(req),
            ("GET", "/api/hunts") => self.hunts(),
            ("GET", "/api/finds") => self.finds(req.query("tag").unwrap_or("")),
            ("POST", "/api/results") => match body["path"].as_str().map(str::trim).filter(|p| !p.is_empty()) {
                Some(p) => {
                    *self.results.lock().unwrap() = PathBuf::from(p);
                    self.state()
                }
                None => error(400, "bad_request", "Give a folder."),
            },
            ("POST", "/api/open-folder") => self.open_folder(),
            _ => error(404, "not_found", "no such page"),
        }
    }

    fn state(&self) -> Response {
        let mut hunts = self.hunts.lock().unwrap();
        let list: Vec<Value> = hunts
            .iter_mut()
            .map(|(tag, h)| {
                let (running, code) = h.poll();
                json!({ "tag": tag, "pid": h.child.id(), "running": running, "exit_code": code, "seconds": h.started.elapsed().as_secs() })
            })
            .collect();
        Response::json(
            200,
            &json!({ "app": "kt-gui", "version": env!("CARGO_PKG_VERSION"), "results": self.results().display().to_string(), "hunts": list }),
        )
    }

    /// The tag of a running hunt this server started, if any.
    fn busy(&self) -> Option<String> {
        self.hunts.lock().unwrap().iter_mut().find_map(|(t, h)| h.poll().0.then(|| t.clone()))
    }

    /// The estimate panel: `kt estimate --json` with the rate of the rate file (measured at this size, or scaled
    /// from another), or measured now (`measure`: the rate is then kept in the rate file), or given (`rate`).
    fn estimate(&self, v: &Value) -> Response {
        let Ok(kind) = kt_core::kind::any_by_name(v["kind"].as_str().unwrap_or("")) else { return error(400, "bad_request", "Pick a form of prime.") };
        let Some(digits) = v["digits"].as_u64().filter(|&d| d >= 2) else { return error(400, "bad_request", "Give a size in digits.") };
        let mut bad = Vec::new();
        let stop = plan::stop_rules(v, &mut bad);
        if !bad.is_empty() {
            return error(400, "bad_request", bad[0].message.clone());
        }
        let device = v["device"].as_str().unwrap_or("auto");
        let card = v["card"].as_u64().unwrap_or(0);
        // The rate file holds rates of K*2^m -/+ 1 by sign; a kind of a base b is measured each time (three GMP
        // tests on the processor) and not kept there.
        let sign = kind.power2().map(|k| if k.members()[0].is_minus() { "-1" } else { "+1" });
        let mut args: Vec<String> = vec!["estimate".into(), "--kind".into(), kind.name().into(), "--digits".into(), digits.to_string()];
        if v["exact_digits"].as_bool().unwrap_or(true) {
            args.push("--exact-digits".into());
        }
        if let Some(b) = v["k_bits"].as_u64().filter(|&b| b != 40 && sign.is_some()) {
            args.extend(["--k-bits".into(), b.to_string()]);
        }
        match (stop.finds, stop.minutes) {
            (Some(n), _) => args.extend(["--finds".into(), n.to_string()]),
            (None, None) => args.extend(["--finds".into(), "none".into()]),
            _ => {}
        }
        if let Some(m) = stop.minutes {
            args.extend(["--hours".into(), (m / 60.0).to_string()]);
        }
        if let Some(d) = v["depth"].as_str() {
            args.extend(["--depth".into(), d.into()]);
        }
        let measure = v["measure"].as_bool().unwrap_or(false) || sign.is_none();
        let rates_path = self.dir.join("rates.json");
        let (basis, basis_digits, basis_date) = if let Some(r) = v["rate"].as_f64() {
            let dev = if device == "gpu" { "gpu" } else { "cpu" };
            args.extend(["--rate".into(), r.to_string(), "--device".into(), dev.into()]);
            ("given", Value::Null, Value::Null)
        } else if let (true, None) = (measure, sign) {
            args.extend(["--device".into(), "cpu".into()]);
            ("measured", Value::from(digits), Value::from(today()))
        } else if measure {
            args.extend(["--device".into(), device.into()]);
            if device != "cpu" && card > 0 {
                args.extend(["--card".into(), card.to_string()]);
            }
            ("measured", Value::from(digits), Value::from(today()))
        } else {
            // The card's table, as `kt kinds --json` gives it: 5,000 digits up, for K of 40 bits.
            let (lo, hi) = crate::front::card_digits(40);
            let card_takes = (lo..=hi).contains(&digits);
            match rates::pick(&rates::load(&rates_path), device, sign.unwrap_or("-1"), digits, card_takes) {
                Some(b) => {
                    args.extend(["--rate".into(), b.rate.to_string(), "--device".into(), b.device.clone()]);
                    (if b.exact { "measured" } else { "scaled" }, Value::from(b.measured_digits), Value::from(b.date))
                }
                None => return Response::json(200, &json!({ "basis": "none", "estimate": null })),
            }
        };
        args.push("--json".into());
        let (code, out, msg) = match self.kt(&args) {
            Ok(x) => x,
            Err(e) => return error(500, "other", e),
        };
        let est: Value = match serde_json::from_slice(&out) {
            Ok(e) if code == Some(0) => e,
            _ => return error(500, kt_core::progress::error_code(&msg), msg),
        };
        if let (true, Some(sign)) = (measure, sign) {
            if let (Some(dev), Some(r)) = (est["device"].as_str(), est["rate"].as_f64()) {
                let mut all = rates::load(&rates_path);
                rates::put(&mut all, rates::Rate { device: dev.into(), sign: sign.into(), digits, rate: r, date: today() });
                let _ = rates::save(&rates_path, &all);
            }
        }
        Response::json(200, &json!({ "basis": basis, "basis_digits": basis_digits, "basis_date": basis_date, "estimate": est }))
    }

    /// The form checked and its command: `{ok, errors, args, command}`. A name already used is an error (F5).
    fn check_form(&self, v: &Value) -> Result<(plan::HuntForm, Vec<String>), Vec<plan::FieldError>> {
        let f = plan::form_from_json(v)?;
        let results = self.results();
        if results.join(format!("{}.json", f.tag)).exists() {
            return Err(vec![plan::FieldError {
                field: "tag",
                message: "This name is already used. Pick it in Hunts and finds to continue it, or choose another name.".into(),
            }]);
        }
        let args = plan::hunt_args(&f, &results);
        Ok((f, args))
    }

    fn plan(&self, v: &Value) -> Response {
        let errs = |e: &[plan::FieldError]| e.iter().map(|e| json!({ "field": e.field, "message": e.message })).collect::<Vec<_>>();
        match self.check_form(v) {
            Ok((_, args)) => Response::json(200, &json!({ "ok": true, "errors": [], "args": args, "command": plan::display_command(&args) })),
            Err(e) => {
                // The command is shown even when only the name is taken.
                let command = plan::form_from_json(v).ok().map(|f| plan::display_command(&plan::hunt_args(&f, &self.results())));
                Response::json(200, &json!({ "ok": false, "errors": errs(&e), "args": null, "command": command }))
            }
        }
    }

    fn start(&self, v: &Value) -> Response {
        let (f, args) = match self.check_form(v) {
            Ok(x) => x,
            Err(e) => {
                let code = if e.iter().any(|e| e.field == "tag" && e.message.starts_with("This name")) { "name_used" } else { "bad_request" };
                return error(if code == "name_used" { 409 } else { 400 }, code, e[0].message.clone());
            }
        };
        self.launch(&f.tag, args)
    }

    /// Starts a hunt after the checks: no other hunt of this window running, the tag not locked.
    fn launch(&self, tag: &str, args: Vec<String>) -> Response {
        if let Some(t) = self.busy() {
            return error(409, "busy", format!("The hunt {t} is running. Stop it first; one hunt at a time uses the whole PC."));
        }
        let results = self.results();
        if let Some(r) = lock_refusal(&results, tag) {
            return r;
        }
        match self.spawn_hunt(&results, tag, &args) {
            Ok(v) => Response::json(200, &v),
            Err(e) => error(500, kt_core::progress::error_code(&e), e),
        }
    }

    fn spawn_hunt(&self, results: &Path, tag: &str, args: &[String]) -> Result<Value, String> {
        std::fs::create_dir_all(results).map_err(|e| format!("{}: {e}", results.display()))?;
        let ev = events_file(results, tag);
        let offset = std::fs::metadata(&ev).map(|m| m.len()).unwrap_or(0);
        let open = |p: &Path| std::fs::OpenOptions::new().create(true).append(true).open(p).map_err(|e| format!("{}: {e}", p.display()));
        let (out, err) = (open(&ev)?, open(&log_file(results, tag))?);
        let child = detached(Command::new(&self.exe).args(args).args(["--progress", "json"]))
            .stdout(out)
            .stderr(err)
            .spawn()
            .map_err(|e| format!("could not start {} ({e})", self.exe.display()))?;
        let pid = child.id();
        self.hunts.lock().unwrap().insert(tag.to_string(), Hunt { child, started: Instant::now() });
        Ok(json!({ "tag": tag, "pid": pid, "offset": offset, "args": args, "command": plan::display_command(args) }))
    }

    fn tag_of(v: &Value) -> Result<String, Response> {
        let tag = v["tag"].as_str().unwrap_or("");
        plan::check_tag(tag).map_err(|e| error(400, "bad_request", e))?;
        Ok(tag.to_string())
    }

    /// Stop: `stop` written into the hunt's control file (the hunt finishes its batch, saves and ends).
    fn stop(&self, v: &Value) -> Response {
        let tag = match Self::tag_of(v) {
            Ok(t) => t,
            Err(r) => return r,
        };
        let results = self.results();
        let ours = self.hunts.lock().unwrap().get_mut(&tag).map(|h| h.poll().0).unwrap_or(false);
        let live = matches!(lock_state(&results.join(format!("{tag}.lock"))), LockState::Live(_));
        if !ours && !live {
            return error(409, "not_running", "This hunt is not running.");
        }
        match std::fs::write(kt_core::search::control_file(&results, &tag), "stop\n") {
            Ok(()) => Response::json(200, &json!({ "ok": true })),
            Err(e) => error(500, "other", e.to_string()),
        }
    }

    /// Continue: the hunt's own command again (from its events file, or built from its record), with the stop
    /// rules, device and threads of the continue form.
    fn resume(&self, v: &Value) -> Response {
        let tag = match Self::tag_of(v) {
            Ok(t) => t,
            Err(r) => return r,
        };
        let c = match plan::continue_from_json(v) {
            Ok(c) => c,
            Err(e) => return error(400, "bad_request", e[0].message.clone()),
        };
        let results = self.results();
        let rec_path = results.join(format!("{tag}.json"));
        if !rec_path.exists() {
            return error(404, "not_found", "There is no hunt of this name in the results folder.");
        }
        let args = match first_command(&events_file(&results, &tag)) {
            Some(started) => plan::continue_args(&started, &c, &results),
            None => {
                let rec: Value = std::fs::read_to_string(&rec_path).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null);
                match plan::args_from_record(&rec, &c, &results) {
                    Ok(a) => a,
                    Err(e) => return error(409, "not_from_window", e),
                }
            }
        };
        self.launch(&tag, args)
    }

    /// A hunt as the Running screen shows it: its status file, its events from byte `from` (default: the start of
    /// its last session), the process if this server started it, and with `log=1` the last 20 lines for people.
    fn hunt_view(&self, req: &Request) -> Response {
        let tag = req.query("tag").unwrap_or("");
        if let Err(e) = plan::check_tag(tag) {
            return error(400, "bad_request", e);
        }
        let results = self.results();
        let ev = events_file(&results, tag);
        let session = last_session(&ev);
        let from = req.query("from").and_then(|f| f.parse().ok()).unwrap_or(session);
        let (events, next) = read_events(&ev, from);
        let status: Value = std::fs::read_to_string(kt_core::search::status_file(&results, tag))
            .ok()
            .and_then(|t| serde_json::from_str(&t).ok())
            .unwrap_or(Value::Null);
        let process = self.hunts.lock().unwrap().get_mut(tag).map(|h| {
            let (running, code) = h.poll();
            json!({ "pid": h.child.id(), "running": running, "exit_code": code })
        });
        let lock = match lock_state(&results.join(format!("{tag}.lock"))) {
            LockState::Live(h) => json!({ "state": "running", "pid": h.pid, "started": h.started_utc }),
            LockState::Elsewhere(h) => json!({ "state": "elsewhere", "host": h.host }),
            LockState::Unknown(_) => json!({ "state": "unknown" }),
            LockState::Stale(_) => json!({ "state": "stale" }),
            LockState::Free => json!({ "state": "free" }),
        };
        // A hunt that has ended (no lock held, not our running process) leaves its rate for the estimate panel.
        if ["free", "stale"].contains(&lock["state"].as_str().unwrap_or("")) && process.as_ref().is_none_or(|p| p["running"] != true) {
            self.learn_rate(&results, tag);
        }
        let log = if req.query("log") == Some("1") { Value::from(tail_lines(&log_file(&results, tag), 20)) } else { Value::Null };
        Response::json(
            200,
            &json!({ "tag": tag, "status": status, "events": events, "next": next, "session_start": session, "process": process, "lock": lock, "log": log }),
        )
    }

    /// `kt hunts --json` of the results folder, each hunt marked `ours` when this server runs it and `window` when
    /// it has an events file (it was started from a window).
    fn hunts(&self) -> Response {
        let results = self.results();
        let (code, out, msg) = match self.kt(&["hunts".into(), "--results".into(), results.display().to_string(), "--json".into()]) {
            Ok(x) => x,
            Err(e) => return error(500, "other", e),
        };
        let mut v: Value = match serde_json::from_slice(&out) {
            Ok(v) if code == Some(0) => v,
            _ => return error(500, kt_core::progress::error_code(&msg), msg),
        };
        let mut ours = self.hunts.lock().unwrap();
        if let Some(list) = v["hunts"].as_array_mut() {
            for h in list {
                let tag = h["tag"].as_str().unwrap_or("").to_string();
                h["ours"] = Value::from(ours.get_mut(&tag).map(|x| x.poll().0).unwrap_or(false));
                h["window"] = Value::from(events_file(&results, &tag).exists());
                if !["running", "locked", "locked_elsewhere"].contains(&h["state"].as_str().unwrap_or("")) {
                    self.learn_rate(&results, &tag);
                }
            }
        }
        Response::json(200, &v)
    }

    /// The rate of an ended hunt put in the rate file (once per session; see [`rates::learned_rate`]), so the
    /// estimate panel has a measured rate after any hunt on this computer. A record that cannot be read is passed
    /// over.
    fn learn_rate(&self, results: &Path, tag: &str) {
        let Ok(rec) = kt_core::search::read_record(&results.join(format!("{tag}.json"))) else { return };
        let all = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        if let Some((key, rate)) = rates::learned_rate(&rec, all, &today()) {
            let _ = rates::learn(&self.dir.join("rates.json"), &key, rate);
        }
    }

    /// The finds of a hunt's record, each with its members (expression, digits, proof) and its certificate's path.
    fn finds(&self, tag: &str) -> Response {
        if let Err(e) = plan::check_tag(tag) {
            return error(400, "bad_request", e);
        }
        let results = self.results();
        let rec = match kt_core::search::read_record(&results.join(format!("{tag}.json"))) {
            Ok(r) => r,
            Err(e) => return error(404, "not_found", e),
        };
        if let Some(kind) = kt_core::kind::base::base_by_name(rec.kind_name()) {
            // A kind of a base b: k holds b and m holds n of a find.
            let finds: Vec<Value> = rec
                .twins
                .iter()
                .filter_map(|t| {
                    let b: u64 = t.k.parse().ok()?;
                    Some(json!({
                        "kind": kind.name(),
                        "b": b, "n": t.m, "digits": t.digits, "index": t.index, "status": t.status,
                        "text": kind.find_text(b, t.m),
                        "certificate": t.cert,
                        "certificate_path": results.join(&t.cert).display().to_string(),
                        "members": kind.members().iter().map(|mb| json!({
                            "label": mb.label(),
                            "text": mb.text(b, t.m),
                            "digits": kt_core::kind::base::digits_of(&mb.value(b, t.m)),
                            "proof": mb.proof_name(),
                        })).collect::<Vec<_>>(),
                    }))
                })
                .collect();
            return Response::json(200, &json!({ "tag": tag, "kind": kind.name(), "finds": finds }));
        }
        let Ok(kind) = kt_core::kind::by_name(rec.kind_name()) else { return error(500, "other", "unknown kind in the record") };
        let finds: Vec<Value> = rec
            .twins
            .iter()
            .filter_map(|t| {
                let form = kt_core::family::Form { k: t.k.parse().ok()?, m: t.m };
                Some(json!({
                    "kind": kind.name(),
                    "k": t.k, "m": t.m, "digits": t.digits, "index": t.index, "status": t.status,
                    "text": kind.find_text(&form),
                    "certificate": t.cert,
                    "certificate_path": results.join(&t.cert).display().to_string(),
                    "members": kind.members().iter().map(|mb| json!({
                        "label": mb.label(),
                        "text": mb.text(&form),
                        "digits": mb.value(&form).to_string_radix(10).len(),
                        "proof": kt_core::kind::proof_name(*mb),
                    })).collect::<Vec<_>>(),
                }))
            })
            .collect();
        Response::json(200, &json!({ "tag": tag, "kind": kind.name(), "finds": finds }))
    }

    /// Opens the results folder in the system's file manager (only that folder: the page cannot name another).
    fn open_folder(&self) -> Response {
        let dir = self.results();
        if let Err(e) = std::fs::create_dir_all(&dir) {
            return error(500, "other", format!("{}: {e}", dir.display()));
        }
        let program = if cfg!(windows) {
            "explorer"
        } else if cfg!(target_os = "macos") {
            "open"
        } else {
            "xdg-open"
        };
        match quiet(Command::new(program).arg(&dir)).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn() {
            Ok(_) => Response::json(200, &json!({ "ok": true })),
            Err(e) => error(500, "other", format!("could not open the folder ({e})")),
        }
    }

    /// One connection: one request read, checked ([`http::authorise`]) and answered.
    fn serve(&self, mut s: TcpStream) {
        if !s.peer_addr().map(|a| a.ip().is_loopback()).unwrap_or(false) {
            return;
        }
        let _ = s.set_read_timeout(Some(Duration::from_secs(15)));
        let _ = s.set_write_timeout(Some(Duration::from_secs(15)));
        let req = match s.try_clone().map(BufReader::new).map_err(|e| e.to_string()).and_then(|mut r| http::read_request(&mut r)) {
            Ok(r) => r,
            Err(e) => {
                let _ = Response::text(400, &format!("bad request: {e}")).write_to(&mut s);
                return;
            }
        };
        let resp = match http::authorise(&req, self.port, &self.token) {
            Ok(()) => {
                *self.last_request.lock().unwrap() = Instant::now();
                self.seen_page.store(true, Ordering::SeqCst);
                self.handle(&req)
            }
            Err(r) => Response::text(r.status(), r.text()),
        };
        let _ = resp.write_to(&mut s);
    }
}

/// The address of a running `kt gui` of this settings folder, if one answers with the token it wrote.
fn running_gui(dir: &Path) -> Option<String> {
    let v: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("gui.json")).ok()?).ok()?;
    let (port, token) = (v["port"].as_u64()? as u16, v["token"].as_str()?);
    let addr = std::net::SocketAddr::from(([127, 0, 0, 1], port));
    let mut s = TcpStream::connect_timeout(&addr, Duration::from_secs(1)).ok()?;
    let _ = s.set_read_timeout(Some(Duration::from_secs(3)));
    write!(s, "GET /api/ping HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nX-KT-Token: {token}\r\nConnection: close\r\n\r\n").ok()?;
    let mut answer = String::new();
    let _ = s.read_to_string(&mut answer);
    (answer.starts_with("HTTP/1.1 200") && answer.contains("\"kt-gui\"")).then(|| format!("http://127.0.0.1:{port}/?t={token}"))
}

/// Writes `gui.json` (the port and token of this server), readable by its user only where the system allows it.
fn write_state(dir: &Path, port: u16, token: &str) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = dir.join("gui.json");
    let mut o = std::fs::OpenOptions::new();
    o.create(true).write(true).truncate(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        o.mode(0o600);
    }
    let mut f = o.open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let v = json!({ "v": 1, "port": port, "token": token, "pid": std::process::id() });
    f.write_all(v.to_string().as_bytes()).map_err(|e| format!("{}: {e}", path.display()))
}

/// A line on standard output; nothing happens when it is gone (a window started with no console, a closed pipe).
fn say(line: &str) {
    let mut out = std::io::stdout();
    let _ = writeln!(out, "{line}");
    let _ = out.flush();
}

/// `kt gui`: serves the page on 127.0.0.1 and opens it; a second `kt gui` of the same settings folder opens the
/// running one instead. Ends `idle_minutes` after the last request of a page (counted from the start when it opened
/// the window itself, else from the first request); hunts it started go on.
pub fn run(o: GuiOptions) -> Result<(), String> {
    let env = |v: &str| std::env::var(v).ok();
    let dir = gui_dir(&env, cfg!(windows));
    if let Some(url) = running_gui(&dir) {
        say(&format!("kt gui is already running: {url}"));
        if o.open {
            open::open(&url)?;
        }
        return Ok(());
    }
    let listener = TcpListener::bind(("127.0.0.1", o.port)).map_err(|e| format!("cannot listen on 127.0.0.1:{} ({e})", o.port))?;
    let port = listener.local_addr().map_err(|e| e.to_string())?.port();
    let token = new_token()?;
    let url = format!("http://127.0.0.1:{port}/?t={token}");
    write_state(&dir, port, &token)?;
    let results = o.results.unwrap_or_else(|| default_results_dir(&env, cfg!(windows), &|p| p.is_dir()));
    let gui = Arc::new(Gui {
        port,
        token: token.clone(),
        exe: std::env::current_exe().map_err(|e| e.to_string())?,
        dir: dir.clone(),
        results: Mutex::new(results.clone()),
        hunts: Mutex::new(HashMap::new()),
        last_request: Mutex::new(Instant::now()),
        seen_page: AtomicBool::new(o.open),
    });
    say(&format!("kt gui: {url}"));
    say(&format!("results folder: {}", results.display()));
    if o.open {
        match open::open(&url) {
            Ok(how) => say(&format!("opened {how}")),
            Err(e) => say(&format!("{e}; open the address above in a browser on this computer")),
        }
    } else {
        say("Open the address above in a browser on this computer. Nothing outside this computer can reach it.");
    }
    if o.idle_minutes > 0.0 {
        let g = gui.clone();
        let idle = Duration::from_secs_f64(o.idle_minutes * 60.0);
        std::thread::spawn(move || loop {
            std::thread::sleep(Duration::from_millis(500));
            if g.seen_page.load(Ordering::SeqCst) && g.last_request.lock().unwrap().elapsed() > idle {
                // Only this server's own file is removed; a newer server may have written another.
                let path = g.dir.join("gui.json");
                let mine = std::fs::read_to_string(&path).map(|t| t.contains(&g.token)).unwrap_or(false);
                if mine {
                    let _ = std::fs::remove_file(&path);
                }
                // Standard output may be gone (a closed console or pipe): a failed write must not stop the exit.
                let _ = writeln!(std::io::stdout(), "kt gui: no page asked for a while; ending (hunts started from the window go on)");
                std::process::exit(0);
            }
        });
    }
    for s in listener.incoming().flatten() {
        let g = gui.clone();
        std::thread::spawn(move || g.serve(s));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_gui_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn settings_and_results_folders() {
        let env = |pairs: &'static [(&'static str, &'static str)]| move |v: &str| pairs.iter().find(|(k, _)| *k == v).map(|(_, x)| x.to_string());
        assert_eq!(gui_dir(&env(&[("KT_GUI_DIR", "D"), ("APPDATA", "A")]), true), PathBuf::from("D"));
        assert_eq!(gui_dir(&env(&[("APPDATA", "A"), ("HOME", "H")]), true), PathBuf::from("A").join("kt"));
        assert_eq!(gui_dir(&env(&[("APPDATA", "A"), ("HOME", "H")]), false), PathBuf::from("H").join(".config").join("kt"));
        assert_eq!(gui_dir(&env(&[("XDG_CONFIG_HOME", "X"), ("HOME", "H")]), false), PathBuf::from("X").join("kt"));
        let yes = |_: &Path| true;
        let no = |_: &Path| false;
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, &yes), PathBuf::from("U").join("Documents").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, &no), PathBuf::from("U").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[("HOME", "H")]), false, &yes), PathBuf::from("H").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[]), false, &yes), PathBuf::from("kt-results"));
    }

    #[test]
    fn events_are_read_by_whole_lines_from_an_offset() {
        let d = temp("events");
        let p = d.join("t.events.jsonl");
        assert_eq!(read_events(&p, 0), (Vec::new(), 0));
        std::fs::write(&p, "{\"event\":\"started\",\"command\":[\"kt\",\"hunt\",\"record\"]}\n{\"event\":\"progress\",\"n\":1}\n{\"event\":\"prog").unwrap();
        let (ev, next) = read_events(&p, 0);
        assert_eq!(ev.len(), 2);
        assert_eq!(ev[1]["n"], 1);
        let first_two = std::fs::read(&p).unwrap().iter().filter(|&&b| b == b'\n').count();
        assert_eq!(first_two, 2);
        // The half-written line comes with the next read, once it is whole.
        let mut f = std::fs::OpenOptions::new().append(true).open(&p).unwrap();
        f.write_all(b"ress\",\"n\":2}\n{\"event\":\"started\",\"command\":[\"kt\",\"again\"]}\n").unwrap();
        let (ev, next2) = read_events(&p, next);
        assert_eq!(ev.len(), 2);
        assert_eq!(ev[0]["n"], 2);
        assert_eq!(read_events(&p, next2), (Vec::new(), next2));
        // A file made anew is read from its start.
        assert_eq!(read_events(&p, next2 + 100).0.len(), 4);
        // The last session starts at the second `started` event; the first command is the first one's.
        let len = std::fs::metadata(&p).unwrap().len();
        let last = last_session(&p);
        assert!(last > 0 && last < len);
        assert_eq!(read_events(&p, last).0[0]["command"][1], "again");
        assert_eq!(first_command(&p), Some(vec!["hunt".to_string(), "record".to_string()]));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn tail_of_a_log() {
        let d = temp("tail");
        let p = d.join("x.log");
        std::fs::write(&p, (1..=30).map(|i| format!("line {i}\n")).collect::<String>()).unwrap();
        let t = tail_lines(&p, 20);
        assert_eq!((t.len(), t[0].as_str(), t[19].as_str()), (20, "line 11", "line 30"));
        assert!(tail_lines(&d.join("none"), 20).is_empty());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn tokens_are_random_and_long() {
        let (a, b) = (new_token().unwrap(), new_token().unwrap());
        assert_eq!(a.len(), 32);
        assert!(a.chars().all(|c| c.is_ascii_hexdigit()));
        assert_ne!(a, b);
    }

    #[test]
    fn the_page_loads_nothing_from_elsewhere() {
        for (name, text) in [("index.html", INDEX), ("app.css", CSS), ("app.js", JS)] {
            for bad in ["http://", "https://", "//cdn", "@import", "<script>", " style=\"", "eval(", "innerHTML"] {
                assert!(!text.contains(bad), "{name} contains {bad}");
            }
        }
        assert!(INDEX.contains("app.js?t={{TOKEN}}") && INDEX.contains("app.css?t={{TOKEN}}"));
        assert!(INDEX.contains("lang=\"en-GB\""));
    }
}
