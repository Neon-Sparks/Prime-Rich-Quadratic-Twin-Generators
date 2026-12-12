//! `kt gui`: the window front end. It serves one page on this computer only and opens it as a window of its own
//! (see docs/superpowers/specs/2026-12-11-window-front-end-design.md). The page and its two files are built into
//! the program; it loads nothing from anywhere else and works offline.
//!
//! The page can do nothing the command line cannot: every action runs `kt` itself as a child process, with the
//! options a user would type (`kt kinds --json`, `kt devices --json`, `kt hunts --json`, `kt estimate --json`,
//! `kt selftest --json`, `kt prove`, `kt recheck --json`, `kt hunt ... --progress json`; the separate checker
//! `recheck_cert.py` through Python when it is present). Files are read only from the results folder: a hunt's
//! name must pass the tag rule, and a certificate is read only from the folder `certs` in it ([`finds::cert_file`]).
//! A hunt is started as a separate process that does not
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

pub(crate) mod finds;
mod http;
mod open;
pub(crate) mod plan;
mod rates;
mod settings;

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
    /// End the server this many minutes after the last request of a page; 0: never. None: the window's setting
    /// (10 minutes until it is changed).
    pub idle_minutes: Option<f64>,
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
/// own. It reads nothing from standard input. With `low`, it runs at low priority: the priority class "below
/// normal" on Windows, a nice value of 10 elsewhere. Other programs then get the processor first; when nothing else
/// wants it, the hunt runs as fast as before.
fn detached(c: &mut Command, low: bool) -> &mut Command {
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        const CREATE_NEW_PROCESS_GROUP: u32 = 0x0000_0200;
        const BELOW_NORMAL_PRIORITY_CLASS: u32 = 0x0000_4000;
        let priority = if low { BELOW_NORMAL_PRIORITY_CLASS } else { 0 };
        c.creation_flags(CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP | priority);
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        c.process_group(0);
        if low {
            extern "C" {
                fn nice(inc: std::os::raw::c_int) -> std::os::raw::c_int;
            }
            // SAFETY: nice(2) only changes this new process's own priority; it allocates nothing and takes no lock,
            // so it may run between fork and exec. Its result is not needed: a refused change leaves the priority.
            unsafe {
                c.pre_exec(|| {
                    nice(10);
                    Ok(())
                });
            }
        }
    }
    #[cfg(not(any(windows, unix)))]
    let _ = low;
    c.stdin(Stdio::null())
}

/// The user's Documents folder as Windows knows it (`SHGetKnownFolderPath` with `FOLDERID_Documents`), which
/// differs from `%USERPROFILE%\Documents` when Documents has been moved, for example into OneDrive. None when the
/// call fails, and on other systems.
#[cfg(windows)]
pub fn known_documents() -> Option<PathBuf> {
    use std::ffi::{c_void, OsString};
    use std::os::windows::ffi::OsStringExt;
    #[repr(C)]
    struct Guid {
        data1: u32,
        data2: u16,
        data3: u16,
        data4: [u8; 8],
    }
    // FOLDERID_Documents, {FDD39AD0-238F-46AF-ADB4-6C85480369C7}.
    const FOLDERID_DOCUMENTS: Guid =
        Guid { data1: 0xFDD3_9AD0, data2: 0x238F, data3: 0x46AF, data4: [0xAD, 0xB4, 0x6C, 0x85, 0x48, 0x03, 0x69, 0xC7] };
    #[link(name = "shell32")]
    extern "system" {
        fn SHGetKnownFolderPath(rfid: *const Guid, flags: u32, token: *mut c_void, path: *mut *mut u16) -> i32;
    }
    #[link(name = "ole32")]
    extern "system" {
        fn CoTaskMemFree(pv: *mut c_void);
    }
    let mut p: *mut u16 = std::ptr::null_mut();
    // SAFETY: the GUID and the out pointer are valid for the call; a null token means the current user. The
    // string the call returns is NUL-terminated and is read before it is freed; it must be freed (also on failure,
    // when it is null, which CoTaskMemFree takes).
    let path = unsafe {
        let hr = SHGetKnownFolderPath(&FOLDERID_DOCUMENTS, 0, std::ptr::null_mut(), &mut p);
        let out = if hr >= 0 && !p.is_null() {
            let mut len = 0;
            while *p.add(len) != 0 {
                len += 1;
            }
            Some(PathBuf::from(OsString::from_wide(std::slice::from_raw_parts(p, len))))
        } else {
            None
        };
        CoTaskMemFree(p as *mut c_void);
        out
    };
    path.filter(|p| p.is_absolute())
}

#[cfg(not(windows))]
pub fn known_documents() -> Option<PathBuf> {
    None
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

/// The default results folder of the window: on Windows `kt-results` in the Documents folder Windows names
/// (`documents`, from [`known_documents`]; the installer uses the same folder), else in `%USERPROFILE%\Documents`,
/// else in the user's folder itself; `~/kt-results` elsewhere; `kt-results` in the working folder when no folder
/// is known.
pub fn default_results_dir(
    env: &dyn Fn(&str) -> Option<String>,
    windows: bool,
    documents: Option<&Path>,
    is_dir: &dyn Fn(&Path) -> bool,
) -> PathBuf {
    if let Some(d) = documents.filter(|d| windows && is_dir(d)) {
        return d.join("kt-results");
    }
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

/// The arguments (without the program's path) of the last `started` event of an events file: the command of the
/// hunt's last session.
pub fn last_command(path: &Path) -> Option<Vec<String>> {
    let text = std::fs::read_to_string(path).ok()?;
    let v: Value = text.lines().filter_map(|l| serde_json::from_str::<Value>(l).ok()).rfind(|v| v["event"] == "started")?;
    let c = v["command"].as_array()?;
    Some(c.iter().skip(1).filter_map(|s| s.as_str().map(String::from)).collect())
}

/// Whether a start, continue or resume asks for low priority (`low_priority`; off when not given).
fn low_priority(v: &Value) -> bool {
    v["low_priority"].as_bool().unwrap_or(false)
}

/// The key of a find in `checks.json`: its hunt and its certificate.
fn check_key(f: &Value) -> String {
    format!("{}/{}", f["tag"].as_str().unwrap_or(""), f["certificate"].as_str().unwrap_or(""))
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

/// What the estimate panel runs: the arguments of `kt estimate`, where its rate comes from (`given`, `measured` or
/// `scaled`, with the size and day of the measurement), and the rate key and size a measured rate is kept under.
#[derive(Debug, PartialEq)]
pub(crate) struct EstimatePlan {
    pub args: Vec<String>,
    pub basis: &'static str,
    pub basis_digits: Value,
    pub basis_date: Value,
    pub keep: Option<(String, u64)>,
}

/// The estimate panel's command for the form `v`: the kind and its size options as the hunt would have them
/// ([`plan::size_args`]), the stop rules as `--finds` and `--hours`, and the rate: given (`rate`), measured now
/// (`measure`), or the rate file's for this kind's first number ([`rates::rate_key`]) on the device asked for. A
/// hunt sized by a range of b, k or p is only measured: it has no size in digits to keep a rate under or to scale
/// one to. The kinds of a base b and the sparse kinds are estimated on the card when it is asked for, and under
/// Automatic on the device `kt hunt record --device auto` would take (`kt estimate --device auto` measures both); the
/// others on the processor. `Ok(None)`: no rate yet ("not measured on this PC yet").
pub(crate) fn estimate_plan(v: &Value, rates: &[rates::Rate], today: &str) -> Result<Option<EstimatePlan>, String> {
    let kind = kt_core::kind::any_by_name(v["kind"].as_str().unwrap_or("")).map_err(|_| "Pick a form of prime.".to_string())?;
    let digits = v["digits"].as_u64().filter(|&d| d >= 2).ok_or("Give a size in digits.")?;
    let mut bad = Vec::new();
    let stop = plan::stop_rules(v, &mut bad);
    let size = plan::size_from_json(v, kind, digits, &mut bad);
    if let Some(e) = bad.first() {
        return Err(e.message.clone());
    }
    let power2 = kind.power2().is_some();
    // From 0.8.0 the sparse kinds too are estimated on the card when it is asked for (their tests on its general
    // engine).
    let asked = v["device"].as_str().unwrap_or("auto");
    let base_card = (kind.base().is_some() || kind.sparse().is_some()) && kind.devices().contains(&"gpu") && asked != "cpu";
    // 0.8.0: Automatic is measured on both devices for these kinds too, as `kt hunt` decides it.
    let device = if power2 { asked } else if base_card && asked == "gpu" { "gpu" } else if base_card { "auto" } else { "cpu" };
    let card = v["card"].as_u64().unwrap_or(0);
    let key = rates::rate_key(kind);
    let exact = v["exact_digits"].as_bool().unwrap_or(true);
    let mut args: Vec<String> = vec!["estimate".into(), "--kind".into(), kind.name().into()];
    args.extend(plan::size_args(kind, digits, exact, &size));
    if let Some(b) = v["k_bits"].as_u64().filter(|&b| b != 40 && power2) {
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
    // The spiral kinds are not estimated (`kt estimate` says why and names the window): no rate is needed.
    if kind.spiral().is_some() {
        args.push("--json".into());
        return Ok(Some(EstimatePlan { args, basis: "not_estimated", basis_digits: Value::Null, basis_date: Value::Null, keep: None }));
    }
    // A hunt sized by a range has no size in digits to keep its rate under or to scale one to.
    let by_range = args.iter().any(|a| a.ends_with("-lo"));
    let measure = v["measure"].as_bool().unwrap_or(false);
    let plan = if let Some(r) = v["rate"].as_f64() {
        let dev = if device == "gpu" { "gpu" } else { "cpu" };
        args.extend(["--rate".into(), r.to_string(), "--device".into(), dev.into()]);
        EstimatePlan { args, basis: "given", basis_digits: Value::Null, basis_date: Value::Null, keep: None }
    } else if measure {
        args.extend(["--device".into(), device.into()]);
        if (power2 || base_card) && device != "cpu" && card > 0 {
            args.extend(["--card".into(), card.to_string()]);
        }
        let keep = (!by_range).then_some((key, digits));
        let basis_digits = if by_range { Value::Null } else { Value::from(digits) };
        EstimatePlan { args, basis: "measured", basis_digits, basis_date: Value::from(today), keep }
    } else if by_range {
        return Ok(None);
    } else {
        // The card's table, as `kt kinds --json` gives it: 5,000 digits up, for K of 40 bits.
        let (lo, hi) = crate::front::card_digits(40);
        let (_, most) = crate::front::general_card_bits();
        let card_takes = (power2 && (lo..=hi).contains(&digits)) || (kind.sparse().is_some() && (20..=most).contains(&digits));
        // The newer kinds under Automatic: the device a hunt would take, by its own rule.
        let picked = if !power2 && device == "auto" {
            rates::pick_decided(rates, &key, digits, card_takes, stop.minutes.map(|m| m * 60.0))
        } else {
            rates::pick(rates, device, &key, digits, card_takes)
        };
        let Some(b) = picked else { return Ok(None) };
        args.extend(["--rate".into(), b.rate.to_string(), "--device".into(), b.device.clone()]);
        let basis = if b.exact { "measured" } else { "scaled" };
        EstimatePlan { args, basis, basis_digits: Value::from(b.measured_digits), basis_date: Value::from(b.date), keep: None }
    };
    let mut plan = plan;
    plan.args.push("--json".into());
    Ok(Some(plan))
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
    /// The results folder of the program's own choice (Documents\kt-results, ~/kt-results).
    default_results: PathBuf,
    hunts: Mutex<HashMap<String, Hunt>>,
    last_request: Mutex<Instant>,
    seen_page: AtomicBool,
    /// Minutes after the last request before the server ends (0: never): `--idle-minutes`, else the setting.
    idle_minutes: Mutex<f64>,
    idle_from_option: bool,
    results_from_option: bool,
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
            ("POST", "/api/hunt/resume") => self.resume_paused(&body),
            ("GET", "/api/hunt") => self.hunt_view(req),
            ("GET", "/api/hunts") => self.hunts(),
            ("GET", "/api/finds") => self.finds(req.query("tag").unwrap_or("")),
            ("GET", "/api/finds/all") => {
                let results = self.results();
                let checks = self.checks();
                let mut all = finds::all_finds(&results);
                for f in &mut all {
                    f["checked"] = checks[check_key(f)].clone();
                }
                Response::json(200, &json!({ "results": results.display().to_string(), "finds": all }))
            }
            ("GET", "/api/cert") => self.cert(req),
            ("GET", "/api/find/report") => match self.find_of(req.query("tag").unwrap_or(""), req.query("n").unwrap_or("")) {
                Ok(f) => Response::json(200, &json!({ "text": finds::report_text(&f) })),
                Err(e) => error(e.0, e.1, e.2),
            },
            ("POST", "/api/find/check") => self.check_find(&body),
            ("POST", "/api/tools/prove") => self.prove(&body),
            ("GET", "/api/settings") => self.settings_view(),
            ("POST", "/api/settings") => self.save_settings(&body),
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
        let idle = *self.idle_minutes.lock().unwrap();
        Response::json(
            200,
            &json!({ "app": "kt-gui", "version": env!("CARGO_PKG_VERSION"), "results": self.results().display().to_string(), "hunts": list,
                     "idle_minutes": idle, "idle_from_option": self.idle_from_option }),
        )
    }

    /// The tag of a running hunt this server started, if any.
    fn busy(&self) -> Option<String> {
        self.hunts.lock().unwrap().iter_mut().find_map(|(t, h)| h.poll().0.then(|| t.clone()))
    }

    /// The estimate panel: `kt estimate --json` with the rate of the rate file (measured at this size, or scaled
    /// from another), or measured now (`measure`: the rate is then kept in the rate file), or given (`rate`); see
    /// [`estimate_plan`].
    fn estimate(&self, v: &Value) -> Response {
        let rates_path = self.dir.join("rates.json");
        let plan = match estimate_plan(v, &rates::load(&rates_path), &today()) {
            Ok(Some(p)) => p,
            Ok(None) => return Response::json(200, &json!({ "basis": "none", "estimate": null })),
            Err(e) => return error(400, "bad_request", e),
        };
        let (code, out, msg) = match self.kt(&plan.args) {
            Ok(x) => x,
            Err(e) => return error(500, "other", e),
        };
        let est: Value = match serde_json::from_slice(&out) {
            Ok(e) if code == Some(0) => e,
            _ => return error(500, kt_core::progress::error_code(&msg), msg),
        };
        // A card's rate estimated from part of a test is shown as such and not kept as a measured rate.
        let part = est["rate_source"] == crate::front::PART_OF_A_TEST;
        if let (false, Some((key, digits)), Some(dev), Some(r)) = (part, plan.keep, est["device"].as_str(), est["rate"].as_f64()) {
            let mut all = rates::load(&rates_path);
            rates::put(&mut all, rates::Rate { device: dev.into(), sign: key, digits, rate: r, date: today() });
            let _ = rates::save(&rates_path, &all);
        }
        let basis = if part { "part" } else { plan.basis };
        Response::json(200, &json!({ "basis": basis, "basis_digits": plan.basis_digits, "basis_date": plan.basis_date, "estimate": est }))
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
        self.launch(&f.tag, args, low_priority(v))
    }

    /// Starts a hunt after the checks: no other hunt of this window running, the tag not locked.
    fn launch(&self, tag: &str, args: Vec<String>, low: bool) -> Response {
        if let Some(t) = self.busy() {
            return error(409, "busy", format!("The hunt {t} is running. Stop it first; one hunt at a time uses the whole PC."));
        }
        let results = self.results();
        if let Some(r) = lock_refusal(&results, tag) {
            return r;
        }
        match self.spawn_hunt(&results, tag, &args, low) {
            Ok(v) => Response::json(200, &v),
            Err(e) => error(500, kt_core::progress::error_code(&e), e),
        }
    }

    fn spawn_hunt(&self, results: &Path, tag: &str, args: &[String], low: bool) -> Result<Value, String> {
        std::fs::create_dir_all(results).map_err(|e| format!("{}: {e}", results.display()))?;
        let ev = events_file(results, tag);
        let offset = std::fs::metadata(&ev).map(|m| m.len()).unwrap_or(0);
        let open = |p: &Path| std::fs::OpenOptions::new().create(true).append(true).open(p).map_err(|e| format!("{}: {e}", p.display()));
        let (out, err) = (open(&ev)?, open(&log_file(results, tag))?);
        let child = detached(Command::new(&self.exe).args(args).args(["--progress", "json"]), low)
            .stdout(out)
            .stderr(err)
            .spawn()
            .map_err(|e| format!("could not start {} ({e})", self.exe.display()))?;
        let pid = child.id();
        self.hunts.lock().unwrap().insert(tag.to_string(), Hunt { child, started: Instant::now() });
        Ok(json!({ "tag": tag, "pid": pid, "offset": offset, "args": args, "command": plan::display_command(args), "low_priority": low }))
    }

    /// Resume after Pause: the hunt's last session run again with the same command (its device, threads and stop
    /// rules), from its last saved point. Only for a hunt started from a window (it has an events file).
    fn resume_paused(&self, v: &Value) -> Response {
        let tag = match Self::tag_of(v) {
            Ok(t) => t,
            Err(r) => return r,
        };
        let results = self.results();
        if !results.join(format!("{tag}.json")).exists() {
            return error(404, "not_found", "There is no hunt of this name in the results folder.");
        }
        match last_command(&events_file(&results, &tag)) {
            Some(started) => self.launch(&tag, plan::resume_args(&started, &results), low_priority(v)),
            None => error(409, "not_from_window", "This hunt was not started from this window. Use Continue in Hunts and finds."),
        }
    }

    /// A find of a hunt by its position `n` in the hunt's record.
    fn find_of(&self, tag: &str, n: &str) -> Result<Value, finds::Refused> {
        plan::check_tag(tag).map_err(|e| (400, "bad_request", e))?;
        let n: usize = n.parse().map_err(|_| (400, "bad_request", "Give the number of the find.".to_string()))?;
        let (_, list) = finds::finds_of(&self.results(), tag)?;
        list.into_iter().nth(n).ok_or((404, "not_found", "This hunt has no find of that number.".to_string()))
    }

    /// A find's certificate as text: only a file in the folder certs of the results folder.
    fn cert(&self, req: &Request) -> Response {
        let tag = req.query("tag").unwrap_or("");
        let got = self.find_of(tag, req.query("n").unwrap_or("")).and_then(|f| {
            let rel = f["certificate"].as_str().unwrap_or("").to_string();
            let path = finds::cert_file(&self.results(), &rel)?;
            Ok((rel, finds::cert_text(&path)?))
        });
        match got {
            Ok((rel, text)) => Response::json(200, &json!({ "tag": tag, "certificate": rel, "text": text })),
            Err(e) => error(e.0, e.1, e.2),
        }
    }

    /// `--threads` with the settings' number of threads, when one is set (else the program takes all).
    fn threads_args(&self) -> Vec<String> {
        settings::load(&self.dir).and_then(|s| s.threads).map(|t| vec!["--threads".to_string(), t.to_string()]).unwrap_or_default()
    }

    /// The re-checks the window has made, by find (`<tag>/<certificate>`), from `checks.json`.
    fn checks(&self) -> Value {
        std::fs::read_to_string(self.dir.join("checks.json")).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_else(|| json!({}))
    }

    /// "Check again": the certificate checked again by the program (`kt recheck --json`, its own GMP code), and by
    /// the separate checker `recheck_cert.py` when Python 3 is found (with gmpy2 it uses GMP, else Python's own
    /// integers, slower for large numbers; the call has no time limit). Both results are kept in
    /// `checks.json` for the list of finds.
    fn check_find(&self, v: &Value) -> Response {
        let tag = v["tag"].as_str().unwrap_or("");
        let n = v["n"].as_u64().map(|n| n.to_string()).unwrap_or_default();
        let found = self.find_of(tag, &n).and_then(|f| {
            let path = finds::cert_file(&self.results(), f["certificate"].as_str().unwrap_or(""))?;
            Ok((f, path))
        });
        let (f, path) = match found {
            Ok(x) => x,
            Err(e) => return error(e.0, e.1, e.2),
        };
        let mut args = vec!["recheck".to_string(), path.display().to_string(), "--json".to_string()];
        args.extend(self.threads_args());
        let t = Instant::now();
        let own = match self.kt(&args) {
            Ok((_, out, msg)) => match serde_json::from_slice::<Value>(&out) {
                Ok(mut r) => {
                    r["seconds"] = json!(t.elapsed().as_secs_f64());
                    r
                }
                Err(_) => json!({ "ok": false, "reason": msg }),
            },
            Err(e) => json!({ "ok": false, "reason": e }),
        };
        let separate = finds::separate_check(&self.exe, &path);
        let mut all = self.checks();
        all[check_key(&f)] = json!({
            "date": today(),
            "kt": own["ok"] == true,
            "separate": match separate["state"].as_str() { Some("ok") => json!(true), Some("fail") => json!(false), _ => Value::Null },
        });
        let _ = std::fs::create_dir_all(&self.dir).and_then(|_| std::fs::write(self.dir.join("checks.json"), all.to_string()));
        Response::json(200, &json!({ "kt": own, "separate": separate }))
    }

    /// Tools: `kt prove` of one number or group, for every kind (K and m; b and n; roof's k and m; p of gm-norm and
    /// em-norm; a, b, L and j of the spiral kinds), its certificate written to
    /// the folder certs of the results folder when every member is prime.
    fn prove(&self, v: &Value) -> Response {
        let name = v["kind"].as_str().unwrap_or("");
        let Ok(kind) = kt_core::kind::any_by_name(name) else { return error(400, "bad_request", "Pick a form of prime.") };
        let whole = |key: &str, max: u64| v[key].as_u64().filter(|&x| x <= max);
        let mut args = vec!["prove".to_string(), "--kind".to_string(), kind.name().to_string()];
        if let Some(zk) = kind.spiral() {
            let int = |key: &str| v[key].as_i64().filter(|x| x.unsigned_abs() < 1 << 31);
            let (Some(a), Some(b)) = (int("a"), int("zb")) else {
                return error(400, "bad_request", "Give a and b as whole numbers, below 2,147,483,648 in size.");
            };
            let Some(l) = whole("l", 1 << 24).filter(|&l| zk.l_ok(l as u32)) else {
                return error(400, "bad_request", if zk.gaussian() { "Give L as a power of 2 up to 16,777,216." } else { "Give L as a power of 2 or 3 times a power of 2." });
            };
            args.extend(["--a".into(), a.to_string(), "--b".into(), b.to_string(), "--l".into(), l.to_string()]);
            if zk.has_j() {
                let Some(j) = whole("j", 64).filter(|&j| j >= 1) else { return error(400, "bad_request", "Give j as a whole number from 1 to 64.") };
                args.extend(["--j".into(), j.to_string()]);
            }
        } else if let Some(sk) = kind.sparse() {
            if sk.per_prime() {
                let Some(p) = whole("p", (1 << 31) - 1).filter(|&p| p >= 3) else {
                    return error(400, "bad_request", "Give p as a prime number from 3 to 2,147,483,647.");
                };
                args.extend(["--p".into(), p.to_string()]);
            } else {
                let k = v["k"].as_str().map(str::trim).unwrap_or("");
                let Some(k) = k.parse::<u64>().ok().filter(|&k| k >= 3 && k.is_multiple_of(3)) else {
                    return error(400, "bad_request", "Give k as a whole number, a multiple of 3, 3 or more, in digits only.");
                };
                let Some(m) = whole("m", 1 << 30).filter(|&m| m >= 2) else { return error(400, "bad_request", "Give m as a whole number, 2 or more.") };
                args.extend(["--k".into(), k.to_string(), "--m".into(), m.to_string()]);
            }
        } else if kind.power2().is_some() {
            let k = v["k"].as_str().map(str::trim).unwrap_or("");
            if k.is_empty() || k.len() > 10_000 || !k.bytes().all(|b| b.is_ascii_digit()) || k.bytes().all(|b| b == b'0') {
                return error(400, "bad_request", "Give K as a whole number, 1 or more, in digits only.");
            }
            let Some(m) = whole("m", u32::MAX as u64) else { return error(400, "bad_request", "Give m as a whole number.") };
            args.extend(["--k".into(), k.to_string(), "--m".into(), m.to_string()]);
        } else {
            let Some(b) = whole("b", u32::MAX as u64).filter(|&b| b >= 2) else {
                return error(400, "bad_request", "Give b as a whole number from 2 to 4,294,967,295.");
            };
            let Some(n) = whole("n", 64) else { return error(400, "bad_request", "Give n as a whole number.") };
            args.extend(["--b".into(), b.to_string(), "--n".into(), n.to_string()]);
            args.extend(self.threads_args());
        }
        let results = self.results();
        args.extend(["--results".into(), results.display().to_string()]);
        match self.kt(&args) {
            Ok((code, out, msg)) => {
                let lines: Vec<String> = String::from_utf8_lossy(&out).lines().map(String::from).collect();
                // `kt prove` exits with 0 (proven), 1 (not a prime) or 3 (a probable prime not proved) with a
                // verdict, and with 2 on a mistake or an error (see its help).
                if !matches!(code, Some(0 | 1 | 3)) {
                    return error(400, kt_core::progress::error_code(&msg), msg);
                }
                let proved = lines.iter().any(|l| l.starts_with("certificate: ") || (l.starts_with("verdict: ") && l.contains("certificate ")));
                let not_proved = lines.iter().any(|l| l.starts_with("not proved: "));
                Response::json(200, &json!({ "proved": proved, "not_proved": not_proved, "lines": lines, "command": plan::display_command(&args) }))
            }
            Err(e) => error(500, "other", e),
        }
    }

    fn settings_view(&self) -> Response {
        let saved = settings::load(&self.dir);
        let s = saved.clone().unwrap_or_default();
        let idle = *self.idle_minutes.lock().unwrap();
        Response::json(
            200,
            &json!({
                "settings": s.to_json(), "first_run": saved.is_none(), "folder": self.dir.display().to_string(),
                "default_results": self.default_results.display().to_string(), "results_now": self.results().display().to_string(),
                "results_from_option": self.results_from_option,
                "idle_minutes_now": idle, "idle_from_option": self.idle_from_option,
            }),
        )
    }

    /// Saves the settings. The idle time applies at once (unless `--idle-minutes` was given); a changed default
    /// results folder becomes this window's folder too, when no hunt of this window runs and `--results` was not
    /// given.
    fn save_settings(&self, v: &Value) -> Response {
        let s = match settings::Settings::from_json(v) {
            Ok(s) => s,
            Err(e) => {
                return Response::json(400, &json!({ "error": { "code": "bad_request", "message": e[0].message, "field": e[0].field } }))
            }
        };
        let before = settings::load(&self.dir).unwrap_or_default();
        if let Err(e) = settings::save(&self.dir, &s) {
            return error(500, "other", e);
        }
        if !self.idle_from_option {
            *self.idle_minutes.lock().unwrap() = s.idle_minutes;
        }
        if s.results != before.results && !self.results_from_option && self.busy().is_none() {
            *self.results.lock().unwrap() = s.results.clone().map(PathBuf::from).unwrap_or_else(|| self.default_results.clone());
        }
        self.settings_view()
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
        self.launch(&tag, args, low_priority(v))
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

    /// The finds of a hunt's record, each with its members (expression, digits, proof), its certificate's path, its
    /// date and whether the window has checked it again.
    fn finds(&self, tag: &str) -> Response {
        if let Err(e) = plan::check_tag(tag) {
            return error(400, "bad_request", e);
        }
        match finds::finds_of(&self.results(), tag) {
            Ok((kind, mut list)) => {
                let checks = self.checks();
                for f in &mut list {
                    f["checked"] = checks[check_key(f)].clone();
                }
                Response::json(200, &json!({ "tag": tag, "kind": kind, "finds": list }))
            }
            Err(e) => error(e.0, e.1, e.2),
        }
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
    if let Some(m) = o.idle_minutes.filter(|m| !(0.0..=settings::MAX_IDLE).contains(m)) {
        return Err(format!("--idle-minutes {m}: give 0 (never) to {} minutes", settings::MAX_IDLE));
    }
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
    let saved = settings::load(&dir).unwrap_or_default();
    let default_results = default_results_dir(&env, cfg!(windows), known_documents().as_deref(), &|p| p.is_dir());
    let results = o.results.clone().or_else(|| saved.results.clone().map(PathBuf::from)).unwrap_or_else(|| default_results.clone());
    let gui = Arc::new(Gui {
        port,
        token: token.clone(),
        exe: std::env::current_exe().map_err(|e| e.to_string())?,
        dir: dir.clone(),
        results: Mutex::new(results.clone()),
        default_results,
        hunts: Mutex::new(HashMap::new()),
        last_request: Mutex::new(Instant::now()),
        seen_page: AtomicBool::new(o.open),
        idle_minutes: Mutex::new(o.idle_minutes.unwrap_or(saved.idle_minutes)),
        idle_from_option: o.idle_minutes.is_some(),
        results_from_option: o.results.is_some(),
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
    {
        // The idle time is read on every round: Settings may change it while the server runs (0: never end).
        let g = gui.clone();
        std::thread::spawn(move || loop {
            std::thread::sleep(Duration::from_millis(500));
            let minutes = *g.idle_minutes.lock().unwrap();
            if minutes <= 0.0 {
                continue;
            }
            let idle = Duration::from_secs_f64(minutes * 60.0);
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
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, None, &yes), PathBuf::from("U").join("Documents").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, None, &no), PathBuf::from("U").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[("HOME", "H")]), false, None, &yes), PathBuf::from("H").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[]), false, None, &yes), PathBuf::from("kt-results"));
        // Documents moved (into OneDrive, say): the folder Windows names wins over %USERPROFILE%\Documents.
        let moved = PathBuf::from("D").join("OneDrive").join("Documents");
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, Some(&moved), &yes), moved.join("kt-results"));
        // Named but not there: the fallback as before. Only Windows asks.
        assert_eq!(default_results_dir(&env(&[("USERPROFILE", "U")]), true, Some(&moved), &|p| p != moved), PathBuf::from("U").join("Documents").join("kt-results"));
        assert_eq!(default_results_dir(&env(&[("HOME", "H")]), false, Some(&moved), &yes), PathBuf::from("H").join("kt-results"));
    }

    /// The real call: Windows names a Documents folder that exists.
    #[cfg(windows)]
    #[test]
    fn windows_names_the_documents_folder() {
        let d = known_documents().expect("SHGetKnownFolderPath(FOLDERID_Documents)");
        assert!(d.is_absolute() && d.is_dir(), "{}", d.display());
        println!("Documents: {}", d.display());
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

    /// 0.4.0: the estimate panel of the kinds of a base b and the sparse kinds uses the rate file like the kinds of
    /// K*2^m: no rate yet gives "not measured"; a rate of the kind's first number is used (scaled from another size),
    /// on the processor; measuring keeps the rate under the kind's key; a hunt sized by a range is measured each time
    /// and nothing is kept. --exact-digits (for the kinds of K*2^m; the sparse kinds refuse it) is not given; each
    /// command parses.
    #[test]
    fn the_estimate_panel_of_every_family() {
        let ask = |kind: &str| json!({ "kind": kind, "digits": 1000, "device": "auto", "card": 0, "stop_minutes": null, "stop_finds": 1,
                                       "exact_digits": true, "k_bits": 40, "measure": false });
        let parses = |a: &[String]| {
            let mut argv = vec!["kt".to_string()];
            argv.extend(a.iter().cloned());
            assert!(<crate::Cli as clap::Parser>::try_parse_from(argv).is_ok(), "{a:?}");
        };
        for kind in ["gfermat", "cyclo", "roof", "gm-norm", "em-norm"] {
            assert_eq!(estimate_plan(&ask(kind), &[], "2026-12-11"), Ok(None), "{kind}: no rate yet");
            let key = rates::rate_key(kt_core::kind::any_by_name(kind).unwrap());
            let r = rates::Rate { device: "cpu".into(), sign: key.clone(), digits: 2000, rate: 4.0, date: "2026-12-10".into() };
            let p = estimate_plan(&ask(kind), &[r], "2026-12-11").unwrap().unwrap();
            assert_eq!((p.basis, p.basis_digits.as_u64(), p.keep.clone()), ("scaled", Some(2000), None), "{kind}");
            let at = p.args.iter().position(|a| a == "--device").unwrap();
            assert_eq!(p.args[at + 1], "cpu", "{kind}");
            assert!(p.args.contains(&"--rate".to_string()) && p.args.ends_with(&["--json".to_string()]), "{kind}");
            assert!(!p.args.contains(&"--exact-digits".to_string()), "{kind}: {:?}", p.args);
            parses(&p.args);
            let mut m = ask(kind);
            m["measure"] = json!(true);
            let p = estimate_plan(&m, &[], "2026-12-11").unwrap().unwrap();
            assert_eq!((p.basis, p.keep), ("measured", Some((key, 1000))), "{kind}");
            assert!(!p.args.contains(&"--rate".to_string()));
            // 0.8.0: Automatic is measured on both devices, as a hunt decides it.
            let at = p.args.iter().position(|a| a == "--device").unwrap();
            assert_eq!(p.args[at + 1], "auto", "{kind}");
            parses(&p.args);
        }
        // A range of p: not measured until asked, then measured with nothing kept (no size in digits to keep it
        // under); the panel's own rates of K*2^m keep their keys.
        let mut v = ask("gm-norm");
        v["p_lo"] = json!(3001);
        v["p_hi"] = json!(3500);
        let r = rates::Rate { device: "cpu".into(), sign: "2^p+/-2^((p+1)/2)+1".into(), digits: 1000, rate: 9.0, date: "2026-12-10".into() };
        assert_eq!(estimate_plan(&v, &[r], "2026-12-11"), Ok(None), "a range is not scaled from a rate at some digits");
        v["measure"] = json!(true);
        let p = estimate_plan(&v, &[], "2026-12-11").unwrap().unwrap();
        assert_eq!((p.basis, p.keep, p.basis_digits), ("measured", None, Value::Null));
        assert!(p.args.windows(2).any(|w| w == ["--p-lo", "3001"]), "{:?}", p.args);
        parses(&p.args);
        let r = rates::Rate { device: "cpu".into(), sign: "+1".into(), digits: 1000, rate: 9.0, date: "2026-12-10".into() };
        let p = estimate_plan(&ask("proth"), &[r], "2026-12-11").unwrap().unwrap();
        assert_eq!(p.basis, "measured");
        // A wrong field is named.
        v["p_hi"] = json!(5);
        assert!(estimate_plan(&v, &[], "2026-12-11").unwrap_err().contains("range of p"));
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
