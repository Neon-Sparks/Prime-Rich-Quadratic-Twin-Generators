//! Machine-readable progress of a hunt, for a front end that runs `kt hunt … --progress json` as a child process:
//! one JSON object per line on standard output, a status file rewritten as the hunt goes, and stable codes for the
//! errors and the reasons to stop. The full list of events and fields is in `docs/PROGRESS_JSON.md`.
//!
//! **Every event** is one line holding one JSON object with `"v": 1` (the format's version, [`FORMAT`]), `"event"`
//! (its name), `"tag"` (the hunt's tag) and `"time"` (UTC, `2026-12-11T10:42:00Z`), and the event's own fields. The
//! events, in the order a hunt gives them: `started`, `device`, `trial`, `sieve` (one per stage), `sieve_done`,
//! `progress` (repeated), `proving`, `find`, `check_failed`, `window`, `checkpoint`, `warning`, `stopping`,
//! `stopped`, and `error` in place of `stopped` when the hunt ends with an error. A field may be added in a later
//! program with the same `v`; a field is never removed or given another meaning without a new `v`.
//!
//! **Human lines.** With JSON progress the lines a person reads go to standard error, unchanged; without it they
//! go to standard output as before and no JSON is written.
//!
//! **Status file** `<results>/<tag>.status.json`: one JSON object, rewritten atomically (written under another name,
//! then renamed) when the hunt's stage changes and with each `progress` event, at most every
//! [`STATUS_SECS`] seconds; at the end it is rewritten once more with `"state": "stopped"`. It is written only while
//! the hunt holds its lock, so a second run that is refused does not touch the file of the one that runs.

use serde_json::{json, Map, Value};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

/// The version of the JSON format, the `v` of every event and file.
pub const FORMAT: u32 = 1;

/// The least seconds between two writes of the status file for `progress` events.
pub const STATUS_SECS: f64 = 2.0;

/// The least seconds between two `progress` events.
pub const PROGRESS_SECS: f64 = 2.0;

/// The words every disk-full error begins with; [`error_code`] gives such an error the code `disk_full`.
pub const DISK_FULL: &str = "the disk is full";

/// The stable error codes and what each means. A front end translates the code, not the message.
pub const ERROR_CODES: [(&str, &str); 8] = [
    ("no_card", "no graphics card was found, or none with the number asked for"),
    ("card_check_failed", "the graphics card failed its self-test, its check at the hunt's size or its batch trial"),
    ("locked", "the hunt's lock is held by a running kt, or by kt on another computer, or cannot be read"),
    ("disk_full", "the disk with the results folder is full: the record, sieve file or part file was not written (the file before the write is kept)"),
    ("settings_differ", "a hunt of this tag exists with other settings or another kind"),
    ("needs_card", "the hunt was made on the graphics card at a size the processor here cannot take"),
    ("needs_vector_width", "the hunt's arithmetic needs AVX-512, or AVX2 with FMA, which this processor lacks"),
    ("other", "any other error; the message says what"),
];

/// The code of an error message (see [`ERROR_CODES`]). The messages are the program's own; the fragments looked for
/// here are kept in them on purpose.
pub fn error_code(message: &str) -> &'static str {
    let m = message;
    if m.contains(DISK_FULL) {
        "disk_full"
    } else if m.contains("no graphics card") {
        "no_card"
    } else if m.contains("failed its check")
        || m.contains("self-test of the graphics card failed")
        || m.contains("failed its batch trial")
    {
        "card_check_failed"
    } else if m.contains("is locked") || (m.contains("lock file") && m.contains("exists")) {
        "locked"
    } else if m.contains("exists with other settings") || m.contains("is a hunt of kind") {
        "settings_differ"
    } else if m.contains("needs the graphics card") {
        "needs_card"
    } else if m.contains("AVX-512, or AVX2 with FMA") {
        "needs_vector_width"
    } else {
        "other"
    }
}

/// The code of a reason to stop, as the record's `status` and the session's `stop` give it.
pub fn stop_code(reason: &str) -> &'static str {
    match reason {
        "twins target reached" | "target of finds reached" => "target_reached",
        "survivors exhausted" => "range_used_up",
        "no next window" => "no_next_window",
        "test cap" => "test_cap",
        "time cap" => "time_cap",
        "interrupted" => "interrupted",
        _ => "other",
    }
}

/// A reason to stop in the words of the lines for people: "range used up" for "survivors exhausted", as `kt hunts`
/// says it; the others as they are. The record's `status`, the session's `stop` and the JSON `reason` keep the reason
/// itself.
pub fn stop_words(reason: &str) -> &str {
    if reason == "survivors exhausted" {
        "range used up"
    } else {
        reason
    }
}

/// The message of a write that failed with `e`: for a full disk it begins with [`DISK_FULL`]. `what`: what was being
/// written ("write <path>").
pub fn io_message(what: &str, e: &std::io::Error) -> String {
    if is_disk_full(e) {
        format!("{DISK_FULL}: {what}: {e}; the file as it was before this write is kept")
    } else {
        format!("{what}: {e}")
    }
}

/// A full disk (or the user's quota), as the system reports it.
pub fn is_disk_full(e: &std::io::Error) -> bool {
    if e.kind() == std::io::ErrorKind::StorageFull {
        return true;
    }
    // ERROR_HANDLE_DISK_FULL, ERROR_DISK_FULL on Windows; ENOSPC, EDQUOT on Linux.
    let codes: &[i32] = if cfg!(windows) { &[39, 112] } else { &[28, 122] };
    e.raw_os_error().is_some_and(|c| codes.contains(&c))
}

/// The test hook of a full disk: when the environment variable KT_TEST_DISK_FULL holds the file name of `path` (its
/// last part, e.g. `t.json` or `t.sieve`), the write of that file fails as on a full disk, before anything is
/// written. For the tests of the error code; it has no effect when the variable is not set.
pub fn disk_full_hook(path: &Path) -> Option<std::io::Error> {
    let name = std::env::var_os("KT_TEST_DISK_FULL")?;
    let last = path.file_name()?;
    // A temporary name `<file>.tmp` counts as its file.
    let last = last.to_string_lossy();
    let last = last.strip_suffix(".tmp").unwrap_or(&last);
    (!name.is_empty() && name.to_string_lossy() == last)
        .then(|| std::io::Error::new(std::io::ErrorKind::StorageFull, "no space left on the device (test hook KT_TEST_DISK_FULL)"))
}

/// The chance of at least `n` finds in a run that expects `lambda` finds (finds come at random, as a Poisson
/// process): 1 − Σ_{i<n} e^(−λ) λ^i / i!. For n = 1: 1 − e^(−λ).
pub fn chance_of_finds(lambda: f64, n: u64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    if n == 1 {
        return -(-lambda).exp_m1();
    }
    let mut term = (-lambda).exp();
    let mut sum = 0.0;
    for i in 0..n {
        if i > 0 {
            term *= lambda / i as f64;
        }
        sum += term;
    }
    (1.0 - sum).clamp(0.0, 1.0)
}

/// What the status file holds besides the last progress event.
struct Status {
    path: Option<PathBuf>,
    stage: String,
    progress: Value,
    last_write: Option<Instant>,
    last_progress: Option<Instant>,
}

/// The progress output of one hunt: its JSON events (when `json`), its human lines and its status file.
pub struct Progress {
    tag: String,
    json: bool,
    status: Mutex<Status>,
    out: Mutex<()>,
}

impl Progress {
    /// The output of the hunt `tag`; JSON events on standard output when `json`.
    pub fn new(tag: &str, json: bool) -> Progress {
        Progress {
            tag: tag.to_string(),
            json,
            status: Mutex::new(Status {
                path: None,
                stage: "starting".into(),
                progress: Value::Null,
                last_write: None,
                last_progress: None,
            }),
            out: Mutex::new(()),
        }
    }

    /// Whether JSON events are written (and so the human lines go to standard error).
    pub fn json(&self) -> bool {
        self.json
    }

    /// One event: `fields` (an object) after `v`, `event`, `tag` and `time`. Nothing without JSON output. A failed
    /// write (the reader has gone) is ignored: the hunt goes on.
    pub fn emit(&self, event: &str, fields: Value) {
        if !self.json {
            return;
        }
        let line = self.object(event, fields).to_string();
        let _g = self.out.lock().unwrap_or_else(|e| e.into_inner());
        let mut out = std::io::stdout().lock();
        let _ = writeln!(out, "{line}");
        let _ = out.flush();
    }

    fn object(&self, event: &str, fields: Value) -> Value {
        let mut m = Map::new();
        m.insert("v".into(), json!(FORMAT));
        m.insert("event".into(), json!(event));
        m.insert("tag".into(), json!(self.tag));
        m.insert("time".into(), json!(crate::proof::utc_now()));
        if let Value::Object(f) = fields {
            m.extend(f);
        }
        Value::Object(m)
    }

    /// A line for people: on standard output without JSON (as `println!`), on standard error with it.
    pub fn human(&self, line: &str) {
        if self.json {
            let _ = writeln!(std::io::stderr().lock(), "{line}");
        } else {
            println!("{line}");
        }
    }

    /// Whether a `progress` event is due ([`PROGRESS_SECS`] since the last, or none yet); marks it as given when it is.
    pub fn progress_due(&self) -> bool {
        let mut s = self.status.lock().unwrap_or_else(|e| e.into_inner());
        let due = s.last_progress.is_none_or(|t| t.elapsed().as_secs_f64() >= PROGRESS_SECS);
        if due {
            s.last_progress = Some(Instant::now());
        }
        due
    }

    /// From now on the status file is `path` (called once the hunt holds its lock); written at once.
    pub fn status_file(&self, path: PathBuf) {
        let mut s = self.status.lock().unwrap_or_else(|e| e.into_inner());
        s.path = Some(path);
        self.write_status(&mut s, "running", None);
    }

    /// The hunt's stage ("sieving", "testing", …): the status file is rewritten.
    pub fn stage(&self, stage: &str) {
        let mut s = self.status.lock().unwrap_or_else(|e| e.into_inner());
        s.stage = stage.to_string();
        self.write_status(&mut s, "running", None);
    }

    /// A `progress` event's fields: emitted, and kept for the status file (rewritten with the first, then at most
    /// every [`STATUS_SECS`]).
    pub fn progress(&self, fields: Value) {
        self.emit("progress", fields.clone());
        let mut s = self.status.lock().unwrap_or_else(|e| e.into_inner());
        // The first progress of a run is written at once.
        let first = s.progress.is_null();
        s.progress = fields;
        if first || s.last_write.is_none_or(|t| t.elapsed().as_secs_f64() >= STATUS_SECS) {
            self.write_status(&mut s, "running", None);
        }
    }

    /// The hunt has ended (`reason`, or an error message): the status file's last state.
    pub fn stopped(&self, reason: &str, error: bool) {
        let mut s = self.status.lock().unwrap_or_else(|e| e.into_inner());
        s.stage = "stopped".into();
        self.write_status(&mut s, "stopped", Some((reason, error)));
    }

    fn write_status(&self, s: &mut Status, state: &str, end: Option<(&str, bool)>) {
        let Some(path) = s.path.clone() else { return };
        let mut v = json!({
            "v": FORMAT,
            "tag": self.tag,
            "pid": std::process::id(),
            "state": state,
            "stage": s.stage,
            "updated": crate::proof::utc_now(),
            "progress": s.progress,
        });
        if let Some((reason, error)) = end {
            v["reason"] = json!(reason);
            v["code"] = json!(if error { error_code(reason) } else { stop_code(reason) });
            v["error"] = json!(error);
        }
        // Best effort: a status file that cannot be written does not stop the hunt.
        let _ = crate::search::write_atomic(&path, serde_json::to_string_pretty(&v).unwrap_or_default().as_bytes());
        s.last_write = Some(Instant::now());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The codes of the program's own messages.
    #[test]
    fn error_codes_of_messages() {
        let cases = [
            ("no graphics card found (no OpenCL library, or no graphics card behind it)", "no_card"),
            ("no graphics card number 3: 1 found (numbers start at 0)", "no_card"),
            ("self-test of the graphics card failed: no graphics card found (no OpenCL library)", "no_card"),
            ("self-test of the graphics card failed: kernel squaring differs from the model", "card_check_failed"),
            ("--device gpu: the graphics card X failed its check at the hunt's size (bad); use --device cpu", "card_check_failed"),
            ("tag t is locked by process 12 on PC, started then: another run of it is going", "locked"),
            ("lock file r/t.lock exists: another run of tag t may be going. If no other run is going, delete it", "locked"),
            ("the disk is full: write r/t.json.tmp: no space; the file as it was before this write is kept", "disk_full"),
            ("tag t exists with other settings (digits: stored 300, asked 310); use another tag", "settings_differ"),
            ("tag t is a hunt of kind riesel, not twin; use another tag (the record is unchanged)", "settings_differ"),
            ("tag v uses the checked order, which at this size needs the graphics card (or a processor …)", "needs_card"),
            ("reduce vfft needs AVX-512, or AVX2 with FMA, which this CPU or KT_SIMD setting lacks (use --reduce fft)", "needs_vector_width"),
            ("bad number x", "other"),
        ];
        for (m, code) in cases {
            assert_eq!(error_code(m), code, "{m}");
            assert!(ERROR_CODES.iter().any(|(c, _)| *c == code));
        }
        let full = std::io::Error::new(std::io::ErrorKind::StorageFull, "full");
        assert!(io_message("write x", &full).starts_with(DISK_FULL));
        assert_eq!(io_message("write x", &std::io::Error::other("other")), "write x: other");
    }

    #[test]
    fn stop_codes() {
        assert_eq!(stop_code("twins target reached"), "target_reached");
        assert_eq!(stop_code("target of finds reached"), "target_reached");
        assert_eq!(stop_code("survivors exhausted"), "range_used_up");
        assert_eq!(stop_code("interrupted"), "interrupted");
        assert_eq!(stop_code("time cap"), "time_cap");
        assert_eq!(stop_code("test cap"), "test_cap");
        assert_eq!(stop_code("no next window"), "no_next_window");
    }

    /// The Poisson chances: 1 − e^(−λ) for one find; for n finds against a direct sum.
    #[test]
    fn chances() {
        assert!((chance_of_finds(1.0, 1) - (1.0 - (-1.0f64).exp())).abs() < 1e-15);
        assert!((chance_of_finds(2.0, 2) - (1.0 - 3.0 * (-2.0f64).exp())).abs() < 1e-15);
        assert_eq!(chance_of_finds(0.0, 1), 0.0);
        assert_eq!(chance_of_finds(5.0, 0), 1.0);
        assert!(chance_of_finds(1e-12, 1) > 0.0);
    }
}
