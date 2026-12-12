//! What the window front end reads from `kt` besides a hunt's progress: `kt kinds --json`, `kt devices --json`,
//! `kt hunts` and `kt estimate`. Every JSON document here has `"v": 1` ([`kt_core::progress::FORMAT`]); the fields
//! are listed in docs/PROGRESS_JSON.md.

use kt_core::autodevice::rate_text;
use kt_core::kind::{proof_name, proofs_text, size_word, AnyKind, Kind, KINDS};
use kt_core::lockfile::{lock_state, LockState};
use kt_core::progress::{chance_of_finds, FORMAT};
use kt_core::search::{self, HuntRecord, Need, Target};
use serde_json::{json, Value};
use std::path::Path;

/// The digits of the card's table for K of `k_bits` bits: 5,000 to the digits of K·2^m at the longest length built
/// (the card's limits of the first member of a candidate).
pub(crate) fn card_digits(k_bits: u32) -> (u64, u64) {
    let k = (rug::Integer::from(1) << k_bits) - 1u32;
    (5000, kt_core::family::Form { k, m: kt_gpu::arith::largest_m() }.digits())
}

/// The four families of kinds in plain words, as `kt kinds --json` names them (`group_name`): the kinds of K·2^m ± 1,
/// those built on powers of a base b, the sparse forms of a few powers of 2 or 3, and the spirals.
pub const GROUP_NAMES: [&str; 4] = [
    "Multiples of a power of two, plus or minus 1",
    "Powers of a base b",
    "Sums of a few powers of 2 or 3",
    "Spirals on the square and triangular grids (elliptic-curve proof)",
];

/// The size limits of a kind of a base b: the processor's (none), and the card's for the first member: its levels n
/// and its largest b per n (the proved bound of `kt_gpu::base`).
fn base_limits(k: &kt_core::kind::base::BaseKind) -> Value {
    use kt_gpu::base::{card_limit, N_CARD_MAX, N_CARD_MIN};
    let m = k.members()[0];
    let b_max: serde_json::Map<String, Value> =
        (N_CARD_MIN..=N_CARD_MAX).filter_map(|n| card_limit(m, n).map(|l| (n.to_string(), json!(l)))).collect();
    json!({
        "cpu": { "digits_min": 2, "digits_max": null },
        "gpu": { "n_min": N_CARD_MIN, "n_max": N_CARD_MAX, "b_min": kt_gpu::base::B_MIN, "b_max": b_max, "applies_to": "the first member" },
    })
}

/// The largest number the card's general engine takes in a hunt of the sparse or spiral family, in bits (with the
/// largest base a hunt gives it), and in decimal digits.
pub fn general_card_bits() -> (u64, u64) {
    let bits = kt_gpu::general::largest_bits(kt_gpu::general::HUNT_BASE_MAX, kt_gpu::general::W_MAX);
    (bits, (bits as f64 * std::f64::consts::LOG10_2).floor() as u64)
}

/// The fewest digits from which every number has the card's least size, `kt_gpu::general::MIN_BITS` bits (64 bits:
/// 20 digits, as 10^19 > 2^63). Smaller numbers of a hunt are tested on the processor.
fn general_card_digits_min() -> u64 {
    ((f64::from(kt_gpu::general::MIN_BITS) - 1.0) * std::f64::consts::LOG10_2).floor() as u64 + 2
}

/// The card's limits of a kind of the sparse or spiral family in `kt kinds --json`: from the card's least size (a
/// true check needs it) to the general engine's largest number; every test of the hunt.
fn general_limits() -> Value {
    let (bits, digits) = general_card_bits();
    json!({ "digits_min": general_card_digits_min(), "digits_max": digits, "bits_max": bits, "applies_to": "every test" })
}

/// Up to four numbers of a hunt of the sparse family, from the end of its window (its largest), with the base the
/// hunt gives each: for the card's check and its trial; an error (the refusal, in words) where the card does not take
/// the window's numbers, found from their digits before any number is made.
pub fn sparse_card_sample(plan: &kt_core::sparsehunt::SparsePlan) -> Result<Vec<(rug::Integer, u64)>, String> {
    general_card_refusal_digits(plan.digit_range.1)?;
    let s = sparse_sample(plan);
    general_card_refusal(&s).map_or(Ok(s), Err)
}

/// Up to four numbers of a hunt of the spiral family as [`sparse_card_sample`], each with base 3.
pub fn spiral_card_sample(plan: &kt_core::spiralhunt::SpiralPlan) -> Result<Vec<(rug::Integer, u64)>, String> {
    general_card_refusal_digits(plan.digit_range.1)?;
    let s = spiral_sample(plan);
    general_card_refusal(&s).map_or(Ok(s), Err)
}

/// The refusal of a window whose numbers have more digits than the general engine takes.
fn general_card_refusal_digits(digits: u64) -> Result<(), String> {
    let (bits, most) = general_card_bits();
    if digits > most {
        return Err(format!(
            "the graphics card's general engine takes numbers up to {bits} bits (about {most} digits); this hunt's numbers \
             reach {digits} digits"
        ));
    }
    Ok(())
}

fn sparse_sample(plan: &kt_core::sparsehunt::SparsePlan) -> Vec<(rug::Integer, u64)> {
    let kind = plan.kind;
    let em = kind.form() == kt_core::kind::sparse::SparseForm::EmNorm;
    (0..plan.candidates)
        .rev()
        .map(|i| plan.c_of(i))
        .filter(|&c| kind.check(plan.level, c).is_ok())
        .filter_map(|c| {
            let n = kind.value(plan.level, c);
            let a = if em { 2 } else { kt_core::kind::sparse_proof::proth_base(kind, &n).ok().flatten()? };
            Some((n, u64::from(a)))
        })
        .take(4)
        .collect()
}

fn spiral_sample(plan: &kt_core::spiralhunt::SpiralPlan) -> Vec<(rug::Integer, u64)> {
    (0..plan.candidates)
        .rev()
        .map(|i| plan.params(plan.a_of(i)))
        .filter(|p| plan.kind.check(p).is_ok())
        .map(|p| plan.kind.value(&p))
        .filter(|n| *n >= 5 && n.is_odd())
        .take(4)
        .map(|n| (n, 3))
        .collect()
}

/// Why the card does not take a hunt of the sparse or spiral family: no number to test, or its largest number above
/// the general engine's limit. None when it takes it.
pub fn general_card_refusal(sample: &[(rug::Integer, u64)]) -> Option<String> {
    let (bits, digits) = general_card_bits();
    let Some(top) = sample.iter().map(|(n, _)| u64::from(n.significant_bits())).max() else {
        return Some("the window has no number for the graphics card to test".into());
    };
    (top > bits).then(|| {
        format!(
            "the graphics card's general engine takes numbers up to {bits} bits (about {digits} digits); this hunt's reach \
             {top} bits"
        )
    })
}

/// `kt kinds --json`: every kind with its plain name, the number of its members and each member's equation and
/// proof, its description, one plain line, how a find is proved, the devices that take it, the card's size limits
/// and its family (`group`: power2, base, sparse or spiral, and `group_name` in plain words).
pub fn kinds_json() -> Value {
    let (lo, hi) = card_digits(40);
    let kinds: Vec<Value> = KINDS
        .iter()
        .map(|&k| {
            json!({
                "name": k.name(),
                "plain_name": k.plain_name(),
                "count": k.members().len(),
                "size_word": size_word(k.members().len()),
                "members": k.members().iter().map(|&mb| json!({
                    "label": mb.label(),
                    "equation": mb.equation(),
                    "sign": if mb.is_minus() { "-1" } else { "+1" },
                    "shift": mb.shift,
                    "proof": proof_name(mb),
                })).collect::<Vec<_>>(),
                "equation": k.members().iter().map(|mb| mb.equation()).collect::<Vec<_>>().join(", "),
                "description": k.description(),
                "line": k.plain_line(),
                "proof": proofs_text(k),
                "find_word": k.words().0,
                "find_words": k.words().1,
                "devices": ["cpu", "gpu"],
                "family": k.family(),
                "group": "power2",
                "group_name": GROUP_NAMES[0],
                "limits": {
                    "cpu": { "digits_min": 2, "digits_max": null },
                    "gpu": { "digits_min": lo, "digits_max": hi, "k_bits": 40, "applies_to": "the first member" },
                },
            })
        })
        .collect();
    // The kinds of a base b: the processor with no size limit; the card for the first member where it takes it.
    let base = kt_core::kind::base::BASE_KINDS.iter().map(|&k| {
        let any = AnyKind::Base(k);
        json!({
            "name": k.name(),
            "plain_name": k.plain_name(),
            "count": k.members().len(),
            "size_word": size_word(k.members().len()),
            "members": k.members().iter().map(|&mb| json!({
                "label": mb.label(),
                "equation": mb.equation(),
                "proof": mb.proof_name(),
            })).collect::<Vec<_>>(),
            "equation": any.equations().join(", "),
            "description": k.description(),
            "line": k.plain_line(),
            "proof": k.proofs_text(),
            "find_word": k.words().0,
            "find_words": k.words().1,
            "devices": any.devices(),
            "family": false,
            "group": "base",
            "group_name": GROUP_NAMES[1],
            "base": true,
            "limits": base_limits(k),
        })
    });
    // The sparse kinds (roof, gm-norm, em-norm): one number per candidate, the processor, or the card's general
    // engine for the powers with --device gpu.
    let sparse = kt_core::kind::sparse::SPARSE_KINDS.iter().map(|&k| {
        let any = AnyKind::Sparse(k);
        json!({
            "name": k.name(),
            "plain_name": k.plain_name(),
            "count": 1,
            "size_word": size_word(1),
            "members": [json!({ "label": k.label(), "equation": k.equation(), "proof": k.proof_name() })],
            "equation": k.equation(),
            "description": k.description(),
            "line": k.plain_line(),
            "proof": any.proofs_text(),
            "find_word": k.words().0,
            "find_words": k.words().1,
            "devices": any.devices(),
            "family": false,
            "group": "sparse",
            "group_name": GROUP_NAMES[2],
            "base": false,
            "sparse": true,
            "param": k.param(),
            "limits": {
                "cpu": { "digits_min": 2, "digits_max": null },
                "gpu": general_limits(),
            },
        })
    });
    // The spiral kinds (gspiral, gspiral-mirror, gmult, espiral): one number per candidate a, the processor, or the
    // card for the probable-prime tests with --device gpu (its base-z path where its proved bound allows, the general
    // engine otherwise; the proofs on the processor). The limits are the general engine's, every
    // number's fallback.
    let spiral = kt_core::kind::spiral::SPIRAL_KINDS.iter().map(|&k| {
        let any = AnyKind::Spiral(k);
        json!({
            "name": k.name(),
            "plain_name": k.plain_name(),
            "count": 1,
            "size_word": size_word(1),
            "members": [json!({ "label": k.label(), "equation": k.equation(), "proof": k.proof_name() })],
            "equation": k.equation(),
            "description": k.description(),
            "line": k.plain_line(),
            "proof": any.proofs_text(),
            "find_word": k.words().0,
            "find_words": k.words().1,
            "devices": any.devices(),
            "family": false,
            "group": "spiral",
            "group_name": GROUP_NAMES[3],
            "base": false,
            "sparse": false,
            "spiral": true,
            "has_j": k.has_j(),
            "param": "a",
            "limits": {
                "cpu": { "digits_min": 2, "digits_max": null },
                "gpu": general_limits(),
            },
        })
    });
    let kinds: Vec<Value> = kinds.into_iter().chain(base).chain(sparse).chain(spiral).collect();
    json!({ "v": FORMAT, "kinds": kinds })
}

/// `kt devices --json`: the cards found, a note when there is none, and the processor's threads and vector level.
pub fn devices_json() -> Value {
    let cards = kt_gpu::devices();
    let simd = kt_core::fftsq::simd_detected();
    json!({
        "v": FORMAT,
        "cards": cards.iter().enumerate().map(|(i, c)| json!({
            "index": i,
            "name": c.name,
            "vendor": c.vendor,
            "memory_bytes": c.memory_bytes,
            "memory_mb": c.memory_bytes >> 20,
        })).collect::<Vec<_>>(),
        "note": if cards.is_empty() { Value::from(kt_gpu::card::NO_CARD) } else { Value::Null },
        "processor": {
            "threads": std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
            "vector": kt_core::fftsq::simd_name(simd),
            "vfft_lanes": kt_core::proof::vfft_lanes(),
        },
    })
}

/// The size of a hunt for `kt hunts`: the range of its parameter (null for the kinds of K·2^m, whose size is their
/// digits), the digits its windows span so far, and the two in words ("p in [5, 40), 3 to 19 digits"; "300
/// digits" for the kinds of K·2^m). The kinds of a base b, the sparse and the spiral kinds are sized by a range
/// of b, k, p or a; the record's `digits` then holds one size only (the size asked for, or for a range given on
/// the command line the digits of its first candidate, or 0), not the span of the numbers.
fn hunt_size(rec: &HuntRecord) -> (Value, Value, String) {
    let s = &rec.settings;
    let by_digits = || (Value::Null, json!([rec.pair_digits[0], rec.pair_digits[1]]), format!("{} digits", s.digits));
    // A record without a kind is a twin record.
    let Some(kind) = rec.settings.kind.as_deref().and_then(|k| kt_core::kind::any_by_name(k).ok()) else {
        return by_digits();
    };
    // The digits at a candidate c of the parameter, the step between candidates, the parameter's name and the
    // fixed values written before the range.
    type DigitsAt<'a> = Box<dyn Fn(u64) -> u64 + 'a>;
    let (digits, step, param, fixed): (DigitsAt, u64, &str, String) = match kind {
        AnyKind::Power2(_) => return by_digits(),
        AnyKind::Base(bk) => {
            let n = s.n.unwrap_or(0);
            (Box::new(move |b| bk.digits(b, n)), bk.step(), "b", format!("n = {n}, "))
        }
        AnyKind::Sparse(sk) => {
            let level = s.n.unwrap_or(0);
            let fixed = if sk.form() == kt_core::kind::sparse::SparseForm::Roof { format!("m = {level}, ") } else { String::new() };
            (Box::new(move |c| sk.digits(level, c)), sk.step(), sk.param(), fixed)
        }
        AnyKind::Spiral(zk) => {
            let (l, j) = (s.n.unwrap_or(0), s.e.unwrap_or(0));
            let b: i64 = s.k.as_deref().and_then(|b| b.parse().ok()).unwrap_or(0);
            let jt = if zk.has_j() { format!(", j = {j}") } else { String::new() };
            let at = move |a: u64| zk.digits(&kt_core::kind::spiral::SpiralParams { l, a: a as i64, b, j });
            (Box::new(at), zk.step(), "a", format!("L = {l}, b = {b}{jt}, "))
        }
    };
    // The first window (the settings' range, its digits in the record), then any later windows.
    let mut lo = s.range_lo;
    let mut hi = s.range_hi;
    let (mut d0, mut d1) = (rec.pair_digits[0].min(rec.pair_digits[1]), rec.pair_digits[0].max(rec.pair_digits[1]));
    for w in &rec.windows {
        lo = lo.min(w.range_lo);
        hi = hi.max(w.range_hi);
        for c in [w.range_lo, w.range_lo + step * w.candidates.saturating_sub(1)] {
            let d = digits(c);
            d0 = d0.min(d);
            d1 = d1.max(d);
        }
    }
    let span = if d0 == d1 { format!("{d0} digits") } else { format!("{d0} to {d1} digits") };
    (json!({ "param": param, "lo": lo, "hi": hi }), json!([d0, d1]), format!("{fixed}{param} in [{lo}, {hi}), {span}"))
}

/// The state of one hunt record in a results folder, for `kt hunts` (see docs/PROGRESS_JSON.md).
fn hunt_entry(dir: &Path, rec: &HuntRecord, modified: u64) -> Value {
    let (range, digits_range, size) = hunt_size(rec);
    let tag = &rec.tag;
    let status_path = search::status_file(dir, tag);
    let status: Value =
        std::fs::read_to_string(&status_path).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null);
    let status_time = std::fs::metadata(&status_path).and_then(|m| m.modified()).ok().and_then(secs_of);
    let last = modified.max(status_time.unwrap_or(0));
    let mut e = json!({
        "tag": tag,
        "kind": rec.kind_name(),
        "mode": rec.settings.mode,
        "digits": rec.settings.digits,
        "range": range,
        "digits_range": digits_range,
        "size": size,
        "tests": rec.first_tests(),
        "tests_later": rec.later_tests(),
        "finds": rec.twins.len(),
        // Probable primes the spiral kinds' proof could not reach: not finds (0 for the other kinds).
        "not_proved": kt_core::spiralhunt::not_proved(rec),
        "target": rec.twins_target,
        "record_status": rec.status,
        "seconds": rec.total_seconds,
        "device": rec.sessions.last().map(|s| s.device.clone()),
        "sessions": rec.sessions.len(),
        "last_activity": kt_core::proof::iso_utc(last),
        "last_activity_unix": last,
        "record": dir.join(format!("{tag}.json")).display().to_string(),
        "status": status,
        "stale_lock": false,
    });
    let from_record = |e: &mut Value| {
        let s = rec.status.as_str();
        let (state, reason) = if s == "running" {
            ("ended_unexpectedly", Value::Null)
        } else if let Some(r) = s.strip_prefix("error: ") {
            ("error", Value::from(r))
        } else {
            match kt_core::progress::stop_code(s) {
                "target_reached" => ("finished", Value::from(s)),
                "range_used_up" | "no_next_window" => ("range_used_up", Value::from(s)),
                _ => ("stopped", Value::from(s)),
            }
        };
        e["state"] = Value::from(state);
        e["reason"] = reason;
    };
    match lock_state(&dir.join(format!("{tag}.lock"))) {
        LockState::Live(h) => {
            e["state"] = Value::from("running");
            // The counts of the running hunt from its status file (the record has them as of its last checkpoint).
            e["tests_live"] = e["status"]["progress"]["tests_first"].clone();
            e["finds_live"] = e["status"]["progress"]["finds"].clone();
            e["pid"] = Value::from(h.pid);
            e["host"] = Value::from(h.host);
            e["started"] = Value::from(h.started_utc);
        }
        LockState::Elsewhere(h) => {
            e["state"] = Value::from("locked_elsewhere");
            e["pid"] = Value::from(h.pid);
            e["host"] = Value::from(h.host);
            e["started"] = Value::from(h.started_utc);
        }
        LockState::Unknown(text) => {
            e["state"] = Value::from("locked");
            e["lock_text"] = Value::from(text);
        }
        LockState::Stale(h) => {
            from_record(&mut e);
            e["stale_lock"] = Value::from(true);
            e["pid"] = Value::from(h.pid);
            e["host"] = Value::from(h.host);
        }
        LockState::Free => from_record(&mut e),
    }
    e
}

fn secs_of(t: std::time::SystemTime) -> Option<u64> {
    t.duration_since(std::time::UNIX_EPOCH).ok().map(|d| d.as_secs())
}

/// `kt hunts`: every hunt record in `dir` (files `<tag>.json` that read as a record; other JSON files are passed
/// over), newest activity first, each with its state: running (its lock held by a running process on this
/// computer), locked_elsewhere (by kt on another computer), locked (a lock file whose holder cannot be read),
/// ended_unexpectedly (the record says running but no process holds it: a crash or power cut), finished (target
/// reached), range_used_up, stopped (with the reason: interrupted, time cap, test cap) or error (with the message).
pub fn list_hunts(dir: &Path) -> Result<Vec<Value>, String> {
    let mut out = Vec::new();
    let entries = match std::fs::read_dir(dir) {
        Ok(e) => e,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(out),
        Err(e) => return Err(format!("{}: {e}", dir.display())),
    };
    for entry in entries.flatten() {
        let path = entry.path();
        let name = entry.file_name().to_string_lossy().into_owned();
        if !name.ends_with(".json") || name.ends_with(".status.json") || !path.is_file() {
            continue;
        }
        let Ok(rec) = search::read_record(&path) else { continue };
        if format!("{}.json", rec.tag) != name {
            continue;
        }
        let modified = entry.metadata().and_then(|m| m.modified()).ok().and_then(secs_of).unwrap_or(0);
        out.push(hunt_entry(dir, &rec, modified));
    }
    out.sort_by(|a, b| {
        b["last_activity_unix"].as_u64().cmp(&a["last_activity_unix"].as_u64()).then(a["tag"].as_str().cmp(&b["tag"].as_str()))
    });
    Ok(out)
}

/// The lines of `kt hunts`: one per hunt, in columns.
pub fn hunts_text(dir: &Path, list: &[Value]) -> String {
    if list.is_empty() {
        return format!("no hunts in {}\n", dir.display());
    }
    let state = |h: &Value| -> String {
        let reason = h["reason"].as_str().unwrap_or("");
        match h["state"].as_str().unwrap_or("") {
            "running" => format!("running (process {})", h["pid"]),
            "locked_elsewhere" => format!("locked by kt on another computer ({})", h["host"].as_str().unwrap_or("")),
            "locked" => "locked (holder unknown)".into(),
            "ended_unexpectedly" => "ended unexpectedly".into(),
            "finished" => "finished".into(),
            "range_used_up" => "range used up".into(),
            "error" => format!("stopped by an error: {reason}"),
            s => format!("{s}: {reason}"),
        }
    };
    let rows: Vec<[String; 6]> = list
        .iter()
        .map(|h| {
            let target = h["target"].as_u64().map_or(String::new(), |t| format!(" of {t}"));
            // The finds in the kind's own word; the tests of the first member (one per candidate), and those of the
            // later members apart.
            let kind = kt_core::kind::any_by_name(h["kind"].as_str().unwrap_or("")).ok();
            let finds = h["finds"].as_u64().unwrap_or(0);
            let finds = match kind {
                Some(k) => k.count_text(finds),
                None => format!("{finds} finds"),
            };
            let tests = match h["tests_later"].as_u64().filter(|_| kind.is_some_and(|k| k.member_count() > 1)) {
                Some(later) => format!("{} tests, {later} of later members", h["tests"]),
                None => format!("{} tests", h["tests"]),
            };
            [
                h["tag"].as_str().unwrap_or("").to_string(),
                // The size in words; a list from before 0.5.0 has only the digits.
                match h["size"].as_str() {
                    Some(size) => format!("{} {size}", h["kind"].as_str().unwrap_or("")),
                    None => format!("{} {} digits", h["kind"].as_str().unwrap_or(""), h["digits"]),
                },
                state(h),
                tests,
                match h["not_proved"].as_u64().filter(|&n| n > 0) {
                    Some(n) => format!("{finds}{target} ({n} not proved)"),
                    None => format!("{finds}{target}"),
                },
                h["last_activity"].as_str().unwrap_or("").to_string(),
            ]
        })
        .collect();
    let mut wide = [0usize; 6];
    for r in &rows {
        for (w, c) in wide.iter_mut().zip(r) {
            *w = (*w).max(c.chars().count());
        }
    }
    let mut s = format!("hunts in {}:\n", dir.display());
    for r in rows {
        let cells: Vec<String> = r.iter().zip(wide).map(|(c, w)| format!("{c:<w$}")).collect();
        s.push_str(cells.join("  ").trim_end());
        s.push('\n');
    }
    s
}

/// What `kt estimate` was asked.
pub struct EstimateAsk {
    pub kind: &'static dyn Kind,
    pub target: Target,
    pub device: String,
    pub card: usize,
    pub threads: Option<usize>,
    pub depth: Option<u64>,
    pub rate: Option<f64>,
    pub trial: bool,
    pub hours: Option<f64>,
    /// The target of finds (`--finds N`): the chance is of at least this many, and the depth rule works for them.
    pub finds: Option<u64>,
    /// `--finds none`: a hunt that runs until stopped (the depth rule as for every survivor tested).
    pub until_stopped: bool,
}

/// The formula of the chance, as `kt estimate` states it.
pub const FORMULA: &str = "P(at least 1 find in t) = 1 - exp(-t * rate / tests_per_find); for at least n finds, \
                           1 - sum over i < n of exp(-L) L^i / i!, L = t * rate / tests_per_find (finds come at random, \
                           a Poisson process)";

/// The processor's rate for the plan: (single-thread seconds per test, tests per second of the whole processor,
/// what the rate came from). The test is the one a new hunt runs first (the checked test where the hunt would use
/// it); the rate is from the load trial where a hunt would run one, else threads / the test time.
fn processor_measure(plan: &search::Plan, threads: usize, trial_allowed: bool, say: &mut dyn FnMut(String)) -> Result<(f64, f64), String> {
    let resolved = search::resolve_for_hunt(plan)?;
    let first = plan.form_of(plan.candidate(0))?;
    let vfft = resolved == kt_core::proof::Reduce::Vfft && kt_core::proof::vfft_available(&first);
    let checked = !plan.kind.plain_order() || vfft;
    let mut samples = search::measure_test(plan, 3, resolved, checked)?;
    samples.sort_by(f64::total_cmp);
    let t = samples[samples.len() / 2];
    say(format!("processor: {t:.6} s per test on one thread ({} reduction, median of {samples:?})", resolved.name()));
    let rate = if vfft && trial_allowed {
        let tr = search::load_trial(plan, threads, 1.0)?;
        for line in tr.lines() {
            say(line);
        }
        tr.rows.get(tr.chosen).map(|r| r.rate / f64::from(first.m)).ok_or("the load trial took no setting")?
    } else {
        threads as f64 / t
    };
    say(format!("processor: {rate:.3} tests per second on {threads} threads"));
    Ok((t, rate))
}

/// The card's rate for the plan from its batch trial, after its kernels are checked at the size.
fn card_measure(plan: &search::Plan, index: usize, say: &mut dyn FnMut(String)) -> Result<(f64, String), String> {
    let first = plan.form_of(plan.candidate(0))?;
    let last = plan.form_of(plan.candidate(plan.candidates - 1))?;
    if kt_gpu::arith_for(&first).is_none() || kt_gpu::arith_for(&last).is_none() {
        return Err(format!("{} digits is outside the card's table", plan.digits));
    }
    let plus = !plan.first().is_minus();
    let mut card = kt_gpu::Card::open(index)?;
    let name = card.info().name.clone();
    kt_gpu::selftest::kernels_for_size_signed(&mut card, first.m, plus, &mut |l| say(l))
        .map_err(|e| format!("the graphics card {name} failed its check at this size ({e})"))?;
    let r = kt_gpu::trial::batch_trial_signed(&mut card, &first, plus, 1.0)
        .map_err(|e| format!("the graphics card {name} failed its batch trial ({e})"))?;
    say(format!("graphics card {name}: {:.3} tests per second (batch {})", r.tests_per_second, r.batch));
    Ok((r.tests_per_second, name))
}

/// `kt estimate`: the expected tests per find at the depth given or predicted, and with a rate (given, or measured
/// by a short trial on the device) the expected time per find and the chance of finds in a run time. Writes no
/// file. `say`: the lines of the measurements.
pub fn estimate(ask: &EstimateAsk, say: &mut dyn FnMut(String)) -> Result<Value, String> {
    let plan = search::plan_for(&ask.target, ask.kind)?;
    let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    // The rate and the test time of the depth rule (single-thread seconds per test on the processor; 1 / the rate
    // on the card).
    let mut device = ask.device.clone();
    let mut device_name = Value::Null;
    let mut why = Value::Null;
    let (rate, rate_source, mut t_test): (Option<f64>, Option<&str>, Option<f64>) = if let Some(r) = ask.rate {
        if !(r > 0.0 && r.is_finite()) {
            return Err(format!("--rate {r}: give tests per second, above 0"));
        }
        if device == "auto" {
            device = "cpu".into();
        }
        let t = if device == "gpu" { 1.0 / r } else { threads as f64 / r };
        (Some(r), Some("given"), Some(t))
    } else if !ask.trial {
        if device == "auto" {
            device = "cpu".into();
        }
        (None, None, None)
    } else {
        let card = match device.as_str() {
            "gpu" => Some(card_measure(&plan, ask.card, say)?),
            "auto" if kt_gpu::devices().is_empty() => {
                why = Value::from(kt_gpu::card::NO_CARD);
                None
            }
            "auto" => match card_measure(&plan, ask.card, say) {
                Ok(c) => Some(c),
                Err(e) => {
                    why = Value::from(e);
                    None
                }
            },
            _ => None,
        };
        let cpu = if device == "gpu" { None } else { Some(processor_measure(&plan, threads, ask.threads.is_none(), say)?) };
        match (card, cpu) {
            (Some((r, name)), Some((_, c))) if r > c => {
                device = "gpu".into();
                device_name = Value::from(name);
                why = Value::from(format!("the card makes {r:.3} tests/s, the processor {c:.3}"));
                (Some(r), Some("measured"), Some(1.0 / r))
            }
            (Some((r, name)), None) => {
                device = "gpu".into();
                device_name = Value::from(name);
                (Some(r), Some("measured"), Some(1.0 / r))
            }
            (card, Some((t, c))) => {
                if let Some((r, _)) = card {
                    why = Value::from(format!("the processor makes {c:.3} tests/s, the card {r:.3}"));
                }
                device = "cpu".into();
                (Some(c), Some("measured"), Some(t))
            }
            (None, None) => unreachable!("one device is measured"),
        }
    };
    // The depth rule's need, as a hunt with the same stop rules would have it: a target of finds; else until
    // stopped, every survivor; else a time; else the hunt's default target of 1 find.
    let need = match (ask.finds, ask.until_stopped, ask.hours) {
        (Some(n), _, _) => Need::Twins(n),
        (None, true, _) => Need::All,
        (None, false, Some(h)) => Need::Seconds(h * 3600.0),
        (None, false, None) => Need::Twins(1),
    };
    // The depth: given, or the rule's at the test time (measured on one thread where no rate tells it).
    let (depth, depth_source, survivors) = match ask.depth {
        Some(b) => (b, "given", None),
        None => {
            let t = match t_test {
                Some(t) => t,
                None => {
                    let t = processor_measure(&plan, threads, false, say)?.0;
                    t_test = Some(t);
                    t
                }
            };
            // 0.8.0: on the card the rule weighs a removal at its seconds per test times the threads, as the hunt does.
            let t_rule = if device == "gpu" { t * threads as f64 } else { t };
            let p = search::predict_depth(&ask.target, ask.kind, threads, t_rule, need)?;
            say(format!(
                "predicted depth {} ({} survivors expected; sieve samples took {:.1} s)",
                p.depth, p.survivors as u64, p.seconds
            ));
            (p.depth, "predicted", Some(p.survivors))
        }
    };
    let tpf = ask.kind.tests_per_find(plan.ln_n, depth);
    let per_find = rate.map(|r| tpf / r);
    let n = ask.finds.unwrap_or(1);
    let chance_at = |hours: f64| -> Value {
        match rate {
            Some(r) => json!({ "hours": hours, "finds": n, "probability": chance_of_finds(hours * 3600.0 * r / tpf, n) }),
            None => Value::Null,
        }
    };
    let chance = match ask.hours {
        Some(h) => chance_at(h),
        None if rate.is_some() => Value::from(vec![chance_at(24.0), chance_at(24.0 * 7.0), chance_at(24.0 * 30.0)]),
        None => Value::Null,
    };
    let first = plan.form_of(plan.candidate(0))?;
    Ok(json!({
        "v": FORMAT,
        "kind": ask.kind.name(),
        "digits": plan.digits,
        "m": first.m,
        "candidates": plan.candidates,
        "device": device,
        "device_name": device_name,
        "why": why,
        "threads": threads,
        "rate": rate,
        "rate_source": rate_source,
        "t_test": t_test,
        "depth": depth,
        "depth_source": depth_source,
        "survivors_expected": survivors,
        "tests_per_find": tpf,
        "seconds_per_find": per_find,
        "chance": chance,
        "formula": FORMULA,
        "note": "the time to start, to measure and to sieve is not included",
    }))
}

/// What `kt estimate` was asked for a kind of the base family.
#[derive(Clone)]
pub struct BaseEstimateAsk {
    pub target: Target,
    pub spec: kt_core::basehunt::BaseSpec,
    pub device: String,
    pub threads: Option<usize>,
    pub depth: Option<u64>,
    pub rate: Option<f64>,
    /// Measure the rate when none is given (`--no-trial` off).
    pub trial: bool,
    pub hours: Option<f64>,
    pub finds: Option<u64>,
    /// `--finds none`: a hunt that runs until stopped (the cost rule as for every survivor tested).
    pub until_stopped: bool,
    /// With --device gpu: the card's number in `kt devices`.
    pub card: usize,
}

/// What the cost rule of an estimate takes the hunt to test (as a hunt with the same stop rules would): a target of
/// finds; else until stopped, every survivor; else a time; else the hunt's default target of 1 find.
fn estimate_want(finds: Option<u64>, until_stopped: bool, hours: Option<f64>) -> kt_core::costdepth::Want {
    use kt_core::costdepth::Want;
    match (finds, until_stopped, hours) {
        (Some(n), _, _) => Want { finds: Some(n), ..Want::default() },
        (None, true, _) => Want::default(),
        (None, false, Some(h)) => Want { seconds: Some(h * 3600.0), ..Want::default() },
        (None, false, None) => Want { finds: Some(1), ..Want::default() },
    }
}

/// The words of an estimate's depth where no rate is known (`--no-trial` and no `--rate`): the cost rule needs the
/// time of a test, so the depth is that of the fixed rule of 0.7.0.
const NO_RATE_DEPTH: &str = "fixed rule of 0.7.0 (no rate: the cost rule needs the time of a test)";

/// The `--reduce` a hunt of the base family takes by default (`auto`), which `kt estimate` (with no `--reduce`)
/// estimates for.
const ESTIMATE_REDUCE: kt_core::proof::Reduce = kt_core::proof::Reduce::Auto;

/// `kt estimate` for a kind of the base family: the tests per find of the heuristic
/// ([`kt_core::kind::base::BaseKind::constant`]) at the depth given or of the hunt's cost rule, and with a rate (given, or
/// threads / the GMP test time of the first member on one thread) the time per find and the chances. The processor
/// only, except with --device gpu for the kinds whose first member the card takes: then the rate is the card's batch
/// trial at the hunt's n and first b (after its check against GMP), or none ("not estimated") with --no-trial.
pub fn estimate_base(ask: &BaseEstimateAsk, say: &mut dyn FnMut(String)) -> Result<Value, String> {
    let kind = ask.spec.kind;
    if ask.device == "gpu" {
        return estimate_base_card(ask, say);
    }
    let plan = kt_core::basehunt::plan_base(&ask.target, &ask.spec)?;
    let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    // 0.8.0: `--device auto` measures both devices (the processor as below) and estimates on the one a hunt would take.
    if ask.device == "auto" && ask.rate.is_none() && ask.trial {
        // The processor timed once, its path by the hunt's own rule ([`kt_core::basehunt::processor_path`]); the
        // estimate on the processor takes that time (threads / it, as a hunt's cost rule weighs it).
        use kt_core::basehunt::{processor_path, rate_on_threads, run_size, time_processor};
        let timed = time_processor(&plan, ESTIMATE_REDUCE);
        let (path, why, t) = processor_path(&plan, ESTIMATE_REDUCE, &timed)?;
        let t = t.max(1e-9);
        let how = if timed.estimated_on(path) { format!("; {PART_OF_A_TEST}") } else { String::new() };
        say(format!("processor: {t:.6} s per Fermat test of {} on one thread ({why}{how})", kind.members()[0].label()));
        let mut inner = BaseEstimateAsk { device: "cpu".into(), threads: Some(threads), rate: Some(threads as f64 / t), ..ask.clone() };
        let on_cpu = estimate_base(&inner, say)?;
        let per = kind.tests_per_find(plan.n, plan.ln_n, kt_core::costdepth::COST_START);
        let work = estimate_work(ask.finds, ask.until_stopped, ask.hours, Some(per), plan.explicit.then_some(plan.candidates));
        let m = kind.members()[0];
        let size = run_size(&plan, path) as f64;
        let cpu = estimate_cpu(t * size, size, threads, work, &mut || rate_on_threads(&plan, path, threads), say);
        let (c, card) = estimate_auto(base_card_refusal(&ask.target, &ask.spec)?, &cpu, work, &mut || {
            let b0 = if kt_gpu::base::card_takes(m, plan.lo, plan.n) { plan.lo } else { plan.b_of(plan.candidates - 1) };
            let mut card = kt_gpu::Card::open(ask.card)?;
            let name = card.info().name.clone();
            kt_gpu::base::check_at(&mut card, m, b0, plan.n, 64).map_err(|e| format!("the graphics card {name} failed its check ({e})"))?;
            let r = kt_gpu::base::base_trial(&mut card, m, b0, plan.n, 1.0, plan.candidates as usize)?;
            Ok((name, r.tests_per_second, true))
        }, say);
        let source = cpu_source(cpu.estimated);
        let Some((rate, _, _)) = card else { return Ok(with_choice(on_cpu, &c, "rate_source", source)) };
        (inner.device, inner.rate, inner.trial) = ("gpu".into(), Some(rate), false);
        return Ok(with_choice(estimate_base_card(&inner, say)?, &c, "rate_source", source));
    }
    let (rate, rate_source, t_test) = match ask.rate {
        Some(r) if !(r > 0.0 && r.is_finite()) => return Err(format!("--rate {r}: give tests per second, above 0")),
        Some(r) => (Some(r), Some("given"), Some(threads as f64 / r)),
        None if !ask.trial => (None, None, None),
        None => {
            // The path a hunt takes (`--reduce auto`), by its own rule from the same times.
            let timed = kt_core::basehunt::time_processor(&plan, ESTIMATE_REDUCE);
            let (path, why, t) = kt_core::basehunt::processor_path(&plan, ESTIMATE_REDUCE, &timed)?;
            let t = t.max(1e-9);
            let gmp = timed.gmp_times().words();
            say(format!("processor: {t:.6} s per Fermat test of {} on one thread ({why}; GMP: {gmp})", kind.members()[0].label()));
            (Some(threads as f64 / t), Some(cpu_source(timed.estimated_on(path))), Some(t))
        }
    };
    let (depth, depth_source, depth_rule) = base_estimate_depth(ask, &plan, rate, threads, say)?;
    let tpf = kind.tests_per_find(plan.n, plan.ln_n, depth);
    let n = ask.finds.unwrap_or(1);
    let chance_at = |r: f64, hours: f64| json!({ "hours": hours, "finds": n, "probability": chance_of_finds(hours * 3600.0 * r / tpf, n) });
    let chance = match (rate, ask.hours) {
        (None, _) => Value::Null,
        (Some(r), Some(h)) => chance_at(r, h),
        (Some(r), None) => Value::from(vec![chance_at(r, 24.0), chance_at(r, 24.0 * 7.0), chance_at(r, 24.0 * 30.0)]),
    };
    Ok(json!({
        "v": FORMAT,
        "kind": kind.name(),
        "digits": plan.digit_range.0,
        "m": null,
        "n": plan.n,
        "b_lo": plan.lo,
        "b_hi": plan.hi,
        "candidates": plan.candidates,
        "constant": kind.constant(plan.n),
        "device": "cpu",
        "device_name": null,
        "why": if ask.device == "cpu" {
            "asked for (--device cpu): the processor (GMP, or the program's own checked test for its +1 members)"
        } else {
            "--device auto with no trial (--rate or --no-trial): the processor; without them auto measures the processor and the graphics card and takes the faster, the card when they are close"
        },
        "threads": threads,
        "rate": rate,
        "rate_source": rate_source,
        "t_test": t_test,
        "depth": depth,
        "depth_source": depth_source,
        "depth_rule": depth_rule,
        "survivors_expected": null,
        "tests_per_find": tpf,
        "seconds_per_find": rate.map(|r| tpf / r),
        "chance": chance,
        "formula": FORMULA,
        "note": "the time to start, to measure and to sieve is not included",
    }))
}

/// The depth of a base-family estimate: given; else (0.8.0) the hunt's own first sieve and cost rule
/// ([`kt_core::basehunt::sieve_first_window`]) with V = threads / rate, a test's time in thread-seconds on the
/// processor (the single-thread time) and on the card (its seconds per test times the threads) alike; with no rate,
/// the fixed rule of 0.7.0. Returns the depth, its source and the rule's text (null unless the cost rule ran).
fn base_estimate_depth(
    ask: &BaseEstimateAsk,
    plan: &kt_core::basehunt::BasePlan,
    rate: Option<f64>,
    threads: usize,
    say: &mut dyn FnMut(String),
) -> Result<(u64, &'static str, Value), String> {
    Ok(match (ask.depth, rate) {
        (Some(b), _) => (b, "given", Value::Null),
        (None, Some(r)) => {
            let want = estimate_want(ask.finds, ask.until_stopped, ask.hours);
            let rule = kt_core::search::DepthRule::Auto;
            let fs = kt_core::basehunt::sieve_first_window(plan, &rule, threads as f64 / r, threads, want, &mut |s, d| {
                say(format!("sieve: {}", s.line_of("b")));
                if let Some(d) = d {
                    say(format!("sieve: {}", d.line()));
                }
            })?;
            (fs.sieve.depth(), "cost rule", Value::from(fs.rule))
        }
        (None, None) => (kt_core::basehunt::auto_depth(plan.digit_range.0), NO_RATE_DEPTH, Value::Null),
    })
}

/// Why the graphics card does not take a hunt of the base family (its first member, its level n and the b of its
/// first window), or None where it takes it: the card runs the checked Fermat test of b^(2^n) + 1 and of both
/// cyclotomic members at n = 11 to 23 for b up to its proved limit at that n.
pub fn base_card_refusal(t: &Target, spec: &kt_core::basehunt::BaseSpec) -> Result<Option<String>, String> {
    use kt_gpu::base::{card_limit, card_takes, N_CARD_MAX, N_CARD_MIN};
    let kind = spec.kind;
    let m = kind.members()[0];
    let plan = kt_core::basehunt::plan_base(t, spec)?;
    let last = plan.b_of(plan.candidates - 1);
    if card_takes(m, plan.lo, plan.n) || card_takes(m, last, plan.n) {
        return Ok(None);
    }
    // The levels at which the card takes this many digits, for the message.
    let fits: Vec<String> = (N_CARD_MIN..=N_CARD_MAX)
        .filter(|&n| kt_core::kind::base::band(kind, n, plan.digit_range.0).is_ok_and(|(lo, _)| card_takes(m, lo, n)))
        .map(|n| n.to_string())
        .collect();
    let limit = card_limit(m, plan.n).map_or_else(
        || format!("it takes n from {N_CARD_MIN} to {N_CARD_MAX}"),
        |l| format!("at n = {} it takes b up to {l}", plan.n),
    );
    let hint = if fits.is_empty() { String::new() } else { format!("; for {} digits give --n {}", plan.digit_range.0, fits.join(" or ")) };
    Ok(Some(format!(
        "the graphics card does not take {} at n = {} for b in [{}, {}) ({limit}){hint}",
        m.label(),
        plan.n,
        plan.lo,
        plan.hi
    )))
}

/// `kt estimate --device gpu` for a kind of the base family whose first member the card takes: the refusals of
/// [`base_card_refusal`], then the rate given, none with --no-trial ("not estimated"), or the card's batch trial at
/// the hunt's n and first b after its check against GMP.
fn estimate_base_card(ask: &BaseEstimateAsk, say: &mut dyn FnMut(String)) -> Result<Value, String> {
    let kind = ask.spec.kind;
    if let Some(why) = base_card_refusal(&ask.target, &ask.spec)? {
        return Err(format!("--device gpu: {why}"));
    }
    let plan = kt_core::basehunt::plan_base(&ask.target, &ask.spec)?;
    let m = kind.members()[0];
    let b0 = if kt_gpu::base::card_takes(m, plan.lo, plan.n) { plan.lo } else { plan.b_of(plan.candidates - 1) };
    let (rate, rate_source, name) = match ask.rate {
        Some(r) if !(r > 0.0 && r.is_finite()) => return Err(format!("--rate {r}: give tests per second, above 0")),
        Some(r) => (Some(r), Some("given"), None),
        None if !ask.trial => {
            say("graphics card: not estimated (--no-trial and no --rate)".to_string());
            (None, None, None)
        }
        None => {
            let mut card = kt_gpu::Card::open(ask.card)?;
            let name = card.info().name.clone();
            kt_gpu::base::check_at(&mut card, m, b0, plan.n, 64)?;
            let r = kt_gpu::base::base_trial(&mut card, m, b0, plan.n, 1.0, plan.candidates as usize)?;
            for &(b, rate) in &r.trial {
                say(format!("graphics card {name}: batch {b}: {} tests/s{}", rate_text(rate), if b == r.batch { "  <- taken" } else { "" }));
            }
            (Some(r.tests_per_second), Some("measured"), Some(name))
        }
    };
    let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    let (depth, depth_source, depth_rule) = base_estimate_depth(ask, &plan, rate, threads, say)?;
    let tpf = kind.tests_per_find(plan.n, plan.ln_n, depth);
    let n = ask.finds.unwrap_or(1);
    let chance_at = |r: f64, hours: f64| json!({ "hours": hours, "finds": n, "probability": chance_of_finds(hours * 3600.0 * r / tpf, n) });
    let chance = match (rate, ask.hours) {
        (None, _) => Value::Null,
        (Some(r), Some(h)) => chance_at(r, h),
        (Some(r), None) => Value::from(vec![chance_at(r, 24.0), chance_at(r, 24.0 * 7.0), chance_at(r, 24.0 * 30.0)]),
    };
    Ok(json!({
        "v": FORMAT,
        "kind": kind.name(),
        "digits": plan.digit_range.0,
        "m": null,
        "n": plan.n,
        "b_lo": plan.lo,
        "b_hi": plan.hi,
        "candidates": plan.candidates,
        "constant": kind.constant(plan.n),
        "device": "gpu",
        "device_name": name,
        "why": format!("asked for (--device gpu): the Fermat tests of {} on the graphics card, the proofs on the processor", m.label()),
        "threads": null,
        "rate": rate,
        "rate_source": rate_source,
        "t_test": null,
        "depth": depth,
        "depth_source": depth_source,
        "depth_rule": depth_rule,
        "survivors_expected": null,
        "tests_per_find": tpf,
        "seconds_per_find": rate.map(|r| tpf / r),
        "chance": chance,
        "formula": FORMULA,
        "note": "the time to start, to measure and to sieve is not included",
    }))
}

/// What `kt estimate` is asked for a kind of the spiral family: the window, the device, the card, whether to measure,
/// and (for `--device auto`, as a hunt weighs its work) the threads and the stop rules.
#[derive(Clone)]
pub struct SpiralEstimateAsk {
    pub target: Target,
    pub spec: kt_core::spiralhunt::SpiralSpec,
    pub device: String,
    pub card: usize,
    pub trial: bool,
    pub threads: Option<usize>,
    pub hours: Option<f64>,
    pub finds: Option<u64>,
    pub until_stopped: bool,
}

/// What `kt estimate` was asked for a kind of the sparse family.
pub struct SparseEstimateAsk {
    pub target: Target,
    pub spec: kt_core::sparsehunt::SparseSpec,
    pub device: String,
    pub threads: Option<usize>,
    pub depth: Option<u64>,
    pub rate: Option<f64>,
    /// Measure the rate when none is given (`--no-trial` off).
    pub trial: bool,
    pub hours: Option<f64>,
    pub finds: Option<u64>,
    /// `--finds none`: a hunt that runs until stopped (the cost rule as for every survivor tested).
    pub until_stopped: bool,
    /// With --device gpu: the card's number in `kt devices`.
    pub card: usize,
}

/// The card's rate for a hunt of the sparse or spiral family whose test is `test`: card number `index` opened, each
/// path the hunt's largest numbers take checked against GMP on them (48 steps, [`kt_gpu::huntcard::check_hunt`]), then
/// a short trial (about a second) of its rate on them on those paths, routed as the hunt routes them: whole tests
/// where they fit, else an estimate from part of a test ([`kt_gpu::huntcard::hunt_trial`]).
pub fn general_card_trial(sample: &[(rug::Integer, u64)], test: kt_gpu::huntcard::HuntTest, index: usize) -> Result<kt_gpu::huntcard::GeneralTrial, String> {
    let card = kt_gpu::Card::open(index)?;
    kt_gpu::huntcard::check_hunt(&card, sample, test, 48)?;
    kt_gpu::huntcard::hunt_trial(&card, sample, test, 1.0)
}

/// The card's test of a kind of the sparse family: Proth's a^((N−1)/2) for the roof and gm-norm, a^((N−1)/3) for
/// em-norm.
pub fn sparse_card_test(kind: &kt_core::kind::sparse::SparseKind) -> kt_gpu::huntcard::HuntTest {
    if kind.form() == kt_core::kind::sparse::SparseForm::EmNorm {
        kt_gpu::huntcard::HuntTest::ThirdPower
    } else {
        kt_gpu::huntcard::HuntTest::HalfPower
    }
}

/// `kt estimate --device auto` for a kind of the base, sparse or spiral family, as `kt hunt` decides it
/// ([`kt_core::autodevice::decide`]): the processor's tests per second with the threads (`cpu`), why the card does not
/// take the hunt's numbers (`refusal`), the work the estimate is for, and the card's trial (`trial`: its name, tests
/// per second and whether whole tests were timed), run only where a card is found, takes the numbers and the work is
/// not too small. The choice and, where the card was chosen, its rate, whether whole tests were timed and its name.
pub fn estimate_auto(
    refusal: Option<String>,
    cpu: &kt_core::autodevice::CpuRate,
    work: kt_core::autodevice::Work,
    trial: &mut dyn FnMut() -> Result<(String, f64, bool), String>,
    say: &mut dyn FnMut(String),
) -> (kt_core::autodevice::DeviceChoice, Option<(f64, bool, String)>) {
    use kt_core::autodevice::{decide, tiny, CardOffer};
    let offer = match (kt_gpu::devices().is_empty(), refusal) {
        (true, _) => CardOffer::Unavailable(kt_gpu::card::NO_CARD.into()),
        (false, Some(why)) => CardOffer::Unavailable(why),
        (false, None) if tiny(Some(cpu.scaled), work).is_some() => CardOffer::Untried,
        (false, None) => match trial() {
            Ok((name, tests_per_second, whole)) => CardOffer::Measured { name, tests_per_second, whole },
            Err(e) => CardOffer::Unavailable(e),
        },
    };
    let c = decide(&offer, Some(cpu), work);
    let card = match (&offer, c.card()) {
        (CardOffer::Measured { name, tests_per_second, whole }, true) => Some((*tests_per_second, *whole, name.clone())),
        _ => None,
    };
    say(format!("--device auto: {}", if c.card() { format!("the graphics card: {}", c.why) } else { format!("{}; the processor", c.why) }));
    (c, card)
}

/// The processor's rate an estimate under `--device auto` compares, as a hunt measures it
/// ([`kt_core::autodevice::measure_cpu`]): one run of `per` tests takes `run_seconds` on one thread; `all` runs one on
/// each of the threads at once. Said in one line.
fn estimate_cpu(
    run_seconds: f64,
    per: f64,
    threads: usize,
    work: kt_core::autodevice::Work,
    all: &mut dyn FnMut() -> f64,
    say: &mut dyn FnMut(String),
) -> kt_core::autodevice::CpuRate {
    let c = kt_core::autodevice::measure_cpu(run_seconds, per, threads, work, all);
    say(crate::auto::processor_rate_line(&c, threads));
    c
}

/// The work an estimate is for, as the tiny rule of `--device auto` weighs it: the target of finds (the hunt's
/// default of one where no stop is given) times `per_find` where it is known, and the run time.
fn estimate_work(finds: Option<u64>, until_stopped: bool, hours: Option<f64>, per_find: Option<f64>, window_end: Option<u64>) -> kt_core::autodevice::Work {
    // As `kt hunt` sets its target: the finds given, none with `--finds none` or a time cap, else one.
    let target = match (finds, until_stopped, hours) {
        (Some(n), _, _) => Some(n),
        (None, false, None) => Some(1),
        _ => None,
    };
    kt_core::autodevice::work_ahead(target, per_find, None, window_end, hours.map(|h| h * 3600.0))
}

/// An estimate made on the device `--device auto` chose, with the choice put in: its `device_choice`, its `why`, and
/// where the card was chosen its name and how its rate was found; on the processor `cpu_source`, how the processor's
/// time per test was found ("measured" on whole tests, or "estimated from part of a test").
fn with_choice(mut v: Value, c: &kt_core::autodevice::DeviceChoice, rate_field: &str, cpu_source: &str) -> Value {
    v["device_choice"] = serde_json::to_value(c).unwrap_or(Value::Null);
    v["why"] = Value::from(c.why.clone());
    if c.card() {
        v["device_name"] = json!(c.name);
        v[rate_field] = json!(c.card_rate_source);
    } else if rate_field == "rate_source" {
        v["rate_source"] = Value::from(cpu_source);
    }
    v
}

/// The `rate_source` of the processor's rate where its single-thread time was or was not estimated.
fn cpu_source(estimated: bool) -> &'static str {
    if estimated {
        PART_OF_A_TEST
    } else {
        "measured"
    }
}

/// The `rate_source` of a card's trial: `measured` for whole tests, else an estimate from part of a test (not kept
/// by the window as a measured rate).
pub fn rate_source_of(whole: bool) -> &'static str {
    if whole {
        "measured"
    } else {
        PART_OF_A_TEST
    }
}

/// The `rate_source` of a card's rate estimated from part of a test.
pub const PART_OF_A_TEST: &str = "estimated from part of a test";

/// The words for a card's trial in the lines of `kt estimate` and `kt hunt`.
pub fn trial_words(whole: bool) -> &'static str {
    if whole {
        "measured on whole tests in a short trial"
    } else {
        "estimated from part of a test in a short trial: a whole test does not fit in it"
    }
}

/// `kt estimate` for a kind of the sparse family: the tests per find of the heuristic
/// ([`kt_core::kind::sparse::SparseKind::prime_chance`]: for the roof 3/ln N times the Mertens product over the
/// sieving primes from 5; for gm-norm and em-norm Wagstaff's heuristic for Mersenne numbers, the product to
/// max(B, 4p + 1), max(B, 6p + 1)) at the roof's middle k, or for gm-norm and em-norm over every prime p of the window
/// ([`kt_core::sparsehunt::window_tests_per_find`]), and the depth given or of the hunt's cost rule, and with a rate (given,
/// or threads / the GMP test time on one thread at the window's middle) the time per find and the chances. The
/// processor (cpu, auto), or with --device gpu the card: its rate given, none with --no-trial, or a short trial of the
/// card on the window's largest numbers after its check against GMP ([`general_card_trial`]); refused where the card
/// does not take the window's numbers ([`general_card_refusal`]).
pub fn estimate_sparse(ask: &SparseEstimateAsk, say: &mut dyn FnMut(String)) -> Result<Value, String> {
    let kind = ask.spec.kind;
    let plan = kt_core::sparsehunt::plan_sparse(&ask.target, &ask.spec)?;
    // 0.8.0: `--device auto` measures both devices and estimates on the one a hunt would take.
    if ask.device == "auto" && ask.rate.is_none() && ask.trial {
        let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
        // Compared as a hunt compares them: the processor on the window's largest numbers, the size of the card's
        // trial.
        let compared = kt_core::sparsehunt::time_compared_timed(&plan);
        let tc = compared.seconds().max(1e-9);
        say(format!("processor: {tc:.6} s per test on one thread on the window's largest numbers ({}, GMP)", compared.words()));
        let sample = sparse_card_sample(&plan);
        let per = kt_core::sparsehunt::window_tests_per_find(&plan, kt_core::costdepth::COST_START);
        let work = estimate_work(ask.finds, ask.until_stopped, ask.hours, Some(per), plan.explicit.then_some(plan.candidates));
        let cpu = estimate_cpu(tc, 1.0, threads, work, &mut || kt_core::sparsehunt::rate_on_threads(&plan, threads), say);
        let (c, card) = estimate_auto(sample.as_ref().err().cloned(), &cpu, work, &mut || {
            let t = general_card_trial(sample.as_ref().map_err(Clone::clone)?, sparse_card_test(kind), ask.card)?;
            Ok((t.report.name, t.report.tests_per_second, t.whole))
        }, say);
        // On the processor the estimate weighs a test as a hunt does: its own timing (the window's middle).
        let (rate, source) = match &card {
            Some(c) => (c.0, "measured"),
            None => {
                let own = kt_core::sparsehunt::time_tests_timed(&plan);
                (threads as f64 / own.seconds().max(1e-9), own.source())
            }
        };
        let inner = SparseEstimateAsk {
            target: ask.target.clone(),
            spec: ask.spec,
            device: if card.is_some() { "gpu" } else { "cpu" }.into(),
            threads: Some(threads),
            depth: ask.depth,
            rate: Some(rate),
            trial: false,
            hours: ask.hours,
            finds: ask.finds,
            until_stopped: ask.until_stopped,
            card: ask.card,
        };
        return Ok(with_choice(estimate_sparse(&inner, say)?, &c, "rate_source", source));
    }
    let gpu = ask.device == "gpu";
    let mut device_name = None;
    let sample = if gpu { sparse_card_sample(&plan).map_err(|why| format!("--device gpu: {why}; use --device cpu"))? } else { Vec::new() };
    let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    let (rate, rate_source, t_test) = match ask.rate {
        Some(r) if !(r > 0.0 && r.is_finite()) => return Err(format!("--rate {r}: give tests per second, above 0")),
        Some(r) if gpu => (Some(r), Some("given"), None),
        Some(r) => (Some(r), Some("given"), Some(threads as f64 / r)),
        None if !ask.trial => {
            if gpu {
                say("graphics card: not estimated (--no-trial and no --rate)".to_string());
            }
            (None, None, None)
        }
        None if gpu => {
            let t = general_card_trial(&sample, sparse_card_test(kind), ask.card)?;
            let r = &t.report;
            say(format!(
                "graphics card {}: batch {}: {} tests/s ({} of the {} on the window's largest numbers)",
                r.name,
                r.batch,
                rate_text(r.tests_per_second),
                trial_words(t.whole),
                kt_gpu::huntcard::paths_words(&t.paths)
            ));
            device_name = Some(r.name.clone());
            (Some(r.tests_per_second), Some(rate_source_of(t.whole)), None)
        }
        None => {
            let timed = kt_core::sparsehunt::time_tests_timed(&plan);
            let t = timed.seconds().max(1e-9);
            let test = if kind.radix() == 3 { "Pocklington test" } else { "Proth test" };
            say(format!("processor: {t:.6} s per {test} of {} on one thread (GMP, {})", kind.label(), timed.words()));
            (Some(threads as f64 / t), Some(timed.source()), Some(t))
        }
    };
    // 0.8.0: the hunt's own first sieve and cost rule, V = threads / rate (see `base_estimate_depth`).
    let (depth, depth_source, depth_rule) = match (ask.depth, rate) {
        (Some(b), _) => (b, "given", Value::Null),
        (None, Some(r)) => {
            let want = estimate_want(ask.finds, ask.until_stopped, ask.hours);
            let rule = kt_core::search::DepthRule::Auto;
            let (sieve, _, text, _) = kt_core::sparsehunt::sieve_first_window(&plan, &rule, threads as f64 / r, threads, want, &mut |s, d| {
                say(format!("sieve: {}", s.line_of(kind.param())));
                if let Some(d) = d {
                    say(format!("sieve: {}", d.line()));
                }
            })?;
            (sieve.depth(), "cost rule", Value::from(text))
        }
        (None, None) => (kt_core::sparsehunt::auto_depth(plan.digit_range.0), NO_RATE_DEPTH, Value::Null),
    };
    // 0.5.0 (T57): over the whole window, p by p for gm-norm and em-norm (their window may span many sizes).
    let tpf = kt_core::sparsehunt::window_tests_per_find(&plan, depth);
    let n = ask.finds.unwrap_or(1);
    let chance_at = |r: f64, hours: f64| json!({ "hours": hours, "finds": n, "probability": chance_of_finds(hours * 3600.0 * r / tpf, n) });
    let chance = match (rate, ask.hours) {
        (None, _) => Value::Null,
        (Some(r), Some(h)) => chance_at(r, h),
        (Some(r), None) => Value::from(vec![chance_at(r, 24.0), chance_at(r, 24.0 * 7.0), chance_at(r, 24.0 * 30.0)]),
    };
    let roof = kind.form() == kt_core::kind::sparse::SparseForm::Roof;
    Ok(json!({
        "v": FORMAT,
        "kind": kind.name(),
        "digits": plan.digit_range.0,
        "m": roof.then_some(plan.level),
        "n": null,
        "range_lo": plan.lo,
        "range_hi": plan.hi,
        "param": kind.param(),
        "candidates": plan.candidates,
        "device": if gpu { "gpu" } else { "cpu" },
        "device_name": device_name,
        "why": if gpu {
            "asked for (--device gpu): the powers of the tests on the graphics card's three-term path where it takes the \
             numbers, else on its general engine; the bases and the certificates on the processor"
        } else if ask.device == "cpu" {
            "asked for (--device cpu): the processor (GMP)"
        } else {
            "--device auto with no trial (--rate or --no-trial): the processor; without them auto measures the processor and the graphics card and takes the faster, the card when they are close"
        },
        "threads": if gpu { Value::Null } else { Value::from(threads) },
        "rate": rate,
        "rate_source": rate_source,
        "t_test": t_test,
        "depth": depth,
        "depth_source": depth_source,
        "depth_rule": depth_rule,
        "survivors_expected": null,
        "tests_per_find": tpf,
        "seconds_per_find": rate.map(|r| tpf / r),
        "chance": chance,
        "formula": match kind.form() {
            kt_core::kind::sparse::SparseForm::Roof => {
                "roof: chance per sieved k = (3 / ln N) x prod over primes 5 <= q < B of (1 - 1/q)^-1 (2 and 3 never divide \
                 N; one class of k per prime q >= 5); checked against a direct count"
            }
            kt_core::kind::sparse::SparseForm::GmNorm => {
                "gm-norm: chance per prime p = prod over primes q < max(B, 4p+1) of (1 - 1/q)^-1 / ln N (Wagstaff's heuristic \
                 for Mersenne numbers with factors q = 1 mod 4p); checked against the count of p < 3000; tests per find = \
                 the expected survivors of the sieve over the expected primes, summed over every prime p of the window"
            }
            kt_core::kind::sparse::SparseForm::EmNorm => {
                "em-norm: chance per prime p = prod over primes q < max(B, 6p+1) of (1 - 1/q)^-1 / ln N (Wagstaff's heuristic \
                 for Mersenne numbers with factors q = 1 mod 6p); checked against the count of 5 <= p < 2100 (17 found, \
                 13.5 expected): a weak check; tests per find = the expected survivors of the sieve over the expected \
                 primes, summed over every prime p of the window"
            }
        },
        "note": "the time to start, to measure and to sieve is not included",
    }))
}

/// `kt estimate` for a kind of the spiral family: **not estimated**. No heuristic for the density of primes of these
/// forms has been checked against a direct count here, so no tests per find, time or chance is given; the answer
/// names the window the hunt would search and says why.
///
/// With --device gpu (`card` the card's number, `trial` off with --no-trial) the card is refused where it does not
/// take the window's numbers, and otherwise its rate is measured by a short trial ([`general_card_trial`]) and given
/// as `card_rate` (tests per second): a rate, still no time per find.
pub fn estimate_spiral(ask: &SpiralEstimateAsk, say: &mut dyn FnMut(String)) -> Result<Value, String> {
    let (device, card, trial) = (ask.device.as_str(), ask.card, ask.trial);
    let plan = kt_core::spiralhunt::plan_spiral(&ask.target, &ask.spec)?;
    let threads = ask.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    let mut gpu = device == "gpu";
    let mut card_rate = Value::Null;
    let mut card_rate_source = Value::Null;
    let mut device_name = Value::Null;
    let mut choice = Value::Null;
    // 0.8.0: `--device auto` measures both devices and names the one a hunt would take (still no time per find).
    if device == "auto" && trial {
        // As a hunt compares them: the processor on the window's largest numbers (the size of the card's trial),
        // the hunt's threads and the hunt's work rule.
        let compared = kt_core::spiralhunt::time_compared_timed(&plan);
        let t = compared.seconds().max(1e-9);
        say(format!("processor: {t:.6} s per probable-prime test on one thread on the window's largest numbers ({}, GMP)", compared.words()));
        let sample = spiral_card_sample(&plan);
        let work = estimate_work(ask.finds, ask.until_stopped, ask.hours, None, plan.explicit.then_some(plan.candidates));
        let cpu = estimate_cpu(t, 1.0, threads, work, &mut || kt_core::spiralhunt::rate_on_threads(&plan, threads), say);
        let (c, chosen) = estimate_auto(sample.as_ref().err().cloned(), &cpu, work, &mut || {
            let t = general_card_trial(sample.as_ref().map_err(Clone::clone)?, kt_gpu::huntcard::HuntTest::Fermat3, card)?;
            Ok((t.report.name, t.report.tests_per_second, t.whole))
        }, say);
        if let Some((r, whole, name)) = chosen {
            gpu = true;
            card_rate = Value::from(r);
            card_rate_source = Value::from(rate_source_of(whole));
            device_name = Value::from(name);
        }
        choice = serde_json::to_value(&c).unwrap_or(Value::Null);
    }
    if device == "gpu" {
        let sample = spiral_card_sample(&plan).map_err(|why| format!("--device gpu: {why}; use --device cpu"))?;
        if trial {
            let t = general_card_trial(&sample, kt_gpu::huntcard::HuntTest::Fermat3, card)?;
            let r = &t.report;
            say(format!(
                "graphics card {}: batch {}: {} probable-prime tests/s ({} of the {} on the window's largest numbers)",
                r.name,
                r.batch,
                rate_text(r.tests_per_second),
                trial_words(t.whole),
                kt_gpu::huntcard::paths_words(&t.paths)
            ));
            card_rate = Value::from(r.tests_per_second);
            card_rate_source = Value::from(rate_source_of(t.whole));
            device_name = Value::from(r.name.clone());
        }
    }
    Ok(json!({
        "v": FORMAT,
        "kind": plan.kind.name(),
        "estimated": false,
        "digits": plan.digit_range.0,
        "L": plan.l,
        "b": plan.b,
        "j": plan.kind.has_j().then_some(plan.j),
        "range_lo": plan.lo,
        "range_hi": plan.hi,
        "param": "a",
        "candidates": plan.candidates,
        "device": if gpu { "gpu" } else { "cpu" },
        "threads": threads,
        "device_name": device_name,
        "card_rate": card_rate,
        "card_rate_source": card_rate_source,
        "device_choice": choice,
        "window": plan.describe(),
        "reason": "no heuristic for how often these numbers are prime has been checked against a direct count, so the \
                   tests per find, the time and the chances are not given; a short hunt with --minutes shows the rate",
        "proof_cost": format!("a proof costs about {} tests of the same size in short trials; not yet measured in a recorded test", kt_core::spiralhunt::PROOF_COST),
    }))
}

/// "3 h 20 min", "2.5 days", "4.1 years": a time in words for the human form.
pub fn time_words(secs: f64) -> String {
    let (m, h, d, y) = (60.0, 3600.0, 86_400.0, 365.25 * 86_400.0);
    if secs < m {
        format!("{secs:.1} s")
    } else if secs < h {
        format!("{:.1} min", secs / m)
    } else if secs < d {
        format!("{:.1} h", secs / h)
    } else if secs < y {
        format!("{:.1} days", secs / d)
    } else {
        format!("{:.1} years", secs / y)
    }
}

/// The human form of `kt estimate`.
pub fn estimate_text(v: &Value) -> String {
    if v["estimated"] == false {
        return format!(
            "{}: not estimated: {}\nthe hunt would search: {}\n{}\n",
            v["kind"].as_str().unwrap_or(""),
            v["reason"].as_str().unwrap_or(""),
            v["window"].as_str().unwrap_or(""),
            v["proof_cost"].as_str().unwrap_or("")
        );
    }
    let kind = kt_core::kind::any_by_name(v["kind"].as_str().unwrap_or("")).ok();
    // A find in the kind's own words: "a find is one pair", and the tests counted are those of the first member.
    let what = match kind {
        Some(k) => format!(" (tests of the first member {}; a find is one {})", k.labels()[0], k.words().0),
        None => String::new(),
    };
    let finds = |n: u64| match kind {
        Some(k) => k.count_text(n),
        None => format!("{n} find(s)"),
    };
    let mut s = format!(
        "{} at {} digits on the {}: depth {} ({}), {:.1} tests per find{what}\n",
        v["kind"].as_str().unwrap_or(""),
        v["digits"],
        if v["device"] == "gpu" { "graphics card" } else { "processor" },
        v["depth"],
        v["depth_source"].as_str().unwrap_or(""),
        v["tests_per_find"].as_f64().unwrap_or(0.0)
    );
    match (v["rate"].as_f64(), v["seconds_per_find"].as_f64()) {
        (Some(r), Some(t)) => {
            s.push_str(&format!(
                "rate {} tests per second ({}): expected time per find {} ({t:.0} s)\n",
                rate_text(r),
                v["rate_source"].as_str().unwrap_or(""),
                time_words(t)
            ));
            let one = |c: &Value| {
                format!(
                    "chance of at least {} in {}: {:.1}%\n",
                    finds(c["finds"].as_u64().unwrap_or(1)),
                    time_words(c["hours"].as_f64().unwrap_or(0.0) * 3600.0),
                    100.0 * c["probability"].as_f64().unwrap_or(0.0)
                )
            };
            match &v["chance"] {
                Value::Array(a) => a.iter().for_each(|c| s.push_str(&one(c))),
                c @ Value::Object(_) => s.push_str(&one(c)),
                _ => {}
            }
        }
        _ => s.push_str("no rate: give --rate, or leave out --no-trial to measure one\n"),
    }
    s.push_str("formula: P(at least 1 find in t) = 1 - exp(-t * rate / tests_per_find)\n");
    s.push_str("the time to start, to measure and to sieve is not included\n");
    s
}
