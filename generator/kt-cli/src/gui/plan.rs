//! What the window runs: the `kt hunt` command of the New hunt form, the command that continues a hunt, and the
//! checks of the form's fields. The window runs exactly the command it shows (less `--progress json`, which only
//! changes where the lines go), so "the same command in a terminal does the same thing" holds by construction.

use serde_json::Value;
use std::path::Path;

/// The New hunt form, as the page sends it.
#[derive(Clone, Debug, PartialEq)]
pub struct HuntForm {
    pub kind: String,
    pub digits: u64,
    /// `auto`, `cpu` or `gpu`.
    pub device: String,
    pub card: usize,
    pub stop: StopRules,
    pub tag: String,
    pub seed: u64,
    pub k_bits: u32,
    pub exact_digits: bool,
    pub threads: Option<usize>,
    /// The size fields of the kind's family under More settings.
    pub size: SizeFields,
}

/// The size fields of the New hunt form under More settings, each empty unless filled in: for the kinds of a base b
/// the level n and a range of b; for kind roof the level m and a range of k; for kinds gm-norm and em-norm a range of
/// p; for the spiral kinds the power L, the row b (`zb` on the page), j of gmult and a range of a. A range sets the
/// size of the hunt, so the digits are then not given.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SizeFields {
    pub n: Option<u32>,
    pub b_lo: Option<u64>,
    pub b_hi: Option<u64>,
    pub m: Option<u32>,
    pub k_lo: Option<u64>,
    pub k_hi: Option<u64>,
    pub p_lo: Option<u64>,
    pub p_hi: Option<u64>,
    pub l: Option<u32>,
    pub zb: Option<u64>,
    pub j: Option<u32>,
    pub a_lo: Option<u64>,
    pub a_hi: Option<u64>,
}

impl SizeFields {
    /// The range given, if any (of b, k or p).
    fn range(&self) -> Option<(u64, u64)> {
        match (self.b_lo.or(self.k_lo).or(self.p_lo).or(self.a_lo), self.b_hi.or(self.k_hi).or(self.p_hi).or(self.a_hi)) {
            (Some(lo), Some(hi)) => Some((lo, hi)),
            _ => None,
        }
    }
}

/// An optional whole number of the form: absent or null when empty.
fn optional(v: &Value, key: &'static str, errors: &mut Vec<FieldError>) -> Option<u64> {
    match &v[key] {
        Value::Null => None,
        x => x.as_u64().or_else(|| {
            errors.push(FieldError::new(key, "Give a whole number, or leave it empty."));
            None
        }),
    }
}

/// The size fields of the kind's family from the form (the fields of the other families are passed over), each
/// checked: a level within the kind's range, a range with both ends, lo below hi, at most 2^31 (k: 2^62), and with
/// its level; then the size is planned as `kt hunt` plans it, and a size the kind cannot take is named on the field
/// that sets it.
pub fn size_from_json(v: &Value, kind: kt_core::kind::AnyKind, digits: u64, errors: &mut Vec<FieldError>) -> SizeFields {
    use kt_core::kind::AnyKind;
    let mut s = SizeFields::default();
    let before = errors.len();
    // A range: both ends or neither, lo below hi, hi at most `top`.
    let range = |lo_key: &'static str, hi_key: &'static str, what: &str, top: u64, errors: &mut Vec<FieldError>| {
        let (lo, hi) = (optional(v, lo_key, errors), optional(v, hi_key, errors));
        match (lo, hi) {
            (None, None) => (None, None),
            (Some(_), None) => {
                errors.push(FieldError::new(hi_key, format!("Give the end of the range of {what} too, or leave both empty.")));
                (None, None)
            }
            (None, Some(_)) => {
                errors.push(FieldError::new(lo_key, format!("Give the start of the range of {what} too, or leave both empty.")));
                (None, None)
            }
            (Some(l), Some(h)) if h <= l || h > top => {
                errors.push(FieldError::new(hi_key, format!("The end of the range of {what} must be above its start and at most {}.", super::finds::commas(top))));
                (None, None)
            }
            (l, h) => (l, h),
        }
    };
    match kind {
        AnyKind::Power2(_) => {}
        AnyKind::Base(bk) => {
            let (lo_n, hi_n) = (bk.min_n(), kt_core::kind::base::N_MAX);
            s.n = optional(v, "n", errors).and_then(|n| {
                let ok = (u64::from(lo_n)..=u64::from(hi_n)).contains(&n);
                if !ok {
                    errors.push(FieldError::new("n", format!("Give n from {lo_n} to {hi_n}, or leave it empty.")));
                }
                ok.then_some(n as u32)
            });
            (s.b_lo, s.b_hi) = range("b_lo", "b_hi", "b", kt_core::kind::base::B_LIMIT, errors);
            if s.b_lo.is_some() && s.n.is_none() && errors.len() == before {
                errors.push(FieldError::new("n", "A range of b needs the level n."));
            }
        }
        AnyKind::Sparse(sk) if sk.per_prime() => {
            (s.p_lo, s.p_hi) = range("p_lo", "p_hi", "p", 1 << 31, errors);
        }
        AnyKind::Sparse(_) => {
            s.m = optional(v, "m", errors).and_then(|m| {
                let ok = (2..=1u64 << 30).contains(&m);
                if !ok {
                    errors.push(FieldError::new("m", "Give m from 2 to 1,073,741,824, or leave it empty."));
                }
                ok.then_some(m as u32)
            });
            (s.k_lo, s.k_hi) = range("k_lo", "k_hi", "k", 1 << 62, errors);
            if s.k_lo.is_some() && s.m.is_none() && errors.len() == before {
                errors.push(FieldError::new("m", "A range of k needs the level m."));
            }
        }
        AnyKind::Spiral(zk) => {
            s.l = optional(v, "l", errors).and_then(|l| {
                let ok = u32::try_from(l).is_ok_and(|l| zk.l_ok(l));
                if !ok {
                    errors.push(FieldError::new(
                        "l",
                        if zk.gaussian() {
                            "Give L as a power of 2 (1, 2, 4, 8, ...) up to 16,777,216, or leave it empty."
                        } else {
                            "Give L as a power of 2 or 3 times a power of 2 (1, 2, 3, 4, 6, 8, 12, ...), or leave it empty."
                        },
                    ));
                }
                ok.then_some(l as u32)
            });
            s.zb = optional(v, "zb", errors).and_then(|b| {
                let ok = (1..1u64 << 31).contains(&b);
                if !ok {
                    errors.push(FieldError::new("zb", "Give b from 1 to 2,147,483,647, or leave it empty."));
                }
                ok.then_some(b)
            });
            if zk.has_j() {
                s.j = optional(v, "j", errors).and_then(|j| {
                    let ok = (1..=u64::from(kt_core::kind::spiral::J_MAX)).contains(&j);
                    if !ok {
                        errors.push(FieldError::new("j", "Give j from 1 to 64, or leave it empty (then 1)."));
                    }
                    ok.then_some(j as u32)
                });
            }
            (s.a_lo, s.a_hi) = range("a_lo", "a_hi", "a", 1 << 31, errors);
            if s.a_lo.is_some() && (s.l.is_none() || s.zb.is_none()) && errors.len() == before {
                errors.push(FieldError::new(if s.l.is_none() { "l" } else { "zb" }, "A range of a needs L and b."));
            }
        }
    }
    if errors.len() > before {
        return s;
    }
    // The size planned as the hunt plans it (cheap: no sieve, no test).
    let target = kt_core::search::Target {
        mode: kt_core::search::ModeSpec::Record { k_bits: 40, k_count: None, exact: true },
        digits: if s.range().is_some() { 0 } else { digits },
        seed: 0,
    };
    let field = if s.range().is_some() {
        if s.b_hi.is_some() {
            "b_hi"
        } else if s.k_hi.is_some() {
            "k_hi"
        } else if s.a_hi.is_some() {
            "a_hi"
        } else {
            "p_hi"
        }
    } else {
        "digits"
    };
    let planned = match kind {
        AnyKind::Power2(_) => Ok(()),
        AnyKind::Base(bk) => {
            kt_core::basehunt::plan_base(&target, &kt_core::basehunt::BaseSpec { kind: bk, n: s.n, b_lo: s.b_lo, b_hi: s.b_hi }).map(|_| ())
        }
        AnyKind::Sparse(sk) => {
            let (lo, hi) = if sk.per_prime() { (s.p_lo, s.p_hi) } else { (s.k_lo, s.k_hi) };
            kt_core::sparsehunt::plan_sparse(&target, &kt_core::sparsehunt::SparseSpec { kind: sk, m: s.m, lo, hi }).map(|_| ())
        }
        AnyKind::Spiral(zk) => kt_core::spiralhunt::plan_spiral(
            &target,
            &kt_core::spiralhunt::SpiralSpec { kind: zk, l: s.l, b: s.zb.map(|b| b as i64), j: s.j, lo: s.a_lo, hi: s.a_hi },
        )
        .map(|_| ()),
    };
    if let Err(e) = planned {
        errors.push(FieldError::new(field, format!("This size cannot be searched: {e}.")));
    }
    s
}

/// The options that size a hunt or an estimate of `kind`: for the kinds of K*2^m `--digits` (and `--exact-digits`);
/// for a kind of a base b `--n` when given, then the range of b or `--digits`; for kind roof `--m` when given, then
/// the range of k or `--digits`; for gm-norm and em-norm the range of p or `--digits`; for the spiral kinds `--l`,
/// `--b` and `--j` when given, then the range of a or `--digits`.
pub fn size_args(kind: kt_core::kind::AnyKind, digits: u64, exact: bool, s: &SizeFields) -> Vec<String> {
    use kt_core::kind::AnyKind;
    let mut a: Vec<String> = Vec::new();
    let level = match kind {
        AnyKind::Power2(_) => None,
        AnyKind::Base(_) => s.n.map(|n| ("--n", n)),
        AnyKind::Sparse(_) => s.m.map(|m| ("--m", m)),
        AnyKind::Spiral(_) => {
            for (opt, x) in [("--l", s.l.map(u64::from)), ("--b", s.zb), ("--j", s.j.map(u64::from))] {
                if let Some(x) = x {
                    a.extend([opt.to_string(), x.to_string()]);
                }
            }
            None
        }
    };
    if let Some((opt, x)) = level {
        a.extend([opt.to_string(), x.to_string()]);
    }
    let ends = match kind {
        AnyKind::Power2(_) => None,
        AnyKind::Base(_) => Some(("--b-lo", "--b-hi")),
        AnyKind::Sparse(sk) if sk.per_prime() => Some(("--p-lo", "--p-hi")),
        AnyKind::Sparse(_) => Some(("--k-lo", "--k-hi")),
        AnyKind::Spiral(_) => Some(("--a-lo", "--a-hi")),
    };
    match (ends, s.range()) {
        (Some((l, h)), Some((lo, hi))) => a.extend([l.to_string(), lo.to_string(), h.to_string(), hi.to_string()]),
        _ => a.extend(["--digits".to_string(), digits.to_string()]),
    }
    if exact && kind.power2().is_some() {
        a.push("--exact-digits".into());
    }
    a
}

/// When a hunt stops: after a time, after finds, both (whichever comes first) or neither (until stopped).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StopRules {
    pub minutes: Option<f64>,
    pub finds: Option<u64>,
}

impl StopRules {
    /// The options of the rules: `--finds N` and `--minutes M`, or `--finds none` when there is neither.
    pub fn args(&self) -> Vec<String> {
        let mut a = Vec::new();
        match (self.finds, self.minutes) {
            (None, None) => a.extend(["--finds".to_string(), "none".to_string()]),
            (f, m) => {
                if let Some(f) = f {
                    a.extend(["--finds".to_string(), f.to_string()]);
                }
                if let Some(m) = m {
                    a.extend(["--minutes".to_string(), number(m)]);
                }
            }
        }
        a
    }
}

/// A number as the command line takes it: 60, not 60.0.
fn number(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 1e15 {
        format!("{}", x as i64)
    } else {
        format!("{x}")
    }
}

/// A field the page must show as wrong, with the words to show.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldError {
    pub field: &'static str,
    pub message: String,
}

impl FieldError {
    fn new(field: &'static str, message: impl Into<String>) -> FieldError {
        FieldError { field, message: message.into() }
    }
}

/// F4 of the design: the name of a hunt is used for its file names, so it takes letters, digits, `-`, `_` and `.`
/// only, does not start with a dot and is at most 80 characters long.
pub const TAG_RULE: &str = "Use letters, digits, - _ and . only.";

pub fn check_tag(tag: &str) -> Result<(), String> {
    let ok = !tag.is_empty()
        && tag.len() <= 80
        && !tag.starts_with('.')
        && tag.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.'));
    if ok {
        Ok(())
    } else {
        Err(TAG_RULE.into())
    }
}

/// The stop rules of a JSON object: `stop_minutes` (above 0) and `stop_finds` (at least 1), each absent or null
/// when not ticked.
pub fn stop_rules(v: &Value, errors: &mut Vec<FieldError>) -> StopRules {
    let minutes = match &v["stop_minutes"] {
        Value::Null => None,
        x => match x.as_f64() {
            Some(m) if m > 0.0 && m.is_finite() => Some(m),
            _ => {
                errors.push(FieldError::new("stop_minutes", "Give a time above 0."));
                None
            }
        },
    };
    let finds = match &v["stop_finds"] {
        Value::Null => None,
        x => match x.as_u64() {
            Some(n) if n >= 1 => Some(n),
            _ => {
                errors.push(FieldError::new("stop_finds", "Give a whole number of finds, 1 or more."));
                None
            }
        },
    };
    StopRules { minutes, finds }
}

/// The device fields: `device` (auto, cpu, gpu), `card` (a number) and `threads` (null for all).
fn device_fields(v: &Value, errors: &mut Vec<FieldError>) -> (String, usize, Option<usize>) {
    let device = v["device"].as_str().unwrap_or("auto").to_string();
    if !["auto", "cpu", "gpu"].contains(&device.as_str()) {
        errors.push(FieldError::new("device", "Pick a device from the list."));
    }
    let card = v["card"].as_u64().unwrap_or(0) as usize;
    let threads = match &v["threads"] {
        Value::Null => None,
        x => match x.as_u64() {
            Some(n) if n >= 1 => Some(n as usize),
            _ => {
                errors.push(FieldError::new("threads", "Give a whole number of threads, 1 or more."));
                None
            }
        },
    };
    (device, card, threads)
}

/// The form from the page's JSON, or the fields that are wrong.
pub fn form_from_json(v: &Value) -> Result<HuntForm, Vec<FieldError>> {
    let mut errors = Vec::new();
    let kind = v["kind"].as_str().unwrap_or("").to_string();
    if kt_core::kind::any_by_name(&kind).is_err() {
        errors.push(FieldError::new("kind", "Pick a form of prime."));
    }
    let digits = match v["digits"].as_u64() {
        Some(d) if (2..=1_000_000_000).contains(&d) => d,
        _ => {
            errors.push(FieldError::new("digits", "Give a whole number of digits, 2 or more."));
            0
        }
    };
    let (device, card, threads) = device_fields(v, &mut errors);
    let stop = stop_rules(v, &mut errors);
    let tag = v["tag"].as_str().unwrap_or("").to_string();
    if let Err(e) = check_tag(&tag) {
        errors.push(FieldError::new("tag", e));
    }
    let seed = match &v["seed"] {
        Value::Null => 0,
        x => x.as_u64().unwrap_or_else(|| {
            errors.push(FieldError::new("seed", "Give a whole number, 0 or more."));
            0
        }),
    };
    let k_bits = match &v["k_bits"] {
        Value::Null => 40,
        x => match x.as_u64() {
            Some(b) if (2..=62).contains(&b) => b as u32,
            _ => {
                errors.push(FieldError::new("k_bits", "Give a number from 2 to 62."));
                40
            }
        },
    };
    let exact_digits = v["exact_digits"].as_bool().unwrap_or(true);
    let mut size = SizeFields::default();
    if let Ok(any) = kt_core::kind::any_by_name(&kind) {
        if !any.devices().contains(&"gpu") && device == "gpu" {
            errors.push(FieldError::new("device", "This kind runs on the processor only. Choose Automatic or the processor."));
        }
        if digits > 0 {
            size = size_from_json(v, any, digits, &mut errors);
        }
        // A kind of a base b on the card: the level n from 11 to 23 and the start of the range of b inside the
        // card's limit at that n (the hunt checks the whole range again when it starts).
        if let (Some(bk), "gpu") = (any.base(), device.as_str()) {
            use kt_gpu::base::{card_limit, N_CARD_MAX, N_CARD_MIN};
            let m = bk.members()[0];
            match (size.n, card_limit(m, size.n.unwrap_or(0))) {
                _ if !any.devices().contains(&"gpu") => {}
                (None, _) => errors.push(FieldError::new(
                    "device",
                    format!("The graphics card needs the level n (from {N_CARD_MIN} to {N_CARD_MAX}) and a range of b, under More settings."),
                )),
                (Some(_), None) => errors.push(FieldError::new(
                    "device",
                    format!("The graphics card takes this form at n from {N_CARD_MIN} to {N_CARD_MAX}. Choose another n, Automatic or the processor."),
                )),
                (Some(n), Some(lim)) if size.b_lo.is_some_and(|lo| lo > lim) => errors.push(FieldError::new(
                    "device",
                    format!("At n = {n} the graphics card takes b up to {lim}. Choose a smaller b, Automatic or the processor."),
                )),
                _ => {}
            }
        }
        // A kind of the sparse or spiral family on the card (0.8.0): up to the general engine's largest number (the
        // hunt checks its window's numbers again when it starts).
        if (any.sparse().is_some() || any.spiral().is_some()) && device == "gpu" {
            let (_, most) = crate::front::general_card_bits();
            if digits > most {
                errors.push(FieldError::new(
                    "device",
                    format!("The graphics card takes this form up to about {most} digits. Choose fewer digits, Automatic or the processor."),
                ));
            }
        }
    }
    if errors.is_empty() {
        Ok(HuntForm { kind, digits, device, card, stop, tag, seed, k_bits, exact_digits, threads, size })
    } else {
        Err(errors)
    }
}

/// The device options: `--device` unless automatic, `--card` when not 0 and a card may be used, `--threads`.
fn device_args(device: &str, card: usize, threads: Option<usize>) -> Vec<String> {
    let mut a = Vec::new();
    if device != "auto" {
        a.extend(["--device".to_string(), device.to_string()]);
    }
    if device != "cpu" && card > 0 {
        a.extend(["--card".to_string(), card.to_string()]);
    }
    if let Some(t) = threads {
        a.extend(["--threads".to_string(), t.to_string()]);
    }
    a
}

/// The arguments of `kt` for the form (without `--progress json`): `hunt record --kind ... --tag ... --results ...`.
/// Options left at the program's own default are left out, except the seed, which is always shown.
pub fn hunt_args(f: &HuntForm, results: &Path) -> Vec<String> {
    let mut a: Vec<String> = ["hunt", "record", "--kind", &f.kind].iter().map(|s| s.to_string()).collect();
    let kind = kt_core::kind::any_by_name(&f.kind).ok();
    match kind {
        Some(k) => a.extend(size_args(k, f.digits, f.exact_digits, &f.size)),
        None => a.extend(["--digits".to_string(), f.digits.to_string()]),
    }
    a.extend(["--seed".to_string(), f.seed.to_string()]);
    // The bits of K: the kinds of K*2^m only.
    if f.k_bits != 40 && kind.is_some_and(|k| k.power2().is_some()) {
        a.extend(["--k-bits".to_string(), f.k_bits.to_string()]);
    }
    a.extend(device_args(&f.device, f.card, f.threads));
    a.extend(f.stop.args());
    a.extend(["--tag".to_string(), f.tag.clone(), "--results".to_string(), results.display().to_string()]);
    a
}

/// What may change when a hunt is continued (H4 of the design): the stop rules, the device and the threads.
#[derive(Clone, Debug, PartialEq)]
pub struct ContinueForm {
    pub device: String,
    pub card: usize,
    pub threads: Option<usize>,
    pub stop: StopRules,
}

pub fn continue_from_json(v: &Value) -> Result<ContinueForm, Vec<FieldError>> {
    let mut errors = Vec::new();
    let (device, card, threads) = device_fields(v, &mut errors);
    let stop = stop_rules(v, &mut errors);
    if errors.is_empty() {
        Ok(ContinueForm { device, card, threads, stop })
    } else {
        Err(errors)
    }
}

/// The options a continue replaces, each followed by its value.
const CHANGEABLE: [&str; 9] =
    ["--finds", "--twins", "--primes", "--minutes", "--max-tests", "--device", "--card", "--threads", "--progress"];

/// The arguments that continue a hunt from the arguments it was started with (the `command` of its first `started`
/// event, without the program's path): the same command, with the stop rules, the device and the threads of `c`
/// in place of the old ones and the results folder given.
pub fn continue_args(started: &[String], c: &ContinueForm, results: &Path) -> Vec<String> {
    let mut a = Vec::new();
    let mut i = 0;
    while i < started.len() {
        let s = &started[i];
        let name = s.split('=').next().unwrap_or(s);
        if CHANGEABLE.contains(&name) || name == "--results" {
            i += if s.contains('=') { 1 } else { 2 };
            continue;
        }
        a.push(s.clone());
        i += 1;
    }
    a.extend(device_args(&c.device, c.card, c.threads));
    a.extend(c.stop.args());
    a.extend(["--results".to_string(), results.display().to_string()]);
    a
}

/// The arguments that continue a record hunt made outside the window (no events file): built from the record's
/// settings. Only record hunts are taken. The range of K is the one the program works out again from the size and
/// the seed, unless the record's first window holds another number of odd K: the hunt was started with
/// `--k-count`, which is then given again (and `--next-window on` when the hunt has gone on to a next window, since
/// a given `--k-count` turns that off by default), so the program finds the same settings.
pub fn args_from_record(rec: &Value, c: &ContinueForm, results: &Path) -> Result<Vec<String>, String> {
    let s = &rec["settings"];
    if s["mode"] != "record" {
        return Err("This hunt was not started from this window. Continue it with its own command in a terminal.".into());
    }
    let tag = rec["tag"].as_str().ok_or("the record has no tag")?;
    let kind = s["kind"].as_str().unwrap_or("twin");
    let digits = s["digits"].as_u64().ok_or("the record has no size")?;
    if let Some(sk) = kt_core::kind::sparse::sparse_by_name(kind) {
        // A sparse kind: roof's level m (the record's n), and its size by digits or by the range given (digits 0).
        let mut a: Vec<String> = ["hunt", "record", "--kind", kind].iter().map(|x| x.to_string()).collect();
        if !sk.per_prime() {
            a.extend(["--m".to_string(), s["n"].as_u64().ok_or("the record has no level m")?.to_string()]);
        }
        if digits == 0 {
            let p = sk.param();
            for (key, opt) in [("range_lo", format!("--{p}-lo")), ("range_hi", format!("--{p}-hi"))] {
                a.extend([opt, s[key].as_u64().ok_or("the record has no range")?.to_string()]);
            }
        } else {
            a.extend(["--digits".to_string(), digits.to_string()]);
        }
        a.extend(["--seed".to_string(), s["seed"].as_u64().unwrap_or(0).to_string()]);
        if let Some(d) = s["depth"].as_str().filter(|d| *d != "auto") {
            a.extend(["--depth".to_string(), d.to_string()]);
        }
        a.extend(["--tag".to_string(), tag.to_string()]);
        return Ok(continue_args(&a, c, results));
    }
    if let Some(zk) = kt_core::kind::spiral::spiral_by_name(kind) {
        // A spiral kind: L (the record's n), the row b (its k) and j of gmult (its e), and the size by digits or by
        // the range of a given (digits 0). L and b are given even when the size rule chose them: the same plan.
        let mut a: Vec<String> = ["hunt", "record", "--kind", kind].iter().map(|x| x.to_string()).collect();
        a.extend(["--l".to_string(), s["n"].as_u64().ok_or("the record has no L")?.to_string()]);
        a.extend(["--b".to_string(), s["k"].as_str().ok_or("the record has no b")?.to_string()]);
        if zk.has_j() {
            a.extend(["--j".to_string(), s["e"].as_u64().ok_or("the record has no j")?.to_string()]);
        }
        if digits == 0 {
            for (key, opt) in [("range_lo", "--a-lo"), ("range_hi", "--a-hi")] {
                a.extend([opt.to_string(), s[key].as_u64().ok_or("the record has no range")?.to_string()]);
            }
        } else {
            a.extend(["--digits".to_string(), digits.to_string()]);
        }
        a.extend(["--seed".to_string(), s["seed"].as_u64().unwrap_or(0).to_string()]);
        if let Some(d) = s["depth"].as_str().filter(|d| *d != "auto") {
            a.extend(["--depth".to_string(), d.to_string()]);
        }
        a.extend(["--tag".to_string(), tag.to_string()]);
        return Ok(continue_args(&a, c, results));
    }
    if let (Some(n), Some(_)) = (s["n"].as_u64(), kt_core::kind::base::base_by_name(kind)) {
        // A kind of a base b: its level, and its size by digits or by the range of b given (digits 0).
        let mut a: Vec<String> = ["hunt", "record", "--kind", kind, "--n", &n.to_string()].iter().map(|x| x.to_string()).collect();
        if digits == 0 {
            for (key, opt) in [("range_lo", "--b-lo"), ("range_hi", "--b-hi")] {
                a.extend([opt.to_string(), s[key].as_u64().ok_or("the record has no range")?.to_string()]);
            }
        } else {
            a.extend(["--digits".to_string(), digits.to_string()]);
        }
        a.extend(["--seed".to_string(), s["seed"].as_u64().unwrap_or(0).to_string()]);
        if let Some(d) = s["depth"].as_str().filter(|d| *d != "auto") {
            a.extend(["--depth".to_string(), d.to_string()]);
        }
        a.extend(["--tag".to_string(), tag.to_string()]);
        return Ok(continue_args(&a, c, results));
    }
    let mut a: Vec<String> = ["hunt", "record", "--kind", kind, "--digits", &digits.to_string()].iter().map(|x| x.to_string()).collect();
    if s["exact_digits"].as_bool() == Some(true) {
        a.push("--exact-digits".into());
    }
    a.extend(["--seed".to_string(), s["seed"].as_u64().unwrap_or(0).to_string()]);
    if let Some(b) = s["k_bits"].as_u64().filter(|&b| b != 40) {
        a.extend(["--k-bits".to_string(), b.to_string()]);
    }
    if let Some(d) = s["depth"].as_str().filter(|d| *d != "auto") {
        a.extend(["--depth".to_string(), d.to_string()]);
    }
    if let (Some(lo), Some(hi)) = (s["range_lo"].as_u64(), s["range_hi"].as_u64()) {
        let count = hi.saturating_sub(lo) / 2;
        let k_bits = s["k_bits"].as_u64().unwrap_or(40) as u32;
        let kind_ref = kt_core::kind::by_name(kind)?;
        let target = kt_core::search::Target {
            mode: kt_core::search::ModeSpec::Record { k_bits, k_count: None, exact: s["exact_digits"].as_bool() == Some(true) },
            digits,
            seed: s["seed"].as_u64().unwrap_or(0),
        };
        let default = kt_core::search::plan_for(&target, kind_ref)?;
        if default.candidates != count {
            a.extend(["--k-count".to_string(), count.to_string()]);
            if rec["windows"].as_array().is_some_and(|w| !w.is_empty()) {
                a.extend(["--next-window".to_string(), "on".to_string()]);
            }
        }
    }
    a.extend(["--tag".to_string(), tag.to_string()]);
    Ok(continue_args(&a, c, results))
}

/// The command as typed in a terminal: `kt` and the arguments, each quoted where it holds a space or a character
/// a shell would read.
pub fn display_command(args: &[String]) -> String {
    let mut all = vec!["kt".to_string()];
    all.extend(args.iter().cloned());
    display_command_of(&all)
}

/// Any command as typed in a terminal: the program and its arguments, each quoted as [`display_command`] does.
pub fn display_command_of(words: &[String]) -> String {
    let quote = |s: &String| {
        if !s.is_empty() && s.chars().all(|c| c.is_ascii_alphanumeric() || "-_.,:/\\=+^".contains(c)) {
            s.clone()
        } else {
            format!("\"{}\"", s.replace('"', "\\\""))
        }
    };
    words.iter().map(quote).collect::<Vec<_>>().join(" ")
}

/// The arguments that run a paused hunt again exactly as its last session ran (the `command` of its last
/// `started` event, without the program's path): the same command, less `--progress` and with the results folder
/// given.
pub fn resume_args(started: &[String], results: &Path) -> Vec<String> {
    let mut a = Vec::new();
    let mut i = 0;
    while i < started.len() {
        let s = &started[i];
        let name = s.split('=').next().unwrap_or(s);
        if name == "--progress" || name == "--results" {
            i += if s.contains('=') { 1 } else { 2 };
            continue;
        }
        a.push(s.clone());
        i += 1;
    }
    a.extend(["--results".to_string(), results.display().to_string()]);
    a
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::path::PathBuf;

    fn form() -> Value {
        json!({ "kind": "twin", "digits": 10000, "device": "auto", "card": 0, "stop_minutes": 60, "stop_finds": 1,
                "tag": "twin-10000-a3f9", "seed": 48213, "k_bits": 40, "exact_digits": true, "threads": null })
    }

    fn strings(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn the_form_gives_the_command_of_the_design() {
        let f = form_from_json(&form()).unwrap();
        let a = hunt_args(&f, Path::new("res"));
        assert_eq!(
            a,
            strings(&["hunt", "record", "--kind", "twin", "--digits", "10000", "--exact-digits", "--seed", "48213", "--finds", "1", "--minutes", "60", "--tag", "twin-10000-a3f9", "--results", "res"])
        );
        assert_eq!(
            display_command(&a),
            "kt hunt record --kind twin --digits 10000 --exact-digits --seed 48213 --finds 1 --minutes 60 --tag twin-10000-a3f9 --results res"
        );
        // The command parses as `kt` parses it.
        let mut argv = vec!["kt".to_string()];
        argv.extend(a);
        assert!(<crate::Cli as clap::Parser>::try_parse_from(argv).is_ok());
    }

    #[test]
    fn stop_rules_device_and_other_settings() {
        let mut v = form();
        v["stop_minutes"] = Value::Null;
        v["stop_finds"] = Value::Null;
        v["device"] = json!("gpu");
        v["card"] = json!(1);
        v["threads"] = json!(6);
        v["k_bits"] = json!(44);
        v["exact_digits"] = json!(false);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("C:\\My results"));
        assert_eq!(
            a,
            strings(&["hunt", "record", "--kind", "twin", "--digits", "10000", "--seed", "48213", "--k-bits", "44", "--device", "gpu", "--card", "1", "--threads", "6", "--finds", "none", "--tag", "twin-10000-a3f9", "--results", "C:\\My results"])
        );
        assert!(display_command(&a).ends_with("--results \"C:\\My results\""), "{}", display_command(&a));
        // Only a time: no target, so the hunt runs until the time is up.
        assert_eq!(StopRules { minutes: Some(1.5), finds: None }.args(), strings(&["--minutes", "1.5"]));
        // The processor never gets a card number.
        assert_eq!(device_args("cpu", 2, None), strings(&["--device", "cpu"]));
    }

    #[test]
    fn wrong_fields_are_named() {
        let mut v = form();
        v["kind"] = json!("nosuchkind");
        v["digits"] = json!(1);
        v["tag"] = json!("a b");
        v["stop_minutes"] = json!(0);
        v["stop_finds"] = json!(0);
        v["device"] = json!("phone");
        let e = form_from_json(&v).unwrap_err();
        let fields: Vec<&str> = e.iter().map(|e| e.field).collect();
        assert_eq!(fields, ["kind", "digits", "device", "stop_minutes", "stop_finds", "tag"]);
        assert_eq!(e[5].message, TAG_RULE);
    }

    #[test]
    fn tag_rule() {
        for ok in ["twin-10000-a3f9", "a", "A_b.c-1"] {
            assert!(check_tag(ok).is_ok(), "{ok}");
        }
        for bad in ["", ".hidden", "a b", "a/b", "a\\b", "..", "é", &"a".repeat(81)] {
            assert!(check_tag(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn continue_keeps_the_hunt_and_replaces_what_may_change() {
        let started = strings(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--exact-digits", "--seed", "7", "--device", "cpu", "--finds", "none", "--tag", "r", "--results", "old", "--progress", "json"]);
        let c = ContinueForm { device: "auto".into(), card: 0, threads: Some(2), stop: StopRules { minutes: None, finds: Some(3) } };
        let a = continue_args(&started, &c, Path::new("new"));
        assert_eq!(
            a,
            strings(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--exact-digits", "--seed", "7", "--tag", "r", "--threads", "2", "--finds", "3", "--results", "new"])
        );
        // The `--option=value` form is replaced too.
        let a = continue_args(&strings(&["hunt", "record", "--digits=5", "--minutes=3", "--tag=x"]), &c, Path::new("n"));
        assert_eq!(a, strings(&["hunt", "record", "--digits=5", "--tag=x", "--threads", "2", "--finds", "3", "--results", "n"]));
    }

    #[test]
    fn resume_runs_the_last_session_again() {
        let started = strings(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--device", "cpu", "--finds", "none", "--minutes=5", "--tag", "r", "--results", "old", "--progress", "json"]);
        assert_eq!(
            resume_args(&started, Path::new("new")),
            strings(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--device", "cpu", "--finds", "none", "--minutes=5", "--tag", "r", "--results", "new"])
        );
        assert_eq!(display_command_of(&strings(&["py", "-3", "C:\\a b\\x.py"])), "py -3 \"C:\\a b\\x.py\"");
    }

    #[test]
    fn continue_from_a_record_made_outside_the_window() {
        let rec = json!({ "tag": "x", "settings": { "mode": "record", "kind": "chain3", "digits": 300, "k_bits": 40, "seed": 9,
                          "exact_digits": false, "depth": "100000" } });
        let c = ContinueForm { device: "cpu".into(), card: 0, threads: None, stop: StopRules::default() };
        let a = args_from_record(&rec, &c, &PathBuf::from("r")).unwrap();
        assert_eq!(
            a,
            strings(&["hunt", "record", "--kind", "chain3", "--digits", "300", "--seed", "9", "--depth", "100000", "--tag", "x", "--device", "cpu", "--finds", "none", "--results", "r"])
        );
        let fam = json!({ "tag": "f", "settings": { "mode": "family", "digits": 300 } });
        assert!(args_from_record(&fam, &c, Path::new("r")).is_err());
    }

    /// The arguments parse as `kt` parses them, and the record options give these (target, request) for the family.
    fn parsed(a: &[String]) -> crate::RecordArgs {
        let mut argv = vec!["kt".to_string()];
        argv.extend(a.iter().cloned());
        match <crate::Cli as clap::Parser>::try_parse_from(argv).unwrap().cmd {
            crate::Cmd::Hunt { mode: crate::HuntMode::Record { a, .. } } => a,
            _ => panic!("not a record hunt"),
        }
    }

    /// 0.4.0: the New hunt form of a kind of a base b: the digits, or under More settings the level n and a range of b
    /// (which then sets the size, so the digits are not given); no --exact-digits or --k-bits; the card refused; a
    /// range needs n, both ends and lo below hi; a size the kind cannot take is named on the digits.
    #[test]
    fn the_form_of_a_kind_of_a_base_b() {
        let mut v = form();
        v["kind"] = json!("gfermat");
        v["digits"] = json!(1000);
        v["k_bits"] = json!(44);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
        assert_eq!(
            a,
            strings(&["hunt", "record", "--kind", "gfermat", "--digits", "1000", "--seed", "48213", "--finds", "1", "--minutes", "60", "--tag", "twin-10000-a3f9", "--results", "r"])
        );
        let (t, spec) = crate::base_request(&kt_core::kind::base::GFERMAT, &parsed(&a)).unwrap();
        assert_eq!((t.digits, spec.n, spec.b_lo), (1000, None, None));
        v["n"] = json!(8);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
        assert_eq!(a[3..8], strings(&["gfermat", "--n", "8", "--digits", "1000"]));
        v["b_lo"] = json!(1000);
        v["b_hi"] = json!(3000);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
        assert_eq!(a[3..10], strings(&["gfermat", "--n", "8", "--b-lo", "1000", "--b-hi", "3000"]));
        assert!(!a.contains(&"--digits".to_string()));
        let (t, spec) = crate::base_request(&kt_core::kind::base::GFERMAT, &parsed(&a)).unwrap();
        assert_eq!((t.digits, spec.n, spec.b_lo, spec.b_hi), (0, Some(8), Some(1000), Some(3000)));
        let field = |v: &Value| form_from_json(v).unwrap_err().iter().map(|e| e.field).collect::<Vec<_>>();
        let mut w = v.clone();
        w["n"] = Value::Null;
        assert_eq!(field(&w), ["n"], "a range of b needs n");
        let mut w = v.clone();
        w["b_hi"] = Value::Null;
        assert_eq!(field(&w), ["b_hi"]);
        let mut w = v.clone();
        w["b_hi"] = json!(500);
        assert_eq!(field(&w), ["b_hi"]);
        let mut w = v.clone();
        w["n"] = json!(30);
        assert_eq!(field(&w), ["n"]);
        // The card: refused at n = 8 (it takes n from 11 to 23) and without n, taken at n = 12 with b inside its
        // limit (on two primes and on three), refused at n = 24; cyclo-minus taken at n = 12.
        let mut w = v.clone();
        w["device"] = json!("gpu");
        assert_eq!(field(&w), ["device"]);
        let mut w = v.clone();
        (w["device"], w["n"], w["b_lo"], w["b_hi"]) = (json!("gpu"), json!(12), json!(100_000), json!(101_000));
        let a = hunt_args(&form_from_json(&w).unwrap(), Path::new("r"));
        assert!(a.windows(2).any(|p| p == ["--device", "gpu"]), "{a:?}");
        // b = 50 million at n = 12: above the two-prime limit, on three primes.
        w["b_lo"] = json!(50_000_000);
        w["b_hi"] = json!(50_001_000);
        let a = hunt_args(&form_from_json(&w).unwrap(), Path::new("r"));
        assert!(a.windows(2).any(|p| p == ["--device", "gpu"]), "{a:?}");
        w["n"] = json!(24);
        assert_eq!(field(&w), ["device"], "above the card's levels");
        let mut w = form();
        (w["kind"], w["device"], w["digits"]) = (json!("gfermat"), json!("gpu"), json!(1000));
        assert_eq!(field(&w), ["device"], "no level n given");
        // cyclo-minus: taken as the other kinds of a base b (its card test since the −1 member's fold).
        w["kind"] = json!("cyclo-minus");
        (w["n"], w["b_lo"], w["b_hi"]) = (json!(12), json!(1000), json!(2000));
        let a = hunt_args(&form_from_json(&w).unwrap(), Path::new("r"));
        assert!(a.windows(2).any(|p| p == ["--device", "gpu"]), "{a:?}");
        // 3 digits at n = 8: no b gives it.
        let mut w = form();
        w["kind"] = json!("cyclo");
        w["digits"] = json!(3);
        w["n"] = json!(8);
        let e = form_from_json(&w).unwrap_err();
        assert_eq!(e[0].field, "digits");
        assert!(e[0].message.contains("no b"), "{e:?}");
    }

    /// 0.8.0 review: a kind of the sparse or spiral family on the card is taken up to the general engine's largest
    /// number and refused above it on the device field, with the words of the window; Automatic is not refused.
    #[test]
    fn the_card_for_the_sparse_and_spiral_kinds() {
        let (_, most) = crate::front::general_card_bits();
        for kind in ["roof", "gm-norm", "em-norm", "gspiral", "espiral"] {
            let mut w = form();
            (w["kind"], w["device"], w["digits"]) = (json!(kind), json!("gpu"), json!(300));
            let a = hunt_args(&form_from_json(&w).unwrap(), Path::new("r"));
            assert!(a.windows(2).any(|p| p == ["--device", "gpu"]), "{kind}: {a:?}");
            w["digits"] = json!(most + 1);
            let e = form_from_json(&w).unwrap_err();
            let card = e.iter().find(|x| x.field == "device").unwrap_or_else(|| panic!("{kind}: {e:?}"));
            assert_eq!(
                card.message,
                format!("The graphics card takes this form up to about {most} digits. Choose fewer digits, Automatic or the processor."),
                "{kind}"
            );
            w["device"] = json!("auto");
            assert!(form_from_json(&w).err().is_none_or(|e| e.iter().all(|x| x.field != "device")), "{kind}");
        }
    }

    /// 0.4.0: the New hunt form of the sparse kinds: roof by digits, or with m and a range of k; gm-norm and em-norm
    /// by digits, or with a range of p. --exact-digits, which these kinds refuse, is never given.
    #[test]
    fn the_form_of_the_sparse_kinds() {
        let mut v = form();
        v["kind"] = json!("roof");
        v["digits"] = json!(300);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
        assert_eq!(a[..6], strings(&["hunt", "record", "--kind", "roof", "--digits", "300"]));
        assert!(!a.contains(&"--exact-digits".to_string()));
        let (t, spec) = crate::sparse_request(&kt_core::kind::sparse::ROOF, &parsed(&a)).unwrap();
        assert_eq!((t.digits, spec.m), (300, None));
        v["m"] = json!(500);
        v["k_lo"] = json!(3);
        v["k_hi"] = json!(3000);
        let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
        assert_eq!(a[3..10], strings(&["roof", "--m", "500", "--k-lo", "3", "--k-hi", "3000"]));
        let (t, spec) = crate::sparse_request(&kt_core::kind::sparse::ROOF, &parsed(&a)).unwrap();
        assert_eq!((t.digits, spec.m, spec.lo, spec.hi), (0, Some(500), Some(3), Some(3000)));
        let mut w = v.clone();
        w["m"] = Value::Null;
        assert_eq!(form_from_json(&w).unwrap_err()[0].field, "m", "a range of k needs m");
        for kind in ["gm-norm", "em-norm"] {
            let mut v = form();
            v["kind"] = json!(kind);
            v["digits"] = json!(200);
            v["m"] = json!(9);
            let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
            assert_eq!(a[3..6], strings(&[kind, "--digits", "200"]), "m is not a field of {kind}");
            let sk = kt_core::kind::sparse::sparse_by_name(kind).unwrap();
            assert_eq!(crate::sparse_request(sk, &parsed(&a)).unwrap().0.digits, 200);
            v["p_lo"] = json!(1000);
            v["p_hi"] = json!(2000);
            let a = hunt_args(&form_from_json(&v).unwrap(), Path::new("r"));
            assert_eq!(a[3..8], strings(&[kind, "--p-lo", "1000", "--p-hi", "2000"]));
            let (_, spec) = crate::sparse_request(sk, &parsed(&a)).unwrap();
            assert_eq!((spec.lo, spec.hi), (Some(1000), Some(2000)));
            v["p_hi"] = json!(999);
            assert_eq!(form_from_json(&v).unwrap_err()[0].field, "p_hi");
        }
    }

    /// 0.4.0: a hunt of the base or the sparse family made in a terminal is continued from its record with the same
    /// size: its level and digits, or its level and range.
    #[test]
    fn continue_a_record_of_the_base_and_sparse_families() {
        let c = ContinueForm { device: "cpu".into(), card: 0, threads: None, stop: StopRules::default() };
        let rec = |kind: &str, digits: u64, n: Option<u32>, lo: u64, hi: u64| {
            json!({ "tag": "x", "settings": { "mode": "record", "kind": kind, "digits": digits, "n": n, "seed": 9,
                    "depth": "auto", "range_lo": lo, "range_hi": hi } })
        };
        let a = args_from_record(&rec("roof", 300, Some(498), 3000, 6000), &c, Path::new("r")).unwrap();
        assert_eq!(a[..8], strings(&["hunt", "record", "--kind", "roof", "--m", "498", "--digits", "300"]));
        let (t, spec) = crate::sparse_request(&kt_core::kind::sparse::ROOF, &parsed(&a)).unwrap();
        assert_eq!((t.digits, t.seed, spec.m), (300, 9, Some(498)));
        let a = args_from_record(&rec("roof", 0, Some(500), 3, 3000), &c, Path::new("r")).unwrap();
        assert_eq!(a[..10], strings(&["hunt", "record", "--kind", "roof", "--m", "500", "--k-lo", "3", "--k-hi", "3000"]));
        let a = args_from_record(&rec("gm-norm", 0, None, 1001, 2000), &c, Path::new("r")).unwrap();
        assert_eq!(a[..8], strings(&["hunt", "record", "--kind", "gm-norm", "--p-lo", "1001", "--p-hi", "2000"]));
        let a = args_from_record(&rec("em-norm", 200, None, 401, 450), &c, Path::new("r")).unwrap();
        assert_eq!(a[..6], strings(&["hunt", "record", "--kind", "em-norm", "--digits", "200"]));
        assert!(a.ends_with(&strings(&["--tag", "x", "--device", "cpu", "--finds", "none", "--results", "r"])), "{a:?}");
        assert!(crate::sparse_request(&kt_core::kind::sparse::EM_NORM, &parsed(&a)).is_ok());
        let a = args_from_record(&rec("cyclo", 0, Some(8), 1000, 3000), &c, Path::new("r")).unwrap();
        assert_eq!(a[..10], strings(&["hunt", "record", "--kind", "cyclo", "--n", "8", "--b-lo", "1000", "--b-hi", "3000"]));
    }

    /// 0.3.0: a hunt started in a terminal with `--k-count` is continued with the same `--k-count` (the record's
    /// first window holds that many odd K), and with `--next-window on` once it has gone on to a next window; a
    /// record whose range is the program's own gets neither. Each set of arguments is checked against the program's
    /// plan: the range of K it gives is the record's.
    #[test]
    fn continue_a_record_made_with_k_count() {
        let c = ContinueForm { device: "cpu".into(), card: 0, threads: None, stop: StopRules::default() };
        let range = |count: Option<u64>| {
            let t = kt_core::search::Target {
                mode: kt_core::search::ModeSpec::Record { k_bits: 40, k_count: count, exact: false },
                digits: 300,
                seed: 9,
            };
            let p = kt_core::search::plan_for(&t, kt_core::kind::by_name("sophie").unwrap()).unwrap();
            (p.lo, p.hi)
        };
        let rec = |(lo, hi): (u64, u64), windows: Value| {
            json!({ "tag": "x", "windows": windows, "settings": { "mode": "record", "kind": "sophie", "digits": 300, "k_bits": 40,
                    "seed": 9, "exact_digits": false, "depth": "auto", "range_lo": lo, "range_hi": hi } })
        };
        let given = args_from_record(&rec(range(Some(5000)), json!(null)), &c, Path::new("r")).unwrap();
        let at = given.iter().position(|a| a == "--k-count").expect("--k-count given again");
        assert_eq!(given[at + 1], "5000");
        assert!(!given.contains(&"--next-window".to_string()));
        let on = args_from_record(&rec(range(Some(5000)), json!([{ "window": 1 }])), &c, Path::new("r")).unwrap();
        let at = on.iter().position(|a| a == "--next-window").expect("--next-window on");
        assert_eq!(on[at + 1], "on");
        let own = args_from_record(&rec(range(None), json!(null)), &c, Path::new("r")).unwrap();
        assert!(!own.contains(&"--k-count".to_string()) && !own.contains(&"--next-window".to_string()), "{own:?}");
    }
}
