//! The rates the window has measured on this computer (the front end's rate file, `rates.json` in its settings
//! folder): tests per second by device, the form of the kind's first number ([`rate_key`]) and size. The estimate panel uses the
//! rate measured at the size asked for; else one measured at another size on the same device, scaled by how the
//! time of one test grows (about as digits² × log digits); else it says "not measured yet". It never uses a rate
//! from another computer. A hunt that has ended also leaves its rate there ([`learned_rate`]), once per session, so
//! the panel has a measured rate after any hunt on this computer.

use serde_json::{json, Value};
use std::path::Path;

/// One measured rate.
#[derive(Clone, Debug, PartialEq)]
pub struct Rate {
    /// `cpu` or `gpu`.
    pub device: String,
    /// The form of the kind's first number ([`rate_key`]): `-1` or `+1` for the kinds of K*2^m (the field's name and
    /// these values are those of the rate files of 0.3.0), the first number's label for the other families.
    pub sign: String,
    pub digits: u64,
    /// Tests per second.
    pub rate: f64,
    /// The day of the measurement, `YYYY-MM-DD`.
    pub date: String,
}

/// The rate to use for an estimate, and where it came from.
#[derive(Clone, Debug, PartialEq)]
pub struct Basis {
    pub device: String,
    /// Tests per second at the size asked for.
    pub rate: f64,
    /// The size it was measured at.
    pub measured_digits: u64,
    pub date: String,
    /// True when measured at the size asked for; false when scaled from another size.
    pub exact: bool,
}

/// The key of a kind's rates: the test a hunt makes of every candidate is that of the kind's first number, so kinds
/// whose first number has the same form share their rates. For the kinds of K*2^m the sign of K*2^m -/+ 1 (`-1`,
/// `+1`); for the base family the first member's label (cyclo tests b^(2^n)-b^(2^(n-1))+1 first, as cyclo-plus);
/// for the sparse and spiral families the kind's label.
pub fn rate_key(kind: kt_core::kind::AnyKind) -> String {
    match kind.power2() {
        Some(k) if k.members()[0].is_minus() => "-1".into(),
        Some(_) => "+1".into(),
        None => kind.labels()[0].clone(),
    }
}

/// A rate measured at `from` digits, scaled to `to` digits: the time of one test grows about as d² · ln d.
pub fn scale(rate: f64, from: u64, to: u64) -> f64 {
    if from == to {
        return rate;
    }
    let cost = |d: u64| {
        let d = d.max(3) as f64;
        d * d * d.ln()
    };
    rate * cost(from) / cost(to)
}

/// The rate for `device` (`auto`, `cpu` or `gpu`) at `digits` for a kind whose first number has the sign `sign`:
/// the one measured at this size, else the nearest size on the same device, scaled. `auto` looks at the card only
/// when `card_takes` (the size is inside the card's table), prefers a rate measured at this size to a scaled one,
/// and takes the faster device.
pub fn pick(rates: &[Rate], device: &str, sign: &str, digits: u64, card_takes: bool) -> Option<Basis> {
    let devices: &[&str] = match device {
        "auto" if card_takes => &["cpu", "gpu"],
        "auto" => &["cpu"],
        "cpu" => &["cpu"],
        _ => &["gpu"],
    };
    devices
        .iter()
        .filter_map(|&dev| {
            let mine = rates.iter().filter(|r| r.device == dev && r.sign == sign && r.rate > 0.0);
            let near = mine.min_by(|a, b| {
                let dist = |r: &Rate| ((r.digits.max(1) as f64) / (digits.max(1) as f64)).ln().abs();
                dist(a).total_cmp(&dist(b)).then(b.date.cmp(&a.date))
            })?;
            Some(Basis {
                device: dev.to_string(),
                rate: scale(near.rate, near.digits, digits),
                measured_digits: near.digits,
                date: near.date.clone(),
                exact: near.digits == digits,
            })
        })
        .max_by(|a, b| a.exact.cmp(&b.exact).then(a.rate.total_cmp(&b.rate)))
}

/// Automatic for the kinds of the base, sparse and spiral families from stored rates, as `kt hunt --device auto`
/// decides it ([`kt_core::autodevice::decide`]): each device's rate at the nearest stored size, scaled; the card only
/// where `card_takes`; the card taken at 90% of the processor's rate or more, and not tried where the hunt's time cap
/// (`seconds`) is too little work. One device alone where only its rate is stored.
pub fn pick_decided(rates: &[Rate], sign: &str, digits: u64, card_takes: bool, seconds: Option<f64>) -> Option<Basis> {
    use kt_core::autodevice::{decide, CardOffer, CpuRate, Work};
    let cpu = pick(rates, "cpu", sign, digits, false);
    let gpu = if card_takes { pick(rates, "gpu", sign, digits, true) } else { None };
    match (cpu, gpu) {
        (Some(c), Some(g)) => {
            let offer = CardOffer::Measured { name: String::new(), tests_per_second: g.rate, whole: true };
            let d = decide(&offer, Some(&CpuRate::measured(c.rate)), Work { tests: None, seconds });
            Some(if d.card() { g } else { c })
        }
        (c, g) => c.or(g),
    }
}

/// The rates with `r` in place of an older one of the same device, sign and size.
pub fn put(rates: &mut Vec<Rate>, r: Rate) {
    rates.retain(|x| !(x.device == r.device && x.sign == r.sign && x.digits == r.digits));
    rates.push(r);
}

/// The rate file read; an absent or unreadable file gives no rates.
pub fn load(path: &Path) -> Vec<Rate> {
    let Ok(text) = std::fs::read_to_string(path) else { return Vec::new() };
    let Ok(v) = serde_json::from_str::<Value>(&text) else { return Vec::new() };
    v["rates"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|r| {
                    Some(Rate {
                        device: r["device"].as_str()?.to_string(),
                        sign: r["sign"].as_str()?.to_string(),
                        digits: r["digits"].as_u64()?,
                        rate: r["rate"].as_f64()?,
                        date: r["date"].as_str().unwrap_or("").to_string(),
                    })
                })
                .collect()
        })
        .unwrap_or_default()
}

/// The hunt sessions whose rate is in the file (see [`learn`]); an absent or unreadable file gives none.
fn learned(path: &Path) -> Vec<String> {
    let v: Value = std::fs::read_to_string(path).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null);
    v["learned"].as_array().map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect()).unwrap_or_default()
}

/// The rate file written (through a temporary file and a rename, so a reader never sees half of it). The list of
/// hunt sessions already learned is kept.
pub fn save(path: &Path, rates: &[Rate]) -> Result<(), String> {
    write(path, rates, &learned(path))
}

/// The rate of a hunt that has ended, as the estimate panel uses it: (the key of its last session, the rate). The
/// tests of the first member over the seconds of testing, all sessions, at the record's size and on its device.
/// None when the hunt is too short to say (under 20 tests or 1 s of testing), when its sessions ran on more than one
/// device, when a processor session used fewer than `all_threads` threads (the panel's rates are for the whole
/// processor), or when it was sized by a range and not by digits (its record's digits are 0). `date` is the day it is learned on.
pub fn learned_rate(rec: &kt_core::search::HuntRecord, all_threads: usize, date: &str) -> Option<(String, Rate)> {
    let last = rec.sessions.last()?;
    let device = if last.device == "gpu" { "gpu" } else { "cpu" };
    let same = rec.sessions.iter().all(|s| (s.device == "gpu") == (device == "gpu") && (device == "gpu" || s.threads >= all_threads));
    let tests = rec.first_tests();
    if !same || tests < 20 || rec.test_seconds < 1.0 || rec.settings.digits == 0 {
        return None;
    }
    let kind = kt_core::kind::any_by_name(rec.settings.kind.as_deref().unwrap_or("twin")).ok()?;
    let sign = rate_key(kind);
    let key = format!("{} {} {}", rec.tag, last.started_utc, tests);
    let rate = Rate { device: device.into(), sign, digits: rec.settings.digits, rate: tests as f64 / rec.test_seconds, date: date.into() };
    Some((key, rate))
}

/// A hunt's rate put in the file, unless the session `key` was learned before (a later measurement then keeps its
/// place). True when the file changed.
pub fn learn(path: &Path, key: &str, r: Rate) -> Result<bool, String> {
    let mut keys = learned(path);
    if keys.iter().any(|k| k == key) {
        return Ok(false);
    }
    let mut all = load(path);
    put(&mut all, r);
    keys.push(key.to_string());
    write(path, &all, &keys).map(|()| true)
}

fn write(path: &Path, rates: &[Rate], learned: &[String]) -> Result<(), String> {
    let v = json!({
        "v": 1,
        "rates": rates.iter().map(|r| json!({ "device": r.device, "sign": r.sign, "digits": r.digits, "rate": r.rate, "date": r.date })).collect::<Vec<_>>(),
        "learned": learned,
    });
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    }
    let tmp = path.with_extension("json.tmp");
    std::fs::write(&tmp, serde_json::to_string_pretty(&v).unwrap_or_default()).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(device: &str, sign: &str, digits: u64, rate: f64) -> Rate {
        Rate { device: device.into(), sign: sign.into(), digits, rate, date: "2026-12-10".into() }
    }

    /// 0.8.0: Automatic for the newer kinds with stored rates decides as a hunt does
    /// ([`kt_core::autodevice::decide`]): the card within 10% of the processor is taken, past it the processor; a
    /// short time cap is too little work to try the card; one device alone where only it is stored.
    #[test]
    fn automatic_for_the_newer_kinds_decides_as_a_hunt() {
        let both = |cpu: f64, gpu: f64| vec![r("cpu", "N", 1000, cpu), r("gpu", "N", 1000, gpu)];
        let dev = |rs: &[Rate], secs: Option<f64>| pick_decided(rs, "N", 1000, true, secs).map(|b| b.device);
        assert_eq!(dev(&both(100.0, 95.0), None).as_deref(), Some("gpu"), "close: the card");
        assert_eq!(dev(&both(100.0, 80.0), None).as_deref(), Some("cpu"));
        assert_eq!(dev(&both(100.0, 1000.0), Some(5.0)).as_deref(), Some("cpu"), "tiny: the processor");
        assert_eq!(dev(&both(100.0, 1000.0), Some(3600.0)).as_deref(), Some("gpu"));
        assert_eq!(dev(&[r("gpu", "N", 1000, 5.0)], None).as_deref(), Some("gpu"));
        assert_eq!(dev(&[r("cpu", "N", 1000, 5.0)], None).as_deref(), Some("cpu"));
        assert_eq!(pick_decided(&both(100.0, 1000.0), "N", 1000, false, None).map(|b| b.device).as_deref(), Some("cpu"), "the card does not take the size");
        assert!(pick_decided(&[], "N", 1000, true, None).is_none());
    }

    #[test]
    fn scaling_follows_the_cost_of_one_test() {
        assert_eq!(scale(10.0, 1000, 1000), 10.0);
        let s = scale(100.0, 1000, 10_000);
        let want = 100.0 * (1e6 * 1000f64.ln()) / (1e8 * 10_000f64.ln());
        assert!((s - want).abs() < 1e-12, "{s} {want}");
        assert!(scale(1.0, 10_000, 1000) > 100.0);
    }

    #[test]
    fn picks_the_exact_size_else_the_nearest_scaled_else_nothing() {
        let rates = vec![r("cpu", "-1", 1000, 50.0), r("cpu", "-1", 20_000, 0.5), r("gpu", "-1", 10_000, 30.0), r("cpu", "+1", 1000, 40.0)];
        let b = pick(&rates, "cpu", "-1", 1000, true).unwrap();
        assert_eq!((b.exact, b.rate, b.measured_digits), (true, 50.0, 1000));
        let b = pick(&rates, "cpu", "-1", 15_000, true).unwrap();
        assert_eq!((b.exact, b.measured_digits), (false, 20_000));
        assert!((b.rate - scale(0.5, 20_000, 15_000)).abs() < 1e-12);
        // Automatic: the faster device at the size; one measured at the size before one scaled; the card only
        // where it takes the size.
        let b = pick(&rates, "auto", "-1", 10_000, true).unwrap();
        assert_eq!((b.device.as_str(), b.exact), ("gpu", true));
        let b = pick(&rates, "auto", "-1", 1000, true).unwrap();
        assert_eq!((b.device.as_str(), b.exact), ("cpu", true), "{b:?}");
        let b = pick(&rates, "auto", "-1", 2000, false).unwrap();
        assert_eq!(b.device, "cpu", "{b:?}");
        let b = pick(&rates, "auto", "-1", 12_000, true).unwrap();
        assert_eq!(b.device, "gpu", "{b:?}");
        // Another sign, or another device, is not used.
        assert_eq!(pick(&rates, "gpu", "+1", 1000, true), None);
        assert_eq!(pick(&[], "auto", "-1", 1000, true), None);
    }

    #[test]
    fn the_file_round_trips_and_a_new_rate_replaces_the_old() {
        let dir = std::env::temp_dir().join(format!("kt_gui_rates_{}", std::process::id()));
        let path = dir.join("rates.json");
        assert!(load(&path).is_empty());
        let mut rates = vec![r("cpu", "-1", 1000, 50.0)];
        put(&mut rates, r("cpu", "-1", 1000, 60.0));
        put(&mut rates, r("gpu", "-1", 1000, 70.0));
        assert_eq!(rates.len(), 2);
        save(&path, &rates).unwrap();
        assert_eq!(load(&path), rates);
        std::fs::write(&path, "not json").unwrap();
        assert!(load(&path).is_empty());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// 0.3.0: a hunt that has ended leaves its rate (first-member tests over test seconds, on its device, at its
    /// size and sign) once per session; a measurement made later keeps its place; short hunts, hunts on fewer
    /// threads than the processor has and hunts on two devices leave none.
    #[test]
    fn an_ended_hunt_leaves_its_rate_once() {
        let dir = std::env::temp_dir().join(format!("kt_gui_learn_{}", std::process::id()));
        let path = dir.join("rates.json");
        let mut rec: kt_core::search::HuntRecord = serde_json::from_value(json!({
            "candidates": 100, "depth": 100000, "depth_rule": "fixed", "device": null, "expected_tests_per_twin": 30.0,
            "fermat_prp": 2, "fermat_pseudoprimes": 0, "fft_fallbacks": 0, "format": "kt-hunt-1", "gerbicz_checks": 93,
            "gerbicz_failures": 0, "k_label": null, "max_fft_error": 0.0, "minus_primes": 2, "next_index": 93,
            "pair_digits": [300, 300], "plus_checks": 0, "plus_disagreements": 0, "rejected": [],
            "sessions": [{ "batch": 8, "device": "cpu", "seconds": 5.0, "simd": "avx2", "spot_check": 0,
                           "started_utc": "2026-12-10T10:00:00Z", "stop": "target", "tests_minus": 93, "threads": 8 }],
            "settings": { "chain": "checked", "depth": "100000", "digits": 300, "e": null, "exact_digits": false, "k": null,
                          "k_bits": 40, "kind": "riesel", "m": 954, "mode": "record", "range_hi": 3, "range_lo": 1,
                          "reduce": "auto", "reduce_resolved": "vfft", "seed": 3 },
            "sieve_file": "sieve/r.sieve", "sieve_seconds": 0.1, "sieve_stages": [], "spot_checks": 0, "spot_disagreements": 0,
            "status": "finished", "survivors": 100, "t_test": 0.001, "t_test_samples": [], "tag": "r", "test_seconds": 2.0,
            "tests_minus": 93, "tests_plus": 0, "threads": 8, "total_seconds": 5.0, "trial": null, "twins": [], "twins_target": 2 }))
        .unwrap();
        let (key, rate) = learned_rate(&rec, 8, "2026-12-10").unwrap();
        assert_eq!((rate.device.as_str(), rate.sign.as_str(), rate.digits, rate.rate), ("cpu", "-1", 300, 46.5));
        assert!(learned_rate(&rec, 12, "2026-12-10").is_none(), "fewer threads than the processor has");
        assert!(learn(&path, &key, rate.clone()).unwrap());
        assert_eq!(pick(&load(&path), "cpu", "-1", 300, false).map(|b| b.rate), Some(46.5));
        // A measurement after it replaces it, and the same session is not learned again.
        let mut all = load(&path);
        put(&mut all, r("cpu", "-1", 300, 50.0));
        save(&path, &all).unwrap();
        assert!(!learn(&path, &key, rate).unwrap());
        assert_eq!(pick(&load(&path), "cpu", "-1", 300, false).map(|b| b.rate), Some(50.0));
        rec.test_seconds = 0.5;
        assert!(learned_rate(&rec, 8, "2026-12-10").is_none(), "too short");
        rec.test_seconds = 2.0;
        rec.sessions.push(rec.sessions[0].clone());
        rec.sessions[1].device = "gpu".into();
        assert!(learned_rate(&rec, 8, "2026-12-10").is_none(), "two devices");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// 0.4.0: the kinds of a base b and the sparse kinds have rates in the file too, kept by the first number's form
    /// (the kinds whose first number is the same share it; the signs of K*2^m keep their keys), and a hunt of theirs
    /// that has ended leaves its rate; one sized by a range (digits 0) leaves none.
    #[test]
    fn every_family_has_its_rates() {
        let key = |name: &str| rate_key(kt_core::kind::any_by_name(name).unwrap());
        assert_eq!((key("twin"), key("riesel"), key("proth"), key("cunningham2")), ("-1".into(), "-1".into(), "+1".into(), "+1".into()));
        assert_eq!(key("gfermat"), "b^(2^n)+1");
        assert_eq!(key("cyclo-plus"), key("cyclo"), "cyclo tests b^(2^n)-b^(2^(n-1))+1 first, as cyclo-plus");
        assert_ne!(key("cyclo-minus"), key("cyclo-plus"));
        assert_eq!((key("roof"), key("gm-norm"), key("em-norm")), ("2^(2m)-k*2^m+1".into(), "2^p+/-2^((p+1)/2)+1".into(), "3^p+/-3^((p+1)/2)+1".into()));
        let rec = |kind: &str, digits: u64| -> kt_core::search::HuntRecord {
            serde_json::from_value(crate::gui::finds::tests::record("g", kind, vec![]))
                .map(|mut r: kt_core::search::HuntRecord| {
                    r.settings.digits = digits;
                    r
                })
                .unwrap()
        };
        let (_, r) = learned_rate(&rec("gfermat", 300), 8, "2026-12-10").unwrap();
        assert_eq!((r.device.as_str(), r.sign.as_str(), r.digits, r.rate), ("cpu", "b^(2^n)+1", 300, 46.5));
        let (_, r) = learned_rate(&rec("em-norm", 300), 8, "2026-12-10").unwrap();
        assert_eq!(r.sign, "3^p+/-3^((p+1)/2)+1");
        assert!(learned_rate(&rec("roof", 0), 8, "2026-12-10").is_none(), "a hunt sized by a range of k");
        let rates = vec![r];
        assert!(pick(&rates, "cpu", "3^p+/-3^((p+1)/2)+1", 300, false).is_some());
        assert!(pick(&rates, "cpu", "-1", 300, false).is_none(), "a rate of em-norm is not one of K*2^m - 1");
    }
}
