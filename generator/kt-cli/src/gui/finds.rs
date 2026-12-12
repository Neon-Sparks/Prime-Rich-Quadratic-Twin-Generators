//! The finds of the window: every find of a hunt or of the whole results folder with its members, date and
//! certificate; the certificate's text, read only from the `certs` folder of the results folder; the re-checks of
//! "Check again" (the program's own, `kt recheck`, and the separate checker `recheck_cert.py` when Python 3 is
//! present, with GMP when gmpy2 is installed); and the plain report text of a find.

use serde_json::{json, Value};
use std::path::{Component, Path, PathBuf};
use std::process::{Command, Stdio};

/// An error for the page: (HTTP status, code, message).
pub type Refused = (u16, &'static str, String);

/// The largest certificate file read (certificates are a few hundred bytes).
const MAX_CERT: u64 = 1 << 20;

/// The certificate a record names (`certs/<name>.cert`, relative to the results folder), as a path that is checked
/// to lie in the results folder's `certs` folder: no absolute path, drive or `..`, the first part `certs`, the
/// extension `.cert`, and after links and short names are resolved still inside that folder. Anything else is
/// refused, so a record that was edited by hand cannot make the window read another file.
pub fn cert_file(results: &Path, rel: &str) -> Result<PathBuf, Refused> {
    let refuse = |why: &str| (403, "outside", format!("The certificate {rel} is not in the folder certs of the results folder ({why}); it is not read."));
    let p = Path::new(rel);
    let parts: Vec<Component> = p.components().collect();
    if parts.len() < 2 || !parts.iter().all(|c| matches!(c, Component::Normal(_))) {
        return Err(refuse("only a name inside certs is taken"));
    }
    if parts[0].as_os_str() != "certs" {
        return Err(refuse("it does not start with certs"));
    }
    if p.extension().is_none_or(|e| e != "cert") {
        return Err(refuse("it is not a .cert file"));
    }
    let base = results.join("certs").canonicalize().map_err(|_| (404, "not_found", "The results folder has no folder certs.".to_string()))?;
    let full = results.join(p).canonicalize().map_err(|_| (404, "not_found", format!("The certificate {rel} is not there any more.")))?;
    if !full.starts_with(&base) {
        return Err(refuse("a link leads out of it"));
    }
    if !full.is_file() {
        return Err(refuse("it is not a file"));
    }
    Ok(full)
}

/// The text of a certificate checked by [`cert_file`] (at most 1 MB).
pub fn cert_text(path: &Path) -> Result<String, Refused> {
    let len = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    if len > MAX_CERT {
        return Err((413, "too_large", "The certificate is larger than 1 MB; it is not shown.".into()));
    }
    std::fs::read_to_string(path).map_err(|e| (500, "other", format!("{}: {e}", path.display())))
}

/// The value of `key = value` in a certificate's text.
pub fn cert_value<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    text.lines().find_map(|l| l.trim().strip_prefix(key)?.strip_prefix(" = "))
}

/// The finds of a hunt's record: (its kind, the finds). Each find has its position `n` in the record, the hunt's
/// `tag`, the kind and its plain name, the find as text, the digits, each member (expression, digits, proof), the
/// certificate's name and, read from the certificate when it is in place, the date it was found and the program
/// that found it.
pub fn finds_of(results: &Path, tag: &str) -> Result<(String, Vec<Value>), Refused> {
    let rec = kt_core::search::read_record(&results.join(format!("{tag}.json"))).map_err(|e| (404, "not_found", e))?;
    let kind = rec.kind_name().to_string();
    let plain = kt_core::kind::any_by_name(&kind).map(|k| k.plain_name()).unwrap_or("");
    let mut out = Vec::new();
    for (n, t) in rec.twins.iter().enumerate() {
        let mut f = if let Some(bk) = kt_core::kind::base::base_by_name(&kind) {
            // A kind of a base b: k holds b and m holds n of a find.
            let Ok(b) = t.k.parse::<u64>() else { continue };
            json!({
                "b": b, "n_level": t.m,
                "text": bk.find_text(b, t.m),
                "members": bk.members().iter().map(|mb| json!({
                    "label": mb.label(),
                    "text": mb.text(b, t.m),
                    "digits": kt_core::kind::base::digits_of(&mb.value(b, t.m)),
                    "proof": mb.proof_name(),
                })).collect::<Vec<_>>(),
            })
        } else if let Some(sk) = kt_core::kind::sparse::sparse_by_name(&kind) {
            // A kind of the sparse family: k holds the candidate (k of the roof, p of the norms) and m the roof's
            // level m (for the norms, p again).
            let Ok(c) = t.k.parse::<u64>() else { continue };
            let level = if sk.per_prime() { 0 } else { t.m };
            if sk.check(level, c).is_err() {
                continue;
            }
            let text = sk.text(level, c);
            let mut f = json!({
                "text": text,
                "members": [json!({ "label": sk.member_label(c), "text": text, "digits": sk.digits(level, c), "proof": sk.proof_name() })],
            });
            if sk.per_prime() {
                f["p"] = json!(c);
            } else {
                f["k"] = json!(t.k);
                f["m"] = json!(t.m);
            }
            f
        } else if let Some(zk) = kt_core::kind::spiral::spiral_by_name(&kind) {
            // A kind of the spiral family: k holds a, m holds L, c holds b; j is the hunt's (settings.e).
            let (Ok(a), Some(b)) = (t.k.parse::<i64>(), t.c) else { continue };
            let p = kt_core::kind::spiral::SpiralParams { l: t.m, a, b: b as i64, j: rec.settings.e.unwrap_or(0) };
            if zk.check(&p).is_err() {
                continue;
            }
            let text = zk.text(&p);
            json!({
                "a": a, "b": b, "L": t.m, "j": zk.has_j().then_some(p.j),
                "text": text,
                "members": [json!({ "label": zk.label(), "text": text, "digits": t.digits, "proof": zk.proof_name() })],
            })
        } else {
            let Ok(pk) = kt_core::kind::by_name(&kind) else { return Err((500, "other", "unknown kind in the record".into())) };
            let Ok(k) = t.k.parse() else { continue };
            let form = kt_core::family::Form { k, m: t.m };
            json!({
                "k": t.k, "m": t.m,
                "text": pk.find_text(&form),
                "members": pk.members().iter().map(|mb| json!({
                    "label": mb.label(),
                    "text": mb.text(&form),
                    "digits": mb.value(&form).to_string_radix(10).len(),
                    "proof": kt_core::kind::proof_name(*mb),
                })).collect::<Vec<_>>(),
            })
        };
        let cert = cert_file(results, &t.cert).ok().and_then(|p| cert_text(&p).ok());
        let date = cert.as_deref().and_then(|c| cert_value(c, "found")).map(String::from);
        let program = cert.as_deref().and_then(|c| cert_value(c, "program")).map(String::from);
        let extra = json!({
            "n": n, "tag": tag, "kind": kind, "plain_name": plain, "digits": t.digits, "index": t.index,
            "status": t.status, "certificate": t.cert,
            "certificate_path": results.join(&t.cert).display().to_string(),
            "date": date, "program": program,
        });
        for (key, v) in extra.as_object().into_iter().flatten() {
            f[key] = v.clone();
        }
        out.push(f);
    }
    Ok((kind, out))
}

/// Every find of every hunt record in the results folder, newest first (by the date in the certificate; finds
/// without one last). Records that cannot be read are passed over.
pub fn all_finds(results: &Path) -> Vec<Value> {
    let mut out = Vec::new();
    let Ok(entries) = std::fs::read_dir(results) else { return out };
    for e in entries.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        let Some(tag) = name.strip_suffix(".json") else { continue };
        if tag.ends_with(".status") || super::plan::check_tag(tag).is_err() {
            continue;
        }
        if let Ok((_, finds)) = finds_of(results, tag) {
            out.extend(finds);
        }
    }
    out.sort_by(|a, b| {
        b["date"].as_str().unwrap_or("").cmp(a["date"].as_str().unwrap_or("")).then(a["tag"].as_str().cmp(&b["tag"].as_str())).then(
            a["n"].as_u64().cmp(&b["n"].as_u64()),
        )
    });
    out
}

/// What a re-check of a certificate's text found: (format, kind, digits), or why it failed.
pub fn recheck_text(text: &str, threads: usize) -> Result<(String, String, u64), String> {
    let format = cert_value(text, "format").ok_or("not a certificate of kt: no line format = ...")?;
    let (kind, digits, ok) = match format {
        "kt-cert-1" => {
            let c = kt_core::proof::Certificate::from_text(text)?;
            ("twin".to_string(), c.digits, kt_core::proof::verify_certificate(&c))
        }
        "kt-cert-2" => {
            let c = kt_core::kind::KindCertificate::from_text(text)?;
            let ok = kt_core::kind::verify_kind_certificate(&c);
            (c.kind, c.digits, ok)
        }
        "kt-base-cert-1" => {
            let c = kt_core::kind::base_proof::BaseCertificate::from_text(text)?;
            let ok = kt_core::kind::base_proof::verify_base_certificate_with(&c, threads);
            (c.kind, c.digits, ok)
        }
        "kt-sparse-cert-1" => {
            let c = kt_core::kind::sparse_proof::SparseCertificate::from_text(text)?;
            let ok = kt_core::kind::sparse_proof::verify_sparse_certificate(&c);
            (c.kind, c.digits, ok)
        }
        "kt-cm-cert-1" => {
            // The strict reading and check of the elliptic-curve proof: every fault is a refusal with its reason.
            let c = kt_core::kind::cm_proof::check_text(text).map_err(|e| format!("the kt-cm-cert-1 certificate did not check out: {e}"))?;
            (c.kind, c.digits, true)
        }
        f => return Err(format!("unknown format {f}")),
    };
    if ok {
        Ok((format.to_string(), kind, digits))
    } else {
        Err(format!("the proof of the {format} certificate did not check out"))
    }
}

/// `kt recheck FILE`: the certificate checked again with plain GMP. (the JSON document, passed or not).
pub fn recheck_file(path: &Path, threads: usize) -> (Value, bool) {
    let t = std::time::Instant::now();
    let res = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display())).and_then(|s| recheck_text(&s, threads));
    let secs = t.elapsed().as_secs_f64();
    let file = path.display().to_string();
    match res {
        Ok((format, kind, digits)) => {
            (json!({ "v": 1, "ok": true, "file": file, "format": format, "kind": kind, "digits": digits, "seconds": secs }), true)
        }
        Err(e) => (json!({ "v": 1, "ok": false, "file": file, "reason": e, "seconds": secs }), false),
    }
}

/// The separate checker `recheck_cert.py`: beside the program (where the installer puts it), else in `software`
/// of the repository the program was built in.
pub fn checker_script(exe: &Path) -> Option<PathBuf> {
    let beside = exe.parent().map(|d| d.join("recheck_cert.py"));
    let repo = crate::repo_root().join("software").join("recheck_cert.py");
    beside.into_iter().chain(std::iter::once(repo)).find(|p| p.is_file())
}

/// What was found of Python: a Python 3 (its command, version, and whether it has gmpy2), or none.
#[derive(Clone, Debug, PartialEq)]
pub enum Python {
    Ready { command: Vec<String>, version: String, gmpy2: bool },
    Missing,
}

/// The Python commands tried, in order.
pub fn python_candidates(windows: bool) -> Vec<Vec<String>> {
    let v = |a: &[&str]| a.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    if windows {
        vec![v(&["py", "-3"]), v(&["python"]), v(&["python3"])]
    } else {
        vec![v(&["python3"]), v(&["python"])]
    }
}

/// The first Python 3 that has gmpy2 among [`python_candidates`]; else the first Python 3 found (without gmpy2).
pub fn find_python() -> Python {
    let mut first = None;
    for c in python_candidates(cfg!(windows)) {
        let probe = "import sys; print(sys.version.split()[0]); import gmpy2";
        let Ok(o) = super::quiet(Command::new(&c[0]).args(&c[1..]).args(["-c", probe]).stdin(Stdio::null())).output() else { continue };
        let version = String::from_utf8_lossy(&o.stdout).trim().to_string();
        if !version.starts_with('3') {
            continue;
        }
        if o.status.success() {
            return Python::Ready { command: c, version, gmpy2: true };
        }
        first.get_or_insert((c, version));
    }
    match first {
        Some((command, version)) => Python::Ready { command, version, gmpy2: false },
        None => Python::Missing,
    }
}

/// The words of the design (X10) when the separate checker cannot run for want of Python.
pub const NEEDS_PYTHON: &str = "The separate checker needs Python 3, which was not found on this PC.";

/// The hint shown when the checker ran without gmpy2.
pub const GMPY2_HINT: &str = "Installing the gmpy2 package (python -m pip install gmpy2) makes this check faster.";

/// The line `arithmetic: ...` of the checker's error output, as `(kind, plain words)`: kind `gmp` or `python`.
pub fn arithmetic_of(text: &str) -> Option<(&'static str, String)> {
    let line = text.lines().find_map(|l| l.trim().strip_prefix("arithmetic:"))?.trim();
    if line.starts_with("GMP") {
        Some(("gmp", format!("with GMP, the fast arithmetic ({line})")))
    } else if line.starts_with("Python integers") {
        Some(("python", "with Python's own integers, without GMP (slower for large numbers)".to_string()))
    } else {
        None
    }
}

/// The result of one run of the checker: `{state, version, seconds, output, command, arithmetic, arithmetic_words,
/// hint}`, state `ok` or `fail`. `stdout` and `stderr` are the checker's two output streams.
pub fn checker_result(success: bool, stdout: &str, stderr: &str, version: &str, seconds: f64, command: &str) -> Value {
    let out = format!("{stdout}{stderr}").trim().to_string();
    let ok = success && stdout.trim_start().starts_with("OK ");
    let mut r = json!({ "state": if ok { "ok" } else { "fail" }, "version": version, "seconds": seconds, "output": out, "command": command });
    if let Some((kind, words)) = arithmetic_of(stderr) {
        r["arithmetic"] = json!(kind);
        r["arithmetic_words"] = json!(words);
        if kind == "python" {
            r["hint"] = json!(GMPY2_HINT);
        }
    }
    r
}

/// The separate checker run on one certificate: `{state, version, seconds, output, command, arithmetic, ...}`, with
/// state `ok`, `fail`, `no_python` or `no_script`. The call waits for the checker with no time limit, so a valid
/// check is never cut short; every request of the window's server has its own thread, so only this request waits.
pub fn separate_check(exe: &Path, cert: &Path) -> Value {
    let Some(script) = checker_script(exe) else {
        return json!({ "state": "no_script", "message": "The separate checker recheck_cert.py was not found beside the program." });
    };
    let (command, version) = match find_python() {
        Python::Ready { command, version, .. } => (command, version),
        Python::Missing => return json!({ "state": "no_python", "message": NEEDS_PYTHON }),
    };
    let mut args: Vec<String> = command[1..].to_vec();
    args.push(script.display().to_string());
    args.push(cert.display().to_string());
    let shown = std::iter::once(command[0].clone()).chain(args.iter().cloned()).collect::<Vec<_>>();
    let t = std::time::Instant::now();
    match super::quiet(Command::new(&command[0]).args(&args).stdin(Stdio::null())).output() {
        Ok(o) => checker_result(
            o.status.success(),
            &String::from_utf8_lossy(&o.stdout),
            &String::from_utf8_lossy(&o.stderr),
            &version,
            t.elapsed().as_secs_f64(),
            &super::plan::display_command_of(&shown),
        ),
        Err(e) => json!({ "state": "no_python", "message": format!("{NEEDS_PYTHON} ({e})") }),
    }
}

/// "2026-12-10T19:24:18Z" as "10 Dec 2026, 19:24 UTC".
pub fn date_words(iso: &str) -> String {
    const MONTHS: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let parse = || -> Option<String> {
        let (y, mo, d) = (iso.get(0..4)?, iso.get(5..7)?.parse::<usize>().ok()?, iso.get(8..10)?.parse::<u32>().ok()?);
        let hm = iso.get(11..16)?;
        Some(format!("{d} {} {y}, {hm} UTC", MONTHS.get(mo.checked_sub(1)?)?))
    };
    parse().unwrap_or_else(|| iso.to_string())
}

/// A whole number with commas: 1,234,567.
pub fn commas(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// The text for reporting a find, plain and ready to copy: the kind, each number as an expression with its digits
/// and how it was proved, the date, the certificate and the program's version. It makes no claim beyond the proof.
pub fn report_text(f: &Value) -> String {
    let kind = f["kind"].as_str().unwrap_or("");
    let plain = f["plain_name"].as_str().filter(|s| !s.is_empty()).unwrap_or(kind);
    let mut s = format!("{plain}, {} digits\n\n", commas(f["digits"].as_u64().unwrap_or(0)));
    for m in f["members"].as_array().into_iter().flatten() {
        s.push_str(&format!(
            "{}\n  {} digits, proved prime by {}\n",
            m["text"].as_str().unwrap_or(""),
            commas(m["digits"].as_u64().unwrap_or(0)),
            m["proof"].as_str().unwrap_or("")
        ));
    }
    s.push('\n');
    s.push_str(&format!("Kind: {plain} (kt --kind {kind})\n"));
    if let Some(d) = f["date"].as_str() {
        s.push_str(&format!("Found and proved: {}\n", date_words(d)));
    }
    s.push_str(&format!("Certificate: {} (written and checked again by kt)\n", f["certificate"].as_str().unwrap_or("")));
    let program = f["program"].as_str().map(String::from).unwrap_or_else(|| format!("kt {}", env!("CARGO_PKG_VERSION")));
    s.push_str(&format!("Program: {program}\n"));
    s
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    fn temp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_gui_finds_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("results").join("certs")).unwrap();
        d
    }

    /// A whole hunt record of `kind` with these finds, as a hunt of 0.3.0 writes it.
    pub(crate) fn record(tag: &str, kind: &str, twins: Vec<Value>) -> Value {
        json!({
            "candidates": 100, "depth": 100000, "depth_rule": "fixed", "device": null, "expected_tests_per_twin": 30.0,
            "fermat_prp": 2, "fermat_pseudoprimes": 0, "fft_fallbacks": 0, "format": "kt-hunt-2", "gerbicz_checks": 0,
            "gerbicz_failures": 0, "k_label": null, "max_fft_error": 0.0, "minus_primes": 0, "next_index": 93,
            "pair_digits": [300, 300], "plus_checks": 0, "plus_disagreements": 0, "rejected": [],
            "sessions": [{ "batch": 8, "device": "cpu", "seconds": 5.0, "simd": "avx2", "spot_check": 0,
                           "started_utc": "2026-12-10T10:00:00Z", "stop": "target", "tests_minus": 0, "threads": 8 }],
            "settings": { "chain": "gmp", "depth": "100000", "digits": 300, "e": null, "exact_digits": false, "k": null,
                          "k_bits": null, "kind": kind, "m": null, "mode": "record", "range_hi": 3, "range_lo": 1,
                          "reduce": "generic", "reduce_resolved": "generic", "seed": 3 },
            "sieve_file": "sieve/x.sieve", "sieve_seconds": 0.1, "sieve_stages": [], "spot_checks": 0, "spot_disagreements": 0,
            "status": "finished", "survivors": 100, "t_test": 0.001, "t_test_samples": [], "tag": tag, "test_seconds": 2.0,
            "tests_minus": 0, "tests_plus": 93, "threads": 8, "total_seconds": 5.0, "trial": null, "twins": twins, "twins_target": 1
        })
    }

    #[test]
    fn certificates_are_read_only_from_certs() {
        let d = temp("certs");
        let r = d.join("results");
        std::fs::write(r.join("certs").join("a.cert"), "format = x\n").unwrap();
        std::fs::write(r.join("certs").join("a.txt"), "x").unwrap();
        std::fs::write(d.join("outside.cert"), "secret").unwrap();
        std::fs::write(r.join("top.cert"), "x").unwrap();
        assert!(cert_file(&r, "certs/a.cert").is_ok());
        for bad in ["../outside.cert", "certs/../../outside.cert", "certs/../top.cert", "top.cert", "certs/a.txt", "certs", "certs/"] {
            let e = cert_file(&r, bad).unwrap_err();
            assert_eq!((e.0, e.1), (403, "outside"), "{bad}: {e:?}");
        }
        let abs = d.join("outside.cert").display().to_string();
        assert_eq!(cert_file(&r, &abs).unwrap_err().1, "outside");
        assert_eq!(cert_file(&r, "certs/none.cert").unwrap_err().1, "not_found");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn recheck_of_each_format() {
        let d = temp("recheck");
        let certs = d.join("results").join("certs");
        // A riesel prime 3*2^6-1 = 191 and a twin 3*2^2 -/+ 1 = 11, 13, proved and written as kt prove does.
        let riesel = kt_core::kind::by_name("riesel").unwrap();
        let form = kt_core::family::Form { k: 3u32.into(), m: 6 };
        riesel.prove(&form, &[5], 0.0, &certs.join("r.cert")).unwrap();
        let text = std::fs::read_to_string(certs.join("r.cert")).unwrap();
        assert_eq!(recheck_text(&text, 1), Ok(("kt-cert-2".into(), "riesel".into(), 3)));
        let (v, ok) = recheck_file(&certs.join("r.cert"), 1);
        assert!(ok && v["ok"] == true && v["kind"] == "riesel", "{v}");
        // A changed witness fails.
        let bad = text.replace("x = 5", "x = 7");
        assert!(recheck_text(&bad, 1).is_err());
        assert!(recheck_text("hello", 1).is_err());
        assert!(recheck_text("format = kt-cert-9\n", 1).unwrap_err().contains("unknown format"));
        let (v, ok) = recheck_file(&certs.join("none.cert"), 1);
        assert!(!ok && v["ok"] == false, "{v}");
        std::fs::remove_dir_all(&d).ok();
    }

    /// 0.4.0: the certificates of the base family (kt-base-cert-1) and of the sparse family (kt-sparse-cert-1) are
    /// checked again too, each kind of the sparse family; a base a that meets no test's conditions fails.
    #[test]
    fn recheck_of_the_base_and_sparse_formats() {
        use kt_core::kind::sparse::{EM_NORM, GM_NORM, ROOF};
        use kt_core::kind::sparse_proof::prove_find;
        let d = temp("recheck_families");
        let certs = d.join("results").join("certs");
        // 2^6 - 3*2^3 + 1 = 41 (roof, k 3, m 3), 2^113 - 2^57 + 1 (gm-norm, p 113), 3^79 + 3^40 + 1 (em-norm, p 79).
        for (kind, level, c, digits) in [(&ROOF, 3u32, 3u64, 2u64), (&GM_NORM, 0, 113, 35), (&EM_NORM, 0, 79, 38)] {
            let out = kt_core::sparsehunt::test_candidate(kind, level, c).unwrap();
            let a = out.prime.expect("a prime");
            let path = certs.join(format!("{}.cert", kind.name()));
            prove_find(kind, level, c, a, 0.0, &path).unwrap();
            let text = std::fs::read_to_string(&path).unwrap();
            assert_eq!(recheck_text(&text, 1), Ok(("kt-sparse-cert-1".into(), kind.name().into(), digits)), "{text}");
            let (v, ok) = recheck_file(&path, 1);
            assert!(ok && v["format"] == "kt-sparse-cert-1", "{v}");
            // Another base that meets the test's conditions proves the same prime; a = 1 meets none.
            let bad = text.replace(&format!(", a = {a}\n"), ", a = 1\n");
            assert!(recheck_text(&bad, 1).is_err(), "{bad}");
        }
        // 6^4 + 1 = 1297 (gfermat, b 6, n 2).
        let gf = &kt_core::kind::base::GFERMAT;
        let out = kt_core::basehunt::test_candidate(gf, 6, 2).unwrap();
        let path = certs.join("gf.cert");
        kt_core::kind::base_proof::prove_find(gf, 6, 2, &out.proofs, 0.0, &path).unwrap();
        assert_eq!(recheck_text(&std::fs::read_to_string(&path).unwrap(), 3), Ok(("kt-base-cert-1".into(), "gfermat".into(), 4)));
        std::fs::remove_dir_all(&d).ok();
    }

    /// 0.4.0: the finds of a hunt of each family are listed with each member written in the kind's own form, its
    /// digits and its proof.
    #[test]
    fn finds_of_each_family() {
        let d = temp("finds_families");
        let r = d.join("results");
        let twin = |k: &str, m: u32, digits: u64, cert: &str| {
            json!({ "k": k, "m": m, "c": null, "digits": digits, "cert": cert, "seconds": 0.1, "index": 0, "status": "proven" })
        };
        for (tag, kind, find) in [
            ("r", "roof", twin("3", 3, 2, "certs/r_3_3.cert")),
            ("g", "gm-norm", twin("113", 113, 35, "certs/g_113.cert")),
            ("b", "gfermat", twin("6", 2, 4, "certs/b_6_2.cert")),
        ] {
            std::fs::write(r.join(format!("{tag}.json")), record(tag, kind, vec![find]).to_string()).unwrap();
        }
        let (kind, f) = finds_of(&r, "r").unwrap();
        assert_eq!(kind, "roof");
        assert_eq!((f[0]["text"].as_str(), f[0]["members"][0]["text"].as_str()), (Some("2^6-3*2^3+1"), Some("2^6-3*2^3+1")));
        assert_eq!((f[0]["members"][0]["digits"].as_u64(), f[0]["members"][0]["proof"].as_str()), (Some(2), Some("Proth's test")));
        assert_eq!((f[0]["k"].as_str(), f[0]["m"].as_u64()), (Some("3"), Some(3)));
        let (_, f) = finds_of(&r, "g").unwrap();
        assert_eq!((f[0]["members"][0]["text"].as_str(), f[0]["p"].as_u64()), (Some("2^113-2^57+1"), Some(113)));
        assert_eq!(f[0]["members"][0]["digits"].as_u64(), Some(35));
        let (_, f) = finds_of(&r, "b").unwrap();
        assert_eq!(f[0]["members"][0]["text"].as_str(), Some("6^4+1"));
        assert_eq!(all_finds(&r).len(), 3);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn report_text_and_words() {
        let f = json!({
            "kind": "twin", "plain_name": "Twin primes", "digits": 9999, "certificate": "certs/t_1_2.cert",
            "date": "2026-12-10T19:24:18Z", "program": "kt 0.3.0",
            "members": [
                { "text": "903674398635*2^33176-1", "digits": 9999, "proof": "the Lucas–Lehmer–Riesel test" },
                { "text": "903674398635*2^33176+1", "digits": 9999, "proof": "Proth's test" },
            ],
        });
        let t = report_text(&f);
        assert!(t.starts_with("Twin primes, 9,999 digits\n\n903674398635*2^33176-1\n  9,999 digits, proved prime by the Lucas–Lehmer–Riesel test\n"), "{t}");
        for want in ["Found and proved: 10 Dec 2026, 19:24 UTC", "Certificate: certs/t_1_2.cert", "Program: kt 0.3.0", "(kt --kind twin)"] {
            assert!(t.contains(want), "{want}: {t}");
        }
        assert!(!t.to_lowercase().contains("record"), "no claims about records: {t}");
        assert_eq!(commas(1234567), "1,234,567");
        assert_eq!(commas(999), "999");
        assert_eq!(date_words("bad"), "bad");
        assert_eq!(cert_value("format = a\nfound = 2026\n", "found"), Some("2026"));
    }

    #[test]
    fn checker_without_gmpy2_gives_a_verdict_and_names_the_arithmetic() {
        let no_gmp = "arithmetic: Python integers (no GMP; gmpy2 is not installed)\n";
        let r = checker_result(true, "OK a.cert\n", no_gmp, "3.11.9", 2.0, "py -3 recheck_cert.py a.cert");
        assert_eq!((r["state"].as_str(), r["arithmetic"].as_str()), (Some("ok"), Some("python")), "{r}");
        assert!(r["arithmetic_words"].as_str().unwrap().contains("without GMP"), "{r}");
        assert!(r["hint"].as_str().unwrap().contains("pip install gmpy2"), "{r}");
        let r = checker_result(false, "FAIL a.cert: bad\n", no_gmp, "3.11.9", 2.0, "c");
        assert_eq!((r["state"].as_str(), r["arithmetic"].as_str()), (Some("fail"), Some("python")), "{r}");
        // With GMP: a verdict, the arithmetic named, and no hint.
        let r = checker_result(true, "OK a.cert\n", "arithmetic: GMP (gmpy2 2.3.2)\n", "3.11.9", 0.1, "c");
        assert_eq!((r["state"].as_str(), r["arithmetic"].as_str()), (Some("ok"), Some("gmp")), "{r}");
        assert!(r["arithmetic_words"].as_str().unwrap().contains("GMP") && r["hint"].is_null(), "{r}");
        // A checker that printed no arithmetic line (an older one): a verdict, no claim about the arithmetic.
        let r = checker_result(true, "OK a.cert\n", "", "3.11.9", 0.1, "c");
        assert!(r["state"] == "ok" && r["arithmetic"].is_null() && r["hint"].is_null(), "{r}");
        // An exit code of 0 without OK is no pass.
        assert_eq!(checker_result(true, "", no_gmp, "3", 0.1, "c")["state"], "fail");
        assert!(!NEEDS_PYTHON.contains("gmpy2") && NEEDS_PYTHON.contains("Python 3"));
    }

    #[test]
    fn python_is_looked_for_in_order() {
        assert_eq!(python_candidates(true)[0], vec!["py".to_string(), "-3".to_string()]);
        assert_eq!(python_candidates(false)[0], vec!["python3".to_string()]);
    }
}
