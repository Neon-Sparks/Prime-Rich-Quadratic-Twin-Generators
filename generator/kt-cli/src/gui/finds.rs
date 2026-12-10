//! The finds of the window: every find of a hunt or of the whole results folder with its members, date and
//! certificate; the certificate's text, read only from the `certs` folder of the results folder; the re-checks of
//! "Check again" (the program's own, `kt recheck`, and the separate checker `recheck_cert.py` when Python 3 with
//! gmpy2 is present); and the plain report text of a find.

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
pub fn recheck_text(text: &str) -> Result<(String, String, u64), String> {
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
            let ok = kt_core::kind::base_proof::verify_base_certificate(&c);
            (c.kind, c.digits, ok)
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
pub fn recheck_file(path: &Path) -> (Value, bool) {
    let t = std::time::Instant::now();
    let res = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display())).and_then(|s| recheck_text(&s));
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

/// What was found of Python: a Python 3 with gmpy2 (its command and version), one without gmpy2, or none.
#[derive(Clone, Debug, PartialEq)]
pub enum Python {
    Ready { command: Vec<String>, version: String },
    NoGmpy2 { version: String },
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
            return Python::Ready { command: c, version };
        }
        first.get_or_insert(version);
    }
    match first {
        Some(version) => Python::NoGmpy2 { version },
        None => Python::Missing,
    }
}

/// The words of the design (X10) when the separate checker cannot run.
pub const NEEDS_PYTHON: &str = "The separate checker needs Python 3 and the gmpy2 package. To install gmpy2: python -m pip install gmpy2";

/// The separate checker run on one certificate: `{state, version, seconds, output, command}`, with state `ok`,
/// `fail`, `no_python`, `no_gmpy2` or `no_script`.
pub fn separate_check(exe: &Path, cert: &Path) -> Value {
    let Some(script) = checker_script(exe) else {
        return json!({ "state": "no_script", "message": "The separate checker recheck_cert.py was not found beside the program." });
    };
    let (command, version) = match find_python() {
        Python::Ready { command, version } => (command, version),
        Python::NoGmpy2 { version } => return json!({ "state": "no_gmpy2", "version": version, "message": NEEDS_PYTHON }),
        Python::Missing => return json!({ "state": "no_python", "message": NEEDS_PYTHON }),
    };
    let mut args: Vec<String> = command[1..].to_vec();
    args.push(script.display().to_string());
    args.push(cert.display().to_string());
    let shown = std::iter::once(command[0].clone()).chain(args.iter().cloned()).collect::<Vec<_>>();
    let t = std::time::Instant::now();
    match super::quiet(Command::new(&command[0]).args(&args).stdin(Stdio::null())).output() {
        Ok(o) => {
            let out = format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr)).trim().to_string();
            let ok = o.status.success() && out.starts_with("OK ");
            json!({ "state": if ok { "ok" } else { "fail" }, "version": version, "seconds": t.elapsed().as_secs_f64(),
                    "output": out, "command": super::plan::display_command_of(&shown) })
        }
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
mod tests {
    use super::*;

    fn temp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("kt_gui_finds_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("results").join("certs")).unwrap();
        d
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
        assert_eq!(recheck_text(&text), Ok(("kt-cert-2".into(), "riesel".into(), 3)));
        let (v, ok) = recheck_file(&certs.join("r.cert"));
        assert!(ok && v["ok"] == true && v["kind"] == "riesel", "{v}");
        // A changed witness fails.
        let bad = text.replace("x = 5", "x = 7");
        assert!(recheck_text(&bad).is_err());
        assert!(recheck_text("hello").is_err());
        assert!(recheck_text("format = kt-cert-9\n").unwrap_err().contains("unknown format"));
        let (v, ok) = recheck_file(&certs.join("none.cert"));
        assert!(!ok && v["ok"] == false, "{v}");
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
    fn python_is_looked_for_in_order() {
        assert_eq!(python_candidates(true)[0], vec!["py".to_string(), "-3".to_string()]);
        assert_eq!(python_candidates(false)[0], vec!["python3".to_string()]);
    }
}
