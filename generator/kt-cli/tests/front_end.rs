//! What the window front end reads from `kt`, run from the built program: `kt hunt --progress json` (one JSON
//! object per line), the status and control files of a hunt, the lock's holder and the takeover of a stale lock,
//! `kt hunts`, `kt kinds --json`, `kt devices --json`, `kt selftest --json`, `kt estimate` and the error codes. Every
//! run here is on the processor: the card is ruled out by the hook KT_GPU_OPENCL_LIBRARY (as in gpu_commands.rs).

use serde_json::Value;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

const NO_LIBRARY: &str = "kt-no-such-opencl-library";

fn command(args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_kt"));
    c.args(args).env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY).env_remove("KT_TEST_DISK_FULL");
    c
}

fn kt(args: &[&str]) -> Output {
    command(args).output().expect("kt runs")
}

fn text(o: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
}

/// A results folder of its own under the build's temporary folder, empty.
fn results(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("front_end_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn record(dir: &Path, tag: &str) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{tag}.json"))).unwrap()).unwrap()
}

/// The JSON lines of standard output; every line must be one JSON object of format version 1.
fn events(stdout: &[u8]) -> Vec<Value> {
    String::from_utf8_lossy(stdout)
        .lines()
        .map(|l| {
            let v: Value = serde_json::from_str(l).unwrap_or_else(|e| panic!("not a JSON line ({e}): {l}"));
            assert_eq!(v["v"], 1, "{l}");
            assert!(v["event"].is_string() && v["time"].is_string(), "{l}");
            v
        })
        .collect()
}

fn names(ev: &[Value]) -> Vec<&str> {
    ev.iter().map(|e| e["event"].as_str().unwrap()).collect()
}

/// A hunt run in the background with `--progress json`, its events read as they come.
struct Running {
    child: Child,
    lines: std::sync::mpsc::Receiver<String>,
    seen: Vec<Value>,
}

impl Running {
    fn start(args: &[&str]) -> Running {
        let mut child = command(args).stdout(Stdio::piped()).stderr(Stdio::null()).spawn().expect("kt starts");
        let out = child.stdout.take().unwrap();
        let (tx, lines) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            for l in BufReader::new(out).lines().map_while(|l| l.ok()) {
                if tx.send(l).is_err() {
                    break;
                }
            }
        });
        Running { child, lines, seen: Vec::new() }
    }

    /// Reads events until one named `name` comes (panics after `secs`).
    fn wait_for(&mut self, name: &str, secs: u64) -> Value {
        let end = Instant::now() + Duration::from_secs(secs);
        loop {
            let left = end.saturating_duration_since(Instant::now());
            let l = self.lines.recv_timeout(left).unwrap_or_else(|_| panic!("no {name} event in {secs} s: {:?}", names(&self.seen)));
            let v: Value = serde_json::from_str(&l).unwrap();
            self.seen.push(v.clone());
            if v["event"] == name {
                return v;
            }
        }
    }

    /// Waits for the program to end (panics after `secs`) and reads the rest of its events.
    fn finish(&mut self, secs: u64) -> std::process::ExitStatus {
        let end = Instant::now() + Duration::from_secs(secs);
        loop {
            if let Some(st) = self.child.try_wait().unwrap() {
                while let Ok(l) = self.lines.recv_timeout(Duration::from_secs(2)) {
                    self.seen.push(serde_json::from_str(&l).unwrap());
                }
                return st;
            }
            assert!(Instant::now() < end, "kt did not end in {secs} s: {:?}", names(&self.seen));
            std::thread::sleep(Duration::from_millis(100));
        }
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

/// A small twin hunt with `--progress json`: the events in their order (started, device, sieve stages, sieve_done,
/// progress, find, stopped), each line JSON of version 1 with the tag; the find's fields are the record's; the
/// human lines go to standard error; the status file ends as "stopped".
#[test]
fn progress_json_of_a_small_hunt() {
    let dir = results("progress");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "300", "--depth", "1e5", "--tag", "j", "--results", r, "--progress", "json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let ev = events(&o.stdout);
    let n = names(&ev);
    println!("{n:?}");
    assert!(ev.iter().all(|e| e["tag"] == "j"), "{n:?}");
    assert_eq!(n[0], "started");
    assert_eq!(ev[0]["results"].as_str(), Some(r));
    assert_eq!(ev[0]["kind"], "twin");
    assert!(ev[0]["pid"].as_u64().unwrap() > 0);
    assert!(ev[0]["settings"]["digits"] == 300 && ev[0]["version"].is_string() && ev[0]["command"].is_array());
    assert_eq!(n[1], "device");
    assert_eq!(ev[1]["device"], "cpu");
    assert!(ev[1]["why"].as_str().unwrap().contains("no graphics card"), "{}", ev[1]);
    let sieve = n.iter().position(|&e| e == "sieve").expect("a sieve stage");
    let done = n.iter().position(|&e| e == "sieve_done").expect("sieve_done");
    assert!(sieve < done && n[done + 1..].contains(&"find"), "{n:?}");
    assert_eq!(*n.last().unwrap(), "stopped");
    let stopped = ev.last().unwrap();
    assert_eq!(stopped["code"], "target_reached");
    assert_eq!(stopped["reason"], "twins target reached");
    let rec = record(&dir, "j");
    let ed = &ev[done];
    assert_eq!(ed["expected_tests_per_find"].as_f64(), rec["expected_tests_per_twin"].as_f64());
    assert_eq!(ed["depth"], rec["depth"]);
    assert_eq!(ed["survivors"], rec["survivors"]);
    // The find against the record.
    let find = ev.iter().find(|e| e["event"] == "find").unwrap();
    let tw = &rec["twins"][0];
    for key in ["k", "m", "digits", "index"] {
        assert_eq!(find[key], tw[key], "{key}: {find}");
    }
    assert_eq!(find["certificate"], tw["cert"]);
    assert_eq!(Path::new(find["certificate_path"].as_str().unwrap()), dir.join(tw["cert"].as_str().unwrap()));
    assert_eq!(find["rechecked"], true);
    let (k, m) = (tw["k"].as_str().unwrap(), tw["m"].as_u64().unwrap());
    let members = find["members"].as_array().unwrap();
    assert_eq!(members.len(), 2);
    assert_eq!(members[0]["text"], format!("{k}*2^{m}-1"));
    assert_eq!(members[1]["text"], format!("{k}*2^{m}+1"));
    assert!(members[0]["proof"].as_str().unwrap().contains("Riesel") && members[1]["proof"].as_str().unwrap().contains("Proth"));
    // Progress: the counts of the record at the end.
    let last = ev.iter().rev().find(|e| e["event"] == "progress").expect("a progress event");
    assert_eq!(last["tests_first"], rec["tests_minus"]);
    assert_eq!(last["finds"], 1);
    assert_eq!(last["target"], 1);
    assert!(last["checks"]["passed"].is_u64() && last["checks"]["failed"] == 0, "{last}");
    // The human lines are on standard error.
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("[j] twin proven: ") && err.contains("[j] stopped: twins target reached"), "{err}");
    // The status file: the hunt's last state.
    let status: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("j.status.json")).unwrap()).unwrap();
    assert_eq!(status["state"], "stopped");
    assert_eq!(status["reason"], "twins target reached");
    assert_eq!(status["progress"]["finds"], 1);
    assert!(!dir.join("j.lock").exists());
    std::fs::remove_dir_all(&dir).ok();
}

/// Without `--progress json` standard output has the human lines and no JSON.
#[test]
fn human_output_without_progress_option() {
    let dir = results("human");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "300", "--depth", "1e5", "--tag", "h", "--results", r]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let out = String::from_utf8_lossy(&o.stdout);
    assert!(out.contains("[h] twin proven: ") && out.contains("h: 1 twins"), "{out}");
    assert!(!out.lines().any(|l| l.starts_with('{')), "{out}");
    std::fs::remove_dir_all(&dir).ok();
}

/// Every kind runs with `--progress json`, and its find event has as many members as the kind.
#[test]
fn progress_json_of_every_kind() {
    let dir = results("kinds");
    let r = dir.to_str().unwrap();
    let kinds: Value = serde_json::from_slice(&kt(&["kinds", "--json"]).stdout).unwrap();
    for k in kinds["kinds"].as_array().unwrap() {
        let name = k["name"].as_str().unwrap();
        let o = kt(&["hunt", "record", "--kind", name, "--digits", "100", "--depth", "1e4", "--tag", name, "--results", r, "--progress", "json"]);
        assert_eq!(o.status.code(), Some(0), "{name}: {}", text(&o));
        let ev = events(&o.stdout);
        let find = ev.iter().find(|e| e["event"] == "find").unwrap_or_else(|| panic!("{name}: {:?}", names(&ev)));
        assert_eq!(find["kind"], name);
        assert_eq!(find["members"].as_array().unwrap().len() as u64, k["count"].as_u64().unwrap(), "{name}");
        assert_eq!(ev.last().unwrap()["code"], "target_reached", "{name}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// `kt kinds --json`: the twenty kinds with their members' equations, the proof, the devices and a plain name.
#[test]
fn kinds_json() {
    let o = kt(&["kinds", "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["v"], 1);
    let kinds = v["kinds"].as_array().unwrap();
    let got: Vec<(&str, u64)> = kinds.iter().map(|k| (k["name"].as_str().unwrap(), k["count"].as_u64().unwrap())).collect();
    assert_eq!(
        got,
        [("twin", 2), ("proth", 1), ("riesel", 1), ("sophie", 2), ("cunningham2", 2), ("twin-sophie", 3), ("chain3", 3), ("chain3-2", 3), ("bitwin", 4),
         ("gfermat", 1), ("cyclo-plus", 1), ("cyclo-minus", 1), ("cyclo", 2), ("roof", 1), ("gm-norm", 1), ("em-norm", 1),
         ("gspiral", 1), ("gspiral-mirror", 1), ("gmult", 1), ("espiral", 1)]
    );
    for k in kinds {
        let members = k["members"].as_array().unwrap();
        assert_eq!(members.len() as u64, k["count"].as_u64().unwrap());
        assert!(members.iter().all(|m| m["equation"].is_string() && m["label"].is_string() && m["proof"].is_string()), "{k}");
        for key in ["plain_name", "description", "line", "proof", "size_word"] {
            assert!(!k[key].as_str().unwrap_or("").is_empty(), "{key}: {k}");
        }
        // The kinds of a base b, the sparse kinds and the spiral kinds run on the processor only.
        let devices = if k["base"] == true || k["sparse"] == true || k["spiral"] == true { serde_json::json!(["cpu"]) } else { serde_json::json!(["cpu", "gpu"]) };
        assert_eq!(k["devices"], devices, "{k}");
    }
    assert_eq!(kinds[0]["plain_name"], "Twin primes");
    assert_eq!(kinds[0]["members"][0]["label"], "K*2^m-1");
    assert_eq!(kinds[0]["members"][1]["proof"], "Proth's test");
    assert_eq!(kinds[8]["members"][3]["label"], "K*2^(m+1)+1");
}

/// `kt devices --json` and `kt selftest --device gpu --json` on a PC without a card.
#[test]
fn devices_and_selftest_json_without_card() {
    let o = kt(&["devices", "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["v"], 1);
    assert_eq!(v["cards"], serde_json::json!([]));
    assert!(v["note"].as_str().unwrap().contains("no graphics card"));
    assert!(v["processor"]["threads"].as_u64().unwrap() >= 1);
    let o = kt(&["selftest", "--device", "gpu", "--json"]);
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["passed"], false);
    assert_eq!(v["error"]["code"], "no_card");
}

/// `kt estimate`: tests per find equal to a hunt record's `expected_tests_per_twin` at the same size and depth;
/// with a rate the time per find and the chance of a find in the given hours by the Poisson formula; nothing
/// written in the results folder; the human form states the formula.
#[test]
fn estimate_against_the_record() {
    let dir = results("estimate");
    let r = dir.to_str().unwrap();
    for kind in ["twin", "riesel", "chain3"] {
        let o = kt(&["hunt", "record", "--kind", kind, "--digits", "300", "--depth", "1e5", "--max-tests", "8", "--tag", kind, "--results", r]);
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        let rec = record(&dir, kind);
        let before: Vec<_> = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().file_name()).collect();
        let o = command(&["estimate", "--kind", kind, "--digits", "300", "--depth", "1e5", "--rate", "50", "--hours", "2", "--json"])
            .env("KT_RESULTS", &dir)
            .output()
            .unwrap();
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        let after: Vec<_> = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().file_name()).collect();
        assert_eq!(before, after, "estimate writes nothing in the results folder");
        let v: Value = serde_json::from_slice(&o.stdout).unwrap();
        let tpf = v["tests_per_find"].as_f64().unwrap();
        let want = rec["expected_tests_per_twin"].as_f64().unwrap();
        assert!((tpf / want - 1.0).abs() < 1e-9, "{kind}: {tpf} against the record's {want}");
        assert_eq!(v["depth"], 100_000);
        assert_eq!(v["rate"].as_f64(), Some(50.0));
        assert_eq!(v["rate_source"], "given");
        let secs = v["seconds_per_find"].as_f64().unwrap();
        assert!((secs - tpf / 50.0).abs() < 1e-9 * secs, "{v}");
        let p = v["chance"]["probability"].as_f64().unwrap();
        let want_p = 1.0 - (-2.0 * 3600.0 * 50.0 / tpf).exp();
        assert!((p - want_p).abs() < 1e-12, "{p} {want_p}");
        assert_eq!(v["chance"]["hours"].as_f64(), Some(2.0));
        assert!(v["formula"].as_str().unwrap().contains("exp"), "{v}");
    }
    // The human form.
    let o = kt(&["estimate", "--kind", "twin", "--digits", "300", "--depth", "1e5", "--rate", "50", "--hours", "2"]);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("tests per find") && out.contains("1 - exp(-t * rate / tests_per_find)"), "{out}");
    // Without a rate and without the trial: tests per find only.
    let o = kt(&["estimate", "--kind", "riesel", "--digits", "300", "--no-trial", "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert!(v["tests_per_find"].as_f64().unwrap() > 1.0 && v["rate"].is_null() && v["seconds_per_find"].is_null(), "{v}");
    assert_eq!(v["depth_source"], "predicted");
    // With the trial on the processor: a measured rate.
    let o = kt(&["estimate", "--kind", "twin", "--digits", "300", "--device", "cpu", "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert!(v["rate"].as_f64().unwrap() > 0.0 && v["rate_source"] == "measured", "{v}");
    assert_eq!(v["device"], "cpu");
    assert_eq!(v["chance"].as_array().map(|a| a.len()), Some(3), "1 day, 1 week, 1 month: {v}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A long hunt (no target: `--finds none`) is stopped by its control file as Ctrl+C would stop it: the file is
/// noticed and removed, the hunt ends with "interrupted" and the record is saved; while it runs its status file
/// says so and `kt hunts` lists it as running; the same command goes on from the record.
#[test]
fn stop_by_control_file_and_resume() {
    let dir = results("control");
    let r = dir.to_str().unwrap();
    let args = ["hunt", "record", "--digits", "1000", "--depth", "1e5", "--finds", "none", "--batch", "16", "--tag", "c", "--results", r, "--device", "cpu", "--progress", "json"];
    let mut run = Running::start(&args);
    let p = run.wait_for("progress", 120);
    assert!(p["target"].is_null(), "{p}");
    // While it runs: the status file and `kt hunts`.
    let status: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("c.status.json")).unwrap()).unwrap();
    assert_eq!(status["state"], "running");
    assert_eq!(status["pid"].as_u64(), Some(u64::from(run.child.id())));
    // The live count comes from the status file, which the hunt rewrites as it goes: wait for it to carry one.
    let wait = Instant::now();
    let list: Value = loop {
        let o = kt(&["hunts", "--results", r, "--json"]);
        let list: Value = serde_json::from_slice(&o.stdout).unwrap();
        if list["hunts"][0]["tests_live"].is_u64() || wait.elapsed().as_secs() > 30 {
            break list;
        }
        std::thread::sleep(std::time::Duration::from_millis(200));
    };
    let h = &list["hunts"][0];
    assert_eq!((h["tag"].as_str(), h["state"].as_str()), (Some("c"), Some("running")), "{list}");
    assert_eq!(h["pid"].as_u64(), Some(u64::from(run.child.id())));
    assert!(h["tests_live"].is_u64(), "{h}");
    std::fs::write(dir.join("c.control"), "stop\n").unwrap();
    let t = Instant::now();
    let st = run.finish(60);
    println!("stopped {:.1} s after the control file", t.elapsed().as_secs_f64());
    assert!(st.success(), "{:?}", names(&run.seen));
    let last = run.seen.last().unwrap();
    assert_eq!((last["event"].as_str(), last["code"].as_str()), (Some("stopped"), Some("interrupted")), "{last}");
    assert_eq!(last["by"], "control file");
    assert!(run.seen.iter().any(|e| e["event"] == "stopping" && e["by"] == "control file"));
    assert!(!dir.join("c.control").exists(), "the control file is removed");
    assert!(!dir.join("c.lock").exists());
    let rec = record(&dir, "c");
    assert_eq!(rec["status"], "interrupted");
    assert!(rec["twins_target"].is_null());
    let done = rec["tests_minus"].as_u64().unwrap();
    assert!(done > 0);
    // `kt hunts` now lists it as stopped.
    let list: Value = serde_json::from_slice(&kt(&["hunts", "--results", r, "--json"]).stdout).unwrap();
    assert_eq!(list["hunts"][0]["state"], "stopped");
    assert_eq!(list["hunts"][0]["reason"], "interrupted");
    // The same tag goes on.
    let more = (done + 32).to_string();
    let o = kt(&["hunt", "record", "--digits", "1000", "--depth", "1e5", "--batch", "16", "--max-tests", &more, "--tag", "c", "--results", r, "--device", "cpu", "--progress", "json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let ev = events(&o.stdout);
    assert_eq!(ev.last().unwrap()["code"], "test_cap");
    let rec = record(&dir, "c");
    assert_eq!(rec["tests_minus"].as_u64(), Some(done + 32));
    assert_eq!(rec["sessions"].as_array().unwrap().len(), 2);
    std::fs::remove_dir_all(&dir).ok();
}

/// A hunt killed in its middle (as by a power cut) leaves its lock behind. `kt hunts` sees that its holder is gone
/// and lists the hunt as ended unexpectedly; the next run takes the lock over with one line of notice and goes on.
/// A lock of a live process is refused with the code "locked"; a lock from another computer is listed as such and
/// not touched.
#[test]
fn hunts_listing_and_stale_lock() {
    let dir = results("stale");
    let r = dir.to_str().unwrap();
    let args = |tag: &'static str| ["hunt", "record", "--digits", "1000", "--depth", "1e5", "--finds", "none", "--batch", "16", "--tag", tag, "--results", r, "--device", "cpu", "--progress", "json"];
    let mut run = Running::start(&args("k"));
    run.wait_for("progress", 120);
    // A second run of the same tag while the first holds the lock: refused with the code.
    let o = kt(&args("k"));
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    let ev = events(&o.stdout);
    let e = ev.last().unwrap();
    assert_eq!((e["event"].as_str(), e["code"].as_str()), (Some("error"), Some("locked")), "{e}");
    assert!(e["message"].as_str().unwrap().contains(&run.child.id().to_string()), "{e}");
    // Killed: the lock stays.
    run.child.kill().unwrap();
    run.child.wait().unwrap();
    let lock: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("k.lock")).unwrap()).unwrap();
    assert_eq!(lock["pid"].as_u64(), Some(u64::from(run.child.id())));
    assert!(lock["host"].is_string() && lock["started_utc"].is_string() && lock["started_unix"].is_f64(), "{lock}");
    // A finished hunt and a hunt locked on another computer beside it.
    let o = kt(&["hunt", "record", "--digits", "300", "--depth", "1e5", "--tag", "f", "--results", r, "--device", "cpu"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let o = kt(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--depth", "1e5", "--max-tests", "4", "--tag", "x", "--results", r, "--device", "cpu"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let mut other = lock.clone();
    other["host"] = Value::from("another-computer");
    std::fs::write(dir.join("x.lock"), other.to_string()).unwrap();
    let o = kt(&["hunts", "--results", r, "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let list: Value = serde_json::from_slice(&o.stdout).unwrap();
    let by_tag = |t: &str| list["hunts"].as_array().unwrap().iter().find(|h| h["tag"] == t).unwrap_or_else(|| panic!("{t}: {list}")).clone();
    let (k, f, x) = (by_tag("k"), by_tag("f"), by_tag("x"));
    assert_eq!(list["hunts"].as_array().unwrap().len(), 3);
    assert_eq!(k["state"], "ended_unexpectedly", "{k}");
    assert_eq!(k["stale_lock"], true);
    assert_eq!((k["kind"].as_str(), k["digits"].as_u64()), (Some("twin"), Some(1000)));
    // The tests of the record's last checkpoint (a killed hunt loses what came after it).
    assert!(k["tests"].is_u64() && k["last_activity"].is_string(), "{k}");
    assert_eq!(f["state"], "finished");
    assert_eq!(f["finds"], 1);
    assert_eq!(f["target"], 1);
    assert_eq!(x["state"], "locked_elsewhere");
    assert_eq!(x["host"], "another-computer");
    assert_eq!(x["kind"], "riesel");
    // The human form lists all three.
    let o = kt(&["hunts", "--results", r]);
    let out = text(&o);
    assert!(out.contains("ended unexpectedly") && out.contains("finished") && out.contains("another-computer"), "{out}");
    // The killed hunt goes on: the stale lock is taken over with a notice.
    let o = kt(&["hunt", "record", "--digits", "1000", "--depth", "1e5", "--batch", "16", "--max-tests", "1e9", "--minutes", "0.01", "--tag", "k", "--results", r, "--device", "cpu", "--progress", "json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let ev = events(&o.stdout);
    let w = ev.iter().find(|e| e["event"] == "warning").expect("a warning");
    assert_eq!(w["code"], "stale_lock_taken_over", "{w}");
    assert!(String::from_utf8_lossy(&o.stderr).contains("taken over"), "{}", text(&o));
    // The other computer's lock is not touched.
    let o = kt(&["hunt", "record", "--kind", "riesel", "--digits", "300", "--depth", "1e5", "--max-tests", "8", "--tag", "x", "--results", r, "--device", "cpu", "--progress", "json"]);
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    let e = events(&o.stdout).last().unwrap().clone();
    assert_eq!(e["code"], "locked", "{e}");
    assert!(e["message"].as_str().unwrap().contains("another-computer"), "{e}");
    assert_eq!(serde_json::from_str::<Value>(&std::fs::read_to_string(dir.join("x.lock")).unwrap()).unwrap(), other);
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.3.0: the words of a hunt of another kind than twin. A single-prime hunt says nothing of twins, pairs or -1
/// tests; a kind whose first member is +1 prints no "-1" count; finds are named in the singular or the plural; the
/// tests of the first member are counted apart from those of the later members, and the last progress line is not
/// printed twice.
#[test]
fn words_of_the_other_kinds() {
    let dir = results("words");
    let r = dir.to_str().unwrap();
    for (kind, finds) in [("riesel", "2"), ("cunningham2", "1")] {
        let o = command(&[
            "hunt", "record", "--kind", kind, "--digits", "300", "--depth", "1e5", "--seed", "3", "--finds", finds, "--tag", kind, "--results", r,
            "--device", "cpu",
        ])
        .output()
        .unwrap();
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        // The results folder's path is left out: it may hold any word.
        let all = text(&o).replace(r, "<results>");
        for bad in ["twin", "-1 tests", "-1 primes", "+1 tests"] {
            assert!(!all.contains(bad), "{kind}: {bad:?} in\n{all}");
        }
        let out = String::from_utf8_lossy(&o.stdout);
        if kind == "riesel" {
            assert!(!all.contains("pair"), "{all}");
            assert!(out.contains("riesel: 2 primes, ") && out.contains(" tests, depth 100000"), "{out}");
        } else {
            assert!(out.contains("cunningham2: 1 pair, ") && out.contains(" tests of the first member K*2^m+1 ("), "{out}");
            assert!(out.contains(" tests of later members, depth 100000"), "{out}");
        }
        let progress: Vec<&str> = all.lines().filter(|l| l.starts_with(&format!("[{kind}] tests "))).collect();
        assert!(!progress.is_empty(), "{all}");
        assert!(progress.windows(2).all(|w| w[0] != w[1]), "a progress line printed twice:\n{all}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.3.0: a full disk exactly while a find's certificate is written (the hook names that certificate's file). The
/// hunt stops with the code `disk_full`; its record then counts the find's position as untested in every counter
/// (before 0.3.0 only `next_index` went back, so its tests were counted again on resume), names no find and no
/// certificate is left; resumed, the hunt finds it again and ends with the record of a hunt that never met the full
/// disk, counter for counter, and the certificate on disk.
#[test]
fn full_disk_while_a_certificate_is_written() {
    let dir = results("cert_full");
    let r = dir.to_str().unwrap();
    let counters = ["next_index", "tests_minus", "tests_plus", "minus_primes", "gerbicz_checks", "fermat_prp", "fermat_pseudoprimes"];
    for kind in ["twin", "riesel"] {
        let args = |tag: &str| -> Vec<String> {
            ["hunt", "record", "--kind", kind, "--digits", "300", "--depth", "1e5", "--seed", "3", "--tag", tag, "--results", r, "--device", "cpu", "--progress", "json"]
                .iter()
                .map(|s| s.to_string())
                .collect()
        };
        let run = |tag: &str, hook: Option<&str>| {
            let a = args(tag);
            let a: Vec<&str> = a.iter().map(String::as_str).collect();
            let mut c = command(&a);
            if let Some(h) = hook {
                c.env("KT_TEST_DISK_FULL", h);
            }
            c.output().unwrap()
        };
        let (clean, full) = (format!("{kind}_clean"), format!("{kind}_full"));
        let o = run(&clean, None);
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        let want = record(&dir, &clean);
        let find = &want["twins"][0];
        let (k, m, index) = (find["k"].as_str().unwrap(), find["m"].as_u64().unwrap(), find["index"].as_u64().unwrap());
        let cert = format!("{full}_{k}_{m}.cert");
        let o = run(&full, Some(&cert));
        assert_eq!(o.status.code(), Some(1), "{}", text(&o));
        assert_eq!(events(&o.stdout).last().unwrap()["code"], "disk_full", "{kind}");
        let rec = record(&dir, &full);
        assert_eq!(rec["twins"].as_array().unwrap().len(), 0, "{kind}: {rec}");
        assert_eq!(rec["next_index"].as_u64(), Some(index), "{kind}: the find's position is untested");
        // One test of the first member (here K*2^m-1) per position tested: the find's own test is not counted.
        assert_eq!(rec["tests_minus"].as_u64(), Some(index), "{kind}: {rec}");
        assert!(!dir.join("certs").join(&cert).exists() && !dir.join("certs").join(format!("{cert}.tmp")).exists());
        let o = run(&full, None);
        assert_eq!(o.status.code(), Some(0), "{}", text(&o));
        let rec = record(&dir, &full);
        for c in counters {
            assert_eq!(rec[c], want[c], "{kind}: {c} after the resume");
        }
        assert_eq!(rec["twins"][0]["k"], find["k"], "{kind}");
        assert!(dir.join("certs").join(&cert).exists(), "{kind}: {cert}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// The error codes a front end translates: no card, settings that differ, a full disk on writing the record or the
/// sieve file (the record left as it was), each as the last JSON line with exit code 1.
#[test]
fn error_codes() {
    let dir = results("errors");
    let r = dir.to_str().unwrap();
    let last_error = |o: &Output| -> Value {
        assert_eq!(o.status.code(), Some(1), "{}", text(o));
        let ev = events(&o.stdout);
        let e = ev.last().unwrap().clone();
        assert_eq!(e["event"], "error", "{e}");
        assert!(e["message"].is_string());
        e
    };
    let o = kt(&["hunt", "record", "--digits", "5000", "--tag", "g", "--results", r, "--device", "gpu", "--progress", "json"]);
    assert_eq!(last_error(&o)["code"], "no_card");
    // A full disk on the record: the hunt stops with the code and the record is as it was.
    let base = ["hunt", "record", "--digits", "300", "--depth", "1e5", "--tag", "d", "--results", r, "--device", "cpu", "--progress", "json"];
    let o = kt(&[&base[..], &["--max-tests", "16"]].concat());
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let before = std::fs::read(dir.join("d.json")).unwrap();
    let o = command(&[&base[..], &["--max-tests", "48"]].concat()).env("KT_TEST_DISK_FULL", "d.json").output().unwrap();
    let e = last_error(&o);
    assert_eq!(e["code"], "disk_full", "{e}");
    assert_eq!(std::fs::read(dir.join("d.json")).unwrap(), before, "the record is unchanged");
    assert!(!dir.join("d.json.tmp").exists());
    assert!(!dir.join("d.lock").exists());
    // A full disk on the sieve file of a new tag: no record.
    let o = command(&["hunt", "record", "--digits", "300", "--depth", "1e5", "--tag", "s", "--results", r, "--device", "cpu", "--progress", "json"])
        .env("KT_TEST_DISK_FULL", "s.sieve")
        .output()
        .unwrap();
    assert_eq!(last_error(&o)["code"], "disk_full");
    assert!(!dir.join("s.json").exists());
    // Other settings under an existing tag.
    let o = kt(&["hunt", "record", "--digits", "310", "--depth", "1e5", "--tag", "d", "--results", r, "--device", "cpu", "--progress", "json"]);
    assert_eq!(last_error(&o)["code"], "settings_differ");
    // Without --progress json the error is the human line, as before.
    let o = command(&[&base[..12], &["--max-tests", "48"]].concat()).env("KT_TEST_DISK_FULL", "d.json").output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("kt: error: the disk is full"), "{}", text(&o));
    assert!(o.stdout.is_empty() || !String::from_utf8_lossy(&o.stdout).contains("\"event\""));
    std::fs::remove_dir_all(&dir).ok();
}

/// The spiral kinds from the command line: `kt prove` proves a prime and writes a certificate that `kt recheck`
/// accepts, reports a probable prime on the line z = a·(1 + i) as "not proved" with no certificate, and calls a
/// composite composite; `kt estimate` says the hunt is not estimated; a hunt finds and proves a prime, and its
/// certificate re-checks; `--device gpu` and options of other families are refused.
#[test]
fn spiral_kinds_from_the_command_line() {
    let dir = results("spiral");
    let r = dir.to_str().unwrap();
    // |(34 + 118i)^4 − i|² is prime.
    let o = kt(&["prove", "--kind", "gspiral", "--a", "34", "--b", "118", "--l", "4", "--results", r]);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("prime proven: ") && out.contains("certificate: "), "{out}");
    let cert = dir.join("certs").join("prove_gspiral_34_118_4.cert");
    let body = std::fs::read_to_string(&cert).unwrap();
    assert!(body.contains("format = kt-cm-cert-1"), "{body}");
    let o = kt(&["recheck", cert.to_str().unwrap(), "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!((v["ok"].as_bool(), v["format"].as_str(), v["kind"].as_str()), (Some(true), Some("kt-cm-cert-1"), Some("gspiral")));
    // A certificate spoiled in one digit of x is refused.
    let x = body.lines().find(|l| l.starts_with("x = ")).unwrap();
    let last = x.chars().last().unwrap();
    let swapped = format!("{}{}", &x[..x.len() - 1], if last == '1' { '2' } else { '1' });
    let bad = dir.join("spoiled.cert");
    std::fs::write(&bad, body.replace(x, &swapped)).unwrap();
    let o = kt(&["recheck", bad.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    // 16·11^8 + 1 = |(11 + 11i)^4 − i|² is prime, but z = 11·(1 + i) lies on a line the proof cannot reach.
    let o = kt(&["prove", "--kind", "gspiral", "--a", "11", "--b", "11", "--l", "4", "--results", r]);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("not proved: ") && !out.contains("certificate: ") && !out.contains("prime proven"), "{out}");
    assert!(!dir.join("certs").join("prove_gspiral_11_11_4.cert").exists());
    let o = kt(&["prove", "--kind", "gspiral", "--a", "2", "--b", "118", "--l", "4", "--results", r]);
    assert!(text(&o).contains("not a prime: "), "{}", text(&o));
    // Wrong parameters are refused with a reason.
    for (args, why) in [
        (&["prove", "--kind", "gspiral", "--a", "1", "--b", "2", "--l", "4"][..], "both even or both odd"),
        (&["prove", "--kind", "gspiral", "--a", "1", "--b", "1", "--l", "3"][..], "power of 2"),
        (&["prove", "--kind", "gspiral", "--a", "1", "--b", "1", "--l", "4", "--j", "2"][..], "gmult"),
    ] {
        let o = kt(args);
        assert_eq!(o.status.code(), Some(1), "{args:?}: {}", text(&o));
        assert!(text(&o).contains(why), "{args:?}: {}", text(&o));
    }
    // Not estimated: the window is named and the proof's cost is said.
    let o = kt(&["estimate", "--kind", "espiral", "--digits", "200", "--json"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["estimated"], false, "{v}");
    assert!(v["reason"].is_string() && v["window"].is_string(), "{v}");
    // A hunt of each Gaussian form with a multiplier, and its certificate re-checked.
    let o = kt(&["hunt", "record", "--kind", "gmult", "--j", "3", "--digits", "120", "--tag", "gm", "--results", r, "--device", "cpu"]);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    let first: Vec<&str> = out.lines().take(6).collect();
    assert!(first.iter().any(|l| l.contains("about forty tests")), "{out}");
    let rec = record(&dir, "gm");
    assert_eq!(rec["twins"].as_array().unwrap().len(), 1, "{rec}");
    let c = dir.join(rec["twins"][0]["cert"].as_str().unwrap());
    let o = kt(&["recheck", c.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    // Refusals: the card, and the options of other families.
    for (args, why) in [
        (&["hunt", "record", "--kind", "gspiral", "--digits", "100", "--device", "gpu"][..], "processor only"),
        (&["hunt", "record", "--kind", "gspiral", "--digits", "100", "--m", "5"][..], "sparse kinds"),
        (&["hunt", "record", "--kind", "gspiral", "--digits", "100", "--j", "2"][..], "no multiplier"),
        (&["hunt", "record", "--kind", "roof", "--digits", "100", "--l", "4"][..], "spiral kinds"),
        (&["hunt", "record", "--kind", "twin", "--digits", "100", "--b", "4"][..], "spiral kinds"),
    ] {
        let o = kt(&[args, &["--results", r]].concat());
        assert_ne!(o.status.code(), Some(0), "{args:?}: {}", text(&o));
        assert!(text(&o).contains(why), "{args:?}: {}", text(&o));
    }
    std::fs::remove_dir_all(&dir).ok();
}
