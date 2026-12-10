//! `kt devices`, `kt selftest --device gpu`, `kt bench --device gpu` and `kt hunt record --device gpu|auto` run
//! from the built program. The hook
//! KT_GPU_OPENCL_LIBRARY set to a name that does not exist makes the program behave as on a PC with no OpenCL
//! library, so the "no card" cases run on every PC.

use std::process::{Command, Output};

const NO_LIBRARY: &str = "kt-no-such-opencl-library";

fn kt(args: &[&str], no_card: bool) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_kt"));
    c.args(args);
    if no_card {
        c.env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY);
    }
    c.output().expect("kt runs")
}

fn text(o: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
}

#[test]
fn devices_runs_without_card() {
    let o = kt(&["devices"], true);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert!(text(&o).contains("no graphics card found"), "{}", text(&o));
    // And on this PC as it is: exit code 0, one line per card or the same message.
    let o = kt(&["devices"], false);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let out = text(&o);
    assert!(!out.trim().is_empty());
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        assert!(out.contains("no graphics card found"), "{out}");
    } else {
        assert!(out.contains(&cards[0].name), "{out}");
    }
    println!("{out}");
}

#[test]
fn selftest_gpu_without_card_fails_plainly() {
    let o = kt(&["selftest", "--device", "gpu"], true);
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    assert!(text(&o).contains("no graphics card"), "{}", text(&o));
    let o = kt(&["bench", "--device", "gpu", "--digits", "10000"], true);
    assert_eq!(o.status.code(), Some(1), "{}", text(&o));
    assert!(text(&o).contains("no graphics card"), "{}", text(&o));
}

/// `kt bench --device gpu` takes the arithmetic's settings; stages that do not make the length are a plain error
/// before the card is looked for (so on any PC).
#[test]
fn bench_gpu_settings_parse_and_bad_stages_fail_plainly() {
    for no_card in [true, false] {
        let o = kt(
            &[
                "bench", "--device", "gpu", "--digits", "200700", "--outer", "4", "--local", "11", "--lwg", "256", "--batch", "4",
                "--jw", "64", "--jlb", "8", "--jlwg", "132", "--jtj", "4", "--squarings", "50",
            ],
            no_card,
        );
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("[4] and 11 local stages do not make length 2^16"), "{out}");
        assert!(!out.contains("no graphics card") && !out.contains("building the kernels"), "{out}");
        // Two outer passes, given as a list.
        let o = kt(&["bench", "--device", "gpu", "--digits", "200700", "--outer", "3,3", "--local", "11", "--squarings", "50"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("[3, 3] and 11 local stages do not make length 2^16"), "{out}");
        let o = kt(&["bench", "--device", "gpu", "--digits", "200700", "--outer", "2,2,2", "--local", "10"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("at most two outer passes"), "{out}");
    }
    // The settings need --device gpu.
    let o = kt(&["bench", "--file", "f.txt", "--side", "minus", "--outer", "4"], true);
    assert_ne!(o.status.code(), Some(0), "{}", text(&o));
}

/// With a card: a short bench with settings in place of the table's prints the arithmetic and a rate.
#[test]
fn bench_gpu_tuned_runs() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let o = kt(&["bench", "--device", "gpu", "--digits", "200700", "--outer", "4", "--local", "12", "--batch", "4", "--squarings", "50"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("arithmetic: d = 21, length 2^16, outer passes [4], 12 local stages"), "{out}");
    assert!(out.contains("batch 4") && out.contains("microseconds per squaring per number") && out.contains("50 squarings"), "{out}");
    // Two outer passes.
    let o = kt(&["bench", "--device", "gpu", "--digits", "200700", "--outer", "2,2", "--local", "12", "--batch", "4", "--squarings", "50"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("arithmetic: d = 21, length 2^16, outer passes [2, 2], 12 local stages"), "{out}");
}

/// A results folder of its own under the build's temporary folder, empty.
fn results(name: &str) -> std::path::PathBuf {
    let d = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("gpu_commands_{name}"));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// The record of a hunt as JSON.
fn record(dir: &std::path::Path, tag: &str) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{tag}.json"))).unwrap()).unwrap()
}

/// `--device gpu` on a PC without a card fails before the sieve, with a plain message.
#[test]
fn hunt_gpu_without_card_fails_before_sieve() {
    let dir = results("nocard");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "5000", "--max-tests", "16", "--tag", "g", "--results", r, "--device", "gpu"], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("no graphics card"), "{out}");
    assert!(!dir.join("sieve").join("g.sieve").exists(), "no sieve file");
    assert!(!dir.join("g.json").exists(), "no record");
    std::fs::remove_dir_all(&dir).ok();
}

/// `--device auto` on a PC without a card hunts on the processor and says so.
#[test]
fn hunt_auto_without_card_uses_cpu() {
    let dir = results("auto");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "300", "--max-tests", "16", "--tag", "a", "--results", r, "--device", "auto"], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("no graphics card") && out.contains("processor"), "{out}");
    let rec = record(&dir, "a");
    assert_eq!(rec["sessions"][0]["device"], "cpu");
    assert_eq!(rec["tests_minus"], 16);
    assert!(rec["device"].is_null());
    std::fs::remove_dir_all(&dir).ok();
}

/// A family hunt, the plain order and a size outside the card's table are refused for `--device gpu` with a plain
/// message (on any PC: the refusal comes before the card is looked for).
#[test]
fn hunt_gpu_family_mode_refused() {
    let dir = results("family");
    let r = dir.to_str().unwrap();
    for no_card in [true, false] {
        let o = kt(&["hunt", "family", "--k", "3", "--digits", "5000", "--max-tests", "4", "--tag", "f", "--results", r, "--device", "gpu"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("family") && out.contains("processor"), "{out}");
        assert!(!out.contains("no graphics card"), "{out}");
        let o = kt(&["hunt", "record", "--digits", "5000", "--max-tests", "4", "--tag", "p", "--results", r, "--device", "gpu", "--chain", "plain"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("checked"), "{out}");
        let o = kt(&["hunt", "record", "--digits", "3000", "--max-tests", "4", "--tag", "s", "--results", r, "--device", "gpu"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("table") && out.contains("5000 digits"), "{out}");
    }
    assert!(!dir.join("sieve").exists() || std::fs::read_dir(dir.join("sieve")).unwrap().next().is_none(), "no sieve");
    std::fs::remove_dir_all(&dir).ok();
}

/// T53's rows: a 200,700-digit hunt is no longer refused for its size (without a card it fails for want of one,
/// before the sieve); a size above the longest row is refused with the plain message, which names the largest size
/// the table has (about 828,500 digits). On any PC: no hunt runs.
#[test]
fn hunt_gpu_takes_the_large_rows() {
    let dir = results("large");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "200700", "--max-tests", "4", "--tag", "l", "--results", r, "--device", "gpu"], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("no graphics card") && !out.contains("outside the card's table"), "{out}");
    for no_card in [true, false] {
        let o = kt(&["hunt", "record", "--digits", "900000", "--max-tests", "4", "--tag", "h", "--results", r, "--device", "gpu"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("outside the card's table, which covers 5000 digits to "), "{out}");
        assert!(!out.contains("no graphics card"), "{out}");
        let top: u64 = out.split("5000 digits to ").nth(1).and_then(|s| s.split(' ').next()).and_then(|s| s.parse().ok()).unwrap();
        assert!((828_000..829_000).contains(&top), "{out}");
    }
    assert!(!dir.join("sieve").exists() || std::fs::read_dir(dir.join("sieve")).unwrap().next().is_none(), "no sieve");
    std::fs::remove_dir_all(&dir).ok();
}

/// With a card: a 5,000-digit hunt of 256 tests on it. The session's device is the card's name, the record holds the
/// card's report, the kernels were checked at the hunt's size before it, and a resume runs no second trial.
#[test]
fn hunt_gpu_small_runs() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("small");
    let r = dir.to_str().unwrap();
    let o = kt(&["hunt", "record", "--digits", "5000", "--k-count", "1e6", "--max-tests", "256", "--tag", "g", "--results", r, "--device", "gpu"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("passed: kernels at m ="), "{out}");
    assert!(out.contains("batch trial"), "{out}");
    let rec = record(&dir, "g");
    assert_eq!(rec["tests_minus"], 256);
    assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
    assert_eq!(rec["device"]["name"], cards[0].name.as_str());
    assert_eq!(rec["device"]["trial"].as_array().unwrap().len(), 3);
    let rate = rec["device"]["tests_per_second"].as_f64().unwrap();
    assert!((rec["t_test"].as_f64().unwrap() - 1.0 / rate).abs() < 1e-12);
    assert_eq!(rec["settings"]["chain"], "checked");
    // The resume takes the stored report: no trial again.
    let o = kt(&["hunt", "record", "--digits", "5000", "--k-count", "1e6", "--max-tests", "300", "--tag", "g", "--results", r, "--device", "gpu"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(!out.contains("batch trial:"), "{out}");
    let rec = record(&dir, "g");
    assert_eq!(rec["tests_minus"], 300);
    assert_eq!(rec["sessions"][1]["device"], cards[0].name.as_str());
    std::fs::remove_dir_all(&dir).ok();
}

/// `kt` with `KT_SIMD=scalar`: the processor has no vector chain at any size, as at a size above its table or on a
/// PC without AVX2 and FMA.
fn kt_scalar(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kt")).args(args).env("KT_SIMD", "scalar").output().expect("kt runs")
}

/// With a card, where the processor's vector chain does not take the size (`KT_SIMD=scalar` stands for it): a new
/// hunt runs on the card in the checked order and ends with a record whose reduction is the processor's; resumed on
/// the processor it is refused and the record is unchanged; resumed on the card it goes on.
#[test]
fn hunt_gpu_without_processor_vfft_runs() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("novfft");
    let r = dir.to_str().unwrap();
    let args = |tests: &'static str, device: &'static str| {
        ["hunt", "record", "--digits", "5000", "--k-count", "1e6", "--max-tests", tests, "--tag", "v", "--results", r, "--device", device]
    };
    let o = kt_scalar(&args("16", "gpu"));
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    let rec = record(&dir, "v");
    assert_eq!(rec["tests_minus"], 16);
    assert_eq!(rec["settings"]["chain"], "checked");
    assert_ne!(rec["settings"]["reduce_resolved"], "vfft");
    assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
    assert_eq!(rec["device"]["name"], cards[0].name.as_str());
    // On the processor: refused, the record as it was.
    let before = std::fs::read(dir.join("v.json")).unwrap();
    let o = kt_scalar(&args("32", "cpu"));
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("tag v uses the checked order") && out.contains("graphics card"), "{out}");
    assert_eq!(std::fs::read(dir.join("v.json")).unwrap(), before, "the record is unchanged");
    // On the card: it goes on.
    let o = kt_scalar(&args("32", "gpu"));
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    let rec = record(&dir, "v");
    assert_eq!(rec["tests_minus"], 32);
    assert_eq!(rec["sessions"].as_array().unwrap().len(), 2);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn selftest_gpu_passes() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let o = kt(&["selftest", "--device", "gpu"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("passed") && out.contains("self-test passed"), "{out}");
}

/// `kt bench --device gpu --primes 3` times the three-prime arithmetic (checked against GMP as the two-prime
/// bench); a number of primes other than 2 or 3 is a plain error before the card is looked for (so on any PC).
#[test]
fn bench_gpu_three_primes() {
    for no_card in [true, false] {
        let o = kt(&["bench", "--device", "gpu", "--digits", "10000", "--primes", "4"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("two or three primes, not 4") && !out.contains("no graphics card"), "{out}");
    }
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let o = kt(&["bench", "--device", "gpu", "--digits", "10000", "--primes", "3"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("arithmetic: d = 30, length 2^12, outer passes [], 12 local stages, work group 256, three primes"), "{out}");
    assert!(out.contains("microseconds per squaring per number") && out.contains("checked against GMP"), "{out}");
}
