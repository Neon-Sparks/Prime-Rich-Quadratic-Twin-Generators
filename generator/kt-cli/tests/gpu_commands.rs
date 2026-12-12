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

/// `kt kinds` lists the twenty kinds, each on one line that starts with its name and its number of members (its
/// description on the lines under it), and ends with notes that say which kinds of a base b take the card (and
/// its levels), and that the sparse kinds and the spiral kinds run on the processor, or with --device gpu their
/// tests on the card's general engine.
#[test]
fn kinds_lists_the_kinds() {
    let o = kt(&["kinds"], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    let joined = out.split_whitespace().collect::<Vec<_>>().join(" ");
    for note in [
        "gfermat, cyclo-plus, cyclo-minus and cyclo take the graphics card (--device gpu) for the Fermat tests of their members at n = 11 to 23",
        "roof, gm-norm and em-norm run on the processor with GMP",
        "with --device gpu the power of each test runs on the graphics card (its three-term path where its proved bound allows, the general engine otherwise)",
        "gspiral, gspiral-mirror, gmult and espiral run on the processor with GMP (with --device gpu the probable-prime tests on the graphics card: its base-z path for gspiral, gspiral-mirror and espiral where its proved bound allows, the general engine otherwise, gmult on the general engine but for its few numbers that are also of gspiral's shape",
    ] {
        assert!(joined.contains(note), "{note}: {out}");
    }
    let sizes = ["single", "double", "triple", "quadruple"];
    let rows: Vec<(&str, &str)> = out
        .lines()
        .filter(|l| !l.starts_with(' '))
        .filter_map(|l| {
            let mut w = l.split_whitespace();
            match (w.next(), w.next()) {
                (Some(name), Some(size)) if sizes.contains(&size) => Some((name, size)),
                _ => None,
            }
        })
        .collect();
    assert_eq!(
        rows,
        [
            ("twin", "double"),
            ("proth", "single"),
            ("riesel", "single"),
            ("sophie", "double"),
            ("cunningham2", "double"),
            ("twin-sophie", "triple"),
            ("chain3", "triple"),
            ("chain3-2", "triple"),
            ("bitwin", "quadruple"),
            ("gfermat", "single"),
            ("cyclo-plus", "single"),
            ("cyclo-minus", "single"),
            ("cyclo", "double"),
            ("roof", "single"),
            ("gm-norm", "single"),
            ("em-norm", "single"),
            ("gspiral", "single"),
            ("gspiral-mirror", "single"),
            ("gmult", "single"),
            ("espiral", "single")
        ],
        "{out}"
    );
}

/// A riesel hunt from the command line says among its first lines where its tests run and how its primes are
/// proved, finds a prime with --primes 1, and records the kind; a proth hunt with --device gpu on a PC without a
/// card fails for that reason alone (the card takes K*2^m+1).
#[test]
fn riesel_hunt_from_the_command_line() {
    let dir = results("riesel");
    let r = dir.to_str().unwrap();
    let args = ["hunt", "record", "--kind", "riesel", "--digits", "300", "--primes", "1", "--depth", "1e5"];
    let o = kt(&[&args[..], &["--tag", "r", "--results", r, "--device", "cpu"]].concat(), true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    let first: Vec<&str> = out.lines().take(4).collect();
    assert!(first.iter().any(|l| l.contains("kind riesel: the checked Fermat test of K*2^m-1")), "{out}");
    assert!(out.contains("prime proven: ") && out.contains("r: 1 prime, "), "{out}");
    let rec = record(&dir, "r");
    assert_eq!((rec["settings"]["kind"].as_str(), rec["format"].as_str()), (Some("riesel"), Some("kt-hunt-2")));
    let o = kt(&["hunt", "record", "--kind", "proth", "--digits", "5000", "--tag", "p", "--results", r, "--device", "gpu"], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("no graphics card") && !out.contains("K*2^m-1 only"), "{out}");
    std::fs::remove_dir_all(&dir).ok();
}

/// With a card: `kt hunt record --kind proth --device gpu` runs on the card's +1 side: its kernels of K*2^m+1 are
/// checked at the hunt's size, the batch trial runs, and the record holds the kind and the card as the device.
/// `kt bench --device gpu --side plus` times the +1 kernels.
#[test]
fn proth_hunt_on_the_card() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("proth_card");
    let r = dir.to_str().unwrap();
    let args = ["hunt", "record", "--kind", "proth", "--digits", "5000", "--k-count", "1e6", "--max-tests", "128", "--depth", "1e6"];
    let o = kt(&[&args[..], &["--tag", "p", "--results", r, "--device", "gpu"]].concat(), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("passed: kernels at m =") && out.contains("K*2^m+1"), "{out}");
    assert!(out.contains("batch trial on"), "{out}");
    let rec = record(&dir, "p");
    assert_eq!(rec["settings"]["kind"], "proth");
    assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
    assert_eq!(rec["settings"]["chain"], "checked");
    std::fs::remove_dir_all(&dir).ok();
    let o = kt(&["bench", "--device", "gpu", "--digits", "10000", "--side", "plus", "--squarings", "200"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("K*2^m+1") && out.contains("checked against GMP"), "{out}");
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

/// T53's and T55's rows: 200,700-digit and 1,000,000-digit hunts are not refused for their size (without a card
/// they fail for want of one, before the sieve); a size above the longest row is refused with the plain message,
/// which names the largest size the table has (about 75.7 million digits, three primes at 2^24). On any PC: no hunt
/// runs.
#[test]
fn hunt_gpu_takes_the_large_rows() {
    let dir = results("large");
    let r = dir.to_str().unwrap();
    for digits in ["200700", "1000000"] {
        let o = kt(&["hunt", "record", "--digits", digits, "--max-tests", "4", "--tag", "l", "--results", r, "--device", "gpu"], true);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("no graphics card") && !out.contains("outside the card's table"), "{out}");
    }
    for no_card in [true, false] {
        let o = kt(&["hunt", "record", "--digits", "80000000", "--max-tests", "4", "--tag", "h", "--results", r, "--device", "gpu"], no_card);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{out}");
        assert!(out.contains("outside the card's table, which covers 5000 digits to "), "{out}");
        assert!(!out.contains("no graphics card"), "{out}");
        let top: u64 = out.split("5000 digits to ").nth(1).and_then(|s| s.split(' ').next()).and_then(|s| s.parse().ok()).unwrap();
        assert!((75_700_000..75_800_000).contains(&top), "{out}");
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

/// `kt` with the card ruled out (`no_card`) and `KT_SIMD` set (`simd`), as the caller asks.
fn kt_env(args: &[&str], no_card: bool, simd: Option<&str>) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_kt"));
    c.args(args);
    if no_card {
        c.env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY);
    }
    if let Some(s) = simd {
        c.env("KT_SIMD", s);
    }
    c.output().expect("kt runs")
}

/// A record hunt of `tests` tests at `digits` digits in `dir` under `tag`, with `extra` options after them.
fn hunt_args<'a>(digits: &'a str, tests: &'a str, tag: &'a str, dir: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    let mut a = vec!["hunt", "record", "--digits", digits, "--k-count", "1e6", "--max-tests", tests, "--tag", tag, "--results", dir];
    a.extend_from_slice(extra);
    a
}

/// With a card: `kt hunt` without `--device` is `auto`, which at 5,000 digits takes the card and says so; `--card 0`
/// is the same as no `--card`.
#[test]
fn hunt_default_takes_the_card() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("default_card");
    let r = dir.to_str().unwrap();
    let line = format!("--device auto: the hunt runs on the graphics card {}", cards[0].name);
    for (tag, extra) in [("d", &[][..]), ("z", &["--card", "0"][..])] {
        let o = kt(&hunt_args("5000", "16", tag, r, extra), false);
        let out = text(&o);
        println!("{out}");
        assert_eq!(o.status.code(), Some(0), "{out}");
        assert!(out.contains(&line), "{out}");
        let rec = record(&dir, tag);
        assert_eq!(rec["tests_minus"], 16);
        assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
        assert_eq!(rec["device"]["name"], cards[0].name.as_str());
        assert_eq!(rec["settings"]["chain"], "checked");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// `kt hunt` without `--device`, where the card is ruled out (here the plain order with special; without a card,
/// for want of one): one line says why, the hunt runs on the processor, and its record is that of `--device cpu`.
#[test]
fn hunt_default_with_card_refused_is_the_cpu_hunt() {
    let auto_dir = results("default_refused_auto");
    let cpu_dir = results("default_refused_cpu");
    let plain = ["--chain", "plain", "--reduce", "special", "--depth", "1e5"];
    let o = kt(&hunt_args("1000", "32", "b", auto_dir.to_str().unwrap(), &plain), false);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert_eq!(out.matches("--device auto:").count(), 1, "{out}");
    assert!(out.contains("the hunt runs on the processor"), "{out}");
    if kt_gpu::devices().is_empty() {
        assert!(out.contains("no graphics card"), "{out}");
    } else {
        assert!(out.contains("the card runs the checked order only"), "{out}");
    }
    let mut with_cpu = plain.to_vec();
    with_cpu.extend(["--device", "cpu"]);
    let o = kt(&hunt_args("1000", "32", "b", cpu_dir.to_str().unwrap(), &with_cpu), false);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(!out.contains("--device auto"), "{out}");
    let (a, c) = (record(&auto_dir, "b"), record(&cpu_dir, "b"));
    for key in ["settings", "tests_minus", "tests_plus", "minus_primes", "depth", "survivors", "next_index", "device"] {
        assert_eq!(a[key], c[key], "{key}");
    }
    let twins = |r: &serde_json::Value| -> Vec<(String, String)> {
        r["twins"].as_array().unwrap().iter().map(|t| (t["k"].to_string(), t["m"].to_string())).collect()
    };
    assert_eq!(twins(&a), twins(&c));
    assert_eq!(a["sessions"][0]["device"], "cpu");
    assert!(a["device"].is_null());
    std::fs::remove_dir_all(&auto_dir).ok();
    std::fs::remove_dir_all(&cpu_dir).ok();
}

/// `kt hunt` without `--device` on a PC without a card: the processor, with the one line that says so.
#[test]
fn hunt_default_without_card_uses_cpu() {
    let dir = results("default_nocard");
    let r = dir.to_str().unwrap();
    let o = kt(&hunt_args("300", "16", "n", r, &[]), true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert_eq!(out.matches("--device auto:").count(), 1, "{out}");
    assert!(out.contains("no graphics card") && out.contains("the hunt runs on the processor"), "{out}");
    let rec = record(&dir, "n");
    assert_eq!(rec["sessions"][0]["device"], "cpu");
    assert_eq!(rec["tests_minus"], 16);
    assert!(rec["device"].is_null());
    std::fs::remove_dir_all(&dir).ok();
}

/// `--card N` past the cards found is a plain error naming how many were found, on `kt hunt` (default and
/// `--device gpu`), `kt bench --device gpu` and `kt selftest --device gpu`; nothing of a hunt is written.
#[test]
fn card_number_past_the_list_is_a_plain_error() {
    for no_card in [true, false] {
        let n = if no_card { 0 } else { kt_gpu::devices().len() };
        let idx = n.max(1).to_string();
        let want = format!("no graphics card number {idx}: {n} found");
        let dir = results("card_number");
        let r = dir.to_str().unwrap();
        let runs: [Vec<&str>; 4] = [
            hunt_args("5000", "4", "c", r, &["--card", &idx]),
            hunt_args("5000", "4", "c", r, &["--device", "gpu", "--card", &idx]),
            vec!["bench", "--device", "gpu", "--digits", "10000", "--card", &idx],
            vec!["selftest", "--device", "gpu", "--card", &idx],
        ];
        for args in &runs {
            let o = kt(args, no_card);
            let out = text(&o);
            assert_eq!(o.status.code(), Some(1), "{args:?}: {out}");
            assert!(out.contains(&want), "{args:?}: {out}");
        }
        assert!(!dir.join("c.json").exists() && !dir.join("sieve").exists(), "nothing written");
        std::fs::remove_dir_all(&dir).ok();
    }
}

/// Resumes under the default `auto`. A processor tag in the plain order stays on the processor (with the reason
/// line). With a card: a processor tag in the checked order goes on wherever `auto` decides, as its line says; a
/// card tag resumed on the card keeps its stored trial; resumed on a PC without a card it goes on on the processor;
/// and a card tag at a size the processor's vector chain does not take (`KT_SIMD=scalar` stands for it) is refused
/// without a card with the plain message, the record unchanged.
#[test]
fn hunt_default_resumes() {
    let dir = results("default_resume");
    let r = dir.to_str().unwrap();
    let plain = ["--chain", "plain", "--reduce", "special", "--depth", "1e5"];
    let mut with_cpu = plain.to_vec();
    with_cpu.extend(["--device", "cpu"]);
    let o = kt(&hunt_args("1000", "16", "p", r, &with_cpu), false);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let o = kt(&hunt_args("1000", "32", "p", r, &plain), false);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("--device auto:") && out.contains("the hunt runs on the processor"), "{out}");
    let rec = record(&dir, "p");
    assert_eq!(rec["tests_minus"], 32);
    assert_eq!(rec["sessions"][1]["device"], "cpu");
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped the card cases: no graphics card");
        std::fs::remove_dir_all(&dir).ok();
        return;
    }
    let name = cards[0].name.as_str();
    // A processor tag in the checked order, resumed with the default: on the device the line names.
    let o = kt(&hunt_args("5000", "16", "q", r, &["--device", "cpu"]), false);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    assert_eq!(record(&dir, "q")["settings"]["chain"], "checked");
    let o = kt(&hunt_args("5000", "32", "q", r, &[]), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    let rec = record(&dir, "q");
    assert_eq!(rec["tests_minus"], 32);
    if out.contains(&format!("--device auto: the hunt runs on the graphics card {name}")) {
        assert_eq!(rec["sessions"][1]["device"], name);
    } else {
        assert!(out.contains("--device auto: the processor makes"), "{out}");
        assert_eq!(rec["sessions"][1]["device"], "cpu");
    }
    // A card tag: on the card again with its stored trial, then without a card on the processor.
    let o = kt(&hunt_args("5000", "16", "g", r, &["--device", "gpu"]), false);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let o = kt(&hunt_args("5000", "32", "g", r, &[]), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("the batch trial of this tag on") && !out.contains("batch trial on"), "{out}");
    assert_eq!(record(&dir, "g")["sessions"][1]["device"], name);
    let o = kt(&hunt_args("5000", "48", "g", r, &[]), true);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("no graphics card") && out.contains("the hunt runs on the processor"), "{out}");
    let rec = record(&dir, "g");
    assert_eq!(rec["tests_minus"], 48);
    assert_eq!(rec["sessions"][2]["device"], "cpu");
    // A card tag the processor's vector chain cannot take: without a card, the plain refusal.
    let o = kt_env(&hunt_args("5000", "16", "v", r, &["--device", "gpu"]), false, Some("scalar"));
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let before = std::fs::read(dir.join("v.json")).unwrap();
    let o = kt_env(&hunt_args("5000", "32", "v", r, &[]), true, Some("scalar"));
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("no graphics card") && out.contains("tag v uses the checked order"), "{out}");
    assert!(out.contains("needs the graphics card"), "{out}");
    assert_eq!(std::fs::read(dir.join("v.json")).unwrap(), before, "the record is unchanged");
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
    // At 125,000 digits the table takes three primes (T55); --primes 2 still gives the two-prime row, to compare.
    let o = kt(&["bench", "--device", "gpu", "--digits", "125000", "--squarings", "50"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("arithmetic: d = 30, length 2^15, outer passes [4], 11 local stages, work group 128, three primes"), "{out}");
    assert!(out.contains("batch 32"), "{out}");
    let o = kt(&["bench", "--device", "gpu", "--digits", "125000", "--squarings", "50", "--primes", "2"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("arithmetic: d = 21, length 2^16, outer passes [4], 12 local stages, work group 256\n"), "{out}");
    assert!(!out.contains("three primes"), "{out}");
}

/// With a card: `kt hunt record --digits 125000` with no option on the arithmetic runs on T55's three-prime row; its
/// lines and the record's arithmetic say so. A tag whose stored batch trial was made in another arithmetic (here
/// the two-prime row's text written into the record, as for a tag made before T55's rows) is resumed in the
/// table's arithmetic: one line says the arithmetic changed and the batch trial runs again; the verdicts do not
/// depend on it. About two minutes.
#[test]
fn hunt_gpu_three_primes_at_125000() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("three_primes");
    let r = dir.to_str().unwrap();
    let three = "d = 30, length 2^15, outer passes [4], 11 local stages, work group 128, three primes";
    let args = |tests: &'static str| hunt_args("125000", tests, "t", r, &["--depth", "1e6", "--device", "gpu"]);
    let o = kt(&args("16"), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains(&format!("the card's arithmetic at this size: {three}")), "{out}");
    assert!(out.contains("batch trial on"), "{out}");
    let rec = record(&dir, "t");
    assert_eq!(rec["tests_minus"], 16);
    assert_eq!(rec["device"]["arith"], three);
    assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
    // The tag as if made with two primes: resumed, the trial runs again in the table's arithmetic.
    let two = "d = 21, length 2^16, outer passes [4], 12 local stages, work group 256";
    let mut old = rec.clone();
    old["device"]["arith"] = serde_json::Value::from(two);
    std::fs::write(dir.join("t.json"), serde_json::to_string_pretty(&old).unwrap()).unwrap();
    let o = kt(&args("16"), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains(&format!("the card's arithmetic has changed since this tag's batch trial ({two})")), "{out}");
    assert!(out.contains("the batch trial is run again") && out.contains("batch trial on"), "{out}");
    assert!(!out.contains("the batch trial of this tag on"), "{out}");
    assert_eq!(record(&dir, "t")["tests_minus"], 16);
    std::fs::remove_dir_all(&dir).ok();
}

/// gfermat on the card from the command line: the hunt checks the card at its n and b, runs its batch trial, finds
/// 150^2048 + 1 in [140, 200) and writes a record that names the card; `kt estimate --device gpu` measures the card
/// (or with --no-trial gives no estimate); a level the card does not take is refused (cyclo-minus at n = 10 as well), and with no
/// card the hunt fails before its sieve.
#[test]
fn base_hunt_on_the_card() {
    let dir = results("base_nocard");
    let r = dir.to_str().unwrap();
    let range = ["--n", "11", "--b-lo", "140", "--b-hi", "200"];
    let o = kt(&[&["hunt", "record", "--kind", "gfermat"][..], &range, &["--tag", "g", "--results", r, "--device", "gpu"]].concat(), true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(!dir.join("g.json").exists() && !dir.join("sieve").join("g.sieve").exists(), "{out}");
    let o = kt(&["hunt", "record", "--kind", "cyclo-minus", "--n", "10", "--b-lo", "3", "--b-hi", "50", "--device", "gpu", "--results", r], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("does not take") && out.contains("n from 11 to 23"), "{out}");
    let o = kt(&["hunt", "record", "--kind", "gfermat", "--n", "9", "--b-lo", "2", "--b-hi", "50", "--device", "gpu", "--results", r], true);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("does not take") && out.contains("n from 11 to 23"), "{out}");
    std::fs::remove_dir_all(&dir).ok();
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("base_card");
    let r = dir.to_str().unwrap();
    let o = kt(&[&["hunt", "record", "--kind", "gfermat"][..], &range, &["--finds", "none", "--tag", "g", "--results", r, "--device", "gpu"]].concat(), false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    assert!(out.contains("passed its check of b^(2^n)+1 at n = 11") && out.contains("batch trial on"), "{out}");
    let rec = record(&dir, "g");
    assert_eq!(rec["settings"]["reduce_resolved"], "card");
    assert_eq!(rec["settings"]["chain"], "checked");
    assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str());
    assert_eq!(rec["twins"].as_array().unwrap().iter().map(|t| t["k"].as_str().unwrap()).collect::<Vec<_>>(), ["150"]);
    assert_eq!(rec["gerbicz_failures"], 0);
    // cyclo: the card is checked against GMP for both numbers before the hunt; the -1 number of b = 947 (its +1
    // number is prime) is tested on the card and counted in the session.
    let o = kt(&["hunt", "record", "--kind", "cyclo", "--n", "11", "--b-lo", "940", "--b-hi", "950", "--finds", "none", "--tag", "c", "--results", r, "--device", "gpu"], false);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    for label in ["b^(2^n)-b^(2^(n-1))+1", "b^(2^n)-b^(2^(n-1))-1"] {
        assert!(out.contains(&format!("passed its check of {label} at n = 11")), "{label}: {out}");
    }
    let rec = record(&dir, "c");
    assert_eq!(rec["tests_minus"], 1, "{rec}");
    let first = rec["next_index"].as_u64().unwrap();
    assert_eq!((rec["sessions"][0]["card_tests"].as_u64(), rec["sessions"][0]["card_to_processor"].as_u64()), (Some(first + 1), Some(0)), "{rec}");
    let o = kt(&[&["estimate", "--kind", "gfermat"][..], &range, &["--device", "gpu", "--json"]].concat(), false);
    let out = String::from_utf8_lossy(&o.stdout).to_string();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o));
    let v: serde_json::Value = serde_json::from_str(&out).unwrap();
    assert_eq!((v["device"].as_str(), v["rate_source"].as_str()), (Some("gpu"), Some("measured")), "{v}");
    assert!(v["rate"].as_f64().unwrap() > 0.0);
    let o = kt(&[&["estimate", "--kind", "gfermat"][..], &range, &["--device", "gpu", "--no-trial", "--json"]].concat(), false);
    let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert!(v["rate"].is_null(), "{v}");
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0, with a card: `kt hunt record --device gpu` for a sparse kind (gm-norm) and a spiral kind (gspiral) checks
/// the card's general engine against GMP at the hunt's size, runs a short trial, makes the tests on the card and
/// records the same finds as the processor's hunt, each certificate re-checked by `kt recheck`; the session names
/// the card and its counts. `kt estimate --device gpu` measures the card's rate for both.
#[test]
fn sparse_and_spiral_hunts_on_the_card() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("general_card");
    let r = dir.to_str().unwrap();
    let rows: [(&str, Vec<&str>); 2] = [
        ("gm-norm", vec!["--p-lo", "3", "--p-hi", "1300"]),
        ("gspiral", vec!["--l", "4", "--b", "118", "--a-lo", "0", "--a-hi", "1500"]),
    ];
    for (kind, range) in rows {
        // One fixed depth on both devices: from 0.8.0 `--depth auto` weighs a test by its device, so the two could sieve
        // to different depths and test the same finds in another order.
        let finds = |device: &str| {
            let tag = format!("{kind}_{device}");
            let o = kt(
                &[&["hunt", "record", "--kind", kind][..], &range, &["--finds", "none", "--depth", "1048576", "--tag", &tag, "--results", r, "--device", device]]
                    .concat(),
                false,
            );
            let out = text(&o);
            println!("{out}");
            assert_eq!(o.status.code(), Some(0), "{kind} {device}: {out}");
            (out, record(&dir, &tag))
        };
        let (_, cpu) = finds("cpu");
        let (out, gpu) = finds("gpu");
        // The check and the trial on the path the tests take: gm-norm's numbers on the three-term path, gspiral's on
        // the base-z path, each with the general engine checked as its fallback.
        let path = if kind == "gspiral" { "base-z path" } else { "three-term path" };
        assert!(out.contains(&format!("passed its check of the {path} and of the general engine (its fallback)")) && out.contains("trial on"), "{out}");
        assert!(out.contains(&format!("the card's arithmetic at this size: {path}, ")), "{out}");
        let ks = |rec: &serde_json::Value| rec["twins"].as_array().unwrap().iter().map(|t| t["k"].as_str().unwrap().to_string()).collect::<Vec<_>>();
        assert_eq!(ks(&gpu), ks(&cpu), "{kind}");
        assert!(!ks(&gpu).is_empty(), "{kind}: no find");
        assert_eq!((gpu["tests_plus"].clone(), gpu["rejected"].clone()), (cpu["tests_plus"].clone(), cpu["rejected"].clone()), "{kind}");
        let s = &gpu["sessions"][0];
        assert_eq!((s["device"].as_str(), s["simd"].as_str()), (Some(cards[0].name.as_str()), Some("card")), "{kind}");
        assert!(s["card_tests"].as_u64().unwrap() > 0 && s["card_to_processor"].is_u64(), "{kind}: {s}");
        assert!(gpu["device"]["tests_per_second"].as_f64().unwrap() > 0.0, "{kind}: {gpu}");
        assert!(gpu["device"]["arith"].as_str().unwrap().starts_with(&format!("{path}, ")), "{kind}: {}", gpu["device"]);
        assert_eq!(gpu["gerbicz_failures"], 0, "{kind}");
        for t in gpu["twins"].as_array().unwrap() {
            let c = dir.join(t["cert"].as_str().unwrap());
            let o = kt(&["recheck", c.to_str().unwrap()], false);
            assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
        }
        println!("{kind}: the largest find on the card has {} digits", gpu["twins"].as_array().unwrap().iter().map(|t| t["digits"].as_u64().unwrap()).max().unwrap());
        let o = kt(&[&["estimate", "--kind", kind][..], &range, &["--device", "gpu", "--json"]].concat(), false);
        assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
        let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(v["device"], "gpu", "{v}");
        let (rate, source) = if kind == "gspiral" { (&v["card_rate"], &v["card_rate_source"]) } else { (&v["rate"], &v["rate_source"]) };
        assert!(rate.as_f64().unwrap() > 0.0, "{v}");
        // Numbers this small: whole tests fit in the trial, so the rate is measured, not estimated from part of one.
        assert_eq!(source, "measured", "{v}");
        println!("{kind}: estimate on the card {:.1} tests/s ({source})", rate.as_f64().unwrap());
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// With a card: a gmult hunt (j = 3: no spiral shape, so no path made for its form) checks and times the card's
/// general engine only, and says so; the record's arithmetic names the general engine. The record of a roof hunt
/// names the three-term path.
#[test]
fn gmult_on_the_card_names_the_general_engine() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("gmult_card");
    let r = dir.to_str().unwrap();
    let rows: [(&str, Vec<&str>, &str, &str); 2] = [
        ("gmult", vec!["--l", "64", "--b", "104", "--j", "3", "--a-lo", "7777", "--a-hi", "7900"], "the general engine at", "general engine, D = "),
        ("roof", vec!["--digits", "1000"], "the three-term path and of the general engine (its fallback) at", "three-term path, D = "),
    ];
    for (kind, range, checked, arith) in rows {
        let o = kt(&[&["hunt", "record", "--kind", kind][..], &range, &["--max-tests", "8", "--depth", "65536", "--tag", kind, "--results", r, "--device", "gpu"]].concat(), false);
        let out = text(&o);
        println!("{out}");
        assert_eq!(o.status.code(), Some(0), "{kind}: {out}");
        assert!(out.contains(&format!("passed its check of {checked}")), "{kind}: {out}");
        assert!(out.contains(&format!("the card's arithmetic at this size: {arith}")), "{kind}: {out}");
        if kind == "gmult" {
            assert!(!out.contains("base-z path") && !out.contains("three-term path"), "{out}");
        }
        let rec = record(&dir, kind);
        assert!(rec["device"]["arith"].as_str().unwrap().starts_with(arith), "{kind}: {}", rec["device"]);
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0: the cost rule of `--depth auto` on the card, end to end, for one kind of each family: the card's hunt and
/// the processor's each sieve to their own depth (the card's test weighed at its seconds per test times the threads,
/// shown in the record's `sieve_value`), and over a whole small range both find the same numbers, as the finds of a
/// whole range do not depend on the depth.
#[test]
fn auto_depth_on_the_card() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("auto_card");
    let r = dir.to_str().unwrap();
    let rows: [(&str, Vec<&str>); 3] = [
        ("gfermat", vec!["--n", "11", "--b-lo", "140", "--b-hi", "400"]),
        ("gm-norm", vec!["--p-lo", "3", "--p-hi", "1300"]),
        ("gspiral", vec!["--l", "4", "--b", "118", "--a-lo", "0", "--a-hi", "1500"]),
    ];
    let mut found = 0;
    for (kind, range) in rows {
        let hunt = |device: &str| {
            let tag = format!("{kind}_{device}");
            let args = [&["hunt", "record", "--kind", kind][..], &range, &["--finds", "none", "--depth", "auto", "--tag", &tag, "--results", r, "--device", device]];
            let o = kt(&args.concat(), false);
            let out = text(&o);
            assert_eq!(o.status.code(), Some(0), "{kind} {device}: {out}");
            record(&dir, &tag)
        };
        let (cpu, gpu) = (hunt("cpu"), hunt("gpu"));
        let ks = |rec: &serde_json::Value| {
            let mut v: Vec<u64> = rec["twins"].as_array().unwrap().iter().map(|t| t["k"].as_str().unwrap().parse().unwrap()).collect();
            v.sort_unstable();
            v
        };
        assert_eq!(ks(&gpu), ks(&cpu), "{kind}: the same finds at the card's depth {} and the processor's {}", gpu["depth"], cpu["depth"]);
        found += ks(&gpu).len();
        for rec in [&cpu, &gpu] {
            assert!(rec["depth_rule"].as_str().unwrap().starts_with("cost rule of the base, sparse and spiral families"), "{kind}: {rec}");
            assert_eq!(rec["sieve_stages"][0]["to_p"], 65536, "{kind}");
        }
        let (rate, threads) = (gpu["device"]["tests_per_second"].as_f64().unwrap(), gpu["threads"].as_f64().unwrap());
        // V = threads / rate (each of these kinds has one member, so no later member's test is added).
        let v = gpu["sieve_value"].as_f64().unwrap();
        assert!((v - threads / rate).abs() <= 1e-9 * v, "{kind}: V {v}, threads {threads}, rate {rate}");
        println!("{kind}: card depth {}, processor depth {}, {} finds", gpu["depth"], cpu["depth"], ks(&gpu).len());
    }
    assert!(found > 0, "no find in any row");
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0: `--device gpu` for a sparse or spiral kind on a PC without a card fails before the sieve, with a plain
/// message and no record; `--device auto` gives the processor.
#[test]
fn sparse_and_spiral_gpu_without_card() {
    let dir = results("general_nocard");
    let r = dir.to_str().unwrap();
    for (kind, range) in [("roof", ["--m", "40", "--k-lo", "3", "--k-hi", "300"]), ("espiral", ["--l", "4", "--b", "100", "--a-lo", "50"])] {
        let extra: &[&str] = if kind == "espiral" { &["--a-hi", "300"] } else { &[] };
        let o = kt(&[&["hunt", "record", "--kind", kind][..], &range, extra, &["--finds", "none", "--tag", "n", "--results", r, "--device", "gpu"]].concat(), true);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(1), "{kind}: {out}");
        assert!(out.contains("no graphics card"), "{kind}: {out}");
        assert!(!dir.join("n.json").exists(), "{kind}: no record");
        let o = kt(&[&["hunt", "record", "--kind", kind][..], &range, extra, &["--finds", "none", "--tag", kind, "--results", r, "--device", "auto"]].concat(), true);
        assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
        let rec = record(&dir, kind);
        assert_eq!(rec["sessions"][0]["device"], "cpu", "{kind}");
        assert!(rec["sessions"][0].get("card_tests").is_none() && rec["device"].is_null(), "{kind}: {rec}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// One small hunt of each newer family (a whole range, one fixed depth, so that its finds do not depend on the
/// device): the kind, its range options.
fn newer_rows() -> [(&'static str, Vec<&'static str>); 3] {
    [
        ("gfermat", vec!["--n", "11", "--b-lo", "140", "--b-hi", "200"]),
        ("gm-norm", vec!["--p-lo", "3", "--p-hi", "1300"]),
        ("gspiral", vec!["--l", "4", "--b", "118", "--a-lo", "0", "--a-hi", "1500"]),
    ]
}

/// `kt` with `KT_TEST_AUTO_RATES` set (the rates `--device auto` compares in place of the measured ones), the card
/// ruled out where asked.
fn kt_rates(args: &[&str], no_card: bool, rates: &str) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_kt"));
    c.args(args).env("KT_TEST_AUTO_RATES", rates);
    if no_card {
        c.env("KT_GPU_OPENCL_LIBRARY", NO_LIBRARY);
    }
    c.output().expect("kt runs")
}

/// A hunt of one of [`newer_rows`] under `tag` in `dir`, with `extra` options; its output and record.
fn newer_hunt(kind: &str, range: &[&str], tag: &str, dir: &std::path::Path, extra: &[&str], run: &dyn Fn(&[&str]) -> Output) -> (String, serde_json::Value) {
    let r = dir.to_str().unwrap();
    let args = [&["hunt", "record", "--kind", kind][..], range, &["--finds", "none", "--depth", "1048576", "--tag", tag, "--results", r], extra].concat();
    let o = run(&args);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(0), "{kind} {tag}: {out}");
    (out, record(dir, tag))
}

/// The finds of a record, sorted.
fn finds_of(rec: &serde_json::Value) -> Vec<(String, u64)> {
    let mut v: Vec<(String, u64)> = rec["twins"].as_array().unwrap().iter().map(|t| (t["k"].as_str().unwrap().to_string(), t["m"].as_u64().unwrap())).collect();
    v.sort();
    v
}

/// 0.8.0, `--device auto` for the newer kinds at a small size: the processor, with one line that says why (no card;
/// with a card, a hunt this small is too little work to try it), the choice kept in the session and the record, and
/// the finds those of `--device cpu`.
#[test]
fn auto_small_newer_hunts_take_the_processor() {
    let dir = results("auto_small");
    for (kind, range) in newer_rows() {
        let (_, cpu) = newer_hunt(kind, &range, &format!("{kind}_cpu"), &dir, &["--device", "cpu"], &|a| kt(a, false));
        assert!(cpu.get("device_choice").is_none() && cpu["sessions"][0].get("device_choice").is_none(), "{kind}: {cpu}");
        for no_card in [true, false] {
            let tag = format!("{kind}_auto_{no_card}");
            let (out, rec) = newer_hunt(kind, &range, &tag, &dir, &[], &|a| kt(a, no_card));
            assert_eq!(out.matches("--device auto:").count(), 1, "{kind}: {out}");
            assert!(out.contains("the hunt runs on the processor"), "{kind}: {out}");
            let why = if no_card || kt_gpu::devices().is_empty() { "no graphics card" } else { "too little" };
            assert!(out.contains(why), "{kind} ({why}): {out}");
            assert_eq!(rec["sessions"][0]["device"], "cpu", "{kind}");
            let c = &rec["sessions"][0]["device_choice"];
            assert_eq!((c["asked"].as_str(), c["device"].as_str()), (Some("auto"), Some("cpu")), "{kind}: {rec}");
            assert!(c["why"].as_str().unwrap().contains(why), "{kind}: {c}");
            assert_eq!(&rec["device_choice"], c, "{kind}: the record keeps the choice of the session that made it");
            assert!(rec["device"].is_null(), "{kind}");
            assert_eq!(finds_of(&rec), finds_of(&cpu), "{kind}");
            assert_eq!((&rec["tests_plus"], &rec["tests_minus"]), (&cpu["tests_plus"], &cpu["tests_minus"]), "{kind}");
            // `kt estimate` (default auto) makes the same choice and says why.
            let o = kt(&[&["estimate", "--kind", kind][..], &range, &["--json"]].concat(), no_card);
            assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
            let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
            // The device the estimate names is the one of its choice; without a card it is the processor, said why.
            let c = &v["device_choice"];
            assert_eq!(v["device"], c["device"], "{kind}: {v}");
            assert_eq!(c["asked"], "auto", "{kind}: {v}");
            if no_card || kt_gpu::devices().is_empty() {
                assert_eq!(c["device"], "cpu", "{kind}: {v}");
                assert!(c["why"].as_str().unwrap().contains("no graphics card"), "{kind}: {v}");
            }
        }
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0, with a card: `--device auto` with rates that favour the card (injected in place of the measured ones)
/// runs the hunt on the card; with rates that favour the processor, after the card's trial, on the processor; both
/// say both rates and why, and find what `--device cpu` finds.
#[test]
fn auto_takes_the_faster_device() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("auto_faster");
    for (kind, range) in newer_rows() {
        let (_, cpu) = newer_hunt(kind, &range, &format!("{kind}_cpu"), &dir, &["--device", "cpu"], &|a| kt(a, false));
        let (out, rec) = newer_hunt(kind, &range, &format!("{kind}_card"), &dir, &[], &|a| kt_rates(a, false, "card=1000,cpu=0.001"));
        println!("{out}");
        assert!(out.contains(&format!("--device auto: the hunt runs on the graphics card {}: ", cards[0].name)), "{kind}: {out}");
        assert_eq!(rec["sessions"][0]["device"], cards[0].name.as_str(), "{kind}");
        let c = &rec["sessions"][0]["device_choice"];
        assert_eq!((c["device"].as_str(), c["card_tests_per_second"].as_f64(), c["cpu_tests_per_second"].as_f64()), (Some("gpu"), Some(1000.0), Some(0.001)), "{kind}: {c}");
        assert_eq!(c["card_rate_source"], "measured", "{kind}");
        assert_eq!(rec["device"]["name"], cards[0].name.as_str(), "{kind}");
        assert_eq!(finds_of(&rec), finds_of(&cpu), "{kind}");
        assert_eq!(rec["gerbicz_failures"], 0, "{kind}");
        let (out, rec) = newer_hunt(kind, &range, &format!("{kind}_proc"), &dir, &[], &|a| kt_rates(a, false, "card=0.01,cpu=1"));
        assert!(out.contains("trial on") || out.contains("batch trial on"), "{kind}: the card was tried: {out}");
        assert!(out.contains("--device auto: ") && out.contains("; the hunt runs on the processor"), "{kind}: {out}");
        let c = &rec["sessions"][0]["device_choice"];
        assert_eq!((c["device"].as_str(), c["card_tests_per_second"].as_f64(), c["cpu_tests_per_second"].as_f64()), (Some("cpu"), Some(0.01), Some(1.0)), "{kind}: {c}");
        assert_eq!((rec["sessions"][0]["device"].as_str(), rec["device"].is_null()), (Some("cpu"), true), "{kind}");
        assert_eq!(finds_of(&rec), finds_of(&cpu), "{kind}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0, with a card, two threads: the processor's rate compared is the one measured on all the hunt's threads,
/// not the threads over one thread's time. Injected: one test takes 1 s on one thread (scaled: 2 tests/s), the run on
/// both threads makes 1 test/s, the card 1.5: the scaled figure would take the processor, the measured one takes the
/// card, and the choice names its source. Where one test takes 40 s on one thread (over 30 s), the run on the threads
/// is skipped: the scaled figure decides (here against a card of 0.04 tests/s: the processor, though the injected
/// run on the threads, 0.01, would have taken the card), and the line and the record say so. Finds as on `cpu`.
#[test]
fn auto_compares_the_rate_on_the_hunts_threads() {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("auto_threads");
    for (kind, range) in newer_rows() {
        // Enough numbers that a 1 s test is under 5% of the hunt's predicted time (gfermat takes even b only).
        let range = if kind == "gfermat" { vec!["--n", "11", "--b-lo", "140", "--b-hi", "340"] } else { range };
        let two = ["--threads", "2"];
        let (_, cpu) = newer_hunt(kind, &range, &format!("{kind}_cpu"), &dir, &[&two[..], &["--device", "cpu"]].concat(), &|a| kt(a, false));
        let (out, rec) = newer_hunt(kind, &range, &format!("{kind}_m"), &dir, &two, &|a| kt_rates(a, false, "card=1.5,cpu1=1,cpuall=1"));
        assert!(out.contains("--device auto: the hunt runs on the graphics card"), "{kind}: {out}");
        let c = &rec["sessions"][0]["device_choice"];
        assert_eq!((c["device"].as_str(), c["cpu_tests_per_second"].as_f64()), (Some("gpu"), Some(1.0)), "{kind}: {c}");
        assert_eq!(c["cpu_rate_source"], "measured on the hunt's threads", "{kind}: {c}");
        assert!(c["why"].as_str().unwrap().contains("measured on the hunt's threads"), "{kind}: {c}");
        assert_eq!(finds_of(&rec), finds_of(&cpu), "{kind}");
        let (out, rec) = newer_hunt(kind, &range, &format!("{kind}_s"), &dir, &two, &|a| kt_rates(a, false, "card=0.04,cpu1=40,cpuall=0.01"));
        assert!(out.contains("; the hunt runs on the processor") && out.contains("longer than 30 s"), "{kind}: {out}");
        let c = &rec["sessions"][0]["device_choice"];
        assert_eq!((c["device"].as_str(), c["cpu_tests_per_second"].as_f64()), (Some("cpu"), Some(0.05)), "{kind}: {c}");
        assert_eq!(c["cpu_rate_source"], "scaled from one thread", "{kind}: {c}");
        assert_eq!(finds_of(&rec), finds_of(&cpu), "{kind}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// The kind of reason a `device_choice` gives, for comparing a hunt's with an estimate's (their figures differ).
fn reason_class(why: &str) -> &'static str {
    for (key, class) in [
        ("no graphics card", "no card"),
        ("too little", "tiny"),
        ("--reduce generic", "generic"),
        ("the card makes", "card faster or close"),
        ("the processor makes", "processor faster"),
    ] {
        if why.contains(key) {
            return class;
        }
    }
    "other"
}

/// 0.8.0: `kt estimate` (default auto) names the device `kt hunt` takes for the same arguments, by the same work
/// rule: a small whole range (tiny: the processor, no trial), a hunt capped by time, and a spiral hunt on two
/// threads (the estimate on the threads asked for).
#[test]
fn estimate_choice_equals_the_hunts() {
    let dir = results("auto_estimate");
    // (kind, options of both, the hunt's own, the estimate's own)
    type Case<'a> = (&'a str, Vec<&'a str>, Vec<&'a str>, Vec<&'a str>);
    let cases: [Case; 3] = [
        ("gfermat", vec!["--n", "11", "--b-lo", "140", "--b-hi", "200", "--finds", "none"], vec![], vec![]),
        ("gm-norm", vec!["--digits", "300"], vec!["--minutes", "0.05"], vec!["--hours", "0.000833"]),
        ("gspiral", vec!["--l", "4", "--b", "118", "--a-lo", "0", "--a-hi", "1500", "--finds", "none", "--threads", "2"], vec![], vec![]),
    ];
    for (i, (kind, common, hunt_only, est_only)) in cases.iter().enumerate() {
        let r = dir.to_str().unwrap();
        let tag = format!("e{i}");
        let o = kt(&[&["hunt", "record", "--kind", kind][..], common, hunt_only, &["--depth", "1048576", "--tag", &tag, "--results", r]].concat(), false);
        assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
        let hunt = record(&dir, &tag)["sessions"][0]["device_choice"].clone();
        let o = kt(&[&["estimate", "--kind", kind][..], common, est_only, &["--json"]].concat(), false);
        assert_eq!(o.status.code(), Some(0), "{kind}: {}", text(&o));
        let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        let est = &v["device_choice"];
        assert_eq!(hunt["device"], est["device"], "{kind}: hunt {hunt} estimate {est}");
        let (hw, ew) = (hunt["why"].as_str().unwrap(), est["why"].as_str().unwrap());
        assert_eq!(reason_class(hw), reason_class(ew), "{kind}: hunt '{hw}', estimate '{ew}'");
        assert_eq!(v["device"], est["device"], "{kind}");
        if *kind == "gspiral" {
            assert_eq!(v["threads"], 2, "{kind}: the estimate on the threads asked for");
        }
        if !kt_gpu::devices().is_empty() {
            assert_eq!(reason_class(ew), "tiny", "{kind}: {ew}");
        }
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0, with a card: the real measurement, no injected figure, for one kind of each family: both rates above 0
/// and finite, their sources named, the processor measured on the hunt's threads, and the device the one
/// [`decide`]'s rule gives for those rates (the card at 90% of the processor's rate or more). Each hunt is capped at
/// half a minute so it is not tiny.
#[test]
fn auto_measures_both_devices() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("auto_real");
    let r = dir.to_str().unwrap();
    // gfermat's run on one thread is a group of numbers on the checked test (seconds), so its cap is longer: one
    // run must stay under 5% of the hunt's time to be run on the threads.
    let mut on_threads = 0;
    for (kind, range, minutes) in [
        ("gfermat", vec!["--n", "11", "--b-lo", "1000", "--b-hi", "100000"], "3"),
        ("gm-norm", vec!["--digits", "300"], "0.5"),
        ("gspiral", vec!["--l", "64", "--b", "118", "--a-lo", "0", "--a-hi", "200000"], "0.5"),
    ] {
        let o = kt(&[&["hunt", "record", "--kind", kind][..], &range, &["--minutes", minutes, "--tag", kind, "--results", r]].concat(), false);
        let out = text(&o);
        assert_eq!(o.status.code(), Some(0), "{kind}: {out}");
        let c = record(&dir, kind)["sessions"][0]["device_choice"].clone();
        println!("{kind}: {c}");
        let (card, cpu) = (c["card_tests_per_second"].as_f64().unwrap(), c["cpu_tests_per_second"].as_f64().unwrap());
        assert!(card > 0.0 && card.is_finite() && cpu > 0.0 && cpu.is_finite(), "{kind}: {c}");
        // Under load one test can pass 5% of the hunt's time; then the fallback must be named with its reason. Under
        // load, too, a test's time on one thread can pass the budget of whole tests: then it is estimated from part of
        // a test and the run on all the threads is made from parts (its fallback named with its reason likewise).
        let why = c["why"].as_str().unwrap();
        match c["cpu_rate_source"].as_str() {
            Some("measured on the hunt's threads") | Some("measured on the hunt's threads, estimated from part of a test") => on_threads += 1,
            Some("scaled from one thread") => assert!(why.contains("not run on all the hunt's threads"), "{kind}: {c}"),
            Some("scaled from one thread, estimated from part of a test") => {
                assert!(why.contains("the run on all the hunt's threads gave no rate"), "{kind}: {c}")
            }
            _ => panic!("{kind}: no cpu_rate_source: {c}"),
        }
        assert!(["measured", "estimated from part of a test"].contains(&c["card_rate_source"].as_str().unwrap()), "{kind}: {c}");
        let want = if card >= cpu * 0.9 { "gpu" } else { "cpu" };
        assert_eq!(c["device"], want, "{kind}: {c}");
        assert!(out.contains("processor: ") && out.contains("tests/s on"), "{kind}: {out}");
    }
    assert!(on_threads >= 1, "the run on the hunt's threads was made for no family");
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0: where a hunt's range cannot be planned, the device event under auto says auto was asked and why the
/// processor was named (not "asked for (--device cpu)"), and the hunt ends with its own error.
#[test]
fn auto_with_a_range_that_cannot_be_planned() {
    let dir = results("auto_noplan");
    let r = dir.to_str().unwrap();
    for (kind, range) in [("gfermat", vec!["--n", "11", "--b-lo", "300", "--b-hi", "200"]), ("gm-norm", vec!["--p-lo", "900", "--p-hi", "800"])] {
        let o = kt(&[&["hunt", "record", "--kind", kind][..], &range, &["--tag", "x", "--results", r, "--progress", "json"]].concat(), false);
        assert_eq!(o.status.code(), Some(1), "{kind}: {}", text(&o));
        let out = String::from_utf8_lossy(&o.stdout);
        let dev: serde_json::Value = out.lines().filter_map(|l| serde_json::from_str::<serde_json::Value>(l).ok()).find(|v| v["event"] == "device").unwrap_or_else(|| panic!("{kind}: no device event: {out}"));
        assert_eq!(dev["asked"], "auto", "{kind}: {dev}");
        let why = dev["why"].as_str().unwrap();
        assert!(why.starts_with("--device auto: ") && !why.contains("--device cpu"), "{kind}: {why}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0, with a card: `--reduce generic` keeps a base hunt on the processor under auto, said why; and where one
/// test is more than 5% of the hunt's predicted time (injected: 1 s a test, two threads, about 30 numbers), the run
/// on the threads is skipped and the scaled figure decides, said so.
#[test]
fn auto_generic_and_the_share_skip() {
    if kt_gpu::devices().is_empty() {
        println!("skipped: no graphics card");
        return;
    }
    let dir = results("auto_generic");
    let range = vec!["--n", "11", "--b-lo", "140", "--b-hi", "200"];
    let (out, rec) = newer_hunt("gfermat", &range, "g", &dir, &["--reduce", "generic"], &|a| kt(a, false));
    assert!(out.contains("--device auto: --reduce generic runs GMP on the processor; the hunt runs on the processor"), "{out}");
    assert_eq!(rec["sessions"][0]["device_choice"]["device"], "cpu");
    let (out, rec) = newer_hunt("gfermat", &range, "s", &dir, &["--threads", "2"], &|a| kt_rates(a, false, "card=0.01,cpu1=1,cpuall=1000"));
    let c = &rec["sessions"][0]["device_choice"];
    assert_eq!(c["cpu_rate_source"], "scaled from one thread", "{c}");
    assert!(c["why"].as_str().unwrap().contains("more than 5%"), "{c}");
    assert!(out.contains("more than 5%"), "{out}");
    std::fs::remove_dir_all(&dir).ok();
}

/// 0.8.0: a resumed tag keeps the device of its last session under `--device auto`. A record made before this
/// change (on the processor, with no `device_choice`) goes on on the processor whatever the rates say, and its
/// record is unchanged but for the new session; with a card, a card tag goes on on the card whatever the rates say.
/// The finds are those of a hunt on the processor in one go.
#[test]
fn auto_resume_keeps_the_device() {
    let dir = results("auto_resume");
    let (kind, range) = ("gm-norm", vec!["--p-lo", "3", "--p-hi", "1300"]);
    let (_, whole) = newer_hunt(kind, &range, "whole", &dir, &["--device", "cpu"], &|a| kt(a, false));
    let half = (whole["tests_plus"].as_u64().unwrap() / 2).to_string();
    let (_, old) = newer_hunt(kind, &range, "old", &dir, &["--device", "cpu", "--max-tests", &half], &|a| kt(a, false));
    assert!(old.get("device_choice").is_none() && old["sessions"][0].get("device_choice").is_none());
    let (out, rec) = newer_hunt(kind, &range, "old", &dir, &[], &|a| kt_rates(a, false, "card=1000,cpu=0.001"));
    assert!(out.contains("--device auto: tag old ran on the processor in its last session"), "{out}");
    assert_eq!(rec["sessions"][1]["device"], "cpu");
    assert_eq!(rec["sessions"][1]["device_choice"]["kept"], true, "{rec}");
    assert!(rec.get("device_choice").is_none(), "the record of a tag made before keeps its fields");
    for key in ["settings", "depth", "survivors", "sieve_file", "candidates", "pair_digits"] {
        assert_eq!(rec[key], old[key], "{key}");
    }
    assert_eq!(finds_of(&rec), finds_of(&whole));
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("skipped the card tag: no graphics card");
        std::fs::remove_dir_all(&dir).ok();
        return;
    }
    let (_, made) = newer_hunt(kind, &range, "card", &dir, &["--device", "gpu", "--max-tests", &half], &|a| kt(a, false));
    assert!(made.get("device_choice").is_none(), "a record made with --device gpu has no device_choice");
    let (out, rec) = newer_hunt(kind, &range, "card", &dir, &[], &|a| kt_rates(a, false, "card=0.001,cpu=1000"));
    assert!(out.contains(&format!("--device auto: the hunt runs on the graphics card {}: tag card ran on the graphics card", cards[0].name)), "{out}");
    assert_eq!(rec["sessions"][1]["device"], cards[0].name.as_str());
    assert_eq!(rec["sessions"][1]["device_choice"]["kept"], true, "{rec}");
    assert_eq!(finds_of(&rec), finds_of(&whole));
    // A card tag resumed under auto where the card is gone: the processor, kept, with the reason; nothing lost.
    newer_hunt(kind, &range, "gone", &dir, &["--device", "gpu", "--max-tests", &half], &|a| kt(a, false));
    let (out, rec) = newer_hunt(kind, &range, "gone", &dir, &[], &|a| kt(a, true));
    assert!(out.contains("tag gone ran on the graphics card") && out.contains("no graphics card") && out.contains("; the hunt runs on the processor"), "{out}");
    let c = &rec["sessions"][1]["device_choice"];
    assert_eq!((c["device"].as_str(), c["kept"].as_bool()), (Some("cpu"), Some(true)), "{c}");
    assert_eq!(rec["sessions"][1]["device"], "cpu");
    assert_eq!(finds_of(&rec), finds_of(&whole));
    assert_eq!((&rec["tests_plus"], &rec["tests_minus"]), (&whole["tests_plus"], &whole["tests_minus"]));
    std::fs::remove_dir_all(&dir).ok();
}
