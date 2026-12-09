//! `kt devices`, `kt selftest --device gpu` and `kt bench --device gpu` run from the built program. The hook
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
