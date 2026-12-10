//! The program as installed: a copy of the built `kt` in a folder outside the repository, run from a working
//! folder of its own with KT_RESULTS unset, writes its records to `kt-results` there and finds `--k table:D` in
//! the table built into it; with KT_RESULTS set, the records go there.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn text(o: &Output) -> String {
    format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
}

/// A folder of the system's temporary folder (outside the repository), empty.
fn outside(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("kt_installed_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(exe: &Path, cwd: &Path, args: &[&str], results_env: Option<&Path>) -> Output {
    let mut c = Command::new(exe);
    c.args(args).current_dir(cwd).env_remove("KT_RESULTS");
    if let Some(r) = results_env {
        c.env("KT_RESULTS", r);
    }
    c.output().expect("kt runs")
}

#[test]
fn installed_program_writes_to_kt_results_and_has_the_table() {
    let built = PathBuf::from(env!("CARGO_BIN_EXE_kt"));
    let place = outside("program");
    let exe = place.join(built.file_name().unwrap());
    std::fs::copy(&built, &exe).unwrap();
    let work = outside("work");
    // A record hunt on the processor, no --results.
    let o = run(&exe, &work, &["hunt", "record", "--digits", "300", "--max-tests", "16", "--tag", "r", "--device", "cpu"], None);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    let folder = work.join("kt-results");
    assert!(out.contains(&format!("[r] results folder: {}", folder.display())), "{out}");
    assert!(folder.join("r.json").exists(), "the record is in kt-results of the working folder");
    // A family hunt with the table's k of 3 digits (462), from the table built into the program.
    let o = run(&exe, &work, &["hunt", "family", "--k", "table:3", "--digits", "300", "--max-tests", "4", "--device", "cpu"], None);
    let out = text(&o);
    println!("{out}");
    assert_eq!(o.status.code(), Some(0), "{out}");
    let rec = std::fs::read_to_string(folder.join("family_table3_300d_s0.json")).unwrap();
    assert!(rec.contains("462"), "{rec}");
    // A size the table has no k for: the error names the built-in table.
    let o = run(&exe, &work, &["sieve", "family", "--k", "table:99999", "--digits", "300", "--to", "1e4"], None);
    let out = text(&o);
    assert_eq!(o.status.code(), Some(1), "{out}");
    assert!(out.contains("the built-in table") && out.contains("no table k for 99999 digits"), "{out}");
    // KT_RESULTS set: the records go there, for the copy and for the program in the repository alike.
    for (name, program) in [("copy", exe.as_path()), ("built", built.as_path())] {
        let chosen = outside(&format!("env_{name}"));
        let o = run(program, &work, &["hunt", "record", "--digits", "300", "--max-tests", "16", "--tag", "e", "--device", "cpu"], Some(&chosen));
        let out = text(&o);
        assert_eq!(o.status.code(), Some(0), "{name}: {out}");
        assert!(out.contains(&format!("[e] results folder: {}", chosen.display())), "{name}: {out}");
        assert!(chosen.join("e.json").exists(), "{name}: the record is in KT_RESULTS");
        std::fs::remove_dir_all(&chosen).ok();
    }
    assert!(!folder.join("e.json").exists());
    std::fs::remove_dir_all(&place).ok();
    std::fs::remove_dir_all(&work).ok();
}
