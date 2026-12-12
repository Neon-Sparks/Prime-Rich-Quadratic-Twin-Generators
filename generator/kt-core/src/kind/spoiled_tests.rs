//! Certificates with one field changed are refused by the program's own re-check and by the separate checker
//! (`software/recheck_cert.py`) in both its arithmetics (GMP, and Python's own integers with `--no-gmp`); the good
//! certificate they were made from is accepted by all three. For the kinds of K·2^m ± 1 (`kt-cert-2`): each
//! member's x or a replaced by one that fails its conditions, and K, m and the digit count. For the base kinds
//! (`kt-base-cert-1`): the q list (a prime left out, one added, one replaced), each base a, the Morrison P and Q,
//! and b, n and the digit count. For roof and gm-norm (`kt-sparse-cert-1`): each field, as em-norm has in
//! [`super::sparse_proof`].

use super::base::{is_prime_u64, BaseKind, CYCLO, CYCLO_MINUS, CYCLO_PLUS, GFERMAT};
use super::base_proof::{self, prove_member, trial_factor, verify_base_certificate, BaseCertificate, MemberProof};
use super::sparse::{GM_NORM, ROOF};
use super::sparse_proof::{self, test_member, verify_sparse_certificate, SparseCertificate};
use super::*;
use crate::proof::{llr, proth};
use rug::integer::IsPrime;
use std::path::PathBuf;

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

/// The program's own re-check of a certificate's text (as `kt recheck` does it for these three formats).
fn rust_accepts(text: &str) -> bool {
    if text.contains("format = kt-cert-2\n") {
        KindCertificate::from_text(text).is_ok_and(|c| verify_kind_certificate(&c))
    } else if text.contains("format = kt-base-cert-1\n") {
        // On one thread, and on several with the same decision.
        BaseCertificate::from_text(text).is_ok_and(|c| {
            let one = verify_base_certificate(&c);
            assert_eq!(base_proof::verify_base_certificate_with(&c, 4), one, "4 threads decide otherwise than one:\n{text}");
            one
        })
    } else if text.contains("format = kt-sparse-cert-1\n") {
        SparseCertificate::from_text(text).is_ok_and(|c| verify_sparse_certificate(&c))
    } else {
        panic!("not a format of these tests: {text}")
    }
}

/// The separate checker on these files in one arithmetic: whether it accepts each one.
fn python_accepts(files: &[PathBuf], no_gmp: bool) -> Vec<bool> {
    let mut out = Vec::new();
    for chunk in files.chunks(200) {
        let o = std::process::Command::new("python")
            .arg("software/recheck_cert.py")
            .args(if no_gmp { &["--no-gmp"][..] } else { &[][..] })
            .args(chunk)
            .current_dir(repo_root())
            .output()
            .expect("python runs");
        let err = String::from_utf8_lossy(&o.stderr);
        let named = if no_gmp { "arithmetic: Python integers (no GMP" } else { "arithmetic: GMP" };
        assert!(err.contains(named), "{err}");
        out.extend(String::from_utf8_lossy(&o.stdout).lines().map(|l| l.starts_with("OK ")));
    }
    assert_eq!(out.len(), files.len(), "one line per file");
    out
}

/// Every good text accepted and every spoiled one refused by the re-check and by the checker in both arithmetics.
fn judge(name: &str, good: &[String], spoiled: &[(String, String)]) {
    let dir = std::env::temp_dir().join(format!("kt_spoiled_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut files = Vec::new();
    let mut want = Vec::new();
    let mut what = Vec::new();
    for (i, t) in good.iter().enumerate() {
        assert!(rust_accepts(t), "{name}: the re-check refuses a good certificate:\n{t}");
        files.push(dir.join(format!("good{i}.cert")));
        std::fs::write(files.last().unwrap(), t).unwrap();
        want.push(true);
        what.push("good".to_string());
    }
    for (i, (w, t)) in spoiled.iter().enumerate() {
        assert!(!rust_accepts(t), "{name}: the re-check accepts a certificate with {w} changed:\n{t}");
        files.push(dir.join(format!("bad{i}.cert")));
        std::fs::write(files.last().unwrap(), t).unwrap();
        want.push(false);
        what.push(w.clone());
    }
    for no_gmp in [false, true] {
        let got = python_accepts(&files, no_gmp);
        for ((g, w), label) in got.iter().zip(&want).zip(&what) {
            assert_eq!(g, w, "{name}, no_gmp = {no_gmp}: the checker's verdict on {label}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The smallest tag of at least 3 that fails its member's conditions: for K·2^m − 1 an x without Jacobi
/// ((x − 2)/N) = 1 and ((x + 2)/N) = −1, for K·2^m + 1 an a without Jacobi (a/N) = −1.
fn failing_tag(n: &Integer, minus: bool) -> u32 {
    (3u32..)
        .find(|&t| {
            let t = Integer::from(t);
            if minus {
                !(Integer::from(&t - 2u32).jacobi(n) == 1 && Integer::from(&t + 2u32).jacobi(n) == -1)
            } else {
                t.jacobi(n) != -1
            }
        })
        .unwrap()
}

#[test]
fn kinds_of_k_two_m_with_one_field_changed() {
    let m = 64u32;
    let mut good = Vec::new();
    let mut spoiled = Vec::new();
    for name in ["riesel", "proth", "cunningham2", "twin-sophie", "chain3", "chain3-2", "bitwin"] {
        let kind = by_name(name).unwrap();
        let f = (3u64..)
            .step_by(2)
            .map(|k| Form { k: Integer::from(k), m })
            .find(|f| kind.members().iter().all(|mb| mb.value(f).is_probably_prime(30) != IsPrime::No))
            .unwrap();
        let tags: Vec<u32> = kind
            .members()
            .iter()
            .map(|mb| if mb.is_minus() { llr(&mb.form(&f)).unwrap().x } else { proth(&mb.form(&f)).unwrap().base })
            .collect();
        let c = KindCertificate::new(name, kind.members(), &f, &tags, 0.5);
        good.push(c.to_text());
        for (i, mb) in kind.members().iter().enumerate() {
            for t in [failing_tag(&mb.value(&f), mb.is_minus()), 2] {
                let mut b = c.clone();
                b.members[i].1 = t;
                spoiled.push((format!("{name} member {i}'s tag (to {t})"), b.to_text()));
            }
        }
        let mut b = c.clone();
        b.k += 2u32;
        spoiled.push((format!("{name} K"), b.to_text()));
        let mut b = c.clone();
        b.m += 1;
        spoiled.push((format!("{name} m"), b.to_text()));
        let mut b = c.clone();
        b.digits += 1;
        spoiled.push((format!("{name} digits"), b.to_text()));
    }
    assert_eq!(good.len(), 7);
    judge("k2m", &good, &spoiled);
}

/// The first b from 2 whose members of `kind` at n are all probable primes, with two or more primes in b for a
/// kind proved by N − 1 (so that the q list has a prime to leave out).
fn base_find(kind: &BaseKind, n: u32) -> u64 {
    (2u64..)
        .filter(|&b| kind.name() != "gfermat" || b % 2 == 0)
        .find(|&b| {
            kind.members().iter().all(|m| m.value(b, n).is_probably_prime(30) != IsPrime::No)
                && (kind.name() == "cyclo-minus" || trial_factor(b).len() >= 2)
        })
        .unwrap()
}

#[test]
fn base_kinds_with_one_field_changed() {
    let mut good = Vec::new();
    let mut spoiled = Vec::new();
    for (kind, n) in [(&GFERMAT, 3u32), (&CYCLO_PLUS, 4), (&CYCLO_MINUS, 4), (&CYCLO, 3)] {
        let name = kind.name();
        let b = base_find(kind, n);
        let proofs: Vec<MemberProof> = kind
            .members()
            .iter()
            .map(|&m| match prove_member(m, b, n).unwrap() {
                base_proof::Verdict::Prime(p) => p,
                base_proof::Verdict::Composite => panic!("{name} b = {b}"),
            })
            .collect();
        let c = BaseCertificate::new(kind, b, n, &proofs, 0.5);
        good.push(c.to_text());
        let mut spoil = |what: String, f: &dyn Fn(&mut BaseCertificate)| {
            let mut x = c.clone();
            f(&mut x);
            spoiled.push((format!("{name} {what}"), x.to_text()));
        };
        for (i, (m, proof)) in c.members.iter().enumerate() {
            let v = m.value(b, n);
            match proof.clone() {
                MemberProof::Pocklington(w) => {
                    let other = (3u64..).find(|&q| !b.is_multiple_of(q) && is_prime_u64(q)).unwrap();
                    let added = (w.last().unwrap().0 + 1..).find(|&q| !b.is_multiple_of(q) && is_prime_u64(q)).unwrap();
                    let w1 = w[1..].to_vec();
                    spoil(format!("member {i}: a prime of F left out"), &|x| x.members[i].1 = MemberProof::Pocklington(w1.clone()));
                    let mut w2 = w.clone();
                    w2.push((added, 2));
                    spoil(format!("member {i}: a prime added"), &|x| x.members[i].1 = MemberProof::Pocklington(w2.clone()));
                    let mut w3 = w.clone();
                    w3[0].0 = other;
                    spoil(format!("member {i}: a prime replaced"), &|x| x.members[i].1 = MemberProof::Pocklington(w3.clone()));
                    for j in 0..w.len() {
                        let mut w4 = w.clone();
                        w4[j].1 = 1;
                        spoil(format!("member {i}: base {j}"), &|x| x.members[i].1 = MemberProof::Pocklington(w4.clone()));
                    }
                }
                MemberProof::Morrison { p, q } => {
                    let fails = |pp: u32, qq: u32| {
                        (Integer::from(pp) * pp - Integer::from(qq) * 4u32).jacobi(&v) != -1
                    };
                    let p2 = (1u32..).find(|&pp| fails(pp, q)).unwrap();
                    let q2 = (1u32..).find(|&qq| fails(p, qq)).unwrap();
                    spoil(format!("member {i}: Morrison P (to {p2})"), &|x| x.members[i].1 = MemberProof::Morrison { p: p2, q });
                    spoil(format!("member {i}: Morrison Q (to {q2})"), &|x| x.members[i].1 = MemberProof::Morrison { p, q: q2 });
                }
            }
        }
        spoil("b".into(), &|x| x.b += 2);
        spoil("n".into(), &|x| x.n += 1);
        spoil("digits".into(), &|x| x.digits += 1);
        // The member's line names the other proof (a Pocklington member written as Morrison or back).
        let swapped = match &c.members[0].1 {
            MemberProof::Pocklington(_) => MemberProof::Morrison { p: 1, q: 2 },
            MemberProof::Morrison { .. } => MemberProof::Pocklington(vec![(2, 3)]),
        };
        spoil("the proof of member 0".into(), &|x| x.members[0].1 = swapped.clone());
    }
    judge("base", &good, &spoiled);
}

#[test]
fn roof_and_gm_norm_with_one_field_changed() {
    let mut good = Vec::new();
    let mut spoiled = Vec::new();
    let m = 64u32;
    let k = (3u64..)
        .step_by(3)
        .find(|&k| ROOF.value(m, k).is_probably_prime(30) != IsPrime::No)
        .unwrap();
    for (kind, level, c) in [(&ROOF, m, k), (&GM_NORM, 0, 113u64)] {
        let name = kind.name();
        let sparse_proof::Verdict::Prime { a } = test_member(kind, level, c).unwrap().0 else { panic!("{name} {c}") };
        let cert = SparseCertificate::new(kind, level, c, a, 0.5);
        let text = cert.to_text();
        good.push(text.clone());
        let n = kind.value(level, c);
        let wrong_a = (3u32..).find(|&x| Integer::from(x).jacobi(&n) != -1).unwrap();
        let mut spoil = |what: &str, f: &dyn Fn(&mut SparseCertificate)| {
            let mut x = cert.clone();
            f(&mut x);
            spoiled.push((format!("{name} {what}"), x.to_text()));
        };
        if name == "roof" {
            spoil("m", &|x| x.level += 1);
            spoil("k (another multiple of 3)", &|x| x.c += 3);
            spoil("k (not a multiple of 3)", &|x| x.c += 1);
        } else {
            spoil("p (another prime)", &|x| x.c = 127);
            spoil("p (not a prime)", &|x| x.c = 115);
        }
        spoil("e up", &|x| x.f_exp += 1);
        spoil("e down", &|x| x.f_exp -= 1);
        spoil("a (Jacobi not -1)", &|x| x.a = wrong_a);
        spoil("a = 1", &|x| x.a = 1);
        spoil("digits", &|x| x.digits += 1);
        // The member line with the other sign.
        let (from, to) = if name == "roof" { ("2^(2m)-k*2^m+1", "2^(2m)+k*2^m+1") } else { ("2^p-2^((p+1)/2)+1", "2^p+2^((p+1)/2)+1") };
        assert!(text.contains(from), "{text}");
        spoiled.push((format!("{name} the sign of the member line"), text.replace(from, to)));
    }
    judge("sparse", &good, &spoiled);
}
