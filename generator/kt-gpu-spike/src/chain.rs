//! T50: whole checked Fermat tests to base 3 of N = K·2^m − 1 on the card (mode `chain`), with the candidates
//! (mode `cands`), the processor's verdicts (mode `cpu`) and plain GMP residues (mode `gmpres`) beside it.
//!
//! The test is `kt`'s checked test (`fermat_batch` in kt-core): x_0 = 3^K mod N, m squarings, probable prime iff
//! x_m ≡ 9. With (r, t, L) = `gerbicz_blocks(m)` the head of r squarings runs with GMP on the processor; then t
//! blocks of L squarings on the card, and after block i, d_i = d_{i−1}·x_{r+iL} (d_0 = x_r), on the card too.
//! The check d_t ≡ x_r·d_{t−1}^(2^L) runs on the card as well (L more squarings and one product); a zero d_t
//! counts as a failed check, and a number whose check fails is tested again with GMP.
//!
//! The card keeps every value in R-form: a residue x is held as x·R mod N, since its squaring is
//! z ← z²·R^(−1) and its product z ← z·y·R^(−1). Squarings and products of R-forms are R-forms of the true
//! squares and products, so the start value x_r is sent as x_r·R, the check compares two R-forms (the map is a
//! bijection), and the end is compared with 9·R.

use crate::{power_sampler, run, Kn};
use kt_core::family::Form;
use kt_core::proof::{fermat_batch, gerbicz_blocks, vfft_lanes};
use kt_core::sieve::{RecordSieve, Sieve};
use opencl3::command_queue::CommandQueue;
use opencl3::context::Context;
use opencl3::kernel::Kernel;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_mem, cl_uint};
use rug::Integer;
use serde_json::{json, Value};
use std::ptr;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// The card's digit buffers a chain uses: the chain (Z) and the product's second factor (B) of the variant's
/// card, and four more of the same size: the start value x_r (S), the running product d (D), d_{t−1} (Bef),
/// the chain's last residue x_m (End).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Buf {
    Z,
    B,
    S,
    D,
    Bef,
    End,
}

const PAIRS: [(Buf, Buf); 10] = [
    (Buf::Z, Buf::B),
    (Buf::D, Buf::Bef),
    (Buf::D, Buf::Z),
    (Buf::Z, Buf::D),
    (Buf::B, Buf::Z),
    (Buf::Z, Buf::End),
    (Buf::Bef, Buf::Z),
    (Buf::S, Buf::B),
    (Buf::Z, Buf::S),
    (Buf::End, Buf::Z),
];

const COPY_SRC: &str =
    "__kernel void copyw(__global const uint* s, __global uint* d) { size_t i = get_global_id(0); d[i] = s[i]; }";

/// The four extra buffers and a copy kernel for every pair the chain uses.
pub struct Extra {
    _bufs: Vec<Buffer<cl_uint>>,
    copies: Vec<((Buf, Buf), Kn)>,
    _prog: Program,
}

impl Extra {
    /// `z` and `b` are the variant's own buffers; `words` their size in 32-bit words.
    pub fn new(ctx: &Context, z: cl_mem, b: cl_mem, words: usize) -> Extra {
        let prog = Program::create_and_build_from_source(ctx, COPY_SRC, "")
            .unwrap_or_else(|log| panic!("copy kernel build failed:\n{log}"));
        let bufs: Vec<Buffer<cl_uint>> = (0..4)
            .map(|_| unsafe {
                Buffer::<cl_uint>::create(ctx, CL_MEM_READ_WRITE, words, ptr::null_mut()).expect("buffer")
            })
            .collect();
        let mem = |w: Buf| -> cl_mem {
            match w {
                Buf::Z => z,
                Buf::B => b,
                Buf::S => bufs[0].get(),
                Buf::D => bufs[1].get(),
                Buf::Bef => bufs[2].get(),
                Buf::End => bufs[3].get(),
            }
        };
        let copies = PAIRS
            .iter()
            .map(|&(from, to)| {
                let k = Kernel::create(&prog, "copyw").expect("kernel");
                unsafe {
                    k.set_arg(0, &mem(from)).unwrap();
                    k.set_arg(1, &mem(to)).unwrap();
                }
                ((from, to), (k, words, None))
            })
            .collect();
        Extra { _bufs: bufs, copies, _prog: prog }
    }

    pub fn copy(&self, queue: &CommandQueue, from: Buf, to: Buf) {
        let k = &self.copies.iter().find(|(p, _)| *p == (from, to)).expect("copy pair not prepared").1;
        let l = [256usize, 64, 32].into_iter().find(|l| k.1 % l == 0);
        run(queue, k, l);
    }
}

/// What a variant's card offers the chain.
pub trait ChainCard {
    fn batch(&self) -> usize;
    fn m(&self) -> u32;
    /// R = 2^rbits.
    fn rbits(&self) -> u32;
    /// The K of the numbers (exactly `batch` of them).
    fn set_ks(&mut self, ks: &[u64]);
    /// Z <- the values (each in [0, N)).
    fn load_z(&mut self, vals: &[Integer]);
    /// The values in Z (not reduced, possibly negative).
    fn read_z(&self) -> Vec<Integer>;
    fn square(&self);
    /// Z <- Z·B·R^(−1).
    fn product(&self);
    fn copy(&self, from: Buf, to: Buf);
    fn flush(&self);
    fn finish(&self);
    /// Test only: overwrite one digit of number `nb` in Z (waits for the queue).
    fn inject(&mut self, nb: usize);
    fn name(&self) -> String;
    fn describe(&self) -> String;
}

pub fn n_of(k: u64, m: u32) -> Integer {
    (Integer::from(k) << m) - 1u32
}

fn modn(x: &Integer, n: &Integer) -> Integer {
    let mut r = Integer::from(x % n);
    if r < 0 {
        r += n;
    }
    r
}

fn threads() -> usize {
    std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
}

/// Runs f(i) for i in 0..count on `th` threads; results in order.
fn par_map<T: Send, F: Fn(usize) -> T + Sync>(count: usize, th: usize, f: F) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..count).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..th.max(1).min(count.max(1)) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= count {
                    break;
                }
                let v = f(i);
                out.lock().unwrap()[i] = Some(v);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|o| o.unwrap()).collect()
}

/// x_r·R mod N: 3^K, the head of r squarings with GMP, then into R-form.
fn start_values(ks: &[u64], m: u32, head: u32, rbits: u32, th: usize) -> Vec<Integer> {
    par_map(ks.len(), th, |i| {
        let n = n_of(ks[i], m);
        let mut x = Integer::from(3).pow_mod(&Integer::from(ks[i]), &n).expect("positive exponent");
        for _ in 0..head {
            x.square_mut();
            x %= &n;
        }
        x <<= rbits;
        x %= &n;
        x
    })
}

/// The plain test with GMP: 3^(N+1) ≡ 9 (mod N).
pub fn gmp_fermat(k: u64, m: u32) -> bool {
    let n = n_of(k, m);
    let e = Integer::from(&n + 1u32);
    Integer::from(3).pow_mod(&e, &n).expect("positive exponent") == 9
}

fn squarings<C: ChainCard>(card: &C, count: u32) {
    for i in 0..count {
        card.square();
        if i % 64 == 63 {
            card.flush();
        }
    }
}

/// One batch on the card: (right side of the check, d_t, x_m), as raw R-form values.
fn run_batch<C: ChainCard>(
    card: &mut C,
    ks: &[u64],
    xr: &[Integer],
    (_, t, l): (u32, u32, u32),
    fault: Option<(usize, u32)>,
) -> (Vec<Integer>, Vec<Integer>, Vec<Integer>) {
    card.set_ks(ks);
    card.load_z(xr);
    card.copy(Buf::Z, Buf::S);
    card.copy(Buf::Z, Buf::D);
    for blk in 1..=t {
        squarings(card, l);
        if let Some((nb, at)) = fault {
            if at == blk {
                card.inject(nb);
            }
        }
        card.copy(Buf::Z, Buf::B);
        if blk == t {
            card.copy(Buf::D, Buf::Bef);
        }
        card.copy(Buf::D, Buf::Z);
        card.product();
        card.copy(Buf::Z, Buf::D);
        card.copy(Buf::B, Buf::Z);
        card.flush();
    }
    // The check: d_{t-1}^(2^L)·x_r against d_t.
    card.copy(Buf::Z, Buf::End);
    card.copy(Buf::Bef, Buf::Z);
    match fault {
        Some((nb, at)) if at == t + 1 => {
            squarings(card, l / 2);
            card.inject(nb);
            squarings(card, l - l / 2);
        }
        _ => squarings(card, l),
    }
    card.copy(Buf::S, Buf::B);
    card.product();
    card.finish();
    let right = card.read_z();
    card.copy(Buf::D, Buf::Z);
    let dt = card.read_z();
    card.copy(Buf::End, Buf::Z);
    let end = card.read_z();
    (right, dt, end)
}

pub struct ChainOpts {
    pub variant: String,
    pub size: String,
    pub fault: Option<(usize, u32)>,
    /// Write the whole residue x_m of the first `keep` candidates to `res`.
    pub keep: usize,
    pub res: Option<String>,
    pub out: Option<String>,
    pub power: bool,
}

#[derive(Clone)]
struct Outcome {
    k: u64,
    prp: bool,
    check_ok: bool,
    retest: Option<bool>,
    residue: Option<Integer>,
}

/// Whole checked tests of `ks` (chunks of the card's batch; the last chunk is filled up with repeats of the
/// first candidates, whose verdicts must equal the first ones). Returns true if nothing went wrong that the
/// run itself can see (every check passed or its GMP retest was made, repeats agree).
pub fn run_chain<C: ChainCard>(card: &mut C, ks: &[u64], o: &ChainOpts) -> bool {
    let (m, b, rbits) = (card.m(), card.batch(), card.rbits());
    let blocks = gerbicz_blocks(m);
    let (head, t, l) = blocks;
    let nbatch = ks.len().div_ceil(b);
    let padded: Vec<u64> = (0..nbatch * b).map(|i| ks[i % ks.len()]).collect();
    let th = threads();
    println!(
        "chain {} {}: {}; m = {m}, R = 2^{rbits}, blocks r = {head}, t = {t}, L = {l}; {} candidates in {nbatch} batches of {b} ({} tests with repeats); fault {:?}",
        o.variant, o.size, card.describe(), ks.len(), padded.len(), o.fault
    );
    // Wake the card (it needs about 0.25 s to reach its speed after a pause): a few squarings of garbage.
    card.set_ks(&padded[..b]);
    card.load_z(&vec![Integer::from(5); b]);
    squarings(card, 200);
    card.finish();

    let stop = Arc::new(AtomicBool::new(false));
    let sampler = if o.power { Some(power_sampler(stop.clone(), 1000)) } else { None };
    let t0 = Instant::now();
    let mut outcomes: Vec<Outcome> = Vec::new();
    let mut fault = o.fault;
    let mut next = Some(start_values(&padded[..b], m, head, rbits, th));
    for j in 0..nbatch {
        let cur = &padded[j * b..(j + 1) * b];
        let xr = next.take().unwrap();
        let (raw, upcoming) = std::thread::scope(|s| {
            // The next batch's start values on the processor while the card runs this one.
            let h = (j + 1 < nbatch).then(|| {
                let nx = &padded[(j + 1) * b..(j + 2) * b];
                s.spawn(move || start_values(nx, m, head, rbits, th.saturating_sub(1).max(1)))
            });
            let raw = run_batch(card, cur, &xr, blocks, fault.take());
            (raw, h.map(|h| h.join().unwrap()))
        });
        next = upcoming;
        let (right, dt, end) = raw;
        let base = j * b;
        let got = par_map(b, th, |i| {
            let k = cur[i];
            let n = n_of(k, m);
            let r = Integer::from(1) << rbits;
            let r = r % &n;
            let dtn = modn(&dt[i], &n);
            let check_ok = modn(&right[i], &n) == dtn && dtn != 0;
            let endn = modn(&end[i], &n);
            let prp = endn == Integer::from(&r * 9u32) % &n;
            let residue = (base + i < o.keep).then(|| {
                let rinv = r.clone().invert(&n).expect("odd N");
                Integer::from(&endn * &rinv) % &n
            });
            Outcome { k, prp, check_ok, retest: None, residue }
        });
        for g in got.iter().filter(|g| !g.check_ok) {
            println!("  check FAILED for K = {} (batch {j}); it is tested again with GMP after the card's run", g.k);
        }
        outcomes.extend(got);
    }
    let wall = t0.elapsed().as_secs_f64();
    stop.store(true, Ordering::Relaxed);
    let watts = sampler.map(|h| h.join().unwrap()).unwrap_or_default();
    // A failed check: the verdict is GMP's. Done after the timed run (the processor would do it beside the
    // card in a hunt), on every thread, and timed apart.
    let t1 = Instant::now();
    let bad: Vec<usize> = (0..outcomes.len()).filter(|&i| !outcomes[i].check_ok).collect();
    let again = par_map(bad.len(), th, |i| gmp_fermat(outcomes[bad[i]].k, m));
    for (&i, v) in bad.iter().zip(again) {
        outcomes[i].retest = Some(v);
    }
    let retest_s = t1.elapsed().as_secs_f64();

    let verdict = |x: &Outcome| x.retest.unwrap_or(x.prp);
    let real = &outcomes[..ks.len()];
    let mut ok = true;
    let mut repeat_mismatch = 0;
    for (i, x) in outcomes.iter().enumerate().skip(ks.len()) {
        if verdict(x) != verdict(&real[i % ks.len()]) {
            println!("  repeat of K = {} gives another verdict", x.k);
            repeat_mismatch += 1;
            ok = false;
        }
    }
    let failed: Vec<u64> = outcomes.iter().filter(|x| !x.check_ok).map(|x| x.k).collect();
    let prps: Vec<u64> = real.iter().filter(|x| verdict(x)).map(|x| x.k).collect();
    // Drop the first sample (it can still show the idle card).
    let used: Vec<f64> = if watts.len() > 2 { watts[1..].to_vec() } else { watts.clone() };
    let mean_w = if used.is_empty() { f64::NAN } else { used.iter().sum::<f64>() / used.len() as f64 };
    let tps = padded.len() as f64 / wall;
    println!(
        "chain {} {}: {} tests ({} candidates) in {:.2} s: {:.4} tests/s whole-test ({:.4} candidates/s); failed checks {}; probable primes {:?}; card {:.1} W mean of {} samples, {:.5} tests/J; repeats disagreeing {}",
        o.variant, o.size, padded.len(), ks.len(), wall, tps, ks.len() as f64 / wall, failed.len(), prps,
        mean_w, used.len(), tps / mean_w, repeat_mismatch
    );
    if let Some(dir) = &o.res {
        std::fs::create_dir_all(dir).expect("residue folder");
        let path = format!("{dir}/{}_{}.txt", o.variant, o.size);
        let text: String = real
            .iter()
            .filter_map(|x| x.residue.as_ref().map(|r| format!("{} {}\n", x.k, r.to_string_radix(16))))
            .collect();
        std::fs::write(&path, text).expect("write residues");
    }
    if let Some(path) = &o.out {
        let v = json!({
            "test": "T50",
            "variant": o.variant,
            "size": o.size,
            "card": card.name(),
            "setting": card.describe(),
            "m": m,
            "batch": b,
            "batches": nbatch,
            "gerbicz": {"head": head, "blocks": t, "block_len": l},
            "candidates": ks.len(),
            "tests_run": padded.len(),
            "wall_s": wall,
            "tests_per_s": tps,
            "candidates_per_s": ks.len() as f64 / wall,
            "gmp_retest_s": retest_s,
            "failed_checks": failed,
            "probable_primes": prps,
            "repeat_mismatches": repeat_mismatch,
            "fault": o.fault.map(|(nb, at)| json!({"number": nb, "block": at})),
            "power_samples_w": watts,
            "mean_w": mean_w,
            "tests_per_j": tps / mean_w,
            "results": real.iter().map(|x| json!([x.k, verdict(x), x.check_ok])).collect::<Vec<Value>>(),
        });
        std::fs::write(path, serde_json::to_string_pretty(&v).unwrap()).expect("write json");
    }
    ok
}

// ---------------------------------------------------------------------------------------------------------
// Candidates, the processor's verdicts and plain GMP residues.

pub fn size_m(size: &str) -> u32 {
    match size {
        "tiny" => 1500,
        "10k" => 33178,
        "50k" => 166096,
        "100k" => 333645,
        _ => panic!("size must be tiny, 10k, 50k or 100k"),
    }
}

/// K of a candidates file (lines starting with # are comments), from `skip` on, at most `count`.
pub fn read_cands(path: &str, skip: usize, count: Option<usize>) -> Vec<u64> {
    let text = std::fs::read_to_string(path).expect("candidates file");
    let all: Vec<u64> = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.parse().expect("a K per line"))
        .collect();
    let rest = &all[skip.min(all.len())..];
    rest[..count.unwrap_or(rest.len()).min(rest.len())].to_vec()
}

/// Sieved candidates of the record mode's kind: odd K from `lo` on, K·2^m ± 1 sieved to `depth` with kt-core's
/// record sieve; the first `count` survivors in increasing order.
pub fn mode_cands(size: &str, count: usize, lo: u64, depth: u64, out: &str) -> bool {
    let m = size_m(size);
    let mut span = (count as u64 * 400).max(1000);
    loop {
        let hi = lo + 2 * span;
        assert!(hi < 1 << 47);
        let mut s = RecordSieve::new(m, lo, hi).expect("sieve");
        let t = Instant::now();
        s.sieve_to(depth, threads()).expect("sieve_to");
        let surv = s.survivors();
        println!("cands {size}: m = {m}, K odd in [{lo}, {hi}), sieved to {depth}: {} survivors in {:.1} s", surv.len(), t.elapsed().as_secs_f64());
        if surv.len() >= count {
            let mut text = format!(
                "# T50 candidates: K*2^{m}-1, K odd in [{lo}, {hi}), both sides sieved to {depth} (kt-core RecordSieve); the first {count} of {} survivors\n",
                surv.len()
            );
            for k in &surv[..count] {
                text.push_str(&format!("{k}\n"));
            }
            std::fs::write(out, text).expect("write candidates");
            return true;
        }
        span *= 2;
    }
}

/// The processor's verdicts with kt-core's own checked test, `fermat_batch`, in groups of the vector width on
/// every hardware thread.
pub fn mode_cpu(size: &str, ks: &[u64], out: &str, th: usize) -> bool {
    let m = size_m(size);
    let w = vfft_lanes().unwrap_or(1);
    let groups: Vec<&[u64]> = ks.chunks(w).collect();
    println!("cpu {size}: {} candidates, m = {m}, groups of {w}, {th} threads", ks.len());
    let t = Instant::now();
    let res = par_map(groups.len(), th, |g| {
        let forms: Vec<Form> = groups[g].iter().map(|&k| Form { k: Integer::from(k), m }).collect();
        fermat_batch(&forms).expect("fermat_batch")
    });
    let wall = t.elapsed().as_secs_f64();
    let flat: Vec<_> = res.into_iter().flatten().collect();
    let prps: Vec<u64> = ks.iter().zip(&flat).filter(|(_, (r, _))| r.probable_prime).map(|(&k, _)| k).collect();
    let gf: u64 = flat.iter().map(|(_, s)| s.gerbicz_failures).sum();
    let fb: u64 = flat.iter().map(|(_, s)| s.fft_fallbacks).sum();
    println!(
        "cpu {size}: {} tests in {:.1} s ({:.4} tests/s); probable primes {:?}; Gerbicz failures {gf}, fallbacks {fb}",
        ks.len(), wall, ks.len() as f64 / wall, prps
    );
    let v = json!({
        "test": "T50",
        "what": "processor verdicts, kt-core fermat_batch",
        "size": size,
        "m": m,
        "lanes": w,
        "threads": th,
        "candidates": ks.len(),
        "wall_s": wall,
        "tests_per_s": ks.len() as f64 / wall,
        "probable_primes": prps,
        "gerbicz_failures": gf,
        "fallbacks": fb,
        "results": ks.iter().zip(&flat).map(|(&k, (r, s))| json!([k, r.probable_prime, s.gerbicz_failures, s.fft_fallbacks])).collect::<Vec<Value>>(),
    });
    std::fs::write(out, serde_json::to_string_pretty(&v).unwrap()).expect("write json");
    true
}

/// The card's whole residues x_m against a plain GMP chain (3^K, then m squarings, by GMP's pow_mod of the
/// exponent K·2^m).
pub fn mode_gmpres(size: &str, files: &[String], out: &str) -> bool {
    let m = size_m(size);
    let mut entries: Vec<(String, u64, Integer)> = Vec::new();
    for f in files {
        let text = std::fs::read_to_string(f).expect("residue file");
        for line in text.lines().filter(|l| !l.trim().is_empty()) {
            let (k, h) = line.split_once(' ').expect("K residue");
            entries.push((f.clone(), k.parse().unwrap(), Integer::from_str_radix(h.trim(), 16).unwrap()));
        }
    }
    let mut kset: Vec<u64> = entries.iter().map(|e| e.1).collect();
    kset.sort();
    kset.dedup();
    let t = Instant::now();
    let gmp = par_map(kset.len(), threads(), |i| {
        let n = n_of(kset[i], m);
        let x = Integer::from(3).pow_mod(&Integer::from(kset[i]), &n).unwrap();
        x.pow_mod(&(Integer::from(1) << m), &n).unwrap()
    });
    let mut ok = true;
    let mut rows = Vec::new();
    for (f, k, r) in &entries {
        let g = &gmp[kset.iter().position(|x| x == k).unwrap()];
        let same = g == r;
        ok &= same;
        let name = std::path::Path::new(f).file_name().unwrap().to_string_lossy().to_string();
        println!("gmpres {size}: {name} K = {k}: {}", if same { "same as GMP" } else { "DIFFERS from GMP" });
        rows.push(json!({"file": name, "k": k, "same_as_gmp": same}));
    }
    println!("gmpres {size}: {} residues, {:.1} s", entries.len(), t.elapsed().as_secs_f64());
    let v = json!({"test": "T50", "what": "whole final residues x_m of the card against GMP", "size": size, "m": m, "rows": rows, "all_same": ok});
    std::fs::write(out, serde_json::to_string_pretty(&v).unwrap()).expect("write json");
    ok
}

/// The +1 side of probable primes found: Fermat to base 3 of K·2^m + 1 with GMP (3^(N−1) ≡ 1).
pub fn mode_plus(size: &str, ks: &[u64], out: &str) -> bool {
    let m = size_m(size);
    let res = par_map(ks.len(), threads(), |i| {
        let n = (Integer::from(ks[i]) << m) + 1u32;
        let e = Integer::from(&n - 1u32);
        Integer::from(3).pow_mod(&e, &n).unwrap() == 1
    });
    for (k, p) in ks.iter().zip(&res) {
        println!("plus {size}: {k}*2^{m}+1: {}", if *p { "PROBABLE PRIME" } else { "composite" });
    }
    let v = json!({"test": "T50", "what": "+1 side of the probable primes found, Fermat base 3 with GMP", "size": size, "m": m,
        "results": ks.iter().zip(&res).map(|(k, p)| json!([k, p])).collect::<Vec<Value>>()});
    std::fs::write(out, serde_json::to_string_pretty(&v).unwrap()).expect("write json");
    true
}

/// Options shared by the chain mode of both variants.
pub fn chain_opts(args: &[String], variant: &str) -> (ChainOpts, Vec<u64>) {
    let opt = |name: &str| args.iter().position(|a| a == name).map(|i| args[i + 1].clone());
    let ks = read_cands(
        &opt("--cands").expect("chain needs --cands FILE"),
        opt("--skip").map_or(0, |s| s.parse().unwrap()),
        opt("--count").map(|s| s.parse().unwrap()),
    );
    let fault = opt("--fault").map(|s| {
        let (a, b) = s.split_once(':').expect("--fault number:block");
        (a.parse().unwrap(), b.parse().unwrap())
    });
    let o = ChainOpts {
        variant: variant.into(),
        size: args[2].clone(),
        fault,
        keep: opt("--keep").map_or(0, |s| s.parse().unwrap()),
        res: opt("--res"),
        out: opt("--out"),
        power: opt("--power").is_some_and(|s| s != "0"),
    };
    (o, ks)
}
