# Stage 2A: Rust core, proven twin search and small calibration (300 / 1,000 / 2,000 / 3,000 digits) — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A Rust command-line program that sieves, tests and proves twin primes of the form K·2^m ± 1 in two modes. In record mode K is any odd number. In family mode K = k·c² for a fixed k from the Stage 1 table, so the pair is kn² ± 1 with n = c·2^e. The goal includes small calibration searches at 300, 1,000, 2,000 and 3,000 digits (the largest about 5 minutes per twin, author's request). They show the software is right and give the baseline every later optimisation is measured against. Author's decision (6 Dec 2026): calibrate at lower sizes first while the software is being made right; 5,000 and 10,000 digits come after the optimisation plans.

**Architecture:** A Cargo workspace in `generator/` with a library crate `kt-core` (primes, modular helpers, the two sieves, Proth and LLR tests with GMP, certificates, search pipeline) and a binary crate `kt-cli` (the `kt` command). Sieving and testing use all CPU threads through rayon. Every proven pair gets a plain-text certificate, which an independent Python checker (`software/recheck_cert.py`, gmpy2) re-verifies without sharing any code. The CUDA sieve, own FFT arithmetic, the GPU tests, the window (egui), BLS proofs for general n and the comparison benchmarks are later plans (2B–2E). They are measured against this baseline.

**Tech Stack:** Rust stable 1.100 on the `x86_64-pc-windows-gnu` toolchain (needed by `rug`). MSYS2 MinGW gcc 16.2 for building GMP. Crates: `rug` (GMP), `rayon`, `clap`, `serde` and `serde_json`, `anyhow`. Python 3.13 with gmpy2 and matplotlib for the checker and figures.

**Spec:** `docs/superpowers/specs/2026-12-06-kn2-twin-generators-design.md`, sections 6, 6.1 and 6.2 (record-hunt mode and the calibrate-first decision). Prior work: `research/stage2_prior_work.md`.

## Global Constraints

- Project root `A:\quadratic-twin-generators`. Never modify other project folders.
- No comparison with the author's earlier projects anywhere (code comments, logs, tables, figures, paper).
- Sieves only remove candidates. Only the Proth and LLR tests decide primality, and a pair is "proven" only when both tests pass and its certificate is written. Anything else is never called proven.
- Proth (Q = K·2^m + 1, K odd, K < 2^m): Q is prime if and only if a^((Q−1)/2) ≡ −1 (mod Q) for some a with Jacobi (a/Q) = −1. Choose a = the smallest such integer ≥ 3.
- LLR (P = K·2^m − 1, K odd, K < 2^m, m ≥ 2): u₀ = V_K(x, 1) mod P, where x is the smallest integer ≥ 3 with Jacobi ((x−2)/P) = 1 and ((x+2)/P) = −1 (Rödseth 1994). Then u_{i+1} = u_i² − 2 mod P, and P is prime if and only if u_{m−2} ≡ 0. Before coding, check the conditions against Rödseth (1994) or Riesel (1969), not only Wikipedia, and record the source in a code comment.
- Normalisation: an even K moves its factors of 2 into m, so K is always odd. K must be below 2^m; if it is not, the program refuses with an error and never labels a pair proven.
- Record mode varies odd K for fixed even m. Family mode fixes a squarefree k and e, and varies c ≥ 1, with K·2^m = k·c²·4^e. Both modes use the same test and certificate code.
- A sieving prime p is used only if p < K_min·2^m − 1, so no number can be removed for being equal to p. The program checks this.
- Expected tests per twin after a sieve to B: (ln N / (e^γ · ln B))², counting one −1 test per surviving pair. The +1 side is tested only when the −1 side is prime.
- Automatic sieve depth: sieve in stages that double B, and stop when the sieve takes longer per removed pair than one measured −1 test.
- Results go in `results/stage2/` (JSON, written atomically: write `.tmp`, then rename, retrying while Windows refuses). Certificates go in `results/stage2/certs/`. Logs go in `logs/`.
- Every test is written into TESTS.md (name, what it checks, pass mark, prediction) before it runs. Findings go in LOG.md. Commit at the end of each task. Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Never push.
- Figures: no neon. Colours are dark blue #1f4e79, orange #c0763b and grey #7a8a99, as in Stage 1.
- While a calibration runs, the author gets a table and a graph after each size.
- Any run predicted to take longer than a day needs the author's go-ahead first.

## Review Focus

1. A sieve root with the wrong sign or a wrong modular inverse would silently remove twins. → Task 3 test `sieve_matches_trial_division` (both modes, several m and k), and Task 6 checks that every twin found by brute force at small sizes survives the sieve.
2. LLR with 3 | K, and K ≥ 2^m. → Task 4 tests `llr_matches_bpsw_3_divides_k` and `refuses_k_not_below_2m`.
3. An even table k (all table k above 1 digit are even), so K = k·c²·4^e needs normalising. → Task 2 test `normalise_moves_twos`, and Task 3 family-mode test with k = 78.
4. A hunt stopped mid-way and resumed must not skip or repeat any candidate. → Task 5 test `resume_tests_each_survivor_once`.
5. A pair marked proven without a certificate that re-checks. → Task 5 test `proven_only_with_certificate`, and in Task 6 the Python checker re-verifies every certificate from the calibration.

## File Structure

```
generator/Cargo.toml                 workspace (members kt-core, kt-cli), release profile: lto = "fat", codegen-units = 1
generator/rust-toolchain.toml        channel "stable", targets x86_64-pc-windows-gnu
generator/kt-core/src/lib.rs         re-exports
generator/kt-core/src/primes.rs      segmented prime generator (u64)
generator/kt-core/src/modp.rs        mulmod, powmod, inverse, jacobi, sqrt mod p (u64, u128 products)
generator/kt-core/src/family.rs      Form { k_odd, m }, normalise, digits, sizing for a target digit count
generator/kt-core/src/sieve.rs       RecordSieve (over odd K), FamilySieve (over c); stages; checkpoint files
generator/kt-core/src/proof.rs       proth(), llr(), Certificate (text format), verify_certificate()
generator/kt-core/src/search.rs      hunt pipeline, auto depth, resume state, results JSON
generator/kt-cli/src/main.rs         `kt` subcommands: sieve, test, time, hunt
software/recheck_cert.py             independent gmpy2 re-check of certificates
software/s2_calibration.py           tables and figures from results/stage2/*.json
tests/test_recheck.py                tests of the Python checker
```

---

### Task 1: Workspace, toolchain and prime generator

**Files:** Create `generator/Cargo.toml`, `generator/rust-toolchain.toml`, `generator/kt-core/{Cargo.toml,src/lib.rs,src/primes.rs}`, `generator/kt-cli/{Cargo.toml,src/main.rs}` (stub printing the version). Add `generator/target/` to `.gitignore`. Add a "Building the generator" section to README.md (rustup GNU toolchain, MSYS2 packages `diffutils m4 make mingw-w64-x86_64-gcc`, PATH with `C:\msys64\mingw64\bin` and `C:\msys64\usr\bin`, `cargo build --release`).

**Interfaces — Produces:** `pub fn primes_in(lo: u64, hi: u64) -> Vec<u64>` (primes in [lo, hi), any hi ≤ 2^63) and `pub struct PrimeChunks` (iterator of `Vec<u64>` chunks covering [lo, hi), each about 2^20 primes long, built by a segmented sieve with a cached base-prime list).

- [ ] Write TESTS.md entry **T8: Rust workspace and prime generator** (pass mark: all tests below pass; prediction: π(10^10) by chunks in under 60 s in release mode).
- [ ] Tests in `primes.rs`: `pi_small` (π(10^6) = 78,498; π(10^7) = 664,579), `pi_1e9` (50,847,534; release-only `#[ignore]` test run explicitly), `window_high` (primes in [10^12, 10^12 + 10^5) equal a plain trial-division list), `chunks_cover_exactly` (concatenated chunks over [2, 10^7) equal `primes_in(2, 10^7)`).
- [ ] Run them and see them fail, implement, run them and see them pass (`cargo test -p kt-core`, `cargo test -p kt-core --release -- --ignored`).
- [ ] Record the π(10^10) timing in LOG.md. Commit.

### Task 2: Modular helpers and the family

**Files:** Create `generator/kt-core/src/modp.rs` and `generator/kt-core/src/family.rs`.

**Interfaces — Produces:**
- `modp`: `mulmod(a,b,p)`, `powmod(a,e,p)`, `inv(a,p) -> Option<u64>`, `jacobi_u64(a,n) -> i32`, `sqrt_mod(a,p) -> Option<u64>` (Tonelli–Shanks), all on u64 with u128 products.
- `family`: `pub struct Form { pub k: rug::Integer /* odd */, pub m: u32 }`; `Form::normalise(k: Integer, m: u32) -> Form` (moves twos from K into m); `Form::digits(&self) -> u64` (decimal digits of K·2^m + 1); `Form::check_proth_range(&self) -> Result<()>` (K < 2^m); `pub fn record_sizing(digits: u64, k_bits: u32) -> u32` (the even m that gives `digits` digits with a K of `k_bits` bits); `pub fn family_sizing(k: &Integer, digits: u64) -> u32` (e for c near 1).

- [ ] Write TESTS.md entry **T9: modular helpers and family sizing**.
- [ ] Tests: `modp_bruteforce` (every a, b mod each prime p < 2000 against direct arithmetic; `sqrt_mod` gives a root exactly when a is a residue); `jacobi_matches_rug` (10^5 random pairs against `rug::Integer::jacobi`); `normalise_moves_twos` (k = 78, c = 3, e = 10 gives K = 351, m = 21, since 78·9·4^10 = 351·2^21); `sizing_hits_digits` (record and family sizing land on exactly 1,000, 5,000 and 10,000 digits for K = 2^40 − 1 and for the 75-digit table k); `refuses_k_not_below_2m`.
- [ ] Watch them fail, implement, watch them pass. Commit.

### Task 3: Sieves (record and family), stages and checkpoints

**Files:** Create `generator/kt-core/src/sieve.rs`.

**Interfaces:**
- Consumes `PrimeChunks`, `modp`, `Form`.
- Produces `pub struct RecordSieve { m: u32, k_lo: u64, k_hi: u64, bits: Vec<u64>, depth: u64 }` over odd K in [k_lo, k_hi); `pub struct FamilySieve { k: Integer, e: u32, c_lo: u64, c_hi: u64, bits, depth }` over c in [c_lo, c_hi); trait `Sieve { fn sieve_to(&mut self, b: u64, threads: usize) -> StageStats; fn survivors(&self) -> Vec<u64>; fn save(&self, path) -> Result<()>; fn load(path) -> Result<Self>; }` with `StageStats { from_p, to_p, removed, seconds }`.
- Record mode per prime p: r = 2^(−m) mod p, and remove K ≡ r (−1 side) and K ≡ −r (+1 side). Family mode per prime p ∤ 2k: s = (k·4^e)^(−1) mod p; remove c ≡ ±√s (−1 side, when s is a residue) and c ≡ ±√(−s) (+1 side, when −s is a residue). For p | k nothing is removed (w = 0). Work is split across threads by prime chunks, and the surviving set is the AND of each thread's marks.

- [ ] Write TESTS.md entry **T10: sieve exactness** (pass mark: survivors equal trial division exactly in every case; prediction: speed of order 10^7 primes per second per thread for p near 10^9, measured and logged).
- [ ] Tests: `sieve_matches_trial_division`. Record mode with m ∈ {64, 200, 1000} over 10^5 odd K. Family mode with k ∈ {3, 78, 9030, the 20-digit table k}, e ∈ {40, 300}, c < 10^5. The sieve is run to B = 10^5, and the reference removes a candidate when gcd(P·Q, primorial) > 1, computed with rug. Also `threads_do_not_change_survivors` (1, 4 and 12 threads), `stages_equal_single_pass` (sieving to 10^4 and then 10^6 gives the same survivors as sieving to 10^6 at once), `checkpoint_round_trip`, and `refuses_p_not_below_n`.
- [ ] Watch them fail, implement, watch them pass. Log sieve speed at p ≈ 10^9 and 10^11. Commit.

### Task 4: Proth and LLR tests with certificates, and the independent checker

**Files:** Create `generator/kt-core/src/proof.rs`, `software/recheck_cert.py` and `tests/test_recheck.py`.

**Interfaces — Produces:** `pub fn proth(form:&Form) -> ProthResult { prime: bool, base: u32 }`; `pub fn llr(form:&Form) -> LlrResult { prime: bool, x: u32 }`; `pub struct Certificate { k, m, digits, proth_base, llr_x, found_utc, seconds }` with `to_text()` and `from_text()`; `pub fn verify_certificate(&Certificate) -> bool` (re-runs both tests in Rust). Certificate text format, one `key = value` per line: `format = kt-cert-1`, `K = <decimal>`, `m = <u32>`, `minus = K*2^m-1 prime by LLR (Rodseth), x = <x>`, `plus = K*2^m+1 prime by Proth, a = <a>`, `digits`, `found`, `seconds`, `program = kt <version>`.

`recheck_cert.py` reads a certificate and, using only gmpy2 and its own code, checks:
- that K is odd and below 2^m;
- that the Jacobi conditions on a and x hold;
- that a^((Q−1)/2) ≡ −1 (mod Q);
- that the LLR sequence from V_K(x, 1) reaches 0 at step m − 2.

It computes V_K by its own Lucas ladder.
`python software/recheck_cert.py FILE...` prints `OK <file>` or `FAIL <file>: reason` and exits non-zero on any failure.

- [ ] Write TESTS.md entry **T11: tests, proofs and the independent checker**.
- [ ] Rust tests:
  - `proth_matches_bpsw`: every odd K < 2^12 with m ∈ {12, 14, 16}, against `is_probably_prime(30)`.
  - `llr_matches_bpsw`: the same ranges.
  - `llr_matches_bpsw_3_divides_k`: only K ≡ 0 mod 3, K < 2^16, m ∈ {16, 18, 20}.
  - `known_twins`: the pairs found by brute force in the same ranges are reported prime on both sides.
  - `certificate_round_trip`.
  - `refuses_k_not_below_2m`.
- [ ] Python tests in `tests/test_recheck.py`: a good certificate passes. Each of the following fails with a reason:
  - a changed K;
  - a wrong a;
  - a wrong x;
  - K ≥ 2^m.
- [ ] Watch them fail, implement, and watch them pass. Log how long one test of each kind takes with GMP at 300, 1,000, 2,000, 3,000, 5,000 and 10,000 digits (`kt time`, added in Task 5, or a bench test here). Commit.

### Task 5: Hunt pipeline, automatic depth, resume and the `kt` command

**Files:** Create `generator/kt-core/src/search.rs`. Complete `generator/kt-cli/src/main.rs`.

**Interfaces — Produces:** the `kt` subcommands:
- `kt time --digits D [--k K]`: median seconds of 3 LLR tests at that size.
- `kt sieve record|family ... --to B|auto`.
- `kt test --k K --m M`.
- `kt hunt record --digits D [--k-bits 40] [--depth B|auto] [--threads N] [--seed S] [--twins T] [--minutes X] [--tag NAME]`.
- `kt hunt family --k K|table:D --digits D ...` (same options; `table:D` takes the run 1 best k of D digits from `results/kt_record.json`).

What a hunt does:
- It sizes the form.
- It sieves in stages. Under `auto`, it measures the test time first and stops when the sieve's seconds per removed pair exceed it.
- It tests survivors in an order shuffled by the seed. Rayon workers test the −1 side, and the +1 side only on a −1 prime.
- It writes a certificate for each twin and appends it to `results/stage2/<tag>.json`. The record holds the settings, sieve stages, tests done, seconds, −1 primes found, twins with certificate paths, and the expected tests per twin at the final depth.
- It checkpoints every 60 s and at exit, saving the next survivor index and the counts. Running `--tag` again resumes.
- It prints a progress line every 30 s: tests, rate, −1 primes, twins, and expected time left.

- [ ] Write TESTS.md entry **T12: hunt pipeline**.
- [ ] Tests:
  - `tiny_hunt_finds_twin`: record mode at 300 digits, fixed seed. It finds a twin, the certificate verifies in Rust, and `recheck_cert.py` gives OK, run from the test through `std::process::Command`.
  - `resume_tests_each_survivor_once`: stop after 50 tests, resume, and the total equals an uninterrupted run with the same seed.
  - `proven_only_with_certificate`: a pair is marked proven in the JSON only if its certificate file exists and verifies.
  - `family_hunt_table_k`: family mode with table:3 (k = 462) at 300 digits finds a twin.
- [ ] Watch them fail, implement, and watch them pass. Commit.

### Task 5b: Special-form reduction (author's request to speed things up, 6 Dec 2026)

**Files:** Modify `generator/kt-core/src/proof.rs` (and the `kt time` output).

Since K·2^m ≡ ±1 (mod N), a square x = hi·2^m + lo with hi = q·K + s reduces as x ≡ lo + s·2^m ± q (+q for N = K·2^m − 1, −q for N = K·2^m + 1), and the step is repeated until x < N. This needs only shifts, one division by the small K, and additions: linear time instead of a full GMP division. A controller prototype measured 3.5× faster tests at 10,000 digits and 2.7× at 3,000 (squaring plus reduction 34.5 µs against 120.5 µs at 10,000 digits).

- [ ] Write TESTS.md entry **T12b: special-form reduction** before the runs. Prediction: the same verdicts as the generic reduction, and LLR at 10,000 digits in 1.0–1.3 s.
- [ ] Tests:
  - `special_reduction_matches_generic`: random x < N² for many K (including K = 1, 3 and 40-bit and 64-bit K) and m, both signs.
  - The existing BPSW brute-force tests (`proth_matches_bpsw`, `llr_matches_bpsw`, `llr_matches_bpsw_3_divides_k`, `known_twins`) run with the special reduction.
- [ ] The special reduction becomes the default, and `--reduce generic` is kept as an option so the calibration can measure both. Certificates do not change, and verification stays independent.
- [ ] Log the new test times at all six sizes. Commit.

### Task 6: Calibration at 300 / 1,000 / 2,000 / 3,000 digits, and table k against ordinary k (run by the controller)

**Files:** Create `software/s2_calibration.py` (tables and figures `report/figures/s2_tests_per_twin.png` and `s2_table_k.png`). Results go in `results/stage2/`; update LOG.md, TESTS.md and README.md.

- [ ] Write TESTS.md entries **T13: record-mode calibration** and **T14: table k against ordinary k**, with predictions computed from `kt time` and the measured sieve speed. Do this before any run.
  - T13: proven twins with automatic depth: 10 at 300 digits, 3 at 1,000 digits, 1 at 2,000 digits and 1 at 3,000 digits. Each search is capped at 30 minutes (a run that hits the cap is reported with its test count, not counted as a failure of the software).
    - Predictions: tests to the twin from (ln N/(e^γ ln B))², and wall time from that count × the measured test time ÷ threads.
    - Pass mark: every certificate re-checks OK. The total test count at each size is inside the 5%–95% range of the sum of geometric distributions with the predicted mean.
    - At 5,000 and 10,000 digits: only measure the test time and sieve speed and give the predicted time per twin; no search (those sizes come after optimisation).
  - T14: family mode at 300 digits.
    - k: the run 1 table k of 20 digits against 5 random squarefree k of 20 digits (seeded).
    - Depths: B = 10 ("none"), 10^4 ("shallow"), and auto ("deep").
    - Every configuration gets the same fixed budget: the same range of c (the same number of candidates before sieving) and the same time cap, never "run until N twins". Some k are filtered more than others, so a configuration may find few or no twins, and that is a result, not a failure (author, 6 Dec 2026).
    - Recorded per run: candidates, survivors per candidate, −1 tests, −1 primes, twins found against twins predicted (from C2 and the range), tests per twin where twins were found, and time per proven twin.
    - Prediction: survivors per candidate scale with C2 at shallow depth; at deep depth the tests per twin agree within their statistical error. The table k needs less sieve time to reach the same depth.
- [ ] Before any long run, check its watch: progress line, an update to the author after each size with a table and the graph, and keep-awake.
- [ ] Run T13 at 300, 1,000, 2,000 and 3,000 (with the special reduction; 1,000 digits also with `--reduce generic` to show the gain), then T14, then the timing-only measurements at 5,000 and 10,000. Also measure throughput (tests per second, all threads) at 3,000 digits with 6 and with 12 threads, to settle whether hyper-threading helps.
- [ ] Re-check every certificate with `recheck_cert.py` and log the output. Fill in the TESTS.md results, the LOG.md entry and the README table. Commit.

---

Later plans, each re-measured at the same sizes against this baseline (5,000 and 10,000-digit searches once the optimisations are in):
- **2B:** CUDA sieve.
- **2C:** own weighted-FFT squaring on the CPU (AVX-512) and a Gerbicz check.
- **2D:** batched GPU tests (integer NTT).
- **2E:** egui window, general n with BLS proofs, benchmarks against 6m ± 1 and k·2ⁿ ± 1, and the paper.
