# Stage 2C: own fast squaring on the CPU — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make each Proth/LLR test at 1,000-10,000 digits 2-4 times faster by squaring with our own floating-point FFT instead of GMP. Verdicts must stay identical to GMP's.

**Architecture:** A new module `kt-core/src/fftsq.rs` squares a non-negative integer of up to about 250,000 bits.
- The number is split into balanced digits, zero-padded, packed as real input of a complex double FFT, squared pointwise, transformed back, rounded and carried into an exact `rug::Integer`. The existing `SpecialMod` then reduces it.
- The transform sits behind a small trait: first `rustfft`, then faster passes around it (Task 3) and a division-free Montgomery reduction (Task 3b), tested against rustfft and GMP; an own transform or vertical SIMD across candidates is left to a later plan.
- `proof.rs` gains `Reduce::Fft` and `Reduce::Auto`. Every squaring checks its round-off error and falls back to GMP when the error is too large.
- The hunt re-tests a share of −1 composites with GMP and stops on any disagreement.

**Tech Stack:** Rust (stable-x86_64-pc-windows-gnu), rug/GMP, rustfft 6, `std::arch::x86_64` AVX-512F intrinsics (runtime detected).

**Spec:** `docs/superpowers/specs/2026-12-06-kn2-twin-generators-design.md`, sections 6.2 and 6.3.

## Global Constraints

- Project root `A:\quadratic-twin-generators`. Never modify other project folders.
- No comparison with the author's earlier projects anywhere (code comments, logs, tables, figures, paper).
- Only the Proth and LLR tests decide primality. A pair is "proven" only when both tests pass and its certificate is written, re-read and verified by `verify_certificate`, which keeps the GMP generic arithmetic. The FFT never enters certificate verification or `recheck_cert.py`.
- **Round-off check:** every FFT squaring returns its largest round-off error e = max |y − round(y)| over all output coefficients. If e > 0.25, that squaring's result is thrown away and the same square is done with GMP (`square_mut`); the event is counted (`fft_fallbacks`). The test's verdict never depends on a squaring with e > 0.25.
- **Digit size:** for each transform length the digit size is the largest b for which the measured largest error over 1,000 random full-size inputs is below 0.1. The layout table is fixed in code with the measurement that set it, and a test re-measures it.
- **Spot checks:** in a hunt with `--reduce fft` (or `auto` resolving to fft), a share of −1 results found composite is re-tested with `Reduce::Special` (default 1 in 100, `--spot-check N`; 0 turns it off). The choice uses the seeded order: every candidate whose permutation index ≡ 0 mod N. Any disagreement stops the hunt with an error naming K and m, and is written to the record (`spot_checks`, `spot_disagreements`).
- `--reduce` values: `special`, `generic`, `fft`, `auto`. `auto` (the new default for `kt hunt`, `kt test` and `kt time`) times one LLR test with `special` and one with `fft` at the hunt's size and uses the faster; the record stores both the asked and the resolved value. A resumed tag must resolve to the same value.
- Results go in `results/stage2/` (JSON written atomically: write `.tmp`, then rename, retrying while Windows refuses). Logs go in `logs/`.
- Every test is written into TESTS.md (name, what it checks, pass mark, prediction) before it runs; findings go in LOG.md. Commit at the end of each task. Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Never push.
- Figures: no neon; colours dark blue #1f4e79, orange #c0763b, grey #7a8a99.
- Build env (Git Bash): `export PATH="$HOME/.cargo/bin:/c/msys64/mingw64/bin:/c/msys64/usr/bin:$PATH"`; never wrap cargo in MSYS `timeout`. Unsafe code only inside the SIMD/AVX-512 modules (Tasks 3 and 3b), each block with a `// SAFETY:` comment, called only after the matching `is_x86_feature_detected!` check.
- Any run predicted to take longer than a day needs the author's go-ahead first.

## Review Focus

1. **A wrong carry or sign in balanced digits,** at the top digit or when a negative digit borrows across the whole number. Squares must equal GMP's for x = 0, 1, 2^n − 1, numbers that are all one digit value, and the largest x the layout allows. → Task 1 test `square_matches_gmp_edges`.
2. **An FFT result that looks fine but is wrong** (error just under 0.5, so rounding goes the wrong way silently). → Task 1 test `layout_error_margin` (largest measured error < 0.1 at every table length), and `oversized_digits_are_caught` (a deliberately too-large digit size must give e > 0.25 on random input, so the check is live).
3. **A prime reported composite at real size** (a lost twin). → Task 2 test `fft_verdicts_match_special` on the BPSW-checked K lists (m = 954, 3,280, 9,924, from `results/stage2/checks/`), and the hunt's spot checks.
4. **Different results from a resumed hunt that resolves `auto` differently.** → Task 2 test `resume_refuses_changed_resolved_reduce`.
5. **The AVX-512 path on a CPU without AVX-512.** It must fall back to rustfft, not crash. → Task 3 test `chain_without_simd_matches` (forced through a test-only override); an own transform, if built later, needs `transform_falls_back_without_avx512`.

---

### Task 1: `fftsq` module with the rustfft transform

**Files:**
- Create: `generator/kt-core/src/fftsq.rs`
- Modify: `generator/kt-core/src/lib.rs` (add `pub mod fftsq;`), `generator/kt-core/Cargo.toml` (add `rustfft = "6"`)
- Test: in `fftsq.rs` (`#[cfg(test)]`)
- Modify: `TESTS.md` (T15 written before the code runs)

**Interfaces:**
- Produces:
  - `pub struct Layout { pub len: usize, pub digit_bits: u32 }`. `len` is the complex transform length; the real convolution length is 2·len.
  - `pub fn layout_for(bits: u64) -> Option<Layout>`: the smallest table length whose zero-padded capacity holds the square of a `bits`-bit number. Capacity: 2·len·digit_bits ≥ 2·bits + 2·digit_bits. `None` above the table.
  - `pub trait Transform: Send { fn len(&self) -> usize; fn forward(&mut self, buf: &mut [Complex64]); fn inverse(&mut self, buf: &mut [Complex64]); }`. `inverse` is unscaled, like rustfft's.
  - `pub struct FftSquarer`:
    - `FftSquarer::new(bits: u64) -> Result<FftSquarer, String>`: picks the layout and builds a rustfft `Transform`.
    - `FftSquarer::with_transform(bits: u64, t: Box<dyn Transform>) -> Result<…>`: for Task 3.
    - `pub fn square(&mut self, x: &Integer, out: &mut Integer) -> f64`: sets `out = x²` and returns the largest round-off error; requires 0 ≤ x < 2^bits.
    - `pub fn layout(&self) -> Layout`.
- Uses `rug::Integer` raw limb access (`as_limbs`, `assign_digits`/`to_digits` or `from_digits`), never string conversion.

- [ ] **Step 1: Write TESTS.md T15** (name, what it checks, pass mark: every test passes and squares equal GMP on every input; prediction: the largest error at the chosen digit sizes is 0.01-0.08; rustfft squaring at 10,000 digits (33,300 bits) takes 13-18 µs against GMP's 32 µs).
- [ ] **Step 2: Write the failing tests**:
  - `square_matches_gmp_random`: seeded random x at bits ∈ {64, 1,000, 3,300, 10,000, 22,000, 33,300, 55,000, 100,000, 250,000}, 50 inputs each; `out == x²` and the error is < 0.25.
  - `square_matches_gmp_edges`: x = 0, 1, 2^bits − 1, 2^(bits−1), (2^bits − 1)/3 (alternating bits), and a number whose balanced digits are all at the negative extreme, at the same sizes.
  - `layout_error_margin`: for every table length, 1,000 random full-size inputs, largest error < 0.1.
  - `oversized_digits_are_caught`: a layout with digit_bits + 3 at a large length gives e > 0.25 on random input.
  - `layout_for_capacity`: every table entry's capacity holds the square; the table's lengths increase; `layout_for(bits)` gives the smallest fitting length.
- [ ] **Step 3: Run them and see them fail** (no module yet).
- [ ] **Step 4: Implement.** Use lengths 2^j, 3·2^j and 5·2^j (complex length) from 64 to 2^17.
  - Pack two real values per complex value, use the standard real-FFT post- and pre-processing, and square in the half-length spectrum.
  - Balanced digits are in [−2^(b−1), 2^(b−1)).
  - Rounding uses `f64::round`. The carry runs in i64/i128 into u64 limbs, then a single `Integer` assignment.
  - Fill the layout table by measurement (`#[ignore]` helper test `measure_layouts` that prints the largest error per length and digit size), and paste the result with its date into a code comment above the table.
- [ ] **Step 5: Run the tests and see them pass**: `cargo test -p kt-core --release fftsq`.
- [ ] **Step 6: Time it**: add an `#[ignore]` test `fftsq_timing` (median of 1,000 squarings at 1k, 3k, 10k, 30k and 70k digits, against GMP `square_ref` on the same x). Record the times in TESTS.md T15 and LOG.md.
- [ ] **Step 7: Commit.**

### Task 2: `Reduce::Fft` and `Reduce::Auto` in the tests, CLI and hunt

**Files:**
- Modify: `generator/kt-core/src/proof.rs`, `generator/kt-core/src/search.rs`, `generator/kt-cli/src/main.rs`, `README.md`, `TESTS.md` (T16 first)
- Test: `proof.rs`, `search.rs` test modules; `generator/kt-cli` test

**Interfaces:**
- Consumes: `FftSquarer::new`, `square` (Task 1); `SpecialMod::reduce` (existing).
- Produces:
  - `Reduce::{Special, Generic, Fft, Auto}`; `Reduce::parse` accepts `fft` and `auto`.
  - `pub fn resolve_auto(form: &Form) -> Reduce`: times one LLR each with Special and Fft and returns the faster.
  - `proth_with` / `llr_with` accept `Reduce::Fft`; `Auto` must be resolved by the caller (passing `Auto` is an error).
  - `pub struct ArithStats { pub fft_squarings: u64, pub fft_fallbacks: u64, pub max_error: f64 }`, returned through `proth_with_stats` / `llr_with_stats`. The existing functions keep their signatures.
  - Hunt record settings gain `reduce_resolved`. The record gains `fft_fallbacks`, `max_fft_error`, `spot_checks` and `spot_disagreements`. CLI: `--spot-check N` (default 100).

- [ ] **Step 1: Write TESTS.md T16.** Pass mark: identical verdicts to Special on every listed number; zero spot-check disagreements; zero fallbacks on random inputs at table sizes. Prediction: `kt time` with fft is 2-2.5 times faster than special at 10,000 digits, and 1-1.3 times at 1,000.
- [ ] **Step 2: Write the failing tests**:
  - `fft_verdicts_match_special`: every twin K in `results/stage2/checks/twinrate_m954.json`, `twinrate_m3280.json`, `twinrate_m6602.json`, and every K in `proofs_m9924.json` (primes on either side and the composites), at their m (hard-code the K lists, citing the file); plus 200 seeded composite K per m. Both sides with Fft and Special, equal verdicts and equal x / a.
  - `fft_known_twins`: the existing known-twin cases on Fft.
  - `fallback_path_is_exact`: force fallbacks with a test-only threshold of 0.0 on a 1,000-digit LLR; the verdict is unchanged and `fft_fallbacks == fft_squarings`.
  - `auto_resolves_and_is_stored`: a tiny hunt with `--reduce auto` stores `reduce_resolved`.
  - `resume_refuses_changed_resolved_reduce`.
  - `spot_check_disagreement_stops`: a test-only fault injection flips one Fft verdict, and the hunt stops with an error naming K and m.
- [ ] **Step 3: Run and see them fail.**
- [ ] **Step 4: Implement.**
  - In the Fft loops: square with `FftSquarer`; if e > 0.25, redo the square with `square_mut` and count it; then `SpecialMod::reduce` as now.
  - LLR start value `lucas_v` stays on GMP. Proth's a^K stays on GMP `pow_mod`, followed by m − 1 FFT squarings.
  - One `FftSquarer` per thread per test (no shared state).
- [ ] **Step 5: Run the tests and see them pass.**
- [ ] **Step 6: Run `kt time` at 300, 1k, 2k, 3k, 5k and 10k with special and fft.** Log to `logs/s2c_time_rustfft.log`; record in T16 and LOG.md.
- [ ] **Step 7: Commit.**

### Task 3: fast step pipeline (re-scoped 7 Dec 2026 from measurements)

**Why re-scoped (controller ruling, see ledger):** at 10,000 digits an FFT LLR step costs about 25 µs (0.832 s / 33.2k steps), but a bare squaring costs 20.7 µs, of which only about 6-7 µs is the rustfft transforms. The rest is scalar work: limbs to balanced digits, the real-spectrum pre/post pass, rounding and carry, the rug `Integer` round trip and the GMP special reduction. On the i5-11400F, AVX-512 (one 512-bit FMA unit) has the same peak as AVX2 (two 256-bit units); the measured butterfly gain is 1.16-1.52× in cache and 1.0× out of cache, and `-C target-cpu=native` gave nothing. So the next gain is in the passes around the transform, not in the transform. An own transform and vertical SIMD across candidates move to Task 3b, scoped from this task's breakdown.

**Files:**
- Modify: `generator/kt-core/src/fftsq.rs` (may become `fftsq/mod.rs` plus `fftsq/simd.rs`), `generator/kt-core/src/proof.rs` (`FftChain`), `TESTS.md` (T17 first), `LOG.md`, `README.md` if user-visible behaviour changes.

**Interfaces:**
- Consumes: `FftSquarer`, `SquareCheck`, `FftChain`, `llr_steps`, `SpecialMod`, `ArithStats` (Tasks 1-2).
- Produces:
  - An ignored test `step_breakdown` printing µs per step at 1k, 3k, 10k and 30k digits for: limbs→digits+pack, forward transform, spectrum square pass, inverse transform, round+carry→limbs, reduction mod N, −2 and fix-up, any `Integer` conversion. Its output before and after each change goes in T17.
  - `FftChain` keeps the residue in a reusable `Vec<u64>` limb buffer (or digit form) between steps and reduces mod K·2^m ± 1 on raw limbs (own code, or `gmp-mpfr-sys` mpn calls), with no `Integer` allocation per step. The fallback rule is unchanged: e > 0.25 ⇒ that square is redone with GMP from the same input and counted.
  - One squarer (planner, twiddles, buffers) per thread per layout, reused across tests (Task 2 concern 1).
  - Vectorised passes for digit split, spectrum pass and round+carry, chosen at run time: AVX-512 or AVX2 when detected (`is_x86_feature_detected!`) and measurably faster, scalar otherwise; a test-only override forces scalar.

- [ ] **Step 1: Write TESTS.md T17.** Pass marks: identical verdicts and x to Special on every Task 2 list (`fft_verdicts_match_special` with the new chain); every SIMD pass bit-identical to the scalar pass on random and edge inputs at every table length; zero fallbacks on random inputs; `fallback_path_is_exact` still passes. Prediction: the 10k LLR step drops from about 25 µs to 12-15 µs (special/fft 2.3-2.9×, from 1.41×), and the special/fft crossover moves from about 2,500 digits to 1,000-1,500.
- [ ] **Step 2: Write `step_breakdown`, run it, record the baseline in T17.**
- [ ] **Step 3: Write the failing tests:** `simd_passes_match_scalar` (each pass, every table length, random + edge digits incl. all-max and all-min balanced digits and carries across the whole number); `chain_without_simd_matches` (forced scalar override, verdicts equal); `squarer_cache_reuses_per_thread` (second test at the same layout builds no new planner).
- [ ] **Step 4: Remove the round trip and the per-test construction; re-run `step_breakdown`.**
- [ ] **Step 5: Vectorise the passes, one at a time, re-running `step_breakdown` after each and keeping only changes that measure faster.** Unsafe code only in the SIMD module, each block with a `// SAFETY:` comment, called only after feature detection.
- [ ] **Step 6: Run the full suite, then `kt time` at 300, 1k, 2k, 3k, 5k and 10k (special, fft, auto).** Log to `logs/s2c_time_step.log`; record in T17 and LOG.md.
- [ ] **Step 7: Commit.**

### Task 3b: division-free reduction (Montgomery with R = 2^m), fused into the carry sweep

**Why (controller ruling from Task 3's `step_breakdown`, 10,000 digits, 15.17 µs per step):** load 0.86, forward 3.90, spectrum 1.23, inverse 3.86, round about 0.7, carry 2.59, reduce 2.25 µs. The reduction divides the high part H (about m + 80 bits, about 520 limbs) by K, the costliest scalar pass left after the carry. The special form makes Montgomery reduction with R = 2^m free of division:
- −1 side, N = K·2^m − 1: N ≡ −1 (mod 2^m), so N' = 1 and REDC(H·2^m + L) = H + K·L.
- +1 side, N = K·2^m + 1: N ≡ 1 (mod 2^m), so N' = −1 and REDC(H·2^m + L) = H − K·L + N.
REDC(T) ≡ T·2^(−m) (mod N), so the loop runs on z = x·2^m mod N. One step is z ← REDC(z²) − c, with c = 2·2^m mod N for LLR and c = 0 for Proth. A multiply-by-K pass (mul_1) replaces the long division; the result is brought below 2N with one quotient estimate from the top limbs, q·N = (q·K)·2^m ∓ q, which touches O(1) limbs plus a borrow chain. An own transform and vertical SIMD across candidates are deferred to a later plan: on this CPU AVX-512 has AVX2's peak, and the GPU plans (2B sieve, 2D batched tests) are the larger multipliers.

**Files:** `generator/kt-core/src/proof.rs` (a `MontMod` beside `LimbMod`; `FftChain` uses it for K < 2^64), `generator/kt-core/src/fftsq/mod.rs` only if fusing needs a hook on the carry output, `TESTS.md` (T19 first), `LOG.md`.

**Interfaces:**
- Consumes: `FftChain`, `LimbMod`, `llr_steps`, `square_limbs`, `out_limbs_mut`, `step_breakdown` (Task 3).
- Produces: `MontMod::{new(form, plus: bool), to_mont(&Integer) -> Vec<u64>, from_mont(&[u64]) -> Integer, redc(&mut [u64])}`. LLR start: z0 = lucas_v · 2^m mod N (GMP, once). Proth start: z0 = a^K · 2^m mod N (GMP, once). Final checks: LLR z ≡ 0; Proth z ≡ −2^m (mod N). Verdicts and returned values (`x`, `a`) unchanged.

- [ ] **Step 1: Write TESTS.md T19.** Pass marks: for every step of a 1,000-digit LLR and Proth, from_mont(z) equals Special's x (both signs); verdicts and x equal to Special on every Task 2 list; `redc` equals GMP's T·2^(−m) mod N on 10,000 random T < N² per sign, for K = 1, 3, 5, 40-bit and 63-bit and m on both sides of multiples of 64; zero fallbacks on random inputs; `injected_faults_fall_back_in_chain` still passes. Prediction: reduce 2.25 → at most 0.6 µs; 10k step 15.2 → 12.5-13.5 µs; LLR special/fft 2.6-2.8× at 10k.
- [ ] **Step 2: Write the failing tests** `mont_redc_matches_gmp`, `mont_chain_matches_special_each_step`, and extend `fft_verdicts_match_special` to run the Montgomery chain.
- [ ] **Step 3: Implement `MontMod` (unfused first), switch `FftChain` to it, re-run `step_breakdown`.**
- [ ] **Step 4: Fuse:** compute H ± K·L in the carry sweep (L's limbs are written first, so H's limbs can be combined as they are produced) and keep it only if `step_breakdown` shows a gain.
- [ ] **Step 5: Full suite; `kt time` at 300, 700, 1k, 3k, 10k (special, fft).** Log `logs/s2c_time_mont.log`; record in T19 and LOG.md.
- [ ] **Step 6: Commit.**

### Task 4: re-calibration with fast squaring (run by the controller)

**Files:** Modify `software/s2_calibration.py` (a "2C" section and figure `report/figures/s2c_speedup.png`), `TESTS.md` (T18 first), `LOG.md`, `README.md`, `results/stage2/`.

- [ ] **Step 1: Write TESTS.md T18 before any run.**
  - Runs: `kt hunt record --digits D --reduce auto --seed 2 --tag c2_rec_D` with D, twins = 1,000, 3; 2,000, 2; 3,000, 2 (30-minute cap each). Then throughput with 6 and with 12 threads at 3,000 digits (250 −1 tests per thread, depth 2^26). Then `kt time` at 5,000 and 10,000 digits.
  - Pass mark: every certificate re-checks; zero spot-check disagreements; zero fft fallbacks; pooled −1 primes and twins against the model within |z| < 3 (pooled, as T13 taught).
  - Prediction: from the Task 3 timings and the measured throughput factor.
- [ ] **Step 2: Run, re-check every certificate** (`xargs -n 100 python software/recheck_cert.py`), **make the table and figure, and send the author the table and graph.**
- [ ] **Step 3: Fill in the TESTS.md results, LOG.md entry and README table; commit.**

---

Later plans (unchanged order): 2B GPU sieve, 2D batched GPU NTT tests, 2E GUI, BLS proofs for general n, benchmarks and paper.
