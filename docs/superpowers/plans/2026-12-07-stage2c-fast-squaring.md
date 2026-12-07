# Stage 2C: own fast squaring on the CPU — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make each Proth/LLR test at 1,000-10,000 digits 2-4 times faster by squaring with our own floating-point FFT instead of GMP. Verdicts must stay identical to GMP's.

**Architecture:** A new module `kt-core/src/fftsq.rs` squares a non-negative integer of up to about 250,000 bits.
- The number is split into balanced digits, zero-padded, packed as real input of a complex double FFT, squared pointwise, transformed back, rounded and carried into an exact `rug::Integer`. The existing `SpecialMod` then reduces it.
- The transform sits behind a small trait: first `rustfft`, then an own AVX-512 transform (Task 3), tested against rustfft.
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
- Build env (Git Bash): `export PATH="$HOME/.cargo/bin:/c/msys64/mingw64/bin:/c/msys64/usr/bin:$PATH"`; never wrap cargo in MSYS `timeout`. Unsafe code only inside the AVX-512 transform, each block with a `// SAFETY:` comment, called only after `is_x86_feature_detected!("avx512f")`.
- Any run predicted to take longer than a day needs the author's go-ahead first.

## Review Focus

1. **A wrong carry or sign in balanced digits,** at the top digit or when a negative digit borrows across the whole number. Squares must equal GMP's for x = 0, 1, 2^n − 1, numbers that are all one digit value, and the largest x the layout allows. → Task 1 test `square_matches_gmp_edges`.
2. **An FFT result that looks fine but is wrong** (error just under 0.5, so rounding goes the wrong way silently). → Task 1 test `layout_error_margin` (largest measured error < 0.1 at every table length), and `oversized_digits_are_caught` (a deliberately too-large digit size must give e > 0.25 on random input, so the check is live).
3. **A prime reported composite at real size** (a lost twin). → Task 2 test `fft_verdicts_match_special` on the BPSW-checked K lists (m = 954, 3,280, 9,924, from `results/stage2/checks/`), and the hunt's spot checks.
4. **Different results from a resumed hunt that resolves `auto` differently.** → Task 2 test `resume_refuses_changed_resolved_reduce`.
5. **The AVX-512 path on a CPU without AVX-512.** It must fall back to rustfft, not crash. → Task 3 test `transform_falls_back_without_avx512` (forced through a test-only override).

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

### Task 3: own AVX-512 transform

**Files:**
- Create: `generator/kt-core/src/fftsq/avx512.rs` (turn `fftsq.rs` into `fftsq/mod.rs`)
- Modify: `fftsq/mod.rs` (pick AVX-512 when detected), `TESTS.md` (T17 first)

**Interfaces:**
- Produces: `pub struct Avx512Transform` implementing `Transform` for every table length; `pub fn best_transform(len) -> Box<dyn Transform>`, which uses AVX-512 when detected and rustfft otherwise. `FftSquarer::new` uses `best_transform`. A test-only override forces the fallback.

- [ ] **Step 1: Write TESTS.md T17.** Pass mark: forward/inverse output within 1e-9 relative of rustfft on random input at every table length; squares equal GMP (Task 1 tests re-run with this transform); largest error no worse than 1.5 times rustfft's at each length. Prediction: a 10,000-digit squaring takes 8-12 µs; the whole LLR test is 2.5-3.5 times faster than special.
- [ ] **Step 2: Write the failing tests**:
  - `avx512_matches_rustfft` (every length, 20 random inputs);
  - `squares_match_gmp_avx512` (the Task 1 random and edge sets through `with_transform`);
  - `transform_falls_back_without_avx512`.
- [ ] **Step 3: Run and see them fail.**
- [ ] **Step 4: Implement.**
  - A Stockham or decimation-in-frequency/time pair with radix-4 passes and a final radix-2, 3 or 5 pass.
  - Twiddles are precomputed per length in f64 with exact angle reduction. Data is split into real and imaginary arrays of 8 doubles per vector, and the complex multiply uses FMA.
  - The inverse is unscaled. Correctness first; then profile and tune (pass fusion, in-cache blocking) while the tests stay green.
- [ ] **Step 5: Run the tests and see them pass**, including the Task 1 and Task 2 suites.
- [ ] **Step 6: Time it** with `fftsq_timing` and `kt time` at 300-10k digits for special, fft-rustfft (forced) and fft-avx512. Log to `logs/s2c_time_avx512.log`; record in T17 and LOG.md.
- [ ] **Step 7: Commit.**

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
