# V2 Phase 1 (exact digits, finer transform lengths, Gerbicz-checked chains) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make every hunt test a checked computation, shorten the transform where a size just misses a length, and
make a "D-digit" hunt produce numbers of exactly D digits.

**Architecture:** Three independent changes to `kt-core`, each behind its own tests. (1) An opt-in sizing rule for
record mode. (2) More rows in the transform-length table, kept only where they are faster. (3) Two new chain kinds
in `proof.rs` (Proth and a Fermat test on the −1 side) that carry a Gerbicz check done with GMP, and a new test
order in the hunt that uses them.

**Tech Stack:** Rust (kt-core, kt-cli), rug/GMP, rustfft, rayon; Python 3.11 with gmpy2 for the outside checks.

**Spec:** `docs/superpowers/plans/2026-12-07-v2-roadmap.md` (§4.1 M1, §4.2 C3, §5 Phase 1, tests T30 and T31), and
the sizing finding in `LOG.md` (7 Dec 2026, Phase 0).

## Global Constraints

- Pre-register T30, T31 (and T30a for the sizing rule) in `TESTS.md` with pass mark and prediction before the
  first measurement run; results under the same heading afterwards; findings in `LOG.md`.
- Work on branch `v2`. Ask the author before merging into main. Pushing the branch is approved.
- No local paths, user names or personal details in the repository. No comparison with the author's earlier
  projects.
- Build with PATH = `~/.cargo/bin`, `/c/msys64/mingw64/bin`, `/c/msys64/usr/bin` in front; never wrap cargo in
  MSYS `timeout`. Python tests run with the Windows Python (3.11, gmpy2), not under the MSYS PATH.
- Existing records, certificates and the V1 results must stay reproducible: nothing changes for a hunt that does
  not use the new options, except the test order of Task 3 for new tags with `--reduce fft`.
- `cargo test -p kt-core --release` and `cargo test -p kt-cli --release` pass after every task;
  `cargo clippy --release -- -D warnings` stays clean.
- Subagents, if used: model opus, effort medium.

## Review Focus

- A chain whose length is not a multiple of the check interval L (every real m): the squarings outside the L-grid
  must still be covered. Task 3 does the first `n mod L` squarings with GMP and tests n = L·t + r for r = 0, 1, L − 1.
- Tiny m (m = 12, 14, 16) where a base-3 Fermat pseudoprime of the form K·2^m − 1 can exist: the hunt must not stop
  or lose a prime; Task 3's order re-tests with GMP and counts it.
- A check that fails: the test is repeated with GMP and the verdict comes from GMP; the failure is counted and
  written to the record, never silently retried on the same code.
- Resuming a record written before this change: it keeps its old test order (LLR, Proth, spot checks).
- `--exact-digits` at a size where two even m qualify, and with `--k-bits` other than 40 (3 to 62): every K of the
  range must give exactly the asked digits on both sides.

---

### Task 1: exact-digit sizing for record mode (T30a)

**Files:**
- Modify: `generator/kt-core/src/family.rs` (new function next to `record_sizing`)
- Modify: `generator/kt-core/src/search.rs` (`ModeSpec::Record`, `plan`, settings and resume check)
- Modify: `generator/kt-cli/src/main.rs` (`RecordArgs`)

**Interfaces:**
- Produces: `pub fn record_sizing_exact(digits: u64, k_bits: u32) -> Result<u32>`: the smallest even m ≥ 2 for
  which (2^(k_bits−1) + 1)·2^m − 1 and (2^k_bits − 1)·2^m + 1 both have exactly `digits` digits; `Err` if none
  (digits too small for k_bits).
- Produces: `ModeSpec::Record { k_bits, k_count, exact: bool }`; CLI flag `--exact-digits` on `RecordArgs`
  (default off); `Settings` gains `exact_digits: bool` with serde default `false`, compared on resume like `m`.

- [ ] **Step 1: failing tests** in `family.rs`: `record_sizing_exact(5000, 40) == Ok(16568)`,
  `(10000, 40) == Ok(33178)`, `(20000, 40) == Ok(66398)`, `(300, 40) == Ok(956)`; for digits in 50..400 and
  k_bits in {20, 40, 62}: the first and last odd K of the range have exactly `digits` digits on both sides, and
  m − 2 fails the lower condition; `record_sizing_exact(5, 40)` is `Err`. In `search.rs`: a plan with `exact: true`
  at 300 digits has `pair_digits == (300, 300)` for seeds 0..20, and one with `exact: false` equals today's plan
  (m = 954).
- [ ] **Step 2:** run, see them fail.
- [ ] **Step 3:** implement; `plan` uses `record_sizing_exact` when `exact` is set; `time_size` unchanged.
- [ ] **Step 4:** tests pass; `kt hunt record --digits 300 --exact-digits --max-tests 50 --tag t30a_smoke`
  writes `"pair_digits": [300, 300]`; a second run of the same tag without the flag is refused with a message
  naming `exact_digits`. Delete the smoke record.
- [ ] **Step 5:** commit.

### Task 2: finer transform-length table (T30)

**Files:**
- Modify: `generator/kt-core/src/fftsq/mod.rs` (`table_lengths`, `LAYOUTS` and its doc table, tests)

**Interfaces:**
- Consumes: `fftsq_measure_layouts` (ignored test, prints the largest error per length and digit size).
- Produces: `LAYOUTS` with extra rows; `layout_for` unchanged in meaning (the first row that fits), which now also
  is the fastest row that fits because slower rows are left out.

- [ ] **Step 1:** `table_lengths()` returns r·2^j for r in {1, 3, 5, 7, 9, 15, 25, 27}, 64 ≤ len ≤ 2^17,
  16 | len. Run `fftsq_measure_layouts`; log to `logs/t30_measure_layouts.log`.
- [ ] **Step 2:** new ignored test `fftsq_layout_timing`: for every candidate (length, chosen b) the median µs of
  2,000 `square_limbs` calls on a random full-capacity input after 200 warm-up calls, three rounds, best round;
  prints length, b, capacity bits, µs. Log to `logs/t30_layout_timing.log`.
- [ ] **Step 3:** build the table: walk the candidates by capacity, largest first, and keep a row only if its
  time is at least 2% below the time of the last kept (larger) row. All 34 present rows must survive or the
  removal is written into T30's result. Update the doc table (errors under both seeds for every new row).
- [ ] **Step 4:** tests: `fftsq_layout_for_capacity` also asserts capacities increase with length;
  the tests that walk `LAYOUTS` (`fftsq_square_matches_gmp_random`, `…_edges`, `fftsq_layout_error_margin`,
  `simd_passes_match_scalar`) now cover the new rows unchanged; add `chain_matches_special_at_every_layout`
  in `proof.rs`: for each row, a form whose N has `capacity_bits − 5` bits, 300 chain steps on both sides,
  residue equal to `SpecialMod`'s after every step, zero fallbacks.
- [ ] **Step 5:** `fft_verdicts_match_special` (the 878 forms) passes with zero fallbacks. Run the whole test
  suite and the Python tests.
- [ ] **Step 6:** T30 measurement: `kt time --digits D --reduce fft` at 3,000, 5,000, 10,000 and 20,000 digits and
  `step_breakdown`, before (commit of Task 1) and after; results in `TESTS.md`. Commit.

### Task 3: Gerbicz-checked chains (T31)

**Files:**
- Modify: `generator/kt-core/src/proof.rs` (chains, stats, tests)
- Modify: `generator/kt-core/src/search.rs` (`test_one`, `Outcome`, record fields, session settings)
- Modify: `generator/kt-cli/src/main.rs` (summary line; `--spot-check` help text)

**Interfaces:**
- Produces in `proof.rs`:
  - `ArithStats` gains `gerbicz_checks: u64` and `gerbicz_failures: u64` (added in `add`).
  - `pub struct FermatResult { pub probable_prime: bool, pub base: u32 }` (`base` 0 when 3 or 5 divides N).
  - `pub fn fermat_minus_checked(form: &Form) -> Result<(FermatResult, ArithStats)>`: base a = 3;
    x₀ = 3^K mod N (GMP), m squarings, probable prime iff the end equals 9.
  - `pub fn proth_checked(form: &Form) -> Result<(ProthResult, ArithStats)>`: as `proth_with(…, Fft)`, with the
    check.
  - Both run `fn checked_squarings(ch: &mut FftChain, x0: &Integer, n: u32) -> Result<Integer, GerbiczFailed>`:
    L = max(1, ⌊√(1.4·n)⌋); the first r = n mod L squarings with GMP (`SpecialMod`); then t = (n − r)/L blocks of
    L FFT squarings; after each block d ← d·x mod N with GMP (d starts as x_r); before the last block keep
    d_prev; at the end the check d_t ≡ x_r·d_prev^(2^L) (mod N), the L squarings of the right side with GMP.
    t = 0 means no FFT squaring and no check. On failure the caller repeats the whole test with
    `Reduce::Special`, counts `gerbicz_failures`, and returns the GMP verdict.
- Produces in `search.rs`: `Session`/`Settings` field `chain: String` (`"checked"` for new tags with a resolved
  Fft, `"plain"` otherwise and as the serde default for old records); record fields `gerbicz_checks`,
  `gerbicz_failures`, `fermat_prp`, `fermat_pseudoprimes`, `llr_disagreements` (serde default 0).
- Hunt order with `chain == "checked"`: `fermat_minus_checked`; composite → done. Probable prime → `llr_with_stats
  (Fft)`. LLR prime → `proth_checked`; prime → twin (certificate written and re-checked as now). LLR composite →
  `llr_with(Special)`: also composite → `fermat_pseudoprimes += 1`, go on; prime → `llr_disagreements += 1` and the
  hunt stops with an error, as a spot-check disagreement does today. No spot checks and no +1 re-checks in this
  order (`spot_checks`, `plus_checks` stay 0; `--spot-check` is accepted and ignored, said in its help text).

- [ ] **Step 1: failing tests** in `proof.rs`:
  - `checked_chains_match_plain`: on the 878 forms of `fft_verdicts_match_special` and on every odd K < 2^12 at
    m = 12, 14, 16: `proth_checked` equals `proth_with(Special)`; `fermat_minus_checked.probable_prime` is false
    ⇒ LLR composite, and LLR prime ⇒ probable prime; `gerbicz_failures == 0`; and the Fermat result equals GMP's
    `3^(N+1) ≡ 9` computed with `pow_mod`.
  - `checked_squarings_any_remainder`: n = L·t + r for r in {0, 1, L − 1} and t in {0, 1, 2, 7} returns GMP's
    x₀^(2^n) mod N.
  - `gerbicz_catches_injected_faults`: with the per-square threshold override at infinity, 1,000 trials at
    m = 954 (500 per side), each with one perturbation of size 1.0 on a carried coefficient at one random FFT
    squaring: `checked_squarings` returns `GerbiczFailed` in 1,000 of 1,000, and the public functions still return
    Special's verdict with `gerbicz_failures == 1`.
- [ ] **Step 2:** run, see them fail.
- [ ] **Step 3:** implement the chains.
- [ ] **Step 4:** failing tests in `search.rs`: a 300-digit hunt (seed 1) with the checked order finds the same
  twins and −1 primes as the same hunt with `--reduce special`; record has `chain == "checked"`,
  `gerbicz_checks > 0`, `gerbicz_failures == 0`, `spot_checks == 0`; a test fault that flips the FFT LLR verdict
  on a −1 prime stops the hunt with `llr_disagreements == 1`; an old-format record (no `chain` field) resumes
  with the plain order.
- [ ] **Step 5:** implement the order; CLI summary prints the new counts.
- [ ] **Step 6:** whole suite, clippy, Python tests (`tests/test_*.py`), certificates of the T22 twins re-check
  (`software/recheck_cert.py`).
- [ ] **Step 7:** T31 measurement (pre-registered): `kt bench` and a 12-thread 1,200-test hunt at 5,000 and
  10,000 digits, checked against plain with spot checks; results in `TESTS.md`. Commit.

### Task 4: records

- [ ] `TESTS.md` results for T30a, T30, T31; `LOG.md` entry; `report/PAPER_TRACKER.md` (§4.9 can now be written
  around the checked chains; §6.4 still waits for T35); README usage lines for `--exact-digits` and the new
  counts. Commit and push the branch.
