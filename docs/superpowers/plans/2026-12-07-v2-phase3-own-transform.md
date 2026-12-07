# V2 Phase 3 (own squaring transform, vertical digit-domain chain, T33) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run the −1 side tests of a hunt 8 candidates at a time per thread (4 with AVX2), with the residues kept as
balanced digits in vector lanes from start to end, so that the transform, rounding, carry and reduction all work
on 8 numbers at once.

**Architecture:** A new module `kt-core/src/vsq/` beside `fftsq`. `kernel.rs` is the T32 spike's "vertical"
right-angle transform (lane l of every vector belongs to number l). `chain.rs` is a `VChain`: W residues mod
N_l = K_l·2^m ∓ 1 (same m, different K) as f64 digit vectors; one step squares all of them, undoes the wrap-around
with a short exact product, reduces with a Montgomery step done on digits, and carries, without leaving the digit
form. `proof.rs` gets batch tests (`llr_batch`, `proth_batch`), and `search.rs` tests candidates in groups of W
when the reduction is the new one. The present one-number chain (`FftChain`, rustfft) stays as it is: it remains
the fallback, the +1 side test, and the reference the new chain is checked against.

**Tech Stack:** Rust (kt-core, kt-cli), `std::arch` AVX-512F/DQ and AVX2/FMA intrinsics behind run-time detection,
rug/GMP for set-up, end of test, fallback and all reference values in tests.

**Spec:** `docs/superpowers/plans/2026-12-07-v2-roadmap.md` (§4.2 C4 and C5, §5 Phase 3, T32 and T33), the T32
result in `TESTS.md`, and the T27-T29 results (the step today: 14.24 µs at 10,000 digits, 8.24 tests/s on 12
threads; gwnum: 5.6 µs and 18.8 tests/s).

## Global Constraints

- Pre-register T33 in `TESTS.md` (pass mark, prediction, adoption rule) before any timing run; results under the
  same heading; findings in `LOG.md`; `report/PAPER_TRACKER.md` after the result.
- Work on branch `v2`. Ask the author before merging into main. Pushing the branch is approved.
- No local paths, user names or personal details in the repository. No comparison with the author's earlier projects.
- Build with PATH = `~/.cargo/bin`, the Windows Python 3.11 folder, `/c/msys64/mingw64/bin`, `/c/msys64/usr/bin` in
  front (the test `tiny_hunt_finds_twin` calls `python` and needs gmpy2); never wrap cargo in MSYS `timeout`.
- Nothing changes for `--reduce special|generic|fft|auto` and for existing records; the new path is a new value
  `--reduce vfft`. Every verdict of the new path must equal the Special reduction's on every test in the suite.
- The power limit of the PC stays (author's decision): gains are judged by tests per second on the whole PC.
- The code must run on other machines: AVX-512F+DQ → 8 lanes, AVX2+FMA → 4 lanes, neither → `vfft` is refused with
  a message and `fft` is used by `auto`. No lane count or length is hard-wired to this PC.
- `cargo test -p kt-core --release`, `cargo test -p kt-cli --release` pass after every task;
  `cargo clippy --release --all-targets -- -D warnings` stays clean.
- Subagents, if used: model opus, effort medium.

## The arithmetic (decided here; the tasks implement it)

Notation: b digit bits, B = 2^b, L complex transform length (negacyclic length 2L digits), n = ⌈(bits(N) + 2)/b⌉
digits of a residue, w = max(0, 2n + 2 − 2L) wrapped product coefficients, q0 = ⌊m/b⌋, s = q0·b ≤ m, e = m − s,
K' = K·2^e = k0 + k1·B + k2·B² (three digits; needs K·2^e < 2^(3b), checked when a chain is made).

1. **Residue.** Lane l holds x_l as digits d_j (j < n + 3), integers stored as f64, |d_j| ≤ 2^(b−1) except the lowest
   three, which may reach 3·2^(b−1). x may be negative; invariant |x| < N·(1 + 2^−20). The chain keeps the
   Montgomery form z = x·2^s mod N (R = 2^s, not 2^m: N ≡ ∓1 mod 2^s as well, and s is a digit boundary).
2. **Square.** z_j = (d_j + i·d_{j+L})·θ^j (θ = e^{iπ/(2L)}), complex FFT of length L, pointwise square, inverse,
   times θ^−j/L: the negacyclic square c'_j = c_j − c_{j+2L}, j < 2L. Rounded to integers; the largest distance to
   an integer is kept per lane.
3. **Wrap-around.** For j < w: c_{2L+j} = Σ d_i·d_k over i + k = 2L + j, exact in f64 (at most w terms below
   2^(2b)); then c_j = c'_j + c_{2L+j}. Lengths are chosen so that w ≤ 128.
4. **Low carry.** Carry c_0..c_{q0−1} into balanced digits t_j; the carry out goes into c_{q0}.
5. **Montgomery step on digits.** T = H·2^s + Lo with Lo = Σ_{j<q0} t_j·B^j. −1 side: V = H + K'·Lo; +1 side:
   V = H − K'·Lo. As coefficients: V_j = c_{q0+j} ± (k0·t_j + k1·t_{j−1} + k2·t_{j−2}), j < q0 + 3 and beyond
   (H's coefficients run to 2L + w − q0). Every sum is below 2^52 in size, so f64 FMA is exact.
6. **LLR's −2.** z ← z − 2·2^s: subtract 2 from V_{q0} (LLR steps only).
7. **High carry.** Carry V into balanced digits v_j.
8. **Top quotient.** Per lane, scalar: A = Σ_{j≥q0} v_j·B^(j−q0) (an i128; |A| < 2^125 is checked), Vh = A >> e
   (floor), q = ⌊Vh/K⌋, r = Vh − q·K. New residue = (r·2^e + (A mod 2^e))·2^s + Σ_{j<q0} v_j·B^j ± q (+q on the −1
   side, −q on the +1 side): digits q0.. become the three digits of r·2^e + (A mod 2^e); q's three digits are added
   to (subtracted from) digits 0..2 without a further carry.
9. **Checks per step and lane:** round-off error ≤ the threshold of `proof::fft_threshold()`; every rounded
   coefficient below 2^50; |A| < 2^125; the high carry ends at zero above the digits kept. A lane that fails any
   check is marked failed and its test is repeated from the start with the Special reduction (counted as a
   fallback); the other lanes go on.
10. **Start and end of a test (GMP, once):** x → z = x·2^s mod N → balanced digits; digits → Integer mod N →
    x = z·2^(−s) mod N.

## Review Focus

- A lane whose check fires in the middle of a chain: the other lanes' verdicts must be unchanged and the failed
  lane's verdict must come from the Special reduction. Task 3 injects a fault into one lane.
- Fewer candidates than lanes (the end of a range, `--max-tests` not a multiple of W, a single candidate): padded
  lanes must not produce verdicts, counts or certificates. Task 4 tests group sizes 1, W − 1, W, W + 1.
- Sizes where 2n + 2 ≤ 2L (no wrap, w = 0) and where w is at its limit; m with e = 0 and e = b − 1; K with 3 to 62
  bits where K·2^e does not fit three digits (must be refused and sent to `fft`). Task 2 tests each.
- Residues near the ends: x = 0, 1, N − 1, and digits all at ±2^(b−1) (the largest product coefficients).
- A CPU with AVX2 but no AVX-512, and one with neither: `KT_SIMD=avx2` and `KT_SIMD=scalar` runs of the tests.

---

### Task 1: the vertical transform as a library module

**Files:**
- Create: `generator/kt-core/src/vsq/mod.rs`, `generator/kt-core/src/vsq/kernel.rs`
- Modify: `generator/kt-core/src/lib.rs` (`pub mod vsq;`)

**Interfaces:**
- Produces: `pub struct AVec` (64-byte aligned rows of 8 f64), `pub struct VPlan { pub len: usize, .. }` with
  `VPlan::new(len: usize) -> Result<VPlan, String>` (len = 2^j or 3·2^j, 64 ≤ len ≤ 2^16),
  `pub fn lanes(level: fftsq::Simd) -> Option<usize>` (8, 4 or None), and
  `pub fn negacyclic_square(level: Simd, plan: &VPlan, digits: &AVec, n: usize, out: &mut AVec) -> [f64; 8]`:
  for every lane the rounded negacyclic square coefficients c'_j (j < 2·len) of its first n digits, as integers in
  f64, row j of `out`; returns the largest round-off error per lane. `digits` row j holds digit j of all lanes.

- [ ] **Step 1: failing tests** in `vsq/mod.rs`: `negacyclic_matches_exact` (len 64, 96, 512, 768, 1536; b = 21;
  8 different random balanced digit vectors per call, n = len, 2·len and an odd n between; every output equals the
  exact negacyclic square computed with i128, error below 0.1); `lanes_do_not_mix` (one lane changed: only that
  lane's outputs change); `avx2_matches_avx512` (4 lanes at level Avx2 give the same integers as the first 4 lanes
  at Avx512, when both are available); `plan_refuses_other_lengths` (len 60, 80, 100, 2^17).
- [ ] **Step 2:** run, see them fail.
- [ ] **Step 3:** port the kernel from `generator/kt-spike/src/main.rs` (`lane_kernel!`, `Plan`, `AVec`,
  `weight_broadcast`, `unweight_broadcast`), with the unweight pass also scaling and rounding (magic-number
  rounding as `fftsq::round_scalar`, error and size per lane).
- [ ] **Step 4:** tests pass under `KT_SIMD` unset and `KT_SIMD=avx2`. Commit.

### Task 2: the digit-domain chain

**Files:**
- Create: `generator/kt-core/src/vsq/chain.rs`
- Modify: `generator/kt-core/src/vsq/mod.rs` (layout table and `vlayout_for`)

**Interfaces:**
- Consumes: Task 1's `negacyclic_square`, `VPlan`, `AVec`, `lanes`.
- Produces: `pub struct VLayout { pub len: usize, pub digit_bits: u32 }`, `pub fn vlayout_for(bits: u64) ->
  Option<VLayout>` (smallest table length with w ≤ 128), and
  `pub struct VChain` with `VChain::new(forms: &[Form], minus: bool, level: Simd) -> Result<VChain, String>`
  (1 ≤ forms.len() ≤ lanes, all with the same m; unused lanes copy lane 0), `fn lanes_used(&self) -> usize`,
  `fn set(&mut self, lane: usize, x: &Integer)`, `fn get(&self, lane: usize) -> Integer` (x in [0, N)),
  `fn square(&mut self)` (all lanes), `fn square_sub2(&mut self)` (one LLR step), `fn failed(&self, lane) -> bool`,
  `fn stats(&self, lane) -> ArithStats`, and `#[cfg(test)] fn inject(&mut self, lane, coefficient, delta)`.

- [ ] **Step 1: failing tests** in `chain.rs`: `step_matches_gmp` (for m in {300, 956, 3280, 16568, 33178} bits
  sizes, both sides, 8 random odd K of 40 bits, 6 random residues each plus 0, 1, N − 1: after 1, 2 and 5 `square`
  steps `get` equals x^(2^i) mod N, and after `square_sub2` steps the LLR recurrence); `edge_m_and_k` (m with e = 0
  and e = b − 1; K of 3, 20, 61 bits; K of 62 bits with e large is refused); `no_wrap_and_full_wrap` (a size with
  w = 0 and one with w at the table's largest); `extreme_digits` (residues whose digits are all ±2^(b−1));
  `injected_fault_fails_one_lane` (inject 0.4 into one coefficient of lane 3: lane 3 `failed`, the other lanes
  still equal GMP after 5 more steps); `partial_group` (3 forms: lanes 3.. are copies and are not reported).
- [ ] **Step 2:** run, see them fail.
- [ ] **Step 3:** implement steps 1-10 of "The arithmetic". The carries run as integer vector chains (bias and
  logical shift, so the same code serves AVX2 and AVX-512); the top quotient is scalar per lane.
- [ ] **Step 4:** the layout table. New ignored test `vsq_measure_layouts`: for every length 2^j and 3·2^j from 64
  to 2^15, the largest b whose largest round-off error over 1,000 random full-size residues is below 0.1 under two
  seed streams (the rule of `fftsq::LAYOUTS`), measured through `VChain::square` so the wrap-around is included.
  Paste the table into `vsq/mod.rs` with the measured errors; test `vsq_layout_error_margin` re-measures with a
  third seed (200 inputs per row).
- [ ] **Step 5:** tests pass under `KT_SIMD` unset and `=avx2`; clippy clean. Commit.

### Task 3: batch tests in `proof.rs`

**Files:**
- Modify: `generator/kt-core/src/proof.rs`

**Interfaces:**
- Consumes: `VChain`, `vlayout_for`, `lanes`.
- Produces: `Reduce::Vfft` (name "vfft", parsed by `Reduce::parse`);
  `pub fn llr_batch(forms: &[Form]) -> Result<Vec<(LlrResult, ArithStats)>>` and
  `pub fn proth_batch(forms: &[Form]) -> Result<Vec<(ProthResult, ArithStats)>>`: same verdicts and same x / base
  as `llr_with_stats` / `proth_with_stats`; any number of forms with one m (groups of `lanes` inside); a lane that
  failed is re-tested with `Reduce::Special` and its stats carry `fft_fallbacks = 1`;
  `llr_with_stats(form, Reduce::Vfft)` and `proth_with_stats(form, Reduce::Vfft)` call the batch form with one
  form; `pub fn vfft_available(form: &Form) -> bool`.

- [ ] **Step 1: failing tests:** `vfft_verdicts_match_special` (the 878 forms of `fft_verdicts_match_special`,
  grouped by m into batches: every verdict equal, zero fallbacks); `vfft_known_twins` (the twins of
  `fft_known_twins` and the three T22 twins prove prime on both sides); `vfft_fault_falls_back` (an injected fault
  in one lane: that candidate's verdict still equals Special's and its stats show one fallback);
  `vfft_group_sizes` (1, 7, 8, 9, 17 forms).
- [ ] **Step 2:** run, see them fail. **Step 3:** implement. **Step 4:** whole suite and clippy. Commit.

### Task 4: the hunt and the command line

**Files:**
- Modify: `generator/kt-core/src/search.rs`, `generator/kt-cli/src/main.rs`

**Interfaces:**
- Consumes: `llr_batch`, `Reduce::Vfft`, `vfft_available`.
- Produces: with a resolved `Reduce::Vfft` the hunt tests the −1 side in groups of `lanes` per thread
  (`test_group`), keeps the candidate order of the record, runs the +1 side and the spot checks as today (Special);
  `kt bench --reduce vfft` runs the file's pairs through `llr_batch` / `proth_batch`; `kt time --reduce vfft`.
  `--reduce auto` is unchanged in this plan (T33's adoption rule decides the default afterwards).

- [ ] **Step 1: failing tests** in `search.rs`: a 300-digit hunt (seed 1) with `Reduce::Vfft` gives the same
  twins, the same −1 primes and the same test count as with `Reduce::Special`, for `max_tests` 1, 7, 8, 9 and 200
  and for 1, 2 and 4 threads; a resume of a `fft` tag with `vfft` is refused; a stop request ends at a group
  boundary with a consistent record. In `main.rs`: `parse` of "vfft".
- [ ] **Step 2:** run, see them fail. **Step 3:** implement. **Step 4:** whole suite, clippy, Python tests. Commit.

### Task 5: T33 measurement and records

- [ ] Pre-register T33 in `TESTS.md` before this task's first timing run (it may be written any time before).
- [ ] `kt bench --reduce vfft` on the T27 candidate lists (one process, then 6 and 12 threads through a hunt) and
  three 10-minute hunts at 10,000 digits as T28's `t12` with `--reduce vfft`, with the power counters; the same at
  5,000 digits for 5 minutes. Step breakdown of the new chain (`vsq_step_breakdown`, ignored test).
- [ ] Results into `TESTS.md`, `LOG.md`, `report/PAPER_TRACKER.md`; apply the adoption rule; commit and push.
