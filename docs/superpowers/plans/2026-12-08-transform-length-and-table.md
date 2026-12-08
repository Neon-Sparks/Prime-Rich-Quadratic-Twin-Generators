# The own transform at larger sizes: choice of length (A1) and a larger table (S2), plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.
> Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** above 10,000 digits the own transform (`--reduce vfft`) stops wasting a quarter to a third of its
length, and its table reaches past the size of the largest known twin (388,342 digits), so that users with
stronger machines can hunt there with the fast path.

**Why, and who decided:** the larger table is the author's decision of 8 Dec 2026 ("make a larger transform
table so other users can try breaking the record"); this PC does not hunt there (the author, same night: "we
shouldn't aim for a record"). The choice of length is my idea A1, tested first by T39's sharp prediction.

**Architecture:** both changes are in `generator/kt-core/src/vsq/mod.rs` (`VLAYOUTS`, `max_wrap`, `geometry`,
`vlayout_for`) with their measurements and tests in `vsq/chain.rs`. The transform itself (`vsq/kernel.rs`)
already takes any length 2^j or 3·2^j; nothing in it is planned to change. A hunt stores the reduction, not the
layout, so the layout a size gets may change between versions **only if every step stays exact**: the residues
do not depend on the layout, so records and resumes are unaffected.

**Spec:** this file (small change, the design is the sections below); ideas A1 and S2 in
`research/stage2_novel_ideas.md`; measurements pre-registered in `TESTS.md` before they run.

## Global constraints

- Built and measured only when no timed run is using the PC.
- The rule for a table row stays the one in force: the largest digit size b ≤ 22 whose largest round-off error
  is below 0.1 under two independent seed streams of 1,000 squarings at the fullest size the row takes, and a
  third seed re-measures every row in the test suite.
- The exactness of the wrap recovery must be shown for the new limit, not assumed: read `kernel::wrap_recover`
  and the size check `C_LIMIT` in `chain.rs` and state the bound (w products of two b-bit digits summed must
  stay exact in f64) in the code comment.
- Every verdict stays the same as with `--reduce special` (the existing agreement tests, extended to the new
  rows and wraps); whole suite on 8 and on 4 lanes; clippy clean.
- A gain is claimed only from a pre-registered timing on an otherwise idle PC (`kt bench`, T27b's method).

## Part A: choice of length (after T39, only if its sharp prediction holds)

Today `vlayout_for` takes the first row that fits with at most `min(len/8, 128)` wrapped coefficients. The
change: allow more wrap where it is cheaper than the next length.

- [ ] Read `wrap_recover` and time it: µs for w = 128, 256, 512, 1,024 wrapped coefficients against the µs of
  the transform at 3,072, 8,192, 16,384 and 32,768 (an ignored test like `vsq_step_time`; numbers into this
  file). This replaces my paper estimate (w²/4 multiplications).
- [ ] From those numbers fix a rule: `max_wrap(len)` = the largest w whose recovery costs at most a stated share
  (first guess: a fifth) of the saving against the next row, and never above the exactness bound; written as a
  formula in `max_wrap`, with the measurement cited.
- [ ] Tests first: `geometry` gives length 3,072 at m = 66,396 (wrap 183), 8,192 at m = 166,055 (wrap 225),
  16,384 at m = 333,645 (wrap 599), as far as the rule allows them; `no_wrap_and_full_wrap` and
  `vsq_layout_error_margin` run at the new fullest sizes (the error must still be below 0.1 there: more digits
  in the same length raise the round-off, so a row's b may have to drop by one, which the measurement decides);
  the agreement tests with Special at those three sizes.
- [ ] Re-measure the table at the new fullest sizes (`vsq_measure_layouts`), adjust rows if needed.
- [ ] Pre-register and run the timing (T42a): `kt bench --side fermat --reduce vfft` on T39's lists at 20,000,
  50,000 and 100,448 digits, one copy and 12 copies, before and after. Prediction to be written then (paper
  estimate: 1.2x, 1.3-1.4x, 1.2x). Keep the change at a size only where it is at least 5% faster on the whole
  PC; a size where it is slower keeps the old choice (the rule is then tightened).
- [ ] README (the comparison table gains the new rates), LOG, TESTS result, tracker; commit and push.

## Part B: a larger table

- [ ] Extend `vsq_measure_layouts` to lengths 65,536, 98,304, 131,072, 196,608, 262,144 (b from 16 up; allow
  b below 19) and run it (about 1,000 squarings per seed and digit size; minutes per length). Check first that
  nothing else caps the length: index types, the twiddle tables' memory (about 16 bytes × length per pass), the
  quotient's digits (`taps` ≤ 4, `MAX_KP_BITS`), the carry range at smaller b.
- [ ] Add the rows with their measured errors in the table's comment, as the existing rows have them. Expected
  reach (to be replaced by the measured rows): length 131,072 at 18-19 bits is about 710,000-750,000 digits,
  262,144 at 17-18 bits about 1.3-1.4 million.
- [ ] Tests first for each new row: the chain's steps equal GMP's on random residues (a few steps, both sides),
  `vsq_layout_error_margin` covers the row, `vlayout_for` picks it at a size just above the previous row.
- [ ] Pre-register and run the measurement (T42b): at 388,342 digits (T39's list; the known K must come out a
  probable prime) `kt bench --side fermat --reduce vfft` against `--side minus --reduce fft` and PFGW, one copy
  and 12 copies. Prediction then. A size above the record, about 400,000 digits, one copy, as a check that the
  path runs.
- [ ] If the whole-PC rate at 388,342 digits falls well below the one-copy rate times the cores (memory-bound),
  note it as the next idea (transform in cache-sized blocks; fewer lanes at these lengths) with the numbers;
  do not build it in this plan.
- [ ] README: a line on the sizes the fast path covers and what happens above; LOG, TESTS, tracker, ideas (S2
  built); commit and push.

## Review focus

1. A residue with the new maximum wrap whose wrapped coefficients are at the ends of the digit range: exact or
   marked failed, never silently wrong (extend the "extreme digits" test to the new wrap).
2. A hunt record made before the change, resumed after it at a size whose layout changed: same verdicts at
   the same positions (resume test at 20,000-digit geometry with a few tests, or at a small length forced to
   the same situation).
3. The 4-lane (AVX2) level at the new rows: measured errors can differ from 8 lanes; the margin test runs on
   both levels.
4. Memory at length 262,144 with 12 threads × 8 lanes: state the working set in the README line.
5. A K whose bit size changes the row chosen (taps): `vlayout_for` at 28-bit and 48-bit K around a row border.
