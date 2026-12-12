# Log

## 2026-12-06

- Project skeleton created (README, LOG, TESTS, LICENSE, requirements, `software/_paths.py`).
- Prior-work check done (see `research/prior_work.md`): no search for the best k in kn² ± 1 twin pairs, and no
  published table of such k, was found; only the general Bateman–Horn framework and N ± 1 proof methods.
- Task 2: `software/kt_math.py` (family maths) and `tests/test_cpu.py` section 1 written; T1 passed (`SECTION 1 PASS`).
- Task 3: `software/kt_gpu.py` (GPU engine: forced p^2 classes, square guard for p <= 251, kernels score, ksum,
  brute) and section 2 of `tests/test_cpu.py`; T2 passed. Sieve 4.8-5.4 x 10^11 pairings/s on a 30-digit forced
  layout; every k scored at 5.1 x 10^8 k/s (12 digits about 30 min on the card).
- Task 4: `software/kt_digits.py` (size driver: configurations, combination order, checkpoints, STOP/PAUSE/RUNNING,
  progress.json, ledger, count) and `software/kt_cpu.py` (processor-only scorer for --cpu); section 3 of
  `tests/test_cpu.py` and `tests/test_resume.py`; T3 passed. Every k: 10 digits 46 s, 11 digits 199 s (4.95e8 k/s),
  12 digits would be about 30 min, so EVERY_K_MAX = 11. Above that each size tries three configurations (the number
  j of primes = 3 mod 4 forced into k: the best j by a processor estimate and its neighbours; j is 0 or 1 at 12-16
  digits and grows to 17 at 75). The work of a size is fixed in pairings, so a stopped and resumed run gives the same record.
  The best 1-digit k is 3 (C2 1.674), not 6: 6 is a residue mod 5.
- Task 4 review fixes: a size now uses its whole budget (filters relaxed in stages, then more configurations; 13
  digits at 2 min: 120 s of planned work, before about 2 s), every configuration reaches the whole size (L*M >= 10^D),
  each record says in words what was searched ("coverage"; from 12 digits only even k), the lock is atomic and also
  held by `count`, one checkpoint per tag. Measured cost model: 2.5e8 survivors scored a second, 0.03 s a progression
  plus 0.01 s a card batch. Sizes take 10-20% longer than planned plus a few seconds of refinement.
- Task 5: wrote `software/check_small.py` (independent 1-7 digit search, kt_math only); T4 pre-registered, preliminary run in a scratch folder.
- Task 5 result (scratch test_t5): winners 1-7 digits 3, 78, 462, 9030, 85470, 995610, 2905518 identical to the card, ALL 7 AGREE; check_small took 2 min 54 s, card run about 66 s.
- Task 6: `software/certify.py` (exact C(P), C(Q), C2 from class numbers, PARI quadclassunit, conditional on GRH),
  `software/bach_bound.py` (te Riele-Williams range for log L(1, chi_D), T = 5e8, on the card; conditional on RH) and
  `software/kt_verify.py` (commands finalists, interval, factor; `--results DIR`). The range is applied to the primitive
  character chi_D0 (D0 = k or 4k, -k or -4k) with the factor at 2 added exactly; odd p | k above 10^9 widen the upper
  end. T5 (i)-(iii) PASS: exact C2 within 7.8e-5 of the product to 10^8 for 50 k of 1-30 digits; ranges contain the
  exact values (half-width 0.01% at 1 digit to 0.13% at 27 digits). On the test_t5 bests (1-7 digits) every best value
  is inside its range, the exact values keep every winner and order, and every best k is proven squarefree. A range
  costs about 4 s a k on the card plus 6.5 s for R to 10^8; an exact value about 7 s (mostly R).
- Run 1 (6 Dec 2026, `kt_digits.py run 1 75 2 --seed 0 --tag run1`, 3.41 h): best squarefree k for every size from 1
  to 75 digits. Every k scored up to 11 digits; 2 minutes of forced-prime search a size above. C2 of the winner:
  1.675 (1 digit), 14.6 (10), 20.0 (24), 24.4 (50), 27.07 (75); the largest is 27.076 at 73 digits. Every winner from
  2 digits is even and divisible by 3 and carries most small primes = 3 mod 4. Four sizes (45, 50, 70, 73) ran 4-8
  times over their budget; cause still to be found before any run 2.
- Run 1 checks: T4 `ALL 7 AGREE`; T6 PASS (all 75 winners proven squarefree with D digits, C2 to 10^6/10^7/10^8
  within 0.083%, ranges contain every best value, half-widths up to 0.353%; exact values for the 180 finalists of
  1-36 digits keep every winner and top-5 order); twin counts match the prediction (mean z -0.04, sd 0.89).
- T7 (square multipliers, `software/t7_square.py`): k = a^2 m never gives more twins below a fixed size than m. In the
  one pair where every p | a is forced (a = 2, m = 3) the counts are identical (17284); otherwise k's count is about
  1/a of m's, while C2(k)/C2(m) is 2 or 1. A large C2 from a square factor is not a real gain.
- Stage 2A task 1: Rust workspace `generator/` (GNU toolchain, `kt-core`, `kt-cli`) and the segmented prime generator
  `primes_in` / `PrimeChunks`; T8 passed. pi(10^10) = 455,052,511 by chunks in 19.7 s (release, one thread).
- Stage 2A task 3 (6 Dec 2026): sieves `RecordSieve` (odd K, fixed m) and `FamilySieve` (c, fixed k and e) in
  `generator/kt-core/src/sieve.rs`, stages, binary checkpoints with a checksum; T10 passed (survivors equal trial
  division exactly). Speed per thread (release, one thread, 2·10^8-wide prime windows): record mode 9.2·10^6 primes/s
  near 10^9 and 8.5·10^6 near 10^11; family mode 2.4·10^6 near 10^9 and 2.0·10^6 near 10^11 (two to four Montgomery
  powers a prime: 4^e, a root, and for p ≡ 1 mod 4 an inverse and two square roots). Generating the primes alone
  runs at 2.3-3.0·10^7 a second.
- Stage 2A task 4 (6 Dec 2026): Proth and LLR tests, certificates and the independent checker
  (`generator/kt-core/src/proof.rs`, `software/recheck_cert.py`, `tests/test_recheck.py`); T11 passed. LLR uses
  Rödseth's start value (smallest x >= 3 with ((x−2)/P) = 1, ((x+2)/P) = −1), checked against Küçüksakallı, J. Integer
  Seq. 21 (2018) 18.6.2, Theorem 4 (after Rödseth 1994; the BIT and Math. Comp. originals were not reachable). The
  tests agree with BPSW on every number tried (odd K < 2^12 at m = 12, 14, 16; 3 | K < 2^16 at m = 16, 18, 20; every
  valid K at m = 1-11). One test with GMP (release, K = 2^40 − 1): LLR / Proth 0.5 / 0.5 ms at 300 digits,
  20 / 11 ms at 1,000, 78 / 55 ms at 2,000, 0.19 / 0.16 s at 3,000, 0.72 / 0.56 s at 5,000, 4.07 / 3.02 s at 10,000.
- Stage 2A task 5 (6 Dec 2026): hunt pipeline `generator/kt-core/src/search.rs` and the `kt` program
  (`kt time`, `kt test`, `kt sieve record|family`, `kt hunt record|family`); T12 passed. Default range: about 20
  expected twins (n = 20·ln²N/(4Π₂) odd K or c, capped at 10^9). Automatic depth: stages from 2^16 doubling, stop after
  the first stage whose wall seconds × threads / removed pairs exceeds t (median of 3 single-thread LLR tests), cap
  2^40. Sample `kt hunt record --digits 300 --twins 10` (12 threads, seed 0): t = 0.53 ms, depth chosen 2^27
  (134,217,728; 0.19 s of sieving), 8,518 survivors of 3,595,368 odd K, expected 427 tests a twin; 10 proven twins in
  5,950 −1 tests and 309 +1 tests, 0.82 s in all; resumed to 12 twins under the same tag; all 12 certificates OK by
  `recheck_cert.py`. At 2,000 digits the same rule sieved to 2^38 (163 s, 1.6·10^8 odd K, 192,581 survivors,
  expected 9,630 tests a twin, t = 0.067 s); the first twin came at test 298 (6 s of tests). The rule assumes every
  survivor is tested; a hunt for one or two twins in a 20-twin range tests only a few percent of them, so the sieve
  is deeper than that hunt needs.
- Stage 2A task 5 fix round (6 Dec 2026): automatic depth now values a removed pair at t·f, f = min(1, N_needed /
  survivors), N_needed = twins wanted × E(B) (or the tests that fit a time cap). For one twin at 2,000 digits the depth
  fell from 2^38 (163-177 s of sieving, 192,581 survivors) to 2^34 (15 s, 240,424 survivors, 12,029 tests a twin
  expected); the twin came after 9,634 tests and 157 s of testing (172.8 s in all; expected about 15 + 172 s against
  163 + 138 s before). Default batch now about 10 s of wall time; family ranges also check the largest odd c for
  K < 2^m; `results/stage2/sieve/` is git-ignored.
- Stage 2A task 5b (6 Dec 2026): special-form reduction (`SpecialMod` in `generator/kt-core/src/proof.rs`): with
  K·2^m ≡ ±1 mod N = K·2^m ∓ 1, x = hi·2^m + lo, hi = q·K + s reduces to lo + s·2^m ± q (repeated while
  x > K·2^m, then a conditional subtraction), with no per-step allocation. Default for `kt time`, `kt test` and
  `kt hunt` (`--reduce generic` keeps GMP's `%` / `powm`; the hunt JSON stores `reduce` and a resume with another
  value is refused). `verify_certificate` and `recheck_cert.py` keep the generic arithmetic. T12b passed. One test
  (release, K = 2^40 − 1), LLR generic / special and Proth generic / special: 300 digits 0.6 / 0.3 and 0.4 / 0.3 ms;
  1,000: 11 / 4.7 and 9.2 / 4.5 ms; 2,000: 66 / 26 and 56 / 25 ms; 3,000: 0.195 / 0.073 and 0.157 / 0.070 s;
  5,000: 0.71 / 0.24 and 0.55 / 0.24 s; 10,000: 4.05 / 1.15 and 3.02 / 1.15 s (LLR 3.5× faster, Proth 2.6×).
- Stage 2A task 6, calibration (6-7 Dec 2026). T13 failed its pre-registered pass mark; T14 passed. Tables are in
  `results/stage2/calibration.md` and the figures are `report/figures/s2_*.png`.
  - **Record mode, automatic depth, special reduction, 12 threads.**
    - 300 digits: 10 twins in 0.6 s.
    - 1,000 digits: 3 twins in 28 s.
    - 2,000 digits: 1 twin in 76 s.
    - 3,000 digits: 1 twin in 24 min. The twin was 592482643137·2^9924 ± 1, found after 94,148 −1 tests; about
      25,500 were expected.
    - The test counts at 300, 1,000 and 3,000 digits fell outside the 5-95% range. Pooled over the runs, the −1 primes
      (1,351 against 1,343 expected) and the twins (18 against 17.7 expected) match the model. Independent BPSW
      checks of `kt test` at m = 954, 3,280, 6,602 and 9,924 found no disagreement on over 2,400 −1 primes. So we read the
      failure as chance in single-twin runs and a pass mark that was too tight.
  - **Speed.**
    - Throughput: 72.5 tests/s on 12 threads, against 14.0 on 1 and 66.3 on 6. The 6 cores are the limit;
      hyper-threading adds 9%.
    - Predicted time per twin: 6.3 min at 3,000 digits, 50 min at 5,000 and 14 h at 10,000, with the current GMP
      squaring and the sieve capped at 2^40 (the limit of `--depth auto`).
  - **T14, family mode at 300 digits, c up to 10^6.**
    - The table k found 171 twins, against 3, 4, 37, 34 and 15 for five random squarefree k. All six counts are
      within |z| < 1.8 of their predictions.
    - The same twins were found at every sieve depth.
    - At the automatic depth the time per twin is about equal for every k (0.05-0.07 s).

## 2026-12-07

- Stage 2C Task 1: `generator/kt-core/src/fftsq.rs`, squaring with a floating-point FFT (rustfft 6, balanced
  digits, real input packed two per complex value). T15 PASS: squares equal GMP's on every random and edge input.
  - Layout table measured (34 lengths from 64 to 131,072): digit sizes 23 at length 64 down to 19 at 131,072,
    largest error 0.023-0.098 over 1,000 random full-size inputs each.
  - Structured inputs with all digits near one extreme reach output coefficients near 2^52, beyond what the
    round-off check can see. `square` now also reports error 0.5 when an output reaches 2^49, so the caller falls
    back to GMP for such inputs.
  - Median squaring time against GMP: 1.6 against 1.1 µs at 1,000 digits, 5.1 against 6.2 at 3,000, 20.7 against
    32.0 at 10,000, 59 against 150 at 30,000, 156 against 427 at 70,000. Below 10,000 digits the scalar steps around
    the transforms (spectrum, rounding, carry) cost more than the transforms.
- Stage 2C Task 1 review fixes: `square_checked` reports the three checks (round-off, output size, carry)
  separately. New tests show the round-off check catching errors on its own: natural (digit size 21 at length
  65,536, errors 0.31-0.34 below the size guard) and injected (±0.6 on one coefficient gives a wrong square that
  only the round-off check sees). The layout table now needs the 0.1 rule under two seeds; length 64 drops from
  23 to 22 bits. The margin test uses a third seed. T15 pass mark amended (see TESTS.md).
- Stage 2C Task 2: `--reduce fft|auto` in `kt time`, `kt test` and `kt hunt` (`proof.rs`, `search.rs`, `kt-cli`).
  Fft squares with `FftSquarer`, redoes any square with error above 0.25 on GMP (a fallback), then reduces with
  `SpecialMod`; the LLR start value and Proth's a^K stay on GMP. `proth_with_stats` / `llr_with_stats` return
  `ArithStats` (squarings, fallbacks, largest accepted error). `auto` times 3 rounds of 256 LLR steps per method
  (plus building the squarer) and picks special or fft; the hunt resolves it once for a new tag and stores
  `reduce_resolved`, which a resume must match (`auto` keeps it; old records resume with their `reduce`). Fft hunts
  re-test about 1 in N −1 composites with special (`--spot-check N`, default 100; a disagreement stops the hunt
  naming K and m) and record `fft_fallbacks`, `max_fft_error`, `spot_checks`, `spot_disagreements`. T16 PASS:
  878 forms at m = 954-9,924 (the BPSW-checked lists in `results/stage2/checks/` and 800 seeded K) give the same
  verdicts with fft and special, 8.9 million FFT squarings, zero fallbacks, largest error 0.125.
  - `kt time` (one thread), special / fft LLR: 300 digits 0.37 / 0.78 ms; 1,000: 4.7 / 6.6 ms; 2,000: 25.7 / 27.0
    ms; 3,000: 71 / 62 ms; 5,000: 245 / 205 ms; 10,000: 1.17 / 0.83 s (1.41× faster; Proth the same). The predicted
    2-2.5× at 10,000 digits was missed; below about 2,500 digits fft is slower, and auto picks special there.
    Log: `logs/s2c_time_rustfft.log`.
- Stage 2C Task 2 review fixes: `auto` is now the default `--reduce` of `kt time`, `kt test` and `kt hunt` (library
  callers keep `Reduce::default()` = special); an `auto` resume reuses the stored `reduce_resolved` without timing
  again (test `resume_with_auto_reuses_stored_resolved`); the LLR step loop is one helper shared by the special and
  fft chains and by `resolve_auto`'s timing; the spot-check error prints both results. Auto picks special at 2,000
  digits and fft at 5,000. Tracked: the existing timing-based test `auto_depth_rule` failed once
  (`quick.depth <= all.depth`) while the new heavy tests ran in parallel; it passes alone and in the full runs.
- Stage 2C Task 3, fast step pipeline (T17). The FFT chain now keeps the residue as raw u64 limbs and reduces it mod
  K·2^m ± 1 on the limbs (own safe code: the special reduction with the division by K done by a precomputed
  inverse, in four overlapping parts; K above 2^64 keeps the `Integer` path); one squarer per thread and transform
  length is cached and reused across tests; the digit split, spectrum pass and rounding have AVX2 and AVX-512
  versions chosen at run time, bit-identical to the scalar ones (unsafe code only in `fftsq/simd.rs`); the carry
  packs two digits at a time. `step_breakdown` at 10,000 digits: 24.8 → 15.1 µs per LLR step (transforms 7.8 of
  it). `kt time` special/fft LLR: 300 digits 0.67, 700 0.92, 1,000 1.08, 1,500 1.38, 2,000 1.53, 3,000 1.97,
  5,000 2.00, 10,000 2.29 (0.513 s against 1.173 s). Predicted 12-15 µs and 2.3-2.9× at 10,000 digits: just missed
  (15.1 µs, 2.29×); predicted crossover 1,000-1,500 digits: it is near 850. `fft_verdicts_match_special`: same 878
  forms, verdicts, 8.9 million squarings, zero fallbacks, largest error 0.125 as T16. `resolve_auto` no longer adds
  the planning cost (the cache spreads it); auto picks fft from 1,000 digits. Measured and dropped: a segmented
  carry (slower). Tracked: `resume_tests_each_survivor_once` failed once (`sieve_stages` differed) in one full run
  and passed alone and in the next three full runs; it uses the special reduction only. Log:
  `logs/s2c_time_step.log`.
- Stage 2C Task 3b, division-free reduction (T19). The FFT chain for K < 2^64 now keeps the residue in Montgomery
  form z = x·2^m mod N and reduces each square with REDC, R = 2^m: H + K·L on the −1 side and H − K·L + N on the +1
  side (one multiply-by-K pass), then one quotient from the top three limbs brings it into [0, N); no division of
  the long high part by K. LLR steps are z ← REDC(z²) − 2·2^m mod N, Proth steps z ← REDC(z²); the start values go
  into Montgomery form with GMP once, the ends compare z with 0 and with the form of −1. `LimbMod` (four-part
  division) is removed; K ≥ 2^64 keeps the `Integer` path. `step_breakdown` at 10,000 digits: reduce 2.26 → 0.63
  µs, step 15.27 → 13.76 µs. `kt time` special/fft LLR: 300 digits 0.84, 700 1.15, 1,000 1.23, 3,000 2.23, 10,000
  2.63 (0.442 s against 1.164 s); auto picks fft from 700 digits. Predicted at most 0.6 µs for the reduction and
  12.5-13.5 µs per step (both just missed) and 2.6-2.8× at 10,000 digits (met). Fusing the pass into the carry
  sweep was measured and dropped (carry + reduce 3.18 → 3.94 µs, slower). `fft_verdicts_match_special`: same 878
  forms and verdicts, 8.9 million squarings, zero fallbacks, largest error 0.125. Log: `logs/s2c_time_mont.log`.

## 7 Dec 2026: intermittent resume-test failure explained (serde_json float parsing)

`resume_tests_each_survivor_once` failed twice at random on the stage2c branch (once with `sieve_stages` differing after
write and read-back). Cause: serde_json parses f64 exactly only with its `float_roundtrip` feature; without it, 219,876
of 2,000,000 timing-like values read back 1 ulp off in a scratch test (0 with the feature). Hunt records hold measured
seconds, so a record could differ from itself after a write and a read. Fixed by enabling the feature in
`generator/kt-core/Cargo.toml`, with the regression test `record_floats_round_trip_exactly` (failed 1 ulp low before,
passes after). Full suite: 58 passed, 8 ignored. An earlier failure of the same test (lock file) is a different symptom
and stays unexplained.

## 7 Dec 2026: T18, re-calibration after plan 2C (PASS)

With `--reduce auto` (resolving to the FFT chain with Montgomery reduction) the whole program found and proved 7 twins
at 1,000-3,000 digits; all 7 certificates re-check; 0 FFT fallbacks; 0 spot-check disagreements; pooled −1 primes and
twins match the model (z = +0.03 and −0.67). Whole-PC throughput at 3,000 digits rose from 72.5 to 128.6 −1 tests/s
(1.77×), short of the predicted 140-175: the FFT chain scales over threads less well (4.77 effective threads against
5.18 for GMP) and a test inside the hunt takes 37 ms against 31.5 ms in `kt time`. Possible causes to measure next:
the AVX-512 clock reduction with all cores loaded, and shared L2/L3 between hyper-threads. One test is 2.66× faster
than GMP at 10,000 digits; the predicted time per twin there falls from 13.8 h to 5.6 h (depth capped at 2^40, so a
deeper GPU sieve is the next lever). Tables `results/stage2/calibration_2c.md`, figure `report/figures/s2c_speedup.png`.

## 7 Dec 2026: final review of plan 2C, fix wave

Eight findings of the whole-branch review fixed before merging `stage2c`. (1) Minimum Rust pinned:
`rust-version = "1.89"` in both Cargo.toml files (the review said 1.88; clippy's MSRV check showed the AVX-512
intrinsics in `fftsq/simd.rs` are stable only from 1.89), stated in the README; the channel stays stable. (2) Wording:
fft is FFT squaring then Montgomery reduction for K < 2^64 (special reduction for larger K) in the CLI help, the
`Reduce::Fft` doc and spec §6.3, which also records the re-scope (no own AVX-512 transform; 2.66× measured at 10,000
digits, so the 3× target was not met). (3) With fft, every +1 composite after a prime −1 side is re-tested with
special; a disagreement stops the hunt (new record counters `plus_checks`, `plus_disagreements`, serde default).
(4) FFT outputs above the carried ones must round to zero, otherwise the square is redone with GMP. (5) README:
auto times on one thread, so near the ~700-digit crossover a many-thread hunt may favour special. (6) `kt sieve
--reduce` (default auto) times the automatic depth with the method a hunt would use. (7) `kt test` without `--cert`
re-checks an fft twin with GMP before printing "twin primes". (8) An error from a test inside the hunt now records
the session. New tests (TESTS.md T15, T16 notes): all seen to fail first, all pass; full suite 66 passed, 8 ignored;
clippy has no new warnings. No slowdown measurable at 10,000 digits (`kt time --reduce fft` 0.442-0.462 s against
0.443-0.459 s for the build before, same session).

## 7 Dec 2026: plan 2C merged into main

`stage2c` merged into main as 39ac84f with the author's OK. The full suite passes on main: kt-core 63 passed and
8 ignored, kt-cli 3 passed. The branch and the plan's working folder are deleted. Next plan: whole-PC throughput with
AVX2 forced against AVX-512 (all-core clock), then the GPU sieve (2B) and batched GPU tests (2D).

## 7 Dec 2026: T20, AVX2 against AVX-512 on the whole PC

New `KT_SIMD` switch (auto, avx512, avx2, scalar; 38e6854) picks the vector level of the FFT passes per run; hunt
sessions record it. T20 (12 threads, two rounds): AVX2 against AVX-512 −2.7% and −1.6% at 3,000 digits, +3.3% and
+3.8% at 10,000; on one thread AVX-512 is 8-17% faster. The processor performance counter is 4.2-8.0 points lower with
AVX-512, so the all-core clock drop is real, and it outweighs AVX-512's speed on many threads at 10,000 digits.
By the pre-registered rule AVX-512 stays the default. T21 (pre-registered after T20) measures 5,000, 10,000 and
20,000 digits with larger samples to decide a size-based default for multi-thread hunts. Also seen: at 10,000
digits most of a 2^30 CPU sieve (61 s) is clearing about 10⁹ bits for small primes; the GPU sieve plan (2B, spec
§6.4, `docs/superpowers/plans/2026-12-07-stage2b-gpu-sieve.md`) therefore puts the bitset on the card as well.

## 7 Dec 2026: T21, and the release re-scoped to 5,000 digits

T21 (larger samples): AVX2 only 1.0-1.4% ahead of AVX-512 on 12 threads at 5,000-20,000 digits, below the fixed 2%
mark, so AVX-512 stays the default everywhere; T20's 3.5% at 10,000 digits came from short runs. Round 2 was cut short
once the outcome was fixed. The author re-scoped: the first release (software, paper, GitHub) is finished today at
5,000 digits; the GPU sieve (plan 2B, tests renumbered T23-T26) and 10,000-digit twins follow, and the paper and
GitHub are updated after. T22, the final 5,000-digit hunt (3 twins, 150-minute cap), started.

## 7 Dec 2026: paper drafted and fact-checked

`paper/paper.md` (first release, 5,000-digit scope) and `paper/summary.md` written from the records, with new figures
from `software/paper_figures.py`; an independent check against the records fixed six small errors in the draft.
It also showed three T20 ranges in TESTS.md were slightly too narrow (computed by hand from the table): corrected to
a counter gap of 4.2-8.0 points (was 4.4-8.0), scalar 21-28% slower on 12 threads (was 22-28%) and 45-54% slower on
one thread (was 47-54%); the verdicts against the predictions are unchanged. The C2 wording in `results/kt_record.md`
now matches the code ((1/4) × product over all primes, p = 2 included).

## 7 Dec 2026: T22, three proven 5,000-digit twins (first release)

The final 5,000-digit hunt passed: 1037982114183·2^16568 ± 1, 1039605699423·2^16568 ± 1 and
1038364958103·2^16568 ± 1, each proven and re-checked, in 71.2 minutes (23.7 per twin; predicted about 62 for three).
Fewer tests than expected were needed, but throughput was 3.9 effective threads instead of T18's 4.77: thread scaling
of the FFT chain falls with size, the main open speed question. Results added to the paper, README, TESTS and tracker.

## 7 Dec 2026: paper V1 as PDF and Word; outside review checked; V2 roadmap

Paper V1 exported to `paper/paper_v1.pdf` and `paper/paper_v1.docx` (`software/paper_export.py`).
A reader's review of paper V1 (made with ChatGPT) was checked against the paper and the records. Its figures match
the paper. Seven of its points are fair and go into paper V2: "exact" values need a stated bound for the cut
product R; "every k scored" is a ranking by a cut product, not a proof of the maximum; "lower bounds" in Figure 1
should be the interval's lower end; "no twin can be silently lost" overstates a sampled check; T14 rests on one
size; the 10,000-digit times are predictions; several references are Wikipedia pages. Its PARI point (`bnfcertify`)
is feasible only for small sizes. Its comparison with the author's earlier work is not used.

The plan was then reviewed for untried ideas (`docs/superpowers/plans/2026-12-07-v2-roadmap.md`). New for V2:
Gerbicz-checked squaring chains on both sides (a Fermat test on the -1 side, LLR kept as the proof), so every
"composite" is a checked computation; a timing against PRST and PFGW on our own candidates; a look at clock and
power under load (counter 162 when lightly loaded today against 130-156 in the T20 hunts; 6 threads gave only 3.7
times the one-thread rate at 3,000 digits); a finer table of transform lengths (5,000 and 10,000 digits each miss
a shorter length by 3%); wrap-around squaring with a short exact low product; and an own squaring-only transform,
chosen by a spike. Checked and rejected again: K built only from 2, 3 and 5 (a half-length transform, but the sieve
cannot go deep; about break-even). Nothing was run; tests T27-T35 are to be pre-registered when each phase starts.

## 7 Dec 2026: V2 Phase 0, T27: the yardstick (PASS), and what was found on the way

Work is on branch `v2`. T27-T29 and T32 were pre-registered; `kt bench` (time a list of "K m" pairs) was added for
the comparison.

**T27.** PRST 14.0 and PFGW 4.1.9 (gwnum 31.6) were timed against `kt` on the same 20 sieved candidates at 5,000,
10,000 and 20,000 digits and on the three T22 twins. All verdicts agree and kt had no FFT fallbacks. On one thread
PFGW's test is 2.6-3.0 times faster than kt's (0.185 s against 0.485 s at 10,000 digits: 5.6 µs against 14.6 µs
per squaring), more than the 1.3-2.2 predicted; PRST's Proth and Fermat tests are 2.3-2.9 times faster, its
default −1 test only 1.1-1.3 times. On the whole PC at 10,000 digits the best rates are kt 8.79, PRST 8.98 and PFGW
18.80 −1 tests per second: a factor 2.14, above the 1.5 of the decision rule fixed beforehand, so **the own
transform (Phase 3) comes before the GPU sieve (Phase 2)**. No program gets more than about 4.3 one-thread
equivalents from the 6 cores, which T28 looks at. Only our own program's results count; the two others are
yardsticks.

**Sizing.** `record_sizing(10000, 40)` gives m = 33,176, and with that m only K ≥ 1,068,719,790,627 give exactly
10,000 digits; smaller 40-bit K give 9,999. So the earlier "10,000-digit" timing hunts ran mostly on 9,999-digit
numbers (the timings are unaffected in any way that matters; the label was loose). The exact rule for every 40-bit
K is m = 33,178 (5,000 digits: 16,568 as used; 20,000: 66,398). An `--exact-digits` option is the first task of the
Phase 1 plan, so that every twin of the 10,000-digit hunt has the stated number of digits.

**Prior work, checked again.** Two arXiv papers that an earlier search had listed as "relation unclear" were read
in full text (arXiv:2308.01152 and arXiv:2606.29250): neither treats the pair kn² ± 1, a best k, or large twins;
`research/prior_work.md` says what each contains. The first one raised a point about our own paper: Bateman–Horn
is stated for fixed polynomials, and our Stage 2 counts use a coefficient 2^m far larger than the K range, where
even the uniform version assumed in that paper guarantees nothing useful. Paper V2 is to state the Stage 2 count as
a named working assumption supported by T13, T18 and T22 (roadmap P11). A second new point: a ceiling for C2(k)
conditional on GRH, to say how much room is left above the best k found (roadmap P12, optional T38).

**T28: the PC is held to 65 W (PASS for correctness).** Three 10-minute hunts at 10,000 digits with the clock and
package power sampled each second. In every setting the processor draws 81-84 W for the first half-minute of the
tests, then steps down to 64-66 W and stays there, and the clock steps down with it: a long-term power limit, not
heat. With 12 threads the clock is 2.74 GHz against 4.26 GHz lightly loaded (predicted 5-20% lower; it is 27-36%
lower), and 6 cores × 106/164 = 3.9 is the "about 4 one-thread equivalents" seen since T13. So on this PC the rate
is set by joules per test: 8.0 J with 12 threads (8.24 tests/s), 8.3 J with 6 pinned threads (7.90), 9.4 J with 6
free threads (7.00). 12 threads stay the default by the fixed rule. Raising the limit in the BIOS, with cooling to
match, is the author's decision: the first half-minute, at 81-84 W, ran 12-14% faster. Two consequences for the
work: a gain should be judged by work per joule on the whole PC, not by one-thread time alone, and the graphics
card, with its own power budget, is worth more than its raw speed suggests.

**T29: where a step goes.** At 10,000 digits a step is 14.24 µs: the two transforms 7.77 (55%), carry 2.69,
spectrum 1.35, load 0.89, round 0.84, reduce 0.65. The transform's share grows with size (50% at 5,000 digits, 60%
at 20,000). gwnum's whole squaring (5.6 µs, from T27) is less than our two transforms alone, and less than our
other passes together (6.5 µs). So the own transform must do both things: a shorter, faster transform and fewer
passes over the data around it.

**The power limit stays.** Asked after T28, the author decided to leave the 65 W limit as it is, for safety. Every
V2 gain is therefore judged by tests per second on the whole PC at 65 W.

**T32: the spike says go.** A throwaway benchmark (`generator/kt-spike`) timed three own layouts of a
squaring-only transform against rustfft. All outputs match the exact product. At 10,000 digits on 6 threads the
best own layout (8 numbers side by side in one vector, at the shorter wrap-around length 1,536) takes 8.21 µs per
squaring against rustfft's 15.84 at the present length: 1.93 times faster, above the 1.3 of the rule fixed
beforehand; on 12 threads 2.13 times. The own layouts were 1.2-1.4 times slower than predicted from operation
counts. The vertical layout is chosen for T33: carry and rounding can use the same 8 lanes, and it carries over to
AVX2 (4 lanes) and to other machines. Estimated whole-PC gain from the transform alone: about 1.6 times (not
measured; rounding, carry, reduction and the wrap-around recovery are outside the spike).

**Order of work.** The Phase 1 plan is written (`docs/superpowers/plans/2026-12-07-v2-phase1-cheap-gains.md`). The
transform-layout spike T32 is brought ahead of T30 (finer transform lengths), because T30 only matters for the
lengths the transform after the spike will use.

**T33: the own transform is in, and the whole PC tests 2.2 times as fast (PASS, adopted).** The new reduction
`vfft` tests 8 candidates at once per thread: digit j of all 8 numbers sits in one AVX-512 vector (4 numbers with
AVX2), the residues stay in digit form from start to end, the transform is our own right-angle transform at length
1,536 instead of 2,048 at 10,000 digits (the 91 coefficients that wrap around are restored by a short exact
product), and the Montgomery step and the carries run on the digits in the same lanes. Every verdict equals the
GMP path's on the 878 reference forms and the known twins; hunts give the same record as before for any thread
count and group size; a fault in one lane sends only that number back to GMP. Measured: one thread at 10,000
digits 0.201 s per number against 0.446 s (5.89 µs a step against 14.24); 12 threads in a hunt 18.20 −1 tests/s
against 8.24, at the same 66 W, so 3.63 J per test against 8.0; at 5,000 digits 85.6 against 37.6 tests/s. All
five predictions were met, the step time just under its range. By the rule fixed beforehand, `--reduce auto` now
picks `vfft` for new record hunts. PFGW's best whole-PC rate on this PC was 18.8 (T27, measured on fixed lists):
we are about level with it now, and our figure still carries about 6% of spot checks.

Three things learned. (1) The transform with its square and rounding is now 89-92% of a step; the passes around
it, which were a quarter of the old step, are 0.66 µs. Further gains must come from the transform itself (its
length, its passes over memory) or from doing fewer tests. (2) Over millions of squarings the largest round-off
error is about a third above what the 1,000-squaring table measurement shows (0.125 against 0.094 at length 512
with 22-bit digits); still half the threshold, and a miss only costs a GMP re-test. (3) At 20,000 digits the gain
is 1.78, not 2.2: length 3,072 would need 183 wrapped coefficients and the limit is 128, so 4,096 is used. Raising
the limit is a tuning step for later.

**Next: T31, every −1 test checked.** With tests this fast the 1-in-100 spot checks cost about 6% for 1% of the
cover. T31 (pre-registered) replaces them by a Fermat test with the Gerbicz check in the same lanes, which covers
every squaring of every test for an estimated 2-4%.

**T31: every −1 test is now checked, at no cost in speed (PASS, adopted).** A `vfft` hunt now gives the −1 side a
Fermat test to base 3 in the same vector lanes, and that chain carries the Gerbicz check: the squarings are cut
into about √(m/5) blocks (88 at 10,000 digits), a running product of the block ends is kept with GMP, and one
identity between the last two products must hold at the end; its squarings also run in the lanes. A number whose
check fails is tested again with GMP. A Fermat composite is done; a probable prime gets the LLR test and then the
+1 test with GMP, so every "prime" still comes from GMP arithmetic. In tests, 1,000 of 1,000 injected silent
faults (a wrong residue with no round-off flag, which the old checks cannot see) were caught. Measured: the check
costs 2.2% of a test on one thread at 10,000 digits (2.5% at 5,000); in 12-thread hunts the checked order ran
18.63 −1 tests/s against 18.58 for the plain order with its 1-in-100 spot checks (85.36 against 85.23 at 5,000
digits), with 32,544 checks and none failed. By the rule fixed beforehand the checked order is now what a new
`vfft` hunt uses.

Two predictions missed, both in the same direction: the spot checks cost a plain hunt about 3%, not 5-7% (under
the load of 12 threads a GMP test is about 2.9 `vfft` tests, not 6 as on one thread), and each probable prime
costs one more GMP test in the new order. So the new order is level with the old one in speed, not 1-5% ahead.
What it buys is cover: a twin can no longer be lost to a silent arithmetic fault on the −1 side.

**Next.** Phase 1 is finished (T30a done, T30 dropped for the own transform's lengths, T31 done). Then: one
independent review of the whole `v2` branch, the GPU sieve (Phase 2), and the 10,000-digit hunt (T35).

**Independent review of the branch (7 Dec 2026).** One fresh reviewer read the own transform, the hunt code and
the checked chains in full and re-ran the suites (8 and 4 lanes). No path was found by which a composite could be
reported prime, and none in the checked order by which a prime is lost without a check, with one exception that
is now closed: a residue wiped to zero stays zero, the Gerbicz identity then reads 0 = 0, and a prime came out
composite (shown by a test; it needs a fault of that exact shape). A true chain never holds zero, so a zero
product now counts as a failed check. Two more fixes: a `vfft` tag met on a CPU without AVX2 and FMA is refused
at once with the record untouched (it failed late with a misleading message before), and base-3 pseudoprimes now
have tests (703 = 11·2^6 − 1 and every odd K < 2^12 at m = 6, 12, 14, 16; a checked hunt counts one and goes on).
Left for later, all minor: a NaN could slip past the round-off maximum (hardware fault only; the reviewer
expects the checked order to catch the result, which is not tested), the plain order's count of −1 primes is not confirmed with GMP (twins always are), and small
batches or family hunts with `vfft` leave lanes idle.

**Decisions made while building V2 Phases 1 and 3 (7 Dec 2026), kept for the paper.** The two plans were built in
one session; where a plan was silent or wrong a decision was made and noted. Each line gives the decision and what
it costs if it is wrong.

Phase 1 (cheap gains, T30a and T31):
1. Twelve old clippy lints in files the task did not touch went into their own commit. Cost: none (style).
2. Finer rustfft lengths (T30) were not built, because the own transform replaced that path; T30 has no result
   block. Cost: a 1.15-1.2x gain stays unused wherever `fft` remains (family hunts, single tests, CPUs without
   AVX2).
3. The checked chain (T31) is built on `vfft`, not on the rustfft chain, and there is no checked Proth chain; the
   identity's squarings run in the lanes. Cost: `fft` hunts keep 1-in-100 spot checks only.
4. The LLR test of a Fermat probable prime runs with GMP (pre-registered amendment). Cost: under 1% of the time.
5. The order is a stored setting (`chain`); records from before the option continue in the plain order. Cost: none.
6. A number whose check fails is tested again whole with GMP; there is no roll-back to the last good block. Cost:
   one GMP test per failure.
7. `kt bench --side fermat` was added, and a checked hunt measures its test time on the checked test. Cost: none.
8. The injected silent faults hit only coefficients the transform puts out. Cost: faults inside the wrap-around
   recovery are not injected (the identity still covers them).
9. The adoption rule was applied in code (`Chain::for_new_tag`). Cost: `--chain plain` undoes it per tag.
10. A `vfft` hunt on a size or K the chain does not take (family mode, large K) stays plain, and `--chain checked`
    is refused there. Cost: none known.
11. Three T33 hunt tests now ask for the plain order. Cost: none.
12. `kt sieve --to auto` still times the plain test (2.2% apart from the checked one). Cost: a sieve depth chosen
    marginally early.

Phase 3 (own transform, T32 and T33):
13. K·2^e may take up to 4 digits and is limited to 61 bits. Cost: one more multiply-add per row.
14. The residue is kept with |x| < N. Cost: none (every step compared with GMP in tests).
15. The low chain's carry out is added with the quotient at the end of the step. Cost: none.
16. The length table runs to 49,152 with digits capped at 22 bits; guard tests were added beyond the plan.
17. Batch tests take any m and K and group by m themselves; a form the chain does not take runs the one-number path
    and is not counted as a fallback.
18. Numbers with a factor 3 or 5 (and perfect squares on the +1 side) take no lane. Cost: none.
19. The verdict test allows a largest round-off error below 0.2 (0.125 was seen over 4.4 million squarings at
    m = 9,924, against 0.094 in the table measurement; the fallback threshold is 0.25). Cost: more fallbacks in very
    long hunts, never a wrong verdict.
20. The +1 side of a −1 prime is tested with GMP at once. Cost: a few per cent of the +1 time.
21. Batches are rounded to whole groups per thread. Cost: a `--batch` given by hand comes out slightly larger.
22. The test time is measured per number of a full group. Cost: none known.
23. The stop test uses a test-only fault that raises the stop request at a fixed position. Cost: none.
24. A `vfft` hunt on a size the chain does not take still runs, at `fft` speed. Cost: `fft` speed under the name
    `vfft` (the record shows what ran).
25. The pre-registration was followed where the plan's brief differed. Cost: T33 has no run-to-run spread (T31's
    plain run later gave 18.58 against T33's 18.20 −1 tests/s at 10,000 digits).
26. `--reduce auto` picks `vfft` only for record hunts and `kt sieve`. Cost: family hunts miss the gain until they
    are measured.

Review:
27. The 0.1 margin rule of the length table stands for long hunts (an error over 0.25 is a counted fallback, and
    the checked order covers silent errors). Cost: more fallbacks, visible in the record.
28. The reviewer did not re-run the timings; they stand as measured (scripts and logs are in `logs/`). Cost: a
    README figure could be off.
29. The Python summary scripts and the logs were outside the review. Cost: a wrong table figure, not a wrong
    verdict.
30. Matching faults in both the chain and the identity are not caught. Cost: a lost −1 prime, needing two matching
    faults.
31. The internals of `kt-spike` were not reviewed. Cost: none for `kt`.

Minor points left open by the review: the NaN case above; in the plain `vfft` order the count of −1 primes is not
confirmed with GMP (twins always are); a small `--batch`, or `--reduce vfft` on a family hunt, leaves lanes or
threads idle; the test `extreme_digits` at m = 33,178 would pass even if every lane failed its guard; the doc of
`Settings::reduce` omits `vfft`, and `--spot-check` is ignored without a warning in the checked order.

**Merged into main (7 Dec 2026).** Branch `v2` (own transform, checked chains, the review fixes and the records
above) was merged into `main` by fast-forward, on the author's word. On the merged tree: clippy clean, 109 tests of
kt-core and 6 of kt-cli pass, and the `vsq`, `vfft`, `checked`, `gerbicz` and `pseudoprime` tests pass again with 4
lanes (`KT_SIMD=avx2`). The six Python test files pass too: `tests/test_verify.py` and `tests/test_resume.py` could
not run earlier in the day because CuPy was missing from the Python 3.11 install; it is installed now at the
version `requirements.txt` names (cupy-cuda12x 14.2.0). In `test_verify.py` the last part (the three commands of
`kt_verify.py` on a copy of a small run) was skipped, as it is whenever `T5_RESULTS` is not set.

**Next.** T34 (re-calibration at 3,000 and 5,000 digits with the new defaults), then the 10,000-digit hunt (T35)
and paper V2. Whether the GPU sieve (T23-T26) comes before T35 is to be settled from T34's measured rate: with tests
2.2 times cheaper, a deep sieve pays less than the roadmap assumed.

**T27b: the same-day comparison with PRST and PFGW (7 Dec 2026, evening).** T27 was repeated with kt as a hunt now
runs it (own transform, checked Fermat test on the −1 side), on lists of 24 candidates so that kt's groups of 8
are full. All verdicts agree again. Whole PC at 10,000 digits, −1 side: kt 18.89 tests/s, PFGW 20.94, PRST's
default 9.21. One thread: kt 0.207 s, PFGW 0.178 s, PRST's Fermat test 0.194 s. So kt went from 2.1 times behind
PFGW to 1.11 times behind on the whole PC, and from level with PRST's default −1 test to twice its rate. PFGW ran
11% faster tonight than in the morning's T27 (the PC was only roughly idle then), so the remark made after T33
that kt was "about level" with PFGW was too kind: it is at 0.90 of PFGW's rate at 10,000 digits and 0.87 at
5,000. At 20,000 digits kt is at 0.57 of PFGW's rate (prediction 0.62-0.75, missed): the transform length is not
tuned there. What the others do not do: test both sides as a pair, sieve for twins, and write certificates.

**T34: re-calibration (PASS).** The whole program with its new defaults found and proved three twins each at
1,000, 2,000, 3,000 and 5,000 digits (12 twins, 11 of them new; all certificates re-checked): 3.3 s, 35 s, 56 s
and 14.3 minutes per twin (T18 and T22 with the rustfft chain: 9.9 s, 35 s, 2.1 min and 23.7 min, each with its
own luck). 269,470 Gerbicz checks, none failed, no fallback; all 1,486 probable primes were LLR primes. Pooled
counts match the model (−1 primes z = +0.02, twins z = +0.63). Throughput at 3,000 digits is 227 −1 tests/s
(T18: 129). My time predictions were 10-20% too fast at three of the four sizes, for a different reason at each
(TESTS.md); the 5,000-digit hunt ran 81.4 tests/s where T31 measured 85.4 at a shallow sieve.

**Order of the work, decided by the rule fixed before T34.** At 10,000 digits the model gives 3.3 h per twin with
the CPU sieve and 2.5-2.7 h with a sieve at the speed estimated for the graphics card (1.24-1.35 times better,
below the 1.5 the rule asks for). Tests are now so much cheaper that a deeper sieve buys less than the roadmap
assumed. So the 10,000-digit hunt (T35) runs first, with the CPU sieve; the GPU sieve follows. A side result: the
CPU sieve's cap of 2^40 costs about 4% at this size (the best depth would be 2^42).

## 8 Dec 2026: the night of T35, and the choices made while the author was away

The author approved the design of the front end (`docs/superpowers/specs/2026-12-08-kt-gui-design.md`), decided
that the page picks a random seed for each new hunt, that `kt hunt` gets an extra option to move on to the next K
range, and that the single primes of a hunt are saved to a file. Then: "Make the best choices needed while I'm
gone ... Tell me any choices you make while I'm gone and also tell me again when I return ... Anything that needs
checking use an Opus agent."

**Scope, stated by the author the same night:** "I don't think it's possible to reach 50,000-digit twins on our
PC. We shouldn't aim for a record. It's about getting the software to the best it can be, the best k research and
the final paper. We already finished the best k part." So no hunt beyond the 10,000 digits of T35 is planned on
this PC. T39 stays, as a measurement and not a hunt: it times a handful of tests at larger sizes and proves known
twins again, so that people with stronger machines know what `kt` does there, and it decides the next speed work,
which also pays at 20,000 digits.

**A larger transform table, decided by the author the same night:** "make a larger transform table so other
users can try breaking the record (some users will have access to better systems than just my PC)". So idea S2
is built, after T39 and the choice-of-length fix: rows up to length 262,144 if the round-off measurements allow,
which would cover well past the 388,342 digits of the largest known twin. Plan:
`docs/superpowers/plans/2026-12-08-transform-length-and-table.md`. This PC still does not hunt there.

**An easier way to get the program, and `main`.** The author found the build steps of the README too complex for
users. Proposed and accepted ("Ok", 8 Dec 2026, to both questions as I read it; said back to the author): (1)
`v2` is merged into `main` once T35 is written up; (2) an automatic build on GitHub
(`.github/workflows/build.yml`) builds `kt` for Windows and Linux and runs the Rust tests on both whenever the
generator changes; on a version tag it attaches the two programs to a draft release, which is public only when
published by hand. No tag is pushed and no release is made before V2 is complete and the author says so. The
workflow was written from memory of the MSYS2 setup action's options (its documentation was not reachable
through the documentation tool); the first run on GitHub is the check. This is also the first time the program
is built and tested on Linux (idea S6).

**The automatic build works, and kt runs on Linux (8 Dec 2026, 05:24 UTC).** Third run on GitHub: `kt` builds
on Windows and on Linux, and all tests of kt-core and kt-cli pass on both with the plain `cargo test` (109 and
6). What the first two runs found: (1) the Windows machine needs the GNU toolchain installed by name before
`cargo` runs; (2) GitHub shows a run's logs only to a signed-in user, so the workflow now repeats the telling
lines of a failure as a note on the run (`.github/report.sh`); (3) a real fault: the test
`vsq_layout_error_margin` stopped on an arithmetic overflow in its seed helper under the plain test profile,
on both systems. The suite had only ever been run in release mode on the author's PC, where the product wraps
silently, so the README's own test command would have failed for a reader. Fixed with a wrapping
multiplication that keeps the value release builds used (test code only; the program is unchanged; not
compiled locally because T35 was running, the GitHub run is the check). The plain test run takes 27 minutes on
Linux and 55 on Windows there. Idea S6 (Linux) is done as far as building and the test suite go; no timing has
been made on Linux. The built files are kept by GitHub as run artifacts; no release and no tag exist.

**Choices made without the author (to be told again on return).** Standing limits kept: nothing merged into
`main`, nothing released, no run over a day, nothing outward-facing except pushes to branch `v2`.

1. While T35 runs nothing is compiled and no test is timed; only records, scripts and designs are written.
2. The next two measurements are pre-registered (TESTS.md): **T39**, a size ladder of kt against PFGW from
   20,000 to 388,342 digits, with four of the largest known twins proved again by kt; **T40**, 8 lanes against 4
   for the own transform. T39 runs first after T35, because it decides what is built next.
3. T40 was cut from the idea's four configurations to lanes only (12 threads): T27b already showed 12 copies
   ahead of 6 at all three sizes.
4. The four known twins used in T39 were taken from the Prime Pages' list of the twenty largest known twins,
   read on 8 Dec 2026 by a fetch agent; the note in the ideas file that had the record "from memory" is
   corrected to "checked".
5. A wrong figure of mine is corrected: the own transform's table ends near 281,000 digits, not 296,000.
6. The design for the next-range option and the primes file is written
   (`docs/superpowers/specs/2026-12-08-next-range-and-primes-file-design.md`): my calls throughout, listed in it.

7. Two Opus agents checked the night's work without running anything. The check of the design against
   `search.rs` found eight gaps (a window of K could have crossed the top of the K span; when a part counts as
   finished; how the primes file stays in step with the record after a kill; and five smaller ones): all
   accepted and written into the design. The check of the T39 and T40 scripts found the scripts sound and
   three things to change: the proof of the 388,342-digit twin would take several hours of plain GMP work (taken
   out of T39, also because of the author's scope statement; its −1 side is still timed), the fallback the
   pre-registration promised was missing from the script (added), and one table header was wrong (corrected).

**Found on the way (from the code, not measured yet).** Above 10,000 digits the round sizes waste a quarter to a
third of their transform length: 20,000 digits use length 4,096 where 3,072 misses by 55 wrapped coefficients;
50,000 and 100,000 digits use 12,288 and 24,576 where 8,192 and 16,384 just miss. This may explain most of the
drop from 0.90 of PFGW's rate at 10,000 digits to 0.57 at 20,000. T39 tests it (the ratio should be better at
144,654 digits, which fills its length, than at 100,448 and 200,700); the fix would be a few lines
(`research/stage2_novel_ideas.md`, "A1 made concrete").

## 8 Dec 2026: T35, three proven 10,000-digit twins

`kt hunt record --digits 10000 --exact-digits --twins 3 --seed 10` ran from 23:37 UTC on 7 Dec to 07:57 UTC on
8 Dec (8.33 h, 12 threads, 65 W limit) and stopped by itself at the third twin:

- 800339819235·2^33178 ± 1 (test 10,543)
- 801070835235·2^33178 ± 1 (test 325,704)
- 800137685877·2^33178 ± 1 (test 531,061)

Each has exactly 10,000 digits on both sides, each is proven (LLR and Proth), and each certificate re-checks
OK with the independent Python checker. Every prediction written down before the run was met (TESTS.md T35):
depth 2^40, sieve 12.4 min, 18.16 −1 tests/s, 217,396 tests expected per twin (3.32 h at that rate); the run
needed 0.81 of the expected tests. 531,062 Gerbicz checks, none failed; no fallback; −1 primes 1,159 against
1,139 expected (z = +0.59). With this the V2 goal "10,000-digit twins" is reached. These are far below the
records (the smallest twin on the Prime Pages' list has 71,298 digits) and are not meant as one; the author's
aim is the software, the finished best-k research and the paper.

What the run showed besides: the largest round-off error over 1.8·10^10 squarings was 0.106, above the 0.1 line
of the table's row rule (measured over 1,000 squarings) though far under the 0.25 fallback line. The rule for
new rows of the larger table will be written with a margin for long runs.

**Merged into `main` (8 Dec 2026, about 08:00 UTC)**, a fast-forward to the T35 write-up, with the author's
yes for this one merge. Against the last state of `main` the program differs by one line of test code (the
wrapping multiplication in a test's seed helper); the rest is records, designs, plans, scripts and the
automatic build. Checks behind the merge: all Rust tests of kt-core (109) and kt-cli (6) passed on GitHub's
Windows and Linux machines on exactly this `generator/` tree (the third run of the automatic build); they were
not run again on the author's PC. The certificate checker's own test (`tests/test_recheck.py`) passes here;
the other Python tests and the code they test are unchanged since the last merge. Later merges are asked
about or reported one by one. No release and no tag.

## 8 Dec 2026: the project split in two

The author split the project into two repositories on 8 Dec 2026.

- **This repository** is now the software only: the program `kt`, its tests, its records and its paper. It was
  renamed on GitHub to `kt-twin-prime-search`; the history is kept.
- **The best-k research** (which multipliers k give the most twins kn² ± 1; the Python and graphics-card search,
  tests T1 to T7, its results, figures and paper) moved to its own repository,
  <https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2>, which starts with a fresh history. It was audited
  there by a separate reviewer before it was published.

What left this repository (47 files, one commit): the best-k search and checking scripts in `software/`, the
control page (`panel/`), their tests and fixtures, their results and logs, their figures, and the first release's
paper exports (`paper/paper_v1.docx`, `paper/paper_v1.pdf`; the repository holds only the newest paper). The
earlier commits still contain all of it.

What stayed, and why: `results/kt_record.json` (the table of best k, which `kt hunt family --k table:D` reads),
`software/_paths.py` (used by the calibration script), `tests/test_recheck.py`, and the design documents in
`docs/superpowers/` (kept whole, with a note on which of them concern the moved research). `TESTS.md` keeps the
test numbers: T1 to T7 are now a pointer to the other repository, and this repository's tests begin at T8.
`requirements.txt` lists only what the remaining Python scripts need. Before the files were removed, every
remaining script and the automatic build were checked for references to them; none was found.

## 8 Dec 2026: T39's ladder: above 20,000 digits kt is not competitive, and on all threads it gets slower

T39 measured kt against PFGW on the −1 side at 20,000, 50,000, 100,448, 144,654, 200,700 and 388,342 digits
(08:01 to 12:18 UTC; the full result is in `TESTS.md`). The proofs of three known twins, the last part of the
test, started at 12:18 UTC and are not in this entry.

- **The whole PC collapses above 20,000 digits.** kt against PFGW with 12 copies each: 0.57 at 20,000 digits
  (predicted 0.52-0.62, met), 0.10 at 50,000 (predicted 0.38-0.52, missed), 0.09 at 100,448 (predicted
  0.35-0.50, missed). Twelve copies of kt make 3.54 times one copy at 20,000 digits, 0.89 times at 50,000 and
  0.61 times at 100,448; PFGW's twelve make 3.9, 3.5 and 2.8 times. Nothing measured before had shown this: the
  largest whole-PC run until today was at 20,000 digits.
- **The plan was changed during the run,** with the author's yes and written into `TESTS.md` before the changed
  part ran: from 144,654 digits on kt was timed with one copy only. The whole-PC ratios at 144,654 and 200,700
  digits are therefore not measured.
- **One thread:** kt's speed against PFGW is 0.64, 0.40, 0.40, 0.65, 0.50 at the five sizes that have the own
  transform, and 0.30 at 388,342 digits with the older chain (predicted 0.15-0.40, met). The sharp prediction
  (144,654 digits, which fills its transform length, does better than 100,448 and 200,700) holds on these
  figures, which is a weaker reading than the planned one. PFGW's own times were met at all five sizes.
- **Correctness:** every verdict of kt and PFGW agrees; the −1 sides of the four known twins came out prime; no
  fallback and no failed Gerbicz check.
- **Not clean:** a disk search of about two minutes and some light commands ran during the whole-PC step at
  100,448 digits. The first script was stopped after that step and left one stray line at the end of
  `logs/t39.log`; the rest ran as `logs/t39b.sh`.
- **What follows:** T43 (where the fall starts, and whether fewer numbers per thread avoid it) and T40 (8
  lanes against 4) run next, as registered. The order of the building work after them is the whole-PC fix
  first, the choice of length second, the longer table third.

## 8 Dec 2026: the paper, the summary and the front page rewritten for the software alone

After the split the paper (`paper/paper.md`), its summary (`paper/summary.md`) and `README.md` were written
again from the records, not edited from the first release's texts. The paper now covers the program only: the
method, the checks, each speed step with its test, the comparison with PFGW and PRST, the predictions that
failed, the 10,000-digit twins, a section on what the work does not cover, and what comes next. It carries
T39's ladder (Section 5.5) and says plainly that T43, T40 and the three proofs had not finished when it was
written. A script checked the assembled files for links and figures that do not exist, sections referred to
but missing, and references not cited (none left). A separate reviewer (an AI model in its own session) then
audited the three files against the records; its findings and what was done about each are in the next entry.

## 8 Dec 2026: audit of the rewritten paper, summary and front page, and what was changed

A separate reviewer (an AI model in its own session, read-only) checked `paper/paper.md`, `paper/summary.md` and
`README.md` against `TESTS.md`, `LOG.md`, the tracker, the records, the logs of T39 and the code. Its verdict:
the T39 figures, the abstract's numbers, Sections 4.7 to 4.9, 5.2, 5.4 and 6, the options and defaults in the
README and the build steps agree with the records; 19 points were wrong, overstated or missing. Each was checked
against the records before it was changed. All were right.

- **Wrong:** the paper and the README said that nearly all (most) large known twins have the form K·2^m ± 1.
  The list read on 8 Dec 2026 has 8 of 20 in this form, the three largest among them
  (`research/prior_work.md`). Corrected in both.
- **A model figure given as measured:** the T13 row of the table of failed predictions gave 76 s and 6.3 min as
  measured times per twin. They are expected times worked out from measured parts. Labelled so.
- **Overstated cover of the check:** the abstract, the README and the summary read as if the Gerbicz check
  covered every test. It covers the −1 test in hunts with the own transform; the older arithmetic and family
  hunts repeat 1 test in 100. Narrowed in all three.
- **PRST:** "about twice PRST" now says each time that PRST's default test is a proof where kt and PFGW run a
  probable-prime test (T27b: PRST's Fermat test alone is 1.06 times faster than kt's on one thread).
- **Summary:** "no test of correctness has failed" was wrong as written (a test failed and exposed a fault; the
  review found one). It now says that no forecast about correctness failed and that faults were found and
  fixed. "That holds up to about 20,000 digits" now gives the 57% at 20,000 digits.
- **Review:** the paper said the reviewer read the whole branch. The log says the own transform, the hunt code
  and the checked chains. Narrowed, and the two points the review left open are now in the paper's limits.
- **References:** Percival's paper was read (`research/stage2_speedups.md`), not "not read"; the notes on the
  Bateman–Horn survey are in this repository, not in the companion one. Both corrected.
- **Removed:** a sentence listing decisions still open for the author; it belongs in the tracker, not in the
  paper.
- **Table of failed predictions:** six recorded misses were missing (T13 depths, T16 at 1,000 digits, T20's
  plain code, T29's transform share at two sizes, T32's ratio, T34's depth at 1,000 digits). Added.
- **Smaller ones:** the number and length of the Gerbicz blocks was worded the wrong way round; 5.7× should be
  5.8×; PFGW tested fewer pairs than kt on the ladder, now said; "both predictions were missed" is now "two
  missed, two not measured"; not every run has a script in `logs/`; the workspace has a third crate; the
  README's "how long" gave the expected 3.3 h as measured (2.8 h fell out) and too narrow a scatter; one
  "we"; "a fault the plan had not allowed for" is now "a loss far larger than the plan had allowed for",
  since a smaller cache loss was on the ideas list. One line of `research/prior_work.md` still called the
  best-k search "Stage 1 of this project"; corrected.
- **Not changed:** the address of the companion repository contains the GitHub account name. It is the public
  address of both repositories.
- **Not checked by the reviewer:** the content of the figures, the details of Sections 4.2 to 4.4 beyond the
  headline numbers, the T14 times per twin, the per-size expectations of T34's table, references [8] and [9],
  and whether the automatic build passes for this state.

**Merged into `main` (8 Dec 2026, about 12:35 UTC)**, a fast-forward from the T35 write-up to the audited
rewrite, with the author's yes for this merge. The front page of the repository now shows the new texts. Between
the two states nothing differs in `generator/`, in `software/recheck_cert.py`, in its test or in the build file,
so the program is the one already built and tested on GitHub's Windows and Linux machines, and the automatic
build does not start for this change. On the author's PC one of the three functions of `tests/test_recheck.py`
was run and passed; the other two need pytest, which was not at hand, and were not run. A study of the yardstick
programs' arithmetic from their public source and documentation was started the same hour (reading only), to
answer the author's question why they are faster. No release and no tag.

### 8 Dec 2026, later: research round, the route, and the card trial's code (T45, before its measurement)

- **The author's decisions of the day:** the graphics card is to be tried for the tests themselves, with a go
  or stop rule written first (T45); the table of lengths is to reach 500,000 digits and beyond (T44); a second
  mode for twins b^(2^n) − b^(2^(n−1)) ± 1 will be added; every kind of search must run on a processor alone as
  well as on a card; an installable version and other kinds of primes are for later only. The order of the
  work was left to be decided from the measurements.
- **Four reading rounds by separate readers** (Sections 8 to 12 of `research/stage2_speedups.md`): gwnum's
  source; the mathematics (no large gain found); how the record twins of 2024 were found; tests on a card; the
  second form. Statements were spot-checked against the sources each time. The last round found that the
  finders' program for the second form is public (`ctwin`, MIT): it tests the +1 member of a batch on a card
  and sieves both members.
- **T45's code was written in the hours while T39's proofs ran** (`generator/kt-gpu-spike`, its own workspace;
  OpenCL kernels, a host program in Rust). Where it departs from the registered text is written into T45
  before anything ran: the top of the reduction is a second short Montgomery step and not a division by K;
  digits are left a little above 2^d; the reading of "largest digits".
- **Its correctness check passes** at the three sizes: 1,000 squarings of four numbers and one product agree
  with GMP bit for bit, at the starting batch sizes. Layouts were tuned on development runs with the processor
  busy; those figures do not count and are marked so in T45. The registered measurement starts by itself 30
  seconds after T43's script ends (`logs/t45.sh`).
- **Not done yet:** T39's last proof and the re-checks, T40, T43, T45's measurement, T44.

### 8 Dec 2026, evening: T39's proofs, T40, T43 and the card trial (T45) measured

- **T39 is complete and passed.** kt proved the known twins of 100,448, 144,654 and 200,700 digits again with
  its own transform, and a separate program confirmed the three certificates
  (`results/stage2/t39/certs/`). The times are not speed figures (three at once on a busy PC).
- **T40 (8 against 4 numbers per thread, whole PC).** 8 lanes win by 3 to 9% at 5,000 and 10,000 digits;
  4 lanes win by 9 to 10% at 20,000 digits. My prediction (8 lanes by 15 to 45% everywhere) missed. By the
  rule fixed beforehand the default should change at 20,000 digits; it is not switched yet, because T43 shows
  the cause and one rule should cover both.
- **T43 (the whole-PC fall at 50,000 digits).** With 12 threads the default (8 lanes) makes 0.083 tests/s,
  4 lanes make 0.283 and the older chain 0.260. So `KT_SIMD=avx2` gives 3.4 times more at 50,000 digits
  today, and `--reduce fft` 3.1 times more at 100,448 digits. The likeliest cause (read after the result) is the shared cache: the working
  data of 12 threads with 8 numbers each no longer fits it. Two predictions met (the sharp one among them),
  one missed in the good direction, one half missed (the fall comes at 12 copies, not at 2 to 4).
- **T45 (the card): go.** All 15 correctness checks passed. Best batches: 77.4 tests/s at 10,000 digits,
  3.54 at 50,000 and 0.866 at 100,448, against yardsticks of 18.9, 0.818 and 0.145: 4.1, 4.3 and 6.0
  times, where twice at the two larger sizes was the mark. Per joule the card alone does 1.3 to 2.0 times
  the processor's work. One open point (a slower 12-second figure at some settings) was followed up the same
  evening with a diagnostic: it did not come back in any later run, and an exact repeat of the setting
  agreed with the registered rounds; its source during the registered half hour was not identified.
- **A slip:** T40's log was pushed with the project's folder path on the author's drive in 12 lines (drive
  letter and folder name, no user name); it was replaced in the next commit and remains in the history of
  `v2`. The check before each commit now stops the commit when it finds anything.
- **What follows from the four results.** (1) The card path is built into `kt` (the rule said so before the
  run). (2) A rule that picks lanes, threads and chain from the size and the cache, with its own test: it
  is cheap and helps every user without a card. (3) T46 first, because it says how the second form should
  share the card kernels.
- **T46 (the yardstick for the second form), run the same evening: passed, sharp prediction met.** ctwin's
  Cyclo, built unchanged from its public source (commit 6960510) and kept outside the repository, makes 3.0
  tests/s of the +1 member at n = 13 (72,400 digits) and 0.94 at n = 14 on this card; the trial program
  makes 1.21 and 0.204 tests/s for K·2^m − 1 of the same bits. Per word and prime the two programs cost
  the same (55 and 53 picoseconds); the second form needs 2.7 times fewer of them. Cyclo and PFGW agree on
  the four values compared, and PFGW calls both members of the known twin probable primes. Three points
  were not as registered (the batch is fixed at 64, one wall time was missed, the trial's layout at length
  65,536 was not tuned); they are listed in the result.
- **The trial program** got two sizes for T46 and a diagnostic mode (`probe`) for T45's open point; both
  are in the crate and neither changes the kernels.
- **Paper, summary and front page brought up to the evening's results** (abstract, Sections 1, 5.5, 5.8, a new
  5.9, 7.1, 7.2, 8, reference 11) and **audited by a separate reader against the records before going out.**
  Its findings, all worked in: the texts called the cache "the cause, measured" where the record has it as a
  reading after the result, and one that the sentence written beforehand had declared wrong; a card power of
  197 W at 100,448 digits where the registered run read 200 W; "every result compared with GMP" where the
  results of the checks were; the finders' program described more exactly than the sources allow; and four
  smaller wordings. No wrong figure was found in the tables. The next test (T47, the rule for lanes and
  threads) was registered the same evening.

### 9 Dec 2026, night: T47 measured: the rule picks well, misses its own bar, and stays a switch; T48 registered

- **T47 (the rule that picks lanes and test threads from a load trial): pass mark met, sharp prediction
  missed, so the rule does not become the default yet.** 31 hunts in 5 hours 33 minutes (3.5 registered).
  - The rule took 8 lanes on 12 threads at 5,000 and 10,000 digits, 4 lanes on 12 at 20,000 and 4 lanes on 6
    at 50,000 and 100,448; at each size that is the best of the forced settings measured.
  - Against today's default (8 lanes on 12 threads): 0.97 at 5,000 and 10,000 digits, 1.08 at 20,000, 3.9 at
    50,000 and 4.0 at 100,448 (0.0126 to 0.050 tests/s).
  - The sharp prediction (within 3% of the best forced setting, never more than 1% below the default) missed
    at three sizes. At 5,000 and 10,000 digits the trial's four seconds are 2.2% of a three-minute run: I
    had registered a bar my own run length could not meet. At 100,448 digits the rule's run was 13.5% slower
    than the forced run of the same setting, and **I do not know why.**
- **The best setting found on this processor at 100,448 digits is 4 lanes on 6 threads: 0.058 tests/s**, 4.6
  times the default and 1.8 times the older chain on all threads. The card trial's figure at that size is
  0.87.
- **T48 registered:** forced and rule three times each at 100,448 digits, in the order forced, rule, rule,
  forced, forced, rule, with the decision rule fixed beforehand. It says whether the slow run was the rule
  or the run.
- **Seen in the records, for later:** a new hunt at 100,448 digits measures one test on one thread for ten
  minutes before it starts (idea R1b: use the load trial's rate); fewer threads win wherever the data
  outgrows the cache (idea R3).
- No public text (front page, summary, paper) names the rule yet; they are brought up after T48 decides its
  default.

### 9 Dec 2026, morning: T48 measured: the rule becomes the default; the card work starts with short trials

- T48 (six hunts of 48 tests at 100,448 digits, 02:26 to 04:59 UTC, all clean): forced 4 numbers per thread
  on 6 threads gave 0.0431, 0.0512 and 0.0553 tests/s; the rule gave 0.0554, 0.0553 and 0.0586 and took that
  same setting each time. Predictions 1 and 3 missed (the forced runs are 28% apart, not within 5%; the rule
  came out 13% above the forced mean, not within 3% of it), prediction 2 met.
- By the decision registered before the run, forced runs more than 10% apart mean the setting is unsteady and
  the rule is not at fault. `kt hunt` now runs the load trial by default (`--load-trial off` turns it off;
  `--threads` or `KT_SIMD` still switch it off). Test first: `load_trial_is_on_by_default` failed on "off",
  then passed.
- The PC was in light use a couple of times during the runs, at times not recorded, so the spread is an upper
  bound. Not rerun; the decision does not hang on it.
- New idea R4 (steadier rate: why runs differ, thread pinning). R1b gets a caution: the trial's one-second
  reading is too rough to stand in for the measured test time as it is.
- Way of working for the card path, set by the author today: several ways tried with short tests (seconds to
  minutes), longer tests only for the best few and kept manageable; research agents sent out for techniques
  from other programs and other fields; every trial registered and written up as before; any twin found
  during testing is kept and reported.

### 9 Dec 2026, midday: T49's short trials: the card is bound by memory traffic; two changes kept, 1.5 times faster

- **Cheaper butterflies (Shoup products, lazy values): dropped.** No gain at 10,000 digits, 10% slower at
  50,000 and 100,448. So the card was not bound by its arithmetic.
- **Measured why:** one pass with its butterflies taken out, loads and stores only, takes 83 to 91% of the
  pass's time. The card is bound by moving the numbers.
- **Local-memory transform: kept.** The inner 2^10 to 2^12 words of one number's transform are loaded into
  one work-group's local memory (48 KB on this card), all inner stages, the square and the inverse stages are
  done there, and the block is stored once. 30% faster at 10,000 digits, 16% and 14.5% at the larger sizes.
- **Three primes at half the length: kept.** Signed digits of 33 or 41 bits in place of 17 or 21, a third
  31-bit prime, the rebuild in 128 bits. A further 18, 23 and 25% faster. Exact with overwhelming probability
  (the limit is about 100 standard deviations from a coefficient's typical size), with the Gerbicz check as
  the net, as with the processor's floating-point transforms.
- **Together:** 0.392 to 0.225, 1.710 to 1.117 and 3.483 to 2.262 µs per squaring per number at 10,000,
  50,000 and 100,448 digits, which stands for 134, 5.4 and 1.33 tests per second (this morning 77, 3.5 and
  0.86). Every timed run agreed with GMP bit for bit; I repeated each best setting myself.
- These are times of the squaring, 2,000 at a time. No whole test has run on the card yet. Next: one longer
  test of whole checked chains on real candidates for the two kept variants, registered on its own.

### 9 Dec 2026, afternoon: T50: whole checked tests on the card agree with the processor's in every verdict

- **What ran:** both kept variants of T49 as whole Fermat tests with the Gerbicz check on the card, on the
  same sieved candidates: 1,365 at 10,000 digits, 341 at 50,000, 85 at 100,448, and 425 more at 100,448
  for three primes.
- **Right:** every verdict agrees with the processor's `fermat_batch`; all 24 kept residues equal GMP's; no
  check failed in 4,776 tests. Faults put in on purpose were caught every time.
- **Speed, whole tests per second:** three primes 106.5 / 4.55 / 1.18; two primes 101.8 / 4.00 / 0.97.
  That is about 5.6, 13.8 and 20 times the processor's best (18.99 here, 0.33 and 0.058 from T48).
- **Predictions:** 1, 2 and 4 met. 3 missed in two parts: three primes just under 1.2 tests/s at 100,448
  digits (1.18 to 1.19), and only 1.14 times two primes at 50,000 digits where 1.2 was predicted.
- **Decision by the rule fixed before the run:** the card path in `kt` is built on two primes. Three primes
  stay a candidate for a later addition measured on its own.
- **Found:** two probable primes on the -1 side at 50,000 digits (K = 1099511680293 and 1099511815767,
  m = 166096); both +1 sides composite, no twin.
- **Not as planned:** the processor's part took 3 hours instead of 45 minutes, since the trial program ran
  8 lanes on 12 threads and not the best setting; verdicts are not touched by that.

### 9 Dec 2026, afternoon: T51: two steps joined to the transform's passes, 11 to 15% faster squaring

- **Tried:** letting neighbouring steps of a squaring share one trip through the card's memory, on the
  two-prime variant chosen for the build.
- **Kept:** the rebuild with carries joined to the last inverse pass, and the fold joined to the next
  squaring's first forward pass, both together: 0.2335 / 1.2824 / 2.6467 microseconds per squaring per
  number at 10,000 / 50,000 / 100,448 digits, 14.6%, 11.2% and 11.6% less than the baseline of the session.
  Each alone fails the rule.
- **Learnt:** the squaring of the values was already inside the local kernel since T49; taking it out costs
  24 to 43%. The fold cannot join the last inverse pass (its two inputs lie in different columns).
- All three predictions met; every run agreed with GMP; I repeated the best setting at two sizes. Whole
  tests with the joins have not run yet.
- The build plan of the card path, part 1, is written
  (`docs/superpowers/plans/2026-12-09-card-path-part1.md`); the build starts with the interface in `kt-core`.

### 9 Dec 2026, evening: the card path, part 1, is built: `kt` can test a batch on a graphics card

- **Built, tests first, seven tasks** (`docs/superpowers/plans/2026-12-09-card-path-part1.md`): the interface
  "a device that runs checked Fermat tests" in `kt-core` with the processor behind it; the crate `kt-gpu` with
  the arithmetic's table (5,000 to about 103,500 digits), its plain-Rust model against GMP, OpenCL found at
  run time, the two-prime kernels with T51's joins against the model word for word, the whole checked test
  of a batch (`CardDevice`), and the commands `kt devices`, `kt selftest --device gpu`, `kt bench --device gpu`.
- **Checked:** 156 tests pass here with the card and with the driver hidden; the build machines, which have no
  OpenCL at all, built and passed on Linux and Windows. 512 verdicts at 5,000 digits and 128 at 50,000 equal
  the processor's; the two known primes pass and their neighbours fail; a changed word is caught and the
  number tested again with the right verdict; an OpenCL error is an error for the batch, never a verdict.
- **Found by the fault test:** a lane given the wrong K is NOT caught by the Gerbicz check alone (both sides
  come back equal as whole numbers). A guard was added: for every lane GMP does the last product of the
  check again modulo the true N. With it the wrong K is caught and the number tested again on the processor.
- **Speed seen while building (not a registered test):** one batch through `CardDevice::fermat` made 110.0,
  4.28 and 1.03 whole tests per second at 10,000, 50,000 and 100,448 digits (the trial program in T50: 101.8,
  4.00 and 0.97, without T51's joins). The registered timing is still owed.
- **Changed for the processor too:** an error of the device now fails the hunt's batch as a whole (before:
  from the group of the vector width it happened in); no result or record field of a working hunt changes.
- **Not built yet (part 2):** the hunt itself on the card (`--device`), the batch trial, the record's new
  fields, stop on one device and resume on the other, sizes above about 103,500 digits.

### 9 Dec 2026, late: the card path, part 2: `kt hunt record --device gpu` hunts on the graphics card

- **Built, tests first** (`docs/superpowers/plans/2026-12-09-card-path-part2.md`): the card's test in three
  stages (prepare on the processor, run on the card, judge on the processor), overlapped in the hunt so the
  card is not left idle; a short batch trial on the card whose rate is also the test's cost in the sieve's
  depth rule; the device in the record and in every session; `--device cpu|gpu|auto` (default `cpu`).
- **Checked:** 186 tests pass with the card and with the driver hidden. The same seed on the card and on the
  processor gives the same record with every candidate's verdict equal (2,048 tests at 5,000 digits, 4,096
  at 10,000). A hunt stopped on the card resumes on the processor and the other way round, to the record of
  the uninterrupted hunt.
- **After a review of part 1 by a separate reader** (nothing found that could give a wrong verdict): one
  read-back at the end of a batch, kernels built once per arithmetic, counts of retested numbers kept.
- **Stopping:** an interrupt or the time limit keeps the batch already on the card; a reached target applies
  nothing beyond what the processor's hunt would have tested. Three failed checks in a row or ten in a
  session stop the hunt with "not reliable".
- **Speed seen while building (not a registered test):** in the 4,096-test hunt at 10,000 digits the card
  made 119.2 tests per second, the processor 18.2. T52 measures it properly.
- **Not built yet (part 3):** the card's table above about 103,500 digits, the save in the middle of a batch,
  `auto` as the default. No option to pick a card other than the first.

### 9 Dec 2026, evening: T52: the card hunts, and finds and proves a twin of 9,999 digits in 47 minutes

- **Twin:** 903674398635·2^33176 ± 1 (9,999 digits each), found by `kt hunt record --digits 10000 --device gpu
  --twins 1 --seed 52` at test 332,177, proved on the processor (LLR, Proth), certificate kept. Proved again
  by `kt test` with GMP and by the yardstick program PFGW.
- **Hunt speed on the card (test phase):** 122.5 tests/s at 9,999 digits, 4.57 at 50,000, 1.10 at 100,448.
  All four predictions met; no failed check in 334,353 checked tests.
- **Against the processor (its best measured settings, not run again here):** 18.2 tests/s in the build's
  10,000-digit hunt, 0.33 at 50,000 and 0.058 at 100,448 digits (T50): the card's hunt is about 7, 14 and 19
  times those.
- **Decided by the rule:** the card path stands; part 3 (the card's table to 500,000 digits, the save in the
  middle of a batch, `auto` as the default) is next.

### 9 Dec 2026, night: T53: the card squares at 200,700, 388,342 and 500,000 digits; rows chosen

- **Built for it (part 3, Tasks 1 and 2):** the card's arithmetic can be set from the command line of
  `kt bench --device gpu` (stages, work group, batch, the joined kernels' settings); the local memory a row
  needs is checked kernel by kernel; the product kernel holds one block in local memory, so 13 local stages
  fit a card with 48 KB; the transform takes two outer passes.
- **Result:** 5.69, 13.77 and 28.28 microseconds per squaring per number at lengths 2^16, 2^17 and 2^18
  (rows `[4]+12`, `[4]+13`, `[4,2]+12`; batches 32, 16, 8), every run equal to GMP. From the squarings
  alone that is 0.264, 0.056 and 0.021 tests per second.
- **What cost:** an outer pass of radix 32 or 64 (24.6 and 59.4 before). 2^17 stays 5% above twice-per-
  doubling; nothing tried beat it.
- **Next:** the rows into the table (Task 3), then whole tests and a short hunt at these sizes (T54).

### 10 Dec 2026: T54: hunts on the card at 200,700, 388,342 and 500,000 digits

- **First run:** the 200,700-digit hunt ran clean; the two larger were refused before their sieve, because
  the hunt asked that the processor's vector chain takes the size also when the card does the tests. Task
  3's tests had started no whole new hunt above the processor's table.
- **Fix (4b36025):** a hunt whose tests run on a device with its report may use the checked order without
  the processor's vector chain (so also on a PC without AVX2); the processor's fallback there answers by
  GMP; resuming such a tag on the processor alone is refused before anything is written. The whole suite
  found one fault in the first version of the fix (the refusal on resume also caught a record whose
  stored reduction had been changed though the vector chain takes the size); narrowed, 202 tests pass.
- **Result:** 0.260, 0.0555 and 0.0212 tests per second (256, 80 and 48 tests), 0 failed of 384 Gerbicz
  checks, nothing sent back to the processor, no probable prime. PFGW agrees on the six candidates
  compared (all composite) at 170, 503 and 870 seconds per test with six copies at once; the card's hunts
  are 7.4, 4.7 and 3.1 times six such copies, a comparison with stated limits (TESTS.md T54).
- **Seen:** the card's lead shrinks with size. A stop at 500,000 digits waits for the begun batch, about
  6.5 minutes.
- **Next:** the save in the middle of a batch (Task 4), then `auto` as the default (Task 5).

### 10 Dec 2026: the way of working changed; mid-batch save, card as default, three primes (T55)

- **Way of working (the author's request):** several changes are built between whole-suite runs and
  between measurements, in parallel where they touch different code; one change alone only to narrow a
  fault down. The test build is now optimised with the debug checks on: the suite takes 6.5 minutes built
  (it took 90).
- **Built as one group:** the save in the middle of a batch from 200,000 digits (a stop takes under a
  second where it took minutes; the card now also makes a Gerbicz check at each save point, where before
  it made one per batch); `--device auto` as the default of `kt hunt`; `--card N`; three primes on the
  card as a setting. 230 tests pass.
- **T55:** three primes with 30-bit digits halve the length only in the upper part of each two-prime
  length band (about half of all sizes), and there take 63 to 75% of the two-prime time; elsewhere they
  are half as slow again. They reach about 1.18 million digits. The table gets rows for those bands.
- **Decided by the author (10 Dec):** the cyclotomic twins design is approved; kinds of prime are added
  in families that share arithmetic (K·2^m: single primes, Sophie Germain and Cunningham pairs, provable
  triples; b^(2^n): cyclotomic twins, generalised Fermat; the author's roof and spiral forms with the
  transforms they share), tested together, then improved per family; an installable version is made
  early and kept current on GitHub, a new version number each time, as pre-releases.

### 10 Dec 2026: T56: every kind checked on processor and card, all short

- **Run:** `bash logs/t56.sh` and `bash logs/t56.sh b2b` on commit 06cebc7, 54 minutes; the card was shared
  with another agent's short tests, so rates are rough.
- **Result:** all 8 predictions held. 54 finds over the nine kinds (processor: 8 riesel, 8 proth, 4 each of
  twin, sophie, cunningham2, twin-sophie, chain3, chain3-2, 3 bitwin; card: 4 riesel, 4 proth, 1 each of twin,
  sophie, cunningham2), every one proven, its certificate accepted by the separate checker and each of its 102
  members proved again by PFGW. For the triples and `bitwin` at 5,000 digits card and processor gave equal
  records. Known primes (Riesel and Proth primes with K = 3, 2^19937 − 1, four Sophie Germain pairs, three
  twins of 18,075 to 24,099 digits) proved again. Card self-test and 2,000 squarings at 100,448 and 500,000
  digits on both sides equal GMP. A hunt crossed three windows of K with the finds of the whole windows equal to
  a count over every K.
- **Own mistake:** the first card-against-processor ranges were too small for 4,096 tests; run again larger.
- **Gaps and wording (TESTS.md T56):** no command proves a single prime or a tuple by K and m with a
  certificate (`kt test` is twins only); test counters include later members, so `--max-tests 4096` prints
  4,109 tests; +1 kinds show "-1 primes 0"; "1 pairs"; card hunts print vfft lines; help and record fields still
  say twins.

### 11 Dec 2026: T57: the eleven new kinds checked against known primes, both checkers, PFGW and a full count

- **Run:** `bash logs/t57.sh` on commit d1dc87d (`kt 0.4.0`), 01:01 to about 01:28 UTC, cut by a shutdown of the
  computer in the middle of the `kt prove` part; after the restart `kt.exe` was checked and `bash logs/t57.sh
  resume` ran the cut part again whole, 02:52 to 03:31 (about 66 minutes in all, half of it one 36,725-digit
  proof and its gmpy2 check). Processor only; another agent's builds and tests ran on the same computer, so no
  time here is used.
- **Result:** 7 of 8 predictions held. 24 (corrected 11 Dec 2026: first written as 29; the plan and the stored
records hold 24) hunts with given ranges, each used up: 201 finds (212 members), every
  one proven, every certificate accepted by `kt recheck` and `software/recheck_cert.py`; every member of the
  N ± 1 kinds proved by PFGW (after helper factors were added for 6 whose b has a large prime), the 63 (corrected 11 Dec 2026: first written as 77, a counting error; the stored certificates hold 63) spiral finds called probable
  primes by PFGW and gmpy2 (no independent proving program is present). In all 16 ranges
  the finds (with the spiral kinds' "not proved") equal gmpy2's count over every candidate; gm-norm found the 26
  published p, em-norm 21 p below 11,000. "Not proved" was exactly the rule-line diagonals; vfft and GMP records
  equal; 0 failed Gerbicz checks. `kt prove` proved 62 known primes (generalised Fermat up to 30406^8192 + 1,
  36,725 digits; all gm-norm and em-norm p), refused bad parameters and called composites composite.
- **Failed:** `kt prove --kind gfermat --b 3` is not refused (answers "not a prime").
- **Faults and oddities (TESTS.md T57):** no "verdict:" line from `kt prove` for the spiral kinds; `kt prove` exit
  0 for every verdict; a vfft hunt's record says reduce "generic"; digits "0", "2", "3" in records and `kt hunts`
  for spiral, gm-norm and em-norm hunts; gm-norm and em-norm tests-per-prime estimate about 4 to 5 times too high;
  "survivors exhausted" against "range used up"; the gmult j = 4 hint points at gfermat; help texts still say 16
  kinds and miss kt-cm-cert-1 and the spiral kinds.
- **Own mistakes:** PFGW's N − 1 test needs the primes of b as helper factors; a first start under a shell that
  dropped KT_PFGW was stopped after seconds and discarded.

### 11 Dec 2026: the faults of T57 mended before 0.5.0

- **Already mended in the 0.5.0 work before this entry:** the spiral kinds' `verdict:` line in `kt prove`; `kt hunts`
  showing a range and its digits for the base, sparse and spiral kinds (text, JSON and the window's list); "16 kinds"
  and the missing `kt-cm-cert-1` in the help; `kt prove --help` naming the spiral kinds' proof.
- **`kt prove` exit codes:** one rule for every family, 0 a proven prime, 1 not a prime, 3 a probable prime not
  proved (spiral kinds), 2 a mistake (options, numbers outside the kind's rules) or another error. Before, 0 for
  every verdict and 1 on an error; the window now takes 0, 1 and 3 as verdicts. A change of behaviour, in the
  CHANGELOG, the guide and PROGRESS_JSON.
- **gfermat with an odd b:** refused by `kt prove` with the rule (b even), as hunts never take one. The other kinds'
  rules (cyclo n >= 2, roof 3 | k, gm-norm and em-norm p, spiral parity, j and L) were already refused; now with
  exit code 2.
- **The record of a `--reduce vfft` hunt of a base b:** `reduce_resolved` and `chain` now say what ran (`vfft`,
  `checked`, or `generic`, `gmp`), `reduce` what was asked; they are no longer compared on a resume, so older
  records (all "generic", "gmp") resume. The progress event and status file add `reduce` and `chain`.
- **gm-norm and em-norm estimate:** the tests per prime were those of the range's middle p; now the expected
  survivors over the expected primes, p by p over the range. For T57's ranges `kt estimate` now gives 44 (gm-norm,
  p < 15,000) and 57 (em-norm, p < 11,000) against 47 and 44 made; before 211 and 245. The test time is measured at
  the middle of the range.
- **Stop line:** "range used up", as `kt hunts`; the record and JSON keep "survivors exhausted".
- **The hint for a spiral number not proved:** read from the number itself; a kind's command is named only when the
  number is B^(2^n) + 1 with B < 2^32 (gfermat) or W² − W + 1 with W = B^(2^(n−1)) (cyclo-plus), else "no kind in
  this program proves it". The gmult j = 4 coverage number of T57 now gets the latter. The proof's reason text no
  longer names a kind.
- **Help:** the spiral kinds under `--primes`; `kt prove --help` gives the exit codes and that gfermat's b is even.
- Not changed: `sessions[].tests_minus` holding the test count of +1 kinds (a field name kept for old records).

### 11 Dec 2026: the card's test for the powers of a base, n = 11 to 23, with the three-prime path

- **Built:** with `--device gpu`, `gfermat`, `cyclo-plus` and the +1 number of `cyclo` make the Fermat tests of their
  first number on the card, several numbers at once, as digits in base b under the Gerbicz check. First on two primes
  (n = 11 to 19, b up to a proved limit per n: 64.7 million down to 4.05 million for `gfermat`, about 2% lower for
  `cyclo-plus`), then on three primes (the card's transform of T49 and T55) for every b below 2^31 and every n from 11
  to 23. Two primes are used where n is up to 19 and the limit holds, else three. A failed check, a flagged number
  and every b the card does not take go to the processor with GMP. `cyclo-minus` and the −1 number of `cyclo` stay on
  the processor.
- **The bounds are proofs by integer arithmetic, not measurements** (`research/stage2_novel_ideas.md`): the largest
  coefficient fits the product of the primes, and the carry's 64-bit values do not overflow. Only the smallest b fail
  them (too many carry splits): b = 4 at n = 23 for `gfermat`; b = 3 from n = 12 and b = 4 from n = 19 for
  `cyclo-plus`. The sizes of the largest known primes of these forms (n = 21) lie inside the range on paper.
- **Checked (own tests, no registered test):** the chain against GMP after every step at the top of each path at every
  n, both members, from the worst-case digit starts (n = 21 to 23 in a test run by hand); random residues at every n;
  faults put in on purpose (the check catches every whole-number fault and the number is tested again with GMP;
  at n = 20 a digit of 2^30 stays exact, unflagged and off the right value, so only the check catches it); whole
  checked tests on three primes, forced, at n = 13 to 16, equal to GMP in residue and verdict; the first 2,000 steps of
  real tests at n = 20 and 21 equal to GMP's value.
- **Not checked:** **no whole test above n = 16 has finished.** A whole test at n = 20 (b = 38 and 58) needs about 6.2
  million steps; it was stopped unfinished and is left for an overnight run.
- **Unregistered, rough, on a shared PC:** a short trial at n = 16 and 19 on either side of the two-prime limit found
  the two-prime step clearly the faster. Earlier batch trials had seemed to show the rate per number falling for
  larger batches at n of 14 and above; a probe of the kernels alone, three times in alternating order with long timed
  parts, found the time per number per step nearly flat from batch 8 to 128, so the fall was most likely a measuring
  effect. The same probe found the carry kernel about as costly as the transform at n = 16 and more at n = 14 (each
  place recomputes the digits of every value that reaches it): the next speed-up of this path. No figure is carried
  into the paper; no test of TESTS.md has timed this path.
- **Next:** a recorded test of the card against the processor for these kinds, and a whole test above n = 16.

### 11 Dec 2026: the sieves of the eleven newer kinds, two batches

- **Batch one** (`research/sieve_techniques.md`, section 5): only the primes that can divide the numbers are
  generated for `gfermat`, `cyclo-plus`, `gspiral`, `gspiral-mirror` and `espiral` (p = 1 mod 2^(n+1), 3·2^n, 4L or
  6L); roots and classes with Montgomery arithmetic, nothing listed or sorted; where the window holds few b, each b is
  tested against the prime directly; `gm-norm` and `em-norm` make one power per trial factor and skip trial factors
  with a small prime factor first. The measured cost rule for depth was not adopted (a window at record size holds
  too few b to measure a cost per removed b).
- **Batch two** (section 6): depth to 2^62 in bounded memory (the base primes made once and shared, those up to 2^26
  as numbers, the larger ones as gaps of one byte; about 150 MB shared and 8 MB per thread at 2^62; above 2^62
  refused); `gmult` classes from one root of each equation; numbers with an algebraic factor removed before the sieve
  (`gfermat` with b a perfect odd power, `cyclo-plus` and `cyclo` with b = c^k and k prime to 6, `roof` with k = c² + 2
  or 2d² − 2); none exists for `cyclo-minus`, `gm-norm` and `em-norm`; the spiral kinds have such factors, which are
  not removed (negligible gain). Not built: a true bucket sieve, one pass for many windows,
  the spiral kinds' own algebraic factors (negligible gain).
- **Checked:** each new sieve against the old routine kept under `cfg(test)`, bit for bit, on many levels, windows
  and stage plans; stages above 2^40 against trial division by GMP or by ring arithmetic; algebraic removals against a
  direct test of every candidate. Each deliberate break of the code made a test fail.
- **Faults found by those breaks:** a test compared the progression generator with itself (now with every prime
  filtered by p mod m = 1); the square-root and root-of-unity searches looped forever on a composite modulus (now
  bounded, a composite gives "no root"; a test with Carmichael numbers hung before the fix).
- **Not timed:** no recorded test and no figure of the notes measures how much faster these sieves are.

### 11 Dec 2026: design note for the card on every kind

- **Written:** `research/card_all_kinds_design.md`, a design and not a result. Order: `cyclo-minus` and the −1 number of
  `cyclo` (a third member code of the base kinds' step), then one shared change (a checked power x ← x²·g^bit for a
  small base g), then `roof`, `gm-norm` and `em-norm` (a three-term modulus), a general Montgomery engine on three
  primes (the fallback for every kind and the only card path for `gmult`), then `gspiral`, `gspiral-mirror` and
  `espiral` (digits in base z, Gaussian or Eisenstein). The proofs' powerings last: low gain.
- **Costs are estimates, none measured:** against `gfermat` about 1.0 for `cyclo-minus`, 1.2 to 1.5 for `roof`, about
  1.2 for `gm-norm` and `em-norm` (batches of one or two numbers), 1.3 to 2 for `gspiral`, a third more for
  `espiral`, 3 to 3.5 for `gmult`. The card may lose for `gm-norm` and `em-norm` below about 50,000 digits and for
  `gmult` below about 20,000. A short measured trial on each machine is to decide between the card's path and the
  processor.
- **Checked in small arithmetic when it was written:** the `cyclo-minus` fold, the aligned multiples for the sparse
  kinds, and base-z squaring for z = 3 + 5i, L = 8.
- **Status:** `cyclo-minus` and the −1 number are being built; the rest is not.

### 11 Dec 2026: version 0.6.0 prepared

- **In it:** the card's test for the powers of a base (above); the faster and deeper sieves (above); square-root and
  root-of-unity searches that cannot loop; `kt estimate --device gpu` for the base kinds (a short trial, or no estimate
  with `--no-trial` and no `--rate`); the record's `reduce_resolved` says `card` when the card made a test, and the
  sessions count `card_tests` and `card_to_processor`; `kt kinds --json` gives `limits.gpu`; the tag that measures the
  test time (`t_test`) uses one batch on the card, not three GMP tests. `--device auto` still gives the processor for
  these kinds. A pre-release, with the user guide updated.
- **State of the releases:** 0.5.0 is published; 0.6.0 is prepared, not yet published.
- **Not done:** the card for `cyclo-minus`, the −1 number of `cyclo`, the sparse and spiral kinds; a recorded test of
  any 0.6.0 speed; whole card tests above n = 16; the 63 spiral finds of T57 still have no independent prover.

### 11 Dec 2026: version 0.6.0 published and tried

- **Published** as a pre-release on GitHub (tag `v0.6.0`): Windows installer, zip, Linux download, SHA-256 file. The
  build passed on Windows and Linux.
- **Tried (unregistered):** the installer's SHA-256 matched the published file; installed, `kt --version` says
  `kt 0.6.0`. A hunt on the card (`gfermat`, n = 11, b from 100,000 to 104,000, two primes wanted) found and proved
  102262^2048 + 1 (10,260 digits) and 103124^2048 + 1 (10,268 digits); `software/recheck_cert.py` accepted both
  certificates, and the installed copy proved the first again with `kt prove`.
- **Faults found in 0.6.0:** `kt prove --kind gfermat` prints "The graphics card does not take this kind", which is
  no longer true of hunts. To be corrected in the next version.
- **To time alone:** that hunt ran at about 2.5 tests a second against 11 in its own batch trial, while the card was
  shared with another job. Not yet known whether this is a slowdown.

### 11 Dec 2026: general exact card engine built (not yet in any hunt)

- **What:** a module of `kt-gpu` (`general.rs`, `general.cl`) that tests any odd N on the card: Montgomery
  multiplication on the three-prime transform, a 128-bit rebuild, two parallel carry rounds, and the checked Fermat
  test (Gerbicz–Li) on top. The fallback path for every kind and the only card path planned for `gmult`. The bound
  is proved in integer arithmetic (`research/card_all_kinds_design.md`, "General engine (step 4)"); the largest N it
  takes with base 3 has 251,658,237 bits (about 75.7 million digits).
- **Checked:** card against a plain model word for word; card against GMP on products, squarings and whole tests
  up to 13,395 digits; first steps at about 100,000 and 1,000,000 digits; a few steps at length 2^18; injected
  faults caught. Lengths from 2^19 up rest on the proof alone.
- **Independent review:** no fault found. Its points were closed: numbers sharing a factor with the test base go to
  GMP and are not counted as failed checks; the note says exactly which values each kernel checks; six tests added.
- **Rough timing (unregistered; card and processor shared):** per squaring, about 17, 59 and 81 times one GMP thread
  at 10,000, 100,000 and 1,000,000 digits. Not timed against the base kinds' own path.
- **Next:** the checked power for the sparse kinds' tests, compiling the kernels once per card, the batch size from
  the card's memory; then wiring into the hunts with a measured trial.

### 11 Dec 2026: card path for `cyclo-minus` and the −1 number of `cyclo` built

- **What:** a third fold of the base kinds' card path, for N = b^(2^n) − b^(2^(n−1)) − 1 (with Y = b^(2^(n−1)),
  Y² = Y + 1 and Y³ = 2Y + 1). Two primes up to 49,009,372 (n = 11) down to 3,063,074 (n = 19), three primes above
  and from n = 20, b below 2^31; b = 3, b = 4 from n = 19 and b = 5 at n = 23 go to the processor. The proof is in
  `research/stage2_novel_ideas.md`.
- **Checked by its builder:** every card result equal to GMP's: whole tests at n = 11 to 13, chains at n = 11 to
  20, injected faults caught; hunts on card and processor give the same records. Two deliberate breaks of the fold
  were each caught by a test.
- **Independent review:** fold, carries, bound and all nine two-prime limits recomputed and confirmed; nothing that
  could give a wrong verdict. Two faults of bookkeeping were found and are being fixed: the −1 number's check counts
  were not added to the record, and a device error on a −1 test stopped the hunt.
- **Trial hunt (unregistered):** `cyclo-minus` at n = 11 on the card found and proved the numbers of b = 20165,
  57524 and 61932 (8,816 to 9,814 digits) in 1,997 tests, none handed to the processor; the certificates pass the
  re-check.
- **Rough timing (unregistered; card shared):** at b = 100,000 the card made 6.5 tests a second at n = 12 and 0.33
  at n = 14, against 0.21 and 0.0084 with GMP on 12 threads.

### 12 Dec 2026: version 0.7.0 prepared and tried

- **In it:** the card's test for `cyclo-minus` and for both numbers of `cyclo`; the −1 number's check counts in the
  record; a card error on a −1 test falls back to the processor; both numbers checked against GMP before a `cyclo`
  hunt; the corrected line of the base kinds and the `kt estimate --device` help; the general card test in the code,
  used by no command.
- **Checked:** the whole suite and the code check passed on the combined code (kt-cli 58, 14, 22, 10, 1; kt-core 262;
  kt-gpu lib 30, base_card 15, base_hunts 6, card_vs_model 11, general_card 25, hunts 13, long_rows 1, trial 3,
  whole_tests 26; none failed). The texts were audited by a separate agent: 15 points, all corrected.
- **Trial with the 0.7.0 build (unregistered, card shared):** `kt hunt record --kind cyclo-minus --n 11 --b-lo 20000
  --b-hi 20400 --device gpu --primes 1` found and proved 20165^2048 − 20165^1024 − 1 (8,816 digits) after 25 tests,
  all on the card.
- **Slowdown seen in that trial, to fix next:** the sieve took 227 s to remove 356 of the 400 b (depth 8,136,790,481,
  7.7 thread-seconds per removed b), while the card's trial gave 0.063 s per test. The sieve depth of these kinds
  comes from a fixed rule, not from the cost of a test, so a small window is sieved far too deep: here the sieve cost
  about 120 times one card test for every b it removed. The rule should stop where removing one more candidate costs
  as much as testing it, as the K·2^m hunts already do.

### 12 Dec 2026: version 0.7.0 published and tried; the card wiring for the sparse and spiral kinds merged

- **0.7.0 published** as a pre-release (tag `v0.7.0`; the build passed on Windows and Linux; installer, zip, Linux
  archive and checksums attached). The installer's SHA-256 matched the published one; it was installed on this PC.
- **Tried, installed program (unregistered, card partly shared):** `kt prove --kind cyclo-minus --b 61932 --n 11`
  proved the 9,814-digit prime again, certificate re-checked. `kt hunt record --kind cyclo --n 11 --b-lo 20000
  --b-hi 21000 --device gpu --max-tests 40 --depth 4000000`: both numbers passed the card's check, 40 tests on the
  card, none handed to the processor, no prime (expected: about 565,000 tests per twin at this depth).
- **Slowdown seen, to fix next:** that hunt took 184 s in all: 0.26 s of sieve, 57 s for its 40 tests and about
  127 s before the first test (the card's check and its batch trials at 512, 1024 and 2048 numbers, for a hunt of 94
  survivors capped at 40 tests). The 40 tests cost 1.4 s each against the trial's 0.127 s per test of a full batch:
  a batch chosen for 2048 numbers does not suit 40. A small hunt on the card is dominated by its start-up and by
  batches larger than the work. The same gap showed in the 0.6.0 `gfermat` trial (2.5 tests a second in the hunt
  against 11 in the trial). To do: size the trial and the batch to the number of candidates the hunt can test, and
  see what a part-filled batch costs.
- **Card wiring for the seven sparse and spiral kinds** (general engine behind `--device gpu`): reviewed by a
  separate agent (no wrong find, lost prime or double test; five faults in error reporting, counts and texts, all
  fixed, with tests seen to fail first), then my own run: kt-core 278 passed; kt-cli 59, 14, 24, 10, 1; kt-gpu lib
  30, general_card 25, general_hunts 3, base_hunts 6; code check clean. Merged into `v2` for 0.8.0. Biggest primes
  of its test hunts: `em-norm` 527 digits, `gm-norm` 301 digits (small test finds). Rough, unregistered: at about
  300 to 390 digits the card hunt makes 21 to 27 tests a second against about 721 on the processor, so the card
  pays only at larger sizes and `--device auto` keeps the processor for these kinds until a measured trial decides.

### 12 Dec 2026: proof audit, checker without GMP, PFGW tried on the base and sparse kinds

- **Audit (separate agent, read-only):** every find of all twenty kinds is proved, written to a certificate, read
  back and re-checked before it is recorded; no path (processor, card, resume, `kt prove`) records a find without a
  proof; a card "prime" is always confirmed on the processor first. The checker accepted all 332 existing
  certificates of the newer formats. Gaps found, none of them a wrong find: program and checker both rest on GMP;
  thin wrong-certificate tests for several kinds; one wrong label; PFGW commands only for K·2^m ± 1; stale texts.
- **Built:** `recheck_cert.py --no-gmp` (Python's own integers; automatic without gmpy2; same verdicts); tests that a
  certificate with one field changed is refused by `kt` and by the checker in both arithmetics (132 refusals in the
  Python test; `kind/spoiled_tests.rs`); Cipolla's give-up is "not proved"; `software/pfgw_helper.py`.
- **Checked:** Python tests pass with GMP, with `--no-gmp` and with gmpy2 blocked; kt-core 282 passed; code check
  clean. Existing certificates (the agent's run): 1,173 up to 20,000 digits OK with GMP, 1,096 up to 2,000 digits OK
  without; six kt-cert-1 files above 20,000 digits not re-run.
- **PFGW tried (the yardstick program, run in place):** one small find of each kind made with `kt` 0.7.0 on the
  processor, then proved again by PFGW from the helper's files: 5788^128+1 (482 digits), 1604^128−1604^64+1 (411),
  5203^128−5203^64−1 (476), the cyclo pair of b = 50129 at n = 5 (151 digits each), the roof prime
  2^994 − 2782980261393521436·2^497 + 1 (300), 2^997+2^499+1 (301), 3^659−3^330+1 (315). All eight: "is prime!".
- **Checker without GMP, rough times (one run each, other work on the PC, unregistered):** about equal near 1,000
  digits; twin 10,000 digits 8 s with GMP and 2 min without; riesel/proth 10,000 digits 5 s and 1 min; gm-norm 8,288
  digits 11 s and 1.2 min; em-norm 11,329 digits 36 s and 4 min; gfermat 13,050 digits 50 s and 22 min; spiral 1,000
  digits 0.7 s and 5 s. Kept out of the guide until a recorded test.
- **Still open:** the window's "Check again" asks for gmpy2; the spiral kinds have no second proving program.


### 12 Dec 2026: three-term card path for the sparse kinds; the card's check made true at every size; re-check on threads

- **Window:** Check again runs the separate checker with any Python 3 and names the arithmetic used.
- **Three-term card path (`kt-gpu/src/sparse.rs`, `sparse.cl`):** roof, gm-norm and em-norm on the card with
  arithmetic folded by B^D − t·B^Q + u, one pair of transforms a step; a bound proved in
  `research/card_all_kinds_design.md`; the card's general device sends each number the path takes to it and the rest
  to the general engine, so the hunts did not change. Largest runs: card against model word for word at about
  602,000 digits; 2,000 steps against GMP at about 100,000 digits. Biggest prime a test confirmed: gm-norm
  p = 27,529 (8,288 digits).
- **Independent review:** arithmetic and bound sound; one hole in the check. With one block (exponents under about
  338 bits) the Gerbicz–Li check re-ran the chain itself, so an error that repeats would pass; the general engine
  had the same below about 135 bits. A card prime was always confirmed with GMP, so no wrong find was possible; a
  prime called composite at those sizes could have been missed. No released version used the engine in a hunt.
- **Fix:** two blocks or more, each shorter than every exponent; the base enters the identity through the processor
  as well; both engines refuse N below 64 bits (those numbers go to the processor). The systematic-fault test
  passed the old check in three ways before the final form caught it (a wrong digit; a wrong base with two blocks;
  gm p = 67, whose exponent's low 20 bits are zero).
- **Proof re-check on threads:** the full-length calculations of a kt-base-cert-1 certificate run side by side
  (hunts on the hunt's threads; `--threads` for `kt prove` and `kt recheck`). Cause: proving the 8,816-digit
  20165^2048 − 20165^1024 − 1 took about 117 s, most of it eight full-length Lucas chains one after another in the
  re-check.
- **Checked (my runs):** kt-gpu lib 42, general_card 26, general_hunts 4, sparse_card 14, base_hunts 6; kt-core
  284; kt-cli 60, 14, 24, 10, 1; code check clean. `low_priority_pause_and_resume` failed once under load and passed
  alone.
- **Rough times (unregistered, PC loaded):** cyclo-plus 8,800 digits, prove 58.5 s to 24.0 s and re-check 22.3 s to
  4.9 s; gfermat no gain; cyclo-minus runs too noisy to read. The three-term timing table in the design note is not
  to be quoted until repeated with the card free (its million-digit figure is better than the transform count
  explains).
- **Still open:** a registered timing of the three-term path and of the re-check; `--device auto` by a measured
  trial for the newer kinds; the cost-based sieve depth and batch sizing (in review fixes).

### 12 Dec 2026: sieve depth by cost, the base-z card path for three spiral kinds, a measured `--device auto`, a novelty check

- **Sieve depth by cost (`kt-core/src/costdepth.rs`):** the newer kinds sieve to 2^16, predict from the slice
  [2^15, 2^16), and double while a removal is predicted cheaper than a test and the sieve stays under half the
  predicted test time; `--depth` is obeyed and old records keep their depth; `kt estimate` uses the same rule. The
  card's trial replaces a throwaway timing batch, and batches are no larger than the tests ahead. An independent
  review found no lost prime, wrong find, double test or broken resume; its faults (survivor counts for gm-norm and
  em-norm, a biased first prediction, kernel cache pressure, unregistered speed claims in the texts) were fixed
  before the merge. T58 is registered for it and not run.
- **Base-z card path (`kt-gpu/src/spiral.rs`, `spiral.cl`):** `gspiral`, `gspiral-mirror` and `espiral` on the card
  with residues in digits of the Gaussian or Eisenstein base z^m, one pair of transforms a step, inside a proved
  bound (`research/card_all_kinds_design.md`). The shape is found from the number alone; a number outside the
  bound, one whose factor is not primitive, and `gmult` use the general engine. An independent review found no way
  to a wrong residue or verdict; its points (a negation undefined for one extreme value in the kernel, the cost of
  recognition, a remembered hint that changed the shape found, a fallback wider than needed, a missing proof step)
  were closed with tests. Largest runs: card against model word for word at transform length 2^22 (about 19 million
  digits); composites of about 12,300 digits per kind equal to GMP; biggest prime a test confirmed: an `espiral`
  prime of 1,505 digits. Recognition of a number the path does not take: 0.40 ms before the fix, about 0.03 ms
  after (rough). The rough speed figures in the note are unexplained and not to be quoted.
- **`--device auto` for the eleven newer kinds (`kt-core/src/autodevice.rs`, `kt-cli/src/auto.rs`):** the processor
  when there is no card, the card refuses, or under about 10 s of work lies ahead; otherwise the card's trial rate
  against the processor's rate measured on the hunt's threads, the card taken at 90% of it or more; a resumed tag
  keeps its device; the choice and both rates are recorded. The first build scaled the processor's rate from one
  thread, which overstates a processor with fewer cores than threads; sent back and measured since. T59 is
  registered for the crossing sizes and not run. An independent review judged it safe with fixes: `kt estimate`
  could name another device than the hunt (a different work rule; the spiral estimate ignored `--threads`), the
  processor was timed on smaller numbers than the card, the single-thread timing was unbounded and repeated by the
  hunt, a zero or undefined all-threads rate discarded the scaled one, the window chose by its own rule, the test
  hook worked in release builds, and the texts said an older card tag resumes as before (under auto it now stays on
  the card). All were closed before the merge: one shared work rule, both devices timed at the card trial's size,
  the base kinds hand their times to the hunt (the sparse and spiral kinds are still timed twice, since the hunt's
  depth rule uses its own sample), an all-threads run of over 30 s or 5% of the predicted hunt falls back to the
  scaled rate and says so. Not done: `kt estimate` has no `--max-tests`; no test of a card failing its check at
  resume; the 30 s and 5% limits are choices, not measured.
- **Novelty check (`research/prior_work.md`):** three candidates have close relatives in existing work (LLR tests
  Gaussian-Mersenne norms through 2^(2p) + 1 and gets both norms from one chain; Genefer and Cyclo use the same
  rings with a real base; one candidate per SIMD lane is known from multi-buffer RSA and an ECM program); the
  twin-constant table for kn² ± 1 was not found. Not covered: one forum, four papers whose pages did not open
  (Crandall and Fagin 1994 among them), how two existing programs vectorise.
- **Checked (my runs, on everything combined, after the review fixes):** kt-core 324 (19 ignored); kt-cli 63, 14,
  33, 10, 1; kt-gpu lib 56,
  base_card 16, base_hunts 6, card_vs_model 11, general_card 26, general_hunts 5, hunts 13, long_rows 1,
  sparse_card 14, spiral_card 19, trial 3, whole_tests 26; code check clean. `sparse_and_spiral_hunts_on_the_card`
  and `auto_measures_both_devices` each failed once in an agent's run under load and passed alone and in this run;
  cause not confirmed. Rough rates from that test (unregistered, PC loaded): `gfermat` n = 11 card 38.6 against
  processor 9.3 tests a second; `gm-norm` 300 digits card 264 against processor 3,150; `gspiral` at L = 64 card
  198 against processor 1,096. Biggest prime of the batch: a `gm-norm` prime of 301 digits in a test hunt.
- **Still open:** registered timings (T58, T59, the three-term path, the base-z path, the proof re-check); the texts
  audit; the 0.8.0 pre-release.

### 12 Dec 2026 (later): the texts audit, two faults found before the timing tests, T58 to T60 made ready

- **`--device auto` merged** after my own whole-suite run on it (no failure, code check clean).
- **Texts audit (a separate agent, read-only):** 24 points in the README, guide, changelog, progress-file description,
  paper, tracker, help texts and the window's page. Mended: the device column of the kinds table, the card's limits of
  the sparse and spiral kinds in `kt kinds --json`'s description, what a card error does per family, speed figures
  for the checker without GMP that no recorded test supports, `gmult`'s path, planned items that are built, T57's
  factors in the 0.5.0 notes, stale lines in the page. Left for the author with P10: the paper's two sentences that
  say who made the code review.
- **Registrations amended before any run:** T59 (three commands were refused or did not hold one size: `roof` in
  place of `gm-norm`, `gspiral` with the program's own L, `gfermat` on two ranges of b) and T58 (its fifth command
  asked for 3,000 digits, below the card's table; proof seconds taken with `kt prove`). T60 registered (the time to
  prove an 8,816- and a 9,814-digit `cyclo-minus` prime, 0.7.0 against the new build). Runner: `logs/t58_t60.py`.
- **Fault 1, found by trying T59's commands:** for the sparse and spiral kinds the card's check before a hunt and
  its rate trial ran on the general engine only, while the hunt's tests take the three-term or base-z path. So
  `--device auto`, the cost rule of `--depth auto` and the batch size worked from a rate that was too low, and the
  faster paths were not compared with GMP before a hunt. No verdict was at risk (every test is checked, every find
  proved). Mended (`kt-gpu/src/huntcard.rs`): the check covers each path the sample uses and always the general
  engine; the trial runs the hunt's own test through the device's own routing; the line and the record name the
  path. A wrong digit planted in each path fails the check. Rough rates of the trial at 10,000 digits (unregistered):
  `roof` 14.1 tests a second on the three-term path against 8.2 on the general engine; `gspiral` 19.7 on the base-z
  path against 8.4. The first estimate from part of a test on the base-z path was nine times too low (the reading
  of the residue was counted); two timed runs now cancel it.
- **Fault 2, found the same way:** a new hunt of the base, sparse and spiral kinds timed up to three whole processor
  tests at its start (the cap of 30 s stopped only after a test), 12.6 s at 10,000 digits on a card hunt and hours
  from some hundred thousand digits. Mended (`kt-core/src/autodevice.rs` and the three hunts): whole tests only
  where one takes at most 2 s on one thread; above that a part of the same arithmetic is timed (at least 16 steps
  and 0.25 s, at most 2 s) and scaled to the whole test, and the line, the event and the record (`t_test_estimated`)
  say so. The first form of the fix made `--device auto` fall back to a rate scaled from one thread above 2 s, which
  overstates this processor; sent back: all the hunt's threads now run a part of a test at once and the rate is what
  they make together. Rough figures (unregistered): start-up to the `t_test` line at 10,000 digits about 13 s
  before, 0.5 s after; at 300,000 digits under a second (before: three tests of about three hours each, computed,
  not run); `gspiral` at 10,000 digits on 4 threads 0.846 tests a second measured against 0.956 scaled.
- **Checked (my run on everything merged):** kt-core 342 (19 ignored); kt-cli 63, 15, 34, 10, 1; kt-gpu lib 56,
  base_card 16, base_hunts 5 of 6, card_vs_model 11, general_card 26, general_hunts 8, hunts 13, long_rows 1,
  sparse_card 14, spiral_card 19, trial 3, whole_tests 26; code check clean. The one failure,
  `card_hunt_equals_processor_hunt` for `cyclo-minus`, was the new `t_test_estimated` in the processor's record
  (its 9,800-digit GMP test passes 2 s) and not in the card's: the test's own list of time fields lacked it; with
  the field added the test passes alone, so nothing else differed. `estimate_choice_equals_the_hunts` failed once
  in an agent's full run and passed alone: under the suite's own load a 0.45 s test measured 2.04 s, at the 2 s
  line; `kt estimate` and the hunt go through the same code.
- **Not measured, choices:** the 2 s line; the 0.85 share of a card test's time taken as its squarings, used for
  every path. Three of the new card tests were seen failing only as a compile error.
- **Still open:** T58, T59 and T60 (registered, not run); the 0.8.0 pre-release.
