# Paper and GitHub tracker

This file tracks the software project (the program `kt`) for its paper and its pages on GitHub. Every stage adds
its results here, with where the evidence lives. Keep it current after every milestone.

**Split on 8 Dec 2026.** The search for the best multipliers k ("Stage 1" below, tests T1 to T7) moved to its own
repository with its own paper and tracker: <https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2>. This
repository and its paper are about the program only. The table `results/kt_record.json` stays here because
`kt hunt family --k table:D` reads it.

## Paper outline (the paper of 8 Dec 2026, `paper/paper.md`)

1. **Aim and scope.** The form K·2^m ± 1, what the program does, the PC, how to read the results.
2. **Mathematics.** The form and the two modes; Proth and LLR (Rödseth's start value); the Fermat test with the
   Gerbicz check; the sieve and the expected tests per twin, named as a working assumption.
3. **The program.** Overview; the kinds of arithmetic; the order of work; certificates and the separate checker;
   what stands between the program and a wrong answer.
4. **Speed, each step measured.** T12b, T15 to T17, T19 to T21, T28, T29, T32, T33, T31; the ladder; what was
   tried and dropped.
5. **Testing the program.** Pre-registration; calibrations (T13, T18, T34); table k against random k (T14);
   PRST and PFGW (T27, T27b); above 20,000 digits (T39, T40, T43); the card trial and the second form's yardstick (T45, T46); the rule for lanes and threads (T47, T48: to add, the paper does not report T47 to T55 yet); a fault found by a random failure; the
   independent review; predictions that failed.
6. **Results.** T35, T22, all proven twins, time per twin.
7. **Limits and what comes next.**
8. **Reproducibility.**
9. **References,** each with how far it was read.

## Results so far, and where the evidence is

| Stage | Result | Evidence |
|---|---|---|
| 1 | Best squarefree k for 1-75 digits: moved to the companion repository on 8 Dec 2026, with its tests T1-T7, results and figures | <https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2>; here only `results/kt_record.json` |
| 2A | Rust generator with Proth/LLR proofs and certificates; 810 certificates re-checked independently | `generator/`, `software/recheck_cert.py`, TESTS.md T8-T12b |
| 2A | Special-form reduction: 2.7x (3,000 digits) to 3.5x (10,000 digits) faster per test than GMP's generic reduction | TESTS.md T12b, `logs/cal_time.log`, `report/figures/s2_test_time.png` |
| 2A | Calibration at 300-3,000 digits: proven twins at every size; pooled −1 primes and twins match the model; the per-size pass mark failed (chance) | TESTS.md T13, `results/stage2/calibration.md`, `report/figures/s2_tests_per_twin.png` |
| 2A | Throughput: 6 cores are the limit (72.5 tests/s on 12 threads at 3,000 digits) | TESTS.md T13, `report/figures/s2_threads.png` |
| 2A | Table k against 5 random k: 4.6-57x more twins per range; equal time per twin after a deep sieve | TESTS.md T14, `report/figures/s2_table_k.png` |
| 2A | Independent BPSW checks of the tests at 300-3,000 digits: no disagreement | `results/stage2/checks/` |
| 2A | Largest proven twin so far: 592482643137·2^9924 ± 1 (3,000 digits) | `results/stage2/certs/cal_rec_3000_592482643137_9924.cert` |
| 2C | Own FFT squaring (rustfft, balanced digits, round-off check, GMP fallback): 1.55x faster than GMP per square at 10,000 digits, 2.7x at 70,000, slower at 1,000 (break-even near 3,000) | TESTS.md T15, `generator/kt-core/src/fftsq.rs` |
| 2C | FFT inside the proof tests: same verdicts as GMP on 878 numbers (8.9M squarings, 0 fallbacks, largest error 0.125); whole test 1.41x faster at 10,000 digits, slower below about 2,500 (auto picks the faster) | TESTS.md T16, `logs/s2c_time_rustfft.log` |
| 2C | Negative results: `-C target-cpu=native` no gain; AVX-512 butterflies only 1.0-1.5x over AVX2 on this CPU (one 512-bit FMA unit) | `research/stage2_novel_ideas.md` |
| 2C | Fast step pipeline: residue kept as limbs, SIMD passes (AVX-512/AVX2, bit-identical to plain code), per-thread squarer cache; 10k step 24.8 → 15.1 µs, test 2.29x faster than GMP | TESTS.md T17, `logs/s2c_time_step.log` |
| 2C | Division-free Montgomery reduction with R = 2^m (REDC = H + K·L on the −1 side, H − K·L + N on the +1 side): reduce 2.26 → 0.63 µs; test 2.63-2.66x faster than GMP at 10k, faster from about 700 digits | TESTS.md T19, `logs/s2c_time_mont.log` |
| 2C | Re-calibration (whole program, `--reduce auto`): 7 twins proven at 1k-3k digits, all certificates re-checked, 0 fallbacks, 0 spot-check disagreements, pooled counts match the model; 128.6 tests/s at 3k (GMP 72.5; predicted 140-175, missed: 4.77 effective threads against 5.18) | TESTS.md T18, `results/stage2/calibration_2c.md`, `report/figures/s2c_speedup.png` |
| 2C | Negative results: fusing the reduction into the carry pass 24% slower; segmented carry slower | TESTS.md T17, T19 |
| 2C | Bug found and fixed: serde_json without `float_roundtrip` read 11% of timing values back 1 ulp off (records) | LOG.md 7 Dec, test `record_floats_round_trip_exactly` |
| 2C+ | Vector level on the whole PC (`KT_SIMD`): AVX-512 lowers the all-core clock (performance counter 4-8 points lower); on 12 threads AVX2 is 2-3% slower at 3,000 digits but 3-4% faster at 10,000, while on one thread AVX-512 is 8-17% faster; plain code 21-28% slower on 12 threads. AVX-512 kept as default (pre-registered rule); size rule tested in T21 | TESTS.md T20, `logs/c2_t20.log`, `results/stage2/c2_simd_*.json` |
| Release | Final 5,000-digit hunt: 3 proven twins (1037982114183, 1039605699423, 1038364958103 ·2^16568 ± 1) in 71.2 min, 23.7 min per twin, depth 2^39, all certificates re-checked, 0 fallbacks or disagreements; 3.9 effective threads at 5k | TESTS.md T22, `results/stage2/final_5000.json`, `logs/final_5000.log` |
| Release | Paper and plain summary | `paper/paper.md`, `paper/summary.md` |
| V2 Phase 0 | Yardstick: PRST 14.0 and PFGW 4.1.9 (gwnum 31.6) on the same 20 sieved candidates at 5,000, 10,000 and 20,000 digits and on the three 5,000-digit twins: all verdicts agree. One thread at 10,000 digits: kt 0.485 s per test, PFGW 0.185 s (2.6x faster), PRST Proth 0.203 s, PRST default −1 test 0.432 s. Whole PC at 10,000 digits, −1 side: kt 8.79, PRST 8.98, PFGW 18.80 tests/s (2.14x). Decision by the pre-registered rule: own transform before the GPU sieve | TESTS.md T27, `results/stage2/t27_yardstick.json`, `logs/t27_summary.log` |
| V2 Phase 0 | Power: the PC holds the processor to 65 W after the first half-minute (81-84 W before); clock under 12 threads 2.74 GHz against 4.26 GHz lightly loaded, which is why 6 cores give about 4 one-thread equivalents. 12 threads 8.24 tests/s and 8.0 J per test at 10,000 digits; 6 pinned 7.90; 6 free 7.00 | TESTS.md T28, `results/stage2/t28_summary.json`, `logs/t28_*.csv` |
| V2 Phase 0 | Step breakdown at 10,000 digits: 14.24 µs, of which the two transforms 7.77 (55%; 50% at 5,000 digits, 60% at 20,000) | TESTS.md T29, `logs/t29_step_breakdown.log` |
| V2 Phase 3 | Spike of own transform layouts (transform stages only): at 10,000 digits on 6 threads 8.21 µs per squaring (8 numbers side by side, length 1,536 with wrap-around) against rustfft's 15.84 at length 2,048: 1.93x, rule says go; 2.13x on 12 threads. All outputs equal the exact product | TESTS.md T32, `logs/t32_spike.log`, `generator/kt-spike` |
| V2 Phase 0 | Sizing: with m = 33,176 most 40-bit K give 9,999 digits (exactly 10,000 only for K ≥ 1,068,719,790,627); the exact rule is m = 33,178 | LOG.md 7 Dec (V2 Phase 0), Phase 1 plan Task 1 |
| V2 Phase 0 | Prior work re-checked in full text (arXiv:2308.01152, arXiv:2606.29250): no overlap. Paper V2 points P11 (Stage 2 count as a named working assumption) and P12 (GRH ceiling for C2, optional T38) | `research/prior_work.md`, roadmap §6 |
| V2 Phase 3 | Own transform, 8 candidates side by side in digit form (`--reduce vfft`): verdicts equal GMP's on 878 forms and the known twins; one thread at 10,000 digits 0.201 s per number (fft 0.446; step 5.89 µs against 14.24); 12-thread hunt 18.20 −1 tests/s against 8.24 (2.21x) at the same 66 W, 3.63 J per test against 8.0; at 5,000 digits 85.6 against 37.6 (2.28x); 20,000 digits one thread 1.78x. 0 fallbacks, 0 disagreements. Now what `--reduce auto` picks for record hunts | TESTS.md T33, `logs/t33_*.log`, `results/stage2/t33_summary.json` |
| V2 Phase 1 | Checked chains (`--chain checked`, the order of new `vfft` hunts): Fermat test to base 3 with the Gerbicz check on every −1 test, LLR and Proth with GMP for probable primes. 1,000 of 1,000 injected silent faults caught; the check costs 2.2% of a test at 10,000 digits (one thread); 12-thread hunts 18.63 −1 tests/s checked against 18.58 plain with spot checks (85.36 against 85.23 at 5,000 digits); 32,544 checks, 0 failed. Two predictions missed and are to be reported as such: the checked order is level with the plain one, not 1-5% faster, and the spot checks cost a plain hunt about 3%, not 5-7% (under 12 threads a GMP test costs about 2.9 `vfft` tests, not 6 as on one thread). Paper §4.9 can now be written around the checked chains (point P4); §6.4 still waits for T35 | TESTS.md T31, `logs/t31_*.log`, `results/stage2/t31_summary.json` |
| V2 review | Independent review of the whole `v2` branch (one fresh reviewer, suites re-run): no critical finding, three fixes, each with a test that failed first. For §4.9: (1) a residue wiped to zero satisfies the Gerbicz identity as 0 = 0, and a prime then came out composite; a zero product now counts as a failed check (a true chain never holds zero, since 3 is prime to N). (2) Base-3 Fermat pseudoprimes of the form K·2^m − 1 exist at small sizes (703 = 11·2^6 − 1 = 19·37); the LLR test decides, and the hunt counts them (none at 5,000 or 10,000 digits so far: 73 probable primes, all LLR primes). (3) A `vfft` tag cannot be continued on a CPU without AVX2 and FMA; it is refused with the record untouched. Left uncovered, to be said in the paper: two matching faults in the chain and in the identity; `fft` hunts (family mode) keep 1-in-100 spot checks | LOG.md 7 Dec (independent review), tests `gerbicz_catches_a_zeroed_residue`, `fermat_pseudoprimes_are_not_llr_primes`, `checked_hunt_counts_a_pseudoprime_and_goes_on`, `vfft_tag_without_lanes_is_refused_untouched` |
| V2 Phase 4 | Yardstick again, same evening, same candidates (24 per size), kt with the own transform and the checked Fermat test: whole PC at 10,000 digits, −1 side, kt 18.89 tests/s, PFGW 20.94 (1.11x), PRST default 9.21 (0.49x); one thread 0.207 / 0.178 / 0.412 s. At 5,000 digits kt 84.0, PFGW 97.0, PRST 39.4; at 20,000 digits kt 2.95, PFGW 5.18, PRST 2.35 (kt's length not tuned there). Against T27: the gap to PFGW went from 2.14x to 1.11x. All verdicts agree. This is the comparison for the paper (P8) | TESTS.md T27b, `results/stage2/t27b_yardstick.json`, `logs/t27b_yardstick.log` |
| V2 Phase 4 | Re-calibration with `vfft`, the checked order and `--exact-digits`: 12 proven twins (3 each at 1,000, 2,000, 3,000 and 5,000 digits; 11 new), all certificates re-checked; 3.3 s, 35 s, 56 s and 14.3 min per twin; 269,470 Gerbicz checks, 0 failed, 0 fallbacks, 0 pseudoprimes among 1,486 probable primes; pooled −1 primes z = +0.02, twins z = +0.63; 227 −1 tests/s at 3,000 digits (T18: 129). Time predictions 10-20% too fast at three sizes. Model for 10,000 digits: 3.3 h per twin with the CPU sieve, 2.5-2.7 h with a GPU sieve (1.24-1.35x): T35 first | TESTS.md T34, `results/stage2/calibration_t34.md`, `logs/t34.log`, `results/stage2/t34_*.json` |
| V2 Phase 4 | **T35, the 10,000-digit hunt: 3 proven twins of exactly 10,000 digits** (800339819235, 801070835235, 800137685877, each ·2^33178 ± 1), all certificates re-checked; 8.33 h for 3 twins (sieve 12.4 min to 2^40, 18.16 −1 tests/s, 217,396 tests expected per twin = 3.32 h); 531,062 Gerbicz checks, 0 failed, 0 fallbacks, largest round-off error 0.106 (fallback line 0.25), 0 pseudoprimes among 1,159 probable primes; −1 primes z = +0.59; every prediction met | TESTS.md T35, `logs/v2_10000.log`, `results/stage2/v2_10000.json`, `results/stage2/certs/v2_10000_*.cert` |
| after the V2 goal | **T39 ladder (8 Dec 2026): above 20,000 digits kt is not competitive.** kt against PFGW, −1 side, 12 copies each: 0.57 at 20,000 digits (met), 0.10 at 50,000 and 0.09 at 100,448 (predicted 0.38-0.52 and 0.35-0.50: missed); 12 copies of kt make 3.54, 0.89 and 0.61 times one copy (PFGW 3.9, 3.5, 2.8). The plan was changed during the run (kt one copy only from 144,654 digits). One thread, kt / PFGW speed: 0.64, 0.40, 0.40, 0.65, 0.50, and 0.30 at 388,342 digits with the older chain; the sharp prediction (144,654 digits best) holds in the one-thread reading; PFGW's times met at five sizes. All verdicts agree, the −1 sides of four known twins prime, 0 fallbacks, 0 failed Gerbicz checks. A disk search disturbed the 100,448-digit whole-PC step. The proofs of three known twins, T40 and T43: rows below | TESTS.md T39, `logs/t39.log`, `logs/t39b.log`, `results/stage2/t39_ladder.json`; paper Section 5.5 |
| after the V2 goal | **T39 proofs (8 Dec 2026): three known twins proved again by kt** with its own transform: 15898321815·2^333645 ± 1 (100,448 digits), 152748736824915·2^480480 ± 1 (144,654) and 3756801695685·2^666669 ± 1 (200,700); all three certificates confirmed by the separate checker; no fallback. Times are not speed figures (three at once, busy PC): 3,124, 5,810 and 11,822 s with kt's own re-check, 1,795, 3,888 and 7,389 s for the separate one | TESTS.md T39, `logs/t39b.log`, `results/stage2/t39/certs/` |
| after the V2 goal | **T40 (8 Dec 2026): 8 against 4 numbers per thread, whole PC.** 8 lanes faster by 5-9% at 5,000 digits and 3-5% at 10,000; 4 lanes faster by 9-10% at 20,000 (two rounds each). Prediction (8 lanes by 15-45% everywhere) missed. By the fixed rule the default changes at 20,000 digits; held until the rule from T43 is built and tested | TESTS.md T40, `logs/t40.log`, `results/stage2/t40_*.json` |
| after the V2 goal | **T43 (8 Dec 2026): the whole-PC fall at 50,000 digits is cured by 4 numbers per thread; the shared cache is the likeliest cause (a reading after the result).** 12 threads: 8 lanes 0.083 tests/s, 4 lanes 0.283 (3.4x), older chain 0.260 (3.1x); PFGW 0.818. 8 lanes with 2, 3, 4, 6 copies: 0.170, 0.204, 0.237, 0.266. At 100,448 digits the older chain makes 0.039 against 0.013 (PFGW 0.145). Predictions: the sharp one and one more met, one missed in the good direction, one half missed (the fall comes at 12 copies, not at 2-4). `KT_SIMD=avx2` or `--reduce fft` gives a user the gain today | TESTS.md T43, `logs/t43.log`, `results/stage2/t43_cliff.json` |
| after the V2 goal | **T45 (8 Dec 2026): squarings of K·2^m − 1 on the graphics card, timing trial: go.** Exact transform with two 31-bit primes in OpenCL, batches of numbers, checked against GMP bit for bit at all 15 settings. Best batches: 0.389, 1.70 and 3.46 µs per squaring per number at 10,000, 50,000 and 100,448 digits: 77.4, 3.54 and 0.866 tests/s against yardsticks of 18.9, 0.818 and 0.145 (4.1, 4.3, 6.0 times; twice at the two larger sizes was the go mark). Card 197 to 200 W; 1.3 to 2.0 times the processor's work per joule (card and processor draw only). Squaring loop only: no Gerbicz check, no full test. A slower 12-second figure at some settings did not come back in later runs; source not identified | TESTS.md T45, `logs/t45.log`, `generator/kt-gpu-spike` |
| after the V2 goal | **T46 (8 Dec 2026): yardstick for the second form.** ctwin's Cyclo (Gallot, MIT, commit 6960510, built unchanged, outside the repository) on the same card: 3.0 tests/s of the +1 member at n = 13 (72,400 digits) and 0.94 at n = 14, against 1.21 and 0.204 tests/s for the trial program's K·2^m − 1 loop at the same bits: 2.5 and 4.6 times (the second with an untuned layout on our side); sharp prediction (at least twice) met. Same cost per word and prime in both programs (55 and 53 ps); the second form needs 2.7 times fewer. Verdicts of Cyclo and PFGW agree; both members of the known twin b = 691595760 are probable primes by PFGW | TESTS.md T46, `logs/t46.log` |
| after the V2 goal | **T47 (8 to 9 Dec 2026): a rule that picks lanes and test threads from a four-second trial under load.** Built behind `--load-trial on`. It took 8 lanes on 12 threads at 5,000 and 10,000 digits, 4 on 12 at 20,000, 4 on 6 at 50,000 and 100,448: each time the best forced setting. Against the default: 0.97, 0.97, 1.08, 3.9 and 4.0 times. Best processor setting at 100,448 digits: 0.058 tests/s (4 lanes on 6 threads). Pass mark met. Sharp prediction missed at three sizes (the trial's 4 s in a 3-minute run at the two small sizes; a run 13.5% slower than the same setting forced at 100,448, cause unknown), so by the rule fixed beforehand it is not yet the default. Predictions 1, 4, 5 each missed at 50,000 digits (6 threads, not 12). | TESTS.md T47; `results/stage2/t47_*.json` | not yet in the paper |
| after the V2 goal | **T48 (9 Dec 2026): forced against rule, three runs each, at 100,448 digits.** Forced runs 0.0431, 0.0512, 0.0553 tests/s (28% apart); rule 0.0554, 0.0553, 0.0586 (6% apart). By the registered decision the rule is now the default of `kt hunt`. The PC was in light use a couple of times, so the 28% is an upper bound. | TESTS.md T48; `results/stage2/t48_summary.json` | measured; public texts not yet brought up |

## Estimates (to be replaced by measurements)

10,000-digit twin, whole PC, expected time per twin:

| Setup | Estimate | Status |
|---|---|---|
| GMP + special reduction, sieve to 2^40 | 14 h | measured parts (test time, sieve speed, throughput) |
| + own FFT squaring with rustfft | about 10 h | scaled from the measured 1.41x per test (T16); not a full search |
| + fast step pipeline and Montgomery reduction (plan 2C done) | 5.6 h | model of T13 with measured parts (T18): test time, sieve rate, 4.77 effective threads |
| + own transform, vertical layout (T33): **measured, see the results table** (2.21x at 10,000 digits) | about 1.6x on the whole PC from the transform alone | estimate from the T32 spike (transform stages 32.5 → 15.3 µs per thread on 12 threads, of a 43.9 µs step); rounding, carry and wrap-around recovery not yet built or measured. gwnum's whole-PC rate (T27) is 2.1x the present one |
| own transform and checked chains, model of T34 from measured parts, CPU sieve to 2^40 | 3.3 h (3 twins: 9.9 h) | T34; replaces the row below. **T35 measured it: 3.32 h expected per twin at the measured 18.16 tests/s; 3 twins in 8.33 h (0.81 of the expected tests)** |
| own transform and checked chains as measured (T33, T31: 18.6 −1 tests/s) | about 2.5-4 h | estimate, not a search: the 5.6 h model's test part scaled by the measured rates (8.24 → 18.6 tests/s) gives 2.5 h; the sieve part does not scale and the best sieve depth moves, hence the range. T34 fixes the rate, T35 measures it |
| + GPU sieve at 1-4·10^9 primes/s, depth 2^46-2^48 | 2.5-2.7 h (1.24-1.35x) | T34's model with the estimated GPU rate |
| + GPU sieve to about 2^50 (older row) | 1.35x on the row above | estimate from `research/stage2_novel_ideas.md`, made before the own transform; with tests 2.2x cheaper a deep sieve pays less, so to be re-estimated (T23-T26) |
| + batched GPU tests | under 1 h | estimate, unverified |

## The paper of 8 Dec 2026, and what the final version still needs

On 8 Dec 2026 the paper, its summary and the README were written again from the records for the software alone
(the split), and audited by a separate reviewer before they went out. It is a working version: version 2 of the
program is not finished. The exports of the first release's paper were removed (only the newest paper is kept);
no new export was made, and `software/paper_export.py` needs `python-docx`, which `requirements.txt` does not
list.

Where the points P1-P13 of the roadmap (`docs/superpowers/plans/2026-12-07-v2-roadmap.md`, §6) went:

- **Moved with the best-k research:** P1 ("exact"), P2 ("every k scored"), P3 (Figure 1), P9 (class groups),
  P12 (ceiling for C2), P13 (where the twin prime question stands).
- **Done in this paper:** P4 (checked chains: Sections 2.3, 3.5, 4.8, 5.7), P6 (T34 and T35: Sections 5.2, 6),
  P8 (PRST and PFGW: Section 5.4), P11 (the count as a named working assumption: Section 2.4).
- **Done as far as the records allow:** P5 (Section 5.3 says the result rests on one size and one table k; T36
  was not run), P7 (Section 9 lists each source with how far it was read; several primary papers are still
  unread and are marked so).
- **Open, the author's decisions:** P10 (name on the paper, statement on AI assistance, DOI). Until the statement is decided, the paper's two sentences that say the code review was made by an AI model in a separate session (Sections 5.7 and 7.1) stay as they are: they describe how the review was done, and without them a reader would take it for a review by a person. They are to be settled together with the statement.

Figures: the paper uses `s2_test_time.png`, `paper_simd_levels.png`, `s2_tests_per_twin.png`, `s2_threads.png`,
`s2_table_k.png` and `paper_final_5000.png`. Not used by it and kept in `report/figures/`:
`paper_speed_ladder.png`, `s2c_speedup.png` and `stage2_cost_estimate.png` (they predate the own transform).
The final paper should get a ladder figure that includes `vfft`, and one for the sizes above 20,000 digits.

The table below is the state of 7 Dec 2026, kept for the record; the paragraphs above replace its status
column where they differ.

| Paper part | What it needs | Status |
|---|---|---|
| §1, one sentence on where the twin prime question stands (P13) | open and cite the Polymath8b research paper | not done; notes in `research/prior_work.md` |
| §2, which form of Bateman–Horn the predictions rest on (P11) | text; the Stage 2 count as a named working assumption | wording drafted in the roadmap; notes in `research/prior_work.md`, LOG.md 7 Dec |
| §2.4 "exact" (P1), §3.1 "every k scored" (P2), Figure 1 "lower bounds" (P3) | text; P1 also needs a bound for the product beyond 10^8 | not done |
| §2 or §3, a ceiling for C2 under GRH (P12) | optional T38, to be pre-registered; the two sources opened first | not run |
| §4, own transform | T32, T33 | measured |
| §4.9, checked chains (P4) | T31, the review row above | measured; text to write, with the missed predictions and what stays uncovered |
| §4, power limit and threads | T28, T29 | measured (the PC holds 65 W; the limit stays, by the author's decision) |
| §5.3, table k against random k (P5) | say it rests on one size; optional T36 | not run |
| §6 results and §6.4 (P6) | T34 re-calibration, T35 10,000-digit hunt (3 twins, `--exact-digits`, a time cap fixed beforehand) | T34 measured (12 twins at 1,000-5,000 digits); **T35 measured (8 Dec 2026): 3 proven twins of exactly 10,000 digits, every prediction met** |
| comparison with PRST and PFGW (P8) | T27 (before the own transform) and T27b (after it, same method, same evening for all three) | measured; use T27b's table, with T27 as the "before" |
| GPU sieve | Phase 2, T23-T26 | not started |
| references (P7) | open and cite the primary papers | not done |
| class groups with `bnfcertify` (P9) | optional T37 | not run |
| figures | the speed ladder (`paper_speed_ladder.png`) and the cost estimate (`stage2_cost_estimate.png`) predate T33 and T31; new figure for the checked chains if wanted | to redo after T35 |
| author name, AI-assistance statement, DOI (P10) | the author's decisions | open |
| export | `paper_export.py 2` | after the text |

## Open ideas and requests

The current list of ideas, each with its expected gain and status, is in `research/stage2_novel_ideas.md`
("Ideas after T27b and T34"). Requests of the author of 8 Dec 2026: an optional graphical front end; when the
work is complete, a full rewrite of the paper from the new material, audited by a separate reviewer before
release; the repository to hold only the newest version of the paper and to be up to date throughout.

Decided by the author on 8 Dec 2026 and not yet built: the front end's design is approved
(`docs/superpowers/specs/2026-12-08-kt-gui-design.md`), with a random seed per new hunt on the page; `kt hunt`
gets an extra option to go on in the next K range, and the single primes of a hunt are saved to a file
(`docs/superpowers/specs/2026-12-08-next-range-and-primes-file-design.md`). T39, T40, T43, T45, T46 and T47 are measured (rows above). T48 is measured and the rule is the default. T49's short trials on the card (9 Dec 2026) kept two changes, the transform's inner part in the card's local memory and three primes at half the length, and dropped cheaper butterflies; together 1.5 times the squaring speed of T45 (1.33 tests/s stood for at 100,448 digits), whole tests followed in T50. T50 (9 Dec 2026): whole checked Fermat tests on the card, both variants, agree with the processor's in every verdict (1,791 candidates) and with GMP in 24 residues, no failed check in 4,776 tests; whole tests per second 106.5 / 4.55 / 1.18 with three primes and 101.8 / 4.00 / 0.97 with two at 10,000 / 50,000 / 100,448 digits; by the rule fixed before the run the card path is built on two primes (TESTS.md T49, T50). T51 (9 Dec 2026): the rebuild with carries joined to the last inverse pass and the fold joined to the next forward pass, together, make the two-prime squaring 11 to 15% faster (squarings alone stand for 129 / 4.69 / 1.13 tests/s); kept for the build; whole tests with the joins not yet run (TESTS.md T51). The card path, part 1, is built in `kt` (9 Dec 2026): device interface, crate `kt-gpu`, whole checked test of a batch on the card, `kt devices`, `kt selftest --device gpu`, `kt bench --device gpu`; 156 tests, build machines without OpenCL pass; a wrong K in a lane is not caught by the Gerbicz check alone and has its own guard (LOG.md); part 2 (9 Dec 2026): `kt hunt record --device gpu` hunts on the card with overlapped stages; same seed gives the same record on both devices at 5,000 and 10,000 digits, stop on one and resume on the other; 186 tests; T52 (9 Dec 2026): hunts on the card make 122.5, 4.57 and 1.10 tests/s at 9,999, 50,000 and 100,448 digits with no failed check in 334,353 tests, and the 10,000-digit hunt found and proved the twin 903674398635·2^33176 ± 1 (9,999 digits) in 46.7 minutes, proved again by GMP and PFGW; sizes above about 103,500 digits on the card are part 3; T53 (9 Dec 2026): with 13 stages in local memory and a second outer pass the card squares correctly (equal to GMP) at 200,700, 388,342 and 500,000 digits in 5.69, 13.77 and 28.28 microseconds per squaring per number (0.264, 0.056 and 0.021 tests/s from squarings alone); one outer pass of radix 32 or 64 is slow; the step from length 2^16 to 2^17 costs 2.42 times, above the 2.3 predicted, a miss that seven other splits did not mend; T54 (10 Dec 2026): hunts on the card at 200,700, 388,342 and 500,000 digits make 0.260, 0.0555 and 0.0212 tests/s with no failed check in 384 tests; PFGW agrees on six candidates and takes 170, 503 and 870 s per test with six copies at once (the card 7.4, 4.7 and 3.1 times six such copies, not PFGW's best setting); the two larger hunts were at first refused by a rule tying the checked order to the processor's vector chain, since removed for card hunts; the card's lead shrinks with size. Next, in this order: the card path (short trials of several ways first, longer tests only for the best few); before that came T48, which decided whether the rule for lanes and threads
becomes the default; the longer table (T44), which is only worth its rows with that rule; the card path for K·2^m ∓ 1 in `kt` (T45's rule said go; design document first);
then the second mode for b^(2^n) − b^(2^(n−1)) ± 1, with a processor and a card back end. For the paper: the list of the largest known twins was read from the Prime Pages
on 8 Dec 2026 (`research/prior_work.md`); the smallest twin on that list has 71,298 digits.

### Novelty check of four candidates (12 Dec 2026)

A separate agent searched the literature and existing programs; searches, sources and safe wordings are in
`research/prior_work.md` (last section). The paper may claim no more than this:

| Candidate | Verdict | What the paper must say |
|---|---|---|
| A. Three-term reduction on the card for `roof`, `gm-norm`, `em-norm` | close relatives exist | The norms are searched by others through a binomial modulus (LLR: 2^(2p) + 1 with a weighted transform, which gives both norms of a p from one chain; the Eisenstein norms through 3^(3p) + 1). Folding by a sparse polynomial is Solinas's, at cryptographic sizes. No card program for these forms was found, nor one reducing by the trinomial at large sizes. Our method does not get the companion norm for free. |
| B. Digits in a Gaussian or Eisenstein base for the spiral norms | close relatives exist | With a real base the rings are those of Genefer and Cyclo. Nothing with a non-real base was found. Crandall and Fagin's paper (right-angle convolution) could not be read in full: read it before any claim. |
| C. One candidate per SIMD lane for transform-based tests | close relatives exist | The layout is known from multi-buffer RSA and AVX-ECM (to about 4,100 bits, without transforms). No prime-search program doing it with transforms at large sizes was found. |
| D. Table of twin constants of k·n² ± 1 over k | not found in this search | "To our knowledge", with the limits of the search stated. |

Not covered by the search: the mersenneforum; the full texts of four papers whose pages refused the fetch; how
gwnum and PRST vectorise.

## Kinds of prime, 10 to 11 Dec 2026 (versions 0.3.0 to 0.6.0)

Facts from `CHANGELOG.md`, `TESTS.md`, `LOG.md`, `research/spiral_cm_proof.md`, `research/stage2_novel_ideas.md`,
`research/sieve_techniques.md` and `research/card_all_kinds_design.md`.

- **Kinds.** Nine kinds of K·2^m ± 1 in 0.3.0; sixteen in three families in 0.4.0 (adding the powers of a base b
  and the sums of a few powers of 2 or 3); twenty in four families in 0.5.0 (adding the spirals on the square and
  triangular grids: `gspiral`, `gspiral-mirror`, `gmult`, `espiral`). Every find is proved and gets a
  certificate.
- **Proofs beyond the N ∓ 1 chains of the first family:** Morrison's N + 1 test (the −1 numbers of the
  cyclotomic kinds), and for the spiral kinds a point of large known order on an elliptic curve with complex
  multiplication (the Goldwasser–Kilian criterion; certificate format `kt-cm-cert-1`). The spiral proof cannot be
  made on a few lines of the grid; probable primes there are recorded as "not proved" and are not finds.
- **An independent checker for every certificate format:** `software/recheck_cert.py` reads all five formats
  with code of its own; the spiral certificates were also checked against a separate prototype.
- **Tests:** T56 done (10 Dec 2026: the nine kinds of K·2^m ± 1 against their proofs, the checker and PFGW, on
  processor and card; every find proved and confirmed; 8 of 8 predictions held; 54 finds). T57 done (11 Dec 2026:
  the eleven newer kinds, processor only; 7 of 8 predictions held; 201 finds, 212 members, every one proved, both
  checkers accepting every certificate; counts equal to gmpy2's over every candidate in all 16 ranges; 62 known
  primes proved; the failed prediction was `kt prove --kind gfermat --b 3` not refused). Both are correctness tests,
  all short; no time from them is used. 63 spiral finds of T57 have no independent prover on this PC (PFGW and gmpy2
  gave probable-prime verdicts only). Last registered test number: T60 (T58, T59 and T60 registered and not run).
- **Releases:** 0.3.0, 0.4.0, 0.5.0 and 0.6.0 (11 Dec 2026) and 0.7.0 (12 Dec 2026) published on GitHub as
  pre-releases. 0.8.0 in preparation (all in `v2` on 12 Dec 2026 unless marked): the card for the sparse and spiral kinds; paths
  made for the form of `roof`, `gm-norm`, `em-norm`, `gspiral`, `gspiral-mirror` and `espiral`; the card's check
  made a true check at every size; sieve depth by cost; the proof re-check on threads; `--device auto` by a measured
  comparison for the eleven newer kinds (independently reviewed, faults fixed); the card's check and trial on the
  path the hunt's tests take; a start-up timing bounded at any size (a test's time estimated from part of it above
  2 s). None of these is timed in a recorded test; T58 and T59 are
  registered and not run, T60 (the proof's time) too.
- **0.7.0 (facts):**
  - The card runs the Fermat tests of `cyclo-minus` and of both numbers of `cyclo` (a third fold of the base path:
    b^(2^n) = b^(2^(n−1)) + 1 modulo the −1 number), n = 11 to 23, b below 2^31 except b = 3 at every n, b = 4 from n = 19 and
    b = 5 at n = 23. Two primes up to 49,009,372 (n = 11) down to 3,063,074 (n = 19), three above. Fold, bound and
    limits recomputed by an independent review; whole tests compared with GMP at n = 11 to 13 only. Not timed in a
    recorded test. A trial hunt (unregistered) found and proved three primes of `cyclo-minus` at n = 11, the largest
    61932^2048 − 61932^1024 − 1 (9,814 digits).
  - A general exact card test of any odd N (Montgomery on three primes, checked power with a base per number) is
    in the code and used by no hunt: bound proved, compared with GMP in whole tests to 13,395 digits and first steps
    at about a million digits, reviewed independently. Not timed in a recorded test.
  - Corrected from 0.6.0: the line that said the base kinds run on the processor only; the −1 number's check counts
    missing from `cyclo` records; a card error on a −1 test stopping the hunt.
- **0.6.0 (facts):**
  - The card runs the first-number Fermat tests of `gfermat`, `cyclo-plus` and `cyclo` at n = 11 to 23 for b below
    2^31: two primes (n up to 19, up to a proved limit per n) or three primes, under the Gerbicz check, a failed
    check going to the processor. The bounds are proofs by integer arithmetic. Whole tests on the card have been
    compared with GMP only up to n = 16; above that only short pieces (first steps; the hardest starting values at
    every n to 23). A whole test at n = 20 was stopped unfinished. No whole test above n = 16 has finished.
  - Sieves of the eleven newer kinds: only the primes that can divide the numbers, Montgomery arithmetic, depth to
    2^62 in bounded memory (about 150 MB shared plus 8 MB per thread), numbers with an algebraic factor removed
    before the sieve, square-root searches that cannot loop. The sieve keeps exactly the candidates the old one kept,
    apart from the algebraic-factor numbers; checked bit for bit against the old routine, not timed.
  - Not done in 0.6.0: the card for `cyclo-minus`, the −1 number of `cyclo` (done in 0.7.0), the sparse and spiral
    kinds (designed in `research/card_all_kinds_design.md`, costs are estimates); larger sizes untested.
- **In the paper:** Section 5.10 (added 11 Dec 2026, with Sections 7.1 and 7.2 and a note in the abstract and
  Section 1 brought into line), and a paragraph in `paper/summary.md`. The paper's own text stops at T46 otherwise;
  T47 to T55 (the rule for lanes and threads, the card path for K·2^m ± 1, the table to 500,000 digits) are in
  `TESTS.md` and `LOG.md` and not in the paper yet.
- **What a paper would still need measured (a recorded test, with a prediction written first):**
  - the speed of the eleven kinds added in 0.4.0 and 0.5.0 on the processor (T57 timed none);
  - the card's test for the powers of a base: its rate, against the processor and against a yardstick (Cyclo for
    `cyclo-plus` and `cyclo`, T46), the choice of two or three primes, the batch, and a whole test above n = 16
    (n = 20 needs about 6.2 million steps);
  - the new sieves: the gain over the old ones at each depth (a unit test checks equality, none timed them);
  - the cost of the spiral proof (about forty tests of the same size in short trials; not yet measured in a recorded
    test);
  - a checked rule for how often the spiral numbers are prime (`kt estimate` gives none);
  - a second proof program for the spiral finds, or a statement that none is available;
  - any of these kinds at large sizes (T57's hunts reach 5,248 digits, one proof 36,725 digits);
  - the card for the kinds that still run on the processor only, once built.
- **Small points:** the 0.6.0 CHANGELOG says "a few of the smallest b" go to the processor; the user guide names
  them (b = 4 at n = 23 for `gfermat`; b = 3 from n = 12 and b = 4 from n = 19 for `cyclo-plus` and `cyclo`).

## Rules for the paper and GitHub

- Only measured results are reported as results; estimates are labelled.
- The repository holds one version of the paper, the newest (the author, 8 Dec 2026). The first release's exports were removed on 8 Dec 2026 with the split. The paper is audited by a separate reviewer before release.
- The same holds for all the writing on GitHub (the author, 8 Dec 2026: "the whole GitHub writing will need updating and fully rewritten and audited with an agent. Same with the paper"): at the V2 release the README, the instructions for getting and using the program, the summaries and every other text a visitor reads are rewritten from the records, not patched, and audited by a separate reviewer against the records before they go out.
- Statements are marked proven, exact or conditional (on GRH or RH).
- No comparison with the author's earlier projects.
- Outside programs (PRST, PFGW, LLR) are yardsticks only: their timings and verdicts are reported as a comparison
  (T27); no result of the project comes from them.
