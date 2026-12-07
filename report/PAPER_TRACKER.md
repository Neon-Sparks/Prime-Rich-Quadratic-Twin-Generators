# Paper and GitHub tracker

This file tracks the whole project for the final paper and the GitHub release (the author creates the repository).
Every stage adds its results here, with where the evidence lives. Keep it current after every milestone.

## Planned paper outline

1. **The question.** Twin primes from kn² − 1, kn² + 1: which squarefree k gives the most twins (the constant C2(k)),
   and how fast can large twins of this family be found and proven?
2. **Mathematics.** Local counts, the constants C2, C(P), C(Q), and why squarefree k only.
   - Exact values (conditional on GRH) and proven intervals (conditional on RH).
   - Proofs of large twins: Proth (+1) and LLR with the Rödseth start (−1).
   - Spec section 3.
3. **Stage 1: best k for 1-75 digits.** Methods (every k / forced / sweep), the table, checks (counts, z-scores),
   squarefree proofs.
4. **Stage 2: the generator.**
   - Record mode K·2^m ± 1 and family mode k·c²·4^e.
   - Sieve, proofs, certificates and the independent checker.
   - Speed work: special-form reduction, own FFT squaring, GPU.
5. **Testing the methods.**
   - Calibration: tests per twin against the model, throughput.
   - Table k against random k: the table k gives more twins per range, while a deep sieve evens out the time per twin.
   - Each speed-up measured against the same baseline.
6. **Results.** Largest proven twins found, timing ladder (measured, not estimated).
7. **Reproducibility.** Commands, seeds, records, certificates, and how to re-check them.

## Results so far, and where the evidence is

| Stage | Result | Evidence |
|---|---|---|
| 1 | Best squarefree k for 1-75 digits, C2 from 1.67 (k = 3, 1 digit) to 27.07 (75 digits) | `results/kt_record.md`, `results/kt_record.json`, TESTS.md T1-T7, `report/figures/kt_*.png` |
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

## Estimates (to be replaced by measurements)

10,000-digit twin, whole PC, expected time per twin:

| Setup | Estimate | Status |
|---|---|---|
| GMP + special reduction, sieve to 2^40 | 14 h | measured parts (test time, sieve speed, throughput) |
| + own FFT squaring with rustfft | about 10 h | scaled from the measured 1.41x per test (T16); not a full search |
| + fast step pipeline and Montgomery reduction (plan 2C done) | 5.6 h | model of T13 with measured parts (T18): test time, sieve rate, 4.77 effective threads |
| + own AVX-512 transform or vertical SIMD | not pursued yet | AVX-512 has AVX2's peak on this CPU (measured) |
| + GPU sieve to about 2^50 | about 4 h | estimate: 1.35x at 10k from `research/stage2_novel_ideas.md` |
| + batched GPU tests | under 1 h | estimate, unverified |

## Rules for the paper and GitHub

- Only measured results are reported as results; estimates are labelled.
- Statements are marked proven, exact or conditional (on GRH or RH).
- No comparison with the author's earlier projects.
- Outside programs (PRST, LLR) are yardsticks only.
