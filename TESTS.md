# Tests

Format: each test is written here before it runs. Each entry has:

- **Name**
- **What it checks**
- **Pass mark**
- **Prediction** (written before the test runs)
- **Result** (filled in after the test runs)

## T1 to T7: the best-k research (moved)

Tests T1 to T7 belong to the research on the best multipliers k for kn² − 1, kn² + 1. On 8 Dec 2026 that
research moved to its own repository, <https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2>, and the seven
entries moved with it, word for word (its `TESTS.md`). The numbering here goes on from T8, so that references
to test numbers in the logs and the records stay valid. Of that research this repository keeps one file,
`results/kt_record.json`, the table of the best k, which `kt hunt family --k table:D` reads.

## T8: Rust workspace and prime generator (`generator/kt-core/src/primes.rs`)

- **Name:** T8, Rust workspace and prime generator. Written 6 Dec 2026 before it runs.
- **What it checks:** the new Cargo workspace (`generator/`, GNU toolchain) builds, and `primes_in(lo, hi)` and
  `PrimeChunks` (segmented sieve with a cached base-prime list) return exactly the primes in [lo, hi). Tests:
  `pi_small` (pi(10^6) = 78,498 and pi(10^7) = 664,579), `pi_1e9` (50,847,534; release-only, `#[ignore]`),
  `window_high` (primes in [10^12, 10^12 + 10^5) equal a plain trial-division list) and `chunks_cover_exactly`
  (concatenated chunks over [2, 10^7) equal `primes_in(2, 10^7)`).
- **Pass mark:** all four tests pass (`cargo test -p kt-core`, and `cargo test -p kt-core --release -- --ignored`
  for `pi_1e9`).
- **Prediction:** pi(10^10) = 455,052,511 counted by chunks in under 60 s in release mode.
- **Result:** PASS. `cargo test -p kt-core`: pi_small, window_high and chunks_cover_exactly pass; `cargo test -p kt-core
  --release -- --ignored`: pi_1e9 = 50,847,534 passes. Prediction held: pi(10^10) = 455,052,511 counted by chunks in 19.7 s
  (release, one thread; the limit was 60 s).

## T9: modular helpers and family sizing (`generator/kt-core/src/modp.rs`, `family.rs`)

- **Name:** T9, modular helpers and family sizing. Written 6 Dec 2026 before it runs.
- **What it checks:** `mulmod`, `powmod`, `inv`, `jacobi_u64` and `sqrt_mod` (u64, u128 products), and the form
  K·2^m + 1 with K odd. Tests: `modp_bruteforce` (every a, b mod every prime p < 2000 against direct arithmetic;
  `sqrt_mod` gives a root exactly when a is a residue; `inv` exact), `jacobi_matches_rug` (10^5 pseudo-random pairs
  against `rug::Integer::jacobi`), `normalise_moves_twos` (k = 78, c = 3, e = 10: 78·9·4^10 gives K = 351, m = 21;
  K = 0 is an error), `sizing_hits_digits` (`record_sizing` for K = 2^40 − 1 and `family_sizing` for the 75-digit
  table k 123855671276278066554544823899057063002241892472342621829675578605252415870 give K·2^m + 1 with exactly
  1,000, 5,000 and 10,000 digits, checked by exact decimal conversion) and `refuses_k_not_below_2m`
  (`check_proth_range` is an error unless K odd, K >= 1 and K < 2^m).
- **Pass mark:** all five tests pass (`cargo test -p kt-core`).
- **Prediction:** all sizings hit the target digit count exactly, because K·2^m grows by a factor 4 per step of
  m by 2 (or e by 1), which is below 10, so no digit count is skipped.
- **Result:** PASS. `cargo test -p kt-core`: modp_bruteforce, jacobi_matches_rug, normalise_moves_twos, sizing_hits_digits and
  refuses_k_not_below_2m pass, warning-free. Prediction held: record and family sizing hit 1,000, 5,000 and 10,000 digits
  exactly (exact decimal conversion), and the smaller even m was chosen where two qualify.

## T10: sieve exactness (`generator/kt-core/src/sieve.rs`)

- **Name:** T10, sieve exactness. Written 6 Dec 2026 before it runs.
- **What it checks:** `RecordSieve` (odd K in [k_lo, k_hi), fixed m; per prime p removes K ≡ ±2^(−m) mod p) and
  `FamilySieve` (c in [c_lo, c_hi), fixed k and e; per prime p ∤ 2k with s = (k·4^e)^(−1) mod p removes c ≡ ±√s and
  c ≡ ±√(−s); nothing for p | k) remove exactly the candidates whose pair (N − 1, N + 1) has a prime factor
  3 <= p < B. Tests: `sieve_matches_trial_division` (record mode with m = 64, 200, 1000 over the first 10^5 odd K;
  family mode with k = 3, 78, 9030 and the 20-digit table k 28223278691360029662, e = 40 and 300, c in [1, 10^5);
  sieve to B = 10^5; the reference removes a candidate when gcd(P·Q, product of the primes 3..B) > 1, computed with
  rug), `threads_do_not_change_survivors` (1, 4 and 12 threads give the same survivors and removed counts),
  `stages_equal_single_pass` (to 10^4 then 10^6 equals 10^6 at once), `checkpoint_round_trip` (save, load, equal
  state, and both copies continue to the same survivors; a damaged file is refused), `refuses_p_not_below_n`
  (sieving to B >= K_min·2^m − 1 is an error), and `large_prime_sqrt_inv` (`sqrt_mod` and `inv` spot checks for primes
  near 2^33, 2^40 and 2^61, including p ≡ 1 mod 2^20 and beyond).
- **Pass mark:** survivors equal trial division exactly in every case, and all the other tests pass
  (`cargo test -p kt-core`).
- **Prediction:** speed of order 10^7 primes per second per thread for p near 10^9, measured and logged (release,
  `cargo test -p kt-core --release -- --ignored sieve_speed --nocapture`), with the speed near 10^11 also logged.
- **Result:** PASS. `cargo test -p kt-core`: sieve_matches_trial_division (3 record m and 8 family (k, e) cases, survivors
  and removed counts identical to the rug gcd reference), threads_do_not_change_survivors, stages_equal_single_pass,
  checkpoint_round_trip, refuses_p_not_below_n, large_prime_sqrt_inv and mont_sqrt_small_primes (Montgomery square
  root for every residue mod every prime 3..3000) pass, warning-free. Three hand-made faults (one record root dropped;
  +1 family side given the −1 roots; wrong exponent in the p ≡ 3 mod 4 family root) each made the exactness test fail.
  Prediction: held for record mode (9.2·10^6 primes/s per thread near 10^9, 8.5·10^6 near 10^11, m = 33,218), missed
  by a factor of about 4 in family mode (2.4·10^6 near 10^9, 2.0·10^6 near 10^11; 20-digit k, e = 16,000). Prime
  generation alone runs at 2.3-3.0·10^7 primes/s.
- **Review addition (6 Dec 2026):** `sieve_matches_trial_division` now also covers offset ranges: record K in
  [10^6, 1.2·10^6) (even start, m = 200), [10^6 + 1, 1.2·10^6) (odd start, m = 1000), [2^39, 2^39 + 2·10^5) (m = 64) and
  [2^39 + 1, 2^39 + 2·10^5 + 1) (m = 200); family c in [50,001, 150,000) for k = 78 and the 20-digit k, e = 40 and 300.
  The reference primorial is built with rug's `next_prime`. PASS, exact in all 19 cases; a wrong start offset (record
  or family) now makes the test fail, which the k_lo = c_lo = 1 cases alone could not show.

## T11: tests, proofs and the independent checker (`generator/kt-core/src/proof.rs`, `software/recheck_cert.py`)

- **Name:** T11, tests, proofs and the independent checker. Written 6 Dec 2026 before it runs.
- **What it checks:** `proth` (Q = K·2^m + 1; a = smallest integer >= 3 with Jacobi (a/Q) = −1; Q prime iff
  a^((Q−1)/2) ≡ −1 mod Q) and `llr` (P = K·2^m − 1, m >= 2; x = smallest integer >= 3 with ((x−2)/P) = 1 and
  ((x+2)/P) = −1; u₀ = V_K(x, 1) by a Lucas ladder, u ← u² − 2, P prime iff u_{m−2} ≡ 0), the certificate text
  format kt-cert-1 and `verify_certificate`, and the independent gmpy2 checker. Rust tests (`cargo test -p kt-core`):
  `proth_matches_bpsw` and `llr_matches_bpsw` (every odd K < 2^12 with m ∈ {12, 14, 16} against GMP
  `is_probably_prime(30)`), `llr_matches_bpsw_3_divides_k` (K ≡ 0 mod 3, K < 2^16, m ∈ {16, 18, 20}),
  `small_m_matches_bpsw` (every valid odd K < 2^m for m = 1..11, both tests; LLR refuses m = 1), `known_twins`
  (every pair found by brute force in the same ranges is reported prime on both sides and its certificate verifies),
  `certificate_round_trip` (to_text, from_text, equal, verifies; a changed K, a, x or a K ≥ 2^m fails to verify),
  `refuses_k_not_below_2m` (both tests return an error for K ≥ 2^m or even K). Python tests
  (`python tests/test_recheck.py`): good certificates written by hand from pairs found and checked with gmpy2 in the
  test pass with `OK`; a changed K, a wrong a, a wrong x and K ≥ 2^m each give `FAIL <file>: <reason>` and a non-zero exit.
- **Pass mark:** every Rust and Python test passes: the two tests agree with BPSW on every number tested, every
  twin is reported prime on both sides, every bad certificate is refused with a reason, and every good one is accepted.
- **Prediction:** zero disagreements with BPSW. Timings with GMP (release, one test each, K about 40 bits;
  `cargo test -p kt-core --release -- --ignored timing --nocapture`): about 1 ms at 300 digits, 20 ms at 1,000,
  0.1 s at 2,000, 0.3 s at 3,000, 1 s at 5,000 and 5 s at 10,000 for each kind, the cost growing a little faster than
  the square of the digit count.
- **Result:** PASS. `cargo test -p kt-core` (25 passed, warning-free): proth_matches_bpsw, llr_matches_bpsw,
  llr_matches_bpsw_3_divides_k, small_m_matches_bpsw, known_twins, certificate_round_trip and refuses_k_not_below_2m
  pass with zero disagreements with BPSW; `python tests/test_recheck.py` prints its PASS line (3 good certificates
  OK, K odd at m = 100, 3 | K at m = 64, 11/13 at m = 2; every bad one refused with its reason). Added during the work
  (6 Dec 2026, after a hand-made fault went unseen): `verify_rejects_one_composite_side` (Rust) and the matching Python
  case — a and x meet their Jacobi conditions but one side is composite, so only the Proth power or the LLR chain can
  refuse it; both pass. Hand-made faults each made the tests fail: LLR run for m − 1 steps; the ((x+2)/P) sign
  flipped; a wrong Lucas ladder step; the Proth base allowed with Jacobi +1; the LLR chain or the Proth power dropped
  from `verify_certificate`; and in the checker the a-Jacobi check, the m − 2 count, the matrix entry, the final
  u = 0 check and the power check. Found on the way: without the 3 | P shortcut the x search finds no x for some
  composite P (error, not a wrong answer); 3 | N and 5 | N (N > 5) are now reported composite at once.
  Prediction: zero disagreements held. Timings (release, K = 2^40 − 1, one test each, second of two runs):

  | digits | m | LLR s | Proth s |
  |---|---|---|---|
  | 300 | 954 | 0.0005 | 0.0005 |
  | 1,000 | 3,280 | 0.020 | 0.011 |
  | 2,000 | 6,602 | 0.078 | 0.055 |
  | 3,000 | 9,924 | 0.19 | 0.16 |
  | 5,000 | 16,568 | 0.72 | 0.56 |
  | 10,000 | 33,176 | 4.07 | 3.02 |

  Within a factor 2 of the prediction at every size (300 digits: 0.5 ms against 1 ms; 1,000: 11-20 ms against 20 ms;
  10,000: 3.0-4.1 s against 5 s); the cost grows about as digits^2.3 from 3,000 to 10,000. Proth (GMP `powm`) is
  about 25% faster than the LLR loop (square, subtract 2, `%=`).

## T12: hunt pipeline (`generator/kt-core/src/search.rs`, `generator/kt-cli/src/main.rs`)

- **Name:** T12, hunt pipeline. Written 6 Dec 2026 before it runs.
- **What it checks:** the `kt hunt` pipeline (size the form, sieve in stages, test survivors in a seeded order, LLR on
  the −1 side and Proth on the +1 side only when the −1 side is prime, a certificate for each twin, results JSON,
  checkpoint and resume). Rust tests (`cargo test -p kt-core search`): `tiny_hunt_finds_twin` (record mode, 300 digits,
  K of 40 bits, seed 1, depth 2^20, one twin: the hunt finds it, its certificate file verifies in Rust, and
  `python software/recheck_cert.py <cert>` run from the repo root through `std::process::Command` prints `OK` and
  exits 0); `resume_tests_each_survivor_once` (a hunt stopped after exactly 50 tests and resumed under the same tag
  ends with the same tests (−1 and +1), −1 primes, next index and twins (K, m, position) as an uninterrupted run with
  the same seed; the first session did exactly 50 tests; −1 tests equal the next index, so no survivor was skipped or
  repeated; a resume with another seed under the same tag is refused); `proven_only_with_certificate` (the twin
  11, 13 = 3·2^2 ∓ 1 is accepted, its certificate exists and verifies; a non-twin with a made-up base and x, and a
  twin whose certificate cannot be written, are refused and leave no `.cert` file; in every hunt JSON of the other
  tests each twin has `"status": "proven"` and a certificate file that verifies); `family_hunt_table_k` (`table:3`
  reads k = 462 from `results/kt_record.json`; family mode at 300 digits, depth 2^20, finds a twin whose certificate
  verifies); `auto_depth_rule` (under `auto` the stages start at 2^16 and double, every stage but the last costs at
  most t thread-seconds per removed pair, and the last costs more than t or reached the cap).
- **Pass mark:** every test passes, warning-free, each in seconds; every twin in every JSON is backed by a
  certificate that verifies.
- **Prediction:** all pass. At 300 digits after a sieve to 2^20 the expected −1 tests per twin are
  (ln N/(e^γ ln 2^20))² ≈ (690.8/24.7)² ≈ 780, so each test hunt finds its twin within a few thousand tests (well
  under a second of test time). For `kt hunt record --digits 300` with automatic depth (t ≈ 0.5 ms a test): the sieve
  stops near 2^26-2^27 (thread-seconds per removed pair ≈ B ln²B / (9·10^6 · 1.15 · n) with n ≈ 3.6·10^6 odd K),
  about 460 tests a twin, a twin every fraction of a second on 12 threads.
- **Result:** PASS. `cargo test` (workspace, 30 passed, warning-free; the five T12 tests take 0.9 s together):
  tiny_hunt_finds_twin, resume_tests_each_survivor_once, proven_only_with_certificate, family_hunt_table_k and
  auto_depth_rule pass; `python tests/test_recheck.py` still prints its PASS line. Seen to fail first (stubs), and
  two hand-made faults each made a test fail: resuming one position late (resume test) and accepting a certificate
  without `verify_certificate` (proven test). Prediction held: `kt hunt record --digits 300 --twins 10` (12 threads)
  chose depth 2^27 with t = 0.53 ms, expected 427 tests a twin, and found 10 proven twins in 5,950 −1 tests
  (0.82 s); every certificate re-checks OK with `recheck_cert.py`.
  Fix round (6 Dec 2026, after review): the stop rule now compares the cost with t·f, f = min(1, N_needed/S)
  (N_needed = twins wanted × E(B), or X·threads/t for a time cap X with no twin target, else f = 1).
  `auto_depth_rule` now checks f at every stage and that one twin sieves no deeper than 20 twins or than f = 1, and a
  short time budget no deeper than f = 1; new `family_range_checks_largest_odd_c` (k = 1, 5 digits: c in [1, 131) holds
  c = 129 with K = 129² >= 2^14 and is refused, though the first and last c pass) failed before the fix and passes
  after. `cargo test` 31 passed, warning-free; `python tests/test_recheck.py` PASS. `kt hunt record --digits 2000
  --twins 1` (12 threads): before, depth 2^38, 163-177 s of sieving; after, depth 2^34, 15 s of sieving, twin at
  test 9,634 (expected 12,029) after 157 s of tests.

## T12b: special-form reduction (`generator/kt-core/src/proof.rs`, `kt time` / `kt test` / `kt hunt --reduce`)

- **Name:** T12b, special-form reduction. Written 6 Dec 2026 before it runs.
- **What it checks:** the reduction mod N = K·2^m ∓ 1 that uses K·2^m ≡ ±1 (x = hi·2^m + lo, hi = q·K + s, so
  x ≡ lo + s·2^m ± q; repeated, then one conditional subtraction) gives the exact least residue in [0, N), and the
  Proth and LLR tests built on it (LLR: u ← u² − 2 with the special reduction; Proth: a^K mod Q, then m − 1 special
  squarings) give the same verdicts as before. Rust tests (`cargo test -p kt-core`): `special_reduction_matches_generic`
  (seeded random x < N² and x = 0, N − 1, (N − 1)² for K ∈ {1, 3, 5, a 40-bit, a 64-bit and a 150-bit odd K}, m ∈ {2, 3,
  5, 64, 200, 1,000, 1,500} where K < 2^m, both signs, against `x mod N`); `proth_matches_bpsw`, `llr_matches_bpsw`,
  `llr_matches_bpsw_3_divides_k`, `small_m_matches_bpsw` and `known_twins` run on both reductions (special and
  generic). `verify_certificate` keeps the generic path; certificates and `recheck_cert.py` do not change. The hunt
  JSON stores `reduce` in its settings, and resuming a tag with another value is refused.
- **Pass mark:** every test passes, warning-free; zero differences between the reductions and zero disagreements
  with BPSW.
- **Prediction:** same verdicts as the generic reduction everywhere. Timing (release, K = 2^40 − 1, one test each,
  `cargo test -p kt-core --release -- --ignored timing --nocapture`): LLR at 10,000 digits 1.0-1.3 s with the
  special reduction (4.07 s generic in T11), and a gain of about 2.5-3.5× from 3,000 digits up.
- **Result:** PASS. `cargo test` (workspace, 32 passed, warning-free) and `python tests/test_recheck.py` (PASS line).
  `special_reduction_matches_generic` checks 18,972 values (31 forms × both signs × 306 values; corrected from "30 forms, 18,360" after the task review) with zero
  differences from `x mod N`; the five BPSW tests run on both reductions with zero disagreements;
  `resume_tests_each_survivor_once` now also checks that the record stores `"reduce": "special"`, that resuming
  the tag with `--reduce generic` is refused (`reduce: stored "special", asked "generic"`), and that a generic hunt
  with the same seed gives the same tests, −1 primes and twins. Seen to fail first: the stub reduction (no change)
  failed every test; the first loop condition (a pass while x >= K·2^m) never ended on the +1 side for
  x = K·2^m = N − 1 (−1 + N = x again), caught by the x = N − 1 case, and the loop now runs only while
  x >= K·2^m + 1. Hand-made faults each made tests fail: no addition of N after a negative +1 pass; no final
  subtraction; −q instead of +q on the −1 side. Timings (release, K = 2^40 − 1, one test each, second of two runs;
  the same verdicts from both reductions at every size):

  | digits | m | LLR generic s | LLR special s | Proth generic s | Proth special s |
  |---|---|---|---|---|---|
  | 300 | 954 | 0.0006 | 0.0003 | 0.0004 | 0.0003 |
  | 1,000 | 3,280 | 0.011 | 0.0047 | 0.0092 | 0.0045 |
  | 2,000 | 6,602 | 0.066 | 0.026 | 0.056 | 0.025 |
  | 3,000 | 9,924 | 0.195 | 0.073 | 0.157 | 0.070 |
  | 5,000 | 16,568 | 0.71 | 0.24 | 0.55 | 0.24 |
  | 10,000 | 33,176 | 4.05 | 1.15 | 3.02 | 1.15 |

  Prediction held for LLR: 1.15 s at 10,000 digits (inside 1.0-1.3 s), 2.7× faster at 3,000 and 3.5× at 10,000.
  Proth gains a little less (2.2× at 3,000, 2.6× at 10,000), because its generic path was already GMP `powm`; the
  two tests now cost the same. Squaring alone is about 1.07 s of the 1.15 s at 10,000 digits, so the reduction
  is now under 10% of a test.

## T13: record-mode calibration (`kt hunt record`, special reduction, automatic depth)

- **Name:** T13, record-mode calibration. Written 6 Dec 2026 before any calibration run.
- **What it checks:** the whole program at small sizes. `kt hunt record --digits D --twins T --minutes 30 --seed 1
  --tag cal_rec_D` (12 threads, K of 40 bits) with D, T = 300, 10; 1,000, 3; 2,000, 1; 3,000, 1. Also 1,000 digits
  with `--reduce generic` (tag `cal_rec_1000_generic`) to show the gain, and at 3,000 digits the test throughput with
  6 and with 12 threads (`--depth 2^34 --max-tests 600 --twins 0`-style runs, tags `cal_thr6`, `cal_thr12`)
  (as run: `--depth 2^26 --max-tests` at 250 tests per thread, without `--twins`; `--twins 0` is now refused).
  At 5,000 and 10,000 digits only `kt time` and the sieve speed are measured, and a time per twin is predicted.
  Every certificate is re-checked with `python software/recheck_cert.py`.
- **Pass mark:** every certificate re-checks OK; every pair in the JSON is "proven"; at each size the total −1 test
  count lies inside the 5%-95% range of a sum of T geometric variables with mean E(B) = (ln N/(e^γ ln B))² at the depth
  chosen (a run that hits the 30-minute cap is reported with its test count, not counted as a failure).
- **Prediction:** depths about 2^27, 2^30, 2^33 and 2^34; tests per twin about 430, 3,900, 12,800 and 27,000;
  time per twin (12 threads, special reduction) under 1 s, about 5-10 s, about 40-60 s and about 3-5 minutes.
  The generic run at 1,000 digits about 2-2.5 times slower per test. 12 threads give 0-30% more tests per second
  than 6.
- **Result:** FAIL on the pre-registered pass mark, though every check of the software itself passed. Tables:
  `results/stage2/calibration.md` (`python software/s2_calibration.py`); figures `report/figures/s2_tests_per_twin.png`,
  `s2_test_time.png`, `s2_threads.png`.
  - Every pair in the JSON records is "proven", and all 810 certificates of T13 and T14 re-check OK with
    `recheck_cert.py` (`logs/cal_recheck.log`).
  - **The part that failed:** the −1 test count landed inside the 5%-95% range at only one of the four special-reduction
    sizes. 300 digits: 10 twins in 1,423 tests, at the 0.1% point (range 2,495-7,223). 1,000: 3 twins in 25,489, at
    97.2%. 2,000: 1 twin in 12,072, at 61.2%. 3,000: 1 twin in 94,148, at 97.5% (range 1,310-76,523). The generic
    1,000-digit run sat at 50.6%.
  - **Why this points to chance, not a fault:**
    - The −1 prime counts match the model at every size: 1,351 found against 1,343 expected over the five runs.
    - Given those −1 primes, 17.7 twins were expected and 18 were found. The scatter between sizes comes almost
      entirely from the 300-digit run (10 twins where 3.5 were expected, Poisson p ≈ 0.003).
    - Independent gmpy2 BPSW checks of `kt test` found 0 disagreements:
      - m = 954, 8·10^6 odd K: all 1,219 −1 primes; 36 twins against 43.6 expected.
      - m = 3,280, 1.6·10^7 odd K: all 785 −1 primes; 7 twins against 8.4.
      - m = 6,602, 1.8·10^7 odd K: all 421 −1 primes; 2 twins against 2.25.
      - m = 9,924, 20,000 odd K: 4 −1 primes, 9 +1 primes and 20 composites.
    - All 10 twins of the 300-digit run are BPSW twins.
    - kt's own record sieve keeps them too: run over the same m = 954 block to 2^26 (the depth of cal_rec_300), it
      keeps all 36 BPSW twins (`cargo test -p kt-core --release -- --ignored record_sieve_keeps_bpsw_twins_m954`,
      added 7 Dec 2026 after the final review; it fails when one sieve root is deliberately set wrong).
    - So the program neither misses twins nor invents them.
    - The pass mark was too tight for runs of 1 to 10 twins. Even with perfect software, all four sizes land inside
      it only 0.9^4 ≈ 66% of the time. Later calibrations judge pooled counts instead.
  - **Predictions against measurements:**
    - Depths were 2^26, 2^31, 2^33 and 2^35 (predicted 2^27, 2^30, 2^33, 2^34).
    - Expected tests per twin at those depths were 460, 3,614, 12,767 and 25,544 (predicted 430, 3,900, 12,800,
      27,000).
    - Expected time per twin, from the depth, the measured t and the measured throughput: 0.1 s, 6 s, 76 s and
      6.3 min. The 2,000 and 3,000-digit figures are above the predicted 40-60 s and 3-5 min, because 12 threads give
      5.2 times the one-thread rate, not the 6-12 times the prediction assumed.
    - The generic reduction is 2.2 times slower per test at 1,000 digits (predicted 2-2.5).
  - **Threads at 3,000 digits** (depth 2^26, 250 −1 tests per thread; the depth does not change the speed of a −1
    test, so it was kept shallow to save sieve time):
    - The CPU is an i5-11400F with 6 cores and 12 threads.
    - Tests per second: 14.0 on 1 thread, 24.8 on 2, 47.5 on 4, 66.3 on 6, 67.9 on 8 and 72.5 on 12.
    - 12 threads give 9% more than 6 (prediction 0-30%: held).
  - **5,000 and 10,000 digits** (one thread, median of 3):
    - LLR takes 0.246 s and 1.178 s with the special reduction, 0.714 s and 4.069 s generic.
    - The record sieve runs at about 6.8·10^7 primes per second on the whole machine.
    - The model then gives, per twin: 50 min at 5,000 digits (depth 2^38) and 14.0 h at 10,000 (depth 2^40) for one
      twin; 44 min and 13.8 h when 20 twins are wanted from one range. Depths are capped at 2^40, the deepest sieve
      `--depth auto` reaches.

## T14: table k against ordinary k (family mode, 300 digits, fixed budget)

- **Name:** T14, table k against ordinary k. Written 6 Dec 2026 before any run.
- **What it checks:** whether the Stage 1 table k gives more twins for the same work, and how that changes with sieve
  depth. k = the run 1 best k of 20 digits (28223278691360029662) against 5 random squarefree 20-digit k (seed 14,
  squarefree proven by factoring). Each k gets the same budget: c in [1, 1,000,001) at 300 digits (pairs of 300 to
  about 312 digits), every survivor tested (`--max-tests 1000000000`), at three depths: B = 10 ("none"), 10^4
  ("shallow") and auto ("deep"). Recorded per run: candidates, survivors, −1 tests, −1 primes, twins found against
  twins predicted, tests per twin, sieve and test seconds.
- **Pass mark:** every certificate re-checks OK, and each k's twin count is consistent with its own prediction
  (|z| < 3, z = (found − predicted)/√predicted). The prediction uses the family constant with the p = 2 factor of this
  form: P and Q are always odd here, so the factor at 2 is 4 for every k, odd or even.
- **Prediction:** twins found scale with the family constant (the table k several times more twins than a typical
  random k for the same range); survivors per candidate also scale with it at every depth, so twins per survivor
  (tests per twin) are about equal for all k at the same depth, within statistical error. The table k needs no more
  sieve time for the same depth.
- **Result:** PASS. Table in `results/stage2/calibration.md`, figure `report/figures/s2_table_k.png`, runs from
  `logs/cal_t14.sh` (`logs/cal_t14.log`).
  - Every certificate re-checks OK.
  - Twins found against predicted, per k:

    | k | constant | twins found | predicted | z |
    |---|---|---|---|---|
    | table k | 19.59 | 171 | 153.3 | +1.43 |
    | random k1 | 0.22 | 3 | 1.7 | +0.97 |
    | random k2 | 0.22 | 4 | 1.7 | +1.71 |
    | random k3 | 5.27 | 37 | 41.3 | −0.66 |
    | random k4 | 4.43 | 34 | 34.6 | −0.11 |
    | random k5 | 1.30 | 15 | 10.1 | +1.52 |

    The constant is the odd-prime product.
  - Each k found exactly the same twins at all three depths (264 twins, 18 runs), so the sieve removed no twin.
  - **Twins per range scale with the constant:** for the same million values of c, the table k gave 4.6 to 57 times
    the twins of the random k.
  - **Tests per twin are equal at the same depth, within error.** At B = 10^4 the counts were 1,690 for the table k and
    833 to 2,108 for the random k (1,900 expected). The k with few twins carry large errors.
  - **Table k sieve time:** no more than the others at the same depth (0.01 against 0.02-0.03 s at B = 10^4).
  - **Finding:** at the automatic depth every k costs about the same per twin: 412 tests and 0.05 s for the table k,
    396-553 tests and 0.05-0.07 s for the random k. A deep sieve removes a poor k's hopeless candidates cheaply, so
    the table k's advantage is twins per range of c, not time per twin.

## T15: own FFT squaring, rustfft transform (`generator/kt-core/src/fftsq.rs`)

- **Name:** T15, FFT squaring module with the rustfft transform. Written 7 Dec 2026 before any run.
- **What it checks:** that `FftSquarer::square` gives exactly GMP's square, and that its round-off check is live.
  The tests are in `fftsq.rs` (`cargo test -p kt-core --release fftsq`):
  - `square_matches_gmp_random`: 50 seeded random x at each of 64, 1,000, 3,300, 10,000, 22,000, 33,300, 55,000,
    100,000 and 250,000 bits; the square equals GMP's and the error is below 0.25.
  - `square_matches_gmp_edges`: x = 0, 1, 2^n − 1, 2^(n−1), (2^n − 1)/3 (alternating bits) and a number whose
    balanced digits are all at the negative extreme, at the same sizes and at the largest size each layout allows.
  - `layout_error_margin`: for every length in the layout table, 1,000 random full-size inputs give a largest error
    below 0.1.
  - `oversized_digits_are_caught`: a digit size 3 bits too large at a large length gives an error above 0.25.
  - `layout_for_capacity`: every table entry holds the square of its full-size input, the lengths increase, and
    `layout_for(bits)` picks the smallest length that fits.
  - Timing (`fftsq_timing`, ignored by default): median of 1,000 squarings at 1,000, 3,000, 10,000, 30,000 and 70,000
    digits, against GMP `square_ref` on the same x.
  - (7 Dec 2026, added after review: every test name now starts with `fftsq_`. `oversized_digits_are_caught` was
    split in two, `fftsq_oversized_digits_are_caught_by_size_guard` and `fftsq_oversized_digits_are_caught_by_round_off`,
    and `fftsq_wrong_rounding_is_caught_by_round_off` was added (an error injected into one output coefficient). The
    layout table rule became: largest error below 0.1 under two independent seeds (measurement and check), and
    `fftsq_layout_error_margin` re-measures with a third seed.)
- **Pass mark:** every test passes and the squares equal GMP's on every input.
- **Prediction:** the largest error at the chosen digit sizes is 0.01-0.08. rustfft squaring at 10,000 digits
  (33,300 bits) takes 13-18 µs, against GMP's 32 µs.
- **Result:** PASS (7 Dec 2026, after review fixes), `cargo test -p kt-core --release fftsq`: 7 passed, 2 ignored
  (measure, timing).
  - **Pass mark amended after the run.** The pass mark written before the run was "squares equal GMP's on every
    input". The first run showed that some edge inputs give outputs too large for the round-off check to be read
    (below). Those squarings are now flagged by a size guard and sent to GMP, and a flagged result is never used.
    The amended pass mark: every unflagged square equals GMP's; every flagged edge input was flagged by the size
    guard (not by the round-off or carry check with small outputs); and every edge input squared exactly at
    digits 4 bits smaller. Changed because the original mark cannot hold at the measured digit sizes, and an
    exact square is not needed from a squaring the caller throws away.
  - Every unflagged square equals GMP's: 450 random inputs and 89 of 126 edge inputs at table layouts, plus
    all edge inputs at 4-bit-smaller digits.
  - **Largest error at the chosen digit sizes: 0.023-0.094** (prediction 0.01-0.08), measured under two
    independent seeds and re-measured by `fftsq_layout_error_margin` with a third; above 0.08 at lengths 192,
    1,536, 12,288 and 40,960. On the random test it was 0.0006-0.063. No random input reached the size guard
    (largest output 2^47.6).
  - **Finding: structured inputs exceed the random-input margin.** At the table digit sizes, inputs whose digits all
    sit near the same extreme value give output coefficients up to n·2^(2b−2), close to 2^52, where an f64 no longer
    shows a wrong rounding. `square` therefore also reports error 0.5 when any output reaches 2^49 (size guard).
    37 of 126 edge inputs at table layouts were flagged, all by the size guard: (2^n − 1)/3, the all-extreme
    digits and the chunks-all-2^(b−1) input at most sizes. 16 of them were still exact; 13 had a non-zero final
    carry.
  - **The three checks fire separately:**
    - Size guard: digit size 22 (table 19) at length 65,536 gives outputs near 2^51 (`..._caught_by_size_guard`).
    - Round-off: digit size 21 at length 65,536, inputs at 85% of capacity, gives errors 0.31-0.34 with outputs
      near 2^48.8 and a correct carry (`..._caught_by_round_off`).
    - Round-off on a wrong square: an error of ±0.6 injected into one output coefficient at 10,000 digits gives a
      wrong square with a correct carry and small outputs; the round-off check reports about 0.4
      (`fftsq_wrong_rounding_is_caught_by_round_off`).
  - **Layout table re-measured with two seeds.** The first table (one seed) had digit size 23 at length 64; an
    independent seed gave 0.125 there, and the check seed of the new measurement 0.109. It is now 22; every
    other entry is unchanged.
  - **Timing** (median of 1,000, same x, i5-11400F; `fftsq_timing`):

    | digits | layout (len, b) | fftsq µs | GMP µs | GMP / fftsq |
    |---|---|---|---|---|
    | 1,000 | 160, 22 | 1.6 | 1.1 | 0.69 |
    | 3,000 | 512, 22 | 5.1 | 6.2 | 1.22 |
    | 10,000 | 2,048, 21 | 20.7 | 32.0 | 1.55 |
    | 30,000 | 5,120, 20 | 59.3 | 150 | 2.53 |
    | 70,000 | 12,288, 20 | 156 | 427 | 2.74 |

    At 10,000 digits the prediction (13-18 µs) was missed: 20.7 µs. The two transforms take 7.1 µs; the
    real-FFT spectrum step (5.0 µs), the rounding and carry (6.0 µs) and the digit split (2.8 µs) are plain
    scalar code (this build targets baseline x86-64, without AVX).

- **Added after the final review, 7 Dec 2026** (written before the test ran). The outputs from `n_out` up to
  2·len are rounded and round-off checked, but were never checked to be zero; a wrong rounding to ±1 there (with
  small round-off) went unseen. Now a non-zero rounded value there is a failed square, reported as error 0.5 like
  the carry check, so the caller redoes it with GMP. Test `fftsq_unused_outputs_must_be_zero`: at 10,000 digits
  (33,220 bits), +1.0 and −1.0 injected into the last output (above `n_out`) at every SIMD level available; the
  square stays exact and the round-off error below 0.25, and `error()` must be 0.5 (it was the round-off error
  before the fix). Pass mark: 0.5 at every level, for both signs. Timing: `kt time --digits 10000 --reduce fft`
  is compared with the 0.443 s of T19; any slowdown is reported.
  - **Result: PASS** (7 Dec 2026). Before the fix the test failed (Scalar +1: error 0.039, not 0.5); after it, 0.5
    at every level for both signs, the square exact. The other fftsq tests still pass (no edge or random input
    trips the new check). Timing at 10,000 digits, five alternating rounds against the build before the fix in the
    same session: LLR median 0.442-0.462 s (0.443-0.459 s before); no slowdown measurable above the ±3% noise.

## T16: FFT squaring in the tests, CLI and hunt (`proof.rs`, `search.rs`, `kt --reduce fft|auto`)

- **Name:** T16, `Reduce::Fft` and `Reduce::Auto`. Written 7 Dec 2026 before any run.
- **What it checks:** that the Proth and LLR tests with FFT squaring (`FftSquarer` from T15, then `SpecialMod` as
  before; a square with error above 0.25 is thrown away and redone with GMP, counted as a fallback) give the same
  verdicts, Proth base a and LLR start x as the special reduction, and that the hunt stores and guards the choice.
  The LLR start value V_K(x, 1) and Proth's a^K stay on GMP. Tests (`cargo test --release`):
  - `fft_verdicts_match_special` (`proof.rs`): every twin K in `results/stage2/checks/twinrate_m954.json` (36),
    `twinrate_m3280.json` (7) and `twinrate_m6602.json` (2), and all 33 K in `proofs_m9924.json` (primes on one side
    and composites), at their m; plus 200 seeded K per m (both sides free of 3 and 5, so both tests run in full).
    Both sides with Fft and Special: equal verdicts and equal x and a. Fallbacks are counted.
  - `fft_known_twins` (`proof.rs`): the known-twin cases of `known_twins` (m = 12-20) on Fft. The BPSW tests of
    T11/T12b (`proth_matches_bpsw`, `llr_matches_bpsw`, `llr_matches_bpsw_3_divides_k`, `small_m_matches_bpsw`) also
    run on Fft.
  - `fallback_path_is_exact` (`proof.rs`): a test-only threshold of 0.0 forces every FFT square to fall back, on
    a 1,000-digit twin (m = 3,280); verdicts unchanged and `fft_fallbacks == fft_squarings`.
  - `auto_resolves_and_is_stored` (`search.rs`): a tiny hunt with `reduce = auto` stores `"reduce": "auto"` and
    `reduce_resolved` = `special` or `fft`; passing `Auto` straight to `llr_with` / `proth_with` is an error.
  - `resume_refuses_changed_resolved_reduce` (`search.rs`): resuming the tag with the other method is refused,
    naming `reduce_resolved`; resuming with `auto` or the stored method goes on; a record written before these
    fields existed still resumes.
  - `spot_check_disagreement_stops` (`search.rs`): with `--spot-check 1`, a test-only fault flips the Fft verdict
    of one −1 prime; the special re-test disagrees and the hunt stops with an error naming K and m.
  - `reduce_and_spot_check_options` (`kt-cli`): `--reduce fft|auto` and `--spot-check N` parse.
- **Pass mark:** identical verdicts to Special on every listed number; zero spot-check disagreements (outside the
  fault-injection test); zero fallbacks on random inputs at table sizes (the listed and seeded K).
- **Prediction:** `kt time` with fft is 2-2.5 times faster than special at 10,000 digits, and 1-1.3 times at 1,000.
  (This prediction was written in the plan before Task 1's timing, which measured 1.55× per square at 10,000 digits,
  20.7 µs against GMP's 32.0 µs, so a smaller whole-test gain is likely.)
- **Result:** PASS on the pass mark; the speed prediction was missed (7 Dec 2026). `cargo test --release`
  (workspace): 50 passed (48 kt-core, 2 kt-cli), 7 ignored, warning-free.
  - `fft_verdicts_match_special`: 878 forms (78 listed, 800 seeded), at m = 954, 3,280, 6,602 and 9,924. Fft and
    Special gave the same verdicts, x and a on every one, and every listed verdict matched its file (all 45 listed
    twins proven on both sides; the 33 rows at m = 9,924 as BPSW said). 8,888,996 FFT squarings, **zero
    fallbacks**, largest accepted error 0.125. That is above T15's 0.1 table margin (measured on 1,000 random
    inputs a length) but half the 0.25 threshold; it is the tail of 8.9 million squarings. Run time about 15 s in
    release (in parallel), so no part was split off.
  - `fft_known_twins` and the four BPSW tests also on Fft: zero disagreements.
  - `fallback_path_is_exact`: with the test threshold 0.0, a 1,000-digit twin (592401700203·2^3280 ± 1) and a
    non-twin give the Special verdicts with `fft_fallbacks == fft_squarings` (3,278 for LLR, 3,279 for Proth); with
    the normal threshold, 0 fallbacks.
  - `auto_resolves_and_is_stored`, `resume_refuses_changed_resolved_reduce` (an old-format record still resumes;
    the other method is refused with `reduce_resolved: stored …, asked …`), `spot_check_disagreement_stops` (clean
    run with `--spot-check 1`: 0 disagreements; with the fault, the hunt stops naming K and m, and the disputed position is left untested so a resume tests
    it again) and
    `reduce_and_spot_check_options` pass. `fft_refuses_above_table_and_auto_is_refused`: Fft above the table is an
    error, not a panic, and auto picks special there.
  - Seen to fail first: the proof tests against a stub Fft (9 failed, "fft not implemented yet"). The search tests
    were written in the same pass as the hunt code; each was then seen to fail with that code switched off (no spot
    check, resolved method not compared, `auto` stored as resolved).
  - **Timing** (`kt time`, one thread, K = 2^40 − 1, median of 3 tests, second of two rounds;
    `logs/s2c_time_rustfft.log`). Ratio = special / fft (above 1: fft faster):

    | digits | m | LLR special s | LLR fft s | LLR ratio | Proth special s | Proth fft s | Proth ratio | auto picks |
    |---|---|---|---|---|---|---|---|---|
    | 300 | 954 | 0.00037 | 0.00078 | 0.48 | 0.00031 | 0.00079 | 0.39 | special |
    | 1,000 | 3,280 | 0.0047 | 0.0066 | 0.72 | 0.0046 | 0.0066 | 0.70 | special |
    | 2,000 | 6,602 | 0.0257 | 0.0270 | 0.95 | 0.0254 | 0.0265 | 0.96 | special |
    | 3,000 | 9,924 | 0.0710 | 0.0616 | 1.15 | 0.0703 | 0.0605 | 1.16 | fft |
    | 5,000 | 16,568 | 0.245 | 0.205 | 1.20 | 0.244 | 0.203 | 1.21 | fft |
    | 10,000 | 33,176 | 1.171 | 0.832 | 1.41 | 1.170 | 0.832 | 1.41 | fft |

    **Prediction missed:** 1.41× at 10,000 digits (predicted 2-2.5×) and 0.72× at 1,000 (predicted 1-1.3×). The
    whole-test gain (1.41×) is a little below the per-square gain of T15 (1.55×), because the reduction, the
    `u − 2` step and the copy cost the same in both. Below about 2,500 digits fft is slower: the scalar code around
    the transform (T15) and, likely, building the squarer for every test (planning the transform; not measured
    separately) cost more than GMP's squaring there. Zero fallbacks in all 36 timed tests (largest error 0.019-0.094).
    The auto picks at 2,000 and 5,000 digits were added in the review fix round (7 Dec 2026, same log); auto picked
    special at 300-2,000 digits and fft from 3,000 up. Also in that round: `auto` became the default of `kt time`,
    `kt test` and `kt hunt`; new test `resume_with_auto_reuses_stored_resolved` (an `auto` resume takes the stored
    method as it stands, without timing again).

- **Added after the final review, 7 Dec 2026** (written before these tests ran):
  - Finding 3, `plus_side_checked_with_special` (`search.rs`): with a resolved Fft, EVERY +1 composite (Proth
    composite after a prime −1 side) is tested again with Special, whatever `--spot-check` says (they are rare: one
    per −1 prime that is not a twin). New record counters `plus_checks` and `plus_disagreements` (serde default 0,
    so old records resume). A clean Fft hunt: `plus_checks` = −1 primes − twins, 0 disagreements. With a test-only
    fault flipping the Fft Proth verdict of the twin to composite (and `--spot-check 0`): the hunt stops with an
    error naming K and m ("plus-side check disagreement"), `plus_disagreements` = 1, the position left untested and
    a session recorded. Pass mark: all of these hold.
  - Finding 6, `sieve_auto_depth_uses_resolved_reduce` (`search.rs`): `sieve_only` takes a reduction and, under
    automatic depth, resolves `auto` on the first candidate as `hunt` does and times with the resolved method;
    the report states the method. Pass mark: with `auto` the report's method equals `resolve_auto` on the first
    candidate (not `auto`); with `fft` it is `fft`. `kt sieve` gets `--reduce` (default auto); the CLI test
    `reduce_and_spot_check_options` also checks that `kt sieve` parses it with default auto.
  - Finding 7, `test_verdict_rechecks_fft_twin` (`kt-cli`): `kt test` without `--cert` on a twin found with fft
    builds the certificate in memory and runs `verify_certificate` (GMP) before printing "twin primes", and says
    "re-checked with GMP". Pass mark: on a 300-digit twin with fft, the verdict text says re-checked; with special
    it keeps the old text.
  - Finding 8, `test_error_records_session` (`search.rs`): when a test returns an error inside the hunt, the record
    gets a session (stop "error: …") as on a disagreement. A test-only fault makes the test at one position return
    an error. Pass mark: the hunt returns that error and the saved record has one session whose stop starts with
    "error:".
  - **Result: PASS** (7 Dec 2026), each seen to fail first: `plus_side_checked_with_special` (plus_checks 0, want 2,
    before the check existed), `test_error_records_session` (no session recorded), `sieve_auto_depth_uses_resolved_reduce`
    (did not compile: `sieve_only` took no reduction), `test_verdict_rechecks_fft_twin` (fft verdict without
    "re-checked with GMP"). After the fixes: the clean Fft hunt at seed 1 made 2 +1 checks with 0 disagreements;
    the flipped twin stopped the hunt naming K = 592339604955, m = 954. Full suite `cargo test --release`: 66 passed
    (63 kt-core, 3 kt-cli), 8 ignored.

## T17: fast step pipeline around the transform (`fftsq.rs`, `fftsq/simd`, `proof.rs` `FftChain`)

- **Name:** T17, the work around the FFT in one LLR / Proth step. Written 7 Dec 2026 before any run.
- **What it checks:** that the FFT chain keeps the residue as raw u64 limbs between steps and reduces it mod
  K·2^m ± 1 on those limbs (no `rug::Integer` per step), that one squarer (plan, twiddles, buffers) is built per
  thread per layout and reused across tests, and that vectorised passes (digit split, spectrum pass, rounding and
  carry; AVX-512 or AVX2 chosen at run time, scalar otherwise) give bit-identical results to the scalar passes. The
  fallback rule is unchanged: a square with error above 0.25 is redone with GMP from the same input and counted.
  Tests (`cargo test --release`):
  - `fft_verdicts_match_special` and `fallback_path_is_exact` (T16) with the new chain: same lists, same marks.
  - `simd_passes_match_scalar` (`fftsq`): each vectorised pass against the scalar pass, at every table length,
    on random digits and on edge digits (all at the largest and smallest balanced value, and carries that run
    across the whole number); outputs bit-identical, including the round-off error and largest output.
  - `chain_without_simd_matches` (`proof.rs`): with a test-only override forcing the scalar passes, the chain gives
    the Special verdicts and x / a on a set of forms.
  - `squarer_cache_reuses_per_thread` (`proof.rs`): a second test at the same layout on the same thread builds no
    new squarer (counted).
  - `limb_reduction_matches_special` (`proof.rs`): the limb reduction gives `SpecialMod`'s residue on the inputs of
    `special_reduction_matches_generic` (K below 2^64), and the chain's residue equals Special's after every step on
    a 1,000-digit LLR and Proth.
  - `step_breakdown` (`proof.rs`, ignored, measurement): µs per step at 1,000, 3,000, 10,000 and 30,000 digits for
    limbs→digits+pack, forward transform, spectrum pass, inverse transform, round+carry→limbs, reduction mod N,
    −2 and fix-up, and any `Integer` conversion. Run before and after each change; the tables go below.
- **Pass mark:** identical verdicts and x to Special on every Task 2 list (`fft_verdicts_match_special` with the new
  chain); every SIMD pass bit-identical to the scalar pass on random and edge inputs at every table length; zero
  fallbacks on random inputs; `fallback_path_is_exact` still passes.
- **Prediction:** the 10k LLR step drops from about 25 µs to 12-15 µs (special/fft 2.3-2.9×, from 1.41×), and the
  special/fft crossover moves from about 2,500 digits to 1,000-1,500.
- **Measurements (`step_breakdown`, µs per LLR step, K = 2^40 − 1, best of 3 rounds, release, one thread):**
  - Baseline (7 Dec 2026, HEAD 9334a9d code: `Integer` residue, `SpecialMod`, new squarer per test):

    | digits | len | b | load | fwd | spectrum | inv | round+carry | to Integer | reduce | −2 fix | sum | untimed |
    |---|---|---|---|---|---|---|---|---|---|---|---|---|
    | 1,000 | 160 | 22 | 0.28 | 0.24 | 0.41 | 0.24 | 0.60 | 0.05 | 0.31 | 0.02 | 2.14 | 1.98 |
    | 3,000 | 512 | 22 | 0.79 | 0.74 | 1.28 | 0.69 | 1.87 | 0.11 | 0.74 | 0.02 | 6.24 | 5.97 |
    | 10,000 | 2048 | 21 | 2.77 | 3.81 | 5.05 | 3.77 | 6.85 | 0.30 | 2.21 | 0.02 | 24.77 | 24.78 |
    | 30,000 | 5120 | 20 | 8.63 | 12.11 | 12.53 | 11.99 | 17.02 | 0.86 | 6.57 | 0.02 | 69.73 | 69.68 |

    The transforms are 7.6 of 24.8 µs at 10,000 digits; the spectrum pass (5.1) and round+carry (6.9) are the
    largest items; the `Integer` conversion is only 0.3 and the reduction 2.2.
  - After Step 4 (residue kept as u64 limbs, own limb reduction, squarer cache, only the 2·nd + 2 output
    coefficients that can be non-zero rounded and carried; all passes scalar):

    | digits | load | fwd | spectrum | inv | round | carry | reduce | −2 fix | sum | untimed |
    |---|---|---|---|---|---|---|---|---|---|---|
    | 1,000 | 0.27 | 0.23 | 0.40 | 0.21 | 0.20 | 0.38 | 0.32 | 0.02 | 2.03 | 1.85 |
    | 3,000 | 0.76 | 0.67 | 1.23 | 0.66 | 0.52 | 1.01 | 0.85 | 0.02 | 5.72 | 5.58 |
    | 10,000 | 2.61 | 3.51 | 4.82 | 3.52 | 1.81 | 3.33 | 2.72 | 0.02 | 22.34 | 22.09 |
    | 30,000 | 7.84 | 11.35 | 11.94 | 11.39 | 5.63 | 9.84 | 7.86 | 0.02 | 65.87 | 66.10 |

    The `Integer` round trip is gone and round+carry dropped from 6.85 to 5.1 µs at 10,000 digits, but the own
    limb reduction (2.72) was slower than GMP's `SpecialMod` (2.21): its division by K, one limb at a time, is a
    long dependency chain.
  - Spectrum pass and rounding vectorised (µs at 10,000 digits; scalar / AVX2 / AVX-512): spectrum 4.80 / 1.70 /
    1.23, rounding 1.79 / 0.83 / 0.61. AVX-512 beats AVX2 by 28% and 26% on these passes, so both levels are kept
    and AVX-512 is used when present. Step 18.07 µs (AVX-512).
  - Carry pass in four interleaved segments with a carry fix-up: 3.41 → 4.54 µs at 10,000 digits, slower; dropped.
    A separate micro-benchmark (`n` = 3,166, b = 21) also gave branch-free packing 6.5 µs and a separate carry pass
    then packing 7.9 µs against 3.2 for the plain loop; both dropped.
  - Digit split vectorised: 2.63 / 1.94 / 0.87 µs at 10,000 digits (scalar / AVX2 / AVX-512). Step 16.51 µs.
  - Limb reduction with the division by K in four parts whose remainder chains overlap, joined with
    C = ⌊2^(64·lp)/K⌋: 2.78 → 2.27 µs at 10,000 digits, 8.15 → 6.68 at 30,000 (a first try split the wrong length,
    twice the limbs of hi, and was slower, 4.06; fixed). Step 15.89 µs.
  - Carry pass packing two digits at a time: 3.34 → 2.6 µs at 10,000 digits. Step 15.3 µs.
  - Final (7 Dec 2026, the committed code):

    | digits | len | b | level | load | fwd | spectrum | inv | round | carry | reduce | −2 fix | sum | untimed |
    |---|---|---|---|---|---|---|---|---|---|---|---|---|---|
    | 1,000 | 160 | 22 | scalar | 0.31 | 0.22 | 0.41 | 0.22 | 0.21 | 0.29 | 0.32 | 0.02 | 1.99 | 1.83 |
    | 1,000 | 160 | 22 | AVX2 | 0.22 | 0.23 | 0.18 | 0.22 | 0.12 | 0.29 | 0.32 | 0.02 | 1.59 | 1.44 |
    | 1,000 | 160 | 22 | AVX-512 | 0.12 | 0.23 | 0.16 | 0.22 | 0.09 | 0.29 | 0.33 | 0.02 | 1.46 | 1.30 |
    | 3,000 | 512 | 22 | scalar | 0.80 | 0.70 | 1.24 | 0.68 | 0.53 | 0.79 | 0.73 | 0.02 | 5.48 | 5.30 |
    | 3,000 | 512 | 22 | AVX2 | 0.56 | 0.69 | 0.46 | 0.68 | 0.27 | 0.79 | 0.73 | 0.02 | 4.20 | 4.01 |
    | 3,000 | 512 | 22 | AVX-512 | 0.26 | 0.69 | 0.36 | 0.66 | 0.21 | 0.80 | 0.74 | 0.02 | 3.74 | 3.59 |
    | 10,000 | 2048 | 21 | scalar | 2.62 | 3.88 | 4.85 | 3.83 | 1.76 | 2.58 | 2.22 | 0.02 | 21.75 | 21.40 |
    | 10,000 | 2048 | 21 | AVX2 | 1.93 | 3.85 | 1.70 | 3.85 | 0.86 | 2.57 | 2.21 | 0.02 | 16.99 | 16.67 |
    | 10,000 | 2048 | 21 | AVX-512 | 0.86 | 3.90 | 1.23 | 3.86 | 0.64 | 2.59 | 2.25 | 0.02 | 15.36 | 15.09 |
    | 30,000 | 5120 | 20 | scalar | 7.84 | 12.09 | 12.06 | 12.10 | 5.32 | 7.75 | 6.41 | 0.02 | 63.59 | 63.25 |
    | 30,000 | 5120 | 20 | AVX2 | 5.91 | 12.13 | 4.15 | 12.07 | 2.55 | 7.85 | 6.37 | 0.02 | 51.05 | 50.85 |
    | 30,000 | 5120 | 20 | AVX-512 | 2.56 | 12.33 | 3.01 | 12.23 | 1.95 | 7.97 | 6.60 | 0.02 | 46.68 | 46.05 |

    At 10,000 digits the step went from 24.8 to 15.1 µs (1.64×). The two transforms are now 7.8 of the 15.1 µs;
    of the rest, the carry pass (2.6) and the reduction (2.25) are the largest.
- **Result:** PASS on the pass mark; the step-time prediction was missed narrowly and the crossover prediction
  was beaten (7 Dec 2026). `cargo test --release` (workspace): 57 passed (55 kt-core, 2 kt-cli), 8 ignored,
  warning-free.
  - `fft_verdicts_match_special` with the new chain: the same 878 forms, same verdicts, x and a as Special,
    8,888,996 FFT squarings, **zero fallbacks**, largest accepted error 0.1250 (the same counts and error as T16:
    the new passes give bit-identical squares).
  - `simd_passes_match_scalar`: AVX2 and AVX-512 (both present on the i5-11400F) against scalar at all 34 table
    lengths, 12 input sets each (the T15 edge inputs including 2^n − 1, whose balancing carry runs across the whole
    number, digits all at the negative extreme, chunks all 2^(b−1), all-max digits, and four random inputs), plus a
    random spectrum and rounding inputs at exact ties (±0.5), near ties and at ±2^49: 816 sets, every digit,
    spectrum value, rounded integer, round-off error and largest output bit-identical.
  - `chain_without_simd_matches`: scalar forced, 12 forms (m = 954, 3,280, 9,924), Special's verdicts, x and a;
    74,158 FFT squarings, 0 fallbacks.
  - `squarer_cache_reuses_per_thread`: one build for the first test, none for a second LLR and a Proth at the
    same layout, one more for another length, none when going back.
  - `limb_reduction_matches_special`: over 10,000 inputs (asserted; K = 1, 3, 5, a 40-bit and a 64-bit K; m from 2 to 9,000; both
    sides) give `SpecialMod`'s residue and u − 2 mod N; the chain equals Special after every one of the 3,278 LLR
    and 3,279 Proth steps of a 1,000-digit twin. Also added: `divk_matches_u128` (the division by K with a
    precomputed inverse, and the four-part division) and `fft_wide_k_matches_special` (K above 2^64 takes the
    `Integer` reduction path: over 20 forms (asserted), Special's verdicts).
  - `fallback_path_is_exact`: unchanged pass (every square redone with GMP from the same input, verdicts equal).
  - Seen to fail first: `simd_passes_match_scalar` (the vector passes were stubs: "not implemented"); the others
    were then checked by breaking the code on purpose: the squarer cache emptied on return (`squarer_cache…`
    failed: 3 builds, not 1), the carry generator of the vector digit split dropped (`simd_passes…` failed on the
    negative-extreme digits), the four-part division joined with an off-by-one (`limb_reduction…` failed at
    K = 3, m = 3,000).
  - **Timing** (`kt time`, one thread, K = 2^40 − 1, median of 3 tests, round 2 of two;
    `logs/s2c_time_step.log`). Ratio = special / fft:

    | digits | m | LLR special s | LLR fft s | LLR ratio | Proth special s | Proth fft s | Proth ratio | auto picks |
    |---|---|---|---|---|---|---|---|---|
    | 300 | 954 | 0.00035 | 0.00051 | 0.67 | 0.00030 | 0.00050 | 0.61 | special |
    | 700 | 2,284 | 0.00203 | 0.00221 | 0.92 | 0.00189 | 0.00217 | 0.87 | special |
    | 1,000 | 3,280 | 0.00480 | 0.00446 | 1.08 | 0.00461 | 0.00436 | 1.06 | fft |
    | 1,500 | 4,940 | 0.0126 | 0.0091 | 1.38 | 0.0128 | 0.0091 | 1.40 | fft |
    | 2,000 | 6,602 | 0.0258 | 0.0169 | 1.53 | 0.0254 | 0.0171 | 1.49 | fft |
    | 3,000 | 9,924 | 0.0711 | 0.0361 | 1.97 | 0.0716 | 0.0361 | 1.98 | fft |
    | 5,000 | 16,568 | 0.243 | 0.122 | 2.00 | 0.243 | 0.121 | 2.00 | fft |
    | 10,000 | 33,176 | 1.173 | 0.513 | 2.29 | 1.169 | 0.516 | 2.27 | fft |

    **Predictions:** the 10,000-digit step is 15.1 µs (predicted 12-15; just missed) and special/fft is 2.29
    (predicted 2.3-2.9; just below). The crossover moved further than predicted: fft is already faster at 1,000
    digits (1.08×) and slower at 700 (0.92×), so it lies near 850 digits (predicted 1,000-1,500). Zero fallbacks in
    all timed tests (largest error 0.0195-0.0938). With the squarer cache, `resolve_auto` no longer adds the cost of
    planning the transform to one test (a thread builds one squarer per length and reuses it); the rule is now
    s_fft < s_special, and auto picks special at 300 and 700 digits and fft from 1,000 up.
  - Review fix (7 Dec 2026, after the result above): the round-off error and the size guard again cover every
    output coefficient, as the binding rule says: all 2·len outputs are rounded and checked, and only the 2·nd + 2
    that can be non-zero are carried. Cost at 10,000 digits (AVX-512): rounding 0.64 → 0.79 µs, step 15.09 → 15.17
    µs (+0.5%, so `kt time` was not run again). New tests: `fftsq_unused_outputs_are_checked` (0.3 put on the last,
    unused output is flagged on every level, the square stays exact) and `injected_faults_fall_back_in_chain`
    (on a 1,000-digit twin and a neighbour, a wrong rounding in a carried coefficient every 400 steps and an error
    in an unused one every 400 steps, sent through `FftChain::square` and the limb reduction: verdicts equal
    Special's and `fft_fallbacks` equals the number of faults). Both failed with the old rounding (only 2·nd + 2
    outputs checked: round_err 0.039 for the unused-output fault) and pass now. Workspace: 60 passed (58 kt-core,
    2 kt-cli), 8 ignored.
  - Not vectorised: the carry pass (a carry chain; three other forms measured slower, above) and the limb
    reduction (a division chain). Neither uses unsafe code. Unsafe code is only in `fftsq/simd.rs`; the crate
    denies it everywhere else (`#![deny(unsafe_code)]`).

## T18: re-calibration with fast squaring (`kt hunt record --reduce auto`, whole program)

- **Name:** T18, re-calibration after plan 2C (Tasks 1-3b). Written 7 Dec 2026 before any T18 run.
- **What it checks:** the whole program with the FFT chain (Montgomery reduction) chosen by `--reduce auto`.
  - Hunts: `kt hunt record --digits D --twins T --minutes 30 --seed 2 --reduce auto --tag c2_rec_D` (12 threads, K of
    40 bits, automatic depth) with D, T = 1,000, 3; 2,000, 2; 3,000, 2.
  - Throughput at 3,000 digits, as in T13: `--depth 2^26 --max-tests 250·threads --reduce auto`, 6 and 12 threads,
    tags `c2_thr6`, `c2_thr12`.
  - `kt time` at 5,000 and 10,000 digits (special and fft), and a predicted time per twin at both.
  - Every certificate re-checked with `python software/recheck_cert.py` (`xargs -n 100`).
- **Pass mark:** every certificate re-checks OK and every pair in the JSON is "proven"; zero spot-check disagreements
  and zero FFT fallbacks in every record; every hunt resolves auto to fft (the crossover is about 700 digits);
  pooled over the three hunts, −1 primes found against expected and twins found against expected (given the −1
  primes) each within |z| < 3. Per-size test counts are reported with their percentile but are not a pass mark
  (T13 showed that at one or two twins per size they scatter widely by chance).
- **Prediction:** (one-thread fft test times 3.93 ms at 1,000, about 13.5 ms at 2,000 and 31.5 ms at 3,000 digits
  from T19; sieve rate 6.8·10^7 primes/s and 4.5-5.1 effective threads from T13):
  - depths about 2^30, 2^33 and 2^35; tests per twin about 3,900, 12,800 and 25,500;
  - time per twin about 3-4 s, 35-45 s and 2.8-3.2 minutes (T13 special: 5-10 s, 40-60 s, 3-5 minutes predicted);
  - throughput at 3,000 digits 140-175 −1 tests/s with 12 threads (T13 special: 72.5), and 12 threads give
    0-15% more than 6;
  - at 10,000 digits, depth capped at 2^40: about 5.3-6 h per twin (T13 special: 14.0 h); at 5,000: about 20-23 minutes.
- **Result:** PASS on every pass mark. Tables: `results/stage2/calibration_2c.md` (`python software/s2c_calibration.py`);
  figure `report/figures/s2c_speedup.png`; runs `logs/c2_t18.sh`, `logs/c2_t18.log`.
  - All 7 twin certificates re-check OK (`logs/c2_recheck.log`) and every pair is "proven". Every hunt resolved auto to
    fft; 0 FFT fallbacks and 0 spot-check disagreements in all five records (652 spot checks in the three hunts);
    largest accepted round-off error 0.125.
  - Pooled −1 primes 714 against 713.1 expected (z = +0.03); twins 7 against 9.02 expected from the −1 primes
    (z = −0.67).
  - Hunts (12 threads): 1,000 digits, depth 2^31, 3 twins in 25,247 −1 tests (97.0% point), 29.7 s, 9.9 s per twin;
    2,000 digits, 2^33, 2 twins in 15,664 (34.7%), 70.7 s, 35.4 s per twin; 3,000 digits, 2^35, 2 twins in 24,703
    (25.2%), 253.7 s, 2.1 min per twin.
  - Throughput at 3,000 digits: 117.1 −1 tests/s with 6 threads, 128.6 with 12 (T13 special: 66.3 and 72.5), so 12
    threads give 9.8% more than 6. One-thread test time inside the hunt 36.7-37.1 ms (`kt time`: 31.5 ms); effective
    threads 4.77 (special 5.18).
  - `kt time`: 5,000 digits 0.244 s → 0.105 s (2.31×); 10,000 digits 1.177 s → 0.443 s (2.66×). Predicted time per
    twin (20 twins, depth capped at 2^40): 2.5 min at 3,000, 20.6 min at 5,000 and 5.6 h at 10,000 digits (special:
    4.9 min, 43.3 min, 13.8 h).
  - **Against the predictions:** depths 2^31 / 2^33 / 2^35 (predicted 2^30, 2^33, 2^35: 1,000 digits one step deeper);
    time per twin 9.9 s at 1,000 digits (predicted 3-4 s: missed, the run needed 2.3 times the expected tests, its 97%
    point), 35.4 s at 2,000 (predicted 35-45 s: met), 2.1 min at 3,000 (predicted 2.8-3.2 min: faster than predicted,
    a lucky 25% point); throughput 128.6 tests/s with 12 threads (predicted 140-175: **missed**; the scaling over threads
    is lower for the FFT chain, 4.77 effective threads against 5.18 for GMP, and the in-hunt test time is 17% above
    `kt time`'s); 12 against 6 threads +9.8% (predicted 0-15%: met); 10,000 digits 5.6 h (predicted 5.3-6 h: met);
    5,000 digits 20.6 min (predicted 20-23 min: met).

## T19: division-free reduction, Montgomery with R = 2^m (`proof.rs` `MontMod`, `FftChain`)

- **Name:** T19, Montgomery reduction with R = 2^m in the FFT chain. Written 7 Dec 2026 before any run.
- **What it checks:** that the FFT chain for K < 2^64 can run on z = x·2^m mod N and reduce each square with
  REDC(T) = T·2^(−m) mod N, which for the special form needs no division by K: on the −1 side (N ≡ −1 mod 2^m)
  REDC(H·2^m + L) = H + K·L, on the +1 side (N ≡ 1 mod 2^m) H − K·L + N; one multiply-by-K pass, then the value
  is brought into [0, N) with one quotient from its top limbs (q·N = (q·K)·2^m ∓ q, O(1) limbs plus a carry
  chain). One LLR step is z ← REDC(z²) − c with c = 2·2^m mod N; one Proth step z ← REDC(z²). Starts: LLR
  z0 = V_K(x, 1)·2^m mod N, Proth z0 = a^K·2^m mod N (GMP, once each). Ends: LLR z = 0, Proth z ≡ −2^m (mod N).
  The fallback rule (error above 0.25: redo that square with GMP from the same input, count it) is unchanged.
  K ≥ 2^64 keeps the `Integer` path. Tests (`cargo test --release`):
  - `mont_redc_matches_gmp`: `redc` against GMP's T·2^(−m) mod N on at least 10,000 random T < N² per sign, for
    K = 1, 3, 5, a 40-bit, a 63-bit (and a 64-bit) K, and m on both sides of multiples of 64 (63, 64, 65, 127,
    128, 129, ...) and small m; also edge T (0, N² − 1, (N − 1)², T a multiple of 2^m); `to_mont` / `from_mont`
    round trips.
  - `mont_chain_matches_special_each_step`: for every step of a 1,000-digit LLR and Proth (both signs), from_mont(z)
    equals Special's x; also K = 1 (N = 2^m ± 1) chains step by step against GMP.
  - `fft_verdicts_match_special` (T16/T17 lists) run with the Montgomery chain: same verdicts, x and a as Special.
  - `injected_faults_fall_back_in_chain`: the faults still pass through the new reduction and fall back.
  - `step_breakdown` (ignored, measurement) before and after; Step 4 (computing H ± K·L inside the carry sweep) is
    kept only if it gains more than 3% of the step.
- **Pass mark:** from_mont(z) equals Special's x after every step of a 1,000-digit LLR and Proth (both signs);
  verdicts and x / a equal to Special on every Task 2 list; `redc` equals GMP on 10,000 random T < N² per sign for
  the K and m above; zero fallbacks on random inputs; `injected_faults_fall_back_in_chain` still passes.
- **Prediction:** reduce 2.25 → at most 0.6 µs per step at 10,000 digits; the 10,000-digit step 15.2 → 12.5-13.5
  µs; LLR special/fft 2.6-2.8× at 10,000 digits (`kt time`).
- **Measurements (`step_breakdown`, µs per LLR step, K = 2^40 − 1, best of 3 rounds, release, one thread):**
  - Before (7 Dec 2026, HEAD 7dff03e code, `LimbMod` with the four-part division by K), re-measured:

    | digits | level | load | fwd | spectrum | inv | round | carry | reduce | −2 fix | sum | untimed |
    |---|---|---|---|---|---|---|---|---|---|---|---|
    | 1,000 | AVX-512 | 0.13 | 0.24 | 0.18 | 0.23 | 0.10 | 0.31 | 0.33 | 0.02 | 1.52 | 1.34 |
    | 3,000 | AVX-512 | 0.26 | 0.69 | 0.38 | 0.66 | 0.22 | 0.88 | 0.75 | 0.02 | 3.86 | 4.14 |
    | 10,000 | AVX-512 | 0.86 | 3.89 | 1.25 | 3.89 | 0.79 | 2.56 | 2.26 | 0.02 | 15.54 | 15.27 |
    | 30,000 | AVX-512 | 2.54 | 12.50 | 3.00 | 12.30 | 2.03 | 7.92 | 6.62 | 0.02 | 46.93 | 46.48 |

  - `MontMod`, first version (indexed loop with a closure for H's limbs): reduce 0.88 µs at 10,000 digits,
    untimed step 13.86 µs.
  - `MontMod`, the multiply-by-K pass written with iterators (no bounds checks), the committed code; "reduce" is
    `redc_to` straight into the residue (the copy out of the squarer's buffer is gone), "−2 fix" is z − c:

    | digits | level | load | fwd | spectrum | inv | round | carry | reduce | −2 fix | sum | untimed |
    |---|---|---|---|---|---|---|---|---|---|---|---|
    | 1,000 | scalar | 0.30 | 0.22 | 0.41 | 0.22 | 0.21 | 0.28 | 0.10 | 0.02 | 1.78 | 1.63 |
    | 1,000 | AVX-512 | 0.12 | 0.22 | 0.17 | 0.22 | 0.09 | 0.29 | 0.11 | 0.02 | 1.24 | 1.09 |
    | 3,000 | scalar | 0.79 | 0.70 | 1.23 | 0.69 | 0.58 | 0.76 | 0.22 | 0.02 | 5.00 | 4.84 |
    | 3,000 | AVX-512 | 0.26 | 0.71 | 0.37 | 0.68 | 0.22 | 0.76 | 0.23 | 0.02 | 3.23 | 3.08 |
    | 10,000 | scalar | 2.63 | 3.84 | 4.82 | 3.84 | 2.30 | 2.50 | 0.61 | 0.02 | 20.58 | 20.25 |
    | 10,000 | AVX-512 | 0.85 | 3.92 | 1.22 | 3.91 | 0.78 | 2.54 | 0.63 | 0.02 | 13.87 | 13.76 |
    | 30,000 | scalar | 7.85 | 11.96 | 11.96 | 12.01 | 5.80 | 7.57 | 1.69 | 0.03 | 58.86 | 58.32 |
    | 30,000 | AVX-512 | 2.57 | 12.23 | 3.00 | 12.12 | 1.98 | 7.79 | 1.71 | 0.03 | 41.43 | 41.31 |

  - Step 4, fusing (the multiply-by-K pass done inside the carry sweep, z[i] computed as soon as limb w + i + 1 of
    the square is written; −1 side, measured in a separate timing test, order of the two variants alternated each
    step, results compared every step): carry + reduce at 1,000 / 3,000 / 10,000 / 30,000 digits, unfused 0.40 /
    1.02 / 3.18 / 9.51 µs, fused 0.47 / 1.23 / 3.94 / 11.91 µs. Fused is 24% slower at 10,000 digits (the two
    chains do not overlap; the extra work sits in the carry loop's packing branch). Dropped, with its code.
- **Result:** PASS on the pass mark (7 Dec 2026); predictions: reduce and step just missed, ratio met.
  `cargo test --release` (workspace): 61 passed (59 kt-core, 2 kt-cli), 8 ignored, warning-free; no new clippy
  warning.
  - `mont_redc_matches_gmp`: K = 1, 3, 5, 40-, 63- and 64-bit; m = 2, 3, 5, 63, 64, 65, 127, 128, 129, 191, 192,
    193, 1,000, 3,000 (73 cases with K < 2^m): 10,950 random T < N² per sign plus 8 edge T per case, all equal to GMP's
    T·2^(−m) mod N with every limb above N zero; to_mont and from_mont equal GMP on 20 random x per case.
  - `mont_chain_matches_special_each_step`: from_mont(z) equals Special's x after every one of the 3,278 LLR and
    3,279 Proth steps of a 1,000-digit twin (zero fallbacks); K = 1 with m = 64, 127, 128, 521, 640, both signs,
    every step equal to GMP.
  - `fft_verdicts_match_special` with the Montgomery chain (asserted for every listed form and both signs): the same
    878 forms, verdicts, x and a as Special, 8,888,996 FFT squarings, **zero fallbacks**, largest accepted error
    0.1250. `chain_without_simd_matches`: 12 forms, 74,158 squarings, 0 fallbacks.
  - `injected_faults_fall_back_in_chain`: asserts the chain uses `MontMod`; passes (each fault redone with GMP,
    verdicts equal, `fft_fallbacks` equals the faults).
  - Seen to fail first: all four with a `MontMod` stub ("K below 2^64" / "not the Montgomery chain"). After the
    first implementation `mont_redc_matches_gmp` caught a real bug: K = 1, m = 2, T = 3 on the −1 side (N = 3) gave
    3, since a shortcut assumed V < 2^m implies V < N, false for N = 2^m − 1; the shortcut was removed. Mutations
    checked afterwards: dropping the +1 side's [L ≠ 0] term fails `mont_redc…`, `mont_chain…` and
    `fft_known_twins`; testing z > N instead of z ≥ N on the −1 side fails `mont_redc…`.
  - `LimbMod` (with `DivK::divrem4`, `addmul_1` and the test `limb_reduction_matches_special`) was left unused and is
    removed; `DivK` stays (MontMod divides the at most three top limbs of V by K with it; `divk_matches_u128`
    keeps its one-limb checks). K ≥ 2^64 keeps the `Integer` path (`fft_wide_k_matches_special` passes).
  - Review fix (7 Dec 2026, after the result above): `mont_redc_matches_gmp` also checks `MontMod::sub_c` on the
    −1 side of every case against GMP (u − 2^(m+1)) mod N, for u = 0, 1, c − 1, c, c + 1, N − 1 and 50 random u,
    asserting the wrap branch (u < c, about 2/K of real steps, so the chain tests practically never reach it) is
    taken at least twice per case. Passes; with the wrap branch broken on purpose (N not added) it fails at
    K = 1, m = 2. Also comments tying `redc_to`'s nl + 4 limb bound to `INPUT_SPARE`. No timings changed.
  - **Timing** (`kt time`, one thread, K = 2^40 − 1, median of 3 tests, round 2 of two; `logs/s2c_time_mont.log`).
    Ratio = special / fft:

    | digits | m | LLR special s | LLR fft s | LLR ratio | Proth special s | Proth fft s | Proth ratio | auto picks |
    |---|---|---|---|---|---|---|---|---|
    | 300 | 954 | 0.000353 | 0.000422 | 0.84 | 0.000322 | 0.000438 | 0.74 | special |
    | 700 | 2,284 | 0.00203 | 0.00176 | 1.15 | 0.00194 | 0.00182 | 1.06 | fft |
    | 1,000 | 3,280 | 0.00484 | 0.00393 | 1.23 | 0.00461 | 0.00404 | 1.14 | fft |
    | 3,000 | 9,924 | 0.0702 | 0.0315 | 2.23 | 0.0699 | 0.0321 | 2.18 | fft |
    | 10,000 | 33,176 | 1.164 | 0.442 | 2.63 | 1.165 | 0.447 | 2.61 | fft |

    **Predictions:** reduce at 10,000 digits 2.26 → 0.63 µs (predicted at most 0.6: just missed); the step 15.27 →
    13.76 µs (predicted 12.5-13.5: just missed; `kt time`'s 0.442 s over 33,174 steps is 13.3 µs, which includes the
    GMP start value); LLR special/fft 2.29 → 2.63× at 10,000 digits (predicted 2.6-2.8: met). Fft is now faster
    than special from 700 digits (1.15×); the crossover is between 300 and 700 digits. Zero fallbacks in all timed
    tests (largest error 0.0195-0.0938).

## T20: whole-PC throughput with AVX2 against AVX-512 passes (`KT_SIMD`, `kt hunt record --reduce fft`)

- **Name:** T20, vector level of the passes around the transform, measured on the whole PC. Written 7 Dec 2026
  before any T20 run.
- **Why:** T18 missed its throughput prediction (128.6 −1 tests/s at 3,000 digits with 12 threads, predicted
  140-175); the in-hunt test time was 17% above `kt time`'s and the FFT chain scaled to 4.77 effective threads
  against GMP's 5.18. On this CPU (i5-11400F, Rocket Lake) heavy 512-bit floating-point work can lower the clock of
  every busy core, while one-thread timings do not show it. Only the passes (digit split, spectrum pass, rounding)
  use AVX-512; rustfft's transform uses AVX/FMA at every level.
- **Change under test:** an environment variable `KT_SIMD` = `auto` (default, the best detected level), `avx512`,
  `avx2` or `scalar` picks the level once per process; a level the CPU lacks, or an unknown value, is an error
  (`kt` exits with a message before any work). Unit test `simd_request_parsing`: each value maps to its level, case
  ignored, `auto` and unset give the detected level, unknown values and missing CPU features are errors. The passes
  at every level are already bit-identical (`simd_passes_match_scalar`, T17).
- **Runs** (release build, nothing else heavy running; `logs/c2_t20.sh`, `logs/c2_t20.log`): for rounds r = 1, 2 and
  level L in the order avx512, avx2, scalar (then reversed in round 2):
  - `KT_SIMD=L kt hunt record --digits 3000 --depth 2^26 --threads 12 --max-tests 3000 --seed 2 --reduce fft
    --tag c2_simd_L_3k_r` (the T18 throughput setting);
  - `KT_SIMD=L kt hunt record --digits 10000 --depth 2^30 --threads 12 --max-tests 240 --seed 2 --reduce fft
    --tag c2_simd_L_10k_r`;
  - `KT_SIMD=L kt time --digits 3000 --reduce fft` and `--digits 10000` (one thread).
  - While each hunt runs, the processor performance counter (`\Processor Information(_Total)\% Processor
    Performance`) is sampled once a second, as a sign of the all-core clock.
- **Pass mark** (correctness, not speed): zero FFT fallbacks and zero spot-check or +1 re-check disagreements in
  every record; every run ends normally.
- **Decision rule** (fixed now): AVX2 becomes the default level for multi-thread hunts only if its 12-thread rate is
  at least 3% above AVX-512's in both rounds at both sizes; otherwise AVX-512 stays the default. Scalar is measured
  for the paper only.
- **Prediction:** one thread, AVX2 3-8% slower than AVX-512 at 3,000 and 10,000 digits (its passes are about 1.5×
  slower and take about a quarter of the step); 12 threads, AVX2 between 3% slower and 8% faster than AVX-512; the
  performance counter lower with AVX-512 than with AVX2 by 0-5 points. Scalar 15-30% slower than AVX-512 on one
  thread and 10-25% slower on 12 threads.
- **Result** (7 Dec 2026, `logs/c2_t20.log`, records `results/stage2/c2_simd_*.json`): **PASS** on the pass mark
  (0 fallbacks, 0 spot-check and 0 +1 re-check disagreements in all 12 hunts, every run ended normally). Decision rule:
  **AVX-512 stays the default** (AVX2 was slower at 3,000 digits).

  | digits | level | 12-thread −1 tests/s (round 1, 2) | one-thread LLR (`kt time`, round 1, 2) | perf counter mean (round 1, 2) |
  |---|---|---|---|---|
  | 3,000 | AVX-512 | 130.9, 128.8 | 31.6, 31.4 ms | 131.6, 129.6 |
  | 3,000 | AVX2 | 127.4, 126.7 | 35.2, 36.9 ms | 136.4, 137.6 |
  | 3,000 | scalar | 93.9, 97.0 | 48.5, 48.3 ms | 137.2, 136.1 |
  | 10,000 | AVX-512 | 9.39, 9.32 | 0.463, 0.453 s | 151.6, 151.8 |
  | 10,000 | AVX2 | 9.70, 9.67 | 0.498, 0.516 s | 156.0, 156.0 |
  | 10,000 | scalar | 7.32, 7.35 | 0.686, 0.658 s | 153.8, 153.8 |

  - AVX2 against AVX-512 on 12 threads: −2.7% and −1.6% at 3,000 digits, **+3.3% and +3.8% at 10,000 digits**. So the
    all-core clock effect is real and grows with size: the counter (which also covers the sieve phase of each run) is
    4.2-8.0 points lower with AVX-512, and the effective threads (12-thread rate × one-thread time) are 4.1 (AVX-512)
    against 4.6 (AVX2) at 3,000 digits and 4.3 against 4.9 at 10,000.
  - Against the predictions: one thread, AVX2 11-17% slower at 3,000 and 8-12% at 10,000 (predicted 3-8%: missed,
    the passes matter more than estimated); 12 threads, AVX2 −2.7% to +3.8% (predicted −3% to +8%: met); counter lower
    with AVX-512 by 4.2-8.0 points (predicted 0-5: missed at 3,000 digits); scalar 45-54% slower on one thread
    (predicted 15-30%: missed) and 21-28% slower on 12 threads (predicted 10-25%: missed at 3,000 digits).
  - Sample sizes are small at 10,000 digits (240 tests, about 25 s of testing per run), so a size-dependent default
    is checked separately in T21 rather than read off this table.
  - One performance-counter sample failed once (`Get-Counter` error 800007d6, avx2 3k round 2); the mean is over the
    other samples.

## T21: size-dependent vector level for multi-thread hunts (AVX2 against AVX-512 at 5,000-20,000 digits)

- **Name:** T21. Written 7 Dec 2026 after T20, before any T21 run. T20's fixed rule kept AVX-512 as the default, but
  AVX2 led by 3.3-3.8% at 10,000 digits on small samples; this test decides, on larger samples, whether multi-thread
  hunts at large sizes should use AVX2.
- **Runs** (`logs/c2_t21.sh`, `logs/c2_t21.log`; release build of 38e6854, PC otherwise idle), 12 threads, `--seed 2
  --reduce fft`, two rounds, level order avx512, avx2 in round 1 and avx2, avx512 in round 2:
  - 5,000 digits, `--depth 2^28 --max-tests 1200`; 10,000 digits, `--depth 2^30 --max-tests 1200`; 20,000 digits,
    `--depth 2^30 --max-tests 300`. Tags `c2_lvl_L_D_r`. Rate = −1 tests / test seconds from the record.
- **Pass mark:** 0 fallbacks and 0 disagreements in every record; every run ends normally.
- **Decision rule (fixed now):** AVX2 wins at a size if its 12-thread rate is at least 2% above AVX-512's in both
  rounds. Let D* be the smallest measured size from which AVX2 wins at that size and every larger measured size. If D*
  exists, `KT_SIMD=auto` uses AVX2 for hunts with 2 or more threads whose numbers have at least D* digits (AVX-512
  otherwise, and always for one thread); if not, nothing changes.
- **Prediction:** AVX2 ahead by 1-6% at 10,000 and 20,000 digits, between −3% and +3% at 5,000; so D* = 10,000.

- **Result** (7 Dec 2026, `logs/c2_t21.log`, records `results/stage2/c2_lvl_*.json`): **no change; AVX-512 stays the
  default at every size.** Round 1 (12 threads, −1 tests/s): 5,000 digits AVX-512 39.42, AVX2 39.99 (+1.4%); 10,000
  digits 8.63 against 8.72 (+1.0%); 20,000 digits 1.86 against 1.88 (+1.1%). AVX2 was below the 2% mark at every size
  in round 1, so the fixed rule could not be met whatever round 2 showed; round 2 was stopped after AVX2's 5,000- and
  10,000-digit runs (38.77 and 8.67) to free the PC for T22. Pass mark met in every finished record (0 fallbacks, 0
  disagreements). Against the prediction: AVX2 ahead by 1.0-1.1% at 10,000 and 20,000 digits (predicted 1-6%: met
  at the low end), +1.4% at 5,000 (predicted −3% to +3%: met); D* does not exist (predicted 10,000: missed). With
  1,200 tests instead of 240 the 10,000-digit gap fell from T20's 3.5% to 1%, so T20's gap was mostly noise from
  short runs.
## T22: final 5,000-digit hunt for the first release (`kt hunt record --digits 5000`, whole program)

- **Name:** T22. Written 7 Dec 2026 before the run. The author re-scoped the first release to 5,000 digits (the GPU
  sieve, plan 2B, and 10,000-digit twins come after the release, renumbered T23-T26 in the 2B plan).
- **Run:** `kt hunt record --digits 5000 --twins 3 --minutes 150 --seed 4 --reduce auto --tag final_5000` (12
  threads, K of 40 bits, automatic depth capped at 2^40, AVX-512 passes, the T18 build plus `KT_SIMD`, 38e6854);
  `logs/final_5000.log`. Every certificate re-checked with `python software/recheck_cert.py`.
- **Pass mark:** every twin "proven" and every certificate re-checks OK; zero FFT fallbacks, zero spot-check and +1
  re-check disagreements; auto resolves to fft; −1 primes found against expected within |z| < 3.
- **Prediction** (T18 model from measured parts): automatic depth 2^37-2^40; about 20.6 minutes per twin, so 3 twins
  in about 62 minutes of expected time (the number of −1 tests to the third twin is a Gamma(3) variable: 90% between
  about 0.27 and 2.1 times the expected count, so 17 minutes to 2.2 hours; the 150-minute cap ends the run with fewer
  twins in about 10% of cases).
- **Result** (7 Dec 2026, `logs/final_5000.log`, `results/stage2/final_5000.json`): **PASS.** Three twins of exactly
  5,000 digits, all "proven", all three certificates re-checked OK: 1037982114183·2^16568 ± 1 (test 20,578, found after
  16.2 min), 1039605699423·2^16568 ± 1 (test 100,743, 52.0 min), 1038364958103·2^16568 ± 1 (test 143,546, 71.2 min).
  Auto resolved to fft; 0 FFT fallbacks (largest error 0.0469); 1,432 spot checks and 566 +1 re-checks, 0
  disagreements. Depth 2^39 (1,140,014 survivors of 10⁹ odd K; 57,166 −1 tests expected per twin); 143,547 −1 tests
  (0.84 of the expected count for 3 twins, 45.9% point); −1 primes 569 against 600.4 expected (z = −1.28); twins 3
  against 2.38 expected from the −1 primes. Wall time 4,271 s (sieve 391 s, tests 3,880 s): 23.7 minutes per twin;
  37.0 −1 tests/s.
  - Against the prediction: depth 2^39 (2^37-2^40: met); 71.2 min for 3 twins (about 62 min, 90% range 17 min to
    2.2 h: met). The run needed fewer tests than expected, so it was slower than the model per test: 37.0 tests/s
    against about 45 from 0.106 s per test and T18's 4.77 effective threads, that is 3.9 effective threads at 5,000
    digits. The thread scaling of the FFT chain falls with size; it is the main open speed question.

## T27: yardstick, `kt` against PRST and PFGW on the same candidates and PC (V2 roadmap, Phase 0)

- **Name:** T27. Written 7 Dec 2026 before the measurement runs. The first comparison of this program with
  established ones. PRST 14.0 and PFGW 4.1.9 (gwnum 31.6) are yardsticks only: they were already on this PC, are run
  from where they are with a scratch folder as their working folder, and nothing of theirs enters the results
  except the timings and verdicts below. Their locations are given to the script in the environment variables
  `KT_PRST` and `KT_PFGW`.
- **Disclosure:** to learn how the two programs take input and report results, each was run once on a few
  5,000-digit numbers before this text was written. Those runs showed PFGW's test taking about 0.04 s at 5,000 digits
  (kt: 0.105 s), so the size of the gap at 5,000 digits was already roughly known. The prediction below is the one
  written in the roadmap before any run, kept unchanged; nothing was run at 10,000 or 20,000 digits.
- **Candidates** (`software/t27_candidates.py`, written to `results/stage2/t27/`): for each size (5,000 digits,
  m = 16,568; 10,000 digits, m = 33,176; 20,000 digits, m = 66,396) the first 20 odd K ≥ 10^12 for which neither
  K·2^m − 1 nor K·2^m + 1 has a prime factor below 10^6 (as a hunt's candidates have none). They are expected to be
  composite on both sides, but whatever a side is, all programs must say the same. Plus the three T22 twins.
  *Amended 7 Dec 2026, before any timed run at 10,000 or 20,000 digits:* with m = 33,176 a K just above 10^12 gives
  9,999 digits (exactly 10,000 digits needs K ≥ 1,068,719,790,627), so the rule is "the first 20 odd K ≥ max(10^12,
  the smallest K for which K·2^m has exactly the stated digits)". The lists at 5,000 and 20,000 digits do not change.
  (The same fact means the earlier "10,000-digit" timing hunts ran on 9,999-digit numbers, see LOG.md.)
- **Change for the measurement:** a subcommand `kt bench --file F --side minus|plus --reduce R` that runs the LLR or
  Proth test on every "K m" line of a file and prints the verdict and seconds of each (the same `llr_with_stats` and
  `proth_with_stats` calls as `kt time`); `kt` had no way to test a list in one process.
- **Tests timed.** −1 side: kt LLR (`--reduce fft`, AVX-512 passes); PRST default (it names the test it uses);
  PFGW `-f0` (Fermat test, base 3). +1 side: kt Proth; PRST default; PFGW `-f0`. On the three twins, proofs:
  kt LLR and Proth, PRST default, PFGW `-tp` (−1) and `-t` (+1). One extra row, one copy only: PRST `-fermat` on the
  −1 side (a checked Fermat chain is what T31 plans for kt).
- **Runs** (`software/t27_yardstick.py`, log `logs/t27_yardstick.log`, record `results/stage2/t27_yardstick.json`):
  a run is one process per copy working through the 20 candidates of one size and side, one thread per process;
  seconds per test = wall time of the process ÷ 20 (so program start and per-number set-up are included, for all
  three alike). One copy: 3 rounds. 6 copies and 12 copies started together, not pinned: 2 rounds each; whole-PC
  rate = copies × 20 ÷ wall time until the last copy ends. Within a round the programs take turns (kt, PRST, PFGW).
  PC otherwise idle.
- **Pass mark:** all three programs give the same verdict (prime or composite) on every candidate and side, the
  three twins are prime on both sides in every program, and kt has zero FFT fallbacks. The timings are a
  measurement with no pass mark.
- **Prediction** (roadmap, an estimate made before any run): the gwnum programs are 1.3-2.2× faster than kt per test
  on one thread at 10,000 digits.
- **Decision rule** (roadmap, fixed): take, for each program, its best −1-side whole-PC rate at 10,000 digits over
  the 6- and 12-copy settings (median of the rounds). If kt's is more than 1.5× below the best gwnum program's, the
  own transform (Phase 3) comes before the GPU sieve (Phase 2); otherwise Phase 2 first.
- **Result** (7 Dec 2026, 08:46-09:33, `logs/t27_yardstick.log`, `logs/t27_summary.log`,
  `results/stage2/t27_yardstick.json`; kt build 6ed27c4): **PASS.** Every run of every program gave the same verdict
  on every candidate and side (20 candidates × 3 sizes × 2 sides; all composite except one +1 side at 5,000 digits,
  which all three call prime); the three twins are prime on both sides in all three programs (PRST names its tests
  "Morrison (LLR) test" and "Proth test"); kt had 0 FFT fallbacks in all runs.
  - One copy, seconds per test (median of 3 rounds; in brackets kt's time ÷ the program's):

    | digits | side | kt | PRST default | PFGW `-f0` | PRST `-fermat` |
    |---|---|---|---|---|---|
    | 5,000 | −1 | 0.1143 | 0.1009 (1.13×) | 0.0412 (2.78×) | 0.0497 (2.30×) |
    | 5,000 | +1 | 0.1136 | 0.0489 (2.32×) | 0.0418 (2.72×) | |
    | 10,000 | −1 | 0.4845 | 0.4322 (1.12×) | 0.1853 (2.61×) | 0.2157 (2.25×) |
    | 10,000 | +1 | 0.4925 | 0.2032 (2.42×) | 0.1852 (2.66×) | |
    | 20,000 | −1 | 2.2650 | 1.7056 (1.33×) | 0.7650 (2.96×) | 0.7812 (2.90×) |
    | 20,000 | +1 | 2.2079 | 0.7920 (2.79×) | 0.7704 (2.87×) | |

    Per squaring at 10,000 digits (seconds ÷ m): kt 14.6 µs, PFGW 5.6 µs, PRST `-fermat` 6.5 µs. PRST's default −1
    test costs 2.0-2.2× its own Fermat test; kt's LLR test costs the same as its Proth test (one squaring per bit),
    so on the −1 side kt is within 1.12-1.33× of PRST's default.
  - Whole PC, tests per second (median of 2 rounds; in brackets the program's rate ÷ kt's):

    | digits | side | copies | kt | PRST default | PFGW `-f0` |
    |---|---|---|---|---|---|
    | 5,000 | −1 | 6 | 33.26 | 35.22 (1.06×) | 82.74 (2.49×) |
    | 5,000 | −1 | 12 | 34.18 | 37.30 (1.09×) | 90.56 (2.65×) |
    | 5,000 | +1 | 6 | 30.15 | 70.44 (2.34×) | 81.40 (2.70×) |
    | 5,000 | +1 | 12 | 32.73 | 69.68 (2.13×) | 90.37 (2.76×) |
    | 10,000 | −1 | 6 | 7.19 | 8.30 (1.15×) | 18.80 (2.61×) |
    | 10,000 | −1 | 12 | 8.79 | 8.98 (1.02×) | 18.76 (2.13×) |
    | 10,000 | +1 | 6 | 7.25 | 17.37 (2.40×) | 18.19 (2.51×) |
    | 10,000 | +1 | 12 | 8.94 | 18.85 (2.11×) | 18.76 (2.10×) |
    | 20,000 | −1 | 6 | 1.59 | 2.04 (1.28×) | 4.49 (2.82×) |
    | 20,000 | −1 | 12 | 1.83 | 2.26 (1.23×) | 4.84 (2.65×) |
    | 20,000 | +1 | 6 | 1.54 | 4.32 (2.80×) | 4.50 (2.92×) |
    | 20,000 | +1 | 12 | 1.84 | 4.70 (2.55×) | 4.88 (2.65×) |

    Rounds differ by up to about 10% (largest: PRST +1 at 5,000 digits with 6 copies, 62.9 and 78.0). The best
    whole-PC rate at 10,000 digits is 4.3 times the one-copy rate for kt, 3.9 for PRST and 3.5 for PFGW: no program
    gets more than about 4.3 one-thread equivalents from the 6 cores (T28 looks at why). Going from 6 to 12 copies
    gains kt 22% at 10,000 digits, PRST's −1 test 8% and PFGW nothing.
  - Proofs on the three twins (one copy, seconds per test): kt 0.110 (−1) and 0.109 (+1); PRST 0.107 and 0.055;
    PFGW `-tp` 0.126 and `-t` 0.057.
  - Against the prediction (gwnum 1.3-2.2× faster than kt per test on one thread at 10,000 digits): **missed.** PFGW
    is 2.61× (−1) and 2.66× (+1) faster, PRST's Proth test 2.42× and its Fermat test 2.25×: all above the range.
    PRST's default −1 test is 1.12× faster: below the range.
  - **Decision rule:** best −1 whole-PC rate at 10,000 digits: kt 8.79 tests/s (12 copies), PRST 8.98 (12 copies),
    PFGW 18.80 (6 copies). Best gwnum ÷ kt = 2.14, above 1.5: **the own transform (Phase 3) comes before the GPU
    sieve (Phase 2).**
  - Notes. (1) "PC otherwise idle" held only roughly: desktop programs were open and used about 11-14% of the
    processor before the run, and light file reading and text editing went on during it (no compiling). The
    programs took turns inside each round, so this falls on all three alike. (2) All measurements finished and the
    record was written; the summary at the end of the run then stopped on a console-encoding error (a minus sign).
    The script was fixed and the summary printed from the record into `logs/t27_summary.log`; the traceback is
    left in `logs/t27_yardstick.log`, with the folder names in its file paths removed. (3) At 10,000 digits the candidates have exactly 10,000 digits (see the
    amendment above).

## T28: clock, power and thread count under load at 10,000 digits (V2 roadmap, Phase 0)

- **Name:** T28. Written 7 Dec 2026 before any T28 run.
- **Why:** under 12 threads the performance counter read 130-156 against 162 when lightly loaded, and the whole PC
  delivers only about 4 one-thread equivalents from 6 cores. If the board holds the processor to a power limit, the
  thread count and the vector level matter little and work per joule is what counts.
- **Runs** (`logs/t28.ps1`, samples `logs/t28_<setting>.csv`, summary `software/t28_summary.py` →
  `results/stage2/t28_summary.json`), release build, PC otherwise idle, each `kt hunt record --digits 10000
  --depth 2^30 --minutes 10 --seed 2 --reduce fft --tag t28_<setting>`, 60 s of idle sampling before the first run
  and 60 s of rest between runs:
  - `t12`: 12 threads, no affinity mask;
  - `t6mask`: 6 threads, process affinity mask on one logical processor of each core;
  - `t6free`: 6 threads, no mask.
  The roadmap also asked for 12 threads "pinned": with 12 threads on 12 logical processors a process mask changes
  nothing and kt cannot pin single threads, so that setting is left out.
  Sampled once a second with Windows performance counters (no install needed): `% Processor Performance`,
  `% Performance Limit` and `Performance Limit Flags` of `Processor Information(_Total)`, package power
  `Energy Meter(RAPL_Package0_PKG)\Power`, and the `Thermal Zone Information` temperatures (reported, but an ACPI
  zone on a desktop board may not be the processor's temperature).
- **Reported:** for each setting, the counter and the package power over time (first 30 s, 30-60 s, each later
  minute), −1 tests/s from the record (tests ÷ test seconds), and joules per test (mean package power in the test
  phase ÷ tests/s). A step down in power or clock after the first 30-60 s means a power limit; a slow fall means heat.
- **Pass mark** (correctness only): 0 fallbacks, 0 spot-check and 0 +1 re-check disagreements; every run ends
  normally.
- **Decision rule (fixed now):** the default thread count for V2 hunts at this size is the setting with the highest
  tests/s; a lead under 3% counts as a tie and the tie goes to 12 threads (the present default). A power limit or
  heat that holds the PC back is reported to the author; changing BIOS settings or cooling is the author's decision.
- **Prediction** (roadmap): the clock under load is 5-20% below the lightly loaded 4.2 GHz (counter 130-154 against
  162); 12 threads within ±10% of 6 masked threads. Added now: package power settles at 60-70 W after at most 60 s
  in all three settings (a 65 W long-term limit held by the board).
- **Result** (7 Dec 2026, 09:35-10:09, `logs/t28_run.log`, `logs/t28_summary.log`, `logs/t28_<setting>.csv` and
  `.log`, `results/stage2/t28_<setting>.json`, `results/stage2/t28_summary.json`; kt build 6ed27c4): **PASS**
  (correctness): all three hunts ended normally at the time cap with 0 FFT fallbacks, 0 spot-check and 0 +1 re-check
  disagreements (largest error 0.0781). No sample failed.

  | setting | threads | −1 tests/s | counter (GHz) | package W | J per test |
  |---|---|---|---|---|---|
  | idle, 60 s before the runs | | | 164.4 (4.26) | 27.9 | |
  | t12 | 12 | 8.24 | 106 (2.74) | 66.1 | 8.0 |
  | t6mask | 6, one per core | 7.90 | 114 (2.94) | 65.7 | 8.3 |
  | t6free | 6, not pinned | 7.00 | 120 (3.11) | 66.0 | 9.4 |

  Counter / package watts over the test phase:

  | setting | sieve | 0-30 s | 30-60 s | minute 2 | minute 3 | minutes 4-9 |
  |---|---|---|---|---|---|---|
  | t12 | 166 / 38 | 118 / 81 | 109 / 67 | 103 / 64 | 105 / 65 | 103-105 / 65-66 |
  | t6mask | 165 / 40 | 119 / 83 | 112 / 65 | 111 / 65 | 117 / 64 | 110-117 / 64-65 |
  | t6free | 167 / 33 | 137 / 84 | 125 / 65 | 115 / 64 | 119 / 64 | 115-120 / 64-66 |

  - **A power limit, not heat.** In every setting the package draws 81-84 W for the first 30 s of the tests and
    then steps down to 64-66 W and stays there; the clock steps down with it (t12: counter 118 → 103-105). A step,
    flat afterwards, is a long-term power limit of 65 W. `% Performance Limit` stayed at 100 and the limit flags at 0
    throughout, so Windows does not report it; the ACPI zone read 27.9 °C in every sample (not the processor's
    temperature, as expected).
  - **Why 6 cores give about 4 one-thread equivalents.** With 12 threads the clock is 2.74 GHz against 4.26 GHz
    lightly loaded: 6 cores × 106/164 = 3.9, which is what T27 and the hunts show (8.24 tests/s here against 2.06
    for one copy alone in T27: 4.0). The limit on the whole PC is the 65 W budget, so on this PC joules per test
    decide the rate (65 W ÷ 8.0 J = 8.1 tests/s).
  - **Threads.** 12 threads are the fastest and the cheapest per test; 6 pinned threads are 4.1% slower, 6 free
    threads 15% slower (Windows moves them between the two halves of a core).
  - Against the predictions: clock under load 5-20% below the lightly loaded value (counter 130-154): **missed**,
    it is 27-36% below (counter 106-120). 12 threads within ±10% of 6 masked threads: **met** (+4.3%). Package
    power settles at 60-70 W within 60 s: **met** (64-66 W from the second half-minute on).
  - **Decision rule:** 12 threads lead by 4.3%, more than the 3% tie margin: **12 threads stay the default.**
  - **For the author** (the author's decision, nothing changed): the board holds the processor to 65 W after the
    first half-minute. In that half-minute, at 81-84 W, the clock was 12-14% higher (t12: 118 against 105). Raising
    the long-term limit in the BIOS, with cooling that can carry it, should give at least that much on every hunt;
    how much more a higher limit gives was not measured. Also: the "idle" minute before the runs showed 16.7%
    processor use and 27.9 W, so the PC was not fully idle (desktop programs open); under a fixed power budget
    background programs take from the same 65 W.
  - **The author's decision (7 Dec 2026):** the power limit stays as it is, for safety. All V2 work is done and
    measured inside the 65 W limit.

## T29: where a step goes now, at 5,000, 10,000 and 20,000 digits (V2 roadmap, Phase 0)

- **Name:** T29. Written 7 Dec 2026 before the run. A measurement, no pass mark.
- **Run:** `cargo test -p kt-core --release step_breakdown -- --ignored --nocapture` on the release build, PC
  otherwise idle, with 5,000 and 20,000 digits added to the sizes of the measurement (1,000, 3,000, 10,000 and
  30,000 stay); log `logs/t29_step_breakdown.log`. µs per LLR step by stage (load, forward, spectrum, inverse,
  round, carry, reduce, −2 fix), K = 2^40 − 1, best of 3 rounds, scalar and vector passes.
- **Prediction:** at 10,000 digits with AVX-512 passes the stage sum is 13.5-14.2 µs (T19: 13.76) with forward +
  inverse 7.2-8.0 µs; forward + inverse is 50-60% of the step at all three sizes.
- **Result** (7 Dec 2026, `logs/t29_step_breakdown.log`; kt build 6ed27c4 with the two sizes added), µs per LLR
  step with AVX-512 passes (the log also has the scalar and AVX2 rows and 1,000, 3,000 and 30,000 digits):

  | digits | length, bits | load | forward | spectrum | inverse | round | carry | reduce | −2 fix | sum | forward + inverse |
  |---|---|---|---|---|---|---|---|---|---|---|---|
  | 5,000 | 1,024, 21 | 0.44 | 1.64 | 0.69 | 1.64 | 0.46 | 1.32 | 0.35 | 0.03 | 6.59 | 3.28 (49.8%) |
  | 10,000 | 2,048, 21 | 0.89 | 3.88 | 1.35 | 3.89 | 0.84 | 2.69 | 0.65 | 0.03 | 14.24 | 7.77 (54.6%) |
  | 20,000 | 4,096, 21 | 1.75 | 9.25 | 2.50 | 9.12 | 1.57 | 5.05 | 1.19 | 0.03 | 30.46 | 18.37 (60.3%) |

  - Against the prediction: sum at 10,000 digits 13.5-14.2 µs: **missed by a hair** (14.24; the untimed step is
    13.98); forward + inverse 7.2-8.0 µs: **met** (7.77); 50-60% of the step at all three sizes: **met at 10,000,
    missed narrowly at the other two** (49.8% and 60.3%). The share of the transform grows with size.
  - What it says with T27: gwnum does the whole squaring at 10,000 digits in 5.6 µs (PFGW's test ÷ m), less than
    kt's two transforms alone (7.77 µs). The parts around the transform (load, spectrum, round, carry, reduce:
    6.5 µs) are also more than gwnum's whole step, so an own transform has to merge those passes as well as
    shorten the transform; a faster transform alone cannot close the gap. The transforms are the same at all three
    vector levels (rustfft picks its own), so every gain so far came from the passes around them.

## T32: spike, transform layouts for an own squaring transform (V2 roadmap, Phase 3)

- **Name:** T32. Written 7 Dec 2026 while T27 was still running, before the spike program was compiled or run. It
  is brought forward (ahead of T30) because T27's 5,000- and 10,000-digit results already show the gwnum programs
  2.2-2.7× ahead, so the own transform decides whether the finer rustfft length table of T30 is worth making.
- **Program:** `generator/kt-spike` (`cargo run --release -p kt-spike`), a throwaway benchmark, not used by `kt`;
  log `logs/t32_spike.log`. One squaring = weight, forward transform, pointwise square, inverse transform, unweight,
  on random balanced 21-bit digits, in the "right-angle" form (digits packed two per complex value and weighted so
  that a cyclic complex transform of length L gives the negacyclic product of 2L digits; a number with more than L
  digits wraps, which the wrap-around recovery C4 of the roadmap would undo). No digit split, rounding, carry or
  reduction: those are outside the spike. Layouts:
  - `rustfft`: the present library, same weights, plain pointwise square (the yardstick);
  - `sectioned`: one number per thread, AVX-512; vector p, lane l holds digit l·L/8 + p; a length-8 transform inside
    each vector, a twist, then 8 length-L/8 transforms side by side in the lanes (this is the roadmap's
    "horizontal" layout in a form where a later carry pass can run 8 chains side by side);
  - `vertical8`, `vertical4`: 8 (AVX-512) or 4 (AVX2) numbers per thread, one per lane.
  Own passes are radix 4, with one radix-2 or radix-3 pass where the length needs it, depth-first above 16 KB.
- **Sizes:** 3,000 digits (475 digits of 21 bits; L = 512), 5,000 digits (791; L = 768 with wrap, and 1,024),
  10,000 digits (1,582; L = 1,536 with wrap, and 2,048). Threads at once: 1, 6, 12 (not pinned). µs per squaring
  per number, median of 3 rounds, mean over the threads.
- **Pass mark:** every layout's outputs are within 0.2 of the exact negacyclic product (integer arithmetic) at
  every size and length.
- **Go/stop rule** (roadmap, made exact here): at 10,000 digits on 6 threads, take the best own layout at its best
  length and rustfft at L = 2,048 (the length `kt` uses now). **Go** (build the own transform, T33) if rustfft's
  time ÷ the own time ≥ 1.3; otherwise stop, record a negative result and keep rustfft (then do T30).
- **Prediction** (estimates from operation counts): one thread at 10,000 digits: rustfft at 2,048 takes 8-9.5 µs;
  `sectioned` 2.5-4 µs at 1,536 and 3.5-5 µs at 2,048; `vertical8` 2.5-4.5 µs and `vertical4` 3.5-6 µs per number
  at 1,536. Six threads: every figure 1.3-1.8× higher. Ratio for the rule: 2-3×, so "go".
- **Result** (7 Dec 2026, `logs/t32_spike.log`, 6 minutes; the program compiled and ran as first written, no
  changes): **PASS**, and the rule says **go.** Largest error against the exact product over all sizes and lengths:
  rustfft 0.043, sectioned 0.029, vertical8 and vertical4 0.039 (pass mark 0.2). µs per squaring per number:

  | digits | length | layout | 1 thread | 6 threads | 12 threads |
  |---|---|---|---|---|---|
  | 3,000 | 512 | rustfft | 2.21 | 3.24 | 6.02 |
  | 3,000 | 512 | sectioned | 1.48 | 2.17 | 4.25 |
  | 3,000 | 512 | vertical8 | 1.32 | 2.06 | 4.10 |
  | 3,000 | 512 | vertical4 | 1.50 | 2.50 | 4.49 |
  | 5,000 | 768 (wrap) | rustfft | 4.18 | 6.26 | 12.39 |
  | 5,000 | 768 (wrap) | sectioned | 2.41 | 4.04 | 7.51 |
  | 5,000 | 768 (wrap) | vertical8 | 2.10 | 3.47 | 6.33 |
  | 5,000 | 768 (wrap) | vertical4 | 2.28 | 3.52 | 6.98 |
  | 5,000 | 1,024 | rustfft | 4.82 | 6.97 | 14.26 |
  | 5,000 | 1,024 | sectioned | 3.17 | 5.21 | 9.94 |
  | 5,000 | 1,024 | vertical8 | 2.73 | 4.54 | 8.40 |
  | 5,000 | 1,024 | vertical4 | 3.12 | 4.96 | 9.60 |
  | 10,000 | 1,536 (wrap) | rustfft | 10.35 | 13.46 | 26.76 |
  | 10,000 | 1,536 (wrap) | sectioned | 5.14 | 8.41 | 16.38 |
  | 10,000 | 1,536 (wrap) | vertical8 | 4.77 | 8.21 | 15.26 |
  | 10,000 | 1,536 (wrap) | vertical4 | 6.08 | 8.46 | 16.66 |
  | 10,000 | 2,048 | rustfft | 11.73 | 15.84 | 32.49 |
  | 10,000 | 2,048 | sectioned | 7.01 | 11.38 | 21.24 |
  | 10,000 | 2,048 | vertical8 | 6.48 | 11.22 | 22.51 |
  | 10,000 | 2,048 | vertical4 | 6.95 | 11.15 | 21.94 |

  - **Go/stop rule:** 10,000 digits, 6 threads: rustfft at 2,048 takes 15.84 µs; the best own layout at its best
    length is vertical8 at 1,536 with 8.21 µs. Ratio 1.93, above 1.3: **go, the own transform is built (T33).** At
    the same length (2,048) the ratio is 1.42 (vertical4, 11.15), also above 1.3. On 12 threads, which is how hunts
    run, the ratio is 2.13 (32.49 against vertical8's 15.26).
  - Against the predictions: one thread, rustfft at 2,048 8-9.5 µs: **missed** (11.73); sectioned 2.5-4 µs at 1,536
    and 3.5-5 at 2,048: **missed** (5.14 and 7.01); vertical8 2.5-4.5 at 1,536: **missed** (4.77); vertical4 3.5-6:
    **missed by a hair** (6.08). The own layouts are 1.2-1.4 times slower than the operation counts suggested. Six
    threads 1.3-1.8× higher than one: **met** (1.35-1.73). Ratio for the rule 2-3×: **missed by a hair** (1.93); the
    verdict "go" holds.
  - Three cautions on reading the table. (1) The spike's rustfft yardstick is slower than `kt`'s real code for
    the same stages: T29 gives load + forward + spectrum + inverse = 10.01 µs on one thread at 10,000 digits,
    against 11.73 here (the spike weights with plain scalar code). Scaled by 10.01/11.73 the 6-thread ratio is
    1.65, still above 1.3. (2) The spike leaves out rounding, carry, reduction and the wrap-around recovery; in
    `kt` today rounding, carry and reduction are 4.2 µs of the 14.24 µs step (T29), so the step gains less than
    the transform does unless those passes are made faster too. (3) The PC was in ordinary desktop use during the
    run, and the 6- and 12-thread figures are taken under the 65 W limit (T28).
  - **Which layout.** vertical8 is the fastest on 1 and 12 threads at the wrap-around lengths, and the three own
    layouts are within 2-9% of each other on 6 and 12 threads. The choice for T33 is the vertical layout, for
    reasons beyond the transform time: rounding and carry can run 8 numbers side by side in the same vectors
    (carry is the largest pass after the transforms); the same code gives 4 lanes with AVX2 (within 2-9% of 8
    lanes on 6 and 12 threads here) and would give 8 lanes on any AVX-512 processor, so it carries over to other
    people's machines; and the sectioned layout needs a separate design for each vector width. Its cost: a thread
    works on 8 (or 4) candidates in step, so a fallback or an early finish has to be handled per lane.
  - **Estimate from these figures** (not a measurement): on 12 threads a `kt` step now takes 43.9 µs per thread
    (8.24 tests/s in T28). Replacing the transform stages (32.5 → 15.3 µs here) would give about 26.7 µs, 1.6 times
    the present whole-PC rate, before any gain in rounding and carry; gwnum's whole-PC rate in T27 corresponds to
    19.2 µs.

## T30a: exact-digit sizing for record mode (`kt hunt record --exact-digits`, V2 Phase 1)

- **Name:** T30a. Written 7 Dec 2026. A correctness check with no timing and no prediction; the unit tests below
  were written first and seen to fail (the function did not exist), then the code was written.
- **Why:** with m sized for the largest K (the rule so far), smaller K of the same bit length can give one digit
  less: at 10,000 digits and 40-bit K, m = 33,176 and only K ≥ 1,068,719,790,627 give 10,000 digits (found in T27).
- **Change:** `record_sizing_exact(digits, k_bits)`: the smallest even m ≥ 2 for which (2^(k_bits−1) + 1)·2^m − 1
  and (2^k_bits − 1)·2^m + 1 both have exactly `digits` digits. `--exact-digits` on `kt hunt record` uses it; it is
  stored in the record's settings (`exact_digits`, false in older records) and must match on resume. Without the
  flag nothing changes.
- **Pass mark:** (i) known values: 300 digits → m = 956, 5,000 → 16,568, 10,000 → 33,178, 20,000 → 66,398 (40-bit
  K), and an error for 5 digits; (ii) for every digit count 50-399 and k_bits 20, 40 and 62: the first and the last
  odd K of the range have exactly the asked digits on both sides, and m − 2 does not; (iii) a 300-digit plan with
  the flag has pairs of 300-300 digits for seeds 0-19 and m = 956, and without it m = 954 as before; (iv) a tag
  made without the flag is refused when resumed with it, with a message naming `exact_digits`.
- **Result** (7 Dec 2026, commit 8465491): **PASS**, (i)-(iv) as unit tests (`exact_sizing_known_values`,
  `exact_sizing_covers_the_whole_k_range`, `exact_digits_plan_has_one_digit_count`,
  `exact_digits_is_a_resume_setting`); whole suite 68 + 4 tests pass. A 50-test hunt from the command line
  (`--digits 300 --exact-digits`) wrote `"pair_digits": [300, 300]`, m = 956, and a second run of the same tag
  without the flag was refused naming `exact_digits`; that record was deleted.

## T33: own transform, 8 candidates side by side in digit form (`--reduce vfft`, V2 roadmap, Phase 3)

- **Name:** T33. Written 7 Dec 2026, after the T32 spike and before any code of the new path existed. Plan:
  `docs/superpowers/plans/2026-12-07-v2-phase3-own-transform.md`.
- **Change:** a new reduction `vfft`. A thread tests 8 candidates of the same m at once (4 with AVX2). Their
  residues are kept as balanced 21-bit digits in vector lanes for the whole test; one step is: right-angle
  negacyclic transform of length 1,536 at 10,000 digits (2,048 with rustfft today), pointwise square, inverse,
  rounding; the 92 wrapped coefficients are restored by a short exact product; a Montgomery step with R = 2^s
  (s the digit boundary at or below m) is done on the digits as a three-term sum; two vector carry chains; one
  small scalar division per lane. Start, end and fallback use GMP. The +1 side, the spot checks and every other
  reduction are unchanged.
- **Pass mark (correctness):** (i) every verdict of `vfft` equals the Special reduction's on the 878 forms of
  `fft_verdicts_match_special` and on the known twins, with zero fallbacks; (ii) step by step, the residues equal
  GMP's for random and extreme residues at 300 to 10,000 digits on both sides; (iii) a fault injected into one lane
  is caught, only that lane falls back, and its verdict is still right; (iv) a 300-digit hunt gives the same
  twins, −1 primes and test count as with Special for 1, 2 and 4 threads and for group sizes around the lane
  count; (v) in the timing hunts below: 0 fallbacks, 0 spot-check and 0 +1 re-check disagreements; (vi) all of (i)
  to (iv) also with `KT_SIMD=avx2` (4 lanes).
- **Timing runs** (after the pass mark holds; kt build to be named in the result): `kt bench --reduce vfft` on the
  T27 lists at 5,000 and 10,000 digits (one thread, 3 rounds); 12-thread hunts as T28's `t12`
  (`kt hunt record --digits 10000 --depth 2^30 --minutes 10 --seed 2 --reduce vfft --tag t33_10000`, and
  `--digits 5000 --minutes 5 --tag t33_5000` with a `--reduce fft` run of the same settings for the 5,000-digit
  baseline), with the T28 power counters; the step breakdown of the new chain.
- **Prediction** (from the T32 spike and the T29 parts; estimates): one thread at 10,000 digits 0.20-0.27 s per
  test (6.0-8.0 µs per squaring; fft today 0.485 s, PFGW 0.185 s); 12-thread hunt at 10,000 digits 14-19 −1 tests/s
  (fft today 8.24; PFGW's best in T27 18.8), 3.5-4.7 J per test (8.0 today); one thread at 5,000 digits
  0.045-0.065 s (0.114 today).
- **Adoption rule (fixed now):** `vfft` becomes the reduction that `--reduce auto` picks for record hunts where it
  is available if, in the 12-thread hunts, its −1 tests/s is at least 1.3 times fft's at 10,000 digits and not
  below fft's at 5,000 digits, and the pass mark holds. Otherwise it stays an option and the result is recorded as
  it is.
- **Result** (7 Dec 2026, 12:05-12:34 UTC; `logs/t33_bench.log`, `logs/t33_step_breakdown.log`, `logs/t33_run.log`,
  `logs/t33_summary.log`, `logs/t33_<run>.csv` and `.log`, `results/stage2/t33_<run>.json`,
  `results/stage2/t33_summary.json`; scripts `logs/t33_bench.sh`, `logs/t33.ps1`, `software/t33_summary.py`; kt
  build 6b6ba0b): **PASS**, and the adoption rule is met.
  - **Pass mark.** (i) `vfft_verdicts_match_special`: all 878 forms, both sides, in batches of 19: every verdict,
    x and a equal to Special's, 0 fallbacks in 8,888,996 squarings; `vfft_known_twins`: the three 5,000-digit
    twins proven, their certificates verify. (ii) `step_matches_gmp`, `extreme_digits`, `no_wrap_and_full_wrap`,
    `long_chains_match_gmp`, `edge_m_and_k`: every lane equal to GMP after every step at m = 300 to 33,178
    (10,000 digits), both sides, random and extreme residues. (iii) `injected_fault_fails_one_lane`,
    `vfft_fault_falls_back`, `vfft_all_lanes_fail`: the faulty lane fails and falls back, the others go on, all
    verdicts right. (iv) `vfft_hunt_matches_special`: same twins, −1 primes and test counts as Special for test
    caps 1, 7, 8, 9, 200 and 1, 2, 4 threads, and for a whole hunt to two twins; `vfft_resume_and_stop`,
    `vfft_spot_check_and_faults`. (v) the three timing hunts ended normally at the time cap with 0 fallbacks and 0
    spot-check disagreements (100, 207 and 101 spot checks; the fft run also 24 +1 re-checks, 0 disagreements; a
    vfft hunt tests the +1 side with Special at once, so it makes no +1 re-checks). (vi) the transform, chain,
    batch and hunt tests also pass with `KT_SIMD=avx2` (4 lanes).
  - **One thread** (`kt bench`, T27 lists of 20 numbers, median of 3 rounds; fft: one round the same day). A list
    of 20 is two full groups of 8 and a group of 4, which takes as long as a full one; "full groups" is the list's
    time ÷ 3 groups ÷ 8.

    | digits | side | fft, s per test | vfft over the list | vfft in full groups | fft ÷ vfft (full groups) |
    |---|---|---|---|---|---|
    | 5,000 | −1 | 0.1055 | 0.0560 | 0.0467 | 2.26 |
    | 5,000 | +1 | | 0.0554 | 0.0462 | |
    | 10,000 | −1 | 0.4457 | 0.2412 | 0.2010 | 2.22 |
    | 10,000 | +1 | | 0.2396 | 0.1997 | |
    | 20,000 (not pre-registered) | −1 | 2.0057 | 1.3545 | 1.1287 | 1.78 |
    | 20,000 (not pre-registered) | +1 | | 1.3593 | 1.1328 | |

    0 fallbacks; largest error 0.050, 0.076 and 0.101. For comparison, T27's one-copy times at 10,000 digits:
    PFGW 0.185 s, PRST's Fermat test 0.216 s.
  - **Whole PC, 12 threads** (hunts as T28's `t12`: depth 2^30, seed 2; the pairs at "10,000 digits" have 9,999
    digits, m = 33,176, as in T28, whose `t12` run of the same morning is the fft baseline at that size):

    | digits | reduce | −1 tests/s | package W | J per test | counter (GHz) | tests | fallbacks | largest error |
    |---|---|---|---|---|---|---|---|---|
    | 10,000 | fft (T28 `t12`) | 8.24 | 66.1 | 8.0 | 106 (2.74) | 4,522 | 0 | 0.0781 |
    | 10,000 | vfft | **18.20** | 66.0 | **3.63** | 105 (2.71) | 10,080 | 0 | 0.0957 |
    | 5,000 | fft | 37.62 | 67.4 | 1.79 | 106 (2.75) | 10,044 | 0 | 0.0469 |
    | 5,000 | vfft | **85.60** | 67.4 | **0.79** | 105 (2.72) | 20,736 | 0 | 0.0626 |

    vfft ÷ fft: **2.21** at 10,000 digits, **2.28** at 5,000 digits. Power as in T28: 84-88 W in the first half
    minute of the tests, then 64-66 W; the clock is the same for both reductions, so the gain is work per joule.
    The rates include the spot checks (1 in 100 composites tested again with Special), which now cost a vfft hunt
    about 6% (T31 replaces them). PFGW's best whole-PC rate in T27 was 18.8 −1 tests/s at 10,000 digits (6
    processes on fixed lists, another way of measuring; kt's fft measured 8.79 that way against 8.24 in a hunt).
  - **Where a step goes** (`vsq_step_breakdown`, µs per number, one thread, AVX-512; AVX2 in the log):

    | digits | length | digit bits | wrapped | transform, square, inverse, rounding | wrapped coefficients | Montgomery sum and carries | rest | whole step |
    |---|---|---|---|---|---|---|---|---|
    | 5,000 | 768 | 21 | 45 | 2.36 | 0.03 | 0.23 | 0.07 | 2.69 |
    | 10,000 | 1,536 | 21 | 91 | 5.23 | 0.09 | 0.51 | 0.06 | 5.89 |
    | 20,000 | 4,096 | 21 | 0 | 15.48 | 0.11 | 1.24 | 0.02 | 16.86 |

    Against 14.24 µs for the fft step (T29) at 10,000 digits: loading, the two transforms, the square and the
    rounding went from 10.85 to 5.23 µs, and carry and reduction from 3.37 to 0.66 µs. The transform part is now
    89-92% of a step. With AVX2 (4 lanes) a step is 6.73 µs at 10,000 digits.
  - **Against the predictions.** One thread at 10,000 digits 0.20-0.27 s: **met** (0.201 in full groups, 0.241
    over the 20-number list). 6.0-8.0 µs per squaring: 6.06 µs for the whole test ÷ m, and 5.89 µs for the step
    alone, **just under the range**. 12 threads 14-19 −1 tests/s: **met** (18.20). 3.5-4.7 J per test: **met**
    (3.63). One thread at 5,000 digits 0.045-0.065 s: **met** (0.047).
  - **Adoption rule:** 2.21 ≥ 1.3 at 10,000 digits, 85.60 ≥ 37.62 at 5,000 digits, pass mark holds: **vfft is what
    `--reduce auto` picks for a new record hunt** where the CPU has AVX2 with FMA or AVX-512 and the chain takes
    the size (`resolve_for_hunt`, test `auto_picks_vfft_for_record_hunts`). `kt time`, `kt test` and `kt bench`
    test single numbers under `auto` and keep the old choice between special and fft; family hunts too (not
    measured here).
  - **Not in the pre-registration, found on the way.** (a) Over the 4.4 million squarings of pass mark (i) at
    m = 9,924 (length 512, 22-bit digits) the largest round-off error was 0.125, against 0.094 over the 1,000
    squarings that set the layout table: long runs reach about a third above the table's measurement. The
    threshold is 0.25 and a miss is a fallback, never a wrong verdict; the table is kept, and the hunts had no
    fallback. (b) The text above says 92 wrapped coefficients at 10,000 digits; it is 91. (c) The test time a hunt measures for its sieve depth is now per number of a full group, and a
    batch is a whole number of groups per thread. (d) One number per group costs as much as 8, so `vfft` is for
    hunts and lists, not for single tests. (e) Seconds per number in full groups at smaller sizes (`kt time`,
    special / fft / vfft): 300 digits 0.39 / 0.52 / 0.27 ms; 700: 2.19 / 2.08 / 1.21 ms; 1,000: 5.89 / 4.02 /
    2.19 ms; 3,000: 71.2 / 30.8 / 17.6 ms. (f) At 20,000 digits the gain is smaller (1.78): length 3,072 would
    need 183 wrapped coefficients, above the limit of 128, so 4,096 is used; raising that limit is a later tuning
    step.

## T31: checked chains on the −1 side (Gerbicz check, `--chain checked`, V2 Phase 1)

- **Name:** T31. Written 7 Dec 2026, while the T33 timing hunts were running and before any code of the checked
  chain existed. Plan: `docs/superpowers/plans/2026-12-07-v2-phase1-cheap-gains.md`, Task 3, changed as said under
  "Change against the plan".
- **Why:** a fast hunt checks each squaring's round-off error and re-tests 1 in 100 of the −1 composites with
  Special. A wrong residue that no check flags (a fault in memory or in the processor, or an error in our own
  code that leaves the round-off small) would make a prime look composite, and a twin would be lost without a
  trace. With `vfft` the spot checks have also become dear: one Special test costs about as much as six `vfft`
  tests, so 1 in 100 costs about 6% of the time for 1% of the cover.
- **Change:** a new order of work for `vfft` hunts, `--chain checked`. The −1 side is first given a Fermat test to
  base 3 in the vertical chain: x₀ = 3^K mod N (GMP), then m squarings; N is a probable prime iff the end is 9. A
  chain of pure squarings can carry the Gerbicz check: with n = m = r + t·L (t blocks of L squarings after a head
  of r), d₀ = x_r and d_i = d_{i−1}·x_{r+iL} mod N (one GMP product per block and number), the identity
  d_t ≡ x_r·d_{t−1}^(2^L) (mod N) must hold; its right side takes L more squarings, done in the same lanes. The
  head (r squarings) is done with GMP; t is chosen near the cheapest value so that r is small. A number whose check
  fails, or whose chain fails a round-off or size check, is tested again with GMP (counted). Then: Fermat composite
  → done (a prime always passes, so this is a proof that N is composite). Probable prime (about 1 in 600 at 10,000
  digits) → the LLR test with Special; LLR composite → a base-3 pseudoprime (counted, the hunt goes on). LLR prime
  → the +1 side with Special, as in a `vfft` hunt today; a twin gets its certificate, written and re-checked with
  GMP as now. So every "prime" comes from GMP arithmetic and every "composite" from a checked chain. No spot checks
  in this order. (*Amended 7 Dec 2026, minutes after the first text and before any code:* the first text ran the
  LLR test of a probable prime with `fft` and repeated a composite with Special; Special at once is simpler and
  costs under 1% more.) The order is a stored setting of the tag (`chain`); records written before it existed
  resume with the plain order.
- **Change against the plan:** the plan put the checked chain on the rustfft path (`--reduce fft`). The fast path
  is now `vfft` (T33), so the checked chain is built there and `fft` hunts keep their spot checks. The plan did the
  identity's L squarings with GMP; here they run in the vector lanes (a fault there makes the identity fail, which
  is safe), and the head is kept short by the choice of t. The +1 side stays with Special, so the plan's checked
  Proth chain is not built.
- **Pass mark (correctness):** (i) on the 878 forms of `fft_verdicts_match_special` and the known twins, the
  checked Fermat test equals GMP's 3^(N+1) ≡ 9 (mod N) on every form, every LLR prime is a probable prime, with 0
  check failures and 0 fallbacks; (ii) 1,000 silent faults (one coefficient changed by a whole number at a random
  step, lane and place, in the chain or in the identity's squarings, with no round-off flag): the check fails for
  that number in 1,000 of 1,000, the other numbers of the group pass, and the verdict given is still GMP's; (iii)
  a 300-digit hunt with the checked order gives the same twins and −1 primes as with Special for 1, 2 and 4
  threads, with `chain` recorded, checks counted and 0 spot checks; a record without `chain` resumes with the plain
  order, and a tag is not resumed with the other order; (iv) in the timing hunts: 0 check failures, 0 fallbacks,
  0 disagreements; (v) all of (i) to (iii) also with `KT_SIMD=avx2`.
- **Timing runs** (after the pass mark holds; kt build to be named): one thread, `kt bench --side fermat --reduce
  vfft` against `--side minus` on the T27 lists at 5,000 and 10,000 digits (3 rounds); 12 threads with the T28
  power counters, each `kt hunt record --depth 2^30 --seed 2 --reduce vfft`: 10,000 digits for 10 minutes with
  `--chain checked` (tag `t31_10000`) and with `--chain plain` (spot checks 1 in 100; tag `t31_10000_plain`), and
  5,000 digits for 5 minutes each (`t31_5000`, `t31_5000_plain`), in one session.
- **Prediction** (from the T33 one-thread bench, 0.201 s per number in full groups at 10,000 digits, a GMP product
  with reduction at about 30 µs and a Special test at about 1.2 s; estimates): the check costs 2-4% of a test (one
  thread, 10,000 digits: 0.205-0.210 s per number); the spot checks it replaces cost 5-7% in a plain hunt; so the
  checked hunt gives 1-5% more −1 tests/s than the plain one at 10,000 digits, and about the same (−2% to +4%) at
  5,000 digits.
- **Adoption rule (fixed now):** `checked` becomes the order of new `vfft` tags if the pass mark holds and its −1
  tests/s in the 12-thread hunts is at least 0.97 of the plain order's at 10,000 digits and at 5,000 digits (it
  may cost up to 3%, because it checks every test instead of 1 in 100). Otherwise it stays an option
  (`--chain checked`) and the result is recorded as it is.
- **Result** (7 Dec 2026, 13:00-13:36 UTC; kt build 9a52eab; `logs/t31_bench.log`, `logs/t31_run.log`,
  `logs/t31_summary.log`, `results/stage2/t31_summary.json`, records `results/stage2/t31_*.json`): **PASS, adopted.**
  - *Pass mark.* (i) `fermat_checked_matches_gmp`: on the 878 forms and the known twins the checked Fermat test
    equals GMP's 3^(N+1) ≡ 9 on every form, every LLR prime is a probable prime, 0 check failures, 0 fallbacks.
    (ii) `gerbicz_catches_silent_faults`: 1,000 of 1,000 silent faults at m = 954 (and 4 of 4 at m = 16,568) made
    the check fail for the faulty number only; the verdict given was GMP's. `checked_chain_fault_falls_back`: a
    round-off fault in the chain or in the identity's squarings sends only that number to GMP. (iii)
    `checked_hunt_matches_special`, `checked_is_a_stored_setting`. (iv) The four timing hunts: 32,544 checked
    tests, 0 check failures, 0 fallbacks; 307 spot checks in the plain hunts, 0 disagreements; at 10,000 digits
    both orders tested the same 10,080 candidates and found the same number (14) of −1 primes. (v) All of it also
    with `KT_SIMD=avx2` (4 lanes).
  - *One thread* (`kt bench`, T27 lists, median of 3 rounds, kt's own sum for 20 numbers = 3 groups):

    | digits | LLR, `--side minus` | checked Fermat, `--side fermat` | cost of the check |
    |---|---|---|---|
    | 5,000 | 1.1214 s (0.0467 s per number of a full group) | 1.1493 s (0.0479 s) | +2.5% |
    | 10,000 | 4.8143 s (0.2006 s) | 4.9222 s (0.2051 s) | +2.2% |

    At 10,000 digits the checked test makes 1.14% more squarings (the identity's 377 on 33,176; 88 blocks); the
    rest is the 88 GMP products per number and the start value 3^K.
  - *12 threads* (hunts with the power counters, `--reduce vfft --depth 2^30 --seed 2`):

    | digits | order | −1 tests | test phase | −1 tests/s | package W | J per test | checks / spot checks | failed / disagreements |
    |---|---|---|---|---|---|---|---|---|
    | 10,000 (m 33,176) | checked | 10,080 | 541.1 s | 18.63 | 66.1 | 3.55 | 10,080 Gerbicz checks | 0 |
    | 10,000 | plain | 10,080 | 542.5 s | 18.58 | 66.1 | 3.56 | 100 spot checks | 0 |
    | 5,000 (m 16,568) | checked | 22,464 | 263.2 s | 85.36 | 67.6 | 0.79 | 22,464 Gerbicz checks | 0 |
    | 5,000 | plain | 20,736 | 243.3 s | 85.23 | 67.3 | 0.79 | 207 spot checks | 0 |

    Checked against plain: **1.0024** at 10,000 digits and **1.0015** at 5,000 digits. 14 and 59 probable primes,
    all of them LLR primes (0 base-3 pseudoprimes). Largest round-off error 0.095 (10,000) and 0.063 (5,000).
  - *Predictions.* The check costs 2-4% of a test: **met** (2.2% and 2.5%; 0.2051 s per number at 10,000 digits,
    predicted 0.205-0.210). The spot checks cost a plain hunt 5-7%: **not met**, about 3% (worked out from the two
    10,000-digit hunts' totals: a Special test costs about 1.8 thread-seconds under the load of 12 threads, 2.9
    times a `vfft` test there, not 6 times as on one thread, because the vector code loses more to the shared
    power limit and cores than GMP does). Checked gives 1-5% more −1 tests/s at 10,000 digits: **not met**
    (+0.2%); the prediction also left out that each probable prime now costs one more Special test (LLR after
    Fermat), about 0.6% at this size. About the same at 5,000 digits (−2% to +4%): **met** (+0.2%).
  - *Adoption.* The pass mark holds and both ratios are above 0.97, so by the rule fixed beforehand `checked` is
    now the order of new `vfft` tags (`Chain::for_new_tag`, test `checked_is_the_order_of_new_vfft_tags`);
    `--chain plain` keeps the old order, existing tags keep theirs, and a `vfft` hunt that the chain does not take
    (it runs as `fft`) stays plain. The gain is cover, not speed: every squaring of every −1 test is now checked,
    where 1 test in 100 was re-done before, at the same tests per second.

## T27b: yardstick again, `kt` with the own transform against PRST and PFGW (V2 roadmap, Phase 4)

- **Name:** T27b. Written 7 Dec 2026 before any T27b run. T27 timed `kt` before the own transform (T33) and the
  checked chains (T31); since then kt's whole-PC rate is known only from hunts, and the two other programs' only
  from T27's fixed lists. This test times all three the same way on the same day.
- **Disclosure:** `kt bench --reduce vfft` was run once on 7 of T27's 10,000-digit candidates, on each of its three
  sides, to see that the command works (0.23 s per number in a part group of 7). T33 and T31 timed kt alone on
  T27's lists.
- **Method:** T27's, unchanged (`software/t27_yardstick.py`): one process per copy, one thread per process, wall
  time of the process ÷ number of candidates; 1 copy (3 rounds), 6 and 12 copies started together (2 rounds each);
  whole-PC rate = copies × candidates ÷ wall time until the last copy ends; within a round the programs take
  turns; sizes 5,000, 10,000 and 20,000 digits; PRST 14.0 and PFGW 4.1.9, run from where they are (`KT_PRST`,
  `KT_PFGW`). PC otherwise idle.
- **Changes from T27:**
  1. kt runs with `--reduce vfft`. Its −1 test is the checked Fermat test to base 3 (`--side fermat`), the test a
     hunt now gives every candidate; its +1 test is the Proth test in the lanes (`--side plus`). One extra row,
     one copy only: kt's LLR test in the lanes (`--side minus`).
  2. Lists of 24 candidates, not 20: the first 24 by T27's rule (the first 20 are T27's), written by
     `python software/t27_candidates.py --count 24 --out results/stage2/t27b`. kt tests 8 numbers at once and a
     part group costs as much as a full one; 24 makes three full groups, as in a hunt. All three programs test
     the same 24.
  3. Record `results/stage2/t27b_yardstick.json`, log `logs/t27b_yardstick.log`.
- **What is and is not like for like.** −1 side: kt's checked Fermat test and PFGW's `-f0` are probable-prime
  tests of one squaring per bit (a hunt adds a proof only for the rare probable prime); PRST's default is a proof
  (it names the test it uses). +1 side: all three run a test of the Proth kind. On the three T22 twins kt runs its
  LLR and Proth tests; a list of 3 is a part group, so kt's time per number there is high and is not a result.
- **Pass mark:** all three programs give the same verdict on every candidate and side (kt's "probable prime"
  counts as prime), the three twins are prime on both sides in every program, and kt has zero fallbacks and zero
  failed Gerbicz checks. The timings are a measurement with no pass mark.
- **Prediction** (from T31's 0.2051 s per number and 18.63 tests/s, T33, and T27's figures for the other two):
  - one copy at 10,000 digits: kt 0.205-0.230 s per test on the −1 side and 0.200-0.225 s on the +1 side; PFGW
    (0.185 s in T27) stays 1.10-1.25 times faster per test on one thread;
  - whole PC at 10,000 digits, −1 side, best of 6 and 12 copies: kt 17.5-19.5 tests/s, between 0.90 and 1.05 of
    PFGW's rate (18.8 in T27) and 1.9-2.2 times PRST's default (8.98);
  - whole PC at 5,000 digits, −1 side: kt 80-90 tests/s, between 0.87 and 1.00 of PFGW's (90.6);
  - 20,000 digits: one copy kt 1.13-1.25 s per test (PFGW 0.765: 1.5-1.65 times faster); whole PC kt 3.0-3.6
    tests/s, between 0.62 and 0.75 of PFGW's (4.84). kt's transform length is not tuned at this size (T33, note f).

- **Result** (7 Dec 2026, 22:02-22:46; kt as built from commit d6d04e3; `logs/t27b_yardstick.log`,
  `results/stage2/t27b_yardstick.json`): **PASS.** Every run of every program gave the same verdict on every
  candidate and side (24 candidates × 3 sizes × 2 sides: all composite except one +1 side at 5,000 digits, which
  all three call prime); the three twins are prime on both sides in all three programs; kt had 0 fallbacks and 0
  failed Gerbicz checks (largest round-off error 0.101).
  - One copy, seconds per test (median of 3 rounds; in brackets kt's time ÷ the program's, so above 1 the other
    program is faster):

    | digits | side | kt (−1: checked Fermat; +1: Proth) | PRST default | PFGW `-f0` | PRST `-fermat` | kt LLR |
    |---|---|---|---|---|---|---|
    | 5,000 | −1 | 0.0491 | 0.0965 (0.51×) | 0.0392 (1.25×) | 0.0466 (1.05×) | 0.0474 |
    | 5,000 | +1 | 0.0469 | 0.0470 (1.00×) | 0.0393 (1.19×) | | |
    | 10,000 | −1 | 0.2067 | 0.4121 (0.50×) | 0.1781 (1.16×) | 0.1943 (1.06×) | 0.2017 |
    | 10,000 | +1 | 0.2002 | 0.1936 (1.03×) | 0.1776 (1.13×) | | |
    | 20,000 | −1 | 1.1616 | 1.6388 (0.71×) | 0.7479 (1.55×) | 0.7808 (1.49×) | 1.1370 |
    | 20,000 | +1 | 1.1334 | 0.7770 (1.46×) | 0.7477 (1.52×) | | |

  - Whole PC, tests per second (median of 2 rounds; in brackets the program's rate ÷ kt's):

    | digits | side | copies | kt | PRST default | PFGW `-f0` |
    |---|---|---|---|---|---|
    | 5,000 | −1 | 6 | 69.11 | 37.54 (0.54×) | 96.36 (1.39×) |
    | 5,000 | −1 | 12 | 84.00 | 39.43 (0.47×) | 97.02 (1.15×) |
    | 5,000 | +1 | 6 | 77.19 | 78.72 (1.02×) | 89.86 (1.16×) |
    | 5,000 | +1 | 12 | 86.54 | 80.12 (0.93×) | 98.04 (1.13×) |
    | 10,000 | −1 | 6 | 16.80 | 8.68 (0.52×) | 19.36 (1.15×) |
    | 10,000 | −1 | 12 | 18.89 | 9.21 (0.49×) | 20.94 (1.11×) |
    | 10,000 | +1 | 6 | 17.34 | 17.83 (1.03×) | 19.23 (1.11×) |
    | 10,000 | +1 | 12 | 19.26 | 19.35 (1.00×) | 20.85 (1.08×) |
    | 20,000 | −1 | 6 | 2.81 | 2.20 (0.78×) | 4.70 (1.67×) |
    | 20,000 | −1 | 12 | 2.95 | 2.35 (0.80×) | 5.18 (1.76×) |
    | 20,000 | +1 | 6 | 2.81 | 4.66 (1.66×) | 4.77 (1.70×) |
    | 20,000 | +1 | 12 | 2.99 | 5.01 (1.68×) | 5.19 (1.74×) |

    With 12 copies the two rounds agree within 1% for every program. With 6 copies kt's rounds differ by up to
    18% (75.3 and 62.9 at 5,000 digits, 18.1 and 15.5 at 10,000); the other two stay within 6%.
  - Against T27 (kt with the rustfft chain, that morning): kt's best −1 rate at 10,000 digits went from 8.79 to
    18.89 tests/s (2.15×) and its one-copy time from 0.4845 to 0.2067 s. The gap to PFGW went from 2.14× to 1.11×
    on the whole PC and from 2.61× to 1.16× on one thread. On the −1 side kt was level with PRST's default test
    and is now twice as fast (PRST's default there is a proof costing two of its Fermat tests; its Fermat test
    alone is 1.06× faster than kt's on one thread). On the +1 side kt and PRST are level at 5,000 and 10,000
    digits. At 20,000 digits kt is 1.5× behind both gwnum programs per test and 1.7× behind on the whole PC: the
    transform length there is 4,096 where 3,072 would do (T33, note f).
  - PFGW and PRST ran faster than in T27 (PFGW's best −1 rate at 10,000 digits 20.94 against 18.80, at 5,000
    digits 97.0 against 90.6). T27 noted that the PC was only roughly idle that morning; tonight it was (0-1%
    load before the run). So T33's and T31's remark that kt was "about level" with PFGW at 10,000 digits was too
    kind: measured the same way on the same evening, kt is at 0.90 of PFGW's rate.
  - On the three twins (one copy, a part group for kt, not a result): kt 0.126 and 0.123 s per test; PRST 0.107
    and 0.056; PFGW `-tp` 0.123 and `-t` 0.056.
  - **Against the predictions.** One copy at 10,000 digits, kt 0.205-0.230 s (−1) and 0.200-0.225 s (+1):
    **met** (0.2067, 0.2002). PFGW 1.10-1.25× faster per test on one thread: **met** (1.16×). Whole PC at 10,000
    digits: kt 17.5-19.5 tests/s **met** (18.89); 0.90-1.05 of PFGW's rate **met at its lower end** (0.90, PFGW
    itself being faster than assumed); 1.9-2.2× PRST's default **met** (2.05×). At 5,000 digits: kt 80-90 tests/s
    **met** (84.0); 0.87-1.00 of PFGW's rate **just missed** (0.866). At 20,000 digits: one copy 1.13-1.25 s
    **met** (1.16); PFGW 1.5-1.65× faster per test **met** (1.55×); whole PC kt 3.0-3.6 tests/s **missed**
    (2.95), and 0.62-0.75 of PFGW's rate **missed** (0.57).
  - Notes. (1) The first start of the run stopped on its first kt process: the script did not read the six-word
    result lines of the checked Fermat test ("K m -1 Fermat composite seconds"). Nothing had been recorded; the
    script was fixed and the run started again. (2) kt gains 12% from 6 to 12 copies at 10,000 digits and PFGW 8%.

## T34: re-calibration with the own transform and the checked order (`kt hunt record`, whole program)

- **Name:** T34 (V2 roadmap, Phase 4). Written 7 Dec 2026 before any T34 run. The whole program as a new hunt now
  runs it: `--reduce auto` (the own transform, `vfft`), `--chain auto` (the checked order) and `--exact-digits`,
  the settings the 10,000-digit hunt (T35) will use. T18 was the same test for the rustfft chain.
- **Runs** (12 threads, K of 40 bits, automatic depth, kt as built from commit d6d04e3, code unchanged since b9fc08c; script `logs/t34.sh`, log
  `logs/t34.log`):
  - hunts `kt hunt record --digits D --exact-digits --twins 3 --minutes CAP --seed 7 --tag t34_D` with D = 1,000,
    2,000 and 3,000 (CAP 30) and D = 5,000 (CAP 150);
  - throughput at 3,000 digits as in T13 and T18: `--depth 2^26 --max-tests 250·threads --seed 7`, 6 and 12
    threads, tags `t34_thr6`, `t34_thr12`;
  - every certificate re-checked with `python software/recheck_cert.py`;
  - tables by `python software/t34_calibration.py` into `results/stage2/calibration_t34.md`.
- **Pass mark:** every twin is "proven", has exactly D digits on both sides, and its certificate re-checks OK;
  every record shows `vfft` and `checked`; no failed Gerbicz check is left unresolved (a failed check or a
  fallback sends the number to GMP; both are counted and reported, and are not themselves a failure); pooled over
  the four hunts, −1 primes found against expected and twins found against expected (given the −1 primes) each
  within |z| < 3. Test counts per size are reported with their percentile but are not a pass mark (T13).
- **Prediction** (one-thread seconds per number in full groups from T33 and T31: 2.25 ms at 1,000 digits, 18.0 ms
  at 3,000, 47.9 ms at 5,000, and about 7.8 ms at 2,000 by interpolation; sieve rate 6.8·10^7 primes/s (T13);
  3.5-4.8 effective threads, the range seen for the vector chain so far being 3.8-4.1 at 5,000-10,000 digits):
  - depths 2^30, 2^33, 2^35 and 2^38; tests per twin about 3,900, 12,800, 25,500 and 60,200;
  - expected time per twin 2-3 s, 23-29 s, 1.8-2.1 min and 12-13 min (T18: 9.9 s, 35 s and 2.1 min with a lucky
    run at 3,000 digits; T22: 23.7 min at 5,000). The number of tests to the third twin scatters between about
    0.27 and 2.1 times its expected value (90%), so the 5,000-digit hunt should take 12-80 minutes;
  - throughput at 3,000 digits: 215-260 −1 tests/s with 12 threads (T18: 128.6), 12 threads 0-15% above 6;
  - at 5,000 digits 82-88 −1 tests/s inside the hunt (T31: 85.4 at a fixed depth).
- **Use for T35 and for the order of the work.** From T34's measured parts (test time and effective threads,
  sieve rate) and T31's rate at 10,000 digits, `t34_calibration.py` gives the expected time per twin of a 3-twin
  hunt at 10,000 digits (a) with the CPU sieve at its best depth up to 2^40 and (b) with a sieve 15 and 60 times
  faster (1·10^9 and 4·10^9 primes/s, the estimated range for the graphics card,
  `research/stage2_novel_ideas.md` §4a) at its best depth. **Rule, fixed now:** the GPU sieve (Phase 2) is built
  before T35 only if (a) ÷ (b) is at least 1.5 at the top of that range; otherwise T35 runs first with the CPU
  sieve and the GPU sieve follows it, judged by its own plan's mark (1.25). With the figures known today the
  model gives 3.3 h per twin for (a) and 2.45-2.66 h for (b), a ratio of 1.24-1.35, so the expected outcome is
  T35 first. (The same model says a CPU sieve to 2^42 would give 3.15 h: the cap of 2^40 costs about 5%.)
- **Result** (7 Dec 2026, 22:46-23:35 UTC; `logs/t34.log`, `logs/t34_recheck.log`,
  `results/stage2/calibration_t34.md`, records `results/stage2/t34_*.json`): **PASS.**
  - *Pass mark.* 12 twins, three at each size, all "proven" with exactly the stated digits on both sides, and all
    12 certificates re-check OK. Every record shows `vfft` and `checked`. 269,470 Gerbicz checks in the four
    hunts (and 4,500 in the two throughput runs), 0 failed; 0 fallbacks; largest round-off error 0.148 (at 3,000
    digits). 1,486 probable primes on the −1 side, every one an LLR prime (0 pseudoprimes). Pooled −1 primes
    1,486 against 1,485.1 expected (z = +0.02); twins 12 against 10.00 expected from the −1 primes (z = +0.63).
  - *Hunts* (12 threads):

    | digits | m | depth | −1 tests (percentile) | −1 primes (expected) | sieve | tests | time per twin | −1 tests/s | effective threads |
    |---|---|---|---|---|---|---|---|---|---|
    | 1,000 | 3,280 | 2^29 | 12,457 (58%) | 175 (193.8) | 1.3 s | 8.5 s | 3.3 s | 1,474 | 3.14 |
    | 2,000 | 6,602 | 2^33 | 38,864 (59%) | 335 (343.9) | 10.7 s | 93.1 s | 34.7 s | 417 | 3.84 |
    | 3,000 | 9,924 | 2^35 | 26,787 (9%) | 155 (167.6) | 36.3 s | 2.2 min | 56.1 s | 204 | 3.68 |
    | 5,000 | 16,568 | 2^38 | 191,362 (62%) | 821 (779.8) | 3.6 min | 39.2 min | 14.3 min | 81.4 | 3.93 |

    The twins (K, with m as in the table): 1038752713647, 1038695309517, 1038755932185; 1038562686603,
    1038620538525, 1038716311983; 1038731221953, 1038272812743, 1038239169957; 1037349690903, 1037982114183,
    1037305998963. The second 5,000-digit twin is one of T22's: the K ranges of seed 7 and of T22's seed 4
    overlap, so 11 of the 12 twins are new.
  - *Throughput at 3,000 digits:* 213.5 −1 tests/s with 6 threads, 227.4 with 12 (T18, rustfft chain: 117.1 and
    128.6; T13, GMP: 66.3 and 72.5). 12 threads give 6.5% more than 6; 4.11 effective threads.
  - *Against the predictions.* Depths 2^30, 2^33, 2^35, 2^38: **met** but for 1,000 digits (2^29, one step
    shallower). Time per twin 2-3 s, 23-29 s, 1.8-2.1 min, 12-13 min: 3.3 s **missed**, 34.7 s **missed**, 56 s
    **faster than predicted** (a lucky run, its 9% point), 14.3 min **missed**. All three misses are on the slow
    side by 10-20%, and for one reason each: at 1,000 digits only 3.14 threads are effective (predicted at least
    3.5; the GMP parts of a checked test and the 1.4% of candidates that are probable primes weigh more at small
    sizes); at 2,000 digits one number takes 9.2 ms on one thread, not the 7.8 ms taken by interpolation; at 5,000
    digits the run needed 6% more tests than expected and ran 81.4 tests/s. The 5,000-digit hunt took 42.8
    minutes (predicted 12-80): **met**. Throughput at 3,000 digits 215-260 with 12 threads: **met** (227.4); 12
    over 6 threads 0-15%: **met** (+6.5%). 82-88 tests/s inside the 5,000-digit hunt: **just missed** (81.4,
    against 85.4 in T31's hunt at depth 2^30). A deeper sieve leaves more primes among the candidates (0.43% of
    the tests here, 0.26% in T31), and each costs two GMP tests; by my arithmetic that accounts for
    about 1 of the 4.6 percentage points; the rest is not explained.
  - *Sieve rate:* 6.1·10^7 primes/s in the stage 2^37 to 2^38 (T13: 6.8·10^7 at 3,000 digits).
  - *Order of the work (the rule above).* With T31's rate at 10,000 digits and this sieve rate the model gives,
    for 3 twins from one sieve: CPU sieve to 2^40, 3.3 h per twin (9.9 h); CPU sieve not capped, depth 2^42, 3.2 h
    (1.04×); a sieve at 1·10^9 primes/s, depth 2^46, 2.7 h (1.24×); at 4·10^9 primes/s, depth 2^48, 2.5 h
    (1.35×). The last figure is below 1.5: **T35 runs first, with the CPU sieve**; the GPU sieve follows and is
    judged by its own mark (1.25, which the model puts it on either side of).

## T35: the 10,000-digit hunt of V2 (`kt hunt record --digits 10000 --exact-digits`, whole program)

- **Name:** T35 (V2 roadmap, Phase 4). Written 7 Dec 2026 before the run.
- **Run:** `kt hunt record --digits 10000 --exact-digits --twins 3 --minutes 1380 --seed 10 --tag v2_10000` (12
  threads, K of 40 bits, m = 33,178, `--reduce auto` and `--chain auto`, automatic depth capped at 2^40; kt as
  built from commit d6d04e3); `logs/v2_10000.log`. Every certificate re-checked with
  `python software/recheck_cert.py`.
- **The pool.** A record hunt sieves at most 10^9 odd K. At this size that pool is expected to hold about 5
  twins (about 1.08 million survivors at 2^40, 217,000 −1 tests per twin), so it runs out before the third twin
  in about one case in eight. **If it does**, the hunt goes on with the same command and `--seed 11 --tag
  v2_10000_b` (a second sieve costs about 11 minutes), and both records are reported.
- **Time cap.** 1,380 minutes (23 hours), so that the run stays under a day. If the cap ends the run with fewer
  than 3 twins, the author is asked before the tag is resumed.
- **Pass mark** (as T22, with the Gerbicz line in place of the spot-check line): every twin "proven" with exactly
  10,000 digits on both sides and every certificate re-checks OK; the record shows `vfft` and `checked`; no
  failed Gerbicz check left unresolved (failed checks and fallbacks are re-tested with GMP, counted and
  reported); −1 primes found against expected within |z| < 3. Finding fewer than 3 twins inside the cap is not a
  failure of the program; it is reported as such.
- **Prediction** (T34's model with T31's parts): depth 2^40; sieve 10-14 minutes; 17.4-18.6 −1 tests/s (T31
  measured 18.63 at depth 2^30; T34 showed a hunt at full depth running about 5% under that); 217,000 −1 tests
  and 3.2-3.6 h expected per twin, so about 10-11 h expected for 3 twins. The number of tests to the third twin
  is a Gamma(3) variable (90% between 0.27 and 2.1 times its expected value): 3 to 22 hours. About 0.21% of the
  tests should be −1 primes (about 460 per twin). Chance that the 23-hour cap or the pool ends the run with fewer
  than 3 twins: about one in eight (the pool binds before the cap).
- **Result** (7 Dec 2026, 23:37 UTC to 8 Dec 2026, 07:57 UTC; kt as built from commit d6d04e3;
  `logs/v2_10000.log`, `results/stage2/v2_10000.json`, `results/stage2/certs/v2_10000_*.cert`): **PASS. Three
  proven twins of exactly 10,000 digits**, all three certificates re-checked OK by `software/recheck_cert.py`:
  800339819235·2^33178 ± 1 (test 10,543, found 22 min after the start, about 10 min into testing),
  801070835235·2^33178 ± 1 (test 325,704, 5 h 13 min) and 800137685877·2^33178 ± 1 (test 531,061, 8 h 20 min).
  The run stopped by itself at the third twin. Auto resolved to `vfft` (AVX-512, 8 lanes) with the checked
  order: 531,062 Gerbicz checks, 0 failed; 0 fallbacks (largest round-off error 0.106, the fallback line is
  0.25); 1,159 probable primes on the −1 side, all confirmed by LLR (0 pseudoprimes). Depth 2^40 (1,083,772
  survivors of 10⁹ odd K; 217,396 −1 tests expected per twin). 531,062 −1 tests: 0.81 of the expected count for
  3 twins (44% point of the Gamma(3) law), 49% of the pool. −1 primes 1,159 against 1,139.0 expected
  (z = +0.59; 0.218% of the tests); twins 3 against 2.49 expected from the −1 primes. Wall time 29,986 s
  (8.33 h): sieve 744 s, tests 29,237 s; 18.16 −1 tests/s; 2.78 h per twin as it fell out.
  - Against the prediction: depth 2^40 (met); sieve 12.4 min (10-14: met); 18.16 −1 tests/s (17.4-18.6: met);
    217,396 tests per twin (217,000: met), which at the measured rate is 3.32 h expected per twin (3.2-3.6:
    met); 8.33 h for 3 twins (expected about 10-11 h, 90% range 3-22 h: met, on the lucky side by a factor
    0.81); −1 primes 0.218% (0.21%: met). Neither the pool nor the time cap was reached, so no second tag was
    needed.
  - Pass mark: every twin "proven" with 10,000 digits on both sides and every certificate OK; the record shows
    `vfft` and `checked`; no failed Gerbicz check; −1 primes inside |z| < 3. All met.
  - Noted, not a fault: the largest round-off error over the whole hunt (about 1.8·10^10 squarings) was 0.106,
    a little above the 0.1 line that the rows of the transform's table were chosen under (1,000 squarings on
    two seed streams, T33). It is far below the 0.25 fallback line, and every test was Gerbicz-checked. The
    same was seen in T31 (0.101) and T34 (0.148 at 3,000 digits): the table's rule measures a short run, a
    hunt sees the tail. The rule for new rows (idea S2) should say so.
  - The single primes on the −1 side (1,156 that had no twin) were counted but not kept: the record holds only
    the count. That is idea E4, to build.

## T39: size ladder, `kt` against PFGW from 20,000 to 388,342 digits, and the largest known twins proved again

- **Name:** T39 (idea S1 of `research/stage2_novel_ideas.md`). Written 8 Dec 2026, before any run, while T35 was
  still running. Reason: the software may be used on much larger machines for much larger twins, and kt has only
  been measured against PFGW up to 20,000 digits.
- **Sizes and candidates.** 20,000 and 50,000 digits, and the sizes of four of the largest known twins (three of
  them proved again, see below) of the
  form K·2^m ∓ 1, taken from the Prime Pages' list of the twenty largest known twins (t5k.org, read 8 Dec 2026):
  15898321815·2^333645 ∓ 1 (100,448 digits, found Jun 2025), 152748736824915·2^480480 ∓ 1 (144,654 digits,
  Jan 2026), 3756801695685·2^666669 ∓ 1 (200,700 digits, Dec 2011) and 2996863034895·2^1290000 ∓ 1 (388,342
  digits, Sep 2016, the largest known). Lists of 8 pairs per size from `software/t39_candidates.py`
  (`results/stage2/t39/`): the known K first where there is one, then the next odd K with no factor below 10^6
  on either side.
- **Runs** (`software/t39_ladder.py`, −1 side only, kt as built from commit d6d04e3, PC otherwise idle, 65 W):
  one copy of each program, then 12 copies of each together (whole PC). kt runs as a hunt runs it,
  `kt bench --side fermat --reduce vfft` on all 8 pairs (one group). PFGW runs its default test on the first
  8, 4, 2, 2, 2 pairs (20,000 to 200,700 digits), the same number per copy on the whole PC. At 388,342 digits
  the own transform's table has no row, so kt runs `--side minus --reduce fft` (the older chain) on the known K
  only (the older chain's table does reach this size: length 81,920 with 19-bit digits), PFGW on the same number, one copy each, and no whole-PC run. One round per run (the runs are long).
  Expected time: about 4 hours.
- **Then three known twins are proved again by kt:** `kt test --k K --m M --reduce vfft --cert FILE` for the
  known twins of 100,448, 144,654 and 200,700 digits (if that fails at a size the script runs it again with
  `--reduce special`, and the failure is reported), the three at once on one thread each; each certificate
  re-checked with `python software/recheck_cert.py`. The times are reported but are not speed measurements
  (three at once). **Changed on 8 Dec 2026 before any run:** the proof of the 388,342-digit twin was taken out.
  A reviewer of the scripts pointed out that a proof with a certificate runs each chain three times with plain
  GMP arithmetic on top of kt's own tests, several hours at that size, and the author stated the same night
  that this project does not aim at record sizes. The ladder still times one −1 test of the known K at 388,342
  digits with both programs, which must come out prime.
- **What the code already says** (worked out from the table of lengths before the run, `vsq/mod.rs`): a number
  of n digits of b bits needs a transform length of about n. The lengths in the table are 2^j and 3·2^j, and at
  most 128 product coefficients may wrap around. So some sizes fill their length and others waste a quarter to
  a third of it:

  | digits | length used | digits of b bits / length |
  |---|---|---|
  | 5,000 | 768 | 1.03 |
  | 10,000 | 1,536 | 1.03 |
  | 20,000 | 4,096 | 0.77 |
  | 50,000 | 12,288 | 0.68 |
  | 100,448 | 24,576 | 0.68 |
  | 144,654 | 24,576 | 0.98 |
  | 200,700 | 49,152 | 0.71 |
  | 388,342 | none | outside the table (it ends near 281,000 digits, not 296,000 as noted earlier) |

- **Prediction** (my guesses; kt's rate as a fraction of PFGW's on the whole PC, −1 side; T27b measured 0.57
  at 20,000 digits): 20,000: 0.52-0.62. 50,000: 0.38-0.52. 100,448: 0.35-0.50. 144,654: 0.48-0.68.
  200,700: 0.33-0.48. **The sharp one: the fraction at 144,654 digits is higher than at 100,448 and at
  200,700**, because that size fills its length and the other two do not. If instead the fraction falls
  steadily with size, the waste is not the main cause and memory or cache is. At 388,342 digits, one thread,
  kt's older chain at 0.15-0.40 of PFGW's speed. PFGW, one thread: about 4-7 s, 18-30 s, 40-65 s, 75-125 s and
  300-500 s per test at 50,000, 100,448, 144,654, 200,700 and 388,342 digits. All verdicts agree; no fallback
  and no failed Gerbicz check; all three known twins proved and their certificates re-check.
- **Pass mark.** This is a measurement, so the rates pass whatever they are. It fails if a verdict of kt and
  PFGW differs, if kt calls a known twin's side composite, if a failed Gerbicz check or fallback is left
  unresolved, or if a certificate does not re-check. A size kt cannot run at all is a finding, reported as such.
- **What the result is for.** It fixes the order of the next work on the tests: if the sharp prediction holds,
  the first thing to build is a better choice of length (more wrap-around allowed where it is cheap, idea A1),
  with the gain measured again at 20,000, 50,000 and 100,448 digits; and it says whether record-size twins
  (over 388,342 digits) need the table extended (idea S2).

- **Change during the run (8 Dec 2026, about 08:40 UTC, with the author's yes; written before the changed part
  ran).** The ladder started at 08:01 UTC as written above. Its first two steps showed something the plan had not
  allowed for: at 50,000 digits kt with 12 copies made 0.0833 tests/s in total, less than one copy alone
  (0.0935), while PFGW made 0.818 (so 0.10 of PFGW, against a prediction of 0.38-0.52; at 20,000 digits the
  prediction held, 0.57). With that the whole-PC runs of kt at 100,448, 144,654 and 200,700 digits would take
  roughly 16-20 hours instead of the 5 planned, mostly to measure the same collapse again. **Changed:** the
  100,448-digit step is finished as written; from 144,654 digits on, kt is timed with one copy only (8 pairs),
  PFGW as before (one copy and 12 copies). Everything else stands: 388,342 digits, the three proofs, the
  re-checks, the pass mark. Run as `logs/t39b.sh` (the ladder resumes from its record). **What this costs:** the
  whole-PC ratios at 144,654 and 200,700 digits are not measured, and the sharp prediction (144,654 better than
  100,448 and 200,700) can only be judged on the one-thread ratio. That is a weaker reading, and it was chosen
  after seeing the first two steps; it is reported as such. The collapse itself gets its own test, T43.

- **Result of the ladder** (8 Dec 2026, 08:01 to 12:18 UTC; `logs/t39.log` for the steps up to 100,448 digits,
  `logs/t39b.log` for the rest and the summary, record `results/stage2/t39_ladder.json`). The proofs of the three
  known twins started at 12:18 UTC; their result is written below this one.

  | digits | kt path | kt s/test, 1 thread | PFGW s/test, 1 thread | kt / PFGW speed, 1 thread | kt tests/s, whole PC | PFGW tests/s, whole PC | kt / PFGW, whole PC | predicted, whole PC |
  |---|---|---|---|---|---|---|---|---|
  | 20,000 | `vfft` | 1.192 | 0.761 | 0.64 | 2.968 | 5.178 | 0.57 | 0.52-0.62: met |
  | 50,000 | `vfft` | 10.696 | 4.289 | 0.40 | 0.0833 | 0.818 | 0.10 | 0.38-0.52: **missed** |
  | 100,448 | `vfft` | 48.546 | 19.257 | 0.40 | 0.0126 | 0.145 | 0.09 | 0.35-0.50: **missed** |
  | 144,654 | `vfft` | 71.071 | 46.388 | 0.65 | not run | 0.0797 | | 0.48-0.68: not measured |
  | 200,700 | `vfft` | 206.593 | 103.607 | 0.50 | not run | 0.0353 | | 0.33-0.48: not measured |
  | 388,342 | `fft` (LLR) | 1184.564 | 356.173 | 0.30 | not run | not run | | none made |

  (kt: seconds per number with 8 numbers in one thread, Fermat test with the Gerbicz check, except at 388,342
  digits, one number with the older chain. Whole PC: 12 copies together, total −1 tests per second.)

  - **Pass mark: met so far.** The verdicts of kt and PFGW agree on every pair both tested at all six sizes.
    The −1 side of the known twins of 100,448, 144,654, 200,700 and 388,342 digits came out prime with kt
    (probable prime with PFGW); every other candidate composite with both. No fallback and no failed Gerbicz
    check in any kt run (the 388,342-digit run is an LLR test with the older chain, which has no Gerbicz check).
  - **Whole PC: one prediction met, two missed, two not measured.** At 20,000 digits kt makes 0.57 of PFGW's
    rate, as in T27b. At 50,000 digits it makes 0.10 and at 100,448 digits 0.09, where 0.38 and 0.35 were the
    lowest values predicted: about a quarter of them. Twelve copies of kt together make less than one copy
    alone at these sizes (12 copies over 1 copy: 3.54 times at 20,000 digits, 0.89 at 50,000, 0.61 at 100,448),
    while PFGW's 12 copies make 3.94, 3.51, 2.79, 3.70 and 3.66 times its one copy from 20,000 to 200,700
    digits. At 100,448 digits one kt test in a 12-copy run took 947 s against 48.5 s alone. Why is T43's
    question.
  - **The sharp prediction holds in its weaker reading** (one thread, chosen during the run, see the change
    above): kt's speed against PFGW is 0.40 at 100,448 digits, 0.65 at 144,654 and 0.50 at 200,700, so the
    size that fills its transform length is the best of the three. Over all five `vfft` sizes the share of the
    length in use and the one-thread ratio run 0.77 → 0.64, 0.68 → 0.40, 0.68 → 0.40, 0.98 → 0.65, 0.71 → 0.50:
    the two move together, though not as one curve (20,000 and 144,654 digits come out the same). Even with
    the length full, kt is at 0.65 of PFGW on one thread, so the unused length is a part of the gap and not
    all of it.
  - **388,342 digits: met.** The older chain is at 0.30 of PFGW's speed on one thread (predicted 0.15-0.40):
    1,185 s against 356 s for one test of 2996863034895·2^1290000 − 1, which both call prime.
  - **PFGW on one thread: all five met.** 4.29 s (predicted 4-7), 19.3 s (18-30), 46.4 s (40-65), 103.6 s
    (75-125) and 356 s (300-500) per test.
  - **What disturbed the run, and what the logs show of it.** During the whole-PC step at 100,448 digits a
    search of the disk ran for about two minutes on the same PC, and a few light commands. That step is
    2 hours long for kt and the miss is a factor of four, so the conclusion does not hang on it, but the
    figures of that step are not clean. The first script (`logs/t39.sh`) was stopped after that step and the
    rest run as `logs/t39b.sh`; before it stopped, the first script wrote the line "=== proofs of three known
    twins" at the end of `logs/t39.log` and started the three proofs, which were stopped seconds later and
    left nothing. The proofs that count are those of `logs/t39b.log`.
  - **What it means for the order of work.** The whole-PC collapse is the larger loss by far (a factor of
    about five at 50,000 and 100,448 digits), so it comes before the choice of length; T43 measures where it
    starts and whether fewer numbers per thread avoid it. The choice of length (idea A1) comes second: read
    from the one-thread ratios, a size that wastes a quarter to a third of its length could gain up to about
    1.3 to 1.6 times (0.65 over 0.50 and over 0.40), which is a reading of these six rows and not a
    measurement. A longer table (idea S2) is only worth building with both: at the size of the largest known
    twin kt today has only the older chain, at 0.30 of PFGW on one thread.

- **Result of the proofs** (8 Dec 2026, 12:18 to 17:39 UTC, `logs/t39b.log`; certificates in
  `results/stage2/t39/certs/`). **Pass mark met: all three known twins are proved again by kt, and all three
  certificates re-check.** No run needed the fallback to `--reduce special`; all three ran with `--reduce vfft`.

  | twin | digits | −1 side | +1 side | to the verdict (in the certificate) | whole `kt test` with its own re-check | separate re-check |
  |---|---|---|---|---|---|---|
  | 15898321815·2^333645 ∓ 1 | 100,448 | prime, LLR, x = 5 | prime, Proth, a = 7 | 1,253 s | 3,124 s | 1,795 s, OK |
  | 152748736824915·2^480480 ∓ 1 | 144,654 | prime, LLR, x = 21 | prime, Proth, a = 13 | 1,735 s | 5,810 s | 3,888 s, OK |
  | 3756801695685·2^666669 ∓ 1 | 200,700 | prime, LLR, x = 5 | prime, Proth, a = 31 | 4,224 s | 11,822 s | 7,389 s, OK |

  - **How to read the times.** They are not speed measurements: the three proofs ran at once on one thread
    each, and so did the three re-checks, while light commands and (from about 13:00 to 14:35 UTC) the
    development runs of T45's card program used the same PC. "To the verdict" is the time kt stores in the
    certificate; the rest of the second column is kt re-checking its own certificate with plain GMP arithmetic
    before it reports. The last column is `software/recheck_cert.py`, run afterwards on the finished files.
  - **What it shows:** kt's own transform (`vfft`) carries a full proof of both sides at 100,448, 144,654 and
    200,700 digits, the last close to the end of its table, and an independent program confirms each
    certificate. **What it does not show:** a proof at the size of the largest known twin (taken out before
    the run, see above), or a fast proof: with the re-checks a 200,700-digit twin took about 3.3 hours of kt
    and 2 more of the separate check on a busy PC. Making the checked proof cheaper is idea S8 of the list.
  - **All of T39's predictions, counted:** whole-PC ratio 1 met, 2 missed, 2 not measured; the sharp one
    holds in its weaker reading only; 388,342 digits met; PFGW's five one-thread times met; verdicts, no
    fallback, no failed Gerbicz check, three proofs and three re-checks: met.

## T40: 8 lanes against 4 lanes for the own transform in whole-PC hunts (idea A2)

- **Name:** T40. Written 8 Dec 2026 before any run. Reason: T20 and T21 compared AVX-512 with AVX2 for the
  older chain only (AVX2 was 3-4% faster on 12 threads at 10,000 digits, at the 65 W limit). The own transform
  has not been compared: 4 lanes with AVX2 run at a higher clock but test half as many numbers per pass.
- **Runs** (`logs/t40.sh`, kt as built from commit d6d04e3, PC otherwise idle, 12 threads): at 5,000, 10,000
  and 20,000 digits, `kt hunt record --digits D --exact-digits --k-count 2e7 --depth 2^26 --max-tests N
  --seed 7 --tag t40_D_L_rR` with N = 15,360, 3,456 and 576 (about 3 minutes of tests each), once with the
  default (8 lanes) and once with `KT_SIMD=avx2` (4 lanes), in the order 8, 4, 4, 8 (two rounds). The rate is
  the −1 tests of the record divided by its test seconds. 12 runs, about 45 minutes.
- **Prediction** (a guess): 8 lanes are faster at all three sizes, by 15-45%.
- **Decision rule, fixed now:** the default changes at a size only if 4 lanes are at least 3% faster there in
  both rounds. Otherwise the default stays and the idea is closed with the numbers.
- **Pass mark.** A measurement: it fails only if a run stops with an error, reports a failed Gerbicz check left
  unresolved, or the two lane settings disagree on the count of −1 primes among the same tests.

- **Result** (8 Dec 2026, 17:39 to 18:19 UTC, straight after T39's last re-check; `logs/t40.log`, records
  `results/stage2/t40_*.json`). **Pass mark met:** all 12 runs ended at their test cap with no error, no
  fallback and no failed Gerbicz check, and both lane settings found the same number of −1 primes (49, 6 and 0).

  | digits | 8 lanes, round 1 | 8 lanes, round 2 | 4 lanes, round 1 | 4 lanes, round 2 | 4 lanes over 8, round 1 | round 2 |
  |---|---|---|---|---|---|---|
  | 5,000 | 80.83 | 84.33 | 77.29 | 77.48 | 0.956 | 0.919 |
  | 10,000 | 18.47 | 18.48 | 17.60 | 17.91 | 0.953 | 0.969 |
  | 20,000 | 2.955 | 2.972 | 3.213 | 3.274 | **1.088** | **1.102** |

  (−1 tests per second on the whole PC, 12 threads: the record's −1 tests divided by its test seconds.)

  - **Prediction missed at all three sizes.** 8 lanes are faster at 5,000 and 10,000 digits, but by 3 to 9%
    and not by the 15-45% guessed; at 20,000 digits 8 lanes are not faster at all: 4 lanes win by 9% and 10%.
  - **Decision by the rule fixed above:** at 5,000 and 10,000 digits the default stays (8 lanes). At 20,000
    digits 4 lanes were more than 3% faster in both rounds, so **the default is to change at 20,000 digits**.
    Where between 10,000 and 20,000 digits the two cross was not measured.
  - **One thread says the opposite.** The timing sample each hunt takes on one thread before it starts gives
    1.16 s per test with 8 lanes and 1.22 s with 4 at 20,000 digits: alone, 8 lanes are 5% faster there; with
    all 12 threads busy they are 9% slower. So the loss comes with the whole PC in use, which is T43's
    subject (the numbers a thread works on at once no longer fit the cache it has to itself). The change of
    default is therefore built together with T43's answer, as one rule for lanes and numbers per thread, and
    measured again as its own test; it is not switched on from these three sizes alone.
  - **Not clean in one point:** the 8-lane rounds at 5,000 digits differ by 4% (80.8 and 84.3), more than
    the other pairs (under 2%). The first run started in the same second in which the last certificate
    re-check ended, so it may have caught the end of that work; the order of the lane settings does not
    change at this size either way.

## T43: where kt's whole-PC rate falls off, and whether fewer numbers per thread cure it

- **Name:** T43. Written 8 Dec 2026 about 08:40 UTC, after T39's steps at 20,000 and 50,000 digits and before
  its later steps, T40 and this test ran. It was prompted by those two steps, so its predictions are not blind
  to them; they are blind to everything T43 itself measures.
- **What was seen (T39).** One copy of kt (`vfft`, 8 numbers per thread) against 12 copies, total −1 tests/s:
  20,000 digits 0.839 → 2.97 (3.5×); 50,000 digits 0.0935 → 0.0833 (0.89×). PFGW: 1.31 → 5.18 (3.9×) and
  0.233 → 0.818 (3.5×).
- **Guess to be tested.** The own transform keeps 8 numbers side by side, so one thread's working data is about
  8 times that of a program that tests one number per thread: at 50,000 digits (length 12,288) one buffer of
  the square is 1.6 MB per thread, several such buffers are in use, and 12 threads together need several times
  the processor's 12 MB shared cache (512 KB per core before that). Every pass of the transform then reads and
  writes main memory, and the threads share its speed. One copy alone still fits the shared cache.
- **Runs** (`software/t43_cliff.py`, `logs/t43.sh`; `kt bench` on T39's candidate lists, copies started together,
  PC otherwise idle; record `results/stage2/t43_cliff.json`): at 50,000 digits (a) `vfft` with 8 lanes, 8 pairs
  per copy, with 2, 3, 4 and 6 copies (1 and 12 copies are T39's runs of the same morning, not repeated);
  (b) `vfft` with 4 lanes (`KT_SIMD=avx2`), 8 pairs per copy, 1 and 12 copies; (c) `--reduce fft` (one number
  per thread, LLR), 4 pairs per copy, 1 and 12 copies; at 100,448 digits (d) `--reduce fft`, 2 pairs per copy,
  1 and 12 copies. About 1 to 1.5 hours. `vfft` runs the Fermat test with the Gerbicz check, `fft` runs LLR;
  both make m squarings, so the rates compare within a few per cent.
- **Predictions.**
  1. (a) The total rate of `vfft` with 8 lanes at 50,000 digits is highest at 2 to 4 copies and is there at
     least 1.5 times the 12-copy rate (0.0833). **If the rate instead keeps rising to 6 copies and only 12 is
     low, the guess is wrong** (the cause would then lie with the two threads per core or the power limit).
  2. (b) Four lanes do not cure it at this size: 12 copies with 4 lanes make between 0.9 and 1.6 times the
     8-lane rate. Reason: once the data is in main memory, the bytes moved per test are the same for 4 and 8
     lanes, and 12 threads of half the size still do not fit the cache.
  3. (c) `fft` with 12 copies at 50,000 digits makes at least 1.5 times the 12-copy rate of `vfft` (so at least
     0.125 tests/s), and its 12 copies make 2.5 to 4.5 times its one copy. This is the sharp one: the older,
     slower-per-thread chain should win on the whole PC, because its data per thread is an eighth.
  4. (d) At 100,448 digits `fft` with 12 copies makes at least 2 times its one copy.
- **Pass mark:** every run ends with exit code 0, no fallback and no failed Gerbicz check, and all copies of a
  run give the same verdicts. The predictions are reported as met or missed; they are not a pass mark.
- **Use.** If 3 holds, `--reduce auto` should choose by size and by the number of threads, and the lasting fix
  is a transform that works through its data in cache-sized blocks (two passes over main memory per transform
  instead of one per stage), which is what the yardstick programs do. That goes on the ideas list with these
  figures; the larger table (S2) is only worth its rows together with it.

- **Result** (8 Dec 2026, 18:19 to 18:51 UTC, straight after T40; `logs/t43.log`, record
  `results/stage2/t43_cliff.json`). **Pass mark met:** every run ended with exit code 0, no fallback, no failed
  Gerbicz check, and the copies of each run gave the same verdicts (the script stops if they differ).

  | size, path | copies | s per test in each copy | total −1 tests/s | times its one copy |
  |---|---|---|---|---|
  | 50,000, `vfft`, 8 lanes | 1 (T39) | 10.70 | 0.0935 | 1 |
  | | 2 | 11.79 | 0.1695 | 1.81 |
  | | 3 | 13.72 | 0.2039 | 2.18 |
  | | 4 | 15.97 | 0.2371 | 2.54 |
  | | 6 | 22.41 | 0.2659 | 2.84 |
  | | 12 (T39) | 144 | 0.0833 | 0.89 |
  | 50,000, `vfft`, 4 lanes | 1 | 11.45 | 0.0873 | 1 |
  | | 12 | 41.95 | **0.2828** | 3.24 |
  | 50,000, `fft` (one number per thread) | 1 | 14.44 | 0.0692 | 1 |
  | | 12 | 45.69 | 0.2601 | 3.76 |
  | 100,448, `fft` | 1 | 67.94 | 0.0147 | 1 |
  | | 12 | 306.6 | 0.0390 | 2.65 |

  (PFGW on the whole PC, from T39: 0.818 tests/s at 50,000 digits and 0.145 at 100,448.)

  1. **Prediction 1: missed in its first half, met in its second.** The rate is not highest at 2 to 4 copies:
     it still rises to 6 copies (0.266), and only 12 copies are low (0.083). It is at least 1.5 times the
     12-copy rate from 2 copies on (2.0 to 3.2 times). By the sentence written beforehand, "keeps rising to 6
     copies and only 12 is low" means the guess is wrong.
  2. **Prediction 2: missed, and in the good direction.** Twelve copies with 4 lanes make 0.2828 tests/s,
     3.4 times the 8-lane rate, where 0.9 to 1.6 times was predicted. Four lanes do cure it at this size.
  3. **Prediction 3, the sharp one: met.** The older chain with 12 copies makes 0.2601 tests/s (at least
     0.125 predicted), 3.1 times the 8-lane `vfft` rate, and its 12 copies make 3.76 times its one copy
     (2.5 to 4.5 predicted).
  4. **Prediction 4: met.** At 100,448 digits the older chain's 12 copies make 2.65 times its one copy (at
     least 2 predicted): 0.0390 tests/s against the 0.0126 of `vfft` with 8 lanes in T39, 3.1 times.
  - **What the runs say together (my reading after the result, not a prediction).** The sentence in
    prediction 1 that would have blamed two threads per core or the power limit does not survive run (b):
    12 threads at the same power limit run well as soon as each holds half the data. What the two good
    whole-PC settings have in common is the size of the data in use at once. One buffer of the square at
    50,000 digits is 1.6 MB per thread with 8 lanes and 0.8 MB with 4; 6 threads of 8 lanes and 12 threads
    of 4 lanes both come to 9.4 MB, under the 12 MB shared cache, and both run at 0.27 to 0.28 tests/s;
    12 threads of 8 lanes come to 18.9 MB and run at 0.083. So the guess was right about the cause (the
    shared cache) and wrong about where the edge lies: I wrote that 12 threads need "several times" the
    cache and expected the fall from 2 to 4 copies; the fall comes only when one buffer per thread no longer
    fits. It is not a clean edge either: each copy already slows from 10.7 s to 22.4 s per test between 1
    and 6 copies, and at 20,000 digits (T40), where 12 buffers of 8 lanes are 6.3 MB, 4 lanes already win
    by 10%.
  - **What a user gains today, with no new code:** at 50,000 digits `KT_SIMD=avx2` on the whole PC gives
    0.2828 tests/s against 0.0833, 3.4 times, which is 0.35 of PFGW's rate instead of 0.10. At 100,448
    digits `--reduce fft` gives 0.0390 against 0.0126, 0.27 of PFGW's rate instead of 0.09. Four lanes at
    100,448 digits were not run; by the arithmetic above 12 threads of 4 lanes would be 18.9 MB there, so
    they should not fit and 6 threads of 4 lanes or the older chain should do better. That is the next
    test's prediction, not a result.
  - **Use, as fixed above:** prediction 3 holds, so `--reduce auto` and the number of lanes should be chosen
    by size and by the number of threads. The rule (which lanes, how many threads, which chain, from the
    transform length and the cache size) is built next and gets its own pre-registered test at 20,000,
    50,000 and 100,448 digits; T40's change of default at 20,000 digits goes into the same rule. The
    lasting fix stays the transform that works in cache-sized blocks.

## T44: the own transform's table extended to 500,000 digits and beyond (idea S2)

- **Name:** T44. Written 8 Dec 2026 about 13:00 UTC, before any code for it exists and while T39's proofs run.
  Asked for by the author the same day: the table "needs to be 500,000 digits if that is possible", so that the
  software can be used above the size of the largest known twin (388,342 digits) on other people's machines.
- **What kt can do today above 281,000 digits** (from the code and T39, so that the gain is clear): the older
  chain (`--reduce fft`, one number per thread) has lengths up to 131,072 with 19-bit digits, which by its own
  capacity rule is about 2.49 million bits (about 749,000 digits); T39 ran it at 388,342 digits (1,185 s per
  test, 0.30 of PFGW's speed). It has not been run above that size. `special` (GMP) has no size limit. What is
  missing above 281,000 digits is the own transform (`vfft`), whose table ends at length 49,152.
- **Change:** three new rows in `VLAYOUTS`: lengths 65,536, 98,304 and 131,072. With 19-bit digits they hold
  numbers up to about 375,000, 562,000 and 749,000 digits (with 18-bit digits 355,000, 533,000 and 710,000). No
  new kind of length: the largest known twin's size (1,290,000 bits) just misses length 65,536 at 19 bits and
  will run at 98,304 with about 0.69 of the length in use. Lengths of 5·2^j, which would fit it better, need a
  new stage in the transform and belong to idea A1.
- **Rule for the digit size of a new row, fixed now** (stricter than the rule of 7 Dec 2026, because T35's
  hunt saw a largest error of 0.106 over 1.8·10^10 squarings at a row that measured 0.059 over 1,000): the
  largest b ≤ 22 whose largest round-off error over 1,000 full-size squarings is below **0.07** under both of
  two seed streams, measured through the chain's own steps (`vsq_measure_layouts`), and again below 0.07 with a
  third seed (`vsq_layout_error_margin`). The old rows are not changed by this test.
- **Checks** (all on the author's PC, after T40 and T43 have ended; one thread unless said):
  1. At each new length: for three forms K·2^m − 1 of the largest size the row takes (K of 40 bits), 2,000
     squarings with `vfft` (8 lanes, and again with 4) give the same residue as GMP's exact arithmetic.
  2. The −1 side of the largest known twin, 2996863034895·2^1290000 − 1, and the 7 other candidates of T39's
     list for that size: `kt bench --side fermat --reduce vfft` (one group of 8, Fermat test with the Gerbicz
     check). The known K must come out a probable prime. PFGW tests the same 8 (several copies at once, it is
     a verdict run, not a timing): all 8 verdicts must agree.
  3. Timing from run 2: seconds per number for `vfft` with 8 lanes, and the same run with 4 lanes
     (`KT_SIMD=avx2`), against T39's 1,184.6 s for the older chain and 356.2 s for PFGW at this size.
- **Predictions** (guesses): all three rows take 19 bits, with errors of 0.03 to 0.06 over 1,000 squarings.
  At 388,342 digits `vfft` with 8 lanes needs 710 to 1,020 s per number (0.35 to 0.50 of PFGW's speed), so it
  is 1.15 to 1.65 times faster per number than the older chain. **The sharp one: it is faster than the older
  chain at all (under 1,185 s).** One group of 8 at this length is about 12.6 MB, more than the processor's
  whole shared cache, so this is not certain; if it fails, the new rows are a capability without a gain on
  this PC, and that is what will be reported. Four lanes: within 0.8 to 1.3 times the 8-lane time per number.
- **Pass mark:** check 1 exact at every new length and both lane counts; in check 2 the known K a probable
  prime, all verdicts agreeing with PFGW, no failed Gerbicz check left unresolved, fallbacks counted and
  reported; all existing tests of kt-core and kt-cli still pass. The timings are a measurement and pass
  whatever they are.
- **Rule for `--reduce auto`, fixed now:** above 281,000 digits `auto` takes `vfft` only if check 3 shows it
  faster per number than the older chain on one thread; otherwise `auto` keeps the older chain there and
  `vfft` stays available by name. Which arithmetic and how many threads to use on a whole PC at these sizes is
  not decided here; that follows T43.
- **What this test does not show:** that a twin of this size can be found in reasonable time with kt (T39 says
  it cannot yet compete on a whole PC), or that a proof with a certificate at this size has been run (the
  388,342-digit proof was taken out of T39; it takes many hours of GMP arithmetic).

## T45: timing trial, batched squarings of K·2^m − 1 on the graphics card (idea C1)

- **Name:** T45. Written 8 Dec 2026 about 13:05 UTC, before any code for it exists. Decided by the author the
  same day ("I don't see the GPU being used effectively at the moment. We need a new approach"; a trial with a
  go or stop rule first). The design follows what was read that day in the published card programs
  (`research/stage2_speedups.md` Section 11); no code of theirs is used.
- **What is built, and only this** (a throwaway crate `kt-gpu-spike` beside `kt-spike`, not part of `kt`): a loop
  of modular squarings of a batch of B numbers K·2^m − 1 of the same m on the card, each number kept as
  residue·2^m and reduced with the fold of T19 (T = H·2^m + L → H + K·L). Exact integer transform with two
  31-bit primes (127·2^24 + 1 and 15·2^27 + 1) and 32-bit Montgomery arithmetic; zero-padded power-of-two
  length; the lanes of one transform index side by side; nothing moved between card and host per squaring.
  One more kernel for the product of two residues (the Gerbicz check needs it), timed apart. Kernels in
  OpenCL, compiled at run time, called from Rust (the published programs for this kind of work all use it, and
  it runs on other makers' cards; if the OpenCL route fails on this PC for a reason outside the kernels, CUDA
  is the fallback and that is reported). Left out: 3^K, the Gerbicz check itself, checkpoints, the +1 side,
  any hunt.
- **Sizes, lengths, digits, batch:**

  | digits | bits m | length | digit bits | batch B to start from |
  |---|---|---|---|---|
  | 10,000 | 33,178 | 4,096 | 17 | 256 |
  | 50,000 | 166,096 | 16,384 | 21 | 64 |
  | 100,448 | 333,645 | 32,768 | 21 | 32 |

  B is varied from a quarter to four times these values; the best B per size is the result.
- **Correctness comes first.** At each size, for 4 numbers (one with K near 2^47, one with all digits at their
  largest value at the start): 1,000 squarings on the card give, bit for bit, the residues of exact arithmetic
  on the processor (GMP). No timing counts before this passes.
- **Measurement:** PC otherwise idle; the time of 2,000 squarings of the batch after 200 to warm up, three
  rounds, the median; µs per squaring per number; from it tests per second as 1 / (µs × m), which leaves out
  the Gerbicz check (its cost is given from the timed product kernel) and the start of the chain. The card's
  power draw during the run as its own sensor reports it, so that tests per joule can be given beside tests
  per second.
- **Yardsticks, already measured (T27b, T39), whole PC, −1 side:** 18.9 tests/s at 10,000 digits (kt); 0.818
  at 50,000 and 0.145 at 100,448 digits (PFGW, the faster program there; kt makes 0.083 and 0.013).
- **Predictions** (from the reader's scaling of published timings, which is uncertain by about a factor of
  two; mine are the ranges): 0.3 to 1.2 µs per squaring at 10,000 digits (25 to 100 tests/s); 1.2 to 4.5 µs at
  50,000 (1.3 to 5 tests/s); 2.5 to 9 µs at 100,448 (0.33 to 1.2 tests/s). The best batch is larger than the
  starting value at 10,000 digits and near it at the other two. The carries and the fold together take more
  time than the two transforms at 10,000 digits and less at 100,448.
- **Go or stop, fixed now.** **Go** (build the card path into `kt`: the Fermat test with the Gerbicz check on
  the card, the proofs on the processor) if the card makes at least **twice** the yardstick at both 50,000 and
  100,448 digits, that is at least 1.64 and 0.29 tests/s. **Stop** if it makes less than the yardstick at
  either. In between, the numbers are put to the author with the cost of the build. The 10,000-digit figure is
  reported and does not decide. Tests per joule are reported and do not decide.
- **Pass mark:** the correctness check above at all three sizes and every batch size used for a timing.
- **What the trial does not show:** a full test on the card, a hunt, or the rate with the processor testing at
  the same time. After it, and whatever its result, the same kernels are the starting point for the
  cyclotomic form (Section 10 of the notes), which is a separate decision.
- **Changes before the run** (8 Dec 2026, about 13:55 UTC, written with the code and before anything ran on
  the card):
  - **The top of the reduction.** After the fold the value is about K times too large. `kt` removes that on
    the processor with one short division by K per number (T19). The trial removes it with a second, short
    Montgomery step of five digits instead (take the lowest five digits of the folded value, drop them, add
    them times K·2^e five digits below the top): no division on the card. So the residue is kept as
    residue·2^(s + 5·d) with s the digit boundary at or below m, and not as residue·2^m. The cost is of the
    same kind (one sweep with a small constant) and the check against GMP repeats exactly this recurrence.
  - **Digits are left a little above 2^d.** Instead of a carry that runs along the whole number, every digit
    passes its carry to the next, twice; the value stays exact and, on the −1 side, nothing is ever negative.
  - **"All digits at their largest value at the start"** is read as the start value N − 2^s (every digit below
    the boundary at its largest value, the top digits those of K·2^e − 2). A start value with the top digits at
    their largest too is not a residue (it is far above N) and is not tried.
  - **The four checked numbers** are: K = 15898321815 with a random start; K = 2^47 − 1 with a random start;
    K = 2^47 − 3 with the start N − 2^s; a random K with the start N − 1. The other numbers of a batch have
    random K above 2^40 and random starts. The m of the table is used for all of them (the numbers need not be
    prime: only the arithmetic is timed).
  - **Where the crate sits.** `generator/kt-gpu-spike` is its own workspace and not a member of `kt`'s: it
    needs an OpenCL driver, which the build machines of the main workspace do not have.
  - **Order.** T45's timing runs right after T43, before T44 (the table); its code is written and checked for
    correctness while T39's proofs run, which are not speed measurements.
- **State before the registered run** (8 Dec 2026, 14:33 UTC; the proofs of T39 were still running on the
  processor, so no figure below counts):
  - **The code exists and the correctness check passes** at the three sizes with the starting batch sizes
    (256, 64, 32) and with a batch of 4: 1,000 squarings of the four numbers agree with GMP bit for bit, and so
    does one product. The arithmetic of the design was first checked exactly in a small Python model (25
    cases), then by a processor model in the crate against GMP, then the kernels against that model entry for
    entry at a small size (`model`, `trace`, `check` in the program).
  - **What was tuned on development runs, and is now fixed for the registered run.** The layout of the passes
    (how many transform stages each kernel does): passes of 16 values, with the two or three middle stages in
    the kernel that also squares; passes of 32 values were three to four times slower. Work-group size 64. One
    kernel for rebuilding, carries, fold and the second step, where the first version had two; and a first
    pass that reads the digits once and skips the zero half. Per size: 10,000 digits 4+4+2 stages and 2 in the
    middle; 50,000 digits 4+4+3 and 3; 100,448 digits 4+4+4 and 3.
  - **Development figures, not counting** (processor busy with two proofs, 1,000 squarings, starting batch
    sizes): about 0.47, 2.0 and 4.0 µs per squaring per number at the three sizes. Larger batches than the
    starting ones were slower in these runs (1,024 at 10,000 digits; 128 at 100,448).
  - **Additions to the measurement.** The three rounds take well under a second each, too short for the
    card's power sensor, so after them the same loop runs for 12 more seconds for the power reading, and its
    own time per squaring is printed beside the rounds' (it is not checked against GMP; the three rounds are).
    The check of the pass mark runs before every timing, at every batch size. The time of each part is taken
    by running that part alone for 2,000 repetitions.
  - **How it runs:** `logs/t45.sh`, started by a waiting script 30 seconds after T43's script ends; batch
    sizes 64 to 1,024, 16 to 256 and 8 to 128 at the three sizes (a quarter to four times the starting values).

- **Result** (8 Dec 2026, 18:51 to 19:17 UTC, straight after T43, PC otherwise idle; `logs/t45.log`; the
  program as built from commit 40ee767; RTX 4070, driver 621.14). **Pass mark met:** at all 15 settings
  (three sizes, five batch sizes each) 1,000 squarings of the four numbers agree with GMP bit for bit, so
  does the product, and so do the residues after each timed run (6,200 squarings).

  | digits | batch | µs per squaring per number (median of 3 rounds) | tests/s | times the yardstick | the 12-second run, µs | card, W |
  |---|---|---|---|---|---|---|
  | 10,000 | 64 | 1.089 | 27.7 | 1.5 | 0.967 | 120 |
  | | 128 | 0.570 | 52.9 | 2.8 | 0.608 | 163 |
  | | 256 | 0.458 | 65.8 | 3.5 | 0.467 | 188 |
  | | **512** | **0.389** | **77.4** | **4.1** | 0.390 | 198 |
  | | 1,024 | 0.581 | 51.9 | 2.7 | 0.581 | 200 |
  | 50,000 | 16 | 4.216 | 1.43 | 1.7 | 4.352 | 120 |
  | | 32 | 2.466 | 2.44 | 3.0 | 2.671 | 196 |
  | | 64 | 1.960 | 3.07 | 3.8 | 2.355 | 200 |
  | | **128** | **1.699** | **3.54** | **4.3** | 1.705 | 197 |
  | | 256 | 2.360 | 2.55 | 3.1 | 2.463 | 200 |
  | 100,448 | 8 | 8.625 | 0.348 | 2.4 | 8.932 | 148 |
  | | 16 | 4.772 | 0.628 | 4.3 | 4.842 | 180 |
  | | 32 | 3.926 | 0.763 | 5.3 | 4.709 | 200 |
  | | **64** | **3.461** | **0.866** | **6.0** | 4.563 | 200 |
  | | 128 | 4.712 | 0.636 | 4.4 | 4.948 | 200 |

  (Yardsticks: 18.9, 0.818 and 0.145 tests/s on the whole processor. Tests/s is 1 / (µs × m), as registered:
  no Gerbicz check and no start of the chain in it.)

  - **Go or stop: go.** The card makes 3.54 tests/s at 50,000 digits (1.64 needed) and 0.866 at 100,448
    (0.29 needed): 4.3 and 6.0 times the yardstick, where twice was the mark. With the slower 12-second
    figure at 100,448 digits (see the open point below) it is 0.657 tests/s, 4.5 times: still go.
  - **Predictions.** The three ranges: all met (0.389 µs in 0.3-1.2; 1.70 in 1.2-4.5; 3.46 in 2.5-9).
    Best batch: larger than the starting value at 10,000 digits, met (512 against 256); "near it" at the
    other two, missed: the best batch is twice the starting value at both (128 and 64). Carries and fold
    against the transforms: missed at 10,000 digits (they take 0.07 µs against 0.31 for the transforms, a
    fifth of the squaring, where I expected more than half), met at 100,448 (0.63 against 3.9).
  - **Per joule** (reported, does not decide). Card alone, by its own sensor, at the best batch: 0.39 tests
    per joule at 10,000 digits, 0.018 at 50,000 and 0.0033 to 0.0043 at 100,448 (12-second run and rounds).
    The processor's yardstick at its 65 W limit: 0.29, 0.0126 and 0.0022. So the card does 1.3, 1.4 and 1.5
    to 1.9 times the work per joule, counting only the card's and the processor's own draw, not the rest of
    the PC, and not the one processor thread that feeds the card.
  - **The product kernel** (for the Gerbicz check) takes 1.25 to 1.65 times a squaring at every setting
    (about 1.45 times at the best batches), so a check every few hundred squarings costs well under 1%.
  - **Against `kt` itself** (not the yardstick program): kt's best whole-PC rates today are 18.9 tests/s at
    10,000 digits, 0.283 at 50,000 (4 lanes, T43) and 0.039 at 100,448 (older chain, T43). The card's
    squaring loop is 4, 12.5 and 17 to 22 times those.
  - **Open point: two timings of the same loop disagree at some settings.** At 100,448 digits with batch 64
    the three rounds give 3.46 µs, the 12-second run that follows gives 4.56 µs, and the parts timed alone
    afterwards add up to 4.54 µs, more than the whole squaring of the rounds. The same at 50,000 digits with
    batch 64 (1.96, 2.36, 2.35) and at 100,448 with batch 32; at the best batches of 10,000 and 50,000 digits
    the two agree within 1%. **Follow-up run, outside the registered ones** (19:18 UTC, same program, same
    setting, 12 rounds in a row and no 12-second run): all 12 rounds took 0.442 to 0.445 s, so the card does
    not slow down over five seconds of steady work, and 3.46 µs is repeatable; the parts timed afterwards
    again came to 4.52 µs. So the slower state comes after the pause in which the processor checks the
    residues (and the residues are read back from the card), not from heat or the power limit building up.
    What causes it is not known. It matters for the build, because a real test also reads residues back at
    its checkpoints; a diagnostic that separates the pause, the read-back and the processor's load is run
    with T46's build. Until then the cautious figure at 100,448 digits is 0.66 tests/s and the registered
    one 0.87.
  - **The open point, followed up the same evening** (19:31 to 19:49 UTC, PC idle, a diagnostic mode `probe`
    and one extra printout added to the trial program; none of these runs is a registered measurement).
    All at 100,448 digits, batch 64, 2,000 squarings per round:
    - Steady work: 3.45 to 3.49 µs in every round of every run (over 60 rounds), in one burst of 20,000
      squarings (3.48), and while the power sensor was being read every 0.4 s (3.49).
    - After a pause of 5, 20 or 90 seconds (quiet, or one processor thread busy, or GMP arithmetic), the
      first round takes 5.0 to 6.0 µs and the second is back at 3.46: the card needs about a quarter of a
      second to wake. Reading the residues back costs nothing measurable.
    - The parts alone: transforms 2.81 to 2.83 µs, carries and fold 0.62, together 3.44, which is the whole
      squaring; the product 5.03 µs, 1.45 times a squaring.
    - **The registered setting repeated exactly, twice:** rounds 3.46 and 3.48 µs, the 12-second run 3.47
      and 3.48 µs at 197 W, parts as above. The slower state of the registered run (4.56 µs in the
      12-second run, transforms alone 3.9 µs, card at 200 W) did not come back in any of these runs.
    - **Reading:** the registered rounds stand (3.46 µs, 0.866 tests/s, 0.0044 tests per joule at 197 W, 2.0
      times the processor's). The slower 12-second figures of the registered run at some settings were a
      disturbance during that half hour whose source I could not identify afterwards (something else using
      the card at the time is the likeliest; the card stood at its 200 W limit in exactly those runs). The
      per-part figures in the registered table's log for those settings are affected by it too. For the
      build it leaves one fact: after any pause the first quarter second is slow, so a test should not let
      the card idle between its steps.
  - **Against the development figures** (which did not count): 0.47, 2.0 and 4.0 µs then; 0.39, 1.70 and
    3.46 µs now, with the PC idle and the larger batches.
  - **What follows.** By the rule the card path is built into `kt` (Fermat test with the Gerbicz check on
    the card, proofs on the processor). Before that: T46, the yardstick for the second form, because the two
    forms should share the kernels and T46 says how much the second form is worth on this card.

## T46: yardstick for the second form: ctwin's Cyclo on this graphics card

- **Name:** T46. Written 8 Dec 2026 about 14:40 UTC, before the program was fetched or built. Decided by the
  author the same day: the second mode (twins b^(2^n) − b^(2^(n−1)) ± 1) stays on the route, and a yardstick
  run of the finders' public program comes before any design work for it.
- **The program:** Cyclo from `github.com/galloty/ctwin` (Yves Gallot, MIT licence), built from its source,
  unchanged, with its own makefile's command; the commit is written into the result. It is a yardstick as PFGW
  and PRST are: run in place, outside this repository, none of its code used. It tests the +1 member only.
- **What is run** (after T45's measurement, PC otherwise idle):
  - n = 13 (numbers of about 240,600 bits, 72,400 digits): a file of 64 values of b, the first one
    691595760 (the b of a known twin on the Prime Pages' list), the others the next 63 even numbers above it.
  - n = 14 (about 481,100 bits, 144,800 digits): 32 values of b from 691595760 upward in the same way.
  - The batch size is the program's own choice (it tunes itself).
  - For comparison, T45's trial program at the same two sizes in bits for K·2^m − 1: m = 240,561 at length
    32,768 and m = 481,122 at length 65,536 (two sizes added to the trial program; its correctness check at
    both comes first, as in T45).
  - PFGW on the processor, one thread each: the +1 member for 691595760 and three other b of the n = 13
    file, and the −1 member for 691595760, for the verdicts and for what a general program needs today.
- **Measured:** the µs per squaring the program prints; the wall time of each file and from it +1 tests per
  second; the card's power from its own sensor; the same for the trial program's two sizes; PFGW's seconds.
- **Pass mark:** Cyclo reports the +1 member of 691595760 at n = 13 as a probable prime and the three others
  as PFGW does; PFGW reports both members of 691595760 as probable primes. If the pass mark fails, no speed
  figure is used until the cause is known.
- **Predictions** (from T45's development figures of about 60 picoseconds per word and prime for the trial
  program, taking Cyclo at 0.6 to 1.2 times that; my arithmetic):
  - n = 13: 8,192 words × 3 primes; 0.8 to 1.8 µs per squaring per number; 2.3 to 5.2 tests per second.
  - n = 14: 16,384 words × 3 primes; 1.6 to 3.6 µs; 0.58 to 1.3 tests per second.
  - The trial program at the same bits: about 4 µs (1.0 tests/s) and about 8.5 µs (0.24 tests/s).
  - **Sharp:** at both sizes a +1 test of the second form is at least twice as fast on this card as the
    trial's test of K·2^m − 1 of the same size in bits.
- **What it is for.** It gives the bar a mode of ours has to reach, and it measures the claim the mode rests
  on ("less work per number of the same size", so far only counted in words: Section 12 of the notes). **If
  the sharp prediction fails** (less than twice), the case for the second mode is weaker than assumed and is
  put to the author before any design work. With ctwin's own density constants the result also gives a rough
  count of card-days per expected twin at n = 13 and n = 14 (their model, not checked by us).
- **What it does not show:** the −1 test on a card, the sieve, the proofs, or a search.

- **Result** (8 Dec 2026, 19:49 to 20:21 UTC, PC otherwise idle; `logs/t46.log`, assembled from the programs'
  own output files). Cyclo: ctwin commit 6960510 (3 May 2024), built with the command of its
  `cyclo/Makefile_win64` (g++ 16.2.0), source unchanged, kept outside this repository; it calls itself
  cyclo 24.4.1. **Pass mark met:** Cyclo reports the +1 member of 691595760 at n = 13 as a probable prime
  and the three next values (691595762, 691595764, 691595766) as composite, as PFGW does; PFGW reports both
  members of 691595760 as probable primes (3-PRP). The trial program's check passes at both new sizes and
  every batch size timed (1,000 squarings of four numbers and one product agree with GMP; so do the
  residues after each timed run).

  | size | program | what was run | µs per squaring per number | tests/s | card |
  |---|---|---|---|---|---|
  | n = 13, 240,561 bits | Cyclo, +1 member | 64 values of b, one batch, 21 s (21.7 s wall on a second run) | 1.36 from the run; 1.67 printed by its tuning step | **3.0** | 189 W |
  | same bits, K·2^m − 1 | trial program, length 32,768, batch 64 | squaring loop only | 3.45 | **1.21** | 197 W |
  | n = 14, 481,122 bits | Cyclo, +1 member | 64 lanes, one batch, 68 s | 2.21 from the run; 2.58 printed | **0.94** | 190 W |
  | same bits, K·2^m − 1 | trial program, length 65,536, batch 32 | squaring loop only | 10.18 | **0.204** | 192 W |

  The trial program's other batch sizes: 4.82, 3.95, 3.45, 4.72 µs at batches 16, 32, 64, 128 (n = 13 bits);
  13.43, 11.18, 10.18, 12.65 µs at batches 8, 16, 32, 64 (n = 14 bits). PFGW, one thread: 18.3 s for each
  of the five tests (four +1 members and the −1 member of 691595760).

  - **The sharp prediction: met at both sizes.** A +1 test of the second form runs 2.5 times as fast as the
    trial's test of K·2^m − 1 of the same bits at n = 13 (3.0 against 1.21 tests/s) and 4.6 times at n = 14
    (0.94 against 0.204); at least twice was predicted. The comparison leans against the second form:
    Cyclo's figure is a whole test with its Gerbicz-Li check, the trial's is the squaring loop alone.
  - **The other predictions.** Cyclo's µs per squaring: 0.8-1.8 predicted at n = 13, 1.36 measured (1.67 in
    its tuning step): met. 1.6-3.6 at n = 14, 2.21 (2.58): met. Tests per second: 2.3-5.2 and 0.58-1.3
    predicted, 3.0 and 0.94 measured: met. The trial program: about 4 µs predicted at the first size, 3.45
    measured (better); about 8.5 µs at the second, 10.18 measured (worse, 0.204 tests/s against 0.24).
  - **Where the gain comes from: fewer words, not faster words.** At n = 13 Cyclo works on 8,192 words in
    three primes per number, 24,576 word-primes, and takes 1.36 µs: 55 picoseconds each. The trial works on
    32,768 words in two primes, 65,536 word-primes, and takes 3.45 µs: 53 picoseconds each. So on this card
    the two programs do the same work per word and prime, and the second form wins by needing 2.7 times
    fewer of them: its transform has no zero half and no unused part of its length. This is the claim of
    Section 12 of the notes, now measured.
  - **What it says about our own form.** Of the 32,768 words at n = 13's size, only 11,460 hold digits; the
    square needs twice that, 22,920, and the next power of two wastes 30% of the length. Lengths of 3·2^k
    (24,576 here) would recover that part. Dropping the zero half as well would need a weighted transform
    for K·2^m ∓ 1 in whole numbers, and whether these primes allow one has not been looked at. Both go on
    the ideas list for the card path.
  - **Not as registered, and limits.**
    - "The batch size is the program's own choice" was wrong: Cyclo's batch is fixed at 64 values in its
      source; what it tunes is the size of its work chunks (it chose 32 at both sizes).
    - At n = 14 the file has 32 values, so Cyclo filled its 64 lanes by repeating the last one; the rate
      counts 64 lanes. Its first value there, 691595760, is composite at n = 14, as are the other 31.
    - The wall time of the first n = 13 run was not taken (my timing line failed); the program's own time
      (21 s) and a second run with wall time (21.7 s, tuning skipped) are given instead. The n = 14 wall
      time (72.4 s) includes the tuning step; the program's own time is 68 s.
    - The trial program's layout at length 65,536 (4+4+4 stages and 4 in the middle) was not tuned; it
      takes 2.95 times the time of length 32,768 where twice would be the plain scaling, so the 4.6 at
      n = 14 overstates the second form's gain. With plain scaling it would be about 3.1.
    - PFGW's residues and Cyclo's are defined differently and cannot be compared; only the verdicts are.
  - **What a general program needs today** (PFGW, one thread, 72,417 digits): 18.3 s for the +1 member and
    the same for the −1 member, which is what it needs for K·2^m − 1 at 100,448 digits (19.3 s, T39). Cyclo
    on the card does one +1 test per 0.33 s, 55 times one PFGW thread. PFGW on the whole PC was not run on
    this form.
  - **Card-days per expected twin, a rough count** (ctwin's density model with the reader's arithmetic of
    Section 12, not checked by us; sieve and −1 tests left out): about 7·10⁶ tests of the +1 member per twin
    at n = 13 and 2.8·10⁷ at n = 14, so at 3.0 and 0.94 tests/s about 27 and about 345 days of this card.
  - **For the route.** The sharp prediction holds, so the case for the second mode stands and it stays on
    the route after the card path for K·2^m ∓ 1. The bar for a mode of ours is 3.0 tests/s at n = 13 and
    0.94 at n = 14 on this card. The two forms can share the kernels' arithmetic (same cost per word and
    prime) but not the primes: the second form needs three primes with a cofactor divisible by 3.

## T47: a rule that picks lanes and test threads from a short trial under load (idea R1)

- **Name:** T47. Written 8 Dec 2026 about 20:25 UTC (its commit is stamped 20:27; the first version said 20:50
  by mistake), after T40 and T43 and before any code for the rule exists.
  It was prompted by those two results, so its predictions are not blind to them.
- **What is built.** In a new record hunt with `--reduce auto` on a size the own transform takes, when the user
  has set neither `KT_SIMD` nor `--threads`, `kt` runs a **load trial** before the sieve, on the hunt's first
  candidates: each of up to four settings is run for about one second with all its threads working at once,
  and the setting with the most squarings of numbers per second is taken.
  - Settings: 8 lanes on all T threads; 4 lanes on all T threads; 8 lanes on T/2 threads; 4 lanes on T/2
    threads (8 lanes only where the processor has AVX-512; T/2 only where T is at least 4).
  - A setting must beat the one listed before it by more than 2% to replace it, so that the choice is steady.
  - Only the test threads are reduced; the sieve keeps all T.
  - The choice is printed, stored in the record and kept when the tag is resumed. `KT_SIMD` or `--threads`
    given by the user switch the trial off and are obeyed as today.
  - **The older chain is not a setting.** T43 shows it does well on the whole PC, but in a hunt it runs the
    plain order with spot checks and gives up the check of every squaring. The rule does not trade that away
    by itself; `--reduce fft` stays the user's choice. Its rate is measured below for comparison only.
- **Why a trial and not a formula.** A formula from the cache size would be fitted to this one processor (T43
  already showed my arithmetic placing the edge wrongly). A trial under load measures what the hunt will see,
  on any processor, for about four seconds.
- **Runs** (after the rule is built and its unit tests pass; PC otherwise idle; hunts as in T40:
  `kt hunt record --digits D --exact-digits --k-count 2e7 --depth 2^26 --max-tests N --seed 7`, rate = −1
  tests of the record divided by its test seconds):
  - 5,000 and 10,000 digits (N = 15,360 and 3,456): the rule against 8 lanes on 12 threads forced, order
    forced, rule, rule, forced.
  - 20,000 digits (N = 576): the four settings forced, `--reduce fft` on 12 threads, and the rule; two rounds.
  - 50,000 digits (N = 96): the same six runs, one round.
  - 100,448 digits (N = 48): 4 lanes on 12 threads, 8 lanes on 6, 4 lanes on 6, `--reduce fft` on 12, and the
    rule; one round. 8 lanes on 12 threads is not run again (T39: 0.0126 tests/s with `kt bench`, about an
    hour for 48 tests); T39's figure is used and named as from another harness.
  - Expected time: about 3.5 hours.
- **Predictions.**
  1. The rule picks 8 lanes on 12 threads at 5,000 and 10,000 digits and 4 lanes on 12 threads at 20,000 and
     50,000 digits.
  2. At 100,448 digits it picks 4 lanes on 6 threads, and that setting makes 0.045 to 0.060 tests/s. (By the
     arithmetic of T43, 12 threads of 4 lanes need 18.9 MB there and 6 threads 9.4 MB. T43 already showed
     this arithmetic placing an edge wrongly once, so this is the prediction most likely to fail.)
  3. **Sharp:** at every size the rule's rate is within 3% of the best forced vfft setting measured at that
     size, and never below 8 lanes on 12 threads by more than 1% (the cost of the trial included).
  4. The gain over today's default (8 lanes on 12 threads): 1.07 to 1.12 times at 20,000 digits, 3.0 to 3.8
     times at 50,000, at least 3.5 times at 100,448.
  5. `--reduce fft` on 12 threads is below the rule's rate at 20,000 digits, within 15% of it at 50,000, and
     below it at 100,448.
- **Pass mark:** every run ends at its test cap with no error, no fallback and no failed Gerbicz check; all
  vfft runs of a size find the same number of −1 primes among the same tests; the rule's choice is in the
  record; a resumed tag keeps it (unit test). The predictions are reported as met or missed.
- **Decision rule, fixed now:** the rule becomes the default if prediction 3 holds at all five sizes. If it
  fails at a size, the rule is not switched on there until the cause is known.
- **What it does not show:** other processors (the reason for a trial is that it should carry over, but that
  is not measured here), sizes above 100,448 digits, or family hunts.

### Built, and a look before the runs (8 Dec 2026, 20:30 to 20:45 UTC)

- **As built.** `load_trial` in `kt-core/src/search.rs` (each thread builds its chain on the hunt's first
  candidates and warms it up; all start together; each counts its squarings by its own clock for one second);
  the choice by `pick_setting`; the record's new field `trial` (settings, rates, the one taken, the seconds the
  trial took); the level is set per thread (`ThreadLevel`), so the hunt's own threads run at the level taken
  whatever the process's level is. Unit tests: the 2% rule, the list of settings, the trial itself, the
  workers' level, a hunt with the trial (stored, applied, the same results as without it, kept on resume, not
  applied when the user sets threads) and the cases with no trial.
- **Not in the registration:** while T47 is measured the rule is behind a switch, `kt hunt --load-trial on`
  (default off), so that the forced runs and today's default stay what they were. "The rule" in the runs is
  that switch with neither `--threads` nor `KT_SIMD`. If the decision rule is met the default becomes on.
- **The rule's rate counts the trial:** tests divided by (test seconds + the trial's seconds), as prediction 3
  says.
- **A look before the runs, so the predictions are no longer blind to it.** To see whether one second per
  setting gives a steady choice (the processor may run faster in its first seconds under load), the trial
  alone was run 8 to 14 times in a row at each size (`load_trial_probe`, an ignored test). The choice was the
  same every time at every size: 8 lanes on 12 threads at 5,000 and 10,000 digits, 4 lanes on 12 at 20,000,
  **4 lanes on 6 at 50,000** and 4 lanes on 6 at 100,448. Single rates moved by up to about 10% between
  repeats at 50,000 digits, and the rates of the first 16 seconds were about 12% above the later ones, but
  the order of the settings did not change. So prediction 1 is already known to miss at 50,000 digits (it
  said 4 lanes on 12 threads); the predictions stay as written and are judged on the registered runs. The
  design was not changed after the look.

### Result (run 8 Dec 2026, 20:48 UTC, to 9 Dec, 02:21 UTC; written 9 Dec)

- **Pass mark: met.** All 31 runs ended at their test cap; no error, no fallback, no failed Gerbicz check
  (15,360 / 3,456 / 576 / 96 / 48 checks per run with the own transform; the older chain's runs have no
  such check). All vfft runs of a size found the same −1 primes among the
  same tests: 49 at 5,000 digits (four runs), 6 at 10,000 (four runs), none at the three larger sizes (so
  the comparison says little there). The rule's choice is in each of its seven records; the resumed tag
  keeps it (unit test `lane_trial_is_stored_applied_and_kept_on_resume`).
- **Rates** (−1 tests per second of test time, whole PC; mean of two rounds at 5,000, 10,000 and 20,000
  digits, one run otherwise; the rule's rate counts the seconds of its trial; `software/t47_summary.py`,
  `results/stage2/t47_summary.json`):

  | digits | 8 lanes × 12 | 4 × 12 | 8 × 6 | 4 × 6 | older chain × 12 | the rule | the rule took | rule / best forced | rule / 8 × 12 |
  |---|---|---|---|---|---|---|---|---|---|
  | 5,000 | 83.46 | | | | | 81.23 | 8 × 12 (twice) | 0.973 | 0.973 |
  | 10,000 | 18.51 | | | | | 18.01 | 8 × 12 (twice) | 0.973 | 0.973 |
  | 20,000 | 2.966 | **3.251** | 2.974 | 3.010 | 1.870 | 3.202 | 4 × 12 (twice) | 0.985 | 1.079 |
  | 50,000 | 0.0824 | 0.2609 | 0.2264 | **0.3251** | 0.2270 | 0.3228 | 4 × 6 | 0.993 | 3.92 |
  | 100,448 | 0.0126 (T39) | 0.0178 | 0.0187 | **0.0580** | 0.0319 | 0.0502 | 4 × 6 | 0.865 | 3.98 |

- **Predictions.**
  1. **Missed at 50,000 digits**, as the look before the runs had shown: the rule took 4 lanes on 6 threads
     there, and the forced runs say it was right to (0.325 against 0.261 tests/s for 4 lanes on 12). Met at
     5,000, 10,000 and 20,000.
  2. **Met.** At 100,448 digits the rule took 4 lanes on 6 threads; that setting made 0.0580 tests/s forced
     and 0.0502 in the rule's run, both inside 0.045 to 0.060.
  3. **Missed (the sharp one), at three of five sizes.**
     - 5,000 and 10,000 digits: the rule is 2.7% below 8 lanes on 12 threads, the setting it took (allowed:
       1%). The cause is the trial itself: 4.0 seconds in a run of about 185 (2.2%). Without the trial's
       seconds the rule's runs are at 0.994 of the forced ones at both sizes. My prediction overlooked that
       four seconds are more than 1% of the three-minute runs I had registered.
     - 20,000 and 50,000 digits: held (1.5% and 0.7% below the best forced setting).
     - **100,448 digits: 13.5% below the forced run of the very setting it took** (951.8 against 827.1
       seconds for the same 48 tests, 4 lanes on 6 threads in both). The trial's 4.4 seconds explain 0.5% of
       it. **The cause is not known.** What the records show: the rule's run was slow from its first second
       (its trial measured 14,345 squarings of numbers per second for this setting, where the look before
       the runs had about 20,000 every time, and the other three settings were as in the look) and its
       second batch of 24 tests was slower than its first. One run of each exists, so the spread between
       runs of this setting at this size is not known either.
     - An observation, not a cause shown: Windows' log of its automatic maintenance has two changes of
       state at 01:53:32 and 01:55:03 UTC; the rule's run started at 01:54:53 and its trial ran in the
       seconds between them. The log shows nothing later in the run, and I do not know what Windows did in
       that time. (The same log has six changes of state between 23:53 and 00:02 UTC, across the end of the
       4 × 12 run and the start of the 8 × 6 run at 100,448 digits, and none in the rest of the evening.)
  4. 20,000 digits: 1.079 times 8 lanes on 12 threads, **met** (1.07 to 1.12). 50,000: 3.92 times, **missed,
     above the range** (3.0 to 3.8), because the rule took 6 threads where I had expected 12. 100,448: 3.98
     times T39's figure, **met** (at least 3.5); the forced run of the same setting is at 4.6 times.
  5. The older chain on 12 threads against the rule: 0.58 at 20,000 digits, **met** (below); 0.70 at 50,000,
     **missed** (I said within 15%; it is 30% below, again because of the 6 threads); 0.64 at 100,448,
     **met** (below).
- **Decision, by the rule fixed before the run:** prediction 3 does not hold at all five sizes, so **the rule
  does not become the default now.** `--load-trial on` stays a switch. At 5,000 and 10,000 digits the cause
  of the miss is known (the trial's four seconds, once per new hunt; 0.1% of an hour). At 100,448 digits it
  is not, and T48 below is registered to find it.
- **What the runs show besides.**
  - The best setting found on this processor at 100,448 digits is 4 lanes on 6 threads: 0.058 tests/s, 4.6
    times the 8 lanes on 12 threads that `auto` uses today and 1.8 times the older chain on 12 threads. The
    rule finds this setting by itself at 50,000 and 100,448 digits.
  - **A new hunt at 100,448 digits spends ten minutes before its first test** measuring the time of one test
    on one thread (three samples of four numbers at 50.6 s per number: 608 of the forced run's 1,435
    seconds). That figure also differs from what the loaded PC does. Where a load trial has run, its rate
    could take that measurement's place (idea R1b). At 500,000 digits the measurement would take hours.
  - Halving the threads wins at 50,000 and 100,448 digits, so the own transform has no remedy of its own for
    data larger than the cache (idea R3: passes that stay inside the cache, or settings with still fewer
    threads above 100,448 digits).
- **My estimate of the time was wrong:** about 3.5 hours registered, 5 hours 33 minutes taken. The forced
  runs of 4 lanes on 12 threads and 8 lanes on 6 at 100,448 digits made 0.018 tests/s, a third of what I had
  assumed for them.
- **Records:** `results/stage2/t47_*.json` (31 hunts and the summary), `logs/t47.log`, `logs/t47.sh`.

## T48: is the rule's slow run at 100,448 digits the rule, or the run? (follow-up to T47)

- **Name:** T48. Written 9 Dec 2026 about 02:25 UTC, after T47's result and prompted by it; no run of it
  exists.
- **Question.** In T47 the rule's run at 100,448 digits took the same setting as the forced run (4 lanes on 6
  threads) and was 13.5% slower. Either (a) runs of this setting differ that much from one to the next on
  this PC, or that one run was disturbed, or (b) the rule's path costs something the forced path does not.
  The two paths differ in three things: the level is set per thread and the process stays at AVX-512; the
  sieve's pool of 12 threads stays in the process; four settings have been tried, and their memory freed,
  before the first test.
- **Runs.** The same hunt as in T47 at 100,448 digits (`--k-count 2e7 --depth 2^26 --max-tests 48 --seed 7`),
  six times: forced, rule, rule, forced, forced, rule (`logs/t48.sh`; tags `t48_100448_4x6_r1..3` and
  `t48_100448_rule_r1..3`). PC otherwise idle. About 2.5 hours. After the runs Windows' maintenance log is
  read for the same hours and reported.
- **Predictions.**
  1. The three forced runs lie within 5% of each other (fastest over slowest at most 1.05) and their mean is
     0.055 to 0.060 tests/s.
  2. The rule takes 4 lanes on 6 threads in all three of its runs.
  3. **Sharp:** the mean of the rule's three runs (trial seconds counted) is within 3% of the mean of the
     three forced runs. That is: T47's gap was that one run. (I hold this at about two in three.)
- **Pass mark:** every run ends at its test cap with no error, no fallback and no failed Gerbicz check.
- **Decision rule, fixed now.**
  - Prediction 3 holds and the forced runs are within 5%: the rule becomes the default (`--load-trial` on) at
    all sizes. This reads T47's clause "not switched on there until the cause is known" as satisfied at
    5,000 and 10,000 digits by the known cost of four seconds per new hunt; that reading is mine.
  - The rule's mean is more than 3% below the forced mean and the forced runs are within 5%: the rule's path
    costs something at this size. It stays a switch until the cause is found among the three differences
    above, each with its own run.
  - The forced runs themselves differ by more than 10%: the setting is unsteady on this PC at this size and
    the rule is not shown to be at fault. The rule becomes the default; the unsteadiness goes to the ideas
    list with what was seen (threads moving between cores, other work on the PC).
  - Anything between these cases: no switch, and the result says so.
- **What it does not show:** other sizes, other processors, or why a run is slow if the forced runs differ.

### Result (run 9 Dec 2026, 02:26 to 04:59 UTC; written 9 Dec)

All six hunts ran to their cap of 48 tests with every check passed, no fallback and no probable prime.
`software/t48_summary.py` gives (`results/stage2/t48_summary.json`):

| Run | Start (UTC) | Test seconds | Tests per second |
|---|---|---|---|
| forced 4x6, 1 | 02:26 | 1,113.8 | 0.0431 |
| rule, 1 | 02:55 | 862.2 | 0.0554 |
| rule, 2 | 03:20 | 864.3 | 0.0553 |
| forced 4x6, 2 | 03:45 | 936.9 | 0.0512 |
| forced 4x6, 3 | 04:11 | 868.2 | 0.0553 |
| rule, 3 | 04:35 | 815.3 | 0.0586 |

Forced: mean 0.0499, fastest over slowest 1.283. Rule: mean 0.0564, fastest over slowest 1.060 (the rule's
figure includes its trial's seconds). Rule mean over forced mean: 1.131.

- **Prediction 1 (forced runs within 5%, mean 0.055 to 0.060): missed.** They differ by 28%, and the mean is
  0.0499. Only the third forced run reached the range.
- **Prediction 2 (the rule takes 4 numbers per thread on 6 threads every time): met**, three of three.
- **Prediction 3 (rule mean within 3% of forced mean): missed as written**, on the side that does not count
  against the rule: the rule's runs were 13% faster on average. The fair reading is that the two cannot be
  told apart here: the fastest forced run (0.0553) equals two of the rule's runs to three figures.
- **Decision, by the rule registered above:** the forced runs differ by more than 10%, so the setting is
  unsteady on this PC at this size and the rule is not shown to be at fault. **The rule becomes the default**
  (`kt hunt` runs the load trial unless `--load-trial off`, `--threads` or `KT_SIMD` is given). T47's slow
  rule run at this size (0.0502) lies inside the spread seen here (0.0431 to 0.0586) and needs no cause of
  its own.

What else was seen:

- **The PC was in light use a couple of times during the runs** (mail and a letter), at times not recorded.
  So the 28% is an upper bound on the program's own unsteadiness, not a clean figure for it. The runs were
  not repeated: the decision does not depend on which runs were touched.
- **The Windows maintenance log** shows two changes of state at 03:13:24 UTC (during rule run 2, which was not
  slow) and nothing else in these hours. It does not explain the slow first forced run.
- **The trial's own figure wanders more than the hunt does.** For the setting taken it read 18,722, 19,132 and
  14,404 squarings per second in the three rule runs, and the run with the lowest reading was the fastest
  hunt. The choice was the same each time because the other settings were far behind (4,278 to 6,610), but a
  trial of one second per setting is a poor estimate of the rate itself. This matters for idea R1b (taking
  the test time from the trial): it would need a longer or repeated reading.
- **The forced runs sped up in order** (0.0431, 0.0512, 0.0553) while the rule's runs between them did not
  move the same way. No cause is known; it goes to the ideas list with the unsteadiness.

## T49: short trials of ways to do the card's arithmetic (idea C2, before the card path is built)

Registered 9 Dec 2026, about 05:40 UTC, before any variant was written.

- **Why:** T45 timed one way of squaring on the card: two 31-bit primes, digits of 17 or 21 bits, the product
  zero-padded to twice the length, Montgomery products in every butterfly. The author asked for several ways
  to be tried with short tests before the card path is built on one of them. Two research reports of today
  (in `research/prior_work.md`, section "Card arithmetic, 9 Dec 2026") name what other programs and other
  fields do.
- **Baseline, measured again today** with T45's code, its tuned pass layouts and work-group size 64, 2,000
  squarings three times (each run under a second): 0.3916, 1.7103 and 3.4834 µs per squaring per number at
  10,000, 50,000 and 100,448 digits (batches of 512, 128 and 64), which stand for 77.0, 3.52 and 0.860 tests
  per second. Of that the transforms take 0.3126, 1.3712 and 2.8355 µs (80 to 81%), the rebuild, carries and
  fold 0.0742, 0.3239 and 0.6141.
- **The variants, in the order they are tried.** Each is built in the trial program (`generator/kt-gpu-spike`,
  not part of `kt`), must agree with GMP in the program's own check after 6,200 squarings before its time
  counts, and is timed exactly as the baseline (same sizes, batches and 2,000 squarings three times).
  - **A. Cheaper butterflies:** the twiddle factors get a precomputed quotient (Shoup's product: three 32-bit
    multiplications in place of Montgomery's four, one of them 64 bits wide) and values are left unreduced
    below 2p where that is safe (Harvey's lazy butterflies).
  - **B. Three primes and digits of about 41 bits, signed, at half the transform length.** Three 31-bit primes
    hold 93 bits. With signed digits a coefficient of the square is a sum of 2^12 to 2^14 products of random
    sign; its typical size is over a hundred times below the bound, the worst case is 1.5 bits above it. So
    this variant is exact with overwhelming probability, not always, and leans on the Gerbicz check of every
    chain as the processor's floating-point transforms do. Work per squaring: three primes at half the length
    against two at the full length, 0.75 of the butterflies, and half as many coefficients to rebuild, each
    with wider arithmetic.
  - **C. Pass layouts and batch sizes tuned again** for the best of A and B, and whole small transforms kept in
    the card's local memory where they fit.
- **Predictions**
  1. A lowers the transform part by 10 to 25% at all three sizes and leaves the other part unchanged.
  2. B on top of A lowers the time per squaring by a further 15 to 35% at 50,000 and 100,448 digits. At
     10,000 digits (digits of 17 bits today, so less padding to save) I do not predict a gain.
  3. B never fails the check in these trials (some hundred thousand squarings in all).
  4. The best combination reaches 1.15 tests per second at 100,448 digits (1.33 times the baseline) or more.
     The sharp one: if it stays below 1.0, the gain is not worth the wider arithmetic and the card path is
     built on the baseline's arithmetic with A only.
- **Decision rule:** a variant is kept if it lowers the time per squaring by 5% or more at 50,000 and 100,448
  digits and loses nothing at 10,000. The two or three best combinations then go into one longer test (whole
  checked chains on real candidates, at most about an hour in all), registered on its own.
- **What it does not show:** a whole hunt (sieve, start values, reading back), the power drawn (read in the
  longer test), cards of other makers, sizes above 100,448 digits.

### Result, variant A (9 Dec 2026, about 06:30 UTC)

Built behind `--mul shoup` in the trial program; the baseline's kernels are unchanged and stay the default.
Every run of both kinds agreed with GMP (the check of one product, and 6,200 squarings in each of 18 timing
runs); the trace mode matched the model for every number of a batch. Medians of three runs taken in turn,
µs per squaring per number:

| Size | Baseline | A | A over baseline | Transforms, baseline | Transforms, A | Ratio |
|---|---|---|---|---|---|---|
| 10,000 | 0.3935 | 0.3913 | 0.994 | 0.3135 | 0.3117 | 0.994 |
| 50,000 | 1.7144 | 1.8862 | 1.100 | 1.3812 | 1.5561 | 1.127 |
| 100,448 | 3.5092 | 3.8340 | 1.093 | 2.8514 | 3.1777 | 1.114 |

- **Prediction 1 (10 to 25% off the transform time): missed.** A gains nothing at 10,000 digits and loses 10%
  at the two larger sizes. By the decision rule A is not kept.
- **What it shows instead:** taking one multiplication and one comparison out of every butterfly changes
  nothing, and doubling the tables of twiddle factors (A stores each factor with its quotient) costs 10%. So
  the squaring on this card is not bound by its arithmetic but by what it reads and writes. A second sign of
  the same: T45's best batches (512, 128 and 64) all make the transform buffer 16.8 MB.
- **What follows:** the order of the variants changes. Next is a direct measurement (a pass with its
  butterflies taken out, and one with its table reads taken out), then the variant that makes fewer passes
  over memory by running the inner part of the transform inside the card's local memory (part of C, moved
  forward). Variant B stays on the list: its buffer is three quarters of the baseline's, which now looks like
  its main merit.
- Lazy values (kept below 2p) were part of A and are not judged apart from it.

### Result, the memory measurement and the local-memory variant (9 Dec 2026, about 08:00 UTC)

**The card is bound by memory traffic.** One outer forward pass timed three ways, µs per number: as it is
0.0467, 0.1698, 0.3417 at the three sizes; with its butterflies taken out, loads and stores only, 0.0388,
0.1569, 0.3107 (83 to 91% of the pass); with its table reads taken out 0.0451, 0.1608, 0.3216 (the tables
cost 3 to 6%). The card reports 48 KB of local memory per work-group and a largest work-group of 1,024.

**The local-memory variant** (`--local S`): the inner 2^S words of the transform of one number and one prime
are loaded into the local memory of one work-group, which does the remaining forward stages, the square and
the inverse stages there and stores the block once. At 10,000 digits (length 4,096) the whole transform is
one kernel; at 100,448 the passes over the buffer fall from 7 to 3. Medians of three runs taken in turn, µs
per squaring per number, every run agreeing with GMP after 6,200 squarings (9 baseline runs, 9 local runs and
27 screening runs; the trace mode matched the model at four layouts):

| Size | Baseline | Local | Ratio | Best setting | Tests/s it stands for |
|---|---|---|---|---|---|
| 10,000 | 0.3933 | 0.2807 (0.2736 at a batch of 1,024) | 0.714 (0.696) | all 12 stages local, 256 threads per block | 110.2 |
| 50,000 | 1.7176 | 1.4424 | 0.840 | 4 outer stages, 10 local, 64 threads | 4.17 |
| 100,448 | 3.4987 | 2.9924 | 0.855 | 4 outer stages, 11 local, 128 threads | 1.00 |

I ran the three best settings once more myself: 0.2736, 1.4443 and 3.0087 µs.

- By the decision rule the variant is kept: 16% and 14.5% faster at the two larger sizes, 29 to 30% at 10,000.
- The best batch moved up to 1,024 at 10,000 digits and stayed at 128 and 64 at the others (half and double
  were 5 to 9% slower).
- The transforms got only 18 to 20% faster at the larger sizes although the passes more than halved, so
  inside the local kernel something else now binds: its arithmetic, or how many work-groups the card runs at
  once. One outer pass of five stages is twice as slow as one of four (registers), which is why 50,000 and
  100,448 digits keep an outer pass.
- Prediction 4's lower bar (1.0 tests per second at 100,448 digits) is reached by this variant alone, by a
  hair (0.996 to 1.002). Variant B is tried on top of it next: half the length means the 50,000-digit
  transform needs one outer stage and the 100,448-digit one two.

### Result, variant B: three primes at half the length (9 Dec 2026, about 10:15 UTC)

Built on top of the local-memory variant (`--primes 3`; `src/three.rs`, `src/kernels3.cl`; the two-prime code
is unchanged). Third prime 1711276033 = 51·2^25 + 1. Signed digits of D bits, D = 33 at 10,000 digits (length
2,048) and D = 41 at 50,000 and 100,448 (lengths 8,192 and 16,384). The rebuild is Garner's with the third
digit centred, so a coefficient is exact while it stays below half the primes' product (2^91.57). A 128-bit
value is held as a low and a high word and split at once into a balanced low digit and a carry that fits 64
bits; only the rebuild, K'·t and m·K' use 128 bits. The chain is the baseline's, z to z²/R, with R the power
of the digit base next to the baseline's.

Medians of three runs taken in turn, µs per squaring per number, work-group size 64, every run agreeing with
GMP after 6,200 squarings (the agent's runs; mine below):

| Size | Two primes, local | Three primes | Ratio | Transforms / carries and fold | Setting | Tests/s |
|---|---|---|---|---|---|---|
| 10,000 | 0.2748 | 0.2246 | 0.817 | 0.1562 / 0.0851 | all 11 stages local, 64 threads, batch 1,365 | 133.8 |
| 50,000 | 1.4493 | 1.1198 | 0.773 | 0.8232 / 0.3249 | all 13 stages local, 256 threads, batch 341 | 5.39 |
| 100,448 | 3.0087 | 2.2470 | 0.747 | 1.7299 / 0.4723 | 4 outer stages, 10 local, 64 threads, batch 85 | 1.33 |

I ran the check and the timing once more myself at the three settings: 0.2253, 1.1173 and 2.2619 µs, all
agreeing with GMP (1,000 squarings and one product in the check, 6,200 squarings in the timing).

- **Prediction 2** (a further 15 to 35% at 50,000 and 100,448 digits): met, 22.7% and 25.3%, on top of the
  local-memory variant and not on top of A, which was dropped. At 10,000 digits, where I predicted no gain,
  it is 18% faster.
- **Prediction 3** (never fails the check): met. Every run agreed with GMP: the trace against the model at
  five layouts, the checks, 45 screening runs of 1,700 squarings and the timed runs of 6,200.
- **Prediction 4** (1.15 tests per second or more at 100,448 digits): met, 1.33 (1.325 in my run), which is
  1.54 times the baseline of this morning and 9 times the yardstick of T45 (0.145).
- By the decision rule the variant is kept.
- **Room below the limit**, from the model (100 squarings of 4 numbers at each size): the largest coefficient
  was 2^69.96, 2^87.18 and 2^87.69, so 21.6, 4.38 and 3.88 bits below the limit. With the digits seen, the
  worst case would be 17.6 bits below, 0.42 above and 1.42 above. A coefficient at 100,448 digits is a sum of
  8,137 products of digits of random sign; its standard deviation is about 2^84.9, so the limit is about 100
  standard deviations away. The card does not detect a coefficient over the limit; the Gerbicz check of the
  chain is the net, and the longer test counts how often it is needed.
- **The fold kernel's digits per work item** mattered most in the tuning: 8 in place of 16 lowered the fold
  part at 100,448 digits from 0.77 to 0.47 µs, below the two-prime kernel's 0.62; 32 doubled it. Not yet tried
  on the two-prime kernel.
- At 100,448 digits one outer pass and a local block of 2^10 (2.25 µs) beat the whole transform of 2^13 per
  prime in one block (2.94); at 50,000 the whole transform in one block of 2^13 was best.
- Batches: 4/3 of the two-prime batch was best at 10,000 and 100,448 digits, double at 50,000.

**Where T49 stands.** From the baseline to the best variant: 0.3916 to 0.2253, 1.7103 to 1.1173 and 3.4834 to
2.2619 µs (ratios 0.575, 0.653, 0.649). Kept: the local-memory transform and three primes at half the length.
Dropped: cheaper butterflies. Into the longer test go the two-prime local variant and the three-prime
variant. Not tried: the fold kernel reading its residues with fewer overlapping coefficients, a shorter
second Montgomery step (J2 = 2), the weighted transform over the Mersenne fields (idea C4), lengths of 3·2^k.

## T50: whole checked tests on the card, verdicts against the processor's (idea C2, the longer test after T49)

Registered 9 Dec 2026, about 10:40 UTC, before the chain mode was written.

- **Why:** T49 timed 2,000 squarings at a time. No number has yet been taken through a whole test on the
  card. Before the card path is built in `kt` on one of T49's two kept variants, both run whole tests on real
  candidates, and the verdicts are compared with the processor's.
- **What runs.** The trial program gets a chain mode for both variants (two primes with the local-memory
  transform; three primes at half the length): for a batch of candidates K·2^m − 1 of one m, all sieved as in
  a hunt, the start value 3^K mod N from GMP, then m squarings on the card with the Gerbicz check as in
  `fermat_batch` (blocks from `gerbicz_blocks`, the check's products and its extra squarings on the card
  too), the final value read back and compared with 9. A number whose check fails is counted and tested
  again with GMP.
  - Sizes and counts, each variant: 10,000 digits, 1,365 candidates; 50,000 digits, 341; 100,448 digits, 85.
    The same candidates for both variants and for the processor.
  - The processor's verdicts for the same candidates come from `kt`'s own checked test (`fermat_batch`), run
    while the card is idle. For 4 candidates per size the card's whole final residue is also compared with a
    plain GMP chain.
  - The three-prime variant then runs 5 more batches at 100,448 digits (425 tests) with the check only, to
    count failed checks; any number it calls a probable prime there is tested on the processor as well.
  - The card's power is read with `nvidia-smi` once a second during the card runs.
  - Expected time: the card about 5 minutes per variant, the processor about 45 minutes, about an hour in
    all.
- **Predictions**
  1. Every verdict agrees with the processor's, both variants, all sizes, and the 12 whole residues agree
     with GMP.
  2. No Gerbicz check fails in either variant (1,791 chains each, and 425 more for three primes).
  3. Whole tests, with start values, checks and reading back: at 100,448 digits the three-prime variant
     reaches 1.2 tests per second or more and the two-prime one 0.9 or more. The sharp one: three primes are
     at least 1.2 times as fast as two primes in whole tests at 50,000 and 100,448 digits.
  4. The card draws under 200 W, and at 100,448 digits it does at least 5 times the processor's tests per
     joule (processor: 0.058 tests per second at 65 W).
- **Decision rule:** the card path in `kt` is built on the faster variant among those whose verdicts all
  agree and whose checks fail less often than once in 100 tests. If three primes miss the sharp part of
  prediction 3 or fail checks more often than that, the path is built on two primes. A verdict that
  disagrees with the processor's stops the build until its cause is found.
- **What it does not show:** the +1 side (the Proth test, the same chain with another start and end), a
  whole hunt with the sieve feeding the card, sizes above 100,448 digits, cards of other makers, a second
  run for run-to-run spread.
- **Any probable prime it finds** is kept in the results file with its K and m; a pair with both sides
  prime is proved with `kt` and reported at once.

### Result (9 Dec 2026, card runs about 08:30 UTC, processor runs to about 11:45 UTC)

Run as registered, by `logs/t50.sh` on the trial program's new `chain` mode: start values 3^K from GMP,
the squarings and the Gerbicz check on the card, a retest with GMP for any number whose check fails.
Whole-test speed counts start values, checks and read-back; "squaring only" is the `time` mode of the same
session. Two primes ran in its tuned batches (1024, 128, 64), the last batch filled with repeats of the
first candidates; the repeats are counted as tests and all gave the same verdict as the first run.

| Variant | Size | Candidates | Tests/s, whole | Tests/s, squaring only | Failed checks | Probable primes | Card W | Tests/J |
|---|---|---|---|---|---|---|---|---|
| two primes | 10,000 | 1,365 | 101.75 | 110.06 | 0 | 0 | 189.3 | 0.537 |
| three primes | 10,000 | 1,365 | 106.53 | 133.77 | 0 | 0 | 178.0 | 0.598 |
| two primes | 50,000 | 341 | 3.997 | 4.144 | 0 | 2 | 192.9 | 0.0207 |
| three primes | 50,000 | 341 | 4.555 | 5.382 | 0 | 2 | 177.3 | 0.0257 |
| two primes | 100,448 | 85 | 0.973 | 0.997 | 0 | 0 | 195.7 | 0.00497 |
| three primes | 100,448 | 85 | 1.182 | 1.327 | 0 | 0 | 186.5 | 0.00634 |
| three primes, 5 more batches | 100,448 | 425 | 1.194 | | 0 | 0 | 185.9 | 0.00643 |

- **Prediction 1: met.** Every verdict of both variants agrees with `fermat_batch` on the processor, and
  all 24 whole residues kept (4 per size per variant, twice the number registered) equal GMP's.
- **Prediction 2: met.** No check failed in 2,216 three-prime tests or 2,560 two-prime tests (repeats
  counted).
- **Prediction 3: missed in two of its three parts.** Three primes made 1.182 tests/s at 100,448 digits
  (1.194 over the five further batches), under the 1.2 predicted. Two primes made 0.973, over its 0.9. The
  sharp part is missed: three primes were 1.214 times two primes at 100,448 digits but 1.139 times at
  50,000, under the 1.2 predicted.
- **Prediction 4: met.** Highest mean draw 195.7 W. Against the processor's best measured setting (0.058
  tests/s at 65 W, T48) the card does 5.6 times (two primes) and 7.1 times (three primes) the tests per joule.
- **Decision, by the rule fixed above:** the card path in `kt` is built on two primes, since three primes
  missed the sharp part of prediction 3. Three primes stay a candidate for a later, separately measured
  addition: they were faster in whole tests at every size (1.05, 1.14 and 1.21 times) with the same verdicts.
- **Found:** two probable primes on the -1 side at 50,000 digits, 1099511680293*2^166096-1 and
  1099511815767*2^166096-1, by both variants and the processor. Their +1 sides are composite (Fermat test
  to base 3 with GMP, `results/stage2/t50_plus_side.json`), so no twin.
- **Proof of the chain before the run:** at a tiny size 128 candidates agreed with GMP and `fermat_batch`
  in verdict and residue; two known primes (800339819235*2^33178-1 and 15898321815*2^333645-1) were
  reported prime by both variants; a digit overwritten on the card after block 5, in the last block, inside
  the check's own squarings, at block 40 (10,000 digits) and at block 100 (100,448 digits) was caught by the
  check every time, and each such number, retested with GMP, kept its right verdict.
- **Repeated by me after the run:** three primes at 50,000 digits, 4.557 tests/s with the same two probable
  primes; two primes at 100,448 digits (one batch of 64), 0.962 tests/s.
- **Not as registered:** the processor's runs took about 3 hours, not 45 minutes. The trial program ran
  `fermat_batch` in groups of 8 on 12 threads, which made 18.99, 0.089 and 0.0124 tests/s; at 100,448 digits
  that is the setting T39 measured at 0.0126, not the best one (4 lanes on 6 threads, 0.058, T48). The
  verdicts do not depend on the setting. The speed comparison above uses the best setting, as registered.
- **Seen besides:** whole tests lose most against squaring alone where one batch is short: 20% for three
  primes at 10,000 digits (12.8 s in all, start values and read-back of one batch of 1,365), 15% at 50,000,
  11% at 100,448; two primes lose 8%, 4% and 2%. In a hunt the start values of the next batch can be made on
  the processor while the card squares, which this trial did not do. A first version of the chain held up the
  timed run with a GMP retest (680 s for one number at 100,448 digits); retests now run after the timed part.
- **Files:** `results/stage2/t50_summary.json` and the other `results/stage2/t50_*` files, `logs/t50.log`,
  `logs/t50.sh`, `logs/t50_summary.py`, `generator/kt-gpu-spike/src/chain.rs`.

## T51: fewer trips through the card's memory per squaring (idea C2, short trial)

Registered 9 Dec 2026, about 12:10 UTC, before any code for it.

- **Question:** T49 showed that loads and stores are 83 to 91% of a pass. One squaring now makes separate
  trips through the card's main memory for the forward transform, the squaring of the values, the inverse
  transform, the rebuild of the digits with carries, and the fold. How much time falls away when
  neighbouring steps share one trip: the squaring of the values inside the local-memory kernel that ends the
  forward transform and begins the inverse one, and the rebuild, carries and fold joined to the pass before
  or after them where the data allow?
- **Method:** the trial program `kt-gpu-spike`, two-prime variant with the local-memory transform (the
  variant T50 chose for the build), settings of T49. Each joined step is a switch, measured alone and
  together. Time per squaring per number from runs of 2,000 squarings, 3 rounds, median, at 10,000, 50,000
  and 100,448 digits; every timed run compared with GMP bit for bit. Baseline is read again in the same
  session (T49: 0.2748 / 1.4493 / 3.0087 microseconds).
- **Predictions:** (1) every run agrees with GMP; (2) the squaring of the values inside the local kernel
  saves at least 5% at 100,448 digits; (3) all joined steps together save at least 10% at 50,000 and at
  100,448 digits.
- **Decision rule:** a joined step is kept if it saves at least 3% at 50,000 and at 100,448 digits and
  loses nothing at 10,000. What is kept goes into the build of the card path. If the total is under 3%,
  the idea is closed for this transform and noted so.
- **What it does not show:** whole tests (T50 covers those; a kept step gets a whole-test run before it
  is used in a hunt), three primes, other cards.

### Result (9 Dec 2026, about 13:30 UTC)

Run as registered by `logs/t51.sh`. Microseconds per squaring per number, median of 3 rounds of 2,000
squarings (ratio to the baseline read first in the same session):

| Setting | 10,000 digits | 50,000 digits | 100,448 digits |
|---|---|---|---|
| baseline (T49's local-memory variant) | 0.2735 | 1.4448 | 2.9954 |
| squaring of the values in a trip of its own (`--split-sq`) | 0.3916 (1.432) | 1.8004 (1.246) | 3.7132 (1.240) |
| b1: rebuild and carries in the last inverse pass (`--join-rebuild`) | 0.2857 (1.045) | 1.4943 (1.034) | 3.0936 (1.033) |
| b2: fold in the next squaring's first forward pass (`--join-fold`) | 0.2749 (1.005) | 1.3343 (0.924) | 2.7396 (0.915) |
| b1 and b2 together | 0.2335 (0.854) | 1.2824 (0.888) | 2.6467 (0.884) |
| baseline read again | 0.2734 | 1.4460 | 2.9881 |

- **Not as registered, part (a):** T49's local kernel already squares the values between its inner forward
  and inverse stages, so there was nothing to join. The trial measured the join backwards, by taking the
  squaring out into a trip of its own.
- **Not as registered, part (b):** the fold cannot join the last inverse pass. Digit j needs coefficients j
  and Q0 + j, which lie in different columns of that pass, and a column's outputs need all 16 of its
  inputs. So (b) was built as two halves, b1 and b2. In b1 two columns below each block are done again, so
  that no carry crosses a work group. At 10,000 digits, where there is no outer pass, b1 and b2 together
  make the whole squaring one kernel.
- **Prediction 1: met.** All 18 timed runs agree with GMP bit for bit after 6,200 squarings, and all 18
  check runs (1,000 squarings and one product).
- **Prediction 2: met, read backwards.** The squaring inside the local kernel is worth 19.3% at 100,448
  digits (3.7132 against 2.9954).
- **Prediction 3: met.** Both joins together save 11.2% at 50,000 and 11.6% at 100,448 digits (14.6% at
  10,000).
- **Decision by the rule:** b1 alone is not kept (3 to 4% slower). b2 alone is not kept (it saves 7.6% and
  8.5% but loses 0.5% at 10,000 digits, against a spread of 0.04% between the two baseline reads). **b1 and
  b2 together are kept** and go into the build of the card path. The squarings alone then stand for 129.2,
  4.69 and 1.13 tests per second with two primes (T49: 110, 4.14 and 1.00).
- **Repeated by me after the run:** both joins at 100,448 digits 2.6425, at 10,000 digits 0.2333; the GMP
  check at 50,000 digits passed.
- **Seen besides:** b1 loses alone yet adds about 4% on top of b2. The settings of the joined kernels
  (`--jw 64 --jlb 8 --jlwg 132 --jtj 4`) come from short screening runs. The product of two residues is not
  joined. No whole test has run with the joins: that is owed before a hunt uses them.
- **Files:** `results/stage2/t51_summary.json`, `logs/t51.log`, `logs/t51.sh`, `logs/t51_summary.py`.

## T52: hunts on the card with `kt hunt record --device gpu` (check 6 of the card path's design)

Registered 9 Dec 2026, about 17:50 UTC, before any of its runs.

- **Question:** what does a real hunt make on the card, with the sieve, the start values, the checks, the
  read-backs and the follow-up of probable primes all in it, and does a hunt on the card find and prove a
  twin as the processor's hunts do?
- **Method:** the product program, three new tags, nothing else running:
  1. `--digits 10000 --device gpu --twins 1` (seed 52): to its first proven twin.
  2. `--digits 50000 --device gpu --minutes 8` (seed 52).
  3. `--digits 100448 --device gpu --minutes 10` (seed 52).
  The rate is the -1 tests of the session divided by the wall seconds of its test phase (the session's
  seconds less the sieve's and the trial's), from the record.
- **Predictions:** (1) run 1 ends with a twin proved on both sides with its certificate, in under 2 hours
  (about 300,000 tests are expected for one twin at this size); (2) test-phase rates of at least 105, 4.1
  and 0.98 tests per second at the three sizes (95% of the single batches seen while building: 110, 4.28,
  1.03); (3) the design's goal 3 is met: at least 3.0 at 50,000 and 0.74 at 100,448 digits; (4) no failed
  check and no number sent back to the processor in any run.
- **Decision rule:** if predictions 1, 3 and 4 hold, the card path of parts 1 and 2 stands and part 3 (the
  card's table to 500,000 digits) is next. A failed check is looked into before anything else. A rate under
  prediction 2 is recorded as a miss and its cause looked for, without holding up part 3.
- **What it does not show:** the processor hunting the same range (T50 and the build's tests compared
  verdicts), power per test (T50 read it), sizes above 100,448 digits, other cards.
- **Any twin found** is kept with its certificate and reported at once.

### Result (9 Dec 2026)

Run as registered, one after another, nothing else running. Card: NVIDIA GeForce RTX 4070.

| Run | Size | Batch (from the load trial) | -1 tests | Test phase | Rate | Probable primes (-1) | Twins | Failed checks |
|---|---|---|---|---|---|---|---|---|
| 1 | 9,999 digits (m = 33176) | 1024 | 332,177 | 2,710.8 s | **122.5 tests/s** | 706 | **1** | 0 |
| 2 | 50,000 digits (m = 166054) | 128 | 1,664 | 364.0 s | **4.57 tests/s** | 0 | 0 | 0 |
| 3 | 100,448 digits (m = 333638) | 64 | 512 | 464.9 s | **1.10 tests/s** | 0 | 0 | 0 |

- **The twin: 903674398635·2^33176 ± 1, 9,999 digits each**, proved by the hunt (LLR with x = 9, Proth with
  a = 7), certificate `results/stage2/certs/t52_10k_903674398635_33176.cert`. It came at test 332,177 (268,361
  were expected for one twin), 2,803 s (46.7 minutes) after the hunt started, sieve included. Checked again
  afterwards on its own: `kt test --reduce generic` (GMP) proves both sides, and the yardstick program PFGW
  proves both sides (N-1 and N+1 tests).
- **Prediction 1 (a twin proved, under 2 hours): met.** 46.7 minutes.
- **Prediction 2 (at least 105, 4.1, 0.98 tests/s): met.** 122.5, 4.57, 1.10.
- **Prediction 3 (goal 3 of the design, at least 3.0 and 0.74): met.** 4.57 and 1.10.
- **Prediction 4 (no failed check, nothing sent back to the processor): met.** 334,353 Gerbicz checks, 0
  failed; no rejected number in any record; all 706 probable primes of run 1 had their +1 side tested.
- **Decision, by the rule:** the card path of parts 1 and 2 stands. Part 3 is next.
- **Seen besides:** the hunt's rates are above the single batches seen while building (110, 4.28, 1.03),
  because the three stages overlap. The time per test in the test phase of run 1 includes the 706 +1 tests
  and the proof. The load trial took the table's batch at all three sizes. At the measured rates the hunt's
  own estimate of the time to one twin is about 16 days at 50,000 digits and about 270 days at 100,448
  digits (averages; the sieve depth is the processor's rule).
- **Not as registered:** `--digits 10000` without `--exact-digits` gives pairs of 9,999 digits.
- **Files:** `results/stage2/t52_10k.json`, `t52_50k.json`, `t52_100k.json`, the certificate above,
  `logs/t52.log`, `logs/t52.sh`.

## T53: the card's rows for lengths 2^16, 2^17 and 2^18 (200,700, 388,342 and 500,000 digits)

Registered 9 Dec 2026, in the evening, before any of its runs. A throwaway probe before it (rows `[4]+12`,
`[5]+12`, `[6]+12`, outer stages + local stages, batches 32, 16, 8; reverted) gave 5.66, 23.7 and 57.9
microseconds per squaring per number, every residue equal to GMP; the row at 2^15 makes 2.66.

- **Question:** which stages, work group, batch and settings of the joined kernels make the squaring
  fastest at the three lengths above the table, and does the cost per squaring keep to about twice per
  doubling of the length?
- **Method:** `kt bench --device gpu --digits N` with the settings given on the command line (part 3,
  Task 1), nothing else running. Round 1, short (200 squarings after the warm-up, each run checked against
  GMP): at each length the stage splits open with one outer pass (2^16: `[4]+12`, `[3]+13`; 2^17: `[5]+12`,
  `[4]+13`; 2^18: `[6]+12`, `[5]+13`), each with work groups of 128 and 256 and the joined kernels' columns
  at 32, 64 and 128. Round 2: the best two per length with batches of half and double. Round 3: the best
  one per length with 2,000 squarings, three times.
- **Predictions:** (1) every run's residues equal GMP; (2) the best row at 2^16 is at most 6.0 microseconds;
  (3) the best rows at 2^17 and 2^18 are at most 2.3 times the length below each (so at most 13.8 and
  31.7 if 2^16 makes 6.0); (4) 13 local stages beat an outer radix of 32 at 2^17.
- **Decision rule:** the best row of round 3 at each length goes into the card's table if prediction 1
  holds for it. If prediction 3 fails at a length, two outer passes are built (part 3, Task 2) and that
  length is screened again before its row is taken.
- **What it does not show:** whole tests or hunts at these sizes (T54), other cards, lengths of 3·2^k.

### Rounds 1 and 2 (9 Dec 2026): one outer pass is not enough at 2^17 and 2^18

Microseconds per squaring per number, 200 squarings per timed run, best setting of each split:

| Length (digits) | Split | Best of round 1 | Setting | Batches in round 2 (half, table, double) |
|---|---|---|---|---|
| 2^16 (200,700) | `[4]+12` | 5.97 | work group 256, columns 64 | 6.76, 6.24, 6.87 |
| 2^16 (200,700) | `[3]+13` | 6.68 | work group 256, columns 64 | |
| 2^17 (388,342) | `[5]+12` | 24.58 | work group 256, columns 64 | |
| 2^17 (388,342) | `[4]+13` | 14.60 | work group 128, columns 128 | 15.48, 14.61, 15.75 (work group 256, columns 64) |
| 2^18 (500,000) | `[6]+12` | 59.44 | work group 256, columns 64 | |
| 2^18 (500,000) | `[5]+13` | 54.49 | work group 128, columns 64 | 61.83, 54.75, 54.22 |

- **Prediction 1 (residues equal GMP): met** in all 52 runs that ran. Two settings (`[6]+12` with 128
  columns) were refused before running: the joined kernel would need 66,560 bytes of local memory and the
  card has 49,152.
- **Prediction 2 (2^16 at most 6.0): on the edge.** 5.97 in round 1, 6.24 for the same setting in round 2;
  runs of 200 squarings differ by about 4%. Round 3 decides.
- **Prediction 3 (at most 2.3 times per doubling): missed.** 2^17 is 2.4 times 2^16, and 2^18 is 3.7 times
  2^17.
- **Prediction 4 (13 local stages beat radix 32 at 2^17): met.** 14.6 against 24.6.
- **Seen besides:** an outer radix of 32 or 64 is what costs; the work group and the columns change little;
  the table's batch (length times batch = 2^21) is best or level at every length.
- **By the rule:** two outer passes are built (part 3, Task 2) and 2^17 and 2^18 are screened again.
- **Files:** `logs/t53.sh`, `logs/t53_r1.log`, `logs/t53_r2.sh`, `logs/t53_r2.log`.

### Round 2b and round 3, and the result (9 Dec 2026)

Two outer passes were built (part 3, Task 2) and lengths 2^17 and 2^18 screened again (37 short runs, all
equal to GMP). Best of each split, microseconds per squaring per number, 200 squarings:

| Length | Splits, best first |
|---|---|
| 2^17 | `[4]+13` 14.47, `[4,1]+12` 15.06, `[3,2]+12` 15.13, `[2,3]+12` 16.93, `[3,1]+13` 17.44, `[1,4]+12` 18.95, `[1,3]+13` 21.35 |
| 2^18 | `[4,2]+12` 30.30, `[3,3]+12` 30.87, `[2,4]+12` 32.54, `[3,2]+13` 34.17, `[4,1]+13` 34.90, `[1,4]+13` 41.34 (one pass: 54.2) |
| 2^16 | `[4]+12` 6.28, `[3,1]+12` 7.58, `[2,2]+12` 7.64 |

Round 3, 2,000 squarings per timed run, three runs each, every run equal to GMP:

| Size | Row | Batch | Work group | Three runs | Tests/s from the squarings |
|---|---|---|---|---|---|
| 200,700 digits (2^16) | `[4]+12` | 32 | 256 | 5.691, 5.669, 5.697 | 0.264 |
| 388,342 digits (2^17) | `[4]+13` | 16 | 128 | 13.815, 13.749, 13.767 | 0.056 |
| 500,000 digits (2^18) | `[4,2]+12` | 8 | 128 | 28.301, 28.254, 28.275 | 0.021 |
| 500,000 digits (2^18) | `[3,3]+12` | 8 | 128 | 28.550, 28.593, 28.576 | 0.021 |

- **Prediction 1 (residues equal GMP): met** in every run of every round.
- **Prediction 2 (2^16 at most 6.0): met.** 5.69.
- **Prediction 3 (at most 2.3 times per doubling): missed at 2^17, met at 2^18.** 2^17 is 2.42 times 2^16
  (13.77 against a limit of 13.09); 2^18 is 2.05 times 2^17. Two outer passes did not help at 2^17: its
  best split stays one radix-16 pass with 13 local stages.
- **Prediction 4: met** (rounds 1 and 2).
- **Decision, by the rule:** the three rows of round 3 go into the card's table (`[4,2]+12` at 2^18). The
  miss at 2^17 is recorded and left: the rule's second look was taken and found nothing faster.
- **Seen besides:** a pass of radix 2 as the outermost one is the worst choice at both lengths; the joined
  kernels' columns at 64 are best or level everywhere; 13 local stages lose at 2^18 against 12 with two
  passes. Short runs of 200 squarings read about 5% slower than runs of 2,000.
- **Files:** `logs/t53_r2b.sh`, `logs/t53_r2b.log`, `logs/t53_r3.sh`, `logs/t53_r3.log`.

## T54: hunts on the card at 200,700, 388,342 and 500,000 digits (check 6 of the card path's design, record sizes)

Registered 9 Dec 2026, at night, before any of its runs. The rows are T53's; the kernels at these sizes
equal their model and short checked chains pass (part 3, Task 3).

- **Question:** do whole checked tests on the card run at the three sizes above 103,552 digits, at what
  rate inside a real hunt, and do their verdicts agree with the yardstick program?
- **Method:** the product program, three new tags, nothing else running, one after another:
  1. `kt hunt record --digits 200700 --device gpu --minutes 20 --seed 54`
  2. `kt hunt record --digits 388342 --device gpu --minutes 30 --seed 54`
  3. `kt hunt record --digits 500000 --device gpu --minutes 40 --seed 54`
  The rate is the -1 tests of the session divided by the wall seconds of its test phase, from the record,
  as in T52. Afterwards the first two candidates each hunt tested are given to PFGW (probable-prime test
  of the -1 side, one thread each, the six at once), for the verdicts and for PFGW's seconds per test.
- **Predictions:** (1) every hunt ends by its time limit with a record, at least one whole batch tested
  (32, 16 and 8 tests); (2) no failed check and no number sent back to the processor; (3) test-phase rates
  of at least 0.235, 0.050 and 0.0185 tests per second (89% of the rates from T53's squarings alone: 94%
  for the test's other steps, as seen at 10,000 digits, times 95%); (4) PFGW's verdict equals the card's on
  all six candidates.
- **Decision rule:** if predictions 1, 2 and 4 hold, the card's table to 2^18 stands and `--device auto`
  may become the default (part 3, Task 5) once the save in the middle of a batch is built. A failed check
  or a differing verdict is looked into before anything else. A rate under prediction 3 is recorded as a
  miss and its cause looked for.
- **What it does not show:** a prime found at these sizes (none is expected in so few tests; all six
  compared verdicts are likely "composite", which is a weak comparison: the checks inside each test are
  what guard the verdicts), the processor hunting the same range, PFGW's best whole-PC rate (six copies at
  once is not its best setting), other cards, sizes between 500,000 and the table's end at about 828,500
  digits.
- **Any twin or probable prime found** is kept and reported at once.

### First run (9 to 10 Dec 2026): one hunt ran, two were refused before their sieve

`bash logs/t54.sh` on commit 130476a, log `logs/t54.log`.

- **200,700 digits (pairs of 200,699):** the hunt ended by its time limit with a record
  (`results/stage2/t54_200k.json`): batch trial 0.124 / 0.241 / 0.213 tests/s at batches 16 / 32 / 64, 32
  taken; sieve to 2^38 in 245 s; 256 tests (8 whole batches) in 984.5 s of test phase, 0.260 tests/s; 256
  Gerbicz checks, 0 failed; nothing sent back to the processor; 0 probable primes. Predictions 1, 2 and 3
  (at least 0.235) hold for this hunt.
- **388,342 and 500,000 digits:** both were refused after the card's batch trial (0.045 / 0.050 / 0.033
  tests/s at batches 8 / 16 / 32, and 0.017 / 0.020 / 0.015 at 4 / 8 / 16) with "--chain checked needs
  --reduce vfft (the reduction here is fft)". **Prediction 1 failed for these two.** Cause: the hunt asks
  that the processor's vector chain takes the size before it allows the checked order, also when the tests
  run on the card; the processor's table ends below 388,342 digits. The card's arithmetic is not involved.
  Task 3's tests checked the card's batches at these sizes but started no whole new hunt above the
  processor's table, so they did not see it.
- **Next:** the refusal is taken out for hunts whose tests run on the card (with tests that start such a
  hunt), then the two hunts are run again with the same commands and this registration's predictions, and
  the comparison with PFGW follows for all six candidates.

### Second run and result (10 Dec 2026)

The refusal was taken out for hunts whose tests run on the card (commit 4b36025; the whole suite, 202
tests, passed). `bash logs/t54b.sh`: the two refused hunts with the first run's commands, same log.

| Size (digits) | Batch | Sieve | Tests | Test phase | Tests/s | Predicted at least | Gerbicz checks failed |
|---|---|---|---|---|---|---|---|
| 200,700 (pairs of 200,699) | 32 | 245 s to 2^38 | 256 | 984.5 s | 0.260 | 0.235 | 0 of 256 |
| 388,342 | 16 | 437 s to 2^39 | 80 | 1,440.9 s | 0.0555 | 0.050 | 0 of 80 |
| 500,000 | 8 | 444 s to 2^39 | 48 | 2,269.4 s | 0.0212 | 0.0185 | 0 of 48 |

- **Prediction 1** (each hunt ends by its time limit with a record, at least one whole batch): held for
  200,700 in the first run; **failed for 388,342 and 500,000 in the first run** (refused), held in the
  second. The 500,000-digit hunt ended 318 s after its 40 minutes: a batch that has begun is finished and
  applied, and a batch there takes about 380 s.
- **Prediction 2** (no failed check, nothing sent back to the processor): holds, 384 checks in all.
- **Prediction 3** (rates): holds at all three sizes.
- **Prediction 4** (PFGW's verdicts): holds. The first two candidates of each hunt, taken from the sieve
  file and the seed's order (K = 841710779637 and 841289509407 at m = 666668; 842738638077 and
  842147695323 at m = 1290002; 842377777815 and 842539182747 at m = 1660922), -1 side, PFGW 4.1.9 with
  one thread each, the six at once: all six "composite", as the card found (no probable prime in any
  hunt). PFGW's seconds per test: 169.8 and 170.4; 503.1 and 503.8; 869.4 and 870.0.
- **Yardstick, with its limits:** six such copies at once stand for 0.035, 0.012 and 0.0069 tests per
  second; the card's hunts made 7.4, 4.7 and 3.1 times that. This is not PFGW's best whole-PC rate: the
  six ran at three sizes together, the smaller ones ended first and left the larger ones more of the PC,
  and other numbers of copies or threads were not tried. The card's lead shrinks with size (T53: the step
  from 2^16 to 2^17 costs 2.42 times, from 2^17 to 2^18 2.05 times, while PFGW's cost here grows about
  1.7 times per step).
- **No probable prime and no twin** in 384 tests.
- **By the decision rule:** predictions 2 and 4 hold and prediction 1 holds after the fix, so the card's
  table to 2^18 stands. `--device auto` as the default waits for the save in the middle of a batch
  (part 3, Tasks 4 and 5).
- **What it does not show:** as registered; and no failed check occurred, so the processor's answer by
  GMP at these sizes (hours per number) was not exercised in a hunt.

## T55: three primes on the card: rows for the size bands where the length halves

- **Registered:** 10 Dec 2026, before any run. Code: commit of "Three primes on the card as a setting"
  and later on branch `v2`.
- **Question:** with digits of 30 bits on three 31-bit primes a number needs a transform of 2^k where two
  primes with 21-bit digits need 2^(k+1), for sizes in the upper part of each two-prime length band:
  about 51,700 to 74,000, 103,500 to 148,000, 207,000 to 295,000 and 414,000 to 590,000 digits; and
  three primes reach about 1.18 million digits at 2^18, where two primes end at about 828,500. A squaring
  costs three transforms at the shorter length against two at the longer. Is the card faster with three
  primes in those bands, and with which settings?
- **Method:** `kt bench --device gpu --digits N` (2,000 squarings of a batch after a warm-up, checked
  against GMP), microseconds per squaring per number, nothing else running. Sizes 60,000, 125,000,
  250,000 and 500,000 digits: first the table's two-prime row, then `--primes 3` screened over outer
  passes and local stages that make the length, work groups 128 and 256, and batch sizes around the
  two-prime row's (doubled, since the numbers are half as long). One short run per setting; the best two
  per size run three times. At 1,000,000 digits three primes only (length 2^18). One run each with
  `--primes 3` at 100,448 and 388,342 digits, where the length does not halve, as a check that the bands
  are right.
- **Predictions:** (1) every run equals GMP; (2) at 500,000 digits three primes take at most 80% of the
  two-prime row's time; (3) at 60,000, 125,000 and 250,000 at most 85%; (4) at 100,448 and 388,342
  three primes are slower than two; (5) 1,000,000 digits runs and costs at most 2.3 times the best
  three-prime time at 500,000.
- **Decision rule:** in a band where the best three-prime setting takes at most 90% of the two-prime
  row's time, the table gets a three-prime row for that band; elsewhere the two-prime rows stay. A run
  that differs from GMP stops the test and is looked into first.
- **What it does not show:** whole tests or hunts with three primes (a short hunt per new row follows
  the table change), other cards, digits wider than 30 bits.

### Result (10 Dec 2026)

`bash logs/t55.sh`, log `logs/t55.log`, on the commit named above; every run equal to GMP. Each figure is
`kt bench`'s median of three runs of 2,000 squarings, so the planned three repeats of the best two were
not run separately. Microseconds per squaring per number:

| Size (digits) | Two primes (table row) | Three primes, best setting | Three / two | Setting |
|---|---|---|---|---|
| 60,000 | 2.66 (2^15) | 1.99 (2^14) | 75% | outer [3], 11 local, work group 128, batch 128 |
| 125,000 | 5.61 (2^16) | 4.14 (2^15) | 74% | outer [4], 11 local, work group 128, batch 32 |
| 250,000 | 13.61 (2^17) | 8.57 (2^16) | 63% | outer [4], 12 local, work group 256, batch 32 |
| 500,000 | 28.51 (2^18) | 19.81 (2^17) | 69% | outer [4], 13 local, work group 256, batch 16 |
| 1,000,000 | not reached | 42.93 (2^18) | | outer [4,2], 12 local, work group 256, batch 4 |
| 100,448 | 2.67 (2^15) | 4.05 (2^15) | 152% | the two-prime row's settings |
| 388,342 | 13.78 (2^17) | 20.76 (2^17) | 151% | the two-prime row's settings |

- **Predictions:** (1) holds; (2) holds, 69% against at most 80%; (3) holds, 75%, 74% and 63% against at
  most 85%; (4) holds; (5) holds, 2.17 times the 500,000-digit time against at most 2.3.
- **Within a length the settings matter little:** the best four at each size lie within 6%.
- **By the decision rule** the table gets three-prime rows for lengths 2^14 to 2^17 in the bands where
  the length halves, and for 2^18 above the two-prime table's end. From the squarings alone the new rows
  stand for 0.030 tests per second at 500,000 digits (two primes: 0.021) and 0.0070 at 1,000,000.
- **What it does not show:** as registered. Three-prime bands below 2^14 were not screened and stay on
  two primes. The joined kernels' settings were not screened.

## T56: every kind of `kt` against its proofs, the separate checker and PFGW, on processor and card (all short)

- **Registered:** 10 Dec 2026, about 16:15 UTC, before any of its runs. Code: commit 06cebc7 on branch `v2`
  (`kt 0.2.0`), built with `cargo build --release`. Short sizing runs (a few hundred tests per kind, outside the
  repository) were made before this registration only to read the program's "expected tests per find" line
  and its rate; they are not part of the result.
- **Question:** does each of the nine kinds (`twin`, `riesel`, `proth`, `sophie`, `cunningham2`, `twin-sophie`,
  `chain3`, `chain3-2`, `bitwin`) find, prove and certify what it should, on the processor and on the card, with
  every find confirmed by a program that shares no code with `kt`? The owner's rule holds: no long proofs while
  building; primes that prove in minutes, and short correctness checks at large sizes.
- **Method:** `bash logs/t56.sh` (log `logs/t56.log`, records and certificates under `results/stage2/t56/`,
  sieve files deleted at the end). Another agent runs short tests on the same card at the same time, so every
  rate here is rough.
  - **A. Processor hunts**, seed 56, each capped at 6 minutes: `riesel` and `proth` at 5,000 digits (target 8
    primes; about 300 tests per prime expected), `twin`, `sophie`, `cunningham2` at 2,000 digits (4 finds;
    about 14,000 tests per find), `twin-sophie`, `chain3`, `chain3-2` at 300 digits (4 finds; about 35,000), and
    `bitwin` at 120 digits (3 finds; about 29,000).
  - **B1. Card hunts** (`--device gpu`), 5,000 digits: `riesel`, `proth` (4 primes, 6 minutes); `twin`,
    `sophie`, `cunningham2` (1 find, 10 minutes, a range of 2·10^8 odd K; about 67,000 tests per find at about
    240 tests/s, so about 4.5 minutes per find on average).
  - **B2. Card against processor where no find is expected in minutes:** `twin-sophie`, `chain3`, `chain3-2`,
    `bitwin` at 5,000 digits, 4,096 tests each on card and processor with the same seed, range (10^7 odd K)
    and sieve depth (2^32), records compared count by count. The records hold counts, not each candidate's
    verdict, so the comparison is of counts.
  - **Every find of A, B1 and B2:** status "proven" in the record; its certificate accepted by
    `software/recheck_cert.py`; every member proved again by PFGW (N−1 test for a +1 member, N+1 test for a −1
    member), run from a scratch folder outside the repository (`logs/t56_check.py`).
  - **C. Known primes proved again by `kt`.** Values recalled from the published lists and each confirmed here
    by a PFGW proof before this registration (all 22 proved prime): Riesel 3·2^12676 − 1, 3·2^18819 − 1,
    3·2^41628 − 1 (3,817 to 12,532 digits); Proth 3·2^20909 + 1, 3·2^34350 + 1 (6,295 and 10,342 digits); the
    Mersenne prime 2^19937 − 1 (K = 1, 6,002 digits); both members of the Sophie Germain pairs 109433307·2^66452
    − 1, 984798015·2^66444 − 1, 1213822389·2^81131 − 1 and 2540041185·2^114729 − 1 (20,011 to 34,547 digits);
    and the twins 4648619711505·2^60000 ± 1, 1693965·2^66443 ± 1 and 665551035·2^80025 ± 1 (18,075 to 24,099
    digits). Singles and the members of the pairs with `kt bench --file --side minus|plus` (a verdict per
    number, no certificate); the twins with `kt test --cert`, each certificate through the separate checker.
  - **D. Large sizes, short:** `kt selftest --device gpu`; `kt bench --device gpu --digits D --side minus|plus`
    at 100,448 and 500,000 digits (2,000 squarings checked against GMP).
  - **E. Next window:** a `riesel` hunt at 300 digits in windows of 2,000 odd K (`--k-count 2000
    --next-window on --max-tests 500`, about 6 primes and 200 survivors per window expected), so it crosses at
    least two windows; its finds in each whole window against a count made with gmpy2 over every odd K of the
    window (`logs/t56_windows.py`).
- **Predictions** (each can fail):
  1. Every hunt of A and B1 ends with at least one find (A: at least 2 for each kind; B1: at least 1 for
     `riesel` and `proth`; for the card's `twin`, `sophie` and `cunningham2` at least 2 of the 3 have a find in
     10 minutes).
  2. Every find of every hunt is recorded "proven", its certificate passes the separate checker, and PFGW proves
     every member prime: no exception.
  3. No failed Gerbicz check and no number sent back to the processor in any hunt.
  4. B2: the card's record equals the processor's in every compared count (tests of each side, probable
     primes of the first member, finds, survivors, depth) for all four kinds.
  5. C: `kt` calls every known number prime (22 numbers in `kt bench` and the three twins), and the three twin
     certificates pass the separate checker.
  6. D: the self-test passes and all four bench runs equal GMP.
  7. E: the hunt reaches at least its third window; in every whole window its finds are exactly the K counted
     by gmpy2; the windows do not overlap.
  8. Each kind's output names its finds with its own word (prime, pair, triple, chain, bi-twin), not "twin".
- **Failure:** any of the above not met. A wrong verdict, a certificate the checker refuses, or a member PFGW
  does not prove is looked into before anything else. No product code is changed in this test.
- **What it does not show:** sizes above a few thousand digits for whole hunts; long proofs (the known primes
  are kept to minutes); the card's speed (shared); each candidate's verdict in B2 (counts only).

### Result (10 Dec 2026)

`bash logs/t56.sh` from 16:12 to 16:56 UTC, then `bash logs/t56.sh b2b` from 16:56 to 17:06 (B2 again, see
below): 54 minutes in all, plus about 6 minutes of sizing runs before the registration. Log `logs/t56.log`;
records and 76 certificates in `results/stage2/t56/`; no sieve file left. PFGW was set (4.1.9). Another agent
used the card at the same time: **every rate below is rough**.

| Kind | Device | Digits | Tests (first member) | Finds | All proven | Checker | PFGW, every member | Rough rate, tests/s |
|---|---|---|---|---|---|---|---|---|
| riesel | processor | 5,000 | 3,388 | 8 | yes | 8 OK | proved | 30 |
| proth | processor | 5,000 | 3,128 | 8 | yes | 8 OK | proved | 35 |
| twin | processor | 2,000 | 39,088 | 4 | yes | 4 OK | proved | 360 |
| sophie | processor | 2,000 | about 35,040 | 4 | yes | 4 OK | proved | 390 |
| cunningham2 | processor | 2,000 | about 38,730 | 4 | yes | 4 OK | proved | 330 |
| twin-sophie | processor | 300 | 126,074 | 4 | yes | 4 OK | proved | sieve-bound |
| chain3 | processor | 300 | about 102,050 | 4 | yes | 4 OK | proved | sieve-bound |
| chain3-2 | processor | 300 | about 185,260 | 4 | yes | 4 OK | proved | sieve-bound |
| bitwin | processor | 120 | 28,468 | 3 | yes | 3 OK | proved | sieve-bound |
| riesel | card | 5,000 | 1,983 | 4 | yes | 4 OK | proved | 150 |
| proth | card | 5,000 | 2,323 | 4 | yes | 4 OK | proved | 133 |
| twin | card | 5,000 | 37,657 | 1 (3.0 min) | yes | OK | proved | 228 |
| sophie | card | 5,000 | about 89,290 | 1 (6.5 min) | yes | OK | proved | 238 |
| cunningham2 | card | 5,000 | about 80,060 | 1 (5.9 min) | yes | OK | proved | 236 |
| twin-sophie, chain3, chain3-2, bitwin | card and processor | 5,000 | 4,096, 4,096, 4,096, 677 | 0 (none expected) | | | | records equal |
| riesel, 3 windows of 2,000 K | processor | 300 | 500 | 19 | yes | | gmpy2 count | |

"About": the record's test counters also count the GMP tests of the later members (see "Seen" below); the
figure here is the number of Gerbicz-checked first-member tests. All 54 finds (102 members) passed
`logs/t56_check.py`: status "proven", certificate accepted by `software/recheck_cert.py`, each member proved by
PFGW's N−1 or N+1 test. Two proth primes (K = 701354121121 and 701354087805 at m = 16568) were found by both the
processor's and the card's hunt.

- **Prediction 1 (finds): held.** Every hunt of A reached its target well inside 6 minutes (73 to 141 s each);
  the card's `riesel` and `proth` in under 20 s, and all three card pair hunts found one in 3.0 to 6.5 minutes.
- **Prediction 2 (proven, checker, PFGW): held**, 54 of 54 finds, 102 of 102 members.
- **Prediction 3 (no failed check, nothing sent back): held.** 0 Gerbicz failures and 0 rejected numbers in
  every record.
- **Prediction 4 (card equals processor): held, after a fault in the test's own plan.** In the registered runs
  the range of 10^7 odd K held fewer survivors than 4,096 at depth 2^32 (916, 978, 947 and 35), so each run
  ended with "survivors exhausted"; card and processor were equal in every count all the same. The part was run
  again (B2b) with 2·10^8 odd K: 4,096 first-member tests for the three triples (17, 13 and 19 probable primes
  of the first member, the same on both devices) and all 677 survivors for `bitwin` (3 probable primes): equal
  in every count. Counts only: the records hold no per-candidate verdict.
- **Prediction 5 (known primes): held.** `kt bench` called all 14 numbers given to it prime: the Riesel and
  Proth primes, 2^19937 − 1 (K = 1, no trouble), and both members of the four Sophie Germain pairs (up to 34,547
  digits, 7.5 s for the largest, fft). `kt test --cert` proved the three twins (18,075, 20,008 and 24,099
  digits) in 71, 95 and 176 s with GMP's re-check; the three certificates pass the separate checker. The
  registration said "22 numbers in `kt bench`": 22 was the count of PFGW's check before registration, which also
  took the twin 2409110779845·2^60000 ± 1 that was then not given to `kt`; `kt bench` had 14 numbers, `kt
  test` the 6 members of three twins.
- **Prediction 6 (large sizes): held.** Self-test passed (16.9 s). 2,000 squarings equal to GMP on both sides:
  100,448 digits 5.69 µs (−1) and 4.46 µs (+1) per squaring per number; 500,000 digits 19.70 and 19.68 µs
  (three primes). Rough: the card was shared.
- **Prediction 7 (next window): held.** The hunt reached its third window; windows 0 and 1 (tested to their
  end) gave 6 and 6 primes, exactly the K that gmpy2 finds among all 2,000 odd K of each; the 7 finds of the
  part-tested window 2 are prime; the three windows lie side by side without overlap.
- **Prediction 8 (each kind's word): held** for finds: "prime proven", "pair proven", "triple proven", "chain
  proven", "bi-twin". Other wording is listed below.
- **Gaps (no product code changed):** `kt test` proves only a twin: it has no `--kind`, so no command proves a
  single prime or a pair, triple or chain by K and m with a certificate. `kt bench --file --side minus|plus`
  gives a verdict per number (no certificate), and a tuple needs one line per member.
- **Seen, wording and counts in the output of the new kinds** (exact lines from the log):
  - The test counters include the GMP tests of later members, though `--max-tests` is documented as "tests of
    its first member": with `--max-tests 4096`, `chain3` ends at `next_index 4096` but prints `4109 -1 tests`;
    `chain3-2` prints `4115 +1 tests`; `sophie` on the card `89610 -1 tests` against 89,287 Gerbicz checks. In
    the sizing runs `--max-tests 400` showed `tests 405 (-1)` (sophie) and `tests 413 (-1)` (chain3).
  - Kinds whose first member is +1 show an empty −1 column and no count of their own probable primes:
    `[t56_cpu_cunningham2] tests 0 (-1) / 39020 (+1), 324.0 tests/s, -1 primes 0, pairs 4, ...`.
  - Plural after 1: `t56_gpu_sophie: 1 pairs, ...`, `t56_gpu_twin: 1 twins, ...`, `... to the target of 1
    pairs ~0.0 s`.
  - Card hunts print processor lines: `[t56_gpu_riesel] reduce auto resolved to vfft` and `vfft: 0 fallbacks,
    largest error 0.0000, 0 spot checks, ...`.
  - The twin hunt's last progress line is printed twice (`tests 39088 (-1) / 350 (+1), ... twins 4` twice).
  - Help: `kt hunt` is "Search for twins: ..."; `--device`: "Where the -1 tests run" (the +1 kinds also run on
    the card); `--k-count`: "about 20 expected twins"; `kt sieve record --twins`: "the twins the hunt will want".
  - Record fields keep twin names for every kind: `twins` (the finds), `pair_digits`, `expected_tests_per_twin`.
- **Cut to keep it short:** the 58,711-digit twin 2003663613·2^195000 ± 1 (about 17 minutes with the GMP
  re-check, from T39's times); proofs above 34,547 digits; card hunts of the triples to a find; `bitwin` at
  4,096 tests (a range of 10^9 K would be needed).

## T57: the eleven kinds added since T56 against known primes, the two checkers, PFGW and a count over every candidate (all short, processor only)

- **Registered:** 11 Dec 2026, about 01:00 UTC, before any of its runs. Code: commit d1dc87d on branch `v2`
  (`kt 0.4.0`), built with `cargo build --release`. Short sizing runs before this registration (outside the
  repository: a few minutes of hunts with default windows, `kt estimate`, one `kt prove` of each verdict, and a
  gmpy2 search for the rows of the coverage hunts below) were made only to choose ranges and read rates and
  output; they are not part of the result. Processor only; the card is not used. The window is not part of
  this session.
- **Question:** do the eleven kinds added since T56 (`gfermat`, `cyclo-plus`, `cyclo-minus`, `cyclo`, `roof`,
  `gm-norm`, `em-norm`, `gspiral`, `gspiral-mirror`, `gmult`, `espiral`) find every prime of a range and nothing
  else, prove and certify each, and are their certificates accepted by both checkers (`kt recheck` and
  `software/recheck_cert.py`), with every number confirmed by a program that shares no code with `kt`? Do the
  spiral kinds leave unproved exactly the probable primes the coverage rule of `research/spiral_cm_proof.md`
  (section 4.3) predicts? Does the checked fast chain (`--reduce vfft`) give the same records as GMP?
- **Method:** `bash logs/t57.sh` (log `logs/t57.log`, records and certificates under `results/stage2/t57/`, sieve
  files deleted at the end; checks by `logs/t57_check.py`). Seed 57. Every hunt is given its range explicitly
  and `--finds none`, so it tests every survivor of the range and ends with its range used up (cap `--minutes
  8`); so the tested set is the whole range.
  - **A. One hunt per kind:** `gfermat` n = 8, even b in [64,700,000, 64,704,000) (2,000 b, 2,000 digits, b above
    the fast chain's limit, so GMP; about 6 finds expected); `cyclo-plus` n = 8, b in [720,000, 722,000) (1,500
    digits, about 6); `cyclo-minus` n = 8, b in [720,000, 724,000) (1,500 digits, about 5); `cyclo` n = 6, b in
    [20,000, 120,000) (276 to 326 digits, about 8 twins); `roof` m = 2,490, k a multiple of 3 in
    [2379852357570600000, 2379852357570618000) (6,000 k, 1,500 digits, about 5); `gm-norm` p in [3, 15,000) (2 to
    4,516 digits); `em-norm` p in [5, 11,000) (3 to 5,248 digits); `gspiral` and `gspiral-mirror` L = 64, b =
    63,780,439, odd a in [6,330,001, 6,336,001) (3,000 a, 1,000 digits, about 8 each); `gmult` j = 1, L = 64, b =
    63,435,988, a in [7,340,000, 7,343,000) (3,000 a, 1,000 digits); `espiral` L = 96, b = 184,330, a in [110,000,
    113,000) (3,000 a, 1,000 digits).
  - **Cov. The spiral coverage rows** (about 301 digits), each a row b where the diagonal a = b (a line where z is
    a whole number times a unit) gives a probable prime, found by gmpy2 in the sizing: `gspiral` and
    `gspiral-mirror` L = 32, b = 35,023, a in [34,423, 35,623); `gmult` j = 4, L = 32, b = 35,173, a in [34,573,
    35,773); `gmult` j = 1, L = 32, b = 35,705, a in [35,105, 36,305) (j odd: the exponent γ of 1 + i is odd, so
    the rule predicts the diagonal is proved); `espiral` L = 48, b = 1,432, a in [1,132, 1,732).
  - **Every find of A and Cov** (`logs/t57_check.py finds`): status "proven"; certificate accepted by `kt
    recheck` and by `software/recheck_cert.py`; each member's number computed by the check script from the
    parameters with its own formulas (the norms of (1 + i)^p − 1 and (1 − ω)^p − 1 by Gaussian and Eisenstein
    arithmetic, the spiral values by their definitions) and tested by **PFGW (KT_PFGW)**, run from a scratch
    folder outside the repository: the N − 1 proof (`-t`) for gfermat, cyclo-plus, roof, gm-norm, em-norm and the
    +1 member of cyclo; the N + 1 proof (`-tp`) for cyclo-minus and the −1 member of cyclo; for the spiral kinds
    PFGW has no proof that applies (no N ± 1 factorisation) and no other proving program (ECPP or APR-CL) is on
    this computer, so each spiral find gets PFGW's probable-prime test plus gmpy2's `is_prime` with 25 rounds,
    and the certificate's proof is the one re-checked by the separate checker. Every member also gets gmpy2.
  - **Completeness** (`logs/t57_check.py complete`): over every candidate of each range (gfermat: even b; cyclo
    kinds: every b; roof: multiples of 3; gm-norm, em-norm: prime p; gspiral and mirror: a ≡ b mod 2; gmult,
    espiral: every a), gmpy2 `is_prime(N, 25)` (for `cyclo` both members); the set it finds is compared with the
    record's finds plus, for the spiral kinds, the record's "not proved" entries; and the "not proved" entries are
    compared with the candidates the coverage rule names (Gaussian: a = 0, b = 0 or |a| = |b| and γ = j + L·v2(a² +
    b²) even; Eisenstein: a = 0, b = 0, a = b, a = −b, b = 2a or a = 2b, and γ = L·v3(a² − ab + b²) even).
  - **B. The fast checked chain against GMP:** the same hunt with `--reduce vfft` and with `--reduce generic`:
    `gfermat` n = 8, even b in [700,000, 704,000) (about 1,497 digits) and n = 10, even b in [1,000, 3,000) (3,073
    to 3,561 digits); `cyclo-plus` n = 8, b in [700,000, 702,000) and n = 10, b in [1,000, 2,000). Records compared
    field by field (`logs/t57_check.py same`).
  - **C. Known primes proved again by `kt prove`,** each certificate through both checkers and each number through
    PFGW: generalised Fermat 2^2 + 1, 2^4 + 1, 2^8 + 1, 2^16 + 1 (b = 2, n = 1 to 4) and the least even b of
    b^(2^n) + 1 from the published table (OEIS A056993, values recalled): 30 (n = 5), 102 (6), 120 (7), 278 (8),
    46 (9), 824 (10), 150 (11), 1534 (12, 13,050 digits), 30406 (13, 36,7xx digits); gmpy2 checks each is a
    probable prime and, for n = 5 to 11, that every smaller even b gives a composite. All 26 Gaussian Mersenne norm
    exponents p = 3, 5, 7, 11, 19, 29, 47, 73, 79, 113, 151, 157, 163, 167, 239, 241, 283, 353, 367, 379, 457,
    997, 1367, 3041, 10141, 14699. The Eisenstein Mersenne norm exponents below 11,000 that gmpy2 gives (recalled
    list for comparison: 5, 7, 11, 17, 19, 79, 163, 193, 239, 317, 353, 659, 709, 1049, 1103, 1759, 2029, 5153,
    7541, 9049, 10453). Across kinds: the diagonal numbers of the coverage rows of `gspiral` (= (2·35023²)^32 + 1)
    with `kt prove --kind gfermat`, and of `espiral` (= Φ6(1432^48)) with `kt prove --kind cyclo-plus --b 1432^3
    --n 5`.
  - **D. Composites and refusals with `kt prove`:** 2^32 + 1 (b = 2, n = 5; and b = 4, n = 4) and 2^64 + 1; for each
    other kind the first candidate of its A range that gmpy2 calls composite; the four diagonal probable primes of
    the coverage rows that the rule says cannot be proved (gspiral, gspiral-mirror, gmult j = 4, espiral) and the
    gmult j = 1 diagonal that it says can; and parameters outside each kind's rules: gfermat odd b = 3, gm-norm p
    = 9, em-norm p = 3, roof k = 4, gspiral a = 35,024 with b = 35,023, gmult j = 65, espiral L = 5.
- **Predictions** (each can fail):
  1. Every hunt of A, Cov and B ends with its range used up inside its cap, and each hunt of A except gm-norm
     and em-norm has at least 2 finds (cyclo: 2 twins).
  2. Every find of every hunt is "proven", its certificate passes `kt recheck` and `software/recheck_cert.py`,
     PFGW proves each member of the N ± 1 kinds, and PFGW and gmpy2 call each spiral find a probable prime: no
     exception.
  3. Completeness: in every hunt of A and Cov, the finds (with the spiral kinds' "not proved") are exactly the
     candidates gmpy2 calls prime; in particular `gm-norm` finds exactly the 26 published p (including p = 3 to 19,
     whose numbers lie below the sieve's bound) and `em-norm` exactly gmpy2's list.
  4. Coverage: "not proved" holds exactly the diagonal a = b of the `gspiral` (35,023), `gspiral-mirror` (35,023),
     `gmult` j = 4 (35,173) and `espiral` (1,432) rows; the `gmult` j = 1 diagonal (35,705) is proved; the hunts of
     A have no "not proved" (no rule line in their ranges). No probable prime is called composite by the proof.
  5. B: for each of the four pairs, the vfft and generic records are equal in the finds and in every count
     (candidates, survivors, depth, tests, probable primes, pseudoprimes, rejected); the vfft hunts say they use
     the fast chain and count Gerbicz checks (more than 0); 0 failed.
  6. C: `kt prove` proves every listed number (13 generalised Fermat, 26 gm-norm, every em-norm p of gmpy2's
     list, the two diagonal numbers across kinds); every certificate passes both checkers and PFGW proves every
     number; gmpy2 confirms the recalled lists (least b for n = 5 to 11; the em-norm list equals the recalled one).
  7. D: `kt prove` says "not a prime" for each composite, "not proved" with no certificate for the four rule-line
     probable primes, "proven" for the gmult j = 1 diagonal, and refuses each parameter outside the rules with an
     error (exit 1) that names the rule.
  8. 0 failed Gerbicz checks in every record.
- **Failure:** any of the above not met. A wrong verdict, a certificate a checker refuses, or a number PFGW does
  not confirm is looked into first. No product code is changed in this test; faults are listed.
- **What it does not show:** an independent proof of the spiral finds (no ECPP or APR-CL program is on this
  computer: their proof rests on the certificate and the two checkers, and their primality on probable-prime
  tests by two programs); sizes above a few thousand digits for hunts (known primes up to about 36,700 digits);
  the window; the card (these kinds run on the processor only).

### Result (11 Dec 2026)

`bash logs/t57.sh` from 01:01 to about 01:28 UTC, when the computer shut down in the middle of part C, D (`kt
prove`; the log's last line before the cut is the proof of 1534^4096 + 1); then, after the restart, `bash
logs/t57.sh resume` from 02:52 to 03:31 (see below), and one certificate check by hand (03:13). Machine time about
66 minutes, of which about 31 for the one 36,725-digit generalised Fermat prime (its proof by `kt prove`, 13
minutes, and gmpy2's 25 rounds on it). Log `logs/t57.log`; records and 264 certificates in `results/stage2/t57/`;
no sieve file left. PFGW was set (4.1.9). `kt.exe` was checked after the restart (`kt 0.4.0`, `cargo build
--release` found nothing to build). **Other load:** from 01:06 in the first run, and during the whole resume,
another agent's builds and tests (cargo test of kt-core, debug `kt hunt` and a card self-test of its own) ran on
the same computer; this is a correctness session, so only times are affected and none is used.

| Kind | Range | Digits | Finds | Proven, both checkers | PFGW per member | gmpy2 over every candidate |
|---|---|---|---|---|---|---|
| gfermat | 2,000 even b, n = 8 | 2,000 | 7 | 7 | N−1 proof 7 | 7 primes of 2,000 |
| cyclo-plus | 2,000 b, n = 8 | 1,500 | 4 | 4 | N−1 proof 4 | 4 of 2,000 |
| cyclo-minus | 4,000 b, n = 8 | 1,500 | 3 | 3 | N+1 proof 3 | 3 of 4,000 |
| cyclo | 100,000 b, n = 6 | 276–326 | 11 twins | 11 | N−1 and N+1 proofs 22 | 11 of 100,000 |
| roof | 6,000 k, m = 2,490 | 1,500 | 8 | 8 | N−1 proof 8 | 8 of 6,000 |
| gm-norm | prime p in [3, 15,000) | 2–4,516 | 26 | 26 | N−1 proof 26 | 26 of 1,753: the published 26 |
| em-norm | prime p in [5, 11,000) | 3–5,248 | 21 | 21 | N−1 proof 21 | 21 of 1,333 |
| gspiral | 3,000 a | 1,000 | 9 | 9 | PRP 9 (+ gmpy2) | 9 of 3,000 |
| gspiral-mirror | 3,000 a | 1,000 | 14 | 14 | PRP 14 | 14 of 3,000 |
| gmult j = 1 | 3,000 a | 1,000 | 3 | 3 | PRP 3 | 3 of 3,000 |
| espiral | 3,000 a | 1,000 | 7 | 7 | PRP 7 | 7 of 3,000 |
| Cov: gspiral, mirror, gmult j = 4, gmult j = 1, espiral | 600, 600, 1,200, 1,200, 600 a | 300–306 | 8, 5, 0, 7, 10 | all | PRP all | 9, 6, 1, 7, 11 (finds + not proved) |
| B: four pairs vfft / generic | | 1,497–3,561 | 10, 5, 10, 4 each | all 58 | N−1 proof 58 | |

201 finds (212 members) in all; each "proven", each certificate accepted by `kt recheck` and by
`software/recheck_cert.py`, each member called prime by gmpy2 (25 rounds).

- **Prediction 1 (ranges used up, finds): held.** All 24 (corrected 11 Dec 2026: first written as 29; the plan and
the stored records hold 24) hunts ended "survivors exhausted" (the hunts list says
  "range used up") in 0.2 to 64 s; every A hunt except gm-norm and em-norm had at least 2 finds (fewest: gmult
  3, cyclo-minus 3).
- **Prediction 2 (proven, both checkers, PFGW): held, after a fault in the test's own plan.** In the first pass
  PFGW's N − 1 / N + 1 test reached only "PRP" for 6 finds of the base kinds (3 gfermat, 1 cyclo-minus, 2 cyclo),
  because PFGW's own trial factoring does not find a large prime of b (factored part 1.7 to 13.8%; e.g. b =
  64,700,268 = 2²·3·5,391,689, b = 104,933 prime). Both checkers and gmpy2 accepted them. The resume ran every
  find of the base kinds (83 finds, 94 members, A and B) again with the primes of b, b − 1 and b + 1 given to PFGW
  as helper factors (`-h`): all 94 proved by PFGW. The spiral finds (63 (corrected 11 Dec 2026: first written as 77,
  a counting error; the stored certificates hold 63) in A and Cov) got PFGW's probable-prime
  test and gmpy2 only, as registered: no independent proof program is present.
- **Prediction 3 (completeness): held** for all 16 hunts of A and Cov: the finds plus "not proved" equal gmpy2's
  set over every candidate, no other rejected entry. gm-norm found exactly the 26 published p, including p = 3 to
  19 whose numbers (13 to 525,313) lie below the sieve bound of 2^20; em-norm exactly gmpy2's 21.
- **Prediction 4 (coverage): held.** "Not proved" is exactly a = 35,023 (gspiral and mirror), 35,173 (gmult j =
  4) and 1,432 (espiral), each with the reason naming the rule's line; the gmult j = 1 diagonal 35,705 was proved
  (in the hunt and by `kt prove`); the A hunts have none. No probable prime was called composite.
- **Prediction 5 (vfft against GMP): held.** All four pairs equal in every compared field (finds, candidates,
  survivors, depth, tests, probable primes, pseudoprimes, rejected); vfft counted 853, 437, 625 and 382 Gerbicz
  checks (one per test), 0 failed; GMP 0. The comparison left out `settings.reduce`, which says "generic" in both
  (see the oddities).
- **Prediction 6 (known primes): held.** `kt prove` proved 2^2 + 1 to 2^16 + 1, the nine least-b generalised
  Fermat primes (30^32 + 1 to 30406^8192 + 1, 48 to 36,725 digits), all 26 gm-norm p (to 4,425 digits), all 21
  em-norm p (to 4,988 digits), and the two rule-line numbers across kinds ((2·35023²)^32 + 1 as gfermat, b =
  2,453,221,058; Φ6(1432^48) as cyclo-plus, b = 1432³): 62 certificates, each accepted by both checkers, each
  number proved by PFGW's N − 1 test. gmpy2 confirmed the recalled tables: no smaller even b for n = 5 to 11
  (n = 12, 13 probable prime only), and the em-norm list equals the recalled one.
- **Prediction 7 (composites and refusals): failed in one point.** `kt prove --kind gfermat --b 3 --n 5` is not
  refused: it answers "verdict: not a prime" (3^32 + 1 is even), exit 0; `kt kinds` says b even, `kt prove
  --help` only 2 ≤ b < 2^32. Everything else held: "not a prime" for 2^32 + 1 (b = 2, n = 5 and b = 4, n = 4),
  2^64 + 1, and the first composite of each A range (11 kinds; cyclo says "not a twin"); "not proved", no
  certificate, for the four rule-line probable primes; proved for the gmult j = 1 diagonal; gm-norm p = 9,
  em-norm p = 3, roof k = 4, gspiral parity, gmult j = 65, espiral L = 5 refused with exit 1 and the rule named.
  The check script also marked 9 spiral lines FAIL: their verdicts were right, but `kt prove` prints no
  "verdict:" line for the spiral kinds (see below); the gmult j = 1 certificate was then checked by hand (both
  checkers, PFGW PRP, gmpy2: OK).
- **Prediction 8 (Gerbicz): held.** 0 failed in all 24 (corrected 11 Dec 2026: first written as 29; the plan and the
stored records hold 24) records (roof 6,061, gm-norm 10,904, em-norm 8,079
  checks; the GMP Fermat tests of the base kinds have none).
- **Faults and oddities (no product code changed):**
  - `kt prove` for the spiral kinds ends without the "verdict: …" line the other families print (last line
    "certificate: … (re-checked)", "not a prime: …" or "not proved: …").
  - `kt prove --kind gfermat` takes an odd b (above).
  - `kt prove` exits 0 for "not a prime" and "not proved": a script must read the words.
  - A `--reduce vfft` hunt records `settings.reduce` and `reduce_resolved` "generic" and `chain` "gmp", though it
    ran the fast chain (session `simd` "vfft avx512", Gerbicz checks counted).
  - `settings.digits` and `kt hunts`: a spiral hunt given its range shows "0 digits"; gm-norm "2 digits", em-norm
    "3 digits" (finds up to 4,425 and 4,988 digits); cyclo "276 digits" (its smallest number).
  - gm-norm and em-norm print "expected 211 (245) tests per prime"; the hunts made 47 and 44; their `t_test`
    (10 and 8 µs) is measured at the smallest p, so the time estimates mean nothing over a span of sizes.
  - The stop line says "survivors exhausted", `kt hunts` "range used up", for the same state.
  - The stop line of the gmult j = 4 coverage hunt says "on the axes and diagonals kind gfermat may prove them";
    its number, 2^36·b^64 + 1, is not of a form `kt prove --kind gfermat` takes (b < 2^32).
  - Help: `kt --help` says "16 kinds in three families" (`kt kinds` lists 20 in four); `kt recheck --help` lists
    four formats "so every kind", without kt-cm-cert-1 (which it does check); `--primes` lists the single-prime
    kinds without the four spiral kinds; `kt prove --help` names no proof for the spiral kinds.
  - `sessions[].tests_minus` holds the test count of +1 kinds (gfermat), whose record counts `tests_plus`.
- **Own mistakes:** PFGW needed helper factors for the base kinds (above); a first start at 01:00 ran under a
  shell that did not pass KT_PFGW, was stopped after seconds and its partial results deleted before the run here.

## T58: the cost rule of `--depth auto` and the quick start of small card hunts for the eleven newer kinds (0.7.0 against 0.8.0)

- **Registered:** 12 Dec 2026, before any of its runs. Old build: the published `kt 0.7.0`. New build: the branch
  `v2` with the cost rule (`generator/kt-core/src/costdepth.rs`) and the card's start-up changes
  (`research/sieve_techniques.md` section 7), built with `cargo build --release`. Rough, unregistered runs made
  while building (single runs, part of them on a card shared with other work) chose the commands below and are not
  part of the result. Run with the card free of other work and the processor otherwise idle, at the 65 W limit.
- **Question:** does `--depth auto` by the cost of a test (0.8.0) cut the time of small hunts of the newer kinds
  against the fixed rule of 0.7.0, with the same finds over a whole range, and does a small card hunt of a base kind
  now start in a time in proportion to its tests?
- **Method:** each command three times on each build, a fresh results folder and tag per run, in the order old,
  new, old, new, old, new; 12 threads (the default). The three repeats use `--seed 1`, `--seed 2` and `--seed 3`
  (the same seed for the old and the new run of a pair), so the repeats differ in the order of the tests, and for
  command 5 in its window, as well as in timing noise. No command stops at a find: each runs a fixed number of
  tests (`--max-tests`) or a whole range (`--finds none`), so its time does not hang on where a prime falls in each
  build's shuffle. From each run's output and record: the sieve's time (sum of `sieve_stages[].seconds`), the
  start-up time (from the start of the command to the line `t_test = ...`: the card's check and batch trial and, on
  0.7.0, its timing batch), the tests made (`first_tests`, later members), the test time (`test_seconds`) and the
  seconds of the proofs of finds (from the proof lines), the total wall time of the command, the depth, the
  survivors and the finds. Before the runs, one throwaway run of command 2 on each build, so that the card driver's
  cache holds the kernels of every batch size (a first build of a size's kernels takes seconds). The commands
  (each at most 8,850 digits):
  1. `kt hunt record --kind cyclo-minus --n 11 --b-lo 20000 --b-hi 20400 --device gpu --finds none --max-tests 40`
  2. `kt hunt record --kind cyclo --n 11 --b-lo 20000 --b-hi 21000 --device gpu --max-tests 40 --depth 4000000`
  3. As 1 on the processor (`--device cpu`).
  4. Controls on the processor over whole ranges (`--finds none`), T57's ranges: `gfermat --n 8 --b-lo 64700000
     --b-hi 64704000`; `roof --m 2490 --k-lo 2379852357570600000 --k-hi 2379852357570618000`; `gmult --l 64
     --b 63435988 --j 1 --a-lo 7340000 --a-hi 7343000`.
  5. A hunt of K·2^m ± 1 on the card to a fixed number of tests: `kt hunt record --digits 5000 --device gpu
     --finds none --max-tests 300` (twins, the default kind). Amended 12 Dec 2026, before any run of the test: as
     first written it asked for 3,000 digits, which both builds refuse on the card (its table begins at 5,000
     digits; seen with a five-test try that is not part of the result).
  6. A control on the card over a whole range: `kt hunt record --kind cyclo-minus --n 11 --b-lo 20000 --b-hi 20100
     --device gpu --finds none`.
- **Predictions** (each can fail):
  1. Command 1: the new build's depth is between 2^22 and 2^24 (0.7.0: 8,136,790,481) and its sieve takes under a
     tenth of 0.7.0's; its total time less the proofs of finds is at least 50% lower in the median of three.
  2. Command 2 (a fixed depth, so the same sieve): the new build's start-up is under 10 s and its test time for the
     40 tests under a fifth of 0.7.0's; total at least 50% lower in the median.
  3. Command 3: the new build's depth is at most 0.7.0's and its total time less the proofs is not higher by more
     than 5%.
  4. Controls: the finds are the same set on both builds; the total time of each is not higher on the new build by
     more than 5% in the median.
  5. Command 5: the new build's depth is deeper than 0.7.0's (its card test weighed at its seconds per test times the
     threads) by at least two stages, and its total time to the 300 tests is not higher by more than 5% in the median.
  6. Command 6: the finds are the same set on both builds; the new build's total time is lower in the median.
  7. Every find of every run is proven and its certificate re-checked (`kt recheck`).
- **Noted 12 Dec 2026, before any run:** the lines of a find carry no time, so the seconds of the proofs of a run's
  finds are taken as the wall time of `kt prove` for each find on the same build, run after the hunt.
- **Failure:** any prediction not met. A different set of finds over a whole range (predictions 4 and 6) is a fault
  of the product, not of the prediction.
- **What it does not show:** large hunts (the windows here hold 100 to 6,000 candidates); the sparse and spiral
  kinds on the card (their card start-up is not changed); whether the depth chosen is the best one; with a fixed
  number of tests (commands 1, 3 and 5) the builds test different numbers (their survivors and shuffles differ), so
  the number of proofs of finds may differ, which is why prediction 1 and 3 leave the proofs out.

## T59: where the card overtakes the processor for the newer kinds, and whether `--device auto` takes the faster

- **Registered:** 12 Dec 2026, before any of its runs. Not run yet. Build: the branch `v2` with `--device auto` for the
  eleven newer kinds (`generator/kt-core/src/autodevice.rs`, `generator/kt-cli/src/auto.rs`), built with
  `cargo build --release`. Rough, unregistered figures seen while building (a sparse hunt at about 300 to 390 digits:
  the card a few tens of tests per second, the processor some hundreds on 12 threads, the card shared with other
  work) chose the ladder below and are not part of the result. Run with the card free of other work and the processor
  otherwise idle, at the 65 W limit.
- **Question:** for one kind of each newer family, at which size does a hunt on the graphics card make more tests
  per second than the same hunt on the processor (12 threads), and does `--device auto` take the faster device at
  each size (the card where the two are within 10%)?
- **Amended 12 Dec 2026, before any run of the test:** the commands as first written could not be run as a ladder
  (`gspiral --l 4` holds no number of 300 digits; `gfermat --n 11` has no b of exactly 2,100 digits and only a
  handful of b at any one size; a window of `gm-norm` walks up through p, so 2,400 tests from 300 digits would end
  far above 300 digits). Seen with a few tests per command, which are not part of the result. Changed: `roof` in
  place of `gm-norm` as the sparse kind (many k at one size), `gspiral` with the program's own L, and `gfermat` on
  two given ranges of b. The predictions name `roof` where they named `gm-norm`; nothing else is changed.
- **Method:** three families, one kind each: `gfermat` (powers of a base, `--n 11`, the card's own test), `roof`
  (sparse) and `gspiral` (spiral). For `roof` and `gspiral` a ladder of sizes: 300, 1,000, 2,000, 5,000 and 10,000
  digits (`--digits`, the level m or the power L left to the program). For `gfermat` two ranges at n = 11, the least
  level the card takes: `--b-lo 2000 --b-hi 6000` (6,761 to 7,738 digits) and `--b-lo 70000 --b-hi 74000` (9,924 to
  9,973 digits); the runs of one seed test the same numbers on every device, so the span of a range does not lean
  to either. At
  each size and for each kind three runs with `--device cpu`, three with `--device gpu` and three with the default
  `--device auto`, the three repeats with `--seed 1`, `--seed 2` and `--seed 3` (the same seed on every device), in the
  order cpu, gpu, auto for each seed; a fresh results folder and tag per run. Every run has one fixed depth
  (`--depth 1048576`), `--finds none` and a fixed number of tests, `--max-tests`, chosen so that the slower device
  ends within 30 minutes: 2,400 tests up to 2,000 digits, 480 at 5,000 digits and on `gfermat`'s first range, 120 at
  10,000 digits and on its second; a size where a
  first run on either device passes 25 minutes is given half as many tests for all its runs, said in the result. From
  each run's record: tests of the first member per second of test time (`first_tests / test_seconds`), the whole wall
  time, the finds, and for `auto` the session's `device_choice` (device, both rates, the card rate's source, the
  processor rate's `cpu_rate_source`, why), noted per rung of the ladder.
  Before the runs, one throwaway `--device gpu` run of each kind (`roof` and `gspiral` at 1,000 digits, `gfermat` on
  its first range), so that the card driver's cache holds the kernels. The crossing size of a kind is the least size of the ladder from which the card's median rate
  stays above the processor's.
- **Predictions** (each can fail):
  1. At 300 digits the processor's median rate is above the card's for `roof` and `gspiral`.
  2. At 10,000 digits (`gfermat`: its second range) the card's median rate is above the processor's for `gfermat`
     and `roof`.
  3. At every size where the forced runs' median rates differ by more than 10%, the three `auto` runs take the faster
     device; where they are within 10%, the card.
  4. The `cpu` and `gpu` runs of one seed and size find the same set of numbers (one depth, one shuffle, the same
     tests); the `auto` run of that seed finds the same set again.
  5. The `auto` runs' wall time is at most 5% above that of the forced run on the device they took, in the median
     (the cost of the comparison).
  6. Every find of every run is proven and its certificate re-checked (`kt recheck`).
- **Failure:** any prediction not met. Prediction 4 or 6 failing is a fault of the product, not of the prediction.
- **What it does not show:** sizes above 10,000 digits; the other eight newer kinds (`cyclo`'s later member, `gm-norm`,
  `em-norm`, the other spiral kinds); `gfermat` below n = 11, where the card does not take it; other PCs or cards, whose crossing sizes differ (which is why `auto` measures
  instead of fixing a size); a hunt's time to a find (fixed numbers of tests are compared); the card shared with
  other work.

## T60: the time to prove a number of a base kind with the certificate's re-check on threads (0.7.0 against 0.8.0)

- **Registered:** 12 Dec 2026, before any of its runs. Old build: the published `kt 0.7.0`. New build: the branch
  `v2`, built with `cargo build --release`, in which the full-length calculations of a `kt-base-cert-1` certificate
  run side by side when it is re-checked. Rough, unregistered runs seen while building (one number, the PC loaded)
  chose the numbers below and are not part of the result. Run with the processor otherwise idle, at the 65 W limit;
  no card is used.
- **Question:** how much less time does `kt prove` take for a prime of about 8,800 to 9,800 digits of the kind
  `cyclo-minus` on the new build, with the same verdict and a certificate both checkers accept?
- **Method:** two primes found in earlier unregistered trial hunts, 20165^2048 − 20165^1024 − 1 (8,816 digits) and
  61932^2048 − 61932^1024 − 1 (9,814 digits): `kt prove --kind cyclo-minus --b <b> --n 11`, each three times on
  each build in the order old, new, old, new, old, new, 12 threads (the default), a fresh results folder per run.
  From each run: the wall time of the command, the verdict, and whether `kt recheck` (new build) and
  `software/recheck_cert.py` accept the certificate. The wall time of the new build's `kt recheck` of each of its
  certificates is noted too.
- **Predictions** (each can fail):
  1. Both builds prove both numbers; every certificate passes `kt recheck` and `software/recheck_cert.py`.
  2. The new build's median wall time is at least 30% below the old build's for each number.
- **Failure:** any prediction not met. Prediction 1 failing is a fault of the product.
- **What it does not show:** other kinds or sizes; the spiral kinds' proofs (another method); hunts, where a proof
  shares the threads with tests; machines with other numbers of cores.
