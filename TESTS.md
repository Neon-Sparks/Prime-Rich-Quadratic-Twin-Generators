# Tests

Format: each test is written here before it runs. Each entry has:

- **Name**
- **What it checks**
- **Pass mark**
- **Prediction** (written before the test runs)
- **Result** (filled in after the test runs)

## T1: Family maths for kn^2 - 1, kn^2 + 1 (`software/kt_math.py`, section 1 of `tests/test_cpu.py`)

- **Name:** T1, family maths.
- **What it checks:** (a) the closed form w(p) = 2 + (k/p) + (-k/p) (and w = 0 when p | k) equals a direct count of
  n mod p with p | (kn^2 - 1)(kn^2 + 1), for every k mod p and every prime p < 200; (b) rho tables, best classes and the
  p = 3 mod 4 rule; (c) the identity C2 = C(P) * C(Q) * R to 1e-12 relative, for even k (6, 42, 2*3*7*11*19*13) and odd k
  (3, 21, 105), with R = 2 at p = 2 for odd k; (d) constants truncated at small limits equal a product built from the
  direct counts, including for a 75-digit k; (e) Shanks' constant for k = 1 (C(Q) = 0.6864067314 within 1e-3);
  (f) `count_twins(6, 1000)` equals a direct gmpy2 loop; (g) `is_squarefree_upto`.
- **Pass mark:** every assert in section 1 holds and the script prints `SECTION 1 PASS`.
- **Prediction:** all pass at the first run of the finished module; the only checks that could need loosening are the
  convergence tolerances (Shanks' constant at limit 10^7 should be within about 1e-6, far inside 1e-3).
- **Result:** PASS. First run with no module: ImportError (red, as expected). First run of the finished module: `SECTION 1 PASS`, all 13 checks. Shanks' constant came out 0.686395 against 0.686407 (difference 1.2e-5, inside 1e-3 but ten times the predicted 1e-6, from the tail of the product beyond 10^7). `constants` takes about 0.7 s at limit 10^7, also for a 75-digit k.


## T2: GPU engine for kn^2 - 1, kn^2 + 1 (`software/kt_gpu.py`, section 2 of `tests/test_cpu.py`, `python software/kt_gpu.py selftest`)

- **Name:** T2, GPU engine.
- **What it checks:** (a) section 2 (processor only): for three small layouts (a sweep with nothing forced; 2, 3, 7
  forced as p^2 classes; 2, 3 forced plus an outer group) the plain-Python pairing (`emulate`) gives exactly the list
  of `brute`; no value of a layout with 3 forced is divisible by 9 and none with 2 forced by 4; `score_py(k)` equals
  the sum of `log_factor_table` over all primes of the layout (or IMPOSSIBLE when p^2 | k for a guarded p <= 251) for
  20 k. (b) selftest on the card, four cases: sweep; forced (2, 3, 7, 11 as class 0, 13 as a non-residue); forced
  plus outer; every k in a block of 10^7 at 9 digits. In each: card survivors identical to `emulate`/`brute` (for the
  block: the k with no guarded square factor); first-pass card score within 2e-3 (log) of Python; C2, C(P), C(Q) from
  the card's exact product (`ksum`) for 5 k within 1e-9 relative of `kt_math.constants(k, limit)` with the same
  limit. The sieve rate is measured on a larger forced layout and printed.
- **Pass mark:** `SECTION 2 PASS` (and section 1 still passes) and `SELFTEST PASS`.
- **Prediction:** all pass; sieve rates within a factor 2 of the earlier engine, i.e. 4 x 10^11 to 1.4 x 10^12
  pairings/s on the larger layout.
- **Result:** PASS. Section 2 first run without the module: ModuleNotFoundError (red, as expected); with the module:
  `SECTION 1 PASS`, `SECTION 2 PASS`. Selftest (54 s): card survivors identical to numpy in all four cases (293,067;
  42,027, also equal to `emulate`; 97,514; 6,082,906 of the 10^7 block); worst first-pass score difference 5.3e-6;
  square guard counts equal on card and in Python (121,621; 3,692; 5,886); C2, C(P), C(Q) to 10^6 (and 10^7 for two
  k) within 6.0e-15 relative of `kt_math.constants`; `SELFTEST PASS`. Sieve rate on the larger forced layout
  (L*M = 10^29.6, U2 337,365): 4.77 x 10^11 pairings/s with 14 filters (474 million survivors in 15 s, so scoring
  takes part of the time), 5.44 x 10^11 with 22 filters: inside the predicted range, at its lower end. Every-k kernel
  alone (high threshold): 5.1 x 10^8 k/s, so all of 12 digits (9 x 10^11 k) would take about 30 minutes.


## T3: Size driver with checkpoints (`software/kt_digits.py`, `software/kt_cpu.py`, section 3 of `tests/test_cpu.py`, `tests/test_resume.py`)

- **Name:** T3, size driver.
- **What it checks:** (a) section 3 (processor only): `config(D, 2)` exists for every D = 1..75, every layout has
  L*M >= 10^D / 10, only primes = 1 mod 4 as group and filter primes, only primes = 3 mod 4 (and 2) forced as class 0,
  no prime used twice, M1 < 2^62, M2 < 2^40; the combination order of a size has no repeats and is the same for the
  same seed (and different for another seed); a small processor-only run (`--cpu`, 1-5 digits, refined to 10^6, in a
  scratch results folder) gives 5 distinct k of the right length at each size, each squarefree by full factorisation;
  `save()` while another thread reads the results file 200 times: every read parses. (b) on the card
  (`tests/test_resume.py`): a run of 20-21 digits, 0.3 min a size, seed 5, stopped (STOP file) after the first
  progression of 21 digits and run again with the same command, gives the same records (same best k, same C2 values,
  same pairings) as an uninterrupted run with the same seed; the card's point refinement of 3 k (12, 30 and 75 digits)
  agrees with `kt_math.constants` to 1e-9 relative. (c) timing of `every k` at 10 and 11 digits, from which
  `EVERY_K_MAX` is set (12 if all of 12 digits takes <= 10 min, else the largest size that fits). (d) 1-7 digits on
  the card agree with `check_small` (checked in Task 5 under T4, ruling R3: 1-7, not 1-8).
- **Pass mark:** `SECTION 3 PASS` (sections 1 and 2 still pass); `RESUME PASS`; EVERY_K_MAX set from the timing.
- **Prediction:** all pass. Every k at 10 digits about 20 s and at 11 digits about 3 min (from 5.1 x 10^8 k/s), so 12
  digits about 30 min and EVERY_K_MAX = 11. The resumed run gives exactly the same record, because the work of a size
  is fixed in pairings (not in wall time) and an interrupted progression is redone from its start.
- **Result:** PASS. Section 3 first run without the module: ModuleNotFoundError (red, as expected). With the module,
  two test assumptions failed and were corrected (not the code): with only 2 combinations two seeds can give the same
  order (the seed comparison now needs more than 20 combinations), and the 1-digit winner is k = 3, not 6 as I
  assumed (C2 to 10^6: 3: 1.674, 2: 1.288, 7: 1.004, 6: 0.914, 5: 0.723; 6 = 1 mod 5 is a residue, so w = 4 at 5); the
  test now compares the 1-digit order with kt_math.constants. Then `SECTION 1 PASS`, `SECTION 2 PASS`,
  `SECTION 3 PASS` (the --cpu run of 1-5 digits: 5 distinct squarefree k at every size, by full factorisation).
  Card (`tests/test_resume.py`): point refinement within 5.0e-16 of kt_math.constants (12, 30 and 75 digits, to 10^6
  and 10^7); 20 digits (27 progressions, 3.77e12 pairings) and 21 digits (50 progressions, 9.62e11 pairings; stopped
  after its first progression and resumed) gave records identical to the uninterrupted run (best k
  204263093682143660010 = 2*3*7*11*19*..., C2 to 10^8 19.37443, equal to kt_math.constants to 9e-16); `RESUME PASS`.
  Timing of every k (`run 10 11 --tag test_everyk`): 10 digits 46 s (scoring about 18 s, refinement of the best
  20,000 about 28 s), 11 digits 199 s (scoring 182 s at 4.95e8 k/s). 12 digits would take about 30 min of scoring,
  more than 10 min, so EVERY_K_MAX = 11 (as predicted). 1-7 digits against check_small: Task 5 (T4).
- **Result after the review fixes (fix round 1):** the driver now plans the whole MINUTES of a size (stage 0 strict
  filters, then filter relaxation, then extra configurations), lays every configuration out with L*M >= 10^D (whole
  size reachable), writes a "coverage" field, takes the RUNNING lock atomically (also for `count`), keeps one checkpoint
  per tag (with a hash of the plan) and writes only its own keys. Section 3 gained checks for these (planned seconds
  between 90% and 100% of the budget for 12-75 digits; L*M >= 10^D; batch survivors below half the buffer;
  `test_lock_and_writers`: refuses a live other process for run and count, takes over a dead one, keeps another tag's
  data). `SECTION 1 PASS`, `SECTION 2 PASS`, `SECTION 3 PASS`. `tests/test_resume.py` now writes only to a scratch
  folder: `RESUME PASS` (20 digits 128 progressions, 21 digits 66 progressions, records identical apart from measured
  seconds). Timed sizes at 2 min (scratch folder): 13 digits 134 s (steps 120 s, planned 120 s; relaxation to stage 2,
  then configurations 2*3*7, 2*3*7*11, 2*3*7*11*19 added; best 3336301378410, C2 16.18552); 21 digits 142 s (steps
  137 s, planned 119 s). The test data was removed from the committed results file.

## T4: Independent small search (`software/check_small.py`)

- **Name:** T4, independent check of the card search for 1-7 digits (ruling R3: 1-7, not 1-8).
- **What it checks:** `check_small.py` uses only `kt_math` and its own squarefree test (trial division by squares of
  primes). For every squarefree k of D digits it sums the log twin factors over the primes below 10^4, keeps the top
  300, extends them to the primes below 10^5 and names the best. The best k for D = 1..7 must equal the best k that
  `kt_digits.py` (card, "every k" method) records for the same sizes.
- **Pass mark:** `ALL 7 AGREE` (a tie within 1e-9 in log C2 counts as agreement when the card's winner is one of the
  tied k). The formal T4 record is the run of tag `run1` (Task 9).
- **Prediction:** identical winners at all seven sizes (both methods score every squarefree k with the same exact
  tables; the only difference is the prime limit used for ranking, and the card refines its best to 10^8 while this
  check ranks at 10^5, so a very close pair could swap; the 1e-9 tie rule covers only exact ties).
- **Result (preliminary, test_t5, scratch folder; not the formal T4):** `ALL 7 AGREE`. Best k by size: 3, 78, 462,
  9030, 85470, 995610, 2905518 (C2 to 10^5: 1.6739, 3.7190, 8.4452, 8.6110, 9.2618, 10.1652, 11.1410), identical to
  the card's "every k" winners. Squarefree counts (k >= 2) 5, 55, 547, 5475, 54711, 547132, 5471365. check_small took 2 min 54 s
  for 1-7 digits. The formal T4 result comes from run 1 in Task 9.
