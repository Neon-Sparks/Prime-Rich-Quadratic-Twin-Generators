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
