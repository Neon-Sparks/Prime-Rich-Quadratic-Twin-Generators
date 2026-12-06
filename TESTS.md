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

