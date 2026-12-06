# Stage 1: best k for kn² ± 1 by digits — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Find, verify and tabulate the squarefree k with the largest twin constant C2(k) for P = kn² − 1, Q = kn² + 1 at every number of digits of k from 1 to 75, with a control panel, checkpoints, figures and pre-registered tests.

**Architecture:** Python programs drive CUDA C kernels compiled at run time by CuPy (NVRTC), adapted from the earlier engine in `A:\twin-rich-quadratics\software` (copied, never edited there). A table-driven family module (`kt_math.py`) gives w(p), best classes and log factors for k mod p; the GPU engine (`kt_gpu.py`) pairs residue lists by CRT, sieves, scores and refines; `kt_digits.py` runs one size at a time with checkpoints; `kt_verify.py` gives exact values, proven intervals, factorisations; a local web panel controls and shows everything.

**Tech Stack:** Python 3.13, CuPy 14.2, NumPy 2.5, gmpy2 2.3, cypari (PARI), matplotlib, RTX 4070 (CUDA 13.5 driver stack), Node + docx (paper, later plan).

**Spec:** `docs/superpowers/specs/2026-12-06-kn2-twin-generators-design.md` (sections 3 and 5). Later plans: Stage 2 Rust generator; benchmarks, paper and publication.

## Global Constraints

- Project root `A:\quadratic-twin-generators`; never modify `A:\twin-rich-quadratics`, `A:\primes` or other projects (copy files in).
- Squarefree k ≥ 2 only; a k with p² | k is never reported as a result.
- C2(k) = ∏_p (1 − w(p)/p)/(1 − 1/p)², divided by 4 (two random odd numbers = 1). p = 2: w = 0 for even k, 1 for odd k.
- Odd p ∤ k: w = 2 + (k/p) + (−k/p); odd p | k: w = 0 and ρ_P = ρ_Q = 0 (never 1 + χ).
- Single constants: C(P) = ∏ (1 − ρ_P/p)/(1 − 1/p), C(Q) likewise, normalised by 1/2 at p = 2 (so an odd k has 1/2 in each); R = C2/(C(P)C(Q)); at p = 2, R = 2 for odd k (P and Q share the root n odd) and 1 for even k.
- RH/GRH-dependent values labelled "conditional" everywhere.
- No comparison with the author's earlier projects in any output.
- Figures: no neon; colours dark blue #1f4e79, orange #c0763b, grey #7a8a99 as before.
- Every test written into TESTS.md (pass mark and prediction) before it runs; findings into LOG.md; commit at each task end.
- Results written atomically (write `.tmp`, `os.replace`, retry while Windows refuses).
- Updates to the author while runs go: a table of digits / k / C2 every 5 sizes, and graphs.

## Review Focus

1. A k divisible by an odd prime p handled with 1 + χ (w = 2 instead of 0) anywhere: maths, kernels, exact values, intervals → Task 2 test `test_p_divides_k`, Task 3 selftest case "forced 3, 7", Task 6 test `test_exact_matches_product`.
2. Odd k at p = 2 (P and Q both even for odd n) → Task 2 test `test_identity_odd_k`.
3. Squareful k slipping into results (k ≡ 0 mod 4, 9, 49 …) → Task 3 test `test_square_guard`, Task 4 test `test_results_squarefree`.
4. A run stopped or killed in the middle of a size and resumed → Task 4 test `test_resume_same_result`.
5. The panel or a second program reading `kt_digits.json` while a search writes it, or starting a card job while a command-line search holds the card → Task 8 test `test_lock_refuses` and atomic save in Task 4.

## File Structure

```
README.md  LOG.md  TESTS.md  LICENSE (GPL-3.0)  requirements.txt  .gitignore
software/_paths.py        ROOT, RESULTS, LOGS paths
software/kt_math.py       family tables, constants, counts (CPU)
software/kt_gpu.py        kernels, Layout, Search, selftest
software/kt_digits.py     configurations, every-k / sweep / forced search, checkpoints, run, count
software/kt_cpu.py        CPU-only scorer (the panel's "CPU" option; small sizes)
software/check_small.py   independent CPU search, 1–7 digits
software/kt_verify.py     exact values, finalists, intervals, factorisation
software/bach_bound.py    copied; adds L-interval for any discriminant
software/certify.py       copied; exact L(1, χ_D) for D > 0 and D < 0
software/kt_record.py     results table (md, json), README table
software/kt_figures.py    figures
panel/server.py, panel/index.html
tests/test_cpu.py         processor checks (sections per task)
research/prior_work.md
results/  logs/  report/figures/
```

---

### Task 1: Project skeleton and prior work

**Files:**
- Create: `README.md`, `LOG.md`, `TESTS.md`, `LICENSE` (copy from `A:\twin-rich-quadratics\LICENSE`), `requirements.txt` (cupy-cuda12x or as installed, numpy, gmpy2, cypari, matplotlib), `software/_paths.py`, `research/prior_work.md`
- Modify: `.gitignore` (already has `.claude/`, `results/primes_to_*.npy`, `target/`, `node_modules/`)

**Interfaces:**
- Produces: `_paths.ROOT`, `_paths.RESULTS`, `_paths.LOGS` (absolute paths; dirs created on import).

- [ ] **Step 1:** Write `_paths.py`, the three markdown skeletons (README: one-paragraph aim, "work in progress"; LOG: dated heading; TESTS: format note "test, pass mark, prediction, result").
- [ ] **Step 2:** Prior-work check (web search, standard mode): twin primes of the form kn² ± 1, Bateman–Horn constants for kn² ± 1, searches for best multipliers, N ± 1 proofs for such forms. Record sources and what each covers in `research/prior_work.md`; one LOG line on whether a search like this one exists.
- [ ] **Step 3:** Commit `"Project skeleton and prior work"`.

### Task 2: Family maths (`kt_math.py`)

**Files:**
- Create: `software/kt_math.py`, `tests/test_cpu.py` (section 1)

**Interfaces:**
- Produces:
  - `small_primes(limit) -> list[int]`, `odd_primes(limit) -> np.ndarray[uint32]` (copy).
  - `omega(k: int, p: int) -> int` direct count of n mod p with p | (kn²−1)(kn²+1).
  - `omega_table(p) -> np.ndarray[int64]` over k mod p (p = 2: [0, 1]).
  - `rho_tables(p) -> (np.ndarray, np.ndarray)` ρ_P, ρ_Q over k mod p.
  - `best_table(p) -> np.ndarray[bool]` k mod p with minimal w (p ≡ 3 mod 4: only 0; p ≡ 1 mod 4: 0 and non-residues; p = 2: 0).
  - `log_factor_table(p) -> np.ndarray[float64]` log of the normalised twin factor (p = 2: [0.0, log 0.5]).
  - `constants(k, limit=10**7) -> dict` keys `C2, C_P, C_Q, R, primes_below` (products to `limit`, including p = 2).
  - `is_squarefree_upto(k, bound) -> bool` (no p² | k for p < bound).
  - `is_prime(n) -> bool` (gmpy2 BPSW), `count_twins(k, n_max=100_000, n_min=1) -> (count: int, sum_inv: float)`, `count_job((k, n_max)) -> (k, count, sum_inv)`.
  - `IMPOSSIBLE = -1.0e6` (unused by this family but kept for kernel tables).

- [ ] **Step 1: Pre-register T1 in TESTS.md** (pass: all section-1 checks; prediction: all pass first time except possibly convergence tolerances).
- [ ] **Step 2: Write the failing tests (section 1 of `tests/test_cpu.py`, plain asserts, run as a script)**

```python
def test_omega_formula():          # every k mod p, every prime p < 200, against omega(k, p)
    for p in small_primes(200):
        for k in range(p):
            assert omega_table(p)[k] == omega(k, p)
def test_p_divides_k():            # w = 0 and rho = 0 at p | k
    for p in small_primes(200)[1:]:
        assert omega_table(p)[0] == 0 and rho_tables(p)[0][0] == 0 and rho_tables(p)[1][0] == 0
def test_three_mod_four():         # p = 3 mod 4, p not dividing k: w = 2 always
    for p in [3, 7, 11, 19, 23, 31, 43]:
        assert all(omega_table(p)[1:] == 2)
def test_best_classes():
    assert list(np.nonzero(best_table(7))[0]) == [0]
    assert list(np.nonzero(best_table(5))[0]) == [0, 2, 3]       # 0 and the non-residues mod 5
    assert list(np.nonzero(best_table(2))[0]) == [0]
def test_identity_even_k():        # C2 = C_P * C_Q * R to 1e-12 (relative), k = 6, 42, 2*3*7*11*19*13
    ...
def test_identity_odd_k():         # same for k = 3, 21, 105; and R includes the factor 2 at p = 2
    ...
def test_shanks_constant():        # k = 1: C_Q (n^2 + 1) = 1.3728134628 / 2 = 0.6864067314, within 1e-3 at limit 1e7
    assert abs(constants(1)["C_Q"] - 0.6864067314) < 1e-3
def test_count_small():            # count_twins(6, 1000) equals a direct gmpy2 loop over n < 1000
    ...
def test_squarefree():
    assert is_squarefree_upto(2*3*7*11, 1000) and not is_squarefree_upto(2*9*7, 1000)
```

- [ ] **Step 3:** Run `python tests/test_cpu.py` — expect ImportError / failures.
- [ ] **Step 4:** Implement `kt_math.py` (signatures above; tables with NumPy as in `twin_math.py`; `constants` from Kronecker/Legendre symbols of k and −k with the p | k rule; p = 2 handled explicitly).
- [ ] **Step 5:** Run `python tests/test_cpu.py` — expect `SECTION 1 PASS`. Record T1 result in TESTS.md.
- [ ] **Step 6:** Commit `"Family maths for kn^2 +- 1 (T1)"`.

### Task 3: GPU engine (`kt_gpu.py`)

**Files:**
- Create: `software/kt_gpu.py` (start from a copy of `twin_gpu.py`)
- Test: `tests/test_cpu.py` (section 2), `python software/kt_gpu.py selftest`

**Interfaces:**
- Consumes: `kt_math` tables (Task 2).
- Produces:
  - `Layout(g1, g2, masks, forced=(), g1_outer=(), seed=0, label="", choice=None)` where `forced` is a list of `(p, modulus, residues_allowed)`; `modulus` is p or p²; for class 0 at p ≡ 3 mod 4 and at 2 the modulus is p² with residues {p·c : 1 ≤ c < p} (so k/p ≢ 0 mod p); `choice` maps p → one residue mod modulus. `L = ∏ modulus`. Methods as before: `best_a(p)`, `logtab_a(p)`, `a_of_t(p)`, `ok(p)`, `classes`, `value(u1,u2,wrap)`, `split(k)`, `brute()`, `emulate()`, `score_py(k)`.
  - Groups and filter primes are primes ≡ 1 (mod 4) only (admissible = `best_table`); primes ≡ 3 (mod 4) not forced are score primes only.
  - `SQUARE_GUARD`: primes p ≤ 251 not forced; every kernel that scores k (score, brute, refine) gives `IMPOSSIBLE` when k ≡ 0 (mod p²) (k mod p² computed from the same CRT data as k mod p).
  - Kernel `ksum` (replaces `twinsum`): per prime, r = k mod p; r = 0 → twin term log(1/(1−1/p)²), single terms log(p/(p−1)) each; else c1 = (r/p), c2 = (−r/p), twin term log1p(−w/p) − 2 log1p(−1/p), singles log1p(−c/(p−1)). Returns (log C2, log C(P), log C(Q)) over odd primes; the p = 2 factors are added on the CPU.
  - Kernel `brute` scores every k (step 1, both parities) in `[lo, hi)` with the square guard.
  - `Search(...).run(keep_top=300, keep_all=False, progress=True, cap=1<<25, minutes=None, stop=None, on_progress=None)`; `on_progress(dict(pairings_done, rate, seconds))` called about every 2 s.
  - `refiner()`, `selftest() -> bool`.

- [ ] **Step 1: Pre-register T2 in TESTS.md** (pass: section 2 and selftest; prediction: rates within a factor 2 of the earlier engine, 4 × 10¹¹ to 1.4 × 10¹² pairings/s).
- [ ] **Step 2: Failing tests (section 2)**

```python
def test_layouts_emulate_equals_brute():   # 3 small layouts: sweep (no forced), forced (2, 3, 7 as p^2 classes), forced + outer
    for lay in small_layouts():
        assert lay.emulate() == lay.brute()
def test_square_guard():                   # no value of a forced layout with 3 forced is divisible by 9; none of brute() by 4
    ...
def test_score_py_matches_constants():     # score_py(k) equals sum of log_factor_table over the same primes for 20 k
    ...
```

- [ ] **Step 3:** Run section 2 — fails.
- [ ] **Step 4:** Implement `Layout` changes and kernels (`ksum`, `brute` step 1, square guard in `score`, `brute`, `ksum`).
- [ ] **Step 5:** Run section 2 — `SECTION 2 PASS`.
- [ ] **Step 6:** Selftest cases: sweep; forced (2, 3, 7, 11 as class 0, 13 as a non-residue); forced + outer; every-k block of 10⁷ at 9 digits. Each: card survivors == emulate/brute; card first-pass score within 2 × 10⁻³ (log) of Python; refined C2, C(P), C(Q) of 5 k within 1e-9 relative of `kt_math.constants(k, limit)` with the same limit. Run `python software/kt_gpu.py selftest` → `SELFTEST PASS`, rates printed. Record T2.
- [ ] **Step 7:** Commit `"GPU engine for kn^2 +- 1 (T2)"`.

### Task 4: One size at a time, with checkpoints (`kt_digits.py`)

**Files:**
- Create: `software/kt_digits.py` (start from `twin_digits.py`), `software/kt_cpu.py`
- Test: `tests/test_cpu.py` (section 3), GPU smoke test

**Interfaces:**
- Consumes: `kt_gpu.Search`, `kt_math`.
- Produces:
  - Files: `results/kt_digits.json` (`{"runs": {tag: {D: record}}, "run_settings": {tag: {...}}}`), `results/checkpoint.json`, `results/progress.json` (size, method, config, pairings_done, rate, best_k, best_C2, updated), `results/runs_ledger.txt`, control files `results/STOP`, `results/PAUSE`, lock `results/RUNNING` (pid).
  - Record per size: `method` ("every k" | "sweep" | "forced"), `configs` (list of tried configurations: forced 3-mod-4 primes), `best` (5 distinct squarefree k, each with `k, digits, C2_1e6, C2_1e7, C2_1e8, C_P_1e8, C_Q_1e8, forced_residues, seed`), `candidates` (pairings or k values evaluated), `seconds`, `seed`, `complete`.
  - `config(D, minutes) -> list[dict]` (one or more layouts per size: which 3-mod-4 primes are forced; groups/filters from 1-mod-4 primes so that L·M ≈ 10^D), `plan(D1, D2)` prints them.
  - `run(D1, D2, minutes, seed=0, tag="run1", score_to=3000, refine_to=10**8, cpu=False)`; CLI `python software/kt_digits.py run D1 D2 MINUTES [--seed S] [--tag T] [--score-to N] [--refine-to N] [--cpu]`, `plan`, `count`.
  - Exhaustive limit `EVERY_K_MAX` (set after timing 10 and 11 digits; target 12).
  - Checkpoint after every progression (combination index, best list, counters); STOP → save and exit; PAUSE → save and wait while the file exists; rerunning the same command resumes.
- `kt_cpu.py`: `score_all(D, score_to) -> list[(k, score)]` NumPy scorer for `--cpu` (practical to about 8 digits).

- [ ] **Step 1: Pre-register T3** (plan valid for 1–75; resume reproduces; GPU 1–8 digits match `check_small` in Task 5).
- [ ] **Step 2: Failing tests (section 3)**

```python
def test_plan_covers_sizes():      # for D in 1..75 every config has L*M >= 10**D / 10 and only 1-mod-4 primes in groups/filters
def test_combinations():           # per-size combination order: no repeats, deterministic for a given seed
def test_results_squarefree():     # every k in a small CPU run (kt_cpu, D = 1..5) is squarefree (full factorisation)
def test_atomic_save():            # save() while another thread reads 200 times: every read parses
```

- [ ] **Step 3:** Run — fail. **Step 4:** Implement. **Step 5:** Run — `SECTION 3 PASS`.
- [ ] **Step 6: `test_resume_same_result` (GPU):** run 20–21 digits with 0.3 min a size and a fixed seed, creating STOP after the first progression of 21; rerun; the final record equals that of an uninterrupted run with the same seed (same best k). Then time `every k` at 10 and 11 digits and set `EVERY_K_MAX` (12 if 12 digits fits in ≤ 10 min, else the largest that fits). Record in TESTS.md and LOG.md.
- [ ] **Step 7:** Commit `"Size driver with checkpoints (T3)"`.

### Task 5: Independent small search (`check_small.py`)

**Files:** Create `software/check_small.py`.

**Interfaces:** Consumes `kt_math` only (no kt_gpu, no kernels). Produces `python software/check_small.py 7` → per size the best squarefree k by product to 10⁴, top 300 extended to 10⁵, and a comparison with `kt_digits.json`.

- [ ] **Step 1:** Pre-register T4: winners for 1–7 digits identical to the GPU run. Prediction: identical.
- [ ] **Step 2:** Implement (plain Python/NumPy, separate code path for squarefree test: trial division).
- [ ] **Step 3:** Run after a GPU run of 1–7 digits; expect `ALL 7 AGREE`. Record T4. Commit.

### Task 6: Verification (`kt_verify.py`, `certify.py`, `bach_bound.py`)

**Files:**
- Create: `software/kt_verify.py`; copy and modify `software/certify.py`, `software/bach_bound.py` from `A:\twin-rich-quadratics\software`.

**Interfaces:**
- `certify.L1(D) -> dict(D0, h, reg_or_None, L1)` for a discriminant D (positive or negative): fundamental discriminant D0 = coredisc(D); L(1, χ_{D0}) = 2h·reg/√D0 (D0 > 0) or π·h/√|D0| (D0 < −4; w = 2); corrected by the Euler factor at 2 when χ_D and χ_{D0} differ there (D = 4k, D0 = k or 4k).
- `certify.exact(k) -> dict(C_P, C_Q, C2, h_P, h_Q, reg_P)`: C(P) = (1/2 or 1 at p = 2) · ∏_{odd p | k} p/(p−1) · L(1, χ_{4k})⁻¹ · ∏_{odd p ∤ k, p < 10⁷} (1 − χ/(p−1))/(1 − χ/p); C(Q) with χ_{−4k}; C2 = C(P)·C(Q)·R with R to 10⁸ (`kt_math`).
- `bach_bound.log_L_interval(D, T, primes, primes_gpu, weights) -> (est, bound)` (generalised from `interval(A, …)`, m = |D|).
- `kt_verify.py` commands: `finalists MAXD [--tag T]` (exact for every finalist ≤ MAXD, results `results/kt_finalists_<tag>.json`), `interval` (every best k, `results/kt_verified.json`, keyed by k), `factor` (PARI `factor` with 120 s limit per k in a subprocess; `results/kt_factors.json`: factorisation, `squarefree`: "proven" | "no square factor below 10^6").

- [ ] **Step 1: Pre-register T5:** (i) for 50 k (1–30 digits, odd and even, with 3 | k and 7 | k), exact C2 within 0.02% of the product to 10⁸ (`test_exact_matches_product`); (ii) `bach_bound.py` self-check passes; (iii) the interval contains the exact value for 10 k; (iv) every best value inside its interval.
- [ ] **Step 2:** Write `test_exact_matches_product` and the interval check in `tests/test_verify.py` (PARI, CPU; card for intervals).
- [ ] **Step 3:** Run — fail. **Step 4:** Implement. **Step 5:** Run — PASS (i)–(iii). Record. Commit `"Exact values, intervals, factorisation (T5)"`.

### Task 7: Results table and figures (`kt_record.py`, `kt_figures.py`)

**Interfaces:**
- Consumes: `kt_digits.json`, `kt_finalists_*.json`, `kt_verified.json`, `kt_factors.json`.
- Produces: `results/kt_record.json`, `results/kt_record.md` (columns: digits, best k, C2, C(P), C(Q), factorisation of k, squarefree status, method, seconds, candidates, seed, run, verification: exact / interval / count), README table between `<!-- table:start -->` and `<!-- table:end -->`; figures in `report/figures/`: `kt_best_c2.png` (best C2 by digits, filled = every k, open = best found), `kt_singles.png` (C(P), C(Q) and their geometric mean), `kt_runs.png` (improvements across runs, if more than one run), `kt_count.png` (counted twin values against prediction, with z panel).

- [ ] **Step 1:** Test: run both programs on a 6-size fixture `tests/fixtures/kt_digits_small.json`; files exist; md has 13 columns; no figure title or legend overlaps (render and look).
- [ ] **Step 2:** Implement; run; view each PNG. Commit `"Record table and figures"`.

### Task 8: Control panel (`panel/`)

**Interfaces:**
- Consumes: `kt_digits.py` CLI, control files, `progress.json`, `kt_record.json`, figures.
- Produces: `python panel/server.py` → http://127.0.0.1:8800 (ports 8800–8809). Controls: digits from/to, minutes per size, seed, CUDA/CPU, score cutoff, refine cutoff; Start, Stop, Pause, Resume; checks (selftest, CPU tests, small check, count, exact, intervals, factor, record). Display: job and live log (also for a search started from the command line), progress (size, method, config, pairings, candidates/s), GPU use/temperature/memory (nvidia-smi), current best k and C2, live table (all runs side by side), graphs redrawn after each size. Host-header check, `X-KT-Panel` header on POST, one job at a time, refuses card jobs while `results/RUNNING` holds a live pid.

- [ ] **Step 1:** Tests in `tests/test_panel.py` (server on a spare port): `test_state_ok` (GET /api/state 200), `test_bad_host` (403), `test_lock_refuses` (fake RUNNING with own pid → POST start run → 409 with message).
- [ ] **Step 2:** Implement (start from `A:\twin-rich-quadratics\panel`), run tests; open in the browser pane, run `plan 1 10`, screenshot. Commit `"Control panel"`.

### Task 9: Run 1, checks and first report

- [ ] **Step 1: Pre-register T6 (run 1)** in TESTS.md: settings (1–75 digits, every k up to `EVERY_K_MAX`, 2 min a size above, seed 0), pass marks (all sizes have a squarefree winner with the right digits; C2 to 10⁶/10⁷/10⁸ within 0.2%; T4 agreement), predictions (best k even and divisible by 3 at every size from 2 digits; C2 rising roughly like a constant times log of the product of the forced primes; reported, not predicted exactly).
- [ ] **Step 2:** Start run 1 in the background (log `logs/run1_1to75.log`); keep-awake; monitor; post a table every 5 sizes and the live graph to the author.
- [ ] **Step 3:** After the run: `check_small.py 7`, `kt_verify.py finalists 36`, `interval`, `factor`, `kt_digits.py count`, `kt_record.py`, `kt_figures.py`. Record T4–T6 results, LOG summary, README table.
- [ ] **Step 3b: Square multipliers (T7, pre-registered):** for 5 pairs (m, k = a²m) with a ∈ {2, 3, 5, 6, 7} and m from the table, count twin values with P < X = 10³⁰ for both (`count_twins` over n < √(X/k) and n < √(X/m)); prediction: counts for k at most those for m (equal within noise when every p | a has w_m(p) = p − 1), and C2(k)/C2(m) ≤ a. Record in TESTS.md and LOG.md (paper material for spec 3.3).
- [ ] **Step 4:** Commit `"Run 1: best k for 1-75 digits"`; send the author the table and figures; update the handoff note.
