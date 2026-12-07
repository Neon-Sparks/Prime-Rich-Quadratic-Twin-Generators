# Design: prime-rich quadratic twin generators, P(n) = kn² − 1 and Q(n) = kn² + 1

Date: 6 December 2026. Project folder: `A:\quadratic-twin-generators` (git, branch main). Author: Malcolm Christopher,
with Claude. Status: draft for the author's approval.

## 1. Intent and the why

Two stages. The project reuses the methods and code of the author's earlier projects, but it is a separate, unrelated
piece of research: **its results are not compared with those projects anywhere (tables, graphs, benchmarks or
paper)** (author, 6 Dec 2026).

1. **Research.** For every number of decimal digits d of k from 1 to 75, find the squarefree k with the largest twin
   constant C2(k) for the pair P = kn² − 1, Q = kn² + 1: every k where that is feasible, the best found in a set time
   above. Full table, graphs, independent checks, paper.
2. **Generator.** A fast, practical Rust program (CPU, optional CUDA) that uses the table to find, and where possible
   prove, very large twin primes kn² ± 1, so that researchers can reproduce the work and ordinary users can enjoy
   finding their own. Benchmarked against 6m ± 1 and k·2ⁿ ± 1.

The author's aim is to combine three things: high twin density, fast generation, and cheap rigorous proofs. The family
is promising for proofs because P + 1 = Q − 1 = kn²: if k and n are factored, both N − 1 (for Q) and N + 1 (for P) are
fully factored.

The author knows (and accepts as part of the research) that after a deep sieve the twin probability of a survivor
hardly depends on k, so a high C2 mainly saves sieving; the project measures how much each factor matters.

## 2. Goals, non-goals, anti-goals

Goals
- Best squarefree k for each d = 1..75: exhaustive for small d, selective (forced classes, CUDA) above. Every result
  saved with its seed, method, time and candidate count; resumable after any interruption.
- Correct mathematics, checked independently (CPU against GPU, exact values, proven intervals, direct counts).
- A Rust generator with the modes and options of section 6, a native window and a command line, CPU-only builds that
  work without CUDA, rigorous proof mode, export of results.
- Benchmarks on the same PC with comparable sieve depth and test strength.
- README.md, LOG.md, TESTS.md kept throughout; tests written into TESTS.md with pass marks and predictions before they
  run; git commits at milestones; a PDF paper; a repository ready to publish (the author creates the GitHub repo at
  the end).

Non-goals
- Claiming global optimality above the exhaustive range, or a predicted "maximum C2" curve (only real results are
  plotted).
- Beating the world twin-prime record or the gwnum/LLR programs on raw speed for k·2ⁿ ± 1.

Anti-goals (failure even if it "works")
- A k table inflated by square factors (see 3.3).
- Probable primes presented as proven.
- Any change to the author's earlier project folders.
- Neon styling in panels or figures (author's standing preference).

## 3. Mathematics (established facts the software rests on)

### 3.1 Local counts
For an odd prime p, let χ₁(p) = (4k/p) and χ₂(p) = (−4k/p) (Kronecker symbols; 0 when p | k).
- For p ∤ k: P has ρ₁(p) = 1 + χ₁(p) roots mod p, Q has ρ₂(p) = 1 + χ₂(p); they never share a root, so
  w(p) = 2 + χ₁(p) + χ₂(p).
- For p | k: P ≡ −1 and Q ≡ +1 (mod p), so ρ₁ = ρ₂ = w = 0. **Not** 1 + χ (which would give 1): the Kronecker symbol
  is 0 there but there is no double root. Code reused from the earlier projects must not apply 1 + χ at p | k.
- p | k: w = 0. p ≡ 3 (mod 4), p ∤ k: w = 2 for every k. p ≡ 1 (mod 4), p ∤ k: w = 0 if k is a non-residue, 4 if a
  residue.
- p = 2: k even gives w = 0 (both values odd); k odd gives w = 1.
- No k has w(p) = p, so no k is excluded by a fixed divisor. Squarefree k ≥ 2 is never a square, so P is irreducible.

### 3.2 The constants
C2(k) = ∏_p (1 − w(p)/p)/(1 − 1/p)², divided by 4 so that two random odd numbers score 1 (an odd k then carries a
factor 1/2). The paper states the normalisation explicitly.
Single constants C(P) = ∏_p (1 − ρ₁/p)/(1 − 1/p) and C(Q) likewise, normalised the same way, and
C2 = C(P) · C(Q) · R with R = ∏ (1 − (1+χ₁)(1+χ₂)/((p−1−χ₁)(p−1−χ₂))) over odd p ∤ k, and at odd p | k:
C(P) and C(Q) each have the factor p/(p − 1) and R the factor 1.
Bateman–Horn prediction for the count: #{n < N : P, Q prime} ≈ 4·C2 Σ 1/(ln P(n) ln Q(n)) (conjecture).

Consequences used by the search: each prime p ≡ 3 (mod 4) that divides k multiplies C2 by p/(p − 2) (×3 at 3, ×7/5 at
7, ×11/9 at 11, …); an even k doubles it; at p ≡ 1 (mod 4) the best classes of k are 0 and the (p − 1)/2 non-residues. So the best
k have the shape 2 · (product of small primes ≡ 3 mod 4) · cofactor, with the cofactor a non-residue modulo many
primes ≡ 1 (mod 4). How many 3-mod-4 primes to put into k (each costs digits) is the new design dimension.

### 3.3 Square multipliers (why squarefree only; a short proof goes in the paper)
If k = a²m, then kn² = m(an)²: the values of k are the values of m at n ≡ 0 (mod a). Counting twin values below the
same size X, k has about C2(k)·√(X/k) and m about C2(m)·√(X/m); at primes p | a the constant gains at most
p/(p − w_m(p)) ≤ p, so k never gives more twins than its squarefree core m, at most as many. Its C2 can still look up
to a times larger. Decision (author, 6 Dec 2026): the table ranks squarefree k only; the paper explains the
equivalence and shows a few examples.

### 3.4 Exact values and proven intervals
L(1, χ) with χ₁ real (discriminant 4k, positive) and χ₂ imaginary (−4k). Exact C(P), C(Q) from class numbers and
regulators via PARI quadclassunit on the fundamental discriminants (coredisc), correcting the Euler factors at the
primes where 4k differs from its fundamental discriminant, and multiplying by p/(p − 1) at each odd p | k (3.1);
up to about 36 digits as before. The exact formula is checked against the product to 10⁸ for many k before use
(pre-registered test).
Labelling: intervals assume RH for L(s, χ₁), L(s, χ₂) and exact values assume GRH (PARI). A Lean proof of RH for
Dirichlet L-functions was reported on 20 Nov 2026 but is not refereed, so both are labelled **conditional** in the
table and paper, with that report mentioned (same practice as the earlier projects; Claude's call). Proven intervals by te
Riele–Williams formula (3-2) (valid for any non-principal character, assuming RH for L(s, χ)), reusing bach_bound.py.

### 3.5 Proofs of large twin primes (for Stage 2)
If n has known factorisation, F = n² is a fully factored part of N ∓ 1 with F > √N as soon as n² ≥ k, so k itself
never needs to be factored (its cofactor may be a hard 70-digit number). Then:
- Q = kn² + 1: Pocklington/Brillhart–Lehmer–Selfridge N − 1 test with F = n²: for each prime q | n a base a_q
  with a_q^(N−1) ≡ 1 and gcd(a_q^((N−1)/q) − 1, N) = 1 (bases may differ per q; try small bases until one works).
- P = kn² − 1: the N + 1 test (Morrison; Brillhart–Lehmer–Selfridge) with Lucas sequences, F = n², choosing D with
  Jacobi (D/N) = −1 (and parameters per q as needed).
Cost: one full exponentiation (or Lucas chain) plus one per distinct prime of n, the latter shortened by computing
a^((N−1)/(q₁⋯q_r)) once and raising it; about two PRP-test equivalents per number when n has few distinct primes.
Proof forms to compare are therefore those with few, known primes in n. Ways to get a factored n, to be benchmarked:
n = m·2ᵉ (then N = (km²)·4ᵉ ± 1, a k·2ⁿ ± 1 shape), n = product of small primes, n a proven prime (recursive), and
unrestricted n (probable primes only, or a proof only if n happens to factor).

## 4. Approaches considered (author handed the "how" to Claude, 6 Dec)

| Part | Chosen | Alternatives and why not |
|---|---|---|
| Stage 1 engine | Reuse the earlier projects' engine: Python driving CUDA C kernels compiled by NVRTC through CuPy; new residue tables | Standalone nvcc .cu: same machine code, much rework. Rust for Stage 1: lose tested tools |
| Big numbers in Rust | GMP via the `rug` crate (needs MSYS2 to build on Windows) | gwnum: faster for k·2ⁿ ± 1 but licence does not suit a GPL repo (PRST used only as an outside yardstick). GPU squaring as in the primes project: possible later step if GMP is the bottleneck |
| Generator interface | Native window (egui/eframe) plus a command line | Local web panel: consistent with earlier projects but needs a browser |
| Stage 1 panel | Local web page (Python standard library), built from the earlier panel code | — |
| Paper | docx-js build script reading the result files, PDF via LibreOffice, as before | — |

## 5. Stage 1 design

Folder layout: `software/` (Python), `software/kernels/` (CUDA C source strings), `panel/`, `tests/`, `results/`,
`logs/`, `report/` (figures, paper build), `paper/`, `research/` (prior work, maths notes).

Programs (names may change): `kt_math.py` (tables, constants, counts; CPU), `kt_gpu.py` (kernels, layouts,
self-test), `kt_digits.py` (one size at a time: plan, run, count; checkpoints), `kt_verify.py` (exact, intervals,
finalists, factorisation of k), `kt_record.py` / `kt_figures.py`, `check_small.py` (independent CPU search),
`bach_bound.py` / `certify.py` (adapted copies).

Search methods by size (exact thresholds set from measured speed and pre-registered in TESTS.md):
- **Every squarefree k** for small d (target: up to 12 digits, about 5.5 × 10¹¹ squarefree k at 12): GPU scores every
  k by Σ log factor over primes below a cutoff; the best 20,000 are refined; squarefree checked by sieving p² for
  small p and by factoring the finalists.
- **Sweeps** for the middle sizes: every k below a primorial-type bound that is in a best class at each listed prime,
  for each choice of how many 3-mod-4 primes divide k.
- **Forced progressions** for large d: k = k₀ + Lt with the forced classes (0 at the chosen 3-mod-4 primes and at 2,
  non-residues at the 1-mod-4 primes of L), CRT pairing and the bit-sliced sieve of the earlier engine, then scoring
  and refinement to 10⁶ / 10⁷ / 10⁸. Each size tries several "how many 3-mod-4 primes in k" configurations within its
  time. Combinations of forced classes are enumerated per size (the version-2 order of the twin project) with
  configurable seed.
- Refinement as before; the 5 finalists per size are distinct k.

Run control: configurable minutes per size, seed, cutoffs, CPU or CUDA. Checkpoints: results saved after every size
and, inside a size, after every progression (combination index, best list so far), so stop, pause and resume lose at
most one progression. Pause = finish the current progression and wait; resume = continue from the checkpoint. A lock
file prevents two card jobs.

Verification: CPU checks of every formula and layout; GPU self-test against plain Python; independent CPU search for
small d; exact values of the finalists (≤ 36 digits); proven intervals for every best value; direct counts of twin
values for n below a bound (BPSW, exact below 2⁶⁴); factorisation of every best k (PARI, time-limited; squarefree
status "proven" when fully factored, otherwise "no square factor below B").

Control panel (web page on 127.0.0.1): digits from/to, minutes per size, seed, CUDA/CPU, prime cutoff; start, stop,
pause, resume; live log and progress, candidates per second, GPU use and temperature (nvidia-smi), current best k
and C2, live table and graphs (redrawn after each size), and it follows a search started from the command line.

Results table columns: d, best k, C2, C(P), C(Q), factorisation of k, squarefree status, method, time, candidates
evaluated, seed, verification status (exact / interval / count).

Figures (real results only): best C2 by d; C(P) and C(Q) and their geometric mean ("midpoint"); improvements across
runs; counted twin values against the prediction. No comparison with the author's earlier projects.

## 6. Stage 2 design (Rust)

Cargo workspace in `generator/`: `core` (sieve, tests, proofs, k database), `cuda` (sieve kernels; PTX compiled by
nvcc at build time and also committed, loaded at run time through the CUDA driver API, e.g. the `cudarc` crate, so
users need only an NVIDIA driver), `cli`, `gui` (eframe/egui). The research table is embedded as data.

Candidate generation for fixed k: P or Q divisible by p ⇔ n ≡ ±r₁ or ±r₂ (mod p) where r₁² ≡ k⁻¹, r₂² ≡ −k⁻¹ (when they
exist), so the sieve removes up to 4 residues of n per prime. Segmented bitset sieve over n (CPU threads; CUDA
kernel per segment), sieve depth configurable or chosen automatically from a measured cost model.

Tests: Fermat/strong PRP base 3 on P, then on Q only if P passes; BPSW optional; random or sequential n; exact-size
mode picks the n range from the target digits.

Proof mode: n built with known factorisation (forms of 3.5); BLS N − 1 for Q and N + 1 (Lucas) for P; a plain-text
certificate per pair (k, n, factorisation, bases, Lucas parameters) and an independent re-check command. Results
marked "probable" or "proven" everywhere.

Modes: exact size (pairs of a given number of digits); multiple pairs (a given number of pairs); largest possible
(step the size up within the time and hardware available); continuous (until stopped); custom k (user's multiplier,
checked squarefree-or-warned and non-square); automatic k (from the embedded research table, by target size);
benchmark.
Options: target digits; minimum and maximum digits; number of pairs; duration in seconds, minutes, hours or days, or
unlimited; seed; random or sequential n; automatic or manual k; CPU only, CUDA, or both; CPU thread count; GPU
device; sieve depth (or automatic); test strength (Fermat base 3 / strong PRP / BPSW-style); rigorous proof mode;
autosave and checkpoint interval. No built-in size limit: arbitrary precision throughout.

Interface: settings, chosen k and C2, target size, elapsed/remaining time, candidates and rate, sieve rejection rate,
tests done, pairs found, largest pair, CPU/GPU use, memory estimate; copy/save/export (k, n, full numbers, digits,
time, status: probable or proven, shown distinctly).

Size targets (Claude's call): GMP first, aimed at probable pairs of a few thousand to tens of thousands of digits and
proven pairs where the proof form allows; the practical ceiling is measured, not imposed. A GPU squaring back end is
considered only if the benchmarks show GMP is the bottleneck, and only with the author's go-ahead.
Distribution (Claude's call): source with build instructions, plus a prebuilt Windows program (GNU toolchain, GMP
linked statically, LGPL-compatible with GPL-3.0; PTX bundled) in the GitHub release, so ordinary users need not
install MSYS2.

Benchmarks (`bench/`): same PC, same sieve depth rule and same test code (GMP) for kn² ± 1 (restricted and
unrestricted n), 6m ± 1 and k·2ⁿ ± 1; PRST as an outside yardstick for k·2ⁿ ± 1. Measured: candidates per second,
sieve survivors, tests per twin, time per twin at several sizes, proof cost, and the effect of C2 of k at different
sieve depths.

### 6.1 Selectable methods (author's request, 6 Dec 2026)
The author wants the Rust generator to offer different techniques to choose from (drop-down lists in the window,
matching options in the command line), including whether to use a k from the research table, and wants the program
and benchmarks to work out which combinations are best and whether the k advantage survives — while still producing
proofs. Design rule: **sieves only remove candidates and never declare a number prime**; only the PRP test and the
proof decide. So every method and combination is safe for proofs; a faulty sieve can only lose pairs, and that is
tested (every exact sieve must leave identical survivors on the same n range).

Four independent choices, each a drop-down:
1. **k source:** best k from the table for a chosen number of digits; custom k; random squarefree k of the same size
   (the fair no-advantage baseline); comparison families 6m ± 1 and k·2ⁿ ± 1 (exponent n).
2. **n shape:** built from known primes (n = M·c, M fixed with known factors, c small and factored) — always provable;
   m·2ᵉ — always provable; unrestricted n — probable only, labelled so. Primes q | n can never divide P or Q, so a
   structured n also sieves for free at the primes k does not cover (e.g. primes ≡ 3 mod 4 not dividing k).
3. **Sieve:** wheel / CRT generation of n; segmented sieve (CPU threads); bucket sieve for large sieving primes;
   bitset sieve on the card (CUDA); batch-GCD (product tree) for very large primes; trial division as the slow
   reference. Methods may be combined in stages (e.g. wheel → segmented → card). Depth manual or automatic (stop when
   removing one more candidate costs more than one PRP test, from measured costs). Roots of kn² ≡ ±1 mod p
   (Tonelli–Shanks / Cipolla) computed once per k. Sieve of Atkin is not offered: it enumerates ordinary primes, not
   prime values of kn² ± 1.
4. **Test and proof:** PRP (Fermat base 3 / strong / BPSW) of both numbers with GMP (rug); then BLS/Pocklington for Q
   (Q − 1 = kn²) and Morrison/Lucas for P (P + 1 = kn²); one certificate format for every combination; independent
   re-check command that shares no code with the generator's tests.

Why k helps: a table k has w(p) = 0 at many small primes (2, 3, 7, 11, 19, 23, 31, … and the primes ≡ 1 mod 4 where k
is a non-residue), so it acts as a built-in wheel: the sieve has nothing to remove there. Benchmark mode runs a grid
k source × n shape × sieve method × depth and reports survivors, pairs per hour, proofs per hour and pairs found
against the C2 prediction — the direct measurement of whether the k advantage survives a deep sieve.
The option set is provisional (author, 6 Dec): methods are tested and benchmarked (pre-registered in TESTS.md),
and options that do not earn their place may be changed or dropped; defaults are set from the measurements.

Refinements (outside suggestion, accepted 6 Dec 2026, with Claude's notes):
- **Complementary factors of n:** M is built from the primes where k still has w(p) > 0 (primes ≡ 3 mod 4 not
  dividing k; primes ≡ 1 mod 4 where k is a residue, w = 4), smallest and highest-gain first. Note: q | n removes the
  same candidates a sieve at q would remove, so per surviving candidate the twin chance is the same as for a sieved
  unrestricted n; the gain is saved sieve work and a factored n for proofs, not more pairs per test. The benchmark
  measures this rather than assuming it.
- **Proof eligibility:** a factored n makes a proof possible, not certain. The certificate step checks every
  condition itself: factored part F = n² (times any proven factors of k) above the theorem's bound (F > √N for
  Pocklington/Morrison; BLS bounds when smaller), and a witness for every prime q | F (base a for Q; Lucas parameters
  with (D/N) = −1 for P), trying further bases when one fails. If any condition is not met the pair stays
  "probable" — never silently "proven". n must also be large enough (n ≳ √k) for F = n² to clear the bound.
- **Fair, end-to-end benchmarks:** every measurement includes sieve preparation (roots, prime lists, card set-up),
  sieving, PRP tests, proofs and certificate writing, with memory use, CPU and GPU use recorded; time per proven pair
  is the headline figure, time per probable pair second.
- **Survivor equality:** sieve methods are compared on exactly the same k, n range and sieving-prime set (same
  cutoff); only exact sieves take part in the equality test.

Arithmetic back ends for very large sizes (outside suggestion, 6 Dec 2026; Claude's notes):
- GMP stays the default. An optional FFT back end for the expensive PRP and proof steps — a library such as gwnum
  (used by LLR; its licence must be checked against GPL-3.0 before linking) or an own GPU FFT squaring — is added only
  if the Stage 2 benchmarks show GMP's arithmetic is the bottleneck, and with the author's go-ahead (as in section 6).
- kn² ± 1 with a general n is not a special form, so a fast special-form reduction does not apply; only generic
  modular reduction does. But the n shape m·2ᵉ gives P, Q = K·2^(2e) ± 1 with K = k·m²: a twin pair of the k·2ⁿ ± 1
  kind, where the Proth (Q) and LLR/Lucas (P) tests are fast when K is small. So "n = m·2ᵉ with a small table k" is
  the shape to benchmark first at large sizes.
- Scale check: proving one 300,000-digit pair is realistic; finding one is not, on one PC. Near 10^300000, ln N ≈ 690,000;
  after a sieve to 10^12 a survivor is prime with probability about e^γ·ln(10^12)/ln N ≈ 7·10⁻⁵, so of the order of
  10⁸ tests per twin pair (a few minutes each even with fast FFT arithmetic). Realistic targets on this PC are set
  from the measured costs.

### 6.2 Record-hunt mode: getting an advantage at large sizes (author's request, 6 Dec 2026)

The author asked for every clever way to reach larger twins. The fixed point first: after a sieve to B, a surviving
pair is a twin with probability about (e^γ·ln B / ln N)², whatever k or n is used, so the expected number of tests per
twin is about (ln N / (e^γ·ln B))². A high C2 gives more survivors per stretch of candidates, but not fewer tests per
twin once the sieve is deep. The advantages therefore come from four levers, which multiply:

1. **Stay in the family, use the fast special form.** With n = 2^e, kn² ± 1 = K·2^(2e) ± 1. Fix e and let K vary.
   Both sides then have one-exponentiation proofs (Proth's theorem for +1, the Lucas–Lehmer–Riesel test for −1,
   valid for K < 2^(2e)), and the arithmetic suits weighted FFT squaring. This is the record-hunt mode's default form.
2. **Deep GPU sieve.** With e fixed, each sieving prime p needs one residue r = 2^(−2e) mod p and then removes the
   classes K ≡ ±r mod p. A GPU can push B far deeper than a CPU sieve: tests per twin at 71,300 digits fall from about
   1.1·10⁷ (B = 10¹²) to 6.3·10⁶ (10¹⁶) and 5.6·10⁶ (10¹⁷). The sieve stops when removing one more candidate costs
   more than testing it (measured, not assumed).
3. **Cheaper tests.** Own weighted-FFT squaring for K·2^m ± 1 (CPU with AVX2/AVX-512, and CUDA), with many
   same-size candidates tested together on the GPU. GMP stays the reference and the default for general k.
4. **Use the whole PC at once.** GPU sieving runs ahead of testing; CPU cores and the GPU test from one shared
   queue; the −1 side is tested first and the +1 side only when it is prime (about 1 in 2,500 at 71,300 digits).

Rejected after checking: P−1 factoring before each test (deep sieving over K is cheaper); testing both sides at once
modulo PQ (twice the size, no saving); bases other than 2 or a fixed k from the table to remove small primes for free
(the sieve already removes them at no real cost, and base 2 has the fastest arithmetic).

Where the Stage 1 table still helps: in general mode (fixed k, varying n) and at sizes where the sieve is shallow,
the best k gives more twins per stretch of n. The benchmarks measure where the special form takes over.

Targets, as a ladder (rough estimates for this PC, i5-11400F and RTX 4070; figure `report/figures/stage2_cost_estimate.png`,
assumed 2 tests/s at 71,300 digits for the full stack). Real rates from the Stage 2 benchmarks replace these numbers:

| Twin size | Tests per twin (B = 10¹⁷) | Full stack | Plain GMP on CPU, B = 10¹² |
|---|---|---|---|
| 10,000 digits | 1.1·10⁵ | about 15 minutes | about 10 hours |
| 20,000 digits | 4.4·10⁵ | about 4 hours | about 7 days |
| 50,000 digits | 2.7·10⁶ | about 8 days | about 10 months |
| 71,300 digits (enters the Prime Pages top-20 twin list) | 5.6·10⁶ | about 1 month | about 3.5 years |
| 300,000 digits | 9.8·10⁷ | about 30 years | out of reach |

Times are expected values: a search can be lucky or unlucky (about a 63% chance by the expected time, 86% by twice
it). A run longer than a day needs the author's go-ahead. The panel shows the running chance of success.

Author's decision (6 Dec 2026): calibrate first, then optimise, then go higher.
- Calibration searches at 1,000, 5,000 and 10,000 digits come first. Each records the sieve time and depth, tests
  per second, tests to the twin, and total time per proven pair, and is compared with the prediction above. The
  measured times replace the estimates in the ladder.
- Every part is then optimised as far as possible (sieve, test arithmetic, CPU/GPU scheduling), re-measured at the
  same three sizes after each change, before any search above 10,000 digits.
- Each calibration and optimisation step gets a pre-registered prediction in TESTS.md.
- Revised by the author (6 Dec 2026): "calibrate with a lower target. Right now we are getting the software right first."
  The first calibration (plan 2A) uses 300, 1,000, 2,000 and 3,000 digits (3,000 added by the author: about 5 minutes
  per twin at the top size while testing); at 5,000 and 10,000 digits it only measures test
  and sieve speed. Searches at 5,000 and 10,000 digits come after the optimisation plans.
- Calibration also measures the table-k advantage directly: table k against ordinary squarefree k at the same size,
  at several sieve depths (none, shallow, deep), recording survivors per candidate, tests per twin and time per
  proven twin. The prediction to test: the table k wins clearly at shallow depth, and the gap in tests per twin
  closes as the sieve deepens, while its savings in sieve time and number size remain.

Before planning Stage 2: short prior-work check of how established twin searches sieve and prove (e.g. NewPGen and
tpsieve for sieving, LLR for k·2ⁿ ± 1 proofs); outside programs are yardsticks only, never results of this project.

### 6.3 Plan 2C: own fast squaring on the CPU (Claude's calls, 7 Dec 2026)

Why: the calibration (plan 2A) predicts 14 h per twin at 10,000 digits with GMP squaring (32 µs per 10k-digit square,
then the special reduction). The squaring is over 90% of a test. Measured options (research/stage2_speedups.md):
- an off-the-shelf double FFT (rustfft, AVX2) squares a 10k-digit number in about 15 µs (2x);
- FLINT's exact small-prime FFT is only 1.2x at 10k digits (2.5x at 70k) and slower below 5k;
- a gwnum-class AVX-512 transform is expected at 8-12 µs (3-4x).

Approach (Claude's call; the author asked for the fastest possible and left the how):
1. A squaring module in kt-core: a zero-padded, real-input complex double FFT with balanced digits, the digit size per
   transform length chosen from measured round-off error, then a carry back to an exact integer and a reduction mod
   K·2^m ± 1 (as built: Montgomery reduction with R = 2^m on the raw limbs for K < 2^64, the special-form reduction for
   larger K). First with rustfft as the transform (correctness and the first 2x), then an own AVX-512
   transform behind the same interface (rustfft stays as the reference it is tested against).
2. Safety, because a floating-point error could silently turn a prime into "composite" and lose a twin:
   - every squaring checks its largest round-off error; above 0.25 that squaring is redone exactly with GMP and counted;
   - the digit size keeps the measured largest error far below that (target under 0.1 on random inputs);
   - a fixed share of −1 composites (default 1 in 100) is re-tested with GMP; any disagreement stops the hunt;
   - every +1 composite that follows a prime −1 side is re-tested with GMP (added in the final review of plan 2C;
     these are rare and each could be a lost twin); any disagreement stops the hunt;
   - certificates are still verified with GMP and re-checked by recheck_cert.py, so no false twin can be "proven".
3. `--reduce fft` joins `special` and `generic`; `auto` picks the fastest measured at the size (the default).
4. Rejected for now: an IFMA 52-bit integer NTT (exact, but a second large transform to write; revisit if the double
   FFT's error margin limits the digit size); FLINT (small gain at our sizes, not packaged for our toolchain); a
   Gerbicz check (covered by the round-off check, the composite spot checks and certificate verification).
Success: a 10k-digit test at least 2x faster than the special GMP path with rustfft, and 3x with the AVX-512
transform, verdicts identical to GMP on every tested number; calibration repeated at 1,000-3,000 digits and timing at
5,000 and 10,000 digits.
(Re-scoped during plan 2C, recorded 7 Dec 2026: the own AVX-512 transform was not written; rustfft stays the
transform, with AVX-512/AVX2 passes around it and Montgomery reduction for K < 2^64. Measured: 2.66x at 10,000 digits
(0.44 s against 1.18 s, T19/T18), so the 2x target was met and the 3x target was not.)

### 6.4 Plan 2B: deep GPU sieve running alongside the CPU tests (Claude's calls, 7 Dec 2026)

Why: after plan 2C a 10,000-digit twin is predicted at 5.6 h, and at that size the hunt is sieve-limited. The CPU
sieve (about 6.8·10⁷ primes/s, T13) stops at the cap 2^40 ≈ 1.1·10¹², while the best depth for one twin is about
2·10¹³ to 8·10¹³ and for many twins at one m about 10¹⁵ (`research/stage2_novel_ideas.md` §4a: one prime p removes
about 2T/p of the T candidates tested, so the best depth is about 2·T·t_test·rate). Estimated gain: about 1.35x per
twin at 10,000 digits for one twin, 1.55x for 20 twins at one m, about 1.8–2.0x at 70,000 digits.

Approaches considered:
- **A. GPU sieve stage, then test (chosen as the first step).** A CUDA kernel takes the record sieve from its CPU depth
  to a deeper bound before or while the tests run. Simple to check against the CPU sieve, reusable file per m.
- **B. GPU sieve running during the CPU tests (chosen as the second step).** The GPU keeps deepening one big pool
  while the CPU cores test; struck K leave the untested queue. The GPU is otherwise idle during tests, so its sieve time
  is free; the depth seen by the tests rises as the hunt goes on.
- C. Batched GPU tests (plan 2D) instead: the largest single multiplier at 70,000 digits but high effort and risk; it
  comes after 2B, since a deep sieve helps every testing method.
- Rejected: shipping the primes from the CPU (10¹⁵ needs about 3·10¹³ primes, far too many to transfer); an OpenCL
  path (the PC has an NVIDIA card and CUDA 13.5; CUDA is what the design names).

Design (Claude's calls):
1. **Kernel.** Each block takes a segment of [B0, B1), finds its primes with a segmented sieve of Eratosthenes in
   shared memory (base primes up to √B1 made once on the CPU and copied to the card; 3.2·10⁸ is enough for 10¹⁷),
   then for each prime p computes r = 2^(−m) mod p as ((p+1)/2)^m with 64-bit Montgomery arithmetic, and the
   two indices of odd K it strikes: K ≡ r (p | N − 1) and K ≡ −r (p | N + 1). A hit (p, K) inside the K range is
   appended to a buffer (atomic counter). For p larger than the range most primes hit nothing, so the output is small.
   Primes smaller than the range strike many K each; for those the bitset itself lives on the card (one bit per
   odd K: 125 MB for the 10⁹ odd K of a 10,000-digit hunt, well inside the 12 GB) and is cleared there with atomic AND,
   since on the CPU this memory-bound part takes most of the sieve time (T20: 61 s of a 2^30 sieve at 10,000 digits
   was clearing about 10⁹ bits). For these primes the card returns each prime's r and the CPU recomputes and compares
   every one (one exponentiation per prime, cheap below 10⁹); the strike pattern itself is tested bit for bit against
   the CPU sieve.
2. **Host.** Rust through the CUDA driver API (`cudarc`), behind a cargo feature `cuda`; the kernel source is
   compiled to PTX by nvcc when available and the PTX is committed, so a build without nvcc still runs on a card.
   Without the feature or without a card the program behaves exactly as now.
3. **Safety, because a wrong strike could silently remove a twin:** every hit of a prime above the range is checked on the CPU
   ((K·2^m ∓ 1) mod p = 0 with exact arithmetic) before its bit is cleared, and a hit that fails stops the sieve with
   an error. A sieve only removes candidates, so a missed hit costs time, never a twin; a test compares the GPU and CPU
   sieves bit for bit on ranges both can reach, and the GPU prime counts against known π(x).
4. **Record and resume.** The sieve file per tag keeps its depth as now; GPU stages are recorded as stages with
   their own time and rate. `kt sieve --gpu` and `kt hunt --gpu` (with `--gpu-depth`, default: the best depth from the
   measured rates); the GPU's rate replaces the CPU's in the depth rule when the GPU is used.
5. **Step B (during tests):** a GPU thread deepens the shared sieve in stages; the hunt's untested queue is filtered
   by the newest bitset whenever a batch is taken. Results (twins, proofs) do not depend on timing; only which K
   are tested does, and every record states the depth each test saw (the depth at its batch).
Success: GPU survivors identical to the CPU sieve wherever both run; every hit verified; a measured GPU rate (the
estimate is 1–4·10⁹ primes/s); and a re-calibration whose time per twin at 5,000 and 10,000 digits beats the plan 2C
prediction (20.6 min and 5.6 h) by at least 1.25x.

## 7. Paper and publication
Build script in `report/` (docx-js, as before) reading the result files. Sections: abstract; objectives; mathematical background; derivation of the
constants; modular residue optimisation; search method; CUDA implementation; complete results 1–75; tables and
graphs; verification; twin-prime generation experiments; Rust generator performance; primality-proving experiments;
comparison with existing methods (6m ± 1, k·2ⁿ ± 1, published twin-prime methods; not the author's earlier
projects); limitations; conclusions; future work; references. Every statement
labelled as established mathematics, proven result, computational observation or conjecture. Repository with
licence (GPL-3.0, as the earlier projects), build instructions for Windows (and Linux where possible), requirements,
reproducible commands.

## 8. Order of work
1. Folder, git, README/LOG/TESTS skeletons; installs (Rust, MSYS2 + GMP build for rug); prior-work check.
2. Stage 1 maths module and CPU tests; adapt the GPU engine; self-test; independent small search.
3. Run 1 (1–75 digits), checks, record, figures; possibly run 2.
4. Stage 2 core (CPU), proofs, CLI; then CUDA sieve; then GUI.
5. Benchmarks; generation and proof experiments.
6. Paper, README, publication prep.

## 9. Decisions made by the author
- Squarefree k only (6 Dec 2026).
- Every k at small lengths, selective above; benchmark against the other methods.
- Installs allowed ("you can install anything needed").
- New folder on A: for the project; earlier projects untouched.
- Not related to the earlier projects and not compared with them (graphs, benchmarks, paper); their code and methods
  may be reused (6 Dec 2026). This replaces the brief's items "comparisons with my previous twin-rich quadratic
  research" and "benchmark against my previous twin-rich quadratic generator".

## 10. Claude's calls on the review questions (author may override)
- RH/GRH results labelled conditional (3.4).
- Stage 2 size targets and distribution (section 6).
- Run budget: default 2 minutes a size above the exhaustive range (about 2 to 3 hours for 1–75), set in the panel;
  any run expected to take more than a day is asked first. The exhaustive limit (target 12 digits) is fixed after
  timing 10 and 11 digits.

## 11. Left to the builder
Exact size thresholds per method, layouts and cutoffs (from measured speed); file names; GUI layout details; the
cost model for sieve depth; which proof variants to keep after benchmarking.
