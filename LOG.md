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
