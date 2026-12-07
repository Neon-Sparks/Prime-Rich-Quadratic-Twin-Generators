# Prime-rich quadratic twin generators: the best multipliers k for kn² ± 1, and a fast proving generator for twin primes K·2^m ± 1

**The author** · First release, 7 December 2026 · Scope of this release: proven twin primes up to 5,000 digits

---

## Abstract

We study twin primes of the form P(n) = kn² − 1, Q(n) = kn² + 1 and ask two questions. First, which squarefree
multiplier k of a given number of decimal digits gives the most twin pairs, as measured by the Bateman–Horn twin
constant C2(k)? Second, how fast can large twins of this family be found and *proven* on one desktop PC?

For the first question we derive the local counts and the constants C2(k), C(P) and C(Q), explain why only
squarefree k need be ranked, and search every size of k from 1 to 75 digits. Every squarefree k was scored for 1–11
digits; above that the best k found in two minutes per size is reported. The best C2 rises from 1.67462 (k = 3, one
digit) to 27.06819 at 75 digits (largest value 27.07605 at 73 digits). Every one of the 75 winners is proven
squarefree by full factorisation; exact values (conditional on GRH) are given for 1–36 digits and proven intervals
(conditional on RH) for all 75 sizes, and counted twin values agree with the predictions (mean z = −0.04).

For the second question we write a Rust generator that searches K·2^m ± 1 (the family member with n = 2^e), sieves
over K, proves the −1 side with the Lucas–Lehmer–Riesel (LLR) test using Rödseth's start value and the +1 side with
Proth's theorem, and writes a certificate that an independent Python program re-checks. Its arithmetic went
through four measured stages: GMP with a special-form reduction, our own floating-point FFT squaring with round-off
checks and a GMP fallback, a fast step pipeline with AVX-512/AVX2 passes, and a division-free Montgomery
reduction with R = 2^m. One LLR test at 10,000 digits fell from 4.07 s (GMP, generic reduction) to 0.443 s, 2.66
times faster than GMP with the special-form reduction. The whole program found and proved twins of about 300 to 3,000
digits in pre-registered calibration runs; every certificate re-checks. A deep sieve evens out the advantage of a
high-C2 k: the Stage 1 table k gives 4.6 to 57 times more twins per range of candidates, but about the same time
per twin. With the current software the predicted time per twin on the whole PC (a hunt for 20 twins) is 2.5 minutes at 3,000 digits,
20.6 minutes at 5,000 and 5.6 hours at 10,000 digits. Every test was written down with a prediction before it ran;
we report which predictions were met and which were missed. The final pre-registered hunt found and proved three
twin prime pairs of exactly 5,000 digits in 71 minutes, among them 1037982114183·2^16568 ± 1 (Section 6.2).

---

## Contents

1. [The question](#1-the-question)
2. [Mathematics](#2-mathematics)
3. [Stage 1: the best k for 1–75 digits](#3-stage-1-the-best-k-for-175-digits)
4. [Stage 2: the generator](#4-stage-2-the-generator)
5. [Testing the methods](#5-testing-the-methods)
6. [Results](#6-results)
7. [Limitations and future work](#7-limitations-and-future-work)
8. [Reproducibility](#8-reproducibility)
9. [References](#9-references)
- [Appendix A: full Stage 1 table](#appendix-a-full-stage-1-table)

Labels used throughout. **Proven**: a mathematical proof or a primality certificate. **Exact (conditional on
GRH)**: computed from class numbers, which assumes the generalised Riemann hypothesis. **Interval (conditional on
RH)**: a proven range that assumes the Riemann hypothesis for the L-functions involved. **Measured**: a timing or
count from a recorded run. **Predicted / estimate**: a model output, never presented as a measurement. A
Lean-checked proof of the Riemann hypothesis for Dirichlet L-functions was reported on 20 November 2026 but has not
been refereed, so the project keeps the word "conditional" (design spec §3.4).

---

## 1. The question

A pair of primes that differ by 2 is a *twin prime pair*. For a positive integer k, the two quadratics

```math
P(n) = kn^2 - 1, \qquad Q(n) = kn^2 + 1
```

differ by 2 for every n, so each n for which both are prime gives a twin pair. Whether infinitely many such n exist
is open for every k (it is a case of the Bateman–Horn conjecture [1, 2]), but the conjecture predicts how many there
should be, and the prediction depends strongly on k through a constant C2(k).

The project asks:

1. **Which k?** For each number of decimal digits d of k from 1 to 75, which squarefree k has the largest twin
   constant C2(k)? (Stage 1.)
2. **How fast?** How fast can large twins of this family be found and proven on one PC (an Intel i5-11400F with 6
   cores and 12 threads, and an NVIDIA RTX 4070 used for the Stage 1 search)? (Stage 2.)

A short search of prior work (`research/prior_work.md`) found the general Bateman–Horn framework, work on single
polynomials such as n² + 1 [3, 4], one paper on the pair n² + 1, n² + 3 [5], and the twin-prime records, all of the
form K·2^n ± 1 [6, 7]; it found no ranking of multipliers k for the pair kn² − 1, kn² + 1 and no table by digits of k.
This is the result of a limited web search, not proof that none exists.

The two questions turn out to be linked in an instructive way: a high C2(k) means more twins in a given range of n,
but after a deep sieve the chance that a surviving candidate is a twin hardly depends on k (Section 2.7, measured
in Section 5.3). So the second stage uses the family member with n a power of 2, K·2^m ± 1, where proofs are cheap
and the arithmetic is fast.

---

## 2. Mathematics

Sources: design spec `docs/superpowers/specs/2026-12-06-kn2-twin-generators-design.md` §3, and the module
docstring of `software/kt_math.py`.

### 2.1 Local counts

Fix k ≥ 2 squarefree. For a prime p, let w(p) be the number of residues n mod p for which p divides P(n)·Q(n), and
ρ_P(p), ρ_Q(p) the numbers of roots of P and Q mod p. For an odd prime p write (a/p) for the Legendre symbol
(0 when p | a).

- **p odd, p ∤ k.** kn² ≡ 1 has 1 + (k/p) solutions and kn² ≡ −1 has 1 + (−k/p). The two sets never meet, so
  ```math
  w(p) = 2 + \left(\tfrac{k}{p}\right) + \left(\tfrac{-k}{p}\right).
  ```
  If p ≡ 3 (mod 4), then (−1/p) = −1, so (k/p) and (−k/p) have opposite signs and **w(p) = 2 for every k**. If
  p ≡ 1 (mod 4), the two symbols agree, so w(p) = 0 when k is a non-residue mod p and w(p) = 4 when it is a residue.
- **p odd, p | k.** Then P ≡ −1 and Q ≡ +1 (mod p), so w(p) = ρ_P = ρ_Q = 0. (Not 1 + (k/p) = 1: the symbol is 0 but
  there is no root.)
- **p = 2.** For even k both values are odd, w(2) = 0; for odd k both are even when n is odd, w(2) = 1.

No k has w(p) = p, so no fixed prime divides every pair, and for squarefree k ≥ 2 the polynomial kn² − 1 is
irreducible. Test T1 checks the closed form for w(p) against a direct count for every k mod p and every prime
p < 200.

### 2.2 The constants C2, C(P) and C(Q)

The Bateman–Horn constants, normalised so that two random odd numbers of the same size score 1:

```math
C_2(k) = \frac14 \prod_{p} \frac{1 - w(p)/p}{(1 - 1/p)^2}, \qquad
C(P) = \frac12 \prod_{p} \frac{1 - \rho_P(p)/p}{1 - 1/p}, \quad C(Q)\ \text{likewise},
```

with the products over all primes p (p = 2 included; the 1/4 and 1/2 undo the factor at 2 of two random odd
numbers). They are linked by

```math
C_2 = C(P)\, C(Q)\, R, \qquad R = \prod_p \frac{1 - w(p)/p}{(1 - \rho_P(p)/p)(1 - \rho_Q(p)/p)},
```

where at p = 2 an odd k contributes 1/2 to each of C(P), C(Q) and 2 to R, and an even k 1 to each. The conjectured
count is

```math
\#\{n < N : P(n), Q(n) \text{ both prime}\} \approx 4\, C_2(k) \sum_{n < N} \frac{1}{\ln P(n)\, \ln Q(n)}
```

(the 4 undoes the 1/4). Consequences used by the search (design spec §3.2):

- every prime p ≡ 3 (mod 4) that divides k changes its factor from (1 − 2/p)/(1 − 1/p)² to 1/(1 − 1/p)², that is
  multiplies C2 by p/(p − 2) (×3 at p = 3, ×7/5 at 7, ×11/9 at 11, …);
- an even k doubles C2 against an odd k;
- at p ≡ 1 (mod 4) the best classes of k are 0 and the (p − 1)/2 non-residues.

So the best k have the shape 2 · (small primes ≡ 3 mod 4) · cofactor, with the cofactor a non-residue modulo many
primes ≡ 1 (mod 4). How many primes ≡ 3 (mod 4) to put into k (each costs digits) is the main design choice of the
search.

### 2.3 Why squarefree k only (square multipliers, T7)

If k = a²m, then kn² = m(an)²: the values of k are exactly the values of m at the n divisible by a. Counting twin
values below the same size X, k gives about C2(k)·√(X/k) and m about C2(m)·√(X/m). At each prime p | a the constant
of k gains at most a factor p/(p − w_m(p)) ≤ p, so **k never gives more twins below X than its squarefree core m**,
even though its C2 can look up to a times larger (design spec §3.3). A table ranking all k by C2 would therefore be
inflated by square factors; the search ranks squarefree k only.

Test T7 (`software/t7_square.py`, `results/t7_square.json`) counted twin values below the same X for five pairs
(m, k = a²m), with m the run 1 best k of 1–5 digits:

| a | m | k = a²m | count for m | count for k | k/m | w_m(p) at p \| a | C2(k)/C2(m) |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 12 | 17,284 | 17,284 | 1.000 | w(2) = 1 = p − 1 | 2.0000 |
| 3 | 78 | 702 | 30,691 | 10,397 | 0.339 | w(3) = 0 (3 \| m) | 1.0000 |
| 5 | 462 | 11,550 | 62,486 | 12,382 | 0.198 | w(5) = 0 | 1.0000 |
| 6 | 9,030 | 325,080 | 53,701 | 9,008 | 0.168 | w(2) = w(3) = 0 | 1.0000 |
| 7 | 85,470 | 4,188,030 | 50,636 | 7,268 | 0.144 | w(7) = 0 (7 \| m) | 1.0000 |

In the one pair where every p | a already has w_m(p) = p − 1 (a = 2, m = 3 odd: twin values of m already need n
even) the counts are identical; in the others the count falls to about 1/a. The prediction (count for k at most
that for m, and C2(k)/C2(m) ≤ a) held in all five pairs.

### 2.4 Exact values (conditional on GRH) and proven intervals (conditional on RH)

The products in Section 2.2 converge slowly. For p ∤ 2k the factor of C(P) is (p − 1 − χ(p))/(p − 1) =
1 − χ(p)/(p − 1) with χ(p) = (k/p), so C(P) behaves like a constant times 1/L(1, χ) for the real quadratic character
of discriminant 4k, and C(Q) likewise for −4k; R converges absolutely. This gives two ways to pin the constants down
(`software/certify.py`, `software/bach_bound.py`, `software/kt_verify.py`):

- **Exact values, conditional on GRH.** L(1, χ) for the fundamental discriminant D0 of Q(√k) and Q(√−k) follows from
  the class number and regulator, computed with PARI's `quadclassunit` (which assumes GRH). The Euler factors at the
  primes where 4k differs from D0 are corrected, the factor p/(p − 1) is applied at each odd p | k, and R is
  computed as a product to 10^8. Test T5 (i) checked the formula on 50 squarefree k of 1–30 digits: the largest
  relative difference from the product to 10^8 was 7.75·10⁻⁵ (predicted about 10⁻⁵: the right order, a few times
  larger), all below the 2·10⁻⁴ pass mark. Exact values are reported for the best k of 1–36 digits.
- **Proven intervals, conditional on RH.** The te Riele–Williams bound (formula (3-2), T = 5·10^8) [8] on log L(1, χ),
  valid for a non-principal character under RH for L(s, χ), gives a range for C(P), C(Q) and hence C2. T5 (ii) checks
  that the code reproduces the published table and contains known exact values; T5 (iii) that for 10 k the range
  contains the exact value; T5 (iv) that every best value lies in its range. Half-widths grow from 0.0105% at one
  digit to 0.353% at 75 digits.

### 2.5 The twin form K·2^m ± 1

If n has a known factorisation, then F = n² is a fully factored part of both Q − 1 = kn² and P + 1 = kn², which
makes proofs possible (Pocklington / Brillhart–Lehmer–Selfridge for Q, the N + 1 test for P [9, 10]). The cheapest
case is **n = 2^e**: then

```math
kn^2 \pm 1 = K \cdot 2^{2e} \pm 1 = K\cdot 2^m \pm 1 \qquad (K = k\ \text{odd},\ m = 2e),
```

and more generally n = c·2^e gives k·c²·4^e ± 1, which the generator normalises to K·2^m ± 1 with K odd by moving
the factors of 2 into the exponent (test T9: 78·9·4^10 gives K = 351, m = 21). For K < 2^m both sides then have
one-exponentiation proofs (Section 2.6), and the reduction mod N can use K·2^m ≡ ±1 (Section 4.4). This is the
form of every large known twin prime [6, 7].

The generator has two modes:

- **Record mode**: m fixed, K odd of a fixed bit length (40 bits by default) varying over a window whose start the
  seed picks. Here k = K, so the Stage 1 table plays no role.
- **Family mode**: k fixed (for example a Stage 1 table k, `--k table:D`), e fixed, c varying, so
  N = k·c²·4^e ± 1.

### 2.6 Proofs: Proth for the +1 side and LLR with Rödseth's start for the −1 side

Let N₊ = K·2^m + 1 and N₋ = K·2^m − 1 with K odd, 1 ≤ K < 2^m.

- **Proth's theorem (+1 side).** Take a = the smallest integer ≥ 3 with Jacobi symbol (a/N₊) = −1. Then N₊ is prime if
  and only if a^((N₊−1)/2) ≡ −1 (mod N₊).
- **Lucas–Lehmer–Riesel test (−1 side), m ≥ 2.** Take x = the smallest integer ≥ 3 with ((x − 2)/N₋) = 1 and
  ((x + 2)/N₋) = −1 (Rödseth's rule, which works for every K, including 3 | K). Set u₀ = V_K(x, 1) mod N₋, the Lucas
  sequence V₀ = 2, V₁ = x, V_{j+1} = x·V_j − V_{j−1}, and iterate u ← u² − 2 (mod N₋) m − 2 times. N₋ is prime if and
  only if the result is 0.

The start-value rule was checked against Küçüksakallı [11, Theorem 4] (after Rödseth 1994; the original papers were
not reachable), not only against the Wikipedia page [12] (`LOG.md`, 6 Dec 2026). Both tests were compared with GMP's
BPSW probable-prime test on every odd K < 2^12 at m = 12, 14, 16 and on every valid K at m = 1–11, and the LLR test
also on every K ≡ 0 (mod 3) below 2^16 at m = 16, 18, 20, with zero disagreements (T11). Each test costs about m modular squarings.

The hunt tests the −1 side first and the +1 side only when the −1 side is prime.

### 2.7 Sieving, and why a deep sieve evens out C2

Before testing, a sieve removes every candidate K whose pair has a prime factor p < B. With m fixed, p divides
K·2^m ∓ 1 exactly when K ≡ ±2^(−m) (mod p), so each sieving prime needs one modular power and strikes two residue
classes. Using Mertens' theorem, a number N that survives a sieve to B is prime with probability about
e^γ·ln B / ln N (γ is Euler's constant), whatever its form, once B is past the primes where the form is special. Two
roughly independent sides give the expected number of −1 tests per twin

```math
E(B) \approx \left(\frac{\ln N}{e^{\gamma} \ln B}\right)^2 .
```

This is the model every calibration below is judged against (`research/stage2_novel_ideas.md` §0). A high C2(k)
gives more survivors in a given range of candidates, because k already rules out many small primes, but it does
not change E(B) once B is past those primes. So the Stage 1 advantage is twins per range of candidates, not twins
per test. Test T14 measures this directly (Section 5.3).

---

## 3. Stage 1: the best k for 1–75 digits

### 3.1 Methods

A candidate k is scored by Σ log((1 − w(p)/p)/(1 − 1/p)²) over the primes below a first-pass cutoff (3,000 in run 1)
on the GPU; the best are then refined (on the card) to the primes below 10^8. Three search methods were used
(`software/kt_gpu.py`, `software/kt_digits.py`, design spec §5):

- **Every k.** Every squarefree k of d digits is scored (square factors p² with p ≤ 251 are guarded on the card,
  and the winners are checked by full factorisation). The measured rate of 5.1·10^8 k/s (T2) made all of 12 digits about 30 minutes,
  so the exhaustive limit was set to 11 digits (T3: 10 digits took 46 s, 11 digits 199 s).
- **Sweep.** Every k below a bound that lies in a best class at each listed prime, with nothing forced beyond 2.
- **Forced progressions.** k = k₀ + L·t with forced classes (0 at 2 and at a chosen number j of primes ≡ 3 mod 4,
  non-residues at primes ≡ 1 mod 4 in L), paired by the Chinese remainder theorem, sieved bit-sliced on the card at
  4.8–5.4·10^11 pairings per second (T2). Each size tries several values of j within its time budget; j is 0 or 1 at
  12–16 digits and grows to 17 at 75 digits.

Every size above 11 digits had a budget of 2 minutes (only even k searched from 12 digits); the work of a size is
fixed in pairings, not wall time, so a stopped and resumed run gives the same record (T3). Run 1
(`kt_digits.py run 1 75 2 --seed 0 --tag run1`) took 3.41 hours.

### 3.2 Results

![Best C2 by size of k](../report/figures/kt_best_c2.png)

*Figure 1. The best twin constant C2 found at each number of digits of k (run 1). Filled points: every k of that size
was scored (complete search, 1–11 digits). Open points: the best found by search in the time given (12–75 digits);
these are lower bounds on the true best of that size. Dotted line: C2 = 1, two random odd numbers.*

C2 of the winner rises from 1.675 (1 digit) to 14.6 (10 digits), 20.0 (24 digits), 24.4 (50 digits) and 27.07 (75
digits); the largest value, 27.076, is at 73 digits. Every winner from 2 digits on is even and divisible by 3 (as
predicted in T6), and the winners carry most small primes ≡ 3 (mod 4): at 75 digits 3, 7, 11, 19, 23, 31, 43, 47,
59, 67, 71, 79, 83, 103, 107, 127, 131, 139, 151 and 163, plus 2, 5 and a few others.

A condensed table follows; the full 75-row table is in [Appendix A](#appendix-a-full-stage-1-table) and in
`results/kt_record.md` (with factorisations, seconds, candidates and seed).

*Table 1. Best k at selected sizes (all 75 in Appendix A). Exact values are conditional on GRH, intervals on RH.*

| digits | best k | factorisation of k | C2 | method | verification |
|---|---|---|---|---|---|
| 1 | 3 | 3 | 1.67462 | every k | exact 1.6746423 (GRH); interval 1.67446 to 1.67481 (RH); z = +0.29 |
| 2 | 78 | 2 * 3 * 13 | 3.72465 | every k | exact 3.7246169 (GRH); interval 3.72391 to 3.72528 (RH); z = −0.66 |
| 3 | 462 | 2 * 3 * 7 * 11 | 8.44192 | every k | exact 8.4420711 (GRH); interval 8.44018 to 8.44390 (RH); z = +1.17 |
| 5 | 85470 | 2 * 3 * 5 * 7 * 11 * 37 | 9.27342 | every k | exact 9.2732061 (GRH); interval 9.27023 to 9.27626 (RH); z = +0.43 |
| 8 | 83645562 | 2 * 3 * 7 * 11 * 13 * 19 * 733 | 12.51848 | every k | exact 12.5188211 (GRH); interval 12.51305 to 12.52467 (RH); z = −0.01 |
| 10 | 2799260310 | 2 * 3 * 5 * 7 * 11 * 19 * 23 * 47 * 59 | 14.59515 | every k | exact 14.5951862 (GRH); interval 14.58752 to 14.60313 (RH); z = −0.47 |
| 11 | 81959474982 | 2 * 3 * 7 * 11 * 19 * 23 * 67 * 73 * 83 | 14.90975 | every k | exact 14.9095155 (GRH); interval 14.90075 to 14.91872 (RH); z = −0.30 |
| 12 | 881609116542 | 2 * 3 * 7 * 11 * 19 * 23 * 43 * 173 * 587 | 15.69049 | forced | exact 15.6899262 (GRH); interval 15.67990 to 15.70031 (RH); z = −0.16 |
| 15 | 993771295333278 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 47 * 67 * 50423 | 17.43587 | sweep | exact 17.4357971 (GRH); interval 17.42211 to 17.44973 (RH); z = +0.02 |
| 17 | 87159921172521582 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 37 * 43 * 71 * 113 * 1091 | 18.16301 | sweep | exact 18.1632772 (GRH); interval 18.14742 to 18.17946 (RH); z = +0.68 |
| 20 | 28223278691360029662 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 47 * 61 * 79 * 109 * 182659 | 19.58556 | forced | exact 19.5866039 (GRH); interval 19.56707 to 19.60619 (RH); z = −0.57 |
| 25 | 8476755714307942896514218 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 43 * 59 * 533855958217601 | 20.37706 | forced | exact 20.3775720 (GRH); interval 20.35209 to 20.40314 (RH); z = −0.27 |
| 30 | 218930778393415376053592820378 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 43 * 47 * 59 * 71 * … | 21.62012 | forced | exact 21.6201122 (GRH); interval 21.58837 to 21.65138 (RH); z = +0.25 |
| 36 | 600463590799453873661412017492489310 | 2 * 3 * 5 * 7 * 11 * 19 * 23 * 31 * 43 * 47 * 59 * 67 * … | 22.56180 | forced | exact 22.5622583 (GRH); interval 22.52237 to 22.60160 (RH); z = −0.79 |
| 40 | 3872152829096406982518155602843667429922 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 43 * 47 * 59 * 67 * 71 * … | 22.91473 | forced | interval 22.87101 to 22.95957 (RH); z = −1.85 |
| 50 | 87614873044177960290560041381316470690738632093138 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 37 * 43 * 47 * 59 * 67 * … | 24.43488 | forced | interval 24.37564 to 24.49353 (RH); z = +0.02 |
| 60 | 266308449021920097980437719470503234597842006018725122050510 | 2 * 3 * 5 * 7 * 11 * 19 * 23 * 29 * 31 * 43 * 47 * 59 * … | 25.69106 | forced | interval 25.61919 to 25.76575 (RH); z = −0.32 |
| 70 | 1341394253645064673826592932753831919725443063861753730838117436578798 | 2 * 3 * 7 * 11 * 19 * 23 * 31 * 43 * 47 * 59 * 67 * 71 * … | 26.64236 | forced | interval 26.55401 to 26.72996 (RH); z = +0.09 |
| 73 | 6732898220129341530526516201813907757613972583792317880675740386521713662 | 2 * 3 * 7 * 11 * 13 * 19 * 23 * 31 * 37 * 43 * 47 * 59 * … | 27.07605 | forced | interval 26.98202 to 27.17013 (RH); z = +2.28 |
| 75 | 123855671276278066554544823899057063002241892472342621829675578605252415870 | 2 * 3 * 5 * 7 * 11 * 19 * 23 * 31 * 43 * 47 * 59 * 67 * … | 27.06819 | forced | interval 26.97320 to 27.16443 (RH); z = +0.18 |

![Single constants](../report/figures/kt_singles.png)

*Figure 2. The two single constants C(P) (P = kn² − 1) and C(Q) (Q = kn² + 1) of the best k at each size, and their
geometric mean. The search maximises their product with R; individually they scatter around the mean.*

### 3.3 Checks (T1–T7)

| test | what it checks | result |
|---|---|---|
| T1 | closed form for w(p) against direct counts (all k mod p, p < 200); C2 = C(P)·C(Q)·R to 10⁻¹²; Shanks' constant for k = 1 | PASS (13 checks) |
| T2 | GPU engine against plain Python on four layouts, square guard counts, C2 to 6.0·10⁻¹⁵ relative | PASS |
| T3 | size driver; stop and resume give identical records; exhaustive limit from timing | PASS, EVERY_K_MAX = 11 |
| T4 | independent CPU search (`check_small.py`, kt_math only) of every squarefree k of 1–7 digits | PASS: `ALL 7 AGREE` |
| T5 | exact values (GRH) against the product; RH intervals contain the exact values and every best value | PASS (i)–(iv): 0 outside for all 75 sizes |
| T6 | run 1: every winner has exactly d digits and is squarefree; C2 to 10^6, 10^7, 10^8 agree within 0.2% | PASS: all 75 fully factored, "proven"; agreement within 0.083% |
| T7 | square multipliers never give more twins (Section 2.3) | PASS in all 5 pairs |

Further checks of run 1:

- **Squarefree proofs.** All 75 best k are fully factored with every prime factor proven (`kt_verify.py factor`:
  75 "proven", 0 "NOT squarefree").
- **Exact values keep the order.** For the 180 finalists of 1–36 digits (5 per size), the exact values keep every
  winner and the whole top-5 order (largest product/exact difference 0.0073%).
- **Direct counts.** For each winner the twin values with n < 10^5 were counted and compared with the Bateman–Horn
  prediction (Figure 3): mean z = −0.04, standard deviation 0.89, 2 of 75 beyond |z| = 2 (about 3.4 expected by
  chance).

![Counted twin values against the prediction](../report/figures/kt_count.png)

*Figure 3. Top: twin values counted (n < 10^5, both kn² − 1 and kn² + 1 prime) against the prediction from C2 for
the best k of each size. Bottom: z = (counted − predicted)/√predicted; dotted lines at ±3.*

One prediction of T6 was missed: run 1 took 3.41 h against the predicted 2.5–3 h. Sizes 45, 50, 70 and 73 took 491,
940, 962 and 508 s instead of about 2–3 minutes. The overrun sits in one sieve step with the largest filter tables
(1,278–1,393 MB), so a memory cliff on the card is the likely cause; it has not been confirmed by a timing test.

---

## 4. Stage 2: the generator

### 4.1 Overview

The generator `kt` is a Rust workspace (`generator/`, crates `kt-core` and `kt-cli`) using GMP through the `rug`
crate. Commands: `kt time` (median of 3 LLR and 3 Proth tests at a size, one thread), `kt test` (prove or disprove
one pair), `kt sieve` and `kt hunt` (`record` or `family`). A hunt:

1. sizes the form (m, or k and e) for the requested digit count (T9: sizes hit 1,000, 5,000 and 10,000 digits
   exactly);
2. sieves the candidate range in stages to a depth B (Section 4.2);
3. tests the survivors in an order fixed by the seed (Fisher–Yates with SplitMix64), the −1 side first, the +1 side
   only when the −1 side is prime;
4. writes a certificate for each twin, re-reads it and verifies it with GMP before recording the twin as "proven";
5. keeps a results JSON (`results/stage2/<tag>.json`) and a sieve file; the same `--tag` resumes, and a resume with
   different settings is refused.

The default range holds about 20 expected twins (capped at 10^9 odd K or c).

### 4.2 Sieve and automatic depth

`RecordSieve` strikes K ≡ ±2^(−m) mod p; `FamilySieve` strikes c ≡ ±√s and ±√(−s) mod p with s = (k·4^e)^(−1), and
nothing at p | k. Both are segmented, threaded and checkpointed. Test T10 checks that the survivors equal trial
division exactly (19 cases, including offset ranges), that 1, 4 and 12 threads give the same survivors and that
staged sieving equals one pass. Measured speeds per thread: record mode 9.2·10^6 primes/s near 10^9 (predicted
order 10^7: held), family mode 2.4·10^6 (missed by a factor of about 4: two to four Montgomery powers per prime).
On the whole PC the record sieve runs at about 6.8·10^7 primes/s (T13).

Under `--depth auto` the sieve runs in stages from 2^16, doubling, and stops after the first stage whose cost (wall
seconds × threads / pairs removed) exceeds t·f, where t is the measured time of one test and
f = min(1, N_needed / survivors) discounts candidates the hunt will never test (N_needed = twins wanted × E(B)).
The depth is capped at 2^40 (T12 and its fix round: for one twin at 2,000 digits the depth fell from 2^38 to 2^34 and
the sieve time from 163–177 s to 15 s).

### 4.3 Proof tests, certificates and the independent checker

Each twin gets a plain-text certificate (format `kt-cert-1`) with K, m, the LLR start x, the Proth base a, the digit
count, the time found and the program version, for example
`results/stage2/certs/c2_rec_3000_724550707533_9924.cert`:

```
format = kt-cert-1
K = 724550707533
m = 9924
minus = K*2^m-1 prime by LLR (Rodseth), x = 3
plus = K*2^m+1 prime by Proth, a = 7
digits = 3000
found = 2026-12-07T04:09:59Z
seconds = 0.1916167
program = kt 0.1.0
```

`software/recheck_cert.py` re-checks a certificate using only gmpy2 and its own code (nothing from `generator/` or
the other scripts): K odd, 1 ≤ K < 2^m, m ≥ 2 and the digit count; Jacobi (a/Q) = −1 and a^((Q−1)/2) ≡ −1; the two
Jacobi conditions on x; and the LLR chain, with V_K computed by powers of the 2×2 matrix [[x, −1], [1, 0]], a method
written separately from the Lucas ladder in the Rust program. Its tests (T11) accept good certificates and refuse a
changed K, a wrong a, a wrong x, K ≥ 2^m, and a certificate whose Jacobi conditions hold but one side is composite;
hand-made faults in the checker (dropped Jacobi check, wrong step count, wrong matrix entry, dropped final check)
each made a test fail.

### 4.4 Special-form reduction (T12b)

With N = K·2^m ∓ 1 we have K·2^m ≡ ±1 (mod N). Writing x = hi·2^m + lo and hi = q·K + s gives
x ≡ lo + s·2^m ± q, repeated while x > K·2^m and followed by one conditional subtraction. Test T12b checked 18,972
values (31 forms, both signs) against x mod N with zero differences, and every BPSW comparison on both reductions.
It made one LLR test 2.7 times faster at 3,000 digits and 3.5 times faster at 10,000 digits (LLR 4.05 → 1.15 s;
predicted 1.0–1.3 s: held). Squaring is then about 1.07 s of the 1.15 s, so the reduction is under 10% of a test.

![Special-form reduction against generic GMP](../report/figures/s2_test_time.png)

*Figure 4. Seconds per test on one thread (T13 timings, `logs/cal_time.log`): LLR with GMP's generic reduction, LLR
and Proth with the special-form reduction; labels give the LLR speed-up.*

### 4.5 Our own FFT squaring, with round-off checks and GMP fallback (T15, T16)

Squaring dominates a test, so we wrote our own (`generator/kt-core/src/fftsq/mod.rs`): a zero-padded, real-input
double-precision FFT (rustfft as the transform), balanced digits, a digit size per transform length chosen from
measured round-off error (largest error below 0.1 on random full-size inputs under two independent seeds; 34 lengths
from 64 to 131,072), then rounding and a carry back to an exact integer.

A floating-point error could turn a prime into "composite" and silently lose a twin, so **every square is checked**
and redone exactly with GMP (a *fallback*, counted) if any check fails:

- **round-off**: the largest distance of an output from an integer must be at most 0.25;
- **size guard**: no output may reach 2^49 (T15 found structured inputs, with all digits near one extreme, whose
  outputs approach 2^52 where a wrong rounding can no longer be seen; 37 of 126 edge inputs were flagged by this
  guard, never used);
- **carry check**: the final carry must be what an exact square gives;
- **unused outputs**: outputs above the ones that can be non-zero must round to 0 (added after the final review; a
  ±1 injected there was flagged at every vector level).

T15's pass mark was amended after the first run, because some edge inputs cannot be squared exactly at the table
digit sizes: the amended mark is that every unflagged square equals GMP's, every flagged edge input is flagged by the
size guard, and every edge input squares exactly with 4-bit-smaller digits. This is reported as an amendment, not
as the original pass. Each check was shown to fire on its own (natural round-off at an oversized digit, an injected
±0.6 error, an oversized digit at length 65,536). Largest error at the chosen digit sizes: 0.023–0.094 (predicted
0.01–0.08).

T16 put this into the tests: on 878 forms (every BPSW-checked twin list in `results/stage2/checks/` and 800 seeded K
at m = 954–9,924) the FFT path gave the same verdicts, x and a as the special reduction over 8,888,996 FFT squarings,
**with zero fallbacks**, largest accepted error 0.125. But the speed prediction was missed: one LLR test at 10,000
digits was 1.41 times faster than the special path (predicted 2–2.5), and slower below about 2,500 digits.

### 4.6 Fast step pipeline with SIMD passes (T17)

`step_breakdown` showed that at 10,000 digits the two transforms took only 7.6 of the 24.8 µs per LLR step; the rest
was scalar work around them. T17 changed the step:

- the residue stays as raw 64-bit limbs between steps (no `rug::Integer` per step), reduced on the limbs;
- one squarer (plan, twiddles, buffers) is built per thread and transform length and reused across tests;
- the digit split, the spectrum pass and the rounding have AVX-512 and AVX2 versions chosen at run time,
  **bit-identical** to the scalar code (`simd_passes_match_scalar`: 816 input sets at all 34 lengths, including exact
  ties at ±0.5 and values at ±2^49); unsafe code is confined to `fftsq/simd.rs`;
- the carry packs two digits at a time.

The 10,000-digit step fell from 24.8 to 15.1 µs (predicted 12–15: just missed) and the LLR special/fft ratio rose to
2.29 (predicted 2.3–2.9: just below). The crossover where fft beats GMP moved to about 850 digits (predicted
1,000–1,500: beaten). The same 878 forms again gave identical verdicts with zero fallbacks.

### 4.7 Division-free Montgomery reduction with R = 2^m (T19)

The limb reduction of T17 still divided the long high part by K, a long dependency chain (2.26 µs per step at 10,000
digits). T19 keeps the residue in Montgomery form z = x·2^m mod N and reduces each square T = H·2^m + L with
REDC(T) = T·2^(−m) mod N, which for this form needs no division by K:

```math
N \equiv -1 \pmod{2^m}:\ \ \mathrm{REDC}(H\cdot 2^m + L) = H + K\cdot L, \qquad
N \equiv +1 \pmod{2^m}:\ \ \mathrm{REDC}(H\cdot 2^m + L) = H - K\cdot L + N .
```

N = K·2^m − 1 (the −1 side) satisfies the first congruence and N = K·2^m + 1 (the +1 side) the second. One
multiply-by-K pass, then one quotient from the top limbs brings the value into [0, N). An LLR step is
z ← REDC(z²) − c with c = 2·2^m mod N; a Proth step z ← REDC(z²). The start values are put into Montgomery form with
GMP once; at the end LLR checks z = 0 and Proth z ≡ −2^m. K ≥ 2^64 keeps the earlier path.

Tests: `mont_redc_matches_gmp` (73 (K, m) cases with K = 1, 3, 5 and 40-, 63- and 64-bit K, m on both sides of
multiples of 64; 10,950 random T < N² per sign plus edge values) and `mont_chain_matches_special_each_step` (equal to
the special reduction after every one of the 3,278 LLR and 3,279 Proth steps of a 1,000-digit twin). The first
implementation was caught by the first test: for K = 1, m = 2 on the −1 side (N = 3) a shortcut assumed V < 2^m
implies V < N, which is false for N = 2^m − 1.

Measured: reduction 2.26 → 0.63 µs per step at 10,000 digits (predicted at most 0.6: just missed); step 15.27 →
13.76 µs (predicted 12.5–13.5: just missed); LLR special/fft 2.63 at 10,000 digits (predicted 2.6–2.8: met). The fft
path is now faster than the special path from about 700 digits.

### 4.8 `--reduce auto`

`kt time`, `kt test`, `kt sieve` and `kt hunt` take `--reduce special|generic|fft|auto`. `auto` (the default) times
special and fft at the size on one thread and uses the faster; a hunt resolves it once for a new tag and stores the
choice (`reduce_resolved`), and a resume must use the same method. Because the timing runs on one thread and the FFT
chain gains less from extra threads (T18: 4.77 against 5.18 effective threads), near the ~700-digit crossover a
many-thread hunt may run faster with `--reduce special` than with what `auto` picked (README).

### 4.9 Spot checks, +1 re-checks, and why no twin can be falsely claimed or silently lost

The generator rests on one design rule (design spec §6.1): **sieves only remove candidates; only a proof test
declares a number prime, and only a verified certificate declares a twin.**

*No false twin can be claimed.* A twin is recorded as "proven" only after its certificate has been written, read back
and verified with GMP's generic arithmetic (`verify_certificate` keeps the generic path, not the special or FFT paths),
and every certificate is then re-checked by `recheck_cert.py`, which shares no code with the generator. `kt test`
without `--cert` also re-checks an fft twin with GMP before printing "twin primes". A non-twin with a made-up base,
and a twin whose certificate cannot be written, are refused and leave no file (T12, `proven_only_with_certificate`).

*No twin is lost silently.* A twin could in principle be lost in three places, and each is guarded:

1. **The sieve.** Every sieve is tested to be exact against trial division (T10). On the 300-digit calibration block
   (m = 954, sieved to 2^26) kt's sieve keeps all 36 twins found by an independent BPSW scan
   (`record_sieve_keeps_bpsw_twins_m954`); the test fails when one sieve root is set wrong on purpose. In T14 every
   k found exactly the same twins at all three sieve depths (264 twins, 18 runs).
2. **A wrong "composite" from the FFT chain.** Every square passes the four checks of Section 4.5 or is redone with
   GMP. In addition, about 1 in N of the −1 composites (`--spot-check N`, default 100) is re-tested with the special
   GMP path, and **every** +1 composite that follows a prime −1 side is re-tested (these are rare and each could be a
   lost twin). Any disagreement stops the hunt with an error naming K and m and leaves that position untested, so a
   resume tests it again (T16, `spot_check_disagreement_stops`, `plus_side_checked_with_special`). The −1 side is
   checked by sampling, not completely; the sampling measures the error rate, and it has been zero in every run
   (652 spot checks in the T18 hunts, 0 disagreements; 0 fallbacks and 0 disagreements in all T20 and T21 records).
3. **An error inside a test.** It is recorded as a session with stop reason "error: …" and the hunt stops
   (`test_error_records_session`).

Fault injection confirms the guards work: a flipped −1 verdict and a flipped Proth verdict each stopped the hunt
naming K and m, and a wrong rounding injected every 400 steps was caught and redone with GMP, with the fallback count
equal to the number of faults (`injected_faults_fall_back_in_chain`).

---

## 5. Testing the methods

### 5.1 Pre-registration

Every test (T1–T22) was written into `TESTS.md` with what it checks, a pass mark and a numerical prediction
**before** it ran, and the result was added afterwards. Where a pass mark was changed after a run (T15), the change
and the reason are recorded. Section 5.9 lists which predictions were met and which were missed.

### 5.2 Calibration of the whole program (T13)

`kt hunt record --digits D --twins T --minutes 30 --seed 1` (12 threads, K of 40 bits, special reduction) at
D = 300, 1,000, 2,000 and 3,000 digits, plus a generic-reduction run at 1,000 digits (`results/stage2/calibration.md`).

| run | digits | depth | −1 tests | −1 primes (expected) | twins (expected from −1 primes) | E(B) | percentile of test count | wall time |
|---|---|---|---|---|---|---|---|---|
| cal_rec_300 | 300 | 2^26 | 1,423 | 75 (66) | 10 (3.5) | 460 | 0.1% | 0.57 s |
| cal_rec_1000 | 1,000 | 2^31 | 25,489 | 401 (424) | 3 (6.7) | 3,614 | 97.2% | 27.6 s |
| cal_rec_2000 | 2,000 | 2^33 | 12,072 | 124 (107) | 1 (1.1) | 12,767 | 61.2% | 76.3 s |
| cal_rec_3000 | 3,000 | 2^35 | 94,148 | 594 (589) | 1 (3.7) | 25,544 | 97.5% | 23.9 min |
| cal_rec_1000_generic | 1,000 | 2^32 | 9,147 | 157 (157) | 3 (2.7) | 3,391 | 50.6% | 31.0 s |

**T13 failed its pre-registered pass mark**, which required the −1 test count at each size to fall inside the 5–95%
range of the model; it did so at only one of the four special-reduction sizes. We read this as chance plus a pass
mark that was too tight, not as a fault, for these reasons:

- the −1 prime counts match the model at every size (1,351 found against 1,343 expected over the five runs), and
  given those −1 primes 17.7 twins were expected and 18 found; the scatter comes almost entirely from the 300-digit
  run (10 twins where 3.5 were expected, Poisson p ≈ 0.003);
- independent gmpy2 BPSW checks of `kt test` found 0 disagreements on all 1,219, 785 and 421 −1 primes of large
  blocks at m = 954, 3,280 and 6,602, and on 33 numbers at m = 9,924 (`results/stage2/checks/`);
- even with perfect software all four sizes land inside the 5–95% range only about 0.9^4 ≈ 66% of the time.

Later calibrations judge pooled counts instead. All 810 certificates of T13 and T14 re-check OK.

![Tests per twin, measured against predicted](../report/figures/s2_tests_per_twin.png)

*Figure 5. −1 tests per twin in T13 against the prediction E(B) at the depth used; shaded bars give the 5–95% range
of the test count for the number of twins found.*

**Threads.** At 3,000 digits the special path ran 14.0 −1 tests/s on 1 thread, 66.3 on 6 and 72.5 on 12: the 6 cores
are the limit and hyper-threading adds 9% (predicted 0–30%: held). Because 12 threads gave 5.2 times the
one-thread rate, not the 6–12 times assumed, the predicted times per twin at 2,000 and 3,000 digits (40–60 s,
3–5 min) were missed (76 s, 6.3 min from the model with measured parts).

![Throughput against threads](../report/figures/s2_threads.png)

*Figure 6. −1 tests per second at 3,000 digits against threads (special reduction, T13). Dashed: one test per real
core.*

### 5.3 The table k against ordinary k (T14)

Family mode at 300 digits, c in [1, 1,000,001), every survivor tested, for the 20-digit table k 28223278691360029662
and five random squarefree 20-digit k (seed 14), at three sieve depths: B = 10, 10^4 and automatic.

| k | constant (odd primes) | twins found | predicted | z | tests per twin at B = 10^4 | at auto depth | time per twin at auto depth |
|---|---|---|---|---|---|---|---|
| table k | 19.59 | 171 | 153.3 | +1.43 | 1,690 | 412 | 0.05 s |
| random k1 | 0.22 | 3 | 1.7 | +0.97 | 1,092 | 543 | 0.07 s |
| random k2 | 0.22 | 4 | 1.7 | +1.71 | 833 | 418 | 0.05 s |
| random k3 | 5.27 | 37 | 41.3 | −0.66 | 2,108 | 553 | 0.07 s |
| random k4 | 4.43 | 34 | 34.6 | −0.11 | 1,932 | 508 | 0.07 s |
| random k5 | 1.30 | 15 | 10.1 | +1.52 | 1,287 | 396 | 0.05 s |

(In family mode P and Q are always odd, so the factor at 2 is the same for every k and the table uses the odd-prime
product.) T14 passed: every certificate re-checks, every count is within |z| < 3 of its prediction, and each k found
exactly the same twins at all three depths. **For the same range of c, the table k gave 4.6 to 57 times the twins of
the random k. Tests per twin at the same depth are equal within error, and at the automatic depth every k costs
about the same per twin (0.05–0.07 s).** A deep sieve removes a poor k's hopeless candidates cheaply, so the table
k's advantage is twins per range, not time per twin, exactly as Section 2.7 predicts. This is why record mode
(Section 2.5) does not use the Stage 1 table.

![Table k against random k](../report/figures/s2_table_k.png)

*Figure 7. Left: twins found and predicted for the same range of c. Right: −1 tests per twin at each sieve depth
(log scale): very different with almost no sieve, nearly equal at the automatic depth.*

### 5.4 Re-calibration with the fast arithmetic (T18)

`kt hunt record --digits D --twins T --minutes 30 --seed 2 --reduce auto` (12 threads) at 1,000, 2,000 and 3,000
digits, plus throughput runs (`results/stage2/calibration_2c.md`).

| digits | method | depth | −1 tests | percentile | −1 primes (expected) | twins (expected) | time | per twin | fallbacks | largest error | spot checks (disagreements) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1,000 | fft | 2^31 | 25,247 | 97.0% | 403 (419.9) | 3 (6.70) | 29.7 s | 9.9 s | 0 | 0.0645 | 249 (0) |
| 2,000 | fft | 2^33 | 15,664 | 34.7% | 144 (138.6) | 2 (1.27) | 70.7 s | 35.4 s | 0 | 0.1250 | 155 (0) |
| 3,000 | fft | 2^35 | 24,703 | 25.2% | 167 (154.6) | 2 (1.04) | 253.7 s | 126.9 s | 0 | 0.1250 | 248 (0) |

**PASS on every pass mark**: all 7 certificates re-check, every pair is proven, every hunt resolved `auto` to fft,
0 fallbacks and 0 spot-check disagreements; pooled −1 primes 714 against 713.1 expected (z = +0.03) and twins 7
against 9.02 expected from the −1 primes (z = −0.67). Throughput at 3,000 digits rose from 72.5 to 128.6 −1 tests/s
with 12 threads (117.1 with 6). The throughput prediction (140–175 tests/s) was **missed**: the FFT chain scales to
4.77 effective threads (12-thread rate × one-thread test time) against 5.18 for GMP, and a test inside the hunt took
36.7–37.1 ms against 31.5 ms in `kt time`. T20 and T21 investigated why.

![Speed-up per test and predicted time per twin](../report/figures/s2c_speedup.png)

*Figure 8. Left: measured speed-up of one LLR test over GMP with the special-form reduction, one thread, after each
plan 2C task. Right: predicted wall time per twin on the whole PC (20 twins, depth capped at 2^40), labelled as
predictions.*

### 5.5 Vector level on the whole PC (T20, T21)

On this CPU (Rocket Lake) heavy 512-bit floating-point work can lower the clock of every busy core, which one-thread
timings do not show; and the chip has one 512-bit FMA unit, so AVX-512's peak double-precision FMA rate equals
AVX2's [13] (`research/stage2_novel_ideas.md` §3b). An environment variable `KT_SIMD` (`auto`, `avx512`, `avx2`,
`scalar`) was added to pick the level of the passes around the transform for a whole run; rustfft's transform itself
uses AVX/FMA at every level.

**T20** ran 12-thread hunts at 3,000 digits (3,000 tests) and 10,000 digits (240 tests) at each level, two rounds in
opposite orders, sampling the processor performance counter once a second as a sign of the all-core clock.

| digits | level | 12-thread −1 tests/s (round 1, 2) | one-thread LLR, `kt time` (round 1, 2) | perf counter mean (round 1, 2) |
|---|---|---|---|---|
| 3,000 | AVX-512 | 130.9, 128.8 | 31.6, 31.4 ms | 131.6, 129.6 |
| 3,000 | AVX2 | 127.4, 126.7 | 35.2, 36.9 ms | 136.4, 137.6 |
| 3,000 | scalar | 93.9, 97.0 | 48.5, 48.3 ms | 137.2, 136.1 |
| 10,000 | AVX-512 | 9.39, 9.32 | 0.463, 0.453 s | 151.6, 151.8 |
| 10,000 | AVX2 | 9.70, 9.67 | 0.498, 0.516 s | 156.0, 156.0 |
| 10,000 | scalar | 7.32, 7.35 | 0.686, 0.658 s | 153.8, 153.8 |

The clock effect is real: the counter is 4.2–8.0 points lower with AVX-512, and on 12 threads AVX2 was 2.7% and 1.6%
slower at 3,000 digits but 3.3% and 3.8% faster at 10,000 digits, while on one thread AVX-512 is 8–17% faster. The
fixed rule (AVX2 becomes the default only if at least 3% faster in both rounds at both sizes) kept AVX-512.

**T21** then asked, with larger samples, whether large multi-thread hunts should use AVX2 (rule fixed in advance: AVX2
must be at least 2% faster in both rounds). Round 1 (12 threads, −1 tests/s): 5,000 digits AVX-512 39.42 against AVX2
39.99 (+1.4%); 10,000 digits 8.63 against 8.72 (+1.0%); 20,000 digits 1.86 against 1.88 (+1.1%). AVX2 was below the
2% mark at every size in round 1, so the rule could not be met; round 2 was stopped after AVX2's 5,000- and
10,000-digit runs (38.77 and 8.67 tests/s) to free the PC for the final hunt. **AVX-512 stays the default at every
size.** With 1,200 tests instead of 240 the 10,000-digit gap fell from T20's 3.5% to 1%, so most of T20's gap was
noise from short runs.

![Vector level on the whole PC](../report/figures/paper_simd_levels.png)

*Figure 9. Left: T20 12-thread rate of AVX2 and plain code relative to AVX-512 in the same round (bars: mean; dots:
each round), with the one-thread `kt time` ratio (diamonds). Middle: mean processor performance counter during each
T20 hunt. Right: AVX2's 12-thread gain over AVX-512 in T20 (short runs) and T21 (larger samples); the T21 round 2
points compare AVX2's round 2 with AVX-512's round 1, since AVX-512's round 2 was not run. Dashed: T21's 2% rule.
Data: `results/stage2/c2_simd_*.json`, `c2_lvl_*.json`, `logs/c2_t20.log`.*

### 5.6 The speed ladder

| stage | change | one LLR test at 10,000 digits, one thread (measured) | factor over GMP special |
|---|---|---|---|
| GMP, generic reduction | starting point (T11) | 4.07 s | 0.29× |
| GMP, special-form reduction | Section 4.4 (T12b) | 1.18 s | 1 |
| own FFT squaring, rustfft | Section 4.5 (T16) | 0.83 s | 1.41× |
| fast step pipeline, SIMD passes | Section 4.6 (T17) | 0.51 s | 2.29× |
| Montgomery reduction, R = 2^m | Section 4.7 (T19, T18) | 0.443 s | 2.66× |

(The first two rows are T13's `logs/cal_time.log`; the others `logs/s2c_time_rustfft.log`, `s2c_time_step.log` and
`c2_t18.log`. Separate sessions differ by a few percent: T12b's own run gave 4.05 and 1.15 s, T19's 0.442 s.)

![Speed ladder at 10,000 digits](../report/figures/paper_speed_ladder.png)

*Figure 10. Left: measured time of one LLR test at 10,000 digits after each stage. Right: the predicted time per
twin on the whole PC at 10,000 digits from the T13 model, using each stage's measured test time (sieve capped at
2^40, 20 twins). The effective thread counts were measured only for the GMP special path (5.18) and the final FFT
chain (4.77); the generic and the two middle FFT stages reuse those values, so their bars are model outputs only.*

The design target for plan 2C was a 10,000-digit test at least 2 times faster than the special GMP path with
rustfft and 3 times with an own AVX-512 transform. The own transform was not written (Section 5.7); the measured
2.66× met the first target and missed the second (design spec §6.3).

### 5.7 Negative results

These were measured and dropped; they are reported because they shape what comes next.

- **`-C target-cpu=native`** (letting the compiler use AVX-512): no gain; the rustfft square took 25.5–25.8 µs at
  10,000 digits against 23.5–23.6 µs for the normal build (`research/stage2_novel_ideas.md`).
- **AVX-512 butterflies.** A throwaway micro-benchmark of one radix-2 pass: AVX-512 1.52× faster than AVX2 at length
  2,048 (48 KB), 1.23× at 4,096, 1.16× at 18,432 and 1.01× at 65,536 (1.5 MB), the gain vanishing once data leaves
  L2. With one 512-bit FMA unit there is no peak-rate gain to chase, so an own AVX-512 transform was not pursued.
- **Fused reduction.** Computing the multiply-by-K pass inside the carry sweep: carry + reduce 3.18 → 3.94 µs at
  10,000 digits, 24% slower (T19).
- **Segmented carry and other carry forms.** Four interleaved segments with a fix-up: 3.41 → 4.54 µs; branch-free
  packing 6.5 µs and a separate carry pass 7.9 µs against 3.2 µs for the plain loop (T17).
- **An own limb reduction with division by K.** Slower than GMP's (2.72 against 2.21 µs at 10,000 digits) until split
  into four overlapping parts, and then replaced by Montgomery reduction (T17, T19).
- **AVX2 as the multi-thread default.** Not adopted (T20, T21).

### 5.8 A bug found by a flaky test

The test `resume_tests_each_survivor_once` failed twice at random (once with `sieve_stages` differing after a write
and read-back). The cause: serde_json reads f64 values exactly only with its `float_roundtrip` feature; without it,
219,876 of 2,000,000 timing-like values (11%) read back 1 ulp off in a scratch test, and 0 with it. Hunt records hold
measured seconds, so a record could differ from itself after a write and a read. The feature is now enabled, with the
regression test `record_floats_round_trip_exactly` (failed before, passes after). An earlier failure of the same
test (a lock file) is a different symptom and remains unexplained (`LOG.md`, 7 Dec 2026).

### 5.9 Predictions met and missed

| test | pass mark | numerical predictions |
|---|---|---|
| T1 family maths | PASS | Shanks' constant off by 1.2·10⁻⁵, ten times the predicted 10⁻⁶ (inside the 10⁻³ mark): **missed** |
| T2 GPU engine | PASS | sieve 4.77–5.44·10^11 pairings/s, predicted 4–14·10^11: met (low end) |
| T3 size driver | PASS | EVERY_K_MAX = 11: met; 10 and 11 digits took 46 s and 199 s against about 20 s and 3 min: 10 digits **missed**; two test assumptions corrected (best 1-digit k is 3, not 6) |
| T4 independent search | PASS | identical winners: met |
| T5 exact values and intervals | PASS | largest difference 7.75·10⁻⁵ against about 10⁻⁵: **missed** (right order); half-widths 0.011–0.133% and up to 0.353%: met |
| T6 run 1 | PASS | winners even and divisible by 3: met; run time 3.41 h against 2.5–3 h: **missed** |
| T7 square multipliers | PASS | met in all 5 pairs |
| T8 prime generator | PASS | π(10^10) in 19.7 s, under 60 s: met |
| T9 sizing | PASS | exact digit counts: met |
| T10 sieve | PASS | record mode 9.2·10^6 primes/s per thread: met; family mode 2.4·10^6: **missed** (factor about 4) |
| T11 proof tests | PASS | zero BPSW disagreements: met; timings within a factor 2 of the prediction |
| T12 hunt pipeline | PASS | depth and tests per twin at 300 digits: met |
| T12b special reduction | PASS | 1.15 s at 10,000 digits (1.0–1.3 s) and 2.7–3.5× gain: met |
| T13 calibration | **FAIL** (test counts outside the 5–95% range at 3 of 4 sizes; chance, Section 5.2) | depths partly; generic 2.2× slower (2–2.5): met; threads +9% (0–30%): met; time per twin at 2,000 and 3,000 digits: **missed** |
| T14 table k | PASS | twins scale with the constant, tests per twin equal at the same depth: met |
| T15 FFT squaring | PASS (pass mark **amended after the run**) | largest error 0.023–0.094 against 0.01–0.08: **missed** at the top; 20.7 µs against 13–18 µs at 10,000 digits: **missed** |
| T16 FFT in tests | PASS | 1.41× at 10,000 digits against 2–2.5×, 0.72× at 1,000 against 1–1.3×: **missed** |
| T17 step pipeline | PASS | step 15.1 µs against 12–15: **just missed**; ratio 2.29 against 2.3–2.9: **just missed**; crossover near 850 digits against 1,000–1,500: beaten |
| T18 re-calibration | PASS | depths at 2,000 and 3,000 digits (1,000 one step deeper), 2,000-digit time per twin, 5,000 and 10,000-digit predictions, 12 against 6 threads: met; 3,000-digit time per twin (2.1 min against 2.8–3.2, a lucky 25% run): beaten; 1,000-digit time per twin (9.9 s against 3–4 s, an unlucky 97% run) and throughput (128.6 against 140–175 tests/s): **missed** |
| T19 Montgomery | PASS | reduction 0.63 µs against ≤ 0.6 and step 13.76 µs against 12.5–13.5: **just missed**; ratio 2.63 against 2.6–2.8: met |
| T20 vector level | PASS | 12-thread AVX2 −2.7% to +3.8% (−3% to +8%): met; one-thread AVX2 penalty 8–17% (3–8%) and scalar slowdown 45–54% on one thread (15–30%): **missed**; counter gap 4.2–8.0 points (0–5) and scalar slowdown 21–28% on 12 threads (10–25%): **missed** at 3,000 digits |
| T21 size rule | PASS | +1.4% at 5,000 digits (−3 to +3%) and +1.0–1.1% at 10,000–20,000 (1–6%): met; a size D* from which AVX2 wins (predicted 10,000): **missed**, none exists |
| T22 final hunt | PASS | depth 2^39 against 2^37–2^40, and 3 twins in 71 min against about 62 (90% range 17 min–2.2 h): met; throughput 3.9 effective threads against the model's 4.77: lower than modelled |

Of the misses, most are speed predictions that were optimistic about how much a change would gain (T15, T16, T17,
T19) or about thread scaling (T13, T18). No correctness prediction was missed: every test of exactness, every
comparison with BPSW and every certificate check passed.

---

## 6. Results

### 6.1 Proven twins found

All twins below are proven by the certificates named (LLR with Rödseth's start x on the −1 side, Proth with base a on
the +1 side), re-checked by `recheck_cert.py` (`logs/c2_recheck.log`, `logs/cal_recheck.log`). "Test no." is the
position of the −1 test in the hunt's seeded order (1-based).

**T18 (fast arithmetic, `--reduce auto`, seed 2): seven twins of 1,000–3,000 digits** (`results/stage2/c2_rec_*.json`):

| K | m | digits | run | test no. | LLR x | Proth a | certificate |
|---|---|---|---|---|---|---|---|
| 724692273753 | 3,280 | 1,000 | c2_rec_1000 | 7,767 | 3 | 13 | `results/stage2/certs/c2_rec_1000_724692273753_3280.cert` |
| 724659101745 | 3,280 | 1,000 | c2_rec_1000 | 23,656 | 5 | 11 | `results/stage2/certs/c2_rec_1000_724659101745_3280.cert` |
| 724697175645 | 3,280 | 1,000 | c2_rec_1000 | 25,247 | 11 | 7 | `results/stage2/certs/c2_rec_1000_724697175645_3280.cert` |
| 724866296445 | 6,602 | 2,000 | c2_rec_2000 | 5,884 | 5 | 7 | `results/stage2/certs/c2_rec_2000_724866296445_6602.cert` |
| 724746654033 | 6,602 | 2,000 | c2_rec_2000 | 15,664 | 5 | 5 | `results/stage2/certs/c2_rec_2000_724746654033_6602.cert` |
| 724550707533 | 9,924 | 3,000 | c2_rec_3000 | 19,502 | 3 | 7 | `results/stage2/certs/c2_rec_3000_724550707533_9924.cert` |
| 725088417153 | 9,924 | 3,000 | c2_rec_3000 | 24,703 | 3 | 7 | `results/stage2/certs/c2_rec_3000_725088417153_9924.cert` |

**T13 (calibration, special reduction, seed 1): twins of 1,000–3,000 digits** (`results/stage2/cal_rec_*.json`;
cal_rec_1000 and cal_rec_1000_generic share the seed and the K range (but not the sieve depth), and both found 592332108243·2^3280 ± 1):

| K | m | digits | run | test no. | LLR x | Proth a | certificate |
|---|---|---|---|---|---|---|---|
| 592356129477 | 3,280 | 1,000 | cal_rec_1000 | 9,451 | 9 | 5 | `results/stage2/certs/cal_rec_1000_592356129477_3280.cert` |
| 592376648823 | 3,280 | 1,000 | cal_rec_1000 | 11,779 | 3 | 7 | `results/stage2/certs/cal_rec_1000_592376648823_3280.cert` |
| 592332108243 | 3,280 | 1,000 | cal_rec_1000 | 25,489 | 3 | 7 | `results/stage2/certs/cal_rec_1000_592332108243_3280.cert` |
| 592402591935 | 3,280 | 1,000 | cal_rec_1000_generic | 6,403 | 11 | 13 | `results/stage2/certs/cal_rec_1000_generic_592402591935_3280.cert` |
| 592401700203 | 3,280 | 1,000 | cal_rec_1000_generic | 8,120 | 3 | 11 | `results/stage2/certs/cal_rec_1000_generic_592401700203_3280.cert` |
| 592332108243 | 3,280 | 1,000 | cal_rec_1000_generic | 9,147 | 3 | 7 | `results/stage2/certs/cal_rec_1000_generic_592332108243_3280.cert` |
| 592378088043 | 6,602 | 2,000 | cal_rec_2000 | 12,072 | 21 | 5 | `results/stage2/certs/cal_rec_2000_592378088043_6602.cert` |
| 592482643137 | 9,924 | 3,000 | cal_rec_3000 | 94,148 | 11 | 5 | `results/stage2/certs/cal_rec_3000_592482643137_9924.cert` |

Before the final hunt (Section 6.2), the largest proven twins of this release had 3,000 digits: 592482643137·2^9924 ± 1 (T13),
724550707533·2^9924 ± 1 and 725088417153·2^9924 ± 1 (T18). The calibrations also found ten 299-digit twins at m = 954
(cal_rec_300) and 264 family-mode twins of about 300 digits in T14 (certificates in `results/stage2/certs/`).

### 6.2 Final 5,000-digit hunt (T22)

Pre-registered run (`TESTS.md`, T22): `kt hunt record --digits 5000 --twins 3 --minutes 150 --seed 4 --reduce auto
--tag final_5000` (12 threads, K of 40 bits, automatic depth capped at 2^40, AVX-512 passes, build 38e6854). Pass
mark: every twin "proven" and every certificate re-checks OK; zero FFT fallbacks, zero spot-check and +1 re-check
disagreements; `auto` resolves to fft; −1 primes found against expected within |z| < 3. Prediction: automatic depth
2^37–2^40; about 20.6 minutes per twin, so 3 twins in about 62 minutes of expected time (90% between about 17 minutes
and 2.2 hours).

**Result: PASS.** Three twin prime pairs of exactly 5,000 digits, each proven (LLR on the −1 side, Proth on the +1
side) and each certificate re-checked OK by `software/recheck_cert.py`. With m = 16568 = 2·8284 each pair is
kn² ± 1 with k = K and n = 2^8284.

| K | m | digits | test no. | found after | LLR x | Proth a | certificate |
|---|---|---|---|---|---|---|---|
| 1037982114183 | 16,568 | 5,000 | 20,578 | 16.2 min | 3 | 11 | `results/stage2/certs/final_5000_1037982114183_16568.cert` |
| 1039605699423 | 16,568 | 5,000 | 100,743 | 52.0 min | 3 | 7 | `results/stage2/certs/final_5000_1039605699423_16568.cert` |
| 1038364958103 | 16,568 | 5,000 | 143,546 | 71.2 min | 3 | 7 | `results/stage2/certs/final_5000_1038364958103_16568.cert` |

"Found after" is the certificate's `found` time minus the run's start (06:20:31 UTC, `logs/final_5000.log`).

![Final 5,000-digit hunt: twins found against tests done](../report/figures/paper_final_5000.png)

*Figure: T22, proven twins found (measured, blue steps) against −1 tests done, with the model's expected count (one
twin per 57,166 tests, dashed) and an approximate 90% range (Poisson, shaded). `software/paper_figures.py`.*

Run summary (`results/stage2/final_5000.json`, `logs/final_5000.log`): automatic depth 2^39 (5.5·10¹¹; 1,140,014
survivors of 10⁹ odd K; 57,166 −1 tests expected per twin); 143,547 −1 tests (0.84 times the expected count for three
twins, its 45.9% point); 569 −1 primes against 600.4 expected (z = −1.28); 3 twins against 2.38 expected from the
−1 primes; wall time 4,271 s (71.2 minutes: sieve 391 s, tests 3,880 s), so **23.7 minutes per twin**; 37.0 −1 tests
per second; `auto` resolved to fft; 0 FFT fallbacks, largest round-off error 0.0469; 1,432 spot checks and 566 +1
re-checks, 0 disagreements; 3 of 3 certificates re-checked OK.

Against the prediction: depth 2^39 (predicted 2^37–2^40: met); 71 minutes for 3 twins (predicted about 62 minutes,
inside the stated 17-minute to 2.2-hour range: met), though the run needed fewer tests than expected, so the gap is
in throughput, not luck: 37.0 tests/s against about 45 implied by the model (0.106 s per test on one thread, 4.77
effective threads from T18), that is 3.9 effective threads at 5,000 digits. Lower thread scaling of the FFT chain at
larger sizes, first seen in T18, is the main open speed question after this release.

### 6.3 Timing table (measured)

Whole-PC hunts, 12 threads, automatic depth. "Per twin" is wall time divided by twins found in that run; single runs
of one to three twins scatter widely by chance (percentile column).

| digits | run | arithmetic | depth | twins | −1 tests (percentile) | wall time | per twin |
|---|---|---|---|---|---|---|---|
| 300 | cal_rec_300 (T13) | GMP special | 2^26 | 10 | 1,423 (0.1%) | 0.57 s | 0.06 s |
| 1,000 | cal_rec_1000 (T13) | GMP special | 2^31 | 3 | 25,489 (97.2%) | 27.6 s | 9.2 s |
| 1,000 | cal_rec_1000_generic (T13) | GMP generic | 2^32 | 3 | 9,147 (50.6%) | 31.0 s | 10.3 s |
| 1,000 | c2_rec_1000 (T18) | fft | 2^31 | 3 | 25,247 (97.0%) | 29.7 s | 9.9 s |
| 2,000 | cal_rec_2000 (T13) | GMP special | 2^33 | 1 | 12,072 (61.2%) | 76.3 s | 76.3 s |
| 2,000 | c2_rec_2000 (T18) | fft | 2^33 | 2 | 15,664 (34.7%) | 70.7 s | 35.4 s |
| 3,000 | cal_rec_3000 (T13) | GMP special | 2^35 | 1 | 94,148 (97.5%) | 23.9 min | 23.9 min |
| 3,000 | c2_rec_3000 (T18) | fft | 2^35 | 2 | 24,703 (25.2%) | 253.7 s | 2.1 min |
| 5,000 | final_5000 (T22) | fft | 2^39 | 3 | 143,547 (45.9%) | 71.2 min | 23.7 min |

One test, one thread (`kt time`, K = 2^40 − 1, median of 3; T19 and, at 5,000 and 10,000 digits, T18):

| digits | GMP special | fft (Montgomery) | fft speed-up |
|---|---|---|---|
| 300 | 0.353 ms | 0.422 ms | 0.84× |
| 700 | 2.03 ms | 1.76 ms | 1.15× |
| 1,000 | 4.84 ms | 3.93 ms | 1.23× |
| 3,000 | 70.2 ms | 31.5 ms | 2.23× |
| 5,000 | 244 ms | 105 ms | 2.31× |
| 10,000 | 1.177 s | 0.443 s | 2.66× |

### 6.4 Predicted time per twin

Predictions, not measurements: the T13 model (Section 2.7) with the measured test time, sieve rate (6.8·10^7
primes/s) and effective threads (4.77 for fft, 5.18 for GMP), for a hunt wanting 20 twins from one range, with the
depth chosen to minimise time per twin up to the cap 2^40 (`results/stage2/calibration_2c.md`):

| digits | GMP special: depth, time per twin | fft: depth, tests per twin, time per twin | gain |
|---|---|---|---|
| 3,000 | 2^39, 4.9 min | 2^39, 20,570, **2.5 min** | 1.94× |
| 5,000 | 2^40, 43.3 min | 2^40, 54,333, **20.6 min** | 2.10× |
| 10,000 | 2^40, 13.8 h | 2^40, 217,375, **5.6 h** | 2.44× |

At 10,000 digits the depth is held at the cap, so the hunt is now sieve-limited: the best depth for one twin is
estimated at about 2·10^13 to 8·10^13, far beyond 2^40 ≈ 1.1·10^12 (design spec §6.4). The measured 3,000-digit
hunt of T18 (2.1 min per twin, a lucky 25% run) and T13's measurements are consistent with these predictions given
the scatter of single runs.

---

## 7. Limitations and future work

**Limitations.**

- **Stage 1 above 11 digits is not exhaustive.** The table gives the best k found in two minutes of forced search per
  size (even k only from 12 digits); a better k may exist at every size from 12 to 75 digits. The C2 values are
  products to 10^8; exact values exist only for 1–36 digits and are conditional on GRH; the intervals are conditional
  on RH.
- **The constants are conjectural predictions.** Bateman–Horn is a conjecture; the direct counts agree with it for
  every winner, but agreement is evidence, not proof.
- **Unexplained run-time overrun** in four Stage 1 sizes (Section 3.3), and one unexplained intermittent test
  failure (Section 5.8).
- **The −1 side is spot-checked, not fully re-checked** (Section 4.9): a wrong "composite" that passed every
  per-square check would be caught only with probability about 1/N per event. No disagreement has been seen.
- **One machine.** All timings are from one i5-11400F; thread scaling, the AVX-512 clock effect and the crossover
  near 700 digits may differ elsewhere. `auto` times on one thread, which can pick the slower method for a
  many-thread hunt near the crossover.
- **Not built in this release** (from the original design): the native window, the GPU sieve, comparison benchmarks
  against 6m ± 1, and N ± 1 proofs (Pocklington/BLS, Morrison) for general factored n; proofs here cover K·2^m ± 1
  with K < 2^m only.
- **Family-mode sieve** is about 4 times slower per prime than record mode (T10).

**Future work** (all estimates, none measured):

- **Plan 2B: a deep GPU sieve** (design spec §6.4, `docs/superpowers/plans/2026-12-07-stage2b-gpu-sieve.md`). A CUDA
  kernel finds the primes of a segment, computes r = 2^(−m) mod p and strikes K ≡ ±r; for small primes the bitset
  itself lives on the card (T20 showed that 61 s of a 2^30 CPU sieve at 10,000 digits was clearing about 10^9 bits).
  Every hit of a large prime is re-checked on the CPU, and GPU and CPU sieves are compared bit for bit; a sieve can
  only lose time, never a twin. Step B runs the GPU sieve during the CPU tests. Estimated gain about 1.35× per twin at
  10,000 digits (one twin) and 1.55× for 20 twins at one m (`research/stage2_novel_ideas.md` §4a); success means
  beating the 20.6 min and 5.6 h predictions by at least 1.25×. Its tests are renumbered T23–T26.
- **Batched GPU tests** (plan 2D): many same-size candidates tested together on the GPU; the estimate "under 1 h" per
  10,000-digit twin with both GPU steps is unverified.
- **Vertical SIMD**: eight candidates per thread, one per AVX-512 lane, sharing one transform plan (estimated
  1.2–1.5× at 10,000 digits; no published CPU Proth/LLR program doing this was found).
- **10,000 digits and beyond**: hunts at 10,000 digits after plan 2B; the paper and repository will be updated with
  measured times replacing these estimates.

---

## 8. Reproducibility

**Software and data.** Stage 1 is Python (`software/`, requirements in `requirements.txt`: cupy-cuda12x 14.2.0, numpy
2.2.6, gmpy2 2.3.2, cypari 2.5.7, matplotlib 3.9.0) with CUDA kernels compiled at run time. Stage 2 is the Rust
workspace `generator/` (GNU toolchain, Rust 1.89 or newer for the AVX-512 intrinsics, GMP through `rug`, built with
MSYS2 on Windows; full steps in `README.md`).

**Build (Stage 2).**

```
rustup toolchain install stable-x86_64-pc-windows-gnu
# MSYS2 shell: pacman -S diffutils m4 make mingw-w64-x86_64-gcc
# PATH: C:\msys64\mingw64\bin, C:\msys64\usr\bin, %USERPROFILE%\.cargo\bin
cd generator
cargo build --release
cargo test -p kt-core                         # fast tests
cargo test -p kt-core --release -- --ignored  # slow release-only tests and measurements
```

**Stage 1 commands** (seed 0, tag run1):

```
python software/kt_digits.py run 1 75 2 --seed 0 --tag run1   # run 1 (3.41 h on the RTX 4070)
python software/check_small.py 7 --tag run1                     # T4, independent search
python software/kt_verify.py interval                         # T5 (iv): RH intervals
python software/kt_verify.py finalists 36                     # exact values (GRH) of the finalists
python software/kt_verify.py factor                           # squarefree proofs
python software/t7_square.py                                    # T7
python software/kt_record.py ; python software/kt_figures.py    # table (also rewrites the README table) and Figures 1-3
python tests/test_cpu.py ; python tests/test_verify.py ; python tests/test_resume.py
```

**Stage 2 commands.** The exact scripts of every run are in `logs/` (`cal_t13.sh`, `cal_t14.sh`, `c2_t18.sh`,
`c2_t20.sh`, `c2_t21.sh`), with their output logs. For example:

```
kt hunt record --digits 3000 --twins 2 --minutes 30 --seed 2 --reduce auto --tag c2_rec_3000   # T18
kt hunt family --k 28223278691360029662 --digits 300 --c-lo 1 --c-hi 1000001 --depth auto \
   --max-tests 1000000000 --seed 14 --tag t14_k0_auto                                           # T14
KT_SIMD=avx2 kt hunt record --digits 10000 --depth 2^30 --threads 12 --max-tests 1200 \
   --seed 2 --reduce fft --tag c2_lvl_avx2_10000_1                                              # T21
kt time --digits 10000 --reduce fft
kt test --k 724550707533 --m 9924
```

Seeds: Stage 1 run 1 seed 0; T13 seed 1; T14 seed 14; T18, T20 and T21 seed 2; T22 seed 4. A hunt's seed fixes its
K window and its test order, so a rerun with the same seed and settings tests the same candidates in the same order
(test `resume_tests_each_survivor_once`); timings will differ.

**Records.** `results/kt_record.md` / `.json` (Stage 1 table), `results/kt_verified.json` (exact values and
intervals), `results/t7_square.json`, `results/stage2/*.json` (one record per hunt: settings, sieve stages, test
counts, twins, sessions, fallbacks, spot checks), `results/stage2/calibration.md` and `calibration_2c.md` (tables
made by `software/s2_calibration.py` and `software/s2c_calibration.py`), `results/stage2/checks/` (BPSW checks).
Figures 9 and 10 are made by `software/paper_figures.py` from those records and logs.

**Re-checking certificates.** With Python and gmpy2:

```
python software/recheck_cert.py results/stage2/certs/c2_rec_3000_724550707533_9924.cert
ls results/stage2/certs/*.cert | xargs -n 100 python software/recheck_cert.py
```

Each file prints `OK <file>` or `FAIL <file>: <reason>`; the exit code is 1 if any fails. The checker is
self-contained and does not import anything from the generator.

---

## 9. References

References are as recorded in the project's prior-work notes (`research/prior_work.md`,
`research/stage2_prior_work.md`, `research/stage2_speedups.md`, `research/stage2_novel_ideas.md`) and `LOG.md`.
Those notes state which sources were opened and which were seen only in search summaries.

1. Bateman–Horn conjecture: heuristics, history and applications. arXiv:1807.08899.
2. Bateman–Horn conjecture. Wikipedia; Encyclopedia of Mathematics. First Hardy–Littlewood conjecture, Wikipedia
   (twin-prime constant 0.660161815).
3. Primes of the form n² + 1. OEIS A002496. Wolf, data on primes m² + 1 up to 10^20, arXiv:0803.1456.
4. Shanks, on numbers of the form n⁴ + 1, Math. Comp. 15 (1961).
5. Twin primes in quadratic arithmetic progressions. arXiv:1710.07827.
6. Twin Prime Search. Wikipedia.
7. Twin primes, The Prime Pages top 20, https://t5k.org/top20/page.php?id=1.
8. te Riele and Williams (2003), formula (3-2), as used in `software/bach_bound.py`.
9. Brillhart, Lehmer, Selfridge, New primality criteria and factorizations of 2^m ± 1, Math. Comp. 29 (1975).
10. Pocklington primality test, Wikipedia; Primality tests and prime certificates, arXiv:2203.16341.
11. Küçüksakallı, J. Integer Seq. 21 (2018), article 18.6.2, Theorem 4 (after Rödseth 1994).
12. Lucas–Lehmer–Riesel test, Wikipedia.
13. SiSoftware, Intel 11th Gen Core Rocket Lake AVX512 performance against AVX2/FMA3 (2021): one 512-bit FMA unit
    (seen in a search summary only).
14. Percival, Rapid multiplication modulo the sum and difference of highly composite numbers, Math. Comp. 72 (2003)
    387–395; Crandall and Fagin, Math. Comp. 62 (1994) 305–324 (background on weighted transforms for K·2^m ± 1).
15. Mean value one of prime-pair constants, arXiv:0806.1667 (prime-pair constants in general).

Software used: GMP through the Rust crate `rug`; rustfft 6; PARI (`quadclassunit`) through cypari; gmpy2; CuPy;
matplotlib. Outside proving programs (PRST, LLR) were not used; they are mentioned only as context.

---

## Appendix A: full Stage 1 table

Best squarefree k for each number of digits, run 1 (`results/kt_record.md`). C2, C(P), C(Q) are products to 10^8.
Every k is proven squarefree by full factorisation. "every k" = complete search of that size; "sweep" and "forced" =
best found in the time given. Verification: exact = from class numbers, **conditional on GRH** (1–36 digits);
interval = proven range, **conditional on RH**; count z = (counted − predicted)/√predicted for n < 10^5.

| digits | best k | C2 | C(P) | C(Q) | method | exact C2 (GRH) | interval for C2 (RH) | count z |
|---|---|---|---|---|---|---|---|---|
| 1 | 3 | 1.67462 | 1.0376 | 0.8405 | every k | 1.6746423 | 1.67446 to 1.67481 | +0.29 |
| 2 | 78 | 3.72465 | 1.5439 | 2.4497 | every k | 3.7246169 | 3.72391 to 3.72528 | −0.66 |
| 3 | 462 | 8.44192 | 2.4313 | 3.4893 | every k | 8.4420711 | 8.44018 to 8.44390 | +1.17 |
| 4 | 9030 | 8.59855 | 3.0475 | 2.8331 | every k | 8.5986536 | 8.59622 to 8.60104 | +0.69 |
| 5 | 85470 | 9.27342 | 3.2279 | 2.8962 | every k | 9.2732061 | 9.27023 to 9.27626 | +0.43 |
| 6 | 995610 | 10.17127 | 3.1533 | 3.2338 | every k | 10.1709145 | 10.16714 to 10.17476 | −1.51 |
| 7 | 2905518 | 11.16948 | 3.7019 | 3.0259 | every k | 11.1695003 | 11.16525 to 11.17411 | −1.54 |
| 8 | 83645562 | 12.51848 | 3.6959 | 3.3921 | every k | 12.5188211 | 12.51305 to 12.52467 | −0.01 |
| 9 | 186114390 | 13.21578 | 3.9596 | 3.3414 | every k | 13.2154789 | 13.20920 to 13.22189 | +0.12 |
| 10 | 2799260310 | 14.59515 | 3.9805 | 3.6728 | every k | 14.5951862 | 14.58752 to 14.60313 | −0.47 |
| 11 | 81959474982 | 14.90975 | 3.8631 | 3.8628 | every k | 14.9095155 | 14.90075 to 14.91872 | −0.30 |
| 12 | 881609116542 | 15.69049 | 4.1500 | 3.7841 | forced | 15.6899262 | 15.67990 to 15.70031 | −0.16 |
| 13 | 3336301378410 | 16.18552 | 4.0962 | 3.9560 | forced | 16.1851943 | 16.17433 to 16.19626 | +0.44 |
| 14 | 26617778651310 | 17.85528 | 4.1852 | 4.2706 | forced | 17.8549140 | 17.84213 to 17.86781 | +0.60 |
| 15 | 993771295333278 | 17.43587 | 4.8066 | 3.6313 | sweep | 17.4357971 | 17.42211 to 17.44973 | +0.02 |
| 16 | 7282944941762490 | 17.84342 | 4.0860 | 4.3687 | forced | 17.8434494 | 17.82866 to 17.85836 | +0.80 |
| 17 | 87159921172521582 | 18.16301 | 4.6442 | 3.9132 | sweep | 18.1632772 | 18.14742 to 18.17946 | +0.68 |
| 18 | 579220550597045742 | 18.78593 | 4.2978 | 4.3736 | forced | 18.7862251 | 18.76881 to 18.80339 | −1.00 |
| 19 | 7766638459398550578 | 19.20664 | 4.1216 | 4.6627 | forced | 19.2079699 | 19.18913 to 19.22649 | +0.20 |
| 20 | 28223278691360029662 | 19.58556 | 4.1651 | 4.7038 | forced | 19.5866039 | 19.56707 to 19.60619 | −0.57 |
| 21 | 803032763714070433698 | 19.67814 | 4.2580 | 4.6238 | forced | 19.6777766 | 19.65684 to 19.69879 | −0.77 |
| 22 | 5654248653002793015018 | 19.54686 | 4.4457 | 4.3986 | forced | 19.5459678 | 19.52466 to 19.56786 | +0.20 |
| 23 | 28294432951426547783262 | 19.93499 | 4.4002 | 4.5329 | forced | 19.9341448 | 19.91173 to 19.95709 | +0.79 |
| 24 | 898330479563234042805018 | 19.97977 | 4.2902 | 4.6581 | forced | 19.9792836 | 19.95563 to 20.00387 | −0.92 |
| 25 | 8476755714307942896514218 | 20.37706 | 4.5660 | 4.4641 | forced | 20.3775720 | 20.35209 to 20.40314 | −0.27 |
| 26 | 57423465207295272694665210 | 20.48781 | 4.4318 | 4.6246 | forced | 20.4875623 | 20.46096 to 20.51386 | +0.81 |
| 27 | 989064484148003554501305942 | 21.12557 | 4.5057 | 4.6907 | forced | 21.1257671 | 21.09738 to 21.15435 | +0.30 |
| 28 | 4897158881515817485782226398 | 21.39011 | 4.9955 | 4.2837 | forced | 21.3899183 | 21.36032 to 21.41938 | −0.16 |
| 29 | 77398011491019634395995858382 | 21.64380 | 4.6813 | 4.6250 | forced | 21.6431158 | 21.61236 to 21.67453 | −0.82 |
| 30 | 218930778393415376053592820378 | 21.62012 | 4.9774 | 4.3451 | forced | 21.6201122 | 21.58837 to 21.65138 | +0.25 |
| 31 | 1208207488367388041786312893218 | 21.40027 | 4.4528 | 4.8077 | forced | 21.4010483 | 21.36895 to 21.43279 | +0.60 |
| 32 | 80636819370524736608603542384002 | 21.79391 | 4.7144 | 4.6247 | forced | 21.7942972 | 21.75961 to 21.82831 | +0.39 |
| 33 | 949608713721347224375594507820538 | 22.20309 | 4.6264 | 4.8004 | forced | 22.2036662 | 22.16763 to 22.23983 | +0.03 |
| 34 | 6984726542070170628575400761955138 | 21.96201 | 4.7422 | 4.6328 | forced | 21.9615330 | 21.92497 to 21.99814 | −0.41 |
| 35 | 79366925473825932491697635966807790 | 22.32674 | 4.5713 | 4.8854 | forced | 22.3265776 | 22.28832 to 22.36490 | −0.54 |
| 36 | 600463590799453873661412017492489310 | 22.56180 | 4.8283 | 4.6753 | forced | 22.5622583 | 22.52237 to 22.60160 | −0.79 |
| 37 | 9568457453471421496797220209720959418 | 22.43676 | 4.5057 | 4.9808 | forced | – | 22.39648 to 22.47777 | −0.85 |
| 38 | 35228393048251913501596615404484878942 | 22.79585 | 4.2998 | 5.3028 | forced | – | 22.75340 to 22.83718 | +0.81 |
| 39 | 658022380311434963642147413562050549362 | 22.60772 | 4.6131 | 4.9027 | forced | – | 22.56610 to 22.65186 | −0.68 |
| 40 | 3872152829096406982518155602843667429922 | 22.91473 | 4.9137 | 4.6653 | forced | – | 22.87101 to 22.95957 | −1.85 |
| 41 | 59830903165796631130096200088885829810682 | 23.60371 | 4.7795 | 4.9398 | forced | – | 23.55627 to 23.65009 | −1.37 |
| 42 | 332197120707633669157155891186273716107422 | 23.40809 | 4.8505 | 4.8273 | forced | – | 23.36136 to 23.45602 | −1.18 |
| 43 | 1278471413487877648992342805609345038961458 | 23.52905 | 4.8132 | 4.8895 | forced | – | 23.48062 to 23.57704 | −1.45 |
| 44 | 26280871091087779404328845247240346198842242 | 23.81375 | 5.1722 | 4.6060 | forced | – | 23.76361 to 23.86411 | −0.47 |
| 45 | 589860850764388684335160104003112596606148770 | 23.93618 | 4.7663 | 5.0231 | forced | – | 23.88334 to 23.98735 | −0.04 |
| 46 | 8303498562856518156663715825593704499463927830 | 23.93448 | 5.0186 | 4.7708 | forced | – | 23.88114 to 23.98769 | +0.48 |
| 47 | 98265872267291430810410718879229199222121017070 | 24.26310 | 4.8945 | 4.9586 | forced | – | 24.20804 to 24.31847 | +1.64 |
| 48 | 547492405026359434280012815186761669686845515318 | 24.28325 | 5.1783 | 4.6906 | forced | – | 24.22726 to 24.33946 | +0.26 |
| 49 | 4805318054149103924501091731362741266464924141502 | 24.14165 | 5.2148 | 4.6308 | forced | – | 24.08537 to 24.19903 | +0.07 |
| 50 | 87614873044177960290560041381316470690738632093138 | 24.43488 | 4.9560 | 4.9315 | forced | – | 24.37564 to 24.49353 | +0.02 |
| 51 | 514948421191421328770009757560459048192467871136438 | 24.88630 | 4.8494 | 5.1329 | forced | – | 24.82495 to 24.94680 | +1.59 |
| 52 | 2640979477500981955548246999642988707202653618725418 | 24.61353 | 5.0455 | 4.8793 | forced | – | 24.55184 to 24.67397 | −1.54 |
| 53 | 18023897826882368920843933308281408311784780066326182 | 24.88127 | 5.0884 | 4.8915 | forced | – | 24.81939 to 24.94479 | +0.07 |
| 54 | 627017884630479572420311927124492357498506092219146982 | 24.96045 | 4.9092 | 5.0863 | forced | – | 24.89631 to 25.02567 | −1.73 |
| 55 | 5059703892651416996982789893111750435113388987580058338 | 25.25299 | 4.9599 | 5.0925 | forced | – | 25.18648 to 25.31948 | −0.45 |
| 56 | 29222204695582493158797016151458086384115902708650169438 | 25.07658 | 4.9277 | 5.0903 | forced | – | 25.00983 to 25.14367 | −0.83 |
| 57 | 613193825220373385206103636521585374276158944318244680098 | 25.36369 | 5.1747 | 4.9023 | forced | – | 25.29530 to 25.43378 | +0.35 |
| 58 | 5921218676442063071077945860160765486254152313711726818970 | 25.45541 | 4.9894 | 5.1033 | forced | – | 25.38460 to 25.52590 | +0.57 |
| 59 | 61989648108206059322140471588725219628813496445930710060322 | 25.47227 | 4.9260 | 5.1725 | forced | – | 25.40048 to 25.54429 | +0.70 |
| 60 | 266308449021920097980437719470503234597842006018725122050510 | 25.69106 | 5.1475 | 4.9920 | forced | – | 25.61919 to 25.76575 | −0.32 |
| 61 | 7382117454610128068184600522230556029373931735568564710898310 | 25.58413 | 5.2091 | 4.9127 | forced | – | 25.50968 to 25.65905 | +0.85 |
| 62 | 15408773186206739145268824451312297586234093212166433238412898 | 26.08076 | 5.2698 | 4.9502 | forced | – | 26.00337 to 26.15640 | +1.25 |
| 63 | 597906277995784066793965499455614971471117339805641726858890638 | 25.68913 | 5.0635 | 5.0746 | forced | – | 25.61177 to 25.76630 | +2.53 |
| 64 | 7063881886837333103352032479719295811808856420835599483379487282 | 26.19056 | 5.1428 | 5.0940 | forced | – | 26.11076 to 26.27091 | +1.29 |
| 65 | 26458832470777386090911757251040696181166753399734803500071304922 | 26.32892 | 5.2782 | 4.9892 | forced | – | 26.24732 to 26.40971 | +0.30 |
| 66 | 691113329609441500755807120492457999194911590073952742033209568830 | 26.38162 | 5.4881 | 4.8080 | forced | – | 26.29862 to 26.46480 | +0.20 |
| 67 | 9214069436066830127770918487182483365204396127558343104398101580822 | 26.30795 | 5.1669 | 5.0929 | forced | – | 26.22474 to 26.39321 | −1.07 |
| 68 | 60149620939974772938648661593565547513229941743198385434539911474358 | 26.56312 | 4.8821 | 5.4420 | forced | – | 26.47594 to 26.64804 | −0.32 |
| 69 | 135450548258811566849451102779462241586882771648956295540671947591742 | 26.77599 | 5.0442 | 5.3095 | forced | – | 26.68988 to 26.86424 | +0.41 |
| 70 | 1341394253645064673826592932753831919725443063861753730838117436578798 | 26.64236 | 5.1991 | 5.1252 | forced | – | 26.55401 to 26.72996 | +0.09 |
| 71 | 32076861144457372265220703390876153868479979376328261786240082490784278 | 26.90432 | 5.1434 | 5.2322 | forced | – | 26.81318 to 26.99430 | −0.79 |
| 72 | 582329815148712960770269569276820503236439164779488859308661706335135362 | 26.85394 | 5.2193 | 5.1463 | forced | – | 26.76246 to 26.94638 | −1.12 |
| 73 | 6732898220129341530526516201813907757613972583792317880675740386521713662 | 27.07605 | 5.3862 | 5.0284 | forced | – | 26.98202 to 27.17013 | +2.28 |
| 74 | 83741154111476255511076331829267370742505579619244498214712158881427607170 | 26.99236 | 5.4674 | 4.9381 | forced | – | 26.89607 to 27.08632 | −0.77 |
| 75 | 123855671276278066554544823899057063002241892472342621829675578605252415870 | 27.06819 | 5.1274 | 5.2805 | forced | – | 26.97320 to 27.16443 | +0.18 |
