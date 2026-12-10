# A primality proof for the spiral forms by an elliptic curve with complex multiplication

Status: mathematics and an independent numerical check (10 Dec 2026). Nothing is built in the program yet; this note
is for a separate review before any code. The prototype is `software/spiral_cm_prototype.py` (Python with gmpy2,
sharing no code with the program).

**Result in one paragraph.** The route proposed for the spiral forms works, with one correction. The proof is the
Goldwasser–Kilian criterion in the form of Atkin and Morain (Theorem A below): a curve modulo N, a point P, an integer
m whose prime factors are all known and small, [m]P the zero point and [m/q]P not the zero point modulo any prime
factor of N for every prime q | m, and m > (N^(1/4) + 1)². It needs no N ∓ 1 factorisation and does not assume the
point-count formula of the curve: the formula only tells the prover which curve to try. The correction: the factored
group order Norm(z)^L (or Norm(c)·Norm(z)^L, or ∏ Norm(z + j)) is **not** what the certificate uses as m. The group
of points is not always cyclic, so no point need have that order; the certificate uses the order of the point found,
a divisor of it whose factorisation is read off the same small primes. That order is always at least about √N, and
for every form off the real axis it is far above the bound; on the real axis it is not, and the proof then fails, as
it should (those numbers are the N − 1 kinds `gfermat` and `cyclo-plus`). Covered: the spiral, its mirror, the
multiplier variants, the step-changing spiral and the triangular-grid (Eisenstein) spiral, all with the same theorem.

## 1. The forms

All with whole numbers a, b and z = a + b·i (Gaussian) or z = a + b·ω (Eisenstein, ω = (−1 + √−3)/2, ω² = −1 − ω).
Norm(x + y·i) = x² + y², Norm(x + y·ω) = x² − x·y + y².

| Form | N | Parameters |
|---|---|---|
| spiral | \|c·z^L − i\|² | L ≥ 1 (the hunts use L = 2^k); c = 1 for the plain spiral (then a ≡ b mod 2 makes N odd) |
| mirror | \|c·z^L + i\|² | as above |
| multiplier | the two rows above with c ≠ 1 | c = (1 + i)^j in the roadmap; any Gaussian integer c in this note |
| step-changing | \|z(z + 1)···(z + m − 1) − i\|² | m ≥ 1 factors (m = 1 is the spiral with L = 1) |
| triangular-grid | Norm(z^L + ω) | L = 2^k or 3·2^k (any L ≥ 1 here) |

## 2. The theorem

**Theorem A.** Let N > 1 be an integer with gcd(N, 6) = 1. Let A, B be integers with gcd(4A³ + 27B², N) = 1, and E
the curve y² = x³ + Ax + B. Let x₀, y₀ be integers with y₀² ≡ x₀³ + Ax₀ + B (mod N), and P = (x₀, y₀). Let m be a
positive integer and s a divisor of m with s > (N^(1/4) + 1)². Suppose that for every prime p dividing N:

1. [m](P mod p) is the zero point O of E(F_p), and
2. for every prime q dividing s, [m/q](P mod p) ≠ O.

Then N is prime.

*Proof.* Let p be a prime factor of N. Then p ≥ 5, and the discriminant −16(4A³ + 27B²) is not 0 mod p, so E mod p is
an elliptic curve over F_p and P mod p is a point of it. Let n be the order of P mod p. By (1), n | m. By (2), n does
not divide m/q, so the power of q in n equals the power of q in m, which is at least the power of q in s; this holds
for each prime q | s, so s | n. By Lagrange n divides #E(F_p), so s ≤ #E(F_p). By Hasse's theorem
#E(F_p) ≤ p + 1 + 2√p = (√p + 1)². So (N^(1/4) + 1)² < s ≤ (√p + 1)², hence p > √N. Every prime factor of N exceeds
√N, so N is prime. ∎

Sources for Theorem A, and what was read:

- **J. Top**, "Elliptic curve primality proving (ECPP)", two-page course note, University of Groningen (2007).
  **Read in full.** It states the case s = q prime, with points in the projective plane over Z/nZ and the condition
  that [m/q]P has a z-coordinate that is a unit, and gives the reduction-and-Hasse proof above.
- **A. Abatzoglou, A. Silverberg, A. V. Sutherland, A. Wong**, "A framework for deterministic primality proving
  using elliptic curves with complex multiplication", Math. Comp. 85 (2016); arXiv:1404.0107v3. **Read: sections 1
  to 4 in full, sections 5 and 6 in part.** Their Theorem 2.3 is the version over the ring of integers of the CM
  field: a multiplier Λ in O_K with Norm(Λ) > (r^(1/4) + 1)², ΛQ zero modulo J and, for each prime λ | Λ, a point of
  (Λ/λ)Q "strongly nonzero" modulo J (their Definition 2.1: a projective z-coordinate prime to J). Theorem A is its
  case Λ = s in Z (where the condition at a split prime is replaced by the one at the rational prime q, a weaker
  requirement on the point and the same proof). They call Theorem 2.3 a direct generalisation of Theorem 2 of
  Lenstra's ICM 1986 paper. Their Lemma 3.4, Norm(π − 1) ≥ (√Norm(π) − 1)², and the module isomorphism
  E(F_p) ≅ O_K/(π − 1) used in the proof of their Theorem 3.5 are used in section 4 below.
- **S. Goldwasser, J. Kilian**, "Almost all primes can be quickly certified", STOC 1986, and "Primality testing using
  elliptic curves", J. ACM 46 (1999) 450–472. **Cited only** (the copy found online did not load).
- **A. O. L. Atkin, F. Morain**, "Elliptic curves and primality proving", Math. Comp. 61 (1993) 29–68. **Cited
  only** (the publisher's copy refused the download). The form with m, s | m and a check for each prime q | s is the
  one usually quoted from their section 5 (Theorem 5.2 and its corollary); the numbering is from memory and not
  checked here. Theorem A is proved above in full and does not depend on the numbering.
- **Hasse's bound**: J. H. Silverman, *The Arithmetic of Elliptic Curves*, Theorem V.1.1. Cited (standard).

## 3. How a certificate establishes each hypothesis, with arithmetic modulo N only

### 3.1 Arithmetic on the curve modulo a number that may be composite

A point modulo N is either the symbol O or a pair (x, y) of residues. Addition of P₁ = (x₁, y₁) and P₂ = (x₂, y₂)
(either may be O, which is the identity):

- if x₁ ≡ x₂ and y₁ + y₂ ≡ 0 (mod N): the result is O;
- else if x₁ ≡ x₂ and y₁ ≢ y₂ (mod N): stop, N is composite;
- else the slope's denominator is d = 2y₁ (when x₁ ≡ x₂, y₁ ≡ y₂) or d = x₂ − x₁: if gcd(d, N) ≠ 1 stop, N is
  composite (d is not 0 mod N here, so the gcd is a proper factor); otherwise the usual formulas with d⁻¹ mod N.

**Lemma B.** If no stop occurs, then for every prime p | N the result reduces modulo p to P₁ mod p + P₂ mod p in
E(F_p): a result O is the zero point modulo every p, and an affine result is an affine point (not O) modulo every p.
Each stop happens only when N is composite.

*Proof.* Fix p | N. In the first case P₂ ≡ −P₁ mod p, whose sum is O. In the doubling case (x₁, y₁) ≡ (x₂, y₂) mod p
and 2y₁ is a unit mod p, so y₁ ≢ 0 mod p and the tangent formula is the group law over F_p. In the chord case
x₂ − x₁ is a unit mod N, so x₁ ≢ x₂ mod p and the chord formula is the group law. If O meets a point the identity rule
is exact. The second stop: both points lie on the curve mod N, so y₁² ≡ y₂² (mod N); if N were prime this would force
y₁ ≡ ±y₂, so N is composite. The third stop exhibits a proper factor. ∎

By induction any chain of additions (a scalar multiplication [k]P, or [k₂]([k₁]P)) computes points whose reductions
modulo every p are the true multiples, or stops with N composite. This is the arithmetic of Lenstra's elliptic-curve
factoring method; points with a unit denominator are exactly ASSW's "strongly nonzero" points.

*For the faster code later (no inversion on the hot path).* In Jacobian coordinates the addition formula applied to
two points with equal x modulo p (or to O and a point) returns Z ≡ 0 mod p, and Z then stays 0 mod p through every
later doubling and addition. So a final Z that is a unit modulo N proves that no exceptional case occurred modulo any p
and the result is correct; but a final Z ≡ 0 does **not** prove that the true result is O. The checker must therefore
never conclude [m]P = O from a projective Z ≡ 0. The sound order of work: T = [m/r]P projectively with r = ∏ q (the
distinct primes), require gcd(Z_T, N) = 1, convert T to affine with one inversion, then compute [r/q]T and [r]T (small
multipliers) with the checked affine arithmetic of Lemma B.

### 3.2 The certificate and the checks

A certificate holds: the form and its parameters (from which the checker computes N itself); A, B (reduced modulo N);
a point x, y (reduced); the factorisation m = ∏ q^e as a list of pairs. The checker takes s = m. It accepts only if all
of the following hold, and each check establishes one hypothesis of Theorem A:

| Hypothesis | Check |
|---|---|
| N > 1, gcd(N, 6) = 1 | N ≥ 5 and gcd(N, 6) = 1 |
| E is a curve mod every p | gcd(4A³ + 27B², N) = 1 |
| P lies on E mod N | y² ≡ x³ + Ax + B (mod N); every value in [0, N) |
| each q is prime | every q proved prime: trial division below 10^12; otherwise the strong probable-prime test to the first 13 prime bases, a proof below ψ₁₃ = 3,317,044,064,679,887,385,961,981 (J. Sorenson, J. Webster, "Strong pseudoprimes to twelve prime bases", Math. Comp. 86 (2017); cited, not read here). A larger q is refused by this version (none occurs in the forms below unless a coordinate exceeds about 10^12). Every exponent e ≥ 1 |
| s > (N^(1/4) + 1)² | with r = ⌊√s⌋: r ≥ 2 and (r − 1)⁴ > N. Since r ≤ √s this gives √s − 1 > N^(1/4), a strict inequality; it may refuse an s that only just meets the bound, never accept one that does not |
| (1) [m]P = O mod every p | T = [m/r]P, then [r]T = O by Lemma B, r = ∏ q |
| (2) [m/q]P ≠ O mod every p | [r/q]T is affine (Lemma B) for every q |

Any stop of Lemma B means "composite" (the checker refuses). Nothing in the checker uses complex multiplication, the
twist, the form's algebra or the claim that m is a group order: only N comes from the form.

## 4. Which curve to try, and why the order is factored (a guide for the prover only)

### 4.1 Point counts (cited; checked numerically in section 6)

- **Gaussian.** For a prime p ≡ 1 (mod 4) and π in Z[i] with Norm(π) = p: as D runs over the four classes of
  F_p^×/(F_p^×)⁴, the curves y² = x³ − Dx have the orders Norm(1 − u·π) for the four units u, each once. With π
  primary (π ≡ 1 mod 2 + 2i) the count is p + 1 − χ̄π − χπ̄ with χ = (D/π)₄ the quartic residue symbol, that is
  Norm(1 − χ̄π) [K. Ireland, M. Rosen, *A Classical Introduction to Modern Number Theory*, 2nd ed., ch. 18 §4,
  Theorem 5; cited from memory, not read here]. The multiset is the same for π̄, so which of the two primes over p is
  "the" Frobenius does not matter.
- **Eisenstein.** For a prime p ≡ 1 (mod 3) and π in Z[ω] with Norm(π) = p: as D runs over the six classes of
  F_p^×/(F_p^×)⁶, the curves y² = x³ + D have the orders Norm(1 − u·π) for the six units. With π primary (π ≡ 2 mod 3)
  the count is p + 1 + χ̄π + χπ̄ with χ = (4D/π)₆ [Ireland and Rosen, ch. 18 §3, Theorem 4; cited from memory].

Both were checked by counting points on every twist for small primes of every form (section 6, check 1): the four
(six) orders were exactly the multiset {Norm(1 − u·π)} in every case.

### 4.2 The element π and the unit for each form

N prime is the norm of the element π below (one line of algebra each), and the unit u makes 1 − uπ the factored
element Λ:

| Form | π (Norm π = N) | u | Λ = 1 − uπ | m₀ = Norm(Λ) |
|---|---|---|---|---|
| spiral, c·z^L − i | 1 + i·c·z^L = i·(c·z^L − i) | 1 | −i·c·z^L | Norm(c)·Norm(z)^L |
| mirror, c·z^L + i | 1 − i·c·z^L = −i·(c·z^L + i) | 1 | i·c·z^L | Norm(c)·Norm(z)^L |
| step-changing | 1 + i·w, w = ∏ (z + j) | 1 | −i·w | ∏ Norm(z + j) |
| triangular-grid | z^L + ω | ω² | −ω²·z^L (since ω²·ω = 1) | Norm(z)^L |

(The brief's "π = z^L − i, π + i = z^L" is the same: Norm(π − u′) = Norm(1 − ū′π) for a unit u′.) The prime factors
of m₀ are those of Norm(c), Norm(z) (or each Norm(z + j)): numbers of a few tens of bits, factored by trial division.

**Which twist.** For primary π the right class is that of the fourth (sixth) powers; in general, with u₀ the unit
making u₀π primary, the right class has (D/u₀π)₄ = u₀ (Gaussian), (4D/u₀π)₆ = −ω·u₀ (Eisenstein); both follow from
4.1 in two lines. Computed: χ = D^((N−1)/4) mod N, with i mapped to −Re(π)/Im(π) mod N (and ω likewise). For the
spiral and mirror with (1 + i)³ | c·z^L (always when a ≡ b mod 2, c = 1 and L ≥ 4) π itself is primary and the curve
is y² = x³ − x (D = 1, up to fourth powers): the curve of the earlier work. The prototype does not use the rule (it
tries random points, each fixing its own curve, about 4 or 6 tries per proof); the rule was checked against every
proved case (section 6, check 7) and lets the program pick the curve with one modular exponentiation.

### 4.3 Is the order of a point large enough? The non-cyclic part

When N is prime and the curve is the right twist, E(F_N) ≅ Z[i]/(Λ) (resp. Z[ω]/(Λ)) as modules (ASSW, proof of
Theorem 3.5). Its order is m₀, but it need not be cyclic, so the best point has order equal to the **exponent**
e(Λ), the positive generator of (Λ) ∩ Z. Prime by prime (q the rational prime, λ, λ̄ the primes above it):

- q split, λ^a λ̄^b ‖ Λ: the part is Z/q^a × Z/q^b, exponent q^max(a,b) (cyclic when a or b is 0);
- q inert, q^a ‖ Λ: (Z/q^a)², exponent q^a against order q^(2a);
- q ramified (1 + i, or √−3), λ^a ‖ Λ: exponent q^⌈a/2⌉ against order q^a.

So e(Λ) ≥ √m₀ always, and m₀ = Norm(1 − uπ) ≥ (√N − 1)² (ASSW Lemma 3.4), so e(Λ) ≥ √N − 1: just below the bound
(N^(1/4) + 1)² ≈ √N + 2N^(1/4). The margin comes from the cyclic part. Write z = g·t·w with g a positive whole number
(the rational content), t a power of the ramified prime (at most its first power once g has taken the rest) and w
primitive (no rational factor, prime to the ramified prime). Then the w^L part is cyclic and
e(Λ) ≥ g^L·Norm(w)^L, while √N ≈ √Norm(c)·g^L·Norm(t)^(L/2)·Norm(w)^(L/2). Hence

e(Λ) / √N ≳ (Norm(w)/Norm(t))^(L/2) / √Norm(c), with Norm(t) ∈ {1, 2} (Gaussian) or {1, 3} (Eisenstein).

- **Spiral, mirror, multiplier, triangular-grid off the axis**: w is not a unit (if it were, z^L would be a whole
  number times a unit, which is the axis case or makes N a square or a + 1-type number of the N − 1 kinds), Norm(w) ≥ 5 (Gaussian) or 7 (Eisenstein), so the ratio is at least (5/2)^(L/2) or
  (7/3)^(L/2) over √Norm(c): **the bound holds** with a wide margin for L ≥ 4 and c = (1 + i)^j with j small against
  L. The prover checks it on the order actually found in any case.
- **On the real axis** (b = 0), and on the few other lines where w is a unit (Gaussian: the diagonals a = ±b, where
  z^L is a whole number times a unit; Eisenstein: z a whole multiple of 1 − ω or of a unit), e(Λ) ≈ √N and **the
  bound fails**: no certificate. These numbers are
  b^(2^n) + 1 and Φ6(a^L), proved by N − 1 in the existing kinds.
- **Step-changing**: Λ = −i·∏(z + j). A split prime can divide two factors with conjugate ideals (λ | z + j,
  λ̄ | z + k), which makes that part non-cyclic, and a prime dividing two factors divides j − k < m. The plainest
  case: when the range a, …, a + m − 1 holds both k and −k, the factors k + bi and −k + bi = −conj(k + bi) pair up
  completely; a symmetric range makes the whole product a unit times a whole number and the proof fails as on the
  axis. No closed bound is proved here; **the bound held in every case tested** off those lines (section 6: smallest
  ratio log s / log N 0.719 with a ≥ 0, 0.507 with a range containing 0). The prover reports "not proved" if it fails.

## 5. Form by form

| Form | π | u | factored order part used | bound | covered |
|---|---|---|---|---|---|
| spiral \|z^L − i\|², off the axis | 1 + i·z^L | 1 | order of P, a divisor of Norm(z)^L; the best point reaches e(Λ) ≥ g^L·Norm(w)^L | holds (proved above for w not a unit) | yes |
| mirror \|z^L + i\|², off the axis | 1 − i·z^L | 1 | as above | holds | yes |
| multiplier \|c·z^L ∓ i\|², c = (1 + i)^j | 1 ± i·c·z^L | 1 | divisor of 2^j·Norm(z)^L | holds while 2^j is small against (Norm(w)/2)^L | yes |
| step-changing \|∏(z + j) − i\|², b ≠ 0 | 1 + i·∏(z + j) | 1 | divisor of ∏ Norm(z + j) | held in every case tested; not proved in general; fails for a symmetric range a = −(m − 1)/2 | yes, with "not proved" possible |
| triangular-grid Norm(z^L + ω), off the axis | z^L + ω | ω² | divisor of Norm(z)^L | holds | yes |
| any of them on the real axis (b = 0) | as above | as above | e(Λ) ≈ √N | fails | no (N − 1 kinds) |

Not covered by this note: the space spiral |z^L − i·w^L|² (no unit makes 1 − uπ a product of small known factors) and
degree-4 fields, as recorded in `new_prime_forms.md`.

**Relation to the literature.** Primality proofs with CM curves for numbers of special form go back to Bosma (1985),
Chudnovsky and Chudnovsky (1986), Gross (Mersenne numbers), Denomme and Savin (J. Number Theory 128 (2008): Fermat
numbers and 2^(2^n) − 2^(2^(n−1)) + 1 and 3^(2^n) − 3^(2^(n−1)) + 1, which lie on the real axis of the Eisenstein
form) and Tsumura (arXiv:0912.2116); ASSW (2016) give the general framework for N = Norm(1 + γα^k) with α fixed and k
growing. All of these are cited here through ASSW's introduction (read) and abstracts, not read themselves. The
spiral forms differ in that the base z varies and the exponent is fixed; the prover therefore searches for its point
(no fixed point works for all z), and the checker is the plain criterion. No novelty is claimed for the method.

## 6. Numerical verification (prototype `software/spiral_cm_prototype.py`)

Independent of the program: Python 3.11 with gmpy2; primality of N for test selection by gmpy2.is_prime; the checker
of section 3 written out with affine arithmetic and gcd checks. Seed 20261210.

Full run: `py -3.11 software/spiral_cm_prototype.py --timing` (about 27 minutes), plus `--extra` (checks 7 and 8).
The numbers follow the program's output; its item 6, the cost, is in section 8.

1. **Point counts on every twist** (brute force by the character sum, primes N < 120,000 of each form, L ∈ {2, 3, 4},
   m ∈ {2, 3}): 60 primes per form, 240 in all. In 240 of 240 the four (six) orders were exactly
   {Norm(1 − u·π)} over the units, and m₀ was among them.
2. **Primes proved** (N prime by gmpy2.is_prime, N ≥ 10^6; spiral and mirror with c ∈ {1, 1 + i, 2i, −2 + 2i, 2 + i,
   3 − 2i}, L up to 64; step m from 2 to 24, a from −60; Eisenstein L ∈ {2, 3, 4, 6, 8, 12, 16, 24, 32, 48}):

   | Form | proved | not proved | declared composite | digits | mean points tried | smallest log s / log N |
   |---|---|---|---|---|---|---|
   | spiral (with multipliers) | 300 | 0 | 0 | 7–330 | 4.5 | 0.506 |
   | mirror (with multipliers) | 300 | 0 | 0 | 7–351 | 4.1 | 0.573 |
   | step-changing | 300 | 0 | 0 | 7–128 | 4.2 | 0.556 |
   | triangular-grid | 298 | 2 | 0 | 8–239 | 5.8 | 0.560 |

   The two not proved are z = a + a·ω (a = 191, L = 3; a = 279, L = 4), that is z = −a·ω², a unit times a whole
   number: the case where section 4.3 says the bound must fail. A separate sample of 150 per form found the same
   (one more, a = b = 94, L = 16) and showed what brings s near the bound: a large rational content g (for example
   z = 140 + 70i = 70·(2 + i) with c = 1 + i, ratio 0.57) or, for the step form, factors that pair with their own
   conjugates when the range a, …, a + m − 1 contains both k and −k (−k + bi = −conj(k + bi)): with a ≥ 0, 300 primes,
   all proved, smallest ratio 0.719; with a range containing 0, 200 primes, all proved, smallest ratio 0.507. A
   symmetric range makes the product a unit times a whole number, and the proof then fails like the axis.
3. **Composites of the forms**, 300 per form (L ≤ 8, m ≤ 5), the prover with 48 random points each (so every twist is
   reached many times): accepted 0 of 1,200; the arithmetic found a factor in 1,063; 137 ended "not proved". About 80
   per cent had a prime factor below 1,000; none passed Fermat's test to base 2.
4. **Forged certificates** with a true [m]P = O modulo N (m the lcm of P's orders modulo each prime factor, times
   p^(k−1) for prime powers): 6,478 tried on p·r, p², p³, p·q·r (primes up to 2,500) and the first strong base-2
   pseudoprimes and Carmichael numbers: accepted 0. Refused by a non-invertible denominator (composite) 6,349 times,
   by some [m/q]P = O 35 times, by the bound 94 times.
   **4b, the strongest forgery**: N = p·r or p·q·r and, by the Chinese remainder theorem, a curve and point whose
   order is the same n modulo every prime factor, so that every condition of the checker holds except the bound: 883
   tried (300 with nearly equal factors), **accepted 0, all 883 refused by the bound alone, and all 883 accepted by the
   same checker with the bound removed**. The largest s reached 0.998 of (N^(1/4) + 1)². This is the test that shows
   the bound is necessary and is what protects the checker.
   **4c**: 400,000 small parameter sets gave 15 composite N of the forms that pass Fermat's test to base 2 (for
   example 16,773,121, 29,341 and 1,099,510,579,201 of the Eisenstein form, 481,573 of the mirror); the prover with 200
   points each: accepted 0, factor found 14, not proved 1.
5. **Spoiled certificates**: 60 valid certificates, each field changed in turn (A, B, x, y by ±1; each parameter of
   the form; the kind; each exponent ±1; each q replaced by the next prime; a factor 9 added): 1,476 changes, 1,476
   refused.
7. **The twist rule** of 4.2, on 200 proved primes per form: the predicted class agreed in 800 of 800. For spiral and
   mirror with (1 + i)³ | c·z^L (329 of the 400) the class was always that of the fourth powers.
8. **On the real axis** (b = 0), 40 primes per form: 160 of 160 "not proved", as section 4.3 requires.

## 7. Where the argument could fail, and how each is closed

1. **The twist.** A wrong twist only makes [m₀]P ≠ O, and the prover tries again; the checker never depends on the
   twist. Unsound only if the checker trusted the formula, which it does not.
2. **Degenerate points.** x₀ = 0 (needed invertible to fix A in the Gaussian sampler), y₀ = 0 (a point of order 2),
   points of small order: their order fails the bound and the prover draws another point. The checker sees only the
   order conditions.
3. **Small prime factors of N.** 2 and 3 are excluded by gcd(N, 6) = 1 (a curve y² = x³ + Ax + B is always singular
   in characteristic 2 and 3, and the Hasse step needs an elliptic curve mod p). Any other factor is covered by
   Theorem A, and in practice usually shows up as a stop of Lemma B.
4. **A singular curve modulo some p.** Refused by gcd(4A³ + 27B², N) = 1.
5. **A q that is not prime.** Then "[m/q]P ≠ O" does not give q^e | n, and the proof breaks: every q is proved prime.
   A certificate with q = 9 was among the spoiled ones and was refused.
6. **m and s.** The certificate uses s = m and checks every prime of m; nothing about m being a group order is
   assumed. A factor of m not tested would be harmless, but none is left untested.
7. **The bound at small sizes, and its strictness.** For N = p² the Hasse bound (√p + 1)² equals (N^(1/4) + 1)², so
   the inequality must be strict; the integer test is strict and conservative. Check 4b forges certificates that meet
   every other condition with s up to 0.99… of the bound and nearly equal factors: all refused, and all accepted by
   the same checker without the bound, which shows the bound is the condition doing the work. The prover's own cases
   start at N ≥ 10^6; very small N can fail the bound and then are simply not proved.
8. **Prime powers.** Covered by Theorem A (a prime factor p ≤ √N); in practice the kernel of reduction shows up as a
   non-unit denominator (check 4, p² and p³ all refused).
9. **Exceptional cases of projective formulas.** Covered in 3.1: a projective Z ≡ 0 is never taken as proof of O.
10. **Unreduced input.** The checker requires every coordinate and coefficient in [0, N).
11. **The non-cyclic group.** Handled by using the point's order, not m₀ (section 4.3). On the axis this makes the
    proof fail, correctly.

## 8. Cost

Measured on this processor with the prototype (Python driving GMP through gmpy2; one core): a Fermat test
3^(N−1) mod N with gmpy2.powmod, against one scalar multiplication by s ≈ N in Jacobian coordinates (no inversion;
a doubling and, for one bit in two, a mixed addition). The sizes are those of spiral numbers with |z|² ≈ 6·10^13 and
L a power of two, the nearest to the asked 1,000, 5,000 and 20,000 digits:

| Digits | Fermat test | scalar multiplication by s | factor |
|---|---|---|---|
| 1,764 | 0.05 s | 0.73 s | 14.6 |
| 7,055 | 1.54 s | 25.6 s | 16.6 |
| 28,220 | 66 s | 1,274 s | 19.3 |

So one scalar multiplication costs about 15 to 20 Fermat tests (the prototype's formulas use plain products and
reductions; powmod uses GMP's faster squaring and reduction, which is part of the gap). A proof needs, with the twist
chosen by the residue rule (one exponentiation), about one scalar multiplication by m₀ plus the descent over the small
primes (negligible, a few hundred bits), so **about 20 Fermat tests per proved prime**; the prototype's random-point
search costs about 4 to 6 times that. The independent check of a certificate is about one more scalar multiplication.
A hunt tests thousands of candidates per prime, so the proof is a small part of the work per find.

## 9. What building it will need (next task)

- `kind/cm_proof.rs`: the prover (twist by the residue rule of 4.2, then one scalar multiplication by m₀ in Jacobian
  coordinates and the order descent on the small primes, with the soundness rule of 3.1), the checker of 3.2, and the
  text certificate `kt-cm-cert-1`; an independent checker `software/recheck_cm_cert.py` from this prototype's checker.
- The hunts for the spiral forms themselves (sieve, Fermat test, arithmetic) do not exist in the program yet: the proof
  is only the last step of each find.
