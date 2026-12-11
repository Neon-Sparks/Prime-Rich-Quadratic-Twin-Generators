# A primality proof for the spiral forms by an elliptic curve with complex multiplication

Status: mathematics and an independent numerical check (10 Dec 2026), then an independent review whose five
corrections are applied below (11 Dec 2026: strict parsing, the coverage rule, one letter per meaning, a line in
Lemma B, the sources). Built in the program as the spiral family (kinds `gspiral`, `gspiral-mirror`, `gmult`,
`espiral`; section 9). The prototype is `software/spiral_cm_prototype.py` (Python with gmpy2, sharing no code with
the program).

**Result in one paragraph.** The route proposed for the spiral forms works, with one correction. The proof is the
Goldwasser–Kilian criterion in the form commonly stated after Atkin and Morain (Theorem A below): a curve modulo N, a
point P, an integer M whose prime factors are all known and small, [M]P the zero point and [M/q]P not the zero point
modulo any prime factor of N for every prime q | M, and M > (N^(1/4) + 1)². It needs no N ∓ 1 factorisation and does
not assume the point-count formula of the curve: the formula only tells the prover which curve to try. The
correction: the factored group order Norm(z)^L (or Norm(c)·Norm(z)^L, or ∏ Norm(z + j)) is **not** what the
certificate uses as M. The group of points is not always cyclic, so no point need have that order; the certificate
uses the order of the point found, a divisor of it whose factorisation is read off the same small primes. The best
order a point can have is the exponent e(Λ) of the group, and e(Λ) = √m₀·R exactly, with R = 1 precisely when the
factored element Λ is a unit times a whole number, and R ≥ √2 otherwise (section 4.3). So the bound **fails exactly
when the primitive part w of z is a unit and the exponent of the ramified prime in Λ is even**, and holds (for
N ≥ 20,000) in every other case, including some numbers on the real axis (for example the multiplier c = 1 + i with
b = 0). The failing numbers are those of the N − 1 kinds `gfermat` and `cyclo-plus`. The prover decides by the
bound on the order it actually found, and never by this rule: the rule only predicts where it will refuse. Covered:
the spiral, its mirror, the multiplier variants and the triangular-grid (Eisenstein) spiral, all with the same
theorem; the step-changing spiral is sound under the same per-candidate check but is not built (section 5.2).

## 1. The forms

All with whole numbers a, b and z = a + b·i (Gaussian) or z = a + b·ω (Eisenstein, ω = (−1 + √−3)/2, ω² = −1 − ω).
Norm(x + y·i) = x² + y², Norm(x + y·ω) = x² − x·y + y².

| Form | N | Parameters |
|---|---|---|
| spiral | \|c·z^L − i\|² | L ≥ 1 (the hunts use L = 2^k); c = 1 for the plain spiral (then a ≡ b mod 2 makes N odd) |
| mirror | \|c·z^L + i\|² | as above |
| multiplier | the two rows above with c ≠ 1 | c = (1 + i)^j in the roadmap; any Gaussian integer c ≠ 0 in this note |
| step-changing | \|z(z + 1)···(z + h − 1) − i\|² | h ≥ 1 factors (h = 1 is the spiral with L = 1) |
| triangular-grid | Norm(z^L + ω) | L = 2^k or 3·2^k (any L ≥ 1 here) |

Letters: M is the multiplier of Theorem A and s its divisor; m₀ = Norm(Λ) is the order of the right twist; h is the
number of factors of the step-changing spiral. (The first version used m for both the multiplier and the factors.)

## 2. The theorem

**Theorem A.** Let N > 1 be an integer with gcd(N, 6) = 1. Let A, B be integers with gcd(4A³ + 27B², N) = 1, and E
the curve y² = x³ + Ax + B. Let x₀, y₀ be integers with y₀² ≡ x₀³ + Ax₀ + B (mod N), and P = (x₀, y₀). Let M be a
positive integer and s a divisor of M with s > (N^(1/4) + 1)². Suppose that for every prime p dividing N:

1. [M](P mod p) is the zero point O of E(F_p), and
2. for every prime q dividing s, [M/q](P mod p) ≠ O.

Then N is prime.

*Proof.* Let p be a prime factor of N. Then p ≥ 5, and the discriminant −16(4A³ + 27B²) is not 0 mod p, so E mod p is
an elliptic curve over F_p and P mod p is a point of it. Let n be the order of P mod p. By (1), n | M. By (2), n does
not divide M/q, so the power of q in n equals the power of q in M, which is at least the power of q in s; this holds
for each prime q | s, so s | n. By Lagrange n divides #E(F_p), so s ≤ #E(F_p). By Hasse's theorem
#E(F_p) ≤ p + 1 + 2√p = (√p + 1)². So (N^(1/4) + 1)² < s ≤ (√p + 1)², hence p > √N. Every prime factor of N exceeds
√N, so N is prime. ∎

**Source of Theorem A, stated accurately.** The criterion is Goldwasser and Kilian's (STOC 1986; J. ACM 1999): a curve,
a point, a prime q above (N^(1/4) + 1)² with [q]P = O modulo every prime factor of N. The form with a multiplier M, a
divisor s | M above the bound and a check [M/q]P ≠ O for every prime q | s is the one commonly stated as Atkin and
Morain's (Math. Comp. 1993, section 5); neither paper was read here (below). The proof above is complete in itself
and uses only Lagrange's theorem and Hasse's bound, so the theorem does not rest on how either source states it.

Sources for Theorem A, and what was read:

- **J. Top**, "Elliptic curve primality proving (ECPP)", two-page course note, University of Groningen (2007).
  **Read in full.** It states the case s = q prime, with points in the projective plane over Z/nZ and the condition
  that [M/q]P (Top writes m for M) has a z-coordinate that is a unit, and gives the reduction-and-Hasse proof above.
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
  elliptic curves", J. ACM 46 (1999) 450–472. **Not read** (the copy found online did not load); the case s = q prime
  is theirs, as Top's note and every survey state it.
- **A. O. L. Atkin, F. Morain**, "Elliptic curves and primality proving", Math. Comp. 61 (1993) 29–68. **Not read**
  (the publisher's copy refused the download). The form with M, s | M and a check for each prime q | s is the one
  commonly quoted from their section 5; the theorem number is not given here because it was not checked.
- **Hasse's bound**: J. H. Silverman, *The Arithmetic of Elliptic Curves*, Theorem V.1.1. **Not read here**; cited
  as the standard statement.
- **Sorenson and Webster** (the limit ψ₁₃ of section 3.2), **Ireland and Rosen** (the point counts of section 4.1):
  **not read here**, cited; the point counts were checked numerically instead (section 6, check 1).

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
y₁ ≡ ±y₂, so N is composite. Both points lie on the curve mod N because every point the chain computes does: the
chord and tangent formulas are polynomial identities in x₁, y₁, x₂, y₂, A and d⁻¹ (for two points on the curve the
result satisfies y₃² = x₃³ + Ax₃ + B), so they are exact over Z/NZ whenever the denominator d is a unit there, and a
point computed from points on the curve mod N lies on the curve mod N; the starting point is checked to lie on it.
The third stop exhibits a proper factor. ∎

By induction any chain of additions (a scalar multiplication [k]P, or [k₂]([k₁]P)) computes points whose reductions
modulo every p are the true multiples, or stops with N composite. This is the arithmetic of Lenstra's elliptic-curve
factoring method; points with a unit denominator are exactly ASSW's "strongly nonzero" points.

*For the faster code later (no inversion on the hot path).* In Jacobian coordinates the addition formula applied to
two points with equal x modulo p (or to O and a point) returns Z ≡ 0 mod p, and Z then stays 0 mod p through every
later doubling and addition. So a final Z that is a unit modulo N proves that no exceptional case occurred modulo any p
and the result is correct; but a final Z ≡ 0 does **not** prove that the true result is O. The checker must therefore
never conclude [M]P = O from a projective Z ≡ 0. The sound order of work: T = [M/r]P projectively with r = ∏ q (the
distinct primes), require gcd(Z_T, N) = 1, convert T to affine with one inversion, then compute [r/q]T and [r]T (small
multipliers) with the checked affine arithmetic of Lemma B. (Why a unit Z_T suffices: the doubling of a point with
Z ≢ 0 and Y ≢ 0 mod p is the group law, and gives Z₃ = 2YZ ≡ 0 exactly when Y ≡ 0, the true result O; the mixed
addition of R and the affine P is the group law when R ≢ ±P and R ≢ O mod p, and gives Z₃ = Z·H ≡ 0 otherwise; Z = 0
stays 0. So a final Z that is a unit mod p means no step met an exceptional case or O mod p, and every step was the
group law: T mod p = [M/r](P mod p), an affine point.)

### 3.2 The certificate and the checks

A certificate holds: the form and its parameters (from which the checker computes N itself); A, B (reduced modulo N);
a point x, y (reduced); the factorisation M = ∏ q^e as a list of pairs. The checker takes s = M. It accepts only if all
of the following hold, and each check establishes one hypothesis of Theorem A:

| Hypothesis | Check |
|---|---|
| N > 1, gcd(N, 6) = 1 | N ≥ 5 and gcd(N, 6) = 1 |
| E is a curve mod every p | gcd(4A³ + 27B², N) = 1 |
| P lies on E mod N | y² ≡ x³ + Ax + B (mod N); every value in [0, N) |
| each q is prime | every q proved prime: trial division below 10^12; otherwise the strong probable-prime test to the first 13 prime bases, a proof below ψ₁₃ = 3,317,044,064,679,887,385,961,981 (J. Sorenson, J. Webster, "Strong pseudoprimes to twelve prime bases", Math. Comp. 86 (2017); cited, not read here). A larger q is refused by this version (none occurs in the forms below unless a coordinate exceeds about 10^12). Every exponent e ≥ 1 |
| s > (N^(1/4) + 1)² | with r = ⌊√s⌋: r ≥ 2 and (r − 1)⁴ > N. Since r ≤ √s this gives √s − 1 > N^(1/4), a strict inequality; it may refuse an s that only just meets the bound, never accept one that does not |
| (1) [M]P = O mod every p | T = [M/r]P, then [r]T = O by Lemma B, r = ∏ q |
| (2) [M/q]P ≠ O mod every p | [r/q]T is affine (Lemma B) for every q |

Any stop of Lemma B means "composite" (the checker refuses). Nothing in the checker uses complex multiplication, the
twist, the form's algebra or the claim that M is a group order: only N comes from the form.

### 3.3 Strict reading (correction 1 of the review)

The prototype raised an exception on a text factor key, an unknown kind or a missing field, and looped for ever on a
negative L. A checker must turn **every** malformed input, error, exception or panic into a refusal, never into a
success and never into a hang. The program's checker (Rust) and the separate checker (`software/recheck_cert.py`)
both follow these rules; the text form is `kt-cm-cert-1` (section 9):

- lines `key = value`, every key of the kind exactly once, no other key; whole numbers in ASCII digits with no
  leading zero (a and b may carry one leading minus sign, and −0 is refused); anything else is a refusal;
- the form's parameters are range-checked so that a certificate cannot prove a number under a wrong form label:
  L a power of two from 1 to 2^24 (the Eisenstein form also 3·2^k up to 3·2^23); a ≡ b (mod 2) for the spiral and its
  mirror; the multiplier's power j of 1 + i from 1 to 64 (so c ≠ 0 and c ≠ 1); z not 0 and not a unit, and
  |a|, |b| < 2^31 with Norm(z) < 2^63;
- A, B, x, y in [0, N); the factors as `q^e` pairs in increasing order of q, no q repeated, every e ≥ 1; every q
  proved prime by the rule above (q = 0, 1, 4, 9 and a composite q are refused; q at or above ψ₁₃ is refused);
  s ≤ 4N (no valid certificate has more: s ≤ (√p + 1)² ≤ (√N + 1)² ≤ 4N), checked from the sizes before s is built,
  so a huge exponent cannot exhaust memory;
- the digit count of N as written; `seconds` a non-negative decimal; `found` and `program` are records of the run.

Both checkers wrap the whole check so that any error or panic is reported as a refusal; the tests give each a list of
malformed certificates (section 9) under a time limit.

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

**The exponent exactly (correction 2 of the review).** Write α, β for the exponents of λ, λ̄ in Λ at a split q, γ for
the exponent of the ramified prime ρ (1 + i, or 1 − ω) in Λ. Comparing each part's exponent with the square root of
its order:

e(Λ) = √m₀ · R,  R = ∏_(q split) q^(|α − β|/2) · (√2 or √3 if γ is odd, else 1),

the inert parts contributing 1. So R = 1 exactly when α = β at every split q and γ is even, that is when Λ is a unit
times a whole number; otherwise R ≥ √2. With m₀ = Norm(1 − uπ) ≥ (√N − 1)² (the triangle inequality; ASSW Lemma
3.4) and m₀ ≤ (√N + 1)²:

- R = 1: e(Λ) = √m₀ ≤ √N + 1 < (N^(1/4) + 1)², so **no point of any curve meets the bound**: no certificate, for
  every N;
- R ≥ √2: e(Λ) ≥ √2·(√N − 1), above (N^(1/4) + 1)² once N^(1/4) > 5.83 (N > 1,156), and above the checker's
  conservative integer form of the bound ((⌊√s⌋ − 1)⁴ > N) once N ≥ 20,000 (with ⌊√s⌋ ≥ √s − 1 the condition
  holds when 2^(1/4)·√(y² − 1) − 2 > y, y = N^(1/4), true for y ≥ 11.9). A point of order e(Λ) then gives a
  certificate.

**In terms of z.** For the forms built (c = 1 or c = (1 + i)^j, so c adds only the ramified prime), Λ is a unit times
c·z^L. Write z = g·t·w with g = gcd(a, b) the rational content, t = 1 or ρ (ρ² is a unit times the ramified rational
prime, so g takes the rest) and w primitive and prime to ρ. A split prime of w enters Λ through one of λ, λ̄ only
(w is primitive), so |α − β| ≥ L ≥ 1 there; a split prime of g enters both equally. Hence α = β everywhere exactly
when w is a unit, and γ = j + L·v₂(Norm z) (Gaussian; v_ρ(z) = v₂(Norm z)) or L·v₃(Norm z) (Eisenstein). **The
bound fails exactly where w is a unit and γ is even**, for every N; elsewhere it holds for N ≥ 20,000. With an odd γ
it holds even on the lines where w is a unit: the multiplier with odd j (for example c = 1 + i and b = 0), and the
Eisenstein form with L = 3 and z a whole multiple of a unit times 1 − ω.

The lines where w is a unit: Gaussian z/g ∈ {±1, ±i} (the axes, z^L a whole number times a unit) or z/g a unit times
1 + i (the diagonals a = ±b); Eisenstein z/g a unit (the lines b = 0, a = 0, a = b) or a unit times 1 − ω (the lines
(a, b) ∝ (1, −1), (1, 2), (2, 1)). With c = 1 and L even γ is even on all of them: the spiral and its mirror fail on
the axes and the diagonals, where N is b^(2L) + 1 or (2b²)^L + 1 (kind `gfermat`, or a square); the Eisenstein form
fails on its six lines unless L = 3 and z is on a (1 − ω) line, and its numbers there are Φ6(a^L)-type numbers (kind
`cyclo-plus` on the axis).

**The prover decides by the bound, not by the rule.** It computes e(Λ) exactly from the factorisation of Norm(z) and
g (the q-part of e(Λ) is q^(L·(v_q(Norm z) − v_q(g))) at a split q, q^(L·v_q(g)) at an inert q, ρ's rational prime to
the power ⌈γ/2⌉), refuses at once when e(Λ) itself fails the checker's bound, and otherwise emits a certificate only
when the order of the point it found passes the same check; it says "not proved by this method", never
"composite", when it cannot. The rule above only predicts where it refuses (tested: section 9).

## 5. Form by form

| Form | π | u | factored order part used | bound (N ≥ 20,000) | built |
|---|---|---|---|---|---|
| spiral \|z^L − i\|² | 1 + i·z^L | 1 | order of P, a divisor of e(Λ) \| Norm(z)^L | holds unless w is a unit and γ = L·v₂(Norm z) is even (L even: the axes and diagonals) | `gspiral` |
| mirror \|z^L + i\|² | 1 − i·z^L | 1 | as above | as above | `gspiral-mirror` |
| multiplier \|c·z^L − i\|², c = (1 + i)^j | 1 + i·c·z^L | 1 | divisor of 2^j·Norm(z)^L | holds unless w is a unit and γ = j + L·v₂(Norm z) is even; with j odd and L even it always holds, the axis included | `gmult` (the + sign not built) |
| step-changing \|∏(z + j) − i\|² | 1 + i·∏(z + j) | 1 | divisor of ∏ Norm(z + j) | no closed rule; R = 1 for a symmetric range | not built (5.2) |
| triangular-grid Norm(z^L + ω) | z^L + ω | ω² | divisor of Norm(z)^L | holds unless w is a unit and γ = L·v₃(Norm z) is even | `espiral` |

### 5.1 Factor laws (for the sieve of the hunts)

Which primes q can divide N, from the order of z modulo a prime above q (so the sieve tries only those; a law that
let through too many primes would only cost time, and the sieve removes a candidate only for a q it has seen divide
N, so no law can make it remove a prime):

- **Spiral and mirror** (c = 1, L = 2^k): a prime 𝔮 | z^L ∓ i of Z[i] above an odd q has z^L ≡ ±i, of order 4, so
  z has order exactly 4L in the residue field. Split q (q ≡ 1 mod 4, field F_q): **q ≡ 1 (mod 4L)**. Inert q
  (q ≡ 3 mod 4, field F_q²): 4L | q² − 1, that is **q ≡ −1 (mod 2L)**, and then q itself divides z^L ∓ i, so
  **q² | N**. q = 2 never (a ≡ b mod 2 makes N odd). (The brief's "q ≡ 1 mod 4L" is the split half of this.)
- **Multiplier** (c = (1 + i)^j): z^L ≡ i·c⁻¹ has no fixed order, so every split q can divide N, and inert q only with
  q² | N. N is always odd (1 + i divides c).
- **Eisenstein** (L = 2^k or 3·2^k): for q ∤ 6, z^L ≡ −ω has order 6, so z has order exactly 6L: split q (q ≡ 1
  mod 3) **q ≡ 1 (mod 6L)**; inert q (q ≡ 2 mod 3) only with 6L | q² − 1 and **q² | N**. q = 2 (inert, field F_4,
  where −ω = ω has order 3) divides N for some z when 3 ∤ L; q = 3 (ramified, ω ≡ 1) only when L is odd. So the
  hunts remove the candidates with 2 or 3 in N by the sieve like any other.

The sieve: every prime q below 2^11 by direct computation of N mod q over the q classes of a (this covers 2, 3 and
the small inert primes, with no law used); above, the split primes of the law, each by the L-th roots of the target
(±i·c⁻¹ or −ω) in F_q under both embeddings i ↦ ±√−1 (ω ↦ the two roots of x² + x + 1). Inert primes above 2^11 are
not used: they divide N only with q² | N, a share of at most about L/q² of the candidates. Checked on samples against trial
division (section 9).

### 5.2 The step-changing spiral (not built)

Λ = −i·∏(z + j). A split prime can divide two factors with conjugate ideals (λ | z + j, λ̄ | z + k), and a prime
dividing two factors divides j − k < h. When the range a, …, a + h − 1 holds both k and −k, the factors k + bi and
−k + bi = −conj(k + bi) pair up; a symmetric range makes the product a unit times a whole number, R = 1, and the
proof fails as on the axis. No closed rule like the one above is proved. A correct per-candidate rule does exist: the
exponents α, β of each split prime in Λ can be read from each factor's image in Z/q^e under i ↦ a square root of −1
lifted mod q^e, which gives e(Λ) exactly, and the prover's own check of the bound is sound regardless. The form is
still left out of the program in this round: its candidates need a sieve by the roots of a polynomial of degree h
modulo each prime (no factor law like those of section 5.1), and that is a separate piece of work.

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
   3 − 2i}, L up to 64; step-changing h from 2 to 24, a from −60; Eisenstein L ∈ {2, 3, 4, 6, 8, 12, 16, 24, 32, 48}):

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
3. **Composites of the forms**, 300 per form (L ≤ 8, h ≤ 5), the prover with 48 random points each (so every twist is
   reached many times): accepted 0 of 1,200; the arithmetic found a factor in 1,063; 137 ended "not proved". About 80
   per cent had a prime factor below 1,000; none passed Fermat's test to base 2.
4. **Forged certificates** with a true [M]P = O modulo N (M the lcm of P's orders modulo each prime factor, times
   p^(k−1) for prime powers): 6,478 tried on p·r, p², p³, p·q·r (primes up to 2,500) and the first strong base-2
   pseudoprimes and Carmichael numbers: accepted 0. Refused by a non-invertible denominator (composite) 6,349 times,
   by some [M/q]P = O 35 times, by the bound 94 times.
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
5. **A q that is not prime.** Then "[M/q]P ≠ O" does not give q^e | n, and the proof breaks: every q is proved prime.
   A certificate with q = 9 was among the spoiled ones and was refused.
6. **M and s.** The certificate uses s = M and checks every prime of M; nothing about M being a group order is
   assumed. A factor of M not tested would be harmless, but none is left untested.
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

## 9. What was built, and its measured cost

- `generator/kt-core/src/kind/spiral.rs`: the four forms as the fourth family of kinds — gspiral |z^L − i|²,
  gspiral-mirror |z^L + i|² (L a power of 2, a ≡ b mod 2), gmult |(1 + i)^j·z^L − i|² (1 ≤ j ≤ 64) and espiral
  Norm(z^L + ω) (L = 2^k or 3·2^k); their values, the exponent e(Λ) of 3.3, the coverage rule of 4.3 and the factor
  laws used by the sieve. The step-changing spiral is left out: its numbers have no single L and no exponent rule.
- `generator/kt-core/src/kind/cm_proof.rs`: the prover (the twist by the residue rule of 4.2, 32 points on it and 2 on
  each other twist, T = [s/r]P in Jacobian coordinates, then the exact order by affine steps), the checker of 3.2 with
  the strict reading of the certificate `kt-cm-cert-1`, and the probable-prime test (Fermat to base 3 under the
  Gerbicz–Li check). Every certificate is checked before it is written, and read back and checked after.
- `generator/kt-core/src/spiralhunt.rs`: the hunt along one row (b fixed, a growing), the sieve (every prime below
  2^11 by its residues, the split primes of the factor laws above), the probable-prime test and the proof. A probable
  prime the method cannot reach is recorded as "not proved", never as a find.
- `software/recheck_cert.py`: an independent checker of `kt-cm-cert-1`, written from the prototype's checker.

Measured with the program (release build, one core, this processor): the probable-prime test against the proof of
the same number, the proof's time including its own check of the certificate.

| Kind | Digits | probable-prime test | proof | factor |
|---|---|---|---|---|
| gspiral, L = 64 | 1,000 | 0.012–0.016 s | 0.50–0.62 s | 34–48 |
| gspiral, L = 128 | 2,000 | 0.072–0.074 s | 2.68–2.79 s | 37–38 |
| espiral, L = 96 | 1,000 | 0.013 s | 0.52–0.66 s | 40–51 |
| espiral, L = 192 | 2,000 | 0.077–0.078 s | 2.83–3.01 s | 37–39 |

So a proof costs **about forty tests of the same size**, twice the twenty of section 8: the program checks every
certificate before it writes it, which is a second scalar multiplication, and its test uses GMP's powmod, which is
faster than the curve arithmetic. Each of these proofs took one point on the twist of the residue rule. A hunt makes
hundreds of tests per find at these sizes, so the proof stays a small part of the work.
