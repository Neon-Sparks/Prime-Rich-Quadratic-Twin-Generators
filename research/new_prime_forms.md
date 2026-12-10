# New forms to search for large primes, pairs and triples: a strict look

Written 10 Dec 2026. Thinking and literature work with light checks only; nothing here is built or timed.

**Labels.** Every claim carries one of: **[proved]** (short algebra given or standard), **[cited]** (source
named), **[computed]** (small exact-integer Python run for this note, scripts not kept in the repository),
**[estimate]** (my arithmetic, not measured) or **[conjecture]** (my reasoning, not checked against a source).

**What counts as new.** Not covered by the program or its plans: K·2^m ± 1 and its chains, b^(2^n) + 1,
the cyclotomic twins b^(2^n) − b^(2^(n−1)) ± 1, 2^(2m) − k·2^m + 1 and |z^L − i|² over the Gaussian integers
(rows P1 to P6 of `stage2_novel_ideas.md`). Mersenne, factorial, primorial and repunit forms are out of scope.
"Not found" below means not found in the searches listed at the end, on this date; it is not a proof that
nobody has done it.

## 0. The yardstick every idea is held to

`stage2_novel_ideas.md` §0 sets the frame, and it decides most verdicts here:

- After a sieve to depth B, the chance that a survivor is prime is about e^γ·ln B / ln N, **whatever the form**,
  once B is past the primes where the form is special [estimate, the project's working model, checked
  against hunts in `results/stage2/calibration.md`]. A large Bateman–Horn constant only says small primes
  cannot divide; the sieve removes the same share elsewhere.
- So a form can only win by (a) cheaper squaring modulo N, (b) a cheaper sieve per prime, hence a deeper one,
  or (c) supply where other forms run out. Density "no worse than K·2^m ± 1" (test 3) is automatic at equal
  depth; the question is always the cost of reaching that depth.
- The best single-prime forms known by these tests are the generalised Fermat numbers b^(2^n) + 1 and
  Φ6(b^(2^n)) = b^(2^(n+1)) − b^(2^n) + 1: no zero padding, unit weights, prime factors ≡ 1 modulo a large
  power of two, and a proof from a half-factored N − 1. Anything new has to tie them on arithmetic and sieve
  and offer something else (supply, a pair, a proof where they have none).

The honest summary, ahead of the detail: **nothing found clearly beats the known forms per test.** One idea
is a genuinely new plane of single-prime candidates that ties the best known forms and lifts their supply
limit (section 1). One is a cheap widening of the planned twin mode (section 2). The rest are either
dominated or lose on arithmetic.

---

## 1. Eisenstein norms: Φ6 with a complex base

**Form.** N = Norm(z^L + ω) = |z^L + ω|², with ω = (−1 + √−3)/2, z = a + bω an Eisenstein integer with
b ≠ 0, and L = 2^k (or L = 2^j·3^c, see 1.3). In coordinates, with z^L = A + Bω,
N = (A)² − A(B + 1) + (B + 1)² = A² − AB + B² − A + 2B + 1.

**Why it might be worth it.** On the real line (b = 0, z = a) it is exactly the known record family:
Norm(a^L + ω) = a^(2L) − a^L + 1 = Φ6(a^L) [proved: (x + ω)(x + ω²) = x² + (ω + ω²)x + 1 = x² − x + 1].
That family holds the two largest "generalised unique" primes (516693^2097152 − 516693^1048576 + 1,
11,981,518 digits, Oct 2023) [cited: https://t5k.org/top20/page.php?id=44]. Off the real line the same
arithmetic and the same strong sieve carry over, the candidates fill a plane instead of a line, and the
proof moves from N − 1 to an elliptic curve with complex multiplication by Z[ω].

### 1.1 Proof route

- **The curve.** E_D: y² = x³ + D has complex multiplication by Z[ω]. For a prime N ≡ 1 (mod 3) written
  N = π·π̄ in Z[ω], the six sextic twists have #E_D(F_N) = N + 1 − Tr(ε·π) for the six units ε, i.e. the
  orders Norm(1 − ε·π) [cited in outline: Ireland and Rosen, *A Classical Introduction to Modern Number
  Theory*, ch. 18, the count of points on y² = x³ + D; not re-read for this note, to be checked].
- **Why the order is factored.** With π = z^L + ω take the unit ε = ω² (so that ε·ω = 1): then
  1 − ε·π = 1 − ω²·z^L − 1 = −ω²·z^L, whose norm is **Norm(z)^L**, a number whose factorisation is that of
  Norm(z) (a few tens of bits) raised to the L-th power [proved by the line above]. Which twist D carries
  this order depends on the normalisation of π (primary associate) and a sextic residue symbol; that
  bookkeeping is to be redone exactly in code.
- **Checked:** for every prime N = Norm(z^L + ω) below 120,000 with z off the real line, L ∈ {2, 4, 8} and
  small coordinates (45 primes), one of the six twists y² = x³ + g^i (g a primitive root, i = 0..5) has exactly
  Norm(z)^L points [computed, 45 of 45, by brute-force point counting].
- **Theorem used.** The elliptic-curve analogue of Pocklington (Goldwasser–Kilian; in the form used by ECPP,
  Atkin–Morain): if E is a curve over Z/N, m an integer, s | m with s > (N^(1/4) + 1)², and a point P with
  m·P = O while (m/q)·P is defined and ≠ O for every prime q | s, then N is prime [cited from memory of the
  standard statement; to be checked against Atkin and Morain, Math. Comp. 61 (1993), before code]. Here
  m = Norm(z)^L is fully factored, so s = m and the check is one scalar multiplication by m (about log2 N
  bits) and a few short ones.
- **Cost.** In projective coordinates no inversion is needed, so every step uses the same fast squaring
  modulo N. A doubling on a curve with a = 0 is about 2 products and 5 squarings; with additions, roughly
  8 to 10 squarings per bit against 1 for a Fermat test [estimate]. So **a proof costs about ten probable-prime
  tests**, paid once per prime found, against thousands of tests per prime in a hunt. Choosing the right
  twist costs at most six short trials (or one sextic residue symbol).
- **Not the classical route.** N − 1 = Norm(z^L + ω) − 1 has no factored part off the real line [proved:
  N − 1 = A² − AB + B² − A + 2B, no algebraic factor], so the classical theorems do not apply; that is why
  the curve is needed.

### 1.2 Arithmetic

- Z/N ≅ Z[ω]/(z^L + ω) when N is prime. Hold a residue as Σ c_j·z^j, j < L, with Eisenstein-integer digits
  c_j of size about |z|. A product is a convolution modulo X^L + ω [proved: z^L ≡ −ω].
- Over the complex numbers X^L + ω = Π (X − ζ·θ^j) with ζ a primitive 6L-th root of unity (ζ^L = −ω) and θ
  an L-th root of unity, so **weighting digit j by ζ^j turns the product into a plain cyclic convolution of
  length L** — the same right-angle kind of weighted transform as for b^L + 1 [proved].
- **Bits per word equal Φ6 and GFN** [proved by counting]: at length L the number has L·log2 Norm(z) bits in
  L complex words, i.e. log2 |z| bits per real word; the same digit bound gives the same transform length
  for the same N as Φ6(b^L) with b ≈ |z|.
- **What is dearer:** carries. A carry is a division by z in Z[ω] with rounding to the nearest lattice point,
  a few more operations per digit than base-b carries; carries are O(L) against O(L log L) for the transform,
  so a few per cent [estimate].
- **On a card (whole-number transform):** Z[ω] → F_p is not injective on a digit pair, so use both
  embeddings ω ↦ r and ω ↦ r² for a prime p ≡ 1 (mod 6L): two transforms of length L over F_p for 2L
  real numbers, the same work as one complex transform [proved]. ctwin's primes already have the factor 3 in
  p − 1 (`docs/superpowers/specs/2026-12-10-cyclotomic-twins-design.md` 3.5).

### 1.3 Sieve and density

- **Divisors are restricted:** a prime p | N splits in Z[ω], and z has order exactly 6L modulo a prime above
  p, so **p ≡ 1 (mod 6L)**; or p ≡ 2 (mod 3) is inert and then p² | N (density about L/p², negligible).
  Proof of the order: z^L = −ω has order 6, and ord(z)/gcd(ord(z), 2^k) = 6 forces ord(z) = 3·2^(k+1)
  [proved]. Checked on all factors below 10^6 of the composite N in the run above: no exception (apart from
  the ramified prime 3) [computed].
- **Sieve cost:** each prime p ≡ 1 (mod 6L) gives 2L residue classes of z (L roots of X^L = −ω for each of the
  two primes above p). For p beyond the box of (a, b) each class is a line, enumerated in the box after a
  2-D lattice reduction, as in a number-field-sieve lattice sieve. Since only 1 prime in 2L qualifies and
  each brings 2L classes, the work is about one class per ordinary prime, as for b^(2^n) + 1 and for the +1
  member of the cyclotomic twins [estimate]. No gain over Φ6 here; no loss either.
- **Density:** form-independent after sieving (§0). The modulus 6L is three times that of b^L + 1 (2L) and
  equal to Φ6(b^L)'s; this changes nothing after a deep sieve but means fewer primes to handle per depth.
- **Variants with the cube root, Norm(z^L − ω), fail:** z need not have order 3L (any z of order 3·2^j with
  2^j | L works), so there is no strong congruence; 7 | Norm(z^4 − ω) for z = −6 + 2ω, for example
  [computed]. On the real line it is Φ3(a^(2^k)), which is reducible [proved: Φ3(y²) = Φ3(y)Φ6(y)]. Dropped.
- **L with a factor 3** (L = 2^j·3^c) keeps the order argument (−ω has order 6, and 3 | L only multiplies the
  modulus) [conjecture: the 3-part needs the same check as the 2-part; not run].

### 1.4 Supply

- At a fixed transform length L and digit bound |z| ≤ B, the real line offers about B candidates; the plane
  offers about (2π/√3)·B², of sizes up to the same bound [proved by area]. In a size band [S, S(1 + δ)]
  the ratio is of the order of B itself [estimate].
- This matters exactly where Φ6 runs out: the cyclotomic design notes that with 31-bit b "n = 15 only as a
  long shot" and no useful reach to 388,342 or 500,000 digits (`2026-12-10-cyclotomic-twins-design.md` 3.3).
  For **single primes** the plane removes that cap: at any L there are about 10^9 times more candidates in the
  band than on the line. (It does nothing for twins; see 1.6.)

### 1.5 Novelty check

- **Abatzoglou, Silverberg, Sutherland, Wong**, "A framework for deterministic primality proving using
  elliptic curves with complex multiplication", Math. Comp. 85 (2016) 1462–1483, arXiv:1404.0107
  [cited, read in part via https://ar5iv.arxiv.org/html/1404.0107]: numbers F = Norm(1 + γ·α^k) with a
  **fixed** α and growing k (Mersenne- or Proth-like), worked for Q(√−2), Q(√−7) (their ANTS X paper,
  arXiv:1202.3695) and Q(√−15); largest prime about 419,110 digits. Q(i) and Q(√−3) appear only as
  earlier proposals of Bosma. **A varying base with a fixed power-of-two exponent is not their setting**, and
  the arithmetic question (a weighted transform) is not raised in the part read.
- **Denomme and Savin** (J. Number Theory, 2008) give elliptic-curve tests for 2^(2^n) + 1 and for
  2^(2^n) − 2^(2^(n−1)) + 1 and 3^(2^n) − 3^(2^(n−1)) + 1 [cited via Tsumura, arXiv:0912.2116, and a later
  thesis, as search snippets]. The last two are points **on the real line of this very family**, with the
  curve y² = x³ + D; that is the closest prior work found. They are fixed numbers, not a search.
- Prime Pages categories: "Gaussian Mersenne norm" and "Eisenstein Mersenne norm" exist (norms of
  (1 ± i)^p − 1 and the Eisenstein analogue, a fixed base) [cited: https://t5k.org/top20/page.php?id=41];
  no category or entry of the form Norm(z^(2^k) + ω) with z off the real line was found.
- Search for complex-base generalised Fermat or Φ6 searches (genefer, ctwin, OEIS, Prime Pages): **not found.**

### 1.6 What could kill it

- **Recognition of the proof.** The Prime Pages say they only trial-divide and PRP-check entries whose proofs
  they cannot check (ECPP) [cited: https://t5k.org/primes/page.php?id=126249]. A custom elliptic-curve
  certificate would need a short independent verifier (a PARI/GP script) and acceptance; this is a
  presentational risk, not a mathematical one.
- **No category of its own:** a 1,000,000-digit find would sit in the general list, not on a top-20 page.
- The 2-D sieve is more code than the 1-D one, and the carry by division in Z[ω] has to be fast on a card.
- The sign and twist bookkeeping in 1.1 must be recomputed exactly in code (the 45/45 check says it works).

### 1.7 Pairs inside the family: none

N₊ − 2 = Norm(z^L + ω) − 2 has no structure off the real line, and N₊ ± 1 is not factored [proved by the
expansion in 1.1], so the twin partner x² − x − 1 of the cyclotomic twins has no complex-base analogue. The
two conjugate twists Norm(z^L + ω) and Norm(z^L + ω²) are both provable but differ by a large amount; nobody
counts such a pair.

**Verdict: possible, close to promising — as a single-prime mode**, sharing almost all of its parts with the
planned Gaussian form (P3) and the cyclotomic mode's +1 member. It ties the best known forms per test and
lifts their supply cap; it does not beat them per test.

**Cheapest experiment that settles it:** a GMP-only prototype at 1,000 to 5,000 digits: find a few primes
off the real line with L = 2^8 to 2^10, produce the curve certificate, and check it with an independent PARI
script; count sieve survivors against Mertens' formula. Then one timing of the weighted transform with
Eisenstein digits against the Φ6 transform at the same length (one evening each).

---

## 2. Cyclotomic twins with exponents 2^j·3^c

**Form.** N± = x² − x ± 1 with x = b^M and M = 2^j·3^c, c ≥ 1 (the planned mode has c = 0).

**Why.** Same proofs, same arithmetic kind, more transform lengths: it fills the gaps between powers of two
that make the twin mode supply-starved near record sizes.

- **Irreducible:** Φ6(y^M) = Φ_(6M)(y) for every 3-smooth M [proved, standard; confirmed for M = 3, 6, 12,
  and reducible for M = 5, computed]; y^(2M) − y^M − 1 is irreducible for M = 6 and 12 [computed], and in
  general because φ = (1 + √5)/2 is a fundamental unit, not a square or cube, and not of the form −4c⁴
  (Capelli) [conjecture beyond the computed cases; the same argument as the design document's 3.1].
- **Proof:** N₊ − 1 = N₋ + 1 = x(x − 1) with x = b^M known: half of N factored; Pocklington/BLS Theorem 4 for
  N₊ and Morrison/BLS Theorem 16 for N₋, exactly as in the design document 3.7 [proved].
- **Arithmetic:** a transform of length M with weights of order 6M (a radix-3 pass; `vsq` has one). On a card
  the primes need 3^(c+1)·2^j | p − 1 [proved]; which 31-bit primes fit is to check.
- **Sieve:** +1 member divisors ≡ 1 (mod 6M) [proved, cyclotomic values]; the −1 member needs M-th roots,
  so cube roots join the square roots (a few more products per prime) [estimate].
- **Supply (the point):** for a target size S the best M is the smallest with 2M·log10(b_max) ≥ S, and the
  largest b then gives the most candidates per band. At 388,342 digits: M = 2^15 puts b near 8.5·10^5;
  M = 3·2^13 = 24,576 puts it near 7.9·10^7 [computed: 388,342 / (2M) = 5.93 and 7.90]. With the design's
  model (candidates in a band ∝ Δb/M², the same (ln N)² at equal size), that is **about 100 to 300 times more
  expected twins in the band 388,000–457,000 digits** [estimate]. In absolute terms still only of the order
  of 0.1 expected twin over all 31-bit b at M = 3·2^13 (interpolating the design's 0.3 at n = 15 and 0.08
  at n = 16) [estimate]: it moves record size from "no" to "long shot", not to "likely".
- **Novelty:** single primes of these shapes are on the generalised-unique list: b^393216 − b^196608 + 1
  (exponent 3·2^16, Jan 2017) and b^354294 + b^177147 + 1 (exponent 2·3^11, Nov 2023)
  [cited: https://t5k.org/top20/page.php?id=44]. **Twins** of these shapes: none on the top-20 twin list as
  read on 8 Dec 2026 (all are b^4096, b^8192, b^16384 or K·2^m) [cited: `prior_work.md`]; ctwin works with
  powers of two by the design document's account. Not found as a twin search.
- **Could kill it:** radix-3 passes on the card may cost more than the gain in b; and the twin mode itself is
  not built yet, so this is an option on an option.

**Verdict: possible; a cheap extension of the planned mode.** **Experiment:** extend the design's expected-twins
table to M = 3·2^j with ctwin's constants, then a GMP run at M = 3·2^6 to see that survivors and twins match
the model.

---

## 3. Every member provable: triplets and quadruplets from two smooth neighbours

**Form.** Choose a and b with 2^a ≈ 3^b, K₀ ≡ −2^(−a) (mod 3^b), K = K₀ + t·3^b, u = 2^a·K. Then
u + 1 = 3^b·L for an integer L, and the four numbers 6u − 1, 6u + 1, 6u + 5, 6u + 7 (a prime quadruplet
pattern) have N ∓ 1 = 6u = 6·2^a·K or N ∓ 1 = 6(u + 1) = 6·3^b·L [proved].

- **Proof:** each member has a known factor of N ∓ 1 of about 6·2^a or 6·3^b, i.e. close to N^(1/2) for small
  t, and at least N^(1/3) as long as t ≤ about 2^a: BLS Theorem 5 (cube root) for the N − 1 members, its
  N + 1 counterpart for the others [cited: Brillhart, Lehmer, Selfridge, Math. Comp. 29 (1975)]. Quadruplets
  found at 12 and 30 digits with 0.36–0.43 of each member's bits known [computed].
- **Why it might matter:** the record quadruplet (10,132 digits, Feb 2019) and record triplet (20,008 digits)
  have their off-pattern members (p + 6, p + 8) proved by Primo; PFGW's N ± 1 runs factor only 0.28–0.42% of
  them [cited: https://t5k.org/primes/page.php?id=126249 and id=126415]. This construction makes every
  member classically provable.
- **Arithmetic — where it fails:** two neighbours cannot both be "small × large prime power" (an S-unit
  equation; finitely many solutions), so K must be about 3^b ≈ N^(1/2): no special form. With N ≡ ±1
  (mod 2^(a+1)) a Montgomery reduction is half free; I expect 1.5 to 3 times the cost of a special-form test
  [estimate].
- **Sieve:** u runs through an arithmetic progression in t, so four residue classes per prime, as cheap as a
  K-sieve [proved].
- **Supply:** t up to any bound below 2^a; ample [proved].
- **The decisive count:** tests per quadruplet grow like (ln N)^4; at 10,000 digits after a deep sieve that is
  of the order of 10^10 tests [estimate, (23,000/60)^4]. A Primo proof of two 10,000–20,000-digit members is
  small beside that, and at sizes where ECPP becomes hopeless (100,000 digits and more) the search itself is
  out of reach. So making the tests 1.5–3 times slower to save the proofs is a loss at every feasible size.
- **Novelty:** the construction was not found in the searches made; record entry 3 on the quadruplet list
  uses a primorial construction, still proved by ECPP [cited: https://t5k.org/top20/page.php?id=55].

**Verdict: not worth it for records; a curiosity** ("a constellation with no elliptic-curve proof"). It also
answers the pair/triple question: a triple or quadruple with every member provable exists, but it costs the
special arithmetic. **Experiment if ever wanted:** time PFGW on a 10,000-digit 6·2^a·K + 1 with K ≈ 3^b
against K·2^m + 1 with 40-bit K (minutes).

---

## 4. The twin partner of 2^(2m) − k·2^m + 1

**Form.** 4^m − k·2^m ± 1 = 2^m(2^m − k) ± 1 [proved]. Both members are K·2^m ± 1 with K = 2^m − k just below
2^m, so both are proved by Proth and LLR as today (K < 2^m) [proved]. **This is not a new form**; it is a corner
of K·2^m ± 1 that normal searches avoid (they use K below 2^50).

- What would be new is the **arithmetic**: squaring modulo X² − kX ± 1 at X = 2^m without zero padding,
  with weights in GF(P²) as planned for P3 and C4. For the +1 member the root has norm 1, for the −1 member
  norm −1; both lie in the 2-power part of GF(P²)^* when P is a Mersenne prime and the discriminant is a
  non-residue, so the L-th roots needed as weights exist only if that root's 2-power order leaves room
  [conjecture; depends on k; to check numerically before any design].
- **Supply and sieve:** for each m only small k qualify (coefficient growth caps k), so a twin needs many m
  and an exponent sieve (P4); `stage2_novel_ideas.md` §3d found that regime loses about 5% at 10,000 digits
  and more above [cited, project note].
- Reducible cases to avoid in any x = y² variant: k = a² ± 2 (k = 3, 6, 7, ...) [proved and computed].

**Verdict: possible only as an arithmetic note for P3/C4; not a new kind of search.** **Experiment:** for
P = 2^61 − 1, list the k ≤ 1,000 for which both roots have 2-power order ≤ 2^61/L at L = 2^16 (seconds).

---

## Ranked shortlist

| rank | form | why | biggest doubt | verdict |
|---|---|---|---|---|
| 1 | Norm(z^(2^k) + ω), z ∈ Z[ω] off the real line | ties Φ6 and GFN on arithmetic and sieve (divisors ≡ 1 mod 6L); about B times more candidates per band at a given length; proof by the curve y² = x³ + D with order Norm(z)^L (45/45 checked) | the elliptic-curve certificate must be verified and accepted; no gain per test | possible, near promising (single primes) |
| 2 | x² − x ± 1, x = b^(2^j·3^c) | same proofs as the planned twins; lengths 3·2^j put record sizes at 100× larger b | still about 0.1 twin expected at record size with 31-bit b; radix-3 on the card | possible (extension of the twin mode) |
| 3 | 6u ± 1, 6u + 5, 6u + 7 with u = 2^a·K, u + 1 = 3^b·L | every member of a triplet or quadruplet provable by BLS, no ECPP | multipliers ≈ N^(1/2): no special arithmetic, and (ln N)^4 tests dwarf any proof cost | not worth it |
| 4 | 2^m(2^m − k) ± 1 with GF(P²) weights | P3's +1 form and its twin partner share N ∓ 1; unpadded squaring | it is K·2^m ± 1; weights may not exist for both members; small-K-many-m sieve loss | possible only as an arithmetic note |

## Considered and dropped

- **Norm(z^L − ω) (cube-root twist):** no divisor congruence (7 | N found at L = 4); real line Φ3(a^(2^k)) is reducible.
- **Other class-number-one fields (Q(√−2), Q(√−7), Q(√−11) ... Q(√−163)):** units ±1 only, so Norm(z^L + 1) has the GFN modulus 2L and the real line gives squares; fixed-base versions are the ASSW framework.
- **Degree-4 CM fields (Z[ζ8], Z[ζ12]) for moduli 8L, 12L:** the Jacobian's Frobenius is a product of two conjugates (a type norm), so its order is not Norm(z)^L; no cheap proof [conjecture].
- **Φ_M(b) with M = 2^a·3^c:** equals Φ6(b^(M/6)), the known family [proved].
- **Φ10, Φ5, Φ14 of b^(2^n):** N − 1 only about one quarter factored; needs the Coppersmith–Howgrave-Graham–Nagaraj lattice method just above N^(1/4) (Math. Comp. 77, 2008), cost unknown at a million digits.
- **x² − kx ± 1, x = b^(2^n), k ≥ 2:** reducible when k = a² ± 2 (k = 3, 6, 7 computed); otherwise (k = 4) irreducible but the +1 member loses the strong sieve: dominated by k = 1.
- **x² + x ± 1, x = b^(2^n):** Φ3(y²) = Φ3(y)Φ6(y), always composite.
- **(2^m − a)(2^m − b) + c:** N − 1 has a factored part only when it reduces to P3 or K·2^m ± 1 [proved].
- **Cyclotomic twins with x = K·2^m:** equal K'·2^m ± 1 with K' ≈ 2^m [proved].
- **Torus forms (N² ± N + 1 or N² + 1 smooth by construction):** need N in a random residue class modulo a smooth number (no special arithmetic) or a Thue equation (finitely many) [conjecture].
- **Lucas, Fibonacci and similar sequences:** no factored N ± 1; probable primes only.
- **Cyclotomic bi-twin chains 2x(x − 1) ± 1:** provable, but no gain over K·2^m bi-twins and a non-monic modulus.
- **Triplet x² − x − 5 with N − 1 = (x − 3)(x + 2):** needs another prime condition, about 400 times more tests.
- **Pairs such as (x² + 1, x² − x + 1) or conjugate Eisenstein norms:** both provable, not a constellation anyone counts.
- **Forms with both N − 1 and N + 1 part-factored:** lowers what each side needs but brings no new fast arithmetic; one half-factored side is already available in the good forms.

## Searches made (10 Dec 2026, standard web search plus pages opened)

1. Abatzoglou Silverberg Sutherland Wong framework, CM primality for families — arXiv:1404.0107 opened (first 100,000 characters), arXiv:1202.3695 seen.
2. Eisenstein integer generalised Fermat norm z^(2^n), y² = x³ + 1 primality — Denomme–Savin and Tsumura (arXiv:0912.2116) found as snippets; nothing on a complex base.
3. Prime norms of (a + bi)^(2^n), Gaussian generalised Fermat searches, genefer complex base — only Gaussian Mersenne norms (https://t5k.org/top20/page.php?id=41) and real a^(2^n) + b^(2^n).
4. Prime Pages generalised unique top 20 — https://t5k.org/top20/page.php?id=44 opened.
5. Largest prime triplet and quadruplet and how proved — https://t5k.org/top20/page.php?id=55, prime pages id=126249, id=126415 opened; Wikipedia "Prime triplet" opened.
6. Triplet or quadruplet construction with all members provable by N ± 1 (mersenneforum, arXiv) — nothing found.
7. ctwin README for the twin family — not found by search (its content known from the project's design document).
8. Coppersmith–Howgrave-Graham–Nagaraj, divisors in residue classes — paper located (Math. Comp. 77 (2008)), not read.
9. PrimeGrid project list — https://www.primegrid.com/ opened: no Eisenstein, Gaussian-norm, or constellation subproject.

Not reached: mersenneforum itself (not fetchable in earlier sessions), the full ASSW paper beyond its first 100,000
characters, the Denomme–Savin paper itself, Ireland–Rosen and Atkin–Morain (statements used from memory and
marked to be checked).
