# New kinds of prime search, round 2: the community lists, sparse moduli and what cannot be proved

Written 10 Dec 2026. Reading and light checks only; nothing here is built or timed. It follows
`new_prime_forms.md` (round 1) and does not repeat it.

**Labels**, as in round 1: **[proved]** (short algebra given or standard), **[cited]** (source named),
**[computed]** (small exact-integer run with Python and gmpy2 for this note, each under a minute, scripts not
kept), **[estimate]** (my arithmetic, not measured), **[conjecture]** (my reasoning, not checked).

**The test every form faces** (from round 1, §0): after a sieve to depth B the chance that a survivor is prime
is about e^γ·ln B / ln N whatever the form. A form wins only by cheaper squaring modulo N, a cheaper and
therefore deeper sieve, supply where others run out, or a proof where others have none. Here the question is
narrower still: **is the proof about the cost of a few probable-prime tests at tens of thousands to millions
of digits?** A proof that needs a helper prime of a quarter of N's size, or ECPP, fails that test.

The short answer, ahead of the detail:

- The forms the communities search that **do** have cheap proofs almost all share one shape: **N = K·b^h ± 1
  where K is about as large as b^h but sparse in base b** (two or three terms). Gaussian and Eisenstein
  Mersenne norms, Carol and Kynea numbers, the large palindromes and many near-repdigits are all of this
  shape, and so are the roof numbers already planned (P3). One arithmetic serves all of them: a padded
  product and a fold in which multiplying by K costs only shifts and additions (section 1).
- The forms with proved records but **no** cheap proof are those whose N ± 1 has algebraic factors of unknown
  factorisation: generalised repunits, Lucas and Fibonacci numbers and their primitive parts, Wagstaff numbers
  and Leyland numbers (section 6). The record proofs there use Konyagin–Pomerance or Coppersmith–Howgrave-Graham
  bounds with helper primes proved by ECPP, or ECPP alone.
- There is no infinite special family where N² + 1 or N² ± N + 1 is part-factored for free (section 5).

---

## 0. The Prime Pages "Top 20" list, every category sorted

Read from https://t5k.org/top20/index.php (51 categories) on 10 Dec 2026 [cited]. "Cheap" means a classical
N − 1 or N + 1 proof (Pocklington, Proth, Brillhart–Lehmer–Selfridge (BLS), Morrison, LLR) with no helper
prime.

| Category (page id) | Cheap proof at large size? | How, or why not | Where it is in this note |
|---|---|---|---|
| Twin, Sophie Germain, Cunningham chains (1, 2, 19, 20), Cullen and Woodall (6, 7), Fermat divisors (8), generalised Fermat (12), generalised unique (44), factorial, primorial (30, 5) | yes | in the program or planned | not repeated |
| Gaussian Mersenne norm (41) | yes | N − 1 = 2^(m+1)·(2^m ± 1); a Proth test | §1.1 |
| Generalised Cullen and Woodall (42, 45) | yes | N ∓ 1 = n·b^n, fully factored | §2 |
| Near-repdigit (15) | mostly | a·10^n ± 1 fully factored; the symmetric ones by N + 1 with a power of 10 of at least a third of N | §1.3, §2 |
| Palindrome (53) | yes for the large ones | N + 1 = 10^h·(…) with 10^h between N^(1/3) and N^(1/2): BLS | §1.3 |
| Generalised Fermat divisors (9, 10, 11, 18, 28, 29), Divides Phi (37) | yes | a prime K·2^m + 1 or K·b^m + 1, then a divisibility check | §4 |
| Generalised repunit (16), repunit (57) | no | N − 1 = b·(b^(n−1) − 1)/(b − 1): cyclotomic pieces of unknown factorisation; records use KP with ECPP helpers | §6 |
| Fibonacci, Lucas, generalised Lucas, Lehmer numbers, their primitive parts, cofactors, Aurifeuillian parts (39, 48, 23, 47, 40, 24, 43, 68, 64, 65, 21) | no | N ± 1 split into two unfactored halves; records by ECPP or CHG with helpers | §6 |
| Wagstaff (67) | no | ECPP only, up to 42,469 digits; the large ones are probable primes | §6 |
| Mersenne (4), Mersenne cofactor (49) | yes / no | Lucas–Lehmer; cofactors need ECPP | out of scope (P6) |
| Triplet, quadruplet, quintuplet, sextuplet (61, 55, 56, 70) | no | one member classical, the others ECPP | round 1 §3 |
| Arithmetic progressions, consecutive primes in AP (14, 13) | not a large-prime search | the primes are about 20 to a few thousand digits | §7 |
| Elliptic curve primality proof (27), unique (62), irregular, Euler irregular (26, 25), partitions (54), largest known (3) | not a form | — | — |

Not on the list as a category, though searched by communities: Carol and Kynea numbers, Leyland numbers,
Williams numbers, Eisenstein Mersenne norms (filed as "generalised unique" or by comment), Thabit numbers
(3·2^n − 1, already K·2^m − 1).

---

## 1. One shape behind many lists: K·b^h ± 1 with a large sparse K

### 1.0 The common shape

Write the form as N = K·b^h + δ, δ = ±1, where K is not small (it has about as many digits as b^h, or more)
but is a sum of two or three signed powers of b. Then:

- **Proof.** N − δ = K·b^h with the factored part F = b^h (and any known factor of K). If F² > N, Pocklington
  (δ = +1) or Morrison (δ = −1) proves N with one exponentiation of the size of N [cited: Brillhart, Lehmer,
  Selfridge, Math. Comp. 29 (1975), https://www.ams.org/journals/mcom/1975-29-130/S0025-5718-1975-0384673-1/].
  If only N^(1/3) < F ≤ N^(1/2), BLS Theorems 5 and 19 still prove it with a short extra check on the
  quotient [cited, same paper; statement used as recalled]. Base 2: the Proth test and LLR, exactly as the
  program runs them now.
- **Arithmetic.** gwnum's fast special-form reduction needs a small K; with a large K, PFGW falls back to a
  slower general reduction [cited for the fall-back as reported in the prime pages below; the size of the
  penalty is not published there]. A program that already multiplies with a padded product and then folds
  (the program's card path does: `stage2_novel_ideas.md`, C2 and T45) can handle a sparse K at nearly the
  cost of a small one: the fold modulo N = K·b^h + δ needs a multiplication by K, and a sparse K makes that
  a few shifted additions, linear work next to the transform [estimate; the program's fold has not been read
  for this note and may need changing].
- **Sieve.** Depends on the family; see each part.
- **Supply.** The weak point of the base-2 families: one or two candidates per exponent.

So the five families below are **one kind of search** in the program, with K given by a small formula.

### 1.1 Gaussian Mersenne norms: N = 2^p ± 2^((p+1)/2) + 1, p prime

- **Definition.** The norm of (1 ± i)^p − 1; one sign for each p gives a candidate [cited:
  https://t5k.org/top20/page.php?id=41].
- **Proof.** With m = (p − 1)/2, N − 1 = 2^(m+1)·(2^m ± 1), so N is a Proth number with K = 2^m ± 1 < 2^(m+1)
  [proved]. **Checked:** every prime of this form with p < 2,400 (24 primes, p = 3 … 1,367, matching the
  published list) passes a Proth test with the first base of Jacobi symbol −1 [computed, 24 of 24].
- **Arithmetic: a second route.** The two signs are the Aurifeuillian halves of 4^p + 1:
  (2^p + 2^(m+1) + 1)(2^p − 2^(m+1) + 1) = 2^(2p) + 1 [proved; checked for all p < 2,400, computed]. So a
  test may run modulo 2^(2p) + 1, a Fermat-type modulus that every fast transform handles with no special
  weights, and reduce modulo N once at the end. That costs about twice a special-form test of N's size
  [estimate]; the sparse fold of 1.0 should cost about the same as the program's K·2^m tests.
- **The exponent chain is checkable.** (N − 1)/2 = 2^m·(2^m ± 1): a^(2^m ± 1) is a squaring chain and one
  multiplication, then m more squarings. The Gerbicz check covers all of it, as for Proth numbers [proved].
- **Sieve.** Every prime factor q of 4^p + 1 has 2 of order 4p (or q = 5), so **q ≡ 1 (mod 4p)**; 5 always
  divides one of the two signs, which is why each p gives one candidate [proved: 4^p ≡ 4 (mod 5) for odd p].
  **Checked:** all 40 prime factors below 10^6 of the 32 norms with p from 53 to 139: no exception [computed].
  Trial factoring is therefore Mersenne-like: candidates q = 4kp + 1 only, cheap and very deep.
- **Supply and yield.** One candidate per prime p, like Mersenne numbers. The Mersenne heuristic gives about
  e^γ ≈ 1.8 primes per doubling of p [estimate]; it predicts about 42 with p below 15.3 million and 41 are
  known, the last at p = 15,317,227 (4,610,945 digits, Jul 2020) [cited:
  https://t5k.org/primes/page.php?id=131043, via a search summary]. The next doubling means of the order of
  10^5 to 10^6 tests of 4.6 to 9.2 million digits [estimate]: a project, not one PC. The "41?" on the list
  says the range below is not fully double-checked [cited, same page].
- **Existing software.** The 4.6-million-digit record was proved by PFGW, N − 1 BLS, in about 8.7 days
  [cited, as above]. No dedicated program with this form's own arithmetic was found.
- **Records and archive:** its own Prime Pages category (id 41).
- **Verdict: add soon, as the first sparse-K member.** The proof is the program's Proth test; the arithmetic
  is either the existing Fermat-type path at double length or a fold by a sparse K. **Biggest doubt:** supply.
  Each find at record sizes is a Mersenne-scale effort; the useful work for others is completing and
  double-checking the ranges.

### 1.2 Carol and Kynea numbers: N = (2^n ∓ 1)² − 2, and base b

- **Definition.** Carol (2^n − 1)² − 2, Kynea (2^n + 1)² − 2; generalised to (b^n ∓ 1)² − 2 on Prime-Wiki
  [cited: search results pointing to https://rieselprime.de/ziki/Carol-Kynea_prime_928 and related pages; the
  main page returned an error].
- **They are norms from Z[√2]:** (x ± 1)² − 2 = Norm(x ± 1 + √2) [proved]. This is the useful content of the
  "forms over Z[√2]" question: a real quadratic field has no curves with complex multiplication, so the proof
  is the plain N + 1 one, and here it is half-factored.
- **Proof.** N + 1 = (x ± 1)² − 1 = x·(x ± 2) = 2^(n+1)·(2^(n−1) ± 1) at x = 2^n, so F = 2^(n+1) and F² > N:
  Morrison's N + 1 test (LLR in its Riesel form, K = 2^(n−1) ± 1) [proved]. **Checked:** all 25 Carol primes
  and 25 Kynea primes with n < 800 proved by a Lucas sequence test with U_(N+1) ≡ 0 and
  gcd(U_((N+1)/2), N) = 1 [computed, 50 of 50; one case (Carol, n = 25) needed a negative Q, a reminder that
  the parameter search in code must allow it]. Base 10: the five primes (10^n ± 1)² − 2 with n < 300 proved the
  same way with F = 10^n = 2^n·5^n [computed].
- **Arithmetic.** N = 4^n ± 2^(n+1) − 1, a three-term modulus in base 2 (the sparse fold of 1.0). There is no
  small multiple of single-term shape, because −1 ± √2 is a unit of infinite order [proved: otherwise a power
  of it would be a root of unity times a power of 2]. The double-length trick of 1.1 does not exist here.
- **Sieve.** For a fixed prime q with 2 a square modulo q (q ≡ ±1 mod 8), the n with q | N are those with
  2^n ≡ −1 ± √2 (mod q): a discrete logarithm per q, then one or two arithmetic progressions in n. This is
  the CKSieve approach [cited: CKSieve named in the record report, Wikipedia "Kynea number" via
  https://handwiki.org/wiki/Kynea_number]. A sieve over n, as for P4.
- **Supply.** One Carol and one Kynea per n (n need not be prime); my small counts give about 2.5 primes per
  doubling of n for each sign below n = 800 [computed counts, extrapolation an estimate].
- **Existing.** Largest known Kynea prime: n = 852,770, 513,419 digits (Jul 2019), found with CKSieve and
  PFGW [cited, as above]. Not archived as a category; such primes enter the general list.
- **Verdict: add later, with 1.1.** Same arithmetic and proof machinery; no category; the community is small.
  **Biggest doubt:** whether anyone wants it beyond completeness.

### 1.3 Palindromes and symmetric near-repdigits in base 10

- **Definition.** The large ones are N = 10^n − c·10^h − 1 with c a palindromic block of w digits and
  n = 2h + w, or three-term variants. Rank 1: 10^2718281 − 5·10^1631138 − 5·10^1087142 − 1 (2,718,281 digits,
  Aug 2024); rank 4: 10^1888529 − 10^944264 − 1 (1,888,529 digits) [cited:
  https://t5k.org/top20/page.php?id=53, exponents read from flattened text and checked against the digit
  counts].
- **Proof.** N + 1 = 10^h·(10^(n−h) − c) [proved]. For rank 4, F = 9·10^944264 and F² > N; for rank 1 the power
  of 10 is 10^1087142, 40% of N's digits, so BLS's cube-root theorems are needed [proved by counting digits].
  How each record was in fact proved is not stated on the list page.
- **Arithmetic.** Base 10 with a sparse modulus. A padded product works in any digit base 10^d; the fold is
  in base 10. The program today only has base 2; this is new code (carries in base 10^d).
- **Sieve.** For fixed n and h, varying c: q | N iff c ≡ (10^n − 1)·10^(−h) (mod q), one class per q, as cheap
  as a K-sieve [proved]. Palindromic c are not an arithmetic progression, so the sieve walks a list.
- **Supply: the best of section 1.** At one size there are about 10^(w/2) palindromic c of w digits; the
  records at 1,234,567 digits use 11- to 13-digit c [cited, same page]. That is K·2^m-like supply.
- **Existing.** One prover holds almost all the top places (code p423 on the list). Software not stated.
- **Verdict: add later.** Plenty of supply and a category of its own, but base-10 arithmetic is a new build.
  **Biggest doubt:** base-10 transforms on the card (the whole-number primes need 10^d-digit carries).

### 1.4 Eisenstein Mersenne norms: N = 3^p ± 3^((p+1)/2) + 1, p prime

- **Definition.** The norm of (1 − ω)^p − 1; the sign is fixed by p (Legendre symbol (3/p)) [cited:
  https://oeis.org/A066408 via a search summary; Berrizbeitia and Iskra, "Gaussian Mersenne and Eisenstein
  Mersenne primes", Math. Comp. 79 (2010), https://www.ams.org/journals/mcom/2010-79-271/S0025-5718-10-02324-0,
  seen only as a search result].
- **Proof.** With h = (p + 1)/2, N − 1 = 3^h·(3^(h−1) ± 1) and 3^(2h) > N: Pocklington with base-3 factored
  part [proved]. **Checked:** all 17 primes with p < 1,200 (matching the published exponents) proved by
  a^(N−1) ≡ 1 and gcd(a^((N−1)/3) − 1, N) = 1 [computed, 17 of 17].
- **Arithmetic.** The two signs are the Aurifeuillian halves of Φ6(3^p) = 3^(2p) − 3^p + 1 [proved by
  multiplying out; checked for p < 1,200, computed]. So the cyclotomic mode's modulus x² − x + 1 at
  x = 3^p is a double-length route, but in base 3 with an odd prime exponent, which neither the planned
  power-of-two transforms nor the whole-number card path fit; the sparse fold in base 3 is the other route.
- **Sieve.** Prime factors q ≡ 1 (mod 6p), apart from 7, which always divides the other sign [proved:
  Φ6(3^p) = Φ6(3)·Φ_(6p)(3) for p > 3 and Φ6(3) = 7]. **Checked:** 29 factors below 10^6 of 26 norms with
  p from 41 to 97, no exception [computed].
- **Existing.** 3^6608603 − 3^3304302 + 1 (3,153,105 digits, Jun 2023), proved by PFGW, N − 1 BLS at 50%
  factored, about 37.7 days of run time; the N + 1 attempt hit round-off errors [cited:
  https://t5k.org/primes/page.php?id=136214]. A sieve program exists (EMsieve,
  https://sourceforge.net/projects/emsieve/files, seen as a search result).
- **Verdict: add later.** Cheap proof, strong sieve, and the published run time suggests a large gain from a
  proper base-3 arithmetic; but base 3 is new code. **Biggest doubt:** Mersenne-like supply, as in 1.1.

### 1.5 The roof numbers (P3) belong here

2^(2m) − k·2^m + 1 = (2^m − k)·2^m + 1 is a sparse K with K = 2^m − k [proved]; round 1 §4 noted the same for its
twin partner. So P3, 1.1 and 1.2 can share one design: the planned GF(P²)-weighted transform where it exists,
otherwise the padded product with a sparse fold.

---

## 2. K·b^n ± 1 for other bases b

Covers generalised Cullen and Woodall n·b^n ± 1, Williams (b − 1)·b^n ± 1, near-repdigits a·10^n ± 1, and the
Sierpinski and Riesel conjectures in other bases.

- **Proof.** N ∓ 1 = K·b^n fully factored once K and b are: Pocklington or Proth-type for +1, Morrison or LLR
  for −1 [proved]. **Checked:** the primes 8·10^n − 1 with n < 400 (n = 1, 4, 5, 8, 10, 25, 49, 76, 128, 175,
  238) found [computed; the proof is the N + 1 case of 1.2's check].
- **Arithmetic.** A weighted transform in base b: digit j carries b^(⌈jn/L⌉ − jn/L) as a weight, the Crandall–
  Fagin idea with base b. In floating point this is what gwnum does. In whole numbers the weights are L-th
  roots of b; over the squared field of a Mersenne prime every element of the base field has all power-of-two
  roots, so the C4 argument in `prior_work.md` extends from 2 and K to any b [proved: the same argument;
  not checked numerically for b ≠ 2].
- **Sieve.** For fixed K and b over n: baby-step giant-step discrete logarithms (srsieve and its successors);
  for Cullen/Woodall a special sieve because K = n changes with n.
- **Existing.** Very well covered on processors: PrimeGrid's Generalised Cullen/Woodall search with PRST
  (record 4052186·69^4052186 + 1, 7,451,366 digits, Apr 2025, a test of about ten hours) [cited:
  https://t5k.org/top20/page.php?id=42 and a PrimeGrid news summary]; LLR2, PFGW; the Sierpinski and Riesel
  base conjectures. Near-repdigit record 8·10^5112847 − 1 (5,112,848 digits, Jan 2024) [cited:
  https://t5k.org/top20/page.php?id=15]. **A card program for k·b^n ± 1 with b ≠ 2 was not found** (genefer
  does b^(2^n) + 1 only; proth20 does k·2^n + 1 only) [cited: search, not found].
- **Verdict: add later.** The proof is already the program's; the novelty would be the card. **Biggest
  doubt:** a crowded field with mature processor software and a large project; the card's gain over PRST at
  these sizes is unmeasured.

---

## 3. Pairs mixing two provable forms

- **Generalised Fermat Cunningham pairs.** p = b^(2^n) + 1 and 2p − 1 = 2·b^(2^n) + 1 (second kind), or
  2p + 1 = 2·b^(2^n) + 3 (first kind). The partner of the second kind has N − 1 = 2·b^(2^n), fully factored;
  that of the first kind has N − 1 = 2p with p just proved [proved]. Arithmetic: the partner is k·b^N + 1 with
  k = 2, which the weighted transform of §2 handles. **But** only the generalised Fermat member has the strong
  sieve; the partner's divisors are unrestricted, so the pair behaves like a K·2^m chain with a slightly
  better first member [estimate]. Nothing gained over the Cunningham chains already in the program except
  base-b supply at the generalised Fermat sizes. **Add later**, as an option of P2, if at all.
- **p = K·2^m + 1 with (p − 1)/2 conditions:** (p − 1)/2 = K·2^(m−1) is not prime; nothing there [proved].
- **Gaussian Mersenne norm with its Aurifeuillian partner:** one of the two is always divisible by 5 [proved,
  1.1]. The Eisenstein pair always has 7 [proved, 1.4]. No pairs inside these families.
- **Carol with Kynea at the same n:** they differ by 2^(n+2); both provable, but nobody counts such a pair,
  and both prime at once is (ln N)^−2-rare with one candidate pair per n. Not worth it.

---

## 4. Fermat and generalised Fermat divisors: an add-on, not a kind

A prime p = K·2^m + 1 with small K divides F_j = 2^(2^j) + 1 for some j ≤ m − 2 if 2^(2^j) ≡ −1 (mod p); one
chain of m squarings of 2 modulo p settles every j at once, about one more test [proved]. The same chain on
bases 3, 5, 6, 10, 12 checks generalised Fermat divisors. The Prime Pages keep categories for these
(ids 8, 9, 10, 11, 18, 28, 29); the top Fermat divisor is 7·2^18233956 + 1 [cited:
https://t5k.org/top20/page.php?id=8]. Proth.exe had this check [cited, same page]; PrimeGrid runs a "DIV"
search [cited: search summary]. "Divides Phi" (id 37) is a related list whose definition on the page reads
"Description to be added" [cited].

**Verdict: add soon, as an option of the proth kind** for small K (only K below about 2^20 has a real chance):
cheap, and a find is archivable. **Doubt:** odds; a small-K range at a size is shared with PrimeGrid.

---

## 5. Making N² + 1 or N² ± N + 1 part-factored for free: no

The question was whether some special family has a large known factor of N² + 1 or N² ± N + 1, so that
cyclotomy-style theorems (Lenstra; Konyagin and Pomerance; BLS's combined theorems) prove N cheaply.

- **Polynomial families in a power X = b^h fail.** If f(X)² + 1 were divisible by a power of X as polynomials,
  then f(0)² = −1, impossible over the integers; likewise f(0)² ± f(0) + 1 = 0 has no integer root [proved].
  So no family N = f(b^h) gets a factor b^h of N² + 1 or N² ± N + 1 from algebra.
- **A large prime-power factor q^k** means N lies in a fixed residue class modulo q^k (a q-adic square or
  cube root of unity), so N has no special shape and needs a general reduction [proved].
- **A full factorisation from a complex power** (N + i = unit·z^L) is a Thue equation with finitely many
  solutions, as round 1 said [proved there in outline].
- **Where the theorems are actually used:** the record generalised repunit (124750^27751 − 1)/124749
  (141,416 digits) was proved by "KP proof, with N − 1 factored to 32%", with helper primes of 36,661 and
  7,299 digits proved by CM-ECPP [cited: https://t5k.org/primes/page.php?id=138575]; primV(111534, 1, 27000)
  (72,683 digits) by a "CHG proof at … 26.29% factorization" with a 9,692-digit helper proved by BLS [cited:
  https://t5k.org/primes/page.php?id=116319]. The helper of a quarter of N's size is the cost; at a million
  digits that helper is a 250,000-digit prime with no cheap proof of its own.

**Verdict: not worth it.** The theorems lower the bar from one half to about a quarter or a third, but the
forms that reach a quarter for free get there through cyclotomic factors whose own factorisation is the
expensive part.

---

## 6. Searched by the communities, but no cheap proof

| Form | Why no cheap proof | Largest proved (and how) | Verdict |
|---|---|---|---|
| Generalised repunits (b^n − 1)/(b − 1) | N − 1 = b·(b^(n−1) − 1)/(b − 1); the cyclotomic pieces must be factored or proved prime | 141,416 digits, KP with ECPP helpers (§5) | not worth it |
| Fibonacci, Lucas, generalised Lucas and Lehmer numbers and primitive parts | e.g. F_(4k+1) − 1 = F_(2k)·L_(2k+1): N ± 1 splits into two halves of unknown factorisation [proved, checked for k = 1, 2 by hand] | Fibonacci F_201107, 42,029 digits, ECPP (Sep 2023) [cited: https://t5k.org/top20/page.php?id=39]; primV, 72,683 digits by CHG (§5) | not worth it |
| Iterated x² − 2, i.e. V_(2^n)(P, 1) (a Lucas-sequence analogue of b^(2^n) + 1) | N + 1 = (V_(n−1) − 1)(V_(n−1) + 1) and V_k + 1 = (V_(k−1) − 1)(V_(k−1) + 1) [proved; computed for P = 7, six levels], so N + 1 is a product of pieces y² − 3 of sizes N^(1/4), N^(1/8), …, none factored | — | not worth it |
| Wagstaff (2^p + 1)/3 | N − 1 = 2(2^(p−1) − 1)/3: Mersenne-like pieces of unknown factorisation | 42,469 digits, ECPP (Oct 2025); the largest known are probable primes, p = 13,372,531 [cited: https://t5k.org/top20/page.php?id=67] | no proof at size: say so, not worth it |
| Leyland x^y + y^x | no algebraic factor of N ± 1 | 73,269 digits by ECPP (Feb 2023) [cited: https://en.wikipedia.org/wiki/Leyland_number, via search summary] | not worth it |
| Mersenne cofactors, Fibonacci and Lucas cofactors | as above | ECPP | not worth it |

---

## 7. Other directions on the brief, briefly

- **Z[√−2] and Z[(1 + √−7)/2] with CM curves.** Norm(z^L + 1) with units ±1 is row G4 of the roadmap and the
  dropped "other class-number-one fields" of round 1; the fixed-base versions are the framework of Abatzoglou,
  Silverberg, Sutherland and Wong (round 1 §1.5). Nothing to add.
- **Z[√2]:** see 1.2: its norms of x ± 1 + √2 at x = 2^n are the Carol and Kynea numbers, proved by N + 1.
- **Arithmetic progressions (AP-k, CPAP), quintuplets, sextuplets:** the record primes are small (an AP of 27
  primes has terms of about 20 to 30 digits) [cited for AP27 being a PrimeGrid search: search summary]. Not a
  large-prime kind.
- **Wieferich and Wall–Sun–Sun searches:** searches for special small primes, not large ones. Out of scope.
- **Generalised unique and "unique" primes:** archived by period length; the large ones are Φ_n(b) values,
  of which Φ6 and Φ_(3·2^n) are already planned.

---

## Ranked shortlist

| rank | form | proof | biggest doubt | verdict |
|---|---|---|---|---|
| 1 | Gaussian Mersenne norms 2^p ± 2^((p+1)/2) + 1 | Proth test, N − 1 = 2^(m+1)(2^m ± 1); 24 of 24 checked; divisors ≡ 1 mod 4p | Mersenne-like supply: one candidate per prime p | add soon (first sparse-K member) |
| 2 | Fermat and generalised Fermat divisor check on proth finds | one extra squaring chain | odds are low; overlaps PrimeGrid | add soon (option, not a kind) |
| 3 | Palindromes 10^n − c·10^h − 1 | N + 1 = 10^h(…), BLS at 1/3 to 1/2 | base-10 arithmetic is new code | add later |
| 4 | Eisenstein Mersenne norms 3^p ± 3^((p+1)/2) + 1 | Pocklington base 3, half factored; 17 of 17 checked; divisors ≡ 1 mod 6p | base-3 arithmetic; supply | add later |
| 5 | Carol and Kynea (b^n ∓ 1)² − 2 | Morrison N + 1 = b^n(b^n ± 2); 50 of 50 checked (base 2) | small interest; no category | add later, with 1 |
| 6 | K·b^n ± 1, b ≠ 2 (generalised Cullen/Woodall, Williams, near-repdigits) | N ∓ 1 fully factored | mature processor software and a large project; card gain unmeasured | add later |

**The one design point that follows:** ranks 1, 3, 4 and 5 and the planned roof numbers (P3) are all
K·b^h ± 1 with a large sparse K. Build one "sparse K" path (a padded product and a fold by shifts) and they
come nearly together; base 2 first.

**Cheapest experiment that settles rank 1:** a GMP prototype of the Proth test modulo 2^(2p) + 1 against one
modulo N at p near 10^4, to see the factor two; then read the program's fold to see whether a sparse K fits.

## Dropped, with the reason

Generalised repunits, Lucas-sequence numbers and primitive parts, iterated x² − 2, Wagstaff, Leyland, Mersenne
and other cofactors (no factored N ± 1; records need ECPP or helpers of a quarter of N's size); N² + 1 and
N² ± N + 1 constructions (no free factor, §5); pairs inside the norm families (5 or 7 always divides one);
Carol–Kynea pairs (nobody counts them); AP and CPAP, Wieferich (not large-prime searches).

## Searches made and what could not be read (10 Dec 2026)

Opened: Prime Pages top-20 index (https://t5k.org/top20/index.php) and category pages 8, 15, 16, 37, 39, 41,
42, 43, 45, 53, 67; prime pages 116319, 136214, 138575; search-result summaries on Gaussian Mersenne norms,
Eisenstein Mersenne norms, Carol and Kynea, Leyland records, PrimeGrid subprojects, card programs for k·b^n ± 1.

Not read: the Prime-Wiki Carol–Kynea main page (server error 503); PrimeGrid's project page (404; its list was
pieced together from search summaries, https://en.wikipedia.org/wiki/PrimeGrid and
https://rieselprime.de/ziki/PrimeGrid); mersenneforum itself (not attempted, as in round 1); the Berrizbeitia–
Iskra paper, the BLS and Morrison papers, the KP and CHG papers (statements used as recalled); the definition
of "Divides Phi" (not given on its page); how the palindrome and generalised Cullen records were proved in
detail; whether a project has completed the Gaussian Mersenne norm range below 15.3 million.
