# A second kind of search in `kt`: cyclotomic twins b^(2^n) − b^(2^(n−1)) ± 1 (design)

Date: 10 Dec 2026. Status: **draft for the author's approval; nothing of it is built.** The author decided on
8 Dec 2026 that this mode is added, that every kind of search runs on a processor alone and, where there is
one, on a graphics card, and that every kind of search is one choice behind one interface. Everything else in
this document is my proposal. The points that need the author's decision are listed at the end, with the
things I could not check.

How claims are marked: a source is named where a claim comes from one; "my reasoning" marks arithmetic or
mathematics of my own that no source states; "not known" or "not checked" is said where that is the case.

## 1. What and why

`kt` searches for twin primes K·2^m ± 1. This design adds a second kind of number, the pair

    N₊ = b^(2^n) − b^(2^(n−1)) + 1   and   N₋ = b^(2^n) − b^(2^(n−1)) − 1,

with n fixed and b varying. Eleven of the twenty largest known twins have this form, all found in 2024 with
Yves Gallot's program Cyclo from the public `ctwin` repository (`research/stage2_speedups.md` Sections 10 and
12; Prime Pages top-20 twin list, https://t5k.org/top20/page.php?id=1).

Why it is worth a mode:

- **Faster tests per number on a card.** T46 ran Cyclo on this PC's card: 3.0 tests per second at n = 13
  (240,561 bits) and 0.94 at n = 14 (481,122 bits), 2.5 and 4.6 times (about 3.1 with plain scaling) our card
  trial's test of K·2^m − 1 of the same size in bits. The gain comes from 2.7 times fewer transform words at the
  same cost per word (TESTS.md, T46).
- **What `kt` would add that no single program offers today** (`stage2_speedups.md` Section 12): the test of
  the −1 member, proofs of both members with certificates, error checks on every fast path, a processor path
  and a card path in one program, and a resumable record. ctwin tests only the +1 member and leaves the rest
  to other programs.
- **A first second kind.** The author wants more kinds later (single primes of several sorts: roadmap rows P1
  and P2). This mode is the occasion to define what a kind of search is in the code, so that later kinds plug
  in rather than branch through the hunt.

## 2. Goals, non-goals, anti-goals

### Goals

1. A hunt over b at a fixed n finds and proves cyclotomic twins, with the same guarantees as today's hunts:
   every "prime" in a record is proved with a certificate that `kt` re-checks with plain GMP arithmetic, and
   every probable prime that is not proved is labelled as such.
2. Both back ends: a processor path that needs no card, and a card path. The same seed gives the same record
   on either.
3. On this card, the test of the +1 member at least as fast as Cyclo's bar from T46 (3.0 tests/s at n = 13,
   0.94 at n = 14), with the error check included.
4. One interface for kinds of search: the hunt, the command line and the later window front end and
   installer see a kind as one choice; K·2^m ± 1 becomes the first kind behind it with no change in what it
   computes or writes.
5. An independent program (PFGW) can re-prove every twin from what the record and the certificate hold.

### Non-goals (not in this build)

- A sieve on the card (the processor sieves, as for K·2^m ± 1; a card sieve is a later, measured addition).
- b of more than 31 bits (see 3.3: this caps the useful sizes; widening it is a separate decision).
- Generalised Fermat numbers b^(2^n) + 1 and single primes (rows P1, P2): later kinds; the interface must
  allow them, they are not built.
- Proofs on the card, and proofs under fast checked arithmetic (idea S8). Proofs use GMP on the processor.
- Several cards, or processor and card testing at the same time.

### Anti-goals (what would make it a failure even if it runs)

- A composite reported as prime, or a twin missed, because fast arithmetic went wrong and nothing noticed.
- Any change to a K·2^m ± 1 hunt: its records, certificates, part-batch files or rates. Old records must
  resume as before.
- A mode that only works on the card, or a processor path so slow that it exists only on paper (see open
  question 2).
- Code taken from ctwin or genefer. Their licence (MIT) would allow it with notice, but a result of `kt` must
  be `kt`'s own, and the author asked for no copying. They are read for facts and run as yardsticks.
- Claims of speed not measured on this PC against the yardsticks.

## 3. The mathematics

Notation used throughout: n ≥ 2 the level, b ≥ 2 the base, x = b^(2^(n−1)), so N₊ = x² − x + 1 and
N₋ = x² − x − 1 = N₊ − 2. "The +1 member" is N₊ and "the −1 member" is N₋. (n here is the exponent level,
not the range length n of `search.rs`.)

### 3.1 Which number is which, and what factors

- **N₊ is a cyclotomic value.** x² − x + 1 = Φ₆(x), and Φ₆(X^(2^(n−1))) = Φ_(3·2^n)(X) for n ≥ 1, so
  N₊ = Φ_(3·2^n)(b), a polynomial of degree φ(3·2^n) = 2^n in b. It is the primitive part of
  x³ + 1 = (x + 1)(x² − x + 1). PFGW writes it as `Phi(3,-x)`, since Φ₃(−x) = x² − x + 1 (Prime Pages entry
  for 504983334^8192 − 504983334^4096 + 1, https://t5k.org/primes/page.php?id=136850).
- **Its prime factors are restricted.** Every prime p dividing Φ_M(b) either divides M or is ≡ 1 (mod M)
  (standard property of cyclotomic values). Here M = 3·2^n; N₊ is odd, and for n ≥ 2 it is never divisible
  by 3 (x is a square, so x ≡ 0 or 1 mod 3 and x² − x + 1 ≡ 1). So **every prime factor of N₊ is
  ≡ 1 (mod 3·2^n)**, and N₊ has no factor below 3·2^n + 1 (24,577 at n = 13). My reasoning for the n ≥ 2
  detail; the property itself is standard and is what `stage2_novel_ideas.md` §1b records.
- **N₋ is not cyclotomic and does not factor algebraically.** x² − x − 1 has discriminant 5 and is
  irreducible. As a polynomial in b, f(X) = X^(2^n) − X^(2^(n−1)) − 1 is also irreducible over the rationals
  (my reasoning: over Q(√5) it splits as (Y − φ)(Y − φ') with Y = X^(2^(n−1)) and φ = (1 + √5)/2; φ has norm
  −1, so it is not a square there and not of the form −4c⁴, and by Capelli's theorem X^(2^(n−1)) − φ is
  irreducible over Q(√5), which gives degree 2^n over Q). Its prime factors carry no congruence of the strong
  kind above. For n ≥ 2 neither 3 nor 5 divides N₋ (x is a square, so x ≡ 0, 1 (mod 3) and x ≡ 0, 1, 4
  (mod 5); x² − x − 1 is then never 0) — my reasoning.
- **What both share.** N₊ − 1 = N₋ + 1 = x² − x = x·(x − 1), and
  x − 1 = (b − 1)(b + 1)(b² + 1)(b⁴ + 1)···(b^(2^(n−2)) + 1). So b and b − 1 (each below 2^31) are fully
  factored at once, and that is what both proofs use (3.7).
- **b that must be skipped** (my reasoning, to be confirmed by the fixed cases): if b = c^q with q an odd
  prime ≥ 5, then Φ_M(c^q) = Φ_(qM)(c)·Φ_M(c), so N₊ factors algebraically. Below 2·10⁹ there are fewer than
  a hundred such b. q = 3 divides M and gives no factorisation; even powers give none either.

### 3.2 Size

Decimal digits of either member: ⌊2^n·log₁₀ b + log₁₀(1 − 1/x ± 1/x²)⌋ + 1, which equals ⌊2^n·log₁₀ b⌋ + 1
except in rare edge cases that the size code must handle exactly (with GMP, as `family.rs` does).

| n | words (2^n) | digits at b = 10⁶ | digits at b = 2·10⁹ (top of 31 bits) |
|---|---|---|---|
| 12 | 4,096 | 24,576 | about 38,100 |
| 13 | 8,192 | 49,152 | about 76,200 |
| 14 | 16,384 | 98,304 | about 152,400 |
| 15 | 32,768 | 196,608 | about 304,800 |
| 16 | 65,536 | 393,216 | about 609,600 |

Checks against known twins: 504983334 at n = 13 gives 8,192·8.7033 = 71,298 digits; 669821552 at n = 14
gives 144,605 digits, as the Prime Pages list them (`stage2_novel_ideas.md` §1b).

**The size rule** for a hunt: the user gives either (n, b range) or a target digit count; for a target, the
smallest n whose 31-bit top reaches it, and the b window whose digits are the target. Within one n, digits
grow with log b, so a window of b gives a band of sizes, not one size; the record states the band.

### 3.3 How many twins there are, against K·2^m ± 1 at the same size

**The model.** ctwin's tools use survivors = e^(−2γ)·C₊·C₋·Δb / (ln P₊·ln P₋) after sieving the +1 member to
P₊ and the −1 member to P₋, with C₊ ≈ 14.66 and C₋ ≈ 4.65 at n = 14 (`stage2_speedups.md` Section 12; these
constants were read from ctwin's `tools/ctools.cpp` by an earlier reader and are not checked by me). With
probability e^γ·ln P / ln N for a sieved member to be prime, twins per b ≈ C₊C₋ / (ln N)².

**At equal size and equal sieve depth the two forms need the same number of tests per twin** (my algebra):
for b, tests of the first member per twin = survivors / twins = (ln N)² / (e^(2γ)·ln P₊·ln P₋); for odd K,
`search.rs` uses E(B) = (ln N / (e^γ·ln B))², the same expression with P₊ = P₋ = B. The large constant
C₊C₋ ≈ 68 against 4Π₂ ≈ 2.64 for odd K only says that small primes cannot divide these numbers; sieving
removes the same share in the other form.

**Where the form gains:**

- **Deeper sieving of the +1 member is cheap** (3.4), so P₊ can be larger. With P₊ = 10¹⁷ and P₋ = 10¹⁴
  against a K·2^m sieve to 2^40 (the cap of `kt`'s present plan) that is about 1.6 times fewer tests; against
  a K·2^m sieve to 10¹⁵ about 1.06 times (my arithmetic). What depths ctwin users reached is not known:
  ctwin's defaults are about 3·10⁸·2^n (+) and 10¹⁰ (−), and its factor files reach 10¹⁵ (+) and 10¹² (−).
- **Faster tests** (T46: 2.5 to 4.6 times on this card at equal bits). On the processor this is not
  established (3.5).

**Where the form is short: the supply of b.** With b below 2^31 (one transform word per base-b digit; see
3.5), the whole range of b holds few twins at large n (my arithmetic from the model above; C₊ at n ≥ 15 is my
guess of about 15 to 17):

| n | expected twins over all b up to 2·10⁹ | tests of N₊ per twin (sieve to 10¹⁷ / 10¹⁴) | card time per twin at Cyclo's rate |
|---|---|---|---|
| 13 | about 4 | about 7·10⁶ | about 27 days (T46) |
| 14 | about 1 | about 2.8·10⁷ | about 345 days (T46) |
| 15 | about 0.3 | about 10⁸ | not measured |
| 16 | about 0.08 | about 4·10⁸ | not measured |

So **with 31-bit b the mode serves about 25,000 to 150,000 digits (n = 12 to 14), and n = 15 only as a long
shot; it does not reach the 388,342-digit record size or 500,000 digits in any useful way.** At those sizes
K·2^m ± 1 on the card stays the road. Wider b (two words per digit, or more primes) would lift the cap; that
is a later decision (open question 4).

### 3.4 Sieving both members

The candidates are the b in a window [b_lo, b_hi) at fixed n; one bit per b, as one bit per K today.

- **+1 member.** Only primes p = 3·2^n·k + 1 can divide N₊. For each such p, take a primitive root g, put
  ω = g^((p−1)/(3·2^n)); then p | N₊ exactly when b ≡ ω^j (mod p) for one of the 2^n exponents j < 3·2^n
  prime to 6. Each root clears every p-th b of the window. On average one root per ordinary prime, so the cost
  is about one modular product per ordinary prime below P₊ (`stage2_novel_ideas.md` §1b; ctwin's
  `sieve/CPU/ctsieve.cpp` does the same, per Section 12). The primes are found by testing p = 3·2^n·k + 1 for
  primality (for p below 2^64 a deterministic test such as Miller–Rabin with a fixed set of bases, or BPSW,
  is exact), not by sieving every integer up to P₊, which is what makes 10¹⁵ and more reachable.
- **−1 member.** p | N₋ needs x ≡ r (mod p) with r² − r − 1 ≡ 0, so 5 must be a square mod p: p ≡ ±1
  (mod 10). Then r = (1 ± √5)/2 (√5 by Tonelli–Shanks), and the b with b^(2^(n−1)) ≡ r are found by n − 1
  repeated square roots, branching where both roots exist. With v the power of 2 in p − 1, each r gives
  either no b or 2^min(n−1, v) of them. Since f is irreducible (3.1), the average is one root per prime
  (Chebotarev density; my reasoning). This side costs several modular square roots per prime, so it is
  dearer per prime and goes less deep (§1b estimated about 2 to 3 times our present cost per prime; ctwin's
  sieve does it this way, Section 12).
- **Depth rule.** As today, stop a side when the time it spends per removed candidate exceeds the time of
  the test it saves (the first-member test, whichever side removes the candidate), with the existing factor
  f for short hunts. Each side has its own depth and its own stages in the record.
- **Guard.** No sieving prime may equal a member: automatic for N₊ (its factors exceed 3·2^n and N₊ itself is
  far above any depth); for N₋ the same size argument holds. The existing guard check stays.

### 3.5 Fast multiplication modulo N₊

**The ring.** Hold a residue modulo N₊ as a polynomial A(X) of degree below 2^n with coefficients ("digits")
about the size of b; its value is A(b). Let Φ(X) = X^(2^n) − X^(2^(n−1)) + 1. Since Φ(b) = N₊, a product
taken modulo Φ(X) and then evaluated at b is the product modulo N₊. So the square of a residue is: the
polynomial square modulo Φ(X), then carries in base b, where a carry c out of the top position comes back as
+c at position 2^(n−1) and −c at position 0 (because X^(2^n) ≡ X^(2^(n−1)) − 1). **There is no zero padding
and no separate reduction step**: the reduction is the wrap inside the transform plus one signed carry.

**Why a transform of length 2^n does this.** Modulo a prime p with 3·2^n | p − 1, Φ has 2^n distinct roots
(the primitive (3·2^n)-th roots of unity mod p), so evaluating at them and interpolating back is a transform
of length 2^n that diagonalises multiplication modulo Φ. In practice: Y = X^(2^(n−1)), Y² − Y + 1 =
(Y − ζ)(Y − ζ⁻¹) with ζ a primitive sixth root of unity; this first split is one butterfly stage; each half,
X^(2^(n−1)) − ζ, becomes a plain cyclic transform of length 2^(n−1) after weighting coefficient j by w^j with
w^(2^(n−1)) = ζ (w a primitive (3·2^n)-th root). ctwin's card kernel is described as built this way: a first
stage that splits Y² − Y + 1 with a root w₁, three primes 4095·2^20 + 1, 507·2^23 + 1, 4035·2^20 + 1 whose
cofactors are divisible by 3, one 32-bit word per base-b digit, Montgomery products, Garner's method over the
three primes, and Barrett division by b with a reciprocal per lane for the carries
(`stage2_speedups.md` Section 12, from `cyclo/src/transform.h` and `cyclo/ocl/kernel.cl` at
https://github.com/galloty/ctwin). The derivation of the split is mine; the description of ctwin's code is
that reader's.

**What it means on a card with 31-bit primes.** The exact coefficients of a square before the wrap are up to
about 2^n·b², and the wrap adds and subtracts them, so the transform must hold signed values up to about
2^(n+2)·b² (my bound, to be confirmed by the model tests). For b < 2^31 that is below 2^(64+n): more than
two 31-bit primes hold (about 2^62), well within three (about 2^93) for every n this mode uses. So **three primes, each with
3·2^n | p − 1**. `kt-gpu` today uses two 31-bit primes without the factor 3 (T45, T50), so the pass structure,
the batching, the check and the staged device carry over, while the primes, the root tables, the first stage
and the carry (base b per lane instead of base 2^d, signed wrap instead of the fold by K) are new. Primes of
the form c·3·2^17 + 1 below 2^31 exist in numbers (c < 5,461); which three are best (Montgomery-friendly,
largest product) is for the build's short trials.

**What it means for the processor's double-precision transform.** A double holds 53 bits. Coefficients of
2^(n+2)·b² with 30-bit b need about 76 bits at n = 14, so 30-bit digits cannot go into `vsq`'s transform as
they are. Two ways (both unmeasured):

1. **Doubles with split digits.** Each base-b digit becomes two halves, doubling the words. genefer22's
   processor build of Cyclo does something of this kind ("hi + lo·√b", its "IBDT"; `stage2_speedups.md`
   Section 12; I have not read how exactly). The complex weights for Φ's roots are ordinary roots of unity
   e^(iπk/(3·2^(n−1))), and `vsq` already has a radix-3 pass and a weighted (right-angle) kernel, so the
   transform's shape is close to what `kt` has. With twice the words the cost per bit comes near that of
   K·2^m − 1 on the processor (my reasoning), so the gain of the form on a processor may be small.
2. **An integer transform with 64-bit primes** (two primes ≡ 1 mod 3·2^k below 2^63 give about 2^126, ample).
   Exact, no split, but 64-bit modular products are slow on present processors without a 64×64 high multiply
   in vectors (my understanding; not measured).

Whether the cyclotomic form is cheaper than K·2^m ± 1 **on a processor** is not established
(`stage2_novel_ideas.md`, 8 Dec 2026). The plan measures it (step 6) before any claim is made.

**The −1 member has no such transform.** f(X) = X^(2^n) − X^(2^(n−1)) − 1 has no roots of unity as roots,
so a length-2^n transform does not diagonalise it with ordinary transform primes. No published transform for
it was found (Section 12). It is tested about once per 2,000 to 5,000 first-member tests (my arithmetic:
e^γ·ln P₊ / ln N at n = 13 and 14), so speed hardly matters: GMP on the processor is enough, and a fast path
would be a zero-padded product of length 2^(n+1) followed by the wrap X^(2^n) → X^(2^(n−1)) + 1 (additions
only), about twice the cost of a +1 test (Section 12). A possible special transform for it (primes for which
φ is a 2^(n−1)-th power residue) is my own idea, unexplored and not needed.

### 3.6 The probable-prime test and its error check

- **The test.** A Fermat test to a small base a: N is a probable prime if a^(N−1) ≡ 1 (mod N). For N₊ the
  exponent is N₊ − 1 = x² − x. ctwin's Cyclo does exactly this: left-to-right binary exponentiation of the
  exponent e² − e with e = b^(2^(n−1)), one squaring per bit and a multiplication by the base where the bit is
  set, the bits of all lanes of a batch side by side (read today in `cyclo/src/cyclo.h`; its base is not set
  in that file; a comment suggests 2, not confirmed). A multiplication by a small base is a scalar multiply
  folded into the carry, so the test costs about log₂ N squarings.
- **Why `kt`'s present check does not cover it.** `kt` checks chains of plain squarings (x_0 = 3^K, then m
  squarings; `proof.rs`, `fermat_batch`). Here the steps are "square, and sometimes multiply by a", so the
  plain Gerbicz identity d_t ≡ x_r·d_(t−1)^(2^L) does not hold.
- **The Gerbicz–Li check** (named in genefer's and ctwin's code; the original posting is on mersenneforum,
  which earlier readers could not fetch). My statement of it: split the exponent E into t chunks of L bits
  from the top, E = Σ c_i·2^(L(t−1−i)); the residue after chunk i is y_i = a^(prefix of E), so
  y_(i+1) = y_i^(2^L)·a^(c_i). Keep d = y_1·y_2···y_t. Then y_1···y_t = (y_0·y_1···y_(t−1))^(2^L)·a^(Σc_i), so the
  check is d_t ≡ (y_0·d_(t−1))^(2^L)·a^S with S = Σ c_i, a small number (at most t·2^L). Its cost, like the
  plain check, is t products and L squarings plus one short power. Cyclo's code computes exactly such a
  comparison ("Gerbicz failed" on a mismatch), with L about the square root of the bit count (read today).
  This check is new in `kt`; it is also what idea S8 needs for checked LLR chains.
- **What still guards the card's verdicts** (as in the card path's design): the check's two sides are
  reduced with GMP modulo the true N on the processor; the last product is done again with GMP (the guard
  that found a lane with a wrong modulus in `kt-gpu`); one block of one lane per batch is repeated with GMP;
  a failed check sends the number to the processor and counts, and the existing failure rule (3 in a row, 10
  in a hunt) stops a hunt on an unreliable card.
- **Policy, unchanged:** every "composite" comes from a checked chain or from GMP; every "prime" comes from a
  GMP proof (3.7). A Fermat probable prime that its proof finds composite is counted as a pseudoprime and
  the hunt goes on.

### 3.7 The proofs

Both members are proved from the same fully factored part F = b^(2^(n−1))·(b − 1), which divides
N₊ − 1 = N₋ + 1 = x(x − 1) and exceeds √N₊ + 1 for b ≥ 3 (since N₊ < x²; my reasoning). The prime factors of
b and of b − 1 are below 2^31 and are found and proved by trial division.

- **N₊ by the N − 1 method (Pocklington; Brillhart, Lehmer and Selfridge 1975, Theorem 4 and Corollary 1).**
  Statement as I will use it: N − 1 = F·R with F's factorisation known; if for every prime q | F there is a
  base a_q with a_q^(N−1) ≡ 1 (mod N) and gcd(a_q^((N−1)/q) − 1, N) = 1, then every prime factor of N is
  ≡ 1 (mod F); with F > √N, N is prime. Source for the theorem's place: the Wikipedia article "Pocklington
  primality test" (https://en.wikipedia.org/wiki/Pocklington_primality_test), which cites BLS 1975, Math.
  Comp. 29, 620–647, Theorem 4, p. 623. **The paper itself has not been opened** (the project could not open
  it on 8 Dec 2026); the statement must be checked against it or a textbook before the proof code is written.
  **Cost** (my reasoning): b·(b − 1) divides N − 1, so one GMP power H = a^((N−1)/(b(b−1))) of full size gives
  everything: a^(N−1) = H^(b(b−1)), and a^((N−1)/q) = H^(b(b−1)/q) for each q, each a power by a number below
  2^62. So the proof is about one GMP exponentiation plus small powers and gcds. A base a that fails the gcd
  for some q is replaced for that q by the next base (one more full power, rare).
- **N₋ by the N + 1 method (Morrison 1975; BLS 1975 Theorem 16).** M. A. Morrison, "A note on primality
  testing using Lucas sequences", Math. Comp. 29 (1975), 181–182
  (https://www.ams.org/journals/mcom/1975-29-129/S0025-5718-1975-0369234-2). Statement as I will use it,
  from the abstract and from memory: with a Lucas sequence U of parameters P, Q, D = P² − 4Q, Jacobi
  (D/N) = −1: if U_(N+1) ≡ 0 (mod N) and gcd(U_((N+1)/q), N) = 1 for every prime q | F, then every prime factor
  p of N is ≡ ±1 (mod F); with F > √N + 1, N is prime. `kt`'s LLR test is the special case of this for
  K·2^m − 1 (Wikipedia's LLR article says so). **The exact conditions (for example on gcd(N, Q) and whether
  one sequence suffices for all q) must be checked against the paper before the code is written.** Cost: one
  Lucas chain to (N + 1)/(b(b − 1)) with GMP, then short chains for the multiples (U_(km) follows from U_m and
  V_m), about twice a Fermat test with GMP.
- **What the certificate holds** (new text format `kt-cyclo-cert-1`; `kt-cert-1` for K·2^m ± 1 is unchanged):
  b, n; the digits of both members; the factorisations of b and of b − 1 (primes and exponents); for N₊ the
  theorem ("N-1, Pocklington/BLS Thm 4"), F as the expression b^(2^(n−1))·(b − 1), and the base used for each
  prime q; for N₋ the theorem ("N+1, Morrison/BLS Thm 16"), P and Q, and any per-prime change of parameters;
  found time, seconds, program and version. `verify_cyclo_certificate` re-runs everything with GMP's generic
  `pow_mod` and `%` (no fast arithmetic, as `verify_certificate` does today): the factorisations multiply out,
  each q is prime, F divides N ∓ 1 and exceeds the bound, the Jacobi condition, every power and every gcd.
- **The independent check with PFGW.** The Prime Pages proved such numbers with PFGW: N − 1 for the +1
  member with the expression `Phi(3,-x)`, and N + 1 for the −1 member (`stage2_novel_ideas.md` §1b, Prime
  Pages entry 136850; 270.7 s for an N + 1 proof at 240,561 bits with generic reduction, Section 12). The
  record gives, per twin, the two expressions in PFGW's syntax (`Phi(3,-b^(2^(n−1)))` and
  `b^(2^n)-b^(2^(n−1))-1`) and the PFGW switches for an N − 1 and an N + 1 proof (from PFGW's help, the
  switches `-t` and `-tp`; **to be confirmed against PFGW's own help text and on the fixed cases before they
  are written into the program**; a helper file of the factors of b and b − 1 may be needed). PRST, which
  parses `Phi(3,±X)`, is a second outside program for the +1 member (Section 12). The Prime Pages reported
  38.46% of N − 1 and about 43% of N + 1 factored for their entries, below the 50% that b alone gives; why is
  not known to me (perhaps their trial factoring of b stopped short).

### 3.8 Which member first

The +1 member first. Every survivor gets one first-member test and about one in 2,000 to 5,000 gets the
second, so the order is chosen by the cost of the first test, and the +1 member has the fast transform
(the −1 member would cost about twice as much per test). This is the same order Cyclo implies.

## 4. Approaches

### 4.1 The arithmetic of the +1 member on the card

1. **Reuse today's card arithmetic with a general reduction.** Treat N₊ as a general modulus: zero-padded
   squares in base 2^d and a Barrett or Montgomery reduction by full products. About three products of twice
   the length per squaring: roughly six times the ring transform (my estimate). Smallest new code, far below
   the bar. **Rejected.**
2. **Zero-padded product in base b with the polynomial wrap.** Digits in base b, a cyclic product of length
   2^(n+1) on three primes, then X^(2^n) → X^(2^(n−1)) − 1 by additions. About twice the ring transform's
   cost. One code path serves both members (the −1 member only changes the sign of the wrap). Below the bar
   by about a factor of two (my estimate). **Kept as the −1 member's fast path and as a stepping stone**, not
   as the +1 member's path.
3. **The ring transform of length 2^n** (3.5), as ctwin does. The only one of the three that can reach the
   bar: no zero half, no unused length, no reduction. New primes, roots and first stage; the rest of
   `kt-gpu`'s structure carries over. **Chosen.**

### 4.2 The processor's fast arithmetic

1. **Doubles with split digits in `vsq`** (3.5, way 1): reuses `kt`'s vertical kernel, its lanes and its load
   trial; precision margin to be shown like today's round-off checks.
2. **A 64-bit integer transform** (3.5, way 2): exact, simpler to reason about, likely slower.
3. **GMP only.** Exact and already there; slow (one thread of PFGW takes 18.3 s per +1 test at n = 13, T46;
   GMP's general `pow_mod` is likely several times slower than that per thread — my guess, not measured).

**Proposal:** GMP is the reference back end and comes first (it makes the processor path exist and correct
from the start); the fast processor path is chosen between 1 and 2 by short timing trials, in the manner of
T49, and must beat GMP and be compared with genefer22's processor build of Cyclo, PRST and PFGW.

### 4.3 Processor first or card first

- **Card first:** the measured gain is on the card (T46), the card path's structure exists, and the bar is
  known. Risk: the processor path lags and the mode is card-only for a while, which the author ruled out as an
  end state.
- **Processor first (fast path):** honours "both back ends" early, but its gain is not established and it
  could take a long time to find the right arithmetic.
- **Proposed order:** the kind interface, then the whole mode on the GMP reference (numbers, sieve, tests,
  proofs, certificates, record: a complete, correct, slow processor path), then the card, then the fast
  processor path. Every step leaves a working program, the processor path exists from the first usable
  version, and the speed work goes first where it is known to pay. Whether a GMP-only processor path is
  acceptable for a released version is open question 2.

## 5. What a "kind of search" is in the code

### 5.1 Words

`kt` already uses "mode" for record and family hunts of K·2^m ± 1 (`ModeSpec` in `search.rs`, `"mode":
"record"` in records). To avoid two meanings, I propose **"kind" in the code** (`Kind`, `"kind": "kn"` or
`"cyclo"`) and whatever word the author prefers on screen ("kind of prime", or "mode"). Record and family stay
as the two range shapes inside the kind `kn`. (Open question 1.)

### 5.2 What each kind supplies

A kind is one object behind a trait in `kt-core` (names are proposals):

1. **Identity and options.** An id (`kn`, `cyclo`), a label for people, and a list of its options with type,
   range, default and help text (for `kn`: digits, K bits, record or family, k; for `cyclo`: n, b range or
   digits). The command line and the front end build their forms from this list, so a new kind needs no new
   screen code, and switching kind is one choice.
2. **Numbers and size rule.** From options to a plan: the fixed shape (m, or n), the candidate range as
   indices into one bitset (odd K or c; b), the digits of each member, and each member as a GMP number for
   any index. The number of members (two for twins; one for later single-prime kinds) and their names.
3. **Sieve.** Its sides (one per member), each with the residue rule per prime and a measured cost per prime,
   staged to a depth by the shared depth rule. It writes the shared bitset file format.
4. **Test order and tests.** Which member first; the checked probable-prime test of the first member on each
   device it supports (processor, card), and the test of the other members (GMP on the processor at least).
5. **Proof and certificate.** Prove a find, write its certificate, re-check it with plain GMP, and give the
   expressions and commands for an outside check (PFGW).
6. **Record fields.** Its settings (what a resume must match) and its counts, under a kind-specific part of
   the record; and the expected tests per find at a depth, for the pool size and the progress estimates.

The hunt's driver keeps everything that does not depend on the kind: the seeded shuffle, batches, applying
results in test order, the stop conditions, the checkpoint, sessions, the load and batch trials, the device
choice and failure rule, the mid-batch saves and the record's common fields.

### 5.3 Devices

Today `FermatDevice` and `StagedDevice` take `&[Form]` (K, m). Proposal: they take a list of **numbers of one
kind and one shape** (an enum with a variant per kind: `Kn(Form)` and `Cyclo { b, n }`), and `accepts` already
lets a device refuse what it cannot do. `CpuDevice` and `CardDevice` keep their code and accept only `Kn`; the
new `CycloCpu` (GMP first, then the fast path) and `CycloCard` accept only `Cyclo`. The part-batch file gets a
new magic (`KTBATCH2`) that names the kind; `KTBATCH1` files are still read as `kn`. The alternative, a
second, parallel device trait for each kind, would duplicate the staging, saving and failure logic; I prefer
the enum (my call).

### 5.4 How K·2^m ± 1 fits without a rewrite

- The first step moves today's code behind the trait as the kind `kn`: `RecordSieve` and `FamilySieve`, the
  devices, `llr`/`proth`, `kt-cert-1` and the present settings are called through the trait, not changed.
- A `kn` record keeps format `kt-hunt-1` byte for byte (no `kind` field is written; a missing field means
  `kn`), so old records resume and new ones look as before. Cyclo records use a new format `kt-hunt-2` with
  `"kind": "cyclo"`; an older `kt` refuses them with a plain message rather than misreading them.
- `kt hunt record ...` and `kt hunt family ...` stay as they are; the new kind gets `kt hunt cyclo ...`
  (proposal; open question 1).
- This step is a refactor of `search.rs` (about 4,200 lines). I have read its module notes, not all of it, so
  how much moves is an estimate. Its test is that nothing changes (6, step 1).

## 6. Order of the build, with the test that shows each piece right and the measurement that shows it fast

Each test is registered in `TESTS.md` with its predictions before it runs. Card tests start short and are
lengthened only for the best few (the author's rule of 9 Dec 2026).

**Fixed cases.**

- *Small:* all twins of the form for n = 2 to 8 and b up to a bound (for example 10⁵ at n = 2, fewer at larger
  n), found by brute force with GMP's probable-prime test inside the test suite, and a sample of them checked
  once with PFGW. I did not find a published list of small cyclotomic twins; the list is made this way and
  kept as a fixed file in the tests.
- *Large:* the Prime Pages' twin lists (top-20 twins and the prime search for `Phi(3,-` entries, t5k.org):
  691595760 at n = 13 (both members 3-PRP by PFGW in T46), 504983334 at n = 13 and 669821552 at n = 14
  (§1b). Neighbours that are composite: 691595762, 691595764 and 691595766 at n = 13 (T46).

**Steps.**

1. **The kind interface with `kn` behind it.** *Right:* every existing test passes; the same seed gives
   byte-identical records, certificates and part-batch files to the version before, on the processor and on
   the card at 5,000 and 10,000 digits; records and part files written before the step resume. *Fast:* `kn`
   rates within noise of before (one short run each side).
2. **Cyclo numbers, GMP tests and proofs.** Sizing (digits exact against GMP for edge b), the members, the
   skipped perfect powers, the Fermat test with GMP, both proofs, `kt-cyclo-cert-1` and its re-check.
   *Right:* the small list is found exactly (no twin missed, none extra) over its whole range; the three large
   cases are proved and PFGW proves them too with the commands the record prints; their neighbours fail; every
   field of a certificate changed by one makes the re-check fail; a base that fails the gcd for some q is
   replaced. *Fast:* seconds per GMP test and proof at n = 12, 13, 14 (no bar; it sets the processor's
   starting point).
3. **The processor sieve, both sides.** *Right:* on small windows, every b removed has the named prime
   dividing the named member, and every b kept has no prime below the depth dividing either member (checked
   by direct gcd); the same bitset for any thread count; the same survivors as ctwin's CPU sieve
   (`ctsieve`) on a shared window and depth, where its choices of b allow a comparison. *Fast:* primes per
   second and removed candidates per second for each side against ctwin's CPU sieve on this PC.
4. **The cyclo hunt end to end on the processor (GMP).** Depth rule with two sides, test order, record
   (`kt-hunt-2`), resume, the options list for the front end. *Right:* hunts at n = 8 to 11 over windows of
   the small list find exactly its twins; a stopped hunt resumes to the same record; the same seed with other
   thread counts gives the same record. *Fast:* none beyond step 2.
5. **The card: ring transform, three primes, Gerbicz–Li, batch, staged device.** First short trials of
   variants (sets of primes, pass layouts, batch sizes; seconds each, checked against GMP), then the chosen one.
   *Right:* a plain-Rust model of every kernel agrees with GMP bit for bit on random inputs and edge cases (b
   near 2^31, all digits largest, n = 8 to 16); the card agrees with the model word for word; verdicts for 512
   candidates at n = 12, 13, 14 equal the processor's; the known large twins pass, neighbours fail; a word
   changed in the middle of a chain is caught by the check and the number gets the right verdict; a lane given
   the wrong b is caught (and by which guard is recorded); the same seed gives the same record on card and
   processor at n = 10 and 12; a hunt stopped on one device resumes on the other. *Fast:* tests per wall
   second of the test phase at n = 13 and 14 with the card's power, against T46's bar (3.0 and 0.94), and
   Cyclo run again beside it on the same day.
6. **The processor's fast path.** Short trials of split doubles in `vsq` against a 64-bit integer transform;
   the better one is built with the Gerbicz–Li check and the load trial. *Right:* as step 5's model and
   verdict tests, plus round-off margins measured like today's. *Fast:* whole-PC tests per second at n = 12,
   13, 14 at the 65 W limit, against GMP (step 2), PFGW and PRST on the whole PC, and genefer22's processor
   build of Cyclo where it builds here. Only a measured gain is kept.
7. **Front end and documents.** The kind choice in the window front end (when that is built), the README
   and the user guide. *Right:* the page writes the same files as the command; the PFGW commands in the
   record work as printed.

Later, each its own decision: a card sieve; wider b for larger sizes (3.3); a fast path for the −1 member;
proofs under fast checked arithmetic (S8); generalised Fermat numbers (P2), which share the +1 sieve and much
of the ring arithmetic.

**Yardsticks.** ctwin's Cyclo (+1 test on the card) and its CPU and GPU sieves; genefer22's processor build of
Cyclo; PRST; PFGW (both members' probable-prime tests and proofs). All run unchanged from their sources,
outside this repository, as PFGW and PRST are used today. Power: the processor stays at its 65 W limit; the
card's draw is read from its sensor and reported beside every card rate, so rates per joule can be compared.

## 7. What is open or not known

**Not known or not checked:**

- Cyclo's base for the Fermat test (a comment suggests 2), whether ctwin restricts b (all known b listed above
  are even), and how its sieve handles small primes with many roots. Read only in part.
- The exact statements of BLS 1975 Theorem 4 and of Morrison's theorem: taken from Wikipedia, the AMS
  abstract and memory; the papers were not opened.
- PFGW's exact switches for these proofs, and whether it needs a helper file of factors.
- Why the Prime Pages' proofs report 38.46% and about 43% factored rather than 50% or more.
- C₊ and C₋ beyond n = 14 (my guess in 3.3), and ctwin's constants themselves (read by an earlier reader,
  not checked by me). The supply table in 3.3 rests on them.
- The coefficient bound of 3.5 (2^(n+2)·b²) is mine; the model tests must confirm it before primes are fixed.
- Irreducibility of f, the 3 and 5 facts for n ≥ 2, the perfect-power exclusion, and the "one H gives every
  Pocklington power" saving: my reasoning, each to be confirmed by the fixed cases or a source.
- Any speed on the processor for this form, the cost of the −1 sieve per prime, and the sieve depths the 2024
  finders used.
- No published list of small cyclotomic twins was located (I did not search far).
- How large the refactor of `search.rs` is: estimated from its module notes.

**For the author to decide** (listed again in the reply):

1. Words: "kind" in the code, and which word on screen; `kt hunt cyclo ...` as the command.
2. Is a processor path on GMP alone (correct, slow) acceptable for a first release of the mode, with the
   fast processor path (step 6) following, or must step 6 come before the card (step 5)?
3. The pass marks: the card at Cyclo's bar or a stated share of it (for example 90%); the processor against
   PFGW's whole-PC rate on this form.
4. The 31-bit cap on b: accept that the mode serves about 25,000 to 150,000 digits, or plan wider b later to
   reach record sizes with this form.
5. Whether `kt` may restrict b (for example to even b) if the tests show a reason, or must take every b.
6. Whether the window front end offers the new kind in its first version (its approved design covers
   record hunts only).
7. An entry for `kt` at the Prime Pages, so that a proof code can name it (already the author's call).

## My calls in this design

1. The ring transform of length 2^n on three primes for the +1 member on the card; the −1 member with GMP.
2. GMP as the first processor back end, the fast processor path chosen by short trials afterwards.
3. Build order: interface, GMP path, card, fast processor path.
4. "Kind" as the code's word; one device trait over an enum of numbers; new record and certificate formats
   for the new kind, the old ones untouched.
5. The +1 member tested first.
6. Gerbicz–Li as the check on every fast path of this kind.
7. Pocklington (N − 1) for N₊ and Morrison (N + 1) for N₋, both from F = b^(2^(n−1))·(b − 1).
