# The graphics card for every kind: design

11 December 2026. A design, not a result: the cost figures below are estimates and none has been measured. The
order of preference on a machine with a card is the kind's own card path, then a general exact card path, then
the processor, chosen by a short measured trial. Every card path must give the same result as GMP.

## Where each kind stands

| Kind | Card today |
|---|---|
| K·2^m ± 1 kinds | yes |
| `gfermat`, `cyclo-plus`, the +1 number of `cyclo` | yes, n = 11 to 23 |
| `cyclo-minus`, the −1 number of `cyclo` | being built (step 1) |
| `roof`, `gm-norm`, `em-norm` | no |
| `gspiral`, `gspiral-mirror`, `gmult`, `espiral` | no |

## Build order

1. **`cyclo-minus` and the −1 number of `cyclo`.** A third member code of the base kinds' card step.
2. **One shared change.** The checked test becomes a checked power x ← x²·g^bit for a small base g and any
   exponent. The Gerbicz–Li identity holds with g in place of 3.
3. **`roof`, `gm-norm`, `em-norm`.** One new member code: a three-term modulus B^D − t'·B^Q + u'.
4. **A general Montgomery engine on three primes.** The fallback for every kind, the only card path for
   `gmult`, and the source of the general products the proofs need.
5. **`gspiral`, `gspiral-mirror`, `espiral`.** Arithmetic in base z with Gaussian or Eisenstein digits. Built
   after step 4 has been measured.
6. **The proofs' powerings.** Low gain: proofs run only on probable primes.

## Per kind

| Kind | Number and reduction | Card step | Estimated cost against `gfermat` | Proof |
|---|---|---|---|---|
| `cyclo-minus`, `cyclo` −1 | x² − x − 1, x = b^(2^(n−1)). With Y = X^M: Y² ≡ Y + 1, Y³ ≡ 2Y + 1 | Balanced base-b digits, zero-padded length 2D. Fold: low = C0 + C2 + C3, high = C1 + C2 + 2·C3. A top carry c returns as +c at place 0 and +c at place M. Coefficient count 5D/2 | about 1.0 | Lucas chain: needs products of two residues (step 4) |
| `roof` | 2^(2m) − k·2^m + 1. Work modulo 2^f·N = B^D − t'·B^Q + u', B = 2^w | Fold B^D ≡ t'·B^Q − u' twice in 128 bits; t' is three or four digit taps. The host reduces modulo N | about 1.2 to 1.5 | The test is the proof |
| `gm-norm` | 2N = Y² − 2sY + 2, Y = 2^h | Same kernel, single-digit constants | about 1.2; batches of one or two numbers | The test is the proof |
| `em-norm` | 3N = Y² − 3sY + 3, Y = 3^h, base B = 3^w | Same kernel; exponent (N − 1)/3 in binary | about 1.2; same small batches | The test is the proof |
| `gspiral`, `gspiral-mirror` | N = Norm(z^L ∓ i); the ring Z[i][Z]/(Z^L ∓ i) | Real and imaginary digit vectors of length L; two forward transforms, pointwise re² − im² and 2·re·im, two inverses; the fold by ±i is a swap; carry by rounded Gaussian division by z | about 1.3 to 2 | CM point multiplication; GMP is enough |
| `espiral` | Z^L ≡ −ω in Z[ω] | As above; L = 3·2^k padded to a power of two | a third more | As above |
| `gmult` | c·z^L ≡ i, c = (1 + i)^j; not monic | General engine | about 3 to 3.5 | As above |

## Where the card may lose

- `gm-norm` and `em-norm` below about 50,000 digits: each number has its own size, so a batch holds one or two.
- `gmult` below about 20,000 digits.
- 64- and 128-bit multiply-high is slow on consumer cards, so the three-term fold and the Gaussian carry may
  cost more than estimated.

The trial decides on each machine: first word-for-word agreement with GMP over a few hundred steps, then a timed
batch of a few seconds on each path the kind has.

## Tests each path must pass

1. A plain model of each fold against GMP: random steps and worst-case digits that reach the bound.
2. The bound: exhaustive largest coefficient for small D; every size the card takes stays inside it.
3. The card's kernel against the model, word for word, with two and three primes.
4. Verdicts against GMP on known primes and composites of each kind.
5. Injected faults: the check catches them, GMP takes over, the verdict is unchanged.
6. Round trips into and out of the card's digits.
7. The trial's choice with fixed timings, including a machine with no card.

No test is to run longer than 30 minutes; most should take under a minute.

## Checked in small arithmetic when the design was written

- The `cyclo-minus` fold identity (random tests).
- The aligned multiples for `roof`, `gm-norm` and `em-norm` are exact multiples of N, and a power modulo the
  multiple reduced modulo N equals the power modulo N.
- Base-z squaring modulo Z^L − i matches the result modulo N for z = 3 + 5i, L = 8.

## Risks

- The growth of the three-term fold must be proved, or digits carried between the two folds.
- If the generator of the norm is not primitive the ring map fails; such numbers go to the processor.
- Conversions on the host at each checkpoint of the check add cost.

## General engine (step 4)

Built 11 December 2026 in `generator/kt-gpu/src/general.rs` and `general.cl` (crate `kt-gpu`); not yet used by any
hunt or by the command line. Timings below are rough and unregistered: the card and the processor were shared
with another agent's tests while they were taken.

### Design as built

- **Residue.** D unsigned digits base B = 2^w, w = 30 (the engine takes w from 16 to 30), R = B^D, D a power of
  two from 16 to 2^23. The chain keeps x·R mod N (Montgomery form) as such a vector whose value is below 2N. Every
  digit is at most h, a little above B − 1 (h = 2^30 + 2 at w = 30), and below the smallest prime P3 = 1711276033,
  so a digit enters the transform as it is.
- **One step** U = (f·X·Y + m·N)/R, f = 1 or the Fermat base a, N' = −1/N mod R, m ≡ f·X·Y·N' (mod R). Three
  exact products of length D on the card's existing three-prime transform (zero-padded cyclic, length 2D,
  P = P1·P2·P3 ≈ 2^92.6), each coefficient rebuilt whole in 128 bits by Garner:
  1. T = f·X·Y (the square, or a product of two residues), carried into 2D digits (`gtcar`);
  2. m = the low D digits of T_low·N', carries out of the top dropped, since they are multiples of R (`gmcar`);
  3. S = m·N + T and U = the digits of S from place D on, plus c = 1 where S's low half is R (`gucar`).
  The transforms of N and N' are made once per batch (`lfwdc`) and multiplied in pointwise (`lmulc`), so a squaring
  costs three forward and three inverse transforms and a product of two residues four forward. The transform
  kernels (`fwd0`, `fwd`, `inv`, `lsq`, `lmul`) are those of `kernels.cl`, built into the same programs; the five
  new kernels are in `general.cl`.
- **Carries.** Two parallel rounds: each value v (below B^K) is cut into K pieces of w bits; place j sums the
  pieces landing on it, s_j = Σ_k piece_k(v_(j−k)) ≤ K·(B − 1); the digit is d_j = (s_j mod B) + ⌊s_(j−1)/B⌋ ≤
  B + K − 2. Each work item writes 16 digits and rebuilds the 16 + K coefficients it needs.
- **The c of step 3** needs no reduction across the vector: the low half L = Σ_(j<D) d_j·B^j of S is ≡ 0 (mod R)
  and below 2R, so it is 0 or R; if 0 every low digit is 0, if R then digit D − 1 is at least 1 (below). So
  c = [d_(D−1) ≠ 0], which the item writing U's digit 0 computes itself.
- **Why Montgomery and not Barrett:** with R a power of the digit base, the reductions modulo R and the division
  by R are taking digits, which costs nothing; Barrett needs the same three products plus a correction step whose
  size depends on the quotient's error, and a final comparison with N that needs a carry along the whole vector.
  Montgomery's output needs no comparison here: values below 2N are kept as they are.
- **Check.** The same Gerbicz–Li scheme as `kt_core::vsq::base::fermat_with` and `base.rs` (blocks of L steps, d_i
  on the processor with GMP, L more steps from d_(t−1)·a^(S_hi)), with the base a (3 by default) in place of 3. A
  flagged number or a failed check is tested with GMP and takes GMP's verdict and residue. Conversions: x·R mod N
  in, value·(1/R mod N) out, on the processor at each checkpoint. An N sharing a factor with a (gcd(a, N) > 1) is
  not put on the card (added after review): its d_t need not be a unit (N = 3, a = 3 gives d_t = 0, which read as a
  failed check), so it is tested with GMP before the chain and counted as a fallback (`fft_fallbacks` 1), never as
  a failed check. With gcd(a, N) = 1 every y_i and d_i is a unit, so a zero d_t can only come from a fault. Hunts
  sieve out small factors first, so this costs nothing there. A base at or above N needs nothing more: a enters the
  step as it is, inside the bound.

### The bound and its proof

All in integer arithmetic (`general::bound`, `general::n_limit`); a w, D or a it does not cover is refused.

Write B = 2^w, P = P1·P2·P3 = 7,340,824,261,672,365,305,960,071,169 (about 2^92.57), h the digit bound of a residue.
Start from h = B − 1 (the processor writes normalised digits) and repeat until h no longer grows:

1. **First product.** Digits of X and Y are in [0, h], so each coefficient c_j of X·Y is in [0, D·h²]. Require
   D·h² ≤ P − 1: Garner's value is then c_j itself (an unsigned integer below P has one residue triple). T's
   values f·c_j ≤ a·D·h² < 2^125 (c < 2^93, a < 2^32) fit 128 bits; kt is the least K with a·D·h² < B^K, and T's
   digits are at most ht = B + kt − 2 (s ≤ kt·(B − 1), so ⌊s/B⌋ ≤ kt − 1).
2. **Second product.** T_low's digits ≤ ht, N''s digits ≤ B − 1: coefficients ≤ D·ht·(B − 1) ≤ P − 1; km
   pieces; m's digits ≤ hm = B + km − 2.
3. **Third product.** m's digits ≤ hm, N's ≤ B − 1: coefficients ≤ D·hm·(B − 1) ≤ P − 1; with T's digit added,
   values ≤ D·hm·(B − 1) + ht, ku pieces; S's digits ≤ hl = B + ku − 2. U's digits are S's from place D, the first
   plus c ≤ 1, so the next h is hl + 1.
4. **Digits into the transform**: h, ht, hm < P3 (they are read as residues modulo each prime, P3 the smallest).
   K ≤ 8 (the kernels' loops). hl ≤ 2(B − 1).

At w = 30 and a = 3 the rule settles at h = 2^30 + 2 with kt = km = ku = 3 at every D from 16 to 2^23; at
a = 2^31 − 1, kt = 4. The largest coefficient, D·h² at D = 2^23, is about 2^83.0, about 2^9.6 below P.

**Exactness of S.** S = m·N + T; after the carries Σ d_j·B^j = S exactly (both rounds keep the value; every
value is below B^K by the bound; the kernel checks this for the values it carries, see below). The low half L = Σ_(j<D) d_j·B^j satisfies L ≡ S ≡ 0 (mod R) (m was
made so) and 0 ≤ L ≤ hl·(R − 1)/(B − 1) < 2R (hl ≤ 2(B − 1)), so L ∈ {0, R}. If L = R: d_(D−1)·B^(D−1) =
R − Σ_(j<D−1) d_j·B^j ≥ R − hl·(B^(D−1) − 1)/(B − 1) > R − 2·B^(D−1) ≥ 0, so d_(D−1) ≥ 1; if L = 0 every low digit
is 0. Hence U = Σ_(j≥D) d_j·B^(j−D) + [d_(D−1) ≠ 0] = S/R exactly, as long as no digit lies at place 2D or above,
which the kernel checks (`gtcar` for T, `gucar` for S: the high part of s_(2D−1) and every piece landing at 2D or
above must be zero) and flags otherwise. On a sound card this holds for any input digits up to h: the range
argument below only shows that a sound chain is never flagged.

**What the flag covers (corrected after review).** The kernels check against B^K only the values they carry:
`gtcar` every value of T, `gmcar` every value of m's product below place D (the rest are multiples of R and
dropped), `gucar` only S's values from place D − ku − 1 on, the ones that reach U's digits. S's lower values enter U
only through c (the claim that S's low half is 0 or R) and are never read. So on a faulty card a wrong low value of
S, even one between B^ku and P, goes unflagged; the flag is not a proof that the step is right, and such a fault is
left to the Gerbicz–Li check, as is any wrong value that still fits its pieces. Checking every value of S was
weighed and not done: it adds D more rebuilds per step to `gucar` (about 16 more per work item, which now does
about 20), not free, and it could not be timed while another agent used the card.

**Range.** Let X, Y < 2N. Then f·X·Y < 4a·N², m ≤ hm·(R − 1)/(B − 1) < hm·R/(B − 1), and
U = (f·X·Y + m·N)/R < 4a·N²/R + hm·N/(B − 1). This is at most 2N when 4a·N·(B − 1) + hm·R ≤ 2R·(B − 1), that is
N ≤ ⌊R·(2(B − 1) − hm)/(4a·(B − 1))⌋ = `n_limit`. Then U < 2N, and U < 2N < R means no digit at place 2D or above,
and T = f·X·Y < 4aN² < R² likewise. The processor writes residues below N. By induction every value stays below
2N and no step of a sound card is flagged.

**Sizes.** `choose` takes the least power-of-two D whose limit takes N; a batch runs at the largest D of its
numbers. The limit is about R/(4a), so N may have up to 30·D − 3 bits with a = 3. The largest D is 2^23
(transform length 2^24, the longest the card's table builds and the longest the first prime P1 = 127·2^24 + 1 has
roots for): **N up to 251,658,237 bits, about 75,756,677 decimal digits, with a = 3.** Above it the engine
refuses N in plain words. Card memory: about 58 bytes per transform word per number (three transform buffers of
three primes, four digit buffers; the product's buffers only when a product is asked for), so about 0.97 GB per
number at the largest length: a batch of about ten on a 12 GB card.

**Not covered and refused:** w above 30 (h passes P3) or below 16, D not a power of two or outside 16 to 2^23,
a below 2 or at or above 2^32, an even N or N below 3, N above the limit of D = 2^23.

### What the tests show (`kt-gpu/tests/general_card.rs`, `general.rs` unit test)

- **Bound** (no card): holds at every D from 16 to 2^23 for a = 2, 3, 5, 2^20 and 2^31 − 1; the digit bounds below
  P3 and at most five pieces; refused at w = 31 and 15, D = 8, 1000 and 2^24, a = 0, 1 and 2^32, even N, N below 3,
  N one bit above the largest. The limit of each D is exact (N at the limit takes that D, the next odd number the
  next D). For D = 16, 32 and 64 the all-h vector reaches the largest coefficient D·h² exactly.
- **Model against GMP** (a): random odd N of 5 to 30,000 bits, three `gmult` numbers, the `gm-norm` number of
  p = 1367 and two roof numbers, bases 3, 2 and 65,537, inputs below N and below 2N, f = 1 and a: T = f·x·y,
  T + m·N ≡ 0 (mod R), U·R = T + m·N, U < 2N, every digit within h, no flag; 40 squarings in Montgomery form equal
  GMP's. Worst-case digits (all h, alternating h and 0, the top digit alone, all h − 1) at D = 16 to 4096, a = 3
  and 2^31 − 1: never silently wrong; the all-h starts with the factor pass R and are flagged.
- **Card against model, word for word** (b): D = 16, 64, 256, 2^11, 2^12 (wholly local), 2^13 (one outer pass of
  3), 2^15 (one of 4) and 2^17 (two outer passes): a square with and without the factor and a product, from a
  residue, from every digit h and from random digits up to h: digits and flags equal.
- **Card against GMP** (c): products and 30 squarings with the factor where a random bit is 1, bases 3 and 5, for
  every number of (a), batches of four random odd N of about 700, 15,000, 120,000 and 500,000 bits, and a batch of
  two `gmult` numbers (L = 2^14) and a roof number of 80,000 bits: equal.
- **Whole checked tests** (d): the Mersenne primes of p = 1279, 2203, 4423, 9689 and the `gm-norm` primes of
  p = 1367, 3041, 10141 (up to 3,053 digits) are probable primes; 91, 121, 1105 and 2465 (Fermat pseudoprimes to
  base 3) pass as GMP says; 2^1279 + 1, 2^4423 − 3, a roof and a `gmult` number and two products of two primes are
  composite; bases 2 and 5 as well. One batch at D = 2048: 2^44497 − 1 (13,395 digits) and the `gm-norm` number of
  p = 27529 (8,288 digits) prime, 2^33219 − 1 (10,000 digits) and a random odd number of 33,000 bits composite.
  Every verdict and every final residue equals GMP's, every number checked on the card, no fallback.
- **Large sizes** (e): the first 600 steps of real tests at about 100,000 digits (two random odd N, D = 2^14) and
  the first 120 at about 1,000,000 digits (a random odd N of 3,321,928 bits, the `gmult` number j = 1, z = 3 + 5i,
  L = 2^19, about 803,000 digits, and a roof number of 3,321,928 bits; D = 2^17): equal to GMP.
- **Faults** (f): a digit changed by 1 in the middle of the blocks, by −5 in another lane, by 1 during the check's
  own L steps: the check fails (`gerbicz_failures` 1); the top digit raised by 2^30: the kernels flag it
  (`fft_fallbacks` 1). Each time the number is tested with GMP and its verdict and residue are GMP's; the other
  numbers of the batch are untouched.
- **Mutation check**: with the c of step 3 removed from `gucar`, the word-for-word test and the GMP test fail.
- **Added after review** (each seen to fail first, or with the code changed on purpose):
  - `card_matches_model_with_the_largest_factor`: a = 2^31 − 1 (kt = 4) at D = 16, 256, 2^12 and 2^13, so the fourth
    piece (bits 90 to 119) and the check against B^4 run on the card: digits and flags equal the model's. With the
    fourth piece made zero in `gpiece` it fails.
  - `shared_factor_and_base_above_n`: 3, 9, 21 and 3·(2^127 − 1) with a = 3, in a batch with two primes: GMP's
    verdicts, counted as fallbacks, the primes checked on the card; 3 and 15 alone build no chain. Before the change
    N = 3 was counted as a failed check. Bases at or above N (7 for 5, 2^31 − 1 for 7, 1,000,003 for 101 and 103):
    checked on the card, equal to GMP.
  - `whole_tests_mixed_lengths`: numbers that alone take D = 16, 64, 128, 256 and 2048 in one checked batch: equal
    to GMP, all checked on the card. With the batch's D taken from its first number it fails.
  - `faults_in_the_check_and_whole_batch_failed`: the top digit raised by 2^30 inside the check's own L steps is
    flagged (`fft_fallbacks` 1, not a failed check; with the kernels' flag writes removed it becomes a failed check
    and the test fails); a batch of one number flagged mid-chain stops early and skips the check's steps (a panic
    put in that path was reached).
  - `limit_n_near_2n_against_gmp`: N at `n_limit` (or the odd number just below) at D = 16, 256, 2^12, 2^13 for
    a = 3 and D = 256, 2^12 for a = 2^31 − 1; 40 rounds of single steps from inputs 1 to 2^60 below 2N, with and
    without the factor, then 300 steps from 2N − 1: U below 2N, no flag, equal to GMP. With `n_limit` doubled it
    fails (U passes 2N).
  - `steps_at_d_2_18`: a product and 20 steps at D = 2^18 (transform length 2^19, N of 6,000,000 bits): equal to
    GMP.
  - `whole_tests_small` and `whole_tests_batch_10000_digits` now expect a fallback for an N divisible by a: 2^1279 + 1
    and the random 33,000-bit number are divisible by 3, so they are GMP's now.
- The unit test `carries_keep_the_value`: the two rounds keep the value and the digit bound for K = 1 to 5.
- The largest sizes (D = 2^19 to 2^23) were not run on the card; they rest on the proof, on the same kernels and on
  the transform table's lengths, which the base family's tests use.

### Rough timings (unregistered; shared card and processor)

Milliseconds per modular squaring per number on the card (best batch of 1 to 32), against GMP's x² mod N on one
processor thread, test `timing_probe` (release build, run once by hand, 11 Dec 2026):

| Size | D | Card, best batch | Batch | GMP, one thread | GMP / card |
|---|---|---|---|---|---|
| 10,000 digits | 2,048 | 0.0075 ms | 32 (still falling at 32) | 0.128 ms | about 17 |
| 100,000 digits | 16,384 | 0.049 ms | 16 | 2.88 ms | about 59 |
| 1,000,000 digits | 131,072 | 0.52 ms | 2 | 42.3 ms | about 81 |

At batch 1 the card took 0.27, 0.36 and 0.67 ms. These figures are rough: the card ran another agent's tests at
the same time. Not measured: the base-b step of `gfermat` at the same sizes, so the expected ratio of about 3 to
3.5 is not yet checked. D is a power of two, so a number just above a limit pays for twice the digits (the
1,000,000-digit case uses 84% of D = 2^17).

### Ready for the hunts: any power, a base per number, programs kept, batch size

Built so that the sparse and spiral hunts can use the engine once it is wired in (the wiring into kt-core and
kt-cli is a later job). All in `general.rs` and `general.cl`; no shared file changed for this part.

- **Any power.** `power_checked_general(card, &[PowerJob { n, a, e }], batch) -> Vec<Power { residue, stats }>`:
  a^E mod N for any E ≥ 1, each job with its own base and exponent, under the same Gerbicz–Li check (exponents of
  different lengths read from the top with the longest's blocks; shorter ones hold 1 in their leading steps).
  `fermat_checked_general` is now the case E = N − 1 (signature and tests unchanged). The gcd(a, N) > 1 routing
  stays (GMP before the chain, a fallback). Refused, nothing run: E = 0, a base below 2 or from 2^32, an N even,
  below 3 or above the limit of the batch's largest base.
- **Mixed bases: a factor per lane in the kernels**, not grouping on the host. `gtcar`'s factor became a buffer
  of one word per number (`fas[nb]` in place of one `fa` for all), which is one line in the kernel and needs no
  second chain per base. **The bound** is the one of the batch's largest base a_max: kt, the digit bounds and
  `n_limit` are taken for a_max, and a value with a smaller factor is smaller, so every lane is inside the proof.
  The price: a batch with a large base takes a smaller N limit (about R/(4·a_max)), so a number near a length's
  limit for a = 3 may need the next D in a batch with a = 2^31 − 1.
- **Programs kept per card.** The programs of one set of build options (the length's settings, the batch and the
  digit size; the base and the exponent are not among them) are built once per card's context and kept (at most
  24, the oldest dropped first); a kept program holds its context, so a context's handle is never reused while it
  is listed. Test hook `general_compiles(card)`.
- **Batch size.** `general_batch(card, bits, a)` (and `general_batch_for(bits, a, memory, max_alloc)` without a
  card): the largest batch up to 32 (`BATCH_CAP`) whose `general_memory` with the product buffers fits the card's
  reported memory and whose largest buffer fits its largest allocation, the same two checks a chain makes; at
  least 1. On a card of 12 GB with 3 GB largest allocation: 32 up to 10,000,000 bits, 26 at 100,000,000, 12 at
  250,000,000.
- **The three uses**, each taking plain numbers, batching by `general_batch` at the largest size and base among
  them, and returning `Outcome { result, residue, stats }` per number with flagged or failed lanes already GMP's:
  - `fermat_batch(card, ns)`: Fermat to base 3, the verdict of `kt_core::kind::cm_proof::prp_checked` (the spiral
    kinds' test); N below 5 or even decided on the processor as that function does (2 and 3 true).
  - `half_power_batch(card, &[(n, a)])`: r = a^((N−1)/2), result r = N − 1 (roof, gm-norm; the Jacobi −1 base is
    the caller's, as `proth_base` chooses it).
  - `third_power_batch(card, &[(n, a)])`: c = a^((N−1)/3) and `Cubic::{Prime, NextBase, Composite}` (em-norm; the
    caller tries the next base on `NextBase`); refused where 3 does not divide N − 1.

**Tests added** (`general_card.rs`; each seen to fail with the code changed on purpose, then pass):

- `power_against_gmp_exponents_and_bases`: one batch of 32 jobs at 40, 700, 5000 and 12,000 bits (mixed lengths),
  bases 2, 3, 5, 65,537, 1,000,003, 2^31 − 1, 2^32 − 1, exponents 1, 2, 2^64, a power of two longer than N, all
  ones longer than N, runs of 200 ones and zeros, short and long random: equal to GMP. With every lane given lane
  0's factor it fails.
- `mixed_bases_take_the_largest_bound`: an N at the a = 3 limit of D = 16 goes to D = 32 in a batch with
  2^31 − 1, and D = 16 is refused; bases 3, 2^31 − 1 and 65,537 word for word against the model at D = 256 and
  2^13; the power's refusals. Fails with lane 0's factor for all, and with the smallest base's bound.
- `second_chain_builds_nothing`: a second chain of the same length and batch (other N, bases and block) builds no
  program, another length does. Fails with the cache turned off.
- `batch_fits_the_memory` (no timing): the cap, 1 without memory, never growing with size, the batch fits and the
  next does not. Fails with the product buffers left out of the count.
- `half_powers_of_roof_and_gm_norm`: roof primes and composites found by GMP at m = 300 and 1000, the gm-norm
  primes of p = 1367, 3041, 10141, 27529 (up to 8,288 digits) and three gm-norm composites, roof numbers of about
  10,000 digits; verdicts as GMP says. Fails comparing r with 1 in place of N − 1.
- `third_powers_of_em_norm`: em-norm primes found by GMP up to p = 1500 with their first non-cubic base,
  a cubic-residue case (`NextBase`), composites with base 2. Fails with (N − 1)/2 in place of (N − 1)/3.
- `fermat_of_spiral_kinds`: gspiral, gspiral-mirror, gmult and espiral numbers built from their formulas, six
  probable primes among them, up to 12,339 bits; N = 1, 2, 3, 4. Fails without the small-N rule (N = 1 gives
  E = 0).
- `power_faults_are_caught`: mixed bases, random 3000-bit exponents; a digit changed in the blocks and one in the
  check's own steps are caught by the check, the top digit raised is flagged; each job then GMP's. Fails with the
  check's comparison removed.
- `power_first_steps_at_100k_digits`: 300 steps with bases 3, 2^31 − 1 and 7 at about 332,000 bits (D = 2^14),
  including a roof number: equal to GMP.

**Not covered:** the convenience functions choose no base themselves (the Jacobi −1 base and em-norm's next base
stay the caller's, as in kt-core); one batch takes one D, so a batch mixing very different sizes pays for the
largest; the cache's key includes the batch, so a new batch size builds again; nothing here is wired into kt-core
or kt-cli; no new timing was taken (the card was shared).

### Wired into the hunts (0.8.0, in preparation)

**What is wired.** `kt_core::device::GeneralDevice` (reached by `FermatDevice::general()`, None by default) is the
interface: `takes(bits, a)`, `batch(bits)`, and three batch calls in plain numbers — `fermat3` (per N: probable
prime, counts), `half_power` (per (N, a): a^((N−1)/2) ≡ −1, counts) and `third_power` (per (N, a): c =
a^((N−1)/3), counts). `kt_gpu::general::GeneralCardDevice` is the card behind it (the batch calls of the section
above, the batch from `general_batch` at the largest hunt base, 1000), with `check_general` (48 steps x ← x²·a^bit
against GMP on the hunt's largest numbers with their bases) and `general_trial` (a batch's steps for about a second,
checked against GMP, scaled to a whole test; from the review whole tests where they fit). `kt hunt record --device gpu` takes all seven kinds:
- roof, gm-norm: the Jacobi −1 base chosen on the processor (`proth_base`, unchanged), the half power on the card;
- em-norm: the bases 2, 5, 7, 11, … in rounds; a base dividing N is found on the processor; c = 1 sends the number
  to the next base in the next round; the bases running out is the processor's error;
- the spiral kinds: Fermat to base 3 on the card for N ≥ 5 odd, everything else on the processor.
A card "prime" is never recorded on the card's word: for the sparse kinds the certificate is written, read back and
checked by GMP over the whole exponent (`prove_find`, unchanged), for the spiral kinds Fermat's test is run once
with GMP before the elliptic-curve proof; a disagreement stops the hunt with an error in plain words and records
nothing for the number. A "composite" rests on the Gerbicz–Li check, as for the base kinds: a device that answered
"composite" for a prime would lose the prime without a sign, which no hunt can see; the check is what guards it.
Refused numbers (`takes` false), flagged or failed lanes (already answered by GMP inside the engine) and every number
of a batch whose call errs are counted in the session's `card_to_processor`; the decided ones in `card_tests`
(powers, so an em-norm number may count more than once). The record's `device` holds the trial's report of the session that made the hunt; the
settings, and so `reduce_resolved`, are left as on the processor, so a tag may be resumed on either device.

**Tests.** kt-core, with a GMP device behind the interface: each kind's hunt with the device equals the processor's
(finds, positions, certificates apart from the lines of the run, rejections, counts), also with refusals above a size
and with failing calls; a device that answers c = 1 for base 2 sends em-norm to later bases and the same primes are
proved; a device that answers "prime" for every number stops roof, gm-norm and gspiral hunts with the error. Each
was seen to fail with the code changed (the check of a card prime removed, the next-base rule broken, a failed call
not counted). kt-gpu `tests/general_hunts.rs`: the seven kinds on the card equal the processor (largest finds 25 to
527 digits), refusals above a size, the pre-hunt check up to about 10,000 digits and its refusal above the bound.

**After the review (0.8.0).** The counts are added per applied number (a target reached inside a batch, or an error,
no longer counts powers whose results were thrown away). A failed call or a short answer is said once with its
text (`card_error`); after three in a session the session leaves the card (`card_off`). The card's failed checks
feed `FailureRule` (three in a row, ten per session), in the sparse, spiral and base hunts. A sparse card prime is
first checked in memory with GMP (`verify_sparse_certificate`): only a failed check there is a disagreement; a
failure to write or read the certificate is handled as on the processor. The record's `device` is set when the
hunt is made, as in the base hunt. `general_trial` makes whole tests when one fits in about three times its time
(a rate measured), else estimates from part of a test, which `kt estimate` labels and the window does not keep.
The fields that may differ from a processor's hunt are pinned in the tests (`gmp_general::comparable`), which
compare everything else: stop and resume on either device, a target reached inside a batch, short answers, failed
and flagged lanes, a wrong em-norm prime (a cube root of one modulo 3^41 + 3^21 + 1 = 2337001 · 15606752580607) and a
resume on the processor after a disagreement.

**Not wired.** `--device auto` keeps the processor for these kinds (no comparison of rates yet); the FailureRule of
the K·2^m path (stop after repeated failed checks) is not applied here, each failure being answered by GMP and
counted; `settings.reduce_resolved` does not say `card`; the window's estimate does not measure the spiral kinds
(they are not estimated). No timing was taken as a fact (the card was shared).

### Left for later

- Batch sizes above 32 at small sizes; lengths between powers of two (D need not equal LEN/2: any D with 2D ≤ LEN
  works with the same kernels, which would save the carries' share but not the transforms').
- Saving a transform: the low half of T·N' and the high half of m·N are each only half of a full product.

## Three-term path (steps 2 and 3)

Built 12 December 2026 in `generator/kt-gpu/src/sparse.rs` and `sparse.cl` (crate `kt-gpu`), and wired into the
card's general device the same day (below). The general engine's Gerbicz–Li chain was moved into
`general::checked_chain` (a trait `PowerChain`), which both paths use. An independent review then found a hole in
that check, older than this path and shared by both: it is closed in "The check made true" below, which changed
the general engine's behaviour for small numbers and short exponents.

### The check made true (both engines)

- **The hole.** The blocks were t = round(√(bits/cost)), so t = 1 for exponents below about 1.5·cost bits (about
  90 bits in the general engine, 225 on this path). With t = 1 the check's L steps start from d_0·a^0 = 1 with the
  bits of S = E: they are the chain itself, step for step. An error that repeats (a wrong tap, a kernel or compiler
  fault, a broken unit) repeats in both and the check passes: a wrong verdict could come back unseen. The test
  `systematic_faults_are_caught` showed it before the fix: at 64 bits (general) and 68 bits (gm-norm p = 67) a digit
  changed before every step gave a wrong residue counted as checked.
- **Two different computations** (`general::chain_blocks`). Now t ≥ 2 and L is shorter than every exponent of the
  batch (t is raised where needed). Then some chunk c_i with i < t − 1 is not zero, so S_lo differs from the last
  chunk c_(t−1): the check's L steps differ from the chain's last block in their bits (and as a rule in their start).
  `checked_chain` refuses blocks that do not meet this. An exponent shorter than `EXP_MIN_BITS` = 16 bits is made
  with GMP (a few products; a fallback), so a mixed batch never needs a huge t.
- **The base enters the identity.** With the first fix alone the test still failed for a wrong factor (base 4
  where 5 or 7 is due, at every step): a card that multiplies by a wrong g everywhere computes a true power of g,
  and a check whose every factor is the card's passes unless S_hi ≠ 0. And the hunts' exponents are sparse
  ((N − 1)/2 of gm-norm p = 67 is 2^66 + 2^33), so S_hi = 0 is common. Now the processor makes a^s, s the lowest
  `CHECK_BASE_BITS` = 20 bits of S_lo (or 2^z where those are zero and S_lo reaches 2^z; where S_lo is 0, S_hi ≥ 1),
  and the card's check steps take the bits of S_lo − s. A wrong factor g then passes only where (a/g)^(S_hi·2^L + s)
  ≡ 1 (mod N). The cost is one power of 20 squarings with GMP per number, next to the a^(S_hi) already made.
- **The floor.** N of fewer than `general::MIN_BITS` = 64 bits goes to the processor: a wrong pair of residues
  agrees modulo N by chance about once in N, so the floor keeps that below 2^−63. Refused alike by
  `sparse::lane` / `plan` / `takes`, the entry points of both engines (`power_checked_general`,
  `power_checked_sparse`, both `half_power_batch` and `third_power_batch`; one refused number refuses the whole
  call, in both), and the device's `takes(bits, a)`; `fermat_batch` decides such numbers on the processor
  (counted as fallbacks), as it did for N below 5.
- **Smallest and largest accepted.** General engine: N from 64 bits up to its bound at D = 2^23, 251,658,237
  bits with base 3 and 251,658,206 bits with base 2^32 − 1 (about 7.6·10^7 digits; printed by `largest_sizes`). Three-term
  path: N from 64 bits (gm-norm p ≥ 65, em-norm p ≥ 41, roof m ≥ 32 with k below 2^31) up to the sizes in
  "Largest sizes accepted" below.

### Design as built

- **Step 2, the checked power.** `power_checked_sparse(card, &[PowerJob], batch)`: a^E mod N for any E ≥ 1 and a
  base per number, x ← x²·g^bit, under the same Gerbicz–Li check as the general engine (the identity holds with g in
  place of 3). A base sharing a factor with N, or an exponent below 16 bits, goes to GMP before the chain (a
  fallback), as there; an empty call gives an empty result, as there.
- **Lanes only from the bound.** `SparseChain::with_lanes` makes every lane again from its shape, w and base
  (`lane`) and refuses one that differs (a lane changed by hand would run outside the proved bound).
- **The multiple.** Each number is c0·N = Y² − τY + υ, Y = β^h: roof (β = 2, h = m, τ = k, c0 = υ = 1), gm-norm
  (β = 2, h = (p + 1)/2, τ = 2s, c0 = υ = 2), em-norm (β = 3, h = (p + 1)/2, τ = 3s, c0 = υ = 3). With B = β^w,
  D = ⌈2h/w⌉, f = wD − 2h < w and h + f = wQ + r (r < w): M = β^f·c0·N = B^D − t·B^Q + u, t = τβ^r, u = υβ^f, and
  Q = D/2 + (f − 2r)/(2w) ≤ D/2. D is not a power of two: the transform is the least power of two from 2L. The
  card keeps a residue modulo M; the processor reduces modulo N when it reads one (N divides M, checked exactly when
  a chain is made).
- **The residue** is L = D + K signed digits base B, every digit at most hd in size (hd = ⌊B/2⌋ plus a few).
  Places D to L − 1 hold what the carries put there: nothing is wrapped. That is the answer to the design's first
  risk: there is no carry past the top to fold back (with t of up to w bits a folded carry would not be a digit).
- **One step**: the three-prime transform squares the L digits (2L − 1 coefficients); `sfold` rebuilds each
  coefficient (centred Garner) and writes, for p < D, e_p = f·Σ mult·c_(p+shift) over the lane's *taps*, then
  `scarry` cuts each e_p into K balanced digits and carries in two parallel rounds. So a step is one forward and one
  inverse transform and two light kernels, against the general engine's three of each and three carries.
- **Taps.** X^D ≡ S(X) = t·X^Q − u (t and u in balanced digits base B, so every coefficient of S is at most B/2 and a
  roof k up to 2^62 is a few digits). X^j mod M for j from D to 2L − 2 is worked out on the processor by events (a
  term that reaches D is replaced by its multiple of S; at most three levels, since Q ≤ D/2 and j < 2D + 2K) and
  stored as runs (shift, lo, hi, mult): e_p takes mult·c_(p+shift) for lo ≤ p < hi. A gm-norm or em-norm lane has
  about ten runs, a roof with a large k a few dozen. Multipliers are kept in 128 bits (products of up to three
  coefficients of S); the kernel works modulo 2^128, exact by the bound.
- **Batches.** One batch has one B (so one w) and one transform length; each lane has its own D, Q, K, hd, taps and
  base. `half_power_batch` and `third_power_batch` (the same signatures and `Outcome` types as the general engine's)
  find each number's form from N (`Shape::of`), plan it alone (the shortest transform, then the largest w), group
  numbers whose plans agree (β, length, w) and run each group in batches of `sparse_batch` (memory, at most 32,
  sized from the group's largest tap count; it first assumed 64 taps per lane, which a roof with more would have
  overrun). So numbers of about one size share a batch and none pays for a much longer transform.
- **In the hunts.** The card's general device (`GeneralCardDevice`) sends each number of a `half_power` or
  `third_power` call that `sparse::takes(n, a)` accepts to the three-term path and the rest to the general engine,
  the results in the caller's order and the counts as before; `fermat3` (the spiral kinds) stays on the general
  engine. Its `takes(bits, a)` is true from 64 bits to the general engine's limit, and every number in that range
  is taken by one engine or the other; numbers the three-term path alone could take above that limit are not
  claimed.
  No change in `kt-core` or `kt-cli` was needed.

### The bound and its proof (`sparse::lane`)

All in integer arithmetic; a number, w or base it does not cover is refused (an error in plain words).

Let the input digits satisfy |x_i| ≤ hd, i < L. Write n_j = min(j + 1, 2L − 1 − j), the number of products in
coefficient j of the square (0 outside [0, 2L − 2]); P = P1·P2·P3.

1. **Coefficients.** |c_j| ≤ n_j·hd² ≤ L·hd². Require L·hd² ≤ (P − 1)/2: then the centred Garner value (in
   (−P/2, P/2)) is c_j itself. Every digit is below P3 in size (B < 2^31), so a digit enters the transform as p + d.
2. **Reduction.** Σ_j c_j X^j ≡ Σ_(p<D) e'_p X^p (mod M) with e'_p = Σ_runs mult·c_(p+shift), since each run
   records the coefficient of X^p in X^j mod M (the processor's reduction is exact integer arithmetic). Then
   |e_p| = |f·e'_p| ≤ g·hd²·F(p), F(p) = Σ_(runs active at p) |mult|·n_(p+shift). F is a sum of functions linear
   in p except where a run starts or ends or p + shift passes L − 1, so its maximum over [0, D) is at one of the
   points 0, D − 1, lo − 1, lo, hi − 1, hi, L − 2 − shift, L − 1 − shift, L − shift (`f_max`). Require
   E = g·hd²·max F ≤ 2^127 − 1: every e_p is then exact in 128-bit two's complement, whatever the intermediate
   wraps modulo 2^128 (the sum of products is a ring computation).
3. **Carries.** A balanced split v = qB + r, r ∈ (−B/2, B/2], gives |r| ≤ hb = ⌊B/2⌋ and |q| ≤ ⌊(|v| + hb)/B⌋. K is
   the least count with K − 1 such splits taking E to at most hb; so every e_p is K digits, the last at most hb.
   The first round's sums s_j (j < D + K − 1) are at most K·hb; the second round's digits d_j = r(s_j) + q(s_(j−1))
   are at most hd' = hb + ⌊(K·hb + hb)/B⌋, for j < L = D + K (s_(L−1) = 0, so nothing lands at L). Σ d_j B^j =
   Σ e_p B^p exactly (each split keeps the value), so the output is ≡ x²·f (mod M).
4. **Induction.** Starting at hd = hb (the processor's digits) and K = 1, K is raised until the pieces of E (which
   grows with L = D + K) need no more, then hd' is computed; if hd' > hd the whole is done again with hd = hd'. The
   bound holds where this settles with K ≤ 8 and conditions 1 and 2 met; then every step of a sound card maps
   digits within hd to digits within hd, and no flag is raised. The kernels flag a last piece above hb, a digit
   above hd or a nonzero digit from L on (a fault), and a flagged number is tested with GMP.

**What the flag does not cover.** As in the general engine: a wrong value that still fits its pieces is not
flagged; the Gerbicz–Li check is what catches it.

### What the tests show (`kt-gpu/tests/sparse_card.rs`, `sparse.rs` unit tests)

- **Model against GMP**: random digits, every digit hd, every digit −hd and alternating signs, with and without the
  factor, for roof (k = 51, k = 370371, k = 2^61 + 3), gm-norm and em-norm at the smallest, a middle and the
  largest w: the output is ≡ x²·f (mod M), every digit within hd, every e_p within E, and the all-hd square reaches
  the coefficient bound L·hd² (so condition 1 is tight, not slack).
- **The bound's maximum**: `f_max` equals the maximum of F over every place for D from 4 to 80, both for taps of
  real forms and for 200 arbitrary tap lists per D.
- **Taps**: a random vector of 2L − 1 coefficients and its reduction by the taps are congruent modulo M (GMP),
  for each test form at four w, and M = β^f·c0·N exactly.
- **Card against model, word for word**: every digit after several steps, the factor on and off, transform lengths
  64 to 524,288 (gm p = 2,000,003, about 602,000 digits, the longest).
- **Steps against GMP**: mixed sizes in one batch, and 2,000 steps at about 100,000 digits (gm p = 332,201, roof
  m = 166,111, em p = 209,597) equal to GMP's x²·g^bit.
- **Verdicts against GMP**: known primes and composites of each kind (gm p 1367, 3041, 10141 and neighbours; roof
  m 300, 1000, 5000; em-norm numbers, p 41 to 1,500, bases 2 and 5), and at some thousands of digits: gm
  p = 27,529 (8,288 digits, prime, base with Jacobi symbol −1), roof m = 16,610, em p = 6,007.
- **Faults**: a digit changed by +1, by −5 and by 2^30 (twice hd) in mid-chain are each caught by the check (one
  Gerbicz–Li failure, counted as `gerbicz_failures` 1; the number is then computed with GMP and takes GMP's
  residue, while `fft_fallbacks`, which counts flagged lanes and shared factors, stays 0) and every residue still
  equals GMP's; every
  digit near ±2^31 in a lane whose K pieces barely hold its bound is flagged by card and model alike, while the
  lane beside it is not flagged and equals the model.
- **Refusals**: w out of range, a base of 2^32, a batch mixing β = 2 and β = 3, a number of none of the three
  forms (by `takes`, `power_checked_sparse` and `half_power_batch`), and sizes past the length cap.
- **Added after review** (`systematic_faults_are_caught` in both test files, and the rest in `sparse_card.rs` and
  `sparse.rs`):
  - a systematic fault in one lane for every step (one digit's bit cleared or the digit negated before each
    square, or the lane's base replaced by another) at the smallest accepted size and larger ones (general: 64,
    65, 200 and 2,000 bits; three-term: gm p 67, em p 41, roof m 33 and gm p 1,367, em p 1,033, roof m 1,000):
    one Gerbicz–Li failure in that lane, none in the other, every residue equal to GMP's;
  - bases near 2^32 (2^32 − 5 and 2^32 − 1) on the model (g up to 2^32 − 5 in every model test) and the card;
  - inputs searched to drive the fold toward its bound with mixed signs (`worst_input`): for some lanes they beat
    the all-hd input, and every e_p stays within E on the model and the card;
  - roof with k near 2^62 at m = 100 to 100,000 (planned, held against GMP; on the card at m up to 10,000) and with
    k near 2^m at m = 50, 61, 62 (refused by the bound: they go to the general engine);
  - an empty call, a base sharing a factor with N, a base above N, a short exponent, a number below the floor and
    such a number among others, a lane changed by hand (refused by `with_lanes`), a batch sized from a lane's real
    tap count;
  - card against model at transform length 2^21 (gm p = 28,999,999, about 8.7 million digits, a few steps).
- **In the hunts** (`general_hunts.rs`): gm-norm, em-norm and roof hunts on the card's device equal the
  processor's finds, and a test counter shows the three-term path ran each tested number; the other kinds' rows
  start at 64 bits.
- **Seen to fail.** Each guard was broken on purpose and the test watching it failed, then the code was restored:
  the factor multiply removed from `sfold` (card against model fails at once); the second fold of a run in the
  taps dropped (taps test fails); `f_max` cut to tap starts only (not caught by real forms' taps, which is why the
  arbitrary tap lists were added; with them it fails); the flag write removed from `scarry` (flag test fails).
  After review: the systematic-fault tests failed on the code before the fix in three stages (a repeat run let a
  wrong digit through at 64 bits; with t ≥ 2 a wrong base still passed; with the base's low bits on the processor a
  wrong base still passed for gm p = 67, whose exponent's low 20 bits are 0, hence s = 2^z). The floor, the
  re-made lanes, the empty call, the tap sizing and the routing counter were each broken on purpose and their tests
  failed.

### Rough timings (unregistered; shared card and processor)

Milliseconds per modular squaring per number, gm-norm with base 3 and no factor, best batch of 1 to 32 on each
card path, test `timing_probe` (release build, run once by hand, 12 Dec 2026):

| Size | Three-term (batch, length) | General engine | GMP, one thread | General / three-term | GMP / three-term |
|---|---|---|---|---|---|
| p = 33,223 (10,000 digits) | 0.0012 ms (32, 4,096) | 0.0030 ms | 0.140 ms | 2.5 | about 115 |
| p = 332,201 (100,000 digits) | 0.0156 ms (32, 32,768) | 0.0224 ms | 12.0 ms | 1.4 | about 770 |
| p = 3,321,937 (1,000,000 digits) | 0.063 ms (2, 262,144) | 0.248 ms | 86.6 ms | 3.9 | about 1,370 |

These figures are rough and unregistered, and they time squaring steps only. Other agents were building and
testing on the same machine: GMP took two to four times as long as in the 11 December run above, so the GMP
columns are not reliable and should not be quoted; the card-against-card column is the fairer one. The
100,000-digit case gains least because its general transform happens to fit its length well. They were taken
before the check was made true (t ≥ 2 blocks cost a little more check work for short exponents; the steps are the
same). Not measured: a full verdict end to end (transfers, check blocks, reading back). The general engine's figures here
are about half those of the 11 December table above, and the three-term figure at a million digits is better
than the count of transforms alone explains; neither difference has been explained, so no figure of this table
is to be quoted until a registered test with the card free has repeated it.

### Largest sizes accepted

`L_MAX` = 2^23 digits (a transform of 2^24) is the length cap; within it the bound holds for every size, and the
plan takes the largest w that keeps the shortest transform. Test `largest_sizes` finds by bisection the largest h
accepted for base 3 and base 2^32 − 1 for each kind and checks each is past a million digits and the next size is
refused. The length cap, not the bound, is what stops each kind:

| Kind | Base 3: largest h (digits) | Base 2^32 − 1: largest h (digits) |
|---|---|---|
| roof (k = 3) | m = 117,440,610 (about 7.1·10^7), w = 30, K = 3 | m = 116,228,288 (about 7.0·10^7), w = 29, K = 4 |
| gm-norm | p = 243,269,761 (about 7.3·10^7), w = 30, K = 5 | p = 232,456,575 (about 7.0·10^7), w = 29, K = 4 |
| em-norm | p = 158,331,067 (about 7.6·10^7), w = 19, K = 5 | p = 127,506,947 (about 6.1·10^7), w = 19, K = 4 |

(These are sizes the bound proves; nothing near them was run here. The largest run was about 602,000 digits for
word-for-word checks and about 100,000 digits for 2,000 steps against GMP.)

### Left for later

- Sizes above the general engine's limit that only the three-term path could take are not claimed by the device's
  `takes(bits, a)` (it has no number to look at); claiming them needs a change of the interface in kt-core.
- The wrong-base part of the check is probabilistic: it relies on S_hi·2^L + s being nonzero, which `checked_chain`
  ensures, and on the wrong base's power differing from the right one's, as in any Gerbicz–Li check.
- A fused fold-and-carry kernel, and a two-prime transform for small sizes where L·hd² is far below P.
- `PRODUCT_COST` (used to choose the check block) is a guess, not measured.
- The flag is reachable only by gross faults: the bound leaves little room between hd and the K pieces' capacity
  for some plans and much for others; the Gerbicz–Li check is what guards the rest.
