# New mathematical ideas for more proved primes per unit of work: a strict look

Written 10 Dec 2026. Open research with small checks on the processor only (Python 3.11 with gmpy2, each run under
two minutes, numbers of 180 to 240 digits). Nothing here is built into `kt`.

**Labels.** **[proved]** short algebra given or standard; **[cited]** source named; **[computed]** a run made for
this note, code inline; **[estimate]** my arithmetic, not measured. Verdicts are one of: *new and promising*,
*known already* (with the source), *does not work* (with the reason).

**What was read first, so as not to repeat it:** `stage2_novel_ideas.md` (the ledger), `new_prime_forms.md`,
`prior_work.md`, the headings of `TESTS.md`, and the code paths of the checked Fermat test and the proofs.
Ideas that the ledger has already rejected are only touched where this note adds a measured number or a new
argument; they are marked "ledger".

**The frame.** After a sieve to B, a survivor of size N is prime with probability about e^γ·ln B / ln N, and
tests per find follow from that. Only three things raise finds per joule: cheaper tests, a deeper or cheaper
sieve, or information that changes the probability that a sieved candidate is prime. Each idea below is put
against one of the three.

---

## 1. Does anything about K change the chance that a sieved candidate is prime?

**Claim tested.** Some cheap property of K (many small prime factors, smooth K, a large prime factor, K modulo
small numbers) or of the neighbour N + 2 changes P(N prime | no factor below B) for N = K·2^m − 1.

**Argument.** For an odd prime p, p | N exactly when K ≡ 2^(−m) (mod p), one class of K. If p | K, then
N ≡ −1 (mod p), so p cannot divide N. For p < B this is already done by the sieve, so it changes nothing among
survivors. For p > B dividing K, the chance that N is free of p rises from 1 − 1/p to 1, a factor p/(p − 1).
So the whole effect of K's factorisation after the sieve is at most

  Π over p | K, p > B of p/(p − 1)  ≤  (1 + 1/B)^(log K / log B)

which is below 1 + 10^(−11) for 40-bit K and B = 2^40 [proved]. A K chosen "rich" (divisible by many primes)
only helps for primes below the sieve depth, where the sieve does the same job. This is the project's earlier
lesson in algebraic form; it is also what the Bateman–Horn heuristic says for a linear polynomial in K, whose
constant has only local factors [cited: the Bateman–Horn survey in `prior_work.md`].

**Experiment E1** [computed]. m = 800 (about 241 digits), all odd K < 4·10^6, sieve with every prime 3 ≤ p < 2^15,
then a base-3 Fermat test of every survivor.

```python
for p in ps:                                   # sieve over K for N = K*2^m - 1 (and the +1 side)
    r = pow(pow(2, m, p), -1, p)               # K = 2^-m kills N-, K = -2^-m kills N+
    alive[r::p] = bytes(len(range(r, KMAX + 1, p)))
...
pr = powmod(3, N + 1, N) == 9                  # Fermat test of the -1 side
```

Result: 216,189 survivors, 7,052 probable primes, rate 0.03262 against the model's 0.03254.

| group of survivors | survivors | primes | rate ± 1 s.e. |
|---|---|---|---|
| ω(K) = 1 | 20,221 | 710 | 0.0351 ± 0.0013 |
| ω(K) = 2 | 68,710 | 2,159 | 0.0314 ± 0.0007 |
| ω(K) = 3 | 81,828 | 2,683 | 0.0328 ± 0.0006 |
| ω(K) ≥ 4 | 45,430 | 1,500 | 0.0330 ± 0.0008 |
| largest prime factor of K ≤ 100 | 7,929 | 248 | 0.0313 ± 0.0020 |
| largest prime factor in (100, 2^15) | 130,228 | 4,340 | 0.0333 ± 0.0005 |
| largest prime factor > 2^15 | 78,032 | 2,464 | 0.0316 ± 0.0006 |
| 3 \| K | 108,211 | 3,535 | 0.0327 ± 0.0005 |
| 3 ∤ K | 107,978 | 3,517 | 0.0326 ± 0.0005 |
| N mod 5 = 1, 2, 3, 4 | about 54,000 each | 1,770 / 1,773 / 1,774 / 1,735 | 0.0327 / 0.0328 / 0.0329 / 0.0321 |
| N + 2 also survived the sieve | 15,332 | 519 | 0.0339 ± 0.0015 |
| N + 2 did not survive | 200,857 | 6,533 | 0.0325 ± 0.0004 |

Twelve groups, no departure beyond about 2.5 standard errors (the largest, ω(K) = 1 against ω(K) = 2, is what
twelve comparisons produce by chance about once in a few runs).

**Control E1b** [computed]: the effect is real below the sieve depth and gone above it. m = 601, K = Q·(odd j),
300,000 values each, with Q = 31·37·41·43·47 = 95,041,567 against Q2 = 95,041,571 (a prime above 2^15).

| sieve depth | rate with Q | rate with Q2 | ratio | predicted |
|---|---|---|---|---|
| 30 | 0.0162 | 0.0139 | 1.164 | 1.139 = Π p/(p − 1) |
| 2^15 | 0.0419 | 0.0406 | 1.031 ± 0.038 | 1.000 |

The two families have exactly the same probable primes (1,536 and 1,320) at both depths; only the number of
survivors changes. The richer family gives 13% more primes per candidate (supply) and the same primes per test.

**Twins** [computed, E1 data]. Among the 15,332 K (3 | K) whose two sides both survived, P(N₊ prime) = 519/15,332
= 0.0339 and P(N₊ prime | N₋ prime) = 22/519 = 0.042 ± 0.009: no detectable coupling, as the ledger (§1d)
argued.

**Verdict: does not work; known in substance** (Bateman–Horn; the project's own T14). Decided by: rates within
noise across all groups; control 1.164 before the deep sieve, 1.031 ± 0.038 after it.

## 2. Information hidden in the Fermat chain itself

**Claim.** Some residue part-way along the chain (x_j = 3^(K·2^j) mod N), or a gcd with it, lets a composite be
rejected early, or tells a prime apart before the end.

**Argument** [proved].
- For a prime N₋ = K·2^m − 1 (≡ 3 mod 4), x_(m−1) = 3^((N+1)/2) = ±3 and x_(m−2) = ±√(±3). Recognising x_(m−2)
  needs √3 mod N, and the only way known to get it is 3^((N+1)/4): the same exponentiation. So no residue
  before the end carries a cheap verdict. This is why no early abort exists for Fermat, Proth or LLR tests (the
  ledger, §2, found none published).
- A gcd(x_j − 1, N) is a P−1 step with exponent K·2^j: it finds a factor p only if ord_p(3) divides K·2^j, which
  for p > 2^40 happens for a vanishing share of primes. And a factor of a number the test will call composite
  anyway saves nothing.
- Any cheap function that correlates with primality after the sieve would have to be non-local (local
  information is what the sieve uses up). The only non-local functions known to correlate are the
  exponentiations themselves.

**Verdict: does not work** (no experiment needed beyond §1; the argument is complete for the chain).

## 3. Sharing the exponentiation across many K at one m

**Claim.** Tests of n candidates at one m share 2^m, so one chain modulo the product of the n moduli (with a
remainder tree at the end) could cost less than n chains.

**Argument.** The squarings are modulo different numbers, so the only sharing possible is to work modulo
M = N₁···N_n: one squaring of an n·s-bit number in place of n squarings of s bits. Multiplication cost grows
faster than linearly, so M(n·s) ≥ n·M(s), and the remainder tree is extra [proved for any super-linear method].
The shared prefix, the squarings before 3^(K·2^j) exceeds N, is about log₂ m ≈ 15 of 33,000 squarings at
10,000 digits: 0.05%. Fiat's batch RSA does many exponentiations for the price of one, but with one modulus
and different exponents (roots), the opposite case [cited: Fiat, J. Cryptology 10 (1997), seen as a search
result].

**Experiment E4** [computed]: GMP squaring of random numbers, best of five rounds.

```python
for n in (1, 2, 4, 8):
    a = best(sq(33180, n))      # n squarings of 33,180 bits (10,000 digits)
    b = best(sq(33180 * n, 1))  # one squaring of n times the size
```

| n | n separate squarings | one squaring of n× size | ratio |
|---|---|---|---|
| 2 | 102.9 µs | 186.5 µs | 1.81 |
| 4 | 265.9 µs | 511.2 µs | 1.92 |
| 8 | 430.5 µs | 1,059.8 µs | 2.46 |

**Verdict: does not work; ledger agreed** (§2 "Sharing squarings across K"). New here is the measurement: the
product modulus costs 1.8 to 2.5 times more, before the remainder tree.

## 4. One chain for both members of a twin

**Observation** [proved]. The two Fermat tests of a twin need the same power: N₋ + 1 = N₊ − 1 = K·2^m, so
3^(K·2^m) is wanted modulo N₋ and modulo N₊, and one chain modulo N₋·N₊ = K²·2^(2m) − 1 (itself of the form
K'·2^m' − 1, so `kt`'s special reduction applies) gives both.

**Cost.** m squarings of a 2m-bit number: about 1.8 times one test by E4 (n = 2), against 1.0025 tests per
candidate for the order used now (the +1 side is tested only for the 1 in about 400 candidates whose −1 side
is a probable prime at 10,000 digits).

**Early rejection of a pair cheaper than testing N₋ alone:** any such test would also decide that N₋ is
composite in most cases (99.75% of pairs fail on N₋), so it would be a probable-prime test of N₋ cheaper than
an exponentiation, which §2 rules out for this kind of number [argument, not a proof].

**Verdict: does not work; ledger agreed** ("One chain modulo the product of both sides"). Decided by 1.8 against
1.0025.

## 5. Square K with odd m: half the primes can never divide

**Claim.** With K = c² and m odd, N₋ = 2y² − 1 and N₊ = 2y² + 1 with y = c·2^((m−1)/2). A prime p | 2y² − 1
needs 2 to be a square modulo p, so p ≡ ±1 (mod 8); p | 2y² + 1 needs −2 to be a square, so p ≡ 1, 3 (mod 8).
So for twins a quarter of all primes (p ≡ 5 mod 8) can divide neither side, half can divide only one side, and
only p ≡ 1 (mod 8) need both [proved]. Could a sieve that skips those primes go deeper for the same work?

**Experiment E2** [computed], m = 601, 300,000 odd c against 300,000 odd K, −1 side.

```python
def sq(p, r):                                  # classes of j with (2j-1)^2 = 2^-m (mod p)
    if pow(r, (p - 1) // 2, p) != 1: return [] # p = 3, 5 mod 8: no class at all
    s = next(x for x in range(p) if x * x % p == r)
    return list({((y + 1) * pow(2, -1, p)) % p for y in (s, p - s)})
```

- Primes p ≡ 3, 5 (mod 8) below 2^15 that can divide c²·2^601 − 1: **0**.
- After the sieve to 2^15: 19.9% of square candidates survive against 10.8% of plain ones (1.85 times the
  supply), but the rate of primes among survivors is 0.0424 against 0.0431, ratio **0.985 ± 0.034**.

**Cost of the sieve.** Each prime that can divide needs a square root modulo p of 2^(−m): about log₂ p ≈ 45
modular squarings for p ≡ 3 (mod 4), more by Tonelli–Shanks for p ≡ 1 (mod 8), against about log₂ m ≈ 20 for
2^(−m) alone. For twins: a quarter of primes free, half at about 45, a quarter at about 100 (two roots),
average about 47 against 20: **about 2.4 times the work per prime** [estimate]. At equal sieve time the depth
falls by that factor and tests per twin rise by about 2·ln 2.4 / ln B ≈ 5% at B = 10^15 [estimate].

**Verdict: does not work** for finds per joule (gain only in supply per K, which is not short). **Known in
pieces:** the factor law for 2x² ± 1 is classical [cited: the sieve for 2n² − 1 in Project Euler problem 216
write-ups, and OEIS A058529]; the cost of sieving over c for K = k·c² is in the ledger (§1a). The new piece is
the skipped quarter of primes for twins, which does not pay for the square roots.

## 6. Proofs read from the checked chain

**What `kt` does now** (read from the code): every candidate gets a checked Fermat test to base 3 (Gerbicz
check), and a probable prime then gets a separate proof: Proth for K·2^m + 1, LLR (Rödseth start) for
K·2^m − 1, with GMP or the fast chain.

**The +1 side (Proth and twin kinds)** [proved, Proth 1878]. If the chain of the +1 member is run with a base a
for which the Jacobi symbol (a/N) = −1, its residue one squaring before the end is a^((N−1)/2), and ≡ −1 is
Proth's proof. The chain is pure squaring after a^K, so the Gerbicz check covers it unchanged. Only the start
value changes, and on the card and in the vector chain each lane already has its own start value (3^K differs
per lane).

**Experiment E6** [computed], m = 700, smallest base a ≥ 3 with (a/N) = −1 over candidates free of 3 to 13:

| kind | candidates by smallest base a | residue −1 found | of which prime (GMP) |
|---|---|---|---|
| proth, K odd | a = 3: 3,837, 5: 1,918, 7: 958, 11: 477, ... largest 53 | 85 | 85 |
| twin +1 side, 3 \| K | a = 5: 5,754, 7: 2,875, 11: 1,439, ... largest 59 | 127 | 127 |

Base 3 is a Proth witness for half of the Proth-kind candidates and for **none** of the twin +1 sides (3 | K
gives (3/N₊) = +1), so the per-candidate base is needed.

**The −1 side.** Base-3 Fermat cannot give the LLR proof. Running LLR itself as the test, checked by the
Gerbicz–Li method, is how PRST does it [cited: PRST's README, https://github.com/patnashev/prst, and Prime-Wiki,
"Gerbicz error checking", https://rieselprime.de/ziki/Gerbicz_error_checking].

**Gain.** One test per find: about 1/470 (0.2%) of the work at 10,000 digits for single primes with B = 2^40, and
less at larger sizes where finds need more tests. It matters more where the proof runs on GMP: T39 measured
about 17 minutes per GMP proof at 100,448 digits on one thread against under a minute for a fast test; with
about 3,800 tests per single prime at that size (B = 10^15), the proof is about 1–2% of the energy per find
[estimate], and it delays every find. At 500,000 digits a GMP proof would take a day or more (the ledger, S8).

**Verdict: known already** (Proth's theorem as used by LLR, LLR2 and PRST); small but certain for `kt`, and it
removes the GMP proof for the +1 member at every size, which is the S8 problem for the Proth kind.

## 7. Twins from primes others have already proved

**Idea.** Every proved K·2^m − 1 prime in public lists is a twin candidate costing one test of K·2^m + 1, with
about 2/ln N (times its local factor) chance: at 100,000 digits about 1 in 100,000 per known prime, but at a cost
of one test each, not millions of tests per twin.

**Check.** Prime-Wiki's pages per k record twin checks for the found Riesel primes ("twin at n = …, checked to
n = …"), and the Twin Prime and Sophie Germain searches tested both sides by design [cited:
https://rieselprime.de/ziki/Twin_prime_least_k and the per-k pages; Wikipedia, "Twin Prime Search"]. So this
is routine. **Verdict: known already** (search practice, not mathematics).

## 8. Two small sieve variants

- **Even K at one m sieves m + 1, m + 2, … for free** (K = K'·2^j is K' at m + j) [proved]. The cost per deep
  prime is the same as for a wider odd-K range, which the ledger (§4b) already says is free. **No gain; ledger.**
- **Algebraic factors.** K a square with m even makes N₋ a difference of squares; K a cube with 3 | m factors
  both sides; these survive any sieve. Their share of a range of R values of K is about R^(−1/2) (10^(−6) at
  R = 10^12) [proved]. Sieves such as srsieve remove them [from memory, not re-checked]. **Negligible; known.**

## 9. Choice of m and K windows

For each odd p the twin sieve strikes exactly the two classes K ≡ ±2^(−m) (mod p), whatever m is, so the share of
survivors per K is the same for every m (apart from 3, which forces 3 | K) [proved]; E1's rates match the model
to 0.3%. What remains is the cost of the arithmetic: m just under a transform length (known, ledger §4c) and
K's word count in the fold (an engineering question, not measured here). **No new lever found.**

---

## Summary

| # | idea | lever | deciding number | verdict |
|---|---|---|---|---|
| 1 | K's factorisation / smoothness after the sieve | probability | groups 0.031–0.035 vs model 0.0325; control 1.164 → 1.031 ± 0.038 after deep sieve | does not work; known in substance |
| 2 | early verdict or factor from the chain's residues | probability | recognising x_(m−2) needs the same exponentiation | does not work |
| 3 | one chain modulo a product of n moduli | cheaper test | 1.81 / 1.92 / 2.46 times dearer (n = 2, 4, 8) | does not work; ledger |
| 4 | one chain for both twin members (same exponent K·2^m) | cheaper test | 1.8 vs 1.0025 tests per candidate | does not work; ledger |
| 5 | K = c², m odd: a quarter of primes skip, half one side | deeper sieve | primes per survivor 0.985 ± 0.034; sieve 2.4× dearer per prime → about 5% more tests | does not work; known in pieces |
| 6 | Proth base chosen per candidate: the chain is the proof | cheaper proof | 85/85 and 127/127; one test per find, 0.2% (fast) to 1–2% (GMP proof) | known; worth building |
| 7 | twin check of others' −1 primes | supply | routine on Prime-Wiki | known |
| 8 | even K / algebraic factors | sieve | share 10^(−6) | no gain; known |
| 9 | m and K windows | probability | share of survivors independent of m | no new lever |

**What I would build first.** Only one item is worth building, and it is not new: the per-candidate Proth base
for the +1 chain (§6), so that the checked chain of a Proth or twin +1 member is its proof. Expected gain: about
0.2% of the work per find with fast proofs, 1–2% where the proof would run on GMP, and no proof wait at record
sizes for the Proth kind. The −1 side needs LLR with the Gerbicz–Li check (as PRST), a larger build with the same
small gain.

**The honest conclusion.** None of the nine ideas gives a new way to find more primes per joule. The numbers
confirm the frame: after the sieve, nothing cheap about K, m or the neighbour moves the chance of a prime, and
no sharing of squarings across candidates or members beats doing them apart. The levers left are the known
ones: faster arithmetic, a deeper sieve (the card), and proofs that cost nothing extra.

## Searches made (10 Dec 2026, standard web search)

1. PrimeGrid twin check of found k·2^n − 1 primes: Wikipedia "Twin Prime Search", Prime-Wiki "PrimeGrid Sophie
   Germain Search"; no page on a current twin-check procedure.
2. Known Riesel primes tested on both sides: Prime-Wiki "Twin prime least k" and per-k pages recording twin
   checks.
3. PRST, Proth base with Jacobi −1, Gerbicz check, proofs: PRST on GitHub, Prime-Wiki "Gerbicz error checking"
   (check used by LLR, LLR2 and PRST for Proth tests).
4. Factors of 2x² − 1 ≡ ±1 (mod 8), square k with odd n: Project Euler 216 write-ups, OEIS A058529; nothing
   joining it to a twin sieve.
5. Batch modular exponentiation with one exponent and many moduli: Fiat's batch RSA and Bellare–Garay–Rabin
   batch verification (one modulus or verification only); nothing for primality tests.

Not reached: mersenneforum threads (not fetchable before), srsieve's documentation on algebraic factors.
