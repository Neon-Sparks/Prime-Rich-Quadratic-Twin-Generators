# Prior work

*Note of 8 Dec 2026: the project was split in two. The research on the best multipliers k for kn² − 1, kn² + 1
now lives in <https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2>, with its own copy of the notes that
concern it. This file is kept whole here, because the program's predictions of twin counts rest on the same
conjecture; the notes on the programs and methods of large prime searches are in `stage2_prior_work.md`.*

Checked on 2026-12-06 with web searches (standard mode). Only sources that actually appeared in the results are
listed. Descriptions of what each covers come from the search summaries and titles; I did not read the papers in full,
so the "relation" column is a judgement from that level of detail.

## Searches made

1. Twin primes of the form kn² − 1 and kn² + 1 with a Bateman–Horn constant.
2. Twin primes n² ± 1 / "k·n²" and near-square twin primes.
3. Bateman–Horn for pairs of quadratic polynomials and a best multiplier k.
4. N − 1 / N + 1 primality proofs (Pocklington, Brillhart–Lehmer–Selfridge, Morrison) for kn² ± 1.
5. Quadratic twin primes (n² + 1, n² + 3) and Hardy–Littlewood constants.
6. Tables of k that maximise prime density of kn² ± 1 (Shanks, Euler polynomial).

## Sources

### Bateman–Horn framework

- Bateman–Horn conjecture: heuristics, history and applications. arXiv:1807.08899.
  https://arxiv.org/pdf/1807.08899
  Covers: the conjecture, the constant as a product over primes using the number of roots mod p, history, uses.
  Relation: the general theory behind our C2(k). It does not treat kn² − 1, kn² + 1 as a pair.
- Bateman–Horn conjecture (Wikipedia). https://en.wikipedia.org/wiki/Bateman%E2%80%93Horn_conjecture
  Covers: statement; twin primes as the case x, x + 2. Relation: background only.
- Bateman–Horn conjecture (Encyclopedia of Mathematics).
  https://encyclopediaofmath.org/wiki/Bateman–Horn_conjecture
  Covers: statement. Relation: background only.
- First Hardy–Littlewood conjecture (Wikipedia). https://en.wikipedia.org/wiki/First_Hardy%E2%80%93Littlewood_conjecture
  Covers: twin-prime constant C2 ≈ 0.660161815. Relation: the normalisation we start from.
- Mean value one of prime-pair constants. arXiv:0806.1667. https://ar5iv.labs.arxiv.org/html/0806.1667
  Covers: prime pairs (p, p^k + 2r), k ≥ 2 (degree, not a multiplier); mean of the adjusted constants is one.
  Relation: different family (pairs with a prime and a polynomial in it); shows pair constants studied in general.
- Skolem meets Bateman–Horn. arXiv:2308.01152. https://arxiv.org/pdf/2308.01152
  Appeared in results for pairs of quadratics. Abstract read on arXiv, 7 Dec 2026 (v3 of 5 Aug 2026; Luca, Maynard,
  Noubissie, Ouaknine, Worrell): it is about the Skolem Problem for linear recurrences and builds a Universal
  Skolem Set of lower density at least 1/8, of density 1 under Martin's uniform Bateman–Horn conjecture.
  Full text (arXiv HTML) searched the same day: twin primes appear only as a special case of Bateman–Horn; the
  word "quadratic" does not occur. Relation: no overlap (nothing on kn² ± 1 or a best k). One point is useful to
  us: because the coefficients of its two linear forms grow with the range, it says the usual (fixed-polynomial)
  conjecture is not enough and assumes Martin's uniform version ("Hypothesis UH", coefficients up to a fixed power
  of the range). Our own predictions also apply Bateman–Horn with large coefficients: see the roadmap, §6, P11.
- Procounting measures and the Bateman–Horn conjecture. arXiv:2606.29250. https://arxiv.org/pdf/2606.29250
  Appeared in results. Abstract read on arXiv, 7 Dec 2026 (v2 of 29 Sep 2026; Demangos, Longhi, Saettone; 50
  pages): a profinite version of the Bateman–Horn conjecture over rings of S-integers, with a new "procounting
  measure". Full text (arXiv HTML) searched the same day: it works three classical cases as examples (primes in
  arithmetic progressions, ordinary twin primes x, x + 2, and Landau's x² + 1, with the usual local factors) and has
  one small numerical experiment on ordinary twin primes (residue classes modulo k!, k ≤ 10, primes to 10⁹).
  Relation: no overlap (nothing on the pair kn² ± 1, on a best k, or on finding large twins).

### Bounded gaps between primes (context only)

Read on 7 Dec 2026 at the author's request, to see whether anything there helps to find twins.

- Tao, "Polymath8b: Bounded intervals with many primes, after Maynard", blog post of 19 Nov 2013.
  https://terrytao.wordpress.com/2013/11/19/polymath8b-bounded-intervals-with-many-primes-after-maynard/
  How far it was read: about a third of the page word for word (the post itself and part of the comments), more
  only as an automatic summary, and the last part of the comments not at all.
  Covers: Maynard's method for bounded gaps. H_m is the least length such that infinitely many intervals of that
  length hold m + 1 primes; at that date H_1 ≤ 600 was proven outright and H_1 ≤ 12 under the Elliott–Halberstam
  hypothesis. The "sieve" is a proof tool (weights on all numbers), and all the computing is the optimisation of
  those weights and the search for narrow admissible tuples.
  Relation: nothing on finding or proving actual primes, on candidate forms, or on constants such as C2(k). It
  shows that close prime pairs exist without saying where one is. It needs about 50 linked forms to guarantee two
  primes, so it does not prove that our two forms give infinitely many twins. One shared idea: a set of forms is
  "admissible" if no prime divides one of them every time, which is the condition of our paper's §2.1.
- D.H.J. Polymath, "The 'bounded gaps between primes' Polymath project: a retrospective". arXiv:1409.8361 (v1,
  30 Sep 2014, 19 pages). https://arxiv.org/abs/1409.8361
  How far it was read: about half word for word (arXiv HTML), the rest as an automatic summary.
  Covers: an account of how the online collaboration was run, with sections by the participants. No new
  mathematics. It records the project's final result: infinitely many pairs of primes at most 246 apart.
  Relation: context only. For paper V2 see the roadmap, §6, P13: one sentence on where the twin prime question
  stands, citing the Polymath8b research paper itself after opening it (not the blog or this retrospective).

### Read and found unrelated

- Chidambaram, Mináč, Nguyen, Tân, "Fekete polynomials of principal Dirichlet characters". arXiv:2307.14896 (v2,
  11 Dec 2023). https://arxiv.org/abs/2307.14896
  Read on 7 Dec 2026 at the author's request. How far: the abstract page and the arXiv HTML word for word up to
  the start of Appendix A; the rest of the appendix and the reference list were not seen.
  Covers: the polynomials F_n(x) = sum of x^a over a < n prime to n: their cyclotomic factors, the non-cyclotomic
  part for n = pq, 3p and 5p, irreducibility and Galois groups (checked by computer for n < 10^4).
  Relation: none. The only x² + 1 in it is the cyclotomic factor Φ_4; there are no prime-pair constants, no choice
  of a multiplier, and no sieving or primality tests (its tests are for irreducible polynomials).

### Quadratic twin and prime-value results

- Twin primes in quadratic arithmetic progressions. arXiv:1710.07827. https://arxiv.org/pdf/1710.07827
  Covers: primes p = n² + 1 with p + 2 also prime (the pair n² + 1, n² + 3), per the search summary.
  Relation: the nearest quadratic twin-type family found; it is a different pair and has no multiplier k.
- Prime Values of the Euler Polynomial. arXiv:1912.05923. https://arxiv.org/pdf/1912.05923
  Covers: primes of the form n² + n + 41 and related counting. Relation: single-polynomial prime density, not a twin pair.
- Primes of the form n² + 1: OEIS A002496. https://oeis.org/A002496
  Covers: list of primes k² + 1 with pointers to Bateman–Horn; density constant about 1.3728.
  Relation: the k = 1 case for a single polynomial (Q alone), not a twin pair.
- Wolf, data on primes m² + 1 up to 10²⁰, arXiv:0803.1456. https://arxiv.org/pdf/0803.1456
  Covers: computed counts of primes m² + 1 compared with the conjectured counts. Relation: a check of the single-polynomial heuristic.
- Shanks, on numbers of the form n⁴ + 1, Math. Comp. 15 (1961). https://www.ams.org/mcom/1961-15-074/S0025-5718-1961-0120184-6/
  Covers: Shanks' work on Hardy–Littlewood counts for polynomial values (title and snippet only).
  Relation: early computational testing of such constants for a single polynomial.

### Twin prime records

- Twin Prime Search (Wikipedia). https://en.wikipedia.org/wiki/Twin_Prime_Search
  Covers: search for twin primes of the form k·2ⁿ ± 1. Relation: the family the later benchmark compares with.
- Twin Primes, The Prime Pages top 20. https://t5k.org/top20/page.php?id=1
  Covers: the largest known twin primes (all of the form k·2ⁿ ± 1). Relation: context for size.

### Proof methods for N − 1 and N + 1

- Pocklington primality test (Wikipedia). https://en.wikipedia.org/wiki/Pocklington_primality_test
  Covers: N − 1 test with a partly factored N − 1. Relation: the proof for Q = kn² + 1 with F = n².
- Brillhart, Lehmer, Selfridge, New primality criteria and factorizations of 2ᵐ ± 1, Math. Comp. 29 (1975).
  https://www.ams.org/journals/mcom/1975-29-130/S0025-5718-1975-0384673-1/
  Covers: generalised Pocklington theorem with a factored part between the cube root and square root of N; combined N − 1 and N + 1 criteria. Relation: the criteria we plan to use.
- Primality tests and prime certificates. arXiv:2203.16341. https://arxiv.org/pdf/2203.16341
  Covers: survey of tests including Pocklington and Morrison. Relation: reference for implementation.
- Atnashev (2023) on the Morrison test for k·2ⁿ − 1, as reported in a search summary (not opened). Relation: shows an N + 1 test applied to a multiplier form; not our form. I do not have a URL I can vouch for.

## What was not found

- No source with the Bateman–Horn constant for the pair kn² − 1, kn² + 1 (the formula in `docs/` is our own derivation from the general theory).
- No search or table of the best multiplier k for twin primes kn² ± 1, by number of digits or otherwise.
- No source on primality proofs specific to kn² ± 1 twin primes (the use of F = n² as the factored part is our own application of the standard criteria).
- Searches are limited: standard web search only, no library access, and I did not read the papers in full.

## Does a search like this exist?

None was found. The searches turned up the general Bateman–Horn theory, twin-prime records (all of the form k·2ⁿ ± 1),
single-polynomial work on n² + 1, one paper on the pair n² + 1, n² + 3, and the standard N ± 1 proof criteria, but
nothing that ranks multipliers k for the pair kn² − 1, kn² + 1, and no table by digits of k. This is the result of a
limited web search, not proof that no such work exists.

## The largest known twin primes (the Prime Pages' list, read 8 Dec 2026)

Source: The Prime Pages, "The Top Twenty: Twin Primes", https://t5k.org/top20/page.php?id=1, fetched on 8 Dec 2026
by a fetch agent that copied the table; I did not open the page of each prime. The list gives the smaller prime of
each pair. How far it was read: the one table, all twenty rows.

- The largest known twin is still 2996863034895·2^1290000 ∓ 1 (388,342 digits, Sep 2016).
- Second: 3756801695685·2^666669 ∓ 1 (200,700 digits, Dec 2011).
- Third: 152748736824915·2^480480 ∓ 1 (144,654 digits, Jan 2026).
- Further pairs of the form K·2^m ∓ 1 on the list: 15898321815·2^333645 ∓ 1 (100,448 digits, Jun 2025),
  65516468355·2^333333 ∓ 1 (100,355, Aug 2009), 1867513233·2^266698 ∓ 1 (80,294, May 2025),
  201926367·2^266668 ∓ 1 (80,284, May 2024), 160204065·2^262148 ∓ 1 (78,923, Jul 2021).
- **A correction to the section above:** the records are not all of the form k·2^n ± 1. Eleven of the twenty rows
  have another form, written on the page as b^16384 − b^8192 − 1 or b^8192 − b^4096 − 1 (72,000 to 144,605
  digits, found in 2024), and one is 9955858992 · 11111111 − 1 as the page prints it (115,721 digits, Apr 2025;
  I have not worked out what that notation stands for). I have not read how the other forms are searched or
  proved.
- What it means for this project: the smallest twin on the list has 71,298 digits. A twin of 10,000 digits is
  far from the list; one of 72,000 digits or more would enter it. T39 uses four of the K·2^m pairs as known
  primes to check `kt` at those sizes.

## Suggestions from two chat assistants, checked against our records (8 Dec 2026)

The author asked two other chat assistants (Gemini and ChatGPT) about pushing the search to 200,000-500,000
digits, and asked whether their points are relevant. Each point against what this project has measured or
already looked up. Nothing here is a new source; the assistants gave no references.

| Suggestion | Where we stand |
|---|---|
| Sieve deeper on the graphics card (to 10^12-10^13 and beyond) | Right in direction, and already planned (plan 2B, idea B2). Our CPU sieve already reaches 2^40 = 1.1·10^12. The gain is smaller than the "10 times" claimed: a sieve to depth B leaves a share of pairs proportional to 1/(ln B)², so 2^40 → 2^50 gives 1.56x and 2^40 → 10^17 gives 2.0x fewer tests (`stage2_novel_ideas.md` §4a: 1.35x at 10,000 digits, 1.8-2.0x at 70,000). |
| Use an IBDWT program (PRST, LLR, gwnum) and not a general big-number library for the tests | We do not use GMP for the tests: `kt` has its own transform with special-form reduction (about 5.9 times GMP's special reduction at 10,000 digits). PRST and PFGW are our yardsticks (T27, T39). At 10,000 digits `kt` makes 0.90 of PFGW's whole-PC rate; T39 (8 Dec 2026) found 0.57 at 20,000 and 0.10 at 50,000 digits. So for large twins today the suggestion is right in practice: the gwnum programs are faster there, and closing that gap is the open software question (T43). |
| Twins get rarer with size | Right: the chance per pair falls with (ln N)², so 2,500 times from 10,000 to 500,000 digits. The time estimate given ("weeks or months on one PC") is far off: about 2.7-5.4·10^8 tests per twin are expected at 500,000 digits (217,396 at 10,000 digits times 2,500, halved by a sieve to 10^17), and PFGW's measured whole-PC rate scaled from 50,000 digits is of the order of 0.005-0.008 tests/s there. That is of the order of a thousand years on this PC (our estimate). The 388,342-digit record took a shared project of many computers years. |
| "A 500,000-digit test takes 150 times longer than a 10,000-digit one"; "a 10,000-digit test takes milliseconds" | Both wrong. A test is about m squarings of an m-bit number, so time grows about with the square of the size: about 2,500 times (PFGW measured: exponent 2.0 from 20,000 to 50,000 digits). A 10,000-digit test takes 0.2 s on one thread here. |
| Log K, m, both proofs and the sieve depth for every twin | Done since the first release: the certificate holds K, m and both proof witnesses, the hunt's record holds the sieve depth and every stage of the sieve. |
| Write candidates in the ABCD or NewPGen format so that outside programs can test them | Not done, and a fair point for users who want to test with another program: idea E6. |
| Better candidate selection beyond sieving | That is the research of the companion repository (the best k). T14 measured what it buys: 4.6-57 times more twins per range of candidates, but about the same time per twin after a deep sieve. No further algebraic constraint is known for K·2^m ± 1 (`stage2_novel_ideas.md` §1, §2). |
| Share arithmetic between the two sides of a twin | Looked at and rejected (§2 and "One chain modulo the product of both sides"): the +1 side is only tested for the 0.2% of candidates whose −1 side is prime, so at most 0.2% could be saved. |
| Reject composites before the end of the exponentiation | No such method is published for Fermat, Proth or LLR tests (§2, "not found"). The nearest real tool is P−1 factoring before a test; at 10,000 digits it is a loss (idea list, 8 Dec), at 100,000 digits and more it turns into a gain of about one per cent (our estimate), so it is noted, not planned. |
| New families with cheaper tests | The forms K·2^m ± 1 already have the cheapest proofs known (one exponentiation each, N ∓ 1 fully factored to one half). The cyclotomic family used by most top-20 twins is noted in §1b. |
| Run the primality tests on the graphics card | Known and on the list (C1, S7; proth20, llrCUDA, genefer and PRPLL are in `stage2_speedups.md`). The author's decision stands: after V2. |

## Card arithmetic, 9 Dec 2026: what other programs and other fields do

Two research passes (source code, documentation, forum posts and papers; nothing downloaded or run). Speed
figures are the sources' own, mostly on cards larger than ours; none is measured here. They feed T49.

**Prime-testing programs on cards**

| Technique | Who uses it | Source |
|---|---|---|
| Transforms in whole numbers, not doubles. Consumer cards run doubles at 1/32 to 1/64 of their integer rate; Gallot's rule of thumb: doubles win at 1:8 or better, whole numbers at 1:16 or worse. PRPLL's version over the fields of 2^31 − 1 and 2^61 − 1 carries about 37 bits per word against 17.6 with doubles and is reported about 6 times faster at a 4M transform on a large card | PRPLL (Woltman's branch of gpuowl) | https://forums.developer.nvidia.com/t/prpll-ntt-now-supports-both-cuda-and-opencl/367918 , https://forums.developer.nvidia.com/t/integer-ntt-on-rtx-20xx-a100-vs-rtx-30xx-40xx-50xx/350124 |
| Single-precision floats beside a whole-number transform, so that both kinds of arithmetic unit work at once (32.5 to 47 bits per word) | PRPLL | same thread |
| Carries done inside the transform's passes: one kernel removes the weights, rounds, carries, weights again and runs the next pass | gpuowl `carryfused.cl` | https://raw.githubusercontent.com/preda/gpuowl/master/src/cl/carryfused.cl |
| Last forward pass, square and first inverse pass in one kernel, in registers or local memory | gpuowl `tailsquare.cl`; genefer22; proth20 | https://raw.githubusercontent.com/galloty/genefer22/main/src/transformGPU.h , https://raw.githubusercontent.com/galloty/proth20/master/src/gpmp.h |
| Carries in two parallel passes | genefer22 | https://raw.githubusercontent.com/galloty/genefer22/main/src/ocl/kernel.h |
| **K > 1 without a weighted transform:** two 31-bit primes, digits of at most 21 bits, a plain product at twice the length, then a division by K done in parallel with precomputed reciprocals | proth20 | `gpmp.h` above. This is the layout T45 arrived at on its own, with a different reduction (ours folds with a Montgomery step) |
| Twiddle factors with precomputed quotients; tables in constant memory | genefer22, proth20; papers | https://arxiv.org/abs/2012.01968 |
| No waiting on the card inside a test; only the residue is read back | proth20 `proth.h` | https://raw.githubusercontent.com/galloty/proth20/master/src/proth.h |
| The pass layout timed and chosen at start | genefer22, proth20, PRPLL | as above |
| Speed is bound by the card's cache, not its arithmetic, once the data outgrows it | forum measurements | second Nvidia thread above |

Not found: any prime-testing program that runs many independent numbers in one kernel (all run one number per
launch; T45's batches are new in that respect), published rates at 50,000 to 500,000 digits for proth20,
genefer or Cyclo on named cards, and how Cyclo's card transform is built.

**Other fields**

| Idea | Field and source | How it would apply here | Main doubt |
|---|---|---|---|
| Three primes below 2^31 in 32-bit arithmetic, signed Montgomery | homomorphic encryption on cards: Cheddar https://arxiv.org/html/2407.13055v2 , FIDESlib https://arxiv.org/pdf/2512.18345v2 | 93 bits of room, so digits of about 41 bits and half the length: T49's variant B | the rebuild from three residues and the wider carries |
| Lazy reduction in the butterflies | Harvey https://arxiv.org/pdf/1205.2926 | T49's variant A | only helps a whole-number transform |
| 52-bit whole-number transforms on the processor (AVX-512 IFMA) | Intel HEXL https://arxiv.org/pdf/2103.16400 | a processor path with no rounding error | its baseline was plain code, not a tuned floating-point transform; needs IFMA |
| The prime 2^64 − 2^32 + 1, where small roots of unity are shifts | proof systems https://ethresear.ch/t/qingming-g64-ntt-cuda-rtx4090-24g-results-for-native-goldilocks-g64-stark-lde-ntt/25373 | one prime in place of two | 64-bit products cost about four 32-bit ones on a card; about 23 bits per word |
| One kernel per squaring for small sizes, the number held in local memory | https://par.nsf.gov/servlets/purl/10440770 | T49's variant C at 5,000 to 20,000 digits | local memory is small |
| Checks built into the transform | TurboFFT https://arxiv.org/pdf/2412.05824 | a fault found and redone at once | 7 to 16% overhead against the Gerbicz check's fraction of a percent |
| Pairs of single-precision floats; transforms on tensor cores; truncated transforms | Nvidia docs; https://arxiv.org/pdf/2504.08009 ; https://arxiv.org/pdf/1001.5272 | none now | each looks worse than three primes for our sizes |

Checked and rejected: sharing work inside a twin pair (the moduli differ; nothing published); the same
exponent with different moduli (batch methods need one modulus); early abort of a Fermat test (no verdict
before the end).

**A point of our own, from thinking this through (9 Dec 2026): a weighted transform exists for every K over
the fields of 2^31 − 1 and 2^61 − 1.** A weighted transform without the zero half needs an N-th root of K (and
of 2) in the field. Modulo an ordinary prime p with N dividing p − 1 only about one K in N has one, which is
why proth20 and T45 pad. In the field of p² elements for a Mersenne prime p, the nonzero elements of the base
field are exactly the (p + 1)-th powers, and p + 1 is a power of two: so every K, and 2, has N-th roots for
every power of two N. With weights g^i, g^N = 1/K, the cyclic product of the digits gives K·A + B (A the part
that does not wrap, B the part that does), which is K·z² modulo K·2^m − 1; the chain u → u² runs on u = K·z.
The cost is room: the coefficients are larger by the factor K, so with 92 bits and K of 40 bits the digits
are about 20 bits, the same count of digits as T49's variant B has at half the length. By a count of 32-bit
multiplications the two come out about equal at 40-bit K; the weighted form wins for small K and needs the
arithmetic of the squared fields and a table of weights per candidate. Not found in any program read; idea C4
carries the estimate. Unmeasured.

## The author's earlier report on primes made on a graphics card (read 9 Dec 2026)

Source: the report "Woven polynomials with large Bateman–Horn constants, and GPU generation of primes just
below a power of two" (draft of 1 December 2026, not peer reviewed) and its programs, at
https://github.com/Neon-Sparks/prime-rich-polynomials (branch `full-record-2026-12-03` holds the full record).
Read for techniques that bear on the card path and on later kinds of primes; no speeds are carried over.

- **Transform squaring in whole numbers** modulo P = 2^64 − 2^32 + 1 (Section 7.9): digits of 17 to 25 bits,
  one card thread squares one whole candidate, several stages at a time on values held in registers.
- **Memory traffic as the limit, and passes folded together** (Section 8.9): counting bytes moved per digit
  showed the card at about half of what its memory can move; packing the digits inside the first forward pass,
  unpacking inside the last inverse pass and the small multiplication inside the carry pass removed three
  sweeps. T49 reached the same diagnosis by a different measurement; folding the fold and carries into the
  passes is the step T49 has not yet tried.
- **Forms with their own proofs:** N = 2^(2m) − k·2^m + 1, proved by a Proth test to base 3 and squared with a
  weighted transform over a field of P² elements with no reduction step (compare idea C4); N = |z^L − i|²
  over the Gaussian integers, L a power of two, with factors ≡ 1 (mod 4L) and a proof with the curve
  y² = x³ − x (Sections 8.1 to 8.8). Section 8.10 carries each digit in two transform words (the two square
  roots of −1 modulo P) to reach every size.
- **Montgomery's method in McLaughlin's form** (reference: P. B. McLaughlin Jr., Math. Comp. 73 (2004),
  899–906) for moduli with no special shape (Section 9.8). This is what pairs and groups at other distances
  (idea P5) would need.
- **A sieve over the exponent on the card** to 10^13 (Sections 7.7 and 7.8).
- Ideas P1 to P6 in `research/stage2_novel_ideas.md` list what follows from this for later stages.

## Sources of the work of 10 and 11 Dec 2026: proofs of the new kinds and the card's arithmetic

Only sources already used by the notes of this repository; how far each was read is as the notes say, and none of
them was read in full unless stated.

- **Goldwasser–Kilian criterion** (elliptic-curve primality proving): S. Goldwasser, J. Kilian, "Almost all primes can
  be quickly certified", STOC 1986, and "Primality testing using elliptic curves", J. ACM 46 (1999) 450–472. Not read
  (the copy found online did not load). Relation: the proof of the spiral kinds (`research/spiral_cm_proof.md`).
- **Atkin and Morain**: A. O. L. Atkin, F. Morain, "Elliptic curves and primality proving", Math. Comp. 61 (1993)
  29–68. Not read (the publisher's copy refused the download). Relation: the form of the criterion used in
  `research/spiral_cm_proof.md`, the form commonly attributed to their section 5 (the paper itself was not read); the
  theorem number was not checked.
- **Gerbicz's check** for chains of modular squarings (the Gerbicz–Li method as PRST uses it with the −1 side):
  PRST's README, https://github.com/patnashev/prst, and Prime-Wiki, "Gerbicz error checking",
  https://rieselprime.de/ziki/Gerbicz_error_checking (cited in `research/new_math_ideas.md`; no original text was
  read). Relation: the check on the card's test for the powers of a base.
- **Pocklington and Morrison tests** for the N − 1 and N + 1 proofs of the base kinds: listed above under search 4 and
  in the sources there (summaries only).
- **Montgomery's method in McLaughlin's form**: listed above (section on the author's earlier report on primes on a
  graphics card).
- **Integer transforms (number-theoretic transforms) on the card** with several primes: listed above ("Card
  arithmetic, 9 Dec 2026") and in `research/stage2_speedups.md`.
- **Left out for want of a reference I can vouch for:** Garner's rebuild of a number from its residues modulo several
  primes (used by the card's step; the repository's notes give no source for it), and Montgomery's original paper.
