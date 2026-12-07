# Prior work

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
