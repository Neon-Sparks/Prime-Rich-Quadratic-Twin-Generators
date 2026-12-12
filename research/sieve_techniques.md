# Sieve techniques for `kt`: what exists, what could make the sieve faster or deeper, and what to build first

Written 11 Dec 2026. Sections 1 to 4 were written before the two sieve batches of 11 Dec 2026
and describe the code as it was then;
sections 5 and 6 say what was built.

**How to read the gains.** Every gain below is a **hypothesis**, with the source or the arithmetic it rests on.
None is measured. "Our arithmetic" means a count made for this note from the code and textbook facts, not a
published figure. Anything a source did not confirm is marked **unverified**.

**The one rule behind depth** (GIMPS, for trial factoring and P−1): keep sieving while the time to remove a
candidate is less than the chance-weighted time of the test it saves. The K·2^m hunts already use this rule; the
other three families do not (Section 1).

---

## 1. What the sieve does today

### 1.1 Shared machinery (`generator/kt-core/src/sieve.rs`, `generator/kt-core/src/primes.rs`)

- **Prime generation.** An odd-only segmented sieve of Eratosthenes, one byte per odd number, segments of 2^20
  odd numbers (`primes.rs`). No wheel beyond 2, no pre-sieve, no bucket sieve.
- **Threads.** `for_each_prime` cuts the prime range into pieces (one per 2^18 of the span, at most 16 per
  worker). Each piece builds its own `PrimeChunks`, which computes its own list of base primes up to √hi.
- **Bit clearing.** One shared bitset of candidates. Every hit is an atomic `fetch_and` on a 64-bit word
  (`clear_progression`). The result does not depend on the thread count (tested).
- **Arithmetic.** The K·2^m sieves use a 64-bit Montgomery type `Mont` (p < 2^63). The other families use
  `modp::mulmod` and `modp::powmod`, which reduce a u128 with `%`. The code's own comment says that `%` on u128 is
  "several times slower" than Montgomery.
- **Checkpoints.** Each sieve saves its bitset with a checksum and can be resumed or deepened in stages.
- **Tests of the sieve.** Every family's sieve is compared with trial division by a primorial at small depth, and
  the record sieve with 36 BPSW twins at m = 954 (`sieve.rs`, `basehunt.rs` tests). These tests are the safety net
  for every change proposed below.

### 1.2 K·2^m ± 1 family (twin, proth, riesel, sophie, cunningham, chains, bitwin)

Files: `generator/kt-core/src/sieve.rs` (`RecordSieve`, `FamilySieve`), `generator/kt-core/src/search.rs`
(`run_sieve`, depth rule), `generator/kt-core/src/kind/mod.rs`.

- **Record mode:** fixed m, odd K in a window. Per prime p it computes r = 2^(−m) mod p as ((p+1)/2)^m with
  Montgomery, then each member K·2^(m+j) ± 1 has the one root K ≡ ±2^(−(m+j)). Multi-member kinds compute a new
  power for every distinct shift j (`mt.pow(p.div_ceil(2), m + shift)`).
- **Family mode:** N = k·c²·4^e, c varies. Square roots mod p (Atkin for p ≡ 5 mod 8, Tonelli–Shanks otherwise),
  with a Jacobi test that skips primes with no roots. This is a quadratic-character filter already in place.
- **Depth:** measured cost rule. Stages 2^16, 2^17, …; stop when thread-seconds per removed candidate exceed the
  test time times a factor f. Hard cap `AUTO_CAP = 2^40` (`search.rs`, line 137). `--depth B` allows up to 2^63.
- **Windows:** every later window of K is sieved again from scratch to the first window's depth.
- **There is no fixed-K, varying-m mode**, so baby-step giant-step sieves (srsieve style) have no use today.
- **No algebraic-factor removal** (for example K·2^m a perfect square makes K·2^m − 1 = (y−1)(y+1)).

### 1.3 Base family (gfermat, cyclo-plus, cyclo-minus, cyclo)

Files: `generator/kt-core/src/basehunt.rs` (`BaseSieve`), `generator/kt-core/src/kind/base.rs` (`admits`, `roots`).

- One bit per b. For each prime p it asks `admits(p, n)`: p ≡ 1 mod 2^(n+1) (gfermat), p ≡ 1 mod 3·2^n
  (cyclo-plus), p ≡ ±1 mod 10 (cyclo-minus).
- **Every prime up to the depth is generated and then filtered.** For gfermat at n = 17 only about 1 prime in 2^17
  passes the filter, so almost all generation work is thrown away.
- For an admitted p, `roots` finds an element of order 2^(n+1) (or 3·2^n), then walks through all 2^(n+1)
  (or 3·2^n) powers, keeps the 2^n of full order in a `Vec`, then **sorts and de-duplicates** it. Each root then
  clears its progression in the window. All in u128 `%` arithmetic.
- cyclo-minus: √5 mod p, then n − 1 repeated square roots (Tonelli–Shanks each).
- **Depth:** a fixed rule, B = 2^20·(D/100)², clamped to [2^20, 2^40] (`auto_depth`). At 100,000 digits and above
  this is already the cap 2^40. The cost rule of the K·2^m hunts is not used.
- No removal of b that are perfect powers with an algebraic factor (b = c^k, k odd for gfermat; k prime to 6 for
  cyclo-plus).

### 1.4 Sparse family (roof, gm-norm, em-norm)

Files: `generator/kt-core/src/sparsehunt.rs` (`SparseSieve`), `generator/kt-core/src/kind/sparse.rs`.

- **roof:** one class of k per prime q (k ≡ 2^m + 2^(−m) mod q), over all primes from 5. u128 arithmetic.
- **gm-norm / em-norm:** one candidate per prime p. Each candidate is trial-factored by q = 4jp + 1 (gm) or
  6jp + 1 (em) below the depth, skipping q divisible by 3, 5 or 7 only (q is not checked prime). Per q it computes
  **two** powers, r^p and r^((p+1)/2), with u128 `powmod`.
- Depth: the same fixed rule as the base family, capped at 2^40 by `auto`, 2^62 by hand.

### 1.5 Spiral family (gspiral, gspiral-mirror, gmult, espiral)

Files: `generator/kt-core/src/spiralhunt.rs` (`SpiralSieve`), `generator/kt-core/src/kind/spiral.rs`
(`a_classes`, `law_modulus`).

- Below 2^11 every prime is applied by brute force over all classes of a.
- Above 2^11 only split primes of the factor law: q ≡ 1 mod 4L (gspiral, mirror), q ≡ 1 mod 6L (espiral),
  q ≡ 1 mod 4 (gmult). **Again every prime is generated and then filtered.** At 1,000,000 digits the default L is
  2^16, so about 1 prime in 2^17 passes for gspiral.
- For an admitted q, `a_classes` builds two `Vec`s of L roots each with u128 arithmetic.
- **Hard limit 2^40** in `sieve_to`, whatever `--depth` says. Depth `auto` is the base family's fixed rule.

### 1.6 Card

`generator/kt-gpu/src` has **no sieve**. The card runs Fermat tests only (`trial.rs` only times tests for the
depth rule).

### 1.7 Things in the present code worth knowing

1. **Deep `--depth` values cannot work well as written** (by reading the code; not run). Each piece of
   `for_each_prime` rebuilds the base primes up to √hi with a `Vec<bool>` of √hi bytes. At hi = 2^62 that is 2 GiB
   per piece, with several pieces at once. Also, every segment loops over all base primes, even those far larger
   than the segment. At hi = 2^50 that is about 2·10^6 base primes per segment of about 6·10^4 primes found (our
   arithmetic), so generation slows sharply above about 2^48. The 2^62 and 2^63 limits are not usable in practice.
2. **The base, spiral and K·2^m families throw away most of their prime generation** (1.3, 1.5), or redo it for
   every window (1.2).
3. **At record sizes the base family's band of b is tiny.** At 1,000,000 digits gfermat uses n = 17, b near
   4.3·10^7, and only about 750 b (about 380 even b) have exactly that many digits (our arithmetic from
   `level_for` and `band`). Yet each admitted prime costs 2^18 multiplications to list 2^17 roots, almost none
   of which land in the window.
4. **Every family except K·2^m stops at 2^40 under `auto`.** PrimeGrid sieved its GFN n = 19 range to about
   1.9·10^19 (about 2^64; Section 4, source [3]).
5. The gm-norm sieve does two modular powers per trial factor where one is enough (2.4).

---

## 2. Techniques

Each entry: what it is; families; expected gain (hypothesis, with source); building cost; risk and how to check.

### 2.1 Generate only the primes the factor law admits

- **What.** Instead of generating every prime and filtering, sieve the progression p = k·M + 1 (M = 2^(n+1),
  3·2^n, 4L or 6L) over k, segment by segment, striking k for which a small prime divides k·M + 1. GFN factors
  have this form (Björn and Riesel [4]); GFN sieves work only on such p (gfnsieve_ocl [2]; algorithm details there
  **unverified**).
- **Families.** gfermat, cyclo-plus, gspiral, gspiral-mirror, espiral. Not cyclo-minus or the cyclo twins (the
  N₋ side admits half of all primes), not gmult (q ≡ 1 mod 4), not the K·2^m family (every prime has a root).
- **Gain (hypothesis, our arithmetic).** The slots to sieve fall from B/2 odd numbers to B/M values of k, a factor
  of about M/2 = 2^n. Generation then stops being the main cost. Example, gfermat at 1,000,000 digits (n = 17) to
  2^50: today about 3·10^13 primes at about 3·10^7 primes/s (the CPU rate in `research/stage2_novel_ideas.md` §4a)
  is about 12 days; the progression has about 4·10^9 values of k to sieve, which is seconds to minutes. What remains
  is the root work per admitted prime (2.2, 2.3).
- **Cost.** Medium: a new generator `ProgressionPrimes(M, lo, hi)`, reusing the segmented code.
- **Risk.** A missed prime only makes the sieve weaker (no find is lost); a wrong "prime" that is composite could
  clear b wrongly only if its "roots" were wrong, and `element_of_order` would then fail or give roots that do not
  divide. **Check:** survivors must be bit-identical with the present sieve at depths 2^24 to 2^34 over several n
  and windows; a property test that every value from the new generator is prime (BPSW) and that the count matches
  the filtered old generator.

### 2.2 Per-candidate evaluation when the window is smaller than the roots

- **What.** For an admitted p, either list all 2^n roots (today), or compute b^(2^n) mod p for each b of the window
  (n squarings each) and clear b where it is −1 (for cyclo: x = b^(2^(n−1)), test x² − x + 1). Pick the cheaper:
  W·n against 2^(n+1) multiplications, W the window size.
- **Families.** gfermat, cyclo-plus, cyclo-minus, cyclo (base family). Not spiral at record sizes: there the
  window (about 10·ln N ≈ 2·10^7 a) is far larger than 2L.
- **Gain (hypothesis, our arithmetic).** gfermat at 1,000,000 digits: W ≈ 380, n = 17: 6.5·10^3 against
  2.6·10^5 multiplications, about 40x less root work per admitted prime. Combined with 2.1 and 2.3, a depth of
  2^50 at this size looks reachable in a few core-hours instead of weeks (our arithmetic, unmeasured).
- **Cost.** Small.
- **Risk.** Low; the test is the definition of divisibility. **Check:** same bit-identity test as 2.1, with a
  switch forcing each path, over windows where both are run.

### 2.3 Montgomery arithmetic and no sort in the base, sparse and spiral sieves

- **What.** Use the existing `Mont` type (or a 4- or 8-lane version) instead of u128 `%` in `roots`,
  `a_classes`, the roof sieve and the gm/em-norm trial factors. List roots straight into `clear_progression`
  without building, sorting and de-duplicating a `Vec`. For cyclo-minus, test first whether r = (1 ± √5)/2 is a
  2^(n−1)-th power with one exponentiation (r^((p−1)/gcd(p−1, 2^(n−1))) = 1) before the chain of square roots.
- **Families.** Base, sparse, spiral.
- **Gain (hypothesis).** The K·2^m sieve already made this switch; its comment says u128 `%` is "several times
  slower" (`sieve.rs`, the `Mont` section). The sort costs O(2^n·n) per admitted prime for no purpose. Expected:
  2x to 4x on the root work (our estimate, unmeasured).
- **Cost.** Small.
- **Risk.** Low. Montgomery has its own tests (`large_prime_sqrt_inv`, `mont_sqrt_small_primes`). **Check:**
  survivors bit-identical; the brute-force root tests (`roots_match_brute_force`) still pass.

### 2.4 Cheaper trial factoring for gm-norm and em-norm

- **What.** (a) One power per q: with h = (p+1)/2, r^p = (r^h)²·r^(−1) mod q, so `top` follows from `mid` with one
  square and one multiply. (b) Before the powers, strike q with a small factor by sieving the class of j over
  primes up to about 2^16, as mfaktc and GIMPS do for 2kp + 1 factors: GIMPS says its sieve "eliminates roughly 95%"
  of candidates [5]. (c) Montgomery (2.3). (d) Research item, **unverified**: whether a character of q (for
  example q mod 8) says which of the two Aurifeuillian factors of 4^p + 1 it divides. The hunt wants only one of
  them for a given p, so this could halve the q to test.
- **Families.** gm-norm, em-norm.
- **Gain (hypothesis).** (a) about 2x on the powering (our arithmetic). (b) About 4x fewer powers: the 3·5·7 wheel
  leaves 23% of odd q, a sieve to 2^16 leaves about 5% (Mertens' product, our arithmetic). Together perhaps 5x to
  10x per depth, so deeper factoring for the same time.
- **Cost.** Small for (a), (c); medium for (b); research for (d).
- **Risk.** Low. **Check:** the removed set equals the present one at the same depth (q prime or not, any q that
  divides removes the same candidate).

### 2.5 A faster prime generator: wheel, pre-sieve, bucket sieve, shared base primes

- **What.** primesieve uses a segmented sieve of Eratosthenes with wheel factorization and a bucket sieve for
  primes above 2^32 [6]. The bucket idea (Oliveira e Silva [7]): each sieving prime sits in the list of the segment
  holding its next multiple, so a segment touches only the primes that hit it. Also: compute the base primes once
  and share them across pieces; bit-packed segments with a mod-30 wheel.
- **Families.** All, through `for_each_prime`. It matters most where generation is the main cost: the K·2^m record
  sieve at large depth, cyclo-minus and cyclo, gmult, roof.
- **Gain (hypothesis).** Without buckets, base-prime overhead per output prime grows from about 4 at 2^44 to about
  30 at 2^50 and about 270 at 2^56 (our arithmetic, 1.7 item 1). Buckets make it near constant [7]. A wheel and
  bit packing typically give a few times more (primesieve's design [6]; no figure verified). Needed for any depth
  above about 2^48.
- **Cost.** Medium (bucket sieve), or small if primesieve (BSD-2 licence [6]) is used through a crate; check the
  crate and its build on Windows first.
- **Risk.** A missed prime weakens the sieve silently. **Check:** the existing π(x) tests (`pi_1e9`,
  `pi_1e10_timing`, `window_high`), plus π over high windows (near 2^50, 2^60) against known values, and sieve
  survivors bit-identical.

### 2.6 Measured depth rule and higher caps for the base, sparse and spiral families

- **What.** Use the K·2^m stage rule (thread-seconds per removed candidate against test time × f) for the other
  families, and raise or remove the 2^40 caps once 2.1 to 2.5 make deeper stages cheap. Remove the fixed 2^40 limit
  in `SpiralSieve::sieve_to`.
- **Families.** Base, sparse, spiral (the K·2^m family has the rule; its cap is discussed in 2.9).
- **Gain (hypothesis, Mertens' theorem [8]).** For one member, survivors fall about as 1/ln B; for two members as
  1/ln²B. From 2^40 to 2^60: about 33% fewer tests for single kinds, about 56% fewer for twin kinds (cyclo). From
  2^40 to 2^50: about 20% and 36%. PrimeGrid's GFN n = 19 sieve went to about 2^64 before testing was the better
  use of time [3].
- **Cost.** Small for the rule (the code exists), once the sieve is fast enough to make deep stages worth timing.
- **Risk.** None to correctness (depth only changes which composites are removed). **Check:** the record of
  stages shows cost per removed candidate crossing the test time, as the K·2^m tests already assert.

### 2.7 One prime pass for many windows (or for the whole band)

- **What.** Today each window is re-sieved from 3 up to the first window's depth. For p larger than the window,
  the per-prime cost (generation, power, root finding) does not depend on the window. Sieve several windows, or the
  whole band, in one pass: one power per prime, one root placement per window. `research/stage2_novel_ideas.md`
  §4a already notes that "one deep sieve over a big K range ... serves every later twin at that m".
- **Families.** K·2^m record mode; spiral rows; base family when the band is wider than one window.
- **Gain (hypothesis, our arithmetic).** For w windows, close to w times less sieve work for the later windows.
- **Cost.** Medium: a sieve file that holds several windows, or a band-wide sieve with windows read out of it; the
  resume logic must keep the record unchanged.
- **Risk.** Window boundaries. **Check:** each window's survivors bit-identical to the present per-window sieve.

### 2.8 Faster per-prime work for fixed m (several primes at once)

- **What.** mtsieve's `fbncsieve` and `twinsieve` take b^(−1) mod p from a table indexed by p mod b (no inverse per
  prime) and raise four primes at once (`fpu_powmod_4b_1n_4p`) (source code [9]). `kt` already avoids the inverse
  ((p+1)/2 is 2^(−1)). New for `kt`: run 4 or 8 primes through one Montgomery power together (AVX2/AVX-512 lanes or
  just interleaved scalar code); for multi-member kinds derive 2^(−(m+j)) from 2^(−m) by halving mod p (one step
  per j) instead of a new power; precompute one addition chain for the fixed m; make `Mont::new` cheaper (it does two
  u128 `%` per prime).
- **Families.** K·2^m (all nine kinds); the same lane code serves 2.3.
- **Gain (hypothesis).** Interleaving hides multiply latency; 1.5x to 3x per prime is plausible (our estimate,
  unmeasured; mtsieve's choice of 4-wide batches [9] suggests it pays). Multi-member kinds: up to 2x on the power
  step (sophie, chains, bitwin compute up to three powers today).
- **Cost.** Small to medium.
- **Risk.** Low. **Check:** `sieve_matches_trial_division`, `member_sieve_matches_trial_division`,
  `record_sieve_keeps_bpsw_twins_m954`, and bit-identity at 2^30 over large m.

### 2.9 Sieve on the graphics card

- **What.** One work-item per prime: Montgomery power on the card, roots sent back (or bits cleared on the card).
  mfaktc runs "almost entirely on the GPU", sieve included [10]; gfnsieve_ocl is an OpenCL GFN sieve with 63-, 64-
  and 79-bit cores [2]; mtsieve has OpenCL versions of several sieves (`srsieve2cl`, `gfndsievecl` and others; not
  `fbncsieve` or `twinsieve`, per the changelog read in `research/other_software_survey.md` §1.9).
- **Families.** K·2^m record mode first (plan B2 in `research/stage2_novel_ideas.md`); base family roots;
  gm/em-norm trial factoring (an mfaktc-shaped job).
- **Gain (hypothesis).** gfnsieve_ocl reports 55 P/day (5.5·10^16 per day) at GFN-21 on a GTX 750 Ti [2]. The
  earlier estimate for this project is 1–4·10^9 primes/s on the card against about 3·10^7 on the processor, and
  1.24x to 2x fewer tests per twin from the extra depth at 10,000 to 70,000 digits
  (`research/stage2_novel_ideas.md` §4a, our estimate there). Lifting `AUTO_CAP` belongs with this.
- **Cost.** Large (prime supply, kernel, transfer, checkpoint, the record).
- **Risk.** Card arithmetic errors would remove good candidates silently. **Check:** 2.13 on every removed
  candidate (cheap: one check per removal), and bit-identity with the CPU sieve over short ranges first.

### 2.10 Cache-blocked clearing for small primes

- **What.** Below a few million, primes hit many bits each. Give each thread its own block of the candidate
  bitset (L2-sized) and run all small primes over it, with plain stores, instead of atomic `fetch_and` scattered
  over up to 125 MB. Keep the present scheme for large primes (at most one hit each).
- **Families.** All.
- **Gain (hypothesis).** Faster first stages; the deep stages, where most time goes, do not change. Size unknown
  (unmeasured).
- **Cost.** Small to medium.
- **Risk.** Low. **Check:** `threads_do_not_change_survivors`, `stages_equal_single_pass`.

### 2.11 Read and write sieve files of other programs

- **What.** Accept a factor file or a sieved candidate file (NewPGen, ABC/ABCD) from mtsieve (`twinsieve`,
  `fbncsieve`, `sgsieve`) or a GFN sieve, and verify each factor before removing a candidate. Then users with
  strong cards can sieve deeper with tools that exist today. The output side is already proposed in
  `research/other_software_survey.md` (item 1 of its list).
- **Families.** K·2^m (twin, riesel, proth, sophie), gfermat.
- **Gain (hypothesis).** Any depth the external tool reaches; PrimeGrid's twin drive at n = 1,700,000 was sieved to
  1.9·10^15 (`research/stage2_novel_ideas.md` §1c).
- **Cost.** Small to medium.
- **Risk.** A wrong external factor. **Check:** verify every imported factor (N mod p = 0) before clearing.

### 2.12 P−1 (and ECM) before the test

- **What.** Pollard's P−1 finds a factor q of N when q − 1 is smooth [11]. GIMPS runs it before the test and picks
  bounds to maximise "chance_of_finding_factor * primality_test_cost - factoring_cost" [5]. For forms whose factors
  have a known part of q − 1 (q = k·2^(n+1) + 1 for GFN [4]; 3·2^n for cyclo-plus; 4L for gspiral; 4p for gm-norm),
  that part can be put in the exponent, so only k must be smooth. This is why P−1 works well on Mersenne numbers.
- **Families.** gfermat, cyclo-plus, gspiral, gspiral-mirror, espiral, gm-norm, em-norm. Weak for K·2^m ± 1,
  whose factors have no special form (`research/stage2_novel_ideas.md` §2).
- **Gain (hypothesis, unverified).** A few percent of candidates removed for a stage 1 costing a few percent of a
  test. Real figures need Dickman's function at the actual depth; no published figure for these forms was found.
  ECM costs more per factor found at these sizes and is not proposed.
- **Cost.** Medium (stage 1 with the existing squaring code; stage 2 is large).
- **Risk.** Low: a P−1 "factor" is checked by a gcd and a division. **Check:** every factor divides N; on a
  window, P−1 never removes a known prime.

### 2.13 Verify each removal (correctness tool)

- **What.** mtsieve verifies factors (`VerifyFactor` recomputes k·b^n + c mod p and stops on a mismatch) [9]. For
  `kt`: on every removal by a new path (card, SIMD, progression generator), or on a sample, recompute the member mod
  p with plain arithmetic.
- **Families.** All. **Cost.** Small. **Gain.** None in speed; it makes 2.1 to 2.9 safe to ship.

### 2.14 Algebraic factors

- **What.** Remove candidates with a known algebraic factor that the sieve cannot see: K·2^m a square (then
  K·2^m − 1 = (y−1)(y+1)) or a cube (y³ ± 1); for gfermat b = c^k with k odd > 1 (c^(2^n) + 1 divides); for
  cyclo-plus b = c^k with k prime to 6 (Φ_M(c) divides Φ_M(c^k) when gcd(k, M) = 1; standard cyclotomic identity).
- **Gain (hypothesis).** Negligible: such b or K are about √ or ∛ of the range. Worth doing only because it is cheap
  and makes the sieve complete.
- **Cost.** Small. **Risk.** Removing a candidate whose "factor" is 1 or N. **Check:** brute force on small n.

### 2.15 Quadratic-character (Legendre) filters

- **Already used** where they fit: `FamilySieve` (Jacobi symbol decides if roots exist), the base laws
  (p ≡ ±1 mod 10 for cyclo-minus by reciprocity), the spiral split-prime test. In srsieve-type sieves such filters
  drop subsequences of n for fixed k (**unverified**; the srsieve pages were unavailable). New ideas: 2.3's
  power test for cyclo-minus and 2.4(d) for gm-norm.

### 2.16 Baby-step giant-step for fixed K (srsieve2)

- **What.** For fixed k and a range of n, find the n with k·2^n ≡ ∓1 mod p as a discrete log, by baby-step
  giant-step [12]; this is the job of srsieve2 and its OpenCL version (`research/other_software_survey.md` §1.9).
- **Fit today: none.** `kt` has no fixed-K, varying-m mode. Note for the roadmap if one is added (for example,
  Riesel or Proth searches on one K).

---

## 3. What to build first

Ranked by expected gain per unit of work, for the aim of record-size hunts. Every measurement below is sieve-only
(no tests at large size), short first, lengthened only for the best.

| Rank | Build | Why first | Measurement (what, size, against what) |
|---|---|---|---|
| 1 | **2.1 + 2.3 for the base and spiral families** (progression generator, Montgomery, no sort) | These families throw away over 99.99% of the primes they generate at record sizes; this is the largest waste found | Sieve-only, gfermat n = 17 (about 1,000,000 digits) and gspiral L = 2^16, primes 2^34 to 2^36: wall time and survivors, new against present code on the same window; survivors must be bit-identical |
| 2 | **2.2 per-candidate path for the base family** | At record sizes the band has a few hundred b against 2^17 roots per prime; about 40x less root work | Same window as rank 1, primes 2^36 to 2^38, both paths forced: time per admitted prime and bit-identity; then the time to reach 2^44 with the faster path |
| 3 | **2.6 measured depth rule and higher caps** for base, sparse, spiral | Turns 1 and 2 into fewer tests: 20–33% fewer for single kinds, 36–56% for twins (hypothesis, Mertens) | Stage log of a sieve-only run at 100,000 and 1,000,000 digits: depth where cost per removal equals the test time (test time from the existing timing, not a long test); compare survivors with the 2^40 run |
| 4 | **2.4 gm/em-norm: one power per q, candidate pre-sieve, Montgomery** | Small change, about 5–10x per depth (hypothesis) | gm-norm window at about 1,000,000 digits (p near 3.3·10^6), trial factoring 2^36 to 2^40: time and removed set against present code |
| 5 | **2.5 bucket sieve and shared base primes**, then **2.7 one pass for many windows** | Needed before any depth above about 2^48; then deep sieves are shared by later windows | π over [2^50, 2^50 + 2^34) and [2^56, 2^56 + 2^34): time per prime, new against present generator, count against the known π difference; then two record windows sieved together against separately, bit-identical |
| 6 | **2.9 card sieve for K·2^m record mode, with 2.13 verification** | Largest gain for the twin and Riesel kinds at big sizes (1.24x–2x fewer tests per twin, earlier estimate), but large work and a plan already exists | Short card runs first: primes per second at m for 100,000 and 1,000,000 digits, primes 2^40 to 2^42, against the CPU sieve on the same range; every removal verified on the processor; lengthen only for the best kernel |

Also cheap and worth folding into rank 1 or 6: 2.8 (shared halving for multi-member kinds), 2.10, 2.14.
Later: 2.11 (import), 2.12 (P−1 for structured factors, after a Dickman estimate). Not now: ECM, 2.16.

---

## 4. Sources

1. Repository notes: `research/stage2_novel_ideas.md` (§1c TPS depth, §2, §4a depth model and card plan),
   `research/other_software_survey.md` (§1.9 mtsieve programs and their OpenCL versions).
2. gfnsieve_ocl (OpenCL port of Anand Nair's GFN sieve; cores, speeds): <https://github.com/ibethune/gfnsieve_ocl>
3. Genefer slides, PPAM (GFN n = 19 sieve to 3070P on CPUs, then 19100P on GPUs, stopped when testing paid more):
   <https://ibethune.github.io/files/PPAM_Genefer.pdf>. The PDF text could not be read here; the figures come
   from a search summary of it, so treat them as **unverified**. Also Anand Nair's GFNSvCUDA entry:
   <https://t5k.org/bios/page.php?id=4463> (not opened).
4. A. Björn and H. Riesel, "Factors of generalized Fermat numbers", Math. Comp. 67 (1998):
   <https://doi.org/10.1090/S0025-5718-98-00891-6> (factor form k·2^m + 1; abstract level only).
5. GIMPS, "Mathematics" page (trial factoring sieve, depth rule, P−1 bound rule): <https://www.mersenne.org/various/math.php>
6. primesieve (segmented sieve with wheel; bucket sieve above 2^32; BSD-2): <https://github.com/kimwalisch/primesieve>
7. T. Oliveira e Silva, bucket (per-subinterval list) sieve: <http://sweet.ua.pt/tos/software/prime_sieve.html>
8. Mertens' theorems (survivor fraction about e^(−γ)/ln B): <https://en.wikipedia.org/wiki/Mertens%27_theorems>
9. mtsieve source (Git mirror), `fixed_bnc/FixedBNCWorker.cpp` and `twin/TwinWorker.cpp` (inverse table, 4-prime
   FPU powers, `VerifyFactor`): <https://github.com/sethtroisi/mtsieve>; project page
   <https://sourceforge.net/projects/mtsieve/>
10. mfaktc (sieve and tests on the GPU, 64–92-bit factors): <https://github.com/primesearch/mfaktc>
11. Pollard's p − 1 algorithm: <https://en.wikipedia.org/wiki/Pollard%27s_p_%E2%88%92_1_algorithm>
12. Baby-step giant-step: <https://en.wikipedia.org/wiki/Baby-step_giant-step>

Not reachable when this was written: mersenneforum.org (403) and rieselprime.de (503), so the srsieve and mtsieve
documentation pages were not read. Claims about srsieve's internals are marked unverified.

---

## 5. Built (sieve batch, 11 Dec 2026): ranks 1 to 4

What was built, and what the tests show. Timings are rough and are kept out of the user guide.

- **Rank 1 (2.1 + 2.3).** `primes::Progression` sieves the k of p = k·M + 1 (each base prime strikes one class of
  k, from k·M + 1 >= s²); `sieve::for_each_prime_1_mod` runs it on the workers with one shared list of base primes.
  Used by `gfermat`, `cyclo-plus` (M = 2^(n+1), 3·2^n) and `gspiral`, `gspiral-mirror`, `espiral` above 2^11
  (M = 4L, 6L). `cyclo-minus`, `cyclo`, `gmult` and roof still use every prime (their laws admit about half of
  them). Roots and classes now use the `Mont` type: `BaseMember::for_each_root` (walks c^j over the j of full
  order only: 2^n products, not 2^(n+1)) and `SpiralKind::for_each_a_class`; nothing is listed or sorted. For
  N₋ the power test of 2.3 (r a 2^(n−1)-th power) runs before the square roots. `gmult` keeps the old
  `a_classes` (its classes come from repeated square roots; not converted). The base primes of `PrimeChunks` are
  now listed by the segmented sieve itself, 4 bytes each, not by an array of √hi bytes.
- **Rank 2 (2.2).** For each admitted prime and member, `direct_is_cheaper` compares live·(n + 1) (each b above
  the guard tested by n squarings) with the roots' cost (about 2^(n+1) + 300 for the +1 forms, 300 + 200·n for
  N₋) and takes the cheaper.
- **Rank 3 (2.6), partly.** The measured cost rule was **not** adopted: a window of the base family at record
  size holds a few hundred b, so most stages remove none and a cost per removed b cannot be measured; it would
  need a modelled removal count instead (a later job). The fixed rule stays; its ceiling is now 2^52 (raised to 2^62 in section 6). The hard
  limits are now those of the generator: 2^56 where one progression is used, 2^52 where every prime is (the base
  primes of each piece above that are too many), gm-norm and em-norm 2^62 (they generate no primes). Deeper bounds
  are refused with the reason. The spiral family's 2^40 limit is gone.
- **Rank 4 (2.4 a–c).** gm-norm and em-norm: one power per q (y = r^h, test y² − s·r·y + r ≡ 0), Montgomery,
  and a pre-sieve of the q by the primes below 2^16 (or below the count of j of the stage). Why the removed set
  does not change: a q with a prime factor s < q divides N only if s does (the law then puts s in the same
  progression, below q, so s is tried first). 2.4(d) not studied.

**Equality tests** (each new sieve against the old routine kept under `cfg(test)`, bit for bit): base family 4
kinds × 4–5 levels × 4 windows × 3 stage plans × 3 ways (cost rule, roots forced, direct forced); spiral 15
rows × 3 stage plans; sparse 9 windows × 3 stage plans; Montgomery roots and classes against the old lists on
tens of thousands of primes; the progression generator against the filtered plain generator. Stages above 2^40
are checked against trial division by GMP (base, roof) or by the ring arithmetic mod q (spiral), on windows
centred on a root of a prime just above 2^40 so that the stage removes something. Mutating the code (guard
ignored in the direct path, pre-sieve striking q = s, the mirror's roots swapped) makes these tests fail.

**Not done:** bucket sieve (2.5), so depth stays below 2^52/2^56; measured depth rule; `gmult` classes in
Montgomery form; 2.4(d); 2.7 to 2.16.

## 6. Built (second sieve batch, 11 Dec 2026): depth to 2^62, gmult, algebraic factors

- **Depth to 2^62 in bounded memory (2.5, a simpler form).** The base primes (up to √B, at most 2^31) are made
  once per process and shared by every thread and every later stage (the largest list made so far is kept). Those
  up to 2^26 are kept as 4-byte numbers (16 MB); the larger ones as half the gap to the one before, one byte each
  (gaps below 2^32 are far below 510), about 101 MB more at 2^62. A progression keeps the class of each prime up
  to 2^26 (31 MB) and works out the class of a larger prime when it meets it: with M = 2^e·c, s⁻¹ mod 2^e by
  Newton's iteration and mod c from a table, then (1 + s·v)/M with v = −s⁻¹ mod M is M⁻¹ mod s. Where primes above
  2^26 are in use, a segment covers 2^23 bytes (8 MB per thread) and a piece of work at least one segment, so the
  walk over the large primes is spread over many numbers. So: about 150 MB shared plus 8 MB per thread at 2^62.
  This is not a true bucket sieve: each segment still walks every large prime (one division each), which at 2^62
  costs a few operations per number sieved; a bucket sieve, which touches only the primes that hit a segment, would
  remove that cost but needs a bucket entry per prime per thread. The refusals above 2^52 and 2^56 are gone; above
  2^62 is refused (Montgomery form and sums of two residues need primes below 2^63).
- **`gmult` classes in Montgomery form.** With q − 1 = 2^v·o and g = z^o for a non-residue z: r = g^(2^(v−2)) is
  √−1; the roots of x^(2^k) = t come from one root x0 = t^w·g^(e/2^k) (w = 2^(−k) mod o, e the discrete log of
  t^(1 − w·2^k) in the 2-part, bit by bit) times the powers of an element of order 2^min(k, v). No tree of square
  roots, no list, no sort.
- **Algebraic factors (2.14).** Removed before the sieve, once per window:
  - `gfermat`: b = c^k, k odd ≥ 3: c^(2^n) + 1 divides b^(2^n) + 1.
  - `cyclo-plus`, and so the twin `cyclo`: b = c^k, k prime to 6 and ≥ 5: Φ(3·2^n, c) divides Φ(3·2^n, c^k).
    k = 3 gives Φ(3·2^n·3, c), with no factor.
  - roof, N = x² − k·x + 1 with x = 2^m: m even, y = 2^(m/2), k = c² + 2 (3 ∤ c): N = (y² + cy − 1)(y² − cy − 1);
    m odd, y = 2^((m−1)/2), k = 2d² − 2 (3 ∤ d): N = (2y² + 2dy + 1)(2y² − 2dy + 1). The other two
    factorisations of this shape need k = c² − 2 or 2d² + 2, never a multiple of 3.
  - None: `cyclo-minus` (y^(2k) − y^k − 1 is irreducible, checked for odd k up to 15; b = c² is only the next
    level), gm-norm and em-norm (p prime: the only algebraic divisor of (1+i)^p − 1 or (1−ω)^p − 1 is from d = 1,
    a unit).
  - Exist but not built: the spiral kinds when z = a + bi (or a + bω) is a perfect odd power w^k (z^L ∓ i is then
    divisible by w^L ∓ i, chosen by k mod 4; Eisenstein with k prime to 6; `gmult` also needs k | j). In a row of
    fixed b only a handful of a qualify (Im(w^k) = b forces y | b), so the gain is negligible; left out.
  - Outside this work: the K·2^m tuple kinds (K·2^m − 1 with K a square and m even splits as a difference of
    squares; K·2^m + 1 with K a cube and 3 | m as a sum of cubes).
- **Item 2.7 (one pass for many windows): not built.** The survivors per window would be the same (each window
  gets the same primes and its own guard), but the hunts sieve a window only when the one before is used up, and
  the base family's hunt loop is shared with the graphics-card route, which another job is changing. A pass over
  the next few windows at once would share the prime generation and each prime's roots; left for later.

**Tests.** The memory-bounded base primes against the plain list and both generators with a small cache forced;
every prime of short ranges near 2^56, 2^61 and just below 2^62 and of progressions there against Miller–Rabin.
Deep stages near 2^40, 2^56 and 2^61 for gfermat, cyclo-plus, cyclo, gspiral, espiral, gmult and roof, each on a
window centred on a root or class (below 2^31) of a prime of the stage, against trial division (GMP or the ring
arithmetic mod q); gm-norm and em-norm against the reference at the same depths. `gmult` classes against the old
lists, including primes with 2^20 | q − 1 near 2^40 and 2^61. Algebraic removals against a direct test of every
candidate (perfect powers; both roof factorisations multiplied out by GMP), each removed number composite by GMP.

**Breaks checked (batch two).** Each deliberate break below was applied on its own, and its test failed: a wrong
progression class (streamed and deep-range tests); half-gaps not advanced; large base primes skipped; the wrong
order of root of unity in `gmult`; even powers taken as algebraic (base); d = y taken for the roof. The first
break showed that the progression test compared the generator with itself, so it now compares with every prime
filtered by p mod m = 1. That break also made the square-root routines loop forever on a composite modulus. Every
square-root and root-of-unity search is now bounded, and each result is checked; a composite gives "no root" (a
test feeds Carmichael numbers and products of primes 1 mod 2^k). Before the fix, that test hung under a time limit.

## 7. Built (12 Dec 2026, 0.8.0): sieve depth from the cost of a test, for the eleven newer kinds

**The fault.** These kinds take their depth from a fixed rule, `auto_depth` = 2^20·(D/100)² with D the digits of
the window's first number, kept within 2^20 and 2^62, and sieve to it in one stage with no time check. The cost of
a test plays no part. A trial with 0.7.0 (unregistered; `cyclo-minus`, n = 11, 400 values of b, on the card) sieved
to 8,136,790,481 in 227 s on 12 threads and removed 356, about 7.7 thread-seconds per removed b, while the card's
trial gave 0.063 s per test and 25 tests were made. The −1 cyclotomic number has no progression of allowed primes
(about half of all primes can divide it, each needing a root), so its sieve is dear; `gfermat` at the same level
sieved 2,000 b in 1.5 s.

**Why the fixed rule over-sieves.** The stage from B/2 to B costs about c·B/(2 ln B) thread-seconds (c the cost
per prime) and removes about S·ln 2/ln B of S survivors, so the cost per removed candidate grows in proportion to
B/S. For the trial (c ≈ 7.5e-6 thread-s per prime, S ≈ 44) the last stage cost about 1,000 thread-seconds per
removed b against a card test worth about 0.76 thread-seconds. The balance point is near B = 6·10^6: about 0.3 s of
sieving, about 64 survivors in place of 44. These figures come from the formulas and one unregistered run; they
are estimates.

**Kinds at risk, from the formulas (not measured):** `cyclo-minus` and `cyclo` (the −1 number); `roof` (every prime
from 5); `gmult` (every prime 1 mod 4, small windows). Probably fine: `gfermat`, `cyclo-plus`, `gm-norm`, `em-norm`,
`gspiral`, `espiral` (progressions of allowed primes).

**The rule proposed (`--depth auto`).** Sieve to 2^16 and time it. Then stage by stage, doubling: predict the next
stage's cost from the last measured stage, predict its removals from the kind's sieve-factor model (not from
counts, which are too small in windows of a few hundred), and run the stage only if the predicted cost per removed
candidate is below the value V of removing one. V, in thread-seconds, is f·(t_first + Σ P(earlier members
prime)·t_j): on the processor t_first is the measured time of a test; on the card it is the card's time per test
times the threads (a removal saves a test's wall time, and a stage's thread-seconds spread over the threads); f is the share of survivors the hunt expects to
test (1 for a whole range; less with a target of finds, a time cap or a cap on tests). Bounds 2^16 and 2^62; stop
also if the sieve's time would pass half the predicted time of the tests; a window so small that testing everything
costs less than the first stage stops there. An explicit `--depth` is obeyed as now. On resume the depth reached is
kept and the window is not sieved again (the order of tests is a seeded shuffle of the survivors). Records written
under the old rule keep it.

**What cannot stay identical.** With a target of finds, the order of tests is a shuffle of the survivors, so a
different depth can change which prime is found first. Over a whole range the finds are the same at any depth.
Tests of the rule must compare whole ranges.

**Tests without timing:** the stopping decision as a pure function with injected stage times, survivors and test
time (the trial's numbers must give a depth near 2^22 to 2^23; a tiny window stops at 2^16; an explicit depth is
obeyed; the card's weight is applied; an old record resumes unchanged; two fixed depths over a whole range give the
same finds). **A recorded test of the gain** (to register first): the trial command on 0.7.0 and on the new build,
on the card and on the processor, with `gfermat`, `roof` and `gmult` as controls, three runs each, recording sieve
time, tests, test time, total time, depth, survivors and finds.

**To check as well:** in the K·2^m hunts on a card the time of a test is a wall-clock figure (1 / tests per
second) compared with thread-seconds of sieving, which may stop the sieve too early by up to the number of
threads.

**As built (0.8.0, `generator/kt-core/src/costdepth.rs`).** The design above, with these differences:

- **The survivor model.** The removals of the next stage come from each family's own expected tests per find after
  a sieve to B, taken in proportion to the survivors: the base kinds' `tests_per_find` (the sieve factor of section
  1.3), the sparse kinds' `window_tests_per_find`, and for the spiral kinds, which have no density of their own,
  1 / ∏_(q<B') (1 − 1/q)^(−1) with B' = max(B, law modulus + 1) (`survivor_model`). The spiral model is the
  weakest: it takes every admitted prime as removing 1/q on average.
- **The cost of the next stage** is the last stage's thread-seconds scaled by the ratio of the primes in the two
  stages (prime number theorem). The first stage holds fixed work (the small primes that clear most bits of a large
  window; the spiral family tries every class of every prime below 2^11), so it runs in two calls, to 2^15 and to
  2^16, recorded as one stage, and the second stage is predicted from the slice [2^15, 2^16) alone (review of
  12 Dec: predicted from the whole first stage, a dear first stage stopped the sieve at 2^16).
- **The survivors** of each stage are counted from the sieve's bits after it (review of 12 Dec: they were counted
  from the window's candidates less the removals, which for `gm-norm` and `em-norm`, whose sieve clears the p that
  are not prime before the first stage, overstated them about three times at p up to 1,300, loosened the half-time
  rule and sieved two or three stages too deep). The record's optional `sieve_value` gives the V weighed.
- **Flat stretches.** Where the model predicts no removal in the next stage (below a factor law's modulus, where no
  prime can divide), the stage is run while a deeper bound is predicted to remove some and the half-time rule
  allows; otherwise the sieve stops.
- **The later members.** V = t_first·(1 + P) for `cyclo`, P = min(1, e^γ·ln 2^20 / ln N) the chance of reaching
  the −1 member (small at every size the card takes). The proofs of finds are not counted: a sieve does not remove
  primes.
- **The processor's path.** On the processor V is the test of the path the session takes (`choose_path_timed`: the
  fast checked chain where it is faster, else GMP; with `--reduce vfft` the fast chain, timed), chosen once before
  the sieve for a new tag.
- **The card.** V is `threads / rate` with the rate of the card's batch trial; the hunt no longer times a batch of
  real tests (see below). Without a trial's rate a group of at most 16 is timed on its second call, after the first
  has built the kernels.
- **Later windows** are sieved to the first window's depth under either rule (no new decision per window), so a
  record of the fixed rule needs no branch: its depth is kept on resume and in later windows. `is_old_rule` tells
  the two texts apart for tests and readers.
- **`kt estimate`** of the base and sparse kinds runs the hunt's own first sieve and rule
  (`sieve_first_window`) with V = threads / rate; with no rate (`--no-trial`, no `--rate`) it keeps the fixed rule
  and says so. The spiral kinds give no estimate. The estimate's stage times are its own, so its depth can differ
  from a hunt's by a stage; no test compares the two depths under measured times.

**The check of section "To check as well" (the K·2^m hunts on a card): real, fixed.** The stage's cost was in
thread-seconds and the test time 1 / tests per second, wall time; a removal was valued at 1/threads of its worth.
From 0.8.0 the rule uses threads / rate (`search::sieve_test_time`), and `kt estimate --device gpu` predicts with the
same. K·2^m hunts on the card begun from 0.8.0 sieve deeper than before (by about log2 of the threads stages, fewer
where the half-time cap or the 2^40 cap binds); the record's `t_test` is still the card's wall seconds per test.

**The slow start of small card hunts of the base kinds (found with this work).** A rough, unregistered run of
`cyclo`, n = 11, 1,000 b, `--max-tests 40`, `--depth 4000000` with the build before 0.8.0 on a free card took 2.6 s
for the card's checks and batch trial, then 32.4 s timing the card on a whole batch of real tests whose results were
thrown away (the window's first 1,000 b, run in a chain of 1,024 lanes), 0.07 s of sieve, then 30.2 s for its 40
tests, because a part-filled batch ran in a chain of the full 1,024 lanes (copies of its first b). With a card
shared with other work (the trial's rate a quarter of this) the same two parts took about 127 s and 57 s. Fixed:
the test time comes from the batch trial's rate; a part-filled batch runs on 1, 8 or 64 lanes, the least that hold
it (`part_lanes`; a power of two per remainder, as first built, would make up to eleven lane counts at a batch of
1,024, each with its own kernels, past the card's store of programs, now 24); and the trial tries no batch above the tests the hunt can make (`trial_sizes`, from
`basehunt::tests_ahead`), each row lasting a hundredth of the card's predicted time for them, between 0.05 s and
1 s (`row_seconds`). The recorded comparison is T58 in TESTS.md.

**Rough figures after the change (unregistered, single runs, 12 threads, the card partly shared).** `cyclo-minus`,
n = 11, 400 b, `--device gpu --primes 1`: before, 24.7 s to the test time (3.5 s of checks and trial, then the timing
batch), 327 s of sieve to 8,136,790,481 (44 survivors), 220 s of tests and the proof, 571 s in all; after, 1.2 s,
1.6 s of sieve in eight stages to 2^23 (62 survivors), 171 s of tests and the proof (most of it the N + 1 proof of
the find), 174 s in all; both found 20165^2048 − 20165^1024 − 1 (8,816 digits). `cyclo`, n = 11, 1,000 b,
`--max-tests 40 --depth 4000000`: before 65.5 s, after 9.1 s on the first run (about 5 s of it building the
kernels for a batch of 64, which the card driver then keeps) and 3.1 s on the next. These runs were made before the
review's changes (the first-stage slice, the survivors from the bits, the fixed lane counts); they are not
measurements of the build as it now is. T58 is the recorded comparison.

