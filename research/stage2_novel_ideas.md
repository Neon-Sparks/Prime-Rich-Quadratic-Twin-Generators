# Stage 2: new ways to cut the time per twin (K·2^m ± 1, 10,000 to 75,000 digits)

Written 7 Dec 2026. Extends `stage2_speedups.md`; it does not repeat what is there.
Labels: **[opened]** = page fetched and read; **[search]** = seen only in a search snippet; **(our estimate)** = my own
arithmetic, not a published result. Small Python estimates only (no long runs).

## 0. The frame everything below rests on

After a sieve to B, time per twin = (tests per twin) × (time per test) + (sieve time per twin), with

- tests per twin ≈ (ln N / (e^γ ln B))² (measured to fit in `results/stage2/calibration.md`);
- this does **not** depend on the form, on K, or on C2, once B is past the primes where a form is special
  (P(prime | no factor ≤ B) ≈ e^γ ln B / ln N for any number that behaves randomly above B).

So only three levers exist: **(a) faster squaring, (b) deeper sieve for the same cost, (c) more hardware busy.**
Every idea below is judged by which lever it pulls and by how much.

Tests per twin by depth (our estimate, formula above):

| digits | B = 2^40 | 2^44 | 10^15 | 10^16 | 10^17 |
|---|---|---|---|---|---|
| 10,000 | 217,000 | 180,000 | 140,000 | 123,000 | 109,000 |
| 30,000 | 1.96 M | 1.62 M | 1.26 M | 1.11 M | 0.98 M |
| 70,000 | 10.7 M | 8.8 M | 6.9 M | 6.0 M | 5.3 M |

---

## 1. Choice of form

### 1a. High-C2 k as a multiplier (K = k·c², or the Stage 1 table k)
- **Does not lower tests per twin, at any practical sieve depth.** The Stage 1 advantage sits at small primes
  (below the Stage 1 cutoff, about 10^8). Every sieve we run goes past 10^9, so after sieving the survivors of a table k
  and of a random k are equally likely to be twins.
- Our own data agree: T14 in `calibration.md` gives 412 tests per twin for the table k at auto depth, against
  396 to 553 for ordinary k (same order, noise dominated). [project data]
- With m fixed, K = k·c² is quadratic in c. Sieving over c needs two square roots mod every p
  (Tonelli–Shanks, about log p multiplications) on top of 2^(−m) mod p. That makes each sieving prime about 2–3x dearer
  **(our estimate)**, so B ends up shallower and tests per twin go **up** by a few percent.
- Gain: **1.0x or slightly below.** Verdict: do not use for record hunting. (Fine for the general k·n² mode.)

### 1b. The cyclotomic twin family b^(2^(j+1)) − b^(2^j) ± 1 (what most top-20 twins use)
- **What the record list shows** (https://t5k.org/top20/page.php?id=1 and the search page, [opened]):
  - 11 of the top 20 twins are x² − x ± 1 with x = b^4096 or b^8192, for example
    504983334^8192 − 504983334^4096 ± 1 (71,298 digits, Jan 2024) and 669821552^16384 − 669821552^8192 ± 1
    (144,605 digits, Apr 2024).
  - **Ranks 12 to 20 all sit between 71,298 and 76,000 digits, exactly our top size.** All 9 were found Jan–Mar 2024.
- **Why the form is special.** The +1 side is x² − x + 1 = Φ6(x) = Φ(3·2^13)(b) for x = b^4096. Its prime factors must be
  ≡ 1 (mod 24,576), so only 1 prime in 8,192 needs sieving on that side. The +1 side is listed as "generalized unique".
  - The prime page for 504983334^8192 − … + 1 ([opened] https://t5k.org/primes/page.php?id=136850) shows the
    command `pfgw64 … -q"Phi(3,-504983334^4096)"`, an N−1 proof (BLS, 38.46% factored), an AVX-512 FFT length of 24K
    for 236,845 bits, and about 75 s on a cloud machine.
  - The −1 side is proved with an N+1 test, since (x² − x − 1) + 1 = x(x − 1) is half factored.
- **Does it beat K·2^m ± 1? Hardly (our estimate):**
  - **Arithmetic: no gain.** 24K words for 236,845 bits is 9.7 bits per word, the same as gwnum's zero-padded K·2^m.
  - **Twin probability after sieving: no gain** (section 0).
  - **Sieve cost, +1 side: cheaper.** Primes ≡ 1 mod 24,576, with 8,192 roots each, cost about 1 multiplication per
    ordinary prime, against about 18 to 25 for 2^(−m) mod p. That side can go about 15x deeper, and ln B rises by
    about 2.7, so **about 8% fewer tests**.
  - **Sieve cost, −1 side: dearer.** It needs 4096-th roots mod p (Adleman–Manders–Miller style, about 2–3x our cost per
    prime), so it ends up about 3% shallower.
  - **Net about 1.05x**, with high effort: base-b (not base-2) arithmetic, a new sieve, and N±1 proofs with partial
    factorisation.
- Why those searchers chose it: **not found** (no discoverer write-up located; mersenneforum is not fetchable).
  Likely reasons are the existing tooling (PFGW's Phi(), GFN-style sieves) and the "generalized unique" listing.
  **Verdict: not worth switching.** Still worth knowing: the 71k–76k-digit rungs of the twin list are crowded by this family.

### 1c. What the K·2^m record searches choose (facts)
- They fix n and vary K.
  - **2016 record**, 2996863034895·2^1290000 ± 1: K is 42 bits.
  - **Jan 2026**, 152748736824915·2^480480 − 1: K is 47 bits; proof code A90 credits TwinGen, NewPGen, TPS and PRST.
    Its verification used generic reduction, FFT 48K, 1,080 s ([opened] https://t5k.org/primes/page.php?id=141439).
  - **Jun 2025**, 15898321815·2^333645 − 1 (Batalov, NewPGen + PFGW): K is 34 bits; zero-padded FMA3 32K, 137 s for
    333,645 bits, or 10.2 bits per word ([opened] https://t5k.org/primes/page.php?id=140888).
  - **May 2025**, 1867513233·2^266698 − 1 (80,294 digits): K is 31 bits; credits Tornberg, TwinGen, LLR
    ([search] https://t5k.org/primes/page.php?id=140724).
- **TwinGenX** (Underbakke) sieves k·2^n ± 1 with "multiple n ranges … multi-core … multiple density sieves"
  ([opened] https://t5k.org/bios/page.php?id=440). Its download page (underbakke.com/primes) refused the connection.
  Its snippet says it has single/double/triple/quad sieve modes, and that when k·2^n − 1 is prime you "test 3 more
  possibilities" (that is for Sophie Germain–type chains, not plain twins) [search].
- **TPS sieve depth:** the n = 1,700,000 drive was sieved to 1.9·10^15 over K from 700G to 24T, leaving 6.27 M candidates
  ([search], see `stage2_prior_work.md`).
  - At that size, P(−1 prime | survivor) ≈ e^γ·35.2/1.18·10^6 ≈ 5.3·10^−5. So **the whole drive expects about 330 −1 primes
    and only about 0.02 twins (our estimate).**
  - Big TPS drives are long shots, and they pay off in Riesel primes for the top-5000 list.
  - Published tests-per-twin figures for any drive: **not found**.

### 1d. Raising P(+1 prime | −1 prime)
- Knowing that N−1 is prime changes the chance that p | N+1 from 1/p to 1/(p−1) for p > B. That is a negligible
  effect, in the wrong direction **(our estimate)**.
- The +1 test is run about once per 400 (10k digits) to 2,500 (70k) tests, so it is 0.04–0.25% of the work.
  Making it cheaper or likelier is worth nothing.
- **No trick found.**

---

## 2. Cheaper rejection before a full test

- **A quick PRP filter cheaper than one exponentiation** for these forms: **not found**. Fermat, Proth and LLR all
  need about m squarings, and no published early-abort exists for any of them (none found).
- **Deeper trial factoring of single candidates (GPU or CPU): does not help.** For p | K·2^m ± 1 you need 2^m mod p.
  The fixed-m sieve computes it once per p for all K, so trial factoring one candidate is the sieve with a range of 1:
  the same cost per prime for one candidate instead of all of them **(our arithmetic)**. Factors of K·2^m ± 1 have no
  restricted form, unlike Mersenne factors (2kp + 1), so there is nothing like mfaktc's candidate thinning.
- **Product trees / batch GCD for primes above B: no.** The product of the primes up to 2^40 has about 1.6·10^12 bits.
  The sieve's cost of about 20 multiplications per prime is far cheaper **(our arithmetic)**.
- **Sharing squarings across K:** the moduli differ, so nothing is shared. Working mod a product N1·N2 is the
  already-rejected "mod PQ" idea. **No published method found.** The only sharing that works is *hardware* sharing (§3a).
- **Extra factoring on the +1 side before its test:** worth nothing (§1d).

---

## 3. Arithmetic

### 3a. NEW: "vertical" SIMD — 8 candidates per thread, one per AVX-512 lane
- **What it is.** All candidates share m, so every transform has the same length, twiddles, weights and digit size.
  - Put candidate i in lane i of every 512-bit register. Each butterfly is then a plain 8-wide operation of the scalar
    algorithm, with no in-register shuffles, transposes or permutes.
  - Twiddles are broadcast scalars, so there are 8x fewer twiddle loads.
  - **Carry propagation and our linear special-form reduction**, which are serial within one number, become
    8-wide SIMD across numbers. Only K differs per lane (a vector of 8 K values).
- **Why it fits here:**
  - At 10,000 digits one zero-padded transform is about 2K–2.3K complex values, about 37 KB. Eight lanes are about
    300 KB, inside the 512 KB L2 per core (Rocket Lake spec value, not cited).
  - The rustfft spike measured 2–3 µs of the 15 µs per squaring in packing and carries [project data].
    This removes most of that.
  - Mixed radix (3·2^j, 5·2^j, 7·2^j) costs no extra SIMD work, because the code is the scalar algorithm.
    So the "sit under an FFT step" gain comes almost free.
- **Conflict with the twin early exit: none.** All 8 lanes end together (same m). A −1 prime's +1 test joins a later batch.
- **Evidence:**
  - genefer22/26 batch 8–32 GFNs per GPU run (cited in `stage2_speedups.md`). The genefer22 README does not say
    whether its CPU code batches ([opened] https://github.com/galloty/genefer22).
  - A published CPU Proth/LLR program that batches across candidates: **not found**.
- **Gain (our estimate):** 1.2–1.5x at 10k digits over a one-number-at-a-time AVX-512 FFT of equal quality.
  At 70k digits 8 lanes use about 1.5 MB per thread, which falls out of L2 (12 MB L3 shared by 6 cores), so about
  1.0–1.2x there unless 4 lanes or cache blocking are used.
  The code is also *simpler* to write than a shuffle-heavy horizontal AVX-512 FFT, so this replaces work rather than
  adding it.
- **Risk:** L2 pressure with 12 hyper-threads (use 6 threads × 8 lanes); and 48 candidates in flight, which is fine
  with sieve pools of 10^5+.

### 3b. CHALLENGE: AVX-512 itself buys little on this CPU
- Rocket Lake has **one 512-bit FMA unit** (ports 0+1 fused). AVX2 has two 256-bit FMA ports, so the **peak double
  FMA rate is the same** (8 per cycle either way)
  ([search] https://www.sisoftware.co.uk/2021/04/29/intel-11th-gen-core-rocketlake-avx512-performance-improvement-vs-avx2-fma3/
  "512-bit (1x FMA Unit)").
- The 1.3x AVX-512-over-FMA3 figure in `stage2_speedups.md` came from an i9-7920X, which has **two** 512-bit FMA units.
- On this chip AVX-512 helps through 32 registers, masks and fewer instructions, not raw FMA rate. Expect about
  1.1–1.2x over a good AVX2 FFT **(our estimate)**. The "3x with the AVX-512 transform" success target in spec §6.3
  may be optimistic; most of the gain must come from a better transform structure (§3a), not wider vectors.
- Verify by timing one radix-4 pass in AVX2 against AVX-512 on this PC (a 30-minute micro-benchmark).

### 3c. IFMA 52-bit NTT against the double FFT
- One 50-bit prime allows about (50 − log2 L)/2 ≈ 19 bits per word at our lengths, the same as the double FFT.
  Two primes give about 44 bits per word but need two transforms plus CRT **(our estimate)**.
- IFMA (vpmadd52luq/huq) also runs on the single 512-bit port. A modular multiplication needs about 4 IFMA plus
  corrections, against about 3 FMA for a complex multiplication's share.
- **Expected speed: about equal (0.9–1.1x).** The only prize is exactness, which removes the round-off checks.
  Per-instruction latency and throughput for IFMA on Rocket Lake: **not found** (uops.info lists Rocket Lake but the
  entry was not retrieved).
- The spec's call to skip it for now is right.

### 3d. Small K (≤ 15–20 bits) so a direct IBDWT avoids zero-padding — does it pay?
- **Per squaring:** gwnum runs 12.0–13.5 bits per word all-complex for 9–15-bit k, against 9.8 zero-padded
  (table in `stage2_speedups.md`). That is **only about 1.22–1.38x**, not 2x: Percival's precision loss from K eats
  most of the "half length". At 20–21 bits gwnum already prefers zero-padding, so there is **no gain at K ≈ 2^20**.
- **Sieve cost:** K < 2^15 gives 16K odd K per m, and about 10 survivors per m at 10k digits. A twin then needs about
  13,000 m values (10k digits) to 600,000 (70k). Consecutive m share 2^(−m) by one halving, so each prime costs about
  3 cheap operations per m, against about 18 multiplications once for a single big-K m. That makes each prime
  about 70x (10k) to 3,000x (70k) dearer; B drops, and tests per twin rise about 1.3x (10k) to 1.6x (70k)
  **(our estimate)**.
- **Net: about 0.95x at 10k and a clear loss at 70k.** Proofs are unaffected (K odd, K < 2^m holds).
- K = small·2^j is the same number as a small K with m + j, so it gives nothing new.
- K smooth (only tiny primes, e.g. 3^a), which Percival's bound tolerates: too few candidates per m; same verdict.
- **Verdict: keep big K and zero-padding.** This matches what every record search does (31–47-bit K).

### 3e. Gerbicz check to buy bits per word
- With the per-squaring max-error check already in the spec, a Gerbicz check would let digits go about 0.5–1 bit
  larger (about 3–5% shorter transforms) **(our estimate)**. Small gain, low effort, so do it after §3a.
- Gerbicz–Li for LLR exists in PRST v11 (cited in `stage2_prior_work.md`).

---

## 4. Search strategy

### 4a. Sieve depth: how deep, and when the GPU sieve pays (quantified)
- **Optimal depth:** one prime p removes about 2T/p of the T candidates that will actually be tested. So the best depth is
  B* ≈ 2·T·t_test·(primes sieved per second) — machine time per test against sieve rate **(our arithmetic)**.
  - **CPU now:** about 3·10^7 primes/s (from cal_rec_3000: π(2^35) in about 35 s). With 2–3x faster FFT tests at 10k digits,
    B* ≈ 2^39–2^40. So `AUTO_CAP = 2^40` is right for a CPU-only sieve, and a faster test *lowers* the right CPU depth.
  - **GPU sieve rate on the RTX 4070 (our estimate):** about 1–4·10^9 primes/s. That assumes 64-bit Montgomery on INT32
    at about 30 instructions per multiplication and about 20 multiplications per prime. Published twinsieve/tpsieve GPU
    rates: **not found**.
    - 10^15 takes about 2–8 h, 10^16 about 20–80 h, 10^17 about 8–30 days.
  - **10k digits:** B* ≈ 2·10^13 to 8·10^13 for one twin, giving tests per twin about 155k–165k against 217k:
    **about 1.35x**. For 20 twins from the same m, B* rises about 20x to around 10^15: **about 1.55x**.
  - **70k digits:** B* ≈ 3·10^16 to 10^17, giving 5.3–6.0 M against 10.7 M at 2^40: **about 1.8–2.0x**.
    This matches the spec's 10^16–10^17 plan.
- **New point: while the GPU is not testing, its sieve time is free.** Run the GPU sieve *during* the CPU tests on one
  big pool for one m, and remove struck K from the untested queue as it deepens. The CPU tests candidates in random
  order, so the average depth seen by tests is the depth reached halfway through. No published description of this
  pipeline was found; it is standard engineering.
- **Use one m for many twins.** The cost per prime does not depend on the K range once p is larger than the range, so a
  single deep sieve over a big K range (up to 2^50 or more is free in zero-padded arithmetic) serves every later twin
  at that m. Choose one m per size band and keep reusing its sieve file.

### 4b. Many m in parallel / variable-m searches
- For big K there is **no gain**: one m with a larger K range costs the same per prime, while each extra m adds work per
  prime. This is why every record search fixes n.
- Many m only pays with small K (§3d), and that does not pay overall.

### 4c. Sit just under an FFT length
- Already known (1.1–1.3x). Section 3a makes 3/5/7·2^j lengths cheap, so it is near free once 3a exists.

### 4d. CRT wheel on K
- Mod 3, K ≡ 0 is forced (the other classes kill a side); mod 5, 3 classes of 5 survive; and so on. A wheel mod
  3·5·7·11·13 keeps about 9.9% of K, shrinking the bitmap and the small-prime work about 10x.
- It does not change the deep-prime cost (the exponentiation), so the gain in time per twin is **about 1.0x**.
  It helps memory only. Low priority.

---

## 5. Anything else
- **Stage 1 prime-rich k as K multipliers:** no gain in record mode (§1a); confirmed by T14.
- **Choose m = 2^j so 2^(−m) mod p needs only squarings:** saves a handful of cheap doublings per prime, about 1.0x.
- **Test base / side order:** Proth (+1) and LLR (−1) cost the same (1.171 against 1.178 s, `calibration.md`).
  Order does not matter beyond "−1 first".

---

## Ranked: what to build next for the biggest gain per effort

Gains are on time per twin unless stated; all are **our estimates** unless marked measured.

| rank | idea | gain at 10k digits | gain at 70k digits | effort | risk | proof conflict |
|---|---|---|---|---|---|---|
| 1 | **Vertical SIMD: 8 candidates per thread, one per AVX-512 lane**, as the design of the own transform (§3a); carries and special reduction 8-wide | 1.2–1.5x over a one-number AVX-512 FFT | 1.0–1.2x (L2 limit; use 4 lanes or blocking) | medium (replaces planned horizontal AVX-512 work) | L2 pressure; 48 tests in flight | none |
| 2 | **GPU fixed-m sieve, running during CPU tests, on one big pool per m** (§4a) | 1.35x (one twin) to 1.55x (20 twins at one m) | 1.8–2.0x | medium | GPU rate is an estimate; confirm with a kernel spike | none |
| 3 | **Re-target spec 6.3 expectations: AVX-512 width alone gives about 1.1–1.2x on this CPU** (§3b); benchmark AVX2 against AVX-512 for one pass before writing the full transform | avoids a wasted week, not a speed-up | same | very low | none | none |
| 4 | Mixed radix 3/5/7·2^j plus m under the step (known, cheap after rank 1) | 1.1–1.2x | 1.1–1.2x | low after rank 1 | none | none |
| 5 | Gerbicz check to allow about 0.5–1 more bit per word (§3e) | 1.03–1.05x | 1.03–1.05x | low–medium | none | none (strengthens results) |
| 6 | GPU batched NTT tests (already planned; still the largest single multiplier) | see `stage2_speedups.md` (5–10x at 70k) | same | high | high | none |
| — | Cyclotomic x² − x ± 1 family (§1b) | about 1.05x | about 1.05x | high | medium | proofs need N±1 with partial factors; feasible |
| — | Small K plus IBDWT plus many m (§3d) | about 0.95x | loss | high | — | none |
| — | IFMA NTT instead of double FFT (§3c) | 0.9–1.1x (exactness only) | same | high | low | none |
| — | Stage 1 k or K = k·c² (§1a) | 1.0x or slightly below | same | low | — | none |
| — | Deeper per-candidate TF, batch GCD, early abort, sharing squarings (§2) | none | none | — | — | — |
| — | CRT wheel on K (§4d) | about 1.0x (memory only) | same | low | — | none |

Ranks 1 + 2 + 4 together come to about 2–2.5x at 10k digits and about 2–2.5x at 70k on top of the own-FFT baseline
**(our estimate)**, before any GPU testing.

## Not found
- Published tests-per-twin or twins-per-CPU-year for any TPS or PrimeGrid twin drive.
- Sieve depth used for the 2016 record (n = 1,290,000), for the 2025–2026 records, and for the 2024 cyclotomic twins.
- Who searched the b^8192 − b^4096 ± 1 twins and why they chose that form (discoverer write-up).
- GPU speed of tpsieve, twinsieve (mtsieve OpenCL) or TwinGenX, in primes per second.
- Any quick probable-prime filter cheaper than one exponentiation for K·2^m ± 1.
- Any CPU Proth/LLR program that batches several candidates across SIMD lanes.
- IFMA (vpmadd52) latency and throughput measured on Rocket Lake.
- The genefer22 CPU transform details (README silent).
- TwinGen's own documentation (underbakke.com refused the connection).

## Measured on this PC, 7 Dec 2026 (controller micro-benchmark, throwaway)
One radix-2 butterfly pass over split real/imaginary f64 arrays with an FMA complex twiddle multiply. Single thread,
ns per butterfly; the AVX2 code uses 4-wide vectors, the AVX-512 code 8-wide.

| complex length | working set | AVX2 | AVX-512 | AVX-512 gain |
|---|---|---|---|---|
| 2,048 | 48 KB | 0.654 | 0.429 | 1.52x |
| 4,096 | 96 KB | 0.588 | 0.478 | 1.23x |
| 18,432 (8 lanes × 2,304) | 432 KB | 0.656 | 0.567 | 1.16x |
| 65,536 | 1.5 MB | 0.856 | 0.844 | 1.01x |

- On this one-FMA-unit chip, AVX-512 still gains 1.2-1.5x while the data sits in L1/L2, because it halves the load,
  store and instruction counts.
- The gain vanishes once the data falls out of L2.
- So the in-cache passes and blocking decide the speed. The "1.1-1.2x" estimate above is slightly pessimistic for
  in-cache work.
- The 8-lane design (§3a) keeps a 10k-digit batch at about 430 KB, close to the 512 KB L2; 4 lanes may be the better
  point at 10k digits.

### Compiler flag check (7 Dec 2026)

Building with `-C target-cpu=native` (AVX-512 enabled for the compiler) did not speed up the rustfft squaring:
25.5-25.8 µs per 10,000-digit square against 23.5-23.6 µs for the normal build, run side by side twice
(30k digits: 68.9 against 64.0-64.6 µs). The compiler does not vectorise the scalar parts by itself, so the
gain has to come from hand-written SIMD (vertical SIMD across candidates, Task 3).

---

## Ideas after T27b and T34 (8 Dec 2026)

Where we stand, measured: at 10,000 digits kt runs 18.9 −1 tests/s on the whole PC, PFGW 20.9 (T27b). At 20,000
digits kt is at 0.57 of PFGW. A 10,000-digit twin costs about 3.3 h (model of T34; T35 is measuring it). Every
idea below is a guess until it has a pre-registered test with a number; "gain" is what I expect, not a result.

| # | Idea | Why it might pay | Expected gain | Cost | Status |
|---|---|---|---|---|---|
| A1 | **Layout at 20,000 digits and above.** Three things to try together: 22-bit digits where the checked chain makes a tighter round-off margin safe (§3e); a higher limit on wrapped coefficients; fewer lanes or blocked passes where 8 lanes no longer fit the core's own cache | At 20,000 digits the transform runs at length 4,096 because length 3,072 would need 183 wrapped coefficients (limit 128); with 22-bit digits the product fits 3,072 with no wrap at all. Eight lanes at length 4,096 are about 520 KB of working data, about the size of one core's second-level cache; kt's gap to PFGW is larger on the whole PC (1.76x) than on one thread (1.55x), which fits a memory limit. Both causes are hypotheses | 1.2-1.4x at 20,000 digits; nothing at 10,000 | low to medium: table and limits, then `kt bench` | to pre-register |
| A2 | **Lanes and threads per joule for the own transform.** 4 lanes (AVX2) against 8 (AVX-512), and 6 against 12 threads, in short hunts at 5,000, 10,000 and 20,000 digits | The PC is held to 65 W, so what counts is tests per joule. T20 did this for the rustfft chain only (AVX2 was 3-4% faster on 12 threads at 10,000 digits). T27b: 6 copies give 16.8, 12 copies 18.9 | 0-5%, or a confirmed default | very low: four 10-minute hunts | to pre-register |
| A3 | **Closing the last 11-16% to PFGW at 5,000-10,000 digits.** The transform is 89-92% of a step. Candidates: fewer passes over memory (larger radix steps, two blocked passes), weighting and carry fused into the first and last pass | gwnum does both; our step is 5.89 µs, PFGW's whole test is 5.37 µs per squaring | up to 1.1-1.15x | high: a spike with a go or stop rule first, as T32 | idea |
| B1 | **Sieve cap 2^40 → 2^44 for `--depth auto`** | T34's model: the best CPU depth at 10,000 digits is 2^42 (4%); deeper pays more at larger sizes and with more twins per pool | 1.04x at 10,000 digits | very low | to pre-register |
| B2 | **GPU sieve** (plan 2B, T23-T26), running while the CPU tests | model of T34: 2.5-2.7 h per twin against 3.3 h | 1.24-1.35x at 10,000 digits, more above | high (plan exists) | next large build after T35 |
| B3 | **A hunt that moves on to the next K range by itself** | A record hunt sieves at most 10^9 K. At 10,000 digits that pool holds about 5 twins, at 20,000 digits about 1: a hunt for 3 twins can run out. Today the user must start a second tag | no speed gain; removes a trap for larger sizes | low to medium | **to build as an extra option of `kt hunt`** (the author, 8 Dec 2026), before the front end (8 Dec 2026: the author asked whether some seeds give no twins; none is known to be bad, but a capped pool can hold fewer twins than asked for, and `kt hunt` should print the expected twins of its pool and that chance at the start) |
| C1 | **GPU tests** (batched, on the graphics card) | the largest single factor left; the card has its own power budget | several times, unmeasured | high | after V2, the author's decision |
| D1 | **One pooled test of the count model over every hunt** (T13, T18, T22, T31, T33, T34, T35): −1 primes and twins found against expected, 300 to 10,000 digits, and survivors of the sieve against Mertens' formula | the records exist; it is the evidence for the paper's named working assumption (P11) | none in speed; a stronger paper | very low | to do with paper V2 |
| D2 | **Ceiling for C2 under GRH** (T38, P12) | says how close the best k are to the best possible | none in speed | low | optional, roadmap |
| E1 | **Graphical front end** (`kt gui`) | the author's request, 8 Dec 2026: start and follow a hunt without a terminal | none in speed; more users | medium | design in progress |
| E2 | **Shared hunting**: a table in the repository of (m, K range) already searched, and a line in the README on choosing a free range, so that people with stronger PCs do not repeat work | the project's aim is that others find larger twins | none on one PC | very low | idea |
| E3 | **Checked chain for the rustfft path** | CPUs without AVX2 keep 1-in-100 spot checks today | cover, not speed | medium | idea, low priority |
| E4 | **Keep the single primes.** A hunt proves many primes K·2^m − 1 whose +1 side is composite (274 at 10,000 digits after 122,000 tests of T35) and keeps only their count. Write their K to a file next to the record | they are proven primes of the hunt's size and cost nothing more to keep; they are also the raw data for the count model (D1). They are not twins and not of record size | none in speed | very low | **to build** (the author's decision, 8 Dec 2026, after asking what the −1 primes are). Built with B3, after T35 ends; hunts run before it, T35 included, keep only the count |
| E5 | **An easy way to get the program.** Today a user must install Rust, MSYS2 and four packages and build for some minutes. Offer the built program as a download: one file, `kt.exe` for Windows and `kt` for Linux, on the repository's Releases page; the README starts with "download, run", and building from source moves to its own file for developers | the author, 8 Dec 2026: "this is too complex, we need an easier way for users to install the software". Checked the same night: `kt.exe` is one file of 3.2 MB that needs only Windows' own system libraries; GMP is built into it in its portable form (the GMP crate configures `--enable-fat`, routines chosen at run time), the workspace sets no CPU-specific compiler flag, and the own transform picks AVX-512, AVX2 or the older chain at run time. So one file should run on any 64-bit x86 PC; to be confirmed on a second, older PC before it is promised. The repository's licence (GPL 3) allows shipping GMP inside it | none in speed; many more users | low: a build on GitHub for each version (needs the author's yes, as GitHub Actions does), or a build on this PC uploaded by hand | proposed; waits for the author's answer; released with V2, when the front end is in |

Looked at again and still rejected:

- **Small K with a direct transform modulo N** (§3d): about 0.95x at 10,000 digits once the sieve cost is counted.
- **A P−1 factoring step before each test:** about 2,900 squarings (9% of a test at 10,000 digits) for a chance of
  a factor of the order of 1-2% beyond a sieve to 2^40 (my estimate): a loss at these sizes.
- **One chain modulo the product of both sides:** a 20,000-digit squaring costs more than twice a 10,000-digit one,
  and the +1 side is only needed for the 0.2% of candidates whose −1 side is prime: a loss.
- **Ordering candidates by chance of being prime:** after the sieve the model gives every survivor the same chance.

Nothing here is a method unknown to the field. The parts of this project I have not found described elsewhere
remain the ones marked NEW above (eight candidates per thread, one per vector lane, with the checked chain on
top), and the search for the best k itself.

### For much larger twins (institutions with bigger machines), noted 8 Dec 2026

The author's point: the software may be used by institutions that can look for much larger twins. What the
program can and cannot do there today, from the code and the measurements, and what would have to change. The
largest twin I know of has 388,342 digits (2996863034895·2^1290000 ± 1, found in Sep 2016; checked against the Prime Pages' list
of the twenty largest known twins on 8 Dec 2026, where it is still first).

| # | Limit today | What it means at large sizes | What to do | Status |
|---|---|---|---|---|
| S1 | We have measured kt against PFGW only up to 20,000 digits, where it is at 0.57 of PFGW's rate | nobody knows how kt behaves at 50,000 to 400,000 digits | **a size ladder:** `kt bench` against PFGW at 20,000, 50,000, 100,000, 200,000 and 400,000 digits, a few numbers each, one thread and whole PC. Cheap, and it says where the work is | to pre-register; first of this list |
| S2 | The own transform's table ends at length 49,152 with 19-bit digits: numbers up to about 281,000 digits (an earlier version of this line said 296,000, from 20-bit digits; the table has 19 there). Above that a hunt falls back to the older, slower chains | a record-size twin (over 388,342 digits) is outside the fast path | longer lengths in the table, and at these sizes a transform that works in blocks fitting a core's cache (eight lanes at length 49,152 are about 6 MB of working data per thread) | **to build** (the author, 8 Dec 2026: "make a larger transform table so other users can try breaking the record"); plan in `docs/superpowers/plans/2026-12-08-transform-length-and-table.md`, after T39 and A1 |
| S3 | A hunt sieves one pool of at most 10^9 odd K on one machine | at 388,000 digits a twin needs of the order of 10^8 tests, months to years of machine time: only many machines can do it | **splitting a hunt over machines:** one sieve file, each machine takes a numbered slice of the test order (`--part i/n`), and a command that merges the records. Also B3 (the next range by itself) and K wider than 40 bits | idea; design before build |
| S4 | A stop takes effect at the end of a batch, and a test in progress is not saved | at 388,000 digits one group of eight tests would run for the better part of an hour or more (my estimate); a power cut or a queue's time limit loses it | checkpoints inside a test (the Gerbicz chain already keeps a verified state per block, which is the natural thing to save) | idea |
| S5 | A result from another machine has to be trusted or done again | an institution or a shared project wants composites verified cheaply | a short proof file per test that can be checked in a fraction of the test's time (the method PRST and the GIMPS programs use; from memory, to be read before it is designed) | idea, after S3 |
| S6 | Built and tested on Windows only, as far as this project has run it | institutions run Linux | build and run the test suite on Linux (an automatic build on GitHub for every push would show it stays working; that uses the repository's GitHub Actions, so the author is asked first) | **done 8 Dec 2026** as far as building and tests go: the automatic build on GitHub (`.github/workflows/build.yml`, with the author's yes) builds `kt` on Linux and Windows and all Rust tests pass on both; no timing on Linux yet |
| S7 | Tests run on the processor only | at large sizes a graphics card gains most (the notes estimate 5-10x at 70,000 digits) | C1, GPU tests | after V2, the author's decision |

The front end (E1) is designed with this in mind: it is a page served by `kt`, so it also works on a server with
no screen through an SSH tunnel, and the command line stays the complete interface for batch systems.

### A1 made concrete: sizes that just miss a shorter transform (8 Dec 2026, from the code, not yet measured)

Reading the size rule of the own transform (`vsq/mod.rs`: lengths 2^j and 3·2^j, at most 128 product coefficients
may wrap around) shows that the round decimal sizes above 10,000 digits are unlucky:

| digits | digits of 21, 20 or 19 bits | length used | fill | shorter length it just misses | wrap it would need there |
|---|---|---|---|---|---|
| 10,000 | 1,582 | 1,536 | 1.03 | (uses it, 91 wrapped) | |
| 20,000 | 3,164 | 4,096 | 0.77 | 3,072 | 183 |
| 50,000 | 8,305 | 12,288 | 0.68 | 8,192 | 225 |
| 100,448 | 16,684 | 24,576 | 0.68 | 16,384 | 599 |
| 144,654 | 24,027 | 24,576 | 0.98 | | |
| 200,700 | 35,091 (19 bits) | 49,152 | 0.71 | 32,768 with 20-bit digits | 1,135 |

Undoing w wrapped coefficients costs about w²/4 multiplications (the code's own note), against a transform whose
cost grows a little faster than its length. My estimate, to be measured: at 20,000 digits 183 wrapped coefficients
cost under 10% of a step and save a quarter of the transform; at 50,000 digits 225 cost a few percent and save a
third; at 100,448 digits 599 cost about a fifth and save a third. So raising the limit of 128 to a limit that
grows with the length, and choosing the cheaper of the two candidate lengths by estimated cost, could give about
1.2x at 20,000 digits, 1.3-1.4x at 50,000 and 1.2x at 100,000, for a change of a few lines plus its tests. A
short product done with a small transform of its own would remove the w² cost and make every size fill its
length. T39 tests the premise first (its sharp prediction: kt's rate against PFGW is higher at 144,654 digits
than at 100,448 and 200,700); the build is pre-registered after it.

**T39's ladder (8 Dec 2026):** the premise holds on one thread (kt / PFGW speed 0.40, 0.65, 0.50 at 100,448,
144,654 and 200,700 digits), though with the length full kt is still at 0.65. The whole-PC ratio, on which the
prediction was meant to be judged, was not measured at the two larger sizes, because the whole-PC rate
collapses above 20,000 digits (0.10 and 0.09 of PFGW at 50,000 and 100,448 digits). So the order is: the
whole-PC fix first (A4 below, after T43), this length choice second.

### After the outside suggestions of 8 Dec 2026 (see `prior_work.md`, last section)

| # | Idea | Why | State |
|---|---|---|---|
| E6 | **Export the sieved candidates** of a hunt in a list format that PFGW, LLR and PRST read (NewPGen or ABCD style; the exact header is to be checked against those programs when it is built) | a user with a large machine can sieve with `kt` and test with the program of their choice, and can check `kt`'s verdicts with it; it also makes our yardstick runs a feature instead of a script | proposed, small |
| A4 | **A transform that works in cache-sized blocks** (two passes over main memory per transform), or a choice of lanes and reduction by size and thread count | T39: at 50,000 digits 12 threads of `vfft` make less in total than one thread, 0.10 of PFGW. §3a had expected a milder loss ("at 70k digits 8 lanes ... fall out of L2 ... about 1.0-1.2x unless 4 lanes or cache blocking are used"); the measured loss is larger and starts earlier | T43 measures where and why; the build follows its result. Without it the larger table (S2) is of little use on a whole PC |
| - | P−1 factoring before a test, at 100,000 digits and more | the fixed cost (about 2,900 squarings) is under 1% of a test there, for a 1-2% chance of a factor | about 1% (our estimate): noted, not planned |

### The graphics card, asked again by the author (8 Dec 2026, after T39's ladder)

The author's question: "can't the GPU be used in another way to search? I don't see the GPU being used
effectively at the moment. We need a new approach." What was answered, from the notes above and
`stage2_speedups.md` §3; nothing here is measured.

- **Today `kt` does not use the card at all.** The standing decision was: graphics card after version 2.
- **Where the time goes.** In T35 the sieve took 744 s and the tests 29,237 s (97.5%). So a sieve on the card
  (B2) can only gain by sieving deeper: 1.24-1.35x at 10,000 digits by T34's model. The large factor can only
  come from running the tests on the card (C1).
- **Why the card suits the tests.** A hunt has thousands of candidates of one size. The own transform's idea
  (one candidate per vector lane, 8 at once) is the same idea a card needs, with hundreds per launch. The card's
  memory is not shared with the processor's cache, which is where T39 shows the processor path failing above
  20,000 digits. An exact integer transform (as genefer and PRPLL use on such cards; this card is weak in double
  precision) has no round-off error at all; the Gerbicz check then covers hardware faults.
- **What exists.** proth20 (K below 10^8 only), llrCUDA (double precision; reported as little faster than a
  processor), genefer (another form of number, batches of 8-32). A batched test on a card for K·2^m ± 1 with K
  of 30-64 bits was not found in the search of 7 Dec 2026, which is not proof that none exists.
- **The estimate on file:** 5-10 times the whole processor at 70,000 digits, less at 10,000 digits; scaled from
  timings at Mersenne sizes and unverified.
- **Costs and doubts.** High effort. The card draws up to about 200 W of its own, so the gain per joule is
  smaller than the gain per hour. Carries and the reduction by K are the hard parts on a card. The estimate may
  be wrong by a large factor in either direction.
- **Proposed:** a timing trial first, with a go or stop rule written down beforehand as for T32: batched
  squarings on the card at 10,000, 50,000 and 100,448 digits against the measured whole-PC rates (kt 18.9 tests/s
  at 10,000 digits; PFGW 0.818 at 50,000 and 0.145 at 100,448). Whether this moves ahead of the processor work
  (A4, A1, S2) is the author's decision; asked 8 Dec 2026.

### The route after the research round of 8 Dec 2026

The author approved both the graphics-card work and the processor work and left the order to be decided here
("you need to decide what's the best route"). Three research reports came in the same afternoon
(`stage2_speedups.md` Sections 8 to 11). The route, and why; it is reviewed after T43 and after T45:

1. **T39's proofs, T40, T43** end and are written up (running).
2. **T44: the own transform's table to about 749,000 digits** (S2). Small, asked for by the author, and it
   makes the fast path exist at record size. Its test says honestly whether it is also faster there.
3. **A rule that fits the groups to the cache** (threads and lanes by size, A4's small half), from T43's
   figures. Small, and it removes the worst whole-PC numbers.
4. **T45: the timing trial on the graphics card**, with its go or stop rule. This is the one item with a
   chance of several times the whole processor (estimate 3 to 7 times against PFGW's rate), and the research
   found no published batched test of this kind for K·2^m ± 1.
5. **Then one of the two large builds, chosen by T45:** on "go", the card path in `kt`; on "stop", the
   two-pass processor transform with more lengths (A4's large half, A1). The other waits.
6. **A decision for the author after T45, not before:** a second mode for the cyclotomic twins
   b^(2^n) − b^(2^(n−1)) ± 1, the form of 11 of the 20 largest known twins. It needs about half the transform
   work per bit and no reduction by K, and it suits a card; it also needs a new sieve and new proofs. T45's
   kernels are its starting point.

Small things that fit in between, in this order: export and import of candidate lists (E6, and reading the
lists of other sieves); round-off checked only near the digit-size limit with the Gerbicz check covering the
rest (a few per cent, to be measured); the next-range hunt and the primes file; the front end and downloads.
Not planned: an exact integer transform on the processor (a loss is likely), a test for both sides at once
(none is known), faster proofs for one PC (no gain).

### Decided by the author later on 8 Dec 2026

- **A second mode will be added:** twins b^(2^n) − b^(2^(n−1)) ± 1 (point 6 of the route above is decided: yes).
- **Every kind of search must run on a processor alone and, where there is one, on a graphics card:** "cpu and
  gpu modes should both be available so users/researchers can use it even if they have no gpu."
- **The author's own aim** is the fastest results this PC can give.
- **For later, not now** ("when everything is complete"): an installable version of the software, and extra
  features such as searches for single primes of other kinds. These are a roadmap entry only.

What it changes in the route: after T45 the card path is built so that the transform, the carries and the
batching are shared by both forms, and each form has a processor back end as well. Reading for the second mode
(Cyclo's transform, the sieve over b, the proofs with a part-factored N ± 1) started the same hour. The mode
gets its own design document and its own pre-registered tests before any of it is built. One point is open
and is said so to the author: whether the cyclotomic form is also cheaper on a processor is not established;
the "half the work per bit" arithmetic was for an exact integer transform, as on a card.

### Proofs with fast, checked arithmetic (noted 8 Dec 2026, from T39's proofs)

| # | Idea | Why | State |
|---|---|---|---|
| S8 | **Run the proof chains (LLR and Proth) with the fast arithmetic under an error check**, and keep the exact GMP chains as an option and for the separate checker | T39: proving the known 100,448-digit twin again took 52 minutes on one thread (three proofs running side by side), most of it GMP chains, where one fast test of that size takes under a minute; at 388,342 digits a GMP proof would take a day or more, which is why that proof was taken out of T39. In a hunt the proof is rare and the cost does not matter below about 50,000 digits; for record sizes it does. PRST does its proofs with fast arithmetic under a Gerbicz or Gerbicz–Li check (`stage2_speedups.md` Section 9) | idea; needed before the software is offered for record sizes. The Gerbicz check as kt has it covers plain squarings (the Proth chain); the LLR chain needs the Gerbicz–Li form or another check, to be read first |

### After the reading for the second mode (8 Dec 2026, `stage2_speedups.md` Section 12)

- **The order changed:** the card trial (T45) runs right after T43 and before the table work (T44). Its result
  decides the next large build, and the table work does not depend on it.
- **The finders' program for the second form is public:** Gallot's `ctwin` (MIT) tests the +1 member of a
  batch of b values on a card and sieves both members. So a second mode of ours would not be the first
  program for the form; what it would add is the −1 test, proofs with certificates, the checks and a processor
  path in one program.
- **New first step for the second mode, ahead of any design:** run ctwin's Cyclo on this card as a yardstick
  (as PFGW and PRST are used for K·2^m ± 1). It shows what a card does for that form today, and it is the bar
  a mode of ours has to reach.
- **The primes of T45 do not serve the second form:** it needs primes whose cofactor is divisible by 3 (roots
  of order 3·2^k). The structure of the kernels carries over; the constants and the first stage do not.
- **The −1 member needs no transform of its own:** it is tested about once in 5,000 candidates, so a
  zero-padded product with the wrap done by additions is enough.
- **Decided by the author (8 Dec 2026, after reading the finding above):** the second mode stays on the route,
  after the card decision, and the yardstick run of ctwin's Cyclo on this card comes first, before any design
  work for the mode.

### After T39's proofs, T40, T43, T45 and T46 (8 Dec 2026, evening)

What the five results change, and the order that follows from them (the order is mine to decide; reasons given).

| # | Idea | Why (measured) | State |
|---|---|---|---|
| R1 | **One rule for lanes, threads and chain**, from the transform length and the size of the shared cache: `--reduce auto` and the lane count chosen so that the working data of all threads fits | T43: 12 threads at 50,000 digits make 0.083 tests/s with 8 lanes, 0.283 with 4 lanes, 0.260 with the older chain. T40: 4 lanes already win by 10% at 20,000 digits. A user gets this today only by setting `KT_SIMD=avx2` or `--reduce fft` by hand | **built and measured (T47), behind `--load-trial on`.** A four-second trial under load instead of a formula; it took the best forced setting at all five sizes (3.9 times the default at 50,000 digits, 4.0 at 100,448). **The default since T48** (9 Dec 2026): three forced runs at 100,448 digits differed by 28% among themselves and the rule's three runs matched the fastest of them, so T47's one slow run was the run, not the rule. The chain is not part of the rule (the older chain gives up the check of every squaring) |
| R1b | **Take the time of one test from the load trial**, not from a measurement on one thread | T47: a new hunt at 100,448 digits measures for ten minutes before its first test (three samples of four numbers at 50.6 s each), and the figure is not what the loaded PC does. At 500,000 digits it would take hours. The sieve's depth rule uses this figure | before T44's rows are used in hunts. T48 adds a caution: the trial's one-second reading of the taken setting wandered between 14,404 and 19,132 squarings per second, so the figure needs a longer or repeated reading before the sieve's depth hangs on it |
| R3 | **The own transform when the data outgrows the cache:** passes that stay inside the cache, or settings with still fewer threads | T47: 4 lanes on 6 threads beat 4 on 12 by 1.25 times at 50,000 digits and by 3.3 times at 100,448; halving the threads is the only remedy the program has today. Above 100,448 digits nothing is measured | with T44: the trial gets settings of T/3 and T/4 there if they win; cache-sized passes are a larger build, not promised |
| R4 | **Steadier test rate at sizes that outgrow the cache:** find out why the same setting gives different rates from run to run, then pin threads to cores or keep threads off the cores the sieve used | T48: three forced runs of the same hunt at 100,448 digits gave 0.0431, 0.0512 and 0.0553 tests/s, rising in the order they ran; the rule's three runs gave 0.0554, 0.0553, 0.0586. The PC was in light use a couple of times, so part of this is not the program's. The maintenance log explains none of it | open: a short probe first (the same 12 tests five times, with and without pinning), no long run |
| R2 | **The longer table (T44)** | Registered. Only worth its rows together with R1: without it the whole PC collapses at these sizes | after R1 |
| C2 | **The card path in `kt`:** Fermat test with the Gerbicz check on the card, proofs on the processor, a processor path of the same interface | T45: 4.3 and 6.0 times the yardstick at 50,000 and 100,448 digits; go by the rule fixed before the run | design document first, then pre-registered tests. T49 (9 Dec 2026): the card is bound by memory traffic; local-memory transform and three primes at half the length kept (1.5 times T45's squaring speed), cheaper butterflies dropped. T50 (9 Dec 2026): whole checked tests on the card agree with the processor's in every verdict, no failed check; 0.97 (two primes) and 1.18 (three primes) tests/s at 100,448 digits; the path is built on two primes by T50's rule, three primes a later measured addition; T51 (9 Dec 2026): rebuild, carries and fold joined to the neighbouring transform passes, 11 to 15% faster squaring, kept; part 1 of the build done (9 Dec 2026): `kt-gpu` tests a batch on the card with the processor's verdicts; part 2 done (9 Dec 2026): `--device gpu` hunts on the card, same record as the processor; T52 (9 Dec 2026): the card's hunt makes 122.5 / 4.57 / 1.10 tests/s at 9,999 / 50,000 / 100,448 digits, all predictions met, one twin of 9,999 digits found and proved; part 3 (table to 500,000 digits on the card) in work: T53 (9 Dec 2026) chose the settings for lengths 2^16, 2^17 and 2^18 (5.69 / 13.77 / 28.28 microseconds per squaring per number at 200,700 / 388,342 / 500,000 digits, all equal to GMP); T54 (10 Dec 2026): hunts at these sizes make 0.260 / 0.0555 / 0.0212 tests/s, no failed check, PFGW agrees on six candidates; card hunts no longer need the processor's vector chain; save in the middle of a batch and `auto` as the default still to do |
| C3 | **Lengths of 3·2^k on the card** | T46: at 240,561 bits the square needs 22,920 words and the power of two is 32,768; 30% of the length is unused | with C2 |
| C4 | **A weighted transform in whole numbers for K·2^m ∓ 1** (no zero half) | T46: the second form wins by 2.7 times fewer words, at the same cost per word. Whether primes exist that allow the weights for our form has not been looked at | reading first; not promised **9 Dec 2026:** it exists for every K over the squared fields of 2^31 − 1 and 2^61 − 1 (every K is an N-th power there, since p + 1 is a power of two; `prior_work.md`, card arithmetic); modulo ordinary primes only one K in N has the root. By a count of multiplications it about equals three primes at half the length (T49's variant B) for 40-bit K and wins for small K. B is tried first because it is the smaller build |
| C5 | **Never let the card idle inside a test** | T45's follow-up: after any pause the card needs about a quarter of a second to come back to speed | a rule for C2's design |
| M2 | **The second mode's bar:** 3.0 tests/s at n = 13 and 0.94 at n = 14 on this card (ctwin's Cyclo) | T46 | after C2; three primes with a cofactor divisible by 3, the kernels' arithmetic shared |
| P1 | **Single primes K·2^m + 1 and K·2^m − 1** (Proth, Riesel) | each side of a twin is already tested and proved on its own; a single-prime mode drops the demand for both | moved forward on 10 Dec 2026 with the other K·2^m kinds. **The author's requirement (10 Dec 2026): single primes get no upper size limit built in**, so that someone with a powerful system can try for a record; the limits are then memory and time only. That needs: transform lengths beyond 2^18 on the card and the processor (more outer passes), proofs run with the fast checked arithmetic (S8; GMP alone takes too long at millions of digits), and the expected time per find shown before a hunt |
| P2 | **Generalised Fermat numbers b^(2^n) + 1** | the same kind of transform as the second mode (M2), and its +1 member is Φ6 of b^(2^(n−1)), so sieve and arithmetic are shared | later stage, after M2 |
| P3 | **The author's own forms from his earlier programs:** N = 2^(2m) − k·2^m + 1 (a product of two numbers next to 2^m in a quadratic field; a Proth test to base 3 proves it; a weighted transform over a field of P² elements needs no reduction step) and N = \|z^L − i\|² for a Gaussian integer z and L a power of two (factors ≡ 1 mod 4L; a proof with the curve y² = x³ − x; the axis b = 0 gives P2) | proven primes of 30,209 and 60,448 digits exist from those programs; forms no other search program offers. The weighted transform over P² is the same idea as C4 and has run on this card | later stage; read those programs before C4 is tried |
| P4 | **A sieve over the exponent m on the card** (from K fixed to m varying: one doubling and one halving per step) | in the author's earlier programs it sieves to 10^12; here it would serve family hunts and P1 | later stage |
| P5 | **Pairs and groups at other distances** (cousin and sexy primes, triplets, quadruplets, constellations) | only one member has a neighbour that is nearly a power of two, so the others need a general proof (ECPP, practical to some tens of thousands of digits), and each further member multiplies the tests per find by about the digit count | later stage with its own design; probable primes go to an outside proof program |
| P6 | **Mersenne numbers** | one find is expected in thousands of years on one such card, and a large project already covers them | not planned |

- **Why this order.** R1 is small and helps every user, with or without a card, at once (3.4 times at 50,000
  digits). T44 touches the same code and was asked for by the author; it is useless on the whole PC without
  R1. The card path is the large build and gives the largest gain (and reaches record sizes by itself, with
  longer transforms), so its design is written while R1 and T44 are built and tested. The second mode shares
  the card kernels and comes after them.
- **T40's change of default at 20,000 digits** is part of R1 and is not switched on by itself.

### Kinds of prime from the author's research on prime-rich forms (surveyed 10 Dec 2026)

Read from the public repository `prime-rich-polynomials` (tag `full-record-2026-12-03`) and its working
records. Classes: A = every prime provable at about the cost of one test, at any size; B = only a general
proof (practical to a few thousand digits) or probable primes; C = not a large-prime search.

| Row | Form | Class | What it needs | Known proved primes to test against | State (11 Dec 2026) |
|---|---|---|---|---|---|
| G1 | **Spiral with a multiplier:** N = \|c·z^L − i\|², c = 1 + i and its powers; and the mirror target −i | A | the spiral kind's arithmetic and curve proof (y² = x³ − x) unchanged; the sieve loses the factor law for c ≠ 1 | 12,033 and 12,056 digits (c = 1 + i, L = 2048); four of about 12,000 digits for target −i | **built in 0.5.0** as kinds `gmult` (c = (1 + i)^j, 1 ≤ j ≤ 64) and `gspiral-mirror` (target −i, written \|z^L + i\|²), beside `gspiral`; proved by a point of large known order on a curve with complex multiplication (`spiral_cm_proof.md`), processor only, GMP. The certificate uses the order of the point found, not the full group order (the group is not always cyclic) |
| G2 | **Step-changing spiral:** N = \|z(z+1)···(z+m−1) − i\|² | A | general-modulus arithmetic (no special reduction), a sliding-window sieve on primes ≡ 1 (mod 4); the curve's point count is fully factored; real z needs the N − 1 route; no separate checker exists yet | nine, 3,041 to 21,032 digits | **not built (left out for now).** The proof is sound under the same check per candidate, but there is no closed rule for where it fails (a symmetric range of factors gives R = 1), and the candidates need a sieve by the roots of a polynomial of degree h modulo each prime, a separate piece of work (`spiral_cm_proof.md` §5.2) |
| G3 | **Triangular-grid spiral:** Norm(z^L + ω) over the Eisenstein integers, also L = 3·2^k | A in principle | its own carry, sieve and curve; fills sizes between powers of two; only small primes proved so far | 69 to 230 digits | **built in 0.5.0** as kind `espiral` (L = 2^k or 3·2^k), on GMP, so no transform of length 3·2^k was needed |
| G4 | **Other sibling grids:** Norm(z^L + 1) on x² + xy + m·y², m = 2, 3, 5, 11, 17, 41 | A in principle | as G3, lower gain | small only | not built; not taken up |
| G5 | **Space spiral** N = \|z^L − i·w^L\|² and **roof formula** N = 2^b − (n² + n + A) | B | no cheap proof found | 1,958 and 2,004 digits with general proofs | **refused:** neither has a proof at about the cost of a test (for the space spiral no unit makes 1 − u·π a product of small known factors, `spiral_cm_proof.md` §5.2); the program proves every find, and a general proof is practical only to a few thousand digits |
| — | n² + n + A constants, cyclic families, woven polynomials, constellations | C | studies of density at small sizes; after sieving, richness gave no more primes per test | | not a large-prime search |

Order: G1 with the spiral kind; G2 after it (it needs the general-modulus arithmetic); G3 once the transform
for lengths 3·2^k exists; G4 and G5 with the later group that needs general proofs.

### State of the roadmap rows on 11 Dec 2026 (version 0.5.0)

Facts from `CHANGELOG.md`, `README.md` and `spiral_cm_proof.md`; the rows above are left as they were written.

| Row | State |
|---|---|
| P1 | kinds `proth` and `riesel` built in 0.3.0, with the other kinds of K·2^m ± 1 (nine in all) |
| P2 | kind `gfermat` built in 0.4.0, on the processor only: GMP, or the program's own checked test at n = 7 to 16 up to a limit on b set for each n (about 5 million at n = 7 down to about 740,000 at n = 16) |
| M2 | the cyclotomic kinds `cyclo-plus`, `cyclo-minus` and `cyclo` built in 0.4.0, on the processor only (proofs N − 1 by Pocklington and N + 1 by Morrison); the card's part of the row is open |
| P3 | the roof numbers built in 0.4.0 as kind `roof` (Proth's test); the spiral \|z^L − i\|² built in 0.5.0 as kind `gspiral`, proved by an elliptic curve with complex multiplication (`spiral_cm_proof.md`); the weighted transform over P² (with C4) not built |
| G1, G3 | built in 0.5.0 (above) |
| G2 | not built (above) |
| G5 | refused (above), the roof formula included |
| — | **Open:** the Fermat and generalised Fermat divisor check on finds K·2^m + 1 (`new_prime_forms_round2.md` §4, an option, not a kind); the graphics card for the kinds of a base b, the sparse kinds and the spiral kinds (all run on the processor only); the items of `speedup_survey.md`, left for the speed phase |
| — | **Targets for the speed phase**, besides the survey: the cost of the spiral proof, about forty tests of the same size in short trials; not yet measured in a recorded test (`spiral_cm_proof.md` §9); and the limit on b of the base family's own checked test (above, P2) |

### The card's checked Fermat test for `gfermat` and `cyclo-plus` (design, 11 Dec 2026)

**Method.** The residue modulo N = P(b), P(X) = X^D + 1 (`gfermat`, D = 2^n) or Φ(X) = X^D − X^M + 1
(`cyclo-plus`, M = D/2), is kept as D signed digits base b, as in `vsq/base.rs`. One step y ← y²·3^bit:
the card's existing two-prime transform (T50: exact, modulo 2130706433 and 2013265921, zero-padded cyclic
length LEN = 2D, no weighting) gives the acyclic square exactly; a new kernel (`bstep`) rebuilds each
coefficient by Garner, centres it (c > (P−1)/2 → c − P, P = P1·P2), reduces it modulo P(X) with additions
only (`gfermat`: e_j = c_j − c_(j+D); `cyclo-plus`: e_j = c_j − c_(j+D) − c_(j+D+M) for j < M,
e_j = c_j + c_(j+M) for j ≥ M, both read off X^D ≡ X^M − 1 and X^(3M) ≡ −1), multiplies by 3 where the
exponent's bit is 1, and carries in two parallel rounds base b (each e split into K balanced digits, the
digits of each place summed, then one more split; a carry past place D − 1 comes back as −c at 0, and for
`cyclo-plus` also +c at M). Digits enter the transform as residues (a negative digit d as p + d); the only
change to the shared kernels is that read, under a build option, so the K·2^m kernels are unchanged token
for token.

**Bound (a proof, not a measurement).** With every digit |a| ≤ h, every acyclic coefficient has
|c| ≤ D·h², and the reduced, tripled value |3e| ≤ 3·T·h² with T = D (`gfermat`) or 3D/2 (`cyclo-plus`).
The card takes b at level n only where D·h² ≤ (P − 1)/2 (Garner's value is then the coefficient itself)
and 3·T·h² ≤ 2^63 − 1 (the kernel's 64-bit integers do not overflow), with h the digit bound after the
carries: starting from h = ⌈b/2⌉, K = 1 + the number of balanced splits until the quotient is at most ⌈b/2⌉,
the first round's sums at most c·K·⌈b/2⌉ (c = 1, or 2 for `cyclo-plus`, whose place M also takes the
wrapped carries), H = ⌊(c·K·⌈b/2⌉ + ⌈b/2⌉)/b⌋, h = ⌈b/2⌉ + c·H, repeated until h no longer grows; and
K ≤ 16. Every step is integer arithmetic, so a b inside the bound gives the exact residue; nothing is
measured. The kernel still checks that each split's last quotient and each output digit keep these bounds,
and flags the number if not (a fault, never seen with a sound card). Result: b up to 64.7 million at n = 11
down to 4.05 million at n = 19 (`gfermat`; `cyclo-plus` about 2% lower), about 15 times the processor
chain's measured limit at n = 16. Levels n = 11 to 19 (LEN 2^12 to 2^20, the two-prime lengths built); every
other n, every b outside the bound (b = 2 always; b = 3 at n ≥ 16 for `gfermat` and n ≥ 12 for `cyclo-plus`,
and b = 4 at n = 19 for `cyclo-plus`, where the balanced digits of b = 2 cannot hold N − 1 or the carry bound
fails), and `cyclo-minus` go to the processor, never to the card. (Levels and limits here are superseded by the three-prime section below.)

**Check and verdicts.** The processor's Gerbicz–Li check of `vsq/base.rs` unchanged (blocks, products with
GMP on the processor, the check's L steps on the card), written once for both devices; a failed check or a
flagged number is tested again on the processor with GMP. Proofs and certificates as before.

**Reused / new.** Reused: the transform kernels (`fwd0`, `fwd`, `lsq`, `inv`), twiddles, Garner, the
card's table of passes per length, the Gerbicz chain's logic. New: `bstep`, the signed digit read, the card
chain and device (`kt-gpu/src/base.rs`), the bound, a short trial for the batch, the hunt's routing.
Correctness first: products and conversions run on the processor between blocks; no speed work.

### The card's test for `gfermat` and `cyclo-plus` at record sizes: three primes (design, 11 Dec 2026)

**Aim.** Let the card take the sizes of the largest known primes of these forms, so that a stronger system can
hunt there on the card. The largest known on the Prime Pages' list of the largest known primes (t5k.org, read
11 Dec 2026): the generalised Fermat prime 2524190^2097152 + 1 (13,426,224 digits, 2025), that is
b^(2^n) + 1 with n = 21, b = 2,524,190; and 516693^2097152 − 516693^1048576 + 1 (11,981,518 digits, 2023), the
value Φ_(3·2^21)(516,693), that is `cyclo-plus` with n = 21, b = 516,693. The two-prime chain stopped at n = 19
and at b = 4.05 million (n = 19); both records lie outside it (n = 21).

**Method.** The same step as the two-prime design above, on the card's existing three-prime transform (P3 =
1711276033, the arithmetic of T49's variant B and T55's rows, which already has lengths up to 2^24). The kernel
`bstep` under BASE with P3: Garner's third step as the K·2^m rebuild makes it, but kept whole as a 128-bit
integer c in [0, P1·P2·P3) (about 2^92.6) and centred (c − P1·P2·P3 where c > (P1·P2·P3 − 1)/2); the reduction
modulo X^D + 1 or Φ(X) and the factor 3 in 128-bit additions; the first balanced split of each value by long
division of its magnitude in 32-bit pieces (b < 2^31), after which the quotient and every later split, sum and
carry are the two-prime code in 64 bits unchanged. The digits, their read into the transform, the transform
kernels and the check are those of the two-prime path; the host builds the kernels with the third prime's
constants. A batch runs on three primes when one of its b needs them.

**Bound (a proof, not a measurement).** The carry's numbers K, ⌈b/2⌉ and h come from the same fixed point as on
two primes (they do not depend on the primes). Three primes need: D·h² ≤ (P1·P2·P3 − 1)/2 (Garner's value is
the coefficient itself); the first quotient of each split ⌊(3·T·h² + ⌈b/2⌉)/b⌋ < 2^62 (T = D or 3D/2 as before;
the rest then fits 64 bits); h < P3 (a negative digit d is read as p + d for each prime, the smallest being P3,
and the digit word is 32 bits); K ≤ 16; and b below the kinds' `B_LIMIT` = 2^31. At b = 2^31 − 1 and n = 23,
h = 2^30 + 2 (`gfermat`) or 2^30 + 6 (`cyclo-plus`), K = 3, D·h² is below a sixteenth of (P1·P2·P3 − 1)/2 and
the first quotient below 2^57 (test `three_prime_bound_margins`). So the three-prime bound holds for every b of
the kinds at every n from 11 to 23; only the smallest b fail it, for K > 16 as on two primes: b = 3 from n = 16
and b = 4 at n = 23 (`gfermat`), b = 3 from n = 12 and b = 4 from n = 19 (`cyclo-plus`); they go to the
processor. The rule is pure integer arithmetic in `kt-gpu/src/base.rs` (`bound3`) and recomputable from this
paragraph.

**Choice of path.** Two primes where n ≤ 19 and the two-prime bound holds (the same length, two transforms in
place of three, and no 128-bit work; a short trial at n = 16 and 19 on either side of the two-prime limit
found the two-prime step clearly the faster (unregistered; no test in TESTS.md)), else three. Levels: n from 11 to 23 (lengths 2^12 to 2^24; 2^24 is the
longest the card's table builds).

| n | b, two primes (`gfermat` / `cyclo-plus`) | b, three primes | largest number taken (digits) |
|---|---|---|---|
| 11 to 19 | up to the two-prime limits above (64.7 million to 4.05 million) | above them, up to 2,147,483,647 | — |
| 20 | — | up to 2,147,483,647 | 9,785,238 |
| 21 | — | up to 2,147,483,647 | 19,570,476 |
| 22 | — | up to 2,147,483,647 | 39,140,951 |
| 23 | — | up to 2,147,483,647 | 78,281,902 |

Both record forms above (n = 21) fall inside the three-prime path. The size not reached: b ≥ 2^31 (asked for,
up to 2^32 and beyond). Two things stop it: the kinds' `B_LIMIT` = 2^31 (in `kind/base.rs`, outside this
work), and the 32-bit digit word with |d| < P3, which allows b up to about 3.4·10^9 at most; b of 2^32 and more
would need digits read into the transform from a wider word (each prime reducing the digit itself) or each
base-b digit cut into two pieces. Neither is built.

**Tests.** The chain against GMP after every step at the top of each path at every n (two-prime limit, and
2^31 − 2 on three primes), both members, from the worst-case digit starts (every digit b/2, +h, −h,
alternating; n = 21 to 23 in a test run by hand, run once at this design: equal at every n); random residues
at every n with batches on two primes and mixed batches on three; faults on three
primes (n = 11 in a batch forced onto three primes, the check catches every whole-number fault and the number
is tested again with GMP; n = 20, a digit of 2^30 stays exact, unflagged, and off the right value, so only the
check catches it); whole checked tests on three primes (forced, though two would do) at n = 13 to 16, both
members, residue and verdict equal to GMP's; and the first 2,000 steps of real tests at n = 20 and 21 equal to
GMP's value. A whole checked test at n = 20 (b = 38 and 58, whose b^(2^20) + 1 share the factor q = 11·2^21 + 1,
so that the final residue can be checked modulo q) is written but takes about 6.2 million steps; it was stopped
unfinished and is left for an overnight run. Above n = 16 the arithmetic is therefore checked in short pieces,
not by a whole test.

**The card's rate falling as the batch grows (n ≥ 14).** Earlier batch trials (short timed parts, with another
program loading the processor) found the best batch at 32 for n = 14 and 8 for n = 16, the rate per number
falling for larger batches. A probe that times the transform kernels alone, the carry kernel (`bstep`) alone and
the whole steps with the flag read, per number per step, for batches 8 to 128 at n = 14 and 16, three times in
alternating order and with timed parts of tens of thousands of steps, did not find that fall (unregistered; no test in TESTS.md): the time per number
per step is nearly flat from batch 8 to 128 (at n = 14 batch 16 is a little the best; at n = 16 the batches lie
within about a tenth of each other), and the readback is a small share of a block. The same probe with short timed
parts (a few hundred steps after a short warm-up) gave times several times higher and erratic from one batch to
the next, larger batches included. So the fall seen before is most likely a measuring effect, not a cost of the
batch: short timed parts while the card's clocks come up from idle, and processor load from other work slowing the
host's kernel launches. The cache explanation considered first is not supported (the flat times run from a few MB
to several hundred MB of buffers). Not changed: the trial's warm-up and timed part (a longer warm-up should make
its batch choice steadier; not measured to a gain yet). What the probe does show: the carry kernel costs about as
much as the transform at n = 16 and more at n = 14, because each place recomputes the K digits of every value that
reaches it (Garner and the splits again for each place); computing each value's digits once per work item is the
clear next speed-up of this path, and matters most for small b (large K) and for three primes.

### The card's test of the −1 cyclotomic member (design and proof, 11 Dec 2026)

**Aim.** Let the card take N₋ = b^(2^n) − b^(2^(n−1)) − 1, the number of `cyclo-minus` and the second member of
`cyclo`, which ran on the processor with GMP only (the processor's chain needs a wrap X^k ± 1 that P(X) divides,
and X^D − X^M − 1 divides none). The card's step does not need one: its transform gives the whole acyclic square,
so any P(X) whose reduction is a few additions will do.

**Method.** A third member code of `bstep` (BASE 3), P(X) = X^D − X^M − 1, M = D/2, P(b) = N₋. With Y = X^M:
Y² ≡ Y + 1 and Y³ = Y·Y² ≡ Y² + Y ≡ 2Y + 1. Cut the acyclic square (degree at most 2D − 2) into four blocks of M
coefficients, C = C0 + Y·C1 + Y²·C2 + Y³·C3; then C ≡ (C0 + C2 + C3) + Y·(C1 + C2 + 2·C3), that is
e_j = c_j + c_(j+D) + c_(j+D+M) for j < M and e_j = c_j + c_(j+M) + 2·c_(j+D) for j ≥ M. A digit carried past
place D − 1 is a multiple of X^D ≡ X^M + 1: it comes back as +digit at place 0 and +digit at place M (in both
carry rounds). The processor's conversion of a residue into digits (`residue_digits`) uses the same rule; it ends
because D balanced digits hold b^D consecutive values, a whole set of residues modulo N₋ < b^D, so one turn takes a
value above that range to x − N₋ inside it. The Gerbicz–Li check, the blocks, the products and the fallbacks to
GMP are the shared code, unchanged (3 is prime to N₋: N₋ ≡ 2 mod 3 for every b).

**Bound (a proof, not a measurement).** The same rule as for Φ with one number changed. Every digit |a| ≤ h gives
|c_k| ≤ (number of products in c_k)·h² ≤ D·h². For j = M + u (0 ≤ u < M) the value
e_j = c_(M+u) + c_(D+u) + 2·c_(D+M+u) has at most (M + u + 1) + (D − 1 − u) + 2·(M − 1 − u) = 5D/2 − 2 − 2u
products, at most 5D/2 − 2; for j = u < M at most (u + 1) + (D − 1 − u) + (M − 1 − u) ≤ D + M − 1. So
|3e| ≤ 3·T·h² with T = 5D/2 (Φ: 3D/2). The carry: a place takes at most 2K digits in the first round (its own K,
and for places M to M + K − 2 also the digits wrapped from the top, with sign + where Φ has −, which does not
change their size), and in the second round its own remainder and at most two quotients (place M: from M − 1 and
from D − 1; place 0: one), so c = 2 and h = ⌈b/2⌉ + 2·H exactly as for Φ. Conditions: two primes, D·h² ≤
(P1·P2 − 1)/2 and 3·T·h² ≤ 2^63 − 1; three primes, D·h² ≤ (P1·P2·P3 − 1)/2, ⌊(3·T·h² + ⌈b/2⌉)/b⌋ < 2^62 and
h < P3; K ≤ 16 on both. The kernel's 64-bit sum e is bounded by the sum of the sizes of its terms, ≤ T·h², so no
partial sum overflows. In code: `bound` and `bound3` of `kt-gpu/src/base.rs` with T = 5D/2 for code 3.

Limits, exact integers (test `bound_and_limits`; they agree with a separate Python recomputation): the
two-prime limit on b is 49,009,372 (n = 11), 34,654,856, 24,504,680, 17,327,422, 12,252,334, 8,663,704,
6,126,160, 4,331,846 and 3,063,074 (n = 19), each log2(5/3)/2 ≈ 0.368 bit below Φ's (the 64-bit condition
binds: h grows as b, so b scales as T^(−1/2)). On three primes every b below 2^31 is taken at every n from 11 to
23, as for the other members, except the smallest b whose carries need more than 16 digits: b = 3 at every n,
b = 4 from n = 19, b = 5 at n = 23 (those go to the processor).

| n | b, two primes (N₋) | b, three primes | largest N₋ taken (digits) |
|---|---|---|---|
| 11 to 19 | 4 (5 at n = 19) up to 49.0 million (n = 11) … 3.06 million (n = 19) | above, up to 2,147,483,647 | — |
| 20 to 23 | — | 5 (6 at n = 23) up to 2,147,483,647 | as for Φ, 9.8 to 78.3 million |

**Routing.** `--device gpu` now takes `cyclo-minus` (its only member on the card) and, for `cyclo`, the −1
member as well: after a +1 member is proved, its −1 member's Fermat test goes to the card where the card takes
that b and n (one number per call, as these tests are rare: one per prime +1 member), else to GMP. The session's
`card_tests` and `card_to_processor` count every member's tests.

**Tests.** A plain model of the step (written apart from the kernel, the fold by blocks, the carries in scatter
form) equals GMP for all three members at n = 5 to 10 from the bound's worst-case digits and random digits, each
claim of the bound checked on the way (`fold_model_matches_gmp`, no card). On the card: the chain after every step
for n = 11 to 20 with batches on two and on three primes; the worst-case starts (every digit b/2, +h, −h,
alternating) at the top of both paths for n = 11 to 20; whole checked tests at n = 11 to 13 including the limits;
faults caught by the check on two and three primes and the number tested again with GMP; hunts of `cyclo-minus`
and `cyclo` on the card equal to the processor's.

**Mutations.** Dropping the factor 2 on c(j+D) in the fold of the high half (two-prime path), or the doubling of the
same coefficient in the three-prime path, makes `minus_steps_match_gmp_quick` fail in seconds; both were put back.

**Finds.** A hunt of `cyclo-minus` at n = 11 on the card (b from 3 to 76,000, sieved to 100,294,616; 1,997 tests,
none sent to the processor, no failed check) found and proved three primes, 20165^2048 − 20165^1024 − 1 (8,816
digits), 57524^2048 − 57524^1024 − 1 (9,749 digits) and 61932^2048 − 61932^1024 − 1 (9,814 digits), in 19.5
minutes; their certificates pass the separate re-check. No b below 700 at n = 11, nor below 400 at n = 12, gives a
base-3 probable prime of the form (a GMP scan).

**Timing (unregistered, one run on one machine).** `minus_timing`: b from 100,000, one batch of 64 whole checked
tests on the card against GMP's Fermat tests of 12 b at once on 12 threads (GMP is the processor's only test of
N₋). n = 12 (20,480 digits): card 6.50 tests/s, processor 0.21 (ratio 30.7). n = 14 (81,920 digits): card 0.33,
processor 0.0084 (ratio 39.1). Not pre-registered and not repeated; a guide only.

### From the novelty check of 12 Dec 2026 (`prior_work.md`, last section)

- **Both Gaussian-Mersenne norms of a p from one chain.** LLR tests modulo 2^(2p) + 1 =
  (2^p + 2^((p+1)/2) + 1)(2^p − 2^((p+1)/2) + 1) and reads both norms' tests from the one residue. `gm-norm`'s
  three-term path tests each sign by itself. On the card, with exact transforms and zero padding, a chain modulo
  2^(2p) + 1 is twice as long and serves two numbers, so the transform work per number is about the same; the gain
  would be one fold and carry of a binomial (cheaper than the trinomial's), one base, one check, and no shape
  limit. It would pay more with a negacyclic weighted transform of 2p bits without padding, which needs roots of 2
  in the three primes for a prime number of bits per digit: to be checked. The same holds for `em-norm` with
  3^(3p) + 1. Not built; not measured. Status: an idea for the card tuning of 0.9.
- **Right-angle convolution (Crandall and Fagin, 1994)** may be the closest known tool to the base-z path of the
  spiral kinds; the paper could not be read in the check. Read it before the paper's rewrite.

### Card memory at record sizes (from a question of the author, 12 Dec 2026)

From the memory formulas in the code (`sparse_memory`, `general_memory`; not measured): a number takes about
22 bytes per transform place on the three-term path and 44 to 58 on the general engine, so about 6 MB and 12 to
15 MB at a million digits, and about 370 MB and 740 to 970 MB at the largest accepted size (about 76 million
digits). Most of it is the transform workspace (three primes at twice the length), not the number. Nothing
accumulates: a batch's memory is reused by the next. **Idea:** let the numbers of a batch share one transform
workspace and keep only their digits on the card between steps (about a sixth of the memory), at some cost in
speed, for record sizes and small cards. Not built; belongs with the larger-sizes work after 0.9.

### Expected gains of the card tuning planned for 0.9 (estimates of 12 Dec 2026, none measured)

Asked by the author. Every figure here is an estimate from the structure of the code or from an unregistered
probe; none is a result, and each needs a registered test before it is claimed.

- **Carry of the base path computed once per value.** The probe above found the carry kernel costing about as
  much as the transform at n = 16 and more at n = 14, because each place recomputes the digits of every value
  that reaches it. With the digits made once, the carry should fall to a small share of a step. Upper limit if the
  carry cost nothing: about 2 times at those n. Estimate: 1.3 to 1.6 times for the kinds of a base b on the card,
  most for small b and for three primes.
- **Two primes in place of three where the bound allows** (general engine, three-term and base-z paths at small
  sizes). Two transforms in place of three is at most 1.5 times on the transform's share; smaller digits can cost a
  longer transform, which would take the gain away at some sizes. Estimate: 1.2 to 1.4 times where it applies, to
  be found per size; needs its bound proved first.
- **Both Gaussian-Mersenne norms of a p from one chain modulo 2^(2p) + 1.** With zero padding the transform work
  per number is about the same, so the gain is the cheaper fold and carry, one base and one check: estimate 1.1 to
  1.2 times. With a weighted transform and no padding it could approach 2 times, but that needs roots of 2 in the
  three primes and is not checked. The same for `em-norm` with 3^(3p) + 1.
- **A longer warm-up in the card's trial.** No speed-up of a test; a steadier choice of batch.
- **Dropped from the plan: removing algebraic factors for the K·2^m pair and triple kinds.** `new_math_ideas.md`
  (row 8) already found the share of such K to be about 10^(−6) of a random range: no gain.
- **For scale, seen today (unregistered):** the trial on the hunt's own path gave `roof` 14.1 tests a second on the
  three-term path against 8.2 on the general engine at 10,000 digits, and `gspiral` 19.7 on the base-z path
  against 8.4. T59 measures those two kinds against the processor.
