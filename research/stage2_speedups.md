# Stage 2: speed-ups for the Proth / LLR inner loop (N = K·2^m ± 1)

Written 6 Dec 2026. Scope: K of about 30 to 64 bits, N from 1,000 to 75,000 decimal digits
(m from about 3,300 to 250,000 bits), on an i5-11400F (6 cores, AVX-512) and an RTX 4070.
Our starting point: GMP (rug) squaring plus a linear special-form reduction costs 7.3 µs at
3,000 digits and 34.5 µs at 10,000 digits on one core, of which the squaring is 32 µs.

How to read this file:
- Every fact has a URL. **[opened]** means I fetched the page and read it. **[search]** means I only
  saw the text in a search-result snippet (mersenneforum.org refuses automated fetches, so its
  posts are all [search]).
- Lines marked **(our estimate)** are my own arithmetic from the cited numbers, not published results.
- "Not found" means I looked and found nothing. I did not guess to fill those gaps.

Size conversions used below: 10,000 digits = 33,219 bits; 30,000 digits = 99,658 bits;
70,000 digits = 232,535 bits; 75,000 digits = 249,145 bits.

---

## 1. Weighted transforms for K·2^m ± 1 with K > 1

### Percival (Math. Comp. 72 (2003) 387–395)
Source: the paper's PDF, http://www.daemonology.net/papers/fft.pdf [opened, text extracted]; abstract page
https://www.ams.org/mcom/2003-72-241/S0025-5718-02-01419-9/ [search; the page returned 403].

- **The method.** He extends Crandall–Fagin's irrational-base DWT (IBDWT) to any modulus a ± b. The FFT's
  implied reduction mod x^N − 1 is turned into reduction mod a ± b. For a − b this uses mixed-radix weights
  built from the prime factors of a and b. For a + b he adds a negacyclic weighting.
- **Fit to K·2^m ± 1.** When b = 1 and a = K·2^m with **small K**, converting in and out of the mixed-radix form
  "is a matter of splitting the base 2 representation of the input into variable-sized pieces", just as for
  Mersenne numbers. So yes: IBDWT works directly for c = ±1, with K built into the weights.
- **The catch is precision.** The product of the primes dividing ab (which includes K's primes) "must be quite small".
  His worst-case bound for K·2^m ± 1 is |ax| < (K·2^m)^(1/N) · 3(K² − 1)/(2 log K² log 4).
  - Worked examples in the paper: an FFT of 2^18 complex values is provably safe for m up to 6 million when K = 3,
    but only up to 3 million when K = 557. For comparison, a Mersenne number (K = 1) is safe to 7 million.
  - That is about 11.4 proven bits per real word for K = 3 and 5.7 for K = 557 **(our estimate)**. So a
    9-bit K already costs half the word size under the proven bound. A 30–64-bit K leaves nothing for a
    direct IBDWT.
- **Proven bound against practice.** For Mersenne numbers GIMPS used about 10M at 2^18 and 40M at 2^20, against
  proven limits of 7M and 26M. Running entirely "safe" multiplications would cost "about 50%" more run time.
- **Recommendation for probable-prime tests.** The paper says "unsafe" (heuristic) sizes are fine for a
  probabilistic test, or when results are checked independently.

### gwnum (George Woltman), as used by LLR, LLR2, PRST and PFGW
I found no gwnum documentation online that states the rule. What follows is pieced together from secondary sources:

- **The k limit in gwnum.** GMP-ECM's INSTALL-gwnum file says gwnum needs 1 ≤ k < 2^53 and |c| < 2^23. It quotes the
  check in `gwnum/gwnum.c` against 9007199254740991.0 = 2^53 − 1. Source:
  https://rust-digger.code-maven.com/src/gmp-ecm-sys-0.1.0/ecm-7.0.6-c/INSTALL-gwnum [search; the page 404'd when fetched] and the GMP-ECM commit
  https://gitlab.inria.fr/zimmerma/ecm/-/commit/44435e1e8f8d9ea778b98271f67c804fe87e4507.diff [search], which raises
  the assert from 2^49 to 2^53.
  **For us:** a K of 54–64 bits is outside gwnum's k·b^n+c path. A gwnum program would have to use its generic
  modular reduction (PRST has a `-fft generic` switch: https://github.com/patnashev/prst [opened]).
- **Three regimes by size of k** (llrCUDA author, mersenneforum): "zero-padded FFT for k's from 22 to 45 bits
  large, and generic modular reduction for larger k's".
  https://www.mersenneforum.org/showthread.php?t=14608 [search].
- **Observed FFT choices** (LLR output lines on PrimeGrid, [opened]). "bits/word" = m ÷ FFT length, **our arithmetic**:

| Number | k bits | FFT type, length | bits per FFT word |
|---|---|---|---|
| 387·2^3322763+1 | 9 | all-complex AVX-512 240K | 13.5 |
| 21181·2^1576364+1 | 15 | all-complex AVX-512 128K | 12.0 |
| 1281979·2^881354+1 | 21 | zero-padded 96K | 9.0 |
| 3752948·2^3752948−1 | 22 | zero-padded AVX-512 384K | 9.5 |
| 1300274732577·2^1290000−1 | 41 | zero-padded AVX-512 128K | 9.8 |
| 4344392810277·2^1290000−1 | 42 | zero-padded AVX-512 128K | 9.8 |

  Sources: https://www.primegrid.com/forum_thread.php?id=8547 (rows 1, 2, 4, 5, 6),
  https://www.primegrid.com/forum_thread.php?id=9524 (row 3), and http://www.primegrid.com/forum_thread.php?id=6191&nowrap=true
  (row 4 again, 384K zero-padded on an i7-4500U).

  - In practice gwnum switches from the direct weighted ("all-complex") transform to a zero-padded one
    at about **k ≈ 20 bits**. That fits the "22 to 45 bits" quote.
  - In the zero-padded regime the FFT length per bit of N barely changes from 21 to 42 bits of k
    (9.0–9.8 bits per word). **So K's size costs almost nothing until the 2^53 limit.**
  - gwnum also offers non-power-of-two lengths (72K, 80K, 84K, 96K, 120K, 128K …). A user saw one
    k·2^666666−1 run on 72K, 80K, 84K or 96K zero-padded, depending on build and CPU
    (https://www.primegrid.com/forum_thread.php?id=9524 search result; the 72K/80K lines are [search]).
- **Typical bits per word in a double-precision FFT:**
  - About 18–20 bits per word for K = 1 (GIMPS: 10M bits at 2^18 complex = 2^19 real words, i.e. about 19;
    Percival's paper [opened]).
  - About 12–13.5 for small k (table above).
  - About 9–10 bits per *total* FFT word for zero-padded, which means about 18–20 bits in the occupied half.
- **FFT lengths at our sizes (our estimate, by scaling the zero-padded ~10 bits/word above;
  shorter FFTs tolerate slightly more bits per word):**
  - 10,000 digits (33.2k bits) → about **3K–4K** zero-padded doubles.
  - 70,000 digits (232.5k bits) → about **22K–24K** zero-padded doubles.
  - For comparison, a direct IBDWT with small K would need about half these lengths.
  - I found no published gwnum FFT length for exactly these sizes. One LLR 4.0.5 log line shows "all-complex AVX-512 FFT
    length 7K … Time per bit: 0.010 ms" (https://www.mersenneforum.org/node/22112#post868269, [search]; the number
    tested is not visible in the snippet).

### What this means for our own code
- With K of 30–64 bits, **zero-padding (a full 2m-bit product, then our linear special-form reduction) is what
  the best programs do as well**. We are not missing a trick here.
- The win does not come from avoiding padding. It comes from doing the padded square with a fast AVX-512
  double FFT at about 18–20 bits per occupied word (balanced digits), instead of GMP's Toom-Cook.
- K's size barely matters, because K adds only 64 bits to the length.

---

## 2. Published timings for gwnum programs

Nothing was published at exactly 10,000, 30,000 or 70,000 digits ("not found"). The nearest data points:

| Source | Number / size | FFT | Threads, CPU | Time per squaring |
|---|---|---|---|---|
| PrimeGrid LLR 3.8.23 test (https://www.primegrid.com/forum_thread.php?id=8547) [opened] | 1300274732577·2^1290000−1, 388,341 digits | zero-padded AVX-512 128K | 6 threads; CPU not named (poster's machine is described elsewhere as 2×16 cores at about 2 GHz) | 145.108 s / 1.29M bits = **112 µs** (our arithmetic) |
| same | 21181·2^1576364+1, about 475k digits | all-complex AVX-512 128K | 6 threads | 179.954 s / 1.576M = **114 µs** |
| RPT, a Rust/C LLR on gwnum 29.8 (https://github.com/dkull/rpt) [opened] | 39547695·2^506636−1, 152,521 digits | not clear ("50KB") | 1 thread: 158 ms per 1000 iterations; 3 threads: 133; 4–8 threads: 152–187; CPU not named | **158 µs** at 1 thread |
| PrimeGrid LLR2 (https://www.primegrid.com/forum_thread.php?id=9524) [opened] | 1281979·2^881354+1, 265k digits | zero-padded 96K | not given | 1.001 ms per bit |
| PrimeGrid (https://www.primegrid.com/forum_thread.php?id=8591 and the posts list https://www.primegrid.com/forum_user_posts.php?userid=21649&menu=top) [opened] | 152267·2^15220227+1, 4.58M digits | all-complex 1440K | i9-7920X, 12 threads | FMA3 0.704 ms, AVX-512 0.548 ms per bit (the AVX-512 run was at a lower clock: 3.0 vs 3.5 GHz) |
| PARI-users post, Feb 2026 (https://pari.math.u-bordeaux.fr/archives/pari-users-2602/msg00031.html) [opened] | *generic* 96,522-digit modulus, full powmod | gwnum generic | 7950X, threads not stated | gw_powm **35.2 s** against GMP mpz_powm **392 s**, so **about 11x** |

**Scaled to our sizes (our estimate).** Per-core gwnum work grows like L·log L. RPT's 158 µs at 152k digits, or about
25 GFLOP/s, scales to:

| Size | gwnum, one core (estimate) | GMP squaring alone |
|---|---|---|
| 10,000 digits | about 8–12 µs | our 32 µs |
| 30,000 digits | about 25–35 µs | not measured; extrapolated (Toom-8.5, exponent about 1.3) to about 130 µs |
| 70,000 digits | about 65–95 µs | not measured; extrapolated to about 400 µs |

So a gwnum-class FFT should be about **3x faster than our GMP squaring at 10k digits and 4–6x at 70k digits** per core.
Measure this before relying on it; the yardstick would be PRST/LLR2 run by the user.

---

## 3. GPU (RTX 4070: weak FP64, strong INT32/FP32)

**Integer NTT versus FP64 FFT.**
- Yves Gallot (genefer author), quoted on the NVIDIA forum: an NTT core operation is about ten INT32 instructions. He
  expects the FFT to be faster if FP64:INT32 ≥ 1:8 and the NTT faster if ≤ 1:16.
  https://forums.developer.nvidia.com/t/integer-ntt-on-rtx-20xx-a100-vs-rtx-30xx-40xx-50xx/350124 [opened]
- The RTX 4070 is 1:64, so **an integer NTT (or FP32-based transform) is the right choice, not FP64.**

**Which primes the real programs use:**
- **PRPLL** (Woltman and Preda; github.com/gwoltman/gpuowl) has these transform types:
  FP64; M31+M61 NTT ("FFT3161", the default for big Mersenne tests); an FP32+M61 hybrid; M61 alone; M31 alone.
  For the RTX 4060 the author says the FP32 FFT beats FP64.
  https://forums.developer.nvidia.com/t/prpll-ntt-now-supports-both-cuda-and-opencl/367918 [opened]
- **genefer** uses three 32-bit primes for n ≤ 2^21 and two for n ≥ 2^22 (same NVIDIA thread [opened]).
- **genefer26 GPU** (https://raw.githubusercontent.com/galloty/genefer26/main/src/transformGPU.h [opened]):
  - Three 31/32-bit primes of the form c·2^k+1, for example 127·2^24+1, 63·2^25+1 and 15·2^27+1.
  - 32-bit Montgomery arithmetic and CRT recombination.
  - Transform lengths 2^15–2^18.
  - **Lanes:** it processes a vector of VSIZE numbers at once (8, 16 or 32 GFNs per run, recommended for
    15 ≤ n ≤ 17: https://github.com/galloty/genefer22 and https://github.com/galloty/genefer26 [opened]).
  - **This is exactly the "many same-size squarings" batching design, at our size range.** The README gives
    no speed-up figure ("not found").
- **proth20** (Gallot, 2020, OpenCL Proth test; https://github.com/galloty/proth20 and
  https://raw.githubusercontent.com/galloty/proth20/master/src/gpmp.h [opened]):
  - Two primes, 2^31−2^24+1 and 2^31−2^27+1.
  - Digit size chosen up to 21 bits so that (size/2)·digit² < P1P2/2.
  - Transform size ≥ 2× the number, i.e. **zero-padded**.
  - Reduction mod k·2^n+1 by a parallel division by k (Takahashi's multiple-precision ÷ single-precision
    method, using the identity X = Y·(k·2^n+1) + R − Y).
  - The exponent part a^k is done first, then n−1 squarings.
  - A Gerbicz check every L = 2^(⌊log2 n⌋/2) steps.
  - **Limit: 3 ≤ k < 10^8 (about 27 bits).** Our 30–64-bit K is out of range, but the same design extends to us
    with a multi-word k.
  - No speed numbers were published ("not found").
- **Goldilocks 2^64−2^32+1:** no Proth/LLR program among those I found uses it. On consumer NVIDIA cards a 64-bit
  multiply is emulated with several 32-bit ones, and Gallot's INT32-count argument favours 31-bit primes. Direct
  benchmark: "not found".
- **llrCUDA** (FP64 cuFFT; zero-padded for 22–45-bit k, generic above): https://www.mersenneforum.org/showthread.php?t=14608
  [search]. FP64-based, so it is a poor fit for a 1:64 card **(our estimate)**. No timings found.
- **mfaktc** is trial factoring for Mersenne numbers (https://github.com/primesearch/mfaktc/wiki [search]). It is not
  relevant to fixed-n K·2^m±1 sieving except as an example of GPU modular arithmetic.

**Known throughput** (all Mersenne-size, far bigger than ours; per iteration):

| GPU / program | Exponent or FFT | µs per iteration | Source |
|---|---|---|---|
| RTX 4070 Super, PRPLL NTT | 140M exponent | 923.2 | NVIDIA thread above [opened] |
| RTX 4060, PRPLL NTT | 140M exponent | 1693.6 | same |
| RTX 4070 Ti Super, PRPLL | 136,279,841 exponent, 3.5M FFT | 325 | PRPLL thread above [opened] |
| RTX 4060, PRPLL M31×M61 | 1M FFT / 4M / 16M | 320.6 / 1693.6 / 7050.7 | NVIDIA thread above [opened] |

- Gallot notes that the 4060 is memory-bandwidth bound once data passes its 24 MB L2. The RTX 4070 has a 36 MB L2
  (not cited; check the spec sheet).

**At our sizes (our estimate):**
- One 70k-digit zero-padded transform is only about 16K–32K words, roughly 0.1–0.4 MB.
  - A single test cannot fill the GPU.
  - Kernel-launch latency would dominate.
  - **Batching hundreds of candidates per kernel is mandatory.**
- Taking the 4070 Ti Super's 136M bits in 325 µs and scaling by core count (5,888 against 8,448 cores), by
  zero-padding (2x) and by log factor:
  - a batched RTX 4070 would do about **one 70k-digit squaring-equivalent every 1–2 µs**;
  - the 6-core CPU with gwnum-class code would do one every 11–16 µs;
  - so the GPU would be about **5–10x the whole CPU**.
- This is unverified; no published small-size batched Proth/LLR throughput was found ("not found").
- Published speed-up from batching: "not found" (genefer26 uses batching but gives no number).

---

## 4. CPU micro-optimisation

**Where GMP sits at these sizes.**
- Generic x86_64 `gmp-mparam.h` has `SQR_TOOM8_THRESHOLD 547` limbs and `SQR_FFT_THRESHOLD 5248` limbs
  (https://third-party-mirror.googlesource.com/gmp/+/refs/heads/master/mpn/x86_64/gmp-mparam.h [search];
  the Skylake file's FFT value was not visible: https://git.stg.centos.org/source-git/gmp/blob/01f6333066aed10458bc33e5a13cf9cfeb792862/f/mpn/x86_64/skylake/gmp-mparam.h [search]).
- Our 33k–250k bits are 520–3,900 limbs, so **GMP squares with Toom-6.5/Toom-8.5 at all our sizes and never reaches
  its FFT**. Its Schönhage–Strassen FFT is in any case integer-based, not a SIMD double FFT.

**Reported gains of a vectorised floating-point/NTT multiply over GMP:**
- FLINT's small-prime FFT (`fft_small`: 50-bit primes, SIMD double FMAs, AVX2/NEON):
  - "quite good even for numbers in the moderate 10,000 – 100,000 digit range";
  - ">3x faster than GMP" on one core for huge operands;
  - 10x on 8 cores around a million digits.
  - https://fredrikj.net/blog/2023/04/flint-furnished-with-faster-fft/ [opened]. The exact per-size figure is only
    in a plot that I could not read ("not found" as a number).
- gwnum against GMP for a generic 96,522-digit modular exponentiation: **about 11x** (table in section 2).
- AVX-512 against FMA3 in gwnum at the same FFT size: 0.548 against 0.704 ms per bit (i9-7920X, 12 threads,
  AVX-512 at a lower clock), so **about 1.3x** (PrimeGrid posts above [opened]).
- **Summary:** a hand-written AVX-512 double FFT should be **about 3x (10k digits) to 5x (70k digits)** faster than
  GMP's squaring per core **(our estimate, consistent with the sources above)**.

**6 against 12 threads, and one test per core.**
- RPT's thread sweep at 152k digits (gwnum): 1 thread 158, 2 → 154, 3 → 133, 4 → 152, 6 → 167, 8 → 187 ms per 1000
  iterations. **Multithreading one small test barely helps and soon hurts.**
  https://github.com/dkull/rpt [opened]
- PRST README: the thread count "should depend on L3 cache size" (https://github.com/patnashev/prst [opened]).
- PrimeGrid users (AnandTech forum): one task per physical core with HT off often wins for small-FFT LLR. HT
  sometimes helps a little on some chips, and per-task cache footprint decides it.
  https://forums.anandtech.com/threads/primegrid-cpu-benchmarks.2496448/post-39064373 [search].
- **At our sizes** (FFT data of 0.03–0.4 MB fits in L2), **6 independent single-threaded tests, one per core**, is
  the expected best. Twelve hyper-threads may add 0–15% **(our estimate)**; measure it.
- The i5-11400F has a single 512-bit FMA unit per core (not cited). Whether it supports AVX-512 IFMA52 (useful for a
  52-bit integer NTT on CPU) was "not found" in a source that names this exact chip. SiSoftware reports IFMA results
  on Rocket Lake in general: https://www.sisoftware.co.uk/2021/04/29/intel-11th-gen-core-rocketlake-avx512-performance-improvement-vs-avx2-fma3/ [search].

---

## 5. Other ways to cut total work per twin search

- **Test one side, then the other only if the first is prime.** For a twin search this skips the second test
  on almost every candidate, which roughly halves the tests **(standard practice; our arithmetic)**.
- **Proth exponent order** (as in proth20 [opened]): compute a^K with a 64-bit exponent first (about 64 squarings
  plus a few multiplies), then m−1 squarings. For LLR, the U0 setup for large k costs something but is not per-iteration
  (mersenneforum post: "For k>1 U0 needs to be calculated, and naive implementations are slow for large k's",
  https://www.mersenneforum.org/showthread.php?p=539068 [search]).
- **Gerbicz check** instead of double-checking (proth20, PRST default Gerbicz/Gerbicz-Li [opened]). The cost is small
  (one extra multiply every L ≈ √m steps), and it makes heuristic, "unsafe" FFT word sizes acceptable,
  as Percival's conclusion also allows. Using larger words this way shortens the FFT.
- **Shared work across different K:** no published Gerbicz-style method that shares the squarings of different
  moduli was found ("not found"). The only known "several at once" gain is hardware utilisation (SIMD/GPU lanes,
  as in genefer26).
- **Choose m (and K size) to sit just under an FFT-length breakpoint.**
  - In the zero-padded regime the length depends on m + log2 K + guard bits, not on K's size
    (table in section 1).
  - Use non-power-of-two lengths (3·2^j, 5·2^j, 7·2^j) as gwnum does. Without them, a number just above a power
    of two costs up to about 2x; with them, the worst step is about 1.33x.
  - A K up to about 45–53 bits is "free" in gwnum terms. In our own code, 64 bits is also free.
- **Fixed-m sieving.** For each sieve prime p, compute r = 2^(−m) mod p once (that is ((p+1)/2)^m, about log2 m
  Montgomery multiplications). Then strike K ≡ −r (for K·2^m+1) and K ≡ +r (for K·2^m−1) mod p from the K bitmap.
  - Cost per prime is O(log m + range/p). No inversions are needed, so "batch inversion" does not apply.
    **(standard method; our description)**
  - Programs: NewPGen (used by Twin Prime Search, https://en.wikipedia.org/wiki/Twin_Prime_Search [search]);
    TPSieve/PPSieve by Ken Brazier, which sieve K×2^n±1 forms and their twins
    (https://rieselprime.de/ziki/Sieving_program [search]; Brazier's page was behind a login);
    mtsieve's twinsieve by Mark Rodenkirch, with OpenCL support in mtsieve (https://sourceforge.net/p/mtsieve [opened]).
  - A CUDA Riesel sieve based on sr2sieve reports 2–3x the speed of srsieve2cl on the same GPU, against
    6,000,000 p/s on one i5-4440 core (https://github.com/rob147147/CUDA-Riesel-Sieve [search]).
  - Speed figures for tpsieve or twinsieve themselves: "not found".
  - Rule of thumb: sieve until the time to remove one candidate equals the time of one test (standard).

---

## What should we build first for the biggest speed-up per effort

Ranked by (expected speed-up) ÷ (effort). Factors are against our current single-core GMP loop.

1. **Run 6 independent candidates, one per physical core (Rust threads, no shared state).**
   - **About 5–6x total throughput**, with 12 threads perhaps 0–15% more.
   - Effort: very low.
   - Evidence: RPT's gwnum thread sweep (one test does not scale past about 3 threads); PRST's "threads by L3"
     note; PrimeGrid one-task-per-core experience. All candidates fit in L2, so cores do not compete for cache.
2. **Twin early exit and a deeper fixed-m sieve.**
   - **About 1.5–2x fewer full tests.**
   - Effort: low.
   - Evidence: standard twin-search practice. Fixed-m sieve cost is O(log m) per prime plus striking;
     NewPGen/TPSieve/twinsieve exist for exactly this.
3. **Own AVX-512 double FFT squaring, zero-padded, balanced 18–20-bit digits, mixed radix (3/5/7·2^j lengths), plus
   our linear K·2^m reduction, plus a Gerbicz check.**
   - **About 3x at 10k digits, rising to 4–6x at 70k digits**, per core.
   - Effort: medium–high.
   - Evidence: gwnum's zero-padded 9–10 bits per total word for 21–42-bit k; GMP stays in Toom-8.5 at these sizes;
     FLINT fft_small >3x over GMP on one core; gwnum about 11x over GMP on a generic 96k-digit powmod;
     RPT/PrimeGrid per-iteration times scaled by L log L.
4. **Pick m (or the digit band) so N sits just under an FFT length.**
   - **About 1.1–1.3x on average.**
   - Effort: low once item 3 exists.
   - Evidence: gwnum's 72K/80K/84K/96K/120K/128K lengths; cost depends on m + log2 K only.
5. **GPU batched integer NTT for many same-size candidates.**
   - Three 31-bit primes plus CRT with 32-bit Montgomery arithmetic (genefer26 GPU style), or M31×M61 (PRPLL style);
     zero-padded; proth20-style reduction by K; hundreds of candidates per launch.
   - **Estimated 5–10x the whole 6-core CPU** at 70k digits; less at 10k digits, where launch overhead and carries
     dominate.
   - Effort: high.
   - Evidence: Gallot's INT32/FP64 rule (1:64 card → NTT); PRPLL NTT timings on RTX 40xx; genefer26 batches 8–32
     numbers for transform lengths 2^15–2^18; proth20 shows a working zero-padded NTT Proth test with a k divider.
     No published small-size batched throughput, so this factor is an extrapolation.
6. **GPU fixed-m twin sieve.**
   - Worth it only after items 1–5. It raises the best sieve depth rather than speeding up the tests.
   - Effort: medium.
   - Evidence: the CUDA Riesel sieve is 2–3x srsieve2cl; no tpsieve/twinsieve figures found.

**Not found:**
- gwnum's own written rule for when it switches from IBDWT to zero-padded to generic (only the k < 2^53 check and the
  llrCUDA quote).
- Published gwnum timings at exactly 10k, 30k or 70k digits.
- Exact FFT lengths gwnum picks at 10k and 70k digits.
- Any program using Goldilocks for Proth/LLR.
- Published batching speed-ups (genefer26 batches but gives no figure).
- tpsieve or twinsieve speeds.
- Whether the i5-11400F has AVX-512 IFMA52.
- The generic-reduction slowdown factor in gwnum.

## Controller notes (6 Dec 2026)
- Checked on this PC with Rust `is_x86_feature_detected!`: avx2, fma, avx512f, avx512dq, avx512vl, **avx512ifma**, avx512vbmi, bmi2 and adx are all present. IFMA (52-bit integer multiply-add) makes an exact integer NTT on the CPU a real option alongside a double-precision FFT.
- Items 1 and 2 of the ranked list are already in `kt hunt`: one candidate per thread through rayon, and the −1 side is tested first (the +1 side only when −1 is prime). The calibration's 6-vs-12-thread measurement settles the hyper-threading question.
- Measured linear special-form reduction (prototype): 3.5× at 10,000 digits. This is Task 5b of plan 2A.
- Spike, 7 Dec 2026 (throwaway, not in the repo). The `rustfft` 6 crate (AVX2/FMA, no AVX-512) was timed on an idle
  machine, one thread, for one forward transform, a pointwise square and one inverse transform of complex f64 data:

  | complex length | µs |
  |---|---|
  | 1,024 | 4.6 |
  | 1,536 | 8.2 |
  | 2,048 | 12.2 |
  | 2,304 | 12.8 |
  | 2,560 | 13.6 |
  | 3,072 | 18.1 |
  | 4,096 | 22.0 |
  | 6,144 | 36.7 |
  | 8,192 | 49.3 |

  - A 10,000-digit number is 33.2k bits. A zero-padded square with 16 to 18-bit balanced digits, packed two real
    values per complex value, needs a complex length of about 2,048 to 2,304.
  - That costs about 12-13 µs plus about 2-3 µs of packing and carries, so about 15 µs per squaring against GMP's
    32 µs: **about 2x from an off-the-shelf FFT**.
  - The research estimate for a gwnum-class AVX-512 transform is 8-12 µs. A hand-written AVX-512 FFT (or an IFMA
    integer NTT) is the larger prize, and rustfft is the fallback and the reference to check against.
- Spike, 7 Dec 2026: FLINT 3.6 (MSYS2 ucrt64 package, `gcc -O2 -march=native`), one thread, one full square of an
  n-limb number. FLINT's result matched GMP's exactly at every size.

  | digits | GMP `mpn_sqr` µs | FLINT `fft_small` (`mpn_mul_default_mpn_ctx`) µs | `flint_mpn_sqr` µs |
  |---|---|---|---|
  | 1,000 | 0.94 | 5.68 | 0.92 |
  | 2,000 | 2.85 | 7.30 | 2.85 |
  | 3,000 | 5.73 | 9.03 | 5.78 |
  | 5,000 | 11.6 | 15.0 | 11.9 |
  | 10,000 | 32.4 | 26.6 | 32.8 |
  | 30,000 | 147 | 78.4 | 79.2 |
  | 70,000 | 467 | 187 | 183 |

  - FLINT's exact small-prime FFT helps only above about 10,000 digits: 1.2x at 10k, 1.9x at 30k and 2.5x at 70k.
  - Below 5,000 digits it is slower than GMP.
  - It is not packaged for MSYS2's mingw64 (only ucrt64 and clang64), so linking it into our build would also cost
    work. **Not worth adopting at our current sizes.** An own double-precision FFT (rustfft spike: about 15 µs at
    10k digits) is the better route.

---

## 8. gwnum's source read for the first time (8 Dec 2026, after T39)

Asked by the author: "Have you looked at their software to see why it's faster?" Until this day only secondary
sources had been read (Section 1 above). A separate reader (an AI model in its own session, reading only,
nothing downloaded or run) went through the public source of gwnum 30.19 on a GitHub mirror of the Prime95
source (`shafferjohn/Prime95`, folder `gwnum/`). I then checked five of its statements against the files
myself (marked ✔). No code was copied; what follows is a description in our own words.

**How far it was read.** `gwnum.h`: the comments in full. `gwnum.c`: the first 200,000 of 553,000 characters
(`gwinfo`, the start of `gwsetup`). `mult.asm`: the AVX-512 table of lengths only, through a summarising tool,
so the list may be incomplete. `zmult.mac`, `zr4dwpn.asm`, `zr4dwpn2.asm`, `zmult3.asm`: summarised once each.
The pass macros themselves: not opened. PRST's README and LLR2's README: in full. One PrimeGrid forum post.

**Licence.** `gwnum/readme.txt`: copyright Mersenne Research, Inc.; redistribution and use in source and
binary form are permitted if the notice, the limitations and the disclaimer are kept; a clause on GIMPS prize
rules if the software finds a Mersenne prime ✔. `gwnum.h` itself says "All rights reserved". PFGW's project
page lists "Public Domain". PRST and LLR2 show no licence file. LLR's licence was not looked up. For this
project: we read for ideas and copy nothing; our code stays our own under GPL-3.

**Which transform for our K.**
- For k of 34 bits or more gwnum never uses the weighted transform without padding: the code skips it
  ("top carry adjust" handles k up to 34 bits) ✔. Our K has 34 to 47 bits, so PFGW runs the **zero-padded**
  transform on all our candidates, as we do in effect.
- The zero-padded path takes k up to 51 bits (`MAX_ZEROPAD_K`) ✔, not 45 as the forum quote in Section 1 said.
  Above that comes the general reduction, which the header calls three times slower ✔.
- In the zero-padded path only four words of the upper half hold data, and the multiplication by k is done on
  the result words with the carries.

**Lengths.** The AVX-512 table has many more lengths than ours: besides 2^j and 3·2^j it has multiples by 5,
7, 9, 15, 21, 25 and 49 (for example 5K, 6K, 7K, 9K, 10K, 12K, 14K, 15K, 18K, 20K, 24K, 25K, 30K, 35K, 36K,
40K, 42K, 48K, 56K, 60K, 72K, 80K, 84K, 96K, 120K, in doubles). The length for a number is the fastest one in
a table of benchmarks (`gwnum.txt`): a length up to 3% larger is taken if it measured faster. Bits per word come
from a formula with a safety margin. Which lengths PFGW took for our six sizes was not found in a source; the
reader's own arithmetic gives about 16K-18K doubles at 50,000 digits, 32K-36K at 100,448, 48K at 144,654, 72K at
200,700 and 128K at 388,342 (the last agrees with PrimeGrid's log lines in Section 1).

**How it walks memory.**
- **Two passes** (`PASS1_SIZE`, `PASS2_SIZE`, and "clm", cache lines grouped in pass 1 ✔). The comments of the
  AVX-512 macros say they target a 1 MB second-level cache. Pass 2 works on blocks with gaps between 4 KB
  pages, against aliasing; there are prefetch macros; large pages are optional.
- **The carries, the weights and the rounding are part of pass 1** ("partial normalization"), not separate
  sweeps. Radix 4, with a radix-8 step where a pass has an odd number of levels.
- One number's doubles fill the vector, eight per 512-bit register (inferred from the code's stepping, not
  stated).

**Many candidates on one PC.** gwnum's defaults assume all cores busy and hyper-threading off. PRST's README:
the number of threads should depend on the third-level cache. PrimeGrid's administrator: keep the data of all
running tasks inside the third-level cache. No timing table by length for a processor like ours was found.

**Our transform against this** (from `vsq/kernel.rs`): weight, forward transform, square, inverse transform,
unweight and round are separate sweeps, and the carry and reduction pass is one more. The transform is
recursive with radix-4 stages; blocks of 16 KB are finished stage by stage, and every stage above that walks its
whole block.

**The arithmetic of the collapse (ours; it agrees with T39 and is not yet a measurement of the cause).**
One group of 8 numbers holds 16 bytes × 8 × length:

| digits | our length | one thread's group | 12 threads | third-level cache | T39: 12 copies over 1 |
|---|---|---|---|---|---|
| 20,000 | 4,096 | 0.52 MB | 6.3 MB | 12 MB | 3.54 |
| 50,000 | 12,288 | 1.6 MB | 19 MB | 12 MB | 0.89 |
| 100,448 | 24,576 | 3.1 MB | 38 MB | 12 MB | 0.61 |

gwnum's one number per thread at 100,448 digits is about 0.26-0.29 MB (the reader's estimate of the length × 8
bytes), under the 512 KB second-level cache of one core, and 12 of them use about 3.5 MB. So the 8 lanes cost
us about eleven times the memory per thread, and the collapse starts exactly where 12 groups stop fitting the
shared cache. T43 tests this directly (fewer copies, 4 lanes, one number per thread).

**What it suggests for kt (judgment, to be measured).**
1. Choose the number of threads and lanes so that the groups fit the third-level cache (a rule of the form
   threads × group size ≤ cache). At 50,000 digits that is about 6 to 7 threads of 8 lanes, or 12 of 4.
   Small to build; T43 measures these very settings.
2. More lengths (5, 7, 9, 15 times a power of two). At 100,448 digits a third of our length is unused.
3. A two-pass transform with the weights, the rounding, the carries and the reduction fused into the passes:
   about four sweeps over memory fewer per squaring, which counts most where the data is out of cache.
4. The length chosen by a short benchmark at the start, with all threads busy, not from a fixed rule.
5. What cannot be copied by a lane design: one number per thread uses an eighth of the memory. For sizes
   where even one group per core does not fit, one number per thread with the vector used inside the number
   (as gwnum does) is the other design, and `kt` would need both.

**Corrections to earlier notes.** Section 1's "zero-padded for k of 22 to 45 bits" should read: weighted up to
k of 34 bits at most (in practice less, see the log lines), zero-padded up to 51 bits. The ideas list's
statement that gwnum does blocked passes and fused carries (A3, A4) is now supported by the source.

---

## 9. Research round of 8 Dec 2026, part 1: the mathematics

Asked for by the author ("research into how we can improve the math, use the gpu and other ways"). Done by a
separate reader (an AI model in its own session, reading only). Marks: [opened] the source was opened,
[search] only a search summary was seen. I have not re-checked these sources myself. **Short result: the
literature holds little that is not already in these notes; no large mathematical gain was found.**

- **Lengths.** Truncated Fourier transforms (van der Hoeven; Harvey's cache-friendly version,
  arXiv:0810.3203) remove the jumps in cost between lengths [search]. Van der Hoeven and Lecerf (2024,
  https://texmacs.org/joris/ntt/ntt.html [opened]) did not implement it and use mixed-radix lengths instead. No
  fast prime-search program was found that uses a truncated transform, Bluestein or Rader at these sizes; they
  use many radix multiples and choose by benchmark (Section 8).
- **Bits per digit.** Brent and Zimmermann (Modern Computer Arithmetic, Theorem 3.3.2 and Table 3.3) give a
  worst-case digit size by length and note that the typical error is smaller and that a small error chance is
  acceptable when results are checked [search; the table could not be read]. Not found: a published way to
  gain bits cheaply with compensated arithmetic; a published trade-off of digit size against the Gerbicz
  check. PRST checks round-off by default only near a change of transform size and relies on the Gerbicz
  check otherwise (its README [opened]).
- **Exact integer transforms on the processor.** Van der Hoeven and Lecerf use a 49-bit prime held in doubles
  with FMA; their "pure SIMD" mode runs many transforms side by side, as our lanes do; 27.6 µs for length
  16,384 on a Xeon W-2140B [opened]. FLINT's fft_small uses primes up to 50 bits in doubles with CRT, more than
  three times GMP on very large operands, no figures at our sizes [opened]. The reader's estimate: one such
  prime carries about 16-17 bits per coefficient at length 32K against our 19-21, so it would not beat our
  transform. No better than §3c said.
- **A test for both sides at once, or an early abort.** None is known as far as the reader could find (Ward's
  and Chaves's criteria characterise twins but are not fast tests [search]).
- **Factoring before the test.** Prime95's `Pfactor` line computes the best bounds for any k·b^n + c
  (rieselprime.de [search]; the method on mersenne.org [opened]). Mersenne factors have a special shape that
  helps P−1; factors of K·2^m − 1 do not, so it is weaker here (the reader's reasoning). No published figures
  for this form.
- **Proofs.** Li and Gallot (arXiv:2209.15623 [opened]) generalise the Gerbicz–Pietrzak proof to any
  exponentiation: the checker does about B squarings instead of the whole chain, and PrimeGrid's throughput
  doubled. Hoffmann, Hubáček, Kamath and Pietrzak (eprint 2023/238 [abstract]) show such proofs do not protect
  against a tester who wants a Proth prime to look composite. For us: re-checking a certificate is under 0.01%
  of a hunt, so a fast proof gains nothing on one PC; it would matter only for results from other machines
  (idea S5).
- **The choice of numbers.** Nothing beyond these notes.

Ideas from it, with the reader's own estimates (none measured):

| idea | gain (estimate) | effort | doubt |
|---|---|---|---|
| Check round-off only near the digit-size limit and let the Gerbicz check cover the rest (as PRST) | 2-5% per squaring | low | our error maximum may already be nearly free inside the rounding pass; an error is then found only per block |
| Digit size per length chosen from error statistics over long runs | 0.5-1 bit, 3-5% | low | published warnings that empirical limits overstate safety; T35 saw 0.106 where 1,000 squarings showed 0.059 |
| A 49-bit-prime exact transform in doubles, lanes kept, as a timed trial only | 0.8-1.0x (a loss is likely) | medium | fewer bits per coefficient |
| Truncated transform for the last pass instead of more radices | up to 1.3x at 100,000 digits, mostly also reachable by more lengths (A1) | high | no prime-search program uses it |
| Prime95's `Pfactor` as an oracle for whether P−1 pays at 100,000-500,000 digits | a decision, not speed | very low | what its model assumes for k > 1 |

Not found: the values of Brent and Zimmermann's table; PrimeGrid P−1 data for this form; a benchmark of
floating-point against integer transforms at these sizes.

---

## 10. Research round of 8 Dec 2026, part 2: how the recent record twins were found, and other ways

By a separate reader (an AI model in its own session, reading only). [opened] / [search] as before. I checked
two of its statements myself (the Prime Pages entry for Cyclo, and genefer22's front page), marked ✔. Not
reachable for the reader: mersenneforum, the mtsieve pages, PrimeGrid's sieve figures.

**The twins of 2024 to 2026 on the Prime Pages' list** (each prime's page and its proof code, t5k.org [opened]):
- 152748736824915·2^480480 ∓ 1 (144,654 digits, Jan 2026; K has 47 bits): code A90, Vink and Brockwell, with
  TwinGen, NewPGen, the Twin Prime Search project and PRST. That project runs a "variable twin search" at
  144,500 to 150,500 digits, so its exponent varies.
- 15898321815·2^333645 ∓ 1 (100,448 digits, Jun 2025): Batalov, NewPGen and OpenPFGW.
- 1867513233·2^266698 ∓ 1 (80,294 digits, May 2025): Tornberg, TwinGen and LLR.
- 9955858992·11^111111 ∓ 1 (115,721 digits, Apr 2025): the form the note of this morning could not read. Base
  11; NewPGen and PRST.
- **The eleven "other" twins are b^16384 − b^8192 ± 1 and b^8192 − b^4096 ± 1** with b of about 30 bits, found
  by five people (codes A5, A7, A13, A18, A22) with **Cyclo** and PRST in 2024. The +1 member is the
  cyclotomic value Φ(3·2^n)(b). Cyclo is Yves Gallot's program for exactly that form, a variant of genefer; its
  Prime Pages entry says the test is fast because it uses a transform built with the roots of the polynomial ✔.
  Its source is in the genefer22 repository. genefer has a processor build and an OpenCL build for graphics
  cards using number-theoretic transforms, for b up to 2·10^9 ✔. **Whether Cyclo itself runs on graphics cards
  is not stated in anything that was read**, and the finders' hardware is not stated.
- Proofs: the −1 member by an N+1 test (N+1 = b^8192·(b^8192 − 1) is about 43% factored), the +1 member by an
  N−1 test. The Prime Pages re-prove every entry themselves with PFGW.
- How the twin condition was sieved over b: not found.

**The 388,342-digit twin (2016)** came from PrimeGrid's Sophie Germain search at the fixed exponent 1,290,000
(sieve TwinGen, tests LLR); PrimeGrid's announcement says one fast core would have needed "hundreds of years"
(primegrid.com/download/twin-1290000.pdf [opened]). Sieve depth, number of tests and total processor time: not
found.

**Is the cyclotomic form a better road? What is known and what is a guess.**
- Known: 11 of the 20 largest known twins, all found within a few months of 2024, have it; the program that
  tests it uses a transform without padding; our form needs padding for K of 34 bits or more (Section 8).
- Our note of 7 Dec 2026 (`stage2_novel_ideas.md` §1b) said "arithmetic: no gain". **That was read from PFGW's
  re-check of such a number (a general transform, 9.7 bits per word), not from the program the finders used.**
  It should be read as "no gain with a general library", and the question is open again.
- The reader's estimate: about 1.5 to 2 times cheaper per twin. My own arithmetic, not from a source: a number
  of this form with n = 14 is 16,384 "digits" in base b of about 29 bits each, so an exact integer transform
  needs 16,384 words where a zero-padded transform for K·2^m ± 1 of the same size needs about twice that, and
  there is no reduction by K. That is about the same factor of two, and it is the kind of arithmetic a
  graphics card of this class does best (Section 3: strong in 32-bit integers). None of this is measured.
- Against it: a new sieve (over b, with roots modulo p), arithmetic in base b, proofs with part-factored N ± 1,
  and it would be a second kind of number beside K·2^m ± 1, not a faster way to do the first.

**Other findings.**
- Sieve programs: TwinGen/TwinGenX (several exponents at once), mtsieve's twinsieve (fixed exponent, variable
  k; the framework has OpenCL, whether twinsieve does was not confirmed) [search]. Their speeds: not found.
  Formats: LLR and PFGW read ABC lines; LLR's readme lists a NewPGen twin type [search]. The exact headers are
  still to be checked when export (E6) is built.
- Processor side: y-cruncher's notes say its floating-point transform is fastest while the data fits the
  cache and then is limited by memory bandwidth, and that its AVX-512 IFMA algorithm was removed in version
  0.8.2 [opened]. FLINT's fft_small: 50-bit primes in doubles, faster than GMP from about 10,000 digits
  [opened]. Nothing new on hyper-threading, pinning or large pages.
- What a finder needs to submit a twin to the Prime Pages [opened: the FAQ and the submission page]: only
  proven primes; a prover account and a proof code that names the programs used; the Prime Pages then prove
  the number again themselves. For kt that means: the exact expressions, and an entry for the program in
  their list so that a code can name it. Our certificates are not required by them.

**Ideas from it** (the reader's estimates; none measured):

| idea | gain (estimate) | effort | doubt |
|---|---|---|---|
| A mode for cyclotomic twins b^(2^n) − b^(2^(n−1)) ± 1: sieve over b, test the Φ side first in a transform without padding, lanes of 8 values of b (or batches on a card) | 1.5-2x per twin | high | precision with 30-bit b; a new sieve; new proofs |
| Import of candidate files from other sieves (ABC, NewPGen) | up to the planned card sieve's 1.24-1.35x without building it | low | whether those sieves do twins on a card |
| Sieving several exponents with a small K (under about 20 bits), which allows a weighted transform without padding | about 1.3x | high | sieve cost over many exponents; lanes with different exponents |
| After each −1 prime, test its Sophie Germain partner K·2^(m+1) − 1 | a second kind of record for few extra tests | low | that number is not sieved, so finds are rare |
| An entry for kt at the Prime Pages, a submission line and the PFGW command to re-prove | usefulness, not speed | low | the author's decision; the editors' rules for new programs were not found |
| A proof file (Gerbicz–Li) instead of a double-check, for results from other machines | 2x for a shared project (genefer's readme) | high | idea S5 |

---

## 11. Research round of 8 Dec 2026, part 3: tests on a graphics card

By a separate reader (an AI model in its own session, reading only; source read as web pages, mostly through a
summarising tool). [opened] / [search] as before. I have not re-checked these sources myself except where
Section 10 says so. Nothing here is measured by us.

**Corrections to Section 3.** PRPLL is not a model for this work: it handles 2^p − 1 only and its smallest
transform has 128K words [opened: its README and `FFTConfig.cpp`]. The models are proth20, genefer26 and
Gallot's newer program annie.

**What the published programs do.**
- **genefer26** (MIT licence; OpenCL) [opened: `transformGPU.h`, `ocl/kernel.cl`]: three primes c·2^k + 1 of 31
  or 32 bits, 32-bit Montgomery arithmetic, the value rebuilt from the three primes inside the carry kernel;
  lengths 2^15 to 2^18; one word per base-b digit of up to 31 bits. **Several numbers per launch, interleaved
  in groups of 8 so that the lanes of one transform index sit side by side.** Nothing moves between card and
  host per squaring. About five kernel launches per squaring (forward, square, backward, two carry kernels).
- **genefer26's published gain from batching** (Gallot, PrimeGrid forum thread 15848, Sep 2026 [opened]), RTX
  4060 at 90 W against genefer22 with one number: 32 numbers of 2^15 words 5.0x, 16 of 2^16 2.9x, 8 of 2^17
  1.5x; for an RTX 4070 he recommends 16 of 2^16 and expects more than 3x.
- **proth20** (MIT; OpenCL) [opened: `gpmp.h`, `reduce.cl`, `poly2int.cl`]: two primes (127·2^24 + 1 and
  15·2^27 + 1), digits of up to 21 bits, zero-padded power-of-two length, k below 2^29 because it divides by k
  with one-word remainders; a Gerbicz check; over ten kernel launches per squaring; it times its candidate
  kernel plans at start-up and keeps the fastest.
- **annie** (Gallot; MIT; OpenCL) [README only]: k·2^n + 1 and general numbers, 2 to 8 primes, a Gerbicz–Li
  check; no timings published.
- **A batched Proth, LLR or Fermat test for k·2^n ± 1 on a card: not found.** PrimeGrid's LLR and PRST
  subprojects are all processor-only; genefer and AP27 have card programs [opened: primegrid.com/apps.php].
  No official reason was found.
- **Carries** are made parallel in two steps everywhere: each thread carries over a few positions inside its
  block, then a fix-up across blocks (genefer's `carry1`/`carry2`; proth20's three `poly2int` kernels).
- **Toolchain:** all of Gallot's programs use OpenCL only, with kernels compiled at run time; genefer26 says
  it runs on AMD and Intel cards too. From Rust: the `opencl3` crate, or CUDA through `cudarc` [search]. wgpu
  has 64-bit integers behind a feature flag but no documented 32×32→64 high multiply [opened: its docs].
- **Faults on cards:** with an exact transform there is no round-off; memory and arithmetic faults from heat or
  overclocking remain, which is what the Gerbicz check is for. How often it fires on cards: not found.

**The reduction by K on a card.** proth20's division does not take our K of 34 to 47 bits. The reader
suggests the Montgomery fold (T = H·2^m + L gives H + K·L): that is the reduction kt already uses on the
processor (T19, paper Section 4.4), with the residue kept multiplied by 2^m and **one** fold per squaring (the
reader wrote two; one is enough). On a card it is one sweep "multiply by a small constant, add, carry" with no
division.

**The reader's estimate of the rate (its arithmetic, from published timings; uncertain by about 2x because
two published figures for the same program disagree).** Cost per transform word and prime on an RTX 4060 from
genefer26's batched runs: 0.26 to 0.29 ns. Scaled to an RTX 4070 and to two primes with the folds added:
0.09 to 0.14 ns per word.

| bits | length, digit size | µs per squaring | tests/s on the card | whole processor today | ratio |
|---|---|---|---|---|---|
| 33,178 | 4,096, 17 bits | 0.36-0.57 | 53-85 | 18.9 (kt) | 2.8-4.5x |
| 166,096 | 16,384, 21 bits | 1.43-2.28 | 2.6-4.2 | 0.818 (PFGW) | 3.2-5.2x |
| 333,645 | 32,768, 21 bits | 2.85-4.55 | 0.66-1.05 | 0.145 (PFGW) | 4.5-7.3x |
| 1,290,000 | 131,072, 20 bits | 11.4-18.2 | 0.043-0.068 | about 0.009 (extrapolated) | about 5-7x |

So the estimate on file ("5 to 10 times at 70,000 digits") becomes about 3 to 7 times, against PFGW's
whole-PC rate and not against kt's. The card draws about 200 W against the processor's 65 W, so per joule
the gain is smaller, and may be none at the low end.

**The cyclotomic form on a card (my arithmetic, joining this with Section 10).** A number of that form of
480,000 bits is 16,384 words of about 29 bits with three primes: 49,152 word-primes. A number K·2^m − 1 of
333,645 bits is 32,768 zero-padded words with two primes: 65,536 word-primes for a number two thirds the
size. Per bit of the number that is about 1.9 times less work for the cyclotomic form, and it needs no fold
by K. genefer26's kernels are for the neighbouring form b^N + 1. Unmeasured; it says that a card program for
that form starts from a better place than one for ours.

## 12. Research round of 8 Dec 2026, part 4: the cyclotomic twin mode (second mode, decided by the author)

Read by a separate reader (Opus, medium effort) on 8 Dec 2026 after the author decided to add a second mode
for twins b^(2^n) − b^(2^(n−1)) ± 1. What the reader opened is named; what it inferred is marked. Five of its
statements were checked afterwards against the sources themselves (the repository's licence and dates, its
file list, the three primes, the lanes with the Gerbicz–Li check, the square roots of the −1 sieve): all five
hold.

**The main finding: the finders' program is public.** `github.com/galloty/ctwin` (Yves Gallot, MIT licence,
November 2023 to May 2024), "Search for twin primes using cyclotomic polynomials". Sections 10 and 11 did not
find it. It holds:

- `cyclo/`: an OpenCL program that tests the **+1 member** of a batch of b values side by side (VSIZE lanes,
  each lane its own b), with the Gerbicz–Li check; n from 8 to 17. It writes the +1 PRPs to a file. It does not
  test the −1 member.
- `sieve/CPU/` and `sieve/GPU/`: sieves for both members.
- `tools/`: a filter with density constants.

**Its arithmetic (opened: `cyclo/src/transform.h`, `ocl/kernel.cl`).** Three primes 4095·2^20 + 1,
507·2^23 + 1 and 4035·2^20 + 1; in each, the cofactor is divisible by 3, so roots of order 3·2^k exist (the
primes of genefer's card program have no factor 3 there, and neither have the two primes of our trial T45).
One 32-bit word per base-b digit; Montgomery products; the value rebuilt by Garner over three primes; carries
by Barrett division by b with a reciprocal per lane; a first carry kernel inside blocks and a second across
blocks; the first transform stage splits Y² − Y + 1 (Y = X^(n/2)) with a root w₁. The batch size is tuned
automatically (8 to 64) and the program prints µs per squaring. Published speeds of the 2024 runs: not found.

**The processor version (opened: genefer22's `cyclo/` Makefiles and `src/`).** It is genefer's processor code
built with two switches; doubles with each base-b digit split as hi + lo·√b so that 30-bit digits fit
(the "IBDT" trick), roots of order 3·2^k, the wrap X^(2^n) = X^(2^(n−1)) − 1. b from 1,024 to 2·10⁹, n from 12
to 23, Gerbicz–Li check and Pietrzak–Li proofs. MIT licence.

**The −1 member.** No published transform built on the roots of x² − x − 1 was found, and how the finders
tested the −1 member is not stated anywhere the reader opened. The Prime Pages' own re-check of one of these
numbers used PFGW's N + 1 test with "generic reduction", 270.7 s for 240,561 bits. PRST parses Phi(3, ±X) and
Phi(6, X) only. Inferred from ctwin's code: the +1 member was tested first on the card, and the few survivors'
−1 members by a general program.

**Sieving (opened: `sieve/CPU/ctsieve.cpp`, `tools/ctools.cpp`).**

- +1 side: primes p = 3·2^n·k + 1; a primitive root gives one root and the others follow by multiplication.
- −1 side: primes p ≡ ±1 mod 10; √5, then r = (1 − √5)/2, then the 2^(n−1)-th roots of r and of 1 − r by
  repeated square roots (Tonelli–Shanks and relatives).
- Default depths about 3·10⁸·2^n (+) and 10¹⁰ (−); the factor files of the tools reach 10¹⁵ (+) and 10¹² (−).
- Sieve speeds: not found.

**Density (the model in ctwin's tools; the numbers after it are the reader's arithmetic, not published).**
Survivors = e^(−2γ)·C₊·C₋·Δb / (ln P₊·ln P₋), with C₊ ≈ 14.66 and C₋ ≈ 4.65 at n = 14. With ln N = 2^n·ln b:
at n = 14 about 6·10⁻¹⁰ twins per b, that is about one twin in all of b up to 2·10⁹; with sieve depths of
10¹⁷ and 10¹⁴ about 1.7% of b survive, so about 2.8·10⁷ tests of the +1 member and about 6·10³ tests of the −1
member per twin. At n = 13 about four times fewer. How many candidates the 2024 finders tested, and on what
hardware: not found.

**Proofs (opened: the Prime Pages' proving pages; the theorem numbers of the 1975 paper were not checked,
its text could not be opened).** N₋ + 1 and N₊ − 1 both equal x·(x − 1) with x = b^(2^(n−1)). With b factored,
x is more than √N for N₋, so the N + 1 test (Morrison) is enough; for N₊, x is a little less than √N, and the
factors of b − 1 and b + 1 close the gap (the reader's reasoning). Each proof is then about one power or
Lucas chain of length log₂ N and one short power per prime of b, and can share its chain with the PRP test.
The Prime Pages re-prove each entry with PFGW (4.6 minutes each) and list these twins in the same Twin list as
K·2^m ± 1; codes A5, A13 and A18 each name one person with Cyclo and PRST.

**What it means for our second mode (the reader's judgment and mine).**

- **Work per test on a card:** N₊ at n = 14 is 16,384 words × 3 primes = 49,152 word-primes for 480,000 bits.
  K·2^m − 1 of that size is 2^16 zero-padded words × 2 primes = 131,072 plus the reduction by K. About 2.5
  times less work for N₊, unmeasured.
- **The −1 member** is tested about once in 5,000 candidates. A zero-padded product of twice the length
  followed by the wrap X^(2^n) → X^(2^(n−1)) + 1 (additions of digits only) costs about twice a +1 test and is
  enough; no special transform is needed for it.
- **On the processor**, 30-bit digits do not fit doubles at length 16,384 without the √b split; an integer
  transform with primes ≡ 1 mod 3·2^k is the other way.
- **Risks:** the −1 sieve; the choice of primes (cofactor divisible by 3: not the primes of T45, so the
  kernels of T45 carry over in structure and not unchanged); a carry constant per lane; and **novelty: ctwin
  already does the +1 test on a card and both sieves, under MIT.** A second mode of ours would add the −1
  test, the proofs with certificates, the checks and the processor path in one program; it would not be the
  first program for the form. A new program also needs its own entry at the Prime Pages (the author's call).
- **A cheaper first step than a build:** run ctwin's Cyclo on this card as a yardstick, as PFGW and PRST are
  used for K·2^m ± 1, before any design work. It tells what a card does for this form today.

**Measured afterwards (T46, 8 Dec 2026; the full record is in TESTS.md).** The yardstick run named in the last
point was made the same evening, with Cyclo built unchanged from ctwin's source (commit 6960510, 3 May 2024).

- **Cyclo on this card (RTX 4070):** n = 13 (240,561 bits): 3.0 tests per second, 1.36 µs per squaring per
  number, about 189 W. n = 14 (481,122 bits): 0.94 tests per second, 2.21 µs, about 190 W. Its batch is fixed
  at 64 numbers (the note above said "tuned automatically (8 to 64)"; what it tunes is its chunk size).
- **Our trial program at the same bits, as K·2^m − 1:** 1.21 tests per second at 240,561 bits and 0.204 at
  481,122 (that length untuned). So the second form's test is 2.5 times as fast at n = 13 and 4.6 times at
  n = 14 (about 3.1 with plain scaling of our tuned length). The estimate above was 2.5; it holds at n = 13.
- **Where the gain comes from:** per word and prime the two programs cost the same (55 ps in Cyclo, 53 ps in
  ours). The second form needs 2.7 times fewer word-primes: no zero half and no unused part of its length.
- **The bar for our second mode on a card:** 3.0 tests per second at n = 13 and 0.94 at n = 14 on this card.
- **Card-days per twin, rough, by ctwin's density model (unchecked):** about 27 at n = 13 (7·10⁶ tests) and
  about 345 at n = 14 (2.8·10⁷ tests). So a twin of this form at n = 13 is within reach of one card in weeks,
  and n = 14 is a matter for many cards or a year.
- **PFGW on one thread:** 18.3 s for one +1 member at n = 13 (the same verdicts as Cyclo on the five numbers
  compared).
