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
