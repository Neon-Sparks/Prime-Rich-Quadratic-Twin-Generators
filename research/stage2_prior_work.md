# Stage 2 prior-work check (raw), 6 Dec 2026

Method: WebSearch and WebFetch. "OPENED" = page fetched; "SEARCH" = seen only in search-result summaries. Fetch results are summaries by a small model, not verbatim. Several rieselprime.de pages returned HTTP 503 (not read). Items not found are marked "not found".

## 4. Record list (OPENED https://t5k.org/top20/page.php?id=1)
Twin list, top 20 (digits, form): 
1. 388,342: 2996863034895*2^1290000 -/+ 1 (L2035, Sep 2016)
2. 200,700: 3756801695685*2^666669 - 1 (Dec 2011)
3. 144,654: 152748736824915*2^480480 - 1 (Jan 2026)
4. 144,605: 66982155216384 - 6698215528192 - 1 (exponents flattened; form is x^16384 - x^8192 - 1 type, Apr 2024)
5. 136,770 (same type, Mar 2024)
6. 115,721: form flattened by the fetch ("9955858992 · 11111111 - 1"), exponent unclear (Apr 2025)
7. 100,448: 15898321815*2^333645 - 1 (Jun 2025)
8. 100,355: 65516468355*2^333333 - 1 (Aug 2009)
9. 80,294: 1867513233*2^266698 - 1 (May 2025)
10. 80,284: 201926367*2^266668 - 1
11. 78,923: 160204065*2^262148 - 1 (Jul 2021)
12-20: all generalized-Fermat-type forms (flattened exponents); rank 20 = 71,298 digits (Jan 2024).
Answer: largest 388,342 digits; 20th largest 71,298 digits. Note page lists only the "-1" half; the twin is the pair. Flattened superscripts in the fetch for ranks 4-6, 12-20 are ambiguous.

## 1. Sieving
- TPS uses NewPGen (sieve) and LLR (test); 2016 record 2996863034895*2^1290000 +/- 1, 388,342 digits, found 14 Sep 2016. OPENED https://en.wikipedia.org/wiki/Twin_Prime_Search . Also SEARCH https://t5k.org/bios/page.php?id=949 (OPENED: says testing via PRPNet, no sieve software named, no depth, no test time; live stats at noprimeleftbehind.net/tps/).
- NewPGen sieves k*b^n+1, k*b^n-1, k*b^n+/-1 (twin), Sophie Germain forms. SEARCH https://t5k.org/programs/NewPGen (fetch 404; seen in search summary).
- tpsieve: PrimeGrid announcement reposted on AnandTech: built on Geoff Reynolds' code for k*2^n+1/-1 sieving; Ken Brazier added simultaneous +1/-1 "dat-less" sieving and GPU ports; PPS sieve release 1 Dec 2010. SEARCH https://forums.anandtech.com/threads/ken_g6-atta-boy.2125077/latest . Not opened.
- mtsieve lists twinsieve (twins); docs http://www.mersenneforum.org/rogue/mtsieve.html (SEARCH only, not opened). Options not found.
- srsieve/sr2sieve: not found (not searched in detail).
- Sieve depth example: TPS n=1,700,000 drive sieved to p = 1903T (1.903e15) for k 700G-24T, 6,273,801 candidates (Oct 2023). SEARCH https://rieselprime.de/ziki/Twin_Prime_Search_1700000 (fetch 503). 
- Depth for the 2016 record (n=1,290,000), for n=666669, 480480: not found.
- Sieve speed figures: not found.
- Stopping rule: SEARCH summary of https://arxiv.org/pdf/2012.03771 (prime-gap paper, PDF unreadable via fetch): stop when tests avoided per second of sieving falls below test rate; optimal limit shrinks with N. Standard rule, but not a twin-specific source; treat as unverified.

## 2. Testing
- PRST (Pavel Atnashev, C++, built on gwnum): Proth for k*2^n+1; Pocklington k*b^n+1; Morrison k*b^n-1; LLR for k*2^n-1 as special case of Morrison. OPENED https://github.com/patnashev/prst . Licence: not stated on the page (not found). Options: -t threads (depends on L3 cache), -cpu includes AVX512F, -check Gerbicz or Gerbicz-Li, -fft can force generic reduction (debug).
- Releases: v11.0 added Gerbicz-Li check in Morrison and LLR tests, strong check default; v10.1 "new algorithm of fast modulo for generic numbers"; latest listed v13.1 on GWNum 30.19b21; no GPU mentioned. OPENED https://github.com/patnashev/prst/releases (summary).
- Gerbicz: proposed Aug 2017 on MersenneForum; LLR and LLR2 use it for Proth and PRP tests; Proth overhead about 0.1% (SEARCH summary https://rieselprime.de/ziki/Gerbicz_error_checking ; fetch 503). Li's modification generalizes to any exponent (SEARCH https://arxiv.org/pdf/2209.15623).
- LLR starting value (OPENED https://en.wikipedia.org/wiki/Lucas%E2%80%93Lehmer%E2%80%93Riesel_test): N = k*2^n-1, k < 2^n odd. If 3 does not divide k: u0 = V_k(4,1) = (2+sqrt3)^k + (2-sqrt3)^k (Riesel), valid when N ≡ 7 mod 24 (cases where 3 | N excluded: k≡1 mod 6 with n even, k≡5 mod 6 with n odd). If 3 | k: harder; Rodseth's method: search P with two Jacobi-symbol conditions, u0 = V_k(P,1) mod N; P in {5,8,9,11} succeeds about 85% (citation-needed on page). k=3: u0 = 5778 if n ≡ 0 or 3 mod 4. Wikipedia page itself marks some claims uncited; check against Riesel 1969 / Rodseth 1994 before coding.
- Speed (time per test at size on CPU): not found.
- gwnum / LLR licences: not found (not opened). Atnashev PRST licence not found.

## 3. Fast arithmetic
- IBDWT (Crandall-Fagin, Math. Comp. 62 (1994) 305-324) avoids zero padding for Mersenne mod; gwnum is used by LLR2 and PRST. OPENED https://en.wikipedia.org/wiki/Irrational_base_discrete_weighted_transform (page covers only 2^p-1). SEARCH https://www.ams.org/mcom/1994-62-205/S0025-5718-1994-1185244-1/ .
- Whether IBDWT applies directly to k*2^n+/-1 with large k, or when gwnum falls back to zero-padded/generic: not found. Percival (Math. Comp., 2002/2003, "Rapid multiplication modulo the sum and difference of highly composite numbers") is the cited source for the generalisation; not opened.
- GPU: llrCUDA described on a PrimeGrid forum as only a little faster than CPU and CPU-hungry (SEARCH https://www.primegrid.com/forum_thread.php?id=5949, weak/informal). GeneferCUDA/GeneferOCL exist for b^2^n+1 (SEARCH https://t5k.org/bios/page.php?id=3193). No GPU Proth/LLR app for PrimeGrid Proth found. proth20, LLR2 GPU: not found. No Genefer speed numbers found.
- NTT vs FP FFT (OPENED https://forums.developer.nvidia.com/t/prpll-ntt-now-supports-both-cuda-and-opencl/367918): PRPLL supports FP64 FFT, FP32 FFT and integer NTT (moduli 2^61-1, 2^31-1, hybrids). On weak-FP64 consumer GPUs NTT much faster than FP64 (M136279841: about 125-156 us/iter NTT vs about 850 us FP64 on RTX PRO 6000); on H100/A100 FP64 or FP64+M31 hybrid wins. Same table: RTX 4070 Ti Super 325 us/iter, RTX 4060 1071 us/iter for M136279841 (transform not stated). RTX 4070 itself: not found. Note these are Mersenne-mod, not k*2^n+/-1.
- Batching many same-size tests on GPU: not found.

## 5. Expected tests per twin after sieve to B
- SEARCH only (https://arxiv.org/pdf/2012.03771, prime-gap paper): expected tests about ln N / (ln P * e^gamma) per hit-candidate pattern via Mertens. Twin-specific: product (1-1/p) ~ e^-gamma / ln B (Mertens third theorem, https://arxiv.org/pdf/1808.00520 SEARCH); twin constant C2 ~ 0.66016, naive sieve overestimates by (2e^-gamma)^2 = 1.12292^2 without correction (SEARCH https://arxiv.org/pdf/2210.15487). Published TPS-specific heuristic: not found.

## What this means for our plan (Claude, 6 Dec 2026)
- **Target confirmed.** The 20th largest known twin has 71,298 digits, which matches the 71,300-digit rung of the ladder
  in design section 6.2. Every large K·2^n ± 1 record uses a K of 9 to 15 digits with n fixed, which is the record-hunt shape.
- **Sieve.** Established searches fix n, sieve both sides together over K, and sieve very deep (one drive went to about
  1.9·10^15). They stop when the sieve removes candidates more slowly than the tests would. Our sieve uses the same
  stopping rule, measured live.
- **Tests.** We test +1 with Proth's theorem (one modular exponentiation with base a, where (a/N) = −1) and −1 with LLR.
  We pick the LLR start value by Rödseth's rule (find P with (P−2 / N) = 1 and (P+2 / N) = −1, then u0 = V_K(P, 1)),
  which works for every K, including 3 | K. Before coding, check it against Rödseth (1994) and Riesel (1969), not only
  Wikipedia. Both tests get a Gerbicz-style error check later, with the own FFT arithmetic.
- **Arithmetic.** On this card, double precision is slow, so the GPU path should use an integer NTT (as PRPLL does) rather
  than an FP64 FFT. The CPU path can use an FP64 weighted FFT with AVX-512. Neither is needed for the first
  calibration: GMP gives the baseline we optimise against.
- **Gaps.** No published per-test times or sieve speeds were found, so all our yardstick numbers will be measured
  on this PC. PRST would be the outside yardstick, and only if the user agrees to download it.
