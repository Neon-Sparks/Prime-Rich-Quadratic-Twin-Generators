# Survey: techniques not yet tried that could make `kt` faster or its proofs cheaper

Written 10 Dec 2026. Reading and web search only; nothing was built or run for it. It starts from what the
project has measured (TESTS.md T39 to T55) and what the ideas ledger already holds
(`stage2_novel_ideas.md`, `stage2_speedups.md`, `prior_work.md`). Ideas that were tried or rejected there are
not proposed again; ideas that are on file but not built are marked "on file" and get a fresh estimate only
where something new bears on them.

Marks: **[opened]** the source was fetched and read; **[search]** only a search summary was seen;
**(estimate)** is arithmetic of this survey, not a published or measured result. Every gain is for `kt` on
this PC (RTX 4070, six-core processor held at 65 W) unless stated.

## Where `kt` stands (from the project's own records)

- The card does the tests: 122.5 / 4.57 / 1.10 tests/s at 9,999 / 50,000 / 100,448 digits (T52), 0.260 /
  0.0555 / 0.0212 at 200,700 / 388,342 / 500,000 (T54). That is about 7 to 19 times the processor's best.
- The card is bound by memory traffic, not arithmetic (T49: loads and stores are 83 to 91% of a pass; cheaper
  butterflies lost 10%). So the useful measure of a card arithmetic is **bits of the number per byte moved**.
- Each squaring makes three trips through card memory at sizes with an outer pass (fold + first forward pass;
  local inner stages + square; last inverse pass + rebuild + carries). Lengths are powers of two only.
- Two primes carry 21-bit digits; three primes carry 30-bit digits, capped by the code (a digit must be below
  the smallest prime; the fold's sums must fit 64 bits), not by the room of the three primes.
- During a card hunt the processor sieves first, then only prepares start values and judges results. It is
  mostly idle while the card tests.
- Proofs (LLR for −1, Proth for +1) run with GMP on the processor. At record sizes this is a day or more
  (T39; idea S8).

## Ranked table

Gain is on finds per hour unless stated. "Effort": small = days, medium = one to two weeks, large = more.

| # | Technique | Expected gain for `kt` | Effort | Risk | Source |
|---|---|---|---|---|---|
| 1 | **Keep the processor sieving the same pool while the card tests**, striking K from the untested queue as the depth grows | 1.05-1.1x at 10,000 digits; about 1.3-1.6x fewer tests per twin at 100,000 digits and up over a long hunt; about 1.2-1.3x for single primes (estimate) | small to medium | low | standard sieve theory; `stage2_novel_ideas.md` §4a gives the GPU-sieve mirror image only |
| 2 | **Wider digits with three primes: 38-40 signed bits, exact by the worst-case bound** (30 today) | 1.15-1.25x at 50,000 digits and up; T49 measured 1.18x at 100,448 and 1.14x at 50,000 with 41-bit digits | small to medium (T49's spike code exists) | low | TESTS.md T49 variant B against T51; genefer/ctwin use full 31-32-bit words per prime |
| 3 | **One carry-fused kernel**: last inverse pass, rebuild, carries, fold and first forward pass together (gpuowl's `carryFused`), made possible by mixed digit widths that put the fold's split point on a column boundary | 1.1-1.25x at sizes with an outer pass (50,000 digits and up) (estimate) | medium | medium | gpuowl `carryfused.cl` [opened in an earlier round]; Crandall–Fagin variable digit widths |
| 4 | **Lengths 3·2^k (and 5·2^k) on the card** (on file, C3) | about 1.1-1.2x averaged over sizes; up to 1.33x just above a power of two | medium | low | gwnum's length table (`stage2_speedups.md` §8) |
| 5 | **The Proth proof inside the probable-prime chain**: pick the base by its Jacobi symbol, so one checked +1 test is also the proof | under 0.3% on twin hunts; for `proth` single primes at record sizes it removes a GMP proof of hours to days per find | small | low | Proth's theorem; PRST's Proth test with Gerbicz–Li [opened README] |
| 6 | **LLR on the card for −1 proofs** (u² − 2 per step): first as two independent runs that must agree; later checked, as PRST's Morrison test with the Gerbicz–Li check | same kind as 5: proof time at record sizes from a day to about one test on the card | small (double run); large (checked) | medium | PRST README [opened]; Atnashev, eprint 2023/195 [search]; Wikipedia LLR article [opened] |
| 7 | **A lower power limit on the card**, chosen by a sweep of tests per joule | perhaps 1.2-1.4x tests per joule for 5-15% less speed (estimate; the kernels are memory-bound, so a lower core clock should cost little) | very small (a setting; the author's decision) | low | not measured anywhere for this work; laptop figures only [search] |
| 8 | **A CUDA back end**: 99 KB of shared memory per block against the 48 KB OpenCL gives here, warp shuffles | 1.05-1.3x at 388,000 digits and up (one more local stage, one outer pass fewer); little below | large | medium | NVIDIA Ada tuning guide [search]; one PRPLL user: CUDA 8% faster on an RTX 4070 Super [search] |
| 9 | Processor tests alongside the card at small sizes (on file in the card-path design) | +15% at 10,000 digits, +5% at 100,448 (from the measured rates); conflicts with 1 for processor time | small to medium | low | T50, T52 rates |
| 10 | Several cards (on file) | about linear in cards, for users who have them | small to medium | low | batches are independent |
| 11 | Weighted transform without the zero half over GF((2^31 − 1)²) and GF((2^61 − 1)²) (on file, C4) | about 1.0-1.1x against item 2 for 47-bit K; up to about 1.6x for K under about 20 bits (estimate by bytes) | large | medium | `prior_work.md` (card arithmetic); PRPLL's transforms |
| 12 | Proof files (Gerbicz–Li / Pietrzak) for results from other machines (on file, S5) | none on one PC; a shared hunt's double-check falls from 2 tests to about 1.01 | large | medium | Li and Gallot, arXiv:2209.15623 [search] |
| 13 | Sieve on the card (on file, B2) | smaller than thought now: the card is busy testing, so card time spent sieving is taken from tests; item 1 gets most of the depth for free | medium | medium | `stage2_novel_ideas.md` §4a |
| — | 64-bit prime 2^64 − 2^32 + 1; floating-point transforms on the card (fp64, fp32, fp32 + integer hybrid); half precision and tensor cores; split radix; cheaper Gerbicz products | none to small, or a loss (sections below) | — | — | — |

Items 2, 3 and 4 act on the same squaring and multiply only roughly: together perhaps 1.4-1.6x at
50,000 digits and up (estimate). Item 1 acts on the number of tests and multiplies with them.

---

## 1. Keep the processor sieving while the card tests

- **What it is.** The hunt sieves the pool to a depth B and then tests. With the card testing, the processor
  is almost idle. Let it go on sieving the same pool to ever larger primes during the test phase, and drop
  every K it strikes from the queue of untested candidates.
- **Who uses it.** No published twin or Proth search program was found that does this inside one program.
  Distributed projects get the same effect by sieving far ahead of testing. The mirror image (a card sieve
  while the processor tests) is in `stage2_novel_ideas.md` §4a.
- **Why it carries over.** Tests per twin fall as 1/(ln B)²; tests per single prime as 1/ln B (§0 of the
  ledger). The processor's sieve rate on file is about 3·10^7 primes per second (§4a). A sieve does not care
  whether the card is busy.
- **Expected gain (estimate).**
  - 10,000 digits: a twin takes about 47 minutes on the card (T52). In that time the processor sieves about
    8·10^10 more primes, from about 2^39 to about 2^41: (39/41)² ≈ 0.90, so about 1.05-1.1x.
  - 100,448 digits: a twin takes months on the card (the hunt's own estimate, T52: about 270 days). Over
    weeks the processor passes 10^15 to 10^16; the tests made late in the hunt see (27/37)² ≈ 0.53 of the
    early survivors. Averaged over the hunt, about 1.3-1.6x fewer tests per twin.
  - Single primes: the square goes, so about 1.2-1.3x at large sizes.
  - Energy: the processor adds up to 65 W to the card's 190 W. At large sizes tests per twin fall faster
    than power rises; at 10,000 digits it is about even.
- **Effort and risk.** Small to medium: the sieve and its checkpoints exist; it needs a sieve thread that
  publishes struck K and a test queue that skips them, and a record of the depth each test saw. Low risk: a
  sieve only removes candidates. It conflicts with item 9 for the processor's time; by the rates, sieving
  wins at 50,000 digits and up, testing at 10,000.

## 2. Wider digits with three primes

- **What it is.** The three primes' product is about 2^92.6. With signed (balanced) digits of d bits, a
  coefficient of the square is at most n·2^(2d−2) for n digits in use, which must stay below 2^91.6. That
  allows d = 40 at length 2^14, 39 at 2^15 and 38 at 2^18, exactly and for every input (estimate from the
  bound, not from data). `kt` uses 30 bits because a digit must be below the smallest prime and the fold's
  sums must fit 64 bits. Both are limits of the code: a digit can be reduced modulo each prime as it is
  loaded, and the fold can sum in 128 bits. Arithmetic is cheap on this card; bytes are not.
- **Who uses it.** genefer26 and ctwin load one full 31-32-bit word per prime per digit ([opened] in earlier
  rounds). PRPLL's integer transforms carry about 37 bits per word over 92 bits of room ([search], forum
  post, at Mersenne sizes).
- **Measured evidence in this project.** T49's variant B (three primes, 41-bit signed digits, half the
  length) made 2.247 µs per squaring at 100,448 digits and 1.120 µs at 50,000, without T51's joins. The
  two-prime path with joins made 2.647 and 1.282 µs (T51). So 1.18x and 1.14x, with fewer joins. At 10,000
  digits 0.2246 against 0.2335 µs: 1.04x.
- **Expected gain.** 1.15-1.25x at 50,000 digits and up; bits per byte moved go from 21/16 (two primes,
  zero-padded) to about 39/24, a ratio of 1.24, before the power-of-two step. It also makes T55's
  half-the-sizes rule cover more sizes.
- **Effort and risk.** Small to medium; the spike's three-prime kernels exist. Low risk: the bound is exact,
  so no reliance on chance; the Gerbicz check stays the net.

## 3. One carry-fused kernel per squaring

- **What it is.** gpuowl's `carryFused` kernel does the last inverse pass, removes the weights, rounds,
  carries and runs the first forward pass in one kernel, passing carries between neighbouring blocks. With
  its middle and tail kernels a squaring makes two trips through memory. `kt` makes three, because T51
  found that the fold needs coefficients j and Q0 + j, which fall in different columns of the outer pass.
- **The new point.** If the number is cut into digits of mixed width (d or d + 1 bits, as in Crandall and
  Fagin's weighted transform), Q0 can be chosen freely, for example as half the length. Then coefficient j
  and Q0 + j sit in the same radix-16 column (entries k and k + 8), the fold is local to a column, and the
  carries cross only to neighbouring columns, which T51's kernels already handle by redoing two columns.
- **Who uses it.** gpuowl/PRPLL (`carryfused.cl`, opened in the 9 Dec round); gwnum folds carries into pass 1
  on the processor (`stage2_speedups.md` §8). Neither has a fold by K.
- **Expected gain (estimate).** Per squaring the three trips move about 10 buffer-lengths of words; two
  trips about 8. About 1.1-1.25x at sizes with an outer pass. Nothing at 10,000 digits (already one kernel).
- **Effort and risk.** Medium. Risk medium: carries with mixed widths and the second short Montgomery step
  must still be exact; the model in `kt-gpu` makes this checkable word by word.

## 4. Lengths 3·2^k and 5·2^k on the card (on file, C3)

- Nothing new found; gwnum's table and its choice by timing are in `stage2_speedups.md` §8. With items 2 and
  3 the average gain is about 1.1-1.2x, up to 1.33x just above a power of two. A radix-3 or radix-5 step fits
  the outer pass. A 3·2^k length needs 3 | p − 1 for every prime used. 2013265921 = 15·2^27 + 1 and
  1711276033 = 51·2^25 + 1 qualify; 2130706433 = 127·2^24 + 1 does not. So the first prime must be replaced
  for those lengths (ctwin's primes are chosen this way, T46). A 5·2^k length needs 5 | p − 1, which none of
  the three has.

## 5. The Proth proof inside the probable-prime chain

- **What it is.** Proth's theorem: N = K·2^m + 1 is prime if a^((N−1)/2) ≡ −1 (mod N) for some a with
  Jacobi (a/N) = −1. The checked Fermat chain already computes (a^K)^(2^m); the residue after m − 1
  squarings is a^((N−1)/2). If the base is chosen by its Jacobi symbol (the processor computes the start
  value a^K anyway) and the chain ends one squaring early, the test is a proof.
- **Why `kt` does not get it today.** The card's +1 test uses base 3. For twin candidates 3 | K is forced, so
  N ≡ 1 (mod 3) and (3/N) = 1: base 3 never witnesses. `kt` then runs Proth's test again with GMP.
- **Who uses it.** PRST runs the Proth test itself under its strong check ([opened] README); LLR does the same.
- **Expected gain.** On twin hunts nothing measurable (+1 tests are rare). For `proth` single primes, and for
  every twin at record sizes, it removes a GMP test of hours to days. A Gerbicz-checked computation is not a
  certificate in the strict sense; the independent checker would still re-run it.
- **Effort and risk.** Small. Low risk: the theorem is classical and the chain's check is unchanged.

## 6. LLR on the card for the −1 side

- **What it is.** LLR is u → u² − 2, m − 2 times from u₀ = V_K(x). On the card it is the squaring kernel with
  a constant subtracted in the fold. The plain Gerbicz check does not cover u² − 2. Two ways:
  - **Double run:** run it twice (on two batches or with different digit layouts) and compare the final
    residues; the usual practice before strong checks existed. Small to build.
  - **Checked:** PRST runs LLR as a special case of the Morrison test with a Gerbicz or Gerbicz–Li check
    ([opened] README). Atnashev's paper (IACR eprint 2023/195, [search]; the PDF refused the fetch) gives the
    Morrison test for k·2^n − 1 in a form equivalent to LLR. Wikipedia's LLR article ([opened]) says the
    proof-enabled Morrison run needs both Lucas sequences U and V and is slower than a plain run; no
    percentage is given.
- **Expected gain.** Proof time at 388,342 digits from a day or more with GMP to minutes on the card. No hunt
  throughput gain.
- **Effort and risk.** Small (double run) or large (checked). Medium risk: the checked form is not read in
  detail here.

## 7. A lower power limit on the card

- **What it is.** The card runs at 190-200 W, its limit (T45, T50). Memory-bound kernels lose little when
  the core clock falls. A sweep of the power limit (for example 200, 170, 140, 120 W) with `kt bench
  --device gpu` gives tests per joule.
- **Source.** No measurement for this kind of work was found. NVIDIA states 2x performance per watt at 35 W
  against 115 W for the laptop RTX 4070 ([search], gaming, not compute). The desktop card's allowed range
  shows with `nvidia-smi -q -d POWER`.
- **Expected gain (estimate).** 1.2-1.4x tests per joule for 5-15% less speed. Unverified.
- **Effort and risk.** A setting, needing administrator rights; it changes a system setting, so it is the
  author's decision. It lowers, never raises, a limit. Low risk.

## 8. A CUDA back end

- **What it is.** On this card OpenCL reports 48 KB of local memory per work group (T49). CUDA on compute
  capability 8.9 allows up to 99 KB per block, by opt-in for dynamic shared memory ([search], NVIDIA's Ada
  tuning guide). That is one more local stage: T53 found an outer radix of 32 or 64 costly and needed two
  outer passes at 2^18; with 2^14 words per prime in shared memory, 2^18 could run with one outer pass. CUDA
  also gives warp shuffles and asynchronous copies into shared memory.
- **Measured elsewhere.** PRPLL supports both. One user found CUDA about 8% faster than OpenCL on an RTX 4070
  Super after tuning; another saw near parity at large sizes ([search], mersenneforum and NVIDIA forum; the
  NVIDIA thread refused the fetch). Anecdotal.
- **Expected gain (estimate).** 1.05-1.3x at 2^17 and above; little below. NVIDIA cards only.
- **Effort and risk.** Large (a second back end, kept equal to the first). Medium risk.

## 9. Processor tests alongside the card (on file)

- From the measured rates: 18.9 tests/s on the processor against 122.5 on the card at 10,000 digits
  (+15%); 0.058 against 1.10 at 100,448 (+5%). At large sizes item 1 is the better use of the processor.

## 10. Several cards (on file)

- Batches are independent, so throughput scales about with the number of cards; `--card N` exists. Small
  to medium effort (one feeding thread per card). No gain on this PC.

## 11. Weighted transform without the zero half (on file, C4)

- Recounted in bytes moved (estimate): over GF((2^31 − 1)²) and GF((2^61 − 1)²), 12 bytes per real digit and
  about 92 bits of room. With K' of about 47 bits and length 2^17, digits of about 14-20 bits: about 1.2-1.7
  bits per byte, against about 1.6 for item 2. So about equal for our K; for K below about 20 bits (some
  single-prime searches) about 1.6x. PRPLL uses these fields for Mersenne numbers (K = 1) only.

## 12. Proof files for results from other machines (on file, S5)

- Li and Gallot's scheme (arXiv:2209.15623, [search]) generalises Gerbicz–Pietrzak proofs to any
  exponentiation; Li's slides report that PrimeGrid's work per tested number fell from 2 tests to about
  1.01 ([search]). PRST's Gerbicz–Li certificates take about twice as long to verify as LLR2's, with almost
  no cost to the test; LLR2's older Gerbicz–Pietrzak certificates cost about 35% ([opened] Wikipedia,
  citing PrimeGrid posts). They apply to Fermat and Proth chains directly and to LLR through the Morrison
  form. On one PC: no gain. For a shared hunt (S3): about 2x on verification.

## 13. Sieving

- **Fixed m over K.** Per prime p one computes 2^(−m) mod p (about log₂ m Montgomery products with the same
  control flow for every p) and strikes K ≡ ±r. Baby-step giant-step over n (sr2sieve style) is for searches
  over many n and does not apply to a fixed m. mtsieve's `twinsieve` does fixed n; its framework has OpenCL
  code; forum outputs show 32 and 53 million primes per second on unnamed hardware, and a developer note of
  about 9x for GPU over CPU code in mtsieve ([search], mersenneforum). No rate for this card was found.
- **Depth rule.** "Stop when a removed candidate costs more than a test" stands. With item 1 the sieve's
  processor time is free during a card hunt, so the rule only governs the sieve before the first test.
- **Card sieve (B2).** Now that the card tests 7-19 times faster than the processor, card time is the scarce
  resource. A card sieve pays only for pools reused over many finds, or on PCs whose processor sieves slowly.

## 14. Error checking

- `kt` uses the Gerbicz check with blocks of about √(n/c) squarings (c = 1.45 on the card). Its cost is about
  2√(c·n) squarings: 0.4% at 100,448 digits (estimate). gpuowl saves part of the product by reusing the
  current residue's forward transform; that would save under 0.2%. Not worth a build.
- Gerbicz–Li matters for `kt` only where the chain is not pure squaring: the start value a^K (done with GMP,
  short) and LLR (item 6).
- The check's real value here is that it allows less conservative arithmetic (items 2 and 3) without a
  second run.

## 15. Things looked at and not recommended

- **The prime 2^64 − 2^32 + 1 on the card.** One prime gives about (64 − 18)/2 = 23-bit digits in 8 bytes,
  about 1.4 bits per byte zero-padded against about 1.6 for item 2, and 64-bit products cost several 32-bit
  ones on this card ([opened] in the 9 Dec round, proof-system benchmarks). A loss or a draw.
- **Floating point on the card.** fp64 runs at 1/64 of the integer rate; Gallot's rule of thumb favours
  integer transforms below 1:16 ([opened] in an earlier round). fp32 alone carries a few bits per word. The
  fp32 + integer hybrid of PRPLL lets both kinds of unit work at once; on a memory-bound card that does not
  help. **Half precision and tensor cores are not applicable**: the mantissa is too short for exact products
  of this size, and research uses of tensor cores for transforms target arithmetic-bound kernels.
- **Radix-8 or split-radix butterflies.** The local kernel already does four stages per thread step in
  registers. Fewer operations do not help a memory-bound kernel (T49's variant A lost 10%).
- **Right-angle and negacyclic tricks.** In floating point they halve a real transform. Over a prime field
  every element already uses its whole word, so packing two real sequences into one GF(p²) element moves
  the same bytes. They help only as part of item 11.
- **gwnum as a library for the processor path.** gwnum's licence carries a clause on GIMPS prize rules; it is
  unlikely to sit with GPL-3 (a judgement, not legal advice). Export to PRST or LLR (idea E6) is the safer
  road. The processor path matters less now that the card does 7-19 times its work.
- **Early abort, both sides in one chain, quick filters.** Rejected before (§2 of the ledger); nothing new.

## Two cheap experiments that would confirm the biggest gains

1. **Item 1:** run a card hunt at 100,448 digits for ten minutes while a separate `kt` sieve stage of the
   same m runs on the processor's threads. Pass: the card's rate stays within 5% of T52's 1.10 tests/s, and
   the sieve's primes per second are logged. That shows the sieve is free; the gain then follows from the
   depth reached by Mertens' formula.
2. **Item 2:** time the spike's three-prime variant at 41 and at 38-39 signed bits against `kt bench --device
   gpu` at 60,000, 100,448, 200,700 and 388,342 digits (minutes on the card). Pass: at least 1.1x at three of
   the four sizes.

## What could not be read or verified

- The NVIDIA forum thread on PRPLL with CUDA and OpenCL, and Atnashev's eprint PDF, refused the fetch; their
  figures here are from search summaries.
- No source gave a CUDA-against-OpenCL comparison on an RTX 4070 itself, or the OpenCL local-memory limit in
  NVIDIA's documents (the 48 KB is this project's own reading of the card).
- No measured tests-per-joule figure for any compute work against the power limit on this card.
- No sieve rate for twinsieve, tpsieve or TwinGenX on a named card.
- How much slower PRST's checked Morrison (LLR) test is than a plain one.
- Mersenneforum pages could not be opened; all figures from there are [search].
