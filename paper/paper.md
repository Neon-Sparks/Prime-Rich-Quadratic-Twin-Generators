# kt: a program that finds and proves twin primes K·2^m ± 1, and how it was measured

**The author** · Working version of 8 December 2026, with additions to 12 December 2026 · Version 2 of the program is not finished; this paper
describes the state of the work on that day and replaces the paper of the first release (7 December 2026).

## Abstract

`kt` searches for twin primes of the form K·2^m − 1, K·2^m + 1. It sieves a range of K, tests the survivors,
proves each twin with the Lucas–Lehmer–Riesel and Proth tests, and writes a certificate that a separate program
re-checks. This paper describes the program and reports every measurement made of it on one desktop PC (Intel
Core i5-11400F, 6 cores, 65 W).

The step that carries the speed is a transform of the program's own that tests 8 candidates side by side in the
lanes of the vector unit, with a wrap-around length and a division-free reduction for this form. One test of a
10,000-digit number takes 0.20 s per number on one thread, against 1.18 s with GMP and the best reduction for the
form; a hunt on 12 threads makes 18.2 tests per second at 10,000 digits. In a hunt with this
transform each squaring of the first side's test is covered by the Gerbicz check, at about 2% of the time; it
caught 1,000 of 1,000 faults put in on purpose. Next to PFGW and PRST on the same PC and the same candidates,
`kt` reaches 0.87 and 0.90 of PFGW's whole-PC rate at 5,000 and 10,000 digits, and about twice the rate of
PRST's default test, which is a proof where `kt` and PFGW run a probable-prime test.

The program has proven three twin pairs of exactly 10,000 digits in 8.33 hours (one pair expected per 3.32 hours),
and 835 certificates from 300 to 10,000 digits all re-check. The counts of primes and twins agree with the usual
heuristic model from 1,000 to 10,000 digits.

Above 20,000 digits the program is not competitive today. On a ladder of sizes up to the largest known twin
(388,342 digits) one thread of `kt` runs at 0.30 to 0.65 of PFGW's speed, and with its default settings the
whole-PC rate collapses: at 50,000 and 100,448 digits twelve threads together make less than one thread alone,
and about a tenth of PFGW's rate. A second test measured what cures it: with 4 numbers per thread in place of 8
the rate at 50,000 digits is 3.4 times higher, 0.35 of PFGW's; the program does not choose that by itself yet.
The likeliest cause, read from those runs after the result, is that the working data of twelve threads with 8
numbers each no longer fits the processor's shared cache. `kt` proved three known twins of
100,448 to 200,700 digits again, and the separate program confirmed their certificates.

A timing trial beside the program ran the squarings on the PC's graphics card, with exact integer transforms on
batches of numbers and the results checked against GMP bit for bit. At 50,000 and 100,448 digits the loop does the squarings
of 3.5 and 0.87 tests per second, 4.3 and 6.0 times PFGW's rate on the whole processor. This is a trial of the
squaring loop, not a test in the program.

Every test was written down with its prediction and pass mark before it ran. The paper lists the predictions that
failed, most of them speed forecasts that were too optimistic, one pass mark that failed, and what is not known.

Added on 11 December 2026: the program has since grown to twenty kinds of prime in four families, each find proved
and certified, with a graphics-card test for the powers of a base and new sieves. Section 5.10 says what exists, what
the recorded tests T56 and T57 show, and what is not yet measured.

---

## 1. Aim and scope

A twin prime pair is two primes that differ by 2. Eight of the twenty largest known pairs, the three largest
among them, have the form K·2^m − 1, K·2^m + 1 with K odd and small against 2^m [1]. For this form both numbers
can be *proven* prime at the cost of one long chain of modular squarings each [2, 3]. `kt` is a program for this form. It

1. sieves a range of K for a fixed m, removing every pair with a small prime factor;
2. tests the survivors, the −1 side first and the +1 side only when the −1 side is prime;
3. proves each twin (Lucas–Lehmer–Riesel test for the −1 side, Proth's test for the +1 side) and writes a
   certificate that a separate small program re-checks.

The aims of the work, in the author's order: the program at the best speed this PC allows, with every gain
measured; no twin falsely claimed and none lost without notice; and records complete enough that another person
can repeat every step. **A record is not an aim.** The smallest pair on the Prime Pages' list of the twenty largest
known twins has 71,298 digits and the largest 388,342 [1]; the largest pairs proven here have 10,000 digits, and
Section 5.5 shows how far the program is from those sizes and why.

Added on 11 December 2026: the program now also searches for 19 other kinds of prime. Section 5.10 describes them.
The rest of this paper is about the twin search as it stood on 8 December 2026.

Everything was measured on one desktop PC: Intel Core i5-11400F (6 cores, 12 threads, AVX-512 with one 512-bit FMA
unit), held by the PC to 65 W, Windows 11. The graphics card of the PC (Nvidia RTX 4070) is not used by `kt`;
Section 5.9 reports a timing trial on it.

The program began as the second half of a project on twins of the form kn² − 1, kn² + 1; with n = 2^e these are
K·2^m ± 1 with K = k and m = 2e. The first half, the search for the multipliers k that give the most twins, is
now its own repository with its own paper [4]. What that research means for a search for large twins is measured
in Section 5.3: a good k gives many more twins in a range of candidates, but not more twins per hour.

**How to read the results.** Every test was written down with a pass mark and a numerical prediction before it
ran (`TESTS.md`), and its result afterwards. Only measured values are given as results; estimates are marked as
estimates. Predictions that failed are reported with the rest (Section 5.8). Test numbers T8 to T46 refer to
`TESTS.md` (T1 to T7 belong to [4]).

---

## 2. Mathematics

### 2.1 The form

Throughout, N₋ = K·2^m − 1 and N₊ = K·2^m + 1 with K odd and 1 ≤ K < 2^m. The program has two modes.

- **Record mode**: m fixed, K odd of a fixed bit length (40 bits by default) in a window whose start the seed
  picks. With `--exact-digits`, m is chosen so that every K of the window gives exactly the wanted number of
  decimal digits on both sides (m = 33,178 for 10,000 digits; T30a).
- **Family mode**: twins k·c²·4^e ± 1 for a fixed k and e and varying c, that is kn² ± 1 with n = c·2^e. The
  program moves the factors of 2 into the exponent, so that this is again K·2^m ± 1 with K odd (T9).

### 2.2 The two proofs

- **Proth's theorem (+1 side).** Let a be the smallest integer ≥ 3 with Jacobi symbol (a/N₊) = −1. Then N₊ is
  prime if and only if a^((N₊−1)/2) ≡ −1 (mod N₊).
- **Lucas–Lehmer–Riesel test (−1 side), m ≥ 2.** Let x be the smallest integer ≥ 3 with ((x − 2)/N₋) = 1 and
  ((x + 2)/N₋) = −1 (Rödseth's rule, which works for every K, also when 3 divides K). Put u₀ = V_K(x, 1) mod N₋
  for the Lucas sequence V₀ = 2, V₁ = x, V_{j+1} = x·V_j − V_{j−1}, and apply u ← u² − 2 (mod N₋) m − 2 times.
  N₋ is prime if and only if the result is 0.

The rule for x was checked against Küçüksakallı [5, Theorem 4] (after Rödseth 1994; the original papers could not
be reached). Both tests were compared with GMP's BPSW probable-prime test on every odd K < 2^12 at m = 12, 14, 16,
on every valid K at m = 1 to 11, and the LLR test also on every K ≡ 0 (mod 3) below 2^16 at m = 16, 18, 20: no
disagreement (T11). Each test costs about m modular squarings of a number of m + log₂ K bits.

### 2.3 A probable-prime test that checks itself

A proof test gives the right answer only if every one of its m squarings was computed correctly, and a fast
squaring works with rounded floating-point numbers. Since version 2 the −1 side is therefore tested first with a
Fermat test to base 3 (3^K, then m squarings; N₋ is a probable prime exactly when the end value is 9), because
a chain of plain squarings can carry the **Gerbicz check** [6]: the squarings are cut into about √(m/5)
blocks (88 blocks of 377 squarings at 10,000 digits), a running product of the block ends is kept, and at the end one identity between the last two products
must hold. A wrong value anywhere in the chain breaks the identity. Only numbers that pass the Fermat test (about
one in 460 of the sieved candidates at 10,000 digits, T35) get the LLR test, done with exact integer arithmetic (GMP).

Two facts found on the way belong here. A chain whose value has been wiped to zero satisfies the identity as
0 = 0, so a zero product must count as a failed check (a true chain never holds zero, since 3 is prime to N₋).
And base-3 Fermat pseudoprimes of this form exist at small sizes (703 = 11·2^6 − 1 = 19·37), so the Fermat test
never decides "prime"; the LLR test does (Section 5.7).

### 2.4 Sieving, and the expected number of tests per twin

With m fixed, a prime p divides K·2^m ∓ 1 exactly when K ≡ ±2^(−m) (mod p). A sieve to depth B therefore needs
one modular power per prime and removes two residue classes of K. By the usual heuristic based on Mertens'
theorem, a number N that has no prime factor below B is prime with probability about e^γ·ln B / ln N (γ is
Euler's constant). Treating the two sides of a pair as independent after the sieve gives the expected number of
−1 tests per twin,

```math
E(B) \approx \left(\frac{\ln N}{e^{\gamma} \ln B}\right)^2 .
```

**This is a working assumption, not a theorem.** It is the Hardy–Littlewood (Bateman–Horn) prediction for the two
linear forms K·2^m ∓ 1 in K, written for sieved candidates [7]; nothing of this kind is proven, and for a fixed m
of thousands of bits no proven statement comes near. The calibrations of Section 5.2 test it: over all of them the
number of −1 primes and of twins found agrees with it.

The sieve depth is a trade: a deeper sieve costs time and saves tests. `--depth auto` sieves in stages from 2^16,
doubling, and stops after the first stage whose cost per pair removed is above the measured time of one test,
discounted for candidates the hunt will never reach; the depth is capped at 2^40.

---

## 3. The program

### 3.1 Overview

`kt` is a Rust workspace (`generator/`, crates `kt-core` and `kt-cli`, and `kt-spike`, which holds the trial of T32); exact integer arithmetic is GMP through
the `rug` crate. Commands: `kt hunt record` and `kt hunt family` (sieve, test, prove), `kt sieve`, `kt test` (one
pair), `kt time` and `kt bench` (timings). A hunt

1. sizes the form for the wanted number of digits;
2. sieves the range in stages (Section 2.4), in threads, with checkpoints;
3. tests the survivors in an order fixed by the seed;
4. for each twin writes a certificate, reads it back and verifies it with GMP before the twin is recorded as
   "proven";
5. keeps a record (`results/stage2/<tag>.json`: settings, sieve stages, counts, twins, checks) and a sieve file.
   The same `--tag` continues a stopped hunt, and a continuation with different settings is refused.

The sieves are exact: their survivors equal trial division in 19 cases, the same for 1, 4 and 12 threads and for
staged against one-pass sieving (T10). Measured per thread, record mode sieves 9.2·10^6 primes per second near
10^9 and family mode 2.4·10^6; on the whole PC the record sieve runs at about 6.8·10^7 primes per second (T13).

### 3.2 Three kinds of arithmetic

A test is a chain of modular squarings, and the program has been through three ways of doing them. All three are
still in it (`--reduce`), because each is the check of the next.

- **`special`**: GMP squares, and the reduction uses K·2^m ≡ ±1 (mod N) in place of a division (Section 4.1).
  Exact integers throughout.
- **`fft`**: an own floating-point squaring around the rustfft transform, one number per thread, with a
  Montgomery reduction that needs no division (Sections 4.2 to 4.4).
- **`vfft`**: an own transform written for this problem (Section 4.7). Each thread tests 8 candidates of the same
  m at once (4 with AVX2): digit j of all 8 numbers sits in one vector, so every pass over the data works on 8
  numbers. The residues stay in digit form for the whole test.

`--reduce auto`, the default, gives a new record hunt `vfft` where the processor and the size allow it; single
tests and family hunts get the faster of `special` and `fft`, timed at the size. A hunt stores its choice, and a
continuation keeps it.

Floating-point squaring can be wrong, so in `fft` and `vfft` every squaring is checked (largest distance of an
output from a whole number at most 0.25; a size guard; with `fft` also the final carry and the outputs that must
be zero). A squaring that fails is thrown away and the work done again with GMP; the record counts these
*fallbacks*. There has been none in any hunt reported here.

### 3.3 The order of work in a hunt

**Checked order** (what a new `vfft` hunt uses): Fermat test with the Gerbicz check on every −1 candidate
(Section 2.3); LLR with `special` for the probable primes; Proth with `special` for the +1 side of every LLR
prime. So every "prime" comes from exact arithmetic and every "composite" from a checked chain. A chain that
fails its check is tested again with GMP and counted (`gerbicz_failures`).

**Plain order** (`fft` hunts, which includes family mode, and `vfft` with `--chain plain`): LLR directly in the
fast arithmetic. About 1 in 100 of the −1 composites is tested again with `special` (`--spot-check`), and every
+1 composite that follows a −1 prime. A disagreement stops the hunt with an error naming K and m.

### 3.4 Certificates and the separate checker

Each twin gets a text certificate with K, m, the LLR start x, the Proth base a, the digit count and the time:

```
format = kt-cert-1
K = 800339819235
m = 33178
minus = K*2^m-1 prime by LLR (Rodseth), x = 5
plus = K*2^m+1 prime by Proth, a = 19
digits = 10000
```

(the lines `found`, `seconds` and `program` follow; x and a differ from pair to pair). `software/recheck_cert.py`
re-checks a certificate with gmpy2 and its own code only: the conditions on K and m, the digit count, the Jacobi
conditions on a and x, the Proth power, and the whole LLR chain, with V_K computed by powers of a 2×2 matrix, a
method written separately from the Lucas ladder of the Rust program. Its tests accept good certificates and
refuse a changed K, a wrong a, a wrong x, K ≥ 2^m and a certificate whose Jacobi conditions hold but whose number
is composite; faults put into the checker by hand each made a test fail (T11).

### 3.5 What stands between the program and a wrong answer

The design rule: **a sieve only removes candidates; only a proof test calls a number prime; only a verified
certificate calls a pair a twin.**

*A false twin.* A pair is recorded as proven only after its certificate has been written, read back and verified
with GMP's general arithmetic, which shares nothing with the fast paths. Every certificate in the repository has
also been re-checked by the separate checker.

*A lost twin.* There are three places where a twin could be lost.

1. The sieve. It is tested to be exact (T10); on a block at m = 954 it keeps all 36 twins that an independent
   scan found, and that test fails when one sieve root is set wrong on purpose.
2. A wrong "composite". In the checked order every −1 chain carries the Gerbicz check: in tests, 1,000 of 1,000
   silent faults put into chains were caught (T31). In the plain order the per-squaring checks and the 1-in-100
   spot checks stand in its place, which measures the error rate and does not exclude an error.
3. An error inside a test stops the hunt and is recorded; the position stays untested and a continuation tests
   it again.

*What is not covered.* Two faults that match each other, one in a chain and one in its check identity. The +1
side and the LLR tests are done with GMP and are not checked a second time inside a hunt (the certificate check
repeats both for every twin, but not for a +1 side found composite). Family hunts use the plain order.

---

## 4. Speed: each step, measured

One LLR test of a 10,000-digit number on one thread is the yardstick of this section. All times are measured
(`kt time`, `kt bench`); the logs are named in `TESTS.md` under each test number.

### 4.1 Reduction for the special form (T12b)

With N = K·2^m ∓ 1 one has K·2^m ≡ ±1 (mod N). Writing a square as x = hi·2^m + lo and hi = q·K + s gives
x ≡ lo + s·2^m ± q, a reduction with one short division. Checked on 18,972 values (31 forms, both signs) against
x mod N. One test: 4.07 s with GMP's general reduction, 1.18 s with this one (predicted 1.0 to 1.3 s).

![Special-form reduction against general GMP](../report/figures/s2_test_time.png)

*Figure 1. Seconds per test on one thread: LLR with GMP's general reduction, LLR and Proth with the special-form
reduction (T13 timings, `logs/cal_time.log`).*

### 4.2 An own floating-point squaring (T15, T16)

Squaring is then over 90% of a test. The `fft` path squares with a zero-padded real transform in double precision
(rustfft), balanced digits, and a digit size per transform length chosen from measured round-off error (largest
error below 0.1 on random full-size inputs under two seeds; 34 lengths from 64 to 131,072). Every square is
checked as in Section 3.2. T15 found inputs, with all digits near one extreme, whose outputs come near 2^52,
where a wrong rounding can no longer be seen: hence the size guard at 2^49. T15's pass mark had to be changed
after its first run for these inputs, and is reported as changed. On 878 forms the `fft` path gave the same
verdicts as `special` over 8,888,996 squarings with no fallback (T16). The gain missed its prediction: 1.41 times
at 10,000 digits (predicted 2 to 2.5), and slower than GMP below about 2,500 digits.

### 4.3 The step around the transform (T17)

A breakdown showed the two transforms taking only 7.6 of the 24.8 µs of a step; the rest was plain code around
them. The residue now stays as raw 64-bit limbs between steps, each thread keeps one squarer per length, and the
digit split, the spectrum pass and the rounding have AVX-512 and AVX2 versions that give bit-for-bit the results
of the plain code (816 input sets at all 34 lengths, including exact ties). Step 24.8 → 15.1 µs; the test 2.29
times faster than `special` (predicted 2.3 to 2.9: just missed).

### 4.4 Montgomery reduction without a division (T19)

Keeping the residue as z = x·2^m mod N, the reduction of a square T = H·2^m + L becomes

```math
N = K\cdot 2^m - 1:\ \ \mathrm{REDC}(T) = H + K\cdot L, \qquad
N = K\cdot 2^m + 1:\ \ \mathrm{REDC}(T) = H - K\cdot L + N ,
```

one multiplication by the small K and no division by it. Checked against GMP on 73 (K, m) cases with 10,950
random values per sign, and against `special` after every step of a 1,000-digit twin's two tests. The first
version was caught by the first test (for K = 1, m = 2, N = 3, a shortcut assumed V < 2^m implies V < N).
Reduction 2.26 → 0.63 µs per step; the test 2.63 to 2.66 times faster than `special` at 10,000 digits, and
faster from about 700 digits up.

### 4.5 Which vector width on a processor that slows down for it (T20, T21)

On this processor heavy 512-bit work lowers the clock of every busy core, which one-thread timings do not show.
`KT_SIMD` picks the width for a run. In 12-thread hunts AVX2 was 2 to 3% slower than AVX-512 at 3,000 digits and
3 to 4% faster at 10,000 digits in short runs (T20); with samples five times larger the gap at 5,000 to 20,000
digits was 1.0 to 1.4% (T21), below the 2% fixed in advance as the mark for a change. AVX-512 stayed the
default. Plain code without vectors is 21 to 28% slower on 12 threads.

![Vector level on the whole PC](../report/figures/paper_simd_levels.png)

*Figure 2. T20 and T21. Left: 12-thread rate of AVX2 and of plain code against AVX-512 in the same round. Middle:
the processor's performance counter during each hunt, a sign of the all-core clock. Right: AVX2's gain over
AVX-512 in the short runs of T20 and the larger samples of T21; dashed: the 2% mark.*

### 4.6 What the PC gives under load (T28, T29)

Measured with the `fft` path at 10,000 digits. After the first half minute the PC holds the processor at 65 W
(81 to 84 W before). Under 12 threads the clock is 2.74 GHz against 4.26 GHz when lightly loaded, which is why
six cores do the work of about four single threads. 12 threads: 8.24 tests/s at 8.0 J per test; 6 threads pinned
to the six cores 7.90; 6 threads left free 7.00. The power limit is a setting the author keeps, so the measure
that counts on this PC is work per joule. Of the 14.24 µs of a step, the two transforms took 7.77 (55%; 50% at
5,000 digits, 60% at 20,000): the transform was the part left to gain from.

### 4.7 An own transform, eight candidates side by side (T32, T33)

A candidate's test is one long chain in which every step waits for the one before, and a processor's vector unit
is poorly used by one such chain. A hunt, though, has thousands of candidates of the same m. `vfft` gives each
vector lane its own candidate: 8 with AVX-512, 4 with AVX2. (The published transform method for numbers of
this form is Percival's [10]; notes on it are in `research/stage2_speedups.md`.)

- The data is laid out so that digit j of the 8 numbers is one vector. Every pass (transform, squaring, rounding,
  carry) then works on 8 numbers with the instructions that one number would need.
- The residues stay in digit form for the whole test (balanced 21-bit digits at 10,000 digits); there is no
  conversion to and from limbs per step.
- The transform is a right-angle transform whose length may be shorter than the square (1,536 at 10,000 digits
  against 2,048 for `fft`); the few coefficients that wrap around are restored by a short exact product.
- The Montgomery step of Section 4.4 is done on the digits, with two carry chains.
- A number whose step fails a check is tested again with `special`; the other seven go on.

A trial of the layouts alone came first (T32): 8.21 µs per squaring on 6 threads against rustfft's 15.84, a
ratio of 1.93, and the rule set beforehand said go. The trial's operation-count estimates were 1.2 to 1.4 times
too fast, and are reported as missed.

Measured with the finished path (T33): the same verdicts as GMP on the 878 forms and the known twins, no
fallback, and

| digits | one thread, `fft` | one thread, `vfft` | 12-thread hunt, `fft` | 12-thread hunt, `vfft` | joules per test |
|---|---|---|---|---|---|
| 5,000 | 0.106 s | 0.047 s | 37.6 /s | 85.6 /s | 1.79 → 0.79 |
| 10,000 | 0.446 s | 0.201 s | 8.24 /s | 18.2 /s | 8.0 → 3.63 |
| 20,000 | 2.01 s | 1.13 s | not measured | not measured | |

(one thread: seconds per number in full groups of 8; hunts: −1 tests per second at the same 65 W). The step at
10,000 digits fell from 14.24 to 5.89 µs per number. The table of transform lengths ends near 281,000 digits.

### 4.8 What the Gerbicz check costs (T31)

On one thread the check adds 2.2% to a test at 10,000 digits and 2.5% at 5,000. In 12-thread hunts the checked
order ran at 18.63 −1 tests/s against 18.58 for the plain order with spot checks at 10,000 digits, and 85.4
against 85.2 at 5,000: level. So every −1 test is covered at the price that 1 test in 100 cost before. 32,544
checks in these hunts, none failed. Two predictions were missed: the checked order was expected to be 1 to 5%
faster and is level, and the spot checks were thought to cost a plain hunt 5 to 7% where they cost about 3%
(under 12 threads a GMP test costs about 2.9 `vfft` tests, not 6 as on one thread).

### 4.9 The ladder

One −1 test at 10,000 digits, one thread, measured:

| arithmetic | section | seconds | against `special` |
|---|---|---|---|
| GMP, general reduction | | 4.07 | 0.29× |
| GMP, special-form reduction (`special`) | 4.1 | 1.18 | 1 |
| own squaring around rustfft | 4.2 | 0.83 | 1.41× |
| step pipeline with vector passes | 4.3 | 0.51 | 2.29× |
| Montgomery reduction (`fft`) | 4.4 | 0.443 | 2.66× |
| own transform, 8 side by side (`vfft`), per number | 4.7 | 0.201 | 5.9× |
| the same with the Gerbicz check (Fermat test) | 4.8 | 0.205 | 5.8× |

(Rows come from different sessions, which differ by a few percent. The last two are seconds per number when a
thread runs a full group of 8.) On the whole PC the steps from `fft` to `vfft` raised the rate of a 10,000-digit
hunt from 8.24 to 18.2 −1 tests per second.

### 4.10 Tried and dropped

- Compiling for the native processor (`-C target-cpu=native`): no gain (25.5 to 25.8 µs against 23.5 to 23.6).
- AVX-512 in one-number transform passes: 1.52 times AVX2 at length 2,048 falling to 1.01 at 65,536; with one
  512-bit FMA unit there is no peak-rate gain. (The gain of `vfft` comes from the layout, not from the width
  alone.)
- The multiplication by K fused into the carry pass: 24% slower (T19).
- Segmented and branch-free carries: all slower than the plain loop (T17).
- An own limb reduction with a division by K: slower than GMP's until split in four, then replaced (T17, T19).
- AVX2 as the default for many-thread hunts (Section 4.5).

---

## 5. Testing the program

### 5.1 Pre-registration

Every test from T8 on was written into `TESTS.md` with what it checks, a pass mark and a numerical prediction
before it ran; the result was added afterwards. Where a pass mark or a test was changed after the start (T15,
T39), the change and its reason are recorded with the test. Section 5.8 lists the predictions that failed.

### 5.2 Calibration of the whole program (T13, T18, T34)

Three times, once for each kind of arithmetic, the whole program was run at several sizes
(`kt hunt record --digits D`, 12 threads, automatic depth) and compared with the model of Section 2.4.

**T13 (`special`, 300 to 3,000 digits) failed its pass mark.** The mark asked for the number of −1 tests at each
size to fall inside the 5 to 95% range of the model; it did so at one size of four. It is read here as chance
together with a mark that was too tight: the −1 primes matched the model at every size (1,351 found, 1,343
expected), the scatter came almost wholly from the 300-digit run (10 twins where 3.5 were expected), independent
BPSW checks of the verdicts on 2,458 numbers found no disagreement, and even perfect software passes such a mark
only about two times in three. The later calibrations judge pooled counts. The failure stays on the record as a
failure.

![Tests per twin, measured against predicted](../report/figures/s2_tests_per_twin.png)

*Figure 3. T13: −1 tests per twin against the prediction E(B) at the depth used; shaded bars give the 5 to 95%
range of the test count for the number of twins found.*

**T18 (`fft`, 1,000 to 3,000 digits): passed.** Seven twins proven, no fallback, no spot-check disagreement in
652 checks; −1 primes 714 against 713.1 expected, twins 7 against 9.02. The rate at 3,000 digits rose from 72.5 to
128.6 −1 tests/s, below the predicted 140 to 175.

**T34 (`vfft`, checked order, `--exact-digits`, seed 7): passed.**

| digits | depth | −1 tests | −1 primes (expected) | twins (expected from the −1 primes) | per twin | −1 tests/s |
|---|---|---|---|---|---|---|
| 1,000 | 2^29 | 12,457 | 175 (193.8) | 3 (2.72) | 3.3 s | 1,474 |
| 2,000 | 2^33 | 38,864 | 335 (343.9) | 3 (2.96) | 34.7 s | 417 |
| 3,000 | 2^35 | 26,787 | 155 (167.6) | 3 (0.97) | 56.1 s | 204 |
| 5,000 | 2^38 | 191,362 | 821 (779.8) | 3 (3.35) | 14.3 min | 81.4 |

Pooled: −1 primes 1,486 against 1,485.1 expected (z = +0.02), twins 12 against 10.00 expected from the −1 primes
(z = +0.63). 269,470 Gerbicz checks, none failed; no fallback; no Fermat pseudoprime among the 1,486 probable
primes; all 12 certificates re-checked. Three of the four times per twin were 10 to 20% slower than predicted
(the fourth, 3,000 digits, was a lucky run at its 9% point). In a separate rate run at 3,000 digits, 12 threads
gave 227 −1 tests/s (6 threads 214).

Over the three calibrations and the two large hunts of Section 6 the model has not been contradicted: −1 primes
found against expected 1,351 / 1,343, 714 / 713.1, 1,486 / 1,485.1, 569 / 600.4 (T22) and 1,159 / 1,139.0 (T35).

**Threads.** With `special` at 3,000 digits: 14.0 −1 tests/s on 1 thread, 66.3 on 6, 72.5 on 12. The six cores
are the limit and the second thread of a core adds 9%.

![Throughput against threads](../report/figures/s2_threads.png)

*Figure 4. −1 tests per second at 3,000 digits against threads (`special`, T13). Dashed: one test per core.*

### 5.3 Does a good multiplier k help? (T14)

Family mode, twins k·c²·4^e ± 1 of about 300 digits, c from 1 to 1,000,000, every survivor tested: the best
20-digit k of the table in [4] against five random squarefree 20-digit k, at three sieve depths.

| k | twin constant (odd primes) | twins found | predicted | tests per twin, sieve to 10^4 | at automatic depth | time per twin at automatic depth |
|---|---|---|---|---|---|---|
| table k | 19.59 | 171 | 153.3 | 1,690 | 412 | 0.05 s |
| random k1 | 0.22 | 3 | 1.7 | 1,092 | 543 | 0.07 s |
| random k2 | 0.22 | 4 | 1.7 | 833 | 418 | 0.05 s |
| random k3 | 5.27 | 37 | 41.3 | 2,108 | 553 | 0.07 s |
| random k4 | 4.43 | 34 | 34.6 | 1,932 | 508 | 0.07 s |
| random k5 | 1.30 | 15 | 10.1 | 1,287 | 396 | 0.05 s |

For the same range of c the table k gave 4.6 to 57 times the twins of the random k, as its constant predicts
(every count within |z| < 3). But at the automatic sieve depth every k cost about the same per twin, 0.05 to
0.07 s: the sieve removes a poor k's hopeless candidates cheaply. So a good k gives more twins per range of
candidates, not more twins per hour, and record mode does not use the table. This rests on one size and one
table k; it has not been repeated at larger sizes.

![Table k against random k](../report/figures/s2_table_k.png)

*Figure 5. T14. Left: twins found and predicted for the same range of c. Right: −1 tests per twin at each sieve
depth (log scale).*

### 5.4 Against two established programs at 5,000 to 20,000 digits (T27, T27b)

PRST 14.0 [8] and PFGW 4.1.9 [9], both built on the gwnum library, were run on the same PC and the same sieved
candidates as `kt`, one process per thread. They serve as yardsticks only: no result of this work comes from
them. All three programs gave the same verdict on every candidate in every run.

Before the own transform (T27, `fft`): on the whole PC at 10,000 digits, −1 side, `kt` made 8.79 tests/s, PRST
8.98 and PFGW 18.80, so PFGW was 2.14 times faster; on one thread PFGW was 2.6 times faster, more than the
predicted 1.3 to 2.2. By a rule fixed beforehand this result put the own transform ahead of the planned sieve
on the graphics card.

After it (T27b, `vfft` with the checked Fermat test; PFGW runs a Fermat test, PRST its default test, which is a
proof):

| digits | `kt`, one thread | PFGW, one thread | PRST, one thread | `kt`, whole PC | PFGW, whole PC | PRST, whole PC |
|---|---|---|---|---|---|---|
| 5,000 | 0.049 s | 0.039 s | 0.097 s | 84.0 /s | 97.0 /s | 39.4 /s |
| 10,000 | 0.207 s | 0.178 s | 0.412 s | 18.9 /s | 20.9 /s | 9.2 /s |
| 20,000 | 1.16 s | 0.75 s | 1.64 s | 2.95 /s | 5.18 /s | 2.35 /s |

At 10,000 digits the gap to PFGW on the whole PC went from 2.14 to 1.11. At 20,000 digits `kt` reaches 0.57 of
PFGW's rate. The other two programs test one number at a time; they do not sieve for twins, pair the two sides
or write certificates.

### 5.5 Above 20,000 digits: where the program stops being competitive (T39, T40, T43)

The twins on the Prime Pages' list have 71,298 to 388,342 digits [1]. `kt` was built and tuned at 5,000 to 10,000
digits, so one test (T39) measured it against PFGW on a ladder of sizes up to the largest known twin, with a
list of 8 sieved pairs per size, the known twin's K first where there is one, −1 side only, one copy of each
program and then 12 copies together. (`kt` tested all 8 pairs of a list, PFGW the first 8, 4, 2, 2 and 2 as the
sizes grow; at 388,342 digits both tested the known K only.) The test was planned as a ladder of whole-PC ratios. Its first two steps showed a
loss far larger than the plan had allowed for, and the plan was changed during the run; the change, the reason
and what it costs were written into `TESTS.md` before the changed part ran.

**One thread.** The lengths in `vfft`'s table are powers of two and three times powers of two, and at most 128
product coefficients may wrap around. So some sizes fill their transform length and others leave a quarter to a
third of it unused. The prediction written down first was that `kt` does best against PFGW at 144,654 digits,
which fills its length, and worse at 100,448 and 200,700 digits, which do not.

| digits | share of the length in use | `kt`, s per test | PFGW, s per test | `kt` speed / PFGW speed |
|---|---|---|---|---|
| 20,000 | 0.77 | 1.19 | 0.76 | 0.64 |
| 50,000 | 0.68 | 10.7 | 4.29 | 0.40 |
| 100,448 | 0.68 | 48.5 | 19.3 | 0.40 |
| 144,654 | 0.98 | 71.1 | 46.4 | 0.65 |
| 200,700 | 0.71 | 207 | 104 | 0.50 |
| 388,342 | no row in the table: `fft`, LLR | 1,185 | 356 | 0.30 |

(`kt`: seconds per number with 8 numbers in one thread, Fermat test with the Gerbicz check; at 388,342 digits one
number with the older `fft` chain.) The prediction holds on these one-thread figures: 0.65 at the size that
fills its length against 0.40 and 0.50 at its neighbours. This is a weaker reading than the one planned, which
was on the whole-PC ratios, and it was chosen during the run. Even with the length full `kt` is at 0.65 of PFGW,
so the unused length is a part of the gap and not all of it. At the size of the largest known twin `kt` has only
its older chain, at 0.30 of PFGW's speed (predicted 0.15 to 0.40). PFGW's own times were predicted for five sizes
and all five were met. The two programs gave the same verdict on every pair both tested, and the −1 sides of the
four known twins came out prime.

**The whole PC.**

| digits | `kt`, 1 copy | `kt`, 12 copies | PFGW, 1 copy | PFGW, 12 copies | `kt` / PFGW, 12 copies | predicted |
|---|---|---|---|---|---|---|
| 20,000 | 0.839 /s | 2.97 /s | 1.31 /s | 5.18 /s | 0.57 | 0.52 to 0.62 |
| 50,000 | 0.0935 /s | 0.0833 /s | 0.233 /s | 0.818 /s | 0.10 | 0.38 to 0.52 |
| 100,448 | 0.0206 /s | 0.0126 /s | 0.0519 /s | 0.145 /s | 0.09 | 0.35 to 0.50 |

At 20,000 digits twelve copies of `kt` make 3.5 times the rate of one. At 50,000 digits they make less than one
copy does alone (0.89 times), and at 100,448 digits 0.61 times: eleven more threads make the PC slower. PFGW gains
3.9, 3.5 and 2.8 times at the three sizes. Four predictions were made above 20,000 digits. The two that were measured were missed: the
ratios are about a quarter of the lowest values predicted. The other two were not measured: after these steps `kt` was no longer run
with 12 copies (the runs at 144,654 and 200,700 digits would have taken most of a day to measure the same loss
again); PFGW's 12
copies make 0.0797 and 0.0353 tests per second there, 3.7 times its one copy. During the whole-PC step at
100,448 digits a search of the disk ran on the same PC for about two minutes, so that step's figures are not
clean; the miss is far larger than such a disturbance.

**Why (T43).** The working guess was that the data of 8 numbers per thread, on 12 threads, no longer fits the
processor's cache at these sizes. T43 timed `vfft` at 50,000 digits with 2, 3, 4 and 6 copies, `vfft` with 4
numbers per thread, and the older `fft` chain (one number per thread) at 50,000 and 100,448 digits. Four
predictions were written down first.

| 50,000 digits | copies | tests/s, all copies | times its one copy |
|---|---|---|---|
| `vfft`, 8 numbers per thread | 1 | 0.0935 | 1 |
| | 2 | 0.170 | 1.81 |
| | 3 | 0.204 | 2.18 |
| | 4 | 0.237 | 2.54 |
| | 6 | 0.266 | 2.84 |
| | 12 | 0.0833 | 0.89 |
| `vfft`, 4 numbers per thread | 12 | 0.283 | 3.24 |
| `fft`, 1 number per thread | 12 | 0.260 | 3.76 |

(The rows with 1 and 12 copies of 8 numbers per thread are T39's, of the same day.) With 4 numbers per thread
twelve copies make 3.4 times the rate of the default, and the older chain, which is slower on one thread, makes
3.1 times. At 100,448 digits the older chain makes 0.0390 tests per second with 12 copies, against 0.0126 for the
default. One buffer of the square at 50,000 digits is 1.6 MB per thread with 8 numbers and 0.8 MB with 4. Six
threads of the first kind and twelve of the second need 9.4 MB, under the processor's 12 MB shared cache, and
both run at 0.27 to 0.28 tests per second; twelve threads of 8 numbers need 18.9 MB and run at 0.083. This
reading was made after the result. Of the four predictions two were met, among them the sharp one (the older
chain wins on the whole PC); one was missed in the good direction (4 numbers per thread were predicted to help
by at most 1.6 times); and one was half missed: the rate was predicted to be highest at 2 to 4 copies, and it
still rises to 6. By the sentence written beforehand, that outcome meant the cache guess was wrong, and it
blamed the two threads per core or the power limit instead. The run with 4 numbers per thread, on the same 12
threads at the same limit, speaks against that alternative, and the sizes of the data fit the cache reading
given above; but that reading is made after the fact, and the edge is not a clean one (each copy already slows
from 10.7 s to 22.4 s per test between 1 and 6 copies).

**8 lanes against 4 in hunts (T40).** In hunts on 12 threads, 8 lanes are faster than 4 by 5 to 9% at 5,000
digits and by 3 to 5% at 10,000; at 20,000 digits 4 lanes are faster by 9 to 10% (two rounds each; the
prediction was 8 lanes faster by 15 to 45% at all three sizes). On one thread 8 lanes are still 5% faster at
20,000 digits. So the effect of T43 is already present at 20,000 digits; where between 10,000 and 20,000 the
two cross was not measured.

**What a user can do today.** `KT_SIMD=avx2` (4 numbers per thread) at 50,000 digits, or `--reduce fft` at
100,448 digits, gives the rates above: 0.35 and 0.27 of PFGW's whole-PC rate in place of 0.10 and 0.09. The
program does not choose these by itself; a rule that does, from the size and the cache, is the first item of
Section 7.2.

**The known twins.** The last part of T39 proved three known twins again with `kt` (`--reduce vfft`, no
fallback) and wrote their certificates: 15898321815·2^333645 ± 1 (100,448 digits), 152748736824915·2^480480 ± 1
(144,654 digits) and 3756801695685·2^666669 ± 1 (200,700 digits). The separate checker confirmed all three. The
three proofs ran at once on a PC that was also used for other work, so their times are not speed figures: 52
minutes, 1.6 hours and 3.3 hours with `kt`'s own re-check of each certificate, and 0.5, 1.1 and 2.1 hours for
the separate checker. They do show that a proof with its checks takes hours at these sizes, most of it exact
arithmetic with GMP.

**What this means.** Up to 20,000 digits `kt` holds 0.57 to 0.90 of PFGW's whole-PC rate while doing the whole
work of a twin search. Above that it is not the program to use today: with its default settings PFGW on the
whole PC makes about ten times the tests that `kt` makes, and with the settings above about three to four
times. The
largest twin `kt` has found has 10,000 digits. Section 7.2 gives the order of the work that follows from this.

### 5.6 A fault found by a test that failed at random

The test `resume_tests_each_survivor_once` failed twice without a pattern. The cause: the JSON library read
floating-point numbers back exactly only with its `float_roundtrip` feature; without it 11% of timing-like values
came back one unit in the last place off, so a record could differ from itself after being written and read. The
feature is on now, with a test that failed before and passes after. An earlier failure of the same test, with a
lock file, is a different symptom and remains unexplained.

### 5.7 An independent review of version 2's code

One fresh reviewer (an AI model in its own session, with the test suites run again) read the own
transform, the hunt code and the checked chains in full on 7 Dec 2026. The Python scripts and the trial crate
were outside the review, and the timings were not run again. No critical finding; three changes, each with a test that failed first:

1. A residue wiped to zero satisfied the Gerbicz identity as 0 = 0, and a prime then came out as composite. A
   zero product now counts as a failed check.
2. Base-3 Fermat pseudoprimes of the form K·2^m − 1 exist (703 = 11·2^6 − 1). The LLR test decides, and a hunt
   counts those it meets: none among the 2,645 probable primes of T34 and T35.
3. A `vfft` hunt cannot be continued on a processor without AVX2 and FMA; it is now refused with the record left
   as it was.

### 5.8 Predictions that failed

No prediction about correctness has failed: every comparison with GMP or BPSW, every exactness test of a sieve
and every certificate check passed. One pass mark failed (T13, Section 5.2) and one was changed after a first
run (T15, Section 4.2). The numerical predictions that failed are nearly all about speed, and nearly all on the
optimistic side:

| test | predicted | measured |
|---|---|---|
| T10 family-mode sieve | about 10^7 primes/s per thread | 2.4·10^6 |
| T13 expected time per twin at 2,000 and 3,000 digits; sieve depths | 40 to 60 s, 3 to 5 min; 2^27, 2^30, 2^33, 2^34 | 76 s, 6.3 min, worked out from the measured depth, test time and rate (12 threads give 5.2 single threads, not 6 to 12); 2^26, 2^31, 2^33, 2^35 |
| T15 largest round-off error; squaring at 10,000 digits | 0.01 to 0.08; 13 to 18 µs | up to 0.094; 20.7 µs |
| T16 `fft` against `special` at 10,000 digits; at 1,000 digits | 2 to 2.5 times; 1 to 1.3 | 1.41 times; 0.72 |
| T17 step; ratio | 12 to 15 µs; 2.3 to 2.9 | 15.1 µs; 2.29 |
| T18 rate at 3,000 digits; time per twin at 1,000 digits | 140 to 175 tests/s; 3 to 4 s | 128.6; 9.9 s (an unlucky run) |
| T19 reduction; step | at most 0.6 µs; 12.5 to 13.5 µs | 0.63; 13.76 |
| T20 one-thread cost of AVX2; clock effect; plain code on one thread and on 12 | 3 to 8%; 0 to 5 counter points; 15 to 30% and 10 to 25% slower | 8 to 17%; 4.2 to 8.0; 45 to 54% and 21 to 28% |
| T21 a size from which AVX2 wins | about 10,000 digits | none found |
| T22 rate of the 5,000-digit hunt (implied by the model; the registered predictions were met) | about 45 tests/s | 37.0 |
| T27 gwnum against `kt`, one thread | 1.3 to 2.2 times faster | 2.6 times |
| T28 clock under load | 5 to 20% below the light-load clock | about 36% below (2.74 against 4.26 GHz) |
| T29 step sum at 10,000 digits; share of the transforms at 5,000 and 20,000 digits | 13.5 to 14.2 µs; 50 to 60% | 14.24; 49.8% and 60.3% |
| T32 trial timings; ratio to rustfft | from operation counts; 2 to 3 | 1.2 to 1.4 times slower; 1.93 |
| T31 checked against plain order; cost of spot checks | 1 to 5% faster; 5 to 7% | level; about 3% |
| T27b whole PC against PFGW at 5,000 digits; at 20,000 digits | 0.87 to 1.00; 3.0 to 3.6 tests/s, 0.62 to 0.75 | 0.866; 2.95, 0.57 |
| T34 time per twin at 1,000, 2,000, 5,000 digits; rate in the 5,000-digit hunt; depth at 1,000 digits | 2 to 3 s, 23 to 29 s, 12 to 13 min; 82 to 88 tests/s; 2^30 | 3.3 s, 34.7 s, 14.3 min; 81.4; 2^29 |
| T39 whole PC against PFGW at 50,000 digits; at 100,448 digits | 0.38 to 0.52; 0.35 to 0.50 | 0.10; 0.09 (Section 5.5) |
| T40 8 lanes against 4 on 12 threads at 5,000, 10,000 and 20,000 digits | 8 lanes faster by 15 to 45% at all three | faster by 5 to 9% and 3 to 5%; at 20,000 digits 4 lanes faster by 9 to 10% |
| T43 copies with the highest rate at 50,000 digits; 12 copies with 4 lanes against 8 | 2 to 4; 0.9 to 1.6 times | 6, the most that were run below 12; 3.4 times (a miss on the good side) |
| T45 best batch at 50,000 and 100,448 digits; carries and fold against the transforms at 10,000 digits | near 64 and 32; more than the transforms | 128 and 64; a quarter of the transforms |
| T46 the trial program at 481,122 bits | about 8.5 µs per squaring | 10.2 µs |

T35, the 10,000-digit hunt, met every prediction made for it.

### 5.9 A trial on the graphics card (T45), and a yardstick for a second form (T46)

`kt` does not use the graphics card. Two measurements of 8 December 2026 say what could be done there. Both
were made beside the program and are not parts of it.

**The trial (T45).** A small separate program (`generator/kt-gpu-spike`, OpenCL kernels called from Rust) runs
the loop of modular squarings for a batch of numbers K·2^m − 1 of the same m on the card. The arithmetic is
exact: each square is a zero-padded transform modulo two 31-bit primes, rebuilt from the two results, then
folded with the reduction of Section 4.4, with a second short Montgomery step in place of the division by K.
Nothing moves between card and host per squaring. The rule was fixed before any code existed: go on to build a
card path into `kt` if the loop makes at least twice the whole-processor yardstick at both 50,000 and 100,448
digits; stop if it makes less than the yardstick at either. Before each timing, 1,000 squarings of four numbers
(among them K near 2^47, and a start value with every low digit at its largest) and one product were compared
with GMP bit for bit, and so were the residues after each timed run. All 15 settings passed.

| digits | best batch | µs per squaring per number | tests/s | yardstick, whole processor | ratio | card |
|---|---|---|---|---|---|---|
| 10,000 | 512 | 0.389 | 77.4 | 18.9 (`kt`) | 4.1 | 198 W |
| 50,000 | 128 | 1.70 | 3.54 | 0.818 (PFGW) | 4.3 | 197 W |
| 100,448 | 64 | 3.46 | 0.866 | 0.145 (PFGW) | 6.0 | 200 W |

(Median of three rounds of 2,000 squarings. Tests/s is 1 / (µs × m): the Gerbicz check and the start of the
chain are left out; the product the check needs takes about 1.45 times a squaring.) By the rule the result is
go. The three predicted ranges of speed were met; two smaller predictions were missed (Section 5.8). By its own
sensor the card does 1.3 to 2.0 times the processor's work per joule at these sizes, counting only the card's
and the processor's own draw. In the registered run a 12-second timing, added for the power reading, came out
up to 32% slower than the rounds at some settings. A diagnostic and two exact repeats the same evening all gave
the rounds' figure, in the 12-second run as well; what disturbed the registered half hour was not identified.
The trial does not show a whole test on the card, a hunt, or the rate with the processor working beside it.

**A yardstick for a second form (T46).** Eleven of the twenty largest known twins [1] have the form
b^(2^n) − b^(2^(n−1)) ± 1. Their finders name the programs Cyclo and PRST; a public version of Cyclo, in
Y. Gallot's `ctwin` [11], tests the +1 member on a graphics card. Built unchanged from its source, it was run on the same card as a yardstick, as PFGW and PRST
are for the first form, and the trial program was run beside it at the same sizes in bits.

| size | program | tests/s |
|---|---|---|
| n = 13, 240,561 bits (72,417 digits) | Cyclo, +1 member, 64 values of b at once | 3.0 |
| the same bits, K·2^m − 1 | trial program, squaring loop only | 1.21 |
| n = 14, 481,122 bits | Cyclo, +1 member | 0.94 |
| the same bits, K·2^m − 1 | trial program, squaring loop only | 0.204 |

The prediction written first was that a test of the second form is at least twice as fast as the trial's loop
at the same size. It is 2.5 times as fast at n = 13 and 4.6 times at n = 14. The second figure overstates the
gain: the trial's layout at that length was not tuned, and with plain scaling from the smaller size it would be
about 3.1. Per word and prime the two programs cost the same on this card, 55 and 53 picoseconds; the second
form needs 2.7 times fewer of them, because its transform has no zero half and no unused part of its length. Cyclo reported the +1 member of a
known twin (b = 691595760, n = 13 [1]) as a probable prime and agreed with PFGW on three further values; PFGW
reported both members of that twin as probable primes, at 18.3 s each on one thread. Three details of the run
were not as registered and are listed in `TESTS.md`. Cyclo tests one member only; the −1 member, the proofs and
a search were not part of this measurement.

### 5.10 Since the twin search: twenty kinds of prime, their proofs, the graphics card and the sieves (T56, T57)

Sections 1 to 5.9 describe the twin search as it stood on 8 December 2026. From 10 to 12 December 2026 the program
went through versions 0.3.0 to 0.7.0 (`CHANGELOG.md`). This section says what exists now, which recorded tests cover
it, and what is not measured. It adds to the sections above and changes none of their results. The statement in
Section 1 that `kt` does not use the graphics card holds for 8 December only: the card now runs the tests of the
K·2^m ± 1 hunts as well (`LOG.md`, T52 to T55), and tests of the powers of a base, below. This paper does not report
T47 to T55.

**Twenty kinds in four families** (`kt kinds`). Each kind sieves a range, tests the survivors and proves every find.

| Family | Kinds | The numbers |
|---|---|---|
| K·2^m ± 1 (nine, 0.3.0) | `twin`, `riesel`, `proth`, `sophie`, `cunningham2`, `twin-sophie`, `chain3`, `chain3-2`, `bitwin` | K·2^m − 1 and K·2^m + 1, alone or in tuples (pairs, chains) |
| Powers of a base b (four, 0.4.0) | `gfermat`, `cyclo-plus`, `cyclo-minus`, `cyclo` | b^(2^n) + 1; b^(2^n) − b^(2^(n−1)) + 1; b^(2^n) − b^(2^(n−1)) − 1; the last two together as a twin |
| Sums of a few powers of 2 or 3 (three, 0.4.0) | `roof`, `gm-norm`, `em-norm` | 2^(2m) − k·2^m + 1; the norms of (1 + i)^p − 1 and of (1 − ω)^p − 1, p prime |
| Spirals (four, 0.5.0) | `gspiral`, `gspiral-mirror`, `gmult`, `espiral` | \|z^L − i\|², \|z^L + i\|², \|(1 + i)^j·z^L − i\|², Norm(z^L + ω), with z = a + b·i or a + b·ω |

(i is the square root of −1; ω is a cube root of 1 other than 1.)

**Proofs and certificates.** Every find is proved, and gets a certificate. The first family keeps the proofs of
Section 2.2. For the powers of a base, N − 1 proofs (Pocklington) and, for the −1 number, N + 1 proofs (Morrison).
`roof`, `gm-norm` and `em-norm` have a test that is itself the proof. The spiral numbers have no N ± 1 proof; each
probable prime is proved by a point of large known order on an elliptic curve with complex multiplication (the
Goldwasser–Kilian criterion, `research/spiral_cm_proof.md`). On a few lines of the grid this proof cannot be made;
a probable prime there is recorded and counted as "not proved", gets no certificate and is not a find. There are
five certificate formats, and the separate checker `software/recheck_cert.py` reads all five with code of its own.

**What T56 and T57 measured.** Both are correctness tests, all short, and no time in them is used as a result.

- T56 (10 December 2026, the development code released as 0.3.0 (it still called itself 0.2.0)) took the nine kinds
of the first family, on the processor and on the card. All
  8 predictions held. The 54 finds (102 members) were all proved, their certificates accepted by the separate
  checker, and each member proved again by PFGW. `kt` called 14 known primes prime (among them 2^19937 − 1) and
  proved three known twins of 18,075 to 24,099 digits with certificates. A hunt that crossed three windows of K found
  what a count over every K found in the two windows it tested to their end. The card ran
  hunts of five of the kinds at 5,000 digits and gave equal records to the processor for the triples and `bitwin`.
- T57 (11 December 2026, `kt` 0.4.0, processor only) took the eleven kinds added since: 24 hunts over given
  ranges, each used up. 7 of 8 predictions held. The 201 finds (212 members) were all proved, and every certificate
  was accepted by `kt recheck` and by the separate checker. Every member of the base kinds, `roof`, `gm-norm` and
  `em-norm` was proved again by PFGW. In all 16 ranges the finds, with the spiral kinds' "not proved" numbers,
  equalled the count of every candidate made with gmpy2. `gm-norm` found the 26 published p, `em-norm` 21 p below
  11,000. "Not proved" was exactly the numbers on the lines the coverage rule names. The fast checked chain gave the
  same records as GMP in four pairs of hunts, with no failed Gerbicz check. `kt prove` proved 62 primes (60 from
  published lists; the largest of 36,725 digits) and refused or rejected what it should, except one number it should
  have refused (below).
- **The 63 spiral finds of T57 have no independent prover on this PC.** PFGW has no proof that applies to them. They
  were confirmed as probable primes by PFGW and by gmpy2, and their certificates by the two checkers. They are not
  confirmed by a second proof program.
- **The prediction that failed (T57, number 7):** `kt prove --kind gfermat --b 3` was not refused; it answered "not
  a prime". T57 also found oddities in exit codes, in the digits shown for some hunts, in the estimate of tests per
  prime for `gm-norm` and `em-norm` (about 4.5 and 5.6 times too high) and in help texts. All but one field name were
  mended in
  version 0.5.0 (`CHANGELOG.md`; `LOG.md`, 11 December). T57 was not run again after the repair.
- **Own mistakes in the plan of T57:** PFGW's N − 1 and N + 1 proofs needed the large prime factors of b,
  b − 1 and b + 1 as helper factors, and the first pass left 6 finds at "probable prime". The run was repeated with them for the 83 finds of the base kinds,
  and all 94 members were proved.
- The sizes are small: the hunts of T57 span 2 to 5,248 digits, and one proof is of 36,725 digits.

**The card for the powers of a base (version 0.6.0).** With `--device gpu`, a hunt of `gfermat`, `cyclo-plus` or
`cyclo` runs the Fermat tests of its first number on the card, several numbers at once, at levels n = 11 to 23 and
for every b below 2^31 (a few of the smallest b go to the processor). The numbers are held as digits in base b. The
arithmetic is exact: a transform modulo two primes where a bound proved for each n (n up to 19) allows it; modulo
three primes for larger b at n up to 19 and for every b at n = 20 to 23. The bounds are proofs by integer arithmetic,
not measurements
(`research/stage2_novel_ideas.md`). Every test runs under the same Gerbicz check as the processor's, and a number
whose check fails goes to the processor. The proofs and the certificates are unchanged. Before a hunt the card's
test is compared with GMP at the hunt's n and b.

What is checked and what is not:

- Whole tests on the card have been compared with GMP only up to n = 16.
- Above n = 16 only short pieces have been compared: the first steps of tests, and the hardest starting values at
  every n up to 23. A whole test at n = 20 was started and stopped unfinished. **No whole test above n = 16 has
  finished.**
- The sizes of the largest known primes of these forms (n = 21, read from the Prime Pages on 11 December 2026) fall
  inside the card's range on paper; nothing was run on them here.
- **No recorded test has timed the card on these kinds.** Short trials were made while building, on a PC shared with
  other work. Their speeds are not reported here as results. Nor has a recorded test compared the card with the
  processor for them.

**The card for the −1 cyclotomic number (version 0.7.0).** With `--device gpu`, a hunt of `cyclo-minus` runs the
Fermat tests of b^(2^n) − b^(2^(n−1)) − 1 on the card, and a hunt of `cyclo` runs both of its numbers there (the −1
number of each b whose +1 number is proved prime), at n = 11 to 23 and b below 2^31; b = 3 at every n, b = 4 from
n = 19 and b = 5 at n = 23 go to the processor. Modulo this number b^(2^n) equals b^(2^(n−1)) + 1, so the square is
folded with additions only. Two primes are used up to a proved limit per n (49,009,372 at n = 11 down to 3,063,074
at n = 19), three primes above it and from n = 20. The bound is a proof by integer arithmetic
(`research/stage2_novel_ideas.md`); the fold, the bound and the limits were recomputed in a separate review of the
code. Whole tests of this number on the card have been compared with GMP at n = 11 to 13 only; above that, chains
of steps up to n = 20 and the hardest starting values. **No recorded test has timed it.**

**A general test on the card (in the code of version 0.7.0, used by no hunt).** For the kinds that are not powers
of one base, the code now holds an exact test of any odd number on the card: Montgomery multiplication on the
three-prime transform, under the Gerbicz check, for the Fermat test and for the powers the sparse kinds' proofs
need. Its bound is a proof by integer arithmetic (`research/card_all_kinds_design.md`). It has been compared with
GMP in whole tests up to 13,395 digits and in the first steps of tests at about 100,000 and 1,000,000 digits, and a
separate review of the code found no fault. No hunt or command uses it yet, and no recorded test has timed it.

**The sieves (version 0.6.0).** The sieves of the eleven kinds added in 0.4.0 and 0.5.0 were rebuilt in two batches
(`research/sieve_techniques.md`, sections 5 and 6). The aim was the same candidates in less work and at greater depth.

- Only the primes that can divide the numbers are generated for `gfermat`, `cyclo-plus` and three of the spiral kinds
  (p = 1 mod 2^(n+1), 3·2^n, 4L or 6L).
- Roots and classes are found with Montgomery arithmetic, without building and sorting a list. For `gm-norm` and
  `em-norm` one power is made per trial factor in place of two, and trial factors with a small prime factor are
  skipped. `gmult` finds its classes from one root of each equation.
- Every kind of these families sieves to 2^62 in bounded memory (about 150 MB shared by the threads and 8 MB for
  each thread at 2^62). The spiral kinds stopped at 2^40 before.
- Numbers with an algebraic factor are removed before the sieve: `gfermat` with b a perfect odd power, `cyclo-plus`
  and `cyclo` with b = c^k and k prime to 6, `roof` with k = c² + 2 (m even) or k = 2d² − 2 (m odd). These are
  always composite.
- Square-root and root-of-unity searches can no longer loop forever on a composite modulus; they answer "no root".

The new sieves were checked, not timed. Each was compared bit for bit with the old routine, kept for the purpose, on
many levels, windows and depths; stages above 2^40 were compared with trial division by GMP or by the ring arithmetic;
and each deliberate break of the code made a test fail. Two faults came to light that way: a test compared the
progression generator with itself (it now compares it with every prime filtered by p mod m = 1), and the
square-root searches looped forever on a composite modulus (now bounded). The sieves keep exactly the candidates the old ones kept,
apart from the numbers with an algebraic factor. **How much faster they are is not measured in a recorded test.**

**Not done, not measured.**

- The card's tests of the sparse and spiral kinds (development version, 12 Dec 2026: paths made for their forms,
  and a general engine for the rest; `research/card_all_kinds_design.md`) have been compared with GMP in short
  tests only. No recorded test has timed them or run a hunt with them.
- The speed of the eleven kinds added since T56 on the processor has not been timed in a recorded test.
- The cost of the spiral proof has not been measured in a recorded test. There is no checked rule for how often the
spiral numbers are prime, and `kt estimate` gives none for them.
- Larger sizes are untested: the eleven kinds were run in hunts only to a few thousand digits (T57).
- b of 2^31 and more is not taken by the card.

---

## 6. Results

### 6.1 Three proven twin pairs of exactly 10,000 digits (T35)

`kt hunt record --digits 10000 --exact-digits --twins 3 --minutes 1380 --seed 10 --tag v2_10000` (12 threads,
`vfft`, checked order), started 7 Dec 2026, 23:37 UTC.

| K | m | digits | −1 test no. | found after | LLR x | Proth a |
|---|---|---|---|---|---|---|
| 800339819235 | 33,178 | 10,000 | 10,543 | 22 min | 5 | 19 |
| 801070835235 | 33,178 | 10,000 | 325,704 | 5.21 h | 5 | 7 |
| 800137685877 | 33,178 | 10,000 | 531,061 | 8.33 h | 3 | 11 |

Each pair K·2^33178 ± 1 is proven (LLR and Proth), and each certificate
(`results/stage2/certs/v2_10000_<K>_33178.cert`) was re-checked by the separate checker.

The run: 10^9 odd K of 40 bits sieved to 2^40 in 744 s; 531,062 −1 tests in 29,237 s, 18.16 per second; total
29,986 s (8.33 h). The model expects 217,396 tests per twin at this depth, that is 3.32 h per twin at the
measured rate; the three twins came after 0.81 of the expected tests. −1 primes 1,159 against 1,139.0 expected
(z = +0.59). 531,062 Gerbicz checks, none failed; no fallback; largest round-off error 0.106 (fallback line
0.25); no Fermat pseudoprime among 1,159 probable primes. Every prediction written down before the run was met.

### 6.2 Three proven twin pairs of 5,000 digits (T22, first release)

`kt hunt record --digits 5000 --twins 3 --minutes 150 --seed 4 --reduce auto --tag final_5000` (12 threads, `fft`,
plain order): 1037982114183·2^16568 ± 1, 1039605699423·2^16568 ± 1 and 1038364958103·2^16568 ± 1, found after
16.2, 52.0 and 71.2 minutes. Depth 2^39; 143,547 −1 tests at 37.0 per second; 569 −1 primes against 600.4
expected (z = −1.28); 1,432 spot checks and 566 re-checks of +1 composites, no disagreement; no fallback.

![The 5,000-digit hunt: twins found against tests done](../report/figures/paper_final_5000.png)

*Figure 6. T22: proven twins found against −1 tests done, with the model's expected count (dashed) and an
approximate 90% range (shaded).*

With `vfft` and the checked order the same size took 14.3 minutes per twin in T34 (Section 5.2), against 23.7 in
T22.

### 6.3 All proven twins

| digits | proven pairs | where |
|---|---|---|
| 10,000 | 3 | T35, `results/stage2/v2_10000.json` |
| 5,000 | 5 (3 in T22, 3 in T34, one of them found by both) | `final_5000.json`, `t34_*.json` |
| 3,000 | 6 | T13, T18, T34 |
| 2,000 | 6 | T13, T18, T34 |
| 1,000 | 11 (one found by two hunts of T13) | T13, T18, T34 |
| about 300 | 10 in record mode (T13) and 264 in family mode (T14) | `results/stage2/` |

Every pair has a certificate in `results/stage2/certs/` (835 files; the 264 family-mode pairs were each found
at three sieve depths), and every certificate has been re-checked by `software/recheck_cert.py`. Rate runs that
stop after a fixed number of tests (T20, T21, T31, T33) proved no pair.

### 6.4 Time per twin on the whole PC, as measured

| digits | arithmetic | hunt | twins | wall time per twin |
|---|---|---|---|---|
| 1,000 | `special` / `fft` / `vfft` | T13 / T18 / T34 | 3 / 3 / 3 | 9.2 s / 9.9 s / 3.3 s |
| 2,000 | `special` / `fft` / `vfft` | T13 / T18 / T34 | 1 / 2 / 3 | 76 s / 35 s / 35 s |
| 3,000 | `special` / `fft` / `vfft` | T13 / T18 / T34 | 1 / 2 / 3 | 23.9 min / 2.1 min / 56 s |
| 5,000 | `fft` / `vfft` | T22 / T34 | 3 / 3 | 23.7 min / 14.3 min |
| 10,000 | `vfft` | T35 | 3 | 2.78 h (3.32 h expected) |

Runs of one to three twins scatter widely by chance (the number of tests to the third twin lies between about
0.27 and 2.1 times its expected value in 90% of runs), so single entries are not a fair comparison of the kinds
of arithmetic; the rates of Section 4 are.

---

## 7. Limits of this work, and what comes next

### 7.1 Limits

- **One PC.** Every speed in this paper was measured on one processor model at one power limit (65 W). Under
  load the clock falls to about 2.7 GHz (T28), and the comparison of 8 lanes with 4 depends on that. On a
  processor with two 512-bit units, more cores or a higher power limit the ratios may differ; nothing here
  measures that.
- **Sizes.** Twins were found up to 10,000 digits; three known twins of 100,448 to 200,700 digits were proved
  again (Section 5.5). The model of tests per twin (Section 2.4) was checked from 1,000 to 10,000 digits (T13,
  T18, T34, T35) and not above. Above about 20,000 digits the whole-PC rate of the fastest arithmetic falls off
  with the default settings (Section 5.5), and above about 281,000 digits its table of lengths ends.
- **The card trial** (Section 5.9) times a squaring loop on one card model. It is not a test, it has no error
  check built in, and its figures leave out everything a hunt does around the squarings. Section 5.10 says what
  has been built on the card since.
- **The twenty kinds** (Section 5.10). T56 and T57 are correctness tests and all short; T57 ran the eleven newer
  kinds on the processor only, to 5,248 digits in hunts and 36,725 in one proof. No recorded test has timed these
  kinds, the card's test for the powers of a base, or the new sieves. Whole tests on the card are compared with GMP
  up to n = 16 only (n = 13 for the −1 number); no whole test above n = 16 has finished. The 63 spiral finds of T57 have no independent proof
  program on this PC: they are confirmed as probable primes by PFGW and gmpy2, and their certificates by the two
  checkers. The spiral numbers have no checked rule for how often they are prime. The card's tests of
  the sparse and spiral kinds (development version) are compared with GMP in short tests only and are not timed.
- **The model is a working assumption.** That a sieved candidate is prime with the probability the
  Bateman–Horn heuristic gives is not proven. The counts agree with it (pooled z = +0.02 for −1 primes in T34),
  which supports it at these sizes and does not prove it.
- **The proofs rest on GMP.** Every "prime" comes from an LLR or Proth chain done with GMP's integer
  arithmetic, and the separate checker, which shares no code with `kt`, also uses GMP (through gmpy2; from 0.8.0 it can also check without GMP, `--no-gmp`). A fault
  in GMP's multiplication that hit both the same way would not be seen. No other proof program was used to
  confirm the twins; PFGW and PRST were used for speed and for verdicts on candidates only (Section 5.4).
- **The comparison with PFGW and PRST** is on one PC with each program's default settings, one process per
  thread. Neither was tuned, and neither does what `kt` does around the test (sieve for twins, pair the sides,
  write certificates).
- **A good k** (Section 5.3) was compared with random k at one size and with one table k.
- **Review.** The code was reviewed once by an AI model in a separate session (Section 5.7), and the card code
  added in 0.7.0 in two more such sessions (Section 5.10). No person other
  than the author has reviewed the program or this paper. The review left two points open: a NaN in a transform
  could slip past the round-off maximum (a hardware fault only; the reviewer expects the checked order to catch
  its result, which is not tested), and in the plain order the count of −1 primes is not confirmed with GMP
  (twins always are).
- **Linux.** The program is built and its Rust tests run on Linux at every change, by the repository's automatic
  build. No hunt was timed there.
- **One unexplained failure.** An early failure of the test `resume_tests_each_survivor_once` with a lock file
  (Section 5.6) has not been reproduced or explained.

### 7.2 What comes next

Version 2 is not finished. The list below was written on 8 December 2026, when none of it was built; the order is
the planned order, and each item will be measured against a prediction written down first
(`research/stage2_novel_ideas.md` has the list with the expected gains). By 11 December 2026 items 1, 2, 3, 4 and 7
are built at least in part; this paper reports only on 2 and 3 (card tests for the K·2^m ± 1 hunts and, in 0.6.0 and 0.7.0, for
the powers of a base; the second mode as the kinds
`cyclo-plus`, `cyclo-minus` and `cyclo`, Section 5.10), and the program has a window (`kt gui`) and an installer.
This paper does not report on items 1 and 4 to 7.

1. **A rule for the whole PC at larger sizes** (Section 5.5): the number of lanes, the number of threads and
   the chain chosen from the transform length and the size of the cache, so that the gain measured in T43 and
   T40 comes without a setting. Then a longer table of lengths, so that sizes above 281,000 digits, to 500,000
   and beyond, have the fast path at all, and a better choice of length for sizes that just miss a shorter one.
2. **The tests on the graphics card** (Section 5.9): the Fermat test with the Gerbicz check on the card and the
   proofs on the processor, behind one interface with the processor path, so that every kind of search also
   runs without a card. The rule of T45 said go; the design is written first, and each part gets its own
   registered test.
3. **A second mode for twins b^(2^n) − b^(2^(n−1)) ± 1** (decided by the author on 8 December 2026), after the
   card path, with a processor and a card back end. Its bar on this card is Cyclo's rate (Section 5.9).
4. **A hunt that goes on in the next range of K by itself,** and that says at its start how many twins its pool
   is expected to hold. A hunt sieves at most 10^9 odd K, which at 10,000 digits holds about five twins and at
   20,000 about one.
5. **A file of the single primes a hunt meets.** A hunt proves many primes K·2^m − 1 whose +1 side is composite
   and today keeps only their count.
6. **Export of the sieved candidates** in a list format that other test programs read, so that a user can sieve
   with `kt` and test, or check `kt`'s verdicts, with a program of their choice.
7. **A graphical front end** (a page served by `kt`; the design is written), and **ready-made downloads** for
   Windows and Linux, so that nobody has to build the program to use it.

A sieve on the graphics card remains an estimate: the model of T34 gives 1.24 to 1.35 times at 10,000 digits at
an estimated sieve rate, and nothing of it is measured. An installable version and searches for other kinds of
primes were for after all of the above; both now exist (Section 5.10), ahead of that order.

What comes next for the new kinds, in the order of `research/card_all_kinds_design.md` (parts already built are
noted):

8. **The card for the other kinds:** `roof`, `gm-norm`, `em-norm` and the spiral kinds. Built in the development
   version (0.8.0, not released and not timed in a recorded test): the general test in hunts, the faster paths of
   the design for the sparse kinds and three spiral kinds, and a short measured trial on each machine that chooses
   between the card and the processor. `cyclo-minus` and the −1 number of `cyclo` were done in 0.7.0. T58 to T60
   are registered for the timings.
9. **Recorded tests that are missing:** the speed of the eleven kinds; the card's test for the powers of a base,
   against the processor and with a whole test above n = 16 (above n = 13 for the −1 number); the new sieves; the cost of the spiral proof; and a
   check of a rule for how often the spiral numbers are prime.
10. **A second proof program for the spiral finds,** and the kinds at larger sizes.

---

## 8. Reproducibility

**Build.** Rust 1.89 or newer with the GNU toolchain, GMP through the `rug` crate; on Windows the MSYS2 tools
named in `README.md`. The repository's automatic build compiles the program and runs the Rust tests on Windows
and on Linux at every change of the program.

```
cd generator
cargo build --release
cargo test -p kt-core                         # the fast tests
cargo test -p kt-core --release -- --ignored  # the slow tests and the measurements
cargo test -p kt-cli
```

**The hunts.**

```
kt hunt record --digits 10000 --exact-digits --twins 3 --minutes 1380 --seed 10 --tag v2_10000   # T35
kt hunt record --digits 5000 --twins 3 --minutes 150 --seed 4 --reduce auto --tag final_5000     # T22
kt hunt record --digits 3000 --exact-digits --twins 3 --minutes 30 --seed 7 --tag t34_3000       # T34, one size
kt hunt family --k 28223278691360029662 --digits 300 --c-lo 1 --c-hi 1000001 --depth auto \
   --max-tests 1000000000 --seed 14 --tag t14_k0_auto                                            # T14, one of 18
kt time --digits 10000 --reduce fft
kt test --k 800339819235 --m 33178
```

A hunt's seed fixes its window of K and the order of its tests, so the same seed and settings test the same
candidates in the same order; times will differ. Where a run was started by a script, the script is in `logs/` beside the output
(`cal_t13.sh`, `cal_t14.sh`, `c2_t18.sh`, `c2_t20.sh`, `c2_t21.sh`, `t31.ps1`, `t33.ps1`, `t34.sh`, `t39.sh`,
`t39b.sh`, `t40.sh`, `t43.sh`, `t45.sh`; T46's runs were started by hand and their outputs are put together in
`logs/t46.log`), and the scripts that turn records into the tables are in `software/`. Single hunts such as T22 and T35 were
started by the commands above. The
comparisons with PRST and PFGW need those programs; the scripts take their places from the environment variables
`KT_PRST` and `KT_PFGW`.

**Re-checking the twins.** With Python and gmpy2, and nothing from the program:

```
python software/recheck_cert.py results/stage2/certs/v2_10000_800339819235_33178.cert
ls results/stage2/certs/*.cert | xargs -n 100 python software/recheck_cert.py
```

Each file prints `OK <file>` or `FAIL <file>: <reason>`.

**Records.** `TESTS.md` (each test with its prediction and its result), `LOG.md` (dated findings, including
mistakes and their corrections), `results/stage2/*.json` (one record per hunt), `results/stage2/calibration*.md`
(the calibration tables), `results/stage2/checks/` (the BPSW comparisons), `logs/` (the output of every run),
`research/` (notes on prior work and on ideas, each with how far its source was read).

---

## 9. References

How far each source was read is recorded in `research/prior_work.md`, `research/stage2_prior_work.md` and
`research/stage2_speedups.md`. Where only a search summary was seen, it is said here.

1. The Prime Pages, The Top Twenty: Twin Primes, https://t5k.org/top20/page.php?id=1 (the table as read on
   8 Dec 2026).
2. Proth's theorem and the Lucas–Lehmer–Riesel test: as stated in [5] and in the Wikipedia articles of those
   names; the original papers were not read.
3. J. Brillhart, D. H. Lehmer, J. L. Selfridge, New primality criteria and factorizations of 2^m ± 1, Math. Comp.
   29 (1975) (background on N − 1 and N + 1 proofs; not read).
4. The companion repository and paper on the multipliers k: The best multipliers k for twin primes of the form
   kn² − 1 and kn² + 1, https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2.
5. Ö. Küçüksakallı, J. Integer Seq. 21 (2018), article 18.6.2, Theorem 4 (the start value of the LLR test, after
   Rödseth 1994).
6. R. Gerbicz's error check for chains of modular squarings, proposed on the MersenneForum in 2017 and used by
   LLR2 and PRST (seen in a search summary and in PRST's release notes; no original text was read).
7. The Bateman–Horn conjecture: heuristics, history and applications, arXiv:1807.08899 (a survey;
   `research/prior_work.md` says how far it was read); First Hardy–Littlewood conjecture, Wikipedia.
8. P. Atnashev, PRST, https://github.com/patnashev/prst (version 14.0 was run).
9. PFGW (PrimeForm/GW), version 4.1.9, built on G. Woltman's gwnum library (was run; no documentation beyond
   its own help text was read).
10. C. Percival, Rapid multiplication modulo the sum and difference of highly composite numbers, Math. Comp. 72
    (2003) 387–395; R. Crandall and B. Fagin, Math. Comp. 62 (1994) 305–324 (background on transforms for
    numbers of this form; Percival's paper was read, Crandall and Fagin's was not).
11. Y. Gallot, ctwin, https://github.com/galloty/ctwin (MIT licence; the program Cyclo of commit 6960510 was
    built and run; its source was read in part, see `research/stage2_speedups.md` Section 12).

Software used: GMP through the Rust crate `rug`; rustfft 6 (in the `fft` path); gmpy2 (in the certificate
checker); matplotlib (figures).
