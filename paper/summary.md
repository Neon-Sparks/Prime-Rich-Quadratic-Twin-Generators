# Plain-language summary

*The full paper is [paper.md](paper.md). This page explains the work for a general reader.*

## What are twin primes?

A prime number can only be divided evenly by 1 and itself: 2, 3, 5, 7, 11, 13 and so on. Twin primes are two primes
that differ by 2, like 11 and 13, or 29 and 31. Nobody has proved that twin primes go on for ever, and finding large
ones is hard: a number of 10,000 digits has to pass a test of tens of thousands of steps, each of them a
multiplication of two 10,000-digit numbers, and only about one candidate pair in 200,000 that survive a first
filter turns out to be a twin.

## What the program does

`kt` looks for twin primes of one special shape: a smallish odd number K times a large power of 2, minus 1 and
plus 1. For this shape a number can be *proven* prime, not just found very likely to be prime. The program works
in three steps.

1. **Filter.** Throw out every candidate that has a small divisor. This is cheap and removes most of them.
2. **Test.** Test what is left, as fast as possible.
3. **Prove and certify.** For every twin found, run the two proof tests with slow, exact arithmetic, and write a
   small certificate file. A separate checking program, which shares nothing with `kt`, can verify the
   certificate.

## What is new in it

- **Eight at once.** A modern processor can do the same sum on 8 numbers in one go. A single test cannot use
  that well, because each step has to wait for the step before. But a search has thousands of candidates, so `kt`
  runs 8 tests side by side in every processor thread. That made the whole PC more than twice as fast as our
  earlier version.
- **A test that checks itself.** Fast arithmetic uses rounded numbers, and a rare rounding slip could make a
  prime look like a non-prime, so a twin would be lost without anyone noticing. `kt` uses a check (the Gerbicz
  check) that covers every step of its fast tests for about 2% extra time. In our trials it caught 1,000 of
  1,000 faults that we put in on purpose.

## What it found

Three twin prime pairs of exactly 10,000 digits in 8.3 hours on an ordinary desktop PC, and before that many
smaller ones. On average the program needs about 3.3 hours per 10,000-digit twin on this PC; with luck less, with
bad luck more.

## How it compares

Next to two well-known programs for testing such numbers, on the same PC and the same candidates, `kt` is close
to the faster one at 5,000 and 10,000 digits (87% and 90% of its speed) and about twice as fast as the other, whose standard test does more (it is a proof).

Above that `kt` falls behind: at 20,000 digits it reaches 57% of the faster program's speed. At 50,000 and 100,000 digits the faster of the two makes about ten times
as many tests as `kt` on the whole PC: when `kt` uses all the processor's threads at these sizes with its
standard settings, it gets slower instead of faster. We measured this on 8 December 2026 and found a cure the
same day: with four tests per thread in place of eight the program is 3.4 times faster at 50,000 digits, about
a third of the other program's speed. The likely reason is that eight tests side by side in each of twelve
threads need more fast memory than the processor has. A user has to set that by hand for now. The twenty largest known
twin primes have 71,298 to 388,342 digits, so for those sizes `kt` is not yet the tool to use.

To check that the program is right at large sizes, we had it prove three known twin primes of about 100,000,
145,000 and 200,000 digits again. It did, and the separate checking program confirmed all three.

## A first trial on the graphics card

The PC's graphics card can do the same multiplication on many numbers at once. In a trial beside the program we
ran the heart of the test there, with exact arithmetic and with its results checked against a trusted method.
At 50,000 and 100,000 digits it did the multiplications of 4 and 6 times as many tests per second as the faster
of the two other programs does on the whole processor. This is a timing trial, not yet a working part of `kt`; we had
written down beforehand how fast it had to be for us to build it in, and it was.

## Since then: twenty kinds of prime (11 December 2026)

The rest of this page is about the twin search as it stood on 8 December. Since then `kt` has grown. It now looks
for twenty kinds of prime in four families: numbers of the form K·2^m ± 1 (nine kinds, including twin primes),
powers of a base b (four kinds, such as b^(2^n) + 1), sums of a few powers of 2 or 3 (three kinds), and numbers
that come from a spiral of points on a grid (four kinds). Every prime it reports is proved, not just found very
likely to be prime, and gets a certificate that a separate checking program can verify. The spiral primes are
proved with an elliptic curve; on a few lines of the grid that proof cannot be made, and a prime found there is
listed as "not proved" and is not counted as a find.

Two short tests, T56 and T57, checked these kinds against known primes, against a count of every candidate in a
range, and against other programs. They found 54 and 201 finds (102 and 212 primes), every one proved and every
certificate accepted
by the checker. T57 missed one of its predictions, and found small faults in the program's messages, which were
mended. For 63 of the spiral primes no second proving program was available here: two other programs confirmed that
they are very likely prime, and the checker confirmed the certificates.

The graphics card can now test the powers of a base (from version 0.7.0 all four kinds, and both numbers of the
twin kind), with exact arithmetic and the same self-check as the processor. Whole tests were compared with a trusted method only up to level n = 16 (n = 13 for the −1 numbers); above that
only short pieces were, and no whole test above n = 16 has finished. The sieves that remove candidates were rebuilt
to reach deeper with less memory, and checked to keep the same candidates. We have not yet timed the card for
these kinds, the new sieves, or any of the new kinds in a recorded test, so we give no speeds. The card does not
yet run the seven other new kinds; an exact test for them is written and checked but not yet used. Hunts were run only at small sizes (a few thousand digits). Section 5.10 of the paper has the
details.

## How we kept ourselves honest

Before every test we wrote down what we expected and what would count as a pass, and afterwards what happened,
including the misses. Most of our speed forecasts were too optimistic, and the paper lists them. One test failed
its own pass mark and is reported as failed. No forecast about correctness has failed: every answer the program gave
was compared with slower, trusted methods wherever that was possible. The checks and a review did find faults
in the program along the way; each was fixed, and the paper describes them.

## What is not claimed

- That the program can find record twins. The largest known twin has 388,342 digits; the largest we found have
  10,000.
- That the estimate of how many tests a twin needs is proven. It is a standard working assumption, and our counts
  agree with it.
- That the program is finished. This is the state of the work on 8 December 2026.
