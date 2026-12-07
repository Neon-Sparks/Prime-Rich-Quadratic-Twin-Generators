# Plain-language summary

*The full paper is [paper.md](paper.md). This page explains the work for a general reader.*

## What are twin primes?

A prime number can only be divided evenly by 1 and itself: 2, 3, 5, 7, 11, 13 and so on. Twin primes are two primes
that differ by 2, like 11 and 13, or 29 and 31. Nobody has proved that twin primes go on for ever, but people keep
finding larger ones, and finding and *proving* a very large pair is a good test of mathematics and of fast computing.

## The idea

Pick a whole number k and look at the pairs k·n² − 1 and k·n² + 1 for n = 1, 2, 3, … They always differ by 2, so
whenever both are prime you have a twin pair. Some choices of k give far more twins than others, because a good k
already "dodges" small prime divisors such as 3, 7 and 11. A formula from number theory (the Bateman–Horn
conjecture) gives each k a score, C2, that predicts how many twins it will produce. A score of 1 means "as good as
two random odd numbers".

## Part 1: the best k of every size

For each length of k from 1 to 75 digits we searched for the k with the highest score, using a graphics card. For
k of up to 11 digits every possible k was checked, so those answers are the true best by the score used. For longer k we
report the best found in two minutes of searching per size. The best score rises from about 1.7 (k = 3) to about 27
for 75-digit k. Several independent checks back the table: a second program written separately found the same
winners for 1–7 digits; every winning k was fully factorised to prove it has no repeated prime factor (repeated
factors give a misleadingly high score, which we also explain and test); exact and guaranteed-range values of the
scores were computed (these rely on the Riemann hypothesis or its generalisation, and are labelled "conditional");
and actual counts of twins for every winner match the predictions.

## Part 2: a fast program that finds and proves big twins

Being prime "with high probability" is not the same as being *proven* prime. For numbers of the special shape
K·2^m − 1 and K·2^m + 1 (which is k·n² ± 1 with n a power of 2) there are classical tests that give a full proof in
one long calculation each. We wrote a program in Rust that:

1. throws out candidates with small divisors (a "sieve"),
2. proves each remaining candidate prime or not, one side first and the other only when the first is prime,
3. writes a short certificate for every twin it finds, which a separate small Python program re-checks from scratch.

Most of the work went into speed. The program now squares huge numbers with its own floating-point method (a fast
Fourier transform) and uses the processor's wide vector instructions. Because floating-point arithmetic can make
rounding mistakes, every single squaring is checked and redone exactly if anything looks wrong, a sample of the
"not prime" answers is re-checked, and no twin is ever recorded without a certificate that passes an exact check.
One test of a 10,000-digit number went from about 4 seconds to under half a second.

## What we found

- The program found and proved twin primes of about 300 up to 3,000 digits in its calibration runs, and every certificate
  re-checks. In the final hunt it found and proved three twin prime pairs of exactly 5,000 digits in
  71 minutes on one desktop PC, for example 1037982114183 × 2^16568 − 1 and + 1.
- A high-scoring k gives many more twins in the same stretch of candidates (4.6 to 57 times more than random k in
  our test), but once the sieve is deep, the time per twin is about the same for any k. So for record-size twins the
  best k matters less than a deep sieve and fast arithmetic.
- With the current software on one desktop PC, the expected time per twin (in a hunt for 20 twins) is about 2.5 minutes at 3,000
  digits, about 21 minutes at 5,000 digits and about 5.6 hours at 10,000 digits. These are predictions from measured
  parts; the final 5,000-digit hunt measured about 24 minutes per twin.

## How we kept ourselves honest

Before every test we wrote down what we expected to happen and what would count as a pass. Afterwards we recorded
what actually happened, including the misses: several speed-ups were smaller than predicted, the program used the
processor's threads less efficiently than expected, and one early calibration failed its own pass mark (we explain
why we think that was chance). Only measured results are reported as results; estimates are always marked as
estimates.

## What comes next

Using the graphics card to sieve much deeper, testing many candidates at once on the graphics card, and then going
for twins of 10,000 digits and beyond.
