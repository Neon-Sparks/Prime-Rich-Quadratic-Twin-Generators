# Changelog

Each version's section is also the text of its release on GitHub.

## 0.2.0

The first version with ready-made downloads: an installer and a zip for Windows, and a tar.gz for Linux. It is
a pre-release: it works and is checked, but it is still being developed. The graphics-card path below was built
in the days when the program still called itself 0.1.0; 0.2.0 is the first version that can be downloaded with
it.

What the program does:

- Searches for twin primes K·2^m − 1, K·2^m + 1 (`kt hunt record`): it sieves a range of odd K, tests the
  pairs that are left, and proves every pair it finds (Lucas–Lehmer–Riesel test for the −1 side, Proth's test
  for the +1 side).
- Writes a certificate for every proven pair. A separate small Python program, `recheck_cert.py`, checks a
  certificate without using any of `kt`'s code.
- Uses a graphics card through OpenCL when the graphics driver provides it, for record hunts from 5,000 digits
  to about 1,183,600 digits. `--device auto` is the default: the card is used only when it passes its check
  and is faster than the processor; otherwise the hunt runs on the processor and says why. The two are
  compared where the processor's load trial runs; elsewhere `auto` takes the card. `--card N` picks
  the card when there are several.
- On the card, uses three primes in its arithmetic by itself in some size bands (about 51,800 to 73,900,
  103,600 to 147,900, 207,100 to 295,900 and 414,300 to 591,800 digits, and above about 828,600 digits). In
  those bands a squaring took 63% to 75% of the two-prime time on an RTX 4070 (test T55).
- Runs on the processor alone on a PC without a graphics card or without OpenCL. Its fastest arithmetic there
  needs AVX-512, or AVX2 with FMA.
- Checks its fast tests. In the checked order, the default with the own vector transform (`vfft`) and on the
  card, every squaring of the first test of each pair is covered by the Gerbicz check. Other hunts repeat about
  1 test in 100 with GMP instead.
- Can be stopped with Ctrl+C and resumed with the same `--tag`. On the card, from 200,000 digits, a batch is
  saved while it runs and when it is stopped in the middle, and continued from there.
- Writes a hunt's files, without `--results`, to a folder `kt-results` in the current folder (made on first
  use), or to the folder in the environment variable `KT_RESULTS`. The hunt names the folder in its first
  line. `kt hunt family --k table:D` uses a table of k built into the program.
- Also: `kt hunt family` (twins k·n² ± 1 for a chosen k), `kt test` (prove one pair), `kt time`, `kt bench`,
  `kt sieve`, `kt devices` and `kt selftest`.

## 0.1.0

The version number of the program from 7 to 10 December 2026, built from source only. Certificates from that
time name kt 0.1.0, including those of the 10,000-digit twins and of the first twin found on the graphics card.
