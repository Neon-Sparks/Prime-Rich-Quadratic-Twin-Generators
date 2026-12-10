# kt: find and prove twin primes K·2^m ± 1

`kt` searches for twin prime pairs of the form K·2^m − 1, K·2^m + 1, the form of the three largest known twin primes. It
sieves a range of K, tests the survivors with its own fast arithmetic on the processor or a graphics card, proves every pair it finds (Lucas–Lehmer–
Riesel test for the −1 side, Proth's test for the +1 side), and writes a certificate for each pair that a separate
small Python program re-checks.

**Status (10 Dec 2026): work in progress.** The first release (7 Dec 2026) reached 5,000 digits; version 2, in
this repository, has proven twins of 10,000 digits and is not finished. Version 0.2.0, a pre-release, has
ready-made downloads for Windows and Linux (see [Install](#install)), and runs its tests on a graphics card
through OpenCL where one is found. It is written and measured on one desktop PC (Intel i5-11400F, 6 cores,
65 W, with an NVIDIA GeForce RTX 4070); it is built and tested automatically on Windows and Linux, and its
fastest arithmetic on the processor needs AVX-512, or AVX2 with FMA.

- **Paper:** [`paper/paper.md`](paper/paper.md), the methods, the checks and every measurement; a short
  plain-language version is [`paper/summary.md`](paper/summary.md).
- **Records:** [`TESTS.md`](TESTS.md) (every test, written down with its prediction before it ran, then its
  result), [`LOG.md`](LOG.md) (dated findings, mistakes included), `results/stage2/` (the record of every hunt and
  the certificates), `logs/` (the output of every run).
- **Where the project came from:** it began as half of a project on twins kn² ± 1. The other half, which
  multipliers k give the most twins, now has its own repository:
  [Twin-Prime-Constants-kn2](https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2).

## Install

Ready-made downloads, from version 0.2.0 (a pre-release), are on the
[Releases page](https://github.com/Neon-Sparks/kt-twin-prime-search/releases): an installer and a zip for
Windows, a tar.gz for Linux, and a file with the SHA-256 of each. The
[user guide](docs/USER_GUIDE.md) explains installing, the first run, every command and option, and how to check
a result. An installed program writes a hunt's files to a folder `kt-results` in the folder the hunt is started
from, unless `--results` or the environment variable `KT_RESULTS` names another. To build from source instead,
see [Building](#building).

## What has been measured

- **Proven twins of exactly 10,000 digits:** 800339819235·2^33178 ± 1, 801070835235·2^33178 ± 1 and
  800137685877·2^33178 ± 1, three pairs in 8.3 hours on the PC above (test T35; one pair is expected every 3.3
  hours). Before that, three pairs of 5,000 digits in 71 minutes (T22), and pairs at 1,000 to 5,000 digits in
  every calibration. The 835 certificates of the processor's hunts are in `results/stage2/certs/`; all
  re-check.
- **Speed on the processor:** one test of a 10,000-digit number takes 0.20 s per number on one thread with the program's own
  transform, which tests 8 candidates side by side in the lanes of the vector unit; GMP with the best reduction
  for this form takes 1.18 s. A 12-thread hunt makes 18.2 tests per second at 10,000 digits (T33).
- **The fast tests are checked.** In a hunt with the own transform (the default), every squaring of the test of
  the first side of each pair is covered by the Gerbicz check; in tests it caught 1,000 of 1,000 silent faults
  put in on purpose, at a cost of about 2% of the time. The tests on the graphics card make the same check,
  and the processor repeats its last product with GMP for every number. The older arithmetic and family hunts
  repeat 1 test in 100 instead. Every "prime" comes from exact integer arithmetic (GMP).
- **Against PFGW and PRST** (two established programs, same PC, same candidates): at 10,000 digits on the whole
  processor `kt` makes 18.9 tests per second (T27b), PFGW 20.9, PRST 9.2 (PRST's default test is a proof; `kt` and PFGW run a
  probable-prime test here); all three agree on every candidate.
- **On the processor, above 20,000 digits `kt` is not competitive** (tests T39, T40, T43, T47, T48). With the
  old setting, 12 threads with 8 numbers each, `kt` at 50,000 and 100,448 digits made fewer tests per second
  than one thread alone, and about a tenth of what PFGW made on the whole PC; the likeliest cause is that the
  working data no longer fit the processor's shared cache. A hunt now picks the numbers per thread and the
  threads from a short trial under load (`--load-trial`, on by default since T48). At 50,000 and 100,448
  digits it took 4 numbers on 6 threads, 3.9 and 4.0 times the old setting (T47); the best measured on the
  processor at 100,448 digits is 0.058 tests per second (T48). On one thread `kt` runs at 0.30 to 0.65 of
  PFGW's speed from 20,000 to 388,342 digits.
- **Three known twins proved again:** 15898321815·2^333645 ± 1 (100,448 digits), 152748736824915·2^480480 ± 1
  (144,654 digits) and 3756801695685·2^666669 ± 1 (200,700 digits), each with a certificate that the separate
  checker confirmed (`results/stage2/t39/certs/`). Such a proof with its checks takes hours.
- **Hunts on the graphics card are part of `kt`** (`--device`). The default, `auto`, takes the card when it
  passes its check at the hunt's size and makes more tests per second than the processor in a short trial;
  otherwise the hunt runs on the processor. The two are compared where the processor's load trial runs;
  elsewhere `auto` takes the card. On the RTX 4070, hunts made 122.5, 4.57 and 1.10 tests per second
  at 9,999, 50,000 and 100,448 digits, with no failed check in 334,353 tests (T52); that is about 7, 14 and 19
  times the processor's best measured settings (18.2, 0.33 and 0.058, not run again).
- **A twin found on the card:** 903674398635·2^33176 ± 1, 9,999 digits each, found by the 9,999-digit hunt
  of T52 in 46.7 minutes, sieve included, and proved by it; proved again with GMP alone (`kt test --reduce
  generic`) and by PFGW. Its certificate is `results/stage2/certs/t52_10k_903674398635_33176.cert`. The
  largest twins `kt` has found are still those of 10,000 digits (T35).
- **Larger sizes on the card** (T53, T54): hunts at 200,700, 388,342 and 500,000 digits made 0.260, 0.0555
  and 0.0212 tests per second, with no failed check in 384 tests and no probable prime. PFGW gave the same
  verdict on six candidates, two per size; all six were composite, which is a weak comparison: the checks
  inside each test are what guard the verdicts. Six one-thread copies of PFGW at once stand for 0.035, 0.012
  and 0.0069 tests per second, and the card's hunts made 7.4, 4.7 and 3.1 times that. This is not PFGW's
  best whole-PC rate: the six ran at three sizes together, and other numbers of copies or threads were not
  tried. The card's lead shrinks with size. From 200,000 digits a batch on the card is saved while it runs,
  so a hunt stopped in the middle of a batch continues from there.
- **Three primes on the card** (T55): in some size bands (about 51,800 to 73,900, 103,600 to 147,900, 207,100
  to 295,900 and 414,300 to 591,800 digits, and above about 828,600) the card's arithmetic uses three primes
  at half the transform length, by itself. There a squaring took 63% to 75% of the two-prime time (timed
  with `kt bench` at 60,000, 125,000, 250,000 and 500,000 digits); no hunt with three primes has been timed
  yet. Three primes take the card to about 1,183,600 digits.
- **What is not shown:** only one card was measured, and `kt` has not been compared with another program that
  runs on a graphics card. No whole hunt was timed above 500,000 digits: the card's squarings at 1,000,000
  digits were timed with `kt bench` and checked against GMP (T55), and larger sizes were checked for
  correctness, not timed. Before a hunt uses the card, it checks the card's arithmetic at the hunt's own
  size. Expected times per size are in the [user guide](docs/USER_GUIDE.md#choosing-a-size-and-what-to-expect).

## Quick start

```
cd generator
cargo build --release
target/release/kt hunt record --digits 3000 --twins 1     # find and prove a 3,000-digit twin pair (about a minute)
target/release/kt test --k 800339819235 --m 33178          # prove one known pair again
python ../software/recheck_cert.py ../results/stage2/certs/v2_10000_800339819235_33178.cert   # needs gmpy2
```

`kt --help` and `kt <command> --help` list every command and option.

## Building

`kt` is a Rust workspace in `generator/` (crates `kt-core`, `kt-cli` and `kt-gpu`, the graphics card's
arithmetic; `kt-spike` holds one timing trial, and `kt-gpu-spike`, outside the workspace, the card trials). The
card is reached through OpenCL, found when the program runs, so the build needs no OpenCL files. It needs Rust 1.89 or newer and a C
toolchain, because GMP is built from source through the `rug` crate (the first build takes several minutes).

**Windows**

1. Install Rust with rustup and the GNU toolchain: `rustup toolchain install stable-x86_64-pc-windows-gnu`
   (`generator/rust-toolchain.toml` selects it).
2. Install MSYS2 (`C:\msys64`) and, in an MSYS2 shell: `pacman -S diffutils m4 make mingw-w64-x86_64-gcc`.
3. Put `C:\msys64\mingw64\bin`, `C:\msys64\usr\bin` and `%USERPROFILE%\.cargo\bin` on the PATH.
4. In `generator/`: `cargo build --release`. The program is `generator/target/release/kt.exe`.

**Linux**

1. Install Rust with rustup, and the packages `m4 diffutils make gcc`.
2. In `generator/`: `RUSTUP_TOOLCHAIN=stable cargo build --release` (the variable overrides the Windows toolchain
   named in `rust-toolchain.toml`). The program is `generator/target/release/kt`.

**Tests.** `cargo test -p kt-core` and `cargo test -p kt-cli`; the slow tests and measurements with
`cargo test -p kt-core --release -- --ignored`. Run them from the repository with `python` and gmpy2 available:
one test re-checks its certificate with `software/recheck_cert.py`, and one reads `results/kt_record.json`. The
repository's automatic build runs the build and the Rust tests on Windows and Linux at every change of the
program.

## Using it

**A hunt.**

```
kt hunt record --digits 5000 --exact-digits --twins 3 --tag my_5000
```

sieves 40-bit odd K at the m that gives 5,000 digits, tests the survivors (on the graphics card if it is
faster, otherwise on the processor), and stops when three pairs are proven. Built in this repository, it writes
`results/stage2/my_5000.json` (the record), a sieve file, and one certificate per pair in
`results/stage2/certs/`; an installed program writes to `kt-results` (see [Install](#install)). Useful options:

| option | meaning |
|---|---|
| `--digits D`, `--exact-digits` | the size; with `--exact-digits` every K of the range gives exactly D digits on both sides |
| `--twins N`, `--minutes M`, `--max-tests T` | when to stop |
| `--tag NAME` | the name of the record; running the same tag again continues a stopped hunt (with other settings it is refused) |
| `--seed S` | fixes the window of K and the order of the tests |
| `--threads T` | worker threads (default: all) |
| `--load-trial on` or `off` | `on` (the default): a new `vfft` hunt on the processor picks the numbers per thread and the threads to test with from a trial of about four seconds; `--threads` or `KT_SIMD` switch it off |
| `--depth auto` or `2^36`, `1e11` | sieve depth; `auto` stops when sieving costs more than testing, at most 2^40 |
| `--reduce auto` | the arithmetic: `vfft` (own transform, 8 numbers per thread), `fft` (own squaring, one number per thread), `special` (GMP), `generic` (GMP, general reduction); `auto` picks |
| `--chain checked` or `plain` | `checked` (the default for new `vfft` hunts): Fermat test with the Gerbicz check, then LLR and Proth with GMP for the probable primes. `plain`: LLR directly, with 1 test in 100 repeated with GMP |
| `--device auto`, `cpu` or `gpu` | where the tests run. `auto` (the default) takes the graphics card if one is found, the hunt is one the card can run (a record hunt in the checked order, 5,000 digits or more), the card passes its check at the hunt's size and makes more tests per second in a short trial than the processor; otherwise the hunt runs on the processor and says why in one line. `gpu` asks for the card and stops with an error if it cannot be used; `cpu` keeps to the processor |
| `--card N` | which graphics card, by its number in `kt devices` (default 0); also on `kt bench --device gpu` and `kt selftest --device gpu`. A number with no card is an error |

**How long?** Measured on the PC above on the processor with 12 threads, in runs of three pairs each, time per pair: about 3 s at
1,000 digits, 35 s at 2,000, 1 minute at 3,000 (a lucky run), 14 minutes at 5,000 and 2.8 hours at 10,000, where
the expected time is 3.3 hours. Single runs scatter widely: the wait for one pair can be a small part of the
expected time or several times it. The times on the graphics card, from 9,999 to 500,000 digits, are in the
[user guide](docs/USER_GUIDE.md#choosing-a-size-and-what-to-expect).

**One pair, and timings.** `kt test --k K --m M` proves or disproves one pair (`--cert FILE` writes the
certificate). `kt time --digits D` times one test of each kind on one thread. `kt bench` times the tests of a list
of pairs. `kt sieve` runs the sieve alone.

**Re-checking a certificate.** `python software/recheck_cert.py FILE...` needs only Python and gmpy2 and shares no
code with `kt`. It prints `OK` or `FAIL` with the reason for each file.

**Twins kn² ± 1 for a chosen k.** `kt hunt family --k K --digits D` searches k·c²·4^e ± 1 over c, and
`--k table:D` takes the best k of D digits from the table of the companion repository
(`results/kt_record.json`, built into the program). A
good k gives many more twins in a range of c, but not more twins per hour (test T14, paper Section 5.3).

**Vector width.** The environment variable `KT_SIMD` (`auto`, `avx512`, `avx2`, `scalar`) sets it for a run.
`vfft` needs AVX-512, or AVX2 with FMA; a hunt started with `vfft` can only be continued on such a processor.

## What is in the repository

| path | what it is |
|---|---|
| `generator/` | the program (Rust) |
| `software/recheck_cert.py` | the separate certificate checker |
| `software/` (the rest) | scripts that ran the measurements and made the tables and figures |
| `results/stage2/` | the record of every hunt, the certificates, the calibration tables |
| `results/kt_record.json` | the table of best multipliers k, from the companion repository (built into the program for `kt hunt family --k table:D`) |
| `logs/` | the output of the runs, and the scripts that started them where a run had one |
| `TESTS.md`, `LOG.md`, `report/PAPER_TRACKER.md` | the tests with predictions and results; the dated log; where each result's evidence lives |
| `research/` | notes on prior work and on ideas, with how far each source was read |
| `docs/USER_GUIDE.md` | the user guide |
| `installer/` | the files that make the Windows installer and the Linux download |
| `paper/` | the paper and its plain-language summary |

## What comes next

Version 2 is not finished. Since this section was first written, the tests on the graphics card (from 5,000 to
about 1,183,600 digits) and ready-made downloads for Windows and Linux have been built, in version 0.2.0.
Planned: more kinds of prime, and a front end with a window. The ideas considered, with their expected gains,
are in `research/stage2_novel_ideas.md`, and the paper's Section 7 says what the work does not cover.

## Licence

GNU General Public License, version 3 (`LICENSE`).
