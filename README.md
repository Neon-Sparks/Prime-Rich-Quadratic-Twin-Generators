# kt: find and prove large primes of 20 kinds: twins, single primes, pairs, triples, chains, spirals

`kt` searches for large primes of chosen forms, alone or in groups, in four families. The first is primes of the
form K·2^m − 1 and K·2^m + 1: twin primes K·2^m ± 1 (the form of the three largest known twin primes), single
primes, Sophie Germain and Cunningham pairs, triples, Cunningham chains of three and bi-twin chains. The second is
primes on powers of a base b: generalised Fermat primes b^(2^n) + 1 and the cyclotomic forms b^(2^n) − b^(2^(n−1))
± 1, alone or as twins. The third is sums of a few powers of 2 or 3: roof primes 2^(2m) − k·2^m + 1 and the
Gaussian and Eisenstein Mersenne norms. The fourth is spiral primes: |z^L ∓ i|² and Norm(z^L + ω) for a point z =
a + b·i of the square grid or z = a + b·ω of the triangular grid, proved with an elliptic curve. `kt` sieves a
range of candidates, tests what is left with checked arithmetic, proves every find, and writes a certificate for
each find that a separate small Python program re-checks. The first family runs on the processor or a graphics
card; the other three can use a graphics card for the tests of their numbers too, with every proof on the processor. It can be used through a window (`kt gui`) or from the command
line.

**Status (12 Dec 2026): work in progress.** The first release (7 Dec 2026) reached 5,000 digits; version 2, in
this repository, has proven twins of 10,000 digits and is not finished. Version 0.7.0, a pre-release, has
ready-made downloads for Windows and Linux (see [Install](#install)), 20 kinds of prime in four families, and a
window front end, and runs the tests of the first family, and with `--device gpu` those of the powers of a base, on a graphics card
through OpenCL where one is found.
It is written and measured
on one desktop PC (Intel i5-11400F, 6 cores, 65 W, with an NVIDIA GeForce RTX 4070); it is built and tested
automatically on Windows and Linux, and its fastest arithmetic on the processor needs AVX-512, or AVX2 with FMA.

- **Paper:** [`paper/paper.md`](paper/paper.md), the methods, the checks and the measurements up to T46 (the later ones are in `TESTS.md`); a short
  plain-language version is [`paper/summary.md`](paper/summary.md).
- **Records:** [`TESTS.md`](TESTS.md) (every test, written down with its prediction before it ran, then its
  result), [`LOG.md`](LOG.md) (dated findings, mistakes included), `results/stage2/` (the record of every hunt and
  the certificates), `logs/` (the output of every run).
- **Where the project came from:** it began as half of a project on twins kn² ± 1. The other half, which
  multipliers k give the most twins, now has its own repository:
  [Twin-Prime-Constants-kn2](https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2).

## Install

Ready-made downloads, from version 0.2.0 (pre-releases; the newest is 0.7.0), are on the
[Releases page](https://github.com/Neon-Sparks/kt-twin-prime-search/releases): an installer and a zip for
Windows, a tar.gz for Linux, and a file with the SHA-256 of each. The Windows installer adds a Start-menu entry
**kt** that opens the window, and **kt command line** for typed commands. The
[user guide](docs/USER_GUIDE.md) explains installing, the window, the kinds of prime, every command and option,
and how to check a result. On the command line, an installed program writes a hunt's files to a folder
`kt-results` in the folder the hunt is started from, unless `--results` or the environment variable
`KT_RESULTS` names another; the window uses `Documents\kt-results` on Windows and `~/kt-results` on Linux. To
build from source instead, see [Building](#building).

## What it searches for

`kt kinds` lists the 20 kinds; `--kind NAME` chooses one (twin is the default). LLR is the Lucas–Lehmer–Riesel
test. The N − 1 and N + 1 tests prove a number N prime from the known prime factors of a large part of N − 1 or
N + 1; for these forms that part is a power of b, 2 or 3. The spiral kinds have no such part: each probable prime is
proved by a point of large known order on an elliptic curve with complex multiplication (the Goldwasser–Kilian
criterion), and its certificate holds the curve, the point and the point's order.

| kind | numbers | proved by |
|---|---|---|
| `twin` | K·2^m − 1, K·2^m + 1 (twin primes) | LLR and Proth's test |
| `riesel`, `proth` | K·2^m − 1, or K·2^m + 1 (single primes) | LLR, or Proth's test |
| `sophie`, `cunningham2` | K·2^m − 1 and K·2^(m+1) − 1, or K·2^m + 1 and K·2^(m+1) + 1 (Sophie Germain pairs, and Cunningham pairs of the second kind) | LLR, or Proth's test |
| `twin-sophie` | K·2^m ± 1 and K·2^(m+1) − 1 (a twin whose lower prime is a Sophie Germain prime) | LLR and Proth's test |
| `chain3`, `chain3-2` | K·2^m ∓ 1, K·2^(m+1) ∓ 1, K·2^(m+2) ∓ 1 (Cunningham chains of three, first and second kind) | LLR, or Proth's test |
| `bitwin` | K·2^m ± 1 and K·2^(m+1) ± 1 (bi-twin chains) | LLR and Proth's test |
| `gfermat` | b^(2^n) + 1, b even (generalised Fermat primes) | the N − 1 test (Pocklington) |
| `cyclo-plus`, `cyclo-minus` | b^(2^n) − b^(2^(n−1)) + 1, or b^(2^n) − b^(2^(n−1)) − 1 | the N − 1 test (Pocklington), or the N + 1 test (Morrison) |
| `cyclo` | b^(2^n) − b^(2^(n−1)) ± 1 (cyclotomic twins) | both |
| `roof` | 2^(2m) − k·2^m + 1, k a multiple of 3 | Proth's test |
| `gm-norm` | 2^p ± 2^((p+1)/2) + 1, p prime (Gaussian Mersenne norms) | Proth's test |
| `em-norm` | 3^p ± 3^((p+1)/2) + 1, p prime (Eisenstein Mersenne norms) | Pocklington's test with the prime 3 |
| `gspiral`, `gspiral-mirror` | \|(a + b·i)^L − i\|², or \|(a + b·i)^L + i\|² (L a power of 2; a and b both even or both odd) | an elliptic-curve proof |
| `gmult` | \|(1 + i)^j·(a + b·i)^L − i\|² (1 ≤ j ≤ 64, L a power of 2) | an elliptic-curve proof |
| `espiral` | Norm((a + b·ω)^L + ω), ω = (−1 + √−3)/2 (L = 2^k or 3·2^k) | an elliptic-curve proof |

The nine kinds of K·2^m ± 1 run on the processor, and on a graphics card from 5,000 digits up (the card tests the
first number of each candidate; the other numbers are tested and every find is proved on the processor). The
eleven newer kinds run on the processor or, where the card takes them, on the card: it makes the Fermat tests of
`gfermat`, `cyclo-plus`, `cyclo-minus` and both numbers of `cyclo` at levels n from 11 to 23, for every b below 2^31
except a few of the smallest, with exact arithmetic under the Gerbicz check (whole tests on the card have been
compared with GMP up to n = 16, and for the −1 numbers up to n = 13), and in the development version the tests of
the sparse and spiral kinds, on paths made for their forms where a proved bound allows and on its general engine
otherwise (`gmult` on the general engine, but for its few numbers of `gspiral`'s shape); the proofs run on the processor. In the development version
`--device auto` (the default) measures the processor and the card briefly for each hunt of these kinds and takes
the faster, the card when the two are close (a resumed hunt keeps its device, and a hunt of a few seconds stays
on the processor); `--device gpu` and `cpu` choose one. On the processor `gfermat` and the +1 numbers of `cyclo-plus` and `cyclo` get the
program's own checked test (several numbers at once), used up to a limit on b set in the program for each n (about
5 million at n = 7 down to about 740,000 at n = 16); a failed check is repeated with GMP. Outside the limit, and
off the card for `cyclo-minus` and the −1 numbers of `cyclo`, GMP is used; the other kinds use GMP. Family hunts (twins kn² ±
1, below) search twins only. A spiral probable prime on the few lines of the grid where c·z^L is a whole number
times a unit (the axes and diagonals of the square grid, six lines through 0 on the triangular grid) cannot be
proved by the elliptic-curve method unless the power of the ramified prime is odd; it is recorded and counted as
"not proved", and is not a find. With c = 1 the square grid's numbers there are generalised Fermat numbers
B^(2^n) + 1, which `kt prove --kind gfermat` proves when B is below 2^32 (on a diagonal B = 2b²); on the triangular grid
they are W² ± W + 1, which `cyclo-plus` covers only as W² − W + 1 with W a power b^(2^(n−1)). `kt prove` and the
hunt's last line name the command of such a kind only for a number that is of its form. The spiral kinds are
not estimated (no rule for how often they are prime has been checked against a direct count). The step-changing
spiral was examined and is not built: its candidates would need a sieve of their own.

## The window

`kt gui` opens a window: a page served on this computer only, with a random key in its address that is new for
each run. In it you choose the kind and size, see the expected time per find measured on your PC, start, watch,
stop, pause and continue hunts, and see each find with its certificate, check it again and copy a text to report
it. It also has Settings, a list of every find, a few tools and a welcome on the first run. Hunts run as programs
of their own, at low priority unless you untick it, and go on when the window is closed. Not yet built: most of
the advanced options of a hunt, several tools, the user guide inside the window, a tray icon, continuing after a
shutdown, and a launcher without a console window (on Windows a console window shows beside it), and more: the
[user guide](docs/USER_GUIDE.md#the-window) lists what is missing.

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
  to 295,900, 414,300 to 591,800, 828,600 to 1,183,700 and 1,657,200 to 2,367,400 digits, and above about 3.3
  million) the card's arithmetic uses three primes at half the transform length, by itself. In the four bands below 600,000 digits a squaring took 63% to 75% of the two-prime time (timed
  with `kt bench` at 60,000, 125,000, 250,000 and 500,000 digits); no hunt with three primes has been timed
  yet.
- **Every kind of K·2^m ± 1 checked, in short runs** (T56, 10 Dec 2026): all nine were run to finds on the processor
  (120 to 5,000 digits by kind) and five of them on the card at 5,000 digits. All 54 finds were proven, their
  certificates passed the separate checker, and PFGW proved all 102 of their numbers again; no check failed.
  For the triples, chains and bi-twins at 5,000 digits, where no find was expected in minutes, the card's and
  the processor's records of the same 4,096 tests (677 for bi-twins) were equal in every count. `kt` also
  called 14 known primes prime (up to 34,547 digits) and proved three known twins of 18,075 to 24,099 digits.
  The card was shared with other work during T56, so its rates are rough and are not quoted here; no whole
  hunt of a kind other than twin was run above 5,000 digits.
- **The eleven newer kinds** (0.4.0 and 0.5.0): checked in the program's own tests at small sizes, where their
  hunts find exactly the primes a plain count with GMP finds (for the spiral kinds: proved, or on the lines the
  proof cannot reach recorded as "not proved") and the program's own checked test gives GMP's verdicts. No
  recorded test has timed them yet. A spiral proof costs about forty tests of the same size in short trials; not
  yet measured in a recorded test.
- **What is not shown:** only one card was measured, and `kt` has not been compared with another program that
  runs on a graphics card. No whole hunt was timed above 500,000 digits: the card's squarings at 1,000,000
  digits were timed with `kt bench` and checked against GMP (T55). The card's table reaches sizes up to about
  75.7 million digits; whole tests at the largest sizes take very long on the test PC and were not run. Its
  settings above about 1.2 million digits are not tuned, and those sizes were checked for correctness only,
  with short runs against the model and GMP at the smallest size of each setting. Before a hunt uses the card, it checks the card's arithmetic at
  the hunt's own size. Expected times per size are in the
  [user guide](docs/USER_GUIDE.md#choosing-a-size-and-what-to-expect).

## Quick start

```
cd generator
cargo build --release
target/release/kt gui                                      # the window
target/release/kt hunt record --digits 3000 --twins 1     # find and prove a 3,000-digit twin pair (a few minutes; by chance)
target/release/kt hunt record --kind riesel --digits 1000 --primes 2   # two single primes K*2^m-1 (seconds)
target/release/kt test --k 800339819235 --m 33178          # prove one known pair again
target/release/kt prove --kind riesel --k 3 --m 12676      # prove a known prime 3*2^12676-1, with a certificate
target/release/kt hunt record --kind gm-norm --digits 300 --primes 1   # a prime 2^p +/- 2^((p+1)/2) + 1 of about 300 digits
target/release/kt prove --kind gspiral --a 34 --b 118 --l 4   # prove the spiral prime |(34+118i)^4-i|^2, with a certificate
python ../software/recheck_cert.py ../results/stage2/certs/v2_10000_800339819235_33178.cert   # Python 3; uses gmpy2 if installed
```

`kt --help` and `kt <command> --help` list every command and option. Run from inside the repository, a hunt
writes to `results/stage2/`; add `--results FOLDER` to keep trials elsewhere.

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
faster, otherwise on the processor), and stops when three pairs are proven. Add `--kind NAME` for another kind
(`kt kinds`). Built in this repository, it writes
`results/stage2/my_5000.json` (the record), a sieve file, and one certificate per pair in
`results/stage2/certs/`; an installed program writes to `kt-results` (see [Install](#install)). Useful options:

| option | meaning |
|---|---|
| `--digits D`, `--exact-digits` | the size; with `--exact-digits` every K of the range gives exactly D digits on both sides |
| `--kind NAME` | what is searched for: `twin` (the default) or another kind of `kt kinds` |
| `--finds N` or `none`, `--minutes M`, `--max-tests T` | when to stop; `--twins` (twins) and `--primes` (single primes) are other names for `--finds`; `none` runs until stopped |
| `--next-window auto`, `on` or `off` | when every K left in the range is tested, go on in the next range ("window") of K under the same tag (auto: on unless `--k-count` is given) |
| `--progress json` | one JSON object per line for every event of the hunt, for other programs (`docs/PROGRESS_JSON.md`) |
| `--tag NAME` | the name of the record; running the same tag again continues a stopped hunt (with other settings it is refused) |
| `--seed S` | fixes the window of K and the order of the tests |
| `--threads T` | worker threads (default: all) |
| `--load-trial on` or `off` | `on` (the default): a new `vfft` hunt on the processor picks the numbers per thread and the threads to test with from a trial of about four seconds; `--threads` or `KT_SIMD` switch it off |
| `--depth auto` or `2^36`, `1e11` | sieve depth; `auto` stops when sieving costs more than testing, at most 2^40 for K·2^m ± 1 and 2^62 for the other kinds |
| `--reduce auto` | the arithmetic: `vfft` (own transform, 8 numbers per thread), `fft` (own squaring, one number per thread), `special` (GMP), `generic` (GMP, general reduction); `auto` picks |
| `--chain checked` or `plain` | `checked` (the default for new `vfft` hunts): Fermat test with the Gerbicz check, then LLR and Proth with GMP for the probable primes. `plain`: LLR directly, with 1 test in 100 repeated with GMP |
| `--device auto`, `cpu` or `gpu` | where the tests run. `auto` (the default) takes the graphics card if one is found, the hunt is one the card can run (a record hunt in the checked order, 5,000 digits or more), the card passes its check at the hunt's size and makes more tests per second in a short trial than the processor; otherwise the hunt runs on the processor and says why in one line. For the eleven newer kinds (in the development version) it compares the card's short trial with the processor's tests per second and takes the card when the two are close; a hunt too small to gain from the card runs on the processor, and a resumed hunt keeps its device. `gpu` asks for the card and stops with an error if it cannot be used; `cpu` keeps to the processor |
| `--card N` | which graphics card, by its number in `kt devices` (default 0); also on `kt bench --device gpu` and `kt selftest --device gpu`. A number with no card is an error |

**How long?** Measured on the PC above on the processor with 12 threads, in runs of three pairs each, time per pair: about 3 s at
1,000 digits, 35 s at 2,000, 1 minute at 3,000 (a lucky run), 14 minutes at 5,000 and 2.8 hours at 10,000, where
the expected time is 3.3 hours. Single runs scatter widely: the wait for one pair can be a small part of the
expected time or several times it. The times on the graphics card, from 9,999 to 500,000 digits, are in the
[user guide](docs/USER_GUIDE.md#choosing-a-size-and-what-to-expect).

**Stopping.** Ctrl+C, the window's Stop button, or the word `stop` written into `<results>/<tag>.control`: the
hunt finishes its batch, saves and exits. The same command with the same `--tag` resumes it. `kt hunts` lists
the hunts of a results folder and their state.

**One find, estimates and timings.** `kt prove --kind NAME --k K --m M` proves or disproves every number of a kind
for one K and m (`--b B --n N` for the powers of a base, `--p P` for `gm-norm` and `em-norm`, `--a A --b B --l L`
for the spiral kinds, with `--j J` for `gmult`) and writes a certificate; its exit code is 0 for a proven prime,
1 for not a prime, 3 for a probable prime it does not prove and 2 for a mistake (from 0.5.0). `kt test --k K --m M`
proves or disproves a twin pair (its exit code is 0 whatever the verdict). `kt recheck FILE` checks a certificate again with plain GMP. `kt estimate --kind NAME --digits D`
gives the expected tests and time per find and the chance of a find in a day, a week and 30 days, from a short
trial on this PC. `kt time --digits D` times LLR and Proth tests on one thread. `kt bench` times the tests of a
list of numbers. `kt sieve` runs the sieve alone.

**Re-checking a certificate.** `python software/recheck_cert.py FILE...` needs only Python 3 and shares no
code with `kt`. It computes with GMP when the gmpy2 package is installed and with Python's own integers otherwise or
with `--no-gmp` (slower, and independent of the library `kt` proves with). It reads all five certificate formats and prints `OK` or `FAIL` with the reason for each file.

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
| `docs/PROGRESS_JSON.md` | the machine-readable output (`--progress json`, `--json`, the status, control and lock files) that the window and other programs read |
| `installer/` | the files that make the Windows installer and the Linux download |
| `paper/` | the paper and its plain-language summary |

## What comes next

Version 2 is not finished. Since this section was first written, the tests on the graphics card, ready-made
downloads for Windows and Linux (0.2.0), nine kinds of prime and a first window (0.3.0), seven more kinds and
the window's second stage (0.4.0), the four spiral kinds with their elliptic-curve proof (0.5.0), the card's
test for the powers of a base with deeper sieves for the eleven newer kinds (0.6.0), and the card's test
for `cyclo-minus` and both numbers of `cyclo` (0.7.0) have been built.
Planned: recorded timings of the newest parts (T58 to T60); more speed work; more of the window. The ideas
considered, with their expected gains, are in `research/stage2_novel_ideas.md`, and the paper's Section 7 says
what the work does not cover.

## Licence

GNU General Public License, version 3 (`LICENSE`).
