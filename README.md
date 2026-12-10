# kt: find and prove twin primes K·2^m ± 1

`kt` searches for twin prime pairs of the form K·2^m − 1, K·2^m + 1, the form of the three largest known twin primes. It
sieves a range of K, tests the survivors with its own fast arithmetic, proves every pair it finds (Lucas–Lehmer–
Riesel test for the −1 side, Proth's test for the +1 side), and writes a certificate for each pair that a separate
small Python program re-checks.

**Status (8 Dec 2026): work in progress.** The first release (7 Dec 2026) reached 5,000 digits; version 2, in
this repository, has proven twins of 10,000 digits and is not finished. There is no ready-made download yet: the
program is built from source (below). It is written and measured on one desktop PC (Intel i5-11400F, 6 cores,
65 W); it is built and tested automatically on Windows and Linux, and its fastest arithmetic needs a processor
with AVX-512, or AVX2 with FMA.

- **Paper:** [`paper/paper.md`](paper/paper.md), the methods, the checks and every measurement; a short
  plain-language version is [`paper/summary.md`](paper/summary.md).
- **Records:** [`TESTS.md`](TESTS.md) (every test, written down with its prediction before it ran, then its
  result), [`LOG.md`](LOG.md) (dated findings, mistakes included), `results/stage2/` (the record of every hunt and
  the certificates), `logs/` (the output of every run).
- **Where the project came from:** it began as half of a project on twins kn² ± 1. The other half, which
  multipliers k give the most twins, now has its own repository:
  [Twin-Prime-Constants-kn2](https://github.com/Neon-Sparks/Twin-Prime-Constants-kn2).

## What has been measured

- **Proven twins of exactly 10,000 digits:** 800339819235·2^33178 ± 1, 801070835235·2^33178 ± 1 and
  800137685877·2^33178 ± 1, three pairs in 8.3 hours on the PC above (test T35; one pair is expected every 3.3
  hours). Before that, three pairs of 5,000 digits in 71 minutes (T22), and pairs at 1,000 to 5,000 digits in
  every calibration. 835 certificates are in `results/stage2/certs/`; all re-check.
- **Speed:** one test of a 10,000-digit number takes 0.20 s per number on one thread with the program's own
  transform, which tests 8 candidates side by side in the lanes of the vector unit; GMP with the best reduction
  for this form takes 1.18 s. A 12-thread hunt makes 18.2 tests per second at 10,000 digits.
- **The fast tests are checked.** In a hunt with the own transform (the default), every squaring of the test of
  the first side of each pair is covered by the Gerbicz check; in tests it caught 1,000 of 1,000 silent faults
  put in on purpose, at a cost of about 2% of the time. The older arithmetic and family hunts repeat 1 test in
  100 instead. Every "prime" comes from exact integer arithmetic (GMP).
- **Against PFGW and PRST** (two established programs, same PC, same candidates): at 10,000 digits on the whole
  PC `kt` makes 18.9 tests per second, PFGW 20.9, PRST 9.2 (PRST's default test is a proof; `kt` and PFGW run a
  probable-prime test here); all three agree on every candidate.
- **Above 20,000 digits it is not competitive today** (tests T39, T40, T43, 8 Dec 2026). With the default
  settings, 12 threads of `kt` at 50,000 and 100,448 digits make fewer tests per second than one thread alone,
  and about a tenth of what PFGW makes on the whole PC. The likeliest cause, read from a second test, is that
  the working data of 12 threads with 8 numbers each no longer fits the processor's shared cache. **Until the program chooses this by itself,
  set `KT_SIMD=avx2` near 50,000 digits (3.4 times the default rate, 0.35 of PFGW's) or use `--reduce fft` near
  100,000 digits (3.1 times, 0.27 of PFGW's).** On one thread `kt` runs at 0.30 to 0.65 of PFGW's speed from
  20,000 to 388,342 digits. The largest twin `kt` has found has 10,000 digits.
- **Three known twins proved again:** 15898321815·2^333645 ± 1 (100,448 digits), 152748736824915·2^480480 ± 1
  (144,654 digits) and 3756801695685·2^666669 ± 1 (200,700 digits), each with a certificate that the separate
  checker confirmed (`results/stage2/t39/certs/`). Such a proof with its checks takes hours.
- **A trial on the graphics card** (T45, not part of `kt` yet): the loop of squarings, with exact arithmetic
  and its results checked against GMP bit for bit, runs on an RTX 4070 at 4.3 and 6.0 times PFGW's whole-processor rate at
  50,000 and 100,448 digits. By a rule fixed beforehand, a card path for the tests will be built into `kt`,
  beside a processor path for those without a card.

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

`kt` is a Rust workspace in `generator/` (crates `kt-core` and `kt-cli`; a third, `kt-spike`, holds one timing trial). It needs Rust 1.89 or newer and a C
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

sieves 40-bit odd K at the m that gives 5,000 digits, tests the survivors on all threads, and stops when three
pairs are proven. It writes `results/stage2/my_5000.json` (the record), a sieve file, and one certificate per pair
in `results/stage2/certs/`. Useful options:

| option | meaning |
|---|---|
| `--digits D`, `--exact-digits` | the size; with `--exact-digits` every K of the range gives exactly D digits on both sides |
| `--twins N`, `--minutes M`, `--max-tests T` | when to stop |
| `--tag NAME` | the name of the record; running the same tag again continues a stopped hunt (with other settings it is refused) |
| `--seed S` | fixes the window of K and the order of the tests |
| `--threads T` | worker threads (default: all) |
| `--depth auto` or `2^36`, `1e11` | sieve depth; `auto` stops when sieving costs more than testing, at most 2^40 |
| `--reduce auto` | the arithmetic: `vfft` (own transform, 8 numbers per thread), `fft` (own squaring, one number per thread), `special` (GMP), `generic` (GMP, general reduction); `auto` picks |
| `--chain checked` or `plain` | `checked` (the default for new `vfft` hunts): Fermat test with the Gerbicz check, then LLR and Proth with GMP for the probable primes. `plain`: LLR directly, with 1 test in 100 repeated with GMP |
| `--device auto`, `cpu` or `gpu` | where the tests run. `auto` (the default) takes the graphics card if one is found, the hunt is one the card can run (a record hunt in the checked order, 5,000 digits or more), the card passes its check at the hunt's size and makes more tests per second in a short trial than the processor; otherwise the hunt runs on the processor and says why in one line. `gpu` asks for the card and stops with an error if it cannot be used; `cpu` keeps to the processor |
| `--card N` | which graphics card, by its number in `kt devices` (default 0); also on `kt bench --device gpu` and `kt selftest --device gpu`. A number with no card is an error |

**How long?** Measured on the PC above with 12 threads, in runs of three pairs each, time per pair: about 3 s at
1,000 digits, 35 s at 2,000, 1 minute at 3,000 (a lucky run), 14 minutes at 5,000 and 2.8 hours at 10,000, where
the expected time is 3.3 hours. Single runs scatter widely: the wait for one pair can be a small part of the
expected time or several times it.

**One pair, and timings.** `kt test --k K --m M` proves or disproves one pair (`--cert FILE` writes the
certificate). `kt time --digits D` times one test of each kind on one thread. `kt bench` times the tests of a list
of pairs. `kt sieve` runs the sieve alone.

**Re-checking a certificate.** `python software/recheck_cert.py FILE...` needs only Python and gmpy2 and shares no
code with `kt`. It prints `OK` or `FAIL` with the reason for each file.

**Twins kn² ± 1 for a chosen k.** `kt hunt family --k K --digits D` searches k·c²·4^e ± 1 over c, and
`--k table:D` takes the best k of D digits from `results/kt_record.json`, the table of the companion repository. A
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
| `results/kt_record.json` | the table of best multipliers k, from the companion repository (read by `kt hunt family --k table:D`) |
| `logs/` | the output of the runs, and the scripts that started them where a run had one |
| `TESTS.md`, `LOG.md`, `report/PAPER_TRACKER.md` | the tests with predictions and results; the dated log; where each result's evidence lives |
| `research/` | notes on prior work and on ideas, with how far each source was read |
| `docs/superpowers/` | the working design documents and plans |
| `paper/` | the paper and its plain-language summary |

## What comes next

Version 2 is not finished. Planned, in this order, and none of it built yet: a rule that picks the settings for
larger sizes by itself, and a longer table of lengths (to 500,000 digits and beyond); the tests on the graphics
card, with a processor path of the same kind; a second mode for twins b^(2^n) − b^(2^(n−1)) ± 1; a hunt that goes
on in the next range of K by itself; a file of the single primes a hunt meets; export of sieved candidates for
other programs; a graphical front end; ready-made downloads for Windows and Linux. The list with expected gains
is in `research/stage2_novel_ideas.md`, and the paper's Section 7 says what the work does not cover.

## Licence

GNU General Public License, version 3 (`LICENSE`).
