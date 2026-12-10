# kt user guide (version 0.2.0)

This guide is for someone who has never used `kt`. It matches version 0.2.0. Type `kt --version` to see which
version you have.

Contents: [What it does](#what-kt-does-and-what-it-does-not) ·
[Install](#install) · [First run](#first-run) · [Choosing a size](#choosing-a-size-and-what-to-expect) ·
[Commands and options](#commands-and-options) · [Stopping and resuming](#stopping-and-resuming) ·
[Where files are written](#where-files-are-written) · [Checking a result](#checking-a-result-independently) ·
[Troubleshooting](#troubleshooting) · [Reporting a find](#reporting-a-find) ·
[Versions and updates](#versions-and-updates)

## What kt does, and what it does not

`kt` looks for **twin primes** of the form K·2^m − 1 and K·2^m + 1: two numbers that differ by 2 and are both
prime. It:

- takes a range of odd numbers K and a power m that gives the size you ask for, in decimal digits;
- **sieves** the range: removes every pair where one of the two numbers has a small factor;
- **tests** the pairs that are left, one after another in a random order fixed by a seed;
- **proves** every pair where both numbers pass: the Lucas–Lehmer–Riesel test for K·2^m − 1 and Proth's test
  for K·2^m + 1;
- writes a **certificate** for every proven pair. A separate small Python program checks a certificate
  without using any of `kt`'s code.

It runs the tests on the processor, or on a graphics card when the graphics driver provides OpenCL (see
[The graphics card](#the-graphics-card)).

What it does not do:

- It does not search other kinds of primes. It has no graphical window: you type commands in a terminal.
- It does not send anything anywhere. It makes no network connections. What you find stays on your PC until you
  decide otherwise.
- It does not promise a find. Large twins are rare. At large sizes a search on one PC is expected to take
  years (see [Choosing a size](#choosing-a-size-and-what-to-expect)).
- Version 0.2.0 is a pre-release. It is checked and tested, but it is still being developed.

## Install

The downloads are on the repository's
[Releases page](https://github.com/Neon-Sparks/kt-twin-prime-search/releases). Each release has a file
`kt-<version>-SHA256SUMS.txt` with the SHA-256 of every download, so you can check a file before you use it.

`kt` needs a 64-bit (x86-64) PC. Its fastest arithmetic on the processor needs a processor with AVX-512, or
AVX2 with FMA; without them it still runs, more slowly.

### Windows

**With the installer** (`kt-0.2.0-windows-x86_64-setup.exe`):

1. Run the installer. It does not need administrator rights. It installs for your user only, into
   `%LOCALAPPDATA%\Programs\kt`.
2. Leave "Add kt to my PATH" ticked if you want to type `kt` in any command window. Command windows that
   were already open do not see the change; open a new one.
3. The installer makes a folder `kt-results` in your Documents folder, and a Start-menu entry **kt**. That
   entry opens a command window in `kt-results`, with `kt` ready to use and a short welcome text.

Installed files: `kt.exe`, this guide (`USER_GUIDE.md`), `CHANGELOG.md`, the licence (`LICENSE.txt`), the
certificate checker (`recheck_cert.py`) and `welcome.cmd` (the welcome text). If the build needed other DLLs,
they are beside `kt.exe`. No OpenCL library is installed.

To remove `kt`: Windows Settings → Apps, or the Start-menu entry "Uninstall kt". The uninstaller also takes
`kt` off your PATH. It does not delete `kt-results`: your records and certificates stay.

**Without the installer** (`kt-0.2.0-windows-x86_64.zip`): unpack the zip anywhere and run `kt.exe` from that
folder. Nothing is written to the registry, and nothing is added to the PATH.

Windows may warn that the installer or `kt.exe` comes from an unknown publisher, because the files are not
signed. Check the file's SHA-256 first if you want to be sure it is the published file:
`certutil -hashfile kt-0.2.0-windows-x86_64-setup.exe SHA256`, and compare with the SHA-256 file.

### Linux

Download `kt-0.2.0-linux-x86_64.tar.gz`, check it with `sha256sum -c kt-0.2.0-SHA256SUMS.txt
--ignore-missing`, then:

```
tar -xzf kt-0.2.0-linux-x86_64.tar.gz
cd kt-0.2.0-linux-x86_64
install -D -m 755 kt ~/.local/bin/kt   # makes the folder if needed
kt --version
```

The folder you install into (here `~/.local/bin`) must be on your PATH; if it is not, add it, or run `kt` by
its full path.

The folder also holds this guide, `CHANGELOG.md`, `LICENSE`, `recheck_cert.py` and `INSTALL.txt`. The program
is built on GitHub's current Ubuntu image; on a much older distribution its C library may be too old, and
then the program has to be built from source (see the repository,
<https://github.com/Neon-Sparks/kt-twin-prime-search>).

### The certificate checker

`recheck_cert.py` needs Python 3 and the package gmpy2: `python -m pip install gmpy2`. `kt` itself does not
need Python.

### The graphics card

`kt` uses a graphics card **when the graphics driver provides OpenCL**. `kt` looks for the driver's OpenCL library each time it starts; the installer does not install
one. On a PC with no graphics card, or no OpenCL, `kt` runs on the processor. Only record hunts (below) use the
card, from 5,000 digits to about 1,183,600 digits.

## First run

On Windows, open the Start-menu entry **kt**. On Linux, open a terminal in the folder where you want your
results kept, for example your home folder.

A hunt writes its files into a folder `kt-results` inside the folder you start it from, and makes that folder
the first time. Its first line names the folder (`results folder: …`). See
[Where files are written](#where-files-are-written).

### 1. Which graphics cards are there?

```
kt devices
```

prints one line per card, in the form `card 0: <name> (<maker>), <memory> MB`. With no card or no OpenCL it prints `no graphics card found (no OpenCL library,
or no graphics card behind it)`. That is not an error: `kt` then runs on the processor.

### 2. Does the card compute right?

```
kt selftest --device gpu
```

checks the card's arithmetic against a model and against GMP (exact arithmetic on the processor), and runs a
short series of whole checked tests with one word changed on purpose, to see that the check catches it. It
prints what it checks and ends with `self-test passed (… s)`. Any failure ends with `kt: error: self-test of
the graphics card failed: …` and exit code 1; so does a PC with no card. With several cards, add `--card N`
(the number from `kt devices`).

Skip this step on a PC without a card.

### 3. A five-minute hunt at 10,000 digits

```
kt hunt record --digits 10000 --minutes 5 --tag first_10k
```

This searches 40-bit K at the m that gives about 10,000 digits, for five minutes, and saves everything under
the name `first_10k` in the results folder. The five minutes include the sieve. A begun batch of tests is
finished before the hunt stops, so it may run a little longer. On the PC the figures in this guide were
measured on, one twin at this size is expected every 37 minutes or so on the graphics card and every 3.3 hours
on the processor, so five minutes will most likely end with no twin. That is normal: this run is to see that everything works.

Every line starts with the tag in brackets. The lines, roughly in the order they come (some appear only on the
card or only on the processor):

| Line begins with | What it means |
|---|---|
| `results folder: …` | The folder the record, the sieve file and the certificates go to. |
| `passed: kernels at m = …` | The card's arithmetic was checked at this size before the hunt uses it. |
| `batch trial on <card>: batch B: X tests/s` | A short trial of batch sizes on the card; `<- taken` marks the one used. |
| a few lines of the load trial | On the processor: a trial of about four seconds that picks how many numbers each thread tests at once, and on how many threads. |
| `--device auto: …` | Where the tests run, and if not on the card, the reason in one line. |
| `record mode: K odd in [A, B) (… odd K of 40 bits), m = …, pairs of D-D digits` | The range: which K, which m, and the size of the pairs. |
| `reduce auto resolved to …` | The arithmetic chosen on the processor (`vfft`, `fft` or `special`). |
| `t_test = … s` | The time of one test, measured. The sieve depth is set from it. |
| `sieve A .. B: removed … in … s (…), … survivors, f = …` | One stage of the sieve: pairs with a factor between A and B are removed. The sieve stops when removing a pair costs more than testing it. |
| `depth …: N survivors of …, expected E tests per twin` | The sieve is finished. N pairs are left; on average one twin comes every E tests. |
| `tests on <card> in batches of B …` or `tests run 8 at a time on T threads (…)` | The tests start. |
| `tests X (-1) / Y (+1), R tests/s, -1 primes P, twins T, expected time to next twin ~S s` | Progress, about every 30 seconds. X numbers K·2^m − 1 tested; Y of those were prime, so their K·2^m + 1 was tested too; R tests per second in this session; the average time to the next twin at this rate, in seconds. |
| `twin proven: K*2^m -/+ 1 (D digits)` | A twin was found, proved, and its certificate written and checked again. |
| `stopped: time cap; total … s; record <file>` | Why the hunt stopped and where its record is. Other reasons: `twins target reached`, `test cap`, `interrupted` (Ctrl+C), `survivors exhausted` (every pair of the range was tested; start a new tag with another `--seed`). |

At the end come summary lines:

- `first_10k: T twins, X -1 tests, Y +1 tests, P -1 primes, depth D, S s` — the totals of every session of
  this tag.
- `vfft: … fallbacks, largest error …, … spot checks, … disagreements, …` — the arithmetic's own checks
  (`fft` or `vfft` only). Disagreements must be 0.
- `checked: G Gerbicz checks, F failed, …` — in the checked order. F must be 0.
- one line per twin: `K*2^m -/+ 1 (D digits, proven): certs/<file>.cert`.

Run the same command again and the hunt goes on where it stopped (see [Stopping and
resuming](#stopping-and-resuming)).

Note: `--digits 10000` without `--exact-digits` can give pairs of 9,999 digits, because m is sized for the
largest K of the range. Add `--exact-digits` if every pair must have exactly the size asked for.

## Choosing a size and what to expect

The figures below are the measured ones in the repository (`TESTS.md`, `README.md`, `logs/`). They come from
**one PC**: an Intel i5-11400F processor (6 cores, 12 threads, 65 W) and an NVIDIA GeForce RTX 4070 graphics
card. Other hardware will differ, in either direction.

Twins are found by chance. The wait for one pair can be a small part of the expected time, or several times
it.

**On the processor** (12 threads, time per pair, in runs of three pairs each):

| Size | Time per pair |
|---|---|
| 1,000 digits | about 3 s |
| 2,000 digits | 35 s |
| 3,000 digits | 1 minute (a lucky run) |
| 5,000 digits | 14 minutes |
| 10,000 digits | 2.8 hours (3.3 hours expected) |

Above 20,000 digits the processor is slow in version 0.2.0 (README, tests T39, T40, T43, T47, T48). Leave
`KT_SIMD`, `--threads` and `--reduce` unset: the load trial then picks the setting, and the card is used where it
is faster.

**On the graphics card** (RTX 4070, `kt hunt record --device gpu`, tests T52 and T54):

| Size | Tests per second in the hunt | Expected time to one twin |
|---|---|---|
| 9,999 digits | 122.5 | about 37 minutes; the measured hunt found one in 46.7 minutes |
| 50,000 digits | 4.57 | about 16 days |
| 100,448 digits | 1.10 | about 270 days |
| 200,700 digits | 0.260 | about 12 years |
| 388,342 digits | 0.0555 | about 200 years |
| 500,000 digits | 0.0212 | about 860 years |

The expected times are averages: the hunt's own estimate at the measured rate (`expected time to next
twin`; `TESTS.md` T52, and `logs/t52.log` and `logs/t54.log` converted from seconds). **Finding a twin at
large sizes takes a very long time.** From 200,000 digits up, the expected wait on this PC is years to
centuries.

**The default range can run out.** Without `--k-count`, a hunt takes a range of about 20 expected twins, but at
most 10^9 values of K. From 50,000 digits that holds less than one expected twin. In T52 at 50,000 digits,
1,264,167 pairs were left after the sieve, and one twin was expected every 6,352,429 tests. When a hunt stops
with `survivors exhausted`, start a new tag with another `--seed`, which picks another window of K (see
[the options](#kt-hunt-record-and-kt-hunt-family)).

**Three primes on the card.** In some size bands the card works on shorter numbers by using three primes in
its arithmetic instead of two: about 51,800 to 73,900, 103,600 to 147,900, 207,100 to 295,900 and 414,300 to
591,800 digits, and above about 828,600 digits. It chooses this by itself; you choose nothing. In those bands
a squaring took 63% to 75% of the two-prime time on the RTX 4070 (T55, timed with `kt bench` at 60,000,
125,000, 250,000 and 500,000 digits). A hunt in those bands is expected to gain in about the same
proportion, but no hunt with three primes has been timed yet. The hunt rates in the table above were all
measured with two primes; of their sizes, only 500,000 digits now uses three primes, where the squarings alone
stand for about 0.030 tests per second instead of 0.021.

**What was timed, and what was not.** Whole hunts on the card were timed at the six sizes in the table, from
9,999 to 500,000 digits. Above 500,000 digits no hunt was timed; the card's squarings at 1,000,000 digits were
timed with `kt bench` and checked against GMP (T55). Larger sizes work the same way and were checked for
correctness, not timed: before a hunt uses the card, it checks the card's arithmetic at the hunt's own size,
and every squaring of the first test of each pair is covered by the Gerbicz check. At any size, a twin the hunt finds is
proved by the program and gets a certificate; at large sizes the proof can take hours.

Things that help you choose:

- Start small (5,000 or 10,000 digits) to see a twin found and proved on your own PC.
- `kt time --digits D` times one test of each kind at size D on one thread, in a few seconds to minutes.
- A hunt prints `expected time to next twin` every 30 seconds: run a few minutes at a size, read that line,
  and decide.
- On the card, sizes from 5,000 to about 1,183,600 digits are possible (K below 2^47). Above that, or below
  5,000, the hunt runs on the processor.

## Commands and options

`kt --help`, `kt <command> --help` and `kt hunt record --help` print the same text the tables below are taken
from. Numbers marked *n* may be written as `123`, `1e9`, `2.5e6`, `2^30` or `10^12`.

| Command | What it does |
|---|---|
| `kt hunt record …` | Search for twins K·2^m ± 1 over a range of odd K: sieve, test, prove, certificates, record. The same `--tag` resumes. |
| `kt hunt family …` | Search for twins k·c²·4^e ± 1 over c, for a chosen k (twins of the form kn² ± 1). Processor only. |
| `kt test --k K --m M` | Prove or disprove one pair K·2^M ± 1. |
| `kt time --digits D` | Median seconds of 3 LLR and 3 Proth tests at a size, one thread. |
| `kt bench …` | Time the tests of a file of pairs on the processor, or the card's squarings at a size. |
| `kt sieve record …`, `kt sieve family …` | Run only the sieve and print its stages. |
| `kt devices` | List the graphics cards found (number, name, maker, memory). |
| `kt selftest --device gpu` | Check that the graphics card computes right. Exit code 1 on any failure or with no card. |
| `kt --version`, `kt --help` | The version; the help. |

### kt hunt record and kt hunt family

The range (record):

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size in decimal digits. Required. | |
| `--k-bits B` | Bits of the odd K. | 40 |
| `--k-count` *n* | Number of odd K in the range. | about 20 expected twins, at most 10^9 |
| `--seed S` | Picks the window of K and the order of the tests. | 0 |
| `--exact-digits` | Size m so that every K of the range gives exactly D digits on both sides. Without it, m is sized for the largest K and smaller K can give one digit less. | off |

The range (family):

| Option | Meaning | Default |
|---|---|---|
| `--k K` | k as a number, or `table:D` for the best k of D digits from a table file. Required. | |
| `--digits D` | The size in decimal digits. Required. | |
| `--c-lo` *n*, `--c-hi` *n* | The range of c, from c-lo up to (not including) c-hi. | a range with about 20 expected twins |
| `--seed S` | The order of the tests. | 0 |
| `--table-file FILE` | Another file with the table of k, for `--k table:D`. | the table built into the program (the repository's `results/kt_record.json`) |

How the hunt runs (both modes):

| Option | Meaning | Default |
|---|---|---|
| `--results FOLDER` | Where the record, sieve file and certificates go (see [Where files are written](#where-files-are-written)). | the folder in `KT_RESULTS` if set; else `kt-results` in the current folder |
| `--tag NAME` | Name of the record (`<results>/<NAME>.json`). An existing tag is resumed. Letters, digits, `-`, `_` and `.` only. | `record_<D>d_s<seed>`, or `family_<k>_<D>d_s<seed>` |
| `--twins` *n* | Stop when this many proven twins are recorded (all sessions of the tag). At least 1. | 1, or no twin target when `--minutes` or `--max-tests` is given |
| `--minutes M` | Stop after M minutes of this session, counted from its start; a new tag's timing and sieve are included. A begun batch is finished first; on the card from 200,000 digits it is saved at its next passed check instead. | none |
| `--max-tests` *n* | Stop after exactly this many −1 tests in total. | none |
| `--device auto`, `cpu` or `gpu` | Where the −1 tests run. **auto**: the graphics card where one is found, the hunt is one it can run, it passes its check and it makes more tests per second in its batch trial than the processor in its load trial; otherwise the processor, and one line says why. The two are compared only where the processor's load trial runs; where it does not (for example with `--threads` or `KT_SIMD` set), auto takes the card. **cpu**: the processor. **gpu**: the card `--card` names, for record hunts in the checked order inside the card's table (5,000 to about 1,183,600 digits, K below 2^47); no card, or a failed check, is an error. The device may change when a tag is resumed. | auto |
| `--card N` | With `--device gpu` or `auto`: the card's number in `kt devices`. A number with no card is an error. | 0 |
| `--threads T` | Worker threads. Setting it switches the load trial off. | all logical processors |
| `--depth` *n* or `auto` | Sieve bound. `auto` stops when sieving costs more than testing, at most 2^40. | auto |
| `--batch N` | Pairs per batch. | about 10 s of work, between the threads and 4096 |
| `--reduce M` | The arithmetic: `special` (GMP squaring with the form's own reduction), `generic` (GMP), `fft` (own transform, one number per thread), `vfft` (own transform, 8 numbers per thread with AVX-512, 4 with AVX2) or `auto` (chosen once for a new tag; stored, and a resumed tag must use the same). | auto |
| `--chain C` | The order of the tests: `plain` (the LLR test on the −1 side, with spot checks for fft and vfft), `checked` (vfft or the card: first a Fermat test whose every squaring is covered by the Gerbicz check, then the LLR test only for probable primes) or `auto` (the stored order of an existing tag; for a new one checked with vfft and plain otherwise). Stored; a resumed tag must use the same. | auto |
| `--spot-check` *n* | In the plain order with fft or vfft: test again with `special` about 1 in N of the −1 composites; a disagreement stops the hunt. 0 turns spot checks off. | 100 |
| `--load-trial on` or `off` | on: a new record hunt that auto gives to vfft first runs a trial of about four seconds to pick how many numbers each thread tests and on how many threads. Kept when the tag is resumed. `--threads` or `KT_SIMD` switch it off. | on |

### kt test

| Option | Meaning | Default |
|---|---|---|
| `--k K` | The multiplier K. Required. | |
| `--m M` | The power m. Required. | |
| `--cert FILE` | On a twin, write the certificate to FILE (it is read back and checked again). | none |
| `--reduce M` | `special`, `generic`, `fft`, `vfft` or `auto`. Without `--cert`, a twin found with fft or vfft is checked again with GMP before it is reported. | auto |

The last line is the verdict: `verdict: twin primes, …` or `verdict: not a twin pair`.

### kt time

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size. Required. | |
| `--k K` | The multiplier. | 2^40 − 1 at the record mode's m |
| `--reduce M` | `special`, `generic`, `fft`, `vfft` (seconds per number of a full group) or `auto` (the faster of special and fft at this size). | auto |

### kt sieve record and kt sieve family

The range options are those of the hunt (`--digits`, `--k-bits`, `--k-count`, `--seed`, `--exact-digits`; or
`--k`, `--digits`, `--c-lo`, `--c-hi`, `--seed`, `--table-file`). Also:

| Option | Meaning | Default |
|---|---|---|
| `--to` *n* or `auto` | Sieve bound. Required. | |
| `--threads T` | Threads. | all |
| `--twins` *n* | Under auto: the twins the hunt will want. | |
| `--minutes M` | Under auto, with no `--twins`: the hunt's time budget in minutes. | |
| `--reduce M` | Under auto: the arithmetic the test time is measured with, as in a hunt. | auto |

`kt sieve` writes no files; it prints the stages and the depth a hunt would reach.

### kt bench

On the processor, a file of pairs "K M", one per line (empty lines and lines starting with `#` are skipped):

| Option | Meaning | Default |
|---|---|---|
| `--file FILE` | The file of pairs. | |
| `--side S` | `minus` (LLR of K·2^M − 1), `plus` (Proth of K·2^M + 1) or `fermat` (the checked Fermat test of K·2^M − 1; needs `--reduce vfft`). | |
| `--reduce M` | `special`, `generic`, `fft`, `vfft` or `auto`. | fft |
| `--device cpu` | The processor. | cpu |

On the card: `kt bench --device gpu --digits D` runs 2,000 squarings of a batch after a warm-up, checks them
against GMP, and prints microseconds per squaring per number and the tests per second that stands for.

| Option | Meaning | Default |
|---|---|---|
| `--device gpu` | The card. | |
| `--digits D` | The size. | |
| `--card N` | The card's number in `kt devices`. | 0 |
| `--squarings N` | Squarings per timed run. | 2000 |
| `--primes 2` or `3` | Primes of the transform: 2 (21 bits per digit) or 3 (30 bits per digit). | the table's choice: three primes where they halve the length, and above the two-prime rows |
| `--outer`, `--local`, `--lwg`, `--batch`, `--jw`, `--jlb`, `--jlwg`, `--jtj` | Settings of the card's arithmetic, for tuning (see `kt bench --help`). Each one given replaces the table's. | the table's |

### kt devices and kt selftest

`kt devices` has no options. `kt selftest` has `--device gpu` (required) and `--card N` (default 0).

### Environment variables

`KT_SIMD` = `auto`, `avx512`, `avx2` or `scalar` sets the vector width of the processor's arithmetic for one
run. A hunt started with `vfft` can only be continued on a processor with AVX-512, or AVX2 with FMA.

`KT_RESULTS` = a folder: the results folder of every hunt run without `--results` (see
[Where files are written](#where-files-are-written)).

## Stopping and resuming

- **Stop** a hunt with **Ctrl+C**. It finishes the current batch, writes its record and exits. On the card from
  200,000 digits, where a batch can take many minutes, it stops at the next passed check inside the batch and
  saves the part done (see below).
- **Resume** by running **the same command with the same `--tag`**, with the same results folder: the same
  `--results`, or without it, from the same folder (and the same `KT_RESULTS`). The hunt goes on from where the
  record says.
- A resume must keep the range and method: mode, digits, K bits, range, seed, depth rule and arithmetic. If
  they differ, the hunt refuses (`tag … exists with other settings …; use another tag`) and changes nothing.
  The threads, the batch, the spot checks, the stop options (`--twins`, `--minutes`, `--max-tests`) and the
  device may change.
- The record is also saved about every 60 seconds (at the end of a batch), so after a power cut little is
  lost.
- **The save in the middle of a batch.** On the card from 200,000 digits, where a batch takes minutes, the
  batch is saved in `<results>/<tag>.batch` while it runs, at points where its check has just passed and at
  least 60 seconds apart; a stop (Ctrl+C or the `--minutes` limit) ends the batch at its next passed check and
  saves it. Resumed on the card, the hunt goes on from that point. The record itself holds whole batches only;
  resumed on the processor, that batch starts again from its beginning.
- Below 200,000 digits, and on the processor, `--minutes` does not cut a batch: a begun batch is finished
  first, so a hunt can end a little after its time limit.

## Where files are written

Everything a hunt writes goes into one results folder, and the hunt names it in its first line
(`results folder: …`). The folder is, in this order:

1. the folder given with `--results FOLDER`;
2. else the folder in the environment variable `KT_RESULTS`, if it is set;
3. else a folder `kt-results` in the current folder (the folder the command is started from). The hunt makes
   it the first time.

So the same command started from two different folders writes to two different results folders, and a tag is
resumed only from the folder it was started in (or with the same `--results`). The Start-menu window on
Windows opens in `Documents\kt-results` and sets `KT_RESULTS` to that folder for that window, so hunts
started there write to `Documents\kt-results` itself. A program built from source
and run inside its own repository uses the repository's `results/stage2` instead of rule 3.

The files:

| File | What it is |
|---|---|
| `<tag>.json` | The record: settings, counts, the position reached, and the twins. It is also the checkpoint. |
| `sieve/<tag>.sieve` | The pairs left after the sieve. Needed to resume. |
| `certs/<tag>_<K>_<m>.cert` | One certificate per proven twin. A certificate that fails its own re-check is renamed `….cert.failed`, and the pair is listed as rejected. |
| `<tag>.batch` | A batch saved in the middle (card, from 200,000 digits). Removed once the batch is done. |
| `<tag>.lock` | Present while the hunt runs, so that two runs of one tag cannot clash. |

`kt hunt family --k table:D` reads the table of k built into the program; it needs no file.

`kt test --cert FILE` writes one certificate where you say. `kt devices`, `kt selftest`, `kt time`, `kt bench`
and `kt sieve` write no files.

## Checking a result independently

A certificate is a short text file:

```
format = kt-cert-1
K = 903674398635
m = 33176
minus = K*2^m-1 prime by LLR (Rodseth), x = 9
plus = K*2^m+1 prime by Proth, a = 7
digits = 9999
found = 2026-12-09T17:21:22Z
seconds = 2.6252977161132813
program = kt 0.1.0
```

**With the certificate checker** (Python 3 and gmpy2). The checker is not in the results folder: on Windows it
is in the install folder, on Linux in the folder you unpacked. From inside the results folder, with your own
certificate's name:

```
python "%LOCALAPPDATA%\Programs\kt\recheck_cert.py" certs\<tag>_<K>_<m>.cert     (Windows)
python3 <unpacked folder>/recheck_cert.py certs/<tag>_<K>_<m>.cert              (Linux)
```

A worked example from the repository, which holds the certificate of the first twin found on the card. From the
repository's top folder:

```
python software/recheck_cert.py results/stage2/certs/t52_10k_903674398635_33176.cert
```

The checker prints `OK <file>` or `FAIL <file>: <reason>` for each file, and exits with code 1 if any
fails. It shares no code with `kt`: it repeats Proth's test of K·2^m + 1 with the base a, and the
Lucas–Lehmer–Riesel test of K·2^m − 1 with the start value x, in its own way. It takes longer the larger the
numbers are.

**With PFGW**, an established program that is not part of `kt`: prove the −1 side with an N+1 test and the +1
side with an N−1 test (both are complete proofs for this form):

```
pfgw64 -f0 -tp -q"903674398635*2^33176-1"
pfgw64 -f0 -t -q"903674398635*2^33176+1"
```

Put your own K and m in place of these. `-f0` skips PFGW's own trial factoring; `-tp` is the N+1 test, `-t` the
N−1 test. Both lines should report the number as prime. (The name of the PFGW program can differ on your
system.)

`kt test --k K --m M --reduce generic` also proves a pair again, with GMP only, but it is the same program.

## Troubleshooting

**"no graphics card found (no OpenCL library, or no graphics card behind it)".** `kt` found no OpenCL. Install
or update the graphics driver from the card's maker; that driver provides OpenCL. Some PCs have a card whose
driver has no OpenCL; then `kt` runs on the processor, which is fine. On Linux, two things must be installed:
the OpenCL loader (the library `libOpenCL.so.1`) and the OpenCL part of
the driver from the card's maker.

**The card is refused (`--device auto: …; the hunt runs on the processor`).** The line says why. The usual
reasons, in the program's own words:
- `family hunts run on the processor only` — use `kt hunt record`.
- `the card runs the checked order only` — leave `--chain` and `--reduce` at auto (or use `--chain checked`).
- `… digits … is outside the card's table, which covers 5000 digits to … digits with K below 2^47` — choose a
  size in that range.
- `the graphics card … failed its check at the hunt's size` — see "A failed check" below.
- `the processor makes … tests/s in its load trial, the card … in its batch trial` — the processor is faster
  here, so it is used.

With `--device gpu` the same reasons are errors (`--device gpu: …; use --device cpu`). `no graphics card
number N: M found (numbers start at 0)` means `--card` names a card that `kt devices` does not list.

**A failed check.** `kt selftest` failed, the card failed its check at the hunt's size, or a hunt reports a
failed Gerbicz check or a disagreement. Do not trust results from that card until it is understood. Things to
try: update the graphics driver; make sure the card is not overclocked or overheating; run
`kt selftest --device gpu` again; meanwhile use `--device cpu`. Please report it (below), with the output.

**Resume refused on the processor.** `tag … uses the checked order, which at this size needs the graphics card
(or a processor whose vector chain takes the size): resume it with --device gpu (the record is unchanged)`.
The tag was started on the card at a size the processor's fast chain does not take. Resume it with
`--device gpu`, on a PC with a card. The record is not changed by the refusal.

**A resume starts from the beginning, or the files are not where you expected.** The hunt looks for the tag
in its results folder, which without `--results` depends on the folder you start it from. Read the
`results folder: …` line, and start the hunt from the same folder as before, or give `--results`.

**"tag … exists with other settings".** You changed the range or method of an existing tag. Use the old
options, or a new `--tag`.

**"lock file … exists".** Another run of this tag may be going. If none is (for example after a crash or a
killed window), delete the `.lock` file the message names, and start again.

**A vfft tag on another processor.** A hunt started with `vfft` can only be continued on a processor with
AVX-512, or AVX2 with FMA.

**`kt` is not found (Windows).** Open a new command window after installing, or use the Start-menu entry
**kt**, which always finds it. If you did not add `kt` to the PATH, run it as
`"%LOCALAPPDATA%\Programs\kt\kt.exe"`.

## Reporting a find

When a hunt finds a twin, the certificate is already in `certs/` of the results folder. Before you tell anyone:

1. Check the certificate with `recheck_cert.py`, and if you can, with PFGW as shown above.
2. Keep the record (`<tag>.json`) and the certificate together.

**Announcing a find is your own choice.** `kt` sends nothing anywhere, and nobody learns of your find unless
you say so. Whether, when and where to announce it is up to you. If you want
the author of `kt` to know, open an issue on the repository's
[Issues page](https://github.com/Neon-Sparks/kt-twin-prime-search/issues) with the pair, the size and the
certificate. Please report failed checks and other problems there too, with the command and its output.

## Versions and updates

- `kt --version` prints the version. Certificates name the version that wrote them (`program = kt 0.2.0`).
- What changed in each version is in `CHANGELOG.md` and on the Releases page.
- Versions 0.x are pre-releases.
- **To update on Windows**, run the new installer; it replaces the old version in place. Your `kt-results`
  folder is kept. With the zip, unpack the new one over the old folder or into a new one. **On Linux**,
  install the new `kt` over the old one.
- If a resume is refused after an update, the message says why; a refused resume does not change the record.
- To build from source, see the repository: <https://github.com/Neon-Sparks/kt-twin-prime-search>.
