# kt user guide (version 0.3.0)

This guide is for someone who has never used `kt`. It matches version 0.3.0. Type `kt --version` to see which
version you have.

Contents: [What it does](#what-kt-does-and-what-it-does-not) ·
[Install](#install) · [The window](#the-window) · [Kinds of prime](#kinds-of-prime) ·
[First run on the command line](#first-run-on-the-command-line) ·
[Choosing a size](#choosing-a-size-and-what-to-expect) ·
[Commands and options](#commands-and-options) · [Stopping and resuming](#stopping-and-resuming) ·
[Where files are written](#where-files-are-written) · [Checking a result](#checking-a-result-independently) ·
[Troubleshooting](#troubleshooting) · [Known limits](#known-limits) · [Reporting a find](#reporting-a-find) ·
[Versions and updates](#versions-and-updates)

## What kt does, and what it does not

`kt` looks for large **primes of the form K·2^m − 1 and K·2^m + 1**, alone or in groups. K is an odd whole
number, and 2^m means 2 multiplied by itself m times. The groups are called **kinds**: twin primes (two primes
that differ by 2), single primes, pairs, triples, chains and bi-twins. There are nine kinds; see
[Kinds of prime](#kinds-of-prime). Twin primes are the default.

For every kind, `kt`:

- takes a range of odd numbers K and a power m that gives the size you ask for, in decimal digits;
- **sieves** the range: removes every K where one of the numbers of the group has a small factor, so it
  cannot be prime;
- **tests** the K that are left, one after another in a random order fixed by a seed (a number you may
  choose);
- **proves** every group where all the numbers pass: the Lucas–Lehmer–Riesel test (LLR) for a number
  K·2^m − 1 and Proth's test for a number K·2^m + 1. Both are complete proofs for numbers of this form;
- writes a **certificate** for every proven group: a short text file with what is needed to check the proof
  again. A separate small Python program checks a certificate without using any of `kt`'s code.

It runs the tests on the processor, or on a graphics card when the graphics driver provides OpenCL (see
[The graphics card](#the-graphics-card)).

You can use it through **a window** (`kt gui`, the easiest way to start) or by typing commands in a terminal.
Both do the same work: the window runs the same `kt` commands you could type.

What it does not do:

- It does not search other forms of primes than those listed in [Kinds of prime](#kinds-of-prime).
- It does not send anything anywhere. It makes no network connections. The window is a page served on your
  own PC only, and it loads nothing from the internet. What you find stays on your PC until you decide
  otherwise.
- It does not promise a find. Large primes of these kinds are rare. At large sizes a search on one PC is
  expected to take years (see [Choosing a size](#choosing-a-size-and-what-to-expect)).
- Version 0.3.0 is a pre-release. It is checked and tested, but it is still being developed.

## Install

The downloads are on the repository's
[Releases page](https://github.com/Neon-Sparks/kt-twin-prime-search/releases). Each release has a file
`kt-<version>-SHA256SUMS.txt` with the SHA-256 of every download, so you can check a file before you use it.

`kt` needs a 64-bit (x86-64) PC. Its fastest arithmetic on the processor needs a processor with AVX-512, or
AVX2 with FMA (sets of instructions that most processors of recent years have); without them it still runs,
more slowly.

### Windows

**With the installer** (`kt-0.3.0-windows-x86_64-setup.exe`):

1. Run the installer. It does not need administrator rights. It installs for your user only, into
   `%LOCALAPPDATA%\Programs\kt`.
2. Leave "Add kt to my PATH" ticked if you want to type `kt` in any command window. Command windows that
   were already open do not see the change; open a new one.
3. The installer makes a folder `kt-results` in your Documents folder, and these Start-menu entries:
   - **kt** opens [the window](#the-window).
   - **kt command line** opens a command window in `kt-results`, with `kt` ready to use and a short welcome
     text.
   - **kt user guide** opens this guide; **Uninstall kt** removes the program.
4. At the end the installer offers to open the window at once.

Installed files: `kt.exe`, this guide (`USER_GUIDE.md`), `PROGRESS_JSON.md` (the machine-readable output, for
people who write their own front end), `CHANGELOG.md`, the licence (`LICENSE.txt`), the certificate checker
(`recheck_cert.py`) and `welcome.cmd` (the welcome text). If the build needed other DLLs, they are beside
`kt.exe`. No OpenCL library is installed.

To remove `kt`: Windows Settings → Apps, or the Start-menu entry "Uninstall kt". The uninstaller also takes
`kt` off your PATH. It does not delete `kt-results`: your records and certificates stay.

**Without the installer** (`kt-0.3.0-windows-x86_64.zip`): unpack the zip anywhere and run `kt.exe` from that
folder (`kt gui` for the window). Nothing is written to the registry, and nothing is added to the PATH.

Windows may warn that the installer or `kt.exe` comes from an unknown publisher, because the files are not
signed. Check the file's SHA-256 first if you want to be sure it is the published file:
`certutil -hashfile kt-0.3.0-windows-x86_64-setup.exe SHA256`, and compare with the SHA-256 file.

### Linux

Download `kt-0.3.0-linux-x86_64.tar.gz`, check it with `sha256sum -c kt-0.3.0-SHA256SUMS.txt
--ignore-missing`, then:

```
tar -xzf kt-0.3.0-linux-x86_64.tar.gz
cd kt-0.3.0-linux-x86_64
install -D -m 755 kt ~/.local/bin/kt   # makes the folder if needed
kt --version
```

The folder you install into (here `~/.local/bin`) must be on your PATH; if it is not, add it, or run `kt` by
its full path.

The folder also holds this guide, `PROGRESS_JSON.md`, `CHANGELOG.md`, `LICENSE`, `recheck_cert.py` and
`INSTALL.txt` (which also shows how to add a menu entry for the window). The program is built on GitHub's
current Ubuntu image; on a much older distribution its C library may be too old, and then the program has to
be built from source (see the repository, <https://github.com/Neon-Sparks/kt-twin-prime-search>).

The window on Linux opens in your default web browser through `xdg-open`, so a browser and `xdg-open` (part of
most desktops) must be installed.

### The certificate checker

`recheck_cert.py` needs Python 3 and the package gmpy2: `python -m pip install gmpy2`. `kt` itself does not
need Python.

### The graphics card

`kt` uses a graphics card **when the graphics driver provides OpenCL** (a standard way for programs to compute
on a graphics card). `kt` looks for the driver's OpenCL library each time it starts; the installer does not
install one. On a PC with no graphics card, or no OpenCL, `kt` runs on the processor.

Record hunts (the usual hunts, below) of every kind can use the card, from 5,000 digits up to about 75.7
million digits, with K below 2^47. The card tests the first number of each group; the other numbers of a group
are tested on the processor, and only for the few K whose first number is prime. Below 5,000 digits, and for
family hunts, the processor is used.

## The window

The window is the easiest way to use `kt`. Start it:

- **Windows:** the Start-menu entry **kt**, or type `kt gui` in a command window.
- **Linux:** type `kt gui` in a terminal (or add a menu entry as `INSTALL.txt` shows).

`kt gui` starts a small server that serves one page **on this computer only** (at the address 127.0.0.1, which
no other computer can reach), and opens that page as a window of its own: on Windows in Microsoft Edge's app
mode (a window without an address bar), else in your default browser. The page's address holds a random key
(a token) that is new each time `kt gui` starts; without it the page refuses to answer. If `kt gui` is already
running, a second `kt gui` opens the running one.

**Hunts started from the window are programs of their own.** Closing the window does not stop them. Open the
window again to see them. When no window has been open for 10 minutes (`--idle-minutes`), the server ends by
itself; hunts go on. If the page says "kt is not running", the server has ended: start `kt gui` again.

The window has four screens, chosen at the top (or with Alt+1 to Alt+4), and a fifth for a find:

- **New hunt.** Step 1: how many primes together (Single, Double, Triple or Quadruple). Step 2: which form
  (the [kind](#kinds-of-prime)). Then the size in digits, the device (Automatic, the processor, or a graphics
  card), when to stop (after a time, after a number of finds, or not until you stop it), the results folder
  and the name of the hunt (its **tag**, used for its file names). **Check this device** runs the graphics
  card's self-test (under a minute). **More settings** holds the starting point (the seed: a random one for
  each new hunt, so two people rarely search the same numbers; on the command line the seed is 0 unless you
  give your own with `--seed`, which you should do for a real hunt), the bits of K, "exactly this many digits" and
  the processor threads.
  - **Before you start** shows the expected time per find. Finds come by chance; the program knows how many
    numbers it must test, on average, for one find, and divides that by the tests per second it has measured
    on this PC. **Measure speed first** (about 30 seconds) measures that speed. A speed measured at another
    size is scaled, and the panel says so; a speed from another PC is never used.
  - **The same command in a terminal** shows the exact `kt hunt` command the window will run. Typed in a
    terminal, it does the same thing.
- **Running.** The stages (checking the device, measuring speed, sieving, testing, proving), tests done, tests
  per second, the expected time to the next find, finds so far, the time running and the planned end. The
  line under them counts the **checks**: every fast test carries a check (the Gerbicz check) that catches
  calculation errors. **Stop** ends the hunt at the end of the current batch (a group of tests run together)
  and saves it. **Details** shows the hunt's own lines.
- **Hunts and finds.** Every hunt in the results folder, with its kind and size, finds, tests and state.
  **Continue** goes on with a stopped hunt; only the stop rules, the device and the threads can change. A
  hunt's finds are listed below it.
- **A find.** The numbers, how each was proved, and the certificate's path, with buttons to open the results
  folder and copy the numbers. Every find shown is already proved and its certificate checked again.
- **Help.** First steps, how the window works, how the estimate is worked out, the keyboard keys, and the
  version.

The window keeps its results in `Documents\kt-results` on Windows (the `Documents` folder inside your user folder) and in
`~/kt-results` on Linux, unless you choose another folder on New hunt or start it with `--results`. Note that
this differs from the command line, which without `--results` writes to `kt-results` in the folder you start
it from (see [Where files are written](#where-files-are-written)).

**What the window does not have yet:** a Settings screen, a real pause (use Stop, then Continue), running at
low priority, a ready report text for a find, a button to check a certificate again with the separate checker,
and a welcome panel on the first run. For those, use the command line.

## Kinds of prime

`kt kinds` lists the kinds. Choose one with `--kind NAME` on `kt hunt record`, `kt estimate` and `kt sieve
record`, or on New hunt in the window. All numbers have the form K·2^m − 1 or K·2^m + 1, with the same K;
K·2^(m+1) is twice K·2^m.

| Kind (`--kind`) | Numbers | What it is | Proved by | Stop after (besides `--finds`) |
|---|---|---|---|---|
| `twin` (default) | K·2^m − 1, K·2^m + 1 | Twin primes: two primes that differ by 2. | LLR and Proth's test | `--twins` |
| `riesel` | K·2^m − 1 | A single prime just below K times a power of two. | LLR | `--primes` |
| `proth` | K·2^m + 1 | A single prime just above K times a power of two. | Proth's test | `--primes` |
| `sophie` | K·2^m − 1, K·2^(m+1) − 1 | A Sophie Germain pair: a prime p for which 2p + 1 is prime too. | LLR | |
| `cunningham2` | K·2^m + 1, K·2^(m+1) + 1 | A Cunningham pair of the second kind: a prime p for which 2p − 1 is prime too. | Proth's test | |
| `twin-sophie` | K·2^m − 1, K·2^m + 1, K·2^(m+1) − 1 | A twin pair whose lower prime p also has 2p + 1 prime. | LLR and Proth's test | |
| `chain3` | K·2^m − 1, K·2^(m+1) − 1, K·2^(m+2) − 1 | A Cunningham chain of the first kind: three primes, each twice the one before plus 1. | LLR | |
| `chain3-2` | K·2^m + 1, K·2^(m+1) + 1, K·2^(m+2) + 1 | A Cunningham chain of the second kind: three primes, each twice the one before minus 1. | Proth's test | |
| `bitwin` | K·2^m ± 1, K·2^(m+1) ± 1 | A bi-twin chain: two twin pairs, the second at twice the size of the first. | LLR and Proth's test | |

Every kind runs on the processor from 2 digits up, and on the graphics card from 5,000 digits up (the card
tests the first number of each group). Family hunts (`kt hunt family`) search twins only.

How a kind's hunt works: the first number of each K left after the sieve gets a fast test with a check (a
Fermat test, which says "probably prime" or "composite"). Only when the first number is probably prime are the
other numbers tested, and then every number of the group is proved with exact arithmetic (GMP) before the find
is recorded. The more numbers a group has, the rarer it is: at the same size a triple takes far more tests per
find than a single prime. `kt estimate --kind NAME --digits D` and the window's **Before you start** say how
many.

`--finds N` sets the target for any kind; `--twins` (twin) and `--primes` (riesel and proth) are other names
for it. `--finds none` means no target: the hunt runs until you stop it.

## First run on the command line

On Windows, open the Start-menu entry **kt command line**. On Linux, open a terminal in the folder where you
want your results kept, for example your home folder.

A hunt writes its files into a folder `kt-results` inside the folder you start it from, and makes that folder
the first time. Its first line names the folder (`results folder: …`). See
[Where files are written](#where-files-are-written).

### 1. Which graphics cards are there?

```
kt devices
```

prints one line per card, in the form `card 0: <name> (<maker>), <memory> MB`. With no card or no OpenCL it
prints `no graphics card found (no OpenCL library, or no graphics card behind it)`. That is not an error: `kt`
then runs on the processor.

### 2. Does the card compute right?

```
kt selftest --device gpu
```

checks the card's arithmetic against a model and against GMP (exact arithmetic on the processor), and runs a
short series of whole checked tests of K·2^m − 1 and of K·2^m + 1 with one word changed on purpose, to see that
the check catches it. It prints what it checks and ends with `self-test passed (… s)`. Any failure ends with
`kt: error: self-test of the graphics card failed: …` and exit code 1; so does a PC with no card. With several
cards, add `--card N` (the number from `kt devices`).

Skip this step on a PC without a card.

### 3. A five-minute hunt at 10,000 digits

```
kt hunt record --digits 10000 --minutes 5 --tag first_10k
```

This searches for twins with 40-bit K at the m that gives about 10,000 digits, for five minutes, and saves
everything under the name `first_10k` in the results folder. The five minutes include the sieve. A begun batch
of tests is finished before the hunt stops, so it may run a little longer. On the PC the figures in this guide
were measured on, one twin at this size is expected every 37 minutes or so on the graphics card and every 3.3
hours on the processor, so five minutes will most likely end with no twin. That is normal: this run is to see
that everything works.

For another kind, add `--kind`. This one finds two single primes of 1,000 digits in a few seconds:

```
kt hunt record --kind riesel --digits 1000 --primes 2
```

Every line starts with the tag in brackets. The lines, roughly in the order they come (some appear only on the
card, only on the processor, or only for some kinds):

| Line begins with | What it means |
|---|---|
| `results folder: …` | The folder the record, the sieve file and the certificates go to. |
| `passed: kernels at m = …` | The card's arithmetic was checked at this size before the hunt uses it. |
| `batch trial on <card>: batch B: X tests/s` | A short trial of batch sizes on the card; `<- taken` marks the one used. |
| a few lines of the load trial | On the processor: a trial of about four seconds that picks how many numbers each thread tests at once, and on how many threads. |
| `--device auto: …` | Where the tests run, and if not on the card, the reason in one line. |
| `kind riesel: K*2^m-1; record mode: K odd in [A, B) (… odd K of 40 bits), m = …, numbers of D-D digits` | The kind and the range: which K, which m, and the size of the numbers. For twins the line begins `record mode:` and says `pairs of D-D digits`. |
| `kind …: the checked Fermat test of …` | How the kind's numbers are tested and proved (kinds other than twin). |
| `reduce auto resolved to …` | The arithmetic chosen on the processor (`vfft`, `fft` or `special`). |
| `t_test = … s` | The time of one test, measured. The sieve depth is set from it. |
| `sieve A .. B: removed … in … s (…), … survivors, f = …` | One stage of the sieve: K with a factor between A and B are removed. The sieve stops when removing a K costs more than testing it. |
| `depth …: N survivors of …, expected E tests per twin` | The sieve is finished. N values of K are left (the survivors); on average one find comes every E tests. The last word is the kind's own: twin, prime, pair, triple, chain or bi-twin. |
| `tests on <card> in batches of B …` or `tests run 8 at a time on T threads (…)` | The tests start. |
| `tests X (-1) / Y (+1), R tests/s, -1 primes P, twins T, expected time to next twin ~S s` | Progress of a twin hunt, about every 30 seconds. X numbers K·2^m − 1 tested; P of those were prime, so their K·2^m + 1 was tested too (Y); R tests per second in this session; the average time to the next twin at this rate, in seconds. |
| `tests X, R tests/s, P primes, expected time to next prime ~S s` | Progress of a single-prime hunt (riesel, proth). |
| `tests X of K*2^m-1 and Y of later members, R tests/s of K*2^m-1, P of them prime, F pairs, …` | Progress of a pair, triple, chain or bi-twin hunt: X tests of the first number, Y tests of the other numbers ("members") of the group. After the first window it begins `window W, survivor S of N;`. |
| `twin proven: K*2^m -/+ 1 (D digits)` | A find was proved, and its certificate written and checked again. Other kinds say `prime proven:`, `pair proven:`, `triple proven:`, `chain proven:` or `bi-twin proven:`. |
| `window W: K odd in [A, B) …` | Every survivor of the range was tested: the hunt goes on in the next range ("window") of K by itself. See [`--next-window`](#kt-hunt-record-and-kt-hunt-family). |
| `control file …: stopping after this batch …` | The hunt was asked to stop through its control file (see [Stopping and resuming](#stopping-and-resuming)), for example by the window's Stop button. |
| `stopped: time cap; total … s; record <file>` | Why the hunt stopped and where its record is. Other reasons: `twins target reached` or `target of finds reached`, `test cap`, `interrupted` (Ctrl+C or the control file), `survivors exhausted` (every K of the range was tested, and the hunt does not take a next window: you gave `--k-count`, or `--next-window off`), `no next window` (every odd K of the chosen bits has been searched, or the next window does not suit the device; the line before says which). |

At the end come summary lines:

- For twins: `first_10k: T twins, X -1 tests, Y +1 tests, P -1 primes, depth D, S s`. For a single-prime
  kind: `<tag>: F primes, X tests, depth D, S s`. For the other kinds: `<tag>: F pairs, X tests of the first
  member K*2^m-1 (P prime), Y tests of later members, depth D, S s`. These are the totals of every session of
  this tag.
- After a move to a later window: `<tag>: in window W of K (…), the first window […)`.
- On the processor with `fft` or `vfft`: `vfft: … fallbacks, largest error …` and, for twins, the spot checks
  and their disagreements. Disagreements must be 0.
- On the card instead: `<card name>: batch B, R tests/s in its batch trial, arithmetic …`.
- `checked: G Gerbicz checks, F failed, …` — in the checked order. F must be 0.
- one line per find: `K*2^m -/+ 1 (D digits, proven): certs/<file>.cert`.

Run the same command again and the hunt goes on where it stopped (see [Stopping and
resuming](#stopping-and-resuming)).

Note: `--digits 10000` without `--exact-digits` can give numbers of 9,999 digits, because m is sized for the
largest K of the range. Add `--exact-digits` if every number must have exactly the size asked for. (The window
ticks this by default.)

## Choosing a size and what to expect

The figures below are the measured ones in the repository (`TESTS.md`, `README.md`, `logs/`). They come from
**one PC**: an Intel i5-11400F processor (6 cores, 12 threads, 65 W) and an NVIDIA GeForce RTX 4070 graphics
card. Other hardware will differ, in either direction. They are for **twins**; the other kinds need more or
fewer tests per find (see [Kinds of prime](#kinds-of-prime)), and `kt estimate` or the window's **Before you
start** gives the figure for a kind and size.

Finds come by chance. The wait for one can be a small part of the expected time, or several times it.

**Twins on the processor** (12 threads, time per pair, in runs of three pairs each):

| Size | Time per pair |
|---|---|
| 1,000 digits | about 3 s |
| 2,000 digits | 35 s |
| 3,000 digits | 1 minute (a lucky run) |
| 5,000 digits | 14 minutes |
| 10,000 digits | 2.8 hours (3.3 hours expected) |

Above 20,000 digits the processor is slow (README, tests T39, T40, T43, T47, T48). Leave `KT_SIMD`, `--threads`
and `--reduce` unset: the load trial then picks the setting, and the card is used where it is faster.

**Twins on the graphics card** (RTX 4070, `kt hunt record --device gpu`, tests T52 and T54):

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

**Other kinds, checked short** (test T56, 10 December 2026, on the development code of that day). Every kind
was run to finds on the processor (single primes at 5,000 digits, pairs and twins at 2,000, triples and chains
at 300, bi-twins at 120 digits) and on the card at 5,000 digits (riesel, proth, twin, sophie, cunningham2).
All 54 finds were proven, all 54 certificates passed the separate checker, and the program PFGW proved every
one of their 102 numbers again. There was no failed check. For the triples, chains and bi-twins, where no find
was expected in minutes at 5,000 digits, the card's and the processor's records of the same tests were equal
in every count. The card was in use by other work during the test, so its rates are rough and are not given
here.

**The range moves on by itself.** Without `--k-count`, a hunt takes a range ("window") of about 20 expected
finds, but at most 10^9 values of K. From 50,000 digits that holds less than one expected twin. When every K
left after the sieve is tested, the hunt sieves the next window of K (next to the one before, sieved to the
same depth) and goes on under the same tag and in the same record. It stops with `no next window` when every
odd K of the chosen bits has been searched, or when the next window's K do not suit the device; the line before
says which. With `--k-count`, or `--next-window off`, it stops with
`survivors exhausted` instead; then run the same command with `--next-window on` added to go on in the next
window under the same tag.

**Three primes on the card.** In some size bands the card works on shorter numbers by using three primes in
its arithmetic instead of two: about 51,800 to 73,900, 103,600 to 147,900, 207,100 to 295,900, 414,300 to
591,800, 828,600 to 1,183,700 and 1,657,200 to 2,367,400 digits, and above about 3.3 million digits. It chooses
this by itself; you choose nothing. In the four bands below 600,000 digits a squaring took 63% to 75% of the two-prime time on the RTX
4070 (T55, timed with `kt bench` at 60,000, 125,000, 250,000 and 500,000 digits); the bands above were not compared. A hunt in those bands is
expected to gain in about the same proportion, but no hunt with three primes has been timed yet. The hunt
rates in the table above were all measured with two primes; of their sizes, only 500,000 digits now uses three
primes, where the squarings alone stand for about 0.030 tests per second instead of 0.021.

**What was timed, and what was not.** Whole hunts on the card were timed at the six sizes in the table, from
9,999 to 500,000 digits (T52, T54). The card's squarings at 1,000,000 digits were timed with `kt bench` and
checked against GMP (T55). The card's table reaches sizes up to about 75.7 million digits; whole tests at the
largest sizes take very long on the test PC and were not run. The settings of the card's arithmetic above
about 1.2 million digits are not tuned, and those sizes were checked for correctness only, with short runs
against the model and GMP at the smallest size of each setting; no times are given for them. Before a hunt
uses the card, it checks the card's arithmetic at the hunt's own size, and every squaring of the first test of
each candidate is covered by the Gerbicz check. At any size, a find is proved by the program and gets a
certificate; at large sizes the proof can take hours.

Things that help you choose:

- Start small (5,000 or 10,000 digits for twins; 1,000 digits for single primes) to see a find made and proved
  on your own PC.
- `kt estimate --kind NAME --digits D` measures this PC's speed in a few seconds and prints the expected time
  per find and the chance of a find in a day, a week and 30 days. The window's **Before you start** does the
  same.
- `kt time --digits D` times one LLR test and one Proth test at size D on one thread, in a few seconds to
  minutes.
- A hunt prints `expected time to next …` every 30 seconds: run a few minutes at a size, read that line, and
  decide.
- On the card, sizes from 5,000 to about 75.7 million digits are possible (K below 2^47). Below that, the hunt
  runs on the processor.

## Commands and options

`kt --help`, `kt <command> --help` and `kt hunt record --help` print the same text the tables below are taken
from. Numbers marked *n* may be written as `123`, `1e9`, `2.5e6`, `2^30` or `10^12`.

| Command | What it does |
|---|---|
| `kt gui` | Open [the window](#the-window). |
| `kt kinds` | List the [kinds](#kinds-of-prime): name, how many numbers, and what is searched for. |
| `kt hunt record …` | Search for finds of a kind over a range of odd K: sieve, test, prove, certificates, record. The same `--tag` resumes. |
| `kt hunt family …` | Search for twins k·c²·4^e ± 1 over c, for a chosen k (twins of the form kn² ± 1). Twins only, processor only. |
| `kt estimate --digits D` | Expected tests and time per find, and the chance of finds in a time. Writes no file. |
| `kt hunts` | List the hunts in a results folder: tag, kind, size, state, tests, finds and last activity. |
| `kt prove --kind NAME --k K --m M` | Prove or disprove every number of a kind for one K and m; with all prime, write a certificate. |
| `kt test --k K --m M` | Prove or disprove one twin pair K·2^M ± 1 (`kt prove` takes every kind). |
| `kt time --digits D` | Median seconds of 3 LLR and 3 Proth tests at a size, one thread. |
| `kt bench …` | Time the tests of a file of numbers on the processor, or the card's squarings at a size. |
| `kt sieve record …`, `kt sieve family …` | Run only the sieve and print its stages. |
| `kt devices` | List the graphics cards found (number, name, maker, memory). |
| `kt selftest --device gpu` | Check that the graphics card computes right. Exit code 1 on any failure or with no card. |
| `kt --version`, `kt --help` | The version; the help. |

`kt kinds`, `kt devices`, `kt hunts`, `kt estimate` and `kt selftest` take `--json` for one JSON document
instead of the lines; `PROGRESS_JSON.md` (beside the guide) describes it.

### kt gui

| Option | Meaning | Default |
|---|---|---|
| `--results FOLDER` | The results folder of the window. | `Documents\kt-results` on Windows, `~/kt-results` elsewhere |
| `--no-open` | Open no window; only print the address (for example to open it through an SSH tunnel). | off |
| `--port N` | The port to listen on, on 127.0.0.1. | a free one |
| `--idle-minutes M` | End the server this many minutes after the last page closed; 0: never. Hunts go on. | 10 |

`kt gui` prints the address (with its token) and the results folder, then keeps running until it is idle, or
until you close its console window or press Ctrl+C there.

### kt hunt record and kt hunt family

The range (record):

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size in decimal digits. Required. | |
| `--kind NAME` | What is searched for: `twin`, `riesel`, `proth`, `sophie`, `cunningham2`, `twin-sophie`, `chain3`, `chain3-2` or `bitwin` (see [Kinds of prime](#kinds-of-prime)). A tag is resumed only with its own kind. | twin |
| `--k-bits B` | Bits of the odd K. | 40 |
| `--k-count` *n* | Number of odd K in the (first) range. Giving it turns the next window off unless `--next-window on`. | about 20 expected finds, at most 10^9 |
| `--seed S` | Picks the window of K and the order of the tests. | 0 |
| `--exact-digits` | Size m so that every K of the range gives exactly D digits. Without it, m is sized for the largest K and smaller K can give one digit less. | off |
| `--next-window auto`, `on` or `off` | What the hunt does when every survivor of its window is tested and no target or cap is reached. **on**: it sieves the next window of K (as many odd K, next to the windows before: first upwards, then downwards from the first window; to the first window's depth) and goes on with the same tag and record. **off**: it stops with `survivors exhausted`. **auto**: on, unless `--k-count` is given. May change when a tag is resumed. | auto |

The range (family; twins only):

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
| `--finds` *n* or `none` | Stop when this many proven finds are recorded (all sessions of the tag). Works for every kind. `none`: no target; the hunt runs until it is stopped (Ctrl+C, the control file, `--minutes` or `--max-tests`). | 1, or no target when `--minutes` or `--max-tests` is given |
| `--twins` *n* | For kind twin: the same as `--finds`. At least 1. | as `--finds` |
| `--primes` *n* | For kinds riesel and proth: the same as `--finds`. | as `--finds` |
| `--minutes M` | Stop after M minutes of this session, counted from its start; a new tag's timing and sieve are included. A begun batch is finished first; on the card from 200,000 digits it is saved at its next passed check instead. | none |
| `--max-tests` *n* | Stop after exactly this many tests of the first number of each group, in total (for twins the −1 tests). The tests of the other numbers are not counted. | none |
| `--device auto`, `cpu` or `gpu` | Where the tests of the first number run (the proofs, and the tests of the other numbers, run on the processor). **auto**: the graphics card where one is found, the hunt is one it can run, it passes its check and it makes more tests per second in its batch trial than the processor in its load trial; otherwise the processor, and one line says why. The two are compared only where the processor's load trial runs; where it does not (for example with `--threads` or `KT_SIMD` set), auto takes the card. **cpu**: the processor. **gpu**: the card `--card` names, for record hunts in the checked order inside the card's table (5,000 to about 75.7 million digits, K below 2^47); no card, or a failed check, is an error. The device may change when a tag is resumed. | auto |
| `--card N` | With `--device gpu` or `auto`: the card's number in `kt devices`. A number with no card is an error. | 0 |
| `--threads T` | Worker threads. Setting it switches the load trial off. | all logical processors |
| `--depth` *n* or `auto` | Sieve bound. `auto` stops when sieving costs more than testing, at most 2^40. | auto |
| `--batch N` | Candidates per batch. | about 10 s of work, between the threads and 4096 |
| `--reduce M` | The arithmetic: `special` (GMP squaring with the form's own reduction), `generic` (GMP), `fft` (own transform, one number per thread), `vfft` (own transform, 8 numbers per thread with AVX-512, 4 with AVX2) or `auto` (chosen once for a new tag; stored, and a resumed tag must use the same). | auto |
| `--chain C` | The order of the tests: `plain` (twins only: the LLR test on the −1 side, with spot checks for fft and vfft), `checked` (vfft or the card: first a Fermat test whose every squaring is covered by the Gerbicz check, then the LLR or Proth test only for probable primes) or `auto` (the stored order of an existing tag; for a new twin tag checked with vfft and plain otherwise; the other kinds always checked). Stored; a resumed tag must use the same. | auto |
| `--spot-check` *n* | In the plain order with fft or vfft: test again with `special` about 1 in N of the −1 composites; a disagreement stops the hunt. 0 turns spot checks off. | 100 |
| `--load-trial on` or `off` | on: a new record hunt that auto gives to vfft first runs a trial of about four seconds to pick how many numbers each thread tests and on how many threads. Kept when the tag is resumed. `--threads` or `KT_SIMD` switch it off. | on |
| `--progress text` or `json` | `json`: one JSON object per line on standard output for every event of the hunt (described in `PROGRESS_JSON.md`), and the lines for people on standard error. Either way the hunt keeps `<tag>.status.json` up to date and stops when `stop` is written into `<tag>.control`. | text |

Words used above: a **probable prime** is a number that passed the fast Fermat test; it is then proved, or
found to be composite (a "pseudoprime", which is rare). The **Gerbicz check** is a check inside the fast test
that catches calculation errors; a failed check makes the program test the number again. A **spot check**
repeats a test with another method.

### kt estimate

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size. Required. | |
| `--kind NAME` | The kind. | twin |
| `--k-bits`, `--k-count`, `--seed`, `--exact-digits` | The range, as for a hunt. | as for a hunt |
| `--device auto`, `cpu` or `gpu`; `--card N`; `--threads T` | Where the rate is measured (auto: the faster of the two). | auto |
| `--rate R` | Tests per second to use instead of a trial. | |
| `--no-trial` | Measure no rate; the time per find and the chances are then not given. | |
| `--depth` *n* | The sieve depth to work at. | the depth a hunt's automatic rule would reach, predicted |
| `--hours H` | The run time the chance of finds is given for. | 1 day, 1 week and 30 days |
| `--finds` *n* | The finds the chance is of (at least this many). | 1 |
| `--json` | One JSON document instead of the lines. | |

The chance of at least one find in a time t is P = 1 − exp(−t × rate / tests per find). The time to start, to
measure and to sieve is not included.

### kt hunts

`--results FOLDER` (default as for `kt hunt`) and `--json`. The states are: running; ended unexpectedly (no
process holds it, but its record says it was running: a crash or a power cut); stopped, with its reason;
finished (its target was reached); range used up; locked on another computer.

### kt prove

| Option | Meaning | Default |
|---|---|---|
| `--kind NAME` | The kind whose numbers are proved. Required. | |
| `--k K` | The multiplier K (a whole number, 1 or more). An even K is written K'·2^e with K' odd, and e added to m. Required. | |
| `--m M` | The power m of the first number. Required. | |
| `--cert FILE` | Where the certificate goes. | `certs/prove_<kind>_<K>_<m>.cert` in the results folder |
| `--results FOLDER` | The results folder, when `--cert` is not given. | as for `kt hunt` |
| `--reduce M` | `special`, `generic`, `fft`, `vfft` or `auto`. A certificate is checked again with plain GMP whatever it is. | auto |

It prints one line per number (`prime` or `composite`) and a last line beginning `verdict:`. With every number
prime it writes the certificate, reads it back and checks it again with GMP. Example:
`kt prove --kind riesel --k 3 --m 12676` proves the known prime 3·2^12676 − 1 (3,817 digits) in well under a
second.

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

The range options are those of the hunt (`--digits`, `--kind`, `--k-bits`, `--k-count`, `--seed`,
`--exact-digits`; or `--k`, `--digits`, `--c-lo`, `--c-hi`, `--seed`, `--table-file`). Also:

| Option | Meaning | Default |
|---|---|---|
| `--to` *n* or `auto` | Sieve bound. Required. | |
| `--threads T` | Threads. | all |
| `--finds` *n*, `--twins` *n*, `--primes` *n* | Under auto: the finds the hunt will want. | |
| `--minutes M` | Under auto, with no target of finds: the hunt's time budget in minutes. | |
| `--reduce M` | Under auto: the arithmetic the test time is measured with, as in a hunt. | auto |

`kt sieve` writes no files; it prints the stages and the depth a hunt would reach.

### kt bench

On the processor, a file of numbers "K M", one per line (empty lines and lines starting with `#` are skipped):

| Option | Meaning | Default |
|---|---|---|
| `--file FILE` | The file of numbers. | |
| `--side S` | `minus` (LLR of K·2^M − 1), `plus` (Proth of K·2^M + 1) or `fermat` (the checked Fermat test of K·2^M − 1; needs `--reduce vfft`). | |
| `--reduce M` | `special`, `generic`, `fft`, `vfft` or `auto`. | fft |
| `--device cpu` | The processor. | cpu |

On the card: `kt bench --device gpu --digits D` runs 2,000 squarings of a batch after a warm-up, checks them
against GMP, and prints microseconds per squaring per number and the tests per second that stands for. Add
`--side plus` for numbers K·2^m + 1.

| Option | Meaning | Default |
|---|---|---|
| `--device gpu` | The card. | |
| `--digits D` | The size. | |
| `--card N` | The card's number in `kt devices`. | 0 |
| `--squarings N` | Squarings per timed run. | 2000 |
| `--primes 2` or `3` | Primes of the transform: 2 (21 bits per digit) or 3 (30 bits per digit). | the table's choice: three primes where they halve the length, and above the two-prime rows |
| `--outer`, `--local`, `--lwg`, `--batch`, `--jw`, `--jlb`, `--jlwg`, `--jtj` | Settings of the card's arithmetic, for tuning (see `kt bench --help`). Each one given replaces the table's. | the table's |

### kt kinds, kt devices and kt selftest

`kt kinds` and `kt devices` have one option, `--json`. `kt selftest` has `--device gpu` (required), `--card N`
(default 0) and `--json`.

### Environment variables

`KT_SIMD` = `auto`, `avx512`, `avx2` or `scalar` sets the vector width of the processor's arithmetic for one
run. A hunt started with `vfft` can only be continued on a processor with AVX-512, or AVX2 with FMA.

`KT_RESULTS` = a folder: the results folder of every hunt run without `--results` (see
[Where files are written](#where-files-are-written)).

`KT_GUI_DIR` = a folder: the window's settings folder, in place of the usual one (see the files below).

## Stopping and resuming

- **Stop** a hunt with **Ctrl+C**, with the window's **Stop**, or by writing the word `stop` into the file
  `<results>/<tag>.control` (for example `echo stop > first_10k.control` in the results folder, typed in a command window or a Linux
  terminal, not in Windows PowerShell 5, which writes the file in a form the hunt cannot read). Each works
  the same way: the hunt finishes the current batch, writes its record and exits. On the card from 200,000
  digits, where a batch can take many minutes, it stops at the next passed check inside the batch and saves
  the part done (see below).
- **Resume** by running **the same command with the same `--tag`**, with the same results folder: the same
  `--results`, or without it, from the same folder (and the same `KT_RESULTS`). The hunt goes on from where the
  record says. In the window: **Hunts and finds**, then **Continue**.
- A resume must keep the range and method: kind, mode, digits, K bits, range, seed, depth rule and arithmetic.
  If they differ, the hunt refuses (`tag … exists with other settings …; use another tag`) and changes nothing.
  The threads, the batch, the spot checks, the stop options (`--finds`, `--twins`, `--primes`, `--minutes`,
  `--max-tests`), `--next-window` and the device may change.
- The record is also saved about every 60 seconds (at the end of a batch), so after a power cut little is
  lost.
- **The lock.** While a hunt runs, the file `<tag>.lock` names the process and the computer that hold the tag,
  so two runs of one tag cannot clash. If a run crashed or its window was killed, its lock is left behind;
  the next run of the tag sees that the process no longer runs, takes the lock over and says so in one line.
  You do not need to delete it.
- **The save in the middle of a batch.** On the card from 200,000 digits, where a batch takes minutes, the
  batch is saved in `<results>/<tag>.batch` while it runs, at points where its check has just passed and at
  least 60 seconds apart; a stop ends the batch at its next passed check and saves it. Resumed on the card, the
  hunt goes on from that point. The record itself holds whole batches only; resumed on the processor, that
  batch starts again from its beginning.
- Below 200,000 digits, and on the processor, `--minutes` does not cut a batch: a begun batch is finished
  first, so a hunt can end a little after its time limit.

## Where files are written

Everything a hunt writes goes into one results folder, and the hunt names it in its first line
(`results folder: …`). On the command line the folder is, in this order:

1. the folder given with `--results FOLDER`;
2. else the folder in the environment variable `KT_RESULTS`, if it is set;
3. else a folder `kt-results` in the current folder (the folder the command is started from). The hunt makes
   it the first time.

So the same command started from two different folders writes to two different results folders, and a tag is
resumed only from the folder it was started in (or with the same `--results`). The Start-menu entry **kt
command line** on Windows opens in `Documents\kt-results` and sets `KT_RESULTS` to that folder for that
window, so hunts started there write to `Documents\kt-results` itself. The window uses `Documents\kt-results`
on Windows and `~/kt-results` on Linux unless you choose another folder. If your Documents folder has been
moved (for example by OneDrive backup), the window's folder may not be the one the installer made; `kt gui`
prints the folder it uses, and New hunt shows it. A program built from source and run
inside its own repository uses the repository's `results/stage2` instead of rule 3.

The files in the results folder:

| File | What it is |
|---|---|
| `<tag>.json` | The record: settings, counts, the position reached, and the finds. It is also the checkpoint. For every kind, its finds are under the field name `twins` (a name kept from the first record format). |
| `sieve/<tag>.sieve` | The K left after the sieve of the first window. Needed to resume. |
| `sieve/<tag>.w<N>.sieve` | The same for window N, once the hunt has moved on; only the current window's file is kept. |
| `certs/<tag>_<K>_<m>.cert` | One certificate per proven find. A certificate that fails its own re-check is renamed `….cert.failed`, and the find is listed as rejected. |
| `certs/prove_<kind>_<K>_<m>.cert` | A certificate written by `kt prove` without `--cert`. |
| `<tag>.status.json` | The hunt's current state and last progress, rewritten at most every 2 seconds. Read by `kt hunts` and the window. |
| `<tag>.control` | Write `stop` into it to stop the hunt. Removed by the hunt. |
| `<tag>.lock` | Present while the hunt runs; names the process and computer holding it. |
| `<tag>.batch` | A batch saved in the middle (card, from 200,000 digits). Removed once the batch is done. |
| `<tag>.events.jsonl`, `<tag>.gui.log` | For a hunt started from the window: its events (one JSON object per line) and its lines for people. |

The window also keeps two files in its settings folder (`%APPDATA%\kt` on Windows, `~/.config/kt` elsewhere, or
the folder in `KT_GUI_DIR`): `gui.json`, the port and token of the running window (so a second `kt gui` can
open it), and `rates.json`, the test speeds it has measured on this PC.

`kt hunt family --k table:D` reads the table of k built into the program; it needs no file.

`kt test --cert FILE` writes one certificate where you say. `kt devices`, `kt selftest`, `kt time`, `kt bench`,
`kt sieve`, `kt kinds`, `kt estimate` and `kt hunts` write no files.

## Checking a result independently

A certificate is a short text file. A twin's (format `kt-cert-1`):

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

The other kinds write format `kt-cert-2`, with the kind and one line per number:

```
format = kt-cert-2
kind = sophie
K = 881522921715
m = 1950
member = K*2^m-1 prime by LLR (Rodseth), x = 5
member = K*2^(m+1)-1 prime by LLR (Rodseth), x = 11
digits = 600
…
```

**With the certificate checker** (Python 3 and gmpy2). It reads both formats. The checker is not in the
results folder: on Windows it is in the install folder, on Linux in the folder you unpacked. From inside the
results folder, with your own certificate's name:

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
fails. It shares no code with `kt`: it repeats Proth's test of each number K·2^m + 1 with the base a, and the
Lucas–Lehmer–Riesel test of each number K·2^m − 1 with the start value x, in its own way. It takes longer the
larger the numbers are.

**With PFGW**, an established program that is not part of `kt`: prove each −1 number with an N+1 test and each
+1 number with an N−1 test (both are complete proofs for this form):

```
pfgw64 -f0 -tp -q"903674398635*2^33176-1"
pfgw64 -f0 -t -q"903674398635*2^33176+1"
```

Put your own K and m in place of these, one line per number of the find (for K·2^(m+1) − 1 write
`K*2^(m+1)-1` with the number m+1 worked out). `-f0` skips PFGW's own trial factoring; `-tp` is the N+1 test,
`-t` the N−1 test. Every line should report the number as prime. (The name of the PFGW program can differ on
your system.)

`kt prove --kind NAME --k K --m M --reduce generic` (or, for a twin, `kt test --k K --m M --reduce generic`) also
proves a find again, with GMP only, but it is the same program.

## Troubleshooting

**The window does not open.** `kt gui` prints the page's address; open that address in a browser on the same
PC. On Windows the window opens in Microsoft Edge when Edge is found, else in the default browser. On Linux it
needs a browser and `xdg-open`. With `--no-open` it only prints the address.

**The window says "kt is not running".** The server behind the page has ended (it ends itself after 10 minutes
with no window open, or its console window was closed). Hunts go on. Start `kt gui` again.

**"no graphics card found (no OpenCL library, or no graphics card behind it)".** `kt` found no OpenCL. Install
or update the graphics driver from the card's maker; that driver provides OpenCL. Some PCs have a card whose
driver has no OpenCL; then `kt` runs on the processor, which is fine. On Linux, two things must be installed:
the OpenCL loader (the library `libOpenCL.so.1`) and the OpenCL part of the driver from the card's maker.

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

**"tag … exists with other settings".** You changed the range, kind or method of an existing tag. Use the old
options, or a new `--tag`.

**"kind … finds primes: use --primes or --finds, not --twins"** (or the other way round). `--twins` is for
kind twin, `--primes` for riesel and proth; `--finds` works for every kind.

**"tag … is locked by process … on …: another run of this tag is going".** Another run of this tag is going
on this PC. Stop it first, or use another tag. A lock left by a run that no longer runs is taken over by
itself.

**"tag … is locked by kt on another computer".** The results folder is shared with another PC, and a run there
holds the tag. If no run of it is going there, delete the lock file the message names, and start again.

**"lock file … exists: another run of tag … may be going".** The lock file cannot be read (for example one
written by an older version). If no other run is going, delete that file and start again.

**A vfft tag on another processor.** A hunt started with `vfft` can only be continued on a processor with
AVX-512, or AVX2 with FMA.

**`kt` is not found (Windows).** Open a new command window after installing, or use the Start-menu entry
**kt command line**, which always finds it. If you did not add `kt` to the PATH, run it as
`"%LOCALAPPDATA%\Programs\kt\kt.exe"`.

## Known limits

- **Windows: a console window beside the window.** `kt gui` is a command-line program, so started from the
  Start menu it shows a console window too (the installer starts it minimised). That console belongs to the
  page's server: closing it ends the server, not the hunts. This stays until a separate launcher exists.
- **The window** has no Settings screen, no real pause (use Stop, then Continue), no low-priority running, no
  ready report text, no button to check a certificate with the separate checker, and no welcome on the first
  run. Its Help screen says the server ends after 10 minutes even when `--idle-minutes` set another time.
- **Family hunts** (`kt hunt family`) search twins only, on the processor only.
- **Records** keep twin names for some fields for every kind (`twins` for the finds, `pair_digits`,
  `expected_tests_per_twin`), so that older records still read. The twin summary line says "1 twins" after one
  find.
- **Sizes above about 1.2 million digits on the card** use settings that are not tuned, and were checked for
  correctness only (see [Choosing a size](#choosing-a-size-and-what-to-expect)).

## Reporting a find

When a hunt finds something, the certificate is already in `certs/` of the results folder. Before you tell
anyone:

1. Check the certificate with `recheck_cert.py`, and if you can, with PFGW as shown above.
2. Keep the record (`<tag>.json`) and the certificate together.

**Announcing a find is your own choice.** `kt` sends nothing anywhere, and nobody learns of your find unless
you say so. Whether, when and where to announce it is up to you. If you want
the author of `kt` to know, open an issue on the repository's
[Issues page](https://github.com/Neon-Sparks/kt-twin-prime-search/issues) with the numbers, the size and the
certificate. Please report failed checks and other problems there too, with the command and its output.

## Versions and updates

- `kt --version` prints the version. Certificates name the version that wrote them (`program = kt 0.3.0`). The
  window shows it on its Help screen.
- What changed in each version is in `CHANGELOG.md` and on the Releases page.
- Versions 0.x are pre-releases.
- **To update on Windows**, first stop running hunts (Stop in the window, or Ctrl+C) and close the
  window, then run the new installer; it replaces the old version in place and the hunts continue afterwards. Your `kt-results`
  folder is kept. With the zip, unpack the new one over the old folder or into a new one. **On Linux**,
  install the new `kt` over the old one.
- If a resume is refused after an update, the message says why; a refused resume does not change the record.
- To build from source, see the repository: <https://github.com/Neon-Sparks/kt-twin-prime-search>.
