# kt user guide (version 0.7.0)

This guide is for someone who has never used `kt`. It matches version 0.7.0. Type `kt --version` to see which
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

`kt` looks for large **primes of chosen forms**, alone or in groups. What it looks for is called a **kind**.
There are 20 kinds in four families (see [Kinds of prime](#kinds-of-prime)):

- **Multiples of a power of two, plus or minus 1:** numbers K·2^m − 1 and K·2^m + 1, where K is an odd whole
  number and 2^m means 2 multiplied by itself m times. Nine kinds: twin primes (two primes that differ by 2),
  single primes, pairs, triples, chains and bi-twins. Twin primes are the default kind.
- **Powers of a base b:** numbers built on b^(2^n), b multiplied by itself 2^n times. Four kinds: generalised
  Fermat primes and three cyclotomic forms (one of them twins).
- **Sums of a few powers of 2 or 3:** three kinds of single primes: roof primes and the Gaussian and Eisenstein
  Mersenne norms.
- **Spirals on the square and triangular grids:** four kinds of single primes built from a point z = a + b·i of
  the square grid (i is the square root of −1) or z = a + b·ω of the triangular grid (ω is a cube root of 1 other
  than 1), raised to a power L: the Gaussian spiral, its mirror, the Gaussian spiral with a multiplier, and the
  Eisenstein spiral.

For every kind, `kt`:

- takes a range of **candidates** (the K, the b, the k, the p or the a that pick one number or group) that
  gives the size you ask for, in decimal digits;
- **sieves** the range: removes every candidate where one of the numbers of the group has a small factor, so it
  cannot be prime;
- **tests** the candidates that are left, one after another in a random order fixed by a seed (a number you may
  choose);
- **proves** every group where all the numbers pass, with a complete proof for numbers of its form (which
  proof, for each kind, is in [Kinds of prime](#kinds-of-prime)); for the spiral kinds a few numbers lie where
  the proof cannot reach, and they are reported "not proved", not as finds;
- writes a **certificate** for every proven group: a short text file with what is needed to check the proof
  again. A separate small Python program checks a certificate without using any of `kt`'s code.

It runs the tests on the processor, or most of them on a graphics card when the graphics driver provides OpenCL
(see [The graphics card](#the-graphics-card)). Every proof runs on the processor.

You can use it through **a window** (`kt gui`, the easiest way to start) or by typing commands in a terminal.
Both do the same work: the window runs the same `kt` commands you could type.

What it does not do:

- It does not search other forms of primes than those listed in [Kinds of prime](#kinds-of-prime). The
  step-changing spiral |z·(z + 1)···(z + h − 1) − i|² was examined and is not built: its candidates would need a
  sieve of their own, by the roots of a polynomial of degree h modulo each prime, which is a separate piece of
  work.
- It does not send anything anywhere. It makes no network connections. The window is a page served on your
  own PC only, and it loads nothing from the internet. What you find stays on your PC until you decide
  otherwise.
- It does not promise a find. Large primes of these kinds are rare. At large sizes a search on one PC is
  expected to take years (see [Choosing a size](#choosing-a-size-and-what-to-expect)).
- Version 0.7.0 is a pre-release. It is checked and tested, but it is still being developed.

## Install

The downloads are on the repository's
[Releases page](https://github.com/Neon-Sparks/kt-twin-prime-search/releases). Each release has a file
`kt-<version>-SHA256SUMS.txt` with the SHA-256 of every download, so you can check a file before you use it.

`kt` needs a 64-bit (x86-64) PC. Its fastest arithmetic on the processor needs a processor with AVX-512, or
AVX2 with FMA (sets of instructions that most processors of recent years have); without them it still runs,
more slowly.

### Windows

**With the installer** (`kt-0.7.0-windows-x86_64-setup.exe`):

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

**Without the installer** (`kt-0.7.0-windows-x86_64.zip`): unpack the zip anywhere and run `kt.exe` from that
folder (`kt gui` for the window). Nothing is written to the registry, and nothing is added to the PATH.

Windows may warn that the installer or `kt.exe` comes from an unknown publisher, because the files are not
signed. Check the file's SHA-256 first if you want to be sure it is the published file:
`certutil -hashfile kt-0.7.0-windows-x86_64-setup.exe SHA256`, and compare with the SHA-256 file.

### Linux

Download `kt-0.7.0-linux-x86_64.tar.gz`, check it with `sha256sum -c kt-0.7.0-SHA256SUMS.txt
--ignore-missing`, then:

```
tar -xzf kt-0.7.0-linux-x86_64.tar.gz
cd kt-0.7.0-linux-x86_64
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

`recheck_cert.py` needs Python 3. With the package gmpy2 (`python -m pip install gmpy2`) it computes with GMP
and is fast; without it, or with `--no-gmp`, it computes with Python's own integers, which is slower at large
sizes but does not use GMP at all (see [Checking a result independently](#checking-a-result-independently)).
`kt` itself does not need Python.

### The graphics card

`kt` uses a graphics card **when the graphics driver provides OpenCL** (a standard way for programs to compute
on a graphics card). `kt` looks for the driver's OpenCL library each time it starts; the installer does not
install one. On a PC with no graphics card, or no OpenCL, `kt` runs on the processor.

Record hunts (the usual hunts, below) of the nine kinds of K·2^m ± 1 can use the card, from 5,000 digits up to
about 75.7 million digits, with K below 2^47. The card tests the first number of each group; the other numbers
of a group are tested on the processor, and only for the few K whose first number is prime. Below 5,000 digits,
and for family hunts, the processor is used.

Hunts of `gfermat`, `cyclo-plus`, `cyclo-minus` and `cyclo` can also use the card, with `--device gpu`: the card
makes the Fermat tests of their numbers (b^(2^n) + 1, b^(2^n) − b^(2^(n−1)) + 1 and b^(2^n) − b^(2^(n−1)) − 1)
at levels n from 11 to 23, for b up to a limit proved for each n (see
[the card's test for the powers of a base](#the-cards-test-for-the-powers-of-a-base)). The proofs and every b the
card does not take run on the processor. With `--device auto` (the default) these hunts choose between the card
and the processor by a short measurement: see [`--device auto` for the newer kinds](#--device-auto-for-the-newer-kinds).

Hunts of the sparse kinds (`roof`, `gm-norm`, `em-norm`) and the spiral kinds (`gspiral`, `gspiral-mirror`,
`gmult`, `espiral`) can use the card too, with `--device gpu`. The sparse kinds, and `gspiral`, `gspiral-mirror` and
`espiral`, use a path made for their form where its proved bound allows, and the card's general engine (exact
arithmetic modulo any odd number) otherwise; `gmult` uses the general engine, but for its few numbers that are also of `gspiral`'s shape (j a multiple of L). All run under the Gerbicz–Li check:
- the sparse kinds: the card makes the power of each test (a^((N−1)/2), or a^((N−1)/3) for `em-norm`); the base a is
  chosen on the processor as before, and each prime the card reports is recorded only when its certificate is
  written, read back and confirmed with GMP over the whole exponent;
- the spiral kinds: the card makes the probable-prime test (Fermat, base 3); each probable prime it reports is
  confirmed with GMP and then proved on the processor with the elliptic curve, as before.

The card takes numbers from 20 digits (64 bits) up to its general engine's largest number (`kt kinds --json`,
`limits.gpu`), as far as its memory holds them. Smaller numbers of a hunt are tested on the processor: the
card's check needs that size to be a true check. Before the hunt the card is checked against GMP on the hunt's largest numbers, on
the path their tests take (the three-term path or the base-z path) and always on the general engine, its fallback,
and a short trial measures its rate on that path: whole tests where one fits in the trial, else an estimate from
part of a test,
which `kt estimate` gives as `rate_source` `estimated from part of a test` and the window does not keep as a
measured speed. The finds, their positions, the certificates (apart from the lines of the run), the rejections and
the counts of tests and primes are the same as on the processor. These fields may differ: the times; `gerbicz_checks`
(one check per power on the card, one per segment on the processor); `gerbicz_failures`, `fft_fallbacks` and
`max_fft_error` (the card's failed checks, flagged digits and the transform's largest error); `device`, the card the
hunt was made on, kept when it is resumed on the processor (a hunt made on the processor has none); and of each
session `batch`, `simd` (`card`), `device` (the card's name), `card_tests` and `card_to_processor`. `card_tests`
counts the powers the card made and decided (an `em-norm` number may need more than one base) and
`card_to_processor` those it handed to the processor, each counted when its number is applied; a composite that the
choice of the base already decides (a common factor) needs no power and is in neither count. A number the card
refuses, flags or fails is tested on the processor and counted there. An error of the card on one batch (or fewer
answers than numbers) sends that batch to the processor, is said once with its text (a `warning` event with code
`card_error`), and the hunt goes on; after three such errors the rest of that session runs on the processor, said in
one line (code `card_off`). Failed checks stop the hunt as for the kinds of K·2^m ± 1: three numbers in a row, or ten
in a session, end it with an error that says the card is not reliable (each such number was tested again, so its
verdict stands). If the card reports a prime that GMP does not confirm, the hunt stops with an error that says
so: nothing is recorded for that number. With `--device auto` (the default) these hunts choose between the card and
the processor as the next section says.

#### `--device auto` for the newer kinds

For the eleven newer kinds (`gfermat`, `cyclo-plus`, `cyclo-minus`, `cyclo`, `roof`, `gm-norm`, `em-norm`,
`gspiral`, `gspiral-mirror`, `gmult`, `espiral`) `--device auto` prefers the card and takes the processor only where
the card cannot run the hunt or the processor is measurably faster for it:

1. No card found, or the card does not take the hunt's numbers (the same refusals as `--device gpu`; for the powers
   of a base also `--reduce generic`): the processor.
2. Otherwise the processor is measured. First the hunt's tests are timed on one thread, on numbers of the size the card's trial uses: up to three whole
   tests where one takes at most 2 seconds, else a short part of one test (some of its squarings), scaled to the
   whole test and said to be an estimate (`t_test = … (estimated from part of a test: N of about M squarings
   timed, …)`), so that a hunt of any size starts in seconds. The numbers: for the powers of a base the
   window's first b, with the arithmetic a hunt on the processor would take, chosen by the hunt's own rule (the
   program's own checked test of a group of numbers where it is faster, else GMP); for the sparse and spiral kinds the
   window's largest numbers. A hunt whose work ahead (its window where it stops at the window's end, `--max-tests`,
   its target of finds, its time cap) would take the processor less than about ten seconds at the threads over that
   time runs on the processor without trying the card and without measuring anything more, since the card's start-up
   and trial would cost more than it could save. Otherwise one whole test of the same numbers is run on each of the
   hunt's threads at once (where a test takes over 2 seconds, a short part of one on each thread, scaled in the same
   way), and the processor's rate is what the threads make together: a processor with
   fewer cores than threads, or arithmetic held back by memory, makes fewer than the threads times the tests of one
   thread. Where a whole test takes more than 5% of the hunt's predicted time, or the run gives no rate, the rate is
   scaled from one thread (the threads over its time); the line and the record say which (`cpu_rate_source`:
   `measured on the hunt's threads` or `scaled from one thread`, each with `, estimated from part of a test` where
   the time came from part of a test) and why. With
   `--threads 1` the two are the same. For the powers of a base, a hunt that then runs on the processor uses these
   times for its own test time and path instead of timing them again; the sparse and spiral kinds time their own
   tests for the sieve's cost rule (on the window's middle or first numbers) as before.
3. Otherwise the card is checked against GMP and tried as with `--device gpu` (its rate on whole tests where one fits
   in the trial, else estimated from part of a test). The card is taken when it makes at least 90% of the
   processor's tests per second, so a tie or a small difference goes to the card; else the processor. A card that
   fails its check gives the processor.

One line says the choice, both rates and why (`--device auto: the hunt runs on the graphics card …: …` or
`--device auto: …; the hunt runs on the processor`); the `device` event has the rates
([PROGRESS_JSON.md](PROGRESS_JSON.md)), and the session and the record of a tag keep the choice as `device_choice`
(its fields are listed in PROGRESS_JSON.md). A rate estimated from part of a test is said to be one and still decides.

A resumed tag under `--device auto` keeps the device of its last session: the processor, or the card where it still
runs the hunt (else the processor, with the reason). Give `--device cpu` or `--device gpu` to change it. This
applies to records made before this rule (with no `device_choice`) too, and changes one case: a tag made with
`--device gpu` by an earlier version and resumed with `--device auto` (the default) now goes on on the card, where an
earlier version moved it to the processor. A tag made on the processor goes on on the processor, as before.

`kt estimate --device auto` makes the same choice by the same rules (its `--finds` and `--hours` taking the place of
the hunt's target and time cap, and its `--threads`), and says why in `device_choice`. The window, where it estimates
from rates it has stored, applies the same comparison to them (the card at 90% of the processor's rate or more; a
short time cap is too little work for the card).

The choice changes the time of a hunt only: the finds, certificates and counts are those of the processor's hunt
whatever is chosen. Where the card and the processor cross over differs per kind and per PC; the program measures
it for each hunt instead of fixing a size.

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
window again to see them. When no window has been open for a while, the server ends by itself (10 minutes
unless you change it in Settings or start `kt gui` with `--idle-minutes`; Help shows the time in use); hunts go
on. If the page says "kt is not running", the server has ended: start `kt gui` again.

**The first time** the window opens, a welcome panel asks which kind of prime to look for first and where to
keep the results. **Begin** takes your answers; **Skip** keeps twin primes and the usual folder. You can change
both later in Settings.

The window has six screens, chosen at the top or with Alt+1 to Alt+6, and a page for a find:

- **New hunt** (Alt+1). Step 1: how many primes together (Single, Double, Triple or Quadruple). Step 2: which
  form (the [kind](#kinds-of-prime)); the forms are shown under their family's heading. Then the size in
  digits, the device (Automatic, the processor, or a graphics card), when to stop (after a time, after a number
  of finds, or not until you stop it), the results folder and the name of the hunt (its **tag**, used for its
  file names). **Run at low priority** is ticked unless you change it: other programs get the processor first,
  and when nothing else needs it the hunt runs at full speed ("below normal" priority on Windows, nice 10 on
  Linux; the window starts the hunt that way, it is not an option of the command). **Check this device** runs
  the graphics card's self-test (about a minute); the processor has no separate self-test. **More settings**
  holds the starting point (the seed: a random one for each new hunt, so two people rarely search the same
  numbers; on the command line the seed is 0 unless you give your own with `--seed`, which you should do for a
  real hunt), and the size fields of the chosen kind's family: for K·2^m ± 1 the bits of K and "exactly this
  many digits"; for the powers of a base the level n and a range of b; for roof the level m and a range of k;
  for the Gaussian and Eisenstein Mersenne norms a range of p; for the spiral kinds the power L, the row b, the
  multiplier's power j (gmult) and a range of a.
  - **Before you start** shows the expected time per find. Finds come by chance; the program knows how many
    numbers it must test, on average, for one find, and divides that by the tests per second it has measured
    on this PC. **Measure speed first** (about 30 seconds) measures that speed. A speed measured at another
    size is scaled, and the panel says so; a speed from another PC is never used. Where no figure can be
    worked out, the panel says "Not estimated" and why.
  - **The same command in a terminal** shows the exact `kt hunt` command the window will run. Typed in a
    terminal, it does the same thing (low priority aside).
- **Running** (Alt+2). The stages (checking the device, measuring speed, sieving, testing, proving), tests done,
  tests per second, the expected time to the next find, finds so far, the time running and the planned end.
  The line under them counts the **checks**: every fast test carries a check (the Gerbicz check) that catches
  calculation errors. **Stop** ends the hunt at the end of the current batch (a group of tests run together)
  and saves it. **Pause** does the same: kt cannot hold a hunt half-way in memory, so a pause saves and ends
  the hunt's program at the end of its batch; **Resume** starts it again from where it was saved, with the same
  settings (a time limit then counts again from Resume). **Details** shows the hunt's own lines.
- **Hunts and finds** (Alt+3). Two lists. **Hunts**: every hunt in the results folder, with its kind and size,
  finds, tests and state. **Continue** goes on with a stopped hunt (only the stop rules, the device, the
  threads and low priority can change); **New range** starts a hunt with the same settings in a new range when
  a range is used up; **Stop** stops a hunt that is running. **Finds**: every find of every hunt in the folder,
  newest first, with a filter by kind, and whether it has been checked again.
- **A find.** The numbers, how each was proved, and the certificate's name. **Show certificate** shows the
  certificate's text. **Check again** repeats every proof from the certificate twice: with the program's own
  re-check (`kt recheck`), and with the separate checker `recheck_cert.py` when Python 3
  is found (with the gmpy2 package it uses GMP; without it, Python's own integers, which takes minutes for large
  numbers, and the window says which arithmetic was used; with no Python 3 it says so). **Text for reporting this find** is a ready text to copy. There
  are also buttons to open the results folder and copy the numbers. Every find shown is already proved and its
  certificate checked again.
- **Tools** (Alt+4). **Prove a number**: every number of one candidate of a kind, with a certificate when all
  are prime (as `kt prove`). **Estimate**: measure this PC's speed for a kind and size and give the expected
  time per find (as `kt estimate`); the measurement is kept for New hunt. **Check the graphics card**: the
  card's self-test (as `kt selftest --device gpu`).
- **Settings** (Alt+5). The default results folder, device and processor threads for new hunts, low priority,
  light or dark colours (or as the system is set), and the minutes after which the window's server ends with
  no page open (0: never).
- **Help** (Alt+6). First steps, how the window works (with the server's idle time in use), how the estimate
  is worked out, the keyboard keys, and the version.

The window keeps its results in `kt-results` in your Documents folder on Windows (the Documents folder Windows
names, also when it has been moved, for example into OneDrive; it is the folder the installer made) and in
`~/kt-results` on Linux, unless you choose another folder in Settings, on New hunt, or with `kt gui --results`.
Note that this differs from the command line, which without `--results` writes to `kt-results` in the folder
you start it from (see [Where files are written](#where-files-are-written)).

**What the window does not have yet.** Most options of a hunt are not in More settings: the number of K, the
next window, the sieve depth, the arithmetic, the order of the tests, spot checks, the speed trial, the batch,
the vector width and the test cap; family hunts (twins k·n² ± 1) cannot be started from it.
The tools to time one test, to sieve only and to time the card or a file of numbers are not in it. Stopping at
a date and time, pausing while other programs run, running only at set hours and keeping the card free are not
built, nor a pause held in memory. Settings has no list of the speeds measured, no further folders to list and
no choice to run more than one hunt at a time. There is no tray icon; hunts do not continue by themselves after
a shutdown, and nothing starts at log-in. The first run does not look for or check the graphics card. Continue
has no spot checks. The text for reporting a find has no commands for other programs. Help has neither this
guide nor its table of times. For those, use the command line.
On Windows a console window shows beside the window (see [Known limits](#known-limits)).

## Kinds of prime

`kt kinds` lists the kinds, and `kt kinds --json` gives the same with more detail. Choose one with
`--kind NAME` on `kt hunt record` and `kt estimate`, `kt prove` and, for the first family, `kt sieve record`; or
on New hunt in the window.

Words used below. A **member** is one number of a group. The **level** (n or m) is a fixed exponent shared by
the whole range of a hunt. **LLR** is the Lucas–Lehmer–Riesel test. The **N − 1 test** (Pocklington's theorem)
proves a number N prime from the known prime factors of a large part of N − 1; the **N + 1 test** (Morrison's
theorem) does the same with N + 1. **Proth's test** is the N − 1 test when that part is a power of 2.
**Pocklington's test with the prime 3** is the N − 1 test when that part is a power of 3. For every form below
such a part is known (a power of 2, of 3 or of b, whose prime factors are easy to find), so each of these tests
is a complete proof. The spiral kinds have no such part and are proved by an **elliptic-curve proof** (see
[How the spiral kinds are proved](#how-the-spiral-kinds-are-proved)). **GMP** is the library of exact arithmetic
on whole numbers that the program uses on the processor.

| Kind (`--kind`) | Numbers | What it is | Candidate and level | Proved by | Device | Stop after (besides `--finds`) |
|---|---|---|---|---|---|---|
| **Multiples of a power of two, plus or minus 1** | | | | | | |
| `twin` (default) | K·2^m − 1, K·2^m + 1 | Twin primes: two primes that differ by 2. | odd K; m | LLR and Proth's test | processor, card | `--twins` |
| `riesel` | K·2^m − 1 | A single prime just below K times a power of two. | odd K; m | LLR | processor, card | `--primes` |
| `proth` | K·2^m + 1 | A single prime just above K times a power of two. | odd K; m | Proth's test | processor, card | `--primes` |
| `sophie` | K·2^m − 1, K·2^(m+1) − 1 | A Sophie Germain pair: a prime p for which 2p + 1 is prime too. | odd K; m | LLR | processor, card | |
| `cunningham2` | K·2^m + 1, K·2^(m+1) + 1 | A Cunningham pair of the second kind: a prime p for which 2p − 1 is prime too. | odd K; m | Proth's test | processor, card | |
| `twin-sophie` | K·2^m − 1, K·2^m + 1, K·2^(m+1) − 1 | A twin pair whose lower prime p also has 2p + 1 prime. | odd K; m | LLR and Proth's test | processor, card | |
| `chain3` | K·2^m − 1, K·2^(m+1) − 1, K·2^(m+2) − 1 | A Cunningham chain of the first kind: three primes, each twice the one before plus 1. | odd K; m | LLR | processor, card | |
| `chain3-2` | K·2^m + 1, K·2^(m+1) + 1, K·2^(m+2) + 1 | A Cunningham chain of the second kind: three primes, each twice the one before minus 1. | odd K; m | Proth's test | processor, card | |
| `bitwin` | K·2^m ± 1, K·2^(m+1) ± 1 | A bi-twin chain: two twin pairs, the second at twice the size of the first. | odd K; m | LLR and Proth's test | processor, card | |
| **Powers of a base b** | | | | | | |
| `gfermat` | b^(2^n) + 1 | A generalised Fermat prime (b even). | b; n from 1 (`--n`) | the N − 1 test | processor; card at n = 11 to 23 | `--primes` |
| `cyclo-plus` | b^(2^n) − b^(2^(n−1)) + 1 | A cyclotomic prime (the value of the cyclotomic polynomial Φ of order 3·2^n at b). | b; n from 2 | the N − 1 test | processor; card at n = 11 to 23 | `--primes` |
| `cyclo-minus` | b^(2^n) − b^(2^(n−1)) − 1 | The same number minus 2. | b; n from 2 | the N + 1 test | processor; card at n = 11 to 23 | `--primes` |
| `cyclo` | b^(2^n) − b^(2^(n−1)) ± 1 | Cyclotomic twins: both of the two above, two primes that differ by 2. | b; n from 2 | the N − 1 and N + 1 tests | processor; card for both numbers at n = 11 to 23 | `--twins` |
| **Sums of a few powers of 2 or 3** | | | | | | |
| `roof` | 2^(2m) − k·2^m + 1 | A roof prime (k a multiple of 3, below 2^m and below 2^62). | k; m from 2 (`--m`) | Proth's test | processor; card for the tests, from 20 digits | `--primes` |
| `gm-norm` | 2^p ± 2^((p+1)/2) + 1 | A Gaussian Mersenne norm: the norm of (1 + i)^p − 1, p an odd prime. | p (prime) | Proth's test | processor; card for the tests, from 20 digits | `--primes` |
| `em-norm` | 3^p ± 3^((p+1)/2) + 1 | An Eisenstein Mersenne norm: the norm of (1 − ω)^p − 1, p a prime from 5. | p (prime) | Pocklington's test with the prime 3 | processor; card for the tests, from 20 digits | `--primes` |
| **Spirals on the square and triangular grids** | | | | | | |
| `gspiral` | \|(a + b·i)^L − i\|² | A Gaussian spiral prime: z = a + b·i to the power L, minus i, and the square of its size (x² + y² for x + y·i). a and b both even or both odd. | a along a row b; L a power of 2 (`--l`) | an elliptic-curve proof | processor; card for the tests, from 20 digits | `--primes` |
| `gspiral-mirror` | \|(a + b·i)^L + i\|² | The mirror of the Gaussian spiral (plus i in place of minus i), with the same conditions. | a along a row b; L a power of 2 | an elliptic-curve proof | processor; card for the tests, from 20 digits | `--primes` |
| `gmult` | \|(1 + i)^j·(a + b·i)^L − i\|² | The Gaussian spiral with the multiplier (1 + i)^j, j from 1 to 64 (`--j`, default 1); any a and b. | a along a row b; L a power of 2; j | an elliptic-curve proof | processor; card for the tests, from 20 digits | `--primes` |
| `espiral` | Norm((a + b·ω)^L + ω) | An Eisenstein spiral prime, on the triangular grid; Norm(x + y·ω) = x² − x·y + y². | a along a row b; L = 2^k or 3·2^k | an elliptic-curve proof | processor; card for the tests, from 20 digits | `--primes` |

For `gm-norm` and `em-norm` the sign ± is fixed by p: for each p only one of the two numbers can be prime (the
other always has the factor 5, or 7), and the program takes that one. A find shows its sign, for example
2^997 + 2^499 + 1.

**How the size in digits is reached.** You give `--digits D`; each family turns it into its own numbers:

- **K·2^m ± 1:** K has `--k-bits` bits (40 by default) and m is the power that gives D digits. See
  `--exact-digits` below.
- **Powers of a base:** a number has about 2^n × (the digits of b) digits. Without `--n` the program takes the
  smallest level n at which some b below 2^31 reaches D digits, so b is large (about 64 million for 1,000
  digits, at n = 7). With `--n` it takes that level, and b is about 10^(D / 2^n): at `--n 8`, 1,000 digits means
  b near 8,000. The
  hunt searches the band of b whose largest number has exactly D digits, starting at a place picked by the
  seed. With `--n`, `--b-lo` and `--b-hi` you give the range of b yourself, and the range sets the size.
- **roof:** the number is a little below 2^(2m), so m is about D / 0.602 (1,000 digits: m = 1,660). k runs over
  the multiples of 3 whose number has exactly D digits. With `--m`, `--k-lo` and `--k-hi` you give the range.
- **gm-norm and em-norm:** the number is about 2^p (gm-norm) or 3^p (em-norm), so p is about D / 0.301 or
  D / 0.477 (300 digits: p near 997, or near 629). There is one number per prime p, so these hunts **walk
  upwards through the prime p**, and the numbers grow as they go: a window holds as many odd p as give about
  one expected prime, and the numbers in it can span many sizes (at 300 digits the first window spans numbers of
  300 to 416 digits for gm-norm, 300 to 492 for em-norm). The next window carries on above it. With `--p-lo`
  and `--p-hi` you give the range of p.
- **The spiral kinds:** the number has about L times as many digits as a² + b² (for espiral a² − a·b + b²).
  Without `--l` the program takes the largest allowed L that is at most D / 8, so that a² + b² has about 8 to 16
  digits. Without `--b` it takes the least row b whose numbers start at D digits; the hunt then walks along that
  row (b fixed, a growing) through the band of a whose numbers have exactly D digits, starting at a place picked
  by the seed. With `--l`, `--b`, `--a-lo` and `--a-hi` you give the row and the range of a yourself, and the
  range sets the size. For gmult, `--j` sets the multiplier (default 1).

The band of one size can be small. For a twin kind of the powers of a base, a band of exactly 300 digits may
hold fewer candidates than one find needs on average; the hunt then ends with `no next window` and no find. A
smaller or larger size, another `--n`, or a range of b of your own gives it more room.

How a kind's hunt works: the first number of each candidate left after the sieve gets a first test (for most kinds
a Fermat test, which says "probably prime" or "composite"; with the program's own arithmetic it carries a check).
Only when the first number is probably prime are the other numbers tested, and then every number of the group is
proved with exact arithmetic (GMP) before the find is recorded. For roof, gm-norm and em-norm the one test is
itself the proof, and each of its steps is covered by an error check. For the spiral kinds the first test is a
Fermat test with an error check (of the Gerbicz–Li kind), and each probable prime is then proved by the
elliptic-curve proof below. The more numbers a group has, the rarer it is: at the same size a triple takes far
more tests per find than a single prime. `kt estimate --kind NAME --digits D` and the window's **Before you
start** say how many.

**The program's own checked test for the powers of a base.** For `gfermat`, and for the +1 numbers of
`cyclo-plus` and `cyclo`, the processor has the program's own checked test (several numbers at once), used at
levels n from 7 to 16 and up to a limit on b set in the program for each n (about 5 million at n = 7 down to
about 740,000 at n = 16). It needs AVX2 with FMA, or AVX-512. With `--reduce auto`, the default, the hunt times
it against GMP at the start of each run and takes the faster; `--reduce vfft` asks for it, `--reduce generic`
for GMP. Outside its limit, and for every −1 number (`cyclo-minus` and the −1 number of `cyclo`), GMP is used;
a test whose check fails is repeated with GMP. The line `Fermat tests of …`, printed after the sieve, says
which is used and why.

#### The card's test for the powers of a base

With `--device gpu`, a hunt of `gfermat`, `cyclo-plus`, `cyclo-minus` or `cyclo` makes the Fermat tests of its
numbers on the graphics card (for `cyclo`, the +1 number of every b, several at once, and the −1 number of each
b whose +1 number is proved prime), under the same Gerbicz check as the processor's test. The card works
in the digits of base b with exact whole-number arithmetic (no rounding), so a test either gives the right
answer or its check fails. It takes levels n from 11 to 23 and the b in the table below; `kt kinds --json` lists them (`limits.gpu`). Give `--n` and a range of b inside them (for example
`kt hunt record --kind gfermat --n 12 --b-lo 100000 --b-hi 101000 --device gpu`); a hunt whose range the card does
not take is refused with the reason. A b of the range above the limit, and any test whose check fails, is tested
on the processor. Before the hunt the card's test is compared with GMP for 64 steps at the hunt's n and b, and a
short batch trial picks how many numbers it tests at once. From 0.8.0 the trial tries no batch larger than the
tests the hunt can make (the range's b, `--max-tests`, and with a target of finds a generous estimate of the tests
it needs), and each of its rows lasts about a hundredth of the card's predicted time for those tests (between
0.05 s and 1 s); the hunt takes its test time from the trial instead of testing a batch of b first; and a batch
the hunt fills only in part (the last one, or one cut by `--max-tests`) runs on 1, 8 or 64 lanes, the least that
hold it, instead of every lane of the batch (a few fixed counts, so the card builds kernels for few sizes). Without a trial the test time comes from a small group of tests timed after its kernels are built. The proofs are the same as on the processor, and
the record and certificates are the same apart from times and the device; the record's `settings.reduce_resolved`
says `card` when the card made a test in the last run, and each session counts the tests the card made
(`card_tests`, every number's) and those it handed to the processor (`card_to_processor`). From 0.8.0 failed checks of the card
stop the hunt as for the kinds of K·2^m ± 1: three numbers in a row, or ten in a session.

| n | every number: b up to | two-prime arithmetic (two transforms, not three) up to (b^(2^n) + 1 / the +1 cyclotomic number / the −1 cyclotomic number) |
|---|---|---|
| 11 | 2,147,483,647 | 64,723,556 / 63,270,830 / 49,009,372 |
| 12 | 2,147,483,647 | 45,766,464 / 44,739,230 / 34,654,856 |
| 13 | 2,147,483,647 | 32,361,776 / 31,635,408 / 24,504,680 |
| 14 | 2,147,483,647 | 22,883,230 / 22,369,608 / 17,327,422 |
| 15 | 2,147,483,647 | 16,180,886 / 15,817,698 / 12,252,334 |
| 16 | 2,147,483,647 | 11,441,612 / 11,184,798 / 8,663,704 |
| 17 | 2,147,483,647 | 8,090,440 / 7,908,842 / 6,126,160 |
| 18 | 2,147,483,647 | 5,720,804 / 5,592,392 / 4,331,846 |
| 19 | 2,147,483,647 | 4,045,218 / 3,954,414 / 3,063,074 |
| 20 to 23 | 2,147,483,647 | none: three primes only |

A hunt takes b below 2^31 (2,147,483,647; for `gfermat`, which takes even b only, 2,147,483,646). Up to the last
column's limit (n up to 19) the card's transform works modulo two primes. Above that b, and at every n from 20,
the card uses a second kind of exact arithmetic (three primes) that does more work per step but has room for
every b. Whole tests on the card have been compared with GMP up to n = 16 (of the −1 cyclotomic number, at n = 11
to 13); above that the card's arithmetic has been checked against GMP in short pieces (a few steps from the
hardest starting values at every n up to 23; for the −1 cyclotomic number up to n = 20), not by a whole test. At some levels the smallest b go to the
processor: b = 4 at n = 23 for `gfermat`; b = 3 from n = 12 and b = 4 from n = 19 for the +1 cyclotomic number;
b = 3 at every n, b = 4 from n = 19 and b = 5 at n = 23 for the −1 cyclotomic number. Before a hunt the card
is checked against GMP at its n and b for each number it will test (for `cyclo`, the +1 and the −1 number). If
the card stops with an error on a test of the −1 number of `cyclo`, that number is tested on the processor and
the hunt goes on. `kt estimate --kind gfermat … --device gpu` measures the card's rate with the same short trial,
or with `--no-trial` and no `--rate` gives no estimate ("not estimated").

`--finds N` sets the target for any kind; `--twins` (twin, cyclo) and `--primes` (the single-prime kinds) are
other names for it. `--finds none` means no target: the hunt runs until you stop it. Without any of them a hunt
stops after one find; a hunt over a range you give says so in its first lines, and `--finds none` makes it search
the whole range.

### How the spiral kinds are proved

An elliptic curve is a set of points given by an equation such as y² = x³ + A·x + B, and its points can be added
to one another; adding a point to itself again and again brings it back to the start after some number of steps,
the point's **order**. For the spiral numbers the program takes a curve with **complex multiplication** (an extra
symmetry that tells it in advance how many points the curve has when N is prime) and looks for a point whose order
is a product of small known primes and larger than (N^(1/4) + 1)²; such a point can exist only when N is prime
(the theorem of Goldwasser and Kilian). The certificate, format `kt-cm-cert-1`, holds the curve, the point and its
order with its factors; the program checks it before it writes it and again after (and `kt recheck` does so at any
time), and the separate Python checker checks it with code of its own.

A proof costs about forty tests of the same size in short trials; not yet measured in a recorded test.

**"Not proved".** On a few lines of the grid, where c·z^L is a whole number times a unit (c is the multiplier,
(1 + i)^j for gmult and 1 for the other kinds; on the square grid the axes and the diagonals a = ±b; on the
triangular grid six lines through 0), the proof cannot be made unless the power of the ramified prime (1 + i on
the square grid, 1 − ω on the triangular grid) is odd: no point of the curve then has a large enough order (with
gmult, an odd j and an even L the proof is made there too). A probable prime there is reported **not proved**: the
hunt records it in its record (under `rejected`) and counts it (in its last line and in `kt hunts`), writes no
certificate and does not count it as a find.

Which other kind proves such a number:

- On the square grid, with c = 1 (gspiral and gspiral-mirror), these numbers are generalised Fermat numbers
  B^(2^n) + 1, which `kt prove --kind gfermat` proves when B is below 2^32 (on a diagonal B = 2b²). For larger B,
  and for gmult with an even j, no kind of the program covers them. For example 16·11^8 + 1 = |(11 + 11·i)^4 − i|²
  is "not proved" as a spiral number, and `kt prove --kind gfermat --b 242 --n 2` proves it as 242^4 + 1.
- On the triangular grid a hunt (a ≥ 0, b ≥ 1) never visits the line b = 0; the lines it can meet are a = 0,
  a = b, a = 2b and 2a = b. There N = W² ± W + 1 for a whole number W (or a square), and kind `cyclo-plus`
  proves such a number only when it is W² − W + 1 with W a power b^(2^(n−1)).

The program reads this from the number itself: `kt prove` adds a line `other kinds: …` with the command that proves
the number (`kind gfermat proves it: kt prove --kind gfermat --b 242 --n 2`) or `no kind in this program proves it`,
and a hunt's last line does the same for each number it could not prove. For example the probable prime
|(1 + i)^4·(85 + 85·i)^16 − i|² = 2^20·85^32 + 1 is (2^5·85^8)^4 + 1, whose B is above 2^32: no kind proves it.

The spiral kinds run on the processor with GMP, or with `--device gpu` their probable-prime tests on the graphics
card (the proofs stay on the processor; see [the graphics card](#the-graphics-card)). `kt estimate` gives no
estimate for them: no rule for how often these numbers are prime has been checked against a direct count, so it
names the range a hunt would search and stops there (with `--device gpu` it also gives the card's measured rate,
`card_rate`). The step-changing spiral |z·(z + 1)···(z + h − 1) − i|² is not built: its candidates would need a
sieve of their own, which is a separate piece of work.

**Small examples**, to see the new kinds work (add `--results FOLDER` to keep trials apart):

```
kt hunt record --kind gfermat --digits 1000 --primes 1
kt hunt record --kind gfermat --n 8 --b-lo 10000 --b-hi 12000 --primes 1 --reduce vfft
kt hunt record --kind cyclo --digits 120 --finds 1
kt hunt record --kind roof --digits 1000 --primes 1
kt hunt record --kind gm-norm --digits 300 --primes 1
kt hunt record --kind em-norm --digits 300 --primes 1
kt prove --kind cyclo --b 7572 --n 7
kt prove --kind gm-norm --p 113
kt prove --kind em-norm --p 79
kt hunt record --kind gspiral --digits 300 --primes 1
kt hunt record --kind gmult --j 3 --digits 300 --primes 1
kt hunt record --kind espiral --digits 300 --primes 1
kt hunt record --kind gspiral --l 4 --b 118 --a-lo 2 --a-hi 400 --finds none
kt prove --kind gspiral --a 34 --b 118 --l 4
kt prove --kind gmult --a 9090 --b 45475 --l 32 --j 3
kt prove --kind espiral --a 30906 --b 54244 --l 32
kt prove --kind gspiral --a 11 --b 11 --l 4
kt estimate --kind espiral --digits 1000
```

The second line finds 10892^256 + 1 (1,034 digits). The `kt prove` lines prove the
cyclotomic twins 7572^128 − 7572^64 ± 1 (497 digits), the Gaussian Mersenne norm 2^113 − 2^57 + 1 and the
Eisenstein Mersenne norm 3^79 + 3^40 + 1, and write a certificate for each. With the default seed 0, the three
spiral hunts by digits each find and prove a prime of 300 digits; the hunt over the row b = 118 tests the whole
range of a and proves 21 primes of 17 to 21 digits. The spiral `kt prove` lines prove |(34 + 118·i)^4 − i|² (17
digits), |(1 + i)^3·(9090 + 45475·i)^32 − i|² and Norm((30906 + 54244·ω)^32 + ω) (300 digits each), and the next
says "not proved" for the number on the diagonal (see above). The last line says why the spiral kinds are not
estimated and names the range a hunt of 1,000 digits would search.

**What has been checked for the eleven newer kinds.** The program's own tests run hunts of each at small sizes
and compare them with a plain count by GMP: the hunts find exactly the primes the count finds, the program's
own checked test gives GMP's verdicts, and the certificates pass the separate checker. For the spiral kinds the
tests also check that the proof is made exactly where the rule of the lines above allows, that no composite gets
a certificate, that forged and spoiled certificates are refused, and that the program, the separate checker and
an independent prototype agree on several hundred primes of each kind. None of them has been run at large
sizes, so this guide gives no speeds for them. No recorded test has timed them yet.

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
| `processor: X s per test on one thread …` and `processor: Y tests/s on T threads, …` | The newer kinds under `--device auto`: the processor's time on one thread, then the rate the card is compared with and how it was found (measured on the hunt's threads, or scaled from one thread and why). |
| `--device auto: …` | Where the tests run, and if not on the card, the reason in one line. For the newer kinds it also gives both rates where they were measured. |
| `kind riesel: K*2^m-1; record mode: K odd in [A, B) (… odd K of 40 bits), m = …, numbers of D-D digits` | The kind and the range: which K, which m, and the size of the numbers. For twins the line begins `record mode:` and says `pairs of D-D digits`. |
| `kind gfermat: b^(2^n)+1 at n = …; b in [A, B) (…), numbers of D-D digits` | The same for the powers of a base: the level n, the range of b and the size. roof names m and the range of k; gm-norm and em-norm the range of p. |
| `kind …: the checked Fermat test of …`, `kind …: a Fermat test to base 3 of … on the processor …`, `kind … runs on the processor with GMP: …` | How the kind's numbers are tested and proved (kinds other than twin). For the powers of a base the line also says that with `--device gpu` the card makes the Fermat tests at n = 11 to 23; for the sparse and spiral kinds, what the card makes with `--device gpu` and that every prime it reports is confirmed with GMP. |
| `Fermat tests of b^(2^n)+1: …` | Powers of a base: whether the program's own checked test or GMP is used, and why (see [Kinds of prime](#kinds-of-prime)). |
| `reduce auto resolved to …` | The arithmetic chosen on the processor (`vfft`, `fft` or `special`). |
| `t_test = … s` | The time of one test, measured. The sieve depth is set from it. |
| `sieve A .. B: removed … in … s (…), … survivors, f = …` | One stage of the sieve: K with a factor between A and B are removed. The sieve stops when removing a K costs more than testing it. |
| `depth …: N survivors of …, expected E tests per twin` | The sieve is finished. N values of K are left (the survivors); on average one find comes every E tests. The last word is the kind's own: twin, prime, pair, triple, chain or bi-twin. |
| `tests on <card> in batches of B …` or `tests run 8 at a time on T threads (…)` | The tests start. |
| `tests X (-1) / Y (+1), R tests/s, -1 primes P, twins T, expected time to next twin ~S s` | Progress of a twin hunt, about every 30 seconds. X numbers K·2^m − 1 tested; P of those were prime, so their K·2^m + 1 was tested too (Y); R tests per second in this session; the average time to the next twin at this rate, in seconds. |
| `tests X, R tests/s, P primes, expected time to next prime ~S s` | Progress of a single-prime hunt. |
| `tests X of K*2^m-1 and Y of later members, R tests/s of K*2^m-1, P of them prime, F pairs, …` | Progress of a pair, triple, chain, bi-twin or cyclotomic twin hunt: X tests of the first number, Y tests of the other numbers ("members") of the group. After the first window it begins `window W, survivor S of N;`. |
| `twin proven: K*2^m -/+ 1 (D digits)` | A find was proved, and its certificate written and checked again. Other kinds say `prime proven:`, `pair proven:`, `triple proven:`, `chain proven:` or `bi-twin proven:`. |
| `window W: K odd in [A, B) …` | Every survivor of the range was tested: the hunt goes on in the next range ("window") of K (or of b, k or p) by itself. See [`--next-window`](#kt-hunt-record-and-kt-hunt-family). |
| `control file …: stopping after this batch …` | The hunt was asked to stop through its control file (see [Stopping and resuming](#stopping-and-resuming)), for example by the window's Stop button. |
| `stopped: time cap; total … s; record <file>` | Why the hunt stopped and where its record is. Other reasons: `twins target reached` or `target of finds reached`, `test cap`, `interrupted` (Ctrl+C or the control file), `range used up` (every K of the range was tested, and the hunt does not take a next window: you gave `--k-count`, or a range, or `--next-window off`; the record and the JSON say `survivors exhausted`). A spiral hunt adds its count of probable primes not proved and, for each, the command of another kind that proves it, or that no kind of the program does, `no next window` (every odd K of the chosen bits, or every b, k or p of the band of this size, has been searched, or the next window does not suit the device; the line before says which). |

At the end come summary lines:

- For twins: `first_10k: T twins, X -1 tests, Y +1 tests, P -1 primes, depth D, S s`. For riesel and proth:
  `<tag>: F primes, X tests, depth D, S s`. For the other kinds of K·2^m ± 1 and for the powers of a base
  (gfermat, cyclo-plus, cyclo-minus and cyclo): `<tag>: F pairs, X tests of the first member K*2^m-1 (P prime),
  Y tests of later members, depth D, S s`, with the kind's own word and first member, for example
  `<tag>: 1 prime, 418 tests of the first member b^(2^n)+1 (1 prime), 0 tests of later members, depth D, S s`.
  For roof, gm-norm and em-norm:
  `<tag>: F primes, X tests, depth D, C checks of the squarings (0 failed), S s`. These are the totals of every
  session of this tag.
- After a move to a later window: `<tag>: in window W of K (…), the first window […)`.
- On the processor with `fft` or `vfft`: `vfft: … fallbacks, largest error …` and, for twins, the spot checks
  and their disagreements. Disagreements must be 0.
- On the card instead: `<card name>: batch B, R tests/s in its batch trial, arithmetic …`.
- `checked: G Gerbicz checks, F failed, …` — in the checked order. F must be 0.
- one line per find, for example `K*2^m -/+ 1 (D digits, proven): certs/<file>.cert`.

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
start** gives the figure for a kind and size. For the eleven kinds of the other three families no speed has
been measured in a recorded test yet, so there are no figures for them here; `kt estimate` measures one on your
own PC (except for the spiral kinds, which it does not estimate).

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

**Other kinds of K·2^m ± 1, checked short** (test T56, 10 December 2026, on the development code of that day).
Each of the nine was run to finds on the processor (single primes at 5,000 digits, pairs and twins at 2,000, triples and chains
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
`range used up` instead (`survivors exhausted` in the record); then run the same command with `--next-window on` added to go on in the next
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

- Start small (5,000 or 10,000 digits for twins; 1,000 digits for single primes; the examples in
  [Kinds of prime](#kinds-of-prime) for the newer kinds) to see a find made and proved on your own PC.
- `kt estimate --kind NAME --digits D` measures this PC's speed in a few seconds and prints the expected time
  per find and the chance of a find in a day, a week and 30 days. The window's **Before you start** does the
  same.
- `kt time --digits D` times one LLR test and one Proth test of K·2^m ± 1 at size D on one thread, in a few
  seconds to minutes.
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
| `kt hunt record …` | Search for finds of a kind over a range of candidates (odd K, b, k, p or a): sieve, test, prove, certificates, record. The same `--tag` resumes. |
| `kt hunt family …` | Search for twins k·c²·4^e ± 1 over c, for a chosen k (twins of the form kn² ± 1). Twins only, processor only. |
| `kt estimate --digits D` | Expected tests and time per find, and the chance of finds in a time. Writes no file. |
| `kt hunts` | List the hunts in a results folder: tag, kind, size, state, tests, finds and last activity. |
| `kt prove --kind NAME --k K --m M` | Prove or disprove every number of a kind for one candidate (`--b B --n N` for the powers of a base, `--k K --m M` for roof, `--p P` for gm-norm and em-norm, `--a A --b B --l L` and for gmult `--j J` for the spiral kinds); with all prime, write a certificate. |
| `kt recheck FILE` | Check a certificate again with plain GMP, from the certificate's numbers. Writes no file. |
| `kt test --k K --m M` | Prove or disprove one twin pair K·2^M ± 1 (`kt prove` takes every kind). |
| `kt time --digits D` | Median seconds of 3 LLR and 3 Proth tests of K·2^m ± 1 at a size, one thread. |
| `kt bench …` | Time the tests of a file of numbers on the processor, or the card's squarings at a size. |
| `kt sieve record …`, `kt sieve family …` | Run only the sieve and print its stages (kinds of K·2^m ± 1 only). |
| `kt devices` | List the graphics cards found (number, name, maker, memory). |
| `kt selftest --device gpu` | Check that the graphics card computes right. Exit code 1 on any failure or with no card. |
| `kt --version`, `kt --help` | The version; the help. |

`kt kinds`, `kt devices`, `kt hunts`, `kt estimate`, `kt recheck` and `kt selftest` take `--json` for one JSON document
instead of the lines; `PROGRESS_JSON.md` (beside the guide) describes it.

### kt gui

| Option | Meaning | Default |
|---|---|---|
| `--results FOLDER` | The results folder of the window, until it ends. | the folder set in Settings; else `kt-results` in Documents on Windows, `~/kt-results` elsewhere |
| `--no-open` | Open no window; only print the address (for example to open it through an SSH tunnel). | off |
| `--port N` | The port to listen on, on 127.0.0.1. | a free one |
| `--idle-minutes M` | End the server this many minutes after the last page closed; 0: never. Hunts go on. | the window's setting (10 until changed in Settings) |

`kt gui` prints the address (with its token) and the results folder, then keeps running until it is idle, or
until you close its console window or press Ctrl+C there.

### kt hunt record and kt hunt family

The range (record):

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size in decimal digits (of the largest number of a group). Required, except where a range given below sets the size. | |
| `--kind NAME` | What is searched for: `twin`, `riesel`, `proth`, `sophie`, `cunningham2`, `twin-sophie`, `chain3`, `chain3-2`, `bitwin`, `gfermat`, `cyclo-plus`, `cyclo-minus`, `cyclo`, `roof`, `gm-norm`, `em-norm`, `gspiral`, `gspiral-mirror`, `gmult` or `espiral` (see [Kinds of prime](#kinds-of-prime)). A tag is resumed only with its own kind. | twin |
| `--k-bits B` | Kinds of K·2^m ± 1: bits of the odd K. | 40 |
| `--k-count` *n* | Kinds of K·2^m ± 1: number of odd K in the (first) range. Giving it turns the next window off unless `--next-window on`. | about 20 expected finds, at most 10^9 |
| `--seed S` | Picks where the window starts and the order of the tests. | 0 |
| `--exact-digits` | Kinds of K·2^m ± 1: size m so that every K of the range gives exactly D digits. Without it, m is sized for the largest K and smaller K can give one digit less. The powers of a base and roof always give exactly D digits for `--digits D`; gm-norm and em-norm give D digits and more (see [Kinds of prime](#kinds-of-prime)). roof, gm-norm, em-norm and the spiral kinds refuse this option. | off |
| `--n N` | Powers of a base: the level n (1 to 24). | the smallest n at which some b below 2^31 reaches D digits |
| `--b-lo` *n*, `--b-hi` *n* | Powers of a base: the range of b, from b-lo up to (not including) b-hi, below 2^31. Needs `--n`; the range then sets the size. | a window of about 20 expected finds in the band of b with exactly D digits |
| `--m M` | roof: the level m. | the smallest m at which k = 3 gives D digits |
| `--k-lo` *n*, `--k-hi` *n* | roof: the range of k (only multiples of 3 are candidates), below 2^m and 2^62. Needs `--m`; the range then sets the size. | a window of about 20 expected finds in the band of k with exactly D digits |
| `--p-lo` *n*, `--p-hi` *n* | gm-norm and em-norm: the range of p (only primes are candidates; em-norm from 5), below 2^31. The range then sets the size. | from the first odd p whose number has D digits, a window of about one expected find |
| `--l L` | The spiral kinds: the power L (a power of 2 up to 2^24; espiral also 3·2^k). | the largest allowed L at most D / 8 |
| `--b B` | The spiral kinds: the row b of z = a + b·i (or a + b·ω), b ≥ 1. | the least b whose row starts at D digits |
| `--j J` | gmult: the power j of the multiplier (1 + i)^j, 1 to 64. | 1 |
| `--a-lo` *n*, `--a-hi` *n* | The spiral kinds: the range of a, from a-lo up to (not including) a-hi, below 2^31. Needs `--l` and `--b`; the range then sets the size. | a window of the row in the band of a with exactly D digits, placed by the seed |
| `--next-window auto`, `on` or `off` | What the hunt does when every survivor of its window is tested and no target or cap is reached. **on**: it sieves the next window (as many candidates, next to the windows before: first upwards, then downwards from the first window; to the first window's depth) and goes on with the same tag and record. For the powers of a base, roof and the spiral kinds the windows stay inside the band of the size; gm-norm and em-norm go on upwards in p. **off**: it stops with `range used up` (`survivors exhausted` in the record and the JSON). **auto**: on, unless `--k-count`, or a range of b, k, p or a, is given. May change when a tag is resumed. | auto |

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
| `--finds` *n* or `none` | Stop when this many proven finds are recorded (all sessions of the tag). Works for every kind. `none`: no target; the hunt runs until it is stopped (Ctrl+C, the control file, `--minutes` or `--max-tests`) or, for a range you give, until the range is used up. A hunt over a range you give that takes the default says so in its first lines. | 1, or no target when `--minutes` or `--max-tests` is given |
| `--twins` *n* | For kind twin (and cyclo): the same as `--finds`. At least 1. | as `--finds` |
| `--primes` *n* | For the kinds of single primes (riesel, proth, gfermat, cyclo-plus, cyclo-minus, roof, gm-norm, em-norm and the four spiral kinds): the same as `--finds`. | as `--finds` |
| `--minutes M` | Stop after M minutes of this session, counted from its start; a new tag's timing and sieve are included. A begun batch is finished first; on the card from 200,000 digits it is saved at its next passed check instead. | none |
| `--max-tests` *n* | Stop after exactly this many tests of the first number of each group, in total (for twins the −1 tests). The tests of the other numbers are not counted. | none |
| `--device auto`, `cpu` or `gpu` | Where the tests of the first number run. The proofs run on the processor; so do the tests of the other numbers, except for the powers of a base. **auto**: the graphics card where one is found, the hunt is one it can run, it passes its check and it makes more tests per second in its batch trial than the processor in its load trial; otherwise the processor, and one line says why. The two are compared only where the processor's load trial runs; where it does not (for example with `--threads` or `KT_SIMD` set), auto takes the card. **cpu**: the processor. **gpu**: the card `--card` names, for record hunts in the checked order inside the card's table (5,000 to about 75.7 million digits, K below 2^47); no card, or a failed check, is an error. The device may change when a tag is resumed. `gfermat`, `cyclo-plus`, `cyclo-minus` and `cyclo`: gpu runs the Fermat tests of their numbers on the card at n = 11 to 23 inside its limits on b ([the card's test for the powers of a base](#the-cards-test-for-the-powers-of-a-base)). The sparse and spiral kinds: gpu runs the powers of their tests on the card, on a path made for the form where its proved bound allows and on the general engine otherwise ([the graphics card](#the-graphics-card)), refused when the window has a number above its largest one, when the window has no number for the card to test, or when the card fails its check against GMP before the hunt. For these eleven kinds auto measures the processor (one test on each of the hunt's threads at once) and the card's short trial and takes the faster, the card when it makes at least 90% of the processor's rate; a resumed tag keeps the device of its last session ([`--device auto` for the newer kinds](#--device-auto-for-the-newer-kinds)). | auto |
| `--card N` | With `--device gpu` or `auto`: the card's number in `kt devices`. A number with no card is an error. | 0 |
| `--threads T` | Worker threads. Setting it switches the load trial off. | all logical processors |
| `--depth` *n* or `auto` | Sieve bound. For K·2^m ± 1, `auto` stops when sieving costs more than testing, at most 2^40. For the other three families `auto` (from 0.8.0) sieves to 2^16, then doubles the bound stage by stage while a stage's predicted cost per removed candidate is below the time of a test (on the card its seconds per test times the threads), weighted by the share of the survivors the hunt will test (less with a target of finds, `--max-tests` or `--minutes`); it also stops where the sieve would pass half the predicted time of the tests, and at 2^62. Each stage's line and a line `cost rule: ...` say why the sieve went on or stopped. Every later window is sieved to the first window's depth. A hunt begun before 0.8.0 keeps the depth of the fixed rule it was begun with (2^20 × (D/100)², kept between 2^20 and 2^62). A bound you give is refused above 2^62 for these families: the arithmetic of the sieve needs primes below 2^63. At the deepest bound, 2^62, the sieve's shared list of primes takes about 150 MB, plus 8 MB for each thread. | auto |
| `--batch N` | Candidates per batch. | about 10 s of work, between the threads and 4096 |
| `--reduce M` | The arithmetic: `special` (GMP squaring with the form's own reduction), `generic` (GMP), `fft` (own transform, one number per thread), `vfft` (own transform, 8 numbers per thread with AVX-512, 4 with AVX2) or `auto` (chosen once for a new tag; stored, and a resumed tag must use the same). Powers of a base: `generic` (GMP), `vfft` (the program's own checked test where it takes n and b, else GMP) or `auto` (the faster of the two, timed at the start of each run); the record's `reduce_resolved` and `chain` say what the last run used (`vfft` and `checked`, or `generic` and `gmp`), and a resumed tag may use another. roof, gm-norm, em-norm and the spiral kinds always use GMP. | auto |
| `--chain C` | The order of the tests: `plain` (twins only: the LLR test on the −1 side, with spot checks for fft and vfft), `checked` (vfft or the card: first a Fermat test whose every squaring is covered by the Gerbicz check, then the LLR or Proth test only for probable primes) or `auto` (the stored order of an existing tag; for a new twin tag checked with vfft and plain otherwise; the other kinds always checked). Stored; a resumed tag must use the same. | auto |
| `--spot-check` *n* | In the plain order with fft or vfft: test again with `special` about 1 in N of the −1 composites; a disagreement stops the hunt. 0 turns spot checks off. | 100 |
| `--load-trial on` or `off` | on: a new record hunt that auto gives to vfft first runs a trial of about four seconds to pick how many numbers each thread tests and on how many threads. Kept when the tag is resumed. `--threads` or `KT_SIMD` switch it off. | on |
| `--progress text` or `json` | `json`: one JSON object per line on standard output for every event of the hunt (described in `PROGRESS_JSON.md`), and the lines for people on standard error. Either way the hunt keeps `<tag>.status.json` up to date and stops when `stop` is written into `<tag>.control`. | text |

Words used above: a **probable prime** is a number that passed the fast Fermat test; it is then proved, or
found to be composite (a "pseudoprime", which is rare), or for the spiral kinds on the lines the proof cannot
reach reported "not proved". For roof, gm-norm and em-norm the test is the proof, so
there are no probable primes. The **Gerbicz check** is a check inside the fast test
that catches calculation errors; a failed check makes the program test the number again. A **spot check**
repeats a test with another method.

### kt estimate

| Option | Meaning | Default |
|---|---|---|
| `--digits D` | The size. Required, except where a range below sets the size. | |
| `--kind NAME` | The kind. | twin |
| `--k-bits`, `--k-count`, `--seed`, `--exact-digits`; `--n`, `--b-lo`, `--b-hi`; `--m`, `--k-lo`, `--k-hi`; `--p-lo`, `--p-hi`; `--l`, `--b`, `--j`, `--a-lo`, `--a-hi` | The range, as for a hunt. | as for a hunt |
| `--device auto`, `cpu` or `gpu`; `--card N`; `--threads T` | Where the rate is measured (auto: the faster of the two; for the powers of a base, roof, gm-norm, em-norm and the spiral kinds as a hunt chooses, said in `why` and `device_choice`, and the processor with `--rate` or `--no-trial`; gpu for `gfermat`, `cyclo-plus`, `cyclo-minus` and `cyclo` measures the card at n = 11 to 23, and with `--no-trial` and no `--rate` gives no estimate). | auto |
| `--rate R` | Tests per second to use instead of a trial. | |
| `--no-trial` | Measure no rate; the time per find and the chances are then not given. | |
| `--depth` *n* | The sieve depth to work at. | the depth a hunt's automatic rule would reach, predicted |
| `--hours H` | The run time the chance of finds is given for. | 1 day, 1 week and 30 days |
| `--finds` *n* | The finds the chance is of (at least this many). | 1 |
| `--json` | One JSON document instead of the lines. | |

The chance of at least one find in a time t is P = 1 − exp(−t × rate / tests per find). The time to start, to
measure and to sieve is not included.

For gm-norm and em-norm a range of p may span many sizes, so the tests per find are worked out over the whole
range: the survivors the sieve is expected to leave over the primes expected, p by p. The test time is measured at
the middle of the range, so the time per find is a rough figure when the range is wide.

The spiral kinds are not estimated: `kt estimate` names the range a hunt would search and what a proof costs, and
says why it gives no tests or time per find (no rule for how often these numbers are prime has been checked
against a direct count). A short hunt with `--minutes` shows the rate.

### kt hunts

`--results FOLDER` (default as for `kt hunt`) and `--json`. The states are: running; ended unexpectedly (no
process holds it, but its record says it was running: a crash or a power cut); stopped, with its reason;
finished (its target was reached); range used up; locked on another computer. The size is shown as the hunt's
digits for the kinds of K·2^m ± 1, and for the other families as the range of b, k, p or a searched so far and
the digits the numbers in it span (for example `em-norm p in [5, 40), 3 to 19 digits`). A spiral hunt's finds are
followed by its count of probable primes "not proved", when there are any.

### kt prove

| Option | Meaning | Default |
|---|---|---|
| `--kind NAME` | The kind whose numbers are proved. Required. | |
| `--k K`, `--m M` | Kinds of K·2^m ± 1: the multiplier K (a whole number, 1 or more) and the power m of the first number. An even K is written K'·2^e with K' odd, and e added to m. roof: the k (a multiple of 3, 3 ≤ k < 2^m, k < 2^62) and the level m. | |
| `--b B`, `--n N` | Powers of a base: the base b (2 ≤ b < 2^32; even for gfermat, since an odd b gives an even number: an odd b is refused) and the level n (n ≤ 24; from 2 for the cyclotomic kinds). | |
| `--p P` | gm-norm and em-norm: the prime p (odd, below 2^31; em-norm from 5). | |
| `--a A`, `--b B`, `--l L`, `--j J` | The spiral kinds: z = a + b·i (or a + b·ω for espiral), with \|a\|, \|b\| below 2^31 (they may be negative), and the power L; `--j` (1 to 64) for gmult only. | |
| `--cert FILE` | Where the certificate goes. | `certs/prove_<kind>_<K>_<m>.cert` in the results folder (`_<b>_<n>`, `_<k>_<m>`, `_<p>` or `_<a>_<b>_<L>` for the other families) |
| `--results FOLDER` | The results folder, when `--cert` is not given. | as for `kt hunt` |
| `--reduce M` | Kinds of K·2^m ± 1: `special`, `generic`, `fft`, `vfft` or `auto`. A certificate is checked again with plain GMP whatever it is. The other families use GMP. | auto |
| `--threads N` | Powers of a base: at most this many processor threads for the proof and the re-check of its certificate, whose full-length calculations run side by side. The checks and the verdict are the same for any N. | all logical CPUs |

It prints one line per number (`prime` or `composite`, with the proof used); for the other three families a found
prime or twin then gets the lines `prime proven: …` (or `twin proven: …`) and `certificate: …`, and a composite
`not a prime: …`. For every kind the last line begins `verdict:`: `verdict: prime, proven …` (or `a twin, every
member proven prime`, and so on) with the certificate's name, or `verdict: not a …`. A spiral number on a line the
proof cannot reach gets `not proved: …`, a line `other kinds: …` (the command of another kind that proves it, or
`no kind in this program proves it`) and `verdict: a probable prime, not proved by this method (no certificate)`.
With every number prime it writes the certificate, reads it back and checks it again. Each kind takes only its own
options: a missing one, or one the kind does not take, is refused at once with one message that names the options
the kind needs; numbers outside the kind's rules (an odd b for gfermat, n = 1 for the cyclotomic kinds, a k of roof
that is not a multiple of 3, a p of gm-norm or em-norm that is not a prime of the kind, a and b of different parity
for gspiral, and so on) are refused with one message that names the rule.

The exit code says the verdict, the same for every kind, so that a script need not read the words:

| Exit code | Meaning |
|---|---|
| 0 | prime, proven (every number of the kind), and the certificate written and checked again |
| 1 | not a prime (or not a twin, pair, …: a number of the kind is composite) |
| 3 | a probable prime that this method does not prove (spiral kinds; no certificate) |
| 2 | a mistake: an option missing or not for the kind, numbers outside the kind's rules, or another error (no verdict) |

Before 0.5.0 it exited with 0 for every verdict and with 1 on an error. Examples: `kt prove --kind riesel --k 3 --m
12676` proves the known prime 3·2^12676 − 1 (3,817 digits); the examples in [Kinds of prime](#kinds-of-prime)
prove numbers of the other three families.

### kt recheck

`kt recheck FILE` reads a certificate of any of the five formats (below) and runs every proof in it again with
plain GMP, from the certificate's numbers. It prints `OK <file> (…)` or `FAIL <file>: <reason>`, and exits with
code 1 when the check fails. `--json` prints one JSON document instead. `--threads N` sets the most processor
threads for a certificate of the powers of a base (format kt-base-cert-1), whose full-length calculations run side
by side (default: all logical CPUs); the checks and the verdict are the same for any N. It writes no file. It is part of `kt`;
for a check that shares no code with `kt`, use the separate checker (see
[Checking a result independently](#checking-a-result-independently)).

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

`kt sieve` takes the kinds of K·2^m ± 1 only; for the other three families it stops with an error (their hunts
print their sieve in the same way). The range options are those of the hunt (`--digits`, `--kind`, `--k-bits`, `--k-count`, `--seed`,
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

- **Stop** a hunt with **Ctrl+C**, with the window's **Stop** or **Pause**, or by writing the word `stop` into the file
  `<results>/<tag>.control` (for example `echo stop > first_10k.control` in the results folder, typed in a command window or a Linux
  terminal, not in Windows PowerShell 5, which writes the file in a form the hunt cannot read). Each works
  the same way: the hunt finishes the current batch, writes its record and exits. On the card from 200,000
  digits, where a batch can take many minutes, it stops at the next passed check inside the batch and saves
  the part done (see below).
- **Resume** by running **the same command with the same `--tag`**, with the same results folder: the same
  `--results`, or without it, from the same folder (and the same `KT_RESULTS`). The hunt goes on from where the
  record says. In the window: **Resume** after a pause, or **Hunts and finds**, then **Continue**.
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
window, so hunts started there write to `Documents\kt-results` itself. The window uses `kt-results` in the
Documents folder on Windows and `~/kt-results` on Linux unless you choose another folder (in Settings, on New
hunt, or with `kt gui --results`). On Windows that is the Documents folder Windows names, also when it has been
moved (for example by OneDrive backup), so it is the same folder the installer made. `kt gui` prints the folder
it uses, and New hunt shows it. A program built from source and run inside its own repository uses the
repository's `results/stage2` instead of rule 3.

The files in the results folder:

| File | What it is |
|---|---|
| `<tag>.json` | The record: settings, counts, the position reached, and the finds. It is also the checkpoint. For every kind, its finds are under the field name `twins` (a name kept from the first record format). |
| `sieve/<tag>.sieve` | The candidates (K, b, k, p or a) left after the sieve of the first window. Needed to resume. |
| `sieve/<tag>.w<N>.sieve` | The same for window N, once the hunt has moved on; only the current window's file is kept. |
| `certs/<tag>_<K>_<m>.cert` | One certificate per proven find: `<tag>_<b>_<n>` for the powers of a base, `<tag>_<k>_<m>` for roof, `<tag>_<p>` for gm-norm and em-norm, `<tag>_<a>_<b>_<L>` for the spiral kinds. A certificate that fails its own re-check is renamed `….cert.failed`, and the find is listed as rejected. |
| `certs/prove_<kind>_<K>_<m>.cert` | A certificate written by `kt prove` without `--cert` (`_<b>_<n>`, `_<k>_<m>`, `_<p>` or `_<a>_<b>_<L>` for the other families). |
| `<tag>.status.json` | The hunt's current state and last progress, rewritten at most every 2 seconds. Read by `kt hunts` and the window. |
| `<tag>.control` | Write `stop` into it to stop the hunt. Removed by the hunt. |
| `<tag>.lock` | Present while the hunt runs; names the process and computer holding it. |
| `<tag>.batch` | A batch saved in the middle (card, from 200,000 digits). Removed once the batch is done. |
| `<tag>.events.jsonl`, `<tag>.gui.log` | For a hunt started from the window: its events (one JSON object per line) and its lines for people. |

The window also keeps four files in its settings folder (`%APPDATA%\kt` on Windows; elsewhere `$XDG_CONFIG_HOME/kt`, else `~/.config/kt`;
or the folder in `KT_GUI_DIR`): `gui.json`, the port and token of the running window (so a second `kt gui` can
open it); `rates.json`, the test speeds it has measured on this PC; `settings.json`, its settings (written at
the first save; while it is missing, the window shows the welcome); and `checks.json`, the results of
**Check again**.

`kt hunt family --k table:D` reads the table of k built into the program; it needs no file.

`kt test --cert FILE` writes one certificate where you say. `kt devices`, `kt selftest`, `kt time`, `kt bench`,
`kt sieve`, `kt kinds`, `kt estimate`, `kt hunts` and `kt recheck` write no files.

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

The powers of a base write format `kt-base-cert-1`, with b, n and one line per number. Each line names the
proof and what it needs: for the N − 1 test the factored part F and a base a for each prime of F; for the N + 1
test F and the two numbers P and Q of its Lucas sequence:

```
format = kt-base-cert-1
kind = cyclo
b = 7572
n = 7
member = b^(2^n)-b^(2^(n-1))+1 prime by N-1 (Pocklington), F = b^(2^(n-1)), a = 2:7 3:5 631:2
member = b^(2^n)-b^(2^(n-1))-1 prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = 2, Q = 7
digits = 497
…
```

roof, gm-norm and em-norm write format `kt-sparse-cert-1`, with the parameters (m and k, or p) and one line:

```
format = kt-sparse-cert-1
kind = gm-norm
p = 997
member = 2^p+2^((p+1)/2)+1 prime by Proth, F = 2^499, a = 3
digits = 301
…
```

The spiral kinds write format `kt-cm-cert-1`, with L, a and b (and j for gmult), the curve y² = x³ + A·x + B,
the point (x, y) and the order s of the point, written as its prime factors:

```
format = kt-cm-cert-1
kind = gspiral
L = 4
a = 34
b = 118
A = 51713671170761728
B = 0
x = 6
y = 34903343618677407
s = 2^6 5^4 13^4 29^4
digits = 17
…
```

**With the certificate checker** (Python 3; gmpy2 if you have it). It reads all five formats. The checker is
not in the results folder: on Windows it is in the install folder, on Linux in the folder you unpacked. From
inside the results folder, with your own certificate's name:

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
Lucas–Lehmer–Riesel test of each number K·2^m − 1 with the start value x, in its own way. For the base and sparse
families it works out each number again from the parameters (b and n, m and k, or p; for em-norm by its own
arithmetic in the Eisenstein integers), finds the prime factors of F itself, and repeats the N − 1 or N + 1 test
with the certificate's bases. For the spiral kinds it works out N again from L, a, b (and j), checks that the
point lies on the curve, proves each prime factor of s prime, checks that s is larger than (N^(1/4) + 1)², and
repeats the multiplications that show the point's order is s. It takes longer the larger the numbers are.

**Without GMP.** `kt` proves with the GMP library, and by default the checker also computes with GMP (through
gmpy2), so both rest on one library. To check a certificate with no GMP at all, add `--no-gmp`:

```
python software/recheck_cert.py --no-gmp results/stage2/certs/t52_10k_903674398635_33176.cert
```

Then every computation (powers, Jacobi symbols, greatest common divisors, square roots) uses Python's own
integers and code written in the checker. When gmpy2 is not installed the checker does this by itself. The
verdicts and messages are the same either way; the checker names the arithmetic it used on its error output
(`arithmetic: GMP (gmpy2 2.3.2)` or `arithmetic: Python integers (no GMP)`). It is slower, more so at large sizes; no recorded test
has timed it yet.

**With PFGW**, an established program that is not part of `kt`. PFGW proves a number prime with the N−1 test
(`-t`) when enough of N − 1 is factored, and with the N+1 test (`-tp`) when enough of N + 1 is; every kind but
the spiral kinds has one of the two. For the kinds of K·2^m ± 1 prove each −1 number with an N+1 test and each
+1 number with an N−1 test (both are complete proofs for this form):

```
pfgw64 -f0 -tp -q"903674398635*2^33176-1"
pfgw64 -f0 -t -q"903674398635*2^33176+1"
```

Put your own K and m in place of these, one line per number of the find (for K·2^(m+1) − 1 write
`K*2^(m+1)-1` with the number m+1 worked out). `-f0` skips PFGW's own trial factoring; `-tp` is the N+1 test,
`-t` the N−1 test. Every line should report the number as prime. (The name of the PFGW program can differ on
your system.)

For the other families PFGW must be told the prime factors of N − 1 or N + 1 that the proof rests on, in a
*helper file* (one prime per line, given with `-h`); otherwise it may not find a large prime of b and then says
only that the number is a probable prime. Do not use `-f0` here. Which test and which primes:

| Kind | Number | PFGW test | Primes in the helper file |
|---|---|---|---|
| gfermat | b^(2^n) + 1 | `-t` (N − 1) | the primes of b |
| cyclo-plus | b^(2^n) − b^(2^(n−1)) + 1 | `-t` (N − 1) | the primes of b |
| cyclo-minus | b^(2^n) − b^(2^(n−1)) − 1 | `-tp` (N + 1) | the primes of b, b − 1 and b + 1 |
| cyclo | both numbers above | `-t` for the +1 number, `-tp` for the −1 number | as above for each |
| roof | 2^(2m) − k·2^m + 1 | `-t` (N − 1) | 2 |
| gm-norm | 2^p ∓ 2^((p+1)/2) + 1 | `-t` (N − 1) | 2 |
| em-norm | 3^p ∓ 3^((p+1)/2) + 1 | `-t` (N − 1) | 3 |

The sign of gm-norm and em-norm is the one in the certificate's member line. For example, for the cyclo pair of
b = 7572, n = 7 (the certificate shown above; 7572 = 2²·3·631, b − 1 = 7571 = 67·113, b + 1 = 7573 = 7573):
a file `h1.txt` with the lines 2, 3, 631, and a file `h2.txt` with 2, 3, 67, 113, 631, 7573, then

```
pfgw64 -t -hh1.txt -q"7572^128-7572^64+1"
pfgw64 -tp -hh2.txt -q"7572^128-7572^64-1"
```

The script `software/pfgw_helper.py` in the repository writes these files from a certificate: for each number an
expression file (`<certificate name>.<i>.pfgw`) and a helper file (`<certificate name>.<i>.helper`), and prints
the PFGW command for each, for every format but the spiral one. It reads only the certificate's parameters; the
proof is PFGW's.

```
python software/pfgw_helper.py --out <folder> certs/<certificate>.cert
pfgw64 -tp -h<folder>/<certificate>.2.helper <folder>/<certificate>.2.pfgw
```

Every number should be reported as prime ("is prime!"), not only as a probable prime.

**The spiral kinds have no second program here.** No N − 1 or N + 1 proof applies to them, and no other proving
program (ECPP or APR-CL) was tried with `kt`; PFGW can only call their numbers probable primes. For them the
proof is the elliptic-curve certificate, which `recheck_cert.py` checks in full (N from the parameters, the point
on the curve, each prime of s proved prime, the size of s, and the point's order), with or without GMP.

`kt recheck FILE` runs the certificate's proofs again with GMP, and `kt prove --kind NAME --k K --m M --reduce
generic` (or `--b B --n N`, `--p P`, or `--a A --b B --l L`; for a twin also `kt test --k K --m M --reduce
generic`) proves a find again from the start, with GMP only; but both are the same program.

## Troubleshooting

**The window does not open.** `kt gui` prints the page's address; open that address in a browser on the same
PC. On Windows the window opens in Microsoft Edge when Edge is found, else in the default browser. On Linux it
needs a browser and `xdg-open`. With `--no-open` it only prints the address.

**The window says "kt is not running".** The server behind the page has ended (it ends itself when no window
has been open for the time set in Settings, 10 minutes unless changed, or its console window was closed). Hunts
go on. Start `kt gui` again.

**Check again says the separate checker did not run.** It needs Python 3 and `recheck_cert.py`
beside the program. The gmpy2 package is not required: without it the check runs with Python's own integers and
takes longer, more so at large sizes (not timed in a recorded test); `python -m pip install gmpy2`
makes it fast. The program's own re-check runs either way.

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

With `--device gpu` the same reasons are errors (`--device gpu: …; use --device cpu`). For `gfermat`,
`cyclo-plus`, `cyclo-minus` and `cyclo` outside the card's levels and limits on b the error says what it takes
(`--device gpu: the graphics card does not take … at n = … (…)`, with the `--n` that would fit where there is
one). For the sparse and spiral kinds `--device gpu` is refused for numbers above the card's general engine
(`--device gpu: the graphics card's general engine takes numbers up to … bits (about … digits); …`), for a window
with no number of 64 bits or more, and when the card fails its check before the hunt: use `--device cpu` or `auto`. `the graphics card … answered that … is prime, and GMP on the processor does not confirm it` stops a
hunt of those kinds: see "A failed check" below; resume the tag with `--device cpu`. `no graphics card
number N: M found (numbers start at 0)` means `--card` names a card that `kt devices` does not list.

**A failed check.** `kt selftest` failed, the card failed its check at the hunt's size, or a hunt reports a
failed Gerbicz check or a disagreement. Do not trust results from that card until it is understood. Things to
try: update the graphics driver; make sure the card is not overclocked or overheating; run
`kt selftest --device gpu` again; meanwhile use `--device cpu`. Please report it (below), with the output.

**The card stops working during a hunt.** If the card or its driver reports an error while a hunt of K·2^m ± 1 runs,
or on the first number of a kind of a base b, the hunt stops with that error and gives no verdict for the numbers
being tested; the record keeps everything before them, and the hunt can be resumed (on the card or with `--device
cpu`). In a hunt of a sparse or spiral kind, and for the −1 number of `cyclo`, the numbers of the failed batch are
tested on the processor and the hunt goes on; after three such errors the rest of the session runs on the
processor.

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
the twin kinds twin and cyclo, `--primes` for the kinds of single primes; `--finds` works for every kind.

**"kind …: --k-bits and --k-count are for the kinds of K*2^m".** Those options size the range of K. For the
powers of a base use `--n`, `--b-lo` and `--b-hi`; for roof `--m`, `--k-lo` and `--k-hi`; for gm-norm and
em-norm `--p-lo` and `--p-hi`; for the spiral kinds `--l`, `--b`, `--a-lo` and `--a-hi`.

**"kt sieve takes the kinds of K*2^m only"** (and the same for `kt hunt family`). Use `kt hunt record`,
`kt estimate` or `kt prove` for the other kinds.

**A hunt ends with `no next window` and no find.** Every candidate of the band of this size has been tested. For
the powers of a base the band of one size can be small (see [Kinds of prime](#kinds-of-prime)): try another
size, another `--n`, or a range of b of your own.

**"p must be an odd prime below 2^31"** (gm-norm, em-norm). Only a prime p can give a prime of these forms; give
a prime (from 5 for em-norm).

**"kind … takes … ; … is missing"** or **"… is not for this kind"** (`kt prove`). Each kind takes its own options:
`--k` and `--m` for the kinds of K·2^m ± 1 and roof, `--b` and `--n` for the powers of a base, `--p` for gm-norm
and em-norm, `--a`, `--b` and `--l` for the spiral kinds (and `--j` for gmult). The message names what the kind
takes.

**A spiral hunt reports "not proved".** A probable prime lay on a line where the elliptic-curve proof cannot be
made (see [How the spiral kinds are proved](#how-the-spiral-kinds-are-proved)). It is kept in the record and is
not a find. On the square grid with c = 1 such a number is a generalised Fermat number B^(2^n) + 1, which `kt
prove --kind gfermat` proves when B is below 2^32.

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
- **The window** does not yet have most of the advanced options of a hunt, several tools, a pause held in
  memory, or this guide inside it; [The window](#the-window) lists what is missing.
- **The eleven newer kinds** (powers of a base, roof, gm-norm, em-norm and the four spiral kinds) run on the
  processor, or with `--device gpu` their tests on the graphics card (for the powers of a base at n = 11 to 23).
  From 0.8.0 `--device auto` chooses between the two for each hunt by a short measurement; the size at which the
  card overtakes the processor has not been measured in a recorded test (registered as T59). Their speed has not been measured in a recorded test, and they have been run at small sizes
  only. From 0.8.0 their sieve depth comes from the measured cost of a test, as for K·2^m ± 1, and `kt estimate`
  (without `--depth`) runs the hunt's own first sieve and cost rule with the test time from its rate (threads /
  rate, given or measured), so it sieves for as long as that hunt would; its `depth_rule` says so. With `--no-trial`
  and no `--rate` there is no test time, and the estimate takes the fixed rule of 0.7.0 (2^20 × (D/100)²) and says
  so in `depth_source`. The sieve runs again in the hunt and its stage times vary, so the two depths can differ by a
  stage. `kt
  sieve` and `kt hunt family` do not take them. `kt estimate` does not warn when the band of a size holds fewer
  candidates than one find needs on average, and gives no estimate for the spiral kinds. The cost of a spiral
  proof, about forty tests of the same size, comes from short trials, not from a recorded test.
- **Family hunts** (`kt hunt family`) search twins only, on the processor only.
- **Records** keep twin names for some fields for every kind (`twins` for the finds, `pair_digits`,
  `expected_tests_per_twin`), so that older records still read. The twin summary line says "1 twins" after one
  find.
- **Sizes above about 1.2 million digits on the card** use settings that are not tuned, and were checked for
  correctness only (see [Choosing a size](#choosing-a-size-and-what-to-expect)).

## Reporting a find

When a hunt finds something, the certificate is already in `certs/` of the results folder. Before you tell
anyone:

1. Check the certificate with `recheck_cert.py` (or the window's **Check again**), if you like also with
   `--no-gmp` so that the check does not use GMP, and, if you can, prove each number again with PFGW as shown
   above (every kind but the spiral kinds; `software/pfgw_helper.py` writes the files PFGW needs). The window's
   **Text for reporting this find** gives the numbers, their proofs and the certificate's name in a form ready to
   copy.
2. Keep the record (`<tag>.json`) and the certificate together.

**Announcing a find is your own choice.** `kt` sends nothing anywhere, and nobody learns of your find unless
you say so. Whether, when and where to announce it is up to you. If you want
the author of `kt` to know, open an issue on the repository's
[Issues page](https://github.com/Neon-Sparks/kt-twin-prime-search/issues) with the numbers, the size and the
certificate. Please report failed checks and other problems there too, with the command and its output.

## Versions and updates

- `kt --version` prints the version. Certificates name the version that wrote them (`program = kt 0.7.0`). The
  window shows it on its Help screen.
- What changed in each version is in `CHANGELOG.md` and on the Releases page.
- Versions 0.x are pre-releases.
- **To update on Windows**, first stop running hunts (Stop or Pause in the window; Ctrl+C for a hunt in a
  command window) and close the window, then run the new installer, which replaces the old version in place.
  Hunts do not continue by themselves: afterwards continue each one (Hunts and finds → Continue, or the same
  command with the same `--tag`). Your `kt-results` folder is kept. With the zip, unpack the new one over the
  old folder or into a new one. **On Linux**, stop hunts the same way before installing the new `kt` over the
  old one, then continue them.
- If a resume is refused after an update, the message says why; a refused resume does not change the record.
- To build from source, see the repository: <https://github.com/Neon-Sparks/kt-twin-prime-search>.
