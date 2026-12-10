# What other prime-search programs offer their users

Written 10 December 2026, to plan what `kt` should offer and where it can stand out. Reading and web search
only: no program was downloaded or run.

**How to read this note.** Each fact has a source link. A fact marked **[not re-read]** comes from general
knowledge of the field and was not checked against a source during this survey; treat it as likely, not
certain, and check it before it goes into the paper or the README. Section 9 lists what could not be read.

`kt` as compared here: version 0.2.0 (README.md, docs/USER_GUIDE.md), plus the work in the repository since
then (single primes K·2^m − 1 and K·2^m + 1 with `--kind`, `kt kinds`; commits of 10 Dec 2026).

---

## 1. The programs, one by one

### 1.1 Prime95 and mprime (GIMPS)

Sources: <https://www.mersenne.org/download/>; option notes from copies of `undoc.txt`
(<https://www.scribd.com/doc/63377720/undoc>, a third-party copy, so a secondary source).

- **Forms.** Mersenne numbers 2^p − 1: Lucas–Lehmer and PRP tests, PRP with proofs "eliminating the need for
  lengthy double-checking"; factoring by trial division, P−1, P+1 and ECM; PRP of Mersenne cofactors. It can
  also be given other k·b^n + c numbers by hand in its work file **[not re-read]**.
- **Hardware.** x86 processors only. Windows (64- and 32-bit), Linux, FreeBSD, a command-line build for Intel
  Macs, and a Windows service build. Other processors are pointed to Mlucas.
- **Interface.** Windows: a window with menus and one sub-window per worker showing its progress
  **[not re-read]**; options "Start at Bootup" or "Start at Logon". Linux: `mprime -m`, a text menu.
- **Stages.** All in one program: the server hands out the next job (factoring or test) and the program runs it.
- **Error checking.** Gerbicz check in PRP tests **[not re-read]**; the proof makes a separate double check
  unnecessary (download page).
- **Benchmarks and tuning.** Built-in benchmarks that pick the fastest FFT code; a public benchmark table; a
  torture test ("Just Stress Testing") used widely to test PC stability.
- **Resources.** A Resource Limits dialog; the number of cores per worker. `undoc.txt` describes settings in
  the files `prime.txt`/`local.txt` that take a time-of-day form, for example
  `Memory=500 during 1-5/17:30-24:00 else 200` (days 1 to 7, Monday = 1), for `Memory`,
  `MaxHighMemWorkers`, `PauseWhileRunning` (pause while named programs run), `LowMemWhileRunning` and
  `PauseCheckInterval`. These can only be set by editing the file. A `Throttle` setting (run a given percentage
  of the time) exists **[not re-read]**.
- **Work distribution.** PrimeNet: automatic fetching of work and reporting of results over the network; a web
  site for accounts, assignments and reports **[not re-read]**.
- **Finds.** Reported to PrimeNet automatically; GIMPS verifies and announces. Cash awards for a new Mersenne
  prime under the GIMPS licence.
- **Licence.** GIMPS free software licence; source available; finding Mersenne primes with it binds you to
  that licence.

### 1.2 gpuowl and PRPLL

Sources: <https://github.com/preda/gpuowl>; <https://forums.developer.nvidia.com/t/prpll-ntt-now-supports-both-cuda-and-opencl/367918>
(already in `prior_work.md`).

- **Forms.** Mersenne numbers: PRP (preferred for search) and LL (to confirm the rare prime).
- **Hardware.** OpenCL (the repository); a later PRPLL with integer transforms supports CUDA and OpenCL (forum
  post above).
- **Error checking, proofs, work files.** Gerbicz check in PRP, PRP proofs uploaded to PrimeNet, a
  `worktodo.txt` file, a tuning mode and a choice of card by number **[not re-read]**: the README read here
  does not describe them; `prpll -h` lists the options.
- **Interface.** Command line. **Licence:** GPL-3.0.

### 1.3 mfaktc and mfakto

Source: <https://github.com/primesearch/mfaktc>.

- **Forms.** Trial factoring of Mersenne numbers (a composite test by finding a small factor).
- **Hardware.** mfaktc: NVIDIA cards through CUDA (older cards need an older branch). mfakto: an OpenCL port
  for AMD cards.
- **Settings.** `mfaktc.ini` (made from an example file on first start): sieve on the card, number of streams,
  grid size, which trade speed against how responsive the PC stays.
- **Work.** `worktodo.txt` with `Factor=` lines. One instance per work file, enforced by a lock file. Several
  cards: one instance per card (`-d`), each in its own folder.
- **Checkpoints.** A checkpoint format meant to stay valid across versions and platforms (from version
  0.24.0); older versions read only their own.
- **Self-test.** A full self-test is advised after a new build, a new driver or new hardware.
- **Results.** `results.json.txt`, uploaded through PrimeNet's manual results page; checksums on results are
  required from 2026. Work comes from AutoPrimeNet (a separate helper program), the manual assignment page,
  GPU to 72 or mersenne.ca.
- **Licence.** GPL-3.0.

### 1.4 LLR (Jean Penné), cllr, llrCUDA, LLR2

Sources: LLR 4.0.3 `Readme.txt` (a mirror:
<https://github.com/xayahrainie4793/prime-programs-cached-copy/tree/main/llr403win64>);
LLR2: <https://github.com/patnashev/llr2>.

- **Forms (LLR 4.0.3).** k·2^n ± 1; k·b^n ± 1; PRP of k·b^n + c; Gaussian-Mersenne norms; Wagstaff
  (2^p + 1)/3; repunits; Cullen and Woodall; Carol and Kynea; generalised Fermat; a^b ± a^c ± 1; Wieferich
  searches.
- **Tests.** Proth (k·2^n + 1), Lucas–Lehmer–Riesel (k·2^n − 1), Pocklington N−1 and Morrison N+1 for other
  bases, Fermat SPRP with a Frobenius follow-up, Lucas PRP (optionally Baillie–PSW), Vrba–Reix for Wagstaff,
  APR-CL below 100 digits. The Gerbicz check is on by default for PRP and Proth tests.
- **Input.** NewPGen files and several ABC headers, for example `ABC$a*%d^$b+%d` and the four-field
  `ABC$a*$b^$c$d`; several formats may be mixed in one file.
- **Output.** `lresults.txt` for all results; the primes are also written to an output file in the input's
  format.
- **Save and resume.** Settings and the position in the input file in `llr.ini`; intermediate save files every
  30 minutes by default, deleted at the end of a test.
- **Threads.** `-t<n>` or `-oThreadsPerTest=<n>`.
- **Interface.** On Windows `llr.exe` is a window program and `cllr` the console program; `llr`/`sllr` on
  Linux, BSD and macOS. A CUDA build, llrCUDA, also exists (a Linux build is in the mirror above); it was not
  read.
- **LLR2** (Pavel Atnashev): adds the Gerbicz check to Proth and Fermat tests, a proof based on Pietrzak's
  verifiable delay function so that a second check is much faster than repeating the test, and a test
  fingerprint in its checkpoints. The repository says it is no longer maintained and replaced by PRST.
- **Licence.** Not stated in the LLR readme that was read.

### 1.5 PRST

Source: <https://github.com/patnashev/prst>.

- **Forms.** K·B^N/D + C with expressions for K, B and D; N! + C; multifactorials; N# + C; pN# + C; any
  decimal number; Phi(3, ±X), Phi(6, X); divisors of such numbers.
- **Tests.** Fermat (any number), Proth, Pocklington (k·b^n + 1, n! + 1, n# + 1), Morrison (k·b^n − 1,
  n! − 1, n# − 1), LLR as a case of Morrison. Its default is a proof where one exists.
- **Error checking.** Round-off checks near transform-size switches; Gerbicz or Gerbicz–Li check.
- **Proofs for others.** `-proof save` writes proof files while testing; `-proof build` makes a certificate
  (with an optional secret seed and a check against a known attack); `-proof cert` checks a certificate. This is
  how a project checks a volunteer's result without repeating the test.
- **Options.** `-t` threads (the best number depends on the size of the L3 cache), `-spin` (busy waiting:
  faster, but 100% processor), `-cpu SSE2|AVX|FMA3|AVX512F`, `-fft` choices, `-time write <s>` (checkpoint
  interval), `-time progress <s>`, `-log ... prime` (found primes to `prime.txt`), `-batch` (many numbers),
  `-info` (what the program knows about a number), `-ini <file>`.
- **Input.** Candidates are assumed to be sieved already. The README read here does not mention ABC or NewPGen
  files.
- **Interface.** Command line. Used by PrimeGrid for primorial, factorial and compositorial searches.

### 1.6 PFGW (OpenPFGW)

Sources: PFGW 4.0.x documentation `pfgwdoc.txt`, `abcfileformats.txt`, `newpgenformats.txt` (mirror:
<https://github.com/xayahrainie4793/prime-programs-cached-copy/tree/main/pfgw_win_4.0.3>); project home on
SourceForge (openpfgw).

- **Forms.** Any number written as an expression; Fermat PRP tests with bases 2 to 256; sizes up to about 24
  million digits for generalised Fermat numbers and 12 million digits otherwise.
- **Proofs.** N−1 (`-t`, `-tm`), N+1 (`-tp`) and combined (`-tc`) proofs, which need about a third of N − 1
  or N + 1 factored; otherwise it falls back to a strong PRP test.
- **Factoring.** Trial factoring before the test (`-f`, default `-f100`), factor files, "factor only" mode.
- **Error checking.** Round-off checks on the first and last 50 squarings and every 128th (`-r` for every one);
  `-a1` to `-a5` raise the transform size; errors go to `pfgw_err.log`. The documentation read here does not
  mention the Gerbicz check.
- **Save and resume.** Save files (`.pfr`) for numbers above 2^50000, about every 20 minutes and on early stop;
  `pfgw.ini` keeps the line reached in an input file; a restarted run reads `pfgw.log` and `pfgw-prime.log`
  to skip numbers already done.
- **Input formats.** Free expressions, ABC, ABCD, ABCZ, ABC2, NewPGen, CPAPSieve, its own logs, scripts, and
  decimal numbers. ABC files can chain expressions with `|` (test all) and `&` (test the next only if all before
  were prime), which is how a twin or Cunningham chain search is written.
- **Threads.** `-T` threads for one number. **Output:** `-l` writes a log file.
- **Use by the Prime Pages.** The Prime Pages' own re-checks of submitted primes are run with PFGW: the entry
  for 2996863034895·2^1290000 + 1 shows a verification by PFGW, "N-1, Brillhart-Lehmer-Selfridge", 919.5 s
  (<https://t5k.org/primes/page.php?id=122214>).
- **Interface.** Command line; a separate GUI wrapper existed for Windows **[not re-read]**. **Licence:** open
  source; the documentation read names its library licence (`COPYING.LIB`) but the full terms were not read.

### 1.7 Genefer (all versions)

Sources: <https://github.com/galloty/genefer22>; <https://www.primegrid.com/apps.php>.

- **Forms.** Generalised Fermat numbers b^(2^n) + 1. On the card b from 1024 to 2·10^9 and n from 12 to 23;
  on the processor limits per n tuned for PrimeGrid.
- **Versions.** The original genefer (2001, free source); genefer22 (2022, processor and OpenCL card, MIT
  licence); genefer26 (2026) checks a list of 8, 16 or 32 numbers at once and is advised for 15 ≤ n ≤ 17;
  geneferg is named in the build list but not described. An earlier CUDA version from 2010 is mentioned.
- **Hardware.** Linux, Windows, macOS and Android on x64 or arm64. PrimeGrid lists builds for NVIDIA (CUDA),
  AMD, Intel and Apple M cards.
- **Error checking and proofs.** Gerbicz–Li check; a proof by the Pietrzak–Li method, which the README says
  lets a project run at about twice the speed of double-checking.
- **BOINC.** Built with the BOINC interface by default; it can be left out.

### 1.8 NewPGen

Sources: PFGW's `newpgenformats.txt` (mirror above); the program itself is in the mirror
(<https://github.com/xayahrainie4793/prime-programs-cached-copy/tree/main/newpgen>) but was not opened.

- **Forms sieved.** k·b^n ± 1 with k or n varying, twins, Sophie Germain pairs, Cunningham chains, BiTwins,
  twin Sophie Germain, triples and quadruples, primorial and consecutive forms (from the mode letters of its
  file format, below).
- **Interface.** A Windows window program by Paul Jobling; Linux console builds exist **[not re-read]**.
- **Output.** A text file with a header that names the sieve limit and the form, then one candidate per line;
  read by LLR and PFGW. See Section 6.
- **Status.** For most forms the newer sieves of the srsieve and mtsieve families are faster
  **[not re-read]**; NewPGen still covers forms they do not.

### 1.9 srsieve, sr1sieve, sr2sieve, srsieve2 and mtsieve

Sources: <https://sourceforge.net/projects/mtsieve/>; mtsieve 2.4.8 `CHANGES.txt` and file list (mirror:
<https://github.com/xayahrainie4793/prime-programs-cached-copy/tree/main/mtsieve_2.4.8>);
<https://github.com/sethtroisi/mtsieve> (a Git mirror).

- **The older family** (Geoffrey Reynolds) **[not re-read]**: `srsieve` for many sequences k·b^n ± 1 with fixed
  b and varying n; `sr1sieve` for one sequence; `sr2sieve` for several, faster; `sr1sieve`/`sr2sieve` read and
  write NewPGen and ABCD files. These are used by the Conjectures 'R Us and Sierpinski/Riesel searches. A wiki
  page found in the search calls them outdated in favour of mtsieve.
- **mtsieve** (Mark Rodenkirch): one framework around Kim Walisch's primesieve; Linux, macOS and Windows on
  x86-64; card versions through OpenCL (`...cl` programs). The programs in version 2.4.8 (1 June 2023) and what
  each sieves, as far as the changelog says:

| program | form | card version |
|---|---|---|
| srsieve2 | k·b^n ± c and (k·b^n + c)/d, fixed b, many k and n (Sierpinski/Riesel) | srsieve2cl |
| fbncsieve | k·b^n + c, fixed b, n and c, varying k | no |
| fkbnsieve | fixed k, k·b^n ± c | no |
| twinsieve | twin primes of the forms k·b^n ± 1, factorial and primorial | no |
| sgsieve | Sophie Germain pairs p, 2p + 1 with p = k·b^n − 1 | no |
| ccsieve | Cunningham chains k·b^n ± 1, k·n# ± 1, k·n! ± 1 | no |
| gcwsieve | generalised Cullen and Woodall | gcwsievecl |
| gfndsieve | k·2^n + 1 as possible divisors of generalised Fermat numbers | gfndsievecl |
| psieve | primorials | psievecl |
| mfsieve | factorials and multifactorials | mfsievecl |
| cksieve | Carol and Kynea numbers | cksievecl |
| xyyxsieve | x^y ± y^x | xyyxsievecl |
| kbbsieve | k·b^b ± 1 | no |
| k1b2sieve | 2^n + c over n and c | no |
| dmdsieve | divisors 2·k·M + 1 of double Mersenne numbers | no |
| smsieve | Smarandache numbers | smsievecl |
| afsieve, pixsieve | not described in the changelog read (names suggest alternating factorials and prime digit strings) | afsievecl, pixsievecl |

- **Common behaviour.** Sieve limits by command line; output in ABC, ABCD or NewPGen form (which formats each
  writes differs per program; srsieve2 writes ABC, a BOINC format and PFGW form); a sieve continues by reading
  its own output file back. A twin sieve over a range of k at fixed n (what `kt` does) is the job of
  `twinsieve` and NewPGen's twin mode.
- **Licence.** Not stated on the pages read.

### 1.10 PrimeGrid (BOINC)

Sources: <https://www.primegrid.com/apps.php>; <https://en.wikipedia.org/wiki/Twin_Prime_Search>;
<https://en.wikipedia.org/wiki/PrimeGrid>.

- **Presentation.** A BOINC project: the volunteer installs the BOINC client and Manager, joins the project,
  picks sub-projects on a web preferences page (login needed; not read), and the client fetches, runs and
  returns work by itself. Sieving and testing are split into separate sub-projects run by the organisers.
- **Sub-projects and programs** (from the applications page; the "LLR" listed there is LLR2 on PrimeGrid
  **[not re-read]**):

| sub-project | program | processor / card |
|---|---|---|
| Woodall, Cullen, 321, Prime Sierpinski Problem, PPS, PPSE, Seventeen or Bust, The Riesel Problem, Extended Sierpinski Problem, Sierpinski/Riesel Base 5, Generalised Cullen/Woodall | LLR | processor, multi-threaded |
| Genefer 16 to 22, "Do You Feel Lucky?" | Genefer | processor and card (NVIDIA CUDA, AMD, Intel, Apple M); the last is card only |
| Primorial, Factorial, Compositorial | PRST | processor, multi-threaded |
| AP27 (arithmetic progressions of primes) | not named | processor and card |
| Sierpinski problem sieve (ESP/PSP/SoB) | sr2sieve on OpenCL | card only |
| Sierpinski/Riesel base 5 sieve | not named | not stated |

- **Twins.** PrimeGrid's Twin Prime Search (with the TPS project; NewPGen for sieving and LLR for tests) and
  its Sophie Germain Prime Search (16 August 2009 to February 2024) found the twin
  2996863034895·2^1290000 ± 1 (388,342 digits; Prime Pages proof code L2035: "Greer, TwinGen, PrimeGrid,
  LLR"). No twin search is listed among the current applications.
- **Finds.** The project, not the volunteer, handles double checks and the submission to the Prime Pages,
  crediting the finder and the double-checker **[not re-read]**.

### 1.11 Primo and other ECPP programs

Sources: <https://www.ellipsa.eu/public/primo/primo.html>; <https://www.multiprecision.org/cm/ecpp.html>;
<https://github.com/danaj/Math-Prime-Util-GMP>; <https://github.com/tomato42/ecpp-verifier>.

- **Primo** (Marcel Martin): proves any number by ECPP (elliptic curve primality proving) and writes a
  certificate. Linux x86-64 only (built for Ubuntu 18.04), window program only (no command line planned), up to
  64 processor threads, up to 50,000 digits in version 4.3.3 (12 December 2020). Free under an end-user
  licence; not open source as far as the page says. Proofs begun before 4.3.0 cannot be resumed in 4.3.3.
- **Checking Primo certificates.** Independent checkers exist, for example `ecpp-verifier` in Python, which
  checks ECPP, Pocklington and Brillhart–Lehmer–Selfridge certificates produced by Primo.
- **CM / FastECPP** (Andreas Enge): ECPP in the CM software since 0.4.0, run in parallel over many cores;
  certificates in PARI/GP form and in Primo's form, checked with PARI/GP. Record proofs: 10^50000 + 65859, a
  57,125-digit number, the repunits R86453 and R109297 (hundreds of processor years). Prime Pages proof code E3.
- **ecpp-dj** (Dana Jacobsen, in Math::Prime::Util::GMP): ECPP with a stand-alone front end; MIT licence /
  Perl terms.
- **Relevance to `kt`.** None: numbers K·2^m ± 1 have classical proofs (Proth, LLR) that are far faster than
  ECPP. ECPP matters only for a kind without such a proof.

### 1.12 CUDALucas and Mlucas

- **CUDALucas**: Lucas–Lehmer tests of Mersenne numbers on NVIDIA cards (CUDA) **[not re-read]**; its pages
  could not be read (mersenne.ca returned 403). For PRP work on cards, GIMPS now points to PRPLL (download page
  above).
- **Mlucas** (Ernst Mayer): Mersenne LL and PRP tests on processors, including ARM, and the main GIMPS program
  for ARM; an optional Python script fetches work from PrimeNet and uploads proofs
  (<https://www.mersenne.org/download/>; <https://manpages.ubuntu.com/manpages/jammy/man1/mlucas.1.html>, not
  read in full). Its README on mersenneforum.org returned 403.

### 1.13 Proth.exe and proth20 (Yves Gallot)

Source: <https://github.com/galloty/proth20>.

- **Proth.exe** (1998): single-threaded processor program for k·2^n + 1 (Proth's test), which found many
  record primes; a Windows window program **[not re-read]**.
- **proth20** (2020): OpenCL card program for k·2^n + 1 with 3 ≤ k < 10^8 and 32 ≤ n < 10^8; builds for
  Windows, Linux, macOS and a BOINC variant; MIT licence. The README read does not mention checks or
  checkpoints.

### 1.14 Tools for twins, Sophie Germain pairs and constellations

- **Twins and Sophie Germain pairs.** No current stand-alone program covers sieve + test + proof for twins.
  Users chain: a sieve (NewPGen in twin or Sophie Germain mode, mtsieve's `twinsieve` or `sgsieve`; PrimeGrid
  also used TwinGen, named in Prime Pages proof codes, and tpsieve **[not re-read]**), then LLR, PFGW (with
  `&` in an ABC header so the second number is tested only if the first is prime) or PRST.
- **rieMiner** (<https://github.com/Pttn/rieMiner>): searches prime constellations (k-tuples) for the Riecoin
  currency, and in "Search" mode for records. Modes: Solo, Pool, Benchmark (the default, a simulated network)
  and Search. Settings in a text file `Option = Value` (command line overrides): the constellation pattern as
  offsets, minimum tuple length, threads, sieve sizes and workers, refresh interval, an API port, and the device
  for Fermat tests. It shows candidates per second, the ratio of tuples found per length, and an **estimated
  average time to a find** (a block). Processor; an experimental CUDA build for the Fermat tests. Windows and
  Linux (x64, Arm64), Android build steps. GPL-3.0.

### 1.15 Window front ends

- **Prime95** (Windows): menus, one window per worker, status with expected completion dates **[not re-read]**.
- **LLR** (`llr.exe` on Windows) and **NewPGen**: window programs (Section 1.4, 1.8).
- **Primo**: window program only.
- **BOINC Manager**: a simple and an advanced view; tasks with progress, elapsed time, estimated time remaining
  and deadline **[not re-read]**. Computing preferences: use at most a percentage of the processors, use at most
  a percentage of processor time (done by pausing and resuming tasks every few seconds), separate limits when
  the computer is in use or idle, times of day to compute, card use while the computer is in use, memory and
  disk limits (<https://boinc.berkeley.edu/forum_thread.php?id=1971>;
  <https://bazaar.launchpad.net/~ubuntu-branches/ubuntu/lucid/boinc/lucid/revision/23/doc/prefs.php>; the
  current official page returned 404).
- **PrimeNet's web site**: accounts, assignments, results and reports **[not re-read]**.

---

## 2. Reporting a find to the Prime Pages

Sources: <https://t5k.org/notes/faq/add_prime.html>; <https://t5k.org/bios/submission.php>;
<https://t5k.org/primes/page.php?id=122214>.

- **What is accepted.** A **proven** prime only; a probable prime is not enough. It must be large enough for
  the list of the 5,000 largest known primes, or for the top 20 of an archived form. Twin primes are such a form
  ("Twin Primes", subcategory "Twin (p+2)"). The numeric limits are on the site's sizes page, not read here.
- **What the finder does.** (1) Make a prover account once (name; e-mail, photo, web site optional). (2) Make
  a proof code: one per combination of people, programs and projects (for example L2035: Greer, TwinGen,
  PrimeGrid, LLR). The editors want as few and as accurate proof codes as possible; when the programs change,
  the proof code should change. (3) Submit the prime on the submission page, as an expression.
- **Programs.** The program that proved the prime is named in the proof code. A program not yet in the
  database has to be added by the editors **[not re-read]**: `kt` would need its own entry before a find could
  name it.
- **Verification.** The site re-checks submitted primes itself; the entry read shows a PFGW run with the
  machine, the method and the time, and the status "Proven". Twin entries carry the comment "Twin (p+2)".
- **What `kt` could do here.** Write, for each find, a short text with the exact expression in the Prime Pages'
  style (`K*2^m-1`, `K*2^m+1`), the digit counts, the proofs used (Proth for +1, LLR for −1), the PFGW command
  that re-checks it, and the steps above. It must not submit anything itself: `kt` makes no network
  connections, and announcing is the finder's choice (USER_GUIDE.md, "Reporting a find").

---

## 3. Feature matrix

Key: **Y** yes; **P** partly; **N** no; **?** not established here. `kt` = version 0.2.0 plus the current
repository. "Proof file for others" means a file that lets someone else confirm the result much faster than
repeating the test (Pietrzak-type proof or a certificate).

| | forms | processor | card | sieve inside | proof | error check | resume | proof file for others | reads ABC / NewPGen | server / BOINC | auto-tune / bench | throttle / schedule | window |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **kt** | K·2^m ± 1 twins; singles −1, +1 | Y (x86, AVX2/AVX-512) | Y (OpenCL, any maker) | **Y** | **Y**, every find | Y (Gerbicz; GMP check of last product) | Y (by tag) | **Y** (certificate + separate checker) | N | N | Y (load trial, card batch trial) | N | N (planned) |
| Prime95 / mprime | Mersenne (+ others by hand) | Y (x86) | N | P (trial factoring) | Y (LL; PRP + proof) | Y | Y | Y (PRP proof) | N | Y (PrimeNet) | Y | Y (time-of-day, pause-while) | Y (Windows) |
| gpuowl / PRPLL | Mersenne | N | Y (OpenCL; CUDA in PRPLL) | N | Y (LL); PRP | Y ? | Y ? | Y ? | N | P (scripts) | Y ? | N ? | N |
| mfaktc / mfakto | Mersenne factors | N | Y (NVIDIA / AMD) | Y (it is a sieve) | N (factors) | P (self-test, checksums) | Y | N | N | P (AutoPrimeNet) | P (ini settings) | P (ini) | N |
| LLR 4 | many k·b^n ± c | Y | P (llrCUDA) | N | Y | Y (Gerbicz) | Y | N | **Y** | N (used by PrimeGrid) | N ? | N ? | Y (Windows `llr.exe`) |
| LLR2 | k·2^n ± 1 etc. | Y | N | N | Y | Y | Y | Y (Pietrzak) | Y ? | Y (PrimeGrid) | ? | N | N |
| PRST | K·B^N/D + C, factorial, primorial | Y | N | N | Y (default) | Y (Gerbicz–Li) | Y | Y (`-proof`) | N (per README) | Y (PrimeGrid) | P (`-fft`, `-cpu`) | P (`-spin`) | N |
| PFGW | any expression | Y | N | P (trial factoring) | P (N±1 when factored) | P (round-off) | Y | N | **Y** (most formats) | N | N | N | P (old wrapper) |
| genefer22 | b^(2^n) + 1 | Y | Y (OpenCL; all makers) | N | Y (deterministic test) | Y (Gerbicz–Li) | Y ? | Y (Pietrzak–Li) | ? | Y (BOINC) | ? | N | N |
| NewPGen | many, incl. twins, SG, chains | Y | N | **Y** (sieve only) | N | — | Y ? | N | writes them | N | N | N | Y (Windows) |
| mtsieve family | many (table 1.9) | Y | Y (OpenCL, some) | **Y** (sieve only) | N | — | P (re-read output) | N | writes ABC/ABCD/NewPGen | P (PrimeGrid sieves) | N ? | N | N |
| PrimeGrid | many | Y | Y | separate sub-projects | Y | Y | Y | Y | — | **Y** (BOINC) | — | Y (BOINC) | Y (BOINC Manager) |
| Primo | any (ECPP) | Y (Linux) | N | N | Y | ? | Y | Y (certificate) | N | N | N | N | Y |
| CM / FastECPP | any (ECPP) | Y (parallel) | N | N | Y | ? | ? | Y (PARI/GP, Primo forms) | N | N | N | N | N |
| proth20 | k·2^n + 1 | N | Y (OpenCL) | N | Y (Proth) | ? | ? | N | ? | P (BOINC build) | ? | N | N |
| rieMiner | constellations | Y | P (CUDA, experimental) | **Y** | N (Fermat PRP) | ? | ? | N | N | Y (mining pool) | Y (benchmark mode) | N | N |

Rows marked "?" could not be confirmed from the pages read.

---

## 4. Features users evidently expect that `kt` lacks, ranked by value

Value = how much a typical user would miss it, weighed against how much it costs `kt` to add.

1. **A window front end showing progress and expected time** (planned). Best: Prime95 on Windows (one panel
   per worker) and the BOINC Manager (task list with progress, elapsed time, time remaining). Most new users
   expect a window; `kt` already computes the numbers such a window needs (`expected time to next twin`).
2. **Limits on the PC's use: share of the processor, pause while a named program runs, times of day,
   process priority, a "card only when idle" switch.** Best: BOINC (percentage of processors and of time,
   in-use versus idle rules, time-of-day windows) and Prime95 (`during ... else` time windows,
   `PauseWhileRunning`). For a 65 W desktop that is also used for other things this matters a lot; a simple
   form is low priority by default plus "pause while these programs run".
3. **Reading and writing the community's file formats** (Section 6). Best: PFGW, which reads ABC, ABCD,
   ABC2, NewPGen and others; LLR reads NewPGen and ABC. With these, a user can sieve with mtsieve or NewPGen and
   test with `kt`, or sieve with `kt` and check with PFGW, LLR or PRST.
4. **A "find report" for the Prime Pages.** Best: PrimeGrid, which does the double check and the submission
   for the volunteer. No stand-alone program writes what a submission needs. `kt` could write the expression,
   digits, proofs used, a PFGW command, and the steps of Section 2, without sending anything.
5. **Proof files that let others confirm a large find quickly** (Pietrzak-type proofs). Best: PRST
   (`-proof save/build/cert`), LLR2, genefer22 and GIMPS. `kt`'s certificate is checked by re-running the
   tests, which takes hours at 200,000 digits and more; a proof file would make the check minutes. It matters
   most for the large sizes `kt` is meant to make possible for others.
6. **Using the processor and the card at the same time, and several cards.** Best: BOINC (schedules each
   card and the processor separately); mfaktc (one instance per card, `-d`); Prime95 (several workers).
   `kt` runs a hunt on one device (`--card N`); a user with two cards, or a fast processor next to a card,
   leaves work undone.
7. **Sieving on the card.** Best: mtsieve's OpenCL programs (`srsieve2cl` and others) and PrimeGrid's card
   sieve. At large sizes the sieve is a small share of the time, but at 5,000 to 50,000 digits a faster sieve
   shortens every hunt.
8. **A long hardware stability test.** Best: Prime95's torture test, which is the reference for PC stability.
   `kt selftest` checks the card's arithmetic once; a timed "run checked tests for N hours and report any
   failed check" mode for processor and card would tell users with overclocked or hot PCs whether to trust a
   long hunt.
9. **A shareable benchmark.** Best: Prime95 (benchmarks feed a public table) and rieMiner (a benchmark mode
   that is the default). `kt bench`/`kt time` exist; one command that prints "tests per second and expected
   time per find at 10k, 50k, 100k, 200k, 500k digits on this PC", in a form people can post, would help others
   pick a size.
10. **A plain list of finds and a way to avoid searching the same range twice.** Best: LLR (`lresults.txt`),
    PFGW (`pfgw-prime.log`), PRST (`prime.txt`) for the list; PrimeNet and PrimeGrid hand out ranges centrally.
    `kt` keeps JSON records and certificates; an append-only `primes.txt`, and an exportable "ranges searched"
    file (K window, m, seed) so people can share what they covered, would do without a server.

Lower on the list: an e-mail or sound on a find (BOINC and Prime95 have none of note; a window can show it),
signed Windows files, and packages for Linux package managers.

---

## 5. What none of them does well that `kt` could

1. **One choice of kind gives the whole chain: sieve, checked test, proof and a certificate checked by a
   separate program.** Elsewhere the user chains a sieve (NewPGen, mtsieve), a tester (LLR, PFGW, PRST) and
   sometimes a prover, by hand, with file conversions between them; only PrimeGrid hides the chain, and only
   for the volunteer's share of its own searches. `kt` already does this for twins and is adding other kinds
   behind one `--kind` option.
2. **The expected time per find, shown before the hunt starts, for this PC.** rieMiner shows an average time
   to a find while it runs; BOINC shows time per task, not per find; the testers show time per number. `kt`
   measures a test and sieves before it tests, so it can say, before committing hours: "at this size, on this
   card, one twin every ~X; chance of at least one in your chosen time: Y%". No program read here states the
   chance of a find in a chosen time.
3. **A proof and an independent check for every find, plus a ready report.** Testers leave the proof, the
   check by a second program and the submission to the user; PrimeGrid does them centrally. `kt` proves every
   find, writes a certificate, re-checks it with code it shares nothing with, and could add the Prime Pages
   text and the PFGW command (Section 2).

A fourth, smaller one: **a clear window front end for searches of any kind.** The window programs that exist
(Prime95, LLR, NewPGen, Primo, BOINC Manager) each serve one stage or one project; none lets a user pick a kind
of prime and a size and get from sieve to certificate in one window.

---

## 6. File formats worth supporting

Sources: PFGW `abcfileformats.txt` and `newpgenformats.txt` (mirror in 1.6); LLR 4.0.3 `Readme.txt`;
mtsieve `CHANGES.txt`.

### 6.1 The formats, briefly

**NewPGen.** A header line `limit:mode:chain:base:bitmap`, then one candidate per line, `k n` **[not re-read:
the body layout is the one LLR and PFGW read; the format note read documents only the header]**.

- `limit`: how far the file has been sieved.
- `mode`: P (+1), M (−1), T (twins, also triples and quadruples), S (Sophie Germain), C (Cunningham
  chain), B (BiTwin), J (twin Sophie Germain), K (twin chain), Y/Z (lucky +1/−1), A (consecutive), 1/2/3
  (longer chains).
- `chain`: chain length (0 for a single number).
- `base`: b.
- `bitmap`: which forms, added together: 1 = k·b^n + 1, 2 = k·b^n − 1, 4 = k·b^(n+1) + 1,
  8 = k·b^(n+1) − 1, 16 and 32 the same with n − 1, 64 primorial, 128 and 2048 triples and quadruples,
  256 "k varies", 512 consecutive.
- Examples: `99991:T:0:2:3` is k·2^n ± 1 (twins, base 2); `99991:P:0:2:1` k·2^n + 1; `99991:M:0:2:2`
  k·2^n − 1; `99991:S:...` Sophie Germain. Whether `kt`'s fixed-m, varying-K twin sieve needs bit 256 set must
  be checked against NewPGen output before relying on it.

**ABC** (PFGW, LLR). A header `ABC <expression>` with `$a`, `$b`, ... and one line of values per number:

```
ABC $a*2^$b-1 & $a*2^$b+1
800339819235 33178
```

`|` tests every expression on the line; `&` tests the next only if all before were prime (a twin search tests
the +1 side only after the −1 side is prime). A comment `// {number_primes,$b,1}` stops after the first prime
for each value of `$b`. LLR recognises fixed headers such as `ABC$a*%d^$b+%d`; exact header spellings differ
between programs and must be tested with each.

**ABCD** (srsieve, mtsieve, PFGW). `ABCD <expression> [a0 b0 ...]` gives the first values; each following line
gives the change from the line before, which keeps large sieve files small. Values must stay within ±2^63.

**ABC2** (PFGW). Ranges instead of lists: `a: from 1 to 1000 step 2`, `b: primes from 500 to 510`,
`c: in { 0 4 6 }`.

### 6.2 What to add, in order

1. **Write the survivors of `kt`'s sieve as ABC (and NewPGen twin) files.** Then PFGW, LLR and PRST can test
   or re-test them, which makes `kt`'s sieve useful on its own and lets others check `kt`'s verdicts on the same
   candidates (the comparisons in the README were set up by hand).
2. **Read NewPGen twin files and ABCD files of the forms `kt` supports** (K·2^m ± 1 at fixed m; later fixed K).
   Then a user who has sieved deeper with NewPGen or mtsieve can test with `kt` on the card. Refuse files whose
   form `kt` does not support, with a clear message.
3. **Write a plain prime log** in the common one-line style (`K*2^m-1 is prime!`-like lines, one per
   number, plus the twin note), next to the JSON record, so the habits from LLR, PFGW and PRST carry over.
4. **Write a Prime Pages report** per find (Section 2) and the PFGW command that re-checks it.
5. Not needed: Primo or PARI/GP certificate formats (ECPP is not used for these forms). A Pietrzak-type proof
   file (item 5 of Section 4) would be `kt`'s own format; following PRST's or LLR2's design would make it easier
   for others to trust.

---

## 7. The planned window front end

### 7.1 Screens

**Start screen: "What do you want to find?"** Options grouped as a new user would look for them, in this order:

1. **Kind of prime.** A short list with a one-line description and an example each: twin primes
   K·2^m ± 1; single primes K·2^m − 1; K·2^m + 1; later kinds as they come. Kinds the current device cannot
   run are shown greyed with the reason.
2. **Single, double or triple.** Shown only where the kind allows it; the word "twin" or "triplet" next to the
   choice.
3. **Size.** Digits, as a slider with typed entry, marked with the measured or estimated rate and **expected
   time per find on this PC** beside it, plus how that compares with the largest known primes of the kind
   (taken from a table shipped with the program, not from the network). A clear warning when the expected time
   is longer than a year.
4. **Device.** "Best available (recommended)", the processor, or one card by name; later "processor and
   card together". A button "Check this device" runs the self-test.
5. **How long to run.** Until N finds; for a set time; until a date and time; or until stopped. Show the
   chance of at least one find in the chosen time.
6. **Where results go.** The results folder, with a button to open it; the hunt's name (tag), filled in
   automatically.
7. **Advanced** (closed by default): sieve depth, seed and K window, arithmetic (`--reduce`), checked or
   plain chain, threads, batch size on the card, load trial on/off, card number, files to read in or write out
   (Section 6). Every command-line option should be reachable here, and the window should show the equivalent
   command line, so the two stay one program.

A **"Use of this PC"** group, near the device: priority (low by default), share of processor threads, pause
while chosen programs run, run only between set hours, card off while the PC is in use.

**Running screen.** For each hunt:

- stage (checking the device, sieving, testing, proving) and a bar for the stage;
- tests done, tests per second, numbers left after the sieve;
- **expected time to the next find** at the measured rate, and the chance of a find by the chosen end;
- elapsed time and the planned end;
- checks: Gerbicz checks passed and failed (failed must stay 0, shown prominently if not);
- the card's name and, if the driver reports them, temperature and power **[whether OpenCL drivers report
  these portably was not checked]**; the processor threads in use;
- buttons: Pause, Stop (finishes the current batch and saves), and a note that the hunt continues from the same
  point next time.
- A list of past and stopped hunts, with "continue" next to each.

**On a find.** A clear notice (not a pop-up that steals the keyboard): the numbers, the digits, "proved",
"certificate written and checked by a separate program". Then buttons: open the certificate; show the Prime
Pages report (expression, digits, proofs, the steps of Section 2, the PFGW command); copy the expression; open
the results folder. A plain statement that nothing has been sent anywhere and that announcing is the finder's
choice.

### 7.2 What to keep from others and what to avoid

- Keep: Prime95's per-worker status lines, BOINC's time-remaining column and its simple "use of this PC"
  settings, rieMiner's benchmark-first habit.
- Avoid: settings that can only be changed by editing a file (Prime95's time-of-day forms), and splitting
  sieve, test and proof into separate programs.
- The window should run `kt` as it is (the command-line program stays the engine), so a hunt started in the
  window can be continued from the command line and the other way round.

---

## 8. Common complaints, as far as they could be established

The forum threads where these programs are discussed (mersenneforum.org) returned "403 Forbidden" to the
reading tool, so complaints could not be read and quoted. Themes that are widely known in the field, all
**[not re-read]**: many programs to chain by hand, with file conversions between them; options spread over
command lines, `.ini` files and undocumented settings; few window programs, and those mostly Windows-only or
Linux-only (Primo); card programs tied to one maker; save files that do not carry over between versions (mfaktc
before 0.24.0 and Primo before 4.3.0 say so in their own documentation, which is sourced above).

---

## 9. What could not be read or verified

- **mersenneforum.org** (announcement threads, the Mlucas README, mtsieve's home page): 403 Forbidden.
- **rieselprime.de** (the wiki pages on sieves and GIMPS programs): 503 at the time of reading.
- **mersenne.ca** (CUDALucas page): 403. Nothing about CUDALucas here is sourced.
- **BOINC's official preferences page**: 404; the BOINC settings above come from an old copy of its
  documentation and forum threads.
- **PrimeGrid's preferences page**: needs a login.
- **Prime Pages size limits** for the top 5,000 and the twin top 20: on a sizes page not read; the process of
  adding a new program to the Prime Pages' database was not found.
- **gpuowl/PRPLL**: its README does not describe its checks, proofs, work files or tuning; those statements are
  marked **[not re-read]**.
- **NewPGen**: its own documentation was not read; the format comes from PFGW's notes. The `k n` body layout
  is not confirmed by the note read.
- **Prime95's `undoc.txt`** was read only in a third-party copy; its `Throttle` setting was not confirmed.
- **Licences** of LLR, NewPGen, mtsieve and PFGW were not confirmed.
- **Window contents** (what Prime95, LLR, NewPGen and the BOINC Manager show) were not seen: no program was
  run.
- Version numbers are given only where a page read here states them.
