# Changelog

Each version's section is also the text of its release on GitHub.

## 0.8.0

In preparation.

- **The card takes the sparse and spiral kinds.** With `--device gpu`, hunts of `roof`, `gm-norm` and `em-norm` make
  the power of each test on the graphics card's general engine (exact arithmetic modulo any odd number, under the
  Gerbicz–Li check), the base still chosen on the processor; hunts of `gspiral`, `gspiral-mirror`, `gmult` and
  `espiral` make their probable-prime tests there, and every proof stays on the processor. The finds, their
  positions, the certificates, the rejections and the counts of tests and primes are those of the processor's hunt;
  the times, the check counts (`gerbicz_checks`: one per power on the card), the card's failed checks, flagged
  digits and transform error, the record's `device` and the sessions' card fields may differ (the user guide lists
  them).
- **A path of the card for the sparse kinds.** Numbers of `roof`, `gm-norm` and `em-norm` are now tested on the
  card with arithmetic made for their form (one pair of transforms a step, where the general engine needs three),
  inside a proved bound; a number outside that bound uses the general engine as before. The results are the same.
- **A path of the card for three spiral kinds.** Numbers of `gspiral`, `gspiral-mirror` and `espiral` are now tested
  on the card with arithmetic in digits of the Gaussian or Eisenstein base z^m (one pair of transforms a step, where
  the general engine needs three), inside a proved bound. The card recognises such a number from the number itself;
  a number outside the bound, one whose Gaussian or Eisenstein factor is not primitive, and every number of `gmult`
  that is not of this shape use the general engine as before. The results are the same.
- **The card's check is a true check at every size.** The Gerbicz–Li check of the card's powers now always
  compares two different calculations, and the base enters it through the processor too, so an error that repeats
  at every step is caught. Before, for numbers under about 40 digits on the general engine, the check repeated the
  same calculation. Numbers under 64 bits (20 digits) are no longer given to the card: a hunt tests them on the
  processor. No released version used this engine in a hunt.
- **Every card prime is confirmed.** A prime the card reports is recorded only after GMP confirms it (the sparse
  kinds: the certificate written, read back and checked over the whole exponent; the spiral kinds: Fermat's test
  with GMP before the proof). If GMP does not confirm it, the hunt stops with an error that says so, and nothing is
  recorded for that number.
- **Refusals and fallbacks.** A number the card refuses, flags or fails is tested on the processor and counted in the
  session (`card_tests`, `card_to_processor`), each number when it is applied. An error of the card on one batch
  sends that batch to the processor, is said once with its text, and the hunt goes on; after three in a session the
  rest of the session runs on the processor. Failed checks of the card stop the hunt (three numbers in a row or ten
  in a session), as for the kinds of K·2^m ± 1; the kinds of a base b now follow the same rule. The record's
  `device` keeps the card the hunt was made on. Before the hunt the card is checked against GMP on the hunt's
  largest numbers, on the path their tests take and on the general engine (its fallback), and a short trial measures
  its rate on that path: on whole tests where one fits, else estimated from part of a test and said so. The line
  `the card's arithmetic at this size` and the record's `device.arith` name the path. `--device auto` chooses between the card and the processor for these kinds (next point).
- **A hunt of the newer kinds starts in seconds at any size.** A new hunt of the base, sparse and spiral kinds,
  `kt estimate` and `--device auto` time whole processor tests only where one takes at most 2 seconds on one thread.
  Above that the time of a test is estimated from a short part of the same arithmetic, scaled to the whole test, and
  said so (`t_test = … (estimated from part of a test: N of about M squarings timed, …)`; the record's
  `t_test_estimated`). Before, such a hunt ran up to three whole tests first, which takes hours from some hundred
  thousand digits. Not timed in a recorded test.
- **`--device auto` measures both devices for the eleven newer kinds.** For the kinds of a base b, the sparse kinds
  and the spiral kinds, `auto` (the default) no longer always gives the processor. Where a card is found and takes
  the hunt's numbers, the hunt's tests are timed on one thread, on numbers of the size the card's trial uses
  (up to three whole tests where one takes at most 2 seconds, else a short part of one, scaled to the whole test). A hunt whose work ahead would take the processor less than
  about ten seconds at that time runs on the processor with nothing more measured. Otherwise the processor's tests
  per second with the hunt's threads are measured (one whole test on each of the hunt's threads at once, or a short part of one on each where a
  test takes over 2 seconds; scaled from one thread where a whole test would take over 5% of the hunt's predicted
  time, or the run gives no rate, and said so in `cpu_rate_source`) and compared with the card's
  short trial; the card is taken when it makes at least 90% of the processor's rate, so a tie goes to the card. No
  card, a hunt the card does not take, or a failed check runs on the processor. For the powers of a base the hunt
  then uses the times taken for the choice instead of timing them again. One line says the choice, both rates
  and why (a rate estimated from part of a test is said to be one); the `device` event carries the rates, and each
  session run under `auto` and the record of a tag it made keep the choice in a new optional field, `device_choice`.
  A resumed tag keeps the device of its last session. Older records still load; one case changes: a tag made with
  `--device gpu` by an earlier version and resumed with `--device auto` now stays on the card, where an earlier
  version moved it to the processor.
  `kt estimate --device auto` (by the same work rule and threads) and the window's estimates of these kinds make the
  same choice and say why. The finds,
  certificates and counts are those of the processor's hunt whatever is chosen. Where the card overtakes the
  processor is left to a registered test (T59).
- **The command line and the window.** `kt kinds --json` gives these kinds `limits.gpu` (from 20 digits to the
  general engine's largest number); `kt estimate --device gpu` gives the card's rate (for the spiral kinds as
  `card_rate`, still without a time per find) with its source, measured or estimated from part of a test; the window
  offers the card for them and keeps only measured rates.
- **Sieve depth from the cost of a test for the eleven newer kinds.** `--depth auto` for the kinds of a base b, the
  sparse kinds and the spiral kinds no longer sieves to a fixed bound (2^20 × (D/100)²). It sieves to 2^16, then
  doubles the bound while a stage's predicted cost per removed candidate is below the time of a test, weighted by the
  share of the survivors the hunt will test (a target of finds, `--max-tests`, `--minutes`), and stops before the
  sieve would pass half the time of the tests. The next stage is predicted from the slice of the first stage from
  2^15 to 2^16, and the survivors are counted from the sieve itself. A given `--depth` is obeyed as before; hunts
  begun under the fixed rule resume with their depth unchanged. Over a whole range the finds are the same at any
  depth; with a target of finds the first find may be another prime of the range, since the survivors are tested in
  a shuffled order. The record's new optional field `sieve_value` gives the test time the rule weighed.
  `kt estimate` of these kinds now runs the same sieve and rule, given or measuring a rate (without one, with
  `--no-trial`, it still uses the fixed rule and says so).
- **The card's test counts its threads in the depth rule.** On the card a test is now weighed at its seconds per test
  times the hunt's threads: a removal saves one test's wall time, and the sieve's stages are counted in
  thread-seconds spread over all the threads. Hunts of K·2^m ± 1 on the card begun from 0.8.0 therefore sieve deeper
  than before; `kt estimate` predicts the same.
- **Small card hunts of the base kinds start sooner.** The card's batch trial tries no batch larger than the tests
  the hunt can make and lasts in proportion to them; the hunt takes its test time from the trial instead of testing
  and discarding a whole batch first (without a trial, from a group timed after its kernels are built); and a batch
  filled only in part runs on 1, 8 or 64 lanes, the least that hold it, instead of every lane of the batch.
- **The separate checker needs no GMP.** `recheck_cert.py` checks every certificate with Python's own integers when
  given `--no-gmp`, or by itself when the gmpy2 package is not installed. The verdicts and messages are the same, and
  it says which arithmetic it used. A find can so be checked without the library the program proves with; it is
  slower at large sizes.
- **"Not proved", not "composite".** A probable prime of a spiral kind whose square-root search gives up is now
  reported "not proved". Before, it was called composite, though nothing had shown that. No such number was ever
  recorded as a find.
- **PFGW for the base and sparse kinds.** The new `software/pfgw_helper.py` writes the expression and helper files
  PFGW needs from a certificate, and the user guide shows the commands for every kind but the spiral ones. They
  were tried on one small find of each of these kinds (151 to 482 digits): PFGW proved all eight numbers (a trial noted in `LOG.md`, not a registered test).
- **The window's Check again runs without gmpy2.** It runs the separate checker with any Python 3 and says which
  arithmetic was used; without gmpy2 it says the check can take minutes for large numbers and how to install it.
- **Proofs of the powers of a base are re-checked on several threads.** The re-check of a certificate of
  `gfermat`, `cyclo-plus`, `cyclo-minus` and `cyclo` runs its full-length calculations side by side: in a hunt on
  the hunt's threads, in `kt prove` and `kt recheck` on `--threads` (new there; default all logical CPUs), and in
  the window's Check again on the threads of Settings. The checks and the verdicts are the same.
- **Tests.** Certificates with one field changed are refused by `kt` and by the checker in both arithmetics, for
  every kind.

## 0.7.0

12 December 2026. A pre-release: it works and is checked, but it is still being developed. The user guide
(`USER_GUIDE.md`) describes everything below.

- **The card takes the −1 cyclotomic number.** With `--device gpu`, hunts of `cyclo-minus` now run the Fermat tests
  of b^(2^n) − b^(2^(n−1)) − 1 on the graphics card, and hunts of `cyclo` run both of their numbers there (the −1
  number of each b whose +1 number is proved prime), at levels n from 11 to 23 and for every b a hunt takes (below
  2^31), except the smallest few (b = 3 at every n, b = 4 from n = 19 and b = 5 at n = 23), which go to the
  processor. In 0.6.0 these numbers ran on the processor with GMP only. The card's exact arithmetic folds the square
  with a few additions (b^(2^n) is b^(2^(n−1)) + 1 modulo this number), under the same Gerbicz check; a number whose
  check fails is tested again with GMP. Its two-prime arithmetic reaches less far in b than for the +1 number (49,009,372 at
  n = 11 down to 3,063,074 at n = 19); above that, and from n = 20, it uses three primes. The bound is proved in the research notes.
  Whole tests of this number on the card have been compared with GMP at n = 11 to 13; above that only shorter
  pieces have been. The sessions' `card_tests` and `card_to_processor` now count the tests of every number, not
  only the first. The proofs stay on the processor. Before a `cyclo` hunt the card is checked against GMP for both
  numbers, and a lone −1 number is tested by itself, not in a batch.
- **The −1 number's card tests are counted, and a card error on one does not stop a hunt.** In a `cyclo` hunt on the
  card, the checks of the −1 number's tests (`gerbicz_checks`, `gerbicz_failures`, `fft_fallbacks`) are now added to
  the record; an error of the card on such a test now has that number tested on the processor, counted as handed to
  it, and the hunt goes on.
- **In the code, not yet used by any hunt: a general exact test on the card.** A new part of the card's code tests
  any odd number, not only the forms above: Montgomery multiplication on the three-prime transform, under the
  Gerbicz check, for the Fermat test and for the powers the sparse kinds' proofs need. Its bound is proved in
  integer arithmetic (`research/card_all_kinds_design.md`), and it has been compared with GMP in whole tests up to
  13,395 digits and in the first steps of tests at about a million digits. It is the first planned card path for `roof`,
  `gm-norm`, `em-norm` and the spiral kinds; no command uses it in this version.
- **Corrected: the line of the base kinds no longer says they run on the processor only.** Since 0.6.0 the card takes
  `gfermat`, `cyclo-plus` and `cyclo` (and now `cyclo-minus`), but `kt prove` and hunts on the processor said the kind
  "runs on the processor only". The line now says that the proofs run on the
  processor and that with `--device gpu` the card makes the Fermat tests at n = 11 to 23; `kt estimate` and the
  refusal of a device that cannot test these numbers say the same.

## 0.6.0

11 December 2026. A pre-release: it works and is checked, but it is still being developed. The user guide
(`USER_GUIDE.md`) describes everything below.

- **The graphics card for the powers of a base.** With `--device gpu`, hunts of `gfermat`, `cyclo-plus` and
  `cyclo` run the Fermat tests of their first number (b^(2^n) + 1, or b^(2^n) − b^(2^(n−1)) + 1) on the card,
  several numbers at once, at levels n from 11 to 23 and for every b a hunt takes (below 2^31), apart from a few
  of the smallest b at some levels. Up to a proved limit per n (n up to 19) the card uses two primes, above it and
  from n = 20 three. The arithmetic is exact and under the same Gerbicz check as the processor's test. A failed
  check, and every b the card does not take, goes to the processor. Whole tests have been compared with GMP up to
  n = 16; above that only short pieces have been (the hardest starting values at every n, n = 21 to 23 in a test
  run by hand). `--device auto` still gives the processor for these kinds. The proofs, `cyclo-minus` and the −1
  number of `cyclo` stay on the processor, and the certificates do not change. Before a hunt the card's test is
  compared with GMP at the hunt's n and b, and a short batch trial picks the batch. The record's
  `settings.reduce_resolved` says `card` when the card made a test in the last run (else `vfft`); its sessions
  name the card and count the tests the card made (`card_tests`) and those it handed to the processor
  (`card_to_processor`). A new tag on the card measures its test time (`t_test`) with one batch on the card, not
  with three GMP tests, which was slow at large n. If the card fails during a hunt, the hunt stops with the
  error, as for the other kinds. `kt kinds --json` gives `limits.gpu`.
- `kt estimate --device gpu` for these kinds measures the card with the same short trial, or gives no estimate
  with `--no-trial` and no `--rate`. `kt kinds` and `kt kinds --json` (`devices`, `limits.gpu`) and the window's
  device choice say which kinds take the card and where.
- Square-root and root-of-unity searches in the sieves can no longer loop forever when a fault gives them a
  composite modulus; they now answer 'no root'.
- **Faster and deeper sieves for the powers of a base, roof, gm-norm, em-norm and the spiral kinds.** The sieve
  keeps exactly the candidates it kept before at every depth, apart from the numbers with an algebraic factor
  (last point below); it gets there with less work:
  - `gfermat`, `cyclo-plus`, `gspiral`, `gspiral-mirror` and `espiral` generate only the primes that can divide
    these numbers (p = 1 mod 2^(n+1), 3·2^n, 4L or 6L), not every prime.
  - Roots and classes are found with the K·2^m sieve's arithmetic, without building and
    sorting a list. Where the window holds few b against the roots of a prime, each b is tested against that
    prime directly.
  - gm-norm and em-norm: one power per trial factor instead of two, and trial factors with a small prime factor
    are skipped before any power.
  - `gmult` finds its classes with the same arithmetic: one root of each equation, then all the others
    from it, instead of a tree of square roots.
  - Every kind of these families now sieves to 2^62 in bounded memory (before, the spiral kinds stopped at 2^40,
    and deep bounds of the others could not be reached in practice). The sieving primes are made once and shared
    by all threads: those up to 2^26 as numbers, the larger ones as the gap to the one before, one byte each. At
    2^62 that is about 150 MB in all, plus 8 MB for each thread. A bound above 2^62 is refused, with the reason
    (the arithmetic needs primes below 2^63).
  - `--depth auto` for these families now goes up to 2^62 (it stopped at 2^40, reached at about 102,000 digits).
    The rule itself is unchanged.
  - New: candidates whose number has an algebraic factor are removed before the sieve. `gfermat`: b a perfect odd
    power. `cyclo-plus` and `cyclo`: b = c^k with k prime to 6. Roof: k = c² + 2 (m even) or k = 2d² − 2 (m odd),
    where the number splits into two factors. These numbers are always composite. `cyclo-minus`, `gm-norm`
    and `em-norm` have no such factors; the spiral kinds have some, which are not removed because the gain would
    be negligible (`research/sieve_techniques.md` says why).

## 0.5.0

11 December 2026. A pre-release: it works and is checked, but it is still being developed. The user guide
(`USER_GUIDE.md`) describes everything below.

Kinds of prime: a fourth family of four kinds, 20 kinds in all (`kt kinds`).

- **Spirals on the square and triangular grids**, from a point z = a + b·i (i the square root of −1) or
  z = a + b·ω (ω a cube root of 1 other than 1) raised to a power L: `gspiral` (|z^L − i|², L a power of 2, a and
  b both even or both odd), `gspiral-mirror` (|z^L + i|², the same conditions), `gmult` (|(1 + i)^j·z^L − i|²,
  1 ≤ j ≤ 64) and `espiral` (Norm(z^L + ω), L = 2^k or 3·2^k). A hunt walks along one row b with a growing; the
  row and the range of a are chosen from `--digits`, or given with `--l`, `--b`, `--a-lo` and `--a-hi` (and `--j`
  for `gmult`).
- Proof: each probable prime is proved by a point of large known order on an elliptic curve with complex
  multiplication (the Goldwasser–Kilian criterion). The curve's extra symmetry tells the program in advance how
  many points the curve has when N is prime, and a point whose order is a product of small known primes and larger
  than (N^(1/4) + 1)² can exist only when N is prime. A proof costs about forty tests of the same size in short
  trials; not yet measured in a recorded test.
- New certificate format `kt-cm-cert-1`: the curve, the point and its order with the order's factors. The program
  checks it before writing it and after, `kt recheck` reads it, and the separate checker `recheck_cert.py` checks
  it with code of its own.
- **"Not proved"**: on a few lines of the grid, where c·z^L is a whole number times a unit (on the square grid
  the axes and the diagonals a = ±b; on the triangular grid six lines through 0), the proof cannot be made unless
  the power of the ramified prime is odd. A probable prime there is recorded and counted as "not proved", gets no
  certificate and is not a find. With c = 1 these numbers are generalised Fermat numbers B^(2^n) + 1 on the
  square grid, which `kt prove --kind gfermat` proves when B is below 2^32 (on a diagonal B = 2b²); on the
  triangular grid the lines a hunt meets (a = 0, a = b, a = 2b, 2a = b) give W² ± W + 1, which `cyclo-plus`
  covers only as W² − W + 1 with W a power b^(2^(n−1)).
- The four spiral kinds run on the processor only, with GMP. `kt estimate` gives no estimate for them: no rule
  for how often they are prime has been checked against a direct count.
- Checked in the program's own tests at small sizes: hunts prove every number GMP calls prime, or record it as
  "not proved" exactly on the lines the rule names; no composite gets a certificate; forged and spoiled
  certificates are refused; the program, the separate checker and an independent prototype agree on several
  hundred primes of each kind. No recorded test has timed these kinds yet.
- Not built: the step-changing spiral |z·(z + 1)···(z + h − 1) − i|², whose candidates would need a sieve of
  their own.

Commands:

- `kt prove --kind NAME --a A --b B --l L` (and `--j J` for `gmult`) proves a spiral number. For every kind a
  missing option, or one the kind does not take, is now refused as soon as the command line is read, with one
  message that names the options the kind takes (exit code 2). The spiral kinds' last line is a `verdict:` line,
  as for the other families.
- `kt hunts` shows the size of a hunt of a base b, of the sparse kinds and of the spiral kinds as its range and
  the digits the range spans (for example `p in [5, 40), 3 to 19 digits`), where before it showed the digits of
  the range's first number only. `--json` adds the fields `size`, `range` and `digits_range` and keeps the old
  ones. The window's list of hunts shows the same.
- A hunt over a range given on the command line (b, k, p or a) that stops after one find by default now says so
  in its first lines, with the options for more.
- `kt kinds` keeps to 100 columns: each kind's description is on the lines under its equations.
- The lines of the powers of a base call the program's own checked test by that name, as the guide does.
- `kt recheck` and the help name all five certificate formats.

Changes of behaviour, and faults found by the recorded test T57 that are mended:

- **`kt prove` exit codes (a change of behaviour).** The exit code now says the verdict, the same for every
  family: 0 a proven prime, 1 not a prime, 3 a probable prime not proved by this method (spiral kinds), 2 a
  mistake (an option, numbers outside the kind's rules) or any other error. Before, it exited with 0 for every
  verdict and with 1 on an error. A script that took 1 to mean an error should now take 2. The window reads the
  new codes.
- `kt prove --kind gfermat` refuses an odd b (b^(2^n) + 1 is then even), as its hunts never take one; before, it
  answered "not a prime".
- A spiral number that is not proved names another kind's command only when the number is of that kind's form
  (B^(2^n) + 1 with B below 2^32 for gfermat, W² − W + 1 with W a power b^(2^(n−1)) for cyclo-plus); otherwise
  it says that no kind in the program proves it. Before, a hunt's last line said gfermat "may prove" every such
  number of the square grid, which was wrong for gmult and for B of 2^32 or more. `kt prove` gives the same line.
- A hunt of a base b now records what its tests ran with: `reduce_resolved` `vfft` and `chain` `checked` for the
  program's own checked test, `generic` and `gmp` for GMP, and the `--reduce` asked for. Before, every such record
  said `generic` and `gmp`. These fields are no longer compared on a resume (the path is chosen in each run), so
  older records resume as before. The progress event and the status file add `reduce` and `chain`.
- gm-norm and em-norm: the expected tests per prime of a hunt and of `kt estimate` are worked out over every
  prime p of the range (survivors expected over primes expected). Before, they were those of the range's middle p,
  about 4.5 and 5.6 times too many over the ranges of T57. The test time is measured at the middle of the range, not at its
  smallest p.
- The stop line of a hunt says `range used up`, as `kt hunts` does, where it said `survivors exhausted`; the
  record and the JSON keep `survivors exhausted` (code `range_used_up`).
- Help: the spiral kinds are listed under `--primes`, and `kt prove --help` gives the exit codes.

## 0.4.0

10 December 2026. A pre-release: it works and is checked, but it is still being developed. The user guide
(`USER_GUIDE.md`) describes everything below.

Kinds of prime: seven new kinds in two new families, 16 kinds in all (`kt kinds`).

- **Powers of a base b**, at a level n chosen with `--n` (b is any whole number from 2 up; the number is built on
  b^(2^n), b multiplied by itself 2^n times): `gfermat` (generalised Fermat primes b^(2^n) + 1, b even),
  `cyclo-plus` (b^(2^n) − b^(2^(n−1)) + 1), `cyclo-minus` (b^(2^n) − b^(2^(n−1)) − 1) and `cyclo` (the two
  together: twin primes that differ by 2). The range of b is chosen from `--digits`, or given with `--n`,
  `--b-lo` and `--b-hi`.
- **Sums of a few powers of 2 or 3**: `roof` (2^(2m) − k·2^m + 1, k a multiple of 3; `--m`, `--k-lo`,
  `--k-hi`), `gm-norm` (the Gaussian Mersenne norms 2^p ± 2^((p+1)/2) + 1) and `em-norm` (the Eisenstein Mersenne
  norms 3^p ± 3^((p+1)/2) + 1), for prime p (`--p-lo`, `--p-hi`). For each p only one of the two signs can be
  prime, and the program takes that one.
- Proofs: for the powers of a base, the N − 1 test (Pocklington's theorem) for the +1 numbers and the N + 1 test
  (Morrison's theorem) for the −1 numbers; for `roof` and `gm-norm`, Proth's test; for `em-norm`, Pocklington's
  test with the prime 3. For the last three the test itself is the proof, and each of its steps is covered by an
  error check (of the Gerbicz kind).
- New certificate formats `kt-base-cert-1` and `kt-sparse-cert-1`. The separate checker `recheck_cert.py` reads
  them; it works out each number again from the certificate's few parameters.
- For `gfermat`, and for the +1 numbers of `cyclo-plus` and `cyclo`, the program's own checked test on the
  processor (several numbers at once), used up to a limit on b set in the program for each n (about 5 million at
  n = 7 down to about 740,000 at n = 16), at levels n from 7 to 16 and with AVX2 (with FMA) or AVX-512.
  `--reduce auto` (the default) times it against GMP at the start of each run and takes the faster; `vfft` asks
  for it, `generic` for GMP. Outside its limit, and for `cyclo-minus` and every other −1 number, GMP is used; a
  failed check is repeated with GMP.
- All seven run on the processor only; `--device gpu` is refused for them. `kt sieve` and `kt hunt family` do not
  take them.
- Checked in the program's own tests: hunts at small sizes find exactly the primes that a plain count with GMP
  finds, the program's own checked test gives GMP's verdicts, and the certificates pass the separate checker. No
  recorded test has timed them yet.
- Forms over the Gaussian and Eisenstein integers off the real axis (the "spiral" forms) were examined and not
  built: no factored part of N − 1 or N + 1 is known for them, so the program's proofs do not apply.

The window (stage 2):

- **Settings**: default results folder, device, processor threads, low priority, light or dark colours, and the
  time after which the window's server ends with no page open.
- **A welcome** on the first run: the first kind to look for and the results folder.
- **Hunts and finds** has a Finds list across all hunts of the results folder, with a filter by kind.
- A find has **Show certificate**, **Check again** (the program's own re-check, and with Python 3 and gmpy2 the
  separate checker as well) and a **report text** to copy.
- **Tools**: prove one number or group, estimate the time per find, and the graphics card's self-test.
- **Run at low priority** (on by default in the window): below normal priority on Windows, nice 10 on Linux.
- **Pause and Resume**. Pause saves and stops the hunt at the end of its current batch; Resume starts it again
  from where it was saved, with the same settings.
- The kinds are shown under family headings; each family's own size fields (n and b, m and k, p) are under More
  settings. Where no estimate can be given, the panel says "Not estimated" and why. Help shows the server's real
  idle time. Alt+1 to Alt+6 choose the six screens.
- On Windows the window's default results folder is now the Documents folder Windows names, also when it has been
  moved (for example into OneDrive), so it is the folder the installer made.

Commands:

- `kt recheck FILE`: check a certificate of any format again with plain GMP (`--json` for one JSON document).
- `kt prove` takes `--b` and `--n` for the powers of a base, `--k` and `--m` for `roof`, and `--p` for `gm-norm`
  and `em-norm`; for every kind its last line begins `verdict:`.
- `kt estimate` and `kt hunt record` take the new kinds and their size options.

## 0.3.0

10 December 2026. A pre-release: it works and is checked, but it is still being developed. The user guide
(`USER_GUIDE.md`) describes everything below.

Kinds of prime:

- Nine kinds, chosen with `--kind` on `kt hunt record`, `kt sieve record` and `kt estimate`; `kt kinds` lists
  them. `twin` (the default, as before), single primes `riesel` (K·2^m − 1) and `proth` (K·2^m + 1),
  `sophie` and `cunningham2` (pairs p, 2p ± 1), `twin-sophie` (a twin whose lower prime is a Sophie Germain
  prime), `chain3` and `chain3-2` (Cunningham chains of three) and `bitwin` (bi-twin chains).
- Every find of every kind is proved (LLR for each number K·2^m − 1, Proth's test for each K·2^m + 1) and gets
  a certificate. The kinds other than twin write the new format `kt-cert-2`, one line per number;
  `recheck_cert.py` reads it. Twins keep `kt-cert-1`.
- `--finds N` sets the target for any kind; `--primes N` is the same for single primes, `--twins N` for
  twins. `--finds none` runs until the hunt is stopped.
- The lines and summaries of each kind name its own finds (prime, pair, triple, chain, bi-twin) and count the
  tests of the first number and of the other numbers apart. `--max-tests` counts tests of the first number.
- Checked in test T56 (10 December 2026, on the development code of that day, before `kt prove` and the
  window; short runs at 120 to 5,000 digits): 54 finds of all nine kinds, on the
  processor and, for five kinds, on the card; all proven, all certificates passed the separate checker, and
  PFGW proved all 102 numbers again.

The window:

- `kt gui` opens a window: a page served on this computer only (127.0.0.1, with a random token for each run),
  in Microsoft Edge's app mode on Windows where Edge is found, else in the default browser. Screens: New hunt
  (kind, size, device, when to stop, the expected time per find measured on this PC, and the same command for a
  terminal), Running, Hunts and finds (with Continue), a find, and Help.
- Hunts started from the window are programs of their own and go on when the window closes. The server ends
  10 minutes after the last page closed (`--idle-minutes`). Options `--results`, `--port`, `--no-open`.
- This is a first stage: no settings screen, pause, low-priority running, report text, re-check button or
  first-run welcome yet. On Windows a console window shows beside the window.
- The Windows installer's Start-menu entry **kt** now opens the window; the command window is **kt command
  line**. The installer offers to open the window when it ends.

Hunts:

- A record hunt goes on to the next window of K by itself when every K left after the sieve is tested
  (`--next-window auto|on|off`; auto is on unless `--k-count` is given). Its sieve files are
  `sieve/<tag>.w<N>.sieve`. It ends with `no next window` when every odd K of the chosen bits has been
  searched; with `--k-count` or `--next-window off` it ends with `survivors exhausted` as before.
- A hunt can be stopped by writing `stop` into `<results>/<tag>.control`, and keeps its state in
  `<results>/<tag>.status.json`.
- The lock file names the process and computer that hold the tag. A lock left by a run that no longer runs is
  taken over, with one line of notice; a lock from another computer is not touched.
- `--progress json` writes one JSON object per line for every event of a hunt; errors carry codes. The format is
  in `PROGRESS_JSON.md`, now shipped beside the guide.

The graphics card:

- Numbers K·2^m + 1 as well as K·2^m − 1, so every kind can use the card for its first number.
- The card's table reaches sizes up to about 75.7 million digits (lengths up to 2^24). The settings above
  2^18 (about 1.2 million digits) are not tuned; those sizes were checked for correctness only, with short runs
  against the model and GMP at the smallest size of each setting. Whole tests at the largest sizes take very long on the test PC and were not run.
- The summary line of a card session now describes the card (batch, its trial's rate, the arithmetic) instead
  of the processor's arithmetic, which did not run.

Commands:

- `kt prove --kind NAME --k K --m M`: prove or disprove every number of a kind for one K and m, with a
  certificate.
- `kt estimate`: the expected tests and time per find, and the chance of finds in a time.
- `kt hunts`: the hunts of a results folder and their state.
- `--json` on `kt kinds`, `kt devices`, `kt selftest`, `kt estimate` and `kt hunts`.

Fixes:

- A lock file left behind by a crashed or killed run no longer has to be deleted by hand: the next run of the
  tag takes it over (see Hunts).
- When the disk is full while a certificate is being written, the record saved with the error now takes the
  whole position back, so a resume tests it again and counts it once. A full disk is reported with its own
  error code.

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
