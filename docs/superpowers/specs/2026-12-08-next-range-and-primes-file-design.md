# `kt hunt`: the next K range by itself, the single primes kept, and the pool line (design)

Date: 8 Dec 2026. Status: the two features were decided by the author on 8 Dec 2026 ("this can be added as an
extra option in the software"; "we will go with your recommendation" for the primes file). The author then left
the choices to me for the night, so everything below the "What" section is my call and is listed again at the
end. Nothing is built; building waits for the end of the timed hunt T35.

## What and why

1. **The pool line.** A record hunt sieves one window of odd K, at most 10^9 of them. At 10,000 digits such a
   window is expected to hold about 5 twins, at 20,000 digits about 1. A user who asks for 3 twins is not told
   that the window may hold fewer. `kt hunt` prints at the start how many twins its pool is expected to hold
   and the chance that it holds fewer than asked for.
2. **The next range by itself** (idea B3). With a new option, a hunt whose window is used up before its stop
   condition goes on in the next window instead of stopping, so the user never meets the trap.
3. **The single primes kept** (idea E4). A hunt proves many primes K·2^m − 1 whose +1 side is composite and
   keeps only their count. Their K are written to a file next to the record: they are proven primes, they cost
   nothing more to keep, and they are the raw data for checking the count model.

## Not in this change

Family hunts keep today's behaviour for the range (their range is in c, set by the user); they do get the
primes file. No change to what is tested, in what order, or to any existing record: a hunt without the new
option writes the same record as today, plus the primes file.

## What would make it a failure

- An existing tag can no longer be resumed, or a hunt without the option behaves differently from today.
- The same K is tested twice in one hunt, or a K of the stated range is skipped without the record saying so.
- The primes file disagrees with the record after a stop, a kill or a resume.

## Approaches considered for the next range

1. **Parts (chosen).** A hunt is a chain of parts. Part 1 is today's hunt and today's record. When its window
   is used up, part 2 is a hunt of the same settings on the window directly above, with its own sieve file and
   its own record `<tag>.p2.json`, and so on. The stop conditions count over all parts. Each part's record is
   a normal record, so every tool that reads records keeps working.
2. One record with a growing list of windows. One file to read, but the record format changes for everyone,
   the sieve file and the order of tests (a shuffle of one window's survivors) would need a second level, and
   old records would need a conversion.
3. A larger window (lift the cap of 10^9). No new mechanism, but the sieve's memory and time grow with the
   window before the first test runs, and a user at 20,000 digits would sieve many windows' worth for one twin.

## Behaviour

- **Option:** `kt hunt record ... --next-range` (off by default). It is not a stored setting: like the stop
  conditions it may be given or left out on any session of the tag.
- **When a part's survivors are all tested** and no stop condition is met: without the option the hunt stops
  with the status it has today. With it, the hunt prints one line ("K range used up after N tests with T
  twins; going on with part P: K odd in [lo, hi)") and starts the next part.
- **The next window** is the one directly above: its first K is the last window's end, with the same number of
  odd K. At the top of the K span (2^k_bits) it wraps to the bottom (2^(k_bits−1)). A part that would overlap
  part 1's window is not started: the hunt stops with "all odd K of k_bits bits have been used"; with 40-bit K
  (2^38 odd K) and windows of 10^9 that is after 274 parts.
- **Same settings in every part:** m, digits, K bits, window length, seed, depth rule, reduction and order.
  The test time is not measured again: a later part takes t_test and, under `--depth auto`, the depth from
  part 1, so the parts can be compared and no time is spent timing. The order of the tests in part P is the
  seeded shuffle with the seed and P mixed, so parts do not share an order.
- **Stop conditions over all parts:** `--twins` counts the proven twins of all parts, `--max-tests` the −1
  tests of all parts, `--minutes` the session as today.
- **Files:** part 1 as today (`<tag>.json`, its sieve file, certificates). Part P ≥ 2: `<tag>.p<P>.json` and a
  sieve file of its own, certificates named as today (they carry K and m, so they cannot collide). One lock,
  `<tag>.lock`, covers all parts. A tag may not end in `.p<number>`.
- **Resume:** the same tag resumes the last part that exists. Earlier parts must be finished (window used up);
  if one is not, the hunt refuses and names it.
- **Each part's record** carries `part` (absent = 1) and, from part 2 on, `first_part` = the tag, so a record
  found alone can be traced.
- **The progress line** shows the totals over all parts and the part number; the expected time to the next twin
  no longer ends at the window.

## The pool line (printed with or without the option)

After the sieve depth is known: "[tag] this K range is expected to hold about X twins (model of T13/T18); the
chance that it holds fewer than the N asked for is about Y%". X comes from the same model the expected times
use; Y from a Poisson count with mean X less the twins already found. With `--next-range` the second half reads
"when it is used up the hunt goes on in the next range". Without the option and with Y above 10%, a third line
names the option.

## The primes file

- `<results>/<tag>.primes.txt` (part P: `<tag>.p<P>.primes.txt`), plain text, one line per −1 side proven
  prime, in test order: `K m index verdict`, where index is the position in the test order and verdict is
  `single` (the +1 side is composite) or `twin`. Family hunts write the form as it is normalised, K and m.
  A first line starting with `#` says what the file is.
- Lines are written when a batch's results are applied in order, before the record is saved.
- **Agreement with the record.** The record's position (`next_index`) is the truth. On resume, lines with an
  index at or above `next_index` are dropped (they belong to results the record never saved and are done
  again), and the number of lines left must equal the record's count of −1 primes; if it does not (the file
  was edited or lost), the hunt says so, renames the file to `.primes.bad` and starts a new one whose first
  line says from which position on it is complete.
- A tag begun before this change has no file: on its next session a file is started whose first line says
  "complete from position N on; C earlier primes were counted but not recorded".
- In the checked order a line is written only after the LLR test has proved the number prime, so every line is
  a proof by GMP arithmetic, as for twins. In the plain order with the own transform the −1 verdict is not
  confirmed with GMP (an open minor point of the review); there the verdict word is `single-unconfirmed`
  unless the hunt re-tests it with GMP, which it does for the primes file (one extra GMP test per −1 prime,
  about 0.2% of tests).

## How it is checked

Tests first, each watched to fail:

- the next window: directly above, same length, wraps at the top, stops before overlapping part 1;
- a 300-digit hunt with a small `--k-count` and `--twins` larger than the window holds, with `--next-range`:
  crosses into part 2 and part 3, never tests a K twice, reaches the target, and the totals equal the sums of
  the parts; without the option the same hunt stops as today and its record is byte-for-byte what it was;
- stop and resume inside part 2; a missing or unfinished earlier part is refused;
- `--max-tests` across a part boundary stops at exactly that many tests;
- the primes file: every line is a prime by an independent GMP test; lines equal the record's count after a
  normal stop, after a stop mid-batch, after a kill simulated by adding lines beyond the record's position,
  and for a tag begun without the file;
- the pool line: X and Y against values worked out by hand for one case; no line change for family hunts.

Then a pre-registered whole-program test in TESTS.md (T41): a hunt for 3 twins at 300 digits and one at 2,000
digits with windows sized to hold about 1 expected twin, which must cross at least one part boundary and prove
3 twins each, all certificates re-checked, every line of the primes files re-checked with an independent tool.

## Left to the builder

Names of functions and fields beyond those above, the exact wording of the lines, and how the totals over parts
are carried in memory.

## My calls in this design (the author was away; to be told on return)

1. Parts with one record each, not a new record format.
2. The next window is the one directly above, not a window from a new seed (no overlap, nothing random).
3. Later parts reuse part 1's test time and depth.
4. The option is `--next-range`, off by default on the command line; on by default on the page (as written in
   the front-end design).
5. The primes file is plain text with K, m, position and verdict, and the record's position decides after a
   kill.
6. The pool line is printed for every record hunt, with or without the option.
7. Family hunts get the primes file but not the next range.
