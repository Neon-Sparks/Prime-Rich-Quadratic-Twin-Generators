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
  odd K. A window is one interval and never crosses the top of the K span (2^k_bits): the window that reaches
  the top is cut short there, the next one starts at the bottom (2^(k_bits−1)), and the last one is cut short
  where part 1's window begins. Each part's record states its real range and number of candidates, so no K of
  the span is skipped or tested twice. After the last one the hunt stops with "all odd K of k_bits bits have
  been used"; with 40-bit K (2^38 odd K) and windows of 10^9 that is after about 276 parts.
- **Same settings in every part:** m, digits, K bits, seed, depth rule, reduction and order; the window length
  too, except for the two cut windows. The test time is not measured again: a later part copies t_test and its
  samples from part 1 and, under `--depth auto`, sieves to the depth part 1 reached (run as a fixed depth, while
  its record keeps the rule "auto" and names part 1 as the source of the timing), so the parts can be compared
  and no time is spent timing. The order of the tests in part P ≥ 2 is the seeded shuffle with the seed and P
  mixed; part 1 keeps exactly today's order.
- **A part is finished** when every survivor of its window has been tested (its position equals its number of
  survivors), whatever its status word says: a part whose last survivor gave the last twin wanted is finished
  too.
- **Stop conditions over all parts:** `--twins` counts the proven twins of all parts, `--max-tests` the −1
  tests of all parts, `--minutes` the session as today.
- **Files:** part 1 as today (`<tag>.json`, its sieve file, certificates). Part P ≥ 2: `<tag>.p<P>.json` and a
  sieve file of its own, certificates named as today (they carry K and m, so they cannot collide). One lock,
  `<tag>.lock`, covers all parts. No tag name is newly forbidden (an existing tag may be called `x.p2`):
  before a part's record is created, a file already at that name that is not this hunt's part (its
  `first_part` is not this tag) stops the hunt with a message naming it.
- **Resume:** the same tag resumes the last part that exists. Earlier parts must be finished (window used up);
  if one is not, the hunt refuses and names it.
- **Each part's record** carries `part` (absent = 1) and, from part 2 on, `first_part` = the tag, so a record
  found alone can be traced.
- **The progress line** shows the totals over all parts and the part number; the expected time to the next twin
  no longer ends at the window.

## The pool line (printed with or without the option)

After the sieve depth is known: "[tag] this K range is expected to hold about X twins (model of T13/T18); the
chance that it holds fewer than the N asked for is about Y%". X comes from the same model the expected times
use: X = (survivors not yet tested) / (expected tests per twin), so on a resume it speaks of what is left. Y is
the chance that a Poisson count with mean X is below the twins still wanted (the target less the twins already
proven). With `--next-range` the second half reads
"when it is used up the hunt goes on in the next range". Without the option and with Y above 10%, a third line
names the option.

## The primes file

- `<results>/<tag>.primes.txt` (part P: `<tag>.p<P>.primes.txt`), plain text, one line per −1 side proven
  prime, in test order: `K m index verdict`, where index is the position in the test order and verdict is
  `single` (the +1 side is composite) or `twin`. Family hunts write the form as it is normalised, K and m.
  A first line starting with `#` says what the file is.
- A line is written for each position as its result is applied (results are applied one position at a time,
  and a twin target or an error can end a batch in the middle), never for a whole batch at once. The file is
  flushed and synced to disk before every save of the record, also the save an error makes.
- **Agreement with the record.** The record's position (`next_index`) is the truth. On resume, a cut-off last
  line and every line with an index at or above `next_index` are dropped (they belong to results the record
  never saved and are done again); the trimmed file replaces the old one in one step. The number of lines left
  must equal the record's count of −1 primes since the file began; if it does not (the file was edited or
  lost), the hunt says so, renames the file to `.primes.bad` and starts a new one.
- The record gains one field, `primes_from`: the position from which the primes file is complete (0 for a new
  tag). A tag begun before this change has no such field: on its next session a file is started, the field is
  set to the current position, and the file's first line says "complete from position N on; C earlier primes
  were counted but not recorded". The same happens after a lost file.
- **Verdict words:** `single` (the +1 side is composite), `twin` (proven, certificate written), `rejected` (both
  sides tested prime but the certificate did not re-check; such a pair is already kept apart in the record).
- **Every line is a prime by GMP arithmetic.** In the checked order that is so today (the LLR test of a
  probable prime runs with GMP). In the plain order with the older chain or the own transform the −1 verdict
  comes from the fast arithmetic alone (an open minor point of the review). There the worker that finds a −1
  prime tests it again with GMP before it reports it (about 0.2% of the tests, so under 1% of the time). If GMP
  says composite, the fast arithmetic gave a wrong "prime": the hunt stops as it does on a spot-check
  disagreement, with its own count in the record. This also closes that point of the review.

## How it is checked

Tests first, each watched to fail:

- the next window: directly above, same length, wraps at the top, stops before overlapping part 1;
- a 300-digit hunt with a small `--k-count` and `--twins` larger than the window holds, with `--next-range`:
  crosses into part 2 and part 3, never tests a K twice, reaches the target, and the totals equal the sums of
  the parts; without the option the same hunt stops as today and its record equals today's in every field but
  the times, the sessions and the new `primes_from`;
- the cut windows: a small K span (k_bits 12) hunted to the end, where the parts' ranges together are exactly
  the odd K of the span, each once;
- stop and resume inside part 2; a missing or unfinished earlier part is refused;
- `--max-tests` across a part boundary stops at exactly that many tests;
- the primes file: every line is a prime by an independent GMP test; lines equal the record's count after a
  normal stop, after a stop mid-batch, after a kill simulated by adding lines beyond the record's position,
  and for a tag begun without the file;
- the pool line: X and Y against values worked out by hand for one case; no line change for family hunts.

Then a pre-registered whole-program test in TESTS.md (T41): a hunt for 3 twins at 300 digits and one at 2,000
digits with windows sized to hold about 1 expected twin, which must cross at least one part boundary and prove
3 twins each, all certificates re-checked, every line of the primes files re-checked with an independent tool.

## What has to change in the code (from a check of the design against `search.rs`, 8 Dec 2026)

A separate reviewer read the design against the code and found these; the design above already has them.

- `hunt` holds one record's state in its locals and closures (the record's path, the save, the error save, the
  counts at the session's start, the session's seconds). It is split into a per-part function, with one clock
  for the session (`--minutes`) and one per part (the part's own total and session seconds).
- The stop tests (twins, test cap, the size of the next batch) and the progress line use totals over the parts.
- `plan` places the window from the seed only; a part needs a plan with a given range, and the check of the
  stored settings on resume compares against that plan.
- The sieve file's name and the shuffle take the part number; part 1 is unchanged.
- The front end lists the records of parts under their hunt (by `first_part`), not as hunts of their own.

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
