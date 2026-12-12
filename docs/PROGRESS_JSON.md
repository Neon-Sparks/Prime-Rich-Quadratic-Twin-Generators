# What a front end reads from `kt`

This page describes the machine-readable output of `kt`. A window front end, or any other program, can use it to run and watch hunts. Every JSON document and every event has `"v": 1`. A later format that changes or removes a field will raise this number. A new field may be added without changing it, so readers should pass over fields they do not know.

## `kt hunt ... --progress json`

When this option is given, standard output carries one JSON object per line for each event of the hunt. The lines for people go to standard error, with the same text as without the option. Without the option the output is the same as before, byte for byte.

Every event has these fields:

| field | meaning |
|---|---|
| `v` | 1 |
| `event` | the name of the event, listed below |
| `tag` | the hunt's tag |
| `time` | the time in UTC, such as `2026-12-11T10:42:00Z` |

### Events, in the order they come

| event | when | fields besides the four above |
|---|---|---|
| `started` | first | `version`, `pid`, `kind`, `results` (folder), `record` (path of `<tag>.json`), `resume` (true when the record exists), `settings` (`mode`, `digits`, `seed`, `k_bits`, `k_count`, `exact_digits` or `k`/`c_lo`/`c_hi`, `depth` as a number or `"auto"`, `threads`, `twins`, `primes`, `finds` as a number, `"none"` or null, `minutes`, `max_tests`, `batch`, `reduce`, `chain`, `spot_check`, `load_trial`, `device`, `card`, `next_window`; for the base family also `n`, `b_lo`, `b_hi`; for the sparse family `m` and `k_lo`/`k_hi` (roof) or `p_lo`/`p_hi` (gm-norm, em-norm); for the spiral family `L`, `b`, `j`, `a_lo`, `a_hi`), `command` (the arguments) |
| `trial` | a load trial on the processor, or a batch trial on the card | `device` (`cpu` or `gpu`), `rows`; for cpu also `chosen`, and `seconds` or `kept` and `tests_per_second`; for gpu also `name`, `card`, `arith`, `batch`, `tests_per_second`, `kept` (true when the tag's stored trial is used) |
| `device` | the device is chosen | `device` (`cpu` or `gpu`), `asked` (`cpu`, `gpu` or `auto`), `name` (the card's name, or null), `card`, `threads`, `why`; from 0.8.0, for the base, sparse and spiral families under `auto`, also `card_tests_per_second` and `cpu_tests_per_second` (null where not measured), `card_rate_source` (`measured`, `estimated from part of a test` or null), `cpu_rate_source` (`measured on the hunt's threads`, `scaled from one thread` or null) and `kept` (true when a resumed tag kept the device of its last session) |
| `resumed` | a record is read again | `next_index`, `tests_first`, `finds`, `window`, `depth`, `survivors`, `expected_tests_per_find` |
| `sieve` | during the sieve, at each stage | `stage` (counted from 1), `from_p`, `bound`, `removed`, `survivors`, `seconds`, `value_factor`, `share_done` (0 to 1 for a fixed depth; null under the automatic rule), `window` |
| `sieve_done` | the sieve is finished (or read back) | `window`, `depth`, `survivors`, `candidates`, `expected_tests_per_find`, `t_test`, `seconds`; from 0.8.0, for the base, sparse and spiral families, `t_test_estimated` (true, and only then present, when `t_test` was estimated from part of a test) |
| `progress` | about every 2 s while testing, and once at the end | `tests_first` (tests of the first member, one per candidate tested; what `--max-tests` counts), `tests_later` (tests of the later members, made only after the first is prime; 0 for single kinds; for twin the +1 tests), `first_primes` (first members found prime: for twin the -1 primes, for the other kinds the probable primes that were not pseudoprimes), `tests_minus`, `tests_plus`, `session_tests`, `rate` (tests per second in this session), `finds`, `target` (null when there is none), `expected_tests_per_find`, `expected_seconds_to_next_find`, `expected_seconds_to_target`, `next_index`, `window`, `window_survivor`, `window_survivors`, `session_seconds`, `total_seconds`, `reduce` and `chain` (from 0.5.0: the arithmetic and the order the tests run with, as the record's `settings.reduce_resolved` and `settings.chain` say them), `checks` (`passed`, `failed` and the separate counts) |
| `proving` | a member of a candidate is being proved | `k`, `m`, `index`, `member`, `member_index`, `members`, `digits` |
| `find` | a find is proved and its certificate written | `kind`, `k`, `m`, `c`, `digits`, `index`, `text`, `members` (each with `label`, `text`, `digits`, `proof`), `certificate` (file name), `certificate_path`, `rechecked`, `seconds`, `finds` |
| `check_failed` | a checked test failed its check and the number was tested again | `what` (`gerbicz`), `count`, `k`, `m`, `index`, `device`, `action`, `failed_total` |
| `checkpoint` | the record is saved | `record`, `next_index` |
| `window` | the hunt moves on to the next window of K | `window`, `range_lo`, `range_hi`, `candidates`, `depth` |
| `warning` | something to report that does not stop the hunt | `code`, `message` |
| `stopping` | a stop was asked for; the hunt finishes its batch | `by`: `control file` or `signal` (Ctrl+C) |
| `stopped` | last, after a normal end | `code`, `reason`, `by` (for `interrupted`), `finds`, `tests_first`, `total_seconds`, `record`, `part_batch`; for the spiral family also `not_proved` |
| `error` | last, when the hunt ends with an error (the exit code is 1) | `code`, `message` |

### Stop codes (`stopped.code`)

| code | meaning |
|---|---|
| `target_reached` | the target of finds was reached |
| `range_used_up` | every candidate of the window was tested |
| `no_next_window` | the window is used up and no next window is taken |
| `test_cap` | `--max-tests` was reached |
| `time_cap` | `--minutes` was reached |
| `interrupted` | stopped by the control file or by Ctrl+C (`by` says which) |

### Error codes (`error.code`, and `kt selftest --json`)

| code | meaning |
|---|---|
| `no_card` | no graphics card was found, or the card number given does not exist |
| `card_check_failed` | the card failed its self-test, its check at the size, or its batch trial |
| `locked` | another run holds the tag's lock |
| `disk_full` | the record, sieve or part file could not be written because the disk is full; the file as it was before the write is kept |
| `settings_differ` | the record of the tag was made with other settings |
| `needs_card` | the hunt's record needs the card (`--device gpu`) |
| `needs_vector_width` | the record needs a vector width this processor does not have |
| `other` | any other error; read `message` |

Warning codes: `stale_lock_taken_over`, `control_not_understood`, `find_not_proven`, and for the spiral family `not_proved` (a probable prime the elliptic-curve proof cannot reach; it is recorded under `rejected` in the record, counted, and is not a find).

## The status file `<results>/<tag>.status.json`

The hunt writes this file when it starts. It writes it again with the first progress, then at most every 2 s, and once more at the end. Each write goes to a temporary file that is then renamed, so a reader never sees a half-written file. Its fields are `v`, `tag`, `pid`, `state` (`running` or `stopped`), `stage` (`starting`, `measuring`, `sieving`, `testing`), `updated`, and `progress` (the last `progress` event's fields). When the hunt has ended it also has `reason`, `code` and `error` (true when an error ended it).

## The control file `<results>/<tag>.control`

Write `stop` into this file to stop a hunt. The hunt reads it about once a second and stops as Ctrl+C does: it finishes the current batch, saves the record and removes the file. Any other word gives one warning, `control_not_understood`. A control file left over from an earlier run is removed when a hunt starts.

## The lock file `<results>/<tag>.lock`

This file holds one JSON object: `program`, `host` (the computer's name), `pid`, `started_utc` and `started_unix`. When a run starts and finds a lock file:

- If the holder is a running process on this computer, the run is refused with the error `locked`, and the message names that process.
- If the holder's process no longer runs, or its process id now belongs to a program started later, the lock is stale. It is taken over with one line of notice and the warning `stale_lock_taken_over`.
- If the lock was made on another computer, the run is refused with `locked`, and the lock file is not touched.
- If the lock file is from an older version and cannot be read, the run is refused as before.

## `kt kinds --json`

The document has `v` and `kinds`: 20 kinds in four families. Each kind gives:

- `name`, `plain_name` and `count` (the number of members);
- `size_word` (single, double, triple or quadruple);
- `members`, each with `label`, `equation` and `proof` (and for the kinds of K·2^m ± 1 `sign` and `shift`);
- `equation`, `description`, `line` (one plain sentence) and `proof` (how a find is proved);
- `find_word` and `find_words`;
- `devices`: `["cpu", "gpu"]` for the kinds the card takes (the kinds of K·2^m ± 1, whose first member it tests; from 0.6.0 gfermat, cyclo-plus and cyclo; from 0.7.0 cyclo-minus as well, and both members of cyclo; from 0.8.0 roof, gm-norm, em-norm and the four spiral kinds, whose tests it makes), else `["cpu"]`;
- `group`, the family: `power2` (the 9 kinds of K·2^m ± 1: twin, proth, riesel, sophie, cunningham2, twin-sophie, chain3, chain3-2, bitwin), `base` (the 4 kinds built on powers of a base b: gfermat, cyclo-plus, cyclo-minus, cyclo) `sparse` (the 3 kinds that are sums of a few powers of 2 or 3: roof, gm-norm, em-norm) or `spiral` (the 4 kinds that are norms of Gaussian or Eisenstein integers near a power: gspiral, gspiral-mirror, gmult, espiral), and `group_name`, the family in plain words;
- `family` (true when family hunts, K = k·c²·4^e, run the kind: twin only), `base` (true for the base family), `sparse` (true for the sparse family), `spiral` (true for the spiral family) and, for the sparse and spiral families, `param` (`k` for roof, `p` for gm-norm and em-norm, `a` for the spiral kinds: the number a candidate is named by); the spiral kinds also give `has_j` (true for gmult, whose multiplier (1 + i)^j takes `--j`);
- `limits`: the processor from 2 digits up with no upper limit, and for the card the digits of the first member from 5,000 up to the largest length the card's table holds, for K of 40 bits. From 0.6.0, for gfermat, cyclo-plus and cyclo, and from 0.7.0 for cyclo-minus, the card's limits are `limits.gpu` = `n_min` (11), `n_max` (23), `b_min` (3), `b_max` (an object from each n, as a string, to the largest b the card takes at that n; `b_min` is 3 and `b_max` 2,147,483,647 for every kind; `gfermat` takes even b only, so 4 to 2,147,483,646) and `applies_to` (`the first member`; from 0.7.0 the card also tests the −1 member of cyclo, up to the same `b_max`; for the −1 number, in cyclo and in cyclo-minus, b = 3 is never taken, b = 4 not from n = 19 and b = 5 not at n = 23, whatever `b_min` says); a few small b inside these are not taken at some n and go to the processor. From 0.8.0, for the sparse and spiral kinds, `limits.gpu` = `digits_min` (20), `digits_max` and `bits_max` (the largest number the card's general engine takes) and `applies_to` (`every test`).

## `kt devices --json`

The document gives:

- `v`;
- `cards`, each with `index`, `name`, `vendor`, `memory_bytes` and `memory_mb`;
- `note`, which explains why there is no card when none is found;
- `processor`, with `threads`, `vector` and `vfft_lanes`.

## `kt selftest --device gpu --json`

The lines go to standard error as they come. Standard output ends with one document that gives:

- `v`, `device`, `card`, `passed`, `seconds` and `lines`;
- `error`, with `code` and `message`, or null when the test passed.

The exit code is 1 when the self-test fails.

## `kt estimate --kind K --digits N [--json]`

The size is given as for `kt hunt record`: by `--digits`, or for the base family with `--n` and `--b-lo`/`--b-hi`, for roof with `--m` and `--k-lo`/`--k-hi`, for gm-norm and em-norm with `--p-lo`/`--p-hi`, and for the spiral family with `--l`, `--b` and `--a-lo`/`--a-hi` (and `--j` for gmult). This command writes no file. It works out the expected tests per find, `tests_per_find`, at the depth given with `--depth`. Without `--depth` it uses the depth that the automatic rule of a hunt is predicted to reach, from two small sieve samples and the test time.

It then needs a rate, in tests per second. The rate is given with `--rate`, or measured by a short trial on the processor or the card unless `--no-trial` is given. With a rate, `seconds_per_find = tests_per_find / rate`, and the chance of at least one find in a time t is

    P = 1 - exp(-t * rate / tests_per_find)

For at least n finds (`--finds n`) it is 1 − Σ_{i<n} e^{−L} L^i / i!, with L = t · rate / tests_per_find.

The fields are:

- `kind`, `digits`, `m`, `candidates`; for the base family also `n`, `b_lo`, `b_hi` and `constant`; for the sparse family `range_lo`, `range_hi` and `param` (with `m` the level of roof, null for gm-norm and em-norm);
- `device`, `device_name`, `why`, `threads`;
- `rate`, `rate_source` (`given` or `measured`; for the base, sparse and spiral families also `estimated from part of a test`: on the card where a whole test does not fit in its trial, on the processor from 0.8.0 where one test takes over 2 seconds), `t_test`;
- from 0.8.0, for the base and sparse families with `--device auto` (and no `--rate` or `--no-trial`): `device_choice`, the choice a hunt would make, in the form of the record's `device_choice` (below); the estimate is then made on the device chosen;
- `depth`, `depth_source` (`given` or `predicted` for K·2^m ± 1; for the base and sparse families from 0.8.0 `given`, `cost rule`, or with no rate `fixed rule of 0.7.0 (no rate: ...)`), `survivors_expected`; for the base and sparse families also `depth_rule` (the cost rule's text as a hunt's record would have it, with V and what set the share; null unless the rule ran);
- `tests_per_find`, `seconds_per_find`;
- `chance`: one object (`hours`, `finds`, `probability`) when `--hours` is given, or a list of three for 1 day, 1 week and 30 days;
- `formula`, `note`.

The time taken to start, to measure and to sieve is not included.

The spiral family is **not estimated**: no heuristic for how often these numbers are prime has been checked against a direct count. Its document gives `v`, `kind`, `estimated` (false), `digits`, `L`, `b`, `j` (gmult only, else null), `range_lo`, `range_hi`, `param` (`a`), `candidates`, `device` (`cpu`, or `gpu` with `--device gpu`, or with `--device auto` where the card is chosen), `threads` (the processor threads the choice was made for: `--threads`, else all), `device_name`, `card_rate` and `card_rate_source` (the card's trial, null unless the card was measured and taken), `device_choice` (with `--device auto` and a trial: the choice a hunt would make, as in the record; else null), `window` (the hunt's first line: the range it would search), `reason` and `proof_cost` (what a proof costs, in words). It has no `rate`, `tests_per_find` or `chance`.

## `kt hunts [--results DIR] [--json]`

This command lists every hunt record in the folder, the one with the newest activity first. Each hunt gives:

- `tag`, `kind`, `mode`, `digits` (the size asked for with `--digits`; for a hunt over a range given on the command line it is the digits of the range's first candidate, or 0, not the size of the numbers searched);
- `size`, the size in words: `300 digits` for the kinds of K·2^m ± 1, and for the other families the range of the hunt's windows so far and the digits they span, such as `p in [5, 40), 3 to 19 digits` or `n = 3, b in [2, 100), 3 to 16 digits` (new in 0.5.0);
- `range`: for the base, sparse and spiral families `param` (`b`, `k`, `p` or `a`), `lo` and `hi` (the range [lo, hi) of the windows so far), else null; `digits_range`: the fewest and the most digits of the numbers in that range (for the kinds of K·2^m ± 1 the record's `pair_digits`) (both new in 0.5.0);
- `tests` (tests of the first member at the last checkpoint), `tests_later` (tests of the later members), `finds`, `target`, `not_proved` (the spiral family's probable primes the proof could not reach; 0 for the other kinds);
- `record_status`, `seconds`, `device`, `sessions`;
- `last_activity` (UTC) and `last_activity_unix`;
- `record`, `status` (the contents of the status file, or null), `stale_lock`;
- `state`, and with it `reason`, `pid`, `host`, `started`, or `tests_live` and `finds_live` for a running hunt.

The value of `state` is one of these:

| state | meaning |
|---|---|
| `running` | its lock is held by a running process on this computer |
| `locked_elsewhere` | the lock was made by kt on another computer |
| `locked` | there is a lock file whose holder cannot be read |
| `ended_unexpectedly` | no process holds it, but the record says it was running (a crash or a power cut); `stale_lock` is true when the lock file is still there |
| `finished` | the target was reached |
| `range_used_up` | the range of candidates (K, b, k or p) was used up |
| `stopped` | it was stopped; `reason` gives the reason |
| `error` | an error ended it; `reason` gives the error |

## A hook for tests

When the environment variable `KT_TEST_DISK_FULL` is set to a file name, such as `d.json`, `d.sieve` or a certificate's `d_<K>_<m>.cert`, every write of a file with that name fails as a full disk would. A temporary `.tmp` name counts as the same file. This hook lets the tests provoke the `disk_full` error. It has no other use. When a certificate cannot be written, the record saved with the error counts the find's position as untested in every counter, so a resume tests it and counts it once.

## Names kept from the first record format

The hunt record (`<results>/<tag>.json`, format `kt-hunt-1` for twins and `kt-hunt-2` for the other kinds) was first made for twins, and three of its field names are kept for every kind so that older records still read: `twins` is the list of finds of the hunt's kind, `pair_digits` the digits of its first and last member, and `expected_tests_per_twin` the expected tests of the first member per find. `twins_target` is the target of finds and `minus_primes` the -1 primes of a twin hunt. The events and the `kt hunts` and `kt estimate` output use the general names (`finds`, `target`, `expected_tests_per_find`).

For the kinds of a base b the path of the tests is chosen again at the start of every run, so a resumed tag may use another: from 0.5.0 `settings.reduce` holds the `--reduce` of the last run (`auto`, `vfft` or `generic`), `settings.reduce_resolved` what it ran (`vfft`, the program's own checked test, `generic`, GMP, or from 0.6.0 `card`, the graphics card's checked test with `--device gpu`) and `settings.chain` its order (`checked`, each test under the Gerbicz check, or `gmp`); `sessions[].simd` says it for each run (`vfft avx512`, `card` on the graphics card, or empty for GMP), and `sessions[].device` names the card (else `cpu`). On a card, `settings.reduce_resolved` says `card` once the card has made a test in that run, and `vfft` (the processor's path, which takes the b the card hands over) while it has made none; each session of a card run also has `card_tests` (the Fermat tests the card made and decided, its check passed: in 0.6.0 the first member's only, from 0.7.0 every member's) and `card_to_processor` (those it handed to the processor: a flagged digit or a failed check, tested again with GMP, a b outside the card's bound or, from 0.7.0, a card error on a test of the −1 number). Other sessions do not have these two fields. These three fields are not compared when a tag is resumed. Records written before 0.5.0 say `generic`, `generic` and `gmp` there whatever ran; they still resume, and the first run of 0.5.0 writes what it uses. The human stop line says `range used up` where the record's `status`, the session's `stop` and the `stopped` event's `reason` say `survivors exhausted` (its `code` is `range_used_up`).

From 0.8.0 the sparse kinds (`roof`, `gm-norm`, `em-norm`) and the spiral kinds (`gspiral`, `gspiral-mirror`, `gmult`, `espiral`) can run on the card with `--device gpu`. Each session of such a run has `simd` `card`, `device` the card's name, `card_tests` and `card_to_processor`; the record's `device` names the card the hunt was made on and is kept when the hunt is resumed on the processor (a hunt made on the processor has none). For the sparse kinds `card_tests` counts the powers the card made and decided (an `em-norm` number may need one per base it tries) and `card_to_processor` those it handed to the processor (refused, flagged, a failed check, or a batch the card failed); a composite that the choice of the base already decides needs no power and is in neither count, so their sum can be below the tests. For the spiral kinds both count probable-prime tests, one per number. Each number is counted when it is applied, so a number left by a stop is counted once, by the session that tests it. The record's `gerbicz_checks` counts one check per power on the card (one per segment on the processor), and `gerbicz_failures`, `fft_fallbacks` and `max_fft_error` hold the card's failed checks, flagged digits and largest error; these, the times and the session fields above are what may differ from a hunt of the same range on the processor. A batch the card fails gives a `warning` event with `code` `card_error` and the error's text; the third in a session gives one more, `code` `card_off`, and the rest of that session runs on the processor. Failed checks of the card stop the hunt (three numbers in a row or ten in a session) with an error, as for the kinds of K·2^m ± 1 and, from 0.8.0, the kinds of a base b. `kt estimate --device gpu` gives the card's rate with `rate_source` (`card_rate_source` for the spiral kinds) `measured` when its short trial made whole tests, or `estimated from part of a test` when a whole test did not fit; the window keeps only measured rates, and the hunt's `trial` event carries the same `rate_source`.

From 0.8.0 `--depth auto` of the kinds of a base b, the sparse kinds and the spiral kinds sieves in stages, as for K·2^m ± 1: a new record's `sieve_stages` holds one entry per stage (2^16, then doubling), each with `value_factor` (the share of survivors the hunt expects to test) and `survivors` (the bits of the sieve left after the stage; the first entry covers the two calls to 2^15 and 2^16), and `depth_rule` begins `cost rule of the base, sparse and spiral families` and ends with this run's value of a test (`V`) and what set the share. One optional field is new, `sieve_value`: the test time in thread-seconds the cost rule weighed a removal at (on a card its seconds per test times the threads; for `cyclo` with the later member's test added), set by `--depth auto` in all four families and left out otherwise, so older records read as before; a record begun under the fixed rule keeps its `depth_rule` (`fixed rule of the ... family`), its one stage and its depth when it is resumed, and its later windows are sieved to that depth. The `sieve` event comes once per stage. In hunts of K·2^m ± 1 on the card the depth rule now weighs a test at the card's seconds per test times the threads (it was the card's seconds per test alone), so such hunts begun from 0.8.0 sieve deeper; the record's `t_test` is still the card's seconds per test, and `sieve_value` gives the weighted time.

From 0.8.0 `--device auto` chooses between the card and the processor for the kinds of a base b, the sparse kinds and the spiral kinds (see the user guide). One optional object is new, `device_choice`, in each session run under `--device auto` and in the record of a tag such a session made: `asked` (`auto`), `device` (`gpu` or `cpu`), `name` (the card's name where it was taken), `card_tests_per_second` (the card's trial), `cpu_tests_per_second` (the processor's tests per second with the hunt's threads, the figure compared with the card's), `card_rate_source` (`measured` or `estimated from part of a test`), `cpu_rate_source` (`measured on the hunt's threads`: one whole test run on each of the hunt's threads at once, the tests over the time to the last finish; or `scaled from one thread`: the threads over the time of one test on one thread, used where a whole test takes over 5% of the hunt's predicted time; each with `, estimated from part of a test` added where one test takes over 2 seconds on one thread, so that parts of tests were timed in place of whole ones, or the run gives no rate, the reason then in `why`, and for a hunt too small to try the card, which measures nothing more), `kept` (true when a resumed tag kept the device of its last session instead of measuring again) and `why`. Each rate is left out where it was not measured. Sessions run with `--device cpu` or `gpu`, records made with them and records made before 0.8.0 have no such field and read as before; a resumed tag keeps the record's `device_choice` (that of the session that made it) and its new session has its own. The field is not compared when a tag is resumed, and it may differ from a hunt of the same range on another device.

From 0.8.0 the record of a hunt of the base, sparse and spiral families has one more optional field, `t_test_estimated`: true when `t_test` was estimated from part of a test, because one whole test on one thread would take longer than 2 seconds; `t_test_samples` is then empty. It is left out when false, and older records read as false.

## `kt prove --kind NAME --k K --m M` (or `--b B --n N`, `--p P`, or `--a A --b B --l L [--j J]`)

This command proves or disproves every member of the kind for one candidate, a line per member: K and m for the kinds of K·2^m ± 1, b and n for the base family, k and m for roof, p for gm-norm and em-norm, a, b and L (and j for gmult) for the spiral family. With every member prime it writes the certificate (`kt-cert-1` for kind twin, `kt-cert-2` for the other kinds of K·2^m ± 1, `kt-base-cert-1` for the base family, `kt-sparse-cert-1` for the sparse family, `kt-cm-cert-1` for the spiral family) to `--cert FILE` or to `certs/prove_<kind>_<K>_<m>.cert` (`_<b>_<n>`, `_<k>_<m>`, `_<p>`, `_<a>_<b>_<L>`) in the results folder, reads it back and re-checks it. For every kind the last line begins `verdict: `: for a find it names the certificate and its format and says it was written and re-checked; otherwise it begins `verdict: not a `, or for the spiral family it is `verdict: a probable prime, not proved by this method (no certificate)` when the number passed the probable-prime test on a line the proof cannot reach. Before it, the base, sparse and spiral families print `prime proven: …` (or `twin proven: …`) and `certificate: …` for a find, `not a prime: …` (`not a twin: …`) for a composite, and the spiral family `not proved: …` for a probable prime it cannot prove. From 0.5.0 a missing option, or one the kind does not take, is refused when the command line is read, with one message that names the options the kind takes, and numbers outside the kind's rules (such as an odd b for gfermat, or K not below 2^m) with one message that names the rule. A spiral number not proved also gets a line `other kinds: …` before the verdict: `kind gfermat proves it: kt prove --kind gfermat --b B --n N` (or `cyclo-plus`) when the number is of that kind's form, else `no kind in this program proves it`. **Exit codes** (from 0.5.0, the same for every family): 0 a proven prime (every member; the certificate written and re-checked); 1 not a prime (`verdict: not a …`); 3 a probable prime not proved by this method (spiral family, `verdict: a probable prime, not proved …`); 2 a mistake on the command line, numbers outside the kind's rules, or any other error (no verdict line; the message on standard error begins `kt: error:` or, for options, is clap's). Before 0.5.0 it exited with 0 for every verdict and with 1 on an error.

## Files the window adds (`kt gui`)

A hunt started from the window is the command `kt hunt ... --progress json` run as a process of its own. Its events go to `<results>/<tag>.events.jsonl`, one JSON object per line, and its lines for people to `<results>/<tag>.gui.log`. Both files are appended to when the hunt is continued, so each session starts with its own `started` event. `kt hunts` passes over both files. The window keeps four files of its own in its settings folder (`%APPDATA%\kt` on Windows; elsewhere `$XDG_CONFIG_HOME/kt`, else `~/.config/kt`; or the folder in `KT_GUI_DIR`): `gui.json`, the port and token of the running window; `rates.json`, the speeds it has measured on this computer and those its hunts have taught it (each with `device`, `sign`, `digits`, `rate` in tests per second and `date`; `sign` is `-1` or `+1` for the kinds of K·2^m ± 1, as in 0.3.0, and the first member's label for the other families, such as `b^(2^n)+1`, so kinds whose first number has the same form share a rate; a hunt sized by a range leaves none); `settings.json`, its settings (`results`, `device`, `threads`, `theme`, `idle_minutes`, `low_priority`; written at the first save, so its absence means a first run); and `checks.json`, the results of "Check again" by find (`<tag>/<certificate>`: `date`, `kt`, `separate`, the last `null` when the separate checker could not run).

A hunt started from the window at low priority is the same command started with the priority class "below normal" on Windows, or with a nice value of 10 elsewhere; the command itself has no option for it.

## `kt recheck FILE [--json]`

This command checks a certificate again with plain GMP: every member's proof is run again from the certificate's numbers (formats `kt-cert-1`, `kt-cert-2`, `kt-base-cert-1`, `kt-sparse-cert-1` and `kt-cm-cert-1`). It prints `OK <file> (...)` or `FAIL <file>: <reason>` and exits with 1 when the check fails. With `--json` it prints one document: `v`, `ok`, `file`, `seconds`, and with `ok` true `format`, `kind` and `digits`, else `reason`. It writes no file.
