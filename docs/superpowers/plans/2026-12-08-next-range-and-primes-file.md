# Next K range, primes file and pool line: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.
> Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `kt hunt` says how many twins its pool is expected to hold, keeps the primes it proves in a file, and
with `--next-range` goes on in the next window of K when its window is used up.

**Architecture:** all in `generator/kt-core/src/search.rs` plus one option in `generator/kt-cli/src/main.rs`.
`hunt` becomes a loop over parts; one part is today's hunt body working on one record. Part 1 is byte-compatible
with today's records and order. New code is small pure functions (window rule, pool figures, primes file) that
are tested alone, then wired in.

**Tech stack:** Rust (rug, rayon, serde_json), the existing test module of `search.rs` (300-digit hunts).

**Spec:** `docs/superpowers/specs/2026-12-08-next-range-and-primes-file-design.md`

## Global constraints

- Written and run only when no timed run is using the PC (compiling spoils a timing).
- A hunt without `--next-range` behaves as today; its record equals today's in every field but times, sessions
  and the new `primes_from`. Existing records load unchanged (every new field `#[serde(default)]`, optional
  ones skipped when absent).
- Part 1 keeps `permute(order, seed)` and the sieve file name `sieve/<tag>.sieve` exactly.
- No K tested twice in a hunt; no K of the span skipped without the record saying so.
- The primes file never disagrees with the record after a stop, a kill or a resume: `next_index` decides.
- Every line of the primes file is a prime by GMP arithmetic.
- Build PATH and test commands as in LOG.md; `cargo test -p kt-core` and `-p kt-cli`, `cargo clippy` clean, and
  the `vsq`, `vfft`, `checked` tests again with `KT_SIMD=avx2`.
- No personal details or local paths in any file.

## Review focus

1. A kill between a line written to the primes file and the record's save: the resume must drop the line and
   test that position again (test in Task 2).
2. A hunt whose twin target is reached on the last survivor of a part: that part is finished; a later session
   with a higher target starts the next part, not an error (test in Task 4).
3. `--max-tests` reached exactly at a part boundary, and one test into the next part (test in Task 4).
4. A window cut short at the top of the K span, and the last window cut short before part 1 (test in Task 3).
5. A record named `<tag>.p2.json` that belongs to another hunt: refused by name, not overwritten (Task 4).

---

### Task 1: the pool figures and the pool line

**Files:** modify `generator/kt-core/src/search.rs` (new functions near `expected_tests_per_twin`; two `say`
calls in `hunt`: after the "depth … survivors" line of a new tag and after the "resuming at position" line).

**Interfaces — produces:**
- `pub fn pool_twins_left(survivors: u64, next_index: u64, tests_per_twin: f64) -> f64` =
  `(survivors − next_index) / tests_per_twin`.
- `pub fn chance_fewer(mean: f64, need: u64) -> f64` = P(Poisson(mean) < need) = Σ_{j<need} e^−mean mean^j / j!;
  `need == 0` gives 0.
- `fn pool_line(tag: &str, rec: &HuntRecord, twins: Option<u64>, next_range: bool) -> String`.

- [ ] Test `pool_figures`: `pool_twins_left(1_085_000, 0, 217_000.0) == 5.0`; `chance_fewer(5.0, 3)` within
  1e-12 of `e^−5·(1 + 5 + 12.5)` = 0.124652…; `chance_fewer(1.0, 1)` within 1e-12 of `e^−1`;
  `chance_fewer(5.0, 0) == 0.0`; after 2 twins found with target 3 the line uses need 1.
- [ ] Run it, watch it fail (functions missing).
- [ ] Implement the three functions; the line reads "[tag] this K range is expected to hold about X more twins
  (count model of T13/T18); the chance that it holds fewer than the N still wanted is about Y%"; with
  `next_range` the second half is "when it is used up the hunt goes on in the next range"; without a twin
  target only the first half; family hunts: no line.
- [ ] Test `pool_line_wording` on a hand-made record for the three cases; run, pass.
- [ ] Commit.

### Task 2: the primes file

**Files:** modify `search.rs`: `HuntRecord` (field `primes_from: Option<u64>`, `#[serde(default,
skip_serializing_if = "Option::is_none")]`), new `struct PrimesFile`, `after_minus` (GMP confirmation), the
apply loop of `hunt`, `save` and `fail`.

**Interfaces — produces:**
- `struct PrimesFile { path: PathBuf, file: std::fs::File, lines: u64 }`
- `fn PrimesFile::open(path: &Path, rec: &mut HuntRecord, say: &dyn Fn(&str)) -> Result<PrimesFile>`: new tag
  (no `primes_from`, `next_index == 0`): create with the header line, set `primes_from = Some(0)`. Old tag
  without the field or file missing: create, header "complete from position N on; C earlier primes were
  counted but not recorded", `primes_from = Some(next_index)`. Existing: read, drop a last line without `\n`
  and every line with index ≥ `rec.next_index`, rewrite with `write_atomic` if anything was dropped; the lines
  left must number `rec.minus_primes − (primes counted before primes_from)`; the record gains nothing to store
  that, so store it: `primes_before: u64` (`#[serde(default)]`) = `minus_primes` at the time the file began. On
  a mismatch: say so, rename to `<name>.bad`, start a new file as for an old tag.
- `fn PrimesFile::add(&mut self, k: &Integer, m: u32, index: u64, verdict: &str) -> Result<()>` (one line
  `K m index verdict\n`), `fn PrimesFile::sync(&mut self) -> Result<()>` (flush + `sync_data`).
- Verdict words: `single`, `twin`, `rejected`.
- `Outcome` gains nothing; the plain order's confirmation happens in `after_minus`: when `out.minus` came from
  Fft or Vfft (not from Special/Generic and not the checked order), run `llr` with `Reduce::Special` on the
  form; if it says composite return `Err("minus-prime check disagreement at K=… m=… (position …): prime with
  <method>, composite with special; hunt stopped")`. `HuntRecord` gains `minus_prime_checks: u64` and the
  error path counts `minus_prime_disagreements: u64` (both `#[serde(default)]`), set in the apply loop from a
  new `Outcome.minus_confirmed: bool`.

- [ ] Test `primes_file_lists_every_minus_prime`: a 300-digit hunt to 2 twins (as `tiny_hunt_finds_twin`); the
  file has `minus_primes` lines after the header, each `K m index verdict` with index strictly increasing,
  each K·2^m − 1 prime by `llr(.., Reduce::Generic)`, verdict `twin` exactly for the record's twins.
- [ ] Run, watch it fail (no file).
- [ ] Implement `PrimesFile`, the write at the apply loop (after `rec.next_index = …`, before the twin-target
  `break`), `sync()` at the top of `save` and before the record write in `fail`.
- [ ] Run, pass.
- [ ] Test `primes_file_survives_a_kill`: run a hunt with `Fault::Stop`, then append two lines with index ≥
  `next_index` and one cut-off line to the file by hand; resume to the end; the file equals the file of an
  uninterrupted hunt of the same settings (line for line). Watch it fail first by leaving the trim out.
- [ ] Test `primes_file_for_an_old_tag`: write a record without `primes_from` (strip the field from a stopped
  hunt's JSON), delete the file, resume: header says from which position, lines number the primes found
  since, `primes_before` equals the earlier count.
- [ ] Test `primes_file_mismatch_is_set_aside`: delete one line by hand, resume: `.bad` file exists, new file
  starts at the current position.
- [ ] Test `plain_order_confirms_minus_primes`: a 300-digit hunt with `--reduce fft --chain plain`:
  `minus_prime_checks == minus_primes`, `minus_prime_disagreements == 0`; with a test-only fault that flips
  the fast verdict of one position (`Fault::FalsePrime`, new) the hunt stops with the message above, the
  position is not counted, and a resume without the fault tests it again.
- [ ] Family hunt (`family_hunt_table_k` extended): the file exists and its lines are primes.
- [ ] Whole suite, clippy, commit.

### Task 3: windows of a hunt's parts

**Files:** modify `search.rs`: `Target` gains nothing; new function and a `Plan` constructor.

**Interfaces — produces:**
- `pub fn part_window(span_lo: u64, span_hi: u64, first_lo: u64, n: u64, part: u32) -> Option<(u64, u64)>`:
  K windows `[lo, hi)` over odd K in `[span_lo, span_hi)` (`span_lo = 2^(kb−1)`, `span_hi = 2^kb`), part 1 =
  `[first_lo, first_lo + 2n)`; part P+1 starts where part P ends; a window is cut at `span_hi`; after the cut
  one the next starts at `span_lo`; windows below `first_lo` are cut at `first_lo`; `None` once the span is
  covered. (Part 1 itself never crosses `span_hi`: `plan` places it with `offset ≤ total − n`.)
- `pub fn plan_part(t: &Target, part: u32) -> Result<Option<Plan>>`: `plan(t)` for part 1; for later parts the
  same plan with `lo`, `hi`, `candidates` from `part_window` and `pair_digits`, `ln_n`, `n_min_minus_1`
  recomputed (the tail of `plan` moved into a helper `finish_plan(p) -> Result<Plan>`). Family mode: `Ok(None)`
  for part > 1.

- [ ] Test `part_windows_cover_the_span_once`: kb = 12 (span 2048..4096, 512 odd K), n = 100, `first_lo` =
  2048 + 2·37: collect parts until `None`; the odd K of all windows are exactly the 512 odd K, each once; part
  1 is `[2122, 2322)`; exactly two windows are shorter than n; no window crosses 4096.
- [ ] Same with `first_lo = span_lo` (no window below part 1) and with `n = 512` (one part only).
- [ ] Run, watch fail; implement; pass.
- [ ] Test `plan_part_keeps_m_and_digits`: with `exact: true` at 300 digits and kb 40, parts 1, 2 and the part
  after the wrap have the same m and `pair_digits == (300, 300)`.
- [ ] Commit.

### Task 4: the chain of parts in `hunt`

**Files:** modify `search.rs`: `HuntConfig` (`pub next_range: bool`, default false), `HuntRecord` (`part:
Option<u32>`, `first_part: Option<String>`, `timing_from_part: Option<u32>`; all default, skipped when absent),
`hunt` split, `progress_line`, `permute` call.

**Interfaces:**
- `fn part_paths(results: &Path, tag: &str, part: u32) -> (PathBuf /*json*/, String /*sieve file*/, PathBuf
  /*primes*/)`: part 1 `<tag>.json`, `sieve/<tag>.sieve`, `<tag>.primes.txt`; part P `<tag>.p<P>.json`,
  `sieve/<tag>.p<P>.sieve`, `<tag>.p<P>.primes.txt`.
- `struct Totals { twins: u64, tests_minus: u64, tests_plus: u64, minus_primes: u64 }` = sums over the
  finished earlier parts; the stop tests use `totals + rec`.
- `fn hunt_part(cfg, stop, part: u32, plan: &Plan, before: &Totals, session: &Instant, first: Option<&HuntRecord>)
  -> Result<(HuntRecord, &'static str)>`: today's body from "read or make the record" to the final save, with:
  `twins_done` = `before.twins + rec.twins.len() ≥ target`; test cap on `before.tests_minus + rec.tests_minus`;
  `end` limited by the same; `max_seconds` on `session`; per-part clock for `total_seconds` and the session
  entry; a new part ≥ 2 takes `t_test`, `t_test_samples` from `first`, sieves with
  `DepthRule::Fixed(first.depth)` when the rule is auto (record keeps `settings.depth = "auto"`,
  `depth_rule` text "as part 1: …", `timing_from_part = Some(1)`), no `measure_test`; order =
  `permute(order, seed)` for part 1, `permute(order, seed ^ SEED_PART.wrapping_mul(part as u64))` for later
  parts (`SEED_PART`: a new odd 64-bit constant).
- `pub fn hunt(cfg, stop) -> Result<HuntRecord>` (signature unchanged; returns the last part's record): takes
  the lock once; finds the parts on disk (part 1, then `.p2`, … while the file exists); each existing part but
  the last must be finished (`next_index == survivors`), else `Err("part P of tag … is not finished; …")`; a
  part file whose `first_part` is not this tag: `Err` naming the file; runs `hunt_part` on the last part; while
  its reason is "survivors exhausted" (or the part is finished and no stop condition holds) and
  `cfg.next_range` and `plan_part(next)` is `Some`: say the "K range used up … going on with part P" line and
  run the next part. No next window: reason "all odd K used".
- `progress_line(rec, before: &Totals, part, session_tests, secs)`: totals, and " part P" after the tag when
  P > 1.

- [ ] Test `next_range_crosses_parts`: 300 digits, `k_count` small enough that one window holds about one
  expected twin (work the number out from `default_range_len`/`expected_tests_per_twin` in the test), `twins`
  = 4, `next_range` = true: the hunt ends "twins target reached" in part ≥ 2; every part but the last has
  `next_index == survivors`; the K ranges of the parts are adjacent and disjoint; the K of all tested
  positions are distinct; twins over all parts = 4; each part's record parses and has its `part`.
- [ ] Run, watch it fail (`next_range` missing). Then the refactor: first move the body into `hunt_part` with
  no behaviour change and run the whole existing suite (all pass), then add the chain.
- [ ] Test `without_next_range_nothing_changes`: the same hunt without the option stops "survivors exhausted",
  no `.p2` file; its record equals the record of the code before this task in every field but times, sessions
  and `primes_from` (compare with a JSON written by the old code path: keep one from `git stash` of a run made
  before the change in `generator/kt-core/tests/data/`, or compare the listed fields against the values the
  old test `resume_tests_each_survivor_once` asserts).
- [ ] Test `resume_inside_part_two`: stop in part 2 (`Fault::Stop` index counted over the hunt), resume
  without `next_range`: goes on in part 2 and stops at its end; resume with it: goes to part 3.
- [ ] Test `target_reached_on_last_survivor` (review focus 2) with a hand-picked `twins` and `max_tests`.
- [ ] Test `max_tests_counts_over_parts` (review focus 3): cap = tests of part 1 exactly, then + 1.
- [ ] Test `foreign_part_file_is_refused` (review focus 5).
- [ ] Test `unfinished_earlier_part_is_refused`: truncate part 1's `next_index` by hand.
- [ ] Whole suite on 8 and 4 lanes, clippy, commit.

### Task 5: the option on the command line, and the words

**Files:** `generator/kt-cli/src/main.rs` (`HuntOpts`: `#[arg(long)] next_range: bool`, passed into
`HuntConfig`; refused with a clear message for `hunt family`), `README.md` (the hunt section: the pool line,
`--next-range`, the primes file), `LOG.md`, `research/stage2_novel_ideas.md` (B3, E4: built).

- [ ] Test in `main.rs` tests: `--next-range` parses for `hunt record`, default false; `hunt family
  --next-range` is an error that names the reason.
- [ ] Run fail, implement, pass; build release; `kt hunt record --digits 300 --k-count … --twins 4
  --next-range --tag demo` by hand in a scratch results folder and read the output lines.
- [ ] Commit.

### Task 6: the whole-program test (T41)

- [ ] Pre-register T41 in `TESTS.md` before the run: 3 twins at 300 digits and 3 at 2,000 digits with
  `--k-count` sized for about 1 expected twin per window and `--next-range`; predictions: parts used (Poisson
  with mean 1 per window: 3 twins need about 3 windows, 90% between 2 and 6), tests per twin as the model's;
  pass mark: 3 proven twins each, all certificates re-check, every line of every primes file is a prime by
  `gmpy2.is_prime` on K·2^m − 1 and the `twin` lines are the records' twins, the lines number the records'
  `minus_primes`, no K appears in two parts.
- [ ] A small script `software/t41_check.py` for that check; run; write the result block; commit and push.
