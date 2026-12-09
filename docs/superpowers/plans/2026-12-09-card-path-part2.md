# The card path in `kt`, part 2 (the hunt on the card) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `kt hunt record ... --device gpu` runs a record hunt whose checked Fermat tests are done on the graphics card, never leaving the card idle, with the same record as the same hunt on the processor; a hunt stopped on one device resumes on the other.

**Architecture:** Part 1 gave `FermatDevice` (one blocking call per batch) and `CardDevice`. Part 2 adds a staged form of the same test (prepare on the processor, run on the card, judge on the processor) so that three batches overlap in time, a short batch trial on the card whose rate also feeds the sieve's depth rule, the record's new fields, and the `--device` option. `kt-core` still knows nothing of OpenCL: the card comes in through traits, built by `kt-cli`.

**Tech Stack:** as part 1.

**Spec:** `docs/superpowers/specs/2026-12-08-card-path-design.md`, sections "The hunt with a card" and "How the user chooses", build step 4, checks 5 and 6. Part 1: `docs/superpowers/plans/2026-12-09-card-path-part1.md`.

## Global Constraints

- Everything in part 1's Global Constraints still holds (two primes with T51's joins, K below 2^47, every "prime" from GMP, builds and passes without OpenCL, TDD, no private details in files, nothing runs during a timed measurement).
- The record of a hunt does not depend on the device, the batch or the threads: results are applied in test order, and a batch that was prepared or run ahead but is not needed (the hunt stopped, the target was reached) leaves no trace in the record.
- `--device` defaults to `cpu` in this part. `auto` exists and takes the card only when one is found, passes its self-test and is faster in its trial than the processor in its load trial; it does not become the default here.
- The device is not a setting a resume must match. `Settings` (and with it `reduce_resolved` and `chain`) is unchanged, so every record written by a card hunt in this part resumes on the processor.
- A hunt on the card needs the checked order and record mode. Family mode, the plain order, and a size outside the card's table are refused for `--device gpu` with a plain message, and fall back to the processor for `--device auto`.
- The card's failures are counted across the hunt: three failed checks in a row, or ten in a hunt, stop the hunt with an error that says the card is not reliable. The record keeps what was tested before.
- Sizes above the card's table (about 103,500 digits), the save in the middle of a batch and lengths of 3·2^k are part 3.

## Review Focus

1. **Stop while batches are in flight.** Ctrl-C, `--max-seconds` or the twin target arrives while one batch is on the card and the next is prepared: the hunt ends at a batch boundary, counts only applied batches, and a resume gives the same record as an uninterrupted hunt (Task 2).
2. **The card fails in the middle of a hunt** (error from the device): the hunt stops with the error in the session, the record holds everything applied so far, and a resume on the processor completes it (Tasks 2 and 5).
3. **Fewer candidates left than one card batch**, and a hunt with exactly zero candidates left: the last short batch is tested; nothing hangs waiting for a batch that never comes (Task 2).
4. **A record written before these fields existed** is read without error and resumes (Task 3).
5. **`--device gpu` on a PC without a card**, and `--device auto` there: the first fails before the sieve with a plain message; the second hunts on the processor and says so (Task 4).

---

## File Structure

- `generator/kt-core/src/device.rs`: `StagedDevice`, `DeviceReport`, the failure rule.
- `generator/kt-core/src/search.rs`: the staged test loop, the record's fields, the device's rate in the depth rule.
- `generator/kt-gpu/src/batch.rs`: `CardDevice` split into its three stages.
- `generator/kt-gpu/src/trial.rs` (new): the batch trial.
- `generator/kt-cli/src/main.rs`: `--device`.
- `generator/kt-gpu/tests/hunts.rs` (new), `generator/kt-cli/tests/gpu_commands.rs`.

---

### Task 1: The staged test in `kt-core` and in `CardDevice`

**Interfaces:**
- Produces in `device.rs`:
  ```rust
  /// The same checked test as `FermatDevice::fermat`, in three stages that may overlap between batches.
  pub trait StagedDevice: FermatDevice {
      /// Processor work before the device: start values. May run while another batch is on the device.
      fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>>;
      /// The device's own work for one prepared batch. One at a time.
      fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>>;
      /// Processor work after the device: checks, verdicts, retests. May run while the next batch is on the device.
      fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>>;
      /// The batch the device wants for this form (the hunt's batch on this device).
      fn batch(&self, form: &Form) -> usize;
  }
  pub trait FermatDevice { /* as part 1, plus: */ fn staged(&self) -> Option<&dyn StagedDevice> { None } }
  ```
- `CardDevice` implements it; `fermat` becomes `judge(run(prepare(forms)))`, so part 1's tests cover the stages.

- [ ] **Step 1: failing tests:** in `kt-core`, a test device `Slow` (a `StagedDevice` wrapping `CpuDevice` that records the times at which its stages start and end) is defined for the tests of Task 2; here `staged_default_is_none` (`CpuDevice::staged()` is None). In `kt-gpu`: `stages_give_fermats_answers` (card; `judge(run(prepare))` equals `fermat` on 64 forms at 5,000 digits), `prepare_needs_no_card_call` (card; the card's call counters do not move during `prepare`), `judge_needs_no_card_call`.
- [ ] **Step 2:** run; expected: do not compile. **Step 3:** implement. **Step 4:** run; expected: pass. **Step 5:** workspace tests, commit.

### Task 2: The hunt's three stages (the card is never idle)

**Interfaces:**
- Consumes: `StagedDevice`. Changes `hunt_with`: when the device has `staged()`, the hunt's batch is `staged.batch(form)` unless `cfg.batch` is set, and the test loop runs as a pipeline: a preparing thread works one batch ahead, the device runs batches in order, judging and the follow-up of probable primes run on the pool while the next batch is on the device. Results are applied in test order by the hunt's thread, exactly as today. At most one batch is prepared ahead and at most one judged behind.
- The failure rule: `pub struct FailureRule { in_a_row: u32, total: u32 }` fed with each applied batch's `gerbicz_failures`; limits 3 and 10; the error text holds "not reliable".

- [ ] **Step 1: failing tests** in `search.rs` with the `Slow` device: `staged_hunt_record_equals_plain` (fixed seed, the record equals the processor hunt's, times aside); `staged_stages_overlap` (the device's `run` of batch i + 1 starts before `judge` of batch i ends, and `prepare` of batch i + 1 starts before `run` of batch i ends); `staged_stop_leaves_no_trace` (stop requested during batch 2: the record counts whole batches only, and a resume gives the uninterrupted record); `staged_last_short_batch` (candidates not a multiple of the batch; also `max_tests` smaller than one batch); `staged_device_error_stops_cleanly` (error in `run` of batch 3: session error recorded, batches 1 and 2 applied, resume on `CpuDevice` completes with the uninterrupted record); `failures_stop_the_hunt` (a device reporting a failed check in three numbers in a row: the hunt stops with "not reliable"; ten spread out: the same).
- [ ] **Step 2:** run; expected: fail. **Step 3:** implement with scoped threads and bounded channels of size 1; no new dependency. **Step 4:** run; expected: 6 passed. **Step 5:** workspace tests, commit.

### Task 3: The device in the record; the device's rate in the depth rule

**Interfaces:**
- `pub struct DeviceReport { pub name: String, pub batch: usize, pub arith: String, pub trial: Vec<(usize, f64)>, pub tests_per_second: f64 }`.
- `HuntConfig` gets `pub device_report: Option<DeviceReport>`. When present, a new tag's `t_test` is `1.0 / tests_per_second` (the processor's `measure_test` is skipped) and the processor's load trial is not run.
- `HuntRecord` gets `#[serde(default)] pub device: Option<DeviceReport>` (the device of the session that made the tag) and `Session` gets `#[serde(default = "cpu")] pub device: String` (the device of that session). `Settings` is not touched.

- [ ] **Step 1: failing tests:** `record_without_device_fields_reads` (a record text from before this change parses, `device` None, sessions "cpu"); `device_rate_sets_t_test` (with a report of 50 tests/s the new tag's `t_test` is 0.02 and the depth rule used it); `session_names_its_device` (a hunt on `Slow`, then resumed on the processor: two sessions, named by their devices; `Settings` equal).
- [ ] **Step 2:** run; expected: fail. **Step 3:** implement. **Step 4:** run; expected: pass. **Step 5:** workspace tests, commit.

### Task 4: The batch trial on the card and `--device`

**Interfaces:**
- `kt-gpu/src/trial.rs`: `pub fn batch_trial(card: &mut Card, form: &Form, secs: f64) -> Result<DeviceReport>`: the table's batch and its half and double (within the card's memory), each for about `secs` of squarings after a warm-up, checked against GMP once; the fastest is taken; `tests_per_second` is its squarings per second divided by m, times 0.95 for the start values, checks and read-back.
- `kt-cli`: `kt hunt record ... --device cpu|gpu|auto` (default `cpu`). `gpu`: find the card, run the self-test's kernel part for the hunt's size, run the trial, build `CardDevice` with the trial's batch, call `hunt_with`. `auto`: as the constraints say. On resume the trial runs again only if the record has no `device` report for this card.

- [ ] **Step 1: failing tests:** `kt-gpu`: `trial_picks_a_batch_and_a_rate` (card; at 10,000 digits three rows, the chosen row is the fastest, rate between 50 and 300 tests/s). `kt-cli` (`gpu_commands.rs`): `hunt_gpu_without_card_fails_before_sieve` (with the hook variable: exit code 1, "no graphics card", no sieve file written); `hunt_auto_without_card_uses_cpu` (hook: the hunt runs, the record's session device is "cpu"); `hunt_gpu_family_mode_refused`; with a card: `hunt_gpu_small_runs` (a 5,000-digit hunt of 256 tests: session device is the card's name, record has the report).
- [ ] **Step 2:** run; expected: fail. **Step 3:** implement. **Step 4:** run; expected: pass. **Step 5:** workspace tests, commit.

### Task 5: Hunts on both devices (check 5 of the spec)

- [ ] **Step 1: tests** in `kt-gpu/tests/hunts.rs` (card; skip otherwise): `same_seed_same_record_5000` (2,048 tests at 5,000 digits on the card and on the processor with one seed: tests, −1 primes, twins, next index and every candidate's verdict equal); `same_seed_same_record_10000` (`#[ignore]`, 4,096 tests at 10,000 digits; run once by the builder); `stop_on_card_resume_on_cpu` and `stop_on_cpu_resume_on_card` (stopped by `max_tests` halfway; the final record equals the uninterrupted one).
- [ ] **Step 2:** run; these should pass at once if Tasks 1 to 4 are right; a failure is a finding to fix under systematic debugging, with a smaller failing test written first.
- [ ] **Step 3:** workspace tests with and without the hook variable; commit.

---

## After this plan

Registered in `TESTS.md` before it runs (T52, check 6 of the spec): whole-hunt tests per second on the card at 10,000, 50,000 and 100,448 digits, the test phase's wall time with start values, checks and read-backs counted and the sieve apart, against goal 3 of the spec (3.0 and 0.74 at the two larger sizes), against T50's whole tests and against the processor's best; the card's power read alongside. Then a real hunt at 10,000 digits on the card to its first twin.

Part 3: lengths to 2^18 and the card's table to 500,000 digits, the save in the middle of a batch, the record sizes of check 6, `auto` as the default.
