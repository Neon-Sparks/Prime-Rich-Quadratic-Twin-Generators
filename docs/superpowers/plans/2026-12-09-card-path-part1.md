# The card path in `kt`, part 1 (interface, `kt-gpu`, the batch test) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `kt` can run the checked Fermat test of K·2^m − 1 for a batch of candidates on a graphics card, with the same verdicts as the processor, behind one interface; a PC without a card loses nothing.

**Architecture:** `kt-core` gets a small trait, "a device that runs checked Fermat tests of a list of forms", with the processor behind it. A new crate `kt-gpu` holds the plain-Rust model of the card's arithmetic, the OpenCL kernels taken from the trial program, the card's set-up and the batch test, and implements the trait. `kt-cli` gets three small commands. The hunt's three stages, the batch trial, the record's fields and `--device` are part 2, a plan of its own written when this one is built.

**Tech Stack:** Rust 1.89, GMP through `rug`, OpenCL through `opencl3` loaded at run time, `rayon` (already in `kt-core`).

**Spec:** `docs/superpowers/specs/2026-12-08-card-path-design.md` (build steps 1 to 3 of its "Order of the build"). Measured basis: `TESTS.md` T45, T49, T50, T51.

## Global Constraints

- The arithmetic is T50's choice: two 31-bit primes (2130706433 and 2013265921), unsigned digits, zero-padded power-of-two length, the transform's inner part in the card's local memory. Three primes are not built here.
- T51 kept both joins together (rebuild with carries in the last inverse pass, fold in the next squaring's first forward pass; at 10,000 digits the whole squaring is one kernel). Task 5 takes those kernels (`--join-rebuild --join-fold --jw 64 --jlb 8 --jlwg 132 --jtj 4` in the trial program). Neither join alone is used.
- K below 2^47. A form with a larger K is refused by the card with a plain message and tested on the processor.
- Every "prime" still comes from GMP on the processor. The card only ever says "probable prime" or "composite", and only after its check has passed.
- `kt` must build and run its whole test suite on a machine with no OpenCL library and no card. Tests that need a card skip themselves with a printed line when none is found; they never fail for that reason.
- The OpenCL library is looked for when the program runs, not when it is built.
- TDD: no product code without a test that failed first. The whole workspace's `cargo test --release` is green before every commit.
- `kt-gpu-spike` is not changed; it stays as the record of T45 to T51.
- No user names, e-mail addresses or local paths in any file. Commit messages end with the co-author line the repository uses.
- Nothing compiles or runs while a timed measurement is using the PC or the card.

## Review Focus

1. **No driver, or a driver but no card.** `devices()` returns an empty list and `open()` an error that says so in plain words; nothing panics (Task 4).
2. **The card runs out of memory for the batch asked for.** The batch test returns an error naming the batch and the memory needed; it does not return verdicts (Task 6).
3. **The card is lost in the middle of a batch** (driver reset, another program takes it). Every number of that batch is reported as "not tested", never as composite (Task 6).
4. **A size outside the card's table** (below 5,000 digits, above the longest length built). `accepts` says no; the caller falls back to the processor (Tasks 2 and 6).
5. **A batch with forms of more than one m, or an empty batch.** Mixed m is an error; an empty batch gives an empty answer (Task 6).

---

## File Structure

- `generator/kt-core/src/device.rs` (new): the trait `FermatDevice` and `CpuDevice`.
- `generator/kt-core/src/search.rs` (changed): the checked order asks a `FermatDevice`.
- `generator/kt-gpu/` (new crate, member of the workspace):
  - `src/lib.rs`: what the crate offers.
  - `src/arith.rs`: `Arith` (digit size, length, pass layout, batch), the size table, R-form.
  - `src/model.rs`: the plain-Rust model of the step and of the product.
  - `src/kernels.cl`: the two-prime kernels with the local-memory transform.
  - `src/card.rs`: finding cards, loading OpenCL at run time, buffers, running kernels.
  - `src/batch.rs`: the whole checked test of a batch; `CardDevice`.
  - `tests/`: card-against-model and whole-test checks (skip without a card).
- `generator/kt-cli/src/main.rs` (changed): `kt devices`, `kt selftest --device gpu`, `kt bench --device gpu`.

---

### Task 1: The interface in `kt-core`, the processor behind it

**Files:** Create `generator/kt-core/src/device.rs`; modify `generator/kt-core/src/lib.rs`, `generator/kt-core/src/search.rs` (the checked branch of the hunt's test loop and `test_group_checked`).

**Interfaces:**
- Produces:
  ```rust
  pub trait FermatDevice: Send + Sync {
      /// "cpu", or the card's name as its driver gives it.
      fn name(&self) -> String;
      /// Whether this device can test the form (size inside its table, K inside its range).
      fn accepts(&self, form: &Form) -> bool;
      /// Checked Fermat tests of the −1 sides, one answer per form, in order. All forms have one m.
      fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>>;
  }
  pub struct CpuDevice { /* the hunt's thread pool and vector level */ }
  impl CpuDevice { pub fn new(threads: usize, level: fftsq::Simd) -> Result<Self>; }
  ```
- Consumes: `proof::fermat_batch`, `search::test_pool`.

- [ ] **Step 1: failing tests** in `device.rs`: `cpu_device_gives_fermat_batchs_answers` (32 forms of one m at about 1,000 digits, two known primes among them: `CpuDevice::fermat` equals `fermat_batch` in every verdict); `cpu_device_empty_batch_is_empty`; `cpu_device_name_is_cpu`.
- [ ] **Step 2:** run `cargo test --release -p kt-core device::`; expected: does not compile (`device` missing).
- [ ] **Step 3:** implement `CpuDevice`: `fermat` splits the forms into groups of the vector width and runs `fermat_batch` per group on its pool, answers in order.
- [ ] **Step 4:** run the same command; expected: 3 passed.
- [ ] **Step 5: failing test** in `search.rs`: `checked_hunt_record_same_through_device` (a small checked hunt with a fixed seed gives a record equal, field for field except times, to the record the same hunt gave before the change; the expected values are taken from a run before Step 6 and written into the test).
- [ ] **Step 6:** the hunt's checked branch takes `&dyn FermatDevice`: one `fermat` call for the hunt's batch, then the follow-up of each probable prime (LLR, Proth with GMP) on the pool, results in test order. `Fault::Error` and `Fault::Prp` keep their meaning.
- [ ] **Step 7:** `cargo test --release` for the whole workspace; expected: all green, no test changed other than by Step 5.
- [ ] **Step 8:** commit ("Card path 1: the test device interface, the processor behind it").

### Task 2: The crate `kt-gpu`: parameters, the size table, R-form

**Files:** Create `generator/kt-gpu/Cargo.toml`, `src/lib.rs`, `src/arith.rs`; modify `generator/Cargo.toml` (member).

**Interfaces:**
- Produces:
  ```rust
  pub struct Arith { pub d: u32, pub len: usize, pub outer: Vec<u32>, pub local: u32, pub lwg: usize, pub batch: usize }
  /// The arithmetic for a form, or None when the card's table has no row for it or K is 2^47 or more.
  pub fn arith_for(form: &Form) -> Option<Arith>;
  pub fn r_bits(a: &Arith, m: u32) -> u32;
  pub fn to_r_form(x: &Integer, n: &Integer, rbits: u32) -> Integer;
  pub fn from_r_form(x: &Integer, n: &Integer, rbits: u32) -> Integer;
  pub fn int_to_digits(x: &Integer, d: u32, len: usize) -> Vec<u32>;
  pub fn digits_to_int(z: &[u32], d: u32) -> Integer;
  ```
- The table's first rows are T49's tuned settings: 10,000 digits d = 17, length 2^12, all 12 stages local, work group 256, batch 1024; 50,000 digits d = 21, length 2^14, outer [4], 10 local, work group 64, batch 128; 100,448 digits d = 21, length 2^15, outer [4], 11 local, work group 128, batch 64. A size between two rows takes the smallest length whose digits fit.

- [ ] **Step 1: failing tests:** `r_form_round_trip` (1,000 random residues at three sizes); `digits_round_trip` (also digits a little above 2^d); `arith_for_known_sizes` (the three rows above); `arith_for_refuses` (K = 2^47, a 3,000-digit form, a form above the longest length).
- [ ] **Step 2:** run `cargo test --release -p kt-gpu`; expected: does not compile.
- [ ] **Step 3:** implement; the conversion functions follow the trial program's (`kt-gpu-spike/src/main.rs`, `int_to_digits`, `digits_to_int`, `size_params`).
- [ ] **Step 4:** run; expected: 4 passed. **Step 5:** workspace tests, commit.

### Task 3: The model of the step and of the product (check 1 of the spec)

**Files:** Create `generator/kt-gpu/src/model.rs`.

**Interfaces:**
- Produces: `pub fn model_square(a: &Arith, k: u64, m: u32, z: &[u32]) -> Vec<u32>` (z → z²·R⁻¹ mod N in digits) and `pub fn model_product(a: &Arith, k: u64, m: u32, x: &[u32], y: &[u32]) -> Vec<u32>`.

- [ ] **Step 1: failing tests:** `model_square_equals_gmp` (10,000 random steps over the three sizes of Task 2); `model_product_equals_gmp` (1,000); `model_edges` (K = 2^47 − 1; every digit at its largest allowed value; residue 0 and N − 1).
- [ ] **Step 2:** run; expected: does not compile.
- [ ] **Step 3:** implement from the trial program's `model_conv`, `model_fold`, `model_top`, `model_step`.
- [ ] **Step 4:** run; expected: 3 passed. **Step 5:** workspace tests, commit.

### Task 4: OpenCL at run time; a PC without a card loses nothing

**Files:** Create `generator/kt-gpu/src/card.rs`; modify `generator/kt-gpu/Cargo.toml`.

**Interfaces:**
- Produces: `pub struct CardInfo { pub name: String, pub vendor: String, pub memory_bytes: u64 }`, `pub fn devices() -> Vec<CardInfo>` (empty without a driver; never panics), `pub struct Card`, `impl Card { pub fn open(index: usize) -> Result<Card>; pub fn info(&self) -> &CardInfo; }`.

- [ ] **Step 1:** look up the current `opencl3` documentation for its run-time loading feature and confirm it on Windows and Linux. If it has none that works on both, write a small loader of our own for the calls `card.rs` uses. A cargo feature that leaves the card out is the last resort and needs a note in the plan's ledger.
- [ ] **Step 2: failing tests:** `devices_never_panics` (returns a list, empty or not); `open_without_card_says_so` (when `devices()` is empty, `Card::open(0)` is an error whose text holds "no graphics card"); `open_bad_index_says_so`.
- [ ] **Step 3:** run; expected: does not compile. **Step 4:** implement. **Step 5:** run; expected: 3 passed.
- [ ] **Step 6:** `cargo build --release` and `cargo test --release` of the whole workspace with the OpenCL library made unfindable (rename it out of the search path for the run, or run on a build machine); expected: builds, all green, card tests print "skipped: no graphics card".
- [ ] **Step 7:** commit.

### Task 5: The kernels on the card against the model (check 2 of the spec)

**Files:** Create `generator/kt-gpu/src/kernels.cl`, `generator/kt-gpu/tests/card_vs_model.rs`; modify `src/card.rs`.

**Interfaces:**
- Consumes: `Arith`, `model_square`, `model_product`.
- Produces on `Card`: `pub fn load(&mut self, a: &Arith, ks: &[u64], m: u32) -> Result<()>` (builds the kernels for the arithmetic, sets up a batch); `pub fn write(&mut self, slot: Slot, lanes: &[Vec<u32>]) -> Result<()>`; `pub fn read(&self, slot: Slot) -> Result<Vec<Vec<u32>>>`; `pub fn square(&mut self, slot: Slot, times: u32) -> Result<()>`; `pub fn product(&mut self, into: Slot, by: Slot) -> Result<()>`; `pub fn copy(&mut self, from: Slot, to: Slot) -> Result<()>`; `pub enum Slot { X, D, Kept, Start }`.

- [ ] **Step 1: failing tests** (each begins with "skip when `devices()` is empty"): `card_square_equals_model` (one step, a batch of 8 random residues, each of the three sizes, every word equal); `card_many_squares_equal_gmp` (2,000 steps, compared with GMP through R-form); `card_product_equals_model`; `card_edges` (the edge cases of Task 3).
- [ ] **Step 2:** run `cargo test --release -p kt-gpu --test card_vs_model`; expected: does not compile.
- [ ] **Step 3:** bring the two-prime kernels with the local-memory transform over from the trial program, with the joins T51 kept; the arithmetic's numbers come in as build options from `Arith`, none are fixed in the kernel text.
- [ ] **Step 4:** run on the PC with the card; expected: 4 passed. **Step 5:** workspace tests, commit.

### Task 6: The whole checked test of a batch; `CardDevice` (checks 3 and 4 of the spec)

**Files:** Create `generator/kt-gpu/src/batch.rs`, `generator/kt-gpu/tests/whole_tests.rs`.

**Interfaces:**
- Consumes: `Card`, `proof::gerbicz_blocks` (with the product's cost of 1.45 squarings), `FermatDevice`, `CpuDevice`.
- Produces: `pub struct CardDevice`, `impl CardDevice { pub fn new(card: Card, fallback: CpuDevice) -> Self }`, `impl FermatDevice for CardDevice`. `ArithStats` counts as on the processor: `gerbicz_checks`, `gerbicz_failures`, and a number tested again on the processor counts as a fallback.
- The test, per the spec's "The test on the card": start values 3^K and the head of r squarings with GMP on the processor's threads; t blocks of L squarings on the card with d ← d·x after each; the check's right side on the card; one read-back per number; both sides judged with GMP modulo the true N; one block of one lane per batch done again with GMP (lanes take turns); a failed check sends that number to the fallback device; a difference in the block done again is an error for the whole batch.
- A test-only hook `fault: Option<CardFault>` with `CardFault::{Word { lane, block }, WrongK { lane }}`.

- [ ] **Step 1: failing tests** (skip without a card): `verdicts_equal_processor` (512 candidates at 5,000 digits, 128 at 50,000: every verdict equals `CpuDevice`'s); `known_primes_pass_neighbours_fail` (800339819235·2^33178 − 1 and 15898321815·2^333645 − 1 are probable primes, K + 2 of each is not); `changed_word_is_caught_and_verdict_right` (`CardFault::Word` in the middle and in the last block: one failed check counted, verdict as the processor's); `wrong_k_is_caught` (and the test's output says by which guard); `large_k_goes_to_processor` (K = 2^47 + 1: `accepts` is false; inside a batch it is answered by the fallback); `mixed_m_is_an_error`; `empty_batch_is_empty`; `batch_too_large_for_memory_is_an_error` (asks for a batch needing more than the card reports).
- [ ] **Step 2:** run; expected: does not compile. **Step 3:** implement. **Step 4:** run on the PC with the card; expected: 8 passed.
- [ ] **Step 5:** a card lost in a batch: every OpenCL error inside `fermat` becomes `Err` for the batch, never a verdict; test `opencl_error_is_an_error_not_a_verdict` with the hook forcing an error after block 2.
- [ ] **Step 6:** workspace tests, commit.

### Task 7: The commands `kt devices`, `kt selftest --device gpu`, `kt bench --device gpu`

**Files:** Modify `generator/kt-cli/Cargo.toml`, `generator/kt-cli/src/main.rs`.

- `kt devices`: one line per card (index, name, maker, memory), or "no graphics card found" and exit code 0.
- `kt selftest --device gpu`: the checks of Task 5 and a short form of Task 6 (5,000 digits, 64 candidates, one changed word) on the user's card; prints what passed; exit code 1 on any failure or when no card is found.
- `kt bench --device gpu --digits N`: 2,000 squarings after a warm-up, compared with GMP, prints microseconds per squaring per number and the tests per second that stands for.

- [ ] **Step 1: failing tests** in `kt-cli`: `devices_runs_without_card` (exit code 0, some output); `selftest_gpu_without_card_fails_plainly` (when no card: exit code 1 and "no graphics card"); with a card: `selftest_gpu_passes`.
- [ ] **Step 2:** run; expected: fail (unknown command). **Step 3:** implement. **Step 4:** run; expected: pass.
- [ ] **Step 5:** workspace tests, commit.

---

## After this plan

Registered in `TESTS.md` before it runs: one whole-test timing of `CardDevice` at 10,000, 50,000 and 100,448 digits against T50's figures for two primes (101.8, 4.00 and 0.97 tests per second), to show the product code did not lose what the trial program had.

Part 2 (a plan of its own): the hunt's three stages so the card is never idle, the batch trial, the record's new fields, `--device cpu|gpu|auto`, the hunts on both devices with one seed, a hunt stopped on one device and resumed on the other, and the speed test of the spec's check 6.
