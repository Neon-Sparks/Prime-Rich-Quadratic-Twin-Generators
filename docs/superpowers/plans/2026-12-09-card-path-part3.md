# Card path, part 3: the card's table to 500,000 digits — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `kt hunt record --device gpu` takes sizes up to 500,000 digits, with rows of the card's table that
were measured, and a long batch can be saved in its middle.

**Architecture:** The kernels are already written for any power-of-two length and any outer radix; what is
missing is the table's rows for lengths 2^16, 2^17 and 2^18, the settings that make them fast, and checks
that fit them. Task 1 makes the settings choosable from the command line for `kt bench` only, so that rows
can be screened without changing code. The rows then come from a registered test (T53), not from a guess.

**Tech Stack:** Rust (`kt-gpu`, `kt-cli`), OpenCL through `opencl3`, GMP through `rug`.

**Spec:** `docs/superpowers/specs/2026-12-08-card-path-design.md` (order of the build, step 5; check 6).

## Global Constraints

- TDD: every change of product code has a test seen failing first.
- The hunt's behaviour at the sizes of today's table does not change: `arith_for` gives the same three rows
  until T53 has chosen new ones.
- Build machines without OpenCL keep passing: every test that needs a card skips with a line when there is none.
- K below 2^47; digits of 21 bits above 10,000 digits; lengths up to 2^18.
- `kt-gpu-spike` is not changed.
- No local paths, user names or personal details in any file.

## What is known before the build (a throwaway probe, 9 Dec 2026, reverted)

With rows `[4]+12`, `[5]+12` and `[6]+12` (outer stages + local stages) and batches 32, 16, 8, `kt bench`
ran at 200,700, 388,342 and 500,000 digits with every residue equal to GMP: 5.66, 23.7 and 57.9 microseconds
per squaring per number. The row at 2^15 makes 2.66. So 2^16 scales as it should (2.1 times) and the outer
radix of 32 and 64 does not (4.2 and 2.4 times). The local kernel takes one prime per work group, so 13
local stages need 33.8 KB of local memory, which this card has: `[4]+13` and `[5]+13` are open, and so are
two outer passes.

## Review Focus

- A card with less local memory than a row needs: `load` must refuse with a plain message that names the
  need of every kernel it builds (the local kernel, and the two joined kernels), not only the local kernel.
- Settings from the command line that do not fit (stages that do not add up to the length, a column count
  that does not divide): a plain error, never a kernel build failure text.
- A size above the table without settings: the same "no row" refusal as today.
- A batch that does not fit the card's memory at 2^18: the existing memory message.

---

### Task 1: settings for `kt bench --device gpu`, and the local-memory check as the kernels need it

**Files:**
- Modify: `generator/kt-gpu/src/arith.rs`, `generator/kt-gpu/src/card.rs`, `generator/kt-gpu/src/selftest.rs`,
  `generator/kt-cli/src/main.rs`
- Test: `generator/kt-gpu/tests/card_vs_model.rs`, `generator/kt-cli/tests/gpu_commands.rs`, unit tests in `arith.rs`

**Interfaces:**
- Produces:
  - `Arith` gains `pub join: Join`; `Arith::join()` returns it. The three rows keep today's values.
  - `pub struct Tuning { pub outer: Option<Vec<u32>>, pub local: Option<u32>, pub lwg: Option<usize>,
    pub batch: Option<usize>, pub jw: Option<usize>, pub jlb: Option<usize>, pub jlwg: Option<usize>,
    pub jtj: Option<usize> }` with `Default`.
  - `pub fn arith_tuned(form: &Form, t: &Tuning) -> Result<Arith, String>`: the table's row for the form, or,
    above the table, d = 21 with the smallest length up to 2^18 that `fits` (then `outer` and `local` must be
    given); the given settings replace the row's. Errors in plain words: stages that do not add up, more
    than one outer pass (until Task 2), no length fits, K or size out of range.
  - `pub fn local_memory_need(a: &Arith) -> u64`: the largest local memory a kernel of this arithmetic
    declares, in bytes: `4·LNP` for the local kernel with an outer pass, `8·LNP` without one,
    `8·RR·(JW+2)` for `invr`, `4·(RR/2)·JW` for `foldtfwd` (LNP = 2^local + 2^local/32, RR = 2^outer).
    `Card::load` refuses when the card has less, naming the need and what the card has.
  - `selftest::bench_tuned(index: usize, digits: u64, t: &Tuning, squarings: u32) -> Result<Bench, String>`;
    `bench(index, digits)` is `bench_tuned` with `Tuning::default()` and 2,000. `Bench` gains
    `pub arith: String` (`trial::describe`).
  - `kt bench --device gpu --digits N [--outer 4] [--local 12] [--lwg 256] [--batch 32] [--jw 64] [--jlb 8]
    [--jlwg 132] [--jtj 4] [--squarings 2000]`; the arithmetic is printed on its own line.

- [ ] **Step 1: failing unit tests in `arith.rs`:** `arith_tuned` with `Tuning::default()` equals `arith_for`
  at 10,000, 50,000 and 100,448 digits; at 200,700 digits with `outer [4]`, `local 12` it gives length 2^16;
  at 388,342 with `[4]`, 13 length 2^17; at 500,000 with `[5]`, 13 length 2^18; at 200,700 without settings
  an error; `[4]`, 11 at 200,700 an error naming the stages; `local_memory_need` is 33,792 for `[4]+13`
  and for `[6]+12` with jw 64.
- [ ] **Step 2: run them, see them fail** (`cargo test -p kt-gpu arith`).
- [ ] **Step 3: implement** `Tuning`, `arith_tuned`, `local_memory_need`, the `join` field.
- [ ] **Step 4: failing card tests in `card_vs_model.rs`:** 30 squarings and one product equal the model at
  m = 666,674 with `[4]+12` batch 2, and at m = 1,290,007 with `[4]+13` batch 2 (skipped with a line when
  the card has under 33,792 bytes of local memory or there is no card).
- [ ] **Step 5: make them pass:** the check in `Card::load` uses `local_memory_need`.
- [ ] **Step 6: failing CLI tests in `gpu_commands.rs`:** the new options parse; `--outer 4 --local 11` at
  200,700 digits exits with the plain error (no card needed for that error); with a card,
  `--digits 200700 --outer 4 --local 12 --batch 4 --squarings 50` prints the arithmetic line and a rate.
- [ ] **Step 7: implement** `bench_tuned` and the options; run the whole suite (`cargo test` in `generator/`)
  and clippy.

### Task 2 (only if T53's first round asks for it): two outer passes

`Arith::outer` of two entries: the joined kernels keep the outermost pass (first forward, last inverse); a
middle pass of the second radix runs between them and the local kernel (`inv` already takes its level; the
forward pass gets the same argument). Tests: squarings and a product equal the model for `[3,3]+12` at
2^18 and `[3,2]+12` at 2^17.

### T53 (registered in `TESTS.md` before it runs): the rows for 2^16, 2^17, 2^18

Short runs of `kt bench` with the settings of Task 1 (and Task 2 if built): stages, work group, batch, the
joined kernels' columns. The best few then run longer. The rows go into the table with their numbers.

### Task 3: the rows in the table

`TABLE` gets the rows T53 chose; `arith_for` and `largest_m` follow. Tests: `arith_for` at 200,700, 388,342
and 500,000 digits; the kernels against the model at those sizes; a short checked chain (a few thousand
squarings with the Gerbicz check and one changed word) at each; `kt hunt record --device gpu --digits 200700`
is accepted and 500,001 digits is refused with the plain message.

### Task 4: the save in the middle of a batch

From 200,000 digits up, at a point where the check has just passed, the residues and the check value of the
batch go to a file beside the record (written to a new name, then renamed); a resumed hunt continues the
batch from there, on the card or, for a hunt resumed on the processor, by starting that batch again. Tests:
a batch stopped after a save and resumed gives the verdicts of the uninterrupted batch; a damaged save file
is refused and the batch starts again; the file is removed when the batch ends.

### Task 5: `auto` as the default, after T54

T54 (registered): whole checked tests and a short hunt at 200,700, 388,342 and 500,000 digits (check 6 of
the spec at record sizes). If it passes, `--device auto` becomes the default and the help says so.
