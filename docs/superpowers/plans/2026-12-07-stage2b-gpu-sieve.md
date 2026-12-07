# Plan 2B: deep GPU sieve running alongside the CPU tests — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** sieve record-mode candidates K·2^m ± 1 on the RTX 4070 far deeper than the CPU can (10¹³–10¹⁵ instead of 2^40), first as a sieve stage and then while the CPU cores test, without any risk of losing a twin.

**Architecture:** a CUDA kernel (segmented Eratosthenes in shared memory, then r = 2^(−m) mod p by 64-bit Montgomery) driven from Rust through `cudarc`, behind a cargo feature `cuda` in kt-core. Primes below the K range clear an on-card bitset (their r values come back and are re-checked on the CPU); primes above it return a short hit list, each hit verified exactly on the CPU before its bit is cleared. During a hunt a GPU thread keeps deepening and writes late strikes to a side file that the test loop skips.

**Tech Stack:** Rust 1.89+, rug/GMP, rayon, `cudarc` 0.19 (driver API, dynamic loading), CUDA 13.5 nvcc for PTX (committed), RTX 4070 (sm_89).

**Spec:** `docs/superpowers/specs/2026-12-06-kn2-twin-generators-design.md` §6.2 (lever 2) and §6.4.

## Global Constraints

- Build env (Git Bash): `export PATH="$HOME/.cargo/bin:/c/msys64/mingw64/bin:/c/msys64/usr/bin:$PATH"`; never wrap cargo in MSYS `timeout`. nvcc: `/c/Program Files/NVIDIA GPU Computing Toolkit/CUDA/v13.5/bin/nvcc`.
- Without `--features cuda`, or with it but no card / no driver, every existing command behaves exactly as now; `--gpu` without a usable card is an error naming the cause (no silent CPU fallback when the user asked for the GPU).
- The PTX is committed (`generator/kt-core/src/gpu/sieve.ptx`) with the SHA-256 of `sieve.cu` in its first line; a test fails if they differ. `generator/kt-core/src/gpu/build_ptx.sh` regenerates it (`-arch=compute_89`, `-O3`).
- A sieve only removes candidates. Every hit of a prime above the K range is verified with exact arithmetic before its bit is cleared; every r returned for a prime below the range is recomputed on the CPU and compared. Any mismatch stops with an error naming p.
- Unsafe code only in `kt-core/src/gpu/`, each block with a `// SAFETY:` comment.
- Pre-register each test in TESTS.md (T22–T25) before running it; findings in LOG.md; PAPER_TRACKER.md rows at the end.
- Never commit `results/stage2/sieve/`, `generator/target/`, `results/primes_to_1000000000.npy`. No remote, no pushing. Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Figures: colours #1f4e79, #c0763b, #7a8a99; no neon. Runs over a day need the author's go-ahead.
- Subagents: model opus, effort medium; they never start other agents.

## Review Focus

1. **No card, old driver, or card busy with the display:** `kt hunt --gpu` must fail before any work with a clear message; without `--gpu` nothing touches CUDA (even in a `cuda` build). Test: `gpu_absent_is_clean_error` (forced "no device" path).
2. **Stop (Ctrl-C) or crash during a GPU stage or while the GPU thread deepens during tests:** the base sieve file and the late-strike file stay consistent; a resume continues from the last saved depth, never treating unverified strikes as done. Test: `late_file_resume_is_consistent`.
3. **Resume of a hunt whose sieve was made on the CPU, continued with `--gpu` (and the reverse):** allowed; the base survivors and test order are unchanged; only the late strikes differ. Test in Task 3.
4. **Primes near the top of the 64-bit range and p ≥ N_min − 1 for small m:** the kernel must refuse p ≥ 2^63 and the host must keep the existing "p < N_min − 1" guard. Test: `gpu_refuses_bad_bounds`.
5. **A K range wider than the card's memory allows for the bitset:** split into chunks or refuse with a message; never write out of bounds. Test: `gpu_bitset_chunks_match_cpu` with a forced small chunk size.

---

### Task 1: CUDA scaffolding, prime and residue kernel, measured rate

**Files:**
- Create: `generator/kt-core/src/gpu/mod.rs`, `generator/kt-core/src/gpu/sieve.cu`, `generator/kt-core/src/gpu/sieve.ptx`, `generator/kt-core/src/gpu/build_ptx.sh`
- Modify: `generator/kt-core/Cargo.toml` (feature `cuda = ["dep:cudarc"]`, `cudarc` optional, driver + dynamic loading), `generator/kt-core/src/lib.rs`, `TESTS.md` (T22 first), `LOG.md`

**Interfaces:**
- Produces:
  - `pub struct Gpu` with `pub fn open() -> Result<Gpu, String>` (device 0; the error says whether the feature, the driver or the device is missing) and `pub fn name(&self) -> String`.
  - `pub fn primes_and_r(&self, lo: u64, hi: u64, m: u64) -> Result<(Vec<u64>, Vec<u64>), String>`: every prime p in [max(lo,3), hi) in increasing order and r = 2^(−m) mod p for each (test and small-prime path).
  - `pub fn count_primes(&self, lo: u64, hi: u64) -> Result<u64, String>` (kernel counts only).
  - Base primes up to √hi are built on the CPU (`crate::primes`) and cached on the card per bound.
- [ ] **Step 1: Write T22 in TESTS.md.** Pass marks: π counts equal to `crate::primes` on [3, 10⁹), [10¹², 10¹²+10⁹), [2^62 − 10⁸, 2^62); `primes_and_r` equal to the CPU (`Mont` pow) for every prime in [10⁹, 10⁹+10⁷) and in [2^62 − 10⁶, 2^62) at m = 954, 9924, 33176; PTX hash test passes. Prediction: 1–4·10⁹ primes/s with r at m = 33176 near 10¹³ (spec §6.4).
- [ ] **Step 2: Write the failing tests** (all `#[cfg(feature = "cuda")]`, skipped with a printed note when `Gpu::open` fails): `gpu_prime_counts_match_cpu`, `gpu_r_matches_cpu`, `ptx_matches_source`, `gpu_refuses_bad_bounds` (hi > 2^63, lo ≥ hi). Plus the ignored `gpu_rate` printing primes/s for `count_primes` and for primes-with-r at 10¹², 10¹³, 10¹⁵ (10¹¹-wide windows), m = 9924 and 33176.
- [ ] **Step 3: Run them and see them fail.**
- [ ] **Step 4: Implement.** Kernel: one block per segment of odd numbers (segment length a tunable constant, 32–64 KB of shared memory as a bitset), base primes from global memory; each surviving number p computes r as ((p+1)/2)^m by left-to-right binary exponentiation in Montgomery form (64×64→128 via `__umul64hi`). Host: `cudarc` driver API, module loaded from the committed PTX (`include_str!`).
- [ ] **Step 5: Run the tests (`cargo test --release --features cuda`), and the full suite without the feature.** Run `gpu_rate`; record in T22 and LOG.md.
- [ ] **Step 6: Commit.**

### Task 2: GPU sieve stage for `RecordSieve`, `kt sieve --gpu`

**Files:**
- Modify: `generator/kt-core/src/gpu/mod.rs`, `generator/kt-core/src/gpu/sieve.cu` (+ PTX), `generator/kt-core/src/sieve.rs` (`RecordSieve` gains `pub fn gpu_sieve_to`), `generator/kt-core/src/search.rs` (`StageRec` gains `device: String`, serde default "cpu"), `generator/kt-cli/src/main.rs` (`kt sieve --gpu`), `TESTS.md` (T23 first), `LOG.md`, `README.md`

**Interfaces:**
- Consumes: `Gpu`, `primes_and_r` (Task 1); `RecordSieve` (`m`, `k_range`, bit layout: bit i ↔ K = (k_lo | 1) + 2i).
- Produces:
  - `impl RecordSieve { pub fn gpu_sieve_to(&mut self, b: u64, gpu: &Gpu) -> Result<StageStats> }`: same contract as `Sieve::sieve_to` (b ≤ depth: no change; refuses b ≥ N_min − 1 or b > 2^63).
  - Primes p < 2·len (len = number of odd K): the bitset is copied to the card (in chunks if it exceeds a byte budget, default 2 GB, settable for tests), cleared there with atomic AND for both classes, copied back; their r values are returned and checked on the CPU in parallel (rayon) against `Mont`.
  - Primes p ≥ 2·len: the kernel appends hits (p, i, side) to a buffer (grown and the segment retried on overflow); the host verifies each with `Integer` arithmetic ((K·2^m − 1) mod p = 0 for side −1, +1 likewise) before clearing bit i.
  - `StageRec.device` = "gpu" for these stages; `kt sieve --gpu --to B` and `kt hunt ... --gpu` (fixed depth only in this task).
- [ ] **Step 1: Write T23.** Pass marks: survivors bit-identical to the CPU `sieve_to` for m = 954, 3280, 9924 and K ranges of 10⁶, 10⁷ and 10⁸ odd K at b = 2^30 and 2^34 (CPU stage then GPU stage, and GPU only); every hit and every small-prime r verified (counts reported); zero verification failures. Prediction: a 10,000-digit hunt range (10⁹ odd K) sieved to 2^30 in under 5 s (CPU: 61 s, T20); deep rate within the T22 measurement ±20%.
- [ ] **Step 2: Write the failing tests:** `gpu_sieve_matches_cpu` (the grid above, smaller grid in debug), `gpu_bitset_chunks_match_cpu` (byte budget forced to 1 MB), `gpu_hit_verification_catches_fault` (test-only fault flips one hit's K; the stage must return an error naming p), `gpu_stage_recorded` (`kt sieve --gpu` writes a stage with device "gpu").
- [ ] **Step 3: Run and see them fail.**
- [ ] **Step 4: Implement.**
- [ ] **Step 5: Run the tests with and without `cuda`; run `kt sieve --gpu` at 3,000 and 10,000 digits to 2^30, 2^36 and 2^40 and the same with the CPU; record in T23, LOG.md and README.**
- [ ] **Step 6: Commit.**

### Task 3: GPU deepening during the tests; depth rule with the GPU rate

**Files:**
- Modify: `generator/kt-core/src/search.rs`, `generator/kt-core/src/gpu/mod.rs`, `generator/kt-cli/src/main.rs`, `TESTS.md` (T24 first), `LOG.md`, `README.md`

**Interfaces:**
- Consumes: `RecordSieve::gpu_sieve_to` (Task 2), the hunt loop (`order` = permuted base survivors, batches, `save`, `fail`).
- Produces:
  - `HuntConfig` gains `gpu: bool` and `gpu_depth: Option<u64>` (`kt hunt --gpu [--gpu-depth B]`).
  - With `--gpu` and automatic depth: the base depth comes from the depth rule with the GPU's measured rate (a short timed stage, recorded) in place of the CPU's, capped at the bound where the expected number of strikes in the next doubling is below 1, and at 2^62.
  - Late deepening: after the base sieve the GPU thread keeps doubling the bound up to `gpu_depth` (default: 64× the base depth, capped as above) on a copy of the base bitset; after each doubling it appends the newly struck K (verified as in Task 2) to `<sieve dir>/<tag>.late` (format: header with m, range and depth reached; then sorted K; atomic write) and sends them to the test loop. The base sieve file and `rec.survivors` are never changed, so resume order is unchanged.
  - The test loop skips a K in the late set when it takes a batch, counts it in `rec.late_skipped`, and records per session the late depth reached (`Session.late_depth`, serde default 0). A resume loads the late file and continues deepening from its depth.
- [ ] **Step 1: Write T24.** Pass marks: tests: `late_strikes_are_skipped_and_counted`, `late_file_resume_is_consistent` (stop mid-deepening, resume: same late set at the same depth, no K tested twice, none skipped that was not struck), `cpu_hunt_resumes_with_gpu` (and the reverse), `gpu_absent_is_clean_error`; and one 3,000-digit hunt with `--gpu` (2 twins) with every twin proven, certificates re-checked, 0 verification failures. Prediction: with `--gpu` the automatic base depth at 3,000 digits is 2^38–2^41 (CPU: 2^35) and late deepening reaches 2^43+ within the hunt.
- [ ] **Step 2: Write the failing tests; run; see them fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run the tests with and without `cuda`, then the 3,000-digit hunt; record in T24.**
- [ ] **Step 5: Commit.**

### Task 4: re-calibration with the GPU sieve (T25), records and figure

**Files:**
- Create: `software/s2b_calibration.py`, `logs/c2b_t25.sh`
- Modify: `TESTS.md` (T25 first), `LOG.md`, `README.md`, `report/PAPER_TRACKER.md`, `results/stage2/calibration_2b.md` (generated), `report/figures/s2b_gpu_sieve.png` (generated)

**Interfaces:**
- Consumes: everything above; `software/s2_calibration.py` helpers (`predict`, `load`, `fmt_s`, colours) and `software/s2c_calibration.py`.
- [ ] **Step 1: Write T25.** Runs: `kt hunt record --gpu --reduce auto --seed 3` at 3,000 digits (2 twins) and 5,000 digits (1 twin, `--minutes 60`); `kt sieve --gpu` rate and automatic depth at 10,000 digits; predicted time per twin at 3,000, 5,000 and 10,000 digits from measured parts (same model as T18 with the GPU rate and the late depth). Pass marks: every twin proven and every certificate re-checked; 0 verification failures, fallbacks and disagreements; pooled −1 primes and twins within |z| < 3 of the model at the depth each test saw. Prediction (from spec §6.4): predicted time per twin at 5,000 and 10,000 digits at least 1.25× below plan 2C's 20.6 min and 5.6 h.
- [ ] **Step 2: Run, re-check certificates (`xargs -n 100 python software/recheck_cert.py`), generate tables and figure (measured vs predicted, CPU vs GPU sieve depth and time per twin).**
- [ ] **Step 3: Record in T25, LOG.md, README, PAPER_TRACKER (2B rows, updated estimates ladder).**
- [ ] **Step 4: Commit.**
