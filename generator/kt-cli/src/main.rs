//! `kt`: twin primes K·2^m ± 1, and the other kinds of search of `kt kinds`. Subcommands `time`, `test`, `bench`,
//! `sieve`, `hunt`, `kinds`, `devices`, `selftest`, `estimate`, `hunts` and `gui` (see `kt --help`). What a window front
//! end reads (`kt hunt --progress json`, the `--json` forms, `kt estimate`, `kt hunts`) is described in
//! docs/PROGRESS_JSON.md.

mod front;
mod gui;

use clap::{Args, Parser, Subcommand};
use kt_core::family::Form;
use kt_core::proof::{
    fermat_batch, llr_batch, llr_with, llr_with_stats, proth_batch, proth_with, proth_with_stats, resolve_auto,
    verify_certificate, vfft_lanes, ArithStats, Certificate, LlrResult, ProthResult, Reduce,
};
use kt_core::device::FermatDevice;
use kt_core::kind::Kind;
use kt_core::search::{self, Chain, DepthRule, HuntConfig, HuntRecord, ModeSpec, Need, Target};
use kt_gpu::batch::CardDevice;
use rug::Integer;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};
use kt_core::progress::Progress;
use serde_json::json;

/// The progress output of the hunt this process runs (set once, at the start of `kt hunt`).
static PROGRESS: OnceLock<Arc<Progress>> = OnceLock::new();

/// A line for people: through the hunt's progress output when there is one (on standard error under
/// `--progress json`), else on standard output.
fn human(line: &str) {
    match PROGRESS.get() {
        Some(p) => p.human(line),
        None => println!("{line}"),
    }
}

/// An event of the hunt's progress output, if it has one.
fn emit(event: &str, fields: serde_json::Value) {
    if let Some(p) = PROGRESS.get() {
        p.emit(event, fields);
    }
}

/// Repo root, from where this crate was built (generator/kt-cli/../..).
fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..")
}

/// The results folder of a hunt without --results, from the value of KT_RESULTS (`env`), the running program's
/// path (`exe`), the repository root it was built in (`root`) and the working folder (`cwd`): KT_RESULTS when it is
/// set and not empty; else, when the program lies inside the root and the root still exists (a developer's build),
/// results/stage2 there; else kt-results in the working folder (the hunt creates it on first use).
fn results_folder(env: Option<&std::ffi::OsStr>, exe: Option<&Path>, root: &Path, cwd: &Path) -> PathBuf {
    if let Some(v) = env.filter(|v| !v.is_empty()) {
        return PathBuf::from(v);
    }
    // Both paths as the file system has them (".." taken out, the same form on both sides); a path that does not
    // exist has none.
    let inside = match (exe.and_then(|e| std::fs::canonicalize(e).ok()), std::fs::canonicalize(root).ok()) {
        (Some(e), Some(r)) => e.starts_with(r),
        _ => false,
    };
    if inside {
        root.join("results").join("stage2")
    } else {
        cwd.join("kt-results")
    }
}

/// [`results_folder`] for this run of the program.
fn default_results() -> PathBuf {
    let env = std::env::var_os("KT_RESULTS");
    let exe = std::env::current_exe().ok();
    let cwd = std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."));
    results_folder(env.as_deref(), exe.as_deref(), &repo_root(), &cwd)
}

/// The table of best k by size (run 1), results/kt_record.json of the repository, built into the program (about
/// 211 KB) so that `--k table:D` works wherever the program is installed.
const TABLE_FILE: &str = include_str!("../../../results/kt_record.json");

#[derive(Parser)]
#[command(name = "kt", version, about = "Twin primes K*2^m -/+ 1: sieve, LLR and Proth tests, certificates")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Median seconds of 3 LLR and 3 Proth tests at a size (one thread).
    Time {
        #[arg(long)]
        digits: u64,
        /// Multiplier K (default 2^40 - 1 at the record-mode m).
        #[arg(long)]
        k: Option<String>,
        /// Squaring and reduction: special (GMP squaring, K*2^m = -/+1 mod N), generic (GMP), fft (own FFT
        /// squaring, then Montgomery reduction for K < 2^64, special reduction for larger K), vfft (8 numbers at
        /// once in digit form with AVX-512, 4 with AVX2; the seconds printed are per number of a full group) or
        /// auto (default: the faster of special and fft at this size, timed on one thread).
        #[arg(long, value_parser = parse_reduce, default_value = "auto")]
        reduce: Reduce,
    },
    /// Prove or disprove one pair K*2^M -/+ 1.
    Test {
        #[arg(long)]
        k: String,
        #[arg(long)]
        m: u32,
        /// On a twin, write the certificate here (it is re-read and re-checked).
        #[arg(long)]
        cert: Option<PathBuf>,
        /// Squaring and reduction: special, generic, fft, vfft or auto (default; see `kt time --help`). Without --cert,
        /// a twin found with fft or vfft is re-checked with GMP (certificate checked in memory) before it is reported.
        #[arg(long, value_parser = parse_reduce, default_value = "auto")]
        reduce: Reduce,
    },
    /// Time one test per line of a file of pairs "K M" (T27): verdict and seconds of each, one thread. With
    /// --device gpu --digits N: 2,000 squarings of a batch on the graphics card after a warm-up, checked against
    /// GMP, in microseconds per squaring per number and the tests per second that stands for.
    Bench {
        /// Text file, one pair per line: K and M separated by a space; empty lines and lines starting with # are
        /// skipped.
        #[arg(long, required_unless_present = "digits")]
        file: Option<PathBuf>,
        /// minus: the LLR test of K*2^M - 1; plus: the Proth test of K*2^M + 1; fermat: the checked Fermat test
        /// to base 3 of K*2^M - 1 (with --reduce vfft only; "prime" then means probable prime).
        #[arg(long, value_parser = parse_side, required_unless_present = "digits")]
        side: Option<Side>,
        /// cpu (default): the tests of --file on the processor; gpu: the card's squarings at --digits (of
        /// K*2^M + 1 with --side plus, else of K*2^M - 1).
        #[arg(long, value_parser = ["cpu", "gpu"], default_value = "cpu")]
        device: String,
        /// With --device gpu: the size in decimal digits.
        #[arg(long, conflicts_with = "file")]
        digits: Option<u64>,
        /// With --device gpu: the graphics card's number in `kt devices`.
        #[arg(long = "card", requires = "digits", default_value_t = 0)]
        card_index: usize,
        /// Squaring and reduction: special, generic, fft, vfft or auto (see `kt time --help`; auto is resolved on
        /// the first pair). With vfft the pairs are tested in groups of 8 in file order (4 with AVX2) and the
        /// seconds of a pair are its group's seconds per number.
        #[arg(long, value_parser = parse_reduce, default_value = "fft")]
        reduce: Reduce,
        #[command(flatten)]
        card: CardSettings,
    },
    /// Run only the sieve and print its stages.
    Sieve {
        #[command(subcommand)]
        mode: SieveMode,
    },
    /// Search for twins: sieve, test in seeded order, certificates, results JSON; the same --tag resumes.
    Hunt {
        #[command(subcommand)]
        mode: HuntMode,
    },
    /// List the graphics cards found (index, name, maker, memory).
    Devices {
        /// One JSON document instead of the lines: the cards, a note when there is none, the processor's threads
        /// and vector level.
        #[arg(long)]
        json: bool,
    },
    /// List the kinds of search that --kind takes: name, members (single, double, triple) and what is searched for.
    Kinds {
        /// One JSON document instead of the lines: each kind's plain name, members and their equations, proofs,
        /// devices and size limits.
        #[arg(long)]
        json: bool,
    },
    /// Check that a device computes right: with --device gpu the card's kernels against their model and GMP,
    /// and a short run of whole checked tests with one changed word. Exit code 1 on any failure or no card.
    Selftest {
        #[arg(long, value_parser = ["gpu"])]
        device: String,
        /// The card's number in `kt devices`.
        #[arg(long, default_value_t = 0)]
        card: usize,
        /// One JSON document on standard output at the end (passed or not, the error's code and message, the
        /// lines); the lines go to standard error as they come.
        #[arg(long)]
        json: bool,
    },
    /// Expected tests per find of a hunt, and with a rate (measured by a short trial, or given with --rate) the
    /// expected time per find and the chance of finds in a time, by P = 1 - exp(-t * rate / tests_per_find).
    /// Writes no file.
    Estimate {
        #[arg(long, value_parser = parse_kind, default_value = "twin", help = kind_help())]
        kind: &'static dyn Kind,
        #[command(flatten)]
        a: RecordArgs,
        /// Where the rate is measured: cpu (the processor's load trial, or threads / its test time), gpu (the
        /// card's batch trial after its check at the size) or auto (default: the faster of the two; the processor
        /// where no card is found).
        #[arg(long, value_parser = ["cpu", "gpu", "auto"], default_value = "auto")]
        device: String,
        /// The graphics card's number in `kt devices`.
        #[arg(long, default_value_t = 0)]
        card: usize,
        /// Processor threads (default: all logical CPUs).
        #[arg(long)]
        threads: Option<usize>,
        /// Sieve depth B the tests per find are worked out at (default: the depth the hunt's automatic rule
        /// would reach, predicted from two small sieve samples and the test time).
        #[arg(long, value_parser = parse_u64)]
        depth: Option<u64>,
        /// Tests per second to use instead of a trial (of the whole processor, or of the card with --device gpu).
        #[arg(long)]
        rate: Option<f64>,
        /// Measure no rate (the time per find and the chances are then not given). The test time of one test on
        /// one thread is still measured for the predicted depth unless --depth is given.
        #[arg(long)]
        no_trial: bool,
        /// The run time the chance of finds is given for (default: 1 day, 1 week and 30 days).
        #[arg(long)]
        hours: Option<f64>,
        /// The finds the chance is of (at least this many; default 1), and the target the depth rule works for;
        /// none: a hunt that runs until stopped.
        #[arg(long, value_parser = parse_finds)]
        finds: Option<Finds>,
        /// One JSON document instead of the lines (the measurements' lines go to standard error).
        #[arg(long)]
        json: bool,
    },
    /// List the hunts in a results folder: tag, kind, size, state (running, ended unexpectedly, stopped with its
    /// reason, finished, range used up, locked on another computer), tests done, finds and last activity.
    Hunts {
        /// Results folder (default as for `kt hunt`).
        #[arg(long)]
        results: Option<PathBuf>,
        /// One JSON document instead of the lines.
        #[arg(long)]
        json: bool,
    },
    /// The window: serves the front end's page on this computer only (127.0.0.1, with a random token in its
    /// address) and opens it in its own window (Microsoft Edge's app mode on Windows, else the default browser).
    /// Hunts started from it run as separate `kt hunt` processes and go on when the window is closed. A second
    /// `kt gui` opens the running one.
    Gui {
        /// The port to listen on (default: a free one).
        #[arg(long, default_value_t = 0)]
        port: u16,
        /// Do not open a window; only print the address (for example to open it through an SSH tunnel).
        #[arg(long)]
        no_open: bool,
        /// Results folder of the window (default: Documents\kt-results on Windows, ~/kt-results elsewhere).
        #[arg(long)]
        results: Option<PathBuf>,
        /// End the server this many minutes after the last page closed (0: never). Hunts go on.
        #[arg(long, default_value_t = 10.0)]
        idle_minutes: f64,
    },
}

/// The card's arithmetic for `kt bench --device gpu`: each setting given replaces that of the card's table (sizes
/// above the table are refused).
#[derive(Args, Clone, Debug)]
struct CardSettings {
    /// With --device gpu: stages of the outer passes, outermost first (at most two), e.g. 4 or 3,3.
    #[arg(long, value_delimiter = ',', requires = "digits")]
    outer: Option<Vec<u32>>,
    /// With --device gpu: stages done in local memory (outer and local stages make the length).
    #[arg(long, requires = "digits")]
    local: Option<u32>,
    /// With --device gpu: work-group size of the local kernel.
    #[arg(long, requires = "digits")]
    lwg: Option<usize>,
    /// With --device gpu: numbers per batch.
    #[arg(long, requires = "digits")]
    batch: Option<usize>,
    /// With --device gpu: the joined kernels' columns per work group.
    #[arg(long, requires = "digits")]
    jw: Option<usize>,
    /// With --device gpu: the joined kernels' digits per fold item.
    #[arg(long, requires = "digits")]
    jlb: Option<usize>,
    /// With --device gpu: the joined kernels' threads per group.
    #[arg(long, requires = "digits")]
    jlwg: Option<usize>,
    /// With --device gpu: the joined kernels' coefficients per rebuild item.
    #[arg(long, requires = "digits")]
    jtj: Option<usize>,
    /// With --device gpu: squarings per timed run.
    #[arg(long, requires = "digits", default_value_t = 2000)]
    squarings: u32,
    /// With --device gpu: primes of the transform, 2 (21 bits per digit, the two-prime rows) or 3 (30 bits per
    /// digit, the three-prime rows). Without it, the table's choice: three primes where they halve the length and
    /// above the two-prime rows.
    #[arg(long, requires = "digits")]
    primes: Option<u32>,
}

impl CardSettings {
    fn tuning(&self) -> kt_gpu::arith::Tuning {
        kt_gpu::arith::Tuning {
            primes: self.primes,
            d: None,
            outer: self.outer.clone(),
            local: self.local,
            lwg: self.lwg,
            batch: self.batch,
            jw: self.jw,
            jlb: self.jlb,
            jlwg: self.jlwg,
            jtj: self.jtj,
        }
    }
}

#[derive(Args, Clone)]
struct RecordArgs {
    #[arg(long)]
    digits: u64,
    /// Bits of the odd K.
    #[arg(long, default_value_t = 40)]
    k_bits: u32,
    /// Number of odd K in the range (default: about 20 expected twins, at most 10^9).
    #[arg(long, value_parser = parse_u64)]
    k_count: Option<u64>,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// Size m so that every K of the range gives exactly --digits digits on both sides (without it, m is sized
    /// for the largest K and smaller K can give one digit less).
    #[arg(long)]
    exact_digits: bool,
}

#[derive(Args, Clone)]
struct FamilyArgs {
    /// k as a number, or table:D for the run 1 best k of D digits.
    #[arg(long)]
    k: String,
    #[arg(long)]
    digits: u64,
    #[arg(long, value_parser = parse_u64)]
    c_lo: Option<u64>,
    #[arg(long, value_parser = parse_u64)]
    c_hi: Option<u64>,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// File with the table k (default: the table built into the program, results/kt_record.json of the
    /// repository).
    #[arg(long)]
    table_file: Option<PathBuf>,
}

#[derive(Args, Clone)]
struct SieveOpts {
    /// Sieve bound: a number (1e9, 2^30, 1000000) or auto.
    #[arg(long, value_parser = parse_depth)]
    to: DepthRule,
    #[arg(long)]
    threads: Option<usize>,
    #[arg(long, value_parser = parse_kind, default_value = "twin", help = kind_help())]
    kind: &'static dyn Kind,
    /// Under auto: the twins the hunt will want (a removed pair is worth a test only if it would be tested).
    #[arg(long, value_parser = parse_twins)]
    twins: Option<u64>,
    /// Under auto, for a kind of single primes: the primes the hunt will want (as --twins for twins).
    #[arg(long, value_parser = parse_primes, conflicts_with = "twins")]
    primes: Option<u64>,
    /// Under auto, for any kind (the only target of the pair, triple, chain and bi-twin kinds): the finds the hunt
    /// will want (as --twins for twins).
    #[arg(long, value_parser = parse_finds, conflicts_with_all = ["twins", "primes"])]
    finds: Option<Finds>,
    /// Under auto, with no --twins: the hunt's time budget in minutes.
    #[arg(long)]
    minutes: Option<f64>,
    /// Under auto: the reduction the test time is measured with, as in `kt hunt --reduce` (default auto, resolved
    /// on the first candidate as a new hunt tag would be), so the depth matches a hunt at the same size.
    #[arg(long, value_parser = parse_reduce, default_value = "auto")]
    reduce: Reduce,
}

#[derive(Subcommand)]
enum SieveMode {
    Record {
        #[command(flatten)]
        a: RecordArgs,
        #[command(flatten)]
        o: SieveOpts,
    },
    Family {
        #[command(flatten)]
        a: FamilyArgs,
        #[command(flatten)]
        o: SieveOpts,
    },
}

#[derive(Args, Clone)]
struct HuntOpts {
    /// Sieve bound: a number (1e9, 2^30) or auto.
    #[arg(long, value_parser = parse_depth, default_value = "auto")]
    depth: DepthRule,
    /// Worker threads (default: all logical CPUs).
    #[arg(long)]
    threads: Option<usize>,
    #[arg(long, value_parser = parse_kind, default_value = "twin", help = kind_help())]
    kind: &'static dyn Kind,
    /// Stop when this many proven twins are recorded (all sessions of the tag). Default 1, or no twin target
    /// when --minutes or --max-tests is given. Must be at least 1.
    #[arg(long, value_parser = parse_twins)]
    twins: Option<u64>,
    /// For a kind of single primes (--kind riesel or proth): stop when this many proven primes are recorded, as
    /// --twins does for twins. Default 1, or no target when --minutes or --max-tests is given.
    #[arg(long, value_parser = parse_primes, conflicts_with = "twins")]
    primes: Option<u64>,
    /// For any kind (the only target of the pair, triple, chain and bi-twin kinds of `kt kinds`): stop when this
    /// many proven finds are recorded, as --twins does for twins. Default 1, or no target when --minutes or
    /// --max-tests is given. none: no target at all, so the hunt runs until it is stopped (Ctrl+C, the control
    /// file, --minutes or --max-tests), going on in the next window of K as --next-window says.
    #[arg(long, value_parser = parse_finds, conflicts_with_all = ["twins", "primes"])]
    finds: Option<Finds>,
    /// Stop after this many minutes of this session, counted from its start: the timing and sieve time of a new
    /// tag are included.
    #[arg(long)]
    minutes: Option<f64>,
    /// Stop after exactly this many -1 tests in total (for another kind than twin: tests of its first member).
    #[arg(long, value_parser = parse_u64)]
    max_tests: Option<u64>,
    /// Name of the record (<results folder>/<tag>.json); an existing tag is resumed.
    #[arg(long)]
    tag: Option<String>,
    /// Results folder. Default: the folder in the environment variable KT_RESULTS if set; else, for a program
    /// built and run inside its repository, results/stage2 there; else kt-results in the current folder.
    #[arg(long)]
    results: Option<PathBuf>,
    /// Candidates per batch (default: about 10 s of wall time, threads x 10 / t_test, within [threads, 4096]).
    #[arg(long)]
    batch: Option<usize>,
    /// Squaring and reduction: special (GMP squaring, K*2^m = -/+1 mod N), generic (GMP), fft (own FFT squaring,
    /// then Montgomery reduction for K < 2^64, special reduction for larger K), vfft (each thread tests 8
    /// candidates at once in digit form with AVX-512, 4 with AVX2; the +1 side with special) or auto (default,
    /// chosen once for a new tag: vfft for a record hunt where the CPU and the size allow it, else the faster of
    /// special and fft on one thread). Stored in the
    /// record; a resumed tag must use the same method (auto keeps the stored one without timing again).
    #[arg(long, value_parser = parse_reduce, default_value = "auto")]
    reduce: Reduce,
    /// The order of the tests: plain (the LLR test on the -1 side, with spot checks for fft and vfft), checked
    /// (with vfft on the processor, or on the graphics card: first a Fermat test whose every squaring is covered
    /// by the Gerbicz check, the LLR test only for probable primes; no spot checks) or auto (default: the stored
    /// order of an existing tag; for a new one checked with vfft and plain otherwise). Stored in the record; a
    /// resumed tag must use the same order.
    #[arg(long, value_parser = parse_chain, default_value = "auto")]
    chain: Chain,
    /// Plain order with fft or vfft: test again with special about 1 in N of the -1 composites (those at test positions divisible by
    /// N); a disagreement stops the hunt. 0 turns spot checks off. (Every +1 composite after a prime -1 side is
    /// re-tested with special whatever N is.)
    #[arg(long, value_parser = parse_u64, default_value = "100")]
    spot_check: u64,
    /// on: a new record hunt that auto gives to vfft first runs a load trial of about four seconds (8 or 4
    /// candidates per thread, on all threads or half of them, all working at once) and tests with the fastest
    /// setting; the sieve keeps all threads. The choice is stored in the record and kept when the tag is
    /// resumed. --threads or KT_SIMD set by the user are obeyed and switch the trial and a stored choice off.
    /// on is the default (T48). off: all threads test at the level of KT_SIMD.
    #[arg(long, value_parser = ["on", "off"], default_value = "on")]
    load_trial: String,
    /// Where the -1 tests run. auto (default): the graphics card where one is found, the hunt is one it can run (as
    /// for gpu), it passes its check and it makes more tests per second in its batch trial than the processor in
    /// its load trial; otherwise the processor, and one line says why. cpu: the processor. gpu: the graphics card
    /// that --card names, for record hunts in the checked order inside the card's table (5000 to about 75,700,000
    /// digits, K below 2^47); the card's kernels are checked at the hunt's size and a short batch trial picks the
    /// batch and gives the test time the sieve depth is set by; no card, or a failed check, is an error. The device
    /// may change when a tag is resumed.
    #[arg(long, value_parser = ["cpu", "gpu", "auto"], default_value = "auto")]
    device: String,
    /// With --device gpu or auto: the graphics card's number in `kt devices`. A number with no card is an error.
    #[arg(long, default_value_t = 0)]
    card: usize,
    /// Record hunts: what the hunt does when every survivor of its window of K is tested and no target or cap is
    /// reached. on: it sieves the next window (as many odd K of --k-bits bits, next to the windows before it: first
    /// upwards, then downwards from the first window; to the first window's depth) and goes on with the same tag
    /// and record. off: it stops with "survivors exhausted". auto (default): on, unless --k-count is given. May
    /// change when a tag is resumed. Family hunts have one range of c.
    #[arg(long, value_parser = ["auto", "on", "off"], default_value = "auto")]
    next_window: String,
    /// text (default): the lines for people on standard output. json: one JSON object per line on standard output
    /// for every event of the hunt (see docs/PROGRESS_JSON.md), and the lines for people on standard error. Either
    /// way the hunt keeps <results>/<tag>.status.json up to date and stops when `stop` is written into
    /// <results>/<tag>.control.
    #[arg(long, value_parser = ["text", "json"], default_value = "text")]
    progress: String,
}

#[derive(Subcommand)]
enum HuntMode {
    Record {
        #[command(flatten)]
        a: RecordArgs,
        #[command(flatten)]
        o: HuntOpts,
    },
    Family {
        #[command(flatten)]
        a: FamilyArgs,
        #[command(flatten)]
        o: HuntOpts,
    },
}

/// A u64 written as 123, 1e9, 2.5e6, 2^30 or 10^12.
fn parse_u64(s: &str) -> Result<u64, String> {
    let s = s.trim().replace('_', "");
    if let Some((b, e)) = s.split_once('^') {
        let b: u64 = b.parse().map_err(|_| format!("bad number {s}"))?;
        let e: u32 = e.parse().map_err(|_| format!("bad number {s}"))?;
        return b.checked_pow(e).ok_or_else(|| format!("{s} does not fit in 64 bits"));
    }
    if let Ok(v) = s.parse::<u64>() {
        return Ok(v);
    }
    let f: f64 = s.parse().map_err(|_| format!("bad number {s}"))?;
    if !(0.0..1.8e19).contains(&f) || f.fract() != 0.0 {
        return Err(format!("{s} is not a whole number in range"));
    }
    Ok(f as u64)
}

/// --twins: a twin target of at least 1. Zero would stop a hunt before its first test, so it is refused.
fn parse_twins(s: &str) -> Result<u64, String> {
    match parse_u64(s)? {
        0 => Err("--twins must be at least 1; for a run with no twin target use --max-tests or --minutes".into()),
        n => Ok(n),
    }
}

/// --primes: a target of at least 1, as --twins.
fn parse_primes(s: &str) -> Result<u64, String> {
    match parse_u64(s)? {
        0 => Err("--primes must be at least 1; for a run with no target use --max-tests or --minutes".into()),
        n => Ok(n),
    }
}

/// The value of --finds: a target of finds, or none (no target: the hunt runs until stopped).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Finds {
    Count(u64),
    Unlimited,
}

impl Finds {
    /// The target, if one is set.
    fn count(self) -> Option<u64> {
        match self {
            Finds::Count(n) => Some(n),
            Finds::Unlimited => None,
        }
    }
}

/// --finds: a target of at least 1, as --twins, or none for no target.
fn parse_finds(s: &str) -> Result<Finds, String> {
    if s.trim().eq_ignore_ascii_case("none") {
        return Ok(Finds::Unlimited);
    }
    match parse_u64(s)? {
        0 => Err("--finds must be at least 1; for a run with no target use --finds none, --max-tests or --minutes".into()),
        n => Ok(Finds::Count(n)),
    }
}

/// --kind: a name from the registry ([`kt_core::kind::KINDS`]).
fn parse_kind(s: &str) -> Result<&'static dyn Kind, String> {
    kt_core::kind::by_name(s.trim())
}

/// The help of --kind, built from the registry so that it names every kind.
fn kind_help() -> String {
    let names: Vec<&str> = kt_core::kind::KINDS.iter().map(|k| k.name()).collect();
    format!(
        "What is searched for: {} (default twin). twin: twin primes K*2^m -/+ 1; the others: see `kt kinds`. A tag \
         is resumed only with its own kind",
        names.join(", ")
    )
}

/// The target of finds from --twins, --primes and --finds: --twins for a kind whose finds are twins, --primes for
/// one whose finds are primes, --finds for any kind; --twins and --primes are refused for the other kinds.
fn finds_target(kind: &dyn Kind, twins: Option<u64>, primes: Option<u64>, finds: Option<u64>) -> Result<Option<u64>, String> {
    let many = kind.words().1;
    let own = match many {
        "twins" => "--twins or --finds",
        "primes" => "--primes or --finds",
        _ => "--finds",
    };
    match (twins, primes) {
        (Some(_), _) if many != "twins" => Err(format!("kind {} finds {many}: use {own}, not --twins", kind.name())),
        (_, Some(_)) if many != "primes" => Err(format!("kind {} finds {many}: use {own}, not --primes", kind.name())),
        (t, p) => Ok(t.or(p).or(finds)),
    }
}

/// The lines of `kt kinds`: name, members as a size word and as forms, and the description, in columns as wide
/// as their longest entry.
fn kinds_text() -> String {
    let kinds = kt_core::kind::KINDS;
    let forms = |k: &dyn Kind| k.members().iter().map(|mb| mb.label()).collect::<Vec<_>>().join(", ");
    let size = |k: &dyn Kind| kt_core::kind::size_word(k.members().len());
    let wide = |f: &dyn Fn(&dyn Kind) -> usize| kinds.iter().map(|&k| f(k)).max().unwrap_or(0);
    let (w0, w1, w2) = (wide(&|k| k.name().len()), wide(&|k| size(k).len()), wide(&|k| forms(k).len()));
    kinds
        .iter()
        .map(|&k| format!("{:<w0$} {:<w1$} {:<w2$} {}\n", k.name(), size(k), forms(k), k.description()))
        .collect()
}

fn parse_depth(s: &str) -> Result<DepthRule, String> {
    if s.eq_ignore_ascii_case("auto") {
        Ok(DepthRule::Auto)
    } else {
        parse_u64(s).map(DepthRule::Fixed)
    }
}

fn parse_reduce(s: &str) -> Result<Reduce, String> {
    Reduce::parse(s.trim())
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Side {
    Minus,
    Plus,
    Fermat,
}

fn parse_side(s: &str) -> Result<Side, String> {
    match s.trim() {
        "minus" | "-1" => Ok(Side::Minus),
        "plus" | "+1" => Ok(Side::Plus),
        "fermat" => Ok(Side::Fermat),
        _ => Err(format!("bad side {s}: use minus, plus or fermat")),
    }
}

fn parse_chain(s: &str) -> Result<Chain, String> {
    Chain::parse(s.trim())
}

fn parse_int(s: &str) -> Result<Integer, String> {
    s.trim().parse::<Integer>().map_err(|e| format!("bad number {s}: {e}"))
}

fn threads_or_all(t: Option<usize>) -> usize {
    t.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
}

fn record_target(a: &RecordArgs) -> Target {
    Target { mode: ModeSpec::Record { k_bits: a.k_bits, k_count: a.k_count, exact: a.exact_digits }, digits: a.digits, seed: a.seed }
}

fn family_target(a: &FamilyArgs) -> Result<Target, String> {
    let k = match a.k.strip_prefix("table:") {
        Some(d) => {
            let d: u64 = d.parse().map_err(|_| format!("bad table size {d}"))?;
            match &a.table_file {
                Some(file) => search::table_k(file, d)?,
                None => search::table_k_text(TABLE_FILE, "the built-in table (results/kt_record.json)", d)?,
            }
        }
        None => parse_int(&a.k)?,
    };
    Ok(Target {
        mode: ModeSpec::Family { k, label: a.k.clone(), c_lo: a.c_lo, c_hi: a.c_hi },
        digits: a.digits,
        seed: a.seed,
    })
}

fn cmd_time(digits: u64, k: Option<String>, reduce: Reduce) -> Result<(), String> {
    let k = k.map(|s| parse_int(&s)).transpose()?;
    let rep = search::time_size(k.as_ref(), digits, reduce)?;
    let f = &rep.forms[0];
    let how = if reduce == Reduce::Auto {
        format!("{} reduction (auto)", rep.reduce.name())
    } else {
        format!("{} reduction", rep.reduce.name())
    };
    println!("{} digits: K = {} (and {} more K), m = {}, {how}", f.digits(), f.k, rep.forms.len() - 1, f.m);
    println!("LLR   median {:.6} s  ({:?})", rep.llr_median(), rep.llr);
    println!("Proth median {:.6} s  ({:?})", rep.proth_median(), rep.proth);
    if rep.reduce == Reduce::Vfft {
        println!("vfft: groups of {} numbers on one thread; the seconds are per number", search::group_of(rep.reduce));
    }
    if matches!(rep.reduce, Reduce::Fft | Reduce::Vfft) {
        println!("vector level of the FFT passes: {:?} (KT_SIMD)", kt_core::fftsq::simd_chosen());
        let s = &rep.stats;
        println!("FFT squarings {}, fallbacks {}, largest error {:.4}", s.fft_squarings, s.fft_fallbacks, s.max_error);
    }
    Ok(())
}

/// The pairs of a bench file: "K M" per line.
fn read_pairs(text: &str) -> Result<Vec<Form>, String> {
    let mut forms = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split_whitespace();
        let (Some(k), Some(m), None) = (it.next(), it.next(), it.next()) else {
            return Err(format!("line {}: expected \"K M\", got {line:?}", i + 1));
        };
        let m: u32 = m.parse().map_err(|_| format!("line {}: bad M {m}", i + 1))?;
        let form = Form::normalise(parse_int(k)?, m)?;
        form.check_proth_range()?;
        forms.push(form);
    }
    if forms.is_empty() {
        return Err("no pairs in the file".into());
    }
    Ok(forms)
}

/// The tests of `kt bench` on one thread, in file order: (prime, seconds) per pair and the summed counts. With a
/// resolved Vfft the pairs are tested in groups of the file's order (8, or 4 with AVX2; the last group may be a
/// part group, which takes as long as a full one) and a pair's seconds are its group's seconds per number.
fn bench_run(forms: &[Form], side: Side, reduce: Reduce) -> Result<(Vec<(bool, f64)>, ArithStats), String> {
    let mut stats = ArithStats::default();
    let mut out = Vec::new();
    if side == Side::Fermat && reduce != Reduce::Vfft {
        return Err("--side fermat (the checked Fermat test) needs --reduce vfft".into());
    }
    let group = if reduce == Reduce::Vfft { vfft_lanes().unwrap_or(1) } else { 1 };
    for g in forms.chunks(group) {
        let t = std::time::Instant::now();
        let verdicts: Vec<(bool, ArithStats)> = match (reduce, side) {
            (_, Side::Fermat) => fermat_batch(g)?.into_iter().map(|(r, st)| (r.probable_prime, st)).collect(),
            (Reduce::Vfft, Side::Minus) => llr_batch(g)?.into_iter().map(|(r, st)| (r.prime, st)).collect(),
            (Reduce::Vfft, Side::Plus) => proth_batch(g)?.into_iter().map(|(r, st)| (r.prime, st)).collect(),
            (_, Side::Minus) => vec![llr_with_stats(&g[0], reduce).map(|(r, st)| (r.prime, st))?],
            (_, Side::Plus) => vec![proth_with_stats(&g[0], reduce).map(|(r, st)| (r.prime, st))?],
        };
        let secs = t.elapsed().as_secs_f64() / g.len() as f64;
        for (prime, st) in verdicts {
            stats.add(&st);
            out.push((prime, secs));
        }
    }
    Ok((out, stats))
}

fn cmd_bench(file: &Path, side: Side, reduce: Reduce) -> Result<(), String> {
    let text = std::fs::read_to_string(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let forms = read_pairs(&text)?;
    let reduce = if reduce == Reduce::Auto { resolve_auto(&forms[0]) } else { reduce };
    let sign = match side {
        Side::Minus => "-1",
        Side::Plus => "+1",
        Side::Fermat => "-1 Fermat",
    };
    let (out, stats) = bench_run(&forms, side, reduce)?;
    for (form, (prime, secs)) in forms.iter().zip(&out) {
        println!("{} {} {sign} {} {secs:.6}", form.k, form.m, if *prime { "prime" } else { "composite" });
    }
    let total: f64 = out.iter().map(|o| o.1).sum();
    println!(
        "bench: {} tests ({sign}, {} reduction), {} prime, {total:.6} s in tests, {:.6} s per test",
        forms.len(),
        reduce.name(),
        out.iter().filter(|o| o.0).count(),
        total / forms.len() as f64
    );
    if reduce == Reduce::Vfft {
        let w = vfft_lanes().unwrap_or(1);
        println!(
            "vfft: groups of {w} in file order, {} full and a last group of {} (a part group takes as long as a \
             full one); seconds are per number of a group",
            forms.len() / w,
            forms.len() % w
        );
    }
    if matches!(reduce, Reduce::Fft | Reduce::Vfft) {
        println!(
            "{}: {:?} passes, {} squarings, {} fallbacks, largest error {:.4}",
            reduce.name(),
            kt_core::fftsq::simd_chosen(),
            stats.fft_squarings,
            stats.fft_fallbacks,
            stats.max_error
        );
    }
    if side == Side::Fermat {
        println!(
            "checked: \"prime\" above means probable prime; {} Gerbicz checks, {} failed",
            stats.gerbicz_checks, stats.gerbicz_failures
        );
    }
    Ok(())
}

fn cmd_devices() -> Result<(), String> {
    let cards = kt_gpu::devices();
    if cards.is_empty() {
        println!("{}", kt_gpu::card::NO_CARD);
    }
    for (i, c) in cards.iter().enumerate() {
        println!("card {i}: {} ({}), {} MB", c.name, c.vendor, c.memory_bytes >> 20);
    }
    Ok(())
}

/// `kt selftest --device gpu`; with `json` the lines go to standard error as they come and one JSON document ends
/// standard output: passed or not, the seconds, the lines, and on a failure the error's code and message.
fn cmd_selftest(card: usize, json_out: bool) -> Result<(), String> {
    let t = std::time::Instant::now();
    let mut lines = Vec::new();
    let r = kt_gpu::selftest::selftest(card, threads_or_all(None), &mut |line| {
        if json_out {
            eprintln!("{line}");
            lines.push(line);
        } else {
            println!("{line}");
        }
    })
    .map_err(|e| format!("self-test of the graphics card failed: {e}"));
    let secs = t.elapsed().as_secs_f64();
    if json_out {
        print_json(&json!({
            "v": kt_core::progress::FORMAT,
            "device": "gpu",
            "card": card,
            "passed": r.is_ok(),
            "seconds": secs,
            "lines": lines,
            "error": r.as_ref().err().map(|e| json!({ "code": kt_core::progress::error_code(e), "message": e })),
        }))?;
    }
    r?;
    if !json_out {
        println!("self-test passed ({secs:.1} s)");
    }
    Ok(())
}

fn cmd_bench_gpu(digits: u64, card: &CardSettings, index: usize, plus: bool) -> Result<(), String> {
    let b = kt_gpu::selftest::bench_signed(index, digits, &card.tuning(), card.squarings, plus)?;
    let sign = if plus { "K*2^m+1" } else { "K*2^m-1" };
    println!("{}: {sign}, K = {}, m = {} ({} digits), batch {}", b.card, b.k, b.m, b.digits, b.batch);
    println!("arithmetic: {}", b.arith);
    println!(
        "bench gpu: {:.4} microseconds per squaring per number (median of 3 runs of {} squarings, checked against GMP); \
         {:.3} tests per second from the squarings alone",
        b.us_per_squaring, b.squarings, b.tests_per_s
    );
    Ok(())
}

fn cmd_test(k: &str, m: u32, cert: Option<PathBuf>, reduce: Reduce) -> Result<(), String> {
    let form = Form::normalise(parse_int(k)?, m)?;
    form.check_proth_range()?;
    let reduce = match reduce {
        Reduce::Auto => {
            let r = resolve_auto(&form);
            println!("reduce auto: {}", r.name());
            r
        }
        r => r,
    };
    let t = std::time::Instant::now();
    let l = llr_with(&form, reduce)?;
    let p = proth_with(&form, reduce)?;
    let secs = t.elapsed().as_secs_f64();
    println!("K = {}, m = {} ({} digits)", form.k, form.m, form.digits());
    println!("K*2^m-1: {} (LLR, x = {})", if l.prime { "prime" } else { "composite" }, l.x);
    println!("K*2^m+1: {} (Proth, a = {})", if p.prime { "prime" } else { "composite" }, p.base);
    println!("{}", pair_verdict(&form, l, p, secs, cert.as_deref(), reduce)?);
    Ok(())
}

/// The verdict line of `kt test`. On a twin with `cert`, the certificate is written, read back and re-checked. On a
/// twin found with fft and no `cert`, the certificate is built in memory and re-checked with GMP
/// (`verify_certificate`) before the pair is called twin primes; a failed re-check is an error.
fn pair_verdict(
    form: &Form,
    l: LlrResult,
    p: ProthResult,
    secs: f64,
    cert: Option<&Path>,
    reduce: Reduce,
) -> Result<String, String> {
    if !(l.prime && p.prime) {
        return Ok("verdict: not a twin pair".into());
    }
    Ok(match cert {
        Some(path) => {
            search::prove_twin(form, p.base, l.x, secs, path)?;
            format!("verdict: twin primes, proven; certificate {} written and re-checked", path.display())
        }
        None if matches!(reduce, Reduce::Fft | Reduce::Vfft) => {
            if !verify_certificate(&Certificate::new(form, p.base, l.x, secs)) {
                return Err(format!(
                    "{} found K*2^m -/+ 1 prime (a = {}, x = {}) but the GMP re-check of that certificate failed",
                    reduce.name(),
                    p.base,
                    l.x
                ));
            }
            "verdict: twin primes, re-checked with GMP (certificate checked in memory; none written, use --cert FILE)"
                .into()
        }
        None => "verdict: twin primes (both tests passed; no certificate written, use --cert FILE)".into(),
    })
}

fn cmd_sieve(t: Target, o: &SieveOpts) -> Result<(), String> {
    let threads = threads_or_all(o.threads);
    let plan = search::plan_for(&t, o.kind)?;
    println!("{}", plan.describe());
    let need = match (finds_target(o.kind, o.twins, o.primes, o.finds.and_then(Finds::count))?, o.minutes) {
        (Some(n), _) => Need::Twins(n),
        (None, _) if o.finds == Some(Finds::Unlimited) => Need::All,
        (None, Some(x)) => Need::Seconds(x * 60.0),
        (None, None) => Need::All,
    };
    let rep = search::sieve_only_for(&t, o.kind, o.to, threads, need, o.reduce, &mut |s| println!("{}", s.line_for(o.kind)))?;
    if let Some(r) = rep.reduce {
        let how = if o.reduce == Reduce::Auto { format!("{} (auto)", r.name()) } else { r.name().to_string() };
        println!("t_test = {:.6} s with {how} reduction (median of {:?})", rep.t_test, rep.t_samples);
    }
    println!(
        "depth {}: {} survivors of {} ({} threads), expected {:.1} tests per {}",
        rep.depth,
        rep.survivors,
        plan.candidates,
        threads,
        rep.expected_tests_per_twin,
        o.kind.words().0
    );
    Ok(())
}

/// Why a hunt cannot run on the card, before any card is looked for: a family hunt, the plain order (or a
/// reduction that has no checked order), a size outside the card's table. `existing`: the tag's record, if resumed.
fn card_refusal(cfg: &HuntConfig, plan: &search::Plan, existing: Option<&HuntRecord>) -> Result<Option<String>, String> {
    if plan.is_family() {
        return Ok(Some("family hunts run on the processor only (their K = k*c^2 is too large for the card)".into()));
    }
    let plain = existing.is_some_and(|r| r.settings.chain != Chain::Checked.name());
    if plain || cfg.chain == Chain::Plain || !matches!(cfg.reduce, Reduce::Auto | Reduce::Vfft) {
        return Ok(Some(
            "the card runs the checked order only (--chain checked or auto, with --reduce vfft or auto); this hunt's \
             order is plain"
                .into(),
        ));
    }
    let (first, last) = (plan.form_of(plan.candidate(0))?, plan.form_of(plan.candidate(plan.candidates - 1))?);
    if kt_gpu::arith_for(&first).is_none() || kt_gpu::arith_for(&last).is_none() {
        let top = Form { k: last.k.clone(), m: kt_gpu::arith::largest_m() }.digits();
        return Ok(Some(format!(
            "{} digits (K of up to {} bits) is outside the card's table, which covers 5000 digits to {top} digits \
             with K below 2^{}",
            plan.digits,
            last.k.significant_bits(),
            kt_gpu::arith::K_BITS
        )));
    }
    Ok(None)
}

/// The processor's whole tests per second in its load trial for this hunt (the tag's stored trial, or a new one),
/// or None where its trial does not run (threads or vector level set by the user, or no kernel for the size).
fn processor_rate(cfg: &HuntConfig, plan: &search::Plan, existing: Option<&HuntRecord>) -> Option<f64> {
    let m = f64::from(plan.form_of(plan.candidate(0)).ok()?.m);
    let trial = match existing {
        Some(r) => r.trial.clone()?,
        None if cfg.lane_trial => {
            let t = search::load_trial(plan, cfg.threads, cfg.trial_secs).ok()?;
            for line in t.lines() {
                human(&format!("[{}] {line}", cfg.tag));
            }
            t
        }
        None => return None,
    };
    emit(
        "trial",
        json!({
            "device": "cpu",
            "rows": trial.rows.iter().map(|r| json!({
                "simd": r.simd, "lanes": r.lanes, "threads": r.threads, "squarings_per_second": r.rate,
            })).collect::<Vec<_>>(),
            "chosen": trial.chosen,
            "kept": existing.is_some(),
            "tests_per_second": trial.rows.get(trial.chosen).map(|r| r.rate / m),
        }),
    );
    Some(trial.rows.get(trial.chosen)?.rate / m)
}

/// The card for a hunt (`--device gpu` with `required`, `--device auto` without): the refusals of
/// [`card_refusal`], card number `index` found and opened, its kernels checked at the hunt's size, the batch trial
/// (or the tag's stored one for a card of this name) and the device with the trial's batch; `cfg` gets the report
/// and the checked order. With `required` every reason not to use the card is an error; without, the hunt says why
/// and runs on the processor (None), as it does when the processor is faster in its load trial. The second value
/// says why the device was chosen (the `device` event's `why`).
fn card_for_hunt(cfg: &mut HuntConfig, required: bool, index: usize) -> Result<(Option<CardDevice>, String), String> {
    let tag = cfg.tag.clone();
    let plan = search::plan_for(&cfg.target, cfg.kind)?;
    let path = cfg.results.join(format!("{tag}.json"));
    let existing = if path.exists() { Some(search::read_record(&path)?) } else { None };
    let not_used = |why: String| -> Result<(Option<CardDevice>, String), String> {
        if required {
            Err(format!("--device gpu: {why}; use --device cpu"))
        } else {
            human(&format!("[{tag}] --device auto: {why}; the hunt runs on the processor"));
            Ok((None, why))
        }
    };
    if !required && kt_gpu::devices().is_empty() {
        return not_used(kt_gpu::card::NO_CARD.into());
    }
    if let Some(why) = card_refusal(cfg, &plan, existing.as_ref())? {
        return not_used(why);
    }
    let form = plan.form_of(plan.candidate(0))?;
    let plus = !plan.first().is_minus();
    let mut card = match kt_gpu::Card::open(index) {
        Ok(c) => c,
        Err(e) if required => return Err(e),
        Err(e) => return not_used(e),
    };
    let name = card.info().name.clone();
    if let Err(e) = kt_gpu::selftest::kernels_for_size_signed(&mut card, form.m, plus, &mut |line| human(&format!("[{tag}] {line}"))) {
        return not_used(format!("the graphics card {name} failed its check at the hunt's size ({e})"));
    }
    // The arithmetic the table gives the size; a trial stored in another (a tag made before the table changed) is
    // run again. Verdicts do not depend on the arithmetic, and a part batch holds its residues as numbers.
    let arith = kt_gpu::trial::describe(&kt_gpu::arith_for(&form).ok_or("the size is outside the card's table")?);
    human(&format!("[{tag}] the card's arithmetic at this size: {arith}"));
    let stored = match existing.as_ref().and_then(|r| r.device.clone()).filter(|d| d.name == name) {
        Some(r) if r.arith != arith => {
            human(&format!(
                "[{tag}] the card's arithmetic has changed since this tag's batch trial ({}); the batch trial is run again",
                r.arith
            ));
            None
        }
        stored => stored,
    };
    let kept = stored.is_some();
    let report = match stored {
        Some(r) => {
            human(&format!("[{tag}] the batch trial of this tag on {name} is kept: batch {}, {:.3} tests/s", r.batch, r.tests_per_second));
            r
        }
        None => {
            let r = match kt_gpu::trial::batch_trial_signed(&mut card, &form, plus, 1.0) {
                Ok(r) => r,
                Err(e) if required => return Err(e),
                Err(e) => return not_used(format!("the graphics card {name} failed its batch trial ({e})")),
            };
            for &(b, rate) in &r.trial {
                let taken = if b == r.batch { "  <- taken" } else { "" };
                human(&format!("[{tag}] batch trial on {name}: batch {b}: {rate:.3} tests/s{taken}"));
            }
            r
        }
    };
    emit(
        "trial",
        json!({
            "device": "gpu",
            "name": name,
            "card": index,
            "arith": arith,
            "rows": report.trial.iter().map(|&(b, r)| json!({ "batch": b, "tests_per_second": r })).collect::<Vec<_>>(),
            "batch": report.batch,
            "tests_per_second": report.tests_per_second,
            "kept": kept,
        }),
    );
    let why = if required {
        "asked for (--device gpu)".to_string()
    } else {
        let why = match processor_rate(cfg, &plan, existing.as_ref()) {
            Some(cpu) if cpu >= report.tests_per_second => {
                return not_used(format!(
                    "the processor makes {cpu:.3} tests/s in its load trial, the card {:.3} in its batch trial",
                    report.tests_per_second
                ));
            }
            Some(cpu) => format!(
                "the card makes {:.3} tests/s in its batch trial, the processor {cpu:.3} in its load trial",
                report.tests_per_second
            ),
            None => "the card passed its check; the processor's load trial does not run for this hunt".to_string(),
        };
        human(&format!("[{tag}] --device auto: the hunt runs on the graphics card {name}"));
        why
    };
    let fallback = kt_core::device::CpuDevice::new(cfg.threads, kt_core::fftsq::simd_in_use())?;
    let dev = CardDevice::new(card, fallback).with_batch(report.batch);
    if cfg.chain == Chain::Auto {
        cfg.chain = Chain::Checked;
    }
    cfg.device_report = Some(report);
    Ok((Some(dev), why))
}

/// The settings of a hunt as the `started` event gives them.
fn started_settings(t: &Target, o: &HuntOpts, threads: usize) -> serde_json::Value {
    let mut v = json!({
        "digits": t.digits,
        "seed": t.seed,
        "depth": match o.depth { DepthRule::Auto => json!("auto"), DepthRule::Fixed(b) => json!(b) },
        "threads": threads,
        "threads_given": o.threads.is_some(),
        "twins": o.twins,
        "primes": o.primes,
        "finds": match o.finds { Some(Finds::Count(n)) => json!(n), Some(Finds::Unlimited) => json!("none"), None => json!(null) },
        "minutes": o.minutes,
        "max_tests": o.max_tests,
        "batch": o.batch,
        "reduce": o.reduce.name(),
        "chain": o.chain.name(),
        "spot_check": o.spot_check,
        "load_trial": o.load_trial,
        "device": o.device,
        "card": o.card,
        "next_window": o.next_window,
    });
    match &t.mode {
        ModeSpec::Record { k_bits, k_count, exact } => {
            v["mode"] = json!("record");
            v["k_bits"] = json!(k_bits);
            v["k_count"] = json!(k_count);
            v["exact_digits"] = json!(exact);
        }
        ModeSpec::Family { label, c_lo, c_hi, .. } => {
            v["mode"] = json!("family");
            v["k"] = json!(label);
            v["c_lo"] = json!(c_lo);
            v["c_hi"] = json!(c_hi);
        }
    }
    v
}

/// The tag of a hunt: --tag, or `default_tag`. The hunt's progress output is made here, before anything else of the
/// hunt, so that an error from then on is given as an `error` event under `--progress json`.
fn hunt_tag(o: &HuntOpts, default_tag: String) -> String {
    let tag = o.tag.clone().unwrap_or(default_tag);
    let _ = PROGRESS.set(Arc::new(Progress::new(&tag, o.progress == "json")));
    tag
}

fn cmd_hunt(t: Target, o: &HuntOpts, tag: String) -> Result<(), String> {
    let results = o.results.clone().unwrap_or_else(default_results);
    let threads = threads_or_all(o.threads);
    emit(
        "started",
        json!({
            "version": env!("CARGO_PKG_VERSION"),
            "pid": std::process::id(),
            "kind": o.kind.name(),
            "results": results.display().to_string(),
            "record": results.join(format!("{tag}.json")).display().to_string(),
            "resume": results.join(format!("{tag}.json")).exists(),
            "settings": started_settings(&t, o, threads),
            "command": std::env::args().collect::<Vec<_>>(),
        }),
    );
    human(&format!("[{tag}] results folder: {}", results.display()));
    let mut cfg = HuntConfig::new(t, &tag, &results);
    cfg.kind = o.kind;
    cfg.depth = o.depth;
    cfg.threads = threads;
    let unlimited = o.finds == Some(Finds::Unlimited);
    cfg.twins = match finds_target(o.kind, o.twins, o.primes, o.finds.and_then(Finds::count))? {
        Some(n) => Some(n),
        None if unlimited || o.minutes.is_some() || o.max_tests.is_some() => None,
        None => Some(1),
    };
    cfg.max_seconds = o.minutes.map(|m| m * 60.0);
    cfg.max_tests = o.max_tests;
    cfg.batch = o.batch;
    cfg.reduce = o.reduce;
    cfg.chain = o.chain;
    cfg.spot_check = o.spot_check;
    cfg.next_window = match o.next_window.as_str() {
        "on" => Some(true),
        "off" => Some(false),
        _ => None,
    };
    cfg.lane_trial = o.load_trial == "on" && o.threads.is_none() && !kt_core::fftsq::simd_env_given();
    // A card number past the list is an error under auto too (number 0 with no card is auto's quiet fallback).
    if o.device != "cpu" && o.card > 0 {
        let found = kt_gpu::devices().len();
        if o.card >= found {
            return Err(kt_gpu::card::no_such_card(o.card, found));
        }
    }
    let (card, why) = match o.device.as_str() {
        "gpu" => {
            let (c, why) = card_for_hunt(&mut cfg, true, o.card)?;
            (Some(c.expect("gpu gives a card or an error")), why)
        }
        "auto" => card_for_hunt(&mut cfg, false, o.card)?,
        _ => (None, "asked for (--device cpu)".to_string()),
    };
    emit(
        "device",
        json!({
            "device": if card.is_some() { "gpu" } else { "cpu" },
            "asked": o.device,
            "name": cfg.device_report.as_ref().map(|r| r.name.clone()),
            "card": card.is_some().then_some(o.card),
            "threads": cfg.threads,
            "why": why,
        }),
    );
    let stop = Arc::new(AtomicBool::new(false));
    let flag = stop.clone();
    let progress = PROGRESS.get().cloned();
    // Ctrl+C: finish the current batch (on the card from `PART_DIGITS` digits: save it at its next passed check),
    // write the checkpoint, exit.
    let _ = ctrlc::set_handler(move || {
        if !flag.swap(true, Ordering::SeqCst) {
            eprintln!(
                "Ctrl+C: stopping after this batch, or on the graphics card from {} digits at its next passed check \
                 with the batch saved (checkpoint follows)",
                search::PART_DIGITS
            );
            if let Some(p) = &progress {
                p.emit("stopping", json!({ "by": "signal" }));
            }
        }
    });
    cfg.progress = PROGRESS.get().cloned();
    let rec = search::hunt_with(&cfg, &stop, card.as_ref().map(|c| c as &dyn FermatDevice))?;
    human(&format!(
        "{}: {} {}, {} -1 tests, {} +1 tests, {} -1 primes, depth {}, {:.2} s",
        rec.tag,
        rec.twins.len(),
        o.kind.words().1,
        rec.tests_minus,
        rec.tests_plus,
        rec.minus_primes,
        rec.depth,
        rec.total_seconds
    ));
    if let Some(w) = rec.windows.last() {
        human(&format!(
            "{}: in window {} of K (odd K in [{}, {}), {} survivors), the first window [{}, {})",
            rec.tag, w.window, w.range_lo, w.range_hi, w.survivors, rec.settings.range_lo, rec.settings.range_hi
        ));
    }
    if [Reduce::Fft.name(), Reduce::Vfft.name()].contains(&rec.settings.reduce_resolved.as_str()) {
        human(&format!(
            "{}: {} fallbacks, largest error {:.4}, {} spot checks, {} disagreements, {} +1 checks, {} disagreements",
            rec.settings.reduce_resolved,
            rec.fft_fallbacks,
            rec.max_fft_error,
            rec.spot_checks,
            rec.spot_disagreements,
            rec.plus_checks,
            rec.plus_disagreements
        ));
    }
    if rec.settings.chain == Chain::Checked.name() {
        human(&format!(
            "checked: {} Gerbicz checks, {} failed, {} probable primes on the {} side, {} of them pseudoprimes",
            rec.gerbicz_checks,
            rec.gerbicz_failures,
            rec.fermat_prp,
            if o.kind.members()[0].is_minus() { "-1" } else { "+1" },
            rec.fermat_pseudoprimes
        ));
    }
    for tw in &rec.twins {
        let form = Form { k: parse_int(&tw.k)?, m: tw.m };
        human(&format!("  {}  ({} digits, {}): {}", o.kind.find_text(&form), tw.digits, tw.status, tw.cert));
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let cli = Cli::parse();
    // T20: a bad KT_SIMD is reported here, before any work (the level is read once per process).
    kt_core::fftsq::check_simd_env()?;
    match cli.cmd {
        Cmd::Time { digits, k, reduce } => cmd_time(digits, k, reduce),
        Cmd::Test { k, m, cert, reduce } => cmd_test(&k, m, cert, reduce),
        Cmd::Bench { device, digits: Some(d), card, card_index, side, .. } if device == "gpu" => {
            cmd_bench_gpu(d, &card, card_index, matches!(side, Some(Side::Plus)))
        }
        Cmd::Bench { device, .. } if device == "gpu" => Err("kt bench --device gpu needs --digits N".into()),
        Cmd::Bench { digits: Some(_), .. } => Err("kt bench --digits needs --device gpu".into()),
        Cmd::Bench { file, side, reduce, .. } => match (file, side) {
            (Some(file), Some(side)) => cmd_bench(&file, side, reduce),
            _ => Err("kt bench needs --file and --side".into()),
        },
        Cmd::Devices { json: false } => cmd_devices(),
        Cmd::Devices { json: true } => print_json(&front::devices_json()),
        Cmd::Kinds { json: false } => {
            print!("{}", kinds_text());
            Ok(())
        }
        Cmd::Kinds { json: true } => print_json(&front::kinds_json()),
        Cmd::Selftest { card, json, .. } => cmd_selftest(card, json),
        Cmd::Estimate { kind, a, device, card, threads, depth, rate, no_trial, hours, finds, json } => {
            let ask = front::EstimateAsk {
                kind,
                target: record_target(&a),
                device,
                card,
                threads,
                depth,
                rate,
                trial: !no_trial,
                hours,
                finds: finds.and_then(Finds::count),
                until_stopped: finds == Some(Finds::Unlimited),
            };
            let v = front::estimate(&ask, &mut |line| eprintln!("{line}"))?;
            if json {
                print_json(&v)
            } else {
                print!("{}", front::estimate_text(&v));
                Ok(())
            }
        }
        Cmd::Hunts { results, json } => {
            let dir = results.unwrap_or_else(default_results);
            let list = front::list_hunts(&dir)?;
            if json {
                print_json(&json!({ "v": kt_core::progress::FORMAT, "results": dir.display().to_string(), "hunts": list }))
            } else {
                print!("{}", front::hunts_text(&dir, &list));
                Ok(())
            }
        }
        Cmd::Gui { port, no_open, results, idle_minutes } => {
            gui::run(gui::GuiOptions { port, open: !no_open, results, idle_minutes })
        }
        Cmd::Sieve { mode: SieveMode::Record { a, o } } => cmd_sieve(record_target(&a), &o),
        Cmd::Sieve { mode: SieveMode::Family { a, o } } => cmd_sieve(family_target(&a)?, &o),
        Cmd::Hunt { mode: HuntMode::Record { a, o } } => {
            // Another kind than twin has its own default tag, so that it does not meet a twin tag.
            let tag = match o.kind.record_kind() {
                Some(kind) => format!("{kind}_{}d_s{}", a.digits, a.seed),
                None => format!("record_{}d_s{}", a.digits, a.seed),
            };
            let tag = hunt_tag(&o, tag);
            cmd_hunt(record_target(&a), &o, tag)
        }
        Cmd::Hunt { mode: HuntMode::Family { a, o } } => {
            let label = a.k.replace(':', "");
            let tag = hunt_tag(&o, format!("family_{label}_{}d_s{}", a.digits, a.seed));
            cmd_hunt(family_target(&a)?, &o, tag)
        }
    }
}

/// One JSON document on standard output.
fn print_json(v: &serde_json::Value) -> Result<(), String> {
    println!("{}", serde_json::to_string_pretty(v).map_err(|e| e.to_string())?);
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        // Under `kt hunt --progress json` the error is also the last event, with its stable code.
        emit("error", json!({ "code": kt_core::progress::error_code(&e), "message": e }));
        eprintln!("kt: error: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// T16 (added after the final review, finding 7): `kt test` without --cert re-checks an fft twin with GMP
    /// (`verify_certificate` on the certificate built in memory) before calling it twin primes.
    #[test]
    fn test_verdict_rechecks_fft_twin() {
        // A 299-digit twin found by the hunt tests (seed 1).
        let form = Form::normalise(parse_int("592339604955").unwrap(), 954).unwrap();
        for reduce in [Reduce::Fft, Reduce::Special] {
            let l = llr_with(&form, reduce).unwrap();
            let p = proth_with(&form, reduce).unwrap();
            assert!(l.prime && p.prime);
            let v = pair_verdict(&form, l, p, 0.0, None, reduce).unwrap();
            println!("{reduce:?}: {v}");
            if reduce == Reduce::Fft {
                assert!(v.starts_with("verdict: twin primes") && v.contains("re-checked with GMP"), "{v}");
            } else {
                assert!(v.starts_with("verdict: twin primes") && !v.contains("re-checked"), "{v}");
            }
        }
        // A wrong base from fft would fail the GMP re-check.
        let l = llr_with(&form, Reduce::Fft).unwrap();
        let p = proth_with(&form, Reduce::Fft).unwrap();
        let bad = ProthResult { prime: true, base: p.base + 1 };
        let e = pair_verdict(&form, l, bad, 0.0, None, Reduce::Fft);
        assert!(e.is_err() || !e.as_ref().unwrap().starts_with("verdict: twin primes"), "{e:?}");
    }

    /// T33: `kt bench --reduce vfft` tests the file's pairs in groups; verdicts as with Special, in file order,
    /// and `kt test --reduce vfft` re-checks a twin with GMP as it does for fft.
    #[test]
    fn bench_and_test_with_vfft() {
        let twin = Form::normalise(parse_int("592339604955").unwrap(), 954).unwrap();
        if !kt_core::proof::vfft_available(&twin) {
            return;
        }
        let mut forms = vec![twin.clone()];
        forms.extend((1..11u32).map(|i| Form::normalise(parse_int("592339604955").unwrap() + 6 * i, 954).unwrap()));
        for side in [Side::Minus, Side::Plus] {
            let (v, st) = bench_run(&forms, side, Reduce::Vfft).unwrap();
            let (s, _) = bench_run(&forms, side, Reduce::Special).unwrap();
            assert_eq!(v.len(), forms.len());
            assert_eq!(v.iter().map(|r| r.0).collect::<Vec<_>>(), s.iter().map(|r| r.0).collect::<Vec<_>>());
            assert!(v[0].0, "the first pair is a twin");
            assert!(v.iter().all(|r| r.1 > 0.0));
            assert!(st.fft_squarings > 0 && st.fft_fallbacks == 0);
        }
        let l = llr_with(&twin, Reduce::Vfft).unwrap();
        let p = proth_with(&twin, Reduce::Vfft).unwrap();
        let v = pair_verdict(&twin, l, p, 0.0, None, Reduce::Vfft).unwrap();
        assert!(v.starts_with("verdict: twin primes") && v.contains("re-checked with GMP"), "{v}");
        let ok = Cli::try_parse_from(["kt", "bench", "--file", "f.txt", "--side", "plus", "--reduce", "vfft"]).unwrap();
        match ok.cmd {
            Cmd::Bench { side, reduce, .. } => assert_eq!((side, reduce), (Some(Side::Plus), Reduce::Vfft)),
            _ => unreachable!(),
        }
    }

    /// T31: `--chain` on a hunt (default auto), and `kt bench --side fermat` (the checked Fermat test, vfft only).
    #[test]
    fn chain_option_and_fermat_bench() {
        use kt_core::search::Chain;
        let hunt = |extra: &[&str]| {
            let mut a = vec!["kt", "hunt", "record", "--digits", "300"];
            a.extend_from_slice(extra);
            match Cli::try_parse_from(a).unwrap().cmd {
                Cmd::Hunt { mode: HuntMode::Record { o, .. } } => o.chain,
                _ => unreachable!(),
            }
        };
        assert_eq!(hunt(&[]), Chain::Auto);
        assert_eq!(hunt(&["--chain", "checked"]), Chain::Checked);
        assert_eq!(hunt(&["--chain", "plain"]), Chain::Plain);
        assert!(Cli::try_parse_from(["kt", "hunt", "record", "--digits", "300", "--chain", "fast"]).is_err());
        assert_eq!(parse_side("fermat"), Ok(Side::Fermat));
        let twin = Form::normalise(parse_int("592339604955").unwrap(), 954).unwrap();
        let mut forms = vec![twin.clone()];
        forms.extend((1..11u32).map(|i| Form::normalise(parse_int("592339604955").unwrap() + 6 * i, 954).unwrap()));
        assert!(bench_run(&forms, Side::Fermat, Reduce::Special).unwrap_err().contains("vfft"));
        if kt_core::proof::vfft_available(&twin) {
            let (f, st) = bench_run(&forms, Side::Fermat, Reduce::Vfft).unwrap();
            let (l, _) = bench_run(&forms, Side::Minus, Reduce::Special).unwrap();
            assert!(f[0].0, "the twin is a probable prime");
            assert!(f.iter().zip(&l).all(|(a, b)| a.0 || !b.0), "a prime is a probable prime");
            assert!(st.gerbicz_checks > 0 && st.gerbicz_failures == 0);
        }
    }

    /// T48: the load trial is on unless the user turns it off.
    #[test]
    fn load_trial_is_on_by_default() {
        let hunt = |extra: &[&str]| {
            let mut a = vec!["kt", "hunt", "record", "--digits", "300"];
            a.extend_from_slice(extra);
            match Cli::try_parse_from(a).unwrap().cmd {
                Cmd::Hunt { mode: HuntMode::Record { o, .. } } => o.load_trial,
                _ => unreachable!(),
            }
        };
        assert_eq!(hunt(&[]), "on");
        assert_eq!(hunt(&["--load-trial", "off"]), "off");
        assert_eq!(hunt(&["--load-trial", "on"]), "on");
    }

    /// `--device` of a hunt is auto unless given; `--card` (default 0) on hunt, bench and selftest.
    #[test]
    fn device_auto_and_card_options() {
        let hunt = |extra: &[&str]| {
            let mut a = vec!["kt", "hunt", "record", "--digits", "300"];
            a.extend_from_slice(extra);
            match Cli::try_parse_from(a).unwrap().cmd {
                Cmd::Hunt { mode: HuntMode::Record { o, .. } } => (o.device, o.card),
                _ => unreachable!(),
            }
        };
        assert_eq!(hunt(&[]), ("auto".to_string(), 0));
        assert_eq!(hunt(&["--device", "cpu"]), ("cpu".to_string(), 0));
        assert_eq!(hunt(&["--device", "gpu", "--card", "2"]), ("gpu".to_string(), 2));
        let bench = Cli::try_parse_from(["kt", "bench", "--device", "gpu", "--digits", "10000", "--card", "1"]).unwrap();
        assert!(matches!(bench.cmd, Cmd::Bench { card_index: 1, .. }));
        let bench = Cli::try_parse_from(["kt", "bench", "--device", "gpu", "--digits", "10000"]).unwrap();
        assert!(matches!(bench.cmd, Cmd::Bench { card_index: 0, .. }));
        let selftest = Cli::try_parse_from(["kt", "selftest", "--device", "gpu", "--card", "1"]).unwrap();
        assert!(matches!(selftest.cmd, Cmd::Selftest { card: 1, .. }));
    }

    /// The results folder without --results: KT_RESULTS when set (and not empty); else, for a program inside the
    /// repository root it was built in while that root exists, results/stage2 there; else kt-results in the working
    /// folder.
    #[test]
    fn results_folder_cases() {
        let tmp = std::env::temp_dir().join(format!("kt_results_folder_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        let (root, elsewhere, cwd) = (tmp.join("repo"), tmp.join("installed"), tmp.join("work"));
        let built = root.join("generator").join("target").join("release");
        for d in [&built, &elsewhere, &cwd] {
            std::fs::create_dir_all(d).unwrap();
        }
        let (inside, outside) = (built.join("kt.exe"), elsewhere.join("kt.exe"));
        for f in [&inside, &outside] {
            std::fs::write(f, b"").unwrap();
        }
        let env = std::ffi::OsString::from(tmp.join("chosen"));
        // (a) KT_RESULTS, wherever the program is.
        for exe in [Some(inside.as_path()), Some(outside.as_path()), None] {
            assert_eq!(results_folder(Some(&env), exe, &root, &cwd), tmp.join("chosen"));
        }
        // (b) a developer's build: the program inside the root, which exists.
        assert_eq!(results_folder(None, Some(&inside), &root, &cwd), root.join("results").join("stage2"));
        let empty = std::ffi::OsString::new();
        assert_eq!(results_folder(Some(&empty), Some(&inside), &root, &cwd), root.join("results").join("stage2"));
        // (c) a program elsewhere, its path unknown, or the root gone.
        assert_eq!(results_folder(None, Some(&outside), &root, &cwd), cwd.join("kt-results"));
        assert_eq!(results_folder(None, None, &root, &cwd), cwd.join("kt-results"));
        std::fs::remove_dir_all(&root).unwrap();
        assert_eq!(results_folder(None, Some(&inside), &root, &cwd), cwd.join("kt-results"));
        std::fs::remove_dir_all(&tmp).ok();
    }

    /// T27: the bench file format and the side option.
    #[test]
    fn bench_file_and_side_parse() {
        let forms = read_pairs("# two pairs\n\n592339604955 954\n 3  4 \n").unwrap();
        assert_eq!(forms.len(), 2);
        assert_eq!((forms[0].k.to_string(), forms[0].m), ("592339604955".to_string(), 954));
        assert_eq!((forms[1].k.to_string(), forms[1].m), ("3".to_string(), 4));
        for bad in ["", "# only a comment\n", "5\n", "5 6 7\n", "5 x\n", "x 6\n"] {
            assert!(read_pairs(bad).is_err(), "{bad:?}");
        }
        assert_eq!(parse_side("minus"), Ok(Side::Minus));
        assert_eq!(parse_side("plus"), Ok(Side::Plus));
        assert!(parse_side("both").is_err());
        let ok = Cli::try_parse_from(["kt", "bench", "--file", "f.txt", "--side", "minus"]).unwrap();
        match ok.cmd {
            Cmd::Bench { side, reduce, .. } => assert_eq!((side, reduce), (Some(Side::Minus), Reduce::Fft)),
            _ => unreachable!(),
        }
        assert!(Cli::try_parse_from(["kt", "bench", "--file", "f.txt"]).is_err());
    }

    #[test]
    fn twins_zero_is_refused() {
        assert_eq!(parse_twins("3"), Ok(3));
        let e = parse_twins("0").unwrap_err();
        assert!(e.contains("--max-tests") && e.contains("--minutes"), "{e}");
        for sub in ["hunt", "sieve"] {
            let mut args = vec!["kt", sub, "record", "--digits", "300", "--twins", "0"];
            if sub == "sieve" {
                args.extend(["--to", "auto"]);
            }
            let err = Cli::try_parse_from(args).err().expect("--twins 0 is refused").to_string();
            assert!(err.contains("--twins must be at least 1"), "{err}");
        }
        assert!(Cli::try_parse_from(["kt", "hunt", "record", "--digits", "300", "--twins", "2"]).is_ok());
    }

    /// `--kind` (default twin) on hunts and sieves; `--primes` for the single-prime kinds and `--twins` for twins
    /// only; the help names every kind; `kt kinds` lists them.
    #[test]
    fn kind_options() {
        let kind_of = |extra: &[&str]| -> Result<(&'static str, Option<u64>), String> {
            let mut args = vec!["kt", "hunt", "record", "--digits", "300"];
            args.extend_from_slice(extra);
            match Cli::try_parse_from(args).map_err(|e| e.to_string())?.cmd {
                Cmd::Hunt { mode: HuntMode::Record { o, .. } } => {
                    let finds = finds_target(o.kind, o.twins, o.primes, o.finds.and_then(Finds::count))?;
                    Ok((o.kind.name(), finds))
                }
                _ => unreachable!(),
            }
        };
        assert_eq!(kind_of(&[]), Ok(("twin", None)));
        assert_eq!(kind_of(&["--twins", "2"]), Ok(("twin", Some(2))));
        assert_eq!(kind_of(&["--kind", "riesel", "--primes", "3"]), Ok(("riesel", Some(3))));
        assert_eq!(kind_of(&["--kind", "proth"]), Ok(("proth", None)));
        let e = kind_of(&["--kind", "riesel", "--twins", "3"]).unwrap_err();
        assert!(e.contains("--primes"), "{e}");
        let e = kind_of(&["--primes", "3"]).unwrap_err();
        assert!(e.contains("--twins"), "{e}");
        assert!(kind_of(&["--kind", "riesel", "--primes", "0"]).is_err());
        assert!(kind_of(&["--twins", "1", "--primes", "1"]).is_err());
        // The kinds of two or more primes take --finds; every kind does.
        assert_eq!(kind_of(&["--kind", "sophie", "--finds", "2"]), Ok(("sophie", Some(2))));
        assert_eq!(kind_of(&["--kind", "chain3-2"]), Ok(("chain3-2", None)));
        assert_eq!(kind_of(&["--finds", "3"]), Ok(("twin", Some(3))));
        assert_eq!(kind_of(&["--kind", "proth", "--finds", "4"]), Ok(("proth", Some(4))));
        for (kind, other) in [("bitwin", "--twins"), ("twin-sophie", "--primes")] {
            let e = kind_of(&["--kind", kind, other, "1"]).unwrap_err();
            assert!(e.contains("use --finds") && e.contains(other), "{e}");
        }
        assert!(kind_of(&["--kind", "sophie", "--finds", "0"]).is_err());
        assert!(kind_of(&["--twins", "1", "--finds", "1"]).is_err());
        let e = kind_of(&["--kind", "cousin"]).unwrap_err();
        assert!(e.contains("twin, proth, riesel, sophie, cunningham2, twin-sophie, chain3, chain3-2, bitwin"), "{e}");
        let sieve = Cli::try_parse_from(["kt", "sieve", "record", "--digits", "300", "--to", "1e6", "--kind", "proth"]).unwrap();
        match sieve.cmd {
            Cmd::Sieve { mode: SieveMode::Record { o, .. } } => assert_eq!(o.kind.name(), "proth"),
            _ => unreachable!(),
        }
        assert!(matches!(Cli::try_parse_from(["kt", "kinds"]).unwrap().cmd, Cmd::Kinds { json: false }));
        let help = Cli::try_parse_from(["kt", "hunt", "record", "--help"]).err().unwrap().to_string();
        for k in kt_core::kind::KINDS {
            assert!(help.contains(k.name()), "the help names {}: {help}", k.name());
        }
        let list = kinds_text();
        assert_eq!(list.lines().count(), 9, "{list}");
        assert!(list.lines().next().unwrap().starts_with("twin        double    K*2^m-1, K*2^m+1  "), "{list}");
        assert!(list.contains("riesel      single    K*2^m-1  "), "{list}");
        assert!(list.contains("proth       single    K*2^m+1  "), "{list}");
        assert!(list.contains("sophie      double    K*2^m-1, K*2^(m+1)-1  "), "{list}");
        assert!(list.contains("chain3-2    triple    K*2^m+1, K*2^(m+1)+1, K*2^(m+2)+1  "), "{list}");
        assert!(list.contains("bitwin      quadruple K*2^m-1, K*2^m+1, K*2^(m+1)-1, K*2^(m+1)+1 "), "{list}");
    }

    /// T16: `--reduce fft|auto` and `--spot-check N` parse (default 100).
    #[test]
    fn reduce_and_spot_check_options() {
        let all = [
            ("special", Reduce::Special),
            ("generic", Reduce::Generic),
            ("fft", Reduce::Fft),
            ("vfft", Reduce::Vfft),
            ("auto", Reduce::Auto),
        ];
        for (name, want) in all {
            assert_eq!(parse_reduce(name), Ok(want));
            assert_eq!(want.name(), name);
        }
        assert!(parse_reduce("fast").is_err());
        let hunt = |extra: &[&str]| {
            let mut args = vec!["kt", "hunt", "record", "--digits", "300"];
            args.extend_from_slice(extra);
            match Cli::try_parse_from(args).unwrap().cmd {
                Cmd::Hunt { mode: HuntMode::Record { o, .. } } => (o.reduce, o.spot_check),
                _ => unreachable!(),
            }
        };
        assert_eq!(hunt(&[]), (Reduce::Auto, 100));
        assert_eq!(hunt(&["--reduce", "special"]), (Reduce::Special, 100));
        assert_eq!(hunt(&["--reduce", "fft", "--spot-check", "0"]), (Reduce::Fft, 0));
        assert_eq!(hunt(&["--reduce", "auto", "--spot-check", "25"]), (Reduce::Auto, 25));
        // kt sieve takes --reduce too (default auto), so its automatic depth matches a hunt's.
        let sieve = |extra: &[&str]| {
            let mut args = vec!["kt", "sieve", "record", "--digits", "300", "--to", "auto"];
            args.extend_from_slice(extra);
            match Cli::try_parse_from(args).unwrap().cmd {
                Cmd::Sieve { mode: SieveMode::Record { o, .. } } => o.reduce,
                _ => unreachable!(),
            }
        };
        assert_eq!(sieve(&[]), Reduce::Auto);
        assert_eq!(sieve(&["--reduce", "fft"]), Reduce::Fft);
        for sub in [vec!["kt", "time", "--digits", "300"], vec!["kt", "test", "--k", "3", "--m", "2"]] {
            // Default auto on time and test too.
            let r = match Cli::try_parse_from(sub.clone()).unwrap().cmd {
                Cmd::Time { reduce, .. } | Cmd::Test { reduce, .. } => reduce,
                _ => unreachable!(),
            };
            assert_eq!(r, Reduce::Auto);
            let mut a = sub.clone();
            a.extend(["--reduce", "fft"]);
            assert!(Cli::try_parse_from(a).is_ok());
        }
    }
}
