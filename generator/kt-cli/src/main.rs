//! `kt`: large primes of the kinds of `kt kinds`, in four families: K·2^m ± 1 (twins, single primes, pairs, triples,
//! chains and bi-twins), the kinds built on powers of a base b (generalised Fermat and cyclotomic), the sparse kinds
//! (roof, Gaussian and Eisenstein Mersenne norms) and the spiral kinds (norms of Gaussian and Eisenstein integers
//! near a power). Subcommands `time`, `test`, `prove`, `bench`, `sieve`, `hunt`,
//! `kinds`, `devices`, `selftest`, `estimate`, `hunts`, `recheck` and `gui` (see `kt --help`). What a window front
//! end reads (`kt hunt --progress json`, the `--json` forms, `kt estimate`, `kt hunts`) is described in
//! docs/PROGRESS_JSON.md.

mod auto;
mod front;
mod gui;

use clap::{Args, Parser, Subcommand};
use kt_core::family::Form;
use kt_core::proof::{
    fermat_batch, llr_batch, llr_with, llr_with_stats, proth_batch, proth_with, proth_with_stats, resolve_auto,
    verify_certificate, vfft_lanes, ArithStats, Certificate, LlrResult, ProthResult, Reduce,
};
use kt_core::device::{FermatDevice, GeneralDevice};
use kt_core::kind::{AnyKind, Kind};
use kt_core::basehunt::BaseSpec;
use kt_core::kind::base::BaseKind;
use kt_core::kind::sparse::{SparseForm, SparseKind};
use kt_core::sparsehunt::SparseSpec;
use kt_core::kind::spiral::{SpiralKind, SpiralParams};
use kt_core::spiralhunt::SpiralSpec;
use kt_core::search::{self, Chain, DepthRule, HuntConfig, HuntRecord, ModeSpec, Need, Target};
use kt_core::device::BaseDevice;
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
#[command(
    name = "kt",
    version,
    about = "Large primes of 20 kinds in four families (`kt kinds`): K*2^m -/+ 1 (twins, single primes, pairs, triples, \
             chains, bi-twins), primes on powers of a base b (generalised Fermat, cyclotomic), sparse forms (roof, \
             Gaussian and Eisenstein Mersenne norms) and spirals on the square and triangular grids: sieve, tests, \
             proofs and certificates"
)]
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
    /// Prove or disprove one pair K*2^M -/+ 1 (the twin kind; `kt prove` takes every kind).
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
    /// Prove or disprove every member of a kind for one candidate, with a certificate when all are prime.
    ///
    /// The candidate: --k and --m for the kinds of K*2^m; --b and --n for the kinds of a base b (gfermat,
    /// cyclo-plus, cyclo-minus, cyclo); --k and --m for kind roof; --p for kinds gm-norm and em-norm; --a, --b and
    /// --l for the spiral kinds (and --j for gmult). A missing option, or one the kind does not take, is refused
    /// when the command line is read. A verdict per member (K*2^m: LLR for a -1 member, Proth's test for a +1
    /// member; base b: the N - 1 or N + 1 test; roof and gm-norm: Proth's test; em-norm: Pocklington's test with the
    /// prime 3; the spiral kinds: a probable-prime test, then an elliptic-curve proof), and with every member prime
    /// the certificate written (kt-cert-1 for kind twin, as `kt test --cert` writes it; kt-cert-2 for the other kinds
    /// of K*2^m; kt-base-cert-1 for the base family; kt-sparse-cert-1 for the sparse family; kt-cm-cert-1 for the
    /// spiral family), read back and re-checked. K = 1 is taken (2^19937 - 1 is kind riesel, K 1, m 19937). An even
    /// K is written K'*2^e with K' odd and e added to m. The last line is the verdict, and the exit code says it: 0 a
    /// proven prime (every member), 1 not a prime, 3 a probable prime not proved by this method (spiral kinds), 2 a
    /// mistake (an option missing or not for the kind, numbers outside the kind's rules) or another error.
    Prove {
        #[arg(long, value_parser = parse_kind, help = prove_kind_help())]
        kind: AnyKind,
        /// The multiplier K of the first member K*2^m -/+ 1 (a whole number, 1 or more); the kinds of K*2^m. For
        /// kind roof: the k of 2^(2m)-k*2^m+1 (a multiple of 3, 3 <= k < 2^m, k < 2^62).
        #[arg(long)]
        k: Option<String>,
        /// The exponent m of the first member; a member at m + j has exponent m + j. The kinds of K*2^m. For kind
        /// roof: the level m of 2^(2m)-k*2^m+1.
        #[arg(long)]
        m: Option<u32>,
        /// Kinds gm-norm and em-norm: the prime p of the Gaussian Mersenne norm 2^p -/+ 2^((p+1)/2) + 1 (odd p) or of
        /// the Eisenstein Mersenne norm 3^p -/+ 3^((p+1)/2) + 1 (p >= 5); p < 2^31.
        #[arg(long)]
        p: Option<u64>,
        /// The base b of the kinds gfermat, cyclo-plus, cyclo-minus and cyclo (2 <= b < 2^32, with --n; even for
    /// gfermat, as an odd b makes b^(2^n)+1 even). For the
        /// spiral kinds: b of z = a + b*i (or a + b*w), |b| < 2^31, with --a and --l.
        #[arg(long, allow_hyphen_values = true)]
        b: Option<i64>,
        /// The spiral kinds (gspiral, gspiral-mirror, gmult, espiral): a of z = a + b*i (or a + b*w), |a| < 2^31.
        #[arg(long, allow_hyphen_values = true)]
        a: Option<i64>,
        /// The spiral kinds: the power L (a power of 2 up to 2^24; espiral also 3*2^k).
        #[arg(long)]
        l: Option<u32>,
        /// Kind gmult: the power j of the multiplier (1+i)^j, 1 to 64.
        #[arg(long)]
        j: Option<u32>,
        /// The level n of those kinds: b^(2^n)+1, b^(2^n)-b^(2^(n-1))+1, b^(2^n)-b^(2^(n-1))-1 (n <= 24).
        #[arg(long)]
        n: Option<u32>,
        /// Where the certificate is written (default: certs/prove_<kind>_<K>_<m>.cert in the results folder).
        #[arg(long)]
        cert: Option<PathBuf>,
        /// Results folder for the certificate when --cert is not given (default as for `kt hunt`).
        #[arg(long)]
        results: Option<PathBuf>,
        /// Squaring and reduction: special, generic, fft, vfft or auto (default; see `kt time --help`). Whatever it
        /// is, a certificate is re-checked with plain GMP before the find is called proven; a composite verdict is
        /// not tested again.
        #[arg(long, value_parser = parse_reduce, default_value = "auto")]
        reduce: Reduce,
        /// The kinds of a base b: at most this many processor threads for the proof and the re-check of its
        /// certificate, whose full-length calculations run side by side (default: all logical CPUs).
        #[arg(long, value_parser = clap::value_parser!(u64).range(1..=4096))]
        threads: Option<u64>,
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
    /// Search for finds of a kind (twins by default; `kt kinds` lists them): sieve, test in seeded order, certificates,
    /// results JSON; the same --tag resumes.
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
    /// List the kinds of search that --kind takes: name, members (single, double, triple or quadruple) and what is searched for.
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
        kind: AnyKind,
        #[command(flatten)]
        a: RecordArgs,
        /// Where the rate is measured: cpu (the processor's load trial, or threads / its test time), gpu (the
        /// card's batch trial after its check at the size) or auto (default: the faster of the two; the processor
        /// where no card is found). The kinds of a base b: gpu for gfermat, cyclo-plus, cyclo-minus and cyclo at n = 11 to 23
        /// (with --no-trial and no --rate: not estimated). The sparse kinds: gpu the card (its three-term path where
        /// its proved bound allows, the general engine otherwise; a short trial after its check on the window's
        /// largest numbers, on the paths those numbers take). For both, auto measures the processor and the
        /// card as `kt hunt` does and estimates on the device a hunt would take (the processor with --rate or
        /// --no-trial). The spiral kinds are not estimated; with gpu, and with auto where the card is taken, the
        /// card's rate is measured and given.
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
    /// Check a certificate again with plain GMP (formats kt-cert-1, kt-cert-2, kt-base-cert-1, kt-sparse-cert-1 and
    /// kt-cm-cert-1, so every kind of `kt kinds`): every member's proof is run again from the certificate's numbers.
    /// Prints `OK <file>` or `FAIL <file>: <reason>`; exit code 1 when it fails. Writes no file.
    Recheck {
        /// The certificate file.
        file: PathBuf,
        /// One JSON document instead of the line: ok, file, format, kind, digits, seconds (or the reason).
        #[arg(long)]
        json: bool,
        /// Format kt-base-cert-1: at most this many processor threads, its full-length calculations side by side
        /// (default: all logical CPUs).
        #[arg(long, value_parser = clap::value_parser!(u64).range(1..=4096))]
        threads: Option<u64>,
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
        /// Results folder of the window (default: the folder set in Settings, else Documents\kt-results on Windows,
        /// ~/kt-results elsewhere).
        #[arg(long)]
        results: Option<PathBuf>,
        /// End the server this many minutes after the last page closed (0: never). Hunts go on. Default: the
        /// window's setting (Settings, 10 minutes until changed).
        #[arg(long)]
        idle_minutes: Option<f64>,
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
    /// Decimal digits of the numbers searched (of the largest member). Needed unless a range sets the size
    /// (--b-lo/--b-hi with --n; --k-lo/--k-hi with --m; --p-lo/--p-hi; --a-lo/--a-hi with --l and --b).
    #[arg(long)]
    digits: Option<u64>,
    /// Bits of the odd K (the kinds of K*2^m only).
    #[arg(long, default_value_t = 40)]
    k_bits: u32,
    /// Number of odd K in the range (the kinds of K*2^m only; default: about 20 expected finds of the kind, at most
    /// 10^9).
    #[arg(long, value_parser = parse_u64)]
    k_count: Option<u64>,
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// The kinds of K*2^m: size m so that every K of the range gives exactly --digits digits on both sides (without
    /// it, m is sized for the largest K and smaller K can give one digit less). The kinds of a base b take it and
    /// change nothing: their window of b always has exactly --digits digits. The sparse kinds (roof, gm-norm,
    /// em-norm) and the spiral kinds (gspiral, gspiral-mirror, gmult, espiral) refuse it.
    #[arg(long)]
    exact_digits: bool,
    /// Kinds of a base b (gfermat, cyclo-plus, cyclo-minus, cyclo): the level n (default: the smallest n at which
    /// some b below 2^31 reaches --digits).
    #[arg(long)]
    n: Option<u32>,
    /// Kinds of a base b: the first b of the range (with --b-hi and --n; default: a window of about 20 expected
    /// finds in the band of b with exactly --digits digits, placed by --seed).
    #[arg(long, value_parser = parse_u64, requires_all = ["b_hi", "n"])]
    b_lo: Option<u64>,
    /// Kinds of a base b: the end of the range, not included (at most 2^31).
    #[arg(long, value_parser = parse_u64, requires_all = ["b_lo", "n"])]
    b_hi: Option<u64>,
    /// Kind roof: the level m of 2^(2m)-k*2^m+1 (default: the smallest m at which k = 3 gives --digits).
    #[arg(long)]
    m: Option<u32>,
    /// Kind roof: the first k of the range (with --k-hi and --m; default: a window of about 20 expected finds in
    /// the band of k with exactly --digits digits, placed by --seed). Multiples of 3 only are candidates.
    #[arg(long, value_parser = parse_u64, requires_all = ["k_hi", "m"])]
    k_lo: Option<u64>,
    /// Kind roof: the end of the range of k, not included (at most 2^m and 2^62).
    #[arg(long, value_parser = parse_u64, requires_all = ["k_lo", "m"])]
    k_hi: Option<u64>,
    /// Kinds gm-norm and em-norm: the first p of the range (with --p-hi; default: the first odd p whose norm has
    /// --digits digits, a window of about one expected find). Only prime p are candidates (em-norm: p >= 5).
    #[arg(long, value_parser = parse_u64, requires = "p_hi")]
    p_lo: Option<u64>,
    /// Kinds gm-norm and em-norm: the end of the range of p, not included (at most 2^31).
    #[arg(long, value_parser = parse_u64, requires = "p_lo")]
    p_hi: Option<u64>,
    /// The spiral kinds (gspiral, gspiral-mirror, gmult, espiral): the power L (default: the largest allowed L at
    /// most --digits / 8).
    #[arg(long)]
    l: Option<u32>,
    /// The spiral kinds: b of the row z = a + b*i (or a + b*w), b >= 1 (default: the least b whose row starts at
    /// --digits digits).
    #[arg(long = "b")]
    row_b: Option<i64>,
    /// Kind gmult: the power j of the multiplier (1+i)^j, 1 to 64 (default 1).
    #[arg(long)]
    j: Option<u32>,
    /// The spiral kinds: the first a of the range (with --a-hi, --l and --b; default: a window of the row in the band
    /// of a with exactly --digits digits, placed by --seed).
    #[arg(long, value_parser = parse_u64, requires_all = ["a_hi", "l", "row_b"])]
    a_lo: Option<u64>,
    /// The spiral kinds: the end of the range of a, not included (at most 2^31).
    #[arg(long, value_parser = parse_u64, requires_all = ["a_lo", "l", "row_b"])]
    a_hi: Option<u64>,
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
    kind: AnyKind,
    /// Under auto, for kind twin: the twins the hunt will want (a removed candidate is worth a test only if it would
    /// be tested).
    #[arg(long, value_parser = parse_twins)]
    twins: Option<u64>,
    /// Under auto, for a kind of single primes: the primes the hunt will want (as --twins for twins).
    #[arg(long, value_parser = parse_primes, conflicts_with = "twins")]
    primes: Option<u64>,
    /// Under auto, for any kind (the only target of the pair, triple, chain and bi-twin kinds): the finds the hunt
    /// will want (as --twins for twins).
    #[arg(long, value_parser = parse_finds, conflicts_with_all = ["twins", "primes"])]
    finds: Option<Finds>,
    /// Under auto, with no target of finds (--twins, --primes or --finds): the hunt's time budget in minutes.
    #[arg(long)]
    minutes: Option<f64>,
    /// Under auto: the reduction the test time is measured with, as in `kt hunt --reduce` (default auto, resolved
    /// on the first candidate as a new hunt tag would be), so the depth matches a hunt at the same size.
    #[arg(long, value_parser = parse_reduce, default_value = "auto")]
    reduce: Reduce,
}

#[derive(Subcommand)]
enum SieveMode {
    /// Sieve a range of K of a record hunt (the kinds of K*2^m only; the other families' size options are hidden).
    #[command(mut_args(|a| if ["n", "b_lo", "b_hi", "m", "k_lo", "k_hi", "p_lo", "p_hi"].contains(&a.get_id().as_str()) { a.hide(true) } else { a }))]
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
    kind: AnyKind,
    /// For the twin kinds (twin, cyclo): stop when this many proven twins are recorded (all sessions of the tag).
    /// Default 1, or no target when --minutes or --max-tests is given. Must be at least 1.
    #[arg(long, value_parser = parse_twins)]
    twins: Option<u64>,
    /// For a kind of single primes (riesel, proth, gfermat, cyclo-plus, cyclo-minus, roof, gm-norm, em-norm, gspiral,
    /// gspiral-mirror, gmult, espiral): stop when this many proven primes are recorded, as --twins does for twins. Default 1, or no target when --minutes or --max-tests is given.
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
    /// Stop after exactly this many tests of the first member in total, all sessions (one per candidate tested; for
    /// kind twin the -1 tests). The rarer tests of later members, made only after the first is prime, are not counted.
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
    /// Kinds of a base b: generic (GMP), vfft (the program's own checked test for b^(2^n)+1 and the +1 cyclotomic member
    /// where it takes n and b, else GMP) or auto (default: the faster of the two, timed at the start of each run);
    /// the record says what the last run used (reduce_resolved vfft or generic, chain checked or gmp).
    #[arg(long, value_parser = parse_reduce, default_value = "auto")]
    reduce: Reduce,
    /// The order of the tests: plain (kind twin only: the LLR test on the -1 side, with spot checks for fft and
    /// vfft), checked (with vfft on the processor, or on the graphics card: first a Fermat test whose every
    /// squaring is covered by the Gerbicz check, the LLR or Proth test only for probable primes; no spot checks) or
    /// auto (default: the stored order of an existing tag; for a new twin tag checked with vfft and plain
    /// otherwise; the other kinds always checked). Stored in the record; a resumed tag must use the same order.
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
    /// Where the tests of the first member run (the checked tests; the proofs of probable primes and, except for the
    /// kinds of a base b, the tests of later members run on the processor). auto (default): the graphics card where one is found, the hunt is one
    /// it can run (as for gpu), it passes its check and it makes more tests per second in its batch trial than the
    /// processor in its load trial; otherwise the processor, and one line says why. cpu: the processor. gpu: the graphics card
    /// that --card names, for record hunts in the checked order inside the card's table (5000 to about 75,700,000
    /// digits, K below 2^47); the card's kernels are checked at the hunt's size and a short batch trial picks the
    /// batch and gives the test time the sieve depth is set by; no card, or a failed check, is an error. The device
    /// may change when a tag is resumed. The kinds of a base b: gpu runs the Fermat tests of every member of
    /// gfermat, cyclo-plus, cyclo-minus and cyclo on the card at n = 11 to 23 and b up to its proved limit at that n
    /// (give --n and a range of b; outside it gpu is refused). The sparse and the spiral kinds: gpu runs the powers
    /// of their tests on the card: a path made for the form where its proved bound allows (the three-term path for
    /// roof, gm-norm and em-norm, the base-z path for gspiral, gspiral-mirror and espiral), the general engine
    /// otherwise; gmult on the general engine but for its few numbers that are also of gspiral's shape (checked
    /// against GMP at the hunt's size first on each path the hunt's numbers take; a number the card refuses or fails
    /// is tested on the processor; bases, proofs and certificates on the processor). For these
    /// kinds auto measures the processor's tests per second with the hunt's threads and the card's in a short trial
    /// at the hunt's largest size, and takes the faster, the card when it makes at least 90% of the processor's
    /// rate; no card, a hunt the card does not take, a failed check or a hunt too small to gain from the card gives
    /// the processor. One line says the choice, both rates and why; the session and the record keep it. A resumed
    /// tag keeps the device of its last session under auto.
    #[arg(long, value_parser = ["cpu", "gpu", "auto"], default_value = "auto")]
    device: String,
    /// With --device gpu or auto: the graphics card's number in `kt devices`. A number with no card is an error.
    #[arg(long, default_value_t = 0)]
    card: usize,
    /// Record hunts: what the hunt does when every survivor of its window of K is tested and no target or cap is
    /// reached. on: it sieves the next window (as many odd K of --k-bits bits, next to the windows before it: first
    /// upwards, then downwards from the first window; to the first window's depth) and goes on with the same tag
    /// and record. off: it stops with its range used up ("survivors exhausted" in the record). auto (default): on,
    /// unless --k-count is given. May change when a tag is resumed. Family hunts have one range of c. The kinds of a
    /// base b, the sparse and the spiral kinds go on in the next window of b, k, p or a in the same way, inside the
    /// band of their size; on by default unless the range was given (--b-lo/--b-hi, --k-lo/--k-hi, --p-lo/--p-hi,
    /// --a-lo/--a-hi).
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
fn parse_kind(s: &str) -> Result<AnyKind, String> {
    kt_core::kind::any_by_name(s.trim())
}

/// The kind of K*2^m of a command, or a plain refusal for a kind of the base family.
fn power2(kind: AnyKind, what: &str) -> Result<&'static dyn Kind, String> {
    kind.power2().ok_or_else(|| {
        match kind {
            AnyKind::Sparse(_) => format!(
                "kind {} is of the sparse family: {what} takes the kinds of K*2^m only (use `kt hunt record`, \
                 `kt estimate` or `kt prove` for it)",
                kind.name()
            ),
            _ => format!(
                "kind {} is built on powers of a base b: {what} takes the kinds of K*2^m only (use `kt hunt record`, \
                 `kt estimate` or `kt prove --b B --n N` for it)",
                kind.name()
            ),
        }
    })
}

/// The help of --kind, built from the registry so that it names every kind.
fn kind_help() -> String {
    let names: Vec<&str> = kt_core::kind::all_kinds().iter().map(|k| k.name()).collect();
    format!(
        "What is searched for: {} (default twin). twin: twin primes K*2^m -/+ 1; the others: see `kt kinds`. A tag \
         is resumed only with its own kind",
        names.join(", ")
    )
}

/// The help of `kt prove --kind`: every kind's name and its members.
fn prove_kind_help() -> String {
    let kinds: Vec<String> =
        kt_core::kind::all_kinds().iter().map(|k| format!("{} ({})", k.name(), k.labels().join(", "))).collect();
    format!("The kind whose members are proved: {}", kinds.join("; "))
}

/// The target of finds from --twins, --primes and --finds: --twins for a kind whose finds are twins, --primes for
/// one whose finds are primes, --finds for any kind; --twins and --primes are refused for the other kinds.
fn finds_target(kind: AnyKind, twins: Option<u64>, primes: Option<u64>, finds: Option<u64>) -> Result<Option<u64>, String> {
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

/// The width of the lines of `kt kinds`.
const KINDS_WIDTH: usize = 100;

/// `text` in lines of at most `width` columns, broken between words, each line after `indent`.
fn wrap(text: &str, indent: &str, width: usize) -> String {
    let mut out = String::new();
    let mut line = String::new();
    for word in text.split_whitespace() {
        if !line.is_empty() && indent.len() + line.chars().count() + 1 + word.chars().count() > width {
            out.push_str(&format!("{indent}{line}\n"));
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        out.push_str(&format!("{indent}{line}\n"));
    }
    out
}

/// The lines of `kt kinds`, at most [`KINDS_WIDTH`] columns: for each kind its name, members as a size word and as
/// forms in columns, and its description under the forms; a blank line between the families; then where the
/// families run.
fn kinds_text() -> String {
    let kinds = kt_core::kind::all_kinds();
    let forms = |k: &AnyKind| k.labels().join(", ");
    let size = |k: &AnyKind| kt_core::kind::size_word(k.member_count());
    let wide = |f: &dyn Fn(&AnyKind) -> usize| kinds.iter().map(f).max().unwrap_or(0);
    let (w0, w1) = (wide(&|k| k.name().len()), wide(&|k| size(k).len()));
    let indent = " ".repeat(w0 + 1);
    let mut s = String::new();
    for (i, k) in kinds.iter().enumerate() {
        if i > 0 && kinds[i - 1].group() != k.group() {
            s.push('\n');
        }
        s.push_str(format!("{:<w0$} {:<w1$} {}", k.name(), size(k), forms(k)).trim_end());
        s.push('\n');
        s.push_str(&wrap(k.description(), &indent, KINDS_WIDTH));
    }
    s.push('\n');
    for note in [
        "gfermat, cyclo-plus, cyclo-minus and cyclo take the graphics card (--device gpu) for the Fermat tests of their \
         members at n = 11 to 23, for b up to a limit proved for each n (2,147,483,647, the largest b of these kinds, at \
         every n; kt kinds --json lists them all), with exact arithmetic under the Gerbicz check; the proofs and every \
         b the card does not take run on the processor. On the processor b^(2^n)+1 and the +1 cyclotomic member have \
         the program's own checked test (--reduce vfft, where it takes n and b), the rest GMP",
        "roof, gm-norm and em-norm run on the processor with GMP: one test per candidate, which is also the proof \
         (Proth's test; for em-norm Pocklington's with F = 3^((p+1)/2), cubings under the Gerbicz check); with \
         --device gpu the power of each test runs on the graphics card (its three-term path where its proved bound \
         allows, the general engine otherwise) under the Gerbicz-Li check, and a prime it reports is recorded only \
         when its certificate is confirmed with GMP",
        "gspiral, gspiral-mirror, gmult and espiral run on the processor with GMP (with --device gpu the probable-prime \
         tests on the graphics card: its base-z path for gspiral, gspiral-mirror and espiral where its proved bound \
         allows, the general engine otherwise, gmult on the general engine but for its few numbers that are also of \
         gspiral's shape; each probable prime confirmed with GMP): a probable-prime test per \
         candidate, then an elliptic-curve proof of each probable prime on the processor (it costs about forty tests of the same size \
         in short trials; not yet measured in a recorded test); a probable prime on a line where c*z^L is a whole \
         number times a unit (the axes and diagonals; six lines on the triangular grid) is reported 'not proved', \
         not as a find, unless the power of the ramified prime is odd",
        "for these eleven kinds --device auto (the default) measures the processor and the graphics card in a short \
         trial and takes the faster, the card when the two are close; a hunt too small to gain from the card, one the \
         card does not take, or a PC without a card runs on the processor, and a resumed hunt keeps the device of its \
         last session. The finds are the same on either device",
    ] {
        s.push_str(&wrap(note, "", KINDS_WIDTH));
    }
    s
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

/// The refusal of the options of the spiral kinds for another kind.
fn no_spiral_options(a: &RecordArgs) -> Result<(), String> {
    if a.l.is_some() || a.row_b.is_some() || a.j.is_some() || a.a_lo.is_some() || a.a_hi.is_some() {
        return Err("--l, --b, --j, --a-lo and --a-hi are for the spiral kinds (gspiral, gspiral-mirror, gmult, espiral)".into());
    }
    Ok(())
}

/// The refusal of the options of the sparse kinds for another kind.
fn no_sparse_options(a: &RecordArgs) -> Result<(), String> {
    no_spiral_options(a)?;
    if a.m.is_some() || a.k_lo.is_some() || a.k_hi.is_some() || a.p_lo.is_some() || a.p_hi.is_some() {
        return Err("--m, --k-lo and --k-hi are for kind roof, --p-lo and --p-hi for kinds gm-norm and em-norm".into());
    }
    Ok(())
}

fn record_target(a: &RecordArgs) -> Result<Target, String> {
    if a.n.is_some() || a.b_lo.is_some() || a.b_hi.is_some() {
        return Err("--n, --b-lo and --b-hi are for the kinds of a base b (gfermat, cyclo-plus, cyclo-minus, cyclo)".into());
    }
    no_sparse_options(a)?;
    let digits = a.digits.ok_or("--digits is needed")?;
    Ok(Target { mode: ModeSpec::Record { k_bits: a.k_bits, k_count: a.k_count, exact: a.exact_digits }, digits, seed: a.seed })
}

/// The target and the request of a hunt of the base family from the record options.
fn base_request(kind: &'static BaseKind, a: &RecordArgs) -> Result<(Target, BaseSpec), String> {
    if a.k_bits != 40 || a.k_count.is_some() {
        return Err(format!("kind {}: --k-bits and --k-count are for the kinds of K*2^m; use --n, --b-lo, --b-hi", kind.name()));
    }
    no_sparse_options(a)?;
    match (a.digits, a.b_lo) {
        (None, None) => return Err(format!("kind {}: give --digits, or --n with --b-lo and --b-hi", kind.name())),
        (Some(_), Some(_)) => {
            return Err(format!("kind {}: give --digits or --b-lo/--b-hi, not both (a range of b sets the size)", kind.name()))
        }
        _ => {}
    }
    let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: a.digits.unwrap_or(0), seed: a.seed };
    Ok((t, BaseSpec { kind, n: a.n, b_lo: a.b_lo, b_hi: a.b_hi }))
}

/// The target and the request of a hunt of the spiral family from the record options.
fn spiral_request(kind: &'static SpiralKind, a: &RecordArgs) -> Result<(Target, SpiralSpec), String> {
    let name = kind.name();
    if a.k_bits != 40 || a.k_count.is_some() || a.exact_digits {
        return Err(format!("kind {name}: --k-bits, --k-count and --exact-digits are for the kinds of K*2^m"));
    }
    if a.n.is_some() || a.b_lo.is_some() || a.b_hi.is_some() {
        return Err(format!("kind {name}: --n, --b-lo and --b-hi are for the kinds of a base b; use --l, --b, --a-lo, --a-hi"));
    }
    if a.m.is_some() || a.k_lo.is_some() || a.k_hi.is_some() || a.p_lo.is_some() || a.p_hi.is_some() {
        return Err(format!("kind {name}: --m, --k-lo, --k-hi, --p-lo and --p-hi are for the sparse kinds; use --l, --b, --a-lo, --a-hi"));
    }
    if a.j.is_some() && !kind.has_j() {
        return Err(format!("kind {name} has no multiplier: --j is for kind gmult"));
    }
    match (a.digits, a.a_lo) {
        (None, None) => return Err(format!("kind {name}: give --digits, or --l, --b, --a-lo and --a-hi")),
        (Some(_), Some(_)) => return Err(format!("kind {name}: give --digits or the range of a, not both")),
        _ => {}
    }
    let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: a.digits.unwrap_or(0), seed: a.seed };
    let spec = SpiralSpec { kind, l: a.l, b: a.row_b, j: a.j, lo: a.a_lo, hi: a.a_hi };
    kt_core::spiralhunt::plan_spiral(&t, &spec)?;
    Ok((t, spec))
}

/// The target and the request of a hunt of the sparse family from the record options.
fn sparse_request(kind: &'static SparseKind, a: &RecordArgs) -> Result<(Target, SparseSpec), String> {
    let name = kind.name();
    no_spiral_options(a)?;
    if a.k_bits != 40 || a.k_count.is_some() || a.exact_digits {
        return Err(format!("kind {name}: --k-bits, --k-count and --exact-digits are for the kinds of K*2^m"));
    }
    if a.n.is_some() || a.b_lo.is_some() || a.b_hi.is_some() {
        return Err(format!("kind {name}: --n, --b-lo and --b-hi are for the kinds of a base b"));
    }
    let (lo, hi) = match kind.form() {
        SparseForm::Roof => {
            if a.p_lo.is_some() || a.p_hi.is_some() {
                return Err("kind roof: --p-lo and --p-hi are for kinds gm-norm and em-norm; use --m, --k-lo, --k-hi".into());
            }
            (a.k_lo, a.k_hi)
        }
        SparseForm::GmNorm | SparseForm::EmNorm => {
            if a.m.is_some() || a.k_lo.is_some() || a.k_hi.is_some() {
                return Err(format!("kind {name}: --m, --k-lo and --k-hi are for kind roof; use --p-lo, --p-hi"));
            }
            (a.p_lo, a.p_hi)
        }
    };
    match (a.digits, lo) {
        (None, None) => return Err(format!("kind {name}: give --digits, or the range of {}", kind.param())),
        (Some(_), Some(_)) => return Err(format!("kind {name}: give --digits or the range of {}, not both", kind.param())),
        _ => {}
    }
    let t = Target { mode: ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: a.digits.unwrap_or(0), seed: a.seed };
    Ok((t, SparseSpec { kind, m: a.m, lo, hi }))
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

/// What `kt prove` found: its lines for people, and the certificate's path when every member is prime.
#[derive(Debug)]
struct Proved {
    lines: Vec<String>,
    /// Each member's verdict, in the kind's order (read by the tests; the lines say the same).
    #[cfg_attr(not(test), allow(dead_code))]
    primes: Vec<bool>,
    /// The certificate written, when every member is prime (read by the tests; the last line names it).
    #[cfg_attr(not(test), allow(dead_code))]
    cert: Option<PathBuf>,
}

/// `kt prove`: each member of `kind` for K and m tested (LLR or Proth on its own form K*2^(m+j)), a line per member,
/// and with every member prime the certificate written to `cert` (made from `default_dir` when None), read back and
/// re-checked with GMP. Every member is tested, so the verdict names each composite one.
fn prove_kind(kind: &'static dyn Kind, k: &str, m: u32, reduce: Reduce, cert: Option<&Path>, default_dir: &Path) -> Result<Proved, String> {
    let given = parse_int(k)?;
    let form = Form::normalise(given.clone(), m)?;
    let mut lines = Vec::new();
    if form.k != given {
        lines.push(format!("K = {given} is even: taken as K = {}, m = {}", form.k, form.m));
    }
    // Every member's form must have K odd, positive and below 2^(m+j), and m + j >= 2 for LLR; the first member has
    // the smallest exponent, so it decides.
    form.check_proth_range().map_err(|e| {
        format!("{e} (the LLR and Proth tests take K*2^m -/+ 1 with K odd and 1 <= K < 2^m; here K has {} bits)", form.k.significant_bits())
    })?;
    if kind.members().iter().any(|mb| mb.is_minus()) && form.m < 2 {
        return Err(format!("LLR needs m >= 2 (m = {}): K*2^m - 1 is then below 4", form.m));
    }
    let reduce = match reduce {
        Reduce::Auto => {
            let r = resolve_auto(&form);
            lines.push(format!("reduce auto: {}", r.name()));
            r
        }
        r => r,
    };
    lines.push(format!("kind {}, K = {}, m = {} ({} digits)", kind.name(), form.k, form.m, kind.digits(&form)));
    let t = std::time::Instant::now();
    let (mut primes, mut tags) = (Vec::new(), Vec::new());
    for mb in kind.members() {
        let f = mb.form(&form);
        let (prime, tag, how) = if mb.is_minus() {
            let r = llr_with(&f, reduce)?;
            (r.prime, r.x, format!("LLR, x = {}", r.x))
        } else {
            let r = proth_with(&f, reduce)?;
            (r.prime, r.base, format!("Proth, a = {}", r.base))
        };
        let verdict = if prime { format!("prime ({how})") } else { "composite".to_string() };
        lines.push(format!("{} = {}: {verdict}", mb.label(), mb.text(&form)));
        primes.push(prime);
        tags.push(tag);
    }
    let secs = t.elapsed().as_secs_f64();
    let (one, _) = kind.words();
    let composite: Vec<String> = kind.members().iter().zip(&primes).filter(|(_, p)| !**p).map(|(mb, _)| mb.label()).collect();
    if !composite.is_empty() {
        let what = if kind.members().len() == 1 { "prime".to_string() } else { format!("{one}: {} composite", composite.join(", ")) };
        lines.push(format!("verdict: not a {what} ({secs:.3} s)"));
        return Ok(Proved { lines, primes, cert: None });
    }
    let path = match cert {
        Some(p) => p.to_path_buf(),
        None => {
            let dir = default_dir.join("certs");
            std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
            dir.join(format!("prove_{}_{}_{}.cert", kind.name(), form.k, form.m))
        }
    };
    kind.prove(&form, &tags, secs, &path)?;
    let format = if kind.record_kind().is_none() { "kt-cert-1" } else { "kt-cert-2" };
    let what = if kind.members().len() == 1 { "prime, proven".to_string() } else { format!("a {one}, every member proven prime") };
    lines.push(format!("verdict: {what} ({secs:.3} s); certificate {} ({format}) written and re-checked with GMP", path.display()));
    Ok(Proved { lines, primes, cert: Some(path) })
}

fn cmd_sieve(t: Target, o: &SieveOpts) -> Result<(), String> {
    let kind = power2(o.kind, "kt sieve")?;
    let threads = threads_or_all(o.threads);
    let plan = search::plan_for(&t, kind)?;
    println!("{}", plan.describe());
    let need = match (finds_target(o.kind, o.twins, o.primes, o.finds.and_then(Finds::count))?, o.minutes) {
        (Some(n), _) => Need::Twins(n),
        (None, _) if o.finds == Some(Finds::Unlimited) => Need::All,
        (None, Some(x)) => Need::Seconds(x * 60.0),
        (None, None) => Need::All,
    };
    let rep = search::sieve_only_for(&t, kind, o.to, threads, need, o.reduce, &mut |s| println!("{}", s.line_for(kind)))?;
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
        kind.words().0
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

/// The closing count line of `kt hunt`. A twin hunt's is as it always was ("t: 1 twins, 120 -1 tests, 2 +1 tests, 2
/// -1 primes, depth 100000, 0.50 s"). The other kinds count the tests of the first member (one per candidate tested,
/// what `--max-tests` counts) apart from those of the later members, and name their finds in their own word.
fn summary_line(kind: &dyn Kind, rec: &HuntRecord) -> String {
    if kind.record_kind().is_none() {
        return format!(
            "{}: {} {}, {} -1 tests, {} +1 tests, {} -1 primes, depth {}, {:.2} s",
            rec.tag,
            rec.twins.len(),
            kind.words().1,
            rec.tests_minus,
            rec.tests_plus,
            rec.minus_primes,
            rec.depth,
            rec.total_seconds
        );
    }
    let finds = kt_core::kind::count_text(kind, rec.twins.len() as u64);
    let tests = if kind.members().len() == 1 {
        format!("{} tests", rec.first_tests())
    } else {
        format!(
            "{} tests of the first member {} ({} prime), {} tests of later members",
            rec.first_tests(),
            kind.members()[0].label(),
            rec.first_primes(),
            rec.later_tests()
        )
    };
    format!("{}: {finds}, {tests}, depth {}, {:.2} s", rec.tag, rec.depth, rec.total_seconds)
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
    let kind = power2(o.kind, "kt hunt family")?;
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
    cfg.kind = kind;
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
    human(&summary_line(kind, &rec));
    if let Some(w) = rec.windows.last() {
        human(&format!(
            "{}: in window {} of K (odd K in [{}, {}), {} survivors), the first window [{}, {})",
            rec.tag, w.window, w.range_lo, w.range_hi, w.survivors, rec.settings.range_lo, rec.settings.range_hi
        ));
    }
    match (&card, &cfg.device_report) {
        // A session on the card: its own summary, not the processor's vector chain, which did not run.
        (Some(_), Some(r)) => human(&format!(
            "{}: batch {}, {:.3} tests/s in its batch trial, arithmetic {}",
            r.name, r.batch, r.tests_per_second, r.arith
        )),
        _ if [Reduce::Fft.name(), Reduce::Vfft.name()].contains(&rec.settings.reduce_resolved.as_str()) => {
            if kind.record_kind().is_none() {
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
            } else {
                // The other kinds run the checked order only, which has no spot checks and no +1 checks.
                human(&format!(
                    "{}: {} fallbacks, largest error {:.4}",
                    rec.settings.reduce_resolved, rec.fft_fallbacks, rec.max_fft_error
                ));
            }
        }
        _ => {}
    }
    if rec.settings.chain == Chain::Checked.name() {
        if kind.record_kind().is_none() {
            human(&format!(
                "checked: {} Gerbicz checks, {} failed, {} probable primes on the -1 side, {} of them pseudoprimes",
                rec.gerbicz_checks, rec.gerbicz_failures, rec.fermat_prp, rec.fermat_pseudoprimes
            ));
        } else {
            human(&format!(
                "checked: {} Gerbicz checks, {} failed, {} probable primes of the first member {}, {} of them pseudoprimes",
                rec.gerbicz_checks,
                rec.gerbicz_failures,
                rec.fermat_prp,
                kind.members()[0].label(),
                rec.fermat_pseudoprimes
            ));
        }
    }
    for tw in &rec.twins {
        let form = Form { k: parse_int(&tw.k)?, m: tw.m };
        human(&format!("  {}  ({} digits, {}): {}", kind.find_text(&form), tw.digits, tw.status, tw.cert));
    }
    Ok(())
}

/// The lines of `kt prove` for a kind of the base family: each member proved (Fermat test first, then N - 1 or
/// N + 1), and with every member prime the certificate written, read back and re-checked; on at most `threads`
/// threads (the proof in a pool of that many, the re-check with that many).
fn prove_base(kind: &'static BaseKind, b: u64, n: u32, cert: Option<&Path>, default_dir: &Path, threads: usize) -> Result<Vec<String>, String> {
    kind.check_n(n)?;
    kind.check_b(b)?;
    let mut lines = vec![kt_core::basehunt::path_line(kind)];
    let t0 = std::time::Instant::now();
    // The proof has at most two calculations side by side (Q^m beside the long Lucas chain of an N + 1 proof).
    let out = kt_core::kind::base_proof::on_threads(threads.min(2), || kt_core::basehunt::test_candidate(kind, b, n))??;
    for &(m, prime) in &out.tested {
        let digits = kt_core::kind::base::digits_of(&m.value(b, n));
        lines.push(format!(
            "{} ({digits} digits): {}",
            m.text(b, n),
            if prime { format!("prime ({})", m.proof_name()) } else { "composite".into() }
        ));
    }
    for m in &kind.members()[out.tested.len()..] {
        lines.push(format!("{}: not tested (an earlier member is composite)", m.text(b, n)));
    }
    if out.proofs.len() < kind.members().len() {
        lines.push(format!("not a {}: {}", kind.words().0, kind.find_text(b, n)));
        lines.push(format!("verdict: not a {}", kind.words().0));
        return Ok(lines);
    }
    let path = match cert {
        Some(p) => p.to_path_buf(),
        None => default_dir.join("certs").join(format!("prove_{}_{b}_{n}.cert", kind.name())),
    };
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    }
    kt_core::kind::base_proof::prove_find_with(kind, b, n, &out.proofs, t0.elapsed().as_secs_f64(), &path, threads)?;
    lines.push(format!("{} proven: {} ({} digits)", kind.words().0, kind.find_text(b, n), kind.digits(b, n)));
    lines.push(format!("certificate: {} (re-checked)", path.display()));
    lines.push(prove_verdict(kind.words().0, kind.members().len(), &path, "kt-base-cert-1"));
    Ok(lines)
}

/// The last line of `kt prove` for a find of the base, sparse or spiral family, worded as for the kinds of K*2^m.
fn prove_verdict(one: &str, members: usize, path: &Path, format: &str) -> String {
    let what = if members == 1 { "prime, proven".to_string() } else { format!("a {one}, every member proven prime") };
    format!("verdict: {what}; certificate {} ({format}) written and re-checked", path.display())
}

/// The target of finds of a hunt of the base, sparse or spiral family: --twins, --primes or --finds; none with
/// --finds none, --minutes or --max-tests; else 1. A hunt over a range given on the command line that takes the
/// default says so in its first lines, since it may stop long before the end of its range.
fn range_target(any: AnyKind, o: &HuntOpts, tag: &str, ranged: bool) -> Result<Option<u64>, String> {
    let unlimited = o.finds == Some(Finds::Unlimited);
    Ok(match finds_target(any, o.twins, o.primes, o.finds.and_then(Finds::count))? {
        Some(n) => Some(n),
        None if unlimited || o.minutes.is_some() || o.max_tests.is_some() => None,
        None => {
            if ranged {
                let (one, many) = any.words();
                let more = match many {
                    "twins" => "--twins N",
                    "primes" => "--primes N",
                    _ => "--finds N",
                };
                human(&format!(
                    "[{tag}] stops after 1 {one} (the default target); give {more} for more, or --finds none to search the whole range"
                ));
            }
            Some(1)
        }
    })
}

/// The card for a hunt of the base family (`--device gpu`): the refusals of [`front::base_card_refusal`], card number
/// `index` opened, its chain checked against GMP at the hunt's n and b, the batch trial, and the device with the
/// trial's batch; `cfg` gets the report. Every reason not to use the card is an error.
fn base_card_for_hunt(cfg: &mut HuntConfig, spec: &BaseSpec, index: usize) -> Result<kt_gpu::base::BaseCardDevice, String> {
    if let Some(why) = front::base_card_refusal(&cfg.target, spec)? {
        return Err(format!("--device gpu: {why}; use --device cpu"));
    }
    base_card_open(cfg, spec, index, &|why| format!("--device gpu: {why}; use --device cpu")).map(|o| o.dev)
}

/// Card number `index` opened for a hunt of the base family that it takes, its chain checked against GMP at the
/// hunt's n and b for every member it will test, the batch trial, and the device with the trial's batch; `cfg` gets
/// the report. A failed check is said through `wrap`.
fn base_card_open(
    cfg: &mut HuntConfig,
    spec: &BaseSpec,
    index: usize,
    wrap: &dyn Fn(String) -> String,
) -> Result<auto::Opened<kt_gpu::base::BaseCardDevice>, String> {
    let tag = cfg.tag.clone();
    let plan = kt_core::basehunt::plan_base(&cfg.target, spec)?;
    let m = spec.kind.members()[0];
    let b0 = if kt_gpu::base::card_takes(m, plan.lo, plan.n) { plan.lo } else { plan.b_of(plan.candidates - 1) };
    let mut card = kt_gpu::Card::open(index)?;
    let name = card.info().name.clone();
    // Every member the card will test is checked against GMP first: for cyclo the -1 number as well (its own fold).
    for (j, &mj) in spec.kind.members().iter().enumerate() {
        let bj = if j == 0 || kt_gpu::base::card_takes(mj, b0, plan.n) { b0 } else { plan.b_of(plan.candidates - 1) };
        if j > 0 && !kt_gpu::base::card_takes(mj, bj, plan.n) {
            continue;
        }
        kt_gpu::base::check_at(&mut card, mj, bj, plan.n, 64)
            .map_err(|e| wrap(format!("the graphics card {name} failed its check of {} at the hunt's size ({e})", mj.label())))?;
        human(&format!("[{tag}] the graphics card {name} passed its check of {} at n = {}, b = {bj} (64 steps against GMP)", mj.label(), plan.n));
    }
    // 0.8.0: the trial tries no batch larger than the tests the hunt can make, for a time in proportion to them.
    let most = kt_core::basehunt::tests_ahead(&plan, cfg.twins, cfg.max_tests);
    let report = kt_gpu::base::base_trial(&mut card, m, b0, plan.n, 1.0, usize::try_from(most).unwrap_or(usize::MAX))?;
    human(&format!("[{tag}] the card's arithmetic at this size: {}", report.arith));
    for &(b, rate) in &report.trial {
        let taken = if b == report.batch { "  <- taken" } else { "" };
        human(&format!("[{tag}] batch trial on {name}: batch {b}: {} tests/s{taken}", kt_core::autodevice::rate_text(rate)));
    }
    emit(
        "trial",
        json!({
            "device": "gpu",
            "name": name,
            "card": index,
            "arith": report.arith,
            "rows": report.trial.iter().map(|&(b, r)| json!({ "batch": b, "tests_per_second": r })).collect::<Vec<_>>(),
            "batch": report.batch,
            "tests_per_second": report.tests_per_second,
            "kept": false,
        }),
    );
    let dev = kt_gpu::base::BaseCardDevice::new(card).with_batch(plan.n, report.batch);
    let tests_per_second = report.tests_per_second;
    cfg.device_report = Some(report);
    Ok(auto::Opened { dev, name, tests_per_second, whole: true })
}

/// `--device auto` for a hunt of the base family; see [`auto::choose`]. The processor's rate is that of the first
/// member's Fermat test on the path a hunt takes (the faster of GMP and the program's own checked test where that
/// takes the window, GMP alone with `--reduce generic`), with the hunt's threads.
fn base_auto(cfg: &mut HuntConfig, spec: &BaseSpec, index: usize) -> Result<Option<kt_gpu::base::BaseCardDevice>, String> {
    use kt_core::basehunt::{processor_path, time_processor, BasePath};
    // A plan that cannot be made is the hunt's own error, given by the hunt.
    let Ok(plan) = kt_core::basehunt::plan_base(&cfg.target, spec) else { return Ok(None) };
    let path = cfg.results.join(format!("{}.json", cfg.tag));
    let existing = if path.exists() { search::read_record(&path).ok() } else { None };
    let refusal = if cfg.reduce == kt_core::proof::Reduce::Generic {
        Some("--reduce generic runs GMP on the processor".to_string())
    } else {
        front::base_card_refusal(&cfg.target, spec)?
    };
    let per = spec.kind.tests_per_find(plan.n, plan.ln_n, kt_core::costdepth::COST_START);
    let work = auto::work(cfg, plan.candidates, plan.explicit, Some(per));
    let (tag, threads, reduce) = (cfg.tag.clone(), cfg.threads, cfg.reduce);
    let label = spec.kind.members()[0].label();
    // The path the processor would take, by the hunt's own rule from the same times ([`processor_path`]); the run on
    // all the threads uses it too, and the times go on to the hunt where it runs on the processor.
    let path = std::cell::Cell::new(BasePath::Gmp);
    let timed = std::cell::RefCell::new(None);
    let mut single = || {
        let t = time_processor(&plan, reduce);
        let (p, why, per_test) = processor_path(&plan, reduce, &t)?;
        path.set(p);
        let estimated = t.estimated_on(p);
        *timed.borrow_mut() = Some(t);
        let size = kt_core::basehunt::run_size(&plan, p);
        let how = if estimated { format!("; {}", kt_core::autodevice::PART_OF_A_TEST) } else { String::new() };
        human(&format!("[{tag}] processor: {per_test:.6} s per Fermat test of {label} on one thread ({why}; {size} at a time{how})"));
        Ok((per_test * size as f64, size as f64))
    };
    let mut all = || kt_core::basehunt::rate_on_threads(&plan, path.get(), threads);
    let card = auto::choose(
        cfg,
        existing.as_ref(),
        refusal,
        work,
        &mut auto::CpuProbe { single: &mut single, all: &mut all },
        &mut |c| base_card_open(c, spec, index, &|why| why),
    )?;
    if card.is_none() {
        cfg.base_timed = timed.into_inner();
    }
    Ok(card)
}

/// `kt hunt record` for a kind of the base family: on the processor (GMP or the program's own checked test), or
/// with --device gpu the Fermat tests of its members on the graphics card where it takes them.
fn cmd_hunt_base(t: Target, spec: BaseSpec, o: &HuntOpts, tag: String) -> Result<(), String> {
    let kind = spec.kind;
    let any = AnyKind::Base(kind);
    if o.device == "gpu" {
        if let Some(why) = front::base_card_refusal(&t, &spec)? {
            return Err(format!("--device gpu: {why}; use --device cpu"));
        }
        if o.card > 0 && o.card >= kt_gpu::devices().len() {
            return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
        }
    }
    if o.device == "auto" && o.card > 0 && o.card >= kt_gpu::devices().len() {
        return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
    }
    let results = o.results.clone().unwrap_or_else(default_results);
    let threads = threads_or_all(o.threads);
    let mut settings = started_settings(&t, o, threads);
    settings["n"] = json!(spec.n);
    settings["b_lo"] = json!(spec.b_lo);
    settings["b_hi"] = json!(spec.b_hi);
    emit(
        "started",
        json!({
            "version": env!("CARGO_PKG_VERSION"),
            "pid": std::process::id(),
            "kind": kind.name(),
            "results": results.display().to_string(),
            "record": results.join(format!("{tag}.json")).display().to_string(),
            "resume": results.join(format!("{tag}.json")).exists(),
            "settings": settings,
            "command": std::env::args().collect::<Vec<_>>(),
        }),
    );
    human(&format!("[{tag}] results folder: {}", results.display()));
    let mut cfg = HuntConfig::new(t, &tag, &results);
    cfg.base = Some(spec);
    cfg.depth = o.depth;
    cfg.threads = threads;
    cfg.twins = range_target(any, o, &tag, spec.b_lo.is_some())?;
    cfg.max_seconds = o.minutes.map(|m| m * 60.0);
    cfg.max_tests = o.max_tests;
    cfg.batch = o.batch;
    cfg.reduce = o.reduce;
    cfg.next_window = match o.next_window.as_str() {
        "on" => Some(true),
        "off" => Some(false),
        _ => None,
    };
    let card = match o.device.as_str() {
        "gpu" => Some(base_card_for_hunt(&mut cfg, &spec, o.card)?),
        "auto" => base_auto(&mut cfg, &spec, o.card)?,
        _ => None,
    };
    let why = match (o.device.as_str(), cfg.device_choice.as_ref()) {
        ("gpu", _) => "asked for (--device gpu)",
        (_, Some(c)) => c.why.as_str(),
        ("auto", None) => auto::NO_PLAN,
        _ => "asked for (--device cpu)",
    };
    auto::device_event(&o.device, card.as_ref().map(|c| c.base_name()), card.is_some().then_some(o.card), threads, why, cfg.device_choice.as_ref());
    let stop = Arc::new(AtomicBool::new(false));
    let flag = stop.clone();
    let progress = PROGRESS.get().cloned();
    let _ = ctrlc::set_handler(move || {
        if !flag.swap(true, Ordering::SeqCst) {
            eprintln!("Ctrl+C: stopping after this batch (checkpoint follows)");
            if let Some(p) = &progress {
                p.emit("stopping", json!({ "by": "signal" }));
            }
        }
    });
    cfg.progress = PROGRESS.get().cloned();
    let rec = search::hunt_with(&cfg, &stop, card.as_ref().map(|c| c as &dyn FermatDevice))?;
    human(&format!(
        "{}: {}, {} tests of the first member {} ({} prime), {} tests of later members, depth {}, {:.2} s",
        rec.tag,
        any.count_text(rec.twins.len() as u64),
        rec.first_tests(),
        kind.members()[0].label(),
        rec.first_primes(),
        rec.later_tests(),
        rec.depth,
        rec.total_seconds
    ));
    if let Some(w) = rec.windows.last() {
        human(&format!(
            "{}: in window {} of b ([{}, {}), {} survivors), the first window [{}, {})",
            rec.tag, w.window, w.range_lo, w.range_hi, w.survivors, rec.settings.range_lo, rec.settings.range_hi
        ));
    }
    for tw in &rec.twins {
        let b: u64 = tw.k.parse().map_err(|_| format!("bad b {} in the record", tw.k))?;
        human(&format!("  {}  ({} digits, {}): {}", kind.find_text(b, tw.m), tw.digits, tw.status, tw.cert));
    }
    Ok(())
}

/// The card for a hunt of the sparse or spiral family (`--device gpu`) whose test is `test`: the refusal of
/// [`front::general_card_refusal`] for the window's largest numbers `sample`, card number `index` opened, each path
/// those numbers take checked against GMP on them (48 steps), a short trial of its rate on those paths, and the
/// device; `cfg` gets the report. Every reason not to use the card is an error.
fn general_card_for_hunt(
    cfg: &mut HuntConfig,
    sample: &[(rug::Integer, u64)],
    test: kt_gpu::huntcard::HuntTest,
    index: usize,
) -> Result<kt_gpu::general::GeneralCardDevice, String> {
    if let Some(why) = front::general_card_refusal(sample) {
        return Err(format!("--device gpu: {why}; use --device cpu"));
    }
    if index > 0 && index >= kt_gpu::devices().len() {
        return Err(kt_gpu::card::no_such_card(index, kt_gpu::devices().len()));
    }
    general_card_open(cfg, sample, test, index, &|why| format!("--device gpu: {why}; use --device cpu")).map(|o| o.dev)
}

/// Card number `index` opened for a hunt of the sparse or spiral family whose window's largest numbers are `sample`
/// (the card takes them) and whose test is `test`: each path the numbers take (the three-term or base-z path where it
/// takes them, the general engine, always, as their fallback) checked against GMP on them (48 steps), and a short
/// trial of its rate on those paths, routed as the hunt routes them; `cfg` gets the report. A failed check is said
/// through `wrap` (the words of `--device gpu`, or as they are for `--device auto`).
fn general_card_open(
    cfg: &mut HuntConfig,
    sample: &[(rug::Integer, u64)],
    test: kt_gpu::huntcard::HuntTest,
    index: usize,
    wrap: &dyn Fn(String) -> String,
) -> Result<auto::Opened<kt_gpu::general::GeneralCardDevice>, String> {
    let tag = cfg.tag.clone();
    let card = kt_gpu::Card::open(index)?;
    let name = card.info().name.clone();
    let checked = kt_gpu::huntcard::check_hunt(&card, sample, test, 48)
        .map_err(|e| wrap(format!("the graphics card {name} failed its check at the hunt's size ({e})")))?;
    let bits = sample.iter().map(|(n, _)| n.significant_bits()).max().unwrap_or(0);
    let each = if checked.len() > 1 { " each" } else { "" };
    human(&format!(
        "[{tag}] the graphics card {name} passed its check of {} at {bits} bits (48 steps{each} against GMP)",
        kt_gpu::huntcard::checked_words(&checked)
    ));
    let trial = kt_gpu::huntcard::hunt_trial(&card, sample, test, 1.0)?;
    let report = trial.report;
    human(&format!("[{tag}] the card's arithmetic at this size: {}", report.arith));
    human(&format!(
        "[{tag}] trial on {name}: batch {}: {} tests/s ({})",
        report.batch,
        kt_core::autodevice::rate_text(report.tests_per_second),
        front::trial_words(trial.whole)
    ));
    emit(
        "trial",
        json!({
            "device": "gpu",
            "name": name,
            "card": index,
            "arith": report.arith,
            "rows": report.trial.iter().map(|&(b, r)| json!({ "batch": b, "tests_per_second": r })).collect::<Vec<_>>(),
            "batch": report.batch,
            "tests_per_second": report.tests_per_second,
            "rate_source": front::rate_source_of(trial.whole),
            "kept": false,
        }),
    );
    let tests_per_second = report.tests_per_second;
    cfg.device_report = Some(report);
    Ok(auto::Opened { dev: kt_gpu::general::GeneralCardDevice::new(card), name, tests_per_second, whole: trial.whole })
}

/// The "device" event of a hunt of the sparse or spiral family (with `--device auto`, its choice).
fn general_device_event(o: &HuntOpts, card: Option<&kt_gpu::general::GeneralCardDevice>, threads: usize, choice: Option<&kt_core::autodevice::DeviceChoice>) {
    let why = match (o.device.as_str(), choice) {
        ("gpu", _) => "asked for (--device gpu): the tests' powers on the graphics card (its three-term or base-z path where it takes the numbers, else its general engine), the bases, proofs and certificates on the processor",
        (_, Some(c)) => c.why.as_str(),
        ("auto", None) => auto::NO_PLAN,
        _ => "asked for (--device cpu)",
    };
    auto::device_event(&o.device, card.map(|c| c.general_name()), card.is_some().then_some(o.card), threads, why, choice);
}

/// The single-thread time of a test (the median of a few of the hunt's tests, or above the budget an estimate from
/// part of one), said in one line with how it was found.
fn processor_single_test(tag: &str, times: kt_core::autodevice::TestTimes) -> Result<(f64, f64), String> {
    if times.samples.is_empty() && times.estimate.is_none() {
        return Err("no test was timed on the processor".into());
    }
    let t = times.seconds().max(1e-9);
    human(&format!("[{tag}] processor: {t:.6} s per test on one thread (GMP, {})", times.words()));
    Ok((t, 1.0))
}

/// `--device auto` for a hunt of the sparse or spiral family: the card's sample (or why it does not take the hunt's
/// numbers) and the hunt's test, the work ahead, the processor's single-thread test times (`time_tests`) and its run
/// of one test on each of the hunt's threads at once (`on_threads`) given; see [`auto::choose`].
#[allow(clippy::too_many_arguments)]
fn general_auto(
    cfg: &mut HuntConfig,
    sample: Result<Vec<(rug::Integer, u64)>, String>,
    test: kt_gpu::huntcard::HuntTest,
    work: kt_core::autodevice::Work,
    index: usize,
    time_tests: &mut dyn FnMut() -> kt_core::autodevice::TestTimes,
    on_threads: &mut dyn FnMut(usize) -> f64,
) -> Result<Option<kt_gpu::general::GeneralCardDevice>, String> {
    let path = cfg.results.join(format!("{}.json", cfg.tag));
    let existing = if path.exists() { search::read_record(&path).ok() } else { None };
    let (tag, threads) = (cfg.tag.clone(), cfg.threads);
    let (sample, refusal) = match sample {
        Ok(s) => (s, None),
        Err(why) => (Vec::new(), Some(why)),
    };
    auto::choose(
        cfg,
        existing.as_ref(),
        refusal,
        work,
        &mut auto::CpuProbe { single: &mut || processor_single_test(&tag, time_tests()), all: &mut || on_threads(threads) },
        &mut |c| general_card_open(c, &sample, test, index, &|why| why),
    )
}

/// The lines of `kt prove` for a kind of the sparse family: Proth's test (em-norm: Pocklington's), which is the
/// proof, and for a prime the certificate written, read back and re-checked.
fn prove_sparse(kind: &'static SparseKind, level: u32, c: u64, cert: Option<&Path>, default_dir: &Path) -> Result<Vec<String>, String> {
    kind.check(level, c)?;
    let mut lines = vec![kt_core::sparsehunt::path_line(kind)];
    let out = kt_core::sparsehunt::test_candidate(kind, level, c)?;
    let text = kind.text(level, c);
    let digits = kind.digits(level, c);
    let Some(a) = out.prime else {
        let how = if kind.radix() == 3 {
            "Pocklington's test: a^((N-1)/3) is neither 1 nor a cube root of 1"
        } else {
            "Proth's test with a base of Jacobi symbol -1"
        };
        lines.push(format!("{text} ({digits} digits): composite ({how})"));
        lines.push(format!("not a {}: {text}", kind.words().0));
        lines.push(format!("verdict: not a {}", kind.words().0));
        return Ok(lines);
    };
    lines.push(format!("{text} ({digits} digits): prime ({}, a = {a})", kind.proof_name()));
    let path = match cert {
        Some(p) => p.to_path_buf(),
        None => default_dir.join("certs").join(match kind.form() {
            SparseForm::Roof => format!("prove_{}_{c}_{level}.cert", kind.name()),
            SparseForm::GmNorm | SparseForm::EmNorm => format!("prove_{}_{c}.cert", kind.name()),
        }),
    };
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    }
    kt_core::kind::sparse_proof::prove_find(kind, level, c, a, out.seconds, &path)?;
    lines.push(format!("{} proven: {text} ({digits} digits)", kind.words().0));
    lines.push(format!("certificate: {} (re-checked)", path.display()));
    lines.push(prove_verdict(kind.words().0, 1, &path, "kt-sparse-cert-1"));
    Ok(lines)
}

/// `kt hunt record` for a kind of the sparse family: on the processor with GMP, or with --device gpu the powers of
/// its tests on the graphics card (its three-term path where its proved bound allows, the general engine otherwise).
fn cmd_hunt_sparse(t: Target, spec: SparseSpec, o: &HuntOpts, tag: String) -> Result<(), String> {
    let kind = spec.kind;
    let any = AnyKind::Sparse(kind);
    let sample = if o.device == "gpu" {
        let s = front::sparse_card_sample(&kt_core::sparsehunt::plan_sparse(&t, &spec)?)
            .map_err(|why| format!("--device gpu: {why}; use --device cpu"))?;
        if o.card > 0 && o.card >= kt_gpu::devices().len() {
            return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
        }
        s
    } else {
        if o.device == "auto" && o.card > 0 && o.card >= kt_gpu::devices().len() {
            return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
        }
        Vec::new()
    };
    let results = o.results.clone().unwrap_or_else(default_results);
    let threads = threads_or_all(o.threads);
    let mut settings = started_settings(&t, o, threads);
    settings["m"] = json!(spec.m);
    settings[format!("{}_lo", kind.param())] = json!(spec.lo);
    settings[format!("{}_hi", kind.param())] = json!(spec.hi);
    emit(
        "started",
        json!({
            "version": env!("CARGO_PKG_VERSION"),
            "pid": std::process::id(),
            "kind": kind.name(),
            "results": results.display().to_string(),
            "record": results.join(format!("{tag}.json")).display().to_string(),
            "resume": results.join(format!("{tag}.json")).exists(),
            "settings": settings,
            "command": std::env::args().collect::<Vec<_>>(),
        }),
    );
    human(&format!("[{tag}] results folder: {}", results.display()));
    let mut cfg = HuntConfig::new(t, &tag, &results);
    cfg.sparse = Some(spec);
    cfg.depth = o.depth;
    cfg.threads = threads;
    cfg.twins = range_target(any, o, &tag, spec.lo.is_some())?;
    cfg.max_seconds = o.minutes.map(|m| m * 60.0);
    cfg.max_tests = o.max_tests;
    cfg.batch = o.batch;
    cfg.next_window = match o.next_window.as_str() {
        "on" => Some(true),
        "off" => Some(false),
        _ => None,
    };
    let card = match o.device.as_str() {
        "gpu" => Some(general_card_for_hunt(&mut cfg, &sample, front::sparse_card_test(kind), o.card)?),
        // A plan that cannot be made is the hunt's own error, given by the hunt.
        "auto" => match kt_core::sparsehunt::plan_sparse(&cfg.target, &spec) {
            Ok(plan) => {
                let per = kt_core::sparsehunt::window_tests_per_find(&plan, kt_core::costdepth::COST_START);
                let work = auto::work(&cfg, plan.candidates, plan.explicit, Some(per));
                general_auto(&mut cfg, front::sparse_card_sample(&plan), front::sparse_card_test(kind), work, o.card, &mut || kt_core::sparsehunt::time_compared_timed(&plan), &mut |t| kt_core::sparsehunt::rate_on_threads(&plan, t))?
            }
            Err(_) => None,
        },
        _ => None,
    };
    general_device_event(o, card.as_ref(), threads, cfg.device_choice.as_ref());
    let stop = Arc::new(AtomicBool::new(false));
    let flag = stop.clone();
    let progress = PROGRESS.get().cloned();
    let _ = ctrlc::set_handler(move || {
        if !flag.swap(true, Ordering::SeqCst) {
            eprintln!("Ctrl+C: stopping after this batch (checkpoint follows)");
            if let Some(p) = &progress {
                p.emit("stopping", json!({ "by": "signal" }));
            }
        }
    });
    cfg.progress = PROGRESS.get().cloned();
    let rec = search::hunt_with(&cfg, &stop, card.as_ref().map(|c| c as &dyn FermatDevice))?;
    human(&format!(
        "{}: {}, {} tests, depth {}, {} checks of the squarings ({} failed), {:.2} s",
        rec.tag,
        any.count_text(rec.twins.len() as u64),
        rec.first_tests(),
        rec.depth,
        rec.gerbicz_checks,
        rec.gerbicz_failures,
        rec.total_seconds
    ));
    if let Some(w) = rec.windows.last() {
        human(&format!(
            "{}: in window {} of {} ([{}, {}), {} survivors), the first window [{}, {})",
            rec.tag,
            w.window,
            kind.param(),
            w.range_lo,
            w.range_hi,
            w.survivors,
            rec.settings.range_lo,
            rec.settings.range_hi
        ));
    }
    for tw in &rec.twins {
        let c: u64 = tw.k.parse().map_err(|_| format!("bad {} {} in the record", kind.param(), tw.k))?;
        let level = if kind.form() == SparseForm::Roof { tw.m } else { 0 };
        human(&format!("  {}  ({} digits, {}): {}", kind.text(level, c), tw.digits, tw.status, tw.cert));
    }
    Ok(())
}

/// The lines of `kt prove` for a kind of the spiral family: the probable-prime test, then the elliptic-curve proof,
/// and for a proved prime the certificate written, read back and checked; for a probable prime not proved, which
/// other kind proves it, if any.
fn prove_spiral(kind: &'static SpiralKind, p: SpiralParams, cert: Option<&Path>, default_dir: &Path) -> Result<Vec<String>, String> {
    use kt_core::kind::cm_proof::CmOutcome;
    kind.check(&p)?;
    let mut lines = vec![kt_core::spiralhunt::path_line(kind)];
    let out = kt_core::spiralhunt::test_candidate(kind, &p)?;
    let text = kind.text(&p);
    let digits = kind.digits(&p);
    match out.proof {
        None => {
            lines.push(format!("{text} ({digits} digits): composite (Fermat's test to base 3 fails)"));
            lines.push(format!("not a prime: {text}"));
            lines.push("verdict: not a prime".into());
        }
        Some(CmOutcome::NotProved { reason, composite: true, .. }) => {
            lines.push(format!("{text} ({digits} digits): composite ({reason})"));
            lines.push(format!("not a prime: {text}"));
            lines.push("verdict: not a prime".into());
        }
        Some(CmOutcome::NotProved { reason, .. }) => {
            lines.push(format!("{text} ({digits} digits): a probable prime, {reason}"));
            lines.push(format!("not proved: {text} (no certificate written)"));
            // 0.5.0 (T57): another kind is named only when the number is of its form.
            lines.push(format!("other kinds: {}", kt_core::spiralhunt::other_kind_text(&kind.value(&p))));
            lines.push("verdict: a probable prime, not proved by this method (no certificate)".into());
        }
        Some(CmOutcome::Proved { cert: mut c, stats }) => {
            c.seconds = out.seconds;
            lines.push(format!(
                "{text} ({digits} digits): prime ({}; {} point{} tried, {:.3} s, the probable-prime test {:.3} s)",
                kind.proof_name(),
                stats.points,
                if stats.points == 1 { "" } else { "s" },
                out.seconds,
                out.prp_seconds
            ));
            let path = match cert {
                Some(x) => x.to_path_buf(),
                None => default_dir.join("certs").join(format!("prove_{}_{}_{}_{}.cert", kind.name(), p.a, p.b, p.l)),
            };
            if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
                std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
            }
            kt_core::kind::cm_proof::prove_find(&c, &path)?;
            lines.push(format!("prime proven: {text} ({digits} digits)"));
            lines.push(format!("certificate: {} (re-checked)", path.display()));
            lines.push(prove_verdict("prime", 1, &path, "kt-cm-cert-1"));
        }
    }
    Ok(lines)
}

/// `kt hunt record` for a kind of the spiral family: on the processor with GMP, or with --device gpu the
/// probable-prime tests on the graphics card (its base-z path where its proved bound allows, the general engine
/// otherwise; gmult on the general engine but for its numbers also of gspiral's shape), the proofs on the processor.
fn cmd_hunt_spiral(t: Target, spec: SpiralSpec, o: &HuntOpts, tag: String) -> Result<(), String> {
    let kind = spec.kind;
    let any = AnyKind::Spiral(kind);
    let sample = if o.device == "gpu" {
        let s = front::spiral_card_sample(&kt_core::spiralhunt::plan_spiral(&t, &spec)?)
            .map_err(|why| format!("--device gpu: {why}; use --device cpu"))?;
        if o.card > 0 && o.card >= kt_gpu::devices().len() {
            return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
        }
        s
    } else {
        if o.device == "auto" && o.card > 0 && o.card >= kt_gpu::devices().len() {
            return Err(kt_gpu::card::no_such_card(o.card, kt_gpu::devices().len()));
        }
        Vec::new()
    };
    let results = o.results.clone().unwrap_or_else(default_results);
    let threads = threads_or_all(o.threads);
    let mut settings = started_settings(&t, o, threads);
    settings["L"] = json!(spec.l);
    settings["b"] = json!(spec.b);
    settings["j"] = json!(spec.j);
    settings["a_lo"] = json!(spec.lo);
    settings["a_hi"] = json!(spec.hi);
    emit(
        "started",
        json!({
            "version": env!("CARGO_PKG_VERSION"),
            "pid": std::process::id(),
            "kind": kind.name(),
            "results": results.display().to_string(),
            "record": results.join(format!("{tag}.json")).display().to_string(),
            "resume": results.join(format!("{tag}.json")).exists(),
            "settings": settings,
            "command": std::env::args().collect::<Vec<_>>(),
        }),
    );
    human(&format!("[{tag}] results folder: {}", results.display()));
    let mut cfg = HuntConfig::new(t, &tag, &results);
    cfg.spiral = Some(spec);
    cfg.depth = o.depth;
    cfg.threads = threads;
    cfg.twins = range_target(any, o, &tag, spec.lo.is_some())?;
    cfg.max_seconds = o.minutes.map(|m| m * 60.0);
    cfg.max_tests = o.max_tests;
    cfg.batch = o.batch;
    cfg.next_window = match o.next_window.as_str() {
        "on" => Some(true),
        "off" => Some(false),
        _ => None,
    };
    let card = match o.device.as_str() {
        "gpu" => Some(general_card_for_hunt(&mut cfg, &sample, kt_gpu::huntcard::HuntTest::Fermat3, o.card)?),
        "auto" => match kt_core::spiralhunt::plan_spiral(&cfg.target, &spec) {
            Ok(plan) => {
                // No checked heuristic of how often these numbers are prime: the target of finds gives no bound.
                let work = auto::work(&cfg, plan.candidates, plan.explicit, None);
                general_auto(&mut cfg, front::spiral_card_sample(&plan), kt_gpu::huntcard::HuntTest::Fermat3, work, o.card, &mut || kt_core::spiralhunt::time_compared_timed(&plan), &mut |t| kt_core::spiralhunt::rate_on_threads(&plan, t))?
            }
            Err(_) => None,
        },
        _ => None,
    };
    general_device_event(o, card.as_ref(), threads, cfg.device_choice.as_ref());
    let stop = Arc::new(AtomicBool::new(false));
    let flag = stop.clone();
    let progress = PROGRESS.get().cloned();
    let _ = ctrlc::set_handler(move || {
        if !flag.swap(true, Ordering::SeqCst) {
            eprintln!("Ctrl+C: stopping after this batch (checkpoint follows)");
            if let Some(p) = &progress {
                p.emit("stopping", json!({ "by": "signal" }));
            }
        }
    });
    cfg.progress = PROGRESS.get().cloned();
    let rec = search::hunt_with(&cfg, &stop, card.as_ref().map(|c| c as &dyn FermatDevice))?;
    human(&format!(
        "{}: {} proved, {} probable primes not proved by this method, {} tests, depth {}, {} checks of the squarings ({} failed), {:.2} s",
        rec.tag,
        any.count_text(rec.twins.len() as u64),
        kt_core::spiralhunt::not_proved(&rec),
        rec.first_tests(),
        rec.depth,
        rec.gerbicz_checks,
        rec.gerbicz_failures,
        rec.total_seconds
    ));
    if let Some(w) = rec.windows.last() {
        human(&format!(
            "{}: in window {} of a ([{}, {}), {} survivors), the first window [{}, {})",
            rec.tag, w.window, w.range_lo, w.range_hi, w.survivors, rec.settings.range_lo, rec.settings.range_hi
        ));
    }
    let b: i64 = rec.settings.k.as_deref().and_then(|b| b.parse().ok()).ok_or("bad b in the record")?;
    let j = rec.settings.e.unwrap_or(0);
    for tw in &rec.twins {
        let a: i64 = tw.k.parse().map_err(|_| format!("bad a {} in the record", tw.k))?;
        human(&format!("  {}  ({} digits, {}): {}", kind.text(&SpiralParams { l: tw.m, a, b, j }), tw.digits, tw.status, tw.cert));
    }
    for r in rec.rejected.iter().filter(|r| r.reason.starts_with("not proved")) {
        let a: i64 = r.k.parse().map_err(|_| format!("bad a {} in the record", r.k))?;
        human(&format!("  not proved: {}  ({})", kind.text(&SpiralParams { l: r.m, a, b, j }), r.reason));
    }
    Ok(())
}

/// "--a", "--a and --b", "--a, --b and --c".
fn option_list(names: &[&str]) -> String {
    let n: Vec<String> = names.iter().map(|s| format!("--{s}")).collect();
    match n.len() {
        0 => String::new(),
        1 => n[0].clone(),
        k => format!("{} and {}", n[..k - 1].join(", "), n[k - 1]),
    }
}

/// The options of `kt prove` that name the candidate, checked against the kind's family: one message names what
/// the kind takes, what is missing and what is not for it (and which kinds it is for).
fn prove_options(kind: AnyKind, given: &[(&'static str, bool)]) -> Result<(), String> {
    let (needs, what): (&[&str], &str) = match kind {
        AnyKind::Power2(_) => (&["k", "m"], "the first member K*2^m -/+ 1"),
        AnyKind::Base(_) => (&["b", "n"], "the base b and the level n"),
        AnyKind::Sparse(sk) if sk.form() == SparseForm::Roof => (&["k", "m"], "2^(2m)-k*2^m+1"),
        AnyKind::Sparse(_) => (&["p"], "the prime p"),
        AnyKind::Spiral(zk) if zk.has_j() => (&["a", "b", "l", "j"], "z = a + b*i, the power L and the power j of (1+i)"),
        AnyKind::Spiral(_) => (&["a", "b", "l"], "z = a + b*i or a + b*w, and the power L"),
    };
    let missing: Vec<&str> = needs.iter().copied().filter(|o| !given.iter().any(|(g, set)| g == o && *set)).collect();
    let extra: Vec<&str> = given.iter().filter(|(g, set)| *set && !needs.contains(g)).map(|(g, _)| *g).collect();
    if missing.is_empty() && extra.is_empty() {
        return Ok(());
    }
    let mut s = format!("kind {} takes {} ({what})", kind.name(), option_list(needs));
    if !missing.is_empty() {
        s.push_str(&format!("; {} {} missing", option_list(&missing), if missing.len() == 1 { "is" } else { "are" }));
    }
    if !extra.is_empty() {
        let whose: Vec<String> = extra
            .iter()
            .map(|o| {
                let kinds = match *o {
                    "k" | "m" => "the kinds of K*2^m and kind roof",
                    "b" => "the kinds of a base b and the spiral kinds",
                    "n" => "the kinds of a base b",
                    "p" => "kinds gm-norm and em-norm",
                    "a" | "l" => "the spiral kinds",
                    _ => "kind gmult",
                };
                format!("--{o}: {kinds}")
            })
            .collect();
        s.push_str(&format!(
            "; {} {} not for this kind ({})",
            option_list(&extra),
            if extra.len() == 1 { "is" } else { "are" },
            whose.join("; ")
        ));
    }
    Err(s)
}

/// The command line parsed and checked: for `kt prove`, the options of the candidate against the kind's family,
/// so that a missing or a foreign option is refused as a mistake on the command line (exit code 2).
fn parse_cli<I, T>(args: I) -> Result<Cli, clap::Error>
where
    I: IntoIterator<Item = T>,
    T: Into<std::ffi::OsString> + Clone,
{
    let cli = Cli::try_parse_from(args)?;
    if let Cmd::Prove { kind, k, m, b, n, p, a, l, j, .. } = &cli.cmd {
        let given = [
            ("k", k.is_some()),
            ("m", m.is_some()),
            ("b", b.is_some()),
            ("n", n.is_some()),
            ("p", p.is_some()),
            ("a", a.is_some()),
            ("l", l.is_some()),
            ("j", j.is_some()),
        ];
        if let Err(msg) = prove_options(*kind, &given) {
            let cmd = <Cli as clap::CommandFactory>::command();
            let mut prove = cmd.find_subcommand("prove").expect("the prove command").clone().bin_name("kt prove");
            return Err(prove.error(clap::error::ErrorKind::ArgumentConflict, msg));
        }
    }
    Ok(cli)
}

/// The exit codes of `kt prove`, one per verdict, the same for every family (docs/USER_GUIDE.md, "kt prove"): 0 a
/// proven prime (every member, with its certificate written and re-checked), 1 not a prime (a member composite),
/// 3 a probable prime that this method does not prove (the spiral kinds), 2 a mistake: on the command line, numbers
/// outside the kind's rules, or any other error (no verdict).
const PROVE_PROVEN: i32 = 0;
const PROVE_NOT_PRIME: i32 = 1;
const PROVE_ERROR: i32 = 2;
const PROVE_NOT_PROVED: i32 = 3;

/// The exit code of `kt prove` for its lines: read from the verdict line, the last.
fn prove_exit(lines: &[String]) -> i32 {
    match lines.last() {
        Some(l) if l.starts_with("verdict: not a ") => PROVE_NOT_PRIME,
        Some(l) if l.starts_with("verdict: a probable prime, not proved") => PROVE_NOT_PROVED,
        Some(l) if l.starts_with("verdict: ") => PROVE_PROVEN,
        _ => PROVE_ERROR,
    }
}

/// `kt prove`'s lines printed and its exit code given (see [`prove_exit`]); an error is printed as for any command,
/// with exit code 2 (1 says "not a prime" here).
fn finish_prove(lines: Result<Vec<String>, String>) -> Result<(), String> {
    match lines {
        Ok(lines) => {
            for l in &lines {
                println!("{l}");
            }
            match prove_exit(&lines) {
                PROVE_PROVEN => Ok(()),
                code => std::process::exit(code),
            }
        }
        Err(e) => {
            eprintln!("kt: error: {e}");
            std::process::exit(PROVE_ERROR)
        }
    }
}

/// The lines of `kt prove` for any kind (each family's own function), or the error.
fn prove_lines(cmd: Cmd) -> Result<Vec<String>, String> {
    match cmd {
        Cmd::Prove { kind: AnyKind::Spiral(zk), k: None, m: None, b: Some(b), n: None, p: None, a: Some(a), l: Some(l), j, cert, results, .. } => {
            prove_spiral(zk, SpiralParams { l, a, b, j: j.unwrap_or(0) }, cert.as_deref(), &results.unwrap_or_else(default_results))
        }
        Cmd::Prove { kind: AnyKind::Spiral(zk), .. } => Err(format!(
            "kind {}: give --a, --b and --l{} (the number |z^L -/+ i|^2 or Norm(z^L + w) with z = a + b*i or a + b*w)",
            zk.name(),
            if zk.has_j() { " and --j" } else { "" }
        )),
        Cmd::Prove { a: Some(_), .. } | Cmd::Prove { l: Some(_), .. } | Cmd::Prove { j: Some(_), .. } => {
            Err("--a, --l and --j are for the spiral kinds (gspiral, gspiral-mirror, gmult, espiral)".into())
        }
        Cmd::Prove { kind, k, m, b, n, p, cert, results, reduce, threads, .. } => match (kind, k, m, b, n, p) {
            (AnyKind::Power2(pk), Some(k), Some(m), None, None, None) => prove_kind(pk, &k, m, reduce, cert.as_deref(), &results.unwrap_or_else(default_results)).map(|p| p.lines),
            (AnyKind::Base(bk), None, None, Some(b), Some(n), None) => {
                let b = u64::try_from(b).map_err(|_| format!("kind {}: --b must be 2 or more", bk.name()))?;
                prove_base(bk, b, n, cert.as_deref(), &results.unwrap_or_else(default_results), threads_or_all(threads.map(|t| t as usize)))
            }
            (AnyKind::Sparse(sk), Some(k), Some(m), None, None, None) if sk.form() == SparseForm::Roof => {
                let k: u64 = k.trim().parse().map_err(|_| format!("--k {k}: give a whole number below 2^62"))?;
                prove_sparse(sk, m, k, cert.as_deref(), &results.unwrap_or_else(default_results))
            }
            (AnyKind::Sparse(sk), None, None, None, None, Some(p)) if sk.per_prime() => {
                prove_sparse(sk, 0, p, cert.as_deref(), &results.unwrap_or_else(default_results))
            }
            (AnyKind::Power2(pk), ..) => Err(format!("kind {}: give --k and --m (--b and --n are for the kinds of a base b)", pk.name())),
            (AnyKind::Base(bk), ..) => Err(format!("kind {}: give --b and --n (--k and --m are for the kinds of K*2^m)", bk.name())),
            (AnyKind::Sparse(sk), ..) if sk.form() == SparseForm::Roof => Err("kind roof: give --k and --m".into()),
            (AnyKind::Sparse(sk), ..) => Err(format!("kind {}: give --p", sk.name())),
            (AnyKind::Spiral(_), ..) => unreachable!("the spiral kinds are matched above"),
        },
        _ => unreachable!("kt prove only"),
    }
}

fn run() -> Result<(), String> {
    let cli = parse_cli(std::env::args_os()).unwrap_or_else(|e| e.exit());
    // T20: a bad KT_SIMD is reported here, before any work (the level is read once per process); for `kt prove`
    // with its exit code of an error, 2.
    if let Err(e) = kt_core::fftsq::check_simd_env() {
        if matches!(cli.cmd, Cmd::Prove { .. }) {
            return finish_prove(Err(e));
        }
        return Err(e);
    }
    match cli.cmd {
        Cmd::Time { digits, k, reduce } => cmd_time(digits, k, reduce),
        Cmd::Test { k, m, cert, reduce } => cmd_test(&k, m, cert, reduce),
        cmd @ Cmd::Prove { .. } => finish_prove(prove_lines(cmd)),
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
        Cmd::Estimate { kind: AnyKind::Base(bk), a, device, card, threads, depth, rate, no_trial, hours, finds, json } => {
            let (target, spec) = base_request(bk, &a)?;
            let ask = front::BaseEstimateAsk {
                target,
                spec,
                device,
                threads,
                depth,
                rate,
                trial: !no_trial,
                hours,
                finds: finds.and_then(Finds::count),
                until_stopped: finds == Some(Finds::Unlimited),
                card,
            };
            let v = front::estimate_base(&ask, &mut |line| eprintln!("{line}"))?;
            if json {
                print_json(&v)
            } else {
                print!("{}", front::estimate_text(&v));
                Ok(())
            }
        }
        Cmd::Estimate { kind: AnyKind::Sparse(sk), a, device, card, threads, depth, rate, no_trial, hours, finds, json } => {
            let (target, spec) = sparse_request(sk, &a)?;
            let ask = front::SparseEstimateAsk {
                target,
                spec,
                device,
                threads,
                depth,
                rate,
                trial: !no_trial,
                hours,
                finds: finds.and_then(Finds::count),
                until_stopped: finds == Some(Finds::Unlimited),
                card,
            };
            let v = front::estimate_sparse(&ask, &mut |line| eprintln!("{line}"))?;
            if json {
                print_json(&v)
            } else {
                print!("{}", front::estimate_text(&v));
                Ok(())
            }
        }
        Cmd::Estimate { kind: AnyKind::Spiral(zk), a, device, card, threads, no_trial, hours, finds, json, .. } => {
            let (target, spec) = spiral_request(zk, &a)?;
            let ask = front::SpiralEstimateAsk {
                target,
                spec,
                device,
                card,
                trial: !no_trial,
                threads,
                hours,
                finds: finds.and_then(Finds::count),
                until_stopped: finds == Some(Finds::Unlimited),
            };
            let v = front::estimate_spiral(&ask, &mut |line| eprintln!("{line}"))?;
            if json {
                print_json(&v)
            } else {
                print!("{}", front::estimate_text(&v));
                Ok(())
            }
        }
        Cmd::Estimate { kind, a, device, card, threads, depth, rate, no_trial, hours, finds, json } => {
            let ask = front::EstimateAsk {
                kind: power2(kind, "kt estimate")?,
                target: record_target(&a)?,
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
        Cmd::Recheck { file, json, threads } => {
            let (v, ok) = gui::finds::recheck_file(&file, threads_or_all(threads.map(|t| t as usize)));
            if json {
                print_json(&v)?;
            } else if ok {
                println!("OK {} ({}, kind {}, {} digits, {:.3} s)", file.display(), v["format"].as_str().unwrap_or(""), v["kind"].as_str().unwrap_or(""), v["digits"], v["seconds"].as_f64().unwrap_or(0.0));
            } else {
                println!("FAIL {}: {}", file.display(), v["reason"].as_str().unwrap_or(""));
            }
            if ok {
                Ok(())
            } else {
                std::process::exit(1)
            }
        }
        Cmd::Gui { port, no_open, results, idle_minutes } => {
            gui::run(gui::GuiOptions { port, open: !no_open, results, idle_minutes })
        }
        Cmd::Sieve { mode: SieveMode::Record { a, o } } => {
            power2(o.kind, "kt sieve")?;
            cmd_sieve(record_target(&a)?, &o)
        }
        Cmd::Sieve { mode: SieveMode::Family { a, o } } => cmd_sieve(family_target(&a)?, &o),
        Cmd::Hunt { mode: HuntMode::Record { a, o } } => match o.kind {
            AnyKind::Base(bk) => {
                let (t, spec) = base_request(bk, &a)?;
                let tag = match (spec.n, spec.b_lo, spec.b_hi) {
                    (Some(n), Some(lo), Some(hi)) => format!("{}_n{n}_b{lo}-{hi}_s{}", bk.name(), a.seed),
                    (Some(n), ..) => format!("{}_{}d_n{n}_s{}", bk.name(), t.digits, a.seed),
                    _ => format!("{}_{}d_s{}", bk.name(), t.digits, a.seed),
                };
                let tag = hunt_tag(&o, tag);
                cmd_hunt_base(t, spec, &o, tag)
            }
            AnyKind::Sparse(sk) => {
                let (t, spec) = sparse_request(sk, &a)?;
                let tag = match (spec.m, spec.lo, spec.hi) {
                    (Some(m), Some(lo), Some(hi)) => format!("{}_m{m}_k{lo}-{hi}_s{}", sk.name(), a.seed),
                    (None, Some(lo), Some(hi)) => format!("{}_p{lo}-{hi}_s{}", sk.name(), a.seed),
                    (Some(m), ..) => format!("{}_{}d_m{m}_s{}", sk.name(), t.digits, a.seed),
                    _ => format!("{}_{}d_s{}", sk.name(), t.digits, a.seed),
                };
                let tag = hunt_tag(&o, tag);
                cmd_hunt_sparse(t, spec, &o, tag)
            }
            AnyKind::Spiral(zk) => {
                let (t, spec) = spiral_request(zk, &a)?;
                let j = spec.j.filter(|_| zk.has_j()).map(|j| format!("_j{j}")).unwrap_or_default();
                let tag = match (spec.l, spec.b, spec.lo, spec.hi) {
                    (Some(l), Some(b), Some(lo), Some(hi)) => format!("{}_L{l}_b{b}{j}_a{lo}-{hi}_s{}", zk.name(), a.seed),
                    (Some(l), b, ..) => format!("{}_{}d_L{l}{}{j}_s{}", zk.name(), t.digits, b.map(|b| format!("_b{b}")).unwrap_or_default(), a.seed),
                    (None, b, ..) => format!("{}_{}d{}{j}_s{}", zk.name(), t.digits, b.map(|b| format!("_b{b}")).unwrap_or_default(), a.seed),
                };
                let tag = hunt_tag(&o, tag);
                cmd_hunt_spiral(t, spec, &o, tag)
            }
            AnyKind::Power2(pk) => {
                let t = record_target(&a)?;
                // Another kind than twin has its own default tag, so that it does not meet a twin tag.
                let tag = match pk.record_kind() {
                    Some(kind) => format!("{kind}_{}d_s{}", t.digits, a.seed),
                    None => format!("record_{}d_s{}", t.digits, a.seed),
                };
                let tag = hunt_tag(&o, tag);
                cmd_hunt(t, &o, tag)
            }
        },
        Cmd::Hunt { mode: HuntMode::Family { a, o } } => {
            power2(o.kind, "kt hunt family")?;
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

    /// The members' values of `kind` for K and m, and whether GMP calls each a probable prime.
    fn gmp_verdicts(kind: &dyn Kind, k: u64, m: u32) -> Vec<bool> {
        let f = Form { k: Integer::from(k), m };
        kind.members().iter().map(|mb| mb.value(&f).is_probably_prime(30) != rug::integer::IsPrime::No).collect()
    }

    /// 0.3.0, `kt prove`: for every kind, at m = 24 and 30, the first odd K whose members are all prime and the first
    /// whose first member is prime but not every member (the first composite K for a single kind), both found here
    /// with GMP: the verdict of each member is GMP's, a find gets its certificate (kt-cert-1 for twin, kt-cert-2 for
    /// the others) that reads back and verifies, and a non-find gets none. The find is proved again with fft.
    #[test]
    fn prove_every_kind_against_gmp() {
        let dir = std::env::temp_dir().join(format!("kt_prove_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        for &kind in kt_core::kind::KINDS {
            for m in [24u32, 30] {
                let odd = || (1u64..).step_by(2);
                let yes = odd().find(|&k| gmp_verdicts(kind, k, m).iter().all(|&p| p)).unwrap();
                let no = odd()
                    .find(|&k| {
                        let v = gmp_verdicts(kind, k, m);
                        !v.iter().all(|&p| p) && (v.len() == 1 || v[0])
                    })
                    .unwrap();
                for (k, reduce) in [(yes, Reduce::Special), (yes, Reduce::Fft), (no, Reduce::Special)] {
                    let want = gmp_verdicts(kind, k, m);
                    let cert = dir.join(format!("{}_{k}_{m}_{}.cert", kind.name(), reduce.name()));
                    let p = prove_kind(kind, &k.to_string(), m, reduce, Some(&cert), &dir).unwrap();
                    assert_eq!(p.primes, want, "{} K = {k} m = {m}: {:?}", kind.name(), p.lines);
                    let last = p.lines.last().unwrap();
                    if want.iter().all(|&x| x) {
                        assert_eq!(p.cert.as_deref(), Some(cert.as_path()));
                        let text = std::fs::read_to_string(&cert).unwrap();
                        if kind.name() == "twin" {
                            assert!(kt_core::proof::verify_certificate(&Certificate::from_text(&text).unwrap()), "{text}");
                        } else {
                            let c = kt_core::kind::KindCertificate::from_text(&text).unwrap();
                            assert!(kt_core::kind::verify_kind_certificate(&c) && c.kind == kind.name(), "{text}");
                        }
                        assert!(last.starts_with("verdict: ") && last.contains("proven") && last.contains("re-checked"), "{last}");
                    } else {
                        assert!(p.cert.is_none() && !cert.exists(), "{} K = {k}", kind.name());
                        assert!(last.starts_with("verdict: not a "), "{last}");
                    }
                    // One line per member, its label and its verdict.
                    for (mb, &prime) in kind.members().iter().zip(&want) {
                        let line = p.lines.iter().find(|l| l.starts_with(&format!("{} = ", mb.label()))).unwrap();
                        assert_eq!(line.contains(": prime ("), prime, "{line}");
                    }
                }
            }
        }
        // K = 1: Mersenne numbers as kind riesel, Fermat numbers as kind proth, and 3, 5 as a twin.
        let riesel = kt_core::kind::by_name("riesel").unwrap();
        let proth = kt_core::kind::by_name("proth").unwrap();
        for (kind, m) in [(riesel, 127u32), (riesel, 67), (riesel, 521), (proth, 16), (proth, 32), (kt_core::kind::twin(), 2)] {
            let p = prove_kind(kind, "1", m, Reduce::Auto, None, &dir).unwrap();
            assert_eq!(p.primes, gmp_verdicts(kind, 1, m), "{} 2^{m}: {:?}", kind.name(), p.lines);
            assert_eq!(p.cert.is_some(), p.primes.iter().all(|&x| x));
        }
        // An even K is written K'*2^e; forms the tests do not take are refused with the reason.
        let p = prove_kind(riesel, "2", 126, Reduce::Special, None, &dir).unwrap();
        assert!(p.lines[0].contains("taken as K = 1, m = 127") && p.primes == [true], "{:?}", p.lines);
        let e = prove_kind(riesel, "9", 3, Reduce::Special, None, &dir).unwrap_err();
        assert!(e.contains("not below 2^3") && e.contains("K < 2^m"), "{e}");
        let e = prove_kind(riesel, "1", 1, Reduce::Special, None, &dir).unwrap_err();
        assert!(e.contains("m >= 2"), "{e}");
        assert!(prove_kind(riesel, "0", 5, Reduce::Special, None, &dir).is_err());
        // The command line: --kind is required.
        assert!(Cli::try_parse_from(["kt", "prove", "--k", "3", "--m", "4"]).is_err());
        let c = Cli::try_parse_from(["kt", "prove", "--kind", "chain3", "--k", "3", "--m", "2", "--cert", "c.cert"]).unwrap();
        assert!(matches!(c.cmd, Cmd::Prove { m: Some(2), reduce: Reduce::Auto, .. }));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// 0.3.0: the window's count step (Single, Double, Triple, Quadruple) lists a kind under the count `kt kinds
    /// --json` gives it, its number of members: each kind is checked here under its right button, the chains of
    /// three under Triple and the bi-twin under Quadruple.
    #[test]
    fn count_step_puts_each_kind_under_its_count() {
        let html = include_str!("gui/page/index.html");
        for (n, word) in [(1, "Single"), (2, "Double"), (3, "Triple"), (4, "Quadruple")] {
            assert!(html.contains(&format!("data-count=\"{n}\" aria-pressed=\"{}\"><b>{word}</b>", n == 2)), "{word}");
        }
        let want = [
            ("twin", 2),
            ("proth", 1),
            ("riesel", 1),
            ("sophie", 2),
            ("cunningham2", 2),
            ("twin-sophie", 3),
            ("chain3", 3),
            ("chain3-2", 3),
            ("bitwin", 4),
            ("gfermat", 1),
            ("cyclo-plus", 1),
            ("cyclo-minus", 1),
            ("cyclo", 2),
            ("roof", 1),
            ("gm-norm", 1),
            ("em-norm", 1),
            ("gspiral", 1),
            ("gspiral-mirror", 1),
            ("gmult", 1),
            ("espiral", 1),
        ];
        let v = front::kinds_json();
        let kinds = v["kinds"].as_array().unwrap();
        assert_eq!(kinds.len(), want.len());
        for (name, count) in want {
            let k = kinds.iter().find(|k| k["name"] == name).unwrap();
            assert_eq!(k["count"], count, "{name}");
        }
        // 0.4.0: each kind names its family, in plain words too: 9 of K*2^m, 4 of a base b, 3 sparse, 4 spirals.
        for (group, n) in [("power2", 9), ("base", 4), ("sparse", 3), ("spiral", 4)] {
            let of: Vec<&serde_json::Value> = kinds.iter().filter(|k| k["group"] == group).collect();
            assert_eq!(of.len(), n, "{group}");
            assert!(of.iter().all(|k| k["group_name"].as_str().is_some_and(|s| !s.is_empty())), "{group}");
        }
        // The page lists the kinds of the pressed count only.
        assert!(include_str!("gui/page/app.js").contains("k.count === S.count"));
        // 0.4.0: the New hunt form has the size fields of every family, each explained, and the prove tool takes
        // K and m, b and n, k and m, or p; the page sends each under the name the server reads.
        let (html, js) = (include_str!("gui/page/index.html"), include_str!("gui/page/app.js"));
        for id in [
            "opt-n", "opt-b", "opt-m", "opt-k", "opt-p", "size-n", "size-b-lo", "size-b-hi", "size-m", "size-k-lo", "size-k-hi", "size-p-lo", "size-p-hi", "prove-p",
            "err-device", "opt-l", "opt-zb", "opt-j", "opt-a", "size-l", "size-zb", "size-j", "size-a-lo", "size-a-hi", "prove-za", "prove-zb", "prove-l", "prove-j",
        ] {
            assert!(html.contains(&format!("id=\"{id}\"")), "{id}");
        }
        for key in ["r.b_lo", "r.k_lo", "r.p_lo", "r.a_lo", "r.zb", "body.p =", "body.b =", "body.k =", "body.a =", "body.zb =", "body.l =", "body.j =", "group_name"] {
            assert!(js.contains(key), "{key}");
        }
    }

    /// A twin record of tag "s" with one find, as a hunt writes it.
    const SMALL_RECORD: &str = r#"{"candidates":3595368,"depth":100000,"depth_rule":"fixed: sieve straight to B = 100000","device":null,
        "expected_tests_per_twin":1128.5,"fermat_prp":0,"fermat_pseudoprimes":0,"fft_fallbacks":0,"format":"kt-hunt-1","gerbicz_checks":0,
        "gerbicz_failures":0,"k_label":null,"max_fft_error":0.0,"minus_primes":2,"next_index":120,"pair_digits":[300,300],"plus_checks":0,
        "plus_disagreements":0,"rejected":[],"sessions":[],"settings":{"chain":"plain","depth":"100000","digits":300,"e":null,
        "exact_digits":false,"k":null,"k_bits":40,"m":954,"mode":"record","range_hi":939698941344,"range_lo":939691750608,
        "reduce":"special","reduce_resolved":"special","seed":3},"sieve_file":"sieve/s.sieve","sieve_seconds":0.1,"sieve_stages":[],
        "spot_checks":0,"spot_disagreements":0,"status":"twins target reached","survivors":22507,"t_test":0.0003,"t_test_samples":[],
        "tag":"s","test_seconds":0.4,"tests_minus":120,"tests_plus":2,"threads":12,"total_seconds":0.5,"trial":null,
        "twins":[{"k":"939692670117","m":954,"c":null,"digits":300,"cert":"certs/s_939692670117_954.cert","seconds":0.01,"index":119,
        "status":"proven"}],"twins_target":1}"#;

    /// 0.3.0: the closing count line of a hunt. A twin record's line is the one twin hunts always printed; another
    /// kind's names its finds in the singular or the plural and counts the tests of the first member apart from
    /// those of the later members (no "-1 tests" for a kind whose first member is +1).
    #[test]
    fn summary_lines_of_the_kinds() {
        let mut rec: HuntRecord = serde_json::from_str(SMALL_RECORD).unwrap();
        let twin = kt_core::kind::twin();
        assert_eq!(summary_line(twin, &rec), "s: 1 twins, 120 -1 tests, 2 +1 tests, 2 -1 primes, depth 100000, 0.50 s");
        let c2 = kt_core::kind::by_name("cunningham2").unwrap();
        rec.settings.kind = Some("cunningham2".into());
        (rec.next_index, rec.tests_minus, rec.tests_plus, rec.fermat_prp, rec.fermat_pseudoprimes) = (4096, 0, 4109, 13, 0);
        assert_eq!(
            summary_line(c2, &rec),
            "s: 1 pair, 4096 tests of the first member K*2^m+1 (13 prime), 13 tests of later members, depth 100000, 0.50 s"
        );
        rec.twins.push(rec.twins[0].clone());
        assert!(summary_line(c2, &rec).starts_with("s: 2 pairs, "));
        let riesel = kt_core::kind::by_name("riesel").unwrap();
        rec.settings.kind = Some("riesel".into());
        (rec.next_index, rec.tests_minus, rec.tests_plus) = (93, 93, 0);
        assert_eq!(summary_line(riesel, &rec), "s: 2 primes, 93 tests, depth 100000, 0.50 s");
        rec.twins.pop();
        assert!(summary_line(riesel, &rec).starts_with("s: 1 prime, 93 tests,"));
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
        // 0.5.0: no line is wider than 100 columns; each kind has a line of its name, members and equations, and
        // its description under the equations; then the lines on where the kinds of a base b, the sparse kinds
        // and the spiral kinds run.
        for l in list.lines() {
            assert!(l.chars().count() <= 100, "{} columns: {l}", l.chars().count());
        }
        let lines: Vec<&str> = list.lines().collect();
        for k in kt_core::kind::all_kinds() {
            let at: Vec<usize> = (0..lines.len()).filter(|&i| lines[i].split(' ').next() == Some(k.name())).collect();
            assert_eq!(at.len(), 1, "{}: {list}", k.name());
            let i = at[0];
            assert!(lines[i].ends_with(&k.labels().join(", ")), "{}", lines[i]);
            // The description under the equations, wrapped at word ends, indented past the name column.
            let mut desc = Vec::new();
            for l in &lines[i + 1..] {
                match l.strip_prefix("               ") {
                    Some(d) if !l.trim().is_empty() => desc.push(d.trim()),
                    _ => break,
                }
            }
            assert_eq!(desc.join(" "), k.description(), "{list}");
        }
        // The notes read as one text (their lines are wrapped between words).
        let words = list.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(words.contains("gspiral, gspiral-mirror, gmult and espiral run on the processor with GMP (with --device gpu"), "{list}");
        assert!(words.contains("about forty tests of the same size in short trials"), "{list}");
        assert!(lines.contains(&"espiral        single    Norm((a+bw)^L+w)"), "{list}");
        assert!(lines.contains(&"em-norm        single    3^p+/-3^((p+1)/2)+1"), "{list}");
        assert!(words.contains("the program's own checked test") && !words.contains("fast chain"), "{list}");
        assert!(words.contains("roof, gm-norm and em-norm run on the processor with GMP") && !words.contains("processor only"), "{list}");
        assert!(lines[0] == "twin           double    K*2^m-1, K*2^m+1", "{list}");
        assert!(lines.contains(&"bitwin         quadruple K*2^m-1, K*2^m+1, K*2^(m+1)-1, K*2^(m+1)+1"), "{list}");
        // The program's own lines name its checked test of the powers of a base as the guide does.
        for words in [help, Cli::try_parse_from(["kt", "prove", "--help"]).err().unwrap().to_string()] {
            assert!(!words.contains("fast chain"), "{words}");
        }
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

    /// The kinds of a base b on the command line: listed by `kt kinds` (and --json, with the card's levels and limits
    /// on b for the kinds whose first member it takes), their options
    /// parsed and checked, the other commands refusing them plainly.
    #[test]
    fn base_kinds_on_the_command_line() {
        let text = kinds_text();
        for k in ["gfermat", "cyclo-plus", "cyclo-minus", "cyclo"] {
            assert!(text.lines().any(|l| l.split(' ').next() == Some(k)), "{k}: {text}");
        }
        assert!(text.contains("gfermat, cyclo-plus, cyclo-minus and cyclo take the graphics card"));
        let j = front::kinds_json();
        let find = |name: &str| j["kinds"].as_array().unwrap().iter().find(|k| k["name"] == name).unwrap().clone();
        let cyclo = find("cyclo");
        assert_eq!((cyclo["count"].as_u64(), cyclo["devices"].clone()), (Some(2), json!(["cpu", "gpu"])));
        let gf = find("gfermat");
        assert_eq!((gf["count"].as_u64(), gf["base"].as_bool()), (Some(1), Some(true)));
        let g = &gf["limits"]["gpu"];
        assert_eq!((g["n_min"].as_u64(), g["n_max"].as_u64(), g["b_min"].as_u64()), (Some(11), Some(23), Some(3)));
        assert_eq!((g["b_max"]["11"].as_u64(), g["b_max"]["23"].as_u64()), (Some(2_147_483_647), Some(2_147_483_647)));
        assert_eq!(find("cyclo-plus")["limits"]["gpu"]["b_max"]["16"].as_u64(), Some(2_147_483_647));
        let minus = find("cyclo-minus");
        assert_eq!(minus["devices"], json!(["cpu", "gpu"]));
        assert_eq!(minus["limits"]["gpu"]["b_max"]["11"].as_u64(), Some(2_147_483_647));
        let parse = |a: &[&str]| Cli::try_parse_from(a.iter().copied());
        let record = |a: &[&str]| match parse(a).unwrap().cmd {
            Cmd::Hunt { mode: HuntMode::Record { a, o } } => (a, o),
            _ => panic!("not a record hunt"),
        };
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "gfermat", "--n", "3", "--b-lo", "2", "--b-hi", "100"]);
        let (t, spec) = base_request(o.kind.base().unwrap(), &a).unwrap();
        assert_eq!((spec.n, spec.b_lo, spec.b_hi, t.digits), (Some(3), Some(2), Some(100), 0));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "cyclo", "--digits", "500", "--seed", "4"]);
        let (t, spec) = base_request(o.kind.base().unwrap(), &a).unwrap();
        assert_eq!((spec.n, spec.b_lo, t.digits, t.seed), (None, None, 500, 4));
        assert!(record_target(&a).is_ok(), "--digits alone is also a size of K*2^m");
        // A range of b needs --n and both ends; a kind of K*2^m takes none of them; --k-bits is not for b.
        assert!(parse(&["kt", "hunt", "record", "--kind", "gfermat", "--b-lo", "2", "--b-hi", "100"]).is_err());
        assert!(parse(&["kt", "hunt", "record", "--kind", "gfermat", "--n", "3", "--b-lo", "2"]).is_err());
        let (a, _) = record(&["kt", "hunt", "record", "--kind", "twin", "--digits", "500", "--n", "3"]);
        assert!(record_target(&a).unwrap_err().contains("--n"));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "gfermat", "--digits", "500", "--k-bits", "30"]);
        assert!(base_request(o.kind.base().unwrap(), &a).unwrap_err().contains("--k-bits"));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "gfermat"]);
        assert!(base_request(o.kind.base().unwrap(), &a).unwrap_err().contains("--digits"));
        assert!(record_target(&a).unwrap_err().contains("--digits"));
        // The commands of K*2^m only refuse a kind of a base b in plain words.
        let e = power2(kt_core::kind::any_by_name("cyclo").unwrap(), "kt sieve").unwrap_err();
        assert!(e.contains("kind cyclo is built on powers of a base b") && e.contains("kt sieve"), "{e}");
        // kt prove: --b and --n for those kinds, --k and --m for the others; not both.
        assert!(matches!(parse(&["kt", "prove", "--kind", "cyclo", "--b", "28", "--n", "5"]).unwrap().cmd,
            Cmd::Prove { b: Some(28), n: Some(5), k: None, m: None, .. }));
        assert!(parse_cli(["kt", "prove", "--kind", "cyclo", "--b", "28", "--n", "5", "--k", "3"]).is_err());
        // --b alone is refused at parsing, with the options the kind needs.
        let e = parse_cli(["kt", "prove", "--kind", "cyclo", "--b", "28"]).err().unwrap().to_string();
        assert!(e.contains("kind cyclo takes --b and --n") && e.contains("--n is missing"), "{e}");
        // --threads for the proof and the re-check: 1 or more.
        assert!(matches!(parse(&["kt", "prove", "--kind", "cyclo", "--b", "28", "--n", "5", "--threads", "3"]).unwrap().cmd,
            Cmd::Prove { threads: Some(3), .. }));
        assert!(parse_cli(["kt", "prove", "--kind", "cyclo", "--b", "28", "--n", "5", "--threads", "0"]).is_err());
        assert!(matches!(parse(&["kt", "recheck", "x.cert", "--threads", "1"]).unwrap().cmd, Cmd::Recheck { threads: Some(1), .. }));
        assert!(matches!(parse(&["kt", "recheck", "x.cert"]).unwrap().cmd, Cmd::Recheck { threads: None, .. }));
    }

    /// 0.5.0 (T57): the help texts name 20 kinds in four families, the five certificate formats, the spiral kinds
    /// under --primes and their proof and the exit codes under `kt prove`.
    #[test]
    fn help_texts_of_t57() {
        let help = |args: &[&str]| -> String {
            let words = Cli::try_parse_from(args).err().unwrap().to_string();
            words.split_whitespace().collect::<Vec<_>>().join(" ")
        };
        let top = help(&["kt", "--help"]);
        assert!(top.contains("20 kinds in four families") && !top.contains("16 kinds"), "{top}");
        let recheck = help(&["kt", "recheck", "--help"]);
        assert!(recheck.contains("kt-cm-cert-1"), "{recheck}");
        let hunt = help(&["kt", "hunt", "record", "--help"]);
        assert!(hunt.contains("em-norm, gspiral, gspiral-mirror, gmult, espiral): stop when this many proven primes"), "{hunt}");
        let prove = help(&["kt", "prove", "--help"]);
        for want in ["kt-cm-cert-1 for the spiral family", "an elliptic-curve proof", "0 a proven prime", "1 not a prime",
            "3 a probable prime not proved", "2 a mistake", "even for gfermat"] {
            assert!(prove.contains(want), "{want:?} not in {prove}");
        }
        // 1 not a prime, 3 not proved, 0 proven: read from the verdict line.
        let v = |l: &str| prove_exit(&[l.to_string()]);
        assert_eq!(
            [v("verdict: prime, proven; …"), v("verdict: a twin, every member proven prime"), v("verdict: not a prime"),
                v("verdict: not a twin: K*2^m+1 composite (0.1 s)"), v("verdict: a probable prime, not proved by this method (no certificate)"), v("x")],
            [0, 0, 1, 1, 3, 2]
        );
    }

    /// 0.5.0: `kt prove` checks its options against the kind's family when the command line is parsed: for every
    /// family one message names what the kind takes, what is missing and what is not for it.
    #[test]
    fn prove_options_of_every_family() {
        let err = |a: &[&str]| -> String {
            let mut args = vec!["kt", "prove"];
            args.extend_from_slice(a);
            match parse_cli(args) {
                Ok(_) => panic!("{a:?} parsed"),
                Err(e) => e.to_string(),
            }
        };
        for (args, want) in [
            (&["--kind", "gspiral", "--b", "1"][..], &["kind gspiral takes --a, --b and --l", "--a and --l are missing"][..]),
            (&["--kind", "gmult", "--a", "1", "--b", "1", "--l", "4"][..], &["kind gmult takes --a, --b, --l and --j", "--j is missing"][..]),
            (&["--kind", "gspiral", "--a", "1", "--b", "1", "--l", "4", "--j", "2"][..], &["--j is not for this kind", "gmult"][..]),
            (&["--kind", "espiral", "--a", "1", "--b", "1", "--l", "4", "--n", "3"][..], &["kind espiral takes", "--n is not for this kind"][..]),
            (&["--kind", "gspiral", "--n", "3"][..], &["--a, --b and --l are missing", "--n is not for this kind"][..]),
            (&["--kind", "twin", "--k", "3"][..], &["kind twin takes --k and --m", "--m is missing"][..]),
            (&["--kind", "twin", "--k", "3", "--m", "5", "--b", "2"][..], &["--b is not for this kind"][..]),
            (&["--kind", "gfermat", "--b", "10", "--n", "2", "--a", "1"][..], &["kind gfermat takes --b and --n", "--a is not for this kind"][..]),
            (&["--kind", "roof", "--p", "5"][..], &["kind roof takes --k and --m", "--k and --m are missing", "--p is not for this kind"][..]),
            (&["--kind", "gm-norm", "--p", "5", "--m", "3"][..], &["kind gm-norm takes --p", "--m is not for this kind"][..]),
            (&["--kind", "em-norm", "--k", "3"][..], &["kind em-norm takes --p", "--p is missing", "--k is not for this kind"][..]),
        ] {
            let e = err(args);
            for w in want {
                assert!(e.contains(w), "{args:?}: {w:?} not in {e}");
            }
        }
        for ok in [
            &["--kind", "gspiral", "--a", "34", "--b", "118", "--l", "4"][..],
            &["--kind", "gmult", "--a", "1", "--b", "2", "--l", "4", "--j", "3"][..],
            &["--kind", "espiral", "--a", "-3", "--b", "5", "--l", "6"][..],
            &["--kind", "twin", "--k", "3", "--m", "5"][..],
            &["--kind", "cyclo", "--b", "28", "--n", "5"][..],
            &["--kind", "roof", "--k", "9", "--m", "100"][..],
            &["--kind", "em-norm", "--p", "79"][..],
        ] {
            let mut args = vec!["kt", "prove"];
            args.extend_from_slice(ok);
            assert!(parse_cli(args).is_ok(), "{ok:?}");
        }
    }

    /// The sparse kinds on the command line: their options parsed and refused for the other kinds, `kt prove` with a
    /// certificate the re-check accepts and "not a prime" for a composite, `--device gpu` refused for a hunt and an
    /// estimate, and an estimate's numbers from the heuristic.
    #[test]
    fn sparse_kinds_on_the_command_line() {
        use kt_core::kind::sparse::{GM_NORM, ROOF};
        let j = front::kinds_json();
        let roof = j["kinds"].as_array().unwrap().iter().find(|k| k["name"] == "roof").unwrap().clone();
        assert_eq!((roof["count"].as_u64(), roof["devices"].clone(), roof["sparse"].as_bool()), (Some(1), json!(["cpu", "gpu"]), Some(true)));
        // 0.8.0: the card's limits are the general engine's: from 20 digits (64 bits) to its largest number, every test.
        let (bits, digits) = front::general_card_bits();
        assert!(bits > 1_000_000 && digits == (bits as f64 * std::f64::consts::LOG10_2) as u64, "{bits} {digits}");
        assert_eq!(roof["limits"]["gpu"], json!({ "digits_min": 20, "digits_max": digits, "bits_max": bits, "applies_to": "every test" }));
        let parse = |a: &[&str]| Cli::try_parse_from(a.iter().copied());
        let record = |a: &[&str]| match parse(a).unwrap().cmd {
            Cmd::Hunt { mode: HuntMode::Record { a, o } } => (a, o),
            _ => panic!("not a record hunt"),
        };
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "roof", "--m", "40", "--k-lo", "3", "--k-hi", "999"]);
        let (t, spec) = sparse_request(o.kind.sparse().unwrap(), &a).unwrap();
        assert_eq!((spec.m, spec.lo, spec.hi, t.digits), (Some(40), Some(3), Some(999), 0));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "gm-norm", "--p-lo", "3", "--p-hi", "999"]);
        let (_, spec) = sparse_request(o.kind.sparse().unwrap(), &a).unwrap();
        assert_eq!((spec.m, spec.lo, spec.hi), (None, Some(3), Some(999)));
        assert!(parse(&["kt", "hunt", "record", "--kind", "roof", "--k-lo", "3", "--k-hi", "9"]).is_err(), "a range of k needs --m");
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "gm-norm", "--digits", "300", "--m", "4"]);
        assert!(sparse_request(o.kind.sparse().unwrap(), &a).unwrap_err().contains("kind roof"));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "roof", "--digits", "300", "--p-lo", "3", "--p-hi", "9"]);
        assert!(sparse_request(o.kind.sparse().unwrap(), &a).unwrap_err().contains("gm-norm"));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "roof", "--digits", "300", "--n", "3"]);
        assert!(sparse_request(o.kind.sparse().unwrap(), &a).unwrap_err().contains("--n"));
        let (a, _) = record(&["kt", "hunt", "record", "--kind", "twin", "--digits", "300", "--m", "4"]);
        assert!(record_target(&a).unwrap_err().contains("kind roof"));
        let (a, _) = record(&["kt", "hunt", "record", "--kind", "gfermat", "--digits", "300", "--p-lo", "3", "--p-hi", "9"]);
        assert!(base_request(&kt_core::kind::base::GFERMAT, &a).unwrap_err().contains("gm-norm"));
        let e = power2(kt_core::kind::any_by_name("roof").unwrap(), "kt sieve").unwrap_err();
        assert!(e.contains("sparse family"), "{e}");
        assert!(matches!(parse(&["kt", "prove", "--kind", "gm-norm", "--p", "113"]).unwrap().cmd, Cmd::Prove { p: Some(113), .. }));
        assert!(parse_cli(["kt", "prove", "--kind", "gm-norm", "--p", "113", "--k", "3"]).is_err());
        // kt prove.
        let dir = std::env::temp_dir().join(format!("kt_prove_sparse_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let lines = prove_sparse(&GM_NORM, 0, 113, None, &dir).unwrap();
        assert!(lines.iter().any(|l| l == "prime proven: 2^113-2^57+1 (35 digits)"), "{lines:?}");
        let last = lines.last().unwrap();
        assert!(last.starts_with("verdict: prime, proven") && last.contains("certificate ") && last.contains("kt-sparse-cert-1"), "{last}");
        let cert = dir.join("certs").join("prove_gm-norm_113.cert");
        let c = kt_core::kind::sparse_proof::SparseCertificate::from_text(&std::fs::read_to_string(&cert).unwrap()).unwrap();
        assert!(kt_core::kind::sparse_proof::verify_sparse_certificate(&c));
        let lines = prove_sparse(&ROOF, 100, 9, None, &dir).unwrap();
        assert!(lines.iter().any(|l| l == "not a prime: 2^200-9*2^100+1"), "{lines:?}");
        assert_eq!(lines.last().unwrap(), "verdict: not a prime", "{lines:?}");
        assert!(prove_sparse(&ROOF, 4, 4, None, &dir).is_err(), "k = 4 is not a multiple of 3");
        assert!(prove_sparse(&GM_NORM, 0, 9, None, &dir).is_err(), "p = 9 is not prime");
        std::fs::remove_dir_all(&dir).ok();
        // 0.8.0: the card is taken for an estimate (here with a rate given: no card is opened).
        let (a, _) = record(&["kt", "hunt", "record", "--kind", "roof", "--digits", "200", "--device", "gpu"]);
        let (t, spec) = sparse_request(&ROOF, &a).unwrap();
        let ask = |device: &str, rate: Option<f64>| front::SparseEstimateAsk {
            target: t.clone(),
            spec,
            device: device.into(),
            threads: Some(4),
            depth: None,
            rate,
            trial: true,
            hours: None,
            finds: None,
            until_stopped: false,
            card: 0,
        };
        let v = front::estimate_sparse(&ask("gpu", Some(1.0)), &mut |_| {}).unwrap();
        assert_eq!((v["device"].as_str(), v["rate"].as_f64(), v["rate_source"].as_str()), (Some("gpu"), Some(1.0), Some("given")), "{v}");
        assert!(v["why"].as_str().unwrap().contains("graphics card's three-term path where it takes the numbers, else on its general engine"), "{v}");
        let v = front::estimate_sparse(&ask("auto", Some(10.0)), &mut |_| {}).unwrap();
        assert_eq!((v["kind"].as_str(), v["digits"].as_u64(), v["device"].as_str()), (Some("roof"), Some(200), Some("cpu")));
        let tpf = v["tests_per_find"].as_f64().unwrap();
        assert!(tpf > 10.0 && tpf < 1000.0, "{tpf}");
        assert!(front::estimate_text(&v).contains("roof at 200 digits on the processor"), "{}", front::estimate_text(&v));
    }

    /// The Eisenstein Mersenne norms on the command line: the range of p parsed, the options of the roof refused,
    /// `kt prove` with a certificate that the re-check accepts and "not a prime" for a composite, p = 3 refused,
    /// `--device gpu` refused for a hunt and an estimate, and an estimate by the heuristic of the kind.
    #[test]
    fn em_norm_on_the_command_line() {
        use kt_core::kind::sparse::EM_NORM;
        let j = front::kinds_json();
        let em = j["kinds"].as_array().unwrap().iter().find(|k| k["name"] == "em-norm").unwrap().clone();
        assert_eq!((em["count"].as_u64(), em["devices"].clone(), em["param"].as_str()), (Some(1), json!(["cpu", "gpu"]), Some("p")));
        assert!(em["proof"].as_str().unwrap().contains("Pocklington"), "{em}");
        let parse = |a: &[&str]| Cli::try_parse_from(a.iter().copied());
        let record = |a: &[&str]| match parse(a).unwrap().cmd {
            Cmd::Hunt { mode: HuntMode::Record { a, o } } => (a, o),
            _ => panic!("not a record hunt"),
        };
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "em-norm", "--p-lo", "5", "--p-hi", "999"]);
        let (_, spec) = sparse_request(o.kind.sparse().unwrap(), &a).unwrap();
        assert_eq!((spec.kind.name(), spec.m, spec.lo, spec.hi), ("em-norm", None, Some(5), Some(999)));
        let (a, o) = record(&["kt", "hunt", "record", "--kind", "em-norm", "--digits", "300", "--m", "4"]);
        assert!(sparse_request(o.kind.sparse().unwrap(), &a).unwrap_err().contains("kind em-norm"));
        assert!(matches!(parse(&["kt", "prove", "--kind", "em-norm", "--p", "79"]).unwrap().cmd, Cmd::Prove { p: Some(79), .. }));
        let dir = std::env::temp_dir().join(format!("kt_prove_em_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let lines = prove_sparse(&EM_NORM, 0, 79, None, &dir).unwrap();
        assert!(lines.iter().any(|l| l == "prime proven: 3^79+3^40+1 (38 digits)"), "{lines:?}");
        assert!(lines[0].contains("Pocklington") && lines[0].contains("cubing"), "{lines:?}");
        let cert = dir.join("certs").join("prove_em-norm_79.cert");
        let c = kt_core::kind::sparse_proof::SparseCertificate::from_text(&std::fs::read_to_string(&cert).unwrap()).unwrap();
        assert!(kt_core::kind::sparse_proof::verify_sparse_certificate(&c));
        let lines = prove_sparse(&EM_NORM, 0, 83, None, &dir).unwrap();
        assert!(lines.iter().any(|l| l == "not a prime: 3^83-3^42+1"), "{lines:?}");
        assert_eq!(lines.last().unwrap(), "verdict: not a prime", "{lines:?}");
        assert!(prove_sparse(&EM_NORM, 0, 3, None, &dir).is_err(), "p = 3 is outside the kind");
        std::fs::remove_dir_all(&dir).ok();
        let (a, _) = record(&["kt", "hunt", "record", "--kind", "em-norm", "--digits", "300", "--device", "gpu"]);
        let (t, spec) = sparse_request(&EM_NORM, &a).unwrap();
        let ask = |device: &str| front::SparseEstimateAsk {
            target: t.clone(),
            spec,
            device: device.into(),
            threads: Some(4),
            depth: None,
            rate: Some(10.0),
            trial: true,
            hours: None,
            finds: None,
            until_stopped: false,
            card: 0,
        };
        // 0.8.0: an estimate on the card with its rate given.
        let v = front::estimate_sparse(&ask("gpu"), &mut |_| {}).unwrap();
        assert_eq!((v["device"].as_str(), v["threads"].clone()), (Some("gpu"), serde_json::Value::Null), "{v}");
        let v = front::estimate_sparse(&ask("auto"), &mut |_| {}).unwrap();
        assert_eq!((v["kind"].as_str(), v["digits"].as_u64()), (Some("em-norm"), Some(300)));
        assert!(v["formula"].as_str().unwrap().starts_with("em-norm: ") && v["formula"].as_str().unwrap().contains("6p"), "{v}");
        // 0.5.0 (T57): over every prime p of the window, sieved to the depth of the estimate (0.8.0: the hunt's cost rule at the rate given); a window sized by the
        // digits is narrow, so this is near 1 / the heuristic's chance at its middle p.
        let p = kt_core::sparsehunt::plan_sparse(&t, &spec).unwrap();
        let depth = v["depth"].as_u64().unwrap();
        let want = kt_core::sparsehunt::window_tests_per_find(&p, depth);
        assert!((v["tests_per_find"].as_f64().unwrap() / want - 1.0).abs() < 1e-12);
        let mid = EM_NORM.tests_per_find(0, p.c_of(p.candidates / 2), depth);
        assert!((want / mid - 1.0).abs() < 0.25, "{want} against {mid} at the middle p");
    }

    /// `kt prove` of a kind of a base b proves and writes a certificate the re-check accepts, says "not a twin" for a
    /// composite; `--device gpu` is refused for such a hunt and estimate before any work.
    #[test]
    fn base_kinds_prove_and_refuse_the_card() {
        use kt_core::kind::base::{CYCLO, GFERMAT};
        let dir = std::env::temp_dir().join(format!("kt_prove_base_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let lines = prove_base(&CYCLO, 28, 5, None, &dir, 4).unwrap();
        // The proof runs on the processor; the line says the card makes the Fermat tests in hunts with --device gpu.
        assert!(!lines[0].contains("processor only") && !lines[0].contains("does not take"), "{lines:?}");
        assert!(lines[0].contains("on the processor") && lines[0].contains("GMP") && lines[0].contains("--device gpu"), "{lines:?}");
        assert!(lines[0].contains("n = 11 to 23"), "{lines:?}");
        assert!(lines.iter().any(|l| l.starts_with("twin proven: ")), "{lines:?}");
        let last = lines.last().unwrap();
        assert!(last.starts_with("verdict: a twin, every member proven prime") && last.contains("kt-base-cert-1"), "{last}");
        let cert = dir.join("certs").join("prove_cyclo_28_5.cert");
        let c = kt_core::kind::base_proof::BaseCertificate::from_text(&std::fs::read_to_string(&cert).unwrap()).unwrap();
        assert!(kt_core::kind::base_proof::verify_base_certificate(&c));
        let lines = prove_base(&GFERMAT, 6, 3, None, &dir, 1).unwrap();
        assert!(lines.iter().any(|l| l == "not a prime: 6^8+1"), "{lines:?}");
        assert_eq!(lines.last().unwrap(), "verdict: not a prime", "{lines:?}");
        assert!(prove_base(&CYCLO, 28, 1, None, &dir, 1).is_err(), "n = 1 is below the cyclotomic forms' least");
        std::fs::remove_dir_all(&dir).ok();
        let cli = Cli::try_parse_from(["kt", "hunt", "record", "--kind", "gfermat", "--digits", "50", "--device", "gpu"]).unwrap();
        let Cmd::Hunt { mode: HuntMode::Record { a, o } } = cli.cmd else { panic!() };
        let (t, spec) = base_request(&GFERMAT, &a).unwrap();
        // 50 digits is far below the card's levels (n from 11 to 23): refused, with the card's own reason.
        let e = cmd_hunt_base(t.clone(), spec, &o, "never_made".into()).unwrap_err();
        assert!(e.contains("does not take") && e.contains("graphics card") && e.contains("n from 11 to 23"), "{e}");
        let ask = |t: &Target, spec: BaseSpec, device: &str, rate: Option<f64>, trial: bool| front::BaseEstimateAsk {
            target: t.clone(),
            spec,
            device: device.into(),
            threads: Some(4),
            depth: None,
            rate,
            trial,
            hours: None,
            finds: None,
            until_stopped: false,
            card: 0,
        };
        assert!(front::estimate_base(&ask(&t, spec, "gpu", Some(1.0), true), &mut |_| {}).unwrap_err().contains("does not take"));
        // The −1 cyclotomic member: the card takes it from n = 11, so 50 digits (a smaller n) are refused with the
        // level it needs.
        let cli = Cli::try_parse_from(["kt", "hunt", "record", "--kind", "cyclo-minus", "--digits", "50", "--device", "gpu"]).unwrap();
        let Cmd::Hunt { mode: HuntMode::Record { a, o } } = cli.cmd else { panic!() };
        let (tm, sm) = base_request(&kt_core::kind::base::CYCLO_MINUS, &a).unwrap();
        let e = cmd_hunt_base(tm.clone(), sm, &o, "never_made".into()).unwrap_err();
        assert!(e.contains("does not take") && e.contains("--device cpu"), "{e}");
        assert!(front::estimate_base(&ask(&tm, sm, "gpu", Some(1.0), true), &mut |_| {}).unwrap_err().contains("does not take"));
        // At a level the card takes: a given rate is used, and with --no-trial and no rate it is not estimated.
        let cli = Cli::try_parse_from(["kt", "estimate", "--kind", "gfermat", "--n", "11", "--b-lo", "1000", "--b-hi", "2000"]).unwrap();
        let Cmd::Estimate { a, .. } = cli.cmd else { panic!() };
        let (tc, sc) = base_request(&GFERMAT, &a).unwrap();
        let v = front::estimate_base(&ask(&tc, sc, "gpu", Some(5.0), true), &mut |_| {}).unwrap();
        assert_eq!((v["device"].as_str(), v["rate_source"].as_str(), v["n"].as_u64()), (Some("gpu"), Some("given"), Some(11)));
        let v = front::estimate_base(&ask(&tc, sc, "gpu", None, false), &mut |_| {}).unwrap();
        assert!(v["rate"].is_null() && v["seconds_per_find"].is_null() && v["chance"].is_null(), "{v}");
        let ask = |device: &str, rate: Option<f64>| ask(&t, spec, device, rate, true);
        let v = front::estimate_base(&ask("auto", Some(10.0)), &mut |_| {}).unwrap();
        // 0.8.0: the depth of the hunt's cost rule, by the same sieve and decision (V = threads / rate here).
        assert_eq!((v["device"].as_str(), v["digits"].as_u64(), v["depth_source"].as_str()), (Some("cpu"), Some(50), Some("cost rule")));
        let rule = v["depth_rule"].as_str().unwrap();
        assert!(rule.starts_with(kt_core::costdepth::COST_RULE) && rule.contains("V = 0.400000 thread-s") && rule.contains("a target of 1 finds"), "{rule}");
        let depth = v["depth"].as_u64().unwrap();
        assert!(depth >= kt_core::costdepth::COST_START && depth.is_power_of_two(), "{depth}");
        assert!(v["tests_per_find"].as_f64().unwrap() > 1.0);
        assert!(front::estimate_text(&v).contains("a find is one prime"));
    }
}
