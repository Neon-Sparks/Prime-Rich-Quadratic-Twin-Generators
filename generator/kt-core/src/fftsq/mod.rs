//! Squaring of large non-negative integers with a floating-point FFT.
//!
//! The number is cut into balanced digits of `b` bits (each in [−2^(b−1), 2^(b−1))), zero-padded to
//! the real length 2·len and packed two reals per complex value. One complex FFT of length `len`,
//! the standard real-FFT post-processing, a pointwise square of the half-length spectrum, the
//! matching pre-processing and one inverse FFT give the acyclic square of the digit vector. Every
//! output coefficient is rounded; the largest distance to the nearest integer is returned, so a
//! caller can throw away any squaring whose error is too large. The carry then runs in i64 into
//! u64 limbs (`square_limbs`, for callers that keep raw limbs), or into a `rug::Integer` with one
//! assignment (`square`).
//!
//! The passes around the transform (digit split, spectrum pass, rounding) have scalar versions here
//! and vector versions in `simd` (AVX2 / AVX-512, chosen at run time), which give bit-identical
//! results. Squarers are cached per thread and layout (`cached_squarer`), so a test does not plan
//! its transform again.

mod simd;

use rug::integer::Order;
use rug::Integer;
use rustfft::num_complex::Complex64;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;

/// A transform length and digit size. `len` is the complex transform length; the real
/// convolution length is 2·len.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Layout {
    pub len: usize,
    pub digit_bits: u32,
}

impl Layout {
    /// Largest `bits` whose square this layout holds: 2·len·b ≥ 2·bits + 2·b, so bits ≤ (len − 1)·b.
    ///
    /// Why the rule suffices: x < 2^bits has n = ⌈bits/b⌉ chunks, and balancing may carry one more
    /// digit, so at most n + 1 digits and 2n + 1 product coefficients. With bits = q·b + r
    /// (0 ≤ r < b) the rule gives 2·len ≥ 2q + 2 + 2r/b, which is ≥ 2n + 1 in both cases r = 0 and
    /// r > 0, so the cyclic convolution of real length 2·len never wraps.
    pub fn capacity_bits(&self) -> u64 {
        (self.len as u64 - 1) * self.digit_bits as u64
    }
}

/// Table lengths: 2^j, 3·2^j and 5·2^j from 64 to 2^17, increasing.
pub fn table_lengths() -> Vec<usize> {
    let mut v = Vec::new();
    for m in [1usize, 3, 5] {
        let mut l = m;
        while l <= 1 << 17 {
            if l >= 64 {
                v.push(l);
            }
            l *= 2;
        }
    }
    v.sort_unstable();
    v
}

/// The layout table: for each length the largest digit size b whose largest round-off error over
/// 1,000 random full-size inputs was below 0.1 under both of two independent seed streams (the
/// measurement seed and a check seed).
///
/// Measured 7 Dec 2026 (i5-11400F, rustfft 6.4.1, `fftsq_measure_layouts`); largest error at the
/// chosen b and at b + 1, as (measurement seed / check seed). The first table (one seed) had
/// b 23 at length 64; the check seed gave 0.1094 there, so it is now 22. `fftsq_layout_error_margin`
/// re-measures every entry with a third, independent seed.
/// - len     64: b 22 (0.0234 / 0.0234), b 23 (0.0977 / 0.1094)
/// - len     80: b 22 (0.0312 / 0.0312), b 23 (0.1250 / 0.1250)
/// - len     96: b 22 (0.0527 / 0.0508), b 23 (0.2188 / 0.1875)
/// - len    128: b 22 (0.0391 / 0.0332), b 23 (0.1328 / 0.1562)
/// - len    160: b 22 (0.0547 / 0.0391), b 23 (0.1641 / 0.1875)
/// - len    192: b 22 (0.0859 / 0.0781), b 23 (0.2969 / 0.2500)
/// - len    256: b 22 (0.0625 / 0.0625), b 23 (0.2500 / 0.5000)
/// - len    320: b 22 (0.0781 / 0.0693), b 23 (0.2500 / 0.2500)
/// - len    384: b 21 (0.0234 / 0.0264), b 22 (0.1094 / 0.0977)
/// - len    512: b 22 (0.0781 / 0.0781), b 23 (0.5000 / 0.2500)
/// - len    640: b 21 (0.0312 / 0.0273), b 22 (0.1250 / 0.1250)
/// - len    768: b 21 (0.0527 / 0.0679), b 22 (0.2500 / 0.2261)
/// - len   1024: b 21 (0.0352 / 0.0332), b 22 (0.1406 / 0.1562)
/// - len   1280: b 21 (0.0469 / 0.0469), b 22 (0.1562 / 0.1562)
/// - len   1536: b 21 (0.0820 / 0.0859), b 22 (0.2734 / 0.2578)
/// - len   2048: b 21 (0.0625 / 0.0625), b 22 (0.2188 / 0.2188)
/// - len   2560: b 21 (0.0625 / 0.0664), b 22 (0.2500 / 0.2500)
/// - len   3072: b 20 (0.0273 / 0.0312), b 21 (0.1406 / 0.1211)
/// - len   4096: b 21 (0.0781 / 0.0781), b 22 (0.2500 / 0.2500)
/// - len   5120: b 20 (0.0273 / 0.0254), b 21 (0.1094 / 0.1094)
/// - len   6144: b 20 (0.0430 / 0.0439), b 21 (0.1719 / 0.1797)
/// - len   8192: b 20 (0.0352 / 0.0312), b 21 (0.1562 / 0.1260)
/// - len  10240: b 20 (0.0410 / 0.0391), b 21 (0.1719 / 0.1562)
/// - len  12288: b 20 (0.0811 / 0.0820), b 21 (0.2552 / 0.2847)
/// - len  16384: b 20 (0.0469 / 0.0469), b 21 (0.1875 / 0.2031)
/// - len  20480: b 20 (0.0625 / 0.0625), b 21 (0.2344 / 0.2500)
/// - len  24576: b 19 (0.0283 / 0.0276), b 20 (0.1133 / 0.1133)
/// - len  32768: b 20 (0.0781 / 0.0781), b 21 (0.2500 / 0.2500)
/// - len  40960: b 20 (0.0938 / 0.0938), b 21 (0.2500 / 0.2500)
/// - len  49152: b 19 (0.0391 / 0.0410), b 20 (0.1562 / 0.1641)
/// - len  65536: b 19 (0.0312 / 0.0352), b 20 (0.1250 / 0.1133)
/// - len  81920: b 19 (0.0332 / 0.0352), b 20 (0.1250 / 0.1562)
/// - len  98304: b 19 (0.0781 / 0.0742), b 20 (0.2500 / 0.2578)
/// - len 131072: b 19 (0.0469 / 0.0469), b 20 (0.1875 / 0.1875)
pub const LAYOUTS: &[Layout] = &[
    Layout { len: 64, digit_bits: 22 },
    Layout { len: 80, digit_bits: 22 },
    Layout { len: 96, digit_bits: 22 },
    Layout { len: 128, digit_bits: 22 },
    Layout { len: 160, digit_bits: 22 },
    Layout { len: 192, digit_bits: 22 },
    Layout { len: 256, digit_bits: 22 },
    Layout { len: 320, digit_bits: 22 },
    Layout { len: 384, digit_bits: 21 },
    Layout { len: 512, digit_bits: 22 },
    Layout { len: 640, digit_bits: 21 },
    Layout { len: 768, digit_bits: 21 },
    Layout { len: 1024, digit_bits: 21 },
    Layout { len: 1280, digit_bits: 21 },
    Layout { len: 1536, digit_bits: 21 },
    Layout { len: 2048, digit_bits: 21 },
    Layout { len: 2560, digit_bits: 21 },
    Layout { len: 3072, digit_bits: 20 },
    Layout { len: 4096, digit_bits: 21 },
    Layout { len: 5120, digit_bits: 20 },
    Layout { len: 6144, digit_bits: 20 },
    Layout { len: 8192, digit_bits: 20 },
    Layout { len: 10240, digit_bits: 20 },
    Layout { len: 12288, digit_bits: 20 },
    Layout { len: 16384, digit_bits: 20 },
    Layout { len: 20480, digit_bits: 20 },
    Layout { len: 24576, digit_bits: 19 },
    Layout { len: 32768, digit_bits: 20 },
    Layout { len: 40960, digit_bits: 20 },
    Layout { len: 49152, digit_bits: 19 },
    Layout { len: 65536, digit_bits: 19 },
    Layout { len: 81920, digit_bits: 19 },
    Layout { len: 98304, digit_bits: 19 },
    Layout { len: 131072, digit_bits: 19 },
];

/// The smallest table layout whose capacity holds the square of a `bits`-bit number; `None` above
/// the table.
pub fn layout_for(bits: u64) -> Option<Layout> {
    LAYOUTS.iter().copied().find(|l| l.capacity_bits() >= bits)
}

/// Output coefficients at or above 2^49 in size are reported with error 0.5. There the spacing of
/// f64 values is 1/8 or more, so the distance to the nearest integer no longer shows a wrong
/// rounding (from 2^52 on every f64 is an integer and the measured error would read 0). Random
/// inputs stay below it (estimated largest about 2^48, at the shortest lengths, where digits are
/// largest; no random input in the tests was flagged). Inputs whose digits are all near the same
/// extreme value can reach it and are then sent to the caller's fallback.
pub const Y_LIMIT: f64 = (1u64 << 49) as f64;

pub(crate) const ROUND_MAGIC: f64 = 6755399441055744.0; // 1.5 · 2^52

/// Zero limbs an input carries above ⌈bits / 64⌉ (see `FftSquarer::input_limbs`). Must stay at least 4:
/// `proof::MontMod::redc_to` requires nl + 4 limbs in the residue (this buffer).
const INPUT_SPARE: usize = 10;

/// A complex FFT of fixed length. `inverse` is unscaled, like rustfft's.
#[allow(clippy::len_without_is_empty)] // a transform always has a fixed, non-zero length
pub trait Transform: Send {
    fn len(&self) -> usize;
    fn forward(&mut self, buf: &mut [Complex64]);
    fn inverse(&mut self, buf: &mut [Complex64]);
}

/// The rustfft transform.
pub struct RustFft {
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
    scratch: Vec<Complex64>,
}

impl RustFft {
    pub fn new(len: usize) -> RustFft {
        let mut planner = FftPlanner::<f64>::new();
        let fwd = planner.plan_fft_forward(len);
        let inv = planner.plan_fft_inverse(len);
        let n = fwd.get_inplace_scratch_len().max(inv.get_inplace_scratch_len());
        RustFft { fwd, inv, scratch: vec![Complex64::new(0.0, 0.0); n] }
    }
}

impl Transform for RustFft {
    fn len(&self) -> usize {
        self.fwd.len()
    }
    fn forward(&mut self, buf: &mut [Complex64]) {
        self.fwd.process_with_scratch(buf, &mut self.scratch);
    }
    fn inverse(&mut self, buf: &mut [Complex64]) {
        self.inv.process_with_scratch(buf, &mut self.scratch);
    }
}

/// The three checks of one squaring, kept apart so tests can see which one fired.
#[derive(Clone, Copy, Debug)]
pub struct SquareCheck {
    /// Largest round-off error max |y − round(y)| over all output coefficients.
    pub round_err: f64,
    /// Largest rounded output coefficient |round(y)|.
    pub max_output: f64,
    /// Whether the output carry ended at zero (it must, since 0 ≤ x² < 2^(2·len·b)).
    pub carry_ok: bool,
    /// Whether every rounded output above the carried ones (from `n_out` to 2·len) is zero (it must be: x² has
    /// fewer digits; a non-zero value there means the transform went wrong).
    pub tail_zero: bool,
}

impl SquareCheck {
    /// The error `square` reports: 0.5 if the size guard (`Y_LIMIT`), the carry check or the zero check of the
    /// unused outputs fired, else the round-off error.
    pub fn error(&self) -> f64 {
        if self.max_output >= Y_LIMIT || !self.carry_ok || !self.tail_zero {
            0.5
        } else {
            self.round_err
        }
    }
}

/// Which implementation of the passes around the transform runs (digit split, spectrum pass, rounding).
/// The vector versions give bit-identical results to the scalar ones (`simd_passes_match_scalar`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Simd {
    Scalar,
    Avx2,
    Avx512,
}

/// The best level this CPU has, detected once (`is_x86_feature_detected!`).
pub fn simd_detected() -> Simd {
    static LEVEL: std::sync::OnceLock<Simd> = std::sync::OnceLock::new();
    *LEVEL.get_or_init(simd::detect)
}

/// Parses a `KT_SIMD` value: `auto` (or unset / empty) is the detected level; `avx512`, `avx2` and `scalar` (case
/// ignored) pick that level, and an error is returned if the CPU lacks it or the value is unknown.
pub fn parse_simd_request(req: Option<&str>) -> Result<Simd, String> {
    let r = req.map(|s| s.trim().to_ascii_lowercase()).unwrap_or_default();
    let level = match r.as_str() {
        "" | "auto" => return Ok(simd_detected()),
        "scalar" => Simd::Scalar,
        "avx2" => Simd::Avx2,
        "avx512" => Simd::Avx512,
        _ => {
            return Err(format!(
                "KT_SIMD={}: unknown value (use auto, avx512, avx2 or scalar)",
                req.unwrap_or_default()
            ))
        }
    };
    if level != Simd::Scalar && !simd::available().contains(&level) {
        return Err(format!("KT_SIMD={}: {level:?} is not available on this CPU", req.unwrap_or_default()));
    }
    Ok(level)
}

/// The level this process uses for the passes: `KT_SIMD` if set (see [`parse_simd_request`]), else the detected
/// level. Read once. Panics on a bad `KT_SIMD`; `kt` calls [`check_simd_env`] first to report it cleanly.
pub fn simd_chosen() -> Simd {
    static LEVEL: std::sync::OnceLock<Simd> = std::sync::OnceLock::new();
    *LEVEL.get_or_init(|| check_simd_env().unwrap_or_else(|e| panic!("{e}")))
}

/// Reads and checks the `KT_SIMD` environment variable (unset: the detected level).
pub fn check_simd_env() -> Result<Simd, String> {
    match std::env::var("KT_SIMD") {
        Ok(v) => parse_simd_request(Some(&v)),
        Err(std::env::VarError::NotPresent) => parse_simd_request(None),
        Err(e) => Err(format!("KT_SIMD: {e}")),
    }
}

thread_local! {
    /// The level set for the calling thread (None: the process's chosen level). A hunt sets it on its own
    /// threads when the load trial picked a level (T47); the tests use it to run every level.
    static FORCE: std::cell::Cell<Option<Simd>> = const { std::cell::Cell::new(None) };
}

/// A vector level set for the calling thread until this value is dropped (the level before it then returns).
/// Other threads are not touched.
pub struct ThreadLevel(Option<Simd>);

impl ThreadLevel {
    /// Sets `level` for the calling thread. Error if this CPU lacks it.
    pub fn set(level: Simd) -> Result<ThreadLevel, String> {
        ThreadLevel::check(level)?;
        Ok(ThreadLevel(FORCE.with(|f| f.replace(Some(level)))))
    }

    /// Sets `level` for the calling thread for the rest of its life (for the worker threads of a pool).
    pub fn set_for_good(level: Simd) -> Result<(), String> {
        ThreadLevel::check(level)?;
        FORCE.with(|f| f.set(Some(level)));
        Ok(())
    }

    fn check(level: Simd) -> Result<(), String> {
        if level != Simd::Scalar && !simd::available().contains(&level) {
            return Err(format!("{level:?} is not available on this CPU"));
        }
        Ok(())
    }
}

impl Drop for ThreadLevel {
    fn drop(&mut self) {
        FORCE.with(|f| f.set(self.0));
    }
}

/// The name of a level as the records store it ("avx512", "avx2", "scalar").
pub fn simd_name(level: Simd) -> String {
    format!("{level:?}").to_ascii_lowercase()
}

/// Test-only: force (or stop forcing) the scalar passes on the calling thread.
#[cfg(test)]
pub(crate) fn force_scalar(on: bool) {
    force_level(if on { Some(Simd::Scalar) } else { None });
}

/// Test-only: force a level on the calling thread (it must be one the CPU has; the passes check), or None.
#[cfg(test)]
pub(crate) fn force_level(level: Option<Simd>) {
    FORCE.with(|f| f.set(level));
}

/// The vector levels this CPU can run, for the tests.
#[cfg(test)]
pub(crate) fn simd_available() -> Vec<Simd> {
    simd::available()
}

/// The level the passes use now on the calling thread: the one set for it ([`ThreadLevel`]), else the process's
/// chosen level ([`simd_chosen`]).
pub fn simd_in_use() -> Simd {
    if let Some(l) = FORCE.with(|f| f.get()) {
        return l;
    }
    simd_chosen()
}

/// True if the user set `KT_SIMD` to a level (anything but unset, empty or `auto`).
pub fn simd_env_given() -> bool {
    std::env::var("KT_SIMD").is_ok_and(|v| !matches!(v.trim().to_ascii_lowercase().as_str(), "" | "auto"))
}

thread_local! {
    /// Squarers kept for reuse on this thread, at most one per layout in use (see `cached_squarer`).
    static CACHE: std::cell::RefCell<Vec<FftSquarer>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Squarers built by `cached_squarer` on this thread (a cache miss each).
    static BUILDS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// A squarer for numbers below 2^bits from this thread's cache, or a newly built one (planning the transform and
/// the twiddles) if none of that layout is free. Give it back with [`return_squarer`] so the next test on this
/// thread reuses it. Error above the layout table.
pub fn cached_squarer(bits: u64) -> Result<FftSquarer, String> {
    let l = layout_for(bits).ok_or_else(|| format!("fftsq: {bits} bits is above the layout table"))?;
    let hit = CACHE.with(|c| {
        let mut c = c.borrow_mut();
        c.iter().position(|s| s.layout == l).map(|i| c.swap_remove(i))
    });
    let mut s = match hit {
        Some(s) => s,
        None => {
            BUILDS.with(|b| b.set(b.get() + 1));
            FftSquarer::with_layout(l, Box::new(RustFft::new(l.len)))?
        }
    };
    s.set_bits(bits);
    Ok(s)
}

/// Puts a squarer back into this thread's cache.
pub fn return_squarer(s: FftSquarer) {
    CACHE.with(|c| c.borrow_mut().push(s));
}

/// How many squarers `cached_squarer` has built on this thread.
pub fn squarer_builds() -> u64 {
    BUILDS.with(|b| b.get())
}

/// Squares numbers below 2^bits with a fixed layout and transform.
pub struct FftSquarer {
    layout: Layout,
    bits: u64,
    /// Input digits: ⌈bits / b⌉ (one more may come from the balancing carry).
    nd: usize,
    /// Output coefficients carried into the square: 2·nd + 2 (at most 2·len); the higher ones are 0 exactly. All
    /// 2·len outputs are rounded, so the round-off error and the size guard cover every output coefficient (a
    /// higher one far from 0 shows a bad transform even though it is not used).
    n_out: usize,
    t: Box<dyn Transform>,
    buf: Vec<Complex64>,
    /// w^k = exp(−2πi·k/(2·len)) for k = 0..=len/2.
    tw: Vec<Complex64>,
    /// The square as u64 limbs (`out_limbs`), and a zero-padded copy of an `Integer` input.
    limbs: Vec<u64>,
    pad: Vec<u64>,
    /// Rounded output coefficients.
    ints: Vec<i64>,
    /// Test hook: adds `delta` to output coefficient `index` (in output units) before rounding.
    #[cfg(test)]
    perturb: Option<(usize, f64)>,
}

impl FftSquarer {
    /// Picks the smallest table layout for `bits` and builds a rustfft transform.
    pub fn new(bits: u64) -> Result<FftSquarer, String> {
        let l = layout_for(bits).ok_or_else(|| format!("fftsq: {bits} bits is above the layout table"))?;
        let mut s = FftSquarer::with_layout(l, Box::new(RustFft::new(l.len)))?;
        s.set_bits(bits);
        Ok(s)
    }

    /// Like `new`, with a given transform of the layout's length.
    pub fn with_transform(bits: u64, t: Box<dyn Transform>) -> Result<FftSquarer, String> {
        let l = layout_for(bits).ok_or_else(|| format!("fftsq: {bits} bits is above the layout table"))?;
        let mut s = FftSquarer::with_layout(l, t)?;
        s.set_bits(bits);
        Ok(s)
    }

    /// Any layout (used to measure the table, to test oversized digits, and by other
    /// transforms); accepts inputs up to the layout's capacity. Only the layouts in `LAYOUTS`
    /// have a measured error margin; for any other layout the margin is unknown and only the
    /// per-squaring checks protect the result.
    pub fn with_layout(layout: Layout, t: Box<dyn Transform>) -> Result<FftSquarer, String> {
        let len = layout.len;
        if len < 4 || !len.is_multiple_of(2) {
            return Err(format!("fftsq: length {len} must be even and at least 4"));
        }
        if !(2..=30).contains(&layout.digit_bits) {
            return Err(format!("fftsq: digit size {} outside 2..=30", layout.digit_bits));
        }
        if t.len() != len {
            return Err(format!("fftsq: transform length {} differs from layout length {len}", t.len()));
        }
        let n2 = 2.0 * len as f64;
        let tw = (0..=len / 2)
            .map(|k| {
                let a = -2.0 * std::f64::consts::PI * k as f64 / n2;
                Complex64::new(a.cos(), a.sin())
            })
            .collect();
        // Room for the limb reduction of proof.rs, which needs 2·⌈bits / 64⌉ + 2 limbs.
        let out_limbs = (2 * len * layout.digit_bits as usize).div_ceil(64) + 4;
        // See `input_limbs`.
        let in_limbs = (len * layout.digit_bits as usize).div_ceil(64) + INPUT_SPARE;
        let mut s = FftSquarer {
            layout,
            bits: 0,
            nd: 0,
            n_out: 0,
            t,
            buf: vec![Complex64::new(0.0, 0.0); len],
            tw,
            limbs: vec![0; out_limbs],
            pad: vec![0; in_limbs],
            ints: vec![0; 2 * len],
            #[cfg(test)]
            perturb: None,
        };
        s.set_bits(layout.capacity_bits());
        Ok(s)
    }

    /// Accept inputs below 2^bits (at most the layout's capacity).
    fn set_bits(&mut self, bits: u64) {
        assert!(bits <= self.layout.capacity_bits(), "fftsq: {bits} bits above the layout's capacity");
        self.bits = bits;
        self.nd = bits.div_ceil(self.layout.digit_bits as u64) as usize;
        self.n_out = (2 * self.nd + 2).min(2 * self.layout.len);
    }

    pub fn layout(&self) -> Layout {
        self.layout
    }

    /// Limbs an input to `square_limbs` must have: ⌈bits / 64⌉ + `INPUT_SPARE`, zero above x (the vector digit
    /// split reads 8-limb windows that may reach past the last digit).
    pub fn input_limbs(&self) -> usize {
        self.bits.div_ceil(64) as usize + INPUT_SPARE
    }

    /// Sets `out = x²` and returns the largest round-off error max |y − round(y)| over all output
    /// coefficients. Requires 0 ≤ x < 2^bits (panics otherwise). Returns 0.5 when an output
    /// coefficient reached `Y_LIMIT`, when the carry does not end at zero, or when an output above the
    /// carried ones is not zero (both only possible when rounding went wrong), so the caller discards
    /// `out`. `out` is exact whenever the returned error is at most 0.25 (the caller's threshold).
    pub fn square(&mut self, x: &Integer, out: &mut Integer) -> f64 {
        self.square_checked(x, out).error()
    }

    /// Like `square`, returning the three checks separately.
    pub fn square_checked(&mut self, x: &Integer, out: &mut Integer) -> SquareCheck {
        assert!(
            *x >= 0 && x.significant_bits() as u64 <= self.bits,
            "fftsq: input must satisfy 0 <= x < 2^{}",
            self.bits
        );
        let mut pad = std::mem::take(&mut self.pad);
        let xl = x.as_limbs();
        pad[..xl.len()].copy_from_slice(xl);
        pad[xl.len()..].fill(0);
        let check = self.square_limbs(&pad);
        self.pad = pad;
        out.assign_digits(&self.limbs[..self.used_limbs()], Order::Lsf);
        check
    }

    /// Squares x given as little-endian u64 limbs, x < 2^bits, with at least `input_limbs()` limbs (zeros above
    /// x's top). The square goes to `out_limbs()`; the checks are returned as in `square_checked` (the square is
    /// exact whenever `error()` is at most 0.25).
    pub fn square_limbs(&mut self, x: &[u64]) -> SquareCheck {
        assert!(x.len() >= self.input_limbs(), "fftsq: input needs {} limbs", self.input_limbs());
        debug_assert!(
            x.iter().rposition(|&l| l != 0).is_none_or(|i| (i as u64 + 1) * 64 - u64::from(x[i].leading_zeros()) <= self.bits),
            "fftsq: input must be below 2^bits"
        );
        let level = simd_in_use();
        let b = self.layout.digit_bits;
        simd::load(level, x, self.nd, b, &mut self.buf);
        self.t.forward(&mut self.buf);
        simd::spectrum(level, &mut self.buf, &self.tw);
        self.t.inverse(&mut self.buf);
        #[cfg(test)]
        self.apply_perturb();
        let scale = 0.125 / self.layout.len as f64;
        // Every output is rounded and checked; only the first n_out can be non-zero and are carried, the rest
        // must round to zero.
        let n = 2 * self.layout.len;
        let (emax, ymax) = simd::round(level, &self.buf, n, scale, &mut self.ints);
        let carry_ok = carry_scalar(&self.ints[..self.n_out], b, &mut self.limbs);
        // An OR over the tail, with no early exit, so it can vectorise.
        let tail_zero = self.ints[self.n_out..n].iter().fold(0i64, |a, &v| a | v) == 0;
        SquareCheck { round_err: emax, max_output: ymax, carry_ok, tail_zero }
    }

    /// The square from the last `square_limbs` (or `square_checked`), little-endian, zero-padded to a fixed length
    /// of at least 2·⌈bits / 64⌉ + 2 limbs.
    pub fn out_limbs(&self) -> &[u64] {
        &self.limbs
    }

    /// The same, writable: a caller may reduce the square in place (the next squaring overwrites it anyway).
    /// `proof::MontMod::redc_to` relies on the buffer holding the square exactly as written here (x < N², every limb
    /// from 2·⌈bits / 64⌉ up zero); write nothing else into it before that reduction (debug builds check it).
    pub fn out_limbs_mut(&mut self) -> &mut [u64] {
        &mut self.limbs
    }

    /// Test hook: add `delta` to output coefficient `index` of every following squaring (None: off).
    #[cfg(test)]
    pub(crate) fn set_perturb(&mut self, p: Option<(usize, f64)>) {
        self.perturb = p;
    }

    #[cfg(test)]
    fn apply_perturb(&mut self) {
        if let Some((i, delta)) = self.perturb {
            let d = delta * 8.0 * self.layout.len as f64;
            if i % 2 == 0 {
                self.buf[i / 2].re += d;
            } else {
                self.buf[i / 2].im += d;
            }
        }
    }

    fn used_limbs(&self) -> usize {
        let mut n = self.limbs.len();
        while n > 0 && self.limbs[n - 1] == 0 {
            n -= 1;
        }
        n
    }
}

/// Splits the limbs of x into `nd` balanced b-bit digits (one more if the balancing carries out of the top) and
/// packs digit 2k + i·digit 2k+1 into buf[k]; the rest of buf is zeroed. `xl` must hold ⌈nd·b / 64⌉ + 1 limbs
/// (the vector versions need ⌊nd·b / 64⌋ + 9).
pub(crate) fn load_scalar(xl: &[u64], nd: usize, b: u32, buf: &mut [Complex64]) {
    let mask = (1u64 << b) - 1;
    let half = 1i64 << (b - 1);
    // A bit reader: `acc` holds `have` < b bits before each refill of 32 bits (have + 32 < 64).
    let mut acc = 0u64;
    let mut have = 0u32;
    let mut half_limb = 0usize;
    let mut carry = 0i64;
    let mut next = |carry: &mut i64| -> f64 {
        if have < b {
            let w = (xl[half_limb / 2] >> (32 * (half_limb % 2) as u32)) as u32;
            acc |= u64::from(w) << have;
            have += 32;
            half_limb += 1;
        }
        let chunk = (acc & mask) as i64;
        acc >>= b;
        have -= b;
        // Balanced digit in [−2^(b−1), 2^(b−1)); a digit at or above 2^(b−1) borrows 2^b
        // from itself and carries 1 into the next digit.
        let d = chunk + *carry;
        *carry = (d >= half) as i64;
        (d - (*carry << b)) as f64
    };
    let pairs = nd / 2;
    for c in &mut buf[..pairs] {
        let d0 = next(&mut carry);
        let d1 = next(&mut carry);
        *c = Complex64::new(d0, d1);
    }
    let mut k = pairs;
    if nd % 2 == 1 {
        let d0 = next(&mut carry);
        buf[k] = Complex64::new(d0, carry as f64);
        k += 1;
    } else if carry != 0 {
        buf[k] = Complex64::new(1.0, 0.0);
        k += 1;
    }
    for c in &mut buf[k..] {
        *c = Complex64::new(0.0, 0.0);
    }
}

/// The b-bit chunk i of x (bits i·b .. i·b + b), for the vector versions' last few digits.
#[inline]
pub(crate) fn chunk_at(xl: &[u64], i: usize, b: u32) -> i64 {
    let off = i * b as usize;
    let (li, sh) = (off / 64, (off % 64) as u32);
    let lo = xl[li] >> sh;
    let hi = if sh + b > 64 { xl[li + 1] << (64 - sh) } else { 0 };
    ((lo | hi) & ((1u64 << b) - 1)) as i64
}

/// Turns the complex spectrum Z of the packed sequence into the half spectrum A of the real
/// sequence, squares it, and packs the squared half spectrum back for the inverse transform.
///
/// For 1 ≤ k ≤ len/2, j = len − k, w = w^k:
/// E = (Z[k] + conj Z[j])/2, O = (Z[k] − conj Z[j])/(2i), A[k] = E + w·O, A[j] = conj(E − w·O).
/// After squaring, D = (S[k] − conj S[j])/2, Y[k] = (S[k] + conj S[j])/2 + i·D·conj w and
/// Y[j] = conj((S[k] + conj S[j])/2) + i·conj(D·conj w). The inverse of Y holds the square's
/// even coefficients in the real parts and the odd ones in the imaginary parts, times len.
/// The vector versions run `pair` on several k at once with the same operations in the same order.
pub(crate) fn spectrum_scalar(buf: &mut [Complex64], tw: &[Complex64]) {
    spectrum_ends(buf, tw);
    let half = buf.len() / 2;
    spectrum_range(buf, tw, 1, half);
}

/// k = 0 and k = len/2 of the spectrum pass.
pub(crate) fn spectrum_ends(buf: &mut [Complex64], tw: &[Complex64]) {
    let len = buf.len();
    let half = len / 2;
    // k = 0: A[0] = Re Z0 + Im Z0, A[len] = Re Z0 − Im Z0 (both real), Y[0] = E + i·O with
    // E = (S0 + S_len)/2, O = (S0 − S_len)/2.
    let z = buf[0];
    let a0 = z.re + z.im;
    let al = z.re - z.im;
    let (s0, sl) = (a0 * a0, al * al);
    // 8 times Y[0], like every other Y (see `pair`).
    buf[0] = Complex64::new(4.0 * (s0 + sl), 4.0 * (s0 - sl));
    // k = len/2 pairs with itself.
    let (yk, _) = pair(buf[half], buf[half], tw[half]);
    buf[half] = yk;
}

/// The pairs k, len − k of the spectrum pass for k in [from, to) (1 ≤ from, to ≤ len/2).
pub(crate) fn spectrum_range(buf: &mut [Complex64], tw: &[Complex64], from: usize, to: usize) {
    let len = buf.len();
    for k in from..to {
        let (yk, yj) = pair(buf[k], buf[len - k], tw[k]);
        buf[k] = yk;
        buf[len - k] = yj;
    }
}

/// One step of the spectrum pass for the pair k, j = len − k (z = Z[k], zj = Z[j], w = w^k).
#[inline(always)]
fn pair(z: Complex64, zj: Complex64, w: Complex64) -> (Complex64, Complex64) {
    let (a, b, c, d) = (z.re, z.im, zj.re, zj.im);
    let (wr, wi) = (w.re, w.im);
    // Every value here is 2 times (E, O, A) or 8 times (F, G, Y) the one in the formulas
    // above; these powers of two are exact. The rounding pass removes them together with the 1/len of
    // the inverse (scale 1/(8·len); for lengths 3·2^j and 5·2^j that scale is not a power of
    // two and adds one rounding per output, which the measured errors include).
    let (er, ei) = (a + c, b - d);
    let (or, oi) = (b + d, c - a);
    let (p, q) = (wr * or - wi * oi, wr * oi + wi * or);
    // A[k] = (er + p, ei + q), A[j] = (er − p, q − ei).
    let (akr, aki) = (er + p, ei + q);
    let (ajr, aji) = (er - p, q - ei);
    let (skr, ski) = (akr * akr - aki * aki, 2.0 * akr * aki);
    let (sjr, sji) = (ajr * ajr - aji * aji, 2.0 * ajr * aji);
    // F = (S[k] + conj S[j])/2, D = (S[k] − conj S[j])/2, G = D·conj w.
    let (fr, fi) = (skr + sjr, ski - sji);
    let (dr, di) = (skr - sjr, ski + sji);
    let (gr, gi) = (dr * wr + di * wi, di * wr - dr * wi);
    // Y[k] = F + i·G, Y[j] = conj F + i·conj G.
    (Complex64::new(fr - gi, fi + gr), Complex64::new(fr + gi, gr - fi))
}

/// Rounds the first `n` real outputs (re, im of buf[0], re, im of buf[1], …) times `scale` to the nearest
/// integers in `ints`, and returns the largest round-off error and the largest |rounded value|.
///
/// Adding and removing 1.5·2^52 rounds to nearest (exact for |y| < 2^51; ties go to even, and a tie is an error
/// of 0.5, which is flagged anyway); the integer is then the low bits of the sum's bit pattern. `f64::round` is
/// a library call on this target and was several times slower. If the largest value reaches `Y_LIMIT` the
/// integers may be wrong; the caller then discards the square. (Digits are finite and below 2^30, so no output
/// can be NaN or infinite.)
pub(crate) fn round_scalar(buf: &[Complex64], n: usize, scale: f64, ints: &mut [i64]) -> (f64, f64) {
    let magic_bits = ROUND_MAGIC.to_bits() as i64;
    // The largest error and size are kept in four lanes so the maxima do not form one long dependency chain.
    let mut el = [0.0f64; 4];
    let mut yl = [0.0f64; 4];
    let mut one = |y: f64, l: usize, v: &mut i64| {
        let t = y + ROUND_MAGIC;
        let r = t - ROUND_MAGIC;
        let e = (y - r).abs();
        let a = r.abs();
        el[l] = if e > el[l] { e } else { el[l] };
        yl[l] = if a > yl[l] { a } else { yl[l] };
        *v = t.to_bits() as i64 - magic_bits;
    };
    for (i, (c, v)) in buf[..n / 2].iter().zip(ints[..n].as_chunks_mut::<2>().0).enumerate() {
        one(c.re * scale, 2 * (i % 2), &mut v[0]);
        one(c.im * scale, 2 * (i % 2) + 1, &mut v[1]);
    }
    (el[0].max(el[1]).max(el[2].max(el[3])), yl[0].max(yl[1]).max(yl[2].max(yl[3])))
}

/// Carries the rounded coefficients into b-bit digits (each in [0, 2^b)) packed into u64 limbs, zeroing the
/// limbs above. Returns whether the final carry was zero (it must be, since 0 ≤ x² < 2^(n·b)).
///
/// One carry chain; digits are packed two at a time, which took the pass from 3.3 to 2.6 µs at 10,000 digits
/// (7 Dec 2026, T17). Three other forms were measured slower than the one-digit loop (3.2 µs there): four
/// interleaved segments with a carry fix-up (4.5), branch-free packing (6.5) and a separate carry pass then
/// packing (7.9).
pub(crate) fn carry_scalar(vals: &[i64], b: u32, limbs: &mut [u64]) -> bool {
    assert!(vals.len().is_multiple_of(2));
    let mask = (1i64 << b) - 1;
    let b2 = 2 * b;
    let mut carry: i64 = 0;
    let mut acc: u64 = 0;
    let mut acc_bits = 0u32;
    let mut li = 0usize;
    // Two digits at a time: d0 | d1·2^b has 2·b <= 60 bits, so the packing branch runs half as often.
    for p in vals.as_chunks::<2>().0 {
        let v = p[0].wrapping_add(carry);
        carry = v >> b;
        let d0 = (v & mask) as u64;
        let v = p[1].wrapping_add(carry);
        carry = v >> b;
        let d = d0 | (((v & mask) as u64) << b);
        acc |= d << acc_bits;
        if acc_bits + b2 >= 64 {
            // Here acc_bits ≥ 64 − 2b > 0, so the shift 64 − acc_bits is in 1..=2b.
            limbs[li] = acc;
            li += 1;
            acc = d >> (64 - acc_bits);
            acc_bits = acc_bits + b2 - 64;
        } else {
            acc_bits += b2;
        }
    }
    if acc_bits > 0 {
        limbs[li] = acc;
        li += 1;
    }
    limbs[li..].fill(0);
    carry == 0
}

/// The stages of one squaring, one call each, for `step_breakdown` (proof.rs) to time them apart.
#[cfg(test)]
impl FftSquarer {
    pub(crate) fn stage_load(&mut self, x: &[u64]) {
        simd::load(simd_in_use(), x, self.nd, self.layout.digit_bits, &mut self.buf);
    }
    pub(crate) fn stage_forward(&mut self) {
        self.t.forward(&mut self.buf);
    }
    pub(crate) fn stage_spectrum(&mut self) {
        simd::spectrum(simd_in_use(), &mut self.buf, &self.tw);
    }
    pub(crate) fn stage_inverse(&mut self) {
        self.t.inverse(&mut self.buf);
    }
    pub(crate) fn stage_round(&mut self) -> (f64, f64) {
        let scale = 0.125 / self.layout.len as f64;
        simd::round(simd_in_use(), &self.buf, 2 * self.layout.len, scale, &mut self.ints)
    }
    pub(crate) fn stage_carry(&mut self) -> bool {
        carry_scalar(&self.ints[..self.n_out], self.layout.digit_bits, &mut self.limbs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::Assign;
    use std::time::Instant;

    /// T20: `KT_SIMD` values map to levels; auto and unset give the detected level; unknown values and levels the
    /// CPU lacks are errors.
    #[test]
    fn simd_request_parsing() {
        let det = simd_detected();
        assert_eq!(parse_simd_request(None), Ok(det));
        assert_eq!(parse_simd_request(Some("auto")), Ok(det));
        assert_eq!(parse_simd_request(Some(" Auto ")), Ok(det));
        assert_eq!(parse_simd_request(Some("")), Ok(det));
        assert_eq!(parse_simd_request(Some("scalar")), Ok(Simd::Scalar));
        assert_eq!(parse_simd_request(Some("SCALAR")), Ok(Simd::Scalar));
        let avail = simd_available();
        for (name, level) in [("avx2", Simd::Avx2), ("AVX2", Simd::Avx2), ("avx512", Simd::Avx512)] {
            let got = parse_simd_request(Some(name));
            if avail.contains(&level) {
                assert_eq!(got, Ok(level), "{name}");
            } else {
                let e = got.expect_err(name);
                assert!(e.contains("not available"), "{e}");
            }
        }
        for bad in ["sse", "avx", "avx-512", "512", "fast"] {
            let e = parse_simd_request(Some(bad)).expect_err(bad);
            assert!(e.contains("KT_SIMD") && e.contains(bad), "{e}");
        }
    }

    /// SplitMix64: a small seeded generator, so the tests need no extra rug feature.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// Uniform x in [0, 2^bits).
        fn below_pow2(&mut self, bits: u64) -> Integer {
            let n = bits.div_ceil(64) as usize;
            let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
            let r = bits % 64;
            if r != 0 {
                limbs[n - 1] &= (1u64 << r) - 1;
            }
            Integer::from_digits(&limbs, Order::Lsf)
        }
        /// Random x with exactly `bits` bits (top bit set): a full-size input.
        fn full(&mut self, bits: u64) -> Integer {
            let mut x = self.below_pow2(bits);
            x.set_bit((bits - 1) as u32, true);
            x
        }
    }

    /// The measurement seed for one length and digit size.
    fn seed_for(l: Layout) -> u64 {
        20_261_207_000 + 100 * l.len as u64 + l.digit_bits as u64
    }

    /// The check seed: a second stream, independent of `seed_for`. The table needs both
    /// below 0.1, and `fftsq_layout_error_margin` re-measures with a third, `margin_seed`.
    fn check_seed(l: Layout) -> u64 {
        Rng(0xC4EC_0000_0000 + 100 * l.len as u64 + l.digit_bits as u64).next()
    }

    /// The margin test's seed, independent of both seeds that set the table.
    fn margin_seed(l: Layout) -> u64 {
        Rng(0x3A26_1000_0000 + 100 * l.len as u64 + l.digit_bits as u64).next()
    }

    const SIZES: [u64; 9] = [64, 1_000, 3_300, 10_000, 22_000, 33_300, 55_000, 100_000, 250_000];

    fn check(sq: &mut FftSquarer, x: &Integer, what: &str) -> f64 {
        let mut out = Integer::new();
        let e = sq.square(x, &mut out);
        let want = Integer::from(x.square_ref());
        assert!(out == want, "{what}: square differs from GMP (bits {}, layout {:?})", x.significant_bits(), sq.layout());
        assert!(e < 0.25, "{what}: error {e} >= 0.25 (layout {:?})", sq.layout());
        e
    }

    #[test]
    fn fftsq_square_matches_gmp_random() {
        let mut rng = Rng(15);
        for &bits in &SIZES {
            let mut sq = FftSquarer::new(bits).unwrap();
            let mut emax = 0.0f64;
            for i in 0..50 {
                let x = if i % 2 == 0 { rng.below_pow2(bits) } else { rng.full(bits) };
                emax = emax.max(check(&mut sq, &x, "random"));
            }
            println!("bits {bits}: layout {:?}, largest error {emax:.4}", sq.layout());
        }
    }

    /// Edge inputs at n bits for a squarer whose digit size is b.
    fn edges(n: u64, b: u32) -> Vec<(String, Integer)> {
        let all = (Integer::from(1) << n as u32) - 1u32;
        let mut v = vec![
            ("0".to_string(), Integer::new()),
            ("1".to_string(), Integer::from(1)),
            ("2^n-1".to_string(), all.clone()),
            ("2^(n-1)".to_string(), Integer::from(1) << (n - 1) as u32),
            ("(2^n-1)/3".to_string(), Integer::from(&all / 3u32)),
        ];
        // Balanced digits all -2^(b-1): chunk 0 = 2^(b-1), every later chunk = 2^(b-1) - 1,
        // so each later chunk plus the incoming carry 1 is again 2^(b-1). Cut to n bits.
        let half = Integer::from(1) << (b - 1);
        let mut x = half.clone();
        let mut pos = b;
        while (pos as u64) < n {
            x += Integer::from(&half - 1u32) << pos;
            pos += b;
        }
        x.keep_bits_mut(n as u32);
        v.push(("negative-extreme digits".to_string(), x));
        // Every chunk 2^(b-1) (each digit balances to -2^(b-1) + carry), cut to n bits.
        let mut y = Integer::new();
        let mut pos = 0u32;
        while (pos as u64) < n {
            y += Integer::from(&half) << pos;
            pos += b;
        }
        y.keep_bits_mut(n as u32);
        v.push(("chunks all 2^(b-1)".to_string(), y));
        v
    }

    #[test]
    fn fftsq_square_matches_gmp_edges() {
        let mut sizes: Vec<u64> = SIZES.to_vec();
        // The largest size each layout used here allows.
        for &bits in &SIZES {
            let l = layout_for(bits).unwrap();
            sizes.push(l.capacity_bits());
        }
        let (mut flagged, mut flagged_exact, mut flagged_bad_carry) = (0, 0, 0);
        for &bits in &sizes {
            // Table layout: the square is exact and unflagged, or it is flagged, and then the size
            // guard must have fired (output ≥ 2^49). Behind the guard the rounding is unreliable,
            // so the square may be wrong and the carry may not end at zero; neither is asserted
            // there, but both are counted. An unflagged wrong square, or a flag raised by the
            // round-off or carry check while the outputs were below 2^49, fails.
            let mut sq = FftSquarer::new(bits).unwrap();
            let l = sq.layout();
            let mut out = Integer::new();
            for (name, x) in edges(bits, l.digit_bits) {
                let c = sq.square_checked(&x, &mut out);
                let what = format!("{name} at {bits} bits, {l:?}, {c:?}");
                let exact = out == Integer::from(x.square_ref());
                if c.error() > 0.25 {
                    flagged += 1;
                    assert!(c.max_output >= Y_LIMIT, "{what}: flagged, but not by the size guard");
                    flagged_exact += exact as usize;
                    flagged_bad_carry += !c.carry_ok as usize;
                    println!("{what}: flagged by the size guard, square exact: {exact}");
                } else {
                    assert!(c.carry_ok && exact, "{what}: unflagged but wrong");
                }
            }
            // Same length, digits 4 bits smaller: every edge square must be exact and unflagged,
            // so the digit split, the balanced carry and the output carry are always exercised.
            let small = Layout { len: l.len, digit_bits: l.digit_bits - 4 };
            let mut sq = FftSquarer::with_layout(small, Box::new(RustFft::new(small.len))).unwrap();
            let n = bits.min(small.capacity_bits());
            for (name, x) in edges(n, small.digit_bits).into_iter().chain(edges(small.capacity_bits(), small.digit_bits)) {
                check(&mut sq, &x, &format!("{name} at {} bits, {small:?}", x.significant_bits()));
            }
        }
        println!(
            "{flagged} edge inputs flagged at table layouts, all by the size guard; {flagged_exact} still exact, {flagged_bad_carry} with a non-zero final carry"
        );
    }

    #[test]
    fn fftsq_layout_error_margin() {
        // Seeds independent of both measurement streams, so this test can find a marginal entry.
        for l in LAYOUTS {
            let mut rng = Rng(margin_seed(*l));
            let bits = l.capacity_bits();
            let mut sq = FftSquarer::new(bits).unwrap();
            assert_eq!(sq.layout(), *l);
            let mut out = Integer::new();
            let (mut emax, mut ymax) = (0.0f64, 0.0f64);
            for _ in 0..1000 {
                let x = rng.full(bits);
                let c = sq.square_checked(&x, &mut out);
                // No random input trips the size guard or the carry check.
                assert!(c.max_output < Y_LIMIT && c.carry_ok, "layout {l:?}: {c:?}");
                emax = emax.max(c.round_err);
                ymax = ymax.max(c.max_output);
            }
            println!("len {:6} b {:2}: largest error {emax:.4}, largest output 2^{:.2}", l.len, l.digit_bits, ymax.log2());
            assert!(emax < 0.1, "layout {l:?}: largest error {emax}");
            // The round-off measurement is not stuck at zero.
            assert!(emax > 0.0, "layout {l:?}: round-off error is exactly 0");
        }
    }

    #[test]
    fn fftsq_oversized_digits_are_caught_by_size_guard() {
        // Table digit size + 3 at length 65,536: outputs near 2^51, where the round-off error can
        // no longer be read; the size guard must fire.
        let mut rng = Rng(3);
        let base = *LAYOUTS.iter().find(|l| l.len == 1 << 16).unwrap();
        let big = Layout { len: base.len, digit_bits: base.digit_bits + 3 };
        let mut sq = FftSquarer::with_layout(big, Box::new(RustFft::new(big.len))).unwrap();
        let mut out = Integer::new();
        let x = rng.full(big.capacity_bits());
        let c = sq.square_checked(&x, &mut out);
        println!("oversized layout {big:?}: {c:?}");
        assert!(c.max_output >= Y_LIMIT, "size guard did not fire: {c:?}");
        assert!(c.error() > 0.25);
    }

    #[test]
    fn fftsq_oversized_digits_are_caught_by_round_off() {
        // Table digit size + 2 at length 65,536, inputs at 85% of the capacity: outputs stay
        // near 2^48.8, below the size guard, and the carry ends at zero, so only the round-off
        // measurement can flag these squarings. Each must report a round-off error above 0.25.
        let mut rng = Rng(99);
        let base = *LAYOUTS.iter().find(|l| l.len == 1 << 16).unwrap();
        let big = Layout { len: base.len, digit_bits: base.digit_bits + 2 };
        let mut sq = FftSquarer::with_layout(big, Box::new(RustFft::new(big.len))).unwrap();
        let bits = big.capacity_bits() * 85 / 100;
        let mut out = Integer::new();
        for _ in 0..8 {
            let x = rng.full(bits);
            let c = sq.square_checked(&x, &mut out);
            println!("layout {big:?}, {bits} bits: {c:?}");
            assert!(c.max_output < Y_LIMIT && c.carry_ok, "another check fired: {c:?}");
            assert!(c.round_err > 0.25 && c.error() > 0.25, "round-off not caught: {c:?}");
        }
    }

    #[test]
    fn fftsq_wrong_rounding_is_caught_by_round_off() {
        // A controlled error injected into one output coefficient at a table layout (10,000
        // digits). +0.6 makes that coefficient round to the wrong integer: the square is wrong,
        // the carry still ends at zero and the output stays small, so only the round-off
        // measurement shows it. +0.3 rounds correctly but must still be flagged.
        let mut rng = Rng(5);
        let bits = 33_220;
        let x = rng.full(bits);
        let want = Integer::from(x.square_ref());
        let mut out = Integer::new();
        for (delta, exact) in [(0.6, false), (-0.6, false), (0.3, true)] {
            let mut sq = FftSquarer::new(bits).unwrap();
            sq.perturb = Some((1_001, delta));
            let c = sq.square_checked(&x, &mut out);
            println!("perturbation {delta}: {c:?}");
            assert_eq!(out == want, exact, "perturbation {delta}");
            assert!(c.max_output < Y_LIMIT && c.carry_ok, "another check fired: {c:?}");
            assert!(c.round_err > 0.25 && c.error() > 0.25, "perturbation {delta} not caught: {c:?}");
        }
    }

    /// Review fix (7 Dec 2026): the round-off check covers every output coefficient, also those above the 2·nd + 2
    /// that are carried. An error of 0.3 put on the last output (exactly 0, not used) must be flagged; the square
    /// itself stays exact.
    #[test]
    fn fftsq_unused_outputs_are_checked() {
        let mut rng = Rng(6);
        let bits = 33_220;
        let x = rng.full(bits);
        let want = Integer::from(x.square_ref());
        let mut out = Integer::new();
        let mut sq = FftSquarer::new(bits).unwrap();
        let last = 2 * sq.layout().len - 1;
        assert!(last >= sq.n_out, "the last output must lie above the carried ones");
        for level in std::iter::once(Simd::Scalar).chain(simd::available()) {
            force_level(Some(level));
            sq.perturb = Some((last, 0.3));
            let c = sq.square_checked(&x, &mut out);
            force_level(None);
            println!("{level:?}: {c:?}");
            assert!(out == want);
            assert!(c.round_err > 0.25 && c.error() > 0.25, "{level:?}: unused output not checked: {c:?}");
        }
    }

    /// T15 (added after the final review): the outputs above `n_out` must round to zero. A ±1 put on the last one
    /// rounds cleanly (small round-off) and leaves the square exact, but a non-zero value there means the transform
    /// went wrong, so the square must be reported as failed (error 0.5) at every SIMD level.
    #[test]
    fn fftsq_unused_outputs_must_be_zero() {
        let mut rng = Rng(7);
        let bits = 33_220;
        let x = rng.full(bits);
        let want = Integer::from(x.square_ref());
        let mut out = Integer::new();
        let mut sq = FftSquarer::new(bits).unwrap();
        let last = 2 * sq.layout().len - 1;
        assert!(last >= sq.n_out, "the last output must lie above the carried ones");
        for level in std::iter::once(Simd::Scalar).chain(simd::available()) {
            for delta in [1.0, -1.0] {
                force_level(Some(level));
                sq.perturb = Some((last, delta));
                let c = sq.square_checked(&x, &mut out);
                force_level(None);
                println!("{level:?} {delta:+}: {c:?}");
                assert!(out == want);
                assert!(c.round_err <= 0.25 && c.max_output < Y_LIMIT && c.carry_ok, "{level:?}: {c:?}");
                assert_eq!(c.error(), 0.5, "{level:?} {delta:+}: non-zero unused output not flagged: {c:?}");
            }
        }
        sq.perturb = None;
        let c = sq.square_checked(&x, &mut out);
        assert!(out == want && c.error() <= 0.25, "{c:?}");
    }

    fn same_c(a: &[Complex64], b: &[Complex64]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.re.to_bits() == y.re.to_bits() && x.im.to_bits() == y.im.to_bits())
    }

    /// Every chunk 2^(b−1) − 1: every balanced digit at its largest value, no carries. Cut to n bits.
    fn all_max_digits(n: u64, b: u32) -> Integer {
        let c = (Integer::from(1) << (b - 1)) - 1u32;
        let mut x = Integer::new();
        let mut pos = 0u32;
        while (pos as u64) < n {
            x += Integer::from(&c << pos);
            pos += b;
        }
        x.keep_bits_mut(n as u32);
        x
    }

    /// T17: each vector pass against the scalar pass, at every table length, on random and edge inputs:
    /// bit-identical digits, spectrum, rounded integers, round-off error and largest output.
    #[test]
    fn simd_passes_match_scalar() {
        let levels = simd::available();
        println!("vector levels on this CPU: {levels:?}");
        let mut rng = Rng(171);
        let mut checked = 0;
        for l in LAYOUTS {
            let bits = l.capacity_bits();
            let b = l.digit_bits;
            let sq0 = FftSquarer::new(bits).unwrap();
            let (len, nd, n_out) = (l.len, sq0.nd, sq0.n_out);
            let mut t = RustFft::new(len);
            let mut inputs: Vec<(String, Integer)> = edges(bits, b);
            inputs.push(("all-max digits".into(), all_max_digits(bits, b)));
            for i in 0..4 {
                inputs.push((format!("random {i}"), if i % 2 == 0 { rng.full(bits) } else { rng.below_pow2(bits) }));
            }
            let scale = 0.125 / len as f64;
            for (name, x) in inputs {
                let what = format!("{name}, {l:?}");
                let mut xl = vec![0u64; sq0.input_limbs()];
                x.write_digits(&mut xl, Order::Lsf);
                let garbage = Complex64::new(f64::NAN, 1e300);
                let mut want = vec![garbage; len];
                load_scalar(&xl, nd, b, &mut want);
                let mut z = want.clone();
                t.forward(&mut z);
                let mut ws = z.clone();
                spectrum_scalar(&mut ws, &sq0.tw);
                let mut y = ws.clone();
                t.inverse(&mut y);
                let mut wi = vec![0i64; 2 * len];
                let wr = round_scalar(&y, n_out, scale, &mut wi);
                // A random spectrum (not from digits) and outputs near ties and near the size guard.
                let zr: Vec<Complex64> = (0..len)
                    .map(|_| Complex64::new((rng.next() as i64 >> 11) as f64, (rng.next() as i64 >> 13) as f64))
                    .collect();
                let mut wsr = zr.clone();
                spectrum_scalar(&mut wsr, &sq0.tw);
                let yr: Vec<Complex64> = (0..len)
                    .map(|i| {
                        let v = (rng.next() >> 15) as f64 / scale;
                        let f = [0.5, -0.5, 0.25, 0.49999, 2.0f64.powi(49) - 1.0, -(2.0f64.powi(49))][i % 6];
                        Complex64::new((v + f) * if i % 3 == 0 { -1.0 } else { 1.0 }, f / scale)
                    })
                    .collect();
                for &lv in &levels {
                    let mut got = vec![garbage; len];
                    simd::load(lv, &xl, nd, b, &mut got);
                    assert!(same_c(&got, &want), "load {lv:?}: {what}");
                    let mut gs = z.clone();
                    simd::spectrum(lv, &mut gs, &sq0.tw);
                    assert!(same_c(&gs, &ws), "spectrum {lv:?}: {what}");
                    let mut gsr = zr.clone();
                    simd::spectrum(lv, &mut gsr, &sq0.tw);
                    assert!(same_c(&gsr, &wsr), "spectrum (random) {lv:?}: {what}");
                    for n in [n_out, 2 * len, 2, 6, 10] {
                        let mut wi2 = vec![0i64; 2 * len];
                        let wr2 = round_scalar(&y, n, scale, &mut wi2);
                        let mut gi = vec![-7i64; 2 * len];
                        let gr = simd::round(lv, &y, n, scale, &mut gi);
                        assert_eq!(gi[..n], wi2[..n], "round {lv:?} n {n}: {what}");
                        assert_eq!((gr.0.to_bits(), gr.1.to_bits()), (wr2.0.to_bits(), wr2.1.to_bits()), "round checks {lv:?}: {what}");
                        let mut wi3 = vec![0i64; 2 * len];
                        let wr3 = round_scalar(&yr, n, scale, &mut wi3);
                        let gr3 = simd::round(lv, &yr, n, scale, &mut gi);
                        assert_eq!(gi[..n], wi3[..n], "round (ties) {lv:?} n {n}: {what}");
                        assert_eq!((gr3.0.to_bits(), gr3.1.to_bits()), (wr3.0.to_bits(), wr3.1.to_bits()), "round (ties) checks {lv:?}: {what}");
                    }
                    let gr = simd::round(lv, &y, n_out, scale, &mut vec![0i64; 2 * len]);
                    assert_eq!((gr.0.to_bits(), gr.1.to_bits()), (wr.0.to_bits(), wr.1.to_bits()));
                    checked += 1;
                }
                let _ = &wi;
            }
        }
        println!("{checked} input sets checked against the scalar passes");
        if is_x86_feature_detected!("avx2") {
            assert!(checked > 0, "AVX2 present but no vector level tested");
        }
    }

    #[test]
    fn fftsq_layout_for_capacity() {
        for w in LAYOUTS.windows(2) {
            assert!(w[0].len < w[1].len, "lengths must increase: {:?}", w);
        }
        for l in LAYOUTS {
            let (len, b) = (l.len as u64, l.digit_bits as u64);
            let cap = l.capacity_bits();
            assert!(2 * len * b >= 2 * cap + 2 * b, "{l:?}");
            assert!(2 * len * b < 2 * (cap + 1) + 2 * b, "{l:?}: capacity not the largest");
            assert_eq!(layout_for(cap), Some(*l), "full-size input of {l:?}");
        }
        let top = LAYOUTS.last().unwrap().capacity_bits();
        assert_eq!(layout_for(top + 1), None);
        for bits in (1..=top).step_by(997).chain([1, 2, 63, 64, 65, 33_300, 250_000]) {
            let got = layout_for(bits).unwrap();
            assert!(got.capacity_bits() >= bits);
            for l in LAYOUTS.iter().filter(|l| l.len < got.len) {
                assert!(l.capacity_bits() < bits, "{bits} bits: {l:?} fits but {got:?} chosen");
            }
        }
    }

    /// Measures the largest error per length and digit size (sets the layout table).
    /// `cargo test -p kt-core --release measure_layouts -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn fftsq_measure_layouts() {
        // Largest error over 1,000 random full-size inputs for one layout and seed.
        fn largest(l: Layout, seed: u64) -> f64 {
            let mut rng = Rng(seed);
            let mut sq = FftSquarer::with_layout(l, Box::new(RustFft::new(l.len))).unwrap();
            let bits = l.capacity_bits();
            let mut out = Integer::new();
            let mut emax = 0.0f64;
            for _ in 0..1000 {
                let x = rng.full(bits);
                emax = emax.max(sq.square(&x, &mut out));
                if emax >= 0.25 {
                    break;
                }
            }
            emax
        }
        for len in table_lengths() {
            let mut line = format!("len {len:6}:");
            let mut best = 0;
            for b in 16..=26u32 {
                let l = Layout { len, digit_bits: b };
                let (e1, e2) = (largest(l, seed_for(l)), largest(l, check_seed(l)));
                line += &format!(" b{b}={e1:.4}/{e2:.4}");
                if e1 < 0.1 && e2 < 0.1 {
                    best = b;
                } else {
                    line += &format!(" -> chosen b {best}");
                    break;
                }
            }
            println!("{line}");
        }
    }

    /// Median of 1,000 squarings against GMP.
    /// `cargo test -p kt-core --release fftsq_timing -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn fftsq_timing() {
        let mut rng = Rng(77);
        for digits in [1_000u64, 3_000, 10_000, 30_000, 70_000] {
            let bits = (digits as f64 * std::f64::consts::LOG2_10).ceil() as u64;
            let mut sq = FftSquarer::new(bits).unwrap();
            let x = rng.full(bits);
            let mut out = Integer::new();
            let mut tf = Vec::with_capacity(1000);
            let mut tg = Vec::with_capacity(1000);
            for _ in 0..50 {
                sq.square(&x, &mut out);
                out.assign(x.square_ref());
            }
            for _ in 0..1000 {
                let t = Instant::now();
                sq.square(&x, &mut out);
                tf.push(t.elapsed().as_secs_f64());
                let t = Instant::now();
                out.assign(x.square_ref());
                tg.push(t.elapsed().as_secs_f64());
            }
            tf.sort_by(|a, b| a.partial_cmp(b).unwrap());
            tg.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let (f, g) = (tf[500] * 1e6, tg[500] * 1e6);
            println!(
                "{digits:6} digits ({bits} bits) layout {:?}: fftsq {f:8.2} us, GMP {g:8.2} us, ratio {:.2}",
                sq.layout(),
                g / f
            );
        }
    }

    /// T47: a level set for a thread is the level in use there until its guard is dropped, the level before it
    /// then returns, and other threads keep the process's level.
    #[test]
    fn thread_level_holds_for_its_thread_and_guard() {
        let before = simd_in_use();
        {
            let _outer = ThreadLevel::set(Simd::Scalar).unwrap();
            assert_eq!(simd_in_use(), Simd::Scalar);
            assert_eq!(std::thread::spawn(simd_in_use).join().unwrap(), simd_chosen());
            for level in simd::available() {
                let _inner = ThreadLevel::set(level).unwrap();
                assert_eq!(simd_in_use(), level);
            }
            assert_eq!(simd_in_use(), Simd::Scalar);
        }
        assert_eq!(simd_in_use(), before);
        let other = std::thread::spawn(|| {
            ThreadLevel::set_for_good(Simd::Scalar).unwrap();
            simd_in_use()
        });
        assert_eq!(other.join().unwrap(), Simd::Scalar);
        assert_eq!(simd_in_use(), before);
        for level in [Simd::Avx2, Simd::Avx512] {
            if !simd::available().contains(&level) {
                assert!(ThreadLevel::set(level).is_err() && ThreadLevel::set_for_good(level).is_err());
            }
        }
        assert_eq!((simd_name(Simd::Avx512), simd_name(Simd::Avx2), simd_name(Simd::Scalar)), ("avx512".into(), "avx2".into(), "scalar".into()));
    }
}

