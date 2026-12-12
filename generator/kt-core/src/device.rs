//! Where the checked Fermat tests of a hunt run: a device behind one interface. The processor ([`CpuDevice`])
//! runs [`fermat_batch`] on the hunt's threads; a graphics card (crate `kt-gpu`) runs the same test of a batch
//! side by side. The hunt asks the device for the verdicts of a batch and does the rest (the LLR and Proth tests
//! of a probable prime, the proofs, the record) itself, so the record does not depend on the device.

use crate::family::{Form, Result};
use crate::fftsq::Simd;
use crate::proof::{fermat_batch, fermat_batch_plus, ArithStats, FermatResult};
use rayon::prelude::*;
use rug::integer::Order;
use rug::Integer;
use serde::{Deserialize, Serialize};
use std::any::Any;
use std::sync::Arc;
use std::time::Duration;

/// A device that runs checked Fermat tests to base 3 of the −1 sides of a list of forms (and, where it says so, of
/// the +1 sides).
pub trait FermatDevice: Send + Sync {
    /// "cpu", or the card's name as its driver gives it.
    fn name(&self) -> String;
    /// Whether this device can test the form (size inside its table, K inside its range).
    fn accepts(&self, form: &Form) -> bool;
    /// Checked Fermat tests of the −1 sides, one answer per form, in order. All forms have one m (the
    /// processor takes several, a card refuses them). An empty list gives an empty answer.
    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>>;
    /// Whether the device also runs the checked test of the +1 sides ([`FermatDevice::fermat_plus`]), which a kind
    /// whose first member is K·2^m + 1 needs (kind `proth`). Default: no.
    fn takes_plus(&self) -> bool {
        false
    }
    /// Checked Fermat tests to base 3 of the +1 sides K·2^m + 1, as [`FermatDevice::fermat`] runs those of the −1
    /// sides. Default: an error (the device's arithmetic serves K·2^m − 1 only).
    fn fermat_plus(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        let _ = forms;
        Err(format!("device {} tests K*2^m-1 only", self.name()))
    }
    /// The same test in three stages that may overlap between batches, where the device has them (a card);
    /// None for the processor, which the hunt asks once per batch.
    fn staged(&self) -> Option<&dyn StagedDevice> {
        None
    }
    /// The same for the +1 sides: the test of [`FermatDevice::fermat_plus`] in three stages, where the device has
    /// them. Default: None.
    fn staged_plus(&self) -> Option<&dyn StagedDevice> {
        None
    }
    /// The device's checked Fermat test of the base family's members ([`BaseDevice`]), where it has one (a card made
    /// for a hunt of `gfermat`, `cyclo-plus`, `cyclo-minus` or `cyclo`). Default: None.
    fn base(&self) -> Option<&dyn BaseDevice> {
        None
    }
    /// The device's general engine ([`GeneralDevice`]) for the sparse and spiral kinds, where it has one (a card made
    /// for a hunt of one of those kinds). Default: None.
    fn general(&self) -> Option<&dyn GeneralDevice> {
        None
    }
}

/// A device that makes the checked powers of the sparse and spiral kinds for a list of plain numbers N (each odd,
/// from 3 on), under the Gerbicz–Li check, a number whose check fails or whose arithmetic is flagged already
/// answered with GMP: Fermat's test to base 3 (the spiral kinds), a^((N−1)/2) (roof, gm-norm) and a^((N−1)/3)
/// (em-norm), each number with its own base a. The hunt chooses the bases, makes the proofs and the records.
pub trait GeneralDevice: Send + Sync {
    /// The card's name.
    fn general_name(&self) -> String;
    /// Whether the device takes a number of `bits` bits with base a (inside its proved bound).
    fn takes(&self, bits: u64, a: u64) -> bool;
    /// Numbers the device wants per call at `bits` bits.
    fn batch(&self, bits: u64) -> usize;
    /// Per N whether 3^(N−1) ≡ 1 (mod N), and the counts.
    fn fermat3(&self, ns: &[Integer]) -> Result<Vec<(bool, ArithStats)>>;
    /// Per (N, a) whether a^((N−1)/2) ≡ −1 (mod N), and the counts.
    fn half_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(bool, ArithStats)>>;
    /// Per (N, a) the residue c = a^((N−1)/3) mod N (3 dividing N − 1), and the counts.
    fn third_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(Integer, ArithStats)>>;
}

/// The failed calls of a general device in one session of a sparse or spiral hunt after which the rest of that
/// session runs on the processor (each failed call's numbers are tested on the processor in any case).
pub const CARD_ERRORS: usize = 3;

/// What a sparse or spiral hunt says of its general device's failed calls in a batch, `count` being the session's
/// failed calls so far (updated): per call a warning `card_error` with the error's text, and once the count reaches
/// [`CARD_ERRORS`] one warning `card_off` that the rest of the session runs on the processor.
pub fn card_error_notes(name: &str, errors: &[String], count: &mut usize) -> Vec<(&'static str, String)> {
    let mut notes = Vec::new();
    for e in errors {
        *count += 1;
        notes.push((
            "card_error",
            format!("the graphics card {name} failed a batch ({e}); its numbers were tested on the processor and the hunt goes on"),
        ));
        if *count == CARD_ERRORS {
            notes.push((
                "card_off",
                format!("the graphics card {name} failed {CARD_ERRORS} times in this session, so the rest of this session runs on the processor"),
            ));
        }
    }
    notes
}

/// Whether the device made and decided a test (its check ran and passed, nothing flagged), from its counts: a test
/// it did not decide was answered with GMP on the processor.
pub fn decided_on_device(st: &ArithStats) -> bool {
    st.gerbicz_checks > 0 && st.gerbicz_failures == 0 && st.fft_fallbacks == 0
}

/// A general device for the tests: GMP on the processor behind [`GeneralDevice`], with hooks — numbers above
/// `max_bits` refused, an error or a short answer on chosen calls (counted from 0), a wrong "prime" for chosen N
/// (Fermat test or half power; a given cube root of one for the third power), right answers with a failed check or
/// flagged, and c = 1 (a cubic residue) for one base of the third power. Each answer counts as one check made on
/// the device.
#[cfg(test)]
pub(crate) mod gmp_general {
    use super::*;
    use std::collections::HashSet;
    use std::sync::Mutex;

    #[derive(Default)]
    pub struct GmpGeneral {
        pub max_bits: Option<u64>,
        pub fail_calls: HashSet<usize>,
        /// Calls (counted from 0) that answer one number fewer than asked.
        pub short_calls: HashSet<usize>,
        pub wrong_prime: HashSet<String>,
        /// N (or "*") whose answer, right, comes with a failed check (as a card's lane tested again with GMP).
        pub failed_check: HashSet<String>,
        /// N (or "*") whose answer, right, comes flagged (a digit of the transform out of bounds, tested again).
        pub flagged: HashSet<String>,
        /// A c with c² + c + 1 ≡ 0 (mod N) answered for N (a wrong "prime" of the third power).
        pub roots: std::collections::HashMap<String, Integer>,
        pub one_for_base: Option<u64>,
        pub batch: usize,
        pub calls: Mutex<usize>,
        /// Numbers asked, over every call.
        pub asked: Mutex<usize>,
    }

    /// The fields of a sparse or spiral hunt record that may differ between a hunt with `--device gpu` and one on the
    /// processor (as the user guide lists them): the times, the device's counts (one Gerbicz check per power on the
    /// card against one per segment on the processor; failed checks, flagged digits and the largest error of the
    /// transform on the card), the device the hunt was made on, and per session its batch, path, device and the
    /// card's two counts.
    pub const TIMES: [&str; 6] = ["sieve_seconds", "t_test", "t_test_samples", "t_test_estimated", "test_seconds", "total_seconds"];
    pub const DEVICE_FIELDS: [&str; 6] = ["gerbicz_checks", "gerbicz_failures", "fft_fallbacks", "max_fft_error", "device", "device_choice"];
    pub const SESSION_FIELDS: [&str; 8] = ["started_utc", "seconds", "batch", "simd", "device", "card_tests", "card_to_processor", "device_choice"];

    /// A record as JSON without the fields that may differ ([`DEVICE_FIELDS`], [`TIMES`], every `seconds` and
    /// `thread_seconds_per_removed` inside it, and of each session [`SESSION_FIELDS`]); without the sessions when
    /// `sessions` is false (a hunt stopped and resumed has more of them).
    pub fn comparable(rec: &crate::search::HuntRecord, sessions: bool) -> serde_json::Value {
        fn strip(v: &mut serde_json::Value) {
            match v {
                serde_json::Value::Object(m) => {
                    m.remove("seconds");
                    m.remove("thread_seconds_per_removed");
                    m.values_mut().for_each(strip);
                }
                serde_json::Value::Array(a) => a.iter_mut().for_each(strip),
                _ => {}
            }
        }
        let mut v = serde_json::to_value(rec).unwrap();
        let m = v.as_object_mut().unwrap();
        for k in TIMES.iter().chain(&DEVICE_FIELDS) {
            m.remove(*k);
        }
        if sessions {
            for s in m["sessions"].as_array_mut().unwrap() {
                for k in SESSION_FIELDS {
                    s.as_object_mut().unwrap().remove(k);
                }
            }
        } else {
            m.remove("sessions");
        }
        strip(&mut v);
        v
    }

    impl GmpGeneral {
        pub fn new(batch: usize) -> Self {
            GmpGeneral { batch, ..Default::default() }
        }
        /// One call of `count` numbers: an error if it is listed, else how many answers to give.
        fn call(&self, count: usize) -> Result<usize> {
            let mut c = self.calls.lock().unwrap();
            let me = *c;
            *c += 1;
            *self.asked.lock().unwrap() += count;
            if self.fail_calls.contains(&me) {
                return Err(format!("an injected error of the device in call {me}"));
            }
            Ok(if self.short_calls.contains(&me) { count.saturating_sub(1) } else { count })
        }
        fn listed(set: &HashSet<String>, n: &Integer) -> bool {
            set.contains("*") || set.contains(&n.to_string())
        }
        /// Whether N is answered "prime" wrongly: N listed, or "*" listed (every N).
        fn wrong(&self, n: &Integer) -> bool {
            Self::listed(&self.wrong_prime, n)
        }
        fn st(&self, n: &Integer) -> ArithStats {
            ArithStats {
                gerbicz_checks: 1,
                gerbicz_failures: u64::from(Self::listed(&self.failed_check, n)),
                fft_fallbacks: u64::from(Self::listed(&self.flagged, n)),
                ..ArithStats::default()
            }
        }
    }

    impl FermatDevice for GmpGeneral {
        fn name(&self) -> String {
            "gmp-general".into()
        }
        fn accepts(&self, _form: &Form) -> bool {
            false
        }
        fn fermat(&self, _forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
            Err("gmp-general: not for K*2^m-1".into())
        }
        fn general(&self) -> Option<&dyn GeneralDevice> {
            Some(self)
        }
    }

    impl GeneralDevice for GmpGeneral {
        fn general_name(&self) -> String {
            "gmp-general".into()
        }
        fn takes(&self, bits: u64, a: u64) -> bool {
            (2..1 << 32).contains(&a) && self.max_bits.is_none_or(|m| bits <= m)
        }
        fn batch(&self, _bits: u64) -> usize {
            self.batch.max(1)
        }
        fn fermat3(&self, ns: &[Integer]) -> Result<Vec<(bool, ArithStats)>> {
            let give = self.call(ns.len())?;
            Ok(ns
                .iter()
                .take(give)
                .map(|n| {
                    let prp = Integer::from(3).pow_mod(&Integer::from(n - 1u32), n).unwrap() == 1u32;
                    (prp || self.wrong(n), self.st(n))
                })
                .collect())
        }
        fn half_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(bool, ArithStats)>> {
            let give = self.call(jobs.len())?;
            Ok(jobs
                .iter()
                .take(give)
                .map(|(n, a)| {
                    let r = Integer::from(*a).pow_mod(&(Integer::from(n - 1u32) >> 1u32), n).unwrap();
                    (r == Integer::from(n - 1u32) || self.wrong(n), self.st(n))
                })
                .collect())
        }
        fn third_power(&self, jobs: &[(Integer, u64)]) -> Result<Vec<(Integer, ArithStats)>> {
            let give = self.call(jobs.len())?;
            Ok(jobs
                .iter()
                .take(give)
                .map(|(n, a)| {
                    // A wrong "prime": a c with c² + c + 1 ≡ 0 given for a composite N (from its factors, by the
                    // test). `one_for_base` answers c = 1, a cubic residue, for that base, so that the hunt must go
                    // on to the next base.
                    if let Some(c) = self.roots.get(&n.to_string()) {
                        return (c.clone(), self.st(n));
                    }
                    if self.one_for_base == Some(*a) {
                        return (Integer::from(1), self.st(n));
                    }
                    (Integer::from(*a).pow_mod(&(Integer::from(n - 1u32) / 3u32), n).unwrap(), self.st(n))
                })
                .collect())
        }
    }
}

/// A device that runs the checked Fermat test to base 3 of b^(2^n) + 1, Φ_(3·2^n)(b) or b^(2^n) − b^(2^(n−1)) − 1
/// ([`crate::vsq::base`]'s test, [`crate::vsq::base::fermat_with`], with its check and its fallback to GMP) for a list
/// of b at one n.
pub trait BaseDevice: Send + Sync {
    /// The card's name.
    fn base_name(&self) -> String;
    /// Whether the device takes this member, b and n (inside its proved bound).
    fn takes(&self, member: crate::kind::base::BaseMember, b: u64, n: u32) -> bool;
    /// Numbers the device wants per call at level n.
    fn batch(&self, member: crate::kind::base::BaseMember, n: u32) -> usize;
    /// The checked Fermat test of each b (every one taken by [`BaseDevice::takes`]): per b whether 3^(N−1) ≡ 1, and
    /// the counts, as [`crate::vsq::base::fermat_checked`] gives them.
    fn fermat(&self, member: crate::kind::base::BaseMember, bs: &[u64], n: u32) -> Result<Vec<(bool, ArithStats)>>;
}

/// The same checked test as [`FermatDevice::fermat`], in three stages that may overlap between batches: while the
/// device runs batch i, the processor prepares batch i + 1 and judges batch i − 1. `judge(run(prepare(forms)))`
/// gives what `fermat(forms)` gives.
pub trait StagedDevice: FermatDevice {
    /// Processor work before the device: start values. May run while another batch is on the device.
    fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>>;
    /// The device's own work for one prepared batch. One at a time.
    fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>>;
    /// Processor work after the device: checks, verdicts, retests. May run while the next batch is on the device.
    fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>>;
    /// The batch the device wants for this form (the hunt's batch on this device).
    fn batch(&self, form: &Form) -> usize;
    /// [`StagedDevice::run`] with saves in its middle (`mid`): at points where the batch's check has just passed for
    /// every number, when `mid.interval` has gone by since the batch began or was last saved, or when `mid.stop`
    /// says so, the state goes to `mid.save`; after a save asked for by `mid.stop` the device stops there and gives
    /// None. With `mid.resume` (a state [`StagedDevice::part_fits`] took for these forms) the batch goes on from
    /// that state. The default: no saves, the whole batch.
    fn run_saving(&self, prepared: Box<dyn Any + Send>, mid: &mut MidBatch) -> Result<Option<Box<dyn Any + Send>>> {
        let _ = mid;
        self.run(prepared).map(Some)
    }
    /// Whether a saved state can go on in this device's batch of these forms; why not, if it cannot.
    fn part_fits(&self, forms: &[Form], part: &Part) -> std::result::Result<(), String> {
        let _ = (forms, part);
        Err(format!("{} does not go on from a part batch", self.name()))
    }
}

/// The state of a batch stopped in its middle at a point where its check had just passed: the squarings done from
/// x_0 = 3^K (the same in every lane), the length of the check's blocks, and per number the device runs (in its
/// order) the residue x and the check's running product d, both reduced modulo N = K·2^m − 1, or with `plus`
/// modulo N = K·2^m + 1.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Part {
    pub squarings: u64,
    pub block: u32,
    pub lanes: Vec<(Integer, Integer)>,
    pub plus: bool,
}

/// What [`StagedDevice::run_saving`] is given: the least time between saves (zero: at every passed check), the
/// stop request, where a state goes, and the state to go on from.
pub struct MidBatch<'a> {
    pub interval: Duration,
    pub stop: &'a (dyn Fn() -> bool + Sync),
    pub save: &'a mut dyn FnMut(&Part) -> Result<()>,
    pub resume: Option<Part>,
}

/// The file of a part batch, `<results>/<tag>.batch`: the hunt's tag, the batch's start position in the test order,
/// the wall seconds spent on the batch so far, its forms and the state ([`Part`]).
///
/// Binary, little-endian whatever the machine: magic "KTBATCH1" (numbers K·2^m − 1) or "KTBATCH+" (K·2^m + 1) |
/// tag (u32 length + bytes) | start u64 | seconds (f64 bits, u64) | forms u32, each K (u32 length + bytes, least
/// significant first) and m u32 | squarings u64 | block u32 | lanes u32, each x and d (u32 length + bytes, least
/// significant first) | FNV-1a 64 checksum of every byte before it. A file of K·2^m − 1 is as it was before the
/// second magic existed.
#[derive(Clone, Debug, PartialEq)]
pub struct PartFile {
    pub tag: String,
    pub start: u64,
    pub seconds: f64,
    pub forms: Vec<Form>,
    pub part: Part,
}

const PART_MAGIC: &[u8; 8] = b"KTBATCH1";
/// The magic of a part batch of numbers K·2^m + 1.
const PART_MAGIC_PLUS: &[u8; 8] = b"KTBATCH+";

impl PartFile {
    pub fn bytes(&self) -> Vec<u8> {
        let mut b: Vec<u8> = if self.part.plus { PART_MAGIC_PLUS } else { PART_MAGIC }.to_vec();
        let int = |b: &mut Vec<u8>, x: &Integer| {
            let d = x.to_digits::<u8>(Order::Lsf);
            b.extend((d.len() as u32).to_le_bytes());
            b.extend(d);
        };
        b.extend((self.tag.len() as u32).to_le_bytes());
        b.extend(self.tag.as_bytes());
        b.extend(self.start.to_le_bytes());
        b.extend(self.seconds.to_bits().to_le_bytes());
        b.extend((self.forms.len() as u32).to_le_bytes());
        for f in &self.forms {
            int(&mut b, &f.k);
            b.extend(f.m.to_le_bytes());
        }
        b.extend(self.part.squarings.to_le_bytes());
        b.extend(self.part.block.to_le_bytes());
        b.extend((self.part.lanes.len() as u32).to_le_bytes());
        for (x, d) in &self.part.lanes {
            int(&mut b, x);
            int(&mut b, d);
        }
        let mut h = crate::sieve::Fnv::new();
        h.feed(&b);
        b.extend(h.0.to_le_bytes());
        b
    }

    /// The file's contents, or why they are not a whole part batch of this format.
    pub fn from_bytes(b: &[u8]) -> std::result::Result<PartFile, String> {
        let plus = match b.get(..PART_MAGIC.len()) {
            Some(m) if b.len() >= PART_MAGIC.len() + 8 && m == PART_MAGIC => false,
            Some(m) if b.len() >= PART_MAGIC.len() + 8 && m == PART_MAGIC_PLUS => true,
            _ => return Err("it is not a part batch of this format".into()),
        };
        let (body, sum) = b.split_at(b.len() - 8);
        let mut h = crate::sieve::Fnv::new();
        h.feed(body);
        if h.0.to_le_bytes() != sum {
            return Err("its checksum does not match (damaged or cut short)".into());
        }
        Self::parse(&mut Reader(&body[PART_MAGIC.len()..]), plus).ok_or_else(|| "its contents do not parse".to_string())
    }

    fn parse(r: &mut Reader, plus: bool) -> Option<PartFile> {
        let n = r.u32()? as usize;
        let tag = String::from_utf8(r.take(n)?.to_vec()).ok()?;
        let start = r.u64()?;
        let seconds = f64::from_bits(r.u64()?);
        let forms = (0..r.u32()?).map(|_| Some(Form { k: r.int()?, m: r.u32()? })).collect::<Option<Vec<Form>>>()?;
        let (squarings, block) = (r.u64()?, r.u32()?);
        let lanes = (0..r.u32()?).map(|_| Some((r.int()?, r.int()?))).collect::<Option<Vec<_>>>()?;
        r.0.is_empty().then_some(PartFile { tag, start, seconds, forms, part: Part { squarings, block, lanes, plus } })
    }
}

/// The bytes of a [`PartFile`] still to read.
struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let (a, b) = (self.0.get(..n)?, self.0.get(n..)?);
        self.0 = b;
        Some(a)
    }
    fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.take(4)?.try_into().ok()?))
    }
    fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
    fn int(&mut self) -> Option<Integer> {
        let n = self.u32()? as usize;
        Some(Integer::from_digits(self.take(n)?, Order::Lsf))
    }
}

/// What a hunt knows of the device its tests run on (a card): its name, its batch, its arithmetic, its batch trial
/// (numbers per batch and the tests per second each made) and the tests per second taken from it, which is the test
/// time of the sieve's depth rule. Stored in the record of a tag the device made.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DeviceReport {
    pub name: String,
    pub batch: usize,
    pub arith: String,
    pub trial: Vec<(usize, f64)>,
    pub tests_per_second: f64,
}

/// The spec's rule for a device whose checks fail (a card): three numbers in a row whose check failed, or ten in a
/// hunt (the session on that device), stop the hunt with an error that says the device is not reliable. Each
/// failed number was tested again on the processor, so its verdict stands; the rule is about trusting the device
/// with the numbers still to come.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FailureRule {
    in_a_row: u32,
    total: u32,
}

impl FailureRule {
    /// Numbers in a row whose check failed that stop the hunt.
    pub const IN_A_ROW: u32 = 3;
    /// Numbers whose check failed in a hunt that stop it.
    pub const TOTAL: u32 = 10;

    pub fn new() -> Self {
        FailureRule::default()
    }

    /// Feeds one applied number's failed checks (in test order); an error naming `device` once the rule is met.
    pub fn feed(&mut self, failures: u64, device: &str) -> Result<()> {
        if failures == 0 {
            self.in_a_row = 0;
            return Ok(());
        }
        self.in_a_row += 1;
        self.total += 1;
        let why = if self.in_a_row >= Self::IN_A_ROW {
            format!("{} numbers in a row", self.in_a_row)
        } else if self.total >= Self::TOTAL {
            format!("{} numbers in this hunt", self.total)
        } else {
            return Ok(());
        };
        Err(format!(
            "device {device}: the check failed for {why} (each was tested again on the processor); the device is \
             not reliable, hunt stopped. The record keeps what was tested; resume on the processor or after a selftest"
        ))
    }
}

/// The processor: [`fermat_batch`] per group of the vector width, the groups spread over a thread pool whose
/// workers run at one vector level (the hunt's pool and level).
pub struct CpuDevice {
    pool: Arc<rayon::ThreadPool>,
    level: Simd,
}

impl CpuDevice {
    /// A pool of `threads` workers at `level`. Error if this CPU lacks the level.
    pub fn new(threads: usize, level: Simd) -> Result<Self> {
        Ok(CpuDevice::on_pool(Arc::new(crate::search::test_pool(threads, level)?), level))
    }

    /// The device on a pool already built (the hunt's), whose workers run at `level`.
    pub(crate) fn on_pool(pool: Arc<rayon::ThreadPool>, level: Simd) -> Self {
        CpuDevice { pool, level }
    }

    /// Forms per call of [`fermat_batch`]: the lanes of the vertical chain at this level (1 where it has none;
    /// the test then says so).
    fn width(&self) -> usize {
        crate::vsq::lanes(self.level).unwrap_or(1)
    }
}

impl FermatDevice for CpuDevice {
    fn name(&self) -> String {
        "cpu".into()
    }

    /// Every form of the Proth range with m ≥ 2: what the chain does not take is tested with GMP.
    fn accepts(&self, form: &Form) -> bool {
        form.check_proth_range().is_ok() && form.m >= 2
    }

    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        let w = self.width();
        let groups: Result<Vec<Vec<(FermatResult, ArithStats)>>> =
            self.pool.install(|| forms.par_chunks(w).map(fermat_batch).collect());
        Ok(groups?.into_iter().flatten().collect())
    }

    fn takes_plus(&self) -> bool {
        true
    }

    /// [`fermat_batch_plus`] per group of the vector width, as [`FermatDevice::fermat`].
    fn fermat_plus(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
        let w = self.width();
        let groups: Result<Vec<Vec<(FermatResult, ArithStats)>>> =
            self.pool.install(|| forms.par_chunks(w).map(fermat_batch_plus).collect());
        Ok(groups?.into_iter().flatten().collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::Integer;

    /// The level the tests run at: the best this CPU has.
    fn level() -> Simd {
        crate::fftsq::simd_detected()
    }

    /// 32 forms K·2^3300 − 1 (about 1,000 digits): two primes (found by a Fermat test to base 3 with the
    /// small factors up to 47 left out, and confirmed here) and 30 odd K after the first of them.
    fn forms() -> Vec<Form> {
        let primes = [549755814957u64, 549755816643];
        let mut ks: Vec<u64> = vec![primes[0], primes[1]];
        ks.extend((1..=30).map(|j| primes[0] + 2 * j));
        ks.iter().map(|&k| Form { k: Integer::from(k), m: 3300 }).collect()
    }

    #[test]
    fn cpu_device_gives_fermat_batchs_answers() {
        let fs = forms();
        for f in &fs[..2] {
            let n = (Integer::from(&f.k) << f.m) - 1u32;
            assert_ne!(n.is_probably_prime(20), rug::integer::IsPrime::No, "K = {} is a known prime", f.k);
        }
        let dev = CpuDevice::new(2, level()).unwrap();
        assert!(fs.iter().all(|f| dev.accepts(f)));
        let got = dev.fermat(&fs).unwrap();
        let want = {
            let _l = crate::fftsq::ThreadLevel::set(level()).unwrap();
            fermat_batch(&fs).unwrap()
        };
        assert_eq!(got.len(), fs.len());
        let verdicts = |r: &[(FermatResult, ArithStats)]| r.iter().map(|(f, _)| *f).collect::<Vec<_>>();
        assert_eq!(verdicts(&got), verdicts(&want));
        assert!(got[0].0.probable_prime && got[1].0.probable_prime);
        assert_eq!(got.iter().filter(|(f, _)| f.probable_prime).count(), 2, "the other 30 are composite");
        let checks = |r: &[(FermatResult, ArithStats)]| r.iter().map(|(_, s)| s.gerbicz_checks).collect::<Vec<_>>();
        assert_eq!(checks(&got), checks(&want));
    }

    /// Where this CPU or `KT_SIMD` gives no vector level (the level of the pool here: scalar), the vertical chain
    /// takes no form and every form is tested with GMP: the same verdicts as with the chain, no error. This is the
    /// card's fallback at a size or on a PC the chain does not take.
    #[test]
    fn cpu_device_without_lanes_answers_with_gmp() {
        let fs = forms();
        let dev = CpuDevice::new(2, Simd::Scalar).unwrap();
        let got = dev.fermat(&fs).unwrap();
        assert_eq!(got.len(), fs.len());
        for (f, (v, st)) in fs.iter().zip(&got) {
            let n = (Integer::from(&f.k) << f.m) - 1u32;
            let x = Integer::from(3u32).pow_mod(&(Integer::from(&n) + 1u32), &n).unwrap();
            assert_eq!(v.probable_prime, x == 9u32, "K = {}", f.k);
            assert_eq!((st.gerbicz_checks, st.fft_squarings), (0, 0), "no chain ran");
        }
        assert_eq!(got.iter().filter(|(f, _)| f.probable_prime).count(), 2);
        crate::fftsq::force_scalar(true);
        let direct = fermat_batch(&fs[..3]);
        crate::fftsq::force_scalar(false);
        assert_eq!(direct.unwrap().len(), 3);
    }

    #[test]
    fn cpu_device_empty_batch_is_empty() {
        let dev = CpuDevice::new(1, level()).unwrap();
        assert!(dev.fermat(&[]).unwrap().is_empty());
    }

    #[test]
    fn cpu_device_name_is_cpu() {
        assert_eq!(CpuDevice::new(1, level()).unwrap().name(), "cpu");
    }

    /// Card path 2: the processor has no staged form; the hunt asks it once per batch as before.
    #[test]
    fn staged_default_is_none() {
        assert!(CpuDevice::new(1, level()).unwrap().staged().is_none());
    }

    fn part_file() -> PartFile {
        let forms: Vec<Form> = forms().into_iter().take(3).collect();
        let lanes = forms.iter().map(|f| (Integer::from(&f.k) * 7u32, Integer::from(&f.k) << 200)).collect();
        PartFile { tag: "h".into(), start: 4096, seconds: 12.5, forms, part: Part { squarings: 3 + 2 * 50, block: 50, lanes, plus: false } }
    }

    /// A part batch of K·2^m + 1 carries its own magic and reads back with its sign; it differs from the file of
    /// K·2^m − 1 in the magic and the checksum alone.
    #[test]
    fn part_file_records_the_sign() {
        let minus = part_file();
        let plus = PartFile { part: Part { plus: true, ..minus.part.clone() }, ..minus.clone() };
        let (bm, bp) = (minus.bytes(), plus.bytes());
        assert_eq!(&bp[..8], b"KTBATCH+");
        assert_eq!(PartFile::from_bytes(&bp).unwrap(), plus);
        assert_eq!(bm.len(), bp.len());
        assert_eq!(&bm[8..bm.len() - 8], &bp[8..bp.len() - 8]);
    }

    /// The file of a part batch reads back as written; its numbers are little-endian whatever the machine (the
    /// start position 4096 is the bytes 00 10 00 00 00 00 00 00 after the magic and the tag).
    #[test]
    fn part_file_round_trip() {
        let f = part_file();
        let b = f.bytes();
        assert_eq!(&b[..8], b"KTBATCH1");
        assert_eq!(&b[8..13], &[1, 0, 0, 0, b'h']);
        assert_eq!(&b[13..21], &[0, 0x10, 0, 0, 0, 0, 0, 0]);
        assert_eq!(PartFile::from_bytes(&b).unwrap(), f);
    }

    /// A file with any one byte changed, cut short, or of another format is refused with the reason.
    #[test]
    fn part_file_refuses_damage() {
        let b = part_file().bytes();
        for i in 0..b.len() {
            let mut c = b.clone();
            c[i] ^= 0x20;
            let e = PartFile::from_bytes(&c).unwrap_err();
            assert!(e.contains("checksum") || e.contains("format"), "byte {i}: {e}");
        }
        assert!(PartFile::from_bytes(&b[..b.len() - 1]).unwrap_err().contains("checksum"));
        assert!(PartFile::from_bytes(&b[..10]).unwrap_err().contains("format"));
        let mut other = b.clone();
        other[7] = b'2';
        assert!(PartFile::from_bytes(&other).unwrap_err().contains("format"));
    }

    /// A staged device without saves in its middle (the default) runs the whole batch and continues no part.
    #[test]
    fn run_saving_default_runs_whole_batch() {
        let dev = slow::Slow::new(CpuDevice::new(1, level()).unwrap(), 4);
        let fs: Vec<Form> = forms().into_iter().take(4).collect();
        let mut saves = 0;
        let mut save = |_: &Part| {
            saves += 1;
            Ok(())
        };
        let mut mid = MidBatch { interval: Duration::ZERO, stop: &|| true, save: &mut save, resume: None };
        let ran = dev.run_saving(dev.prepare(&fs).unwrap(), &mut mid).unwrap().expect("the whole batch");
        assert_eq!(dev.judge(ran).unwrap().len(), 4);
        assert_eq!(saves, 0);
        assert!(dev.part_fits(&fs, &part_file().part).is_err());
    }
}

/// A test device for the hunt's stages (`search.rs`): the processor's verdicts in three stages (`prepare` keeps
/// the forms, `run` tests them on the processor, `judge` hands the answers back), with the start and end of every
/// stage recorded. Hooks: gates that hold a stage until the next batch's earlier stage has begun (so that a
/// pipeline shows its overlap without any fixed sleep), an error in `run` of one batch, a stop request raised when
/// `run` of one batch begins, and failed checks reported for chosen numbers (in the order they are judged).
#[cfg(test)]
pub(crate) mod slow {
    use super::*;
    use std::collections::HashSet;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Condvar, Mutex};
    use std::time::{Duration, Instant};

    /// The three stages.
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    pub enum Stage {
        Prepare,
        Run,
        Judge,
    }

    /// One stage of one batch (batches counted from 0 per stage, in the order the stage met them).
    #[derive(Clone, Copy, Debug)]
    pub struct Span {
        pub stage: Stage,
        pub batch: usize,
        pub start: Instant,
        pub end: Instant,
    }

    #[derive(Default)]
    struct State {
        spans: Vec<Span>,
        /// Batches each stage has begun.
        begun: [usize; 3],
        judged_numbers: usize,
    }

    pub struct Slow {
        pub inner: CpuDevice,
        pub batch: usize,
        /// With the number of batches the hunt will run: `run` of batch i waits until `prepare` of batch i + 1 has
        /// begun, `judge` of batch i until `run` of batch i + 1 has (for i + 1 below that number), at most `WAIT`.
        pub gate: Option<usize>,
        pub fail_run: Option<usize>,
        pub stop_at_run: Option<(usize, Arc<AtomicBool>)>,
        /// Numbers (counted from 0 in the order judged) whose check is reported failed.
        pub failed: HashSet<usize>,
        state: Mutex<State>,
        moved: Condvar,
    }

    /// The longest a gate waits: only a pipeline without overlap ever reaches it, and its test then fails.
    const WAIT: Duration = Duration::from_secs(20);

    fn ix(s: Stage) -> usize {
        match s {
            Stage::Prepare => 0,
            Stage::Run => 1,
            Stage::Judge => 2,
        }
    }

    impl Slow {
        pub fn new(inner: CpuDevice, batch: usize) -> Slow {
            Slow {
                inner,
                batch,
                gate: None,
                fail_run: None,
                stop_at_run: None,
                failed: HashSet::new(),
                state: Mutex::new(State::default()),
                moved: Condvar::new(),
            }
        }

        pub fn spans(&self) -> Vec<Span> {
            self.state.lock().unwrap().spans.clone()
        }

        /// Marks the start of a stage: its batch number.
        fn begin(&self, s: Stage) -> usize {
            let mut st = self.state.lock().unwrap();
            let b = st.begun[ix(s)];
            st.begun[ix(s)] += 1;
            self.moved.notify_all();
            b
        }

        fn end(&self, stage: Stage, batch: usize, start: Instant) {
            self.state.lock().unwrap().spans.push(Span { stage, batch, start, end: Instant::now() });
        }

        /// Waits (at most `WAIT`) until `other` has begun batch `batch + 1`, when that batch exists.
        fn wait_for(&self, other: Stage, batch: usize) {
            let Some(n) = self.gate else { return };
            if batch + 1 >= n {
                return;
            }
            let st = self.state.lock().unwrap();
            let _ = self.moved.wait_timeout_while(st, WAIT, |st| st.begun[ix(other)] < batch + 2);
        }
    }

    impl FermatDevice for Slow {
        fn name(&self) -> String {
            "slow".into()
        }
        fn accepts(&self, form: &Form) -> bool {
            self.inner.accepts(form)
        }
        fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>> {
            let p = self.prepare(forms)?;
            let r = self.run(p)?;
            self.judge(r)
        }
        fn staged(&self) -> Option<&dyn StagedDevice> {
            Some(self)
        }
    }

    impl StagedDevice for Slow {
        fn prepare(&self, forms: &[Form]) -> Result<Box<dyn Any + Send>> {
            let t = Instant::now();
            let b = self.begin(Stage::Prepare);
            self.end(Stage::Prepare, b, t);
            Ok(Box::new(forms.to_vec()))
        }

        fn run(&self, prepared: Box<dyn Any + Send>) -> Result<Box<dyn Any + Send>> {
            let t = Instant::now();
            let b = self.begin(Stage::Run);
            if let Some((at, stop)) = &self.stop_at_run {
                if *at == b {
                    stop.store(true, Ordering::SeqCst);
                }
            }
            let forms = prepared.downcast::<Vec<Form>>().map_err(|_| "slow: not a prepared batch".to_string())?;
            let r = if self.fail_run == Some(b) {
                Err(format!("slow: device error in run of batch {b}"))
            } else {
                self.inner.fermat(&forms)
            };
            self.wait_for(Stage::Prepare, b);
            self.end(Stage::Run, b, t);
            Ok(Box::new(r?))
        }

        fn judge(&self, ran: Box<dyn Any + Send>) -> Result<Vec<(FermatResult, ArithStats)>> {
            let t = Instant::now();
            let b = self.begin(Stage::Judge);
            let mut r =
                *ran.downcast::<Vec<(FermatResult, ArithStats)>>().map_err(|_| "slow: not a batch run".to_string())?;
            {
                let mut st = self.state.lock().unwrap();
                for (_, s) in r.iter_mut() {
                    if self.failed.contains(&st.judged_numbers) {
                        s.gerbicz_failures += 1;
                    }
                    st.judged_numbers += 1;
                }
            }
            self.wait_for(Stage::Run, b);
            self.end(Stage::Judge, b, t);
            Ok(r)
        }

        fn batch(&self, _form: &Form) -> usize {
            self.batch
        }
    }
}
