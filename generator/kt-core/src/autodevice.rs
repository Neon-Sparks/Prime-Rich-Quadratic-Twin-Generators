//! `--device auto` for the kinds of the base, sparse and spiral families (0.8.0): the choice between the graphics
//! card and the processor by a short measured comparison, as a pure function of the rates and the hunt's work.
//!
//! The rule (the author's): prefer the card, and take the processor only where the card cannot run the hunt or the
//! processor is measurably faster for it. The card's rate is its short trial on the hunt's largest numbers (whole
//! tests where one fits, else an estimate from part of a test); the processor's is its tests per second with the
//! hunt's threads, measured by running one whole test on each of the hunt's threads at once (rate = threads / the
//! wall time to the last finish, [`on_threads`]), since a processor with fewer cores than threads, or arithmetic
//! bound by memory, makes fewer than threads times the tests of one thread. Where one test would take too long for
//! that ([`skip_on_threads`]) the rate is scaled from one thread (threads / the single-thread time, the time the cost
//! rule's V is made of) and the choice says so (`cpu_rate_source`). Where one test is above
//! [`WHOLE_TEST_BUDGET_SECONDS`] the single-thread time is an estimate from part of a test ([`time_part`]) and the run
//! on all the threads is of parts of tests too ([`parts_on_threads`]): measured with every thread loaded, bounded. The card is taken when its rate is at least `1 − CARD_MARGIN` of the processor's, so a tie or a small difference goes
//! to the card. A hunt whose whole work ahead takes the processor less than [`TINY_SECONDS`] runs on the processor
//! without a card trial, since the card's start-up (its kernels, its check, its trial) would cost more than it could
//! save. The choice changes the time of a hunt only: the finds, certificates and counts are those of the processor's
//! hunt whatever is chosen.

use serde::{Deserialize, Serialize};

/// The share of the processor's rate the card may fall short of and still be taken (the author's preference for
/// the card where the two are close).
pub const CARD_MARGIN: f64 = 0.10;

/// Below this many seconds of the processor's work ahead a hunt runs on the processor without a card trial.
pub const TINY_SECONDS: f64 = 10.0;

/// The `card_rate_source` of a card's rate from whole tests.
pub const MEASURED: &str = "measured";

/// The `card_rate_source` of a card's rate estimated from part of a test (a whole test does not fit in the trial).
pub const PART_OF_A_TEST: &str = "estimated from part of a test";

/// The `cpu_rate_source` of a processor rate measured with one whole test on each of the hunt's threads at once.
pub const ON_THREADS: &str = "measured on the hunt's threads";

/// The `cpu_rate_source` of a processor rate measured on all the hunt's threads at once from parts of tests (where
/// one test is above [`WHOLE_TEST_BUDGET_SECONDS`]: [`parts_on_threads`]).
pub const ON_THREADS_PART: &str = "measured on the hunt's threads, estimated from part of a test";

/// The `cpu_rate_source` of a processor rate scaled from one thread (threads / the single-thread time).
pub const SCALED: &str = "scaled from one thread";

/// The longest single-thread run, in seconds, that is run on all the hunt's threads to measure the processor.
pub const ON_THREADS_MAX_SECONDS: f64 = 30.0;

/// The largest share of the hunt's predicted time on the processor that one run may take and still be run on all
/// the hunt's threads to measure the processor.
pub const ON_THREADS_SHARE: f64 = 0.05;

/// The processor's rate for the comparison: `scaled`, the threads over the single-thread time (what the tiny rule
/// uses); `on_threads`, the tests per second measured on all the hunt's threads at once where that was run; and
/// `note`, why it was not run.
/// `estimated`: the single-thread time the scaled figure is made of was estimated from part of a test.
#[derive(Clone, Debug, PartialEq)]
pub struct CpuRate {
    pub scaled: f64,
    pub on_threads: Option<f64>,
    pub note: Option<String>,
    pub estimated: bool,
}

impl CpuRate {
    /// A rate measured on the hunt's threads (also the scaled figure).
    pub fn measured(r: f64) -> CpuRate {
        CpuRate { scaled: r, on_threads: Some(r), note: None, estimated: false }
    }

    /// The rate compared with the card's: the measured one where there is one, else the scaled one.
    pub fn rate(&self) -> f64 {
        self.good_on_threads().unwrap_or(self.scaled)
    }

    /// The rate measured on the threads where it is a rate (above 0 and finite).
    fn good_on_threads(&self) -> Option<f64> {
        self.on_threads.filter(|r| *r > 0.0 && r.is_finite())
    }

    /// The `cpu_rate_source` of [`CpuRate::rate`].
    pub fn source(&self) -> &'static str {
        if self.good_on_threads().is_some() {
            if self.estimated {
                ON_THREADS_PART
            } else {
                ON_THREADS
            }
        } else if self.estimated {
            SCALED_PART
        } else {
            SCALED
        }
    }
}

/// Why the processor is not measured on all the hunt's threads at once, or None: one run (`run_seconds` on one
/// thread) longer than [`ON_THREADS_MAX_SECONDS`], or than [`ON_THREADS_SHARE`] of the hunt's predicted time on the
/// processor (its work ahead at the `scaled` rate, or its time cap).
pub fn skip_on_threads(run_seconds: f64, scaled: f64, work: Work) -> Option<String> {
    if run_seconds > ON_THREADS_MAX_SECONDS {
        return Some(format!(
            "one test takes {run_seconds:.1} s on one thread, longer than {ON_THREADS_MAX_SECONDS:.0} s, so the processor was not run on all the hunt's threads"
        ));
    }
    let r = Some(scaled).filter(|r| *r > 0.0 && r.is_finite());
    let by_tests = work.tests.zip(r).map(|(n, r)| n as f64 / r);
    let predicted = [by_tests, work.seconds].into_iter().flatten().min_by(f64::total_cmp)?;
    (run_seconds > ON_THREADS_SHARE * predicted).then(|| {
        format!(
            "one test takes {run_seconds:.1} s on one thread, more than {:.0}% of the hunt's predicted {predicted:.1} s, so the processor was not run on all the hunt's threads",
            ON_THREADS_SHARE * 100.0
        )
    })
}

/// The processor's rate for the comparison with `threads` threads: `run_seconds`, the single-thread time of one run
/// of `tests_per_run` tests; `run`, which runs one on every thread at once and gives the tests per second. With one
/// thread the two are the same and nothing more is run; a hunt that is tiny by the scaled figure ([`tiny`]) runs
/// nothing more either (it takes the processor without a trial); where [`skip_on_threads`] says so, or the run gives
/// no rate, the scaled rate with the reason. Where this thread's last processor timing was an estimate from part of
/// a test ([`take_estimated`]: `run_seconds` is then an estimate, above [`WHOLE_TEST_BUDGET_SECONDS`]), `run` is
/// still made, and the families' runs are then parts of tests on every thread at once ([`parts_on_threads`]), bounded
/// like [`time_part`]; so the rules of [`skip_on_threads`], which weigh whole tests, do not apply, and the rate is
/// said to be measured on the threads and estimated from part of a test ([`ON_THREADS_PART`]).
pub fn measure_cpu(run_seconds: f64, tests_per_run: f64, threads: usize, work: Work, run: &mut dyn FnMut() -> f64) -> CpuRate {
    let estimated = take_estimated();
    let scaled = threads.max(1) as f64 * tests_per_run / run_seconds.max(1e-9);
    let rate = |on_threads: Option<f64>, note: Option<String>| CpuRate { scaled, on_threads, note, estimated };
    if threads <= 1 {
        return rate(Some(scaled), None);
    }
    if tiny(Some(scaled), work).is_some() {
        return rate(None, None);
    }
    if !estimated {
        if let Some(why) = skip_on_threads(run_seconds, scaled, work) {
            return rate(None, Some(why));
        }
    }
    let r = run();
    if r > 0.0 && r.is_finite() {
        rate(Some(r), None)
    } else {
        rate(None, Some(format!("the run on all the hunt's threads gave no rate ({r})")))
    }
}

/// The single-thread timing of a hunt's first tests stops after a test longer than this, in seconds (the median of
/// fewer tests is taken).
pub const TIMING_CAP_SECONDS: f64 = 30.0;

/// Whole tests are timed on the processor only where one is predicted to take at most this many seconds on one
/// thread; above it the time of a test is estimated from part of one ([`time_part`]), so that the timing at the
/// start of a hunt, of `kt estimate` and of `--device auto` takes seconds at any size (a whole test takes hours at a
/// million digits). The prediction is that same estimate, so below the budget nothing changes but its few steps.
pub const WHOLE_TEST_BUDGET_SECONDS: f64 = 2.0;

#[cfg(test)]
thread_local! {
    static BUDGET_FOR_TEST: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
}

/// The budget the choice between whole tests and an estimate uses: [`WHOLE_TEST_BUDGET_SECONDS`], or in the crate's
/// own tests a budget set on the calling thread ([`set_budget_for_test`]) so a small hunt takes the estimate.
pub fn whole_test_budget() -> f64 {
    #[cfg(test)]
    if let Some(b) = BUDGET_FOR_TEST.with(|c| c.get()) {
        return b;
    }
    WHOLE_TEST_BUDGET_SECONDS
}

/// Sets (Some) or clears (None) the budget of [`whole_test_budget`] on this thread, for tests.
#[cfg(test)]
pub fn set_budget_for_test(budget: Option<f64>) {
    BUDGET_FOR_TEST.with(|c| c.set(budget));
}

/// The part of a test timed: at least this many steps …
pub const PART_MIN_STEPS: u64 = 16;
/// … and at least this many seconds …
pub const PART_SECONDS: f64 = 0.25;
/// … stopping after this many seconds whatever the steps (at least one is timed): the bound at any size.
pub const PART_MAX_SECONDS: f64 = 2.0;

/// The `cpu_rate_source` of a processor rate scaled from one thread where the single-thread time was estimated
/// from part of a test.
pub const SCALED_PART: &str = "scaled from one thread, estimated from part of a test";

/// A test's time estimated from part of it: `seconds` for the whole test, from `steps_timed` of its about
/// `steps_whole` steps (`what` names them: squarings, cubings, exponent bits).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Estimate {
    pub seconds: f64,
    pub steps_timed: u64,
    pub steps_whole: f64,
    pub what: &'static str,
}

impl Estimate {
    /// "estimated from part of a test: 52 of about 1000123 squarings timed".
    pub fn words(&self) -> String {
        format!("{PART_OF_A_TEST}: {} of about {:.0} {} timed", self.steps_timed, self.steps_whole, self.what)
    }
}

/// The time of `whole_steps` steps of a test from the time of some of them: `step` makes one step of the test's own
/// arithmetic at the number's size (its operands full-size, as in the test, so that every step costs the same). One
/// step is made first and not counted (it sizes the operands); then steps are timed until at least
/// [`PART_MIN_STEPS`] and [`PART_SECONDS`], or until [`PART_MAX_SECONDS`], or until as many as the whole test has.
/// Where the steps show, after a tenth of [`PART_SECONDS`], that the whole test is well inside
/// [`WHOLE_TEST_BUDGET_SECONDS`] it stops there (the caller then times whole tests), so that small sizes pay at most
/// some milliseconds for it; not inside [`parts_on_threads`], where every thread times its full part so that the
/// threads load the processor together.
pub fn time_part(whole_steps: f64, what: &'static str, step: &mut dyn FnMut()) -> Estimate {
    let whole_steps = whole_steps.max(1.0);
    let early = !in_parts_run();
    step();
    let t = std::time::Instant::now();
    let mut k = 0u64;
    loop {
        step();
        k += 1;
        let e = t.elapsed().as_secs_f64();
        let projected = e / k as f64 * whole_steps;
        let small = early && projected <= WHOLE_TEST_BUDGET_SECONDS / 2.0 && e >= PART_SECONDS / 10.0;
        let enough = k >= PART_MIN_STEPS && (e >= PART_SECONDS || small);
        if enough || e >= PART_MAX_SECONDS || k as f64 >= whole_steps {
            return Estimate { seconds: projected, steps_timed: k, steps_whole: whole_steps, what };
        }
    }
}

thread_local! {
    /// Set on the threads of [`parts_on_threads`] while they run their part.
    static IN_PARTS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether this thread runs a part for [`parts_on_threads`] (no early stop: the threads load the processor together).
pub fn in_parts_run() -> bool {
    IN_PARTS.with(|c| c.get())
}

/// The processor's tests per second on `threads` threads loaded at once, from parts of tests: thread i runs
/// `part(i)`, which times a part of a test as [`time_part`] does (so a few seconds at most at any size) and gives
/// that thread's estimated seconds per whole test; the threads start together (a barrier) and the rate is the sum
/// over the threads of 1 / those seconds. This is what [`on_threads`] measures with whole tests, where a whole test
/// is above [`WHOLE_TEST_BUDGET_SECONDS`]: each thread's arithmetic slowed as much as the others' load slows it (a
/// processor with fewer cores than threads, memory traffic). NaN (no rate) where a thread failed or gave no time.
pub fn parts_on_threads(threads: usize, part: &(dyn Fn(usize) -> f64 + Sync)) -> f64 {
    let n = threads.max(1);
    let start = std::sync::Barrier::new(n);
    let seconds: Option<Vec<f64>> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..n)
            .map(|i| {
                let start = &start;
                s.spawn(move || {
                    IN_PARTS.with(|c| c.set(true));
                    start.wait();
                    part(i)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().ok()).collect()
    });
    match seconds {
        Some(v) if v.iter().all(|s| *s > 0.0 && s.is_finite()) => v.iter().map(|s| 1.0 / s).sum(),
        _ => f64::NAN,
    }
}

/// The processor's single-thread times of a hunt's first tests: whole tests timed (`samples`), or where one is
/// predicted to take longer than [`WHOLE_TEST_BUDGET_SECONDS`] an estimate from part of one (`samples` then empty).
#[derive(Clone, Debug, PartialEq)]
pub struct TestTimes {
    pub samples: Vec<f64>,
    pub estimate: Option<Estimate>,
}

impl TestTimes {
    /// Whole tests timed.
    pub fn whole(samples: Vec<f64>) -> TestTimes {
        TestTimes { samples, estimate: None }
    }

    /// The seconds of a test: the estimate, or the median of the samples (0 with none).
    pub fn seconds(&self) -> f64 {
        match self.estimate {
            Some(e) => e.seconds,
            None if self.samples.is_empty() => 0.0,
            None => crate::search::median(&self.samples),
        }
    }

    /// The times as the functions that give a list give them: the samples, or the estimate alone.
    pub fn list(&self) -> Vec<f64> {
        match self.estimate {
            Some(e) => vec![e.seconds],
            None => self.samples.clone(),
        }
    }

    /// How the time was found, for the `t_test` line: "median of [..]" or the estimate's words.
    pub fn words(&self) -> String {
        match &self.estimate {
            Some(e) => e.words(),
            None => format!("median of {:?}", self.samples),
        }
    }

    /// The `rate_source` of a rate made from these times: "measured" for whole tests, else [`PART_OF_A_TEST`].
    pub fn source(&self) -> &'static str {
        if self.estimate.is_some() {
            PART_OF_A_TEST
        } else {
            "measured"
        }
    }
}

/// A rate in tests per second for the printed lines: three decimals, or four significant figures in scientific form
/// below 0.01, where three decimals would print 0.000 at record sizes.
pub fn rate_text(x: f64) -> String {
    if x.is_finite() && x != 0.0 && x.abs() < 0.01 {
        format!("{x:.3e}")
    } else {
        format!("{x:.3}")
    }
}

thread_local! {
    /// Whether the last processor timing of this thread ([`time_bounded`] and the families' own) was an estimate:
    /// read and cleared by [`measure_cpu`], so that the rate `--device auto` and `kt estimate` compare says so
    /// without a change to their callers.
    static LAST_ESTIMATED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Notes whether this thread's last processor timing was an estimate (see [`take_estimated`]).
pub fn note_estimated(estimated: bool) {
    LAST_ESTIMATED.with(|c| c.set(estimated));
}

/// Whether this thread's last processor timing was an estimate; cleared.
pub fn take_estimated() -> bool {
    LAST_ESTIMATED.with(|c| c.replace(false))
}

/// Whole tests of `items` timed by [`time_each`] where the estimate of the first ([`time_part`] through `estimate`)
/// is within [`WHOLE_TEST_BUDGET_SECONDS`], else that estimate alone; noted for [`measure_cpu`].
pub fn time_bounded<T>(items: &[T], estimate: &dyn Fn(&T) -> Estimate, test: &dyn Fn(&T)) -> TestTimes {
    let out = match items.first().map(estimate) {
        Some(e) if e.seconds > whole_test_budget() => TestTimes { samples: Vec::new(), estimate: Some(e) },
        _ => TestTimes::whole(time_each(items, test)),
    };
    note_estimated(out.estimate.is_some());
    out
}

/// The seconds of `test` on each of `items` in turn on this thread, stopping after one longer than
/// [`TIMING_CAP_SECONDS`].
pub fn time_each<T>(items: &[T], test: &dyn Fn(&T)) -> Vec<f64> {
    let mut out = Vec::new();
    for x in items {
        let t = std::time::Instant::now();
        test(x);
        let s = t.elapsed().as_secs_f64();
        out.push(s);
        if s > TIMING_CAP_SECONDS {
            break;
        }
    }
    out
}

/// The tests per second of `threads` threads started at once, thread i making `one(i)` tests: their sum over the wall
/// time from the start to the last finish; NaN (no rate) where a thread failed.
pub fn on_threads(threads: usize, one: &(dyn Fn(usize) -> u64 + Sync)) -> f64 {
    let t = std::time::Instant::now();
    let made: Option<u64> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..threads.max(1)).map(|i| s.spawn(move || one(i))).collect();
        hs.into_iter().map(|h| h.join().ok()).sum()
    });
    made.map_or(f64::NAN, |m| m as f64 / t.elapsed().as_secs_f64().max(1e-9))
}

/// The work ahead of a hunt, by one rule for `kt hunt` and `kt estimate`: at most `per_find` × the target of `finds`,
/// `max_tests`, and `window_end` (the window's candidates, where the hunt stops at the end of its window); `seconds`
/// its time cap. The tests are unknown where none of them bounds them.
pub fn work_ahead(finds: Option<u64>, per_find: Option<f64>, max_tests: Option<u64>, window_end: Option<u64>, seconds: Option<f64>) -> Work {
    let mut most: Option<u64> = max_tests;
    let mut cap = |t: u64| most = Some(most.map_or(t, |m| m.min(t)));
    if let (Some(f), Some(p)) = (finds, per_find.filter(|p| p.is_finite() && *p >= 0.0)) {
        cap((f as f64 * p).ceil().min(u64::MAX as f64) as u64);
    }
    if let Some(n) = window_end {
        cap(n);
    }
    Work { tests: most, seconds }
}

/// What is known of the card for the comparison.
#[derive(Clone, Debug, PartialEq)]
pub enum CardOffer {
    /// The card cannot run this hunt, for the reason given: no card found, the card takes none of the hunt's
    /// numbers, or it failed its check at the hunt's size.
    Unavailable(String),
    /// Not measured: the hunt was found too small for a trial first.
    Untried,
    /// The card's trial: its name, its tests per second, and whether whole tests were timed (else an estimate from
    /// part of a test).
    Measured { name: String, tests_per_second: f64, whole: bool },
}

/// The work ahead of a hunt, as far as it is known: its first-member tests at most (the window, `--max-tests`, a
/// target of finds) and its time cap in seconds.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Work {
    pub tests: Option<u64>,
    pub seconds: Option<f64>,
}

/// What `--device auto` chose and why: kept in the session (`device_choice`) and in the record of the tag it made.
/// `device` is "gpu" or "cpu"; the rates are tests per second (the card's in its trial, the processor's with the
/// hunt's threads), each absent where it was not measured; `card_rate_source` is [`MEASURED`] or
/// [`PART_OF_A_TEST`]; `cpu_rate_source` [`ON_THREADS`], [`SCALED`] or, where the single-thread time was estimated
/// from part of a test, [`SCALED_PART`]. A resumed tag says what its record kept (`kept`, true) instead of measuring again.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DeviceChoice {
    pub asked: String,
    pub device: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub card_tests_per_second: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpu_tests_per_second: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub card_rate_source: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpu_rate_source: Option<String>,
    #[serde(default)]
    pub kept: bool,
    pub why: String,
}

impl DeviceChoice {
    /// Whether the card was chosen.
    pub fn card(&self) -> bool {
        self.device == "gpu"
    }
}

/// Why a hunt is too small for a card trial (its processor work ahead below [`TINY_SECONDS`]), or None.
pub fn tiny(cpu_rate: Option<f64>, work: Work) -> Option<String> {
    let rate = cpu_rate.filter(|r| *r > 0.0 && r.is_finite());
    let by_tests = match (work.tests, rate) {
        (Some(n), Some(r)) => Some((n as f64 / r, format!("{n} tests at {} tests/s", rate_text(r)))),
        _ => None,
    };
    let by_time = work.seconds.map(|s| (s, format!("a time cap of {s:.1} s")));
    let (secs, what) = [by_tests, by_time].into_iter().flatten().min_by(|a, b| a.0.total_cmp(&b.0))?;
    (secs < TINY_SECONDS).then(|| {
        format!(
            "the hunt's work ahead is about {secs:.1} s on the processor ({what}), too little to try the graphics card \
             (its start-up and trial would cost more than it could save)"
        )
    })
}

/// The choice of `--device auto` from what is known of the card, the processor's tests per second with the hunt's
/// threads (None where it was not measured) and the work ahead. See the module notes.
pub fn decide(card: &CardOffer, cpu_rate: Option<&CpuRate>, work: Work) -> DeviceChoice {
    let cpu_rate = cpu_rate.filter(|c| c.rate() > 0.0 && c.rate().is_finite());
    let cpu = cpu_rate.map(CpuRate::rate);
    let cpu_source = cpu_rate.map(|c| c.source().to_string());
    // The tiny rule only decides whether to try the card at all: the scaled figure.
    let scaled = cpu_rate.map(|c| c.scaled);
    let note = cpu_rate.and_then(|c| c.note.clone()).map(|n| format!("; {n}")).unwrap_or_default();
    let on_cpu = |why: String, card_rate: Option<f64>, source: Option<&str>| DeviceChoice {
        asked: "auto".into(),
        device: "cpu".into(),
        name: None,
        card_tests_per_second: card_rate,
        cpu_tests_per_second: cpu,
        card_rate_source: source.map(String::from),
        cpu_rate_source: cpu_source.clone(),
        kept: false,
        why,
    };
    let (name, rate, whole) = match card {
        CardOffer::Unavailable(why) => return on_cpu(why.clone(), None, None),
        _ if tiny(scaled, work).is_some() => return on_cpu(tiny(scaled, work).unwrap_or_default(), None, None),
        CardOffer::Untried => return on_cpu("the graphics card was not tried".into(), None, None),
        CardOffer::Measured { name, tests_per_second, whole } => (name, *tests_per_second, *whole),
    };
    let source = if whole { MEASURED } else { PART_OF_A_TEST };
    if !(rate > 0.0 && rate.is_finite()) {
        return on_cpu(format!("the graphics card {name} gave no rate in its trial"), None, Some(source));
    }
    let card_words = format!("the card makes {} tests/s in its trial ({source})", rate_text(rate));
    let (take, why) = match cpu {
        None => (true, format!("{card_words}; the processor's rate was not measured")),
        Some(p) if rate >= p * (1.0 - CARD_MARGIN) => {
            let close = if rate < p { ", close enough to prefer the card" } else { "" };
            (true, format!("{card_words}, the processor {} with the hunt's threads ({}){close}{note}", rate_text(p), cpu_source.as_deref().unwrap_or(SCALED)))
        }
        Some(p) => (
            false,
            format!(
                "the processor makes {} tests/s with the hunt's threads ({}), the card {} in its trial ({source}){note}",
                rate_text(p),
                cpu_source.as_deref().unwrap_or(SCALED),
                rate_text(rate)
            ),
        ),
    };
    if !take {
        return on_cpu(why, Some(rate), Some(source));
    }
    DeviceChoice {
        asked: "auto".into(),
        device: "gpu".into(),
        name: Some(name.clone()),
        card_tests_per_second: Some(rate),
        cpu_tests_per_second: cpu,
        card_rate_source: Some(source.into()),
        cpu_rate_source: cpu_source,
        kept: false,
        why,
    }
}

/// A choice of `--device auto` as `kt hunt` makes it for a hunt of plenty of work, the card ("gmp-general", the
/// tests' device) measured at `card_rate` and the processor at `cpu_rate` tests per second (for the hunts' tests).
#[cfg(test)]
pub(crate) fn test_choice(card_rate: f64, cpu_rate: f64) -> DeviceChoice {
    let offer = CardOffer::Measured { name: "gmp-general".into(), tests_per_second: card_rate, whole: true };
    decide(&offer, Some(&CpuRate::measured(cpu_rate)), Work { tests: Some(1 << 20), seconds: None })
}

/// Test only: while the value lives, a thread waits; if it is not dropped within `seconds`, the thread says so and
/// stops the whole test process, so that a timing that is not bounded fails in seconds instead of running for
/// hours.
#[cfg(test)]
pub(crate) struct Watchdog(#[allow(dead_code)] std::sync::mpsc::Sender<()>);

#[cfg(test)]
pub(crate) fn watchdog(seconds: f64, what: &'static str) -> Watchdog {
    let (tx, rx) = std::sync::mpsc::channel::<()>();
    std::thread::spawn(move || {
        if let Err(std::sync::mpsc::RecvTimeoutError::Timeout) = rx.recv_timeout(std::time::Duration::from_secs_f64(seconds)) {
            eprintln!("watchdog: {what} ran past {seconds} s; the test process is stopped");
            std::process::abort();
        }
    });
    Watchdog(tx)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn measured(rate: f64, whole: bool) -> CardOffer {
        CardOffer::Measured { name: "card-x".into(), tests_per_second: rate, whole }
    }

    fn cr(r: f64) -> CpuRate {
        CpuRate::measured(r)
    }

    /// A hunt of plenty of work: 10,000 tests, no time cap.
    const BIG: Work = Work { tests: Some(10_000), seconds: None };

    #[test]
    fn card_faster_takes_the_card() {
        let c = decide(&measured(50.0, true), Some(&cr(20.0)), BIG);
        assert!(c.card(), "{c:?}");
        assert_eq!((c.asked.as_str(), c.name.as_deref()), ("auto", Some("card-x")));
        assert_eq!((c.card_tests_per_second, c.cpu_tests_per_second), (Some(50.0), Some(20.0)));
        assert_eq!(c.card_rate_source.as_deref(), Some(MEASURED));
        assert!(c.why.contains("50.000") && c.why.contains("20.000"), "{}", c.why);
        assert!(!c.kept);
    }

    #[test]
    fn processor_faster_takes_the_processor() {
        let c = decide(&measured(21.0, true), Some(&cr(721.0)), BIG);
        assert!(!c.card(), "{c:?}");
        assert_eq!(c.name, None);
        assert_eq!((c.card_tests_per_second, c.cpu_tests_per_second), (Some(21.0), Some(721.0)));
        assert!(c.why.contains("721.000") && c.why.contains("21.000"), "{}", c.why);
    }

    /// A tie, and the card short of the processor by less than the margin: the card. Past the margin: the processor.
    #[test]
    fn tie_or_close_takes_the_card() {
        assert!(decide(&measured(30.0, true), Some(&cr(30.0)), BIG).card());
        let close = 100.0 * (1.0 - CARD_MARGIN) + 0.5;
        assert!(decide(&measured(close, true), Some(&cr(100.0)), BIG).card());
        let short = 100.0 * (1.0 - CARD_MARGIN) - 0.5;
        assert!(!decide(&measured(short, true), Some(&cr(100.0)), BIG).card());
    }

    #[test]
    fn no_card_takes_the_processor_with_the_reason() {
        let c = decide(&CardOffer::Unavailable("no graphics card found".into()), None, BIG);
        assert!(!c.card());
        assert_eq!(c.why, "no graphics card found");
        assert_eq!((c.card_tests_per_second, c.card_rate_source.as_deref()), (None, None));
    }

    #[test]
    fn card_takes_nothing_takes_the_processor_with_the_reason() {
        let why = "the graphics card's general engine takes numbers up to 1000 bits; this hunt's reach 2000 bits";
        let c = decide(&CardOffer::Unavailable(why.into()), Some(&cr(5.0)), BIG);
        assert!(!c.card());
        assert_eq!((c.why.as_str(), c.cpu_tests_per_second), (why, Some(5.0)));
    }

    /// A rate estimated from part of a test still decides, and the choice says it was estimated.
    #[test]
    fn estimated_rate_still_decides_and_says_so() {
        let c = decide(&measured(4.0, false), Some(&cr(2.0)), BIG);
        assert!(c.card());
        assert_eq!(c.card_rate_source.as_deref(), Some(PART_OF_A_TEST));
        assert!(c.why.contains(PART_OF_A_TEST), "{}", c.why);
        let c = decide(&measured(1.0, false), Some(&cr(2.0)), BIG);
        assert!(!c.card() && c.why.contains(PART_OF_A_TEST), "{}", c.why);
    }

    /// A tiny hunt: found before any trial, and the processor whatever the card would make; said in words.
    #[test]
    fn tiny_hunt_takes_the_processor_without_a_trial() {
        let small = Work { tests: Some(40), seconds: None };
        let why = tiny(Some(100.0), small).expect("40 tests at 100 tests/s is tiny");
        assert!(why.contains("too little") && why.contains("40 tests"), "{why}");
        let c = decide(&CardOffer::Untried, Some(&cr(100.0)), small);
        assert!(!c.card());
        assert_eq!(c.why, why);
        assert!(!decide(&measured(1e6, true), Some(&cr(100.0)), small).card(), "tiny even where the card would be faster");
        // A short time cap makes a hunt tiny as well; a big one does not.
        assert!(tiny(Some(1.0), Work { tests: None, seconds: Some(5.0) }).is_some());
        assert!(tiny(Some(1.0), Work { tests: Some(1_000_000), seconds: Some(3600.0) }).is_none());
        assert!(tiny(Some(1.0), BIG).is_none());
        // Nothing known of the work: not tiny.
        assert!(tiny(Some(1.0), Work::default()).is_none() && tiny(None, Work { tests: Some(3), seconds: None }).is_none());
    }

    /// Where the processor was not measured, a card that passed its trial is taken.
    #[test]
    fn processor_not_measured_takes_the_card() {
        let c = decide(&measured(3.0, true), None, BIG);
        assert!(c.card() && c.cpu_tests_per_second.is_none(), "{c:?}");
    }

    /// The choice round-trips through JSON; an empty object of an older writer with only the required fields loads.
    #[test]
    fn choice_serializes() {
        let c = decide(&measured(50.0, true), Some(&cr(20.0)), BIG);
        let back: DeviceChoice = serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap();
        assert_eq!(back, c);
        let min: DeviceChoice = serde_json::from_str(r#"{"asked":"auto","device":"cpu","why":"x"}"#).unwrap();
        assert!(!min.kept && min.name.is_none());
    }

    /// The comparison takes the processor's rate measured on the hunt's threads where there is one, and names its
    /// source; the scaled figure would have taken the processor here.
    #[test]
    fn measured_rate_on_threads_decides() {
        let cpu = CpuRate { scaled: 100.0, on_threads: Some(50.0), note: None, estimated: false };
        assert_eq!((cpu.rate(), cpu.source()), (50.0, ON_THREADS));
        let c = decide(&measured(60.0, true), Some(&cpu), BIG);
        assert!(c.card(), "{c:?}");
        assert_eq!((c.cpu_tests_per_second, c.cpu_rate_source.as_deref()), (Some(50.0), Some(ON_THREADS)));
        assert!(c.why.contains(ON_THREADS), "{}", c.why);
        // The scaled figure alone (60 against 100) takes the processor, and says it was scaled and why.
        let only = CpuRate { scaled: 100.0, on_threads: None, note: Some("one test takes 40.0 s".into()), estimated: false };
        let c = decide(&measured(60.0, true), Some(&only), BIG);
        assert!(!c.card() && c.cpu_rate_source.as_deref() == Some(SCALED), "{c:?}");
        assert!(c.why.contains(SCALED) && c.why.contains("one test takes 40.0 s"), "{}", c.why);
        // The tiny rule weighs the scaled figure: 400 tests at 100/s is 4 s, though 50/s would make it 8.
        let small = Work { tests: Some(400), seconds: None };
        let both = CpuRate { scaled: 100.0, on_threads: Some(50.0), note: None, estimated: false };
        assert!(!decide(&measured(1e6, true), Some(&both), small).card());
        assert!(decide(&CardOffer::Untried, Some(&both), small).why.contains("4.0 s"));
    }

    /// The measurement on all the threads: run where one test is short, skipped (the scaled rate, with the reason)
    /// where it is long or a large share of the hunt, and not needed with one thread.
    #[test]
    fn processor_on_threads_or_scaled() {
        let mut runs = 0;
        let mut run = || {
            runs += 1;
            7.0
        };
        let big = Work { tests: Some(100_000), seconds: None };
        let c = measure_cpu(0.5, 1.0, 12, big, &mut run);
        assert_eq!((c.scaled, c.on_threads, c.note.as_deref(), c.source()), (24.0, Some(7.0), None, ON_THREADS));
        // One test over 30 s: skipped.
        let c = measure_cpu(40.0, 1.0, 12, big, &mut run);
        assert_eq!((c.on_threads, c.source(), c.rate()), (None, SCALED, 12.0 / 40.0));
        assert!(c.note.as_deref().unwrap().contains("40.0 s"), "{c:?}");
        // One test of 2 s where the hunt's predicted time is 10 s (60 tests at 12 / 2 = 6 tests/s): more than the
        // share, skipped.
        let c = measure_cpu(2.0, 1.0, 12, Work { tests: Some(60), seconds: None }, &mut run);
        assert!(c.on_threads.is_none() && c.note.as_deref().unwrap().contains("predicted"), "{c:?}");
        // One thread: the same figure, counted as measured on the hunt's thread, nothing more run.
        let c = measure_cpu(0.5, 1.0, 1, big, &mut run);
        assert_eq!((c.on_threads, c.source()), (Some(2.0), ON_THREADS));
        assert_eq!(runs, 1, "run once in all: only the first call measures on the threads");
        // A time cap counts as the hunt's time too; nothing known of the work: not skipped.
        assert!(skip_on_threads(2.0, 6.0, Work { tests: None, seconds: Some(20.0) }).is_some());
        assert!(skip_on_threads(2.0, 6.0, Work { tests: None, seconds: Some(3600.0) }).is_none());
        assert!(skip_on_threads(2.0, 6.0, Work::default()).is_none());
        // A run of a group of tests (the checked batch test): tests_per_run counts them.
        assert_eq!(measure_cpu(1.0, 8.0, 2, big, &mut || 3.0).scaled, 16.0);
    }

    /// A tiny hunt (by the scaled figure) runs nothing on the threads: the run is not made at all.
    #[test]
    fn tiny_hunt_runs_nothing_more() {
        let mut runs = 0;
        // 10,000 tests at 1,200 tests/s: about 8 s, tiny; one test (0.01 s) is far under 5% of it, so only the tiny
        // rule keeps the run from being made.
        let small = Work { tests: Some(10_000), seconds: None };
        assert!(skip_on_threads(0.01, 1200.0, small).is_none());
        let c = measure_cpu(0.01, 1.0, 12, small, &mut || {
            runs += 1;
            1.0
        });
        assert_eq!(runs, 0, "{c:?}");
        assert_eq!((c.scaled, c.on_threads), (1200.0, None));
        assert!(tiny(Some(c.scaled), small).is_some());
    }

    /// A run on the threads that gives no rate (0, NaN: a thread failed) falls back to the scaled figure, said so;
    /// it never leaves the processor unmeasured.
    #[test]
    fn bad_rate_on_threads_falls_back_to_scaled() {
        let big = Work { tests: Some(100_000), seconds: None };
        for bad in [0.0, f64::NAN, -1.0, f64::INFINITY] {
            let c = measure_cpu(0.5, 1.0, 12, big, &mut || bad);
            assert_eq!((c.rate(), c.source()), (24.0, SCALED), "{bad}: {c:?}");
            assert!(c.note.as_deref().is_some_and(|n| n.contains("gave no rate")), "{bad}: {c:?}");
            let d = decide(&measured(10.0, true), Some(&c), big);
            assert!(!d.card() && d.cpu_tests_per_second == Some(24.0), "{bad}: {d:?}");
        }
        // A CpuRate built with a bad figure on the threads also compares the scaled one.
        let c = CpuRate { scaled: 24.0, on_threads: Some(f64::NAN), note: None, estimated: false };
        assert_eq!((c.rate(), c.source()), (24.0, SCALED));
        // A thread that panics: no rate.
        let r = on_threads(2, &|i| if i == 1 { panic!("test: one thread fails") } else { 1 });
        assert!(!(r > 0.0 && r.is_finite()), "{r}");
    }

    /// The hunt's work rule, shared by `kt hunt` and `kt estimate`: the target of finds times the tests per find,
    /// `--max-tests`, the window where the hunt stops at its end, the time cap; unknown where nothing bounds it.
    #[test]
    fn work_ahead_rule() {
        assert_eq!(work_ahead(Some(2), Some(30.0), None, None, None), Work { tests: Some(60), seconds: None });
        assert_eq!(work_ahead(Some(2), Some(30.0), None, Some(50), None).tests, Some(50));
        assert_eq!(work_ahead(None, Some(30.0), None, None, None).tests, None);
        assert_eq!(work_ahead(Some(2), None, None, None, None).tests, None, "no tests per find: the target does not bound it");
        assert_eq!(work_ahead(None, None, Some(7), Some(50), Some(5.0)), Work { tests: Some(7), seconds: Some(5.0) });
        assert_eq!(work_ahead(Some(1), Some(f64::NAN), None, None, None).tests, None);
    }

    /// A processor time estimated from part of a test: the processor is still measured on all the hunt's threads
    /// (the run is then parts of tests, bounded: no 30 s or share rule applies), that rate is the one compared and
    /// its source says both; a run that gives no rate falls back to the scaled figure, said to be estimated; the mark
    /// is read once.
    #[test]
    fn estimated_time_measures_on_the_threads_from_parts() {
        const BOTH: &str = "measured on the hunt's threads, estimated from part of a test";
        let big = Work { tests: Some(100_000), seconds: None };
        let mut runs = 0;
        note_estimated(true);
        // One test estimated at 5000 s: far past the 30 s rule, which applies to whole tests only.
        let c = measure_cpu(5000.0, 1.0, 12, big, &mut || {
            runs += 1;
            0.0015
        });
        assert_eq!((runs, c.source(), c.on_threads, c.rate()), (1, BOTH, Some(0.0015), 0.0015), "{c:?}");
        let d = decide(&measured(0.002, true), Some(&c), big);
        assert_eq!((d.cpu_tests_per_second, d.cpu_rate_source.as_deref()), (Some(0.0015), Some(BOTH)));
        assert!(d.why.contains(BOTH), "{}", d.why);
        // No rate from the threads: the scaled figure, said to be estimated, with the reason.
        note_estimated(true);
        let c = measure_cpu(5000.0, 1.0, 12, big, &mut || f64::NAN);
        assert_eq!((c.source(), c.rate()), (SCALED_PART, 12.0 / 5000.0), "{c:?}");
        assert!(c.note.as_deref().is_some_and(|n| n.contains("gave no rate")), "{c:?}");
        // Read once: the next measurement is of whole tests as before.
        let c = measure_cpu(0.5, 1.0, 12, big, &mut || 7.0);
        assert_eq!((c.source(), c.estimated), (ON_THREADS, false));
        // One thread: the single-thread estimate is the hunt's thread's; said to be estimated.
        note_estimated(true);
        assert_eq!(measure_cpu(5.0, 1.0, 1, big, &mut || 1.0).source(), BOTH);
    }

    /// Whole tests where the estimate is within the budget (as before), the estimate alone above it, said so.
    #[test]
    fn whole_tests_within_the_budget_else_the_estimate() {
        let est = |s: f64| move |_: &u32| Estimate { seconds: s, steps_timed: 10, steps_whole: 100.0, what: "squarings" };
        let tests = std::cell::Cell::new(0);
        let small = time_bounded(&[1u32, 2, 3], &est(0.5), &|_| tests.set(tests.get() + 1));
        assert_eq!((tests.get(), small.estimate, small.samples.len()), (3, None, 3));
        assert!(small.words().starts_with("median of") && !take_estimated());
        let big = time_bounded(&[1u32, 2, 3], &est(100.0), &|_| tests.set(tests.get() + 1));
        assert_eq!(tests.get(), 3, "no whole test above the budget");
        assert_eq!((big.seconds(), big.list(), big.samples.len()), (100.0, vec![100.0], 0));
        assert_eq!(big.words(), "estimated from part of a test: 10 of about 100 squarings timed");
        assert!(take_estimated() && !take_estimated());
    }

    /// The part is bounded by its time whatever one step costs, and scaled by the steps.
    #[test]
    fn part_is_bounded_and_scaled() {
        let t = std::time::Instant::now();
        let e = time_part(1e9, "steps", &mut || std::thread::sleep(std::time::Duration::from_millis(200)));
        let secs = t.elapsed().as_secs_f64();
        assert!(secs < PART_MAX_SECONDS + 1.5, "{secs}");
        let r = e.seconds / (0.2 * 1e9);
        assert!((0.9..1.5).contains(&r), "{e:?}");
        // A test of few steps: no more steps than it has.
        assert!(time_part(5.0, "steps", &mut || {}).steps_timed <= 5);
    }

    /// The threads run at once: two threads sleeping 200 ms each make about 2 / 0.2 tests per second, not 2 / 0.4.
    #[test]
    fn threads_run_at_once() {
        let r = on_threads(2, &|_| {
            std::thread::sleep(std::time::Duration::from_millis(200));
            1
        });
        assert!(r > 7.0 && r <= 10.5, "{r}");
    }
}
