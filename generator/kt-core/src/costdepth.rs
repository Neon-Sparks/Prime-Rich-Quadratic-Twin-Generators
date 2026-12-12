//! The cost rule of `--depth auto` for the base, sparse and spiral families (`gfermat`, `cyclo-plus`,
//! `cyclo-minus`, `cyclo`, `roof`, `gm-norm`, `em-norm`, `gspiral`, `gspiral-mirror`, `gmult`, `espiral`); design and
//! what differs from it: `research/sieve_techniques.md` section 7.
//!
//! **The rule.** Sieve to 2^16, in two calls, and time the slice [2^15, 2^16) (it holds none of the first stage's
//! fixed work). Then, stage by stage, doubling the bound: predict the next stage's thread-seconds from that slice,
//! then from the last stage (in proportion to the primes in each, by the prime number theorem),
//! predict its removals from the kind's own model of the survivors (S(B) in proportion to the expected tests per find
//! after a sieve to B, which every family already has for its records; never from counts, which are too small in
//! windows of a few hundred), and run the stage only if the predicted cost per removed candidate is below the value
//! of a removal, V·f. V is the thread-seconds of one test of a survivor: on the processor the measured single-thread
//! time of the first member's test (plus the later members' tests, weighted by the chance they are reached); on a
//! card its wall seconds per test times the hunt's threads ([`card_value`]), the saving of a removal in the sieve's
//! unit of thread-seconds. The survivors are counted from the sieve's bits after each stage. f is the share of the survivors the hunt expects to test ([`Want`]): 1 for a whole range; less with a
//! target of finds, a cap on tests or a time cap. Also stop where the sieve's thread-seconds so far plus the next
//! stage would pass half the predicted thread-seconds of the tests (so a tiny window stops at 2^16), and at 2^62.
//! Where the model predicts no removal in the next stage (below the modulus of a factor law, where no prime can
//! divide) the stage is run while a later bound is predicted to remove some and the half rule allows it.
//!
//! **What it does not change.** An explicit `--depth B` is one stage to B, as before. A resumed hunt keeps the depth
//! of its record and does not sieve again; later windows are sieved to the first window's depth, under either
//! rule, so records written under the fixed rule of 0.7.0 resume and go on unchanged. The decision is a pure function
//! ([`decide`]) of the measured stage, the model and the value; the tests below inject the times.

use crate::family::Result;
use crate::search::{DepthRule, StageRec};
use crate::sieve::StageStats;

/// The first bound of the rule.
pub const COST_START: u64 = 1 << 16;
/// The deepest bound (the sieves' limit, [`crate::primes::SIEVE_LIMIT`]).
pub const COST_CAP: u64 = crate::primes::SIEVE_LIMIT;

/// The rule in words, for the record's `depth_rule` (followed by this run's value and share).
pub const COST_RULE: &str = "cost rule of the base, sparse and spiral families: sieve to 2^16, then stage by stage, \
doubling, while the predicted thread-seconds per removed candidate are below V x f (V the thread-seconds of a test, on \
a card its seconds per test times the threads; f the share of survivors the hunt will test) and the sieve stays within \
half the predicted time of the tests; bounds 2^16 to 2^62; every window sieved to the first window's depth";

/// The prefix of the fixed rule's text in records written before 0.8.0 (`fixed rule of the base family: ...`).
pub const OLD_RULE_PREFIX: &str = "fixed rule of the";

/// Whether a record's `depth_rule` is the fixed rule of 0.7.0 and before (its depth is kept as it is).
pub fn is_old_rule(depth_rule: &str) -> bool {
    depth_rule.starts_with(OLD_RULE_PREFIX)
}

/// V on a card: its wall seconds per test (1 / tests per second) times the hunt's threads. A removal saves one test,
/// 1 / rate of wall time; the sieve spreads a stage's thread-seconds over all the threads, so in the sieve's unit
/// that saving is threads / rate. (The processor is not idle while the card tests: it prepares and judges the
/// batches; but the sieve is done before the tests begin, so its wall time adds to the hunt's.)
pub fn card_value(tests_per_second: f64, threads: usize) -> f64 {
    threads.max(1) as f64 / tests_per_second
}

/// What the hunt expects to test: a target of finds, a cap on first-member tests, a time cap (each optional).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Want {
    pub finds: Option<u64>,
    pub tests: Option<u64>,
    pub seconds: Option<f64>,
}

/// The facts of a hunt the rule needs.
pub struct CostModel<'a> {
    /// V: thread-seconds of one test of a survivor.
    pub value: f64,
    pub threads: usize,
    pub want: Want,
    /// Expected tests per find after a sieve to B; the survivors are taken in proportion to it.
    pub tests_per_find: &'a dyn Fn(u64) -> f64,
}

impl CostModel<'_> {
    /// f = min(1, tests needed / survivors) for a sieve to `b` leaving `survivors`.
    pub fn share(&self, b: u64, survivors: f64) -> f64 {
        if survivors <= 0.0 {
            return 1.0;
        }
        let mut need = f64::INFINITY;
        if let Some(r) = self.want.finds {
            need = need.min(r as f64 * (self.tests_per_find)(b));
        }
        if let Some(t) = self.want.tests {
            need = need.min(t as f64);
        }
        if let Some(x) = self.want.seconds {
            if self.value > 0.0 {
                need = need.min(x * self.threads.max(1) as f64 / self.value);
            }
        }
        (need / survivors).min(1.0)
    }

    /// The rule's line for the record: V and what sets f.
    pub fn text(&self) -> String {
        let mut f = Vec::new();
        if let Some(r) = self.want.finds {
            f.push(format!("a target of {r} finds"));
        }
        if let Some(t) = self.want.tests {
            f.push(format!("a cap of {t} tests"));
        }
        if let Some(x) = self.want.seconds {
            f.push(format!("a time cap of {x} s"));
        }
        let f = if f.is_empty() { "f = 1 (every survivor)".to_string() } else { format!("f from {}", f.join(", ")) };
        format!("{COST_RULE}; this run: V = {:.6} thread-s per test, {f}", self.value)
    }
}

/// The primes in [lo, hi) by the prime number theorem (x / ln x · (1 + 1/ln x + 2/ln² x)); for a ratio of stages.
pub fn primes_between(lo: u64, hi: u64) -> f64 {
    let pi = |x: u64| -> f64 {
        if x < 3 {
            return 0.0;
        }
        let x = x as f64;
        let l = x.ln();
        x / l * (1.0 + 1.0 / l + 2.0 / (l * l))
    };
    (pi(hi) - pi(lo)).max(0.0)
}

/// What [`decide`] found for the next stage.
#[derive(Clone, Debug, PartialEq)]
pub struct Decision {
    /// The next bound, where the stage is to run; None where the sieve stops.
    pub next: Option<u64>,
    /// Predicted thread-seconds of the next stage and its removals.
    pub cost: f64,
    pub removed: f64,
    /// V·f: the thread-seconds a removal saves.
    pub worth: f64,
    /// Why, in words.
    pub why: &'static str,
}

impl Decision {
    /// The decision in one line for the hunt's output.
    pub fn line(&self) -> String {
        let what = match self.next {
            Some(b) => format!("next stage to {b}"),
            None => "the sieve stops here".into(),
        };
        format!(
            "cost rule: {what} (next stage predicted {:.3e} thread-s for {:.2} removals; a removal is worth {:.3e} \
             thread-s): {}",
            self.cost, self.removed, self.worth, self.why
        )
    }
}

/// The candidates of a card's group timed for a new tag where no batch trial gave a rate.
pub const CARD_TIMING: usize = 16;

/// The rule's decision after a stage [from, to) that took `thread_s` thread-seconds and left `survivors`, with
/// `spent` thread-seconds of sieving in all so far (this stage's included). Pure: no clock, no sieve.
pub fn decide(m: &CostModel, from: u64, to: u64, thread_s: f64, survivors: u64, spent: f64) -> Decision {
    let stop = |why, cost, removed, worth| Decision { next: None, cost, removed, worth, why };
    if to >= COST_CAP {
        return stop("the deepest bound, 2^62", 0.0, 0.0, 0.0);
    }
    if survivors == 0 {
        return stop("no survivors", 0.0, 0.0, 0.0);
    }
    let next = to.saturating_mul(2).min(COST_CAP);
    let s = survivors as f64;
    let (t_now, t_next) = ((m.tests_per_find)(to), (m.tests_per_find)(next));
    let left = if t_now > 0.0 { s * (t_next / t_now).min(1.0) } else { s };
    let removed = (s - left).max(0.0);
    let cost = thread_s * primes_between(to, next) / primes_between(from.max(3), to).max(1.0);
    let f = m.share(next, left);
    let worth = m.value * f;
    // The thread-seconds of the tests still ahead after the next stage.
    let tests = left * f * m.value;
    if spent + cost > 0.5 * tests {
        return stop("the sieve would pass half the predicted time of the tests", cost, removed, worth);
    }
    if removed <= 0.0 {
        // Below a factor law's modulus no prime divides: go on while a later bound removes some.
        let mut b = next;
        while b < COST_CAP {
            b = b.saturating_mul(2).min(COST_CAP);
            if (m.tests_per_find)(b) < t_next {
                return Decision { next: Some(next), cost, removed, worth, why: "no removal predicted here, some further on" };
            }
        }
        return stop("no removal predicted at any deeper bound", cost, removed, worth);
    }
    if cost / removed < worth {
        Decision { next: Some(next), cost, removed, worth, why: "a removal costs less than a test" }
    } else {
        stop("a removal would cost more than a test", cost, removed, worth)
    }
}

/// The bound where the cost rule's first stage is split: the rule predicts the next stage from the slice
/// [2^15, 2^16), which holds none of a first stage's fixed work (the small primes that clear most bits of a large
/// window; the spiral family's every class of every prime below 2^11), so that work does not inflate the prediction.
pub const COST_SLICE: u64 = COST_START / 2;

/// Sieve a fresh window by `rule`: a fixed depth in one stage; `auto` by the cost rule from [`COST_START`].
/// `stage(to)` sieves to `to` and returns its stats and the candidates still set after it (the bits of the sieve,
/// so every stage's survivors are those really left, after any clearing before the first stage); `log` sees each
/// stage (with the decision after it under the cost rule). Under the cost rule the first stage runs in two calls,
/// to [`COST_SLICE`] and to [`COST_START`], recorded as one stage; the prediction is made from the second call.
pub fn sieve_by_rule(
    rule: &DepthRule,
    m: &CostModel,
    stage: &mut dyn FnMut(u64) -> Result<(StageStats, u64)>,
    log: &mut dyn FnMut(&StageRec, Option<&Decision>),
) -> Result<Vec<StageRec>> {
    let mut out = Vec::new();
    match *rule {
        DepthRule::Fixed(b) => {
            let (st, left) = stage(b)?;
            let s = StageRec::of(&st, m.threads, left);
            log(&s, None);
            out.push(s);
        }
        DepthRule::Auto => {
            let threads = m.threads.max(1) as f64;
            let (head, _) = stage(COST_SLICE)?;
            let (slice, mut left) = stage(COST_START)?;
            let mut st = StageStats {
                from_p: head.from_p,
                to_p: slice.to_p,
                removed: head.removed + slice.removed,
                seconds: head.seconds + slice.seconds,
            };
            // The stage the next one is predicted from: [2^15, 2^16) first, then the whole last stage.
            let (mut from, mut thread_s) = (slice.from_p, slice.seconds * threads);
            let mut spent = 0.0;
            loop {
                let mut s = StageRec::of(&st, m.threads, left);
                spent += st.seconds * threads;
                s.value_factor = Some(m.share(st.to_p, left as f64));
                let d = decide(m, from, st.to_p, thread_s, left, spent);
                log(&s, Some(&d));
                out.push(s);
                let Some(n) = d.next else { break };
                (st, left) = stage(n)?;
                (from, thread_s) = (st.from_p, st.seconds * threads);
            }
        }
    }
    Ok(out)
}

/// Test aid: the survivors a record's stages show are the bits really set, stage after stage: each stage's count
/// is the last one's less its removals, and the last stage's is the record's `survivors` (the bits of the sieve).
#[cfg(test)]
pub(crate) fn assert_stage_survivors(rec: &crate::search::HuntRecord, what: &str) {
    let st = &rec.sieve_stages;
    assert!(!st.is_empty(), "{what}: no stage");
    assert!(st[0].survivors <= rec.candidates, "{what}: {} survivors of {} candidates", st[0].survivors, rec.candidates);
    for w in st.windows(2) {
        assert_eq!(w[0].survivors - w[1].removed, w[1].survivors, "{what}: stage to {} after {}", w[1].to_p, w[0].to_p);
    }
    assert_eq!(st.last().unwrap().survivors, rec.survivors, "{what}: the last stage against the bits of the sieve");
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sieve whose stage times and survivors are injected: `per_prime` thread-seconds per prime (every prime of
    /// the stage), survivors S(B) = s_at(B) rounded.
    fn fake(per_prime: f64, threads: usize, s_at: &dyn Fn(u64) -> f64) -> impl FnMut(u64) -> Result<(StageStats, u64)> + '_ {
        fake_with(per_prime, 0.0, threads, s_at)
    }

    /// As [`fake`], with `fixed` more thread-seconds in the first call (fixed work of the small primes).
    fn fake_with(per_prime: f64, fixed: f64, threads: usize, s_at: &dyn Fn(u64) -> f64) -> impl FnMut(u64) -> Result<(StageStats, u64)> + '_ {
        let mut depth = 3u64;
        move |to| {
            let from = depth;
            let removed = (s_at(from).round() - s_at(to).round()).max(0.0) as u64;
            let extra = if from == 3 { fixed } else { 0.0 };
            depth = to;
            let seconds = (per_prime * primes_between(from, to) + extra) / threads as f64;
            Ok((StageStats { from_p: from, to_p: to, removed, seconds }, s_at(to).round() as u64))
        }
    }

    fn depth_of(stages: &[StageRec]) -> u64 {
        stages.last().unwrap().to_p
    }

    /// The trial with 0.7.0 (cyclo-minus, n = 11, 400 b, card at 0.063 s per test, 12 threads): about 7.5e-6
    /// thread-seconds per prime, 44 survivors at 8.1e9 and S in proportion to 1/ln B. The rule stops near 2^22 to
    /// 2^23 (the fixed rule went to 8.1e9, about 2^33); a target of 1 find keeps f = 1 here (hundreds of tests per
    /// find against tens of survivors), so it stops at the same place.
    #[test]
    fn trial_one_stops_near_2_22() {
        let s_at = |b: u64| if b <= 3 { 400.0 } else { 44.0 * (8_136_790_481f64).ln() / (b.max(1 << 16) as f64).ln() };
        let tpf = |b: u64| 20_000.0 / (1.78 * (b as f64).ln());
        for want in [Want::default(), Want { finds: Some(1), ..Want::default() }] {
            let m = CostModel { value: card_value(1.0 / 0.063, 12), threads: 12, want, tests_per_find: &tpf };
            let st = sieve_by_rule(&DepthRule::Auto, &m, &mut fake(7.5e-6, 12, &s_at), &mut |_, _| {}).unwrap();
            let d = depth_of(&st);
            assert!((1 << 22..=1 << 23).contains(&d), "depth {d} ({want:?})");
            assert_eq!(st[0].to_p, COST_START);
        }
    }

    /// A dear first stage followed by cheap ones (5 thread-seconds of fixed work below 2^15, as the spiral family's
    /// classes of the small primes or a large window's small primes): the next stage is predicted from the slice
    /// [2^15, 2^16), so the rule goes on to near 2^22 as without the fixed work. Predicted from the whole first stage,
    /// a stage to 2^17 would look as dear as the first and the sieve would stop at 2^16.
    #[test]
    fn a_dear_first_stage_is_not_the_prediction() {
        let s_at = |b: u64| if b <= 3 { 400.0 } else { 44.0 * (8_136_790_481f64).ln() / (b.max(1 << 16) as f64).ln() };
        let tpf = |b: u64| 20_000.0 / (1.78 * (b as f64).ln());
        let m = CostModel { value: card_value(1.0 / 0.063, 12), threads: 12, want: Want::default(), tests_per_find: &tpf };
        let mut asked = Vec::new();
        let mut inner = fake_with(7.5e-6, 5.0, 12, &s_at);
        let mut stage = |to: u64| {
            asked.push(to);
            inner(to)
        };
        let st = sieve_by_rule(&DepthRule::Auto, &m, &mut stage, &mut |_, _| {}).unwrap();
        assert_eq!(&asked[..2], &[COST_SLICE, COST_START]);
        assert_eq!((st[0].from_p, st[0].to_p), (3, COST_START), "the two calls are one stage");
        assert!(st[0].seconds * 12.0 >= 5.0);
        let d = depth_of(&st);
        assert!(d >= 1 << 21, "depth {d}");
    }

    /// The card's weight: V = threads / rate. Taken as the wall-clock 1 / rate (the fault looked for in the K·2^m
    /// hunts), the same trial would stop by about four stages sooner (12 times less worth per removal).
    #[test]
    fn the_cards_weight_is_applied() {
        assert_eq!(card_value(10.0, 12), 1.2);
        assert_eq!(card_value(10.0, 0), 0.1);
        let s_at = |b: u64| if b <= 3 { 400.0 } else { 44.0 * (8_136_790_481f64).ln() / (b.max(1 << 16) as f64).ln() };
        let tpf = |b: u64| 1.0 / (b as f64).ln();
        let run = |value: f64| {
            let m = CostModel { value, threads: 12, want: Want::default(), tests_per_find: &tpf };
            depth_of(&sieve_by_rule(&DepthRule::Auto, &m, &mut fake(7.5e-6, 12, &s_at), &mut |_, _| {}).unwrap())
        };
        let weighted = run(card_value(1.0 / 0.063, 12));
        let wall = run(0.063);
        assert!(weighted >= wall << 3, "weighted {weighted}, wall {wall}");
    }

    /// A window of 6 candidates whose tests cost little: testing all of them costs less than the first stage, so
    /// the sieve stops at 2^16.
    #[test]
    fn a_tiny_window_stops_at_2_16() {
        let s_at = |b: u64| if b <= 3 { 6.0 } else { 3.0 };
        let tpf = |b: u64| 1.0 / (b as f64).ln();
        let m = CostModel { value: 0.004, threads: 4, want: Want::default(), tests_per_find: &tpf };
        let mut seen = Vec::new();
        let st = sieve_by_rule(&DepthRule::Auto, &m, &mut fake(7.5e-6, 4, &s_at), &mut |_, d| seen.push(d.cloned())).unwrap();
        assert_eq!(st.len(), 1);
        assert_eq!(depth_of(&st), COST_START);
        assert_eq!(seen[0].as_ref().unwrap().why, "the sieve would pass half the predicted time of the tests");
    }

    /// An explicit depth is one stage to it, whatever the costs.
    #[test]
    fn an_explicit_depth_is_obeyed() {
        let s_at = |b: u64| if b <= 3 { 400.0 } else { 40.0 };
        let tpf = |b: u64| 1.0 / (b as f64).ln();
        let m = CostModel { value: 1e-9, threads: 4, want: Want::default(), tests_per_find: &tpf };
        let mut asked = Vec::new();
        let mut inner = fake(1.0, 4, &s_at);
        let mut stage = |to: u64| {
            asked.push(to);
            inner(to)
        };
        let st = sieve_by_rule(&DepthRule::Fixed(12_345_678), &m, &mut stage, &mut |_, _| {}).unwrap();
        assert_eq!(asked, vec![12_345_678]);
        assert_eq!((st.len(), depth_of(&st), st[0].value_factor), (1, 12_345_678, None));
    }

    /// The share f: a cap on tests or a target of finds lowers the value of a removal and so the depth; a time cap
    /// in thread-seconds over V.
    #[test]
    fn the_share_of_survivors_tested() {
        let tpf = |_: u64| 50.0;
        let m = |want| CostModel { value: 2.0, threads: 8, want, tests_per_find: &tpf };
        assert_eq!(m(Want::default()).share(1 << 20, 1000.0), 1.0);
        assert_eq!(m(Want { tests: Some(40), ..Want::default() }).share(1 << 20, 100.0), 0.4);
        assert_eq!(m(Want { finds: Some(1), ..Want::default() }).share(1 << 20, 100.0), 0.5);
        assert_eq!(m(Want { seconds: Some(10.0), ..Want::default() }).share(1 << 20, 100.0), 0.4);
        assert_eq!(m(Want { finds: Some(9), tests: Some(30), seconds: None }).share(1 << 20, 100.0), 0.3);
        let s_at = |b: u64| if b <= 3 { 4000.0 } else { 440.0 * (8_136_790_481f64).ln() / (b.max(1 << 16) as f64).ln() };
        let tpf = |b: u64| 1.0 / (b as f64).ln();
        let run = |want| {
            let m = CostModel { value: 0.5, threads: 12, want, tests_per_find: &tpf };
            depth_of(&sieve_by_rule(&DepthRule::Auto, &m, &mut fake(7.5e-6, 12, &s_at), &mut |_, _| {}).unwrap())
        };
        assert!(run(Want { tests: Some(40), ..Want::default() }) < run(Want::default()));
    }

    /// Below a factor law's modulus the model predicts no removal: the rule goes on to where it does (here the
    /// model is flat to 2^21) while the half rule allows, and stops where nothing deeper is predicted.
    #[test]
    fn flat_model_below_a_law() {
        let s_at = |b: u64| if b < 1 << 21 { 1000.0 } else { 1000.0 * (2f64.powi(21)).ln() / (b as f64).ln() };
        let tpf = |b: u64| if b < 1 << 21 { 1.0 } else { (2f64.powi(21)).ln() / (b as f64).ln() };
        let m = CostModel { value: 0.5, threads: 4, want: Want::default(), tests_per_find: &tpf };
        let st = sieve_by_rule(&DepthRule::Auto, &m, &mut fake(1e-9, 4, &s_at), &mut |_, _| {}).unwrap();
        assert!(depth_of(&st) > 1 << 21, "{}", depth_of(&st));
        let flat = |_: u64| 1.0;
        let m = CostModel { value: 0.5, threads: 4, want: Want::default(), tests_per_find: &flat };
        let d = decide(&m, 3, COST_START, 1e-6, 1000, 1e-6);
        assert_eq!((d.next, d.why), (None, "no removal predicted at any deeper bound"));
    }

    /// The old rule's text is told apart from the new one's.
    #[test]
    fn old_records_are_known() {
        assert!(is_old_rule(crate::basehunt::AUTO_DEPTH_RULE));
        assert!(is_old_rule(crate::sparsehunt::AUTO_DEPTH_RULE));
        assert!(is_old_rule(crate::spiralhunt::AUTO_DEPTH_RULE));
        assert!(!is_old_rule(COST_RULE));
        assert!(!is_old_rule("fixed: sieve straight to B = 1000"));
    }
}
