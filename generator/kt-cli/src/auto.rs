//! `--device auto` for the hunts of the base, sparse and spiral families (0.8.0): the processor's rate and the card's
//! short trial measured, and the choice made by [`kt_core::autodevice::decide`]. A resumed tag keeps the device of
//! its last session (the card where it still runs the hunt), as a resumed tag of K·2^m ± 1 keeps its stored trials;
//! the user changes it with `--device cpu` or `gpu`.

use crate::{emit, human};
use kt_core::autodevice::{decide, measure_cpu, tiny, CardOffer, CpuRate, DeviceChoice, Work};
use kt_core::search::{HuntConfig, HuntRecord};
use serde_json::json;

/// What the card gives the comparison once opened, checked and tried: the device, its name, its tests per second in
/// the trial and whether whole tests were timed.
pub struct Opened<D> {
    pub dev: D,
    pub name: String,
    pub tests_per_second: f64,
    pub whole: bool,
}

/// Figures the tests put in place of the measured ones, from `KT_TEST_AUTO_RATES` = "card=R,cpu=R,cpu1=S,cpuall=R"
/// (any may be left out): `card` the card's tests per second; `cpu` the processor's, as if measured on the hunt's
/// threads; `cpu1` the seconds of one test on one thread (the scaled figure is the threads over it); `cpuall` the
/// tests per second of the run on all the threads. The card is still checked and tried (the hunt needs its batch);
/// only the figures compared change. Not for users: it changes which device runs a hunt, never what the hunt finds.
/// Read only in debug and test builds (the command-line tests run the debug binary); a release build ignores it.
#[derive(Default)]
struct Injected {
    card: Option<f64>,
    cpu: Option<f64>,
    cpu1: Option<f64>,
    cpuall: Option<f64>,
}

fn injected() -> Injected {
    let mut i = Injected::default();
    if !cfg!(debug_assertions) {
        return i;
    }
    let Ok(v) = std::env::var("KT_TEST_AUTO_RATES") else { return i };
    for part in v.split(',') {
        if let Some((k, r)) = part.split_once('=') {
            let r = r.trim().parse().ok();
            match k.trim() {
                "card" => i.card = r,
                "cpu" => i.cpu = r,
                "cpu1" => i.cpu1 = r,
                "cpuall" => i.cpuall = r,
                _ => {}
            }
        }
    }
    i
}

/// The `why` of the device event where `--device auto` made no choice because the hunt's plan could not be made
/// (the hunt then stops with that error).
pub const NO_PLAN: &str = "--device auto: the hunt's range could not be planned (the hunt says why), so no device was measured; the processor";

/// How the processor is measured for the comparison: `single` gives the seconds of one run on one thread and the
/// tests in it (one test, or a group with the checked batch test); `all` runs one on each of the hunt's threads at
/// once and gives the tests per second.
pub struct CpuProbe<'a> {
    pub single: &'a mut dyn FnMut() -> Result<(f64, f64), String>,
    pub all: &'a mut dyn FnMut() -> f64,
}

/// The processor's rate for the comparison ([`kt_core::autodevice::measure_cpu`]), said in one line.
fn cpu_rate(tag: &str, threads: usize, work: Work, probe: &mut CpuProbe, inj: &Injected) -> Result<CpuRate, String> {
    if let Some(r) = inj.cpu {
        return Ok(CpuRate::measured(r));
    }
    // Only the probe below may say its time was estimated from part of a test (`measure_cpu` reads it): an earlier
    // timing on this thread does not count.
    let _ = kt_core::autodevice::take_estimated();
    let (secs, per) = match inj.cpu1 {
        Some(s) => (s, 1.0),
        None => (probe.single)()?,
    };
    let mut run = || inj.cpuall.unwrap_or_else(|| (probe.all)());
    let c = measure_cpu(secs, per, threads, work, &mut run);
    human(&format!("[{tag}] {}", processor_rate_line(&c, threads)));
    Ok(c)
}

/// The processor's line of `--device auto` (in a hunt and in `kt estimate`): its rate on the hunt's threads, how it
/// was found, and, where it was measured on the threads, the figure scaled from one thread next to it. Rates in
/// [`kt_core::autodevice::rate_text`].
pub fn processor_rate_line(c: &CpuRate, threads: usize) -> String {
    use kt_core::autodevice::rate_text;
    let mut note = c.note.as_ref().map(|n| format!(" ({n})")).unwrap_or_default();
    if c.on_threads.is_some() && threads > 1 {
        note = format!(" (scaled from one thread it would be {}){note}", rate_text(c.scaled));
    }
    format!("processor: {} tests/s on {threads} threads, {}{note}", rate_text(c.rate()), c.source())
}

/// The card a resumed tag last ran on (its last session's device; with no session, the device it was made on), or
/// None for the processor.
pub fn record_card(rec: &HuntRecord) -> Option<String> {
    match rec.sessions.last() {
        Some(s) => (s.device != "cpu").then(|| s.device.clone()),
        None => rec.device.as_ref().map(|d| d.name.clone()),
    }
}

/// The work ahead of a hunt for the tiny rule ([`kt_core::autodevice::work_ahead`], the rule `kt estimate` uses
/// too): the target of finds times `per_find`, `--max-tests`, and the window's candidates where the hunt stops at the
/// end of its window.
pub fn work(cfg: &HuntConfig, candidates: u64, explicit: bool, per_find: Option<f64>) -> Work {
    let window_end = (!cfg.next_window.unwrap_or(!explicit)).then_some(candidates);
    kt_core::autodevice::work_ahead(cfg.twins, per_find, cfg.max_tests, window_end, cfg.max_seconds)
}

/// `--device auto` for a hunt of the base, sparse or spiral family. `existing`: the tag's record when it is resumed;
/// `refusal`: why the card does not take the hunt's numbers (None where it takes them); `cpu`: measures the
/// processor's tests per second with the hunt's threads; `open`: opens, checks and tries the card (setting
/// `cfg.device_report`), or says why it cannot be used. Says the choice in one line, keeps it in `cfg` for the
/// session and the record, and gives the card where it was chosen.
pub fn choose<D>(
    cfg: &mut HuntConfig,
    existing: Option<&HuntRecord>,
    refusal: Option<String>,
    work: Work,
    cpu: &mut CpuProbe,
    open: &mut dyn FnMut(&mut HuntConfig) -> Result<Opened<D>, String>,
) -> Result<Option<D>, String> {
    let tag = cfg.tag.clone();
    let inj = injected();
    let no_card = kt_gpu::devices().is_empty().then(|| kt_gpu::card::NO_CARD.to_string());
    let (dev, choice) = match existing {
        Some(rec) => match record_card(rec) {
            None => (
                None,
                DeviceChoice {
                    kept: true,
                    ..decide(
                        &CardOffer::Unavailable(format!(
                            "tag {tag} ran on the processor in its last session and a resumed hunt keeps its device (give \
                             --device gpu for the graphics card)"
                        )),
                        None,
                        work,
                    )
                },
            ),
            Some(name) => {
                let opened = match no_card.or(refusal) {
                    Some(why) => Err(why),
                    None => open(cfg),
                };
                match opened {
                    Ok(o) => {
                        let c = DeviceChoice {
                            asked: "auto".into(),
                            device: "gpu".into(),
                            name: Some(o.name.clone()),
                            card_tests_per_second: Some(o.tests_per_second),
                            cpu_tests_per_second: None,
                            card_rate_source: Some(source(o.whole).into()),
                            cpu_rate_source: None,
                            kept: true,
                            why: format!("tag {tag} ran on the graphics card {name} in its last session and a resumed hunt keeps its device"),
                        };
                        (Some(o.dev), c)
                    }
                    Err(why) => {
                        cfg.device_report = None;
                        let why = format!("tag {tag} ran on the graphics card {name}, but {why}");
                        (None, DeviceChoice { kept: true, ..decide(&CardOffer::Unavailable(why), None, work) })
                    }
                }
            }
        },
        None => match no_card.or(refusal) {
            Some(why) => (None, decide(&CardOffer::Unavailable(why), None, work)),
            None => {
                let cpu_rate = cpu_rate(&tag, cfg.threads, work, cpu, &inj)?;
                if tiny(Some(cpu_rate.scaled), work).is_some() {
                    (None, decide(&CardOffer::Untried, Some(&cpu_rate), work))
                } else {
                    match open(cfg) {
                        Ok(o) => {
                            let offer = CardOffer::Measured {
                                name: o.name.clone(),
                                tests_per_second: inj.card.unwrap_or(o.tests_per_second),
                                whole: o.whole,
                            };
                            let c = decide(&offer, Some(&cpu_rate), work);
                            if c.card() {
                                (Some(o.dev), c)
                            } else {
                                cfg.device_report = None;
                                (None, c)
                            }
                        }
                        Err(why) => {
                            cfg.device_report = None;
                            (None, decide(&CardOffer::Unavailable(why), Some(&cpu_rate), work))
                        }
                    }
                }
            }
        },
    };
    human(&format!("[{tag}] --device auto: {}", line(&choice)));
    cfg.device_choice = Some(choice);
    Ok(dev)
}

/// The `card_rate_source` of a trial.
fn source(whole: bool) -> &'static str {
    if whole {
        kt_core::autodevice::MEASURED
    } else {
        kt_core::autodevice::PART_OF_A_TEST
    }
}

/// The line of a choice after "--device auto: ".
pub fn line(c: &DeviceChoice) -> String {
    match (&c.name, c.card()) {
        (Some(name), true) => format!("the hunt runs on the graphics card {name}: {}", c.why),
        _ => format!("{}; the hunt runs on the processor", c.why),
    }
}

/// The "device" event of a hunt of the base, sparse or spiral family: the device, as asked, the card's name and
/// number, the threads and why; with `auto` also the choice's rates, the source of the card's rate and whether a
/// resumed tag kept its device.
pub fn device_event(asked: &str, name: Option<String>, card: Option<usize>, threads: usize, why: &str, choice: Option<&DeviceChoice>) {
    let mut v = json!({
        "device": if name.is_some() { "gpu" } else { "cpu" },
        "asked": asked,
        "name": name,
        "card": card,
        "threads": threads,
        "why": why,
    });
    if let Some(c) = choice {
        v["card_tests_per_second"] = json!(c.card_tests_per_second);
        v["cpu_tests_per_second"] = json!(c.cpu_tests_per_second);
        v["card_rate_source"] = json!(c.card_rate_source);
        v["cpu_rate_source"] = json!(c.cpu_rate_source);
        v["kept"] = json!(c.kept);
    }
    emit("device", v);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The line says the device and why, and the record's last session gives a resumed tag's device.
    #[test]
    fn line_and_record_card() {
        let c = kt_core::autodevice::decide(&CardOffer::Unavailable("no graphics card found".into()), None, Work::default());
        assert_eq!(line(&c), "no graphics card found; the hunt runs on the processor");
        let c = kt_core::autodevice::decide(
            &CardOffer::Measured { name: "X".into(), tests_per_second: 9.0, whole: true },
            Some(&CpuRate::measured(1.0)),
            Work::default(),
        );
        assert!(line(&c).starts_with("the hunt runs on the graphics card X: "), "{}", line(&c));
    }

    /// The tiny rule's work: the target of finds times the tests per find, the cap, the window where the hunt stops
    /// at its end; unknown for a hunt that goes on window after window with no target.
    #[test]
    fn work_ahead() {
        let t = kt_core::search::Target { mode: kt_core::search::ModeSpec::Record { k_bits: 40, k_count: None, exact: true }, digits: 100, seed: 0 };
        let mut cfg = HuntConfig::new(t, "w", std::path::Path::new("."));
        cfg.twins = Some(2);
        assert_eq!(work(&cfg, 1000, false, Some(30.0)).tests, Some(60));
        assert_eq!(work(&cfg, 50, true, Some(30.0)).tests, Some(50));
        cfg.twins = None;
        assert_eq!(work(&cfg, 1000, false, Some(30.0)).tests, None);
        cfg.max_tests = Some(7);
        cfg.max_seconds = Some(5.0);
        assert_eq!(work(&cfg, 1000, false, None), Work { tests: Some(7), seconds: Some(5.0) });
    }
}
