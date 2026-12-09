//! Where the checked Fermat tests of a hunt run: a device behind one interface. The processor ([`CpuDevice`])
//! runs [`fermat_batch`] on the hunt's threads; a graphics card (crate `kt-gpu`) runs the same test of a batch
//! side by side. The hunt asks the device for the verdicts of a batch and does the rest (the LLR and Proth tests
//! of a probable prime, the proofs, the record) itself, so the record does not depend on the device.

use crate::family::{Form, Result};
use crate::fftsq::Simd;
use crate::proof::{fermat_batch, ArithStats, FermatResult};
use rayon::prelude::*;
use std::sync::Arc;

/// A device that runs checked Fermat tests to base 3 of the −1 sides of a list of forms.
pub trait FermatDevice: Send + Sync {
    /// "cpu", or the card's name as its driver gives it.
    fn name(&self) -> String;
    /// Whether this device can test the form (size inside its table, K inside its range).
    fn accepts(&self, form: &Form) -> bool;
    /// Checked Fermat tests of the −1 sides, one answer per form, in order. All forms have one m (the
    /// processor takes several, a card refuses them). An empty list gives an empty answer.
    fn fermat(&self, forms: &[Form]) -> Result<Vec<(FermatResult, ArithStats)>>;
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

    #[test]
    fn cpu_device_empty_batch_is_empty() {
        let dev = CpuDevice::new(1, level()).unwrap();
        assert!(dev.fermat(&[]).unwrap().is_empty());
    }

    #[test]
    fn cpu_device_name_is_cpu() {
        assert_eq!(CpuDevice::new(1, level()).unwrap().name(), "cpu");
    }
}
