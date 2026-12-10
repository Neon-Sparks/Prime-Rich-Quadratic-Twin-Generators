//! The kind `twin`: twin primes K·2^m − 1 and K·2^m + 1, the program's first kind. It keeps everything twin hunts
//! wrote before kinds existed: records without a kind field, certificates `kt-cert-1`, the plain order and family
//! hunts.

use super::{Kind, Member};
use crate::family::{Form, Result};
use std::path::Path;

/// The members, in test order.
const MEMBERS: &[Member] = &[Member::minus(0), Member::plus(0)];

#[derive(Debug)]
pub struct Twin;

impl Kind for Twin {
    fn name(&self) -> &'static str {
        "twin"
    }

    fn description(&self) -> &'static str {
        "twin primes K*2^m-1 and K*2^m+1, proved by LLR and Proth"
    }

    fn plain_name(&self) -> &'static str {
        "Twin primes"
    }

    fn plain_line(&self) -> &'static str {
        "Two primes that differ by 2."
    }

    fn members(&self) -> &'static [Member] {
        MEMBERS
    }

    fn words(&self) -> (&'static str, &'static str) {
        ("twin", "twins")
    }

    fn tests_per_find(&self, ln_n: f64, b: u64) -> f64 {
        crate::search::expected_tests_per_twin(ln_n, b)
    }

    fn range_len(&self, ln_n: f64) -> u64 {
        crate::search::default_range_len(ln_n)
    }

    fn record_kind(&self) -> Option<&'static str> {
        None
    }

    fn plain_order(&self) -> bool {
        true
    }

    fn family(&self) -> bool {
        true
    }

    fn find_text(&self, f: &Form) -> String {
        format!("{}*2^{} -/+ 1", f.k, f.m)
    }

    /// `kt-cert-1` ([`crate::search::prove_twin`]): tags are x of K·2^m − 1, then a of K·2^m + 1.
    fn prove(&self, form: &Form, tags: &[u32], seconds: f64, path: &Path) -> Result<()> {
        match tags {
            [x, a] => crate::search::prove_twin(form, *a, *x, seconds, path).map(|_| ()),
            _ => Err(format!("a twin has 2 tags, not {}", tags.len())),
        }
    }
}
