//! The kind `riesel`: single primes K·2^m − 1. The first member is the twin kind's first member, so it runs on
//! every device that runs twin hunts (the processor's vector chain and the graphics card); each find is proved by
//! LLR.

use super::{single_range_len, single_tests_per_find, Kind, Member};

/// The members, in test order.
const MEMBERS: &[Member] = &[Member::minus(0)];

#[derive(Debug)]
pub struct Riesel;

impl Kind for Riesel {
    fn name(&self) -> &'static str {
        "riesel"
    }

    fn description(&self) -> &'static str {
        "single primes K*2^m-1, proved by LLR"
    }

    fn plain_name(&self) -> &'static str {
        "Riesel prime"
    }

    fn plain_line(&self) -> &'static str {
        "A prime just below K times a power of two."
    }

    fn members(&self) -> &'static [Member] {
        MEMBERS
    }

    fn words(&self) -> (&'static str, &'static str) {
        ("prime", "primes")
    }

    fn tests_per_find(&self, ln_n: f64, b: u64) -> f64 {
        single_tests_per_find(ln_n, b)
    }

    fn range_len(&self, ln_n: f64) -> u64 {
        single_range_len(ln_n)
    }
}
