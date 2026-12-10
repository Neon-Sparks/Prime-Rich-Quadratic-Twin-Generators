//! The kind `proth`: single primes K·2^m + 1. The checked Fermat test of the +1 member runs on the processor (its
//! vector chain where it takes the size, else GMP) or on the graphics card (its arithmetic of the +1 sign). Each
//! find is proved by Proth's test.

use super::{single_range_len, single_tests_per_find, Kind, Member};

/// The members, in test order.
const MEMBERS: &[Member] = &[Member::plus(0)];

#[derive(Debug)]
pub struct Proth;

impl Kind for Proth {
    fn name(&self) -> &'static str {
        "proth"
    }

    fn description(&self) -> &'static str {
        "single primes K*2^m+1, proved by Proth's test"
    }

    fn plain_name(&self) -> &'static str {
        "Proth prime"
    }

    fn plain_line(&self) -> &'static str {
        "A prime just above K times a power of two."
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
