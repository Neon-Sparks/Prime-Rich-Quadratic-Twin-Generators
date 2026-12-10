//! Kinds of two or more primes with members at m, m + 1 and m + 2: Sophie Germain pairs, Cunningham pairs of the
//! second kind, twins whose lower member is a Sophie Germain prime, Cunningham chains of length 3 of both kinds, and
//! bi-twin chains of one link. One struct serves them all; each kind is a `static` of it, listed in
//! [`super::KINDS`].
//!
//! **Paths.** The first member has shift 0 and is tested on the fast checked path; it is a −1 member wherever the
//! kind has one, so the processor's vector chain and the graphics card serve it as they serve the twin kind. The
//! kinds with only +1 members (`cunningham2`, `chain3-2`) start on the processor, as `proth` does. Every later
//! member is tested only after all before it were found prime, and is rare (about one candidate in ln N / (e^γ ln B)
//! of the survivors gets a second test): it is tested with GMP on its own form K·2^(m+j) (LLR for −1, Proth for +1),
//! which is also its proof. The members are ordered smallest first (the −1 before the +1 of one shift), so the
//! cheapest test that can end a candidate comes first.
//!
//! **Constants.** Each kind's constant C is the product over odd primes p of (1 − ω(p)/p)/(1 − 1/p)^k
//! ([`super::tuple_constant`]); the values here are those products, checked in the tests against the product to
//! 2^22. The pairs have C = Π₂ = 0.6601… (ω(p) = 2 for every odd p, as for twins); the triples have
//! C = 0.7145… (ω(3) = 2, ω(p) = 3 from 5 on: a quarter of the Hardy–Littlewood constant 2.8582… of prime
//! triplets); the bi-twin has C = 0.5188… (ω(3) = 2, ω(p) = 4 from 5 on: an eighth of the constant 4.1511… of prime
//! quadruplets).

use super::{tuple_range_len, tuple_tests_per_find, Kind, Member};

/// A kind of two or more members other than twin.
#[derive(Debug)]
pub struct Tuple {
    name: &'static str,
    description: &'static str,
    plain_name: &'static str,
    plain_line: &'static str,
    members: &'static [Member],
    words: (&'static str, &'static str),
    /// C = ∏_{p odd prime} (1 − ω(p)/p)/(1 − 1/p)^k for the k members.
    constant: f64,
}

impl Kind for Tuple {
    fn name(&self) -> &'static str {
        self.name
    }

    fn description(&self) -> &'static str {
        self.description
    }

    fn plain_name(&self) -> &'static str {
        self.plain_name
    }

    fn plain_line(&self) -> &'static str {
        self.plain_line
    }

    fn members(&self) -> &'static [Member] {
        self.members
    }

    fn words(&self) -> (&'static str, &'static str) {
        self.words
    }

    fn tests_per_find(&self, ln_n: f64, b: u64) -> f64 {
        tuple_tests_per_find(self.members, ln_n, b)
    }

    fn range_len(&self, ln_n: f64) -> u64 {
        tuple_range_len(self.members, self.constant, ln_n)
    }

    fn constant(&self) -> Option<f64> {
        Some(self.constant)
    }
}

/// Π₂, the constant of the pairs.
const PAIR: f64 = crate::search::TWIN_CONST;
/// The constant of the triples: 2.858248595719… / 4.
const TRIPLE: f64 = 0.714_562_148_93;
/// The constant of the bi-twin: 4.151180863122… / 8.
const QUADRUPLE: f64 = 0.518_897_607_89;

/// Sophie Germain pairs: p = K·2^m − 1 and 2p + 1 = K·2^(m+1) − 1.
pub static SOPHIE: Tuple = Tuple {
    name: "sophie",
    description: "Sophie Germain pairs p = K*2^m-1 and 2p+1 = K*2^(m+1)-1, both proved by LLR",
    plain_name: "Sophie Germain pair",
    plain_line: "A prime p for which 2p + 1 is prime too.",
    members: &[Member::minus(0), Member::minus(1)],
    words: ("pair", "pairs"),
    constant: PAIR,
};

/// Cunningham pairs of the second kind: p = K·2^m + 1 and 2p − 1 = K·2^(m+1) + 1.
pub static CUNNINGHAM2: Tuple = Tuple {
    name: "cunningham2",
    description: "pairs of the second kind p = K*2^m+1 and 2p-1 = K*2^(m+1)+1, both proved by Proth's test",
    plain_name: "Cunningham pair, second kind",
    plain_line: "A prime p for which 2p − 1 is prime too.",
    members: &[Member::plus(0), Member::plus(1)],
    words: ("pair", "pairs"),
    constant: PAIR,
};

/// Twins whose lower member is a Sophie Germain prime: K·2^m ∓ 1 and K·2^(m+1) − 1.
pub static TWIN_SOPHIE: Tuple = Tuple {
    name: "twin-sophie",
    description: "triples K*2^m-1, K*2^m+1, K*2^(m+1)-1: a twin whose lower member is a Sophie Germain prime",
    plain_name: "Twin with a Sophie Germain prime",
    plain_line: "A twin pair whose lower prime p also has 2p + 1 prime.",
    members: &[Member::minus(0), Member::plus(0), Member::minus(1)],
    words: ("triple", "triples"),
    constant: TRIPLE,
};

/// Cunningham chains of the first kind of length 3: p, 2p + 1, 4p + 3 with p = K·2^m − 1.
pub static CHAIN3: Tuple = Tuple {
    name: "chain3",
    description: "Cunningham chains of the first kind K*2^m-1, K*2^(m+1)-1, K*2^(m+2)-1, proved by LLR",
    plain_name: "Cunningham chain, first kind",
    plain_line: "Three primes, each twice the one before plus 1.",
    members: &[Member::minus(0), Member::minus(1), Member::minus(2)],
    words: ("chain", "chains"),
    constant: TRIPLE,
};

/// Cunningham chains of the second kind of length 3: p, 2p − 1, 4p − 3 with p = K·2^m + 1.
pub static CHAIN3_2: Tuple = Tuple {
    name: "chain3-2",
    description: "Cunningham chains of the second kind K*2^m+1, K*2^(m+1)+1, K*2^(m+2)+1, proved by Proth's test",
    plain_name: "Cunningham chain, second kind",
    plain_line: "Three primes, each twice the one before minus 1.",
    members: &[Member::plus(0), Member::plus(1), Member::plus(2)],
    words: ("chain", "chains"),
    constant: TRIPLE,
};

/// Bi-twin chains of one link: the twins K·2^m ∓ 1 and K·2^(m+1) ∓ 1.
pub static BITWIN: Tuple = Tuple {
    name: "bitwin",
    description: "bi-twin chains K*2^m-1, K*2^m+1, K*2^(m+1)-1, K*2^(m+1)+1: two twins, the second at twice the first",
    plain_name: "Bi-twin chain",
    plain_line: "Two twin pairs, the second at twice the size of the first.",
    members: &[Member::minus(0), Member::plus(0), Member::minus(1), Member::plus(1)],
    words: ("bi-twin", "bi-twins"),
    constant: QUADRUPLE,
};
