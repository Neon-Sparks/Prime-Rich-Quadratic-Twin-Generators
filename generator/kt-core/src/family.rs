//! The form K*2^m + 1 (and -1) with K odd, and sizing for a target digit count.

use rug::Integer;

pub type Result<T> = std::result::Result<T, String>;

/// K * 2^m with K odd.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Form {
    pub k: Integer,
    pub m: u32,
}

/// Decimal digits of k*2^m + 1 (k >= 1). Uses logarithms and falls back to an exact
/// conversion only when the value is small or the logarithm is within 1e-9 of an integer.
fn digits_of(k: &Integer, m: u32) -> u64 {
    if k.significant_bits() as u64 + m as u64 <= 64 {
        return exact_digits(k, m);
    }
    let (mant, exp) = k.to_f64_exp();
    let lg = mant.log10() + (exp as f64 + m as f64) * std::f64::consts::LOG10_2;
    let frac = lg - lg.floor();
    if frac < 1e-9 || frac > 1.0 - 1e-9 {
        return exact_digits(k, m);
    }
    lg.floor() as u64 + 1
}

fn exact_digits(k: &Integer, m: u32) -> u64 {
    (Integer::from(k << m) + 1u32).to_string_radix(10).len() as u64
}

impl Form {
    /// Build K*2^m from any multiplier `k` times 2^m, moving every factor 2 of `k` into m.
    /// Errors if k <= 0 (K = 0 has no form) or m overflows u32.
    pub fn normalise(k: Integer, m: u32) -> Result<Form> {
        if k <= 0 {
            return Err("K must be positive".into());
        }
        let t = k.find_one(0).expect("k > 0");
        let m = m.checked_add(t).ok_or("exponent overflow")?;
        Ok(Form { k: k >> t, m })
    }

    /// Decimal digits of K*2^m + 1 (the -1 number has the same count except in degenerate tiny cases).
    pub fn digits(&self) -> u64 {
        digits_of(&self.k, self.m)
    }

    /// Proth/LLR range: K odd, K >= 1 and K < 2^m.
    pub fn check_proth_range(&self) -> Result<()> {
        if self.k <= 0 || !self.k.is_odd() {
            return Err("K must be odd and positive".into());
        }
        // K < 2^m exactly when K has at most m bits.
        if self.k.significant_bits() as u64 > self.m as u64 {
            return Err(format!("K is not below 2^{}", self.m));
        }
        Ok(())
    }
}

/// The even m for which K*2^m + 1 has exactly `digits` digits, for the reference odd K = 2^k_bits - 1.
/// Raising m by 2 multiplies the value by a factor 4 < 10, so a hit always exists; when two even m
/// qualify (factor 16 > 10 can allow it) the smaller is returned.
pub fn record_sizing(digits: u64, k_bits: u32) -> u32 {
    let k = (Integer::from(1u32) << k_bits) - 1u32;
    let est = (((digits as f64 - 1.0) / std::f64::consts::LOG10_2) as i64 - k_bits as i64 - 8).max(0) as u32;
    let mut m = est & !1;
    while m >= 2 && digits_of(&k, m - 2) >= digits {
        m -= 2;
    }
    loop {
        if digits_of(&k, m) >= digits {
            return m;
        }
        m += 2;
    }
}

/// The smallest even m >= 2 for which every odd K of `k_bits` bits gives exactly `digits` digits on both sides:
/// (2^(k_bits-1) + 1)*2^m - 1 (the smallest number of the range) and (2^k_bits - 1)*2^m + 1 (the largest) both
/// have `digits` digits. The range of K spans a factor below 2 and a step of m multiplies by 4, so such an m
/// exists unless the smallest number is already too long at m = 2 (`digits` too small for `k_bits`).
pub fn record_sizing_exact(digits: u64, k_bits: u32) -> Result<u32> {
    let len = |n: Integer| n.to_string_radix(10).len() as u64;
    let lo = (Integer::from(1u32) << (k_bits - 1)) + 1u32;
    let hi = (Integer::from(1u32) << k_bits) - 1u32;
    // Start safely below the answer: the smallest number has about k_bits + m bits.
    let est = ((digits as f64 - 1.0) / std::f64::consts::LOG10_2) as i64 - k_bits as i64 - 8;
    let mut m = (est.max(2) as u32) & !1;
    while len(Integer::from(&lo << m) - 1u32) < digits {
        m += 2;
    }
    if len(Integer::from(&hi << m) + 1u32) != digits || len(Integer::from(&lo << m) - 1u32) != digits {
        return Err(format!("no even m >= 2 gives every K of {k_bits} bits exactly {digits} digits"));
    }
    Ok(m)
}

/// e such that k*4^e + 1 has exactly `digits` digits (c = 1). Each step of e multiplies by 4 < 10,
/// so a hit exists whenever k*4^0 has at most `digits` digits; otherwise (k already longer than the
/// target) the result is e = 0, the smallest e whose digit count is >= `digits`. Always the smallest
/// e with digit count >= `digits`, which equals the exact hit when there is one.
pub fn family_sizing(k: &Integer, digits: u64) -> u32 {
    let est = (((digits as f64 - 1.0) / (2.0 * std::f64::consts::LOG10_2)) as i64 - 4).max(0) as u32;
    let mut e = est;
    while e > 0 && digits_of(k, 2 * (e - 1)) >= digits {
        e -= 1;
    }
    while digits_of(k, 2 * e) < digits {
        e += 1;
    }
    e
}

#[cfg(test)]
mod tests {
    use super::*;

    const TABLE_K: &str = "123855671276278066554544823899057063002241892472342621829675578605252415870";

    fn exact_digits(f: &Form) -> u64 {
        (Integer::from(&f.k << f.m) + 1u32).to_string_radix(10).len() as u64
    }

    #[test]
    fn normalise_moves_twos() {
        let mult = Integer::from(78u32) * 9u32 * (Integer::from(1u32) << 20u32);
        let f = Form::normalise(mult, 0).unwrap();
        assert_eq!((f.k.to_u32().unwrap(), f.m), (351, 21));
        let f = Form::normalise(Integer::from(12u32), 3).unwrap();
        assert_eq!((f.k.to_u32().unwrap(), f.m), (3, 5));
        assert!(Form::normalise(Integer::from(0u32), 5).is_err());
    }

    #[test]
    fn sizing_hits_digits() {
        let k40 = (Integer::from(1u32) << 40u32) - 1u32;
        let table: Integer = TABLE_K.parse().unwrap();
        for d in [1000u64, 5000, 10000] {
            // Record mode: even m, K = 2^40 - 1.
            let m = record_sizing(d, 40);
            assert_eq!(m % 2, 0);
            let f = Form::normalise(k40.clone(), m).unwrap();
            assert_eq!(exact_digits(&f), d, "record {d}");
            // Smaller even m must give fewer digits (smaller choice when two qualify).
            if m >= 2 {
                let g = Form::normalise(k40.clone(), m - 2).unwrap();
                assert!(exact_digits(&g) < d);
            }
            // Family mode: k * 4^e (c = 1), after normalisation.
            let e = family_sizing(&table, d);
            let f = Form::normalise(table.clone() << (2 * e), 0).unwrap();
            assert_eq!(exact_digits(&f), d, "family {d}");
            assert_eq!(f.digits(), d);
            assert!(f.check_proth_range().is_ok());
        }
    }

    #[test]
    fn exact_sizing_known_values() {
        assert_eq!(record_sizing_exact(300, 40), Ok(956));
        assert_eq!(record_sizing_exact(5000, 40), Ok(16568));
        assert_eq!(record_sizing_exact(10000, 40), Ok(33178));
        assert_eq!(record_sizing_exact(20000, 40), Ok(66398));
        assert!(record_sizing_exact(5, 40).is_err());
    }

    /// The first and the last odd K of the range give exactly the asked digits on both sides, and m is the
    /// smallest even m that does.
    #[test]
    fn exact_sizing_covers_the_whole_k_range() {
        let len = |n: Integer| n.to_string_radix(10).len() as u64;
        for kb in [20u32, 40, 62] {
            for d in 50u64..400 {
                let m = record_sizing_exact(d, kb).unwrap();
                assert!(m >= 2 && m.is_multiple_of(2), "digits {d}, k_bits {kb}: m = {m}");
                let lo = (Integer::from(1u32) << (kb - 1)) + 1u32;
                let hi = (Integer::from(1u32) << kb) - 1u32;
                for k in [&lo, &hi] {
                    assert_eq!(len(Integer::from(k << m) - 1u32), d, "digits {d}, k_bits {kb}, -1 side");
                    assert_eq!(len(Integer::from(k << m) + 1u32), d, "digits {d}, k_bits {kb}, +1 side");
                }
                if m >= 4 {
                    assert!(len(Integer::from(&lo << (m - 2)) - 1u32) < d, "digits {d}, k_bits {kb}: m - 2 also fits");
                }
            }
        }
    }

    #[test]
    fn refuses_k_not_below_2m() {
        let ok = |k: u32, m: u32| Form { k: Integer::from(k), m }.check_proth_range().is_ok();
        assert!(ok(3, 2));
        assert!(!ok(5, 2)); // K > 2^m
        assert!(!ok(3, 1));
        assert!(!ok(1, 0)); // K = 1 not < 2^0
        assert!(!ok(4, 3)); // even K
        assert!(!ok(0, 5)); // K = 0
        let big = Form { k: (Integer::from(1u32) << 100u32) + 1u32, m: 100 };
        assert!(big.check_proth_range().is_err());
    }
}
