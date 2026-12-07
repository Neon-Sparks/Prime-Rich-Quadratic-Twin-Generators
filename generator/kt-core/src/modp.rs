//! Modular arithmetic on u64 with u128 products.

pub fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}

/// Inverse of a mod p (any modulus p >= 2) by the extended Euclid algorithm; None if gcd(a,p) != 1.
pub fn inv(a: u64, p: u64) -> Option<u64> {
    let (mut r0, mut r1) = (p as i128, (a % p) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(t0.rem_euclid(p as i128) as u64)
}

/// Jacobi symbol (a/n) for odd n >= 1.
pub fn jacobi_u64(mut a: u64, mut n: u64) -> i32 {
    debug_assert!(n % 2 == 1);
    a %= n;
    let mut t = 1;
    while a != 0 {
        while a.is_multiple_of(2) {
            a /= 2;
            if matches!(n % 8, 3 | 5) {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if a % 4 == 3 && n % 4 == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// A square root of a mod the prime p (Tonelli-Shanks), or None if a is a non-residue.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 || p == 2 {
        return Some(a);
    }
    if powmod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(powmod(a, (p + 1) / 4, p));
    }
    let s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
    let mut z = 2;
    while powmod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let (mut m, mut c) = (s, powmod(z, q, p));
    let mut t = powmod(a, q, p);
    let mut r = powmod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0;
        let mut tt = t;
        while tt != 1 {
            tt = mulmod(tt, tt, p);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mulmod(b, b, p);
        }
        m = i;
        c = mulmod(b, b, p);
        t = mulmod(t, c, p);
        r = mulmod(r, b, p);
    }
    Some(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primes::primes_in;
    use rug::Integer;

    #[test]
    fn modp_bruteforce() {
        for p in primes_in(2, 2000) {
            let mut is_res = vec![false; p as usize];
            for x in 0..p {
                is_res[((x * x) % p) as usize] = true;
            }
            for a in 0..p {
                match inv(a, p) {
                    Some(i) => assert_eq!((a * i) % p, 1, "inv {a} mod {p}"),
                    None => assert_eq!(a, 0),
                }
                assert_eq!(powmod(a, p - 1, p), if a == 0 { 0 } else { 1 });
                match sqrt_mod(a, p) {
                    Some(r) => {
                        assert!(is_res[a as usize]);
                        assert_eq!((r * r) % p, a, "sqrt {a} mod {p}");
                    }
                    None => assert!(!is_res[a as usize], "residue {a} mod {p} has no root"),
                }
                for b in 0..p {
                    assert_eq!(mulmod(a, b, p), (a * b) % p);
                }
            }
        }
        // Large modulus: u128 products must not overflow.
        let p = 18446744073709551557u64; // largest prime below 2^64
        assert_eq!(mulmod(p - 1, p - 1, p), 1);
        assert_eq!(powmod(3, p - 1, p), 1);
    }

    #[test]
    fn jacobi_matches_rug() {
        let mut s = 0x9E3779B97F4A7C15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..100_000 {
            let a = next();
            let n = next() | 1;
            let want = Integer::from(a).jacobi(&Integer::from(n));
            assert_eq!(jacobi_u64(a, n), want, "({a}/{n})");
        }
    }
}
