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

/// A square root of a mod the prime p (Tonelli-Shanks), or None if a is a non-residue (or p is not prime and no root
/// was found: the result is always checked).
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 || p == 2 {
        return Some(a);
    }
    if powmod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = powmod(a, (p + 1) / 4, p);
        return (mulmod(r, r, p) == a).then_some(r);
    }
    let s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
    // Every loop is bounded: a composite p (fed in by a fault) gives None or a checked root, never a hang.
    let z = (2..p.min(1 << 16)).find(|&z| powmod(z, (p - 1) / 2, p) == p - 1)?;
    let (mut m, mut c) = (s, powmod(z, q, p));
    let mut t = powmod(a, q, p);
    let mut r = powmod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0;
        let mut tt = t;
        while tt != 1 {
            tt = mulmod(tt, tt, p);
            i += 1;
            if i >= m {
                return None;
            }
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
    (mulmod(r, r, p) == a).then_some(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primes::primes_in;
    use rug::Integer;

    /// Odd composite moduli (Carmichael numbers, products of primes 1 mod 2^k, squares): the square-root routines
    /// end, and any root they give is a root; the sieves' root and class routines end on them too. A sieve fed a
    /// composite by a fault must refuse, not hang.
    #[test]
    fn square_roots_end_on_composites() {
        let mut ns: Vec<u64> = vec![9, 15, 21, 25, 45, 105, 561, 1105, 1729, 2465, 41041, 825_265, 75_361, 101 * 103];
        ns.extend([(65_537u64, 786_433u64), (257, 7_340_033), (40_961, 65_537), (998_244_353, 469_762_049)].map(|(a, b)| a * b));
        ns.push(4_294_967_297); // 641 · 6700417, a Fermat number
        for n in ns {
            let mt = crate::sieve::Mont::new(n);
            for a in [2u64, 3, 5, 7, 10, 1 << 20, n - 1, n - 2] {
                let a = a % n;
                if let Some(r) = sqrt_mod(a, n) {
                    assert_eq!(mulmod(r, r, n), a, "sqrt_mod({a}, {n}) gave a non-root");
                }
                if let Some(r) = mt.sqrt_residue(a) {
                    assert_eq!(mulmod(r, r, n), a, "Montgomery root of {a} mod {n} is not a root");
                }
            }
            // The sieves' root and class routines end too (what they give for a composite is not used).
            use crate::kind::base::BaseMember;
            for m in [BaseMember::GFermat, BaseMember::CycloPlus, BaseMember::CycloMinus] {
                for lv in [2u32, 3, 4] {
                    m.for_each_root(n, lv, |_| {});
                }
            }
            for kind in crate::kind::spiral::SPIRAL_KINDS {
                for l in [1u32, 2, 4, 8] {
                    kind.for_each_a_class(n, 5 % n, l, if kind.has_j() { 3 } else { 0 }, |_| {});
                }
            }
        }
    }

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
