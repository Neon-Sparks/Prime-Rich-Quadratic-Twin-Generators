"""Prototype and numerical check of the elliptic-curve proof for the spiral forms (research/spiral_cm_proof.md).

Independent of the Rust code: plain Python with gmpy2. Run with no arguments for the full check (several minutes), or
with --quick for a short one. Every count printed is recorded in research/spiral_cm_proof.md, section 6.

The forms (parameters -> N):
  spiral      N = |c*z^L - i|^2      z = a + b*i, c = c1 + c2*i (c = 1 is the plain spiral)
  mirror      N = |c*z^L + i|^2
  step        N = |z(z+1)...(z+m-1) - i|^2
  eisenstein  N = Norm(z^L + w)      z = a + b*w, w = (-1 + sqrt(-3))/2, Norm(x + y*w) = x^2 - x*y + y^2

The certificate (a dict here; the text form is for the Rust module later):
  form and its parameters; curve y^2 = x^3 + A*x + B modulo N; a point (x, y); the factorisation {q: e} of an
  integer m. The checker accepts when: gcd(N, 6) = 1; the point is on the curve; gcd(4A^3 + 27B^2, N) = 1; every q is
  a proved prime; s = m satisfies s > (N^(1/4) + 1)^2 (tested conservatively in integers); [m]P is the zero point
  modulo N; [m/q]P is an affine point modulo N for every q. All curve arithmetic is affine with a gcd check on every
  denominator, so each computed point is either the zero point modulo every prime factor of N or an affine point
  modulo every prime factor (never a mixture), or a proper factor of N turns up and N is declared composite.

Nothing in the checker uses the complex multiplication: it is the plain Goldwasser-Kilian / Atkin-Morain criterion.
The form only gives N, and (in the prover) the integer m0 that is the group order when N is prime and the curve is
the right twist; the prover finds the twist by trying random points, each of which fixes its own curve.
"""
import argparse
import math
import random
import sys
import time

import gmpy2
from gmpy2 import mpz

sys.set_int_max_str_digits(0)


class Composite(Exception):
    """A proof that N is composite turned up (a non-invertible, non-zero denominator, or y1^2 = y2^2 with y1 != +-y2)."""


# ---------------------------------------------------------------- small integers
def factor_small(n):
    """{p: e} for a positive integer n, by trial division (n is a norm of a small Gaussian or Eisenstein integer)."""
    n, out, p = int(n), {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


PSI13 = 3317044064679887385961981            # below this, strong probable primes to the first 13 prime bases are prime
FIRST13 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]


def proved_prime(q):
    """True only if q is proved prime: trial division below 10^12, else the strong test to the first 13 prime bases,
    which is a proof below PSI13 (Sorenson and Webster 2017). Larger factors are not accepted by this version."""
    q = int(q)
    if q < 2:
        return False
    if q < 10 ** 12:
        if q % 2 == 0:
            return q == 2
        r = math.isqrt(q)
        f = 3
        while f <= r:
            if q % f == 0:
                return False
            f += 2
        return True
    if q >= PSI13:
        return False
    d, s = q - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in FIRST13:
        x = pow(a, d, q)
        if x in (1, q - 1):
            continue
        for _ in range(s - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------- Gaussian and Eisenstein integers
def g_mul(p, q):
    return p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]


def g_pow(z, L):
    r, b = (mpz(1), mpz(0)), (mpz(z[0]), mpz(z[1]))
    while L:
        if L & 1:
            r = g_mul(r, b)
        b = g_mul(b, b)
        L >>= 1
    return r


def g_norm(z):
    return z[0] * z[0] + z[1] * z[1]


def e_mul(p, q):
    """(a + b w)(c + d w) with w^2 = -1 - w."""
    return p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0] - p[1] * q[1]


def e_pow(z, L):
    r, b = (mpz(1), mpz(0)), (mpz(z[0]), mpz(z[1]))
    while L:
        if L & 1:
            r = e_mul(r, b)
        b = e_mul(b, b)
        L >>= 1
    return r


def e_norm(z):
    return z[0] * z[0] - z[0] * z[1] + z[1] * z[1]


# ---------------------------------------------------------------- the forms
def form_N(f):
    """N from the parameters alone."""
    k = f["kind"]
    if k in ("spiral", "mirror"):
        w = g_mul((mpz(f["c"][0]), mpz(f["c"][1])), g_pow((f["a"], f["b"]), f["L"]))
        t = -1 if k == "spiral" else 1
        return w[0] * w[0] + (w[1] + t) * (w[1] + t)
    if k == "step":
        w = (mpz(1), mpz(0))
        for j in range(f["m"]):
            w = g_mul(w, (mpz(f["a"] + j), mpz(f["b"])))
        return w[0] * w[0] + (w[1] - 1) * (w[1] - 1)
    if k == "eisenstein":
        w = e_pow((f["a"], f["b"]), f["L"])
        return e_norm((w[0], w[1] + 1))
    raise ValueError(k)


def form_order(f):
    """The factorisation {q: e} of m0 = Norm(pi - u) (the order of the right twist when N is prime):
    spiral/mirror Norm(c)*Norm(z)^L, step prod Norm(z + j), eisenstein Norm(z)^L."""
    out = {}

    def add(d, times=1):
        for q, e in d.items():
            out[q] = out.get(q, 0) + e * times

    k = f["kind"]
    if k in ("spiral", "mirror"):
        add(factor_small(g_norm(f["c"])))
        add(factor_small(g_norm((f["a"], f["b"]))), f["L"])
    elif k == "step":
        for j in range(f["m"]):
            add(factor_small(g_norm((f["a"] + j, f["b"]))))
    else:
        add(factor_small(e_norm((f["a"], f["b"]))), f["L"])
    out.pop(1, None)
    return out


def units_orders(f, N):
    """The multiset {Norm(1 - u*pi)} over the units u, pi the element of norm N named in section 3 of the notes."""
    k = f["kind"]
    if k in ("spiral", "mirror", "step"):
        if k == "step":
            w = (mpz(1), mpz(0))
            for j in range(f["m"]):
                w = g_mul(w, (mpz(f["a"] + j), mpz(f["b"])))
            t = 1
        else:
            w = g_mul((mpz(f["c"][0]), mpz(f["c"][1])), g_pow((f["a"], f["b"]), f["L"]))
            t = 1 if k == "spiral" else -1
        pi = (1 - t * w[1], t * w[0])                     # 1 + t*i*w
        assert g_norm(pi) == N
        res = []
        for u in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
            v = g_mul(u, pi)
            res.append(g_norm((1 - v[0], -v[1])))
        return sorted(res)
    w = e_pow((f["a"], f["b"]), f["L"])
    pi = (w[0], w[1] + 1)
    assert e_norm(pi) == N
    res = []
    for u in [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]:   # 1, w, w^2, -1, -w, -w^2
        v = e_mul(u, pi)
        res.append(e_norm((1 - v[0], -v[1])))
    return sorted(res)


# ---------------------------------------------------------------- curve arithmetic on y^2 = x^3 + A x + B mod N
def ec_add(P, Q, A, N):
    """Affine addition modulo N; None is the zero point. Each branch is the group law modulo every prime p | N, or
    Composite is raised (which can only happen when N is composite)."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % N == 0:
            return None
        if y1 != y2:
            raise Composite("equal x, y neither equal nor opposite")
        num, den = (3 * x1 * x1 + A) % N, (2 * y1) % N
    else:
        num, den = (y2 - y1) % N, (x2 - x1) % N
    g = gmpy2.gcd(den, N)
    if g != 1:
        raise Composite("denominator shares the factor %s" % g)
    lam = num * gmpy2.invert(den, N) % N
    x3 = (lam * lam - x1 - x2) % N
    return x3, (lam * (x1 - x3) - y1) % N


def ec_mul(k, P, A, N):
    if k < 0:
        raise ValueError
    R = None
    if k == 0 or P is None:
        return None
    for bit in bin(k)[2:]:
        R = ec_add(R, R, A, N)
        if bit == "1":
            R = ec_add(R, P, A, N)
    return R


# ---------------------------------------------------------------- the checker
def bound_ok(s, N):
    """s > (N^(1/4) + 1)^2, tested by: r = isqrt(s) >= 2 and (r - 1)^4 > N. Since r <= sqrt(s), (r - 1)^4 > N gives
    sqrt(s) - 1 >= r - 1 > N^(1/4). Conservative (may refuse a case that just meets the bound), never too lax."""
    r = gmpy2.isqrt(mpz(s))
    return r >= 2 and (r - 1) ** 4 > N


def verify_N(N, cert, use_bound=True):
    """(accepted, reason). Trusts nothing but N (and the arithmetic)."""
    N = mpz(N)
    if N < 5 or gmpy2.gcd(N, 6) != 1:
        return False, "N < 5 or shares a factor with 6"
    A, B, x, y = (mpz(cert[k]) for k in ("A", "B", "x", "y"))
    if not all(0 <= v < N for v in (A, B, x, y)):
        return False, "a coordinate or coefficient is not reduced modulo N"
    if (y * y - (x * x * x + A * x + B)) % N != 0:
        return False, "the point is not on the curve"
    if gmpy2.gcd((4 * A * A * A + 27 * B * B) % N, N) != 1:
        return False, "the curve is singular modulo a factor of N"
    fac = cert["factors"]
    if not fac:
        return False, "no factors"
    m, rad = mpz(1), mpz(1)
    for q, e in fac.items():
        if int(e) < 1 or not proved_prime(q):
            return False, "factor %s is not a proved prime with a positive exponent" % q
        m *= mpz(q) ** int(e)
        rad *= mpz(q)
    if use_bound and not bound_ok(m, N):
        return False, "s does not exceed (N^(1/4) + 1)^2"
    try:
        T = ec_mul(m // rad, (x, y), A, N)
        for q in fac:
            if ec_mul(rad // q, T, A, N) is None:
                return False, "[m/%s]P is the zero point" % q
        if ec_mul(rad, T, A, N) is not None:
            return False, "[m]P is not the zero point"
    except Composite as exc:
        return False, "composite: " + str(exc)
    return True, "prime"


def verify(cert):
    return verify_N(form_N(cert["form"]), cert)


# ---------------------------------------------------------------- the prover
def random_point(kind, N, rng):
    """A random point and the curve through it: y^2 = x^3 + A x (Gaussian kinds) or y^2 = x^3 + B (Eisenstein).
    Each random point fixes its own twist; about 1 in 4 (1 in 6) is the twist with the factored order."""
    x, y = mpz(rng.randrange(1, int(N))), mpz(rng.randrange(1, int(N)))
    if kind == "eisenstein":
        return x, y, mpz(0), (y * y - x * x * x) % N
    g = gmpy2.gcd(x, N)
    if g != 1:
        raise Composite("x shares a factor")
    return x, y, (y * y - x * x * x) * gmpy2.invert(x, N) % N, mpz(0)


def prove(form, tries=48, rng=None):
    """('proved', cert, tries_used) | ('composite', reason, t) | ('not proved', reason, t)."""
    rng = rng or random.Random(1)
    N = form_N(form)
    if N < 5 or gmpy2.gcd(N, 6) != 1:
        return ("composite" if N > 3 else "not proved"), "N < 5 or shares a factor with 6", 0
    fac0 = form_order(form)
    m0 = mpz(1)
    for q, e in fac0.items():
        m0 *= mpz(q) ** e
    for t in range(1, tries + 1):
        try:
            x, y, A, B = random_point(form["kind"], N, rng)
            g = gmpy2.gcd((4 * A * A * A + 27 * B * B) % N, N)
            if g == N:
                continue
            if g != 1:
                return "composite", "discriminant shares a factor", t
            P = (x, y)
            if ec_mul(m0, P, A, N) is not None:
                continue                                    # another twist (or N composite)
            fac, m = dict(fac0), m0                         # the order of P, assuming N prime
            for q in list(fac):
                while fac[q] > 0 and ec_mul(m // q, P, A, N) is None:
                    m //= q
                    fac[q] -= 1
                if fac[q] == 0:
                    del fac[q]
            if not bound_ok(m, N):
                continue
            cert = {"form": dict(form), "A": int(A), "B": int(B), "x": int(x), "y": int(y),
                    "factors": {int(q): int(e) for q, e in fac.items()}}
            ok, why = verify(cert)
            if ok:
                return "proved", cert, t
        except Composite as exc:
            return "composite", str(exc), t
    return "not proved", "no point of large enough order in %d tries" % tries, tries


# ---------------------------------------------------------------- parameter samplers
def sample(kind, rng, big=True):
    if kind in ("spiral", "mirror"):
        while True:
            a, b = rng.randrange(1, 400), rng.randrange(1, 400)
            L = rng.choice([2, 4, 8, 16, 32, 64] if big else [2, 4, 8])
            c = rng.choice([(1, 0), (1, 0), (1, 1), (0, 2), (-2, 2), (2, 1), (3, -2)])
            f = {"kind": kind, "a": a, "b": b, "L": L, "c": c}
            if c == (1, 0) and (a - b) % 2:
                continue
            return f
    if kind == "step":
        return {"kind": "step", "a": rng.randrange(-60, 400), "b": rng.randrange(1, 400),
                "m": rng.choice(range(2, 25 if big else 6))}
    return {"kind": "eisenstein", "a": rng.randrange(-300, 300), "b": rng.randrange(1, 300),
            "L": rng.choice([2, 3, 4, 6, 8, 12, 16, 24, 32, 48] if big else [2, 3, 4, 6])}


KINDS = ["spiral", "mirror", "step", "eisenstein"]


# ---------------------------------------------------------------- checks
def legendre_count(N, A, B):
    """#E(F_N) for a prime N by the character sum."""
    tot = N + 1
    for x in range(N):
        v = (x * x * x + A * x + B) % N
        if v:
            tot += 1 if pow(v, (N - 1) // 2, N) == 1 else -1
    return tot


def check_twists(rng, per_kind):
    """For small primes N of each form: count the points of every twist by brute force and compare with the units'
    orders, and check that m0 is among them."""
    out = {}
    for kind in KINDS:
        done = agree = has_m0 = 0
        seen = set()
        guard = 0
        while done < per_kind and guard < 200000:
            guard += 1
            if kind in ("spiral", "mirror"):
                f = {"kind": kind, "a": rng.randrange(1, 30), "b": rng.randrange(1, 30), "L": rng.choice([2, 4]),
                     "c": rng.choice([(1, 0), (1, 1), (0, 2), (2, 1)])}
            elif kind == "step":
                f = {"kind": "step", "a": rng.randrange(-8, 12), "b": rng.randrange(1, 12), "m": rng.choice([2, 3])}
            else:
                f = {"kind": kind, "a": rng.randrange(-12, 12), "b": rng.randrange(1, 12), "L": rng.choice([2, 3, 4])}
            N = int(form_N(f))
            key = (kind, N)
            if N < 50 or N > 120000 or key in seen or not gmpy2.is_prime(N):
                continue
            seen.add(key)
            g = 2
            while True:                                     # a generator of F_N^*
                if all(pow(g, (N - 1) // p, N) != 1 for p in factor_small(N - 1)):
                    break
                g += 1
            if kind == "eisenstein":
                orders = sorted(legendre_count(N, 0, pow(g, i, N)) for i in range(6))
            else:
                orders = sorted(legendre_count(N, pow(g, i, N), 0) for i in range(4))
            m0 = 1
            for q, e in form_order(f).items():
                m0 *= q ** e
            done += 1
            agree += orders == [int(v) for v in units_orders(f, N)]
            has_m0 += m0 in orders
        out[kind] = (done, agree, has_m0)
    return out


def check_primes(rng, per_kind, big=True):
    out = {}
    for kind in KINDS:
        proved = notp = comp = 0
        tries, min_ratio, maxdig, mindig = [], 9.0, 0, 10 ** 9
        seen = set()
        while proved + notp + comp < per_kind:
            f = sample(kind, rng, big)
            N = form_N(f)
            key = (kind, int(N))
            if N < 10 ** 6 or key in seen or not gmpy2.is_prime(N):
                continue
            seen.add(key)
            verdict, cert, t = prove(f, rng=rng)
            if verdict == "proved":
                proved += 1
                tries.append(t)
                s = 1
                for q, e in cert["factors"].items():
                    s *= q ** e
                min_ratio = min(min_ratio, math.log(s) / math.log(int(N)))
                d = len(str(N))
                maxdig, mindig = max(maxdig, d), min(mindig, d)
            elif verdict == "composite":
                comp += 1
                print("ANOMALY: prime declared composite", f, cert)
            else:
                notp += 1
                print("  not proved:", f, cert)
        out[kind] = dict(proved=proved, not_proved=notp, composite=comp, mean_tries=sum(tries) / max(1, len(tries)),
                         max_tries=max(tries or [0]), min_log_s_over_log_N=round(min_ratio, 3),
                         digits=(mindig, maxdig))
    return out


def check_composites(rng, per_kind, tries):
    """Composite N of each form: the prover (all twists reached through random points) must never give an accepted
    certificate. Also: whenever [m0]P = O by chance, the descent's certificate is put to the checker."""
    out = {}
    for kind in KINDS:
        n = accepted = said_comp = notp = fermat_psp = small_factor = 0
        seen = set()
        while n < per_kind:
            f = sample(kind, rng, big=False)
            N = form_N(f)
            key = (kind, int(N))
            if N < 10 ** 4 or key in seen or gmpy2.is_prime(N):
                continue
            seen.add(key)
            n += 1
            if gmpy2.powmod(2, N - 1, N) == 1:
                fermat_psp += 1
            if any(N % p == 0 for p in range(2, 1000) if gmpy2.is_prime(p)):
                small_factor += 1
            verdict, cert, _ = prove(f, tries=tries, rng=rng)
            if verdict == "proved":
                accepted += 1
                print("FAILURE: composite accepted", f, cert)
            elif verdict == "composite":
                said_comp += 1
            else:
                notp += 1
        out[kind] = dict(composites=n, accepted=accepted, found_composite=said_comp, not_proved=notp,
                         fermat2_pseudoprimes=fermat_psp, with_factor_below_1000=small_factor)
    return out


def point_order_mod_p(P, A, p, order):
    """The order of P on y^2 = x^3 + A x + B over F_p (p prime), given the group order."""
    fac = factor_small(order)
    m = order
    for q in fac:
        while m % q == 0 and ec_mul(m // q, P, A, p) is None:
            m //= q
    return m


def forge_attempts(rng, count):
    """Adversarial certificates for composite N whose prime factors are small enough to count points: m is chosen so
    that [m]P = O really holds modulo N (the lcm of P's orders modulo each prime factor, times p^(k-1) for prime
    powers). The real checker must refuse every one; the same checker without the size bound shows what the bound
    stops."""
    primes = [p for p in range(7, 2500) if gmpy2.is_prime(p)]
    spsp = [2047, 3277, 4033, 4681, 8321, 15841, 29341, 42799, 49141, 52633, 65281, 74665, 80581, 85489, 88357,
            90751, 104653, 130561, 196093, 220729, 233017, 252601, 253241, 256999, 271951, 280601, 314821, 357761,
            390937, 458989, 476971, 486737]                 # strong pseudoprimes to base 2 (OEIS A001262, start)
    carmichael = [561, 1105, 1729, 2465, 2821, 6601, 8911, 10585, 15841, 29341, 41041, 46657, 52633, 62745, 63973,
                  75361, 101101, 115921, 126217, 162401, 172081, 188461, 252601, 278545, 294409, 314821, 334153]
    res = {"tried": 0, "refused": 0, "accepted": 0, "accepted_without_bound": 0, "reasons": {}, "by_type": {}}

    def one(N, ps, typ):
        N = mpz(N)
        if gmpy2.gcd(N, 6) != 1:
            return
        for _ in range(4):
            x, y, A = mpz(rng.randrange(1, int(N))), mpz(rng.randrange(1, int(N))), mpz(rng.randrange(0, int(N)))
            B = (y * y - x * x * x - A * x) % N
            if gmpy2.gcd((4 * A ** 3 + 27 * B * B) % N, N) != 1:
                continue
            m = 1
            try:
                for p, k in ps.items():
                    Pp = (x % p, y % p)
                    o = point_order_mod_p(Pp, A % p, p, legendre_count(p, int(A % p), int(B % p)))
                    m = m * o // math.gcd(m, o)
                    m *= p ** (k - 1)
            except Composite:
                continue
            fac = factor_small(m)
            if not fac:
                continue
            cert = {"A": int(A), "B": int(B), "x": int(x), "y": int(y), "factors": fac}
            ok, why = verify_N(N, cert)
            ok2, _ = verify_N(N, cert, use_bound=False)
            res["tried"] += 1
            bt = res["by_type"].setdefault(typ, [0, 0, 0])
            bt[0] += 1
            if ok:
                res["accepted"] += 1
                bt[1] += 1
                print("FAILURE: forged certificate accepted", N, cert)
            else:
                res["refused"] += 1
                key = why.split(":")[0] if why.startswith("composite") else why.split(" is")[0][:40]
                res["reasons"][key] = res["reasons"].get(key, 0) + 1
            if ok2:
                res["accepted_without_bound"] += 1
                bt[2] += 1

    for _ in range(count):
        p, r = rng.choice(primes), rng.choice(primes)
        if p != r:
            one(p * r, {p: 1, r: 1}, "p*r")
        p = rng.choice(primes[:150])
        one(p * p, {p: 2}, "p^2")
        p = rng.choice(primes[:40])
        one(p ** 3, {p: 3}, "p^3")
        p, r = rng.choice(primes[:300]), rng.choice(primes)
        q = rng.choice(primes[:60])
        if len({p, q, r}) == 3:
            one(p * q * r, {p: 1, q: 1, r: 1}, "p*q*r")
    for N in sorted(set(spsp + carmichael)):
        one(N, factor_small(N), "pseudoprime")
    return res


def forge_equal_orders(rng, count):
    """The strongest forgery: N = p*r (or p*q*r) and, by the Chinese remainder theorem, a curve and point whose order
    is the same n modulo every prime factor. Then the arithmetic modulo N never meets a zero divisor, [n]P = O and
    [n/q]P is affine for every q | n: every condition holds except the size bound. The checker must refuse all of
    them, and only because of the bound; the checker without the bound accepts them."""
    primes = [p for p in range(11, 3000) if gmpy2.is_prime(p)]
    res = {"tried": 0, "accepted": 0, "accepted_without_bound": 0, "refused_by_bound": 0, "refused_other": 0,
           "largest_s_over_bound": 0.0, "close_pairs": 0}

    def table(p, draws):
        t = {}
        for _ in range(draws):
            A, x, y = rng.randrange(p), rng.randrange(p), rng.randrange(p)
            B = (y * y - x * x * x - A * x) % p
            if (4 * A ** 3 + 27 * B * B) % p == 0:
                continue
            n = point_order_mod_p((mpz(x), mpz(y)), mpz(A), p, legendre_count(p, A, B))
            t.setdefault(n, (A, B, x, y))
        return t

    for i in range(count):
        if i % 3 == 2:                                       # nearly equal factors: the bound is tightest there
            p = rng.choice(primes[100:])
            r = int(gmpy2.next_prime(p + rng.randrange(1, 40)))
            ps = [p, r]
            res["close_pairs"] += 1
        elif i % 3 == 1:
            ps = sorted(set(rng.sample(primes[:120], 3)))
        else:
            ps = sorted(set(rng.sample(primes, 2)))
        tabs = [table(p, 150) for p in ps]
        common = set(tabs[0])
        for t in tabs[1:]:
            common &= set(t)
        common.discard(1)
        if not common:
            continue
        n = max(common)
        N = mpz(1)
        for p in ps:
            N *= p
        vals = []
        for j in range(4):
            v, mod = 0, 1
            for p, t in zip(ps, tabs):
                c = t[n][j]
                v = int(v + mod * ((c - v) * pow(mod, -1, p) % p))
                mod *= p
            vals.append(v % int(N))
        cert = {"A": vals[0], "B": vals[1], "x": vals[2], "y": vals[3], "factors": factor_small(n)}
        ok, why = verify_N(N, cert)
        ok2, _ = verify_N(N, cert, use_bound=False)
        res["tried"] += 1
        res["accepted"] += ok
        res["accepted_without_bound"] += ok2
        if ok:
            print("FAILURE: forged certificate accepted", N, cert)
        elif why.startswith("s does not exceed"):
            res["refused_by_bound"] += 1
        else:
            res["refused_other"] += 1
        bound = (float(N) ** 0.25 + 1) ** 2
        res["largest_s_over_bound"] = max(res["largest_s_over_bound"], round(n / bound, 4))
    return res


def search_form_pseudoprimes(rng, draws):
    """Composite N of the forms that pass Fermat's test to base 2 (the hardest composites for a probable-prime test),
    each then put to the prover with many points."""
    found = []
    for _ in range(draws):
        kind = rng.choice(KINDS)
        if kind in ("spiral", "mirror"):
            f = {"kind": kind, "a": rng.randrange(1, 40), "b": rng.randrange(1, 40), "L": rng.choice([2, 4]),
                 "c": rng.choice([(1, 0), (1, 1), (0, 2)])}
        elif kind == "step":
            f = {"kind": "step", "a": rng.randrange(-20, 40), "b": rng.randrange(1, 40), "m": rng.choice([2, 3])}
        else:
            f = {"kind": kind, "a": rng.randrange(-40, 40), "b": rng.randrange(1, 40), "L": rng.choice([2, 3, 4])}
        N = form_N(f)
        if N > 10 ** 4 and N % 2 and not gmpy2.is_prime(N) and gmpy2.powmod(2, N - 1, N) == 1:
            if all(form_N(g) != N for g in found):
                found.append(f)
    out = {"found": len(found), "accepted": 0, "found_composite": 0, "not_proved": 0, "examples": []}
    for f in found:
        v, c, _ = prove(f, tries=200, rng=rng)
        out["accepted"] += v == "proved"
        out["found_composite"] += v == "composite"
        out["not_proved"] += v == "not proved"
        if len(out["examples"]) < 6:
            out["examples"].append((f["kind"], int(form_N(f))))
    return out


def pi_of(f):
    """The element pi of norm N (section 3 of the notes) as (p0, p1): p0 + p1*i, or p0 + p1*w for the Eisenstein form."""
    k = f["kind"]
    if k == "eisenstein":
        w = e_pow((f["a"], f["b"]), f["L"])
        return w[0], w[1] + 1
    if k == "step":
        w = (mpz(1), mpz(0))
        for j in range(f["m"]):
            w = g_mul(w, (mpz(f["a"] + j), mpz(f["b"])))
        t = 1
    else:
        w = g_mul((mpz(f["c"][0]), mpz(f["c"][1])), g_pow((f["a"], f["b"]), f["L"]))
        t = 1 if k == "spiral" else -1
    return 1 - t * w[1], t * w[0]


def twist_rule(rng, per_kind):
    """Which residue class the right twist lies in, seen from proved certificates. With the image r of i (or of w)
    modulo N fixed by pi = 0, the class of the twist is chi = D^((N-1)/4) (Gaussian, D = -A) or (4B)^((N-1)/6)
    (Eisenstein), a power r^k (Gaussian) or (-r)^k (Eisenstein). If k is the same for every case of a form, the prover
    can pick the twist with one exponentiation instead of trial points. Observed only; the proof never relies on it."""
    out = {}
    for kind in KINDS:
        ks, n, seen = {}, 0, set()
        while n < per_kind:
            f = sample(kind, rng, big=False)
            if kind in ("spiral", "mirror") and f["L"] < 4:
                f["L"] = 4
            N = form_N(f)
            if N < 10 ** 6 or int(N) in seen or not gmpy2.is_prime(N):
                continue
            seen.add(int(N))
            v, c, _ = prove(f, rng=rng)
            if v != "proved":
                continue
            n += 1
            p0, p1 = pi_of(f)
            r = (-p0) * gmpy2.invert(p1, N) % N
            if kind == "eisenstein":
                chi = gmpy2.powmod(4 * c["B"], (N - 1) // 6, N)
                gen, order = (-r) % N, 6
            else:
                chi = gmpy2.powmod(-c["A"] % N, (N - 1) // 4, N)
                gen, order = r, 4
            k = next(e for e in range(order) if gmpy2.powmod(gen, e, N) == chi)
            # The prediction from the point-count formulas (notes, section 3.3): with u the unit that makes u*pi
            # primary, the right class has chi = image of u (Gaussian) or of -w*u (Eisenstein).
            if kind == "eisenstein":
                units = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
                u = next(u for u in units if (lambda v: v[0] % 3 == 2 and v[1] % 3 == 0)(e_mul(u, (p0, p1))))
                pred = e_mul((0, -1), u)                    # -w * u
                img = (pred[0] + pred[1] * r) % N
            else:
                units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
                u = next(u for u in units if (lambda v: (v[0] - 1 + v[1]) % 4 == 0 and (v[1] - v[0] + 1) % 4 == 0)
                         (g_mul(u, (p0, p1))))
                img = (u[0] + u[1] * r) % N
            out.setdefault("prediction agrees", {}).setdefault(kind, [0, 0])
            out["prediction agrees"][kind][0] += 1
            out["prediction agrees"][kind][1] += img == chi
            tag = k
            if kind in ("spiral", "mirror"):
                cz = g_mul(f["c"], g_pow((f["a"], f["b"]), f["L"]))
                tag = (k, "(1+i)^3 | c*z^L" if (cz[0] % 4 == 0 and cz[1] % 4 == 0) or
                       ((cz[0] - cz[1]) % 4 == 0 and (cz[0] + cz[1]) % 4 == 0) else "not")
            ks[tag] = ks.get(tag, 0) + 1
        out[kind] = ks
    return out


def check_axis(rng, per_kind):
    """On the real axis (b = 0) the group is far from cyclic and its exponent is about sqrt(N): the bound cannot be met,
    so the prover must report 'not proved' (these numbers belong to the N - 1 kinds)."""
    out = {}
    for kind in KINDS:
        res, n, seen = {}, 0, set()
        while n < per_kind:
            f = sample(kind, rng, big=False)
            f["b"] = 0
            if kind in ("spiral", "mirror"):
                f["c"] = (1, 0)
                f["a"] = f["a"] | 1 if f["a"] % 2 else f["a"]
            if kind == "step":
                f["a"] = abs(f["a"]) + 1
            N = form_N(f)
            if N < 10 ** 5 or int(N) in seen or not gmpy2.is_prime(N):
                continue
            seen.add(int(N))
            n += 1
            v, _, _ = prove(f, tries=24, rng=rng)
            res[v] = res.get(v, 0) + 1
        out[kind] = res
    return out


def check_spoiled(rng, count):
    """Valid certificates with one field changed: every change must be refused, unless the changed certificate is
    itself a correct certificate of a prime (then acceptance is right, and it is counted apart)."""
    res = {"changes": 0, "refused": 0, "accepted_and_N_prime": 0, "accepted_and_N_composite": 0}
    certs = []
    while len(certs) < count:
        kind = KINDS[len(certs) % 4]
        f = sample(kind, rng, big=False)
        N = form_N(f)
        if N < 10 ** 6 or not gmpy2.is_prime(N):
            continue
        v, c, _ = prove(f, rng=rng)
        if v == "proved":
            certs.append(c)
    for c in certs:
        muts = []
        for k in ("A", "B", "x", "y"):
            for d in (1, -1):
                d2 = dict(c)
                d2[k] = c[k] + d
                muts.append(d2)
        for k in [k for k in c["form"] if k != "kind"]:
            d2 = dict(c)
            d2["form"] = dict(c["form"])
            v = c["form"][k]
            d2["form"][k] = (v[0] + 1, v[1]) if isinstance(v, tuple) else (v * 2 if k == "L" else v + 1)
            muts.append(d2)
        fac = c["factors"]
        for q in fac:
            for de in (1, -1):
                d2 = dict(c)
                d2["factors"] = dict(fac)
                d2["factors"][q] = fac[q] + de
                if d2["factors"][q] == 0:
                    del d2["factors"][q]
                muts.append(d2)
            d2 = dict(c)
            d2["factors"] = dict(fac)
            e = d2["factors"].pop(q)
            d2["factors"][int(gmpy2.next_prime(q))] = d2["factors"].get(int(gmpy2.next_prime(q)), 0) + e
            muts.append(d2)
        d2 = dict(c)
        d2["factors"] = dict(fac)
        d2["factors"][9] = 1                                  # a composite "prime"
        muts.append(d2)
        d2 = dict(c)
        d2["form"] = dict(c["form"])
        d2["form"]["kind"] = {"spiral": "mirror", "mirror": "spiral", "step": "spiral",
                              "eisenstein": "spiral"}[c["form"]["kind"]]
        d2["form"].setdefault("L", 2)
        d2["form"].setdefault("c", (1, 0))
        muts.append(d2)
        for d2 in muts:
            res["changes"] += 1
            try:
                N = form_N(d2["form"])
                ok, _ = verify_N(N, {k: (v % N if k in ("A", "B", "x", "y") else v) for k, v in d2.items()})
            except (ValueError, KeyError):
                ok = False
            if not ok:
                res["refused"] += 1
            elif gmpy2.is_prime(N):
                res["accepted_and_N_prime"] += 1
            else:
                res["accepted_and_N_composite"] += 1
                print("FAILURE: spoiled certificate of a composite accepted", d2)
    return res


# ---------------------------------------------------------------- rough cost
def jac_dbl(X, Y, Z, A, N):
    YY = Y * Y % N
    S = 4 * X * YY % N
    ZZ = Z * Z % N
    M = (3 * X * X + A * ZZ * ZZ) % N
    X3 = (M * M - 2 * S) % N
    return X3, (M * (S - X3) - 8 * YY * YY) % N, 2 * Y * Z % N


def jac_madd(X, Y, Z, x2, y2, N):
    ZZ = Z * Z % N
    H = (x2 * ZZ - X) % N
    R = (y2 * ZZ * Z - Y) % N
    HH = H * H % N
    HHH = HH * H % N
    V = X * HH % N
    X3 = (R * R - HHH - 2 * V) % N
    return X3, (R * (V - X3) - Y * HHH) % N, Z * H % N


def timing(digits_list, rng):
    """One scalar multiplication by s ~ N (Jacobian coordinates, no inversion) against one Fermat test, both GMP."""
    rows = []
    for d in digits_list:
        a, b = 1234567, 7654321
        L = 1
        while L * math.log10(a * a + b * b) < d:
            L *= 2
        N = form_N({"kind": "spiral", "a": a, "b": b, "L": L, "c": (1, 0)})
        nd = len(str(N))
        t0 = time.perf_counter()
        gmpy2.powmod(3, N - 1, N)
        tf = time.perf_counter() - t0
        x, y = mpz(rng.randrange(1, int(N))), mpz(rng.randrange(1, int(N)))
        A = (y * y - x * x * x) * gmpy2.invert(x, N) % N
        s = mpz(a * a + b * b) ** L
        t0 = time.perf_counter()
        R = (x, y, mpz(1))
        for bit in bin(s)[3:]:
            R = jac_dbl(*R, A, N)
            if bit == "1":
                R = jac_madd(*R, x, y, N)
        te = time.perf_counter() - t0
        rows.append((nd, round(tf, 2), round(te, 2), round(te / tf, 1)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=20261210)
    ap.add_argument("--timing", action="store_true", help="also time 1,000, 5,000 and 20,000 digits")
    ap.add_argument("--extra", action="store_true", help="only the twist-rule and real-axis observations")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    q = args.quick
    t0 = time.perf_counter()
    if args.extra:
        print("7. class of the right twist, k with chi = r^k (Gaussian) or (-r)^k (Eisenstein):")
        for k, v in twist_rule(rng, 30 if q else 200).items():
            print("   %-10s %s" % (k, v))
        print("8. primes on the real axis (b = 0): prover verdicts")
        for k, v in check_axis(rng, 10 if q else 40).items():
            print("   %-10s %s" % (k, v))
        print("seconds: %.0f" % (time.perf_counter() - t0))
        return
    print("1. twist orders by brute-force point counting:")
    for k, v in check_twists(rng, 10 if q else 60).items():
        print("   %-10s primes %d, multiset of orders = {Norm(1 - u*pi)}: %d, m0 among them: %d" % (k, *v))
    print("2. primes proved:")
    for k, v in check_primes(rng, 20 if q else 300).items():
        print("   %-10s %s" % (k, v))
    print("3. composites of the forms (prover, %d random points each):" % (16 if q else 48))
    for k, v in check_composites(rng, 20 if q else 300, 16 if q else 48).items():
        print("   %-10s %s" % (k, v))
    print("4. forged certificates for composites with true [m]P = O:")
    print("  ", forge_attempts(rng, 20 if q else 400))
    print("4b. forged certificates with equal point orders modulo every prime factor (only the bound can refuse):")
    print("  ", forge_equal_orders(rng, 60 if q else 900))
    print("4c. base-2 Fermat pseudoprimes of the forms, prover with 200 random points each:")
    print("  ", search_form_pseudoprimes(rng, 20000 if q else 400000))
    print("5. spoiled certificates:")
    print("  ", check_spoiled(rng, 8 if q else 60))
    if args.timing:
        print("6. cost: (digits, Fermat s, scalar multiplication by s s, ratio)")
        print("  ", timing([1000, 5000, 20000], rng))
    print("seconds: %.0f" % (time.perf_counter() - t0))


if __name__ == "__main__":
    main()
