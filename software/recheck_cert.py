"""Independent re-check of kt twin-prime certificates (format kt-cert-1), of the certificates of the other
kinds of K*2^m -/+ 1 (format kt-cert-2: kinds riesel, proth, sophie, cunningham2, twin-sophie, chain3, chain3-2 and
bitwin), of the kinds built on powers of a base b (format kt-base-cert-1: gfermat, cyclo-plus, cyclo-minus,
cyclo) and of the sparse kinds (format kt-sparse-cert-1: roof, gm-norm, em-norm).

    python software/recheck_cert.py FILE...

For each file prints `OK <file>` or `FAIL <file>: <reason>`; exits 1 if any file fails, 2 on usage error.
Uses only gmpy2 and the standard library, and its own code (nothing from generator/ or software/).

Checks, for P = K*2^m - 1 and Q = K*2^m + 1:
  * K odd, 1 <= K < 2^m, m >= 2, and the digit count of Q;
  * Proth: Jacobi(a/Q) = -1 with a >= 3, and a^((Q-1)/2) = -1 (mod Q)  =>  Q prime;
  * LLR (Rodseth 1994): x >= 3 with Jacobi((x-2)/P) = 1 and Jacobi((x+2)/P) = -1; u0 = V_K(x, 1) mod P,
    u <- u^2 - 2 (mod P) m - 2 times, and the result is 0  =>  P prime.
V_K is computed here by powers of the 2x2 matrix [[x, -1], [1, 0]] (V_{n+1} = x V_n - V_{n-1}), a method
written separately from the Lucas ladder in the Rust program.

A kt-cert-2 certificate names its kind and has one `member` line per member, K*2^m-1 (LLR, x) or K*2^m+1
(Proth, a), or K*2^(m+j)-1 or K*2^(m+j)+1 for a member at m + j; the members must be the kind's, in its order,
each is checked as above on its own number K*2^(m+j) -/+ 1 (with m + j in place of m), and `digits` is the digit
count of the largest member.

A kt-base-cert-1 certificate (kinds gfermat, cyclo-plus, cyclo-minus, cyclo) gives b and n; with x = b^(2^(n-1))
the members are b^(2^n)+1, N+ = x^2 - x + 1 and N- = x^2 - x - 1. Everything is derived here from b and n:
  * b^(2^n)+1 and N+ by N - 1 (Pocklington): F = b^(2^n) and F = x, F divides N - 1 and F^2 > N; the q listed
    must be exactly the primes of b (found here by trial division); for each q with its base a:
    a^(N-1) = 1 (mod N) and gcd(a^((N-1)/q) - 1, N) = 1;
  * N- by N + 1 (Morrison): F = x(b^2 - 1), F divides N + 1 and (F - 1)^2 > N; with the certificate's P and Q,
    D = P^2 - 4Q: Jacobi(D/N) = -1, gcd(QD, N) = 1, U_(N+1) = 0 (mod N) and gcd(U_((N+1)/q), N) = 1 for every
    prime q of b, b - 1 and b + 1. U_k is computed by powers of the 2x2 matrix [[P, -Q], [1, 0]].

A kt-sparse-cert-1 certificate (kinds roof, gm-norm and em-norm) gives the parameters and one member line:
  * roof: m and k with m >= 2, k a multiple of 3, 3 <= k < 2^m and k < 2^62; N = 2^(2m) - k*2^m + 1;
  * gm-norm: p, an odd prime below 2^31 (checked here by trial division); N = 2^p - s*2^((p+1)/2) + 1 with
    s = +1 for p = 1 or 7 mod 8 and s = -1 for p = 3 or 5 mod 8 (the norm of (1+i)^p - 1); the member line must
    carry that sign;
and for both: F = 2^e with e the exact power of 2 in N - 1 (the line's e must be it), F^2 > N, a >= 3 with
Jacobi(a/N) = -1, and a^((N-1)/2) = -1 (mod N) (Proth's theorem); and the digit count of N.
  * em-norm: p, a prime from 5 to below 2^31 (trial division); N is computed here as the norm x^2 - xy + y^2 of
    (1 - w)^p - 1 = x + yw in the Eisenstein integers (w^2 = -1 - w; the power by repeated squaring), and must
    equal 3^p - s*3^((p+1)/2) + 1 with s = +1 for p = 1 or 11 mod 12 and s = -1 for p = 5 or 7 mod 12; the member
    line must carry that sign and read "prime by Pocklington, F = 3^e, a = A". Then (Pocklington's theorem with
    the single prime 3): e is the exact power of 3 in N - 1, F = 3^e, F^2 > N, 3 does not divide N, A >= 2,
    A != 3, A < N; c = A^((N-1)/3) mod N has c^2 + c + 1 = 0 (mod N), c^3 = 1 (mod N), i.e. A^(N-1) = 1, and
    gcd(c - 1, N) = 1; and the digit count of N.
"""
import sys

import gmpy2
from gmpy2 import mpz

FORMAT = "kt-cert-1"
MINUS = "K*2^m-1 prime by LLR (Rodseth), x = "
PLUS = "K*2^m+1 prime by Proth, a = "
KEYS = ("format", "K", "m", "minus", "plus", "digits", "found", "seconds", "program")


class Bad(Exception):
    pass


def parse(text):
    vals = {}
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if " = " not in line:
            raise Bad(f"bad line {line!r}")
        key, val = line.split(" = ", 1)
        if key not in KEYS:
            raise Bad(f"unknown key {key!r}")
        if key in vals:
            raise Bad(f"repeated key {key!r}")
        vals[key] = val
    for key in KEYS:
        if key not in vals:
            raise Bad(f"missing key {key!r}")
    if vals["format"] != FORMAT:
        raise Bad(f"format is {vals['format']!r}, not {FORMAT}")
    for key, prefix in (("minus", MINUS), ("plus", PLUS)):
        if not vals[key].startswith(prefix):
            raise Bad(f"{key} line does not read {prefix!r}")

    def integer(s, what):
        # ASCII digits only: str.isdigit also accepts other digits ("²", "１"), which mpz then refuses.
        if not (s.isascii() and s.isdigit()):
            raise Bad(f"{what} is not a non-negative integer: {ascii(s)}")
        return mpz(s)

    return {
        "K": integer(vals["K"], "K"),
        "m": int(integer(vals["m"], "m")),
        "x": integer(vals["minus"][len(MINUS):], "x"),
        "a": integer(vals["plus"][len(PLUS):], "a"),
        "digits": int(integer(vals["digits"], "digits")),
    }


def mat_mul(A, B, n):
    return (
        ((A[0][0] * B[0][0] + A[0][1] * B[1][0]) % n, (A[0][0] * B[0][1] + A[0][1] * B[1][1]) % n),
        ((A[1][0] * B[0][0] + A[1][1] * B[1][0]) % n, (A[1][0] * B[0][1] + A[1][1] * B[1][1]) % n),
    )


def lucas_v(k, x, n):
    """V_k(x, 1) mod n via M^k with M = [[x, -1], [1, 0]]: (V_{k+1}, V_k) = M^k (V_1, V_0) = M^k (x, 2)."""
    result = ((mpz(1), mpz(0)), (mpz(0), mpz(1)))
    base = ((x % n, (n - 1) % n), (mpz(1) % n, mpz(0)))
    e = mpz(k)
    while e > 0:
        if e & 1:
            result = mat_mul(result, base, n)
        base = mat_mul(base, base, n)
        e >>= 1
    # Second row of M^k times (x, 2) gives V_k.
    return (result[1][0] * x + result[1][1] * 2) % n


# The members of each kind with kt-cert-2 certificates, as (exponent label, sign).
KINDS2 = {
    "riesel": [("m", "-")],
    "proth": [("m", "+")],
    "sophie": [("m", "-"), ("(m+1)", "-")],
    "cunningham2": [("m", "+"), ("(m+1)", "+")],
    "twin-sophie": [("m", "-"), ("m", "+"), ("(m+1)", "-")],
    "chain3": [("m", "-"), ("(m+1)", "-"), ("(m+2)", "-")],
    "chain3-2": [("m", "+"), ("(m+1)", "+"), ("(m+2)", "+")],
    "bitwin": [("m", "-"), ("m", "+"), ("(m+1)", "-"), ("(m+1)", "+")],
}
KEYS2 = ("format", "kind", "K", "m", "digits", "found", "seconds", "program")
PROOF = {"-": "prime by LLR (Rodseth), x = ", "+": "prime by Proth, a = "}


def check_minus(P, m, x):
    """LLR of P = K*2^m - 1 with x, as in `check`; K is read from P."""
    K = (P + 1) >> m
    if x < 3 or gmpy2.jacobi(x - 2, P) != 1 or gmpy2.jacobi(x + 2, P) != -1:
        raise Bad(f"Jacobi conditions ((x-2)/P) = 1, ((x+2)/P) = -1 fail for x = {x}")
    u = lucas_v(K, x, P)
    for _ in range(m - 2):
        u = (u * u - 2) % P
    if u != 0:
        raise Bad("LLR: u_(m-2) is not 0 mod P")


def check_plus(Q, a):
    if a < 3 or gmpy2.jacobi(a, Q) != -1:
        raise Bad(f"Jacobi(a/Q) is not -1 for a = {a}")
    if gmpy2.powmod(a, (Q - 1) // 2, Q) != Q - 1:
        raise Bad("Proth: a^((Q-1)/2) is not -1 mod Q")


def check2(text):
    def integer(s, what):
        if not (s.isascii() and s.isdigit()):
            raise Bad(f"{what} is not a non-negative integer: {ascii(s)}")
        return mpz(s)

    vals, members = {}, []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if " = " not in line:
            raise Bad(f"bad line {line!r}")
        key, val = line.split(" = ", 1)
        if key == "member":
            members.append(val)
            continue
        if key not in KEYS2:
            raise Bad(f"unknown key {key!r}")
        if key in vals:
            raise Bad(f"repeated key {key!r}")
        vals[key] = val
    for key in KEYS2:
        if key not in vals:
            raise Bad(f"missing key {key!r}")
    if vals["kind"] not in KINDS2:
        raise Bad(f"unknown kind {vals['kind']!r}")
    want = KINDS2[vals["kind"]]
    if len(members) != len(want):
        raise Bad(f"kind {vals['kind']} has {len(want)} members, the certificate {len(members)}")
    K, m = integer(vals["K"], "K"), int(integer(vals["m"], "m"))
    digits = int(integer(vals["digits"], "digits"))
    if K < 1 or K % 2 == 0:
        raise Bad("K is not odd and positive")
    largest = 0
    for line, (exp, sign) in zip(members, want):
        head = f"K*2^{exp}{sign}1 {PROOF[sign]}"
        if not line.startswith(head):
            raise Bad(f"member line {line!r} does not read {head!r}")
        tag = integer(line[len(head):], "x" if sign == "-" else "a")
        e = m if exp == "m" else m + int(exp[3:-1])
        if e < 2:
            raise Bad(f"m = {e} is below 2")
        if K >= mpz(1) << e:
            raise Bad("K is not below 2^m")
        N = K * (mpz(1) << e) + (1 if sign == "+" else -1)
        largest = max(largest, N)
        if sign == "-":
            check_minus(N, e, tag)
        else:
            check_plus(N, tag)
    if len(str(largest)) != digits:
        raise Bad(f"digits = {digits} but the largest member has {len(str(largest))}")


# The base family: the members of each kind, and each member's label and proof line head.
BASE_LABEL = {
    "G": "b^(2^n)+1",
    "P": "b^(2^n)-b^(2^(n-1))+1",
    "M": "b^(2^n)-b^(2^(n-1))-1",
}
BASE_KINDS = {"gfermat": ["G"], "cyclo-plus": ["P"], "cyclo-minus": ["M"], "cyclo": ["P", "M"]}
BASE_KEYS = ("format", "kind", "b", "n", "digits", "found", "seconds", "program")
POCKLINGTON = {"G": " prime by N-1 (Pocklington), F = b^(2^n), a = ", "P": " prime by N-1 (Pocklington), F = b^(2^(n-1)), a = "}
MORRISON = " prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = "


def small_primes_of(v):
    """The distinct primes of v >= 1 by trial division."""
    out, d = [], 2
    while d * d <= v:
        if v % d == 0:
            out.append(d)
            while v % d == 0:
                v //= d
        d += 1 if d == 2 else 2
    if v > 1:
        out.append(v)
    return out


def lucas_u(k, P, Q, n):
    """U_k(P, Q) mod n: (U_(k+1), U_k) = M^k (1, 0) with M = [[P, -Q], [1, 0]]."""
    result = ((mpz(1), mpz(0)), (mpz(0), mpz(1)))
    base = ((P % n, (-Q) % n), (mpz(1) % n, mpz(0)))
    e = mpz(k)
    while e > 0:
        if e & 1:
            result = mat_mul(result, base, n)
        base = mat_mul(base, base, n)
        e >>= 1
    return result[1][0] % n


def check_base(text):
    def integer(s, what):
        if not (s.isascii() and s.isdigit()):
            raise Bad(f"{what} is not a non-negative integer: {ascii(s)}")
        return mpz(s)

    vals, members = {}, []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if " = " not in line:
            raise Bad(f"bad line {line!r}")
        key, val = line.split(" = ", 1)
        if key == "member":
            members.append(val)
            continue
        if key not in BASE_KEYS:
            raise Bad(f"unknown key {key!r}")
        if key in vals:
            raise Bad(f"repeated key {key!r}")
        vals[key] = val
    for key in BASE_KEYS:
        if key not in vals:
            raise Bad(f"missing key {key!r}")
    if vals["kind"] not in BASE_KINDS:
        raise Bad(f"unknown kind {vals['kind']!r}")
    want = BASE_KINDS[vals["kind"]]
    if len(members) != len(want):
        raise Bad(f"kind {vals['kind']} has {len(want)} members, the certificate {len(members)}")
    b, n = int(integer(vals["b"], "b")), int(integer(vals["n"], "n"))
    least = 1 if want == ["G"] else 2
    if not (2 <= b < 2**32) or not (least <= n <= 24):
        raise Bad(f"b = {b}, n = {n} out of range")
    x = mpz(b) ** (2 ** (n - 1))
    value = {"G": x * x + 1, "P": x * x - x + 1, "M": x * x - x - 1}
    largest = 0
    for line, m in zip(members, want):
        N = value[m]
        largest = max(largest, N)
        if N % 2 == 0:
            raise Bad("the member is even")
        if not line.startswith(BASE_LABEL[m]):
            raise Bad(f"member line {line!r} is not {BASE_LABEL[m]}")
        rest = line[len(BASE_LABEL[m]):]
        if m in POCKLINGTON:
            if not rest.startswith(POCKLINGTON[m]):
                raise Bad(f"member line {line!r} does not read {POCKLINGTON[m]!r}")
            F = x * x if m == "G" else x
            if (N - 1) % F != 0 or F * F <= N:
                raise Bad("F does not divide N - 1 or F^2 <= N")
            pairs = []
            for item in rest[len(POCKLINGTON[m]):].split(" "):
                if ":" not in item:
                    raise Bad(f"bad witness {item!r}")
                q, a = item.split(":", 1)
                pairs.append((integer(q, "q"), integer(a, "a")))
            if [q for q, _ in pairs] != small_primes_of(b):
                raise Bad("the q listed are not the primes of F")
            for q, a in pairs:
                if gmpy2.powmod(a, N - 1, N) != 1:
                    raise Bad(f"a^(N-1) is not 1 for a = {a}")
                if gmpy2.gcd(gmpy2.powmod(a, (N - 1) // q, N) - 1, N) != 1:
                    raise Bad(f"gcd(a^((N-1)/q) - 1, N) is not 1 for q = {q}, a = {a}")
        else:
            if not rest.startswith(MORRISON) or ", Q = " not in rest:
                raise Bad(f"member line {line!r} does not read {MORRISON!r}")
            p_text, q_text = rest[len(MORRISON):].split(", Q = ", 1)
            P, Q = integer(p_text, "P"), integer(q_text, "Q")
            F = x * (mpz(b) * b - 1)
            if (N + 1) % F != 0 or (F - 1) * (F - 1) <= N:
                raise Bad("F does not divide N + 1 or (F - 1)^2 <= N")
            D = P * P - 4 * Q
            if gmpy2.jacobi(D, N) != -1 or gmpy2.gcd(Q * D, N) != 1:
                raise Bad("Jacobi(D/N) is not -1 or gcd(QD, N) is not 1")
            if lucas_u(N + 1, P, Q, N) != 0:
                raise Bad("U_(N+1) is not 0 mod N")
            primes = sorted(set(small_primes_of(b) + small_primes_of(b - 1) + small_primes_of(b + 1)))
            for q in primes:
                if gmpy2.gcd(lucas_u((N + 1) // q, P, Q, N), N) != 1:
                    raise Bad(f"gcd(U_((N+1)/q), N) is not 1 for q = {q}")
    if len(str(largest)) != int(integer(vals["digits"], "digits")):
        raise Bad(f"digits = {vals['digits']} but the largest member has {len(str(largest))}")


SPARSE_KEYS = {"roof": ("format", "kind", "m", "k", "member", "digits", "found", "seconds", "program"),
               "gm-norm": ("format", "kind", "p", "member", "digits", "found", "seconds", "program"),
               "em-norm": ("format", "kind", "p", "member", "digits", "found", "seconds", "program")}


def eisenstein_mul(u, v):
    """(a + bw)(c + dw) with w^2 = -1 - w."""
    a, b = u
    c, d = v
    return (a * c - b * d, a * d + b * c - b * d)


def eisenstein_mersenne_norm(p):
    """Norm((1 - w)^p - 1) = x^2 - xy + y^2 for (1 - w)^p - 1 = x + yw."""
    result, base, e = (mpz(1), mpz(0)), (mpz(1), mpz(-1)), p
    while e > 0:
        if e & 1:
            result = eisenstein_mul(result, base)
        base = eisenstein_mul(base, base)
        e >>= 1
    x, y = result[0] - 1, result[1]
    return x * x - x * y + y * y


def is_small_prime(p):
    return p >= 2 and all(p % d for d in range(2, int(p**0.5) + 1))


def check_em_norm(vals, integer):
    p = int(integer(vals["p"], "p"))
    if p < 5 or p >= 2**31 or not is_small_prime(p):
        raise Bad(f"p = {p} is not a prime from 5 to below 2^31")
    s = 1 if p % 12 in (1, 11) else -1
    h = (p + 1) // 2
    N = mpz(3) ** p - s * mpz(3) ** h + 1
    if eisenstein_mersenne_norm(p) != N:
        raise Bad("3^p -/+ 3^((p+1)/2) + 1 with the sign of p is not the norm of (1 - w)^p - 1")
    label = "3^p-3^((p+1)/2)+1" if s == 1 else "3^p+3^((p+1)/2)+1"
    head = label + " prime by Pocklington, F = 3^"
    member = vals["member"]
    if not member.startswith(head) or ", a = " not in member:
        raise Bad(f"member line {member!r} does not read {head!r}...")
    e_text, a_text = member[len(head):].split(", a = ", 1)
    e, a = int(integer(e_text, "e")), integer(a_text, "a")
    t, v = N - 1, 0
    while t % 3 == 0:
        t //= 3
        v += 1
    if e != v:
        raise Bad(f"F = 3^{e}, but the power of 3 in N - 1 is 3^{v}")
    F = mpz(3) ** e
    if F * F <= N:
        raise Bad("F^2 <= N")
    if N % 3 == 0:
        raise Bad("3 divides N")
    if a < 2 or a == 3 or a >= N:
        raise Bad(f"a = {a} is not a base (2 <= a < N, a != 3)")
    c = gmpy2.powmod(a, (N - 1) // 3, N)
    if (c * c + c + 1) % N != 0:
        raise Bad("c = a^((N-1)/3) does not have c^2 + c + 1 = 0 mod N")
    if gmpy2.powmod(c, 3, N) != 1:
        raise Bad("a^(N-1) is not 1 mod N")
    if gmpy2.gcd(c - 1, N) != 1:
        raise Bad("gcd(a^((N-1)/3) - 1, N) is not 1")
    if len(str(N)) != int(integer(vals["digits"], "digits")):
        raise Bad(f"digits = {vals['digits']} but N has {len(str(N))}")


def check_sparse(text):
    def integer(s, what):
        if not (s.isascii() and s.isdigit()):
            raise Bad(f"{what} is not a non-negative integer: {ascii(s)}")
        return mpz(s)

    vals = {}
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if " = " not in line:
            raise Bad(f"bad line {line!r}")
        key, val = line.split(" = ", 1)
        if key in vals:
            raise Bad(f"repeated key {key!r}")
        vals[key] = val
    kind = vals.get("kind")
    if kind not in SPARSE_KEYS:
        raise Bad(f"unknown kind {kind!r}")
    if set(vals) != set(SPARSE_KEYS[kind]):
        raise Bad(f"the keys of a {kind} certificate are {', '.join(SPARSE_KEYS[kind])}")
    if vals["format"] != "kt-sparse-cert-1":
        raise Bad(f"format is {vals['format']!r}")
    if kind == "em-norm":
        return check_em_norm(vals, integer)
    if kind == "roof":
        m, k = int(integer(vals["m"], "m")), integer(vals["k"], "k")
        if m < 2 or m > 2**30 or k < 3 or k % 3 != 0 or k >= mpz(1) << m or k >= mpz(1) << 62:
            raise Bad(f"m = {m}, k = {k} is not a roof candidate")
        N = (mpz(1) << (2 * m)) - k * (mpz(1) << m) + 1
        label = "2^(2m)-k*2^m+1"
    else:
        p = int(integer(vals["p"], "p"))
        if p < 3 or p >= 2**31 or p % 2 == 0 or any(p % d == 0 for d in range(3, int(p**0.5) + 1, 2)):
            raise Bad(f"p = {p} is not an odd prime below 2^31")
        s = 1 if p % 8 in (1, 7) else -1
        N = (mpz(1) << p) - s * (mpz(1) << ((p + 1) // 2)) + 1
        label = "2^p-2^((p+1)/2)+1" if s == 1 else "2^p+2^((p+1)/2)+1"
    head = label + " prime by Proth, F = 2^"
    member = vals["member"]
    if not member.startswith(head) or ", a = " not in member:
        raise Bad(f"member line {member!r} does not read {head!r}...")
    e_text, a_text = member[len(head):].split(", a = ", 1)
    e, a = int(integer(e_text, "e")), integer(a_text, "a")
    t, v = N - 1, 0
    while t % 2 == 0:
        t //= 2
        v += 1
    if e != v:
        raise Bad(f"F = 2^{e}, but the power of 2 in N - 1 is 2^{v}")
    F = mpz(1) << e
    if F * F <= N:
        raise Bad("F^2 <= N")
    if a < 3 or gmpy2.jacobi(a, N) != -1:
        raise Bad(f"Jacobi(a/N) is not -1 for a = {a}")
    if gmpy2.powmod(a, (N - 1) // 2, N) != N - 1:
        raise Bad("Proth: a^((N-1)/2) is not -1 mod N")
    if len(str(N)) != int(integer(vals["digits"], "digits")):
        raise Bad(f"digits = {vals['digits']} but N has {len(str(N))}")


def check(text):
    if any(line.strip() == "format = kt-sparse-cert-1" for line in text.splitlines()):
        return check_sparse(text)
    if any(line.strip() == "format = kt-cert-2" for line in text.splitlines()):
        return check2(text)
    if any(line.strip() == "format = kt-base-cert-1" for line in text.splitlines()):
        return check_base(text)
    c = parse(text)
    K, m, a, x = c["K"], c["m"], c["a"], c["x"]
    if m < 2:
        raise Bad(f"m = {m} is below 2")
    if K < 1 or K % 2 == 0:
        raise Bad("K is not odd and positive")
    if K >= mpz(1) << m:
        raise Bad("K is not below 2^m")
    P = K * (mpz(1) << m) - 1
    Q = P + 2
    if len(str(Q)) != c["digits"]:
        raise Bad(f"digits = {c['digits']} but K*2^m+1 has {len(str(Q))}")
    if a < 3 or gmpy2.jacobi(a, Q) != -1:
        raise Bad(f"Jacobi(a/Q) is not -1 for a = {a}")
    if x < 3 or gmpy2.jacobi(x - 2, P) != 1 or gmpy2.jacobi(x + 2, P) != -1:
        raise Bad(f"Jacobi conditions ((x-2)/P) = 1, ((x+2)/P) = -1 fail for x = {x}")
    if gmpy2.powmod(a, (Q - 1) // 2, Q) != Q - 1:
        raise Bad("Proth: a^((Q-1)/2) is not -1 mod Q")
    u = lucas_v(K, x, P)
    for _ in range(m - 2):
        u = (u * u - 2) % P
    if u != 0:
        raise Bad("LLR: u_(m-2) is not 0 mod P")


def main(argv):
    if not argv:
        print(next(line.strip() for line in __doc__.splitlines() if "FILE..." in line), file=sys.stderr)
        return 2
    failed = False
    for name in argv:
        try:
            with open(name, encoding="utf-8") as f:
                check(f.read())
            print(f"OK {name}")
        except (Bad, OSError, UnicodeDecodeError) as e:
            print(f"FAIL {name}: {e}")
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
