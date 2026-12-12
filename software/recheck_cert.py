"""Independent re-check of kt twin-prime certificates (format kt-cert-1), of the certificates of the other
kinds of K*2^m -/+ 1 (format kt-cert-2: kinds riesel, proth, sophie, cunningham2, twin-sophie, chain3, chain3-2 and
bitwin), of the kinds built on powers of a base b (format kt-base-cert-1: gfermat, cyclo-plus, cyclo-minus,
cyclo), of the sparse kinds (format kt-sparse-cert-1: roof, gm-norm, em-norm) and of the spiral kinds (format
kt-cm-cert-1: gspiral, gspiral-mirror, gmult, espiral).

    python software/recheck_cert.py [--no-gmp] FILE...

For each file prints `OK <file>` or `FAIL <file>: <reason>`; exits 1 if any file fails, 2 on usage error. Says on
the error stream which arithmetic it used: GMP through gmpy2 by default, or Python's own integers with --no-gmp or
when gmpy2 is not installed (no GMP at all, so the check does not rest on the library the program proves with;
slower at large sizes; the same verdicts and messages). Uses only the standard library, gmpy2 when present, and its
own code (nothing from generator/ or software/).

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

A kt-cm-cert-1 certificate (the spiral kinds) gives the form's parameters L, a, b (and j for gmult), a curve
y^2 = x^3 + Ax + B, a point (x, y) and the factored s = q1^e1 q2^e2 ... . N is computed here from the parameters:
z = a + bi with i^2 = -1, N = |z^L - i|^2 (gspiral), |z^L + i|^2 (gspiral-mirror), |(1+i)^j z^L - i|^2 (gmult); or
z = a + bw with w^2 = -1 - w, N = Norm(z^L + w) with Norm(x + yw) = x^2 - xy + y^2 (espiral). The parameters must be
in range: L a power of 2 up to 2^24 (espiral also 3*2^k up to 3*2^23), 1 <= j <= 64 for gmult (no j otherwise),
|a|, |b| < 2^31, a = b mod 2 for gspiral and its mirror, 2 <= Norm(z) < 2^63. Then (Goldwasser-Kilian): gcd(N, 6) =
1; A, B, x, y in [0, N); the point on the curve; gcd(4A^3 + 27B^2, N) = 1; the q increasing, none repeated, every
exponent >= 1, each q proved prime (trial division below 10^12, else the strong test to the 13 prime bases 2 to 41
below psi_13 = 3317044064679887385961981; q at or above psi_13 refused); s <= 4N (judged from the sizes first);
s > (N^(1/4) + 1)^2, tested as r = isqrt(s) >= 2 and (r - 1)^4 > N; and, in affine arithmetic modulo N where every
denominator must be a unit and two points with equal x must have equal or opposite y: with R the product of the q,
T = [s/R]P, then [R/q]T is not the zero point for every q and [R]T is. Every malformed field, error or exception is
a refusal.
"""
import math
import sys

try:
    import gmpy2
except ImportError:  # no GMP here: Python's own integers do every computation
    gmpy2 = None


# ---------------------------------------------------------------- the arithmetic
# Every computation below goes through these six names. With GMP they are gmpy2's; with --no-gmp (or when gmpy2 is
# not installed) they are Python's own integers and functions and the Jacobi symbol written here, so that a
# certificate can be checked with no GMP at all. The verdicts and messages are the same in both.
def py_jacobi(a, n):
    """The Jacobi symbol (a/n) for odd n > 0, by quadratic reciprocity."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("the Jacobi symbol needs an odd positive n")
    a, r = a % n, 1
    while a:
        t = (a & -a).bit_length() - 1  # a = 2^t * odd
        a >>= t
        if t % 2 and n % 8 in (3, 5):
            r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def set_arithmetic(use_gmp):
    """GMP (gmpy2) when use_gmp and gmpy2 is installed, else Python's integers; returns the words for the output."""
    global mpz, jacobi, powmod, gcd, invert, isqrt
    if use_gmp and gmpy2 is not None:
        mpz, jacobi, powmod, gcd, invert, isqrt = gmpy2.mpz, gmpy2.jacobi, gmpy2.powmod, gmpy2.gcd, gmpy2.invert, gmpy2.isqrt
        return f"GMP (gmpy2 {gmpy2.version()})"
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # digit counts of numbers past 4,300 digits
    mpz, jacobi, powmod, gcd, isqrt = int, py_jacobi, pow, math.gcd, math.isqrt

    def invert(x, n):  # bound to the global name by the declaration above
        return pow(x, -1, n)

    return "Python integers (no GMP" + ("; gmpy2 is not installed)" if gmpy2 is None else ")")


ARITHMETIC = set_arithmetic(True)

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
    if x < 3 or jacobi(x - 2, P) != 1 or jacobi(x + 2, P) != -1:
        raise Bad(f"Jacobi conditions ((x-2)/P) = 1, ((x+2)/P) = -1 fail for x = {x}")
    u = lucas_v(K, x, P)
    for _ in range(m - 2):
        u = (u * u - 2) % P
    if u != 0:
        raise Bad("LLR: u_(m-2) is not 0 mod P")


def check_plus(Q, a):
    if a < 3 or jacobi(a, Q) != -1:
        raise Bad(f"Jacobi(a/Q) is not -1 for a = {a}")
    if powmod(a, (Q - 1) // 2, Q) != Q - 1:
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
                if powmod(a, N - 1, N) != 1:
                    raise Bad(f"a^(N-1) is not 1 for a = {a}")
                if gcd(powmod(a, (N - 1) // q, N) - 1, N) != 1:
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
            if jacobi(D, N) != -1 or gcd(Q * D, N) != 1:
                raise Bad("Jacobi(D/N) is not -1 or gcd(QD, N) is not 1")
            if lucas_u(N + 1, P, Q, N) != 0:
                raise Bad("U_(N+1) is not 0 mod N")
            primes = sorted(set(small_primes_of(b) + small_primes_of(b - 1) + small_primes_of(b + 1)))
            for q in primes:
                if gcd(lucas_u((N + 1) // q, P, Q, N), N) != 1:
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
    c = powmod(a, (N - 1) // 3, N)
    if (c * c + c + 1) % N != 0:
        raise Bad("c = a^((N-1)/3) does not have c^2 + c + 1 = 0 mod N")
    if powmod(c, 3, N) != 1:
        raise Bad("a^(N-1) is not 1 mod N")
    if gcd(c - 1, N) != 1:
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
    if a < 3 or jacobi(a, N) != -1:
        raise Bad(f"Jacobi(a/N) is not -1 for a = {a}")
    if powmod(a, (N - 1) // 2, N) != N - 1:
        raise Bad("Proth: a^((N-1)/2) is not -1 mod N")
    if len(str(N)) != int(integer(vals["digits"], "digits")):
        raise Bad(f"digits = {vals['digits']} but N has {len(str(N))}")


# ---------------------------------------------------------------- kt-cm-cert-1 (the spiral kinds)
CM_KINDS = ("gspiral", "gspiral-mirror", "gmult", "espiral")
PSI13 = mpz(3317044064679887385961981)


def cm_digits(s, what):
    if not (s.isascii() and s.isdigit()) or (len(s) > 1 and s[0] == "0"):
        raise Bad(f"{what} is not a plain non-negative integer: {ascii(s)}")
    return mpz(s)


def cm_signed(s, what):
    neg = s.startswith("-")
    body = s[1:] if neg else s
    v = cm_digits(body, what)
    if neg and v == 0:
        raise Bad(f"{what} is -0")
    return -v if neg else v


def cm_prime(q):
    """The certificate's rule: trial division below 10^12, the 13-base strong test below psi_13, else refused."""
    q = mpz(q)
    if q < 2:
        return False
    if q < 10**12:
        if q % 2 == 0:
            return q == 2
        d = 3
        while d * d <= q:
            if q % d == 0:
                return False
            d += 2
        return True
    if q >= PSI13:
        return False
    d, t = q - 1, 0
    while d % 2 == 0:
        d //= 2
        t += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(mpz(a), d, q)
        if x == 1 or x == q - 1:
            continue
        for _ in range(t - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


def cm_value(kind, L, a, b, j):
    """N of the form, by the ring arithmetic written here."""
    def gm(u, v):
        return u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0]

    def em(u, v):
        return u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0] - u[1] * v[1]

    mul = em if kind == "espiral" else gm
    r, base, e = (mpz(1), mpz(0)), (mpz(a), mpz(b)), L
    while e:
        if e & 1:
            r = mul(r, base)
        base = mul(base, base)
        e >>= 1
    if kind == "espiral":
        x, y = r[0], r[1] + 1
        return x * x - x * y + y * y
    if kind == "gmult":
        c = (mpz(1), mpz(0))
        for _ in range(j):
            c = gm(c, (mpz(1), mpz(1)))
        r = gm(c, r)
    t = 1 if kind == "gspiral-mirror" else -1
    return r[0] * r[0] + (r[1] + t) * (r[1] + t)


class CmComposite(Exception):
    pass


def cm_add(P, Q, A, N):
    if P is None:
        return Q
    if Q is None:
        return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2:
        if (y1 + y2) % N == 0:
            return None
        if y1 != y2:
            raise CmComposite("two points with equal x and y neither equal nor opposite")
        num, den = (3 * x1 * x1 + A) % N, (2 * y1) % N
    else:
        num, den = (y2 - y1) % N, (x2 - x1) % N
    if gcd(den, N) != 1:
        raise CmComposite("a denominator is not a unit mod N")
    lam = num * invert(den, N) % N
    x3 = (lam * lam - x1 - x2) % N
    return x3, (lam * (x1 - x3) - y1) % N


def cm_mul(k, P, A, N):
    R = None
    if k <= 0 or P is None:
        return None
    for bit in bin(k)[2:]:
        R = cm_add(R, R, A, N)
        if bit == "1":
            R = cm_add(R, P, A, N)
    return R


def cm_verify_n(N, A, B, x, y, factors):
    """The theorem's hypotheses for N; raises Bad with the reason when one fails."""
    N, A, B, x, y = mpz(N), mpz(A), mpz(B), mpz(x), mpz(y)
    if N < 5 or gcd(N, 6) != 1:
        raise Bad("N is below 5 or shares a factor with 6")
    if not all(0 <= v < N for v in (A, B, x, y)):
        raise Bad("A, B, x and y must lie in [0, N)")
    if (y * y - x * x * x - A * x - B) % N != 0:
        raise Bad("the point is not on the curve")
    if gcd(4 * A * A * A + 27 * B * B, N) != 1:
        raise Bad("4A^3 + 27B^2 is not prime to N")
    if not factors:
        raise Bad("s has no factors")
    low, prev = 0, None
    for q, e in factors:
        if e < 1:
            raise Bad("an exponent is below 1")
        if prev is not None and q <= prev:
            raise Bad("the factors of s must be increasing, none repeated")
        prev = q
        low += e * max(0, int(mpz(q).bit_length()) - 1)
        if low > N.bit_length() + 2:
            raise Bad("s is larger than 4N")
    s, R = mpz(1), mpz(1)
    for q, e in factors:
        if not cm_prime(q):
            raise Bad(f"{q} is not proved prime by the certificate's rule")
        s *= mpz(q) ** int(e)
        R *= q
        if s > 4 * N:
            raise Bad("s is larger than 4N")
    r = isqrt(s)
    if not (r >= 2 and (r - 1) ** 4 > N):
        raise Bad("s does not exceed (N^(1/4) + 1)^2")
    try:
        T = cm_mul(s // R, (x, y), A, N)
        for q, _ in factors:
            if cm_mul(R // q, T, A, N) is None:
                raise Bad(f"[s/{q}]P is the zero point")
        if cm_mul(R, T, A, N) is not None:
            raise Bad("[s]P is not the zero point")
    except CmComposite as e:
        raise Bad(f"N is composite: {e}")


def check_cm(text):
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
    if kind not in CM_KINDS:
        raise Bad(f"unknown kind {kind!r}")
    keys = ["format", "kind", "L", "a", "b", "A", "B", "x", "y", "s", "digits", "found", "seconds", "program"]
    if kind == "gmult":
        keys.append("j")
    if set(vals) != set(keys):
        raise Bad(f"the keys of a {kind} certificate are {', '.join(keys)}")
    if vals["format"] != "kt-cm-cert-1":
        raise Bad(f"format is {vals['format']!r}")
    L = int(cm_digits(vals["L"], "L"))
    a, b = cm_signed(vals["a"], "a"), cm_signed(vals["b"], "b")
    j = int(cm_digits(vals["j"], "j")) if kind == "gmult" else 0
    pow2 = L >= 1 and L & (L - 1) == 0 and L <= 2**24
    if kind == "espiral":
        if not (pow2 or (L % 3 == 0 and L // 3 >= 1 and (L // 3) & (L // 3 - 1) == 0 and L // 3 <= 2**23)):
            raise Bad(f"L = {L} is not 2^k or 3*2^k in range")
    elif not pow2:
        raise Bad(f"L = {L} is not a power of 2 from 1 to 2^24")
    if kind == "gmult" and not 1 <= j <= 64:
        raise Bad(f"j = {j} is not from 1 to 64")
    if abs(a) >= 2**31 or abs(b) >= 2**31:
        raise Bad("a or b is out of range")
    if kind in ("gspiral", "gspiral-mirror") and (a - b) % 2:
        raise Bad("a and b must be both even or both odd")
    nz = a * a - a * b + b * b if kind == "espiral" else a * a + b * b
    if nz < 2 or nz >= 2**63:
        raise Bad("Norm(z) must be from 2 to below 2^63")
    secs = vals["seconds"]
    try:
        fs = float(secs)
    except ValueError:
        raise Bad(f"bad seconds {secs!r}")
    if fs != fs or fs < 0 or fs == float("inf"):
        raise Bad(f"bad seconds {secs!r}")
    factors = []
    if not vals["s"]:
        raise Bad("s has no factors")
    for item in vals["s"].split(" "):
        if item.count("^") != 1:
            raise Bad(f"bad factor {item!r}")
        q, e = item.split("^")
        factors.append((cm_digits(q, "q"), int(cm_digits(e, "e"))))
    N = cm_value(kind, L, a, b, j)
    if len(str(N)) != int(cm_digits(vals["digits"], "digits")):
        raise Bad(f"digits = {vals['digits']} but N has {len(str(N))}")
    cm_verify_n(N, *(cm_digits(vals[k], k) for k in ("A", "B", "x", "y")), factors)


def check(text):
    if any(line.strip() == "format = kt-cm-cert-1" for line in text.splitlines()):
        return check_cm(text)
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
    if a < 3 or jacobi(a, Q) != -1:
        raise Bad(f"Jacobi(a/Q) is not -1 for a = {a}")
    if x < 3 or jacobi(x - 2, P) != 1 or jacobi(x + 2, P) != -1:
        raise Bad(f"Jacobi conditions ((x-2)/P) = 1, ((x+2)/P) = -1 fail for x = {x}")
    if powmod(a, (Q - 1) // 2, Q) != Q - 1:
        raise Bad("Proth: a^((Q-1)/2) is not -1 mod Q")
    u = lucas_v(K, x, P)
    for _ in range(m - 2):
        u = (u * u - 2) % P
    if u != 0:
        raise Bad("LLR: u_(m-2) is not 0 mod P")


def main(argv):
    global ARITHMETIC
    use_gmp = "--no-gmp" not in argv
    argv = [a for a in argv if a != "--no-gmp"]
    if not argv:
        print(next(line.strip() for line in __doc__.splitlines() if "FILE..." in line), file=sys.stderr)
        return 2
    ARITHMETIC = set_arithmetic(use_gmp)
    print(f"arithmetic: {ARITHMETIC}", file=sys.stderr)
    failed = False
    for name in argv:
        try:
            with open(name, encoding="utf-8") as f:
                check(f.read())
            print(f"OK {name}")
        except Exception as e:  # every error is a refusal, never a pass
            print(f"FAIL {name}: {e if isinstance(e, Bad) else type(e).__name__ + ': ' + str(e)}")
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
