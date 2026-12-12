"""T11 (Python part): tests of the independent certificate checker software/recheck_cert.py.
Plain asserts; run as a script:  python tests/test_recheck.py

Every check is run in each arithmetic of the checker: GMP (through gmpy2, when this Python has it), Python's own
integers by `--no-gmp`, and Python's own integers because gmpy2 cannot be imported (blocked in the child process).
The verdicts and the messages must be the same in all of them, and the checker names the arithmetic it used on
its error stream. This file itself needs no gmpy2: its numbers are found with its own Miller-Rabin test.

Good certificates are written here from finds found in this test. Each must pass with `OK`. For the twin format a
changed K, a wrong a, a wrong x and K >= 2^m must each give `FAIL <file>: <reason>` and a non-zero exit, and so must
a certificate whose a and x meet their Jacobi conditions while one side is composite (only the Proth power or the
LLR chain can catch that). For the other formats a certificate with one field changed (each x or a of the K*2^m
kinds; the q list, each a and the Morrison P and Q of the base kinds; each field of roof, gm-norm and em-norm; the
point of a spiral certificate) must fail the same way."""
import ast
import math
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import gmpy2  # noqa: F401  (only to know whether the GMP arithmetic can be tested here)

    HAVE_GMPY2 = True
except ImportError:
    HAVE_GMPY2 = False

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)  # the digit count of a find past 4,300 digits

ROOT = Path(__file__).resolve().parent.parent
CHECKER = ROOT / "software" / "recheck_cert.py"

# The arithmetics: GMP, Python integers asked for, and Python integers because gmpy2 is missing.
MODES = (["gmp"] if HAVE_GMPY2 else []) + ["no-gmp", "absent"]
BLOCK = "import runpy, sys; sys.modules['gmpy2'] = None; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)


# ---------------------------------------------------------------- this file's own arithmetic
def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a, r = a % n, 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def is_prime(n):
    """Miller-Rabin to the first 20 prime bases (exact below 3.3e24, a probable-prime test above)."""
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in SMALL:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_of(v):
    out, d = [], 2
    while d * d <= v:
        if v % d == 0:
            out.append(d)
            while v % d == 0:
                v //= d
        d += 1
    return out + ([v] if v > 1 else [])


def lucas_u(k, P, Q, n):
    """U_k(P, Q) mod n by the doubling of (U_k, U_(k+1))."""
    u, u1 = 0, 1
    for bit in bin(k)[2:]:
        # (U_2k, U_2k+1) from (U_k, U_k+1): U_2k = U_k (2 U_k+1 - P U_k), U_2k+1 = U_k+1^2 - Q U_k^2.
        u, u1 = u * (2 * u1 - P * u) % n, (u1 * u1 - Q * u * u) % n
        if bit == "1":
            u, u1 = u1, (P * u1 - Q * u) % n
    return u


# ---------------------------------------------------------------- running the checker
def command(mode, files):
    if mode == "gmp":
        return [sys.executable, str(CHECKER), *files]
    if mode == "no-gmp":
        return [sys.executable, str(CHECKER), "--no-gmp", *files]
    return [sys.executable, "-c", BLOCK, str(CHECKER), *files]


def run(*files, mode="gmp"):
    r = subprocess.run(command(mode, list(map(str, files))), capture_output=True, text=True)
    return r.returncode, r.stdout.strip().splitlines(), r.stderr


def run_all(*files):
    """The checker in every arithmetic; the exit code and the lines must be the same in each."""
    first = None
    for mode in MODES:
        code, lines, err = run(*files, mode=mode)
        if first is None:
            first = (code, lines)
        assert (code, lines) == first, (mode, code, lines, first, err)
    return first


def expect_ok(*files):
    code, lines = run_all(*files)
    assert code == 0, (code, lines)
    assert lines == [f"OK {f}" for f in files], lines


def expect_fail(tmp, name, text, reason=None):
    f = tmp / f"{name}.txt"
    f.write_text(text, encoding="utf-8")
    code, lines = run_all(f)
    assert code != 0, (name, code, lines)
    assert len(lines) == 1 and lines[0].startswith(f"FAIL {f}: "), (name, lines)
    why = lines[0][len(f"FAIL {f}: "):]
    assert why.strip(), name
    if reason is not None:
        assert reason in why, (name, why)
    return why


class Refusals:
    """Spoiled certificates gathered and run through the checker together (one run per arithmetic): each must give
    its own FAIL line, with `reason` in it when one is given."""

    def __init__(self, tmp, prefix):
        self.tmp, self.prefix, self.items = tmp, prefix, []

    def add(self, name, text, reason=None):
        f = self.tmp / f"{self.prefix}_{len(self.items)}.txt"
        f.write_text(text, encoding="utf-8")
        self.items.append((name, f, reason))

    def check(self):
        code, lines = run_all(*(f for _, f, _ in self.items))
        assert code == 1 and len(lines) == len(self.items), (code, lines)
        out = {}
        for (name, f, reason), line in zip(self.items, lines):
            assert line.startswith(f"FAIL {f}: "), (name, line)
            why = line[len(f"FAIL {f}: "):]
            assert why.strip(), name
            if reason is not None:
                assert reason in why, (name, why)
            out[name] = why
        return out


# ---------------------------------------------------------------- the twin format and the K*2^m kinds
def twin(m, k, step):
    """First K = k, k + step, ... with K*2^m - 1 and K*2^m + 1 both prime."""
    while True:
        n = k << m
        if is_prime(n - 1) and is_prime(n + 1):
            return k
        k += step


def smallest_a(q):
    return next(a for a in range(3, 10 ** 6) if jacobi(a, q) == -1)


def smallest_x(p):
    return next(x for x in range(3, 10 ** 6) if jacobi(x - 2, p) == 1 and jacobi(x + 2, p) == -1)


def wrong_a(q):
    return next(a for a in range(3, 10 ** 6) if jacobi(a, q) != -1)


def wrong_x(p):
    return next(x for x in range(3, 10 ** 6) if not (jacobi(x - 2, p) == 1 and jacobi(x + 2, p) == -1))


def cert_text(K, m, a, x, digits=None):
    q = (K << m) + 1
    if digits is None:
        digits = len(str(q))
    return (
        "format = kt-cert-1\n"
        f"K = {K}\n"
        f"m = {m}\n"
        f"minus = K*2^m-1 prime by LLR (Rodseth), x = {x}\n"
        f"plus = K*2^m+1 prime by Proth, a = {a}\n"
        f"digits = {digits}\n"
        "found = 2026-12-06T12:00:00Z\n"
        "seconds = 0.01\n"
        "program = kt 0.1.0\n"
    )


# The members of the kinds with kt-cert-2 certificates, as (shift j, sign).
KINDS2 = {
    "riesel": [(0, -1)],
    "proth": [(0, 1)],
    "sophie": [(0, -1), (1, -1)],
    "cunningham2": [(0, 1), (1, 1)],
    "twin-sophie": [(0, -1), (0, 1), (1, -1)],
    "chain3": [(0, -1), (1, -1), (2, -1)],
    "chain3-2": [(0, 1), (1, 1), (2, 1)],
    "bitwin": [(0, -1), (0, 1), (1, -1), (1, 1)],
}


def cert2_text(kind, K, m, tags=None, digits=None):
    """A kt-cert-2 certificate of `kind` for K, m: each member's smallest x or a unless `tags` gives them."""
    lines, largest = [], 0
    for i, (j, sign) in enumerate(KINDS2[kind]):
        n = (K << (m + j)) + sign
        largest = max(largest, n)
        tag = tags[i] if tags else (smallest_x(n) if sign < 0 else smallest_a(n))
        label = "K*2^" + ("m" if j == 0 else f"(m+{j})") + ("-1" if sign < 0 else "+1")
        proof = "prime by LLR (Rodseth), x = " if sign < 0 else "prime by Proth, a = "
        lines.append(f"member = {label} {proof}{tag}\n")
    if digits is None:
        digits = len(str(largest))
    return (
        f"format = kt-cert-2\nkind = {kind}\nK = {K}\nm = {m}\n"
        + "".join(lines)
        + f"digits = {digits}\nfound = 2026-12-10T12:00:00Z\nseconds = 0.01\nprogram = kt 0.1.0\n"
    )


def first_find(kind, m, k=3):
    """First odd K >= k below 2^m whose members of `kind` are all prime."""
    for K in range(k, 1 << m, 2):
        if all(is_prime((K << (m + j)) + sign) for j, sign in KINDS2[kind]):
            return K
    raise AssertionError(f"no {kind} below 2^{m}")


def test_checker_is_independent():
    tree = ast.parse(CHECKER.read_text(encoding="utf-8"))
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {n.name.split(".")[0] for n in node.names}
        elif isinstance(node, ast.ImportFrom):
            mods.add((node.module or "").split(".")[0])
    assert mods <= {"sys", "math", "gmpy2"}, mods


def test_arithmetic_is_named(tmp):
    """The checker says on its error stream which arithmetic it used; `--no-gmp` and a missing gmpy2 give Python's
    integers, the default with gmpy2 gives GMP; with no file named it still exits 2."""
    K, m, a, x = good_pairs()[0]
    f = tmp / "named.txt"
    f.write_text(cert_text(K, m, a, x), encoding="utf-8")
    for mode in MODES:
        code, lines, err = run(f, mode=mode)
        assert code == 0 and lines == [f"OK {f}"], (mode, code, lines, err)
        if mode == "gmp":
            assert "arithmetic: GMP (gmpy2" in err, (mode, err)
        else:
            assert "arithmetic: Python integers (no GMP" in err, (mode, err)
        if mode == "absent":
            assert "gmpy2 is not installed" in err, err
    for mode in MODES:
        code, lines, err = run(mode=mode)
        assert code == 2, (mode, code, lines, err)


def test_kinds2(tmp):
    """Good certificates of each kind of K*2^m -/+ 1 pass (members at m + 1 and m + 2 included); a sophie
    certificate whose second member is composite (K = 3, m = 4: 47 and 95 = 5*19) fails, and so does a bi-twin
    certificate with its members out of order."""
    files = []
    for kind in KINDS2:
        for m in (20, 64):
            f = tmp / f"{kind}_{m}.txt"
            f.write_text(cert2_text(kind, first_find(kind, m), m), encoding="utf-8")
            files.append(f)
    expect_ok(*files)
    p = 3 << 4
    x0 = smallest_x(p - 1)
    composite = next(x for x in range(3, 10 ** 6) if jacobi(x - 2, (p << 1) - 1) == 1 and jacobi(x + 2, (p << 1) - 1) == -1)
    expect_fail(tmp, "sophie_composite", cert2_text("sophie", 3, 4, [x0, composite]), "LLR")
    good = cert2_text("bitwin", first_find("bitwin", 20), 20).splitlines(keepends=True)
    swapped = good[:4] + [good[5], good[4]] + good[6:]
    expect_fail(tmp, "bitwin_order", "".join(swapped), "does not read")


def test_kinds2_one_field(tmp):
    """For riesel, proth, cunningham2, twin-sophie, chain3, chain3-2 and bitwin at m = 64: each member's x or a
    replaced by one that fails its conditions (and by 2) is refused, and so are another K, another m and another
    digit count."""
    r = Refusals(tmp, "one")
    files = []
    for kind in ("riesel", "proth", "cunningham2", "twin-sophie", "chain3", "chain3-2", "bitwin"):
        m = 64
        K = first_find(kind, m)
        nums = [(K << (m + j)) + sign for j, sign in KINDS2[kind]]
        tags = [smallest_x(n) if s < 0 else smallest_a(n) for n, (_, s) in zip(nums, KINDS2[kind])]
        f = tmp / f"one_{kind}.txt"
        f.write_text(cert2_text(kind, K, m, tags), encoding="utf-8")
        files.append(f)
        for i, (n, (_, s)) in enumerate(zip(nums, KINDS2[kind])):
            for bad in (wrong_x(n) if s < 0 else wrong_a(n), 2):
                t = list(tags)
                t[i] = bad
                r.add(f"{kind} member {i} tag {bad}", cert2_text(kind, K, m, t), "Jacobi" if bad >= 3 else None)
        r.add(f"{kind} K", cert2_text(kind, K + 2, m, tags))
        r.add(f"{kind} m", cert2_text(kind, K, m + 1, tags))
        r.add(f"{kind} digits", cert2_text(kind, K, m, tags, len(str(max(nums))) + 1), "digits")
    expect_ok(*files)
    return r.check()


def good_pairs():
    """(K, m, a, x) for a few twins: K odd at m = 100, 3 | K at m = 64, and the tiny pair 11, 13 (K = 3, m = 2)."""
    out = []
    for m, k, step in ((100, 1, 2), (64, 3, 6), (2, 3, 2)):
        K = twin(m, k, step)
        p = (K << m) - 1
        out.append((K, m, smallest_a(p + 2), smallest_x(p)))
    return out


def test_good(tmp):
    files = []
    for i, (K, m, a, x) in enumerate(good_pairs()):
        f = tmp / f"good{i}.txt"
        f.write_text(cert_text(K, m, a, x), encoding="utf-8")
        files.append(f)
    expect_ok(*files)


def test_large(tmp):
    """A find of more than 4,300 digits (Python's default limit for turning an integer into text): 3*2^20909+1,
    a Proth prime of 6,295 digits, passes in every arithmetic, and with a wrong a it fails in every one."""
    K, m = 3, 20909
    q = (K << m) + 1
    f = tmp / "large.txt"
    a = smallest_a(q)
    f.write_text(cert2_text("proth", K, m, [a]), encoding="utf-8")
    expect_ok(f)
    expect_fail(tmp, "large_bad", cert2_text("proth", K, m, [wrong_a(q)]), "Jacobi")


def test_bad(tmp):
    reasons = {}
    for K, m, a, x in good_pairs():
        p = (K << m) - 1
        q = p + 2
        # Changed K (digit count kept as for the true K, a and x kept): any check may catch it.
        reasons[f"changed K, m = {m}"] = expect_fail(tmp, f"k{m}", cert_text(K + 2, m, a, x, len(str(q))))
        reasons[f"wrong a, m = {m}"] = expect_fail(tmp, f"a{m}", cert_text(K, m, wrong_a(q), x), "Jacobi(a/Q)")
        reasons[f"wrong x, m = {m}"] = expect_fail(tmp, f"x{m}", cert_text(K, m, a, wrong_x(p)), "Jacobi conditions")
        big = (1 << m) + 1
        reasons[f"K >= 2^m, m = {m}"] = expect_fail(tmp, f"big{m}", cert_text(big, m, a, x), "not below 2^m")
    # One side composite while a and x both meet their Jacobi conditions, so only the power test or the LLR
    # chain can catch it.
    for m in (100, 64):
        K = 1
        while True:
            n = K << m
            p, q = n - 1, n + 1
            if is_prime(q) and not is_prime(p) and p % 3 and p % 5:
                break
            K += 2
        reasons[f"P composite, m = {m}"] = expect_fail(tmp, f"llr{m}", cert_text(K, m, smallest_a(q), smallest_x(p)), "LLR")
        K = 1
        while True:
            n = K << m
            p, q = n - 1, n + 1
            if is_prime(p) and not is_prime(q) and q % 3 and math.isqrt(q) ** 2 != q:
                break
            K += 2
        reasons[f"Q composite, m = {m}"] = expect_fail(tmp, f"proth{m}", cert_text(K, m, smallest_a(q), smallest_x(p)), "Proth")
    # Digits other than ASCII 0-9 (str.isdigit accepts them): a FAIL line, not a traceback.
    K, m, a, x = good_pairs()[0]
    good = cert_text(K, m, a, x)
    wide = str(K).translate({ord(c): 0xFF10 + int(c) for c in "0123456789"})  # fullwidth digits
    reasons["K in fullwidth digits"] = expect_fail(tmp, "uni_k", good.replace(f"K = {K}", f"K = {wide}"), "K is not")
    reasons["m with a superscript digit"] = expect_fail(tmp, "uni_m", good.replace(f"m = {m}", f"m = {m}²"), "m is not")
    # A good and a bad file together: one OK line, one FAIL line, non-zero exit.
    g = tmp / "mix_good.txt"
    g.write_text(cert_text(K, m, a, x), encoding="utf-8")
    b = tmp / "mix_bad.txt"
    b.write_text(cert_text(K, m, a, x).replace("kt-cert-1", "kt-cert-0"), encoding="utf-8")
    code, lines = run_all(g, b)
    assert code == 1 and lines[0] == f"OK {g}" and lines[1].startswith(f"FAIL {b}: "), (code, lines)
    return reasons


# ---------------------------------------------------------------- the base kinds
BASE_LABEL = {"G": "b^(2^n)+1", "P": "b^(2^n)-b^(2^(n-1))+1", "M": "b^(2^n)-b^(2^(n-1))-1"}
BASE_KINDS = {"gfermat": "G", "cyclo-plus": "P", "cyclo-minus": "M", "cyclo": "PM"}


def base_value(m, b, n):
    x = b ** (2 ** (n - 1))
    return {"G": x * x + 1, "P": x * x - x + 1, "M": x * x - x - 1}[m]


def pocklington_witness(N, qs):
    return [(q, next(a for a in range(2, 10 ** 4) if pow(a, N - 1, N) == 1 and math.gcd(pow(a, (N - 1) // q, N) - 1, N) == 1)) for q in qs]


def morrison_pq(N, qs):
    for Q in range(2, 50):
        for P in range(1, 50):
            D = P * P - 4 * Q
            if jacobi(D, N) == -1 and math.gcd(Q * D, N) == 1 and lucas_u(N + 1, P, Q, N) == 0:
                if all(math.gcd(lucas_u((N + 1) // q, P, Q, N), N) == 1 for q in qs):
                    return P, Q
    raise AssertionError("no P, Q")


def base_proof(m, b, n):
    """The member line's proof part: a list of (q, a), or (P, Q)."""
    N = base_value(m, b, n)
    if m == "M":
        return morrison_pq(N, sorted(set(primes_of(b) + primes_of(b - 1) + primes_of(b + 1))))
    return pocklington_witness(N, primes_of(b))


def base_text(kind, b, n, proofs, digits=None):
    lines = []
    for m, pr in zip(BASE_KINDS[kind], proofs):
        if m == "M":
            lines.append(f"member = {BASE_LABEL[m]} prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = {pr[0]}, Q = {pr[1]}\n")
        else:
            f = "b^(2^n)" if m == "G" else "b^(2^(n-1))"
            w = " ".join(f"{q}:{a}" for q, a in pr)
            lines.append(f"member = {BASE_LABEL[m]} prime by N-1 (Pocklington), F = {f}, a = {w}\n")
    if digits is None:
        digits = max(len(str(base_value(m, b, n))) for m in BASE_KINDS[kind])
    return (f"format = kt-base-cert-1\nkind = {kind}\nb = {b}\nn = {n}\n" + "".join(lines)
            + f"digits = {digits}\nfound = 2026-12-12T12:00:00Z\nseconds = 0.01\nprogram = kt 0.7.0\n")


def base_find(kind, n, start=2):
    """First b >= start whose members of `kind` at n are all prime (b with two or more primes for N-1 kinds)."""
    for b in range(start, 10 ** 7):
        if kind == "gfermat" and b % 2:
            continue
        if all(is_prime(base_value(m, b, n)) for m in BASE_KINDS[kind]) and (kind == "cyclo-minus" or len(primes_of(b)) >= 2):
            return b
    raise AssertionError(kind)


def test_base_one_field(tmp):
    """For gfermat, cyclo-plus, cyclo-minus and cyclo: the good certificate passes; with one field changed it is
    refused: a prime of F left out, one added, one replaced by another prime, each base a set to 1, the Morrison P
    or Q replaced by one with Jacobi(D/N) != -1, and another b, n or digit count."""
    r = Refusals(tmp, "base")
    files = []
    for kind, n in (("gfermat", 3), ("cyclo-plus", 4), ("cyclo-minus", 4), ("cyclo", 3)):
        b = base_find(kind, n)
        proofs = [base_proof(m, b, n) for m in BASE_KINDS[kind]]
        f = tmp / f"base_{kind}.txt"
        f.write_text(base_text(kind, b, n, proofs), encoding="utf-8")
        files.append(f)

        def bad(name, prs, reason=None, bb=b, nn=n, digits=None, kind=kind):
            r.add(f"{kind} {name}", base_text(kind, bb, nn, prs, digits), reason)

        for i, m in enumerate(BASE_KINDS[kind]):
            pr = proofs[i]
            N = base_value(m, b, n)
            if m == "M":
                P, Q = pr
                P2 = next(p for p in range(1, 10 ** 4) if jacobi(p * p - 4 * Q, N) != -1)
                Q2 = next(q for q in range(1, 10 ** 4) if jacobi(P * P - 4 * q, N) != -1)
                bad(f"P{i}", proofs[:i] + [(P2, Q)] + proofs[i + 1:], "Jacobi(D/N)")
                bad(f"Q{i}", proofs[:i] + [(P, Q2)] + proofs[i + 1:], "Jacobi(D/N)")
                continue
            other = next(q for q in range(3, 10 ** 4) if is_prime(q) and b % q)
            bad(f"q_out{i}", proofs[:i] + [pr[1:]] + proofs[i + 1:], "the q listed")
            bad(f"q_added{i}", proofs[:i] + [pr + [(other, 2)]] + proofs[i + 1:], "the q listed")
            bad(f"q_other{i}", proofs[:i] + [[(other, pr[0][1])] + pr[1:]] + proofs[i + 1:], "the q listed")
            for j in range(len(pr)):
                w = list(pr)
                w[j] = (w[j][0], 1)
                bad(f"a{i}_{j}", proofs[:i] + [w] + proofs[i + 1:], "gcd")
        bad("b", proofs, bb=b + 2)
        bad("n", proofs, nn=n + 1)
        bad("digits", proofs, "digits", digits=max(len(str(base_value(m, b, n))) for m in BASE_KINDS[kind]) + 1)
    expect_ok(*files)
    return r.check()


# ---------------------------------------------------------------- the sparse kinds
def v_of(q, x):
    e = 0
    while x % q == 0:
        x //= q
        e += 1
    return e


def sparse_text(kind, params, member, digits):
    lines = "".join(f"{k} = {v}\n" for k, v in params)
    return (f"format = kt-sparse-cert-1\nkind = {kind}\n{lines}member = {member}\ndigits = {digits}\n"
            "found = 2026-12-12T12:00:00Z\nseconds = 0.01\nprogram = kt 0.7.0\n")


def test_sparse_one_field(tmp):
    """roof (m = 64), gm-norm (p = 113) and em-norm (p = 79): the good certificate passes; each field changed is
    refused: the parameters, the sign of the member line, e by one either way, a failing base, the digit count."""
    r = Refusals(tmp, "sparse")
    bad = r.add

    # roof
    m = 64
    k = next(k for k in range(3, 10 ** 6, 3) if is_prime((1 << (2 * m)) - k * (1 << m) + 1))
    N = (1 << (2 * m)) - k * (1 << m) + 1
    e, a, d = v_of(2, N - 1), smallest_a(N), len(str(N))
    head = "2^(2m)-k*2^m+1 prime by Proth, F = 2^"
    good = sparse_text("roof", [("m", m), ("k", k)], f"{head}{e}, a = {a}", d)
    f = tmp / "roof.txt"
    f.write_text(good, encoding="utf-8")
    expect_ok(f)
    bad("roof_m", sparse_text("roof", [("m", m + 1), ("k", k)], f"{head}{e}, a = {a}", d))
    bad("roof_k", sparse_text("roof", [("m", m), ("k", k + 3)], f"{head}{e}, a = {a}", d))
    bad("roof_k_not_3", sparse_text("roof", [("m", m), ("k", k + 1)], f"{head}{e}, a = {a}", d), "not a roof")
    bad("roof_e_up", sparse_text("roof", [("m", m), ("k", k)], f"{head}{e + 1}, a = {a}", d), "power of 2")
    bad("roof_e_down", sparse_text("roof", [("m", m), ("k", k)], f"{head}{e - 1}, a = {a}", d), "power of 2")
    bad("roof_a", sparse_text("roof", [("m", m), ("k", k)], f"{head}{e}, a = {wrong_a(N)}", d), "Jacobi")
    bad("roof_digits", sparse_text("roof", [("m", m), ("k", k)], f"{head}{e}, a = {a}", d + 1), "digits")
    bad("roof_sign", sparse_text("roof", [("m", m), ("k", k)], f"2^(2m)+k*2^m+1{head[14:]}{e}, a = {a}", d), "does not read")
    # gm-norm, p = 113: N = 2^113 - 2^57 + 1
    p = 113
    N = (1 << p) - (1 << 57) + 1
    assert is_prime(N)
    e, a, d = v_of(2, N - 1), smallest_a(N), len(str(N))
    head = "2^p-2^((p+1)/2)+1 prime by Proth, F = 2^"
    good = sparse_text("gm-norm", [("p", p)], f"{head}{e}, a = {a}", d)
    f = tmp / "gm.txt"
    f.write_text(good, encoding="utf-8")
    expect_ok(f)
    bad("gm_p", sparse_text("gm-norm", [("p", 127)], f"{head}{e}, a = {a}", d))
    bad("gm_p_not_prime", sparse_text("gm-norm", [("p", 115)], f"{head}{e}, a = {a}", d), "not an odd prime")
    bad("gm_sign", sparse_text("gm-norm", [("p", p)], f"2^p+2^((p+1)/2)+1{head[17:]}{e}, a = {a}", d), "does not read")
    bad("gm_e_up", sparse_text("gm-norm", [("p", p)], f"{head}{e + 1}, a = {a}", d), "power of 2")
    bad("gm_e_down", sparse_text("gm-norm", [("p", p)], f"{head}{e - 1}, a = {a}", d), "power of 2")
    bad("gm_a", sparse_text("gm-norm", [("p", p)], f"{head}{e}, a = {wrong_a(N)}", d), "Jacobi")
    bad("gm_a1", sparse_text("gm-norm", [("p", p)], f"{head}{e}, a = 1", d), "Jacobi")
    bad("gm_digits", sparse_text("gm-norm", [("p", p)], f"{head}{e}, a = {a}", d - 1), "digits")
    # em-norm, p = 79: N = 3^79 + 3^40 + 1
    p = 79
    N = 3 ** p + 3 ** 40 + 1
    assert is_prime(N)
    e, d = v_of(3, N - 1), len(str(N))
    a = next(a for a in range(2, 1000) if a != 3 and pow(a, (N - 1) // 3, N) != 1)
    residue = next(r for r in range(2, 1000) if r != 3 and pow(r, (N - 1) // 3, N) == 1)
    head = "3^p+3^((p+1)/2)+1 prime by Pocklington, F = 3^"
    good = sparse_text("em-norm", [("p", p)], f"{head}{e}, a = {a}", d)
    f = tmp / "em.txt"
    f.write_text(good, encoding="utf-8")
    expect_ok(f)
    bad("em_p", sparse_text("em-norm", [("p", 83)], f"{head}{e}, a = {a}", d))
    bad("em_sign", sparse_text("em-norm", [("p", p)], f"3^p-3^((p+1)/2)+1{head[17:]}{e}, a = {a}", d), "does not read")
    bad("em_e", sparse_text("em-norm", [("p", p)], f"{head}{e + 1}, a = {a}", d), "power of 3")
    bad("em_a3", sparse_text("em-norm", [("p", p)], f"{head}{e}, a = 3", d), "not a base")
    bad("em_a_residue", sparse_text("em-norm", [("p", p)], f"{head}{e}, a = {residue}", d), "c^2 + c + 1")
    bad("em_digits", sparse_text("em-norm", [("p", p)], f"{head}{e}, a = {a}", d + 1), "digits")
    return r.check()


# ---------------------------------------------------------------- the spiral kinds (certificates written by kt 0.4.0)
GSPIRAL = """format = kt-cm-cert-1
kind = gspiral
L = 32
a = 34893
b = 35023
A = 2630200780053610474158953295018817733769442542081274510266455452321347367656354872674460521891045504226027155773800318883656684900945297476874834910353046614296364096272103944942141695446177218147918404520825584396620430544161680729003986671285273733438838798595182371069864864875542080581497515933696
B = 0
x = 4
y = 617581621607697456735476279496697837155031680810187994754378356639654222519851701752638324491704586551182796916755942071296029689047784029429537825249679364944011348823980533836489984393977369574389508695346232397198008309696823383986223176761758525505175675776229890942049078096298502859900993031712
s = 2^16 5581^32 218969^32
digits = 301
found = 2026-12-11T01:04:03Z
seconds = 0.0442034
program = kt 0.4.0
"""
ESPIRAL = """format = kt-cm-cert-1
kind = espiral
L = 48
a = 1199
b = 1432
A = 0
B = 121
x = 2
y = 693133611950647978170588885523146517228284003527755438046480344104342363648425486090917415725163332010494135490048701270979121873446349164937378449151797992266119905740815483487928423398549889460247640470353493132987861229460598041233378883950484543909440538944460951393576977524102121923221982662094
s = 3^24 61^48 9679^48
digits = 300
found = 2026-12-11T01:04:05Z
seconds = 0.0585703
program = kt 0.4.0
"""


def test_spiral(tmp):
    """Two spiral certificates pass in every arithmetic; another x (off the curve), another a, and s with one
    exponent lowered are refused in every one."""
    r = Refusals(tmp, "spiral")
    files = []
    for name, text in (("gspiral", GSPIRAL), ("espiral", ESPIRAL)):
        f = tmp / f"{name}.txt"
        f.write_text(text, encoding="utf-8")
        files.append(f)
        lines = text.splitlines(keepends=True)
        x_line = next(i for i, l in enumerate(lines) if l.startswith("x = "))
        a_line = next(i for i, l in enumerate(lines) if l.startswith("a = "))
        s_line = next(i for i, l in enumerate(lines) if l.startswith("s = "))
        x = int(lines[x_line][4:])
        a = int(lines[a_line][4:])
        r.add(f"{name} x", "".join(lines[:x_line] + [f"x = {x + 1}\n"] + lines[x_line + 1:]), "curve")
        r.add(f"{name} a", "".join(lines[:a_line] + [f"a = {a + 2}\n"] + lines[a_line + 1:]))
        s = lines[s_line][4:].split()
        q, e = s[-1].split("^")
        s[-1] = f"{q}^{int(e) - 1}"
        r.add(f"{name} s", "".join(lines[:s_line] + [f"s = {' '.join(s)}\n"] + lines[s_line + 1:]))
    expect_ok(*files)
    return r.check()


if __name__ == "__main__":
    print("arithmetics:", ", ".join(MODES))
    test_checker_is_independent()
    reasons = {}
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        test_arithmetic_is_named(tmp)
        test_good(tmp)
        test_kinds2(tmp)
        reasons.update(test_bad(tmp))
        reasons.update(test_kinds2_one_field(tmp))
        reasons.update(test_base_one_field(tmp))
        reasons.update(test_sparse_one_field(tmp))
        reasons.update(test_spiral(tmp))
        test_large(tmp)
    for k, v in reasons.items():
        print(f"  {k}: {v}")
    print(
        f"PASS T11 recheck_cert ({', '.join(MODES)}): good certificates of every format OK with the same lines in "
        f"each arithmetic; {len(reasons)} certificates with one field changed or a composite member refused"
    )
