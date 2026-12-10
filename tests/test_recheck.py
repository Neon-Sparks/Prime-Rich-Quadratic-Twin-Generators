"""T11 (Python part): tests of the independent certificate checker software/recheck_cert.py.
Plain asserts; run as a script:  python tests/test_recheck.py

Good certificates are written by hand here from twin pairs K*2^m -+ 1 found and checked with gmpy2 in this test
(independent of the Rust build). Each must pass with `OK`. A changed K, a wrong a, a wrong x and K >= 2^m must
each give `FAIL <file>: <reason>` and a non-zero exit, and so must a certificate whose a and x meet their Jacobi
conditions while one side is composite (only the Proth power or the LLR chain can catch that)."""
import ast
import subprocess
import sys
import tempfile
from pathlib import Path

import gmpy2
from gmpy2 import mpz

ROOT = Path(__file__).resolve().parent.parent
CHECKER = ROOT / "software" / "recheck_cert.py"


def twin(m, k, step):
    """First K = k, k + step, ... with K*2^m - 1 and K*2^m + 1 both prime (gmpy2 BPSW)."""
    while True:
        n = mpz(k) << m
        if gmpy2.is_prime(n - 1) and gmpy2.is_prime(n + 1):
            return mpz(k)
        k += step


def smallest_a(q):
    return next(a for a in range(3, 10 ** 6) if gmpy2.jacobi(a, q) == -1)


def smallest_x(p):
    return next(x for x in range(3, 10 ** 6) if gmpy2.jacobi(x - 2, p) == 1 and gmpy2.jacobi(x + 2, p) == -1)


def cert_text(K, m, a, x, digits=None):
    q = (mpz(K) << m) + 1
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


# The members of the kinds of two or more primes, as (shift j, sign), for kt-cert-2 certificates written here.
KINDS2 = {
    "sophie": [(0, -1), (1, -1)],
    "cunningham2": [(0, 1), (1, 1)],
    "twin-sophie": [(0, -1), (0, 1), (1, -1)],
    "chain3": [(0, -1), (1, -1), (2, -1)],
    "chain3-2": [(0, 1), (1, 1), (2, 1)],
    "bitwin": [(0, -1), (0, 1), (1, -1), (1, 1)],
}


def cert2_text(kind, K, m, tags=None):
    """A kt-cert-2 certificate of `kind` for K, m: each member's smallest x or a unless `tags` gives them."""
    lines, largest = [], 0
    for i, (j, sign) in enumerate(KINDS2[kind]):
        n = (mpz(K) << (m + j)) + sign
        largest = max(largest, n)
        tag = tags[i] if tags else (smallest_x(n) if sign < 0 else smallest_a(n))
        label = "K*2^" + ("m" if j == 0 else f"(m+{j})") + ("-1" if sign < 0 else "+1")
        proof = "prime by LLR (Rodseth), x = " if sign < 0 else "prime by Proth, a = "
        lines.append(f"member = {label} {proof}{tag}\n")
    return (
        f"format = kt-cert-2\nkind = {kind}\nK = {K}\nm = {m}\n"
        + "".join(lines)
        + f"digits = {len(str(largest))}\nfound = 2026-12-10T12:00:00Z\nseconds = 0.01\nprogram = kt 0.1.0\n"
    )


def first_find(kind, m, k=3):
    """First odd K >= k below 2^m whose members of `kind` are all prime (gmpy2 BPSW)."""
    for K in range(k, 1 << m, 2):
        if all(gmpy2.is_prime((mpz(K) << (m + j)) + sign) for j, sign in KINDS2[kind]):
            return K
    raise AssertionError(f"no {kind} below 2^{m}")


def test_kinds2(tmp):
    """Good certificates of each kind of two or more primes pass (members at m + 1 and m + 2 included); a sophie
    certificate whose second member is composite (K = 3, m = 4: 47 and 95 = 5*19) fails, and so does a bi-twin
    certificate with its members out of order."""
    files = []
    for kind in KINDS2:
        for m in (20, 64):
            f = tmp / f"{kind}_{m}.txt"
            f.write_text(cert2_text(kind, first_find(kind, m), m), encoding="utf-8")
            files.append(f)
    code, lines = run(*files)
    assert code == 0, (code, lines)
    assert lines == [f"OK {f}" for f in files], lines
    p = mpz(3) << 4
    x0 = smallest_x(p - 1)
    composite = next(
        x for x in range(3, 10 ** 6) if gmpy2.jacobi(x - 2, (p << 1) - 1) == 1 and gmpy2.jacobi(x + 2, (p << 1) - 1) == -1
    )
    expect_fail(tmp, "sophie_composite", cert2_text("sophie", 3, 4, [x0, composite]), "LLR")
    good = cert2_text("bitwin", first_find("bitwin", 20), 20).splitlines(keepends=True)
    swapped = good[:4] + [good[5], good[4]] + good[6:]
    expect_fail(tmp, "bitwin_order", "".join(swapped), "does not read")


def run(*files):
    r = subprocess.run([sys.executable, str(CHECKER), *map(str, files)], capture_output=True, text=True)
    return r.returncode, r.stdout.strip().splitlines()


def good_pairs():
    """(K, m, a, x) for a few twins: K odd at m = 100, 3 | K at m = 64, and the tiny pair 11, 13 (K = 3, m = 2)."""
    out = []
    for m, k, step in ((100, 1, 2), (64, 3, 6), (2, 3, 2)):
        K = twin(m, k, step)
        p = (K << m) - 1
        out.append((K, m, smallest_a(p + 2), smallest_x(p)))
    return out


def test_checker_is_independent():
    tree = ast.parse(CHECKER.read_text(encoding="utf-8"))
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {n.name.split(".")[0] for n in node.names}
        elif isinstance(node, ast.ImportFrom):
            mods.add((node.module or "").split(".")[0])
    assert mods <= {"sys", "gmpy2"}, mods


def test_good(tmp):
    files = []
    for i, (K, m, a, x) in enumerate(good_pairs()):
        f = tmp / f"good{i}.txt"
        f.write_text(cert_text(K, m, a, x), encoding="utf-8")
        files.append(f)
    code, lines = run(*files)
    assert code == 0, (code, lines)
    assert lines == [f"OK {f}" for f in files], lines


def expect_fail(tmp, name, text, reason=None):
    f = tmp / f"{name}.txt"
    f.write_text(text, encoding="utf-8")
    code, lines = run(f)
    assert code != 0, (name, code, lines)
    assert len(lines) == 1 and lines[0].startswith(f"FAIL {f}: "), (name, lines)
    why = lines[0][len(f"FAIL {f}: "):]
    assert why.strip(), name
    if reason is not None:
        assert reason in why, (name, why)
    return why


def test_bad(tmp):
    reasons = {}
    for K, m, a, x in good_pairs():
        p = (K << m) - 1
        q = p + 2
        # Changed K (digit count kept as for the true K, a and x kept): any check may catch it.
        reasons[f"changed K, m = {m}"] = expect_fail(tmp, f"k{m}", cert_text(K + 2, m, a, x, len(str(q))))
        wrong_a = next(b for b in range(3, 10 ** 6) if gmpy2.jacobi(b, q) != -1)
        reasons[f"wrong a, m = {m}"] = expect_fail(tmp, f"a{m}", cert_text(K, m, wrong_a, x), "Jacobi(a/Q)")
        wrong_x = next(
            y for y in range(3, 10 ** 6) if not (gmpy2.jacobi(y - 2, p) == 1 and gmpy2.jacobi(y + 2, p) == -1)
        )
        reasons[f"wrong x, m = {m}"] = expect_fail(tmp, f"x{m}", cert_text(K, m, a, wrong_x), "Jacobi conditions")
        big = (mpz(1) << m) + 1
        reasons[f"K >= 2^m, m = {m}"] = expect_fail(tmp, f"big{m}", cert_text(big, m, a, x), "not below 2^m")
    # One side composite while a and x both meet their Jacobi conditions, so only the power test or the LLR
    # chain can catch it.
    for m in (100, 64):
        K = mpz(1)
        while True:
            n = K << m
            p, q = n - 1, n + 1
            if gmpy2.is_prime(q) and not gmpy2.is_prime(p) and p % 3 and p % 5:
                break
            K += 2
        reasons[f"P composite, m = {m}"] = expect_fail(tmp, f"llr{m}", cert_text(K, m, smallest_a(q), smallest_x(p)), "LLR")
        K = mpz(1)
        while True:
            n = K << m
            p, q = n - 1, n + 1
            if gmpy2.is_prime(p) and not gmpy2.is_prime(q) and q % 3 and not gmpy2.is_square(q):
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
    K, m, a, x = good_pairs()[0]
    g = tmp / "mix_good.txt"
    g.write_text(cert_text(K, m, a, x), encoding="utf-8")
    b = tmp / "mix_bad.txt"
    b.write_text(cert_text(K, m, a, x).replace("kt-cert-1", "kt-cert-0"), encoding="utf-8")
    code, lines = run(g, b)
    assert code == 1 and lines[0] == f"OK {g}" and lines[1].startswith(f"FAIL {b}: "), (code, lines)
    return reasons


if __name__ == "__main__":
    test_checker_is_independent()
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        test_good(tmp)
        test_kinds2(tmp)
        reasons = test_bad(tmp)
    for k, v in reasons.items():
        print(f"  {k}: {v}")
    print(
        "PASS T11 recheck_cert: good certificates OK (twin and the kinds of two or more primes); changed K, wrong a, "
        "wrong x, K >= 2^m, a composite member and members out of order refused"
    )
