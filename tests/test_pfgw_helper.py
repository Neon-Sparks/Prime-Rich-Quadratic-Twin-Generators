"""Tests of software/pfgw_helper.py, which writes for each member of a find the expression file and the helper file
(the primes PFGW's N-1 or N+1 proof needs) and prints the PFGW command. Plain asserts; run as a script:
    python tests/test_pfgw_helper.py

For a certificate of each format but the spiral one, the files and the printed lines must be exactly as below, and
each expression, evaluated here, must be the member's number. A spiral certificate is refused (exit 1, no files),
and so is a file that is not a certificate; with no file named the exit is 2."""
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HELPER = ROOT / "software" / "pfgw_helper.py"

TAIL = "found = 2026-12-12T12:00:00Z\nseconds = 0.01\nprogram = kt 0.7.0\n"
CERTS = {
    # kt-base-cert-1 (the helper reads the certificate's parameters only; it proves and checks nothing).
    "gf": "format = kt-base-cert-1\nkind = gfermat\nb = 6\nn = 3\n"
          "member = b^(2^n)+1 prime by N-1 (Pocklington), F = b^(2^n), a = 2:3 3:5\ndigits = 7\n" + TAIL,
    "cy": "format = kt-base-cert-1\nkind = cyclo\nb = 6\nn = 3\n"
          "member = b^(2^n)-b^(2^(n-1))+1 prime by N-1 (Pocklington), F = b^(2^(n-1)), a = 2:3 3:2\n"
          "member = b^(2^n)-b^(2^(n-1))-1 prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = 1, Q = 2\n"
          "digits = 7\n" + TAIL,
    "cm": "format = kt-base-cert-1\nkind = cyclo-minus\nb = 10\nn = 3\n"
          "member = b^(2^n)-b^(2^(n-1))-1 prime by N+1 (Morrison), F = b^(2^(n-1))*(b^2-1), P = 1, Q = 2\n"
          "digits = 8\n" + TAIL,
    # kt-sparse-cert-1
    "roof": "format = kt-sparse-cert-1\nkind = roof\nm = 4\nk = 3\nmember = 2^(2m)-k*2^m+1 prime by Proth, F = 2^4, a = 3\n"
            "digits = 3\n" + TAIL,
    "gm": "format = kt-sparse-cert-1\nkind = gm-norm\np = 113\nmember = 2^p-2^((p+1)/2)+1 prime by Proth, F = 2^57, a = 3\n"
          "digits = 35\n" + TAIL,
    "gm5": "format = kt-sparse-cert-1\nkind = gm-norm\np = 5\nmember = 2^p+2^((p+1)/2)+1 prime by Proth, F = 2^3, a = 3\n"
           "digits = 2\n" + TAIL,
    "em": "format = kt-sparse-cert-1\nkind = em-norm\np = 79\nmember = 3^p+3^((p+1)/2)+1 prime by Pocklington, F = 3^40, a = 2\n"
          "digits = 38\n" + TAIL,
    # kt-cert-1 and kt-cert-2
    "twin": "format = kt-cert-1\nK = 3\nm = 2\nminus = K*2^m-1 prime by LLR (Rodseth), x = 5\n"
            "plus = K*2^m+1 prime by Proth, a = 5\ndigits = 2\n" + TAIL,
    "bitwin": "format = kt-cert-2\nkind = bitwin\nK = 855\nm = 10\n"
              "member = K*2^m-1 prime by LLR (Rodseth), x = 3\nmember = K*2^m+1 prime by Proth, a = 3\n"
              "member = K*2^(m+1)-1 prime by LLR (Rodseth), x = 3\nmember = K*2^(m+1)+1 prime by Proth, a = 3\n"
              "digits = 7\n" + TAIL,
}

# Per certificate: (expression, PFGW flag, helper primes) for each member, in order.
WANT = {
    "gf": [("6^8+1", "-t", [2, 3])],
    "cy": [("6^8-6^4+1", "-t", [2, 3]), ("6^8-6^4-1", "-tp", [2, 3, 5, 7])],
    "cm": [("10^8-10^4-1", "-tp", [2, 3, 5, 11])],
    "roof": [("2^8-3*2^4+1", "-t", [2])],
    "gm": [("2^113-2^57+1", "-t", [2])],
    "gm5": [("2^5+2^3+1", "-t", [2])],
    "em": [("3^79+3^40+1", "-t", [3])],
    "twin": [("3*2^2-1", "-tp", [2]), ("3*2^2+1", "-t", [2])],
    "bitwin": [("855*2^10-1", "-tp", [2]), ("855*2^10+1", "-t", [2]), ("855*2^11-1", "-tp", [2]), ("855*2^11+1", "-t", [2])],
}

# The members' numbers, computed here from the definitions.
VALUES = {
    "gf": [6 ** 8 + 1],
    "cy": [6 ** 8 - 6 ** 4 + 1, 6 ** 8 - 6 ** 4 - 1],
    "cm": [10 ** 8 - 10 ** 4 - 1],
    "roof": [2 ** 8 - 3 * 2 ** 4 + 1],
    "gm": [2 ** 113 - 2 ** 57 + 1],
    "gm5": [2 ** 5 + 2 ** 3 + 1],
    "em": [3 ** 79 + 3 ** 40 + 1],
    "twin": [11, 13],
    "bitwin": [855 * 1024 - 1, 855 * 1024 + 1, 855 * 2048 - 1, 855 * 2048 + 1],
}


def run(*args):
    r = subprocess.run([sys.executable, str(HELPER), *map(str, args)], capture_output=True, text=True)
    return r.returncode, r.stdout.splitlines(), r.stderr


def evaluate(expr):
    """An expression of the forms written: terms joined by + and -, each a*b^c, b^c or a whole number."""
    total, sign, term = 0, 1, ""
    for ch in expr + "+":
        if ch in "+-" and term:
            factors = term.split("*")
            v = 1
            for f in factors:
                if "^" in f:
                    base, exp = f.split("^")
                    v *= int(base) ** int(exp)
                else:
                    v *= int(f)
            total += sign * v
            sign, term = (1 if ch == "+" else -1), ""
        else:
            term += ch
    return total


def test_files_and_lines(tmp):
    out = tmp / "out"
    out.mkdir()
    for name, text in CERTS.items():
        f = tmp / f"{name}.cert"
        f.write_text(text, encoding="utf-8")
        code, lines, err = run("--out", out, f)
        assert code == 0, (name, code, lines, err)
        want_lines = []
        for i, ((expr, flag, helper), value) in enumerate(zip(WANT[name], VALUES[name]), 1):
            e = out / f"{name}.{i}.pfgw"
            h = out / f"{name}.{i}.helper"
            assert e.read_text(encoding="ascii") == expr + "\n", (name, i, e.read_text())
            assert h.read_text(encoding="ascii") == "".join(f"{q}\n" for q in helper), (name, i, h.read_text())
            assert evaluate(expr) == value, (name, i, expr)
            proof = "N-1" if flag == "-t" else "N+1"
            want_lines.append(f"{name}.cert member {i}: {expr} ({proof} proof)")
            want_lines.append(f"  pfgw64 {flag} -h{h} {e}")
        assert lines == want_lines, (name, lines, want_lines)


def test_refusals(tmp):
    out = tmp / "none"
    out.mkdir()
    spiral = tmp / "spiral.cert"
    spiral.write_text("format = kt-cm-cert-1\nkind = gspiral\nL = 32\na = 1\nb = 1\n", encoding="utf-8")
    code, lines, err = run("--out", out, spiral)
    assert code == 1 and "no N-1 or N+1 proof" in err, (code, lines, err)
    other = tmp / "other.txt"
    other.write_text("hello\n", encoding="utf-8")
    code, lines, err = run("--out", out, other)
    assert code == 1 and "not a certificate" in err, (code, lines, err)
    assert list(out.iterdir()) == []
    code, lines, err = run()
    assert code == 2, (code, lines, err)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        test_files_and_lines(Path(d))
        test_refusals(Path(d))
    print("PASS pfgw_helper: expression and helper files and PFGW commands of every format; spiral certificates refused")
