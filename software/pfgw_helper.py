"""Files for confirming a find of kt with PFGW, a prime-testing program that shares no code with kt.

    python software/pfgw_helper.py [--out DIR] CERT...

For each member of each certificate it writes two small files into DIR (default: the current folder):

    <name>.<i>.pfgw     the member's number as an expression PFGW reads, e.g. 6^8-6^4+1
    <name>.<i>.helper   the primes PFGW's proof needs as known factors of N-1 or N+1, one per line

(<name> is the certificate's file name without its extension, <i> the member's place from 1) and prints the
command that proves the member with PFGW: `-t` (an N-1 proof) or `-tp` (an N+1 proof) with `-h` and the helper
file. Which proof and which primes:

    K*2^m+1 members (kt-cert-1, kt-cert-2)        -t,  2
    K*2^m-1 members (kt-cert-1, kt-cert-2)        -tp, 2
    gfermat b^(2^n)+1, cyclo-plus b^(2^n)-b^(2^(n-1))+1      -t,  the primes of b
    cyclo-minus b^(2^n)-b^(2^(n-1))-1             -tp, the primes of b, b-1 and b+1
    cyclo: its two members as the two kinds above
    roof 2^(2m)-k*2^m+1, gm-norm 2^p-/+2^((p+1)/2)+1      -t,  2
    em-norm 3^p-/+3^((p+1)/2)+1                    -t,  3

The script reads only the certificate's parameters and member lines; it proves and checks nothing (that is
PFGW's part, and recheck_cert.py's). A certificate of the spiral kinds (kt-cm-cert-1) is refused: no N-1 or N+1
proof applies to them. Exit 0 when every file was done, 1 when one was refused, 2 on a usage error.
"""
import sys
from pathlib import Path


class Refused(Exception):
    pass


def primes_of(v):
    """The distinct primes of v >= 1 by trial division (b < 2^32 here, so quick)."""
    out, d = [], 2
    while d * d <= v:
        if v % d == 0:
            out.append(d)
            while v % d == 0:
                v //= d
        d += 1 if d == 2 else 2
    return out + ([v] if v > 1 else [])


def read(text):
    """The certificate's lines as (key, value) pairs, in order."""
    pairs = []
    for raw in text.splitlines():
        line = raw.strip()
        if line:
            if " = " not in line:
                raise Refused(f"not a certificate of kt: bad line {line!r}")
            pairs.append(tuple(line.split(" = ", 1)))
    return pairs


def whole(vals, key):
    v = vals.get(key, "")
    if not (v.isascii() and v.isdigit()):
        raise Refused(f"{key} is not a whole number: {v!r}")
    return int(v)


def members(text):
    """[(expression, flag, helper primes)] of the certificate's members, in order."""
    pairs = read(text)
    vals = dict(pairs)
    fmt = vals.get("format")
    lines = [v for k, v in pairs if k in ("member", "minus", "plus")]
    if fmt == "kt-cm-cert-1":
        raise Refused("a spiral certificate: no N-1 or N+1 proof applies to the spiral kinds (check it with recheck_cert.py)")
    if fmt in ("kt-cert-1", "kt-cert-2"):
        K, m = whole(vals, "K"), whole(vals, "m")
        out = []
        for line in lines:
            label = line.split(" ", 1)[0]
            j = 0 if label.startswith("K*2^m") else int(label[len("K*2^(m+"):label.index(")")])
            sign = label[-2:]
            if sign not in ("-1", "+1"):
                raise Refused(f"bad member line {line!r}")
            out.append((f"{K}*2^{m + j}{sign}", "-tp" if sign == "-1" else "-t", [2]))
        return out
    if fmt == "kt-base-cert-1":
        b, n = whole(vals, "b"), whole(vals, "n")
        big, half = 2 ** n, 2 ** (n - 1)
        out = []
        for line in lines:
            if line.startswith("b^(2^n)+1 "):
                out.append((f"{b}^{big}+1", "-t", primes_of(b)))
            elif line.startswith("b^(2^n)-b^(2^(n-1))+1 "):
                out.append((f"{b}^{big}-{b}^{half}+1", "-t", primes_of(b)))
            elif line.startswith("b^(2^n)-b^(2^(n-1))-1 "):
                out.append((f"{b}^{big}-{b}^{half}-1", "-tp", sorted(set(primes_of(b) + primes_of(b - 1) + primes_of(b + 1)))))
            else:
                raise Refused(f"bad member line {line!r}")
        return out
    if fmt == "kt-sparse-cert-1":
        kind, line = vals.get("kind"), vals.get("member", "")
        if kind == "roof":
            m, k = whole(vals, "m"), whole(vals, "k")
            return [(f"2^{2 * m}-{k}*2^{m}+1", "-t", [2])]
        if kind in ("gm-norm", "em-norm"):
            p, q = whole(vals, "p"), 2 if kind == "gm-norm" else 3
            if line.startswith(f"{q}^p-{q}^((p+1)/2)+1 "):
                sign = "-"
            elif line.startswith(f"{q}^p+{q}^((p+1)/2)+1 "):
                sign = "+"
            else:
                raise Refused(f"bad member line {line!r}")
            return [(f"{q}^{p}{sign}{q}^{(p + 1) // 2}+1", "-t", [q])]
        raise Refused(f"unknown kind {kind!r}")
    raise Refused(f"not a certificate of kt: format {fmt!r}")


def main(argv):
    out_dir = Path(".")
    if argv[:1] == ["--out"]:
        if len(argv) < 2:
            argv = []
        else:
            out_dir, argv = Path(argv[1]), argv[2:]
    if not argv:
        print(next(line.strip() for line in __doc__.splitlines() if "CERT..." in line), file=sys.stderr)
        return 2
    failed = False
    for name in argv:
        path = Path(name)
        try:
            ms = members(path.read_text(encoding="utf-8"))
        except (Refused, OSError, UnicodeDecodeError, ValueError) as e:
            print(f"{name}: {e}", file=sys.stderr)
            failed = True
            continue
        for i, (expr, flag, helper) in enumerate(ms, 1):
            e = out_dir / f"{path.stem}.{i}.pfgw"
            h = out_dir / f"{path.stem}.{i}.helper"
            e.write_text(expr + "\n", encoding="ascii", newline="\n")
            h.write_text("".join(f"{q}\n" for q in helper), encoding="ascii", newline="\n")
            print(f"{path.name} member {i}: {expr} ({'N-1' if flag == '-t' else 'N+1'} proof)")
            print(f"  pfgw64 {flag} -h{h} {e}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
