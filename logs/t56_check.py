"""T56 (TESTS.md): check every find of the T56 hunt records, independently of kt.

    py -3.11 logs/t56_check.py RECORD.json...

For each find in each record: the certificate is re-checked by software/recheck_cert.py (run as a separate
process), and every member of the find (read from the certificate) is proved again by PFGW, run from a scratch
folder outside the repository: N-1 test (-t) for a +1 member, N+1 test (-tp) for a -1 member. PFGW's path is taken
from the environment variable KT_PFGW; without it, gmpy2.is_prime (BPSW plus Miller-Rabin rounds, a probable-prime
test) is used instead, and the line says so. One line per find; a last line with the totals. Exit 1 if anything
fails.
"""
import json
import os
import re
import subprocess
import sys
import tempfile

import gmpy2
from gmpy2 import mpz

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKER = os.path.join(HERE, "..", "software", "recheck_cert.py")
PFGW = os.environ.get("KT_PFGW", "")


def members(cert_text):
    """The members of a certificate as (K, exponent, sign) and the kind."""
    vals, mem = {}, []
    for line in cert_text.splitlines():
        if " = " not in line:
            continue
        key, val = line.strip().split(" = ", 1)
        if key == "member":
            mem.append(val.split(" ", 1)[0])
        else:
            vals[key] = val
    K, m = int(vals["K"]), int(vals["m"])
    if vals["format"] == "kt-cert-1":
        return "twin", [(K, m, -1), (K, m, 1)]
    out = []
    for label in mem:
        g = re.fullmatch(r"K\*2\^(?:m|\(m\+(\d+)\))([+-])1", label)
        if not g:
            raise ValueError(f"member label {label!r}")
        out.append((K, m + int(g.group(1) or 0), 1 if g.group(2) == "+" else -1))
    return vals["kind"], out


def pfgw_prime(expr, sign, scratch):
    flag = "-t" if sign > 0 else "-tp"
    r = subprocess.run([PFGW, f"-q{expr}", flag], cwd=scratch, capture_output=True, text=True)
    text = (r.stdout + r.stderr).replace("\r", "\n")
    return f"{expr} is prime!" in text


def main(paths):
    scratch = tempfile.mkdtemp(prefix="t56_pfgw_")
    how = "PFGW (N-1/N+1 proof)" if PFGW else "gmpy2.is_prime (probable prime; PFGW not set)"
    finds = bad = members_checked = 0
    for path in paths:
        rec = json.load(open(path))
        folder = os.path.dirname(path)
        for f in rec.get("twins", []):
            finds += 1
            cert = os.path.join(folder, f["cert"])
            ok_status = f.get("status") == "proven"
            r = subprocess.run([sys.executable, CHECKER, cert], capture_output=True, text=True)
            ok_cert = r.returncode == 0 and r.stdout.startswith("OK")
            kind, mem = members(open(cert).read())
            ok_mem = []
            for K, e, s in mem:
                expr = f"{K}*2^{e}{'+' if s > 0 else '-'}1"
                if PFGW:
                    ok_mem.append(pfgw_prime(expr, s, scratch))
                else:
                    ok_mem.append(bool(gmpy2.is_prime((mpz(K) << e) + s, 25)))
                members_checked += 1
            good = ok_status and ok_cert and all(ok_mem)
            bad += not good
            print(f"{'OK  ' if good else 'FAIL'} {rec['tag']} {kind} K={f['k']} m={f['m']} digits={f['digits']} "
                  f"status={f.get('status')} checker={'OK' if ok_cert else 'FAIL'} "
                  f"members={sum(ok_mem)}/{len(mem)} by {how}")
    print(f"total: {finds} finds, {members_checked} members, {bad} failed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
