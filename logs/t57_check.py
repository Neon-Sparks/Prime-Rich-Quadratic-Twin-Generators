"""T57 (TESTS.md): checks of the kinds added since T56, independently of kt's code.

    py -3.11 logs/t57_check.py finds RECORD.json...      every find: status, kt recheck, recheck_cert.py, PFGW, gmpy2
    py -3.11 logs/t57_check.py certs CERT...             the same checks for certificates written by `kt prove`
    py -3.11 logs/t57_check.py complete RECORD.json KIND key=value...
                                                         gmpy2 over every candidate of the range against the record
    py -3.11 logs/t57_check.py same A.json B.json         two records compared field by field (times left out)
    py -3.11 logs/t57_check.py known                      the recalled generalised Fermat table checked by gmpy2
    py -3.11 logs/t57_check.py prove RESULTS_DIR           parts C and D: `kt prove` on known primes, composites,
                                                         rule-line probable primes and parameters outside the rules

Every number is computed here from the parameters with this script's own formulas: b^(2^n) + 1; x^2 - x +/- 1 with
x = b^(2^(n-1)); 2^(2m) - k*2^m + 1; the norm of (1 + i)^p - 1 (gm-norm) and of (1 - w)^p - 1 (em-norm, w^2 = -1 - w)
by Gaussian and Eisenstein arithmetic; |z^L -/+ i|^2, |(1 + i)^j z^L - i|^2 and Norm(z^L + w) for the spiral kinds.
PFGW is found through the environment variable KT_PFGW and run from a scratch folder outside the repository: the
N - 1 proof (-t) for a number whose N - 1 is the factored part (gfermat, cyclo-plus, roof, gm-norm, em-norm), the
N + 1 proof (-tp) for cyclo-minus, a probable-prime test for the spiral kinds (no N +/- 1 proof applies). Without
KT_PFGW the PFGW column says "not run". gmpy2.is_prime(N, 25) is run on every number. Exit 1 if anything fails.
"""
import json
import multiprocessing as mp
import os
import re
import subprocess
import sys
import tempfile

import builtins

import gmpy2
from gmpy2 import mpz

_print = builtins.print


def print(*args, **kw):  # no local paths in the log: a drive path is cut to <path>
    _print(*(re.sub(r"[A-Za-z]:[/\\\\][^\s;,)']*", "<path>", str(a)) for a in args), **kw)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
CHECKER = os.path.join(ROOT, "software", "recheck_cert.py")
KT = os.path.join(ROOT, "generator", "target", "release", "kt.exe")
PFGW = os.environ.get("KT_PFGW", "")
SCRATCH = tempfile.mkdtemp(prefix="t57_pfgw_")
SPIRAL = ("gspiral", "gspiral-mirror", "gmult", "espiral")


# ------------------------------------------------------------------ numbers, by this script's own formulas
def gpow(x, y, L):
    """(x + y i)^L."""
    rx, ry, x, y = mpz(1), mpz(0), mpz(x), mpz(y)
    while L:
        if L & 1:
            rx, ry = rx * x - ry * y, rx * y + ry * x
        x, y = x * x - y * y, 2 * x * y
        L >>= 1
    return rx, ry


def emul(a, b, c, d):
    """(a + b w)(c + d w) with w^2 = -1 - w."""
    return a * c - b * d, a * d + b * c - b * d


def epow(x, y, L):
    rx, ry, x, y = mpz(1), mpz(0), mpz(x), mpz(y)
    while L:
        if L & 1:
            rx, ry = emul(rx, ry, x, y)
        x, y = emul(x, y, x, y)
        L >>= 1
    return rx, ry


def enorm(x, y):
    return x * x - x * y + y * y


def gm_norm(p):
    x, y = gpow(1, 1, p)
    return (x - 1) ** 2 + y * y


def em_norm(p):
    x, y = epow(1, -1, p)
    return enorm(x - 1, y)


def spiral(kind, a, b, L, j=0):
    if kind == "espiral":
        x, y = epow(a, b, L)
        return enorm(x, y + 1)
    x, y = gpow(a, b, L)
    if kind == "gmult":
        cx, cy = gpow(1, 1, j)
        x, y = cx * x - cy * y, cx * y + cy * x
    y += 1 if kind == "gspiral-mirror" else -1
    return x * x + y * y


def base_x(b, n):
    return mpz(b) ** (2 ** (n - 1))


def members(kind, prm):
    """[(N, pfgw expression, pfgw flag)] of one candidate; flag '-t' (N - 1), '-tp' (N + 1) or '' (PRP)."""
    if kind == "gfermat":
        b, n = prm["b"], prm["n"]
        return [(mpz(b) ** (2 ** n) + 1, f"{b}^{2 ** n}+1", "-t")]
    if kind in ("cyclo-plus", "cyclo-minus", "cyclo"):
        b, n = prm["b"], prm["n"]
        x = base_x(b, n)
        plus = (x * x - x + 1, f"{b}^{2 ** n}-{b}^{2 ** (n - 1)}+1", "-t")
        minus = (x * x - x - 1, f"{b}^{2 ** n}-{b}^{2 ** (n - 1)}-1", "-tp")
        return {"cyclo-plus": [plus], "cyclo-minus": [minus], "cyclo": [plus, minus]}[kind]
    if kind == "roof":
        m, k = prm["m"], prm["k"]
        return [((mpz(1) << (2 * m)) - k * (mpz(1) << m) + 1, f"2^{2 * m}-{k}*2^{m}+1", "-t")]
    if kind in ("gm-norm", "em-norm"):
        p = prm["p"]
        q = 2 if kind == "gm-norm" else 3
        N = gm_norm(p) if kind == "gm-norm" else em_norm(p)
        big, half = mpz(q) ** p, mpz(q) ** ((p + 1) // 2)
        sign = "+" if N == big + half + 1 else "-"
        assert N == big + (half if sign == "+" else -half) + 1, (kind, p)
        return [(N, f"{q}^{p}{sign}{q}^{(p + 1) // 2}+1", "-t")]
    if kind in SPIRAL:
        N = spiral(kind, prm["a"], prm["b"], prm["L"], prm.get("j", 0))
        return [(N, str(N), "")]
    raise ValueError(kind)


def candidates(kind, prm, lo, hi):
    """Every candidate of a range, as (key, parameters)."""
    out = []
    for v in range(lo, hi):
        if kind == "gfermat" and v % 2:
            continue
        if kind == "roof" and v % 3:
            continue
        if kind in ("gm-norm", "em-norm") and (v < (3 if kind == "gm-norm" else 5) or not gmpy2.is_prime(v)):
            continue
        if kind in ("gspiral", "gspiral-mirror") and (v - prm["b"]) % 2:
            continue
        key = {"gfermat": "b", "cyclo-plus": "b", "cyclo-minus": "b", "cyclo": "b", "roof": "k", "gm-norm": "p",
               "em-norm": "p"}.get(kind, "a")
        out.append((v, dict(prm, **{key: v})))
    return out


def rule_line(kind, a, b, L, j=0):
    """The coverage rule of research/spiral_cm_proof.md 4.3: True where no certificate can exist."""
    def v(q, x):
        e = 0
        while x and x % q == 0:
            x //= q
            e += 1
        return e
    if kind == "espiral":
        on = a == 0 or b == 0 or a == b or a == -b or b == 2 * a or a == 2 * b
        gamma = L * v(3, a * a - a * b + b * b)
    else:
        on = a == 0 or b == 0 or abs(a) == abs(b)
        gamma = j + L * v(2, a * a + b * b)
    return on and gamma % 2 == 0


# ------------------------------------------------------------------ independent tests
def small_primes_of(v):
    """The prime factors of a number below 2^33, by trial division."""
    out, q = [], 2
    while q * q <= v:
        while v % q == 0:
            out.append(q)
            v //= q
        q += 1
    if v > 1:
        out.append(v)
    return sorted(set(out))


def pfgw(expr, flag, helper=()):
    """PFGW on one number. helper: primes known to divide N - 1 or N + 1 (here the primes of b, b - 1 and b + 1 of
    the base kinds, added after T57's first pass: PFGW's own trial factoring does not find a large prime of b, so
    its N - 1 or N + 1 proof fell short of the factored third and it said only "PRP"). PFGW checks each helper
    prime divides N -/+ 1 and warns when it does not."""
    if not PFGW:
        return None
    args = [PFGW, f"-q{expr}"] + ([flag] if flag else [])
    if helper and flag:
        hf = os.path.join(SCRATCH, "helper.txt")
        open(hf, "w").write("".join(f"{q}\n" for q in helper))
        args.append(f"-h{hf}")
    r = subprocess.run(args, cwd=SCRATCH, capture_output=True, text=True)
    text = (r.stdout + r.stderr).replace("\r", "\n")
    if flag:
        return "is prime!" in text
    return "-PRP!" in text or "is prime!" in text


def is_prime25(N):
    return bool(gmpy2.is_prime(N, 25))


def cert_params(path):
    vals = {}
    for line in open(path).read().splitlines():
        if " = " in line:
            k, v = line.strip().split(" = ", 1)
            vals.setdefault(k, v)
    kind = vals["kind"] if "kind" in vals else "twin"
    prm = {}
    for key in ("b", "n", "m", "k", "p", "a", "L", "j"):
        if key in vals:
            prm[key] = int(vals[key])
    return kind, prm, vals.get("format", "?")


def check_cert(path, label):
    """One certificate: kt recheck, recheck_cert.py, PFGW and gmpy2 on every member. Returns (ok, members, text)."""
    r1 = subprocess.run([KT, "recheck", path], capture_output=True, text=True)
    ok_kt = r1.returncode == 0 and r1.stdout.startswith("OK")
    r2 = subprocess.run([sys.executable, CHECKER, path], capture_output=True, text=True)
    ok_py = r2.returncode == 0 and r2.stdout.startswith("OK")
    kind, prm, fmt = cert_params(path)
    mem = members(kind, prm)
    helper = ()
    if kind in ("gfermat", "cyclo-plus", "cyclo-minus", "cyclo"):
        b = prm["b"]
        helper = sorted(set(small_primes_of(b) + small_primes_of(b - 1) + small_primes_of(b + 1)))
    pf, gm = [], []
    for N, expr, flag in mem:
        pf.append(pfgw(expr, flag, helper))
        gm.append(is_prime25(N))
    ok_pf = all(x is True for x in pf) if PFGW else True
    ok = ok_kt and ok_py and ok_pf and all(gm)
    how = {"-t": "N-1 proof", "-tp": "N+1 proof", "": "PRP"}
    pf_text = ", ".join(f"{how[f]} {'yes' if x else ('not run' if x is None else 'NO')}"
                        for (_, _, f), x in zip(mem, pf))
    digits = max(len(str(N)) for N, _, _ in mem)
    text = (f"{'OK  ' if ok else 'FAIL'} {label} {kind} {fmt} {prm} digits={digits} kt-recheck={'OK' if ok_kt else 'FAIL'} "
            f"recheck_cert.py={'OK' if ok_py else 'FAIL'} PFGW: {pf_text}; gmpy2: {sum(gm)}/{len(gm)}")
    if not ok_kt:
        text += f"\n     kt recheck said: {(r1.stdout + r1.stderr).strip()[:300]}"
    if not ok_py:
        text += f"\n     recheck_cert.py said: {(r2.stdout + r2.stderr).strip()[:300]}"
    return ok, len(mem), text


def cmd_finds(paths):
    finds = bad = mem = 0
    for path in paths:
        rec = json.load(open(path))
        folder = os.path.dirname(path)
        for f in rec.get("twins", []):
            finds += 1
            ok, n, text = check_cert(os.path.join(folder, f["cert"]), rec["tag"])
            ok = ok and f.get("status") == "proven"
            if f.get("status") != "proven":
                text = "FAIL " + text[5:] + f" status={f.get('status')}"
            bad += not ok
            mem += n
            print(text, flush=True)
        print(f"{rec['tag']}: {len(rec.get('twins', []))} finds, status {rec['status']!r}, gerbicz checks "
              f"{rec.get('gerbicz_checks')} failed {rec.get('gerbicz_failures')}", flush=True)
        bad += bool(rec.get("gerbicz_failures"))
    print(f"total: {finds} finds, {mem} members, {bad} failed", flush=True)
    return 1 if bad else 0


def cmd_certs(paths):
    bad = mem = 0
    for p in paths:
        ok, n, text = check_cert(p, os.path.basename(p))
        bad += not ok
        mem += n
        print(text, flush=True)
    print(f"total: {len(paths)} certificates, {mem} numbers, {bad} failed", flush=True)
    return 1 if bad else 0


def prime_job(args):
    key, kind, prm = args
    mem = members(kind, prm)
    # a twin needs both members; the second is tested only when the first is prime
    for N, _, _ in mem:
        if N < 2 or not is_prime25(N):
            return key, False
    return key, True


def cmd_complete(path, kind, kv):
    prm = {k: int(v) for k, v in (x.split("=", 1) for x in kv)}
    lo, hi = prm.pop("lo"), prm.pop("hi")
    rec = json.load(open(path))
    s = rec["settings"]
    bad = 0
    if (s.get("range_lo"), s.get("range_hi")) != (lo, hi) or s.get("kind") != kind:
        print(f"FAIL {rec['tag']}: record's range {s.get('range_lo')}..{s.get('range_hi')} kind {s.get('kind')} "
              f"is not the range given {lo}..{hi} {kind}")
        bad += 1
    if rec.get("windows"):
        print(f"FAIL {rec['tag']}: the record has {len(rec['windows'])} further windows")
        bad += 1
    cands = candidates(kind, prm, lo, hi)
    with mp.Pool(os.cpu_count()) as pool:
        res = pool.map(prime_job, [(k, kind, p) for k, p in cands], chunksize=8)
    primes = sorted(k for k, ok in res if ok)
    found = sorted(int(f["k"]) for f in rec.get("twins", []))
    np_ = sorted(int(r["k"]) for r in rec.get("rejected", []) if r["reason"].startswith("not proved"))
    other = [r for r in rec.get("rejected", []) if not r["reason"].startswith("not proved")]
    got = sorted(found + np_)
    ok = got == primes and not other
    print(f"{'OK  ' if ok else 'FAIL'} {rec['tag']} {kind} {prm} range [{lo}, {hi}): {len(cands)} candidates, gmpy2 "
          f"primes {len(primes)}, record finds {len(found)} + not proved {len(np_)}, other rejected {len(other)}")
    if not ok:
        print(f"     only gmpy2: {sorted(set(primes) - set(got))}; only record: {sorted(set(got) - set(primes))}; "
              f"other rejected: {other[:5]}")
        bad += 1
    if kind in SPIRAL:
        pred = sorted(k for k in primes if rule_line(kind, k, prm["b"], prm["L"], prm.get("j", 0)))
        ok2 = pred == np_
        print(f"{'OK  ' if ok2 else 'FAIL'} {rec['tag']} coverage: not proved {np_}, rule predicts {pred}")
        bad += not ok2
        for r in rec.get("rejected", []):
            print(f"     rejected a={r['k']}: {r['reason'][:240]}")
    if kind in ("gm-norm", "em-norm"):
        print(f"     {kind} p with a prime norm (gmpy2): {primes}")
        out = os.path.join(os.path.dirname(path), f"t57_gmpy2_{kind}.json")
        json.dump({"range": [lo, hi], "p": primes}, open(out, "w"))
    return 1 if bad else 0


SKIP = {"tag", "sieve_file", "sieve_stages", "sieve_seconds", "t_test", "t_test_samples", "test_seconds",
        "total_seconds", "sessions", "max_fft_error", "fft_fallbacks", "gerbicz_checks", "gerbicz_failures",
        "windows"}


def cmd_same(pa, pb):
    a, b = json.load(open(pa)), json.load(open(pb))
    diff = []
    for k in sorted(set(a) | set(b)):
        if k in SKIP:
            continue
        va, vb = a.get(k), b.get(k)
        if k == "twins":
            strip = lambda L: [{x: y for x, y in f.items() if x not in ("cert", "seconds")} for f in L]
            va, vb = strip(va), strip(vb)
        if k == "settings":
            va = {x: y for x, y in va.items() if x not in ("reduce", "reduce_resolved")}
            vb = {x: y for x, y in vb.items() if x not in ("reduce", "reduce_resolved")}
        if va != vb:
            diff.append(k)
    sa = [s.get("simd") for s in a["sessions"]]
    sb = [s.get("simd") for s in b["sessions"]]
    ok = not diff and a.get("gerbicz_checks", 0) > 0 and not a.get("gerbicz_failures") and not b.get("gerbicz_failures")
    print(f"{'EQUAL' if not diff else 'DIFFER'} {a['tag']} / {b['tag']}: differing fields {diff}; finds "
          f"{len(a['twins'])} / {len(b['twins'])}; tests {a['tests_plus']} / {b['tests_plus']}; probable primes "
          f"{a['fermat_prp']} / {b['fermat_prp']}; survivors {a['survivors']} / {b['survivors']}; gerbicz checks "
          f"{a.get('gerbicz_checks')} / {b.get('gerbicz_checks')}, failed {a.get('gerbicz_failures')} / "
          f"{b.get('gerbicz_failures')}; simd {sa} / {sb}; settings.reduce {a['settings'].get('reduce')} / "
          f"{b['settings'].get('reduce')}; test seconds {a['test_seconds']:.2f} / {b['test_seconds']:.2f}")
    return 0 if ok else 1


GF_LEAST = {5: 30, 6: 102, 7: 120, 8: 278, 9: 46, 10: 824, 11: 150, 12: 1534, 13: 30406}


def gf_least_job(n):
    least = GF_LEAST[n]
    prp = is_prime25(mpz(least) ** (2 ** n) + 1) if n <= 11 else bool(gmpy2.is_prime(mpz(least) ** (2 ** n) + 1, 2))
    smaller = [b for b in range(2, least, 2) if is_prime25(mpz(b) ** (2 ** n) + 1)] if n <= 11 else None
    return n, least, prp, smaller


def cmd_known():
    bad = 0
    with mp.Pool(os.cpu_count()) as pool:
        for n, least, prp, smaller in pool.imap(gf_least_job, sorted(GF_LEAST, reverse=True)):
            ok = prp and (smaller is None or smaller == [])
            bad += not ok
            extra = "smaller even b not checked (n > 11)" if smaller is None else f"smaller even b giving a prime: {smaller}"
            rounds = "25 rounds" if n <= 11 else "2 rounds (large)"
            print(f"{'OK  ' if ok else 'FAIL'} gfermat least b for n = {n}: {least}^{2 ** n}+1 probable prime "
                  f"({rounds}) {prp}; {extra}", flush=True)
    for n in range(1, 5):
        ok = is_prime25(mpz(2) ** (2 ** n) + 1)
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} 2^{2 ** n}+1 prime by gmpy2: {ok}")
    return 1 if bad else 0


# ------------------------------------------------------------------ parts C and D: kt prove
def kt_prove(res, kind, cert, **kw):
    args = [KT, "prove", "--kind", kind, "--results", res]
    for k, v in kw.items():
        args += [f"--{k}", str(v)]
    if cert:
        args += ["--cert", cert]
    r = subprocess.run(args, capture_output=True, text=True)
    out = (r.stdout + r.stderr).strip().splitlines()
    verdict = next((l for l in reversed(out) if l.startswith("verdict:")), None)
    err = next((l for l in out if l.startswith("kt: error")), None)
    return r.returncode, verdict, err, out


def cmd_prove(res):
    os.makedirs(os.path.join(res, "certs"), exist_ok=True)
    em = json.load(open(os.path.join(res, "t57_gmpy2_em-norm.json")))["p"]
    gm = [3, 5, 7, 11, 19, 29, 47, 73, 79, 113, 151, 157, 163, 167, 239, 241, 283, 353, 367, 379, 457, 997, 1367,
          3041, 10141, 14699]
    recalled_em = [5, 7, 11, 17, 19, 79, 163, 193, 239, 317, 353, 659, 709, 1049, 1103, 1759, 2029, 5153, 7541,
                   9049, 10453]
    print(f"{'OK  ' if em == recalled_em else 'DIFF'} em-norm p of gmpy2 below 11000: {em}; recalled {recalled_em}")
    bad = 0
    primes = [("gfermat", dict(b=2, n=n)) for n in range(1, 5)]
    primes += [("gfermat", dict(b=b, n=n)) for n, b in sorted(GF_LEAST.items())]
    primes += [("gm-norm", dict(p=p)) for p in gm]
    primes += [("em-norm", dict(p=p)) for p in em]
    primes += [("gfermat", dict(b=2 * 35023 ** 2, n=5)), ("cyclo-plus", dict(b=1432 ** 3, n=5)),
               ("gmult", dict(a=35705, b=35705, l=32, j=1))]
    certs = []
    print("C. known primes (and D's gmult j = 1 diagonal): kt prove")
    for kind, kw in primes:
        cert = os.path.join(res, "certs", f"t57_prove_{kind}_" + "_".join(f"{k}{v}" for k, v in kw.items()) + ".cert")
        code, verdict, err, out = kt_prove(res, kind, cert, **kw)
        ok = code == 0 and verdict is not None and verdict.startswith("verdict: prime, proven") and os.path.exists(cert)
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {kind} {kw}: exit {code}; {verdict or err or out[-1:]}".replace(res, "<t57>"),
              flush=True)
        if ok:
            certs.append(cert)
    # D: composites
    print("D. composites: kt prove against gmpy2")
    comps = [("gfermat", dict(b=2, n=5)), ("gfermat", dict(b=4, n=4)), ("gfermat", dict(b=2, n=6))]
    firsts = {"gfermat": ("b", 64700000, dict(n=8)), "cyclo-plus": ("b", 720000, dict(n=8)),
              "cyclo-minus": ("b", 720000, dict(n=8)), "cyclo": ("b", 20000, dict(n=6)),
              "roof": ("k", 2379852357570600000, dict(m=2490)), "gm-norm": ("p", 3, {}), "em-norm": ("p", 5, {}),
              "gspiral": ("a", 6330001, dict(b=63780439, l=64)), "gspiral-mirror": ("a", 6330001, dict(b=63780439, l=64)),
              "gmult": ("a", 7340000, dict(b=63435988, l=64, j=1)), "espiral": ("a", 110000, dict(b=184330, l=96))}
    for kind, (key, v, rest) in firsts.items():
        step = {"gfermat": 2, "roof": 3, "gspiral": 2, "gspiral-mirror": 2}.get(kind, 1)
        while True:
            if kind in ("gm-norm", "em-norm") and not gmpy2.is_prime(v):
                v += 1
                continue
            prm = dict(rest, **{key: v})
            mprm = {("L" if k == "l" else k): x for k, x in prm.items()}
            if not all(is_prime25(N) for N, _, _ in members(kind, mprm)):
                break
            v += step
        comps.append((kind, prm))
    for kind, kw in comps:
        code, verdict, err, out = kt_prove(res, kind, None, **kw)
        ok = verdict is not None and verdict.startswith("verdict: not a")
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {kind} {kw} (composite by gmpy2): exit {code}; {verdict or err or out[-1:]}",
              flush=True)
    print("D. probable primes on the rule's lines: kt prove says 'not proved'")
    for kind, kw in [("gspiral", dict(a=35023, b=35023, l=32)), ("gspiral-mirror", dict(a=35023, b=35023, l=32)),
                     ("gmult", dict(a=35173, b=35173, l=32, j=4)), ("espiral", dict(a=1432, b=1432, l=48))]:
        cert = os.path.join(res, "certs", f"t57_np_{kind}.cert")
        code, verdict, err, out = kt_prove(res, kind, cert, **kw)
        line = next((l for l in out if "not proved by this method" in l), "")
        ok = verdict is not None and "not proved" in verdict and not os.path.exists(cert)
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {kind} {kw}: exit {code}; {verdict}; certificate written: "
              f"{os.path.exists(cert)}\n     {line[:400]}", flush=True)
    print("D. parameters outside the rules: kt prove refuses")
    for kind, kw in [("gfermat", dict(b=3, n=5)), ("gm-norm", dict(p=9)), ("em-norm", dict(p=3)),
                     ("roof", dict(k=4, m=100)), ("gspiral", dict(a=35024, b=35023, l=32)),
                     ("gmult", dict(a=35705, b=35705, l=32, j=65)), ("espiral", dict(a=1432, b=1432, l=5))]:
        code, verdict, err, out = kt_prove(res, kind, None, **kw)
        ok = code == 1 and err is not None
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {kind} {kw}: exit {code}; {err or verdict or out[-1:]}", flush=True)
    print("C. certificates of kt prove through both checkers, PFGW and gmpy2")
    for c in certs:
        ok, n, text = check_cert(c, os.path.basename(c))
        bad += not ok
        print(text, flush=True)
    print(f"total C and D: {len(primes)} proved asked, {len(certs)} certificates, {bad} failed")
    return 1 if bad else 0


if __name__ == "__main__":
    mode, rest = sys.argv[1], sys.argv[2:]
    if mode == "finds":
        sys.exit(cmd_finds(rest))
    if mode == "certs":
        sys.exit(cmd_certs(rest))
    if mode == "complete":
        sys.exit(cmd_complete(rest[0], rest[1], rest[2:]))
    if mode == "same":
        sys.exit(cmd_same(rest[0], rest[1]))
    if mode == "known":
        sys.exit(cmd_known())
    if mode == "prove":
        sys.exit(cmd_prove(rest[0]))
    sys.exit(f"unknown mode {mode}")
