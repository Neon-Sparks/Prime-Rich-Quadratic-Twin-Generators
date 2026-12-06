"""Exact values, proven ranges and factorisations for the best k of each size (results of kt_digits.py).

    C2(k) = C(P) C(Q) R,   P = k n^2 - 1 (chi_{4k}, real field Q(sqrt k)),  Q = k n^2 + 1 (chi_{-4k}, Q(sqrt -k))
    C(P)  = (1/2 if k odd, else 1) * prod_{odd p | k} p/(p-1) * L(1, chi_{4k})^-1 * prod_{odd p not | k} (1 - chi/(p-1))/(1 - chi/p)

Every factor of R is at most 1 and at least 1 - 4/(p-2)^2, so the true R lies in [R_1e8 * exp(-4/(10^8 - 4)), R_1e8].

  exact     certify.py: L(1, chi) from the class number formula (PARI quadclassunit). Conditional on GRH.
  range     bach_bound.py: te Riele and Williams (2003) formula (3-2), T = 5 * 10^8, applied to the primitive
            character chi_D0 (D0 = coredisc(+-4k)); the Euler factor at 2 is added exactly, odd p | k below 10^9 are
            exact, those above widen the upper end by (1 + 1/(10^9 - 1)) each, and the tail of the
            1/p^2 product above 10^9 widens both ends. Conditional on RH for L(s, chi_D0) (reported proven, Lean,
            20 November 2026).
Each tool runs in its own process at below-normal priority, one JSON line a value.

  python software/kt_verify.py finalists MAXD [--tag T] [--results DIR]
        exact C2 of every finalist (the distinct k in "best") of each size <= MAXD: results/kt_finalists_<T>.json
  python software/kt_verify.py interval [--tag T] [--results DIR]
        proven range of C2 for the best k of every size: results/kt_verified.json (keyed by k)
  python software/kt_verify.py factor [--tag T] [--results DIR]
        PARI factor of every best k (120 s limit a k, own process), primes proven with isprime:
        results/kt_factors.json, "squarefree": "proven" | "no square factor below 10^6"
The default tag is run1 and the default folder the project's results/; outputs go to the same folder. The table of
primes below 10^9 (primes_to_1000000000.npy, used by interval) always lives in the project's results/, whatever DIR is.
"""
import datetime
import json
import math
import os
import subprocess
import sys
import time

import _paths
import kt_math as tm

R_LIMIT = 10 ** 8
R_TAIL = 4 / (R_LIMIT - 4)                   # bound on -log(true R / R to 10^8)
FACTOR_SECONDS = 120
SQUARE_BOUND = 10 ** 6
STATUS_EXACT = "conditional: assumes GRH (class group and regulator from PARI quadclassunit)"
STATUS_RANGE = ("conditional: assumes RH for L(s, chi_D0) of Q(sqrt k) and Q(sqrt -k) "
                "(te Riele and Williams 2003, formula (3-2), T = 5e8)")
HERE = os.path.dirname(os.path.abspath(__file__))

_LOW = r'''
try:
    import ctypes
    k = ctypes.windll.kernel32
    k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)     # below normal: never slows a search
except Exception:
    pass
import json, sys
sys.path.insert(0, sys.argv[1])
'''

INTERVAL_HELPER = _LOW + r'''
import bach_bound as bb
import kt_verify as kv
setup = bb.setup()
for k in json.loads(sys.stdin.read()):
    out = {"k": str(k)}
    for sign, name in ((1, "P"), (-1, "Q")):
        out[name] = kv.single_range(int(k), sign, *setup)
    print(json.dumps(out), flush=True)
'''

EXACT_HELPER = _LOW + r'''
from cypari import pari
pari.allocatemem(10 ** 9)
import certify
for k in json.loads(sys.stdin.read()):
    print(json.dumps(certify.exact(int(k))), flush=True)
'''

FACTOR_HELPER = _LOW + r'''
import time
from cypari import pari
pari.allocatemem(10 ** 9)
k = int(sys.argv[2])
t0 = time.perf_counter()
f = pari.factor(k)
fs = [[str(p), int(e)] for p, e in zip(f[0], f[1])]
proven = all(int(pari.isprime(int(p))) == 1 for p, _ in fs)
print(json.dumps({"factors": fs, "primes_proven": proven, "seconds": time.perf_counter() - t0}), flush=True)
'''


# ------------------------------------------------------------------ one range (runs in the card's process) ----------
def fundamental(d):
    """coredisc of 4d for squarefree d (d = k or -k): d if d = 1 mod 4, else 4d."""
    return d if d % 4 == 1 else 4 * d


def single_range(k, sign, T, primes, primes_gpu, weights):
    """Range of C(P) (sign = 1) or C(Q) (sign = -1) of a squarefree k, under RH for L(s, chi_D0)."""
    import numpy as np
    import bach_bound as bb
    D0 = fundamental(sign * k)
    chi = bb.chi_values(primes_gpu, D0)                            # = chi_{+-4k}(p) at the odd primes below 2T
    est, a = bb.log_L_interval(D0, T, primes, primes_gpu, weights, chi)
    log_l = est + math.log1p(-bb.kronecker2(D0) / 2)               # L(1, chi_4k) = L(1, chi_D0)(1 - chi_D0(2)/2)
    q = primes.astype(np.float64)
    c = chi.astype(np.float64)
    divides = chi == 0
    log_div = float(np.log(q[divides] / (q[divides] - 1)).sum())
    corr = float(np.log((1 - c / (q - 1)) / (1 - c / q)).sum())
    log_c = (math.log(0.5) if k % 2 else 0.0) + log_div + corr - log_l
    small = (1 if k % 2 else 2) * math.prod(int(p) for p in primes[divides].tolist())
    assert k % small == 0
    rest = k // small                                              # its prime factors are all >= 2T
    n_big = int(math.log(rest) / math.log(2 * T)) if rest > 1 else 0
    tail = 1.01 / (2 * T - 2)                                      # sum over p >= 2T of |log((1-chi/(p-1))/(1-chi/p))|
    lo = log_c - a - tail
    hi = log_c + a + tail + n_big * math.log1p(1 / (2 * T - 1))
    return {"D0": str(D0), "estimate": math.exp(log_c), "low": math.exp(lo), "high": math.exp(hi),
            "bound_on_log_L": a, "big_odd_factors_at_most": n_big}


# ------------------------------------------------------------------ helpers ----------
def helper(code, values, extra=()):
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    p = subprocess.Popen([sys.executable, "-c", code, HERE, *extra], cwd=HERE, stdin=subprocess.PIPE,
                         stdout=subprocess.PIPE, text=True, env=env)
    p.stdin.write(json.dumps([str(v) for v in values]))
    p.stdin.close()
    for line in p.stdout:
        line = line.strip()
        if line.startswith("{"):
            yield json.loads(line)
    if p.wait() != 0:
        raise RuntimeError("helper failed")


def iter_intervals(ks):
    """Yield (str(k), ranges of C(P), C(Q) and C2) one k at a time (graphics card, own process)."""
    for r in helper(INTERVAL_HELPER, ks):
        k = int(r["k"])
        R = tm.constants(k, R_LIMIT)["R"]
        P, Q = r["P"], r["Q"]
        lo = P["low"] * Q["low"] * R * math.exp(-R_TAIL)
        hi = P["high"] * Q["high"] * R
        yield r["k"], {"C2_low": lo, "C2_high": hi, "C2_estimate": P["estimate"] * Q["estimate"] * R,
                       "half_width_percent": 50 * (hi - lo) / ((hi + lo) / 2), "R_to_1e8": R,
                       "C_P_low": P["low"], "C_P_high": P["high"], "C_Q_low": Q["low"], "C_Q_high": Q["high"],
                       "D0_P": P["D0"], "D0_Q": Q["D0"]}


def intervals(ks):
    """Ranges for each k, as a dict keyed by str(k)."""
    return dict(iter_intervals(ks))


# ------------------------------------------------------------------ files ----------
class Store:
    def __init__(self, results):
        self.dir = str(results)

    def path(self, name):
        return os.path.join(self.dir, name)

    def read(self, name, default=None):
        p = self.path(name)
        if not os.path.exists(p):
            return default
        for _ in range(100):
            try:
                with open(p, encoding="utf-8") as f:
                    return json.load(f)
            except PermissionError:
                time.sleep(0.05)
        with open(p, encoding="utf-8") as f:
            return json.load(f)

    def write(self, name, obj):
        p = self.path(name)
        os.makedirs(self.dir, exist_ok=True)
        with open(p + ".tmp", "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=1)
        for _ in range(240):
            try:
                os.replace(p + ".tmp", p)
                return
            except PermissionError:
                time.sleep(0.05)
        os.replace(p + ".tmp", p)

    def sizes(self, tag):
        d = self.read("kt_digits.json", {})
        run = d.get("runs", {}).get(tag)
        if run is None:
            raise SystemExit(f"no run {tag!r} in {self.path('kt_digits.json')}")
        out = {}
        for D, rec in sorted(run.items(), key=lambda kv: int(kv[0])):
            keep = [b for b in rec.get("best", []) if "C2_1e8" in b]
            if len(keep) < len(rec.get("best", [])):
                print(f"note: run {tag}, {D} digits: entries without C2_1e8 (refined below 10^8) skipped", flush=True)
            if keep:
                out[D] = dict(rec, best=keep)
        return out


# ------------------------------------------------------------------ commands ----------
def cmd_finalists(st, tag, maxd):
    name = f"kt_finalists_{tag}.json"
    res = st.read(name, {})
    sizes = {D: r for D, r in st.sizes(tag).items() if int(D) <= maxd}
    todo = []
    for D, rec in sizes.items():
        done = {e["k"] for e in res.get(D, {}).get("finalists", [])}
        todo += [str(e["k"]) for e in rec["best"] if str(e["k"]) not in done and str(e["k"]) not in todo]
    for r in helper(EXACT_HELPER, todo):
        for D, rec in sizes.items():
            for e in rec["best"]:
                if str(e["k"]) != r["k"]:
                    continue
                ent = res.setdefault(D, {"finalists": [], "status": STATUS_EXACT})
                if any(f["k"] == r["k"] for f in ent["finalists"]):
                    continue
                ent["finalists"].append({"k": r["k"], "C2_1e8": e["C2_1e8"], "C2_exact": r["C2"],
                                         "rel_diff": r["C2"] / e["C2_1e8"] - 1, "C_P": r["C_P"], "C_Q": r["C_Q"],
                                         "h_P": r["h_P"], "h_Q": r["h_Q"], "reg_P": r["reg_P"],
                                         "seconds": r["seconds"]})
                _summarise(D, ent, rec)
                st.write(name, res)
        print(f"k = {r['k']}: exact C2 = {r['C2']:.8f} (h_P = {r['h_P']}, h_Q = {r['h_Q']})", flush=True)
    for D, rec in sizes.items():
        if D in res:
            _summarise(D, res[D], rec)
    st.write(name, res)
    print(f"DONE {len(todo)} k; {st.path(name)}")


def _summarise(D, ent, rec):
    fs = ent["finalists"]
    if len(fs) < len({str(e["k"]) for e in rec["best"]}):
        return
    by8 = sorted(fs, key=lambda e: -e["C2_1e8"])
    byx = sorted(fs, key=lambda e: -e["C2_exact"])
    ent.update(winner_same=by8[0]["k"] == byx[0]["k"], order_same=[e["k"] for e in by8] == [e["k"] for e in byx],
               largest_rel_diff=max(abs(e["rel_diff"]) for e in fs), exact_winner=byx[0]["k"],
               exact_winner_C2=byx[0]["C2_exact"], status=STATUS_EXACT, date=datetime.date.today().isoformat())
    print(f"{D:>3} digits: winner {'kept' if ent['winner_same'] else 'CHANGED to ' + byx[0]['k']}; order of "
          f"{len(fs)} {'same' if ent['order_same'] else 'changed'}; largest difference "
          f"{100 * ent['largest_rel_diff']:.4f}%", flush=True)


def cmd_interval(st, tag):
    v = st.read("kt_verified.json", {})
    best = {D: rec["best"][0] for D, rec in st.sizes(tag).items()}
    todo = {str(b["k"]): (D, b) for D, b in best.items() if "C2_low" not in v.get(str(b["k"]), {})}
    if not todo:
        print("nothing to verify")
        return
    t0 = time.time()
    fin = st.read(f"kt_finalists_{tag}.json", {})
    bad = 0
    print(f"ranges are {STATUS_RANGE}", flush=True)
    for k, r in iter_intervals(list(todo)):                      # saved after each k
        D, b = todo[k]
        est = b["C2_1e8"]
        inside = r["C2_low"] <= est <= r["C2_high"]
        bad += not inside
        e = v.setdefault(k, {})
        e.update(tag=tag, digits=int(D), C2_estimate_1e8=est, estimate_inside=inside, **r,
                 method="C2 = C(P) C(Q) R; C(P), C(Q) by te Riele and Williams (2003) formula (3-2), T = 5e8; R to 1e8",
                 status=STATUS_RANGE, date=datetime.date.today().isoformat())
        for f in fin.get(D, {}).get("finalists", []):
            if f["k"] == k:
                e.update(C2_exact=f["C2_exact"], exact_inside=r["C2_low"] <= f["C2_exact"] <= r["C2_high"],
                         exact_status=STATUS_EXACT)
        print(f"{D:>3} digits: {r['C2_low']:.6f} < C2 < {r['C2_high']:.6f}  (best value {est:.6f}"
              f"{'' if inside else ' OUTSIDE'}; half-width {r['half_width_percent']:.4f}%; conditional on RH)",
              flush=True)
        st.write("kt_verified.json", v)
    print(f"DONE {len(todo)} k in {time.time() - t0:.0f} s; {bad} outside; {st.path('kt_verified.json')}")


def factor_one(k):
    """Factorisation of k with PARI in its own process (FACTOR_SECONDS limit)."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    t0 = time.perf_counter()
    why = f"PARI factor did not finish in {FACTOR_SECONDS} s"
    try:
        out = subprocess.run([sys.executable, "-c", FACTOR_HELPER, HERE, str(k)], cwd=HERE, capture_output=True,
                             text=True, env=env, timeout=FACTOR_SECONDS)
        if out.returncode != 0:
            raise RuntimeError(f"exit code {out.returncode}")
        r = json.loads([ln for ln in out.stdout.splitlines() if ln.startswith("{")][-1])
    except subprocess.TimeoutExpired:
        r = None
    except (IndexError, json.JSONDecodeError, RuntimeError) as exc:   # the child crashed (memory, PARI error)
        r, why = None, f"PARI factor failed ({exc.__class__.__name__}: {exc})"
    k = int(k)
    if r is not None:
        sf = all(e == 1 for _, e in r["factors"])
        if not sf:
            verdict = "NOT squarefree"
        elif r["primes_proven"]:
            verdict = "proven"
        else:
            verdict = "no square factor below 10^6" if tm.is_squarefree_upto(k, SQUARE_BOUND) else "NOT squarefree"
        return {"digits": len(str(k)), "factors": r["factors"], "complete": True, "primes_proven": r["primes_proven"],
                "squarefree": verdict, "seconds": round(time.perf_counter() - t0, 2)}
    from cypari import pari
    f = pari.factor(k, SQUARE_BOUND)                                # primes below 10^6, then the cofactor
    fs = [[str(p), int(e)] for p, e in zip(f[0], f[1])]
    sf = tm.is_squarefree_upto(k, SQUARE_BOUND)
    return {"digits": len(str(k)), "factors": fs, "complete": False,
            "note": f"{why}; entries above 10^6 are cofactors, not proven prime",
            "squarefree": "no square factor below 10^6" if sf else "NOT squarefree",
            "seconds": round(time.perf_counter() - t0, 2)}


def cmd_factor(st, tag):
    res = st.read("kt_factors.json", {})
    for D, rec in st.sizes(tag).items():
        k = str(rec["best"][0]["k"])
        if k in res:
            continue
        r = factor_one(k)
        r.update(tag=tag, date=datetime.date.today().isoformat())
        res[k] = r
        st.write("kt_factors.json", res)
        text = " * ".join(p if e == 1 else f"{p}^{e}" for p, e in r["factors"])
        print(f"{D:>3} digits: k = {k} = {text}  [{r['squarefree']}; {r['seconds']} s]", flush=True)
    print(f"DONE; {st.path('kt_factors.json')}")


def main(argv):
    args, tag, results = [], "run1", str(_paths.RESULTS)
    it = iter(argv)
    for a in it:
        if a == "--tag":
            tag = next(it)
        elif a == "--results":
            results = next(it)
        else:
            args.append(a)
    if not args or args[0] not in ("finalists", "interval", "factor"):
        print(__doc__)
        return 1
    st = Store(results)
    if args[0] == "finalists":
        cmd_finalists(st, tag, int(args[1]) if len(args) > 1 else 36)
    elif args[0] == "interval":
        cmd_interval(st, tag)
    else:
        cmd_factor(st, tag)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
