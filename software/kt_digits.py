"""The best squarefree k for twin values of k n^2 - 1, k n^2 + 1, one number of digits D of k at a time.

  every k     D <= EVERY_K_MAX: every k of the size scored on the card (kt_gpu.brute_block, blocks of 2^31 k), the
              best 20,000 refined (with --cpu: kt_cpu.score_all, sizes up to CPU_MAX)
  sweep       a size whose configurations are small enough that every combination of forced classes is searched
  forced      larger sizes: k = A0 + L*t, with 2 and the first j primes = 3 mod 4 dividing k exactly once (class 0,
              modulus p^2), some primes = 1 mod 4 forced to non-residues, and the t found by the card's pairing and
              sieve over groups and filters of primes = 1 mod 4. Each combination of forced classes is one progression.

Only even k from 12 digits on: 2 is always forced. An odd k has the factor 1/2 at p = 2 in C2 (and in C(P), C(Q)), so
it would have to beat the even k by a factor 2 at the other primes; every winner of the every-k sizes from 2 to 11
digits is even (only the 1-digit winner, 3, is odd). The record's "coverage" field says exactly what was searched.

Configurations (`config`): each size tries several values of j (the number of primes = 3 mod 4 forced into k): the
best j by a processor-only estimate and its two neighbours, laid out so that L*M >= 10^D where possible (the whole
D-digit range is reachable). The work of a size is fixed in seconds of planned card time (`schedule`): stage 0 runs the
configurations with strict filters (best class at every filter prime); if the size's MINUTES are not used up, later
stages relax the filters (dropping the highest filter primes, so k outside the best class there are seen too), and
when no filter can be relaxed further, more configurations (j further out) are added, until the budget is used. Every
stage is a whole number of complete progressions with planned (not measured) times, so a run is reproducible: the
same seed gives the same record, also when stopped and resumed (an interrupted progression is redone from its start).

Refinement: the k of the pool (best first-pass scores) get C2, C(P), C(Q) over the primes to 10^6, the best 10^7, the
best squarefree 10^8 (`refine_to`), computed for each k on its own with the card's ksum kernel (any size of k;
`point_logs`), or with kt_math.constants on the processor for --cpu. A k is admitted only if it has no square factor
p^2 with p < 10^6 (kt_math.is_squarefree_upto; exact below 10^12).

  python software/kt_digits.py plan [D1 D2] [MINUTES]          the configurations and stages of each size (processor)
  python software/kt_digits.py run D1 D2 MINUTES [--seed S] [--tag T] [--score-to N] [--refine-to N] [--cpu]
        sizes D1..D2; MINUTES of card time a size above EVERY_K_MAX. Results go to results/kt_digits.json under
        "runs"/T (default tag run1; tags starting with "test" are test runs). Sizes already in the run are skipped;
        rerunning the same command resumes a stopped run from results/checkpoint_T.json.
  python software/kt_digits.py count [N]                        direct count of twin values of the best k, n < N
Control files in results/: STOP (save and exit), PAUSE (finish the progression, save, wait while it exists),
RUNNING (process id of the program holding the card and the results file), progress.json (live state),
runs_ledger.txt (one line per event).
"""
import copy
import datetime
import functools
import hashlib
import json
import math
import os
import random
import re
import sys
import time
from multiprocessing import Pool

import numpy as np

import _paths
import kt_gpu as kg
import kt_math as tm

EVERY_K_MAX = 11                    # every k on the card up to this size (T3 timing: 12 digits would take ~30 min)
CPU_MAX = 8                         # --cpu: every k with NumPy, practical to about 8 digits
RATE = 4.5e11                       # pairings a second (T2: 4.8-5.4 x 10^11, lower end used)
SCORE_RATE = 2.5e8                  # survivors scored and kept a second (measured at 13 digits)
OVERHEAD_S, BATCH_S = 0.03, 0.01    # seconds a progression and a card batch cost besides pairings and scoring
PAIRS_MAX, PAIRS_MIN = 2.5e12, 1.0e11   # pairings a progression (about 5 s of card time at most)
SURVIVOR_TARGET = 3e7               # survivors a progression after the filters (stage 0)
RELAX = 8                           # each later stage allows 8 times more survivors (fewer filter primes)
SURV_MAX = 1.0e9                    # survivors a progression at most
RUN_CAP = 1 << 26                   # survivor buffer of Search.run (a batch must stay below half of it)
MAX_ROUNDS, MIN_STEP_S = 40, 2.0    # stages after stage 0; a stage needs at least this much budget left
STAGE_RULES = "stages-1"            # changes when the planning rules change (checkpoints of older rules restart)
N2_TARGET = (2e5, 4e6)              # length of the list U2 (the bit-vector side)
N_CONFIGS = 3                       # configurations a size at first: best j and its neighbours
BLOCK = 2 ** 31                     # every k: k a block (one checkpoint a block)
KEEP_EVERY, POOL, KEEP_CPU = 20000, 1000, 2000
SCHEDULE_GPU = (20000, 400, 40)     # refinement: k to 10^6, best of them to 10^7, best squarefree to 10^8
SCHEDULE_CPU = (100, 20, 8)
FINAL = 5                           # distinct squarefree k kept a size
SQUAREFREE_BOUND = 10 ** 6
PCHUNK = 32                         # primes a thread in the point refinement
SCORE_TO = 3000


def set_results_dir(path):
    """Point every results and control file at `path` (the tests use a scratch folder)."""
    global RESULTS, OUT, PROGRESS, LEDGER, STOP_FILE, PAUSE_FILE, LOCK_FILE
    RESULTS = str(path)
    OUT = os.path.join(RESULTS, "kt_digits.json")
    PROGRESS = os.path.join(RESULTS, "progress.json")
    LEDGER = os.path.join(RESULTS, "runs_ledger.txt")
    STOP_FILE = os.path.join(RESULTS, "STOP")
    PAUSE_FILE = os.path.join(RESULTS, "PAUSE")
    LOCK_FILE = os.path.join(RESULTS, "RUNNING")


def checkpoint_path(tag):
    return os.path.join(RESULTS, "checkpoint_" + re.sub(r"[^A-Za-z0-9_.-]", "_", tag) + ".json")


set_results_dir(_paths.RESULTS)
after_progression = None            # test hook: called as after_progression(D, step_index, progression_index)


# ------------------------------------------------------------------ files ----------
def _write_json(path, obj, indent=1):
    """Atomic: write path.tmp, then swap it in (retrying while Windows refuses the swap)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=indent)
    for _try in range(240):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.05)
    os.replace(tmp, path)


def _read_json(path, default=None):
    if not os.path.exists(path):
        return default
    for _try in range(100):
        try:
            with open(path, encoding="utf-8") as f:
                return json.load(f)
        except PermissionError:
            time.sleep(0.05)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def load():
    return _read_json(OUT, {"runs": {}, "run_settings": {}})


def save(d):
    _write_json(OUT, d)


def update_results(fn):
    """Reload the results file, apply fn(d) to it (fn changes only its own keys), save. Writers hold the lock."""
    d = load()
    d.setdefault("runs", {})
    d.setdefault("run_settings", {})
    fn(d)
    save(d)
    return d


def ledger(line):
    os.makedirs(RESULTS, exist_ok=True)
    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    with open(LEDGER, "a", encoding="utf-8") as f:
        f.write(f"{stamp}  {line}\n")


def stop_requested():
    return os.path.exists(STOP_FILE)


def progress(**kw):
    kw["updated"] = datetime.datetime.now().isoformat(timespec="seconds")
    _write_json(PROGRESS, kw, indent=None)


def _pid_alive(pid):
    if pid == os.getpid():
        return True
    if os.name == "nt":
        import ctypes
        k32 = ctypes.windll.kernel32
        h = k32.OpenProcess(0x1000, False, int(pid))         # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return False
        code = ctypes.c_ulong()
        ok = k32.GetExitCodeProcess(h, ctypes.byref(code))
        k32.CloseHandle(h)
        return bool(ok) and code.value == 259                # STILL_ACTIVE
    try:
        os.kill(int(pid), 0)
        return True
    except OSError:
        return False


def _lock():
    """Create RUNNING with our process id, atomically (O_EXCL). A lock left by a dead process (or by this one) is
    taken over; a live other process makes this raise."""
    os.makedirs(RESULTS, exist_ok=True)
    for _try in range(3):
        try:
            fd = os.open(LOCK_FILE, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                with open(LOCK_FILE) as f:
                    pid = int(f.read().strip() or 0)
            except (OSError, ValueError):
                pid = 0
            if pid and pid != os.getpid() and _pid_alive(pid):
                raise RuntimeError(f"another program holds the card and the results (process {pid}, {LOCK_FILE})")
            try:
                os.remove(LOCK_FILE)                     # stale: its process has ended
            except FileNotFoundError:
                pass
            continue
        os.write(fd, str(os.getpid()).encode())
        os.close(fd)
        return
    raise RuntimeError(f"could not take the lock {LOCK_FILE}")


def _unlock():
    try:
        with open(LOCK_FILE) as f:
            mine = f.read().strip() == str(os.getpid())
    except OSError:
        return
    if mine:
        os.remove(LOCK_FILE)


# ------------------------------------------------------------------ configurations (processor only) ----------
_PR = tm.small_primes(70000)
P1 = [p for p in _PR if p % 4 == 1]          # group, filter and forced-non-residue primes
P3 = [p for p in _PR if p % 4 == 3]          # forced as class 0 (or scored)
_LQ = np.log10(np.array(P1, float))
_PRE = np.concatenate([[0.0], np.cumsum(_LQ)])               # log10 of the product of the first n primes of P1
_PREPAIR = np.concatenate([[0.0], np.cumsum(np.log10((np.array(P1, float) + 1) / 2))])   # same for (q + 1)/2


def frac(q):
    """Share of k mod q in a best class at a prime q = 1 mod 4: 0 and the (q - 1)/2 non-residues."""
    return (q + 1) / (2 * q)


@functools.lru_cache(maxsize=None)
def _stats():
    """Per prime below SCORE_TO: (best log factor, mean log factor over k mod p, share of k mod p in the best class)."""
    out = {}
    for p in tm.small_primes(SCORE_TO):
        t = tm.log_factor_table(p)
        out[p] = (float(t.max()), float(t.mean()), float(np.mean(t == t.max())))
    return out


def split_groups(groups):
    """g2 (the bit-vector side: list length in N2_TARGET, product < 2^40), inner g1 and outer g1 (looped over)."""
    g2, n2 = [], 1
    for q in sorted(groups, reverse=True):
        c = (q + 1) // 2
        if len(g2) == len(groups) - 1 or n2 >= N2_TARGET[0] or n2 * c > N2_TARGET[1] or math.prod(g2 + [q]) >= 2 ** 40:
            continue
        g2.append(q)
        n2 *= c
    if not g2:                                         # at least one prime on each side
        g2 = [min(groups)]
    g1_all = sorted((q for q in groups if q not in g2), reverse=True)
    inner, n_in = [], 1
    for q in g1_all:
        if n_in >= 2000 and len(inner) < len(g1_all) - 1:
            break
        inner.append(q)
        n_in *= (q + 1) // 2
    outer = sorted(q for q in g1_all if q not in inner)
    return sorted(g2), sorted(inner), outer


def pick_masks(after, est, target=SURVIVOR_TARGET):
    """Filter primes from `after` until the expected survivors fall below `target` (at least one, at most 22)."""
    masks = []
    for q in after:
        if len(masks) >= 22 or (est < target and masks):
            break
        masks.append(q)
        est *= frac(q)
    return masks, est


def _estimate(known, n_prog, pairs, survive_frac, share):
    """Expected best first-pass log score of a layout. The known primes (forced, groups, filters) are in their best
    class; every other prime below SCORE_TO is at random (mean log factor), except that the best of N_eff such k is
    in the best class at a set of them with prod(share in best class) >= 1/N_eff, chosen greedily by gain per
    log(1/share) (a knapsack of luck)."""
    s, items = 0.0, []
    for p, (best, mean, sh) in _stats().items():
        if p in known:
            s += best
        else:
            s += mean
            if sh < 1:
                items.append(((best - mean) / -math.log(sh), best - mean, -math.log(sh)))
    n_eff = max(2.0, n_prog * pairs * survive_frac * share)
    budget = math.log(n_eff)
    for _, gain, cost in sorted(items, reverse=True):
        if budget <= 0:
            break
        s += gain * min(1.0, budget / cost)
        budget -= cost
    return s, n_eff


def t_prog(c, est_surv):
    """Planned seconds of one progression of configuration c with est_surv expected survivors (fixed constants, so
    the plan does not depend on the machine's speed of the moment)."""
    g1, outer = split_for(c, est_surv)
    n_in = math.prod((q + 1) // 2 for q in g1)
    n2 = math.prod((q + 1) // 2 for q in c["g2"])
    batch = max(1, min(n_in, (1 << 30) // ((n2 + 63) // 64), 1 << 20))       # as in kt_gpu.Search.run
    batches = math.prod((q + 1) // 2 for q in outer) * -(-n_in // batch)
    return c["pairings"] / RATE + est_surv / SCORE_RATE + OVERHEAD_S + BATCH_S * batches


def split_for(c, est_surv):
    """Inner and outer g1 for a step: the inner list (one batch of the card) small enough that a batch's expected
    survivors stay below half the survivor buffer (the k searched do not depend on this split)."""
    n2 = math.prod((q + 1) // 2 for q in c["g2"])
    allowed = RUN_CAP / 2 / (n2 * max(est_surv / c["pairings"], 1e-30))
    g1_all = sorted(c["g1"] + c["outer"], reverse=True)
    inner, n_in = [], 1
    for q in g1_all:
        if n_in >= 2000 and len(inner) < len(g1_all) - 1:
            break
        if n_in * ((q + 1) // 2) <= allowed:
            inner.append(q)
            n_in *= (q + 1) // 2
    if not inner:
        inner = [min(g1_all)]
    return sorted(inner), sorted(q for q in g1_all if q not in inner)


def filters_at(c, level):
    """Filter primes of configuration c at relaxation stage `level`: survivors allowed SURVIVOR_TARGET * RELAX^level,
    at most SURV_MAX a progression and half the survivor buffer in a batch of the smallest inner list."""
    n2 = math.prod((q + 1) // 2 for q in c["g2"])
    min_batch = (min(c["g1"] + c["outer"]) + 1) // 2 * n2
    max_surv = min(SURV_MAX, RUN_CAP / 2 * c["pairings"] / min_batch)
    target = min(SURVIVOR_TARGET * RELAX ** level, max_surv)
    return pick_masks(c["after"], float(c["pairings"]), target)


def _layout(D, j, target, share_s):
    """The layout for size D with the first j primes = 3 mod 4 forced: 1-mod-4 primes forced (non-residues), groups
    and filters chosen so that L*M >= 10^D where possible (the whole size reachable) and close to it (most of its k
    have D digits), and a progression has at most `target` pairings. None if no layout fits."""
    forced3 = P3[:j]
    lg3 = math.log10(4) + 2 * sum(math.log10(p) for p in forced3)
    if lg3 > D - 1:
        return None
    lt = math.log10(target)
    best = None
    for n in range(2, len(P1)):
        lg_n = lg3 + _PRE[n]
        if lg_n < D - 1.2:
            continue
        if lg_n - _LQ[n - 1] > D + 1:
            break
        tried = 0
        for g in range(n, 1, -1):                      # largest g first: more pairings, fewer forced primes
            f = n - g
            lp = _PREPAIR[n] - _PREPAIR[f]
            if lp > lt:
                continue
            tried += 1
            if tried > 3:                              # smaller g only means more forced primes
                break
            opts = [()] + [(r,) for r in range(f)]     # left out: forced 1-mod-4 primes that become filters,
            for r1 in range(f):                        # one or two, to bring L*M just above 10^D
                want = lg_n - _LQ[r1] - D              # log10 of the second one, at most
                r2 = int(np.searchsorted(_LQ[:f], want, side="right")) - 1
                if r1 < r2:
                    opts.append((r1, r2))
            for r in opts:
                lg = lg_n - sum(_LQ[i] for i in r)
                if lg < D - 1 + math.log10(2):
                    continue
                share = 0.9 * 10 ** (D - lg) if lg >= D else 1 - 10 ** (D - 1 - lg)
                key = (lg >= D, min(round(share, 1), 0.8), round(min(lp, lt), 1), -f, -len(r))
                if best is None or key > best[0]:
                    best = (key, n, g, r, lg, share)
    if best is None:
        return None
    _, n, g, r, lg, share = best
    f = n - g
    forced1 = [P1[i] for i in range(f) if i not in r]
    groups = P1[f:n]
    left_out = [P1[i] for i in r]
    g2, g1, outer = split_groups(groups)
    if not g1 or math.prod(g1 + outer) >= 2 ** 62 or math.prod(g2) >= 2 ** 40:
        return None
    pairs = math.prod((q + 1) // 2 for q in groups)
    after = (left_out + P1[n:])[:40]
    combos = math.prod(p - 1 for p in forced3) * math.prod((q - 1) // 2 for q in forced1)
    L = 4 * math.prod(p * p for p in forced3) * math.prod(forced1)
    M = math.prod(groups)
    c = dict(kind=None, D=D, j=j, label="2*" + "*".join(str(p) for p in forced3) if forced3 else "2",
             forced3=forced3, forced1=forced1, left_out=left_out, groups=groups, g1=g1, outer=outer, g2=g2,
             after=after, L=L, M=M, log10_LM=round(lg, 3), share=round(share, 3), pairings=pairs,
             combos=combos)
    masks, est_surv = filters_at(c, 0)
    n_prog = int(min(combos, max(1, math.floor(share_s / t_prog(c, est_surv)))))
    known = {2, *forced3, *forced1, *groups, *masks}
    est, n_eff = _estimate(known, n_prog, pairs, est_surv / pairs, share)
    c.update(kind="sweep" if n_prog >= combos else "forced", filters=masks, est_survivors=est_surv,
             progressions=n_prog, est_log_score=est, est_n=n_eff)
    return c


def every_k_config(D):
    lo, hi = max(2, 10 ** (D - 1)), 10 ** D
    return dict(kind="every k", D=D, j=None, label="every k", forced3=[], forced1=[], left_out=[], groups=[], g1=[],
                outer=[], g2=[], filters=[], L=1, M=hi - lo, lo=lo, count=hi - lo, combos=1,
                progressions=(hi - lo + BLOCK - 1) // BLOCK)


def _candidates(D, minutes):
    """All feasible layouts of size D (by j), the best j by the estimate, the pairings target."""
    share_s = minutes * 60 / N_CONFIGS
    target = min(PAIRS_MAX, max(PAIRS_MIN, RATE * share_s / 4))
    cands = {}
    for j in range(len(P3)):
        if math.log10(4) + 2 * sum(math.log10(p) for p in P3[:j]) > D - 1:
            break
        c = _layout(D, j, target, share_s)
        if c:
            cands[j] = c
    assert cands, f"no layout for {D} digits"
    return cands, max(cands, key=lambda j: cands[j]["est_log_score"])


@functools.lru_cache(maxsize=None)
def _schedule(D, minutes):
    """(configurations, steps) of size D. A step = (configuration, relaxation level, filters, first combination j0,
    progressions n, planned seconds a progression). Stage 0: the best j and its neighbours with strict filters, the
    budget split between them. Then rounds while budget is left: each configuration's next stage (filters relaxed one
    level; or, for a configuration with combinations left and filters fully relaxed, more combinations), the
    remaining budget split between them; when nothing can be relaxed, one more configuration (j further from the
    best) is added."""
    if D <= EVERY_K_MAX:
        c = every_k_config(D)
        return [c], [dict(ci=0, level=0, filters=[], est_surv=0.0, j0=0, n=c["progressions"], t=0.0, split=None)]
    budget = minutes * 60
    cands, jb = _candidates(D, minutes)
    chosen = [j for j in (jb - 1, jb, jb + 1) if j in cands]
    share_s = budget / len(chosen)
    cfgs = []
    steps = []
    done, level, last_f = [], [], []
    for j in chosen:
        c = _layout(D, j, min(PAIRS_MAX, max(PAIRS_MIN, RATE * minutes * 60 / N_CONFIGS / 4)), share_s)
        cfgs.append(c)
        t = t_prog(c, c["est_survivors"])
        steps.append(dict(ci=len(cfgs) - 1, level=0, filters=c["filters"], est_surv=c["est_survivors"], j0=0,
                          n=c["progressions"], t=t, split=split_for(c, c["est_survivors"])))
        done.append(c["progressions"])
        level.append(0)
        last_f.append(c["filters"])
    spent = sum(s["n"] * s["t"] for s in steps)
    outward = sorted((j for j in cands if j not in chosen), key=lambda j: (abs(j - jb), j))
    for _round in range(MAX_ROUNDS):
        left = budget - spent
        if left < MIN_STEP_S:
            break
        items = []
        for ci, c in enumerate(cfgs):
            f, est = filters_at(c, level[ci] + 1)
            if f != last_f[ci]:
                items.append((ci, level[ci] + 1, f, est))
            elif done[ci] < c["combos"]:
                items.append((ci, level[ci], last_f[ci], filters_at(c, level[ci])[1]))
        if not items:
            if not outward:
                break
            j = outward.pop(0)
            c = cands[j]
            cfgs.append(c)
            done.append(0)
            level.append(0)
            last_f.append(None)
            items = [(len(cfgs) - 1, 0, c["filters"], c["est_survivors"])]
        added = False
        for ci, lv, f, est in items:
            c = cfgs[ci]
            t = t_prog(c, est)
            n = int(min(c["combos"], math.floor(left / len(items) / t)))
            if n < 1:
                continue
            steps.append(dict(ci=ci, level=lv, filters=f, est_surv=est, j0=done[ci] % c["combos"], n=n, t=t,
                              split=split_for(c, est)))
            spent += n * t
            done[ci] += n
            level[ci], last_f[ci] = lv, f
            added = True
        if not added:
            break
    for ci, c in enumerate(cfgs):
        c["progressions"] = sum(s["n"] for s in steps if s["ci"] == ci)
        c["kind"] = "sweep" if c["progressions"] >= c["combos"] else "forced"
        c["best_estimate"] = c["j"] == jb
        c["added"] = c["j"] not in chosen
    return cfgs, steps


def schedule(D, minutes=2.0):
    """(configurations, steps) of size D; see _schedule."""
    return copy.deepcopy(_schedule(int(D), float(minutes)))


def config(D, minutes=2.0):
    """The configurations of size D (a list of dicts, stage-0 filters); see the module notes."""
    return schedule(D, minutes)[0]


def plan_hash(D, minutes):
    cfgs, steps = _schedule(int(D), float(minutes))
    blob = json.dumps([STAGE_RULES, cfgs, steps], sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()[:16]


def forced_list(cfg):
    """(p, modulus, allowed residues) of the forced primes of a configuration, in combination order."""
    return ([kg.forced_zero(2)] + [kg.forced_zero(p) for p in cfg["forced3"]]
            + [kg.forced_classes(q) for q in cfg["forced1"]])


def combo_choice(D, cfg, j, seed=0):
    """The j-th combination of forced residues of a configuration ({p: residue mod modulus}), or None once all are
    used, and the number of combinations. The order is an affine walk (start, stride coprime to the total) drawn
    from (seed, D, configuration): no combination repeats, the same seed gives the same order."""
    fl = forced_list(cfg)
    total = math.prod(len(rs) for _, _, rs in fl)
    if j >= total:
        return None, total
    rng = random.Random(f"kt-{seed}-{D}-{cfg['label']}")
    start = rng.randrange(total)
    stride = rng.randrange(1, total) if total > 1 else 1
    while math.gcd(stride, total) != 1:
        stride += 1
    idx = (start + stride * j) % total
    ch = {}
    for p, _, rs in fl:
        idx, i = divmod(idx, len(rs))
        ch[p] = rs[i]
    return ch, total


def describe_step(D, c, s):
    """Plain words for what one step searches."""
    lo, hi = 10 ** (D - 1), 10 ** D
    top = min(hi, c["L"] * c["M"])
    rng = "the whole size" if top >= hi else f"k < 10^{math.log10(top):.2f} only"
    out = (f"[{c['label']}, stage {s['level']}] even k" + (f" with {', '.join(map(str, c['forced3']))} dividing k once"
                                                                 if c["forced3"] else " (no prime = 3 mod 4 forced)")
           + "" + (f", a non-residue mod {', '.join(map(str, c['forced1']))}" if c["forced1"] else "")
           + f", in a best class (0 or non-residue) at {', '.join(map(str, c['groups']))}"
           + f" and at the filter primes {', '.join(map(str, s['filters']))}"
           + (f" (filters relaxed: primes above {s['filters'][-1]} free)" if s["level"] else "")
           + f"; {rng}; combinations {s['j0']}..{s['j0'] + s['n'] - 1} of {c['combos']}")
    return out


def plan(D1=1, D2=75, minutes=2.0):
    for D in range(D1, D2 + 1):
        cfgs, steps = schedule(D, minutes)
        if cfgs[0]["kind"] == "every k":
            c = cfgs[0]
            print(f"{D:>3}: every k ({c['count']:.2e} values, {c['progressions']} blocks)")
            continue
        for c in cfgs:
            star = "*" if c["best_estimate"] else ("+" if c["added"] else " ")
            print(f"{D:>3}{star} {c['kind']:<6} forced {c['label']}"
                  + (f" + {len(c['forced1'])} non-residue primes to {c['forced1'][-1]}" if c["forced1"] else "")
                  + (f" (left out {', '.join(map(str, c['left_out']))})" if c["left_out"] else "")
                  + f"; groups {c['g2']} | {c['g1']} | outer {c['outer']}; {len(c['filters'])} filters to "
                  f"{c['filters'][-1]}; L*M = 10^{c['log10_LM']:.2f}, share {c['share']:.2f}; {c['pairings']:.2e} "
                  f"pairings x {c['progressions']} of {c['combos']:.3g} combinations; est. first-pass C2 "
                  f"{math.exp(c['est_log_score']):.2f}")
        planned = sum(s["n"] * s["t"] for s in steps)
        lv = max(s["level"] for s in steps)
        print(f"     {len(steps)} steps, filter relaxation up to stage {lv}, planned {planned:.0f} s of "
              f"{minutes * 60:.0f} s")


# ------------------------------------------------------------------ refinement ----------
def stages_for(refine_to):
    refine_to = int(min(refine_to, 10 ** 8))           # the card's ksum takes primes below 2^27
    if refine_to < 10 ** 6:
        return [refine_to]
    out = [x for x in (10 ** 6, 10 ** 7, 10 ** 8) if x <= refine_to]
    if refine_to > out[-1]:
        out.append(refine_to)
    return out


def lab(lim):
    e = round(math.log10(lim))
    return f"1e{e}" if 10 ** e == lim else str(lim)


class PointRefiner:
    """log C2, log C(P), log C(Q) of one k (any size) over a range of odd primes, with the card's ksum kernel run on
    a one-candidate layout with L = 0 and A0 = k (so the kernel's k mod p is the A0 mod p handed to it, computed on
    the card from the 32-bit limbs of k). No square guard here: squarefree is checked separately."""

    def __init__(self):
        self.cp = kg.cupy()
        self._ranges = {}

    def _range(self, lo, hi):
        if (lo, hi) not in self._ranges:
            cp = self.cp
            pr = tm.odd_primes(hi)
            pr = pr[pr >= lo]
            n = len(pr)
            self._ranges[(lo, hi)] = dict(n=n, d_ps=cp.asarray(pr), d_p64=cp.asarray(pr.astype(np.uint64)),
                                          z=cp.zeros(max(n, 1), cp.uint32), nchunk=max(1, (n + PCHUNK - 1) // PCHUNK))
        return self._ranges[(lo, hi)]

    def logs(self, k, lo, hi):
        cp = self.cp
        R = self._range(lo, hi)
        if R["n"] == 0:
            return np.zeros(3)
        k = int(k)
        limbs = []
        while k:
            limbs.append(k & 0xFFFFFFFF)
            k >>= 32
        acc = cp.zeros(R["n"], cp.uint64)
        for limb in reversed(limbs):                       # Horner: acc < 2^27, so acc * 2^32 + limb < 2^64
            acc = (acc * np.uint64(2 ** 32) + np.uint64(limb)) % R["d_p64"]
        a0 = acc.astype(cp.uint32)
        zero64 = cp.zeros(1, cp.int64)
        dummy = cp.zeros(1, cp.uint32)
        out = cp.zeros(R["nchunk"] * 3, cp.float64)
        z = R["z"]
        kg.kernel("ksum")(*kg.grid(R["nchunk"], 128), (
            zero64, zero64, cp.zeros(1, cp.uint8), R["d_ps"], z, z, z, a0, z,
            dummy, dummy, dummy, dummy, dummy, np.int32(0), np.int32(1), np.int32(R["nchunk"]), np.int32(PCHUNK),
            np.int32(R["n"]), out))
        return cp.asnumpy(out.reshape(R["nchunk"], 3).sum(axis=0))


_POINT = None


def point_logs(k, lo, hi):
    """(log C2, log C(P), log C(Q)) factors of k over the odd primes in [lo, hi), on the card."""
    global _POINT
    if _POINT is None:
        _POINT = PointRefiner()
    return _POINT.logs(k, lo, hi)


_SQF = {}


def squarefree(k):
    if k not in _SQF:
        _SQF[k] = tm.is_squarefree_upto(k, SQUAREFREE_BOUND)
    return _SQF[k]


def refine(ks, refine_to, cpu=False):
    """ks: k in first-pass order. Returns up to FINAL distinct squarefree k (best final C2 first) as dicts with
    C2 at every stage and C(P), C(Q) at the last."""
    stages = stages_for(refine_to)
    sched = SCHEDULE_CPU if cpu else SCHEDULE_GPU
    cur = list(dict.fromkeys(int(k) for k in ks))[:sched[0]]
    logs = {k: np.zeros(3) for k in cur}
    vals = {k: {} for k in cur}
    prev = 0
    for si, lim in enumerate(stages):
        if si > 0:
            cur.sort(key=lambda k: (-logs[k][0], k))
            n = sched[min(si, 2)]
            if si == len(stages) - 1:
                sq = []
                for k in cur:                          # squarefree ones in order, until n are found
                    if len(sq) >= n:
                        break
                    if squarefree(k):
                        sq.append(k)
                cur = sq
            else:
                cur = cur[:n]
        for k in cur:
            if cpu:
                c = tm.constants(k, lim)
                logs[k] = np.array([math.log(c["C2"]), math.log(c["C_P"]), math.log(c["C_Q"])])
            else:
                logs[k] = logs[k] + point_logs(k, max(prev, 3), lim)
                if si == 0 and k % 2:
                    logs[k] = logs[k] + math.log(0.5)     # p = 2 for odd k: 1/2 in C2, C(P), C(Q)
        cur = [k for k in cur if logs[k][0] > kg.IMPOSSIBLE / 2]
        for k in cur:
            vals[k][f"C2_{lab(lim)}"] = float(math.exp(logs[k][0]))
        prev = lim
    cur.sort(key=lambda k: (-logs[k][0], k))
    out = []
    for k in cur:
        if len(out) >= FINAL:
            break
        if not squarefree(k):
            continue
        b = {"k": str(k), "digits": len(str(k))}
        b.update(vals[k])
        b[f"C_P_{lab(stages[-1])}"] = float(math.exp(logs[k][1]))
        b[f"C_Q_{lab(stages[-1])}"] = float(math.exp(logs[k][2]))
        b["refined_to"] = stages[-1]
        out.append(b)
    return out


# ------------------------------------------------------------------ pool of first-pass candidates ----------
def merge_pool(pool, items, size):
    """pool, items: lists of [k (int), score (float), cfg index]; the best `size` distinct k by (score, then k)."""
    by = {}
    for k, s, ci in list(pool) + list(items):
        if k not in by or s > by[k][1]:
            by[k] = [k, s, ci]
    return sorted(by.values(), key=lambda x: (-x[1], x[0]))[:size]


# ------------------------------------------------------------------ one size ----------
def _settings_key(st, D):
    key = {k: st[k] for k in ("minutes", "seed", "score_to", "refine_to", "cpu", "every_k_max")}
    key["plan"] = plan_hash(D, st["minutes"])
    return key


def _save_checkpoint(tag, D, st, state, t_seg):
    state = dict(state)
    state["seconds"] = state["seconds"] + (time.perf_counter() - t_seg)
    state["pool"] = [[str(k), s, ci] for k, s, ci in state["pool"]]
    _write_json(checkpoint_path(tag), {"tag": tag, "D": D, "settings": _settings_key(st, D), "complete": False,
                                       "state": state}, indent=None)


def _load_checkpoint(tag, D, st):
    ck = _read_json(checkpoint_path(tag))
    if not ck or ck.get("tag") != tag or ck.get("D") != D:
        return None
    if ck.get("settings") != _settings_key(st, D):
        print(f"{D} digits: the checkpoint has other settings or another plan; starting the size again", flush=True)
        return None
    state = ck["state"]
    state["pool"] = [[int(k), float(s), int(ci)] for k, s, ci in state["pool"]]
    return state


def _clear_checkpoint(tag):
    if os.path.exists(checkpoint_path(tag)):
        os.remove(checkpoint_path(tag))


def _wait_if_paused(tag, D, method):
    if not os.path.exists(PAUSE_FILE):
        return
    progress(tag=tag, size=D, method=method, status="paused")
    print("paused (PAUSE file); waiting", flush=True)
    while os.path.exists(PAUSE_FILE) and not stop_requested():
        time.sleep(1)
    print("resumed", flush=True)


def _best_progress(pool):
    """Best k so far and its first-pass C2 (primes below score_to; refined only at the end of the size)."""
    if not pool:
        return None, None
    return str(pool[0][0]), float(math.exp(pool[0][1]))


def _every_k_gpu(D, st, tag, state, t_seg):
    lo, hi = max(2, 10 ** (D - 1)), 10 ** D
    state.setdefault("next", lo)
    t0 = time.perf_counter()
    k0 = state["next"]
    while state["next"] < hi:
        if stop_requested():
            _save_checkpoint(tag, D, st, state, t_seg)
            return False
        start = state["next"]
        n = min(BLOCK, hi - start)
        pool = state["pool"]
        thr = pool[-1][1] if len(pool) >= KEEP_EVERY else -1.0e5
        while True:
            ks, sc, m = kg.brute_block(start, n, thr=thr, score_to=st["score_to"])
            if m <= len(ks):
                break
            thr = float(np.sort(sc)[-KEEP_EVERY])             # too many above thr: raise it and score the block again
        state["pool"] = merge_pool(pool, [[int(k), float(s), 0] for k, s in zip(ks, sc)], KEEP_EVERY)
        state["next"] = start + n
        state["candidates"] += n
        state["progressions"] += 1
        _save_checkpoint(tag, D, st, state, t_seg)
        secs = time.perf_counter() - t0
        bk, bc = _best_progress(state["pool"])
        progress(tag=tag, size=D, method="every k", config="every k", status="running",
                 progression=f"{state['progressions']}/{(hi - lo + BLOCK - 1) // BLOCK}",
                 candidates=state["candidates"], rate=(state["next"] - k0) / secs if secs else 0.0,
                 best_k=bk, best_C2=bc)
        if after_progression:
            after_progression(D, 0, state["progressions"] - 1)
        _wait_if_paused(tag, D, "every k")
    return True


def build(cfg, step, choice, seed, score_to):
    kg.SCORE_P = score_to
    g1, outer = step["split"]
    return kg.Search(g1, cfg["g2"], step["filters"], forced=forced_list(cfg), g1_outer=outer, seed=seed,
                     label=f"{cfg['D']} digits, {cfg['label']}", choice=choice)


def _progressions(D, cfgs, steps, st, tag, state, t_seg):
    lo, hi = 10 ** (D - 1), 10 ** D
    state.setdefault("step", 0)
    state.setdefault("prog", 0)
    state.setdefault("done_by_cfg", [0] * len(cfgs))
    state.setdefault("survivors", 0)
    state.setdefault("step_seconds", [0.0] * len(steps))
    t_start = time.perf_counter()
    done_start = state["candidates"]
    while state["step"] < len(steps):
        si = state["step"]
        stp = steps[si]
        ci = stp["ci"]
        cfg = cfgs[ci]
        while state["prog"] < stp["n"]:
            if stop_requested():
                _save_checkpoint(tag, D, st, state, t_seg)
                return False
            i = state["prog"]
            t_p = time.perf_counter()
            choice, _ = combo_choice(D, cfg, (stp["j0"] + i) % cfg["combos"], st["seed"])
            s = build(cfg, stp, choice, st["seed"], st["score_to"])
            base = dict(tag=tag, size=D, method=cfg["kind"], config=cfg["label"], status="running",
                        progression=f"{i + 1}/{stp['n']} of step {si + 1}/{len(steps)} (stage {stp['level']})")
            done0 = state["candidates"]
            bk, bc = _best_progress(state["pool"])

            def on_progress(info, base=base, done0=done0, bk=bk, bc=bc):
                progress(**base, pairings_done=done0 + info["pairings_done"], rate=info["rate"], best_k=bk,
                         best_C2=bc)

            u1, u2, wr, sc = s.run(keep_top=POOL, progress=False, cap=RUN_CAP, stop=stop_requested,
                                   on_progress=on_progress)
            if not s.complete:                         # stopped inside: the progression is redone on resume
                _save_checkpoint(tag, D, st, state, t_seg)
                return False
            items = []
            ok = np.nonzero(sc > kg.IMPOSSIBLE / 2)[0]
            for x in ok[np.lexsort((u2[ok], u1[ok], -sc[ok]))]:
                k = s.value(u1[x], u2[x], wr[x])
                if lo <= k < hi:
                    items.append([k, float(sc[x]), ci])
                    if len(items) >= POOL:
                        break
            state["pool"] = merge_pool(state["pool"], items, POOL)
            state["candidates"] += s.done_pairs
            state["survivors"] += s.survivors
            state["progressions"] += 1
            state["done_by_cfg"][ci] += 1
            state["prog"] += 1
            state["step_seconds"][si] += time.perf_counter() - t_p
            _save_checkpoint(tag, D, st, state, t_seg)
            secs = time.perf_counter() - t_start
            bk, bc = _best_progress(state["pool"])
            progress(**base, pairings_done=state["candidates"],
                     rate=(state["candidates"] - done_start) / secs if secs else 0.0, best_k=bk, best_C2=bc)
            if after_progression:
                after_progression(D, si, i)
            _wait_if_paused(tag, D, cfg["kind"])
        state["step"] += 1
        state["prog"] = 0
    return True


def run_size(D, st, tag):
    """One size; returns its record, or None if stopped (the checkpoint keeps the work done)."""
    t_seg = time.perf_counter()
    state = _load_checkpoint(tag, D, st)
    if state is not None:
        print(f"{D} digits: resuming after {state['progressions']} progressions", flush=True)
    else:
        state = dict(pool=[], candidates=0, progressions=0, seconds=0.0)
    cfgs, steps = schedule(D, st["minutes"])
    lo, hi = max(2, 10 ** (D - 1)), 10 ** D
    method = "every k" if cfgs[0]["kind"] == "every k" else (
        "sweep" if all(c["kind"] == "sweep" for c in cfgs) else "forced")
    if st["cpu"]:
        if D > CPU_MAX:
            raise ValueError(f"--cpu runs every k and is meant for 1 to {CPU_MAX} digits")
        import kt_cpu
        res = kt_cpu.score_all(D, st["score_to"], keep=KEEP_CPU)
        state["pool"] = [[k, s, 0] for k, s in res]
        state["candidates"] = hi - lo
        state["progressions"] = 1
        method, cfgs, steps = "every k", [every_k_config(D)], []
        coverage = f"every squarefree k from {lo} to {hi - 1} (processor)"
    elif method == "every k":
        if not _every_k_gpu(D, st, tag, state, t_seg):
            return None
        coverage = f"every k from {lo} to {hi - 1} (k with p^2 | k for a prime p <= {kg.SQUARE_GUARD} skipped)"
    else:
        if not _progressions(D, cfgs, steps, st, tag, state, t_seg):
            return None
        coverage = ("even k only (2 forced: odd k carry 1/2 at p = 2); other primes below the score limit free unless "
                    "named: " + "; ".join(describe_step(D, cfgs[s["ci"]], s) for s in steps))
    progress(tag=tag, size=D, method=method, status="refining")
    best = refine([k for k, _, _ in state["pool"]], st["refine_to"], cpu=st["cpu"])
    cfg_of = {k: ci for k, _, ci in state["pool"]}
    score_of = {k: s for k, s, _ in state["pool"]}
    for b in best:
        k = int(b["k"])
        c = cfgs[cfg_of[k]]
        b["forced_residues"] = {str(p): k % m for p, m, _ in forced_list(c)} if c["kind"] != "every k" else {}
        b["config"] = c["label"]
        b["first_pass"] = score_of[k]
        b["seed"] = st["seed"]
    summary = []
    for i, c in enumerate(cfgs):
        keep = {x: c[x] for x in ("kind", "label", "j", "forced3", "forced1", "left_out", "g1", "outer", "g2", "filters",
                                  "combos", "progressions")}
        if c["kind"] != "every k":
            keep.update(log10_LM=c["log10_LM"], share=c["share"], pairings=c["pairings"],
                        progressions_done=state["done_by_cfg"][i], best_estimate=c["best_estimate"], added=c["added"])
        summary.append(keep)
    seconds = state["seconds"] + (time.perf_counter() - t_seg)
    rec = {"method": method, "coverage": coverage, "configs": summary,
           "steps": [dict(config=cfgs[s["ci"]]["label"], stage=s["level"], filters=s["filters"], first=s["j0"],
                          progressions=s["n"], planned_seconds=round(s["n"] * s["t"], 1),
                          seconds=round(state.get("step_seconds", [0.0] * len(steps))[i], 1))
                     for i, s in enumerate(steps)],
           "best": best, "candidates": state["candidates"],
           "candidates_are": "k scored" if method == "every k" else "pairings", "progressions": state["progressions"],
           "seconds": round(seconds, 1), "budget_seconds": None if method == "every k" else st["minutes"] * 60,
           "planned_seconds": None if method == "every k" else round(sum(s["n"] * s["t"] for s in steps), 1),
           "seed": st["seed"], "score_to": st["score_to"], "refine_to": stages_for(st["refine_to"])[-1]}
    if method != "every k":
        rec["survivors"] = state["survivors"]
    return rec


# ------------------------------------------------------------------ runs ----------
SCORE_TO_MIN, SCORE_TO_MAX = 253, 32767               # the card's scoring tables work for 253 to 2^15 - 1


def check_settings(tag, score_to, refine_to):
    """Refuse settings the record cannot use: score_to outside 253 to 32767, and refine_to below 10^8 unless the tag
    starts with "test" (kt_record, the figures and the panel table read C2_1e8 of every other run)."""
    if not SCORE_TO_MIN <= int(score_to) <= SCORE_TO_MAX:
        raise ValueError(f"score_to must be between {SCORE_TO_MIN} and {SCORE_TO_MAX}, not {score_to}")
    if int(refine_to) < 10 ** 8 and not str(tag).startswith("test"):
        raise ValueError(f"refine_to {refine_to} is below 10^8: only a tag starting with 'test' may refine less "
                         f"(tag {tag!r}); the record and the figures read C2_1e8")


def run(D1, D2, minutes, seed=0, tag="run1", score_to=SCORE_TO, refine_to=10 ** 8, cpu=False):
    """Sizes D1..D2 into runs/tag of kt_digits.json. True when finished, False when stopped (STOP file)."""
    if cpu and D2 > CPU_MAX:
        raise ValueError(f"--cpu is for 1 to {CPU_MAX} digits")
    check_settings(tag, score_to, refine_to)
    _lock()                                            # first the lock, then clear a stale Stop
    try:
        if os.path.exists(STOP_FILE):
            os.remove(STOP_FILE)
        return _run(D1, D2, minutes, seed, tag, score_to, refine_to, cpu)
    finally:
        _unlock()


def _run(D1, D2, minutes, seed, tag, score_to, refine_to, cpu):
    st = dict(minutes=float(minutes), seed=int(seed), score_to=int(score_to), refine_to=int(refine_to), cpu=bool(cpu),
              every_k_max=EVERY_K_MAX)

    old = load().get("run_settings", {}).get(tag)
    if old:
        diff = [x for x in ("minutes", "seed", "score_to", "refine_to") if x in old and old[x] != st[x]]
        if diff:
            msg = (f"tag {tag!r} already has finished sizes with other settings; stored: "
                   + ", ".join(f"{x} = {old[x]}" for x in diff) + "; new: " + ", ".join(f"{x} = {st[x]}" for x in diff)
                   + ". Use the same settings to resume, or a new tag (sizes already finished are not redone).")
            ledger(f"run {tag}: refused: {msg}")
            raise ValueError(msg)

    def settings(d):
        d["runs"].setdefault(tag, {})
        d["run_settings"][tag] = dict(st, sizes=[D1, D2])

    update_results(settings)
    ledger(f"run {tag}  sizes {D1}-{D2}  minutes={minutes}  seed {seed}  score_to {score_to}  refine_to {refine_to}"
           + ("  cpu" if cpu else ""))
    print(f"run {tag}: sizes {D1} to {D2}, {minutes} min a size above {EVERY_K_MAX} digits, seed {seed}", flush=True)
    for D in range(D1, D2 + 1):
        if stop_requested():
            break
        if str(D) in load()["runs"].get(tag, {}):
            continue
        rec = run_size(D, st, tag)
        if rec is None:
            break
        update_results(lambda d, D=D, rec=rec: d["runs"].setdefault(tag, {}).__setitem__(str(D), rec))
        _clear_checkpoint(tag)
        b = rec["best"][0] if rec["best"] else None
        line = (f"{D:>3} digits: " + (f"C2 = {b['C2_' + lab(rec['refine_to'])]:.5f}  k = {b['k']}" if b
                                      else "nothing found") + f"   [{rec['method']}, {rec['seconds']:.0f} s]")
        print(line, flush=True)
        ledger(f"run {tag}: {line.strip()}")
    else:
        ledger(f"run {tag}: finished sizes {D1}-{D2}")
        progress(tag=tag, status="finished", sizes=[D1, D2])
        return True
    print("stopped (STOP file); rerun the same command to resume", flush=True)
    ledger(f"run {tag}: stopped by the user")
    progress(tag=tag, status="stopped")
    return False


# ------------------------------------------------------------------ direct count ----------
def count(n_max=100_000):
    """Twin values of the best k of every size of every run (test runs left out), n < n_max, against 4 C2 sum.
    Holds the RUNNING lock (refuses while a search holds it) and writes only the count fields."""
    _lock()
    try:
        d = load()
        recs = [(tag, D, r["best"][0]["k"]) for tag, store in d.get("runs", {}).items() if not tag.startswith("test")
                for D, r in store.items() if r.get("best")]
        jobs = sorted({(int(k), n_max) for _, _, k in recs})
        with Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
            res = {k: (c, s) for k, c, s in pool.imap_unordered(tm.count_job, jobs)} if jobs else {}

        def apply(d):
            for tag, D, k in recs:
                r = d["runs"].get(tag, {}).get(D)
                if not r or not r.get("best") or r["best"][0]["k"] != k:
                    continue
                b = r["best"][0]
                c, s = res[int(k)]
                key = next(x for x in ("C2_1e8", "C2_1e7", "C2_1e6") if x in b)
                exp = 4 * b[key] * s
                b.update(twins_n_below=n_max, twins_found=c, twins_expected=round(exp, 1),
                         C2_from_count=c / (4 * s), count_z=(c - exp) / math.sqrt(exp))

        update_results(apply)
        print(f"counted {len(jobs)} k")
    finally:
        _unlock()


def _opt(a, name, conv, default):
    if name in a:
        i = a.index(name)
        v = conv(a[i + 1])
        del a[i:i + 2]
        return v
    return default


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["plan"]:
        x = [float(v) for v in a[1:4]]
        plan(int(x[0]) if x else 1, int(x[1]) if len(x) > 1 else 75, x[2] if len(x) > 2 else 2.0)
    elif a[:1] == ["run"] and len(a) >= 4:
        cpu = "--cpu" in a
        if cpu:
            a.remove("--cpu")
        sd = _opt(a, "--seed", int, 0)
        tg = _opt(a, "--tag", str, "run1")
        sc = _opt(a, "--score-to", int, SCORE_TO)
        rt = _opt(a, "--refine-to", lambda v: int(float(v)), 10 ** 8)
        try:
            ok = run(int(a[1]), int(a[2]), float(a[3]), seed=sd, tag=tg, score_to=sc, refine_to=rt, cpu=cpu)
        except ValueError as e:
            sys.exit(f"error: {e}")
        sys.exit(0 if ok else 3)
    elif a[:1] == ["count"]:
        count(int(a[1]) if len(a) > 1 else 100_000)
    else:
        print(__doc__)
