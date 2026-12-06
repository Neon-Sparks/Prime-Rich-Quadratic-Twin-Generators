"""Graphics-card search for squarefree k with a large twin constant C2(k) for P = k n^2 - 1, Q = k n^2 + 1.

  candidates   k = A0 + L*t, t = (M2*u1 + M1*u2) mod M, u1 and u2 from lists of admissible residues (Chinese
               remainder); L is the product of the forced moduli (p, or p^2 for class 0 so that p divides k once)
  admissible   group and filter primes are primes = 1 mod 4; at each, k must be in a best class (kt_math.best_table:
               0 or a non-residue, w = 0); primes = 3 mod 4 and 2 are either forced or plain score primes
  sieve        one bit vector per (filter prime, residue) over the sorted list U2; one thread per (u1, 64-bit word)
  score        sum of log((1 - w/p)/(1 - 1/p)^2) over every prime below SCORE_P not used by the layout, plus the
               constant factor of the forced, group and filter primes
  square guard every kernel that scores k (score, brute, ksum) gives IMPOSSIBLE when p^2 divides k for a prime
               p <= 251 that is not forced (forced primes divide k at most once by construction)
  refine       kernel ksum: sums of log twin factor, log C(P) factor, log C(Q) factor over odd primes to 10^6, 10^7,
               10^8 (two Legendre symbols per prime); the factors at p = 2 are added on the processor (two_logs)
  every k      kernel brute: every k in [lo, lo + n) scored by table (both parities), with the square guard

The layout (residue lists, tables, the value of each pairing) is built on the processor by `Layout`, which the
processor-only checks use; `Search` adds the graphics card. Nothing touches the card until a Search is made.

  python software/kt_gpu.py selftest      graphics-card checks against plain Python (needs the card)
"""
import math
import random
import sys
import time

import numpy as np

import _paths  # noqa: F401
import kt_math as tm

SCORE_P = 3000
SQUARE_GUARD = 251                   # square guard: p^2 | k is caught for every prime p <= SQUARE_GUARD not forced
IMPOSSIBLE = tm.IMPOSSIBLE

_cp = None


def cupy():
    """Import CuPy on first use only, so that the processor-only parts never touch the graphics card."""
    global _cp
    if _cp is None:
        import warnings
        warnings.filterwarnings("ignore", message="CUDA path could not be detected")
        import cupy as cp
        _cp = cp
    return _cp


KERNELS = r'''
#define IMPOSSIBLE (-1.0e6)

extern "C" __global__ void build_masks(const unsigned short* b, const unsigned char* allowed,
        const int* rowoff, const int* qs, int K, int n2, int W, long long total,
        unsigned long long* masks) {
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    int row = (int)(idx / W), w = (int)(idx % W);
    int k = 0;
    while (k + 1 < K && rowoff[k + 1] <= row) k++;
    int a = row - rowoff[k], q = qs[k];
    const unsigned short* bk = b + (long long)k * n2;
    const unsigned char* al = allowed + rowoff[k];
    unsigned long long v = 0;
    int j0 = w * 64;
    for (int bit = 0; bit < 64; bit++) {
        int j = j0 + bit;
        if (j >= n2) break;
        int r = a + bk[j];
        if (r >= q) r -= q;
        if (al[r]) v |= 1ULL << bit;
    }
    masks[idx] = v;
}

extern "C" __global__ void sieve(const unsigned long long* masks, const int* rowoff, const int* qs,
        const int* Mq, const unsigned short* a1, const int* thr, int K, int W, long long total,
        unsigned int* counter, unsigned int cap, int* out_i, int* out_j) {
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    int i = (int)(idx / W), w = (int)(idx % W);
    int t = thr[i], tw = t >> 6;
    const unsigned short* a = a1 + (long long)i * K;
    unsigned long long v = ~0ULL;
    if (w < tw) {
        for (int k = 0; k < K; k++) {
            v &= masks[(long long)(rowoff[k] + a[k]) * W + w];
            if (!v) return;
        }
    } else if (w > tw) {
        for (int k = 0; k < K; k++) {
            int r = (int)a[k] - Mq[k];
            if (r < 0) r += qs[k];
            v &= masks[(long long)(rowoff[k] + r) * W + w];
            if (!v) return;
        }
    } else {
        unsigned long long low = (1ULL << (t & 63)) - 1ULL;
        for (int k = 0; k < K; k++) {
            int r = (int)a[k] - Mq[k];
            if (r < 0) r += qs[k];
            unsigned long long x = masks[(long long)(rowoff[k] + a[k]) * W + w];
            unsigned long long y = masks[(long long)(rowoff[k] + r) * W + w];
            v &= (x & low) | (y & ~low);
            if (!v) return;
        }
    }
    unsigned int n = (unsigned int)__popcll(v);
    unsigned int pos = atomicAdd(counter, n);
    while (v) {
        int bit = __ffsll((long long)v) - 1;
        v &= v - 1;
        if (pos < cap) { out_i[pos] = i; out_j[pos] = w * 64 + bit; }
        pos++;
    }
}

// t mod q of a pairing, q < 2^16 (u1, u2 64-bit; c32 = 2^32 mod q; m1, m2, M = M1, M2, M mod q)
__device__ unsigned int t_mod(unsigned long long U1, unsigned long long U2, int wrap, unsigned int q,
        unsigned int c32, unsigned int m1, unsigned int m2, unsigned int Mm) {
    unsigned int l1 = (unsigned int)U1, h1 = (unsigned int)(U1 >> 32);
    unsigned int l2 = (unsigned int)U2, h2 = (unsigned int)(U2 >> 32);
    unsigned int r1 = (l1 % q + (h1 % q) * c32) % q;
    unsigned int r2 = (l2 % q + (h2 % q) * c32) % q;
    unsigned int a = (r1 * m2) % q + (r2 * m1) % q + (wrap ? q - Mm : 0u);
    return a % q;
}

// First-pass score. Guard primes first: t = gz mod gq means p^2 | k. Then table lookups over the score primes.
extern "C" __global__ void score(const int* out_i, const int* out_j, const long long* u1,
        const long long* u2, const int* thr, const int* sp, const int* c32, const int* m1p,
        const int* m2p, const int* Mp, const int* toff, const float* tab, int nsp,
        const unsigned int* gq, const unsigned int* gc32, const unsigned int* gm1, const unsigned int* gm2,
        const unsigned int* gM, const unsigned int* gz, int ng, float base, int n, float* out) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= n) return;
    int i = out_i[s], j = out_j[s];
    unsigned long long U1 = (unsigned long long)u1[i], U2 = (unsigned long long)u2[j];
    int wrap = j >= thr[i];
    for (int k = 0; k < ng; k++) {
        if (t_mod(U1, U2, wrap, gq[k], gc32[k], gm1[k], gm2[k], gM[k]) == gz[k]) { out[s] = IMPOSSIBLE; return; }
    }
    float acc = base;
    for (int k = 0; k < nsp; k++) {
        unsigned int a = t_mod(U1, U2, wrap, (unsigned int)sp[k], (unsigned int)c32[k], (unsigned int)m1p[k],
                               (unsigned int)m2p[k], (unsigned int)Mp[k]);
        acc += tab[toff[k] + a];
    }
    out[s] = acc;
}

__device__ int legendre(unsigned long long d, unsigned long long p) {
    if (d == 0) return 0;
    unsigned long long e = (p - 1) >> 1, x = d, r = 1;
    while (e) { if (e & 1) r = r * x % p; x = x * x % p; e >>= 1; }
    return (r == 1) ? 1 : -1;
}

// For each candidate and chunk of odd primes (p < 2^27): sums of log twin factor, log factor of C(P), of C(Q).
// r = k mod p. r = 0: twin 1/(1-1/p)^2, singles p/(p-1). Else c1 = (r/p), c2 = (-r/p), w = 2 + c1 + c2,
// twin (1 - w/p)/(1 - 1/p)^2, singles 1 - c/(p-1). Chunk 0 also applies the square guard (k mod p^2 from the
// same CRT data: gq = p^2, gm1, gm2, gM = M1, M2, M mod p^2, gz = the t mod p^2 with p^2 | k).
extern "C" __global__ void ksum(const long long* u1, const long long* u2, const unsigned char* wrap,
        const unsigned int* ps, const unsigned int* m1p, const unsigned int* m2p,
        const unsigned int* Mp, const unsigned int* A0p, const unsigned int* Lp,
        const unsigned int* gq, const unsigned int* gm1, const unsigned int* gm2, const unsigned int* gM,
        const unsigned int* gz, int ng, int ncand, int nchunk, int chunk, int nprimes, double* out) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)ncand * nchunk) return;
    int c = (int)(t / nchunk), ch = (int)(t % nchunk);
    unsigned long long U1 = (unsigned long long)u1[c], U2 = (unsigned long long)u2[c];
    int wr = wrap[c];
    double tw = 0.0, s1 = 0.0, s2 = 0.0;
    if (ch == 0) {
        for (int k = 0; k < ng; k++) {
            unsigned long long q = gq[k];
            unsigned long long tm = ((U1 % q) * gm2[k] + (U2 % q) * gm1[k] + (wr ? q - gM[k] : 0ULL)) % q;
            if (tm == gz[k]) { tw += IMPOSSIBLE; s1 += IMPOSSIBLE; s2 += IMPOSSIBLE; break; }
        }
    }
    int end = (ch + 1) * chunk;
    if (end > nprimes) end = nprimes;
    for (int k = ch * chunk; k < end; k++) {
        unsigned long long p = ps[k];
        double pd = (double)p, l1 = log1p(-1.0 / pd);
        unsigned long long tm = ((U1 % p) * m2p[k] + (U2 % p) * m1p[k] + (wr ? p - Mp[k] : 0ULL)) % p;
        unsigned long long r = (A0p[k] + (unsigned long long)Lp[k] * tm) % p;
        if (r == 0) {
            tw -= 2.0 * l1; s1 -= l1; s2 -= l1;
        } else {
            int c1 = legendre(r, p), c2 = legendre(p - r, p);
            double w = 2.0 + c1 + c2;
            if (w >= pd) tw += IMPOSSIBLE; else tw += log1p(-w / pd) - 2.0 * l1;
            s1 += log1p(-(double)c1 / (pd - 1.0));
            s2 += log1p(-(double)c2 / (pd - 1.0));
        }
    }
    out[3 * t] = tw; out[3 * t + 1] = s1; out[3 * t + 2] = s2;
}

// Every k = lo + i, 0 <= i < n (step 1, both parities), scored by table over the primes ps (2 included).
// The first ng primes are guard primes: mods[j] = p^2 there (p otherwise) and rbase[j] = lo mod mods[j];
// k = 0 mod p^2 scores IMPOSSIBLE, i.e. it is never kept. Keeps those above thr.
extern "C" __global__ void brute(const unsigned int* rbase, const unsigned int* mods, const unsigned int* ps,
        const int* toff, const float* tab, int nps, int ng, unsigned int n, float thr, unsigned int* counter,
        unsigned int cap, unsigned int* out_k, float* out_s) {
    unsigned int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    float acc = 0.0f;
    for (int j = 0; j < nps; j++) {
        unsigned int r = (unsigned int)(((unsigned long long)rbase[j] + i) % mods[j]);
        if (j < ng) {
            if (r == 0) return;
            r %= ps[j];
        }
        acc += tab[toff[j] + r];
    }
    if (acc > thr) {
        unsigned int pos = atomicAdd(counter, 1u);
        if (pos < cap) { out_k[pos] = i; out_s[pos] = acc; }
    }
}
'''

_mod = None
_fn = {}


def kernel(name):
    global _mod
    cp = cupy()
    if _mod is None:
        _mod = cp.RawModule(code=KERNELS)
    if name not in _fn:
        _fn[name] = _mod.get_function(name)
    return _fn[name]


def grid(total, block=256):
    return ((int(total) + block - 1) // block,), (block,)


def prod(xs):
    out = 1
    for x in xs:
        out *= x
    return out


# ------------------------------------------------------------------ forced classes ----------
def forced_zero(p):
    """Class 0 at p with p dividing k exactly once: modulus p^2, residues p*c for 1 <= c < p."""
    return (p, p * p, tuple(p * c for c in range(1, p)))


def forced_classes(p, residues=None):
    """Non-zero classes mod p (default: the non-zero best classes, i.e. the non-residues at p = 1 mod 4)."""
    if residues is None:
        residues = [a for a in range(1, p) if tm.best_table(p)[a]]
    return (p, p, tuple(int(r) for r in residues))


# ------------------------------------------------------------------ the layout (processor) ----------
class Layout:
    """Everything about a search that does not need the card: residue lists, tables, values of pairings."""

    def __init__(self, g1, g2, masks, forced=(), g1_outer=(), seed=0, label="", choice=None):
        """forced: list of (p, modulus, residues_allowed), modulus p or p^2 (class 0 only as p^2 with residues p*c,
        see forced_zero). choice: optional {p: residue mod modulus}; without it each forced prime gets an allowed
        residue drawn at random from `seed`."""
        self.label = label
        self.g1, self.g2, self.g1_outer = list(g1), list(g2), list(g1_outer)
        self.qs = list(masks)
        self.forced = [(int(p), int(m), tuple(int(r) for r in rs)) for p, m, rs in forced]
        self.fp = [p for p, _, _ in self.forced]
        self.seed = seed
        self.L = prod(m for _, m, _ in self.forced)
        self.A0 = 0
        rng = random.Random(seed)
        mod = 1
        self.choice = {}
        for p, m, rs in self.forced:                # one residue per forced prime, glued by CRT
            assert m in (p, p * p) and rs, (p, m)
            for r in rs:                            # p^2 never divides k at a forced prime
                assert 0 < r < m and (m == p or r % p == 0), (p, m, r)
            if choice:
                r = int(choice[p]) % m
                assert r in rs, f"{r} is not an allowed residue mod {m}"
            else:
                r = rng.choice(rs)
            self.choice[p] = r
            self.A0 += mod * ((r - self.A0) * pow(mod, -1, m) % m)
            mod *= m
        self.M1 = prod(self.g1 + self.g1_outer)
        self.M2 = prod(self.g2)
        self.M = self.M1 * self.M2
        assert self.M1 < 2 ** 62 and self.M2 < 2 ** 40, (self.M1, self.M2)
        sieve_primes = self.g1 + self.g1_outer + self.g2 + self.qs
        assert all(p % 4 == 1 for p in sieve_primes), "group and filter primes must be 1 mod 4"
        everything = self.fp + sieve_primes
        assert len(set(everything)) == len(everything), "a prime is used twice"
        top = max(everything)
        assert max(self.qs) < 65536
        used = set(everything)
        self.sp = [p for p in tm.small_primes(max(SCORE_P, top + 200)) if p not in used]
        assert self.sp[-1] < 2 ** 15
        self.guard = [p for p in tm.small_primes(SQUARE_GUARD + 1) if p not in self.fp]
        # every candidate has a known class at the forced, group and filter primes, so their factor is a constant
        self.base = (sum(float(tm.log_factor_table(p)[self.choice[p] % p]) for p in self.fp)
                     + sum(float(tm.log_factor_table(p)[0]) for p in sieve_primes))
        # square guard data: k = 0 mod p^2  <=>  t = gz mod p^2
        q = np.array([p * p for p in self.guard], np.int64)
        self.g_q = q
        self.g_z = np.array([(-self.A0) * pow(self.L, -1, int(x)) % int(x) for x in q], np.int64)
        self._ok = {}
        t0 = time.perf_counter()
        self.u1_base = self.classes(self.g1, self.M1, self.M2)
        self.outer = self.classes(self.g1_outer, self.M1, self.M2) if self.g1_outer else np.zeros(1, np.int64)
        self.u2 = self.classes(self.g2, self.M2, self.M1)
        self.n_in, self.n2 = len(self.u1_base), len(self.u2)
        self.n1 = self.n_in * len(self.outer)
        self.pairings = self.n1 * self.n2
        self.W = (self.n2 + 63) // 64
        self.setup_s = time.perf_counter() - t0

    # the family: change these two to search another pair of polynomials
    def best_a(self, p):
        return tm.best_table(p)

    def logtab_a(self, p):
        return tm.log_factor_table(p).astype(np.float32)

    def a_of_t(self, p):
        """k mod p as a function of t mod p."""
        return (self.A0 % p + (self.L % p) * np.arange(p, dtype=np.int64)) % p

    def ok(self, p):
        """Boolean over t mod p: is k = A0 + L*t in a best class at p?"""
        if p not in self._ok:
            self._ok[p] = self.best_a(p)[self.a_of_t(p)]
        return self._ok[p]

    def classes(self, group, m_this, m_other):
        inv_other = pow(m_other, -1, m_this)
        res = np.zeros(1, np.int64)
        for p in group:
            ok = np.nonzero(self.ok(p))[0]
            e = (m_this // p) * pow(m_this // p, -1, p)
            c = np.array([(int(a) * e * inv_other) % m_this for a in ok], np.int64)
            res = (res[:, None] + c[None, :]).ravel() % m_this
        return np.sort(res)

    def value(self, u1, u2, wrap):
        t = self.M2 * int(u1) + self.M1 * int(u2) - (self.M if wrap else 0)
        return self.A0 + self.L * t

    def split(self, k):
        t, rem = divmod(k - self.A0, self.L)
        assert rem == 0 and 0 <= t < self.M, "k is not on this progression"
        u1 = (t % self.M1) * pow(self.M2, -1, self.M1) % self.M1
        u2 = (t % self.M2) * pow(self.M1, -1, self.M2) % self.M2
        return u1, u2, int(self.M2 * u1 + self.M1 * u2 >= self.M)

    def brute(self, chunk=10 ** 7):
        """Every k = A0 + L*t, 0 <= t < M, in a best class at all group and filter primes (plain numpy)."""
        out = []
        for lo in range(0, self.M, chunk):
            t = np.arange(lo, min(lo + chunk, self.M), dtype=np.int64)
            for p in sorted(self.g1 + self.g1_outer + self.g2 + self.qs):
                t = t[self.ok(p)[t % p]]
            out.extend(self.A0 + self.L * int(x) for x in t)
        return out

    def emulate(self):
        """The pairing and filtering done in plain Python, the card's job in miniature (for small layouts)."""
        out = []
        for c in self.outer:
            for b in self.u1_base:
                u1 = (int(b) + int(c)) % self.M1
                for u2 in self.u2:
                    wrap = self.M2 * u1 + self.M1 * int(u2) >= self.M
                    t = self.M2 * u1 + self.M1 * int(u2) - (self.M if wrap else 0)
                    if all(self.ok(q)[t % q] for q in self.qs):
                        out.append(self.A0 + self.L * t)
        return sorted(out)

    def squareful(self, k):
        """True if p^2 | k for a guard prime (p <= SQUARE_GUARD, not forced)."""
        return any(k % (p * p) == 0 for p in self.guard)

    def score_py(self, k):
        if self.squareful(k):
            return IMPOSSIBLE
        return self.base + sum(float(tm.log_factor_table(p)[k % p]) for p in self.sp)


# ------------------------------------------------------------------ the card ----------
class Search(Layout):
    def __init__(self, *args, **kw):
        super().__init__(*args, **kw)
        cp = cupy()
        self.d_base, self.d_u2 = cp.asarray(self.u1_base), cp.asarray(self.u2)
        K = len(self.qs)
        qs = np.array(self.qs, np.int64)
        self.rowoff = np.concatenate([[0], np.cumsum(qs)[:-1]]).astype(np.int32)
        rows = int(qs.sum())
        self.d_qs = cp.asarray(qs.astype(np.int32))
        self.d_q64 = cp.asarray(qs)
        self.d_rowoff = cp.asarray(self.rowoff)
        self.d_Mq = cp.asarray(np.array([self.M % q for q in self.qs], np.int32))
        self.m2q = cp.asarray(np.array([self.M2 % q for q in self.qs], np.int64))
        m1q = cp.asarray(np.array([self.M1 % q for q in self.qs], np.int64))
        b = ((self.d_u2[None, :] % self.d_q64[:, None]) * m1q[:, None] % self.d_q64[:, None]).astype(cp.uint16)
        allowed = cp.asarray(np.concatenate([self.ok(q) for q in self.qs]).astype(np.uint8))
        self.masks = cp.zeros(rows * self.W, cp.uint64)
        total = rows * self.W
        kernel("build_masks")(*grid(total), (b, allowed, self.d_rowoff, self.d_qs, np.int32(K), np.int32(self.n2),
                                             np.int32(self.W), np.int64(total), self.masks))
        del b
        sp = np.array(self.sp, np.int64)
        self.d_sp = cp.asarray(sp.astype(np.int32))
        self.d_c32 = cp.asarray((2 ** 32 % sp).astype(np.int32))
        self.d_m1p = cp.asarray(np.array([self.M1 % p for p in self.sp], np.int32))
        self.d_m2p = cp.asarray(np.array([self.M2 % p for p in self.sp], np.int32))
        self.d_Mp = cp.asarray(np.array([self.M % p for p in self.sp], np.int32))
        self.d_toff = cp.asarray(np.concatenate([[0], np.cumsum(sp)[:-1]]).astype(np.int32))
        self.d_tab = cp.asarray(np.concatenate([self.logtab_a(p)[self.a_of_t(p)] for p in self.sp]))
        g = [int(x) for x in self.g_q]
        u32 = lambda xs: cp.asarray(np.array(xs, np.uint32))  # noqa: E731
        self.d_gq, self.d_gz = u32(g), u32(self.g_z)
        self.d_gc32 = u32([2 ** 32 % q for q in g])
        self.d_gm1, self.d_gm2 = u32([self.M1 % q for q in g]), u32([self.M2 % q for q in g])
        self.d_gM = u32([self.M % q for q in g])

    def thresholds(self, u1b):
        cp = cupy()
        x = (self.M1 - u1b)
        q0 = cp.floor(x.astype(cp.float64) * (float(self.M2) / float(self.M1))).astype(cp.int64)
        r = (x.astype(cp.uint64) * cp.uint64(self.M2)
             - q0.astype(cp.uint64) * cp.uint64(self.M1)).view(cp.int64)
        q0 = q0 - (r < 0).astype(cp.int64) + (r >= self.M1).astype(cp.int64)
        return cp.searchsorted(self.d_u2, q0 + 1, side="left").astype(cp.int32)

    def run(self, keep_top=300, keep_all=False, progress=True, cap=1 << 25, minutes=None, stop=None,
            on_progress=None):
        """Sieve and score. Returns (u1, u2, wrap, score) of the kept pairings. `stop` is an optional function
        returning True to stop early; `on_progress(dict(pairings_done, rate, seconds))` is called about every 2 s.
        A squareful k (guard) is kept with score IMPOSSIBLE when keep_all, otherwise it sinks to the bottom."""
        cp = cupy()
        K, W = len(self.qs), self.W
        batch = max(1, min(self.n_in, (1 << 30) // W, 1 << 20))
        counter = cp.zeros(1, cp.uint32)
        out_i, out_j = cp.empty(cap, cp.int32), cp.empty(cap, cp.int32)
        scores = cp.empty(cap, cp.float32)
        keep, kept = [], 0
        survivors = done_pairs = 0
        t0 = last = last_cb = time.perf_counter()
        self.complete = True

        def report(now):
            secs = now - t0
            on_progress(dict(pairings_done=done_pairs, rate=done_pairs / secs if secs > 0 else 0.0, seconds=secs))

        for c in self.outer:
            for start in range(0, self.n_in, batch):
                if (minutes is not None and time.perf_counter() - t0 > minutes * 60) or (stop and stop()):
                    self.complete = False
                    break
                u1b = (self.d_base[start:start + batch] + int(c)) % self.M1
                thrb = self.thresholds(u1b)
                n = len(u1b)
                a1 = ((u1b[:, None] % self.d_q64[None, :]) * self.m2q[None, :]
                      % self.d_q64[None, :]).astype(cp.uint16)
                counter[0] = 0
                total = n * W
                kernel("sieve")(*grid(total), (self.masks, self.d_rowoff, self.d_qs, self.d_Mq, a1, thrb,
                                               np.int32(K), np.int32(W), np.int64(total), counter,
                                               np.uint32(cap), out_i, out_j))
                ns = int(counter[0])
                if ns > cap:
                    raise RuntimeError(f"survivor buffer too small: {ns} > {cap}")
                survivors += ns
                done_pairs += n * self.n2
                if ns:
                    kernel("score")(*grid(ns), (out_i, out_j, u1b, self.d_u2, thrb, self.d_sp, self.d_c32,
                                                self.d_m1p, self.d_m2p, self.d_Mp, self.d_toff, self.d_tab,
                                                np.int32(len(self.sp)), self.d_gq, self.d_gc32, self.d_gm1,
                                                self.d_gm2, self.d_gM, self.d_gz, np.int32(len(self.guard)),
                                                np.float32(self.base), np.int32(ns), scores))
                    sc = scores[:ns]
                    sel = cp.arange(ns) if (keep_all or ns <= keep_top) else _top_by_score(cp, sc, out_i[:ns], out_j[:ns], keep_top)
                    ii, jj = out_i[sel], out_j[sel]
                    keep.append((cp.asnumpy(u1b[ii]), cp.asnumpy(self.d_u2[jj]),
                                 cp.asnumpy(jj >= thrb[ii]).astype(np.uint8), cp.asnumpy(sc[sel])))
                    kept += len(ii)
                    if not keep_all and kept > 3_000_000:
                        cols = [np.concatenate(col) for col in zip(*keep)]
                        best = np.lexsort((cols[2], cols[1], cols[0], cols[3]))[::-1][:300_000]   # ties: by u1, u2, flag
                        keep, kept = [tuple(col[best] for col in cols)], 300_000
                now = time.perf_counter()
                if on_progress and now - last_cb > 2:
                    last_cb = now
                    report(now)
                if progress and now - last > 20:
                    last = now
                    print(f"  {done_pairs / self.pairings:7.2%} of pairings  {survivors:,} survivors  {now - t0:.0f}s",
                          flush=True)
            if not self.complete:
                break
        cp.cuda.Device().synchronize()
        self.sieve_s = time.perf_counter() - t0
        self.survivors, self.done_pairs = survivors, done_pairs
        if on_progress:
            report(time.perf_counter())
        if not keep:
            z = np.zeros(0, np.int64)
            return z, z, np.zeros(0, np.uint8), np.zeros(0, np.float32)
        return tuple(np.concatenate(col) for col in zip(*keep))

    def logsums(self, u1, u2, wrap, primes, chunk=512):
        """For each candidate: (log twin, log C(P), log C(Q)) factors summed over `primes` (odd, < 2^27), with the
        square guard (all three get IMPOSSIBLE when p^2 | k, p <= SQUARE_GUARD not forced, once per call). The factors
        at p = 2 are not included: see two_logs."""
        cp = cupy()
        ncand = len(u1)
        primes = np.asarray(primes, np.uint32)
        assert len(primes) == 0 or (primes.min() > 2 and primes.max() < 2 ** 27)
        d_ps = cp.asarray(primes)
        m1, m2 = tm.big_mod(self.M1, primes), tm.big_mod(self.M2, primes)
        mm = (m1 * m2 % primes.astype(np.uint64))
        args = [cp.asarray(x.astype(np.uint32)) for x in (m1, m2, mm, tm.big_mod(self.A0, primes),
                                                           tm.big_mod(self.L, primes))]
        g = [int(x) for x in self.g_q]
        u32 = lambda xs: cp.asarray(np.array(xs, np.uint32))  # noqa: E731
        gargs = (u32(g), u32([self.M1 % q for q in g]), u32([self.M2 % q for q in g]), u32([self.M % q for q in g]),
                 u32(self.g_z), np.int32(len(g)))
        nchunk = max(1, (len(primes) + chunk - 1) // chunk)
        u1, u2, wrap = np.asarray(u1, np.int64), np.asarray(u2, np.int64), np.asarray(wrap, np.uint8)
        step = max(1, int(1.0e8) // max(1, len(primes)))
        res = np.empty((ncand, 3))
        for lo in range(0, ncand, step):
            n = min(step, ncand - lo)
            out = cp.zeros(n * nchunk * 3, cp.float64)
            kernel("ksum")(*grid(n * nchunk, 128), (
                cp.asarray(u1[lo:lo + n]), cp.asarray(u2[lo:lo + n]), cp.asarray(wrap[lo:lo + n]), d_ps, *args,
                *gargs, np.int32(n), np.int32(nchunk), np.int32(chunk), np.int32(len(primes)), out))
            res[lo:lo + n] = cp.asnumpy(out.reshape(n, nchunk, 3).sum(axis=1))
        return res

    def two_logs(self, u1, u2, wrap):
        """The factors at p = 2 as logs (twin, C(P), C(Q)): 1 for even k, 1/2 each for odd k."""
        out = np.zeros((len(u1), 3))
        for i, (a, b, w) in enumerate(zip(u1, u2, wrap)):
            if self.value(a, b, w) % 2:
                out[i] = math.log(0.5)
        return out


def refiner():
    """A Search with L = 1 and M about 1.1 * 10^13, used for its exact products (logsums) on any k below 10^13."""
    return Search([5, 13, 17, 29, 37], [41, 53, 61, 73], [89], label="refiner")


def _top_by_score(cp, sc, ii, jj, top):
    """Indices of the `top` highest scores; equal scores at the cut-off are ordered by (i, j), so the choice does not
    depend on the order the survivors were written in."""
    order = cp.lexsort(cp.stack([jj.astype(cp.float64), ii.astype(cp.float64), sc.astype(cp.float64)]))
    return order[len(sc) - top:]


# ------------------------------------------------------------------ every k in a block ----------
_BRUTE = {}


def _brute_tables(score_to):
    if score_to not in _BRUTE:
        cp = cupy()
        assert score_to > SQUARE_GUARD + 1
        ps = tm.small_primes(score_to)
        ng = sum(1 for p in ps if p <= SQUARE_GUARD)
        mods = [p * p if j < ng else p for j, p in enumerate(ps)]
        _BRUTE[score_to] = dict(
            ps=ps, ng=ng, mods=mods, d_ps=cp.asarray(np.array(ps, np.uint32)), d_mods=cp.asarray(np.array(mods, np.uint32)),
            d_off=cp.asarray(np.concatenate([[0], np.cumsum(ps)[:-1]]).astype(np.int32)),
            d_tab=cp.asarray(np.concatenate([tm.log_factor_table(p).astype(np.float32) for p in ps])))
    return _BRUTE[score_to]


def brute_block(lo, n, thr=-1.0e5, score_to=SCORE_P, cap=1 << 22):
    """Every k in [lo, lo + n) (both parities) scored over the primes below score_to (2 included), squareful k at
    p <= SQUARE_GUARD never kept. Returns (k, score, m): the kept k (int64) and scores (float32), m = the number above
    thr (if m > cap only cap of them are returned: raise thr and repeat)."""
    cp = cupy()
    assert 0 < n < 2 ** 32 and thr > IMPOSSIBLE / 2
    T = _brute_tables(score_to)
    rbase = cp.asarray(np.array([lo % m for m in T["mods"]], np.uint32))
    counter = cp.zeros(1, cp.uint32)
    out_k, out_s = cp.empty(cap, cp.uint32), cp.empty(cap, cp.float32)
    kernel("brute")(*grid(n), (rbase, T["d_mods"], T["d_ps"], T["d_off"], T["d_tab"], np.int32(len(T["ps"])),
                               np.int32(T["ng"]), np.uint32(n), np.float32(thr), counter, np.uint32(cap), out_k, out_s))
    m = int(counter[0])
    got = min(m, cap)
    return lo + cp.asnumpy(out_k[:got]).astype(np.int64), cp.asnumpy(out_s[:got]), m


# ------------------------------------------------------------------ checks on the card ----------
def _check_constants(name, s, ks, limit):
    """C2, C(P), C(Q) of the k in ks from the card (ksum + p = 2) against kt_math.constants with the same limit."""
    ok = True
    pr = tm.odd_primes(limit)
    sp = [s.split(k) for k in ks]
    u1, u2, wr = (np.array([x[i] for x in sp]) for i in range(3))
    logs = s.logsums(u1, u2, wr, pr) + s.two_logs(u1, u2, wr)
    worst = 0.0
    for k, (lt, l1, l2) in zip(ks, logs):
        c = tm.constants(k, limit)
        for got, want in ((math.exp(lt), c["C2"]), (math.exp(l1), c["C_P"]), (math.exp(l2), c["C_Q"])):
            worst = max(worst, abs(got - want) / want)
    good = worst < 1e-9
    ok &= good
    print(f"[{name}] C2, C(P), C(Q) of {len(ks)} k to {limit:.0e}, card vs Python: worst relative difference "
          f"{worst:.1e} -> {'ok' if good else 'MISMATCH'}")
    return ok


def _layout_case(name, s):
    ok = True
    u1, u2, wrap, sc = s.run(keep_all=True, progress=False)
    got = sorted(s.value(a, b, w) for a, b, w in zip(u1, u2, wrap))
    ref = s.brute()
    emu_note = ""
    if s.pairings <= 200_000:
        emu = s.emulate()
        ref_same = emu == ref
        ok &= ref_same
        emu_note = f", emulate {'identical' if ref_same else 'DIFFERENT'}"
    same = got == ref
    ok &= same
    print(f"[{name}] {s.pairings:,} pairings: card {len(got):,} survivors, plain numpy {len(ref):,}{emu_note} -> "
          f"{'identical' if same else 'MISMATCH'}")
    rng = np.random.default_rng(1)
    idx = list(rng.choice(len(u1), size=min(500, len(u1)), replace=False))
    idx += list(np.nonzero(sc <= IMPOSSIBLE / 2)[0][:50])
    worst = 0.0
    for k in idx:
        val = s.value(u1[k], u2[k], wrap[k])
        worst = max(worst, abs(s.score_py(val) - float(sc[k])))
    n_imp = int(np.sum(sc <= IMPOSSIBLE / 2))
    n_sq_all = sum(1 for v in got if s.squareful(v))
    good = worst < 2e-3 and n_imp == n_sq_all
    ok &= good
    print(f"[{name}] card score vs Python on {len(idx)} survivors: worst log difference {worst:.1e}; "
          f"square guard {n_imp:,} on the card, {n_sq_all:,} in Python -> {'ok' if good else 'MISMATCH'}")
    top = np.argsort(sc)[::-1]
    ks = []
    for k in top:
        v = s.value(u1[k], u2[k], wrap[k])
        if v > 0 and v not in ks:
            ks.append(v)
        if len(ks) == 5:
            break
    ok &= _check_constants(name, s, ks, 10 ** 6)
    return ok


def _every_k_case(name, lo, n, score_to=SCORE_P):
    ok = True
    t0 = time.perf_counter()
    ks, sc, m = brute_block(lo, n, cap=n)
    kernel_s = time.perf_counter() - t0
    k_all = np.arange(lo, lo + n, dtype=np.int64)
    keep = np.ones(n, bool)
    for p in tm.small_primes(SQUARE_GUARD + 1):
        keep &= (k_all % (p * p)) != 0
    ref = k_all[keep]
    order = np.argsort(ks)
    ks, sc = ks[order], sc[order]
    same = m == len(ks) and np.array_equal(ks, ref)
    ok &= same
    print(f"[{name}] every k in [{lo}, {lo + n}): card kept {len(ks):,} (squareful at p <= {SQUARE_GUARD} left out), "
          f"plain numpy {len(ref):,} -> {'identical' if same else 'MISMATCH'}  ({n / kernel_s:.2e} k/s incl. copy)")
    rng = np.random.default_rng(2)
    pick = rng.choice(len(ks), size=min(200_000, len(ks)), replace=False)
    kk = ks[pick]
    want = np.zeros(len(kk))
    for p in tm.small_primes(score_to):
        want += tm.log_factor_table(p)[kk % p]
    worst = float(np.max(np.abs(want - sc[pick].astype(np.float64)))) if len(kk) else 0.0
    good = worst < 2e-3
    ok &= good
    print(f"[{name}] card score vs Python on {len(kk):,} k: worst log difference {worst:.1e} -> "
          f"{'ok' if good else 'MISMATCH'}")
    thr = float(np.sort(sc)[-1000])
    k2, s2, m2 = brute_block(lo, n, thr=thr)
    want2 = set(int(x) for x in ks[sc > np.float32(thr)])
    good = m2 == len(want2) and set(int(x) for x in k2) == want2
    ok &= good
    print(f"[{name}] with a threshold: card kept {m2:,}, the same k as the full list above it -> "
          f"{'ok' if good else 'MISMATCH'}")
    best5 = [int(x) for x in ks[np.argsort(sc)[::-1][:5]]]
    r = refiner()
    ok &= _check_constants(name + ", refiner", r, best5, 10 ** 6)
    ok &= _check_constants(name + ", refiner", r, best5[:2], 10 ** 7)
    return ok


def _rate_case():
    """Sieve rate on a larger forced layout (about 25 digits), run for 15 seconds."""
    forced = [forced_zero(p) for p in (2, 3, 7, 11, 19, 23)]
    masks = [109, 113, 137, 149, 157, 173, 181, 193, 197, 229, 233, 241, 257, 269]
    s = Search([53, 61, 73], [5, 89, 97, 101], masks, forced=forced, g1_outer=[13, 17, 29, 37, 41], seed=7,
               label="rate")
    s.run(keep_top=300, progress=False, minutes=0.25)
    rate = s.done_pairs / s.sieve_s
    print(f"[rate] forced layout, L*M = 10^{math.log10(s.L * s.M):.1f}, U2 {s.n2:,}, {len(s.qs)} filters: "
          f"{s.done_pairs:.2e} pairings in {s.sieve_s:.1f} s = {rate:.2e} pairings/s, {s.survivors:,} survivors")
    return rate


def selftest():
    ok = True
    t0 = time.perf_counter()
    cases = [("sweep", Search([5, 13, 17, 29], [37, 41], [53, 61], label="sweep")),
             ("forced", Search([29], [5, 17, 41], [53, 61], forced=[forced_zero(2), forced_zero(3), forced_zero(7),
                                                                       forced_zero(11), forced_classes(13)],
                               g1_outer=[37], seed=3, label="forced")),
             ("forced + outer", Search([13, 17], [41], [53, 61], forced=[forced_zero(2), forced_zero(3),
                                                                           forced_classes(5)],
                                       g1_outer=[29, 37], seed=4, label="forced + outer"))]
    for name, s in cases:
        ok &= _layout_case(name, s)
    ok &= _every_k_case("every k, 9 digits", 123_456_789, 10 ** 7)
    _rate_case()
    print(f"selftest time {time.perf_counter() - t0:.0f} s")
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if sys.argv[1:2] == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    print(__doc__)
