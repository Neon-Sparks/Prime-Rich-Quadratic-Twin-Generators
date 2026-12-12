// The base-z path (spiral.rs): x <- x^2 * g^bit modulo N = Norm(z^L -+ i) or Norm(z^L + w), the residue as n = 2L'
// signed real digits of the ring Z[T]/(T^n + 1) (gspiral, mirror) or Z[T]/(T^n - T^L' + 1) (espiral), T = beta = z^m.
// The digit of place k < L' is g_k = x_k + sigma * x_(k+L') * (i or w), sigma = +1 (gspiral) or -1 (mirror, espiral).
// Built after kernels.cl into the same programs with BASE (signed digits read into the transform, the centred
// three-prime rebuild bcoef, i128, iadd, isub), P3 and SPIRAL.
//   zpiece: for each place p < L': e_p and e_(p+L') from the square's coefficients (the fold: T^n = -1; or
//           T^(2L') = T^L' - 1, so T^j = T^(j-L') - T^(j-2L') for 2L' <= j < 3L' and T^j = -T^(j-3L') from 3L'), times g
//           where the step's bit is 1, G = (e_p, sigma * e_(p+L')), then K - 1 rounded divisions by beta: the
//           remainders are pieces 0 .. K-2 and the last quotient piece K-1. Written to pc (K pieces of two longs).
//   zcarry: for each place j < L': s_J = the sum of the pieces landing on J (piece t of place p lands on p + t, a
//           piece past L' - 1 comes back times u = T^L', u = i, -i or -w), d_j = r(s_j) + u^[j=0] * q(s_(j-1)) with
//           s = q * beta + r rounded; x_j = d_j's first coordinate, x_(j+L') = sigma times its second.
// A rounded division x / beta takes X = x * conj(beta) (modulo 2^128, exact by the host's bound) and each coordinate
// of X divided by M = Norm beta exactly (Moller-Granlund, one step, the quotient below 2^63).
// The lane's flag is set where a quotient would reach 2^63, the last piece is outside the bound (|coordinates| <= rc,
// norm <= R^2) or a digit is (|x| <= h, norm <= H^2): never on a sound card inside the bound.
// Per lane, lp holds ZPW words: L', K, kind (0 gspiral, 1 mirror, 2 espiral), g, beta (two longs), M (ulong), s, 0,
// dn, v (ulongs), R^2 (ulong), rc, h, H^2 (ulong), 0, 0.

#ifdef SPIRAL
#if !defined(BASE) || !defined(P3)
#error "the base-z path needs BASE and P3"
#endif

#define ZQ (LEN / 4)
#define ZPW 24

typedef struct { i128 a; i128 b; } z128;

inline ulong zw(__global const uint* par, const int i)
{
    return (ulong)par[i] | ((ulong)par[i + 1] << 32);
}

inline i128 ifrom(const long x)
{
    i128 r;
    r.lo = (ulong)x;
    r.hi = (x < 0L) ? -1L : 0L;
    return r;
}

// a * m modulo 2^128.
inline i128 zmul(const i128 a, const i128 m)
{
    i128 r;
    r.lo = a.lo * m.lo;
    r.hi = (long)(mul_hi(a.lo, m.lo) + a.lo * (ulong)m.hi + (ulong)a.hi * m.lo);
    return r;
}

// x * y in Z[i] or Z[w] (w^2 = -1 - w), modulo 2^128.
inline z128 rmul(const z128 x, const z128 y, const int eis)
{
    z128 r;
    if (eis) {
        const i128 bd = zmul(x.b, y.b);
        r.a = isub(zmul(x.a, y.a), bd);
        r.b = isub(iadd(zmul(x.a, y.b), zmul(x.b, y.a)), bd);
    } else {
        r.a = isub(zmul(x.a, y.a), zmul(x.b, y.b));
        r.b = iadd(zmul(x.a, y.b), zmul(x.b, y.a));
    }
    return r;
}

// round(x / M) = sign(x) * floor((|x| + floor(M/2)) / M); *bad where the quotient would reach 2^63 (then 0).
inline long dround(const i128 x, const ulong m, const uint s, const ulong dn, const ulong v, uint* bad)
{
    const int neg = x.hi < 0L;
    ulong lo = x.lo, hi = (ulong)x.hi;
    if (neg) {
        lo = ~lo + 1UL;
        hi = ~hi + ((lo == 0UL) ? 1UL : 0UL);
    }
    const ulong h2 = m >> 1;
    lo += h2;
    hi += (lo < h2) ? 1UL : 0UL;
    if ((hi >> (64u - s)) != 0UL) {
        *bad = 1u;
        return 0L;
    }
    const ulong u1 = (hi << s) | (lo >> (64u - s));
    const ulong u0 = lo << s;
    if (u1 >= (dn >> 1)) {
        *bad = 1u;
        return 0L;
    }
    const ulong p0 = v * u1;
    const ulong p1 = mul_hi(v, u1);
    const ulong q0 = p0 + u0;
    ulong q1 = p1 + u1 + 1UL + ((q0 < p0) ? 1UL : 0UL);
    ulong r = u0 - q1 * dn;
    if (r > q0) {
        q1 -= 1UL;
        r += dn;
    }
    if (r >= dn) {
        q1 += 1UL;
        r -= dn;
    }
    return neg ? (long)(0UL - q1) : (long)q1;
}

// x = q * beta + r, q rounded; returns r, q through *q.
inline z128 gdiv(const z128 x, __global const uint* par, const int eis, z128* q, uint* bad)
{
    z128 b, cb;
    b.a = ifrom((long)zw(par, 4));
    b.b = ifrom((long)zw(par, 6));
    if (eis) {
        cb.a = isub(b.a, b.b);
        cb.b = isub(ifrom(0L), b.b);
    } else {
        cb.a = b.a;
        cb.b = isub(ifrom(0L), b.b);
    }
    const z128 xx = rmul(x, cb, eis);
    const ulong m = zw(par, 8), dn = zw(par, 12), v = zw(par, 14);
    const uint s = par[10];
    q->a = ifrom(dround(xx.a, m, s, dn, v, bad));
    q->b = ifrom(dround(xx.b, m, s, dn, v, bad));
    const z128 qb = rmul(*q, b, eis);
    z128 r;
    r.a = isub(x.a, qb.a);
    r.b = isub(x.b, qb.b);
    return r;
}

// |x| for every long x (LONG_MIN included), as the model's unsigned_abs.
inline ulong uabs(const long x)
{
    return (x < 0L) ? 0UL - (ulong)x : (ulong)x;
}

// Sums and negations of longs modulo 2^64 (defined for every input, as the model's wrapping operations).
inline long wadd(const long x, const long y)
{
    return (long)((ulong)x + (ulong)y);
}

inline long wneg(const long x)
{
    return (long)(0UL - (ulong)x);
}

// The squared norm in 64 bits (modulo 2^64; exact within the bound).
inline ulong znorm(const long a, const long b, const int eis)
{
    const ulong s = (ulong)a * (ulong)a + (ulong)b * (ulong)b;
    return eis ? s - (ulong)a * (ulong)b : s;
}

// u * x for the kind's unit: i (0), -i (1), -w (2).
inline void zunit(long* a, long* b, const uint kind)
{
    const long x = *a, y = *b;
    if (kind == 0u) {
        *a = wneg(y);
        *b = x;
    } else if (kind == 1u) {
        *a = y;
        *b = wneg(x);
    } else {
        *a = y;
        *b = wadd(y, wneg(x));
    }
}

// The folded value of real place P (0 <= P < 2L').
inline i128 zfold(RPAR, const int P, const int lp, const int eis)
{
    if (!eis) return isub(bcoef(RARG, P), bcoef(RARG, P + 2 * lp));
    if (P < lp) return isub(isub(bcoef(RARG, P), bcoef(RARG, P + 2 * lp)), bcoef(RARG, P + 3 * lp));
    return iadd(bcoef(RARG, P), bcoef(RARG, P + lp));
}

__kernel void zpiece(__global const uint* a, __global long* pc, __global const uint* lp, __global const uint* bits,
                     const uint bw, const uint step, const uint ks, __global uint* flags)
{
    const size_t g = get_global_id(0);
    const uint nb = (uint)(g / ZQ);
    const int p = (int)(g % ZQ);
    __global const uint* par = lp + (size_t)nb * ZPW;
    const int lpp = (int)par[0];
    if (p >= lpp) return;
    const int k = (int)par[1];
    const uint kind = par[2];
    const int eis = kind == 2u;
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;
    i128 e1 = zfold(RARG, p, lpp, eis);
    i128 e2 = zfold(RARG, p + lpp, lpp, eis);
    if ((bits[(size_t)nb * bw + (step >> 5)] >> (step & 31u)) & 1u) {
        const i128 f = ifrom((long)par[3]);
        e1 = zmul(e1, f);
        e2 = zmul(e2, f);
    }
    z128 x;
    x.a = e1;
    x.b = (kind == 0u) ? e2 : isub(ifrom(0L), e2);
    __global long* out = pc + ((size_t)nb * ZQ + (size_t)p) * ks * 2;
    uint bad = 0u;
    for (int t = 0; t < k - 1; ++t) {
        z128 q;
        const z128 r = gdiv(x, par, eis, &q, &bad);
        out[2 * t] = (long)r.a.lo;
        out[2 * t + 1] = (long)r.b.lo;
        x = q;
    }
    const long la = (long)x.a.lo, lb = (long)x.b.lo;
    const ulong rc = (ulong)par[18];
    const int fits = x.a.hi == ((la < 0L) ? -1L : 0L) && x.b.hi == ((lb < 0L) ? -1L : 0L)
                     && uabs(la) <= rc && uabs(lb) <= rc;
    if (!fits || znorm(la, lb, eis) > zw(par, 16)) bad = 1u;
    out[2 * (k - 1)] = la;
    out[2 * (k - 1) + 1] = lb;
    if (bad) flags[nb] = 1u;
}

// s_J: the sum of the pieces landing on place J.
inline void zsum(__global const long* pcl, const int j, const int lpp, const int k, const uint kind, const uint ks, long* sa, long* sb)
{
    long a = 0L, b = 0L;
    for (int t = 0; t < k; ++t) {
        int p = j - t;
        int c = 0;
        while (p < 0) {
            p += lpp;
            ++c;
        }
        long va = pcl[((size_t)p * ks + (size_t)t) * 2];
        long vb = pcl[((size_t)p * ks + (size_t)t) * 2 + 1];
        for (int x = 0; x < c; ++x) zunit(&va, &vb, kind);
        a = wadd(a, va);
        b = wadd(b, vb);
    }
    *sa = a;
    *sb = b;
}

__kernel void zcarry(__global const long* pc, __global uint* zd, __global const uint* lp, const uint ks, __global uint* flags)
{
    const size_t g = get_global_id(0);
    const uint nb = (uint)(g / ZQ);
    const int j = (int)(g % ZQ);
    __global const uint* par = lp + (size_t)nb * ZPW;
    const int lpp = (int)par[0];
    if (j >= lpp) return;
    const int k = (int)par[1];
    const uint kind = par[2];
    const int eis = kind == 2u;
    __global const long* pcl = pc + (size_t)nb * ZQ * ks * 2;
    uint bad = 0u;
    long s1a, s1b, s0a, s0b;
    zsum(pcl, (j == 0) ? lpp - 1 : j - 1, lpp, k, kind, ks, &s1a, &s1b);
    zsum(pcl, j, lpp, k, kind, ks, &s0a, &s0b);
    z128 x1, x0, q1, q0;
    x1.a = ifrom(s1a);
    x1.b = ifrom(s1b);
    x0.a = ifrom(s0a);
    x0.b = ifrom(s0b);
    (void)gdiv(x1, par, eis, &q1, &bad);
    const z128 r0 = gdiv(x0, par, eis, &q0, &bad);
    long qa = (long)q1.a.lo, qb = (long)q1.b.lo;
    if (j == 0) zunit(&qa, &qb, kind);
    const long da = wadd((long)r0.a.lo, qa);
    const long db = wadd((long)r0.b.lo, qb);
    const long xb = (kind == 0u) ? db : wneg(db);
    const ulong h = (ulong)par[19];
    if (uabs(da) > h || uabs(xb) > h || znorm(da, db, eis) > zw(par, 20)) bad = 1u;
    __global uint* z = zd + (size_t)nb * (LEN / 2);
    // The low 32 bits (a digit within h is exact; a flagged one is void but defined, as in the model).
    z[j] = (uint)(ulong)da;
    z[j + lpp] = (uint)(ulong)xb;
    if (bad) flags[nb] = 1u;
}
#endif
