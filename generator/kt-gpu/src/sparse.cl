// The three-term path (sparse.rs): x <- x^2 * g^bit modulo a multiple M = B^D - t*B^Q + u of N, for roof, gm-norm
// and em-norm. Built after kernels.cl into the same programs with BASE (signed digits read into the transform, the
// centred three-prime rebuild bcoef, i128, iadd), P3 and these of its own:
//   SPARSE, SB (the digit base B = 2^w or 3^w, below 2^31).
// A residue is L = D + K signed digits base B of one lane (LEN/2 words per lane, zero from L on), every digit at most
// the lane's hd in size. After the transform (fwd0 / fwd / lsq / inv) the residue arrays hold the acyclic square's
// coefficients c_j, j < 2L - 1, modulo the three primes.
//   sfold:  e_p = f * sum over the lane's taps (shift, lo, hi, mult) with lo <= p < hi of mult * c_(p + shift), for
//           p < D (the reduction of every place from D on by X^D = t X^Q - u, worked out by the host as runs of
//           equal shift and multiplier; the tap (0, 0, D, 1) is c_p itself). f is the lane's base g where the step's
//           bit is 1, else 1. Arithmetic modulo 2^128, exact because the host's bound keeps every |e_p| below 2^127.
//           Written to ev (two words per place, zero from D on).
//   scarry: two rounds of balanced carries base B: each e_i is cut into K balanced digits (the last what is left
//           after K - 1 splits), s_j sums the digits landing on place j; then d_j = r(s_j) + q(s_(j-1)) with
//           s_j = q(s_j)*B + r(s_j), r balanced. Places D .. L - 1 keep what lands there (no wrap): the next square
//           has 2L - 1 coefficients and the host's taps reduce all of them.
// A last piece above B/2 in size, a digit above hd, or a nonzero digit from L on sets the lane's flag (never on a
// sound card inside the bound).
// Per lane, lp holds SLPW words: D, L, K, hd, the number of taps, the first tap's index, g, 0. A tap is STW words:
// shift, lo, hi, mult (128 bits, two's complement, least significant word first).

#ifdef SPARSE
#if !defined(BASE) || !defined(P3) || !defined(SB)
#error "the three-term path needs BASE, P3 and SB"
#endif

#define SHALF (LEN / 2)
#define SHB ((long)(SB / 2u))
#define SLPW 8
#define STW 7
#define SCNT 16

// a * m modulo 2^128.
inline i128 imul(const i128 a, const i128 m)
{
    i128 r;
    r.lo = a.lo * m.lo;
    r.hi = (long)(mul_hi(a.lo, m.lo) + a.lo * (ulong)m.hi + (ulong)a.hi * m.lo);
    return r;
}

__kernel void sfold(__global const uint* a, __global ulong* ev, __global const uint* lp, __global const uint* taps,
                    __global const uint* bits, const uint bw, const uint step)
{
    const size_t g = get_global_id(0);
    const uint nb = (uint)(g / SHALF);
    const int p = (int)(g % SHALF);
    __global const uint* par = lp + (size_t)nb * SLPW;
    __global ulong* out = ev + ((size_t)nb * SHALF + (size_t)p) * 2;
    if (p >= (int)par[0]) {
        out[0] = 0UL;
        out[1] = 0UL;
        return;
    }
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;
    i128 e;
    e.lo = 0UL;
    e.hi = 0L;
    const uint nt = par[4];
    __global const uint* tp = taps + (size_t)par[5] * STW;
    for (uint i = 0; i < nt; ++i, tp += STW) {
        if (p < (int)tp[1] || p >= (int)tp[2]) continue;
        const i128 c = bcoef(r1, r2, r3, p + (int)tp[0]);
        i128 m;
        m.lo = (ulong)tp[3] | ((ulong)tp[4] << 32);
        m.hi = (long)((ulong)tp[5] | ((ulong)tp[6] << 32));
        e = iadd(e, imul(c, m));
    }
    if ((bits[(size_t)nb * bw + (step >> 5)] >> (step & 31u)) & 1u) {
        i128 f;
        f.lo = (ulong)par[6];
        f.hi = 0L;
        e = imul(e, f);
    }
    out[0] = e.lo;
    out[1] = (ulong)e.hi;
}

// v = q*B + r with r balanced (in (-B/2, B/2]); returns r, v becomes q. Long division of |v| in 32-bit pieces.
inline long ssplit(i128* v)
{
    const int neg = v->hi < 0;
    ulong lo = v->lo, hi = (ulong)v->hi;
    if (neg) {
        lo = ~lo + 1UL;
        hi = ~hi + ((lo == 0UL) ? 1UL : 0UL);
    }
    const ulong ub = (ulong)SB;
    const ulong h1 = hi >> 32, h0 = hi & 0xffffffffUL;
    const ulong q3 = h1 / ub;
    ulong r = h1 % ub;
    ulong x = (r << 32) | h0;
    const ulong q2 = x / ub;
    r = x % ub;
    x = (r << 32) | (lo >> 32);
    const ulong q1 = x / ub;
    r = x % ub;
    x = (r << 32) | (lo & 0xffffffffUL);
    const ulong q0 = x / ub;
    r = x % ub;
    i128 q;
    q.lo = (q1 << 32) | q0;
    q.hi = (long)((q3 << 32) | q2);
    long rr = (long)r;
    if (neg) {
        // q = -q, rr = -rr
        q.lo = ~q.lo + 1UL;
        q.hi = (long)(~(ulong)q.hi + ((q.lo == 0UL) ? 1UL : 0UL));
        rr = -rr;
    }
    i128 one;
    one.lo = 1UL;
    one.hi = 0L;
    if (2 * rr > (long)SB) {
        rr -= (long)SB;
        q = iadd(q, one);
    } else if (2 * rr <= -(long)SB) {
        rr += (long)SB;
        q = isub(q, one);
    }
    *v = q;
    return rr;
}

// v = q*B + r, r balanced, in 64 bits.
inline long ssplit64(const long v, long* q)
{
    long qq = v / (long)SB;
    long r = v - qq * (long)SB;
    if (2 * r > (long)SB) {
        r -= (long)SB;
        qq += 1;
    } else if (2 * r <= -(long)SB) {
        r += (long)SB;
        qq -= 1;
    }
    *q = qq;
    return r;
}

__kernel void scarry(__global const ulong* ev, __global uint* zd, __global const uint* lp, __global uint* flags)
{
    const size_t g = get_global_id(0);
    const uint per = SHALF / SCNT;
    const uint nb = (uint)(g / per);
    const int j0 = (int)(g % per) * SCNT;
    __global const uint* par = lp + (size_t)nb * SLPW;
    const int d = (int)par[0], l = (int)par[1], k = (int)par[2];
    const long hd = (long)par[3];
    __global const ulong* e = ev + (size_t)nb * SHALF * 2;
    uint bad = 0u;
    // s[x] is the sum of place j0 - 1 + x, x = 0 .. SCNT.
    long s[SCNT + 1];
    for (int x = 0; x <= SCNT; ++x) s[x] = 0L;
    for (int i = j0 - k; i < j0 + SCNT; ++i) {
        if (i < 0 || i >= d) continue;
        i128 v;
        v.lo = e[2 * i];
        v.hi = (long)e[2 * i + 1];
        for (int kk = 0; kk < k; ++kk) {
            long pc;
            if (kk < k - 1) {
                pc = ssplit(&v);
            } else {
                const int fits = (v.hi == 0L && v.lo <= (ulong)SHB) || (v.hi == -1L && (long)v.lo >= -SHB && (long)v.lo < 0L);
                if (!fits) bad = 1u;
                pc = (long)v.lo;
            }
            const int x = i + kk - (j0 - 1);
            if (x >= 0 && x <= SCNT) s[x] += pc;
        }
    }
    long hprev;
    (void)ssplit64(s[0], &hprev);
    __global uint* z = zd + (size_t)nb * SHALF + j0;
    for (int q = 0; q < SCNT; ++q) {
        long hi;
        const long lo = ssplit64(s[q + 1], &hi);
        long dg = lo + hprev;
        hprev = hi;
        if (j0 + q >= l) {
            if (dg != 0L) bad = 1u;
            dg = 0L;
        }
        if (dg > hd || dg < -hd) bad = 1u;
        z[q] = (uint)(int)dg;
    }
    if (bad) flags[nb] = 1u;
}
#endif
