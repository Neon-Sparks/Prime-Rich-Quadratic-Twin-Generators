// T45: batched modular squarings of K*2^m - 1 on a graphics card.
// Throwaway trial code, not part of kt.
//
// Layout of the transform buffer `a` (32-bit words):
//   a[(prime * B + number) * LEN + index]
// Compile-time constants come from the host: LEN_LOG, B, D, Q0, NVP, LB,
// P1INV, P2INV, SC1, SC2, G12, and LOGR (outer passes) or LOGM (middle pass).

#define P1 2130706433u   // 127 * 2^24 + 1
#define P2 2013265921u   //  15 * 2^27 + 1
#define LEN (1u << LEN_LOG)
#define MASK ((1UL << D) - 1UL)
#define NK 4             // digits of K' = K * 2^e
#define J2 5             // digits removed by the second, short Montgomery step

// Montgomery product a * b / 2^32 mod p, for p < 2^31 and a, b < p.
inline uint mm(const uint a, const uint b, const uint p, const uint pinv)
{
    const ulong t = (ulong)a * b;
    const uint m = (uint)t * pinv;
    const uint hi = (uint)(t >> 32);
    const uint mp = mul_hi(m, p);
    const uint r = hi - mp;
    return (hi < mp) ? r + p : r;
}

inline uint addm(const uint a, const uint b, const uint p)
{
    const uint r = a + b;
    return (r >= p) ? r - p : r;
}

inline uint subm(const uint a, const uint b, const uint p)
{
    return (a >= b) ? a - b : a + p - b;
}

#ifdef LOGR
#define RR (1u << LOGR)

// LOGR stages of the forward transform (decimation in frequency), the
// stages with half-sizes u0 * 2^(LOGR-1) down to u0, u0 = 2^lu0.
__kernel void fwd(__global uint* a, __global const uint* tw, const uint lu0)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = (pn >= B) ? 1u : 0u;
    const uint p = pr ? P2 : P1;
    const uint pinv = pr ? P2INV : P1INV;
    const uint u0 = 1u << lu0;
    const uint i = w & (u0 - 1u);
    __global uint* x = a + (size_t)pn * LEN + (((w >> lu0) << (lu0 + LOGR)) + i);
    __global const uint* t = tw + (size_t)pr * LEN;
    uint v[RR];
    for (uint k = 0; k < RR; ++k) v[k] = x[k << lu0];
    for (int k = LOGR - 1; k >= 0; --k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < RR; ++tt) {
            if (tt & hk) continue;
            const uint wv = t[(u0 << k) + i + ((tt & (hk - 1u)) << lu0)];
            const uint u = v[tt], y = v[tt + hk];
            v[tt] = addm(u, y, p);
            v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
        }
    }
    for (uint k = 0; k < RR; ++k) x[k << lu0] = v[k];
}

// The first forward pass: reads the digits of each number (LEN/2 words, the
// upper half of the transform is zero) and writes both residue arrays.
__kernel void fwd0(__global const uint* zd, __global uint* a, __global const uint* tw)
{
    const size_t g = get_global_id(0);
    const uint i = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = (pn >= B) ? 1u : 0u;
    const uint nb = pn - pr * B;
    const uint p = pr ? P2 : P1;
    const uint pinv = pr ? P2INV : P1INV;
    const uint lu0 = LEN_LOG - LOGR;
    const uint u0 = 1u << lu0;
    __global const uint* s = zd + (size_t)nb * (LEN / 2) + i;
    __global uint* x = a + (size_t)pn * LEN + i;
    __global const uint* t = tw + (size_t)pr * LEN;
    uint v[RR];
    for (uint k = 0; k < RR / 2; ++k) {
        const uint u = s[k << lu0];
        v[k] = u;
        v[k + RR / 2] = mm(u, t[(u0 << (LOGR - 1)) + i + (k << lu0)], p, pinv);
    }
    for (int k = LOGR - 2; k >= 0; --k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < RR; ++tt) {
            if (tt & hk) continue;
            const uint wv = t[(u0 << k) + i + ((tt & (hk - 1u)) << lu0)];
            const uint u = v[tt], y = v[tt + hk];
            v[tt] = addm(u, y, p);
            v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
        }
    }
    for (uint k = 0; k < RR; ++k) x[k << lu0] = v[k];
}

// The matching stages of the inverse transform (decimation in time), the
// stages with half-sizes u0 up to u0 * 2^(LOGR-1).
__kernel void inv(__global uint* a, __global const uint* tw, const uint lu0)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = (pn >= B) ? 1u : 0u;
    const uint p = pr ? P2 : P1;
    const uint pinv = pr ? P2INV : P1INV;
    const uint u0 = 1u << lu0;
    const uint i = w & (u0 - 1u);
    __global uint* x = a + (size_t)pn * LEN + (((w >> lu0) << (lu0 + LOGR)) + i);
    __global const uint* t = tw + (size_t)pr * LEN;
    uint v[RR];
    for (uint k = 0; k < RR; ++k) v[k] = x[k << lu0];
    for (int k = 0; k < LOGR; ++k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < RR; ++tt) {
            if (tt & hk) continue;
            const uint wv = t[(u0 << k) + i + ((tt & (hk - 1u)) << lu0)];
            const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
            v[tt] = addm(u, y, p);
            v[tt + hk] = subm(u, y, p);
        }
    }
    for (uint k = 0; k < RR; ++k) x[k << lu0] = v[k];
}
#endif

#ifdef LOGM
#define MM (1u << LOGM)

// The last LOGM forward stages, the pointwise square with the 1/LEN
// factor, and the first LOGM inverse stages, on blocks of 2^LOGM
// neighbouring words.
__kernel void mid(__global uint* a, __global const uint* twf, __global const uint* twi)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGM) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGM));
    const uint pr = (pn >= B) ? 1u : 0u;
    const uint p = pr ? P2 : P1;
    const uint pinv = pr ? P2INV : P1INV;
    const uint sc = pr ? SC2 : SC1;
    __global uint* x = a + (size_t)pn * LEN + (w << LOGM);
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
    uint v[MM];
    for (uint k = 0; k < MM; ++k) v[k] = x[k];
    for (int k = LOGM - 1; k >= 0; --k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < MM; ++tt) {
            if (tt & hk) continue;
            const uint wv = tf[hk + (tt & (hk - 1u))];
            const uint u = v[tt], y = v[tt + hk];
            v[tt] = addm(u, y, p);
            v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
        }
    }
    for (uint k = 0; k < MM; ++k) v[k] = mm(mm(v[k], v[k], p, pinv), sc, p, pinv);
    for (int k = 0; k < LOGM; ++k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < MM; ++tt) {
            if (tt & hk) continue;
            const uint wv = ti[hk + (tt & (hk - 1u))];
            const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
            v[tt] = addm(u, y, p);
            v[tt + hk] = subm(u, y, p);
        }
    }
    for (uint k = 0; k < MM; ++k) x[k] = v[k];
}

// The same for a product: a <- a * b, both already through the outer
// forward passes.
__kernel void midmul(__global uint* a, __global const uint* b2,
                     __global const uint* twf, __global const uint* twi)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGM) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGM));
    const uint pr = (pn >= B) ? 1u : 0u;
    const uint p = pr ? P2 : P1;
    const uint pinv = pr ? P2INV : P1INV;
    const uint sc = pr ? SC2 : SC1;
    __global uint* x = a + (size_t)pn * LEN + (w << LOGM);
    __global const uint* y2 = b2 + (size_t)pn * LEN + (w << LOGM);
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
    uint v[MM], q[MM];
    for (uint k = 0; k < MM; ++k) { v[k] = x[k]; q[k] = y2[k]; }
    for (int k = LOGM - 1; k >= 0; --k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < MM; ++tt) {
            if (tt & hk) continue;
            const uint wv = tf[hk + (tt & (hk - 1u))];
            uint u = v[tt], y = v[tt + hk];
            v[tt] = addm(u, y, p);
            v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
            u = q[tt]; y = q[tt + hk];
            q[tt] = addm(u, y, p);
            q[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
        }
    }
    for (uint k = 0; k < MM; ++k) v[k] = mm(mm(v[k], q[k], p, pinv), sc, p, pinv);
    for (int k = 0; k < LOGM; ++k) {
        const uint hk = 1u << k;
        for (uint tt = 0; tt < MM; ++tt) {
            if (tt & hk) continue;
            const uint wv = ti[hk + (tt & (hk - 1u))];
            const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
            v[tt] = addm(u, y, p);
            v[tt + hk] = subm(u, y, p);
        }
    }
    for (uint k = 0; k < MM; ++k) x[k] = v[k];
}

// Coefficient x of the product, rebuilt from its two residues (Garner).
inline ulong cget(__global const uint* r1, __global const uint* r2, const int x)
{
    if (x < 0 || x >= (int)LEN) return 0UL;
    const uint a1 = r1[x], a2 = r2[x];
    const uint a1r = (a1 >= P2) ? a1 - P2 : a1;
    const uint df = (a2 >= a1r) ? a2 - a1r : a2 + P2 - a1r;
    const uint t = mm(df, G12, P2, P2INV);
    return (ulong)a1 + (ulong)P1 * t;
}

// Digits xa .. xa+cnt-1 of the product after two rounds of "every digit
// passes its carry to the next". The digits stay a little above 2^D; the
// value they stand for is exact.
#define TRANGE(xa, cnt, out)                                        \
    {                                                               \
        ulong c0 = cget(r1, r2, (xa) - 1);                          \
        ulong up = (c0 & MASK) + (cget(r1, r2, (xa) - 2) >> D);     \
        for (int q_ = 0; q_ < (cnt); ++q_) {                        \
            const ulong c1 = cget(r1, r2, (xa) + q_);               \
            const ulong u_ = (c1 & MASK) + (c0 >> D);               \
            (out)[q_] = (u_ & MASK) + (up >> D);                    \
            up = u_;                                                \
            c0 = c1;                                                \
        }                                                           \
    }

// Rebuild, carries, the fold of the Montgomery step and the second, short
// Montgomery step, in one kernel:
//   T = Lo + H * 2^s  ->  V = H + K' * Lo,   s = Q0 * D,  N = K' * 2^s - 1,
//   m = V mod B^J2,  W = (V - m) / B^J2 + m * K' * B^(Q0 - J2).
// One work item writes LB digits of W into the digit buffer.
__kernel void foldtop(__global const uint* a, __global const uint* kd, __global uint* zd)
{
    const size_t g = get_global_id(0);
    const uint per = (LEN / 2) / LB;
    const uint nb = (uint)(g / per);
    const int i0 = (int)(g % per) * LB;
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
    uint k[NK];
    for (int l = 0; l < NK; ++l) k[l] = kd[nb * NK + l];
    const int ca = Q0 - J2;
    const int cn = J2 + NK - 1;
    ulong conv[J2 + NK - 1];
    ulong cym = 0UL;
    for (int x = 0; x < cn; ++x) conv[x] = 0UL;
    if (i0 <= 2 || (i0 - 2 < ca + cn && i0 + LB > ca)) {
        // The lowest J2 entries of V, carried one after the other: m.
        ulong sl[J2 + NK - 1];
        ulong sh[J2];
        TRANGE(-(NK - 1), J2 + NK - 1, sl);
        TRANGE(Q0, J2, sh);
        uint md[J2];
        for (int q = 0; q < J2; ++q) {
            ulong v = sh[q] + cym;
            for (int l = 0; l < NK; ++l)
                if (q - l >= 0) v += (ulong)k[l] * sl[q - l + (NK - 1)];
            md[q] = (uint)(v & MASK);
            cym = v >> D;
        }
        for (int q = 0; q < J2; ++q)
            for (int l = 0; l < NK; ++l)
                conv[q + l] += (ulong)md[q] * k[l];
    }
    const int jA = i0 + J2 - 2;
    ulong tl[LB + 2 + NK - 1];
    ulong th[LB + 2];
    TRANGE(jA - (NK - 1), LB + 2 + NK - 1, tl);
    TRANGE(Q0 + jA, LB + 2, th);
    __global uint* z = zd + (size_t)nb * (LEN / 2) + i0;
    ulong wp = 0UL, up = 0UL;
    for (int q = 0; q < LB + 2; ++q) {
        const int i = i0 - 2 + q;
        const int j = jA + q;
        ulong w = 0UL;
        if (i >= 0) {
            w = th[q];
            for (int l = 0; l < NK; ++l) {
                const int x = j - l;
                if (x >= 0 && x < Q0) w += (ulong)k[l] * tl[q + (NK - 1) - l];
            }
            if (i == 0) w += cym;
            if (i >= ca && i < ca + cn) w += conv[i - ca];
        }
        const ulong u = (w & MASK) + (wp >> D);
        if (q >= 2) z[q - 2] = (uint)((u & MASK) + (up >> D));
        up = u;
        wp = w;
    }
}
#endif
