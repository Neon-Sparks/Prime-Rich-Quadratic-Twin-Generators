// T49 variant B (--primes 3): batched modular squarings of K*2^m - 1 with
// three 31-bit primes, signed digits of D bits and half the transform length
// of the two-prime kernels. Throwaway trial code, not part of kt.
//
// Layout of the transform buffer `a` (32-bit words):
//   a[(prime * B + number) * LEN + index], prime 0, 1 or 2.
// The digit buffers hold LEN/2 signed 64-bit digits per number; the upper
// half of the transform is zero.
// Compile-time constants come from the host: LEN_LOG, B, D, Q0, NK, J2, LB,
// P1INV, P2INV, P3INV, SC1, SC2, SC3, RT1, RT2, RT3, G12, G3, C13, and
// LOGR (outer passes) or LS and LWG (the local kernels and the carries),
// with LFIRST when there are no outer passes.

#define P1 2130706433u   // 127 * 2^24 + 1
#define P2 2013265921u   //  15 * 2^27 + 1
#define P3 1711276033u   //  51 * 2^25 + 1
#define LEN (1u << LEN_LOG)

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

// The prime of residue array pr, its Montgomery constant, the scale factor
// of the pointwise square, and 2^64 mod p (a plain number below p).
inline uint pp(const uint pr) { return (pr == 0u) ? P1 : ((pr == 1u) ? P2 : P3); }
inline uint ppinv(const uint pr) { return (pr == 0u) ? P1INV : ((pr == 1u) ? P2INV : P3INV); }
inline uint psc(const uint pr) { return (pr == 0u) ? SC1 : ((pr == 1u) ? SC2 : SC3); }
inline uint prt(const uint pr) { return (pr == 0u) ? RT1 : ((pr == 1u) ? RT2 : RT3); }

// A signed digit x (|x| < 2^62) as a residue below p. With x = h * 2^32 + l,
// l unsigned, h is small; h * 2^32 mod p is the Montgomery product of h and
// 2^64 mod p, and l < 2^32 < 4p needs at most two subtractions.
inline uint dres(const long x, const uint p, const uint pinv, const uint rt)
{
    const long h = x >> 32;
    uint l = (uint)x;
    const uint hr = (h < 0) ? (uint)(h + (long)p) : (uint)h;
    if (l >= 2u * p) l -= 2u * p;
    if (l >= p) l -= p;
    return addm(mm(hr, rt, p, pinv), l, p);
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
    const uint pr = pn / B;
    const uint p = pp(pr);
    const uint pinv = ppinv(pr);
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

// The first forward pass: reads the signed digits of each number (LEN/2
// of them, the upper half of the transform is zero) and writes all three
// residue arrays.
__kernel void fwd0(__global const long* zd, __global uint* a, __global const uint* tw)
{
    const size_t g = get_global_id(0);
    const uint i = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = pn / B;
    const uint nb = pn - pr * B;
    const uint p = pp(pr);
    const uint pinv = ppinv(pr);
    const uint rt = prt(pr);
    const uint lu0 = LEN_LOG - LOGR;
    const uint u0 = 1u << lu0;
    __global const long* s = zd + (size_t)nb * (LEN / 2) + i;
    __global uint* x = a + (size_t)pn * LEN + i;
    __global const uint* t = tw + (size_t)pr * LEN;
    uint v[RR];
    for (uint k = 0; k < RR / 2; ++k) {
        const uint u = dres(s[k << lu0], p, pinv, rt);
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
    const uint pr = pn / B;
    const uint p = pp(pr);
    const uint pinv = ppinv(pr);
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

#ifdef LS
// The inner LS stages of one number and one prime, the square and their
// inverse in one work-group of LWG threads in local memory, as the
// two-prime --local kernels do. LS may be 13 here (8,448 words with the
// padding, 33 KB). With LFIRST (no outer passes, LS = LEN_LOG) the kernel
// reads the signed digits itself.
#define LN (1u << LS)
// One padding word after every 32, so that threads striding by 16 words
// fall into different memory banks.
#define PADI(x) ((x) + ((x) >> 5))
#define LNP (LN + (LN >> 5))
// Radix of the first (outermost) step; the others take four stages each.
#define R1 (LS - 4 * ((LS - 1) / 4))
#define NST (1 + (LS - R1) / 4)

// One step of R forward stages (decimation in frequency), local to local:
// the stages with half-sizes 2^(lu0+R-1) down to 2^lu0 inside the block.
inline void lfwd(__local uint* s, __global const uint* t, const uint lu0, const uint R,
                 const uint tid, const uint p, const uint pinv)
{
    const uint u0 = 1u << lu0;
    for (uint gi = tid; gi < (LN >> R); gi += LWG) {
        const uint i = gi & (u0 - 1u);
        const uint base = ((gi >> lu0) << (lu0 + R)) + i;
        uint v[16];
#pragma unroll
        for (uint k = 0; k < (1u << R); ++k) v[k] = s[PADI(base + (k << lu0))];
#pragma unroll
        for (int k = (int)R - 1; k >= 0; --k) {
            const uint hk = 1u << k;
#pragma unroll
            for (uint tt = 0; tt < (1u << R); ++tt) {
                if (tt & hk) continue;
                const uint wv = t[(u0 << k) + i + ((tt & (hk - 1u)) << lu0)];
                const uint u = v[tt], y = v[tt + hk];
                v[tt] = addm(u, y, p);
                v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
            }
        }
#pragma unroll
        for (uint k = 0; k < (1u << R); ++k) s[PADI(base + (k << lu0))] = v[k];
    }
}

// The matching R inverse stages (decimation in time), local to local.
inline void linv(__local uint* s, __global const uint* t, const uint lu0, const uint R,
                 const uint tid, const uint p, const uint pinv)
{
    const uint u0 = 1u << lu0;
    for (uint gi = tid; gi < (LN >> R); gi += LWG) {
        const uint i = gi & (u0 - 1u);
        const uint base = ((gi >> lu0) << (lu0 + R)) + i;
        uint v[16];
#pragma unroll
        for (uint k = 0; k < (1u << R); ++k) v[k] = s[PADI(base + (k << lu0))];
#pragma unroll
        for (int k = 0; k < (int)R; ++k) {
            const uint hk = 1u << k;
#pragma unroll
            for (uint tt = 0; tt < (1u << R); ++tt) {
                if (tt & hk) continue;
                const uint wv = t[(u0 << k) + i + ((tt & (hk - 1u)) << lu0)];
                const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
                v[tt] = addm(u, y, p);
                v[tt + hk] = subm(u, y, p);
            }
        }
#pragma unroll
        for (uint k = 0; k < (1u << R); ++k) s[PADI(base + (k << lu0))] = v[k];
    }
}

// The innermost four forward stages, the pointwise square with the scale
// factor and the first four inverse stages, on groups of 16 neighbouring
// words, all in registers.
inline void lsqcore(__local uint* s, __global const uint* tf, __global const uint* ti,
                    const uint tid, const uint p, const uint pinv, const uint sc)
{
    for (uint gi = tid; gi < (LN >> 4); gi += LWG) {
        const uint base = gi << 4;
        uint v[16];
#pragma unroll
        for (uint k = 0; k < 16; ++k) v[k] = s[PADI(base + k)];
#pragma unroll
        for (int k = 3; k >= 0; --k) {
            const uint hk = 1u << k;
#pragma unroll
            for (uint tt = 0; tt < 16; ++tt) {
                if (tt & hk) continue;
                const uint wv = tf[hk + (tt & (hk - 1u))];
                const uint u = v[tt], y = v[tt + hk];
                v[tt] = addm(u, y, p);
                v[tt + hk] = mm(subm(u, y, p), wv, p, pinv);
            }
        }
#pragma unroll
        for (uint k = 0; k < 16; ++k) v[k] = mm(mm(v[k], v[k], p, pinv), sc, p, pinv);
#pragma unroll
        for (int k = 0; k < 4; ++k) {
            const uint hk = 1u << k;
#pragma unroll
            for (uint tt = 0; tt < 16; ++tt) {
                if (tt & hk) continue;
                const uint wv = ti[hk + (tt & (hk - 1u))];
                const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
                v[tt] = addm(u, y, p);
                v[tt + hk] = subm(u, y, p);
            }
        }
#pragma unroll
        for (uint k = 0; k < 16; ++k) s[PADI(base + k)] = v[k];
    }
}

// The forward steps of one block except the innermost one, and the inverse
// steps except the innermost one (at most four steps in all: LS <= 13).
#define LFWD_ALL(s, t)                                                       \
    {                                                                        \
        lfwd(s, t, LS - R1, R1, tid, p, pinv);                               \
        barrier(CLK_LOCAL_MEM_FENCE);                                        \
        if (NST > 2) { lfwd(s, t, LS - R1 - 4, 4, tid, p, pinv); barrier(CLK_LOCAL_MEM_FENCE); } \
        if (NST > 3) { lfwd(s, t, LS - R1 - 8, 4, tid, p, pinv); barrier(CLK_LOCAL_MEM_FENCE); } \
    }
#define LINV_ALL(s, t)                                                       \
    {                                                                        \
        if (NST > 3) { linv(s, t, LS - R1 - 8, 4, tid, p, pinv); barrier(CLK_LOCAL_MEM_FENCE); } \
        if (NST > 2) { linv(s, t, LS - R1 - 4, 4, tid, p, pinv); barrier(CLK_LOCAL_MEM_FENCE); } \
        linv(s, t, LS - R1, R1, tid, p, pinv);                               \
        barrier(CLK_LOCAL_MEM_FENCE);                                        \
    }

// The common start of the block kernels: which number, prime and block.
#define BLOCK_HEAD                                                           \
    const uint grp = (uint)get_group_id(0);                                  \
    const uint tid = (uint)get_local_id(0);                                  \
    const uint pn = grp >> (LEN_LOG - LS);                                   \
    const uint blk = grp & ((1u << (LEN_LOG - LS)) - 1u);                    \
    const uint pr = pn / B;                                                  \
    const uint p = pp(pr);                                                   \
    const uint pinv = ppinv(pr);                                             \
    const size_t off = (size_t)pn * LEN + ((size_t)blk << LS);

// One block into local memory: the signed digits (LFIRST) or the words the
// outer passes left.
inline void lload(__local uint* s, __global const uint* x, __global const long* zd,
                  const uint pn, const uint pr, const uint p, const uint pinv, const uint tid)
{
#ifdef LFIRST
    __global const long* src = zd + (size_t)(pn - pr * B) * (LEN / 2);
    const uint rt = prt(pr);
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = (k < LN / 2) ? dres(src[k], p, pinv, rt) : 0u;
#else
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = x[k];
#endif
}

// Squaring: one work-group per block.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lsq(__global uint* a, __global const uint* twf, __global const uint* twi,
         __global const long* zd)
{
    __local uint s[LNP];
    BLOCK_HEAD
    __global uint* x = a + off;
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
    lload(s, x, zd, pn, pr, p, pinv, tid);
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lsqcore(s, tf, ti, tid, p, pinv, psc(pr));
    barrier(CLK_LOCAL_MEM_FENCE);
    LINV_ALL(s, ti);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

// For a product: the inner forward stages of the second factor alone,
// written back to its buffer (one block of local memory is all a 48 KB
// card has room for at LS = 13). Not tuned.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lfwdb(__global uint* b2, __global const uint* twf, __global const long* zb)
{
    __local uint s[LNP];
    BLOCK_HEAD
    __global uint* x = b2 + off;
    __global const uint* tf = twf + (size_t)pr * LEN;
    lload(s, x, zb, pn, pr, p, pinv, tid);
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

// Product a <- a * b: the first factor's inner forward stages, the
// pointwise product with the second factor's words from lfwdb, and the
// inverse stages. Not tuned.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lmul(__global uint* a, __global const uint* b2,
          __global const uint* twf, __global const uint* twi, __global const long* zd)
{
    __local uint s[LNP];
    BLOCK_HEAD
    __global uint* x = a + off;
    __global const uint* y2 = b2 + off;
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
    const uint sc = psc(pr);
    lload(s, x, zd, pn, pr, p, pinv, tid);
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG)
        s[PADI(k)] = mm(mm(s[PADI(k)], y2[k], p, pinv), sc, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    linv(s, ti, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    LINV_ALL(s, ti);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

// ---------------------------------------------------------------------------
// Rebuild, carries and fold in 128-bit arithmetic.
//
// A 128-bit signed number is a pair (l, h) of 64-bit words, value
// h * 2^64 + l with l unsigned. Every such number is split at once into
// lo + hi * 2^D with lo, the low D bits taken as a signed number, in
// [-2^(D-1), 2^(D-1)), and hi = (x - lo) / 2^D, which fits 64 bits.
typedef struct { ulong l; long h; } w128;

inline w128 w_zero(void) { w128 r; r.l = 0UL; r.h = 0L; return r; }
inline w128 w_from(const long x) { w128 r; r.l = (ulong)x; r.h = x >> 63; return r; }
inline w128 w_add(const w128 a, const w128 b)
{
    w128 r;
    r.l = a.l + b.l;
    r.h = a.h + b.h + ((r.l < a.l) ? 1L : 0L);
    return r;
}
// The full product of two signed 64-bit numbers.
inline w128 w_mul(const long a, const long b)
{
    w128 r;
    r.l = (ulong)a * (ulong)b;
    r.h = mul_hi(a, b);
    return r;
}
inline long s_lo(const long x) { return ((long)((ulong)x << (64 - D))) >> (64 - D); }
inline long s_hi(const long x) { return (x >> D) + ((s_lo(x) < 0) ? 1L : 0L); }
inline long w_lo(const w128 x) { return ((long)(x.l << (64 - D))) >> (64 - D); }
inline long w_hi(const w128 x)
{
    const long fl = (long)(((ulong)x.h << (64 - D)) | (x.l >> D));
    return fl + ((w_lo(x) < 0) ? 1L : 0L);
}

#define P12 ((ulong)P1 * (ulong)P2)

// Coefficient x of the product, rebuilt from its three residues (Garner):
// A = a1 + P1 * t2 in [0, P1*P2), then t3 taken in [-(P3-1)/2, (P3-1)/2],
// c = A + P1*P2 * t3. Exact for |c| < P1*P2*(P3-1)/2.
inline w128 cget(__global const uint* r1, __global const uint* r2, __global const uint* r3,
                 const int x)
{
    if (x < 0 || x >= (int)LEN) return w_zero();
    const uint a1 = r1[x], a2 = r2[x], a3 = r3[x];
    const uint a1r = (a1 >= P2) ? a1 - P2 : a1;
    const uint t2 = mm(subm(a2, a1r, P2), G12, P2, P2INV);
    const ulong A = (ulong)a1 + (ulong)P1 * t2;
    const uint a1s = (a1 >= P3) ? a1 - P3 : a1;
    const uint t2s = (t2 >= P3) ? t2 - P3 : t2;
    const uint A3 = addm(a1s, mm(t2s, C13, P3, P3INV), P3);
    const uint t3 = mm(subm(a3, A3, P3), G3, P3, P3INV);
    const long t3s = (t3 > (P3 - 1u) / 2u) ? (long)t3 - (long)P3 : (long)t3;
    w128 r = w_mul((long)P12, t3s);
    r.l += A;
    r.h += (r.l < A) ? 1L : 0L;
    return r;
}

// Digits xa .. xa+cnt-1 of the product after two rounds of "every digit
// passes its carry to the next", with the balanced split:
//   u(x) = lo(c(x)) + hi(c(x-1)),  t(x) = lo(u(x)) + hi(u(x-1)).
// The value they stand for is exact; each lies within a few units of
// [-2^(D-1), 2^(D-1)).
#define TRANGE(xa, cnt, out)                                        \
    {                                                               \
        const w128 c0_ = cget(r1, r2, r3, (xa) - 1);                \
        long up_ = w_lo(c0_) + w_hi(cget(r1, r2, r3, (xa) - 2));    \
        long ch_ = w_hi(c0_);                                       \
        for (int q_ = 0; q_ < (cnt); ++q_) {                        \
            const w128 c1_ = cget(r1, r2, r3, (xa) + q_);           \
            const long u_ = w_lo(c1_) + ch_;                        \
            (out)[q_] = s_lo(u_) + s_hi(up_);                       \
            up_ = u_;                                               \
            ch_ = w_hi(c1_);                                        \
        }                                                           \
    }

// Rebuild, carries, the fold and the second, short Montgomery step in one
// kernel, as the two-prime foldtop:
//   T = Lo + H * 2^s  ->  V = H + K' * Lo,   s = Q0 * D,  N = K' * 2^s - 1,
//   m = V mod B^J2 (balanced digits),  W = (V - m) / B^J2 + m * K' * B^(Q0 - J2).
// The entries of V and W are 128-bit; K' has NK unsigned digits.
// One work item writes LB signed digits of W into the digit buffer.
__kernel void foldtop(__global const uint* a, __global const long* kd, __global long* zd)
{
    const size_t g = get_global_id(0);
    const uint per = (LEN / 2) / LB;
    const uint nb = (uint)(g / per);
    const int i0 = (int)(g % per) * LB;
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;
    long k[NK];
    for (int l = 0; l < NK; ++l) k[l] = kd[nb * NK + l];
    const int ca = Q0 - J2;
    const int cn = J2 + NK - 1;
    w128 conv[J2 + NK - 1];
    long cym = 0L;
    for (int x = 0; x < cn; ++x) conv[x] = w_zero();
    if (i0 <= 2 || (i0 - 2 < ca + cn && i0 + LB > ca)) {
        // The lowest J2 entries of V, carried one after the other: m.
        long sl[J2 + NK - 1];
        long sh[J2];
        TRANGE(-(NK - 1), J2 + NK - 1, sl);
        TRANGE(Q0, J2, sh);
        long md[J2];
        for (int q = 0; q < J2; ++q) {
            w128 v = w_from(sh[q] + cym);
            for (int l = 0; l < NK; ++l)
                if (q - l >= 0) v = w_add(v, w_mul(k[l], sl[q - l + (NK - 1)]));
            md[q] = w_lo(v);
            cym = w_hi(v);
        }
        for (int q = 0; q < J2; ++q)
            for (int l = 0; l < NK; ++l)
                conv[q + l] = w_add(conv[q + l], w_mul(md[q], k[l]));
    }
    const int jA = i0 + J2 - 2;
    long tl[LB + 2 + NK - 1];
    long th[LB + 2];
    TRANGE(jA - (NK - 1), LB + 2 + NK - 1, tl);
    TRANGE(Q0 + jA, LB + 2, th);
    __global long* z = zd + (size_t)nb * (LEN / 2) + i0;
    long wh = 0L, up = 0L;
    for (int q = 0; q < LB + 2; ++q) {
        const int i = i0 - 2 + q;
        const int j = jA + q;
        w128 w = w_zero();
        if (i >= 0) {
            w = w_from(th[q]);
            for (int l = 0; l < NK; ++l) {
                const int x = j - l;
                if (x >= 0 && x < Q0) w = w_add(w, w_mul(k[l], tl[q + (NK - 1) - l]));
            }
            if (i == 0) w = w_add(w, w_from(cym));
            if (i >= ca && i < ca + cn) w = w_add(w, conv[i - ca]);
        }
        const long u = w_lo(w) + wh;
        if (q >= 2) z[q - 2] = s_lo(u) + s_hi(up);
        up = u;
        wh = w_hi(w);
    }
}
#endif
