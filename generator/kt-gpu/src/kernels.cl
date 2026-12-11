// The card's arithmetic for K*2^m - 1: two-prime transform with its inner part in local memory, and the
// rebuild, carries and fold joined to the transform's passes (T45, T49, T50, T51; taken from the trial
// program kt-gpu-spike, whose two-prime variant with --local and --join-rebuild --join-fold it is).
//
// Layout of the transform buffer `a` (32-bit words):
//   a[(prime * B + number) * LEN + index]
// Digit buffers hold LEN/2 words per number (the upper half of the transform is zero).
//
// Every number comes from the host as a build option (card.rs), none is fixed here:
//   P1, P2 (the primes), NK (digits of K'), J2 (digits of the second step), LEN_LOG, B (batch), D (digit
//   bits), Q0, LB (digits per fold item), P1INV, P2INV (1/p mod 2^32), SC1, SC2 (1/LEN in Montgomery
//   form, scaled for mm), G12 (1/P1 mod P2 in Montgomery form);
//   for an outer pass LOGR; for the local kernels LOGM = LS (stages in local memory), LWG (threads),
//   LFIRST (no outer pass: the local kernels read the digits); LNUM (the whole squaring in one kernel, with
//   LFIRST); for the joined kernels JOIN, JW (columns per group), JLB (digits per fold item), JLWG
//   (threads per group), JTJ (coefficients per rebuild item).
// With three primes also P3, P3INV, SC3, C13 (P1 mod P3) and G3 (1/(P1*P2) mod P3), both in Montgomery form: the
// buffer `a` then holds a[(prime * B + number) * LEN + index] for prime 0, 1 and 2, a coefficient of the product
// may pass 64 bits (below P1*P2*P3), and it is split at bit D as it is rebuilt. Without P3 every line below is
// the two-prime code as it was.
// With PLUS the numbers are K*2^m + 1 in place of K*2^m - 1: only the fold changes (FOLD_CORE); without PLUS the
// code is that of K*2^m - 1 as it was.
// With BASE (1: b^(2^n) + 1, 2: Phi_(3*2^n)(b) = b^(2^n) - b^(2^(n-1)) + 1, 3: b^(2^n) - b^(2^(n-1)) - 1) the numbers are those of the base
// family: digits base b are signed (a negative digit d is read into the transform as p + d, DIGIT_IN), and the
// kernel bstep (at the end) does the rebuild, the reduction modulo X^D + 1 or Phi(X), the factor 3 and the carries
// base b. With BASE and P3 the same on three primes: the rebuild keeps each coefficient whole in 128 bits and the
// first split of each value is a 128-bit division. Without BASE, DIGIT_IN is the digit itself and every line is
// the code of K*2^m -+ 1 as it was.

#if !defined(P1) || !defined(P2) || !defined(NK) || !defined(J2) || !defined(LEN_LOG) || !defined(B) \
    || !defined(D) || !defined(Q0) || !defined(LB) || !defined(P1INV) || !defined(P2INV)          \
    || !defined(SC1) || !defined(SC2) || !defined(G12)
#error "the arithmetic's numbers come from the host as build options"
#endif

#if defined(P3) && (!defined(P3INV) || !defined(SC3) || !defined(C13) || !defined(G3))
#error "the third prime needs P3INV, SC3, C13 and G3"
#endif
#if defined(P3) && defined(LNUM)
#error "lnum holds two primes"
#endif

#define LEN (1u << LEN_LOG)
#define MASK ((1UL << D) - 1UL)

#ifdef BASE
// A digit as a residue modulo p: a signed digit d (|d| < p) is p + d when negative.
#define DIGIT_IN(u, p) ((((int)(u)) < 0) ? (uint)((int)(u) + (int)(p)) : (u))
#else
#define DIGIT_IN(u, p) (u)
#endif

// The prime of residue array pn (number pn mod B), and that prime's constants.
#ifdef P3
#define NPR 3
#define PRN(pn) ((pn) / B)
#define PP(pr) (((pr) == 2u) ? P3 : ((pr) ? P2 : P1))
#define PPINV(pr) (((pr) == 2u) ? P3INV : ((pr) ? P2INV : P1INV))
#define PSC(pr) (((pr) == 2u) ? SC3 : ((pr) ? SC2 : SC1))
#else
#define NPR 2
#define PRN(pn) (((pn) >= B) ? 1u : 0u)
#define PP(pr) ((pr) ? P2 : P1)
#define PPINV(pr) ((pr) ? P2INV : P1INV)
#define PSC(pr) ((pr) ? SC2 : SC1)
#endif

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

// ---------------------------------------------------------------------------
// Pieces shared by the rebuild and the fold.

#ifndef P3
// Coefficient of the product from its two residues (Garner).
inline ulong garner(const uint a1, const uint a2)
{
    const uint a1r = (a1 >= P2) ? a1 - P2 : a1;
    const uint df = (a2 >= a1r) ? a2 - a1r : a2 + P2 - a1r;
    const uint t = mm(df, G12, P2, P2INV);
    return (ulong)a1 + (ulong)P1 * t;
}
// A coefficient as the carries take it: its low D bits and the rest.
#define CTYPE ulong
#define CZERO 0UL
#define CLO(c) ((c) & MASK)
#define CHI(c) ((c) >> D)
#else
// A coefficient of the three-prime product, split at bit D: lo = c mod 2^D and hi = c >> D (below 2^64: the
// host's bound c < 2^(64+D)).
typedef struct { ulong lo; ulong hi; } coef;
#define CTYPE coef
#define CZERO czero()
#define CLO(c) ((c).lo)
#define CHI(c) ((c).hi)
inline coef czero(void)
{
    coef r;
    r.lo = 0UL;
    r.hi = 0UL;
    return r;
}

// Coefficient of the product from its three residues (Garner), exact below P1*P2*P3: A = a1 + P1*t2 in
// [0, P1*P2) as with two primes, then t3 = (a3 - A)/(P1*P2) mod P3 and c = A + P1*P2*t3 in 128 bits.
inline coef garner(const uint a1, const uint a2, const uint a3)
{
    const uint a1r = (a1 >= P2) ? a1 - P2 : a1;
    const uint df = (a2 >= a1r) ? a2 - a1r : a2 + P2 - a1r;
    const uint t2 = mm(df, G12, P2, P2INV);
    const ulong A = (ulong)a1 + (ulong)P1 * t2;
    const uint a1s = (a1 >= P3) ? a1 - P3 : a1;
    const uint t2s = (t2 >= P3) ? t2 - P3 : t2;
    const uint A3 = addm(a1s, mm(t2s, C13, P3, P3INV), P3);
    const uint t3 = mm(subm(a3, A3, P3), G3, P3, P3INV);
    const ulong p12 = (ulong)P1 * (ulong)P2;
    ulong lo = p12 * (ulong)t3;
    ulong hi = mul_hi(p12, (ulong)t3);
    lo += A;
    hi += (lo < A) ? 1UL : 0UL;
    coef r;
    r.lo = lo & MASK;
    r.hi = (lo >> D) | (hi << (64 - D));
    return r;
}
#endif

// t(xa) .. t(xa+cnt-1), the coefficients after two rounds of "every digit passes its carry to the next",
// from GET(x) = coefficient x. The digits stay a little above 2^D; the value they stand for is exact.
#define TRANGE_X(GET, xa, cnt, out)                                 \
    {                                                               \
        CTYPE tc0_ = GET((xa) - 1);                                 \
        ulong tup_ = CLO(tc0_) + CHI(GET((xa) - 2));                \
        for (int tq_ = 0; tq_ < (cnt); ++tq_) {                     \
            const CTYPE tc1_ = GET((xa) + tq_);                     \
            const ulong tu_ = CLO(tc1_) + CHI(tc0_);                \
            (out)[tq_] = (tu_ & MASK) + (tup_ >> D);                \
            tup_ = tu_;                                             \
            tc0_ = tc1_;                                            \
        }                                                           \
    }
// The same when GET(x) already gives t(x).
#define TCOPY_X(GET, xa, cnt, out)                                  \
    {                                                               \
        for (int tq_ = 0; tq_ < (cnt); ++tq_) (out)[tq_] = GET((xa) + tq_); \
    }

// The fold of the Montgomery step and the second, short Montgomery step, for LBX digits i0 .. i0+LBX-1 of
// one number:
//   T = Lo + H * 2^s  ->  V = H + K' * Lo,   s = Q0 * D,  N = K' * 2^s - 1,
//   m = V mod B^J2,  W = (V - m) / B^J2 + m * K' * B^(Q0 - J2),
// then two rounds of carries. The t values come from TRM(GET, ...); each digit goes to OUTF(index, value).
//
// With PLUS, N = K' * 2^s + 1, so K' * 2^s = -1 and -K' = B^(-Q0) (mod N). The fold takes Lo's digits t(x)
// through LOW: e(0) = 2B - t(0), e(x) = 2(B - 1) - t(x) for 0 < x < Q0 (each t(x) <= 2B - 2, which the host's
// fits_plus makes sure of), so E = sum e(x) B^x = 2 B^Q0 - Lo and V = H + 2 + K' * E = H - K' * Lo + 2N = -K' * T (mod N),
// with nothing negative. The second step takes m = B^J2 - (V mod B^J2) (digits MASK - r_q, plus one at q = 0) in
// place of V mod B^J2: W = (V + m) / B^J2 + m * K' * B^(Q0 - J2) = V / B^J2 (mod N), and (V + m) / B^J2 is V's
// digits from J2 up plus the carry out of the low J2 digits plus one. So W = T * R^(-1) (mod N) for either sign.
// Without PLUS the macros below leave the code of K' * 2^s - 1 as it was, token for token.
#ifdef PLUS
#define LOW(tv, x) ((((x) == 0) ? (2UL << D) : (2UL * MASK)) - (tv))
#define V0ADD(q) +(((q) == 0) ? 2UL : 0UL)
#define MDIG(v, q) ((uint)(MASK - ((v) & MASK)) + (((q) == 0) ? 1u : 0u))
#define CYM_END(c) (c) += 1UL;
#else
#define LOW(tv, x) (tv)
#define V0ADD(q)
#define MDIG(v, q) (uint)((v) & MASK)
#define CYM_END(c)
#endif
#define FOLD_CORE(TRM, GET, LBX, k, i0, OUTF)                                    \
    {                                                                            \
        const int ca_ = Q0 - J2;                                                 \
        const int cn_ = J2 + NK - 1;                                             \
        ulong conv_[J2 + NK - 1];                                                \
        ulong cym_ = 0UL;                                                        \
        for (int x_ = 0; x_ < cn_; ++x_) conv_[x_] = 0UL;                        \
        if ((i0) <= 2 || ((i0) - 2 < ca_ + cn_ && (i0) + (LBX) > ca_)) {         \
            ulong sl_[J2 + NK - 1];                                              \
            ulong sh_[J2];                                                       \
            TRM(GET, -(NK - 1), J2 + NK - 1, sl_);                               \
            TRM(GET, Q0, J2, sh_);                                               \
            uint md_[J2];                                                        \
            for (int q = 0; q < J2; ++q) {                                       \
                ulong v_ = sh_[q] + cym_ V0ADD(q);                               \
                for (int l = 0; l < NK; ++l)                                     \
                    if (q - l >= 0) v_ += (ulong)(k)[l] * LOW(sl_[q - l + (NK - 1)], q - l); \
                md_[q] = MDIG(v_, q);                                            \
                cym_ = v_ >> D;                                                  \
            }                                                                    \
            CYM_END(cym_)                                                        \
            for (int q = 0; q < J2; ++q)                                         \
                for (int l = 0; l < NK; ++l)                                     \
                    conv_[q + l] += (ulong)md_[q] * (k)[l];                      \
        }                                                                        \
        const int jA_ = (i0) + J2 - 2;                                           \
        ulong tl_[(LBX) + 2 + NK - 1];                                           \
        ulong th_[(LBX) + 2];                                                    \
        TRM(GET, jA_ - (NK - 1), (LBX) + 2 + NK - 1, tl_);                       \
        TRM(GET, Q0 + jA_, (LBX) + 2, th_);                                      \
        ulong wp_ = 0UL, up_ = 0UL;                                              \
        for (int q = 0; q < (LBX) + 2; ++q) {                                    \
            const int i_ = (i0) - 2 + q;                                         \
            const int j_ = jA_ + q;                                              \
            ulong w_ = 0UL;                                                      \
            if (i_ >= 0) {                                                       \
                w_ = th_[q];                                                     \
                for (int l = 0; l < NK; ++l) {                                   \
                    const int x_ = j_ - l;                                       \
                    if (x_ >= 0 && x_ < Q0) w_ += (ulong)(k)[l] * LOW(tl_[q + (NK - 1) - l], x_); \
                }                                                                \
                if (i_ == 0) w_ += cym_;                                         \
                if (i_ >= ca_ && i_ < ca_ + cn_) w_ += conv_[i_ - ca_];          \
            }                                                                    \
            const ulong u_ = (w_ & MASK) + (wp_ >> D);                           \
            if (q >= 2) OUTF(q - 2, (uint)((u_ & MASK) + (up_ >> D)));           \
            up_ = u_;                                                            \
            wp_ = w_;                                                            \
        }                                                                        \
    }

// ---------------------------------------------------------------------------
// An outer pass of LOGR stages over global memory (the rest is done in local memory). With two outer passes
// the outermost is fwd0 and inv (or the joined kernels) and the middle one fwd and inv, each program built
// with its own LOGR.

#ifdef LOGR
#define RR (1u << LOGR)

// The first forward pass (decimation in frequency): reads the digits of each number and writes every
// residue array.
__kernel void fwd0(__global const uint* zd, __global uint* a, __global const uint* tw)
{
    const size_t g = get_global_id(0);
    const uint i = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = PRN(pn);
    const uint nb = pn - pr * B;
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
    const uint lu0 = LEN_LOG - LOGR;
    const uint u0 = 1u << lu0;
    __global const uint* s = zd + (size_t)nb * (LEN / 2) + i;
    __global uint* x = a + (size_t)pn * LEN + i;
    __global const uint* t = tw + (size_t)pr * LEN;
    uint v[RR];
    for (uint k = 0; k < RR / 2; ++k) {
        const uint u = DIGIT_IN(s[k << lu0], p);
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

// A forward pass in place at any level (the middle pass when there are two): the stages with half-sizes
// u0 * 2^(LOGR-1) down to u0, u0 = 2^lu0.
__kernel void fwd(__global uint* a, __global const uint* tw, const uint lu0)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = PRN(pn);
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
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

// The matching stages of the inverse transform (decimation in time), the stages with half-sizes u0 up to
// u0 * 2^(LOGR-1), at any level.
__kernel void inv(__global uint* a, __global const uint* tw, const uint lu0)
{
    const size_t g = get_global_id(0);
    const uint w = (uint)g & ((LEN >> LOGR) - 1u);
    const uint pn = (uint)(g >> (LEN_LOG - LOGR));
    const uint pr = PRN(pn);
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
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

// ---------------------------------------------------------------------------
// The inner LOGM = LS stages, the pointwise square or product, and the first LS inverse stages, in local
// memory: one work-group of LWG threads takes one block of 2^LS neighbouring words of one (number, prime),
// in steps of up to four stages per thread with a barrier between steps. With LFIRST (no outer pass,
// LS = LEN_LOG) it reads the digits itself.

#ifdef LOGM
#if !defined(LS) || LS != LOGM || !defined(LWG)
#error "the local kernels need LS = LOGM and LWG"
#endif
#define LN (1u << LS)
// One padding word after every 32, so that threads striding by 16 words fall into different memory banks.
#define PADI(x) ((x) + ((x) >> 5))
#define LNP (LN + (LN >> 5))
// Radix of the first (outermost) step; the others take four stages each.
#define R1 (LS - 4 * ((LS - 1) / 4))
#define NST (1 + (LS - R1) / 4)

// One step of R forward stages (decimation in frequency), local to local: the stages with half-sizes
// 2^(lu0+R-1) down to 2^lu0 inside the block.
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

// The innermost four forward stages, the pointwise square with the scale factor and the first four
// inverse stages, on groups of 16 neighbouring words, all in registers.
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

// The forward steps of one block except the innermost one, and the inverse steps except the innermost one
// (at most four steps in all: LS <= 13). Step j has lu0 = LS - R1 - 4j; the innermost, j = NST - 1, has
// lu0 = 0 and four stages.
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

// Squaring of the inner part. One work-group per block.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lsq(__global uint* a, __global const uint* twf, __global const uint* twi,
         __global const uint* zd)
{
    __local uint s[LNP];
    const uint grp = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    const uint pn = grp >> (LEN_LOG - LS);
    const uint blk = grp & ((1u << (LEN_LOG - LS)) - 1u);
    const uint pr = PRN(pn);
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
    const uint sc = PSC(pr);
    __global uint* x = a + (size_t)pn * LEN + ((size_t)blk << LS);
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
#ifdef LFIRST
    __global const uint* src = zd + (size_t)(pn - pr * B) * (LEN / 2);
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = (k < LN / 2) ? DIGIT_IN(src[k], p) : 0u;
#else
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = x[k];
#endif
    barrier(CLK_LOCAL_MEM_FENCE);
    // The forward steps but the innermost, which lsqcore does with the square.
    LFWD_ALL(s, tf);
    lsqcore(s, tf, ti, tid, p, pinv, sc);
    barrier(CLK_LOCAL_MEM_FENCE);
    LINV_ALL(s, ti);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

// Product a <- a * b, both already through the outer forward pass (or, with LFIRST, both read from the
// digit buffers zd and zb). Not tuned. With an outer pass it holds one block in local memory, as lsq: the
// second factor goes through the local steps first and its transform is written back to b2 (which the next
// product fills again), then the first, and each thread multiplies by the words it wrote itself.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lmul(__global uint* a, __global uint* b2,
          __global const uint* twf, __global const uint* twi,
          __global const uint* zd, __global const uint* zb)
{
    __local uint s[LNP];
#ifdef LFIRST
    __local uint s2[LNP];
#endif
    const uint grp = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    const uint pn = grp >> (LEN_LOG - LS);
    const uint blk = grp & ((1u << (LEN_LOG - LS)) - 1u);
    const uint pr = PRN(pn);
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
    const uint sc = PSC(pr);
    __global uint* x = a + (size_t)pn * LEN + ((size_t)blk << LS);
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
#ifdef LFIRST
    __global const uint* src = zd + (size_t)(pn - pr * B) * (LEN / 2);
    __global const uint* src2 = zb + (size_t)(pn - pr * B) * (LEN / 2);
    for (uint k = tid; k < LN; k += LWG) {
        s[PADI(k)] = (k < LN / 2) ? src[k] : 0u;
        s2[PADI(k)] = (k < LN / 2) ? src2[k] : 0u;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    LFWD_ALL(s2, tf);
    // The innermost step, then the pointwise product.
    lfwd(s, tf, 0, 4, tid, p, pinv);
    lfwd(s2, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG)
        s[PADI(k)] = mm(mm(s[PADI(k)], s2[PADI(k)], p, pinv), sc, p, pinv);
#else
    __global uint* y2 = b2 + (size_t)pn * LEN + ((size_t)blk << LS);
    // The second factor's local steps, written back to b2.
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = y2[k];
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG) y2[k] = s[PADI(k)];
    barrier(CLK_LOCAL_MEM_FENCE);
    // The first factor's, then the pointwise product with the words this thread wrote.
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = x[k];
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG)
        s[PADI(k)] = mm(mm(s[PADI(k)], y2[k], p, pinv), sc, p, pinv);
#endif
    barrier(CLK_LOCAL_MEM_FENCE);
    linv(s, ti, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    LINV_ALL(s, ti);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

#ifdef LNUM
// With no outer pass (the whole transform is local), the whole squaring in one kernel: one work-group holds
// both primes of one number, reads the digits, transforms, squares, transforms back, rebuilds with carries,
// folds and writes the digits.
#if !defined(LFIRST) || LS != LEN_LOG
#error "lnum needs the whole transform in local memory"
#endif
#define TPT (LEN / LWG)
#define FLB ((LEN / 2) / LWG)
inline ulong cgl(__local const uint* s1, __local const uint* s2, const int x)
{
    if (x < 0 || x >= (int)LEN) return 0UL;
    return garner(s1[PADI(x)], s2[PADI(x)]);
}
#define CGL(x) cgl(s1, s2, (x))
#define TLL(x) ((((x) < 0) || ((x) >= (int)LEN)) ? 0UL : (ulong)s1[PADI(x)])
#define OUTP(q, val) dgp[(q)] = (val)
// s1, s2 hold residues -> s1 holds t.
#define REBUILD_L                                                          \
    {                                                                      \
        ulong tv[TPT];                                                     \
        const int x0 = (int)(tid * TPT);                                   \
        TRANGE_X(CGL, x0, TPT, tv);                                        \
        barrier(CLK_LOCAL_MEM_FENCE);                                      \
        for (int q = 0; q < TPT; ++q) s1[PADI(x0 + q)] = (uint)tv[q];      \
        barrier(CLK_LOCAL_MEM_FENCE);                                      \
    }
#define FOLD_L FOLD_CORE(TCOPY_X, TLL, FLB, kk, (int)(tid * FLB), OUTP)
#define TRANSFORM_ONE(s, pr_)                                              \
    {                                                                      \
        const uint p = (pr_) ? P2 : P1;                                    \
        const uint pinv = (pr_) ? P2INV : P1INV;                           \
        const uint sc = (pr_) ? SC2 : SC1;                                 \
        __global const uint* tf = twf + (size_t)(pr_) * LEN;               \
        __global const uint* ti = twi + (size_t)(pr_) * LEN;               \
        LFWD_ALL(s, tf);                                                   \
        lsqcore(s, tf, ti, tid, p, pinv, sc);                              \
        barrier(CLK_LOCAL_MEM_FENCE);                                      \
        LINV_ALL(s, ti);                                                   \
    }

__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lnum(__global const uint* twf, __global const uint* twi, __global uint* zd, __global const uint* kd)
{
    __local uint s1[LNP];
    __local uint s2[LNP];
    const uint nb = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    uint kk[NK];
    for (int l = 0; l < NK; ++l) kk[l] = kd[nb * NK + l];
    uint dgp[FLB];
    __global const uint* src = zd + (size_t)nb * (LEN / 2);
    for (uint k = tid; k < LN; k += LWG) {
        const uint v = (k < LN / 2) ? src[k] : 0u;
        s1[PADI(k)] = v;
        s2[PADI(k)] = v;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    TRANSFORM_ONE(s1, 0u);
    TRANSFORM_ONE(s2, 1u);
    REBUILD_L;
    FOLD_L;
    // Through s2 (free after the rebuild), so the stores to zd are coalesced.
    for (int q = 0; q < FLB; ++q) s2[PADI(tid * FLB + q)] = dgp[q];
    barrier(CLK_LOCAL_MEM_FENCE);
    __global uint* z = zd + (size_t)nb * (LEN / 2);
    for (uint k = tid; k < LN / 2; k += LWG) z[k] = s2[PADI(k)];
}
#endif

#ifndef P3
// Coefficient x of the product, rebuilt from its two residues.
inline ulong cget(__global const uint* r1, __global const uint* r2, const int x)
{
    if (x < 0 || x >= (int)LEN) return 0UL;
    return garner(r1[x], r2[x]);
}
#define CGT(x) cget(r1, r2, (x))
#else
// Coefficient x of the product, rebuilt from its three residues.
inline coef cget(__global const uint* r1, __global const uint* r2, __global const uint* r3, const int x)
{
    if (x < 0 || x >= (int)LEN) return CZERO;
    return garner(r1[x], r2[x], r3[x]);
}
#define CGT(x) cget(r1, r2, r3, (x))
#endif
#define OUTZ(q, val) z[(q)] = (val)

// Rebuild, carries, the fold and the second step in one kernel, from the residue arrays of a (the product's
// last step). One work item writes LB digits into the digit buffer.
__kernel void foldtop(__global const uint* a, __global const uint* kd, __global uint* zd)
{
    const size_t g = get_global_id(0);
    const uint per = (LEN / 2) / LB;
    const uint nb = (uint)(g / per);
    const int i0 = (int)(g % per) * LB;
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
#ifdef P3
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;
#endif
    uint k[NK];
    for (int l = 0; l < NK; ++l) k[l] = kd[nb * NK + l];
    __global uint* z = zd + (size_t)nb * (LEN / 2) + i0;
    FOLD_CORE(TRANGE_X, CGT, LB, k, i0, OUTZ);
}
#endif

// ---------------------------------------------------------------------------
// T51's joins with an outer pass: the rebuild and carries in the last inverse pass (invr), the fold in the
// next squaring's first forward pass (foldtfwd), or alone after the last squaring (foldt).

#ifdef JOIN
#if !defined(JW) || !defined(JLB) || !defined(JLWG) || !defined(JTJ)
#error "the joined kernels need JW, JLB, JLWG and JTJ"
#endif
#define TGG(x) ((((x) < 0) || ((x) >= (int)LEN)) ? 0UL : (ulong)tn[(x)])

// The fold alone, reading t (one word per coefficient) in place of the two residues.
__kernel void foldt(__global const uint* tb, __global const uint* kd, __global uint* zd)
{
    const size_t g = get_global_id(0);
    const uint per = (LEN / 2) / LB;
    const uint nb = (uint)(g / per);
    const int i0 = (int)(g % per) * LB;
    __global const uint* tn = tb + (size_t)nb * LEN;
    uint k[NK];
    for (int l = 0; l < NK; ++l) k[l] = kd[nb * NK + l];
    __global uint* z = zd + (size_t)nb * (LEN / 2) + i0;
#define OUTJ(q, val) z[(q)] = (val)
    FOLD_CORE(TCOPY_X, TGG, LB, k, i0, OUTJ);
}

#ifndef LOGR
#error "the joined kernels need the outer pass LOGR"
#endif
#define CC (LEN >> LOGR)

// The last (outermost) inverse pass for JW neighbouring columns of every prime of one number, plus two
// columns below them done again (the carries need the two coefficients below each one), then the rebuild
// and two rounds of carries: writes t for coefficients k*CC + c0 .. k*CC + c0 + JW - 1.
__kernel __attribute__((reqd_work_group_size(JLWG, 1, 1)))
void invr(__global const uint* a, __global const uint* tw, __global uint* tb)
{
    __local uint r1l[RR * (JW + 2)];
    __local uint r2l[RR * (JW + 2)];
#ifdef P3
    __local uint r3l[RR * (JW + 2)];
#define RLOF(pr) (((pr) == 2u) ? r3l : ((pr) ? r2l : r1l))
#else
#define RLOF(pr) ((pr) ? r2l : r1l)
#endif
    const uint grp = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    const uint nb = grp / (CC / JW);
    const int c0 = (int)((grp % (CC / JW)) * JW);
    const uint lu0 = LEN_LOG - LOGR;
    for (uint job = tid; job < NPR * (JW + 2); job += JLWG) {
        const uint pr = job / (JW + 2);
        const int cc = (int)(job % (JW + 2));
        int col = c0 - 2 + cc;
        uint shift = 0;
        // Below column 0 the coefficient belongs to the segment below.
        if (col < 0) { col += CC; shift = 1; }
        const uint p = PP(pr);
        const uint pinv = PPINV(pr);
        __global const uint* t = tw + (size_t)pr * LEN;
        __global const uint* x = a + (size_t)(pr * B + nb) * LEN + col;
        uint v[RR];
        for (uint k = 0; k < RR; ++k) v[k] = x[k << lu0];
        for (int k = 0; k < LOGR; ++k) {
            const uint hk = 1u << k;
            for (uint tt = 0; tt < RR; ++tt) {
                if (tt & hk) continue;
                const uint wv = t[(CC << k) + col + ((tt & (hk - 1u)) << lu0)];
                const uint u = v[tt], y = mm(v[tt + hk], wv, p, pinv);
                v[tt] = addm(u, y, p);
                v[tt + hk] = subm(u, y, p);
            }
        }
        __local uint* rl = RLOF(pr);
        for (uint k = 0; k + shift < RR; ++k) rl[(k + shift) * (JW + 2) + cc] = v[k];
        if (shift) rl[cc] = 0u;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    __global uint* tn = tb + (size_t)nb * LEN;
    for (uint job = tid; job < RR * (JW / JTJ); job += JLWG) {
        const uint k = job / (JW / JTJ);
        const int j0 = (int)((job % (JW / JTJ)) * JTJ);
        __local const uint* q1 = r1l + k * (JW + 2) + 2;
        __local const uint* q2 = r2l + k * (JW + 2) + 2;
#ifdef P3
        __local const uint* q3 = r3l + k * (JW + 2) + 2;
#define CGR(j) garner(q1[(j)], q2[(j)], q3[(j)])
#else
#define CGR(j) garner(q1[(j)], q2[(j)])
#endif
        ulong tv[JTJ];
        TRANGE_X(CGR, j0, JTJ, tv);
        for (int q = 0; q < JTJ; ++q) tn[k * CC + c0 + j0 + q] = (uint)tv[q];
    }
}

// The fold for digits k*CC + c0 .. k*CC + c0 + JW - 1 (k < RR/2) of one number, reading t, then the first
// forward pass (fwd0) on those JW columns for every prime, written to dst.
#define OUTD(q, val) dd[(q)] = (val)
__kernel __attribute__((reqd_work_group_size(JLWG, 1, 1)))
void foldtfwd(__global const uint* tb, __global const uint* kd, __global const uint* tw,
              __global uint* dst)
{
    const uint grp = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    const uint nb = grp / (CC / JW);
    const uint c0 = (grp % (CC / JW)) * JW;
    uint k[NK];
    for (int l = 0; l < NK; ++l) k[l] = kd[nb * NK + l];
    __global const uint* tn = tb + (size_t)nb * LEN;
    __local uint dg[(RR / 2) * JW];
    for (uint job = tid; job < (RR / 2) * (JW / JLB); job += JLWG) {
        const uint seg = job / (JW / JLB);
        const uint j0 = (job % (JW / JLB)) * JLB;
        const int i0 = (int)(seg * CC + c0 + j0);
        __local uint* dd = dg + seg * JW + j0;
        FOLD_CORE(TCOPY_X, TGG, JLB, k, i0, OUTD);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    const uint lu0 = LEN_LOG - LOGR;
    const uint u0 = 1u << lu0;
    for (uint job = tid; job < NPR * JW; job += JLWG) {
        const uint pr = job / JW;
        const uint c = job % JW;
        const uint i = c0 + c;
        const uint p = PP(pr);
        const uint pinv = PPINV(pr);
        __global const uint* t = tw + (size_t)pr * LEN;
        uint v[RR];
        for (uint k2 = 0; k2 < RR / 2; ++k2) {
            const uint u = dg[k2 * JW + c];
            v[k2] = u;
            v[k2 + RR / 2] = mm(u, t[(u0 << (LOGR - 1)) + i + (k2 << lu0)], p, pinv);
        }
        for (int k2 = LOGR - 2; k2 >= 0; --k2) {
            const uint hk = 1u << k2;
            for (uint tt = 0; tt < RR; ++tt) {
                if (tt & hk) continue;
                const uint wv = t[(u0 << k2) + i + ((tt & (hk - 1u)) << lu0)];
                const uint uu = v[tt], y = v[tt + hk];
                v[tt] = addm(uu, y, p);
                v[tt + hk] = mm(subm(uu, y, p), wv, p, pinv);
            }
        }
        __global uint* x = dst + (size_t)(pr * B + nb) * LEN + i;
        for (uint k2 = 0; k2 < RR; ++k2) x[k2 << lu0] = v[k2];
    }
}
#endif

// ---------------------------------------------------------------------------
// The base family (BASE): one step y <- y^2 * 3^bit modulo N = P(b), the residue as D = LEN/2 signed digits base b.
// After the transform (fwd0 / fwd / lsq / inv, or lsq alone) the residue arrays of `a` hold the acyclic square's
// coefficients modulo P1 and P2. bstep rebuilds each (Garner), centres it (the host's bound keeps every
// coefficient within (P1*P2 - 1)/2 in size), reduces modulo P(X):
//   BASE 1, P = X^D + 1:              e_j = c_j - c_(j+D)
//   BASE 2, P = X^D - X^M + 1 (M = D/2): e_j = c_j - c_(j+D) - c_(j+D+M) (j < M), e_j = c_j + c_(j+M) (j >= M)
//   BASE 3, P = X^D - X^M - 1:           e_j = c_j + c_(j+D) + c_(j+D+M) (j < M), e_j = c_j + c_(j+M) + 2 c_(j+D) (j >= M)
//     (with Y = X^M, Y^2 = Y + 1 and Y^3 = 2Y + 1: blocks C0 + C2 + C3 and C1 + C2 + 2 C3)
// multiplies by 3 where the step's bit is 1, splits each value into K balanced digits base b and sums the digits
// of each place (a digit past place D - 1 comes back as -digit at place - D (BASE 1, 2) or +digit (BASE 3), and with
// BASE 2 and 3 also +digit at place - D + M), then splits each sum once more (round two; the carry out of place D - 1
// comes back by the same rule). Every value is an exact integer: below 2^63 with two primes, held in 128 bits with three (the host's
// bound). Per number bp holds b, K, ceil(b/2) and the digit bound h after the carries; a split whose last quotient
// passes ceil(b/2), or a digit that passes h, sets the number's flag (never with a sound card inside the bound).
// One work item writes BLB digits of one number.
#ifdef BASE
#define DN (LEN / 2)
#define MH (DN / 2)
#define BLB 16
#define P12 ((ulong)P1 * (ulong)P2)
// The sign with which a digit past the top comes back at place - D: X^D = -1 (BASE 1), X^M - 1 (BASE 2), X^M + 1 (BASE 3).
#if BASE == 3
#define WRAP_SIGN 1
#else
#define WRAP_SIGN (-1)
#endif

#ifndef P3
#define HALFP ((P12 - 1UL) / 2UL)
// The residue arrays of one number, as the functions below take them.
#define RPAR __global const uint *r1, __global const uint *r2
#define RARG r1, r2

// Coefficient x (0 <= x < LEN) of the acyclic square, centred.
inline long bcoef(RPAR, const int x)
{
    const ulong c = garner(r1[x], r2[x]);
    return (c > HALFP) ? (long)c - (long)P12 : (long)c;
}

// The reduced coefficient e_s (0 <= s < DN) times m3.
inline long bred(RPAR, const int s, const long m3)
{
#if BASE == 1
    const long e = bcoef(RARG, s) - bcoef(RARG, s + DN);
#elif BASE == 2
    long e;
    if (s < MH) e = bcoef(RARG, s) - bcoef(RARG, s + DN) - bcoef(RARG, s + DN + MH);
    else e = bcoef(RARG, s) + bcoef(RARG, s + MH);
#else
    long e;
    if (s < MH) e = bcoef(RARG, s) + bcoef(RARG, s + DN) + bcoef(RARG, s + DN + MH);
    else e = bcoef(RARG, s) + bcoef(RARG, s + MH) + 2 * bcoef(RARG, s + DN);
#endif
    return e * m3;
}
#else
// With three primes a coefficient (below P1*P2*P3, about 2^92.6) and the reduced values are signed 128-bit integers
// (two's complement: lo the low 64 bits, hi the high 64 bits as signed).
#define RPAR __global const uint *r1, __global const uint *r2, __global const uint *r3
#define RARG r1, r2, r3
typedef struct { ulong lo; long hi; } i128;

inline i128 iadd(const i128 a, const i128 b)
{
    i128 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + ((r.lo < a.lo) ? 1L : 0L);
    return r;
}

inline i128 isub(const i128 a, const i128 b)
{
    i128 r;
    r.lo = a.lo - b.lo;
    r.hi = a.hi - b.hi - ((a.lo < b.lo) ? 1L : 0L);
    return r;
}

// P1*P2*P3 as a 128-bit integer.
inline i128 p123(void)
{
    i128 r;
    r.lo = P12 * (ulong)P3;
    r.hi = (long)mul_hi(P12, (ulong)P3);
    return r;
}

// Coefficient x of the acyclic square, centred: Garner's c in [0, P1*P2*P3) (as the three-prime rebuild makes it,
// without the split at bit D), then c - P1*P2*P3 where c > (P1*P2*P3 - 1)/2.
inline i128 bcoef(RPAR, const int x)
{
    const uint a1 = r1[x], a2 = r2[x], a3 = r3[x];
    const uint a1r = (a1 >= P2) ? a1 - P2 : a1;
    const uint df = (a2 >= a1r) ? a2 - a1r : a2 + P2 - a1r;
    const uint t2 = mm(df, G12, P2, P2INV);
    const ulong A = (ulong)a1 + (ulong)P1 * t2;
    const uint a1s = (a1 >= P3) ? a1 - P3 : a1;
    const uint t2s = (t2 >= P3) ? t2 - P3 : t2;
    const uint A3 = addm(a1s, mm(t2s, C13, P3, P3INV), P3);
    const uint t3 = mm(subm(a3, A3, P3), G3, P3, P3INV);
    i128 c;
    c.lo = P12 * (ulong)t3;
    c.hi = (long)mul_hi(P12, (ulong)t3);
    c.lo += A;
    c.hi += (c.lo < A) ? 1L : 0L;
    const i128 p = p123();
    // c > (p - 1)/2 = p >> 1 (p is odd); both are below 2^93, so hi compares as unsigned.
    const ulong hl = (p.lo >> 1) | ((ulong)p.hi << 63), hh = (ulong)p.hi >> 1;
    if ((ulong)c.hi > hh || ((ulong)c.hi == hh && c.lo > hl)) c = isub(c, p);
    return c;
}

// The reduced coefficient e_s (0 <= s < DN) times m3.
inline i128 bred(RPAR, const int s, const long m3)
{
#if BASE == 1
    i128 e = isub(bcoef(RARG, s), bcoef(RARG, s + DN));
#elif BASE == 2
    i128 e;
    if (s < MH) e = isub(isub(bcoef(RARG, s), bcoef(RARG, s + DN)), bcoef(RARG, s + DN + MH));
    else e = iadd(bcoef(RARG, s), bcoef(RARG, s + MH));
#else
    i128 e;
    if (s < MH) e = iadd(iadd(bcoef(RARG, s), bcoef(RARG, s + DN)), bcoef(RARG, s + DN + MH));
    else {
        const i128 c3 = bcoef(RARG, s + DN);
        e = iadd(iadd(bcoef(RARG, s), bcoef(RARG, s + MH)), iadd(c3, c3));
    }
#endif
    if (m3 == 3) e = iadd(iadd(e, e), e);
    return e;
}
#endif

// v = q*b + r with r in (-b/2, b/2].
inline long bsplit(long v, const long b, long* q)
{
    long qq = v / b;
    long r = v - qq * b;
    if (2 * r > b) { r -= b; qq += 1; }
    else if (2 * r <= -b) { r += b; qq -= 1; }
    *q = qq;
    return r;
}

// Digit i (0 <= i < K) of v's K balanced digits base b; the last is what is left after K - 1 splits.
inline long bdigit(long v, const int i, const int k, const long b, const long hb, uint* bad)
{
    long q = v;
    for (int j = 0; j < i; ++j) (void)bsplit(q, b, &q);
    if (i < k - 1) return bsplit(q, b, &q);
    if (q > hb || q < -hb) *bad = 1u;
    return q;
}

#ifndef P3
// Digit i of the reduced coefficient e_s times m3.
inline long bdig(RPAR, const int s, const long m3, const int i, const int k, const long b, const long hb, uint* bad)
{
    return bdigit(bred(RARG, s, m3), i, k, b, hb, bad);
}
#else
// Digit i of the reduced coefficient v = e_s times m3 (128 bits): the first split v = q*b + r (r balanced) by long
// division of |v| in 32-bit pieces (b < 2^31), q below 2^62 (the host's bound; flagged otherwise), then digit i - 1
// of q's K - 1 digits in 64 bits. With K = 1, v itself is the digit (flagged above hb).
inline long bdig(RPAR, const int s, const long m3, const int i, const int k, const long b, const long hb, uint* bad)
{
    const i128 v = bred(RARG, s, m3);
    const int neg = v.hi < 0;
    ulong lo = v.lo, hi = (ulong)v.hi;
    if (neg) {
        lo = ~lo + 1UL;
        hi = ~hi + ((lo == 0UL) ? 1UL : 0UL);
    }
    const ulong ub = (ulong)b;
    const ulong qh = hi / ub;
    ulong r = hi % ub;
    const ulong mid = (r << 32) | (lo >> 32);
    const ulong q1 = mid / ub;
    r = mid % ub;
    const ulong low = (r << 32) | (lo & 0xffffffffUL);
    const ulong q0 = low / ub;
    r = low % ub;
    const ulong uq = (q1 << 32) + q0;
    if (qh != 0UL || uq >= (1UL << 62)) *bad = 1u;
    if (k == 1) {
        if (qh != 0UL || uq != 0UL || (long)r > hb) *bad = 1u;
        return neg ? -(long)r : (long)r;
    }
    long q = neg ? -(long)uq : (long)uq;
    long rr = neg ? -(long)r : (long)r;
    if (2 * rr > b) { rr -= b; q += 1; }
    else if (2 * rr <= -b) { rr += b; q -= 1; }
    if (i == 0) return rr;
    return bdigit(q, i - 1, k - 1, b, hb, bad);
}
#endif

// The sum t_p (0 <= p < DN) of the first round: every digit that lands on place p.
inline long btval(RPAR, const int p, const long m3, const int k, const long b, const long hb, uint* bad)
{
    long t = 0;
    for (int i = 0; i < k; ++i) {
        int s = p - i;
        long sg = 1;
        if (s < 0) { s += DN; sg = WRAP_SIGN; }
        t += sg * bdig(RARG, s, m3, i, k, b, hb, bad);
    }
#if BASE >= 2
    // A digit past the top at place D + u (u = p - M) comes back as +digit at M + u as well.
    const int u = p - MH;
    if (u >= 0 && u < k - 1)
        for (int i = u + 1; i < k; ++i) t += bdig(RARG, DN + u - i, m3, i, k, b, hb, bad);
#endif
    return t;
}

__kernel void bstep(__global const uint* a, __global uint* zd, __global const uint* bp, __global const uint* bits,
                    __global uint* flags, const uint bw, const uint step)
{
    const size_t g = get_global_id(0);
    const uint per = DN / BLB;
    const uint nb = (uint)(g / per);
    const int j0 = (int)(g % per) * BLB;
    __global const uint* r1 = a + (size_t)nb * LEN;
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;
#ifdef P3
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;
#endif
    const long b = (long)bp[4 * nb];
    const int k = (int)bp[4 * nb + 1];
    const long hb = (long)bp[4 * nb + 2];
    const long h = (long)bp[4 * nb + 3];
    const long m3 = ((bits[(size_t)nb * bw + (step >> 5)] >> (step & 31u)) & 1u) ? 3 : 1;
    uint bad = 0u;
    // t of the place below each digit: t_(j0-1) (place D - 1 when j0 = 0), then t_j0 .. t_(j0+BLB-1).
    long tt[BLB + 1];
    tt[0] = btval(RARG, (j0 == 0) ? DN - 1 : j0 - 1, m3, k, b, hb, &bad);
    for (int q = 0; q < BLB; ++q) tt[q + 1] = btval(RARG, j0 + q, m3, k, b, hb, &bad);
#if BASE >= 2
    // Place M takes the carry out of place D - 1 as well.
    long hitop = 0;
    if (j0 <= MH && MH < j0 + BLB) (void)bsplit(btval(RARG, DN - 1, m3, k, b, hb, &bad), b, &hitop);
#endif
    __global uint* z = zd + (size_t)nb * DN + j0;
    long hprev;
    (void)bsplit(tt[0], b, &hprev);
    for (int q = 0; q < BLB; ++q) {
        const int p = j0 + q;
        long hi;
        const long lo = bsplit(tt[q + 1], b, &hi);
        long dg = lo + ((p == 0) ? WRAP_SIGN * hprev : hprev);
#if BASE >= 2
        if (p == MH) dg += hitop;
#endif
        if (dg > h || dg < -h) bad = 1u;
        z[q] = (uint)(int)dg;
        hprev = hi;
    }
    if (bad) flags[nb] = 1u;
}
#endif
