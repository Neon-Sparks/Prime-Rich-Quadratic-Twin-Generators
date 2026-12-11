// The general engine (general.rs): Montgomery products modulo any odd N on the three-prime transform. This file is
// built after kernels.cl into the same programs (general.rs puts the two sources together), so it uses that file's
// transform kernels (fwd0, fwd, inv, lsq, lmul), its local steps (lfwd, linv, LFWD_ALL, LINV_ALL) and mm, addm and
// subm, and the same build options; and these of its own:
//   GW, the bits of a digit (B = 2^GW, 16 <= GW <= 30).
// A residue is GDN = LEN/2 unsigned digits base B (R = B^GDN), each below the smallest prime, so that it enters the
// transform as it is. One step U = (f*X*Y + m*N)/R, with m = (f*X*Y mod R)*N' mod R and N' = -1/N mod R, is three
// exact products of length GDN, each rebuilt (Garner) from its three residues as a whole 128-bit integer:
//   gtcar: T = f*X*Y (f = 1, or the factor where the step's bit is 1), its 2*GDN digits, low half to tl, high half to th;
//   gmcar: m, the low GDN digits of T_low * N' (carries out of the top are dropped: they are multiples of R);
//   gucar: S = m*N + T, its digits from place GDN on, plus c = 1 where S's low half is R (not 0): U.
// The carries are two parallel rounds: each value v (below B^K) is cut into K pieces of GW bits, a place sums the
// pieces that land on it (s, at most K*(B - 1)), and a digit is s's low GW bits plus the high part of the sum below:
// d_j = (s_j mod B) + floor(s_(j-1) / B), at most B + K - 2. The host's bound (general.rs) fixes K for each kernel
// and proves every value exact; a value at or above B^K, or a digit past the top of T or S, sets the number's flag
// (never on a sound card inside the bound). What is checked: gtcar every value of T; gmcar every value it reads
// (places below GDN); gucar only the values that reach U's digits (from place GDN - K - 1 on). S's lower values
// enter U only through c and are not checked: a wrong one there (a faulty card) goes unflagged and is left to the
// Gerbicz-Li check. Checking them would add GDN more rebuilds to gucar's step (about 16 more per item of about 20).

#ifdef P3
#ifndef GW
#error "the general engine needs GW, the bits of a digit"
#endif

#define GDN (LEN / 2)
#define GMASK ((1UL << GW) - 1UL)
// Digits per work item of the carry kernels.
#define GCNT 16

typedef struct { ulong lo; ulong hi; } gu128;

// Coefficient x of a product, rebuilt from its three residues (Garner), whole: c in [0, P1*P2*P3), about 2^92.6.
inline gu128 ggarner(__global const uint* r1, __global const uint* r2, __global const uint* r3, const int x)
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
    const ulong p12 = (ulong)P1 * (ulong)P2;
    gu128 c;
    c.lo = p12 * (ulong)t3;
    c.hi = mul_hi(p12, (ulong)t3);
    c.lo += A;
    c.hi += (c.lo < A) ? 1UL : 0UL;
    return c;
}

// c * f for f below 2^32 (c below 2^93: the product is below 2^125).
inline gu128 gtimes(const gu128 c, const ulong f)
{
    gu128 r;
    r.lo = c.lo * f;
    r.hi = mul_hi(c.lo, f) + c.hi * f;
    return r;
}

// c + t.
inline gu128 gplus(const gu128 c, const ulong t)
{
    gu128 r;
    r.lo = c.lo + t;
    r.hi = c.hi + ((r.lo < t) ? 1UL : 0UL);
    return r;
}

inline gu128 gzero(void)
{
    gu128 r;
    r.lo = 0UL;
    r.hi = 0UL;
    return r;
}

// Piece k of v: bits k*GW .. k*GW + GW - 1.
inline ulong gpiece(const gu128 v, const int k)
{
    const int sh = k * GW;
    if (sh >= 128) return 0UL;
    if (sh >= 64) return (v.hi >> (sh - 64)) & GMASK;
    if (sh + GW <= 64) return (v.lo >> sh) & GMASK;
    return ((v.lo >> sh) | (v.hi << (64 - sh))) & GMASK;
}

// Whether v is at or above B^k (k pieces do not hold it).
inline uint gover(const gu128 v, const int k)
{
    const int sh = k * GW;
    if (sh >= 128) return 0u;
    if (sh >= 64) return (v.hi >> (sh - 64)) != 0UL;
    return v.hi != 0UL || (v.lo >> sh) != 0UL;
}

// The sums s(j) for j = j0 - lo .. j0 + GCNT - 1 into s[0 .. lo + GCNT - 1], from the values V(i) (GET(i), zero
// outside [vlo, vhi)) cut into k pieces each; *bad is set where a value does not fit k pieces.
#define GSUMS(GET, j0, lo, k, vlo, vhi, s, bad)                                 \
    {                                                                           \
        for (int q_ = 0; q_ < (lo) + GCNT; ++q_) (s)[q_] = 0UL;                 \
        const int first_ = (j0) - (lo) - ((k) - 1);                             \
        for (int i_ = first_; i_ < (j0) + GCNT; ++i_) {                         \
            if (i_ < (vlo) || i_ >= (vhi)) continue;                            \
            const gu128 v_ = GET(i_);                                           \
            if (gover(v_, (k))) *(bad) = 1u;                                    \
            for (int k_ = 0; k_ < (k); ++k_) {                                  \
                const int x_ = i_ + k_ - ((j0) - (lo));                         \
                if (x_ >= 0 && x_ < (lo) + GCNT) (s)[x_] += gpiece(v_, k_);     \
            }                                                                   \
        }                                                                       \
    }

// Whether anything lands at or above place top: the high part of s(top - 1) (stop1, given) and the pieces of
// V(i), i in [top - k + 1, top), that land at top or above.
#define GTOP(GET, top, k, stop1, bad)                                           \
    {                                                                           \
        if (((stop1) >> GW) != 0UL) *(bad) = 1u;                                \
        for (int i_ = (top) - (k) + 1; i_ < (top); ++i_) {                      \
            if (i_ < 0) continue;                                               \
            const gu128 v_ = GET(i_);                                           \
            for (int k_ = (top) - i_; k_ < (k); ++k_)                           \
                if (gpiece(v_, k_) != 0UL) *(bad) = 1u;                         \
        }                                                                       \
    }

// The residue arrays of number nb.
#define GRES                                                                    \
    __global const uint* r1 = a + (size_t)nb * LEN;                             \
    __global const uint* r2 = a + (size_t)(B + nb) * LEN;                       \
    __global const uint* r3 = a + (size_t)(2 * B + nb) * LEN;

// T = f * (the product in a), places j0 .. j0 + GCNT - 1 of 2*GDN; f is the number's own factor fas[nb] (its base a)
// where `sq` is 1 and the step's bit of the number is 1, else 1. The low half goes to tl, the high half to th (GDN
// digits per number each).
__kernel void gtcar(__global const uint* a, __global uint* tl, __global uint* th, __global const uint* bits,
                    __global uint* flags, const uint bw, const uint step, const uint sq, __global const uint* fas, const uint k)
{
    const size_t g = get_global_id(0);
    const uint per = LEN / GCNT;
    const uint nb = (uint)(g / per);
    const int j0 = (int)(g % per) * GCNT;
    GRES
    const ulong f = (sq && ((bits[(size_t)nb * bw + (step >> 5)] >> (step & 31u)) & 1u)) ? (ulong)fas[nb] : 1UL;
#define GT(i) gtimes(ggarner(r1, r2, r3, (i)), f)
    uint bad = 0u;
    ulong s[GCNT + 1];
    GSUMS(GT, j0, 1, (int)k, 0, (int)LEN, s, &bad);
    for (int q = 0; q < GCNT; ++q) {
        const int j = j0 + q;
        const uint d = (uint)((s[q + 1] & GMASK) + (s[q] >> GW));
        if (j < GDN) tl[(size_t)nb * GDN + j] = d;
        else th[(size_t)nb * GDN + (j - GDN)] = d;
    }
    if (j0 + GCNT == (int)LEN) GTOP(GT, (int)LEN, (int)k, s[GCNT], &bad);
#undef GT
    if (bad) flags[nb] = 1u;
}

// m: places j0 .. j0 + GCNT - 1 of GDN of the product in a (T_low * N'), from its coefficients below GDN alone.
__kernel void gmcar(__global const uint* a, __global uint* mz, __global uint* flags, const uint k)
{
    const size_t g = get_global_id(0);
    const uint per = GDN / GCNT;
    const uint nb = (uint)(g / per);
    const int j0 = (int)(g % per) * GCNT;
    GRES
#define GM(i) ggarner(r1, r2, r3, (i))
    uint bad = 0u;
    ulong s[GCNT + 1];
    GSUMS(GM, j0, 1, (int)k, 0, (int)GDN, s, &bad);
#undef GM
    for (int q = 0; q < GCNT; ++q) mz[(size_t)nb * GDN + j0 + q] = (uint)((s[q + 1] & GMASK) + (s[q] >> GW));
    if (bad) flags[nb] = 1u;
}

// T's digit i (tl below GDN, th from GDN).
inline ulong gtdig(__global const uint* tl, __global const uint* th, const uint nb, const int i)
{
    return (i < GDN) ? (ulong)tl[(size_t)nb * GDN + i] : (ulong)th[(size_t)nb * GDN + (i - GDN)];
}

// U: S = (the product in a, m * N) + T; digit q of U (place GDN + q of S) for q = q0 .. q0 + GCNT - 1, written to z;
// the item with q0 = 0 adds c = 1 where S's digit at place GDN - 1 is not zero (the low half of S is then R).
__kernel void gucar(__global const uint* a, __global const uint* tl, __global const uint* th, __global uint* z,
                    __global uint* flags, const uint k)
{
    const size_t g = get_global_id(0);
    const uint per = GDN / GCNT;
    const uint nb = (uint)(g / per);
    const int q0 = (int)(g % per) * GCNT;
    const int j0 = GDN + q0;
    GRES
#define GU(i) gplus(ggarner(r1, r2, r3, (i)), gtdig(tl, th, nb, (i)))
    uint bad = 0u;
    ulong s[GCNT + 2];
    GSUMS(GU, j0, 2, (int)k, 0, (int)LEN, s, &bad);
    for (int q = 0; q < GCNT; ++q) {
        uint d = (uint)((s[q + 2] & GMASK) + (s[q + 1] >> GW));
        if (q0 == 0 && q == 0) {
            const ulong low = (s[1] & GMASK) + (s[0] >> GW);
            if (low != 0UL) d += 1u;
        }
        z[(size_t)nb * GDN + q0 + q] = d;
    }
    if (j0 + GCNT == (int)LEN) GTOP(GU, (int)LEN, (int)k, s[GCNT + 1], &bad);
#undef GU
    if (bad) flags[nb] = 1u;
}
#endif

#if defined(LOGM) && defined(P3)
// Product a <- a * c with a factor c already wholly transformed (lfwdc's output, one array of LEN words per prime and
// number, as a): the local forward steps of a, the pointwise product with c and the scale, the local inverse steps.
// With LFIRST it reads the digits zd itself (zero above GDN), as lsq does.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lmulc(__global uint* a, __global const uint* c, __global const uint* twf, __global const uint* twi,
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
    __global const uint* cc = c + (size_t)pn * LEN + ((size_t)blk << LS);
    __global const uint* tf = twf + (size_t)pr * LEN;
    __global const uint* ti = twi + (size_t)pr * LEN;
#ifdef LFIRST
    __global const uint* src = zd + (size_t)(pn - pr * B) * (LEN / 2);
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = (k < LN / 2) ? src[k] : 0u;
#else
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = x[k];
#endif
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = mm(mm(s[PADI(k)], cc[k], p, pinv), sc, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    linv(s, ti, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    LINV_ALL(s, ti);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}

// The local forward steps alone, in place on a (after the outer forward passes), or with LFIRST from the digits zd
// into a: makes the factor c of lmulc.
__kernel __attribute__((reqd_work_group_size(LWG, 1, 1)))
void lfwdc(__global uint* a, __global const uint* twf, __global const uint* zd)
{
    __local uint s[LNP];
    const uint grp = (uint)get_group_id(0);
    const uint tid = (uint)get_local_id(0);
    const uint pn = grp >> (LEN_LOG - LS);
    const uint blk = grp & ((1u << (LEN_LOG - LS)) - 1u);
    const uint pr = PRN(pn);
    const uint p = PP(pr);
    const uint pinv = PPINV(pr);
    __global uint* x = a + (size_t)pn * LEN + ((size_t)blk << LS);
    __global const uint* tf = twf + (size_t)pr * LEN;
#ifdef LFIRST
    __global const uint* src = zd + (size_t)(pn - pr * B) * (LEN / 2);
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = (k < LN / 2) ? src[k] : 0u;
#else
    for (uint k = tid; k < LN; k += LWG) s[PADI(k)] = x[k];
#endif
    barrier(CLK_LOCAL_MEM_FENCE);
    LFWD_ALL(s, tf);
    lfwd(s, tf, 0, 4, tid, p, pinv);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint k = tid; k < LN; k += LWG) x[k] = s[PADI(k)];
}
#endif
