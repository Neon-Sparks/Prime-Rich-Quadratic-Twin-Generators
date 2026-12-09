//! T49 variant B, chosen with `--primes 3`: the squaring of the two-prime code
//! with three 31-bit primes, signed (balanced) digits of D bits, about twice
//! as wide, and therefore half the transform length. The two-prime code is
//! not touched by it.
//!
//! The chain has the two-prime code's meaning: z <- z^2 * R^(-1) mod N with
//! R = B^(Q0+J2), B = 2^D, N = K' * 2^s - 1, s = Q0 * D, K' = K * 2^e. Only
//! the digits differ: each lies in [-2^(D-1), 2^(D-1)) give or take a few
//! units after the carries, and the value z stands for may be negative. One
//! squaring:
//!
//! 1. the coefficients c of z^2 by an exact transform modulo three primes,
//!    each rebuilt (Garner) as a signed number centred on zero;
//! 2. two rounds of "every coefficient passes its carry to the next" with the
//!    balanced split x = lo + hi * 2^D, lo in [-2^(D-1), 2^(D-1));
//! 3. the fold V = H + K' * Lo and the short second Montgomery step of J2
//!    digits, as in the two-prime code, in 128-bit arithmetic;
//! 4. two rounds of carries again.
//!
//! The rebuild is exact while |c| < P1*P2*(P3-1)/2. A coefficient is a sum
//! of up to LEN/2 products of size up to 2^(2D-2); its worst case can pass
//! that limit, its typical size is far below. So this variant is exact with
//! overwhelming probability, not always: the model panics if a coefficient
//! ever reaches the limit, and the card relies on the check against GMP here
//! (on the Gerbicz check in a real program).

use crate::{inv32, median, power_sampler, powmod, run, to_mont, Kn, Rng};
use opencl3::command_queue::CommandQueue;
use opencl3::context::Context;
use opencl3::device::{get_all_devices, Device, CL_DEVICE_TYPE_GPU};
use opencl3::kernel::Kernel;
use opencl3::memory::{Buffer, ClMem, CL_MEM_READ_WRITE};
use opencl3::program::Program;
use opencl3::types::{cl_long, cl_uint, CL_BLOCKING};
use rug::integer::Order;
use rug::Integer;
use std::ptr;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::time::Instant;

const SRC3: &str = include_str!("kernels3.cl");
const PR: [u64; 3] = [2130706433, 2013265921, 1711276033];

#[derive(Clone, Debug)]
struct P3 {
    m: u32,
    d: u32,
    len_log: u32,
    b: usize,
    q0: usize,
    e: u32,
    /// Unsigned digits of K' = K * 2^e.
    nk: usize,
    /// Digits removed by the second, short Montgomery step.
    j2: usize,
    /// Digits beyond index n - 1 must stay zero.
    n: usize,
    plan: Vec<u32>,
    ls: u32,
    lwg: usize,
    lb: usize,
}

impl P3 {
    #[allow(clippy::too_many_arguments)]
    fn new(m: u32, d: u32, len_log: u32, b: usize, plan: Vec<u32>, ls: u32, lwg: usize, lb: usize) -> Self {
        // As the two-prime code: Q0 = m / D digits below the boundary, e the rest.
        let q0 = (m / d) as usize;
        let e = m - q0 as u32 * d;
        // K' < 2^(47+e), with two spare bits so that a residue of size below
        // 0.6 * N has no balanced digit above index Q0 + NK - 1.
        let nk = (47 + e + 2).div_ceil(d) as usize;
        // The two-prime rule: J2 * D >= 47 + D - 1 + 5.
        let j2 = (47 + d - 1 + 5).div_ceil(d) as usize;
        let n = q0 + nk + 1;
        let len = 1usize << len_log;
        assert!(2 * n + 2 <= len, "length too short: 2n+2 = {} > {}", 2 * n + 2, len);
        assert_eq!(plan.iter().sum::<u32>() + ls, len_log, "plan does not add up to the length");
        assert!((5..=13).contains(&ls), "--local S: S from 5 to 13");
        assert!((17..=48).contains(&d));
        assert!((len / 2) % lb == 0 && lb >= 4);
        assert!(q0 > j2 + nk + 4);
        assert!(b >= 4);
        P3 { m, d, len_log, b, q0, e, nk, j2, n, plan, ls, lwg, lb }
    }
    fn len(&self) -> usize {
        1 << self.len_log
    }
    fn half(&self) -> usize {
        self.len() / 2
    }
    fn kdigits(&self, k: u64) -> Vec<i64> {
        assert!(k & 1 == 1 && k < (1u64 << 47));
        let kp = (k as u128) << self.e;
        assert!(kp >> (self.nk as u32 * self.d) == 0);
        (0..self.nk).map(|l| ((kp >> (l as u32 * self.d)) as u64 & ((1u64 << self.d) - 1)) as i64).collect()
    }
    fn modulus(&self, k: u64) -> Integer {
        (Integer::from(k) << self.m) - 1u32
    }
    /// R^(-1) mod N for R = B^(Q0+J2).
    fn rinv(&self, n: &Integer) -> Integer {
        let r = Integer::from(1) << ((self.q0 + self.j2) as u32 * self.d);
        r.invert(n).expect("R is a power of two and N is odd")
    }
}

/// The rebuild is exact for |c| below this: P1*P2*(P3-1)/2.
fn limit() -> i128 {
    (PR[0] * PR[1]) as i128 * ((PR[2] - 1) / 2) as i128
}

/// Half the product of the three primes, in bits.
fn half_product_bits() -> f64 {
    (PR[0] as f64).log2() + (PR[1] as f64).log2() + (PR[2] as f64).log2() - 1.0
}

// ---------------------------------------------------------------------------
// Signed digits.

/// x mod n in [0, n).
fn modn(x: Integer, n: &Integer) -> Integer {
    let mut r = x % n;
    if r < 0 {
        r += n;
    }
    r
}

fn sdigits_to_int(z: &[i64], d: u32) -> Integer {
    let mut x = Integer::new();
    for &v in z.iter().rev() {
        x <<= d;
        x += v;
    }
    x
}

/// Balanced digits of a value x >= 0, zero-padded to `len`.
fn int_to_sdigits(x: &Integer, d: u32, len: usize) -> Vec<i64> {
    assert!(*x >= 0);
    let limbs = x.to_digits::<u64>(Order::Lsf);
    let mask = (1u64 << d) - 1;
    let half = 1i64 << (d - 1);
    let mut out = vec![0i64; len];
    let mut carry = 0i64;
    for (i, o) in out.iter_mut().enumerate() {
        let bit = i * d as usize;
        let (w, s) = (bit / 64, bit % 64);
        let mut v = 0u64;
        if w < limbs.len() {
            v = limbs[w] >> s;
            if s + d as usize > 64 && w + 1 < limbs.len() {
                v |= limbs[w + 1] << (64 - s);
            }
        }
        let mut t = (v & mask) as i64 + carry;
        carry = 0;
        if t >= half {
            t -= 1i64 << d;
            carry = 1;
        }
        *o = t;
    }
    assert_eq!(carry, 0);
    assert_eq!(&sdigits_to_int(&out, d), x, "value does not fit the digits");
    out
}

// ---------------------------------------------------------------------------
// The processor's model of what the kernels do, entry for entry.

/// The low D bits of x as a signed number in [-2^(D-1), 2^(D-1)).
fn lo(x: i128, d: u32) -> i64 {
    ((x as i64) << (64 - d)) >> (64 - d)
}

/// (x - lo(x)) / 2^D.
fn hi(x: i128, d: u32) -> i128 {
    (x - lo(x, d) as i128) >> d
}

fn fits64(x: i128) -> bool {
    x == x as i64 as i128
}

/// Largest coefficient seen, in size.
#[derive(Default)]
struct Stats {
    maxc: i128,
    count: u64,
}

fn model_conv(p: &P3, x: &[i64], y: &[i64], st: &mut Stats) -> Vec<i128> {
    let len = p.len();
    let ext = |z: &[i64]| z.iter().rposition(|&v| v != 0).map_or(0, |i| i + 1);
    let (nx, ny) = (ext(x), ext(y));
    assert!(nx + ny <= len + 1);
    let mut c = vec![0i128; len];
    for i in 0..nx {
        let xi = x[i] as i128;
        if xi == 0 {
            continue;
        }
        for (cj, &yj) in c[i..i + ny].iter_mut().zip(&y[..ny]) {
            *cj += xi * yj as i128;
        }
    }
    let lim = limit();
    for &v in &c {
        let a = v.abs();
        st.maxc = st.maxc.max(a);
        assert!(a < lim, "a coefficient reached the limit of the three primes: {a} >= {lim}");
    }
    st.count += c.len() as u64;
    c
}

/// V = H + K' * Lo after two rounds of carries, entries 0 .. LEN/2 + J2 - 1.
fn model_fold(p: &P3, kd: &[i64], c: &[i128]) -> Vec<i128> {
    let (d, len) = (p.d, p.len() as i64);
    let cg = |x: i64| if x < 0 || x >= len { 0 } else { c[x as usize] };
    let hc = |x: i64| {
        let h = hi(cg(x), d);
        assert!(fits64(h));
        h
    };
    let u = |x: i64| lo(cg(x), d) as i128 + hc(x - 1);
    let t = |x: i64| {
        let (a, b) = (u(x), u(x - 1));
        assert!(fits64(a) && fits64(b));
        lo(a, d) as i128 + hi(b, d)
    };
    let nv = p.half() + p.j2;
    (0..nv)
        .map(|j| {
            let mut s = t((p.q0 + j) as i64);
            for (l, &k) in kd.iter().enumerate() {
                let x = j as i64 - l as i64;
                if x >= 0 && x < p.q0 as i64 {
                    s += k as i128 * t(x);
                }
            }
            s
        })
        .collect()
}

/// The second, short Montgomery step and two rounds of carries.
fn model_top(p: &P3, kd: &[i64], v: &[i128]) -> Vec<i64> {
    let (d, j2, nk) = (p.d, p.j2, p.nk);
    let mut cym = 0i128;
    let mut md = Vec::new();
    for &vq in &v[..j2] {
        let t = vq + cym;
        md.push(lo(t, d));
        cym = hi(t, d);
        assert!(fits64(cym));
    }
    let cn = j2 + nk - 1;
    let mut conv = vec![0i128; cn];
    for (q, &m) in md.iter().enumerate() {
        for (l, &k) in kd.iter().enumerate() {
            conv[q + l] += m as i128 * k as i128;
        }
    }
    let ca = (p.q0 - j2) as i64;
    let wget = |i: i64| -> i128 {
        if i < 0 || i + j2 as i64 >= v.len() as i64 {
            return 0;
        }
        let mut w = v[(i + j2 as i64) as usize];
        if i == 0 {
            w += cym;
        }
        if i >= ca && i < ca + cn as i64 {
            w += conv[(i - ca) as usize];
        }
        w
    };
    let u = |i: i64| {
        let r = lo(wget(i), d) as i128 + hi(wget(i - 1), d);
        assert!(fits64(r));
        r
    };
    (0..p.half() as i64)
        .map(|i| {
            let z = lo(u(i), d) as i128 + hi(u(i - 1), d);
            assert!(fits64(z));
            z as i64
        })
        .collect()
}

fn model_step(p: &P3, kd: &[i64], z: &[i64], st: &mut Stats) -> Vec<i64> {
    let c = model_conv(p, z, z, st);
    model_top(p, kd, &model_fold(p, kd, &c))
}

// ---------------------------------------------------------------------------
// The batch: the same numbers and start values as the two-prime code's
// make_batch (the same draws in the same order), in signed digits.

struct Batch {
    ks: Vec<u64>,
    kd: Vec<i64>,
    /// b * LEN/2 digits.
    z0: Vec<i64>,
}

fn make_batch(p: &P3, seed: u64) -> Batch {
    let mut rng = Rng(seed);
    let half = p.half();
    let mut ks = Vec::new();
    let mut kd = Vec::new();
    let mut z0 = vec![0i64; p.b * half];
    for nb in 0..p.b {
        let k = match nb {
            0 => 15898321815u64,
            1 => (1u64 << 47) - 1,
            2 => (1u64 << 47) - 3,
            _ => (rng.next() >> 17) | 1 | (1 << 40),
        };
        let n = p.modulus(k);
        let start = match nb {
            2 => Integer::from(&n - (Integer::from(1) << (p.q0 as u32 * p.d))),
            3 => Integer::from(&n - 1u32),
            _ => {
                let words: Vec<u64> = (0..(p.m as usize + 47) / 64 + 2).map(|_| rng.next()).collect();
                Integer::from_digits(&words, Order::Lsf) % &n
            }
        };
        z0[nb * half..(nb + 1) * half].copy_from_slice(&int_to_sdigits(&start, p.d, half));
        ks.push(k);
        kd.extend_from_slice(&p.kdigits(k));
    }
    Batch { ks, kd, z0 }
}

/// x <- x^2 * R^(-1) mod N, `steps` times, with GMP (the two-prime code's
/// reference with this variant's R).
fn reference(p: &P3, k: u64, start: &Integer, steps: usize) -> Integer {
    let n = p.modulus(k);
    let rinv = p.rinv(&n);
    let mut x = start.clone();
    for _ in 0..steps {
        x.square_mut();
        x %= &n;
        x *= &rinv;
        x %= &n;
    }
    x
}

// ---------------------------------------------------------------------------
// The card.

struct Card3 {
    queue: CommandQueue,
    zd: Buffer<cl_long>,
    zb: Buffer<cl_long>,
    a: Buffer<cl_uint>,
    _b2: Buffer<cl_uint>,
    _kd: Buffer<cl_long>,
    _twf: Buffer<cl_uint>,
    _twi: Buffer<cl_uint>,
    fwd_a: Vec<Kn>,
    fwd_b: Vec<Kn>,
    inv_a: Vec<Kn>,
    lsq: Kn,
    lfwdb: Kn,
    lmul: Kn,
    foldtop: Kn,
    lws: Option<usize>,
    name: String,
    _progs: Vec<Program>,
    _ctx: Context,
}

/// A generator of the multiplicative group's 2-power part: a non-residue.
fn nonresidue(p: u64) -> u64 {
    (2..).find(|&g| powmod(g, (p - 1) / 2, p) == p - 1).unwrap()
}

fn twiddles3(len: usize) -> (Vec<u32>, Vec<u32>) {
    let mut twf = vec![0u32; 3 * len];
    let mut twi = vec![0u32; 3 * len];
    for (pr, &p) in PR.iter().enumerate() {
        let g = nonresidue(p);
        let mut h = 1usize;
        while h < len {
            let w = powmod(g, (p - 1) / (2 * h as u64), p);
            assert_eq!(powmod(w, h as u64, p), p - 1, "not a primitive root");
            let wi = powmod(w, p - 2, p);
            let (mut x, mut xi) = (1u64, 1u64);
            for i in 0..h {
                twf[pr * len + h + i] = to_mont(x, p);
                twi[pr * len + h + i] = to_mont(xi, p);
                x = x * w % p;
                xi = xi * wi % p;
            }
            h *= 2;
        }
    }
    (twf, twi)
}

impl Card3 {
    fn new(p: &P3, kd: &[i64], lws: Option<usize>) -> Self {
        for &q in &PR {
            assert!(Integer::from(q).is_probably_prime(30) != rug::integer::IsPrime::No);
        }
        let ids = get_all_devices(CL_DEVICE_TYPE_GPU).expect("no OpenCL driver");
        let dev = ids
            .iter()
            .map(|&id| Device::new(id))
            .find(|d| d.vendor().unwrap_or_default().to_uppercase().contains("NVIDIA"))
            .or_else(|| ids.first().map(|&id| Device::new(id)))
            .expect("no graphics card found by OpenCL");
        let name = format!("{} ({})", dev.name().unwrap_or_default().trim(), dev.version().unwrap_or_default().trim());
        let ctx = Context::from_device(&dev).expect("context");
        let queue = CommandQueue::create_default_with_properties(&ctx, 0, 0).expect("queue");
        let len = p.len();
        let (p1, p2, p3) = (PR[0], PR[1], PR[2]);
        let leninv = |pp: u64| powmod(len as u64, pp - 2, pp);
        // scale = len^-1 * R^2 mod p, as a plain number handed to mm().
        let sc = |pp: u64| to_mont(to_mont(leninv(pp), pp) as u64, pp);
        let rt = |pp: u64| ((1u128 << 64) % pp as u128) as u64;
        let g12 = to_mont(powmod(p1, p2 - 2, p2), p2);
        let c13 = to_mont(p1 % p3, p3);
        let g3 = to_mont(powmod((p1 % p3) * (p2 % p3) % p3, p3 - 2, p3), p3);
        let base = format!(
            "-DLEN_LOG={} -DB={} -DD={} -DQ0={} -DNK={} -DJ2={} -DLB={} -DP1INV={}u -DP2INV={}u -DP3INV={}u \
             -DSC1={}u -DSC2={}u -DSC3={}u -DRT1={}u -DRT2={}u -DRT3={}u -DG12={}u -DG3={}u -DC13={}u",
            p.len_log, p.b, p.d, p.q0, p.nk, p.j2, p.lb,
            inv32(p1 as u32), inv32(p2 as u32), inv32(p3 as u32),
            sc(p1), sc(p2), sc(p3), rt(p1), rt(p2), rt(p3), g12, g3, c13
        );
        let build = |extra: String| {
            Program::create_and_build_from_source(&ctx, SRC3, &format!("{base} {extra}"))
                .unwrap_or_else(|log| panic!("kernel build failed:\n{log}"))
        };
        let main = build(format!(
            "-DLS={} -DLWG={}{}",
            p.ls,
            p.lwg,
            if p.plan.is_empty() { " -DLFIRST" } else { "" }
        ));
        let mut radices: Vec<u32> = p.plan.clone();
        radices.sort();
        radices.dedup();
        let outer: Vec<(u32, Program)> = radices.iter().map(|&r| (r, build(format!("-DLOGR={r}")))).collect();

        let mk_u32 = |count: usize| unsafe {
            Buffer::<cl_uint>::create(&ctx, CL_MEM_READ_WRITE, count, ptr::null_mut()).expect("buffer")
        };
        let mk_i64 = |count: usize| unsafe {
            Buffer::<cl_long>::create(&ctx, CL_MEM_READ_WRITE, count, ptr::null_mut()).expect("buffer")
        };
        let zd = mk_i64(p.b * p.half());
        let zb = mk_i64(p.b * p.half());
        let a = mk_u32(3 * p.b * len);
        let b2 = mk_u32(3 * p.b * len);
        let mut kdb = mk_i64(p.b * p.nk);
        let (twf, twi) = twiddles3(len);
        let mut twfb = mk_u32(twf.len());
        let mut twib = mk_u32(twi.len());
        unsafe {
            queue.enqueue_write_buffer(&mut kdb, CL_BLOCKING, 0, kd, &[]).expect("write");
            queue.enqueue_write_buffer(&mut twfb, CL_BLOCKING, 0, &twf, &[]).expect("write");
            queue.enqueue_write_buffer(&mut twib, CL_BLOCKING, 0, &twi, &[]).expect("write");
        }

        let prog_of = |r: u32| &outer.iter().find(|(x, _)| *x == r).unwrap().1;
        let fwd = |digits: &Buffer<cl_long>, data: &Buffer<cl_uint>| -> Vec<Kn> {
            let mut out = Vec::new();
            let mut top = p.len_log;
            for (n, &r) in p.plan.iter().enumerate() {
                let lu0: cl_uint = top - r;
                let k = Kernel::create(prog_of(r), if n == 0 { "fwd0" } else { "fwd" }).expect("kernel");
                unsafe {
                    if n == 0 {
                        k.set_arg(0, &digits.get()).unwrap();
                        k.set_arg(1, &data.get()).unwrap();
                        k.set_arg(2, &twfb.get()).unwrap();
                    } else {
                        k.set_arg(0, &data.get()).unwrap();
                        k.set_arg(1, &twfb.get()).unwrap();
                        k.set_arg(2, &lu0).unwrap();
                    }
                }
                out.push((k, 3 * p.b * (len >> r), None));
                top -= r;
            }
            out
        };
        let fwd_a = fwd(&zd, &a);
        let fwd_b = fwd(&zb, &b2);
        let mut inv_a = Vec::new();
        let mut top = p.len_log;
        for &r in &p.plan {
            let lu0: cl_uint = top - r;
            let k = Kernel::create(prog_of(r), "inv").expect("kernel");
            unsafe {
                k.set_arg(0, &a.get()).unwrap();
                k.set_arg(1, &twib.get()).unwrap();
                k.set_arg(2, &lu0).unwrap();
            }
            inv_a.push((k, 3 * p.b * (len >> r), None));
            top -= r;
        }
        inv_a.reverse();

        let lsq = Kernel::create(&main, "lsq").expect("kernel");
        let lfwdb = Kernel::create(&main, "lfwdb").expect("kernel");
        let lmul = Kernel::create(&main, "lmul").expect("kernel");
        let foldtop = Kernel::create(&main, "foldtop").expect("kernel");
        unsafe {
            lsq.set_arg(0, &a.get()).unwrap();
            lsq.set_arg(1, &twfb.get()).unwrap();
            lsq.set_arg(2, &twib.get()).unwrap();
            lsq.set_arg(3, &zd.get()).unwrap();
            lfwdb.set_arg(0, &b2.get()).unwrap();
            lfwdb.set_arg(1, &twfb.get()).unwrap();
            lfwdb.set_arg(2, &zb.get()).unwrap();
            lmul.set_arg(0, &a.get()).unwrap();
            lmul.set_arg(1, &b2.get()).unwrap();
            lmul.set_arg(2, &twfb.get()).unwrap();
            lmul.set_arg(3, &twib.get()).unwrap();
            lmul.set_arg(4, &zd.get()).unwrap();
            foldtop.set_arg(0, &a.get()).unwrap();
            foldtop.set_arg(1, &kdb.get()).unwrap();
            foldtop.set_arg(2, &zd.get()).unwrap();
        }
        let gl = 3 * p.b * (len >> p.ls) * p.lwg;
        let mut progs = vec![main];
        progs.extend(outer.into_iter().map(|(_, pr)| pr));
        Card3 {
            queue,
            zd,
            zb,
            a,
            _b2: b2,
            _kd: kdb,
            _twf: twfb,
            _twi: twib,
            fwd_a,
            fwd_b,
            inv_a,
            lsq: (lsq, gl, Some(p.lwg)),
            lfwdb: (lfwdb, gl, Some(p.lwg)),
            lmul: (lmul, gl, Some(p.lwg)),
            foldtop: (foldtop, p.b * p.half() / p.lb, None),
            lws,
            name,
            _progs: progs,
            _ctx: ctx,
        }
    }

    fn load(&mut self, which: u8, z: &[i64]) {
        let buf = match which {
            0 => &mut self.zd,
            1 => &mut self.zb,
            _ => unreachable!(),
        };
        unsafe {
            self.queue.enqueue_write_buffer(buf, CL_BLOCKING, 0, z, &[]).expect("write");
        }
    }

    fn read_a(&self, count: usize) -> Vec<u32> {
        let mut out = vec![0u32; count];
        unsafe {
            self.queue.enqueue_read_buffer(&self.a, CL_BLOCKING, 0, &mut out, &[]).expect("read");
        }
        out
    }

    fn read_z(&self, p: &P3) -> Vec<i64> {
        let mut d = vec![0i64; p.b * p.half()];
        unsafe {
            self.queue.enqueue_read_buffer(&self.zd, CL_BLOCKING, 0, &mut d, &[]).expect("read");
        }
        d
    }

    fn transform_kernels(&self) -> Vec<&Kn> {
        let mut v: Vec<&Kn> = self.fwd_a.iter().collect();
        v.push(&self.lsq);
        v.extend(self.inv_a.iter());
        v
    }

    fn transform_square(&self) {
        for k in self.transform_kernels() {
            run(&self.queue, k, self.lws);
        }
    }

    fn square(&self) {
        self.transform_square();
        run(&self.queue, &self.foldtop, self.lws);
    }

    /// zd <- zd * zb * R^(-1); zb keeps its digits.
    fn product(&self) {
        for k in &self.fwd_a {
            run(&self.queue, k, self.lws);
        }
        for k in &self.fwd_b {
            run(&self.queue, k, self.lws);
        }
        run(&self.queue, &self.lfwdb, self.lws);
        run(&self.queue, &self.lmul, self.lws);
        for k in &self.inv_a {
            run(&self.queue, k, self.lws);
        }
        run(&self.queue, &self.foldtop, self.lws);
    }

    fn finish(&self) {
        self.queue.finish().expect("finish");
    }
}

/// T50: the three-prime card as the chain mode uses it.
struct Chain3 {
    card: Card3,
    extra: crate::chain::Extra,
    p: P3,
}

impl Chain3 {
    fn new(p: &P3, lws: Option<usize>) -> Self {
        let kd = vec![0i64; p.b * p.nk];
        let card = Card3::new(p, &kd, lws);
        // The digit buffers hold b * LEN/2 64-bit words: twice as many 32-bit words.
        let extra = crate::chain::Extra::new(&card._ctx, card.zd.get(), card.zb.get(), 2 * p.b * p.half());
        Chain3 { card, extra, p: p.clone() }
    }
}

impl crate::chain::ChainCard for Chain3 {
    fn batch(&self) -> usize {
        self.p.b
    }
    fn m(&self) -> u32 {
        self.p.m
    }
    fn rbits(&self) -> u32 {
        (self.p.q0 + self.p.j2) as u32 * self.p.d
    }
    fn set_ks(&mut self, ks: &[u64]) {
        assert_eq!(ks.len(), self.p.b);
        let kd: Vec<i64> = ks.iter().flat_map(|&k| self.p.kdigits(k)).collect();
        unsafe {
            self.card.queue.enqueue_write_buffer(&mut self.card._kd, CL_BLOCKING, 0, &kd, &[]).expect("write");
        }
    }
    fn load_z(&mut self, vals: &[Integer]) {
        let half = self.p.half();
        let mut d = Vec::with_capacity(self.p.b * half);
        for v in vals {
            d.extend_from_slice(&int_to_sdigits(v, self.p.d, half));
        }
        self.card.load(0, &d);
    }
    fn read_z(&self) -> Vec<Integer> {
        let half = self.p.half();
        self.card.read_z(&self.p).chunks(half).map(|c| sdigits_to_int(c, self.p.d)).collect()
    }
    fn square(&self) {
        self.card.square();
    }
    fn product(&self) {
        self.card.product();
    }
    fn copy(&self, from: crate::chain::Buf, to: crate::chain::Buf) {
        self.extra.copy(&self.card.queue, from, to);
    }
    fn flush(&self) {
        self.card.queue.flush().unwrap();
    }
    fn finish(&self) {
        self.card.finish();
    }
    fn inject(&mut self, nb: usize) {
        let half = self.p.half();
        unsafe {
            self.card
                .queue
                .enqueue_write_buffer(&mut self.card.zd, CL_BLOCKING, (nb * half + 3) * 8, &[1000i64], &[])
                .expect("write");
        }
        println!("  fault: digit 3 of number {nb} set to 1000");
    }
    fn name(&self) -> String {
        self.card.name.clone()
    }
    fn describe(&self) -> String {
        format!(
            "three primes, length {}, D = {}, batch {}, outer {:?}, {} stages local in {} threads, lb {}, lws {:?}",
            self.p.len(), self.p.d, self.p.b, self.p.plan, self.p.ls, self.p.lwg, self.p.lb, self.card.lws
        )
    }
}

// ---------------------------------------------------------------------------
// Modes.

fn print_headroom(st: &Stats, label: &str) {
    let bits = (st.maxc as f64).log2();
    println!(
        "{label}: largest |coefficient| 2^{:.2} over {} coefficients; half the primes' product 2^{:.2}; headroom {:.2} bits",
        bits,
        st.count,
        half_product_bits(),
        half_product_bits() - bits
    );
}

fn mode_model(p: &P3, steps: usize) -> bool {
    let batch = make_batch(p, 1);
    let half = p.half();
    let mut ok = true;
    let mut st = Stats::default();
    // The worst case the limit would have to cover: n products of the
    // largest digit seen, squared.
    let mut maxd = 0i64;
    for nb in 0..p.b.min(4) {
        let kd = &batch.kd[nb * p.nk..(nb + 1) * p.nk];
        let mut z = batch.z0[nb * half..(nb + 1) * half].to_vec();
        let start = sdigits_to_int(&z, p.d);
        let mut maxz = 0i64;
        for _ in 0..steps {
            z = model_step(p, kd, &z, &mut st);
            maxz = maxz.max(z.iter().map(|x| x.abs()).max().unwrap());
            assert!(z[p.n..].iter().all(|&x| x == 0), "digits beyond n");
        }
        maxd = maxd.max(maxz);
        let n = p.modulus(batch.ks[nb]);
        let got = sdigits_to_int(&z, p.d);
        let want = reference(p, batch.ks[nb], &start, steps);
        let same = modn(got.clone(), &n) == want;
        let ratio = (Integer::from(&got * 10000u32) / &n).to_f64() / 10000.0;
        println!(
            "model, number {nb} (K = {}): {} after {steps} steps; largest |digit| 2^{} + {}; value / N = {:.4}",
            batch.ks[nb],
            if same { "agrees with GMP" } else { "DIFFERS from GMP" },
            p.d - 1,
            maxz - (1i64 << (p.d - 1)),
            ratio
        );
        ok &= same;
    }
    print_headroom(&st, "model");
    let worst = (p.n as f64).log2() + 2.0 * (maxd as f64).log2();
    println!(
        "worst case of a coefficient with these digits: 2^{:.2} ({:+.2} bits against half the product)",
        worst,
        worst - half_product_bits()
    );
    ok
}

fn mode_trace(p: &P3, lws: Option<usize>) -> bool {
    let batch = make_batch(p, 1);
    let (len, half) = (p.len(), p.half());
    let mut card = Card3::new(p, &batch.kd, lws);
    println!("card: {}", card.name);
    card.load(0, &batch.z0);
    card.transform_square();
    card.finish();
    let a = card.read_a(3 * p.b * len);
    let mut ok = true;
    let mut cs = Vec::new();
    let mut st = Stats::default();
    for nb in 0..p.b {
        let z = &batch.z0[nb * half..(nb + 1) * half];
        let c = model_conv(p, z, z, &mut st);
        for (pr, &q) in PR.iter().enumerate() {
            let got = &a[(pr * p.b + nb) * len..(pr * p.b + nb + 1) * len];
            let bad = (0..len).find(|&i| got[i] as i128 != c[i].rem_euclid(q as i128));
            if let Some(i) = bad {
                println!(
                    "transform: number {nb}, prime {pr}: first difference at index {i}: card {} model {}",
                    got[i],
                    c[i].rem_euclid(q as i128)
                );
                ok = false;
            }
        }
        cs.push(c);
    }
    println!("transform and square: {}", if ok { "same as the model" } else { "DIFFERENT" });
    print_headroom(&st, "trace, start values");
    if !ok {
        return false;
    }
    run(&card.queue, &card.foldtop, card.lws);
    card.finish();
    let z = card.read_z(p);
    for nb in 0..p.b {
        let kd = &batch.kd[nb * p.nk..(nb + 1) * p.nk];
        let mz = model_top(p, kd, &model_fold(p, kd, &cs[nb]));
        let got = &z[nb * half..(nb + 1) * half];
        if let Some(i) = (0..half).find(|&i| got[i] != mz[i]) {
            println!("fold and top: number {nb}: first difference at index {i}: card {} model {}", got[i], mz[i]);
            ok = false;
        }
    }
    println!("fold and top: {}", if ok { "same as the model" } else { "DIFFERENT" });
    ok
}

fn verify(p: &P3, batch: &Batch, a: &[i64], which: &[usize], steps: usize, label: &str) -> bool {
    let half = p.half();
    let mut ok = true;
    for &nb in which {
        let n = p.modulus(batch.ks[nb]);
        let start = sdigits_to_int(&batch.z0[nb * half..(nb + 1) * half], p.d);
        let want = reference(p, batch.ks[nb], &start, steps);
        let got = modn(sdigits_to_int(&a[nb * half..(nb + 1) * half], p.d), &n);
        if got != want {
            println!("{label}: number {nb} (K = {}): DIFFERS from GMP after {steps} squarings", batch.ks[nb]);
            ok = false;
        }
    }
    ok
}

fn mode_check(p: &P3, steps: usize, lws: Option<usize>) -> bool {
    let batch = make_batch(p, 1);
    let half = p.half();
    let mut card = Card3::new(p, &batch.kd, lws);
    println!("card: {}", card.name);
    card.load(0, &batch.z0);
    for i in 0..steps {
        card.square();
        if i % 64 == 63 {
            card.queue.flush().unwrap();
        }
    }
    card.finish();
    let a = card.read_z(p);
    let which: Vec<usize> = (0..p.b.min(4)).collect();
    let ok = verify(p, &batch, &a, &which, steps, "squarings");
    println!(
        "check, three primes, m = {}, length {}, {} bits per signed digit, batch {}: {} squarings of {} numbers: {}",
        p.m,
        p.len(),
        p.d,
        p.b,
        steps,
        which.len(),
        if ok { "all agree with GMP bit for bit" } else { "FAILED" }
    );
    // One product: (z0 squared `steps` times) * z0 * R^-1.
    card.load(1, &batch.z0);
    card.product();
    card.finish();
    let a2 = card.read_z(p);
    let mut okp = true;
    for &nb in &which {
        let n = p.modulus(batch.ks[nb]);
        let x = sdigits_to_int(&a[nb * half..(nb + 1) * half], p.d);
        let y = sdigits_to_int(&batch.z0[nb * half..(nb + 1) * half], p.d);
        let want = modn(Integer::from(&x * &y) * p.rinv(&n), &n);
        let got = modn(sdigits_to_int(&a2[nb * half..(nb + 1) * half], p.d), &n);
        okp &= got == want;
    }
    println!("check, one product of two residues: {}", if okp { "agrees with GMP" } else { "FAILED" });
    ok && okp
}

fn mode_time(p: &P3, lws: Option<usize>, n_sq: usize, warm: usize, rounds: usize, power_secs: f64) -> bool {
    let batch = make_batch(p, 1);
    let mut card = Card3::new(p, &batch.kd, lws);
    card.load(0, &batch.z0);
    let burst = |card: &Card3, count: usize| {
        for i in 0..count {
            card.square();
            if i % 64 == 63 {
                card.queue.flush().unwrap();
            }
        }
        card.finish();
    };
    burst(&card, warm);
    let mut times = Vec::new();
    for _ in 0..rounds {
        let t = Instant::now();
        burst(&card, n_sq);
        times.push(t.elapsed().as_secs_f64());
    }
    let total = warm + rounds * n_sq;
    let a = card.read_z(p);
    let which: Vec<usize> = (0..p.b.min(4)).collect();
    let ok = verify(p, &batch, &a, &which, total, "timed run");

    let (mut watts, mut us_long) = (Vec::new(), f64::NAN);
    if power_secs > 0.0 {
        let per_sq = median(times.clone()) / n_sq as f64;
        let n_long = ((power_secs / per_sq) as usize).max(n_sq);
        burst(&card, n_sq);
        let stop = Arc::new(AtomicBool::new(false));
        let sampler = power_sampler(stop.clone(), 400);
        let t = Instant::now();
        burst(&card, n_long);
        us_long = t.elapsed().as_secs_f64() / n_long as f64 / p.b as f64 * 1e6;
        stop.store(true, Ordering::Relaxed);
        watts = sampler.join().unwrap();
        if watts.len() > 4 {
            watts.drain(..2);
        }
    }

    // Each kind of kernel alone (the values are not used afterwards).
    let alone = |ks: &[&Kn], reps: usize| -> f64 {
        let go = |count: usize| {
            for i in 0..count {
                for k in ks {
                    run(&card.queue, k, card.lws);
                }
                if i % 64 == 63 {
                    card.queue.flush().unwrap();
                }
            }
            card.finish();
        };
        go(reps);
        let t = Instant::now();
        go(reps);
        t.elapsed().as_secs_f64() / reps as f64
    };
    let reps = n_sq;
    let t_tr = alone(&card.transform_kernels(), reps);
    let t_fold = alone(&[&card.foldtop], reps);

    card.load(0, &batch.z0);
    card.load(1, &batch.z0);
    let mut t_prod = 0.0;
    for _ in 0..2 {
        card.finish();
        let t = Instant::now();
        for i in 0..reps {
            card.product();
            if i % 64 == 63 {
                card.queue.flush().unwrap();
            }
        }
        card.finish();
        t_prod = t.elapsed().as_secs_f64() / reps as f64;
    }

    let med = median(times.clone());
    let us = med / n_sq as f64 / p.b as f64 * 1e6;
    let tests = 1.0 / (us * 1e-6 * p.m as f64);
    let w = if watts.is_empty() { f64::NAN } else { watts.iter().sum::<f64>() / watts.len() as f64 };
    let per = |x: f64| x / p.b as f64 * 1e6;
    println!(
        "time, three primes, m={} len={} D={} B={} plan={:?}+{} local {} lwg {} lb {} lws={:?}: rounds {:?} s; median {:.4} us per squaring per number; {:.4} tests/s; long run {:.4} us, card {:.0} W ({} samples), {:.5} tests/J; parts (us per number): transforms {:.4}, carries and fold {:.4}; product {:.4}; check after {} squarings: {}",
        p.m, p.len(), p.d, p.b, p.plan, p.ls, p.ls, p.lwg, p.lb, lws,
        times.iter().map(|t| (t * 1000.0).round() / 1000.0).collect::<Vec<_>>(),
        us, tests, us_long, w, watts.len(), 1.0 / (us_long * 1e-6 * p.m as f64) / w,
        per(t_tr), per(t_fold), per(t_prod),
        total, if ok { "agrees with GMP" } else { "FAILED" }
    );
    ok
}

/// `--primes 3`: the options as for two primes; --plan lists the outer
/// passes and ends in :S, which must equal --local S if that is given.
/// Defaults per size: tiny :7, 10k :11, 50k :13, 100k 4:10; --lwg 64, 64, 256, 64; --lb 8.
pub fn main3(args: &[String]) -> bool {
    let opt = |name: &str| args.iter().position(|a| a == name).map(|i| args[i + 1].clone());
    // The defaults are the best settings of T49's screening (lws 64).
    #[allow(clippy::type_complexity)]
    let (m, d, len_log, b0, dplan, dls, dlwg): (u32, u32, u32, usize, Vec<u32>, u32, usize) = match args[2].as_str() {
        "tiny" => (1500, 29, 7, 4, vec![], 7, 64),
        "10k" => (33178, 33, 11, 1365, vec![], 11, 64),
        "50k" => (166096, 41, 13, 341, vec![], 13, 256),
        "100k" => (333645, 41, 14, 85, vec![4], 10, 64),
        _ => panic!("with --primes 3 the size must be tiny, 10k, 50k or 100k"),
    };
    let (plan, ls) = match opt("--plan") {
        Some(s) => {
            let (outer, mid) = s.split_once(':').expect("plan is outer,outer:S");
            let outer: Vec<u32> =
                if outer.is_empty() { Vec::new() } else { outer.split(',').map(|x| x.parse().unwrap()).collect() };
            (outer, mid.parse::<u32>().unwrap())
        }
        None => match opt("--local").map(|s| s.parse::<u32>().unwrap()) {
            Some(s) if s != dls => (if s < len_log { vec![len_log - s] } else { vec![] }, s),
            _ => (dplan, dls),
        },
    };
    if let Some(s) = opt("--local").map(|s| s.parse::<u32>().unwrap()) {
        assert_eq!(s, ls, "with --local S, --plan must end in :S");
    }
    assert!(opt("--mul").is_none(), "--primes 3 uses Montgomery products only");
    let b = opt("--b").map(|s| s.parse().unwrap()).unwrap_or(b0);
    let lwg = opt("--lwg").map(|s| s.parse().unwrap()).unwrap_or(dlwg);
    let lb = opt("--lb").map(|s| s.parse().unwrap()).unwrap_or(8);
    let p = P3::new(m, d, len_log, b, plan, ls, lwg, lb);
    let lws = opt("--lws").map(|s| s.parse().unwrap());
    println!(
        "three primes: m = {}, D = {}, Q0 = {}, e = {}, K' in {} digits, J2 = {}, length {}, batch {}, outer {:?}, {} stages local in {} threads",
        p.m, p.d, p.q0, p.e, p.nk, p.j2, p.len(), p.b, p.plan, p.ls, p.lwg
    );
    let steps: usize = opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(1000);
    match args[1].as_str() {
        "model" => mode_model(&p, opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(20)),
        "trace" => mode_trace(&p, lws),
        "check" => mode_check(&p, steps, lws),
        "chain" => {
            let (o, ks) = crate::chain::chain_opts(args, "three");
            let mut c = Chain3::new(&p, lws);
            crate::chain::run_chain(&mut c, &ks, &o)
        }
        "time" => {
            let rounds = opt("--rounds").map(|s| s.parse().unwrap()).unwrap_or(3);
            let n_sq = opt("--steps").map(|s| s.parse().unwrap()).unwrap_or(2000);
            let secs = opt("--power-secs").map(|s| s.parse().unwrap()).unwrap_or(12.0);
            mode_time(&p, lws, n_sq, 200, rounds, secs)
        }
        x => panic!("mode {x} is not available with --primes 3"),
    }
}
