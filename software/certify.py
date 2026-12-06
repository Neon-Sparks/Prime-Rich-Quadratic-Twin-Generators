"""Exact single and twin constants of k n^2 - 1 and k n^2 + 1 from class numbers (processor, PARI). Needs cypari.

For an odd prime p not dividing k, rho_P(p) = 1 + chi(p) with chi = chi_{4k}, so the factor of C(P) at p is
(1 - (1 + chi)/p) / (1 - 1/p) = 1 - chi/(p - 1). Writing 1 - chi/(p-1) = [(1 - chi/(p-1)) / (1 - chi/p)] (1 - chi/p)
and using prod_p (1 - chi_{4k}(p)/p) = 1 / L(1, chi_{4k}) (chi_{4k} is 0 at 2 and at p | k):

  C(P) = (1/2 if k odd, else 1) * prod_{odd p | k} p/(p-1) * L(1, chi_{4k})^-1 * prod_{odd p not | k} (1 - chi/(p-1)) / (1 - chi/p)

and C(Q) likewise with chi_{-4k}. The last product converges like sum 1/p^2; primes below 10^7 leave an error below
1e-8. C2 = C(P) C(Q) R with R to 10^8 (kt_math.constants).

L(1, chi_D) for a discriminant D = f^2 D0 (D0 = coredisc(D), the fundamental discriminant):
  L(1, chi_D0) = 2 h log(eps) / sqrt(D0)       (D0 > 0, eps the fundamental unit)
               = 2 pi h / (w sqrt|D0|)         (D0 < 0; w = 6 for D0 = -3, 4 for -4, else 2)
  L(1, chi_D)  = L(1, chi_D0) * prod_{p | f} (1 - chi_D0(p)/p)    (for D = +-4k: f = 1, or f = 2 and the factor at 2)
h and the regulator come from PARI's quadclassunit, which assumes GRH: the values are conditional on GRH.

  python software/certify.py k [k ...]
"""
import math
import sys
import time

import numpy as np
from cypari import pari

import _paths  # noqa: F401
import kt_math

P_MAX = 10 ** 7
R_LIMIT = 10 ** 8
STATUS = "conditional: assumes GRH (class group and regulator from PARI quadclassunit)"


def L1(D):
    """L(1, chi_D) for a discriminant D (positive or negative, not a square) from the class number formula."""
    D = int(D)
    D0 = int(pari.coredisc(D))
    f = math.isqrt(D // D0)
    assert f * f * D0 == D, D
    q = pari.quadclassunit(D0)
    h = int(q[0])
    if D0 > 0:
        reg = float(q[3])
        val = 2 * h * reg / math.sqrt(D0)
    else:
        reg = None
        w = 6 if D0 == -3 else 4 if D0 == -4 else 2
        val = 2 * math.pi * h / (w * math.sqrt(-D0))
    if f > 1:
        for p in [int(x) for x in pari.factor(f)[0]]:
            val *= 1 - int(pari.kronecker(D0, p)) / p
    return {"D": D, "D0": D0, "h": h, "reg_or_None": reg, "L1": val}


def _odd_prime_factors(k):
    return [int(p) for p in pari.factor(k)[0] if int(p) != 2]


def exact(k, R=None):
    """Exact C(P), C(Q) (class numbers, GRH) and C2 = C(P) C(Q) R, R to 10^8 (given, or from kt_math.constants)."""
    k = int(k)
    t0 = time.perf_counter()
    odd = _odd_prime_factors(k)
    pr = kt_math.odd_primes(P_MAX)
    p = pr.astype(np.uint64)
    km = kt_math.big_mod(k, pr)
    q = pr.astype(np.float64)
    two = 0.5 if k % 2 else 1.0
    div = math.prod(pp / (pp - 1) for pp in odd)
    out = {"k": str(k), "digits": len(str(k))}
    for name, D, residue in (("P", 4 * k, km), ("Q", -4 * k, (p - km) % p)):
        chi = kt_math.legendre_vec(residue, p).astype(np.float64)     # chi_{+-4k}(p) for odd p; 0 if p | k
        corr = float(np.sum(np.log1p(-chi / (q - 1)) - np.log1p(-chi / q)))
        r = L1(D)
        out[f"C_{name}"] = two * div / r["L1"] * math.exp(corr)
        out[f"h_{name}"] = r["h"]
        out[f"D0_{name}"] = str(r["D0"])
        out[f"L1_{name}"] = r["L1"]
        if name == "P":
            out["reg_P"] = r["reg_or_None"]
    if R is None:
        R = kt_math.constants(k, R_LIMIT)["R"]
    out["R"] = R
    out["C2"] = out["C_P"] * out["C_Q"] * R
    out["seconds"] = time.perf_counter() - t0
    out["status"] = STATUS
    return out


if __name__ == "__main__":
    pari.allocatemem(2 * 10 ** 9)
    for arg in sys.argv[1:]:
        r = exact(int(arg))
        print(f"k = {r['k']} ({r['digits']} digits): C2 = {r['C2']:.8f}  C(P) = {r['C_P']:.8f} (h = {r['h_P']}, "
              f"regulator {r['reg_P']:.6g})  C(Q) = {r['C_Q']:.8f} (h = {r['h_Q']})  [{r['status']}]", flush=True)
