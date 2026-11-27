#!/usr/bin/env python3
"""
Candidate Law 3: Exact L^2-Approximation Positivity Law, Weighted/Bilinear Proxies,
and Liouville-Goldbach Multiplicative Rigidity Probe
===================================================================================

Comprehensive computational and analytical verification suite covering:

  Part 0: Exact Arithmetic Precomputation & Palindromic Positivity Identity
          M_A(N) - E_A(N) = R_w(N) - 2 ||(w*Lambda - A)_+||_2^2  (verified to <1e-11).

  Part 1a: Selberg truncated Lambda_R and smoothed Goldston-Yildirim Lambda_{R,P}
           for R = N^theta (theta in {1/4, 1/3, 1/2, 2/3, 0.9, 0.99}) across
           N in {1000, 10000, 50000, 100000}, plus exact critical threshold
           theta_crit(N) where rho(Lambda_R; N) crosses below 1.0.

  Part 1b: Non-negative weighted versions w(n) >= 0:
           - 1D weights: z-rough indicator 1_{P^-(n)>z}, Selberg lambda^2,
             Maynard-Tao 1D optimized polynomial lambda^2.
           - 2D palindromic pair-coupled weights: 2D z-rough indicator
             1_{P^-(n)>z} 1_{P^-(N-n)>z} and 2D Maynard-Tao simplex/product
             sieve weights (with high-precision exact eigenfunction M_2 = 1.385933276).

  Part 1c: Vaughan / Bilinear semiprime-subtraction proxies:
           - Model C1: Chen/Buchstab z-rough (z = N^{1/3}) minus semiprimes p1 <= N^beta.
           - Model C2: Selberg 2*Lambda_{N^{1/2}} minus exact semiprimes p1 <= N^beta.
           - Model C3: Exact Vaughan identity (U = V = N^{1/3} and N^{1/4}) Type I
                       minus partial Type II (min(a,b) <= N^beta).
           Exact phase-transition exponent beta_crit(N) via bisection.

  Part 1d: Exact Fourier / Major-Arc / Ramanujan / Dirichlet-Character projections:
           - Zero-padded FFT major-arc projection (exact Track B equivalence),
           - Truncated [1, N-1] major-arc projection,
           - Truncated Ramanujan expansion A_Q^{Ram}(n),
           - Primitive-root Dirichlet character projections for N = 2p.

  Part 1e: Asymmetric proxies (A_1 != A_2) and Holder (L^p / L^q) generalizations:
           - Asymmetric L^2/L^2 pairs including (0, Lambda_R) and theta_1 + theta_2 = 1,
           - Symmetric Holder L^p/L^q optimality of p = q = 2,
           - Asymmetric + Holder minimax (L^1/L^inf) tautological boundary rho = 1.0.

  Part 2: Multiplicative-Rigidity / Counterexample Contradiction Probe:
          - Liouville-Goldbach counterexample rigidity (Parseval saturation,
            shifted autocorrelation, dilation periodicity, divisor self-similarity,
            rank-1 bilinear matrix M_{x,y} = lambda(N - xy)).
          - Binary Goldbach counterexample surgery (half-deletion, symmetric deletion,
            Selberg parity twist 1 + lambda(N-p)) vs real primes and maximally
            Goldbach-poor numbers in [99000, 100000].

Memory footprint: < 150 MB peak RAM.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from numpy.polynomial.legendre import leggauss, legval

# High-precision constants
C2_TWIN = 0.6601618158468695739278121100145557784326
EULER_GAMMA = 0.5772156649015328606065120900824024310422
N_GRID = [1000, 10000, 50000, 100000]
N_MAX_SIEVE = 100200


# =============================================================================
# PART 0: Fast Arithmetic Sieves and Core Positivity Metrics
# =============================================================================

class ArithmeticTables:
    """Precomputed arithmetic tables up to limit (RAM < 20 MB)."""

    def __init__(self, limit: int = N_MAX_SIEVE):
        self.limit = limit
        spf = np.arange(limit + 1, dtype=np.int32)
        for i in range(2, int(limit ** 0.5) + 1):
            if spf[i] == i:
                spf[i * i : limit + 1 : i] = np.minimum(spf[i * i : limit + 1 : i], i)
        self.spf = spf

        mu = np.zeros(limit + 1, dtype=np.int8)
        omega_big = np.zeros(limit + 1, dtype=np.int8)
        liouville = np.zeros(limit + 1, dtype=np.int8)
        phi = np.arange(limit + 1, dtype=np.int32)
        mu[1] = 1
        liouville[1] = 1

        for n in range(2, limit + 1):
            p = int(spf[n])
            m = n // p
            omega_big[n] = omega_big[m] + 1
            liouville[n] = -liouville[m]
            if m % p == 0:
                mu[n] = 0
                phi[n] = phi[m] * p
            else:
                mu[n] = -mu[m]
                phi[n] = phi[m] * (p - 1)

        self.mu = mu
        self.omega_big = omega_big
        self.liouville = liouville
        self.phi = phi

        is_prime = np.zeros(limit + 1, dtype=bool)
        is_prime[2:] = spf[2:] == np.arange(2, limit + 1, dtype=np.int32)
        self.is_prime = is_prime
        self.primes = np.nonzero(is_prime)[0].astype(np.int32)

        lam = np.zeros(limit + 1, dtype=np.float64)
        for p in self.primes:
            lp = math.log(int(p))
            pk = int(p)
            while pk <= limit:
                lam[pk] = lp
                pk *= int(p)
        self.lam = lam
        self.log_n = np.zeros(limit + 1, dtype=np.float64)
        self.log_n[1:] = np.log(np.arange(1, limit + 1, dtype=np.float64))

    def singular_series(self, N: int) -> float:
        """Exact Hardy-Littlewood singular series S(N) for even N."""
        if N % 2 == 1:
            return 0.0
        s = 2.0 * C2_TWIN
        m = N
        while m % 2 == 0:
            m //= 2
        while m > 1:
            p = int(self.spf[m])
            s *= (p - 1.0) / (p - 2.0)
            while m % p == 0:
                m //= p
        return s

    def goldbach_baseline(self, N: int, w: np.ndarray | None = None) -> Dict[str, float]:
        """Exact R_w(N), prime-only R_{w,prime}(N), prime-power residual PP_w(N), norms."""
        lam = self.lam[1:N]
        isp = self.is_prime[1:N]
        if w is None:
            f = lam
            fp = lam * isp
        else:
            f = w * lam
            fp = w * lam * isp
        R_w = float(np.dot(f, f[::-1]))
        R_prime = float(np.dot(fp, fp[::-1]))
        PP_w = R_w - R_prime
        f_l2_sq = float(np.dot(f, f))
        f_plus = 0.5 * (f + f[::-1])
        f_minus = 0.5 * (f - f[::-1])
        return {
            "N": N,
            "S_N": self.singular_series(N),
            "HL_N": self.singular_series(N) * N,
            "R_w": R_w,
            "R_prime": R_prime,
            "PP_w": PP_w,
            "f_l2_sq": f_l2_sq,
            "f_plus_l2_sq": float(np.dot(f_plus, f_plus)),
            "f_minus_l2_sq": float(np.dot(f_minus, f_minus)),
        }


def eval_positivity(
    f: np.ndarray,
    A: np.ndarray,
    PP_w: float,
) -> Dict[str, float]:
    """
    Evaluate exact L^2-Approximation Positivity Law metrics for f(n) = w(n)Lambda(n)
    and real proxy A(n) on n = 1..N-1.
    Verifies the Exact Palindromic Identity: M_A - E_A = R_w - 2 ||(f - A)_+||_2^2.
    """
    revA = A[::-1]
    revf = f[::-1]
    R_w = float(np.dot(f, revf))
    cross = float(np.dot(f, revA))
    self_conv = float(np.dot(A, revA))
    M_A = 2.0 * cross - self_conv
    delta = f - A
    E_A = float(np.dot(delta, delta))
    resid_conv = float(np.dot(delta, delta[::-1]))

    # Exact Palindromic Identity cross-check
    delta_plus = 0.5 * (delta + delta[::-1])
    delta_minus = 0.5 * (delta - delta[::-1])
    palin_rhs = R_w - 2.0 * float(np.dot(delta_plus, delta_plus))
    identity_err = abs((M_A - E_A) - palin_rhs) / max(1.0, abs(M_A) + abs(E_A))

    rho = E_A / M_A if M_A > 0.0 else float("inf")
    M_adj = M_A - PP_w
    rho_cert = E_A / M_adj if M_adj > 0.0 else float("inf")
    return {
        "M_A": M_A,
        "E_A": E_A,
        "cross": cross,
        "self_conv": self_conv,
        "resid_conv": resid_conv,
        "rho": rho,
        "rho_cert": rho_cert,
        "delta_plus_sq": float(np.dot(delta_plus, delta_plus)),
        "delta_minus_sq": float(np.dot(delta_minus, delta_minus)),
        "palin_identity_rel_err": identity_err,
        "proves_goldbach": bool(M_adj > 0.0 and E_A < M_adj),
    }


def optimal_scalar_for_proxy(f: np.ndarray, A: np.ndarray, PP_w: float) -> Tuple[float, Dict[str, float]]:
    """
    Find optimal scalar c > 0 minimizing rho(c*A; N) = E_{cA} / M_{cA}.
    Note: E_{cA} = a0 - 2*a1*c + a2*c^2, M_{cA} = 2*b1*c - b2*c^2.
    Also computes the canonical c_M = b1 / b2 maximizing M_{cA} and c_E = a1 / a2 minimizing E_{cA}.
    """
    a0 = float(np.dot(f, f))
    a1 = float(np.dot(f, A))
    a2 = float(np.dot(A, A))
    revA = A[::-1]
    b1 = float(np.dot(f, revA))
    b2 = float(np.dot(A, revA))

    # Derivative of (a0 - 2*a1*c + a2*c^2) / (2*b1*c - b2*c^2) = 0 gives quadratic:
    # (a1*b2 - a2*b1)*c^2 + (a0*b2)*c - a0*b1 = 0  (wait: check signs!)
    # N(c) = a0 - 2*a1*c + a2*c^2, N'(c) = -2*a1 + 2*a2*c
    # D(c) = 2*b1*c - b2*c^2,       D'(c) = 2*b1 - 2*b2*c
    # N' D - N D' = 2 [ (-a1 + a2 c)(2 b1 c - b2 c^2) - (a0 - 2 a1 c + a2 c^2)(b1 - b2 c) ]
    #   c^3 coeff: -a2 b2 + a2 b2 = 0 (exact cancellation!)
    #   c^2 coeff: (2 a2 b1 + a1 b2) - (a2 b1 + 2 a1 b2) = a2 b1 - a1 b2
    #   c^1 coeff: (-2 a1 b1) - (-a0 b2 - 2 a1 b1) = +a0 b2
    #   c^0 coeff: -a0 b1
    # Wait: if b1 <= 0 or b2 <= 0, fall back to c_E = a1 / a2
    candidates = [1.0]
    if a2 > 0 and a1 > 0:
        candidates.append(a1 / a2)
    if b2 > 0 and b1 > 0:
        candidates.append(b1 / b2)
        qa = a2 * b1 - a1 * b2
        qb = a0 * b2
        qc = -a0 * b1
        if abs(qa) < 1e-12 * max(1.0, abs(qb)):
            if qb != 0:
                c_root = -qc / qb
                if 0 < c_root < 2 * b1 / b2:
                    candidates.append(c_root)
        else:
            disc = qb * qb - 4.0 * qa * qc
            if disc >= 0:
                sdisc = math.sqrt(disc)
                for c_root in [(-qb + sdisc) / (2.0 * qa), (-qb - sdisc) / (2.0 * qa)]:
                    if 0 < c_root < 2 * b1 / b2:
                        candidates.append(c_root)

    best_c = 1.0
    best_res = eval_positivity(f, A, PP_w)
    for c in candidates:
        if c <= 0 or not math.isfinite(c):
            continue
        res = eval_positivity(f, c * A, PP_w)
        if res["rho"] < best_res["rho"]:
            best_c = c
            best_res = res
    return best_c, best_res


# =============================================================================
# PART 1A: Selberg Truncated Lambda_R and Smoothed Goldston-Yildirim Lambda_{R,P}
# =============================================================================

def build_selberg_gy(tbl: ArithmeticTables, N: int, R: int, poly_name: str) -> np.ndarray:
    """
    Compute Lambda_{R, P}(n) = (log R) * sum_{d|n, d<=R} mu(d) P(log(R/d)/log R)
    for 1 <= n <= N-1.
    """
    R = max(2, min(R, N - 1))
    logR = math.log(R)
    A = np.zeros(N, dtype=np.float64)
    ds = np.arange(1, R + 1, dtype=np.int32)
    nz = tbl.mu[1 : R + 1] != 0
    ds = ds[nz]
    mus = tbl.mu[ds].astype(np.float64)
    x = (logR - tbl.log_n[ds]) / logR  # in [0, 1]

    if poly_name == "selberg_x":
        P = x
    elif poly_name == "gy_x2_norm":
        # P(x) = 0.5 * x^2  => P'(1) = 1
        P = 0.5 * x * x
    elif poly_name == "gy_x2_raw":
        # P(x) = x^2 => P'(1) = 2 (notice 2*P'(1) - P'(1)^2 = 0!)
        P = x * x
    elif poly_name == "gy_x3_norm":
        # P(x) = (1/3) * x^3 => P'(1) = 1
        P = (1.0 / 3.0) * (x ** 3)
    elif poly_name == "gy_mix_norm":
        # P(x) = (2/3) * (x + 0.5 x^2) => P'(1) = 4/3? No: P(x) = (2/3)*x + (1/6)*x^2 => P'(1) = 2/3 + 1/3 = 1
        P = (2.0 / 3.0) * x + (1.0 / 6.0) * x * x
    elif poly_name == "gy_concave":
        # P(x) = 1.5*x - 0.25*x^2 => P'(1) = 1.0, P'(0) = 1.5
        P = 1.5 * x - 0.25 * x * x
    else:
        raise ValueError(f"Unknown polynomial {poly_name}")

    weights = mus * (logR * P)
    for d, wval in zip(ds, weights):
        A[d::d] += wval
    return A[1:N]


def run_part_1a(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 1a] Selberg Lambda_R and Smoothed Goldston-Yildirim Lambda_{R,P}...")
    thetas = [0.25, 1.0 / 3.0, 0.50, 2.0 / 3.0, 0.90, 0.99]
    polys = [
        ("selberg_x", "P(x)=x", 1.0, 1.0),
        ("gy_mix_norm", "P(x)=2/3 x + 1/6 x^2", 1.0, 1.0 + 1.0 / 27.0),
        ("gy_concave", "P(x)=1.5x - 0.25x^2", 1.0, 1.0 + 1.0 / 12.0),
        ("gy_x2_norm", "P(x)=0.5 x^2", 1.0, 4.0 / 3.0),
        ("gy_x3_norm", "P(x)=(1/3) x^3", 1.0, 9.0 / 5.0),
    ]
    results = {"selberg_sweep": {}, "gy_comparison": {}, "theta_crit": {}}

    for N in N_GRID:
        base = tbl.goldbach_baseline(N)
        f = tbl.lam[1:N]
        PP = base["PP_w"]
        logN = math.log(N)
        S_N = base["S_N"]

        sweep_rows = []
        for th in thetas:
            R = max(2, min(N - 1, int(round(N ** th))))
            A = build_selberg_gy(tbl, N, R, "selberg_x")
            m = eval_positivity(f, A, PP)
            c_opt, m_opt = optimal_scalar_for_proxy(f, A, PP)
            sweep_rows.append({
                "theta": round(th, 6),
                "R": R,
                "theta_eff": math.log(R) / logN,
                "M_A": m["M_A"],
                "E_A": m["E_A"],
                "E_over_NlogN": m["E_A"] / (N * logN),
                "rho": m["rho"],
                "rho_cert": m["rho_cert"],
                "rho_opt_scalar": m_opt["rho"],
                "c_opt": c_opt,
                "asymptotic_pred": (1.0 - th) * logN / S_N,
                "palin_err": m["palin_identity_rel_err"],
                "proves_goldbach": m["proves_goldbach"],
            })
        results["selberg_sweep"][str(N)] = sweep_rows

        # GY comparison at theta = 1/3 and theta = 1/2
        gy_rows = []
        for th in [1.0 / 3.0, 0.50]:
            R = max(2, int(round(N ** th)))
            for pname, plabel, pprime1, int_pprime2 in polys:
                A = build_selberg_gy(tbl, N, R, pname)
                m = eval_positivity(f, A, PP)
                c_opt, m_opt = optimal_scalar_for_proxy(f, A, PP)
                # Theoretical variational numerator factor: 1 - theta + theta * int(P' - 1)^2
                # Since P'(1)=1 here, int(P'-1)^2 = int(P'^2) - 2*P(1) + 1
                gy_rows.append({
                    "theta": round(th, 4),
                    "R": R,
                    "poly": pname,
                    "label": plabel,
                    "M_A": m["M_A"],
                    "E_A": m["E_A"],
                    "rho": m["rho"],
                    "rho_opt_scalar": m_opt["rho"],
                    "c_opt": c_opt,
                    "int_pprime_sq": int_pprime2,
                })
        results["gy_comparison"][str(N)] = gy_rows

        # Bisection for exact theta_crit(N) where rho(Lambda_R; N) crosses 1.0
        lo, hi = 2, N - 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            A_mid = build_selberg_gy(tbl, N, mid, "selberg_x")
            m_mid = eval_positivity(f, A_mid, PP)
            if m_mid["rho"] < 1.0:
                hi = mid
            else:
                lo = mid
        A_lo = build_selberg_gy(tbl, N, lo, "selberg_x")
        A_hi = build_selberg_gy(tbl, N, hi, "selberg_x")
        m_lo = eval_positivity(f, A_lo, PP)
        m_hi = eval_positivity(f, A_hi, PP)
        th_lo = math.log(lo) / logN
        th_hi = math.log(hi) / logN
        # Linear interpolation in log R
        frac = (m_lo["rho"] - 1.0) / max(1e-12, m_lo["rho"] - m_hi["rho"])
        th_crit = th_lo + frac * (th_hi - th_lo)
        R_crit = math.exp(th_crit * logN)
        results["theta_crit"][str(N)] = {
            "R_lo": lo,
            "rho_lo": m_lo["rho"],
            "R_hi": hi,
            "rho_hi": m_hi["rho"],
            "R_crit": R_crit,
            "N_over_R_crit": N / R_crit,
            "theta_crit": th_crit,
            "one_minus_theta_crit_times_logN": (1.0 - th_crit) * logN,
            "S_N": S_N,
            "inferred_C_Sel": (1.0 - th_crit) * logN - S_N,
        }
        print(
            f"  N={N:6d}: rho(1/4)={sweep_rows[0]['rho']:.3f}, "
            f"rho(1/3)={sweep_rows[1]['rho']:.3f}, rho(1/2)={sweep_rows[2]['rho']:.3f}, "
            f"rho(2/3)={sweep_rows[3]['rho']:.3f}, rho(0.9)={sweep_rows[4]['rho']:.4f}, "
            f"theta_crit={th_crit:.5f} (R_crit={R_crit:.1f}, N/R={N/R_crit:.2f})"
        )
    return results


# =============================================================================
# PART 1B: Non-Negative Weights w(n) >= 0 (1D and 2D Maynard-Tao / Rough / Selberg)
# =============================================================================

def solve_maynard_tao_2d_eigenfunction(deg: int = 16, Q: int = 64) -> Dict:
    """
    Compute exact M_2 = sup_g 2*J_2(g)/I_2(g) on the 2-simplex {t1 + t2 <= 1}
    using orthonormal shifted Legendre basis for (Th)(t) = (1-t)h(t) + int_0^{1-t} h(s) ds.
    Returns M_2 and polynomial coefficients for F(t1, t2) = int_{t1}^{1-t2} int_{t2}^{1-u1} (h(u1)+h(u2)) du2 du1.
    """
    n = deg + 1
    x, w = leggauss(Q)
    t = 0.5 * (x + 1.0)
    wt = 0.5 * w
    V = np.array([legval(x, [0] * k + [1]) * math.sqrt(2 * k + 1) for k in range(n)])
    T1 = (V * (wt * (1.0 - t))) @ V.T
    T2 = np.zeros((n, n))
    for q in range(Q):
        u = 1.0 - t[q]
        s = 0.5 * u * (x + 1.0)
        ws = 0.5 * u * w
        Vs = np.array([legval(2.0 * s - 1.0, [0] * k + [1]) * math.sqrt(2 * k + 1) for k in range(n)])
        T2 += wt[q] * np.outer(V[:, q], Vs @ ws)
    T = 0.5 * (T1 + T2 + (T1 + T2).T)
    vals, vecs = np.linalg.eigh(T)
    M2 = float(vals[-1])
    c_leg = vecs[:, -1]
    # Make h(0) > 0
    h0 = sum(c_leg[k] * ((-1) ** k) * math.sqrt(2 * k + 1) for k in range(n))
    if h0 < 0:
        c_leg = -c_leg

    # Precompute 1D antiderivatives of h(t) on a fine grid for fast F(t1, t2) evaluation:
    # g(u1, u2) = h(u1) + h(u2) on u1 + u2 <= 1.
    # Let H1(x) = int_0^x h(u) du, H2(x) = int_0^x H1(u) du, H_lin(x) = int_0^x (1 - u) h(u) du.
    # For t1 + t2 <= 1:
    #   F(t1, t2) = int_{t1}^{1-t2} [ int_{t2}^{1-u1} (h(u1) + h(u2)) du2 ] du1
    #             = int_{t1}^{1-t2} [ h(u1)*(1 - u1 - t2) + H1(1 - u1) - H1(t2) ] du1
    # Let A(x) = int_0^x (1 - u) h(u) du, B(x) = int_0^x h(u) du = H1(x), C(x) = int_0^x H1(u) du = H2(x).
    # Then:
    #   int_{t1}^{1-t2} h(u1)*(1 - u1 - t2) du1 = [A(1 - t2) - A(t1)] - t2 * [B(1 - t2) - B(t1)]
    #   int_{t1}^{1-t2} H1(1 - u1) du1 = int_{t2}^{1-t1} H1(v) dv = C(1 - t1) - C(t2)
    #   int_{t1}^{1-t2} (-H1(t2)) du1 = -(1 - t1 - t2) * B(t2)
    # Notice symmetry in (t1, t2)! Check:
    #   F(t1, t2) = A(1 - t2) - A(t1) - t2*B(1 - t2) + t2*B(t1) + C(1 - t1) - C(t2) - (1 - t1 - t2)*B(t2)
    # Wait: verify int_0^x (1-u)h(u) du = (1-x)H1(x) + H2(x) by integration by parts!
    #   d/dx [(1-x)B(x) + C(x)] = -B(x) + (1-x)h(x) + B(x) = (1-x)h(x)  EXACT!
    # Plug A(x) = (1 - x)B(x) + C(x) into F(t1, t2):
    #   A(1 - t2) - t2*B(1 - t2) = t2*B(1 - t2) + C(1 - t2) - t2*B(1 - t2) = C(1 - t2)!!
    #   -A(t1) + t2*B(t1) = -(1 - t1)B(t1) - C(t1) + t2*B(t1) = -(1 - t1 - t2)B(t1) - C(t1)!!
    # THEREFORE (EXACT SYMMETRIC CLOSED FORM!):
    #   F(t1, t2) = C(1 - t1) + C(1 - t2) - C(t1) - C(t2) - (1 - t1 - t2)*(B(t1) + B(t2))!!
    # Wait: check F on boundary t1 + t2 = 1:
    #   C(t2) + C(t1) - C(t1) - C(t2) - 0 = 0!! EXACT!!
    # Check F(0, 0) = 2*C(1)!!
    # Check d/dt1 d/dt2 F(t1, t2) = B'(t1) + B'(t2) = h(t1) + h(t2)!! EXACT!!
    G = 4000
    grid = np.linspace(0.0, 1.0, G + 1)
    # Evaluate h on midpoint/grid
    def eval_h(u_arr: np.ndarray) -> np.ndarray:
        z = 2.0 * u_arr - 1.0
        res = np.zeros_like(u_arr, dtype=np.float64)
        for k in range(n):
            res += c_leg[k] * math.sqrt(2 * k + 1) * legval(z, [0] * k + [1])
        return res

    # High-precision cumulative integrals via Simpson/Gauss on subintervals
    B_grid = np.zeros(G + 1, dtype=np.float64)
    C_grid = np.zeros(G + 1, dtype=np.float64)
    # Use 4-point Gauss-Legendre per subinterval -> 1e-14 accuracy!
    gx, gw = leggauss(4)
    du = 1.0 / G
    for i in range(G):
        u0 = i * du
        pts = u0 + 0.5 * du * (gx + 1.0)
        wts = 0.5 * du * gw
        hpts = eval_h(pts)
        B_grid[i + 1] = B_grid[i] + float(np.dot(hpts, wts))
    # Integrate B_grid to get C_grid using exact trapezoidal + cubic correction (or Gauss on B)
    # Better: compute C directly using double integral int_0^x (x - u) h(u) du = x B(x) - int_0^x u h(u) du!
    D_grid = np.zeros(G + 1, dtype=np.float64)
    for i in range(G):
        u0 = i * du
        pts = u0 + 0.5 * du * (gx + 1.0)
        wts = 0.5 * du * gw
        hpts = eval_h(pts)
        D_grid[i + 1] = D_grid[i] + float(np.dot(pts * hpts, wts))
    C_grid = grid * B_grid - D_grid

    F00 = 2.0 * C_grid[-1]
    # Normalize so F(0, 0) = 1.0
    B_grid /= F00
    C_grid /= F00

    return {
        "M2": M2,
        "grid": grid,
        "B": B_grid,
        "C": C_grid,
    }


def eval_F_mt(mt_data: Dict, t1: float, t2: float) -> float:
    """Evaluate normalized optimal Maynard-Tao 2D sieve function F*(t1, t2) on t1+t2 <= 1."""
    s = 1.0 - t1 - t2
    if s <= 0.0:
        return 0.0
    B = mt_data["B"]
    C = mt_data["C"]
    G = len(B) - 1

    def interp1(arr: np.ndarray, x: float) -> float:
        pos = x * G
        i = int(pos)
        if i >= G:
            return float(arr[G])
        frac = pos - i
        return float(arr[i] + frac * (arr[i + 1] - arr[i]))

    b1 = interp1(B, t1)
    b2 = interp1(B, t2)
    c1 = interp1(C, t1)
    c2 = interp1(C, t2)
    c1m = interp1(C, 1.0 - t1)
    c2m = interp1(C, 1.0 - t2)
    return c1m + c2m - c1 - c2 - s * (b1 + b2)


def build_maynard_tao_2d_weight(
    tbl: ArithmeticTables,
    N: int,
    R_tot: int,
    mode: str,
    mt_data: Dict | None = None,
) -> np.ndarray:
    """
    Build palindromic 2-variable sieve weight:
      v(n) = sum_{d1 | n, d2 | (N-n), d1*d2 <= R_tot} mu(d1)*mu(d2)*F(log d1/log R, log d2/log R)
    for n = 1..N-1, using CRT arithmetic-progression slicing in NumPy.
    Modes:
      - 'gpy_simplex': F(t1, t2) = (1 - t1 - t2)^2  (g = const, M_2 = 4/3)
      - 'mt_opt':      F*(t1, t2) optimal Maynard-Tao eigenfunction (M_2 = 1.385933276)
    """
    R_tot = max(2, R_tot)
    logR = math.log(R_tot)
    v = np.zeros(N, dtype=np.float64)

    # Precollect squarefree d <= R_tot
    sqf_d = [d for d in range(1, R_tot + 1) if tbl.mu[d] != 0]
    mu_arr = tbl.mu
    log_arr = tbl.log_n

    # Exploit symmetry (d1, d2) <-> (d2, d1): compute on n=1..N-1
    for d1 in sqf_d:
        mu1 = int(mu_arr[d1])
        t1 = float(log_arr[d1]) / logR
        max_d2 = R_tot // d1
        for d2 in sqf_d:
            if d2 > max_d2:
                break
            g = math.gcd(d1, d2)
            if N % g != 0:
                continue
            t2 = float(log_arr[d2]) / logR
            if t1 + t2 >= 1.0:
                continue
            if mode == "gpy_simplex":
                Fval = (1.0 - t1 - t2) ** 2
            elif mode == "mt_opt":
                Fval = eval_F_mt(mt_data, t1, t2)
            else:
                raise ValueError(mode)
            coeff = mu1 * int(mu_arr[d2]) * Fval
            if coeff == 0.0:
                continue
            # Solve n = 0 mod d1, n = N mod d2
            # Write n = d1 * k; need d1 * k = N mod d2 <=> (d1/g) * k = (N/g) mod (d2/g)
            d1_g = d1 // g
            d2_g = d2 // g
            lcm = d1 * d2_g
            if d2_g == 1:
                n0 = 0
            else:
                k0 = ((N // g) * pow(d1_g, -1, d2_g)) % d2_g
                n0 = d1 * k0
            if n0 == 0:
                n0 = lcm
            if n0 < N:
                v[n0:N:lcm] += coeff
    return v[1:N]


def buchstab_w(u: float) -> float:
    """High-accuracy Buchstab function w(u) on [1, 10] via exact delay ODE."""
    if u < 1.0:
        return 0.0
    if u <= 2.0:
        return 1.0 / u
    if u <= 3.0:
        return (1.0 + math.log(u - 1.0)) / u
    # Fine grid integration from 2 to u
    steps_per = 1000
    n_max = int(math.ceil(u)) * steps_per
    grid = np.linspace(1.0, math.ceil(u), n_max - steps_per + 1)
    # Index i corresponds to x = 1.0 + i / steps_per
    w_vals = np.zeros(len(grid), dtype=np.float64)
    uw_vals = np.zeros(len(grid), dtype=np.float64)
    for i, x in enumerate(grid):
        if x <= 2.0 + 1e-12:
            uw_vals[i] = 1.0
            w_vals[i] = 1.0 / x
        else:
            # Trapezoidal step: uw[i] = uw[i-1] + 0.5*(w(x-1) + w(x-1-dx))*dx
            # Note x - 1 is at index i - steps_per
            dx = 1.0 / steps_per
            uw_vals[i] = uw_vals[i - 1] + 0.5 * (w_vals[i - steps_per] + w_vals[i - 1 - steps_per]) * dx
            w_vals[i] = uw_vals[i] / x
    return float(np.interp(u, grid, w_vals))


def run_part_1b(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 1b] Non-Negative Weighted Versions w(n) >= 0 (1D and 2D)...")
    mt_data = solve_maynard_tao_2d_eigenfunction(deg=16, Q=64)
    M2_opt = mt_data["M2"]
    print(f"  Exact Maynard-Tao k=2 eigenvalue M_2 = {M2_opt:.12f} (GPY constant g=1: 4/3 = {4/3:.12f})")

    results = {
        "M2_exact": M2_opt,
        "1d_rough": {},
        "1d_selberg_sq": {},
        "1d_mt_poly_sq": {},
        "2d_rough": {},
        "2d_maynard_tao": {},
    }

    for N in N_GRID:
        lam = tbl.lam[1:N]
        isp = tbl.is_prime[1:N]
        spf = tbl.spf[1:N]
        logN = math.log(N)
        S_N = tbl.singular_series(N)

        # (b1) 1D z-rough indicator w(n) = 1_{P^-(n) > N^alpha}
        rows_1d_rough = []
        for alpha in [0.10, 0.20, 0.25, 1.0 / 3.0, 0.40, 0.45, 0.49]:
            z = int(N ** alpha)
            w = (spf > z).astype(np.float64)
            w[0] = 0.0  # exclude n = 1
            base_w = tbl.goldbach_baseline(N, w)
            f_w = w * lam
            c_opt, m_opt = optimal_scalar_for_proxy(f_w, w, base_w["PP_w"])
            # Also test A = c * w * log(n)
            A_log = w * tbl.log_n[1:N]
            c_log, m_log = optimal_scalar_for_proxy(f_w, A_log, base_w["PP_w"])
            bu = buchstab_w(1.0 / alpha)
            asymp = (1.0 - alpha / bu) * logN / S_N if bu > 0 else float("inf")
            rows_1d_rough.append({
                "alpha": round(alpha, 4),
                "z": z,
                "R_w": base_w["R_w"],
                "rho_cw": m_opt["rho"],
                "rho_cert_cw": m_opt["rho_cert"],
                "c_opt": c_opt,
                "rho_wlog": m_log["rho"],
                "asymp_pred": asymp,
                "palin_err": m_opt["palin_identity_rel_err"],
            })
        results["1d_rough"][str(N)] = rows_1d_rough

        # (b2) 1D Selberg lambda^2 weight w(n) = (Lambda_R(n)/log R)^2 >= 0
        rows_1d_sel = []
        for th in [0.25, 1.0 / 3.0, 0.50]:
            R = max(2, int(round(N ** th)))
            nu = build_selberg_gy(tbl, N, R, "selberg_x") / math.log(R)
            w = nu * nu  # strictly >= 0, equals 1 on primes p > R
            base_w = tbl.goldbach_baseline(N, w)
            f_w = w * lam
            c_opt, m_opt = optimal_scalar_for_proxy(f_w, w, base_w["PP_w"])
            # Also test weighting Lambda_R by w: A = w * Lambda_R
            A_wLR = w * (nu * math.log(R))
            c_wLR, m_wLR = optimal_scalar_for_proxy(f_w, A_wLR, base_w["PP_w"])
            rows_1d_sel.append({
                "theta": round(th, 4),
                "R": R,
                "R_w": base_w["R_w"],
                "w_l2_sq": float(np.dot(w, w)),
                "f_w_l2_sq": base_w["f_l2_sq"],
                "rho_cw": m_opt["rho"],
                "rho_cert_cw": m_opt["rho_cert"],
                "c_opt": c_opt,
                "rho_wLR": m_wLR["rho"],
            })
        results["1d_selberg_sq"][str(N)] = rows_1d_sel

        # (b3) 1D Maynard-Tao polynomial lambda^2 weight P(x) = (1-a)x + a*x^2 (P(0)=0, P(1)=1)
        rows_1d_mt = []
        R = max(2, int(round(N ** (1.0 / 3.0))))
        logR = math.log(R)
        nu_x = build_selberg_gy(tbl, N, R, "selberg_x") / logR
        nu_x2 = build_selberg_gy(tbl, N, R, "gy_x2_raw") / logR
        for a_coeff in [-0.5, 0.0, 0.25, 0.5, 0.75, 1.0]:
            nu_p = (1.0 - a_coeff) * nu_x + a_coeff * nu_x2
            w = nu_p * nu_p
            base_w = tbl.goldbach_baseline(N, w)
            f_w = w * lam
            c_opt, m_opt = optimal_scalar_for_proxy(f_w, w, base_w["PP_w"])
            rows_1d_mt.append({
                "theta": round(1.0 / 3.0, 4),
                "a_coeff": a_coeff,
                "rho_cw": m_opt["rho"],
                "c_opt": c_opt,
                "w4_over_N_div_logR": float(np.dot(w, w)) * logR / N,
            })
        results["1d_mt_poly_sq"][str(N)] = rows_1d_mt

        # (b4) 2D palindromic z-rough weight w(n) = 1_{P^-(n) > z} * 1_{P^-(N-n) > z} >= 0
        rows_2d_rough = []
        for alpha in [0.10, 0.20, 0.25, 0.2813, 1.0 / 3.0, 0.40]:
            z = int(N ** alpha)
            r1 = (spf > z).astype(np.float64)
            r1[0] = 0.0
            w = r1 * r1[::-1]  # palindromic, strictly in {0, 1}
            base_w = tbl.goldbach_baseline(N, w)
            f_w = w * lam
            c_opt, m_opt = optimal_scalar_for_proxy(f_w, w, base_w["PP_w"])
            # Exact Buchstab prediction: w(1/alpha)/alpha - 1
            bu = buchstab_w(1.0 / alpha)
            asymp = bu / alpha - 1.0
            # At alpha = 1/3 also compute P_{1,1}, P_{1,2}, P_{2,2}
            extra = {}
            if abs(alpha - 1.0 / 3.0) < 1e-3:
                ob = tbl.omega_big[1:N]
                p11 = int(np.sum((w > 0.5) & (ob == 1) & (ob[::-1] == 1)))
                p12 = int(np.sum((w > 0.5) & (ob == 1) & (ob[::-1] == 2)))
                p22 = int(np.sum((w > 0.5) & (ob == 2) & (ob[::-1] == 2)))
                extra = {
                    "P_11": p11,
                    "P_12": p12,
                    "P_22": p22,
                    "chen_ratio_pred": (p12 + p22) / max(1, p11 + p12),
                }
            rows_2d_rough.append({
                "alpha": round(alpha, 4),
                "z": z,
                "R_w": base_w["R_w"],
                "M_A": m_opt["M_A"],
                "E_A": m_opt["E_A"],
                "rho": m_opt["rho"],
                "rho_cert": m_opt["rho_cert"],
                "asymp_pred": asymp,
                "proves_goldbach_if_evaluated": m_opt["proves_goldbach"],
                **extra,
            })
        results["2d_rough"][str(N)] = rows_2d_rough

        # (b5) 2D Maynard-Tao / Selberg Palindromic Sieve Weights
        # Test:
        #   - Product weight v_prod(n) = nu_R(n) * nu_R(N-n) with R = N^theta (total R_tot = N^{2*theta})
        #   - GPY simplex weight (d1*d2 <= N^Theta, F=(1-t1-t2)^2, M_2 = 4/3)
        #   - Optimal Maynard-Tao simplex weight (d1*d2 <= N^Theta, F*, M_2 = 1.385933)
        # For each weight v (palindromic => v(n)v(N-n) = v(n)^2 >= 0!), test BOTH:
        #   (i) w = v (real palindromic, computable 2nd moments; R_w = sum v^2 Lambda Lambda >= 0!)
        #   (ii) w = |v| (strictly non-negative, identical f^2 and R_w!)
        #   (iii) w = v^2 (strictly non-negative Selberg lambda^2, uses 4th moments!)
        rows_2d_mt = []
        # Product weights at theta_each in {1/8, 1/6, 1/4} => Theta_tot = 2*theta_each in {1/4, 1/3, 1/2}
        for th_each in [0.125, 1.0 / 6.0, 0.25]:
            R = max(2, int(round(N ** th_each)))
            nu = build_selberg_gy(tbl, N, R, "selberg_x") / math.log(R)
            v = nu * nu[::-1]
            # Wait: for v = nu(n)*nu(N-n), on primes p, q > R, v(p) = 1.
            # R_v = sum v(n)^2 Lambda(n) Lambda(N-n) >= 0.
            base_v = tbl.goldbach_baseline(N, v)
            f_v = v * lam
            c_v, m_v = optimal_scalar_for_proxy(f_v, v, base_v["PP_w"])
            # Also strictly non-negative w = v^2
            w_sq = v * v
            base_wsq = tbl.goldbach_baseline(N, w_sq)
            f_wsq = w_sq * lam
            c_sq, m_sq = optimal_scalar_for_proxy(f_wsq, w_sq, base_wsq["PP_w"])
            Theta_tot = 2.0 * th_each
            rows_2d_mt.append({
                "family": "product_selberg",
                "Theta_tot": round(Theta_tot, 4),
                "R_param": R,
                "M2_theory": 1.0,
                "asymp_rho_v": 2.0 / (Theta_tot * 1.0) - 1.0,
                "rho_v_palin": m_v["rho"],
                "rho_v_cert": m_v["rho_cert"],
                "rho_v_sq_nonneg": m_sq["rho"],
                "R_v": base_v["R_w"],
                "M_v": m_v["M_A"],
                "E_v": m_v["E_A"],
            })

        # Simplex weights: GPY and optimal Maynard-Tao at Theta in {0.25, 1/3, 0.50, 0.65}
        thetas_mt = [0.25, 1.0 / 3.0, 0.50, 0.65] if N <= 50000 else [0.25, 1.0 / 3.0, 0.50]
        for Theta in thetas_mt:
            R_tot = max(3, int(round(N ** Theta)))
            for mode, M2_th in [("gpy_simplex", 4.0 / 3.0), ("mt_opt", M2_opt)]:
                v = build_maynard_tao_2d_weight(tbl, N, R_tot, mode, mt_data)
                # Check palindromic symmetry of v
                pal_v_err = float(np.max(np.abs(v - v[::-1])))
                base_v = tbl.goldbach_baseline(N, v)
                f_v = v * lam
                c_v, m_v = optimal_scalar_for_proxy(f_v, v, base_v["PP_w"])

                # Strictly non-negative w = |v| with A = c*|v| (wait: |v| has same R_w and f^2,
                # and since v(p) = nu(N-p) can change sign on composite N-p, check |v| too!)
                w_abs = np.abs(v)
                base_abs = tbl.goldbach_baseline(N, w_abs)
                c_abs, m_abs = optimal_scalar_for_proxy(w_abs * lam, w_abs, base_abs["PP_w"])

                # Strictly non-negative w = v^2
                w_sq = v * v
                base_wsq = tbl.goldbach_baseline(N, w_sq)
                c_sq, m_sq = optimal_scalar_for_proxy(w_sq * lam, w_sq, base_wsq["PP_w"])

                rows_2d_mt.append({
                    "family": mode,
                    "Theta_tot": round(Theta, 4),
                    "R_param": R_tot,
                    "M2_theory": M2_th,
                    "asymp_rho_v": 2.0 / (Theta * M2_th) - 1.0,
                    "rho_v_palin": m_v["rho"],
                    "rho_v_cert": m_v["rho_cert"],
                    "rho_abs_v": m_abs["rho"],
                    "rho_v_sq_nonneg": m_sq["rho"],
                    "R_v": base_v["R_w"],
                    "M_v": m_v["M_A"],
                    "E_v": m_v["E_A"],
                    "v_palin_err": pal_v_err,
                })
        results["2d_maynard_tao"][str(N)] = rows_2d_mt

        # Print concise summary for N
        r1_third = [r for r in rows_1d_rough if abs(r["alpha"] - 1/3) < 0.01][0]
        r2_third = [r for r in rows_2d_rough if abs(r["alpha"] - 1/3) < 0.01][0]
        mt_half = [r for r in rows_2d_mt if r["family"] == "mt_opt" and abs(r["Theta_tot"] - 0.5) < 0.01][0]
        mt_qtr = [r for r in rows_2d_mt if r["family"] == "mt_opt" and abs(r["Theta_tot"] - 0.25) < 0.01][0]
        print(
            f"  N={N:6d}: 1D-rough(1/3)={r1_third['rho_cw']:.3f}, "
            f"1D-Sel^2(1/3)={rows_1d_sel[1]['rho_cw']:.3f}, "
            f"2D-rough(1/3)={r2_third['rho']:.4f} (pred ln2=0.693), "
            f"2D-MT(0.25)={mt_qtr['rho_v_palin']:.3f} (pred 4.77), "
            f"2D-MT(0.50)={mt_half['rho_v_palin']:.3f} (pred 1.89)"
        )
    return results


# =============================================================================
# PART 1C: Vaughan / Bilinear Semiprime-Subtraction Proxies & Exact beta_crit(N)
# =============================================================================

def build_vaughan_components(tbl: ArithmeticTables, N: int, U: int, V: int) -> Tuple[np.ndarray, List[Tuple[int, int, float]]]:
    """
    Exact Vaughan Identity decomposition on 1 <= n <= N-1:
      Lambda(n) = A_I(n) - A_II(n)
    where:
      A_I(n) = Lambda(n)*1_{n<=U}
               + sum_{d|n, d<=U} mu(d) log(n/d)
               - sum_{d|n, d<=U*V} (sum_{m*k=d, m<=U, k<=V} mu(m) Lambda(k))
      A_II(n) = sum_{a*b=n, a>U, b>V} Lambda(a) * (sum_{d|b, d<=U} mu(d)).
    Returns A_I (length N-1) and A_II terms grouped by min(a, b) for fast beta-sweeps!
    """
    A_I = np.zeros(N, dtype=np.float64)
    # Term 0: Lambda(n) for n <= U
    A_I[1 : min(U + 1, N)] += tbl.lam[1 : min(U + 1, N)]

    # Term 1: sum_{d|n, d<=U} mu(d) log(n/d)
    for d in range(1, min(U, N - 1) + 1):
        md = int(tbl.mu[d])
        if md == 0:
            continue
        mults = np.arange(d, N, d, dtype=np.int32)
        A_I[mults] += md * (tbl.log_n[mults] - tbl.log_n[d])

    # Term 2: -sum_{m<=U, k<=V, m*k<N} mu(m)*Lambda(k) * 1_{m*k | n}
    UV = min(U * V, N - 1)
    c_d = np.zeros(UV + 1, dtype=np.float64)
    for m in range(1, min(U, UV) + 1):
        mm = int(tbl.mu[m])
        if mm == 0:
            continue
        kmax = min(V, UV // m)
        ks = np.arange(1, kmax + 1, dtype=np.int32)
        c_d[m * ks] += mm * tbl.lam[ks]
    for d in range(1, UV + 1):
        cd = c_d[d]
        if cd != 0.0:
            A_I[d:N:d] -= cd

    # Precompute beta_b = sum_{d|b, d<=U} mu(d) for b = 1..N-1
    beta_b = np.zeros(N, dtype=np.int32)
    for d in range(1, min(U, N - 1) + 1):
        md = int(tbl.mu[d])
        if md != 0:
            beta_b[d:N:d] += md

    # Collect Type II contributions indexed by m_min = min(a, b) <= sqrt(N)
    max_m = int(math.isqrt(N)) + 1
    # Instead of huge list, accumulate into dict keyed by m_min, or direct array per m_min!
    # Wait: for a > U, b > V, a*b < N: m_min = min(a, b) <= sqrt(N).
    # Total pairs (a, b) with a > U, b > V, a*b < N, lam(a) != 0, beta_b != 0:
    # Since a is prime power (> U) and b > V with beta_b != 0, how many pairs?
    # For U = V = N^{1/3} at N=10^5: U=46, a runs over primes in (46, 2173) (~300 primes),
    # b runs over (46, 10^5/a) -> at most ~20,000 nonzero pairs total!
    # For U = V = N^{1/4} at N=10^5: U=17, a runs over primes in (17, 5882) (~760 primes),
    # total pairs ~60,000! Super fast!
    a_list = [a for a in range(U + 1, N // (V + 1) + 1) if tbl.lam[a] > 0.0]
    by_min_n = [[] for _ in range(max_m + 1)]
    by_min_v = [[] for _ in range(max_m + 1)]
    for a in a_list:
        la = float(tbl.lam[a])
        b_hi = (N - 1) // a
        if b_hi <= V:
            continue
        bs = np.arange(V + 1, b_hi + 1, dtype=np.int32)
        bb = beta_b[bs]
        nz = bb != 0
        bs = bs[nz]
        bb = bb[nz]
        for b_val, b_w in zip(bs, bb):
            b_int = int(b_val)
            m_min = a if a < b_int else b_int
            by_min_n[m_min].append(a * b_int)
            by_min_v[m_min].append(la * float(b_w))

    return A_I[1:N], (by_min_n, by_min_v)


def run_part_1c(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 1c] Vaughan / Bilinear Semiprime-Subtraction & Exact Phase Transitions...")
    results = {
        "model_C1_rough_semiprime": {},
        "model_C2_selberg_semiprime": {},
        "model_C3_vaughan_gamma_1_3": {},
        "model_C3_vaughan_gamma_1_4": {},
        "singular_series_check": [],
    }

    # Include N_GRID plus a Goldbach-poor (2p) and Goldbach-rich (30|N) check at ~100k
    for N in N_GRID:
        base = tbl.goldbach_baseline(N)
        f = tbl.lam[1:N]
        PP = base["PP_w"]
        logN = math.log(N)
        S_N = base["S_N"]
        spf = tbl.spf[1:N]
        ob = tbl.omega_big[1:N]

        # ------------------------------------------------------------------
        # Model C1: A_sieve(n) = (log n)*1_{P^-(n) > N^{1/3}} minus semiprimes p1 <= N^beta
        # ------------------------------------------------------------------
        z3 = int(N ** (1.0 / 3.0))
        A_sieve_C1 = tbl.log_n[1:N] * (spf > z3).astype(np.float64)
        A_sieve_C1[0] = 0.0

        # Identify ALL semiprimes n = p1 * p2 < N with z3 < p1 <= p2 (note: if p1 = p2, Lambda(p1^2) = log p1,
        # while A_sieve_C1(p1^2) = 2 log p1; subtracting 2 log p1 or log p1 makes tiny O(sqrt(N)) diff!)
        semiprime_mask = (ob == 2) & (spf > z3)
        semi_ns = np.nonzero(semiprime_mask)[0] + 1  # actual n values
        semi_p1 = tbl.spf[semi_ns]
        semi_log = tbl.log_n[semi_ns]

        betas_C1 = [1.0 / 3.0, 0.36, 0.39, 0.42, 0.44, 0.46, 0.47, 0.48, 0.49, 0.50]
        c1_sweep = []
        for beta in betas_C1:
            P_cut = N ** beta
            A_b = A_sieve_C1.copy()
            sel = semi_p1 <= P_cut
            A_b[semi_ns[sel] - 1] -= semi_log[sel]
            m = eval_positivity(f, A_b, PP)
            c_opt, m_opt = optimal_scalar_for_proxy(f, A_b, PP)
            L_beta = math.log((1.0 - beta) / beta) if beta < 0.5 else 0.0
            c1_sweep.append({
                "beta": round(beta, 4),
                "P_cut": P_cut,
                "n_semi_remaining": int(np.sum(~sel)),
                "M_A": m["M_A"],
                "E_A": m["E_A"],
                "rho_unscaled": m["rho"],
                "rho_cert_unscaled": m["rho_cert"],
                "rho_opt_scalar": m_opt["rho"],
                "rho_cert_opt": m_opt["rho_cert"],
                "c_opt": c_opt,
                "asymp_opt_pred": (L_beta / (1.0 + L_beta)) * logN / S_N if beta < 0.5 else 0.0,
            })

        # Exact beta_crit(N) for Model C1 (both unscaled and optimal-scalar) via sorted unique primes p1
        uniq_p1 = np.unique(semi_p1)
        A_curr = A_sieve_C1.copy()
        prev_p = z3
        prev_rho_unsc = eval_positivity(f, A_curr, PP)["rho"]
        _, m0_opt = optimal_scalar_for_proxy(f, A_curr, PP)
        prev_rho_opt = m0_opt["rho"]
        beta_crit_unsc = None
        beta_crit_opt = None
        p_crit_unsc = None
        p_crit_opt = None

        for p1 in uniq_p1:
            idx_p = semi_ns[semi_p1 == p1] - 1
            A_curr[idx_p] -= tbl.log_n[idx_p + 1]
            m_now = eval_positivity(f, A_curr, PP)
            _, m_now_opt = optimal_scalar_for_proxy(f, A_curr, PP)
            if beta_crit_unsc is None and m_now["rho"] < 1.0:
                frac = (prev_rho_unsc - 1.0) / max(1e-12, prev_rho_unsc - m_now["rho"])
                log_p_interp = math.log(max(2, prev_p)) + frac * (math.log(int(p1)) - math.log(max(2, prev_p)))
                beta_crit_unsc = log_p_interp / logN
                p_crit_unsc = int(p1)
            if beta_crit_opt is None and m_now_opt["rho"] < 1.0:
                frac = (prev_rho_opt - 1.0) / max(1e-12, prev_rho_opt - m_now_opt["rho"])
                log_p_interp = math.log(max(2, prev_p)) + frac * (math.log(int(p1)) - math.log(max(2, prev_p)))
                beta_crit_opt = log_p_interp / logN
                p_crit_opt = int(p1)
            prev_p = int(p1)
            prev_rho_unsc = m_now["rho"]
            prev_rho_opt = m_now_opt["rho"]

        results["model_C1_rough_semiprime"][str(N)] = {
            "sweep": c1_sweep,
            "beta_crit_unscaled": beta_crit_unsc,
            "p_crit_unscaled": p_crit_unsc,
            "beta_crit_opt_scalar": beta_crit_opt,
            "p_crit_opt_scalar": p_crit_opt,
            "asymp_beta_crit": 0.5 - S_N / (4.0 * logN),
            "half_minus_beta_times_logN": (0.5 - beta_crit_opt) * logN if beta_crit_opt else None,
            "S_N_over_4": S_N / 4.0,
        }

        # ------------------------------------------------------------------
        # Model C2: A_sieve(n) = 2*Lambda_{N^{1/2}}(n) minus exact semiprime values p1 <= N^beta
        # ------------------------------------------------------------------
        R_half = max(2, int(round(N ** 0.5)))
        A_sel_half = 2.0 * build_selberg_gy(tbl, N, R_half, "selberg_x")
        all_semi_ns = np.nonzero(ob == 2)[0] + 1
        all_semi_p1 = tbl.spf[all_semi_ns]
        c2_sweep = []
        for beta in [0.0, 0.10, 0.20, 0.30, 0.40, 0.45, 0.50]:
            P_cut = N ** beta if beta > 0 else 0.0
            A_b = A_sel_half.copy()
            if beta > 0:
                sel = all_semi_p1 <= P_cut
                idx = all_semi_ns[sel] - 1
                A_b[idx] = 0.0  # subtract exact value 2*Lambda_{N^{1/2}}(p1*p2)
            m = eval_positivity(f, A_b, PP)
            c_opt, m_opt = optimal_scalar_for_proxy(f, A_b, PP)
            # Also compute energy remaining on Omega >= 3
            omega_ge3_E = float(np.sum((f[ob >= 3] - A_b[ob >= 3]) ** 2))
            c2_sweep.append({
                "beta": round(beta, 4),
                "M_A": m["M_A"],
                "E_A": m["E_A"],
                "rho_unscaled": m["rho"],
                "rho_opt_scalar": m_opt["rho"],
                "c_opt": c_opt,
                "omega_ge3_E_over_NlogN": omega_ge3_E / (N * logN),
            })
        results["model_C2_selberg_semiprime"][str(N)] = c2_sweep

        # ------------------------------------------------------------------
        # Model C3: Exact Vaughan Identity (gamma = 1/3 and gamma = 1/4)
        # ------------------------------------------------------------------
        for gamma_label, gamma in [("model_C3_vaughan_gamma_1_3", 1.0 / 3.0), ("model_C3_vaughan_gamma_1_4", 0.25)]:
            U = max(2, int(round(N ** gamma)))
            V = U
            A_I, (by_min_n, by_min_v) = build_vaughan_components(tbl, N, U, V)
            max_m = len(by_min_n) - 1

            # Verify exact Vaughan identity at full subtraction (beta = 0.5)
            A_full = A_I.copy()
            for m_val in range(1, max_m + 1):
                for nn, vv in zip(by_min_n[m_val], by_min_v[m_val]):
                    A_full[nn - 1] -= vv
            vaughan_exact_err = float(np.max(np.abs(A_full - f)))

            # Incremental sweep over m_min = 1..max_m to get exact beta_crit and sample betas
            sample_betas = [gamma, 0.35, 0.40, 0.43, 0.45, 0.46, 0.47, 0.48, 0.49, 0.50]
            sample_betas = sorted(set(round(b, 4) for b in sample_betas if b >= round(gamma, 4) - 1e-4))
            sample_cutoffs = {b: int(math.floor(N ** b)) for b in sample_betas}
            # Ensure beta=0.5 includes max_m
            sample_cutoffs[0.5] = max_m

            A_curr = A_I.copy()
            sweep_c3 = []
            recorded = set()
            beta_crit_v_unsc = None
            beta_crit_v_opt = None
            prev_m = U
            prev_rho_u = eval_positivity(f, A_curr, PP)["rho"]
            _, mo0 = optimal_scalar_for_proxy(f, A_curr, PP)
            prev_rho_o = mo0["rho"]

            for m_val in range(0, max_m + 1):
                if m_val >= 1 and by_min_n[m_val]:
                    for nn, vv in zip(by_min_n[m_val], by_min_v[m_val]):
                        A_curr[nn - 1] -= vv
                # Check if m_val hits a sample cutoff or if we need bisection check
                # Only evaluate positivity when m_val actually had terms OR hits a sample cutoff
                had_terms = (m_val == 0) or bool(by_min_n[m_val])
                hit_betas = [b for b, mc in sample_cutoffs.items() if b not in recorded and m_val == min(mc, max_m)]
                if had_terms or hit_betas:
                    m_now = eval_positivity(f, A_curr, PP)
                    c_opt, m_now_opt = optimal_scalar_for_proxy(f, A_curr, PP)
                    if m_val > U:
                        if beta_crit_v_unsc is None and m_now["rho"] < 1.0:
                            frac = (prev_rho_u - 1.0) / max(1e-12, prev_rho_u - m_now["rho"])
                            lp = math.log(max(2, prev_m)) + frac * (math.log(m_val) - math.log(max(2, prev_m)))
                            beta_crit_v_unsc = lp / logN
                        if beta_crit_v_opt is None and m_now_opt["rho"] < 1.0:
                            frac = (prev_rho_o - 1.0) / max(1e-12, prev_rho_o - m_now_opt["rho"])
                            lp = math.log(max(2, prev_m)) + frac * (math.log(m_val) - math.log(max(2, prev_m)))
                            beta_crit_v_opt = lp / logN
                        prev_m = m_val
                        prev_rho_u = m_now["rho"]
                        prev_rho_o = m_now_opt["rho"]
                    for b in hit_betas:
                        recorded.add(b)
                        sweep_c3.append({
                            "beta": b,
                            "m_cut": m_val,
                            "M_A": m_now["M_A"],
                            "E_A": m_now["E_A"],
                            "rho_unscaled": m_now["rho"],
                            "rho_opt_scalar": m_now_opt["rho"],
                            "c_opt": c_opt,
                        })

            results[gamma_label][str(N)] = {
                "U": U,
                "vaughan_exact_max_err": vaughan_exact_err,
                "beta_crit_unscaled": beta_crit_v_unsc,
                "beta_crit_opt_scalar": beta_crit_v_opt,
                "sweep": sweep_c3,
            }

        c1_res = results["model_C1_rough_semiprime"][str(N)]
        c3_13 = results["model_C3_vaughan_gamma_1_3"][str(N)]
        c3_14 = results["model_C3_vaughan_gamma_1_4"][str(N)]
        c2_end = results["model_C2_selberg_semiprime"][str(N)][-1]
        print(
            f"  N={N:6d}: C1 beta_crit={c1_res['beta_crit_opt_scalar']:.5f} (asymp {c1_res['asymp_beta_crit']:.5f}), "
            f"Vaughan(1/3)={c3_13['beta_crit_unscaled']:.5f} (err={c3_13['vaughan_exact_max_err']:.1e}), "
            f"Vaughan(1/4)={c3_14['beta_crit_unscaled']:.5f}, "
            f"C2(beta=.5) rho={c2_end['rho_opt_scalar']:.3f} (Omega>=3 E/(NlogN)={c2_end['omega_ge3_E_over_NlogN']:.4f})"
        )

    # Extra singular-series sensitivity check at ~100k: Goldbach-poor 100042 (2*50021), standard 100000, rich 99990
    for N_test, label in [(100042, "poor_2p"), (100000, "standard"), (99990, "rich_30k")]:
        base = tbl.goldbach_baseline(N_test)
        f = tbl.lam[1:N_test]
        PP = base["PP_w"]
        logN = math.log(N_test)
        S_N = base["S_N"]
        z3 = int(N_test ** (1.0 / 3.0))
        spf = tbl.spf[1:N_test]
        ob = tbl.omega_big[1:N_test]
        A_curr = tbl.log_n[1:N_test] * (spf > z3).astype(np.float64)
        A_curr[0] = 0.0
        semiprime_mask = (ob == 2) & (spf > z3)
        semi_ns = np.nonzero(semiprime_mask)[0] + 1
        semi_p1 = tbl.spf[semi_ns]
        uniq_p1 = np.unique(semi_p1)
        prev_p = z3
        _, m0 = optimal_scalar_for_proxy(f, A_curr, PP)
        prev_rho = m0["rho"]
        bc = None
        for p1 in uniq_p1:
            idx_p = semi_ns[semi_p1 == p1] - 1
            A_curr[idx_p] -= tbl.log_n[idx_p + 1]
            _, mn = optimal_scalar_for_proxy(f, A_curr, PP)
            if mn["rho"] < 1.0:
                frac = (prev_rho - 1.0) / max(1e-12, prev_rho - mn["rho"])
                lp = math.log(max(2, prev_p)) + frac * (math.log(int(p1)) - math.log(max(2, prev_p)))
                bc = lp / logN
                break
            prev_p = int(p1)
            prev_rho = mn["rho"]
        results["singular_series_check"].append({
            "N": N_test,
            "label": label,
            "S_N": S_N,
            "beta_crit_C1_opt": bc,
            "asymp_beta_crit": 0.5 - S_N / (4.0 * logN),
        })
    return results


# =============================================================================
# PART 1D: Fourier / Major-Arc / Ramanujan / Dirichlet-Character Projections
# =============================================================================

def build_major_arc_mask(M_fft: int, N: int, Q: int, W: float) -> np.ndarray:
    """Boolean mask of major arcs M(Q, W) = union_{q<=Q, (a,q)=1} |alpha - a/q| <= W/(q*N)."""
    mask = np.zeros(M_fft, dtype=bool)
    for q in range(1, Q + 1):
        half_width_bins = W * M_fft / (q * N)
        for a in range(q):
            if math.gcd(a, q) != 1:
                continue
            center = (a * M_fft) / q
            lo = int(math.ceil(center - half_width_bins))
            hi = int(math.floor(center + half_width_bins))
            if hi >= lo:
                idxs = np.arange(lo, hi + 1) % M_fft
                mask[idxs] = True
    return mask


def build_ramanujan_proxy(tbl: ArithmeticTables, N: int, Q: int) -> np.ndarray:
    """
    Exact truncated Ramanujan expansion on 1 <= n <= N-1:
      A_Q^{Ram}(n) = sum_{1 <= q <= Q} (mu(q)/phi(q)) * c_q(n).
    Recall exact identity for squarefree q:
      c_q(n) = sum_{d | gcd(q, n)} d * mu(q/d) = mu(q) * sum_{d | q, d | n} d * mu(d)  (wait: check!).
    Check for q squarefree: mu(q/d) = mu(q)*mu(d), so:
      (mu(q)/phi(q)) * c_q(n) = (mu(q)^2 / phi(q)) * sum_{d | q, d | n} d * mu(d)!!
    Swap summation order!
      A_Q^{Ram}(n) = sum_{d | n, d <= Q} d * mu(d) * ( sum_{q <= Q, d | q} mu(q)^2 / phi(q) )!!
    Super clean and O(Q log Q + N log Q) exact!
    """
    Q = max(1, min(Q, N - 1))
    # Compute coeff[d] = d * mu(d) * sum_{m <= Q//d, (m,d)=1} mu(d*m)^2 / phi(d*m)
    # = (d * mu(d) / phi(d)) * sum_{m <= Q//d, (m,d)=1} mu(m)^2 / phi(m)
    A = np.zeros(N, dtype=np.float64)
    mu = tbl.mu
    phi = tbl.phi
    for d in range(1, Q + 1):
        md = int(mu[d])
        if md == 0:
            continue
        s = 0.0
        for q in range(d, Q + 1, d):
            if mu[q] != 0:
                s += 1.0 / float(phi[q])
        coeff = float(d * md) * s
        A[d:N:d] += coeff
    return A[1:N]


def primitive_root_mod_p(p: int) -> int:
    """Find smallest primitive root modulo prime p."""
    phi = p - 1
    facs = []
    m = phi
    d = 2
    while d * d <= m:
        if m % d == 0:
            facs.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        facs.append(m)
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in facs):
            return g
    raise RuntimeError(f"No primitive root for p={p}")


def run_part_1d(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 1d] Exact Fourier / Major-Arc / Ramanujan / Dirichlet-Character Proxies...")
    results = {
        "major_arc_fft": {},
        "ramanujan_proxy": {},
        "dirichlet_char_2p": {},
    }

    for N in N_GRID:
        base = tbl.goldbach_baseline(N)
        f = tbl.lam[1:N]
        PP = base["PP_w"]
        logN = math.log(N)
        S_N = base["S_N"]

        # Zero-padded FFT of length M >= 8*N (power of 2)
        M_fft = 1 << int(math.ceil(math.log2(8 * N)))
        arr = np.zeros(M_fft, dtype=np.float64)
        arr[1:N] = f
        # Note: np.fft.ifft*M_fft gives sum x[n] e(+n k/M), while np.fft.fft gives sum x[n] e(-n k/M).
        # Let S[k] = sum_{n=1}^{N-1} Lambda(n) e(n k / M) = M * ifft(arr)[k] = conj(fft(arr)[k]).
        S_hat = np.conj(np.fft.fft(arr))
        # Verify Parseval and Goldbach convolution to machine precision
        # int_0^1 S(alpha)^2 e(-N alpha) dalpha = (1/M) sum_k S_hat[k]^2 e(-N k / M)
        phases = np.exp(-2j * np.pi * N * np.arange(M_fft) / M_fft)
        R_fft = float(np.real(np.sum((S_hat ** 2) * phases) / M_fft))
        fft_err = abs(R_fft - base["R_w"]) / max(1.0, base["R_w"])

        fft_rows = []
        for th in [0.15, 0.25, 1.0 / 3.0, 0.40, 0.45]:
            Q = max(2, int(round(N ** th)))
            # Keep major arcs disjoint: W = min(Q, 0.45 * N / Q)
            W = min(float(Q), 0.45 * N / Q)
            mask = build_major_arc_mask(M_fft, N, Q, W)
            meas_M = float(np.mean(mask))

            # (d1) Continuous Parseval major-arc projection: A_hat = S_hat * 1_M
            L2_M = float(np.sum(np.abs(S_hat[mask]) ** 2) / M_fft)
            L2_m = float(np.sum(np.abs(S_hat[~mask]) ** 2) / M_fft)
            R_M = float(np.real(np.sum((S_hat[mask] ** 2) * phases[mask]) / M_fft))
            R_m = float(np.real(np.sum((S_hat[~mask] ** 2) * phases[~mask]) / M_fft))
            rho_parseval = L2_m / R_M if R_M > 0 else float("inf")

            # (d2) Truncated [1, N-1] inverse FFT of S_hat * 1_M
            A_hat_M = np.where(mask, S_hat, 0.0)
            # Since S_hat = conj(fft(arr)), arr = real(fft(S_hat) / M_fft)
            a_time = np.real(np.fft.fft(A_hat_M) / M_fft)
            A_trunc = a_time[1:N]
            m_trunc = eval_positivity(f, A_trunc, PP)

            fft_rows.append({
                "theta": round(th, 4),
                "Q": Q,
                "W": round(W, 2),
                "meas_M": meas_M,
                "fft_rel_err": fft_err,
                "L2_M_over_NlogN": L2_M / (N * logN),
                "L2_m_over_NlogN": L2_m / (N * logN),
                "R_M": R_M,
                "R_m": R_m,
                "rho_parseval_major_arc": rho_parseval,
                "rho_trunc_interval": m_trunc["rho"],
                "E_trunc_over_NlogN": m_trunc["E_A"] / (N * logN),
                "track_b_asymp": (1.0 - th) * logN / S_N,
            })
        results["major_arc_fft"][str(N)] = fft_rows

        # (d3) Truncated Ramanujan expansion A_Q^{Ram}(n) on [1, N-1]
        ram_rows = []
        for th in [0.15, 0.25, 1.0 / 3.0, 0.40, 0.45, 0.50]:
            Q = max(2, int(round(N ** th)))
            A_ram = build_ramanujan_proxy(tbl, N, Q)
            m_ram = eval_positivity(f, A_ram, PP)
            c_opt, m_opt = optimal_scalar_for_proxy(f, A_ram, PP)
            ram_rows.append({
                "theta": round(th, 4),
                "Q": Q,
                "M_A": m_ram["M_A"],
                "E_A": m_ram["E_A"],
                "E_over_NlogN": m_ram["E_A"] / (N * logN),
                "rho": m_ram["rho"],
                "rho_opt_scalar": m_opt["rho"],
                "c_opt": c_opt,
                "track_b_asymp": (1.0 - th) * logN / S_N,
            })
        results["ramanujan_proxy"][str(N)] = ram_rows
        print(
            f"  N={N:6d}: FFT-Maj(1/3) rho={fft_rows[2]['rho_parseval_major_arc']:.3f} "
            f"(trunc={fft_rows[2]['rho_trunc_interval']:.3f}), "
            f"Ram(1/3) rho={ram_rows[2]['rho']:.3f}, "
            f"Ram(1/2) rho={ram_rows[5]['rho']:.3f} (TrackB={(0.5)*logN/S_N:.3f})"
        )

    # (d4) Dirichlet character projection for N = 2p via primitive root FFT
    for p in [503, 5003, 25013, 50021]:
        N = 2 * p
        g = primitive_root_mod_p(p)
        # Build discrete log mapping for odd integers 1 <= n < 2p with gcd(n, 2p) = 1
        # Wait: every odd n in [1, 2p-1] except n = p is coprime to 2p, and maps bijectively
        # to (Z/pZ)^x via n mod p!
        # Let x[j] = Lambda(n_j) where n_j in [1, 2p-1] is odd and n_j = g^j mod p.
        # Notice: n_j + n_k = 2p <=> n_k = -n_j mod p <=> k = (j + (p-1)/2) mod (p-1)!!
        x = np.zeros(p - 1, dtype=np.float64)
        cur = 1
        for j in range(p - 1):
            n_val = cur if (cur % 2 == 1) else (cur + p)
            x[j] = tbl.lam[n_val]
            cur = (cur * g) % p

        # DFT of x gives psi(2p, chi_k) where chi_k(g^j) = exp(2 pi i j k / (p-1))
        # Even characters: k even; Odd characters: k odd!
        psi_hat = np.fft.fft(x)
        half = (p - 1) // 2
        R_cop_direct = float(np.dot(x, np.roll(x, half)))
        E_even = float(np.sum(np.abs(psi_hat[0::2]) ** 2) / (p - 1))
        E_odd = float(np.sum(np.abs(psi_hat[1::2]) ** 2) / (p - 1))
        E_chi0 = float(np.abs(psi_hat[0]) ** 2 / (p - 1))
        char_fft_err = abs((E_even - E_odd) - R_cop_direct) / max(1.0, R_cop_direct)

        # Evaluate projections onto:
        #   - principal char chi_0 only
        #   - ALL odd characters (tests palindromic invariance!)
        #   - fraction eta of EVEN characters (sorted by frequency k = 0, 2, 4, ..., and by energy!)
        # Recall: for projection onto subset C of characters,
        #   M_A - E_A = R_cop - (2 / (p-1)) * sum_{k even, k not in C} |psi_hat[k]|^2!
        #   E_A = (1/(p-1)) * sum_{k not in C} |psi_hat[k]|^2,
        #   M_A = R_cop - (1/(p-1)) * sum_{k even, not in C} |psi_hat[k]|^2 + (1/(p-1)) * sum_{k odd, not in C} |psi_hat[k]|^2.
        char_projs = []
        # 1. Principal character only
        E_A_0 = (E_even - E_chi0) + E_odd
        M_A_0 = R_cop_direct - (E_even - E_chi0) + E_odd  # = E_chi0!
        char_projs.append({
            "subset": "chi_0_only",
            "frac_chars": 1.0 / (p - 1),
            "M_A": M_A_0,
            "E_A": E_A_0,
            "rho": E_A_0 / M_A_0,
            "M_minus_E": M_A_0 - E_A_0,
        })
        # 2. Fraction eta of low-index characters (mixed even + odd)
        for eta in [0.10, 0.25, 0.50, 0.75, 0.90, 0.95]:
            K = max(1, int(round(eta * (p - 1))))
            # Symmetrized low frequencies k in [0, K/2] union [p-1-K/2, p-2]
            sel = np.zeros(p - 1, dtype=bool)
            sel[0] = True
            r = K // 2
            sel[1 : r + 1] = True
            if r > 0:
                sel[p - 1 - r :] = True
            e_even_out = float(np.sum(np.abs(psi_hat[0::2][~sel[0::2]]) ** 2) / (p - 1))
            e_odd_out = float(np.sum(np.abs(psi_hat[1::2][~sel[1::2]]) ** 2) / (p - 1))
            E_A_k = e_even_out + e_odd_out
            M_A_k = R_cop_direct - e_even_out + e_odd_out
            char_projs.append({
                "subset": f"low_freq_{eta:.2f}",
                "frac_chars": float(np.mean(sel)),
                "M_A": M_A_k,
                "E_A": E_A_k,
                "rho": E_A_k / M_A_k if M_A_k > 0 else float("inf"),
                "M_minus_E": M_A_k - E_A_k,
            })
        # 3. Critical fraction eta_even_crit of EVEN characters needed for rho < 1 (when ordered by index vs oracle magnitude)
        even_energies = (np.abs(psi_hat[0::2]) ** 2) / (p - 1)
        # Sequential (non-oracle) even characters: need remaining even energy < R_cop / 2
        rem_seq = np.cumsum(even_energies[::-1])[::-1]  # rem_seq[j] = sum_{i>=j} even_energies[i]
        idx_seq = int(np.searchsorted(-rem_seq, -0.5 * R_cop_direct))
        eta_even_seq_crit = idx_seq / len(even_energies)
        # Oracle (sorted largest even characters first!)
        even_sorted = np.sort(even_energies)[::-1]
        rem_orc = np.sum(even_sorted) - np.cumsum(even_sorted)
        idx_orc = int(np.searchsorted(-rem_orc, -0.5 * R_cop_direct)) + 1
        eta_even_oracle_crit = idx_orc / len(even_energies)

        results["dirichlet_char_2p"][str(N)] = {
            "p": p,
            "N": N,
            "R_cop": R_cop_direct,
            "S_N": tbl.singular_series(N),
            "E_chi0": E_chi0,
            "E_even": E_even,
            "E_odd": E_odd,
            "fft_rel_err": char_fft_err,
            "eta_even_seq_crit": eta_even_seq_crit,
            "eta_even_oracle_crit": eta_even_oracle_crit,
            "asymp_eta_crit": 1.0 - R_cop_direct / (2.0 * E_even),
            "projections": char_projs,
        }
        print(
            f"  Char N=2*{p}={N}: rho(chi_0)={char_projs[0]['rho']:.3f}, "
            f"eta_even_seq_crit={eta_even_seq_crit:.4f}, eta_even_oracle_crit={eta_even_oracle_crit:.4f} "
            f"(1 - R/(2*E_even)={1.0 - R_cop_direct/(2*E_even):.4f})"
        )
    return results


# =============================================================================
# PART 1E: Asymmetric Proxies (A_1 != A_2) and Holder (L^p / L^q) Generalizations
# =============================================================================

def lp_norm(v: np.ndarray, p: float) -> float:
    if math.isinf(p):
        return float(np.max(np.abs(v)))
    if p == 1.0:
        return float(np.sum(np.abs(v)))
    if p == 2.0:
        return float(np.sqrt(np.dot(v, v)))
    return float(np.sum(np.abs(v) ** p) ** (1.0 / p))


def eval_asymmetric_holder(
    f: np.ndarray, A1: np.ndarray, A2: np.ndarray, p: float, PP: float
) -> Dict[str, float]:
    """
    Evaluate asymmetric Holder positivity ratio:
      R(N) = M_{A1, A2}(N) + <f - A1, J(f - A2)>
      M_{A1, A2}(N) = <f, J A2> + <A1, J f> - <A1, J A2>
      E^{(p,q)}_{A1, A2}(N) = ||f - A1||_p * ||f - A2||_q  (1/p + 1/q = 1).
    """
    q = float("inf") if p == 1.0 else (1.0 if math.isinf(p) else p / (p - 1.0))
    M_12 = float(np.dot(f, A2[::-1]) + np.dot(A1, f[::-1]) - np.dot(A1, A2[::-1]))
    d1 = f - A1
    d2 = f - A2
    n1 = lp_norm(d1, p)
    n2 = lp_norm(d2, q)
    E_12 = n1 * n2
    rho = E_12 / M_12 if M_12 > 0 else float("inf")
    M_adj = M_12 - PP
    rho_cert = E_12 / M_adj if M_adj > 0 else float("inf")
    return {
        "p": p if not math.isinf(p) else "inf",
        "q": q if not math.isinf(q) else "inf",
        "M_12": M_12,
        "norm_d1_p": n1,
        "norm_d2_q": n2,
        "E_12": E_12,
        "rho": rho,
        "rho_cert": rho_cert,
    }


def run_part_1e(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 1e] Asymmetric (A_1 != A_2) and Holder (L^p / L^q) Generalizations...")
    results = {
        "asymmetric_l2": {},
        "symmetric_holder": {},
        "asymmetric_holder_l1_linf": {},
    }

    for N in N_GRID:
        base = tbl.goldbach_baseline(N)
        f = tbl.lam[1:N]
        PP = base["PP_w"]
        logN = math.log(N)
        S_N = base["S_N"]
        zeros = np.zeros_like(f)

        # Prebuild Selberg proxies at key thetas
        sel = {}
        for th in [0.10, 0.20, 0.25, 0.30, 1.0 / 3.0, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.99]:
            R = max(2, min(N - 1, int(round(N ** th))))
            sel[th] = build_selberg_gy(tbl, N, R, "selberg_x")

        # 1. Asymmetric L^2/L^2 tests
        asym_rows = []
        # (a) Extreme asymmetric (0, Lambda_R)
        for th in [0.25, 1.0 / 3.0, 0.50, 0.90, 0.99]:
            m_asym = eval_asymmetric_holder(f, zeros, sel[th], 2.0, PP)
            m_sym = eval_asymmetric_holder(f, sel[th], sel[th], 2.0, PP)
            asym_rows.append({
                "pair": f"(0, Lambda_{th:.2f})",
                "M_12": m_asym["M_12"],
                "E_12": m_asym["E_12"],
                "rho_asym": m_asym["rho"],
                "rho_sym_A2": m_sym["rho"],
                "asymp_pred": math.sqrt(1.0 - th) * logN / S_N,
            })

        # (b) Joint budget theta_1 + theta_2 = 1
        for th1, th2 in [(0.10, 0.90), (0.20, 0.80), (0.30, 0.70), (0.40, 0.60), (0.50, 0.50)]:
            m_asym = eval_asymmetric_holder(f, sel[th1], sel[th2], 2.0, PP)
            m1 = eval_asymmetric_holder(f, sel[th1], sel[th1], 2.0, PP)
            m2 = eval_asymmetric_holder(f, sel[th2], sel[th2], 2.0, PP)
            asym_rows.append({
                "pair": f"(Lambda_{th1:.2f}, Lambda_{th2:.2f})",
                "M_12": m_asym["M_12"],
                "E_12": m_asym["E_12"],
                "rho_asym": m_asym["rho"],
                "geom_mean_sym": math.sqrt(m1["rho"] * m2["rho"]),
                "min_sym": min(m1["rho"], m2["rho"]),
                "asymp_pred": math.sqrt((1.0 - th1) * (1.0 - th2)) * logN / S_N,
            })

        # (c) Cross-family computable: (Lambda_{1/3}, Ramanujan_{1/3}) and (Lambda_{1/2}, Ramanujan_{1/3})
        A_ram_13 = build_ramanujan_proxy(tbl, N, max(2, int(round(N ** (1.0 / 3.0)))))
        for label, A1, A2 in [
            ("(Lambda_0.33, Ram_0.33)", sel[1.0 / 3.0], A_ram_13),
            ("(Lambda_0.50, Ram_0.33)", sel[0.50], A_ram_13),
        ]:
            m_asym = eval_asymmetric_holder(f, A1, A2, 2.0, PP)
            m1 = eval_asymmetric_holder(f, A1, A1, 2.0, PP)
            m2 = eval_asymmetric_holder(f, A2, A2, 2.0, PP)
            asym_rows.append({
                "pair": label,
                "M_12": m_asym["M_12"],
                "E_12": m_asym["E_12"],
                "rho_asym": m_asym["rho"],
                "geom_mean_sym": math.sqrt(m1["rho"] * m2["rho"]),
                "min_sym": min(m1["rho"], m2["rho"]),
            })
        results["asymmetric_l2"][str(N)] = asym_rows

        # 2. Symmetric Holder L^p/L^q for A = Lambda_{1/3} and A = Lambda_{1/2}
        p_vals = [1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 8.0, float("inf")]
        holder_rows = []
        for th in [1.0 / 3.0, 0.50]:
            A = sel[th]
            m2 = eval_asymmetric_holder(f, A, A, 2.0, PP)
            for p_val in p_vals:
                mp = eval_asymmetric_holder(f, A, A, p_val, PP)
                holder_rows.append({
                    "theta": round(th, 4),
                    "p": mp["p"],
                    "q": mp["q"],
                    "rho_pq": mp["rho"],
                    "ratio_to_l2": mp["rho"] / m2["rho"],
                })
        results["symmetric_holder"][str(N)] = holder_rows

        # 3. Asymmetric + Holder (L^1 / L^inf minimax boundary!)
        p_max = int(tbl.primes[tbl.primes < N][-1])
        c_half = 0.5 * math.log(p_max)
        A_const = np.full_like(f, c_half)
        A_odd = np.zeros_like(f)
        A_odd[0::2] = c_half  # n = 1, 3, 5, ... (index 0, 2, 4, ...)
        spf = tbl.spf[1:N]
        z3 = int(N ** (1.0 / 3.0))
        A_rough_half = c_half * (spf > z3).astype(np.float64)
        A_rough_half[0] = 0.0

        l1_linf_rows = []
        for label, A1, A2 in [
            ("(0, 0.5*log(p_max)) [tautological]", zeros, A_const),
            ("(0, 0.5*log(p_max)*1_odd)", zeros, A_odd),
            ("(0, 0.5*log(p_max)*1_{P^->N^{1/3}})", zeros, A_rough_half),
            ("(Lambda_0.50, 0.5*log(p_max))", sel[0.50], A_const),
            ("(Lambda_0.50, 0.5*log(p_max)*1_{P^->N^{1/3}})", sel[0.50], A_rough_half),
            ("(Lambda_0.50, Lambda_0.50)", sel[0.50], sel[0.50]),
        ]:
            m_1inf = eval_asymmetric_holder(f, A1, A2, 1.0, PP)
            m_15 = eval_asymmetric_holder(f, A1, A2, 1.5, PP)
            m_22 = eval_asymmetric_holder(f, A1, A2, 2.0, PP)
            l1_linf_rows.append({
                "pair": label,
                "rho_1_inf": m_1inf["rho"],
                "rho_cert_1_inf": m_1inf["rho_cert"],
                "rho_1.5_3": m_15["rho"],
                "rho_2_2": m_22["rho"],
                "M_12": m_1inf["M_12"],
                "E_1_inf": m_1inf["E_12"],
            })
        results["asymmetric_holder_l1_linf"][str(N)] = l1_linf_rows

        print(
            f"  N={N:6d}: (0,L_0.5)={asym_rows[2]['rho_asym']:.3f}, "
            f"(L_0.2,L_0.8)={asym_rows[6]['rho_asym']:.3f}, "
            f"Holder L_0.5 [p=1:{holder_rows[8]['rho_pq']:.2f}, p=2:{holder_rows[11]['rho_pq']:.2f}], "
            f"L1/Linf(0,const)={l1_linf_rows[0]['rho_1_inf']:.6f}"
        )
    return results


# =============================================================================
# PART 2: Multiplicative-Rigidity / Counterexample Contradiction Probe
# =============================================================================

def analyze_liouville_rigidity(tbl: ArithmeticTables, N: int) -> Dict:
    """Measure empirical Liouville-Goldbach statistics vs counterexample-forced rigidity."""
    lv = tbl.liouville[1:N].astype(np.int64)
    rev_lv = lv[::-1]
    L_sum = int(np.sum(lv))
    c_mm = int(np.sum((lv == -1) & (rev_lv == -1)))
    c_pp = int(np.sum((lv == 1) & (rev_lv == 1)))
    c_mp = int(np.sum((lv == -1) & (rev_lv == 1)))
    autocorr = float(np.dot(lv, rev_lv)) / (N - 1)
    forced_autocorr = -1.0 + 2.0 * L_sum / (N - 1)

    # Dilation periodicity at M = N // 2:
    # Counterexample forces: forall k < M, lv(k)=+1 => lv(M+k)=+1 and lv(M-k)=-1,
    # hence (1/M) sum_{k<M} lv(k)*lv(M+k) -> +1.
    M = N // 2
    lv_1 = tbl.liouville[1:M].astype(np.int64)
    lv_shift = tbl.liouville[M + 1 : 2 * M].astype(np.int64)
    lv_ref = tbl.liouville[M - 1 : 0 : -1].astype(np.int64)
    shift_corr = float(np.dot(lv_1, lv_shift)) / (M - 1)
    # Exact violations of implication lv(k)=+1 => lv(M+k)=+1
    n_k_plus = int(np.sum(lv_1 == 1))
    viol_shift_impl = int(np.sum((lv_1 == 1) & (lv_shift == -1)))
    viol_half_pp = int(np.sum((lv_1 == 1) & (lv_ref == 1)))

    # Divisor self-similarity violations for d | N
    div_violations = []
    for d in [2, 4, 5, 8, 10, 20, 25]:
        if N % d == 0 and N // d >= 4:
            Md = N // d
            ld = int(tbl.liouville[d])
            sub = tbl.liouville[1:Md]
            if ld == 1:
                # Counterexample forces N/d to have ZERO (-,-) pairs!
                v_cnt = int(np.sum((sub == -1) & (sub[::-1] == -1)))
                req = "no (-,-) pairs in N/d"
            else:
                # Counterexample forces N/d to have ZERO (+,+) pairs!
                v_cnt = int(np.sum((sub == 1) & (sub[::-1] == 1)))
                req = "no (+,+) pairs in N/d"
            div_violations.append({
                "d": d,
                "lambda_d": ld,
                "N_over_d": Md,
                "requirement": req,
                "actual_violations": v_cnt,
                "violation_rate": v_cnt / (Md - 1),
            })

    # Rank-1 bilinear matrix M_{x,y} = lambda(N - x*y) for 1 <= x, y <= K = floor(sqrt(N/2))
    # (cap K <= 250 for instant SVD, well under 1 MB RAM)
    K = min(250, int(math.isqrt(N // 2)))
    xs = np.arange(1, K + 1, dtype=np.int32)
    idx_mat = N - np.outer(xs, xs)
    M_mat = tbl.liouville[idx_mat].astype(np.float64)
    lx = tbl.liouville[1 : K + 1].astype(np.float64)
    rank1_align = float(lx @ M_mat @ lx) / (K * K)
    svals = np.linalg.svd(M_mat, compute_uv=False)
    top_sv_energy_frac = float((svals[0] ** 2) / np.sum(svals ** 2))

    # Dynamical closure graph test: starting from primes p < N (all in S_-),
    # compare 1-step vs multi-step reachability under (x -> N-x) and (x -> d*x or x/d):
    # For Liouville: S_- ->(N-x) S_+ ->(x/p or p*x) S_- ->(N-x) ...
    # Measure how many integers in [1, N-1] are forced into a direct contradiction
    # by just the 2-step rule: a in S_- => N-a in S_+ => 2(N-a) in S_- (if < N) => N - 2(N-a) = 2a - N in S_+!
    # Wait: for a in (N/2, N) with lv(a) = -1, 2(N-a) < N, so lv(a)=-1 => lv(N-a)=+1 => lv(2(N-a))=-1 => lv(2a-N)=+1!
    a_hi = np.arange(M + 1, N, dtype=np.int32)
    lv_a_hi = tbl.liouville[a_hi]
    lv_2a_N = tbl.liouville[2 * a_hi - N]
    two_step_viol = int(np.sum((lv_a_hi == -1) & (lv_2a_N == -1)))

    return {
        "N": N,
        "L_sum": L_sum,
        "c_mm": c_mm,
        "c_mm_frac": c_mm / (N - 1),
        "c_pp": c_pp,
        "c_mp": c_mp,
        "autocorr_actual": autocorr,
        "autocorr_counterexample_forced": forced_autocorr,
        "parseval_saturation_actual": abs(autocorr),
        "parseval_saturation_forced": abs(forced_autocorr),
        "dilation_shift_corr_actual": shift_corr,
        "dilation_shift_corr_forced": 1.0 - 2.0 * abs(L_sum) / (N - 1),
        "viol_shift_impl": viol_shift_impl,
        "viol_shift_rate": viol_shift_impl / max(1, n_k_plus),
        "viol_half_pp": viol_half_pp,
        "two_step_2a_minus_N_violations": two_step_viol,
        "rank1_matrix_K": K,
        "rank1_align_actual": rank1_align,
        "rank1_align_forced": -1.0,
        "top_sv_energy_frac_actual": top_sv_energy_frac,
        "top_sv_energy_frac_forced": 1.0,
        "divisor_self_similarity": div_violations,
    }


def analyze_goldbach_surgery(tbl: ArithmeticTables, N: int) -> Dict:
    """
    Compare real primes against synthetic Binary Goldbach counterexamples:
      1. Half-deletion (minimal L^2 surgery: delete Lambda(p) for p <= N/2 whenever N-p is prime)
      2. Symmetric deletion (delete Lambda(p) on BOTH p and N-p for every Goldbach pair)
      3. Selberg parity-twisted shifted-prime measure w_twist(p) = 1 + lambda(N - p)
    Measure exact anomalies across L^2 residuals, Fourier arcs, progressions, shifted Liouville,
    and Chen (1+2) / N^{1/3}-rough bands!
    """
    base = tbl.goldbach_baseline(N)
    f = tbl.lam[1:N]
    isp = tbl.is_prime[1:N]
    spf = tbl.spf[1:N]
    ob = tbl.omega_big[1:N]
    lv = tbl.liouville[1:N].astype(np.float64)
    logN = math.log(N)
    S_N = base["S_N"]
    PP = base["PP_w"]

    # Goldbach prime pairs: n in 1..N-1 where BOTH n and N-n are prime
    gb_pair_mask = isp & isp[::-1]
    n_gb_ordered = int(np.sum(gb_pair_mask))

    # 1. Half-deletion: zero f on n <= N/2 where gb_pair_mask is True
    half_mask = gb_pair_mask.copy()
    half_mask[N // 2 :] = False
    f_half = f.copy()
    f_half[half_mask] = 0.0

    # 2. Symmetric deletion: zero f on ALL Goldbach primes
    f_sym = f.copy()
    f_sym[gb_pair_mask] = 0.0

    # Verify both have ZERO prime pairs
    R_half_prime = float(np.dot(f_half * isp, (f_half * isp)[::-1]))
    R_sym_prime = float(np.dot(f_sym * isp, (f_sym * isp)[::-1]))

    # Compare Selberg L^2 residuals at theta = 1/3 and theta = 1/2
    A_sel_13 = build_selberg_gy(tbl, N, max(2, int(round(N ** (1.0 / 3.0)))), "selberg_x")
    A_sel_12 = build_selberg_gy(tbl, N, max(2, int(round(N ** 0.5))), "selberg_x")

    def summarize_vector(vec: np.ndarray, name: str) -> Dict:
        m13 = eval_positivity(vec, A_sel_13, PP)
        m12 = eval_positivity(vec, A_sel_12, PP)
        # Progression max relative deviation vs real primes for q <= 20
        max_ap_rel_diff = 0.0
        for q in range(2, 21):
            for a in range(1, q):
                if math.gcd(a, q) != 1:
                    continue
                idx = np.arange(a - 1, N - 1, q)
                diff = abs(float(np.sum(vec[idx]) - np.sum(f[idx]))) / (N / tbl.phi[q])
                if diff > max_ap_rel_diff:
                    max_ap_rel_diff = diff
        # Global shifted-prime Liouville sum: sum_{n<N} vec(n) * lambda(N-n) / sum vec(n)
        psi_v = float(np.sum(vec))
        lv_rev = lv[::-1]
        global_shift_lv = float(np.dot(vec, lv_rev)) / max(1.0, psi_v)
        # N^{1/3}-rough shifted-prime band: P^-(N-n) > N^{1/3}
        z3 = int(N ** (1.0 / 3.0))
        rough_rev = (spf[::-1] > z3) & (np.arange(1, N)[::-1] > 1)
        N_13 = float(np.sum(vec[rough_rev]))
        L_13 = float(np.dot(vec[rough_rev], lv_rev[rough_rev]))
        # N^{1/4}-rough shifted-prime decomposition by Omega(N-n) = 1, 2, 3
        z4 = int(N ** 0.25)
        rough4_rev = (spf[::-1] > z4) & (np.arange(1, N)[::-1] > 1)
        ob_rev = ob[::-1]
        w_om1 = float(np.sum(vec[rough4_rev & (ob_rev == 1)]))
        w_om2 = float(np.sum(vec[rough4_rev & (ob_rev == 2)]))
        w_om3 = float(np.sum(vec[rough4_rev & (ob_rev == 3)]))
        norm_unit = S_N * N / logN
        return {
            "name": name,
            "psi": psi_v,
            "psi_rel_change": (psi_v - float(np.sum(f))) / float(np.sum(f)),
            "l2_sq": float(np.dot(vec, vec)),
            "l2_rel_change": (float(np.dot(vec, vec)) - base["f_l2_sq"]) / base["f_l2_sq"],
            "E_sel_13": m13["E_A"],
            "M_sel_13": m13["M_A"],
            "rho_sel_13": m13["rho"],
            "E_sel_12": m12["E_A"],
            "M_sel_12": m12["M_A"],
            "rho_sel_12": m12["rho"],
            "max_ap_rel_diff_q20": max_ap_rel_diff,
            "global_shift_lv_ratio": global_shift_lv,
            "N_13_norm": N_13 / norm_unit,
            "L_13_norm": L_13 / norm_unit,
            "L_13_over_N_13": L_13 / max(1e-12, N_13),
            "rough4_om1_norm": w_om1 / norm_unit,
            "rough4_om2_norm": w_om2 / norm_unit,
            "rough4_om3_norm": w_om3 / norm_unit,
        }

    # 3. Selberg parity-twisted shifted-prime measure: vec_twist(n) = f(n) * (1 + lambda(N - n))
    # Note: zero whenever N-n is prime (lambda(N-n) = -1), double whenever N-n is semiprime!
    f_twist = f * (1.0 + lv[::-1])

    # 4. Localized parity twist: ONLY twist on the N^{1/3}-rough band P^-(N-n) > N^{1/3},
    # leaving smooth shifts untouched (keeps psi, L^2, APs, and global shifted Liouville all O(1/log N)!)
    z3_loc = int(N ** (1.0 / 3.0))
    rough_rev_loc = (spf[::-1] > z3_loc) & (np.arange(1, N)[::-1] > 1)
    f_local_twist = f.copy()
    f_local_twist[rough_rev_loc] = f[rough_rev_loc] * (1.0 + lv[::-1][rough_rev_loc])

    # Verify Fourier major/minor arc shift under f_half, f_sym, and f_local_twist
    M_fft = 1 << int(math.ceil(math.log2(8 * N)))
    Q = max(2, int(round(N ** (1.0 / 3.0))))
    mask = build_major_arc_mask(M_fft, N, Q, min(float(Q), 0.45 * N / Q))
    fourier_shifts = {}
    for name, vec in [("real", f), ("half_del", f_half), ("sym_del", f_sym), ("local_twist", f_local_twist)]:
        arr = np.zeros(M_fft, dtype=np.float64)
        arr[1:N] = vec
        S_hat = np.conj(np.fft.fft(arr))
        fourier_shifts[name] = {
            "L2_M": float(np.sum(np.abs(S_hat[mask]) ** 2) / M_fft),
            "L2_m": float(np.sum(np.abs(S_hat[~mask]) ** 2) / M_fft),
        }

    return {
        "N": N,
        "S_N": S_N,
        "R_prime": base["R_prime"],
        "n_gb_ordered_pairs": n_gb_ordered,
        "frac_primes_in_gb_pairs": n_gb_ordered / max(1, int(np.sum(isp))),
        "S_N_over_logN": S_N / logN,
        "R_half_prime_check": R_half_prime,
        "R_sym_prime_check": R_sym_prime,
        "real": summarize_vector(f, "real"),
        "half_deleted": summarize_vector(f_half, "half_deleted"),
        "sym_deleted": summarize_vector(f_sym, "sym_deleted"),
        "parity_twisted": summarize_vector(f_twist, "parity_twisted"),
        "local_parity_twisted": summarize_vector(f_local_twist, "local_parity_twisted"),
        "fourier_shifts_Q_1_3": fourier_shifts,
    }


def survey_goldbach_poor_numbers(tbl: ArithmeticTables, lo: int = 99000, hi: int = 100000) -> Dict:
    """
    Scan ALL even N in [lo, hi] via fast FFT convolution to find:
      - Minimum raw prime-pair count r(N) (maximally Goldbach-poor),
      - Minimum normalized R(N) / (S(N) N),
      - Maximum raw r(N) (Goldbach-rich),
    and run full diagnostics on them!
    """
    M_fft = 1 << int(math.ceil(math.log2(2 * hi + 10)))
    p_arr = np.zeros(M_fft, dtype=np.float64)
    p_arr[1:hi] = tbl.is_prime[1:hi].astype(np.float64)
    r_all = np.rint(np.fft.irfft(np.fft.rfft(p_arr) ** 2, n=M_fft)).astype(np.int64)

    l_arr = np.zeros(M_fft, dtype=np.float64)
    l_arr[1:hi] = tbl.lam[1:hi]
    R_all = np.fft.irfft(np.fft.rfft(l_arr) ** 2, n=M_fft)

    evens = np.arange(lo, hi + 1, 2, dtype=np.int32)
    r_ev = r_all[evens]
    R_ev = R_all[evens]
    S_ev = np.array([tbl.singular_series(int(n)) for n in evens])
    norm_ev = R_ev / (S_ev * evens)

    idx_min_r = int(np.argmin(r_ev))
    idx_min_norm = int(np.argmin(norm_ev))
    idx_max_r = int(np.argmax(r_ev))

    extremes = []
    for tag, idx in [
        ("min_raw_pairs", idx_min_r),
        ("min_R_over_HL", idx_min_norm),
        ("max_raw_pairs", idx_max_r),
    ]:
        N_e = int(evens[idx])
        surg = analyze_goldbach_surgery(tbl, N_e)
        extremes.append({
            "tag": tag,
            "N": N_e,
            "r_ordered": int(r_ev[idx]),
            "R_N": float(R_ev[idx]),
            "S_N": float(S_ev[idx]),
            "R_over_HL": float(norm_ev[idx]),
            "rho_sel_12": surg["real"]["rho_sel_12"],
            "global_shift_lv": surg["real"]["global_shift_lv_ratio"],
            "L_13_over_N_13": surg["real"]["L_13_over_N_13"],
            "N_13_norm": surg["real"]["N_13_norm"],
        })
    return {
        "range": [lo, hi],
        "n_even_scanned": len(evens),
        "extremes": extremes,
    }


def run_part_2(tbl: ArithmeticTables) -> Dict:
    print("\n[Part 2] Multiplicative-Rigidity & Counterexample Contradiction Probe...")
    results = {
        "liouville_rigidity": {},
        "goldbach_surgery": {},
        "goldbach_poor_survey": {},
    }
    for N in N_GRID:
        lv_res = analyze_liouville_rigidity(tbl, N)
        gb_res = analyze_goldbach_surgery(tbl, N)
        results["liouville_rigidity"][str(N)] = lv_res
        results["goldbach_surgery"][str(N)] = gb_res
        print(
            f"  N={N:6d}: Liouville autocorr={lv_res['autocorr_actual']:+.4f} (forced {lv_res['autocorr_counterexample_forced']:+.4f}), "
            f"rank1_SV={lv_res['top_sv_energy_frac_actual']:.4f} (forced 1.0); "
            f"GB L_13/N_13: real={gb_res['real']['L_13_over_N_13']:+.4f}, "
            f"del={gb_res['half_deleted']['L_13_over_N_13']:+.4f}, "
            f"twist={gb_res['parity_twisted']['L_13_over_N_13']:+.4f} "
            f"(N_13 norm: real={gb_res['real']['N_13_norm']:.3f}, twist={gb_res['parity_twisted']['N_13_norm']:.3f})"
        )

    # Also test maximally Goldbach-poor numbers in [99000, 100000]
    survey = survey_goldbach_poor_numbers(tbl, 99000, 100000)
    results["goldbach_poor_survey"] = survey
    for ex in survey["extremes"]:
        print(
            f"  Survey {ex['tag']:15s}: N={ex['N']}, r={ex['r_ordered']}, "
            f"S(N)={ex['S_N']:.4f}, R/HL={ex['R_over_HL']:.4f}, "
            f"rho_sel(1/2)={ex['rho_sel_12']:.3f}, L_13/N_13={ex['L_13_over_N_13']:+.4f}"
        )
    return results


# =============================================================================
# Main Driver
# =============================================================================

def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("Candidate Law 3: Exact L^2 Positivity Law, Bilinear/Weighted Proxies & Rigidity")
    print("=" * 78)

    tbl = ArithmeticTables(N_MAX_SIEVE)
    print(f"Precomputed arithmetic tables up to {N_MAX_SIEVE} in {time.time() - t0:.2f}s.")

    baselines = {str(N): tbl.goldbach_baseline(N) for N in N_GRID}
    part_1a = run_part_1a(tbl)
    part_1b = run_part_1b(tbl)
    part_1c = run_part_1c(tbl)
    part_1d = run_part_1d(tbl)
    part_1e = run_part_1e(tbl)
    part_2 = run_part_2(tbl)

    payload = {
        "metadata": {
            "N_grid": N_GRID,
            "C2_twin": C2_TWIN,
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "baselines": baselines,
        "part_1a_selberg_gy": part_1a,
        "part_1b_weighted": part_1b,
        "part_1c_bilinear_vaughan": part_1c,
        "part_1d_fourier_char": part_1d,
        "part_1e_asymmetric_holder": part_1e,
        "part_2_rigidity_probe": part_2,
    }

    out_path = Path("/home/antigravity/goldbach-research/compute/cand3_l2_positivity_results.json")
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved complete verified dataset to {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")
    print(f"Total runtime: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
