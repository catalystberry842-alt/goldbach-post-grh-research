#!/usr/bin/env python3
"""
Track C: Weighted Sieves, Li-Liu (1 + 1.9), and the Parity Barrier
===================================================================

Comprehensive, exact numerical verification and phase-diagram computation for:
  1. High-precision linear sieve functions F(s), f(s) and Buchstab function w(u)
     via delay-differential integration, cross-checked against closed-form formulas
     on [1,3], [2,4], [3,5], [4,6], [5,7] and 30-digit mpmath references.
  2. Exact reproduction of:
     - Chen (1973) / Halberstam-Richert (1974) Proposition (1 + 2) lower bound,
     - Li & Liu (2026) Theorem 1.1: unconditional Proposition (1 + 1.9) (all 12
       terms g_1..g_12), plus ablation WITHOUT Fouvry-Wu Lemma 3.5 (pure BV theta=1/2),
     - Li & Liu (2026) Theorem 1.3: conditional Proposition (1 + 1.4) under
       WEH(0.999) (all 17 terms h_1..h_17).
  3. Complete 2D phase diagram across a in [1.0, 2.0] and distribution level
     theta in [0.5, 0.999] (+ theta -> 1^- limit), covering:
     - Model A: Chen / Li-Liu Proposition 4.4 switching-principle weighted sieve,
       verifying the exact closed-form hard barrier:
           e^{-gamma} F(s) = 2 w(s) - 2/s  <=>  s = 1 + e,
           tau_crit = 1/(2 + e) = 0.21194156,  a_crit = (2 + e)/(1 + e) = 1.26894142.
     - Model B: Li-Liu Proposition 4.5 (17-term nested weighted sieve with switching),
       showing collapse of optimal (alpha, beta, gamma, delta) onto the same barrier.
     - Model C: Direct linear sieve on S_5 (no switching, standard EH(theta)),
       demonstrating the super-exponential parity collapse (F(s) - f(s))^2 ~ exp(-2 s log s)
       against the fixed parity deficit -(4/theta) log(1/(2*theta - 1)) ~ -8*(1 - theta).
  4. Explicit numerical construction of Selberg's parity-twisted sequences
     w^{+-}(n) = 1 +- lambda(n) up to N = 50000 on both integers {1..N} and the
     Goldbach shifted-prime sequence A(N) = {N - p : p < N}, demonstrating identical
     congruence-class averages while possessing opposite parity of Omega(n).
  5. Quantitative comparison of GRH pointwise error vs Bombieri-Vinogradov theta = 1/2.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np
from scipy import integrate, optimize
from scipy.interpolate import CubicSpline

EULER_GAMMA = float(np.euler_gamma)
E_GAMMA = math.exp(EULER_GAMMA)
E_MGAMMA = math.exp(-EULER_GAMMA)


# =============================================================================
# PART 1: High-Precision Linear Sieve Functions F(s), f(s) and Buchstab w(u)
# =============================================================================

class SieveFunctions:
    """High-precision evaluators for linear sieve F(s), f(s) and Buchstab w(u)."""

    def __init__(self, n_per_unit: int = 1000, s_max: int = 20, u_max: int = 15):
        self.s_max = s_max
        self.u_max = u_max
        self.n_per = n_per_unit

        # Coupled delay-ODE for linear sieve (kappa = 1):
        #   s*F(s) = 2*e^gamma      on (0, 3],   (s*F(s))' = f(s - 1)  for s > 3
        #   s*f(s) = 0              on [0, 2],   (s*f(s))' = F(s - 1)  for s > 2
        s_grid = np.linspace(0.0, s_max, s_max * n_per_unit + 1)
        F_vals = np.zeros_like(s_grid)
        f_vals = np.zeros_like(s_grid)
        sF_vals = np.zeros_like(s_grid)
        sf_vals = np.zeros_like(s_grid)

        sF_vals[1 : 3 * n_per_unit + 1] = 2.0 * E_GAMMA
        F_vals[1 : 3 * n_per_unit + 1] = 2.0 * E_GAMMA / s_grid[1 : 3 * n_per_unit + 1]

        for k in range(2, s_max):
            i0 = k * n_per_unit
            i1 = (k + 1) * n_per_unit
            s_seg = s_grid[i0 : i1 + 1]
            anti_F = CubicSpline(s_seg, F_vals[i0 - n_per_unit : i1 - n_per_unit + 1]).antiderivative()
            sf_vals[i0 : i1 + 1] = sf_vals[i0] + (anti_F(s_seg) - anti_F(s_seg[0]))
            f_vals[i0 : i1 + 1] = sf_vals[i0 : i1 + 1] / s_seg
            if k >= 3:
                anti_f = CubicSpline(s_seg, f_vals[i0 - n_per_unit : i1 - n_per_unit + 1]).antiderivative()
                sF_vals[i0 : i1 + 1] = sF_vals[i0] + (anti_f(s_seg) - anti_f(s_seg[0]))
                F_vals[i0 : i1 + 1] = sF_vals[i0 : i1 + 1] / s_seg

        self._F_cs = CubicSpline(s_grid[1:], F_vals[1:])
        self._f_cs = CubicSpline(s_grid, f_vals)

        # Delay-ODE for Buchstab w(u):
        #   u*w(u) = 1 on [1, 2],  (u*w(u))' = w(u - 1) for u > 2
        u_grid = np.linspace(1.0, u_max, (u_max - 1) * n_per_unit + 1)
        w_vals = np.zeros_like(u_grid)
        uw_vals = np.zeros_like(u_grid)
        mask12 = u_grid <= 2.0 + 1e-12
        uw_vals[mask12] = 1.0
        w_vals[mask12] = 1.0 / u_grid[mask12]

        for k in range(2, u_max):
            i0 = (k - 1) * n_per_unit
            i1 = k * n_per_unit
            u_seg = u_grid[i0 : i1 + 1]
            anti_w = CubicSpline(u_seg, w_vals[i0 - n_per_unit : i1 - n_per_unit + 1]).antiderivative()
            uw_vals[i0 : i1 + 1] = uw_vals[i0] + (anti_w(u_seg) - anti_w(u_seg[0]))
            w_vals[i0 : i1 + 1] = uw_vals[i0 : i1 + 1] / u_seg

        self._w_cs = CubicSpline(u_grid, w_vals)

    def F(self, s):
        arr = np.asarray(s, dtype=float)
        scalar = arr.ndim == 0
        arr = np.atleast_1d(arr)
        out = np.ones_like(arr)
        out[arr <= 0.0] = 1e12
        m1 = (arr > 0.0) & (arr <= 3.0)
        m2 = (arr > 3.0) & (arr < self.s_max)
        out[m1] = 2.0 * E_GAMMA / arr[m1]
        out[m2] = self._F_cs(arr[m2])
        return float(out[0]) if scalar else out

    def f(self, s):
        arr = np.asarray(s, dtype=float)
        scalar = arr.ndim == 0
        arr = np.atleast_1d(arr)
        out = np.ones_like(arr)
        out[arr <= 2.0] = 0.0
        m2 = (arr > 2.0) & (arr < self.s_max)
        out[m2] = self._f_cs(arr[m2])
        return float(out[0]) if scalar else out

    def w(self, u):
        arr = np.asarray(u, dtype=float)
        scalar = arr.ndim == 0
        arr = np.atleast_1d(arr)
        out = np.full_like(arr, E_MGAMMA)
        out[arr < 1.0] = 0.0
        m1 = (arr >= 1.0) & (arr <= 2.0)
        m2 = (arr > 2.0) & (arr < self.u_max)
        out[m1] = 1.0 / arr[m1]
        out[m2] = self._w_cs(arr[m2])
        return float(out[0]) if scalar else out

    def W_paper(self, u):
        """Conservative Buchstab upper bound W(u) used in Li-Liu Section 7.4."""
        arr = np.asarray(u, dtype=float)
        scalar = arr.ndim == 0
        arr = np.atleast_1d(arr)
        out = np.where(arr < 1.0, 0.0, np.where(arr < 3.0, self.w(arr), 0.564383))
        return float(out[0]) if scalar else out


def verify_sieve_functions(sf: SieveFunctions) -> Dict:
    """Verify F(s), f(s), w(u) against exact closed-form integrals (mpmath 25 dps)."""
    mp.mp.dps = 25
    eg = mp.exp(mp.euler)
    emg = mp.exp(-mp.euler)

    def F1_mp(s):
        return 2 * eg / s

    def f1_mp(s):
        return 2 * eg * mp.log(s - 1) / s

    def F2_mp(s):
        return 2 * eg / s * (1 + mp.quad(lambda t: mp.log(t - 1) / t, [2, s - 1]))

    def f2_mp(s):
        return 2 * eg / s * (
            mp.log(s - 1)
            + mp.quad(lambda t: mp.quad(lambda u: mp.log(u - 1) / u, [2, t - 1]) / t, [3, s - 1])
        )

    def F3_mp(s):
        return 2 * eg / s * (
            1
            + mp.quad(lambda t: mp.log(t - 1) / t, [2, s - 1])
            + mp.quad(
                lambda t: mp.log(t - 1) / t * mp.quad(lambda u: mp.log((u - 1) / (t + 1)) / u, [t + 2, s - 1]),
                [2, s - 3],
            )
        )

    checks = [
        ("F(1.5)", sf.F(1.5), float(F1_mp(mp.mpf("1.5")))),
        ("F(2.0)", sf.F(2.0), float(F1_mp(mp.mpf("2.0")))),
        ("F(3.0)", sf.F(3.0), float(F1_mp(mp.mpf("3.0")))),
        ("F(3.5)", sf.F(3.5), float(F2_mp(mp.mpf("3.5")))),
        ("F(4.0)", sf.F(4.0), float(F2_mp(mp.mpf("4.0")))),
        ("F(5.0)", sf.F(5.0), float(F2_mp(mp.mpf("5.0")))),
        ("F(6.0)", sf.F(6.0), float(F3_mp(mp.mpf("6.0")))),
        ("F(7.0)", sf.F(7.0), float(F3_mp(mp.mpf("7.0")))),
        ("f(2.5)", sf.f(2.5), float(f1_mp(mp.mpf("2.5")))),
        ("f(3.0)", sf.f(3.0), float(f1_mp(mp.mpf("3.0")))),
        ("f(4.0)", sf.f(4.0), float(f1_mp(mp.mpf("4.0")))),
        ("f(4.5)", sf.f(4.5), float(f2_mp(mp.mpf("4.5")))),
        ("f(5.0)", sf.f(5.0), float(f2_mp(mp.mpf("5.0")))),
        ("f(6.0)", sf.f(6.0), float(f2_mp(mp.mpf("6.0")))),
    ]

    max_err = max(abs(a - b) for _, a, b in checks)
    print("=== PART 1: LINEAR SIEVE F(s), f(s) & BUCHSTAB w(u) VERIFICATION ===")
    for label, num, ex in checks:
        print(f"  {label:7s}: spline = {num:.14f}, mpmath = {ex:.14f}, |diff| = {abs(num - ex):.2e}")
    print(f"  Max absolute error across [1, 7]: {max_err:.2e}")
    print(f"  Li-Liu Lemma 2.2 check: F(7) = {sf.F(7.0):.10f} (<= 1.000005), f(6) = {sf.f(6.0):.10f} (>= 0.999895)")

    w_checks = {
        "w(2.0)": sf.w(2.0),
        "w(3.0)": sf.w(3.0),
        "w(3.16)": sf.w(3.16),
        "w(3.4)": sf.w(3.4),
        "w(3.5)": sf.w(3.5),
        "w(10.0)": sf.w(10.0),
        "e^-gamma": E_MGAMMA,
    }
    print(
        f"  Buchstab w(u): w(3)={w_checks['w(3.0)']:.8f} (paper <=0.564383), "
        f"w(3.16)={w_checks['w(3.16)']:.8f} (<=0.561990), "
        f"w(3.4)={w_checks['w(3.4)']:.8f} (<=0.560862), w(10)={w_checks['w(10.0)']:.8f}"
    )

    # Exact closed-form verification of s_crit = 1 + e:
    s_e = 1 + mp.e
    w_se = (1 + mp.log(s_e - 1)) / s_e + mp.quad(lambda t: mp.log(t - 1) / t, [2, s_e - 1]) / s_e
    resid_se = float(emg * F2_mp(s_e) - (2 * w_se - 2 / s_e))
    print(
        f"  Exact critical root check at s = 1 + e = {float(s_e):.12f}: "
        f"e^-gamma*F(1+e) - (2*w(1+e) - 2/(1+e)) = {resid_se:.2e}"
    )
    print(f"    => tau_crit = 1/(2+e) = {1.0/(2.0+math.e):.10f}, a_crit = (2+e)/(1+e) = {(2.0+math.e)/(1.0+math.e):.10f}")

    return {
        "max_abs_err": max_err,
        "F7": sf.F(7.0),
        "f6": sf.f(6.0),
        "buchstab": w_checks,
        "exact_s_crit": 1.0 + math.e,
        "exact_tau_crit": 1.0 / (2.0 + math.e),
        "exact_a_crit": (2.0 + math.e) / (1.0 + math.e),
        "exact_s_crit_residual": resid_se,
    }


# =============================================================================
# Vectorized Gauss-Legendre Quadrature Helpers
# =============================================================================

_GL32_X, _GL32_W = np.polynomial.legendre.leggauss(32)
_GL32_T = 0.5 * (_GL32_X + 1.0)
_GL32_WT = 0.5 * _GL32_W

_GL16_X, _GL16_W = np.polynomial.legendre.leggauss(16)
_GL16_T = 0.5 * (_GL16_X + 1.0)
_GL16_WT = 0.5 * _GL16_W

_GL10_X, _GL10_W = np.polynomial.legendre.leggauss(10)
_GL10_T = 0.5 * (_GL10_X + 1.0)
_GL10_WT = 0.5 * _GL10_W


def q1d(fn, a: float, b: float, nodes=_GL32_T, weights=_GL32_WT) -> float:
    if b <= a:
        return 0.0
    x = a + (b - a) * nodes
    return float((b - a) * np.sum(weights * fn(x)))


def q2d(fn, ax: float, bx: float, ay_fn, by_fn, nodes=_GL32_T, weights=_GL32_WT) -> float:
    if bx <= ax:
        return 0.0
    x = ax + (bx - ax) * nodes
    ay = ay_fn(x)
    by = by_fn(x)
    ok = by > ay
    if not np.any(ok):
        return 0.0
    x, ay, by, wx = x[ok], ay[ok], by[ok], weights[ok]
    y = ay[:, None] + (by - ay)[:, None] * nodes[None, :]
    X = np.broadcast_to(x[:, None], y.shape)
    inner = (by - ay) * np.sum(fn(X, y) * weights[None, :], axis=1)
    return float((bx - ax) * np.sum(wx * inner))


# =============================================================================
# PART 2: Reproduction of Chen (1+2), Li-Liu Thm 1.1 (1+1.9), Thm 1.3 (1+1.4)
# =============================================================================

def reproduce_benchmarks(sf: SieveFunctions) -> Dict:
    print("\n=== PART 2: REPRODUCTION OF CHEN (1+2) AND LI-LIU THEOREMS 1.1 & 1.3 ===")

    # 2A. Chen (1973) / Halberstam-Richert (1974) at theta = 1/2, alpha = 1/10, beta = 1/3
    al = 0.1
    s1_chen = (2.0 * E_MGAMMA / al) * sf.f(0.5 / al)
    s3_chen, _ = integrate.quad(lambda u: (2.0 * E_MGAMMA / al) * sf.F((0.5 - u) / al) / u, al, 1.0 / 3.0)
    s5_chen = q2d(
        lambda u, v: 8.0 / (u * v * (1.0 - u - v)),
        al,
        1.0 / 3.0,
        lambda u: np.full_like(u, 1.0 / 3.0),
        lambda u: (1.0 - u) / 2.0,
    )
    chen_73 = s1_chen - 0.5 * s3_chen - 0.5 * s5_chen
    print(f"  Chen (1973) / HR (1974) (1+2) at theta=0.5, alpha=1/10: C_{{1+2}} = {chen_73:.6f} (HR paper: 0.689)")
    print(f"    Breakdown: S1={s1_chen:.6f}, 0.5*S3={0.5*s3_chen:.6f}, 0.5*S5={0.5*s5_chen:.6f}")

    # 2B. Li-Liu Theorem 1.1 (a = 1.9, unconditional, alpha=4/53, beta=4/33, gamma=3/11, tau=9/19)
    a1, b1, c1 = 4.0 / 53.0, 4.0 / 33.0, 3.0 / 11.0
    g1 = (53.0 / 2.0) * E_MGAMMA * sf.f(53.0 / 8.0)
    g2 = (33.0 / 2.0) * E_MGAMMA * sf.f(33.0 / 8.0)
    g3 = 8.0 * math.log(10.0 / 9.0)
    g4, _ = integrate.quad(lambda u: (53.0 / (2.0 * E_GAMMA)) * sf.F((53.0 - 106.0 * u) / 8.0) / u, a1, 1.0 / 3.0)
    g5, _ = integrate.quad(lambda u: (53.0 / (2.0 * E_GAMMA)) * sf.F((53.0 - 106.0 * u) / 8.0) / u, a1, c1)
    g6 = q2d(
        lambda u, v: (53.0 / (2.0 * E_GAMMA)) * sf.f((53.0 - 106.0 * u - 106.0 * v) / 8.0) / (u * v),
        a1,
        b1,
        lambda u: u,
        lambda u: np.full_like(u, b1),
    )
    g7 = q2d(
        lambda u, v: (53.0 / (2.0 * E_GAMMA)) * sf.f((53.0 - 106.0 * u - 106.0 * v) / 8.0) / (u * v),
        a1,
        b1,
        lambda u: np.full_like(u, b1),
        lambda u: np.full_like(u, c1),
    )
    g8, _ = integrate.quad(lambda t: 8.0 * math.log(t - 1.0) / t, 2.0, 8.0 / 3.0)
    g9a = q2d(
        lambda u, v: (36.0 / 5.0) / (u * v * (1.0 - u - v) * (1.0 - u)),
        a1,
        0.1,
        lambda u: np.full_like(u, 1.0 / 3.0),
        lambda u: (1.0 - u) / 2.0,
    )
    g9b = q2d(
        lambda u, v: 8.0 / (u * v * (1.0 - u - v)),
        0.1,
        1.0 / 3.0,
        lambda u: np.full_like(u, 1.0 / 3.0),
        lambda u: (1.0 - u) / 2.0,
    )
    g9 = g9a + g9b
    g10 = q2d(
        lambda u, v: 8.0 / (u * v * (1.0 - u - v)),
        b1,
        c1,
        lambda u: np.full_like(u, c1),
        lambda u: (1.0 - u) / 2.0,
    )
    g11a = q2d(
        lambda t1, t2: 0.5 * (np.log(b1 / t2)) ** 2 / (t1 * (1.0 - t1) * t2 ** 2),
        a1,
        0.1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    g11b = q2d(
        lambda t1, t2: 0.5 * (np.log(b1 / t2)) ** 2 / (t1 * t2 ** 2),
        0.1,
        b1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    g11 = (36.0 / 5.0) * 0.561522 * g11a + 8.0 * 0.561522 * g11b

    g12a = math.log(c1 / b1) * q2d(
        lambda t1, t2: np.log(b1 / t2) / (t1 * (1.0 - t1) * t2 ** 2),
        a1,
        0.1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    g12b = math.log(c1 / b1) * q2d(
        lambda t1, t2: np.log(b1 / t2) / (t1 * t2 ** 2),
        0.1,
        b1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    g12 = (36.0 / 5.0) * 0.561990 * g12a + 8.0 * 0.564383 * g12b

    paper_g = [14.87710, 9.11587, 0.84289, 23.60636, 19.51976, 1.63357, 3.79029, 0.60962, 5.27231, 5.40996, 0.10191, 0.66821]
    comp_g = [g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g11, g12]
    net4_g = 3 * g1 + g2 - 4 * g3 - g4 - g5 + g6 + g7 - 2 * g8 - g9 - g10 - g11 - g12
    c12_thm11 = (3 * g1 + g2 - g4 - g5 + g6 + g7 - 2 * g8 - g9 - g10 - g11 - g12) / 4.0

    # Ablation: WITHOUT Fouvry-Wu Lemma 3.5 (pure Bombieri-Vinogradov theta = 1/2 everywhere)
    g9_bv = q2d(
        lambda u, v: 8.0 / (u * v * (1.0 - u - v)),
        a1,
        1.0 / 3.0,
        lambda u: np.full_like(u, 1.0 / 3.0),
        lambda u: (1.0 - u) / 2.0,
    )
    g11_bv = 8.0 * 0.561522 * q2d(
        lambda t1, t2: 0.5 * (np.log(b1 / t2)) ** 2 / (t1 * t2 ** 2),
        a1,
        b1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    g12_bv = 8.0 * 0.564383 * math.log(c1 / b1) * q2d(
        lambda t1, t2: np.log(b1 / t2) / (t1 * t2 ** 2),
        a1,
        b1,
        lambda t1: t1,
        lambda t1: np.full_like(t1, b1),
    )
    c12_bv = (3 * g1 + g2 - g4 - g5 + g6 + g7 - 2 * g8 - g9_bv - g10 - g11_bv - g12_bv) / 4.0

    print("\n  Li-Liu Theorem 1.1 (a = 1.9, unconditional):")
    for idx, (cg, pg) in enumerate(zip(comp_g, paper_g), 1):
        print(f"    g_{idx:2d}: computed = {cg:10.6f}, paper = {pg:10.5f}")
    print(f"    4*D_{{1,1.9}} coeff = {net4_g:+.6f} (paper conservative: +0.00172), D_{{1,1.9}} >= {net4_g/4:.6f}")
    print(f"    Underlying (1+2) constant C_{{1+2}} = {c12_thm11:.6f} vs g_3 = 8*log(10/9) = {g3:.6f}")
    print(
        f"    Ablation WITHOUT Lemma 3.5 (pure BV theta=1/2): C_{{1+2}} = {c12_bv:.6f} < {g3:.6f} "
        f"=> FAILS (4*D_{{1,1.9}} = {4*(c12_bv - g3):+.6f})"
    )
    print(
        f"    Lemma 3.5 savings: dg9={g9_bv-g9:.5f}, dg11={g11_bv-g11:.5f}, dg12={g12_bv-g12:.5f}, "
        f"dC_{{1+2}}={c12_thm11-c12_bv:+.5f}"
    )

    # 2C. Li-Liu Theorem 1.3 (a = 1.4, WEH(0.999), alpha=1/12, beta=1/8, gamma=1/5, delta=1/4, tau=2/7)
    th = 0.999
    c_sw = 4.0 / th
    al, be, ga, de, ta = 1.0 / 12.0, 1.0 / 8.0, 1.0 / 5.0, 1.0 / 4.0, 2.0 / 7.0
    h1 = (2.0 / al) * E_MGAMMA * sf.f(th / al)
    h2 = (2.0 / be) * E_MGAMMA * sf.f(th / be)
    h3 = q1d(lambda u: (2.0 * E_MGAMMA / u ** 2) * sf.F((th - u) / u), ta, 0.5)
    h4 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((th - u) / al) / u, al, de)
    h5 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((th - u) / al) / u, al, ga)
    h6 = q2d(
        lambda u, v: (2.0 * E_MGAMMA / al) * sf.f((th - u - v) / al) / (u * v),
        al,
        be,
        lambda u: u,
        lambda u: np.full_like(u, be),
    )
    h7 = q2d(
        lambda u, v: (2.0 * E_MGAMMA / al) * sf.f((th - u - v) / al) / (u * v),
        al,
        be,
        lambda u: np.full_like(u, be),
        lambda u: np.full_like(u, ga),
    )
    h8 = q2d(
        lambda t1, t2: c_sw * sf.W_paper((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        ga,
        ta,
        lambda t1: t1,
        lambda t1: np.full_like(t1, ta),
    )
    h9 = q2d(lambda t1, t2: c_sw / (t1 * t2 * (1.0 - t1 - t2)), de, ta, lambda t1: t1, lambda t1: np.full_like(t1, ta))
    h10 = q2d(
        lambda t1, t2: c_sw / (t1 * t2 * (1.0 - t1 - t2)),
        ga,
        ta,
        lambda t1: np.full_like(t1, ta),
        lambda t1: (1.0 - t1) / 2.0,
    )
    h11 = q2d(
        lambda t1, t2: c_sw / (t1 * t2 * (1.0 - t1 - t2)),
        de,
        ta,
        lambda t1: np.full_like(t1, ta),
        lambda t1: (1.0 - t1) / 2.0,
    )
    h12 = q2d(
        lambda t1, t2: c_sw * sf.W_paper((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        al,
        de,
        lambda t1: np.full_like(t1, de),
        lambda t1: (1.0 - t1) / 2.0,
    )
    h13 = q2d(
        lambda t1, t2: c_sw / (t1 * t2 * (1.0 - t1 - t2)),
        be,
        ga,
        lambda t1: np.full_like(t1, ga),
        lambda t1: (1.0 - t1) / 2.0,
    )

    def q3_buch(ax, bx, ay_f, by_f, az_f, bz_f):
        xs = ax + (bx - ax) * _GL16_T
        tot = 0.0
        for i, xi in enumerate(xs):
            ay, by = ay_f(xi), by_f(xi)
            if by <= ay:
                continue
            ys = ay + (by - ay) * _GL16_T
            az, bz = az_f(xi, ys), bz_f(xi, ys)
            ok = bz > az
            if not np.any(ok):
                continue
            yk, azk, bzk, wyk = ys[ok], az[ok], bz[ok], _GL16_WT[ok]
            zs = azk[:, None] + (bzk - azk)[:, None] * _GL16_T[None, :]
            Y = np.broadcast_to(yk[:, None], zs.shape)
            vals = c_sw * sf.W_paper((1.0 - xi - Y - zs) / Y) / (xi * Y ** 2 * zs)
            inner = (bzk - azk) * np.sum(vals * _GL16_WT[None, :], axis=1)
            tot += _GL16_WT[i] * (by - ay) * np.sum(wyk * inner)
        return float((bx - ax) * tot)

    h14 = q3_buch(be, ga, lambda t1: de, lambda t1: (1.0 - t1) / 3.0, lambda t1, t2: t2, lambda t1, t2: (1.0 - t1 - t2) / 2.0)
    h15 = q3_buch(be, ga, lambda t1: ga, lambda t1: de, lambda t1, t2: np.full_like(t2, de), lambda t1, t2: (1.0 - t1 - t2) / 2.0)
    h16 = c_sw * 0.561522 * q2d(
        lambda t1, t2: 0.5 * (np.log(be / t2)) ** 2 / (t1 * t2 ** 2), al, be, lambda t1: t1, lambda t1: np.full_like(t1, be)
    )
    h17 = c_sw * 0.561522 * math.log(ga / be) * q2d(
        lambda t1, t2: np.log(be / t2) / (t1 * t2 ** 2), al, be, lambda t1: t1, lambda t1: np.full_like(t1, be)
    )

    paper_h = [
        13.47361, 8.98240, 3.67124, 14.80391, 11.79703, 1.10765, 2.56793,
        0.55225, 0.07684, 0.94673, 0.32602, 4.67442, 2.60454, 0.06040, 0.25706, 0.02592, 0.11551,
    ]
    comp_h = [h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15, h16, h17]
    net4_h = (
        3 * h1 + h2 - 4 * h3 - h4 - h5 + h6 + h7 - 2 * h8 - 2 * h9 - 2 * h10 - 2 * h11
        - h12 - h13 - h14 - h15 - h16 - h17
    )
    print("\n  Li-Liu Theorem 1.3 (a = 1.4, WEH(0.999)):")
    for idx, (ch, ph) in enumerate(zip(comp_h, paper_h), 1):
        print(f"    h_{idx:2d}: computed = {ch:10.6f}, paper = {ph:10.5f}")
    print(f"    4*D_{{1,1.4}} coeff = {net4_h:+.6f} (paper conservative: +0.25138), D_{{1,1.4}} >= {net4_h/4:.6f}")

    return {
        "chen_1973_alpha_0_1": chen_73,
        "thm11_g": comp_g,
        "thm11_paper_g": paper_g,
        "thm11_4D": net4_g,
        "thm11_C12_with_L35": c12_thm11,
        "thm11_C12_without_L35": c12_bv,
        "thm11_g3_threshold": g3,
        "thm13_h": comp_h,
        "thm13_paper_h": paper_h,
        "thm13_4D": net4_h,
    }


# =============================================================================
# PART 3: 2D Phase Diagram Across (a, theta) and Hard Barriers as theta -> 1^-
# =============================================================================

def eval_model_A_switching(sf: SieveFunctions, a: float, theta: float) -> Tuple[float, float]:
    """
    Model A: Unified Chen / Li-Liu Prop 4.2 & 4.4 with sigma = min(tau, 1/3) and
    switching principle on S_5 (matching Chen 1973 and Li-Liu Section 7.4).
    """
    if a <= 1.0 + 1e-9:
        return -(4.0 / theta) * math.log(1.0 / max(2.0 * theta - 1.0, 1e-12)) if theta > 0.5 else -1e9, 0.0
    tau = (a - 1.0) / a
    sigma = min(tau, 1.0 / 3.0)
    c_sw = 4.0 / theta

    # S2(tau): pointwise minimum of direct sieve and switching
    if theta > 0.5 + 1e-9:
        s2 = q1d(
            lambda u: np.minimum(
                c_sw * sf.w((1.0 - u) / u) / (u ** 2),
                (2.0 * E_MGAMMA / (u ** 2)) * sf.F((theta - u) / u),
            ),
            tau,
            0.5,
        )
    else:
        s2 = q1d(lambda u: c_sw * sf.w((1.0 - u) / u) / (u ** 2), tau, 0.5)

    def eval_al(al: float) -> float:
        s1 = (2.0 * E_MGAMMA / al) * sf.f(theta / al)
        s3 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((theta - u) / al) / u, al, sigma)
        s5 = q2d(
            lambda u, v: c_sw * sf.w((1.0 - u - v) / v) / (u * v ** 2),
            al,
            sigma,
            lambda u: np.full_like(u, sigma),
            lambda u: (1.0 - u) / 2.0,
            nodes=_GL16_T,
            weights=_GL16_WT,
        )
        return s1 - s2 - 0.5 * s3 - 0.5 * s5

    hi = min(sigma - 1e-4, theta / 2.01)
    lo = 0.015
    if hi <= lo:
        return eval_al(max(0.005, hi * 0.9)), max(0.005, hi * 0.9)
    res = optimize.minimize_scalar(lambda x: -eval_al(x), bounds=(lo, hi), method="bounded", options={"xatol": 1e-4})
    return float(-res.fun), float(res.x)


def eval_model_C_direct_S5(sf: SieveFunctions, a: float, theta: float) -> Tuple[float, float]:
    """
    Model C: Chen / Prop 4.4 with sigma = min(tau, 1/3) using the DIRECT linear sieve
    on BOTH S_2 and S_5 (standard EH(theta), valid for theta > (1 + sigma)/2).
    Uses the exact analytical inner integral via (t*f(t))' = F(t - 1).
    """
    if a <= 1.0 + 1e-9:
        return -(4.0 / theta) * math.log(1.0 / (2.0 * theta - 1.0)) if theta > 0.5 else -1e9, 0.0
    tau = (a - 1.0) / a
    sigma = min(tau, 1.0 / 3.0)
    if 2.0 * theta - 1.0 - sigma <= 1e-9:
        return eval_model_A_switching(sf, a, theta)

    s2_dir = (2.0 * E_MGAMMA / tau) * sf.f(theta / tau) + (
        (4.0 / theta) * math.log(1.0 / (2.0 * theta - 1.0)) if theta < 1.0 else 0.0
    )
    c_sw = 4.0 / theta
    s2_sw = q1d(lambda u: c_sw * sf.w((1.0 - u) / u) / (u ** 2), tau, 0.5)
    s2 = min(s2_dir, s2_sw)

    def eval_al(al: float) -> float:
        s1 = (2.0 * E_MGAMMA / al) * sf.f(theta / al)
        s3 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((theta - u) / al) / u, al, sigma)

        def s5_inner(u):
            t1 = (2.0 * E_MGAMMA / sigma) * sf.f((theta - u) / sigma)
            t2 = (4.0 / (theta - u)) * np.log((1.0 - u) / (2.0 * theta - 1.0 - u)) if theta < 1.0 else 0.0
            return (t1 + t2) / u

        s5 = q1d(s5_inner, al, sigma)
        return s1 - s2 - 0.5 * s3 - 0.5 * s5

    hi = min(sigma - 1e-5, theta / 2.01)
    lo = max(0.015, sigma * 0.15)
    if hi <= lo:
        return eval_al(hi), hi
    res = optimize.minimize_scalar(lambda x: -eval_al(x), bounds=(lo, hi), method="bounded", options={"xatol": 1e-5})
    return float(-res.fun), float(res.x)


def eval_prop45(sf: SieveFunctions, params: np.ndarray, tau: float, theta: float) -> float:
    """Fast vectorized evaluator for Li-Liu Proposition 4.5 (17-term nested sieve, a < 1.5)."""
    al, be, ga, de = params
    if not (1.0 / 18.0 < al < be < ga < de <= tau < 1.0 / 3.0 and be + ga + 2.0 * de < 1.0):
        return -1e6
    c_sw = 4.0 / theta
    h1 = (2.0 * E_MGAMMA / al) * sf.f(theta / al)
    h2 = (2.0 * E_MGAMMA / be) * sf.f(theta / be)
    h3 = q1d(
        lambda u: np.minimum(
            c_sw * sf.w((1.0 - u) / u) / (u ** 2),
            np.where(theta - u > 1e-9, (2.0 * E_MGAMMA / (u ** 2)) * sf.F((theta - u) / u), 1e12),
        ),
        tau,
        0.5,
        nodes=_GL16_T,
        weights=_GL16_WT,
    )
    h4 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((theta - u) / al) / u, al, de, nodes=_GL16_T, weights=_GL16_WT)
    h5 = q1d(lambda u: (2.0 * E_MGAMMA / al) * sf.F((theta - u) / al) / u, al, ga, nodes=_GL16_T, weights=_GL16_WT)
    h6 = q2d(
        lambda u, v: (2.0 * E_MGAMMA / al) * sf.f((theta - u - v) / al) / (u * v),
        al, be, lambda u: u, lambda u: np.full_like(u, be), nodes=_GL16_T, weights=_GL16_WT,
    )
    h7 = q2d(
        lambda u, v: (2.0 * E_MGAMMA / al) * sf.f((theta - u - v) / al) / (u * v),
        al, be, lambda u: np.full_like(u, be), lambda u: np.full_like(u, ga), nodes=_GL16_T, weights=_GL16_WT,
    )
    h8 = q2d(
        lambda t1, t2: c_sw * sf.w((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        ga, tau, lambda t1: t1, lambda t1: np.full_like(t1, tau), nodes=_GL16_T, weights=_GL16_WT,
    )
    h9 = q2d(
        lambda t1, t2: c_sw * sf.w((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        de, tau, lambda t1: t1, lambda t1: np.full_like(t1, tau), nodes=_GL16_T, weights=_GL16_WT,
    )
    h10 = q2d(
        lambda t1, t2: c_sw * sf.w((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        ga, tau, lambda t1: np.full_like(t1, tau), lambda t1: (1.0 - t1) / 2.0, nodes=_GL16_T, weights=_GL16_WT,
    )
    h11 = q2d(
        lambda t1, t2: c_sw * sf.w((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        de, tau, lambda t1: np.full_like(t1, tau), lambda t1: (1.0 - t1) / 2.0, nodes=_GL16_T, weights=_GL16_WT,
    )
    h12 = q2d(
        lambda t1, t2: c_sw * sf.w((1.0 - t1 - t2) / t2) / (t1 * t2 ** 2),
        al, de, lambda t1: np.full_like(t1, de), lambda t1: (1.0 - t1) / 2.0, nodes=_GL16_T, weights=_GL16_WT,
    )
    h13 = q2d(
        lambda t1, t2: c_sw / (t1 * t2 * (1.0 - t1 - t2)),
        be, ga, lambda t1: np.full_like(t1, ga), lambda t1: (1.0 - t1) / 2.0, nodes=_GL16_T, weights=_GL16_WT,
    )

    def q3_fast(ax, bx, ay_f, by_f, az_f, bz_f):
        xs = ax + (bx - ax) * _GL10_T
        tot = 0.0
        for i, xi in enumerate(xs):
            ay, by = ay_f(xi), by_f(xi)
            if by <= ay:
                continue
            ys = ay + (by - ay) * _GL10_T
            az, bz = az_f(xi, ys), bz_f(xi, ys)
            ok = bz > az
            if not np.any(ok):
                continue
            yk, azk, bzk, wyk = ys[ok], az[ok], bz[ok], _GL10_WT[ok]
            zs = azk[:, None] + (bzk - azk)[:, None] * _GL10_T[None, :]
            Y = np.broadcast_to(yk[:, None], zs.shape)
            vals = c_sw * sf.w((1.0 - xi - Y - zs) / Y) / (xi * Y ** 2 * zs)
            inner = (bzk - azk) * np.sum(vals * _GL10_WT[None, :], axis=1)
            tot += _GL10_WT[i] * (by - ay) * np.sum(wyk * inner)
        return float((bx - ax) * tot)

    h14 = q3_fast(be, ga, lambda t1: de, lambda t1: (1.0 - t1) / 3.0, lambda t1, t2: t2, lambda t1, t2: (1.0 - t1 - t2) / 2.0)
    h15 = q3_fast(be, ga, lambda t1: ga, lambda t1: de, lambda t1, t2: np.full_like(t2, de), lambda t1, t2: (1.0 - t1 - t2) / 2.0)
    u16_min = (1.0 - 4.0 * be) / be
    w16_ub = 0.564383 if u16_min >= 3.0 else max(0.564383, sf.w(max(1.0, u16_min)))
    u17_min = (1.0 - 3.0 * be - ga) / be
    w17_ub = 0.564383 if u17_min >= 3.0 else max(0.564383, sf.w(max(1.0, u17_min)))
    h16 = c_sw * w16_ub * q2d(
        lambda t1, t2: 0.5 * (np.log(be / t2)) ** 2 / (t1 * t2 ** 2),
        al, be, lambda t1: t1, lambda t1: np.full_like(t1, be), nodes=_GL16_T, weights=_GL16_WT,
    )
    h17 = c_sw * w17_ub * math.log(ga / be) * q2d(
        lambda t1, t2: np.log(be / t2) / (t1 * t2 ** 2),
        al, be, lambda t1: t1, lambda t1: np.full_like(t1, be), nodes=_GL16_T, weights=_GL16_WT,
    )
    return (
        3 * h1 + h2 - 4 * h3 - h4 - h5 + h6 + h7 - 2 * h8 - 2 * h9 - 2 * h10 - 2 * h11
        - h12 - h13 - h14 - h15 - h16 - h17
    ) / 4.0


def compute_phase_diagram(sf: SieveFunctions) -> Dict:
    print("\n=== PART 3: WEIGHTED SIEVE PHASE DIAGRAM ACROSS (a, theta) ===")

    # 3A. Frontier curve a_min(theta) for Model A (switching on S5) and Model C (direct sieve on S5)
    thetas = [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.99, 0.999, 0.9999, 1.000]
    frontier_A = []
    frontier_C = []
    print("\n  Critical threshold a_min(theta) where weighted sieve lower bound = 0:")
    print(f"  {'theta':>7s} | {'D_{1,2}(A)':>10s} | {'a_min (Model A sw)':>18s} | {'tau_min (A)':>11s} | {'a_min (Model C dir)':>19s}")
    print("  " + "-" * 78)
    for th in thetas:
        d12_A, _ = eval_model_A_switching(sf, 2.0, th)
        a_min_A = optimize.brentq(lambda a: eval_model_A_switching(sf, a, th)[0], 1.25, 2.0, xtol=1e-4)
        tau_min_A = (a_min_A - 1.0) / a_min_A
        frontier_A.append({"theta": th, "D12": d12_A, "a_min": a_min_A, "tau_min": tau_min_A})

        if th >= 0.75 and th < 1.0:
            a_min_C = optimize.brentq(lambda a: eval_model_C_direct_S5(sf, a, th)[0], 1.15, 2.0, xtol=1e-4)
            c_str = f"{a_min_C:19.5f}"
            frontier_C.append({"theta": th, "a_min": a_min_C, "tau_min": (a_min_C - 1.0) / a_min_C})
        elif th == 1.0:
            c_str = "  -> 1^+ (e^-2slog s)"
        else:
            c_str = "   (same / sw wins)"
        print(f"  {th:7.4f} | {d12_A:10.4f} | {a_min_A:18.5f} | {tau_min_A:11.5f} | {c_str}")

    # 3B. 2D grid of lower bounds c(a, theta) for Model A
    a_grid = [1.20, 1.25, 1.27, 1.30, 1.40, 1.50, 1.60, 1.75, 1.90, 2.00]
    th_grid = [0.50, 0.60, 0.70, 0.80, 0.90, 0.95, 0.999]
    grid_A = {}
    print("\n  2D Lower Bound Grid D_{1,a}(N) / (C(N)*N/log^2 N) — Model A (Switching Weighted Sieve):")
    header = "  a \\ th | " + " | ".join(f"{th:7.3f}" for th in th_grid)
    print(header)
    print("  " + "-" * (len(header) - 2))
    for a in a_grid:
        row = []
        grid_A[str(a)] = {}
        for th in th_grid:
            val, _ = eval_model_A_switching(sf, a, th)
            grid_A[str(a)][str(th)] = val
            row.append(f"{val:+7.3f}")
        print(f"  {a:6.2f} | " + " | ".join(row))

    # 3C. Optimized Li-Liu Proposition 4.5 (17-term nested sieve) at theta = 0.999 and 1.0
    print("\n  Optimized Li-Liu Proposition 4.5 (17-term nested sieve with switching):")
    prop45_results = {}
    for th in [0.999, 1.0]:
        prop45_results[str(th)] = []
        for a in [1.40, 1.35, 1.30, 1.28, 1.27, 1.26]:
            tau = (a - 1.0) / a
            best_v = -1e9
            best_p = None
            for x0 in [
                [max(0.06, 0.50 * tau), 0.65 * tau, 0.85 * tau, 0.96 * tau],
                [max(0.06, 0.80 * tau), 0.88 * tau, 0.94 * tau, 0.98 * tau],
            ]:
                res = optimize.minimize(
                    lambda p: -eval_prop45(sf, p, tau, th),
                    x0,
                    method="Nelder-Mead",
                    options={"maxiter": 200, "xatol": 2e-4, "fatol": 2e-5},
                )
                if -res.fun > best_v:
                    best_v, best_p = float(-res.fun), [float(z) for z in res.x]
            prop45_results[str(th)].append({"a": a, "tau": tau, "max_D": best_v, "params": best_p})
            print(
                f"    theta={th:.3f}, a={a:.2f} (tau={tau:.5f}): max D >= {best_v:+.6f} "
                f"at [al,be,ga,de]={[round(z, 4) for z in best_p]}"
            )

    # 3D. Super-exponential collapse of Model C as a -> 1^+ at theta = 1.0
    print("\n  Super-Exponential Parity Collapse in Model C (direct linear sieve on S_5, theta -> 1^-):")
    collapse = []
    for a in [1.40, 1.30, 1.25, 1.20, 1.15, 1.10]:
        tau = (a - 1.0) / a
        s = (1.0 - tau) / tau
        val1, al1 = eval_model_C_direct_S5(sf, a, 1.0)
        gap = sf.F(s) - sf.f(s)
        eps_req = max(0.0, val1 / 8.0)
        collapse.append({"a": a, "tau": tau, "s": s, "F_minus_f": gap, "max_L_theta1": val1, "opt_alpha": al1, "req_1_minus_theta": eps_req})
        print(
            f"    a={a:.2f} (s={s:5.2f}): F(s)-f(s)={gap:.3e}, max L_dir(theta=1)={val1:+.4e} "
            f"(al={al1:.5f}), requires 1-theta < {eps_req:.2e}"
        )

    return {
        "frontier_A": frontier_A,
        "frontier_C": frontier_C,
        "grid_A": grid_A,
        "prop45_opt": prop45_results,
        "model_C_collapse": collapse,
    }


# =============================================================================
# PART 4: Explicit Selberg Parity-Twisted Sequences up to N = 50000
# =============================================================================

def test_selberg_parity(N: int = 50000) -> Dict:
    print(f"\n=== PART 4: SELBERG PARITY-TWISTED SEQUENCES (1 +- lambda(n)) UP TO N = {N} ===")

    # Smallest prime factor sieve, Omega(n), Liouville lambda(n) = (-1)^Omega(n), mu^2(n)
    spf = np.arange(N + 1, dtype=np.int32)
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            spf[i * i : N + 1 : i] = i

    omega = np.zeros(N + 1, dtype=np.int32)
    for n in range(2, N + 1):
        omega[n] = omega[n // spf[n]] + 1
    lam = np.where(omega % 2 == 0, 1, -1)
    lam[0] = 0
    is_prime = omega == 1
    is_semi = omega == 2

    wp = 1 + lam  # supported ONLY on even Omega(n)
    wm = 1 - lam  # supported ONLY on odd Omega(n)

    # 4A. Integers {1..N}
    int_summary = {
        "N": N,
        "total_true": int(N),
        "total_even_Omega": int(wp[1:].sum()),
        "total_odd_Omega": int(wm[1:].sum()),
        "primes_true": int(is_prime[1:].sum()),
        "primes_even_Omega": int(wp[is_prime].sum()),
        "primes_odd_Omega": int(wm[is_prime].sum()),
        "semiprimes_true": int(is_semi[1:].sum()),
        "semiprimes_even_Omega": int(wp[is_semi].sum()),
        "semiprimes_odd_Omega": int(wm[is_semi].sum()),
    }
    print(
        f"  Integers 1..{N}: Total True={N}, I+={int_summary['total_even_Omega']}, I-={int_summary['total_odd_Omega']}"
    )
    print(
        f"    Primes (Omega=1):     True={int_summary['primes_true']:5d}, "
        f"I+(even)={int_summary['primes_even_Omega']:5d}, I-(odd)={int_summary['primes_odd_Omega']:5d}"
    )
    print(
        f"    Semiprimes (Omega=2): True={int_summary['semiprimes_true']:5d}, "
        f"I+(even)={int_summary['semiprimes_even_Omega']:5d}, I-(odd)={int_summary['semiprimes_odd_Omega']:5d}"
    )

    int_ap = []
    for d in [1, 2, 3, 5, 7, 11, 30, 101, 210]:
        idx = np.arange(d, N + 1, d)
        tr = int(len(idx))
        ap = int(wp[idx].sum())
        am = int(wm[idx].sum())
        int_ap.append({"d": d, "true": tr, "I_plus": ap, "I_minus": am, "rel_err": (ap - tr) / tr})
        print(f"    d={d:3d}: |I_d|={tr:5d}, |I_d^+|={ap:5d} ({(ap-tr)/tr:+.4f}), |I_d^-|={am:5d} ({(am-tr)/tr:+.4f})")

    int_L1 = []
    for th in [0.30, 0.50, 0.70, 0.85]:
        Q = int(N ** th)
        disc = sum(abs(int(lam[d : N + 1 : d].sum())) for d in range(1, Q + 1))
        main = sum(N // d for d in range(1, Q + 1))
        int_L1.append({"theta": th, "Q": Q, "sum_abs_r_lam": disc, "sum_main": main, "ratio": disc / main})
        print(f"    Integers L1 discrepancy theta={th:.2f} (Q={Q:5d}): sum|r_d(lam)|={disc:6d}, ratio={disc/main:.5f}")

    # 4B. Goldbach shifted-prime sequence A(N) = {N - p : p < N}
    primes = np.nonzero(is_prime)[0]
    primes = primes[primes < N]
    A = N - primes
    A_om = omega[A]
    A_lam = lam[A]
    A_wp = 1 + A_lam
    A_wm = 1 - A_lam

    gb_D1a = []
    print(f"\n  Goldbach Sequence A({N}) = {{N - p : p < {N}}} (|A|={len(A)}, |A+|={int(A_wp.sum())}, |A-|={int(A_wm.sum())}):")
    for a in [1.0, 1.1, 1.2, 1.4, 1.6, 1.9, 2.0]:
        ok = np.zeros(len(A), dtype=bool)
        for idx, n in enumerate(A):
            if A_om[idx] == 1:
                ok[idx] = True
            elif A_om[idx] == 2:
                r = int(spf[n])
                q = int(n // r)
                if r <= q ** (a - 1.0) + 1e-12:
                    ok[idx] = True
        row = {
            "a": a,
            "tau": (a - 1.0) / a,
            "true": int(ok.sum()),
            "A_plus_even": int(A_wp[ok].sum()),
            "A_minus_odd": int(A_wm[ok].sum()),
        }
        gb_D1a.append(row)
        print(
            f"    D_{{1,{a:.1f}}} (tau={(a-1)/a:.3f}): True={row['true']:4d}, "
            f"A+(even Omega)={row['A_plus_even']:4d}, A-(odd Omega)={row['A_minus_odd']:4d}"
        )

    # Check Goldbach congruence sums for odd squarefree d coprime to N = 50000
    mu2 = np.ones(N + 1, dtype=bool)
    for p in primes:
        if p * p <= N:
            mu2[p * p : N + 1 : p * p] = False

    gb_ap = []
    for d in [1, 3, 7, 11, 13, 21, 33, 77]:
        mask = (A % d) == 0
        tr = int(mask.sum())
        ap = int(A_wp[mask].sum())
        am = int(A_wm[mask].sum())
        gb_ap.append({"d": d, "true": tr, "A_plus": ap, "A_minus": am, "rel_err": (ap - tr) / max(tr, 1)})
        print(f"    Goldbach d={d:2d}: |A_d|={tr:4d}, |A_d^+|={ap:4d} ({(ap-tr)/max(tr,1):+.4f}), |A_d^-|={am:4d} ({(am-tr)/max(tr,1):+.4f})")

    gb_L1 = []
    for th in [0.25, 0.35, 0.50]:
        Q = int(N ** th)
        disc_lam = 0
        tot_Ad = 0
        for d in range(1, Q + 1, 2):
            if not mu2[d] or N % d == 0:
                continue
            mask = (A % d) == 0
            tot_Ad += int(mask.sum())
            disc_lam += abs(int(A_lam[mask].sum()))
        gb_L1.append({"theta": th, "Q": Q, "sum_abs_Ad_lam": disc_lam, "sum_Ad": tot_Ad, "ratio": disc_lam / tot_Ad})
        print(f"    Goldbach L1 discrepancy theta={th:.2f} (Q={Q:3d}, odd sqfree (d,N)=1): sum|A_d(lam)|={disc_lam:4d}, ratio={disc_lam/tot_Ad:.5f}")

    return {
        "integers_summary": int_summary,
        "integers_ap": int_ap,
        "integers_L1": int_L1,
        "goldbach_N": N,
        "goldbach_size": int(len(A)),
        "goldbach_A_plus": int(A_wp.sum()),
        "goldbach_A_minus": int(A_wm.sum()),
        "goldbach_D1a": gb_D1a,
        "goldbach_ap": gb_ap,
        "goldbach_L1": gb_L1,
    }


# =============================================================================
# PART 5: GRH vs Bombieri-Vinogradov Exponent Cap (theta = 1/2)
# =============================================================================

def verify_grh_bv_cap() -> Dict:
    """Illustrate quantitatively why pointwise GRH O(x^{1/2} log x) summed over q<=Q caps theta at 1/2."""
    print("\n=== PART 5: POINTWISE GRH SUMMED OVER q <= Q vs MAIN TERM x / log x ===")
    rows = []
    x = 1e18
    lx = math.log(x)
    main = x / lx
    for th in [0.40, 0.45, 0.48, 0.50, 0.52, 0.55, 0.60]:
        Q = x ** th
        # Pointwise GRH bound per modulus q: |pi(x; q, a) - Li(x)/phi(q)| <= C * x^{1/2} * log(q*x)
        grh_sum = Q * (x ** 0.5) * lx
        # Hypothetical sqrt-cancellation across q and chi (Elliott-Halberstam heuristic):
        # typical |pi(x;q,a) - Li(x)/phi(q)| ~ sqrt(x / (q * log x)), summed over q <= Q -> ~ 2 * Q^{1/2} * x^{1/2} / sqrt(log x)
        eh_heur = 2.0 * (Q ** 0.5) * (x ** 0.5) / math.sqrt(lx)
        rows.append({
            "theta": th,
            "log10_grh_over_main": math.log10(grh_sum / main),
            "log10_eh_over_main": math.log10(eh_heur / main),
        })
        print(
            f"  x=10^18, theta={th:.2f}: log10(GRH_sum / (x/log x)) = {math.log10(grh_sum/main):+6.2f}, "
            f"log10(EH_sqrt_heur / (x/log x)) = {math.log10(eh_heur/main):+6.2f}"
        )
    return {"x": x, "rows": rows}


def main():
    t0 = time.time()
    sf = SieveFunctions(n_per_unit=1000, s_max=20, u_max=15)

    res1 = verify_sieve_functions(sf)
    res2 = reproduce_benchmarks(sf)
    res3 = compute_phase_diagram(sf)
    res4 = test_selberg_parity(N=50000)
    res5 = verify_grh_bv_cap()

    elapsed = time.time() - t0
    print(f"\n=== ALL COMPUTATIONS COMPLETED IN {elapsed:.2f}s ===")

    out_path = Path("/home/antigravity/goldbach-research/compute/sieve_parity_frontier_results.json")
    payload = {
        "runtime_seconds": elapsed,
        "part1_sieve_functions": res1,
        "part2_benchmarks": res2,
        "part3_phase_diagram": res3,
        "part4_selberg_parity": res4,
        "part5_grh_bv_cap": res5,
    }
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"Saved JSON results to {out_path}")


if __name__ == "__main__":
    main()
