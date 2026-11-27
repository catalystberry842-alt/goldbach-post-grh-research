#!/usr/bin/env python3
"""
Round 3A Moonshot Investigation (gl2_kuznetsov_moonshot):
Attacking the exact TWO isolated bottlenecks left standing by Round 2:

  Bottleneck 1 (Candidate 3):
    - Sole O(1) Goldbach counterexample signature:
        L_{1/3}(N) = sum_{p < N, N-p >= 2, P^-(N-p) > N^{1/3}} lambda(N - p) < 0
      and its exact 2D symmetric partner:
        L_{1/3}^{sym}(N) = sum_{P^-(n) > N^{1/3}, P^-(N-n) > N^{1/3}} lambda(n) = P_{2,2}(N) - P_{1,1}(N)
    - Unrestricted shifted Liouville correlation:
        C_lambda(N) = (1 / pi(N)) sum_{p < N} lambda(N - p)
      across N = 1,000 .. 200,000 (standard ladder, 2^k, primorials, 2p,
      and complete scan of all 1,001 even N in [198,000, 200,000]).
    - Neutralized local-parity-twist counterexample proving C_lambda(N) = 0
      identically does NOT rule out Binary Goldbach failure.
    - Matomaki-Radziwill-Tao small-prime factorization coverage audit.

  Bottleneck 2 (Candidate 2):
    - Smooth divisor shifted convolution D_+(N) = sum_{n < N} d(n) d(N - n)
      and smoothed D_+(N; W) vs exact Ingham (1927) / Estermann (1931)
      polynomial main term M_+(N) up to N = 100,000.
    - Actual Vaughan Type II shifted bilinear convolution B(M, K; N) =
        sum_{m ~ M, k ~ K, mk < N} alpha_m beta_k Lambda(N - mk)
      (alpha = mu_{<=V} * 1, beta = Lambda, both sharp and Barban-Vehov smoothed)
      and Type II x Type II convolution B_{II,II}(N) at balanced M ~ K ~ N^{1/2}
      for N in {2000, 10000, 20000, 30030, 50000, 65536, 100000}.
    - Direct measurement of the Missing Voronoi Summation Wall:
      oscillatory exponential sum RMS |S^{osc}(a/q)| / ||f||_2 at q ~ c * N^{1/2}
      comparing smooth d(n) W(n/N) vs balanced Type II vs Lambda(n) W(n/N).
    - Direct off-diagonal Kloosterman sum cancellation audit:
      exact S(h N (k_2 - k_1) bar(k_1 k_2), u; d_1) summed over d_1 ~ D, h ~ H
      compared against Trivial, Weil, Kuznetsov+Kim-Sarnak (7/64),
      Kuznetsov+Ramanujan+Selberg+GL(2)-GRH, and ideal square-root H^{1/2}.
    - Exact bilinear dispersion variance V(D, M, K; N) across D = N^{1/4}..N^{1/2}.

All unit checks verified to machine precision. Peak RAM < 300 MB.
"""

import json
import math
import os
import resource
import time
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np

mp.mp.dps = 30

# Twin prime constant C_2 = prod_{p >= 3} (1 - 1/(p-1)^2)
C2_EXACT = 0.6601618158468695739278121100145557784326
EULER_GAMMA = float(mp.euler)
LOG2 = math.log(2.0)
ASYMP_L13_RATIO = (LOG2 - 1.0) / (1.0 + LOG2)  # -0.1812322182992825


# =============================================================================
# 0. Fast Arithmetic Sieves up to N_MAX
# =============================================================================

def build_arithmetic_tables(n_max: int) -> Dict[str, np.ndarray]:
    """Compute SPF, is_prime, omega_big (Omega), lambda, mu, Lambda, d up to n_max."""
    spf = np.arange(n_max + 1, dtype=np.int32)
    limit = int(math.isqrt(n_max))
    for i in range(2, limit + 1):
        if spf[i] == i:
            spf[i * i :: i] = np.minimum(spf[i * i :: i], i)

    is_prime = np.zeros(n_max + 1, dtype=np.bool_)
    is_prime[2:] = (spf[2:] == np.arange(2, n_max + 1, dtype=np.int32))
    primes = np.nonzero(is_prime)[0].astype(np.int32)

    omega_big = np.zeros(n_max + 1, dtype=np.int16)
    mu = np.zeros(n_max + 1, dtype=np.int8)
    mu[1] = 1
    d_cnt = np.ones(n_max + 1, dtype=np.int32)
    # Build Omega, mu, d iteratively in O(n_max)
    for n in range(2, n_max + 1):
        p = int(spf[n])
        m = n // p
        omega_big[n] = omega_big[m] + 1
        if spf[m] == p:
            mu[n] = 0
            # count power of p in n
            e = 1
            t = m
            while t % p == 0:
                t //= p
                e += 1
            d_cnt[n] = d_cnt[t] * (e + 1)
        else:
            mu[n] = -mu[m]
            d_cnt[n] = d_cnt[m] * 2

    lam = np.where((omega_big & 1) == 0, 1, -1).astype(np.int8)
    lam[0] = 0

    von_mangoldt = np.zeros(n_max + 1, dtype=np.float64)
    for p in primes:
        lp = math.log(int(p))
        pk = int(p)
        while pk <= n_max:
            von_mangoldt[pk] = lp
            pk *= int(p)

    # Set spf[1] = n_max + 1 so P^-(1) = +infty (explicitly handled when filtering n >= 2)
    spf[0] = 0
    spf[1] = n_max + 1

    return {
        "spf": spf,
        "is_prime": is_prime,
        "primes": primes,
        "omega_big": omega_big,
        "lam": lam,
        "mu": mu,
        "Lambda": von_mangoldt,
        "d": d_cnt,
    }


def singular_series_S(N: int, spf: np.ndarray) -> float:
    """Compute Hardy-Littlewood singular series S(N) = 2 C_2 prod_{p|N, p>2} (p-1)/(p-2)."""
    assert N % 2 == 0 and N >= 4
    s = 2.0 * C2_EXACT
    m = N
    while m % 2 == 0:
        m //= 2
    while m > 1:
        p = int(spf[m])
        s *= (p - 1.0) / (p - 2.0)
        while m % p == 0:
            m //= p
    return s


def prime_factorization_str(N: int, spf: np.ndarray) -> str:
    m = N
    parts = []
    while m > 1:
        p = int(spf[m])
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        parts.append(f"{p}^{e}" if e > 1 else f"{p}")
    return "*".join(parts)


def largest_prime_leq(x: int, is_prime: np.ndarray) -> int:
    for v in range(x, 1, -1):
        if is_prime[v]:
            return v
    raise ValueError("No prime found")


# =============================================================================
# 1. BOTTLENECK 1: L_{1/3}(N), 2D P_{1,1} vs P_{2,2}, Shifted Liouville C_lambda(N)
# =============================================================================

def analyze_bottleneck1_single(N: int, tbl: Dict[str, np.ndarray]) -> Dict:
    """Exact analysis of L_{1/3}(N), L_{1/3}^{sym}(N), and C_lambda(N) at even N."""
    spf = tbl["spf"]
    is_prime = tbl["is_prime"]
    primes = tbl["primes"]
    lam = tbl["lam"]
    omega_big = tbl["omega_big"]
    Lambda = tbl["Lambda"]

    z = N ** (1.0 / 3.0)
    z_int = int(math.floor(z))  # P^-(m) > N^{1/3} <=> spf[m] > z_int

    p_lt_N = primes[primes < N]
    m_arr = N - p_lt_N  # shifted primes N - p (in [1, N-2])

    pi_N = int(len(p_lt_N))
    # Unrestricted shifted Liouville C_lambda(N)
    lam_shifted = lam[m_arr]
    S_lam = int(np.sum(lam_shifted))
    C_lam = S_lam / pi_N

    # Lambda-weighted shifted Liouville (primes only, matching sum_{p<N} log(p) lambda(N-p))
    log_p = np.log(p_lt_N.astype(np.float64))
    psi_p = float(np.sum(log_p))
    C_lam_weighted = float(np.dot(log_p, lam_shifted)) / psi_p

    # 1D N^{1/3}-rough shifted primes: m = N - p >= 2 with P^-(m) > N^{1/3}
    rough_mask_ge2 = (m_arr >= 2) & (spf[m_arr] > z_int)
    m_rough = m_arr[rough_mask_ge2]
    N_13 = int(len(m_rough))
    L_13 = int(np.sum(lam[m_rough]))

    # Exact decomposition into primes P_1 and semiprimes P_2 (verify no Omega >= 3!)
    om_rough = omega_big[m_rough]
    max_om = int(np.max(om_rough)) if N_13 > 0 else 0
    assert max_om <= 2, f"Found Omega={max_om} > 2 in N^(1/3)-rough shifted primes at N={N}"
    P1 = int(np.sum(om_rough == 1))
    P2 = int(np.sum(om_rough == 2))
    assert P1 + P2 == N_13, "Exact partition P1 + P2 = N_{1/3} failed"
    assert P2 - P1 == L_13, "Exact identity P2 - P1 = L_{1/3} failed"

    # Also track m = 1 (when N-1 is prime) explicitly
    n_minus_1_prime = bool(is_prime[N - 1])
    L_13_incl_1 = L_13 + (1 if n_minus_1_prime else 0)
    N_13_incl_1 = N_13 + (1 if n_minus_1_prime else 0)

    # Full Goldbach ordered prime pairs r0(N) = #{p + q = N}
    r0 = int(np.sum(is_prime[m_arr]))
    S_N = singular_series_S(N, spf)
    hl_N = S_N * N / (math.log(N) ** 2)

    # 2D symmetric N^{1/3}-rough band: both n >= 2 and N-n >= 2 have P^- > N^{1/3}
    ns = np.arange(2, N - 1, dtype=np.int32)
    mask_2d = (spf[ns] > z_int) & (spf[N - ns] > z_int)
    ns_2d = ns[mask_2d]
    om1 = omega_big[ns_2d]
    om2 = omega_big[N - ns_2d]
    P11 = int(np.sum((om1 == 1) & (om2 == 1)))
    P12_ord = int(np.sum((om1 == 1) & (om2 == 2)))
    P21_ord = int(np.sum((om1 == 2) & (om2 == 1)))
    P22 = int(np.sum((om1 == 2) & (om2 == 2)))
    assert P12_ord == P21_ord, "Symmetry P_{1,2} = P_{2,1} failed"
    L_13_sym = int(np.sum(lam[ns_2d]))
    N_13_sym = int(len(ns_2d))
    assert L_13_sym == P22 - P11, "Exact identity L_{1/3}^{sym} = P_{2,2} - P_{1,1} failed"
    assert N_13_sym == P11 + 2 * P12_ord + P22

    # Unshifted N^{1/3}-rough benchmark on [2, N-1]
    unsh_mask = spf[2:N] > z_int
    unsh_vals = np.arange(2, N, dtype=np.int32)[unsh_mask]
    unsh_L13 = int(np.sum(lam[unsh_vals]))
    unsh_N13 = int(len(unsh_vals))
    unsh_ratio = unsh_L13 / unsh_N13

    # Unshifted coprime-to-N benchmark on [1, N-1] (explains deterministic primorial C_lam bias!)
    all_1_N = np.arange(1, N, dtype=np.int32)
    cop_N = all_1_N[np.gcd(all_1_N, N) == 1]
    unsh_cop_lam_mean = float(np.mean(lam[cop_N]))
    centered_z_cop = math.sqrt(pi_N) * (C_lam - unsh_cop_lam_mean)

    # Exact second-order finite-N integral prediction for P_1 vs P_2:
    # P_1_pred = S(N) * int_{z}^{N-z} dm / (log m * log(N-m))
    # P_2_pred = S(N) * sum_{z < q1 <= sqrt(N)} (q1-1)/(q1-2) [if q1 nmid N]
    #            * int_{q1^2}^{N-2} dm / (q1 * log(m/q1) * log(N-m))
    # Fast numerical quadrature for exact smooth Hardy-Littlewood prediction
    grid_u = np.linspace(1e-4, 1.0 - 1e-4, 400)
    m_grid = grid_u * N
    valid1 = (m_grid > z) & (N - m_grid > 2.0)
    p1_int = float(np.trapezoid(
        1.0 / (np.log(m_grid[valid1]) * np.log(N - m_grid[valid1])),
        m_grid[valid1]
    ))
    q1_primes = primes[(primes > z_int) & (primes * primes < N)]
    p2_int = 0.0
    for q1 in q1_primes:
        q1f = float(q1)
        lo = q1f * q1f
        hi = N - 2.0
        if hi <= lo:
            continue
        # 24-point midpoint rule for int_{q1^2}^{N-2} dm / (q1 * log(m/q1) * log(N-m))
        # (including prime-density factor and local singular series adjustment)
        ts = np.linspace(lo + 0.5 * (hi - lo) / 24.0, hi - 0.5 * (hi - lo) / 24.0, 24)
        local_f = 1.0 if (N % int(q1) == 0) else (q1f - 1.0) / (q1f - 2.0)
        # Note: if q1 | N, then q1 | (N-p) => q1 | p => p = q1 (at most 1 term!)
        if N % int(q1) == 0:
            continue
        integrand = 1.0 / (q1f * np.log(ts / q1f) * np.log(N - ts))
        p2_int += local_f * float(np.mean(integrand)) * (hi - lo)
    pred_ratio_finiteN = (p2_int - p1_int) / (p2_int + p1_int) if (p2_int + p1_int) > 0 else 0.0

    # MRT small-prime factorization coverage: fraction of m_arr with a prime factor in [2, N^{1/3}]
    mrt_covered_all = float(np.mean((m_arr >= 2) & (spf[m_arr] <= z_int)))
    mrt_covered_rough = float(np.mean(spf[m_rough] <= z_int))  # MUST be identically 0.0

    return {
        "N": int(N),
        "factorization": prime_factorization_str(N, spf),
        "log_N": math.log(N),
        "S_N": S_N,
        "pi_N": pi_N,
        "r0_N": r0,
        "hl_N": hl_N,
        "r0_over_hl": r0 / hl_N,
        "P1": P1,
        "P2": P2,
        "N_13": N_13,
        "L_13": L_13,
        "L13_over_N13": L_13 / N_13,
        "L13_over_N13_incl1": L_13_incl_1 / N_13_incl_1,
        "N13_over_hl": N_13 / hl_N,
        "P1_over_hl": P1 / hl_N,
        "P2_over_hl": P2 / hl_N,
        "pred_ratio_finiteN": pred_ratio_finiteN,
        "unshifted_L13_over_N13": unsh_ratio,
        "P11": P11,
        "P12_ord": P12_ord,
        "P22": P22,
        "L13_sym_over_N13_sym": L_13_sym / N_13_sym,
        "rho_2d_rough": (P12_ord + P22) / (P11 + P12_ord),
        "S_lam": S_lam,
        "C_lam": C_lam,
        "sqrt_pi_C_lam": math.sqrt(pi_N) * C_lam,
        "unshifted_coprime_lam_mean": unsh_cop_lam_mean,
        "centered_z_cop": centered_z_cop,
        "C_lam_weighted": C_lam_weighted,
        "mrt_small_prime_coverage_all": mrt_covered_all,
        "mrt_small_prime_coverage_rough": mrt_covered_rough,
    }


def scan_goldbach_poor_band(n_lo: int, n_hi: int, tbl: Dict[str, np.ndarray]) -> Dict:
    """Scan EVERY even N in [n_lo, n_hi] to find worst-case Goldbach-poor N & C_lambda stats."""
    spf = tbl["spf"]
    is_prime = tbl["is_prime"]
    primes = tbl["primes"]
    lam = tbl["lam"]
    omega_big = tbl["omega_big"]

    evens = list(range(n_lo, n_hi + 1, 2))
    r0_list = []
    r0_hl_list = []
    l13_ratio_list = []
    c_lam_list = []
    sqrt_pi_c_lam_list = []
    n13_list = []

    worst_r0 = None
    worst_r0_hl = None
    worst_l13_max = None  # closest to 0 (least negative)
    best_l13_min = None   # most negative
    max_abs_c_lam = None

    for N in evens:
        z_int = int(math.floor(N ** (1.0 / 3.0)))
        idx_end = int(np.searchsorted(primes, N, side="left"))
        p_arr = primes[:idx_end]
        m_arr = N - p_arr
        pi_N = idx_end

        c_lam = float(np.sum(lam[m_arr])) / pi_N
        r0 = int(np.sum(is_prime[m_arr]))
        S_N = singular_series_S(N, spf)
        hl_N = S_N * N / (math.log(N) ** 2)
        r0_hl = r0 / hl_N

        rough_mask = (m_arr >= 2) & (spf[m_arr] > z_int)
        m_r = m_arr[rough_mask]
        n13 = int(len(m_r))
        l13 = int(np.sum(lam[m_r]))
        l13_rat = l13 / n13

        r0_list.append(r0)
        r0_hl_list.append(r0_hl)
        l13_ratio_list.append(l13_rat)
        c_lam_list.append(c_lam)
        sqrt_pi_c_lam_list.append(math.sqrt(pi_N) * c_lam)
        n13_list.append(n13)

        rec = (N, r0, r0_hl, l13_rat, c_lam, S_N, n13, l13)
        if worst_r0 is None or r0 < worst_r0[1]:
            worst_r0 = rec
        if worst_r0_hl is None or r0_hl < worst_r0_hl[2]:
            worst_r0_hl = rec
        if worst_l13_max is None or l13_rat > worst_l13_max[3]:
            worst_l13_max = rec
        if best_l13_min is None or l13_rat < best_l13_min[3]:
            best_l13_min = rec
        if max_abs_c_lam is None or abs(c_lam) > abs(max_abs_c_lam[4]):
            max_abs_c_lam = rec

    def fmt_rec(rec):
        N, r0, r0_hl, l13_rat, c_lam, S_N, n13, l13 = rec
        return {
            "N": int(N),
            "factorization": prime_factorization_str(N, spf),
            "S_N": S_N,
            "r0_N": int(r0),
            "r0_over_hl": r0_hl,
            "N_13": int(n13),
            "L_13": int(l13),
            "L13_over_N13": l13_rat,
            "C_lam": c_lam,
        }

    arr_c = np.array(c_lam_list)
    arr_z = np.array(sqrt_pi_c_lam_list)
    arr_l13 = np.array(l13_ratio_list)
    arr_r0hl = np.array(r0_hl_list)

    # Also compute MRT shift-averaged RMS over consecutive blocks of H = 1, 10, 50, 200, 1000
    shift_avg_rms = {}
    for H in [1, 10, 50, 200, len(evens)]:
        shift_avg_rms[str(H)] = float(np.sqrt(np.mean(arr_c[:H] ** 2)))

    # Exact odd-integer Liouville Polya bias at n_hi for comparison with mean(C_lam)
    odd_m = np.arange(1, n_hi, 2, dtype=np.int32)
    L_odd_sum = int(np.sum(lam[odd_m]))
    L_odd_mean = L_odd_sum / len(odd_m)
    pi_hi = int(np.searchsorted(primes, n_hi, side="left"))
    L_odd_pred_z = math.sqrt(pi_hi) * L_odd_mean

    return {
        "band": [n_lo, n_hi],
        "count_even_N": len(evens),
        "all_L13_negative": bool(np.all(arr_l13 < 0.0)),
        "polya_odd_bias_check": {
            "N_ref": int(n_hi),
            "L_odd_sum": L_odd_sum,
            "L_odd_over_sqrtN": L_odd_sum / math.sqrt(n_hi),
            "L_odd_mean": L_odd_mean,
            "pred_sqrt_pi_C_lam_from_odd_L": L_odd_pred_z,
        },
        "L13_over_N13_stats": {
            "mean": float(np.mean(arr_l13)),
            "std": float(np.std(arr_l13)),
            "min": float(np.min(arr_l13)),
            "max": float(np.max(arr_l13)),
        },
        "C_lam_stats": {
            "mean": float(np.mean(arr_c)),
            "std": float(np.std(arr_c)),
            "rms": float(np.sqrt(np.mean(arr_c ** 2))),
            "max_abs": float(np.max(np.abs(arr_c))),
            "frac_positive": float(np.mean(arr_c > 0)),
        },
        "sqrt_pi_C_lam_stats": {
            "mean": float(np.mean(arr_z)),
            "std": float(np.std(arr_z)),
            "min": float(np.min(arr_z)),
            "max": float(np.max(arr_z)),
        },
        "r0_over_hl_stats": {
            "mean": float(np.mean(arr_r0hl)),
            "min": float(np.min(arr_r0hl)),
            "max": float(np.max(arr_r0hl)),
        },
        "shift_avg_rms_C_lam": shift_avg_rms,
        "extremes": {
            "min_r0": fmt_rec(worst_r0),
            "min_r0_over_hl": fmt_rec(worst_r0_hl),
            "max_L13_over_N13_least_negative": fmt_rec(worst_l13_max),
            "min_L13_over_N13_most_negative": fmt_rec(best_l13_min),
            "max_abs_C_lam": fmt_rec(max_abs_c_lam),
        },
    }


def adversarial_neutralized_twist_test(N: int, tbl: Dict[str, np.ndarray]) -> Dict:
    """
    Construct a strictly non-negative fake prime measure f_tilde(p) >= 0 on p < N with:
      1) R_prime(N) = 0 IDENTICALLY (Goldbach counterexample!),
      2) sum_{p < N} f_tilde(p) lambda(N - p) = 0 IDENTICALLY (exact global prime-Chowla!),
      3) Smooth/non-rough distortion epsilon(N) = O(S(N) / log N) -> 0!
    """
    spf = tbl["spf"]
    primes = tbl["primes"]
    lam = tbl["lam"]

    p_arr = primes[primes < N]
    m_arr = N - p_arr
    z_int = int(math.floor(N ** (1.0 / 3.0)))

    # Rough band: P^-(N-p) > N^{1/3} (and N-p >= 2) -> twist by (1 + lambda(N-p))
    # Also kill p = N - q for small primes q <= N^{1/3} (only O(N^{1/3}) primes)
    is_prime_shift = tbl["is_prime"][m_arr]
    rough_mask = (m_arr >= 2) & (spf[m_arr] > z_int)
    small_prime_shift = is_prime_shift & (~rough_mask)

    w = np.ones(len(p_arr), dtype=np.float64)
    w[rough_mask] = 1.0 + lam[m_arr[rough_mask]].astype(np.float64)  # 0 on primes, 2 on semiprimes!
    w[small_prime_shift] = 0.0  # kill the O(N^{1/3}) primes q <= N^{1/3}

    # Current global sum sum w(p) lambda(N-p)
    lam_f = lam[m_arr].astype(np.float64)
    excess = float(np.dot(w, lam_f))

    # Compensate ONLY on smooth composite shifts (neither rough nor prime) via w -> 1 - eps * lam
    smooth_comp_mask = (~rough_mask) & (~is_prime_shift)
    n_smooth = int(np.sum(smooth_comp_mask))
    # Change in sum w * lam is -eps * sum_{smooth_comp} lam^2 = -eps * n_smooth
    eps_comp = excess / n_smooth
    assert abs(eps_comp) < 1.0, f"Compensation |eps|={abs(eps_comp)} >= 1!"
    w[smooth_comp_mask] = 1.0 - eps_comp * lam_f[smooth_comp_mask]

    # Verify all properties
    min_w = float(np.min(w))
    goldbach_sum = float(np.sum(w[is_prime_shift]))
    global_c_lam = float(np.dot(w, lam_f)) / float(np.sum(w))
    rough_l13_ratio = float(np.dot(w[rough_mask], lam_f[rough_mask])) / float(np.sum(w[rough_mask]))
    rel_mass_change = (float(np.sum(w)) - len(p_arr)) / len(p_arr)

    assert min_w >= -1e-15
    assert abs(goldbach_sum) < 1e-12
    assert abs(global_c_lam) < 1e-14

    return {
        "N": int(N),
        "S_N": singular_series_S(N, spf),
        "epsilon_smooth_compensation": eps_comp,
        "eps_times_logN_over_S": eps_comp * math.log(N) / singular_series_S(N, spf),
        "min_weight": min_w,
        "fake_Goldbach_count": goldbach_sum,
        "fake_global_C_lam": global_c_lam,
        "fake_rough_L13_over_N13": rough_l13_ratio,
        "rel_total_prime_mass_change": rel_mass_change,
    }


# =============================================================================
# 2. BOTTLENECK 2A: Smooth Divisor Shifted Convolution D_+(N) vs Estermann
# =============================================================================

def estermann_main_term_D_plus(N: int, spf: np.ndarray) -> Dict[str, float]:
    """
    Exact Ingham (1927) / Estermann (1931) polynomial main term for
      D_+(N) = sum_{n=1}^{N-1} d(n) d(N - n) = M_+(N) + E_+(N),
    derived from F(s) = sigma_{1-s}(N) / zeta(s) at s = 2:
      M_+(N) = N * [ S0 * ((log N + 2*gamma - 1)^2 + 1 - pi^2/6)
                   - 4 * S1 * (log N + 2*gamma - 1) + 4 * S2 ],
    where S_k = sum_{q>=1} c_q(N) (log q)^k / q^2 = (-1)^k F^{(k)}(2).
    """
    # Exact divisors of N
    divs = [1]
    m = N
    while m > 1:
        p = int(spf[m])
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        new_divs = []
        pk = 1
        for _ in range(e + 1):
            for dv in divs:
                new_divs.append(dv * pk)
            pk *= p
        divs = new_divs

    # Derivatives of g(s) = sigma_{1-s}(N) = sum_{d|N} d^{1-s} at s = 2
    g0 = mp.mpf(0)
    g1 = mp.mpf(0)
    g2 = mp.mpf(0)
    for d in divs:
        inv_d = mp.mpf(1) / d
        ld = mp.log(d)
        g0 += inv_d
        g1 -= inv_d * ld
        g2 += inv_d * ld * ld

    # Derivatives of h(s) = 1 / zeta(s) at s = 2
    z0 = mp.zeta(2)
    z1 = mp.zeta(2, derivative=1)
    z2 = mp.zeta(2, derivative=2)
    h0 = 1 / z0
    h1 = -z1 / (z0 ** 2)
    h2 = (2 * z1 ** 2 - z0 * z2) / (z0 ** 3)

    # F = g * h => S0 = F(2), S1 = -F'(2), S2 = F''(2)
    S0 = g0 * h0
    S1 = -(g1 * h0 + g0 * h1)
    S2 = g2 * h0 + 2 * g1 * h1 + g0 * h2

    logN = mp.log(N)
    gam = mp.euler
    pi2_6 = (mp.pi ** 2) / 6
    A = logN + 2 * gam - 1

    c2 = float(S0)
    c1 = float(S0 * (4 * gam - 2) - 4 * S1)
    c0 = float(S0 * ((2 * gam - 1) ** 2 + 1 - pi2_6) - 4 * (2 * gam - 1) * S1 + 4 * S2)
    M_plus = float(N * (S0 * (A ** 2 + 1 - pi2_6) - 4 * S1 * A + 4 * S2))

    # Also compute exact Estermann main term for smoothed weight W(u) = 30 u^2 (1 - u)^2
    # Wait: int_0^1 30 u^2 (1-u)^2 du = 1.
    # Let's compute exact Beta moments:
    # I0 = 1
    # I1 = int_0^1 30 u^2 (1-u)^2 log(u) du = psi(3) - psi(6) = (1 + 1/2) - (1 + 1/2 + 1/3 + 1/4 + 1/5) = -47/60
    # I11 = int_0^1 30 u^2 (1-u)^2 log(u) log(1-u) du = (psi(3)-psi(6))^2 - psi'(6)
    #     Wait: d^2/da db [Gamma(3+a)Gamma(3+b)/Gamma(6+a+b)] / [Gamma(3)^2/Gamma(6)] at a=b=0
    #     = (psi(3)-psi(6))^2 - psi'(6)!
    psi3 = mp.digamma(3)
    psi6 = mp.digamma(6)
    psi1_6 = mp.polygamma(1, 6)
    I1 = psi3 - psi6
    I11 = I1 ** 2 - psi1_6
    # int_0^1 W(u) (L + log u)(L + log(1-u)) du = L^2 + 2 I1 L + I11
    # with L = log N + 2*gamma - 2*log q
    L0 = logN + 2 * gam
    M_smooth = float(N * (
        S0 * (L0 ** 2 + 2 * I1 * L0 + I11)
        - 4 * S1 * (L0 + I1)
        + 4 * S2
    ))

    return {
        "sigma_minus1": float(g0),
        "c2": c2,
        "c1": c1,
        "c0": c0,
        "M_plus": M_plus,
        "M_smooth_W30": M_smooth,
    }


def analyze_smooth_divisor_convolution(N_list: List[int], tbl: Dict[str, np.ndarray]) -> List[Dict]:
    d = tbl["d"]
    spf = tbl["spf"]
    results = []
    for N in N_list:
        d_arr = d[1:N].astype(np.float64)
        D_plus = float(np.dot(d_arr, d_arr[::-1]))

        # Smoothed version with W(u) = 30 u^2 (1-u)^2 (C^1 vanishing to order 2 at endpoints)
        u = np.arange(1, N, dtype=np.float64) / N
        W = 30.0 * (u ** 2) * ((1.0 - u) ** 2)
        D_smooth = float(np.dot(d_arr * W, d_arr[::-1]))

        est = estermann_main_term_D_plus(N, spf)
        err_sharp = D_plus - est["M_plus"]
        err_smooth = D_smooth - est["M_smooth_W30"]

        results.append({
            "N": int(N),
            "D_plus": D_plus,
            "M_plus_Estermann": est["M_plus"],
            "E_plus_sharp": err_sharp,
            "E_sharp_over_sqrtN": err_sharp / math.sqrt(N),
            "E_sharp_over_N23": err_sharp / (N ** (2.0 / 3.0)),
            "rel_err_sharp": err_sharp / est["M_plus"],
            "D_smooth_W30": D_smooth,
            "M_smooth_W30": est["M_smooth_W30"],
            "E_smooth_W30": err_smooth,
            "E_smooth_over_sqrtN": err_smooth / math.sqrt(N),
            "rel_err_smooth": err_smooth / est["M_smooth_W30"],
            "c2_sigma": est["c2"],
        })
    return results


# =============================================================================
# 3. BOTTLENECK 2B: Balanced Vaughan Type II Shifted Bilinear Convolution B(M, K; N)
# =============================================================================

def build_vaughan_components(N: int, U: int, V: int, tbl: Dict[str, np.ndarray],
                             smooth_bv: bool = False) -> Dict[str, np.ndarray]:
    """
    Build exact Vaughan identity Lambda(n) = A(n) + B(n) - C_pos(n) for 1 <= n < N:
      alpha_m = sum_{d|m, d<=V} mu(d) w_V(d)  (for m > V_min)
      beta_k  = Lambda(k) (1 - w_U(k))        (for k > U_min)
      C_pos(n) = sum_{mk = n, m > V_min, k > U_min} alpha_m beta_k
    where for sharp Vaughan w_U = 1_{<=U}, w_V = 1_{<=V};
    for Barban-Vehov smoothed Vaughan, w_V ramps linearly in log on [V^{1/2}, V].
    """
    mu = tbl["mu"]
    Lambda = tbl["Lambda"]

    w_U = np.zeros(N, dtype=np.float64)
    w_V = np.zeros(N, dtype=np.float64)
    if not smooth_bv:
        w_U[1 : U + 1] = 1.0
        w_V[1 : V + 1] = 1.0
    else:
        U1 = max(1, int(math.isqrt(U)))
        V1 = max(1, int(math.isqrt(V)))
        w_U[1 : U1 + 1] = 1.0
        if U > U1:
            xs = np.arange(U1 + 1, U + 1, dtype=np.float64)
            w_U[U1 + 1 : U + 1] = np.log(U / xs) / math.log(U / U1)
        w_V[1 : V1 + 1] = 1.0
        if V > V1:
            xs = np.arange(V1 + 1, V + 1, dtype=np.float64)
            w_V[V1 + 1 : V + 1] = np.log(V / xs) / math.log(V / V1)

    # A(n) = Lambda(n) w_U(n)
    A = Lambda[:N] * w_U

    # mu_w(d) = mu(d) w_V(d)
    mu_w = mu[:N].astype(np.float64) * w_V

    # alpha(m) = (mu_w * 1)(m) for all m < N
    alpha_full = np.zeros(N, dtype=np.float64)
    for d in range(1, V + 1):
        val = mu_w[d]
        if val != 0.0:
            alpha_full[d::d] += val

    # Note: alpha_full[1] = 1, and for sharp Vaughan alpha_full[2..V] = 0!
    # The Type II factor is alpha_tail = alpha_full - delta_1 = (mu_w * 1) - delta_1
    alpha_tail = alpha_full.copy()
    alpha_tail[1] -= 1.0

    # beta_tail(k) = Lambda(k) * (1 - w_U(k))
    beta_tail = Lambda[:N] * (1.0 - w_U)

    # Type I: B(n) = (mu_w * log)(n) - (A * alpha_full)(n)
    # Wait: check exact Vaughan algebra!
    #   Lambda = (mu_w * 1) * Lambda + (1 - mu_w * 1) * Lambda
    #   Since Lambda = 1 * Lambda? No: log = 1 * Lambda!
    #   So mu_w * log = (mu_w * 1) * Lambda = (delta_1 + alpha_tail) * (A + beta_tail)
    #                 = A + beta_tail + (alpha_tail * A) + (alpha_tail * beta_tail)
    #                 = Lambda + (alpha_tail * A) + (alpha_tail * beta_tail)!
    #   Therefore:
    #     Lambda = (mu_w * log) - (alpha_tail * A) - (alpha_tail * beta_tail)
    #            = A + [ (mu_w * log) - (alpha_full * A) ] - (alpha_tail * beta_tail)
    #   Wait: check A + (mu_w * log) - (delta_1 + alpha_tail) * A = (mu_w * log) - alpha_tail * A!
    #   EXACT!!
    log_arr = np.zeros(N, dtype=np.float64)
    log_arr[1:] = np.log(np.arange(1, N, dtype=np.float64))

    mu_w_conv_log = np.zeros(N, dtype=np.float64)
    for d in range(1, V + 1):
        val = mu_w[d]
        if val != 0.0:
            idx = np.arange(d, N, d)
            mu_w_conv_log[idx] += val * log_arr[idx // d]

    A_conv_alpha_full = np.zeros(N, dtype=np.float64)
    for k in range(1, U + 1):
        ak = A[k]
        if ak != 0.0:
            idx = np.arange(k, N, k)
            A_conv_alpha_full[idx] += ak * alpha_full[idx // k]

    B = mu_w_conv_log - A_conv_alpha_full

    # C_pos = alpha_tail * beta_tail (Type II)
    C_pos = np.zeros(N, dtype=np.float64)
    nz_beta = np.nonzero(beta_tail)[0]
    for k in nz_beta:
        bk = beta_tail[k]
        max_m = (N - 1) // int(k)
        if max_m >= 2:
            C_pos[int(k) * 2 : int(k) * (max_m + 1) : int(k)] += bk * alpha_tail[2 : max_m + 1]

    recon_err = float(np.max(np.abs(Lambda[1:N] - (A[1:N] + B[1:N] - C_pos[1:N]))))
    assert recon_err < 1e-11, f"Vaughan identity failed: max err = {recon_err}"

    return {
        "A": A,
        "B": B,
        "C_pos": C_pos,
        "alpha_tail": alpha_tail,
        "beta_tail": beta_tail,
        "recon_err": recon_err,
    }


def analyze_balanced_type2_bilinear(N_list: List[int], tbl: Dict[str, np.ndarray]) -> List[Dict]:
    """
    Compute exact balanced Type II shifted bilinear sum:
      B(M, K; N) = sum_{m in [M0, M1], k in [K0, K1], mk < N} alpha_m beta_k Lambda(N - mk)
    at M ~ K ~ N^{1/2} (specifically [0.5*sqrt(N), sqrt(N)] and [sqrt(N)/sqrt(2), sqrt(2)*sqrt(N)])
    and full Type II x Type II convolution, plus HL singular-series benchmark & parity-twist ratio.
    """
    Lambda = tbl["Lambda"]
    lam = tbl["lam"]
    spf = tbl["spf"]
    out = []

    for N in N_list:
        U = int(round(N ** (1.0 / 3.0)))
        V = U
        v_sharp = build_vaughan_components(N, U, V, tbl, smooth_bv=False)
        v_bv = build_vaughan_components(N, U, V, tbl, smooth_bv=True)

        S_N = singular_series_S(N, spf)
        Lam_N = Lambda[1:N]
        R_goldbach = float(np.dot(Lam_N, Lam_N[::-1]))

        # Full Vaughan shifted convolutions against Lambda(N - n) and against self:
        # Note: R(N) = <A+B-C, J Lambda> and <A+B-C, J(A+B-C)>
        C_s = v_sharp["C_pos"][1:N]
        C_bv = v_bv["C_pos"][1:N]
        B_s = v_sharp["B"][1:N]

        conv_Cs_Lam = float(np.dot(C_s, Lam_N[::-1]))
        conv_Cbv_Lam = float(np.dot(C_bv, Lam_N[::-1]))
        conv_Cs_Cs = float(np.dot(C_s, C_s[::-1]))
        conv_Cbv_Cbv = float(np.dot(C_bv, C_bv[::-1]))
        conv_Bs_Lam = float(np.dot(B_s, Lam_N[::-1]))

        # Balanced box: m in [M0, M1], k in [K0, K1] with M0 = floor(0.5*sqrt(N)), M1 = floor(sqrt(N))
        # (so mk in [N/4, N), ALL pairs strictly < N when k <= floor((N-1)/m))
        sqN = math.sqrt(N)
        M0 = max(V + 1, int(math.floor(0.5 * sqN)))
        M1 = int(math.floor(sqN))
        K0, K1 = M0, M1

        # Also a centered dyadic box [sqN / sqrt(2), sqN * sqrt(2)] intersected with mk < N
        M0_c = max(V + 1, int(math.floor(sqN / math.sqrt(2.0))))
        M1_c = int(math.floor(sqN * math.sqrt(2.0)))

        def box_stats(alpha_arr, beta_arr, lo_m, hi_m, lo_k, hi_k):
            c_box = np.zeros(N, dtype=np.float64)
            # Only m in [lo_m, hi_m], k in [lo_k, hi_k] with mk < N
            a_slice = alpha_arr[lo_m : hi_m + 1]
            b_slice = beta_arr[lo_k : hi_k + 1]
            nz_k = np.nonzero(b_slice)[0] + lo_k
            for k in nz_k:
                bk = beta_arr[k]
                max_m = min(hi_m, (N - 1) // int(k))
                if max_m >= lo_m:
                    ms = np.arange(lo_m, max_m + 1, dtype=np.int32)
                    c_box[ms * int(k)] += bk * alpha_arr[ms]
            cb = c_box[1:N]
            val_B = float(np.dot(cb, Lam_N[::-1]))
            # Parity-twisted Lambda: Lambda_tw(n) = Lambda(n) * (1 + lambda(N - n))
            # Wait: for sum c_box(n) Lambda(N - n), replacing Lambda(N-n) by Lambda(N-n)*(1 + lambda(n))
            # tests Selberg's parity twist on n = mk!
            Lam_tw = Lam_N[::-1] * (1.0 + lam[1:N].astype(np.float64))
            val_B_parity_twist = float(np.dot(cb, Lam_tw))
            val_B_II_II = float(np.dot(cb, cb[::-1]))
            l2_sq = float(np.dot(cb, cb))
            l1 = float(np.sum(np.abs(cb)))
            # Coprime mass sum_{(n, N)=1} c_box(n)
            ns_idx = np.arange(1, N, dtype=np.int32)
            cop_mask = np.gcd(ns_idx, N) == 1
            # Naive HL prediction if every n coprime to N had E[Lambda(N-n)] = S(N) * prod?
            # Actually for balanced primes m, k > N^{1/3}, P^-(mk) > N^{1/3}, so local density is S(N)!
            # More precisely, sum c_box(n) * 1_{coprime} * (S(N)?)
            # Wait: check exact coprime sum vs actual B(M, K; N)!
            sum_cop = float(np.sum(cb[cop_mask]))
            hl_pred_semiprime = S_N * sum_cop
            # Cauchy-Schwarz Parseval bound: ||c_box||_2 * ||Lambda||_2
            cs_bound = math.sqrt(l2_sq) * math.sqrt(float(np.dot(Lam_N, Lam_N)))
            return {
                "B_MK_N": val_B,
                "B_MK_N_over_SN": val_B / (S_N * N),
                "B_MK_parity_twist": val_B_parity_twist,
                "parity_twist_ratio": val_B_parity_twist / val_B if abs(val_B) > 1e-9 else 0.0,
                "B_II_II_box": val_B_II_II,
                "hl_pred_S_times_cop": hl_pred_semiprime,
                "B_over_hl_pred": val_B / hl_pred_semiprime if abs(hl_pred_semiprime) > 1e-9 else 0.0,
                "l2_sq_c_box": l2_sq,
                "l1_c_box": l1,
                "parseval_CS_bound": cs_bound,
                "parseval_CS_over_actual": cs_bound / abs(val_B) if abs(val_B) > 1e-9 else 0.0,
            }

        box_half_sharp = box_stats(v_sharp["alpha_tail"], v_sharp["beta_tail"], M0, M1, K0, K1)
        box_half_bv = box_stats(v_bv["alpha_tail"], v_bv["beta_tail"], M0, M1, K0, K1)
        box_cent_sharp = box_stats(v_sharp["alpha_tail"], v_sharp["beta_tail"], M0_c, M1_c, M0_c, M1_c)

        # Pure balanced semiprimes m = p1, k = p2 in [0.5*sqrt(N), sqrt(N)]
        alpha_prime = tbl["is_prime"][:N].astype(np.float64)
        beta_prime_log = tbl["is_prime"][:N].astype(np.float64) * np.log(np.maximum(1, np.arange(N)))
        box_pure_semi = box_stats(alpha_prime, beta_prime_log, M0, M1, K0, K1)

        out.append({
            "N": int(N),
            "U_V": U,
            "S_N": S_N,
            "R_Goldbach": R_goldbach,
            "vaughan_recon_err_sharp": v_sharp["recon_err"],
            "vaughan_recon_err_bv": v_bv["recon_err"],
            "full_TypeII_conv_Lambda_sharp": conv_Cs_Lam,
            "full_TypeII_conv_Lambda_bv": conv_Cbv_Lam,
            "full_TypeI_conv_Lambda_sharp": conv_Bs_Lam,
            "full_TypeII_x_TypeII_sharp": conv_Cs_Cs,
            "full_TypeII_x_TypeII_bv": conv_Cbv_Cbv,
            "full_TypeII_L2sq_sharp": float(np.dot(C_s, C_s)),
            "full_TypeII_L2sq_bv": float(np.dot(C_bv, C_bv)),
            "box_half_range": [M0, M1],
            "box_half_sharp": box_half_sharp,
            "box_half_bv": box_half_bv,
            "box_centered_range": [M0_c, M1_c],
            "box_centered_sharp": box_cent_sharp,
            "box_pure_semiprime": box_pure_semi,
        })

    return out


# =============================================================================
# 4. BOTTLENECK 2C: Missing Voronoi Wall & Direct Kloosterman / Dispersion Audit
# =============================================================================

def voronoi_wall_experiment(N_list: List[int], tbl: Dict[str, np.ndarray]) -> List[Dict]:
    """
    Directly measure the Missing Voronoi Summation Wall at moduli q ~ c * sqrt(N):
    For a smooth bump W(u) = exp(-1/(u(1-u))) supported on (0, 1) (normalized max=1),
    compare the oscillatory exponential sum S^{osc}(a/q) = S(a/q) - mean_{a!=0} S(a/q)
    for prime q ~ 0.35 * sqrt(N) and q ~ 0.80 * sqrt(N) across:
      1) Automorphic divisor function d(n) * W(n/N)   [HAS Voronoi -> collapses!]
      2) Balanced Vaughan Type II c_bal(n) * W(n/N)   [NO Voronoi -> stays ~ O(1) RMS/L2!]
      3) Von Mangoldt Lambda(n) * W(n/N)              [NO Voronoi -> stays ~ O(1) RMS/L2!]
    Note: Exact Plancherel identity on Z/qZ says:
      (1/q) sum_{a=1}^{q-1} |S(a/q)|^2 = sum_{r=0}^{q-1} |T(r) - mean T|^2,
    and subtracting mean_{a!=0} S(a/q) removes the r=0 coprime spike (leaving only r in (Z/qZ)^*),
    so RMS_{a!=0} |S^{osc}(a/q)| / ||f||_2 measures the EXACT Voronoi compression factor!
    """
    is_prime = tbl["is_prime"]
    d_arr_all = tbl["d"]
    Lambda = tbl["Lambda"]
    out = []

    for N in N_list:
        u = np.arange(1, N, dtype=np.float64) / N
        # C_c^infty bump on (0, 1): W(u) = exp(-1/(4 u(1-u)) + 1)
        W = np.exp(1.0 - 0.25 / (u * (1.0 - u)))

        U = int(round(N ** (1.0 / 3.0)))
        v_s = build_vaughan_components(N, U, U, tbl, smooth_bv=False)

        # Balanced box c_bal on [0.5*sqrt(N), sqrt(N)]^2
        sqN = math.sqrt(N)
        M0 = max(U + 1, int(math.floor(0.5 * sqN)))
        M1 = int(math.floor(sqN))
        c_bal = np.zeros(N, dtype=np.float64)
        beta = v_s["beta_tail"]
        alpha = v_s["alpha_tail"]
        nz_k = np.nonzero(beta[M0 : M1 + 1])[0] + M0
        for k in nz_k:
            bk = beta[k]
            max_m = min(M1, (N - 1) // int(k))
            if max_m >= M0:
                ms = np.arange(M0, max_m + 1, dtype=np.int32)
                c_bal[ms * int(k)] += bk * alpha[ms]

        seqs = {
            "smooth_divisor_d": d_arr_all[1:N].astype(np.float64) * W,
            "balanced_TypeII": c_bal[1:N] * W,
            "full_TypeII": v_s["C_pos"][1:N] * W,
            "primes_Lambda": Lambda[1:N] * W,
        }

        rec_N = {"N": int(N), "moduli": {}}
        for label, frac in [("q_0.35_sqrtN", 0.35), ("q_0.80_sqrtN", 0.80)]:
            q_target = max(7, int(round(frac * sqN)))
            q = largest_prime_leq(q_target, is_prime)
            while N % q == 0:
                q = largest_prime_leq(q - 1, is_prime)

            mod_rec = {"q": int(q), "q_over_sqrtN": q / sqN, "sequences": {}}
            for name, f in seqs.items():
                l2 = math.sqrt(float(np.dot(f, f)))
                # Compute residue-class sums T(r) = sum_{n = r mod q} f(n) for r = 0..q-1
                # Note f[idx] corresponds to n = idx + 1
                T = np.zeros(q, dtype=np.float64)
                # Fast vectorized bincount
                r_idx = np.arange(1, N, dtype=np.int32) % q
                np.add.at(T, r_idx, f)
                # DFT of T gives S(a/q) = sum_{r=0}^{q-1} T(r) e(a r / q) = q * ifft(T)[a]
                S_all = np.fft.ifft(T) * q
                S_nz = S_all[1:]  # a = 1 .. q-1
                mean_nz = np.mean(S_nz)
                S_osc = S_nz - mean_nz  # removes r=0 spike identically!

                rms_osc = float(np.sqrt(np.mean(np.abs(S_osc) ** 2)))
                max_osc = float(np.max(np.abs(S_osc)))
                # Coherent delta-method quadratic sum at shift N:
                # Q_coh = |(1/q) sum_{a=1}^{q-1} e(-aN/q) S_osc(a/q)^2|
                # vs L^2 diagonal Q_L2 = (1/q) sum_{a=1}^{q-1} |S_osc(a/q)|^2
                a_idx = np.arange(1, q, dtype=np.float64)
                phases = np.exp(-2j * np.pi * ((a_idx * (N % q)) / q))
                Q_coh = float(np.abs(np.sum(phases * (S_osc ** 2))) / q)
                Q_L2 = float(np.sum(np.abs(S_osc) ** 2) / q)

                mod_rec["sequences"][name] = {
                    "l2_norm": l2,
                    "rms_S_osc": rms_osc,
                    "max_S_osc": max_osc,
                    "voronoi_ratio_rms_over_l2": rms_osc / l2 if l2 > 0 else 0.0,
                    "voronoi_ratio_max_over_l2": max_osc / l2 if l2 > 0 else 0.0,
                    "Q_coh": Q_coh,
                    "Q_L2": Q_L2,
                    "coh_over_L2": Q_coh / Q_L2 if Q_L2 > 0 else 0.0,
                }
            rec_N["moduli"][label] = mod_rec
        out.append(rec_N)
    return out


def kloosterman_sum_exact_batch(a_arr: np.ndarray, b_val: int, c: int) -> np.ndarray:
    """Exact Kloosterman sums S(a, b; c) for an array of a values via vectorized NumPy."""
    if c == 1:
        return np.ones(len(a_arr), dtype=np.float64)
    xs = [x for x in range(1, c) if math.gcd(x, c) == 1]
    x_np = np.array(xs, dtype=np.int64)
    inv_np = np.array([pow(x, -1, c) for x in xs], dtype=np.int64)
    a_mod = (a_arr.astype(np.int64) % c)[:, None]
    b_mod = b_val % c
    phases = (a_mod * x_np[None, :] + b_mod * inv_np[None, :]) % c
    return np.sum(np.cos((2.0 * math.pi / c) * phases), axis=1)


def compute_signed_buchstab_curve(u_points: List[float]) -> Dict[str, Dict[str, float]]:
    """
    Integrate Buchstab's DDE (u*omega(u))' = +omega(u-1) [omega=1/u on (1,2]]
    and the signed Liouville-Buchstab DDE (u*omega_lam(u))' = -omega_lam(u-1)
    [omega_lam=-1/u on (1,2]] on a fine grid h = 0.001 up to u_max.
    """
    u_max = max(u_points) + 0.05
    h = 0.001
    n_steps = int(round(u_max / h)) + 1
    us = np.arange(n_steps) * h
    om = np.zeros(n_steps, dtype=np.float64)
    om_l = np.zeros(n_steps, dtype=np.float64)
    step1 = int(round(1.0 / h))
    # Initialize on (1, 2]
    for i in range(step1 + 1, 2 * step1 + 1):
        om[i] = 1.0 / us[i]
        om_l[i] = -1.0 / us[i]
    # Trapezoidal integration of u*f(u) for u > 2
    u_om = 1.0
    u_om_l = -1.0
    for i in range(2 * step1 + 1, n_steps):
        # f(u-1) at i-step1 and i-1-step1
        u_om += 0.5 * h * (om[i - step1] + om[i - 1 - step1])
        u_om_l -= 0.5 * h * (om_l[i - step1] + om_l[i - 1 - step1])
        om[i] = u_om / us[i]
        om_l[i] = u_om_l / us[i]
    res = {}
    for u in u_points:
        idx = int(round(u / h))
        res[f"{u:.3f}"] = {
            "u": u,
            "omega": float(om[idx]),
            "omega_lambda": float(om_l[idx]),
            "ratio_omega_lam_over_omega": float(om_l[idx] / om[idx]),
        }
    return res


def kloosterman_cancellation_experiment(N_list: List[int], tbl: Dict[str, np.ndarray]) -> List[Dict]:
    """
    Directly compute the exact off-diagonal Kloosterman sum arising in bilinear dispersion:
      Sigma(k1, k2; D, H) = sum_{1 <= h <= H} sum_{d1 in [D/2, D], (d1, k1*k2)=1}
                              (1 / d1) * S(h * N * (k2 - k1) * inv(k1 * k2), u; d1)
    at balanced M = K = sqrt(N), for D ~ N^{1/3} and D ~ N^{0.40}, and compare:
      1) Actual signed |Sigma|
      2) Trivial bound (sum_{h, d1} 1)
      3) Pointwise Weil bound (sum_{h, d1} d(d1) gcd^{1/2} d1^{-1/2})
      4) Kuznetsov + Ramanujan + Selberg + GL(2)-GRH bound: K * H^{1/2}
      5) Ideal full square-root cancellation bound: H^{1/2}
    Also compute exact bilinear dispersion variance V(D, M, K; N) across D = N^{1/4}..N^{1/2}.
    """
    d_cnt = tbl["d"]
    primes = tbl["primes"]
    out = []

    for N in N_list:
        sqN = math.sqrt(N)
        M = sqN
        K = sqN
        U = int(round(N ** (1.0 / 3.0)))
        v_s = build_vaughan_components(N, U, U, tbl, smooth_bv=False)

        # Part A: Exact bilinear dispersion error across D = N^delta
        M0 = max(U + 1, int(math.floor(0.5 * sqN)))
        M1 = int(math.floor(sqN))
        alpha = v_s["alpha_tail"]
        beta = v_s["beta_tail"]

        # Precompute c_box(n) for balanced box m, k in [M0, M1]
        c_box = np.zeros(N, dtype=np.float64)
        nz_k = np.nonzero(beta[M0 : M1 + 1])[0] + M0
        for k in nz_k:
            bk = beta[k]
            max_m = min(M1, (N - 1) // int(k))
            if max_m >= M0:
                ms = np.arange(M0, max_m + 1, dtype=np.int32)
                c_box[ms * int(k)] += bk * alpha[ms]

        ns = np.arange(1, N, dtype=np.int32)
        c_nz_idx = np.nonzero(c_box)[0].astype(np.int32)
        c_nz_val = c_box[c_nz_idx]
        total_box_l1 = float(np.sum(np.abs(c_nz_val)))

        disp_rows = []
        for delta in [0.25, 1.0 / 3.0, 0.40, 0.45, 0.50]:
            D_hi = max(4, int(round(N ** delta)))
            D_lo = max(2, D_hi // 2)
            # Compute sum_{n = N mod d} c_box(n) - (1/phi(d)) sum_{(n,d)=1} c_box(n)
            # for all d in [D_lo, D_hi] with (d, N) = 1
            err_sum_smooth = 0.0
            err_sum_mu = 0.0
            var_sum = 0.0
            n_mod = 0
            for d_mod in range(D_lo, D_hi + 1):
                if math.gcd(d_mod, N) != 1:
                    continue
                n_mod += 1
                # Direct arithmetic progression sum n = N mod d_mod (starting from N % d_mod)
                r = N % d_mod
                ap_sum = float(np.sum(c_box[r:N:d_mod])) if r > 0 else float(np.sum(c_box[d_mod:N:d_mod]))
                # Exact coprime sum: sum_{(n, d_mod)=1} c_box(n) via inclusion-exclusion on prime factors of d_mod
                # Fast exact via gcd on nonzero entries
                cop_sum = float(np.sum(c_nz_val[np.gcd(c_nz_idx, d_mod) == 1]))
                # Euler totient phi(d_mod)
                phi_d = d_mod
                t = d_mod
                while t > 1:
                    p = int(tbl["spf"][t])
                    phi_d = (phi_d // p) * (p - 1)
                    while t % p == 0:
                        t //= p
                disc = ap_sum - cop_sum / phi_d
                err_sum_smooth += disc
                err_sum_mu += int(tbl["mu"][d_mod]) * disc
                var_sum += disc * disc

            rms_disc = math.sqrt(var_sum / max(1, n_mod))
            disp_rows.append({
                "delta": delta,
                "D_range": [D_lo, D_hi],
                "num_coprime_moduli": n_mod,
                "signed_err_smooth_eta1": err_sum_smooth,
                "signed_err_mu": err_sum_mu,
                "abs_err_smooth_over_L1": abs(err_sum_smooth) / total_box_l1 if total_box_l1 > 0 else 0.0,
                "abs_err_mu_over_L1": abs(err_sum_mu) / total_box_l1 if total_box_l1 > 0 else 0.0,
                "L2_dispersion_sqrtV": math.sqrt(var_sum),
                "rms_per_modulus": rms_disc,
            })

        # Part B: Exact off-diagonal Kloosterman sum Sigma(k1, k2; D, H)
        # Pick 10 concrete pairs of primes (k1, k2) near sqrt(N), u = 1
        k_cands = primes[(primes >= int(0.50 * sqN)) & (primes <= int(1.50 * sqN))]
        k_cands = [int(p) for p in k_cands if N % int(p) != 0]
        assert len(k_cands) >= 6, f"Need >=6 prime candidates near sqrt({N}), got {len(k_cands)}"
        pairs = []
        for i in range(len(k_cands)):
            for j in range(i + 1, len(k_cands)):
                pairs.append((k_cands[i], k_cands[j]))
                if len(pairs) >= 10:
                    break
            if len(pairs) >= 10:
                break

        klo_rows = []
        for delta_k in [1.0 / 3.0, 0.40, 0.45]:
            D_hi = max(8, int(round(N ** delta_k)))
            D_lo = max(4, D_hi // 2)
            # True Poisson dual length H = max(2, ceil(D_hi^2 / M))
            H = max(3, int(math.ceil((D_hi * D_hi) / M)))
            u_val = 1
            h_vec = np.arange(1, H + 1, dtype=np.int64)

            actual_vals = []
            weil_vals = []
            triv_vals = []
            for (k1, k2) in pairs:
                r_lvl = k1 * k2
                diff = k2 - k1
                sig = 0.0
                weil = 0.0
                triv = 0.0
                for d1 in range(D_lo, D_hi + 1):
                    if math.gcd(d1, r_lvl) != 1:
                        continue
                    inv_r = pow(r_lvl % d1, -1, d1)
                    base_a = (N * diff * inv_r) % d1
                    a_vec = (h_vec * base_a) % d1
                    ks_vec = kloosterman_sum_exact_batch(a_vec, u_val, d1)
                    sig += float(np.sum(ks_vec)) / d1
                    div_d1 = int(d_cnt[d1])
                    # gcd(a_h, u_val=1, d1) == 1 identically!
                    weil += H * (div_d1 * math.sqrt(d1)) / d1
                    # Exact trivial bound per term is phi(d1)/d1
                    phi_d1 = d1
                    t = d1
                    while t > 1:
                        p = int(tbl["spf"][t])
                        phi_d1 = (phi_d1 // p) * (p - 1)
                        while t % p == 0:
                            t //= p
                    triv += H * (phi_d1 / d1)
                actual_vals.append(abs(sig))
                weil_vals.append(weil)
                triv_vals.append(triv)

            rms_actual = float(np.sqrt(np.mean(np.array(actual_vals) ** 2)))
            mean_actual = float(np.mean(actual_vals))
            mean_weil = float(np.mean(weil_vals))
            mean_triv = float(np.mean(triv_vals))
            ideal_sqrt = math.sqrt(H)
            kuz_gl2_grh = K * math.sqrt(H)  # sqrt(r) * H^{1/2}

            klo_rows.append({
                "delta": delta_k,
                "D_range": [D_lo, D_hi],
                "H_dual": H,
                "num_pairs": len(pairs),
                "mean_abs_Sigma_actual": mean_actual,
                "rms_Sigma_actual": rms_actual,
                "mean_trivial_bound": mean_triv,
                "mean_Weil_bound": mean_weil,
                "Kuznetsov_GL2_GRH_scale_K_sqrtH": kuz_gl2_grh,
                "ideal_sqrt_H": ideal_sqrt,
                "actual_over_trivial": rms_actual / mean_triv,
                "actual_over_Weil": rms_actual / mean_weil,
                "actual_over_ideal_sqrtH": rms_actual / ideal_sqrt,
                "Kuznetsov_GL2_GRH_over_actual": kuz_gl2_grh / rms_actual if rms_actual > 0 else 0.0,
            })

        out.append({
            "N": int(N),
            "box_L1": total_box_l1,
            "dispersion_sweep": disp_rows,
            "kloosterman_audit": klo_rows,
        })

    return out


# =============================================================================
# 5. Exact Theoretical Exponent Budget Summary Table (No Fudging!)
# =============================================================================

def compute_exact_exponent_table() -> Dict:
    """
    Verify symbolically/numerically every critical exponent for:
      B_{II,I}(M, K, D; N) with M = N^mu, K = N^{1-mu}, D = N^delta (mu >= 1/2),
    specifically at balanced mu = 1/2 (M = K = N^{1/2}) and target delta = 1/2.
    """
    mu = 0.5
    delta_target = 0.5
    theta_KS = 7.0 / 64.0  # Kim-Sarnak 2003

    # Target for |E| inside |B|^2 <= M |E| is M K^2 = N^{2 - mu} = N^{1.5}
    target_E = 2.0 - mu  # 1.5

    # 1. Trivial Poisson in m (non-factorable d): |E| = D^2 K^2 = N^{2 - 2mu + 2delta}
    #    Beats target iff 2delta < mu => delta_max = mu/2 = 0.25
    exp_E_triv_poisson = (2.0 - 2.0 * mu) + 2.0 * delta_target  # 2.0 vs 1.5
    # 2. Pointwise Weil on S(hr, u; d1): |E| = D^{3/2} K^2 = N^{2 - 2mu + 1.5 delta}
    #    Beats target iff 1.5 delta < mu => delta_max = 2mu/3 = 1/3
    exp_E_weil = (2.0 - 2.0 * mu) + 1.5 * delta_target  # 1.75 vs 1.5
    # 3. Kuznetsov + Kim-Sarnak on Gamma_0(k1 k2) (smooth eta_d):
    #    |E| = (NK)^{theta_KS} * (M^{1/2} K^3 + D K^2)
    #    Exponents: (2-mu)*theta_KS + max(3 - 2.5 mu, 2 - 2mu + delta)
    exp_E_kuz_KS = (2.0 - mu) * theta_KS + max(3.0 - 2.5 * mu, 2.0 - 2.0 * mu + delta_target)
    # 4. Kuznetsov + Ramanujan (theta=0) + Selberg EVC on Gamma_0(k1 k2):
    #    |E| = M^{1/2} K^3 + D K^2 => max(1.75, 1.5) = 1.75
    exp_E_kuz_ram = max(3.0 - 2.5 * mu, 2.0 - 2.0 * mu + delta_target)
    # 5. Kuznetsov + Ramanujan + Selberg + GL(2)-GRH on Gamma_0(k1 k2):
    #    GL(2)-GRH kills the H term (DK^2) but leaves sqrt(r) H^{1/2} => M^{1/2} K^3 = N^{1.75}!
    exp_E_kuz_gl2grh = 3.0 - 2.5 * mu  # 1.75 vs 1.5
    # 6. Direct delta-method on B_{II,II} at Q = N^{1/2} (no Voronoi):
    #    |S_{II}(a/q)| <= N^{3/4} => |B_{II,II}| <= N^{3/2} vs N^1 (shortfall 0.5 in B!)
    # 7. Smooth divisor D_+(N; W) with Voronoi:
    #    Weil: N^{3/4}; Kuznetsov+KS: N^{1/2 + 7/64} = N^{39/64}; Kuznetsov+Ram: N^{1/2}

    return {
        "balanced_mu": mu,
        "target_delta": delta_target,
        "target_E_exponent": target_E,
        "kim_sarnak_theta": theta_KS,
        "methods_B_II_I_nonfactorable_at_balanced": {
            "trivial_poisson": {
                "delta_max": mu / 2.0,
                "delta_shortfall": delta_target - mu / 2.0,
                "E_exp_at_delta_half": exp_E_triv_poisson,
                "B_loss_exp_at_delta_half": 0.5 * (exp_E_triv_poisson - target_E),
            },
            "pointwise_Weil": {
                "delta_max": 2.0 * mu / 3.0,
                "delta_shortfall": delta_target - 2.0 * mu / 3.0,
                "E_exp_at_delta_half": exp_E_weil,
                "B_loss_exp_at_delta_half": 0.5 * (exp_E_weil - target_E),
            },
            "Kuznetsov_KimSarnak_Gamma0_k1k2": {
                "mu_min_required": (2.0 + 2.0 * theta_KS) / (3.0 - theta_KS),
                "E_exp_at_delta_half": exp_E_kuz_KS,
                "B_loss_exp_at_delta_half": 0.5 * (exp_E_kuz_KS - target_E),
            },
            "Kuznetsov_Ramanujan_Selberg_Gamma0_k1k2": {
                "mu_min_required": 2.0 / 3.0,
                "E_exp_at_delta_half": exp_E_kuz_ram,
                "B_loss_exp_at_delta_half": 0.5 * (exp_E_kuz_ram - target_E),
            },
            "Kuznetsov_Ramanujan_Selberg_GL2GRH_Gamma0_k1k2": {
                "mu_min_required": 2.0 / 3.0,
                "E_exp_at_delta_half": exp_E_kuz_gl2grh,
                "B_loss_exp_at_delta_half": 0.5 * (exp_E_kuz_gl2grh - target_E),
            },
            "Ideal_family_sqrt_cancellation_Sigma_sqrtH": {
                "E_exp_at_delta_half": 2.0 - 1.5 * mu,  # M^{1/2} K^2 = 1.25 < 1.5!
                "B_saving_exp_at_delta_half": 0.5 * (target_E - (2.0 - 1.5 * mu)),  # saves 0.125
            },
        },
        "smooth_divisor_D_plus_exponents": {
            "main_term": 1.0,
            "Voronoi_plus_Weil_smooth": 0.75,
            "Voronoi_plus_Kuznetsov_KimSarnak_smooth": 0.5 + theta_KS,
            "Voronoi_plus_Kuznetsov_Ramanujan_smooth": 0.5,
            "Deshouillers_Iwaniec_Motohashi_sharp": 2.0 / 3.0,
        },
        "B_II_II_delta_method_no_Voronoi_B_loss_exp": 0.5,
    }


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    t0 = time.time()
    N_MAX = 200_100
    print(f"[Round 3A] Building arithmetic tables up to N_MAX = {N_MAX}...")
    tbl = build_arithmetic_tables(N_MAX)
    print(f"  Tables built in {time.time() - t0:.2f}s.")

    # Quick sanity checks
    assert int(tbl["d"][12]) == 6 and int(tbl["d"][36]) == 9
    assert int(tbl["lam"][1]) == 1 and int(tbl["lam"][2]) == -1 and int(tbl["lam"][4]) == 1 and int(tbl["lam"][8]) == -1
    assert abs(singular_series_S(100000, tbl["spf"]) - 1.7604315089249855) < 1e-12

    # -------------------------------------------------------------------------
    # BOTTLENECK 1
    # -------------------------------------------------------------------------
    print("\n[Bottleneck 1] Running L_{1/3}(N) & C_lambda(N) across families up to 200,000...")
    ladder_std = [1000, 2000, 5000, 10000, 20000, 50000, 100000, 150000, 200000]
    ladder_pow2 = [1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072]
    ladder_primorial = [2310, 30030, 60060, 90090, 120120, 150150, 180180]
    # Exact 2*p Goldbach-poor ladder (guaranteed p prime!)
    targets_2p = [1000, 2000, 10000, 20000, 50000, 100000, 150000, 200000]
    ladder_2p = [2 * largest_prime_leq(t // 2, tbl["is_prime"]) for t in targets_2p]

    b1_std = [analyze_bottleneck1_single(N, tbl) for N in ladder_std]
    b1_pow2 = [analyze_bottleneck1_single(N, tbl) for N in ladder_pow2]
    b1_prim = [analyze_bottleneck1_single(N, tbl) for N in ladder_primorial]
    b1_2p = [analyze_bottleneck1_single(N, tbl) for N in ladder_2p]

    print("  Standard ladder summary (N, L13/N13, pred_finN, L13_sym/N13_sym, C_lam, sqrt(pi)*C_lam):")
    for r in b1_std:
        print(f"    N={r['N']:>7d}: L13/N13={r['L13_over_N13']:+.4f} (pred={r['pred_ratio_finiteN']:+.4f}, "
              f"2D={r['L13_sym_over_N13_sym']:+.4f}), C_lam={r['C_lam']:+.5f} (z={r['sqrt_pi_C_lam']:+.2f})")

    print("  Scanning ALL 1,001 even N in [198,000, 200,000]...")
    t_scan = time.time()
    b1_scan = scan_goldbach_poor_band(198_000, 200_000, tbl)
    print(f"  Scan completed in {time.time() - t_scan:.2f}s. All L13 < 0? {b1_scan['all_L13_negative']}")
    print(f"    L13/N13 in [{b1_scan['L13_over_N13_stats']['min']:+.4f}, {b1_scan['L13_over_N13_stats']['max']:+.4f}], "
          f"mean={b1_scan['L13_over_N13_stats']['mean']:+.4f}")
    print(f"    C_lam mean={b1_scan['C_lam_stats']['mean']:+.6f}, rms={b1_scan['C_lam_stats']['rms']:.6f}, "
          f"sqrt(pi)*C_lam mean={b1_scan['sqrt_pi_C_lam_stats']['mean']:+.3f}, std={b1_scan['sqrt_pi_C_lam_stats']['std']:.3f}")

    # Adversarial neutralized parity twist
    b1_neutral = [adversarial_neutralized_twist_test(N, tbl) for N in [10000, 50000, 100000, 200000]]
    print("  Neutralized parity twist (Goldbach=0 & C_lam=0 identically):")
    for r in b1_neutral:
        print(f"    N={r['N']:>7d}: eps_smooth={r['epsilon_smooth_compensation']:.5f}, "
              f"fake_C_lam={r['fake_global_C_lam']:.2e}, fake_L13/N13={r['fake_rough_L13_over_N13']:+.4f}")

    # -------------------------------------------------------------------------
    # BOTTLENECK 2A: Smooth Divisor Shifted Convolution D_+(N)
    # -------------------------------------------------------------------------
    print("\n[Bottleneck 2A] Smooth divisor shifted convolution D_+(N) vs Estermann (1931)...")
    N_div = [2000, 5000, 10000, 20000, 30030, 50000, 65536, 100000]
    b2_div = analyze_smooth_divisor_convolution(N_div, tbl)
    for r in b2_div:
        print(f"    N={r['N']:>7d}: D+={r['D_plus']:12.1f}, M+={r['M_plus_Estermann']:12.1f}, "
              f"E+/sqrt(N)={r['E_sharp_over_sqrtN']:+7.3f}, E_sm/sqrt(N)={r['E_smooth_over_sqrtN']:+7.3f}")

    # -------------------------------------------------------------------------
    # BOTTLENECK 2B: Balanced Vaughan Type II Bilinear Sum B(M, K; N)
    # -------------------------------------------------------------------------
    print("\n[Bottleneck 2B] Balanced Vaughan Type II bilinear sum B(M, K; N)...")
    N_bilin = [2000, 10000, 20000, 30030, 50000, 65536, 100000]
    b2_bilin = analyze_balanced_type2_bilinear(N_bilin, tbl)
    for r in b2_bilin:
        bh = r["box_half_sharp"]
        bp = r["box_pure_semiprime"]
        print(f"    N={r['N']:>7d} (recon={r['vaughan_recon_err_sharp']:.1e}): "
              f"B_sharp={bh['B_MK_N']:10.1f} (CS/act={bh['parseval_CS_over_actual']:.2f}, twist={bh['parity_twist_ratio']:.3f}), "
              f"B_semi={bp['B_MK_N']:10.1f} (B/HL={bp['B_over_hl_pred']:.3f})")

    # -------------------------------------------------------------------------
    # BOTTLENECK 2C: Missing Voronoi Wall & Kloosterman Cancellation Audit
    # -------------------------------------------------------------------------
    print("\n[Bottleneck 2C] Missing Voronoi Summation Wall at q ~ c * sqrt(N)...")
    N_vor = [2000, 10000, 50000, 100000]
    b2_vor = voronoi_wall_experiment(N_vor, tbl)
    for r in b2_vor:
        m35 = r["moduli"]["q_0.35_sqrtN"]
        s = m35["sequences"]
        print(f"    N={r['N']:>7d}, q={m35['q']:>3d}: RMS(S_osc)/||f||_2 -> "
              f"smooth_d={s['smooth_divisor_d']['voronoi_ratio_rms_over_l2']:.5f}, "
              f"bal_TypeII={s['balanced_TypeII']['voronoi_ratio_rms_over_l2']:.5f}, "
              f"Lambda={s['primes_Lambda']['voronoi_ratio_rms_over_l2']:.5f}")

    print("\n[Bottleneck 2D] Off-diagonal Kloosterman cancellation & dispersion sweep...")
    t_klo = time.time()
    b2_klo = kloosterman_cancellation_experiment([2000, 10000, 50000, 100000], tbl)
    print(f"  Kloosterman + dispersion completed in {time.time() - t_klo:.2f}s.")
    for r in b2_klo:
        for k in r["kloosterman_audit"]:
            print(f"    N={r['N']:>7d}: d~N^{k['delta']:.3f} (D={str(k['D_range']):10s}, H={k['H_dual']:3d}): "
                  f"RMS|Sig|={k['rms_Sigma_actual']:5.2f}, Weil={k['mean_Weil_bound']:7.2f}, "
                  f"Kuz_GL2GRH={k['Kuznetsov_GL2_GRH_scale_K_sqrtH']:7.1f}, sqrt(H)={k['ideal_sqrt_H']:5.2f} "
                  f"(Kuz/act={k['Kuznetsov_GL2_GRH_over_actual']:.1f}x)")

    buchstab_curve = compute_signed_buchstab_curve([2.0, 2.5, 3.0, 3.5, 4.0, 4.02, 4.5, 4.72, 5.0])
    print("\n[Signed Buchstab-Liouville Benchmark] omega_lambda(u) / omega(u):")
    for k, v in buchstab_curve.items():
        print(f"    u={v['u']:.2f}: omega={v['omega']:.5f}, omega_lam={v['omega_lambda']:+.5f}, ratio={v['ratio_omega_lam_over_omega']:+.5f}")

    exp_table = compute_exact_exponent_table()

    # Memory usage & runtime
    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    total_time = time.time() - t0
    print(f"\n[Done] Total runtime: {total_time:.2f}s | Peak RSS: {peak_rss_mb:.1f} MB")

    results = {
        "metadata": {
            "script": "round3_gl2_parity_moonshot.py",
            "n_max_sieved": N_MAX,
            "runtime_seconds": total_time,
            "peak_rss_mb": peak_rss_mb,
            "constants": {
                "C2_exact": C2_EXACT,
                "asymp_L13_over_N13": ASYMP_L13_RATIO,
                "log2": LOG2,
            },
        },
        "bottleneck1": {
            "standard_ladder": b1_std,
            "powers_of_2": b1_pow2,
            "primorials": b1_prim,
            "goldbach_poor_2p": b1_2p,
            "scan_198k_200k": b1_scan,
            "neutralized_parity_twist": b1_neutral,
            "signed_buchstab_curve": buchstab_curve,
        },
        "bottleneck2": {
            "smooth_divisor_D_plus": b2_div,
            "balanced_type2_bilinear": b2_bilin,
            "voronoi_wall": b2_vor,
            "kloosterman_and_dispersion": b2_klo,
            "exact_exponent_budget": exp_table,
        },
    }

    out_path = "/home/antigravity/goldbach-research/compute/round3_gl2_parity_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved results to {out_path}")


if __name__ == "__main__":
    main()
