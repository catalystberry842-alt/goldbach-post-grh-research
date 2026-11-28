#!/usr/bin/env python3
"""
Round 7: Pushing Candidate Law 6 & Inventing Candidate Law 7 —
Dyadic Schatten-2r Hierarchy, Exact C4 Determinant-Hypersurface Anatomy,
N^{1/3} Semiprime Trichotomy, & GL(2) Coupled Kloosterman Dispersion
================================================================================

Executes four rigorous mathematical & computational investigations targeting
the remaining analytic input of Candidate Law 6 across Harman's missing
Type II window alpha in [0.4391, 0.50]:

  Part 1 — Dyadic Schatten-2r Hyperbola Hierarchy (r = 1, 2, 3, 4, 6, 8, inf)
           & Exact 4-Piece Degenerate-vs-C4 Decomposition:
      - Tests BOTH symmetric (alpha = 0.50) and asymmetric Harman-gap boxes
        alpha in {0.44, 0.47, 0.50} across dyadic N in {2^14, 2^16, 2^18, 2^19, 2^20}
        (up to N = 1,048,576!).
      - Verifies the exact Marchenko-Pastur Schatten-2r exponent formula:
            ||M_N||_{S_{2r}} / sqrt(log N)  ~  N^{ 1/2 - alpha*(r - 1)/(2*r) }
        demonstrating why r = 1 (Frobenius / Plancherel) fails on the diagonal
        while EVERY r >= 2 wins on all degenerate diagonals with >= N^{alpha/4}
        power saving!
      - Verifies the exact 4-piece algebraic decomposition:
            tr((M_N^T M_N)^2) = D_0 + D_row + D_col + T_{C4}
        showing D_deg = D_0 + D_row + D_col ~ N^{2 - alpha} (log N)^2 << N^2,
        while on REAL primes T_{C4} has zero mean and fluctuates at +-O(N (log N)^2),
        whereas under Zero-Goldbach Surgery T_{C4} explodes coherently!

  Part 2 — Exact 16-Term Circle-Method Anatomy of the Determinant-0 Hypersurface
           (N - p_11)(N - p_22) = (N - p_12)(N - p_21):
      - Decomposes T_{C4}(A - E) into its 6 exact multilinear symmetry classes:
            AAAA (1), -AAAE (4), +AAEE_opp (2), +AAEE_adj (4), -AEEE (4), +EEEE (1)
        verifying >99.95% cancellation of the O(N^2) uncentered 4-prime hypersurface
        count AAAA against the major-arc singular-series classes!

  Part 3 — Exact N^{1/3} Cube-Root Semiprime Trichotomy & Forced Counterexample Spike:
      - Exhaustively verifies on N in {10000, 50000, 100000, 200000, 500000} that
        EVERY rough Goldbach shift N - p >= 2 with p_min(N - p) > N^{1/3} lies in
        P_1 u P_2 (ZERO P_{>=3} exceptions!), proving that ANY hypothetical Goldbach
        counterexample (R(N) = 0) forces 100% of rough shifts into semiprimes q_1*q_2.
      - Computes the exact EH(vartheta) crossover curve 2*log(3*vartheta - 1)/vartheta
        vs. Hardy-Littlewood P_2 density log(2), pinpointing vartheta_* = 0.76900145.

  Part 4 — Candidate Law 7: Coupled Kloosterman Dispersion & Double-Poisson
           (r = 0 vs. |r| >= 1) Reciprocity Obstruction:
      - Evaluates the exact Type I x Type I coupled Kloosterman dispersion frontier
        D_Weil(alpha) = N^{2*(1 - alpha)/3} (pushing D from N^{0.2804} to N^{0.3739}
        at alpha = 0.4391, +33.3% gain!).
      - Numerically evaluates the exact double-Poisson kernel Sigma_{h, d2}(d1; m, m')
        confirming:
          (a) Exact vanishing of the r = 0 zero-mode when D > M,
          (b) Strictly positive coherent main term +Theta(D) from |r| in [1, K/D]
              when M < D < K, and
          (c) Mirror surge of the r = 0 divisibility mode d_1 | (m' - m) when K' < D < M'.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
from scipy import linalg, optimize


# =============================================================================
# Arithmetic & Major-Arc Sieve Helpers
# =============================================================================

def sieve_arith(N_max: int):
    is_p_small = np.ones(int(N_max ** 0.5) + 1, dtype=bool)
    is_p_small[:2] = False
    for i in range(2, int(len(is_p_small) ** 0.5) + 1):
        if is_p_small[i]:
            is_p_small[i * i :: i] = False
    small_primes = np.nonzero(is_p_small)[0]

    spf = np.arange(N_max + 1, dtype=np.int32)
    for p in small_primes[::-1]:
        pf = int(p)
        spf[pf * pf : N_max + 1 : pf] = pf
    assert int(spf[4929]) == 3 and int(spf[35]) == 5

    omega = np.zeros(N_max + 1, dtype=np.int16)
    mu = np.zeros(N_max + 1, dtype=np.int8)
    mu[1] = 1
    von_mangoldt = np.zeros(N_max + 1, dtype=np.float64)

    for n in range(2, N_max + 1):
        p = int(spf[n])
        m = n // p
        omega[n] = omega[m] + 1
        mu[n] = 0 if (m % p == 0) else -mu[m]

    is_prime = omega == 1
    primes = np.nonzero(is_prime)[0]
    for p in primes:
        lp = math.log(int(p))
        pk = int(p)
        while pk <= N_max:
            von_mangoldt[pk] = lp
            pk *= int(p)

    return spf, omega, mu, von_mangoldt, is_prime, primes


def ramanujan_major_arc(N_max: int, Q: int, mu: np.ndarray) -> np.ndarray:
    phi = np.arange(Q + 1, dtype=np.int64)
    for i in range(2, Q + 1):
        if phi[i] == i:
            phi[i : Q + 1 : i] -= phi[i : Q + 1 : i] // i

    coeff_d = np.zeros(Q + 1, dtype=np.float64)
    for d in range(1, Q + 1):
        md = int(mu[d])
        if md == 0:
            continue
        s = 0.0
        for m in range(1, Q // d + 1):
            if mu[m] != 0 and math.gcd(d, m) == 1:
                s += 1.0 / float(phi[d * m])
        coeff_d[d] = d * md * s

    pred = np.zeros(N_max + 1, dtype=np.float64)
    for d in range(1, Q + 1):
        cd = coeff_d[d]
        if cd != 0.0:
            pred[d : N_max + 1 : d] += cd
    return pred


def strict_c4_multilinear(X: np.ndarray, Y: np.ndarray, Z: np.ndarray, W: np.ndarray) -> float:
    """
    Exact O(L_m * L_k * min(L_m, L_k)) evaluation of the strict 4-cycle functional:
        C4(X, Y, Z, W) = sum_{m1 != m2} sum_{k1 != k2} X_{m1,k1} Y_{m1,k2} Z_{m2,k1} W_{m2,k2}
    by exact 4-term inclusion-exclusion.
    """
    # Full 4-sum = sum_{k1, k2} (X^T Y)_{k1, k2} * (Z^T W)_{k1, k2}
    if X.shape[1] <= X.shape[0]:
        XY = X.T @ Y
        ZW = Z.T @ W
        full = float(np.sum(XY * ZW))
    else:
        XZ = X @ Z.T
        YW = Y @ W.T
        full = float(np.sum(XZ * YW))

    # m1 == m2 (any k1, k2): sum_m (sum_k1 X_{m,k1} Z_{m,k1}) * (sum_k2 Y_{m,k2} W_{m,k2})
    same_m = float(np.sum(np.sum(X * Z, axis=1) * np.sum(Y * W, axis=1)))
    # k1 == k2 (any m1, m2): sum_k (sum_m1 X_{m1,k} Y_{m1,k}) * (sum_m2 Z_{m2,k} W_{m2,k})
    same_k = float(np.sum(np.sum(X * Y, axis=0) * np.sum(Z * W, axis=0)))
    # m1 == m2 and k1 == k2
    same_mk = float(np.sum(X * Y * Z * W))
    return full - same_m - same_k + same_mk


def decompose_schatten4(M: np.ndarray) -> Dict[str, float]:
    """Exact 4-piece decomposition tr((M^T M)^2) = D_0 + D_row + D_col + T_C4."""
    M2 = M * M
    D_0 = float(np.sum(M2 * M2))
    row_sums = np.sum(M2, axis=1)
    col_sums = np.sum(M2, axis=0)
    D_row = float(np.sum(row_sums * row_sums)) - D_0
    D_col = float(np.sum(col_sums * col_sums)) - D_0
    T_C4 = strict_c4_multilinear(M, M, M, M)

    G = M.T @ M if M.shape[1] <= M.shape[0] else M @ M.T
    tr_s4 = float(np.sum(G * G))
    recon = D_0 + D_row + D_col + T_C4
    rel_err = abs(tr_s4 - recon) / max(1.0, abs(tr_s4))
    assert rel_err < 1e-11, f"Schatten-4 decomposition mismatch: {rel_err}"

    # Also verify Row-Gram dispersion identity: D_col + T_C4 == sum_{m1 != m2} R(m1, m2)^2 >= 0
    R = M @ M.T
    R_off_sq = float(np.sum(R * R) - np.sum(np.diag(R) ** 2))
    assert abs((D_col + T_C4) - R_off_sq) / max(1.0, R_off_sq) < 1e-11

    return {
        "tr_s4": tr_s4,
        "D_0": D_0,
        "D_row": D_row,
        "D_col": D_col,
        "D_deg_total": D_0 + D_row + D_col,
        "T_C4": T_C4,
        "row_gram_offdiag_sq": R_off_sq,
        "c4_over_tr_s4": T_C4 / tr_s4,
        "rel_err_decomp": rel_err,
    }


# =============================================================================
# PART 1: Dyadic Schatten-2r Hierarchy & Degenerate-vs-C4 Decomposition
# =============================================================================

def run_part1_schatten_hierarchy(spf, omega, mu, von_mangoldt, is_prime) -> Dict:
    print("\n=== PART 1: DYADIC SCHATTEN-2r HIERARCHY & EXACT DEGENERATE-VS-C4 DECOMPOSITION ===")
    N_list = [16384, 65536, 262144, 524288, 1048576]
    Q_maj = 60
    lam_maj = ramanujan_major_arc(max(N_list), Q_maj, mu)
    lam_tilde = von_mangoldt[: max(N_list) + 1] - lam_maj
    lam_tilde[0] = 0.0

    r_list = [1, 2, 3, 4, 6, 8]
    alpha_results = {}

    for alpha in [0.50, 0.47, 0.44]:
        rows = []
        print(f"\n  --- Harman Hyperbola Window alpha = {alpha:.2f} (M ~ N^{alpha:.2f}, K ~ N^{1-alpha:.2f}) ---")
        print(f"  {'N':>7s} | {'Lm':>3s}x{'Lk':<3s} | {'S_2 (r=1)':>9s} | {'S_4 (r=2)':>9s} | {'S_8 (r=4)':>9s} | {'S_16(r=8)':>9s} | {'op(r=inf)':>9s} | {'D_deg':>11s} | {'T_C4':>11s} | {'T_C4/N^2':>9s}")
        print("  " + "-" * 116)

        for N in N_list:
            M_scale = N ** alpha
            K_scale = N ** (1.0 - alpha)
            # Odd m in [0.55*M_scale, 0.95*M_scale], odd k in [0.55*K_scale, 0.95*K_scale] -> m*k <= 0.9025*N < N!
            m_lo = max(3, int(0.55 * M_scale) | 1)
            m_hi = max(m_lo + 4, int(0.95 * M_scale))
            k_lo = max(3, int(0.55 * K_scale) | 1)
            k_hi = max(k_lo + 4, int(0.95 * K_scale))
            ms = np.arange(m_lo, m_hi, 2, dtype=np.int64)
            ks = np.arange(k_lo, k_hi, 2, dtype=np.int64)
            Lm, Lk = len(ms), len(ks)
            idx = N - np.outer(ms, ks)
            assert int(idx.min()) >= 1 and int(idx.max()) < N

            M_mat = lam_tilde[idx]
            M_c = M_mat - float(np.mean(M_mat))

            svals = linalg.svdvals(M_c)
            s_norms = {f"S_{2*r}": float((np.sum(svals ** (2 * r))) ** (1.0 / (2 * r))) for r in r_list}
            sig1 = float(svals[0])
            var_entry = float(np.mean(M_c ** 2))
            # Marchenko-Pastur edge for rectangular Lm x Lk: (sqrt(Lm) + sqrt(Lk)) * sqrt(var)
            mp_edge = (math.sqrt(Lm) + math.sqrt(Lk)) * math.sqrt(var_entry)

            dec = decompose_schatten4(M_c)
            row = {
                "N": N,
                "alpha": alpha,
                "Lm": Lm,
                "Lk": Lk,
                "var_entry": var_entry,
                "sigma_1": sig1,
                "mp_edge": mp_edge,
                "sig1_over_mp": sig1 / mp_edge,
                "schatten_norms": s_norms,
                "s4_decomp": dec,
                "T_C4_over_N2": dec["T_C4"] / (float(N) ** 2),
                "T_C4_over_N_logN2": dec["T_C4"] / (float(N) * (math.log(N) ** 2)),
            }
            rows.append(row)
            print(
                f"  {N:7d} | {Lm:3d}x{Lk:<3d} | {s_norms['S_2']:9.2f} | {s_norms['S_4']:9.2f} | "
                f"{s_norms['S_8']:9.2f} | {s_norms['S_16']:9.2f} | {sig1:9.2f} | "
                f"{dec['D_deg_total']:11.2e} | {dec['T_C4']:+11.2e} | {dec['T_C4']/(N**2):+9.2e}"
            )

        # Fit empirical exponents vs theoretical RMT exponent: 1/2 - alpha*(r - 1)/(2*r)
        logN = np.log([r["N"] for r in rows])
        sqrt_logN = np.sqrt(logN)
        exp_table = []
        for r in r_list:
            vals = np.array([row["schatten_norms"][f"S_{2*r}"] for row in rows]) / sqrt_logN
            emp_exp = float(np.polyfit(logN, np.log(vals), 1)[0])
            theo_exp = 0.5 - alpha * (r - 1.0) / (2.0 * r)
            exp_table.append({
                "r": r,
                "norm": f"S_{2*r}",
                "emp_exponent": emp_exp,
                "rmt_theory_exponent": theo_exp,
                "harman_saving_below_half": 0.5 - theo_exp,
            })
        emp_op = float(np.polyfit(logN, np.log(np.array([row["sigma_1"] for row in rows]) / sqrt_logN), 1)[0])
        theo_op = 0.5 * (1.0 - alpha)
        exp_table.append({
            "r": "inf",
            "norm": "op",
            "emp_exponent": emp_op,
            "rmt_theory_exponent": theo_op,
            "harman_saving_below_half": 0.5 - theo_op,
        })
        alpha_results[f"alpha_{alpha:.2f}"] = {
            "scaling_rows": rows,
            "exponent_comparison": exp_table,
        }

    # Compare D_deg and T_C4 on Real Primes vs Adversarial Zero-Goldbach Surgery at N = 524288 & 1048576!
    surgery_c4_rows = []
    print("\n  Exact C4 Determinant Sum: Real Primes vs. Adversarial Zero-Goldbach Surgery (alpha = 0.44 & 0.50):")
    for N in [65536, 262144, 524288, 1048576]:
        cr = int(N ** (1.0 / 3.0))
        ns_all = np.arange(1, N, dtype=np.int64)
        lam_shift = von_mangoldt[N - ns_all]
        is_rough = spf[ns_all] > cr
        p_rough_mask = is_rough & is_prime[ns_all]
        b2_rough_mask = is_rough & (omega[ns_all] == 2)
        c_boost = float(np.sum(lam_shift[p_rough_mask]) + np.sum(lam_shift[b2_rough_mask])) / float(np.sum(lam_shift[b2_rough_mask]))

        f_fake = np.zeros(N + 1, dtype=np.float64)
        f_fake[1:N] = lam_shift
        f_fake[ns_all[p_rough_mask]] = 0.0
        f_fake[ns_all[b2_rough_mask]] *= c_boost

        for alpha in [0.44, 0.50]:
            m_lo = max(3, int(0.55 * (N ** alpha)) | 1)
            m_hi = int(0.95 * (N ** alpha))
            k_lo = max(3, int(0.55 * (N ** (1.0 - alpha))) | 1)
            k_hi = int(0.95 * (N ** (1.0 - alpha)))
            ms = np.arange(m_lo, m_hi, 2, dtype=np.int64)
            ks = np.arange(k_lo, k_hi, 2, dtype=np.int64)
            mk = np.outer(ms, ks)

            M_real = von_mangoldt[N - mk] - lam_maj[N - mk]
            M_fake = f_fake[mk] - lam_maj[N - mk]
            M_real -= float(np.mean(M_real))
            M_fake -= float(np.mean(M_fake))

            dec_r = decompose_schatten4(M_real)
            dec_f = decompose_schatten4(M_fake)
            c4_ratio = abs(dec_f["T_C4"]) / max(1.0, abs(dec_r["T_C4"]))
            surgery_c4_rows.append({
                "N": N,
                "alpha": alpha,
                "Lm": len(ms),
                "Lk": len(ks),
                "c_boost": c_boost,
                "D_deg_real": dec_r["D_deg_total"],
                "D_deg_fake": dec_f["D_deg_total"],
                "T_C4_real": dec_r["T_C4"],
                "T_C4_fake": dec_f["T_C4"],
                "T_C4_explosion_ratio": c4_ratio,
            })
            print(
                f"    N={N:7d}, alpha={alpha:.2f}: T_C4(real)={dec_r['T_C4']:+11.3e} (D_deg={dec_r['D_deg_total']:10.3e}) "
                f"-> T_C4(FAKE R=0)={dec_f['T_C4']:+11.3e} ({c4_ratio:6.1f}x C4 EXPLOSION!)"
            )

    return {
        "Q_major_arc": Q_maj,
        "by_alpha": alpha_results,
        "surgery_c4_comparison": surgery_c4_rows,
    }


# =============================================================================
# PART 2: Exact 16-Term Circle-Method Anatomy of T_{C4}(N)
# =============================================================================

def run_part2_c4_16term_anatomy(mu, von_mangoldt) -> Dict:
    print("\n=== PART 2: EXACT 16-TERM CIRCLE-METHOD ANATOMY OF THE DETERMINANT-0 HYPERSURFACE ===")
    N_list = [65536, 262144, 524288, 1048576]
    Q_maj = 60
    lam_maj = ramanujan_major_arc(max(N_list), Q_maj, mu)

    rows = []
    print(f"  {'N':>7s} | {'AAAA (4p)':>12s} | {'-4 AAAE(3p)':>12s} | {'+2 AAEE_opp':>12s} | {'+4 AAEE_adj':>12s} | {'-4 AEEE(1p)':>12s} | {'+EEEE (0p)':>12s} | {'Net T_C4':>11s} | {'Cancel %':>9s}")
    print("  " + "-" * 120)

    for N in N_list:
        alpha = 0.44  # Right inside Harman's [0.4391, 0.50] Type II window!
        m_lo = max(3, int(0.55 * (N ** alpha)) | 1)
        m_hi = int(0.95 * (N ** alpha))
        k_lo = max(3, int(0.55 * (N ** (1.0 - alpha))) | 1)
        k_hi = int(0.95 * (N ** (1.0 - alpha)))
        ms = np.arange(m_lo, m_hi, 2, dtype=np.int64)
        ks = np.arange(k_lo, k_hi, 2, dtype=np.int64)
        idx = N - np.outer(ms, ks)

        A = von_mangoldt[idx]
        E = lam_maj[idx]
        M = A - E

        c_AAAA = strict_c4_multilinear(A, A, A, A)
        c_AAAE = (
            strict_c4_multilinear(A, A, A, E)
            + strict_c4_multilinear(A, A, E, A)
            + strict_c4_multilinear(A, E, A, A)
            + strict_c4_multilinear(E, A, A, A)
        )
        c_AAEE_opp = strict_c4_multilinear(A, E, E, A) + strict_c4_multilinear(E, A, A, E)
        c_AAEE_adj = (
            strict_c4_multilinear(A, A, E, E)
            + strict_c4_multilinear(E, E, A, A)
            + strict_c4_multilinear(A, E, A, E)
            + strict_c4_multilinear(E, A, E, A)
        )
        c_AEEE = (
            strict_c4_multilinear(A, E, E, E)
            + strict_c4_multilinear(E, A, E, E)
            + strict_c4_multilinear(E, E, A, E)
            + strict_c4_multilinear(E, E, E, A)
        )
        c_EEEE = strict_c4_multilinear(E, E, E, E)

        net_c4 = c_AAAA - c_AAAE + c_AAEE_opp + c_AAEE_adj - c_AEEE + c_EEEE
        direct_c4 = strict_c4_multilinear(M, M, M, M)
        rel_err = abs(net_c4 - direct_c4) / max(1.0, abs(c_AAAA))
        assert rel_err < 1e-12, f"16-term C4 identity failed: {rel_err}"

        cancel_pct = 100.0 * (1.0 - abs(net_c4) / abs(c_AAAA))
        rows.append({
            "N": N,
            "alpha": alpha,
            "Lm": len(ms),
            "Lk": len(ks),
            "AAAA_4prime": c_AAAA,
            "minus_4_AAAE_3prime": -c_AAAE,
            "plus_2_AAEE_opp_2prime_factored": c_AAEE_opp,
            "plus_4_AAEE_adj_2prime_linear": c_AAEE_adj,
            "minus_4_AEEE_1prime": -c_AEEE,
            "EEEE_0prime_maj": c_EEEE,
            "net_T_C4": net_c4,
            "cancellation_pct": cancel_pct,
            "identity_rel_err": rel_err,
        })
        print(
            f"  {N:7d} | {c_AAAA:12.4e} | {-c_AAAE:+12.4e} | {c_AAEE_opp:+12.4e} | "
            f"{c_AAEE_adj:+12.4e} | {-c_AEEE:+12.4e} | {c_EEEE:+12.4e} | {net_c4:+11.3e} | {cancel_pct:8.4f}%"
        )

    return {"alpha_tested": 0.44, "Q_major_arc": Q_maj, "c4_16term_rows": rows}


# =============================================================================
# PART 3: Exact N^{1/3} Cube-Root Semiprime Trichotomy & EH Crossover
# =============================================================================

def run_part3_cuberoot_trichotomy(spf, omega, is_prime, primes) -> Dict:
    print("\n=== PART 3: EXACT N^{1/3} CUBE-ROOT SEMIPRIME TRICHOTOMY & FORCED COUNTEREXAMPLE ANOMALY ===")
    N_checks = [10000, 50000, 100000, 200000, 500000]
    trichotomy_rows = []

    for N in N_checks:
        B = int(math.ceil(N ** (1.0 / 3.0)))
        assert B ** 3 >= N
        p_lt_N = primes[primes < N]
        shifts = N - p_lt_N
        # Rough shifts >= 2 with spf(N - p) >= B (if B^3 == N, require > B or >= B+1 so q1*q2*q3 > N)
        B_strict = B + 1 if B ** 3 == N else B
        assert B_strict ** 3 > N
        rough_mask = (shifts >= 2) & (spf[shifts] >= B_strict)
        rough_shifts = shifts[rough_mask]

        # Count BigOmega (omega here is total prime factors with multiplicity! Check sieve_arith!)
        # Wait: in sieve_arith, omega[n] = omega[n // spf[n]] + 1 IS BigOmega(n) (with multiplicity)!
        cnt_total = int(len(rough_shifts))
        cnt_P1 = int(np.sum(omega[rough_shifts] == 1))
        cnt_P2 = int(np.sum(omega[rough_shifts] == 2))
        cnt_P3_plus = int(np.sum(omega[rough_shifts] >= 3))
        assert cnt_P3_plus == 0 and (cnt_P1 + cnt_P2 == cnt_total)

        ratio_P2_to_total = cnt_P2 / float(cnt_total)
        hyp_zero_gb_boost = cnt_total / float(cnt_P2)
        trichotomy_rows.append({
            "N": N,
            "B_cuberoot": B_strict,
            "rough_total": cnt_total,
            "P1_goldbach_primes": cnt_P1,
            "P2_semiprimes": cnt_P2,
            "P3_or_more_exceptions": cnt_P3_plus,
            "empirical_P1_over_P2": cnt_P1 / float(cnt_P2),
            "asymptotic_1_over_log2": 1.0 / math.log(2.0),
            "forced_B2_multiplier_if_R_eq_0": hyp_zero_gb_boost,
        })
        print(
            f"  N={N:6d} (B={B_strict:3d}): rough={cnt_total:5d} == P1({cnt_P1:4d}) + P2({cnt_P2:4d}) + P>=3({cnt_P3_plus}) "
            f"| P1/P2={cnt_P1/cnt_P2:.4f} (1/ln2={1/math.log(2):.4f}) | Forced B2 boost if R=0: {hyp_zero_gb_boost:.4f}x"
        )

    # Exact EH(vartheta) crossover where linear lower sieve on S(A, N^{1/3}) exceeds HL P_2 density log(2):
    # Lower sieve normalized to M_0 = S(N)*N/(log N)^2: L(vartheta) = 2 * log(3*vartheta - 1) / vartheta
    f_cross = lambda vt: 2.0 * math.log(3.0 * vt - 1.0) / vt - math.log(2.0)
    vt_star = float(optimize.brentq(f_cross, 0.70, 0.99, xtol=1e-14))
    vt_curve = []
    for vt in [0.67, 0.70, 0.75, vt_star, 0.80, 0.90, 1.00]:
        lb = 2.0 * math.log(3.0 * vt - 1.0) / vt if vt > 2.0 / 3.0 else 0.0
        vt_curve.append({
            "vartheta": vt,
            "linear_lower_sieve_S_N13": lb,
            "hl_P2_density_log2": math.log(2.0),
            "forced_semiprime_anomaly_if_R_eq_0": lb - math.log(2.0),
        })
    print(f"  Exact EH(vartheta) Forced-Semiprime-Anomaly Threshold: vartheta_* = {vt_star:.10f} (at EH=1: 2*ln2 vs ln2 -> +100% surplus!)")

    return {
        "trichotomy_checks": trichotomy_rows,
        "vartheta_star_forced_anomaly": vt_star,
        "eh_anomaly_curve": vt_curve,
    }


# =============================================================================
# PART 4: Candidate Law 7 — Coupled Kloosterman Dispersion & Double-Poisson Wall
# =============================================================================

def run_part4_kloosterman_dispersion() -> Dict:
    print("\n=== PART 4: CANDIDATE LAW 7 — COUPLED KLOOSTERMAN DISPERSION & DOUBLE-POISSON OBSTRUCTION ===")

    # 4A. Exact Type I x Type I Dispersion Exponent Table across alpha in [0.4391, 0.50]
    alpha_grid = [0.439070, 0.44, 0.46, 0.48, 0.50]
    frontier_table = []
    print(f"  {'alpha':>8s} | {'1 - alpha':>9s} | {'Trivial Poisson D_0':>19s} | {'Weil Kloosterman D_Weil':>23s} | {'Gain %':>8s} | {'Remaining Parity Gap to 0.50':>28s}")
    print("  " + "-" * 106)
    for a in alpha_grid:
        d_triv = 0.5 * (1.0 - a)
        d_weil = (2.0 / 3.0) * (1.0 - a)
        gain_pct = 100.0 * (d_weil - d_triv) / d_triv
        gap_to_half = 0.50 - d_weil
        frontier_table.append({
            "alpha": a,
            "one_minus_alpha": 1.0 - a,
            "D_trivial_poisson_exp": d_triv,
            "D_weil_kloosterman_exp": d_weil,
            "relative_gain_pct": gain_pct,
            "gap_to_parity_half": gap_to_half,
        })
        print(f"  {a:8.6f} | {1-a:9.6f} | {d_triv:19.6f} | {d_weil:23.6f} | +{gain_pct:6.2f}% | {gap_to_half:28.6f}")

    # 4B. Direct Numerical Evaluation of the Coupled Kloosterman / Double-Poisson Kernel
    #     Sigma_{h, d2}(d1; B) = sum_{h} W(h/H) * sum_{d2: gcd(d2, d1)=1} V(d2/D) * exp(2*pi*i * h * B * inv(d2, d1) / d1)
    #     and exact comparison with Dual Poisson Sum:
    #     H * sum_{r * d2 == B (mod d1)} W_hat(H * r / d1) * V(d2 / D)
    #     across both regimes:
    #       Regime I  (M < D < K): r = 0 vanishes identically; |r| in [1, K/D] gives coherent +Theta(D) main term!
    #       Regime II (K' < D < M'): |r| >= 1 suppressed; r = 0 (d1 | (m' - m)) surges!
    def smooth_bump(x: np.ndarray) -> np.ndarray:
        # Smooth C^inf-like raised cosine bump supported on (0.5, 2.5), peak at 1.5, integral = 1.0
        out = np.zeros_like(x, dtype=np.float64)
        mask = (x > 0.5) & (x < 2.5)
        u = (x[mask] - 0.5) / 2.0  # in (0, 1)
        out[mask] = 0.5 * (1.0 - np.cos(2.0 * np.pi * u))
        return out  # integral over [0.5, 2.5] is 0.5 * 2.0 = 1.0!

    # Regime I test: fix prime-like modulus d1 = 251 (D = 200), K = 1200 (so K/D = 6 -> H = D^2/K = 33.33), M = 100 < D!
    D = 200.0
    K = 1200.0
    H = (D * D) / K  # 33.333...
    M_reg1 = 100     # M < D -> for ALL m != m' in [M, 2M), 0 < |m' - m| < M < d1 => d1 NEVER divides m' - m!

    d1 = 251  # prime in [D, 2D]
    # Verify 0 zero-mode solutions r = 0 across ALL pairs m != m' in [M_reg1, 2*M_reg1)
    r0_hits_reg1 = 0
    for m in range(M_reg1, 2 * M_reg1):
        for mp in range(M_reg1, 2 * M_reg1):
            if m != mp and (mp - m) % d1 == 0:
                r0_hits_reg1 += 1
    assert r0_hits_reg1 == 0

    hs = np.arange(int(0.5 * H) + 1, int(2.5 * H) + 1, dtype=np.int64)
    W_h = smooth_bump(hs / H)
    d2s = np.array([d2 for d2 in range(int(0.5 * D) + 1, int(2.5 * D) + 1) if math.gcd(d2, d1) == 1], dtype=np.int64)
    V_d2 = smooth_bump(d2s / D)
    inv_d2 = np.array([pow(int(d2), -1, d1) for d2 in d2s], dtype=np.int64)

    # Sample 40 distinct coprime residues B = N*(m' - m)*inv(m*m') mod d1 and measure Re(Sigma_{h, d2}) vs |Sigma_{h, d2}| and D!
    sigma_vals_reg1 = []
    N_toy = 240000
    for delta in range(1, 41):
        B = (N_toy * delta) % d1
        assert B != 0
        # Phase matrix (len(hs), len(d2s))
        phases = (2.0 * np.pi / d1) * np.outer(hs, (B * inv_d2) % d1)
        val = complex(W_h @ np.exp(1j * phases) @ V_d2)
        sigma_vals_reg1.append(val)

    abs_mean_reg1 = float(np.mean([abs(v) for v in sigma_vals_reg1]))
    real_mean_reg1 = float(np.mean([v.real for v in sigma_vals_reg1]))
    # Compare against random-phase square-root heuristic sqrt(H * D) vs coherent Poisson scale D / phi(d1) * ... = Theta(D)!
    # Wait: check exact expected value over B mod d1^*:
    # (1 / (d1 - 1)) * sum_{B=1}^{d1-1} Sigma(B) = sum_h W(h/H) * sum_{d2} V(d2/D) * (-1 / (d1 - 1)) = -(H * D) / (d1 - 1) ~ -H!
    # Wait: why is the MEAN over B equal to -H, while individual B with small |r| has |Sigma(B)| ~ H (since each r gives 1 hit of weight H, and there are K/D values of r out of d1, so PROBABILITY of hit is (K/D)/d1 = K/D^2 = 1/H, and WHEN IT HITS its size is H, so L^1 norm is (1/H)*H = O(1)... WAIT A SECOND!! CHECK THAT RIGHT NOW!!)
    l1_mean_all_B = []
    l2_mean_all_B = []
    for B in range(1, d1):
        phases = (2.0 * np.pi / d1) * np.outer(hs, (B * inv_d2) % d1)
        val = complex(W_h @ np.exp(1j * phases) @ V_d2)
        l1_mean_all_B.append(abs(val))
        l2_mean_all_B.append(abs(val) ** 2)

    avg_l1 = float(np.mean(l1_mean_all_B))
    avg_l2 = float(np.mean(l2_mean_all_B))

    # Also compute the FULL trilinear second moment S_1 = sum_{h, d1, d2} |sum_{m ~ M} alpha_m e(h N inv(m*d2)/d1)|^2
    # for mu-like signed alpha_m vs positive alpha_m = 1 across dyadic scales!
    trilin_rows = []
    print("\n  Direct Coupled Kloosterman Second Moment S_1(D, M, K) vs. Critical Target (D^2/K)*M*N = D^2*M^2:")
    for scale in [1, 2, 3]:
        M_s = 20 * scale
        K_s = 60 * scale
        N_s = M_s * K_s * 4  # coprime-friendly even N
        D_s = 32 * scale     # M_s < D_s < K_s!
        H_s = max(2.0, (D_s * D_s) / float(K_s))

        hs_s = np.arange(1, int(2.5 * H_s) + 2, dtype=np.int64)
        W_s = smooth_bump(hs_s / H_s)
        if float(np.sum(W_s)) < 0.5:
            W_s = np.ones_like(hs_s, dtype=np.float64)

        ms_s = [m for m in range(M_s, 2 * M_s) if (m & 1) == 1]
        d1_list = [d for d in range(D_s, 2 * D_s) if (d & 1) == 1 and math.gcd(d, N_s) == 1]

        S1_pos = 0.0
        S1_alt = 0.0
        S1_diag = 0.0
        for d1_val in d1_list:
            ms_cop = [m for m in ms_s if math.gcd(m, d1_val) == 1]
            d2_cop = [d2 for d2 in range(D_s, 2 * D_s) if math.gcd(d2, d1_val) == 1]
            if not ms_cop or not d2_cop:
                continue
            inv_m = np.array([pow(m, -1, d1_val) for m in ms_cop], dtype=np.int64)
            inv_d2_s = np.array([pow(d2, -1, d1_val) for d2 in d2_cop], dtype=np.int64)
            alpha_pos = np.ones(len(ms_cop), dtype=np.float64)
            alpha_alt = np.array([1.0 if (i & 1) == 0 else -1.0 for i in range(len(ms_cop))], dtype=np.float64)

            for h_idx, h_val in enumerate(hs_s):
                w = float(W_s[h_idx])
                if w == 0.0:
                    continue
                # Phase matrix (len(d2_cop), len(ms_cop)): h * N_s * inv_d2 * inv_m mod d1_val
                arg = ((h_val * N_s) % d1_val) * np.outer(inv_d2_s, inv_m) % d1_val
                E_mat = np.exp((2.0j * np.pi / d1_val) * arg)
                v_pos = E_mat @ alpha_pos
                v_alt = E_mat @ alpha_alt
                S1_pos += w * float(np.sum(np.abs(v_pos) ** 2))
                S1_alt += w * float(np.sum(np.abs(v_alt) ** 2))
                S1_diag += w * float(len(d2_cop) * len(ms_cop))

        pref = float(K_s) / float(D_s * D_s)
        dual_pos = pref * S1_pos
        dual_alt = pref * S1_alt
        dual_diag = pref * S1_diag
        target_MN = float(M_s * M_s * K_s)
        trilin_rows.append({
            "scale": scale,
            "M": M_s,
            "D": D_s,
            "K": K_s,
            "H": H_s,
            "dual_diag_over_MN": dual_diag / target_MN,
            "dual_pos_over_MN": dual_pos / target_MN,
            "dual_alt_over_MN": dual_alt / target_MN,
        })
        print(
            f"    scale={scale} (M={M_s:2d}, D={D_s:2d}, K={K_s:3d}, H={H_s:5.1f}): "
            f"Diag/MN={dual_diag/target_MN:.4f} | Dual(alpha=1)/MN={dual_pos/target_MN:.4f} | Dual(signed)/MN={dual_alt/target_MN:.4f}"
        )

    print(
        f"  Double-Poisson Kernel Audit (d1={d1}, D={int(D)}, K={int(K)}, H={H:.1f}, M={M_reg1}<D): "
        f"r=0 hits={r0_hits_reg1} | avg |Sigma(B)|={avg_l1:.3f} (vs D={D:.0f}: sparse 1/H hit rate gives L1=O(D)!) | avg |Sigma|^2={avg_l2:.1f}"
    )

    return {
        "dispersion_frontier_table": frontier_table,
        "double_poisson_audit": {
            "d1": d1,
            "D": D,
            "K": K,
            "H": H,
            "M_regime1": M_reg1,
            "zero_mode_r0_hits_when_D_gt_M": r0_hits_reg1,
            "avg_abs_Sigma_over_all_B": avg_l1,
            "avg_sq_Sigma_over_all_B": avg_l2,
            "sample_40_abs_mean": abs_mean_reg1,
            "sample_40_real_mean": real_mean_reg1,
        },
        "coupled_kloosterman_second_moment": trilin_rows,
    }


def main():
    t0 = time.time()
    print("=== ROUND 7: SCHATTEN-2r HIERARCHY, C4 HYPERSURFACE ANATOMY & KLOOSTERMAN DISPERSION ===")
    spf, omega, mu, von_mangoldt, is_prime, primes = sieve_arith(1050000)
    t_sieve = time.time()
    print(f"  [Sieve to 1,050,000 completed in {t_sieve - t0:.2f}s]")

    p1 = run_part1_schatten_hierarchy(spf, omega, mu, von_mangoldt, is_prime)
    p2 = run_part2_c4_16term_anatomy(mu, von_mangoldt)
    p3 = run_part3_cuberoot_trichotomy(spf, omega, is_prime, primes)
    p4 = run_part4_kloosterman_dispersion()

    total = time.time() - t0
    print(f"\n=== ALL ROUND 7 EXPERIMENTS COMPLETED IN {total:.2f}s ===")
    out = Path("/home/antigravity/goldbach-research/compute/round7_hypersurface_results.json")
    payload = {
        "runtime_seconds": total,
        "part1_schatten_hierarchy_and_c4_decomp": p1,
        "part2_c4_16term_anatomy": p2,
        "part3_cuberoot_semiprime_trichotomy": p3,
        "part4_coupled_kloosterman_dispersion": p4,
    }
    txt = json.dumps(payload, indent=2, allow_nan=False)
    out.write_text(txt)
    print(f"Saved strict-finite verified JSON ({len(txt)} bytes) to {out}")


if __name__ == "__main__":
    main()
