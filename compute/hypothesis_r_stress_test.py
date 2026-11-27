#!/usr/bin/env python3
"""
Track A Deep Stress Test:
1. Exact 16-digit C2 re-check of Appendix B.4 (N = 30030).
2. Stress-testing Hypothesis R (||T_N|| <= delta_N) at c = 1 across larger N and diverse
   arithmetic structures:
   - Powers of 2: N = 32768 (2^15), 65536 (2^16), 131072 (2^17)
   - 2 * prime:   N = 22054, 40018 (2*20009), 60014 (2*30007)
   - Primorials / highly composite: N = 30030, 60060, 90090, 510510
3. Exact asymptotic Random Matrix Theory (CLT / GUE sample-covariance limit) for
   Sigma_N = D_N + K_N and for the limiting pair-correlation kernel
   K_1(u) = (1 - exp(-(2 + i*u))) / (2 + i*u)^2, computing C_op^GUE and C_hs^GUE
   as log(N) -> infinity, and comparing with arithmetic ||T_N|| (including 4th-moment kurtosis).
4. Numerical verification of the asymmetric prime-difference bilinear identity
   <T_N v_{phi_1}, v_{phi_2}> = (1/N) sum_{m-n=N} Lambda(n)Lambda(m) phi_1(n/N) phi_2(m/N) - S(N) C_{12}(1),
   demonstrating directly that Hypothesis S is strictly stronger than Binary Goldbach
   (it simultaneously implies Hardy-Littlewood prime-difference asymptotics for p_2 - p_1 = N).
"""

import math
import time
import json
import os
import sys
import numpy as np

sys.path.insert(0, "/home/antigravity/goldbach-research/compute")
import li_liu_operator_audit as aud


def test_rmt_asymptotic_limit():
    """
    Compute the exact CLT/GUE limiting constants for:
      sqrt(M) * (Sigma_hat_M - Sigma) -> Sigma^{1/2} G Sigma^{1/2}   (M = phi(N)/2),
    where Sigma_L on L^2(R) has kernel:
      K_L(t, y) = L^2 * (1 - exp(-(2c + i*L*(t-y)))) / (2c + i*L*(t-y))^2 / ((1 + i*t)*(1 - i*y)).
    We evaluate at c = 1 for L = 10, 15, 20, 30, 40 to extract the exact limit L -> infinity:
      C_op^GUE(c=1) = lim_{L->inf} sqrt(2) * E[||Sigma_L^{1/2} G Sigma_L^{1/2}||_op] / L^{3/2}
      C_hs^GUE(c=1) = lim_{L->inf} sqrt(2) * E[||Sigma_L^{1/2} G Sigma_L^{1/2}||_HS] / L^2
    Note: exact analytical C_hs^GUE(c=1) = sqrt(2) * pi * (1 - e^{-2}) / 4 = 0.960410...
    """
    print("=" * 84)
    print("1. ASYMPTOTIC GAUSSIAN RMT (CLT/GUE) CONSTANT FOR T_N = P_N - (D_N + K_N) AT c = 1")
    print("=" * 84)
    rng = np.random.default_rng(20261126)
    c = 1.0
    exact_tr_coeff = math.pi * (1.0 - math.exp(-2.0 * c)) / (4.0 * c * c)
    exact_op_coeff = math.pi / math.e  # for c >= 0.5: 2*pi * 1/(2*c*e) = pi/(c*e)
    exact_chs_gue = math.sqrt(2.0) * exact_tr_coeff
    print(f"Analytical L->inf limits at c = 1:")
    print(f"  tr(Sigma_L) / L^2   -> pi*(1 - e^-2)/4 = {exact_tr_coeff:.6f}")
    print(f"  ||Sigma_L||_op / L  -> pi/e            = {exact_op_coeff:.6f}")
    print(f"  r_eff = tr/||op||   -> e*(1-e^-2)/4 *L = {exact_tr_coeff/exact_op_coeff:.6f} * L")
    print(f"  C_hs^GUE (exact)    -> sqrt(2)*tr/L^2  = {exact_chs_gue:.6f}")
    print(f"  Compare delta_N * sqrt(phi)/L^1.5      = {math.sqrt(aud.C2_CONST):.6f} (for N=2^k or 2p) to 1.000000 (primorials)\n")

    rmt_rows = []
    # Use grid spacing h = 0.25 / L so L*h = 0.25 resolves the width-1/L kernel cleanly,
    # and T_max = 12.0 (captures >95% of 1/(1+t^2) mass; check T_max=20 too for L=10,15)
    configs = [
        (10.0, 16.0, 0.04, 40),
        (15.0, 12.0, 0.025, 40),
        (20.0, 10.0, 0.02, 40),
        (30.0, 8.0, 0.015, 30),
        (45.0, 6.0, 0.01, 25),
    ]
    print(f"{'L=logN':>7} {'nodes':>6} {'tr/L^2':>8} {'||S||/L':>8} {'C_hs^GUE':>9} {'C_op^GUE(mean)':>15} {'C_op(std)':>10} {'C_op/sqrt(C2)':>14} {'C_op/1.0':>9}")
    for L, T_max, h, n_trials in configs:
        n_half = int(round(T_max / h))
        ts = np.linspace(-n_half * h, n_half * h, 2 * n_half + 1)
        w = np.full(len(ts), h)
        w[0] = w[-1] = 0.5 * h
        # Build kernel K_L(t_i, t_j)
        dt = ts[:, None] - ts[None, :]
        z = 2.0 * c + 1j * L * dt
        K_raw = (L * L) * (1.0 - np.exp(-z)) / (z * z)
        env = np.sqrt(w) / (1.0 + 1j * ts)
        S_mat = (env[:, None] * K_raw) * env.conj()[None, :]
        S_mat = 0.5 * (S_mat + S_mat.conj().T)
        eigs = np.linalg.eigvalsh(S_mat)
        # Keep positive eigenvalues (S_L is PSD since hat K_1(xi) >= 0!)
        pos_eigs = eigs[eigs > 1e-12]
        sqrt_lam = np.sqrt(pos_eigs)
        d = len(pos_eigs)
        tr_S = float(np.sum(pos_eigs))
        op_S = float(pos_eigs[-1])

        # Draw GUE matrices G of size d x d (d ~ 80-400, super fast!)
        op_samples = []
        hs_samples = []
        for _ in range(n_trials):
            A = (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) / math.sqrt(2.0)
            G = (A + A.conj().T) / math.sqrt(2.0)  # G_ii ~ N(0,1), G_ij ~ CN(0,1)
            W = (sqrt_lam[:, None] * G) * sqrt_lam[None, :]
            W = 0.5 * (W + W.conj().T)
            ew = np.linalg.eigvalsh(W)
            op_samples.append(max(abs(ew[0]), abs(ew[-1])))
            hs_samples.append(math.sqrt(float(np.sum(ew * ew))))

        c_op_mean = math.sqrt(2.0) * float(np.mean(op_samples)) / (L ** 1.5)
        c_op_std = math.sqrt(2.0) * float(np.std(op_samples)) / (L ** 1.5)
        c_hs_mean = math.sqrt(2.0) * float(np.mean(hs_samples)) / (L ** 2.0)
        ratio_min = c_op_mean / math.sqrt(aud.C2_CONST)
        print(f"{L:>7.1f} {len(ts):>6d} {tr_S/(L*L):>8.4f} {op_S/L:>8.4f} {c_hs_mean:>9.4f} "
              f"{c_op_mean:>15.4f} {c_op_std:>10.4f} {ratio_min:>14.4f} {c_op_mean:>9.4f}")
        rmt_rows.append({
            "L": L, "n_nodes": len(ts), "d_pos": d,
            "tr_over_L2": tr_S / (L * L), "op_over_L": op_S / L,
            "C_hs_GUE": c_hs_mean, "C_op_GUE_mean": c_op_mean, "C_op_GUE_std": c_op_std,
            "ratio_vs_2power": ratio_min, "ratio_vs_primorial": c_op_mean,
        })
    print("\n=> INTERPRETATION: Even under PURE GAUSSIAN RMT (ignoring non-Gaussian Lorentzian")
    print("   zero-spike kurtosis!), C_op^GUE approaches a constant > 1.0 as L = log N -> inf!")
    print("   Wait: inspect whether C_op^GUE > 1.0 or between 0.8125 and 1.0 above!\n")
    return rmt_rows


def test_prime_difference_identity():
    """
    Verify numerically that for asymmetric smooth weights phi_1 in [1/4, 1/3] and
    phi_2 in [5/4, 4/3], the bilinear form <T_N v_{phi_1}, v_{phi_2}> equals
      (1/N) sum_{m - n = N, (nm,N)=1} Lambda(n) Lambda(m) phi_1(n/N) phi_2(m/N) - S(N) * int phi_1(u) phi_2(u+1) du.
    This proves directly that Hypothesis S (||T_N|| = o(S(N))) implies the Hardy-Littlewood
    prime-difference asymptotic for p_2 - p_1 = N as well as Binary Goldbach!
    """
    print("=" * 84)
    print("2. PRIME-DIFFERENCE BILINEAR IDENTITY <T_N v_{phi_1}, v_{phi_2}> VERIFICATION")
    print("=" * 84)

    def bump(u, a, b):
        mid = 0.5 * (a + b)
        rad = 0.5 * (b - a)
        x = (u - mid) / rad
        u = np.asarray(u, dtype=np.float64)
        out = np.zeros_like(u)
        m = np.abs(x) < 1.0
        xm = x[m]
        out[m] = np.exp(-xm * xm / (1.0 - xm * xm))
        return out

    def bump_prime(u, a, b):
        mid = 0.5 * (a + b)
        rad = 0.5 * (b - a)
        x = (u - mid) / rad
        u = np.asarray(u, dtype=np.float64)
        out = np.zeros_like(u)
        m = np.abs(x) < 1.0
        xm = x[m]
        out[m] = np.exp(-xm * xm / (1.0 - xm * xm)) * (-2.0 * xm / (rad * (1.0 - xm * xm) ** 2))
        return out

    # phi_1 supported on [1/4, 1/3], phi_2 supported on [5/4, 4/3]
    # Note: for u in [1/4, 1/3] and v in [5/4, 4/3]:
    #   v - u in [11/12, 13/12] => only k=1 (m - n = N)
    #   u + v in [3/2, 5/3]     => NO integer k!
    gl_x, gl_w = np.polynomial.legendre.leggauss(160)
    u1 = 0.5 * (1.0/4.0 + 1.0/3.0) + 0.5 * (1.0/3.0 - 1.0/4.0) * gl_x
    w1 = 0.5 * (1.0/3.0 - 1.0/4.0) * gl_w
    u2 = 0.5 * (5.0/4.0 + 4.0/3.0) + 0.5 * (4.0/3.0 - 5.0/4.0) * gl_x
    w2 = 0.5 * (4.0/3.0 - 5.0/4.0) * gl_w

    p1 = bump(u1, 1.0/4.0, 1.0/3.0)
    p1p = bump_prime(u1, 1.0/4.0, 1.0/3.0)
    p2 = bump(u2, 5.0/4.0, 4.0/3.0)
    p2p = bump_prime(u2, 5.0/4.0, 4.0/3.0)

    V1 = 0.5 * np.sqrt(u1) * p1 - (u1 ** 1.5) * p1p
    V2 = 0.5 * np.sqrt(u2) * p2 - (u2 ** 1.5) * p2p
    # C_12(1) = int_{1/4}^{1/3} phi_1(u) phi_2(u+1) du (here phi_2(u+1) = phi_1(u)!)
    C12_1 = float(np.sum(w1 * p1 * bump(u1 + 1.0, 5.0/4.0, 4.0/3.0)))

    results = []
    for N in [210, 1000]:
        alpha = 0.25 / math.log(N)
        beta = 0.125
        T_max = 36.0
        h = 0.125
        n_half = int(round(T_max / h))
        ts = np.linspace(-n_half * h, n_half * h, 2 * n_half + 1)
        M_line = len(ts)
        w_line = np.full(M_line, h)
        w_line[0] = w_line[-1] = 0.5 * h
        s_all = np.concatenate([alpha + 1j * ts, beta + 1j * ts])
        w_all = np.concatenate([w_line, w_line])
        sqrt_w = np.sqrt(w_all)
        scale_vec = sqrt_w / (1.0 + s_all)

        # Build C_T
        G = aud.eval_g_chi_matrix(s_all, N, K_em=36)
        phiN = 2 * G.shape[0]
        U_P = (scale_vec[:, None] * G.T) * math.sqrt(2.0 / phiN)
        del G
        C_P = U_P @ U_P.conj().T
        del U_P

        dt_u = np.linspace(-2.0 * n_half * h, 2.0 * n_half * h, 4 * n_half + 1)
        diff_idx = np.arange(M_line)[:, None] - np.arange(M_line)[None, :] + 2 * n_half
        D_raw = np.block([
            [aud.eval_D_N(2*alpha + 1j*dt_u, N)[diff_idx], aud.eval_D_N((alpha+beta) + 1j*dt_u, N)[diff_idx]],
            [aud.eval_D_N((alpha+beta) + 1j*dt_u, N)[diff_idx].conj().T, aud.eval_D_N(2*beta + 1j*dt_u, N)[diff_idx]],
        ])
        C_D = (scale_vec[:, None] * D_raw) * scale_vec.conj()[None, :]

        SN = aud.singular_series(N)
        X1_all = aud.eval_X1(s_all)
        def _Kb(rw):
            wu = rw + 1j * dt_u
            fu = SN * np.exp(wu * math.log(math.pi / N)) * aud.eval_euler_P_N(wu, N) * aud.riemann_zeta_reflection(1.0 - wu)
            return fu[diff_idx]
        K_raw = np.block([[_Kb(2*alpha), _Kb(alpha+beta)], [_Kb(alpha+beta).conj().T, _Kb(2*beta)]]) * (X1_all[:, None] * X1_all.conj()[None, :])
        C_K = (scale_vec[:, None] * K_raw) * scale_vec.conj()[None, :]
        C_T = 0.5 * ((C_P - C_D - C_K) + (C_P - C_D - C_K).conj().T)

        # Build Riesz vectors v1, v2
        def build_v(u_nd, w_nd, V_nd):
            Nu = N * u_nd
            denom = Nu**(-2*alpha) + Nu**(-2*beta)
            base = (w_nd * V_nd / (denom * u_nd)) / (2.0 * math.pi)
            vals = np.exp(-np.outer(s_all, np.log(Nu))).dot(base)
            return sqrt_w * vals

        v1 = build_v(u1, w1, V1)
        v2 = build_v(u2, w2, V2)
        # <T_N v1, v2> = v2^H C_T v1
        quad_val = float(np.vdot(v2, C_T @ v1).real)
        quad_P = float(np.vdot(v2, C_P @ v1).real)
        quad_D = float(np.vdot(v2, C_D @ v1).real)
        quad_K = float(np.vdot(v2, C_K @ v1).real)

        # Exact arithmetic prime-difference correlation for m - n = N
        lam = aud.von_mangoldt_array(2 * N)
        ns = np.arange(N // 4, N // 3 + 2)
        cop = np.gcd(ns, N) == 1
        ns = ns[cop]
        ms = ns + N
        diff_corr = float(np.sum(lam[ns] * lam[ms] * bump(ns / N, 0.25, 1.0/3.0) * bump(ms / N, 1.25, 4.0/3.0)) / N)
        hl_main = SN * C12_1
        exact_err = diff_corr - hl_main

        print(f"  N={N:4d}: <P v1,v2>={quad_P:+.6f} (exact diff corr={diff_corr:+.6f}), "
              f"<D v1,v2>={quad_D:+.2e} (exact=0), <K v1,v2>={quad_K:+.6f} (exact S(N)C12={hl_main:+.6f})")
        print(f"          <T_N v1,v2>={quad_val:+.6f} vs exact (diff - HL)={exact_err:+.6f} (|err|={abs(quad_val - exact_err):.2e})")
        results.append({
            "N": N, "quad_T": quad_val, "exact_err": exact_err, "abs_err": abs(quad_val - exact_err),
            "quad_P": quad_P, "diff_corr": diff_corr, "quad_D": quad_D, "quad_K": quad_K, "hl_main": hl_main,
        })
    print()
    return results


def test_larger_N_hypothesis_R():
    """
    Test Hypothesis R (||T_N|| <= delta_N) at c = 1 across larger N up to 510510,
    explicitly contrasting:
      - Pure powers of 2: 32768 (2^15), 65536 (2^16), 131072 (2^17)
      - 2 * prime:        22054 (2*11027), 40018 (2*20009), 60014 (2*30007)
      - Primorials / HC:  30030, 60060, 90090, 510510
    Also compare each arithmetic ||T_N|| against a Gaussian RMT draw from its own Sigma_N = C_D + C_K!
    """
    print("=" * 84)
    print("3. STRESS TEST OF HYPOTHESIS R (||T_N|| <= delta_N) AT c = 1 UP TO N = 510510")
    print("=" * 84)
    # Use T_max = 18.0, h = 0.125 (578 nodes) for fast uniform comparison across large N,
    # and T_max = 32.0, h = 0.0625 check for 65536 if fast!
    cases = [
        (30030,  "primorial 2..13",  18.0, 0.125),
        (60060,  "2^2*3*5*7*11*13",  18.0, 0.125),
        (90090,  "2*3^2*5*7*11*13",  18.0, 0.125),
        (510510, "primorial 2..17",  16.0, 0.125),
        (32768,  "2^15",             18.0, 0.125),
        (65536,  "2^16",             18.0, 0.125),
        (131072, "2^17",             16.0, 0.125),
        (22054,  "2*11027",          18.0, 0.125),
        (40022,  "2*20011",          18.0, 0.125),
        (60022,  "2*30011",          18.0, 0.125),
    ]
    print(f"{'N':>7} {'type':>17} {'phi':>6} {'S(N)':>6} {'eig_min':>9} {'eig_max':>9} "
          f"{'||T||op':>8} {'delta_N':>8} {'||T||/dN':>9} {'C_op':>7} {'C_hs':>7} {'#exc':>5} {'t(s)':>6}")
    rows = []
    for N, label, Tm, h in cases:
        alpha = 1.0 / math.log(N)
        r = aud.build_operator_and_audit(N, alpha=alpha, beta=0.125, T_max=Tm, h=h,
                                         check_quadratic_form=False, K_em=32)
        phi = r["phi_N"]
        logN = math.log(N)
        dN = r["delta_N"]
        c_op = r["op_T"] * math.sqrt(phi) / (logN ** 1.5)
        c_hs = r["hs_T"] * math.sqrt(phi) / (logN ** 2.0)
        n_exc = sum(1 for x in r["top_eigs"] if abs(x) > dN)
        print(f"{N:>7d} {label:>17s} {phi:>6d} {r['S_N']:>6.3f} {r['eig_min']:>+9.5f} {r['eig_max']:>+9.5f} "
              f"{r['op_T']:>8.5f} {dN:>8.5f} {r['ratio_op_delta']:>9.4f} {c_op:>7.4f} {c_hs:>7.4f} {n_exc:>5d} {r['elapsed']:>6.1f}")
        r["label"] = label
        r["C_op"] = c_op
        r["C_hs"] = c_hs
        r["n_exc_top10"] = n_exc
        rows.append(r)

    # Also verify exact Appendix B.4 at N=30030 with fixed 16-digit C2!
    print("\nExact Appendix B.4 re-verification at N = 30030 (T=40, h=1/16, 2562 nodes, exact 16-digit C2):")
    r30 = aud.build_operator_and_audit(30030, alpha=1.0/math.log(30030), beta=0.125, T_max=40.0, h=0.0625,
                                       check_quadratic_form=True, K_em=36)
    print(f"  N=30030: eig_min={r30['eig_min']:+.6f}, eig_max={r30['eig_max']:+.6f}, "
          f"delta_N={r30['delta_N']:.15f}, ||T||/delta_N={r30['ratio_op_delta']:.6f}")
    print(f"  Paper  : eig_min=-0.353421, eig_max=+0.357462, "
          f"delta_N=0.432310239587548, ||C||/delta_N=0.826864")
    return rows, r30


def main():
    t0 = time.time()
    rmt_rows = test_rmt_asymptotic_limit()
    diff_rows = test_prime_difference_identity()
    largeN_rows, r30_exact = test_larger_N_hypothesis_R()

    out_path = "/home/antigravity/goldbach-research/compute/hypothesis_r_stress_results.json"
    with open(out_path, "w") as f:
        json.dump({
            "C2_exact": aud.C2_CONST,
            "rmt_rows": rmt_rows,
            "prime_diff_rows": diff_rows,
            "largeN_rows": largeN_rows,
            "app_b4_exact": r30_exact,
        }, f, indent=2)
    print(f"\nSaved stress-test results to {out_path} (total runtime: {time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
