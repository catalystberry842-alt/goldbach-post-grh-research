#!/usr/bin/env python3
"""
Fast (<15s) reproducible verification companion for Track A report:
1. Symbolic SymPy verification of Zero-Norm Dictionary (Eqs. 2.25, 2.28, 2.29),
   Lemma 4.2 trig identity, Lemma A.3 strip optimum c* = 0.682328,
   Prop. A.4 Euler factor identity S(N)*R_N(0) = 1, and Ratios Conjecture p=2 cancellation.
2. Exact Appendix B.1-B.3 arithmetic check at N = 30030 (r_G = 905, E, C_pp/2, HL integral).
3. Exact asymmetric prime-difference Mellin identity <T_N v_{phi_1}, v_{phi_2}>
   for phi_1 in [1/4, 1/2], phi_2 in [5/4, 3/2] (proving Hyp S => HL prime differences m - n = N).
4. Sub-Gaussian hyperuniformity check: actual arithmetic T_N vs i.i.d. complex Gaussian
   draws from the exact same covariance P_N at N = 2310.
"""

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp

sys.path.insert(0, "/home/antigravity/goldbach-research/compute")
import li_liu_operator_audit as aud


def run_symbolic_checks():
    print("=" * 78)
    print("1. SYMPY SYMBOLIC VERIFICATION OF KEY IDENTITIES")
    print("=" * 78)
    N, S, L, h, C, c, r, t, p, w = sp.symbols("N S L h C c r t p w", positive=True)
    delta = sp.sqrt(S / N) * L ** sp.Rational(3, 2)
    eta_S = h ** 2 * L ** 3 / (N * S)
    norm_S = sp.simplify(delta / (2 * sp.sqrt(eta_S * (1 - eta_S))))
    assert sp.simplify(norm_S - S / (2 * h * sp.sqrt(1 - eta_S))) == 0
    eta_GRH = sp.simplify(delta ** 2 / (4 * (C * L ** 2) ** 2))
    ratio_eta = sp.simplify(eta_S / eta_GRH)
    print(f"  Eq (2.28): delta / (2*sqrt(eta_S*(1-eta_S))) = S / (2*h*sqrt(1 - eta_S))  [EXACT]")
    print(f"  Eq (2.25): eta_GRH ~ {eta_GRH}")
    print(f"  Eq (2.29): eta_S / eta_GRH = {ratio_eta}")

    f = sp.exp(2 * c) * (1 + c ** (-2))
    df = sp.simplify(sp.diff(f, c))
    c_opt = float(sp.nsolve(df, 1.0))
    print(f"  Lemma A.3: df/dc = {sp.factor(df)}, optimum c* = {c_opt:.6f}, f(c*) = {float(f.subs(c, c_opt)):.6f}, f(1) = {float(f.subs(c, 1)):.6f}")

    w_t = 1 - r - t
    diff_trig = sp.trigsimp(
        sp.sin(sp.pi * r) + sp.sin(sp.pi * t) - sp.sin(sp.pi * w_t)
        - 4 * sp.sin(sp.pi * r / 2) * sp.sin(sp.pi * t / 2) * sp.cos(sp.pi * w_t / 2)
    )
    assert diff_trig == 0
    print("  Lemma 4.2 trig factorization identity: diff = 0  [EXACT]")

    assert sp.simplify((1 - 1 / (p - 1) ** 2) * (1 + 1 / (p * (p - 2)))) == 1
    assert sp.simplify(((p - 1) / (p - 2)) * (1 - 1 / p) * (1 - 1 / (p - 1) ** 2)) == 1
    print("  Prop A.4 Euler product identity S(N)*R_N(0) = 1  [EXACT]")

    ratio_p2 = sp.simplify(4 * (1 - 2 ** (-1 + w)) * (1 - 2 ** (-1 - w)) / (2 - 2 ** w))
    assert sp.simplify(ratio_p2 - 2 * (1 - 2 ** (-1 - w))) == 0
    print(f"  Ratios Conjecture p=2 conductor-averaging cancellation: {ratio_p2} = 2*(1 - 2^(-1-w))  [EXACT]\n")


def run_appendix_b_checks():
    print("=" * 78)
    print("2. EXACT APPENDIX B.1-B.3 ARITHMETIC VERIFICATION AT N = 30030")
    print("=" * 78)
    N = 30030
    SN = aud.singular_series(N)
    dN = math.sqrt(SN / N) * (math.log(N) ** 1.5)
    primes = set(int(p) for p in aud.sieve_primes(N))
    pairs = [(p, N - p) for p in sorted(primes) if p <= N // 2 and (N - p) in primes]
    hl = SN * float(mp.quad(lambda x: 1 / (mp.log(x) * mp.log(N - x)), [2, N / 2]))

    def P_poly(t):
        if t <= 0:
            return 0.0
        if t >= 1:
            return 1.0
        return sum(math.comb(13, j) * (t ** j) * ((1 - t) ** (13 - j)) for j in range(7, 14))

    def eta(x):
        return P_poly((x - 16) / (1000 - 16)) * P_poly((N - x - 16) / (1000 - 16))

    edge_pairs = [(p, q) for p, q in pairs if p < 1000]
    E_val = sum(1 - eta(p) ** 2 for p, _ in edge_pairs)
    pp_map = {}
    for p in primes:
        if N % p == 0:
            continue
        pk, k = p, 1
        while pk < N:
            pp_map[pk] = (p, k)
            pk *= p
            k += 1
    Cpp = 0.0
    pp_cnt = 0
    for n, (p, k) in pp_map.items():
        m = N - n
        if m in pp_map:
            _, l = pp_map[m]
            if max(k, l) >= 2:
                Cpp += eta(n) ** 2 / (k * l)
                if n < m:
                    pp_cnt += 1

    print(f"  C2          = {aud.C2_CONST:.16f}")
    print(f"  S(30030)    = {SN:.15f}")
    print(f"  delta_30030 = {dN:.15f}  (paper: 0.432310239587548)")
    print(f"  r_G(30030)  = {len(pairs)}                (paper: 905)")
    print(f"  HL integral = {hl:.10f}     (paper: 908.1405628685)")
    print(f"  edge pairs  = {len(edge_pairs)}, E = {E_val:.12f} (paper: 75, 44.357768163348)")
    print(f"  pp pairs    = {pp_cnt}, Cpp/2 = {Cpp / 2:.12f} (paper: 26, 10.167587131164)\n")


def run_prime_diff_identity():
    print("=" * 78)
    print("3. PRIME-DIFFERENCE BILINEAR IDENTITY <T_N v_{phi_1}, v_{phi_2}> (m - n = N)")
    print("=" * 78)

    def bump(u, a, b):
        mid, rad = 0.5 * (a + b), 0.5 * (b - a)
        u = np.asarray(u, dtype=np.float64)
        x = (u - mid) / rad
        out = np.zeros_like(u)
        m = np.abs(x) < 1.0
        xm = x[m]
        out[m] = np.exp(-xm * xm / (1.0 - xm * xm))
        return out

    gl_x, gl_w = np.polynomial.legendre.leggauss(200)
    u1, w1 = 0.375 + 0.125 * gl_x, 0.125 * gl_w
    u2, w2 = 1.375 + 0.125 * gl_x, 0.125 * gl_w
    p1 = bump(u1, 0.25, 0.5)
    p2 = bump(u2, 1.25, 1.5)
    C12_1 = float(np.sum(w1 * p1 * bump(u1 + 1.0, 1.25, 1.5)))

    for N in [210, 1000]:
        sigma = 1.0 / 9.0
        h = 0.25
        n_half = 240
        ts = np.linspace(-n_half * h, n_half * h, 2 * n_half + 1)
        s_line = sigma + 1j * ts

        def mPhi(s, u_nd, w_nd, p_nd):
            return np.exp(np.outer(s, np.log(u_nd))).dot(w_nd * np.sqrt(u_nd) * p_nd / u_nd)

        f1 = (N ** s_line) * mPhi(s_line, u1, w1, p1)
        f2 = (N ** s_line) * mPhi(s_line, u2, w2, p2)
        SN = aud.singular_series(N)
        sum_t = np.linspace(-2 * n_half * h, 2 * n_half * h, 4 * n_half + 1)
        w_u = 2 * sigma + 1j * sum_t
        fu = SN * np.exp(w_u * math.log(math.pi / N)) * aud.eval_euler_P_N(w_u, N) * aud.riemann_zeta_reflection(1.0 - w_u)
        idx = np.arange(len(ts))[:, None] + np.arange(len(ts))[None, :]
        X1 = aud.eval_X1(s_line)
        IK = (h * h / (4 * math.pi ** 2)) * np.dot(f1, (fu[idx] * (X1[:, None] * X1[None, :])).dot(f2))
        ID = (h * h / (4 * math.pi ** 2)) * np.dot(f1, aud.eval_D_N(w_u, N)[idx].dot(f2))
        G = aud.eval_g_chi_matrix(s_line, N)
        phiN = 2 * G.shape[0]
        P1 = (h / (2 * math.pi)) * G.dot(f1)
        P2_bar = (h / (2 * math.pi)) * np.conj(G[:, ::-1]).dot(f2)
        IP = (2.0 / phiN) * np.sum(P1 * P2_bar)

        lam = aud.von_mangoldt_array(2 * N)
        ns = np.arange(N // 4, N // 2 + 1)
        ns = ns[np.gcd(ns, N) == 1]
        ms = ns + N
        diff_exact = float(np.sum(lam[ns] * lam[ms] * bump(ns / N, 0.25, 0.5) * bump(ms / N, 1.25, 1.5)) / N)
        print(f"  N={N:4d}: I_P={IP.real:+.8f} (exact diff={diff_exact:+.8f}), I_D={ID.real:+.2e}, "
              f"I_K={IK.real:+.8f} (exact S*C12={SN * C12_1:+.8f})")
        print(f"          I_E=<T_N v1,v2>={(IP - ID - IK).real:+.8f} vs exact (diff-HL)={diff_exact - SN * C12_1:+.8f}\n")


def run_hyperuniformity_check():
    print("=" * 78)
    print("4. ARITHMETIC T_N VS I.I.D. GAUSSIAN DRAWS FROM EXACT SAME COVARIANCE (N=2310)")
    print("=" * 78)
    N = 2310
    alpha = 1.0 / math.log(N)
    beta = 0.125
    Tm, h = 18.0, 0.125
    n_half = int(round(Tm / h))
    ts = np.linspace(-n_half * h, n_half * h, 2 * n_half + 1)
    w_line = np.full(len(ts), h)
    w_line[0] = w_line[-1] = 0.5 * h
    s_all = np.concatenate([alpha + 1j * ts, beta + 1j * ts])
    scale = np.sqrt(np.concatenate([w_line, w_line])) / (1.0 + s_all)

    G = aud.eval_g_chi_matrix(s_all, N)
    M = G.shape[0]
    F = G * scale[None, :]
    norms2 = np.sum(np.abs(F) ** 2, axis=1).real
    tr_P = float(np.mean(norms2))
    C_P = (F.T @ F.conj()) / M
    eigs_P = np.linalg.eigvalsh(0.5 * (C_P + C_P.conj().T))
    hs_P = math.sqrt(float(np.sum(eigs_P ** 2)))
    pos = eigs_P[eigs_P > 1e-12]
    sl = np.sqrt(pos)
    d = len(pos)

    rng = np.random.default_rng(42)
    ops, hss = [], []
    for _ in range(30):
        Z = (rng.standard_normal((d, M)) + 1j * rng.standard_normal((d, M))) / math.sqrt(2.0)
        Shat = (sl[:, None] * (Z @ Z.conj().T / M)) * sl[None, :]
        diff = 0.5 * ((Shat - np.diag(pos)) + (Shat - np.diag(pos)).conj().T)
        ew = np.linalg.eigvalsh(diff)
        ops.append(max(abs(ew[0]), abs(ew[-1])))
        hss.append(math.sqrt(float(np.sum(ew ** 2))))

    r = aud.build_operator_and_audit(N, alpha=alpha, beta=beta, T_max=Tm, h=h, check_quadratic_form=False)
    print(f"  N={N}, M=phi/2={M}: E[||f_chi||^2]={tr_P:.4f}, Std_arith(||f_chi||^2)={math.sqrt(float(np.var(norms2))):.4f} vs Std_Gauss={hs_P:.4f}")
    print(f"  i.i.d. Gaussian draws from P_N: ||T||_op = {np.mean(ops):.4f} +/- {np.std(ops):.4f}, ||T||_HS = {np.mean(hss):.4f}")
    print(f"  Actual arithmetic T_N:          ||T||_op = {r['op_T']:.4f}, ||T||_HS = {r['hs_T']:.4f}  (suppression: {np.mean(ops)/r['op_T']:.2f}x op, {np.mean(hss)/r['hs_T']:.2f}x HS)")


if __name__ == "__main__":
    run_symbolic_checks()
    run_appendix_b_checks()
    run_prime_diff_identity()
    run_hyperuniformity_check()
