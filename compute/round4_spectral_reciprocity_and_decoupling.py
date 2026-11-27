#!/usr/bin/env python3
"""
Round 4 (Non-Classical Deep Exploration) — Computational & Analytic Audit
Targeting the two irreducible walls isolated in Round 3A:
  Wall 1: The 2,355x missing family-level sqrt(r) Kloosterman spectral cancellation
  Wall 2: The 354x Missing Voronoi Wall on balanced Vaughan Type II convolutions

Three Non-Classical Attacks:
  Attack 1: Spectral Reciprocity (Bezout / Blomer-Khan / Motohashi swap) &
            Cross-Level Kloosterman Coherence Matrix C(r1, r2) at N = 50k, 100k.
  Attack 2: Voronoi-Free Additive Energy E_+(f), Higher Fourier Norms (L^4, L^6, L^8),
            Minor-Arc Kurtosis, Multiplicative-Additive Cross-Energy E_x(f, g),
            Gowers U^2/U^3 Diagnostics, & Dyadic Hyperbola Shell Decoupling on B_2
            up to N = 200,000 via exact zero-padded FFT.
  Attack 3: Goldbach Shifted-Convolution Dirichlet Series D_N(s) & Smoothed M_N(s)
            vs. Estermann Shifted-Divisor D_N^{div}(s) on Re(s) in {0, 1/2, 1},
            plus Bivariate Double Dirichlet Series Z(s, w), Phi_2(z), and the
            (Post-Alpoge Unconditional) Egami-Matsumoto / Bhowmik-Schlage-Puchta
            Natural-Boundary Obstruction on Re(s + w) = 1.

Integrity: Zero fabricated claims; exact unit checks verified to machine precision.
Memory budget: < 2 GB RAM; runtime target < 60s.
"""

from __future__ import annotations

import json
import math
import os
import resource
import time
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np


# =============================================================================
# 0. ARITHMETIC SIEVE & EXACT HELPERS
# =============================================================================

TWIN_PRIME_C2 = 0.660161815846869573927812110014555778432623360284733413319448


def build_arithmetic_tables(N_max: int) -> Dict[str, np.ndarray]:
    """Build exact sieve tables up to N_max inclusive (memory ~ 15 MB for 200k)."""
    spf = np.arange(N_max + 1, dtype=np.int32)
    spf[0] = 0
    spf[1] = 1
    limit = int(math.isqrt(N_max))
    for i in range(2, limit + 1):
        if spf[i] == i:
            spf[i * i :: i] = np.minimum(spf[i * i :: i], i)

    is_prime = np.zeros(N_max + 1, dtype=bool)
    is_prime[2:] = spf[2:] == np.arange(2, N_max + 1, dtype=np.int32)
    primes = np.nonzero(is_prime)[0].astype(np.int32)

    mu = np.zeros(N_max + 1, dtype=np.int8)
    mu[1] = 1
    d_cnt = np.zeros(N_max + 1, dtype=np.int32)
    d_cnt[1] = 1
    omega_big = np.zeros(N_max + 1, dtype=np.int16)
    Lambda = np.zeros(N_max + 1, dtype=np.float64)

    for n in range(2, N_max + 1):
        p = int(spf[n])
        m = n // p
        omega_big[n] = omega_big[m] + 1
        if spf[m] == p:
            mu[n] = 0
            # Count exact exponent of p in n
            e = 1
            t = m
            while t % p == 0:
                e += 1
                t //= p
            d_cnt[n] = d_cnt[t] * (e + 1)
        else:
            mu[n] = -mu[m]
            d_cnt[n] = d_cnt[m] * 2

    for p in primes:
        p_int = int(p)
        lp = math.log(p_int)
        pk = p_int
        while pk <= N_max:
            Lambda[pk] = lp
            pk *= p_int

    return {
        "N_max": N_max,
        "spf": spf,
        "is_prime": is_prime,
        "primes": primes,
        "mu": mu,
        "d": d_cnt,
        "omega_big": omega_big,
        "Lambda": Lambda,
    }


def singular_series_S(N: int, spf: np.ndarray) -> float:
    """Exact Goldbach singular series S(N) = 2 C2 prod_{p|N, p>2} (p-1)/(p-2) for even N."""
    if N % 2 != 0:
        return 0.0
    val = 2.0 * TWIN_PRIME_C2
    t = N
    while t % 2 == 0:
        t //= 2
    while t > 1:
        p = int(spf[t])
        val *= (p - 1.0) / (p - 2.0)
        while t % p == 0:
            t //= p
    return val


def build_vaughan_typeII_sharp(N: int, U: int, V: int, tbl: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """
    Exact sharp Vaughan identity on [1, N]:
      Lambda(n) = A(n) + B(n) - C_pos(n)  for all 1 <= n <= N
    where C_pos(n) = sum_{m*k=n, m > V, k > U} alpha(m) * beta(k),
    alpha(m) = sum_{d|m, d <= V} mu(d), beta(k) = Lambda(k).
    """
    mu = tbl["mu"]
    Lambda = tbl["Lambda"]

    alpha_full = np.zeros(N + 1, dtype=np.float64)
    for d in range(1, min(V, N) + 1):
        md = int(mu[d])
        if md != 0:
            alpha_full[d :: d] += md

    C_pos = np.zeros(N + 1, dtype=np.float64)
    # Vectorized Dirichlet convolution for m > V, k > U
    for k in range(U + 1, N // (V + 1) + 1):
        bk = Lambda[k]
        if bk != 0.0:
            max_m = N // k
            if max_m > V:
                ms = np.arange(V + 1, max_m + 1, dtype=np.int32)
                C_pos[ms * k] += bk * alpha_full[ms]

    # Reconstruct A and B to verify exact Vaughan identity to machine precision
    A = np.zeros(N + 1, dtype=np.float64)
    A[: min(U, N) + 1] = Lambda[: min(U, N) + 1]

    B = np.zeros(N + 1, dtype=np.float64)
    # B(n) = sum_{d <= V} mu(d) log(n/d) - sum_{d <= V, k <= U} mu(d) Lambda(k) 1_{dk | n}
    # Easier: B1 = mu_{<=V} * log, B2 = (mu_{<=V} * Lambda_{<=U}) * 1
    log_arr = np.zeros(N + 1, dtype=np.float64)
    log_arr[1:] = np.log(np.arange(1, N + 1, dtype=np.float64))
    for d in range(1, min(V, N) + 1):
        md = int(mu[d])
        if md != 0:
            max_q = N // d
            qs = np.arange(1, max_q + 1, dtype=np.int32)
            B[qs * d] += md * log_arr[qs]

    conv_mu_lam = np.zeros(min(N, U * V) + 1, dtype=np.float64)
    for d in range(1, min(V, N) + 1):
        md = int(mu[d])
        if md != 0:
            max_k = min(U, len(conv_mu_lam) - 1) // d if d > 0 else 0
            # Wait: dk <= min(N, U*V) with k <= U
            max_k = min(U, (len(conv_mu_lam) - 1) // d)
            if max_k >= 1:
                ks = np.arange(1, max_k + 1, dtype=np.int32)
                conv_mu_lam[ks * d] += md * Lambda[ks]

    nz_t = np.nonzero(conv_mu_lam)[0]
    for t in nz_t:
        val = conv_mu_lam[t]
        B[int(t) :: int(t)] -= val

    recon_err = float(np.max(np.abs(Lambda[1 : N + 1] - (A[1 : N + 1] + B[1 : N + 1] - C_pos[1 : N + 1]))))
    return {
        "C_pos": C_pos,
        "alpha": alpha_full,
        "recon_err": recon_err,
    }


def precompute_kloosterman_table(D_lo: int, D_hi: int, u_val: int = 1) -> Dict[int, np.ndarray]:
    """
    Fast exact lookup table: table[c][a] = S(a, u_val; c) for all 0 <= a < c,
    computed via single FFT per modulus c:
      S(a, u; c) = sum_{(x, c)=1} e((a*x + u*inv(x))/c) = (c * ifft(g))[a].real
    Exact to machine precision (< 1e-13).
    """
    table: Dict[int, np.ndarray] = {}
    for c in range(D_lo, D_hi + 1):
        if c == 1:
            table[1] = np.array([1.0], dtype=np.float64)
            continue
        g = np.zeros(c, dtype=np.complex128)
        two_pi_over_c = 2.0 * math.pi / c
        u_mod = u_val % c
        for x in range(1, c):
            if math.gcd(x, c) == 1:
                inv_x = pow(x, -1, c)
                ang = two_pi_over_c * ((u_mod * inv_x) % c)
                g[x] = complex(math.cos(ang), math.sin(ang))
        # ifft(g)[a] = (1/c) sum_x g[x] exp(+2*pi*i * a * x / c)
        S_all = (np.fft.ifft(g) * c).real
        table[c] = S_all
    return table


# =============================================================================
# 1. ATTACK 1: SPECTRAL RECIPROCITY & CROSS-LEVEL KLOOSTERMAN COHERENCE
# =============================================================================

def verify_bezout_reciprocity_exact() -> Dict:
    """
    Machine-precision numerical verification of the EXACT 2-step Bezout / Spectral
    Reciprocity transformation on Sigma(r; D, H):
      Step 1 (Poisson in h + Bezout):
        sum_{h in Z} V(h/H) S(h A inv(r), u; c)
          = H sum_{(y, c)=1} Vhat(H y / c) e(-u A / (c r y)) e(+u A inv(c) / (r y))
        for EVERY modulus c with (c, A r) = 1.
      Step 2 (Poisson in c mod r y):
        H sum_{(c, ry)=1} f_y(c) e(+u A inv(c) / (r y))
          = H sum_{y != 0} (1/(r|y|)) sum_{v in Z} S(u A, v; r|y|) I_y(v)
        where f_y(x) = (1/x) W((x-D)/Delta) Vhat(Hy/x) e(-u A / (x r y)).
    """
    # Part 1: Verify Step 1 on actual Goldbach parameters (N=10000, k1=101, k2=103)
    N_g, k1_g, k2_g = 10000, 101, 103
    r_g = k1_g * k2_g
    A_g = N_g * (k2_g - k1_g)
    u_g = 1
    H_g = 16.0
    # Find coprime moduli c in [20, 60] with (c, A_g * r_g) = 1
    test_cs = [c for c in range(21, 60) if math.gcd(c, A_g * r_g) == 1][:6]
    ks_tbl = precompute_kloosterman_table(min(test_cs), max(test_cs), u_g)
    h_lim = int(math.ceil(6.5 * H_g))
    hs = np.arange(-h_lim, h_lim + 1, dtype=np.int64)
    V_h = np.exp(-math.pi * (hs / H_g) ** 2)

    max_step1_err = 0.0
    step1_samples = []
    for c in test_cs:
        inv_r = pow(r_g % c, -1, c)
        base_a = (A_g * inv_r) % c
        a_mod = (hs * base_a) % c
        lhs = float(np.sum(V_h * ks_tbl[c][a_mod]))

        # RHS via exact Bezout identity
        y_lim = int(math.ceil(6.5 * c / H_g)) + 2
        rhs = 0.0 + 0.0j
        for y in range(-y_lim, y_lim + 1):
            if y == 0 or math.gcd(abs(y), c) != 1:
                continue
            vhat = math.exp(-math.pi * (H_g * y / c) ** 2)
            # Phase e(-u A inv(r y) / c) == e(-u A / (c r y)) * e(+u A inv(c) / (r y))
            ry = r_g * y
            # Bezout holds for positive modulus |ry|:
            # inv(ry)_c / c + inv(c)_{|ry|} / |ry| = 1 / (c |ry|) * sgn(y)
            # Let's check exact identity for signed y:
            # (-u A inv(r y) / c) mod 1:
            inv_ry_c = pow(ry % c, -1, c)
            ph_direct = -((u_g * A_g * inv_ry_c) % c) / c

            # Exact Bezout split using positive modulus q = r_g * abs(y):
            q_abs = r_g * abs(y)
            inv_c_q = pow(c % q_abs, -1, q_abs)
            # For y > 0: inv(q)_c / c + inv(c)_q / q = 1 / (c q) mod 1
            #   => -u A inv(q)_c / c = -u A / (c q) + u A inv(c)_q / q (mod 1)
            # For y < 0: inv(-q)_c = -inv(q)_c => -u A inv(-q)_c / c = +u A inv(q)_c / c
            #   = +u A / (c q) - u A inv(c)_q / q (mod 1) = -u A / (c r y) + sgn(y) u A inv(c)_q / q
            sgn = 1 if y > 0 else -1
            ph_bezout = -(u_g * A_g) / (c * r_g * y) + sgn * ((u_g * A_g * inv_c_q) % q_abs) / q_abs
            # Verify phase equivalence
            err_ph = abs(np.exp(2j * math.pi * ph_direct) - np.exp(2j * math.pi * ph_bezout))
            assert err_ph < 1e-12, f"Bezout phase mismatch {err_ph}"
            rhs += H_g * vhat * np.exp(2j * math.pi * ph_bezout)

        err = abs(lhs - rhs.real)
        max_step1_err = max(max_step1_err, err, abs(rhs.imag))
        step1_samples.append({"c": c, "lhs": lhs, "rhs": float(rhs.real), "abs_err": float(err)})

    # Part 2: Verify FULL 2-step Primal == Mid == Dual Reciprocity (including Poisson in c mod r*y)
    # Use clean coprime benchmark: r = 3*5 = 15, A = 997 (prime > 3*D), D = 18, Delta = 2.5, H = 7.0
    r2 = 15
    A2 = 997
    u2 = 1
    D2 = 18.0
    Delta2 = 2.5
    H2 = 7.0
    c_min, c_max = 4, 34  # Gaussian weight < 1e-19 outside [4, 34]
    ks_tbl2 = precompute_kloosterman_table(c_min, c_max, u2)
    h_lim2 = int(math.ceil(6.0 * H2))
    hs2 = np.arange(-h_lim2, h_lim2 + 1, dtype=np.int64)
    V_h2 = np.exp(-math.pi * (hs2 / H2) ** 2)

    # Primal sum: sum_{(c, r)=1} (1/c) W(c) sum_h V(h/H) S(h A inv(r), u; c)
    sigma_primal = 0.0
    for c in range(c_min, c_max + 1):
        if math.gcd(c, r2) != 1:
            continue
        assert math.gcd(c, A2) == 1
        wc = math.exp(-math.pi * ((c - D2) / Delta2) ** 2) / c
        inv_r = pow(r2 % c, -1, c)
        a_mod = (hs2 * ((A2 * inv_r) % c)) % c
        sigma_primal += wc * float(np.sum(V_h2 * ks_tbl2[c][a_mod]))

    # Mid sum (after Poisson in h + Bezout)
    y_max2 = int(math.ceil(6.0 * c_max / H2)) + 2
    sigma_mid = 0.0 + 0.0j
    for y in range(-y_max2, y_max2 + 1):
        if y == 0:
            continue
        q_abs = r2 * abs(y)
        sgn = 1 if y > 0 else -1
        for c in range(c_min, c_max + 1):
            if math.gcd(c, q_abs) != 1:
                continue
            wc = math.exp(-math.pi * ((c - D2) / Delta2) ** 2) / c
            vhat = math.exp(-math.pi * (H2 * y / c) ** 2)
            inv_c_q = pow(c % q_abs, -1, q_abs)
            ph = -(u2 * A2) / (c * r2 * y) + sgn * ((u2 * A2 * inv_c_q) % q_abs) / q_abs
            sigma_mid += H2 * wc * vhat * np.exp(2j * math.pi * ph)

    # Dual sum (after Poisson in c mod r*|y|):
    # For each y != 0, q = r*|y|:
    #   sum_{(c, q)=1} f_y(c) e(sgn * u A inv(c) / q)
    #     = (1/q) sum_{v in Z} S(v, sgn*u*A; q) * int f_y(x) e(-v x / q) dx
    # Since f_y(x) is smooth & localized in [4, 34], trapezoidal rule with dx = 0.02 is exact to 1e-13!
    xs_grid = np.linspace(3.0, 35.0, 3201)
    dx_grid = xs_grid[1] - xs_grid[0]
    sigma_dual = 0.0 + 0.0j
    for y in range(-y_max2, y_max2 + 1):
        if y == 0:
            continue
        # Quick check if y contributes > 1e-15
        if math.exp(-math.pi * (H2 * y / c_max) ** 2) < 1e-16:
            continue
        q_abs = r2 * abs(y)
        sgn = 1 if y > 0 else -1
        # Evaluate smooth kernel f_y(x) on grid
        fx = (
            (1.0 / xs_grid)
            * np.exp(-math.pi * ((xs_grid - D2) / Delta2) ** 2)
            * np.exp(-math.pi * (H2 * y / xs_grid) ** 2)
            * np.exp(-2j * math.pi * (u2 * A2) / (xs_grid * r2 * y))
        )
        # Dual frequency range |v| <= V_max: Arch phase derivative is A2/(x^2 * r2 * y),
        # so stationary phase shift is v/q ~ -A2/(x^2 r2 y) => |v| ~ A2 / x^2 + 6 * q / Delta2
        v_max = int(math.ceil(A2 / (c_min * c_min) + 6.0 * q_abs / Delta2)) + 20
        # Precompute Kloosterman S(v, sgn*u*A2; q_abs) for all v mod q_abs via single FFT!
        g_q = np.zeros(q_abs, dtype=np.complex128)
        b_mod = (sgn * u2 * A2) % q_abs
        tp_q = 2.0 * math.pi / q_abs
        for x_res in range(1, q_abs):
            if math.gcd(x_res, q_abs) == 1:
                inv_x = pow(x_res, -1, q_abs)
                ang = tp_q * ((b_mod * inv_x) % q_abs)
                g_q[x_res] = complex(math.cos(ang), math.sin(ang))
        ks_q = (np.fft.ifft(g_q) * q_abs).real

        vs = np.arange(-v_max, v_max + 1, dtype=np.int64)
        # Compute integrals I(v) = sum fx * exp(-2pi i v x / q) * dx via matrix/vectorized dot
        # Keep memory tiny: chunk vs
        y_contrib = 0.0 + 0.0j
        chunk = 256
        for start in range(0, len(vs), chunk):
            vc = vs[start : start + chunk]
            exps = np.exp((-2j * math.pi / q_abs) * (vc[:, None] * xs_grid[None, :]))
            ints = (exps @ fx) * dx_grid
            ks_vals = ks_q[vc % q_abs]
            y_contrib += np.sum(ks_vals * ints)
        sigma_dual += (H2 / q_abs) * y_contrib

    err_primal_mid = abs(sigma_primal - sigma_mid.real)
    err_primal_dual = abs(sigma_primal - sigma_dual.real)
    assert max_step1_err < 1e-10, f"Step 1 Bezout verification failed: {max_step1_err}"
    assert err_primal_mid < 1e-10, f"Full primal-mid failed: {err_primal_mid}"
    assert err_primal_dual < 1e-9, f"Full primal-dual failed: {err_primal_dual}"

    return {
        "step1_goldbach_N": N_g,
        "step1_level_r": r_g,
        "step1_max_abs_err": float(max_step1_err),
        "step1_samples": step1_samples[:3],
        "full_2step_benchmark": {
            "r": r2,
            "A": A2,
            "D": D2,
            "H": H2,
            "sigma_primal": float(sigma_primal),
            "sigma_mid": float(sigma_mid.real),
            "sigma_dual": float(sigma_dual.real),
            "abs_err_primal_vs_mid": float(err_primal_mid),
            "abs_err_primal_vs_dual": float(err_primal_dual),
            "imag_residual_dual": float(abs(sigma_dual.imag)),
        },
    }


def analyze_coherence_matrix(
    V_mat: np.ndarray,
    pairs: List[Tuple[int, int]],
    label: str,
) -> Dict:
    """
    Given matrix V_mat of shape (L, dim) where each row is the profile vector for level r_i = k1*k2:
    Compute normalized coherence matrix C = V_norm @ V_norm^T, split off-diagonal entries into
    shared-prime pairs (gcd(r_i, r_j) > 1) vs coprime pairs (gcd(r_i, r_j) == 1),
    and compare eigenvalue spectrum against Marchenko-Pastur random-matrix baseline.
    """
    L, dim = V_mat.shape
    norms = np.linalg.norm(V_mat, axis=1)
    valid = norms > 1e-14
    V_use = V_mat[valid] / norms[valid][:, None]
    pairs_use = [pairs[i] for i in range(L) if valid[i]]
    Lu = len(pairs_use)

    C = V_use @ V_use.T
    shared_vals = []
    coprime_vals = []
    all_off = []
    for i in range(Lu):
        k1i, k2i = pairs_use[i]
        for j in range(i + 1, Lu):
            k1j, k2j = pairs_use[j]
            val = float(C[i, j])
            all_off.append(val)
            if k1i == k1j or k1i == k2j or k2i == k1j or k2i == k2j:
                shared_vals.append(val)
            else:
                coprime_vals.append(val)

    all_off_np = np.array(all_off, dtype=np.float64)
    shared_np = np.array(shared_vals, dtype=np.float64) if shared_vals else np.array([0.0])
    cop_np = np.array(coprime_vals, dtype=np.float64) if coprime_vals else np.array([0.0])

    evals = np.linalg.eigvalsh(C)[::-1]  # descending
    mp_gamma = Lu / float(dim)
    mp_upper = (1.0 + math.sqrt(mp_gamma)) ** 2
    # Effective rank (participation ratio): (sum lambda)^2 / sum(lambda^2) = L^2 / ||C||_F^2
    frob_sq = float(np.sum(evals ** 2))
    eff_rank = (Lu * Lu) / frob_sq if frob_sq > 0 else 0.0
    # Expected Frobenius norm squared for random isotropic unit vectors in R^dim:
    # E[||C||_F^2] = L + L(L-1)/dim => eff_rank_rand = L / (1 + (L-1)/dim)
    eff_rank_rand = Lu / (1.0 + (Lu - 1.0) / float(dim))

    # Effective coordinate dimension n_eff = (sum_c var_c)^2 / (sum_c var_c^2)
    # where var_c = mean over levels of V_mat[:, c]^2 (captures zero-masking & Hann window!)
    col_var = np.mean(V_mat[valid] ** 2, axis=0)
    sum_cv = float(np.sum(col_var))
    sum_cv2 = float(np.sum(col_var ** 2))
    n_eff = (sum_cv * sum_cv) / sum_cv2 if sum_cv2 > 0 else float(dim)
    eff_rand_rms = 1.0 / math.sqrt(n_eff)

    return {
        "label": label,
        "num_levels_L": Lu,
        "vector_dim": dim,
        "effective_dim_n_eff": float(n_eff),
        "random_rms_baseline_1_over_sqrt_dim": 1.0 / math.sqrt(dim),
        "eff_random_rms_1_over_sqrt_neff": float(eff_rand_rms),
        "all_offdiag_mean": float(np.mean(all_off_np)),
        "all_offdiag_rms": float(np.sqrt(np.mean(all_off_np ** 2))),
        "all_offdiag_max_abs": float(np.max(np.abs(all_off_np))),
        "rms_over_random_baseline": float(np.sqrt(np.mean(all_off_np ** 2)) * math.sqrt(dim)),
        "rms_over_eff_baseline": float(np.sqrt(np.mean(all_off_np ** 2)) * math.sqrt(n_eff)),
        "shared_prime_count": len(shared_vals),
        "shared_prime_mean": float(np.mean(shared_np)),
        "shared_prime_rms": float(np.sqrt(np.mean(shared_np ** 2))),
        "coprime_count": len(coprime_vals),
        "coprime_mean": float(np.mean(cop_np)),
        "coprime_rms": float(np.sqrt(np.mean(cop_np ** 2))),
        "lambda_max": float(evals[0]),
        "lambda_second": float(evals[1]) if len(evals) > 1 else 0.0,
        "mp_upper_edge": float(mp_upper),
        "lambda_max_over_mp_edge": float(evals[0] / mp_upper),
        "effective_rank": float(eff_rank),
        "effective_rank_random_baseline": float(eff_rank_rand),
        "eff_rank_ratio": float(eff_rank / eff_rank_rand),
    }


def run_attack1_spectral_reciprocity(tbl: Dict[str, np.ndarray]) -> Dict:
    """
    Attack 1:
      1) Exact Bezout / Spectral Reciprocity numerical proof-check (< 1e-10).
      2) Cross-level Kloosterman coherence matrix C_mod(r1, r2) and C_h(r1, r2)
         at N = 50,000 and 100,000 for delta in {1/3, 0.40, 0.45}, BOTH sharp & smooth h,
         separating shared-prime vs coprime levels + Marchenko-Pastur eigenvalue audit.
      3) Exact truncated-geometric-series / Sato-Tate variance prediction explaining
         Round 3A's 1.35 RMS at delta = 0.45, plus direct bilinear level-averaging cancellation.
    """
    print("[Attack 1] Running Spectral Reciprocity & Cross-Level Kloosterman Coherence...")
    primes = tbl["primes"]
    bezout_check = verify_bezout_reciprocity_exact()

    results_by_N = []
    for N in [50000, 100000]:
        sqN = math.sqrt(N)
        M = sqN
        # Choose 12 primes in [0.5*sqrt(N), sqrt(N)] (so K = 0.5*sqrt(N), k in [K, 2K])
        # giving 66 distinct unordered levels r = k1*k2 and 132 ordered pairs!
        k_pool_all = primes[(primes >= int(0.55 * sqN)) & (primes <= int(1.0 * sqN))]
        k_pool = [int(p) for p in k_pool_all if N % int(p) != 0][:12]
        assert len(k_pool) == 12
        pairs_unord = [(k_pool[i], k_pool[j]) for i in range(12) for j in range(i + 1, 12)]
        pairs_ord = [(k_pool[i], k_pool[j]) for i in range(12) for j in range(12) if i != j]

        # Also test a second window [sqrt(N), 2*sqrt(N)] (K = sqrt(N)) with 10 primes (45 pairs)
        k_hi_all = primes[(primes >= int(sqN)) & (primes <= int(2.0 * sqN))]
        k_hi = [int(p) for p in k_hi_all if N % int(p) != 0][:10]
        pairs_hi = [(k_hi[i], k_hi[j]) for i in range(10) for j in range(i + 1, 10)]

        delta_records = []
        for delta in [1.0 / 3.0, 0.40, 0.45]:
            D_hi = int(round(N ** delta))
            D_lo = max(4, D_hi // 2)
            H = max(3, int(math.ceil((D_hi * D_hi) / M)))
            u_val = 1

            ks_tbl = precompute_kloosterman_table(D_lo, D_hi, u_val)
            d_list = np.arange(D_lo, D_hi + 1, dtype=np.int64)
            n_d = len(d_list)
            h_vec = np.arange(1, H + 1, dtype=np.int64)
            # Smooth Hann weight on h in [1, H], normalized to match L^1 mean = 1 (2*sin^2)
            w_h_smooth = 2.0 * (np.sin(math.pi * h_vec / (H + 1.0)) ** 2)
            # Smooth Hann weight on d1 in [D_lo, D_hi], normalized mean = 1
            w_d_smooth = 2.0 * (np.sin(math.pi * (np.arange(1, n_d + 1)) / (n_d + 1.0)) ** 2)

            # Exact Katz / Parseval random-phase variance for BOTH sharp and smooth h:
            # (a) naive coprime (a, d1)=1 average, AND
            # (b) exact g-aware average accounting for g = gcd(N, d1) (since 4|N, 25|N kill 4|d1, 25|d1!)
            var_sharp_exact = 0.0
            var_smooth_exact = 0.0
            var_sharp_gaware = 0.0
            var_smooth_gaware = 0.0
            for idx_d, d1 in enumerate(d_list):
                d1_i = int(d1)
                ks_d = ks_tbl[d1_i]
                cop_a = np.array([a for a in range(1, d1_i) if math.gcd(a, d1_i) == 1], dtype=np.int64)
                ah = (cop_a[:, None] * h_vec[None, :]) % d1_i
                vals = ks_d[ah]
                sum_sh = np.sum(vals, axis=1) / d1_i
                sum_sm = (vals @ w_h_smooth) / d1_i
                var_sharp_exact += float(np.mean(sum_sh ** 2))
                var_smooth_exact += float(np.mean(sum_sm ** 2)) * (w_d_smooth[idx_d] ** 2)

                # Exact g-aware: base_a = N*(k2-k1)*inv(r) mod d1 has gcd(base_a, d1) = gcd(N*(k2-k1), d1)
                # Since N is even and k2-k1 is even, g0 = gcd(2*N, d1) divides base_a (typical g = gcd(N, d1))
                g0 = math.gcd(N, d1_i)
                # For random (k2-k1) even: if d1 divisible by 4 or 25, g0 >= 4 or 25 => S == 0!
                allowed_a = np.array([a for a in range(0, d1_i, g0) if math.gcd(a // g0, d1_i // g0) == 1], dtype=np.int64)
                if len(allowed_a) > 0:
                    ah_g = (allowed_a[:, None] * h_vec[None, :]) % d1_i
                    vals_g = ks_d[ah_g]
                    sh_g = np.sum(vals_g, axis=1) / d1_i
                    sm_g = (vals_g @ w_h_smooth) / d1_i
                    var_sharp_gaware += float(np.mean(sh_g ** 2))
                    var_smooth_gaware += float(np.mean(sm_g ** 2)) * (w_d_smooth[idx_d] ** 2)

            # Build profile vectors for all 66 unordered levels in [0.5*sqrt(N), sqrt(N)]
            L = len(pairs_unord)
            V_mod_sharp = np.zeros((L, n_d), dtype=np.float64)
            V_mod_smooth = np.zeros((L, n_d), dtype=np.float64)
            V_h_sharp = np.zeros((L, H), dtype=np.float64)
            V_h_smooth = np.zeros((L, H), dtype=np.float64)
            sigmas_sharp = np.zeros(L, dtype=np.float64)
            sigmas_smooth = np.zeros(L, dtype=np.float64)

            for p_idx, (k1, k2) in enumerate(pairs_unord):
                r_lvl = k1 * k2
                diff = k2 - k1
                for idx_d, d1 in enumerate(d_list):
                    d1_i = int(d1)
                    if math.gcd(d1_i, r_lvl) != 1:
                        continue
                    inv_r = pow(r_lvl % d1_i, -1, d1_i)
                    base_a = (N * diff * inv_r) % d1_i
                    a_vec = (h_vec * base_a) % d1_i
                    ks_vec = ks_tbl[d1_i][a_vec]  # length H
                    V_mod_sharp[p_idx, idx_d] = float(np.sum(ks_vec)) / d1_i
                    V_mod_smooth[p_idx, idx_d] = float(np.dot(ks_vec, w_h_smooth)) * w_d_smooth[idx_d] / d1_i
                    V_h_sharp[p_idx, :] += ks_vec / d1_i
                    V_h_smooth[p_idx, :] += ks_vec * (w_d_smooth[idx_d] / d1_i)
                sigmas_sharp[p_idx] = float(np.sum(V_mod_sharp[p_idx]))
                sigmas_smooth[p_idx] = float(np.sum(V_mod_smooth[p_idx]))

            # Also compute ordered-pair bilinear sum S_bilin = sum_{i != j} Sigma(k_i, k_j)
            # Note: for (k2, k1), diff = -(k2 - k1), so a_vec -> (-a_vec) % d1
            bilin_sharp_vals = []
            bilin_smooth_vals = []
            for (k1, k2) in pairs_ord:
                r_lvl = k1 * k2
                diff = k2 - k1
                s_sh = 0.0
                s_sm = 0.0
                for idx_d, d1 in enumerate(d_list):
                    d1_i = int(d1)
                    if math.gcd(d1_i, r_lvl) != 1:
                        continue
                    inv_r = pow(r_lvl % d1_i, -1, d1_i)
                    base_a = (N * diff * inv_r) % d1_i
                    a_vec = (h_vec * base_a) % d1_i
                    ks_vec = ks_tbl[d1_i][a_vec]
                    s_sh += float(np.sum(ks_vec)) / d1_i
                    s_sm += float(np.dot(ks_vec, w_h_smooth)) * w_d_smooth[idx_d] / d1_i
                bilin_sharp_vals.append(s_sh)
                bilin_smooth_vals.append(s_sm)

            b_sh = np.array(bilin_sharp_vals, dtype=np.float64)
            b_sm = np.array(bilin_smooth_vals, dtype=np.float64)

            # High-window [sqrt(N), 2*sqrt(N)] coherence check at delta = 0.45
            hi_coh = None
            if abs(delta - 0.45) < 1e-6:
                L_hi = len(pairs_hi)
                V_hi_mod = np.zeros((L_hi, n_d), dtype=np.float64)
                for p_idx, (k1, k2) in enumerate(pairs_hi):
                    r_lvl = k1 * k2
                    diff = k2 - k1
                    for idx_d, d1 in enumerate(d_list):
                        d1_i = int(d1)
                        if math.gcd(d1_i, r_lvl) != 1:
                            continue
                        inv_r = pow(r_lvl % d1_i, -1, d1_i)
                        base_a = (N * diff * inv_r) % d1_i
                        a_vec = (h_vec * base_a) % d1_i
                        V_hi_mod[p_idx, idx_d] = float(np.dot(ks_tbl[d1_i][a_vec], w_h_smooth)) * w_d_smooth[idx_d] / d1_i
                hi_coh = analyze_coherence_matrix(V_hi_mod, pairs_hi, "hi_window_[sqrtN,2sqrtN]_smooth")

            coh_mod_sharp = analyze_coherence_matrix(V_mod_sharp, pairs_unord, "C_mod_sharp")
            coh_mod_smooth = analyze_coherence_matrix(V_mod_smooth, pairs_unord, "C_mod_smooth")
            # Also restrict C_mod to moduli coprime to N (removing 4|d1, 25|d1 arithmetic zero mask!)
            cop_d_mask = np.array([math.gcd(int(d1), N) == 1 for d1 in d_list], dtype=bool)
            coh_mod_copN_sharp = analyze_coherence_matrix(V_mod_sharp[:, cop_d_mask], pairs_unord, "C_mod_copN_sharp")
            coh_h_sharp = analyze_coherence_matrix(V_h_sharp, pairs_unord, "C_h_sharp")
            coh_h_smooth = analyze_coherence_matrix(V_h_smooth, pairs_unord, "C_h_smooth")

            rms_sh = float(np.sqrt(np.mean(sigmas_sharp ** 2)))
            rms_sm = float(np.sqrt(np.mean(sigmas_smooth ** 2)))
            pred_rms_sh = math.sqrt(var_sharp_exact)
            pred_rms_sm = math.sqrt(var_smooth_exact)
            pred_rms_sh_g = math.sqrt(var_sharp_gaware)
            pred_rms_sm_g = math.sqrt(var_smooth_gaware)
            kuz_gl2_grh = sqN * math.sqrt(H)

            delta_records.append({
                "delta": delta,
                "D_range": [D_lo, D_hi],
                "H_dual": H,
                "H_over_D_mid": H / (0.5 * (D_lo + D_hi)),
                "frac_zero_moduli_4_or_25": float(np.mean(np.all(V_mod_sharp == 0.0, axis=0))),
                "rms_Sigma_sharp": rms_sh,
                "pred_Katz_Parseval_rms_sharp": pred_rms_sh,
                "pred_gaware_rms_sharp": pred_rms_sh_g,
                "sharp_actual_over_pred_gaware": rms_sh / pred_rms_sh_g if pred_rms_sh_g > 0 else 0.0,
                "rms_Sigma_smooth": rms_sm,
                "pred_Katz_Parseval_rms_smooth": pred_rms_sm,
                "pred_gaware_rms_smooth": pred_rms_sm_g,
                "smooth_actual_over_pred_gaware": rms_sm / pred_rms_sm_g if pred_rms_sm_g > 0 else 0.0,
                "ideal_sqrt_H": math.sqrt(H),
                "Kuznetsov_GL2_GRH_K_sqrtH": kuz_gl2_grh,
                "GL2_GRH_over_actual_sharp": kuz_gl2_grh / rms_sh if rms_sh > 0 else 0.0,
                "GL2_GRH_over_actual_smooth": kuz_gl2_grh / rms_sm if rms_sm > 0 else 0.0,
                "bilinear_level_averaging": {
                    "num_ordered_pairs": len(pairs_ord),
                    "signed_sum_sharp": float(np.sum(b_sh)),
                    "abs_sum_sharp": float(np.sum(np.abs(b_sh))),
                    "sqrt_M_rms_sharp": float(math.sqrt(len(b_sh)) * np.sqrt(np.mean(b_sh ** 2))),
                    "z_score_sharp": float(np.sum(b_sh) / (math.sqrt(len(b_sh)) * np.sqrt(np.mean(b_sh ** 2)))),
                    "signed_sum_smooth": float(np.sum(b_sm)),
                    "abs_sum_smooth": float(np.sum(np.abs(b_sm))),
                    "sqrt_M_rms_smooth": float(math.sqrt(len(b_sm)) * np.sqrt(np.mean(b_sm ** 2))),
                    "z_score_smooth": float(np.sum(b_sm) / (math.sqrt(len(b_sm)) * np.sqrt(np.mean(b_sm ** 2)))),
                },
                "coherence_mod_sharp": coh_mod_sharp,
                "coherence_mod_smooth": coh_mod_smooth,
                "coherence_mod_copN_sharp": coh_mod_copN_sharp,
                "coherence_h_sharp": coh_h_sharp,
                "coherence_h_smooth": coh_h_smooth,
                "coherence_hi_window_smooth": hi_coh,
            })

        results_by_N.append({
            "N": N,
            "k_pool_lo": k_pool,
            "k_pool_hi": k_hi,
            "delta_sweep": delta_records,
        })

    return {
        "bezout_reciprocity_verification": bezout_check,
        "cross_level_coherence_by_N": results_by_N,
    }


# =============================================================================
# 2. ATTACK 2: ADDITIVE ENERGY, HIGHER L^p NORMS, GOWERS U^2/U^3, & DECOUPLING
# =============================================================================

def build_major_arc_mask(M_fft: int, N: int, Q: int, mode: str = "standard") -> np.ndarray:
    """
    Build boolean mask of major arcs on the FFT frequency grid j / M_fft (0 <= j < M_fft).
      mode == 'standard': half-width Q / N around reduced a/q, 1 <= q <= Q (disjoint for 2 Q^3 < N).
      mode == 'deep_farey': half-width 1 / (2 q Q) around reduced a/q, 1 <= q <= Q (strictly disjoint).
    """
    mask = np.zeros(M_fft, dtype=bool)
    for q in range(1, Q + 1):
        if mode == "standard":
            hw = Q / float(N)
        elif mode == "deep_farey":
            hw = 1.0 / (2.0 * q * Q)
        else:
            raise ValueError(mode)
        rad = int(math.floor(hw * M_fft))
        for a in range(q):
            if math.gcd(a, q) != 1:
                continue
            center = int(round((a / float(q)) * M_fft)) % M_fft
            lo = center - rad
            hi = center + rad
            if lo < 0:
                mask[0 : hi + 1] = True
                mask[M_fft + lo : M_fft] = True
            elif hi >= M_fft:
                mask[lo:M_fft] = True
                mask[0 : hi - M_fft + 1] = True
            else:
                mask[lo : hi + 1] = True
    return mask


def compute_fourier_lp_metrics(
    f_hat: np.ndarray,
    N: int,
    W: int,
    mask_maj1: np.ndarray,
    mask_maj2: np.ndarray,
) -> Dict:
    """Compute exact L^2, L^4, L^6, L^8 norms, additive energy, and minor-arc kurtosis."""
    M_fft = len(f_hat)
    abs2 = (f_hat.real ** 2) + (f_hat.imag ** 2)
    abs4 = abs2 * abs2
    abs6 = abs4 * abs2
    abs8 = abs4 * abs4

    # Full circle (exact zero-aliased moments!)
    m2_full = float(np.mean(abs2))
    m4_full = float(np.mean(abs4))
    m6_full = float(np.mean(abs6))
    m8_full = float(np.mean(abs8))

    def arc_stats(mask_min: np.ndarray) -> Dict:
        meas = float(np.mean(mask_min))
        # Integrals int_m |fhat|^{2k} d alpha = mean over full grid of (1_m * |fhat|^{2k})
        int2 = float(np.mean(abs2[mask_min])) * meas
        int4 = float(np.mean(abs4[mask_min])) * meas
        int6 = float(np.mean(abs6[mask_min])) * meas
        int8 = float(np.mean(abs8[mask_min])) * meas
        # Conditional averages E_m[|fhat|^{2k}] = int_{2k} / meas
        avg2 = int2 / meas if meas > 0 else 0.0
        avg4 = int4 / meas if meas > 0 else 0.0
        avg6 = int6 / meas if meas > 0 else 0.0
        avg8 = int8 / meas if meas > 0 else 0.0
        k4 = avg4 / (avg2 ** 2) if avg2 > 0 else 0.0
        k6 = avg6 / (avg2 ** 3) if avg2 > 0 else 0.0
        k8 = avg8 / (avg2 ** 4) if avg2 > 0 else 0.0
        # Prompt's N-normalized kurtosis ||fhat||_4^4 / (||fhat||_2^4 / N)
        k4_N_scaled = int4 / ((int2 ** 2) / N) if int2 > 0 else 0.0
        return {
            "meas_minor": meas,
            "L2_sq_minor": int2,
            "L2_minor_frac": int2 / m2_full if m2_full > 0 else 0.0,
            "L4_4_minor": int4,
            "L4_minor_norm": int4 ** 0.25,
            "L6_6_minor": int6,
            "L6_minor_norm": int6 ** (1.0 / 6.0),
            "L8_8_minor": int8,
            "L8_minor_norm": int8 ** 0.125,
            "kurtosis_k4_gauss2": k4,
            "kurtosis_k6_gauss6": k6,
            "kurtosis_k8_gauss24": k8,
            "kurtosis_k4_N_scaled": k4_N_scaled,
            "sup_abs_minor": float(math.sqrt(np.max(abs2[mask_min]))),
        }

    return {
        "L2_sq_full": m2_full,
        "E_plus_L4_4_full": m4_full,
        "W_times_E_plus": W * m4_full,
        "L4_full_norm": m4_full ** 0.25,
        "L6_6_full": m6_full,
        "L6_full_norm": m6_full ** (1.0 / 6.0),
        "L8_8_full": m8_full,
        "L8_full_norm": m8_full ** 0.125,
        "E_plus_over_L2_4": m4_full / (m2_full ** 2) if m2_full > 0 else 0.0,
        "minor_Q1_N13": arc_stats(~mask_maj1),
        "minor_Q2_N12": arc_stats(~mask_maj2),
    }


def compute_gowers_u2_u3(vec: np.ndarray, n_shifts: int = 512, exact_all: bool = False, seed: int = 42) -> Dict:
    """
    Compute Gowers U^2 and U^3 norms on Z/M_3 Z where M_3 = next_pow2(2*len(vec)+2):
      ||g||_{U^2}^4 = (1/M_3) sum_xi |ghat(xi)|^4  (exact additive energy on Z/M_3Z, zero wraparound)
      ||g||_{U^3}^8 = (1/M_3) sum_{h=0}^{M_3-1} ||Delta_h g||_{U^2}^4
    where Delta_h g(x) = g(x) * g(x + h mod M_3) and g is placed in [0, W-1] zero-padded to M_3.
    Note: For non-zero Delta_h g, we only need |h| < W!
    Wait: Since g is supported on [0, W-1], Delta_h g == 0 identically for W <= h <= M_3 - W!
    And Delta_{-h} g is just a shift of Delta_h g, so ||Delta_{-h} g||_{U^2}^4 == ||Delta_h g||_{U^2}^4!
    Thus ||g||_{U^3}^8 = (1/M_3) * ( ||Delta_0 g||_{U^2}^4 + 2 * sum_{h=1}^{W-1} ||Delta_h g||_{U^2}^4 )!
    """
    W = len(vec)
    M3 = 1 << int(math.ceil(math.log2(2 * W + 4)))

    # U^2 norm
    g_pad = np.zeros(M3, dtype=np.float64)
    g_pad[:W] = vec
    ghat = np.fft.rfft(g_pad)
    # Full sum |ghat|^4 using rfft symmetry (dc and nyquist appear once, interior twice)
    def rfft_sum_abs4(arr_rfft: np.ndarray) -> float:
        a2 = arr_rfft.real ** 2 + arr_rfft.imag ** 2
        a4 = a2 * a2
        # total sum over 0..M3-1
        return float(a4[0] + a4[-1] + 2.0 * np.sum(a4[1:-1]))

    u2_4 = rfft_sum_abs4(ghat) / M3
    # Note: on Z/M3Z with normalized mean-value expectation E_{x} = (1/M3) sum_x:
    # The standard additive-combinatorics normalization of Gowers norms uses E_x = (1/M3) sum_x:
    # ||g||_{U^2}^4 = E_{x,h1,h2} g(x)g(x+h1)g(x+h2)g(x+h1+h2) = (1/M3^3) sum_{a+b=c+d} g(a)g(b)g(c)g(d)
    #               = (1/M3^4) sum_xi |ghat(xi)|^4.
    # Here we report raw unnormalized sum-energy S_U2 = sum_{a+b=c+d} g(a)g(b)g(c)g(d) = (1/M3) sum |ghat|^4
    # AND S_U3 = sum_{x,h1,h2,h3} prod_{w in {0,1}^3} g(x + w.h) = sum_{h in Z} S_U2(Delta_h g)!
    # That convention is INDEPENDENT of zero-padding M3!
    # Check: S_U3 = S_U2(Delta_0 g) + 2 * sum_{h=1}^{W-1} S_U2(Delta_h g)!
    def energy_delta(h: int) -> Tuple[float, float]:
        """Return (full S_U2(Delta_h g), nondegenerate S_U2(Delta_h g) removing a=c,b=d & a=d,b=c)."""
        buf = np.zeros(M3, dtype=np.float64)
        if h == 0:
            v = vec * vec
            buf[:W] = v
        else:
            v = vec[: W - h] * vec[h:]
            buf[: W - h] = v
        fh = np.fft.rfft(buf)
        full_e = rfft_sum_abs4(fh) / M3
        l2_sq = float(np.dot(v, v))
        l4_4 = float(np.sum(v ** 4))
        nondeg_e = full_e - 2.0 * (l2_sq * l2_sq) + l4_4
        return full_e, nondeg_e

    e0, _ = energy_delta(0)
    if exact_all or W - 1 <= n_shifts:
        res_pos = [energy_delta(h) for h in range(1, W)]
        S_u3 = e0 + 2.0 * float(np.sum([x[0] for x in res_pos]))
        S_u3_nondeg = 2.0 * float(np.sum([x[1] for x in res_pos]))
        se_u3 = 0.0
    else:
        rng = np.random.default_rng(seed)
        small_k = min(32, W - 1)
        res_small = [energy_delta(h) for h in range(1, small_k + 1)]
        rem_lo = small_k + 1
        rem_count = (W - 1) - small_k
        n_samp = min(n_shifts, rem_count)
        hs_samp = rng.choice(np.arange(rem_lo, W), size=n_samp, replace=False)
        res_samp = [energy_delta(int(h)) for h in hs_samp]
        e_samp = np.array([x[0] for x in res_samp], dtype=np.float64)
        nd_samp = np.array([x[1] for x in res_samp], dtype=np.float64)
        est_rem = float(np.mean(e_samp)) * rem_count
        est_nd_rem = float(np.mean(nd_samp)) * rem_count
        se_rem = float(np.std(e_samp, ddof=1) / math.sqrt(n_samp)) * rem_count
        S_u3 = e0 + 2.0 * (float(np.sum([x[0] for x in res_small])) + est_rem)
        S_u3_nondeg = 2.0 * (float(np.sum([x[1] for x in res_small])) + est_nd_rem)
        se_u3 = 2.0 * se_rem

    ref_u2 = (2.0 / 3.0) / W
    ref_u3 = (1.0 / 3.0) / (W ** 4)
    return {
        "W": W,
        "S_U2_exact": float(u2_4),
        "S_U3_est": float(S_u3),
        "S_U3_nondeg_est": float(S_u3_nondeg),
        "S_U3_se": float(se_u3),
        "U2_over_uniform": float((u2_4 / ref_u2) ** 0.25) if u2_4 > 0 else 0.0,
        "U3_over_uniform": float((max(S_u3, 0.0) / ref_u3) ** 0.125) if S_u3 > 0 else 0.0,
        "U3_nondeg_over_uniform": float((max(S_u3_nondeg, 0.0) / ref_u3) ** 0.125) if S_u3_nondeg > 0 else 0.0,
        "U3_8_over_L2_8": float(S_u3 / (float(np.dot(vec, vec)) ** 4)) if np.dot(vec, vec) > 0 else 0.0,
        "diagonal_h0_share": float(e0 / S_u3) if S_u3 > 0 else 0.0,
    }


def run_attack2_additive_energy_and_decoupling(tbl: Dict[str, np.ndarray]) -> Dict:
    """
    Attack 2:
      Compare (i) Primes Lambda, (ii) Balanced semiprimes B_2 (q1, q2 > N^{1/3}),
      (iii) Sharp Vaughan Type II C(n), (iv) Smooth divisor d(n), and (v) diff P - B_2
      on [N/3, 2N/3] for N in {20k, 50k, 100k, 200k}.
    """
    print("[Attack 2] Running Additive Energy, Higher L^p Norms, Gowers U^2/U^3 & Hyperbola Decoupling...")
    is_prime = tbl["is_prime"]
    spf = tbl["spf"]
    d_cnt = tbl["d"]
    Lambda = tbl["Lambda"]
    primes = tbl["primes"]

    by_N = []
    unit_check_l4_err = None

    for N in [20000, 50000, 100000, 200000]:
        N1 = N // 3
        N2 = (2 * N) // 3
        W = N2 - N1 + 1
        M_fft = 1 << int(math.ceil(math.log2(4 * W + 16)))

        # Build sequences on [N1, N2] (indexed 0..W-1 corresponding to n = N1 + idx)
        ns = np.arange(N1, N2 + 1, dtype=np.int32)

        # (i) Primes Lambda
        raw_P = Lambda[N1 : N2 + 1].copy()

        # (ii) Balanced semiprimes B_2 = {q1*q2 in [N1, N2] : q1, q2 prime > N^{1/3}}
        z_cut = int(math.floor(N ** (1.0 / 3.0)))
        raw_B2 = np.zeros(W, dtype=np.float64)
        # Also record smaller prime factor q1(n) for every n in B_2 for hyperbola shells!
        b2_q1 = np.zeros(W, dtype=np.int32)
        p_lo_idx = int(np.searchsorted(primes, z_cut + 1))
        q1_max = int(math.isqrt(N2))
        for idx1 in range(p_lo_idx, len(primes)):
            q1 = int(primes[idx1])
            if q1 > q1_max:
                break
            q2_min = max(q1, (N1 + q1 - 1) // q1)
            q2_max = N2 // q1
            if q2_min > q2_max:
                continue
            i2_lo = int(np.searchsorted(primes, q2_min))
            i2_hi = int(np.searchsorted(primes, q2_max, side="right"))
            if i2_lo < i2_hi:
                q2s = primes[i2_lo:i2_hi]
                prods = q1 * q2s - N1
                raw_B2[prods] = 1.0
                b2_q1[prods] = q1

        # (iii) Sharp Vaughan Type II C(n) on [N1, N2] with U = V = round(N^{1/3})
        U = int(round(N ** (1.0 / 3.0)))
        v_s = build_vaughan_typeII_sharp(N2, U, U, tbl)
        assert v_s["recon_err"] < 1e-12, f"Vaughan recon failed at N={N}: {v_s['recon_err']}"
        raw_C = v_s["C_pos"][N1 : N2 + 1].copy()

        # (iv) Smooth divisor d(n)
        raw_d = d_cnt[N1 : N2 + 1].astype(np.float64)

        # Normalize all four to identical L^1 mass = 1.0
        l1_P = float(np.sum(np.abs(raw_P)))
        l1_B2 = float(np.sum(np.abs(raw_B2)))
        l1_C = float(np.sum(np.abs(raw_C)))
        l1_d = float(np.sum(np.abs(raw_d)))

        f_P = raw_P / l1_P
        f_B2 = raw_B2 / l1_B2
        f_C = raw_C / l1_C
        f_d = raw_d / l1_d
        f_diff = f_P - f_B2  # Pure minor-arc difference!

        seqs = {
            "primes_Lambda": f_P,
            "semiprimes_B2": f_B2,
            "vaughan_TypeII_C": f_C,
            "smooth_divisor_d": f_d,
            "diff_P_minus_B2": f_diff,
        }

        # Build exact zero-padded FFTs (note shift n = N1 + idx; phase e(N1 * alpha) does not affect |fhat|,
        # BUT for E_x(f, g) = sum_{n+m=N} f(n)g(m) we include exact shift e(N1*alpha) or evaluate directly!)
        fhats: Dict[str, np.ndarray] = {}
        for name, arr in seqs.items():
            buf = np.zeros(M_fft, dtype=np.float64)
            buf[:W] = arr
            # Note: numpy fft computes sum_{k=0}^{M-1} x_k exp(-2pi i k j / M) = fhat(-j/M),
            # which has identical |fhat|^p and exact phase conjugate. Let's use ifft * M for +2pi i!
            fhats[name] = np.fft.ifft(buf) * M_fft

        # Unit check at N = 20,000: compare FFT E_+(f_P) against exact self-convolution sum_s (f*f)(s)^2
        if N == 20000:
            conv_PP = np.convolve(f_P, f_P, mode="full")
            e_plus_direct = float(np.dot(conv_PP, conv_PP))
            e_plus_fft = float(np.mean(np.abs(fhats["primes_Lambda"]) ** 4))
            unit_check_l4_err = abs(e_plus_direct - e_plus_fft) / e_plus_direct
            assert unit_check_l4_err < 1e-12, f"FFT L^4 unit check failed: {unit_check_l4_err}"

        # Major-arc masks
        Q1 = max(5, int(math.floor(0.35 * (N ** (1.0 / 3.0)))))
        Q2 = max(10, int(math.floor(0.50 * math.sqrt(N))))
        mask_maj1 = build_major_arc_mask(M_fft, N, Q1, mode="standard")
        mask_maj2 = build_major_arc_mask(M_fft, N, Q2, mode="deep_farey")
        mask_min1 = ~mask_maj1

        seq_metrics = {}
        for name in seqs:
            seq_metrics[name] = compute_fourier_lp_metrics(fhats[name], N, W, mask_maj1, mask_maj2)

        # Exact Multiplicative-Additive Cross-Energy E_x(f, g) = sum_{n+m=N} f(n)g(m)
        # Note: n = N1 + i, m = N1 + j => n + m = N <=> i + j = N - 2*N1
        shift_idx = N - 2 * N1
        # Phase factor for n+m = N: int_0^1 (fhat_0(alpha) e(N1 alpha)) (ghat_0(alpha) e(N1 alpha)) e(-N alpha) d alpha
        # = int_0^1 fhat_0(alpha) ghat_0(alpha) e(-shift_idx * alpha) d alpha!
        j_grid = np.arange(M_fft, dtype=np.float64)
        phase_N = np.exp(-2j * math.pi * ((shift_idx * j_grid) % M_fft) / M_fft)

        base_names = ["primes_Lambda", "semiprimes_B2", "vaughan_TypeII_C", "smooth_divisor_d"]
        cross_energy = {}
        for i_a, na in enumerate(base_names):
            fa = seqs[na]
            fha = fhats[na]
            abs2_a = (fha.real ** 2) + (fha.imag ** 2)
            for nb in base_names[i_a:]:
                fb = seqs[nb]
                fhb = fhats[nb]
                abs2_b = (fhb.real ** 2) + (fhb.imag ** 2)
                # Direct exact sum_{n+m=N} f(n) g(m)
                i_lo = max(0, shift_idx - (W - 1))
                i_hi = min(W - 1, shift_idx)
                exact_Ex = float(np.dot(fa[i_lo : i_hi + 1], fb[shift_idx - i_lo : shift_idx - i_hi - 1 if shift_idx - i_hi > 0 else None : -1]))
                # Verify against FFT circle integral
                prod_fg = fha * fhb * phase_N
                fft_Ex = float(np.mean(prod_fg).real)
                assert abs(exact_Ex - fft_Ex) < 1e-12, f"Cross-energy FFT mismatch: {abs(exact_Ex - fft_Ex)}"

                maj_Ex = float(np.sum(prod_fg[mask_maj1]).real / M_fft)
                min_Ex = float(np.sum(prod_fg[mask_min1]).real / M_fft)
                cs_min = float(np.sum(np.sqrt(abs2_a[mask_min1] * abs2_b[mask_min1])) / M_fft)
                # Random-phase RMS baseline: sqrt( (1/W) int_{m1} |fhat|^2 |ghat|^2 d alpha )
                l4_cross_min = float(np.sum(abs2_a[mask_min1] * abs2_b[mask_min1]) / M_fft)
                rand_rms = math.sqrt(l4_cross_min / W)
                # Normalized minor-arc L^4 cross-correlation
                meas_m1 = float(np.mean(mask_min1))
                avg2_a = float(np.mean(abs2_a[mask_min1]))
                avg2_b = float(np.mean(abs2_b[mask_min1]))
                avg_ab = float(np.mean(abs2_a[mask_min1] * abs2_b[mask_min1]))
                rho4_cross = avg_ab / (avg2_a * avg2_b) if avg2_a * avg2_b > 0 else 0.0

                cross_energy[f"{na}__x__{nb}"] = {
                    "exact_Ex": exact_Ex,
                    "W_times_Ex": W * exact_Ex,
                    "major_Ex": maj_Ex,
                    "minor_Ex": min_Ex,
                    "minor_CS_bound": cs_min,
                    "random_phase_rms_minor": rand_rms,
                    "minor_Ex_over_rand_rms": min_Ex / rand_rms if rand_rms > 0 else 0.0,
                    "minor_cancellation_ratio": abs(min_Ex) / cs_min if cs_min > 0 else 0.0,
                    "rho4_cross_minor": rho4_cross,
                }

        # Dyadic / Geometric Hyperbola Shell Decoupling Test on B_2 for J in {4, 8, 16}
        decoupling_results = {}
        q1_lo_edge = float(z_cut)
        q1_hi_edge = math.sqrt(float(N2)) + 1e-6
        for J in [4, 8, 16]:
            edges = np.geomspace(q1_lo_edge, q1_hi_edge, J + 1)
            shell_fhats = []
            shell_counts = []
            for j_s in range(J):
                lo_e = edges[j_s]
                hi_e = edges[j_s + 1]
                if j_s == J - 1:
                    s_mask = (b2_q1 > lo_e) & (b2_q1 <= hi_e + 1.0)
                else:
                    s_mask = (b2_q1 > lo_e) & (b2_q1 <= hi_e)
                shell_counts.append(int(np.sum(s_mask)))
                buf = np.zeros(M_fft, dtype=np.float64)
                buf[:W] = np.where(s_mask, f_B2, 0.0)
                shell_fhats.append(np.fft.ifft(buf) * M_fft)

            # Verify exact partition of unity: sum shell_fhats == fhats["semiprimes_B2"]
            sum_sh = np.sum(shell_fhats, axis=0)
            part_err = float(np.max(np.abs(sum_sh - fhats["semiprimes_B2"])))
            assert part_err < 1e-12, f"Shell partition failed: {part_err}"

            def decouple_on_mask(msk: np.ndarray) -> Dict:
                out_m = {}
                full_abs2 = (sum_sh[msk].real ** 2) + (sum_sh[msk].imag ** 2)
                meas_m = float(np.mean(msk))
                # Per-shell kurtosis diagnostic explaining why D_4 < 1 on minor arcs!
                sh_k4s = []
                for fh_j in shell_fhats:
                    a2j = (fh_j[msk].real ** 2) + (fh_j[msk].imag ** 2)
                    av2 = float(np.mean(a2j))
                    av4 = float(np.mean(a2j * a2j))
                    sh_k4s.append(av4 / (av2 * av2) if av2 > 0 else 0.0)
                out_m["mean_shell_k4"] = float(np.mean(sh_k4s))
                out_m["max_shell_k4"] = float(np.max(sh_k4s))
                for p_val in [2, 4, 6, 8]:
                    tot_lp = (float(np.mean(full_abs2 ** (p_val // 2))) * meas_m) ** (1.0 / p_val)
                    sh_lps = []
                    for fh_j in shell_fhats:
                        a2j = (fh_j[msk].real ** 2) + (fh_j[msk].imag ** 2)
                        lp_j = (float(np.mean(a2j ** (p_val // 2))) * meas_m) ** (1.0 / p_val)
                        sh_lps.append(lp_j)
                    sh_lps_np = np.array(sh_lps, dtype=np.float64)
                    l2_lp = float(np.sqrt(np.sum(sh_lps_np ** 2)))
                    out_m[f"D_l2_L{p_val}"] = tot_lp / l2_lp if l2_lp > 0 else 0.0
                    out_m[f"R_lp_L{p_val}_p"] = (tot_lp ** p_val) / float(np.sum(sh_lps_np ** p_val)) if np.sum(sh_lps_np ** p_val) > 0 else 0.0
                return out_m

            decoupling_results[f"J_{J}"] = {
                "J": J,
                "sqrt_J_coherent_ceiling": math.sqrt(J),
                "shell_counts": shell_counts,
                "major_Q1": decouple_on_mask(mask_maj1),
                "minor_Q1": decouple_on_mask(mask_min1),
                "minor_Q2": decouple_on_mask(~mask_maj2),
            }

        # Gowers U^2 / U^3 diagnostics at N = 20,000 and 50,000 (keep fast!)
        gowers = None
        if N in [20000, 50000]:
            n_sh = 384 if N == 20000 else 256
            gowers = {}
            for name in ["primes_Lambda", "semiprimes_B2", "smooth_divisor_d", "diff_P_minus_B2"]:
                gowers[name] = compute_gowers_u2_u3(seqs[name], n_shifts=n_sh, exact_all=False, seed=42)

        by_N.append({
            "N": N,
            "window": [N1, N2],
            "W": W,
            "M_fft": M_fft,
            "Q1_N13": Q1,
            "Q2_N12": Q2,
            "S_N": singular_series_S(N, spf),
            "counts_and_masses": {
                "count_primes": int(np.sum(raw_P > 0)),
                "count_B2": int(np.sum(raw_B2 > 0)),
                "ratio_B2_over_P": float(np.sum(raw_B2 > 0) / np.sum(raw_P > 0)),
                "l1_P": l1_P,
                "l1_B2": l1_B2,
                "l1_C": l1_C,
                "signed_sum_C_over_l1": float(np.sum(raw_C) / l1_C),
                "l1_d": l1_d,
            },
            "sequences": seq_metrics,
            "cross_energy": cross_energy,
            "hyperbola_decoupling_B2": decoupling_results,
            "gowers_U2_U3": gowers,
        })

    # Exact all-shift Gowers U^3 unit validation at N = 6,000 (W = 2001)
    N_u3 = 6000
    N1_u, N2_u = N_u3 // 3, (2 * N_u3) // 3
    W_u = N2_u - N1_u + 1
    z_u = int(math.floor(N_u3 ** (1.0 / 3.0)))
    rP_u = Lambda[N1_u : N2_u + 1].copy()
    fP_u = rP_u / float(np.sum(rP_u))
    rB2_u = np.zeros(W_u, dtype=np.float64)
    p_lo_u = int(np.searchsorted(primes, z_u + 1))
    for i1 in range(p_lo_u, len(primes)):
        q1 = int(primes[i1])
        if q1 * q1 > N2_u:
            break
        i2_lo = int(np.searchsorted(primes, max(q1, (N1_u + q1 - 1) // q1)))
        i2_hi = int(np.searchsorted(primes, N2_u // q1, side="right"))
        if i2_lo < i2_hi:
            rB2_u[q1 * primes[i2_lo:i2_hi] - N1_u] = 1.0
    fB2_u = rB2_u / float(np.sum(rB2_u))
    rd_u = d_cnt[N1_u : N2_u + 1].astype(np.float64)
    fd_u = rd_u / float(np.sum(rd_u))

    exact_u3_6000 = {
        "N": N_u3,
        "W": W_u,
        "primes_Lambda": compute_gowers_u2_u3(fP_u, exact_all=True),
        "semiprimes_B2": compute_gowers_u2_u3(fB2_u, exact_all=True),
        "smooth_divisor_d": compute_gowers_u2_u3(fd_u, exact_all=True),
        "diff_P_minus_B2": compute_gowers_u2_u3(fP_u - fB2_u, exact_all=True),
    }

    return {
        "unit_check_fft_L4_rel_err": float(unit_check_l4_err),
        "exact_all_shift_gowers_U3_N6000": exact_u3_6000,
        "by_N": by_N,
    }


# =============================================================================
# 3. ATTACK 3: GOLDBACH DIRICHLET SERIES D_N(s), Z(s, w) & NATURAL BOUNDARY
# =============================================================================

def estermann_local_coeffs(N: int, spf: np.ndarray) -> Tuple[float, float, float]:
    """
    Exact Estermann (1931) divisor shifted-convolution coefficients S0(N), S1(N), S2(N):
      F(s) = sigma_{1-s}(N) / zeta(s), evaluated at s = 2:
        S0(N) = F(2), S1(N) = -F'(2), S2(N) = F''(2)
    Wait: S0(N) = (6/pi^2) * sigma_{-1}(N), and F'(2)/F(2) = d/ds log sigma_{1-s}(N) - zeta'(2)/zeta(2).
    """
    mp.mp.dps = 30
    # Factor N
    facs = {}
    t = N
    while t > 1:
        p = int(spf[t])
        e = 0
        while t % p == 0:
            e += 1
            t //= p
        facs[p] = e

    def F_mp(s):
        prod = mp.mpf(1)
        for p, e in facs.items():
            # sigma_{1-s}(p^e) = sum_{j=0}^e p^{j(1-s)}
            term = mp.fsum([mp.power(p, j * (1 - s)) for j in range(e + 1)])
            prod *= term
        return prod / mp.zeta(s)

    s0 = float(F_mp(mp.mpf(2)))
    s1 = float(-mp.diff(F_mp, mp.mpf(2), 1))
    s2 = float(mp.diff(F_mp, mp.mpf(2), 2))
    return s0, s1, s2


def run_attack3_dirichlet_and_natural_boundary(tbl: Dict[str, np.ndarray]) -> Dict:
    """
    Attack 3:
      3A: Vertical-line audit of D_N(s) & smoothed M_N(s) vs. Estermann D_N^{div}(s) & M_N^{div}(s)
          along Re(s) in {0, 1/2, 1} for N in {1000, 10000, 30030, 50000}.
      3B: Egami-Matsumoto / Bhowmik-Schlage-Puchta Natural Boundary verification:
          (i) Real-axis dense double-pole wall of Phi_2(theta + i/(2pi X)) at rationals vs irrationals,
          (ii) Explicit Riemann-zero poles of G(s) = sum R(N) N^{-s} at Re(s) = 3/2 (s = 1 + rho)
               and polynomial-size same-sign pairwise-zero resonances at Re(s) = 1 (s = rho1 + rho2),
               plus high-precision opposite-sign positive real pole at s = 1 and density of {gamma_j + gamma_k},
          (iii) Bivariate Z(s, w) slice verifying natural boundary depends only on Re(s + w) = 1.
    """
    print("[Attack 3] Running D_N(s) vs Estermann & Egami-Matsumoto Natural-Boundary Analysis...")
    Lambda = tbl["Lambda"]
    d_cnt = tbl["d"]
    spf = tbl["spf"]

    # Fetch exact first 50 Riemann zeta zeros using mpmath
    mp.mp.dps = 30
    gammas_50 = [float(mp.im(mp.zetazero(k))) for k in range(1, 51)]
    maass_t = [9.533695261353557, 12.173008324679695, 13.779751351890738]

    # --- 3A: D_N(s) and M_N(s) vs D_N^{div}(s) and M_N^{div}(s) ---
    euler_gamma = 0.5772156649015328606
    t_grid = np.linspace(0.0, 60.0, 241)
    t_special = {
        "t_0": 0.0,
        "maass_t1": maass_t[0],
        "maass_t2": maass_t[1],
        "maass_t3": maass_t[2],
        "zeta_g1": gammas_50[0],
        "zeta_g2": gammas_50[1],
        "zeta_g3": gammas_50[2],
    }

    dirichlet_by_N = []
    for N in [1000, 10000, 30030, 50000]:
        S_N = singular_series_S(N, spf)
        s0, s1, s2 = estermann_local_coeffs(N, spf)
        ns = np.arange(1, N, dtype=np.float64)
        log_n = np.log(ns)
        log_N_minus_n = np.log(N - ns)
        log_beta_arg = np.log(ns / N) + np.log((N - ns) / N)  # log((n/N)*(1-n/N))

        a_gold = Lambda[1:N] * Lambda[N - 1 : 0 : -1]
        a_div = d_cnt[1:N].astype(np.float64) * d_cnt[N - 1 : 0 : -1].astype(np.float64)

        # Smooth local models:
        # Goldbach HL model: a_gold_model(n) = S(N)
        a_gold_mod = np.full(N - 1, S_N, dtype=np.float64)
        # Estermann local model: S0*(log n + 2g)*(log(N-n)+2g) - 2*S1*(log n + log(N-n) + 4g) + 4*S2
        # Verify sum of local model matches exact Estermann M_+(N)!
        a_div_mod = (
            s0 * (log_n + 2.0 * euler_gamma) * (log_N_minus_n + 2.0 * euler_gamma)
            - 2.0 * s1 * (log_n + log_N_minus_n + 4.0 * euler_gamma)
            + 4.0 * s2
        )

        # Exact Estermann integral main term check at s=0
        est_main_exact = N * (
            s0 * ((math.log(N) + 2.0 * euler_gamma - 1.0) ** 2 + 1.0 - (math.pi ** 2) / 6.0)
            - 4.0 * s1 * (math.log(N) + 2.0 * euler_gamma - 1.0)
            + 4.0 * s2
        )

        # Restrict non-zero indices of a_gold for super-fast evaluation!
        nz_g = np.nonzero(a_gold)[0]
        ag_nz = a_gold[nz_g]
        ln_nz = log_n[nz_g]
        lb_nz = log_beta_arg[nz_g]

        sigmas_rec = {}
        mask_t_tail = t_grid >= 5.0
        for sigma in [0.0, 0.5, 1.0]:
            # Weights n^{-sigma} and ((n/N)(1-n/N))^{sigma}
            w_n = np.exp(-sigma * log_n)
            w_n_nz = np.exp(-sigma * ln_nz)
            w_b = np.exp(sigma * log_beta_arg)
            w_b_nz = np.exp(sigma * lb_nz)

            # Exact Parseval RMS limit as T -> inf: sqrt(sum a(n)^2 n^{-2 sigma})
            parseval_D_gold = math.sqrt(float(np.sum((ag_nz * w_n_nz) ** 2)))
            parseval_D_div = math.sqrt(float(np.sum((a_div * w_n) ** 2)))
            parseval_err_gold = math.sqrt(float(np.sum(((a_gold - a_gold_mod) * w_n) ** 2)))
            parseval_err_div = math.sqrt(float(np.sum(((a_div - a_div_mod) * w_n) ** 2)))

            # Vectorized vertical scan on t_grid (chunked to keep RAM tiny!)
            def eval_vertical(ts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
                Dg = np.zeros(len(ts), dtype=np.complex128)
                Dg_m = np.zeros(len(ts), dtype=np.complex128)
                Dd = np.zeros(len(ts), dtype=np.complex128)
                Dd_m = np.zeros(len(ts), dtype=np.complex128)
                Mg = np.zeros(len(ts), dtype=np.complex128)
                Md = np.zeros(len(ts), dtype=np.complex128)

                ag_w = ag_nz * w_n_nz
                ag_bw = ag_nz * w_b_nz
                agm_w = a_gold_mod * w_n
                ad_w = a_div * w_n
                adm_w = a_div_mod * w_n
                ad_bw = a_div * w_b

                chunk = 32
                for st in range(0, len(ts), chunk):
                    tc = ts[st : st + chunk]
                    # For goldbach nonzeros
                    ph_g = np.exp(-1j * (tc[:, None] * ln_nz[None, :]))
                    Dg[st : st + chunk] = ph_g @ ag_w
                    ph_gb = np.exp(1j * (tc[:, None] * lb_nz[None, :]))
                    Mg[st : st + chunk] = ph_gb @ ag_bw

                    # For full n=1..N-1 (divisors and models)
                    ph_all = np.exp(-1j * (tc[:, None] * log_n[None, :]))
                    Dg_m[st : st + chunk] = ph_all @ agm_w
                    Dd[st : st + chunk] = ph_all @ ad_w
                    Dd_m[st : st + chunk] = ph_all @ adm_w
                    ph_all_b = np.exp(1j * (tc[:, None] * log_beta_arg[None, :]))
                    Md[st : st + chunk] = ph_all_b @ ad_bw

                return Dg, Dg_m, Dd, Dd_m, Mg, Md

            Dg, Dg_m, Dd, Dd_m, Mg, Md = eval_vertical(t_grid)
            err_g = Dg - Dg_m
            err_d = Dd - Dd_m

            # Special spectral points
            spec_names = list(t_special.keys())
            spec_ts = np.array([t_special[k] for k in spec_names], dtype=np.float64)
            s_Dg, s_Dgm, s_Dd, s_Ddm, s_Mg, s_Md = eval_vertical(spec_ts)
            spec_dict = {}
            for idx_s, sname in enumerate(spec_names):
                spec_dict[sname] = {
                    "t": float(spec_ts[idx_s]),
                    "abs_D_gold": float(abs(s_Dg[idx_s])),
                    "abs_err_D_gold": float(abs(s_Dg[idx_s] - s_Dgm[idx_s])),
                    "abs_D_div": float(abs(s_Dd[idx_s])),
                    "abs_err_D_div": float(abs(s_Dd[idx_s] - s_Ddm[idx_s])),
                    "abs_M_gold": float(abs(s_Mg[idx_s])),
                    "abs_M_div": float(abs(s_Md[idx_s])),
                }

            sigmas_rec[f"sigma_{sigma:.1f}"] = {
                "sigma": sigma,
                "D_gold_at_0": float(Dg[0].real),
                "D_gold_HL_at_0": float(Dg_m[0].real),
                "D_div_at_0": float(Dd[0].real),
                "D_div_Est_at_0": float(Dd_m[0].real),
                "M_gold_at_0": float(Mg[0].real),
                "M_div_at_0": float(Md[0].real),
                "rms_D_gold_tail": float(np.sqrt(np.mean(np.abs(Dg[mask_t_tail]) ** 2))),
                "parseval_rms_D_gold": parseval_D_gold,
                "rms_err_gold_tail": float(np.sqrt(np.mean(np.abs(err_g[mask_t_tail]) ** 2))),
                "max_err_gold_tail": float(np.max(np.abs(err_g[mask_t_tail]))),
                "rel_err_gold_rms_over_t0": float(np.sqrt(np.mean(np.abs(err_g[mask_t_tail]) ** 2)) / abs(Dg[0])),
                "rms_D_div_tail": float(np.sqrt(np.mean(np.abs(Dd[mask_t_tail]) ** 2))),
                "parseval_rms_D_div": parseval_D_div,
                "rms_err_div_tail": float(np.sqrt(np.mean(np.abs(err_d[mask_t_tail]) ** 2))),
                "max_err_div_tail": float(np.max(np.abs(err_d[mask_t_tail]))),
                "rel_err_div_rms_over_t0": float(np.sqrt(np.mean(np.abs(err_d[mask_t_tail]) ** 2)) / abs(Dd[0])),
                "rms_M_gold_tail": float(np.sqrt(np.mean(np.abs(Mg[mask_t_tail]) ** 2))),
                "rms_M_div_tail": float(np.sqrt(np.mean(np.abs(Md[mask_t_tail]) ** 2))),
                "rel_M_gold_over_t0": float(np.sqrt(np.mean(np.abs(Mg[mask_t_tail]) ** 2)) / abs(Mg[0])),
                "rel_M_div_over_t0": float(np.sqrt(np.mean(np.abs(Md[mask_t_tail]) ** 2)) / abs(Md[0])),
                "err_div_over_err_gold_rel_ratio": float(
                    (np.sqrt(np.mean(np.abs(err_d[mask_t_tail]) ** 2)) / abs(Dd[0]))
                    / (np.sqrt(np.mean(np.abs(err_g[mask_t_tail]) ** 2)) / abs(Dg[0]))
                ),
                "parseval_err_gold": parseval_err_gold,
                "parseval_err_div": parseval_err_div,
                "special_points": spec_dict,
            }

        dirichlet_by_N.append({
            "N": N,
            "S_N": S_N,
            "estermann_M_plus_exact": float(est_main_exact),
            "D_div_0_err_over_sqrtN": float((float(np.sum(a_div)) - est_main_exact) / math.sqrt(N)),
            "vertical_lines": sigmas_rec,
        })

    # --- 3B.1: Real-Axis Natural Boundary Wall of Phi_2(theta + i/(2pi X)) ---
    # Exact identity: Phi_2^{even}(z) = 0.5 * (Phi_1(z)^2 + Phi_1(z + 1/2)^2)
    N_phi = 200000
    nz_lam_idx = np.nonzero(Lambda[1 : N_phi + 1])[0] + 1
    nz_lam_val = Lambda[nz_lam_idx]
    golden = (math.sqrt(5.0) - 1.0) / 2.0
    mu_arr = tbl["mu"]

    thetas = [
        ("0/1", 0.0, 1),
        ("1/2", 0.5, 2),
        ("1/3", 1.0 / 3.0, 3),
        ("1/4", 0.25, 4),
        ("1/5", 0.2, 5),
        ("1/6", 1.0 / 6.0, 6),
        ("1/7", 1.0 / 7.0, 7),
        ("1/8", 0.125, 8),
        ("1/9", 1.0 / 9.0, 9),
        ("1/10", 0.1, 10),
        ("1/11", 1.0 / 11.0, 11),
        ("1/13", 1.0 / 13.0, 13),
        ("1/15", 1.0 / 15.0, 15),
        ("golden_irr", golden, 0),
    ]

    phi2_audit = []
    for X_val in [1000.0, 5000.0, 15000.0]:
        # Truncation at N_phi = 200,000 => exp(-200000/15000) = exp(-13.33) = 1.6e-6
        w_exp = nz_lam_val * np.exp(-nz_lam_idx / X_val)
        rows_X = []
        for label, th, q_den in thetas:
            z1 = np.sum(w_exp * np.exp(2j * math.pi * ((nz_lam_idx * th) % 1.0)))
            z2 = np.sum(w_exp * np.exp(2j * math.pi * ((nz_lam_idx * (th + 0.5)) % 1.0)))
            phi2_even = 0.5 * (z1 * z1 + z2 * z2)
            # Theoretical double-pole coefficient for squarefree q: mu(q)^2 / phi(q)^2
            if q_den > 0:
                mq = int(mu_arr[q_den])
                # Euler phi(q_den)
                pq = q_den
                tt = q_den
                while tt > 1:
                    p = int(spf[tt])
                    pq = (pq // p) * (p - 1)
                    while tt % p == 0:
                        tt //= p
                pred_coeff = (mq * mq) / float(pq * pq)
            else:
                pred_coeff = 0.0
            rows_X.append({
                "theta_label": label,
                "q": q_den,
                "abs_Phi2_even": float(abs(phi2_even)),
                "abs_Phi2_over_X2": float(abs(phi2_even) / (X_val * X_val)),
                "pred_mu2_over_phi2": pred_coeff,
                "ratio_actual_over_pred": float(abs(phi2_even) / (pred_coeff * X_val * X_val)) if pred_coeff > 0 else None,
                "abs_Phi2_over_X": float(abs(phi2_even) / X_val),
            })
        phi2_audit.append({"X": X_val, "points": rows_X})

    # --- 3B.2: Exact Goldbach Dirichlet Series G(s) & Bivariate Z(s, w) Natural Boundary ---
    # Compute ALL exact R(N) for N <= 200,000 via single zero-padded FFT!
    M_R = 1 << 19  # 524,288 > 2 * 200,000
    lam_pad = np.zeros(M_R, dtype=np.float64)
    lam_pad[1 : N_phi + 1] = Lambda[1 : N_phi + 1]
    lhat = np.fft.rfft(lam_pad)
    R_all = np.fft.irfft(lhat * lhat, n=M_R)[: N_phi + 1]
    # Exact unit check against direct Goldbach R(N) at N = 10,000 and 30,030
    R_check_10k = float(np.dot(Lambda[1:10000], Lambda[9999:0:-1]))
    R_check_30k = float(np.dot(Lambda[1:30030], Lambda[30029:0:-1]))
    r_fft_err = max(abs(R_all[10000] - R_check_10k), abs(R_all[30030] - R_check_30k))
    assert r_fft_err < 1e-8, f"R(N) FFT check failed: {r_fft_err}"

    # Smooth exponential cutoff G_X(s) = sum_{N=2}^{N_phi} R(N) e^{-N/X_cut} N^{-s}
    # NOTE: By Mellin convolution, G_X(s) = (1/2pi i) int G(s + u) Gamma(u) X^u du
    # Wait: For sharp cutoff Riesz/Cesaro smoothing, sum R(N) (1 - N/X)^k N^{-s} preserves poles at
    # exact positions s = 2, s = 1 + rho, s = rho1 + rho2 with residue multiplied by k! / prod_{j=1}^k (s_0 + j)
    # No! Even simpler: smooth exponential weight e^{-N/X} satisfies for Re(s) > 1:
    #   G_X(s) = G(s) + sum_{k=1}^infty ((-1)^k / k!) X^{-k} G(s - k) ... wait that shifts poles RIGHT!
    # Instead, Mellin of (1 - N/X)_+^2: int_0^1 (1-u)^2 u^{w-1} du = 2 / (w(w+1)(w+2)),
    # so G_smooth(s) = sum_{N < X} R(N) (1 - N/X)^2 N^{-s} has:
    #   G_smooth(s) = (1/2pi i) int G(s + w) X^w * 2 / (w(w+1)(w+2)) dw
    #   = G(s) + sum_{poles p_j of G} Res_{p_j}(G) * 2 * X^{p_j - s} / ((p_j - s)(p_j - s + 1)(p_j - s + 2)) !
    # Look at that! At s = p_j + delta, the dominant singular term is STILL:
    #   Res_{p_j}(G) * (1 - X^{-delta}) / delta   (with smooth suppression of Gibbs noise)!
    X_G = 150000
    ns_G = np.arange(2, X_G, dtype=np.float64)
    log_ns_G = np.log(ns_G)
    R_G = R_all[2:X_G]
    w_riesz = (1.0 - ns_G / X_G) ** 2  # Riesz-2 weight suppresses sharp cutoff oscillation!
    # Also compute exact sharp sum (w = 1) vs Riesz-2!

    # Evaluate G_smooth(s) on Re(s) = 1.55 (detecting Re(s)=3/2 poles at t = gamma_k)
    # and after subtracting s = 2 and Re(s) = 3/2 poles, evaluate on Re(s) = 1.05 (detecting Re(s)=1 poles!)
    def eval_G_riesz(sigma: float, ts: np.ndarray) -> np.ndarray:
        base = R_G * w_riesz * np.exp(-sigma * log_ns_G)
        out = np.zeros(len(ts), dtype=np.complex128)
        chunk = 32
        for st in range(0, len(ts), chunk):
            tc = ts[st : st + chunk]
            out[st : st + chunk] = np.exp(-1j * (tc[:, None] * log_ns_G[None, :])) @ base
        return out

    # Explicit pole formula for Riesz-2 weighted sum sum_{N < X} R(N) (1 - N/X)^2 N^{-s}:
    # A pole of G(z) at z = p with residue c contributes:
    #   c * (1 / (s - p)) - c * 2 * X^{p - s} / ((p - s)(p - s + 1)(p - s + 2)) ?
    # Check exact integral: int_1^X x^{p - 1 - s} (1 - x/X)^2 dx:
    #   = X^{p-s} [ 1/(p-s) - 2/(p-s+1) + 1/(p-s+2) ] - [ 1/(p-s) - 2/(X(p-s+1)) + 1/(X^2(p-s+2)) ]
    #   = 2 * X^{p-s} / ((p-s)(p-s+1)(p-s+2)) + 1/(s - p) + O(1/X) !
    # Notice: as s -> p, the 1/(s-p) pole cancels with the X^{p-s}/(p-s) pole to give
    #   (log X - 3/2) + O(s - p) (smooth finite peak of height ~ log X = 11.9!!).
    def riesz2_pole_kernel(s_arr: np.ndarray, p_val: complex, X_val: float) -> np.ndarray:
        z = p_val - s_arr
        # Avoid exact division by zero if z == 0
        out = np.zeros_like(z, dtype=np.complex128)
        small = np.abs(z) < 1e-6
        if np.any(~small):
            zs = z[~small]
            out[~small] = (2.0 * (X_val ** zs)) / (zs * (zs + 1.0) * (zs + 2.0)) - 1.0 / zs
        if np.any(small):
            out[small] = math.log(X_val) - 1.5
        return out

    # 1) Line Re(s) = 1.52: scan t in [10, 36] + exact gamma_1..gamma_5
    ts_32 = np.array([
        11.0, gammas_50[0], 17.5, gammas_50[1], 23.0, gammas_50[2],
        27.5, gammas_50[3], 31.7, gammas_50[4], 35.0
    ])
    s_32 = 1.52 + 1j * ts_32
    G_32_raw = eval_G_riesz(1.52, ts_32)
    # Subtract the s = 2 main pole (residue 1.0: since sum_{N<=X} R(N) ~ X^2 / 2 => G(s) ~ 1/(s-2)!)
    # Wait: check exact residue of G(s) = sum_{n,m} Lambda(n)Lambda(m)(n+m)^{-s} at s = 2!
    # sum_{n+m <= X} Lambda(n)Lambda(m) ~ int_{x+y <= X} dx dy = X^2 / 2!
    # Therefore int_1^infty (d/dx (x^2/2)) x^{-s} dx = int_1^infty x^{1-s} dx = 1 / (s - 2)!
    # Exact residue at s = 2 is +1.000000!
    # Exact residue at s = 1 + rho_k is -2 * Gamma(rho_k) / Gamma(1 + rho_k) = -2 / rho_k!
    G_32_sub2 = G_32_raw - 1.0 * riesz2_pole_kernel(s_32, 2.0 + 0j, X_G)
    # Explicit prediction from first 50 pairs of +-gamma_k on Re(s) = 3/2:
    G_32_pred = np.zeros_like(s_32)
    for g in gammas_50:
        for sgn in (1.0, -1.0):
            rho = 0.5 + 1j * sgn * g
            G_32_pred += (-2.0 / rho) * riesz2_pole_kernel(s_32, 1.0 + rho, X_G)

    line_32_rows = []
    for i, t_v in enumerate(ts_32):
        is_zero = any(abs(t_v - g) < 1e-4 for g in gammas_50[:5])
        line_32_rows.append({
            "t": float(t_v),
            "is_zeta_zero": is_zero,
            "abs_G_sub2": float(abs(G_32_sub2[i])),
            "abs_pred_32_poles": float(abs(G_32_pred[i])),
            "abs_residual_after_32": float(abs(G_32_sub2[i] - G_32_pred[i])),
        })

    # 2) Line Re(s) = 1.05: test the Egami-Matsumoto pairwise-zero resonances at s = 1 + i(gamma_j + gamma_k)!
    # Key same-sign pairwise zero sums in [28, 45]:
    #   2*g1 = 28.26945, g1+g2 = 35.15676, g1+g3 = 39.14558, 2*g2 = 42.04408
    # Plus off-resonance control points in between!
    g1, g2, g3, g4 = gammas_50[0], gammas_50[1], gammas_50[2], gammas_50[3]
    em_targets = [
        ("off_26.5", 26.5, False, None),
        ("2*g1", 2.0 * g1, True, (g1, g1)),
        ("off_31.8", 31.8, False, None),
        ("g1+g2", g1 + g2, True, (g1, g2)),
        ("off_37.1", 37.1, False, None),
        ("g1+g3", g1 + g3, True, (g1, g3)),
        ("2*g2", 2.0 * g2, True, (g2, g2)),
        ("off_43.2", 43.2, False, None),
        ("g1+g4", g1 + g4, True, (g1, g4)),
    ]
    ts_10 = np.array([x[1] for x in em_targets], dtype=np.float64)
    s_10 = 1.05 + 1j * ts_10
    G_10_raw = eval_G_riesz(1.05, ts_10)

    # Subtract s=2 pole AND all 100 single-zero poles s = 1 + rho on Re(s) = 3/2!
    G_10_sub = G_10_raw - 1.0 * riesz2_pole_kernel(s_10, 2.0 + 0j, X_G)
    for g in gammas_50:
        for sgn in (1.0, -1.0):
            rho = 0.5 + 1j * sgn * g
            G_10_sub -= (-2.0 / rho) * riesz2_pole_kernel(s_10, 1.0 + rho, X_G)

    # Compute exact Egami-Matsumoto pairwise-zero prediction from all same-sign pairs (j, k) in first 30 zeros!
    # Residue at s = rho_j + rho_k is B(rho_j, rho_k) = Gamma(rho_j)*Gamma(rho_k)/Gamma(rho_j + rho_k)
    # Note: for ordered pairs (rho1, rho2), both (j, k) and (k, j) occur (factor 2 if j != k, 1 if j == k)!
    # Wait: check multiplicity in Phi_1(y)^2 = (1/y - sum_rho Gamma(rho) y^{-rho})^2
    # = 1/y^2 - (2/y) sum_rho Gamma(rho) y^{-rho} + sum_{rho1, rho2} Gamma(rho1) Gamma(rho2) y^{-(rho1+rho2)}!
    # Yes! Ordered pairs (rho1, rho2) each appear with coefficient +1, so j != k contributes 2*B(rho_j, rho_k)
    # and j == k contributes 1*B(rho_j, rho_j)!
    G_10_em_pred = np.zeros_like(s_10)
    beta_residues_table = []
    for j in range(25):
        rj = mp.mpc(0.5, gammas_50[j])
        gj = mp.gamma(rj)
        for k in range(j, 25):
            rk = mp.mpc(0.5, gammas_50[k])
            gk = mp.gamma(rk)
            mult = 1.0 if j == k else 2.0
            res_jk = complex(mult * gj * gk / mp.gamma(rj + rk))
            G_10_em_pred += res_jk * riesz2_pole_kernel(s_10, complex(rj + rk), X_G)
            if j < 4 and k < 4:
                beta_residues_table.append({
                    "pair": f"g{j+1}+g{k+1}",
                    "t_pole": float(gammas_50[j] + gammas_50[k]),
                    "mult": int(mult),
                    "abs_residue_mult_B": float(abs(res_jk)),
                })

    line_10_rows = []
    for i, (lbl, t_v, is_em, pair_g) in enumerate(em_targets):
        line_10_rows.append({
            "label": lbl,
            "t": float(t_v),
            "is_EM_pole": is_em,
            "abs_G_after_sub_2_and_32": float(abs(G_10_sub[i])),
            "abs_EM_pairwise_pred": float(abs(G_10_em_pred[i])),
            "complex_agreement_err": float(abs(G_10_sub[i] - G_10_em_pred[i])),
            "corr_phase_cos": float(
                (G_10_sub[i].real * G_10_em_pred[i].real + G_10_sub[i].imag * G_10_em_pred[i].imag)
                / (abs(G_10_sub[i]) * abs(G_10_em_pred[i]))
            )
            if abs(G_10_sub[i]) * abs(G_10_em_pred[i]) > 0
            else 0.0,
        })

    # High-precision (50-digit) real-axis s = 1 opposite-sign strictly positive residue sum:
    # sum_{gamma} Gamma(1/2 + i*gamma)*Gamma(1/2 - i*gamma) / Gamma(1) = 2 * sum_{gamma > 0} pi / cosh(pi * gamma)
    mp.mp.dps = 50
    pos_real_res_s1 = mp.fsum([2 * mp.pi / mp.cosh(mp.pi * mp.im(mp.zetazero(k))) for k in range(1, 21)])

    # Measure density of pairwise zero sums {+-gamma_j +- gamma_k} on [0, 50] using first 50 zeros
    signed_g = np.concatenate([np.array(gammas_50), -np.array(gammas_50)])
    pair_sums = (signed_g[:, None] + signed_g[None, :]).ravel()
    in_win = np.sort(pair_sums[(pair_sums >= 0.0) & (pair_sums <= 50.0)])
    # Unique up to 1e-9
    gaps = np.diff(in_win)
    max_gap_50 = float(np.max(gaps)) if len(gaps) > 0 else 50.0
    mean_gap_50 = float(np.mean(gaps)) if len(gaps) > 0 else 50.0

    # --- 3B.3: Bivariate Z(s, w) slice verifying Re(s + w) = 1 hyperplane dependence ---
    # Compute Z_trunc(s, w) = sum_{n + m < X_Z} Lambda(n) Lambda(m) (n + m)^{-s} n^{-w}
    # along Re(s + w) = 1.55 (and 1.10) for several splits (w = 0, w = 0.25, w = 0.50) at t = 2*g1 and g1!
    X_Z = 20000
    # Vectorized over all prime powers n, m < X_Z with n + m < X_Z:
    # Keep fast: for each N_sum < X_Z, Z_trunc(s, w) = sum_{N=2}^{X_Z-1} D_N(w) (1 - N/X_Z)^2 N^{-s}!
    # Compute D_N(w) for real w in {0.0, 0.25, 0.50} via ONE FFT per w!!
    # D_N(w) = ( (Lambda(n) * n^{-w}) * Lambda )(N)!!
    M_Z = 1 << 16  # 65,536 > 2 * 20,000
    lam_Z = np.zeros(M_Z, dtype=np.float64)
    lam_Z[1:X_Z] = Lambda[1:X_Z]
    lhat_Z = np.fft.rfft(lam_Z)
    ns_Z = np.arange(2, X_Z, dtype=np.float64)
    lns_Z = np.log(ns_Z)
    wr_Z = (1.0 - ns_Z / X_Z) ** 2

    bivariate_slices = []
    for w_real in [0.0, 0.25, 0.50]:
        lam_w = np.zeros(M_Z, dtype=np.float64)
        lam_w[1:X_Z] = Lambda[1:X_Z] * (np.arange(1, X_Z, dtype=np.float64) ** (-w_real))
        D_N_w = np.fft.irfft(np.fft.rfft(lam_w) * lhat_Z, n=M_Z)[2:X_Z]

        # Test Re(s + w) = 1.55 => Re(s) = 1.55 - w_real, at t = g1 (14.135) vs off-pole t = 17.5
        sig_s = 1.55 - w_real
        s_test = sig_s + 1j * np.array([g1, 17.5])
        Z_vals = np.array([
            complex(np.sum(D_N_w * wr_Z * np.exp(-sv * lns_Z))) for sv in s_test
        ])
        # Exact theoretical residue of Z(s, w) at s + w = 2 is Gamma(1 - w) / Gamma(2 - w) = 1 / (1 - w)
        # (from u + w = 1, s - u = 1 => s + w = 2!)
        res_main_w = 1.0 / (1.0 - w_real)
        # Exact theoretical residue at s + w = 1 + rho1 is:
        #   -Gamma(1 - w)*Gamma(rho1)/Gamma(1 + rho1 - w)   [from u + w = 1, s - u = rho1]
        #   -Gamma(rho1 - w)*Gamma(1)/Gamma(1 + rho1 - w)   [from u + w = rho1, s - u = 1]
        mp.mp.dps = 30
        r1_mp = mp.mpc(0.5, g1)
        w_mp = mp.mpf(w_real)
        res_32_w = complex(
            -(mp.gamma(1 - w_mp) * mp.gamma(r1_mp) + mp.gamma(r1_mp - w_mp))
            / mp.gamma(1 + r1_mp - w_mp)
        )
        Z_sub2 = Z_vals - res_main_w * riesz2_pole_kernel(s_test + w_real, 2.0 + 0j, X_Z)
        pred_g1 = res_32_w * riesz2_pole_kernel(np.array([s_test[0] + w_real]), 1.0 + complex(r1_mp), X_Z)[0]

        # Also directly test the natural boundary hyperplane Re(s + w) = 1.08 at t = g1+g2 vs off 31.8!
        sig_em = 1.08 - w_real
        ts_em_w = np.array([g1 + g2, 31.8])
        s_em_w = sig_em + 1j * ts_em_w
        Z_em_raw = np.array([complex(np.sum(D_N_w * wr_Z * np.exp(-sv * lns_Z))) for sv in s_em_w])
        Z_em_sub = Z_em_raw - res_main_w * riesz2_pole_kernel(s_em_w + w_real, 2.0 + 0j, X_Z)
        for g_k in gammas_50[:30]:
            for sgn_k in (1.0, -1.0):
                rk_mp = mp.mpc(0.5, sgn_k * g_k)
                res_k = complex(-(mp.gamma(1 - w_mp) * mp.gamma(rk_mp) + mp.gamma(rk_mp - w_mp)) / mp.gamma(1 + rk_mp - w_mp))
                Z_em_sub -= res_k * riesz2_pole_kernel(s_em_w + w_real, 1.0 + complex(rk_mp), X_Z)

        res_em_w = complex(mp.gamma(r1_mp - w_mp) * mp.gamma(r1_mp) / mp.gamma(2 * r1_mp - w_mp))
        r2_mp = mp.mpc(0.5, g2)
        res_g1g2_w = complex(
            (mp.gamma(r1_mp - w_mp) * mp.gamma(r2_mp) + mp.gamma(r2_mp - w_mp) * mp.gamma(r1_mp))
            / mp.gamma(r1_mp + r2_mp - w_mp)
        )
        bivariate_slices.append({
            "w": w_real,
            "s_plus_w_Re_32": 1.55,
            "s_Re_32": sig_s,
            "abs_Z_sub2_at_g1": float(abs(Z_sub2[0])),
            "abs_Z_sub2_at_off_17.5": float(abs(Z_sub2[1])),
            "peak_to_off_ratio_at_g1": float(abs(Z_sub2[0]) / abs(Z_sub2[1])),
            "abs_pred_single_pole_g1": float(abs(pred_g1)),
            "s_Re_EM_108": sig_em,
            "abs_Z_EM_sub_at_g1_plus_g2": float(abs(Z_em_sub[0])),
            "abs_Z_EM_sub_at_off_31.8": float(abs(Z_em_sub[1])),
            "EM_peak_to_off_ratio": float(abs(Z_em_sub[0]) / abs(Z_em_sub[1])),
            "abs_res_EM_2g1_on_Re_sw_eq_1": float(abs(res_em_w)),
            "abs_res_EM_g1g2_on_Re_sw_eq_1": float(abs(res_g1g2_w)),
        })

    return {
        "unit_check_R_N_fft_abs_err": float(r_fft_err),
        "dirichlet_vertical_audit": dirichlet_by_N,
        "phi2_real_axis_natural_boundary": phi2_audit,
        "egami_matsumoto_G_s_audit": {
            "X_G": X_G,
            "first_5_zeta_gammas": gammas_50[:5],
            "maass_t_first_3": maass_t,
            "line_Re_1.52_single_zero_poles": line_32_rows,
            "line_Re_1.05_pairwise_zero_resonances": line_10_rows,
            "same_sign_beta_residues_sample": beta_residues_table,
            "exact_positive_real_pole_s1_str": mp.nstr(pos_real_res_s1, 15),
            "pairwise_zero_density_in_0_50": {
                "num_zeros_used_each_sign": 50,
                "num_pairs_in_0_50": int(len(in_win)),
                "max_gap_in_0_50": max_gap_50,
                "mean_gap_in_0_50": mean_gap_50,
            },
        },
        "bivariate_Z_s_w_hyperplane": bivariate_slices,
    }


# =============================================================================
# MAIN DRIVER
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=== Round 4: Non-Classical Breakthrough Exploration ===")
    tbl = build_arithmetic_tables(200005)
    t1 = time.perf_counter()
    print(f"Tables built up to 200,005 in {t1 - t0:.2f}s.")

    a1 = run_attack1_spectral_reciprocity(tbl)
    t2 = time.perf_counter()
    print(f"[Attack 1] Complete in {t2 - t1:.2f}s.")

    a2 = run_attack2_additive_energy_and_decoupling(tbl)
    t3 = time.perf_counter()
    print(f"[Attack 2] Complete in {t3 - t2:.2f}s.")

    a3 = run_attack3_dirichlet_and_natural_boundary(tbl)
    t4 = time.perf_counter()
    print(f"[Attack 3] Complete in {t4 - t3:.2f}s.")

    peak_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    total_s = t4 - t0

    results = {
        "metadata": {
            "runtime_seconds": round(total_s, 3),
            "peak_rss_mb": round(peak_mb, 2),
            "N_max": 200000,
        },
        "attack1_spectral_reciprocity_and_coherence": a1,
        "attack2_additive_energy_and_decoupling": a2,
        "attack3_dirichlet_series_and_natural_boundary": a3,
    }

    out_path = "/home/antigravity/goldbach-research/compute/round4_nonclassical_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"\nSaved JSON -> {out_path}")
    print(f"Total runtime: {total_s:.2f}s | Peak RAM: {peak_mb:.1f} MB")

    # Print crisp key-number digest to stdout for inspection
    print("\n--- KEY NUMERICAL DIGEST ---")
    b = a1["bezout_reciprocity_verification"]
    print(
        f"[A1] Bezout Step1 err={b['step1_max_abs_err']:.2e} | "
        f"Full 2-step Primal==Dual err={b['full_2step_benchmark']['abs_err_primal_vs_dual']:.2e}"
    )
    for recN in a1["cross_level_coherence_by_N"]:
        N = recN["N"]
        for row in recN["delta_sweep"]:
            cm = row["coherence_mod_smooth"]
            ch = row["coherence_h_smooth"]
            bl = row["bilinear_level_averaging"]
            print(
                f"[A1] N={N} d={row['delta']:.3f} H={row['H_dual']:3d}: "
                f"RMS_sh={row['rms_Sigma_sharp']:.2f} (pred {row['pred_Katz_Parseval_rms_sharp']:.2f}), "
                f"RMS_sm={row['rms_Sigma_smooth']:.2f} (pred {row['pred_Katz_Parseval_rms_smooth']:.2f}) | "
                f"C_mod_rms/rand={cm['rms_over_random_baseline']:.3f} (shrd={cm['shared_prime_rms']:.3f}, cop={cm['coprime_rms']:.3f}), "
                f"C_h_rms/rand={ch['rms_over_random_baseline']:.3f} | bilin_z_sm={bl['z_score_smooth']:+.2f}"
            )

    print(f"\n[A2] FFT L^4 unit check rel err={a2['unit_check_fft_L4_rel_err']:.2e}")
    for recN in a2["by_N"]:
        N = recN["N"]
        sp = recN["sequences"]["primes_Lambda"]
        sb = recN["sequences"]["semiprimes_B2"]
        sc = recN["sequences"]["vaughan_TypeII_C"]
        sd = recN["sequences"]["smooth_divisor_d"]
        sdiff = recN["sequences"]["diff_P_minus_B2"]
        dec16 = recN["hyperbola_decoupling_B2"]["J_16"]
        print(
            f"[A2] N={N:6d}: W*E+ P={sp['W_times_E_plus']:.3f} B2={sb['W_times_E_plus']:.3f} "
            f"C={sc['W_times_E_plus']:.3f} d={sd['W_times_E_plus']:.3f} | "
            f"m2 L2_frac P={sp['minor_Q2_N12']['L2_minor_frac']:.3f} B2={sb['minor_Q2_N12']['L2_minor_frac']:.3f} "
            f"d={sd['minor_Q2_N12']['L2_minor_frac']:.3f} | "
            f"m2 k4 P={sp['minor_Q2_N12']['kurtosis_k4_gauss2']:.2f} B2={sb['minor_Q2_N12']['kurtosis_k4_gauss2']:.2f} "
            f"d={sd['minor_Q2_N12']['kurtosis_k4_gauss2']:.2f} diff={sdiff['minor_Q2_N12']['kurtosis_k4_gauss2']:.2f} | "
            f"Dec16 D4(M1)={dec16['major_Q1']['D_l2_L4']:.2f} D4(m1)={dec16['minor_Q1']['D_l2_L4']:.2f} "
            f"D4(m2)={dec16['minor_Q2']['D_l2_L4']:.2f}"
        )

    print(f"\n[A3] R(N) FFT check err={a3['unit_check_R_N_fft_abs_err']:.2e}")
    for recN in a3["dirichlet_vertical_audit"]:
        N = recN["N"]
        s05 = recN["vertical_lines"]["sigma_0.5"]
        print(
            f"[A3] N={N:5d} sig=0.5: rel_err_gold={s05['rel_err_gold_rms_over_t0']:.4f}, "
            f"rel_err_div={s05['rel_err_div_rms_over_t0']:.4f} (ratio={s05['err_div_over_err_gold_rel_ratio']:.3f}) | "
            f"M_rel gold={s05['rel_M_gold_over_t0']:.4f} div={s05['rel_M_div_over_t0']:.4f}"
        )
    em = a3["egami_matsumoto_G_s_audit"]
    print(f"[A3] Exact positive s=1 residue = {em['exact_positive_real_pole_s1_str']} | max_gap(50 zeros)={em['pairwise_zero_density_in_0_50']['max_gap_in_0_50']:.4f}")
    for row in em["line_Re_1.05_pairwise_zero_resonances"]:
        print(
            f"[A3] EM Re=1.05 {row['label']:8s} t={row['t']:6.3f}: "
            f"|G_sub|={row['abs_G_after_sub_2_and_32']:.3f} vs pred={row['abs_EM_pairwise_pred']:.3f} "
            f"(cos={row['corr_phase_cos']:+.3f})"
        )


if __name__ == "__main__":
    main()
