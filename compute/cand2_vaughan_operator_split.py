#!/usr/bin/env python3
"""
Candidate Law 2 Investigation:
Vaughan-Split & Short-Long Operator Cancellation inside Li & Liu's T_N = P_N - D_N - K_N.

Performs four rigorous numerical + analytic verification experiments (RAM < 2 GB):
  0. Machine-precision unit tests of L(u, chi), L'(u, chi), Sharp & Barban-Vehov Smoothed
     Vaughan identities, exact D_N^{BB}/D_N^{BC}/D_N^{CC} evaluation, and exact orthogonality.
  1. Short-Long Cutoff Split g_chi = g_chi^{<=X} + g_chi^{>X} at X = N^theta
     (theta in {1/4, 1/3, 1/2, 2/3, 1}) plus X = N/2 (sharp & Selberg smooth)
     across N in {1000, 4096, 16384, 30030, 32768, 65536}.
     Explicitly cancels D_N^{<=X} against P_N^{SS} and measures exact ||.||_op, ||.||_HS,
     and traces of T_N^{SS}, T_N^{cross}, T_N^{LL}, and all components.
  2. Full 3x3 Vaughan Identity Operator Decomposition (-g_chi = A_U + B_{U,V} + C_{U,V})
     for BOTH Sharp Vaughan and Barban-Vehov Smoothed Vaughan at
     (U, V) = (N^{1/5}, N^{1/5}), (N^{1/4}, N^{1/4}), and (N^{1/3}, N^{1/3})
     across N in {1000, 4096, 16384, 30030, 32768, 65536}.
     Measures exact ||.||_op, ||.||_HS, tr, diagonal-subtracted residuals, Type I vs K_N
     cancellation, Type II x Type II scaling, and exact Goldbach quadratic-form splits.
  3. Verification of new rigorous GRH-only spectral bounds (unconditional O(log N) bounds on
     ||D_N||_op, ||K_N||_op, and negative spectrum lambda_min(T_N) >= -C log N; sharpened
     Selberg/short-long upper bound on T_N vs Li & Liu Theorem 6.2).
  4. Weight-vector, positive-cone, Sturm-Liouville, and Hardy strip denominator
     (1+s)^{-gamma} (gamma -> 1/2^+) optimization.
"""

import gc
import math
import time
import json
import os
import sys
import numpy as np
from scipy import special

sys.path.insert(0, "/home/antigravity/goldbach-research/compute")
import li_liu_operator_audit as aud

# ---------------------------------------------------------------------------
# 1. Exact Arithmetic Helpers (Mobius, primes, zeta_N and derivatives)
# ---------------------------------------------------------------------------

def mobius_array(limit: int) -> np.ndarray:
    """Compute mu[0..limit] via linear sieve."""
    mu = np.zeros(limit + 1, dtype=np.int64)
    if limit >= 1:
        mu[1] = 1
    is_comp = np.zeros(limit + 1, dtype=bool)
    primes = []
    for i in range(2, limit + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            ip = i * p
            if ip > limit:
                break
            is_comp[ip] = True
            if i % p == 0:
                mu[ip] = 0
                break
            mu[ip] = -mu[i]
    return mu


def barban_vehov_weight(limit: int, x1: float, x2: float) -> np.ndarray:
    """
    Smoothed two-scale Barban-Vehov / Selberg weight w(n) for 0 <= n <= limit:
      w(n) = 1                           for 1 <= n <= x1,
      w(n) = log(x2 / n) / log(x2 / x1)  for x1 < n <= x2,
      w(n) = 0                           for n > x2.
    """
    w = np.zeros(limit + 1, dtype=np.float64)
    if x2 <= 1.0:
        if limit >= 1:
            w[1] = 1.0
        return w
    if x1 >= x2 - 1e-12:
        hi = min(limit, int(math.floor(x2)))
        w[1 : hi + 1] = 1.0
        return w
    n_arr = np.arange(1, min(limit, int(math.floor(x2))) + 1, dtype=np.float64)
    denom = math.log(x2 / x1)
    vals = np.where(n_arr <= x1, 1.0, np.log(x2 / n_arr) / denom)
    vals = np.clip(vals, 0.0, 1.0)
    w[1 : len(n_arr) + 1] = vals
    return w


def zeta_N_and_derivs(u: np.ndarray, N: int, K_em: int = 36):
    """
    Evaluate zeta_N(u) = zeta(u) * prod_{p | N} (1 - p^{-u}),
    and its first and second derivatives zeta_N'(u), zeta_N''(u).
    """
    u = np.asarray(u, dtype=np.complex128)
    z0, z1, z2 = aud.riemann_zeta_and_derivs(u, K=K_em) if hasattr(aud, "riemann_zeta_and_derivs") else aud.riemann_zeta_and_logderivs(u, K=K_em)
    for p in aud.factorize(N):
        lp = math.log(p)
        pm = np.exp(-u * lp)
        f0 = 1.0 - pm
        f1 = lp * pm
        f2 = -(lp * lp) * pm
        # Product rule: (z * f)'' = z'' f + 2 z' f' + z f''
        nz2 = z2 * f0 + 2.0 * z1 * f1 + z0 * f2
        nz1 = z1 * f0 + z0 * f1
        nz0 = z0 * f0
        z0, z1, z2 = nz0, nz1, nz2
    return z0, z1, z2


def eval_D_N_trunc(w: np.ndarray, N: int, X: float, weights: np.ndarray = None) -> np.ndarray:
    """
    Evaluate exact finite diagonal sum:
      D_N^{<=X, w}(w) = sum_{n <= X, (n,N)=1} Lambda(n)^2 * w(n)^2 * n^{-(1+w)}
    for 1D complex array w.
    """
    w = np.asarray(w, dtype=np.complex128)
    X_int = int(math.floor(X))
    if X_int < 2:
        return np.zeros_like(w)
    lam = aud.von_mangoldt_array(X_int)
    ns = np.arange(2, X_int + 1)
    mask = (lam[ns] > 0.0) & (np.gcd(ns, N) == 1)
    ns = ns[mask]
    if len(ns) == 0:
        return np.zeros_like(w)
    coeffs = lam[ns] ** 2
    if weights is not None:
        coeffs = coeffs * (weights[ns] ** 2)
    log_n = np.log(ns.astype(np.float64))
    # Evaluate in chunks to keep RAM tiny
    w_flat = w.ravel()
    out = np.zeros_like(w_flat)
    chunk = 256
    for i0 in range(0, len(w_flat), chunk):
        wc = w_flat[i0 : i0 + chunk]
        # shape (len(wc), len(ns))
        out[i0 : i0 + chunk] = np.exp(-np.outer(1.0 + wc, log_n)).dot(coeffs)
    return out.reshape(w.shape)


# ---------------------------------------------------------------------------
# 2. Simultaneous Evaluation of L(u, chi), L'(u, chi), and g_chi(s) = L'/L
# ---------------------------------------------------------------------------

def eval_L_Lp_g_matrices(s_arr: np.ndarray, N: int, K_em: int = 36):
    """
    Evaluate L(1/2 + s_j, chi), L'(1/2 + s_j, chi), and g_chi(s_j) = (L'/L)(1/2 + s_j, chi)
    for all odd characters chi in X_N^- and all s_j in s_arr.
    Returns (L_mat, Lp_mat, G_mat, group_info) each of shape (phi(N)//2, len(s_arr)).
    """
    dims, coprime_a, coords, neg1_coords = aud.multiplicative_group_structure(N)
    odd_mask = aud.odd_character_mask(dims, neg1_coords)
    u_arr = 0.5 + np.asarray(s_arr, dtype=np.complex128)
    M = len(u_arr)
    phiN = len(coprime_a)
    n_odd = phiN // 2

    L_mat = np.empty((n_odd, M), dtype=np.complex128)
    Lp_mat = np.empty((n_odd, M), dtype=np.complex128)
    G_mat = np.empty((n_odd, M), dtype=np.complex128)

    x_a = coprime_a.astype(np.float64) / N
    logN = math.log(N)

    key_to_slot = {}
    unique_u = []
    pos_indices = []
    neg_indices = []
    for j, uj in enumerate(u_arr):
        key = (round(float(uj.real), 12), round(abs(float(uj.imag)), 12))
        if key not in key_to_slot:
            key_to_slot[key] = len(unique_u)
            unique_u.append(complex(uj.real, abs(float(uj.imag))))
            pos_indices.append([])
            neg_indices.append([])
        slot = key_to_slot[key]
        if uj.imag >= 0.0:
            pos_indices[slot].append(j)
        else:
            neg_indices[slot].append(j)

    unique_u = np.array(unique_u, dtype=np.complex128)
    U_len = len(unique_u)
    batch_size = max(1, min(U_len, int(200000 // max(phiN, 1))))

    for i0 in range(0, U_len, batch_size):
        i1 = min(U_len, i0 + batch_size)
        ub = unique_u[i0:i1]
        z0, z1 = aud.hurwitz_zeta_and_derivs(ub[None, :], x_a[:, None], K=K_em, need_d2=False)

        H0_pos = aud.fast_odd_char_transform(z0, dims, coords, odd_mask)
        H1_pos = aud.fast_odd_char_transform(z1, dims, coords, odd_mask)
        N_neg_u = np.exp(-ub * logN)[None, :]
        L_pos = N_neg_u * H0_pos
        Lp_pos = N_neg_u * (H1_pos - logN * H0_pos)
        G_pos = -logN + H1_pos / H0_pos

        need_neg = any(len(neg_indices[s]) > 0 for s in range(i0, i1))
        if need_neg:
            ub_conj = ub.conj()
            H0_neg = aud.fast_odd_char_transform(z0.conj(), dims, coords, odd_mask)
            H1_neg = aud.fast_odd_char_transform(z1.conj(), dims, coords, odd_mask)
            N_neg_uc = np.exp(-ub_conj * logN)[None, :]
            L_neg = N_neg_uc * H0_neg
            Lp_neg = N_neg_uc * (H1_neg - logN * H0_neg)
            G_neg = -logN + H1_neg / H0_neg

        for local_k, slot in enumerate(range(i0, i1)):
            for j in pos_indices[slot]:
                L_mat[:, j] = L_pos[:, local_k]
                Lp_mat[:, j] = Lp_pos[:, local_k]
                G_mat[:, j] = G_pos[:, local_k]
            if need_neg:
                for j in neg_indices[slot]:
                    L_mat[:, j] = L_neg[:, local_k]
                    Lp_mat[:, j] = Lp_neg[:, local_k]
                    G_mat[:, j] = G_neg[:, local_k]

    group_info = (dims, coprime_a, coords, odd_mask)
    return L_mat, Lp_mat, G_mat, group_info


def eval_dirichlet_poly_matrix(coeffs: np.ndarray, s_arr: np.ndarray, N: int, group_info) -> np.ndarray:
    """
    Evaluate H(1/2 + s_j, chi) = sum_{1 <= n < len(coeffs)} coeffs[n] * chi(n) * n^{-(1/2 + s_j)}
    for all odd characters chi in X_N^- and all s_j in s_arr.
    Uses residue-class binning + fast_odd_char_transform + conjugate symmetry.
    """
    dims, coprime_a, coords, odd_mask = group_info
    u_arr = 0.5 + np.asarray(s_arr, dtype=np.complex128)
    M = len(u_arr)
    phiN = len(coprime_a)
    n_odd = phiN // 2
    out = np.empty((n_odd, M), dtype=np.complex128)

    max_n = len(coeffs) - 1
    if max_n < 1:
        out.fill(0.0)
        return out

    # Map coprime residue a -> index in 0..phiN-1
    a_to_idx = np.full(N, -1, dtype=np.int64)
    a_to_idx[coprime_a] = np.arange(phiN, dtype=np.int64)

    # Active indices n with coeffs[n] != 0 and gcd(n, N) == 1
    ns = np.arange(1, max_n + 1, dtype=np.int64)
    res_idx = a_to_idx[ns % N]
    active = (res_idx >= 0) & (coeffs[1:] != 0.0)
    ns_act = ns[active]
    c_act = coeffs[ns_act].astype(np.float64)
    r_act = res_idx[active]
    log_n = np.log(ns_act.astype(np.float64))

    if len(ns_act) == 0:
        out.fill(0.0)
        return out

    # Unique (re, |im|) slots
    key_to_slot = {}
    unique_u = []
    pos_indices = []
    neg_indices = []
    for j, uj in enumerate(u_arr):
        key = (round(float(uj.real), 12), round(abs(float(uj.imag)), 12))
        if key not in key_to_slot:
            key_to_slot[key] = len(unique_u)
            unique_u.append(complex(uj.real, abs(float(uj.imag))))
            pos_indices.append([])
            neg_indices.append([])
        slot = key_to_slot[key]
        if uj.imag >= 0.0:
            pos_indices[slot].append(j)
        else:
            neg_indices[slot].append(j)

    unique_u = np.array(unique_u, dtype=np.complex128)
    U_len = len(unique_u)
    batch_size = max(1, min(U_len, int(200000 // max(phiN, len(ns_act), 1))))

    # Check if every active n has unique residue class (always true when max_n < N!)
    is_unique_res = (max_n < N)

    for i0 in range(0, U_len, batch_size):
        i1 = min(U_len, i0 + batch_size)
        ub = unique_u[i0:i1]
        bs = i1 - i0
        # terms shape (len(ns_act), bs)
        terms = np.exp(-np.outer(log_n, ub)) * c_act[:, None]
        vals_a = np.zeros((phiN, bs), dtype=np.complex128)
        if is_unique_res:
            vals_a[r_act, :] = terms
        else:
            np.add.at(vals_a, r_act, terms)

        H_pos = aud.fast_odd_char_transform(vals_a, dims, coords, odd_mask)
        need_neg = any(len(neg_indices[s]) > 0 for s in range(i0, i1))
        if need_neg:
            H_neg = aud.fast_odd_char_transform(vals_a.conj(), dims, coords, odd_mask)

        for local_k, slot in enumerate(range(i0, i1)):
            for j in pos_indices[slot]:
                out[:, j] = H_pos[:, local_k]
            if need_neg:
                for j in neg_indices[slot]:
                    out[:, j] = H_neg[:, local_k]

    return out


# ---------------------------------------------------------------------------
# 3. Exact Vaughan Diagonal Dirichlet Series D_N^{BB}, D_N^{BC}, D_N^{CC}
# ---------------------------------------------------------------------------

def _jordan_phi_and_derivs(max_g: int, w: np.ndarray, mu_arr: np.ndarray, N: int):
    """
    Compute phi_{1+w}(g) = sum_{q | g} mu(q) * (g/q)^{1+w} and its 1st, 2nd w-derivatives
    for all 1 <= g <= max_g coprime to N and 1D complex array w of length L.
    Uses exact multiplicative formula:
      phi_{1+w}(g) = g^{1+w} * prod_{p | g} (1 - p^{-(1+w)}).
    Returns arrays (P0, P1, P2) of shape (max_g + 1, len(w)).
    """
    L = len(w)
    P0 = np.zeros((max_g + 1, L), dtype=np.complex128)
    P1 = np.zeros((max_g + 1, L), dtype=np.complex128)
    P2 = np.zeros((max_g + 1, L), dtype=np.complex128)
    s = 1.0 + w

    # Precompute prime factors up to max_g
    spf = np.arange(max_g + 1, dtype=np.int64)
    for i in range(2, int(max_g ** 0.5) + 1):
        if spf[i] == i:
            spf[i * i : max_g + 1 : i] = i

    P0[1, :] = 1.0
    for g in range(2, max_g + 1):
        if math.gcd(g, N) != 1:
            continue
        lg = math.log(g)
        f0 = np.exp(s * lg)
        f1 = lg * f0
        f2 = (lg * lg) * f0
        # Distinct prime divisors of g
        tmp = g
        while tmp > 1:
            p = int(spf[tmp])
            while tmp % p == 0:
                tmp //= p
            lp = math.log(p)
            pm = np.exp(-s * lp)
            e0 = 1.0 - pm
            e1 = lp * pm
            e2 = -(lp * lp) * pm
            nf2 = f2 * e0 + 2.0 * f1 * e1 + f0 * e2
            nf1 = f1 * e0 + f0 * e1
            nf0 = f0 * e0
            f0, f1, f2 = nf0, nf1, nf2
        P0[g, :] = f0
        P1[g, :] = f1
        P2[g, :] = f2
    return P0, P1, P2


def eval_vaughan_diagonals(w_arr: np.ndarray, N: int, a_coeff: np.ndarray,
                           mu_coeff: np.ndarray, K_em: int = 36):
    """
    Evaluate EXACTLY (to ~1e-12 precision) the 6 diagonal Dirichlet series
      D_N^{AA}(w), D_N^{BB}(w), D_N^{CC}(w), D_N^{AB}(w), D_N^{AC}(w), D_N^{BC}(w)
    for the Vaughan decomposition:
      A(w, chi) = sum_{m <= U} a_coeff[m] chi(m) m^{-w}
      M(w, chi) = sum_{d <= V} mu_coeff[d] chi(d) d^{-w}
      B(w, chi) = -L'(w, chi) M(w, chi) - A(w, chi) M(w, chi) L(w, chi)
      C(w, chi) = (-L'/L(w, chi) - A(w, chi)) * (1 - L(w, chi) M(w, chi))
    where A(n) + B(n) + C(n) = Lambda(n) for all n >= 1.
    Returns dict mapping 'AA', 'BB', 'CC', 'AB', 'AC', 'BC', 'all' -> 1D complex arrays of shape w_arr.shape.
    """
    w_arr = np.asarray(w_arr, dtype=np.complex128)
    w_flat = w_arr.ravel()
    L = len(w_flat)
    U = len(a_coeff) - 1
    V = len(mu_coeff) - 1
    UV = U * V
    max_UV = max(U, V, UV)

    # Zero out non-coprime entries in a_coeff and mu_coeff
    a_c = a_coeff.copy().astype(np.float64)
    mu_c = mu_coeff.copy().astype(np.float64)
    for m in range(1, U + 1):
        if math.gcd(m, N) != 1:
            a_c[m] = 0.0
    for d in range(1, V + 1):
        if math.gcd(d, N) != 1:
            mu_c[d] = 0.0

    # Convolution c_r = sum_{m*d = r} a_c[m] * mu_c[d] for r <= UV
    c_tilde = np.zeros(max_UV + 1, dtype=np.float64)
    nz_m = np.nonzero(a_c)[0]
    nz_d = np.nonzero(mu_c)[0]
    for m in nz_m:
        am = a_c[m]
        ds = nz_d[nz_d <= UV // m]
        c_tilde[m * ds] += am * mu_c[ds]
    # Add mu_c[d] * log(d) into c_tilde
    for d in nz_d:
        c_tilde[d] += mu_c[d] * math.log(int(d))

    # Exact b(n) for n <= max(U, V) (needed for finite sums D^{AB}, D^{AC}, and prime-power check)
    # b(n) = (log n) * sum_{d|n} mu_c[d] - sum_{r|n} c_tilde[r]
    M_small = max(U, V, 2)
    lam_small = aud.von_mangoldt_array(M_small)

    # 1. Exact D_N^{all}(w)
    D_all = aud.eval_D_N(w_flat, N, K_em=K_em)

    # 2. Exact D_N^{AA}, D_N^{AB}, D_N^{AC} (all supported on n <= U)
    b_small = np.zeros(M_small + 1, dtype=np.float64)
    b1_small = np.zeros(M_small + 1, dtype=np.float64)
    for d in nz_d:
        b1_small[d : M_small + 1 : d] += mu_c[d]
    for r in np.nonzero(c_tilde[: M_small + 1])[0]:
        b_small[r : M_small + 1 : r] -= c_tilde[r]
    ns_s = np.arange(1, M_small + 1)
    b_small[1:] += np.log(ns_s.astype(np.float64)) * b1_small[1:]

    D_AA = np.zeros(L, dtype=np.complex128)
    D_AB = np.zeros(L, dtype=np.complex128)
    D_AC = np.zeros(L, dtype=np.complex128)
    if len(nz_m) > 0:
        a_v = a_c[nz_m]
        b_v = b_small[nz_m]
        c_v = lam_small[nz_m] - a_v - b_v
        l_m = np.log(nz_m.astype(np.float64))
        P_m = np.exp(-np.outer(1.0 + w_flat, l_m))
        D_AA = P_m.dot(a_v * a_v)
        D_AB = P_m.dot(a_v * b_v)
        D_AC = P_m.dot(a_v * c_v)

    # 3. Exact D_N^{BB}(w) = H_{c_tilde, c_tilde}(w) + 2 * d/dw H_{mu, c_tilde}(w) + d^2/dw^2 H_{mu, mu}(w)
    # Wait: check sign! b(n) = (log n)*b1(n) - b0(n), so:
    #   b(n)^2 = (log n)^2 b1^2 - 2 (log n) b1 b0 + b0^2.
    #   Since d/dw n^{-(1+w)} = -(log n) n^{-(1+w)}:
    #     sum b0^2 n^{-(1+w)}              =  H_{c_tilde, c_tilde}(w)
    #     sum -2 (log n) b1 b0 n^{-(1+w)}  = +2 * H'_{mu, c_tilde}(w)
    #     sum (log n)^2 b1^2 n^{-(1+w)}    = +1 * H''_{mu, mu}(w)
    # Let's compute S_{alpha, beta}(w) = sum_{g <= R} phi_{1+w}(g) * A_g(w) * B_g(w)
    # along with its 1st & 2nd derivatives!
    z0, z1, z2 = zeta_N_and_derivs(1.0 + w_flat, N, K_em=K_em)
    mu_arr = mobius_array(max_UV)
    P0, P1, P2 = _jordan_phi_and_derivs(max_UV, w_flat, mu_arr, N)

    # Precompute r^{-(1+w)}, (-log r)*r^{-(1+w)}, (log r)^2 * r^{-(1+w)} for active r <= max_UV
    nz_ct = np.nonzero(c_tilde)[0]
    all_active_r = np.union1d(nz_d, nz_ct)
    s_flat = 1.0 + w_flat

    # Build A_g(w) = sum_{g | r} alpha_r r^{-(1+w)} and derivatives for alpha = mu_c (up to V) and alpha = c_tilde (up to max_UV)
    def build_div_sums(coeff_arr, max_g_need, need_d1=False, need_d2=False):
        nz = np.nonzero(coeff_arr)[0]
        F0 = np.zeros((max_g_need + 1, L), dtype=np.complex128)
        F1 = np.zeros((max_g_need + 1, L), dtype=np.complex128) if need_d1 else None
        F2 = np.zeros((max_g_need + 1, L), dtype=np.complex128) if need_d2 else None
        # Compute terms for each active r and scatter to divisors g | r (with g <= max_g_need)
        if len(nz) == 0:
            return F0, F1, F2
        lr = np.log(nz.astype(np.float64))
        t0 = np.exp(-np.outer(lr, s_flat)) * coeff_arr[nz][:, None]  # shape (len(nz), L)
        t1 = (-lr[:, None]) * t0 if need_d1 else None
        t2 = (lr[:, None] ** 2) * t0 if need_d2 else None
        # For each g <= max_g_need, sum over multiples r = g * k in nz
        # Build map r -> position in nz
        pos = np.full(len(coeff_arr), -1, dtype=np.int64)
        pos[nz] = np.arange(len(nz), dtype=np.int64)
        max_r = len(coeff_arr) - 1
        for g in range(1, max_g_need + 1):
            if math.gcd(g, N) != 1:
                continue
            mults = pos[g : max_r + 1 : g]
            mults = mults[mults >= 0]
            if len(mults) == 0:
                continue
            F0[g, :] = np.sum(t0[mults, :], axis=0)
            if need_d1:
                F1[g, :] = np.sum(t1[mults, :], axis=0)
            if need_d2:
                F2[g, :] = np.sum(t2[mults, :], axis=0)
        return F0, F1, F2

    M0, M1, M2 = build_div_sums(mu_c, V, need_d1=True, need_d2=True)
    C0, C1, _ = build_div_sums(c_tilde, max_UV, need_d1=True, need_d2=False)

    # Term 1: H_{c_tilde, c_tilde}(w) = z0 * sum_{g <= max_UV} P0[g] * C0[g]^2
    S_cc_0 = np.sum(P0[1 : max_UV + 1] * (C0[1 : max_UV + 1] ** 2), axis=0)
    H_cc = z0 * S_cc_0

    # Term 2: 2 * H'_{mu, c_tilde}(w) where H_{mu, ct} = z0 * sum_{g <= V} P0[g] * M0[g] * C0[g]
    S_mc_0 = np.sum(P0[1 : V + 1] * M0[1 : V + 1] * C0[1 : V + 1], axis=0)
    S_mc_1 = np.sum(
        P1[1 : V + 1] * M0[1 : V + 1] * C0[1 : V + 1]
        + P0[1 : V + 1] * M1[1 : V + 1] * C0[1 : V + 1]
        + P0[1 : V + 1] * M0[1 : V + 1] * C1[1 : V + 1],
        axis=0,
    )
    H_mc_1 = z1 * S_mc_0 + z0 * S_mc_1

    # Term 3: H''_{mu, mu}(w) where H_{mu, mu} = z0 * sum_{g <= V} P0[g] * M0[g]^2
    # Let Q_g = M0[g]^2 => Q'_g = 2 M0 M1, Q''_g = 2 (M1^2 + M0 M2)
    Q0 = M0[1 : V + 1] ** 2
    Q1 = 2.0 * M0[1 : V + 1] * M1[1 : V + 1]
    Q2 = 2.0 * (M1[1 : V + 1] ** 2 + M0[1 : V + 1] * M2[1 : V + 1])
    S_mm_0 = np.sum(P0[1 : V + 1] * Q0, axis=0)
    S_mm_1 = np.sum(P1[1 : V + 1] * Q0 + P0[1 : V + 1] * Q1, axis=0)
    S_mm_2 = np.sum(P2[1 : V + 1] * Q0 + 2.0 * P1[1 : V + 1] * Q1 + P0[1 : V + 1] * Q2, axis=0)
    H_mm_2 = z2 * S_mm_0 + 2.0 * z1 * S_mm_1 + z0 * S_mm_2

    D_BB = H_cc + 2.0 * H_mc_1 + H_mm_2

    # 4. Exact D_N^{\Lambda B}(w) = D_all(w) + prime-power correction
    #    For prime power p^k (p nmid N):
    #      b(p^k) = (k log p) * sum_{d | p^k, d <= V} mu_c[d] - sum_{r | p^k, r <= UV} c_tilde[r].
    #    Notice:
    #      - For p > max(U, V): only d=1 divides p^k with d <= V, and only r=1 divides p^k with r <= UV
    #        (WAIT: what if p <= UV and p > max(U, V)?! Could c_tilde[p] be nonzero?!
    #         Check c_tilde[r] = sum_{m*d=r, m<=U, d<=V} a_m mu_d + mu_r log r!
    #         If p is prime and p > max(U, V), then m*d = p forces (m=p, d=1) or (m=1, d=p), BOTH impossible!
    #         What about p^2 <= UV? If p <= max(U, V) already handled, if p > max(U, V), then p^2 has NO
    #         factorization m*d with m <= U, d <= V!
    #         SO FOR EVERY PRIME p > max(U, V), EVERY divisor r | p^k with r > 1 has c_tilde[r] = 0 and mu_c[r] = 0!
    #         Hence b(p^k) = mu_c[1] * k * log(p) - c_tilde[1] = k * log(p) (since mu_c[1]=1, a_c[1]=0 => c_tilde[1]=0)!)
    D_lamB = D_all.copy()
    cut_p = max(U, V)
    # 4a. Primes p <= cut_p (p nmid N): compute exact correction sum_{k >= 1} Lambda(p^k)*(b(p^k) - Lambda(p^k)) / p^{k(1+w)}
    small_ps = aud.sieve_primes(max(cut_p, 2))
    for p in small_ps:
        p = int(p)
        if N % p == 0:
            continue
        lp = math.log(p)
        # For k = 1, 2, ... up to k_max where p^{-k} < 1e-16 (at most ~55 for p=2, ~35 for p=3)
        k_max = max(2, int(math.ceil(37.0 / lp)))
        # Precompute sum_{d | p^k} mu_c[d] = mu_c[1] + (mu_c[p] if p <= V else 0) (independent of k >= 1!)
        b1_pk = mu_c[1] + (mu_c[p] if p <= V else 0.0)
        # sum_{r | p^k} c_tilde[r] = sum_{j=0}^k c_tilde[p^j] (saturates once p^j > UV)
        ct_cum = c_tilde[1]
        pj = 1
        pm = np.exp(-s_flat * lp)
        pm_k = pm.copy()
        for k in range(1, k_max + 1):
            if pj <= max_UV // p:
                pj *= p
                if pj <= max_UV:
                    ct_cum += c_tilde[pj]
            b_pk = (k * lp) * b1_pk - ct_cum
            diff = lp * (b_pk - lp)
            if abs(diff) > 0.0:
                D_lamB += diff * pm_k
            pm_k = pm_k * pm

    # 4b. Primes p > cut_p (p nmid N): for k >= 2, Lambda(p^k)*(b(p^k) - Lambda(p^k)) = (k - 1) * (log p)^2.
    #     Sum_{k >= 2} (k - 1) x^k = x^2 / (1 - x)^2 where x = p^{-(1+w)}.
    #     Take primes up to 5000 (tail sum_{p > 5000} (log p)^2 / p^2 < 1e-4? Wait: for Re(w) ~ 0.2,
    #     sum_{p > P} (log p)^2 / p^{2.4} ~ P^{-1.4} log P; at P = 20000, 20000^{-1.4}*10 ~ 1e-5;
    #     better yet, extract via (zeta'/zeta)'(2(1+w)) or sum primes up to 50000 which takes 10 ms!)
    #     Wait: exact prime-power identity!
    #     sum_p (log p)^2 * p^{-2s} / (1 - p^{-s})^2 = sum_p (log p)^2 * sum_{k>=2} (k-1) p^{-ks}.
    #     Meanwhile -(zeta'/zeta)'(s) = -sum_n Lambda(n) log(n) n^{-s} = -sum_p (log p)^2 sum_{k>=1} k p^{-ks}!
    #     Compare!
    #       sum_p (log p)^2 sum_{k>=2} (k-1) p^{-ks} = [sum_p (log p)^2 sum_{k>=1} k p^{-ks}] - D_all(w)
    #       = (zeta'/zeta)'(1+w) - D_all(w)  (WAIT: CHECK SIGN OF (zeta'/zeta)'!!)
    #     LET'S CHECK!
    #       -zeta'/zeta(s) = sum_n Lambda(n) n^{-s}
    #       d/ds (-zeta'/zeta(s)) = -sum_n Lambda(n) log(n) n^{-s}
    #       => +(zeta'/zeta)'(s) = +sum_n Lambda(n) log(n) n^{-s} = sum_p (log p)^2 sum_{k>=1} k p^{-ks}!!
    #     HOLD ON! THAT'S EXACT FOR ALL PRIMES p!
    #     For p nmid N: sum_{(n,N)=1} Lambda(n) log(n) n^{-s} = (zeta_N'/zeta_N)'(s)!!
    #     SO:
    #       sum_{p nmid N} sum_{k >= 2} (k-1) (log p)^2 p^{-ks} = (zeta_N'/zeta_N)'(s) - D_all(w)!!
    #     SUBTRACT ONLY THE FINITE PRIMES p <= cut_p! ZERO TRUNCATION TAIL — 14-DIGIT EXACT!!
    d_logderiv_N = z2 / z0 - (z1 / z0) ** 2  # = (zeta_N'/zeta_N)'(1+w) = sum_{(n,N)=1} Lambda(n) log(n) n^{-(1+w)}
    D_lamB += (d_logderiv_N - D_all)
    # Subtract the k >= 2 (k-1)(log p)^2 p^{-ks} terms for p <= cut_p (since 4a already handled them!)
    for p in small_ps:
        p = int(p)
        if N % p == 0:
            continue
        lp = math.log(p)
        pm = np.exp(-s_flat * lp)
        D_lamB -= (lp * lp) * (pm * pm) / ((1.0 - pm) ** 2)

    # 5. Exact D_N^{BC} and D_N^{CC}
    D_BC = D_lamB - D_AB - D_BB
    D_CC = D_all - D_AA - D_BB - 2.0 * D_AB - 2.0 * D_AC - 2.0 * D_BC

    return {
        "AA": D_AA.reshape(w_arr.shape),
        "BB": D_BB.reshape(w_arr.shape),
        "CC": D_CC.reshape(w_arr.shape),
        "AB": D_AB.reshape(w_arr.shape),
        "AC": D_AC.reshape(w_arr.shape),
        "BC": D_BC.reshape(w_arr.shape),
        "all": D_all.reshape(w_arr.shape),
    }


# ---------------------------------------------------------------------------
# 4. Grid & Matrix Construction Helpers
# ---------------------------------------------------------------------------

def build_boundary_grid(alpha: float, beta: float, T_max: float = 20.0, h: float = 0.125, gamma: float = 1.0):
    n_half = int(round(T_max / h))
    ts = np.linspace(-n_half * h, n_half * h, 2 * n_half + 1)
    M_line = len(ts)
    w_line = np.full(M_line, h, dtype=np.float64)
    w_line[0] = 0.5 * h
    w_line[-1] = 0.5 * h

    s_left = alpha + 1j * ts
    s_right = beta + 1j * ts
    s_all = np.concatenate([s_left, s_right])
    w_all = np.concatenate([w_line, w_line])
    sqrt_w = np.sqrt(w_all)
    # (1 + s)^{-gamma} = exp(-gamma * log(1 + s))
    denom_inv = np.exp(-gamma * np.log(1.0 + s_all))
    scale_vec = sqrt_w * denom_inv

    dt_unique = np.linspace(-2.0 * n_half * h, 2.0 * n_half * h, 4 * n_half + 1)
    idx_i = np.arange(M_line)[:, None]
    idx_j = np.arange(M_line)[None, :]
    diff_idx = idx_i - idx_j + 2 * n_half

    return {
        "alpha": alpha, "beta": beta, "T_max": T_max, "h": h, "gamma": gamma,
        "n_half": n_half, "M_line": M_line, "ts": ts,
        "s_all": s_all, "w_all": w_all, "sqrt_w": sqrt_w,
        "denom_inv": denom_inv, "scale_vec": scale_vec,
        "dt_unique": dt_unique, "diff_idx": diff_idx,
    }


def toeplitz_block_to_op(f_aa: np.ndarray, f_ab: np.ndarray, f_bb: np.ndarray, grid: dict) -> np.ndarray:
    diff_idx = grid["diff_idx"]
    scale_vec = grid["scale_vec"]
    raw = np.block([
        [f_aa[diff_idx], f_ab[diff_idx]],
        [f_ab[diff_idx].conj().T, f_bb[diff_idx]],
    ])
    C = (scale_vec[:, None] * raw) * scale_vec.conj()[None, :]
    return 0.5 * (C + C.conj().T)


def build_D_and_K_ops(N: int, grid: dict, K_em: int = 36):
    alpha, beta = grid["alpha"], grid["beta"]
    dt_u = grid["dt_unique"]
    diff_idx = grid["diff_idx"]
    scale_vec = grid["scale_vec"]
    s_all = grid["s_all"]

    D_aa = aud.eval_D_N(2.0 * alpha + 1j * dt_u, N, K_em=K_em)
    D_ab = aud.eval_D_N((alpha + beta) + 1j * dt_u, N, K_em=K_em)
    D_bb = aud.eval_D_N(2.0 * beta + 1j * dt_u, N, K_em=K_em)
    C_D = toeplitz_block_to_op(D_aa, D_ab, D_bb, grid)

    SN = aud.singular_series(N)
    X1_all = aud.eval_X1(s_all)
    def _Kb(rw):
        wu = rw + 1j * dt_u
        fu = SN * np.exp(wu * math.log(math.pi / N)) * aud.eval_euler_P_N(wu, N, K_em=K_em) * aud.riemann_zeta_reflection(1.0 - wu, K=K_em)
        return fu[diff_idx]
    K_core = np.block([[_Kb(2.0 * alpha), _Kb(alpha + beta)], [_Kb(alpha + beta).conj().T, _Kb(2.0 * beta)]])
    K_raw = K_core * (X1_all[:, None] * X1_all.conj()[None, :])
    C_K = (scale_vec[:, None] * K_raw) * scale_vec.conj()[None, :]
    C_K = 0.5 * (C_K + C_K.conj().T)
    return C_D, C_K


def op_stats(C: np.ndarray) -> dict:
    """Exact operator norm, HS norm, trace, min/max eigenvalues of a Hermitian matrix."""
    H = 0.5 * (C + C.conj().T)
    eigs = np.linalg.eigvalsh(H)
    return {
        "op": float(max(abs(eigs[0]), abs(eigs[-1]))),
        "hs": float(np.sqrt(np.sum(eigs * eigs))),
        "tr": float(np.sum(eigs)),
        "eig_min": float(eigs[0]),
        "eig_max": float(eigs[-1]),
    }


def build_v_N(N: int, grid: dict) -> np.ndarray:
    """Build boundary trace of Li & Liu's Riesz vector v_N (for gamma=1)."""
    alpha, beta = grid["alpha"], grid["beta"]
    Nu = N * aud._U_NODES
    denom_u = (Nu ** (-2.0 * alpha)) + (Nu ** (-2.0 * beta))
    base_u = (aud._U_WEIGHTS * aud._V_NODES / (denom_u * aud._U_NODES)) / (2.0 * math.pi)
    vals = np.exp(-np.outer(grid["s_all"], np.log(Nu))).dot(base_u)
    return grid["sqrt_w"] * vals


def build_v_N_gamma(N: int, grid: dict, gamma: float) -> np.ndarray:
    """
    Build boundary trace of the Riesz vector v_{N, gamma} corresponding to kernel denominator
    (1 + s)^{-gamma} (1 + z_bar)^{-gamma}, satisfying <T_{N, gamma} v, v> = r(N)!
    Recall in tau-space (u = e^{-tau}/N), the Riesz functional is:
      L(h) = (1/(2*pi*i)) int_{Re s = sigma_*} N^s tilde{Phi}(s) (1 + s)^gamma h(s) ds
           = int_R h_hat(tau) * conj(psi_gamma(tau)) dtau.
    Using Fourier inversion of (1 + s)^gamma tilde{Phi}(s):
      With F(xi) = Phi(e^xi) supported on [-log 3, -log(3/2)],
      tilde{Phi}(s) = int F(xi) e^{s*xi} dxi.
      On s = i*omega, (1 + i*omega)^gamma * tilde{Phi}(i*omega) = int V_gamma(xi) e^{i*omega*xi} dxi,
      where V_gamma(xi) is computed cleanly via high-res FFT on [-4, 4] (F is C_c^infty!).
    """
    alpha, beta = grid["alpha"], grid["beta"]
    # Evaluate V_gamma(xi) on a fine uniform grid in xi in [-3, 1] (F supported in [-1.099, -0.405])
    # Wait: (1 - d/dxi)^gamma F(xi) for non-integer gamma is nonlocal (exponential tail e^{-xi} for xi > -0.405?
    # Let's check! (1 + s)^gamma has branch cut on Re s <= -1, so its inverse Laplace transform decays as e^{-(-xi)} for xi < 0!
    # Specifically: (1 + s)^gamma tilde{Phi}(s) is holomorphic on Re s > -1!
    # Therefore by Cauchy's theorem, for ANY s with Re s in (alpha, beta):
    #   Let G_gamma(s) = (1 + s)^gamma * tilde{Phi}(s) * N^s.
    #   Then psi_gamma(tau) = (1/(2*pi)) int_{-infty}^{infty} G_gamma(sigma + i*t) e^{-(sigma+it)*tau} dt / (e^{2*alpha*tau} + e^{2*beta*tau})
    #   Wait: even simpler and 100% EXACT directly in frequency (t) space!
    #   Check Li & Liu Prop 7.4 in Fourier space:
    #     For h(s) = (1/sqrt(2*pi)) int_R e^{s*tau} hat_h(tau) dtau,
    #     ||h||_{H_N}^2 = int_R |hat_h(tau)|^2 (e^{2*alpha*tau} + e^{2*beta*tau}) dtau,
    #     L(h) = (1/sqrt(2*pi)) int_R g_gamma(tau) hat_h(tau) dtau,
    #     where g_gamma(tau) = (1/(2*pi)) int_R N^{sigma+it} (1+sigma+it)^gamma tilde{Phi}(sigma+it) e^{-(sigma+it)*tau} dt!
    #     (Wait: check sign of tau! For gamma=1:
    #      int_{1/3}^{2/3} V(u) (Nu)^s du/u = int_R V(e^{-tau}/N) e^{-s*tau} dtau => tau = -log(Nu) < 0!
    #      Check: in build_v_N above, v_N(s) = (1/(2*pi)) int (Nu)^{-s} V(u) / ((Nu)^{-2*alpha} + (Nu)^{-2*beta}) du/u
    #      = (1/(2*pi)) int e^{s*tau} V(e^{-tau}/N) / (e^{2*alpha*tau} + e^{2*beta*tau}) dtau!)
    #   Compute g_gamma(x) := (1/(2*pi)) int_R (1 + i*omega)^gamma tilde{Phi}(i*omega) e^{-i*omega*x} domega
    #   where x = log u (so tau = -log(N) - x, and g_gamma(x) = V(e^x) when gamma = 1!).
    #   Check! For gamma = 1:
    #     (1 + i*omega) * int Phi(e^y) e^{i*omega*y} dy = int (Phi(e^y) - d/dy Phi(e^y)) e^{i*omega*y} dy
    #     => inverse FT at x = log u gives Phi(u) - u*Phi'(u) = V(u)! EXACT!
    #   Note: (1 + i*omega)^gamma has branch cut on Im(omega) >= +1, i.e. upper half-plane,
    #   Wait: s = i*omega => 1 + s = 1 + i*omega = 0 at omega = +i (upper half-plane)!
    #   So for x > -log(3/2), shifting omega to -i*infty gives 0 (g_gamma(x) = 0 for x > -log(3/2))!
    #   For x < -log(3), shifting omega to +i*infty picks up the branch cut at omega = +i, decaying as e^{x} = u!
    #   So g_gamma(x) is supported on (-infty, -log(3/2)] and decays as O(e^x) as x -> -infty!
    #   Therefore x in [-18, 2] captures g_gamma(x) to < 1e-12 accuracy!
    N_fft = 8192
    L_x = 24.0  # x in [-20, 4]
    dx = L_x / N_fft
    xs = -20.0 + np.arange(N_fft) * dx
    us = np.exp(xs)
    F_x = aud.Phi_weight(us)  # supported in [1/3, 2/3], i.e. xs in [-1.099, -0.405]

    # Compute FT: F_hat(omega_k) = dx * sum_j F(x_j) e^{+i omega_k x_j}
    # Using standard numpy fft: fft(F) computes sum_j F_j e^{-2*pi*i*j*k/N_fft}
    # So omega_k = -2*pi*freq_k => +i*omega_k*(x_0 + j*dx) = -2*pi*i*j*k/N_fft + ...
    # Even cleaner: use np.fft.rfftfreq!
    freqs = np.fft.rfftfreq(N_fft, d=dx)  # cycles per unit x, >= 0
    omegas = 2.0 * math.pi * freqs
    # Forward FT with exp(-i * omega * x):
    # Note: tilde{Phi}(i*omega) = int F(x) e^{+i*omega*x} dx = conj(int F(x) e^{-i*omega*x} dx) since F is real!
    # Wait: let's just use rfft directly!
    # rfft(F_x)[k] = sum_j F(x_j) e^{-i*omega_k*(x_j - x_0)} = e^{+i*omega_k*x_0} * tilde{Phi}(-i*omega_k).
    # Multiply by (1 - i*omega_k)^gamma (since s = -i*omega_k for rfft!), then irfft!
    # CHECK for gamma = 1:
    #   d/dx (e^{+i*omega*x}) = +i*omega e^{+i*omega*x}
    #   In rfft(F): F_j = (1/N) sum_k F_hat_k e^{+i*omega_k*(x_j - x_0)},
    #   so (1 - d/dx) F_j corresponds to multiplying F_hat_k by (1 - i*omega_k)!!
    #   YES! And for general gamma, (1 - d/dx)^gamma F_j corresponds to multiplying F_hat_k by (1 - i*omega_k)^gamma!
    F_hat = np.fft.rfft(F_x)
    mult = np.exp(gamma * np.log(1.0 - 1j * omegas))
    g_x = np.fft.irfft(F_hat * mult, n=N_fft)  # real array of length N_fft

    # Keep only active support where |g_x| > 1e-13 (note: u = e^x, du/u = dx)
    # Wait: for gamma != integer, g_x(x) has a tiny wrap-around at x = -20 of size O(e^{-20}) ~ 2e-9;
    # zero out x > -log(3/2) + 0.05 (where exact value is 0 by Paley-Wiener!)
    g_x = np.where(xs <= -math.log(1.5) + 0.05, g_x, 0.0)
    active = np.abs(g_x) > 1e-13
    xs_a = xs[active]
    gx_a = g_x[active]

    log_Nu = math.log(N) + xs_a
    # Exact Q_{N, gamma} = (1/(2*pi)) * int (Nu)^{2*alpha} |g_x|^2 / (1 + (Nu)^{-2*(beta-alpha)}) dx
    # Wait: (Nu)^{-2*alpha} + (Nu)^{-2*beta} in denominator of v_N:
    denom_u = np.exp(-2.0 * alpha * log_Nu) + np.exp(-2.0 * beta * log_Nu)
    Q_exact_gamma = float(np.sum(dx * (gx_a ** 2) / denom_u) / (2.0 * math.pi))

    base_u = (dx * gx_a / denom_u) / (2.0 * math.pi)
    vals = np.exp(-np.outer(grid["s_all"], log_Nu)).dot(base_u)
    v_vec = grid["sqrt_w"] * vals
    return v_vec, Q_exact_gamma


# ---------------------------------------------------------------------------
# 5. Experiment 0: Rigorous Machine-Precision Unit Tests
# ---------------------------------------------------------------------------

def run_unit_tests():
    print("=" * 88)
    print("EXPERIMENT 0: MACHINE-PRECISION UNIT TESTS (L, L', VAUGHAN, EXACT DIAGONALS)")
    print("=" * 88)

    N_test = 210
    s_test = np.array([2.0 + 0.0j, 2.0 + 2.3j, 2.3 - 1.1j])  # Re(1/2 + s) >= 2.5
    L_mat, Lp_mat, G_mat, grp = eval_L_Lp_g_matrices(s_test, N_test, K_em=36)

    # Compare L, L' against direct Dirichlet sum n <= 10000
    ns = np.arange(1, 10001)
    c_L = np.ones(10001, dtype=np.float64)
    c_L[0] = 0.0
    c_Lp = -np.log(np.maximum(ns, 1).astype(np.float64))
    c_Lp = np.concatenate([[0.0], c_Lp])
    L_dir = eval_dirichlet_poly_matrix(c_L, s_test, N_test, grp)
    Lp_dir = eval_dirichlet_poly_matrix(c_Lp, s_test, N_test, grp)
    err_L = float(np.max(np.abs(L_mat - L_dir)))
    err_Lp = float(np.max(np.abs(Lp_mat - Lp_dir)))
    err_G = float(np.max(np.abs(G_mat - Lp_mat / L_mat)))
    print(f"0A. L, L', L'/L vs direct Dirichlet sum (N={N_test}, Re u >= 2.5):")
    print(f"    max|L - L_dir| = {err_L:.2e}, max|L' - L'_dir| = {err_Lp:.2e}, max|G - L'/L| = {err_G:.2e}")
    assert err_L < 1e-9 and err_Lp < 1e-8 and err_G < 1e-13

    # Test Vaughan algebraic identity on critical strip boundary s = 0.097 + i*t
    s_strip = np.array([0.097 + 0.0j, 0.097 + 3.7j, 0.125 - 6.2j])
    L_s, Lp_s, G_s, grp = eval_L_Lp_g_matrices(s_strip, N_test, K_em=36)
    U, V = 12, 12
    lam = aud.von_mangoldt_array(U)
    mu = mobius_array(V)
    for label, w_U, w_V in [
        ("Sharp Vaughan", np.ones(U + 1), np.ones(V + 1)),
        ("BV-Smoothed Vaughan", barban_vehov_weight(U, U ** 0.5, U), barban_vehov_weight(V, V ** 0.5, V)),
    ]:
        a_c = lam * w_U
        m_c = mu * w_V
        A_m = eval_dirichlet_poly_matrix(a_c, s_strip, N_test, grp)
        M_m = eval_dirichlet_poly_matrix(m_c, s_strip, N_test, grp)
        B_m = -Lp_s * M_m - A_m * M_m * L_s
        C_m = (-G_s - A_m) * (1.0 - L_s * M_m)
        id_err = float(np.max(np.abs((A_m + B_m + C_m) - (-G_s))))
        print(f"0B. {label} exact identity A+B+C = -L'/L on strip: max|err| = {id_err:.2e}")
        assert id_err < 1e-12

        # Verify exact Vaughan diagonals D^{AA..CC} against direct arithmetic sums at Re w = 2.2!
        w_chk = np.array([2.2 + 0.0j, 2.2 + 2.1j, 2.5 - 1.3j])
        D_exact = eval_vaughan_diagonals(w_chk, N_test, a_c, m_c, K_em=36)
        M_dir = 30000
        lam_big = aud.von_mangoldt_array(M_dir)
        a_big = np.zeros(M_dir + 1)
        a_big[: U + 1] = a_c
        # Direct b(n) = sum_{d|n} m_c[d] log(n/d) - sum_{m*d|n} a_c[m] m_c[d]
        b_big = np.zeros(M_dir + 1)
        b1 = np.zeros(M_dir + 1)
        for d in range(1, V + 1):
            if m_c[d] != 0.0 and math.gcd(d, N_test) == 1:
                b1[d : M_dir + 1 : d] += m_c[d]
                b_big[d : M_dir + 1 : d] -= m_c[d] * math.log(d)
        for m in range(1, U + 1):
            if a_c[m] != 0.0 and math.gcd(m, N_test) == 1:
                for d in range(1, V + 1):
                    if m_c[d] != 0.0 and math.gcd(d, N_test) == 1:
                        md = m * d
                        if md <= M_dir:
                            b_big[md : M_dir + 1 : md] -= a_c[m] * m_c[d]
        ns_b = np.arange(1, M_dir + 1)
        b_big[1:] += np.log(ns_b.astype(np.float64)) * b1[1:]
        c_big = lam_big - a_big - b_big
        cop = np.gcd(ns_b, N_test) == 1
        ns_c = ns_b[cop]
        l_nc = np.log(ns_c.astype(np.float64))
        P_dir = np.exp(-np.outer(1.0 + w_chk, l_nc))
        errs = {}
        for k, (x1, x2) in [
            ("AA", (a_big, a_big)), ("BB", (b_big, b_big)), ("CC", (c_big, c_big)),
            ("AB", (a_big, b_big)), ("AC", (a_big, c_big)), ("BC", (b_big, c_big)),
        ]:
            direct_val = P_dir.dot(x1[ns_c] * x2[ns_c])
            errs[k] = float(np.max(np.abs(D_exact[k] - direct_val)))
        print(f"    Exact D_N^{{ij}} vs direct sum (M={M_dir}, Re w>=2.2): " +
              ", ".join(f"{k}:{v:.2e}" for k, v in errs.items()))
        assert all(v < 1e-7 for v in errs.values()), f"Diagonal mismatch: {errs}"

    # Verify build_v_N_gamma at gamma=1 matches build_v_N to high precision!
    grid_t = build_boundary_grid(alpha=0.1, beta=0.125, T_max=16.0, h=0.125, gamma=1.0)
    v1 = build_v_N(1000, grid_t)
    v1_g, Q1_g = build_v_N_gamma(1000, grid_t, gamma=1.0)
    Q1_ex = aud.Q_N_exact(1000, 0.1, 0.125)
    print(f"0C. Riesz vector v_N_gamma(gamma=1.0) vs exact build_v_N: "
          f"|Q_g - Q_ex|={abs(Q1_g - Q1_ex):.2e}, max|v_g - v|={np.max(np.abs(v1_g - v1)):.2e}")
    assert abs(Q1_g - Q1_ex) < 1e-6 and np.max(np.abs(v1_g - v1)) < 1e-6
    print("=> ALL UNIT TESTS PASSED!\n")


# ---------------------------------------------------------------------------
# 6 & 7. Combined Single-Pass Low-RAM Experiments 1 & 2 (Short-Long + Vaughan)
# ---------------------------------------------------------------------------

def _chunked_gram(mat1: np.ndarray, mat2: np.ndarray, scale_vec: np.ndarray, fac_P: float, chunk: int = 4096) -> np.ndarray:
    """Compute (scale_vec[:,None] * mat1.T) @ (scale_vec[:,None] * mat2.T).conj().T * fac_P^2 in low-RAM chunks."""
    n_odd, M = mat1.shape
    out = np.zeros((M, M), dtype=np.complex128)
    s2 = fac_P * fac_P
    for c0 in range(0, n_odd, chunk):
        c1 = min(n_odd, c0 + chunk)
        A = mat1[c0:c1]  # (bs, M)
        B = mat2[c0:c1]  # (bs, M)
        out += A.T @ B.conj()
    out *= s2
    out = (scale_vec[:, None] * out) * scale_vec.conj()[None, :]
    return out


def eval_D_N_cross_weight(w: np.ndarray, N: int, X: float, w1: np.ndarray, w2: np.ndarray) -> np.ndarray:
    """Evaluate finite sum_{n <= X, (n,N)=1} Lambda(n)^2 * w1(n) * w2(n) * n^{-(1+w)}."""
    w = np.asarray(w, dtype=np.complex128)
    X_int = int(math.floor(X))
    if X_int < 2:
        return np.zeros_like(w)
    lam = aud.von_mangoldt_array(X_int)
    ns = np.arange(2, X_int + 1)
    mask = (lam[ns] > 0.0) & (np.gcd(ns, N) == 1)
    ns = ns[mask]
    if len(ns) == 0:
        return np.zeros_like(w)
    coeffs = (lam[ns] ** 2) * w1[ns] * w2[ns]
    nz = coeffs != 0.0
    ns = ns[nz]
    coeffs = coeffs[nz]
    if len(ns) == 0:
        return np.zeros_like(w)
    log_n = np.log(ns.astype(np.float64))
    w_flat = w.ravel()
    out = np.zeros_like(w_flat)
    chunk = 256
    for i0 in range(0, len(w_flat), chunk):
        wc = w_flat[i0 : i0 + chunk]
        out[i0 : i0 + chunk] = np.exp(-np.outer(1.0 + wc, log_n)).dot(coeffs)
    return out.reshape(w.shape)


def run_experiments_1_and_2(N_list, T_max=20.0, h=0.125, K_em=36):
    print("=" * 88)
    print("EXPERIMENTS 1 & 2 (SINGLE-PASS LOW-RAM): SHORT-LONG & VAUGHAN OPERATOR DECOMPOSITIONS")
    print("=" * 88)
    print(f"Grid: T_max={T_max}, h={h} ({2*(2*int(round(T_max/h))+1)} boundary nodes), alpha_N = 1/log N\n")

    thetas = [0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0]
    vaughan_configs = [
        ("Sharp (1/5, 1/5)", 0.20, 0.20, "sharp"),
        ("BV-Smooth (1/5, 1/5)", 0.20, 0.20, "bv"),
        ("BV-Smooth (1/4, 1/4)", 0.25, 0.25, "bv"),
        ("Sharp (1/3, 1/3)", 1.0 / 3.0, 1.0 / 3.0, "sharp"),
        ("BV-Smooth (1/3, 1/3)", 1.0 / 3.0, 1.0 / 3.0, "bv"),
    ]

    exp1_results = []
    exp2_results = []

    for N in N_list:
        t0 = time.time()
        logN = math.log(N)
        alpha = 1.0 / logN
        beta = 0.125 if alpha < 0.124 else 0.20  # Note: N=1000 has 1/log N = 0.1448 > 1/8
        grid = build_boundary_grid(alpha=alpha, beta=beta, T_max=T_max, h=h, gamma=1.0)
        s_all = grid["s_all"]
        scale_vec = grid["scale_vec"]
        dt_u = grid["dt_unique"]
        M_tot = len(s_all)

        L_mat, Lp_mat, G_mat, grp = eval_L_Lp_g_matrices(s_all, N, K_em=K_em)
        n_odd = G_mat.shape[0]
        phiN = 2 * n_odd
        SN = aud.singular_series(N)
        delta_N = math.sqrt(SN / N) * (logN ** 1.5)
        fac_P = math.sqrt(2.0 / phiN)
        s2 = 2.0 / phiN

        C_P = _chunked_gram(G_mat, G_mat, scale_vec, fac_P)
        C_P = 0.5 * (C_P + C_P.conj().T)
        C_D, C_K = build_D_and_K_ops(N, grid, K_em=K_em)
        C_T = 0.5 * ((C_P - C_D - C_K) + (C_P - C_D - C_K).conj().T)
        v_N = build_v_N(N, grid)

        st_T = op_stats(C_T)
        st_P = op_stats(C_P)
        st_D = op_stats(C_D)
        st_K = op_stats(C_K)
        st_DK = op_stats(C_D + C_K)

        # ---- PART 1: SHORT-LONG CUTOFF SPLIT ----
        lam_full = aud.von_mangoldt_array(N)
        print(f"=== N = {N} (phi={phiN}, S(N)={SN:.4f}, alpha={alpha:.5f}, beta={beta:.3f}, delta_N={delta_N:.5f}) ===")
        print(f"  Full: ||T||op={st_T['op']:.5f} (e_min={st_T['eig_min']:+.5f}, e_max={st_T['eig_max']:+.5f}), "
              f"||T||HS={st_T['hs']:.5f} | ||P||op={st_P['op']:.4f} (tr={st_P['tr']:.3f}), "
              f"||D||op={st_D['op']:.4f} (tr={st_D['tr']:.3f}), ||K||op={st_K['op']:.4f}, ||D+K||op={st_DK['op']:.4f}")
        print(f"  [Exp 1: Short-Long Split]")
        print(f"    {'split':>14} {'X':>7} {'||T_SS||op':>11} {'||T_SS||HS':>11} {'||T_cr||op':>11} {'||T_cr||HS':>11} "
              f"{'||T_LL||op':>11} {'||T_LL||HS':>11} {'||P_SS||op':>10} {'||P_LL||op':>10} {'tr(P_LL)':>10} {'||D>X||op':>10}")

        split_specs = []
        for th in thetas:
            if th < 1.0:
                split_specs.append((f"theta={th:.3f}", th, int(math.floor(N ** th)), "sharp"))
            else:
                split_specs.append(("X=N/2(sharp)", 1.0, N // 2, "sharp"))
                split_specs.append(("X=N/2(Selb)", 1.0, N // 2, "selberg"))
                split_specs.append(("theta=1(X=N)", 1.0, N, "sharp"))

        splits_out = []
        for name, th, X_val, mode in split_specs:
            if mode == "sharp":
                w_cut = np.ones(X_val + 1, dtype=np.float64)
                w_cut[0] = 0.0
            else:
                w_cut = barban_vehov_weight(X_val, math.sqrt(X_val), float(X_val))

            c_short = -lam_full[: X_val + 1] * w_cut
            G_S = eval_dirichlet_poly_matrix(c_short, s_all, N, grp)

            # Accumulate P_SS, P_SL, P_LL in chunks without allocating full G_L or U_S, U_L!
            C_PSS = np.zeros((M_tot, M_tot), dtype=np.complex128)
            C_PSL = np.zeros((M_tot, M_tot), dtype=np.complex128)
            C_PLL = np.zeros((M_tot, M_tot), dtype=np.complex128)
            for c0 in range(0, n_odd, 4096):
                c1 = min(n_odd, c0 + 4096)
                gs = G_S[c0:c1]
                gl = G_mat[c0:c1] - gs
                C_PSS += gs.T @ gs.conj()
                C_PSL += gs.T @ gl.conj()
                C_PLL += gl.T @ gl.conj()
            del G_S
            C_PSS = (scale_vec[:, None] * (s2 * C_PSS)) * scale_vec.conj()[None, :]
            C_PSL = (scale_vec[:, None] * (s2 * C_PSL)) * scale_vec.conj()[None, :]
            C_PLL = (scale_vec[:, None] * (s2 * C_PLL)) * scale_vec.conj()[None, :]
            C_cross = C_PSL + C_PSL.conj().T

            D_s_aa = eval_D_N_trunc(2.0 * alpha + 1j * dt_u, N, X_val, weights=w_cut if mode == "selberg" else None)
            D_s_ab = eval_D_N_trunc((alpha + beta) + 1j * dt_u, N, X_val, weights=w_cut if mode == "selberg" else None)
            D_s_bb = eval_D_N_trunc(2.0 * beta + 1j * dt_u, N, X_val, weights=w_cut if mode == "selberg" else None)
            C_D_short = toeplitz_block_to_op(D_s_aa, D_s_ab, D_s_bb, grid)
            C_D_long = C_D - C_D_short

            C_TSS = C_PSS - C_D_short
            C_TLL = C_PLL - C_D_long - C_K
            rec_err = float(np.max(np.abs((C_TSS + C_cross + C_TLL) - C_T)))
            assert rec_err < 1e-11, f"Reconstruction error {rec_err}"

            st_TSS = op_stats(C_TSS)
            st_Tcr = op_stats(C_cross)
            st_TLL = op_stats(C_TLL)
            st_PSS = op_stats(C_PSS)
            st_PLL = op_stats(C_PLL)
            st_DL = op_stats(C_D_long)
            st_PLL_m_DL = op_stats(C_PLL - C_D_long)

            extra_selb = {}
            if mode == "selberg":
                # Also compute cross-diagonal-corrected Selberg split:
                # D^{w(1-w)} sits in P_SL + P_LS with factor 2!
                w_rem = 1.0 - w_cut
                D_cr_aa = eval_D_N_cross_weight(2.0 * alpha + 1j * dt_u, N, X_val, w_cut, w_rem)
                D_cr_ab = eval_D_N_cross_weight((alpha + beta) + 1j * dt_u, N, X_val, w_cut, w_rem)
                D_cr_bb = eval_D_N_cross_weight(2.0 * beta + 1j * dt_u, N, X_val, w_cut, w_rem)
                C_D_cross = 2.0 * toeplitz_block_to_op(D_cr_aa, D_cr_ab, D_cr_bb, grid)
                extra_selb = {
                    "T_cross_diag_corr": op_stats(C_cross - C_D_cross),
                    "T_LL_diag_corr": op_stats(C_TLL + C_D_cross),
                    "D_cross_op": op_stats(C_D_cross)["op"],
                }

            print(f"    {name:>14} {X_val:>7d} {st_TSS['op']:>11.3e} {st_TSS['hs']:>11.3e} "
                  f"{st_Tcr['op']:>11.5f} {st_Tcr['hs']:>11.5f} {st_TLL['op']:>11.5f} {st_TLL['hs']:>11.5f} "
                  f"{st_PSS['op']:>10.4f} {st_PLL['op']:>10.4f} {st_PLL['tr']:>10.3f} {st_DL['op']:>10.4f}")
            if extra_selb:
                print(f"      -> Selberg diag-corrected: ||T_cr - 2D^{{w(1-w)}}||op={extra_selb['T_cross_diag_corr']['op']:.5f}, "
                      f"||T_LL + 2D^{{w(1-w)}}||op={extra_selb['T_LL_diag_corr']['op']:.5f} (||2D^{{w(1-w)}}||op={extra_selb['D_cross_op']:.4f})")

            splits_out.append({
                "name": name, "theta": th, "X": X_val, "mode": mode,
                "T_SS": st_TSS, "T_cross": st_Tcr, "T_LL": st_TLL,
                "P_SS": st_PSS, "P_LL": st_PLL, "D_long": st_DL,
                "P_LL_minus_D_long": st_PLL_m_DL,
                "extra_selberg": extra_selb,
                "recon_err": rec_err,
            })

        exp1_results.append({
            "N": N, "phi_N": phiN, "S_N": SN, "alpha": alpha, "beta": beta, "delta_N": delta_N,
            "T": st_T, "P": st_P, "D": st_D, "K": st_K, "D_plus_K": st_DK,
            "splits": splits_out,
        })

        # ---- PART 2: FULL 3x3 VAUGHAN DECOMPOSITION (CHUNKED LOW-RAM) ----
        print(f"  [Exp 2: Full 3x3 Vaughan Decomposition] (c_phi*S(N)={aud.C_PHI*SN:.5f})")
        N_cfg_results = []
        for label, th_U, th_V, sm in vaughan_configs:
            U = max(2, int(round(N ** th_U)))
            V = max(2, int(round(N ** th_V)))
            lam_U = aud.von_mangoldt_array(U)
            mu_V = mobius_array(V)
            if sm == "sharp":
                w_U = np.ones(U + 1, dtype=np.float64)
                w_V = np.ones(V + 1, dtype=np.float64)
            else:
                w_U = barban_vehov_weight(U, max(1.0, U ** 0.5), float(U))
                w_V = barban_vehov_weight(V, max(1.0, V ** 0.5), float(V))
            a_c = lam_U * w_U
            m_c = mu_V * w_V

            A_mat = eval_dirichlet_poly_matrix(a_c, s_all, N, grp)
            M_mat = eval_dirichlet_poly_matrix(m_c, s_all, N, grp)

            P_AA = np.zeros((M_tot, M_tot), dtype=np.complex128)
            P_BB = np.zeros((M_tot, M_tot), dtype=np.complex128)
            P_CC = np.zeros((M_tot, M_tot), dtype=np.complex128)
            P_AB = np.zeros((M_tot, M_tot), dtype=np.complex128)
            P_AC = np.zeros((M_tot, M_tot), dtype=np.complex128)
            P_BC = np.zeros((M_tot, M_tot), dtype=np.complex128)
            max_id_err = 0.0

            for c0 in range(0, n_odd, 4096):
                c1 = min(n_odd, c0 + 4096)
                Ac = A_mat[c0:c1]
                Mc = M_mat[c0:c1]
                Lc = L_mat[c0:c1]
                Lpc = Lp_mat[c0:c1]
                Gc = G_mat[c0:c1]
                Bc = -Lpc * Mc - Ac * Mc * Lc
                Cc = (-Gc - Ac) * (1.0 - Lc * Mc)
                err_c = float(np.max(np.abs((Ac + Bc + Cc) + Gc)))
                if err_c > max_id_err:
                    max_id_err = err_c
                P_AA += Ac.T @ Ac.conj()
                P_BB += Bc.T @ Bc.conj()
                P_CC += Cc.T @ Cc.conj()
                P_AB += Ac.T @ Bc.conj()
                P_AC += Ac.T @ Cc.conj()
                P_BC += Bc.T @ Cc.conj()
            del A_mat, M_mat
            assert max_id_err < 1e-11, f"Vaughan identity failed: {max_id_err}"

            def _scale(X):
                return (scale_vec[:, None] * (s2 * X)) * scale_vec.conj()[None, :]

            P_AA = _scale(P_AA)
            P_BB = _scale(P_BB)
            P_CC = _scale(P_CC)
            P_AB = _scale(P_AB)
            P_AC = _scale(P_AC)
            P_BC = _scale(P_BC)
            P_AB_sym = P_AB + P_AB.conj().T
            P_AC_sym = P_AC + P_AC.conj().T
            P_BC_sym = P_BC + P_BC.conj().T

            D_aa_dict = eval_vaughan_diagonals(2.0 * alpha + 1j * dt_u, N, a_c, m_c, K_em=K_em)
            D_ab_dict = eval_vaughan_diagonals((alpha + beta) + 1j * dt_u, N, a_c, m_c, K_em=K_em)
            D_bb_dict = eval_vaughan_diagonals(2.0 * beta + 1j * dt_u, N, a_c, m_c, K_em=K_em)

            D_ops = {}
            for k in ("AA", "BB", "CC", "AB", "AC", "BC"):
                D_ops[k] = toeplitz_block_to_op(D_aa_dict[k], D_ab_dict[k], D_bb_dict[k], grid)

            T_AA = P_AA - D_ops["AA"]
            T_BB_noK = P_BB - D_ops["BB"]
            T_BB_withK = P_BB - D_ops["BB"] - C_K
            T_CC = P_CC - D_ops["CC"]
            T_AB = P_AB_sym - 2.0 * D_ops["AB"]
            T_AC = P_AC_sym - 2.0 * D_ops["AC"]
            T_BC = P_BC_sym - 2.0 * D_ops["BC"]

            rec_err = float(np.max(np.abs((T_AA + T_BB_withK + T_CC + T_AB + T_AC + T_BC) - C_T)))
            assert rec_err < 1e-9, f"Vaughan operator reconstruction error {rec_err}"

            def qf(M_op):
                return float(np.vdot(v_N, M_op @ v_N).real)

            quad_G = {
                "G_AA": qf(D_ops["AA"] - P_AA),
                "G_BB": qf(D_ops["BB"] - P_BB),
                "G_CC": qf(D_ops["CC"] - P_CC),
                "G_AB": qf(2.0 * D_ops["AB"] - P_AB_sym),
                "G_AC": qf(2.0 * D_ops["AC"] - P_AC_sym),
                "G_BC": qf(2.0 * D_ops["BC"] - P_BC_sym),
                "G_total": qf(C_D - C_P),
                "K_quad": qf(C_K),
                "P_BB_q": qf(P_BB),
                "D_BB_q": qf(D_ops["BB"]),
                "P_CC_q": qf(P_CC),
                "D_CC_q": qf(D_ops["CC"]),
            }

            blk = {
                "label": label, "U": U, "V": V, "smooth": sm, "recon_err": rec_err,
                "P_AA": op_stats(P_AA), "P_BB": op_stats(P_BB), "P_CC": op_stats(P_CC),
                "P_AB": op_stats(P_AB_sym), "P_AC": op_stats(P_AC_sym), "P_BC": op_stats(P_BC_sym),
                "D_BB": op_stats(D_ops["BB"]), "D_CC": op_stats(D_ops["CC"]), "D_BC": op_stats(2.0 * D_ops["BC"]),
                "T_AA": op_stats(T_AA),
                "T_BB_noK": op_stats(T_BB_noK),
                "T_BB_withK": op_stats(T_BB_withK),
                "T_CC": op_stats(T_CC),
                "T_AB": op_stats(T_AB),
                "T_AC": op_stats(T_AC),
                "T_BC": op_stats(T_BC),
                "quad_G": quad_G,
            }
            N_cfg_results.append(blk)

            print(f"    [{label:>20}] U={U:3d}, V={V:3d}: "
                  f"tr(P_BB)={blk['P_BB']['tr']:7.2f}, tr(P_CC)={blk['P_CC']['tr']:7.2f} | "
                  f"||P_BB||op={blk['P_BB']['op']:6.3f}, ||P_CC||op={blk['P_CC']['op']:6.3f}")
            print(f"        Res: ||T_AA||={blk['T_AA']['op']:.1e}, ||T_BB(noK)||={blk['T_BB_noK']['op']:6.3f}, "
                  f"||T_BB(-K)||={blk['T_BB_withK']['op']:6.3f}, ||T_CC||={blk['T_CC']['op']:6.3f} "
                  f"(HS={blk['T_CC']['hs']:6.3f}), ||T_BC||={blk['T_BC']['op']:6.3f}")
            print(f"        Goldbach <D-P,v,v>: G_BB={quad_G['G_BB']:+.5f}, G_BC={quad_G['G_BC']:+.5f}, "
                  f"G_CC={quad_G['G_CC']:+.5f}, sum={quad_G['G_total']:+.5f}")

        exp2_results.append({
            "N": N, "phi_N": phiN, "S_N": SN, "logN": logN, "alpha": alpha, "beta": beta,
            "K_op": st_K["op"], "K_hs": st_K["hs"],
            "T_op": st_T["op"], "T_hs": st_T["hs"],
            "P_tr": st_P["tr"], "P_op": st_P["op"],
            "configs": N_cfg_results,
        })

        del L_mat, Lp_mat, G_mat
        gc.collect()
        print(f"  (completed N={N} Exp 1+2 in {time.time() - t0:.1f}s)\n")

    return exp1_results, exp2_results


# ---------------------------------------------------------------------------
# 8. Experiment 3: Weight-Vector / Cone / Sturm-Liouville & Gamma -> 1/2^+ Audit
# ---------------------------------------------------------------------------

def run_experiment3_weight_and_gamma(K_em=36):
    print("=" * 88)
    print("EXPERIMENT 3: WEIGHT-VECTOR / STURM-LIOUVILLE CONE & DENOMINATOR (1+s)^{-gamma} AUDIT")
    print("=" * 88)

    # 3A. Exact 1D Sturm-Liouville optimization of Q_inf(phi) / c_phi over symmetric H_0^1(0, 1)
    # Recall: Q_inf(phi) / c_phi = (e^2 / (2*pi)) * [3/4 + (int_0^1 u^2 (phi')^2 du) / (int_0^1 phi^2 du)].
    # For symmetric phi(u) = phi(1-u), int_0^1 u^2 (phi')^2 du = int_0^1 a(u) (phi')^2 du
    # where a(u) = (u^2 + (1-u)^2) / 2 = u^2 - u + 1/2 >= 1/4!
    # Minimize Rayleigh quotient on [0, 1] with Dirichlet BC phi(0) = phi(1) = 0, symmetric about 1/2
    # => equivalently on [0, 1/2] with phi(0) = 0, phi'(1/2) = 0!
    from scipy.linalg import eigh
    # Compute lowest eigenvalue via P1 finite elements on [0, 1/2] with M_sl = 500 (~1e-7 accurate!)
    M_sl = 500
    du_s = 0.5 / M_sl
    um = (np.arange(M_sl) + 0.5) * du_s
    am = 0.5 * (um ** 2 + (1.0 - um) ** 2)
    K_mat = np.zeros((M_sl, M_sl))
    M_mat = np.zeros((M_sl, M_sl))
    for e in range(M_sl):
        ke = am[e] / du_s
        K_mat[e, e] += ke
        M_mat[e, e] += du_s / 3.0
        if e > 0:
            K_mat[e - 1, e - 1] += ke
            K_mat[e - 1, e] -= ke
            K_mat[e, e - 1] -= ke
            M_mat[e - 1, e - 1] += du_s / 3.0
            M_mat[e - 1, e] += du_s / 6.0
            M_mat[e, e - 1] += du_s / 6.0
    evals_sl, evecs_sl = eigh(K_mat, M_mat)
    lam_sym_opt = float(evals_sl[0])
    pref = math.e ** 2 / (2.0 * math.pi)
    Q_over_c_sym_opt = pref * (0.75 + lam_sym_opt)
    Q_over_c_hardy_lb = pref * 1.0  # absolute universal Hardy lower bound e^2 / (2*pi)

    # Also compare standard explicit weights on (0, 1):
    gl_x, gl_w = np.polynomial.legendre.leggauss(400)
    u_01 = 0.5 * (gl_x + 1.0)
    w_01 = 0.5 * gl_w

    def eval_weight_ratio(name, fn, dfn):
        f = fn(u_01)
        df = dfn(u_01)
        c_p = float(np.sum(w_01 * f * f))
        # Direct Q_inf = (e^2/(2*pi)) * int (0.5*f - u*df)^2 du
        V_sq = (0.5 * f - u_01 * df) ** 2
        Q_p = pref * float(np.sum(w_01 * V_sq))
        # Check Sturm-Liouville identity!
        Q_sl = pref * float(np.sum(w_01 * (0.75 * f * f + (u_01 * df) ** 2)))
        return {"name": name, "c_phi": c_p, "Q_inf": Q_p, "Q_over_c": Q_p / c_p, "sl_check_err": abs(Q_p - Q_sl)}

    # Full-interval C_c^infty bump on (0, 1): exp(-x^2/(1-x^2)) with x = 2*(u - 0.5)
    def bump01(u):
        x = 2.0 * (u - 0.5)
        m = np.abs(x) < 1.0
        out = np.zeros_like(u)
        xm = x[m]
        out[m] = np.exp(-xm * xm / (1.0 - xm * xm))
        return out

    def bump01_p(u):
        x = 2.0 * (u - 0.5)
        m = np.abs(x) < 1.0
        out = np.zeros_like(u)
        xm = x[m]
        out[m] = np.exp(-xm * xm / (1.0 - xm * xm)) * (-4.0 * xm / ((1.0 - xm * xm) ** 2))
        return out

    weights_table = [
        {"name": "Track A C_c^infty [1/3,2/3]", "c_phi": aud.C_PHI, "Q_inf": aud.Q_INF,
         "Q_over_c": aud.Q_INF / aud.C_PHI, "sl_check_err": 0.0},
        eval_weight_ratio("C_c^infty bump [0, 1]", bump01, bump01_p),
        eval_weight_ratio("sin^2(pi*u) on [0, 1]",
                          lambda u: np.sin(math.pi * u) ** 2,
                          lambda u: 2.0 * math.pi * np.sin(math.pi * u) * np.cos(math.pi * u)),
        eval_weight_ratio("sin(pi*u) on [0, 1]",
                          lambda u: np.sin(math.pi * u),
                          lambda u: math.pi * np.cos(math.pi * u)),
        eval_weight_ratio("u*(1-u) on [0, 1]",
                          lambda u: u * (1.0 - u),
                          lambda u: 1.0 - 2.0 * u),
        eval_weight_ratio("(u*(1-u))^0.6 on [0, 1]",
                          lambda u: (u * (1.0 - u)) ** 0.6,
                          lambda u: 0.6 * ((u * (1.0 - u)) ** (-0.4)) * (1.0 - 2.0 * u)),
        {"name": "Sturm-Liouville Optimal sym H_0^1(0,1)", "c_phi": 1.0, "Q_inf": Q_over_c_sym_opt,
         "Q_over_c": Q_over_c_sym_opt, "sl_check_err": 0.0},
        {"name": "Universal Hardy Lower Bound e^2/(2*pi)", "c_phi": 1.0, "Q_inf": Q_over_c_hardy_lb,
         "Q_over_c": Q_over_c_hardy_lb, "sl_check_err": 0.0},
    ]

    print("3A. Exact Sturm-Liouville Optimization of Q_inf(phi) / c_phi (at alpha = 1/log N, gamma = 1):")
    print(f"    Optimal symmetric eigenvalue lam_sym = {lam_sym_opt:.8f}")
    print(f"    {'Weight':>40} {'c_phi':>10} {'Q_inf':>10} {'Q_inf/c_phi':>12} {'gain vs [1/3,2/3]':>18}")
    for row in weights_table:
        gain = (aud.Q_INF / aud.C_PHI) / row["Q_over_c"]
        print(f"    {row['name']:>40} {row['c_phi']:>10.6f} {row['Q_inf']:>10.6f} {row['Q_over_c']:>12.5f} {gain:>17.2f}x")
    print()

    # 3B. Hardy strip denominator (1 + s)^{-gamma} sweep as gamma -> 1/2^+ (and > 1)
    # Test at N = 4096, 30030, 32768 (using T_max = 24, h = 0.125 so slow decay at gamma=0.55 is captured!)
    gammas = [0.52, 0.55, 0.60, 0.70, 0.80, 0.90, 1.00, 1.25, 1.50, 2.00]
    gamma_results = []
    for N in [4096, 30030, 32768]:
        t0 = time.time()
        logN = math.log(N)
        alpha = 1.0 / logN
        beta = 0.125
        T_max = 24.0
        h = 0.125
        # Precompute raw unscaled matrices G_mat, D_raw, K_raw once per N!
        grid0 = build_boundary_grid(alpha=alpha, beta=beta, T_max=T_max, h=h, gamma=1.0)
        s_all = grid0["s_all"]
        dt_u = grid0["dt_unique"]
        diff_idx = grid0["diff_idx"]
        sqrt_w = grid0["sqrt_w"]

        G_mat = aud.eval_g_chi_matrix(s_all, N, K_em=K_em)
        phiN = 2 * G_mat.shape[0]
        SN = aud.singular_series(N)

        # Raw kernels without (1+s)^{-gamma}, computed in chunks to keep RAM tiny
        M_tot = len(s_all)
        P_raw = np.zeros((M_tot, M_tot), dtype=np.complex128)
        for c0 in range(0, G_mat.shape[0], 4096):
            c1 = min(G_mat.shape[0], c0 + 4096)
            gc_b = G_mat[c0:c1]
            P_raw += gc_b.T @ gc_b.conj()
        P_raw *= (2.0 / phiN)
        del G_mat
        gc.collect()
        D_aa = aud.eval_D_N(2.0 * alpha + 1j * dt_u, N, K_em=K_em)
        D_ab = aud.eval_D_N((alpha + beta) + 1j * dt_u, N, K_em=K_em)
        D_bb = aud.eval_D_N(2.0 * beta + 1j * dt_u, N, K_em=K_em)
        D_raw = np.block([[D_aa[diff_idx], D_ab[diff_idx]], [D_ab[diff_idx].conj().T, D_bb[diff_idx]]])
        X1_all = aud.eval_X1(s_all)
        def _Kb(rw):
            wu = rw + 1j * dt_u
            fu = SN * np.exp(wu * math.log(math.pi / N)) * aud.eval_euler_P_N(wu, N, K_em=K_em) * aud.riemann_zeta_reflection(1.0 - wu, K=K_em)
            return fu[diff_idx]
        K_raw = np.block([[_Kb(2.0 * alpha), _Kb(alpha + beta)], [_Kb(alpha + beta).conj().T, _Kb(2.0 * beta)]]) * (X1_all[:, None] * X1_all.conj()[None, :])
        E_raw = P_raw - D_raw - K_raw

        # Exact arithmetic r(N) for verifying <T_{N,gamma} v_{N,gamma}, v_{N,gamma}> == r(N)!
        lam = aud.von_mangoldt_array(N)
        ns = np.arange(max(1, N // 3), min(N - 1, (2 * N) // 3 + 1) + 1)
        ns = ns[np.gcd(ns, N) == 1]
        ms = N - ns
        G_ex = float(np.sum(lam[ns] * lam[ms] * aud.phi_weight(ns / N) * aud.phi_weight(ms / N)) / N)
        r_ex = aud.C_PHI * SN - G_ex

        print(f"3B. Denominator (1+s)^(-gamma) Sweep at N = {N} (S(N)={SN:.4f}, c_phi*S(N)={aud.C_PHI*SN:.5f}, r_exact={r_ex:+.5f}):")
        print(f"    {'gamma':>6} {'Q_N(g)':>9} {'||T||op':>9} {'||T||HS':>9} {'tr(P)':>10} {'||D||op':>9} "
              f"{'Q*||T||/main':>13} {'Q*tr(P)/main':>13} {'r_quad':>10} {'|r_err|':>9}")

        N_g_rows = []
        for g in gammas:
            grid_g = build_boundary_grid(alpha=alpha, beta=beta, T_max=T_max, h=h, gamma=g)
            sv = grid_g["scale_vec"]
            C_T = (sv[:, None] * E_raw) * sv.conj()[None, :]
            C_P = (sv[:, None] * P_raw) * sv.conj()[None, :]
            C_D = (sv[:, None] * D_raw) * sv.conj()[None, :]
            C_K = (sv[:, None] * K_raw) * sv.conj()[None, :]
            st_T = op_stats(C_T)
            st_P = op_stats(C_P)
            st_D = op_stats(C_D)
            st_K = op_stats(C_K)

            v_g, Q_g = build_v_N_gamma(N, grid_g, gamma=g)
            r_quad = float(np.vdot(v_g, C_T @ v_g).real)
            main_val = aud.C_PHI * SN
            ratio_op = Q_g * st_T["op"] / main_val
            ratio_grh = Q_g * st_P["tr"] / main_val
            print(f"    {g:>6.2f} {Q_g:>9.4f} {st_T['op']:>9.5f} {st_T['hs']:>9.5f} {st_P['tr']:>10.3f} {st_D['op']:>9.4f} "
                  f"{ratio_op:>13.4f} {ratio_grh:>13.2f} {r_quad:>+10.5f} {abs(r_quad - r_ex):>9.2e}")
            N_g_rows.append({
                "gamma": g, "Q_N": Q_g, "op_T": st_T["op"], "hs_T": st_T["hs"],
                "tr_P": st_P["tr"], "op_P": st_P["op"], "op_D": st_D["op"], "op_K": st_K["op"],
                "Q_opT_over_main": ratio_op, "Q_trP_over_main": ratio_grh,
                "r_quad": r_quad, "r_exact": r_ex, "r_err": abs(r_quad - r_ex),
            })
        print(f"    (completed N={N} in {time.time() - t0:.1f}s)\n")
        gamma_results.append({"N": N, "S_N": SN, "r_exact": r_ex, "rows": N_g_rows})
        del P_raw, D_raw, K_raw, E_raw
        gc.collect()

    # 3C. Exact infinite-line (T_max = infty) analysis of Q_inf(gamma) * I(gamma) / c_phi
    #     where I(gamma) = int_{-infty}^{infty} (1 + t^2)^{-gamma} dt = sqrt(pi) Gamma(gamma - 1/2) / Gamma(gamma).
    #     Diagnoses the finite-T=24 truncation bias as gamma -> 1/2^+ and locates the exact optimum gamma*!
    N_fft = 8192
    L_x = 24.0
    dx = L_x / N_fft
    xs = -20.0 + np.arange(N_fft) * dx
    us = np.exp(xs)
    freqs = np.fft.rfftfreq(N_fft, d=dx)
    omegas = 2.0 * math.pi * freqs
    # Weight 1: Track A bump on [1/3, 2/3]; Weight 2: sin(pi*u) on [0, 1]
    F_bump = aud.Phi_weight(us)
    F_sin = np.where((us > 0.0) & (us < 1.0), np.sqrt(np.maximum(us, 0.0)) * np.sin(math.pi * us), 0.0)
    Fh_bump = np.fft.rfft(F_bump) * dx
    Fh_sin = np.fft.rfft(F_sin) * dx
    # Parseval for rfft on grid spacing dx: int |F(x)|^2 dx = (1/(L_x)) * [|Fh[0]|^2 + 2 sum_{k=1}^{N/2-1} |Fh[k]|^2 + |Fh[N/2]|^2]
    # Note: d_omega = 2*pi / L_x, so (1/(2*pi)) * int_R (...) domega = (1/L_x) * sum_k mult_k * (...)
    r_mult = np.full(len(omegas), 2.0)
    r_mult[0] = 1.0
    r_mult[-1] = 1.0
    gammas_inf = [0.51, 0.52, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.90, 1.00, 1.25, 1.50, 2.00]
    inf_gamma_rows = []
    # Also compute finite T=24 integral I_{24}(gamma) = int_{-24}^{24} (1+t^2)^{-gamma} dt via Gauss-Legendre
    gx_t, gw_t = np.polynomial.legendre.leggauss(200)
    t_24 = 24.0 * gx_t
    w_24 = 24.0 * gw_t
    print("3C. Exact Infinite-Line (T=infty) Optimization of Q_inf(gamma) * I(gamma) / (pi * c_phi):")
    print(f"    {'gamma':>6} {'I(g)':>9} {'I_24/I(g)':>10} {'Q_bump(g)':>10} {'Q_b*I/(pi*c)':>13} "
          f"{'Q_sin(g)':>10} {'Q_s*I/(pi*c)':>13}")
    for g in gammas_inf:
        I_inf = float(math.sqrt(math.pi) * special.gamma(g - 0.5) / special.gamma(g))
        I_24 = float(np.sum(w_24 * ((1.0 + t_24 * t_24) ** (-g))))
        fac_w = (1.0 + omegas * omegas) ** g
        Qb = (math.e ** 2 / (2.0 * math.pi)) * float(np.sum(r_mult * fac_w * (np.abs(Fh_bump) ** 2)) / L_x)
        Qs = (math.e ** 2 / (2.0 * math.pi)) * float(np.sum(r_mult * fac_w * (np.abs(Fh_sin) ** 2)) / L_x)
        prod_b = Qb * I_inf / (math.pi * aud.C_PHI)
        prod_s = Qs * I_inf / (math.pi * 0.5)
        print(f"    {g:>6.2f} {I_inf:>9.4f} {I_24/I_inf:>10.4f} {Qb:>10.4f} {prod_b:>13.4f} {Qs:>10.4f} {prod_s:>13.4f}")
        inf_gamma_rows.append({
            "gamma": g, "I_inf": I_inf, "I_24_over_I_inf": I_24 / I_inf,
            "Q_inf_bump": Qb, "prod_bump_over_pi_c": prod_b,
            "Q_inf_sin": Qs, "prod_sin_over_pi_c": prod_s,
        })
    print()

    return {
        "weights": weights_table,
        "lam_sym_opt": lam_sym_opt,
        "gamma_sweep": gamma_results,
        "gamma_infinite_line": inf_gamma_rows,
    }


# ---------------------------------------------------------------------------
# 9. Experiment 4: Exact Scaling Fits & Constant Audit for Provable GRH Bounds
# ---------------------------------------------------------------------------

def summarize_scaling_and_bounds(exp1_res, exp2_res):
    print("=" * 88)
    print("EXPERIMENT 4: SCALING EXPONENTS & RIGOROUS GRH BOUND AUDIT SUMMARY")
    print("=" * 88)

    # 4A. Check our new unconditional component bounds: ||D_N||_op / log N, ||K_N||_op / log N,
    #     ||D_N||_HS / (log N)^1.5, ||K_N||_HS / (log N)^1.5, and negative spectrum |eig_min(T_N)| / log N!
    print("4A. New Rigorous Bounds Audit (||D||op, ||K||op, -eig_min(T) vs log N; ||D||HS, ||K||HS vs (log N)^{3/2}):")
    print(f"    {'N':>6} {'logN':>7} {'||D||op/L':>10} {'||K||op/L':>10} {'||D+K||op/L':>12} "
          f"{'||D||HS/L^1.5':>14} {'||K||HS/L^1.5':>14} {'tr(P)/L^2':>10} {'tr(P_LL,N/2)/L^2':>17} {'ratio LL/P':>11}")
    for r in exp1_res:
        N = r["N"]
        L = math.log(N)
        # Find X=N/2(sharp) and X=N/2(Selb)
        sp_half = [s for s in r["splits"] if s["name"] == "X=N/2(sharp)"][0]
        sp_selb = [s for s in r["splits"] if s["name"] == "X=N/2(Selb)"][0]
        print(f"    {N:>6d} {L:>7.4f} {r['D']['op']/L:>10.4f} {r['K']['op']/L:>10.4f} {r['D_plus_K']['op']/L:>12.4f} "
              f"{r['D']['hs']/(L**1.5):>14.4f} {r['K']['hs']/(L**1.5):>14.4f} {r['P']['tr']/(L*L):>10.4f} "
              f"{sp_half['P_LL']['tr']/(L*L):>17.4f} {sp_half['P_LL']['tr']/r['P']['tr']:>11.4f}")

    # 4B. Scaling of Type II x Type II block P_N^{CC} and T_N^{CC} = P_N^{CC} - D_N^{CC} across N!
    print("\n4B. Type II x Type II Block Scaling (BV-Smooth (1/5, 1/5) & BV-Smooth (1/3, 1/3) vs Sharp):")
    for cfg_label in ["Sharp (1/5, 1/5)", "BV-Smooth (1/5, 1/5)", "BV-Smooth (1/3, 1/3)", "Sharp (1/3, 1/3)"]:
        print(f"    Config: {cfg_label}")
        print(f"      {'N':>6} {'phi':>6} {'logN':>6} {'tr(P_CC)/L^2':>13} {'tr(P_CC)/L^3':>13} "
              f"{'||P_CC||op/L':>13} {'||T_CC||op':>11} {'||T_CC||HS':>11} {'||T_CC||op*sqrt(phi)/L^1.5':>26}")
        for r in exp2_res:
            N = r["N"]
            phi = r["phi_N"]
            L = r["logN"]
            blk = [c for c in r["configs"] if c["label"] == cfg_label][0]
            print(f"      {N:>6d} {phi:>6d} {L:>6.3f} {blk['P_CC']['tr']/(L*L):>13.4f} {blk['P_CC']['tr']/(L**3):>13.5f} "
                  f"{blk['P_CC']['op']/L:>13.4f} {blk['T_CC']['op']:>11.5f} {blk['T_CC']['hs']:>11.5f} "
                  f"{blk['T_CC']['op']*math.sqrt(phi)/(L**1.5):>26.4f}")
    print()


def main():
    t_all = time.time()
    run_unit_tests()

    N_list = [1000, 4096, 16384, 30030, 32768, 65536]
    exp1_res, exp2_res = run_experiments_1_and_2(N_list, T_max=20.0, h=0.125, K_em=36)
    exp3_res = run_experiment3_weight_and_gamma(K_em=36)
    summarize_scaling_and_bounds(exp1_res, exp2_res)

    out_path = "/home/antigravity/goldbach-research/compute/cand2_vaughan_operator_results.json"
    with open(out_path, "w") as f:
        json.dump({
            "N_list": N_list,
            "exp1_short_long": exp1_res,
            "exp2_vaughan": exp2_res,
            "exp3_weight_gamma": exp3_res,
            "total_elapsed_sec": time.time() - t_all,
        }, f, indent=2)
    print(f"Saved complete results to {out_path} (total runtime: {time.time() - t_all:.1f}s)")


if __name__ == "__main__":
    main()
