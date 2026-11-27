#!/usr/bin/env python3
"""
grh_frontier_diagnostics.py

Supplementary rigorous computations for Track B (Post-GRH Analytic Number Theory
& Circle Method Barrier Analysis):

  1. Singular-series tail vs pure minor-arc noise in R_minor(N) for N ~ 10^5
     (including the exact Q=30 transition at N = 100,000 and Q=21 at N = 99,990).
  2. Unified Fejer-kernel minor-arc barrier int_{m(Q)} |S(a)|^2 K_H(a) da
     across Q = N^theta and H = 1..100 at N = 100,000, verifying the law
     ~ N * log(N / max(Q, H)).
  3. Multiplicative (Dirichlet-character) dual of the circle-method L^2 barrier
     for N = 2p (p up to 50,021, N up to 100,042) via primitive-root FFT:
       R(2p) = (1/(p-1)) [ |psi(2p, chi_0)|^2
                         + sum_{chi != chi_0 even} |psi(2p, chi)|^2
                         - sum_{chi odd} |psi(2p, chi)|^2 ] + O(log^2 p).
     Demonstrates exact ~1/log(N) cancellation between two positive sums of
     size ~(1/2) N log N, with the O(N) asymmetry encoding 2*C_2 - 2.
  4. High-N (up to X = 1,000,000) global Goldbach fluctuation variance for
     Lambda * Lambda and unweighted primes vs Cramer Bernoulli benchmark.
"""

import json
import math
import time
from pathlib import Path
import numpy as np

from circle_method_barrier import (
    compute_von_mangoldt,
    twin_prime_constant,
    singular_series_single,
    singular_series_array,
    build_major_arc_mask,
    exact_goldbach_fft,
)


def ramanujan_sum(q: int, n: int) -> int:
    """Exact Ramanujan sum c_q(n) = mu(q/g) * phi(q) / phi(q/g) where g = gcd(q, n)."""
    g = math.gcd(q, n)
    m = q // g
    # Compute mu(m) and phi(q) / phi(m)
    # Factor m to get mu(m)
    mu_m = 1
    tmp = m
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            tmp //= d
            if tmp % d == 0:
                return 0
            mu_m = -mu_m
        d += 1
    if tmp > 1:
        mu_m = -mu_m

    # Compute phi(q) and phi(m)
    def phi(x: int) -> int:
        res = x
        t = x
        p = 2
        while p * p <= t:
            if t % p == 0:
                while t % p == 0:
                    t //= p
                res = res // p * (p - 1)
            p += 1
        if t > 1:
            res = res // t * (t - 1)
        return res

    return mu_m * (phi(q) // phi(m))


def truncated_singular_series(n: int, Q: int) -> float:
    """Compute sum_{1 <= q <= Q} (mu(q)^2 / phi(q)^2) * c_q(n)."""
    total = 0.0
    for q in range(1, Q + 1):
        # Check squarefree & compute phi(q)
        tmp = q
        phi_q = q
        sqfree = True
        d = 2
        while d * d <= tmp:
            if tmp % d == 0:
                tmp //= d
                if tmp % d == 0:
                    sqfree = False
                    break
                phi_q = phi_q // d * (d - 1)
            d += 1
        if not sqfree:
            continue
        if tmp > 1:
            phi_q = phi_q // tmp * (tmp - 1)
        cq = ramanujan_sum(q, n)
        total += cq / (phi_q * phi_q)
    return total


def primitive_root_prime(p: int) -> int:
    """Find smallest primitive root modulo an odd prime p."""
    phi = p - 1
    factors = []
    tmp = phi
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            factors.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        factors.append(tmp)
    for g in range(2, p):
        if all(pow(g, phi // f, p) != 1 for f in factors):
            return g
    raise RuntimeError(f"No primitive root found for p={p}")


def dirichlet_dual_decomposition(p: int, lam: np.ndarray, c2: float) -> dict:
    """
    Exact Dirichlet-character decomposition of R(2p) modulo N = 2p for odd prime p.

    For 1 <= m, n < 2p with gcd(mn, 2p) = 1:
      m + n = 2p  <=>  n = -m (mod 2p)  <=>  n = -m (mod p) (since both odd).
    Using primitive root g mod p, let a[k] = sum_{m < 2p, gcd(m,2p)=1, m = g^k (mod p)} Lambda(m).
    Then DFT(a)[j] = psi(2p, chi_j) for j = 0, ..., p-2, with chi_j(-1) = (-1)^j.
    """
    N = 2 * p
    g = primitive_root_prime(p)
    # Build discrete log table mod p
    dlog = np.full(p, -1, dtype=np.int64)
    val = 1
    for k in range(p - 1):
        dlog[val] = k
        val = (val * g) % p

    a = np.zeros(p - 1, dtype=np.float64)
    for m in range(1, N, 2):  # odd m < 2p
        if m == p:
            continue
        k = dlog[m % p]
        a[k] += lam[m]

    # Exact FFT over Z/(p-1)Z
    psi_chi = np.fft.fft(a)
    abs2 = psi_chi.real ** 2 + psi_chi.imag ** 2

    phi_N = p - 1
    chi0_term = float(abs2[0] / phi_N)
    even_nonprinc = float(np.sum(abs2[2::2]) / phi_N)
    odd_sum = float(np.sum(abs2[1::2]) / phi_N)
    parseval_nonprinc = even_nonprinc + odd_sum

    # Reconstructed R_coprime(2p) = sum_{m+n=2p, gcd(mn,2p)=1} Lambda(m) Lambda(n)
    R_coprime_fft = chi0_term + even_nonprinc - odd_sum

    # Direct exact R(2p) and R_coprime(2p)
    R_exact = float(np.dot(lam[1:N], lam[N - 1 : 0 : -1]))
    # Boundary terms with gcd(mn, 2p) > 1:
    # m even => n even (only powers of 2: 2^a + 2^b = 2p, rare/small), or m=p, n=p (Lambda(p)^2)
    mask_cop = np.ones(N, dtype=bool)
    mask_cop[0] = False
    mask_cop[2::2] = False
    mask_cop[p] = False
    lam_cop = np.where(mask_cop, lam[:N], 0.0)
    R_coprime_direct = float(np.dot(lam_cop[1:N], lam_cop[N - 1 : 0 : -1]))

    S_N = singular_series_single(N, c2)
    HL = S_N * N
    diff_even_minus_odd = even_nonprinc - odd_sum
    expected_asymmetry = (S_N - 2.0 * (p / (p - 1.0))) * N  # S(2p)*2p - (2p)^2/(p-1)
    # Note: psi(2p, chi_0) = psi(2p) - Lambda(p) - sum_{2^k < 2p} log 2 ~ 2p
    max_nonprinc = float(math.sqrt(np.max(abs2[1:])))
    rms_nonprinc = float(math.sqrt(np.mean(abs2[1:])))

    return {
        "p": p,
        "N": N,
        "phi_N": phi_N,
        "S_N": S_N,
        "HL_main": HL,
        "R_exact": R_exact,
        "R_coprime_direct": R_coprime_direct,
        "R_coprime_fft": R_coprime_fft,
        "fft_err": abs(R_coprime_fft - R_coprime_direct),
        "chi0_term": chi0_term,
        "even_nonprinc_sum": even_nonprinc,
        "odd_sum": odd_sum,
        "even_over_NlogN": even_nonprinc / (N * math.log(N)),
        "odd_over_NlogN": odd_sum / (N * math.log(N)),
        "diff_even_minus_odd": diff_even_minus_odd,
        "diff_over_N": diff_even_minus_odd / N,
        "theoretical_2C2_minus_2": 2.0 * c2 - 2.0,
        "cancel_ratio": abs(diff_even_minus_odd) / parseval_nonprinc,
        "max_psi_nonprinc": max_nonprinc,
        "max_over_sqrtN_logN": max_nonprinc / (math.sqrt(N) * math.log(N)),
        "rms_over_sqrtN_sqrtlogN": rms_nonprinc / math.sqrt(N * math.log(N)),
    }


def main():
    t0 = time.time()
    print("=" * 90)
    print("TRACK B SUPPLEMENTARY DIAGNOSTICS: SINGULAR TAIL, FEJER-MINOR WALL & DIRICHLET DUAL")
    print("=" * 90)

    XMAX = 1000000
    lam, primes = compute_von_mangoldt(XMAX)
    c2 = twin_prime_constant(2000000)
    out = {"C2": c2}

    # -----------------------------------------------------------------------
    # 1. Singular-series tail vs pure minor-arc noise
    # -----------------------------------------------------------------------
    print("\n1. Singular-series tail vs genuine minor-arc noise at N ~ 100,000:")
    print(f"  {'N':>7} {'Q':>3} {'S(N)':>8} {'S_Q(N)':>8} {'Tail*N':>10} {'R_minor':>10} {'R_min-Tail*N':>13} {'R-HL':>10}")
    tail_rows = []
    # Check Exp 1 N's near 10^5 at Q=21, plus Exp 2 sweep at N=100,000
    cases = [
        (99990, 21),
        (99996, 21),
        (100000, 17),
        (100000, 21),
        (100000, 31),
        (100000, 56),
        (100000, 100),
        (100004, 21),
    ]
    for N, Q in cases:
        W = min(float(Q), 0.45 * N / Q)
        res = exact_goldbach_fft(lam, N, Q, W, min_oversample=16)
        S_N = singular_series_single(N, c2)
        S_Q = truncated_singular_series(N, Q)
        tail_N = (S_N - S_Q) * N
        pure_noise = res["R_minor"] - tail_N
        row = {
            "N": N,
            "Q": Q,
            "S_N": S_N,
            "S_Q": S_Q,
            "tail_times_N": tail_N,
            "R_major": res["R_major"],
            "R_minor": res["R_minor"],
            "pure_minor_noise": pure_noise,
            "R_minus_HL": res["R_total"] - S_N * N,
        }
        tail_rows.append(row)
        print(
            f"  {N:7d} {Q:3d} {S_N:8.5f} {S_Q:8.5f} {tail_N:10.1f} "
            f"{res['R_minor']:10.1f} {pure_noise:13.1f} {row['R_minus_HL']:10.1f}"
        )
    out["singular_tail_decomposition"] = tail_rows

    # -----------------------------------------------------------------------
    # 2. Unified Fejer-minor-arc barrier across Q and H at N = 100,000
    # -----------------------------------------------------------------------
    print("\n2. Unified Fejer-weighted minor-arc L^2 mass at N = 100,000 (normalized by N log N):")
    N_f = 100000
    M_f = 1 << 20
    arr = np.zeros(M_f, dtype=np.float64)
    arr[1 : N_f + 1] = lam[1 : N_f + 1]
    S_f = M_f * np.fft.ifft(arr)
    absS2_f = S_f.real ** 2 + S_f.imag ** 2

    arr_e1 = np.zeros(M_f, dtype=np.float64)
    arr_e1[1 : N_f + 1] = lam[1 : N_f + 1] - 1.0
    E1_f = M_f * np.fft.ifft(arr_e1)
    absE1_2 = E1_f.real ** 2 + E1_f.imag ** 2

    alphas = np.arange(M_f, dtype=np.float64) / M_f
    sin_a = np.sin(math.pi * alphas)
    NlN_f = N_f * math.log(N_f)

    q_list = [(0.25, 17), (0.35, 56), (0.45, 177)]
    minor_masks = {}
    for _, Q in q_list:
        W = min(float(Q), 0.45 * N_f / Q)
        mask, _, _ = build_major_arc_mask(M_f, N_f, Q, W)
        minor_masks[Q] = ~mask

    fejer_rows = []
    print(f"  {'H':>4} {'E1 (q=1)':>10} {'Q=17':>10} {'Q=56':>10} {'Q=177':>10} {'Main H/logN':>12}")
    for H in [1, 2, 5, 10, 12, 15, 20, 50, 100]:
        KH = np.empty(M_f, dtype=np.float64)
        KH[0] = float(H)
        KH[1:] = (1.0 / H) * (np.sin(math.pi * H * alphas[1:]) / sin_a[1:]) ** 2
        row = {
            "H": H,
            "main_over_NlogN": H / math.log(N_f),
            "E1_over_NlogN": float(np.sum(absE1_2 * KH) / M_f) / NlN_f,
        }
        for _, Q in q_list:
            mm = minor_masks[Q]
            row[f"Q{Q}_over_NlogN"] = float(np.sum(absS2_f[mm] * KH[mm]) / M_f) / NlN_f
        fejer_rows.append(row)
        print(
            f"  {H:4d} {row['E1_over_NlogN']:10.4f} {row['Q17_over_NlogN']:10.4f} "
            f"{row['Q56_over_NlogN']:10.4f} {row['Q177_over_NlogN']:10.4f} {row['main_over_NlogN']:12.4f}"
        )
    out["fejer_minor_arc_unified"] = fejer_rows

    # -----------------------------------------------------------------------
    # 3. Multiplicative (Dirichlet-character) dual of the L^2 barrier
    # -----------------------------------------------------------------------
    print("\n3. Multiplicative (Dirichlet-character) dual for N = 2p (theoretical 2*C_2 - 2 = "
          f"{2*c2 - 2:.5f}):")
    print(
        f"  {'p':>6} {'N=2p':>7} {'chi0/N':>7} {'Even/NlN':>9} {'Odd/NlN':>9} "
        f"{'(E-O)/N':>9} {'cancel':>9} {'max/(sN*lN)':>12} {'fft_err':>9}"
    )
    dir_rows = []
    for p in [503, 1009, 2503, 5003, 10007, 25013, 50021]:
        r = dirichlet_dual_decomposition(p, lam, c2)
        assert r["fft_err"] < 1e-6, f"Dirichlet FFT error too large: {r['fft_err']}"
        dir_rows.append(r)
        print(
            f"  {p:6d} {r['N']:7d} {r['chi0_term']/r['N']:7.4f} {r['even_over_NlogN']:9.4f} "
            f"{r['odd_over_NlogN']:9.4f} {r['diff_over_N']:9.4f} {r['cancel_ratio']:9.5f} "
            f"{r['max_over_sqrtN_logN']:12.4f} {r['fft_err']:9.1e}"
        )
    out["dirichlet_dual"] = dir_rows

    # -----------------------------------------------------------------------
    # 4. Global Goldbach fluctuation variance up to X = 1,000,000
    # -----------------------------------------------------------------------
    print("\n4. Global Goldbach fluctuation variance up to X = 1,000,000:")
    S_all = singular_series_array(XMAX, primes, c2)
    M_c = 1 << 21
    a = np.zeros(M_c, dtype=np.float64)
    a[1 : XMAX + 1] = lam[1 : XMAX + 1]
    F = np.fft.rfft(a)
    R_all = np.fft.irfft(F * F, n=M_c)

    a2 = np.zeros(M_c, dtype=np.float64)
    a2[1 : XMAX + 1] = lam[1 : XMAX + 1] ** 2
    F2 = np.fft.rfft(a2)
    D_all = 2.0 * np.fft.irfft(F2 * F2, n=M_c)

    ind_p = np.zeros(M_c, dtype=np.float64)
    ind_p[primes] = 1.0
    Fp = np.fft.rfft(ind_p)
    r_unw = np.fft.irfft(Fp * Fp, n=M_c)

    invlog = np.zeros(M_c, dtype=np.float64)
    ns = np.arange(2, XMAX + 1, dtype=np.float64)
    invlog[2 : XMAX + 1] = 1.0 / np.log(ns)
    Fl = np.fft.rfft(invlog)
    Li2 = np.fft.irfft(Fl * Fl, n=M_c)

    var_rows = []
    print(f"  {'X':>7} {'sum_sq/(X^2 l^2)':>17} {'RMS/(sN*lN)':>12} {'E[e^2/D]':>10} {'Unw E[eu^2/2m]':>15} {'max|e|/(sN*lN)':>15}")
    for X in [10000, 50000, 100000, 200000, 500000, 1000000]:
        ev_all = np.arange(4, X + 1, 2)
        err_all = R_all[ev_all] - S_all[ev_all] * ev_all
        sum_sq = float(np.sum(err_all ** 2))

        ev = np.arange(X // 2 + (X // 2) % 2, X + 1, 2)
        err = R_all[ev] - S_all[ev] * ev
        ln = np.log(ev)
        scaled = err / (np.sqrt(ev) * ln)
        rms = float(np.sqrt(np.mean(scaled ** 2)))
        max_sc = float(np.max(np.abs(scaled)))
        e2_D = float(np.mean((err ** 2) / D_all[ev]))

        err_u = r_unw[ev] - S_all[ev] * Li2[ev]
        eu2_2m = float(np.mean((err_u ** 2) / (2.0 * S_all[ev] * Li2[ev])))

        row = {
            "X": X,
            "sum_sq_over_X2_log2X": sum_sq / ((X ** 2) * (math.log(X) ** 2)),
            "rms_over_sqrtN_logN": rms,
            "e2_over_poisson_D": e2_D,
            "unweighted_var_over_2mean": eu2_2m,
            "max_over_sqrtN_logN": max_sc,
        }
        var_rows.append(row)
        print(
            f"  {X:7d} {row['sum_sq_over_X2_log2X']:17.6f} {rms:12.4f} "
            f"{e2_D:10.4f} {eu2_2m:15.4f} {max_sc:15.4f}"
        )
    out["global_variance_1M"] = var_rows

    out_path = Path("/home/antigravity/goldbach-research/compute/grh_frontier_diagnostics_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved diagnostics to {out_path} in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
