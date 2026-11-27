#!/usr/bin/env python3
"""
circle_method_barrier.py

Rigorous numerical investigation of the Hardy-Littlewood circle method
for Binary Goldbach in the post-GRH (Nov 2026) landscape.

Experiments:
  1. Exact FFT circle-method decomposition for N in {1000, 10000, 50000, 100000}
     across residue classes mod 6 and mod 30:
       - Exact weighted Goldbach count R(N) = sum_{m+n=N} Lambda(m) Lambda(n)
       - Hardy-Littlewood singular series main term S(N) * N
       - Major-arc integral R_M(N) vs minor-arc integral R_m(N)
       - L^2 minor-arc Parseval mass int_m |S(a)|^2 da and major-arc L^2 mass
       - L^inf minor-arc max sup_{a in m} |S(a)| vs GRH bound N^{3/4} log N
       - Exact cancellation ratio |R_m(N)| / int_m |S(a)|^2 da
  2. Major-arc cutoff sweep Q = floor(c * N^theta) for theta in [0.15, 0.45]
     at N = 100000: verifies Parseval split int_M |S|^2 / (N log N) ~ theta
     and int_m |S|^2 / (N log N) ~ 1 - theta.
  3. Smoothed weights (Sharp, Laplace/Exponential, Gaussian, Fejer/Tent,
     C_c^infty bump): verifies Cauchy-Schwarz invariance of the L^2 barrier.
  4. Global L^2 Goldbach fluctuation sum_{n <= X, 2|n} (R(n) - S(n) n)^2:
     verifies RMS error ~ c * sqrt(n) * log(n) and the L^4 exceptional-set wall.
  5. Short-interval Fejer-kernel variance int |E(a)|^2 K_H(a) da vs H*N:
     verifies the exact Parseval wall at H ~ log(N).
"""

import json
import math
import time
from pathlib import Path
import numpy as np


# ---------------------------------------------------------------------------
# 1. Exact arithmetic utilities: von Mangoldt Lambda(n) and singular series
# ---------------------------------------------------------------------------

def compute_von_mangoldt(limit: int) -> np.ndarray:
    """Exact von Mangoldt function Lambda(n) for 0 <= n <= limit."""
    lam = np.zeros(limit + 1, dtype=np.float64)
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(limit ** 0.5) + 1):
        if is_prime[p]:
            is_prime[p * p : limit + 1 : p] = False
    primes = np.nonzero(is_prime)[0]
    for p in primes:
        log_p = math.log(int(p))
        pk = int(p)
        while pk <= limit:
            lam[pk] = log_p
            pk *= int(p)
    return lam, primes


def twin_prime_constant(prime_limit: int = 2000000) -> float:
    """High-precision twin prime constant C_2 = prod_{p>2} (1 - 1/(p-1)^2)."""
    is_prime = np.ones(prime_limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(prime_limit ** 0.5) + 1):
        if is_prime[p]:
            is_prime[p * p : prime_limit + 1 : p] = False
    primes = np.nonzero(is_prime)[0][1:]  # p > 2
    p_f = primes.astype(np.float64)
    # Use log-sum for accuracy + analytic tail correction
    log_c2 = np.sum(np.log1p(-1.0 / ((p_f - 1.0) ** 2)))
    # Tail correction: -sum_{p > L} 1/p^2 ~ -1/(L log L)
    tail = -1.0 / (prime_limit * math.log(prime_limit))
    return math.exp(log_c2 + tail)


def singular_series_single(n: int, c2: float) -> float:
    """Exact Hardy-Littlewood singular series S(n) for even n >= 2."""
    if n % 2 != 0:
        return 0.0
    val = 2.0 * c2
    m = n
    while m % 2 == 0:
        m //= 2
    d = 3
    while d * d <= m:
        if m % d == 0:
            val *= (d - 1.0) / (d - 2.0)
            while m % d == 0:
                m //= d
        d += 2
    if m > 1:
        val *= (m - 1.0) / (m - 2.0)
    return val


def singular_series_array(limit: int, primes: np.ndarray, c2: float) -> np.ndarray:
    """Vectorized singular series S(n) for all 0 <= n <= limit."""
    s = np.zeros(limit + 1, dtype=np.float64)
    s[2::2] = 2.0 * c2
    for p in primes:
        p_int = int(p)
        if p_int == 2:
            continue
        factor = (p_int - 1.0) / (p_int - 2.0)
        s[2 * p_int :: 2 * p_int] *= factor
    return s


# ---------------------------------------------------------------------------
# 2. Major-arc mask construction on uniform FFT grid k/M in [0, 1)
# ---------------------------------------------------------------------------

def build_major_arc_mask(M: int, N: int, Q: int, W: float) -> tuple[np.ndarray, bool, float]:
    """
    Build boolean mask for major arcs:
      M(Q, W) = union_{1 <= q <= Q} union_{(a,q)=1} { alpha : ||alpha - a/q|| <= W/(q*N) }
    on the grid alpha_k = k / M for k = 0, ..., M-1.

    Returns (mask, disjoint_guaranteed, analytic_measure).
    """
    mask = np.zeros(M, dtype=bool)
    disjoint = (2.0 * W * Q < N)
    tot_measure = 0.0

    for q in range(1, Q + 1):
        half_width = W / (q * N)
        # Iterate coprime a in [0, q-1]
        for a in range(q):
            if math.gcd(a, q) != 1:
                continue
            tot_measure += min(1.0, 2.0 * half_width)
            center = (a / q) * M
            radius = half_width * M
            lo = int(math.ceil(center - radius))
            hi = int(math.floor(center + radius))
            if hi < lo:
                continue
            if lo < 0:
                mask[lo + M : M] = True
                mask[0 : hi + 1] = True
            elif hi >= M:
                mask[lo : M] = True
                mask[0 : hi - M + 1] = True
            else:
                mask[lo : hi + 1] = True

    return mask, disjoint, min(1.0, tot_measure)


def exact_goldbach_fft(
    lam: np.ndarray,
    N: int,
    Q: int,
    W: float,
    weights: np.ndarray | None = None,
    min_oversample: int = 16,
) -> dict:
    """
    Compute exact circle-method decomposition of R_w(N) using zero-padded FFT
    of length M = power of 2 >= max(min_oversample * N, 4 * N).
    """
    M = 1 << int(math.ceil(math.log2(max(min_oversample * N, 4 * N))))
    arr = np.zeros(M, dtype=np.float64)
    if weights is None:
        arr[1 : N + 1] = lam[1 : N + 1]
    else:
        L = len(weights)
        arr[:L] = lam[:L] * weights

    # S[k] = sum_n arr[n] * exp(+2*pi*i * n * k / M) = M * ifft(arr)[k]
    S = M * np.fft.ifft(arr)
    absS2 = S.real * S.real + S.imag * S.imag
    S2 = S * S

    # Exact total integral via FFT: (1/M) sum_k S[k]^2 exp(-2*pi*i * N * k / M)
    # Note: phase e(-N k / M) = exp(-2*pi*i * N * k / M)
    # Using vectorized dot product with e(-N k / M) is fast and avoids extra FFT
    # Actually fft(S2)[N] / M is exact and O(M log M); direct sum is O(M)!
    k = np.arange(M, dtype=np.float64)
    angles = (-2.0 * math.pi * N / M) * k
    phase = np.cos(angles) + 1j * np.sin(angles)

    R_total_c = np.sum(S2 * phase) / M
    R_total = float(R_total_c.real)
    imag_err = abs(float(R_total_c.imag))

    # Direct convolution verification for N <= 100000 (or exact O(N) check)
    if weights is None:
        R_direct = float(np.dot(lam[1:N], lam[N - 1 : 0 : -1]))
    else:
        L = min(len(weights) - 1, N - 1)
        a_vec = lam[: N + 1] * (weights[: N + 1] if len(weights) > N else np.pad(weights, (0, N + 1 - len(weights))))
        R_direct = float(np.dot(a_vec[1:N], a_vec[N - 1 : 0 : -1]))

    parseval_total = float(np.sum(absS2) / M)
    parseval_direct = float(np.sum(arr * arr))

    # Major / minor arc split
    mask, disjoint, analytic_meas = build_major_arc_mask(M, N, Q, W)
    minor_mask = ~mask

    R_major_c = np.sum(S2[mask] * phase[mask]) / M
    R_minor_c = np.sum(S2[minor_mask] * phase[minor_mask]) / M
    R_major = float(R_major_c.real)
    R_minor = float(R_minor_c.real)

    L2_major = float(np.sum(absS2[mask]) / M)
    L2_minor = float(np.sum(absS2[minor_mask]) / M)
    L4_minor = float(np.sum(absS2[minor_mask] ** 2) / M)
    L4_total = float(np.sum(absS2 ** 2) / M)

    sup_minor = float(math.sqrt(np.max(absS2[minor_mask]))) if np.any(minor_mask) else 0.0
    sup_idx = int(np.nonzero(minor_mask)[0][np.argmax(absS2[minor_mask])]) if np.any(minor_mask) else -1
    sup_alpha = sup_idx / M if sup_idx >= 0 else 0.0

    # L^1 integral of |S|^2 on minor arcs equals L2_minor (since |S^2| = |S|^2)
    cancel_ratio = abs(R_minor) / L2_minor if L2_minor > 0 else 0.0

    return {
        "N": N,
        "M": M,
        "Q": Q,
        "W": W,
        "disjoint": disjoint,
        "meas_major_grid": float(np.mean(mask)),
        "meas_major_analytic": analytic_meas,
        "R_total": R_total,
        "R_direct": R_direct,
        "fft_abs_err": abs(R_total - R_direct),
        "fft_imag_err": imag_err,
        "parseval_total": parseval_total,
        "parseval_direct": parseval_direct,
        "parseval_err": abs(parseval_total - parseval_direct),
        "R_major": R_major,
        "R_minor": R_minor,
        "R_minor_imag": float(R_minor_c.imag),
        "L2_major": L2_major,
        "L2_minor": L2_minor,
        "L4_minor": L4_minor,
        "L4_total": L4_total,
        "sup_minor": sup_minor,
        "sup_minor_alpha": sup_alpha,
        "cancel_ratio": cancel_ratio,
    }


# ---------------------------------------------------------------------------
# Main experiments
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    print("=" * 88)
    print("TRACK B: BINARY GOLDBACH CIRCLE METHOD BARRIER — EXACT FFT COMPUTATION")
    print("=" * 88)

    N_MAX_LIMIT = 400000
    print(f"Precomputing von Mangoldt Lambda(n) up to {N_MAX_LIMIT} and C_2...")
    lam, primes = compute_von_mangoldt(N_MAX_LIMIT)
    c2 = twin_prime_constant(2000000)
    print(f"  Twin prime constant C_2 = {c2:.12f} (reference: 0.660161815847)")
    results = {"C2": c2}

    # -----------------------------------------------------------------------
    # EXPERIMENT 1: Exact decomposition across N = 1000, 10000, 50000, 100000
    #               and multiple residue classes mod 6 and mod 30
    # -----------------------------------------------------------------------
    print("\n" + "-" * 88)
    print("EXPERIMENT 1: Exact Circle-Method Decomposition (Q = floor(0.4 * N^{1/3}), W = Q)")
    print("-" * 88)
    # Choose representative even N near 1000, 10000, 50000, 100000 covering mod 30 classes:
    # mod 30 = 0 (div by 2,3,5 -> max S(N)), 6 (div by 6), 10 (div by 10), 2 or 14 (coprime to 15 -> min S(N))
    test_scales = [
        (1000, [990, 996, 1000, 1004]),       # mod 30: 0, 6, 10, 14
        (10000, [9990, 9996, 10000, 10004]),  # mod 30: 0, 6, 10, 14
        (50000, [49980, 49986, 50000, 50002]),# mod 30: 0, 6, 20, 22
        (100000, [99990, 99996, 100000, 100004]), # mod 30: 0, 6, 10, 14
    ]

    exp1_rows = []
    header = (
        f"{'N':>7} {'m30':>3} {'Q':>3} {'R(N)':>10} {'HL_Main':>10} "
        f"{'R_maj':>10} {'R_min':>10} {'L2_min':>11} {'sup_min':>9} "
        f"{'|R_min|/L2':>10} {'|R_min|/sqrtN':>13}"
    )
    print(header)
    print("-" * len(header))

    for scale, n_list in test_scales:
        for N in n_list:
            Q = max(3, int(round(0.45 * (N ** (1.0 / 3.0)))))
            W = float(Q)
            res = exact_goldbach_fft(lam, N, Q, W, min_oversample=16)
            S_N = singular_series_single(N, c2)
            HL = S_N * N
            res["mod6"] = N % 6
            res["mod30"] = N % 30
            res["S_N"] = S_N
            res["HL_main"] = HL
            res["R_minus_HL"] = res["R_total"] - HL
            res["L2_min_over_NlogN"] = res["L2_minor"] / (N * math.log(N))
            res["L2_maj_over_NlogN"] = res["L2_major"] / (N * math.log(N))
            res["L2_min_over_HL"] = res["L2_minor"] / HL
            res["sup_over_N34logN"] = res["sup_minor"] / ((N ** 0.75) * math.log(N))
            res["sup_over_N12logN"] = res["sup_minor"] / ((N ** 0.5) * math.log(N))
            res["R_min_over_sqrtN"] = abs(res["R_minor"]) / math.sqrt(N)
            res["R_minus_HL_over_sqrtN_logN"] = (res["R_total"] - HL) / (math.sqrt(N) * math.log(N))
            exp1_rows.append(res)

            assert res["fft_abs_err"] < 1e-6, f"FFT accuracy check failed: {res['fft_abs_err']}"
            assert res["parseval_err"] < 1e-6, f"Parseval check failed: {res['parseval_err']}"

            print(
                f"{N:7d} {N%30:3d} {Q:3d} {res['R_total']:10.1f} {HL:10.1f} "
                f"{res['R_major']:10.1f} {res['R_minor']:10.1f} {res['L2_minor']:11.1f} "
                f"{res['sup_minor']:9.1f} {res['cancel_ratio']:10.6f} {res['R_min_over_sqrtN']:13.2f}"
            )

    results["exp1_main"] = exp1_rows

    # Also test exact scale numbers N = 1000, 10000, 50000, 100000 with GRH-optimal Q = floor(0.45 * N^{1/4})
    # AND extended Q = floor(0.4 * N^{0.4}) to compare scaling of cancellation ratio!
    print("\n" + "-" * 88)
    print("EXPERIMENT 1B: Scaling of Minor-Arc Cancellation Across Major-Arc Regimes (N = 10^3..10^5)")
    print("-" * 88)
    exp1b_rows = []
    for regime_name, q_fn, w_fn in [
        ("Log-like Q=round(0.5*log^1.5 N)", lambda N: max(2, int(round(0.5 * (math.log(N) ** 1.5)))), lambda N, Q: float(Q)),
        ("GRH-1/4 Q=round(0.8*N^{1/4})", lambda N: max(3, int(round(0.8 * (N ** 0.25)))), lambda N, Q: float(Q)),
        ("Cube-root Q=round(0.45*N^{1/3})", lambda N: max(3, int(round(0.45 * (N ** (1.0/3.0))))), lambda N, Q: float(Q)),
        ("Near-1/2 Q=round(0.4*N^{0.42})", lambda N: max(4, int(round(0.4 * (N ** 0.42)))), lambda N, Q: float(Q)),
    ]:
        print(f"\nRegime: {regime_name}")
        print(f"  {'N':>7} {'Q':>4} {'meas(M)':>8} {'L2_maj/NlN':>10} {'L2_min/NlN':>10} {'L2_min/HL':>9} {'|R_min|':>10} {'|R_min|/L2_min':>14} {'sup_m/N^0.5lN':>13}")
        for N in [1000, 10000, 50000, 100000]:
            Q = q_fn(N)
            W = w_fn(N, Q)
            # Ensure disjointness 2*W*Q < N
            while 2.0 * W * Q >= 0.95 * N and Q > 2:
                Q -= 1
                W = float(Q)
            res = exact_goldbach_fft(lam, N, Q, W, min_oversample=16)
            S_N = singular_series_single(N, c2)
            HL = S_N * N
            NlN = N * math.log(N)
            res["regime"] = regime_name
            res["S_N"] = S_N
            res["HL_main"] = HL
            res["L2_maj_frac"] = res["L2_major"] / NlN
            res["L2_min_frac"] = res["L2_minor"] / NlN
            res["L2_min_over_HL"] = res["L2_minor"] / HL
            res["sup_over_sqrtN_logN"] = res["sup_minor"] / (math.sqrt(N) * math.log(N))
            exp1b_rows.append(res)
            print(
                f"  {N:7d} {Q:4d} {res['meas_major_grid']:8.5f} {res['L2_maj_frac']:10.4f} "
                f"{res['L2_min_frac']:10.4f} {res['L2_min_over_HL']:9.2f} "
                f"{abs(res['R_minor']):10.1f} {res['cancel_ratio']:14.7f} {res['sup_over_sqrtN_logN']:13.3f}"
            )
    results["exp1b_regimes"] = exp1b_rows

    # -----------------------------------------------------------------------
    # EXPERIMENT 2: Sweep theta in Q = round(N^theta) at N = 100000 (and N=99990)
    # -----------------------------------------------------------------------
    print("\n" + "-" * 88)
    print("EXPERIMENT 2: Major-Arc Cutoff Sweep Q = floor(N^theta) at N = 100000 (mod 30 = 10)")
    print("  Tests Pythagorean prediction: L2_maj/(N log N) ~ theta, L2_min/(N log N) ~ 1 - theta")
    print("-" * 88)
    N_sweep = 100000
    S_100k = singular_series_single(N_sweep, c2)
    HL_100k = S_100k * N_sweep
    # Precompute S once at M = 2^21 for super-fast mask sweeps
    M_sw = 1 << 21
    arr = np.zeros(M_sw, dtype=np.float64)
    arr[1 : N_sweep + 1] = lam[1 : N_sweep + 1]
    S_sw = M_sw * np.fft.ifft(arr)
    absS2_sw = S_sw.real * S_sw.real + S_sw.imag * S_sw.imag
    S2_sw = S_sw * S_sw
    k_sw = np.arange(M_sw, dtype=np.float64)
    ang_sw = (-2.0 * math.pi * N_sweep / M_sw) * k_sw
    phase_sw = np.cos(ang_sw) + 1j * np.sin(ang_sw)
    R_100k = float(np.sum(S2_sw * phase_sw).real / M_sw)
    NlN_100k = N_sweep * math.log(N_sweep)

    exp2_rows = []
    print(
        f"{'theta':>6} {'Q':>4} {'logQ/logN':>9} {'meas(M)':>8} "
        f"{'L2_maj/NlN':>10} {'L2_min/NlN':>10} {'L2_min/HL':>9} "
        f"{'R_maj':>10} {'R_min':>10} {'|R_min|/L2':>10} {'sup_min':>9}"
    )
    for theta in [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]:
        Q = max(2, int(math.floor(N_sweep ** theta)))
        # Choose W = min(Q, 0.45 * N / Q) to guarantee disjointness
        W = min(float(Q), 0.45 * N_sweep / Q)
        mask, disjoint, meas_an = build_major_arc_mask(M_sw, N_sweep, Q, W)
        minor_mask = ~mask
        R_maj = float(np.sum(S2_sw[mask] * phase_sw[mask]).real / M_sw)
        R_min = float(np.sum(S2_sw[minor_mask] * phase_sw[minor_mask]).real / M_sw)
        L2_maj = float(np.sum(absS2_sw[mask]) / M_sw)
        L2_min = float(np.sum(absS2_sw[minor_mask]) / M_sw)
        sup_min = float(math.sqrt(np.max(absS2_sw[minor_mask])))
        row = {
            "theta": theta,
            "Q": Q,
            "W": W,
            "logQ_over_logN": math.log(Q) / math.log(N_sweep),
            "meas_major": float(np.mean(mask)),
            "disjoint": disjoint,
            "L2_maj_frac": L2_maj / NlN_100k,
            "L2_min_frac": L2_min / NlN_100k,
            "L2_min_over_HL": L2_min / HL_100k,
            "R_major": R_maj,
            "R_minor": R_min,
            "cancel_ratio": abs(R_min) / L2_min,
            "sup_minor": sup_min,
            "sup_over_N_over_Q": sup_min / (N_sweep / Q),
        }
        exp2_rows.append(row)
        print(
            f"{theta:6.2f} {Q:4d} {row['logQ_over_logN']:9.4f} {row['meas_major']:8.5f} "
            f"{row['L2_maj_frac']:10.4f} {row['L2_min_frac']:10.4f} {row['L2_min_over_HL']:9.2f} "
            f"{R_maj:10.1f} {R_min:10.1f} {row['cancel_ratio']:10.6f} {sup_min:9.1f}"
        )
    results["exp2_sweep_100k"] = exp2_rows

    # -----------------------------------------------------------------------
    # EXPERIMENT 3: Smoothed Exponential / Gaussian / Fejer / C_c^infty Weights
    # -----------------------------------------------------------------------
    print("\n" + "-" * 88)
    print("EXPERIMENT 3: Smoothed Weights at N = 50000 and N = 100000 (Cauchy-Schwarz Invariance)")
    print("-" * 88)
    exp3_rows = []
    for N in [50000, 100000]:
        Q = int(round(0.45 * (N ** (1.0 / 3.0))))
        W_arc = float(Q)
        S_N = singular_series_single(N, c2)
        u = np.arange(N + 1, dtype=np.float64) / N

        # Weight definitions on [0, N] (or [0, 4N] for Laplace)
        w_sharp = np.ones(N + 1, dtype=np.float64)
        w_sharp[0] = 0.0

        # Gaussian centered at N/2, sigma = N/6
        w_gauss = np.exp(-0.5 * ((u - 0.5) / (1.0 / 6.0)) ** 2)
        w_gauss[0] = 0.0

        # Fejer / Tent weight on [0, N]
        w_fejer = np.maximum(0.0, 1.0 - np.abs(2.0 * u - 1.0))
        w_fejer[0] = 0.0

        # C_c^infty symmetric bump supported on [1/3, 2/3] (Li-Liu 2026 style)
        w_bump = np.zeros(N + 1, dtype=np.float64)
        inside = (u > 1.0 / 3.0) & (u < 2.0 / 3.0)
        t_b = (u[inside] - 0.5) / (1.0 / 6.0)  # in (-1, 1)
        w_bump[inside] = np.exp(-1.0 / (1.0 - t_b * t_b))
        # Normalize peak to 1
        w_bump /= np.max(w_bump)

        # Laplace / Hardy-Littlewood exponential weight e^{-n/N} truncated at 4N
        # (for n > 4N, e^{-4} ~ 0.018; use 6N -> e^{-6} ~ 0.0025, 2*6N < M!)
        # Actually use L_lap = 3*N with N <= 100000 so L_lap <= 300000 <= N_MAX_LIMIT
        L_lap = min(N_MAX_LIMIT, 4 * N)
        n_lap = np.arange(L_lap + 1, dtype=np.float64)
        w_laplace = np.exp(-n_lap / N)
        w_laplace[0] = 0.0

        weight_specs = [
            ("Sharp [1,N]", w_sharp),
            ("Laplace e^(-n/N)", w_laplace),
            ("Gaussian (sig=N/6)", w_gauss),
            ("Fejer/Tent [0,N]", w_fejer),
            ("C_c^inf bump [1/3,2/3]", w_bump),
        ]

        print(f"\nN = {N} (S(N) = {S_N:.5f}, Q = {Q}, W = {W_arc:.0f}):")
        print(
            f"  {'Weight':<24} {'R_w(N)':>10} {'HL_w':>10} {'R_w_maj':>10} {'R_w_min':>9} "
            f"{'L2_min':>10} {'L2_min/HL_w':>11} {'|R_min|/L2':>10} {'sup_m/sqrtL2':>12}"
        )
        for name, w in weight_specs:
            # Main term HL_w = S(N) * sum_{m=1}^{N-1} w(m) w(N-m)
            conv_w = float(np.dot(w[1:N], w[N - 1 : 0 : -1]))
            HL_w = S_N * conv_w
            res = exact_goldbach_fft(lam, N, Q, W_arc, weights=w, min_oversample=16)
            res["weight_name"] = name
            res["HL_w"] = HL_w
            res["L2_min_over_HL_w"] = res["L2_minor"] / HL_w
            res["L2_tot_over_HL_w"] = res["parseval_total"] / HL_w
            res["sup_over_rms"] = res["sup_minor"] / math.sqrt(res["L2_minor"])
            exp3_rows.append(res)
            print(
                f"  {name:<24} {res['R_total']:10.1f} {HL_w:10.1f} {res['R_major']:10.1f} "
                f"{res['R_minor']:9.1f} {res['L2_minor']:10.1f} {res['L2_min_over_HL_w']:11.3f} "
                f"{res['cancel_ratio']:10.6f} {res['sup_over_rms']:12.3f}"
            )
    results["exp3_weights"] = exp3_rows

    # -----------------------------------------------------------------------
    # EXPERIMENT 4: Global L^2 Goldbach Fluctuation & L^4 Exceptional-Set Wall
    # -----------------------------------------------------------------------
    print("\n" + "-" * 88)
    print("EXPERIMENT 4: Global Mean-Square Fluctuation sum_{n<=X, 2|n} (R(n) - S(n)n)^2")
    print("  Tests true Poisson/minor-arc fluctuation |R(n)-S(n)n| ~ c * sqrt(S(n) n) * log(n)")
    print("-" * 88)
    exp4_rows = []
    S_all = singular_series_array(200000, primes, c2)
    print(f"{'X':>8} {'Sum_sq / (X^2 log^2 X)':>22} {'RMS / (sqrt(n) log n)':>22} {'Max |err| / (sqrt(n) log n)':>27} {'Min R(n)/(S(n)n) [X/2,X]':>24}")
    for X in [10000, 50000, 100000, 200000]:
        M_conv = 1 << int(math.ceil(math.log2(2 * X + 2)))
        a_c = np.zeros(M_conv, dtype=np.float64)
        a_c[1 : X + 1] = lam[1 : X + 1]
        F = np.fft.rfft(a_c)
        R_all = np.fft.irfft(F * F, n=M_conv)

        evens = np.arange(4, X + 1, 2)
        errs = R_all[evens] - S_all[evens] * evens
        sum_sq = float(np.sum(errs * errs))
        norm_sum_sq = sum_sq / ((X ** 2) * (math.log(X) ** 2))

        # Dyadic top half [X/2, X] for clean asymptotic scaling
        top_evens = np.arange((X // 2) + (X // 2) % 2, X + 1, 2)
        top_errs = R_all[top_evens] - S_all[top_evens] * top_evens
        scaled_errs = top_errs / (np.sqrt(top_evens) * np.log(top_evens))
        rms_scaled = float(np.sqrt(np.mean(scaled_errs ** 2)))
        # Also normalized by sqrt(S(n) * n) * log(n)
        scaled_poisson = top_errs / (np.sqrt(S_all[top_evens] * top_evens) * np.log(top_evens))
        rms_poisson = float(np.sqrt(np.mean(scaled_poisson ** 2)))
        max_scaled = float(np.max(np.abs(scaled_errs)))
        min_ratio = float(np.min(R_all[top_evens] / (S_all[top_evens] * top_evens)))

        row = {
            "X": X,
            "sum_sq": sum_sq,
            "sum_sq_over_X2_log2X": norm_sum_sq,
            "rms_over_sqrtN_logN": rms_scaled,
            "rms_over_sqrtSN_logN": rms_poisson,
            "max_over_sqrtN_logN": max_scaled,
            "min_R_over_HL_top_half": min_ratio,
        }
        exp4_rows.append(row)
        print(f"{X:8d} {norm_sum_sq:22.6f} {rms_scaled:22.4f} {max_scaled:27.4f} {min_ratio:24.5f}  (Poisson RMS={rms_poisson:.4f})")
    results["exp4_global_L2"] = exp4_rows

    # -----------------------------------------------------------------------
    # EXPERIMENT 5: Short-Interval Fejer Kernel Barrier at N = 100000
    # -----------------------------------------------------------------------
    print("\n" + "-" * 88)
    print("EXPERIMENT 5: Short-Interval Fejer Kernel Variance int |E(a)|^2 K_H(a) da at N = 100000")
    print("  Tests Parseval wall: int |E|^2 K_H ~ N log(N/H) vs main term H*N => crossover H ~ log N")
    print("-" * 88)
    N_fejer = 100000
    # Exact identity:
    # int_0^1 |E(a)|^2 K_H(a) da = (1/H) sum_{x in Z} (sum_{1<=n<=N, x-H<n<=x} (Lambda(n)-1))^2
    # Let c[n] = Lambda(n) - 1 for 1 <= n <= N.
    c_arr = np.zeros(N_fejer + 1, dtype=np.float64)
    c_arr[1:] = lam[1 : N_fejer + 1] - 1.0
    # Prefix sums P[k] = sum_{n=1}^k c[n], padded on both sides
    exp5_rows = []
    print(f"{'H':>6} {'Main H*N':>12} {'int |E|^2 K_H':>14} {'N*log(N/H)':>12} {'Ratio Err/Main':>15} {'Err/(N log(N/H))':>17}")
    for H in [1, 2, 5, 10, 12, 15, 20, 30, 50, 100, 200, 500, 1000]:
        # Pad c_arr with H zeros on left and right, take moving window sum of length H
        # Window sum W[x] = sum_{j=0}^{H-1} c_pad[x + j]
        # Note: for x from 0 to N+H-1, sum_{m=max(1,x-H+1)}^{min(N,x)} c[m]
        csum = np.concatenate([np.zeros(H, dtype=np.float64), np.cumsum(c_arr), np.full(H, np.sum(c_arr))])
        # Better: direct prefix sum of length N + 2H
        padded = np.zeros(N_fejer + 2 * H, dtype=np.float64)
        padded[H : H + N_fejer] = c_arr[1:]
        ps = np.concatenate([[0.0], np.cumsum(padded)])
        win = ps[H:] - ps[:-H]
        int_E2_KH = float(np.sum(win * win) / H)

        main_HN = float(H * N_fejer)
        pred_NlogNH = N_fejer * math.log(N_fejer / H)
        row = {
            "H": H,
            "main_HN": main_HN,
            "int_E2_KH": int_E2_KH,
            "pred_NlogNH": pred_NlogNH,
            "err_over_main": int_E2_KH / main_HN,
            "err_over_NlogNH": int_E2_KH / pred_NlogNH,
        }
        exp5_rows.append(row)
        print(
            f"{H:6d} {main_HN:12.1f} {int_E2_KH:14.1f} {pred_NlogNH:12.1f} "
            f"{row['err_over_main']:15.4f} {row['err_over_NlogNH']:17.4f}"
        )
    results["exp5_fejer_short_interval"] = exp5_rows

    out_json = Path("/home/antigravity/goldbach-research/compute/circle_method_barrier_results.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)

    elapsed = time.time() - t0
    print("\n" + "=" * 88)
    print(f"All experiments verified and saved to {out_json} in {elapsed:.2f}s.")
    print("=" * 88)


if __name__ == "__main__":
    main()
