#!/usr/bin/env python3
"""
Candidate Law 1: Even-Odd Spectral Parity Deficit Law for Binary Goldbach
=========================================================================

Executes all 4 parts of the Round 2 Candidate Law 1 investigation:
  Part 1: Exact diagonal-cancellation identity 2 G(N) = M_0(N) - Delta_pm(N) on (0, 1),
          exact symmetric-reflection identity P_chi(phi_s) = A_chi + chi(-1) B_chi,
          exact conductor-log parity identity sum_{odd} log q - sum_{even} log q = Lambda(N) + Lambda(N/2),
          and exact Gauss-sum duality identity for N = 2p.
  Part 2: Weight families phi on (0, 1) (flat, smooth flat-top, Fejer/sin^2, sin^4, Beta_6,
          Li-Liu [1/3, 2/3] bump, mean-zero symmetric cos(2*pi*u), asymmetric left-half,
          antisymmetric sin(2*pi*u)), sign-flip regime kappa(phi) < rho_*(N), variational
          optimization, and scaling across N = 2p, 2^k, primorials, composites up to N ~ 65,536.
  Part 3: Explicit critical-line Dirichlet L-zero decompositions (verified against mpmath)
          for moderate moduli N in {10, 12, 14, 22, 26, 30, 34, 46, 58, 60}; separation of
          Archimedean Gamma-factor parity shift Delta_pm^Arch = int int phi(u)phi(v)/(u+v),
          finite-N conductor/count shift, trivial-zero/imprimitive terms, root numbers eps(chi),
          and off-diagonal zero-pair correlation asymmetry.
  Part 4: Four creative variations & barrier diagnostics:
          (V1) Mollified character sums M_chi P_chi (L(1,chi)^{-1}, L(1,chi), Selberg mollifiers),
          (V2) Multi-modulus & conductor-stratified combinations d | N (reduced-modulus windowing
               and exact conductor decomposition of Delta_pm(N)),
          (V3) Exact Gauss-sum major-arc / minor-arc decomposition of Delta_pm(2p),
          (V4) Higher-moment / bulk-vs-tail spectral distribution diagnostics of |P_chi|^2.

Output JSON: /home/antigravity/goldbach-research/compute/cand1_even_odd_results.json
"""

import cmath
import json
import math
import os
import time
from math import comb

import mpmath as mp
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import bernoulli, digamma, loggamma

mp.mp.dps = 25


# ===========================================================================
# 1. Arithmetic & Exact Constants
# ===========================================================================

def sieve_primes(limit: int) -> np.ndarray:
    if limit < 2:
        return np.array([], dtype=np.int64)
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(limit ** 0.5) + 1):
        if is_prime[p]:
            is_prime[p * p : limit + 1 : p] = False
    return np.nonzero(is_prime)[0]


def von_mangoldt_array(limit: int) -> np.ndarray:
    lam = np.zeros(limit + 1, dtype=np.float64)
    for p in sieve_primes(limit):
        lp = math.log(int(p))
        pk = int(p)
        while pk <= limit:
            lam[pk] = lp
            pk *= int(p)
    return lam


def factorize(n: int) -> dict:
    fac = {}
    d = 2
    t = n
    while d * d <= t:
        while t % d == 0:
            fac[d] = fac.get(d, 0) + 1
            t //= d
        d += 1 if d == 2 else 2
    if t > 1:
        fac[t] = fac.get(t, 0) + 1
    return fac


def euler_phi(n: int) -> int:
    res = n
    for p in factorize(n):
        res = (res // p) * (p - 1)
    return res


def lam_single(n: int) -> float:
    if n < 2:
        return 0.0
    fac = factorize(n)
    if len(fac) == 1:
        p = next(iter(fac))
        return math.log(p)
    return 0.0


def compute_C2() -> float:
    small_p = [int(p) for p in sieve_primes(97) if p > 2]
    log_c2 = mp.mpf(0)
    for p in small_p:
        log_c2 += mp.log(1 - mp.mpf(1) / ((p - 1) ** 2))
    K = 50
    ck = [mp.mpf(0)] * (K + 1)
    for m in range(1, K // 2 + 1):
        for j in range(0, K - 2 * m + 1):
            k = 2 * m + j
            ck[k] += mp.binomial(2 * m + j - 1, j) / m
    for k in range(2, K + 1):
        pz_tail = mp.primezeta(k) - mp.power(2, -k) - sum(mp.power(p, -k) for p in small_p)
        log_c2 -= ck[k] * pz_tail
    return float(mp.exp(log_c2))


C2_CONST = compute_C2()


def singular_series(N: int) -> float:
    assert N % 2 == 0 and N >= 2
    val = 2.0 * C2_CONST
    for p in factorize(N):
        if p > 2:
            val *= (p - 1.0) / (p - 2.0)
    return val


def rho_star(N: int) -> float:
    """rho_*(N) = S(N) * phi(N) / N = prod_{p > 2, p nmid N} (1 - 1/(p-1)^2)."""
    return singular_series(N) * euler_phi(N) / float(N)


def primitive_root_prime_power(p: int, e: int) -> int:
    pe = p ** e
    phi_pe = (p - 1) * (p ** (e - 1))
    prime_divs = list(factorize(phi_pe).keys())
    for g in range(2, pe):
        if g % p == 0:
            continue
        ok = True
        for q in prime_divs:
            if pow(g, phi_pe // q, pe) == 1:
                ok = False
                break
        if ok:
            return g
    raise ValueError(f"No primitive root found for {p}^{e}")


# ===========================================================================
# 2. Fast CRT Multi-Dimensional FFT Character Transform & Conductors
# ===========================================================================

class ModGroupCRT:
    """
    Exact decomposition of (Z/NZ)^x into cyclic factors via CRT.
    Enables O(phi(N) log phi(N)) evaluation of all Dirichlet character sums
    via np.fft.fftn, plus exact parity and conductor computation for every chi.
    """

    def __init__(self, N: int):
        self.N = N
        self.fac = factorize(N)
        self.dims = []
        self.neg1_coords = []
        self.factor_specs = []  # metadata for exact conductor computation
        local_tables = []

        for p, e in sorted(self.fac.items()):
            pe = p ** e
            if p == 2:
                if e == 1:
                    continue
                elif e == 2:
                    self.dims.append(2)
                    self.neg1_coords.append(1)
                    self.factor_specs.append(("2^2", 2, 2, len(self.dims) - 1))
                    local_tables.append((pe, {1: (0,), 3: (1,)}))
                else:
                    ord5 = 1 << (e - 2)
                    idx0 = len(self.dims)
                    self.dims.extend([2, ord5])
                    self.neg1_coords.extend([1, 0])
                    self.factor_specs.append(("2^e", 2, e, (idx0, idx0 + 1)))
                    tbl = {}
                    val = 1
                    for j in range(ord5):
                        tbl[val] = (0, j)
                        tbl[pe - val] = (1, j)
                        val = (val * 5) % pe
                    local_tables.append((pe, tbl))
            else:
                g = primitive_root_prime_power(p, e)
                order = (p - 1) * (p ** (e - 1))
                idx0 = len(self.dims)
                self.dims.append(order)
                self.neg1_coords.append(order // 2)
                self.factor_specs.append(("odd", p, e, idx0))
                tbl = {}
                val = 1
                for j in range(order):
                    tbl[val] = (j,)
                    val = (val * g) % pe
                local_tables.append((pe, tbl))

        self.dims = tuple(self.dims)
        self.phi_N = int(np.prod(self.dims)) if self.dims else 1
        assert self.phi_N == euler_phi(N)

        # Build coprime residues and their multi-index coordinates
        coprime = []
        coords_list = []
        for a in range(1, N):
            if math.gcd(a, N) != 1:
                continue
            c = []
            for pe, tbl in local_tables:
                c.extend(tbl[a % pe])
            coprime.append(a)
            coords_list.append(tuple(c))

        self.coprime_a = np.array(coprime, dtype=np.int64)
        self.coords = np.array(coords_list, dtype=np.int64)  # (phi_N, r)
        if self.dims:
            self.flat_idx = np.ravel_multi_index(self.coords.T, self.dims)
        else:
            self.flat_idx = np.array([0], dtype=np.int64)

        # Character parity chi(-1) for every character index in grid
        if self.dims:
            grids = np.indices(self.dims)
            phase_num = np.zeros(self.dims, dtype=np.float64)
            for axis, (d, nc) in enumerate(zip(self.dims, self.neg1_coords)):
                phase_num += (grids[axis] * nc) / float(d)
            chi_neg1 = np.cos(2.0 * np.pi * phase_num)
            self.is_odd = (chi_neg1 < 0.0).ravel()
            self.is_principal = np.zeros(self.phi_N, dtype=bool)
            self.is_principal[0] = True
            self.conductors = self._compute_conductors(grids).ravel()
        else:
            self.is_odd = np.array([False])
            self.is_principal = np.array([True])
            self.conductors = np.array([1], dtype=np.int64)

    def _compute_conductors(self, grids) -> np.ndarray:
        cond = np.ones(self.dims, dtype=np.int64)
        for kind, p, e, ax in self.factor_specs:
            if kind == "2^2":
                c = grids[ax]
                cond *= np.where(c == 0, 1, 4)
            elif kind == "2^e":
                c0 = grids[ax[0]]
                c1 = grids[ax[1]]
                # Local order of c1 in C_{2^{e-2}}:
                # if c1 == 0: cond is 1 if c0==0 else 4
                # else: let v = v_2(c1) in [0, e-3], local cond = 2^{e - v}
                local_c = np.where(c0 == 0, 1, 4)
                nz = c1 != 0
                if np.any(nz):
                    # highest power of 2 dividing c1
                    c1_nz = c1[nz]
                    v = np.zeros_like(c1_nz)
                    tmp = c1_nz.copy()
                    while True:
                        even = (tmp % 2) == 0
                        if not np.any(even):
                            break
                        v[even] += 1
                        tmp[even] //= 2
                    local_c[nz] = 1 << (e - v)
                cond *= local_c
            else:  # odd prime power p^e, cyclic of order (p-1)p^{e-1}
                c = grids[ax]
                if e == 1:
                    cond *= np.where(c == 0, 1, p)
                else:
                    pe_1 = p ** (e - 1)
                    # if c == 0 -> 1
                    # elif c % p^{e-1} == 0 -> p
                    # else let v = v_p(c) in [0, e-2] -> p^{e - v}
                    local_c = np.ones_like(c)
                    nz = c != 0
                    c_nz = c[nz]
                    v = np.zeros_like(c_nz)
                    tmp = c_nz.copy()
                    for _ in range(e - 1):
                        div = (tmp % p) == 0
                        if not np.any(div):
                            break
                        v[div] += 1
                        tmp[div] //= p
                    # if v == e - 1, local cond is p; else p^{e - v}
                    lc_nz = np.where(v >= e - 1, p, p ** (e - v))
                    local_c[nz] = lc_nz
                    cond *= local_c
        return cond

    def character_transform(self, values_on_coprime: np.ndarray) -> np.ndarray:
        """
        Given f(a) for a in self.coprime_a, compute
            F(chi) = sum_{(a,N)=1} f(a) chi(a)
        for all phi(N) characters chi mod N.
        Note: np.fft.fftn computes sum_x g[x] exp(-2pi i k.x / d), which corresponds
        to chi_k(a) = exp(-2pi i k.coords(a)/d) (just relabeling chi <-> chi_bar,
        preserving parity, conductor, principal character, and |F(chi)|^2).
        """
        if not self.dims:
            return np.array([values_on_coprime[0]], dtype=np.complex128)
        grid = np.zeros(self.phi_N, dtype=np.complex128)
        grid[self.flat_idx] = values_on_coprime
        grid = grid.reshape(self.dims)
        return np.fft.fftn(grid).ravel()

    def character_values_for_index(self, flat_k: int) -> np.ndarray:
        """Return chi(a) on self.coprime_a matching character_transform's indexing."""
        if not self.dims:
            return np.array([1.0 + 0.0j])
        k_vec = np.unravel_index(flat_k, self.dims)
        phase = np.zeros(len(self.coprime_a), dtype=np.float64)
        for axis, (d, kv) in enumerate(zip(self.dims, k_vec)):
            phase -= (kv * self.coords[:, axis]) / float(d)
        return np.exp(2j * np.pi * phase)


# ===========================================================================
# 3. Weight Families on (0, 1) and Exact Integrals
# ===========================================================================

def _eval_li_liu_bump(u):
    u = np.asarray(u, dtype=np.float64)
    x = 6.0 * (u - 0.5)
    out = np.zeros_like(u)
    m = np.abs(x) < 1.0
    xm = x[m]
    out[m] = np.exp(-xm * xm / (1.0 - xm * xm))
    return out


def _eval_flat4_6(u):
    u = np.asarray(u, dtype=np.float64)
    t = (4.0 * u * (1.0 - u)) ** 4
    return 1.0 - (1.0 - t) ** 6


def _eval_beta_m(u, m):
    u = np.asarray(u, dtype=np.float64)
    return (4.0 * u * (1.0 - u)) ** m


def _eval_beta_mz(u):
    """Exact mean-zero symmetric polynomial vanishing to order 5 at 0, 1, L2-normalized."""
    u = np.asarray(u, dtype=np.float64)
    t = 4.0 * u * (1.0 - u)
    raw = (t ** 5) * (1.0 - (13.0 / 12.0) * t)
    # I2 of raw = 0.001410234824413918... computed exactly below
    return raw / _BETA_MZ_NORM


def mellin_beta_single(s, m: int):
    """Exact Mellin transform of (4u(1-u))^m: 4^m * m! / prod_{j=0}^m (s + m + j)."""
    s = np.asarray(s, dtype=np.complex128)
    num = (4.0 ** m) * math.factorial(m)
    den = np.ones_like(s)
    for j in range(m + 1):
        den = den * (s + m + j)
    return num / den


_BETA_MZ_I2_RAW = (
    mellin_beta_single(1.0, 10).real
    - 2.0 * (13.0 / 12.0) * mellin_beta_single(1.0, 11).real
    + ((13.0 / 12.0) ** 2) * mellin_beta_single(1.0, 12).real
)
_BETA_MZ_NORM = math.sqrt(_BETA_MZ_I2_RAW)


def mellin_flat4_6(s):
    s = np.asarray(s, dtype=np.complex128)
    out = np.zeros_like(s)
    for k in range(1, 7):
        coeff = ((-1) ** (k + 1)) * comb(6, k)
        out = out + coeff * mellin_beta_single(s, 4 * k)
    return out


def mellin_beta_6(s):
    return mellin_beta_single(s, 6)


def mellin_beta_mz(s):
    return (mellin_beta_single(s, 5) - (13.0 / 12.0) * mellin_beta_single(s, 6)) / _BETA_MZ_NORM


WEIGHT_FAMILIES = {
    "flat_unit": lambda u: np.ones_like(np.asarray(u, dtype=np.float64)),
    "flat_smooth": _eval_flat4_6,
    "fejer_sin2": lambda u: np.sin(np.pi * np.asarray(u, dtype=np.float64)) ** 2,
    "sin4_bump": lambda u: np.sin(np.pi * np.asarray(u, dtype=np.float64)) ** 4,
    "beta_6": lambda u: _eval_beta_m(u, 6),
    "li_liu_bump": _eval_li_liu_bump,
    "mean_zero_sym": lambda u: np.cos(2.0 * np.pi * np.asarray(u, dtype=np.float64)),
    "beta_mz": _eval_beta_mz,
    "asymmetric_left": lambda u: np.where(
        np.asarray(u, dtype=np.float64) < 0.5,
        np.sin(2.0 * np.pi * np.asarray(u, dtype=np.float64)) ** 2,
        0.0,
    ),
    "antisymmetric": lambda u: np.sin(2.0 * np.pi * np.asarray(u, dtype=np.float64)),
}


def weight_integrals(phi_fn, n_quad: int = 400) -> dict:
    """Compute I1, I2, J = int phi(u)phi(1-u), kappa = I1^2/J, and Arch Hilbert integral."""
    # Split (0, 1) at 0.5 to handle piecewise weights (like asymmetric_left) cleanly
    gx, gw = np.polynomial.legendre.leggauss(n_quad // 2)
    u1 = 0.25 + 0.25 * gx
    w1 = 0.25 * gw
    u2 = 0.75 + 0.25 * gx
    w2 = 0.25 * gw
    u = np.concatenate([u1, u2])
    w = np.concatenate([w1, w2])

    p = phi_fn(u)
    pr = phi_fn(1.0 - u)
    I1 = float(np.sum(w * p))
    I2 = float(np.sum(w * p * p))
    J = float(np.sum(w * p * pr))
    kappa = (I1 * I1 / J) if abs(J) > 1e-14 else float("inf")

    # Archimedean Hilbert kernel integral int_0^1 int_0^1 phi(u)phi(v)/(u+v) du dv
    # Use 120-pt Gauss-Legendre on [0, 1] (no singularity at u+v=0 since phi vanishes or integrable)
    gx2, gw2 = np.polynomial.legendre.leggauss(120)
    ug = 0.5 + 0.5 * gx2
    wg = 0.5 * gw2
    pg = phi_fn(ug)
    arch = float(np.sum((wg * pg)[:, None] * (wg * pg)[None, :] / (ug[:, None] + ug[None, :])))
    return {
        "I1": I1,
        "I2": I2,
        "J": J,
        "kappa": kappa,
        "arch_hilbert": arch,
    }


def compute_spectral_quantities(grp: ModGroupCRT, lam: np.ndarray, phi_fn):
    """
    Compute exact arithmetic G(N), D(N), and spectral M_0(N), P_-(N), P_+^*(N), Delta_pm(N).
    """
    N = grp.N
    a = grp.coprime_a
    u = a / float(N)
    phi_vals = phi_fn(u)
    w_a = lam[a] * phi_vals / math.sqrt(N)

    # All character sums P_chi via fast FFT
    P_chi = grp.character_transform(w_a)
    abs2 = (P_chi.real ** 2) + (P_chi.imag ** 2)

    inv_half_phi = 2.0 / grp.phi_N
    M0 = inv_half_phi * float(abs2[0])
    P_minus = inv_half_phi * float(np.sum(abs2[grp.is_odd]))
    even_nonprin_mask = (~grp.is_odd) & (~grp.is_principal)
    P_plus_star = inv_half_phi * float(np.sum(abs2[even_nonprin_mask]))
    Delta_pm = P_minus - P_plus_star

    # Direct arithmetic D(N) and G(N)
    D_arith = float(np.sum(w_a ** 2))
    # Since coprime_a is sorted symmetrically (a <-> N - a), reverse gives N - a!
    w_rev = w_a[::-1]
    assert np.all(a + a[::-1] == N)
    G_arith = float(np.sum(w_a * w_rev))

    return {
        "N": N,
        "phi_N": grp.phi_N,
        "G": G_arith,
        "two_G": 2.0 * G_arith,
        "D": D_arith,
        "M0": M0,
        "P_minus": P_minus,
        "P_plus_star": P_plus_star,
        "Delta_pm": Delta_pm,
        "identity_err": abs(2.0 * G_arith - (M0 - Delta_pm)),
        "P_minus_err": abs(P_minus - (D_arith - G_arith)),
        "P_plus_star_err": abs(P_plus_star - (D_arith + G_arith - M0)),
        "ratio_Delta_M0": (Delta_pm / M0) if abs(M0) > 1e-14 else None,
        "safety_margin": M0 - Delta_pm,
        "rel_cancel_margin": (M0 - Delta_pm) / (P_minus + P_plus_star)
        if (P_minus + P_plus_star) > 1e-14
        else None,
        "P_chi": P_chi,
        "abs2": abs2,
    }


# ===========================================================================
# 4. Part 1: Exact Identities Verification
# ===========================================================================

def run_part1(lam_full: np.ndarray, grp_cache: dict) -> dict:
    print("\n=== PART 1: Exact Diagonal-Cancellation & Structural Identities ===")
    test_N = [10, 12, 14, 22, 26, 30, 60, 210, 256, 1006, 2310, 4096, 10000, 30030, 50026]
    test_weights = [
        "flat_unit",
        "fejer_sin2",
        "li_liu_bump",
        "mean_zero_sym",
        "asymmetric_left",
        "antisymmetric",
    ]

    max_id_err = 0.0
    max_pm_err = 0.0
    max_pp_err = 0.0
    max_cond_log_err = 0.0
    max_refl_err = 0.0
    max_asym_zero_err = 0.0
    sample_rows = []

    for N in test_N:
        grp = grp_cache.setdefault(N, ModGroupCRT(N))

        # Verify exact conductor-log parity identity:
        # sum_{odd} log q(chi) - sum_{even} log q(chi) = Lambda(N) + Lambda(N/2)
        log_q = np.log(grp.conductors.astype(np.float64))
        lhs_cond = float(np.sum(log_q[grp.is_odd]) - np.sum(log_q[~grp.is_odd]))
        rhs_cond = lam_single(N) + lam_single(N // 2)
        max_cond_log_err = max(max_cond_log_err, abs(lhs_cond - rhs_cond))

        for wname in test_weights:
            res = compute_spectral_quantities(grp, lam_full, WEIGHT_FAMILIES[wname])
            max_id_err = max(max_id_err, res["identity_err"])
            max_pm_err = max(max_pm_err, res["P_minus_err"])
            max_pp_err = max(max_pp_err, res["P_plus_star_err"])
            if wname == "asymmetric_left":
                max_asym_zero_err = max(max_asym_zero_err, abs(res["G"]), abs(res["Delta_pm"] - res["M0"]))
            if N in (30, 1006, 30030, 50026) and wname in ("flat_unit", "fejer_sin2", "li_liu_bump", "mean_zero_sym"):
                sample_rows.append({
                    "N": N,
                    "weight": wname,
                    "two_G": res["two_G"],
                    "M0": res["M0"],
                    "Delta_pm": res["Delta_pm"],
                    "D": res["D"],
                    "identity_err": res["identity_err"],
                })

        # Verify exact symmetric-reflection identity: P_chi(phi_s) = A_chi + chi(-1) B_chi
        # and sum_{even} |A_chi|^2 == sum_{odd} |A_chi|^2 identically!
        if N in (30, 256, 1006, 30030):
            a = grp.coprime_a
            u = a / float(N)
            psi_vals = np.where(u < 0.5, np.sin(2.0 * np.pi * u) ** 2, 0.0)
            wA = lam_full[a] * psi_vals / math.sqrt(N)
            # B_chi sums Lambda(N - n) chi(n) psi(n/N) over n < N/2
            wB = lam_full[N - a] * psi_vals / math.sqrt(N)
            A_chi = grp.character_transform(wA)
            B_chi = grp.character_transform(wB)
            chi_sign = np.where(grp.is_odd, -1.0, 1.0)
            # phi_s(u) = psi(u) + psi(1-u) = sin^2(2*pi*u) on all of (0,1)
            phi_s_vals = np.sin(2.0 * np.pi * u) ** 2
            P_sym = grp.character_transform(lam_full[a] * phi_s_vals / math.sqrt(N))
            err_decomp = float(np.max(np.abs(P_sym - (A_chi + chi_sign * B_chi))))
            A_abs2 = np.abs(A_chi) ** 2
            err_even_odd_A = float(abs(np.sum(A_abs2[~grp.is_odd]) - np.sum(A_abs2[grp.is_odd])))
            err_cross = float(
                abs(
                    (4.0 / grp.phi_N) * np.sum(np.real(A_chi * np.conj(B_chi)))
                    - 2.0 * float(np.sum((lam_full[a] * phi_s_vals / math.sqrt(N)) * (lam_full[N - a] * phi_s_vals / math.sqrt(N))))
                )
            )
            max_refl_err = max(max_refl_err, err_decomp, err_even_odd_A, err_cross)

    print(f"  Max |2G - (M0 - Delta_pm)| across {len(test_N)*len(test_weights)} tests: {max_id_err:.3e}")
    print(f"  Max |P_- - (D - G)|:          {max_pm_err:.3e}")
    print(f"  Max |P_+^* - (D + G - M0)|:   {max_pp_err:.3e}")
    print(f"  Max conductor-log parity err: {max_cond_log_err:.3e}")
    print(f"  Max sym-reflection err:       {max_refl_err:.3e}")
    print(f"  Max asymmetric-left G=0 err:  {max_asym_zero_err:.3e}")

    return {
        "tested_N": test_N,
        "tested_weights": test_weights,
        "max_identity_err": max_id_err,
        "max_P_minus_err": max_pm_err,
        "max_P_plus_star_err": max_pp_err,
        "max_conductor_log_parity_err": max_cond_log_err,
        "max_sym_reflection_err": max_refl_err,
        "max_asymmetric_left_err": max_asym_zero_err,
        "sample_rows": sample_rows,
    }


# ===========================================================================
# 5. Part 2: Weight Families, Sign-Flip Regime & Variational Optimization
# ===========================================================================

def run_part2(lam_full: np.ndarray, grp_cache: dict) -> dict:
    print("\n=== PART 2: Weight Families, Sign-Flip Regime & Variational Optimization ===")
    weight_meta = {name: weight_integrals(fn) for name, fn in WEIGHT_FAMILIES.items()}
    print("  Weight family integrals:")
    for name, wm in weight_meta.items():
        kap_str = f"{wm['kappa']:.5f}" if math.isfinite(wm["kappa"]) else "inf"
        print(
            f"    {name:16s}: I1={wm['I1']:+.5f}, I2={wm['I2']:.5f}, "
            f"J={wm['J']:+.5f}, kappa={kap_str:>8s}, Arch={wm['arch_hilbert']:.5f}"
        )

    moduli_spec = [
        ("2p", 202),
        ("2p", 1006),
        ("2p", 5006),
        ("2p", 20014),
        ("2p", 50026),
        ("2^k", 256),
        ("2^k", 1024),
        ("2^k", 4096),
        ("2^k", 16384),
        ("2^k", 32768),
        ("2^k", 65536),
        ("primorial", 30),
        ("primorial", 210),
        ("primorial", 2310),
        ("primorial", 30030),
        ("composite", 1000),
        ("composite", 10000),
        ("composite", 36000),
        ("composite", 50000),
    ]

    sweep_weights = [
        "flat_unit",
        "flat_smooth",
        "fejer_sin2",
        "sin4_bump",
        "beta_6",
        "li_liu_bump",
        "mean_zero_sym",
        "asymmetric_left",
        "antisymmetric",
    ]

    records = []
    for family, N in moduli_spec:
        grp = grp_cache.setdefault(N, ModGroupCRT(N))
        S_N = singular_series(N)
        r_star = rho_star(N)
        logN = math.log(N)
        for wname in sweep_weights:
            wm = weight_meta[wname]
            res = compute_spectral_quantities(grp, lam_full, WEIGHT_FAMILIES[wname])
            pred_M0 = (2.0 * N / grp.phi_N) * (wm["I1"] ** 2)
            pred_two_G = 2.0 * S_N * wm["J"]
            pred_Delta = pred_M0 - pred_two_G
            pred_ratio = (pred_Delta / pred_M0) if pred_M0 > 1e-12 else None
            pred_rel_margin = (S_N * wm["J"]) / (wm["I2"] * logN) if wm["I2"] > 0 else None
            records.append({
                "family": family,
                "N": N,
                "phi_N": grp.phi_N,
                "S_N": S_N,
                "rho_star": r_star,
                "weight": wname,
                "kappa": wm["kappa"] if math.isfinite(wm["kappa"]) else None,
                "M0": res["M0"],
                "Delta_pm": res["Delta_pm"],
                "two_G": res["two_G"],
                "P_minus": res["P_minus"],
                "P_plus_star": res["P_plus_star"],
                "D": res["D"],
                "ratio_Delta_M0": res["ratio_Delta_M0"],
                "rel_cancel_margin": res["rel_cancel_margin"],
                "pred_M0": pred_M0,
                "pred_Delta": pred_Delta,
                "pred_two_G": pred_two_G,
                "pred_ratio_Delta_M0": pred_ratio,
                "pred_rel_cancel_margin": pred_rel_margin,
            })

    # Print key showcase table at N=50026 (2p), N=65536 (2^16), N=30030 (primorial)
    print("\n  Showcase at N = 50026 (2*25013), 65536 (2^16), 30030 (primorial):")
    for rec in records:
        if rec["N"] in (50026, 65536, 30030) and rec["weight"] in (
            "flat_unit",
            "flat_smooth",
            "fejer_sin2",
            "sin4_bump",
            "li_liu_bump",
            "mean_zero_sym",
            "antisymmetric",
        ):
            rat_s = f"{rec['ratio_Delta_M0']:+8.4f}" if rec["ratio_Delta_M0"] is not None else "     N/A"
            prat_s = f"{rec['pred_ratio_Delta_M0']:+8.4f}" if rec["pred_ratio_Delta_M0"] is not None else "     N/A"
            print(
                f"    N={rec['N']:5d} ({rec['family']:9s}) {rec['weight']:14s} | "
                f"M0={rec['M0']:7.4f} Delta={rec['Delta_pm']:+8.4f} (pred {rec['pred_Delta']:+8.4f}) "
                f"D/M0={rat_s} (pred {prat_s}) rel_margin={rec['rel_cancel_margin']:+.5f}"
            )

    # Variational optimization 1: Sweep sin^{2m}(pi*u) for m = 0,1,2,3,5,10,20,40 at N=30030, 50026
    power_sweep = []
    for N in (30030, 50026):
        grp = grp_cache[N]
        S_N = singular_series(N)
        r_star = rho_star(N)
        for m in [0, 1, 2, 3, 5, 10, 20, 40]:
            fn = lambda u, mm=m: (np.sin(np.pi * np.asarray(u, dtype=np.float64)) ** (2 * mm))
            wm = weight_integrals(fn)
            res = compute_spectral_quantities(grp, lam_full, fn)
            power_sweep.append({
                "N": N,
                "m": m,
                "kappa": wm["kappa"],
                "rho_star": r_star,
                "M0": res["M0"],
                "Delta_pm": res["Delta_pm"],
                "two_G": res["two_G"],
                "ratio_Delta_M0": res["ratio_Delta_M0"],
                "pred_ratio_Delta_M0": 1.0 - r_star / wm["kappa"],
                "rel_cancel_margin": res["rel_cancel_margin"],
                "S_N_over_logN": S_N / math.log(N),
                "margin_norm_I2": res["two_G"] / wm["I2"],
            })

    print(f"\n  Power-bump sweep phi(u) = sin^(2m)(pi u) at N = 50026 (S(N)/log N = {singular_series(50026) / math.log(50026):.5f}):")
    for row in power_sweep:
        if row["N"] == 50026:
            print(
                f"    m={row['m']:2d}: kappa={row['kappa']:.5f}, Delta/M0={row['ratio_Delta_M0']:+9.4f} "
                f"(pred {row['pred_ratio_Delta_M0']:+9.4f}), 2G/I2={row['margin_norm_I2']:.4f}, "
                f"2G/(P_-+P_+^*)={row['rel_cancel_margin']:.5f}"
            )

    # Variational optimization 2: Fourier-cosine optimization at N = 30030 and N = 50026
    # Parameterize symmetric phi(u) = sum_{k=0}^5 c_k cos(2*pi*k*u) with sum c_k^2 * w_k = I2 = 1
    var_opt = []
    for N in (30030, 50026):
        grp = grp_cache[N]
        a = grp.coprime_a
        u = a / float(N)
        K = 5
        # Basis matrix B[k, i] = cos(2*pi*k*u_i) * Lambda(a_i)/sqrt(N)
        cos_basis = np.array([np.cos(2.0 * np.pi * k * u) for k in range(K + 1)])
        # Precompute character transforms of each basis vector!
        P_basis = np.array([grp.character_transform(lam_full[a] * cos_basis[k] / math.sqrt(N)) for k in range(K + 1)])
        # Exact quadratic form matrices:
        # M0(c) = c^T Q_M0 c, Delta(c) = c^T Q_Del c, Tot(c) = c^T Q_Tot c, TwoG(c) = c^T Q_2G c
        inv_half = 2.0 / grp.phi_N
        even_np = (~grp.is_odd) & (~grp.is_principal)
        P0 = P_basis[:, 0:1]
        Pm = P_basis[:, grp.is_odd]
        Pp = P_basis[:, even_np]
        Q_M0 = inv_half * np.real(P0 @ P0.conj().T)
        Q_Pm = inv_half * np.real(Pm @ Pm.conj().T)
        Q_Pp = inv_half * np.real(Pp @ Pp.conj().T)
        Q_Del = Q_Pm - Q_Pp
        Q_Tot = Q_Pm + Q_Pp
        Q_2G = Q_M0 - Q_Del
        # Exact L2 norm matrix on (0,1): diag(1, 1/2, 1/2, ..., 1/2)
        Q_I2 = np.diag([1.0] + [0.5] * K)

        # Generalized eigenvalue problem: maximize 2G / (P_- + P_+^*)
        # Solve Q_2G v = lambda Q_Tot v
        L_chol = np.linalg.cholesky(Q_Tot)
        Linv = np.linalg.inv(L_chol)
        M_gen = Linv @ Q_2G @ Linv.T
        evals, evecs = np.linalg.eigh(M_gen)
        best_idx = int(np.argmax(evals))
        best_rel_margin = float(evals[best_idx])
        best_c = Linv.T @ evecs[:, best_idx]
        best_c = best_c / math.sqrt(float(best_c @ Q_I2 @ best_c))
        if best_c[0] < 0:
            best_c = -best_c

        # Also maximize 2G / I2 over symmetric cosine basis
        L2_inv = np.diag([1.0] + [math.sqrt(2.0)] * K)
        evals2, _ = np.linalg.eigh(L2_inv @ Q_2G @ L2_inv)

        # Also optimize non-negative phi >= 0 (c_0 = 1, phi(u) >= 0 on grid) to minimize Delta_pm / M0
        u_grid = np.linspace(0.0, 1.0, 201)
        B_grid = np.array([np.cos(2.0 * np.pi * k * u_grid) for k in range(K + 1)])

        def obj_neg(c_rest):
            c = np.concatenate([[1.0], c_rest])
            vals = c @ B_grid
            pen = 1e4 * float(np.sum(np.minimum(vals, 0.0) ** 2))
            m0 = float(c @ Q_M0 @ c)
            dl = float(c @ Q_Del @ c)
            return dl / max(m0, 1e-12) + pen

        opt_res = minimize(obj_neg, np.zeros(K), method="BFGS")
        c_min = np.concatenate([[1.0], opt_res.x])
        # Shift slightly to guarantee strict non-negativity
        min_v = float(np.min(c_min @ B_grid))
        if min_v < 0:
            c_min[0] -= min_v
        c_min /= math.sqrt(float(c_min @ Q_I2 @ c_min))
        min_ratio_DM = float((c_min @ Q_Del @ c_min) / (c_min @ Q_M0 @ c_min))
        min_rel_margin = float((c_min @ Q_2G @ c_min) / (c_min @ Q_Tot @ c_min))

        S_N = singular_series(N)
        var_opt.append({
            "N": N,
            "S_N_over_logN": S_N / math.log(N),
            "flat_unit_rel_margin": float(Q_2G[0, 0] / Q_Tot[0, 0]),
            "max_sym_cosine_rel_margin": best_rel_margin,
            "max_sym_cosine_coeffs": [float(x) for x in best_c],
            "max_2G_over_I2_in_basis": float(np.max(evals2)),
            "two_S_N": 2.0 * S_N,
            "nonneg_min_Delta_over_M0": min_ratio_DM,
            "nonneg_min_rel_margin": min_rel_margin,
            "nonneg_coeffs": [float(x) for x in c_min],
        })
        print(
            f"  Variational opt at N={N}: max 2G/(P_-+P_+^*)={best_rel_margin:.5f} "
            f"(flat={Q_2G[0,0]/Q_Tot[0,0]:.5f}, S(N)/log N={S_N/math.log(N):.5f}); "
            f"min nonneg Delta/M0={min_ratio_DM:+.4f} (rel_margin={min_rel_margin:.5f})"
        )

    return {
        "weight_integrals": weight_meta,
        "sweep_records": records,
        "power_bump_sweep": power_sweep,
        "variational_opt": var_opt,
    }


# ===========================================================================
# 6. Part 3: Explicit Critical-Line Dirichlet L-Zero Decompositions
# ===========================================================================

def hurwitz_em(s_arr: np.ndarray, a_arr: np.ndarray, M: int = 70, K: int = 9) -> np.ndarray:
    """
    Vectorized Euler-Maclaurin evaluation of Hurwitz zeta(s, a) to ~1e-14 accuracy
    for |Im(s)| <= 100 and a in (0, 1].
    """
    s = s_arr[:, None]
    a = a_arr[None, :]
    out = np.zeros((len(s_arr), len(a_arr)), dtype=np.complex128)
    for m in range(M):
        out += np.exp(-s * np.log(m + a))
    Ma = M + a
    Ma_ms = np.exp(-s * np.log(Ma))
    out += Ma_ms * Ma / (s - 1.0) + 0.5 * Ma_ms
    B = bernoulli(2 * K)
    invMa2 = 1.0 / (Ma * Ma)
    term_s = s.copy()
    term_Ma = Ma_ms / Ma
    fact = 2.0
    for k in range(1, K + 1):
        if k > 1:
            term_s = term_s * (s + (2 * k - 3)) * (s + (2 * k - 2))
            term_Ma = term_Ma * invMa2
            fact *= (2 * k - 1) * (2 * k)
        out += (B[2 * k] / fact) * term_s * term_Ma
    return out


def compute_primitive_zeros_for_modulus(q: int, T: float = 80.0, dt: float = 0.04) -> dict:
    """
    Find all critical-line zeros |gamma| <= T of EVERY primitive Dirichlet character chi* mod q.
    Exploits chi_bar symmetry (zeros of chi_bar are -zeros of chi).
    Returns dict mapping canonical character tuple/key -> info dict.
    """
    grp = ModGroupCRT(q)
    prim_indices = np.nonzero(grp.conductors == q)[0]
    a_cop = grp.coprime_a
    a_frac = a_cop.astype(np.float64) / float(q)

    # Precompute Hurwitz zeta grid ONCE for this modulus q!
    ts = np.arange(-T, T + dt * 0.5, dt)
    s_grid = 0.5 + 1j * ts
    H_grid = hurwitz_em(s_grid, a_frac, M=75, K=9)
    q_ms = q ** (-s_grid)
    lg_even = np.imag(loggamma(0.5 * (0.5 + 1j * ts)))
    lg_odd = np.imag(loggamma(0.5 * (1.5 + 1j * ts)))

    # Precompute chi values on coprime_a for all primitive characters
    chi_table = {}
    for idx in prim_indices:
        chi_table[int(idx)] = grp.character_values_for_index(int(idx))

    # Pair up conjugates (chi and chi_bar) to halve root-finding work
    # In FFT coordinates, conjugate of multi-index k is (-k) mod dims
    results = {}
    visited = set()
    dims = grp.dims

    for idx in prim_indices:
        idx = int(idx)
        if idx in visited:
            continue
        k_vec = np.unravel_index(idx, dims)
        conj_vec = tuple((-kv) % d for kv, d in zip(k_vec, dims))
        conj_idx = int(np.ravel_multi_index(conj_vec, dims))
        visited.add(idx)
        visited.add(conj_idx)

        chi = chi_table[idx]
        parity = 1 if grp.is_odd[idx] else 0
        # Gauss sum tau(chi) = sum_{(a,q)=1} chi(a) e(a/q)
        tau = complex(np.sum(chi * np.exp(2j * np.pi * a_cop / float(q))))
        eps = tau / ((1j ** parity) * math.sqrt(q))
        omega = 0.5 * cmath.phase(eps)

        L_grid = q_ms * (H_grid @ chi)
        lg = lg_odd if parity == 1 else lg_even
        theta = -omega + 0.5 * ts * math.log(q / math.pi) + lg
        Z_grid = np.exp(1j * theta) * L_grid
        max_imag_Z = float(np.max(np.abs(Z_grid.imag)))
        Zr = Z_grid.real

        # Refine all sign-change zeros via Brent's method
        zeros = []
        # For real character (conj_idx == idx), only scan t >= 0 and mirror
        if conj_idx == idx:
            t_start_i = int(np.searchsorted(ts, 0.0))
            for i in range(t_start_i, len(ts) - 1):
                if Zr[i] == 0.0:
                    zeros.append(float(ts[i]))
                elif Zr[i] * Zr[i + 1] < 0.0:
                    def Z_single(t_val):
                        s1 = np.array([0.5 + 1j * t_val])
                        Lv = (q ** (-s1[0])) * (hurwitz_em(s1, a_frac, M=75, K=9)[0] @ chi)
                        th = -omega + 0.5 * t_val * math.log(q / math.pi) + loggamma(0.5 * (0.5 + parity + 1j * t_val)).imag
                        return (cmath.exp(1j * th) * Lv).real
                    z = brentq(Z_single, ts[i], ts[i + 1], xtol=1e-13)
                    zeros.append(float(z))
            pos_z = [z for z in zeros if z > 1e-10]
            zero_0 = [0.0] if any(abs(z) <= 1e-10 for z in zeros) else []
            all_zeros = np.array(sorted([-z for z in pos_z] + zero_0 + pos_z), dtype=np.float64)
        else:
            for i in range(len(ts) - 1):
                if Zr[i] == 0.0:
                    zeros.append(float(ts[i]))
                elif Zr[i] * Zr[i + 1] < 0.0:
                    def Z_single(t_val):
                        s1 = np.array([0.5 + 1j * t_val])
                        Lv = (q ** (-s1[0])) * (hurwitz_em(s1, a_frac, M=75, K=9)[0] @ chi)
                        th = -omega + 0.5 * t_val * math.log(q / math.pi) + loggamma(0.5 * (0.5 + parity + 1j * t_val)).imag
                        return (cmath.exp(1j * th) * Lv).real
                    z = brentq(Z_single, ts[i], ts[i + 1], xtol=1e-13)
                    zeros.append(float(z))
            all_zeros = np.array(zeros, dtype=np.float64)

        # Also evaluate L(1, chi) directly from Hurwitz / finite sum:
        # L(1, chi) = -(1/q) sum_{a=1}^{q-1} chi(a) digamma(a/q)
        L1 = complex(-(1.0 / q) * np.sum(chi * digamma(a_frac)))

        results[idx] = {
            "q": q,
            "idx": idx,
            "parity": parity,
            "chi_on_coprime": chi,
            "tau": tau,
            "eps": eps,
            "L1": L1,
            "zeros": all_zeros,
            "max_imag_Z": max_imag_Z,
            "is_real": (conj_idx == idx),
        }
        if conj_idx != idx:
            chi_bar = np.conj(chi)
            tau_bar = complex(np.sum(chi_bar * np.exp(2j * np.pi * a_cop / float(q))))
            eps_bar = tau_bar / ((1j ** parity) * math.sqrt(q))
            L1_bar = np.conj(L1)
            results[conj_idx] = {
                "q": q,
                "idx": conj_idx,
                "parity": parity,
                "chi_on_coprime": chi_bar,
                "tau": tau_bar,
                "eps": eps_bar,
                "L1": L1_bar,
                "zeros": np.sort(-all_zeros),
                "max_imag_Z": max_imag_Z,
                "is_real": False,
            }

    return results


def verify_zeros_with_mpmath(prim_db: dict) -> dict:
    """Spot-check computed zeros directly against mpmath.zeta(s, a/q)."""
    checks = []
    sample_qs = [3, 4, 5, 12, 15, 29, 60]
    max_L_at_zero = 0.0
    for q in sample_qs:
        grp = ModGroupCRT(q)
        a_cop = grp.coprime_a
        first_idx = next(iter(prim_db[q]))
        info = prim_db[q][first_idx]
        chi = info["chi_on_coprime"]
        # Pick the lowest positive zero
        pos = info["zeros"][info["zeros"] > 0]
        g0 = float(pos[0])
        s = mp.mpc(0.5, g0)
        L_mp = mp.power(q, -s) * sum(
            mp.mpc(chi[i].real, chi[i].imag) * mp.zeta(s, mp.mpf(int(a_cop[i])) / q)
            for i in range(len(a_cop))
        )
        abs_L = float(abs(L_mp))
        max_L_at_zero = max(max_L_at_zero, abs_L)
        checks.append({
            "q": q,
            "parity": info["parity"],
            "gamma_1": g0,
            "mpmath_abs_L": abs_L,
        })
    return {"max_mpmath_abs_L_at_zero": max_L_at_zero, "checks": checks}


def run_part3(lam_full: np.ndarray, grp_cache: dict) -> dict:
    print("\n=== PART 3: Explicit Critical-Line Dirichlet L-Zero Decompositions ===")
    t0 = time.time()
    moduli_N = [10, 12, 14, 22, 26, 30, 34, 46, 58, 60]

    # Collect all primitive conductors q > 1 dividing any N in moduli_N
    all_qs = set()
    for N in moduli_N:
        grp = grp_cache.setdefault(N, ModGroupCRT(N))
        for q in np.unique(grp.conductors):
            if q > 1:
                all_qs.add(int(q))
    all_qs = sorted(all_qs)
    print(f"  Primitive conductors q > 1 needed: {all_qs}")

    # Compute all zeros up to T = 80
    T_max = 80.0
    prim_db = {}
    max_imag_Z_all = 0.0
    total_zeros_found = 0
    for q in all_qs:
        res_q = compute_primitive_zeros_for_modulus(q, T=T_max, dt=0.04)
        prim_db[q] = res_q
        for info in res_q.values():
            max_imag_Z_all = max(max_imag_Z_all, info["max_imag_Z"])
            total_zeros_found += len(info["zeros"])

    mp_check = verify_zeros_with_mpmath(prim_db)
    print(
        f"  Found {total_zeros_found} zeros across {len(all_qs)} conductors (|gamma|<={T_max}) "
        f"in {time.time() - t0:.2f}s; max|Im Z|={max_imag_Z_all:.2e}; "
        f"mpmath max|L(1/2+i*gamma_1)|={mp_check['max_mpmath_abs_L_at_zero']:.2e}"
    )

    # Map each non-principal character of N to its primitive character in prim_db
    # Build lookup by chi values on coprime_a mod q
    prim_lookup = {}
    for q in all_qs:
        grp_q = ModGroupCRT(q)
        prim_lookup[q] = (grp_q.coprime_a, list(prim_db[q].values()))

    # Weights for explicit formula: flat4_6 (kappa=0.722), beta_6 (kappa=0.469), beta_mz (kappa=0)
    part3_weights = {
        "flat_smooth": (WEIGHT_FAMILIES["flat_smooth"], mellin_flat4_6, 3),  # poles at <= -4
        "beta_6": (WEIGHT_FAMILIES["beta_6"], mellin_beta_6, 5),            # poles at <= -6
        "beta_mz": (WEIGHT_FAMILIES["beta_mz"], mellin_beta_mz, 4),         # poles at <= -5
    }

    # Precompute Arch Hilbert integral and Re psi(1/4 + i*gamma/2) smooth integral for each weight
    smooth_diag_meta = {}
    gamma_grid = np.linspace(-80.0, 80.0, 16001)
    dg = gamma_grid[1] - gamma_grid[0]
    re_psi_0 = np.real(digamma(0.25 + 0.5j * gamma_grid)) / (2.0 * np.pi)
    re_psi_diff = 1.0 / (2.0 * np.cosh(np.pi * gamma_grid))
    for wname, (wfn, mfn, _) in part3_weights.items():
        wm = weight_integrals(wfn)
        m_vals2 = np.abs(mfn(0.5 + 1j * gamma_grid)) ** 2
        arch_spec = float(np.sum(m_vals2 * re_psi_diff) * dg)
        psi0_int = float(np.sum(m_vals2 * re_psi_0) * dg)
        smooth_diag_meta[wname] = {
            "I1": wm["I1"],
            "I2": wm["I2"],
            "J": wm["J"],
            "kappa": wm["kappa"],
            "arch_hilbert": wm["arch_hilbert"],
            "arch_spectral_check": arch_spec,
            "arch_identity_err": abs(wm["arch_hilbert"] - arch_spec),
            "psi0_int": psi0_int,
        }
        print(
            f"  Arch identity check ({wname:11s}): Hilbert={wm['arch_hilbert']:.8f}, "
            f"Spectral={arch_spec:.8f}, err={abs(wm['arch_hilbert'] - arch_spec):.2e}"
        )

    # Also measure lowest-zero statistics across all primitive characters (even vs odd)
    even_g1, odd_g1 = [], []
    even_cnt_T, odd_cnt_T = [], []
    for q in all_qs:
        for info in prim_db[q].values():
            g1 = float(np.min(np.abs(info["zeros"])))
            cnt = len(info["zeros"])
            if info["parity"] == 0:
                even_g1.append(g1)
                even_cnt_T.append(cnt)
            else:
                odd_g1.append(g1)
                odd_cnt_T.append(cnt)

    # Now evaluate the full explicit-formula decomposition for every N and weight
    decomp_rows = []
    eps_corr_rows = []

    for N in moduli_N:
        grp = grp_cache[N]
        N_primes = sorted(factorize(N).keys())
        a_N = grp.coprime_a

        # Match every non-principal character of N to its exact primitive info
        char_infos = []
        for idx in range(1, grp.phi_N):
            q = int(grp.conductors[idx])
            chi_N = grp.character_values_for_index(idx)
            # Match against prim_db[q]: chi_N(a) == chi*(a mod q) for all a coprime to N
            a_q, infos_q = prim_lookup[q]
            # Build map a_mod_q -> index in a_q
            aq_map = {int(v): i for i, v in enumerate(a_q)}
            sample_a = a_N[: min(12, len(a_N))]
            sample_pos = [aq_map[int(v % q)] for v in sample_a]
            matched = None
            for info in infos_q:
                if np.max(np.abs(chi_N[: len(sample_a)] - info["chi_on_coprime"][sample_pos])) < 1e-8:
                    matched = info
                    break
            assert matched is not None, f"Failed to match char idx={idx} (q={q}) for N={N}"
            char_infos.append((idx, grp.is_odd[idx], q, matched, aq_map))

        for wname, (wfn, mfn, max_triv_m) in part3_weights.items():
            # Direct arithmetic P_chi
            exact_res = compute_spectral_quantities(grp, lam_full, wfn)
            P_exact_all = exact_res["P_chi"]

            max_P_err = 0.0
            diag_zero_sum_odd = 0.0
            diag_zero_sum_even = 0.0
            offdiag_zero_sum_odd = 0.0
            offdiag_zero_sum_even = 0.0
            full_zero_abs2_odd = 0.0
            full_zero_abs2_even = 0.0
            triv_imprim_delta = 0.0

            abs2_odd_list, abs2_even_list = [], []
            re_eps_odd_list, re_eps_even_list = [], []
            g1_odd_list, g1_even_list = [], []

            for idx, is_odd, q, info, aq_map in char_infos:
                zeros = info["zeros"]
                parity = info["parity"]
                # Critical-line zero sum Z_chi = -sum_gamma mellin(1/2+i*gamma) * N^{i*gamma}
                terms = mfn(0.5 + 1j * zeros) * (N ** (1j * zeros))
                Z_chi = -complex(np.sum(terms))
                diag_part = float(np.sum(np.abs(terms) ** 2))
                full_z_abs2 = abs(Z_chi) ** 2
                offdiag_part = full_z_abs2 - diag_part

                # Trivial zeros strictly to the right of the first Mellin pole (Re s >= -max_triv_m)
                triv = 0.0 + 0.0j
                if parity == 0:
                    for m_t in range(0, max_triv_m + 1, 2):
                        triv -= (N ** (-m_t - 0.5)) * complex(mfn(-float(m_t)))
                else:
                    for m_t in range(1, max_triv_m + 1, 2):
                        triv -= (N ** (-m_t - 0.5)) * complex(mfn(-float(m_t)))

                # Imprimitive correction for primes p | N, p nmid q
                imprim = 0.0 + 0.0j
                chi_q = info["chi_on_coprime"]
                for p in N_primes:
                    if q % p == 0:
                        continue
                    lp = math.log(p)
                    pk = p
                    while pk < N:
                        cval = chi_q[aq_map[pk % q]]
                        imprim -= (lp / math.sqrt(N)) * cval * float(wfn(pk / float(N)))
                        pk *= p

                P_expl = Z_chi + triv + imprim
                P_ex = P_exact_all[idx]
                max_P_err = max(max_P_err, abs(P_ex - P_expl))

                abs2_ex = abs(P_ex) ** 2
                if is_odd:
                    diag_zero_sum_odd += diag_part
                    offdiag_zero_sum_odd += offdiag_part
                    full_zero_abs2_odd += full_z_abs2
                    triv_imprim_delta += (abs2_ex - full_z_abs2)
                    abs2_odd_list.append(abs2_ex)
                    re_eps_odd_list.append(info["eps"].real)
                    g1_odd_list.append(float(np.min(np.abs(zeros))))
                else:
                    diag_zero_sum_even += diag_part
                    offdiag_zero_sum_even += offdiag_part
                    full_zero_abs2_even += full_z_abs2
                    triv_imprim_delta -= (abs2_ex - full_z_abs2)
                    abs2_even_list.append(abs2_ex)
                    re_eps_even_list.append(info["eps"].real)
                    g1_even_list.append(float(np.min(np.abs(zeros))))

            scale = 2.0 / grp.phi_N
            D_diag_zeros = scale * (diag_zero_sum_odd - diag_zero_sum_even)
            D_offdiag_zeros = scale * (offdiag_zero_sum_odd - offdiag_zero_sum_even)
            D_full_zeros = scale * (full_zero_abs2_odd - full_zero_abs2_even)
            D_triv_imprim = scale * triv_imprim_delta

            # Exact smooth Archimedean + finite-N conductor/count prediction for D_diag_zeros
            sm = smooth_diag_meta[wname]
            D_smooth_diag = sm["arch_hilbert"] + scale * (
                (lam_single(N) + lam_single(N // 2) - math.log(math.pi)) * sm["I2"] + sm["psi0_int"]
            )

            decomp_rows.append({
                "N": N,
                "phi_N": grp.phi_N,
                "weight": wname,
                "Delta_pm_exact": exact_res["Delta_pm"],
                "M0": exact_res["M0"],
                "two_G": exact_res["two_G"],
                "max_P_chi_explicit_err": max_P_err,
                "Delta_full_zeros": D_full_zeros,
                "Delta_diag_zeros": D_diag_zeros,
                "Delta_offdiag_zeros": D_offdiag_zeros,
                "Delta_triv_imprim": D_triv_imprim,
                "Delta_Arch_limit": sm["arch_hilbert"],
                "Delta_smooth_diag_finiteN": D_smooth_diag,
            })

            # Record root-number & lowest-zero correlation for beta_6 at larger moderate N
            if wname == "beta_6" and N in (26, 34, 46, 58, 60):
                corr_eps_odd = (
                    float(np.corrcoef(abs2_odd_list, re_eps_odd_list)[0, 1])
                    if np.std(re_eps_odd_list) > 1e-9
                    else 0.0
                )
                corr_eps_even = (
                    float(np.corrcoef(abs2_even_list, re_eps_even_list)[0, 1])
                    if np.std(re_eps_even_list) > 1e-9
                    else 0.0
                )
                corr_g1_odd = float(np.corrcoef(abs2_odd_list, g1_odd_list)[0, 1])
                corr_g1_even = float(np.corrcoef(abs2_even_list, g1_even_list)[0, 1])
                eps_corr_rows.append({
                    "N": N,
                    "corr_abs2_Re_eps_odd": corr_eps_odd,
                    "corr_abs2_Re_eps_even": corr_eps_even,
                    "corr_abs2_g1_odd": corr_g1_odd,
                    "corr_abs2_g1_even": corr_g1_even,
                    "mean_g1_odd": float(np.mean(g1_odd_list)),
                    "mean_g1_even": float(np.mean(g1_even_list)),
                })

    print(
        f"\n  Explicit zero-sum decomposition of Delta_pm(N) for beta_6 "
        f"(kappa={smooth_diag_meta['beta_6']['kappa']:.3f}, Arch={smooth_diag_meta['beta_6']['arch_hilbert']:.5f}):"
    )
    for row in decomp_rows:
        if row["weight"] == "beta_6":
            print(
                f"    N={row['N']:2d} (phi={row['phi_N']:2d}): exact={row['Delta_pm_exact']:+.5f}, "
                f"zeros={row['Delta_full_zeros']:+.5f} [diag={row['Delta_diag_zeros']:+.5f} "
                f"(smooth={row['Delta_smooth_diag_finiteN']:+.5f}), offdiag={row['Delta_offdiag_zeros']:+.5f}], "
                f"triv+imp={row['Delta_triv_imprim']:+.5f}, max|P-P_expl|={row['max_P_chi_explicit_err']:.2e}"
            )

    print(
        f"\n  Explicit zero-sum decomposition of Delta_pm(N) for flat_smooth "
        f"(kappa={smooth_diag_meta['flat_smooth']['kappa']:.3f}, Arch={smooth_diag_meta['flat_smooth']['arch_hilbert']:.5f}):"
    )
    for row in decomp_rows:
        if row["weight"] == "flat_smooth":
            print(
                f"    N={row['N']:2d} (phi={row['phi_N']:2d}): exact={row['Delta_pm_exact']:+.5f}, "
                f"zeros={row['Delta_full_zeros']:+.5f} [diag={row['Delta_diag_zeros']:+.5f} "
                f"(smooth={row['Delta_smooth_diag_finiteN']:+.5f}), offdiag={row['Delta_offdiag_zeros']:+.5f}], "
                f"triv+imp={row['Delta_triv_imprim']:+.5f}, max|P-P_expl|={row['max_P_chi_explicit_err']:.2e}"
            )

    return {
        "T_max": T_max,
        "conductors_computed": all_qs,
        "total_zeros_found": total_zeros_found,
        "max_imag_Z_all": max_imag_Z_all,
        "mpmath_verification": mp_check,
        "smooth_diag_meta": smooth_diag_meta,
        "lowest_zero_stats": {
            "n_even_prim": len(even_g1),
            "n_odd_prim": len(odd_g1),
            "mean_g1_even": float(np.mean(even_g1)),
            "mean_g1_odd": float(np.mean(odd_g1)),
            "median_g1_even": float(np.median(even_g1)),
            "median_g1_odd": float(np.median(odd_g1)),
            "mean_count_T80_even": float(np.mean(even_cnt_T)),
            "mean_count_T80_odd": float(np.mean(odd_cnt_T)),
        },
        "decomposition_rows": decomp_rows,
        "root_number_and_g1_correlations": eps_corr_rows,
    }


# ===========================================================================
# 7. Part 4: Four Creative Variations & Barrier Diagnostics
# ===========================================================================

def mobius_array(limit: int) -> np.ndarray:
    mu = np.ones(limit + 1, dtype=np.int64)
    mu[0] = 0
    is_prime = np.ones(limit + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, limit + 1):
        if is_prime[p]:
            mu[p::p] *= -1
            p2 = p * p
            if p2 <= limit:
                mu[p2::p2] = 0
                is_prime[p2::p] = False
    return mu


def run_part4(lam_full: np.ndarray, grp_cache: dict) -> dict:
    print("\n=== PART 4: Creative Variations & Exact Barrier Diagnostics ===")

    # -----------------------------------------------------------------------
    # Variation 1: Mollified Character Sums M_chi P_chi
    # -----------------------------------------------------------------------
    print("\n  [V1] Mollified character sums M_chi * P_chi:")
    mu = mobius_array(500)
    mollifier_rows = []
    for N in (20014, 30030):
        grp = grp_cache.setdefault(N, ModGroupCRT(N))
        a = grp.coprime_a
        u = a / float(N)
        phi_fn = WEIGHT_FAMILIES["beta_6"]
        res_base = compute_spectral_quantities(grp, lam_full, phi_fn)
        P_chi = res_base["P_chi"]
        even_np = (~grp.is_odd) & (~grp.is_principal)
        inv_half = 2.0 / grp.phi_N

        # Baseline (D=1)
        mollifier_rows.append({
            "N": N,
            "mollifier": "none (D=1)",
            "D": 1,
            "M0_mol": res_base["M0"],
            "Delta_mol": res_base["Delta_pm"],
            "two_G_mol": res_base["M0"] - res_base["Delta_pm"],
            "Tot_mol": res_base["P_minus"] + res_base["P_plus_star"],
            "rel_margin_mol": res_base["rel_cancel_margin"],
            "goldbach_diag_share": 1.0,
            "sum_cd2": 1.0,
        })

        for mtype in ("mu_over_d", "one_over_d", "selberg_half"):
            for D_len in (5, 20, 100):
                # Build c_d supported on 1 <= d <= D_len, (d, N) = 1
                c_vec = np.zeros(len(a), dtype=np.float64)
                sum_cd2 = 0.0
                for d in range(1, D_len + 1):
                    if math.gcd(d, N) != 1:
                        continue
                    if mtype == "mu_over_d":
                        cd = mu[d] / float(d)
                    elif mtype == "one_over_d":
                        cd = 1.0 / float(d)
                    else:
                        cd = (mu[d] / math.sqrt(d)) * (math.log(D_len / float(d)) / math.log(D_len))
                    sum_cd2 += cd * cd
                    # Place cd at position of d in coprime_a
                    pos = int(np.searchsorted(a, d))
                    if pos < len(a) and a[pos] == d:
                        c_vec[pos] = cd
                M_chi = grp.character_transform(c_vec)
                MP = M_chi * P_chi
                abs2_m = (MP.real ** 2) + (MP.imag ** 2)
                M0_m = inv_half * float(abs2_m[0])
                Pm_m = inv_half * float(np.sum(abs2_m[grp.is_odd]))
                Pp_m = inv_half * float(np.sum(abs2_m[even_np]))
                Del_m = Pm_m - Pp_m
                twoG_m = M0_m - Del_m
                Tot_m = Pm_m + Pp_m
                # Pure Goldbach diagonal contribution d1 = d2, n1 + n2 = N is sum_cd2 * 2 G(N)
                pure_goldbach = sum_cd2 * res_base["two_G"]
                share = pure_goldbach / twoG_m if abs(twoG_m) > 1e-12 else 0.0
                mollifier_rows.append({
                    "N": N,
                    "mollifier": mtype,
                    "D": D_len,
                    "M0_mol": M0_m,
                    "Delta_mol": Del_m,
                    "two_G_mol": twoG_m,
                    "Tot_mol": Tot_m,
                    "rel_margin_mol": twoG_m / Tot_m if Tot_m > 1e-12 else None,
                    "pure_goldbach_part": pure_goldbach,
                    "non_goldbach_contamination": twoG_m - pure_goldbach,
                    "goldbach_diag_share": share,
                    "sum_cd2": sum_cd2,
                })
                if N == 30030 and D_len in (5, 100):
                    print(
                        f"    N={N} {mtype:13s} D={D_len:3d}: twoG_mol={twoG_m:+.4f} "
                        f"(pure Goldbach={pure_goldbach:+.4f}, contam={twoG_m-pure_goldbach:+.4f}), "
                        f"Tot_mol={Tot_m:.4f}, rel_margin={twoG_m/Tot_m:+.5f}"
                    )

    # -----------------------------------------------------------------------
    # Variation 2: Multi-Modulus & Conductor-Stratified Combinations (d | N)
    # -----------------------------------------------------------------------
    print("\n  [V2] Conductor stratification & reduced-modulus windowing at N = 30030:")
    N_comp = 30030
    grp_c = grp_cache[N_comp]
    res_c = compute_spectral_quantities(grp_c, lam_full, WEIGHT_FAMILIES["beta_6"])
    abs2_c = res_c["abs2"]
    inv_half_c = 2.0 / grp_c.phi_N

    # (a) Conductor stratification of Delta_pm(30030) and Tot(30030)
    unique_qs = sorted(int(q) for q in np.unique(grp_c.conductors) if q > 1)
    cond_strat = []
    # Group by number of prime factors / size bands AND list top conductors
    cum_delta = 0.0
    cum_tot = 0.0
    for q in unique_qs:
        mq = grp_c.conductors == q
        odd_q = mq & grp_c.is_odd
        even_q = mq & (~grp_c.is_odd)
        n_q = int(np.sum(mq))
        pm_q = inv_half_c * float(np.sum(abs2_c[odd_q]))
        pp_q = inv_half_c * float(np.sum(abs2_c[even_q]))
        del_q = pm_q - pp_q
        tot_q = pm_q + pp_q
        cum_delta += del_q
        cum_tot += tot_q
        cond_strat.append({
            "q": q,
            "phi_star_q": n_q,
            "Delta_q": del_q,
            "Tot_q": tot_q,
            "ratio_Delta_Tot_q": del_q / tot_q if tot_q > 1e-14 else 0.0,
        })

    # Summarize conductor strata by q <= 100, 100 < q <= 1000, 1000 < q <= 5000, q > 5000
    strata_summary = []
    bands = [(2, 100), (101, 1000), (1001, 5000), (5001, 30030)]
    for lo_q, hi_q in bands:
        sub = [r for r in cond_strat if lo_q <= r["q"] <= hi_q]
        d_sum = sum(r["Delta_q"] for r in sub)
        t_sum = sum(r["Tot_q"] for r in sub)
        n_sum = sum(r["phi_star_q"] for r in sub)
        strata_summary.append({
            "band": f"[{lo_q}, {hi_q}]",
            "n_chars": n_sum,
            "share_chars": n_sum / (grp_c.phi_N - 1),
            "Delta_sum": d_sum,
            "Tot_sum": t_sum,
            "share_Delta": d_sum / res_c["Delta_pm"],
            "share_Tot": t_sum / (res_c["P_minus"] + res_c["P_plus_star"]),
        })
        print(
            f"    Conductor band {lo_q:5d}..{hi_q:5d}: chars={n_sum:4d} ({100*n_sum/(grp_c.phi_N-1):5.1f}%), "
            f"Delta={d_sum:+.5f} ({100*d_sum/res_c['Delta_pm']:5.1f}%), "
            f"Tot={t_sum:.4f} ({100*t_sum/(res_c['P_minus']+res_c['P_plus_star']):5.1f}%)"
        )

    # (b) Reduced-modulus windowing: d | N = 30030 with supp(phi) in (1/2 - d/(2N), 1/2 + d/(2N))
    reduced_mod_rows = []
    S_30030 = singular_series(N_comp)
    for m_red in (1, 2, 3, 5, 6, 10, 15, 30):
        d = N_comp // m_red
        if d < 4:
            continue
        grp_d = grp_cache.setdefault(d, ModGroupCRT(d))
        half_w = d / (2.0 * N_comp)
        lo_u = 0.5 - half_w
        hi_u = 0.5 + half_w

        # Smooth sin^4 window strictly inside (lo_u, hi_u)
        def win_phi(u, lo=lo_u, hi=hi_u):
            u = np.asarray(u, dtype=np.float64)
            t = (u - lo) / (hi - lo)
            return np.where((t > 0.0) & (t < 1.0), np.sin(np.pi * t) ** 4, 0.0)

        # Evaluate P_chi^(d) by folding coprime n in (lo_u*N, hi_u*N) mod d!
        n_lo = int(math.floor(lo_u * N_comp)) + 1
        n_hi = int(math.ceil(hi_u * N_comp)) - 1
        n_arr = np.arange(n_lo, n_hi + 1, dtype=np.int64)
        # Keep (n, d) = 1
        cop_mask = np.array([math.gcd(int(n), d) == 1 for n in n_arr], dtype=bool)
        n_cop = n_arr[cop_mask]
        w_n = lam_full[n_cop] * win_phi(n_cop / float(N_comp)) / math.sqrt(N_comp)

        # Accumulate into residue classes mod d (each residue appears AT MOST ONCE since width < d!)
        d_map = {int(v): i for i, v in enumerate(grp_d.coprime_a)}
        f_d = np.zeros(grp_d.phi_N, dtype=np.float64)
        for nv, wv in zip(n_cop, w_n):
            f_d[d_map[int(nv % d)]] += wv

        Pd = grp_d.character_transform(f_d)
        abs2_d = (Pd.real ** 2) + (Pd.imag ** 2)
        inv_half_d = 2.0 / grp_d.phi_N
        M0_d = inv_half_d * float(abs2_d[0])
        Pm_d = inv_half_d * float(np.sum(abs2_d[grp_d.is_odd]))
        Pp_d = inv_half_d * float(np.sum(abs2_d[(~grp_d.is_odd) & (~grp_d.is_principal)]))
        Del_d = Pm_d - Pp_d
        twoG_spec = M0_d - Del_d

        # Exact direct Goldbach sum for (n, d) = 1
        G_direct = float(np.sum(w_n * (lam_full[N_comp - n_cop] * win_phi((N_comp - n_cop) / float(N_comp)) / math.sqrt(N_comp))))
        # Exact I2 of win_phi
        I2_win = (35.0 / 128.0) * (hi_u - lo_u)
        reduced_mod_rows.append({
            "N": N_comp,
            "m_factor": m_red,
            "d": d,
            "phi_d": grp_d.phi_N,
            "window_width": hi_u - lo_u,
            "twoG_direct": 2.0 * G_direct,
            "twoG_spectral": twoG_spec,
            "exact_isolation_err": abs(2.0 * G_direct - twoG_spec),
            "M0_d": M0_d,
            "Delta_d": Del_d,
            "Tot_d": Pm_d + Pp_d,
            "rel_margin_d": twoG_spec / (Pm_d + Pp_d),
            "S_N_over_logN": S_30030 / math.log(N_comp),
            "twoG_over_I2": twoG_spec / I2_win,
        })
        print(
            f"    d={d:5d} (N/{m_red:2d}, phi(d)={grp_d.phi_N:4d}): "
            f"isolation_err={abs(2*G_direct-twoG_spec):.2e}, "
            f"2G/I2={twoG_spec/I2_win:.3f} (2S(N)={2*S_30030:.3f}), "
            f"rel_margin={twoG_spec/(Pm_d+Pp_d):.5f} (S/logN={S_30030/math.log(N_comp):.5f})"
        )

    # -----------------------------------------------------------------------
    # Variation 3: Exact Gauss-Sum Major-Arc / Minor-Arc Decomposition of Delta_pm(2p)
    # -----------------------------------------------------------------------
    print("\n  [V3] Exact Gauss-sum duality & major/minor-arc decomposition for N = 2p:")
    gauss_rows = []
    for p in (10007, 25013):
        N = 2 * p
        grp = grp_cache.setdefault(N, ModGroupCRT(N))
        a_cop = grp.coprime_a  # odd integers in (0, 2p) not equal to p
        for wname in ("flat_unit", "beta_6", "mean_zero_sym"):
            phi_fn = WEIGHT_FAMILIES[wname]
            res = compute_spectral_quantities(grp, lam_full, phi_fn)
            wm = weight_integrals(phi_fn)

            # Build additive vector g[r] = sum_{n < 2p, (n,2p)=1, n == r mod p} Lambda(n) phi(n/2p) / sqrt(2p)
            g = np.zeros(p, dtype=np.float64)
            w_vals = lam_full[a_cop] * phi_fn(a_cop / float(N)) / math.sqrt(N)
            np.add.at(g, a_cop % p, w_vals)
            # E(a/p) = sum_r g[r] exp(2*pi*i*a*r/p) = p * ifft(g) = conj(fft(g))
            E_vals = np.conj(np.fft.fft(g))
            E_nz = E_vals[1:]

            # Check exact Gauss-sum duality identities:
            # Delta_pm(2p) = M0(2p)/p - (2/p) sum_{a=1}^{p-1} E(a/p)^2
            # P_- + P_+^*  = (2/p) sum_{a=1}^{p-1} |E(a/p)|^2 - M0(2p)/p
            Delta_gauss = res["M0"] / float(p) - (2.0 / p) * float(np.sum(np.real(E_nz ** 2)))
            Tot_gauss = (2.0 / p) * float(np.sum(np.abs(E_nz) ** 2)) - res["M0"] / float(p)
            err_Delta_gauss = abs(res["Delta_pm"] - Delta_gauss)
            err_Tot_gauss = abs((res["P_minus"] + res["P_plus_star"]) - Tot_gauss)

            # Separate major arcs q <= Q (Q = 15, arc half-width B = 15) from minor arcs
            Q_maj = 15
            B_maj = 15
            is_q12 = np.zeros(p, dtype=bool)
            is_maj = np.zeros(p, dtype=bool)
            for q_arc in range(1, Q_maj + 1):
                for r_arc in range(q_arc):
                    if math.gcd(r_arc, q_arc) != 1:
                        continue
                    center = int(round(r_arc * p / float(q_arc))) % p
                    for shift in range(-B_maj, B_maj + 1):
                        idx_a = (center + shift) % p
                        if idx_a != 0:
                            is_maj[idx_a] = True
                            if q_arc <= 2:
                                is_q12[idx_a] = True

            is_q12_nz = is_q12[1:]
            is_maj_nz = is_maj[1:]
            is_min_nz = ~is_maj_nz

            q12_sq = (2.0 / p) * float(np.sum(np.real(E_nz[is_q12_nz] ** 2)))
            maj_sq = (2.0 / p) * float(np.sum(np.real(E_nz[is_maj_nz] ** 2)))
            min_sq = (2.0 / p) * float(np.sum(np.real(E_nz[is_min_nz] ** 2)))
            maj_l2 = (2.0 / p) * float(np.sum(np.abs(E_nz[is_maj_nz]) ** 2))
            min_l2 = (2.0 / p) * float(np.sum(np.abs(E_nz[is_min_nz]) ** 2))

            pred_q12 = 4.0 * (wm["J"] - wm["I1"] ** 2)
            pred_maj = 2.0 * singular_series(N) * wm["J"] - 4.0 * (wm["I1"] ** 2)

            gauss_rows.append({
                "N": N,
                "p": p,
                "weight": wname,
                "Delta_pm": res["Delta_pm"],
                "err_Delta_gauss": err_Delta_gauss,
                "err_Tot_gauss": err_Tot_gauss,
                "neg_Delta_total": -res["Delta_pm"] + res["M0"] / p,
                "q12_major_sq": q12_sq,
                "pred_q12_major_sq": pred_q12,
                "all_major_sq": maj_sq,
                "pred_all_major_sq": pred_maj,
                "minor_sq": min_sq,
                "major_L2": maj_l2,
                "minor_L2": min_l2,
                "minor_frac_L2": min_l2 / (maj_l2 + min_l2),
                "minor_L2_over_2G": min_l2 / res["two_G"],
            })
            print(
                f"    N={N} {wname:13s}: gauss_err={err_Delta_gauss:.2e} | "
                f"q1,2_sq={q12_sq:+.4f} (pred {pred_q12:+.4f}), "
                f"maj_sq={maj_sq:+.4f} (pred {pred_maj:+.4f}), "
                f"min_sq={min_sq:+.4f} vs min_L2={min_l2:.4f} ({100*min_l2/(maj_l2+min_l2):.1f}% of L2)"
            )

    # -----------------------------------------------------------------------
    # Variation 4: Bulk vs Tail Distribution & 4th-Moment Parity Asymmetry
    # -----------------------------------------------------------------------
    print("\n  [V4] Bulk vs tail distribution of |P_chi|^2 (even vs odd) & 4th-moment parity:")
    dist_rows = []
    for N in (30030, 50026, 65536):
        grp = grp_cache[N]
        for wname in ("flat_unit", "beta_6", "mean_zero_sym"):
            res = compute_spectral_quantities(grp, lam_full, WEIGHT_FAMILIES[wname])
            abs2 = res["abs2"]
            odd_v = abs2[grp.is_odd]
            even_v = abs2[(~grp.is_odd) & (~grp.is_principal)]
            # Normalized by D(N) so exponential(1) distribution has mean 1, median ln(2)=0.6931, std 1
            D = res["D"]
            o_n = odd_v / D
            e_n = even_v / D
            # 4th moment parity difference
            m4_odd = float(np.mean(odd_v ** 2))
            m4_even = float(np.mean(even_v ** 2))
            dist_rows.append({
                "N": N,
                "weight": wname,
                "mean_odd": float(np.mean(odd_v)),
                "mean_even_np": float(np.mean(even_v)),
                "median_odd": float(np.median(odd_v)),
                "median_even_np": float(np.median(even_v)),
                "median_diff_odd_minus_even": float(np.median(odd_v) - np.median(even_v)),
                "mean_diff_odd_minus_even": float(np.mean(odd_v) - np.mean(even_v)),
                "q90_diff": float(np.quantile(odd_v, 0.9) - np.quantile(even_v, 0.9)),
                "max_odd_over_D": float(np.max(o_n)),
                "max_even_over_D": float(np.max(e_n)),
                "std_odd_over_D": float(np.std(o_n)),
                "std_even_over_D": float(np.std(e_n)),
                "fourth_mom_odd": m4_odd,
                "fourth_mom_even_np": m4_even,
                "fourth_mom_rel_diff": (m4_odd - m4_even) / (0.5 * (m4_odd + m4_even)),
            })
            if N in (30030, 50026) and wname in ("flat_unit", "beta_6"):
                print(
                    f"    N={N} {wname:10s}: mean(O-E)={np.mean(odd_v)-np.mean(even_v):+.4f}, "
                    f"med(O-E)={np.median(odd_v)-np.median(even_v):+.4f}, "
                    f"std/D=(O:{np.std(o_n):.3f}, E:{np.std(e_n):.3f}), "
                    f"max/D=(O:{np.max(o_n):.2f}, E:{np.max(e_n):.2f}), "
                    f"4th_mom_rel_diff={(m4_odd-m4_even)/(0.5*(m4_odd+m4_even)):+.4f}"
                )

    # -----------------------------------------------------------------------
    # Variation 5: Large-N Root-Number Independence & Primorial M0 > D Crossover
    # -----------------------------------------------------------------------
    print("\n  [V5] Large-N root-number independence & primorial M0 > D Mertens crossover:")
    root_indep_rows = []
    for p in (2503, 10007, 25013):
        N = 2 * p
        grp = grp_cache[N]
        e_vec = np.exp(2j * np.pi * (grp.coprime_a % p) / float(p))
        tau_all = grp.character_transform(e_vec)
        err_tau = float(np.max(np.abs(np.abs(tau_all[1:]) - math.sqrt(p))))
        i_pow = np.where(grp.is_odd, 1j, 1.0 + 0j)
        eps_all = tau_all / (i_pow * math.sqrt(p))
        odd_m = grp.is_odd
        even_m = (~grp.is_odd) & (~grp.is_principal)
        for wname in ("flat_unit", "beta_6", "mean_zero_sym"):
            res = compute_spectral_quantities(grp, lam_full, WEIGHT_FAMILIES[wname])
            abs2 = res["abs2"]
            c_odd = float(np.corrcoef(abs2[odd_m], eps_all[odd_m].real)[0, 1])
            c_even = float(np.corrcoef(abs2[even_m], eps_all[even_m].real)[0, 1])
            root_indep_rows.append({
                "N": N,
                "p": p,
                "weight": wname,
                "max_tau_norm_err": err_tau,
                "corr_abs2_Re_eps_odd": c_odd,
                "corr_abs2_Re_eps_even": c_even,
                "std_err_indep_pairs": 1.0 / math.sqrt((p - 1) / 4.0),
            })
        print(
            f"    N={N:5d} (|tau|-sqrt(p)={err_tau:.1e}): beta_6 corr(|P|^2, Re eps) = "
            f"(O:{root_indep_rows[-2]['corr_abs2_Re_eps_odd']:+.4f}, "
            f"E:{root_indep_rows[-2]['corr_abs2_Re_eps_even']:+.4f}), SE={1.0/math.sqrt((p-1)/4.0):.4f}"
        )

    lam_510k = von_mangoldt_array(510510)
    primorial_crossover = []
    for N_pr in (30, 210, 2310, 30030, 510510):
        phi_pr = euler_phi(N_pr)
        a_all = np.arange(1, N_pr, dtype=np.int64)
        cop = np.ones(N_pr - 1, dtype=bool)
        for pr in factorize(N_pr):
            cop[pr - 1 :: pr] = False
        a_cop = a_all[cop]
        w = lam_510k[a_cop] / math.sqrt(N_pr)
        P0 = float(np.sum(w))
        M0 = (2.0 / phi_pr) * (P0 * P0)
        D_v = float(np.sum(w * w))
        G_v = float(np.sum(w * w[::-1]))
        Del_v = M0 - 2.0 * G_v
        Tot_v = 2.0 * D_v - M0
        primorial_crossover.append({
            "N": N_pr,
            "phi_N": phi_pr,
            "logN": math.log(N_pr),
            "two_N_over_phi": 2.0 * N_pr / phi_pr,
            "M0": M0,
            "D": D_v,
            "two_G": 2.0 * G_v,
            "Delta_pm": Del_v,
            "Tot": Tot_v,
            "M0_gt_D_trivial_L2_proves_G_pos": bool(M0 > D_v),
            "rel_margin": (2.0 * G_v) / Tot_v,
            "S_N_over_logN": singular_series(N_pr) / math.log(N_pr),
        })
        print(
            f"    Primorial N={N_pr:6d}: M0={M0:7.4f} vs D={D_v:7.4f} "
            f"(M0>D? {str(M0>D_v):5s}), 2G/(2D-M0)={2*G_v/Tot_v:.4f}"
        )

    return {
        "v1_mollifiers": mollifier_rows,
        "v2_conductor_strata_30030": strata_summary,
        "v2_conductor_top_q_30030": sorted(cond_strat, key=lambda r: abs(r["Delta_q"]), reverse=True)[:10],
        "v2_reduced_modulus_30030": reduced_mod_rows,
        "v3_gauss_sum_duality": gauss_rows,
        "v4_spectral_distribution": dist_rows,
        "v5_large_N_root_number_independence": root_indep_rows,
        "v5_primorial_mertens_crossover": primorial_crossover,
    }


# ===========================================================================
# Main Entrypoint
# ===========================================================================

def main():
    t_start = time.time()
    print(f"Twin prime constant C2 = {C2_CONST:.15f}")
    max_N = 65536
    lam_full = von_mangoldt_array(max_N)
    grp_cache = {}

    part1 = run_part1(lam_full, grp_cache)
    part2 = run_part2(lam_full, grp_cache)
    part3 = run_part3(lam_full, grp_cache)
    part4 = run_part4(lam_full, grp_cache)

    out_data = {
        "meta": {
            "C2": C2_CONST,
            "runtime_seconds": time.time() - t_start,
        },
        "part1_exact_identities": part1,
        "part2_weights_and_optimization": part2,
        "part3_explicit_zero_decompositions": part3,
        "part4_creative_variations": part4,
    }

    out_path = "/home/antigravity/goldbach-research/compute/cand1_even_odd_results.json"
    with open(out_path, "w") as f:
        json.dump(out_data, f, indent=2)
    print(f"\nALL 4 PARTS COMPLETED in {time.time() - t_start:.2f}s. Saved -> {out_path}")


if __name__ == "__main__":
    main()
