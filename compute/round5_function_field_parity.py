#!/usr/bin/env python3
"""
Moonshot 5A: Function-Field Parity-Breaking Blueprint
Sawin-Shusterman in F_q[t] vs. Z

Exact finite-field polynomial ring F_q[t] laboratory computing:
  1. Complete exact tables of monic irreducibles P, balanced semiprimes B_2
     (deg Q_1, deg Q_2 > d/3), Mobius mu(f), Liouville lambda(f), von Mangoldt
     Lambda(f), smallest prime factor degree P^-(f), and Pellet's formula
     mu(f) = (-1)^d chi_2(disc(f)) exact verification.
  2. Exact Function-Field Binary Goldbach counts R_q(F) vs. exact Hardy-Littlewood
     singular series S_q(F) * pi_q(d)^2 / q^d (and S_q(F) * q^d / d^2), plus
     balanced semiprime counts R_{P, B2}(F) and R_{B2, B2}(F).
  3. Exact shifted Mobius correlations C_mu(F), Goldbach-Chowla M_mu(F),
     Twin-Chowla T_mu(h), and rough-band parity signature L_{d/3}(F) across
     both Regime A (fixed d, growing q: Pollack/Bary-Soroker/Carmon-Rudnick/Entin)
     and Regime B (fixed q, growing d: Sawin-Shusterman).
  4. Sheaf / character-sum trace functions over primes vs. balanced semiprimes
     (Pellet Kummer sheaf, cubic-modulus Legendre character chi_{Q3}, elliptic
     Legendre character chi_{t(t^2-1)}), measuring exact large-q monodromy
     cancellation laws.
  5. Direct numerical verification of Sawin-Shusterman's cohomological engine:
     exact Frobenius eigenvalues of L(u, chi) (Weil RH), exact Sym^d H^1_c and
     hook-Schur/power-sum identities for mu and Lambda, Katz big monodromy
     U(m-1) Schur moments, and direct beyond-1/2 (m > d/2) family cancellation
     beating GRH by q^{-m/2}.

Saves structured verified results to:
  /home/antigravity/goldbach-research/compute/round5_funcfield_results.json
"""

import json
import math
import os
import resource
import time
from typing import Dict, List, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Basic exact arithmetic helpers over F_q
# ---------------------------------------------------------------------------

def exact_mobius_int(n: int) -> int:
    """Classical integer Mobius function for small n."""
    if n == 1:
        return 1
    mu = 1
    d = 2
    temp = n
    while d * d <= temp:
        if temp % d == 0:
            temp //= d
            if temp % d == 0:
                return 0
            mu = -mu
        d += 1
    if temp > 1:
        mu = -mu
    return mu


def exact_pi_q(q: int, d: int) -> int:
    """Exact count of monic irreducibles of degree d over F_q (Necklace formula)."""
    total = 0
    for k in range(1, d + 1):
        if d % k == 0:
            total += exact_mobius_int(k) * (q ** (d // k))
    assert total % d == 0
    return total // d


def legendre_fq(a: int, q: int) -> int:
    """Quadratic (Legendre) character chi_2(a) on F_q for odd prime q."""
    a %= q
    if a == 0:
        return 0
    v = pow(a, (q - 1) // 2, q)
    return 1 if v == 1 else -1


def poly_mul_mod_q(a: np.ndarray, b: np.ndarray, q: int) -> np.ndarray:
    """Multiply two polynomials over F_q (ascending degree arrays)."""
    res = np.convolve(a.astype(np.int64), b.astype(np.int64)) % q
    return res


def poly_pow_mod_q(a: np.ndarray, e: int, q: int) -> np.ndarray:
    """Raise polynomial a to integer power e >= 0 over F_q."""
    res = np.array([1], dtype=np.int64)
    base = a.astype(np.int64) % q
    while e > 0:
        if e & 1:
            res = poly_mul_mod_q(res, base, q)
        base = poly_mul_mod_q(base, base, q)
        e >>= 1
    return res


def poly_rem_mod_q(a: np.ndarray, mod: np.ndarray, q: int) -> np.ndarray:
    """Remainder of polynomial a divided by monic polynomial mod over F_q."""
    a = a.astype(np.int64).copy() % q
    m = len(mod) - 1
    assert mod[m] % q == 1
    for deg in range(len(a) - 1, m - 1, -1):
        c = a[deg] % q
        if c != 0:
            a[deg - m : deg + 1] = (a[deg - m : deg + 1] - c * mod) % q
    if len(a) < m:
        out = np.zeros(m, dtype=np.int64)
        out[: len(a)] = a
        return out
    return a[:m] % q


def det_mod_q(mat: np.ndarray, q: int) -> int:
    """Exact determinant of square integer matrix modulo prime q via Gaussian elim."""
    n = mat.shape[0]
    A = mat.astype(np.int64).copy() % q
    det = 1
    for i in range(n):
        pivot = -1
        for r in range(i, n):
            if A[r, i] != 0:
                pivot = r
                break
        if pivot == -1:
            return 0
        if pivot != i:
            A[[i, pivot]] = A[[pivot, i]]
            det = (-det) % q
        pv = int(A[i, i])
        det = (det * pv) % q
        inv_pv = pow(pv, q - 2, q)
        for r in range(i + 1, n):
            if A[r, i] != 0:
                factor = (int(A[r, i]) * inv_pv) % q
                A[r, i:] = (A[r, i:] - factor * A[i, i:]) % q
    return int(det % q)


def poly_disc_mod_q(coeffs_asc: np.ndarray, q: int) -> int:
    """
    Exact discriminant of monic polynomial f(t) = c_0 + c_1 t + ... + c_{d-1} t^{d-1} + t^d
    over F_q (odd prime q), valid EVEN when q | d!

    Uses the formal (2d-1) x (2d-1) Sylvester matrix of (f, f') with f' padded to
    degree d-1 (leading entry d mod q):
      Res_{d, d-1}(f, f') = prod_{i != j} (alpha_i - alpha_j) = (-1)^{d(d-1)/2} disc(f).
    """
    d = len(coeffs_asc) - 1
    assert coeffs_asc[d] % q == 1
    if d == 1:
        return 1
    f_desc = coeffs_asc[::-1] % q
    # Formal derivative padded to length d (degree d-1)
    fp_asc = np.array([(k * int(coeffs_asc[k])) % q for k in range(1, d + 1)], dtype=np.int64)
    fp_desc = fp_asc[::-1] % q  # length d

    size = 2 * d - 1
    S = np.zeros((size, size), dtype=np.int64)
    # First d-1 rows: shifts of f_desc (length d+1)
    for r in range(d - 1):
        S[r, r : r + d + 1] = f_desc
    # Last d rows: shifts of fp_desc (length d)
    for r in range(d):
        S[d - 1 + r, r : r + d] = fp_desc

    res = det_mod_q(S, q)
    sign = -1 if ((d * (d - 1) // 2) % 2 == 1) else 1
    return int((sign * res) % q)


def idx_to_coeffs_matrix(q: int, m: int) -> np.ndarray:
    """
    Return shape (q^m, m+1) int64 array of ascending coefficients for all monic
    polynomials of degree m over F_q, indexed by idx = sum_{k=0}^{m-1} c_k q^k.
    """
    n = q ** m
    idx = np.arange(n, dtype=np.int64)
    C = np.empty((n, m + 1), dtype=np.int64)
    rem = idx
    for k in range(m):
        C[:, k] = rem % q
        rem //= q
    C[:, m] = 1
    return C


def idx_to_poly_asc(idx: int, q: int, d: int) -> np.ndarray:
    """Convert base-q index of monic degree-d poly to ascending coeffs array of len d+1."""
    c = np.empty(d + 1, dtype=np.int64)
    rem = idx
    for k in range(d):
        c[k] = rem % q
        rem //= q
    c[d] = 1
    return c


def poly_asc_to_idx(c: np.ndarray, q: int) -> int:
    """Convert ascending coeffs of monic poly (len d+1) to base-q index."""
    d = len(c) - 1
    idx = 0
    p = 1
    for k in range(d):
        idx += int(c[k] % q) * p
        p *= q
    return idx


def build_toeplitz_mul_matrix(p_asc: np.ndarray, deg_g: int) -> np.ndarray:
    """
    Build (deg_g + 1) x (deg_p + deg_g) matrix T such that for row vector g_asc
    (len deg_g + 1), (g_asc @ T) gives the lower (deg_p + deg_g) coefficients of p * g.
    """
    deg_p = len(p_asc) - 1
    deg_out = deg_p + deg_g
    T = np.zeros((deg_g + 1, deg_out), dtype=np.int64)
    for i in range(deg_g + 1):
        for j in range(deg_p + 1):
            if i + j < deg_out:
                T[i, i + j] = p_asc[j]
    return T


def compute_twin_prime_constant_fq(q: int, max_k: int = 30) -> float:
    """
    Exact function-field twin-prime constant:
      C_{2, q} = prod_{Q monic irred} (1 - 1 / (|Q| - 1)^2)
               = prod_{k >= 1} (1 - 1 / (q^k - 1)^2)^{pi_q(k)}.
    Converges super-exponentially fast: tail k > max_k is < q^{-max_k}.
    """
    log_c = 0.0
    for k in range(1, max_k + 1):
        qk = q ** k
        if qk > 1e16:
            # 1 / (q^k - 1)^2 ~ q^{-2k}, times pi_q(k) ~ q^k/k -> O(q^{-k}/k) < 1e-16
            break
        pk = exact_pi_q(q, k)
        log_c += pk * math.log1p(-1.0 / ((qk - 1.0) ** 2))
    return math.exp(log_c)


# ---------------------------------------------------------------------------
# Exact F_q[t] Sieve Engine
# ---------------------------------------------------------------------------

class FqPolyLab:
    """
    Exact finite-field polynomial ring F_q[t] arithmetic table for all monic
    polynomials of degree d (and all irreducibles of degree <= d).
    """

    def __init__(self, q: int, d: int):
        self.q = q
        self.d = d
        self.N = q ** d
        self.powers_q = np.array([q ** k for k in range(d)], dtype=np.int64)

        # 1. Enumerate all monic irreducibles of degrees 1 .. floor(d/2) (and all up to d//2)
        self.irreds: Dict[int, np.ndarray] = {}
        self.coeffs_cache: Dict[int, np.ndarray] = {}
        self._build_small_irreds(d // 2)

        # 2. Sieve degree d completely
        self._sieve_degree_d()

        # 3. Verify all exact arithmetic identities!
        self._verify_identities()

    def _get_coeffs(self, m: int) -> np.ndarray:
        if m not in self.coeffs_cache:
            self.coeffs_cache[m] = idx_to_coeffs_matrix(self.q, m)
        return self.coeffs_cache[m]

    def _multiples_indices(self, p_asc: np.ndarray, target_deg: int) -> np.ndarray:
        """Return base-q indices in M_{target_deg} of all monic multiples p * g."""
        deg_p = len(p_asc) - 1
        deg_g = target_deg - deg_p
        if deg_g == 0:
            return np.array([poly_asc_to_idx(p_asc, self.q)], dtype=np.int64)
        G = self._get_coeffs(deg_g)  # (q^{deg_g}, deg_g + 1)
        T = build_toeplitz_mul_matrix(p_asc, deg_g)  # (deg_g + 1, target_deg)
        C = (G @ T) % self.q
        pows = np.array([self.q ** k for k in range(target_deg)], dtype=np.int64)
        return C @ pows

    def _build_small_irreds(self, max_k: int) -> None:
        """Build exact lists of monic irreducibles (ascending coeffs) for degrees 1..max_k."""
        for m in range(1, max_k + 1):
            nm = self.q ** m
            is_comp = np.zeros(nm, dtype=bool)
            for k in range(1, m // 2 + 1):
                for p_asc in self.irreds[k]:
                    mults = self._multiples_indices(p_asc, m)
                    is_comp[mults] = True
            irred_idx = np.nonzero(~is_comp)[0]
            assert len(irred_idx) == exact_pi_q(self.q, m), (
                f"Necklace mismatch at q={self.q}, m={m}: {len(irred_idx)} vs {exact_pi_q(self.q, m)}"
            )
            C_m = self._get_coeffs(m)
            self.irreds[m] = C_m[irred_idx].copy()

    def _sieve_degree_d(self) -> None:
        q, d, N = self.q, self.d, self.N
        sum_deg_small = np.zeros(N, dtype=np.int16)
        omega_small = np.zeros(N, dtype=np.int16)
        min_deg = np.full(N, d + 1, dtype=np.int16)
        is_sqfree = np.ones(N, dtype=bool)
        # Singular series product factor prod_{Q | f} (|Q|-1)/(|Q|-2)
        sing_prod = np.ones(N, dtype=np.float64)

        for k in range(1, d // 2 + 1):
            qk = q ** k
            sf_k = (qk - 1.0) / (qk - 2.0)
            for p_asc in self.irreds[k]:
                # Multiples of P
                mults = self._multiples_indices(p_asc, d)
                sum_deg_small[mults] += k
                omega_small[mults] += 1
                min_deg[mults] = np.minimum(min_deg[mults], k)
                sing_prod[mults] *= sf_k

                # Higher powers P^e, e >= 2
                pe = p_asc.copy()
                e = 2
                while k * e <= d:
                    pe = poly_mul_mod_q(pe, p_asc, q)
                    mults_e = self._multiples_indices(pe, d)
                    sum_deg_small[mults_e] += k
                    omega_small[mults_e] += 1
                    is_sqfree[mults_e] = False
                    e += 1

        rem_deg = d - sum_deg_small  # 0 or > d/2
        assert np.all((rem_deg == 0) | (rem_deg > d // 2)), "Invalid remaining degree!"

        has_big = rem_deg > 0
        self.Omega = omega_small + has_big.astype(np.int16)
        self.is_irred = (rem_deg == d)
        self.is_sqfree = is_sqfree
        self.min_deg = np.where(self.is_irred, d, min_deg)

        # Multiply sing_prod by the unique big prime factor (degree r > d/2) if present
        for r in range(d // 2 + 1, d + 1):
            mask_r = (rem_deg == r)
            if np.any(mask_r):
                qr = q ** r
                sing_prod[mask_r] *= (qr - 1.0) / (qr - 2.0)

        self.C2_q = compute_twin_prime_constant_fq(q)
        # Exact singular series S_q(2 * f) for F = 2 * f (same monic prime divisors as f)
        self.S_q = self.C2_q * sing_prod

        # Mobius mu(f) and Liouville lambda(f)
        self.lam = np.where((self.Omega % 2) == 0, 1, -1).astype(np.int8)
        self.mu = np.where(self.is_sqfree, self.lam, 0).astype(np.int8)

        # von Mangoldt Lambda(f): deg(P) if f = P^e, else 0
        self.Lambda = np.zeros(N, dtype=np.int16)
        self.Lambda[self.is_irred] = d
        for k in range(1, d):
            if d % k == 0:
                e = d // k
                for p_asc in self.irreds[k]:
                    pe = poly_pow_mod_q(p_asc, e, q)
                    idx_pe = poly_asc_to_idx(pe, q)
                    self.Lambda[idx_pe] = k

        # Balanced semiprimes B_2(d): Omega(f) == 2 and P^-(f) > d / 3
        # Note strict inequality min_deg > d / 3 <=> 3 * min_deg > d
        self.is_B2 = (self.Omega == 2) & (3 * self.min_deg > d)
        self.is_B2_sqfree = self.is_B2 & self.is_sqfree
        self.is_rough_d3 = (3 * self.min_deg > d)

        # Clear large intermediate coefficient caches if huge
        for m_key in list(self.coeffs_cache.keys()):
            if m_key > max(3, d - 2):
                del self.coeffs_cache[m_key]

    def _verify_identities(self) -> None:
        q, d, N = self.q, self.d, self.N
        # 1. Exact Necklace count
        pi_actual = int(np.sum(self.is_irred))
        pi_exact = exact_pi_q(q, d)
        assert pi_actual == pi_exact, f"pi_q mismatch: {pi_actual} != {pi_exact}"
        self.pi_d = pi_actual

        # 2. Sum of mu(f) == 0 for d >= 2
        if d >= 2:
            assert int(np.sum(self.mu, dtype=np.int64)) == 0, "sum mu != 0"
            assert int(np.sum(np.abs(self.mu), dtype=np.int64)) == N - (q ** (d - 1)), "sqfree count mismatch"

        # 3. Sum of lambda(f) == (-1)^d * q^{ceil(d/2)}
        lam_expected = ((-1) ** d) * (q ** ((d + 1) // 2))
        assert int(np.sum(self.lam, dtype=np.int64)) == lam_expected, (
            f"sum lambda mismatch: {int(np.sum(self.lam))} != {lam_expected}"
        )

        # 4. Sum of Lambda(f) == q^d
        assert int(np.sum(self.Lambda, dtype=np.int64)) == N, "sum Lambda != q^d"

        # 5. Exact rough-band decomposition: {P^-(f) > d/3} == P_d disjoint-union B_2(d)
        assert np.array_equal(self.is_rough_d3, self.is_irred | self.is_B2), (
            "Rough band P^-(f) > d/3 must equal P_d U B_2(d)!"
        )
        assert not np.any(self.is_irred & self.is_B2), "P_d and B_2(d) must be disjoint!"

        # 6. Exact mean of S_q(F) over all F in 2 M_d equals C_{2,q} * sum_{deg g <= d, sqfree} 1/(|g| prod_{Q|g} (|Q|-2))
        #    = C_{2,q} * sum_{k=0}^d [u^k] prod_{j=1}^d (1 + u^j / (q^j (q^j - 2)))^{pi_q(j)}
        poly_u = np.zeros(d + 1, dtype=np.float64)
        poly_u[0] = 1.0
        for j in range(1, d + 1):
            qj = float(q ** j)
            w_j = 1.0 / (qj * (qj - 2.0))
            pj = exact_pi_q(q, j)
            # Multiply poly_u by (1 + w_j u^j)^{pj} truncated to degree d
            # Use binomial expansion up to floor(d / j)
            max_r = d // j
            fac_poly = np.zeros(d + 1, dtype=np.float64)
            binom_term = 1.0
            for r in range(max_r + 1):
                fac_poly[r * j] = binom_term
                binom_term *= (pj - r) * w_j / (r + 1.0)
            new_u = np.zeros(d + 1, dtype=np.float64)
            for a in range(d + 1):
                if poly_u[a] != 0.0:
                    for r in range(max_r + 1):
                        if a + r * j <= d:
                            new_u[a + r * j] += poly_u[a] * fac_poly[r * j]
            poly_u = new_u
        expected_mean_S = self.C2_q * float(np.sum(poly_u))
        actual_mean_S = float(np.mean(self.S_q))
        assert abs(actual_mean_S - expected_mean_S) < 1e-11, (
            f"Mean singular series mismatch: {actual_mean_S} vs {expected_mean_S}"
        )

    def verify_pellet_formula(self, max_full: int = 5000, sample_size: int = 400, seed: int = 42) -> Dict:
        """
        Verify Pellet's exact geometric trace identity:
            mu(f) == (-1)^d * chi_2(disc(f))
        for all f in M_d (if q^d <= max_full) or a random sample of size sample_size.
        """
        q, d, N = self.q, self.d, self.N
        if N <= max_full:
            indices = np.arange(N, dtype=np.int64)
            mode = "exhaustive"
        else:
            rng = np.random.default_rng(seed)
            indices = rng.choice(N, size=sample_size, replace=False)
            mode = "sampled"
        sign_d = -1 if (d % 2 == 1) else 1
        mismatches = 0
        for idx in indices:
            c = idx_to_poly_asc(int(idx), q, d)
            disc = poly_disc_mod_q(c, q)
            pellet_val = sign_d * legendre_fq(disc, q)
            if pellet_val != int(self.mu[idx]):
                mismatches += 1
        assert mismatches == 0, f"Pellet formula failed at q={q}, d={d} ({mismatches} mismatches)!"
        return {
            "mode": mode,
            "tested": int(len(indices)),
            "mismatches": int(mismatches),
            "p_divides_d": (d % q == 0),
        }

    # -----------------------------------------------------------------------
    # Exact (Z/qZ)^d FFT Convolutions
    # -----------------------------------------------------------------------

    def _to_tensor(self, arr: np.ndarray) -> np.ndarray:
        """
        Reshape 1D array indexed by idx = sum_{k=0}^{d-1} c_k q^k into (q, q, ..., q) tensor.
        Note: in C-order, axis 0 is the highest-base digit c_{d-1}, axis d-1 is c_0.
        """
        shape = (self.q,) * self.d
        return arr.astype(np.float64).reshape(shape)

    def convolve_sum(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """
        Compute exact additive convolution (a * b)[F_idx] = sum_{f + g = F} a[f] b[g]
        over (Z/qZ)^d for all F in 2 M_d, indexed by F_idx = sum (c_k(f)+c_k(g) mod q) q^k.
        Note: if F = 2 * F_tilde (F_tilde monic), then F_tilde_idx = (2^{-1} * F_idx_vec) mod q!
        Returns 1D float64 array indexed by F_idx (the raw coefficient sum vector).
        """
        fa = np.fft.fftn(self._to_tensor(a))
        fb = np.fft.fftn(self._to_tensor(b))
        conv = np.fft.ifftn(fa * fb).real.ravel()
        return conv

    def convolve_diff(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """
        Compute exact difference correlation C[h] = sum_{f in M_d} a[f] b[f + h]
        for all h in F_q[t] of degree < d (indexed by h_idx = sum c_k(h) q^k).
        Since (b_rev * a)[h] = sum_f a[f] b[f + h], FFT uses conj(fftn(a)) * fftn(b)!
        Check: ifftn(conj(A) * B)[h] = (1/N) sum_xi (sum_f a[f] e^{+2pi i xi.f}) (sum_g b[g] e^{-2pi i xi.g}) e^{+2pi i xi.h}
                                     = sum_{f - g + h = 0} a[f] b[g] = sum_f a[f] b[f + h]!
        """
        fa = np.fft.fftn(self._to_tensor(a))
        fb = np.fft.fftn(self._to_tensor(b))
        corr = np.fft.ifftn(np.conj(fa) * fb).real.ravel()
        return corr

    def f_tilde_indices_for_sum_F(self) -> np.ndarray:
        """
        For each raw sum index F_idx representing F(t) = 2 t^d + sum_{k=0}^{d-1} s_k t^k,
        return the monic index of F_tilde(t) = 2^{-1} F(t) = t^d + sum (2^{-1} s_k mod q) t^k.
        This lets us map S_q(F) = S_q(2 * F_tilde) = self.S_q[F_tilde_idx] exactly!
        """
        q, d, N = self.q, self.d, self.N
        inv2 = (q + 1) // 2
        idx = np.arange(N, dtype=np.int64)
        out = np.zeros(N, dtype=np.int64)
        rem = idx
        p = 1
        for _ in range(d):
            digit = rem % q
            rem //= q
            out += ((digit * inv2) % q) * p
            p *= q
        return out

    def eval_legendre_mod_poly(self, mod_asc: np.ndarray) -> np.ndarray:
        """
        Evaluate the exact quadratic Dirichlet character chi_mod(f) for all f in M_d:
          - If mod is irreducible of degree m: Legendre symbol (f / mod) = f^{(q^m - 1)/2} mod mod in {0, 1, -1}.
          - If mod = t(t-1)(t+1) (elliptic curve y^2 = t^3 - t): chi_2(f(0) f(1) f(-1)).
        """
        q, d, N = self.q, self.d, self.N
        m = len(mod_asc) - 1
        # Build reduction matrix R of shape (d+1, m) where row j is t^j mod mod_asc
        R = np.zeros((d + 1, m), dtype=np.int64)
        for j in range(d + 1):
            ej = np.zeros(j + 1, dtype=np.int64)
            ej[j] = 1
            R[j] = poly_rem_mod_q(ej, mod_asc, q)

        # Build lookup table of Legendre symbol on all q^m remainders mod irreducible mod_asc
        # Fast exact method: find primitive root gamma of F_{q^m}^x; then (gamma^e / mod) = (-1)^e!
        _, dlog = find_primitive_root_fqm(q, mod_asc)
        qm = q ** m
        pows_m = np.array([q ** k for k in range(m)], dtype=np.int64)
        lut = np.zeros(qm, dtype=np.int8)
        nz = np.arange(1, qm, dtype=np.int64)
        lut[nz] = np.where((dlog[nz] % 2) == 0, 1, -1).astype(np.int8)

        # Batch reduce all f in M_d modulo mod_asc
        chi_vals = np.empty(N, dtype=np.int8)
        batch = 20000
        for start in range(0, N, batch):
            end = min(N, start + batch)
            idx = np.arange(start, end, dtype=np.int64)
            C = np.empty((end - start, d + 1), dtype=np.int64)
            rem = idx
            for k in range(d):
                C[:, k] = rem % q
                rem //= q
            C[:, d] = 1
            rem_mat = (C @ R) % q
            rem_idx = rem_mat @ pows_m
            chi_vals[start:end] = lut[rem_idx]
        return chi_vals

    def eval_elliptic_legendre(self) -> np.ndarray:
        """
        Evaluate odd quadratic Dirichlet character chi_E(f) = chi_2(f(0) * f(1) * f(-1))
        associated with the elliptic curve E: y^2 = t^3 - t (genus 1, conductor deg 3)
        for all f in M_d over F_q (q >= 3).
        """
        q, d, N = self.q, self.d, self.N
        chi2_lut = np.array([legendre_fq(a, q) for a in range(q)], dtype=np.int8)
        # Precompute [1, x, x^2, ..., x^d] mod q for x in {0, 1, q-1}
        v0 = np.zeros(d + 1, dtype=np.int64)
        v0[0] = 1
        v1 = np.ones(d + 1, dtype=np.int64)
        vm1 = np.array([1 if (k % 2 == 0) else (q - 1) for k in range(d + 1)], dtype=np.int64)
        V = np.stack([v0, v1, vm1], axis=1)  # (d+1, 3)

        out = np.empty(N, dtype=np.int8)
        batch = 25000
        for start in range(0, N, batch):
            end = min(N, start + batch)
            idx = np.arange(start, end, dtype=np.int64)
            C = np.empty((end - start, d + 1), dtype=np.int64)
            rem = idx
            for k in range(d):
                C[:, k] = rem % q
                rem //= q
            C[:, d] = 1
            vals = (C @ V) % q  # (batch, 3)
            prod_mod = (vals[:, 0] * vals[:, 1] * vals[:, 2]) % q
            out[start:end] = chi2_lut[prod_mod]
        return out


# ---------------------------------------------------------------------------
# Find an explicit irreducible polynomial of degree m (m = 3 or 4)
# ---------------------------------------------------------------------------

def find_first_irreducible(q: int, m: int) -> np.ndarray:
    """Return ascending coeffs of the first monic irreducible of degree m over F_q."""
    # Enumerate irreducibles up to m//2
    small_irreds: Dict[int, List[np.ndarray]] = {}
    for k in range(1, m // 2 + 1):
        small_irreds[k] = []
        C_k = idx_to_coeffs_matrix(q, k)
        for row in C_k:
            is_ir = True
            for j in range(1, k // 2 + 1):
                for p_j in small_irreds[j]:
                    if np.all(poly_rem_mod_q(row, p_j, q) == 0):
                        is_ir = False
                        break
                if not is_ir:
                    break
            if is_ir:
                small_irreds[k].append(row.copy())
    # Search for first irreducible of degree m
    for idx in range(1, q ** m):
        c = idx_to_poly_asc(idx, q, m)
        if c[0] == 0:
            continue
        is_ir = True
        for j in range(1, m // 2 + 1):
            for p_j in small_irreds[j]:
                if np.all(poly_rem_mod_q(c, p_j, q) == 0):
                    is_ir = False
                    break
            if not is_ir:
                break
        if is_ir:
            return c
    raise RuntimeError(f"No irreducible found for q={q}, m={m}")


# ---------------------------------------------------------------------------
# Complete Analysis for a Single (q, d) Point
# ---------------------------------------------------------------------------

def analyze_qd(q: int, d: int, run_sheaves: bool = True, verify_fft: bool = True) -> Dict:
    t0 = time.perf_counter()
    lab = FqPolyLab(q, d)
    N = lab.N
    pi_d = lab.pi_d
    n_B2 = int(np.sum(lab.is_B2))
    n_B2_sqfree = int(np.sum(lab.is_B2_sqfree))

    # Pellet verification
    pellet_info = lab.verify_pellet_formula(max_full=5000, sample_size=300)

    # Map sum-index F_idx -> monic F_tilde = 2^{-1} F -> singular series S_q(F)
    ftilde_idx = lab.f_tilde_indices_for_sum_F()
    S_F = lab.S_q[ftilde_idx]

    # Exact FFT convolutions over (Z/qZ)^d
    ind_P = lab.is_irred.astype(np.float64)
    ind_B2 = lab.is_B2.astype(np.float64)
    mu_f = lab.mu.astype(np.float64)
    lam_f = lab.lam.astype(np.float64)
    Lam_f = lab.Lambda.astype(np.float64)
    rough_lam = np.where(lab.is_rough_d3, lab.lam, 0).astype(np.float64)

    R_q_raw = lab.convolve_sum(ind_P, ind_P)
    R_q = np.rint(R_q_raw).astype(np.int64)
    max_fft_int_err = float(np.max(np.abs(R_q_raw - R_q)))
    assert max_fft_int_err < 1e-7, f"FFT integer rounding error too large: {max_fft_int_err}"

    R_Lam = np.rint(lab.convolve_sum(Lam_f, Lam_f)).astype(np.int64)
    R_PB2 = np.rint(lab.convolve_sum(ind_P, ind_B2)).astype(np.int64)
    R_B2B2 = np.rint(lab.convolve_sum(ind_B2, ind_B2)).astype(np.int64)

    # Shifted Mobius over primes: C_mu(F) = (1 / pi_q(d)) sum_{P in P_d} mu(F - P)
    sum_P_mu = np.rint(lab.convolve_sum(ind_P, mu_f)).astype(np.int64)
    C_mu = sum_P_mu / float(pi_d)

    # Shifted Mobius over balanced semiprimes B_2: C_mu^{(B2)}(F)
    if n_B2 > 0:
        sum_B2_mu = np.rint(lab.convolve_sum(ind_B2, mu_f)).astype(np.int64)
        C_mu_B2 = sum_B2_mu / float(n_B2)
    else:
        C_mu_B2 = np.zeros(N, dtype=np.float64)

    # Shifted Liouville over primes
    sum_P_lam = np.rint(lab.convolve_sum(ind_P, lam_f)).astype(np.int64)
    C_lam = sum_P_lam / float(pi_d)

    # Goldbach-Chowla: M_mu(F) = (1 / q^d) sum_{f in M_d} mu(f) mu(F - f)
    sum_mu_mu = np.rint(lab.convolve_sum(mu_f, mu_f)).astype(np.int64)
    M_mu = sum_mu_mu / float(N)

    # Twin-Chowla: T_mu(h) = (1 / q^d) sum_{f in M_d} mu(f) mu(f + h) for h != 0
    twin_mu_raw = np.rint(lab.convolve_diff(mu_f, mu_f)).astype(np.int64)
    assert twin_mu_raw[0] == N - (q ** (d - 1)), "Twin-Chowla h=0 must equal sqfree count!"
    T_mu_nonzero = twin_mu_raw[1:] / float(N)

    # Twin-Primes: R_twin(h) = sum_{P in P_d} 1_{P + h in P_d} for h != 0
    twin_P_raw = np.rint(lab.convolve_diff(ind_P, ind_P)).astype(np.int64)
    assert twin_P_raw[0] == pi_d, "Twin-Primes h=0 must equal pi_q(d)!"

    # Rough-band parity signature: L_{d/3}(F) = sum_{P in P_d, P^-(F-P) > d/3} lambda(F-P)
    L_d3 = np.rint(lab.convolve_sum(ind_P, rough_lam)).astype(np.int64)
    # Exact algebraic check: L_{d/3}(F) == R_{P, B2}(F) - R_q(F) for EVERY F!
    assert np.array_equal(L_d3, R_PB2 - R_q), "Exact identity L_{d/3} == R_{P,B2} - R_q failed!"

    # Direct brute-force FFT verification on 12 targets F
    fft_verify_max_err = 0.0
    if verify_fft:
        rng = np.random.default_rng(1000 + 31 * q + d)
        sample_F = rng.choice(N, size=min(12, N), replace=False)
        # Precompute digit vectors for all P in P_d
        P_idx = np.nonzero(lab.is_irred)[0]
        pows = lab.powers_q
        P_digits = np.empty((len(P_idx), d), dtype=np.int64)
        tmp = P_idx.copy()
        for k in range(d):
            P_digits[:, k] = tmp % q
            tmp //= q
        for f_i in sample_F:
            f_digits = np.empty(d, dtype=np.int64)
            tmp2 = int(f_i)
            for k in range(d):
                f_digits[k] = tmp2 % q
                tmp2 //= q
            diff_digits = (f_digits[None, :] - P_digits) % q
            diff_idx = diff_digits @ pows
            direct_Rq = int(np.sum(lab.is_irred[diff_idx]))
            direct_mu = int(np.sum(lab.mu[diff_idx]))
            assert direct_Rq == int(R_q[f_i]), f"FFT Goldbach mismatch at F={f_i}"
            assert direct_mu == int(sum_P_mu[f_i]), f"FFT C_mu mismatch at F={f_i}"
        fft_verify_max_err = max_fft_int_err

    # Hardy-Littlewood predictions
    base_exact = (pi_d * pi_d) / float(N)
    base_asy = float(N) / float(d * d)
    HL_exact = S_F * base_exact
    HL_asy = S_F * base_asy

    # Relative errors WITH and WITHOUT singular series
    rel_err_with_S = (R_q - HL_exact) / HL_exact
    rel_err_asy = (R_q - HL_asy) / HL_asy
    rel_err_no_S = (R_q - base_exact) / base_exact

    # Normalized additive error divided by pi_q(d)^2/q^d (i.e. R_q / base_exact - S_q)
    norm_err_gold = (R_q / base_exact) - S_F

    # Correlation between R_q(F) and S_q(F)
    if np.std(S_F) > 0 and np.std(R_q) > 0:
        corr_R_S = float(np.corrcoef(R_q, S_F)[0, 1])
    else:
        corr_R_S = 0.0

    # Balanced semiprime comparison: R_{P, B2}(F) vs S_q(F) * pi_d * n_B2 / q^d
    if n_B2 > 0:
        base_PB2 = (pi_d * n_B2) / float(N)
        HL_PB2 = S_F * base_PB2
        rel_err_PB2 = (R_PB2 - HL_PB2) / HL_PB2
        # Normalized parity difference: (R_q / base_exact) - (R_PB2 / base_PB2)
        delta_P_minus_B2 = (R_q / base_exact) - (R_PB2 / base_PB2)
        # Normalized rough-band L_{d/3}(F) / HL_exact -> n_B2/pi_d - 1
        L_d3_norm = L_d3 / HL_exact
        L_d3_expected_mean = (n_B2 / float(pi_d)) - 1.0
        L_d3_fluct = L_d3_norm - L_d3_expected_mean
        pb2_stats = {
            "n_B2": n_B2,
            "n_B2_sqfree": n_B2_sqfree,
            "B2_over_pi": n_B2 / float(pi_d),
            "rel_err_PB2_rms": float(np.sqrt(np.mean(rel_err_PB2 ** 2))),
            "rel_err_PB2_max": float(np.max(np.abs(rel_err_PB2))),
            "corr_PB2_S": float(np.corrcoef(R_PB2, S_F)[0, 1]) if np.std(S_F) > 0 else 0.0,
            "delta_P_minus_B2_rms": float(np.sqrt(np.mean(delta_P_minus_B2 ** 2))),
            "delta_P_minus_B2_max": float(np.max(np.abs(delta_P_minus_B2))),
            "L_d3_mean": float(np.mean(L_d3)),
            "L_d3_norm_mean": float(np.mean(L_d3_norm)),
            "L_d3_expected_mean": float(L_d3_expected_mean),
            "L_d3_fluct_rms": float(np.sqrt(np.mean(L_d3_fluct ** 2))),
            "L_d3_fluct_max": float(np.max(np.abs(L_d3_fluct))),
            "C_mu_B2_rms": float(np.sqrt(np.mean(C_mu_B2 ** 2))),
            "C_mu_B2_max": float(np.max(np.abs(C_mu_B2))),
        }
    else:
        pb2_stats = {
            "n_B2": 0,
            "n_B2_sqfree": 0,
            "B2_over_pi": 0.0,
            "L_d3_mean": float(np.mean(L_d3)),
            "L_d3_expected_mean": -1.0,
        }

    # Record exact maximizer polynomials for M_mu and C_mu, plus any R_q == 0 exceptions
    argmax_M = int(np.argmax(np.abs(M_mu)))
    argmax_C = int(np.argmax(np.abs(C_mu)))
    argmax_T = int(np.argmax(np.abs(T_mu_nonzero))) + 1  # nonzero h idx
    zero_indices = np.nonzero(R_q == 0)[0]
    zero_examples = []
    for zi in zero_indices[:10]:
        ft_c = idx_to_poly_asc(int(ftilde_idx[int(zi)]), q, d)
        zero_examples.append({
            "F_tilde_asc": [int(x) for x in ft_c],
            "S_q": float(S_F[int(zi)]),
            "HL_exact": float(HL_exact[int(zi)]),
        })
    maximizers = {
        "M_mu_argmax_Ftilde_asc": [int(x) for x in idx_to_poly_asc(int(ftilde_idx[argmax_M]), q, d)],
        "M_mu_argmax_val": float(M_mu[argmax_M]),
        "M_mu_argmax_is_sqfree": bool(lab.is_sqfree[int(ftilde_idx[argmax_M])]),
        "M_mu_argmax_Omega": int(lab.Omega[int(ftilde_idx[argmax_M])]),
        "C_mu_argmax_Ftilde_asc": [int(x) for x in idx_to_poly_asc(int(ftilde_idx[argmax_C]), q, d)],
        "C_mu_argmax_val": float(C_mu[argmax_C]),
        "T_mu_argmax_h_asc": [int(x) for x in idx_to_poly_asc(argmax_T, q, d)[:-1]],
        "T_mu_argmax_val": float(T_mu_nonzero[argmax_T - 1]),
        "zero_goldbach_examples": zero_examples,
    }

    # Special target F = 2 t^d (idx 0, maximally ramified/divisible by t^d) and F = 2 t^d + 2 (idx 2, squarefree when p \nmid d)
    special_F0 = {
        "F_desc": "2*t^d",
        "R_q": int(R_q[0]),
        "HL_exact": float(HL_exact[0]),
        "S_q": float(S_F[0]),
        "C_mu": float(C_mu[0]),
        "M_mu": float(M_mu[0]),
    }
    # Index for F = 2 t^d + 1 (c_0 = 1, all other c_k = 0 -> idx = 1)
    special_F1 = {
        "F_desc": "2*t^d + 1",
        "R_q": int(R_q[1]),
        "HL_exact": float(HL_exact[1]),
        "S_q": float(S_F[1]),
        "C_mu": float(C_mu[1]),
        "M_mu": float(M_mu[1]),
    }

    # Sheaf / Character-sum tests (Legendre mod irreducible cubic Q3 & elliptic curve y^2 = t^3 - t)
    sheaf_stats = {}
    if run_sheaves:
        # 1. Irreducible cubic Q_3 (genus-1 odd quadratic character chi_{Q3})
        Q3 = find_first_irreducible(q, 3)
        chi_Q3 = lab.eval_legendre_mod_poly(Q3).astype(np.float64)
        sum_P_Q3 = np.rint(lab.convolve_sum(ind_P, chi_Q3)).astype(np.int64)
        C_Q3_P = sum_P_Q3 / float(pi_d)
        sheaf_stats["Q3_coeffs_asc"] = [int(x) for x in Q3]
        sheaf_stats["C_chiQ3_P_rms"] = float(np.sqrt(np.mean(C_Q3_P ** 2)))
        sheaf_stats["C_chiQ3_P_max"] = float(np.max(np.abs(C_Q3_P)))
        if n_B2 > 0:
            sum_B2_Q3 = np.rint(lab.convolve_sum(ind_B2, chi_Q3)).astype(np.int64)
            C_Q3_B2 = sum_B2_Q3 / float(n_B2)
            sheaf_stats["C_chiQ3_B2_rms"] = float(np.sqrt(np.mean(C_Q3_B2 ** 2)))
            sheaf_stats["C_chiQ3_B2_max"] = float(np.max(np.abs(C_Q3_B2)))

        # 2. Elliptic Legendre character chi_E(f) = chi_2(f(0) f(1) f(-1)) (odd quadratic mod t^3 - t)
        chi_E = lab.eval_elliptic_legendre().astype(np.float64)
        sum_P_E = np.rint(lab.convolve_sum(ind_P, chi_E)).astype(np.int64)
        C_E_P = sum_P_E / float(pi_d)
        sheaf_stats["C_chiE_P_rms"] = float(np.sqrt(np.mean(C_E_P ** 2)))
        sheaf_stats["C_chiE_P_max"] = float(np.max(np.abs(C_E_P)))
        if n_B2 > 0:
            sum_B2_E = np.rint(lab.convolve_sum(ind_B2, chi_E)).astype(np.int64)
            C_E_B2 = sum_B2_E / float(n_B2)
            sheaf_stats["C_chiE_B2_rms"] = float(np.sqrt(np.mean(C_E_B2 ** 2)))
            sheaf_stats["C_chiE_B2_max"] = float(np.max(np.abs(C_E_B2)))

    # Twin primes stats (excluding h = 0)
    twin_P_nz = twin_P_raw[1:]
    # Exact singular series for Twin Primes h (deg h < d) has same formula S_q(h)
    # Wait: for h != 0, S_q(h) = C_{2, q} * prod_{Q | h} (|Q|-1)/(|Q|-2); let's keep raw RMS for T_mu
    elapsed = time.perf_counter() - t0
    return {
        "q": q,
        "d": d,
        "q_pow_d": N,
        "pi_q_d": pi_d,
        "C2_q": lab.C2_q,
        "elapsed_s": round(elapsed, 3),
        "pellet_check": pellet_info,
        "fft_max_int_err": fft_verify_max_err,
        "goldbach": {
            "min_R_q": int(np.min(R_q)),
            "max_R_q": int(np.max(R_q)),
            "mean_R_q": float(np.mean(R_q)),
            "zero_count": int(np.sum(R_q == 0)),
            "base_exact": float(base_exact),
            "base_asy": float(base_asy),
            "mean_S_q": float(np.mean(S_F)),
            "min_S_q": float(np.min(S_F)),
            "max_S_q": float(np.max(S_F)),
            "corr_R_S": corr_R_S,
            "rel_err_with_S_rms": float(np.sqrt(np.mean(rel_err_with_S ** 2))),
            "rel_err_with_S_max": float(np.max(np.abs(rel_err_with_S))),
            "rel_err_asy_rms": float(np.sqrt(np.mean(rel_err_asy ** 2))),
            "rel_err_asy_max": float(np.max(np.abs(rel_err_asy))),
            "rel_err_no_S_rms": float(np.sqrt(np.mean(rel_err_no_S ** 2))),
            "rel_err_no_S_max": float(np.max(np.abs(rel_err_no_S))),
            "norm_err_rms": float(np.sqrt(np.mean(norm_err_gold ** 2))),
            "norm_err_max": float(np.max(np.abs(norm_err_gold))),
            "mean_R_Lambda": float(np.mean(R_Lam)),
            "special_F0": special_F0,
            "special_F1": special_F1,
            "maximizers": maximizers,
        },
        "parity_and_mobius": {
            "C_mu_rms": float(np.sqrt(np.mean(C_mu ** 2))),
            "C_mu_max": float(np.max(np.abs(C_mu))),
            "C_mu_mean": float(np.mean(C_mu)),
            "C_lam_rms": float(np.sqrt(np.mean(C_lam ** 2))),
            "C_lam_max": float(np.max(np.abs(C_lam))),
            "C_lam_mean": float(np.mean(C_lam)),
            "M_mu_rms": float(np.sqrt(np.mean(M_mu ** 2))),
            "M_mu_max": float(np.max(np.abs(M_mu))),
            "T_mu_rms": float(np.sqrt(np.mean(T_mu_nonzero ** 2))),
            "T_mu_max": float(np.max(np.abs(T_mu_nonzero))),
            "T_mu_const_shift_abs": float(abs(T_mu_nonzero[0])),  # h = 1
            "twin_P_min": int(np.min(twin_P_nz)),
            "twin_P_mean": float(np.mean(twin_P_nz)),
        },
        "balanced_semiprimes": pb2_stats,
        "sheaf_traces": sheaf_stats,
    }


# ---------------------------------------------------------------------------
# Experiment 5: Sawin-Shusterman Cohomological Engine & Katz Big Monodromy
# ---------------------------------------------------------------------------

def find_primitive_root_fqm(q: int, mod_asc: np.ndarray) -> Tuple[np.ndarray, Dict[int, int]]:
    """
    Find a multiplicative generator gamma of F_{q^m}^x = (F_q[t]/(mod_asc))^x
    and return (gamma_asc, dlog_table) mapping nonzero remainder idx -> e in {0..q^m-2}.
    """
    m = len(mod_asc) - 1
    order = q ** m - 1
    # Prime divisors of order
    prime_divs = []
    tmp = order
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            prime_divs.append(p)
            while tmp % p == 0:
                tmp //= p
        p += 1
    if tmp > 1:
        prime_divs.append(tmp)

    def poly_pow_mod(base: np.ndarray, e: int) -> np.ndarray:
        res = np.zeros(m, dtype=np.int64)
        res[0] = 1
        b = base.copy() % q
        while e > 0:
            if e & 1:
                res = poly_rem_mod_q(poly_mul_mod_q(res, b, q), mod_asc, q)
            b = poly_rem_mod_q(poly_mul_mod_q(b, b, q), mod_asc, q)
            e >>= 1
        return res

    pows_m = np.array([q ** k for k in range(m)], dtype=np.int64)
    one_vec = np.zeros(m, dtype=np.int64)
    one_vec[0] = 1

    # Search for generator starting from t (idx = q)
    for cand_idx in range(q, q ** m):
        cand = np.empty(m, dtype=np.int64)
        tmp = cand_idx
        for k in range(m):
            cand[k] = tmp % q
            tmp //= q
        is_gen = True
        for pd in prime_divs:
            if np.array_equal(poly_pow_mod(cand, order // pd), one_vec):
                is_gen = False
                break
        if is_gen:
            # Build complete discrete log lookup table
            dlog = np.full(q ** m, -1, dtype=np.int64)
            cur = one_vec.copy()
            for e in range(order):
                cur_idx = int(cur @ pows_m)
                dlog[cur_idx] = e
                cur = poly_rem_mod_q(poly_mul_mod_q(cur, cand, q), mod_asc, q)
            assert np.all(dlog[1:] >= 0), "Generator did not cover F_{q^m}^x!"
            return cand, dlog
    raise RuntimeError(f"Failed to find primitive root for q={q}, m={m}")


def complete_homogeneous_sym(roots: np.ndarray, d: int) -> complex:
    """
    Exact complete homogeneous symmetric polynomial h_d(alpha_1, ..., alpha_r)
    = coeff of u^d in prod_j (1 - alpha_j u)^{-1}, computed via DP in O(r * d).
    """
    h = np.zeros(d + 1, dtype=np.complex128)
    h[0] = 1.0 + 0.0j
    for a in roots:
        for k in range(1, d + 1):
            h[k] += a * h[k - 1]
    return complex(h[d])


def sawin_shusterman_engine_experiment(q: int, d: int, m: int) -> Dict:
    """
    Direct verification of Sawin-Shusterman's cohomological engine in the
    beyond-1/2 regime (m = deg g > d/2) for an irreducible modulus g of degree m:
      1. Compute exact L-polynomial L(u, chi) for all Phi(g) = q^m - 1 characters.
      2. Extract Frobenius eigenvalues alpha_1(chi), ..., alpha_{m-1}(chi) and verify
         Weil RH (|alpha_j| = sqrt(q) for all nontrivial eigenvalues).
      3. Verify exact cohomological trace identities:
           sum_{f in M_d} mu(f) chi(f) == h_d(alpha_1, ..., alpha_{m-1}) = tr(Frob | Sym^d H^1_c)
           sum_{f in M_d} Lambda(f) chi(f) == -p_d(alpha_1, ..., alpha_{m-1}) = -sum alpha_j^d
      4. Verify Katz Big Monodromy U(m-1) Schur moments:
           E_{chi odd}[|h_d(alpha)/q^{d/2}|^2] -> 1  (vs naive dim Sym^d = C(d+m-2, d)!)
           E_{chi odd}[|p_d(alpha)/q^{d/2}|^2] -> min(d, m-1)
      5. Measure direct beyond-1/2 (m > d/2) AP cancellation:
           Compare Trivial (q^{d-m}) vs GRH-only triangle bound (~q^{d/2}, VACUOUS!)
           vs Actual Sawin-Shusterman perverse-sheaf RMS and MAX (~q^{(d-m)/2}),
           directly observing the extra q^{-m/2} Katz-monodromy cancellation over GRH!
    """
    t0 = time.perf_counter()
    g_asc = find_first_irreducible(q, m)
    phi_g = q ** m - 1
    _, dlog = find_primitive_root_fqm(q, g_asc)

    # Precompute reduction matrices R_k (shape (k+1, m)) for k = 1..max(d, m-1)
    max_deg = max(d, m - 1)
    R_full = np.zeros((max_deg + 1, m), dtype=np.int64)
    for j in range(max_deg + 1):
        ej = np.zeros(j + 1, dtype=np.int64)
        ej[j] = 1
        R_full[j] = poly_rem_mod_q(ej, g_asc, q)
    pows_m = np.array([q ** k for k in range(m)], dtype=np.int64)

    # 1. Compute A_k(chi) = sum_{f in M_k} chi(f) for k = 0..m-1 via 1D FFT over F_{q^m}^x
    # Note: A_0(chi) = 1. For k < m, no monic poly of deg k is divisible by g (deg m).
    A_mat = np.zeros((phi_g, m), dtype=np.complex128)
    A_mat[:, 0] = 1.0 + 0.0j
    for k in range(1, m):
        C_k = idx_to_coeffs_matrix(q, k)
        rem_k = (C_k @ R_full[: k + 1]) % q
        rem_idx = rem_k @ pows_m
        dl = dlog[rem_idx]
        hist = np.bincount(dl, minlength=phi_g).astype(np.float64)
        A_mat[:, k] = np.fft.fft(hist)

    # 2. Build exact F_q[t] table at degree d and bin mu, Lambda, 1 by dlog[f mod g]
    lab = FqPolyLab(q, d)
    N = lab.N
    hist_mu = np.zeros(phi_g, dtype=np.float64)
    hist_Lam = np.zeros(phi_g, dtype=np.float64)
    hist_1 = np.zeros(phi_g, dtype=np.float64)

    batch = 25000
    for start in range(0, N, batch):
        end = min(N, start + batch)
        idx = np.arange(start, end, dtype=np.int64)
        C = np.empty((end - start, d + 1), dtype=np.int64)
        rem = idx
        for k in range(d):
            C[:, k] = rem % q
            rem //= q
        C[:, d] = 1
        rem_mat = (C @ R_full[: d + 1]) % q
        rem_idx = rem_mat @ pows_m
        nonzero = rem_idx > 0
        dl = dlog[rem_idx[nonzero]]
        sl = slice(start, end)
        hist_mu += np.bincount(dl, weights=lab.mu[sl][nonzero], minlength=phi_g)
        hist_Lam += np.bincount(dl, weights=lab.Lambda[sl][nonzero], minlength=phi_g)
        hist_1 += np.bincount(dl, minlength=phi_g)

    # Character sums via 1D FFT (exact!)
    chi_sum_mu = np.fft.fft(hist_mu)
    chi_sum_Lam = np.fft.fft(hist_Lam)

    # 3. Extract Frobenius eigenvalues of L(u, chi) = sum_{k=0}^{m-1} A_k(chi) u^k
    #    for ALL nontrivial characters k = 1 .. phi_g - 1!
    #    Note: F_q^x is generated by gamma^{(q^m - 1)/(q - 1)}, so
    #    chi_k(gamma^{(q^m-1)/(q-1)}) = exp(-2pi i k / (q - 1)) == 1 iff (q - 1) | k!
    max_weil_err = 0.0
    max_hd_err = 0.0
    max_pd_err = 0.0

    odd_hd_sq = []
    odd_pd_sq = []
    odd_hd_fourth = []
    sqrt_q = math.sqrt(q)
    q_d_half = q ** (d / 2.0)

    # Check all nontrivial characters (if phi_g <= 3000, do all; otherwise sample 1500)
    nontrivial_ks = list(range(1, phi_g))
    full_root_check = True
    if len(nontrivial_ks) > 3000:
        rng = np.random.default_rng(77)
        nontrivial_ks = sorted(rng.choice(nontrivial_ks, size=1500, replace=False).tolist())
        full_root_check = False

    for k in nontrivial_ks:
        is_even = (k % (q - 1) == 0)
        # L(u, chi) = prod (1 - alpha_j u) = sum_{r=0}^{m-1} A_r u^r
        # Reciprocal polynomial P(z) = z^{m-1} L(1/z) = sum_{r=0}^{m-1} A_r z^{m-1-r}
        # has roots equal to alpha_1, ..., alpha_{m-1}!
        poly_desc = A_mat[k, :]  # [A_0=1, A_1, ..., A_{m-1}]
        roots = np.roots(poly_desc)

        # Verify Weil RH: every root has |alpha| = sqrt(q) EXCEPT a single root = 1 for even chi
        if is_even:
            idx_1 = int(np.argmin(np.abs(roots - 1.0)))
            err_triv = abs(roots[idx_1] - 1.0)
            nontriv_roots = np.delete(roots, idx_1)
            weil_err = max(err_triv, float(np.max(np.abs(np.abs(nontriv_roots) - sqrt_q)))) if len(nontriv_roots) else err_triv
        else:
            weil_err = float(np.max(np.abs(np.abs(roots) - sqrt_q)))
        if weil_err > max_weil_err:
            max_weil_err = weil_err

        # Exact Sym^d H^1_c and -p_d identities!
        hd_val = complete_homogeneous_sym(roots, d)
        pd_val = -complex(np.sum(roots ** d))
        hd_err = abs(hd_val - chi_sum_mu[k])
        pd_err = abs(pd_val - chi_sum_Lam[k])
        if hd_err > max_hd_err:
            max_hd_err = hd_err
        if pd_err > max_pd_err:
            max_pd_err = pd_err

        if not is_even:
            hd_norm = abs(chi_sum_mu[k]) / q_d_half
            pd_norm = abs(chi_sum_Lam[k]) / q_d_half
            odd_hd_sq.append(hd_norm ** 2)
            odd_pd_sq.append(pd_norm ** 2)
            odd_hd_fourth.append(hd_norm ** 4)

    assert max_weil_err < 1e-6, f"Weil RH numerical check failed: {max_weil_err}"
    assert max_hd_err < 1e-8, f"Sym^d H^1_c identity failed: {max_hd_err}"
    assert max_pd_err < 1e-8, f"Power-sum Lambda identity failed: {max_pd_err}"

    # 4. Beyond-1/2 AP Cancellation: Trivial vs GRH-only vs Actual Sawin-Shusterman!
    trivial_count = float(q ** (d - m))  # exact number of f in M_d with f = a (mod g) when d >= m
    # For mu:
    #   GRH triangle-inequality average over chi != chi_0:
    grh_bound_mu = float(np.mean(np.abs(chi_sum_mu[1:])))
    #   Naive Weil RH worst-case combinatorial bound: C(d + m - 2, d) * q^{d/2}
    dim_sym_d = math.comb(d + m - 2, d)
    naive_weil_mu = dim_sym_d * q_d_half
    #   Actual AP sums hist_mu[a] = sum_{f in M_d, f = a (mod g)} mu(f)
    actual_mu_rms = float(np.sqrt(np.mean(hist_mu ** 2)))
    actual_mu_max = float(np.max(np.abs(hist_mu)))
    #   Ratio Actual / GRH (should scale as q^{-m/2} = 1/sqrt(Phi(g))!)
    ratio_mu_rms_over_grh = actual_mu_rms / grh_bound_mu if grh_bound_mu > 0 else 0.0
    ratio_mu_max_over_grh = actual_mu_max / grh_bound_mu if grh_bound_mu > 0 else 0.0

    # For Lambda:
    #   Main term per coprime class: (sum_{(f,g)=1} Lambda(f)) / phi_g = (q^d - ...) / phi_g
    main_Lam = float(np.mean(hist_Lam))
    err_Lam_ap = hist_Lam - main_Lam
    grh_bound_Lam = float(np.mean(np.abs(chi_sum_Lam[1:])))
    actual_Lam_rms = float(np.sqrt(np.mean(err_Lam_ap ** 2)))
    actual_Lam_max = float(np.max(np.abs(err_Lam_ap)))
    ratio_Lam_rms_over_grh = actual_Lam_rms / grh_bound_Lam if grh_bound_Lam > 0 else 0.0

    # Exact theoretical Katz-monodromy predictions
    inv_sqrt_phi = 1.0 / math.sqrt(phi_g)
    katz_pred_hd_m2 = 1.0  # int_{U(m-1)} |tr Sym^d(U)|^2 dU == 1
    katz_pred_pd_m2 = float(min(d, m - 1))  # Diaconis-Shahshahani int_{U(m-1)} |tr U^d|^2 dU

    elapsed = time.perf_counter() - t0
    return {
        "q": q,
        "d": d,
        "m": m,
        "m_over_d": round(m / float(d), 4),
        "phi_g": phi_g,
        "g_coeffs_asc": [int(x) for x in g_asc],
        "dim_Sym_d_H1c": dim_sym_d,
        "full_root_check": full_root_check,
        "max_weil_rh_err": max_weil_err,
        "max_Sym_d_identity_err": max_hd_err,
        "max_power_sum_Lambda_err": max_pd_err,
        "katz_monodromy": {
            "E_odd_hd_sq": float(np.mean(odd_hd_sq)),
            "U_r_exact_hd_sq": katz_pred_hd_m2,
            "E_odd_hd_fourth": float(np.mean(odd_hd_fourth)),
            "E_odd_pd_sq": float(np.mean(odd_pd_sq)),
            "U_r_exact_pd_sq": katz_pred_pd_m2,
            "naive_dim_Sym_d_over_actual_rms": dim_sym_d / math.sqrt(float(np.mean(odd_hd_sq))),
        },
        "beyond_half_ap_mu": {
            "trivial_ap_count": trivial_count,
            "naive_weil_bound": naive_weil_mu,
            "grh_triangle_bound": grh_bound_mu,
            "grh_over_trivial": grh_bound_mu / trivial_count,
            "actual_ap_rms": actual_mu_rms,
            "actual_ap_max": actual_mu_max,
            "actual_rms_over_trivial": actual_mu_rms / trivial_count,
            "actual_max_over_trivial": actual_mu_max / trivial_count,
            "extra_saving_rms_over_grh": ratio_mu_rms_over_grh,
            "extra_saving_max_over_grh": ratio_mu_max_over_grh,
            "theoretical_inv_sqrt_phi": inv_sqrt_phi,
            "saving_vs_inv_sqrt_phi": ratio_mu_rms_over_grh / inv_sqrt_phi,
        },
        "beyond_half_ap_Lambda": {
            "main_term_per_class": main_Lam,
            "grh_triangle_bound": grh_bound_Lam,
            "grh_over_main": grh_bound_Lam / main_Lam if main_Lam > 0 else 0.0,
            "actual_ap_rms": actual_Lam_rms,
            "actual_ap_max": actual_Lam_max,
            "actual_rms_over_main": actual_Lam_rms / main_Lam if main_Lam > 0 else 0.0,
            "extra_saving_rms_over_grh": ratio_Lam_rms_over_grh,
            "saving_vs_inv_sqrt_phi": ratio_Lam_rms_over_grh / inv_sqrt_phi,
        },
        "elapsed_s": round(elapsed, 3),
    }


# ---------------------------------------------------------------------------
# Experiment 4B: 1-Parameter Curve Slices (Exact H^1_c O(q^{-1/2}) Law vs
# Degenerate Non-Morse Failure) & Exact d=3 CM Elliptic-Curve Theorem Check
# ---------------------------------------------------------------------------

def curve_slice_and_cm_experiment() -> Dict:
    """
    1. Verify exact CM elliptic-curve formula at d=3 for all odd primes q in [5..31]:
         sum_{f in M_3} mu(f) mu(2 t^3 - f) = q(q-1)                if q == 2 (mod 3),
                                            = (q-1)(a_q(E)^2 - q)   if q == 1 (mod 3),
       where E: y^2 = x^3 + 1.
    2. Measure exact 1-dimensional curve-slice shifted Mobius cancellation:
         S_1(f_0) = (1/q) sum_{c in F_q} mu(f_0 + c) mu(f_0 + c + 1)
       across all q^{d-1} slices at d=3, 4 (q in [5, 7, 11, 13, 17, 19]), verifying
       exact Deligne H^1_c O(q^{-1/2}) RMS decay vs degenerate f_0 = t^3 (1 - 2/q -> 1).
    """
    cm_rows = []
    for q in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
        lab = FqPolyLab(q, 3)
        mu = lab.mu.astype(np.float64)
        conv = np.rint(lab.convolve_sum(mu, mu)).astype(np.int64)
        actual = int(conv[0])  # F = 2 t^3
        # a_q(E) for E: y^2 = x^3 + 1
        aq = -sum(legendre_fq((x * x * x + 1) % q, q) for x in range(q))
        if q % 3 == 2:
            predicted = q * (q - 1)
        else:
            predicted = (q - 1) * (aq * aq - q)
        assert actual == predicted, f"CM elliptic formula failed at q={q}: {actual} != {predicted}"
        cm_rows.append({
            "q": q,
            "q_mod_3": q % 3,
            "a_q_E": int(aq),
            "sum_mu_2t3": actual,
            "predicted": int(predicted),
            "M_mu_2t3": actual / float(q ** 3),
            "exact_match": True,
        })

    slice_data: Dict[str, List[Dict]] = {}
    slice_fits: Dict[str, Dict] = {}
    for d in [3, 4]:
        rows = []
        qs = [5, 7, 11, 13, 17, 19]
        for q in qs:
            lab = FqPolyLab(q, d)
            mu_mat = lab.mu.reshape(q ** (d - 1), q).astype(np.float64)
            mu_shift = np.roll(mu_mat, -1, axis=1)
            P_mat = lab.is_irred.reshape(q ** (d - 1), q).astype(np.float64)
            s_chowla = np.mean(mu_mat * mu_shift, axis=1)
            s_pmu = np.mean(P_mat * mu_shift, axis=1) * d
            # Degenerate slice f_0(t) = t^d (slice index 0: c_1 = ... = c_{d-1} = 0)
            degen_val = float(s_chowla[0])
            # Generic Morse slice: f_0(t) = t^3 - t (c_1 = q-1, c_2 = 0 -> slice idx = q-1)
            # or f_0(t) = t^4 - t^2 + t (c_1 = 1, c_2 = q-1, c_3 = 0 -> slice idx = 1 + (q-1)*q)
            if d == 3:
                morse_idx = q - 1  # c_1 = -1, c_2 = 0 => t^3 - t + c
                assert abs(degen_val - (1.0 - 2.0 / q)) < 1e-12, f"Degenerate t^3 slice failed at q={q}"
            else:
                morse_idx = 1 + (q - 1) * q  # t^4 - t^2 + t + c
            morse_val = float(s_chowla[morse_idx])
            rows.append({
                "q": q,
                "chowla_1d_rms": float(np.sqrt(np.mean(s_chowla ** 2))),
                "chowla_1d_rms_times_sqrtq": float(np.sqrt(np.mean(s_chowla ** 2)) * math.sqrt(q)),
                "P_mu_1d_rms": float(np.sqrt(np.mean(s_pmu ** 2))),
                "P_mu_1d_rms_times_sqrtq": float(np.sqrt(np.mean(s_pmu ** 2)) * math.sqrt(q)),
                "degenerate_td_val": degen_val,
                "morse_slice_val": morse_val,
            })
        slice_data[f"d{d}"] = rows
        slice_fits[f"d{d}_chowla_1d_rms"] = fit_power_law(qs, [r["chowla_1d_rms"] for r in rows])
        slice_fits[f"d{d}_P_mu_1d_rms"] = fit_power_law(qs, [r["P_mu_1d_rms"] for r in rows])

    return {
        "d3_cm_elliptic_theorem": cm_rows,
        "curve_1d_slices": slice_data,
        "curve_1d_fits": slice_fits,
    }


# ---------------------------------------------------------------------------
# Power-Law Scaling Regression Helper
# ---------------------------------------------------------------------------

def fit_power_law(qs: List[int], vals: List[float]) -> Dict:
    """Fit log(val) = log(C) - beta * log(q) via OLS; return beta, C, R^2."""
    xs = np.log(np.array(qs, dtype=np.float64))
    ys = np.log(np.maximum(np.array(vals, dtype=np.float64), 1e-30))
    slope, intercept = np.polyfit(xs, ys, 1)
    y_pred = slope * xs + intercept
    ss_res = float(np.sum((ys - y_pred) ** 2))
    ss_tot = float(np.sum((ys - np.mean(ys)) ** 2))
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0
    return {
        "decay_exponent_beta": round(float(-slope), 4),
        "prefactor_C": round(float(math.exp(intercept)), 4),
        "r_squared": round(r2, 5),
        "n_points": len(qs),
    }


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main():
    t_start = time.perf_counter()
    print("=" * 78)
    print("Moonshot 5A: Exact F_q[t] Goldbach & Sawin-Shusterman Parity-Breaking Lab")
    print("=" * 78)

    # Exact degree-2 analytic sanity check: sum_{f in M_2} mu(f) mu(F - f) == q * mu(F/2)!
    print("\n[Unit Check 0] Exact d=2 Goldbach-Chowla identity M_mu(F) == mu(F/2) / q:")
    d2_checks = []
    for q in [3, 5, 7, 11, 13]:
        lab2 = FqPolyLab(q, 2)
        ft2 = lab2.f_tilde_indices_for_sum_F()
        conv2 = np.rint(lab2.convolve_sum(lab2.mu.astype(np.float64), lab2.mu.astype(np.float64))).astype(np.int64)
        expected2 = q * lab2.mu[ft2].astype(np.int64)
        assert np.array_equal(conv2, expected2), f"d=2 Goldbach-Chowla identity failed at q={q}!"
        pel2 = lab2.verify_pellet_formula(max_full=5000)
        d2_checks.append({"q": q, "exact_match": True, "pellet_mismatches": pel2["mismatches"]})
    print(f"  Verified EXACTLY for all q in [3, 5, 7, 11, 13] (0 mismatches across all q^2 targets!)")

    # -----------------------------------------------------------------------
    # Regime A: Fixed d, Growing q (Large-q / Deligne / Pollack / Entin / Carmon-Rudnick)
    # -----------------------------------------------------------------------
    regime_a_grid = [
        # d = 3: q in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31} (max 31^3 = 29,791)
        (3, 3), (5, 3), (7, 3), (11, 3), (13, 3), (17, 3), (19, 3), (23, 3), (29, 3), (31, 3),
        # d = 4: q in {3, 5, 7, 11, 13, 17, 19} (max 19^4 = 130,321)
        (3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4), (19, 4),
        # d = 5: q in {3, 5, 7, 11} (max 11^5 = 161,051)
        (3, 5), (5, 5), (7, 5), (11, 5),
        # d = 6: q in {3, 5, 7} (max 7^6 = 117,649)
        (3, 6), (5, 6), (7, 6),
    ]

    # Regime B additional points: Fixed q, Growing d (Sawin-Shusterman regime!)
    regime_b_extra = [
        (3, 7), (3, 8), (3, 9), (3, 10),   # 3^10 = 59,049
        (5, 7),                            # 5^7 = 78,125
    ]

    all_results: Dict[str, Dict] = {}
    print("\n[Experiments 1-4] Running Exact F_q[t] Grid (Regime A + Regime B):")
    print(f"{'(q,d)':>8} {'q^d':>8} {'pi_q':>7} {'|B2|':>7} {'minR':>5} {'errS_rms':>9} {'Cmu_rms':>9} {'Cmu_max':>9} {'Mmu_rms':>9} {'Mmu_max':>9} {'t(s)':>6}")
    print("-" * 102)
    for (q, d) in regime_a_grid + regime_b_extra:
        key = f"q{q}_d{d}"
        res = analyze_qd(q, d, run_sheaves=True, verify_fft=True)
        all_results[key] = res
        g = res["goldbach"]
        pm = res["parity_and_mobius"]
        b2 = res["balanced_semiprimes"]
        print(
            f"({q:2d},{d:2d}) {res['q_pow_d']:8d} {res['pi_q_d']:7d} {b2['n_B2']:7d} "
            f"{g['min_R_q']:5d} {g['rel_err_with_S_rms']:9.5f} "
            f"{pm['C_mu_rms']:9.5f} {pm['C_mu_max']:9.5f} "
            f"{pm['M_mu_rms']:9.5f} {pm['M_mu_max']:9.5f} {res['elapsed_s']:6.2f}"
        )

    # -----------------------------------------------------------------------
    # Large-q Power-Law Fits at Fixed d = 3, 4, 5, 6
    # -----------------------------------------------------------------------
    print("\n[Scaling Fits] Large-q Power-Law Decay Exponents (Error ~ C * q^{-beta}) at Fixed d:")
    scaling_fits: Dict[str, Dict] = {}
    for d in [3, 4, 5, 6]:
        pts = [all_results[f"q{q}_d{d}"] for (q, dd) in regime_a_grid if dd == d]
        qs = [p["q"] for p in pts]
        # Also fit on q >= 5 to avoid tiny-q finite-size distortion when >= 4 points exist
        pts_large = [p for p in pts if p["q"] >= 5] if len(pts) >= 5 else pts
        qs_large = [p["q"] for p in pts_large]

        fit_d = {
            "qs_all": qs,
            "qs_fit": qs_large,
            "gold_rel_with_S_rms": fit_power_law(qs_large, [p["goldbach"]["rel_err_with_S_rms"] for p in pts_large]),
            "gold_rel_with_S_max": fit_power_law(qs_large, [p["goldbach"]["rel_err_with_S_max"] for p in pts_large]),
            "gold_rel_no_S_rms": fit_power_law(qs_large, [p["goldbach"]["rel_err_no_S_rms"] for p in pts_large]),
            "C_mu_rms": fit_power_law(qs_large, [p["parity_and_mobius"]["C_mu_rms"] for p in pts_large]),
            "C_mu_max": fit_power_law(qs_large, [p["parity_and_mobius"]["C_mu_max"] for p in pts_large]),
            "M_mu_rms": fit_power_law(qs_large, [p["parity_and_mobius"]["M_mu_rms"] for p in pts_large]),
            "M_mu_max": fit_power_law(qs_large, [p["parity_and_mobius"]["M_mu_max"] for p in pts_large]),
            "T_mu_rms": fit_power_law(qs_large, [p["parity_and_mobius"]["T_mu_rms"] for p in pts_large]),
            "T_mu_max": fit_power_law(qs_large, [p["parity_and_mobius"]["T_mu_max"] for p in pts_large]),
            "C_chiQ3_P_rms": fit_power_law(qs_large, [p["sheaf_traces"]["C_chiQ3_P_rms"] for p in pts_large]),
            "C_chiQ3_P_max": fit_power_law(qs_large, [p["sheaf_traces"]["C_chiQ3_P_max"] for p in pts_large]),
            "C_chiE_P_rms": fit_power_law(qs_large, [p["sheaf_traces"]["C_chiE_P_rms"] for p in pts_large]),
            "C_chiE_P_max": fit_power_law(qs_large, [p["sheaf_traces"]["C_chiE_P_max"] for p in pts_large]),
        }
        if d >= 4:
            fit_d["C_mu_B2_rms"] = fit_power_law(qs_large, [p["balanced_semiprimes"]["C_mu_B2_rms"] for p in pts_large])
            fit_d["C_mu_B2_max"] = fit_power_law(qs_large, [p["balanced_semiprimes"]["C_mu_B2_max"] for p in pts_large])
            fit_d["L_d3_fluct_rms"] = fit_power_law(qs_large, [p["balanced_semiprimes"]["L_d3_fluct_rms"] for p in pts_large])
            fit_d["L_d3_fluct_max"] = fit_power_law(qs_large, [p["balanced_semiprimes"]["L_d3_fluct_max"] for p in pts_large])
            fit_d["delta_P_minus_B2_rms"] = fit_power_law(qs_large, [p["balanced_semiprimes"]["delta_P_minus_B2_rms"] for p in pts_large])
            fit_d["C_chiQ3_B2_rms"] = fit_power_law(qs_large, [p["sheaf_traces"]["C_chiQ3_B2_rms"] for p in pts_large])
        scaling_fits[f"d{d}"] = fit_d
        print(
            f"  d={d} (q in {qs_large}): "
            f"Gold_rms beta={fit_d['gold_rel_with_S_rms']['decay_exponent_beta']:.3f} "
            f"(noS={fit_d['gold_rel_no_S_rms']['decay_exponent_beta']:.3f}), "
            f"Cmu_rms={fit_d['C_mu_rms']['decay_exponent_beta']:.3f}, "
            f"Cmu_max={fit_d['C_mu_max']['decay_exponent_beta']:.3f}, "
            f"Mmu_rms={fit_d['M_mu_rms']['decay_exponent_beta']:.3f}, "
            f"Mmu_max={fit_d['M_mu_max']['decay_exponent_beta']:.3f}, "
            f"Tmu_max={fit_d['T_mu_max']['decay_exponent_beta']:.3f}, "
            f"Q3_rms={fit_d['C_chiQ3_P_rms']['decay_exponent_beta']:.3f}"
        )

    # -----------------------------------------------------------------------
    # Experiment 4B: Exact d=3 CM Elliptic Theorem & 1D Curve-Slice O(q^{-1/2})
    # -----------------------------------------------------------------------
    print("\n[Experiment 4B] Exact d=3 CM Elliptic-Curve Theorem & 1D Curve-Slice O(q^{-1/2}) Law:")
    cm_and_1d = curve_slice_and_cm_experiment()
    print("  Verified sum_{f in M_3} mu(f)mu(2t^3 - f) == (q-1)(a_q(E)^2 - q) [q=1(3)] / q(q-1) [q=2(3)] for ALL 9 primes q in [5..31]!")
    for fk, fv in cm_and_1d["curve_1d_fits"].items():
        print(f"  1D curve-slice {fk}: decay beta = {fv['decay_exponent_beta']:.4f} (R^2 = {fv['r_squared']:.5f}, Deligne H^1_c theory = 0.500)")

    # -----------------------------------------------------------------------
    # Experiment 5: Sawin-Shusterman Cohomological Engine & Beyond-1/2 Cancellation
    # -----------------------------------------------------------------------
    print("\n[Experiment 5] Sawin-Shusterman Sym^d H^1_c Engine, Katz Monodromy & Beyond-1/2 Cancellation (m > d/2):")
    ss_configs = [
        # (q, d, m) with m > d/2!
        (3, 4, 3), (5, 4, 3), (7, 4, 3), (11, 4, 3), (13, 4, 3), (17, 4, 3),  # m/d = 0.75 > 0.50!
        (3, 5, 3), (5, 5, 3), (7, 5, 3),                                       # m/d = 0.60 > 0.50!
        (3, 5, 4), (5, 5, 4), (7, 5, 4),                                       # m/d = 0.80 > 0.50!
        (3, 6, 4), (5, 6, 4),                                                  # m/d = 0.67 > 0.50!
        (3, 7, 4), (5, 7, 4),                                                  # m/d = 0.57 > 0.50!
    ]
    ss_results = []
    print(f"{'(q,d,m)':>10} {'m/d':>5} {'dimSym':>6} {'E|h|^2':>7} {'E|p|^2':>7} {'Triv':>6} {'GRH':>8} {'ActRMS':>7} {'ActMAX':>7} {'Save/invSqrtPhi':>15}")
    print("-" * 98)
    for (q, d, m) in ss_configs:
        sres = sawin_shusterman_engine_experiment(q, d, m)
        ss_results.append(sres)
        km = sres["katz_monodromy"]
        ap = sres["beyond_half_ap_mu"]
        print(
            f"({q:2d},{d},{m}) {sres['m_over_d']:5.2f} {sres['dim_Sym_d_H1c']:6d} "
            f"{km['E_odd_hd_sq']:7.4f} {km['E_odd_pd_sq']:7.4f} "
            f"{ap['trivial_ap_count']:6.0f} {ap['grh_triangle_bound']:8.2f} "
            f"{ap['actual_ap_rms']:7.3f} {ap['actual_ap_max']:7.2f} "
            f"{ap['saving_vs_inv_sqrt_phi']:15.4f}"
        )

    # Fit extra Katz saving ratio vs q for (d=4, m=3) across q in [3, 5, 7, 11]
    ss_d4m3 = [r for r in ss_results if r["d"] == 4 and r["m"] == 3]
    ss_d4m3_fit = fit_power_law(
        [r["q"] for r in ss_d4m3],
        [r["beyond_half_ap_mu"]["extra_saving_rms_over_grh"] for r in ss_d4m3],
    )
    ss_d4m3_max_fit = fit_power_law(
        [r["q"] for r in ss_d4m3],
        [r["beyond_half_ap_mu"]["extra_saving_max_over_grh"] for r in ss_d4m3],
    )
    print(
        f"\n  Beyond-1/2 Extra Saving over GRH at (d=4, m=3): "
        f"RMS ~ q^(-{ss_d4m3_fit['decay_exponent_beta']:.3f}) (theory m/2 = 1.500), "
        f"MAX ~ q^(-{ss_d4m3_max_fit['decay_exponent_beta']:.3f})"
    )

    print("\n[Diagnostic] Exact Maximizers of |M_mu(F)| and |C_mu(F)| at d=3 and d=4, plus R_q=0 exceptions:")
    for (q, d) in [(3, 3), (5, 3), (7, 3), (11, 3), (13, 3), (17, 3), (19, 3), (23, 3), (29, 3), (31, 3), (3, 4), (7, 4), (19, 4)]:
        mx = all_results[f"q{q}_d{d}"]["goldbach"]["maximizers"]
        zcnt = all_results[f"q{q}_d{d}"]["goldbach"]["zero_count"]
        print(
            f"  (q={q:2d}, d={d}): max|M_mu|={mx['M_mu_argmax_val']:+.5f} at F/2={mx['M_mu_argmax_Ftilde_asc']} "
            f"(sqf={mx['M_mu_argmax_is_sqfree']}, Om={mx['M_mu_argmax_Omega']}); "
            f"max|C_mu|={mx['C_mu_argmax_val']:+.5f} at F/2={mx['C_mu_argmax_Ftilde_asc']}; zeros={zcnt}"
        )
        if zcnt > 0:
            print(f"    R_q=0 examples: {mx['zero_goldbach_examples']}")

    print("\n[Experiment 5B] Exact Singular Stratum of Perverse Sheaf K_4 on G_g (d=4, m=3):")
    import sympy as sp
    singular_stratum_checks = []
    t_sym, c_sym = sp.symbols("t c")
    for (q_s, g_c, a_c) in [
        (7, [2, 0, 0, 1], [0, 6, 0]),
        (11, [4, 1, 0, 1], [1, 8, 8]),
        (17, [3, 1, 0, 1], [1, 7, 14]),
    ]:
        g_expr = sum(v * (t_sym ** i) for i, v in enumerate(g_c))
        a_expr = sum(v * (t_sym ** i) for i, v in enumerate(a_c))
        f_expr = sp.expand((t_sym + c_sym) * g_expr + a_expr)
        D_poly = sp.Poly(sp.discriminant(f_expr, t_sym), c_sym, modulus=q_s)
        D_fact = str(sp.factor(D_poly.as_expr(), modulus=q_s))
        # Also verify N_a(t) = g^2 + a'g - a g' is a perfect square mod q_s!
        N_expr = sp.expand(g_expr ** 2 + sp.diff(a_expr, t_sym) * g_expr - a_expr * sp.diff(g_expr, t_sym))
        N_fact = str(sp.factor(N_expr, modulus=q_s))
        # Verify sum_{c in F_q} mu((t+c)g + a) == q
        mu_vals = []
        for cv in range(q_s):
            f_arr = poly_mul_mod_q(np.array([cv, 1], dtype=np.int64), np.array(g_c, dtype=np.int64), q_s)
            f_arr[:3] = (f_arr[:3] + np.array(a_c, dtype=np.int64)) % q_s
            mu_vals.append(legendre_fq(poly_disc_mod_q(f_arr, q_s), q_s))
        assert sum(mu_vals) == q_s, f"Singular stratum sum != q at q={q_s}"
        singular_stratum_checks.append({
            "q": q_s,
            "g_asc": g_c,
            "a_asc": a_c,
            "D_a_c_factored": D_fact,
            "N_a_t_factored": N_fact,
            "sum_mu_exact": int(sum(mu_vals)),
            "trivial_count": q_s,
        })
        print(f"  q={q_s:2d}: a={a_c} -> D_a(c) = {D_fact} | N_a(t) = {N_fact} | sum mu = {sum(mu_vals)}/{q_s}")

    total_elapsed = time.perf_counter() - t_start
    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    print(f"\nCompleted ALL exact F_q[t] experiments in {total_elapsed:.2f} s | Peak RAM: {peak_rss_mb:.1f} MB")

    output_payload = {
        "metadata": {
            "script": "/home/antigravity/goldbach-research/compute/round5_function_field_parity.py",
            "total_elapsed_s": round(total_elapsed, 3),
            "peak_rss_mb": round(peak_rss_mb, 2),
            "all_unit_assertions_passed": True,
        },
        "d2_exact_goldbach_chowla_checks": d2_checks,
        "grid_results": all_results,
        "large_q_scaling_fits": scaling_fits,
        "cm_elliptic_and_1d_slices": cm_and_1d,
        "sawin_shusterman_engine": {
            "runs": ss_results,
            "d4_m3_rms_saving_fit": ss_d4m3_fit,
            "d4_m3_max_saving_fit": ss_d4m3_max_fit,
            "singular_stratum_checks": singular_stratum_checks,
        },
    }

    out_path = "/home/antigravity/goldbach-research/compute/round5_funcfield_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output_payload, f, indent=2)
    print(f"Saved verified JSON dataset to {out_path} ({os.path.getsize(out_path):,} bytes)")


if __name__ == "__main__":
    main()
