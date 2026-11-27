# Round 3B Lean 4 Formalization Report: Obstructions, Palindromic Symmetries, Mean-Zero Pure-Spectral Reduction & PSD Asymmetry

**Project**: `/home/antigravity/goldbach-research/lean` (`GoldbachResearch`)  
**New Module**: [`GoldbachResearch/ObstructionsAndSymmetries.lean`](file:///home/antigravity/goldbach-research/lean/GoldbachResearch/ObstructionsAndSymmetries.lean) (1,595 lines, 55 audited headline theorems)  
**Toolchain**: Lean `4.36.0` (Release) & Lake `5.0.0` (zero external dependencies / zero Mathlib)  
**Integrity Status**: **100% KERNEL-VERIFIED** — **0 `sorry`**, **0 `admit`**, **0 `unsafe`**, **0 custom global `axiom`s**, **0 warnings**, **0 `native_decide`** across all 55 newly audited theorems (and all 154 pure-kernel theorems across the full 11-file project).

---

## 1. Executive Summary

We extended the verified `GoldbachResearch` library (10 files, 6,234 lines, 102 audited theorems) with [`GoldbachResearch/ObstructionsAndSymmetries.lean`](file:///home/antigravity/goldbach-research/lean/GoldbachResearch/ObstructionsAndSymmetries.lean), bringing the complete formalization to **11 files, 7,894 lines, and 157 audited headline theorems** without modifying a single line of the 8 existing proof modules (`Defs.lean`, `Reductions.lean`, `CharacterFilter.lean`, `BoundedVerification.lean`, `ConditionalBridge.lean`, `EvenOddDeficit.lean`, `L2PositivityLaw.lean`, `VaughanOperatorSplit.lean`):

| Module | Role | Lines | Clean Build Time | Audited Theorems | Axioms Used |
|---|---|---:|---:|---:|---|
| `GoldbachResearch/Defs.lean` | Core definitions & primality | 300 | `1.9s` | 3 | `[]` / `[propext]` |
| `GoldbachResearch/Reductions.lean` | Structural arithmetic & `OrderedCommRing` | 616 | `5.8s` | 14 | `[propext]` / `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/CharacterFilter.lean` | `StarDomain`, Dirichlet chars, orthogonality | 1,646 | `7.0s` | 12 | `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/BoundedVerification.lean` | Pure-kernel `N ≤ 100,000` (+ 1M native) | 905 | `16.0s` | 6 | `[propext]` (3 native-labeled) |
| `GoldbachResearch/ConditionalBridge.lean` | Analytic & Li–Liu operator master bridges | 422 | `1.1s` | 13 | `[propext]` / `[propext, Classical.choice, Quot.sound]` (1 native) |
| `GoldbachResearch/EvenOddDeficit.lean` | Candidate Law 1 (Even–Odd Deficit) | 720 | `3.5s` | 16 | `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/L2PositivityLaw.lean` | Candidate Law 3 ($L^2$ Positivity) | 761 | `2.4s` | 17 | `[propext, Quot.sound]` / `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/VaughanOperatorSplit.lean` | Candidate Law 2 (Short–Short & Vaughan) | 726 | `1.5s` | 21 | `[propext]` / `[propext, Classical.choice, Quot.sound]` |
| **`GoldbachResearch/ObstructionsAndSymmetries.lean`** | **Round 2/3 Structural Obstructions & Symmetries** | **1,595** | **`2.5s`** | **55** | **`[]` (8), `[propext]` (2), `[propext, Quot.sound]` (14), `[propext, Classical.choice, Quot.sound]` (31)** |
| `GoldbachResearch.lean` + `GoldbachResearch/Audit.lean` | Root Exports & Complete Axiom Audit | 203 | `0.29s` / `0.60s` | **157 total** | **0 `sorryAx`, 0 custom axioms, 0 `native_decide` in new code** |
| **Full Project Total (`lake clean && lake build`)** | **22 Lake jobs** | **7,894** | **`27.439s`** | **157** | **154 pure-kernel + 3 explicitly labeled Round 1 native** |

---

## 2. Theorem-by-Theorem Formalization Details

### 2.1 Candidate 3 (Theorem 1.1) — Exact Palindromic Positivity Identity & Anti-Palindromic Invariance (23 audited theorems)

Formulated over **any** linearly ordered commutative ring `OrderedCommRing R` with **zero division, zero square roots, and zero real analysis**. Using the division-free scaled reflection operators
$$\operatorname{palin2}_N(g)(n) := g(n) + g(N - n) \;\;(= 2 g_+), \qquad \operatorname{antiPalin2}_N(g)(n) := g(n) - g(N - n) \;\;(= 2 g_-), \qquad \operatorname{scale2}(g)(n) := 2 g(n),$$
we prove:

1. **Exact Scaled Palindromic & Anti-Palindromic Energy Identities** (`palin2_energy_eq`, `antiPalin2_energy_eq`, `palindromic_pythagorean_identity`, `palindromic_convolution_identity`):
   $$\|2 g_+\|_2^2 = 2\bigl(\|g\|_2^2 + C(g, N)\bigr), \qquad \|2 g_-\|_2^2 = 2\bigl(\|g\|_2^2 - C(g, N)\bigr),$$
   $$4\|g\|_2^2 = \|2 g_+\|_2^2 + \|2 g_-\|_2^2, \qquad 4 C(g, N) = \|2 g_+\|_2^2 - \|2 g_-\|_2^2.$$
2. **Exact Palindromic Positivity Identity** (`exact_palindromic_positivity_identity_two`, `exact_palindromic_positivity_identity`, `exact_palindromic_positivity_identity_expanded`):
   $$2\bigl(M_A(f, N) - E_A(f, N)\bigr) = 2\,C(f, N) - \sum_{n=1}^{N-1} \bigl((f(n) + f(N - n)) - (A(n) + A(N - n))\bigr)^2,$$
   $$4\bigl(M_A(f, N) - E_A(f, N)\bigr) = 4\,C(f, N) - 2\sum_{n=1}^{N-1} \bigl((f(n) + f(N - n)) - (A(n) + A(N - n))\bigr)^2 = \bigl(\|2 f_+\|_2^2 - \|2 f_-\|_2^2\bigr) - 2\|2 f_+ - 2 A_+\|_2^2.$$
3. **Exact Necessary & Sufficient Barrier & Palindromic Proxy Conservation Law** (`palindromic_positivity_iff`, `palindromic_relative_energy_barrier`, `palindromic_proxy_conservation_law`, `palindromic_proxy_positivity_iff`):
   - $E_A(f, N) < M_A(f, N) \iff \|2 f_+ - 2 A_+\|_2^2 < 2\,C(f, N)$.
   - Division-free relative energy-capture barrier: $E_A(f, N) \le M_A(f, N) \implies \|2 f_+ - 2 A_+\|_2^2 \cdot (\|f\|_2^2 + C(f, N)) \le C(f, N) \cdot \|2 f_+\|_2^2$.
   - Conservation law for any palindromic proxy $A = JA$: $E_A(f, N) + M_A(f, N) = \|f\|_2^2$, hence $E_A(f, N) < M_A(f, N) \iff \|f\|_2^2 < 2 M_A(f, N)$.
4. **Anti-Palindromic Invariance Theorem & Exact Shift Resolution** (`antiPalindromic_margin_invariance_reflect`, `antiPalindromic_margin_invariance_add`, `antiPalindromic_margin_invariance_palindromization`, `antiPalindromic_error_shift_identity`, `antiPalindromic_mainTerm_shift_identity`, `palindromization_error_eq_of_palindromic_target`, `palindromization_error_le_of_palindromic_target`, `palindromization_mainTerm_eq_of_palindromic_target`, `palindromization_linear_term_invariant_of_palindromic_target`, `palindromization_ratio_le_of_palindromic_target`, `palindromization_reflection_average_error_eq`, `palindromization_reflection_average_error_le`):
   - **Strict Margin Invariance**: $M_A(f, N) - E_A(f, N)$ is **strictly invariant** under proxy reflection $A \mapsto JA$, under arbitrary anti-palindromic perturbation $A \mapsto A + B$ ($B(N-n) = -B(n)$), and under palindromization $4(M_A - E_A) = M_{2A_+}(2f) - E_{2A_+}(2f)$.
   - **Subtle Algebraic Correction Caught by Lean**: Rather than $M_{A_+} = M_A$ (which fails because $-\langle A, JA\rangle = -\|A_+\|_2^2 + \|A_-\|_2^2$ carries a $+\|A_-\|_2^2$ term, witnessed explicitly by `antiPalindromic_shift_witness_4_concrete` where $4 M_A = 8 \ne 0 = M_{2A_+}(2f)$!), Lean formally proves the **exact shift identity**:
     $$4 M_A(f, N) - M_{2A_+}(2f, N) = 4 E_A(f, N) - E_{2A_+}(2f, N) = \|2 A_-\|_2^2 - 2\langle 2 f_-, 2 A_-\rangle.$$
   - For **any** target $f$ (unconditionally, with no symmetry assumption on $f$), averaging $A$ and $JA$ cancels the cross-term:
     $$E_{2A_+}(2f, N) + \|2 A_-\|_2^2 = 2\bigl(E_A(f, N) + E_{JA}(f, N)\bigr) \implies E_{2A_+}(2f, N) \le 2\bigl(E_A(f, N) + E_{JA}(f, N)\bigr).$$
   - For **palindromic targets** $f = Jf$: the linear correlation $\langle 2f, J(2A_+)\rangle = 4\langle f, JA\rangle$ is strictly invariant, BOTH $4 E_A = E_{2A_+}(2f) + \|2 A_-\|_2^2 \ge E_{2A_+}(2f)$ and $4 M_A = M_{2A_+}(2f) + \|2 A_-\|_2^2 \ge M_{2A_+}(2f)$ are inflated equally by $+\|2 A_-\|_2^2 \ge 0$, and in the certification regime $E_{2A_+}(2f) \le M_{2A_+}(2f)$ adding $A_-$ strictly degrades (never improves) the $L^2$ ratio:
     $$E_{2A_+}(2f, N)\cdot \bigl(4 M_A(f, N)\bigr) \;\le\; \bigl(4 E_A(f, N)\bigr)\cdot M_{2A_+}(2f, N).$$

---

### 2.2 Candidate 1 (Theorems 1–2) — Half-Interval Deficit Saturation & Mean-Zero Pure-Spectral Reduction (18 audited theorems)

Building directly on `CharacterFilter.lean`, `EvenOddDeficit.lean`, and `VaughanOperatorSplit.lean`:

1. **Half-Interval Deficit Saturation** (`half_interval_deficit_saturation`, `half_interval_deficit_saturation_lt_half`):
   Over any `[StarDomain R] [DecidableEq R]`, whenever $f$ is supported on $2a < N$ (in particular $1 \le n < N/2$):
   $$G(N; f) = 0 \;\wedge\; M_{\text{odd}}(f) = M_{\text{even}}(f) \;\wedge\; \Delta_\pm(f, N) = |P_{\chi_0}(f)|^2.$$
2. **Exact Reflection Character-Sum Law & Parity Selection** (`charSum_reflectWeight`, `half_interval_charSum_split`, `charSum_eq_zero_of_symmetric_odd`, `oddCharMoment_eq_zero_of_symmetric`, `charSum_eq_zero_of_antisymmetric_even`, `evenCharMoment_eq_zero_of_antisymmetric`):
   - $P_\chi(Jf) = \chi(-1)\,P_\chi(f)$ for every $N \ge 1$, every $f$, and every character $\chi \pmod N$.
   - Exact half-interval decomposition (Candidate 1 Thm 1.2(2)): $P_\chi(f) = P_\chi(\text{shortCut}_N f) + \chi(-1)\,P_\chi(J(\text{longCut}_N f))$.
   - If $f(N - a) = f(a)$ on $(0, N)$, then $P_\chi(f) = 0$ for every odd $\chi$, hence $M_{\text{odd}}(f) = 0$ and $G(f) = D(f)$ identically.
   - If $f(N - a) = -f(a)$ on $(0, N)$, then $P_\chi(f) = 0$ for every even $\chi$, hence $M_{\text{even}}(f) = 0$, $|P_{\chi_0}(f)|^2 = 0$, and $G(f) = -D(f)$ identically.
3. **Mean-Zero Symmetric Pure-Spectral Reduction** (`meanZero_pure_spectral_identity`, `symmetric_pair_product_nonneg`, `symmetric_weight_modulated_pair_nonneg`, `isGoldbach_of_meanZero_pure_spectral`, `isGoldbach_of_meanZero_symmetric_pure_spectral`, `isGoldbach_of_meanZero_symmetric_weighted_spectral`):
   - Whenever $P_{\chi_0}(f) = 0$, $|P_{\chi_0}(f)|^2 = 0$ and $\varphi(N)\,G(f) = M_{\text{even}}^{\neq \chi_0}(f) - M_{\text{odd}}(f)$ (with $\Delta_\pm(f, N) = -\varphi(N)\,G(f)$).
   - Over any `OrderedCommRing R` (**zero axioms**!), both symmetric $f(N - n) = f(n)$ and sign-changing symmetric-weight-modulated $f(n) = w(n)g(n)$ ($w(N - n) = w(n)$, $g \ge 0$ — modeling $\cos(2\pi n/N)\,\Lambda(n)$!) satisfy $f(n) f(N - n) \ge 0$ point-by-point, eliminating destructive Goldbach-pair cancellation while annihilating $P_{\chi_0}$.
   - Therefore $M_{\text{even}}^{\neq \chi_0}(f) > M_{\text{odd}}(f) + \varphi(N)\cdot \text{PrimePow}$ directly certifies `IsGoldbach N`.
4. **Pure-Kernel Pre-Wired Master Bridges (`N₀ = 100,001`)**:
   - `strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel` (wired directly to `goldbach_lt_kernel` / `goldbach_up_to_kernel`, ZERO `native_decide`),
   - `strongGoldbach_of_meanZero_symmetric_weighted_from_100k_kernel` (explicitly sign-changing symmetric weight $w(N - n) = w(n)$ modulating $g \ge 0$),
   - `strongGoldbach_of_meanZero_symmetric_from_100k_kernel` (directly symmetric $f(N - n) = f(n)$, where $M_{\text{odd}}(f) = 0$ automatically),
   - `weakGoldbach_of_meanZero_pure_spectral_from_100k_kernel`.

---

### 2.3 Candidate 2 (Theorem 2) — Abstract PSD Negative-Spectrum Asymmetry Theorem & Countermodel (9 audited theorems)

Over **any** `OrderedCommRing R` and arbitrary state space `V : Type` (**6 of the 9 theorems depend on ZERO axioms at all**!):

1. **Universal PSD Negative-Spectrum Lower Bounds** (`psd_neg_spectrum_lower_bound`, `psd_neg_spectrum_lower_bound_of_upper`, `psd_neg_spectrum_lower_bound_of_absLe`, `psd_rayleigh_lower_bound_uniform`):
   For any $P, S, T : V \to R$ with $T(v) = P(v) - S(v)$ and $P(v) \ge 0$ (PSD):
   $$-S(v) \le T(v) \qquad (\forall v \in V),$$
   so any upper bound $S(v) \le B$ (or $S(v) \le C_S Q(v)$) immediately implies $-B \le T(v)$ (or $\lambda_{\min}(T) \ge -C_S$), strictly independent of $P$.
2. **Asymmetric Two-Sided Spectral Enclosure & Goldbach-Direction Asymmetry** (`psd_two_sided_spectral_enclosure`, `psd_goldbach_upper_bound_direction`):
   - $0 \le P(v) \le C_P Q(v)$ and $|S(v)| \le C_S Q(v)$ yield $-C_S Q(v) \le T(v) \le (C_P + C_S) Q(v)$ (mirroring Candidate 2 Thm 3's $-C_1 \log N \le T_N \le 19.42(\log N)^2$).
   - Under Li & Liu's identity $G = M - T(v)$, $P \ge 0$ and $S(v) \le B$ yield only the **upper** bound $G \le M + B$, never Goldbach positivity $G > 0$.
3. **Sharpness / Sign-Asymmetry Countermodel Theorem** (`psd_upper_bound_countermodel`, `no_universal_upper_bound_from_psd_and_S_bound`, `psd_goldbach_positivity_countermodel_int`):
   - For **any** $B \ge 0$ and **any** arbitrarily large target $M \in R$, there exist homogeneous degree-2 quadratic forms $P, S, T : R \to R$ ($Q(av) = a^2 Q(v)$) satisfying $T = P - S$, $P \ge 0$, and $|S(v)| \le B v^2$ (tightly saturated via $S(v) = B v^2$), yet $T(1) > M$ (and over `Int`, $M - T(1) < 0$).
   - Formally proves that NO universal upper bound $U$ on $T(1)$ can be deduced from $P \ge 0$ and $|S(v)| \le B v^2$ alone — capturing exactly why Candidate 2 Theorem 2 improves $\lambda_{\min}(T_N)$ by a full $\log N$ factor while leaving $\lambda_{\max}(T_N)$ open.

---

### 2.4 Concrete Kernel-Verified Witnesses (`N = 4, 12, 16`, 5 audited theorems)

1. `palindromic_positivity_16_concrete`: At $N = 16$ with $f = 2\cdot\mathbf{1}_{\text{prime}}$, $A = \mathbf{1}_{\text{odd prime}}$, and non-zero anti-palindromic perturbation $B(n) = n - (16 - n)$, verifies $M_A - E_A = M_{A+B} - E_{A+B} = 3$, exact $4(M_A - E_A) = 4 C(f) - 2\|2f_+ - 2A_+\|_2^2$, and strict error reduction $E_{2(A+B)_+}(2f) < 4 E_{A+B}(f)$.
2. `antiPalindromic_shift_witness_4_concrete`: At $N = 4$ with $f \equiv 0$ and anti-palindromic $A = (1, 0, -1)$, verifies $4 M_A = 8 \ne 0 = M_{2A_+}(2f)$, $4 E_A = 8 \ne 0 = E_{2A_+}(2f)$, and $\|2 A_-\|_2^2 = 8$.
3. `half_interval_saturation_12_concrete`: At $N = 12$ (`sys12`) with $f = \mathbf{1}_{\{p < 6\}}$, verifies $G = 0$, $M_{\text{odd}} = M_{\text{even}} = 2$, and $\Delta_\pm = 1 = |P_{\chi_0}|^2$.
4. `meanZero_symmetric_weighted_12_concrete`: At $N = 12$ (`sys12`) with sign-changing symmetric weight $w(1)=w(11)=-2$, $w(5)=w(7)=+1$ modulating $g = \mathbf{1}_{\text{prime}}$, verifies $P_{\chi_0}(f) = 0$, $|P_{\chi_0}(f)|^2 = 0$, $M_{\text{odd}}(f) = 8 \ne 0$, $M_{\text{even}}^{\neq \chi_0}(f) = 16 > 8 + 4\cdot 0$, certifying $G(12; f) = 2$ and `IsGoldbach 12`.
5. `meanZero_symmetric_12_concrete`: At $N = 12$ (`sys12`) with strictly symmetric $f(1)=f(11)=-1$, $f(5)=f(7)=+1$, verifies $P_{\chi_0}(f) = 0$, $M_{\text{odd}}(f) = 0$, `goldbachNonPrimeCoprime 12 f = 2`, and $M_{\text{even}}^{\neq \chi_0}(f) = 16 > 0 + 4\cdot 2$, certifying `IsGoldbach 12`.

---

## 3. Clean Rebuild Timing & Full-Project Integrity Scan

Commands executed in `/home/antigravity/goldbach-research/lean` with `PATH="$HOME/.elan/bin:$PATH"`:

- **Full Clean Rebuild (`time (lake clean && lake build)`)**:
  - **Exit code**: `0` (**0 errors, 0 warnings**, 22/22 Lake jobs)
  - **Wall time**: **`real 0m27.439s`** (`user 0m39.453s`, `sys 0m6.183s`)
  - `GoldbachResearch.ObstructionsAndSymmetries` compile time: **`2.5s`**
- **Complete Axiom Audit (`time lake env lean GoldbachResearch/Audit.lean`)**:
  - **Exit code**: `0` (**0 errors, 0 warnings**)
  - **Wall time**: **`real 0m0.603s`** (`user 0m0.272s`, `sys 0m0.357s`)
  - **Total audited headline theorems**: **157** (102 prior + 55 new)
  - **Non-standard / `sorryAx` / custom global axioms**: **0** across all 157 theorems (only the 3 explicitly labeled Round 1 1M native-compiled theorems carry Lean's `_native.native_decide` compiler axiom; **all 55/55 new theorems are 100% pure-kernel**).
- **Static Source Integrity Grep (`grep -rnE '\b(sorry|admit|unsafe)\b|^axiom ' GoldbachResearch.lean GoldbachResearch/*.lean`)**:
  - **0 code occurrences** across all 11 files (matches occur exclusively inside documentation comments stating zero usage).
  - `native_decide` grep: **0 code occurrences** in `ObstructionsAndSymmetries.lean` or any Round 2/3 file (sole code occurrence in entire repo remains the explicitly separated Round 1 `BoundedVerification.lean:880`).

---

## 4. Verbatim `#print axioms` Output (All 55 New Audited Theorems)

```text
 1. 'GoldbachResearch.OrderedCommRing.palin2_energy_eq' depends on axioms: [propext, Quot.sound]
 2. 'GoldbachResearch.OrderedCommRing.antiPalin2_energy_eq' depends on axioms: [propext, Quot.sound]
 3. 'GoldbachResearch.OrderedCommRing.palindromic_pythagorean_identity' depends on axioms: [propext, Quot.sound]
 4. 'GoldbachResearch.OrderedCommRing.palindromic_convolution_identity' depends on axioms: [propext, Quot.sound]
 5. 'GoldbachResearch.OrderedCommRing.exact_palindromic_positivity_identity_two' depends on axioms: [propext, Quot.sound]
 6. 'GoldbachResearch.OrderedCommRing.exact_palindromic_positivity_identity' depends on axioms: [propext, Quot.sound]
 7. 'GoldbachResearch.OrderedCommRing.exact_palindromic_positivity_identity_expanded' depends on axioms: [propext, Quot.sound]
 8. 'GoldbachResearch.OrderedCommRing.palindromic_positivity_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
 9. 'GoldbachResearch.OrderedCommRing.palindromic_relative_energy_barrier' depends on axioms: [propext, Classical.choice, Quot.sound]
10. 'GoldbachResearch.OrderedCommRing.palindromic_proxy_conservation_law' depends on axioms: [propext, Quot.sound]
11. 'GoldbachResearch.OrderedCommRing.palindromic_proxy_positivity_iff' depends on axioms: [propext, Quot.sound]
12. 'GoldbachResearch.OrderedCommRing.antiPalindromic_margin_invariance_reflect' depends on axioms: [propext, Classical.choice, Quot.sound]
13. 'GoldbachResearch.OrderedCommRing.antiPalindromic_margin_invariance_add' depends on axioms: [propext, Classical.choice, Quot.sound]
14. 'GoldbachResearch.OrderedCommRing.antiPalindromic_margin_invariance_palindromization' depends on axioms: [propext, Classical.choice, Quot.sound]
15. 'GoldbachResearch.OrderedCommRing.antiPalindromic_error_shift_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
16. 'GoldbachResearch.OrderedCommRing.antiPalindromic_mainTerm_shift_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
17. 'GoldbachResearch.OrderedCommRing.palindromization_error_eq_of_palindromic_target' depends on axioms: [propext, Classical.choice, Quot.sound]
18. 'GoldbachResearch.OrderedCommRing.palindromization_error_le_of_palindromic_target' depends on axioms: [propext, Classical.choice, Quot.sound]
19. 'GoldbachResearch.OrderedCommRing.palindromization_mainTerm_eq_of_palindromic_target' depends on axioms: [propext, Classical.choice, Quot.sound]
20. 'GoldbachResearch.OrderedCommRing.palindromization_linear_term_invariant_of_palindromic_target' depends on axioms: [propext, Quot.sound]
21. 'GoldbachResearch.OrderedCommRing.palindromization_ratio_le_of_palindromic_target' depends on axioms: [propext, Classical.choice, Quot.sound]
22. 'GoldbachResearch.OrderedCommRing.palindromization_reflection_average_error_eq' depends on axioms: [propext, Classical.choice, Quot.sound]
23. 'GoldbachResearch.OrderedCommRing.palindromization_reflection_average_error_le' depends on axioms: [propext, Classical.choice, Quot.sound]
24. 'GoldbachResearch.CompleteCharacterSystem.half_interval_deficit_saturation' depends on axioms: [propext, Classical.choice, Quot.sound]
25. 'GoldbachResearch.CompleteCharacterSystem.half_interval_deficit_saturation_lt_half' depends on axioms: [propext, Classical.choice, Quot.sound]
26. 'GoldbachResearch.CompleteCharacterSystem.charSum_reflectWeight' depends on axioms: [propext, Quot.sound]
27. 'GoldbachResearch.CompleteCharacterSystem.half_interval_charSum_split' depends on axioms: [propext, Quot.sound]
28. 'GoldbachResearch.CompleteCharacterSystem.charSum_eq_zero_of_symmetric_odd' depends on axioms: [propext, Quot.sound]
29. 'GoldbachResearch.CompleteCharacterSystem.oddCharMoment_eq_zero_of_symmetric' depends on axioms: [propext, Classical.choice, Quot.sound]
30. 'GoldbachResearch.CompleteCharacterSystem.charSum_eq_zero_of_antisymmetric_even' depends on axioms: [propext, Quot.sound]
31. 'GoldbachResearch.CompleteCharacterSystem.evenCharMoment_eq_zero_of_antisymmetric' depends on axioms: [propext, Classical.choice, Quot.sound]
32. 'GoldbachResearch.CompleteCharacterSystem.meanZero_pure_spectral_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
33. 'GoldbachResearch.symmetric_pair_product_nonneg' does not depend on any axioms
34. 'GoldbachResearch.symmetric_weight_modulated_pair_nonneg' does not depend on any axioms
35. 'GoldbachResearch.isGoldbach_of_meanZero_pure_spectral' depends on axioms: [propext, Classical.choice, Quot.sound]
36. 'GoldbachResearch.isGoldbach_of_meanZero_symmetric_pure_spectral' depends on axioms: [propext, Classical.choice, Quot.sound]
37. 'GoldbachResearch.isGoldbach_of_meanZero_symmetric_weighted_spectral' depends on axioms: [propext, Classical.choice, Quot.sound]
38. 'GoldbachResearch.strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
39. 'GoldbachResearch.strongGoldbach_of_meanZero_symmetric_weighted_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
40. 'GoldbachResearch.strongGoldbach_of_meanZero_symmetric_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
41. 'GoldbachResearch.weakGoldbach_of_meanZero_pure_spectral_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
42. 'GoldbachResearch.OrderedCommRing.psd_neg_spectrum_lower_bound' does not depend on any axioms
43. 'GoldbachResearch.OrderedCommRing.psd_neg_spectrum_lower_bound_of_upper' does not depend on any axioms
44. 'GoldbachResearch.OrderedCommRing.psd_neg_spectrum_lower_bound_of_absLe' does not depend on any axioms
45. 'GoldbachResearch.OrderedCommRing.psd_rayleigh_lower_bound_uniform' does not depend on any axioms
46. 'GoldbachResearch.OrderedCommRing.psd_two_sided_spectral_enclosure' does not depend on any axioms
47. 'GoldbachResearch.OrderedCommRing.psd_goldbach_upper_bound_direction' does not depend on any axioms
48. 'GoldbachResearch.OrderedCommRing.psd_upper_bound_countermodel' depends on axioms: [propext]
49. 'GoldbachResearch.OrderedCommRing.no_universal_upper_bound_from_psd_and_S_bound' depends on axioms: [propext]
50. 'GoldbachResearch.psd_goldbach_positivity_countermodel_int' depends on axioms: [propext, Classical.choice, Quot.sound]
51. 'GoldbachResearch.palindromic_positivity_16_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
52. 'GoldbachResearch.antiPalindromic_shift_witness_4_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
53. 'GoldbachResearch.half_interval_saturation_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
54. 'GoldbachResearch.meanZero_symmetric_weighted_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
55. 'GoldbachResearch.meanZero_symmetric_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
```
