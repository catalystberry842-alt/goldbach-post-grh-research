# Round 2 Lean 4 Formalization Report: Candidate Laws 1, 2, and 3

**Project**: `/home/antigravity/goldbach-research/lean` (`GoldbachResearch`)  
**Toolchain**: Lean `4.36.0` (Release) & Lake `5.0.0` (zero external dependencies / zero Mathlib)  
**Integrity Status**: **100% KERNEL-VERIFIED** — **0 `sorry`**, **0 `admit`**, **0 `unsafe`**, **0 custom global `axiom`s**, **0 warnings**, **0 `native_decide`** across all 54 newly audited theorems.

---

## 1. Executive Summary

We extended the verified Round 1 `GoldbachResearch` codebase (7 files, 3,964 lines, 48 audited theorems) with **3 brand-new pure Lean 4 modules** formalizing all three Round 2 Candidate Laws, bringing the total project to **10 files, 6,234 lines, and 102 audited headline theorems** without modifying any of the 5 core Round 1 proof files (`Defs.lean`, `Reductions.lean`, `CharacterFilter.lean`, `BoundedVerification.lean`, `ConditionalBridge.lean`):

| Module | Candidate Law | Lines | Cold Compile Time | New Audited Theorems | Axioms Used |
|---|---|---:|---:|---:|---|
| `GoldbachResearch/EvenOddDeficit.lean` | **Candidate Law 1** (Even–Odd Diagonal Cancellation & One-Sided Parity Deficit) | 720 | `3.249s` | 16 | `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/L2PositivityLaw.lean` | **Candidate Law 3** (Algebraic Quadratic Decomposition, Reflection Cauchy–Schwarz & $L^2$-Positivity) | 761 | `2.042s` | 17 | `[propext, Quot.sound]` / `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch/VaughanOperatorSplit.lean` | **Candidate Law 2** (Bilinear/Cutoff Odd-Character Split, Short–Short Annihilation & 3-Way Vaughan Split) | 726 | `2.100s` | 21 | `[propext]` / `[propext, Classical.choice, Quot.sound]` |
| `GoldbachResearch.lean` + `GoldbachResearch/Audit.lean` | Root Exports & Complete Axiom Audit | 138 | `0.176s` (`lake build`) / `0.439s` (`Audit.lean`) | 102 total (54 new) | 0 non-standard / 0 `native_decide` in new modules |

Every conditional `StrongGoldbach` (and `WeakGoldbach`) master bridge in all three modules is pre-wired directly to the 100% pure-kernel bounded verification `goldbach_lt_kernel` at threshold $N_0 = B_{\text{kernel}} + 1 = 100{,}001$ (covering all $50{,}000$ even integers $4 \le N \le 100{,}000$ inside the Lean kernel with zero `native_decide`).

---

## 2. Module-by-Module Formalization Details

### 2.1 Candidate Law 1 — `GoldbachResearch/EvenOddDeficit.lean` (720 lines, 16 audited theorems)

Building directly on `CompleteCharacterSystem`, `even_char_orthogonality`, and `odd_char_orthogonality` in `CharacterFilter.lean`, over any characteristic-0 involutive integral domain `StarDomain R`:

1. **Exact Even-Character Moment Identity** (`even_char_goldbach_extraction`, `even_char_goldbach_formula`):
   $$2 \cdot M_{\text{even}}(f) = \varphi(N) \cdot \bigl(D(f) + G(f)\bigr)$$
   where $M_{\text{even}}(f) = \sum_{\chi \in X_N^+} P_\chi(f)\,\overline{P}_\chi(f)$ includes the principal character $\chi_0$.
2. **Exact Diagonal-Cancellation Even–Odd Identity** (`two_mul_diagonal_cancellation`, `even_odd_goldbach_identity`):
   Subtracting $2 M_{\text{odd}}(f) = \varphi(N)(D(f) - G(f))$ cancels the diagonal $D(f)$ **identically**:
   $$2 \cdot \varphi(N) \cdot G(f) = 2 \cdot M_{\text{even}}(f) - 2 \cdot M_{\text{odd}}(f),$$
   and cancelling the non-zero factor $2 \ne 0$ in `StarDomain R` (`StarDomain.mul_left_cancel_two`) gives:
   $$\varphi(N) \cdot G(f) = M_{\text{even}}(f) - M_{\text{odd}}(f).$$
3. **Principal-Character Extraction** (`principalMoment_eq_coprimeSum_sq`, `evenCharMoment_eq_principal_add_nonPrincipal`, `principal_extraction_identity`, `principal_extraction_coprimeSum_sq`, and the `[DecidableEq R]`-free `exists_principal_extraction_starDomain`):
   Separating $\chi_0$ from $X_N^+ \setminus \{\chi_0\}$ yields (with $|P_{\chi_0}(f)|^2 = S_{\text{cop}}(f)^2$ proved for arbitrary $f$ since $\chi_0(a) \in \{0, 1\}$):
   $$\varphi(N) \cdot G(f) = |P_{\chi_0}(f)|^2 - \Delta_\pm(f, N), \qquad \Delta_\pm(f, N) := M_{\text{odd}}(f) - M_{\text{even}}^{\neq \chi_0}(f).$$
4. **One-Sided Even–Odd Parity Deficit Master Theorem** (`ordered_pos_of_oneSided_deficit`, `isGoldbach_of_evenOdd_deficit_bound`, `strongGoldbach_of_evenOdd_deficit`, `strongGoldbach_of_evenOdd_deficit_from_100k_kernel`, `weakGoldbach_of_evenOdd_deficit_from_100k_kernel`):
   Because the required bound $\Delta_\pm(f, N) < |P_{\chi_0}(f)|^2 - \varphi(N)\cdot \text{PrimePow}(N)$ is **strictly one-sided**, large non-principal even moments $M_{\text{even}}^{\neq \chi_0}$ strictly *help* Goldbach (no lower bound on $\Delta_\pm$ or absolute-value bound $|\Delta_\pm|$ is required).
5. **Concrete Kernel-Verified Instances** (`even_odd_deficit_8_concrete`, `even_odd_deficit_12_concrete`):
   - At $N = 8$ (`sys8`, $f = \mathbf{1}_{\text{prime}}$): $|P_{\chi_0}|^2 = 9$, $M_{\text{even}}^{\neq \chi_0} = 1$, $M_{\text{even}} = 10$, $M_{\text{odd}} = 2$, $\Delta_\pm(8) = 1 < 9$, certifying $G(8) = 2$ and `IsGoldbach 8`.
   - At $N = 12$ (`sys12`, $f = \mathbf{1}_{\text{prime}}$): $|P_{\chi_0}|^2 = 9$, $M_{\text{even}}^{\neq \chi_0} = 1$, $M_{\text{even}} = 10$, $M_{\text{odd}} = 2$, $\Delta_\pm(12) = 1 < 9$, certifying $G(12) = 2$ and `IsGoldbach 12`.

---

### 2.2 Candidate Law 3 — `GoldbachResearch/L2PositivityLaw.lean` (761 lines, 17 audited theorems)

Formulated over any linearly ordered commutative ring `OrderedCommRing R` (instantiated automatically for `Int`, and ready for `ℚ` or `ℝ`) with **zero real analysis, zero square roots, and zero division**:

1. **Exact Open-Interval Reflection Invariance** (`sumRange_reflect`, `sumOpen_reflect`):
   On $\{1, \dots, N-1\}$, $n \mapsto N - n$ is an exact involution, yielding $\sum_{n=1}^{N-1} g(N - n) = \sum_{n=1}^{N-1} g(n)$ by 6-line structural induction.
2. **Exact Quadratic Decomposition Identity** (`exact_quadratic_decomposition`):
   For any $f, A : \mathbb{N} \to R$ and any $N \in \mathbb{N}$:
   $$\sum_{n=1}^{N-1} f(n) f(N - n) = M_A(f, N) + \sum_{n=1}^{N-1} (f(n) - A(n))(f(N - n) - A(N - n)),$$
   where $M_A(f, N) := 2\sum_{n=1}^{N-1} f(n) A(N - n) - \sum_{n=1}^{N-1} A(n) A(N - n)$.
3. **Purely Algebraic Reflection Cauchy–Schwarz Lemma** (`reflection_cauchy_schwarz`):
   From $(d(n) \pm d(N-n))^2 \ge 0$, reflection invariance, and factor-of-2 cancellation `le_of_add_self_le`:
   $$-\sum_{n=1}^{N-1} d(n)^2 \;\le\; \sum_{n=1}^{N-1} d(n) d(N - n) \;\le\; \sum_{n=1}^{N-1} d(n)^2.$$
4. **Unweighted & Weighted $L^2$-Positivity Laws**:
   - **Unweighted** (`l2_convolution_lower_bound`, `l2_prime_margin_lower_bound`, `isGoldbach_of_l2_approximation`, `isGoldbach_of_l2_approximation_exact`):
     If $E_A(f, N) + \text{NonPrime}(f, N) < M_A(f, N)$ (where $E_A(f, N) = \sum_{n=1}^{N-1} (f(n) - A(n))^2$), then `primeOpenConv f N > 0` and `IsGoldbach N`.
   - **Form I — Multiplicative Weight $w \cdot f$** (`isGoldbach_of_weighted_l2_positivity`):
     Applies directly to any weighted prime indicator $f_w(n) = w(n) f(n)$ with non-negative $w$.
   - **Form II — Symmetric Non-Negative Kernel Weight $w(N-n) = w(n) \ge 0$** (`exact_weighted_quadratic_decomposition`, `weighted_reflection_cauchy_schwarz`, `isGoldbach_of_symmetric_weighted_l2_positivity`):
     Proves $|\sum_{n=1}^{N-1} w(n) d(n) d(N-n)| \le \sum_{n=1}^{N-1} w(n) d(n)^2$ and the weighted $L^2$-positivity extraction inside the weighted inner product.
   - **Bridge to `Reductions.pairSum`** (`openConv_eq_pairSum_of_zero`, `nonPrimeOpenConv_eq_nonPrimePairSum_of_zero`): when $f(0) = 0$, `openConv` and `nonPrimeOpenConv` match `Reductions.pairSum` and `Reductions.nonPrimePairSum` identically.
5. **Pre-Wired Kernel Master Bridges** (`strongGoldbach_of_l2_approximation`, `strongGoldbach_of_l2_approximation_from_100k_kernel`, `strongGoldbach_of_weighted_l2_from_100k_kernel`, `strongGoldbach_of_symmetric_weighted_l2_from_100k_kernel`, `strongGoldbach_of_l2_approximation_int_from_100k_kernel`).
6. **Concrete Non-Vacuity Test** (`l2_positivity_16_concrete`):
   At $N = 16$ over `Int` with $f = 2\cdot \mathbf{1}_{\text{prime}}$ and the genuinely imperfect approximant $A = \mathbf{1}_{\text{odd prime}}$ (missing $p = 2$ and halving all odd prime weights): $E_A = 9 > 0$, $M_A = 12$, $R_A = 4$ ($|R_A| \le E_A$), `openConv` $= 16 = 12 + 4$, and $E_A + 0 = 9 < 12 = M_A$, directly certifying `IsGoldbach 16`.

---

### 2.3 Candidate Law 2 — `GoldbachResearch/VaughanOperatorSplit.lean` (726 lines, 21 audited theorems)

Building directly on `CharacterFilter.lean` and `EvenOddDeficit.lean`, over any `StarDomain R`:

1. **Exact Additive & Bilinear Decompositions** (`charSum_add`, `charSumConj_add`, `oddCharMoment_add`, `diagSum_add`, `diagBilinear_eq_zero_of_disjoint`):
   For any split $f = f_1 + f_2$:
   $$P_\chi(f_1 + f_2) = P_\chi(f_1) + P_\chi(f_2),$$
   $$M_{\text{odd}}(f_1 + f_2) = M_{\text{odd}}(f_1) + M_{\text{odd}}(f_2) + \bigl(B_{\text{odd}}(f_1, f_2) + B_{\text{odd}}(f_2, f_1)\bigr),$$
   $$D(f_1 + f_2) = D(f_1) + D(f_2) + 2\, D_{\text{cross}}(f_1, f_2).$$
2. **Exact Short–Short Annihilation Theorem** (`goldbachWeightedCoprime_eq_zero_of_short`, `short_short_annihilation`, `short_short_annihilation_half`):
   Formalizes the Track A spectral phenomenon with 100% kernel certainty: whenever $f_{\text{short}}$ is supported on $2a < N$ (in particular $1 \le a < N/2$), $G(f_{\text{short}}) = 0$ and odd-character orthogonality annihilates 100% of the short–short diagonal variance identically:
   $$2 \cdot M_{\text{odd}}(f_{\text{short}}) = \varphi(N) \cdot D(f_{\text{short}}).$$
3. **Exact Reduced Goldbach Formulas after Short–Short Cancellation** (`reduced_goldbach_formula_of_short_split`, `reduced_goldbach_formula_of_disjoint_short_split`, `canonical_cutoff_goldbach_formula`):
   $$\varphi(N) \cdot G(f_{\text{short}} + f_{\text{long}}) = \varphi(N)\bigl(D(f_{\text{long}}) + 2 D_{\text{cross}}(f_{\text{short}}, f_{\text{long}})\bigr) - 2\bigl(M_{\text{odd}}(f_{\text{long}}) + \text{Cross}_{\text{odd}}(f_{\text{short}}, f_{\text{long}})\bigr),$$
   and for the canonical midpoint split $f = \text{shortCut}_N(f) + \text{longCut}_N(f)$:
   $$\varphi(N) \cdot G(f) = \varphi(N) \cdot D(\text{longCut}_N f) - 2\bigl(M_{\text{odd}}(\text{longCut}_N f) + \text{Cross}_{\text{odd}}(\text{shortCut}_N f, \text{longCut}_N f)\bigr).$$
4. **Exact 3-Way Vaughan Algebraic Decomposition** (`charSum_vaughan_split`, `oddCharMoment_vaughan_split`, `diagSum_vaughan_split`, `vaughan_reduced_goldbach_formula`, `vaughan_reduced_goldbach_formula_disjoint`):
   For $f = f_0 + f_{\text{I}} + f_{\text{II}}$ where the initial piece $f_0$ is supported on $2a < N$ (e.g., $n \le U < N/2$), $2 M_{\text{odd}}(f_0) = \varphi(N) D(f_0)$ cancels identically, leaving only $D(f_{\text{I}} + f_{\text{II}})$ (plus overlap $2(D_{\text{cross}}(f_0, f_{\text{I}}) + D_{\text{cross}}(f_0, f_{\text{II}}))$, which vanishes when $f_{\text{I}}, f_{\text{II}}$ live on $n > U$) minus $2\cdot \text{vaughanReducedMoment}(f_0, f_{\text{I}}, f_{\text{II}})$.
5. **Pre-Wired Kernel Master Bridges** (`isGoldbach_of_shortLong_split_bound`, `isGoldbach_of_vaughan_split_bound`, `strongGoldbach_of_shortLong_split_from_100k_kernel`, `strongGoldbach_of_vaughan_split_from_100k_kernel`, `weakGoldbach_of_vaughan_split_from_100k_kernel`).
6. **Concrete Kernel-Verified Instances** (`short_short_annihilation_8_concrete`, `short_short_annihilation_12_concrete`, `vaughan_split_12_concrete`):
   - At $N = 8$ (`sys8`, midpoint split `{3}` vs `{5, 7}`): $D(f_{\text{short}}) = 1$, $M_{\text{odd}}(f_{\text{short}}) = 2$, $2 M_{\text{odd}}(f_{\text{short}}) = 4 = \varphi(8) D(f_{\text{short}})$; $D(f_{\text{long}}) = 2$, $M_{\text{odd}}(f_{\text{long}}) = 4$, $\text{Cross}_{\text{odd}} = -4$; certifying `IsGoldbach 8`.
   - At $N = 12$ (`sys12`, midpoint split `{5}` vs `{7, 11}`, AND 3-way Vaughan split $f_0 = \mathbf{1}_{\{5\}}$, $f_{\text{I}} = \mathbf{1}_{\{7\}}$, $f_{\text{II}} = \mathbf{1}_{\{11\}}$): $2 M_{\text{odd}}(f_0) = 4 = \varphi(12) D(f_0)$, `vaughanReducedMoment` $= 0$, $D(f_{\text{I}} + f_{\text{II}}) = 2$; certifying `IsGoldbach 12`.

---

## 3. Build Timings & Integrity Verification

Commands executed in `/home/antigravity/goldbach-research/lean` with `PATH="$HOME/.elan/bin:$PATH"`:

- `lake env lean GoldbachResearch/EvenOddDeficit.lean`: **0 errors, 0 warnings** (`real 3.249s`, `user 3.043s`, `sys 0.725s`)
- `lake env lean GoldbachResearch/L2PositivityLaw.lean`: **0 errors, 0 warnings** (`real 2.042s`, `user 1.838s`, `sys 0.179s`)
- `lake env lean GoldbachResearch/VaughanOperatorSplit.lean`: **0 errors, 0 warnings** (`real 2.100s`, `user 1.914s`, `sys 0.182s`)
- `lake build` (full 20-job build): **Build completed successfully** (`real 0.176s` cached / ~`7.4s` incremental across the 3 new modules)
- `lake env lean GoldbachResearch/Audit.lean` (all 102 headline theorems): **0 errors, 0 warnings** (`real 0.439s`)
- Source integrity scan (`grep -rnE '\b(sorry|admit|unsafe|native_decide)\b|^axiom '` across the 3 new modules): **0 code occurrences** (only docstring prose confirming zero usage).

---

## 4. Exact Verbatim `#print axioms` Output (All 54 New Theorems)

```text
 1. 'GoldbachResearch.CompleteCharacterSystem.even_char_goldbach_extraction' depends on axioms: [propext, Classical.choice, Quot.sound]
 2. 'GoldbachResearch.CompleteCharacterSystem.even_char_goldbach_formula' depends on axioms: [propext, Classical.choice, Quot.sound]
 3. 'GoldbachResearch.CompleteCharacterSystem.two_mul_diagonal_cancellation' depends on axioms: [propext, Classical.choice, Quot.sound]
 4. 'GoldbachResearch.CompleteCharacterSystem.even_odd_goldbach_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
 5. 'GoldbachResearch.CompleteCharacterSystem.principalMoment_eq_coprimeSum_sq' depends on axioms: [propext, Classical.choice, Quot.sound]
 6. 'GoldbachResearch.CompleteCharacterSystem.exists_principal_extraction_starDomain' depends on axioms: [propext, Classical.choice, Quot.sound]
 7. 'GoldbachResearch.CompleteCharacterSystem.evenCharMoment_eq_principal_add_nonPrincipal' depends on axioms: [propext, Classical.choice, Quot.sound]
 8. 'GoldbachResearch.CompleteCharacterSystem.principal_extraction_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
 9. 'GoldbachResearch.CompleteCharacterSystem.principal_extraction_coprimeSum_sq' depends on axioms: [propext, Classical.choice, Quot.sound]
10. 'GoldbachResearch.ordered_pos_of_oneSided_deficit' depends on axioms: [propext, Classical.choice, Quot.sound]
11. 'GoldbachResearch.isGoldbach_of_evenOdd_deficit_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
12. 'GoldbachResearch.strongGoldbach_of_evenOdd_deficit' depends on axioms: [propext, Classical.choice, Quot.sound]
13. 'GoldbachResearch.strongGoldbach_of_evenOdd_deficit_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
14. 'GoldbachResearch.weakGoldbach_of_evenOdd_deficit_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
15. 'GoldbachResearch.even_odd_deficit_8_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
16. 'GoldbachResearch.even_odd_deficit_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
17. 'GoldbachResearch.OrderedCommRing.sumOpen_reflect' depends on axioms: [propext, Quot.sound]
18. 'GoldbachResearch.OrderedCommRing.exact_quadratic_decomposition' depends on axioms: [propext, Quot.sound]
19. 'GoldbachResearch.OrderedCommRing.reflection_cauchy_schwarz' depends on axioms: [propext, Classical.choice, Quot.sound]
20. 'GoldbachResearch.OrderedCommRing.l2_convolution_lower_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
21. 'GoldbachResearch.OrderedCommRing.l2_prime_margin_lower_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
22. 'GoldbachResearch.OrderedCommRing.isGoldbach_of_l2_approximation' depends on axioms: [propext, Classical.choice, Quot.sound]
23. 'GoldbachResearch.OrderedCommRing.isGoldbach_of_l2_approximation_exact' depends on axioms: [propext, Classical.choice, Quot.sound]
24. 'GoldbachResearch.OrderedCommRing.isGoldbach_of_weighted_l2_positivity' depends on axioms: [propext, Classical.choice, Quot.sound]
25. 'GoldbachResearch.OrderedCommRing.exact_weighted_quadratic_decomposition' depends on axioms: [propext, Quot.sound]
26. 'GoldbachResearch.OrderedCommRing.weighted_reflection_cauchy_schwarz' depends on axioms: [propext, Classical.choice, Quot.sound]
27. 'GoldbachResearch.OrderedCommRing.isGoldbach_of_symmetric_weighted_l2_positivity' depends on axioms: [propext, Classical.choice, Quot.sound]
28. 'GoldbachResearch.strongGoldbach_of_l2_approximation' depends on axioms: [propext, Classical.choice, Quot.sound]
29. 'GoldbachResearch.strongGoldbach_of_l2_approximation_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
30. 'GoldbachResearch.strongGoldbach_of_weighted_l2_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
31. 'GoldbachResearch.strongGoldbach_of_symmetric_weighted_l2_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
32. 'GoldbachResearch.strongGoldbach_of_l2_approximation_int_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
33. 'GoldbachResearch.l2_positivity_16_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
34. 'GoldbachResearch.CompleteCharacterSystem.charSum_add' depends on axioms: [propext]
35. 'GoldbachResearch.CompleteCharacterSystem.oddCharMoment_add' depends on axioms: [propext, Classical.choice, Quot.sound]
36. 'GoldbachResearch.CompleteCharacterSystem.diagSum_add' depends on axioms: [propext]
37. 'GoldbachResearch.CompleteCharacterSystem.short_short_annihilation' depends on axioms: [propext, Classical.choice, Quot.sound]
38. 'GoldbachResearch.CompleteCharacterSystem.short_short_annihilation_half' depends on axioms: [propext, Classical.choice, Quot.sound]
39. 'GoldbachResearch.CompleteCharacterSystem.reduced_goldbach_formula_of_short_split' depends on axioms: [propext, Classical.choice, Quot.sound]
40. 'GoldbachResearch.CompleteCharacterSystem.reduced_goldbach_formula_of_disjoint_short_split' depends on axioms: [propext, Classical.choice, Quot.sound]
41. 'GoldbachResearch.CompleteCharacterSystem.canonical_cutoff_goldbach_formula' depends on axioms: [propext, Classical.choice, Quot.sound]
42. 'GoldbachResearch.CompleteCharacterSystem.charSum_vaughan_split' depends on axioms: [propext]
43. 'GoldbachResearch.CompleteCharacterSystem.oddCharMoment_vaughan_split' depends on axioms: [propext, Classical.choice, Quot.sound]
44. 'GoldbachResearch.CompleteCharacterSystem.diagSum_vaughan_split' depends on axioms: [propext]
45. 'GoldbachResearch.CompleteCharacterSystem.vaughan_reduced_goldbach_formula' depends on axioms: [propext, Classical.choice, Quot.sound]
46. 'GoldbachResearch.CompleteCharacterSystem.vaughan_reduced_goldbach_formula_disjoint' depends on axioms: [propext, Classical.choice, Quot.sound]
47. 'GoldbachResearch.isGoldbach_of_shortLong_split_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
48. 'GoldbachResearch.isGoldbach_of_vaughan_split_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
49. 'GoldbachResearch.strongGoldbach_of_shortLong_split_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
50. 'GoldbachResearch.strongGoldbach_of_vaughan_split_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
51. 'GoldbachResearch.weakGoldbach_of_vaughan_split_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
52. 'GoldbachResearch.short_short_annihilation_8_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
53. 'GoldbachResearch.short_short_annihilation_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
54. 'GoldbachResearch.vaughan_split_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
```

**Global Audit Summary (`Audit.lean` across all 102 theorems)**:
- Total audited theorems: **102** (48 Round 1 + 54 Round 2)
- `sorryAx` or custom axioms: **0**
- Non-standard axioms in Round 2 modules: **0**
- `native_decide` usage: **0** in all Round 2 modules (confined strictly to the 3 pre-existing explicitly labeled `*_native` 1M theorems from Round 1).
