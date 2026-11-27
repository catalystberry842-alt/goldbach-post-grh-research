# Track D Report: Lean 4 Formal Verification Sandbox & Certified Foundations for the Binary Goldbach Conjecture

## 1. Executive Summary

We constructed a completely self-contained, zero-dependency Lean 4 library **`GoldbachResearch`** in `/home/antigravity/goldbach-research/lean/` (Lean `v4.36.0`, Lake `5.0.0`, **3,964 lines / 220.6 KB** across 7 `.lean` files). The entire library compiles cleanly from scratch (`lake clean`) in **30.9 seconds** using **< 700 MB RAM** on the 7.8 GB VM, with:

- **ZERO `sorry`**, **ZERO `admit`**, **ZERO `unsafe`**, and **ZERO custom global `axiom` declarations**.
- **48 audited headline theorems** checked via `#print axioms` in `GoldbachResearch/Audit.lean`:
  - **45 pure-kernel theorems** depend *exclusively* on standard Lean mathematical axioms (`{propext, Classical.choice, Quot.sound}` — with the 100,000 verification certificate `verifyGoldbach100k_eq_true` depending solely on `[propext]`).
  - **3 explicitly labeled native-compiled theorems** extend the bounded verification 10× further to `1,000,000` via `native_decide` and clearly isolate Lean's compiled-evaluation axiom (`GoldbachResearch.sweepGoldbach_1M_true._native.native_decide.ax_1_1✝`).
- **Key Mathematical & Verification Milestones**:
  1. **Textbook Definitions & Kernel-Verified Primality** (`Defs.lean`): Equivalence between textbook divisibility primality `IsPrime`, trial division up to $\sqrt{n}$, and fast structural-recursion $6k \pm 1$ decidable primality `isPrimeBool`.
  2. **Structural Reductions** (`Reductions.lean`): `StrongGoldbach → WeakGoldbach` (both $n \ge 7$ and three odd primes for $n \ge 9$), full mod-6 pair classification, abstract `OrderedCommRing` weighted-sum positivity extraction, prime-power support isolation, quantitative representation-count lower bounds, and finite-threshold + tail positivity reductions.
  3. **Exact Odd-Character Orthogonality & Goldbach Reflection Filter** (`CharacterFilter.lean`): Complete formalization of Li & Liu's (2026) finite algebraic engine over any `StarDomain R` — first and second orthogonality on $(\mathbb{Z}/N\mathbb{Z})^\times$, odd/even character splitting ($2|X_N^-| = \varphi(N)$), exact odd-character orthogonality (Eq. 2.1), exact Goldbach extraction identity $\varphi(N)G(N) = \varphi(N)D(N) - 2M_{\mathrm{odd}}(N)$ (Eq. 2.2–2.3), and concrete non-vacuous `CompleteCharacterSystem` instances verified at $N = 8$ and $N = 12$.
  4. **Pure-Kernel Bounded Verification up to $B_{\mathrm{kernel}} = 100{,}000$ & Native Verification up to $B_{\mathrm{native}} = 1{,}000{,}000$** (`BoundedVerification.lean`):
     - Using a novel **Bézout–Primorial Batch Prime Certification + 256-Bit Sliding-Window Bitmask Cover** (>160× faster than naive per-integer trial division), we verify **all 50,000 even integers $4 \le n \le 100{,}000$** *100% inside the Lean 4 kernel* (`rfl`, zero `native_decide`) in ~5s kernel time. Notably, $B_{\mathrm{kernel}} = 100{,}000$ already exceeds Li & Liu's $e^{10} \approx 22{,}026$ Hilbert–Pólya operator construction threshold by more than **4.5×**.
     - Reusing the same verified sliding-window invariant in a self-sweeping loop, `goldbach_up_to_native` certifies **all 500,000 even integers $4 \le n \le 1{,}000{,}000$** via `native_decide` in ~5s.
  5. **Conditional Analytic & Operator-Norm Master Bridge** (`ConditionalBridge.lean`): Exact `Prop`-parameterized master theorems connecting (a) general analytic positivity bounds, (b) Li & Liu's quadratic-form operator norm and spectral zero-free region bounds, (c) quantitative Hardy–Littlewood representation lower bounds, and (d) direct odd-character second-moment bounds from `CharacterFilter.lean` directly to `StrongGoldbach` and `WeakGoldbach` — pre-wired at $N_0 = 100{,}001$ (pure kernel) and $N_0 = 1{,}000{,}001$ (native).

---

## 2. Project Architecture, Module Sizes & Clean Build Timings

Toolchain: `leanprover/lean4:v4.36.0`, `Lake 5.0.0`, zero external dependencies (no Mathlib download or OOM risk).

| Module | Path | Lines | Size | Clean Build Time | Role |
|---|---|---:|---:|---:|---|
| `Defs` | `GoldbachResearch/Defs.lean` | 300 | 12.3 KB | 2.3s (2.39s wall) | Core definitions (`IsPrime`, `IsGoldbach`, `StrongGoldbach`, `WeakGoldbach`, `IsPrimePower`, `IsProperPrimePower`), `isPrimeBool` equivalence |
| `Reductions` | `GoldbachResearch/Reductions.lean` | 616 | 25.9 KB | 4.5s (4.73s wall) | `strong_implies_weak`, mod-6 pair taxonomy, `OrderedCommRing`, weighted-sum extraction, quantitative bounds, threshold reduction |
| `CharacterFilter` | `GoldbachResearch/CharacterFilter.lean` | 1,646 | 81.6 KB | 8.0s (9.10s wall) | `StarDomain`, `DirichletChar`, `CompleteCharacterSystem`, odd/even character orthogonality, Li–Liu Eq. (2.1)–(2.3), concrete $N=8,12$ systems |
| `BoundedVerification` | `GoldbachResearch/BoundedVerification.lean` | 905 | 74.3 KB | 12.0s (12.40s wall) | Pure-kernel `B_kernel = 100,000` (Bézout–Primorial + 256-bit sliding window) & native `B_native = 1,000,000` (self-sweeping sliding window) |
| `ConditionalBridge` | `GoldbachResearch/ConditionalBridge.lean` | 422 | 22.4 KB | 0.91s (1.08s wall) | Analytic positivity bridge, Li–Liu quadratic-form & spectral bridges, odd-character bridge, pre-wired 100k kernel & 1M native theorems |
| Root | `GoldbachResearch.lean` | 9 | 0.3 KB | 0.37s (0.48s wall) | Root import aggregator (`lake build` default target) |
| `Audit` | `GoldbachResearch/Audit.lean` | 66 | 3.8 KB | 0.57s (0.69s wall) | `#print axioms` audit across all 48 headline theorems |
| **Total** | **7 files** | **3,964** | **220.6 KB** | **30.9s total** | **0 errors, 0 warnings, 0 `sorry`, <700 MB RAM** |

---

## 3. Exact Formalized Definitions & Headline Theorem Signatures

### 3.1 `GoldbachResearch/Defs.lean`

Core mathematical definitions:
```lean
def IsPrime (p : Nat) : Prop :=
  p ≥ 2 ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

def IsGoldbach (n : Nat) : Prop :=
  ∃ p q, IsPrime p ∧ IsPrime q ∧ p + q = n

def StrongGoldbach : Prop :=
  ∀ n, n ≥ 4 → n % 2 = 0 → IsGoldbach n

def WeakGoldbach : Prop :=
  ∀ n, n ≥ 7 → n % 2 = 1 → ∃ p q r, IsPrime p ∧ IsPrime q ∧ IsPrime r ∧ p + q + r = n

def IsPrimePower (n : Nat) : Prop :=
  ∃ p k, IsPrime p ∧ k ≥ 1 ∧ n = p ^ k

def IsProperPrimePower (n : Nat) : Prop :=
  ∃ p k, IsPrime p ∧ k ≥ 2 ∧ n = p ^ k
```

Headline theorems:
- `isPrime_iff_no_dvd_sq_le (p : Nat) : IsPrime p ↔ p ≥ 2 ∧ ∀ k, 2 ≤ k → k * k ≤ p → ¬ (k ∣ p)`
- `isPrimeBool_iff (n : Nat) : isPrimeBool n = true ↔ IsPrime n` (soundness & completeness of the structural-recursion $6k \pm 1$ test `isPrimeBool`)
- `instDecidableIsPrime (n : Nat) : Decidable (IsPrime n)`
- `not_isProperPrimePower_of_isPrime {p : Nat} (hp : IsPrime p) : ¬ IsProperPrimePower p`

---

### 3.2 `GoldbachResearch/Reductions.lean`

Headline theorems:
- **Strong $\implies$ Weak Goldbach**:
  - `strong_implies_weak : StrongGoldbach → WeakGoldbach`
  - `strong_implies_weak_odd_primes : StrongGoldbach → ∀ n, n ≥ 9 → n % 2 = 1 → ∃ p q r, IsPrime p ∧ IsPrime q ∧ IsPrime r ∧ p % 2 = 1 ∧ q % 2 = 1 ∧ r % 2 = 1 ∧ p + q + r = n`
- **Parity & Mod-6 Structural Classification**:
  - `prime_odd_of_ge_three`, `prime_mod_six` ($p \ge 5 \implies p \equiv 1 \text{ or } 5 \pmod 6$)
  - `goldbach_pair_odd` (for even $n \ge 6$, both Goldbach summands are odd)
  - `goldbach_pair_mod6_zero`, `goldbach_pair_mod6_two`, `goldbach_pair_mod6_four`, `goldbach_pair_mod6_ge_five`
- **Abstract `OrderedCommRing` & `Int` Weighted-Count Extraction**:
  - `OrderedCommRing.pairSum_eq_add : pairSum w n = add (primePairSum w n) (nonPrimePairSum w n)`
  - `OrderedCommRing.isGoldbach_of_pairSum_gt_nonPrimePairSum : lt (nonPrimePairSum w n) (pairSum w n) → IsGoldbach n`
  - `isGoldbach_of_pairSumInt_gt_nonPrimePairSumInt : pairSumInt w n > nonPrimePairSumInt w n → IsGoldbach n`
  - `primePairSumInt_le_mul_goldbachCount : (∀ p q, IsPrime p → IsPrime q → p + q = n → w p q ≤ W) → primePairSumInt w n ≤ W * (goldbachCount n : Int)`
  - `nonPrimePairSumInt_term_properPrimePower`: for weights supported on prime powers (such as $\Lambda(a)\Lambda(b)$), every nonzero non-prime-pair term involves a proper prime power ($k \ge 2$).
  - `strongGoldbach_of_threshold_and_weighted_pos` and `strongGoldbach_of_threshold_and_ordered_pos`

---

### 3.3 `GoldbachResearch/CharacterFilter.lean`

Formalizes the exact finite algebraic odd-character reflection filter of Li & Liu (2026, §2) over any integral domain with involution of characteristic $0$ (`class StarDomain R`), plus explicit Dirichlet characters `DirichletChar N R` and complete character systems `CompleteCharacterSystem N R`:

- **Modular Arithmetic & Units Permutations**:
  - `bezout_nat`, `exists_mod_inv`, `unitsList_mul_perm`, `mod_add_zero_iff_mul_pred`, `li_liu_support_congruences`
- **Dirichlet Character Parity & First Orthogonality**:
  - `DirichletChar.even_or_odd (hN : N ≥ 2) (χ : DirichletChar N R) : χ.IsEven ∨ χ.IsOdd`
  - `DirichletChar.odd_char_reflection`: for odd $\chi$ ($\chi(N-1) = -1$) and $a \le N$, $\chi(N - a) = -\chi(a)$.
  - `DirichletChar.first_orthogonality`: $\sum_{u \in (\mathbb{Z}/N\mathbb{Z})^\times} \chi(u) = \varphi(N)$ if $\chi = \chi_0$, else $0$.
- **Second Orthogonality & Odd/Even Character Split**:
  - `CompleteCharacterSystem.card_chars_eq_totient : sys.chars.length = totient N`
  - `CompleteCharacterSystem.full_char_orthogonality (a b : Nat)`: exact $\sum_{\chi \in X_N} \chi(a)\overline{\chi(b)} = |X_N| \mathbf{1}_{(ab,N)=1}\mathbf{1}_{a \equiv b \pmod N}$.
  - `CompleteCharacterSystem.odd_char_orthogonality (a b : Nat)` (**Li & Liu Eq. 2.1**):
    $$2 \sum_{\chi \in X_N^-} \chi(a)\overline{\chi(b)} = |X_N| \cdot \mathbf{1}_{(ab,N)=1} \cdot \bigl(\mathbf{1}_{a \equiv b \pmod N} - \mathbf{1}_{a+b \equiv 0 \pmod N}\bigr)$$
  - `CompleteCharacterSystem.even_char_orthogonality (a b : Nat)`: symmetric sum version with $+$ instead of $-$.
  - `CompleteCharacterSystem.odd_char_count_totient : 2 * sys.oddChars.length = totient N`
- **Exact Odd-Character Goldbach Extraction Identity (Li & Liu Eq. 2.2–2.3)**:
  - `CompleteCharacterSystem.odd_char_goldbach_extraction (f : Nat → R)`:
    $$2 \cdot M_{\mathrm{odd}}(f, N) = |X_N| \cdot \bigl(D(f, N) - G(f, N)\bigr)$$
  - `CompleteCharacterSystem.odd_char_goldbach_formula (f : Nat → R)`:
    $$\varphi(N) \cdot G(f, N) = \varphi(N) \cdot D(f, N) - 2 \cdot M_{\mathrm{odd}}(f, N)$$
- **Concrete Non-Vacuity Verification**:
  - Verified explicit `CompleteCharacterSystem 8 Int` (`sys8`, $(\mathbb{Z}/8\mathbb{Z})^\times \cong C_2 \times C_2$) and `CompleteCharacterSystem 12 Int` (`sys12`, $(\mathbb{Z}/12\mathbb{Z})^\times \cong C_2 \times C_2$).
  - `goldbach_extraction_8_concrete`: $D(8) = 3$, $M_{\mathrm{odd}}(8) = 2$, $G(8) = 2$ (ordered pairs $(3,5),(5,3)$).
  - `goldbach_extraction_12_concrete`: $D(12) = 3$, $M_{\mathrm{odd}}(12) = 2$, $G(12) = 2$ (ordered pairs $(5,7),(7,5)$).

---

### 3.4 `GoldbachResearch/BoundedVerification.lean`

#### Part I: Pure Lean 4 Kernel Verification up to $B_{\mathrm{kernel}} = 100{,}000$ (Zero `native_decide`)

Naive trial-division verification in the Lean 4 kernel takes ~33s just to reach $B = 4{,}098$ (2,048 even integers). To achieve a **>160× speedup** purely inside the Lean 4 kernel without `native_decide`, we engineered a two-stage certificate verified by GMP integer primitives (`*`, `/`, `%`, `Nat.lor`, `Nat.shiftLeft`, `Nat.shiftRight`):

1. **Bézout–Primorial Batch Prime Certification** (`isPrime_of_bezout_primorial`):
   Let $P_{320} = \prod_{p < 320 \text{ prime}} p$ (134-digit primorial, verified divisible by every prime $< 320$ via `checkPrimorialAll`). Because $320^2 = 102{,}400 > 100{,}000$, *any* batch of integers $q_1, \dots, q_k \in [320, 102399]$ whose product $Q = \prod_i q_i$ satisfies a single Bézout identity
   $$u \cdot Q = v \cdot P_{320} + 1$$
   is simultaneously certified prime in one GMP multiplication!
2. **256-Bit Sliding-Window Bitmask Cover** (`WindowValid`, `stepWindow`, `runBatches`):
   Let `pMask` be the 256-bit integer encoding all 96 odd primes $< 512$ (bit $k$ is 1 iff $2k+1$ is prime, verified once via `isPrimeBool`). Maintaining the invariant `WindowValid base mask` — every even $2m$ with $2 \le m < \text{base}$ is Goldbach, and every set bit $i$ in `mask` certifies `IsGoldbach (2 * (base + i))` — each certified odd prime $q = 2j + 1$ shifts `pMask` and bitwise-ORs it into `mask`, advancing `base` whenever the low `adv` bits of `mask` are all `1`.
   Only **1,629 primes** (grouped into **51 batches** of $\le 32$, achieving **30.7× compression**) cover all **50,000 even integers** in $[4, 100{,}000]$.

Verified pure-kernel theorems:
```lean
def B_kernel : Nat := 100000

theorem isPrime_of_bezout_primorial {P L q Q u v : Nat}
    (hP : PrimorialValid P L) (hL2 : L ≥ 2)
    (hq_lo : L ≤ q) (hq_hi : q < L * L)
    (hq_dvd : q ∣ Q) (hbez : u * Q = v * P + 1) : IsPrime q

theorem verifyGoldbach100k_eq_true : verifyGoldbach100k = true := rfl

theorem goldbach_up_to_kernel :
    ∀ n, 4 ≤ n → n ≤ B_kernel → n % 2 = 0 → IsGoldbach n

theorem goldbach_lt_kernel :
    ∀ n, 4 ≤ n → n < B_kernel + 1 → n % 2 = 0 → IsGoldbach n
```

#### Part II: Native-Compiled Verification up to $B_{\mathrm{native}} = 1{,}000{,}000$

Reusing the same `PMaskValid` and `WindowValid` invariants in a self-sweeping sliding window (`sweepGoldbach`, zero precomputed certificate data, using a 300-bit prime mask covering odd primes $< 600$ since the maximal minimal Goldbach prime up to $10^6$ is $523$ at $n = 503{,}222$), we verify all **500,000 even integers** in $[4, 1{,}000{,}000]$ in ~5 seconds via `native_decide`:
```lean
def B_native : Nat := 1000000

theorem goldbach_up_to_native :
    ∀ n, 4 ≤ n → n ≤ B_native → n % 2 = 0 → IsGoldbach n

theorem goldbach_lt_native :
    ∀ n, 4 ≤ n → n < B_native + 1 → n % 2 = 0 → IsGoldbach n
```
*(Explicitly separated from Part I because `native_decide` trusts Lean's bytecode/compiled evaluator.)*

---

### 3.5 `GoldbachResearch/ConditionalBridge.lean`

All open analytic, GRH, or spectral hypotheses are passed **explicitly as `Prop` parameters** — never as global axioms.

1. **General Analytic Positivity Master Theorems** (over any `OrderedCommRing R`, applicable to $\mathbb{Z}, \mathbb{Q}, \mathbb{R}$):
   ```lean
   def AbsLe {R : Type} [OrderedCommRing R] (x bound : R) : Prop :=
     le (neg bound) x ∧ le x bound

   theorem strongGoldbach_of_analytic_positivity {R : Type} [OrderedCommRing R]
       (N0 : Nat) (w : Nat → Nat → Nat → R) (M E ErrBound PrimePow : Nat → R)
       (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
       (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
       (herror : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (ErrBound N))
       (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
       (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (ErrBound N) (PrimePow N)) (M N)) :
       StrongGoldbach
   ```
   Also proves `isGoldbach_of_analytic_decomposition` and `weakGoldbach_of_analytic_positivity`.

2. **Li–Liu (2026) Abstract Quadratic-Form Operator & Spectral Bridges**:
   ```lean
   theorem strongGoldbach_of_li_liu_operator_bridge {R : Type} [OrderedCommRing R]
       (N0 : Nat) (w : Nat → Nat → Nat → R) (M E OpNorm Q PrimePow : Nat → R)
       (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
       (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
       (hquad : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (mul (OpNorm N) (Q N)))
       (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
       (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (mul (OpNorm N) (Q N)) (PrimePow N)) (M N)) :
       StrongGoldbach
   ```
   Plus:
   - `strongGoldbach_of_li_liu_spectral_bridge`: refines the bridge with the spectral-zero bound $\mathrm{OpNorm}(N) \le \kappa \cdot \delta(N)$ and $Q(N) \ge 0$.
   - `strongGoldbach_of_li_liu_bridge_int`: concrete `Int` specialization with standard infix arithmetic.
   - `goldbachCount_lower_bound_of_li_liu_int`: proves $M - \mathrm{OpNorm} \cdot Q - \mathrm{PrimePow} \le W \cdot r(N)$ when $w(p,q) \le W$ on prime pairs.

3. **Direct Odd-Character Second-Moment Bridge (`CharacterFilter` $\to$ `StrongGoldbach`)**:
   ```lean
   theorem isGoldbach_of_oddChar_moment_bound {N : Nat}
       (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int)
       (hpp : goldbachNonPrimeCoprime N f ≤ PrimePow)
       (hdom : 2 * sys.oddCharMoment f + (totient N : Int) * PrimePow <
               (totient N : Int) * CompleteCharacterSystem.diagSum (N := N) f) :
       IsGoldbach N

   theorem strongGoldbach_of_oddChar_bridge ... : StrongGoldbach
   ```

4. **Pre-Wired Threshold Instantiations**:
   - `strongGoldbach_of_li_liu_from_100k_kernel` ($N_0 = 100{,}001 > 4.5 \times e^{10}$, 100% pure kernel!)
   - `strongGoldbach_of_analytic_from_100k_kernel` ($N_0 = 100{,}001$, 100% pure kernel!)
   - `strongGoldbach_of_li_liu_from_1M_native` ($N_0 = 1{,}000{,}001$, explicitly labeled `native_decide`)

---

## 4. Verbatim `#print axioms` Audit & Integrity Verification

### 4.1 Integrity Scan for `sorry`, `admit`, `unsafe`, `axiom`

Command:
```bash
grep -rnE '\b(sorry|admit|unsafe|axiom)\b' GoldbachResearch.lean GoldbachResearch/
```
Output (only two documentation comment lines; **zero code occurrences**):
```text
GoldbachResearch/ConditionalBridge.lean:8:    - ZERO global `axiom`s, ZERO `sorry`, ZERO `admit`, ZERO `unsafe`.
GoldbachResearch/BoundedVerification.lean:884:    Uses `native_decide` (explicitly carrying Lean's compiled-evaluation axiom);
```

### 4.2 Exact Compiler Output of `lake build GoldbachResearch.Audit`

```text
ℹ [14/15] Built GoldbachResearch.Audit (570ms)
info: GoldbachResearch/Audit.lean:11:0: 'GoldbachResearch.isPrime_iff_no_dvd_sq_le' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:12:0: 'GoldbachResearch.isPrimeBool_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:13:0: 'GoldbachResearch.not_isProperPrimePower_of_isPrime' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:16:0: 'GoldbachResearch.strong_implies_weak' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:17:0: 'GoldbachResearch.strong_implies_weak_odd_primes' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:18:0: 'GoldbachResearch.prime_mod_six' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:19:0: 'GoldbachResearch.goldbach_pair_odd' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:20:0: 'GoldbachResearch.goldbach_pair_mod6_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:21:0: 'GoldbachResearch.goldbach_pair_mod6_two' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:22:0: 'GoldbachResearch.goldbach_pair_mod6_four' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:23:0: 'GoldbachResearch.goldbach_pair_mod6_ge_five' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:24:0: 'GoldbachResearch.OrderedCommRing.isGoldbach_of_pairSum_gt_nonPrimePairSum' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:25:0: 'GoldbachResearch.isGoldbach_of_pairSumInt_gt_nonPrimePairSumInt' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:26:0: 'GoldbachResearch.primePairSumInt_le_mul_goldbachCount' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:27:0: 'GoldbachResearch.nonPrimePairSumInt_term_properPrimePower' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:28:0: 'GoldbachResearch.strongGoldbach_of_threshold_and_weighted_pos' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:29:0: 'GoldbachResearch.strongGoldbach_of_threshold_and_ordered_pos' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:32:0: 'GoldbachResearch.DirichletChar.even_or_odd' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:33:0: 'GoldbachResearch.DirichletChar.odd_char_reflection' depends on axioms: [propext, Quot.sound]
info: GoldbachResearch/Audit.lean:34:0: 'GoldbachResearch.DirichletChar.first_orthogonality' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:35:0: 'GoldbachResearch.CompleteCharacterSystem.card_chars_eq_totient' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:36:0: 'GoldbachResearch.CompleteCharacterSystem.full_char_orthogonality' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:37:0: 'GoldbachResearch.CompleteCharacterSystem.odd_char_orthogonality' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:38:0: 'GoldbachResearch.CompleteCharacterSystem.even_char_orthogonality' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:39:0: 'GoldbachResearch.CompleteCharacterSystem.odd_char_count_totient' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:40:0: 'GoldbachResearch.CompleteCharacterSystem.odd_char_goldbach_extraction' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:41:0: 'GoldbachResearch.CompleteCharacterSystem.odd_char_goldbach_formula' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:42:0: 'GoldbachResearch.goldbach_extraction_8_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:43:0: 'GoldbachResearch.goldbach_extraction_12_concrete' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:46:0: 'GoldbachResearch.isPrime_of_bezout_primorial' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:47:0: 'GoldbachResearch.verifyGoldbach100k_eq_true' depends on axioms: [propext]
info: GoldbachResearch/Audit.lean:48:0: 'GoldbachResearch.goldbach_up_to_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:49:0: 'GoldbachResearch.goldbach_lt_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:50:0: 'GoldbachResearch.goldbach_up_to_native' depends on axioms: [propext, Classical.choice, Quot.sound, GoldbachResearch.sweepGoldbach_1M_true._native.native_decide.ax_1_1✝]
info: GoldbachResearch/Audit.lean:51:0: 'GoldbachResearch.goldbach_lt_native' depends on axioms: [propext, Classical.choice, Quot.sound, GoldbachResearch.sweepGoldbach_1M_true._native.native_decide.ax_1_1✝]
info: GoldbachResearch/Audit.lean:54:0: 'GoldbachResearch.isGoldbach_of_analytic_decomposition' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:55:0: 'GoldbachResearch.strongGoldbach_of_analytic_positivity' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:56:0: 'GoldbachResearch.weakGoldbach_of_analytic_positivity' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:57:0: 'GoldbachResearch.li_liu_operator_positivity' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:58:0: 'GoldbachResearch.strongGoldbach_of_li_liu_operator_bridge' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:59:0: 'GoldbachResearch.strongGoldbach_of_li_liu_spectral_bridge' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:60:0: 'GoldbachResearch.strongGoldbach_of_li_liu_bridge_int' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:61:0: 'GoldbachResearch.goldbachCount_lower_bound_of_li_liu_int' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:62:0: 'GoldbachResearch.isGoldbach_of_oddChar_moment_bound' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:63:0: 'GoldbachResearch.strongGoldbach_of_oddChar_bridge' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:64:0: 'GoldbachResearch.strongGoldbach_of_li_liu_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:65:0: 'GoldbachResearch.strongGoldbach_of_analytic_from_100k_kernel' depends on axioms: [propext, Classical.choice, Quot.sound]
info: GoldbachResearch/Audit.lean:66:0: 'GoldbachResearch.strongGoldbach_of_li_liu_from_1M_native' depends on axioms: [propext, Classical.choice, Quot.sound, GoldbachResearch.sweepGoldbach_1M_true._native.native_decide.ax_1_1✝]
Build completed successfully (15 jobs).
```

---

## 5. Reproducibility

To reproduce the entire clean build and axiom audit from scratch:
```bash
export PATH="$HOME/.elan/bin:$PATH"
cd /home/antigravity/goldbach-research/lean
lake clean
lake build
lake build GoldbachResearch.Audit
```
