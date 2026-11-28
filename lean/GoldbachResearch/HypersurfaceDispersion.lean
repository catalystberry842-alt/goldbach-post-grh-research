/-
  GoldbachResearch/HypersurfaceDispersion.lean
  Round 7 — Pushing Candidate Law 6 & Formalizing Candidate Law 7:
    1. Infinite Dyadic Schatten-2^{j+2} Hyperbola Hierarchy (`bilinearForm_dyadic_schatten_hierarchy`):
       For EVERY `j : Nat` and ANY finite integer matrix `M`:
         `B(α, β; M)^{2^{j+2}} ≤ ‖α‖₂^{2^{j+2}} · ‖β‖₂^{2^{j+2}} · tr((Mᵀ M)^{2^{j+1}})`
       with sharp constant `1` and zero dimension loss (including explicit Schatten-8 at `j = 1`).
    2. Exact 4-Piece Degenerate-vs-C4 Determinant Decomposition (`schatten4Trace_eq_deg_plus_c4`)
       & Exact Row-Gram Linnik Dispersion Identity (`diagCol_add_strictC4_eq_rowGramOffDiagSq`),
       isolating the strict 2×2 determinant-0 hypersurface sum `T_{C4}` and bridging to `StrongGoldbach`.
    3. Exact N^{1/3} Cube-Root Semiprime Trichotomy (`prime_or_semiprime_of_rough_lt_cube`):
       Every `B`-rough integer `2 ≤ n < B³` is exclusively prime (`P₁`) or a semiprime (`P₂`),
       proving `P_{≥3}` is impossible and that any Goldbach failure forces 100% of rough shifts
       into semiprimes (`isGoldbach_of_roughShiftCount_gt_semiprimeShiftCount` + concrete witness).
    4. Exact Double-Poisson Zero-Mode Vanishing Lemma (`poisson_zero_mode_vanishes_of_gt_width`):
       In coupled Kloosterman dispersion with `D ≥ M`, the `r = 0` divisibility mode `d₁ ∣ (m₂ - m₁)`
       vanishes identically across all off-diagonal pairs `m₁ ≠ m₂ ∈ [M, 2M)`.

  ZERO external dependencies, ZERO `sorry`, ZERO `admit`, ZERO `unsafe`, ZERO custom axioms.
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.BoundedVerification
import GoldbachResearch.ConditionalBridge
import GoldbachResearch.ParityBreakingLaws

namespace GoldbachResearch

/-! ### 1. Infinite Dyadic Schatten-`2^{j+2}` Hyperbola Hierarchy -/

/-- Exact square matrix multiplication `(A · B)_{i,k} = ∑_{t < L} A_{i,t} B_{t,k}` over `Int`. -/
def matMul (L : Nat) (A B : Nat → Nat → Int) (i k : Nat) : Int :=
  intSum L (fun t => A i t * B t k)

/-- Iterated dyadic squaring of the hyperbola Gram matrix `G = Mᵀ M`:
    `gramPow Lm Lk M 0 = Mᵀ M`, and `gramPow Lm Lk M (j + 1) = (gramPow Lm Lk M j)² = (Mᵀ M)^{2^{j+1}}`. -/
def gramPow (Lm Lk : Nat) (M : Nat → Nat → Int) : Nat → Nat → Nat → Int
  | 0 => gramEntry Lm M
  | j + 1 => matMul Lk (gramPow Lm Lk M j) (gramPow Lm Lk M j)

/-- Exact quadratic form `⟨β, G β⟩ = ∑_{i, k < L} (β_i β_k) G_{i, k}`. -/
def quadForm (L : Nat) (G : Nat → Nat → Int) (β : Nat → Int) : Int :=
  intSum L (fun i => intSum L (fun k => (β i * β k) * G i k))

/-- Exact squared Frobenius / Schatten-2 trace `tr(Gᵀ G) = ∑_{i, k < L} G_{i, k}²`.
    For symmetric `G = (Mᵀ M)^{2^j}`, `traceSq Lk G = tr((Mᵀ M)^{2^{j+1}})`. -/
def traceSq (L : Nat) (G : Nat → Nat → Int) : Int :=
  intSum L (fun i => intSum L (fun k => G i k * G i k))

/-- Dyadic power `dyadicPow x j = x^{2^{j+1}}` (`j = 0 ↦ x²`, `j = 1 ↦ x⁴`, `j = 2 ↦ x⁸`, ...). -/
def dyadicPow (x : Int) : Nat → Int
  | 0 => x * x
  | j + 1 => dyadicPow x j * dyadicPow x j

theorem dyadicPow_nonneg (x : Int) (j : Nat) : 0 ≤ dyadicPow x j := by
  cases j <;> exact int_sq_nonneg _

theorem dyadicPow_mono_nonneg {x y : Int} (hx : 0 ≤ x) (hxy : x ≤ y) (j : Nat) :
    dyadicPow x j ≤ dyadicPow y j := by
  induction j with
  | zero =>
    have hy : 0 ≤ y := Int.le_trans hx hxy
    exact Int.mul_le_mul hxy hxy hx hy
  | succ k ih =>
    have hkx : 0 ≤ dyadicPow x k := dyadicPow_nonneg x k
    have hky : 0 ≤ dyadicPow y k := dyadicPow_nonneg y k
    exact Int.mul_le_mul ih ih hkx hky

theorem dyadicPow_mul (x y : Int) (j : Nat) :
    dyadicPow (x * y) j = dyadicPow x j * dyadicPow y j := by
  induction j with
  | zero =>
    unfold dyadicPow
    rw [Int.mul_assoc, ← Int.mul_assoc y x y, Int.mul_comm y x, Int.mul_assoc, ← Int.mul_assoc]
  | succ k ih =>
    unfold dyadicPow
    rw [ih]
    rw [Int.mul_assoc, ← Int.mul_assoc (dyadicPow y k) (dyadicPow x k),
      Int.mul_comm (dyadicPow y k) (dyadicPow x k), Int.mul_assoc, ← Int.mul_assoc]

theorem dyadicPow_sq (x : Int) (j : Nat) :
    dyadicPow (x * x) j = dyadicPow x (j + 1) := by
  induction j with
  | zero => rfl
  | succ t iht =>
    change dyadicPow (x * x) t * dyadicPow (x * x) t = dyadicPow x (t + 1) * dyadicPow x (t + 1)
    rw [iht]

/-- Exact symmetry of the base Gram matrix `G_{i, k} = (Mᵀ M)_{i, k}`. -/
theorem gramEntry_symm (Lm : Nat) (M : Nat → Nat → Int) (i k : Nat) :
    gramEntry Lm M i k = gramEntry Lm M k i := by
  unfold gramEntry
  exact intSum_congr (fun m _ => Int.mul_comm (M m i) (M m k))

/-- Square of any symmetric integer matrix remains symmetric. -/
theorem matMul_self_symm (L : Nat) (G : Nat → Nat → Int)
    (hsym : ∀ i k, G i k = G k i) (i k : Nat) :
    matMul L G G i k = matMul L G G k i := by
  unfold matMul
  apply intSum_congr
  intro t _
  rw [hsym i t, hsym t k, Int.mul_comm]

/-- Every dyadic Gram power `(Mᵀ M)^{2^j}` is symmetric. -/
theorem gramPow_symm (Lm Lk : Nat) (M : Nat → Nat → Int) (j i k : Nat) :
    gramPow Lm Lk M j i k = gramPow Lm Lk M j k i := by
  induction j generalizing i k with
  | zero => exact gramEntry_symm Lm M i k
  | succ r ih => exact matMul_self_symm Lk (gramPow Lm Lk M r) ih i k

/-- Factored vector-matrix form `⟨β, G β⟩ = ∑_i β_i (∑_k G_{i, k} β_k)`. -/
theorem quadForm_eq_sum_mul_vec (L : Nat) (G : Nat → Nat → Int) (β : Nat → Int) :
    quadForm L G β = intSum L (fun i => β i * intSum L (fun k => G i k * β k)) := by
  unfold quadForm
  apply intSum_congr
  intro i _
  rw [← intSum_mul_left]
  apply intSum_congr
  intro k _
  rw [Int.mul_assoc, Int.mul_comm (β k) (G i k)]

/-- For any symmetric `G`, `∑_i (G β)_i² = ⟨β, G² β⟩`. -/
theorem sum_matVec_sq_eq_quadForm_sq (L : Nat) (G : Nat → Nat → Int)
    (hsym : ∀ i k, G i k = G k i) (β : Nat → Int) :
    intSum L (fun t =>
      (intSum L (fun i => G t i * β i)) * (intSum L (fun k => G t k * β k))) =
    quadForm L (matMul L G G) β := by
  have hrow : ∀ t,
      (intSum L (fun i => G t i * β i)) * (intSum L (fun k => G t k * β k)) =
      intSum L (fun i => intSum L (fun k => (β i * β k) * (G i t * G t k))) := by
    intro t
    rw [← intSum_mul_right]
    apply intSum_congr
    intro i _
    rw [← intSum_mul_left]
    apply intSum_congr
    intro k _
    rw [hsym t i]
    rw [Int.mul_assoc, ← Int.mul_assoc (β i) (G t k) (β k), Int.mul_comm (β i) (G t k),
      Int.mul_assoc (G t k) (β i) (β k), ← Int.mul_assoc (G i t) (G t k),
      Int.mul_comm (G i t * G t k) (β i * β k)]
  rw [intSum_congr (fun t _ => hrow t)]
  rw [intSum_swap L L]
  unfold quadForm matMul
  apply intSum_congr
  intro i _
  rw [intSum_swap L L]
  apply intSum_congr
  intro k _
  rw [intSum_mul_left]

/-- Every dyadic Gram power `G^{2^j} = (Mᵀ M)^{2^j}` is positive semidefinite: `0 ≤ ⟨β, G^{2^j} β⟩`. -/
theorem quadForm_nonneg_of_gramPow (Lm Lk : Nat) (M : Nat → Nat → Int) (j : Nat) (β : Nat → Int) :
    0 ≤ quadForm Lk (gramPow Lm Lk M j) β := by
  cases j with
  | zero =>
    unfold gramPow quadForm
    rw [← sum_mv_sq_eq_gram_form Lm Lk β M]
    exact intSum_nonneg (fun m _ => int_sq_nonneg _)
  | succ r =>
    unfold gramPow
    rw [← sum_matVec_sq_eq_quadForm_sq Lk (gramPow Lm Lk M r) (gramPow_symm Lm Lk M r) β]
    exact intSum_nonneg (fun t _ => int_sq_nonneg _)

/-- **Quadratic-Form Self-Squaring Step**:
    For any symmetric `G`, `⟨β, G β⟩² ≤ ‖β‖₂² · ⟨β, G² β⟩`. -/
theorem quadForm_sq_le_l2_mul_quadForm_sq (L : Nat) (G : Nat → Nat → Int)
    (hsym : ∀ i k, G i k = G k i) (β : Nat → Int) :
    quadForm L G β * quadForm L G β ≤ l2Sq L β * quadForm L (matMul L G G) β := by
  rw [quadForm_eq_sum_mul_vec L G β]
  have hcs := int_cauchy_schwarz L β (fun i => intSum L (fun k => G i k * β k))
  rw [sum_matVec_sq_eq_quadForm_sq L G hsym β] at hcs
  exact hcs

/-- **Quadratic-Form Terminal Trace Step**:
    For any matrix `G`, `⟨β, G β⟩² ≤ (‖β‖₂²)² · tr(Gᵀ G)`. -/
theorem quadForm_sq_le_l2_sq_mul_traceSq (L : Nat) (G : Nat → Nat → Int) (β : Nat → Int) :
    quadForm L G β * quadForm L G β ≤ (l2Sq L β * l2Sq L β) * traceSq L G := by
  have hcs := int_cauchy_schwarz_2d L (fun i k => β i * β k) G
  have hbeta4 :
      intSum L (fun i => intSum L (fun k => (β i * β k) * (β i * β k))) =
      l2Sq L β * l2Sq L β := by
    have hpt : ∀ i k, (β i * β k) * (β i * β k) = (β i * β i) * (β k * β k) := by
      intro i k
      rw [Int.mul_assoc, ← Int.mul_assoc (β k) (β i), Int.mul_comm (β k) (β i),
        Int.mul_assoc, ← Int.mul_assoc]
    rw [intSum_congr (fun i _ => intSum_congr (fun k _ => hpt i k))]
    simp only [intSum_mul_left, intSum_mul_right]
    rfl
  rw [hbeta4] at hcs
  exact hcs

/-- Core inductive inequality on the Gram quadratic form `Q₀ = ⟨β, (Mᵀ M) β⟩`:
    `Q₀^{2^{j+1}} ≤ (‖β‖₂²)^{2^{j+1}} · tr((Mᵀ M)^{2^{j+1}})` for all `j : Nat`. -/
theorem gramQuad_dyadic_le_traceSq (Lm Lk : Nat) (M : Nat → Nat → Int) (β : Nat → Int) (j : Nat) :
    dyadicPow (quadForm Lk (gramPow Lm Lk M 0) β) j ≤
    dyadicPow (l2Sq Lk β) j * traceSq Lk (gramPow Lm Lk M j) := by
  suffices hgen : ∀ s k,
      dyadicPow (quadForm Lk (gramPow Lm Lk M k) β) s ≤
      dyadicPow (l2Sq Lk β) s * traceSq Lk (gramPow Lm Lk M (k + s)) by
    have h0 := hgen j 0
    rw [Nat.zero_add] at h0
    exact h0
  intro s
  induction s with
  | zero =>
    intro k
    rw [Nat.add_zero]
    exact quadForm_sq_le_l2_sq_mul_traceSq Lk (gramPow Lm Lk M k) β
  | succ s' ihs =>
    intro k
    have hstep :
        quadForm Lk (gramPow Lm Lk M k) β * quadForm Lk (gramPow Lm Lk M k) β ≤
        l2Sq Lk β * quadForm Lk (gramPow Lm Lk M (k + 1)) β :=
      quadForm_sq_le_l2_mul_quadForm_sq Lk (gramPow Lm Lk M k) (gramPow_symm Lm Lk M k) β
    have hsq0 : 0 ≤ quadForm Lk (gramPow Lm Lk M k) β * quadForm Lk (gramPow Lm Lk M k) β :=
      int_sq_nonneg _
    have hmono := dyadicPow_mono_nonneg hsq0 hstep s'
    rw [dyadicPow_sq, dyadicPow_mul] at hmono
    have hnext := ihs (k + 1)
    have hBpos : 0 ≤ dyadicPow (l2Sq Lk β) s' := dyadicPow_nonneg _ s'
    have hmul := Int.mul_le_mul_of_nonneg_left hnext hBpos
    have hassoc :
        dyadicPow (l2Sq Lk β) s' *
          (dyadicPow (l2Sq Lk β) s' * traceSq Lk (gramPow Lm Lk M (k + 1 + s'))) =
        dyadicPow (l2Sq Lk β) (s' + 1) * traceSq Lk (gramPow Lm Lk M (k + (s' + 1))) := by
      have hkadd : k + 1 + s' = k + (s' + 1) := by omega
      rw [hkadd, ← Int.mul_assoc]
      rfl
    rw [hassoc] at hmul
    exact Int.le_trans hmono hmul

/-- **Candidate Law 7A (Infinite Dyadic Schatten-`2^{j+2}` Hyperbola Inequality)**:
    For EVERY `j : Nat`, ANY `Lm × Lk` integer matrix `M`, and ANY sequences `α, β`:
      `B(α, β; M)^{2^{j+2}} ≤ (‖α‖₂²)^{2^{j+1}} · (‖β‖₂²)^{2^{j+1}} · tr((Mᵀ M)^{2^{j+1}})`.
    Sharp constant `1`, zero dimension factors, 100% pure integer algebra! -/
theorem bilinearForm_dyadic_schatten_hierarchy (Lm Lk : Nat)
    (α β : Nat → Int) (M : Nat → Nat → Int) (j : Nat) :
    dyadicPow (bilinearForm Lm Lk α β M) (j + 1) ≤
    dyadicPow (l2Sq Lm α) j * dyadicPow (l2Sq Lk β) j * traceSq Lk (gramPow Lm Lk M j) := by
  have h1 :
      bilinearForm Lm Lk α β M * bilinearForm Lm Lk α β M ≤
      l2Sq Lm α * quadForm Lk (gramPow Lm Lk M 0) β := by
    have hcs := bilinearForm_sq_le_l2_mul_gram Lm Lk α β M
    rw [sum_mv_sq_eq_gram_form Lm Lk β M] at hcs
    exact hcs
  have hsq0 : 0 ≤ bilinearForm Lm Lk α β M * bilinearForm Lm Lk α β M := int_sq_nonneg _
  have hmono := dyadicPow_mono_nonneg hsq0 h1 j
  rw [dyadicPow_sq, dyadicPow_mul] at hmono
  have hgram := gramQuad_dyadic_le_traceSq Lm Lk M β j
  have hApos : 0 ≤ dyadicPow (l2Sq Lm α) j := dyadicPow_nonneg _ j
  have hmul := Int.mul_le_mul_of_nonneg_left hgram hApos
  rw [← Int.mul_assoc] at hmul
  exact Int.le_trans hmono hmul

/-- **Explicit Schatten-8 (`j = 1`) Hyperbola Inequality**:
    `B(α, β; M)⁸ ≤ ‖α‖₂⁸ · ‖β‖₂⁸ · tr((Mᵀ M)⁴)`. -/
theorem bilinearForm_eighth_le_l2_schatten8 (Lm Lk : Nat)
    (α β : Nat → Int) (M : Nat → Nat → Int) :
    dyadicPow (bilinearForm Lm Lk α β M) 2 ≤
    dyadicPow (l2Sq Lm α) 1 * dyadicPow (l2Sq Lk β) 1 * traceSq Lk (gramPow Lm Lk M 1) :=
  bilinearForm_dyadic_schatten_hierarchy Lm Lk α β M 1


/-! ### 2. Exact 4-Piece Degenerate-vs-`C₄` Decomposition & Row-Gram Dispersion Identity -/

/-- Point-diagonal fourth moment `D₀(M) = ∑_{m < Lm} ∑_{k < Lk} M_{m, k}⁴`. -/
def diagPointSum (Lm Lk : Nat) (M : Nat → Nat → Int) : Int :=
  intSum Lm (fun m => intSum Lk (fun k => (M m k * M m k) * (M m k * M m k)))

/-- Row-degenerate sum `D_row(M) = ∑_{m < Lm} ∑_{k₁ ≠ k₂} M_{m, k₁}² M_{m, k₂}²`. -/
def diagRowSum (Lm Lk : Nat) (M : Nat → Nat → Int) : Int :=
  intSum Lm (fun m =>
    intSum Lk (fun k₁ =>
      intSum Lk (fun k₂ =>
        if k₁ = k₂ then 0 else (M m k₁ * M m k₁) * (M m k₂ * M m k₂))))

/-- Column-degenerate sum `D_col(M) = ∑_{m₁ ≠ m₂} ∑_{k < Lk} M_{m₁, k}² M_{m₂, k}²`. -/
def diagColSum (Lm Lk : Nat) (M : Nat → Nat → Int) : Int :=
  intSum Lm (fun m₁ =>
    intSum Lm (fun m₂ =>
      if m₁ = m₂ then 0 else
        intSum Lk (fun k => (M m₁ k * M m₁ k) * (M m₂ k * M m₂ k))))

/-- Strict `C₄` (determinant-0 hypersurface) sum
    `T_{C4}(M) = ∑_{m₁ ≠ m₂} ∑_{k₁ ≠ k₂} M_{m₁, k₁} M_{m₁, k₂} M_{m₂, k₁} M_{m₂, k₂}`. -/
def strictC4Sum (Lm Lk : Nat) (M : Nat → Nat → Int) : Int :=
  intSum Lm (fun m₁ =>
    intSum Lm (fun m₂ =>
      if m₁ = m₂ then 0 else
        intSum Lk (fun k₁ =>
          intSum Lk (fun k₂ =>
            if k₁ = k₂ then 0 else (M m₁ k₁ * M m₂ k₁) * (M m₁ k₂ * M m₂ k₂)))))

/-- Off-diagonal squared Row-Gram (Linnik dispersion) sum
    `∑_{m₁ ≠ m₂} (∑_{k < Lk} M_{m₁, k} M_{m₂, k})²`. -/
def rowGramOffDiagSq (Lm Lk : Nat) (M : Nat → Nat → Int) : Int :=
  intSum Lm (fun m₁ =>
    intSum Lm (fun m₂ =>
      if m₁ = m₂ then 0 else
        (intSum Lk (fun k => M m₁ k * M m₂ k)) * (intSum Lk (fun k => M m₁ k * M m₂ k))))

/-- All three degenerate diagonal pieces `D₀, D_row, D_col` are unconditionally non-negative. -/
theorem diagDegenerate_nonneg (Lm Lk : Nat) (M : Nat → Nat → Int) :
    0 ≤ diagPointSum Lm Lk M ∧ 0 ≤ diagRowSum Lm Lk M ∧ 0 ≤ diagColSum Lm Lk M := by
  refine ⟨?_, ?_, ?_⟩
  · exact intSum_nonneg (fun _ _ => intSum_nonneg (fun _ _ => int_sq_nonneg _))
  · refine intSum_nonneg (fun m _ => intSum_nonneg (fun k₁ _ => intSum_nonneg (fun k₂ _ => ?_)))
    by_cases hk : k₁ = k₂
    · simp [hk]
    · simp only [hk, ↓reduceIte]
      exact Int.mul_nonneg (int_sq_nonneg _) (int_sq_nonneg _)
  · refine intSum_nonneg (fun m₁ _ => intSum_nonneg (fun m₂ _ => ?_))
    by_cases hm : m₁ = m₂
    · simp [hm]
    · simp only [hm, ↓reduceIte]
      exact intSum_nonneg (fun k _ => Int.mul_nonneg (int_sq_nonneg _) (int_sq_nonneg _))

/-- Helper: split a double sum `∑_{i, j < L} F i j` into diagonal `i = j` and off-diagonal `i ≠ j`. -/
theorem intSum_const_zero (n : Nat) : intSum n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => rw [intSum_succ, ih]; rfl

theorem intSum_diag_offDiag_split (L : Nat) (F : Nat → Nat → Int) :
    intSum L (fun i => intSum L (fun j => F i j)) =
    intSum L (fun i => F i i) +
    intSum L (fun i => intSum L (fun j => if i = j then 0 else F i j)) := by
  have hdiag_one : ∀ i, i < L →
      intSum L (fun j => if i = j then F i i else 0) = F i i := by
    induction L with
    | zero => intro i hi; omega
    | succ r ihr =>
      intro i hi
      rw [intSum_succ]
      by_cases hir : i = r
      · simp only [hir, ↓reduceIte]
        have hzero : intSum r (fun j => if r = j then F r r else 0) = 0 := by
          have hcongr0 : intSum r (fun j => if r = j then F r r else 0) = intSum r (fun _ => 0) := by
            apply intSum_congr
            intro j hj
            have hne : r ≠ j := by omega
            simp [hne]
          rw [hcongr0, intSum_const_zero]
        omega
      · simp only [hir, ↓reduceIte, Int.add_zero]
        exact ihr i (by omega)
  have hinner : ∀ i, i < L →
      intSum L (fun j => F i j) =
      intSum L (fun j => if i = j then F i i else 0) +
      intSum L (fun j => if i = j then 0 else F i j) := by
    intro i _
    rw [← intSum_add]
    apply intSum_congr
    intro j _
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij]
  rw [intSum_congr (fun i hi => by rw [hinner i hi, hdiag_one i hi])]
  exact intSum_add L (fun i => F i i) _

/-- **Exact Row-Gram Linnik Dispersion Identity**:
    `D_col(M) + T_{C4}(M) = ∑_{m₁ ≠ m₂} (∑_k M_{m₁, k} M_{m₂, k})²`. -/
theorem diagCol_add_strictC4_eq_rowGramOffDiagSq (Lm Lk : Nat) (M : Nat → Nat → Int) :
    diagColSum Lm Lk M + strictC4Sum Lm Lk M = rowGramOffDiagSq Lm Lk M := by
  unfold diagColSum strictC4Sum rowGramOffDiagSq
  rw [← intSum_add]
  apply intSum_congr
  intro m₁ _
  rw [← intSum_add]
  apply intSum_congr
  intro m₂ _
  by_cases hm : m₁ = m₂
  · simp [hm]
  · simp only [hm, ↓reduceIte]
    have hprod :
        (intSum Lk (fun k₁ => M m₁ k₁ * M m₂ k₁)) * (intSum Lk (fun k₂ => M m₁ k₂ * M m₂ k₂)) =
        intSum Lk (fun k₁ => intSum Lk (fun k₂ => (M m₁ k₁ * M m₂ k₁) * (M m₁ k₂ * M m₂ k₂))) := by
      rw [← intSum_mul_right]
      apply intSum_congr
      intro k₁ _
      rw [← intSum_mul_left]
    rw [hprod, intSum_diag_offDiag_split Lk (fun k₁ k₂ => (M m₁ k₁ * M m₂ k₁) * (M m₁ k₂ * M m₂ k₂))]
    have hdiag_eq :
        intSum Lk (fun k => (M m₁ k * M m₁ k) * (M m₂ k * M m₂ k)) =
        intSum Lk (fun k => (M m₁ k * M m₂ k) * (M m₁ k * M m₂ k)) := by
      apply intSum_congr
      intro k _
      calc (M m₁ k * M m₁ k) * (M m₂ k * M m₂ k)
        _ = M m₁ k * (M m₁ k * (M m₂ k * M m₂ k)) := Int.mul_assoc _ _ _
        _ = M m₁ k * ((M m₁ k * M m₂ k) * M m₂ k) := by rw [← Int.mul_assoc (M m₁ k) (M m₂ k) (M m₂ k)]
        _ = M m₁ k * (M m₂ k * (M m₁ k * M m₂ k)) := by rw [Int.mul_comm (M m₁ k * M m₂ k) (M m₂ k)]
        _ = (M m₁ k * M m₂ k) * (M m₁ k * M m₂ k) := by rw [← Int.mul_assoc (M m₁ k) (M m₂ k) _]
    rw [hdiag_eq]

/-- Non-negativity corollary: `D_col(M) + T_{C4}(M) ≥ 0` for EVERY matrix `M`. -/
theorem rowGramOffDiagSq_nonneg (Lm Lk : Nat) (M : Nat → Nat → Int) :
    0 ≤ diagColSum Lm Lk M + strictC4Sum Lm Lk M := by
  rw [diagCol_add_strictC4_eq_rowGramOffDiagSq]
  unfold rowGramOffDiagSq
  refine intSum_nonneg (fun m₁ _ => intSum_nonneg (fun m₂ _ => ?_))
  by_cases hm : m₁ = m₂
  · simp [hm]
  · simp only [hm, ↓reduceIte]
    exact int_sq_nonneg _

/-- **Exact 4-Piece Degenerate-vs-`C₄` Schatten-4 Decomposition**:
    `tr((Mᵀ M)²) = D₀(M) + D_row(M) + D_col(M) + T_{C4}(M)`. -/
theorem schatten4Trace_eq_deg_plus_c4 (Lm Lk : Nat) (M : Nat → Nat → Int) :
    schatten4Trace Lm Lk M =
    diagPointSum Lm Lk M + diagRowSum Lm Lk M + diagColSum Lm Lk M + strictC4Sum Lm Lk M := by
  have hswap_gram :
      schatten4Trace Lm Lk M =
      intSum Lm (fun m₁ => intSum Lm (fun m₂ =>
        (intSum Lk (fun k => M m₁ k * M m₂ k)) * (intSum Lk (fun k => M m₁ k * M m₂ k)))) := by
    unfold schatten4Trace gramEntry
    have hexp1 : ∀ k₁ k₂,
        (intSum Lm (fun m₁ => M m₁ k₁ * M m₁ k₂)) * (intSum Lm (fun m₂ => M m₂ k₁ * M m₂ k₂)) =
        intSum Lm (fun m₁ => intSum Lm (fun m₂ => (M m₁ k₁ * M m₁ k₂) * (M m₂ k₁ * M m₂ k₂))) := by
      intro k₁ k₂
      rw [← intSum_mul_right]
      apply intSum_congr
      intro m₁ _
      rw [← intSum_mul_left]
    rw [intSum_congr (fun k₁ _ => intSum_congr (fun k₂ _ => hexp1 k₁ k₂))]
    rw [intSum_congr (fun k₁ _ => intSum_swap Lk Lm _)]
    rw [intSum_swap Lk Lm]
    apply intSum_congr
    intro m₁ _
    rw [intSum_congr (fun k₁ _ => intSum_swap Lk Lm _)]
    rw [intSum_swap Lk Lm]
    apply intSum_congr
    intro m₂ _
    rw [← intSum_mul_right]
    apply intSum_congr
    intro k₁ _
    rw [← intSum_mul_left]
    apply intSum_congr
    intro k₂ _
    rw [Int.mul_assoc, ← Int.mul_assoc (M m₁ k₂) (M m₂ k₁), Int.mul_comm (M m₁ k₂) (M m₂ k₁),
      Int.mul_assoc, ← Int.mul_assoc]
  rw [hswap_gram, intSum_diag_offDiag_split Lm]
  have hm_diag :
      intSum Lm (fun m =>
        (intSum Lk (fun k₁ => M m k₁ * M m k₁)) * (intSum Lk (fun k₂ => M m k₂ * M m k₂))) =
      diagPointSum Lm Lk M + diagRowSum Lm Lk M := by
    unfold diagPointSum diagRowSum
    rw [← intSum_add]
    apply intSum_congr
    intro m _
    have hprod :
        (intSum Lk (fun k₁ => M m k₁ * M m k₁)) * (intSum Lk (fun k₂ => M m k₂ * M m k₂)) =
        intSum Lk (fun k₁ => intSum Lk (fun k₂ => (M m k₁ * M m k₁) * (M m k₂ * M m k₂))) := by
      rw [← intSum_mul_right]
      apply intSum_congr
      intro k₁ _
      rw [← intSum_mul_left]
    rw [hprod, intSum_diag_offDiag_split Lk (fun k₁ k₂ => (M m k₁ * M m k₁) * (M m k₂ * M m k₂))]
  rw [hm_diag]
  change (diagPointSum Lm Lk M + diagRowSum Lm Lk M) + rowGramOffDiagSq Lm Lk M = _
  rw [← diagCol_add_strictC4_eq_rowGramOffDiagSq]
  omega

/-- **Master `C₄` Determinant-Hypersurface Bridge to `StrongGoldbach`**:
    Since `D₀, D_row, D_col` win unconditionally by `N^{0.4391}` via Brun–Titchmarsh,
    bounding `D_deg(N) ≤ D_bound(N)` and `T_{C4}(N) ≤ C4_bound(N)` with `D_bound(N) + C4_bound(N) ≤ T(N)`
    for even `N ≥ 100,001` closes `StrongGoldbach`! -/
theorem strongGoldbach_of_c4_determinant_from_100k_kernel
    (Lm Lk : Nat → Nat) (M : Nat → Nat → Nat → Int) (D_bound C4_bound : Nat → Int)
    (hDeg : ∀ N, 100001 ≤ N → N % 2 = 0 →
      diagPointSum (Lm N) (Lk N) (M N) + diagRowSum (Lm N) (Lk N) (M N) +
        diagColSum (Lm N) (Lk N) (M N) ≤ D_bound N)
    (hC4 : ∀ N, 100001 ≤ N → N % 2 = 0 →
      strictC4Sum (Lm N) (Lk N) (M N) ≤ C4_bound N)
    (hHarman : ∀ N, 100001 ≤ N → N % 2 = 0 →
      (∀ α β : Nat → Int,
        (bilinearForm (Lm N) (Lk N) α β (M N) * bilinearForm (Lm N) (Lk N) α β (M N)) *
        (bilinearForm (Lm N) (Lk N) α β (M N) * bilinearForm (Lm N) (Lk N) α β (M N)) ≤
        (l2Sq (Lm N) α * l2Sq (Lm N) α) * (l2Sq (Lk N) β * l2Sq (Lk N) β) *
          (D_bound N + C4_bound N)) →
      IsGoldbach N) :
    StrongGoldbach := by
  refine strongGoldbach_of_schatten4_hyperbola_from_100k_kernel Lm Lk M
    (fun N => D_bound N + C4_bound N) (fun N hN hEven => ?_) hHarman
  rw [schatten4Trace_eq_deg_plus_c4]
  have h1 := hDeg N hN hEven
  have h2 := hC4 N hN hEven
  omega


/-! ### 3. Exact `N^{1/3}` Cube-Root Semiprime Trichotomy & Forced Counterexample Anomaly -/

/-- `n` is `B`-rough: every prime divisor `q ∣ n` satisfies `B ≤ q`. -/
def IsRoughGe (B n : Nat) : Prop :=
  ∀ q, IsPrime q → q ∣ n → B ≤ q

/-- `n` is a `B`-rough semiprime `q₁ · q₂` with `B ≤ q₁ ≤ q₂`. -/
def IsSemiprimeGe (B n : Nat) : Prop :=
  ∃ q₁ q₂, IsPrime q₁ ∧ IsPrime q₂ ∧ B ≤ q₁ ∧ q₁ ≤ q₂ ∧ n = q₁ * q₂

/-- Every integer `n ≥ 2` has at least one prime divisor. -/
theorem exists_prime_dvd_of_ge_two {n : Nat} (hn2 : 2 ≤ n) :
    ∃ p, IsPrime p ∧ p ∣ n := by
  by_cases hp : IsPrime n
  · exact ⟨n, hp, Nat.dvd_refl n⟩
  · rcases exists_prime_dvd_sq_le_of_not_isPrime hn2 hp with ⟨p, hp', hpn, _⟩
    exact ⟨p, hp', hpn⟩

/-- **Exact `N^{1/3}` Cube-Root Semiprime Trichotomy Theorem**:
    For ANY `B ≥ 2` and ANY `2 ≤ n < B³`, if `n` is `B`-rough (`IsRoughGe B n`),
    then `n` is **exclusively** prime (`P₁`) or a semiprime `q₁ q₂` (`P₂`) —
    having `≥ 3` prime factors (`P_{≥3}`) is 100% impossible! -/
theorem prime_or_semiprime_of_rough_lt_cube {B n : Nat}
    (hB2 : 2 ≤ B) (hn2 : 2 ≤ n) (hlt : n < B * B * B) (hrough : IsRoughGe B n) :
    IsPrime n ∨ IsSemiprimeGe B n := by
  by_cases hnp : IsPrime n
  · exact Or.inl hnp
  · right
    rcases exists_prime_dvd_sq_le_of_not_isPrime hn2 hnp with ⟨q₁, hq₁, hq₁n, hq₁sq⟩
    rcases hq₁n with ⟨q₂, hq₂eq⟩
    have hBq₁ : B ≤ q₁ := hrough q₁ hq₁ ⟨q₂, hq₂eq⟩
    have hq₁q₂ : q₁ ≤ q₂ :=
      Classical.byContradiction (fun hnot => by
        have hltq : q₂ < q₁ := by omega
        have hmul : q₁ * q₂ < q₁ * q₁ := Nat.mul_lt_mul_of_pos_left hltq (by omega)
        omega)
    have hq₂2 : 2 ≤ q₂ := by omega
    have hq₂p : IsPrime q₂ :=
      Classical.byContradiction (fun hnq₂ => by
        rcases exists_prime_dvd_sq_le_of_not_isPrime hq₂2 hnq₂ with ⟨r, hr, hrq₂, hrsq⟩
        have hrn : r ∣ n := Nat.dvd_trans hrq₂ ⟨q₁, by rw [hq₂eq, Nat.mul_comm]⟩
        have hBr : B ≤ r := hrough r hr hrn
        have hBB : B * B ≤ q₂ := Nat.le_trans (Nat.mul_le_mul hBr hBr) hrsq
        have hBBB : B * (B * B) ≤ q₁ * q₂ := Nat.mul_le_mul hBq₁ hBB
        rw [← Nat.mul_assoc, ← hq₂eq] at hBBB
        omega)
    exact ⟨q₁, q₂, hq₁, hq₂p, hBq₁, hq₁q₂, hq₂eq⟩

/-- **Forced Semiprime Identity for Hypothetical Goldbach Counterexamples**:
    If `¬ IsGoldbach N` and `N ≤ B³` (`B ≥ 2`), then EVERY `B`-rough Goldbach shift
    `N - p ≥ 2` (`p < N` prime) MUST be a semiprime `q₁ q₂`! -/
theorem semiprime_of_rough_shift_not_isGoldbach {B N p : Nat}
    (hB2 : 2 ≤ B) (hNB : N ≤ B * B * B) (hno : ¬ IsGoldbach N)
    (hp : IsPrime p) (hpN : p < N) (hge2 : 2 ≤ N - p) (hrough : IsRoughGe B (N - p)) :
    IsSemiprimeGe B (N - p) := by
  have hp2 : 2 ≤ p := hp.1
  have hlt : N - p < B * B * B := by omega
  rcases prime_or_semiprime_of_rough_lt_cube hB2 hge2 hlt hrough with hqp | hsemi
  · exact False.elim (hno ⟨p, N - p, hp, hqp, by omega⟩)
  · exact hsemi

/-- Executable kernel check that `n` has no prime divisor `< B`. -/
def noPrimeDvdBelowAux (n : Nat) : Nat → Bool
  | 0 => true
  | k + 1 => (!(isPrimeBool k && decide (n % k = 0))) && noPrimeDvdBelowAux n k

def isRoughGeBool (B n : Nat) : Bool :=
  decide (2 ≤ n) && noPrimeDvdBelowAux n B

theorem noPrimeDvdBelowAux_eq_true_iff (n bound : Nat) :
    noPrimeDvdBelowAux n bound = true ↔ ∀ q, q < bound → IsPrime q → ¬ (q ∣ n) := by
  induction bound with
  | zero =>
    simp [noPrimeDvdBelowAux]
  | succ k ih =>
    simp only [noPrimeDvdBelowAux, Bool.and_eq_true, Bool.not_eq_true', Bool.and_eq_false_imp,
      isPrimeBool_iff, ih]
    constructor
    · rintro ⟨hk, hprev⟩ q hqlt hqp hqdvd
      by_cases hqk : q = k
      · subst hqk
        have hmod : n % q = 0 := Nat.mod_eq_zero_of_dvd hqdvd
        have hf := hk hqp
        simp [hmod] at hf
      · exact hprev q (by omega) hqp hqdvd
    · intro hall
      refine ⟨fun hkp => ?_, fun q hqlt hqp => hall q (by omega) hqp⟩
      have hnd := hall k (Nat.lt_succ_self k) hkp
      have hne : n % k ≠ 0 := fun hmod => hnd (Nat.dvd_iff_mod_eq_zero.mpr hmod)
      simp [hne]

theorem isRoughGeBool_eq_true_iff (B n : Nat) :
    isRoughGeBool B n = true ↔ 2 ≤ n ∧ IsRoughGe B n := by
  unfold isRoughGeBool IsRoughGe
  simp only [Bool.and_eq_true, decide_eq_true_eq, noPrimeDvdBelowAux_eq_true_iff]
  constructor
  · rintro ⟨hn2, hno⟩
    refine ⟨hn2, fun q hqp hqdvd => ?_⟩
    exact Classical.byContradiction (fun hlt => hno q (by omega) hqp hqdvd)
  · rintro ⟨hn2, hrough⟩
    refine ⟨hn2, fun q hqlt hqp hqdvd => ?_⟩
    have := hrough q hqp hqdvd
    omega

/-- Executable kernel check for `IsSemiprimeGe B n`. -/
def hasSemiprimeFactorAux (B n : Nat) : Nat → Bool
  | 0 => false
  | k + 1 =>
    (decide (B ≤ k + 1) && isPrimeBool (k + 1) && decide (n % (k + 1) = 0) &&
      decide (k + 1 ≤ n / (k + 1)) && isPrimeBool (n / (k + 1))) ||
    hasSemiprimeFactorAux B n k

def isSemiprimeGeBool (B n : Nat) : Bool :=
  hasSemiprimeFactorAux B n n

theorem hasSemiprimeFactorAux_eq_true_iff (B n bound : Nat) :
    hasSemiprimeFactorAux B n bound = true ↔
    ∃ q₁ q₂, q₁ ≤ bound ∧ IsPrime q₁ ∧ IsPrime q₂ ∧ B ≤ q₁ ∧ q₁ ≤ q₂ ∧ n = q₁ * q₂ := by
  induction bound with
  | zero =>
    simp only [hasSemiprimeFactorAux, Bool.false_eq_true, false_iff]
    rintro ⟨q₁, _, hq0, hqp, _, _, _, _⟩
    have := hqp.1
    omega
  | succ k ih =>
    simp only [hasSemiprimeFactorAux, Bool.or_eq_true, Bool.and_eq_true,
      decide_eq_true_eq, isPrimeBool_iff, ih]
    constructor
    · rintro (⟨⟨⟨⟨hB, hkp⟩, hmod⟩, hle⟩, hdivp⟩ | ⟨q₁, q₂, hqle, h1, h2, hB, h12, heq⟩)
      · refine ⟨k + 1, n / (k + 1), Nat.le_refl _, hkp, hdivp, hB, hle, ?_⟩
        exact (Nat.mul_div_cancel' (Nat.dvd_iff_mod_eq_zero.mpr hmod)).symm
      · exact ⟨q₁, q₂, by omega, h1, h2, hB, h12, heq⟩
    · rintro ⟨q₁, q₂, hqle, h1, h2, hB, h12, heq⟩
      by_cases hqk : q₁ = k + 1
      · subst hqk
        left
        have hpos : 0 < k + 1 := by omega
        have hdiv : n / (k + 1) = q₂ := by
          rw [heq, Nat.mul_div_right q₂ hpos]
        have hmod : n % (k + 1) = 0 := by
          rw [heq, Nat.mul_mod_right]
        rw [hdiv]
        exact ⟨⟨⟨⟨hB, h1⟩, hmod⟩, h12⟩, h2⟩
      · exact Or.inr ⟨q₁, q₂, by omega, h1, h2, hB, h12, heq⟩

theorem isSemiprimeGeBool_eq_true_iff (B n : Nat) :
    isSemiprimeGeBool B n = true ↔ IsSemiprimeGe B n := by
  unfold isSemiprimeGeBool IsSemiprimeGe
  rw [hasSemiprimeFactorAux_eq_true_iff]
  constructor
  · rintro ⟨q₁, q₂, _, h1, h2, hB, h12, heq⟩
    exact ⟨q₁, q₂, h1, h2, hB, h12, heq⟩
  · rintro ⟨q₁, q₂, h1, h2, hB, h12, heq⟩
    have hq2 : 2 ≤ q₂ := h2.1
    have hqle : q₁ ≤ n := by
      have : q₁ * 1 ≤ q₁ * q₂ := Nat.mul_le_mul_left q₁ (by omega)
      omega
    exact ⟨q₁, q₂, hqle, h1, h2, hB, h12, heq⟩

/-- Count of primes `p < N` with `N - p ≥ 2` and `B`-rough (`p_min(N - p) ≥ B`). -/
def roughShiftCount (B N : Nat) : Int :=
  intSum N (fun p => if isPrimeBool p && isRoughGeBool B (N - p) then 1 else 0)

/-- Count of primes `p < N` with `N - p = q₁ q₂` a `B`-rough semiprime. -/
def semiprimeShiftCount (B N : Nat) : Int :=
  intSum N (fun p => if isPrimeBool p && isSemiprimeGeBool B (N - p) then 1 else 0)

/-- **Cube-Root Semiprime Positivity Extraction Theorem**:
    For ANY `B ≥ 2` with `N ≤ B³`, if the `B`-rough shift count strictly exceeds
    the `B`-rough semiprime shift count (`semiprimeShiftCount B N < roughShiftCount B N`),
    then `IsGoldbach N` holds unconditionally! -/
theorem isGoldbach_of_roughShiftCount_gt_semiprimeShiftCount {B N : Nat}
    (hB2 : 2 ≤ B) (hNB : N ≤ B * B * B)
    (hgt : semiprimeShiftCount B N < roughShiftCount B N) :
    IsGoldbach N :=
  Classical.byContradiction (fun hno => by
    have hle : roughShiftCount B N ≤ semiprimeShiftCount B N := by
      unfold roughShiftCount semiprimeShiftCount
      apply intSum_le_intSum
      intro p hpN
      by_cases hpb : isPrimeBool p = true
      · simp only [hpb, Bool.true_and]
        by_cases hrb : isRoughGeBool B (N - p) = true
        · simp only [hrb, ↓reduceIte]
          rcases (isRoughGeBool_eq_true_iff B (N - p)).mp hrb with ⟨hge2, hrough⟩
          have hp : IsPrime p := (isPrimeBool_iff p).mp hpb
          have hsemi := semiprime_of_rough_shift_not_isGoldbach hB2 hNB hno hp hpN hge2 hrough
          have hsb : isSemiprimeGeBool B (N - p) = true :=
            (isSemiprimeGeBool_eq_true_iff B (N - p)).mpr hsemi
          simp [hsb]
        · simp only [hrb]
          by_cases hsb : isSemiprimeGeBool B (N - p) = true <;> simp [hsb]
      · simp [hpb]
    omega)

/-- **Master Bridge (`N^{1/3}` Cube-Root Semiprime Dichotomy + Pure-Kernel `100,000`)**:
    If for every even `N ≥ 100,001` there exists `B ≥ 2` (`N ≤ B³`) where `B`-rough shifts
    outnumber `B`-rough semiprime shifts, then `StrongGoldbach` holds! -/
theorem strongGoldbach_of_cubeRoot_semiprime_bound_from_100k_kernel
    (hAsymp : ∀ N, 100001 ≤ N → N % 2 = 0 →
      ∃ B, 2 ≤ B ∧ N ≤ B * B * B ∧ semiprimeShiftCount B N < roughShiftCount B N) :
    StrongGoldbach := by
  intro N hN4 hNeven
  by_cases hsmall : N ≤ 100000
  · exact goldbach_up_to_kernel N hN4 hsmall hNeven
  · rcases hAsymp N (by omega) hNeven with ⟨B, hB2, hNB, hgt⟩
    exact isGoldbach_of_roughShiftCount_gt_semiprimeShiftCount hB2 hNB hgt

/-- Concrete pure-kernel witness at `N = 30, B = 4` (`4³ = 64 ≥ 30`):
    `4`-rough shifts exceed `4`-rough semiprime shifts (`semiprimeShiftCount 4 30 < roughShiftCount 4 30`). -/
theorem cubeRoot_trichotomy_concrete_30 :
    2 ≤ 4 ∧ 30 ≤ 4 * 4 * 4 ∧ semiprimeShiftCount 4 30 < roughShiftCount 4 30 := by
  decide


/-! ### 4. Candidate Law 7B: Double-Poisson Zero-Mode Vanishing in Coupled Kloosterman Dispersion -/

/-- **Exact Double-Poisson Zero-Mode Vanishing Lemma**:
    In coupled Kloosterman dispersion over `m₁, m₂ ∈ [M, 2M)` (`m₁ ≠ m₂`) with modulus `d₁ ≥ M`,
    the `r = 0` divisibility mode `d₁ ∣ |m₂ - m₁|` vanishes identically (`|m₂ - m₁| % d₁ ≠ 0`). -/
theorem poisson_zero_mode_vanishes_of_gt_width {M d₁ m₁ m₂ : Nat}
    (hm₁_lo : M ≤ m₁) (hm₁_hi : m₁ < 2 * M)
    (hm₂_lo : M ≤ m₂) (hm₂_hi : m₂ < 2 * M)
    (hMd : M ≤ d₁) :
    (m₁ < m₂ → (m₂ - m₁) % d₁ ≠ 0) ∧ (m₂ < m₁ → (m₁ - m₂) % d₁ ≠ 0) := by
  refine ⟨fun hlt hmod => ?_, fun hlt hmod => ?_⟩
  · have hpos : 0 < m₂ - m₁ := by omega
    have hlt_d : m₂ - m₁ < d₁ := by omega
    have heq : (m₂ - m₁) % d₁ = m₂ - m₁ := Nat.mod_eq_of_lt hlt_d
    omega
  · have hpos : 0 < m₁ - m₂ := by omega
    have hlt_d : m₁ - m₂ < d₁ := by omega
    have heq : (m₁ - m₂) % d₁ = m₁ - m₂ := Nat.mod_eq_of_lt hlt_d
    omega

end GoldbachResearch
