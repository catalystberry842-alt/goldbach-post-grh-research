/-
  GoldbachResearch/ConditionalBridge.lean
  Exact conditional master theorems connecting analytic bounds, Li & Liu's (2026)
  odd-character / quadratic-form operator framework, and bounded finite-range
  verification directly to `StrongGoldbach` and `WeakGoldbach`.

  STRICT INTEGRITY GUARANTEE:
    - ZERO global `axiom`s, ZERO `sorry`, ZERO `admit`, ZERO `unsafe`.
    - Every open analytic or spectral hypothesis (GRH, operator-norm bound,
      Hardy–Littlewood main-term dominance) is passed explicitly as a `Prop` parameter.
    - Pure-kernel instantiations at `N₀ = 100,001` (already > 4.5× Li & Liu's `e¹⁰ ≈ 22,026`
      construction threshold!) depend ONLY on `[propext]` (zero `native_decide`).
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.CharacterFilter
import GoldbachResearch.BoundedVerification

namespace GoldbachResearch

open OrderedCommRing

/-! ### 1. Abstract Absolute-Value Bounds in Any `OrderedCommRing` -/

/-- Exact two-sided absolute-value inequality `|x| ≤ bound` in any `OrderedCommRing`,
    written without requiring a total `abs` operation: `-bound ≤ x ∧ x ≤ bound`. -/
def AbsLe {R : Type} [OrderedCommRing R] (x bound : R) : Prop :=
  le (neg bound) x ∧ le x bound

theorem AbsLe.le_right {R : Type} [OrderedCommRing R] {x b : R} (h : AbsLe x b) :
    le x b := h.2

theorem AbsLe.neg_le_left {R : Type} [OrderedCommRing R] {x b : R} (h : AbsLe x b) :
    le (neg b) x := h.1

theorem AbsLe.mono {R : Type} [OrderedCommRing R] {x b₁ b₂ : R}
    (h : AbsLe x b₁) (hle : le b₁ b₂) : AbsLe x b₂ :=
  ⟨le_trans (neg_le_neg hle) h.1, le_trans h.2 hle⟩

/-- Core inequality algebra: if `G = M - E`, `|E| ≤ B`, and `B + P < M`, then `P < G`. -/
theorem lt_of_sub_absLe_and_lt {R : Type} [OrderedCommRing R] {G M E B P : R}
    (hdecomp : G = sub M E)
    (habs : AbsLe E B)
    (hdom : lt (add B P) M) :
    lt P G := by
  have h1 : le (sub M B) (sub M E) := sub_le_sub_left habs.2
  have h2 : lt (add (add B P) (neg B)) (add M (neg B)) := add_lt_add_right hdom (neg B)
  have hcancel : add (add B P) (neg B) = P := by
    rw [add_comm B P, add_assoc, add_neg_cancel, add_zero]
  rw [hcancel] at h2
  have h2' : lt P (sub M B) := h2
  rw [hdecomp]
  exact lt_of_lt_of_le h2' h1

/-- Quantitative margin lower bound: if `G = M - E`, `|E| ≤ B`, and `nonPrime ≤ P`,
    then `M - B - P ≤ G - nonPrime`. -/
theorem sub_le_prime_margin {R : Type} [OrderedCommRing R] {G M E B P nonPrime primePart : R}
    (hsplit : G = add primePart nonPrime)
    (hdecomp : G = sub M E)
    (habs : AbsLe E B)
    (hpp : le nonPrime P) :
    le (sub (sub M B) P) primePart := by
  have h1 : le (sub M B) G := by
    rw [hdecomp]
    exact sub_le_sub_left habs.2
  have h2 : le (sub (sub M B) P) (sub G nonPrime) := by
    unfold sub
    exact add_le_add h1 (neg_le_neg hpp)
  have h3 : sub G nonPrime = primePart := by
    rw [hsplit, add_sub_cancel]
  rw [h3] at h2
  exact h2

/-! ### 2. Part (a): General Weighted Prime-Pair Positivity Master Theorems -/

/-- Single-integer analytic positivity extraction over any `OrderedCommRing R`:
    if `pairSum w N = M - E`, `|E| ≤ ErrBound`, `nonPrimePairSum w N ≤ PrimePow`,
    and `ErrBound + PrimePow < M`, then `primePairSum w N > 0` and `IsGoldbach N`. -/
theorem isGoldbach_of_analytic_decomposition {R : Type} [OrderedCommRing R]
    (w : Nat → Nat → R) (N : Nat) (M E ErrBound PrimePow : R)
    (hdecomp : pairSum w N = sub M E)
    (herror : AbsLe E ErrBound)
    (hpp : le (nonPrimePairSum w N) PrimePow)
    (hdom : lt (add ErrBound PrimePow) M) :
    lt zero (primePairSum w N) ∧ IsGoldbach N := by
  have hgt_P : lt PrimePow (pairSum w N) :=
    lt_of_sub_absLe_and_lt hdecomp herror hdom
  have hgt : lt (nonPrimePairSum w N) (pairSum w N) :=
    lt_of_le_of_lt hpp hgt_P
  have hpos : lt zero (primePairSum w N) := by
    have hsub := sub_pos_of_lt hgt
    rw [pairSum_eq_add, add_sub_cancel] at hsub
    exact hsub
  exact ⟨hpos, isGoldbach_of_primePairSum_pos w N hpos⟩

/-- **Conditional Master Theorem (Part a — General Analytic Positivity Bridge)**:
    Combining bounded verification for even `4 ≤ N < N0` with an asymptotic analytic
    decomposition `G(N) = M(N) - E(N)` satisfying `|E(N)| ≤ ErrBound(N)`,
    `nonPrimePairSum (w N) N ≤ PrimePow(N)`, and `M(N) > ErrBound(N) + PrimePow(N)`
    for all even `N ≥ N0` yields `StrongGoldbach`. -/
theorem strongGoldbach_of_analytic_positivity {R : Type} [OrderedCommRing R]
    (N0 : Nat)
    (w : Nat → Nat → Nat → R)
    (M E ErrBound PrimePow : Nat → R)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (herror : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (ErrBound N))
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (ErrBound N) (PrimePow N)) (M N)) :
    StrongGoldbach := by
  apply strongGoldbach_of_threshold_and_ordered_pos N0 w hbound
  intro N hN heven
  have hgt_P : lt (PrimePow N) (pairSum (w N) N) :=
    lt_of_sub_absLe_and_lt (hdecomp N hN heven) (herror N hN heven) (hdom N hN heven)
  exact lt_of_le_of_lt (hpp N hN heven) hgt_P

/-- Corollary yielding Ternary (Weak) Goldbach directly from the analytic positivity bridge. -/
theorem weakGoldbach_of_analytic_positivity {R : Type} [OrderedCommRing R]
    (N0 : Nat)
    (w : Nat → Nat → Nat → R)
    (M E ErrBound PrimePow : Nat → R)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (herror : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (ErrBound N))
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (ErrBound N) (PrimePow N)) (M N)) :
    WeakGoldbach :=
  strong_implies_weak
    (strongGoldbach_of_analytic_positivity N0 w M E ErrBound PrimePow hbound hdecomp herror hpp hdom)

/-! ### 3. Part (b): Li–Liu (2026) Abstract Quadratic-Form Operator Bridge -/

/-- Single-integer Li–Liu quadratic-form operator bridge:
    if `G(N) = M(N) - E(N)` with quadratic-form error bound `|E(N)| ≤ OpNorm(N) · Q(N)`,
    non-prime contribution `≤ PrimePow(N)`, and main-term dominance
    `M(N) > OpNorm(N) · Q(N) + PrimePow(N)`, then `primePairSum w N > 0` and `IsGoldbach N`. -/
theorem li_liu_operator_positivity {R : Type} [OrderedCommRing R]
    (w : Nat → Nat → R) (N : Nat) (M E OpNorm Q PrimePow : R)
    (hdecomp : pairSum w N = sub M E)
    (hquad : AbsLe E (mul OpNorm Q))
    (hpp : le (nonPrimePairSum w N) PrimePow)
    (hdom : lt (add (mul OpNorm Q) PrimePow) M) :
    lt zero (primePairSum w N) ∧ IsGoldbach N :=
  isGoldbach_of_analytic_decomposition w N M E (mul OpNorm Q) PrimePow hdecomp hquad hpp hdom

/-- **Conditional Master Theorem (Part b — Li–Liu Operator-Norm Bridge)**:
    If for all even `N ≥ N0`:
      1. `G(N) = M(N) - E(N)` (weighted pair sum equals main term minus arithmetic residual),
      2. `|E(N)| ≤ OpNorm(N) · Q(N)` (Hardy-space quadratic-form bound `|⟨T_N h, h⟩| ≤ ‖T_N‖ ‖h‖²`),
      3. `NonPrimePairSum(N) ≤ PrimePow(N)` (proper prime-power & non-prime contribution bound),
      4. `M(N) > OpNorm(N) · Q(N) + PrimePow(N)` (main-term dominance),
    and all even `4 ≤ N < N0` are Goldbach, then `StrongGoldbach` holds! -/
theorem strongGoldbach_of_li_liu_operator_bridge {R : Type} [OrderedCommRing R]
    (N0 : Nat)
    (w : Nat → Nat → Nat → R)
    (M E OpNorm Q PrimePow : Nat → R)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (hquad : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (mul (OpNorm N) (Q N)))
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (mul (OpNorm N) (Q N)) (PrimePow N)) (M N)) :
    StrongGoldbach :=
  strongGoldbach_of_analytic_positivity N0 w M E (fun N => mul (OpNorm N) (Q N)) PrimePow
    hbound hdecomp hquad hpp hdom

/-- **Li–Liu Spectral Zero-Free Region → Operator-Norm → Goldbach Chain**:
    Refines the operator bridge by separating the spectral-hypothesis bound
    `OpNorm(N) ≤ κ · δ(N)` (from a zero-free region of the quaternionic spectral function
    `X_N(q)` in Li & Liu 2026, Eq. (1.5)–(1.6)) from the quadratic-form bound
    `|E(N)| ≤ OpNorm(N) · Q(N)` with `Q(N) ≥ 0`. -/
theorem strongGoldbach_of_li_liu_spectral_bridge {R : Type} [OrderedCommRing R]
    (N0 : Nat)
    (w : Nat → Nat → Nat → R)
    (M E OpNorm Q PrimePow δ : Nat → R)
    (κ : R)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (hquad : ∀ N, N ≥ N0 → N % 2 = 0 → AbsLe (E N) (mul (OpNorm N) (Q N)))
    (hQnonneg : ∀ N, N ≥ N0 → N % 2 = 0 → le zero (Q N))
    (hspec : ∀ N, N ≥ N0 → N % 2 = 0 → le (OpNorm N) (mul κ (δ N)))
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → lt (add (mul (mul κ (δ N)) (Q N)) (PrimePow N)) (M N)) :
    StrongGoldbach := by
  apply strongGoldbach_of_li_liu_operator_bridge N0 w M E OpNorm Q PrimePow hbound hdecomp hquad hpp
  intro N hN heven
  have hmul : le (mul (OpNorm N) (Q N)) (mul (mul κ (δ N)) (Q N)) := by
    rw [mul_comm (OpNorm N) (Q N), mul_comm (mul κ (δ N)) (Q N)]
    exact mul_le_mul_of_nonneg_left (hspec N hN heven) (hQnonneg N hN heven)
  have hadd : le (add (mul (OpNorm N) (Q N)) (PrimePow N))
                 (add (mul (mul κ (δ N)) (Q N)) (PrimePow N)) :=
    add_le_add_right hmul (PrimePow N)
  exact lt_of_le_of_lt hadd (hdom N hN heven)

/-! #### Concrete `Int` Specialization & Quantitative Representation Lower Bound -/

/-- Concrete `Int` specialization of the Li–Liu operator bridge using standard arithmetic notation. -/
theorem strongGoldbach_of_li_liu_bridge_int
    (N0 : Nat)
    (w : Nat → Nat → Nat → Int)
    (M E OpNorm Q PrimePow : Nat → Int)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hdecomp : ∀ N, N ≥ N0 → N % 2 = 0 → pairSumInt (w N) N = M N - E N)
    (hquad : ∀ N, N ≥ N0 → N % 2 = 0 → -(OpNorm N * Q N) ≤ E N ∧ E N ≤ OpNorm N * Q N)
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → nonPrimePairSumInt (w N) N ≤ PrimePow N)
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 → M N > OpNorm N * Q N + PrimePow N) :
    StrongGoldbach := by
  apply strongGoldbach_of_li_liu_operator_bridge (R := Int) N0 w M E OpNorm Q PrimePow hbound
  · intro N hN heven
    have h := hdecomp N hN heven
    unfold pairSumInt at h
    unfold pairSum OrderedCommRing.sub
    rw [← sumRangeInt_eq_ordered]
    change sumRangeInt (fun a => w N a (N - a)) (N + 1) = M N + -(E N)
    omega
  · intro N hN heven
    exact hquad N hN heven
  · intro N hN heven
    have h := hpp N hN heven
    unfold nonPrimePairSumInt at h
    unfold nonPrimePairSum
    rw [← sumRangeInt_eq_ordered]
    exact h
  · intro N hN heven
    exact hdom N hN heven

/-- **Quantitative Representation-Count Lower Bound** (abstracting Li & Liu's
    `r(N) ≫_ϕ S(N) N / (log N)²`):
    if `pairSumInt w N = M - E`, `|E| ≤ OpNorm * Q`, `nonPrimePairSumInt w N ≤ PrimePow`,
    and every prime pair summing to `N` has weight `w p q ≤ W`, then
    `M - OpNorm * Q - PrimePow ≤ W * goldbachCount N`. -/
theorem goldbachCount_lower_bound_of_li_liu_int
    (w : Nat → Nat → Int) (N : Nat) (M E OpNorm Q PrimePow W : Int)
    (hdecomp : pairSumInt w N = M - E)
    (hquad : -(OpNorm * Q) ≤ E ∧ E ≤ OpNorm * Q)
    (hpp : nonPrimePairSumInt w N ≤ PrimePow)
    (hW : ∀ p q, IsPrime p → IsPrime q → p + q = N → w p q ≤ W) :
    M - OpNorm * Q - PrimePow ≤ W * (goldbachCount N : Int) := by
  have hsplit : pairSumInt w N = primePairSumInt w N + nonPrimePairSumInt w N :=
    pairSumInt_eq_add w N
  have hcount : primePairSumInt w N ≤ W * (goldbachCount N : Int) :=
    primePairSumInt_le_mul_goldbachCount w N W hW
  omega

/-! ### 4. Part (c): Direct Odd-Character Second-Moment Bridge (`CharacterFilter` → `StrongGoldbach`) -/

/-- Prime-pair portion of the coprime Goldbach correlation `G(N)` from `CharacterFilter.lean`. -/
def goldbachPrimeCoprime (N : Nat) (f : Nat → Int) : Int :=
  StarDomain.listSum (R := Int) ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 && isPrimeBool a && isPrimeBool (N - a)
    then f a * f (N - a) else 0))

/-- Non-prime-pair portion (proper prime powers / composites) of the coprime correlation `G(N)`. -/
def goldbachNonPrimeCoprime (N : Nat) (f : Nat → Int) : Int :=
  StarDomain.listSum (R := Int) ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 && !(isPrimeBool a && isPrimeBool (N - a))
    then f a * f (N - a) else 0))

private theorem listSum_int_add_eq (l : List Nat) (g h : Nat → Int) :
    StarDomain.listSum (R := Int) (l.map (fun a => g a + h a)) =
      StarDomain.listSum (R := Int) (l.map g) + StarDomain.listSum (R := Int) (l.map h) :=
  StarDomain.listSum_map_add (R := Int) l g h

/-- Exact decomposition of `CharacterFilter.goldbachWeightedCoprime` into prime pairs
    plus non-prime pairs. -/
theorem goldbachWeightedCoprime_eq_add (N : Nat) (f : Nat → Int) :
    CompleteCharacterSystem.goldbachWeightedCoprime (N := N) (R := Int) f =
      goldbachPrimeCoprime N f + goldbachNonPrimeCoprime N f := by
  unfold CompleteCharacterSystem.goldbachWeightedCoprime goldbachPrimeCoprime goldbachNonPrimeCoprime
  rw [← listSum_int_add_eq]
  apply StarDomain.listSum_map_congr
  intro a _
  change (if 0 < a && Nat.gcd a N == 1 then f a * f (N - a) else 0) =
    (if 0 < a && Nat.gcd a N == 1 && isPrimeBool a && isPrimeBool (N - a) then f a * f (N - a) else 0) +
    (if 0 < a && Nat.gcd a N == 1 && !(isPrimeBool a && isPrimeBool (N - a)) then f a * f (N - a) else 0)
  cases h0 : decide (0 < a) <;> cases hc : (Nat.gcd a N == 1) <;>
  cases hp : isPrimeBool a <;> cases hq : isPrimeBool (N - a) <;> simp

private theorem exists_pos_in_listSum_int {α : Type} {l : List α} {g : α → Int}
    (hpos : 0 < StarDomain.listSum (R := Int) (l.map g)) :
    ∃ a ∈ l, 0 < g a := by
  induction l with
  | nil =>
    change 0 < (0 : Int) at hpos
    omega
  | cons x xs ih =>
    change 0 < g x + StarDomain.listSum (R := Int) (xs.map g) at hpos
    by_cases hx : 0 < g x
    · exact ⟨x, List.Mem.head xs, hx⟩
    · have htail : 0 < StarDomain.listSum (R := Int) (xs.map g) := by omega
      rcases ih htail with ⟨a, ha, hga⟩
      exact ⟨a, List.Mem.tail x ha, hga⟩

/-- Euler's totient `φ(N) ≥ 1` for every `N ≥ 2` (since `1 ∈ unitsList N`). -/
theorem totient_pos {N : Nat} (hN : N ≥ 2) : 0 < totient N := by
  have h1mem : 1 ∈ unitsList N := mem_unitsList.mpr ⟨by omega, Nat.gcd_one_left N⟩
  unfold totient
  cases hl : unitsList N with
  | nil => rw [hl] at h1mem; cases h1mem
  | cons _ _ => simp

private theorem starDomainInt_natCast (k : Nat) :
    StarDomain.natCast (R := Int) k = (k : Int) := by
  induction k with
  | zero => rfl
  | succ j ih =>
    change StarDomain.natCast (R := Int) j + 1 = ((j + 1 : Nat) : Int)
    rw [ih]
    omega

/-- **Direct Odd-Character Second-Moment Goldbach Extraction**:
    Connects `CharacterFilter.odd_char_goldbach_formula` (`φ(N) · G(N) = φ(N) · D(N) - 2 · M_odd(N)`)
    directly to `IsGoldbach N`! If the odd-character second moment satisfies
    `2 · M_odd(f, N) + φ(N) · PrimePow < φ(N) · D(f, N)` with `goldbachNonPrimeCoprime N f ≤ PrimePow`,
    then `IsGoldbach N` holds. -/
theorem isGoldbach_of_oddChar_moment_bound {N : Nat}
    (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int)
    (hpp : goldbachNonPrimeCoprime N f ≤ PrimePow)
    (hdom : 2 * sys.oddCharMoment f + (totient N : Int) * PrimePow <
            (totient N : Int) * CompleteCharacterSystem.diagSum (N := N) f) :
    IsGoldbach N := by
  have hform := sys.odd_char_goldbach_formula f
  change StarDomain.natCast (R := Int) (totient N) *
      CompleteCharacterSystem.goldbachWeightedCoprime (N := N) f =
    StarDomain.natCast (R := Int) (totient N) * CompleteCharacterSystem.diagSum (N := N) f +
      -(StarDomain.natCast (R := Int) 2 * sys.oddCharMoment f) at hform
  rw [starDomainInt_natCast, starDomainInt_natCast] at hform
  rw [goldbachWeightedCoprime_eq_add] at hform
  have hphi_pos : 0 < (totient N : Int) := by
    have hN2 : N ≥ 2 := by have := sys.hN; omega
    have := totient_pos hN2
    omega
  have hmul_pos : 0 < (totient N : Int) * goldbachPrimeCoprime N f := by
    have h1 : (totient N : Int) * goldbachNonPrimeCoprime N f ≤ (totient N : Int) * PrimePow :=
      Int.mul_le_mul_of_nonneg_left hpp (by omega)
    have hdist : (totient N : Int) * (goldbachPrimeCoprime N f + goldbachNonPrimeCoprime N f) =
        (totient N : Int) * goldbachPrimeCoprime N f + (totient N : Int) * goldbachNonPrimeCoprime N f :=
      Int.mul_add _ _ _
    omega
  have hprime_pos : 0 < goldbachPrimeCoprime N f := by
    by_cases hle : goldbachPrimeCoprime N f ≤ 0
    · have hle0 : (totient N : Int) * goldbachPrimeCoprime N f ≤ (totient N : Int) * 0 :=
        Int.mul_le_mul_of_nonneg_left hle (by omega)
      simp at hle0
      omega
    · omega
  unfold goldbachPrimeCoprime at hprime_pos
  rcases exists_pos_in_listSum_int hprime_pos with ⟨a, ha_mem, ha_pos⟩
  have ha_lt : a < N := List.mem_range.mp ha_mem
  cases hcond : (0 < a && Nat.gcd a N == 1 && isPrimeBool a && isPrimeBool (N - a))
  · simp [hcond] at ha_pos
  · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
    exact ⟨a, N - a, isPrime_of_isPrimeBool hcond.1.2, isPrime_of_isPrimeBool hcond.2, by omega⟩

/-- **Conditional Master Theorem (Part c — Odd-Character Moment Bridge)**:
    Combines finite bounded verification up to `N0` with an asymptotic family of
    `CompleteCharacterSystem N Int` + weights `f N` satisfying the odd-character
    second-moment domination inequality to yield `StrongGoldbach`. -/
theorem strongGoldbach_of_oddChar_bridge
    (N0 : Nat)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (htail : ∀ N, N ≥ N0 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        2 * sys.oddCharMoment f + (totient N : Int) * PrimePow <
          (totient N : Int) * CompleteCharacterSystem.diagSum (N := N) f) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < N0
  · exact hbound N hN4 hlt heven
  · rcases htail N (by omega) heven with ⟨sys, f, PrimePow, hpp, hdom⟩
    exact isGoldbach_of_oddChar_moment_bound sys f PrimePow hpp hdom

/-! ### 5. Part (d): Pre-Wired Kernel-Certified Threshold Instantiations (`N₀ = 100,001` & `1,000,001`) -/

/-- **Pure-Kernel Pre-Wired Li–Liu Master Theorem (`N₀ = 100,001 > 4.5 × e¹⁰`)**:
    Plugs our 100% pure-kernel bounded verification (`goldbach_lt_kernel`, up to `100,000`)
    directly into the Li–Liu operator bridge. Note that `100,001` already exceeds Li & Liu's
    `e¹⁰ ≈ 22,026` Hilbert–Pólya construction threshold by more than 4.5×!
    Any future proof of the analytic hypotheses for all even `N ≥ 100,001` immediately
    yields a 100% kernel-verified proof of `StrongGoldbach` with ZERO `native_decide`. -/
theorem strongGoldbach_of_li_liu_from_100k_kernel {R : Type} [OrderedCommRing R]
    (w : Nat → Nat → Nat → R)
    (M E OpNorm Q PrimePow : Nat → R)
    (hdecomp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (hquad : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → AbsLe (E N) (mul (OpNorm N) (Q N)))
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      lt (add (mul (OpNorm N) (Q N)) (PrimePow N)) (M N)) :
    StrongGoldbach :=
  strongGoldbach_of_li_liu_operator_bridge (B_kernel + 1) w M E OpNorm Q PrimePow
    goldbach_lt_kernel hdecomp hquad hpp hdom

/-- **Pure-Kernel Pre-Wired Analytic Positivity Master Theorem (`N₀ = 100,001`)**:
    Instantiates the general analytic positivity bridge with `goldbach_lt_kernel`. -/
theorem strongGoldbach_of_analytic_from_100k_kernel {R : Type} [OrderedCommRing R]
    (w : Nat → Nat → Nat → R)
    (M E ErrBound PrimePow : Nat → R)
    (hdecomp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (herror : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → AbsLe (E N) (ErrBound N))
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → lt (add (ErrBound N) (PrimePow N)) (M N)) :
    StrongGoldbach :=
  strongGoldbach_of_analytic_positivity (B_kernel + 1) w M E ErrBound PrimePow
    goldbach_lt_kernel hdecomp herror hpp hdom

/-- **Native-Compiled Pre-Wired Li–Liu Master Theorem (`N₀ = 1,000,001`)**:
    Plugs `goldbach_lt_native` (up to `1,000,000`, using `native_decide`) into the Li–Liu
    operator bridge. Explicitly carries `Lean.ofReduceBool` and `Lean.trustCompiler`; see
    `strongGoldbach_of_li_liu_from_100k_kernel` for the 100% pure-kernel version. -/
theorem strongGoldbach_of_li_liu_from_1M_native {R : Type} [OrderedCommRing R]
    (w : Nat → Nat → Nat → R)
    (M E OpNorm Q PrimePow : Nat → R)
    (hdecomp : ∀ N, N ≥ B_native + 1 → N % 2 = 0 → pairSum (w N) N = sub (M N) (E N))
    (hquad : ∀ N, N ≥ B_native + 1 → N % 2 = 0 → AbsLe (E N) (mul (OpNorm N) (Q N)))
    (hpp : ∀ N, N ≥ B_native + 1 → N % 2 = 0 → le (nonPrimePairSum (w N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_native + 1 → N % 2 = 0 →
      lt (add (mul (OpNorm N) (Q N)) (PrimePow N)) (M N)) :
    StrongGoldbach :=
  strongGoldbach_of_li_liu_operator_bridge (B_native + 1) w M E OpNorm Q PrimePow
    goldbach_lt_native hdecomp hquad hpp hdom

end GoldbachResearch
