/-
  GoldbachResearch/VaughanOperatorSplit.lean
  Candidate Law 2: Exact Bilinear / Cutoff Decomposition of the Odd-Character Projection,
  Short-Short Annihilation Theorem, and 3-Way Vaughan Operator Split.

  Main results proved with ZERO `sorry`, ZERO custom axioms, and ZERO `native_decide`:
    1. Exact additive & bilinear expansion of `charSum`, `diagSum`, and `oddCharMoment`
       for any split `f = f₁ + f₂`:
           `P_χ(f₁ + f₂) = P_χ(f₁) + P_χ(f₂)`,
           `M_odd(f₁ + f₂) = M_odd(f₁) + M_odd(f₂) + (Cross_{12} + Cross_{21})`,
           `D(f₁ + f₂) = D(f₁) + D(f₂) + 2 · D_cross(f₁, f₂)`.
    2. **Exact Short-Short Annihilation Theorem** (formalizing the Track A discovery):
       For ANY `f_short` supported on `1 ≤ a < N/2` (more generally `2a < N`),
       `G(f_short) = 0` and odd-character orthogonality annihilates 100% of the
       short-short diagonal variance identically:
           `2 · M_odd(f_short) = φ(N) · D(f_short)`.
    3. **Exact Reduced Goldbach Formula after Short-Short Cancellation**:
           `φ(N) · G(f_short + f_long) = φ(N) · (D(f_long) + 2 · D_cross(f_short, f_long))`
                                       `- 2 · (M_odd(f_long) + Cross_odd(f_short, f_long))`,
       and for the canonical midpoint cutoff `f = shortCut N f + longCut N f` (disjoint support):
           `φ(N) · G(f) = φ(N) · D(longCut N f) - 2 · (M_odd(longCut N f) + Cross_odd(shortCut, longCut))`.
    4. **Exact 3-Way Vaughan Algebraic Decomposition (`f = f₀ + f_I + f_II`)**:
       Proves exact expansion and automatic annihilation of `2 · M_odd(f₀) = φ(N) · D(f₀)`
       whenever the initial Vaughan segment `f₀` is supported on `2a < N` (e.g. `n ≤ U < N/2`).
    5. Conditional `StrongGoldbach` & `WeakGoldbach` master bridges wired directly to our
       100% pure-kernel bounded verification `goldbach_lt_kernel` (`N₀ = 100,001`).
    6. Concrete kernel-verified instances at `N = 8` (`sys8`) and `N = 12` (`sys12`).
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.CharacterFilter
import GoldbachResearch.BoundedVerification
import GoldbachResearch.ConditionalBridge
import GoldbachResearch.EvenOddDeficit

namespace GoldbachResearch

/-! ### 1. Bilinear Algebraic Helpers in `StarDomain` -/

namespace StarDomain

variable {R : Type} [StarDomain R]

/-- Identical left cancellation across subtraction: `(a + b) - (a + c) = b - c`. -/
theorem add_sub_add_cancel_left (a b c : R) :
    sub (add a b) (add a c) = sub b c := by
  unfold sub
  rw [neg_add, add_assoc, ← add_assoc b (neg a) (neg c), add_comm b (neg a),
    add_assoc (neg a) b (neg c), ← add_assoc a (neg a), add_neg_cancel, zero_add]

/-- Exact bilinear expansion `(x + y)(u + v) = (xu + yv) + (xv + yu)`. -/
theorem mul_add_add_rearr (x y u v : R) :
    mul (add x y) (add u v) =
      add (add (mul x u) (mul y v)) (add (mul x v) (mul y u)) := by
  rw [right_distrib, left_distrib, left_distrib]
  rw [add_assoc (mul x u), ← add_assoc (mul x v) (mul y u) (mul y v),
    add_comm (add (mul x v) (mul y u)) (mul y v), ← add_assoc (mul x u) (mul y v)]

/-- Exact square expansion `(x + y)(x + y) = (x² + y²) + 2(xy)`. -/
theorem mul_add_self (x y : R) :
    mul (add x y) (add x y) =
      add (add (mul x x) (mul y y)) (mul (natCast 2) (mul x y)) := by
  rw [mul_add_add_rearr, mul_comm y x, mul_two]

end StarDomain

/-! ### 2. Bilinear Character Sums, Diagonal & Odd-Character Moment Expansions -/

namespace CompleteCharacterSystem

variable {N : Nat} {R : Type} [StarDomain R] (sys : CompleteCharacterSystem N R)

/-- Pointwise sum of two weights `f₁ + f₂`. -/
def addWeight (f₁ f₂ : Nat → R) : Nat → R :=
  fun n => StarDomain.add (f₁ n) (f₂ n)

/-- Pointwise 3-way Vaughan sum `f₀ + (f_I + f_II)`. -/
def addWeight3 (f₀ fI fII : Nat → R) : Nat → R :=
  addWeight f₀ (addWeight fI fII)

/-- Coprime diagonal bilinear form `D_cross(f, g) = ∑_{0 < a < N, (a,N)=1} f(a) g(a)`. -/
def diagBilinear (f g : Nat → R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (g a) else StarDomain.zero))

/-- Coprime Goldbach bilinear form `G(f, g) = ∑_{0 < a < N, (a,N)=1} f(a) g(N - a)`. -/
def goldbachBilinear (f g : Nat → R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (g (N - a)) else StarDomain.zero))

/-- Odd-character bilinear form `B_odd(f, g) = ∑_{χ ∈ X_N⁻} P_χ(f) · P̄_χ(g)`. -/
def oddCharBilinear (f g : Nat → R) : R :=
  StarDomain.listSum (sys.oddChars.map (fun χ =>
    StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) g χ)))

/-- Symmetric odd-character cross moment `Cross_odd(f, g) = B_odd(f, g) + B_odd(g, f)`. -/
def oddCharCross (f g : Nat → R) : R :=
  StarDomain.add (sys.oddCharBilinear f g) (sys.oddCharBilinear g f)

theorem diagBilinear_self (f : Nat → R) :
    diagBilinear (N := N) f f = diagSum (N := N) f := rfl

theorem diagBilinear_comm (f g : Nat → R) :
    diagBilinear (N := N) f g = diagBilinear (N := N) g f := by
  unfold diagBilinear
  apply StarDomain.listSum_map_congr
  intro a _
  by_cases h : (0 < a && Nat.gcd a N == 1) = true
  · simp [h, StarDomain.mul_comm]
  · have hf : (0 < a && Nat.gcd a N == 1) = false := by
      cases hc : (0 < a && Nat.gcd a N == 1)
      · rfl
      · exact False.elim (h hc)
    simp [hf]

theorem goldbachBilinear_self (f : Nat → R) :
    goldbachBilinear (N := N) f f = goldbachWeightedCoprime (N := N) f := rfl

theorem oddCharBilinear_self (f : Nat → R) :
    sys.oddCharBilinear f f = sys.oddCharMoment f := rfl

theorem oddCharCross_comm (f g : Nat → R) :
    sys.oddCharCross f g = sys.oddCharCross g f :=
  StarDomain.add_comm _ _

/-- Linearity of `charSum`: `P_χ(f₁ + f₂) = P_χ(f₁) + P_χ(f₂)`. -/
theorem charSum_add (f₁ f₂ : Nat → R) (χ : DirichletChar N R) :
    charSum (N := N) (addWeight f₁ f₂) χ =
      StarDomain.add (charSum (N := N) f₁ χ) (charSum (N := N) f₂ χ) := by
  unfold charSum addWeight
  rw [← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro a _
  by_cases ha : 0 < a
  · simp [ha, StarDomain.right_distrib]
  · simp [ha, StarDomain.zero_add]

/-- Linearity of `charSumConj`: `P̄_χ(f₁ + f₂) = P̄_χ(f₁) + P̄_χ(f₂)`. -/
theorem charSumConj_add (f₁ f₂ : Nat → R) (χ : DirichletChar N R) :
    charSumConj (N := N) (addWeight f₁ f₂) χ =
      StarDomain.add (charSumConj (N := N) f₁ χ) (charSumConj (N := N) f₂ χ) := by
  unfold charSumConj addWeight
  rw [← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro b _
  by_cases hb : 0 < b
  · simp [hb, StarDomain.right_distrib]
  · simp [hb, StarDomain.zero_add]

/-- Left additivity of `diagBilinear`. -/
theorem diagBilinear_add_left (f₁ f₂ g : Nat → R) :
    diagBilinear (N := N) (addWeight f₁ f₂) g =
      StarDomain.add (diagBilinear (N := N) f₁ g) (diagBilinear (N := N) f₂ g) := by
  unfold diagBilinear addWeight
  rw [← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro a _
  cases (0 < a && Nat.gcd a N == 1) <;> simp [StarDomain.right_distrib, StarDomain.zero_add]

/-- Right additivity of `diagBilinear`. -/
theorem diagBilinear_add_right (f g₁ g₂ : Nat → R) :
    diagBilinear (N := N) f (addWeight g₁ g₂) =
      StarDomain.add (diagBilinear (N := N) f g₁) (diagBilinear (N := N) f g₂) := by
  rw [diagBilinear_comm, diagBilinear_add_left, diagBilinear_comm g₁ f, diagBilinear_comm g₂ f]

/-- Left additivity of `oddCharBilinear`. -/
theorem oddCharBilinear_add_left (f₁ f₂ g : Nat → R) :
    sys.oddCharBilinear (addWeight f₁ f₂) g =
      StarDomain.add (sys.oddCharBilinear f₁ g) (sys.oddCharBilinear f₂ g) := by
  unfold oddCharBilinear
  rw [← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro χ _
  rw [charSum_add, StarDomain.right_distrib]

/-- Right additivity of `oddCharBilinear`. -/
theorem oddCharBilinear_add_right (f g₁ g₂ : Nat → R) :
    sys.oddCharBilinear f (addWeight g₁ g₂) =
      StarDomain.add (sys.oddCharBilinear f g₁) (sys.oddCharBilinear f g₂) := by
  unfold oddCharBilinear
  rw [← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro χ _
  rw [charSumConj_add, StarDomain.left_distrib]

/-- Right additivity of the symmetric cross moment `Cross_odd(f, g₁ + g₂) = Cross_odd(f, g₁) + Cross_odd(f, g₂)`. -/
theorem oddCharCross_add_right (f g₁ g₂ : Nat → R) :
    sys.oddCharCross f (addWeight g₁ g₂) =
      StarDomain.add (sys.oddCharCross f g₁) (sys.oddCharCross f g₂) := by
  unfold oddCharCross
  rw [sys.oddCharBilinear_add_right, sys.oddCharBilinear_add_left]
  rw [StarDomain.add_assoc, ← StarDomain.add_assoc (sys.oddCharBilinear f g₂),
    StarDomain.add_comm (sys.oddCharBilinear f g₂) (sys.oddCharBilinear g₁ f),
    StarDomain.add_assoc (sys.oddCharBilinear g₁ f), ← StarDomain.add_assoc]

/-- **Exact Bilinear Expansion of the Odd-Character Second Moment**:
    For ANY additive split `f = f₁ + f₂`:
        `M_odd(f₁ + f₂) = (M_odd(f₁) + M_odd(f₂)) + (B_odd(f₁, f₂) + B_odd(f₂, f₁))`. -/
theorem oddCharMoment_add (f₁ f₂ : Nat → R) :
    sys.oddCharMoment (addWeight f₁ f₂) =
      StarDomain.add
        (StarDomain.add (sys.oddCharMoment f₁) (sys.oddCharMoment f₂))
        (sys.oddCharCross f₁ f₂) := by
  unfold oddCharMoment oddCharCross oddCharBilinear
  rw [← StarDomain.listSum_map_add, ← StarDomain.listSum_map_add, ← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro χ _
  rw [charSum_add, charSumConj_add]
  exact StarDomain.mul_add_add_rearr _ _ _ _

/-- **Exact Bilinear Expansion of the Diagonal Sum**:
    For ANY additive split `f = f₁ + f₂`:
        `D(f₁ + f₂) = (D(f₁) + D(f₂)) + 2 · D_cross(f₁, f₂)`. -/
theorem diagSum_add (f₁ f₂ : Nat → R) :
    diagSum (N := N) (addWeight f₁ f₂) =
      StarDomain.add
        (StarDomain.add (diagSum (N := N) f₁) (diagSum (N := N) f₂))
        (StarDomain.mul (StarDomain.natCast 2) (diagBilinear (N := N) f₁ f₂)) := by
  unfold diagSum diagBilinear addWeight
  rw [← StarDomain.listSum_map_mul_left, ← StarDomain.listSum_map_add, ← StarDomain.listSum_map_add]
  apply StarDomain.listSum_map_congr
  intro a _
  cases (0 < a && Nat.gcd a N == 1)
  · simp [StarDomain.mul_zero, StarDomain.zero_add]
  · simp only [↓reduceIte]
    exact StarDomain.mul_add_self (f₁ a) (f₂ a)

/-- Disjointness lemma: if `f₁(a) · f₂(a) = 0` for all `0 < a < N`, then `D_cross(f₁, f₂) = 0`. -/
theorem diagBilinear_eq_zero_of_disjoint {f₁ f₂ : Nat → R}
    (hdisj : ∀ a, 0 < a → a < N → StarDomain.mul (f₁ a) (f₂ a) = StarDomain.zero) :
    diagBilinear (N := N) f₁ f₂ = StarDomain.zero := by
  unfold diagBilinear
  rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
    intro a ha
    have ha_lt : a < N := List.mem_range.mp ha
    by_cases hcond : (0 < a && Nat.gcd a N == 1) = true
    · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
      simp [hcond.1, hcond.2, hdisj a hcond.1 ha_lt]
    · have hf : (0 < a && Nat.gcd a N == 1) = false := by
        cases hc : (0 < a && Nat.gcd a N == 1)
        · rfl
        · exact False.elim (hcond hc)
      simp [hf])]
  exact StarDomain.listSum_map_zero _

theorem diagSum_add_of_disjoint {f₁ f₂ : Nat → R}
    (hdisj : ∀ a, 0 < a → a < N → StarDomain.mul (f₁ a) (f₂ a) = StarDomain.zero) :
    diagSum (N := N) (addWeight f₁ f₂) =
      StarDomain.add (diagSum (N := N) f₁) (diagSum (N := N) f₂) := by
  rw [diagSum_add, diagBilinear_eq_zero_of_disjoint hdisj, StarDomain.mul_zero, StarDomain.add_zero]

/-! ### 3. Exact Short-Short Annihilation Theorem (Track A Phenomenon) -/

/-- Zero Goldbach pairs in the short-short range: if `f_short` vanishes whenever `2a ≥ N`
    (in particular whenever `a ≥ N/2`), then `G(f_short) = 0` identically. -/
theorem goldbachWeightedCoprime_eq_zero_of_short {f_short : Nat → R}
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = StarDomain.zero) :
    goldbachWeightedCoprime (N := N) f_short = StarDomain.zero := by
  unfold goldbachWeightedCoprime
  rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
    intro a ha
    have ha_lt : a < N := List.mem_range.mp ha
    by_cases hcond : (0 < a && Nat.gcd a N == 1) = true
    · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
      simp only [hcond.1, hcond.2, decide_true, beq_self_eq_true, Bool.and_self, ↓reduceIte]
      by_cases hge : 2 * a ≥ N
      · rw [hshort a hcond.1 ha_lt hge, StarDomain.zero_mul]
      · have hna_pos : 0 < N - a := by omega
        have hna_lt : N - a < N := by omega
        have hna_ge : 2 * (N - a) ≥ N := by omega
        rw [hshort (N - a) hna_pos hna_lt hna_ge, StarDomain.mul_zero]
    · have hf : (0 < a && Nat.gcd a N == 1) = false := by
        cases hc : (0 < a && Nat.gcd a N == 1)
        · rfl
        · exact False.elim (hcond hc)
      simp [hf])]
  exact StarDomain.listSum_map_zero _

/-- **Exact Short-Short Annihilation Theorem**:
    Whenever `f_short` is supported on `2a < N` (so no two support elements sum to `N`),
    exact odd-character orthogonality annihilates 100% of the short-short variance identically:
        `2 · M_odd(f_short) = φ(N) · D(f_short)`. -/
theorem short_short_annihilation (f_short : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast 2) (sys.oddCharMoment f_short) =
      StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) f_short) := by
  rw [← sys.card_chars_eq_totient, sys.odd_char_goldbach_extraction f_short,
    goldbachWeightedCoprime_eq_zero_of_short hshort, StarDomain.sub_zero]

/-- Strict `< N / 2` support form of the Exact Short-Short Annihilation Theorem:
    if `f_short` is supported on `1 ≤ a < N / 2`, then `2 · M_odd(f_short) = φ(N) · D(f_short)`. -/
theorem short_short_annihilation_half (f_short : Nat → R)
    (hshort : ∀ a, N / 2 ≤ a → a < N → f_short a = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast 2) (sys.oddCharMoment f_short) =
      StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) f_short) :=
  sys.short_short_annihilation f_short (fun a _ haN h2a => hshort a (by omega) haN)

/-! ### 4. Exact Reduced Goldbach Formula after Short-Short Cancellation -/

/-- **Exact Reduced Goldbach Formula after Short-Short Cancellation** (general split `f = f_short + f_long`):
    When `f_short` is supported on `2a < N`, the diagonal term `φ(N) · D(f_short)` and
    odd-character moment `2 · M_odd(f_short)` cancel identically, yielding:
        `φ(N) · G(f_short + f_long) = φ(N) · (D(f_long) + 2 · D_cross(f_short, f_long))`
                                    `- 2 · (M_odd(f_long) + Cross_odd(f_short, f_long))`. -/
theorem reduced_goldbach_formula_of_short_split (f_short f_long : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast (totient N))
      (goldbachWeightedCoprime (N := N) (addWeight f_short f_long)) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast (totient N))
        (StarDomain.add (diagSum (N := N) f_long)
          (StarDomain.mul (StarDomain.natCast 2) (diagBilinear (N := N) f_short f_long))))
      (StarDomain.mul (StarDomain.natCast 2)
        (StarDomain.add (sys.oddCharMoment f_long) (sys.oddCharCross f_short f_long))) := by
  rw [sys.odd_char_goldbach_formula (addWeight f_short f_long)]
  rw [diagSum_add, StarDomain.add_assoc,
    StarDomain.left_distrib (StarDomain.natCast (totient N)) (diagSum (N := N) f_short)]
  rw [sys.oddCharMoment_add, StarDomain.add_assoc,
    StarDomain.left_distrib (StarDomain.natCast 2) (sys.oddCharMoment f_short)]
  rw [sys.short_short_annihilation f_short hshort]
  exact StarDomain.add_sub_add_cancel_left _ _ _

/-- Disjoint-support corollary: when `f_short` and `f_long` have disjoint supports (`D_cross = 0`),
        `φ(N) · G(f_short + f_long) = φ(N) · D(f_long) - 2 · (M_odd(f_long) + Cross_odd(f_short, f_long))`. -/
theorem reduced_goldbach_formula_of_disjoint_short_split (f_short f_long : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = StarDomain.zero)
    (hdisj : ∀ a, 0 < a → a < N → StarDomain.mul (f_short a) (f_long a) = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast (totient N))
      (goldbachWeightedCoprime (N := N) (addWeight f_short f_long)) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) f_long))
      (StarDomain.mul (StarDomain.natCast 2)
        (StarDomain.add (sys.oddCharMoment f_long) (sys.oddCharCross f_short f_long))) := by
  rw [sys.reduced_goldbach_formula_of_short_split f_short f_long hshort,
    diagBilinear_eq_zero_of_disjoint hdisj, StarDomain.mul_zero, StarDomain.add_zero]

/-- Canonical short midpoint cutoff `f_short(a) = f(a) · 1_{2a < N}`. -/
def shortCut (N : Nat) (f : Nat → R) (a : Nat) : R :=
  if 2 * a < N then f a else StarDomain.zero

/-- Canonical long midpoint cutoff `f_long(a) = f(a) · 1_{2a ≥ N}`. -/
def longCut (N : Nat) (f : Nat → R) (a : Nat) : R :=
  if 2 * a < N then StarDomain.zero else f a

theorem addWeight_shortCut_longCut (N : Nat) (f : Nat → R) :
    addWeight (shortCut N f) (longCut N f) = f := by
  funext a
  unfold addWeight shortCut longCut
  by_cases h : 2 * a < N
  · simp [h, StarDomain.add_zero]
  · simp [h, StarDomain.zero_add]

/-- **Canonical Midpoint Cutoff Goldbach Formula**:
    For ANY weight `f : Nat → R`, splitting at `N/2` automatically annihilates `M_odd(shortCut)`:
        `φ(N) · G(f) = φ(N) · D(longCut N f) - 2 · (M_odd(longCut N f) + Cross_odd(shortCut N f, longCut N f))`. -/
theorem canonical_cutoff_goldbach_formula (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) (longCut N f)))
      (StarDomain.mul (StarDomain.natCast 2)
        (StarDomain.add
          (sys.oddCharMoment (longCut N f))
          (sys.oddCharCross (shortCut N f) (longCut N f)))) := by
  have h := sys.reduced_goldbach_formula_of_disjoint_short_split (shortCut N f) (longCut N f)
    (fun a _ _ hge => by
      unfold shortCut
      have hnot : ¬ (2 * a < N) := by omega
      simp [hnot])
    (fun a _ _ => by
      unfold shortCut longCut
      by_cases hlt : 2 * a < N
      · simp [hlt, StarDomain.mul_zero]
      · simp [hlt, StarDomain.zero_mul])
  rw [addWeight_shortCut_longCut] at h
  exact h

/-! ### 5. Exact 3-Way Vaughan Algebraic Decomposition (`f = f₀ + f_I + f_II`) -/

/-- Exact 3-way linearity of `charSum`: `P_χ(f₀ + f_I + f_II) = P_χ(f₀) + (P_χ(f_I) + P_χ(f_II))`. -/
theorem charSum_vaughan_split (f₀ fI fII : Nat → R) (χ : DirichletChar N R) :
    charSum (N := N) (addWeight3 f₀ fI fII) χ =
      StarDomain.add (charSum (N := N) f₀ χ)
        (StarDomain.add (charSum (N := N) fI χ) (charSum (N := N) fII χ)) := by
  unfold addWeight3
  rw [charSum_add, charSum_add]

/-- Total non-initial odd-character moment in the 3-way Vaughan decomposition:
    `M_odd(f_I) + M_odd(f_II) + Cross_odd(f_I, f_II) + Cross_odd(f₀, f_I) + Cross_odd(f₀, f_II)`. -/
def vaughanReducedMoment (f₀ fI fII : Nat → R) : R :=
  StarDomain.add
    (StarDomain.add (sys.oddCharMoment fI) (sys.oddCharMoment fII))
    (StarDomain.add (sys.oddCharCross fI fII)
      (StarDomain.add (sys.oddCharCross f₀ fI) (sys.oddCharCross f₀ fII)))

/-- **Exact 3-Way Expansion of `M_odd(f₀ + f_I + f_II)`**:
    `M_odd(f₀ + f_I + f_II) = M_odd(f₀) + vaughanReducedMoment(f₀, f_I, f_II)`. -/
theorem oddCharMoment_vaughan_split (f₀ fI fII : Nat → R) :
    sys.oddCharMoment (addWeight3 f₀ fI fII) =
      StarDomain.add (sys.oddCharMoment f₀) (sys.vaughanReducedMoment f₀ fI fII) := by
  unfold addWeight3 vaughanReducedMoment
  rw [sys.oddCharMoment_add f₀ (addWeight fI fII),
    sys.oddCharMoment_add fI fII,
    sys.oddCharCross_add_right f₀ fI fII]
  rw [StarDomain.add_assoc, StarDomain.add_assoc]

/-- **Exact 3-Way Expansion of the Diagonal Sum `D(f₀ + f_I + f_II)`**:
    `D(f₀ + f_I + f_II) = D(f₀) + ((D(f_I) + D(f_II)) + 2 · (D_cross(f_I, f_II) + D_cross(f₀, f_I) + D_cross(f₀, f_II)))`. -/
theorem diagSum_vaughan_split (f₀ fI fII : Nat → R) :
    diagSum (N := N) (addWeight3 f₀ fI fII) =
      StarDomain.add (diagSum (N := N) f₀)
        (StarDomain.add
          (StarDomain.add (diagSum (N := N) fI) (diagSum (N := N) fII))
          (StarDomain.mul (StarDomain.natCast 2)
            (StarDomain.add (diagBilinear (N := N) fI fII)
              (StarDomain.add (diagBilinear (N := N) f₀ fI) (diagBilinear (N := N) f₀ fII))))) := by
  unfold addWeight3
  rw [diagSum_add f₀ (addWeight fI fII), diagSum_add fI fII, diagBilinear_add_right f₀ fI fII,
    StarDomain.add_assoc, StarDomain.add_assoc, ← StarDomain.left_distrib]

/-- **Exact 3-Way Vaughan Reduced Goldbach Formula (General)**:
    When the initial Vaughan piece `f₀` is supported on `2a < N` (e.g. `n ≤ U < N / 2`),
    `2 · M_odd(f₀) = φ(N) · D(f₀)` cancels identically, giving:
        `φ(N) · G(f₀ + f_I + f_II) = φ(N) · (D(f_I + f_II) + 2 · (D_cross(f₀, f_I) + D_cross(f₀, f_II)))`
                                   `- 2 · vaughanReducedMoment(f₀, f_I, f_II)`. -/
theorem vaughan_reduced_goldbach_formula (f₀ fI fII : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f₀ a = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast (totient N))
      (goldbachWeightedCoprime (N := N) (addWeight3 f₀ fI fII)) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast (totient N))
        (StarDomain.add
          (diagSum (N := N) (addWeight fI fII))
          (StarDomain.mul (StarDomain.natCast 2)
            (StarDomain.add (diagBilinear (N := N) f₀ fI) (diagBilinear (N := N) f₀ fII)))))
      (StarDomain.mul (StarDomain.natCast 2) (sys.vaughanReducedMoment f₀ fI fII)) := by
  have h := sys.reduced_goldbach_formula_of_short_split f₀ (addWeight fI fII) hshort
  rw [diagBilinear_add_right, sys.oddCharMoment_add fI fII, sys.oddCharCross_add_right f₀ fI fII] at h
  rw [StarDomain.add_assoc] at h
  exact h

/-- **Exact 3-Way Vaughan Reduced Goldbach Formula (Disjoint Initial Segment)**:
    In standard Vaughan's identity (`f₀` supported on `n ≤ U < N / 2`, while Type I `f_I` and
    Type II `f_II` are supported on `n > U`), `D_cross(f₀, f_I) = D_cross(f₀, f_II) = 0`, leaving:
        `φ(N) · G(f₀ + f_I + f_II) = φ(N) · D(f_I + f_II) - 2 · vaughanReducedMoment(f₀, f_I, f_II)`. -/
theorem vaughan_reduced_goldbach_formula_disjoint (f₀ fI fII : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f₀ a = StarDomain.zero)
    (hdisjI : ∀ a, 0 < a → a < N → StarDomain.mul (f₀ a) (fI a) = StarDomain.zero)
    (hdisjII : ∀ a, 0 < a → a < N → StarDomain.mul (f₀ a) (fII a) = StarDomain.zero) :
    StarDomain.mul (StarDomain.natCast (totient N))
      (goldbachWeightedCoprime (N := N) (addWeight3 f₀ fI fII)) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) (addWeight fI fII)))
      (StarDomain.mul (StarDomain.natCast 2) (sys.vaughanReducedMoment f₀ fI fII)) := by
  rw [sys.vaughan_reduced_goldbach_formula f₀ fI fII hshort,
    diagBilinear_eq_zero_of_disjoint hdisjI,
    diagBilinear_eq_zero_of_disjoint hdisjII,
    StarDomain.zero_add, StarDomain.mul_zero, StarDomain.add_zero]

end CompleteCharacterSystem

/-! ### 6. Conditional `StrongGoldbach` Bridges Wired to `goldbach_lt_kernel` (`N₀ = 100,001`) -/

private theorem starDomainInt_natCast_v (k : Nat) :
    StarDomain.natCast (R := Int) k = (k : Int) := by
  induction k with
  | zero => rfl
  | succ j ih =>
    change StarDomain.natCast (R := Int) j + 1 = ((j + 1 : Nat) : Int)
    rw [ih]
    omega

/-- **Single-Integer Short–Long Reduced Extraction** (`Int`):
    For ANY `f = f_short + f_long` with `f_short` supported on `2a < N`, if
    `goldbachNonPrimeCoprime N (f_short + f_long) ≤ PrimePow` and
        `2 · (M_odd(f_long) + Cross_odd(f_short, f_long)) + φ(N) · PrimePow <`
        `φ(N) · (D(f_long) + 2 · D_cross(f_short, f_long))`,
    then `IsGoldbach N` holds! -/
theorem isGoldbach_of_shortLong_split_bound {N : Nat}
    (sys : CompleteCharacterSystem N Int)
    (f_short f_long : Nat → Int) (PrimePow : Int)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = 0)
    (hpp : goldbachNonPrimeCoprime N (CompleteCharacterSystem.addWeight f_short f_long) ≤ PrimePow)
    (hdom : 2 * (sys.oddCharMoment f_long + sys.oddCharCross f_short f_long) +
              (totient N : Int) * PrimePow <
            (totient N : Int) *
              (CompleteCharacterSystem.diagSum (N := N) f_long +
                2 * CompleteCharacterSystem.diagBilinear (N := N) f_short f_long)) :
    IsGoldbach N := by
  have hform := sys.reduced_goldbach_formula_of_short_split f_short f_long hshort
  change StarDomain.natCast (R := Int) (totient N) *
      CompleteCharacterSystem.goldbachWeightedCoprime (N := N)
        (CompleteCharacterSystem.addWeight f_short f_long) =
    StarDomain.natCast (R := Int) (totient N) *
      (CompleteCharacterSystem.diagSum (N := N) f_long +
        StarDomain.natCast (R := Int) 2 *
          CompleteCharacterSystem.diagBilinear (N := N) f_short f_long) +
      -(StarDomain.natCast (R := Int) 2 *
        (sys.oddCharMoment f_long + sys.oddCharCross f_short f_long)) at hform
  rw [starDomainInt_natCast_v, starDomainInt_natCast_v, goldbachWeightedCoprime_eq_add] at hform
  have hphi_pos : (0 : Int) < (totient N : Int) := by
    have hN2 : N ≥ 2 := by have := sys.hN; omega
    have := totient_pos hN2
    omega
  have hprime_pos : 0 < goldbachPrimeCoprime N (CompleteCharacterSystem.addWeight f_short f_long) :=
    ordered_pos_of_oneSided_deficit (R := Int) hphi_pos hform hpp (by
      change 2 * (sys.oddCharMoment f_long + sys.oddCharCross f_short f_long) <
        (totient N : Int) *
          (CompleteCharacterSystem.diagSum (N := N) f_long +
            2 * CompleteCharacterSystem.diagBilinear (N := N) f_short f_long) +
          -((totient N : Int) * PrimePow)
      omega)
  exact isGoldbach_of_goldbachPrimeCoprime_pos hprime_pos

/-- **Single-Integer 3-Way Vaughan Reduced Extraction** (`Int`):
    For ANY Vaughan decomposition `f = f₀ + f_I + f_II` with `f₀` supported on `2a < N`
    (so `M_odd(f₀)` cancels `D(f₀)` identically!), if
    `goldbachNonPrimeCoprime N (f₀ + f_I + f_II) ≤ PrimePow` and
        `2 · vaughanReducedMoment(f₀, f_I, f_II) + φ(N) · PrimePow <`
        `φ(N) · (D(f_I + f_II) + 2 · (D_cross(f₀, f_I) + D_cross(f₀, f_II)))`,
    then `IsGoldbach N` holds! -/
theorem isGoldbach_of_vaughan_split_bound {N : Nat}
    (sys : CompleteCharacterSystem N Int)
    (f₀ fI fII : Nat → Int) (PrimePow : Int)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f₀ a = 0)
    (hpp : goldbachNonPrimeCoprime N (CompleteCharacterSystem.addWeight3 f₀ fI fII) ≤ PrimePow)
    (hdom : 2 * sys.vaughanReducedMoment f₀ fI fII + (totient N : Int) * PrimePow <
            (totient N : Int) *
              (CompleteCharacterSystem.diagSum (N := N) (CompleteCharacterSystem.addWeight fI fII) +
                2 * (CompleteCharacterSystem.diagBilinear (N := N) f₀ fI +
                     CompleteCharacterSystem.diagBilinear (N := N) f₀ fII))) :
    IsGoldbach N := by
  have hform := sys.vaughan_reduced_goldbach_formula f₀ fI fII hshort
  change StarDomain.natCast (R := Int) (totient N) *
      CompleteCharacterSystem.goldbachWeightedCoprime (N := N)
        (CompleteCharacterSystem.addWeight3 f₀ fI fII) =
    StarDomain.natCast (R := Int) (totient N) *
      (CompleteCharacterSystem.diagSum (N := N) (CompleteCharacterSystem.addWeight fI fII) +
        StarDomain.natCast (R := Int) 2 *
          (CompleteCharacterSystem.diagBilinear (N := N) f₀ fI +
           CompleteCharacterSystem.diagBilinear (N := N) f₀ fII)) +
      -(StarDomain.natCast (R := Int) 2 * sys.vaughanReducedMoment f₀ fI fII) at hform
  rw [starDomainInt_natCast_v, starDomainInt_natCast_v, goldbachWeightedCoprime_eq_add] at hform
  have hphi_pos : (0 : Int) < (totient N : Int) := by
    have hN2 : N ≥ 2 := by have := sys.hN; omega
    have := totient_pos hN2
    omega
  have hprime_pos : 0 < goldbachPrimeCoprime N (CompleteCharacterSystem.addWeight3 f₀ fI fII) :=
    ordered_pos_of_oneSided_deficit (R := Int) hphi_pos hform hpp (by
      change 2 * sys.vaughanReducedMoment f₀ fI fII <
        (totient N : Int) *
          (CompleteCharacterSystem.diagSum (N := N) (CompleteCharacterSystem.addWeight fI fII) +
            2 * (CompleteCharacterSystem.diagBilinear (N := N) f₀ fI +
                 CompleteCharacterSystem.diagBilinear (N := N) f₀ fII)) +
          -((totient N : Int) * PrimePow)
      omega)
  exact isGoldbach_of_goldbachPrimeCoprime_pos hprime_pos

/-- **Pure-Kernel Pre-Wired Short–Long Cutoff Bridge (`N₀ = 100,001`)**:
    Wires the reduced short–long cancellation formula directly to `goldbach_lt_kernel`. -/
theorem strongGoldbach_of_shortLong_split_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f_short f_long : Nat → Int) (PrimePow : Int),
        (∀ a, 0 < a → a < N → 2 * a ≥ N → f_short a = 0) ∧
        goldbachNonPrimeCoprime N (CompleteCharacterSystem.addWeight f_short f_long) ≤ PrimePow ∧
        2 * (sys.oddCharMoment f_long + sys.oddCharCross f_short f_long) +
          (totient N : Int) * PrimePow <
        (totient N : Int) *
          (CompleteCharacterSystem.diagSum (N := N) f_long +
            2 * CompleteCharacterSystem.diagBilinear (N := N) f_short f_long)) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < B_kernel + 1
  · exact goldbach_lt_kernel N hN4 hlt heven
  · rcases htail N (by omega) heven with ⟨sys, f_short, f_long, PrimePow, hshort, hpp, hdom⟩
    exact isGoldbach_of_shortLong_split_bound sys f_short f_long PrimePow hshort hpp hdom

/-- **Pure-Kernel Pre-Wired 3-Way Vaughan Operator Split Master Theorem (`N₀ = 100,001`)**:
    Wires the exact 3-way Vaughan decomposition (`f = f₀ + f_I + f_II` with automatic
    short-segment cancellation `2 · M_odd(f₀) = φ(N) · D(f₀)`) directly to our 100%
    pure-kernel bounded verification `goldbach_lt_kernel` (ZERO `native_decide`). -/
theorem strongGoldbach_of_vaughan_split_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f₀ fI fII : Nat → Int) (PrimePow : Int),
        (∀ a, 0 < a → a < N → 2 * a ≥ N → f₀ a = 0) ∧
        goldbachNonPrimeCoprime N (CompleteCharacterSystem.addWeight3 f₀ fI fII) ≤ PrimePow ∧
        2 * sys.vaughanReducedMoment f₀ fI fII + (totient N : Int) * PrimePow <
        (totient N : Int) *
          (CompleteCharacterSystem.diagSum (N := N) (CompleteCharacterSystem.addWeight fI fII) +
            2 * (CompleteCharacterSystem.diagBilinear (N := N) f₀ fI +
                 CompleteCharacterSystem.diagBilinear (N := N) f₀ fII))) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < B_kernel + 1
  · exact goldbach_lt_kernel N hN4 hlt heven
  · rcases htail N (by omega) heven with ⟨sys, f₀, fI, fII, PrimePow, hshort, hpp, hdom⟩
    exact isGoldbach_of_vaughan_split_bound sys f₀ fI fII PrimePow hshort hpp hdom

/-- Ternary (Weak) Goldbach corollary from the kernel-certified Candidate Law 2 bridge. -/
theorem weakGoldbach_of_vaughan_split_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f₀ fI fII : Nat → Int) (PrimePow : Int),
        (∀ a, 0 < a → a < N → 2 * a ≥ N → f₀ a = 0) ∧
        goldbachNonPrimeCoprime N (CompleteCharacterSystem.addWeight3 f₀ fI fII) ≤ PrimePow ∧
        2 * sys.vaughanReducedMoment f₀ fI fII + (totient N : Int) * PrimePow <
        (totient N : Int) *
          (CompleteCharacterSystem.diagSum (N := N) (CompleteCharacterSystem.addWeight fI fII) +
            2 * (CompleteCharacterSystem.diagBilinear (N := N) f₀ fI +
                 CompleteCharacterSystem.diagBilinear (N := N) f₀ fII))) :
    WeakGoldbach :=
  strong_implies_weak (strongGoldbach_of_vaughan_split_from_100k_kernel htail)

/-! ### 7. Concrete Kernel-Verified Instances of Short–Short Annihilation (`N = 8, 12`) -/

/-- Concrete Candidate Law 2 check at `N = 8` (`sys8`, `f = 1_prime`):
    - `f_short = shortCut 8 f` supported on `{3}`: `D(f_short) = 1`, `M_odd(f_short) = 2`,
      verifying `2 · M_odd(f_short) = 4 = φ(8) · D(f_short)` (100% annihilation!).
    - `f_long = longCut 8 f` supported on `{5, 7}`: `D(f_long) = 2`, `M_odd(f_long) = 4`,
      `Cross_odd(f_short, f_long) = -4`, so `M_odd(f_long) + Cross_odd = 0`,
      yielding `φ(8) · G(8) = 4 · 2 - 0 = 8` and `IsGoldbach 8`! -/
theorem short_short_annihilation_8_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    let fs := CompleteCharacterSystem.shortCut (R := Int) 8 f
    let fl := CompleteCharacterSystem.longCut (R := Int) 8 f
    CompleteCharacterSystem.diagSum (N := 8) fs = 1 ∧
    sys8.oddCharMoment fs = 2 ∧
    2 * sys8.oddCharMoment fs = (totient 8 : Int) * CompleteCharacterSystem.diagSum (N := 8) fs ∧
    CompleteCharacterSystem.diagSum (N := 8) fl = 2 ∧
    sys8.oddCharMoment fl = 4 ∧
    sys8.oddCharCross fs fl = -4 ∧
    IsGoldbach 8 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  let fs := CompleteCharacterSystem.shortCut (R := Int) 8 f
  let fl := CompleteCharacterSystem.longCut (R := Int) 8 f
  have hds : CompleteCharacterSystem.diagSum (N := 8) fs = 1 := by decide
  have hms : sys8.oddCharMoment fs = 2 := by decide
  have hann : 2 * sys8.oddCharMoment fs =
      (totient 8 : Int) * CompleteCharacterSystem.diagSum (N := 8) fs := by decide
  have hdl : CompleteCharacterSystem.diagSum (N := 8) fl = 2 := by decide
  have hml : sys8.oddCharMoment fl = 4 := by decide
  have hcr : sys8.oddCharCross fs fl = -4 := by decide
  have hdc : CompleteCharacterSystem.diagBilinear (N := 8) fs fl = 0 := by decide
  have hpp : goldbachNonPrimeCoprime 8 (CompleteCharacterSystem.addWeight fs fl) ≤ 0 := by decide
  have hshort : ∀ a, 0 < a → a < 8 → 2 * a ≥ 8 → fs a = 0 := by
    intro a _ _ hge
    dsimp only [fs, CompleteCharacterSystem.shortCut]
    have hnot : ¬ (2 * a < 8) := by omega
    simp [hnot]; rfl
  have hgb : IsGoldbach 8 :=
    isGoldbach_of_shortLong_split_bound sys8 fs fl 0 hshort hpp (by
      rw [hml, hcr, hdl, hdc]; decide)
  exact ⟨hds, hms, hann, hdl, hml, hcr, hgb⟩

/-- Concrete Candidate Law 2 check at `N = 12` (`sys12`, `f = 1_prime`):
    - `f_short = shortCut 12 f` supported on `{5}`: `D(f_short) = 1`, `M_odd(f_short) = 2`,
      verifying `2 · M_odd(f_short) = 4 = φ(12) · D(f_short)` (100% annihilation!).
    - `f_long = longCut 12 f` supported on `{7, 11}`: `D(f_long) = 2`, `M_odd(f_long) = 4`,
      `Cross_odd(f_short, f_long) = -4`, yielding `φ(12) · G(12) = 8` and `IsGoldbach 12`! -/
theorem short_short_annihilation_12_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    let fs := CompleteCharacterSystem.shortCut (R := Int) 12 f
    let fl := CompleteCharacterSystem.longCut (R := Int) 12 f
    CompleteCharacterSystem.diagSum (N := 12) fs = 1 ∧
    sys12.oddCharMoment fs = 2 ∧
    2 * sys12.oddCharMoment fs = (totient 12 : Int) * CompleteCharacterSystem.diagSum (N := 12) fs ∧
    CompleteCharacterSystem.diagSum (N := 12) fl = 2 ∧
    sys12.oddCharMoment fl = 4 ∧
    sys12.oddCharCross fs fl = -4 ∧
    IsGoldbach 12 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  let fs := CompleteCharacterSystem.shortCut (R := Int) 12 f
  let fl := CompleteCharacterSystem.longCut (R := Int) 12 f
  have hds : CompleteCharacterSystem.diagSum (N := 12) fs = 1 := by decide
  have hms : sys12.oddCharMoment fs = 2 := by decide
  have hann : 2 * sys12.oddCharMoment fs =
      (totient 12 : Int) * CompleteCharacterSystem.diagSum (N := 12) fs := by decide
  have hdl : CompleteCharacterSystem.diagSum (N := 12) fl = 2 := by decide
  have hml : sys12.oddCharMoment fl = 4 := by decide
  have hcr : sys12.oddCharCross fs fl = -4 := by decide
  have hdc : CompleteCharacterSystem.diagBilinear (N := 12) fs fl = 0 := by decide
  have hpp : goldbachNonPrimeCoprime 12 (CompleteCharacterSystem.addWeight fs fl) ≤ 0 := by decide
  have hshort : ∀ a, 0 < a → a < 12 → 2 * a ≥ 12 → fs a = 0 := by
    intro a _ _ hge
    dsimp only [fs, CompleteCharacterSystem.shortCut]
    have hnot : ¬ (2 * a < 12) := by omega
    simp [hnot]; rfl
  have hgb : IsGoldbach 12 :=
    isGoldbach_of_shortLong_split_bound sys12 fs fl 0 hshort hpp (by
      rw [hml, hcr, hdl, hdc]; decide)
  exact ⟨hds, hms, hann, hdl, hml, hcr, hgb⟩

/-- Concrete 3-way Vaughan split check at `N = 12` (`sys12`):
    Split coprime primes `{5, 7, 11}` into `f₀ = 1_{5}` (initial segment `< 6`),
    `f_I = 1_{7}` (Type I), and `f_II = 1_{11}` (Type II).
    Then `2 · M_odd(f₀) = 4 = φ(12) · D(f₀)` cancels identically,
    `vaughanReducedMoment f₀ f_I f_II = 0`, `D(f_I + f_II) = 2`,
    and `isGoldbach_of_vaughan_split_bound` directly certifies `IsGoldbach 12`! -/
theorem vaughan_split_12_concrete :
    let f₀ : Nat → Int := fun a => if a == 5 then 1 else 0
    let fI : Nat → Int := fun a => if a == 7 then 1 else 0
    let fII : Nat → Int := fun a => if a == 11 then 1 else 0
    2 * sys12.oddCharMoment f₀ = (totient 12 : Int) * CompleteCharacterSystem.diagSum (N := 12) f₀ ∧
    sys12.vaughanReducedMoment f₀ fI fII = 0 ∧
    CompleteCharacterSystem.diagSum (N := 12) (CompleteCharacterSystem.addWeight fI fII) = 2 ∧
    IsGoldbach 12 := by
  let f₀ : Nat → Int := fun a => if a == 5 then 1 else 0
  let fI : Nat → Int := fun a => if a == 7 then 1 else 0
  let fII : Nat → Int := fun a => if a == 11 then 1 else 0
  have hann : 2 * sys12.oddCharMoment f₀ =
      (totient 12 : Int) * CompleteCharacterSystem.diagSum (N := 12) f₀ := by decide
  have hvrm : sys12.vaughanReducedMoment f₀ fI fII = 0 := by decide
  have hd : CompleteCharacterSystem.diagSum (N := 12) (CompleteCharacterSystem.addWeight fI fII) = 2 := by
    decide
  have hdb1 : CompleteCharacterSystem.diagBilinear (N := 12) f₀ fI = 0 := by decide
  have hdb2 : CompleteCharacterSystem.diagBilinear (N := 12) f₀ fII = 0 := by decide
  have hpp : goldbachNonPrimeCoprime 12 (CompleteCharacterSystem.addWeight3 f₀ fI fII) ≤ 0 := by decide
  have hshort : ∀ a, 0 < a → a < 12 → 2 * a ≥ 12 → f₀ a = 0 := by
    intro a _ _ hge
    dsimp only [f₀]
    have hne : (a == 5) = false := beq_false_of_ne (by omega)
    simp [hne]
  have hgb : IsGoldbach 12 :=
    isGoldbach_of_vaughan_split_bound sys12 f₀ fI fII 0 hshort hpp (by
      rw [hvrm, hd, hdb1, hdb2]; decide)
  exact ⟨hann, hvrm, hd, hgb⟩

end GoldbachResearch
