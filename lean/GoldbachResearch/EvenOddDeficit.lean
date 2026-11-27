/-
  GoldbachResearch/EvenOddDeficit.lean
  Candidate Law 1: Exact Diagonal-Cancellation Even–Odd Identity,
  Principal-Character Extraction, and One-Sided Even–Odd Parity Deficit Bridge.

  Main results proved with ZERO `sorry`, ZERO custom axioms, and ZERO `native_decide`:
    1. Exact Even-Character Moment Identity over any `StarDomain R`:
           `2 · M_even(f) = φ(N) · (D(f) + G(f))`.
    2. Exact Diagonal-Cancellation Even–Odd Identity (showing `D(f)` cancels identically):
           `2 · (φ(N) · G(f)) = 2 · M_even(f) - 2 · M_odd(f)`,
       and cancelling the factor `2 ≠ 0` in any `StarDomain R`:
           `φ(N) · G(f) = M_even(f) - M_odd(f)`.
    3. Principal-Character Extraction separating `χ₀` from `X_N⁺ \ {χ₀}`:
           `φ(N) · G(f) = |P_{χ₀}|² - (M_odd(f) - M_even^{≠χ₀}(f))`
       where `|P_{χ₀}|² = (∑_{0 < a < N, (a,N)=1} f(a))²`, proved both computably
       over any `[StarDomain R] [DecidableEq R]` and generally over any `[StarDomain R]`.
    4. One-Sided Even–Odd Parity Deficit Master Theorem wired directly to the
       100% pure-kernel bounded verification `goldbach_lt_kernel` (`N₀ = 100,001`).
    5. Concrete kernel-verified instances at `N = 8` (`sys8`) and `N = 12` (`sys12`).
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.CharacterFilter
import GoldbachResearch.BoundedVerification
import GoldbachResearch.ConditionalBridge

namespace GoldbachResearch

/-! ### 1. Algebraic Cancellation & List-Splitting Helpers in `StarDomain` -/

namespace StarDomain

variable {R : Type} [StarDomain R]

/-- Factor-of-2 cancellation in any `StarDomain R` (characteristic `0`, integral domain). -/
theorem mul_left_cancel_two {a b : R}
    (h : mul (natCast 2) a = mul (natCast 2) b) : a = b := by
  have h0 : mul (natCast (R := R) 2) (sub a b) = zero := by
    rw [mul_sub, h, sub_self]
  rcases mul_eq_zero h0 with h2 | hab
  · exact False.elim (two_ne_zero h2)
  · exact sub_eq_zero_iff.mp hab

/-- Exact diagonal-cancellation algebra: `(a + b) - (a - b) = 2 · b`. -/
theorem add_sub_sub_eq_two_mul (a b : R) :
    sub (add a b) (sub a b) = mul (natCast 2) b := by
  unfold sub
  rw [neg_add, neg_neg, mul_two]
  rw [add_assoc, ← add_assoc b (neg a) b, add_comm b (neg a),
    add_assoc (neg a) b b, ← add_assoc, add_neg_cancel, zero_add]

/-- Rearrangement for principal-character extraction: `(a + b) - c = a - (c - b)`. -/
theorem add_sub_eq_sub_sub (a b c : R) :
    sub (add a b) c = sub a (sub c b) := by
  unfold sub
  rw [neg_add, neg_neg, add_comm (neg c) b, ← add_assoc]

/-- Partitioning a list sum by a boolean predicate `p`. -/
theorem listSum_partition {α : Type} (p : α → Bool) (l : List α) (g : α → R) :
    listSum (l.map g) =
      add (listSum ((l.filter p).map g)) (listSum ((l.filter (fun x => !p x)).map g)) := by
  rw [listSum_filter_eq_sum_ite, listSum_filter_eq_sum_ite, ← listSum_map_add]
  apply listSum_map_congr
  intro x _
  cases p x <;> simp [zero_add, add_zero]

/-- Extracting a single distinguished element `a ∈ l` from a duplicate-free list sum
    using any boolean predicate `p` isolating `a` on `l`. -/
theorem listSum_extract_elem {α : Type} {l : List α} {a : α} (p : α → Bool) (g : α → R)
    (hnodup : l.Nodup) (hmem : a ∈ l) (hspec : ∀ x ∈ l, p x = true ↔ x = a) :
    listSum (l.map g) = add (g a) (listSum ((l.filter (fun x => !p x)).map g)) := by
  rw [listSum_partition p l g]
  congr 1
  rw [listSum_filter_eq_sum_ite]
  rw [listSum_single_of_nodup (a := a) hnodup hmem (by
    intro x hx hne
    have hf : p x = false := by
      cases hp : p x
      · rfl
      · exact False.elim (hne ((hspec x hx).mp hp))
    simp [hf])]
  have hpa : p a = true := (hspec a hmem).mpr rfl
  simp [hpa]

end StarDomain

/-! ### 2. Exact Even-Character Moment & Diagonal-Cancellation Identities -/

namespace CompleteCharacterSystem

variable {N : Nat} {R : Type} [StarDomain R] (sys : CompleteCharacterSystem N R)

/-- Even-character second moment `M_even(f) = ∑_{χ ∈ X_N⁺} P_χ(f) · P̄_χ(f)`
    (summing over all even characters including the principal character `χ₀`). -/
def evenCharMoment (f : Nat → R) : R :=
  StarDomain.listSum (sys.evenChars.map (fun χ =>
    StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ)))

/-- **Exact Even-Character Goldbach Extraction Identity**:
    For ANY weight `f : Nat → R`,
        `2 · M_even(f) = |X_N| · (D(f) + G(f))`. -/
theorem even_char_goldbach_extraction (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast 2) (sys.evenCharMoment f) =
      StarDomain.mul (StarDomain.natCast sys.chars.length)
        (StarDomain.add (diagSum (N := N) f) (goldbachWeightedCoprime (N := N) f)) := by
  have hN := sys.hN
  have hN2 : N ≥ 2 := by omega
  have hexpand : ∀ χ : DirichletChar N R,
      StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ) =
      StarDomain.listSum ((List.range N).map (fun a =>
        StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < a && 0 < b then
            StarDomain.mul (StarDomain.mul (f a) (f b))
              (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))
          else StarDomain.zero)))) := by
    intro χ
    unfold charSum charSumConj
    rw [← StarDomain.listSum_map_mul_right]
    apply StarDomain.listSum_map_congr
    intro a _
    rw [← StarDomain.listSum_map_mul_left]
    apply StarDomain.listSum_map_congr
    intro b _
    by_cases ha : 0 < a
    · by_cases hb : 0 < b
      · simp only [ha, hb, decide_true, Bool.and_self, ↓reduceIte]
        rw [StarDomain.mul_assoc, ← StarDomain.mul_assoc (χ.eval a),
          StarDomain.mul_comm (χ.eval a) (f b), StarDomain.mul_assoc, ← StarDomain.mul_assoc]
      · simp [ha, hb, StarDomain.mul_zero]
    · simp [ha, StarDomain.zero_mul]
  unfold evenCharMoment
  rw [StarDomain.listSum_map_congr (fun χ _ => hexpand χ)]
  rw [StarDomain.listSum_swap]
  have hswap2 : StarDomain.listSum ((List.range N).map (fun a =>
      StarDomain.listSum (sys.evenChars.map (fun χ =>
        StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < a && 0 < b then
            StarDomain.mul (StarDomain.mul (f a) (f b))
              (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))
          else StarDomain.zero)))))) =
      StarDomain.listSum ((List.range N).map (fun a =>
        StarDomain.listSum ((List.range N).map (fun b =>
          StarDomain.listSum (sys.evenChars.map (fun χ =>
            if 0 < a && 0 < b then
              StarDomain.mul (StarDomain.mul (f a) (f b))
                (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))
            else StarDomain.zero)))))) := by
    apply StarDomain.listSum_map_congr
    intro a _
    exact StarDomain.listSum_swap sys.evenChars (List.range N) _
  rw [hswap2]
  rw [← StarDomain.listSum_map_mul_left]
  rw [StarDomain.listSum_map_congr (g := fun a =>
      StarDomain.listSum ((List.range N).map (fun b =>
        if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
          StarDomain.mul (StarDomain.mul (f a) (f b))
            (StarDomain.add
              (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
              (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero))
        else StarDomain.zero))) (by
    intro a _
    rw [← StarDomain.listSum_map_mul_left]
    apply StarDomain.listSum_map_congr
    intro b _
    by_cases hab : 0 < a && 0 < b
    · simp only [hab, ↓reduceIte, Bool.true_and]
      rw [StarDomain.listSum_map_mul_left,
        ← StarDomain.mul_assoc, StarDomain.mul_comm (StarDomain.natCast 2),
        StarDomain.mul_assoc, sys.even_char_orthogonality a b]
      by_cases hcop : Nat.gcd a N == 1 && Nat.gcd b N == 1
      · simp [hcop]
      · have hbf : (Nat.gcd a N == 1 && Nat.gcd b N == 1) = false := by
          cases h : (Nat.gcd a N == 1 && Nat.gcd b N == 1)
          · rfl
          · exact False.elim (hcop h)
        simp [hbf, StarDomain.mul_zero]
    · have hbf : (0 < a && 0 < b) = false := by
        cases h : (0 < a && 0 < b)
        · rfl
        · exact False.elim (hab h)
      simp only [hbf, Bool.false_eq_true, ↓reduceIte, Bool.false_and]
      rw [StarDomain.listSum_map_zero, StarDomain.mul_zero])]
  have hinner : ∀ a ∈ List.range N,
      StarDomain.listSum ((List.range N).map (fun b =>
        if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
          StarDomain.mul (StarDomain.mul (f a) (f b))
            (StarDomain.add
              (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
              (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero))
        else StarDomain.zero)) =
      StarDomain.mul (StarDomain.natCast sys.chars.length)
        (StarDomain.add
          (if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f a) else StarDomain.zero)
          (if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f (N - a)) else StarDomain.zero)) := by
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases ha_ok : 0 < a ∧ Nat.gcd a N = 1
    · rcases ha_ok with ⟨ha0, ha_cop⟩
      have hcond : (0 < a && Nat.gcd a N == 1) = true := by simp [ha0, ha_cop]
      simp only [hcond, ↓reduceIte]
      have hsplit : StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
            StarDomain.mul (StarDomain.mul (f a) (f b))
              (StarDomain.add
                (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
                (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero))
          else StarDomain.zero)) =
          StarDomain.add
            (StarDomain.listSum ((List.range N).map (fun b =>
              if 0 < b && Nat.gcd b N == 1 && a % N == b % N then
                StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
              else StarDomain.zero)))
            (StarDomain.listSum ((List.range N).map (fun b =>
              if 0 < b && Nat.gcd b N == 1 && (a + b) % N == 0 then
                StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
              else StarDomain.zero))) := by
        rw [← StarDomain.listSum_map_add]
        apply StarDomain.listSum_map_congr
        intro b _
        by_cases hb : 0 < b ∧ Nat.gcd b N = 1
        · rcases hb with ⟨hb0, hb_cop⟩
          simp only [ha0, hb0, ha_cop, hb_cop, decide_true, beq_self_eq_true, Bool.and_self,
            Bool.true_and, ↓reduceIte, StarDomain.left_distrib]
          congr 1
          · by_cases hm : a % N = b % N
            · simp [hm, StarDomain.mul_comm]
            · simp [beq_false_of_ne hm, StarDomain.mul_zero]
          · by_cases hs : (a + b) % N = 0
            · simp [hs, StarDomain.mul_comm]
            · simp [beq_false_of_ne hs, StarDomain.mul_zero]
        · have hbf : (0 < b && Nat.gcd b N == 1) = false := by
            cases h1 : decide (0 < b) <;> cases h2 : (Nat.gcd b N == 1) <;> simp_all
          simp [ha0, ha_cop, hbf, StarDomain.zero_add]
      rw [hsplit]
      have hdiag : StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < b && Nat.gcd b N == 1 && a % N == b % N then
            StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
          else StarDomain.zero)) =
          StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f a)) := by
        rw [StarDomain.listSum_single_of_nodup (a := a) List.nodup_range ha_mem (by
          intro b hb_mem hne
          have hb_lt : b < N := List.mem_range.mp hb_mem
          have hnm : a % N ≠ b % N := fun hm => hne ((range_eq_iff_mod_eq ha_lt hb_lt).mp hm).symm
          simp [beq_false_of_ne hnm])]
        simp [ha0, ha_cop]
      have hna_mem : N - a ∈ List.range N := List.mem_range.mpr (by omega)
      have hna_pos : 0 < N - a := by omega
      have hna_cop : Nat.gcd (N - a) N = 1 := (coprime_sub_self hN2 (by omega)).mpr ha_cop
      have hanti : StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < b && Nat.gcd b N == 1 && (a + b) % N == 0 then
            StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
          else StarDomain.zero)) =
          StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f (N - a))) := by
        rw [StarDomain.listSum_single_of_nodup (a := N - a) List.nodup_range hna_mem (by
          intro b hb_mem hne
          have hb_lt : b < N := List.mem_range.mp hb_mem
          by_cases hb0 : 0 < b
          · have hns : (a + b) % N ≠ 0 := by
              intro hz
              have hsum := (range_add_eq_iff_mod_add_zero ha0 ha_lt hb0 hb_lt).mp hz
              exact hne (by omega)
            simp [beq_false_of_ne hns]
          · simp [hb0])]
        have hsum0 : (a + (N - a)) % N = 0 := by
          have : a + (N - a) = N := by omega
          rw [this, Nat.mod_self]
        simp [hna_pos, hna_cop, hsum0]
      rw [hdiag, hanti, StarDomain.left_distrib]
    · have hbf : (0 < a && Nat.gcd a N == 1) = false := by
        cases h1 : decide (0 < a) <;> cases h2 : (Nat.gcd a N == 1) <;> simp_all
      simp only [hbf, Bool.false_eq_true, ↓reduceIte, StarDomain.zero_add, StarDomain.mul_zero]
      rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
        intro b _
        have hbf2 : (0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1) = false := by
          cases h1 : decide (0 < a) <;> cases h2 : (Nat.gcd a N == 1) <;> simp_all
        simp [hbf2])]
      exact StarDomain.listSum_map_zero _
  rw [StarDomain.listSum_map_congr hinner]
  rw [StarDomain.listSum_map_mul_left, StarDomain.listSum_map_add]
  rfl

/-- Totient form of the exact even-character identity:
    `2 · M_even(f) = φ(N) · (D(f) + G(f))`. -/
theorem even_char_goldbach_formula (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast 2) (sys.evenCharMoment f) =
      StarDomain.mul (StarDomain.natCast (totient N))
        (StarDomain.add (diagSum (N := N) f) (goldbachWeightedCoprime (N := N) f)) := by
  rw [← sys.card_chars_eq_totient]
  exact sys.even_char_goldbach_extraction f

/-- **Diagonal-Cancellation Even–Odd Identity (2-scaled form)**:
    Subtracting `2 · M_odd(f) = φ(N) · (D(f) - G(f))` from
    `2 · M_even(f) = φ(N) · (D(f) + G(f))` cancels the diagonal term `D(f)` identically:
        `2 · (φ(N) · G(f)) = 2 · M_even(f) - 2 · M_odd(f)`. -/
theorem two_mul_diagonal_cancellation (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast 2)
      (StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f)) =
    StarDomain.sub
      (StarDomain.mul (StarDomain.natCast 2) (sys.evenCharMoment f))
      (StarDomain.mul (StarDomain.natCast 2) (sys.oddCharMoment f)) := by
  rw [sys.even_char_goldbach_formula f, ← sys.card_chars_eq_totient,
    sys.odd_char_goldbach_extraction f, ← StarDomain.mul_sub,
    StarDomain.add_sub_sub_eq_two_mul,
    ← StarDomain.mul_assoc, StarDomain.mul_comm (StarDomain.natCast 2),
    StarDomain.mul_assoc]

/-- **Exact Diagonal-Cancellation Even–Odd Identity** (after cancelling `2 ≠ 0` in `StarDomain R`):
    For ANY weight `f : Nat → R`,
        `φ(N) · G(f) = M_even(f) - M_odd(f)`.
    The diagonal term `D(f)` is eliminated identically. -/
theorem even_odd_goldbach_identity (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub (sys.evenCharMoment f) (sys.oddCharMoment f) := by
  apply StarDomain.mul_left_cancel_two
  rw [StarDomain.mul_sub]
  exact sys.two_mul_diagonal_cancellation f

/-! ### 3. Principal-Character Extraction (`χ₀` Separated from `X_N⁺ \ {χ₀}`) -/

/-- Coprime linear sum `S_cop(f) = ∑_{0 < a < N, (a,N)=1} f(a)`. -/
def coprimeSum (f : Nat → R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 then f a else StarDomain.zero))

/-- Principal-character second moment `|P_{χ₀}(f)|² = P_{χ₀}(f) · P̄_{χ₀}(f)`. -/
def principalMoment (f : Nat → R) : R :=
  StarDomain.mul
    (charSum (N := N) f (DirichletChar.principal N))
    (charSumConj (N := N) f (DirichletChar.principal N))

theorem charSum_principal_eq_coprimeSum (f : Nat → R) :
    charSum (N := N) f (DirichletChar.principal N) = coprimeSum (N := N) f := by
  unfold charSum coprimeSum DirichletChar.principal
  apply StarDomain.listSum_map_congr
  intro a _
  by_cases ha : 0 < a
  · by_cases hcop : Nat.gcd a N = 1
    · simp [ha, hcop, StarDomain.mul_one]
    · simp [ha, beq_false_of_ne hcop, StarDomain.mul_zero]
  · simp [ha]

theorem charSumConj_principal_eq_coprimeSum (f : Nat → R) :
    charSumConj (N := N) f (DirichletChar.principal N) = coprimeSum (N := N) f := by
  unfold charSumConj coprimeSum DirichletChar.principal
  apply StarDomain.listSum_map_congr
  intro a _
  by_cases ha : 0 < a
  · by_cases hcop : Nat.gcd a N = 1
    · simp [ha, hcop, StarDomain.conj_one, StarDomain.mul_one]
    · simp [ha, beq_false_of_ne hcop, StarDomain.conj_zero, StarDomain.mul_zero]
  · simp [ha]

/-- The principal-character moment equals the exact square of the coprime sum `S_cop(f)²`
    for ANY weight `f : Nat → R` (no reality hypothesis on `f` needed, since `χ₀(a) ∈ {0, 1}`). -/
theorem principalMoment_eq_coprimeSum_sq (f : Nat → R) :
    principalMoment (N := N) f = StarDomain.mul (coprimeSum (N := N) f) (coprimeSum (N := N) f) := by
  unfold principalMoment
  rw [charSum_principal_eq_coprimeSum, charSumConj_principal_eq_coprimeSum]

/-- The principal character `χ₀` is even for every `N ≥ 2`. -/
theorem principal_isEven (hN2 : N ≥ 2) : (DirichletChar.principal N (R := R)).IsEven := by
  have hcop : Nat.gcd (N - 1) N = 1 := coprime_pred hN2
  simp [DirichletChar.IsEven, DirichletChar.principal, hcop]

/-- The principal character `χ₀` belongs to `sys.evenChars`. -/
theorem principal_mem_evenChars : DirichletChar.principal N ∈ sys.evenChars := by
  unfold evenChars
  rw [List.mem_filter]
  refine ⟨sys.principal_mem, ?_⟩
  cases htag : sys.isOddTag (DirichletChar.principal N)
  · rfl
  · have hodd := (sys.isOddTag_spec (DirichletChar.principal N) sys.principal_mem).1 htag
    have hN2 : N ≥ 2 := by have := sys.hN; omega
    exact False.elim (DirichletChar.not_even_and_odd _ ⟨principal_isEven hN2, hodd⟩)

theorem evenChars_nodup : sys.evenChars.Nodup :=
  nodup_filter sys.chars_nodup

/-- General principal-character extraction over ANY `StarDomain R` (no `DecidableEq R` required)
    using any boolean predicate `isPrinc` identifying `χ₀` among `sys.evenChars`. -/
theorem principal_extraction_of_tag (isPrinc : DirichletChar N R → Bool)
    (hspec : ∀ χ ∈ sys.evenChars, isPrinc χ = true ↔ χ = DirichletChar.principal N)
    (f : Nat → R) :
    let nonPrincEven := StarDomain.listSum
      ((sys.evenChars.filter (fun χ => !isPrinc χ)).map (fun χ =>
        StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ)))
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub (principalMoment (N := N) f)
        (StarDomain.sub (sys.oddCharMoment f) nonPrincEven) := by
  dsimp only
  have hsplit : sys.evenCharMoment f =
      StarDomain.add (principalMoment (N := N) f)
        (StarDomain.listSum
          ((sys.evenChars.filter (fun χ => !isPrinc χ)).map (fun χ =>
            StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ)))) :=
    StarDomain.listSum_extract_elem isPrinc
      (fun χ => StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ))
      sys.evenChars_nodup sys.principal_mem_evenChars hspec
  rw [sys.even_odd_goldbach_identity f, hsplit]
  exact StarDomain.add_sub_eq_sub_sub _ _ _

/-- **Principal-Character Extraction over ANY `StarDomain R`** (zero `DecidableEq` constraint):
    there exists the exact non-principal even character list `nonPrinc` (containing every even
    character except `χ₀`, duplicate-free) such that
        `φ(N) · G(f) = |P_{χ₀}(f)|² - (M_odd(f) - M_even^{≠χ₀}(f))`. -/
theorem exists_principal_extraction_starDomain (f : Nat → R) :
    ∃ nonPrinc : List (DirichletChar N R),
      nonPrinc.Nodup ∧
      (∀ χ, χ ∈ nonPrinc ↔ χ ∈ sys.evenChars ∧ χ ≠ DirichletChar.principal N) ∧
      StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
        StarDomain.sub (principalMoment (N := N) f)
          (StarDomain.sub (sys.oddCharMoment f)
            (StarDomain.listSum (nonPrinc.map (fun χ =>
              StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ))))) := by
  classical
  let isPrinc : DirichletChar N R → Bool := fun χ => decide (χ = DirichletChar.principal N)
  have hspec : ∀ χ ∈ sys.evenChars, isPrinc χ = true ↔ χ = DirichletChar.principal N := by
    intro χ _
    simp [isPrinc]
  refine ⟨sys.evenChars.filter (fun χ => !isPrinc χ), nodup_filter sys.evenChars_nodup, ?_, ?_⟩
  · intro χ
    simp [isPrinc]
  · exact sys.principal_extraction_of_tag isPrinc hspec f

/-! #### Computable Non-Principal Even Moment & Even–Odd Deficit (`[DecidableEq R]`) -/

/-- Computable test deciding whether `χ` is the principal character `χ₀` modulo `N`,
    by verifying `χ(u) = 1` across all units `u ∈ (ℤ/Nℤ)ˣ`. -/
def isPrincipalBool [DecidableEq R] (χ : DirichletChar N R) : Bool :=
  (unitsList N).all (fun u => decide (χ.eval u = StarDomain.one))

theorem isPrincipalBool_iff [DecidableEq R] (hN : N ≥ 2) (χ : DirichletChar N R) :
    isPrincipalBool (N := N) χ = true ↔ χ = DirichletChar.principal N := by
  unfold isPrincipalBool
  rw [List.all_eq_true]
  constructor
  · intro hall
    apply DirichletChar.ext
    intro a
    by_cases ha : Nat.gcd a N = 1
    · have hmem : a % N ∈ unitsList N :=
        mem_unitsList.mpr ⟨Nat.mod_lt a (by omega), by rw [gcd_mod_left]; exact ha⟩
      have h1 : χ.eval (a % N) = StarDomain.one := of_decide_eq_true (hall (a % N) hmem)
      rw [← χ.eval_mod, h1]
      simp [DirichletChar.principal, ha]
    · rw [χ.eval_zero_of_not_coprime a ha]
      simp [DirichletChar.principal, ha]
  · rintro rfl u hu
    have hu_cop : Nat.gcd u N = 1 := (mem_unitsList.mp hu).2
    simp [DirichletChar.principal, hu_cop]

/-- Computable list of non-principal even characters `X_N⁺ \ {χ₀}`. -/
def nonPrincipalEvenChars [DecidableEq R] : List (DirichletChar N R) :=
  sys.evenChars.filter (fun χ => !isPrincipalBool (N := N) χ)

/-- Non-principal even-character second moment `M_even^{≠χ₀}(f) = ∑_{χ ∈ X_N⁺ \ {χ₀}} |P_χ(f)|²`. -/
def nonPrincipalEvenMoment [DecidableEq R] (f : Nat → R) : R :=
  StarDomain.listSum (sys.nonPrincipalEvenChars.map (fun χ =>
    StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ)))

/-- **Non-Principal Odd-Minus-Even Parity Deficit**:
    `Δ_±(f, N) := M_odd(f) - M_even^{≠χ₀}(f)`. -/
def evenOddDeficit [DecidableEq R] (f : Nat → R) : R :=
  StarDomain.sub (sys.oddCharMoment f) (sys.nonPrincipalEvenMoment f)

/-- Exact splitting of the even-character moment into principal plus non-principal parts:
    `M_even(f) = |P_{χ₀}(f)|² + M_even^{≠χ₀}(f)`. -/
theorem evenCharMoment_eq_principal_add_nonPrincipal [DecidableEq R] (f : Nat → R) :
    sys.evenCharMoment f =
      StarDomain.add (principalMoment (N := N) f) (sys.nonPrincipalEvenMoment f) := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  exact StarDomain.listSum_extract_elem (isPrincipalBool (N := N))
    (fun χ => StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ))
    sys.evenChars_nodup sys.principal_mem_evenChars
    (fun χ _ => isPrincipalBool_iff hN2 χ)

/-- **Principal-Character Extraction Identity (Candidate Law 1 Core Identity)**:
    Over any `[StarDomain R] [DecidableEq R]` and ANY weight `f : Nat → R`:
        `φ(N) · G(f) = |P_{χ₀}(f)|² - (M_odd(f) - M_even^{≠χ₀}(f))`
        `            = |P_{χ₀}(f)|² - Δ_±(f, N)`. -/
theorem principal_extraction_identity [DecidableEq R] (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub (principalMoment (N := N) f) (sys.evenOddDeficit f) := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  exact sys.principal_extraction_of_tag (isPrincipalBool (N := N))
    (fun χ _ => isPrincipalBool_iff hN2 χ) f

/-- Coprime-sum-squared form of Principal-Character Extraction:
    `φ(N) · G(f) = S_cop(f)² - Δ_±(f, N)`. -/
theorem principal_extraction_coprimeSum_sq [DecidableEq R] (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub
        (StarDomain.mul (coprimeSum (N := N) f) (coprimeSum (N := N) f))
        (sys.evenOddDeficit f) := by
  rw [← principalMoment_eq_coprimeSum_sq]
  exact sys.principal_extraction_identity f

end CompleteCharacterSystem

/-! ### 4. One-Sided Even–Odd Parity Deficit Master Theorems (`OrderedCommRing` & `Int`) -/

/-- Abstract one-sided deficit positivity inequality in any `OrderedCommRing R`:
    if `φ · (G_prime + G_nonprime) = P₀² - Δ`, `φ > 0`, `G_nonprime ≤ PrimePow`,
    and the ONE-SIDED deficit bound `Δ < P₀² - φ · PrimePow` holds, then `G_prime > 0`.
    Notice that NO lower bound on `Δ` is required: a negative deficit (`M_even^{≠χ₀} > M_odd`)
    strictly strengthens the Goldbach lower bound! -/
theorem ordered_pos_of_oneSided_deficit {R : Type} [OrderedCommRing R]
    {phi Gprime Gnonprime P0sq Delta PrimePow : R}
    (hphi : OrderedCommRing.lt OrderedCommRing.zero phi)
    (hform : OrderedCommRing.mul phi (OrderedCommRing.add Gprime Gnonprime) =
      OrderedCommRing.sub P0sq Delta)
    (hpp : OrderedCommRing.le Gnonprime PrimePow)
    (hdef : OrderedCommRing.lt Delta (OrderedCommRing.sub P0sq (OrderedCommRing.mul phi PrimePow))) :
    OrderedCommRing.lt OrderedCommRing.zero Gprime := by
  have hphi_nonneg : OrderedCommRing.le OrderedCommRing.zero phi :=
    OrderedCommRing.le_of_lt hphi
  -- Step 1: φ · G_nonprime ≤ φ · PrimePow
  have hmul_pp : OrderedCommRing.le (OrderedCommRing.mul phi Gnonprime)
      (OrderedCommRing.mul phi PrimePow) :=
    OrderedCommRing.mul_le_mul_of_nonneg_left hpp hphi_nonneg
  -- Step 2: 0 < (P₀² - φ · PrimePow) - Δ = (P₀² - Δ) - φ · PrimePow
  have hpos1 : OrderedCommRing.lt OrderedCommRing.zero
      (OrderedCommRing.sub (OrderedCommRing.sub P0sq (OrderedCommRing.mul phi PrimePow)) Delta) :=
    OrderedCommRing.sub_pos_of_lt hdef
  have hrearr : OrderedCommRing.sub (OrderedCommRing.sub P0sq (OrderedCommRing.mul phi PrimePow)) Delta =
      OrderedCommRing.sub (OrderedCommRing.sub P0sq Delta) (OrderedCommRing.mul phi PrimePow) := by
    unfold OrderedCommRing.sub
    rw [OrderedCommRing.add_assoc, OrderedCommRing.add_comm (OrderedCommRing.neg (OrderedCommRing.mul phi PrimePow)),
      ← OrderedCommRing.add_assoc]
  rw [hrearr] at hpos1
  -- Step 3: (P₀² - Δ) - φ · PrimePow ≤ (P₀² - Δ) - φ · G_nonprime = φ · G_prime
  have hle_gp : OrderedCommRing.le
      (OrderedCommRing.sub (OrderedCommRing.sub P0sq Delta) (OrderedCommRing.mul phi PrimePow))
      (OrderedCommRing.mul phi Gprime) := by
    have hstep : OrderedCommRing.le
        (OrderedCommRing.sub (OrderedCommRing.sub P0sq Delta) (OrderedCommRing.mul phi PrimePow))
        (OrderedCommRing.sub (OrderedCommRing.sub P0sq Delta) (OrderedCommRing.mul phi Gnonprime)) :=
      OrderedCommRing.sub_le_sub_left hmul_pp
    have hEq : OrderedCommRing.sub (OrderedCommRing.sub P0sq Delta) (OrderedCommRing.mul phi Gnonprime) =
        OrderedCommRing.mul phi Gprime := by
      rw [← hform, OrderedCommRing.left_distrib, OrderedCommRing.add_sub_cancel]
    rw [hEq] at hstep
    exact hstep
  have hphi_gp_pos : OrderedCommRing.lt OrderedCommRing.zero (OrderedCommRing.mul phi Gprime) :=
    OrderedCommRing.lt_of_lt_of_le hpos1 hle_gp
  -- Step 4: Since φ > 0 and φ · G_prime > 0, we must have G_prime > 0
  rcases OrderedCommRing.le_total Gprime OrderedCommRing.zero with hle0 | hge0
  · have hneg : OrderedCommRing.le (OrderedCommRing.mul phi Gprime) OrderedCommRing.zero := by
      have h := OrderedCommRing.mul_le_mul_of_nonneg_left hle0 hphi_nonneg
      rw [OrderedCommRing.mul_zero] at h
      exact h
    exact False.elim (OrderedCommRing.lt_irrefl OrderedCommRing.zero
      (OrderedCommRing.lt_of_lt_of_le hphi_gp_pos hneg))
  · by_cases hzero : Gprime = OrderedCommRing.zero
    · rw [hzero, OrderedCommRing.mul_zero] at hphi_gp_pos
      exact False.elim (OrderedCommRing.lt_irrefl OrderedCommRing.zero hphi_gp_pos)
    · exact (OrderedCommRing.lt_iff_le_not_le OrderedCommRing.zero Gprime).mpr
        ⟨hge0, fun hle0 => hzero (OrderedCommRing.le_antisymm hle0 hge0)⟩

private theorem starDomainInt_natCast_eq (k : Nat) :
    StarDomain.natCast (R := Int) k = (k : Int) := by
  induction k with
  | zero => rfl
  | succ j ih =>
    change StarDomain.natCast (R := Int) j + 1 = ((j + 1 : Nat) : Int)
    rw [ih]
    omega

private theorem exists_pos_in_listSum_int' {α : Type} {l : List α} {g : α → Int}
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

/-- Extracting `IsGoldbach N` from strict positivity of `goldbachPrimeCoprime N f`. -/
theorem isGoldbach_of_goldbachPrimeCoprime_pos {N : Nat} {f : Nat → Int}
    (hpos : 0 < goldbachPrimeCoprime N f) : IsGoldbach N := by
  unfold goldbachPrimeCoprime at hpos
  rcases exists_pos_in_listSum_int' hpos with ⟨a, ha_mem, ha_pos⟩
  have ha_lt : a < N := List.mem_range.mp ha_mem
  cases hcond : (0 < a && Nat.gcd a N == 1 && isPrimeBool a && isPrimeBool (N - a))
  · simp [hcond] at ha_pos
  · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
    exact ⟨a, N - a, isPrime_of_isPrimeBool hcond.1.2, isPrime_of_isPrimeBool hcond.2, by omega⟩

/-- **Single-Integer One-Sided Even–Odd Parity Deficit Goldbach Extraction**:
    For any `sys : CompleteCharacterSystem N Int`, weight `f : Nat → Int`, and prime-power
    bound `PrimePow : Int`, if `goldbachNonPrimeCoprime N f ≤ PrimePow` and the one-sided
    parity deficit satisfies
        `Δ_±(f, N) < |P_{χ₀}(f)|² - φ(N) · PrimePow`,
    then `IsGoldbach N` holds! -/
theorem isGoldbach_of_evenOdd_deficit_bound {N : Nat}
    (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int)
    (hpp : goldbachNonPrimeCoprime N f ≤ PrimePow)
    (hdef : sys.evenOddDeficit f <
      CompleteCharacterSystem.principalMoment (N := N) f - (totient N : Int) * PrimePow) :
    IsGoldbach N := by
  have hform := sys.principal_extraction_identity f
  change StarDomain.natCast (R := Int) (totient N) *
      CompleteCharacterSystem.goldbachWeightedCoprime (N := N) f =
    CompleteCharacterSystem.principalMoment (N := N) f + -(sys.evenOddDeficit f) at hform
  rw [starDomainInt_natCast_eq, goldbachWeightedCoprime_eq_add] at hform
  have hphi_pos : (0 : Int) < (totient N : Int) := by
    have hN2 : N ≥ 2 := by have := sys.hN; omega
    have := totient_pos hN2
    omega
  have hprime_pos : 0 < goldbachPrimeCoprime N f :=
    ordered_pos_of_oneSided_deficit (R := Int) hphi_pos hform hpp (by
      change sys.evenOddDeficit f <
        CompleteCharacterSystem.principalMoment (N := N) f + -((totient N : Int) * PrimePow)
      omega)
  exact isGoldbach_of_goldbachPrimeCoprime_pos hprime_pos

/-- **Conditional Master Theorem (Candidate Law 1 — One-Sided Even–Odd Parity Deficit Bridge)**:
    Combining bounded verification for even `4 ≤ N < N0` with the one-sided non-principal
    odd-minus-even deficit bound `Δ_±(f_N, N) < |P_{χ₀}(f_N)|² - φ(N) · PrimePow(N)`
    for all even `N ≥ N0` yields `StrongGoldbach`. -/
theorem strongGoldbach_of_evenOdd_deficit
    (N0 : Nat)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (htail : ∀ N, N ≥ N0 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        sys.evenOddDeficit f <
          CompleteCharacterSystem.principalMoment (N := N) f - (totient N : Int) * PrimePow) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < N0
  · exact hbound N hN4 hlt heven
  · rcases htail N (by omega) heven with ⟨sys, f, PrimePow, hpp, hdef⟩
    exact isGoldbach_of_evenOdd_deficit_bound sys f PrimePow hpp hdef

/-- **Pure-Kernel Pre-Wired Even–Odd Parity Deficit Master Theorem (`N₀ = 100,001`)**:
    Instantiates Candidate Law 1 directly with our 100% pure-kernel bounded verification
    `goldbach_lt_kernel` (ZERO `native_decide`, ZERO custom axioms). -/
theorem strongGoldbach_of_evenOdd_deficit_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        sys.evenOddDeficit f <
          CompleteCharacterSystem.principalMoment (N := N) f - (totient N : Int) * PrimePow) :
    StrongGoldbach :=
  strongGoldbach_of_evenOdd_deficit (B_kernel + 1) goldbach_lt_kernel htail

/-- Ternary (Weak) Goldbach corollary from the kernel-certified Candidate Law 1 bridge. -/
theorem weakGoldbach_of_evenOdd_deficit_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        sys.evenOddDeficit f <
          CompleteCharacterSystem.principalMoment (N := N) f - (totient N : Int) * PrimePow) :
    WeakGoldbach :=
  strong_implies_weak (strongGoldbach_of_evenOdd_deficit_from_100k_kernel htail)

/-! ### 5. Concrete Kernel-Verified Instances at `N = 8` and `N = 12` -/

/-- Concrete Candidate Law 1 check at `N = 8` with prime indicator `f = 1_prime`:
    - Coprime primes in `(0, 8)` are `{3, 5, 7}` → `S_cop(8) = 3`, `|P_{χ₀}|² = 9`.
    - Non-principal even character `χ_{8,3}` gives `M_even^{≠χ₀} = (-1)² = 1`, `M_even = 10`.
    - Odd characters `χ_{8,1}, χ_{8,2}` give `M_odd = (-1)² + (-1)² = 2`.
    - Even–odd deficit `Δ_±(8) = 2 - 1 = 1 < 9 = |P_{χ₀}|²`, yielding
      `φ(8) · G(8) = 9 - 1 = 8`, hence `G(8) = 2` and `IsGoldbach 8`! -/
theorem even_odd_deficit_8_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    CompleteCharacterSystem.principalMoment (N := 8) f = 9 ∧
    sys8.nonPrincipalEvenMoment f = 1 ∧
    sys8.evenCharMoment f = 10 ∧
    sys8.oddCharMoment f = 2 ∧
    sys8.evenOddDeficit f = 1 ∧
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 8) f = 2 ∧
    IsGoldbach 8 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  have hp0 : CompleteCharacterSystem.principalMoment (N := 8) f = 9 := by decide
  have hnp : sys8.nonPrincipalEvenMoment f = 1 := by decide
  have hev : sys8.evenCharMoment f = 10 := by decide
  have hod : sys8.oddCharMoment f = 2 := by decide
  have hdef : sys8.evenOddDeficit f = 1 := by decide
  have hg : CompleteCharacterSystem.goldbachWeightedCoprime (N := 8) f = 2 := by decide
  have hpp : goldbachNonPrimeCoprime 8 f ≤ 0 := by decide
  have hgb : IsGoldbach 8 :=
    isGoldbach_of_evenOdd_deficit_bound sys8 f 0 hpp (by rw [hdef, hp0]; decide)
  exact ⟨hp0, hnp, hev, hod, hdef, hg, hgb⟩

/-- Concrete Candidate Law 1 check at `N = 12` with prime indicator `f = 1_prime`:
    - Coprime primes in `(0, 12)` are `{5, 7, 11}` → `S_cop(12) = 3`, `|P_{χ₀}|² = 9`.
    - Non-principal even character `χ_{12,3}` gives `M_even^{≠χ₀} = (-1)² = 1`, `M_even = 10`.
    - Odd characters `χ_{12,1}, χ_{12,2}` give `M_odd = (-1)² + (-1)² = 2`.
    - Even–odd deficit `Δ_±(12) = 2 - 1 = 1 < 9 = |P_{χ₀}|²`, yielding
      `φ(12) · G(12) = 9 - 1 = 8`, hence `G(12) = 2` and `IsGoldbach 12`! -/
theorem even_odd_deficit_12_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    CompleteCharacterSystem.principalMoment (N := 12) f = 9 ∧
    sys12.nonPrincipalEvenMoment f = 1 ∧
    sys12.evenCharMoment f = 10 ∧
    sys12.oddCharMoment f = 2 ∧
    sys12.evenOddDeficit f = 1 ∧
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 ∧
    IsGoldbach 12 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  have hp0 : CompleteCharacterSystem.principalMoment (N := 12) f = 9 := by decide
  have hnp : sys12.nonPrincipalEvenMoment f = 1 := by decide
  have hev : sys12.evenCharMoment f = 10 := by decide
  have hod : sys12.oddCharMoment f = 2 := by decide
  have hdef : sys12.evenOddDeficit f = 1 := by decide
  have hg : CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 := by decide
  have hpp : goldbachNonPrimeCoprime 12 f ≤ 0 := by decide
  have hgb : IsGoldbach 12 :=
    isGoldbach_of_evenOdd_deficit_bound sys12 f 0 hpp (by rw [hdef, hp0]; decide)
  exact ⟨hp0, hnp, hev, hod, hdef, hg, hgb⟩

end GoldbachResearch
