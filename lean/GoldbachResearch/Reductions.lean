/-
  GoldbachResearch/Reductions.lean
  Structural arithmetic reductions for the Binary & Ternary Goldbach Conjectures:
    1. Strong Goldbach implies Weak Goldbach (both `n ≥ 7` and odd-prime `n ≥ 9`).
    2. Parity and mod-6 classifications of primes and Goldbach pairs.
    3. Exact weighted-count positivity reductions (over `Int` and any `OrderedCommRing`),
       quantitative representation count lower bounds, prime-power support isolation,
       and finite-threshold + asymptotic-positivity reductions to `StrongGoldbach`.
-/
import GoldbachResearch.Defs

namespace GoldbachResearch

/-! ### 1. Strong Goldbach Implies Weak Goldbach -/

/-- Every odd integer `n ≥ 7` is a sum of three primes assuming Strong Goldbach
    (using `n = 3 + (n - 3)`). -/
theorem strong_implies_weak : StrongGoldbach → WeakGoldbach := by
  intro hStrong n hn7 hodd
  have hm4 : n - 3 ≥ 4 := by omega
  have hmeven : (n - 3) % 2 = 0 := by omega
  rcases hStrong (n - 3) hm4 hmeven with ⟨p, q, hp, hq, hpq⟩
  exact ⟨3, p, q, isPrime_three, hp, hq, by omega⟩

/-! ### 2. Parity and Mod-6 Structural Theorems -/

/-- Every prime `p ≥ 3` is odd. -/
theorem prime_odd_of_ge_three {p : Nat} (hp : IsPrime p) (hp3 : p ≥ 3) : p % 2 = 1 := by
  rcases Nat.mod_two_eq_zero_or_one p with h0 | h1
  · have h2dvd : 2 ∣ p := Nat.dvd_iff_mod_eq_zero.mpr h0
    rcases hp.2 2 h2dvd with h | h <;> omega
  · exact h1

/-- Every prime `p ≥ 5` is congruent to `1` or `5` modulo `6`. -/
theorem prime_mod_six {p : Nat} (hp : IsPrime p) (hp5 : p ≥ 5) :
    p % 6 = 1 ∨ p % 6 = 5 := by
  have hlt : p % 6 < 6 := Nat.mod_lt p (by omega)
  have hnot2 : p % 2 ≠ 0 := by
    have := prime_odd_of_ge_three hp (by omega); omega
  have hnot3 : p % 3 ≠ 0 := by
    intro h3
    have h3dvd : 3 ∣ p := Nat.dvd_iff_mod_eq_zero.mpr h3
    rcases hp.2 3 h3dvd with h | h <;> omega
  omega

/-- For any even `n ≥ 6`, every Goldbach pair `(p, q)` with `p + q = n` consists of two odd primes. -/
theorem goldbach_pair_odd {n p q : Nat}
    (hn6 : n ≥ 6) (heven : n % 2 = 0)
    (hp : IsPrime p) (hq : IsPrime q) (hsum : p + q = n) :
    p % 2 = 1 ∧ q % 2 = 1 := by
  have hp2 : p ≥ 2 := hp.1
  have hq2 : q ≥ 2 := hq.1
  have hpne2 : p ≠ 2 := by
    intro hp_eq
    have hqge3 : q ≥ 3 := by omega
    have hqodd : q % 2 = 1 := prime_odd_of_ge_three hq hqge3
    omega
  have hqne2 : q ≠ 2 := by
    intro hq_eq
    have hpge3 : p ≥ 3 := by omega
    have hpodd : p % 2 = 1 := prime_odd_of_ge_three hp hpge3
    omega
  exact ⟨prime_odd_of_ge_three hp (by omega), prime_odd_of_ge_three hq (by omega)⟩

/-- Bonus refinement: Strong Goldbach implies every odd `n ≥ 9` is a sum of three *odd* primes. -/
theorem strong_implies_weak_odd_primes :
    StrongGoldbach →
    ∀ n, n ≥ 9 → n % 2 = 1 →
      ∃ p q r, IsPrime p ∧ IsPrime q ∧ IsPrime r ∧
        p % 2 = 1 ∧ q % 2 = 1 ∧ r % 2 = 1 ∧ p + q + r = n := by
  intro hStrong n hn9 hodd
  have hm6 : n - 3 ≥ 6 := by omega
  have hmeven : (n - 3) % 2 = 0 := by omega
  rcases hStrong (n - 3) (by omega) hmeven with ⟨p, q, hp, hq, hpq⟩
  have ⟨hpodd, hqodd⟩ := goldbach_pair_odd hm6 hmeven hp hq hpq
  exact ⟨3, p, q, isPrime_three, hp, hq, by decide, hpodd, hqodd, by omega⟩

/-- Auxiliary: an odd prime `p` is either `3` or at least `5`. -/
theorem odd_prime_eq_three_or_ge_five {p : Nat} (hp : IsPrime p) (hodd : p % 2 = 1) :
    p = 3 ∨ p ≥ 5 := by
  have := hp.1
  omega

/-- Mod-6 classification for `n ≡ 0 (mod 6)` with `n ≥ 10`:
    neither summand can be `3`, so one prime is `≡ 1 (mod 6)` and the other is `≡ 5 (mod 6)`. -/
theorem goldbach_pair_mod6_zero {n p q : Nat}
    (hn10 : n ≥ 10) (hmod : n % 6 = 0)
    (hp : IsPrime p) (hq : IsPrime q) (hsum : p + q = n) :
    (p % 6 = 1 ∧ q % 6 = 5) ∨ (p % 6 = 5 ∧ q % 6 = 1) := by
  have ⟨hpodd, hqodd⟩ := goldbach_pair_odd (by omega) (by omega) hp hq hsum
  have hpne3 : p ≠ 3 := by
    intro h
    have hq3 : 3 ∣ q := Nat.dvd_iff_mod_eq_zero.mpr (by omega)
    rcases hq.2 3 hq3 with h1 | h2 <;> omega
  have hqne3 : q ≠ 3 := by
    intro h
    have hp3 : 3 ∣ p := Nat.dvd_iff_mod_eq_zero.mpr (by omega)
    rcases hp.2 3 hp3 with h1 | h2 <;> omega
  have hp5 : p ≥ 5 := by
    rcases odd_prime_eq_three_or_ge_five hp hpodd with rfl | h
    · exact False.elim (hpne3 rfl)
    · exact h
  have hq5 : q ≥ 5 := by
    rcases odd_prime_eq_three_or_ge_five hq hqodd with rfl | h
    · exact False.elim (hqne3 rfl)
    · exact h
  rcases prime_mod_six hp hp5 with hp1 | hp5m <;>
  rcases prime_mod_six hq hq5 with hq1 | hq5m <;>
  omega

/-- Mod-6 classification for `n ≡ 2 (mod 6)` with `n ≥ 10`:
    either one prime is `3` (and the other is `≡ 5 mod 6`), or both are `≡ 1 (mod 6)`. -/
theorem goldbach_pair_mod6_two {n p q : Nat}
    (hn10 : n ≥ 10) (hmod : n % 6 = 2)
    (hp : IsPrime p) (hq : IsPrime q) (hsum : p + q = n) :
    (p = 3 ∧ q % 6 = 5) ∨ (q = 3 ∧ p % 6 = 5) ∨ (p % 6 = 1 ∧ q % 6 = 1) := by
  have ⟨hpodd, hqodd⟩ := goldbach_pair_odd (by omega) (by omega) hp hq hsum
  rcases odd_prime_eq_three_or_ge_five hp hpodd with rfl | hp5
  · exact Or.inl ⟨rfl, by omega⟩
  · rcases odd_prime_eq_three_or_ge_five hq hqodd with rfl | hq5
    · exact Or.inr (Or.inl ⟨rfl, by omega⟩)
    · rcases prime_mod_six hp hp5 with hp1 | hp5m <;>
      rcases prime_mod_six hq hq5 with hq1 | hq5m
      · exact Or.inr (Or.inr ⟨hp1, hq1⟩)
      · omega
      · omega
      · omega

/-- Mod-6 classification for `n ≡ 4 (mod 6)` with `n ≥ 10`:
    either one prime is `3` (and the other is `≡ 1 mod 6`), or both are `≡ 5 (mod 6)`. -/
theorem goldbach_pair_mod6_four {n p q : Nat}
    (hn10 : n ≥ 10) (hmod : n % 6 = 4)
    (hp : IsPrime p) (hq : IsPrime q) (hsum : p + q = n) :
    (p = 3 ∧ q % 6 = 1) ∨ (q = 3 ∧ p % 6 = 1) ∨ (p % 6 = 5 ∧ q % 6 = 5) := by
  have ⟨hpodd, hqodd⟩ := goldbach_pair_odd (by omega) (by omega) hp hq hsum
  rcases odd_prime_eq_three_or_ge_five hp hpodd with rfl | hp5
  · exact Or.inl ⟨rfl, by omega⟩
  · rcases odd_prime_eq_three_or_ge_five hq hqodd with rfl | hq5
    · exact Or.inr (Or.inl ⟨rfl, by omega⟩)
    · rcases prime_mod_six hp hp5 with hp1 | hp5m <;>
      rcases prime_mod_six hq hq5 with hq1 | hq5m
      · omega
      · omega
      · omega
      · exact Or.inr (Or.inr ⟨hp5m, hq5m⟩)

/-- Unified mod-6 classification for all even `n ≥ 10` when both primes satisfy `p, q ≥ 5`. -/
theorem goldbach_pair_mod6_ge_five {n p q : Nat}
    (heven : n % 2 = 0)
    (hp : IsPrime p) (hq : IsPrime q) (hp5 : p ≥ 5) (hq5 : q ≥ 5) (hsum : p + q = n) :
    (n % 6 = 0 ∧ ((p % 6 = 1 ∧ q % 6 = 5) ∨ (p % 6 = 5 ∧ q % 6 = 1))) ∨
    (n % 6 = 2 ∧ p % 6 = 1 ∧ q % 6 = 1) ∨
    (n % 6 = 4 ∧ p % 6 = 5 ∧ q % 6 = 5) := by
  rcases prime_mod_six hp hp5 with hp1 | hp5m <;>
  rcases prime_mod_six hq hq5 with hq1 | hq5m
  · exact Or.inr (Or.inl ⟨by omega, hp1, hq1⟩)
  · exact Or.inl ⟨by omega, Or.inl ⟨hp1, hq5m⟩⟩
  · exact Or.inl ⟨by omega, Or.inr ⟨hp5m, hq1⟩⟩
  · exact Or.inr (Or.inr ⟨by omega, hp5m, hq5m⟩)

/-! ### 3. Abstract Ordered Commutative Rings (for `Int`, `Rat`, `ℝ`, etc.) -/

/-- Minimal textbook axiomatization of a linearly ordered commutative ring, enabling
    weighted-sum and analytic-bridge theorems to instantiate identically over `Int`, `ℚ`, and `ℝ`. -/
class OrderedCommRing (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg_cancel : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_antisymm : ∀ {a b : R}, le a b → le b a → a = b
  le_total : ∀ a b : R, le a b ∨ le b a
  lt_iff_le_not_le : ∀ a b : R, lt a b ↔ le a b ∧ ¬ le b a
  add_le_add_left : ∀ {a b : R}, le a b → ∀ c : R, le (add c a) (add c b)
  mul_nonneg : ∀ {a b : R}, le zero a → le zero b → le zero (mul a b)
  zero_lt_one : lt zero one

namespace OrderedCommRing

variable {R : Type} [OrderedCommRing R]

def sub (a b : R) : R := add a (neg b)

theorem add_zero (a : R) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add_cancel (a : R) : add (neg a) a = zero := by
  rw [add_comm, add_neg_cancel]

theorem mul_one (a : R) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : R) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : R) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, add_zero, add_zero]
  have h2 := congrArg (fun x => add (neg (mul a zero)) x) h
  simp only [← add_assoc, neg_add_cancel, zero_add] at h2
  exact h2

theorem zero_mul (a : R) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem neg_mul (a b : R) : mul (neg a) b = neg (mul a b) := by
  have h : add (mul a b) (mul (neg a) b) = zero := by
    rw [← right_distrib, add_neg_cancel, zero_mul]
  have h2 := congrArg (fun x => add (neg (mul a b)) x) h
  simp only [← add_assoc, neg_add_cancel, zero_add, add_zero] at h2
  exact h2

theorem mul_neg (a b : R) : mul a (neg b) = neg (mul a b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem neg_neg (a : R) : neg (neg a) = a := by
  have h : add (neg a) (neg (neg a)) = add (neg a) a := by
    rw [add_neg_cancel, neg_add_cancel]
  have h2 := congrArg (fun x => add a x) h
  rw [← add_assoc, add_neg_cancel, zero_add, ← add_assoc, add_neg_cancel, zero_add] at h2
  exact h2

theorem sub_add_cancel (a b : R) : add (sub a b) b = a := by
  unfold sub
  rw [add_assoc, neg_add_cancel, add_zero]

theorem add_sub_cancel (a b : R) : sub (add a b) b = a := by
  unfold sub
  rw [add_assoc, add_neg_cancel, add_zero]

theorem le_of_lt {a b : R} (h : lt a b) : le a b :=
  ((lt_iff_le_not_le a b).mp h).1

theorem lt_irrefl (a : R) : ¬ lt a a := by
  intro h
  exact ((lt_iff_le_not_le a a).mp h).2 (le_refl a)

theorem lt_of_le_of_lt {a b c : R} (hab : le a b) (hbc : lt b c) : lt a c := by
  rw [lt_iff_le_not_le] at hbc ⊢
  exact ⟨le_trans hab hbc.1, fun hca => hbc.2 (le_trans hca hab)⟩

theorem lt_of_lt_of_le {a b c : R} (hab : lt a b) (hbc : le b c) : lt a c := by
  rw [lt_iff_le_not_le] at hab ⊢
  exact ⟨le_trans hab.1 hbc, fun hca => hab.2 (le_trans hbc hca)⟩

theorem add_le_add_right {a b : R} (h : le a b) (c : R) : le (add a c) (add b c) := by
  rw [add_comm a c, add_comm b c]
  exact add_le_add_left h c

theorem add_le_add {a b c d : R} (hab : le a b) (hcd : le c d) : le (add a c) (add b d) :=
  le_trans (add_le_add_right hab c) (add_le_add_left hcd b)

theorem add_lt_add_right {a b : R} (h : lt a b) (c : R) : lt (add a c) (add b c) := by
  rw [lt_iff_le_not_le] at h ⊢
  refine ⟨add_le_add_right h.1 c, fun hle => h.2 ?_⟩
  have h2 := add_le_add_right hle (neg c)
  simp only [add_assoc, add_neg_cancel, add_zero] at h2
  exact h2

theorem add_lt_add_left {a b : R} (h : lt a b) (c : R) : lt (add c a) (add c b) := by
  rw [add_comm c a, add_comm c b]
  exact add_lt_add_right h c

theorem sub_pos_of_lt {a b : R} (h : lt a b) : lt zero (sub b a) := by
  have h2 := add_lt_add_right h (neg a)
  rw [add_neg_cancel] at h2
  exact h2

theorem lt_of_sub_pos {a b : R} (h : lt zero (sub b a)) : lt a b := by
  have h2 := add_lt_add_right h a
  rw [zero_add, sub_add_cancel] at h2
  exact h2

theorem neg_le_neg {a b : R} (h : le a b) : le (neg b) (neg a) := by
  have h1 := add_le_add_left h (neg b)
  rw [neg_add_cancel] at h1
  have h2 := add_le_add_right h1 (neg a)
  rw [zero_add, add_assoc, add_neg_cancel, add_zero] at h2
  exact h2

theorem sub_le_sub_left {a b c : R} (h : le a b) : le (sub c b) (sub c a) :=
  add_le_add_left (neg_le_neg h) c

theorem sub_le_sub_right {a b c : R} (h : le a b) : le (sub a c) (sub b c) :=
  add_le_add_right h (neg c)

theorem sub_nonneg_of_le {a b : R} (h : le a b) : le zero (sub b a) := by
  have h1 := add_le_add_right h (neg a)
  rw [add_neg_cancel] at h1
  exact h1

theorem le_of_sub_nonneg {a b : R} (h : le zero (sub b a)) : le a b := by
  have h1 := add_le_add_right h a
  rw [zero_add, sub_add_cancel] at h1
  exact h1

theorem mul_le_mul_of_nonneg_left {a b c : R} (h : le a b) (hc : le zero c) :
    le (mul c a) (mul c b) := by
  have hsub : le zero (sub b a) := sub_nonneg_of_le h
  have hm : le zero (mul c (sub b a)) := mul_nonneg hc hsub
  have heq : mul c (sub b a) = sub (mul c b) (mul c a) := by
    unfold sub
    rw [left_distrib, mul_neg]
  rw [heq] at hm
  exact le_of_sub_nonneg hm

theorem sq_nonneg (a : R) : le zero (mul a a) := by
  rcases le_total zero a with h | h
  · exact mul_nonneg h h
  · have hneg : le zero (neg a) := by
      have h1 := neg_le_neg h
      have h0 : neg (zero : R) = zero := by
        have := add_neg_cancel (zero : R)
        rw [zero_add] at this
        exact this
      rw [h0] at h1
      exact h1
    have hmul := mul_nonneg hneg hneg
    rw [neg_mul, mul_neg, neg_neg] at hmul
    exact hmul

/-- Finite sum `∑_{k=0}^{m-1} f k` in any `OrderedCommRing`. -/
def sumRange (f : Nat → R) : Nat → R
  | 0 => zero
  | k + 1 => add (sumRange f k) (f k)

theorem sumRange_add (f g : Nat → R) (m : Nat) :
    sumRange (fun k => add (f k) (g k)) m = add (sumRange f m) (sumRange g m) := by
  induction m with
  | zero => simp [sumRange, zero_add]
  | succ k ih =>
    simp only [sumRange, ih]
    rw [add_assoc, add_assoc]
    congr 1
    rw [← add_assoc (sumRange g k), add_comm (sumRange g k) (f k), add_assoc]

theorem sumRange_zero (m : Nat) : sumRange (fun _ => (zero : R)) m = zero := by
  induction m with
  | zero => rfl
  | succ k ih => rw [sumRange, ih, zero_add]

theorem sumRange_congr {f g : Nat → R} {m : Nat} (h : ∀ k, k < m → f k = g k) :
    sumRange f m = sumRange g m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    rw [ih (fun j hj => h j (by omega)), h k (by omega)]

theorem sumRange_le_sumRange {f g : Nat → R} {m : Nat} (h : ∀ k, k < m → le (f k) (g k)) :
    le (sumRange f m) (sumRange g m) := by
  induction m with
  | zero => exact le_refl zero
  | succ k ih =>
    simp only [sumRange]
    exact add_le_add (ih (fun j hj => h j (by omega))) (h k (by omega))

theorem exists_nonzero_of_sumRange_ne_zero {f : Nat → R} {m : Nat}
    (hne : sumRange f m ≠ zero) : ∃ k, k < m ∧ f k ≠ zero := by
  induction m with
  | zero => exact False.elim (hne rfl)
  | succ k ih =>
    simp only [sumRange] at hne
    by_cases hk : f k = zero
    · rw [hk, add_zero] at hne
      rcases ih hne with ⟨j, hj, hfj⟩
      exact ⟨j, by omega, hfj⟩
    · exact ⟨k, by omega, hk⟩

theorem exists_pos_of_sumRange_pos {f : Nat → R} {m : Nat}
    (hpos : lt zero (sumRange f m)) : ∃ k, k < m ∧ lt zero (f k) := by
  induction m with
  | zero => exact False.elim (lt_irrefl zero hpos)
  | succ k ih =>
    simp only [sumRange] at hpos
    rcases le_total (f k) zero with hle | hge
    · have hsum_pos : lt zero (sumRange f k) := by
        have h1 : le (add (sumRange f k) (f k)) (sumRange f k) := by
          have := add_le_add_left hle (sumRange f k)
          rw [add_zero] at this
          exact this
        exact lt_of_lt_of_le hpos h1
      rcases ih hsum_pos with ⟨j, hj, hfj⟩
      exact ⟨j, by omega, hfj⟩
    · by_cases heq : f k = zero
      · rw [heq, add_zero] at hpos
        rcases ih hpos with ⟨j, hj, hfj⟩
        exact ⟨j, by omega, hfj⟩
      · refine ⟨k, by omega, (lt_iff_le_not_le zero (f k)).mpr ⟨hge, fun hle' => ?_⟩⟩
        exact heq (le_antisymm hle' hge)

/-- Total weighted pair sum `∑_{a=0}^n w a (n - a)` in an `OrderedCommRing`. -/
def pairSum (w : Nat → Nat → R) (n : Nat) : R :=
  sumRange (fun a => w a (n - a)) (n + 1)

/-- Prime-pair portion of the weighted sum. -/
def primePairSum (w : Nat → Nat → R) (n : Nat) : R :=
  sumRange (fun a => if isPrimeBool a && isPrimeBool (n - a) then w a (n - a) else zero) (n + 1)

/-- Non-prime-pair portion (including proper prime powers and composites) of the weighted sum. -/
def nonPrimePairSum (w : Nat → Nat → R) (n : Nat) : R :=
  sumRange (fun a => if isPrimeBool a && isPrimeBool (n - a) then zero else w a (n - a)) (n + 1)

/-- Exact decomposition `pairSum w n = primePairSum w n + nonPrimePairSum w n`. -/
theorem pairSum_eq_add (w : Nat → Nat → R) (n : Nat) :
    pairSum w n = add (primePairSum w n) (nonPrimePairSum w n) := by
  unfold pairSum primePairSum nonPrimePairSum
  rw [← sumRange_add]
  apply sumRange_congr
  intro a _
  cases h : (isPrimeBool a && isPrimeBool (n - a))
  · simp [zero_add]
  · simp [add_zero]

/-- If the prime-pair weighted sum is strictly positive, then `n` is a sum of two primes. -/
theorem isGoldbach_of_primePairSum_pos (w : Nat → Nat → R) (n : Nat)
    (hpos : lt zero (primePairSum w n)) : IsGoldbach n := by
  rcases exists_pos_of_sumRange_pos hpos with ⟨a, ha, ha_pos⟩
  by_cases hp : (isPrimeBool a && isPrimeBool (n - a)) = true
  · rw [Bool.and_eq_true] at hp
    exact ⟨a, n - a, isPrime_of_isPrimeBool hp.1, isPrime_of_isPrimeBool hp.2, by omega⟩
  · have hfalse : (isPrimeBool a && isPrimeBool (n - a)) = false := by
      cases h : (isPrimeBool a && isPrimeBool (n - a))
      · rfl
      · exact False.elim (hp h)
    simp only [hfalse, Bool.false_eq_true, ↓reduceIte] at ha_pos
    exact False.elim (lt_irrefl zero ha_pos)

/-- Generic weighted-count reduction: if total pair sum strictly exceeds non-prime-pair sum,
    then `IsGoldbach n` holds! -/
theorem isGoldbach_of_pairSum_gt_nonPrimePairSum (w : Nat → Nat → R) (n : Nat)
    (hgt : lt (nonPrimePairSum w n) (pairSum w n)) : IsGoldbach n := by
  apply isGoldbach_of_primePairSum_pos w n
  have hsub := sub_pos_of_lt hgt
  rw [pairSum_eq_add, add_sub_cancel] at hsub
  exact hsub

end OrderedCommRing

/-! ### 4. Concrete `Int` Weighted-Count Reductions & Quantitative Lower Bounds -/

instance instOrderedCommRingInt : OrderedCommRing Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  le := (· ≤ ·)
  lt := (· < ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add
  le_refl := Int.le_refl
  le_trans := Int.le_trans
  le_antisymm := Int.le_antisymm
  le_total := Int.le_total
  lt_iff_le_not_le := fun a b => by omega
  add_le_add_left := fun h c => by omega
  mul_nonneg := Int.mul_nonneg
  zero_lt_one := by decide

/-- Finite sum `∑_{k=0}^{m-1} f k` over `Int`. -/
def sumRangeInt (f : Nat → Int) : Nat → Int
  | 0 => 0
  | k + 1 => sumRangeInt f k + f k

/-- Finite sum `∑_{k=0}^{m-1} f k` over `Nat`. -/
def sumRangeNat (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => sumRangeNat f k + f k

/-- Total integer-weighted pair sum `∑_{a=0}^n w a (n - a)`. -/
def pairSumInt (w : Nat → Nat → Int) (n : Nat) : Int :=
  sumRangeInt (fun a => w a (n - a)) (n + 1)

/-- Prime-pair portion of the integer-weighted sum. -/
def primePairSumInt (w : Nat → Nat → Int) (n : Nat) : Int :=
  sumRangeInt (fun a => if isPrimeBool a && isPrimeBool (n - a) then w a (n - a) else 0) (n + 1)

/-- Non-prime-pair portion (including proper prime powers) of the integer-weighted sum. -/
def nonPrimePairSumInt (w : Nat → Nat → Int) (n : Nat) : Int :=
  sumRangeInt (fun a => if isPrimeBool a && isPrimeBool (n - a) then 0 else w a (n - a)) (n + 1)

/-- Ordered Goldbach representation count `r(n) = #{(p, q) : p, q prime, p + q = n}`. -/
def goldbachCount (n : Nat) : Nat :=
  sumRangeNat (fun a => if isPrimeBool a && isPrimeBool (n - a) then 1 else 0) (n + 1)

theorem sumRangeInt_eq_ordered (f : Nat → Int) (m : Nat) :
    sumRangeInt f m = OrderedCommRing.sumRange (R := Int) f m := by
  induction m with
  | zero => rfl
  | succ k ih => simp [sumRangeInt, OrderedCommRing.sumRange, ih]; rfl

theorem pairSumInt_eq_add (w : Nat → Nat → Int) (n : Nat) :
    pairSumInt w n = primePairSumInt w n + nonPrimePairSumInt w n := by
  have h := OrderedCommRing.pairSum_eq_add (R := Int) w n
  unfold OrderedCommRing.pairSum OrderedCommRing.primePairSum OrderedCommRing.nonPrimePairSum at h
  unfold pairSumInt primePairSumInt nonPrimePairSumInt
  rw [sumRangeInt_eq_ordered, sumRangeInt_eq_ordered, sumRangeInt_eq_ordered]
  exact h

/-- Exact integer-weighted positivity extraction: if `pairSumInt w n > nonPrimePairSumInt w n`,
    then `IsGoldbach n` holds. -/
theorem isGoldbach_of_pairSumInt_gt_nonPrimePairSumInt (w : Nat → Nat → Int) (n : Nat)
    (hgt : pairSumInt w n > nonPrimePairSumInt w n) : IsGoldbach n := by
  apply OrderedCommRing.isGoldbach_of_pairSum_gt_nonPrimePairSum (R := Int) w n
  unfold OrderedCommRing.pairSum OrderedCommRing.nonPrimePairSum
  unfold pairSumInt nonPrimePairSumInt at hgt
  rw [sumRangeInt_eq_ordered, sumRangeInt_eq_ordered] at hgt
  exact hgt

/-- Quantitative upper bound: if `w p q ≤ W` on all prime pairs summing to `n`,
    then `primePairSumInt w n ≤ W * goldbachCount n`. -/
theorem primePairSumInt_le_mul_goldbachCount (w : Nat → Nat → Int) (n : Nat) (W : Int)
    (hW : ∀ p q, IsPrime p → IsPrime q → p + q = n → w p q ≤ W) :
    primePairSumInt w n ≤ W * (goldbachCount n : Int) := by
  unfold primePairSumInt goldbachCount
  suffices ∀ m, m ≤ n + 1 →
      sumRangeInt (fun a => if isPrimeBool a && isPrimeBool (n - a) then w a (n - a) else 0) m ≤
      W * (sumRangeNat (fun a => if isPrimeBool a && isPrimeBool (n - a) then 1 else 0) m : Int) by
    exact this (n + 1) (Nat.le_refl _)
  intro m hm
  induction m with
  | zero => simp [sumRangeInt, sumRangeNat]
  | succ k ih =>
    simp only [sumRangeInt, sumRangeNat, Int.natCast_add, Int.mul_add]
    have hih := ih (by omega)
    by_cases hp : (isPrimeBool k && isPrimeBool (n - k)) = true
    · simp only [hp, ↓reduceIte]
      have hpair := Bool.and_eq_true _ _ |>.mp hp
      have hw : w k (n - k) ≤ W :=
        hW k (n - k) (isPrime_of_isPrimeBool hpair.1) (isPrime_of_isPrimeBool hpair.2) (by omega)
      have h1 : W * ((1 : Nat) : Int) = W := by simp
      rw [h1]
      omega
    · have hfalse : (isPrimeBool k && isPrimeBool (n - k)) = false := by
        cases h : (isPrimeBool k && isPrimeBool (n - k))
        · rfl
        · exact False.elim (hp h)
      simp only [hfalse, Bool.false_eq_true, ↓reduceIte]
      have h0 : W * ((0 : Nat) : Int) = 0 := by simp
      rw [h0]
      omega

/-- Prime-power support isolation: if a weight `w` vanishes off prime powers (like `Λ(a)Λ(b)`),
    then every nonzero contribution to `nonPrimePairSumInt` involves a proper prime power (`k ≥ 2`). -/
theorem nonPrimePairSumInt_term_properPrimePower {w : Nat → Nat → Int} {n a : Nat}
    (hsupp : ∀ x y, w x y ≠ 0 → IsPrimePower x ∧ IsPrimePower y)
    (hne : (if isPrimeBool a && isPrimeBool (n - a) then 0 else w a (n - a)) ≠ 0) :
    IsProperPrimePower a ∨ IsProperPrimePower (n - a) := by
  by_cases hp : (isPrimeBool a && isPrimeBool (n - a)) = true
  · simp [hp] at hne
  · have hfalse : (isPrimeBool a && isPrimeBool (n - a)) = false := by
      cases h : (isPrimeBool a && isPrimeBool (n - a))
      · rfl
      · exact False.elim (hp h)
    simp only [hfalse, Bool.false_eq_true, ↓reduceIte] at hne
    rcases hsupp a (n - a) hne with ⟨⟨p, k, hpp, hk1, ha⟩, ⟨q, l, hqq, hl1, hb⟩⟩
    by_cases hk2 : k ≥ 2
    · exact Or.inl ⟨p, k, hpp, hk2, ha⟩
    · by_cases hl2 : l ≥ 2
      · exact Or.inr ⟨q, l, hqq, hl2, hb⟩
      · have hk_eq : k = 1 := by omega
        have hl_eq : l = 1 := by omega
        subst hk_eq; subst hl_eq
        simp only [Nat.pow_one] at ha hb
        have hpa : isPrimeBool a = true := by rw [ha]; exact isPrimeBool_of_isPrime hpp
        have hqb : isPrimeBool (n - a) = true := by rw [hb]; exact isPrimeBool_of_isPrime hqq
        rw [hpa, hqb] at hp
        exact False.elim (hp rfl)

/-- Exact threshold + weighted-positivity reduction to `StrongGoldbach`:
    combining bounded verification for even `4 ≤ n < N0` with weighted positivity
    `pairSumInt (w n) n > nonPrimePairSumInt (w n) n` for all even `n ≥ N0` yields `StrongGoldbach`. -/
theorem strongGoldbach_of_threshold_and_weighted_pos (N0 : Nat)
    (w : Nat → Nat → Nat → Int)
    (hbound : ∀ n, 4 ≤ n → n < N0 → n % 2 = 0 → IsGoldbach n)
    (htail : ∀ n, n ≥ N0 → n % 2 = 0 → pairSumInt (w n) n > nonPrimePairSumInt (w n) n) :
    StrongGoldbach := by
  intro n hn4 heven
  by_cases hlt : n < N0
  · exact hbound n hn4 hlt heven
  · exact isGoldbach_of_pairSumInt_gt_nonPrimePairSumInt (w n) n (htail n (by omega) heven)

/-- Generic `OrderedCommRing` version of the threshold reduction. -/
theorem strongGoldbach_of_threshold_and_ordered_pos {R : Type} [OrderedCommRing R] (N0 : Nat)
    (w : Nat → Nat → Nat → R)
    (hbound : ∀ n, 4 ≤ n → n < N0 → n % 2 = 0 → IsGoldbach n)
    (htail : ∀ n, n ≥ N0 → n % 2 = 0 →
      OrderedCommRing.lt (OrderedCommRing.nonPrimePairSum (w n) n)
                         (OrderedCommRing.pairSum (w n) n)) :
    StrongGoldbach := by
  intro n hn4 heven
  by_cases hlt : n < N0
  · exact hbound n hn4 hlt heven
  · exact OrderedCommRing.isGoldbach_of_pairSum_gt_nonPrimePairSum (w n) n
      (htail n (by omega) heven)

end GoldbachResearch
