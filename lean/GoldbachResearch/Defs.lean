/-
  GoldbachResearch/Defs.lean
  Core textbook definitions for Binary & Ternary Goldbach Conjectures,
  prime powers, and a 100% kernel-verified fast 6k±1 trial-division primality test.
-/

namespace GoldbachResearch

/-- Textbook definition of a prime natural number: `p ≥ 2` whose only divisors are `1` and `p`. -/
def IsPrime (p : Nat) : Prop :=
  p ≥ 2 ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

/-- A natural number `n` is a Goldbach number if it is the sum of two primes. -/
def IsGoldbach (n : Nat) : Prop :=
  ∃ p q, IsPrime p ∧ IsPrime q ∧ p + q = n

/-- The Strong (Binary) Goldbach Conjecture: every even integer `n ≥ 4` is a sum of two primes. -/
def StrongGoldbach : Prop :=
  ∀ n, n ≥ 4 → n % 2 = 0 → IsGoldbach n

/-- The Weak (Ternary) Goldbach Conjecture: every odd integer `n ≥ 7` is a sum of three primes. -/
def WeakGoldbach : Prop :=
  ∀ n, n ≥ 7 → n % 2 = 1 → ∃ p q r, IsPrime p ∧ IsPrime q ∧ IsPrime r ∧ p + q + r = n

/-- A natural number is a prime power `p^k` with `p` prime and `k ≥ 1`. -/
def IsPrimePower (n : Nat) : Prop :=
  ∃ p k, IsPrime p ∧ k ≥ 1 ∧ n = p ^ k

/-- A natural number is a proper prime power `p^k` with `p` prime and `k ≥ 2`. -/
def IsProperPrimePower (n : Nat) : Prop :=
  ∃ p k, IsPrime p ∧ k ≥ 2 ∧ n = p ^ k

/-! ### Divisibility & Trial-Division Characterization of Primality -/

theorem dvd_iff_mod_eq_zero {d n : Nat} : d ∣ n ↔ n % d = 0 :=
  Nat.dvd_iff_mod_eq_zero

theorem not_dvd_of_mul_not_dvd {a b n : Nat} (h : ¬ a ∣ n) (hab : a ∣ b) : ¬ b ∣ n :=
  fun hbn => h (Nat.dvd_trans hab hbn)

/-- Standard trial-division characterization: `p` is prime iff `p ≥ 2` and no `k` with
    `2 ≤ k` and `k^2 ≤ p` divides `p`. -/
theorem isPrime_iff_no_dvd_sq_le (p : Nat) :
    IsPrime p ↔ p ≥ 2 ∧ ∀ k, 2 ≤ k → k * k ≤ p → ¬ (k ∣ p) := by
  constructor
  · rintro ⟨hp2, hdiv⟩
    refine ⟨hp2, fun k hk2 hksq hkd => ?_⟩
    rcases hdiv k hkd with rfl | hkp
    · omega
    · subst hkp
      have : 2 * k ≤ k * k := Nat.mul_le_mul_right k hp2
      omega
  · rintro ⟨hp2, hnodvd⟩
    refine ⟨hp2, fun d hd => ?_⟩
    rcases hd with ⟨m, hm⟩
    by_cases hd0 : d = 0
    · subst hd0; simp at hm; omega
    by_cases hd1 : d = 1
    · exact Or.inl hd1
    by_cases hm0 : m = 0
    · subst hm0; simp at hm; omega
    by_cases hm1 : m = 1
    · subst hm1; simp at hm; exact Or.inr hm.symm
    have hd2 : 2 ≤ d := by omega
    have hm2 : 2 ≤ m := by omega
    by_cases hdm : d ≤ m
    · have hdsq : d * d ≤ p := by
        calc d * d ≤ d * m := Nat.mul_le_mul_left d hdm
             _ = p := hm.symm
      exact False.elim (hnodvd d hd2 hdsq ⟨m, hm⟩)
    · have hmd : m ≤ d := by omega
      have hmsq : m * m ≤ p := by
        calc m * m ≤ m * d := Nat.mul_le_mul_left m hmd
             _ = d * m := Nat.mul_comm m d
             _ = p := hm.symm
      exact False.elim (hnodvd m hm2 hmsq ⟨d, by rw [Nat.mul_comm]; exact hm⟩)

/-! ### Fast Structural-Recursion `6k ± 1` Primality Test -/

/-- Structural-recursion trial division checking candidate divisors `d, d+2, d+6, d+8, ...`
    up to `√n`. Because recursion is structural on `fuel`, the Lean 4 kernel reduces this
    with GMP integer arithmetic and zero well-founded recursion overhead. -/
def checkDiv6 (n d : Nat) : Nat → Bool
  | 0 => true
  | fuel + 1 =>
    if d * d > n then true
    else if n % d == 0 then false
    else if (d + 2) * (d + 2) > n then true
    else if n % (d + 2) == 0 then false
    else checkDiv6 n (d + 6) fuel

/-- Computable `6k ± 1` trial-division primality test up to `√n`. -/
def isPrimeBool (n : Nat) : Bool :=
  if n < 2 then false
  else if n == 2 || n == 3 then true
  else if n % 2 == 0 || n % 3 == 0 then false
  else checkDiv6 n 5 (n / 6 + 1)

theorem checkDiv6_iff (n d fuel : Nat)
    (hd5 : d ≥ 5) (hd6 : d % 6 = 5)
    (hn2 : n % 2 ≠ 0) (hn3 : n % 3 ≠ 0)
    (hfuel : (d + 6 * fuel) * (d + 6 * fuel) > n) :
    checkDiv6 n d fuel = true ↔ ∀ k, d ≤ k → k * k ≤ n → ¬ (k ∣ n) := by
  induction fuel generalizing d with
  | zero =>
    simp only [checkDiv6, true_iff]
    intro k hdk hksq
    have h1 : d * d ≤ k * k := Nat.mul_le_mul hdk hdk
    simp at hfuel
    omega
  | succ fuel ih =>
    unfold checkDiv6
    by_cases h1 : d * d > n
    · simp only [h1, ↓reduceIte, true_iff]
      intro k hdk hksq
      have : d * d ≤ k * k := Nat.mul_le_mul hdk hdk
      omega
    · simp only [h1, ↓reduceIte]
      by_cases h2 : n % d == 0
      · simp only [h2, ↓reduceIte, Bool.false_eq_true, false_iff]
        intro hall
        have hdvd : d ∣ n := Nat.dvd_iff_mod_eq_zero.mpr (beq_iff_eq.mp h2)
        exact hall d (Nat.le_refl d) (Nat.le_of_not_lt h1) hdvd
      · rw [ite_eq_right h2]
        have hndvd_d : ¬ (d ∣ n) := by
          intro hdvd
          apply h2
          exact beq_iff_eq.mpr (Nat.dvd_iff_mod_eq_zero.mp hdvd)
        have hndvd_d1 : ¬ ((d + 1) ∣ n) := by
          apply not_dvd_of_mul_not_dvd (a := 2)
          · rw [Nat.dvd_iff_mod_eq_zero]; exact hn2
          · rw [Nat.dvd_iff_mod_eq_zero]; omega
        by_cases h3 : (d + 2) * (d + 2) > n
        · rw [ite_eq_left h3]
          simp only [true_iff]
          intro k hdk hksq
          have hlt : k < d + 2 := by
            rcases Nat.lt_or_ge k (d + 2) with hlt | hge
            · exact hlt
            · have := Nat.mul_le_mul hge hge
              omega
          have hcases : k = d ∨ k = d + 1 := by omega
          rcases hcases with rfl | rfl
          · exact hndvd_d
          · exact hndvd_d1
        · rw [ite_eq_right h3]
          by_cases h4 : n % (d + 2) == 0
          · rw [ite_eq_left h4]
            simp only [Bool.false_eq_true, false_iff]
            intro hall
            have hdvd : (d + 2) ∣ n := Nat.dvd_iff_mod_eq_zero.mpr (beq_iff_eq.mp h4)
            exact hall (d + 2) (by omega) (Nat.le_of_not_lt h3) hdvd
          · rw [ite_eq_right h4]
            have hndvd_d2 : ¬ ((d + 2) ∣ n) := by
              intro hdvd
              apply h4
              exact beq_iff_eq.mpr (Nat.dvd_iff_mod_eq_zero.mp hdvd)
            have hndvd_d3 : ¬ ((d + 3) ∣ n) := by
              apply not_dvd_of_mul_not_dvd (a := 2)
              · rw [Nat.dvd_iff_mod_eq_zero]; exact hn2
              · rw [Nat.dvd_iff_mod_eq_zero]; omega
            have hndvd_d4 : ¬ ((d + 4) ∣ n) := by
              apply not_dvd_of_mul_not_dvd (a := 3)
              · rw [Nat.dvd_iff_mod_eq_zero]; exact hn3
              · rw [Nat.dvd_iff_mod_eq_zero]; omega
            have hndvd_d5 : ¬ ((d + 5) ∣ n) := by
              apply not_dvd_of_mul_not_dvd (a := 2)
              · rw [Nat.dvd_iff_mod_eq_zero]; exact hn2
              · rw [Nat.dvd_iff_mod_eq_zero]; omega
            have hfuel' : ((d + 6) + 6 * fuel) * ((d + 6) + 6 * fuel) > n := by
              have heq : (d + 6) + 6 * fuel = d + 6 * (fuel + 1) := by omega
              rw [heq]; exact hfuel
            rw [ih (d + 6) (by omega) (by omega) hfuel']
            constructor
            · intro hge6 k hdk hksq
              by_cases hk6 : d + 6 ≤ k
              · exact hge6 k hk6 hksq
              · have : k = d ∨ k = d + 1 ∨ k = d + 2 ∨ k = d + 3 ∨ k = d + 4 ∨ k = d + 5 := by
                  omega
                rcases this with rfl | rfl | rfl | rfl | rfl | rfl
                · exact hndvd_d
                · exact hndvd_d1
                · exact hndvd_d2
                · exact hndvd_d3
                · exact hndvd_d4
                · exact hndvd_d5
            · intro hall k hk6 hksq
              exact hall k (by omega) hksq

/-- Soundness and completeness of `isPrimeBool` against the textbook `IsPrime` definition. -/
theorem isPrimeBool_iff (n : Nat) : isPrimeBool n = true ↔ IsPrime n := by
  rw [isPrime_iff_no_dvd_sq_le]
  unfold isPrimeBool
  by_cases hlt2 : n < 2
  · simp only [hlt2, ↓reduceIte, Bool.false_eq_true, false_iff]
    omega
  · simp only [hlt2, ↓reduceIte]
    have hn2ge : n ≥ 2 := by omega
    by_cases h23 : n == 2 || n == 3
    · simp only [h23, ↓reduceIte, true_iff]
      have hcases : n = 2 ∨ n = 3 := by
        simp only [Bool.or_eq_true, beq_iff_eq] at h23; exact h23
      refine ⟨hn2ge, fun k hk2 hksq => ?_⟩
      have : 4 ≤ k * k := Nat.mul_le_mul hk2 hk2
      omega
    · rw [ite_eq_right h23]
      have hne2 : n ≠ 2 := by
        intro h; apply h23; simp [h]
      have hne3 : n ≠ 3 := by
        intro h; apply h23; simp [h]
      have hn4 : n ≥ 4 := by omega
      by_cases hdiv23 : n % 2 == 0 || n % 3 == 0
      · rw [ite_eq_left hdiv23]
        simp only [Bool.false_eq_true, false_iff]
        rintro ⟨_, hnodvd⟩
        simp only [Bool.or_eq_true, beq_iff_eq] at hdiv23
        rcases hdiv23 with hm2 | hm3
        · exact hnodvd 2 (by omega) (by omega) (Nat.dvd_iff_mod_eq_zero.mpr hm2)
        · have hn9 : n ≥ 9 ∨ n = 6 := by omega
          rcases hn9 with h9 | rfl
          · exact hnodvd 3 (by omega) (by omega) (Nat.dvd_iff_mod_eq_zero.mpr hm3)
          · exact hnodvd 2 (by omega) (by omega) ⟨3, rfl⟩
      · rw [ite_eq_right hdiv23]
        have hn2 : n % 2 ≠ 0 := by
          intro h; apply hdiv23; simp [h]
        have hn3 : n % 3 ≠ 0 := by
          intro h; apply hdiv23; simp [h]
        have hfuel : (5 + 6 * (n / 6 + 1)) * (5 + 6 * (n / 6 + 1)) > n := by
          have hgt : 5 + 6 * (n / 6 + 1) > n := by omega
          have hge1 : 5 + 6 * (n / 6 + 1) ≥ 1 := by omega
          have hsq : (5 + 6 * (n / 6 + 1)) * (5 + 6 * (n / 6 + 1)) ≥ 5 + 6 * (n / 6 + 1) :=
            Nat.le_mul_self _
          omega
        rw [checkDiv6_iff n 5 (n / 6 + 1) (by omega) (by omega) hn2 hn3 hfuel]
        constructor
        · intro hge5
          refine ⟨hn2ge, fun k hk2 hksq => ?_⟩
          by_cases hk5 : 5 ≤ k
          · exact hge5 k hk5 hksq
          · have hcases : k = 2 ∨ k = 3 ∨ k = 4 := by omega
            rcases hcases with rfl | rfl | rfl
            · rw [Nat.dvd_iff_mod_eq_zero]; exact hn2
            · rw [Nat.dvd_iff_mod_eq_zero]; exact hn3
            · exact not_dvd_of_mul_not_dvd (a := 2)
                (by rw [Nat.dvd_iff_mod_eq_zero]; exact hn2) ⟨2, rfl⟩
        · rintro ⟨_, hall⟩ k hk5 hksq
          exact hall k (by omega) hksq

theorem isPrime_of_isPrimeBool {n : Nat} (h : isPrimeBool n = true) : IsPrime n :=
  (isPrimeBool_iff n).mp h

theorem isPrimeBool_of_isPrime {n : Nat} (h : IsPrime n) : isPrimeBool n = true :=
  (isPrimeBool_iff n).mpr h

theorem isPrimeBool_false_iff (n : Nat) : isPrimeBool n = false ↔ ¬ IsPrime n := by
  rw [← isPrimeBool_iff]
  cases isPrimeBool n <;> simp

instance instDecidableIsPrime (n : Nat) : Decidable (IsPrime n) :=
  if h : isPrimeBool n = true then
    isTrue ((isPrimeBool_iff n).mp h)
  else
    isFalse (fun hp => h ((isPrimeBool_iff n).mpr hp))

/-! ### Basic Prime & Prime-Power Facts -/

theorem isPrime_two : IsPrime 2 := isPrime_of_isPrimeBool rfl
theorem isPrime_three : IsPrime 3 := isPrime_of_isPrimeBool rfl
theorem isPrime_five : IsPrime 5 := isPrime_of_isPrimeBool rfl
theorem isPrime_seven : IsPrime 7 := isPrime_of_isPrimeBool rfl

theorem isPrime_ne_zero {p : Nat} (hp : IsPrime p) : p ≠ 0 := by
  have := hp.1; omega

theorem isPrime_ne_one {p : Nat} (hp : IsPrime p) : p ≠ 1 := by
  have := hp.1; omega

theorem isPrimePower_of_isPrime {p : Nat} (hp : IsPrime p) : IsPrimePower p :=
  ⟨p, 1, hp, Nat.le_refl 1, (Nat.pow_one p).symm⟩

theorem not_isProperPrimePower_of_isPrime {p : Nat} (hp : IsPrime p) :
    ¬ IsProperPrimePower p := by
  rintro ⟨q, k, hq, hk2, hpow⟩
  have hqdvd : q ∣ p := by
    rw [hpow]
    have hk : k = (k - 1) + 1 := by omega
    rw [hk, Nat.pow_succ]
    exact ⟨q ^ (k - 1), Nat.mul_comm _ _⟩
  rcases hp.2 q hqdvd with hq1 | rfl
  · have := hq.1; omega
  · have hq2 : q ≥ 2 := hq.1
    have hpowge : q ^ k ≥ q * q := by
      calc q ^ k = q ^ ((k - 2) + 2) := by congr 1; omega
        _ = q ^ (k - 2) * q ^ 2 := Nat.pow_add q (k - 2) 2
        _ ≥ 1 * q ^ 2 := Nat.mul_le_mul_right _ (Nat.pow_pos (by omega))
        _ = q * q := by simp [Nat.pow_succ]
    have h2q : 2 * q ≤ q * q := Nat.mul_le_mul_right q hq2
    omega

end GoldbachResearch
