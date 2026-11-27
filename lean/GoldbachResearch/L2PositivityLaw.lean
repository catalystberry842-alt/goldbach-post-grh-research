/-
  GoldbachResearch/L2PositivityLaw.lean
  Candidate Law 3: Purely Algebraic L²-Approximation Positivity Law over any `OrderedCommRing R`.

  ZERO real analysis, ZERO square roots, ZERO division, ZERO `sorry`, ZERO custom axioms!

  Main results:
    1. Reflection Invariance on `{1, ..., N - 1}` (`sumOpen_reflect`):
           `∑_{n=1}^{N-1} g(N - n) = ∑_{n=1}^{N-1} g(n)`.
    2. Exact Quadratic Decomposition Identity for ANY `f, A : Nat → R`:
           `∑_{n=1}^{N-1} f(n) f(N - n) = M_A(f, N) + ∑_{n=1}^{N-1} (f(n) - A(n)) (f(N - n) - A(N - n))`
       where `M_A(f, N) := 2 ∑_{n=1}^{N-1} f(n) A(N - n) - ∑_{n=1}^{N-1} A(n) A(N - n)`.
    3. Purely Algebraic Reflection Cauchy–Schwarz Lemma:
           `|∑_{n=1}^{N-1} d(n) d(N - n)| ≤ ∑_{n=1}^{N-1} d(n)²`
       proved in 10 lines from `(d(n) ± d(N - n))² ≥ 0` and reflection invariance.
    4. Exact L²-Approximation Positivity Law (unweighted + multiplicative weight `w · f` +
       symmetric non-negative kernel weight `w(n) = w(N - n) ≥ 0` inside the L² energy):
           `E_A(f, N) + NonPrimePairSum(f, N) < M_A(f, N) → IsGoldbach N`.
    5. Master `StrongGoldbach` bridges wired directly to `goldbach_lt_kernel` (`N₀ = 100,001`).
    6. Concrete verified non-vacuity instance at `N = 16` over `Int` with a non-trivial
       imperfect approximant `A ≠ f` (`E_A = 9 < 12 = M_A`).
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.BoundedVerification
import GoldbachResearch.ConditionalBridge

namespace GoldbachResearch

open OrderedCommRing

/-! ### 1. Purely Algebraic `OrderedCommRing` & Reflection Helpers -/

namespace OrderedCommRing

variable {R : Type} [OrderedCommRing R]

theorem neg_zero : neg (zero : R) = zero := by
  have h := add_neg_cancel (zero : R)
  rw [zero_add] at h
  exact h

theorem neg_add (a b : R) : neg (add a b) = add (neg a) (neg b) := by
  have h : add (add a b) (add (neg a) (neg b)) = add (add a b) (neg (add a b)) := by
    rw [add_neg_cancel, add_assoc, ← add_assoc b (neg a) (neg b), add_comm b (neg a),
      add_assoc (neg a) b (neg b), add_neg_cancel, add_zero, add_neg_cancel]
  have h2 := congrArg (fun x => add (neg (add a b)) x) h
  rw [← add_assoc, neg_add_cancel, zero_add, ← add_assoc, neg_add_cancel, zero_add] at h2
  exact h2.symm

theorem mul_sub (a b c : R) : mul a (sub b c) = sub (mul a b) (mul a c) := by
  unfold sub; rw [left_distrib, mul_neg]

theorem sub_mul (a b c : R) : mul (sub a b) c = sub (mul a c) (mul b c) := by
  unfold sub; rw [right_distrib, neg_mul]

theorem lt_trans {a b c : R} (hab : lt a b) (hbc : lt b c) : lt a c :=
  lt_of_lt_of_le hab (le_of_lt hbc)

/-- Cancelling a factor of `2` in linear inequalities: `a + a ≤ b + b → a ≤ b`. -/
theorem le_of_add_self_le {a b : R} (h : le (add a a) (add b b)) : le a b := by
  rcases le_total a b with hab | hba
  · exact hab
  · by_cases hle : le a b
    · exact hle
    · have hlt : lt b a := (lt_iff_le_not_le b a).mpr ⟨hba, hle⟩
      have hlt2 : lt (add b b) (add a a) :=
        lt_trans (add_lt_add_left hlt b) (add_lt_add_right hlt a)
      exact False.elim (((lt_iff_le_not_le _ _).mp hlt2).2 h)

/-- Pointwise AM-GM / square-nonnegativity upper bound: `a b + a b ≤ a² + b²`. -/
theorem two_mul_le_add_sq (a b : R) :
    le (add (mul a b) (mul a b)) (add (mul a a) (mul b b)) := by
  have hsq : le zero (mul (sub a b) (sub a b)) := sq_nonneg (sub a b)
  have hexpand : mul (sub a b) (sub a b) =
      sub (add (mul a a) (mul b b)) (add (mul a b) (mul a b)) := by
    rw [sub_mul, mul_sub, mul_sub]
    unfold sub
    rw [neg_add, neg_add, neg_neg, mul_comm b a]
    rw [add_assoc (mul a a), ← add_assoc (neg (mul a b)) (neg (mul a b)),
      add_comm (add (neg (mul a b)) (neg (mul a b))) (mul b b),
      ← add_assoc (mul a a) (mul b b)]
  rw [hexpand] at hsq
  exact le_of_sub_nonneg hsq

/-- Pointwise square-nonnegativity lower bound: `-(a² + b²) ≤ a b + a b`. -/
theorem neg_add_sq_le_two_mul (a b : R) :
    le (neg (add (mul a a) (mul b b))) (add (mul a b) (mul a b)) := by
  have hsq : le zero (mul (add a b) (add a b)) := sq_nonneg (add a b)
  have hexpand : mul (add a b) (add a b) =
      sub (add (mul a b) (mul a b)) (neg (add (mul a a) (mul b b))) := by
    rw [right_distrib, left_distrib, left_distrib, mul_comm b a]
    unfold sub
    rw [neg_neg]
    rw [add_assoc (mul a a), ← add_assoc (mul a b) (mul a b),
      add_comm (mul a a) (add (add (mul a b) (mul a b)) (mul b b)),
      add_assoc (add (mul a b) (mul a b)) (mul b b) (mul a a),
      add_comm (mul b b) (mul a a)]
  rw [hexpand] at hsq
  exact le_of_sub_nonneg hsq

/-- Pointwise quadratic decomposition identity:
    `f₁ f₂ = (f₁ A₂ + A₁ f₂ - A₁ A₂) + (f₁ - A₁)(f₂ - A₂)`. -/
theorem quadratic_decomp_pointwise (f1 f2 A1 A2 : R) :
    mul f1 f2 =
      add (sub (add (mul f1 A2) (mul A1 f2)) (mul A1 A2))
          (mul (sub f1 A1) (sub f2 A2)) := by
  rw [sub_mul, mul_sub, mul_sub]
  unfold sub
  rw [neg_add, neg_neg]
  have h1 : add (add (mul f1 f2) (neg (mul f1 A2))) (add (neg (mul A1 f2)) (mul A1 A2)) =
      add (mul f1 f2) (add (neg (add (mul f1 A2) (mul A1 f2))) (mul A1 A2)) := by
    rw [neg_add, add_assoc (mul f1 f2), add_assoc (neg (mul f1 A2))]
  rw [h1]
  have h2 : add (add (add (mul f1 A2) (mul A1 f2)) (neg (mul A1 A2)))
        (add (mul f1 f2) (add (neg (add (mul f1 A2) (mul A1 f2))) (mul A1 A2))) =
      add (mul f1 f2)
        (add (add (add (mul f1 A2) (mul A1 f2)) (neg (mul A1 A2)))
             (add (neg (add (mul f1 A2) (mul A1 f2))) (mul A1 A2))) := by
    rw [add_comm (mul f1 f2), ← add_assoc, add_comm _ (mul f1 f2)]
  rw [h2]
  have hcancel : ∀ x y : R, add (add x (neg y)) (add (neg x) y) = zero := by
    intro x y
    rw [add_assoc x (neg y), ← add_assoc (neg y) (neg x) y,
      add_comm (neg y) (neg x), add_assoc (neg x) (neg y) y,
      neg_add_cancel, add_zero, add_neg_cancel]
  rw [hcancel, add_zero]

/-! #### Finite-Range Sum Algebra & Reflection Invariance -/

theorem sumRange_succ_left (f : Nat → R) (m : Nat) :
    sumRange f (m + 1) = add (f 0) (sumRange (fun k => f (k + 1)) m) := by
  induction m with
  | zero => simp [sumRange, zero_add, add_zero]
  | succ k ih =>
    change add (sumRange f (k + 1)) (f (k + 1)) =
      add (f 0) (add (sumRange (fun k => f (k + 1)) k) (f (k + 1)))
    rw [ih, add_assoc]

theorem sumRange_neg (f : Nat → R) (m : Nat) :
    sumRange (fun k => neg (f k)) m = neg (sumRange f m) := by
  induction m with
  | zero => exact neg_zero.symm
  | succ k ih => simp only [sumRange, ih, neg_add]

theorem sumRange_sub (f g : Nat → R) (m : Nat) :
    sumRange (fun k => sub (f k) (g k)) m = sub (sumRange f m) (sumRange g m) := by
  unfold sub
  rw [sumRange_add, sumRange_neg]

theorem sumRange_mul_left (c : R) (f : Nat → R) (m : Nat) :
    sumRange (fun k => mul c (f k)) m = mul c (sumRange f m) := by
  induction m with
  | zero => simp [sumRange, mul_zero]
  | succ k ih => simp only [sumRange, ih, left_distrib]

/-- Exact index-reversal invariance for `sumRange`:
    `∑_{k=0}^{m-1} f(m - 1 - k) = ∑_{k=0}^{m-1} f(k)`. -/
theorem sumRange_reflect (f : Nat → R) (m : Nat) :
    sumRange (fun k => f (m - 1 - k)) m = sumRange f m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    rw [sumRange_succ_left (fun j => f (k + 1 - 1 - j)) k]
    have h0 : k + 1 - 1 - 0 = k := by omega
    rw [h0]
    have hshift : sumRange (fun j => f (k + 1 - 1 - (j + 1))) k =
        sumRange (fun j => f (k - 1 - j)) k := by
      apply sumRange_congr
      intro j _
      have : k + 1 - 1 - (j + 1) = k - 1 - j := by omega
      rw [this]
    rw [hshift, ih, add_comm]
    rfl

/-! ### 2. Open-Interval Sums `∑_{n=1}^{N-1}` and Exact Reflection Bijection -/

/-- Exact open-interval sum `∑_{n=1}^{N-1} g(n)` in any `OrderedCommRing R`.
    On `{1, ..., N - 1}`, the reflection `n ↦ N - n` is an exact involution. -/
def sumOpen (g : Nat → R) (N : Nat) : R :=
  sumRange (fun k => g (k + 1)) (N - 1)

theorem sumOpen_add (g h : Nat → R) (N : Nat) :
    sumOpen (fun n => add (g n) (h n)) N = add (sumOpen g N) (sumOpen h N) :=
  sumRange_add (fun k => g (k + 1)) (fun k => h (k + 1)) (N - 1)

theorem sumOpen_sub (g h : Nat → R) (N : Nat) :
    sumOpen (fun n => sub (g n) (h n)) N = sub (sumOpen g N) (sumOpen h N) :=
  sumRange_sub (fun k => g (k + 1)) (fun k => h (k + 1)) (N - 1)

theorem sumOpen_neg (g : Nat → R) (N : Nat) :
    sumOpen (fun n => neg (g n)) N = neg (sumOpen g N) :=
  sumRange_neg (fun k => g (k + 1)) (N - 1)

theorem sumOpen_mul_left (c : R) (g : Nat → R) (N : Nat) :
    sumOpen (fun n => mul c (g n)) N = mul c (sumOpen g N) :=
  sumRange_mul_left c (fun k => g (k + 1)) (N - 1)

theorem sumOpen_congr {g h : Nat → R} {N : Nat}
    (hEq : ∀ n, 1 ≤ n → n < N → g n = h n) :
    sumOpen g N = sumOpen h N := by
  unfold sumOpen
  apply sumRange_congr
  intro k hk
  exact hEq (k + 1) (by omega) (by omega)

theorem sumOpen_le_sumOpen {g h : Nat → R} {N : Nat}
    (hle : ∀ n, 1 ≤ n → n < N → le (g n) (h n)) :
    le (sumOpen g N) (sumOpen h N) := by
  unfold sumOpen
  apply sumRange_le_sumRange
  intro k hk
  exact hle (k + 1) (by omega) (by omega)

/-- **Reflection Invariance on `{1, ..., N - 1}`**:
    `∑_{n=1}^{N-1} g(N - n) = ∑_{n=1}^{N-1} g(n)`. -/
theorem sumOpen_reflect (g : Nat → R) (N : Nat) :
    sumOpen (fun n => g (N - n)) N = sumOpen g N := by
  cases N with
  | zero => rfl
  | succ m =>
    unfold sumOpen
    have hm : m + 1 - 1 = m := by omega
    rw [hm]
    have hcongr : sumRange (fun k => g (m + 1 - (k + 1))) m =
        sumRange (fun k => (fun j => g (j + 1)) (m - 1 - k)) m := by
      apply sumRange_congr
      intro k hk
      have : m + 1 - (k + 1) = m - 1 - k + 1 := by omega
      rw [this]
    rw [hcongr]
    exact sumRange_reflect (fun j => g (j + 1)) m

theorem exists_pos_of_sumOpen_pos {g : Nat → R} {N : Nat}
    (hpos : lt zero (sumOpen g N)) :
    ∃ n, 1 ≤ n ∧ n < N ∧ lt zero (g n) := by
  rcases exists_pos_of_sumRange_pos hpos with ⟨k, hk, hgk⟩
  exact ⟨k + 1, by omega, by omega, hgk⟩

/-! ### 3. Candidate Law 3: Exact Quadratic Decomposition & Reflection Cauchy–Schwarz -/

/-- Exact open-interval convolution `C(f, N) = ∑_{n=1}^{N-1} f(n) f(N - n)`. -/
def openConv (f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => mul (f n) (f (N - n))) N

/-- Prime-pair portion of `openConv f N`. -/
def primeOpenConv (f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => if isPrimeBool n && isPrimeBool (N - n) then mul (f n) (f (N - n)) else zero) N

/-- Non-prime-pair portion (proper prime powers & composites) of `openConv f N`. -/
def nonPrimeOpenConv (f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => if isPrimeBool n && isPrimeBool (N - n) then zero else mul (f n) (f (N - n))) N

/-- Exact decomposition `openConv f N = primeOpenConv f N + nonPrimeOpenConv f N`. -/
theorem openConv_eq_add (f : Nat → R) (N : Nat) :
    openConv f N = add (primeOpenConv f N) (nonPrimeOpenConv f N) := by
  unfold openConv primeOpenConv nonPrimeOpenConv
  rw [← sumOpen_add]
  apply sumOpen_congr
  intro n _ _
  cases (isPrimeBool n && isPrimeBool (N - n)) <;> simp [zero_add, add_zero]

/-- If `f 0 = 0`, then `openConv f N` agrees identically with `Reductions.pairSum`. -/
theorem openConv_eq_pairSum_of_zero {f : Nat → R} (hf0 : f 0 = zero) (N : Nat) :
    openConv f N = pairSum (fun a b => mul (f a) (f b)) N := by
  unfold openConv sumOpen pairSum
  cases N with
  | zero =>
    simp [sumRange, hf0, zero_mul, zero_add]
  | succ m =>
    have hm : m + 1 - 1 = m := by omega
    rw [hm]
    rw [sumRange_succ_left (fun a => mul (f a) (f (m + 1 - a))) (m + 1)]
    rw [hf0, zero_mul, zero_add]
    simp only [sumRange]
    have hlast : m + 1 - (m + 1) = 0 := by omega
    rw [hlast, hf0, mul_zero, add_zero]

/-- If `f 0 = 0`, then `nonPrimeOpenConv f N` agrees identically with `Reductions.nonPrimePairSum`. -/
theorem nonPrimeOpenConv_eq_nonPrimePairSum_of_zero {f : Nat → R} (hf0 : f 0 = zero) (N : Nat) :
    nonPrimeOpenConv f N = nonPrimePairSum (fun a b => mul (f a) (f b)) N := by
  unfold nonPrimeOpenConv sumOpen nonPrimePairSum
  cases N with
  | zero =>
    simp [sumRange, hf0, zero_mul, zero_add]
  | succ m =>
    have hm : m + 1 - 1 = m := by omega
    rw [hm]
    rw [sumRange_succ_left
      (fun a => if isPrimeBool a && isPrimeBool (m + 1 - a) then zero else mul (f a) (f (m + 1 - a)))
      (m + 1)]
    have h0false : isPrimeBool 0 = false := rfl
    simp only [h0false, Bool.false_and, Bool.false_eq_true, ↓reduceIte, hf0, zero_mul, zero_add]
    simp only [sumRange]
    have hlast : m + 1 - (m + 1) = 0 := by omega
    rw [hlast, h0false]
    simp only [Bool.and_false, Bool.false_eq_true, ↓reduceIte, hf0, mul_zero, add_zero]

/-- L²-approximant main term:
    `M_A(f, N) := 2 ∑_{n=1}^{N-1} f(n) A(N - n) - ∑_{n=1}^{N-1} A(n) A(N - n)`. -/
def l2MainTerm (f A : Nat → R) (N : Nat) : R :=
  sub (mul (add one one) (sumOpen (fun n => mul (f n) (A (N - n))) N))
      (sumOpen (fun n => mul (A n) (A (N - n))) N)

/-- L²-approximant residual convolution:
    `R_A(f, N) := ∑_{n=1}^{N-1} (f(n) - A(n)) (f(N - n) - A(N - n))`. -/
def l2Residual (f A : Nat → R) (N : Nat) : R :=
  openConv (fun n => sub (f n) (A n)) N

/-- Discrete L² energy `E(d, N) := ∑_{n=1}^{N-1} d(n)²`. -/
def l2Energy (d : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => mul (d n) (d n)) N

/-- L² approximation error `E_A(f, N) := ∑_{n=1}^{N-1} (f(n) - A(n))²`. -/
def l2Error (f A : Nat → R) (N : Nat) : R :=
  l2Energy (fun n => sub (f n) (A n)) N

/-- **Exact Quadratic Decomposition Identity** (over ANY `OrderedCommRing R`):
    For ANY functions `f, A : Nat → R` and ANY `N : Nat`:
        `∑_{n=1}^{N-1} f(n) f(N - n) = M_A(f, N) + ∑_{n=1}^{N-1} (f(n) - A(n)) (f(N - n) - A(N - n))`,
    where `M_A(f, N) = 2 ∑_{n=1}^{N-1} f(n) A(N - n) - ∑_{n=1}^{N-1} A(n) A(N - n)`. -/
theorem exact_quadratic_decomposition (f A : Nat → R) (N : Nat) :
    openConv f N = add (l2MainTerm f A N) (l2Residual f A N) := by
  unfold openConv l2MainTerm l2Residual
  have hpoint :
      sumOpen (fun n => mul (f n) (f (N - n))) N =
      sumOpen (fun n =>
        add (sub (add (mul (f n) (A (N - n))) (mul (A n) (f (N - n)))) (mul (A n) (A (N - n))))
            (mul (sub (f n) (A n)) (sub (f (N - n)) (A (N - n))))) N := by
    apply sumOpen_congr
    intro n _ _
    exact quadratic_decomp_pointwise (f n) (f (N - n)) (A n) (A (N - n))
  rw [hpoint, sumOpen_add, sumOpen_sub, sumOpen_add]
  -- Reflection invariance turns ∑ A(n) f(N - n) into ∑ f(n) A(N - n)
  have hrefl :
      sumOpen (fun n => mul (A n) (f (N - n))) N =
      sumOpen (fun n => mul (f n) (A (N - n))) N := by
    rw [← sumOpen_reflect (fun n => mul (A n) (f (N - n))) N]
    apply sumOpen_congr
    intro n hn1 hnN
    have hinv : N - (N - n) = n := by omega
    rw [hinv, mul_comm]
  rw [hrefl, right_distrib, one_mul]
  rfl

/-- **Purely Algebraic Reflection Cauchy–Schwarz Lemma** (over ANY `OrderedCommRing R`):
    For ANY `d : Nat → R` and ANY `N : Nat`,
        `-∑_{n=1}^{N-1} d(n)² ≤ ∑_{n=1}^{N-1} d(n) d(N - n) ≤ ∑_{n=1}^{N-1} d(n)²`,
    i.e. `|∑_{n=1}^{N-1} d(n) d(N - n)| ≤ ∑_{n=1}^{N-1} d(n)²`. -/
theorem reflection_cauchy_schwarz (d : Nat → R) (N : Nat) :
    AbsLe (openConv d N) (l2Energy d N) := by
  have hrefl_sq : sumOpen (fun n => mul (d (N - n)) (d (N - n))) N = l2Energy d N :=
    sumOpen_reflect (fun n => mul (d n) (d n)) N
  constructor
  · -- Lower bound: -E(d, N) ≤ C(d, N)
    apply le_of_add_self_le
    have hsum : le (sumOpen (fun n => neg (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n))))) N)
                   (sumOpen (fun n => add (mul (d n) (d (N - n))) (mul (d n) (d (N - n)))) N) :=
      sumOpen_le_sumOpen (fun n _ _ => neg_add_sq_le_two_mul (d n) (d (N - n)))
    rw [sumOpen_neg, sumOpen_add, hrefl_sq, neg_add, sumOpen_add] at hsum
    exact hsum
  · -- Upper bound: C(d, N) ≤ E(d, N)
    apply le_of_add_self_le
    have hsum : le (sumOpen (fun n => add (mul (d n) (d (N - n))) (mul (d n) (d (N - n)))) N)
                   (sumOpen (fun n => add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n)))) N) :=
      sumOpen_le_sumOpen (fun n _ _ => two_mul_le_add_sq (d n) (d (N - n)))
    rw [sumOpen_add, sumOpen_add, hrefl_sq] at hsum
    exact hsum

/-- Direct convolution lower bound: `M_A(f, N) - E_A(f, N) ≤ C(f, N)`. -/
theorem l2_convolution_lower_bound (f A : Nat → R) (N : Nat) :
    le (sub (l2MainTerm f A N) (l2Error f A N)) (openConv f N) := by
  rw [exact_quadratic_decomposition f A N]
  have hcs := (reflection_cauchy_schwarz (fun n => sub (f n) (A n)) N).1
  exact add_le_add_left hcs (l2MainTerm f A N)

/-- Quantitative prime-pair margin lower bound:
    if `nonPrimeOpenConv f N ≤ PrimePow`, then
        `M_A(f, N) - E_A(f, N) - PrimePow ≤ primeOpenConv f N`. -/
theorem l2_prime_margin_lower_bound (f A : Nat → R) (N : Nat) (PrimePow : R)
    (hpp : le (nonPrimeOpenConv f N) PrimePow) :
    le (sub (sub (l2MainTerm f A N) (l2Error f A N)) PrimePow) (primeOpenConv f N) := by
  have h1 := l2_convolution_lower_bound f A N
  have h2 : le (sub (sub (l2MainTerm f A N) (l2Error f A N)) PrimePow)
               (sub (openConv f N) (nonPrimeOpenConv f N)) := by
    unfold sub
    exact add_le_add h1 (neg_le_neg hpp)
  rw [openConv_eq_add, add_sub_cancel] at h2
  exact h2

/-- Extracting `IsGoldbach N` from strict positivity of `primeOpenConv f N`. -/
theorem isGoldbach_of_primeOpenConv_pos (f : Nat → R) (N : Nat)
    (hpos : lt zero (primeOpenConv f N)) : IsGoldbach N := by
  rcases exists_pos_of_sumOpen_pos hpos with ⟨n, _, hnN, hterm⟩
  by_cases hp : (isPrimeBool n && isPrimeBool (N - n)) = true
  · rw [Bool.and_eq_true] at hp
    exact ⟨n, N - n, isPrime_of_isPrimeBool hp.1, isPrime_of_isPrimeBool hp.2, by omega⟩
  · have hf : (isPrimeBool n && isPrimeBool (N - n)) = false := by
      cases h : (isPrimeBool n && isPrimeBool (N - n))
      · rfl
      · exact False.elim (hp h)
    simp only [hf, Bool.false_eq_true, ↓reduceIte] at hterm
    exact False.elim (lt_irrefl zero hterm)

/-- **Exact L²-Approximation Positivity Law (Candidate Law 3 — with explicit `PrimePow` bound)**:
    Over ANY `OrderedCommRing R`, for ANY `f, A : Nat → R`, if
        `nonPrimeOpenConv f N ≤ PrimePow`
    and
        `E_A(f, N) + PrimePow < M_A(f, N)`,
    then `primeOpenConv f N > 0` and `IsGoldbach N` holds! -/
theorem isGoldbach_of_l2_approximation (f A : Nat → R) (N : Nat) (PrimePow : R)
    (hpp : le (nonPrimeOpenConv f N) PrimePow)
    (hdom : lt (add (l2Error f A N) PrimePow) (l2MainTerm f A N)) :
    lt zero (primeOpenConv f N) ∧ IsGoldbach N := by
  have hmargin := l2_prime_margin_lower_bound f A N PrimePow hpp
  have hsub_pos : lt zero (sub (l2MainTerm f A N) (add (l2Error f A N) PrimePow)) :=
    sub_pos_of_lt hdom
  have heq : sub (l2MainTerm f A N) (add (l2Error f A N) PrimePow) =
      sub (sub (l2MainTerm f A N) (l2Error f A N)) PrimePow := by
    unfold sub
    rw [neg_add, add_assoc]
  rw [heq] at hsub_pos
  have hpos : lt zero (primeOpenConv f N) := lt_of_lt_of_le hsub_pos hmargin
  exact ⟨hpos, isGoldbach_of_primeOpenConv_pos f N hpos⟩

/-- Direct form of Candidate Law 3 without an intermediate `PrimePow` bound:
    `∑_{n=1}^{N-1} (f(n) - A(n))² + nonPrimeOpenConv f N < M_A(f, N) → IsGoldbach N`. -/
theorem isGoldbach_of_l2_approximation_exact (f A : Nat → R) (N : Nat)
    (hdom : lt (add (l2Error f A N) (nonPrimeOpenConv f N)) (l2MainTerm f A N)) :
    lt zero (primeOpenConv f N) ∧ IsGoldbach N :=
  isGoldbach_of_l2_approximation f A N (nonPrimeOpenConv f N) (le_refl _) hdom

/-! ### 4. Weighted L²-Positivity Laws (Multiplicative & Symmetric Kernel Weights) -/

/-- **Weighted L²-Positivity Law (Form I — Multiplicative Weight `w · f`)**:
    For ANY non-negative weight `w : Nat → R` multiplying `f` (e.g., smooth bump / Selberg
    cutoff), if `f_w(n) = w(n) · f(n)` satisfies
        `E_A(f_w, N) + PrimePow < M_A(f_w, N)` with `nonPrimeOpenConv f_w N ≤ PrimePow`,
    then `primeOpenConv f_w N > 0` and `IsGoldbach N` holds! -/
theorem isGoldbach_of_weighted_l2_positivity (w f A : Nat → R) (N : Nat) (PrimePow : R)
    (_hw_nonneg : ∀ n, 1 ≤ n → n < N → le zero (w n))
    (hpp : le (nonPrimeOpenConv (fun n => mul (w n) (f n)) N) PrimePow)
    (hdom : lt (add (l2Error (fun n => mul (w n) (f n)) A N) PrimePow)
               (l2MainTerm (fun n => mul (w n) (f n)) A N)) :
    lt zero (primeOpenConv (fun n => mul (w n) (f n)) N) ∧ IsGoldbach N :=
  isGoldbach_of_l2_approximation (fun n => mul (w n) (f n)) A N PrimePow hpp hdom

/-- Weighted open-interval convolution `∑_{n=1}^{N-1} w(n) f(n) f(N - n)`. -/
def weightedOpenConv (w f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => mul (w n) (mul (f n) (f (N - n)))) N

/-- Prime-pair portion of the kernel-weighted convolution. -/
def primeWeightedOpenConv (w f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n =>
    if isPrimeBool n && isPrimeBool (N - n) then mul (w n) (mul (f n) (f (N - n))) else zero) N

/-- Non-prime-pair portion of the kernel-weighted convolution. -/
def nonPrimeWeightedOpenConv (w f : Nat → R) (N : Nat) : R :=
  sumOpen (fun n =>
    if isPrimeBool n && isPrimeBool (N - n) then zero else mul (w n) (mul (f n) (f (N - n)))) N

theorem weightedOpenConv_eq_add (w f : Nat → R) (N : Nat) :
    weightedOpenConv w f N = add (primeWeightedOpenConv w f N) (nonPrimeWeightedOpenConv w f N) := by
  unfold weightedOpenConv primeWeightedOpenConv nonPrimeWeightedOpenConv
  rw [← sumOpen_add]
  apply sumOpen_congr
  intro n _ _
  cases (isPrimeBool n && isPrimeBool (N - n)) <;> simp [zero_add, add_zero]

/-- Kernel-weighted L² main term:
    `M_{w,A}(f, N) := 2 ∑_{n=1}^{N-1} w(n) f(n) A(N - n) - ∑_{n=1}^{N-1} w(n) A(n) A(N - n)`. -/
def weightedL2MainTerm (w f A : Nat → R) (N : Nat) : R :=
  sub (mul (add one one) (sumOpen (fun n => mul (w n) (mul (f n) (A (N - n)))) N))
      (sumOpen (fun n => mul (w n) (mul (A n) (A (N - n)))) N)

/-- Kernel-weighted L² residual: `∑_{n=1}^{N-1} w(n) (f(n) - A(n)) (f(N - n) - A(N - n))`. -/
def weightedL2Residual (w f A : Nat → R) (N : Nat) : R :=
  weightedOpenConv w (fun n => sub (f n) (A n)) N

/-- Kernel-weighted L² energy: `E_w(d, N) := ∑_{n=1}^{N-1} w(n) d(n)²`. -/
def weightedL2Energy (w d : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => mul (w n) (mul (d n) (d n))) N

/-- Kernel-weighted L² error: `E_{w,A}(f, N) := ∑_{n=1}^{N-1} w(n) (f(n) - A(n))²`. -/
def weightedL2Error (w f A : Nat → R) (N : Nat) : R :=
  weightedL2Energy w (fun n => sub (f n) (A n)) N

/-- **Exact Symmetric-Weight Quadratic Decomposition**:
    For ANY symmetric weight `w(N - n) = w(n)` on `{1, ..., N - 1}` and ANY `f, A : Nat → R`,
        `∑ w(n) f(n) f(N - n) = M_{w,A}(f, N) + ∑ w(n) (f(n) - A(n)) (f(N - n) - A(N - n))`. -/
theorem exact_weighted_quadratic_decomposition (w f A : Nat → R) (N : Nat)
    (hsym : ∀ n, 1 ≤ n → n < N → w (N - n) = w n) :
    weightedOpenConv w f N = add (weightedL2MainTerm w f A N) (weightedL2Residual w f A N) := by
  unfold weightedOpenConv weightedL2MainTerm weightedL2Residual
  have hpoint :
      sumOpen (fun n => mul (w n) (mul (f n) (f (N - n)))) N =
      sumOpen (fun n =>
        add (sub (add (mul (w n) (mul (f n) (A (N - n)))) (mul (w n) (mul (A n) (f (N - n)))))
                 (mul (w n) (mul (A n) (A (N - n)))))
            (mul (w n) (mul (sub (f n) (A n)) (sub (f (N - n)) (A (N - n)))))) N := by
    apply sumOpen_congr
    intro n _ _
    have hq := quadratic_decomp_pointwise (f n) (f (N - n)) (A n) (A (N - n))
    rw [hq, left_distrib, mul_sub, left_distrib]
  rw [hpoint, sumOpen_add, sumOpen_sub, sumOpen_add]
  have hrefl :
      sumOpen (fun n => mul (w n) (mul (A n) (f (N - n)))) N =
      sumOpen (fun n => mul (w n) (mul (f n) (A (N - n)))) N := by
    rw [← sumOpen_reflect (fun n => mul (w n) (mul (A n) (f (N - n)))) N]
    apply sumOpen_congr
    intro n hn1 hnN
    have hinv : N - (N - n) = n := by omega
    rw [hinv, hsym n hn1 hnN, mul_comm (A (N - n)) (f n)]
  rw [hrefl, right_distrib, one_mul]
  rfl

/-- **Weighted Reflection Cauchy–Schwarz Lemma**:
    For ANY non-negative symmetric weight `w(n) = w(N - n) ≥ 0` on `{1, ..., N - 1}`:
        `|∑_{n=1}^{N-1} w(n) d(n) d(N - n)| ≤ ∑_{n=1}^{N-1} w(n) d(n)²`. -/
theorem weighted_reflection_cauchy_schwarz (w d : Nat → R) (N : Nat)
    (hnonneg : ∀ n, 1 ≤ n → n < N → le zero (w n))
    (hsym : ∀ n, 1 ≤ n → n < N → w (N - n) = w n) :
    AbsLe (weightedOpenConv w d N) (weightedL2Energy w d N) := by
  have hrefl_sq :
      sumOpen (fun n => mul (w n) (mul (d (N - n)) (d (N - n)))) N = weightedL2Energy w d N := by
    unfold weightedL2Energy
    rw [← sumOpen_reflect (fun n => mul (w n) (mul (d n) (d n))) N]
    apply sumOpen_congr
    intro n hn1 hnN
    rw [hsym n hn1 hnN]
  constructor
  · apply le_of_add_self_le
    have hsum :
        le (sumOpen (fun n => mul (w n) (neg (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n)))))) N)
           (sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N) :=
      sumOpen_le_sumOpen (fun n hn1 hnN =>
        mul_le_mul_of_nonneg_left (neg_add_sq_le_two_mul (d n) (d (N - n))) (hnonneg n hn1 hnN))
    have hlhs :
        sumOpen (fun n => mul (w n) (neg (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n)))))) N =
        add (neg (weightedL2Energy w d N)) (neg (weightedL2Energy w d N)) := by
      have hcongr :
          sumOpen (fun n => mul (w n) (neg (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n)))))) N =
          sumOpen (fun n => neg (add (mul (w n) (mul (d n) (d n)))
                                     (mul (w n) (mul (d (N - n)) (d (N - n)))))) N := by
        apply sumOpen_congr
        intro n _ _
        rw [mul_neg, left_distrib]
      rw [hcongr, sumOpen_neg, sumOpen_add, hrefl_sq, neg_add]
      rfl
    have hrhs :
        sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N =
        add (weightedOpenConv w d N) (weightedOpenConv w d N) := by
      have hcongr :
          sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N =
          sumOpen (fun n => add (mul (w n) (mul (d n) (d (N - n))))
                                (mul (w n) (mul (d n) (d (N - n))))) N := by
        apply sumOpen_congr
        intro n _ _
        rw [left_distrib]
      rw [hcongr, sumOpen_add]
      rfl
    rw [hlhs, hrhs] at hsum
    exact hsum
  · apply le_of_add_self_le
    have hsum :
        le (sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N)
           (sumOpen (fun n => mul (w n) (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n))))) N) :=
      sumOpen_le_sumOpen (fun n hn1 hnN =>
        mul_le_mul_of_nonneg_left (two_mul_le_add_sq (d n) (d (N - n))) (hnonneg n hn1 hnN))
    have hlhs :
        sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N =
        add (weightedOpenConv w d N) (weightedOpenConv w d N) := by
      have hcongr :
          sumOpen (fun n => mul (w n) (add (mul (d n) (d (N - n))) (mul (d n) (d (N - n))))) N =
          sumOpen (fun n => add (mul (w n) (mul (d n) (d (N - n))))
                                (mul (w n) (mul (d n) (d (N - n))))) N := by
        apply sumOpen_congr
        intro n _ _
        rw [left_distrib]
      rw [hcongr, sumOpen_add]
      rfl
    have hrhs :
        sumOpen (fun n => mul (w n) (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n))))) N =
        add (weightedL2Energy w d N) (weightedL2Energy w d N) := by
      have hcongr :
          sumOpen (fun n => mul (w n) (add (mul (d n) (d n)) (mul (d (N - n)) (d (N - n))))) N =
          sumOpen (fun n => add (mul (w n) (mul (d n) (d n)))
                                (mul (w n) (mul (d (N - n)) (d (N - n))))) N := by
        apply sumOpen_congr
        intro n _ _
        rw [left_distrib]
      rw [hcongr, sumOpen_add, hrefl_sq]
      rfl
    rw [hlhs, hrhs] at hsum
    exact hsum

/-- **Weighted L²-Positivity Law (Form II — Symmetric Non-Negative Kernel Weight `w`)**:
    For ANY non-negative symmetric weight `w(n) = w(N - n) ≥ 0` on `{1, ..., N - 1}` and ANY
    `f, A : Nat → R`, if `nonPrimeWeightedOpenConv w f N ≤ PrimePow` and
        `∑_{n=1}^{N-1} w(n) (f(n) - A(n))² + PrimePow < M_{w,A}(f, N)`,
    then `primeWeightedOpenConv w f N > 0` and `IsGoldbach N` holds! -/
theorem isGoldbach_of_symmetric_weighted_l2_positivity (w f A : Nat → R) (N : Nat) (PrimePow : R)
    (hnonneg : ∀ n, 1 ≤ n → n < N → le zero (w n))
    (hsym : ∀ n, 1 ≤ n → n < N → w (N - n) = w n)
    (hpp : le (nonPrimeWeightedOpenConv w f N) PrimePow)
    (hdom : lt (add (weightedL2Error w f A N) PrimePow) (weightedL2MainTerm w f A N)) :
    lt zero (primeWeightedOpenConv w f N) ∧ IsGoldbach N := by
  have hlower : le (sub (weightedL2MainTerm w f A N) (weightedL2Error w f A N))
      (weightedOpenConv w f N) := by
    rw [exact_weighted_quadratic_decomposition w f A N hsym]
    exact add_le_add_left
      (weighted_reflection_cauchy_schwarz w (fun n => sub (f n) (A n)) N hnonneg hsym).1
      (weightedL2MainTerm w f A N)
  have hmargin : le (sub (sub (weightedL2MainTerm w f A N) (weightedL2Error w f A N)) PrimePow)
      (primeWeightedOpenConv w f N) := by
    have h2 : le (sub (sub (weightedL2MainTerm w f A N) (weightedL2Error w f A N)) PrimePow)
                 (sub (weightedOpenConv w f N) (nonPrimeWeightedOpenConv w f N)) := by
      unfold sub
      exact add_le_add hlower (neg_le_neg hpp)
    rw [weightedOpenConv_eq_add, add_sub_cancel] at h2
    exact h2
  have hsub_pos : lt zero (sub (weightedL2MainTerm w f A N) (add (weightedL2Error w f A N) PrimePow)) :=
    sub_pos_of_lt hdom
  have heq : sub (weightedL2MainTerm w f A N) (add (weightedL2Error w f A N) PrimePow) =
      sub (sub (weightedL2MainTerm w f A N) (weightedL2Error w f A N)) PrimePow := by
    unfold sub
    rw [neg_add, add_assoc]
  rw [heq] at hsub_pos
  have hpos : lt zero (primeWeightedOpenConv w f N) := lt_of_lt_of_le hsub_pos hmargin
  refine ⟨hpos, ?_⟩
  rcases exists_pos_of_sumOpen_pos hpos with ⟨n, _, hnN, hterm⟩
  by_cases hp : (isPrimeBool n && isPrimeBool (N - n)) = true
  · rw [Bool.and_eq_true] at hp
    exact ⟨n, N - n, isPrime_of_isPrimeBool hp.1, isPrime_of_isPrimeBool hp.2, by omega⟩
  · have hf : (isPrimeBool n && isPrimeBool (N - n)) = false := by
      cases h : (isPrimeBool n && isPrimeBool (N - n))
      · rfl
      · exact False.elim (hp h)
    simp only [hf, Bool.false_eq_true, ↓reduceIte] at hterm
    exact False.elim (lt_irrefl zero hterm)

end OrderedCommRing

/-! ### 5. Master `StrongGoldbach` Bridges Wired to `goldbach_lt_kernel` (`N₀ = 100,001`) -/

/-- **Conditional Master Theorem (Candidate Law 3 — General L²-Approximation Bridge)**:
    Combining bounded verification for even `4 ≤ N < N0` with an asymptotic family of
    functions `f N` and approximants `A N` satisfying the L² positivity law
        `E_A(f_N, N) + PrimePow(N) < M_A(f_N, N)`
    for all even `N ≥ N0` yields `StrongGoldbach`. -/
theorem strongGoldbach_of_l2_approximation {R : Type} [OrderedCommRing R]
    (N0 : Nat)
    (f A : Nat → Nat → R)
    (PrimePow : Nat → R)
    (hbound : ∀ N, 4 ≤ N → N < N0 → N % 2 = 0 → IsGoldbach N)
    (hpp : ∀ N, N ≥ N0 → N % 2 = 0 → le (nonPrimeOpenConv (f N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ N0 → N % 2 = 0 →
      lt (add (l2Error (f N) (A N) N) (PrimePow N)) (l2MainTerm (f N) (A N) N)) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < N0
  · exact hbound N hN4 hlt heven
  · exact (isGoldbach_of_l2_approximation (f N) (A N) N (PrimePow N)
      (hpp N (by omega) heven) (hdom N (by omega) heven)).2

/-- **Pure-Kernel Pre-Wired L²-Approximation Master Theorem (`N₀ = 100,001`)**:
    Wires Candidate Law 3 directly to our 100% pure-kernel bounded verification
    `goldbach_lt_kernel` (`B_kernel = 100,000`, ZERO `native_decide`). -/
theorem strongGoldbach_of_l2_approximation_from_100k_kernel {R : Type} [OrderedCommRing R]
    (f A : Nat → Nat → R)
    (PrimePow : Nat → R)
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → le (nonPrimeOpenConv (f N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      lt (add (l2Error (f N) (A N) N) (PrimePow N)) (l2MainTerm (f N) (A N) N)) :
    StrongGoldbach :=
  strongGoldbach_of_l2_approximation (B_kernel + 1) f A PrimePow goldbach_lt_kernel hpp hdom

/-- **Pure-Kernel Pre-Wired Weighted L²-Positivity Master Theorem (Form I, `N₀ = 100,001`)**:
    Applies Candidate Law 3 to `w(N, n) · f(N, n)` with non-negative weight `w`. -/
theorem strongGoldbach_of_weighted_l2_from_100k_kernel {R : Type} [OrderedCommRing R]
    (w f A : Nat → Nat → R)
    (PrimePow : Nat → R)
    (hw_nonneg : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → ∀ n, 1 ≤ n → n < N → le zero (w N n))
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      le (nonPrimeOpenConv (fun n => mul (w N n) (f N n)) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      lt (add (l2Error (fun n => mul (w N n) (f N n)) (A N) N) (PrimePow N))
         (l2MainTerm (fun n => mul (w N n) (f N n)) (A N) N)) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < B_kernel + 1
  · exact goldbach_lt_kernel N hN4 hlt heven
  · exact (isGoldbach_of_weighted_l2_positivity (w N) (f N) (A N) N (PrimePow N)
      (hw_nonneg N (by omega) heven) (hpp N (by omega) heven) (hdom N (by omega) heven)).2

/-- **Pure-Kernel Pre-Wired Symmetric-Kernel Weighted L² Master Theorem (Form II, `N₀ = 100,001`)**:
    Uses a non-negative symmetric kernel weight `w(N, N - n) = w(N, n) ≥ 0` inside the
    L² energy `∑ w(N, n) (f(N, n) - A(N, n))²`. -/
theorem strongGoldbach_of_symmetric_weighted_l2_from_100k_kernel {R : Type} [OrderedCommRing R]
    (w f A : Nat → Nat → R)
    (PrimePow : Nat → R)
    (hw_nonneg : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → ∀ n, 1 ≤ n → n < N → le zero (w N n))
    (hw_sym : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → ∀ n, 1 ≤ n → n < N → w N (N - n) = w N n)
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      le (nonPrimeWeightedOpenConv (w N) (f N) N) (PrimePow N))
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      lt (add (weightedL2Error (w N) (f N) (A N) N) (PrimePow N))
         (weightedL2MainTerm (w N) (f N) (A N) N)) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < B_kernel + 1
  · exact goldbach_lt_kernel N hN4 hlt heven
  · exact (isGoldbach_of_symmetric_weighted_l2_positivity (w N) (f N) (A N) N (PrimePow N)
      (hw_nonneg N (by omega) heven) (hw_sym N (by omega) heven)
      (hpp N (by omega) heven) (hdom N (by omega) heven)).2

/-- Concrete `Int` specialization of the kernel-certified Candidate Law 3 Master Theorem. -/
theorem strongGoldbach_of_l2_approximation_int_from_100k_kernel
    (f A : Nat → Nat → Int)
    (PrimePow : Nat → Int)
    (hpp : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 → nonPrimeOpenConv (R := Int) (f N) N ≤ PrimePow N)
    (hdom : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      l2Error (R := Int) (f N) (A N) N + PrimePow N < l2MainTerm (R := Int) (f N) (A N) N) :
    StrongGoldbach :=
  strongGoldbach_of_l2_approximation_from_100k_kernel (R := Int) f A PrimePow hpp hdom

/-! ### 6. Concrete Non-Vacuity Verification over `Int` (`N = 16`, Imperfect Approximant `A ≠ f`) -/

/-- Concrete verified test of Candidate Law 3 at `N = 16` over `Int`:
    Let `f(n) = 2 · 1_prime(n)` and choose the strictly imperfect approximant
    `A(n) = 1` on odd primes `n ∈ {3, 5, 7, 11, 13}` and `0` elsewhere (missing `p = 2`
    completely and halving the amplitude on odd primes). Then:
      - `E_A(f, 16) = 2² + 5 · 1² = 9` (nonzero L² error!),
      - `M_A(f, 16) = 2 · 8 - 4 = 12`,
      - `R_A(f, 16) = 4` (satisfying `|R_A| = 4 ≤ 9 = E_A`),
      - `openConv f 16 = 16 = 12 + 4`,
      - `E_A + nonPrime = 9 + 0 < 12 = M_A`, directly certifying `IsGoldbach 16`! -/
theorem l2_positivity_16_concrete :
    let f : Nat → Int := fun n => if isPrimeBool n then 2 else 0
    let A : Nat → Int := fun n => if isPrimeBool n && decide (n % 2 = 1) then 1 else 0
    l2Error (R := Int) f A 16 = 9 ∧
    l2MainTerm (R := Int) f A 16 = 12 ∧
    l2Residual (R := Int) f A 16 = 4 ∧
    openConv (R := Int) f 16 = 16 ∧
    IsGoldbach 16 := by
  let f : Nat → Int := fun n => if isPrimeBool n then 2 else 0
  let A : Nat → Int := fun n => if isPrimeBool n && decide (n % 2 = 1) then 1 else 0
  have herr : l2Error (R := Int) f A 16 = 9 := by decide
  have hmain : l2MainTerm (R := Int) f A 16 = 12 := by decide
  have hres : l2Residual (R := Int) f A 16 = 4 := by decide
  have hconv : openConv (R := Int) f 16 = 16 := by decide
  have hnp : nonPrimeOpenConv (R := Int) f 16 = 0 := by decide
  have hgb : IsGoldbach 16 :=
    (isGoldbach_of_l2_approximation_exact (R := Int) f A 16 (by
      change l2Error (R := Int) f A 16 + nonPrimeOpenConv (R := Int) f 16 <
        l2MainTerm (R := Int) f A 16
      rw [herr, hnp, hmain]
      decide)).2
  exact ⟨herr, hmain, hres, hconv, hgb⟩

end GoldbachResearch
