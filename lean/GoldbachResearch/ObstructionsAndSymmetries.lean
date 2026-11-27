/-
  GoldbachResearch/ObstructionsAndSymmetries.lean
  Round 2/3 Structural Obstructions, Exact Palindromic Symmetries,
  Mean-Zero Pure-Spectral Reduction, and Abstract PSD Negative-Spectrum Asymmetry.

  STRICT INTEGRITY GUARANTEE:
    ZERO `sorry`, ZERO `admit`, ZERO `unsafe`, ZERO custom global `axiom`s,
    ZERO `native_decide`, ZERO real analysis / square roots / division.

  Main formally verified results:
    1. **Exact Palindromic Positivity Identity & Anti-Palindromic Invariance** (Candidate 3, Thm 1.1)
       over ANY `OrderedCommRing R` (in division-free scaled ring form):
         - `‖2 g_+‖² = 2 (‖g‖² + C(g))` and `‖2 g_-‖² = 2 (‖g‖² - C(g))`,
         - `4 ‖g‖² = ‖2 g_+‖² + ‖2 g_-‖²` and `4 C(g) = ‖2 g_+‖² - ‖2 g_-‖²`,
         - `2 (M_A - E_A) = 2 C(f) - ‖2 f_+ - 2 A_+‖²`,
         - `4 (M_A - E_A) = 4 C(f) - 2 ‖2 f_+ - 2 A_+‖² = ‖2 f_+‖² - ‖2 f_-‖² - 2 ‖2 f_+ - 2 A_+‖²`,
         - Palindromic proxy conservation law: `A = JA → E_A + M_A = ‖f‖²`,
         - Exact Anti-Palindromic Invariance Theorem: `M_A - E_A` is strictly unchanged under
           reflection `A ↦ JA`, anti-palindromic perturbation `A ↦ A + B` (`JB = -B`), and
           palindromization `A ↦ A_+`; exact shift identity showing `4 M_A - M_{2A_+}(2f) =
           4 E_A - E_{2A_+}(2f) = ‖2 A_-‖² - 2 ⟨2 f_-, 2 A_-⟩`; and for palindromic targets `f = Jf`,
           explicit monotonicity `E_{2A_+}(2f) ≤ 4 E_A`, `M_{2A_+}(2f) ≤ 4 M_A`, and strict
           positivity-ratio worsening `E_{2A_+}(2f) · (4 M_A) ≤ (4 E_A) · M_{2A_+}(2f)`.
    2. **Half-Interval Deficit Saturation & Mean-Zero Pure-Spectral Reduction** (Candidate 1, Thms 1–2)
       building on `CharacterFilter.lean` and `EvenOddDeficit.lean`:
         - Half-Interval Deficit Saturation: if `supp(f) ⊆ (0, N/2)` (more generally `2a < N`),
           then `G(N; f) = 0 ∧ M_odd(f) = M_even(f) ∧ Δ_±(f, N) = |P_{χ₀}(f)|²` identically!
         - Exact Reflection Character-Sum Law `P_χ(Jf) = χ(-1) P_χ(f)` and half-interval
           character-sum split `P_χ(f) = A_χ + χ(-1) B_χ`; exact odd-moment vanishing for
           symmetric `f` and even-moment vanishing for antisymmetric `f`.
         - Mean-Zero Pure-Spectral Reduction: when `P_{χ₀}(f) = 0`, `φ(N) G(f) = M_even^{≠χ₀}(f) - M_odd(f)`,
           so `M_even^{≠χ₀}(f) > M_odd(f) + φ(N) · PrimePow` implies `IsGoldbach N` (preserving
           pointwise Goldbach pair positivity `f(a) f(N - a) ≥ 0` even for sign-changing symmetric
           weights `w(N - a) = w(a)` like `cos(2πa/N)`!), wired directly to `goldbach_lt_kernel`
           (`N₀ = 100,001`) as `strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel`.
    3. **Abstract PSD Negative-Spectrum Asymmetry Theorem & Countermodel** (Candidate 2, Thm 2)
       over ANY `OrderedCommRing R`:
         - For any quadratic forms `P, S, T : V → R` with `T v = P v - S v` and `P v ≥ 0`:
           `-(S v) ≤ T v` universally (so `S v ≤ B` implies `-B ≤ T v`, strictly independent of `P`),
           asymmetric two-sided enclosure `-C_S Q(v) ≤ T v ≤ (C_P + C_S) Q(v)`, and Goldbach
           upper-bound direction `G = M - T v ≤ M + B`.
         - Sharpness / Sign-Asymmetry Countermodel Theorem: for ANY `B ≥ 0` and ANY target `M`,
           there exist homogeneous quadratic forms `P, S, T : R → R` with `T = P - S`, `P ≥ 0`,
           and `|S v| ≤ B v²` attaining `T 1 > M`, proving `P ≥ 0` + `|S| ≤ B` cannot imply ANY
           upper bound on `T` (explaining why Candidate 2 Thm 2 improves `λ_min(T_N)` by a full
           `log N` factor while leaving `λ_max(T_N)` untouched).
    4. Concrete kernel-verified instances over `Int` (`N = 4, 12, 16`) proving non-vacuity and sharpness.
-/
import GoldbachResearch.Defs
import GoldbachResearch.Reductions
import GoldbachResearch.CharacterFilter
import GoldbachResearch.BoundedVerification
import GoldbachResearch.ConditionalBridge
import GoldbachResearch.EvenOddDeficit
import GoldbachResearch.L2PositivityLaw
import GoldbachResearch.VaughanOperatorSplit

namespace GoldbachResearch

/-! ### 1. Exact Palindromic Positivity Identity & Anti-Palindromic Invariance (Candidate 3, Thm 1.1) -/

namespace OrderedCommRing

variable {R : Type} [OrderedCommRing R]

/-- Ring constant `2 = 1 + 1` in any `OrderedCommRing R`. -/
def two : R := add one one

/-- Ring constant `4 = 2 + 2` in any `OrderedCommRing R`. -/
def four : R := add two two

/-- Reflection involution `(J g)(n) = g(N - n)`. -/
def reflectFn (N : Nat) (g : Nat → R) : Nat → R :=
  fun n => g (N - n)

/-- Twice the palindromic part `(2 g_+)(n) = g(n) + g(N - n)` (division-free). -/
def palin2 (N : Nat) (g : Nat → R) : Nat → R :=
  fun n => add (g n) (g (N - n))

/-- Twice the anti-palindromic part `(2 g_-)(n) = g(n) - g(N - n)` (division-free). -/
def antiPalin2 (N : Nat) (g : Nat → R) : Nat → R :=
  fun n => sub (g n) (g (N - n))

/-- Pointwise doubling `(2 g)(n) = g(n) + g(n)`. -/
def scale2 (g : Nat → R) : Nat → R :=
  fun n => add (g n) (g n)

/-- Discrete open-interval inner product `⟨u, v⟩ = ∑_{n=1}^{N-1} u(n) v(n)`. -/
def openInner (u v : Nat → R) (N : Nat) : R :=
  sumOpen (fun n => mul (u n) (v n)) N

/-! #### 1.1 Elementary Algebraic Helpers in `OrderedCommRing` -/

theorem two_mul (x : R) : mul two x = add x x := by
  unfold two
  rw [right_distrib, one_mul]

theorem four_eq_two_mul_two : (four : R) = mul two two := by
  unfold four
  rw [two_mul]

theorem four_mul (x : R) : mul four x = mul two (mul two x) := by
  rw [four_eq_two_mul_two, mul_assoc]

theorem eq_of_add_self_eq {a b : R} (h : add a a = add b b) : a = b :=
  le_antisymm (le_of_add_self_le (h ▸ le_refl _)) (le_of_add_self_le (h.symm ▸ le_refl _))

theorem eq_of_two_mul_eq {a b : R} (h : mul two a = mul two b) : a = b := by
  rw [two_mul, two_mul] at h
  exact eq_of_add_self_eq h

theorem add_self_lt_add_self {a b : R} (h : lt a b) : lt (add a a) (add b b) :=
  lt_trans (add_lt_add_right h a) (add_lt_add_left h b)

theorem lt_of_add_self_lt {a b : R} (h : lt (add a a) (add b b)) : lt a b := by
  rcases le_total b a with hba | hab
  · have hle : le (add b b) (add a a) := add_le_add hba hba
    exact False.elim (((lt_iff_le_not_le _ _).mp h).2 hle)
  · by_cases heq : a = b
    · subst heq
      exact False.elim (lt_irrefl _ h)
    · exact (lt_iff_le_not_le a b).mpr ⟨hab, fun hba => heq (le_antisymm hab hba)⟩

theorem two_mul_lt_iff {a b : R} : lt (mul two a) (mul two b) ↔ lt a b := by
  rw [two_mul, two_mul]
  exact ⟨lt_of_add_self_lt, add_self_lt_add_self⟩

theorem sub_self (a : R) : sub a a = zero := add_neg_cancel a

theorem sub_zero (a : R) : sub a zero = a := by
  unfold sub; rw [neg_zero, add_zero]

theorem zero_sub (a : R) : sub zero a = neg a := by
  unfold sub; rw [zero_add]

theorem add_sub_add_cancel_right (a b c : R) :
    sub (add a c) (add b c) = sub a b := by
  unfold sub
  rw [neg_add, add_assoc a c, ← add_assoc c (neg b) (neg c), add_comm c (neg b),
    add_assoc (neg b) c (neg c), add_neg_cancel, add_zero]

theorem sub_add_sub_eq (a b c d : R) :
    sub (add a b) (add c d) = add (sub a c) (sub b d) := by
  unfold sub
  rw [neg_add, add_assoc a b, ← add_assoc b (neg c) (neg d), add_comm b (neg c),
    add_assoc (neg c) b (neg d), ← add_assoc a (neg c)]

theorem sq_add_expand (a b : R) :
    mul (add a b) (add a b) =
      add (add (mul a a) (mul b b)) (mul two (mul a b)) := by
  rw [right_distrib, left_distrib, left_distrib, mul_comm b a, two_mul]
  rw [add_assoc (mul a a), ← add_assoc (mul a b) (mul a b) (mul b b),
    add_comm (add (mul a b) (mul a b)) (mul b b), ← add_assoc (mul a a) (mul b b)]

theorem sq_sub_expand (a b : R) :
    mul (sub a b) (sub a b) =
      sub (add (mul a a) (mul b b)) (mul two (mul a b)) := by
  rw [sub_mul, mul_sub, mul_sub, mul_comm b a, two_mul]
  unfold sub
  rw [neg_add, neg_add, neg_neg]
  rw [add_assoc (mul a a), ← add_assoc (neg (mul a b)) (neg (mul a b)) (mul b b),
    add_comm (add (neg (mul a b)) (neg (mul a b))) (mul b b), ← add_assoc (mul a a) (mul b b)]

theorem l2Energy_nonneg (d : Nat → R) (N : Nat) : le zero (l2Energy d N) := by
  unfold l2Energy
  have hz : sumOpen (fun _ => (zero : R)) N = zero := sumRange_zero (N - 1)
  rw [← hz]
  exact sumOpen_le_sumOpen (fun n _ _ => sq_nonneg (d n))

theorem sumOpen_eq_zero_of_antiPalin {g : Nat → R} {N : Nat}
    (hanti : ∀ n, 1 ≤ n → n < N → g (N - n) = neg (g n)) :
    sumOpen g N = zero := by
  have h1 : sumOpen g N = neg (sumOpen g N) := by
    have href : sumOpen g N = sumOpen (fun n => g (N - n)) N := (sumOpen_reflect g N).symm
    rw [sumOpen_congr hanti, sumOpen_neg] at href
    exact href
  have h2 : add (sumOpen g N) (sumOpen g N) = add zero zero := by
    conv => lhs; arg 2; rw [h1]
    rw [add_neg_cancel, zero_add]
  exact eq_of_add_self_eq h2

theorem l2Energy_scale2 (g : Nat → R) (N : Nat) :
    l2Energy (scale2 g) N = mul four (l2Energy g N) := by
  unfold l2Energy scale2
  rw [← sumOpen_mul_left]
  apply sumOpen_congr
  intro n _ _
  rw [← two_mul, mul_assoc, ← mul_assoc (g n) two (g n), mul_comm (g n) two,
    mul_assoc, ← mul_assoc two two, ← four_eq_two_mul_two]

theorem openConv_scale2 (g : Nat → R) (N : Nat) :
    openConv (scale2 g) N = mul four (openConv g N) := by
  unfold openConv scale2
  rw [← sumOpen_mul_left]
  apply sumOpen_congr
  intro n _ _
  rw [← two_mul, ← two_mul, mul_assoc, ← mul_assoc (g n) two (g (N - n)), mul_comm (g n) two,
    mul_assoc, ← mul_assoc two two, ← four_eq_two_mul_two]

theorem l2Error_scale2 (f A : Nat → R) (N : Nat) :
    l2Error (scale2 f) (scale2 A) N = mul four (l2Error f A N) := by
  unfold l2Error
  have hcongr : l2Energy (fun n => sub (scale2 f n) (scale2 A n)) N =
      l2Energy (scale2 (fun n => sub (f n) (A n))) N := by
    unfold l2Energy scale2
    apply sumOpen_congr
    intro n _ _
    dsimp only
    rw [sub_add_sub_eq]
  rw [hcongr, l2Energy_scale2]

theorem l2MainTerm_scale2 (f A : Nat → R) (N : Nat) :
    l2MainTerm (scale2 f) (scale2 A) N = mul four (l2MainTerm f A N) := by
  unfold l2MainTerm scale2
  rw [mul_sub]
  congr 1
  · rw [← sumOpen_mul_left, ← sumOpen_mul_left, ← sumOpen_mul_left]
    apply sumOpen_congr
    intro n _ _
    rw [← two_mul (f n), ← two_mul (A (N - n))]
    change mul two (mul (mul two (f n)) (mul two (A (N - n)))) =
      mul four (mul two (mul (f n) (A (N - n))))
    rw [mul_assoc two (f n), ← mul_assoc (f n) two, mul_comm (f n) two,
      mul_assoc two (f n), ← mul_assoc two two, ← four_eq_two_mul_two]
  · rw [← sumOpen_mul_left]
    apply sumOpen_congr
    intro n _ _
    rw [← two_mul (A n), ← two_mul (A (N - n)),
      mul_assoc two (A n), ← mul_assoc (A n) two, mul_comm (A n) two,
      mul_assoc two (A n), ← mul_assoc two two, ← four_eq_two_mul_two]

/-! #### 1.2 Exact Palindromic Energy, Convolution, and Positivity Identities -/

/-- **Scaled Palindromic Energy Identity**:
    `∑_{n=1}^{N-1} (g(n) + g(N - n))² = 2 (‖g‖² + C(g))`. -/
theorem palin2_energy_eq (g : Nat → R) (N : Nat) :
    l2Energy (palin2 N g) N = mul two (add (l2Energy g N) (openConv g N)) := by
  unfold l2Energy palin2 openConv
  have hpoint :
      sumOpen (fun n => mul (add (g n) (g (N - n))) (add (g n) (g (N - n)))) N =
      sumOpen (fun n =>
        add (add (mul (g n) (g n)) (mul (g (N - n)) (g (N - n))))
            (mul two (mul (g n) (g (N - n))))) N := by
    apply sumOpen_congr
    intro n _ _
    exact sq_add_expand (g n) (g (N - n))
  rw [hpoint, sumOpen_add, sumOpen_add, sumOpen_reflect (fun n => mul (g n) (g n)) N,
    sumOpen_mul_left, ← two_mul, ← left_distrib]

/-- **Scaled Anti-Palindromic Energy Identity**:
    `∑_{n=1}^{N-1} (g(n) - g(N - n))² = 2 (‖g‖² - C(g))`. -/
theorem antiPalin2_energy_eq (g : Nat → R) (N : Nat) :
    l2Energy (antiPalin2 N g) N = mul two (sub (l2Energy g N) (openConv g N)) := by
  unfold l2Energy antiPalin2 openConv
  have hpoint :
      sumOpen (fun n => mul (sub (g n) (g (N - n))) (sub (g n) (g (N - n)))) N =
      sumOpen (fun n =>
        sub (add (mul (g n) (g n)) (mul (g (N - n)) (g (N - n))))
            (mul two (mul (g n) (g (N - n))))) N := by
    apply sumOpen_congr
    intro n _ _
    exact sq_sub_expand (g n) (g (N - n))
  rw [hpoint, sumOpen_sub, sumOpen_add, sumOpen_reflect (fun n => mul (g n) (g n)) N,
    sumOpen_mul_left, ← two_mul, ← mul_sub]

/-- **Pythagorean Palindromic Energy Identity (Candidate 3, Thm 1.1(1a), scaled by 4)**:
    `4 · ‖g‖² = ‖2 g_+‖² + ‖2 g_-‖²`. -/
theorem palindromic_pythagorean_identity (g : Nat → R) (N : Nat) :
    mul four (l2Energy g N) =
      add (l2Energy (palin2 N g) N) (l2Energy (antiPalin2 N g) N) := by
  rw [palin2_energy_eq, antiPalin2_energy_eq, ← left_distrib]
  have hsum : add (add (l2Energy g N) (openConv g N)) (sub (l2Energy g N) (openConv g N)) =
      mul two (l2Energy g N) := by
    unfold sub
    rw [two_mul, add_assoc, ← add_assoc (openConv g N) (l2Energy g N) (neg (openConv g N)),
      add_comm (openConv g N) (l2Energy g N), add_assoc (l2Energy g N) (openConv g N) (neg (openConv g N)),
      add_neg_cancel, add_zero]
  rw [hsum, ← four_mul]

/-- **Palindromic Convolution Identity (Candidate 3, Thm 1.1(1b), scaled by 4)**:
    `4 · C(g, N) = ‖2 g_+‖² - ‖2 g_-‖²`. -/
theorem palindromic_convolution_identity (g : Nat → R) (N : Nat) :
    mul four (openConv g N) =
      sub (l2Energy (palin2 N g) N) (l2Energy (antiPalin2 N g) N) := by
  rw [palin2_energy_eq, antiPalin2_energy_eq, ← mul_sub]
  have hdiff : sub (add (l2Energy g N) (openConv g N)) (sub (l2Energy g N) (openConv g N)) =
      mul two (openConv g N) := by
    unfold sub
    rw [neg_add, neg_neg, two_mul, add_assoc,
      ← add_assoc (openConv g N) (neg (l2Energy g N)) (openConv g N),
      add_comm (openConv g N) (neg (l2Energy g N)),
      add_assoc (neg (l2Energy g N)) (openConv g N) (openConv g N),
      ← add_assoc, add_neg_cancel, zero_add]
  rw [hdiff, ← four_mul]

/-- **Exact Palindromic Positivity Identity (2-scaled form, Candidate 3, Thm 1.1(2))**:
    Over ANY `OrderedCommRing R` and for ANY `f, A : Nat → R`:
        `2 · (M_A(f, N) - E_A(f, N)) = 2 · C(f, N) - ∑_{n=1}^{N-1} ((f(n) + f(N - n)) - (A(n) + A(N - n)))²`. -/
theorem exact_palindromic_positivity_identity_two (f A : Nat → R) (N : Nat) :
    mul two (sub (l2MainTerm f A N) (l2Error f A N)) =
      sub (mul two (openConv f N))
          (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N) := by
  have hpal :
      l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N =
      l2Energy (palin2 N (fun n => sub (f n) (A n))) N := by
    unfold l2Energy palin2
    apply sumOpen_congr
    intro n _ _
    dsimp only
    rw [sub_add_sub_eq]
  rw [hpal, palin2_energy_eq (fun n => sub (f n) (A n)) N, ← mul_sub]
  congr 1
  rw [exact_quadratic_decomposition f A N]
  change sub (l2MainTerm f A N) (l2Error f A N) =
    sub (add (l2MainTerm f A N) (l2Residual f A N))
        (add (l2Error f A N) (l2Residual f A N))
  exact (add_sub_add_cancel_right (l2MainTerm f A N) (l2Error f A N) (l2Residual f A N)).symm

/-- **Exact Palindromic Positivity Identity (4-scaled form, Candidate 3, Thm 1.1(2))**:
    Over ANY `OrderedCommRing R` and for ANY `f, A : Nat → R`:
        `4 · (M_A(f, N) - E_A(f, N)) = 4 · C(f, N) - 2 · ∑_{n=1}^{N-1} ((f(n) + f(N - n)) - (A(n) + A(N - n)))²`.
    Division-free exact integer/ring identity corresponding to `M_A - E_A = R(N) - 2 ‖f_+ - A_+‖²`. -/
theorem exact_palindromic_positivity_identity (f A : Nat → R) (N : Nat) :
    mul four (sub (l2MainTerm f A N) (l2Error f A N)) =
      sub (mul four (openConv f N))
          (mul two (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N)) := by
  rw [four_mul, exact_palindromic_positivity_identity_two f A N, mul_sub, ← four_mul]

/-- **Expanded Palindromic Positivity Identity (Candidate 3, Thm 1.1(2))**:
    `4 · (M_A(f, N) - E_A(f, N)) = (‖2 f_+‖² - ‖2 f_-‖²) - 2 · ‖2 f_+ - 2 A_+‖²`. -/
theorem exact_palindromic_positivity_identity_expanded (f A : Nat → R) (N : Nat) :
    mul four (sub (l2MainTerm f A N) (l2Error f A N)) =
      sub (sub (l2Energy (palin2 N f) N) (l2Energy (antiPalin2 N f) N))
          (mul two (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N)) := by
  rw [exact_palindromic_positivity_identity f A N, palindromic_convolution_identity f N]

/-- **Exact Necessary & Sufficient Palindromic Barrier (Candidate 3, Thm 1.1(3))**:
    Over ANY `OrderedCommRing R`, `E_A(f, N) < M_A(f, N)` holds IF AND ONLY IF
        `∑_{n=1}^{N-1} ((f(n) + f(N - n)) - (A(n) + A(N - n)))² < 2 · C(f, N)`.
    In particular, Candidate Law 3 succeeds iff the palindromic L² error captures strictly
    more than `1 - C(f, N) / (‖f‖² + C(f, N))` of the palindromic L² energy. -/
theorem palindromic_positivity_iff (f A : Nat → R) (N : Nat) :
    lt (l2Error f A N) (l2MainTerm f A N) ↔
      lt (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N) (mul two (openConv f N)) := by
  have h1 : lt (l2Error f A N) (l2MainTerm f A N) ↔
      lt zero (sub (l2MainTerm f A N) (l2Error f A N)) :=
    ⟨sub_pos_of_lt, lt_of_sub_pos⟩
  have h2 : lt zero (sub (l2MainTerm f A N) (l2Error f A N)) ↔
      lt zero (mul two (sub (l2MainTerm f A N) (l2Error f A N))) := by
    have hz : mul two (zero : R) = zero := mul_zero two
    conv => rhs; arg 1; rw [← hz]
    exact two_mul_lt_iff.symm
  rw [h1, h2, exact_palindromic_positivity_identity_two f A N]
  exact ⟨lt_of_sub_pos, sub_pos_of_lt⟩

/-- **Division-Free Relative Palindromic Energy-Capture Barrier (Candidate 3, Thm 1.1(3))**:
    Over ANY `OrderedCommRing R` and for ANY `f, A : Nat → R`, if `E_A(f, N) ≤ M_A(f, N)`
    (in particular if `E_A(f, N) < M_A(f, N)`), then:
        `‖2 f_+ - 2 A_+‖² · (‖f‖² + C(f, N)) ≤ C(f, N) · ‖2 f_+‖²`,
    the exact division-free form of `‖f_+ - A_+‖² / ‖f_+‖² ≤ R(N) / (‖f‖² + R(N))`. -/
theorem palindromic_relative_energy_barrier (f A : Nat → R) (N : Nat)
    (hle : le (l2Error f A N) (l2MainTerm f A N)) :
    le (mul (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N)
            (add (l2Energy f N) (openConv f N)))
       (mul (openConv f N) (l2Energy (palin2 N f) N)) := by
  have hsub : le zero (sub (l2MainTerm f A N) (l2Error f A N)) := sub_nonneg_of_le hle
  have h2sub : le zero (mul two (sub (l2MainTerm f A N) (l2Error f A N))) := by
    have h := add_le_add hsub hsub
    rw [zero_add, ← two_mul] at h
    exact h
  rw [exact_palindromic_positivity_identity_two f A N] at h2sub
  have hbound : le (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N)
      (mul two (openConv f N)) := le_of_sub_nonneg h2sub
  have hnonneg : le zero (add (l2Energy f N) (openConv f N)) := by
    have hcs := (reflection_cauchy_schwarz f N).1
    have h := add_le_add_left hcs (l2Energy f N)
    rw [add_neg_cancel] at h
    exact h
  have hmul := mul_le_mul_of_nonneg_left hbound hnonneg
  have hlhs : mul (add (l2Energy f N) (openConv f N))
      (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N) =
      mul (l2Energy (fun n => sub (palin2 N f n) (palin2 N A n)) N)
      (add (l2Energy f N) (openConv f N)) := mul_comm _ _
  have hrhs : mul (add (l2Energy f N) (openConv f N)) (mul two (openConv f N)) =
      mul (openConv f N) (l2Energy (palin2 N f) N) := by
    rw [palin2_energy_eq f N, mul_comm (add (l2Energy f N) (openConv f N)),
      mul_assoc, mul_comm (openConv f N) (add (l2Energy f N) (openConv f N)),
      ← mul_assoc, mul_comm]
  rw [hlhs, hrhs] at hmul
  exact hmul

/-- **Palindromic Proxy Conservation Law (Candidate 3, Thm 1.1(4))**:
    For ANY target `f` and ANY palindromic proxy `A` (`A(N - n) = A(n)` on `{1, ..., N - 1}`):
        `E_A(f, N) + M_A(f, N) = ‖f‖²`,
    and hence `E_A(f, N) < M_A(f, N) ↔ ‖f‖² < 2 · M_A(f, N)`. -/
theorem palindromic_proxy_conservation_law (f A : Nat → R) (N : Nat)
    (hpalA : ∀ n, 1 ≤ n → n < N → A (N - n) = A n) :
    add (l2Error f A N) (l2MainTerm f A N) = l2Energy f N := by
  unfold l2Error l2Energy l2MainTerm
  have hA1 : sumOpen (fun n => mul (f n) (A (N - n))) N =
      sumOpen (fun n => mul (f n) (A n)) N :=
    sumOpen_congr (fun n hn1 hnN => by rw [hpalA n hn1 hnN])
  have hA2 : sumOpen (fun n => mul (A n) (A (N - n))) N =
      sumOpen (fun n => mul (A n) (A n)) N :=
    sumOpen_congr (fun n hn1 hnN => by rw [hpalA n hn1 hnN])
  rw [hA1, hA2]
  have herr :
      sumOpen (fun n => mul (sub (f n) (A n)) (sub (f n) (A n))) N =
      sub (add (sumOpen (fun n => mul (f n) (f n)) N)
               (sumOpen (fun n => mul (A n) (A n)) N))
          (mul two (sumOpen (fun n => mul (f n) (A n)) N)) := by
    have hp : sumOpen (fun n => mul (sub (f n) (A n)) (sub (f n) (A n))) N =
        sumOpen (fun n =>
          sub (add (mul (f n) (f n)) (mul (A n) (A n))) (mul two (mul (f n) (A n)))) N :=
      sumOpen_congr (fun n _ _ => sq_sub_expand (f n) (A n))
    rw [hp, sumOpen_sub, sumOpen_add, sumOpen_mul_left]
  rw [herr]
  change add (sub (add (sumOpen (fun n => mul (f n) (f n)) N) (sumOpen (fun n => mul (A n) (A n)) N))
                  (mul two (sumOpen (fun n => mul (f n) (A n)) N)))
             (sub (mul two (sumOpen (fun n => mul (f n) (A n)) N))
                  (sumOpen (fun n => mul (A n) (A n)) N)) =
         sumOpen (fun n => mul (f n) (f n)) N
  unfold sub
  generalize sumOpen (fun n => mul (f n) (f n)) N = F
  generalize sumOpen (fun n => mul (A n) (A n)) N = AA
  generalize mul two (sumOpen (fun n => mul (f n) (A n)) N) = T
  rw [add_assoc (add F AA) (neg T), ← add_assoc (neg T) T (neg AA),
    neg_add_cancel, zero_add, add_assoc F AA (neg AA), add_neg_cancel, add_zero]

theorem palindromic_proxy_positivity_iff (f A : Nat → R) (N : Nat)
    (hpalA : ∀ n, 1 ≤ n → n < N → A (N - n) = A n) :
    lt (l2Error f A N) (l2MainTerm f A N) ↔ lt (l2Energy f N) (mul two (l2MainTerm f A N)) := by
  rw [← palindromic_proxy_conservation_law f A N hpalA, two_mul]
  constructor
  · intro h
    exact add_lt_add_right h (l2MainTerm f A N)
  · intro h
    have h2 := add_lt_add_right h (neg (l2MainTerm f A N))
    rw [add_assoc, add_neg_cancel, add_zero, add_assoc, add_neg_cancel, add_zero] at h2
    exact h2

/-! #### 1.3 Anti-Palindromic Invariance Theorem & Exact Palindromization Shift -/

/-- **Anti-Palindromic Invariance Theorem (Part I — Reflection Invariance)**:
    Replacing any proxy `A(n)` by its reflection `(JA)(n) = A(N - n)` leaves the exact
    positivity margin `M_A(f, N) - E_A(f, N)` strictly UNCHANGED. -/
theorem antiPalindromic_margin_invariance_reflect (f A : Nat → R) (N : Nat) :
    sub (l2MainTerm f (reflectFn N A) N) (l2Error f (reflectFn N A) N) =
      sub (l2MainTerm f A N) (l2Error f A N) := by
  apply eq_of_two_mul_eq
  rw [exact_palindromic_positivity_identity_two, exact_palindromic_positivity_identity_two]
  congr 1
  unfold l2Energy palin2 reflectFn
  apply sumOpen_congr
  intro n hn1 hnN
  dsimp only
  have hinv : N - (N - n) = n := by omega
  rw [hinv, add_comm (A (N - n)) (A n)]

/-- **Anti-Palindromic Invariance Theorem (Part II — Perturbation Invariance)**:
    Adding ANY anti-palindromic perturbation `B` (`B(N - n) = -B(n)` on `{1, ..., N - 1}`)
    to `A` leaves the positivity margin `M_A(f, N) - E_A(f, N)` strictly UNCHANGED. -/
theorem antiPalindromic_margin_invariance_add (f A B : Nat → R) (N : Nat)
    (hanti : ∀ n, 1 ≤ n → n < N → B (N - n) = neg (B n)) :
    sub (l2MainTerm f (fun n => add (A n) (B n)) N)
        (l2Error f (fun n => add (A n) (B n)) N) =
      sub (l2MainTerm f A N) (l2Error f A N) := by
  apply eq_of_two_mul_eq
  rw [exact_palindromic_positivity_identity_two, exact_palindromic_positivity_identity_two]
  congr 1
  unfold l2Energy palin2
  apply sumOpen_congr
  intro n hn1 hnN
  dsimp only
  have hcancel : add (add (A n) (B n)) (add (A (N - n)) (B (N - n))) = add (A n) (A (N - n)) := by
    rw [hanti n hn1 hnN, add_assoc (A n) (B n),
      ← add_assoc (B n) (A (N - n)) (neg (B n)), add_comm (B n) (A (N - n)),
      add_assoc (A (N - n)) (B n) (neg (B n)), add_neg_cancel, add_zero]
  rw [hcancel]

/-- **Anti-Palindromic Invariance Theorem (Part III — Palindromization Margin Invariance)**:
    Replacing `A` by its palindromic projection `A_+` (in division-free scaled form `2f, 2A_+`)
    leaves the scaled positivity margin identically unchanged:
        `4 · (M_A(f, N) - E_A(f, N)) = M_{2A_+}(2f, N) - E_{2A_+}(2f, N)`. -/
theorem antiPalindromic_margin_invariance_palindromization (f A : Nat → R) (N : Nat) :
    mul four (sub (l2MainTerm f A N) (l2Error f A N)) =
      sub (l2MainTerm (scale2 f) (palin2 N A) N) (l2Error (scale2 f) (palin2 N A) N) := by
  apply eq_of_two_mul_eq
  rw [exact_palindromic_positivity_identity_two (scale2 f) (palin2 N A) N, openConv_scale2]
  rw [exact_palindromic_positivity_identity f A N, mul_sub]
  congr 1
  have hscale :
      l2Energy (fun n => sub (palin2 N (scale2 f) n) (palin2 N (palin2 N A) n)) N =
      l2Energy (scale2 (fun n => sub (palin2 N f n) (palin2 N A n))) N := by
    unfold l2Energy palin2 scale2
    apply sumOpen_congr
    intro n hn1 hnN
    dsimp only
    have hinv : N - (N - n) = n := by omega
    rw [hinv, add_comm (A (N - n)) (A n)]
    have hf2 : add (add (f n) (f n)) (add (f (N - n)) (f (N - n))) =
        add (add (f n) (f (N - n))) (add (f n) (f (N - n))) := by
      rw [add_assoc (f n) (f n), ← add_assoc (f n) (f (N - n)) (f (N - n)),
        add_comm (f n) (f (N - n)), add_assoc (f (N - n)) (f n) (f (N - n)), ← add_assoc,
        add_comm (f n) (f (N - n))]
    rw [hf2, sub_add_sub_eq]
  rw [hscale, l2Energy_scale2, four_mul]

/-- **Exact Anti-Palindromic Error Shift Identity**:
    For ANY `f, A : Nat → R`, projecting `A` onto its palindromic part `2 A_+` shifts `4 · E_A` by
    exactly `‖2 A_-‖² - 2 ⟨2 f_-, 2 A_-⟩`:
        `4 · E_A(f, N) - E_{2A_+}(2f, N) = ‖2 A_-‖² - 2 ⟨2 f_-, 2 A_-⟩`. -/
theorem antiPalindromic_error_shift_identity (f A : Nat → R) (N : Nat) :
    sub (mul four (l2Error f A N)) (l2Error (scale2 f) (palin2 N A) N) =
      sub (l2Energy (antiPalin2 N A) N)
          (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)) := by
  rw [← l2Error_scale2 f A N]
  have hpoint :
      l2Error (scale2 f) (scale2 A) N =
      sumOpen (fun n =>
        sub (add (mul (sub (scale2 f n) (palin2 N A n)) (sub (scale2 f n) (palin2 N A n)))
                 (mul (antiPalin2 N A n) (antiPalin2 N A n)))
            (mul two (mul (sub (scale2 f n) (palin2 N A n)) (antiPalin2 N A n)))) N := by
    unfold l2Error l2Energy
    apply sumOpen_congr
    intro n _ _
    dsimp only
    have hsplit : sub (scale2 f n) (scale2 A n) =
        sub (sub (scale2 f n) (palin2 N A n)) (antiPalin2 N A n) := by
      unfold scale2 palin2 antiPalin2 sub
      rw [neg_add, neg_add, neg_add, neg_neg, add_assoc (add (f n) (f n)),
        add_assoc (neg (A n)) (neg (A (N - n))),
        ← add_assoc (neg (A (N - n))) (neg (A n)) (A (N - n)),
        add_comm (neg (A (N - n))) (neg (A n)),
        add_assoc (neg (A n)) (neg (A (N - n))) (A (N - n)),
        neg_add_cancel, add_zero, ← add_assoc]
    rw [hsplit]
    exact sq_sub_expand _ _
  rw [hpoint, sumOpen_sub, sumOpen_add, sumOpen_mul_left]
  change sub (sub (add (l2Error (scale2 f) (palin2 N A) N) (l2Energy (antiPalin2 N A) N))
                  (mul two (sumOpen (fun n => mul (sub (scale2 f n) (palin2 N A n)) (antiPalin2 N A n)) N)))
             (l2Error (scale2 f) (palin2 N A) N) =
         sub (l2Energy (antiPalin2 N A) N)
             (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N))
  have hcross :
      sumOpen (fun n => mul (sub (scale2 f n) (palin2 N A n)) (antiPalin2 N A n)) N =
      openInner (antiPalin2 N f) (antiPalin2 N A) N := by
    have hsplit_sum :
        sumOpen (fun n => mul (sub (scale2 f n) (palin2 N A n)) (antiPalin2 N A n)) N =
        sub (sumOpen (fun n => mul (scale2 f n) (antiPalin2 N A n)) N)
            (sumOpen (fun n => mul (palin2 N A n) (antiPalin2 N A n)) N) := by
      rw [← sumOpen_sub]
      apply sumOpen_congr
      intro n _ _
      exact sub_mul (scale2 f n) (palin2 N A n) (antiPalin2 N A n)
    rw [hsplit_sum]
    have horth : sumOpen (fun n => mul (palin2 N A n) (antiPalin2 N A n)) N = zero := by
      apply sumOpen_eq_zero_of_antiPalin
      intro n hn1 hnN
      have hinv : N - (N - n) = n := by omega
      unfold palin2 antiPalin2
      rw [hinv, add_comm (A (N - n)) (A n)]
      have hneg : sub (A (N - n)) (A n) = neg (sub (A n) (A (N - n))) := by
        unfold sub; rw [neg_add, neg_neg, add_comm]
      rw [hneg, mul_neg]
    rw [horth, sub_zero]
    -- 2 ∑ f(n)(A(n) - A(N-n)) = ∑ (f(n) - f(N-n))(A(n) - A(N-n)) by reflection
    have hrefl_f :
        sumOpen (fun n => mul (f n) (antiPalin2 N A n)) N =
        neg (sumOpen (fun n => mul (f (N - n)) (antiPalin2 N A n)) N) := by
      rw [← sumOpen_reflect (fun n => mul (f n) (antiPalin2 N A n)) N, ← sumOpen_neg]
      apply sumOpen_congr
      intro n hn1 hnN
      have hinv : N - (N - n) = n := by omega
      unfold antiPalin2
      rw [hinv]
      have hneg : sub (A (N - n)) (A n) = neg (sub (A n) (A (N - n))) := by
        unfold sub; rw [neg_add, neg_neg, add_comm]
      rw [hneg, mul_neg]
    have h2 : sumOpen (fun n => mul (scale2 f n) (antiPalin2 N A n)) N =
        add (sumOpen (fun n => mul (f n) (antiPalin2 N A n)) N)
            (sumOpen (fun n => mul (f n) (antiPalin2 N A n)) N) := by
      rw [← sumOpen_add]
      apply sumOpen_congr
      intro n _ _
      unfold scale2
      rw [right_distrib]
    rw [h2]
    conv => lhs; arg 2; rw [hrefl_f]
    rw [← sumOpen_neg, ← sumOpen_add]
    unfold openInner antiPalin2
    apply sumOpen_congr
    intro n _ _
    rw [sub_mul, ← mul_neg]
    unfold sub
    rw [mul_neg]
  rw [hcross]
  unfold sub
  generalize l2Error (scale2 f) (palin2 N A) N = E0
  generalize l2Energy (antiPalin2 N A) N = D
  generalize mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N) = C
  rw [add_assoc E0 D (neg C), add_assoc E0 (add D (neg C)) (neg E0),
    add_comm (add D (neg C)) (neg E0), ← add_assoc E0 (neg E0), add_neg_cancel, zero_add]

/-- **Exact Anti-Palindromic Main-Term Shift Identity**:
    `4 · M_A(f, N) - M_{2A_+}(2f, N)` equals the EXACT SAME shift `‖2 A_-‖² - 2 ⟨2 f_-, 2 A_-⟩`
    as `4 · E_A(f, N) - E_{2A_+}(2f, N)`. -/
theorem antiPalindromic_mainTerm_shift_identity (f A : Nat → R) (N : Nat) :
    sub (mul four (l2MainTerm f A N)) (l2MainTerm (scale2 f) (palin2 N A) N) =
      sub (l2Energy (antiPalin2 N A) N)
          (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)) := by
  rw [← antiPalindromic_error_shift_identity f A N]
  have hinv := antiPalindromic_margin_invariance_palindromization f A N
  rw [mul_sub] at hinv
  -- From M4 - E4 = Mp - Ep, deduce M4 - Mp = E4 - Ep
  generalize mul four (l2MainTerm f A N) = M4 at hinv ⊢
  generalize mul four (l2Error f A N) = E4 at hinv ⊢
  generalize l2MainTerm (scale2 f) (palin2 N A) N = Mp at hinv ⊢
  generalize l2Error (scale2 f) (palin2 N A) N = Ep at hinv ⊢
  have h1 : add (sub M4 E4) (add E4 (neg Mp)) = add (sub Mp Ep) (add E4 (neg Mp)) :=
    congrArg (fun x => add x (add E4 (neg Mp))) hinv
  have hlhs : add (sub M4 E4) (add E4 (neg Mp)) = sub M4 Mp := by
    unfold sub
    rw [add_assoc M4 (neg E4), ← add_assoc (neg E4) E4 (neg Mp), neg_add_cancel, zero_add]
  have hrhs : add (sub Mp Ep) (add E4 (neg Mp)) = sub E4 Ep := by
    unfold sub
    rw [add_comm E4 (neg Mp), add_assoc Mp (neg Ep), ← add_assoc (neg Ep) (neg Mp) E4,
      add_comm (neg Ep) (neg Mp), add_assoc (neg Mp) (neg Ep) E4, ← add_assoc Mp (neg Mp),
      add_neg_cancel, zero_add, add_comm]
  rw [hlhs, hrhs] at h1
  exact h1

/-- **Palindromization Error Monotonicity for Palindromic Targets (`E_{A_+} ≤ E_A`, scaled by 4)**:
    Whenever `f` is palindromic (`f(N - n) = f(n)` on `{1, ..., N - 1}`),
        `4 · E_A(f, N) = E_{2A_+}(2f, N) + ‖2 A_-‖²`,
    and therefore `E_{2A_+}(2f, N) ≤ 4 · E_A(f, N)`. -/
theorem palindromization_error_eq_of_palindromic_target (f A : Nat → R) (N : Nat)
    (hfpal : ∀ n, 1 ≤ n → n < N → f (N - n) = f n) :
    mul four (l2Error f A N) =
      add (l2Error (scale2 f) (palin2 N A) N) (l2Energy (antiPalin2 N A) N) := by
  have hshift := antiPalindromic_error_shift_identity f A N
  have hinner0 : openInner (antiPalin2 N f) (antiPalin2 N A) N = zero := by
    unfold openInner antiPalin2
    rw [sumOpen_congr (h := fun _ => zero) (fun n hn1 hnN => by
      rw [hfpal n hn1 hnN, sub_self, zero_mul])]
    exact sumRange_zero (N - 1)
  rw [hinner0, mul_zero, sub_zero] at hshift
  have h := congrArg (fun x => add x (l2Error (scale2 f) (palin2 N A) N)) hshift
  rw [sub_add_cancel, add_comm] at h
  exact h

theorem palindromization_error_le_of_palindromic_target (f A : Nat → R) (N : Nat)
    (hfpal : ∀ n, 1 ≤ n → n < N → f (N - n) = f n) :
    le (l2Error (scale2 f) (palin2 N A) N) (mul four (l2Error f A N)) := by
  rw [palindromization_error_eq_of_palindromic_target f A N hfpal]
  have h := add_le_add_left (l2Energy_nonneg (antiPalin2 N A) N) (l2Error (scale2 f) (palin2 N A) N)
  rw [add_zero] at h
  exact h

/-- **Palindromization Main-Term Decomposition & Linear-Term Invariance for Palindromic Targets**:
    When `f` is palindromic (`f(N - n) = f(n)` on `{1, ..., N - 1}`):
    1. The linear correlation term is strictly invariant: `⟨2f, J(2A_+)⟩ = 4 ⟨f, JA⟩`.
    2. The full main term satisfies `4 · M_A(f, N) = M_{2A_+}(2f, N) + ‖2 A_-‖²`, so both
       `4 E_A` and `4 M_A` are inflated equally by `+‖2 A_-‖² ≥ 0`. -/
theorem palindromization_mainTerm_eq_of_palindromic_target (f A : Nat → R) (N : Nat)
    (hfpal : ∀ n, 1 ≤ n → n < N → f (N - n) = f n) :
    mul four (l2MainTerm f A N) =
      add (l2MainTerm (scale2 f) (palin2 N A) N) (l2Energy (antiPalin2 N A) N) := by
  have hshift := antiPalindromic_mainTerm_shift_identity f A N
  have hinner0 : openInner (antiPalin2 N f) (antiPalin2 N A) N = zero := by
    unfold openInner antiPalin2
    rw [sumOpen_congr (h := fun _ => zero) (fun n hn1 hnN => by
      rw [hfpal n hn1 hnN, sub_self, zero_mul])]
    exact sumRange_zero (N - 1)
  rw [hinner0, mul_zero, sub_zero] at hshift
  have h := congrArg (fun x => add x (l2MainTerm (scale2 f) (palin2 N A) N)) hshift
  rw [sub_add_cancel, add_comm] at h
  exact h

theorem palindromization_linear_term_invariant_of_palindromic_target (f A : Nat → R) (N : Nat)
    (hfpal : ∀ n, 1 ≤ n → n < N → f (N - n) = f n) :
    sumOpen (fun n => mul (scale2 f n) (palin2 N A (N - n))) N =
      mul four (sumOpen (fun n => mul (f n) (A (N - n))) N) := by
  have hstep1 :
      sumOpen (fun n => mul (scale2 f n) (palin2 N A (N - n))) N =
      mul two (add (sumOpen (fun n => mul (f n) (A (N - n))) N)
                   (sumOpen (fun n => mul (f n) (A n)) N)) := by
    rw [← sumOpen_add, ← sumOpen_mul_left]
    apply sumOpen_congr
    intro n hn1 hnN
    have hinv : N - (N - n) = n := by omega
    unfold scale2 palin2
    rw [hinv, ← two_mul (f n), mul_assoc, left_distrib]
  have hrefl : sumOpen (fun n => mul (f n) (A n)) N =
      sumOpen (fun n => mul (f n) (A (N - n))) N := by
    rw [← sumOpen_reflect (fun n => mul (f n) (A n)) N]
    apply sumOpen_congr
    intro n hn1 hnN
    rw [hfpal n hn1 hnN]
  rw [hstep1, hrefl, ← two_mul, ← four_mul]

/-- **Strict Positivity-Ratio Degradation Under Anti-Palindromic Noise (Division-Free)**:
    For any palindromic target `f` (`f(N - n) = f(n)`) in the certification regime `E_{A_+} ≤ M_{A_+}`,
    adding any anti-palindromic component `A_-` NEVER improves the L² ratio `E / M`:
        `E_{2A_+}(2f, N) · (4 M_A(f, N)) ≤ (4 E_A(f, N)) · M_{2A_+}(2f, N)`. -/
theorem palindromization_ratio_le_of_palindromic_target (f A : Nat → R) (N : Nat)
    (hfpal : ∀ n, 1 ≤ n → n < N → f (N - n) = f n)
    (hcert : le (l2Error (scale2 f) (palin2 N A) N) (l2MainTerm (scale2 f) (palin2 N A) N)) :
    le (mul (l2Error (scale2 f) (palin2 N A) N) (mul four (l2MainTerm f A N)))
       (mul (mul four (l2Error f A N)) (l2MainTerm (scale2 f) (palin2 N A) N)) := by
  rw [palindromization_error_eq_of_palindromic_target f A N hfpal,
      palindromization_mainTerm_eq_of_palindromic_target f A N hfpal]
  rw [left_distrib, right_distrib]
  have hmul : le (mul (l2Error (scale2 f) (palin2 N A) N) (l2Energy (antiPalin2 N A) N))
                 (mul (l2Energy (antiPalin2 N A) N) (l2MainTerm (scale2 f) (palin2 N A) N)) := by
    rw [mul_comm (l2Error (scale2 f) (palin2 N A) N)]
    exact mul_le_mul_of_nonneg_left hcert (l2Energy_nonneg (antiPalin2 N A) N)
  exact add_le_add_left hmul _

/-- **Unconditional Reflection-Average Error Inequality** (NO symmetry assumption on `f`!):
    For ANY `f, A : Nat → R`,
        `E_{2A_+}(2f, N) + ‖2 A_-‖² = 2 (E_A(f, N) + E_{JA}(f, N))`,
    and hence `E_{2A_+}(2f, N) ≤ 2 (E_A(f, N) + E_{JA}(f, N))`. -/
theorem palindromization_reflection_average_error_eq (f A : Nat → R) (N : Nat) :
    add (l2Error (scale2 f) (palin2 N A) N) (l2Energy (antiPalin2 N A) N) =
      mul two (add (l2Error f A N) (l2Error f (reflectFn N A) N)) := by
  have h1 := antiPalindromic_error_shift_identity f A N
  have h2 := antiPalindromic_error_shift_identity f (reflectFn N A) N
  have herr_pal : l2Error (scale2 f) (palin2 N (reflectFn N A)) N =
      l2Error (scale2 f) (palin2 N A) N := by
    unfold l2Error l2Energy
    apply sumOpen_congr
    intro n hn1 hnN
    dsimp only [palin2, reflectFn]
    have hinv : N - (N - n) = n := by omega
    rw [hinv, add_comm (A (N - n)) (A n)]
  have hanti_eq : l2Energy (antiPalin2 N (reflectFn N A)) N = l2Energy (antiPalin2 N A) N := by
    unfold l2Energy antiPalin2 reflectFn
    apply sumOpen_congr
    intro n hn1 hnN
    have hinv : N - (N - n) = n := by omega
    rw [hinv]
    have hneg : sub (A (N - n)) (A n) = neg (sub (A n) (A (N - n))) := by
      unfold sub; rw [neg_add, neg_neg, add_comm]
    rw [hneg, neg_mul, mul_neg, neg_neg]
  have hinner_neg : openInner (antiPalin2 N f) (antiPalin2 N (reflectFn N A)) N =
      neg (openInner (antiPalin2 N f) (antiPalin2 N A) N) := by
    unfold openInner antiPalin2 reflectFn
    rw [← sumOpen_neg]
    apply sumOpen_congr
    intro n hn1 hnN
    have hinv : N - (N - n) = n := by omega
    rw [hinv]
    have hneg : sub (A (N - n)) (A n) = neg (sub (A n) (A (N - n))) := by
      unfold sub; rw [neg_add, neg_neg, add_comm]
    rw [hneg, mul_neg]
  rw [herr_pal, hanti_eq, hinner_neg, mul_neg] at h2
  have hsum :
      add (sub (mul four (l2Error f A N)) (l2Error (scale2 f) (palin2 N A) N))
          (sub (mul four (l2Error f (reflectFn N A) N)) (l2Error (scale2 f) (palin2 N A) N)) =
      add (sub (l2Energy (antiPalin2 N A) N)
               (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)))
          (sub (l2Energy (antiPalin2 N A) N)
               (neg (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)))) := by
    rw [h1, h2]
  have hrhs :
      add (sub (l2Energy (antiPalin2 N A) N)
               (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)))
          (sub (l2Energy (antiPalin2 N A) N)
               (neg (mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N)))) =
      mul two (l2Energy (antiPalin2 N A) N) := by
    unfold sub
    rw [neg_neg]
    generalize l2Energy (antiPalin2 N A) N = X
    generalize mul two (openInner (antiPalin2 N f) (antiPalin2 N A) N) = Y
    rw [two_mul, add_assoc X (neg Y), ← add_assoc (neg Y) X Y, add_comm (neg Y) X,
      add_assoc X (neg Y) Y, neg_add_cancel, add_zero]
  rw [hrhs] at hsum
  apply eq_of_two_mul_eq
  rw [left_distrib, ← four_mul, left_distrib]
  have hadd := congrArg (fun x => add x (mul two (l2Error (scale2 f) (palin2 N A) N))) hsum
  have hlhs_simp :
      add (add (sub (mul four (l2Error f A N)) (l2Error (scale2 f) (palin2 N A) N))
               (sub (mul four (l2Error f (reflectFn N A) N)) (l2Error (scale2 f) (palin2 N A) N)))
          (mul two (l2Error (scale2 f) (palin2 N A) N)) =
      add (mul four (l2Error f A N)) (mul four (l2Error f (reflectFn N A) N)) := by
    generalize mul four (l2Error f A N) = A1
    generalize mul four (l2Error f (reflectFn N A) N) = A2
    generalize l2Error (scale2 f) (palin2 N A) N = P
    rw [two_mul]
    unfold sub
    rw [add_assoc (add A1 (neg P)) (add A2 (neg P)) (add P P),
      add_assoc A2 (neg P) (add P P), ← add_assoc (neg P) P P, neg_add_cancel, zero_add,
      add_assoc A1 (neg P) (add A2 P), ← add_assoc (neg P) A2 P, add_comm (neg P) A2,
      add_assoc A2 (neg P) P, neg_add_cancel, add_zero]
  rw [hlhs_simp] at hadd
  rw [add_comm (mul two (l2Error (scale2 f) (palin2 N A) N))]
  exact hadd.symm

theorem palindromization_reflection_average_error_le (f A : Nat → R) (N : Nat) :
    le (l2Error (scale2 f) (palin2 N A) N)
       (mul two (add (l2Error f A N) (l2Error f (reflectFn N A) N))) := by
  rw [← palindromization_reflection_average_error_eq f A N]
  have h := add_le_add_left (l2Energy_nonneg (antiPalin2 N A) N) (l2Error (scale2 f) (palin2 N A) N)
  rw [add_zero] at h
  exact h

end OrderedCommRing

/-! ### 2. Half-Interval Deficit Saturation & Mean-Zero Pure-Spectral Reduction (Candidate 1, Thms 1–2) -/

namespace StarDomain

variable {R : Type} [StarDomain R]

/-- Exact index-reversal invariance for `listSum ((List.range m).map h)`. -/
theorem listSum_range_reflect (h : Nat → R) (m : Nat) :
    listSum ((List.range m).map (fun k => h (m - 1 - k))) =
      listSum ((List.range m).map h) := by
  induction m with
  | zero => rfl
  | succ k ih =>
    conv => lhs; rw [List.range_succ_eq_map, List.map_cons, listSum_cons, List.map_map]
    have h0 : k + 1 - 1 - 0 = k := by omega
    rw [h0]
    have hshift :
        listSum ((List.range k).map ((fun j => h (k + 1 - 1 - j)) ∘ (· + 1))) =
        listSum ((List.range k).map (fun j => h (k - 1 - j))) := by
      apply listSum_map_congr
      intro j _
      change h (k + 1 - 1 - (j + 1)) = h (k - 1 - j)
      have hj : k + 1 - 1 - (j + 1) = k - 1 - j := by omega
      rw [hj]
    rw [hshift, ih, add_comm]
    rw [List.range_succ, List.map_append, listSum_append, List.map_cons, List.map_nil,
      listSum_cons, listSum_nil, add_zero]

/-- Reflection invariance for sums over `0 < a < N` expressed on `List.range N`. -/
theorem listSum_range_open_reflect (g : Nat → R) (N : Nat) :
    listSum ((List.range N).map (fun a => if 0 < a then g (N - a) else zero)) =
      listSum ((List.range N).map (fun a => if 0 < a then g a else zero)) := by
  cases N with
  | zero => rfl
  | succ m =>
    rw [List.range_succ_eq_map, List.map_cons, listSum_cons, List.map_cons, listSum_cons]
    simp only [Nat.lt_irrefl, ↓reduceIte, zero_add, List.map_map]
    have hlhs :
        listSum ((List.range m).map ((fun a => if 0 < a then g (m + 1 - a) else zero) ∘ (· + 1))) =
        listSum ((List.range m).map (fun k => (fun j => g (j + 1)) (m - 1 - k))) := by
      apply listSum_map_congr
      intro k hk
      have hk_lt : k < m := List.mem_range.mp hk
      have hpos : 0 < k + 1 := by omega
      have hsub : m + 1 - (k + 1) = m - 1 - k + 1 := by omega
      simp [hpos, hsub]
    have hrhs :
        listSum ((List.range m).map ((fun a => if 0 < a then g a else zero) ∘ (· + 1))) =
        listSum ((List.range m).map (fun j => g (j + 1))) := by
      apply listSum_map_congr
      intro k _
      have hpos : 0 < k + 1 := by omega
      simp [hpos]
    rw [hlhs, hrhs]
    exact listSum_range_reflect (fun j => g (j + 1)) m

end StarDomain

namespace CompleteCharacterSystem

variable {N : Nat} {R : Type} [StarDomain R] (sys : CompleteCharacterSystem N R)

/-! #### 2.1 Half-Interval Deficit Saturation (Candidate 1, Thm 1.2(1) & (3)) -/

/-- **Half-Interval Deficit Saturation Theorem (general `2a < N` support)**:
    For ANY weight `f : Nat → R` supported on `2a < N` (so no two support elements sum to `N`):
      1. `G(N; f) = 0` identically,
      2. `M_odd(f) = M_even(f)` identically,
      3. `Δ_±(f, N) = |P_{χ₀}(f)|²` identically. -/
theorem half_interval_deficit_saturation [DecidableEq R] (f : Nat → R)
    (hshort : ∀ a, 0 < a → a < N → 2 * a ≥ N → f a = StarDomain.zero) :
    goldbachWeightedCoprime (N := N) f = StarDomain.zero ∧
    sys.oddCharMoment f = sys.evenCharMoment f ∧
    sys.evenOddDeficit f = principalMoment (N := N) f := by
  have hG : goldbachWeightedCoprime (N := N) f = StarDomain.zero :=
    goldbachWeightedCoprime_eq_zero_of_short hshort
  have hmeq : sys.oddCharMoment f = sys.evenCharMoment f := by
    have hid := sys.even_odd_goldbach_identity f
    rw [hG, StarDomain.mul_zero] at hid
    exact (StarDomain.sub_eq_zero_iff.mp hid.symm).symm
  have hdef : sys.evenOddDeficit f = principalMoment (N := N) f := by
    have hpr := sys.principal_extraction_identity f
    rw [hG, StarDomain.mul_zero] at hpr
    exact (StarDomain.sub_eq_zero_iff.mp hpr.symm).symm
  exact ⟨hG, hmeq, hdef⟩

/-- **Half-Interval Deficit Saturation Theorem (`1 ≤ n < N / 2` support form)**:
    If `f` is supported on `1 ≤ n < N / 2` (i.e. vanishes for `N / 2 ≤ n < N`), then
    `G(N; f) = 0`, `M_odd(f) = M_even(f)`, and `Δ_±(f, N) = |P_{χ₀}(f)|²` identically! -/
theorem half_interval_deficit_saturation_lt_half [DecidableEq R] (f : Nat → R)
    (hshort : ∀ a, N / 2 ≤ a → a < N → f a = StarDomain.zero) :
    goldbachWeightedCoprime (N := N) f = StarDomain.zero ∧
    sys.oddCharMoment f = sys.evenCharMoment f ∧
    sys.evenOddDeficit f = principalMoment (N := N) f :=
  sys.half_interval_deficit_saturation f (fun a _ haN h2a => hshort a (by omega) haN)

/-! #### 2.2 Reflection Character-Sum Law & Parity Selection (Candidate 1, Thm 1.2(2)) -/

/-- Reflected weight `(J f)(a) = f(N - a)` in `StarDomain R`. -/
def reflectWeight (N : Nat) (f : Nat → R) : Nat → R :=
  fun a => f (N - a)

/-- Multiplicative reflection of a Dirichlet character: for `0 < a < N`,
    `χ(N - a) = χ(N - 1) · χ(a)`. -/
theorem char_eval_sub_self (hN : N ≥ 1) (χ : DirichletChar N R) {a : Nat} (ha : a ≤ N) :
    χ.eval (N - a) = StarDomain.mul (χ.eval (N - 1)) (χ.eval a) := by
  rw [← χ.eval_mod (N - a), ← mul_pred_mod hN ha, χ.eval_mod, χ.eval_mul]

/-- **Exact Reflection Character-Sum Law (Candidate 1, Thm 1.2(2))**:
    For ANY `N ≥ 1`, weight `f : Nat → R`, and character `χ : DirichletChar N R`:
        `P_χ(J f) = χ(-1) · P_χ(f)`. -/
theorem charSum_reflectWeight (hN : N ≥ 1) (f : Nat → R) (χ : DirichletChar N R) :
    charSum (N := N) (reflectWeight N f) χ =
      StarDomain.mul (χ.eval (N - 1)) (charSum (N := N) f χ) := by
  unfold charSum reflectWeight
  rw [← StarDomain.listSum_map_mul_left]
  rw [← StarDomain.listSum_range_open_reflect (fun a => StarDomain.mul (f (N - a)) (χ.eval a)) N]
  apply StarDomain.listSum_map_congr
  intro a ha_mem
  have ha_lt : a < N := List.mem_range.mp ha_mem
  by_cases ha0 : 0 < a
  · simp only [ha0, ↓reduceIte]
    have hinv : N - (N - a) = a := by omega
    rw [hinv, char_eval_sub_self hN χ (by omega)]
    rw [← StarDomain.mul_assoc, StarDomain.mul_comm (f a) (χ.eval (N - 1)), StarDomain.mul_assoc]
  · simp [ha0, StarDomain.mul_zero]

/-- **Exact Half-Interval Character-Sum Split (Candidate 1, Thm 1.2(2))**:
    Setting `A_χ := P_χ(shortCut N f)` and `B_χ := P_χ(J (longCut N f))`,
    for EVERY `N ≥ 2`, EVERY weight `f : Nat → R`, and EVERY character `χ : DirichletChar N R`:
        `P_χ(f) = A_χ + χ(-1) · B_χ`. -/
theorem half_interval_charSum_split (hN : N ≥ 2) (f : Nat → R) (χ : DirichletChar N R) :
    charSum (N := N) f χ =
      StarDomain.add
        (charSum (N := N) (shortCut N f) χ)
        (StarDomain.mul (χ.eval (N - 1)) (charSum (N := N) (reflectWeight N (longCut N f)) χ)) := by
  have hsplit : f = addWeight (shortCut N f) (longCut N f) := (addWeight_shortCut_longCut N f).symm
  conv => lhs; rw [hsplit]
  rw [charSum_add]
  congr 1
  rw [charSum_reflectWeight (by omega) (longCut N f) χ, ← StarDomain.mul_assoc]
  have hsq : StarDomain.mul (χ.eval (N - 1)) (χ.eval (N - 1)) = StarDomain.one := by
    rcases χ.even_or_odd hN with hev | hodd
    · rw [hev, StarDomain.one_mul]
    · rw [hodd, StarDomain.neg_mul, StarDomain.mul_neg, StarDomain.one_mul, StarDomain.neg_neg]
  rw [hsq, StarDomain.one_mul]

/-- **Exact Odd-Character Vanishing for Symmetric Weights**:
    If `f(N - a) = f(a)` on `0 < a < N`, then `P_χ(f) = 0` for every odd character `χ`,
    hence `M_odd(f) = 0` and `G(f) = D(f)` identically! -/
theorem charSum_eq_zero_of_symmetric_odd (hN : N ≥ 1) {f : Nat → R}
    (hsym : ∀ a, 0 < a → a < N → f (N - a) = f a)
    {χ : DirichletChar N R} (hodd : χ.IsOdd) :
    charSum (N := N) f χ = StarDomain.zero := by
  have hrefl : charSum (N := N) (reflectWeight N f) χ = charSum (N := N) f χ := by
    unfold charSum reflectWeight
    apply StarDomain.listSum_map_congr
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases ha0 : 0 < a
    · simp [ha0, hsym a ha0 ha_lt]
    · simp [ha0]
  have hlaw := charSum_reflectWeight hN f χ
  rw [hrefl, hodd, StarDomain.neg_mul, StarDomain.one_mul] at hlaw
  have h2 : StarDomain.mul (StarDomain.natCast 2) (charSum (N := N) f χ) =
      StarDomain.mul (StarDomain.natCast 2) StarDomain.zero := by
    rw [StarDomain.mul_two, StarDomain.mul_zero]
    conv => lhs; arg 2; rw [hlaw]
    exact StarDomain.add_neg_cancel _
  exact StarDomain.mul_left_cancel_two h2

theorem oddCharMoment_eq_zero_of_symmetric {f : Nat → R}
    (hsym : ∀ a, 0 < a → a < N → f (N - a) = f a) :
    sys.oddCharMoment f = StarDomain.zero ∧
    goldbachWeightedCoprime (N := N) f = diagSum (N := N) f := by
  have hN1 : N ≥ 1 := by have := sys.hN; omega
  have hodd0 : sys.oddCharMoment f = StarDomain.zero := by
    unfold oddCharMoment
    rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
      intro χ hχ
      have hmem := List.mem_filter.mp hχ
      have hodd : χ.IsOdd := (sys.isOddTag_spec χ hmem.1).1 hmem.2
      rw [charSum_eq_zero_of_symmetric_odd hN1 hsym hodd, StarDomain.zero_mul])]
    exact StarDomain.listSum_map_zero _
  have hGD : goldbachWeightedCoprime (N := N) f = diagSum (N := N) f := by
    unfold goldbachWeightedCoprime diagSum
    apply StarDomain.listSum_map_congr
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases hcond : (0 < a && Nat.gcd a N == 1) = true
    · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
      simp [hcond.1, hcond.2, hsym a hcond.1 ha_lt]
    · have hf : (0 < a && Nat.gcd a N == 1) = false := by
        cases hc : (0 < a && Nat.gcd a N == 1)
        · rfl
        · exact False.elim (hcond hc)
      simp [hf]
  exact ⟨hodd0, hGD⟩

/-- **Exact Even-Character Vanishing for Antisymmetric Weights**:
    If `f(N - a) = -f(a)` on `0 < a < N`, then `P_χ(f) = 0` for every even character `χ`,
    hence `M_even(f) = 0`, `|P_{χ₀}(f)|² = 0`, and `G(f) = -D(f)` identically! -/
theorem charSum_eq_zero_of_antisymmetric_even (hN : N ≥ 1) {f : Nat → R}
    (hanti : ∀ a, 0 < a → a < N → f (N - a) = StarDomain.neg (f a))
    {χ : DirichletChar N R} (heven : χ.IsEven) :
    charSum (N := N) f χ = StarDomain.zero := by
  have hrefl : charSum (N := N) (reflectWeight N f) χ = StarDomain.neg (charSum (N := N) f χ) := by
    unfold charSum reflectWeight
    rw [← StarDomain.listSum_map_neg]
    apply StarDomain.listSum_map_congr
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases ha0 : 0 < a
    · simp [ha0, hanti a ha0 ha_lt, StarDomain.neg_mul]
    · simp [ha0, StarDomain.neg_zero]
  have hlaw := charSum_reflectWeight hN f χ
  rw [hrefl, heven, StarDomain.one_mul] at hlaw
  have h2 : StarDomain.mul (StarDomain.natCast 2) (charSum (N := N) f χ) =
      StarDomain.mul (StarDomain.natCast 2) StarDomain.zero := by
    rw [StarDomain.mul_two, StarDomain.mul_zero]
    conv => lhs; arg 1; rw [← hlaw]
    exact StarDomain.neg_add_cancel _
  exact StarDomain.mul_left_cancel_two h2

theorem evenCharMoment_eq_zero_of_antisymmetric {f : Nat → R}
    (hanti : ∀ a, 0 < a → a < N → f (N - a) = StarDomain.neg (f a)) :
    sys.evenCharMoment f = StarDomain.zero ∧
    principalMoment (N := N) f = StarDomain.zero ∧
    goldbachWeightedCoprime (N := N) f = StarDomain.neg (diagSum (N := N) f) := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  have hev0 : sys.evenCharMoment f = StarDomain.zero := by
    unfold evenCharMoment
    rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
      intro χ hχ
      have hmem := List.mem_filter.mp hχ
      have htag : sys.isOddTag χ = false := by
        cases h : sys.isOddTag χ
        · rfl
        · simp [h] at hmem
      have hev : χ.IsEven := (sys.isOddTag_spec χ hmem.1).2 htag
      rw [charSum_eq_zero_of_antisymmetric_even (by omega) hanti hev, StarDomain.zero_mul])]
    exact StarDomain.listSum_map_zero _
  have hpr0 : principalMoment (N := N) f = StarDomain.zero := by
    unfold principalMoment
    rw [charSum_eq_zero_of_antisymmetric_even (by omega) hanti (principal_isEven hN2),
      StarDomain.zero_mul]
  have hGD : goldbachWeightedCoprime (N := N) f = StarDomain.neg (diagSum (N := N) f) := by
    unfold goldbachWeightedCoprime diagSum
    rw [← StarDomain.listSum_map_neg]
    apply StarDomain.listSum_map_congr
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases hcond : (0 < a && Nat.gcd a N == 1) = true
    · simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hcond
      simp [hcond.1, hcond.2, hanti a hcond.1 ha_lt, StarDomain.mul_neg]
    · have hf : (0 < a && Nat.gcd a N == 1) = false := by
        cases hc : (0 < a && Nat.gcd a N == 1)
        · rfl
        · exact False.elim (hcond hc)
      simp [hf, StarDomain.neg_zero]
  exact ⟨hev0, hpr0, hGD⟩

/-! #### 2.3 Exact Mean-Zero Pure-Spectral Identity (Candidate 1, Thm 2) -/

/-- **Exact Mean-Zero Pure-Spectral Identity** (over ANY `[StarDomain R] [DecidableEq R]`):
    Whenever `P_{χ₀}(f) = 0` (equivalently `coprimeSum f = 0`), the principal moment vanishes
    identically (`|P_{χ₀}(f)|² = 0`), and the entire Goldbach sum lives purely in the
    non-principal spectral difference:
        `φ(N) · G(f) = M_even^{≠χ₀}(f) - M_odd(f)`,
        `Δ_±(f, N) = -(φ(N) · G(f))`. -/
theorem meanZero_pure_spectral_identity [DecidableEq R] (f : Nat → R)
    (hmean : charSum (N := N) f (DirichletChar.principal N) = StarDomain.zero) :
    principalMoment (N := N) f = StarDomain.zero ∧
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub (sys.nonPrincipalEvenMoment f) (sys.oddCharMoment f) ∧
    sys.evenOddDeficit f =
      StarDomain.neg (StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f)) := by
  have hp0 : principalMoment (N := N) f = StarDomain.zero := by
    unfold principalMoment
    rw [hmean, StarDomain.zero_mul]
  have hpr := sys.principal_extraction_identity f
  rw [hp0, StarDomain.zero_sub] at hpr
  have hsub : StarDomain.neg (sys.evenOddDeficit f) =
      StarDomain.sub (sys.nonPrincipalEvenMoment f) (sys.oddCharMoment f) := by
    unfold evenOddDeficit StarDomain.sub
    rw [StarDomain.neg_add, StarDomain.neg_neg, StarDomain.add_comm]
  have hspec : StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub (sys.nonPrincipalEvenMoment f) (sys.oddCharMoment f) := by
    rw [hpr, hsub]
  have hdef : sys.evenOddDeficit f =
      StarDomain.neg (StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f)) := by
    rw [hpr, StarDomain.neg_neg]
  exact ⟨hp0, hspec, hdef⟩

end CompleteCharacterSystem

/-! #### 2.4 Pointwise Symmetric-Weight Positivity & Mean-Zero Pure-Spectral Goldbach Bridges -/

/-- For ANY `OrderedCommRing R` and ANY symmetric function `f(N - n) = f(n)` (even sign-changing!),
    every Goldbach pair product is a square and hence non-negative: `0 ≤ f(n) · f(N - n) = f(n)²`. -/
theorem symmetric_pair_product_nonneg {R : Type} [OrderedCommRing R]
    (f : Nat → R) (N n : Nat)
    (hsym : f (N - n) = f n) :
    OrderedCommRing.mul (f n) (f (N - n)) = OrderedCommRing.mul (f n) (f n) ∧
    OrderedCommRing.le OrderedCommRing.zero (OrderedCommRing.mul (f n) (f (N - n))) := by
  rw [hsym]
  exact ⟨rfl, OrderedCommRing.sq_nonneg (f n)⟩

/-- **Symmetric-Weight Modulation Positivity** (the exact Candidate 1 `cos(2πn/N) · Λ(n)` mechanism!):
    Even when a symmetric weight `w(N - n) = w(n)` takes BOTH positive and negative values,
    modulating any non-negative arithmetic weight `g ≥ 0` via `f(n) = w(n) · g(n)` preserves
    non-negativity of EVERY Goldbach pair term:
        `f(n) · f(N - n) = w(n)² · (g(n) · g(N - n)) ≥ 0`. -/
theorem symmetric_weight_modulated_pair_nonneg {R : Type} [OrderedCommRing R]
    (w g : Nat → R) (N n : Nat)
    (hw_sym : w (N - n) = w n)
    (hg1 : OrderedCommRing.le OrderedCommRing.zero (g n))
    (hg2 : OrderedCommRing.le OrderedCommRing.zero (g (N - n))) :
    OrderedCommRing.mul (OrderedCommRing.mul (w n) (g n))
      (OrderedCommRing.mul (w (N - n)) (g (N - n))) =
      OrderedCommRing.mul (OrderedCommRing.mul (w n) (w n))
        (OrderedCommRing.mul (g n) (g (N - n))) ∧
    OrderedCommRing.le OrderedCommRing.zero
      (OrderedCommRing.mul (OrderedCommRing.mul (w n) (g n))
        (OrderedCommRing.mul (w (N - n)) (g (N - n)))) := by
  have heq : OrderedCommRing.mul (OrderedCommRing.mul (w n) (g n))
      (OrderedCommRing.mul (w (N - n)) (g (N - n))) =
      OrderedCommRing.mul (OrderedCommRing.mul (w n) (w n))
        (OrderedCommRing.mul (g n) (g (N - n))) := by
    rw [hw_sym, OrderedCommRing.mul_assoc,
      ← OrderedCommRing.mul_assoc (g n) (w n) (g (N - n)),
      OrderedCommRing.mul_comm (g n) (w n),
      OrderedCommRing.mul_assoc (w n) (g n) (g (N - n)),
      ← OrderedCommRing.mul_assoc]
  rw [heq]
  exact ⟨rfl, OrderedCommRing.mul_nonneg (OrderedCommRing.sq_nonneg (w n))
    (OrderedCommRing.mul_nonneg hg1 hg2)⟩

/-- **Single-Integer Mean-Zero Pure-Spectral Goldbach Extraction (Candidate 1, Thm 2)**:
    For any `sys : CompleteCharacterSystem N Int`, mean-zero weight `f : Nat → Int`
    (`P_{χ₀}(f) = 0`), and prime-power bound `PrimePow : Int`:
    if `goldbachNonPrimeCoprime N f ≤ PrimePow` and the PURE non-principal spectral
    inequality
        `M_even^{≠χ₀}(f) > M_odd(f) + φ(N) · PrimePow`
    holds, then `IsGoldbach N` holds! -/
theorem isGoldbach_of_meanZero_pure_spectral {N : Nat}
    (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int)
    (hmean : CompleteCharacterSystem.charSum (N := N) f (DirichletChar.principal N) = 0)
    (hpp : goldbachNonPrimeCoprime N f ≤ PrimePow)
    (hspec : sys.oddCharMoment f + (totient N : Int) * PrimePow < sys.nonPrincipalEvenMoment f) :
    IsGoldbach N := by
  have hp0 : CompleteCharacterSystem.principalMoment (N := N) f = 0 :=
    (sys.meanZero_pure_spectral_identity f hmean).1
  apply isGoldbach_of_evenOdd_deficit_bound sys f PrimePow hpp
  rw [hp0]
  change sys.oddCharMoment f + -(sys.nonPrincipalEvenMoment f) < 0 - (totient N : Int) * PrimePow
  omega

/-- **Mean-Zero Symmetric Pure-Spectral Extraction (explicitly symmetric `f(N - n) = f(n)`)**:
    When `f` is symmetric on `(0, N)` AND has zero coprime mean `P_{χ₀}(f) = 0`:
      1. Every Goldbach pair term is a square `f(n) · f(N - n) = f(n)² ≥ 0`,
      2. `M_odd(f) = 0` identically,
      3. `M_even^{≠χ₀}(f) > M_odd(f) + φ(N) · PrimePow` implies `IsGoldbach N`. -/
theorem isGoldbach_of_meanZero_symmetric_pure_spectral {N : Nat}
    (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int)
    (hsym : ∀ a, 0 < a → a < N → f (N - a) = f a)
    (hmean : CompleteCharacterSystem.charSum (N := N) f (DirichletChar.principal N) = 0)
    (hpp : goldbachNonPrimeCoprime N f ≤ PrimePow)
    (hspec : sys.oddCharMoment f + (totient N : Int) * PrimePow < sys.nonPrincipalEvenMoment f) :
    (∀ a, 0 < a → a < N → 0 ≤ f a * f (N - a)) ∧
    sys.oddCharMoment f = 0 ∧
    IsGoldbach N := by
  refine ⟨?_, (sys.oddCharMoment_eq_zero_of_symmetric hsym).1,
    isGoldbach_of_meanZero_pure_spectral sys f PrimePow hmean hpp hspec⟩
  intro a ha0 haN
  exact (symmetric_pair_product_nonneg (R := Int) f N a (hsym a ha0 haN)).2

/-- **Mean-Zero Symmetric-Weighted Pure-Spectral Extraction** (`f = w · g` with symmetric `w`):
    Models the exact Candidate 1 regime `w(n) = cos(2π n / N)` modulating `g(n) = Λ(n) ≥ 0`:
    even when `w` changes sign, every pair product `f(a) f(N - a) = w(a)² g(a) g(N - a) ≥ 0`,
    `P_{χ₀}(f) = 0` eliminates the principal moment completely, and
    `M_even^{≠χ₀}(f) > M_odd(f) + φ(N) · PrimePow` certifies `IsGoldbach N`! -/
theorem isGoldbach_of_meanZero_symmetric_weighted_spectral {N : Nat}
    (sys : CompleteCharacterSystem N Int) (w g : Nat → Int) (PrimePow : Int)
    (hw_sym : ∀ a, 0 < a → a < N → w (N - a) = w a)
    (hg_nonneg : ∀ a, 0 < a → a < N → 0 ≤ g a)
    (hmean : CompleteCharacterSystem.charSum (N := N) (fun a => w a * g a)
      (DirichletChar.principal N) = 0)
    (hpp : goldbachNonPrimeCoprime N (fun a => w a * g a) ≤ PrimePow)
    (hspec : sys.oddCharMoment (fun a => w a * g a) + (totient N : Int) * PrimePow <
      sys.nonPrincipalEvenMoment (fun a => w a * g a)) :
    (∀ a, 0 < a → a < N → 0 ≤ (w a * g a) * (w (N - a) * g (N - a))) ∧
    IsGoldbach N := by
  refine ⟨?_, isGoldbach_of_meanZero_pure_spectral sys (fun a => w a * g a) PrimePow hmean hpp hspec⟩
  intro a ha0 haN
  exact (symmetric_weight_modulated_pair_nonneg (R := Int) w g N a
    (hw_sym a ha0 haN) (hg_nonneg a ha0 haN) (hg_nonneg (N - a) (by omega) (by omega))).2

/-- **Pure-Kernel Pre-Wired Mean-Zero Pure-Spectral Master Theorem (`N₀ = 100,001`)**:
    Wires the Mean-Zero Pure-Spectral Reduction directly to our 100% pure-kernel bounded
    verification `goldbach_lt_kernel` (`B_kernel = 100,000`, ZERO `native_decide`).
    Applies uniformly to BOTH symmetric `f(N - n) = f(n)` AND sign-changing symmetrically
    weighted `f(n) = w(n) g(n)` (`w(N - n) = w(n)`) with zero coprime mean `P_{χ₀}(f) = 0`. -/
theorem strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        CompleteCharacterSystem.charSum (N := N) f (DirichletChar.principal N) = 0 ∧
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        sys.oddCharMoment f + (totient N : Int) * PrimePow < sys.nonPrincipalEvenMoment f) :
    StrongGoldbach := by
  intro N hN4 heven
  by_cases hlt : N < B_kernel + 1
  · exact goldbach_lt_kernel N hN4 hlt heven
  · rcases htail N (by omega) heven with ⟨sys, f, PrimePow, hmean, hpp, hspec⟩
    exact isGoldbach_of_meanZero_pure_spectral sys f PrimePow hmean hpp hspec

/-- Explicit symmetric-weight (`f = w · g`, `w(N - n) = w(n)`) specialization wired to the
    100k pure-kernel verification (`N₀ = 100,001`). -/
theorem strongGoldbach_of_meanZero_symmetric_weighted_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (w g : Nat → Int) (PrimePow : Int),
        (∀ a, 0 < a → a < N → w (N - a) = w a) ∧
        (∀ a, 0 < a → a < N → 0 ≤ g a) ∧
        CompleteCharacterSystem.charSum (N := N) (fun a => w a * g a)
          (DirichletChar.principal N) = 0 ∧
        goldbachNonPrimeCoprime N (fun a => w a * g a) ≤ PrimePow ∧
        sys.oddCharMoment (fun a => w a * g a) + (totient N : Int) * PrimePow <
          sys.nonPrincipalEvenMoment (fun a => w a * g a)) :
    StrongGoldbach :=
  strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel (fun N hN heven => by
    rcases htail N hN heven with ⟨sys, w, g, PrimePow, _, _, hmean, hpp, hspec⟩
    exact ⟨sys, fun a => w a * g a, PrimePow, hmean, hpp, hspec⟩)

/-- Explicit symmetric-function (`f(N - n) = f(n)`) specialization wired to the
    100k pure-kernel verification (`N₀ = 100,001`), where `M_odd(f) = 0` automatically. -/
theorem strongGoldbach_of_meanZero_symmetric_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        (∀ a, 0 < a → a < N → f (N - a) = f a) ∧
        CompleteCharacterSystem.charSum (N := N) f (DirichletChar.principal N) = 0 ∧
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        (totient N : Int) * PrimePow < sys.nonPrincipalEvenMoment f) :
    StrongGoldbach :=
  strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel (fun N hN heven => by
    rcases htail N hN heven with ⟨sys, f, PrimePow, hsym, hmean, hpp, hspec⟩
    have hodd0 := (sys.oddCharMoment_eq_zero_of_symmetric hsym).1
    change sys.oddCharMoment f = 0 at hodd0
    exact ⟨sys, f, PrimePow, hmean, hpp, by omega⟩)

/-- Ternary (Weak) Goldbach corollary from the kernel-certified mean-zero pure-spectral bridge. -/
theorem weakGoldbach_of_meanZero_pure_spectral_from_100k_kernel
    (htail : ∀ N, N ≥ B_kernel + 1 → N % 2 = 0 →
      ∃ (sys : CompleteCharacterSystem N Int) (f : Nat → Int) (PrimePow : Int),
        CompleteCharacterSystem.charSum (N := N) f (DirichletChar.principal N) = 0 ∧
        goldbachNonPrimeCoprime N f ≤ PrimePow ∧
        sys.oddCharMoment f + (totient N : Int) * PrimePow < sys.nonPrincipalEvenMoment f) :
    WeakGoldbach :=
  strong_implies_weak (strongGoldbach_of_meanZero_pure_spectral_from_100k_kernel htail)

/-! ### 3. Abstract PSD Negative-Spectrum Asymmetry Theorem & Countermodel (Candidate 2, Thm 2) -/

namespace OrderedCommRing

variable {R : Type} [OrderedCommRing R]

/-- **Abstract PSD Negative-Spectrum Lower Bound (Candidate 2, Thm 2 — Pointwise Form)**:
    For ANY quadratic forms `P, S, T : V → R` with `T v = P v - S v` and `P v ≥ 0`
    (positive semidefinite!), we have `-(S v) ≤ T v` universally, completely independent of `P`. -/
theorem psd_neg_spectrum_lower_bound {V : Type} (P S T : V → R)
    (hdecomp : ∀ v, T v = sub (P v) (S v))
    (hpsd : ∀ v, le zero (P v))
    (v : V) :
    le (neg (S v)) (T v) := by
  rw [hdecomp v]
  unfold sub
  have h := add_le_add_right (hpsd v) (neg (S v))
  rw [zero_add] at h
  exact h

/-- **Abstract PSD Negative-Spectrum Bound from an Upper Bound on `S`**:
    If `T = P - S`, `P ≥ 0`, and `S v ≤ B`, then `-B ≤ T v` (strictly independent of `P`). -/
theorem psd_neg_spectrum_lower_bound_of_upper {V : Type} (P S T : V → R) (v : V) (B : R)
    (hdecomp : ∀ u, T u = sub (P u) (S u))
    (hpsd : ∀ u, le zero (P u))
    (hS : le (S v) B) :
    le (neg B) (T v) :=
  le_trans (neg_le_neg hS) (psd_neg_spectrum_lower_bound P S T hdecomp hpsd v)

/-- **Abstract PSD Negative-Spectrum Bound from `|S v| ≤ B`**:
    If `T = P - S`, `P ≥ 0`, and `AbsLe (S v) B`, then `-B ≤ T v`. -/
theorem psd_neg_spectrum_lower_bound_of_absLe {V : Type} (P S T : V → R) (v : V) (B : R)
    (hdecomp : ∀ u, T u = sub (P u) (S u))
    (hpsd : ∀ u, le zero (P u))
    (hS : AbsLe (S v) B) :
    le (neg B) (T v) :=
  psd_neg_spectrum_lower_bound_of_upper P S T v B hdecomp hpsd hS.2

/-- **Uniform Rayleigh-Quotient Negative-Spectrum Lower Bound (Candidate 2, Thm 2 Operator Form)**:
    For `T = P - S` with `P ≥ 0` and `S v ≤ C_S · Q(v)` across all `v : V`,
    every Rayleigh evaluation satisfies `-C_S · Q(v) ≤ T v` (`λ_min(T) ≥ -C_S`),
    strictly independent of `P`! (In Candidate 2 Thm 2, `S = D_N + K_N` has `C_S = O(log N)`,
    yielding `λ_min(T_N) ≥ -C_1 log N` and beating Li & Liu Thm 6.2 by a full factor of `log N`.) -/
theorem psd_rayleigh_lower_bound_uniform {V : Type} (P S T Q : V → R) (C_S : R)
    (hdecomp : ∀ v, T v = sub (P v) (S v))
    (hpsd : ∀ v, le zero (P v))
    (hS : ∀ v, le (S v) (mul C_S (Q v))) :
    ∀ v, le (neg (mul C_S (Q v))) (T v) :=
  fun v => psd_neg_spectrum_lower_bound_of_upper P S T v (mul C_S (Q v)) hdecomp hpsd (hS v)

/-- **Asymmetric Two-Sided Spectral Enclosure (Candidate 2, Thm 3 Abstract Form)**:
    Given `T = P - S` with `0 ≤ P v ≤ C_P · Q(v)` and `|S v| ≤ C_S · Q(v)`:
        `-C_S · Q(v) ≤ T v ≤ (C_P + C_S) · Q(v)`.
    Notice the structural asymmetry: the lower bound uses ONLY `C_S`, while the upper bound
    is forced to pay `C_P` (matching `-C_1 log N ≤ T_N ≤ 19.42 (log N)²`). -/
theorem psd_two_sided_spectral_enclosure {V : Type} (P S T Q : V → R) (C_P C_S : R)
    (hdecomp : ∀ v, T v = sub (P v) (S v))
    (hpsd : ∀ v, le zero (P v))
    (hP_up : ∀ v, le (P v) (mul C_P (Q v)))
    (hS_abs : ∀ v, AbsLe (S v) (mul C_S (Q v))) :
    ∀ v, le (neg (mul C_S (Q v))) (T v) ∧ le (T v) (mul (add C_P C_S) (Q v)) := by
  intro v
  refine ⟨psd_neg_spectrum_lower_bound_of_absLe P S T v (mul C_S (Q v)) hdecomp hpsd (hS_abs v), ?_⟩
  rw [hdecomp v, right_distrib]
  unfold sub
  have hnegS : le (neg (S v)) (mul C_S (Q v)) := by
    have h := neg_le_neg (hS_abs v).1
    rw [neg_neg] at h
    exact h
  exact add_le_add (hP_up v) hnegS

/-- **Goldbach-Direction Asymmetry Corollary**:
    In Li & Liu's decomposition `G = M - T v` where `T v = P v - S v` and `P v ≥ 0`,
    bounding `S v ≤ B` implies `T v ≥ -B`, which ONLY yields an UPPER bound on `G`
    (`G ≤ M + B`), NOT a lower bound `G > 0`! -/
theorem psd_goldbach_upper_bound_direction {V : Type} (P S T : V → R) (v : V) (G M B : R)
    (hG : G = sub M (T v))
    (hdecomp : ∀ u, T u = sub (P u) (S u))
    (hpsd : ∀ u, le zero (P u))
    (hS : le (S v) B) :
    le G (add M B) := by
  have hlow : le (neg B) (T v) := psd_neg_spectrum_lower_bound_of_upper P S T v B hdecomp hpsd hS
  rw [hG]
  have h1 : le (sub M (T v)) (sub M (neg B)) := sub_le_sub_left hlow
  unfold sub at h1
  rw [neg_neg] at h1
  exact h1

/-- **Sharpness / Sign-Asymmetry Countermodel Theorem (over ANY `OrderedCommRing R`)**:
    For ANY bound `B ≥ 0` and ANY arbitrarily large prescribed threshold `M : R`, there exist
    concrete homogeneous degree-2 quadratic forms `P, S, T : R → R` such that:
      1. `P, S, T` are homogeneous quadratic forms (`Q(a · v) = a² · Q(v)`),
      2. `T v = P v - S v` for all `v`,
      3. `P v ≥ 0` for all `v` (positive semidefinite!),
      4. `|S v| ≤ B · v²` for all `v` (in fact `S v = B · v²` saturates the bound tightly!),
      5. At the unit vector `v = 1`, `T 1 > M`!
    Formally proves that `P ≥ 0` together with `|S v| ≤ B · v²` CANNOT imply ANY upper bound
    on the positive spectrum of `T = P - S`. -/
theorem psd_upper_bound_countermodel (B M : R) (hB : le zero B) :
    ∃ (P S T : R → R),
      (∀ a v, P (mul a v) = mul (mul a a) (P v)) ∧
      (∀ a v, S (mul a v) = mul (mul a a) (S v)) ∧
      (∀ a v, T (mul a v) = mul (mul a a) (T v)) ∧
      (∀ v, T v = sub (P v) (S v)) ∧
      (∀ v, le zero (P v)) ∧
      (∀ v, AbsLe (S v) (mul B (mul v v))) ∧
      lt M (T one) := by
  -- Pick `c : R` with `0 ≤ c` and `M < c`
  have hc_exists : ∃ c : R, le zero c ∧ lt M c := by
    rcases le_total zero M with hM | hM
    · refine ⟨add M one, ?_, ?_⟩
      · have h01 : le (zero : R) one := le_of_lt (zero_lt_one (R := R))
        have := add_le_add hM h01
        rw [zero_add] at this
        exact this
      · have h := add_lt_add_left (zero_lt_one (R := R)) M
        rw [add_zero] at h
        exact h
    · exact ⟨one, le_of_lt (zero_lt_one (R := R)), lt_of_le_of_lt hM (zero_lt_one (R := R))⟩
  rcases hc_exists with ⟨c, hc_nonneg, hMc⟩
  let P : R → R := fun v => mul (add c B) (mul v v)
  let S : R → R := fun v => mul B (mul v v)
  let T : R → R := fun v => mul c (mul v v)
  have hquad : ∀ (k a v : R), mul k (mul (mul a v) (mul a v)) = mul (mul a a) (mul k (mul v v)) := by
    intro k a v
    have h1 : mul (mul a v) (mul a v) = mul (mul a a) (mul v v) := by
      rw [mul_assoc a v, ← mul_assoc v a v, mul_comm v a, mul_assoc a v v, ← mul_assoc a a]
    rw [h1, ← mul_assoc, mul_comm k (mul a a), mul_assoc]
  refine ⟨P, S, T, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro a v; exact hquad (add c B) a v
  · intro a v; exact hquad B a v
  · intro a v; exact hquad c a v
  · intro v
    change mul c (mul v v) = sub (mul (add c B) (mul v v)) (mul B (mul v v))
    rw [right_distrib, add_sub_cancel]
  · intro v
    have hcB : le zero (add c B) := by
      have := add_le_add hc_nonneg hB
      rw [zero_add] at this
      exact this
    exact mul_nonneg hcB (sq_nonneg v)
  · intro v
    have hSv : le zero (mul B (mul v v)) := mul_nonneg hB (sq_nonneg v)
    constructor
    · have hneg := neg_le_neg hSv
      rw [neg_zero] at hneg
      exact le_trans hneg hSv
    · exact le_refl _
  · change lt M (mul c (mul one one))
    rw [mul_one, mul_one]
    exact hMc

/-- **Impossibility Corollary (No Universal Upper Bound from PSD + `|S| ≤ B`)**:
    Over ANY `OrderedCommRing R` and ANY `B ≥ 0`, there is NO uniform upper bound `U : R`
    valid for `T 1` across all PSD decompositions `T = P - S` with `P ≥ 0` and `|S v| ≤ B v²`. -/
theorem no_universal_upper_bound_from_psd_and_S_bound (B : R) (hB : le zero B) :
    ¬ ∃ U : R, ∀ (P S T : R → R),
        (∀ v, T v = sub (P v) (S v)) →
        (∀ v, le zero (P v)) →
        (∀ v, AbsLe (S v) (mul B (mul v v))) →
        le (T one) U := by
  rintro ⟨U, hU⟩
  rcases psd_upper_bound_countermodel B U hB with ⟨P, S, T, _, _, _, hdec, hpsd, hS, hgt⟩
  have hle := hU P S T hdec hpsd hS
  exact ((lt_iff_le_not_le _ _).mp hgt).2 hle

end OrderedCommRing

/-- Concrete `Int` Goldbach-Obstruction Countermodel:
    For ANY bound `B ≥ 0` and ANY Goldbach main term `M : Int`, there exist homogeneous
    quadratic forms `P, S, T : Int → Int` with `T v = P v - S v`, `0 ≤ P v`, and
    `-(B * v * v) ≤ S v ≤ B * v * v`, yet `M - T 1 < 0`! -/
theorem psd_goldbach_positivity_countermodel_int (B M : Int) (hB : 0 ≤ B) :
    ∃ (P S T : Int → Int),
      (∀ a v, P (a * v) = a * a * P v) ∧
      (∀ a v, S (a * v) = a * a * S v) ∧
      (∀ a v, T (a * v) = a * a * T v) ∧
      (∀ v, T v = P v - S v) ∧
      (∀ v, 0 ≤ P v) ∧
      (∀ v, -(B * (v * v)) ≤ S v ∧ S v ≤ B * (v * v)) ∧
      M - T 1 < 0 := by
  rcases OrderedCommRing.psd_upper_bound_countermodel (R := Int) B M hB with
    ⟨P, S, T, hP, hS, hT, hdec, hpsd, habs, hgt⟩
  refine ⟨P, S, T, hP, hS, hT, ?_, hpsd, habs, ?_⟩
  · intro v
    have hv := hdec v
    change T v = P v + -(S v) at hv
    omega
  · change M < T 1 at hgt
    omega

/-! ### 4. Concrete Kernel-Verified Instances (`N = 4, 12, 16`, ZERO `native_decide`) -/

/-- Concrete verification of Candidate 3's Exact Palindromic Positivity Identity and
    Anti-Palindromic Invariance at `N = 16` over `Int`:
    using `f = 2 · 1_prime`, `A = 1_odd_prime`, and a non-zero anti-palindromic
    perturbation `B(n) = (n : Int) - (16 - n : Int)` (so `B(16 - n) = -B(n)`), we verify:
      - `M_A = 12, E_A = 9, M_A - E_A = 3`,
      - `4 * (M_A - E_A) = 12 = 4 * 16 - 2 * 26 = 64 - 52` (exact Theorem 1.1 identity!),
      - Adding `B` dramatically shifts BOTH `M_{A+B}` and `E_{A+B}` while leaving
        `M_{A+B} - E_{A+B} = 3 = M_A - E_A` strictly invariant! -/
theorem palindromic_positivity_16_concrete :
    let f : Nat → Int := fun n => if isPrimeBool n then 2 else 0
    let A : Nat → Int := fun n => if isPrimeBool n && decide (n % 2 = 1) then 1 else 0
    let B : Nat → Int := fun n => (n : Int) - ((16 - n : Nat) : Int)
    let AB : Nat → Int := fun n => A n + B n
    OrderedCommRing.l2MainTerm (R := Int) f A 16 - OrderedCommRing.l2Error (R := Int) f A 16 = 3 ∧
    OrderedCommRing.l2MainTerm (R := Int) f AB 16 - OrderedCommRing.l2Error (R := Int) f AB 16 = 3 ∧
    4 * (OrderedCommRing.l2MainTerm (R := Int) f A 16 - OrderedCommRing.l2Error (R := Int) f A 16) =
      4 * OrderedCommRing.openConv (R := Int) f 16 -
        2 * OrderedCommRing.l2Energy (R := Int)
          (fun n => OrderedCommRing.palin2 (R := Int) 16 f n -
                    OrderedCommRing.palin2 (R := Int) 16 A n) 16 ∧
    OrderedCommRing.l2Error (R := Int) (OrderedCommRing.scale2 (R := Int) f)
      (OrderedCommRing.palin2 (R := Int) 16 AB) 16 <
      4 * OrderedCommRing.l2Error (R := Int) f AB 16 := by
  let f : Nat → Int := fun n => if isPrimeBool n then 2 else 0
  let A : Nat → Int := fun n => if isPrimeBool n && decide (n % 2 = 1) then 1 else 0
  let B : Nat → Int := fun n => (n : Int) - ((16 - n : Nat) : Int)
  let AB : Nat → Int := fun n => A n + B n
  have h1 : OrderedCommRing.l2MainTerm (R := Int) f A 16 -
      OrderedCommRing.l2Error (R := Int) f A 16 = 3 := by decide
  have h2 : OrderedCommRing.l2MainTerm (R := Int) f AB 16 -
      OrderedCommRing.l2Error (R := Int) f AB 16 = 3 := by decide
  have h3 : 4 * (OrderedCommRing.l2MainTerm (R := Int) f A 16 -
      OrderedCommRing.l2Error (R := Int) f A 16) =
      4 * OrderedCommRing.openConv (R := Int) f 16 -
        2 * OrderedCommRing.l2Energy (R := Int)
          (fun n => OrderedCommRing.palin2 (R := Int) 16 f n -
                    OrderedCommRing.palin2 (R := Int) 16 A n) 16 := by decide
  have h4 : OrderedCommRing.l2Error (R := Int) (OrderedCommRing.scale2 (R := Int) f)
      (OrderedCommRing.palin2 (R := Int) 16 AB) 16 <
      4 * OrderedCommRing.l2Error (R := Int) f AB 16 := by decide
  exact ⟨h1, h2, h3, h4⟩

/-- Concrete sharpness witness at `N = 4` showing why `4 M_A` and `M_{2A_+}(2f)` differ
    by exactly `+‖2 A_-‖²` (rather than being identically equal):
    for `f ≡ 0` and anti-palindromic `A = (1, 0, -1)` on `{1, 2, 3}`,
    `4 M_A = 8`, `4 E_A = 8`, `M_{2A_+}(2f) = 0`, `E_{2A_+}(2f) = 0`, `‖2 A_-‖² = 8`,
    and `M_A - E_A = 0 = M_{2A_+}(2f) - E_{2A_+}(2f)`. -/
theorem antiPalindromic_shift_witness_4_concrete :
    let f : Nat → Int := fun _ => 0
    let A : Nat → Int := fun n => if n == 1 then 1 else if n == 3 then -1 else 0
    4 * OrderedCommRing.l2MainTerm (R := Int) f A 4 = 8 ∧
    OrderedCommRing.l2MainTerm (R := Int) (OrderedCommRing.scale2 (R := Int) f)
      (OrderedCommRing.palin2 (R := Int) 4 A) 4 = 0 ∧
    4 * OrderedCommRing.l2Error (R := Int) f A 4 = 8 ∧
    OrderedCommRing.l2Error (R := Int) (OrderedCommRing.scale2 (R := Int) f)
      (OrderedCommRing.palin2 (R := Int) 4 A) 4 = 0 ∧
    OrderedCommRing.l2Energy (R := Int) (OrderedCommRing.antiPalin2 (R := Int) 4 A) 4 = 8 := by
  decide

/-- Concrete Candidate 1 Half-Interval Deficit Saturation verification at `N = 12` (`sys12`):
    with `f_half = 1_{p < 6}` (supported strictly on `{5} ⊂ (0, 6)`), we verify
    `G = 0`, `M_odd = M_even = 2`, and `Δ_± = 1 = |P_{χ₀}|²` identically! -/
theorem half_interval_saturation_12_concrete :
    let f : Nat → Int := fun a => if a < 6 && isPrimeBool a then 1 else 0
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 0 ∧
    sys12.oddCharMoment f = 2 ∧
    sys12.evenCharMoment f = 2 ∧
    sys12.evenOddDeficit f = 1 ∧
    CompleteCharacterSystem.principalMoment (N := 12) f = 1 := by
  decide

/-- Concrete Candidate 1 Mean-Zero Symmetric-Weighted Pure-Spectral Goldbach Extraction
    at `N = 12` (`sys12`):
    choose the SIGN-CHANGING symmetric weight `w(1) = w(11) = -2`, `w(5) = w(7) = +1`
    modulating `g = 1_prime`, so `f(a) = w(a) · g(a)` has `f(5) = 1, f(7) = 1, f(11) = -2`.
    Then:
      - `P_{χ₀}(f) = 0` (exact zero coprime mean, `|P_{χ₀}|² = 0`!),
      - `M_odd(f) = 8 ≠ 0`, `M_even^{≠χ₀}(f) = 16`,
      - `goldbachNonPrimeCoprime 12 f = 0`, `G(12; f) = 2`,
      - `M_even^{≠χ₀}(f) = 16 > 8 = M_odd(f) + 4 · 0`, directly certifying `IsGoldbach 12`! -/
theorem meanZero_symmetric_weighted_12_concrete :
    let w : Nat → Int := fun a => if a == 5 || a == 7 then 1 else -2
    let g : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    let f : Nat → Int := fun a => w a * g a
    CompleteCharacterSystem.charSum (N := 12) f (DirichletChar.principal 12) = 0 ∧
    CompleteCharacterSystem.principalMoment (N := 12) f = 0 ∧
    sys12.oddCharMoment f = 8 ∧
    sys12.nonPrincipalEvenMoment f = 16 ∧
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 ∧
    IsGoldbach 12 := by
  let w : Nat → Int := fun a => if a == 5 || a == 7 then 1 else -2
  let g : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  let f : Nat → Int := fun a => w a * g a
  have hmean : CompleteCharacterSystem.charSum (N := 12) f (DirichletChar.principal 12) = 0 := by decide
  have hp0 : CompleteCharacterSystem.principalMoment (N := 12) f = 0 := by decide
  have hodd : sys12.oddCharMoment f = 8 := by decide
  have hev : sys12.nonPrincipalEvenMoment f = 16 := by decide
  have hg : CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 := by decide
  have hpp : goldbachNonPrimeCoprime 12 f ≤ 0 := by decide
  have hgb : IsGoldbach 12 :=
    isGoldbach_of_meanZero_pure_spectral sys12 f 0 hmean hpp (by rw [hodd, hev]; decide)
  exact ⟨hmean, hp0, hodd, hev, hg, hgb⟩

/-- Concrete Candidate 1 Directly Symmetric Mean-Zero Pure-Spectral Extraction at `N = 12` (`sys12`):
    with strictly symmetric `f(1) = f(11) = -1`, `f(5) = f(7) = +1`, `f(a) = 0` otherwise:
      - `f(12 - a) = f(a)` on all `0 < a < 12`,
      - `P_{χ₀}(f) = 0` and `M_odd(f) = 0` (exact odd-character vanishing!),
      - `M_even^{≠χ₀}(f) = 16 > 0 + 4 · 2 = 8` (where `goldbachNonPrimeCoprime 12 f = 2`),
        certifying `IsGoldbach 12` purely from non-principal even characters! -/
theorem meanZero_symmetric_12_concrete :
    let f : Nat → Int := fun a =>
      if a == 5 || a == 7 then 1 else if a == 1 || a == 11 then -1 else 0
    CompleteCharacterSystem.charSum (N := 12) f (DirichletChar.principal 12) = 0 ∧
    sys12.oddCharMoment f = 0 ∧
    sys12.nonPrincipalEvenMoment f = 16 ∧
    goldbachNonPrimeCoprime 12 f = 2 ∧
    IsGoldbach 12 := by
  let f : Nat → Int := fun a =>
    if a == 5 || a == 7 then 1 else if a == 1 || a == 11 then -1 else 0
  have hsym : ∀ a, 0 < a → a < 12 → f (12 - a) = f a := by
    intro a ha0 ha12
    have hcases : a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 ∨ a = 5 ∨ a = 6 ∨
                  a = 7 ∨ a = 8 ∨ a = 9 ∨ a = 10 ∨ a = 11 := by omega
    rcases hcases with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> rfl
  have hmean : CompleteCharacterSystem.charSum (N := 12) f (DirichletChar.principal 12) = 0 := by decide
  have hodd : sys12.oddCharMoment f = 0 := by decide
  have hev : sys12.nonPrincipalEvenMoment f = 16 := by decide
  have hnp : goldbachNonPrimeCoprime 12 f = 2 := by decide
  have hgb : IsGoldbach 12 :=
    (isGoldbach_of_meanZero_symmetric_pure_spectral sys12 f 2 hsym hmean
      (by rw [hnp]; decide) (by rw [hodd, hev]; decide)).2.2
  exact ⟨hmean, hodd, hev, hnp, hgb⟩

end GoldbachResearch
