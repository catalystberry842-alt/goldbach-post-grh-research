/-
  GoldbachResearch/CharacterFilter.lean
  Exact finite multiplicative character theory modulo `N` and the odd-character
  reflection / orthogonality filter powering Li & Liu's (2026) Goldbach projection:
    1. Elementary modular arithmetic, Bézout's identity, modular inverses, and `(ℤ/Nℤ)ˣ`.
    2. `StarDomain`: commutative integral domain with involution `conj` (models `ℂ` and `Int`).
    3. `DirichletChar N R`: odd/even dichotomy, odd-character reflection `χ(N - a) = -χ(a)`,
       and unitary conjugate inversion `conj (χ b) = χ (b⁻¹)`.
    4. First orthogonality (summing over `(ℤ/Nℤ)ˣ`), Second orthogonality (summing over `X_N`),
       duality `|X_N| = φ(N)`, odd-character count `2 |X_N⁻| = |X_N|`, and exact odd/even
       character orthogonality (Li & Liu Eq. (2.1)).
    5. Exact range-congruence characterization on `0 < a, b < N` (and `[N/3, 2N/3]`) yielding
       the exact odd-character Goldbach extraction identity (Li & Liu Eq. (2.2)–(2.3)):
           |X_N| · G(N) = |X_N| · D(N) - 2 · M_odd(N).
    6. Concrete, kernel-verified `CompleteCharacterSystem` instances for `N = 8, 12, 24`
       over `Int`, proving non-vacuity and verifying exact Goldbach extraction counts.
-/
import GoldbachResearch.Defs

namespace GoldbachResearch

/-! ### 1. Modular Arithmetic, Bézout's Identity, and `(ℤ/Nℤ)ˣ` -/

theorem gcd_mod_left (a N : Nat) : Nat.gcd (a % N) N = Nat.gcd a N := by
  rw [← Nat.gcd_rec N a, Nat.gcd_comm]

theorem bezout_nat (a b : Nat) :
    ∃ x y : Int, (a : Int) * x + (b : Int) * y = (Nat.gcd a b : Int) := by
  by_cases hb : b = 0
  · subst hb
    exact ⟨1, 0, by simp⟩
  · have hlt : a % b < b := Nat.mod_lt a (Nat.pos_of_ne_zero hb)
    rcases bezout_nat b (a % b) with ⟨x, y, hxy⟩
    have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm a b, Nat.gcd_rec b a, Nat.gcd_comm]
    have hmod : ((a % b : Nat) : Int) = (a : Int) - (b : Int) * ((a / b : Nat) : Int) := by
      have hdiv := Nat.div_add_mod a b
      omega
    refine ⟨y, x - ((a / b : Nat) : Int) * y, ?_⟩
    rw [hgcd, ← hxy, hmod]
    rw [Int.mul_sub, Int.sub_mul, ← Int.mul_assoc]
    omega
termination_by b

theorem dvd_int_of_dvd_nat {d n : Nat} (h : d ∣ n) : (d : Int) ∣ (n : Int) := by
  rcases h with ⟨k, rfl⟩
  exact ⟨(k : Int), by simp⟩

theorem coprime_mul {a b N : Nat} (ha : Nat.gcd a N = 1) (hb : Nat.gcd b N = 1) :
    Nat.gcd (a * b) N = 1 := by
  rcases bezout_nat a N with ⟨x1, y1, h1⟩
  rcases bezout_nat b N with ⟨x2, y2, h2⟩
  rw [ha] at h1
  rw [hb] at h2
  let g := Nat.gcd (a * b) N
  have hg1 : (g : Int) ∣ ((a * b : Nat) : Int) := dvd_int_of_dvd_nat (Nat.gcd_dvd_left (a * b) N)
  have hg2 : (g : Int) ∣ (N : Int) := dvd_int_of_dvd_nat (Nat.gcd_dvd_right (a * b) N)
  have hone : ((a * b : Nat) : Int) * (x1 * x2) +
      (N : Int) * ((a : Int) * x1 * y2 + y1 * ((b : Int) * x2) + (N : Int) * y1 * y2) = 1 := by
    have hmul : ((a : Int) * x1 + (N : Int) * y1) * ((b : Int) * x2 + (N : Int) * y2) = 1 := by
      rw [h1, h2]; rfl
    rw [Int.natCast_mul]
    rw [Int.add_mul, Int.mul_add, Int.mul_add] at hmul
    have heq :
        (a : Int) * x1 * ((b : Int) * x2) + (a : Int) * x1 * ((N : Int) * y2) +
        ((N : Int) * y1 * ((b : Int) * x2) + (N : Int) * y1 * ((N : Int) * y2)) =
        (a : Int) * (b : Int) * (x1 * x2) +
        (N : Int) * ((a : Int) * x1 * y2 + y1 * ((b : Int) * x2) + (N : Int) * y1 * y2) := by
      have p1 : (a : Int) * x1 * ((b : Int) * x2) = (a : Int) * (b : Int) * (x1 * x2) := by
        rw [Int.mul_assoc, Int.mul_left_comm x1, ← Int.mul_assoc]
      have p2 : (a : Int) * x1 * ((N : Int) * y2) = (N : Int) * ((a : Int) * x1 * y2) := by
        rw [← Int.mul_assoc, Int.mul_comm ((a : Int) * x1) (N : Int), Int.mul_assoc]
      have p3 : (N : Int) * y1 * ((b : Int) * x2) = (N : Int) * (y1 * ((b : Int) * x2)) := by
        rw [Int.mul_assoc]
      have p4 : (N : Int) * y1 * ((N : Int) * y2) = (N : Int) * ((N : Int) * y1 * y2) := by
        rw [Int.mul_assoc, Int.mul_left_comm y1 (N : Int), ← Int.mul_assoc (N : Int) y1 y2]
      rw [p1, p2, p3, p4, Int.mul_add, Int.mul_add]
      omega
    rw [← heq]; exact hmul
  have hgdvd1 : (g : Int) ∣ 1 := by
    rw [← hone]
    exact Int.dvd_add (Int.dvd_trans hg1 (Int.dvd_mul_right _ _))
      (Int.dvd_trans hg2 (Int.dvd_mul_right _ _))
  rcases hgdvd1 with ⟨k, hk⟩
  have hgpos : g ≥ 1 := by
    by_cases h0 : g = 0
    · rw [h0] at hk; simp at hk
    · omega
  have hle : g ≤ 1 := by
    have hkpos : k ≥ 1 := by
      by_cases hle0 : k ≤ 0
      · have : (g : Int) * k ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (by omega) hle0
        omega
      · omega
    have : (g : Int) * 1 ≤ (g : Int) * k := Int.mul_le_mul_of_nonneg_left hkpos (by omega)
    omega
  omega

theorem coprime_of_mul_mod_eq_one {a b N : Nat} (_hN : N ≥ 2) (h : (a * b) % N = 1) :
    Nat.gcd b N = 1 := by
  let g := Nat.gcd b N
  have hgb : g ∣ b := Nat.gcd_dvd_left b N
  have hgN : g ∣ N := Nat.gcd_dvd_right b N
  have hgab : g ∣ a * b := Nat.dvd_trans hgb (Nat.dvd_mul_left b a)
  have hgmod : g ∣ (a * b) % N := by
    have hdiv := Nat.div_add_mod (a * b) N
    have hgq : g ∣ N * (a * b / N) := Nat.dvd_trans hgN (Nat.dvd_mul_right N _)
    exact (Nat.dvd_add_right hgq).mp (by rw [hdiv]; exact hgab)
  rw [h] at hgmod
  exact Nat.eq_one_of_dvd_one hgmod

/-- Existence of a modular inverse in `(ℤ/Nℤ)ˣ` for any `a` coprime to `N ≥ 2`. -/
theorem exists_mod_inv {a N : Nat} (hN : N ≥ 2) (ha : Nat.gcd a N = 1) :
    ∃ b, b < N ∧ (a * b) % N = 1 ∧ Nat.gcd b N = 1 := by
  rcases bezout_nat a N with ⟨x, y, hxy⟩
  rw [ha] at hxy
  have hNpos : (0 : Int) < (N : Int) := by omega
  let r : Int := x % (N : Int)
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg x (by omega)
  have hr_lt : r < (N : Int) := Int.emod_lt_of_pos x hNpos
  let b : Nat := r.toNat
  have hb_cast : (b : Int) = r := Int.toNat_of_nonneg hr_nonneg
  have hb_lt : b < N := by omega
  have hmod_eq : ((a * b : Nat) : Int) % (N : Int) = 1 % (N : Int) := by
    have hr_def : r = x - (N : Int) * (x / (N : Int)) := Int.emod_def x (N : Int)
    have h1 : (a : Int) * (b : Int) = 1 - (N : Int) * (y + (a : Int) * (x / (N : Int))) := by
      rw [hb_cast, hr_def, Int.mul_sub]
      have hp : (a : Int) * ((N : Int) * (x / (N : Int))) =
          (N : Int) * ((a : Int) * (x / (N : Int))) := by
        rw [← Int.mul_assoc, Int.mul_comm (a : Int) (N : Int), Int.mul_assoc]
      rw [hp, Int.mul_add]
      omega
    rw [Int.natCast_mul, h1]
    have h2 : (1 - (N : Int) * (y + (a : Int) * (x / (N : Int)))) =
        1 + (N : Int) * (-(y + (a : Int) * (x / (N : Int)))) := by
      rw [Int.mul_neg]; omega
    rw [h2, Int.add_mul_emod_self_left]
  have hab1 : (a * b) % N = 1 := by
    have h1mod : (1 : Int) % (N : Int) = 1 := Int.emod_eq_of_lt (by omega) (by omega)
    rw [h1mod] at hmod_eq
    have hcast : ((a * b % N : Nat) : Int) = ((a * b : Nat) : Int) % (N : Int) := by
      exact Int.natCast_emod (a * b) N
    omega
  exact ⟨b, hb_lt, hab1, coprime_of_mul_mod_eq_one hN hab1⟩

theorem pred_mul_pred_mod {N : Nat} (hN : N ≥ 2) : ((N - 1) * (N - 1)) % N = 1 := by
  have h : (N - 1) * (N - 1) = N * (N - 2) + 1 := by
    cases N with
    | zero => omega
    | succ m =>
      cases m with
      | zero => omega
      | succ k =>
        have hk : k + 1 + 1 - 1 = k + 1 := by omega
        have hk2 : k + 1 + 1 - 2 = k := by omega
        rw [hk, hk2]
        simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
        omega
  rw [h, Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]

theorem coprime_pred {N : Nat} (hN : N ≥ 2) : Nat.gcd (N - 1) N = 1 :=
  coprime_of_mul_mod_eq_one hN (pred_mul_pred_mod hN)

theorem mul_pred_mod {N a : Nat} (hN : N ≥ 1) (ha : a ≤ N) :
    ((N - 1) * a) % N = (N - a) % N := by
  by_cases ha0 : a = 0
  · subst ha0; simp
  · have h : (N - 1) * a = N * (a - 1) + (N - a) := by
      have ha1 : a = (a - 1) + 1 := by omega
      have hN1 : N = (N - 1) + 1 := by omega
      have h1 : (N - 1) * a + a = N * a := by
        calc (N - 1) * a + a = (N - 1) * a + 1 * a := by rw [Nat.one_mul]
          _ = ((N - 1) + 1) * a := (Nat.add_mul (N - 1) 1 a).symm
          _ = N * a := by rw [← hN1]
      have h2 : N * (a - 1) + (N - a) + a = N * a := by
        calc N * (a - 1) + (N - a) + a = N * (a - 1) + N := by omega
          _ = N * (a - 1) + N * 1 := by rw [Nat.mul_one]
          _ = N * ((a - 1) + 1) := (Nat.mul_add N (a - 1) 1).symm
          _ = N * a := by rw [← ha1]
      omega
    rw [h, Nat.mul_add_mod]

theorem coprime_sub_self {N a : Nat} (hN : N ≥ 2) (ha : a ≤ N) :
    Nat.gcd (N - a) N = 1 ↔ Nat.gcd a N = 1 := by
  have h1 : Nat.gcd (N - a) N = Nat.gcd ((N - a) % N) N := (gcd_mod_left (N - a) N).symm
  rw [h1, ← mul_pred_mod (by omega) ha, gcd_mod_left]
  constructor
  · intro h
    have hm := coprime_mul (coprime_pred hN) h
    have hassoc : (N - 1) * ((N - 1) * a) = ((N - 1) * (N - 1)) * a := (Nat.mul_assoc _ _ _).symm
    rw [hassoc, ← gcd_mod_left, Nat.mul_mod, pred_mul_pred_mod hN, Nat.one_mul,
      Nat.mod_mod, gcd_mod_left] at hm
    exact hm
  · intro h
    exact coprime_mul (coprime_pred hN) h

theorem mod_add_zero_iff_mul_pred {N a b : Nat} (hN : N ≥ 1) :
    (a + b) % N = 0 ↔ b % N = ((N - 1) * a) % N := by
  have h1 : ((N - 1) * a) % N = ((N - 1) * (a % N)) % N := by
    rw [Nat.mul_mod, Nat.mul_mod (N - 1) (a % N), Nat.mod_mod]
  have ham : a % N ≤ N := Nat.le_of_lt (Nat.mod_lt a (by omega))
  rw [h1, mul_pred_mod hN ham]
  have hbm : b % N < N := Nat.mod_lt b (by omega)
  have hamlt : a % N < N := Nat.mod_lt a (by omega)
  have hadd : (a + b) % N = (a % N + b % N) % N := Nat.add_mod a b N
  rw [hadd]
  by_cases ha0 : a % N = 0
  · rw [ha0, Nat.zero_add, Nat.sub_zero, Nat.mod_self, Nat.mod_eq_of_lt hbm]
  · have hsub : N - a % N < N := by omega
    rw [Nat.mod_eq_of_lt hsub]
    constructor
    · intro hz
      have hcases : a % N + b % N < N ∨ (N ≤ a % N + b % N ∧ a % N + b % N < 2 * N) := by omega
      rcases hcases with hlt | ⟨hge, hlt2⟩
      · rw [Nat.mod_eq_of_lt hlt] at hz; omega
      · have hmod : (a % N + b % N) % N = a % N + b % N - N := by
          rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
        rw [hmod] at hz; omega
    · intro heq
      have hsum : a % N + b % N = N := by omega
      rw [hsum, Nat.mod_self]

/-! ### 2. Exact Range-Congruence Characterization (Li & Liu Support Filter) -/

/-- For `0 < a, b < N`, congruence `a ≡ b (mod N)` is exact equality `a = b`. -/
theorem range_eq_iff_mod_eq {N a b : Nat} (ha : a < N) (hb : b < N) :
    a % N = b % N ↔ a = b := by
  rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb]

/-- For `0 < a, b < N`, opposite congruence `a ≡ -b (mod N)` is exact Goldbach equation `a + b = N`. -/
theorem range_add_eq_iff_mod_add_zero {N a b : Nat}
    (ha0 : 0 < a) (ha : a < N) (hb0 : 0 < b) (hb : b < N) :
    (a + b) % N = 0 ↔ a + b = N := by
  constructor
  · intro hz
    by_cases hlt : a + b < N
    · rw [Nat.mod_eq_of_lt hlt] at hz; omega
    · have hge : N ≤ a + b := by omega
      have hmod : (a + b) % N = a + b - N := by
        rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
      rw [hmod] at hz; omega
  · intro heq
    rw [heq, Nat.mod_self]

/-- Li & Liu support corollary: for `a, b ∈ [N/3, 2N/3]` (expressed integrally as
    `N ≤ 3a ≤ 2N` and `N ≤ 3b ≤ 2N`) with `N ≥ 3`, we have `0 < a, b < N`, so
    `a ≡ b (mod N) ↔ a = b` and `a ≡ -b (mod N) ↔ a + b = N`. -/
theorem li_liu_support_congruences {N a b : Nat} (hN : N ≥ 3)
    (ha1 : N ≤ 3 * a) (ha2 : 3 * a ≤ 2 * N)
    (hb1 : N ≤ 3 * b) (hb2 : 3 * b ≤ 2 * N) :
    (a % N = b % N ↔ a = b) ∧ ((a + b) % N = 0 ↔ a + b = N) :=
  ⟨range_eq_iff_mod_eq (by omega) (by omega),
   range_add_eq_iff_mod_add_zero (by omega) (by omega) (by omega) (by omega)⟩

/-- The list of units in `(ℤ/Nℤ)ˣ` represented by canonical residues in `0, ..., N - 1`. -/
def unitsList (N : Nat) : List Nat :=
  (List.range N).filter (fun a => Nat.gcd a N == 1)

/-- Euler's totient function `φ(N) = |(ℤ/Nℤ)ˣ|`. -/
def totient (N : Nat) : Nat := (unitsList N).length

theorem mem_unitsList {N a : Nat} : a ∈ unitsList N ↔ a < N ∧ Nat.gcd a N = 1 := by
  simp [unitsList]

/-! ### 3. List Permutation Helpers -/

theorem nodup_filter {α : Type} {p : α → Bool} {l : List α} (h : l.Nodup) :
    (l.filter p).Nodup := by
  induction l with
  | nil => exact List.Pairwise.nil
  | cons x xs ih =>
    rcases List.pairwise_cons.mp h with ⟨hx, hxs⟩
    simp only [List.filter_cons]
    cases p x
    · exact ih hxs
    · exact List.pairwise_cons.mpr ⟨fun y hy => hx y (List.mem_filter.mp hy).1, ih hxs⟩

theorem nodup_map_of_injOn {α β : Type} {f : α → β} {l : List α}
    (h : l.Nodup) (hinj : ∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) :
    (l.map f).Nodup := by
  induction l with
  | nil => exact List.Pairwise.nil
  | cons x xs ih =>
    rcases List.pairwise_cons.mp h with ⟨hx, hxs⟩
    simp only [List.map_cons]
    refine List.pairwise_cons.mpr ⟨?_, ih hxs (fun a ha b hb => hinj a (by simp [ha]) b (by simp [hb]))⟩
    intro y hy hEq
    rcases List.mem_map.mp hy with ⟨z, hz, rfl⟩
    have hxz : x = z := hinj x (by simp) z (by simp [hz]) hEq
    exact hx z hz hxz

theorem nodup_unitsList (N : Nat) : (unitsList N).Nodup :=
  nodup_filter List.nodup_range

/-- Multiplication by any unit `u` mod `N` permutes `(ℤ/Nℤ)ˣ`. -/
theorem unitsList_mul_perm {N u : Nat} (hN : N ≥ 2) (hu : Nat.gcd u N = 1) :
    ((unitsList N).map (fun x => (u * x) % N)).Perm (unitsList N) := by
  rcases exists_mod_inv hN hu with ⟨v, hv_lt, huv, hv_cop⟩
  have hnodup_src : (unitsList N).Nodup := nodup_unitsList N
  have hinj : ∀ a ∈ unitsList N, ∀ b ∈ unitsList N, (u * a) % N = (u * b) % N → a = b := by
    intro a ha b hb hEq
    rw [mem_unitsList] at ha hb
    have h1 : (v * ((u * a) % N)) % N = (v * ((u * b) % N)) % N := by rw [hEq]
    have hsimp : ∀ x, x < N → (v * ((u * x) % N)) % N = x := by
      intro x hx
      calc (v * ((u * x) % N)) % N = (v * (u * x)) % N := by
            rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        _ = ((u * v) * x) % N := by rw [← Nat.mul_assoc, Nat.mul_comm v u]
        _ = ((u * v) % N * (x % N)) % N := Nat.mul_mod (u * v) x N
        _ = (1 * (x % N)) % N := by rw [huv]
        _ = x := by rw [Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hx]
    rw [hsimp a ha.1, hsimp b hb.1] at h1
    exact h1
  have hnodup_map : ((unitsList N).map (fun x => (u * x) % N)).Nodup :=
    nodup_map_of_injOn hnodup_src hinj
  rw [List.perm_ext_iff_of_nodup hnodup_map hnodup_src]
  intro y
  constructor
  · intro hy
    rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩
    rw [mem_unitsList] at hx ⊢
    exact ⟨Nat.mod_lt _ (by omega), by rw [gcd_mod_left]; exact coprime_mul hu hx.2⟩
  · intro hy
    rw [mem_unitsList] at hy
    refine List.mem_map.mpr ⟨(v * y) % N, ?_, ?_⟩
    · rw [mem_unitsList]
      exact ⟨Nat.mod_lt _ (by omega), by rw [gcd_mod_left]; exact coprime_mul hv_cop hy.2⟩
    · calc (u * ((v * y) % N)) % N = (u * (v * y)) % N := by
            rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        _ = ((u * v) * y) % N := by rw [← Nat.mul_assoc]
        _ = ((u * v) % N * (y % N)) % N := Nat.mul_mod (u * v) y N
        _ = (1 * (y % N)) % N := by rw [huv]
        _ = y := by rw [Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hy.1]

/-! ### 4. Integral Domain with Involution (`StarDomain`) -/

/-- Helper for repeating addition of `one` `n` times in a ring carrier `R`. -/
def natMulOne {R : Type} (zero one : R) (add : R → R → R) : Nat → R
  | 0 => zero
  | n + 1 => add (natMulOne zero one add n) one

/-- A commutative integral domain of characteristic `0` equipped with a ring-automorphism
    involution `conj`. Models both `ℂ` (with complex conjugation) and `Int` (with `conj = id`). -/
class StarDomain (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  conj : R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg_cancel : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  mul_eq_zero : ∀ {a b : R}, mul a b = zero → a = zero ∨ b = zero
  conj_zero : conj zero = zero
  conj_one : conj one = one
  conj_add : ∀ a b : R, conj (add a b) = add (conj a) (conj b)
  conj_neg : ∀ a : R, conj (neg a) = neg (conj a)
  conj_mul : ∀ a b : R, conj (mul a b) = mul (conj a) (conj b)
  conj_conj : ∀ a : R, conj (conj a) = a
  one_ne_zero : one ≠ zero
  natCast_inj : ∀ m n : Nat, natMulOne zero one add m = natMulOne zero one add n → m = n

namespace StarDomain

variable {R : Type} [StarDomain R]

def sub (a b : R) : R := add a (neg b)

def natCast : Nat → R
  | 0 => zero
  | n + 1 => add (natCast n) one

theorem natCast_eq_natMulOne (n : Nat) :
    natCast (R := R) n = natMulOne (zero : R) one add n := by
  induction n with
  | zero => rfl
  | succ k ih => simp [natCast, natMulOne, ih]

theorem natCast_injective {m n : Nat} (h : natCast (R := R) m = natCast (R := R) n) : m = n := by
  rw [natCast_eq_natMulOne, natCast_eq_natMulOne] at h
  exact natCast_inj m n h

theorem add_zero (a : R) : add a zero = a := by rw [add_comm, zero_add]
theorem neg_add_cancel (a : R) : add (neg a) a = zero := by rw [add_comm, add_neg_cancel]
theorem mul_one (a : R) : mul a one = a := by rw [mul_comm, one_mul]
theorem right_distrib (a b c : R) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem add_left_cancel {a b c : R} (h : add a b = add a c) : b = c := by
  have h2 := congrArg (fun x => add (neg a) x) h
  rw [← add_assoc, neg_add_cancel, zero_add, ← add_assoc, neg_add_cancel, zero_add] at h2
  exact h2

theorem mul_zero (a : R) : mul a zero = zero := by
  apply add_left_cancel (a := mul a zero)
  rw [← left_distrib, add_zero, add_zero]

theorem zero_mul (a : R) : mul zero a = zero := by rw [mul_comm, mul_zero]

theorem neg_zero : neg (zero : R) = zero := by
  apply add_left_cancel (a := zero)
  rw [add_neg_cancel, zero_add]

theorem neg_mul (a b : R) : mul (neg a) b = neg (mul a b) := by
  apply add_left_cancel (a := mul a b)
  rw [← right_distrib, add_neg_cancel, zero_mul, add_neg_cancel]

theorem mul_neg (a b : R) : mul a (neg b) = neg (mul a b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem neg_neg (a : R) : neg (neg a) = a := by
  apply add_left_cancel (a := neg a)
  rw [add_neg_cancel, neg_add_cancel]

theorem neg_add (a b : R) : neg (add a b) = add (neg a) (neg b) := by
  apply add_left_cancel (a := add a b)
  rw [add_neg_cancel, add_assoc, ← add_assoc b (neg a) (neg b), add_comm b (neg a),
    add_assoc (neg a) b (neg b), add_neg_cancel, add_zero, add_neg_cancel]

theorem sub_self (a : R) : sub a a = zero := add_neg_cancel a
theorem sub_zero (a : R) : sub a zero = a := by unfold sub; rw [neg_zero, add_zero]
theorem zero_sub (a : R) : sub zero a = neg a := by unfold sub; rw [zero_add]

theorem sub_eq_zero_iff {a b : R} : sub a b = zero ↔ a = b := by
  constructor
  · intro h
    have h2 := congrArg (fun x => add x b) h
    unfold sub at h2
    rw [add_assoc, neg_add_cancel, add_zero, zero_add] at h2
    exact h2
  · rintro rfl; exact sub_self a

theorem mul_sub (a b c : R) : mul a (sub b c) = sub (mul a b) (mul a c) := by
  unfold sub; rw [left_distrib, mul_neg]

theorem sub_mul (a b c : R) : mul (sub a b) c = sub (mul a c) (mul b c) := by
  unfold sub; rw [right_distrib, neg_mul]

theorem mul_two (a : R) : mul (natCast 2) a = add a a := by
  simp only [natCast, zero_add]
  rw [right_distrib, one_mul]

theorem sq_eq_one_iff {x : R} (h : mul x x = one) : x = one ∨ x = neg one := by
  have h0 : mul (sub x one) (add x one) = zero := by
    rw [sub_mul, left_distrib, mul_one, one_mul, h]
    unfold sub
    rw [add_comm (add one x), ← add_assoc, neg_add,
      add_assoc (neg x) (neg one) one, neg_add_cancel, add_zero, neg_add_cancel]
  rcases mul_eq_zero h0 with h1 | h2
  · exact Or.inl (sub_eq_zero_iff.mp h1)
  · right
    have h3 : add x one = add (neg one) one := by rw [h2, neg_add_cancel]
    have h4 := congrArg (fun y => add y (neg one)) h3
    rw [add_assoc, add_neg_cancel, add_zero, add_assoc, add_neg_cancel, add_zero] at h4
    exact h4

theorem two_ne_zero : natCast (R := R) 2 ≠ zero := by
  intro h
  have := natCast_injective (m := 2) (n := 0) (by simpa [natCast] using h)
  omega

/-- Finite sum of a list of elements in `R`. -/
def listSum : List R → R
  | [] => zero
  | x :: xs => add x (listSum xs)

theorem listSum_nil : listSum ([] : List R) = zero := rfl
theorem listSum_cons (x : R) (xs : List R) : listSum (x :: xs) = add x (listSum xs) := rfl

theorem listSum_append (l1 l2 : List R) :
    listSum (l1 ++ l2) = add (listSum l1) (listSum l2) := by
  induction l1 with
  | nil => simp [listSum, zero_add]
  | cons x xs ih => simp [listSum, ih, add_assoc]

theorem listSum_perm {l1 l2 : List R} (h : l1.Perm l2) : listSum l1 = listSum l2 := by
  induction h with
  | nil => rfl
  | cons x _ ih => simp [listSum, ih]
  | swap x y l =>
    simp only [listSum]
    rw [← add_assoc, add_comm y x, add_assoc]
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

theorem listSum_map_zero {α : Type} (l : List α) :
    listSum (l.map (fun _ => (zero : R))) = zero := by
  induction l with
  | nil => rfl
  | cons _ xs ih => simp [listSum, ih, zero_add]

theorem listSum_map_const_one {α : Type} (l : List α) :
    listSum (l.map (fun _ => (one : R))) = natCast l.length := by
  induction l with
  | nil => rfl
  | cons _ xs ih =>
    simp only [List.map_cons, listSum_cons, List.length_cons, natCast]
    rw [ih, add_comm]

theorem listSum_map_add {α : Type} (l : List α) (f g : α → R) :
    listSum (l.map (fun x => add (f x) (g x))) = add (listSum (l.map f)) (listSum (l.map g)) := by
  induction l with
  | nil => simp [listSum, zero_add]
  | cons x xs ih =>
    simp only [List.map_cons, listSum_cons, ih]
    rw [add_assoc, add_assoc]
    congr 1
    rw [← add_assoc (g x), add_comm (g x) (listSum (xs.map f)), add_assoc]

theorem listSum_map_neg {α : Type} (l : List α) (f : α → R) :
    listSum (l.map (fun x => neg (f x))) = neg (listSum (l.map f)) := by
  induction l with
  | nil => simp [listSum, neg_zero]
  | cons x xs ih => simp [listSum, ih, neg_add]

theorem listSum_map_sub {α : Type} (l : List α) (f g : α → R) :
    listSum (l.map (fun x => sub (f x) (g x))) = sub (listSum (l.map f)) (listSum (l.map g)) := by
  unfold sub
  rw [listSum_map_add, listSum_map_neg]

theorem listSum_map_mul_left {α : Type} (c : R) (l : List α) (f : α → R) :
    listSum (l.map (fun x => mul c (f x))) = mul c (listSum (l.map f)) := by
  induction l with
  | nil => simp [listSum, mul_zero]
  | cons x xs ih => simp [listSum, ih, left_distrib]

theorem listSum_map_mul_right {α : Type} (c : R) (l : List α) (f : α → R) :
    listSum (l.map (fun x => mul (f x) c)) = mul (listSum (l.map f)) c := by
  induction l with
  | nil => simp [listSum, zero_mul]
  | cons x xs ih => simp [listSum, ih, right_distrib]

theorem listSum_map_conj {α : Type} (l : List α) (f : α → R) :
    listSum (l.map (fun x => conj (f x))) = conj (listSum (l.map f)) := by
  induction l with
  | nil => simp [listSum, conj_zero]
  | cons x xs ih => simp [listSum, ih, conj_add]

theorem listSum_map_congr {α : Type} {l : List α} {f g : α → R}
    (h : ∀ x ∈ l, f x = g x) :
    listSum (l.map f) = listSum (l.map g) := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, listSum_cons]
    rw [h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem listSum_swap {α β : Type} (la : List α) (lb : List β) (f : α → β → R) :
    listSum (la.map (fun a => listSum (lb.map (fun b => f a b)))) =
    listSum (lb.map (fun b => listSum (la.map (fun a => f a b)))) := by
  induction la with
  | nil =>
    simp only [List.map_nil, listSum_nil]
    symm
    exact listSum_map_zero lb
  | cons a as ih =>
    simp only [List.map_cons, listSum_cons]
    rw [ih, ← listSum_map_add]

theorem listSum_filter_eq_sum_ite {α : Type} (p : α → Bool) (l : List α) (f : α → R) :
    listSum ((l.filter p).map f) = listSum (l.map (fun x => if p x then f x else zero)) := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.filter_cons, List.map_cons, listSum_cons]
    cases hp : p x
    · simp only [Bool.false_eq_true, ↓reduceIte, ih, zero_add]
    · simp only [↓reduceIte, List.map_cons, listSum_cons, ih]

theorem listSum_single_of_nodup {α : Type} {l : List α} {a : α} {f : α → R}
    (hnodup : l.Nodup) (hmem : a ∈ l) (hzero : ∀ x ∈ l, x ≠ a → f x = zero) :
    listSum (l.map f) = f a := by
  induction l with
  | nil => simp at hmem
  | cons x xs ih =>
    rcases List.pairwise_cons.mp hnodup with ⟨hx_not_in, hxs_nodup⟩
    simp only [List.map_cons, listSum_cons]
    rcases List.mem_cons.mp hmem with rfl | hmem_xs
    · have hrest : listSum (xs.map f) = zero := by
        rw [listSum_map_congr (g := fun _ => zero) (fun y hy =>
          hzero y (by simp [hy]) (fun hEq => hx_not_in y hy hEq.symm))]
        exact listSum_map_zero xs
      rw [hrest, add_zero]
    · have hx_ne : x ≠ a := fun hEq => hx_not_in a hmem_xs hEq
      rw [hzero x (by simp) hx_ne, zero_add]
      exact ih hxs_nodup hmem_xs (fun y hy hne => hzero y (by simp [hy]) hne)

end StarDomain

/-! ### 5. Dirichlet Characters mod `N` and Odd-Character Reflection -/

/-- A unitary Dirichlet character modulo `N` valued in a `StarDomain R`. -/
structure DirichletChar (N : Nat) (R : Type) [StarDomain R] where
  eval : Nat → R
  eval_zero_of_not_coprime : ∀ a, Nat.gcd a N ≠ 1 → eval a = StarDomain.zero
  eval_mod : ∀ a, eval (a % N) = eval a
  eval_mul : ∀ a b, eval (a * b) = StarDomain.mul (eval a) (eval b)
  eval_one : eval 1 = StarDomain.one
  eval_unitary : ∀ a, Nat.gcd a N = 1 → StarDomain.mul (eval a) (StarDomain.conj (eval a)) = StarDomain.one

namespace DirichletChar

variable {N : Nat} {R : Type} [StarDomain R]

theorem ext {χ ψ : DirichletChar N R} (h : ∀ a, χ.eval a = ψ.eval a) : χ = ψ := by
  cases χ; cases ψ; simp only [mk.injEq]; exact funext h

/-- A character is odd if `χ(N - 1) = -1` (i.e. `χ(-1) = -1`). -/
def IsOdd (χ : DirichletChar N R) : Prop :=
  χ.eval (N - 1) = StarDomain.neg StarDomain.one

/-- A character is even if `χ(N - 1) = 1` (i.e. `χ(-1) = 1`). -/
def IsEven (χ : DirichletChar N R) : Prop :=
  χ.eval (N - 1) = StarDomain.one

/-- `χ(-1)² = 1` for every Dirichlet character modulo `N ≥ 2`. -/
theorem eval_pred_sq (hN : N ≥ 2) (χ : DirichletChar N R) :
    StarDomain.mul (χ.eval (N - 1)) (χ.eval (N - 1)) = StarDomain.one := by
  rw [← χ.eval_mul, ← χ.eval_mod, pred_mul_pred_mod hN, χ.eval_one]

/-- Every Dirichlet character modulo `N ≥ 2` is either even or odd. -/
theorem even_or_odd (hN : N ≥ 2) (χ : DirichletChar N R) : χ.IsEven ∨ χ.IsOdd :=
  StarDomain.sq_eq_one_iff (χ.eval_pred_sq hN)

/-- No Dirichlet character can be both even and odd (since `2 ≠ 0` in `R`). -/
theorem not_even_and_odd (χ : DirichletChar N R) : ¬ (χ.IsEven ∧ χ.IsOdd) := by
  rintro ⟨he, ho⟩
  have h1 : StarDomain.one (R := R) = StarDomain.neg StarDomain.one := he.symm.trans ho
  have h2 : StarDomain.add StarDomain.one StarDomain.one = (StarDomain.zero : R) := by
    calc StarDomain.add StarDomain.one StarDomain.one
        = StarDomain.add StarDomain.one (StarDomain.neg StarDomain.one) := by rw [← h1]
      _ = StarDomain.zero := StarDomain.add_neg_cancel _
  apply StarDomain.two_ne_zero (R := R)
  simpa [StarDomain.natCast, StarDomain.zero_add] using h2

/-- **Odd-Character Reflection Law**: if `χ` is odd (`χ(-1) = -1`), then for all `a ≤ N`,
    `χ(N - a) = -χ(a)`. Holds uniformly for both units and non-units (`0 = -0`). -/
theorem odd_char_reflection (hN : N ≥ 2) {χ : DirichletChar N R} (hodd : χ.IsOdd)
    {a : Nat} (ha : a ≤ N) :
    χ.eval (N - a) = StarDomain.neg (χ.eval a) := by
  calc χ.eval (N - a) = χ.eval ((N - a) % N) := (χ.eval_mod _).symm
    _ = χ.eval (((N - 1) * a) % N) := by rw [mul_pred_mod (by omega) ha]
    _ = χ.eval ((N - 1) * a) := χ.eval_mod _
    _ = StarDomain.mul (χ.eval (N - 1)) (χ.eval a) := χ.eval_mul _ _
    _ = StarDomain.mul (StarDomain.neg StarDomain.one) (χ.eval a) := by rw [hodd]
    _ = StarDomain.neg (χ.eval a) := by rw [StarDomain.neg_mul, StarDomain.one_mul]

/-- General odd-character congruence reflection: `(a + b) % N = 0 → χ(b) = -χ(a)`. -/
theorem odd_char_add_mod_zero (hN : N ≥ 2) {χ : DirichletChar N R} (hodd : χ.IsOdd)
    {a b : Nat} (hsum : (a + b) % N = 0) :
    χ.eval b = StarDomain.neg (χ.eval a) := by
  have hmod := (mod_add_zero_iff_mul_pred (by omega)).mp hsum
  calc χ.eval b = χ.eval (b % N) := (χ.eval_mod b).symm
    _ = χ.eval (((N - 1) * a) % N) := by rw [hmod]
    _ = χ.eval ((N - 1) * a) := χ.eval_mod _
    _ = StarDomain.mul (χ.eval (N - 1)) (χ.eval a) := χ.eval_mul _ _
    _ = StarDomain.mul (StarDomain.neg StarDomain.one) (χ.eval a) := by rw [hodd]
    _ = StarDomain.neg (χ.eval a) := by rw [StarDomain.neg_mul, StarDomain.one_mul]

/-- Even-character reflection: if `χ` is even (`χ(-1) = 1`), then `χ(N - a) = χ(a)`. -/
theorem even_char_reflection (hN : N ≥ 2) {χ : DirichletChar N R} (heven : χ.IsEven)
    {a : Nat} (ha : a ≤ N) :
    χ.eval (N - a) = χ.eval a := by
  calc χ.eval (N - a) = χ.eval ((N - a) % N) := (χ.eval_mod _).symm
    _ = χ.eval (((N - 1) * a) % N) := by rw [mul_pred_mod (by omega) ha]
    _ = χ.eval ((N - 1) * a) := χ.eval_mod _
    _ = StarDomain.mul (χ.eval (N - 1)) (χ.eval a) := χ.eval_mul _ _
    _ = StarDomain.mul StarDomain.one (χ.eval a) := by rw [heven]
    _ = χ.eval a := StarDomain.one_mul _

/-- Unitary conjugate inversion: if `b · bInv ≡ 1 (mod N)`, then `conj (χ b) = χ bInv`. -/
theorem eval_conj_eq_eval_inv {χ : DirichletChar N R} {b bInv : Nat}
    (hb : Nat.gcd b N = 1) (hinv : (b * bInv) % N = 1) :
    StarDomain.conj (χ.eval b) = χ.eval bInv := by
  have h1 : StarDomain.mul (χ.eval b) (χ.eval bInv) = StarDomain.one := by
    rw [← χ.eval_mul, ← χ.eval_mod, hinv, χ.eval_one]
  calc StarDomain.conj (χ.eval b)
      = StarDomain.mul (StarDomain.conj (χ.eval b)) StarDomain.one := (StarDomain.mul_one _).symm
    _ = StarDomain.mul (StarDomain.conj (χ.eval b)) (StarDomain.mul (χ.eval b) (χ.eval bInv)) := by
        rw [h1]
    _ = StarDomain.mul (StarDomain.mul (χ.eval b) (StarDomain.conj (χ.eval b))) (χ.eval bInv) := by
        rw [← StarDomain.mul_assoc, StarDomain.mul_comm (StarDomain.conj (χ.eval b)) (χ.eval b)]
    _ = StarDomain.mul StarDomain.one (χ.eval bInv) := by rw [χ.eval_unitary b hb]
    _ = χ.eval bInv := StarDomain.one_mul _

/-- Principal Dirichlet character modulo `N`: `1` on units, `0` on non-units. -/
def principal (N : Nat) : DirichletChar N R where
  eval a := if Nat.gcd a N == 1 then StarDomain.one else StarDomain.zero
  eval_zero_of_not_coprime a ha := by
    have h : (Nat.gcd a N == 1) = false := beq_false_of_ne ha
    simp [h]
  eval_mod a := by rw [gcd_mod_left]
  eval_mul a b := by
    by_cases ha : Nat.gcd a N = 1
    · by_cases hb : Nat.gcd b N = 1
      · have hab : Nat.gcd (a * b) N = 1 := coprime_mul ha hb
        simp [ha, hb, hab, StarDomain.one_mul]
      · have hab : Nat.gcd (a * b) N ≠ 1 := by
          intro h1
          have hd : Nat.gcd b N ∣ Nat.gcd (a * b) N :=
            Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left b N) (Nat.dvd_mul_left b a))
              (Nat.gcd_dvd_right b N)
          rw [h1] at hd
          exact hb (Nat.eq_one_of_dvd_one hd)
        simp [ha, hb, hab, StarDomain.mul_zero]
    · have hab : Nat.gcd (a * b) N ≠ 1 := by
        intro h1
        have hd : Nat.gcd a N ∣ Nat.gcd (a * b) N :=
          Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left a N) (Nat.dvd_mul_right a b))
            (Nat.gcd_dvd_right a N)
        rw [h1] at hd
        exact ha (Nat.eq_one_of_dvd_one hd)
      simp [ha, hab, StarDomain.zero_mul]
  eval_one := by simp
  eval_unitary a ha := by simp [ha, StarDomain.conj_one, StarDomain.one_mul]

/-- Pointwise product of two Dirichlet characters modulo `N`. -/
def mul (χ ψ : DirichletChar N R) : DirichletChar N R where
  eval a := StarDomain.mul (χ.eval a) (ψ.eval a)
  eval_zero_of_not_coprime a ha := by
    rw [χ.eval_zero_of_not_coprime a ha, StarDomain.zero_mul]
  eval_mod a := by rw [χ.eval_mod, ψ.eval_mod]
  eval_mul a b := by
    rw [χ.eval_mul, ψ.eval_mul]
    rw [StarDomain.mul_assoc, ← StarDomain.mul_assoc (χ.eval b),
      StarDomain.mul_comm (χ.eval b) (ψ.eval a), StarDomain.mul_assoc, ← StarDomain.mul_assoc]
  eval_one := by rw [χ.eval_one, ψ.eval_one, StarDomain.one_mul]
  eval_unitary a ha := by
    rw [StarDomain.conj_mul]
    calc StarDomain.mul (StarDomain.mul (χ.eval a) (ψ.eval a))
            (StarDomain.mul (StarDomain.conj (χ.eval a)) (StarDomain.conj (ψ.eval a)))
        = StarDomain.mul (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval a)))
            (StarDomain.mul (ψ.eval a) (StarDomain.conj (ψ.eval a))) := by
          rw [StarDomain.mul_assoc, ← StarDomain.mul_assoc (ψ.eval a),
            StarDomain.mul_comm (ψ.eval a) (StarDomain.conj (χ.eval a)),
            StarDomain.mul_assoc, ← StarDomain.mul_assoc]
      _ = StarDomain.mul StarDomain.one StarDomain.one := by
          rw [χ.eval_unitary a ha, ψ.eval_unitary a ha]
      _ = StarDomain.one := StarDomain.one_mul _

/-- **First Orthogonality Relation** (summing over `(ℤ/Nℤ)ˣ`):
    the character sum over units equals `φ(N)` if `χ = χ₀` and `0` otherwise. -/
theorem first_orthogonality (hN : N ≥ 2) (χ : DirichletChar N R) :
    (χ = principal N →
      StarDomain.listSum ((unitsList N).map χ.eval) = StarDomain.natCast (totient N)) ∧
    (χ ≠ principal N →
      StarDomain.listSum ((unitsList N).map χ.eval) = StarDomain.zero) := by
  constructor
  · rintro rfl
    have hcongr : StarDomain.listSum ((unitsList N).map (principal N (R := R)).eval) =
        StarDomain.listSum ((unitsList N).map (fun _ => StarDomain.one)) := by
      apply StarDomain.listSum_map_congr
      intro u hu
      have hu' := (mem_unitsList.mp hu).2
      simp [principal, hu']
    rw [hcongr, StarDomain.listSum_map_const_one]
    rfl
  · intro hne
    -- There exists a unit u with χ(u) ≠ 1
    have hex : ∃ u, Nat.gcd u N = 1 ∧ χ.eval u ≠ StarDomain.one := by
      by_cases h : ∃ u, Nat.gcd u N = 1 ∧ χ.eval u ≠ StarDomain.one
      · exact h
      · exfalso; apply hne
        apply ext; intro a
        by_cases ha : Nat.gcd a N = 1
        · have heq : χ.eval a = StarDomain.one := by
            by_cases h1 : χ.eval a = StarDomain.one
            · exact h1
            · exact False.elim (h ⟨a, ha, h1⟩)
          simp [principal, ha, heq]
        · rw [χ.eval_zero_of_not_coprime a ha]
          simp [principal, ha]
    rcases hex with ⟨u, hu_cop, hu_ne⟩
    let S := StarDomain.listSum ((unitsList N).map χ.eval)
    have hshift : StarDomain.mul (χ.eval u) S = S := by
      calc StarDomain.mul (χ.eval u) S
          = StarDomain.listSum ((unitsList N).map (fun x => StarDomain.mul (χ.eval u) (χ.eval x))) :=
            (StarDomain.listSum_map_mul_left _ _ _).symm
        _ = StarDomain.listSum ((unitsList N).map (fun x => χ.eval ((u * x) % N))) := by
            apply StarDomain.listSum_map_congr
            intro x _
            rw [χ.eval_mod, χ.eval_mul]
        _ = StarDomain.listSum (((unitsList N).map (fun x => (u * x) % N)).map χ.eval) := by
            rw [List.map_map]; rfl
        _ = S := StarDomain.listSum_perm ((unitsList_mul_perm hN hu_cop).map χ.eval)
    have hzero : StarDomain.mul (StarDomain.sub (χ.eval u) StarDomain.one) S = StarDomain.zero := by
      rw [StarDomain.sub_mul, StarDomain.one_mul, hshift, StarDomain.sub_self]
    rcases StarDomain.mul_eq_zero hzero with h1 | h2
    · exact False.elim (hu_ne (StarDomain.sub_eq_zero_iff.mp h1))
    · exact h2

end DirichletChar

/-! ### 6. Complete Character System & Exact Odd-Character Orthogonality -/

/-- A complete character group `X_N` modulo `N ≥ 3` valued in `StarDomain R`:
    closed under pointwise multiplication, containing `χ₀`, duplicate-free, separating units,
    and equipped with a verified odd/even parity classifier. -/
structure CompleteCharacterSystem (N : Nat) (R : Type) [StarDomain R] where
  hN : N ≥ 3
  chars : List (DirichletChar N R)
  chars_nodup : chars.Nodup
  principal_mem : DirichletChar.principal N ∈ chars
  mul_perm : ∀ ψ ∈ chars, (chars.map (DirichletChar.mul ψ)).Perm chars
  separates_units : ∀ a, Nat.gcd a N = 1 → a % N ≠ 1 → ∃ ψ ∈ chars, ψ.eval a ≠ StarDomain.one
  isOddTag : DirichletChar N R → Bool
  isOddTag_spec : ∀ χ ∈ chars,
    (isOddTag χ = true → χ.IsOdd) ∧ (isOddTag χ = false → χ.IsEven)

namespace CompleteCharacterSystem

variable {N : Nat} {R : Type} [StarDomain R] (sys : CompleteCharacterSystem N R)

/-- The list of odd characters `X_N⁻ = {χ ∈ X_N : χ(-1) = -1}`. -/
def oddChars : List (DirichletChar N R) :=
  sys.chars.filter sys.isOddTag

/-- The list of even characters `X_N⁺ = {χ ∈ X_N : χ(-1) = +1}`. -/
def evenChars : List (DirichletChar N R) :=
  sys.chars.filter (fun χ => !sys.isOddTag χ)

/-- **Second Orthogonality at `1`**: summing `χ(a)` over all `χ ∈ X_N` detects `a ≡ 1 (mod N)`. -/
theorem second_orthogonality_one (a : Nat) :
    StarDomain.listSum (sys.chars.map (fun χ => χ.eval a)) =
      if Nat.gcd a N == 1 && a % N == 1 then StarDomain.natCast sys.chars.length
      else StarDomain.zero := by
  by_cases ha : Nat.gcd a N = 1
  · by_cases hmod : a % N = 1
    · simp only [ha, hmod, beq_self_eq_true, Bool.and_self, ↓reduceIte]
      have hcongr : StarDomain.listSum (sys.chars.map (fun χ => χ.eval a)) =
          StarDomain.listSum (sys.chars.map (fun _ => StarDomain.one)) := by
        apply StarDomain.listSum_map_congr
        intro χ _
        rw [← χ.eval_mod, hmod, χ.eval_one]
      rw [hcongr, StarDomain.listSum_map_const_one]
    · have hbf : (Nat.gcd a N == 1 && a % N == 1) = false := by
        simp [ha, beq_false_of_ne hmod]
      simp only [hbf, Bool.false_eq_true, ↓reduceIte]
      rcases sys.separates_units a ha hmod with ⟨ψ, hψ_mem, hψ_ne⟩
      let S := StarDomain.listSum (sys.chars.map (fun χ => χ.eval a))
      have hshift : StarDomain.mul (ψ.eval a) S = S := by
        calc StarDomain.mul (ψ.eval a) S
            = StarDomain.listSum (sys.chars.map (fun χ => StarDomain.mul (ψ.eval a) (χ.eval a))) :=
              (StarDomain.listSum_map_mul_left _ _ _).symm
          _ = StarDomain.listSum ((sys.chars.map (DirichletChar.mul ψ)).map (fun χ => χ.eval a)) := by
              rw [List.map_map]; rfl
          _ = S := StarDomain.listSum_perm ((sys.mul_perm ψ hψ_mem).map (fun χ => χ.eval a))
      have hzero : StarDomain.mul (StarDomain.sub (ψ.eval a) StarDomain.one) S = StarDomain.zero := by
        rw [StarDomain.sub_mul, StarDomain.one_mul, hshift, StarDomain.sub_self]
      rcases StarDomain.mul_eq_zero hzero with h1 | h2
      · exact False.elim (hψ_ne (StarDomain.sub_eq_zero_iff.mp h1))
      · exact h2
  · have hbf : (Nat.gcd a N == 1 && a % N == 1) = false := by
      simp [beq_false_of_ne ha]
    simp only [hbf, Bool.false_eq_true, ↓reduceIte]
    rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero)
      (fun χ _ => χ.eval_zero_of_not_coprime a ha)]
    exact StarDomain.listSum_map_zero _

/-- **Duality Theorem (`|X_N| = φ(N)`)**: proved directly by double-summing `∑_{u ∈ (ℤ/Nℤ)ˣ} ∑_{χ ∈ X_N} χ(u)`. -/
theorem card_chars_eq_totient : sys.chars.length = totient N := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  have hswap := StarDomain.listSum_swap (unitsList N) sys.chars (fun u χ => χ.eval u)
  -- LHS: inner sum over χ gives |X_N| at u = 1 and 0 elsewhere
  have h1mem : 1 ∈ unitsList N := mem_unitsList.mpr ⟨by omega, Nat.gcd_one_left N⟩
  have hlhs : StarDomain.listSum ((unitsList N).map (fun u =>
      StarDomain.listSum (sys.chars.map (fun χ => χ.eval u)))) =
      StarDomain.natCast sys.chars.length := by
    have hsingle := StarDomain.listSum_single_of_nodup (a := 1) (nodup_unitsList N) h1mem
      (f := fun u => StarDomain.listSum (sys.chars.map (fun χ => χ.eval u)))
      (by
        intro u hu hne
        rw [sys.second_orthogonality_one u]
        have hu' := mem_unitsList.mp hu
        have hmod : u % N ≠ 1 := by rw [Nat.mod_eq_of_lt hu'.1]; exact hne
        simp [hu'.2, beq_false_of_ne hmod])
    rw [hsingle, sys.second_orthogonality_one 1]
    have h1mod : 1 % N = 1 := Nat.mod_eq_of_lt (by omega)
    simp [h1mod]
  -- RHS: inner sum over u gives φ(N) at χ = χ₀ and 0 elsewhere
  have hrhs : StarDomain.listSum (sys.chars.map (fun χ =>
      StarDomain.listSum ((unitsList N).map (fun u => χ.eval u)))) =
      StarDomain.natCast (totient N) := by
    have hsingle := StarDomain.listSum_single_of_nodup
      (a := DirichletChar.principal N) sys.chars_nodup sys.principal_mem
      (f := fun χ => StarDomain.listSum ((unitsList N).map (fun u => χ.eval u)))
      (fun χ _ hne => (χ.first_orthogonality hN2).2 hne)
    rw [hsingle]
    exact (DirichletChar.principal N).first_orthogonality hN2 |>.1 rfl
  rw [hlhs, hrhs] at hswap
  exact StarDomain.natCast_injective hswap

/-- **Full Character Orthogonality on `(ℤ/Nℤ)ˣ`**:
    `∑_{χ ∈ X_N} χ(a) conj(χ(b)) = |X_N| · 1_{gcd(ab,N)=1} · 1_{a ≡ b mod N}`. -/
theorem full_char_orthogonality (a b : Nat) :
    StarDomain.listSum (sys.chars.map (fun χ => StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))) =
      if Nat.gcd a N == 1 && Nat.gcd b N == 1 && a % N == b % N then
        StarDomain.natCast sys.chars.length
      else StarDomain.zero := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  by_cases ha : Nat.gcd a N = 1
  · by_cases hb : Nat.gcd b N = 1
    · rcases exists_mod_inv hN2 hb with ⟨bInv, _, hbbInv, hbInv_cop⟩
      have hcongr : StarDomain.listSum
          (sys.chars.map (fun χ => StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))) =
          StarDomain.listSum (sys.chars.map (fun χ => χ.eval (a * bInv))) := by
        apply StarDomain.listSum_map_congr
        intro χ _
        rw [χ.eval_conj_eq_eval_inv hb hbbInv, χ.eval_mul]
      rw [hcongr, sys.second_orthogonality_one (a * bInv)]
      have hcop : Nat.gcd (a * bInv) N = 1 := coprime_mul ha hbInv_cop
      have hiff : (a * bInv) % N = 1 ↔ a % N = b % N := by
        constructor
        · intro h1
          calc a % N = (a * 1) % N := by rw [Nat.mul_one]
            _ = (a * ((b * bInv) % N)) % N := by rw [hbbInv]
            _ = (a * (b * bInv)) % N := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
            _ = ((a * bInv) * b) % N := by rw [← Nat.mul_assoc, Nat.mul_right_comm]
            _ = ((a * bInv) % N * (b % N)) % N := Nat.mul_mod _ _ _
            _ = (1 * (b % N)) % N := by rw [h1]
            _ = b % N := by rw [Nat.one_mul, Nat.mod_mod]
        · intro hmod
          calc (a * bInv) % N = ((a % N) * (bInv % N)) % N := Nat.mul_mod _ _ _
            _ = ((b % N) * (bInv % N)) % N := by rw [hmod]
            _ = (b * bInv) % N := (Nat.mul_mod _ _ _).symm
            _ = 1 := hbbInv
      by_cases hab : a % N = b % N
      · have h1 : (a * bInv) % N = 1 := hiff.mpr hab
        simp [ha, hb, hab, hcop, h1]
      · have hne : (a * bInv) % N ≠ 1 := fun h => hab (hiff.mp h)
        simp [ha, hb, hcop, beq_false_of_ne hab, beq_false_of_ne hne]
    · have hbf : (Nat.gcd a N == 1 && Nat.gcd b N == 1 && a % N == b % N) = false := by
        simp [ha, beq_false_of_ne hb]
      simp only [hbf, Bool.false_eq_true, ↓reduceIte]
      rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (fun χ _ => by
        rw [χ.eval_zero_of_not_coprime b hb, StarDomain.conj_zero, StarDomain.mul_zero])]
      exact StarDomain.listSum_map_zero _
  · have hbf : (Nat.gcd a N == 1 && Nat.gcd b N == 1 && a % N == b % N) = false := by
      simp [beq_false_of_ne ha]
    simp only [hbf, Bool.false_eq_true, ↓reduceIte]
    rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (fun χ _ => by
      rw [χ.eval_zero_of_not_coprime a ha, StarDomain.zero_mul])]
    exact StarDomain.listSum_map_zero _

/-- Helper: `2 · 1_{odd}(χ) = 1 - χ(N - 1)` for every `χ ∈ X_N`. -/
theorem odd_indicator_algebra {χ : DirichletChar N R} (hχ : χ ∈ sys.chars) (v : R) :
    StarDomain.mul (StarDomain.natCast 2) (if sys.isOddTag χ then v else StarDomain.zero) =
      StarDomain.sub v (StarDomain.mul (χ.eval (N - 1)) v) := by
  have hspec := sys.isOddTag_spec χ hχ
  cases htag : sys.isOddTag χ
  · have heven : χ.eval (N - 1) = StarDomain.one := hspec.2 htag
    simp only [Bool.false_eq_true, ↓reduceIte, StarDomain.mul_zero, heven, StarDomain.one_mul,
      StarDomain.sub_self]
  · have hodd : χ.eval (N - 1) = StarDomain.neg StarDomain.one := hspec.1 htag
    simp only [↓reduceIte, hodd, StarDomain.neg_mul, StarDomain.one_mul]
    unfold StarDomain.sub
    rw [StarDomain.neg_neg, StarDomain.mul_two]

/-- Helper: `2 · 1_{even}(χ) = 1 + χ(N - 1)` for every `χ ∈ X_N`. -/
theorem even_indicator_algebra {χ : DirichletChar N R} (hχ : χ ∈ sys.chars) (v : R) :
    StarDomain.mul (StarDomain.natCast 2) (if !sys.isOddTag χ then v else StarDomain.zero) =
      StarDomain.add v (StarDomain.mul (χ.eval (N - 1)) v) := by
  have hspec := sys.isOddTag_spec χ hχ
  cases htag : sys.isOddTag χ
  · have heven : χ.eval (N - 1) = StarDomain.one := hspec.2 htag
    simp only [Bool.not_false, ↓reduceIte, heven, StarDomain.one_mul, StarDomain.mul_two]
  · have hodd : χ.eval (N - 1) = StarDomain.neg StarDomain.one := hspec.1 htag
    simp only [Bool.not_true, Bool.false_eq_true, ↓reduceIte, StarDomain.mul_zero,
      hodd, StarDomain.neg_mul, StarDomain.one_mul, StarDomain.add_neg_cancel]

/-- **Exact Odd-Character Orthogonality Identity (Li & Liu 2026, Eq. (2.1))**:
    `2 ∑_{χ ∈ X_N⁻} χ(a) conj(χ(b)) = |X_N| · 1_{gcd(ab,N)=1} · (1_{a ≡ b mod N} - 1_{a ≡ -b mod N})`. -/
theorem odd_char_orthogonality (a b : Nat) :
    StarDomain.mul (StarDomain.natCast 2)
      (StarDomain.listSum (sys.oddChars.map (fun χ =>
        StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b))))) =
      if Nat.gcd a N == 1 && Nat.gcd b N == 1 then
        StarDomain.sub
          (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
          (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero)
      else StarDomain.zero := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  unfold oddChars
  rw [StarDomain.listSum_filter_eq_sum_ite, ← StarDomain.listSum_map_mul_left]
  rw [StarDomain.listSum_map_congr (fun χ hχ => sys.odd_indicator_algebra hχ _)]
  rw [StarDomain.listSum_map_sub]
  have hsecond : StarDomain.listSum (sys.chars.map (fun χ =>
      StarDomain.mul (χ.eval (N - 1)) (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b))))) =
      StarDomain.listSum (sys.chars.map (fun χ =>
        StarDomain.mul (χ.eval ((N - 1) * a)) (StarDomain.conj (χ.eval b)))) := by
    apply StarDomain.listSum_map_congr
    intro χ _
    rw [χ.eval_mul, StarDomain.mul_assoc]
  rw [hsecond, sys.full_char_orthogonality a b, sys.full_char_orthogonality ((N - 1) * a) b]
  by_cases ha : Nat.gcd a N = 1
  · by_cases hb : Nat.gcd b N = 1
    · have hma : Nat.gcd ((N - 1) * a) N = 1 := coprime_mul (coprime_pred hN2) ha
      have hiff : ((N - 1) * a) % N = b % N ↔ (a + b) % N = 0 := by
        rw [mod_add_zero_iff_mul_pred (by omega), eq_comm]
      simp only [ha, hb, hma, beq_self_eq_true, Bool.and_self, Bool.true_and, ↓reduceIte]
      congr 1
      by_cases hsum : (a + b) % N = 0
      · have hm := hiff.mpr hsum
        simp [hsum, hm]
      · have hnm : ((N - 1) * a) % N ≠ b % N := fun h => hsum (hiff.mp h)
        simp [beq_false_of_ne hsum, beq_false_of_ne hnm]
    · simp [ha, beq_false_of_ne hb, StarDomain.sub_self]
  · have hnma : Nat.gcd ((N - 1) * a) N ≠ 1 := by
      intro h1
      have hcop := coprime_mul (coprime_pred hN2) h1
      have hassoc : (N - 1) * ((N - 1) * a) = ((N - 1) * (N - 1)) * a := (Nat.mul_assoc _ _ _).symm
      rw [hassoc, ← gcd_mod_left, Nat.mul_mod, pred_mul_pred_mod hN2, Nat.one_mul,
        Nat.mod_mod, gcd_mod_left] at hcop
      exact ha hcop
    simp [beq_false_of_ne ha, beq_false_of_ne hnma, StarDomain.sub_self]

/-- **Exact Even-Character Orthogonality Identity**:
    `2 ∑_{χ ∈ X_N⁺} χ(a) conj(χ(b)) = |X_N| · 1_{gcd(ab,N)=1} · (1_{a ≡ b mod N} + 1_{a ≡ -b mod N})`. -/
theorem even_char_orthogonality (a b : Nat) :
    StarDomain.mul (StarDomain.natCast 2)
      (StarDomain.listSum (sys.evenChars.map (fun χ =>
        StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b))))) =
      if Nat.gcd a N == 1 && Nat.gcd b N == 1 then
        StarDomain.add
          (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
          (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero)
      else StarDomain.zero := by
  have hN2 : N ≥ 2 := by have := sys.hN; omega
  unfold evenChars
  rw [StarDomain.listSum_filter_eq_sum_ite, ← StarDomain.listSum_map_mul_left]
  rw [StarDomain.listSum_map_congr (fun χ hχ => sys.even_indicator_algebra hχ _)]
  rw [StarDomain.listSum_map_add]
  have hsecond : StarDomain.listSum (sys.chars.map (fun χ =>
      StarDomain.mul (χ.eval (N - 1)) (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b))))) =
      StarDomain.listSum (sys.chars.map (fun χ =>
        StarDomain.mul (χ.eval ((N - 1) * a)) (StarDomain.conj (χ.eval b)))) := by
    apply StarDomain.listSum_map_congr
    intro χ _
    rw [χ.eval_mul, StarDomain.mul_assoc]
  rw [hsecond, sys.full_char_orthogonality a b, sys.full_char_orthogonality ((N - 1) * a) b]
  by_cases ha : Nat.gcd a N = 1
  · by_cases hb : Nat.gcd b N = 1
    · have hma : Nat.gcd ((N - 1) * a) N = 1 := coprime_mul (coprime_pred hN2) ha
      have hiff : ((N - 1) * a) % N = b % N ↔ (a + b) % N = 0 := by
        rw [mod_add_zero_iff_mul_pred (by omega), eq_comm]
      simp only [ha, hb, hma, beq_self_eq_true, Bool.and_self, Bool.true_and, ↓reduceIte]
      congr 1
      by_cases hsum : (a + b) % N = 0
      · have hm := hiff.mpr hsum
        simp [hsum, hm]
      · have hnm : ((N - 1) * a) % N ≠ b % N := fun h => hsum (hiff.mp h)
        simp [beq_false_of_ne hsum, beq_false_of_ne hnm]
    · simp [ha, beq_false_of_ne hb, StarDomain.zero_add]
  · have hnma : Nat.gcd ((N - 1) * a) N ≠ 1 := by
      intro h1
      have hcop := coprime_mul (coprime_pred hN2) h1
      have hassoc : (N - 1) * ((N - 1) * a) = ((N - 1) * (N - 1)) * a := (Nat.mul_assoc _ _ _).symm
      rw [hassoc, ← gcd_mod_left, Nat.mul_mod, pred_mul_pred_mod hN2, Nat.one_mul,
        Nat.mod_mod, gcd_mod_left] at hcop
      exact ha hcop
    simp [beq_false_of_ne ha, beq_false_of_ne hnma, StarDomain.zero_add]

/-- Exactly half of all Dirichlet characters modulo `N ≥ 3` are odd: `2 · |X_N⁻| = |X_N| = φ(N)`. -/
theorem odd_char_count : 2 * sys.oddChars.length = sys.chars.length := by
  have hN := sys.hN
  have h1 := sys.odd_char_orthogonality 1 1
  have h2ne0 : (1 + 1) % N ≠ 0 := by
    rw [Nat.mod_eq_of_lt (by omega)]; omega
  have hcongr : StarDomain.listSum (sys.oddChars.map (fun χ =>
      StarDomain.mul (χ.eval 1) (StarDomain.conj (χ.eval 1)))) =
      StarDomain.natCast sys.oddChars.length := by
    rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.one) (fun χ _ => by
      rw [χ.eval_one, StarDomain.conj_one, StarDomain.one_mul])]
    exact StarDomain.listSum_map_const_one _
  rw [hcongr] at h1
  simp only [Nat.gcd_one_left, beq_self_eq_true, Bool.and_self, ↓reduceIte,
    beq_false_of_ne h2ne0, Bool.false_eq_true, StarDomain.sub_zero] at h1
  have hnat : StarDomain.mul (StarDomain.natCast (R := R) 2)
      (StarDomain.natCast sys.oddChars.length) =
      StarDomain.natCast (2 * sys.oddChars.length) := by
    rw [StarDomain.mul_two]
    have hadd : ∀ m n : Nat, StarDomain.add (StarDomain.natCast (R := R) m) (StarDomain.natCast n) =
        StarDomain.natCast (m + n) := by
      intro m n
      induction n with
      | zero => simp [StarDomain.natCast, StarDomain.add_zero]
      | succ k ih =>
        simp only [StarDomain.natCast, ← StarDomain.add_assoc, ih]
        rfl
    rw [hadd]
    congr 1; omega
  rw [hnat] at h1
  exact StarDomain.natCast_injective h1

theorem odd_char_count_totient : 2 * sys.oddChars.length = totient N := by
  rw [sys.odd_char_count, sys.card_chars_eq_totient]

/-! ### 7. Exact Odd-Character Goldbach Extraction Identity (Li & Liu Eq. (2.2)–(2.3)) -/

/-- Exact diagonal sum `D(N) = ∑_{0 < a < N, (a,N)=1} f(a)²`. -/
def diagSum (f : Nat → R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f a) else StarDomain.zero))

/-- Weighted coprime Goldbach correlation `G(N) = ∑_{0 < a < N, (a,N)=1} f(a) f(N - a)`. -/
def goldbachWeightedCoprime (f : Nat → R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f (N - a)) else StarDomain.zero))

/-- Character exponential sum `P_χ = ∑_{0 < a < N} f(a) χ(a)`. -/
def charSum (f : Nat → R) (χ : DirichletChar N R) : R :=
  StarDomain.listSum ((List.range N).map (fun a =>
    if 0 < a then StarDomain.mul (f a) (χ.eval a) else StarDomain.zero))

/-- Conjugate character sum `∑_{0 < b < N} f(b) conj(χ(b))`. -/
def charSumConj (f : Nat → R) (χ : DirichletChar N R) : R :=
  StarDomain.listSum ((List.range N).map (fun b =>
    if 0 < b then StarDomain.mul (f b) (StarDomain.conj (χ.eval b)) else StarDomain.zero))

/-- For any self-conjugate ("real-valued") weight `f`, `charSumConj f χ = conj (charSum f χ)`. -/
theorem charSumConj_eq_conj {f : Nat → R} (hreal : ∀ a, StarDomain.conj (f a) = f a)
    (χ : DirichletChar N R) :
    charSumConj (N := N) f χ = StarDomain.conj (charSum (N := N) f χ) := by
  unfold charSumConj charSum
  rw [← StarDomain.listSum_map_conj]
  apply StarDomain.listSum_map_congr
  intro a _
  by_cases ha : 0 < a
  · simp [ha, StarDomain.conj_mul, hreal]
  · simp [ha, StarDomain.conj_zero]

/-- Odd-character second moment `M_odd(N) = ∑_{χ ∈ X_N⁻} P_χ · P̄_χ` (equals `∑ |P_χ|²` for real `f`). -/
def oddCharMoment (f : Nat → R) : R :=
  StarDomain.listSum (sys.oddChars.map (fun χ =>
    StarDomain.mul (charSum (N := N) f χ) (charSumConj (N := N) f χ)))

/-- **Exact Odd-Character Goldbach Extraction Identity (Li & Liu 2026, Eq. (2.2)–(2.3))**:
    For ANY weight `f : Nat → R`,
        `2 · M_odd(N) = |X_N| · (D(N) - G(N))`,
    equivalently
        `φ(N) · G(N) = φ(N) · D(N) - 2 · M_odd(N)`. -/
theorem odd_char_goldbach_extraction (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast 2) (sys.oddCharMoment f) =
      StarDomain.mul (StarDomain.natCast sys.chars.length)
        (StarDomain.sub (diagSum (N := N) f) (goldbachWeightedCoprime (N := N) f)) := by
  have hN := sys.hN
  have hN2 : N ≥ 2 := by omega
  -- Step 1: Expand P_χ · P̄_χ as a double sum over a, b ∈ range N and pull ∑_{χ ∈ X_N⁻} inside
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
  unfold oddCharMoment
  rw [StarDomain.listSum_map_congr (fun χ _ => hexpand χ)]
  -- Swap χ with a, then χ with b
  rw [StarDomain.listSum_swap]
  have hswap2 : StarDomain.listSum ((List.range N).map (fun a =>
      StarDomain.listSum (sys.oddChars.map (fun χ =>
        StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < a && 0 < b then
            StarDomain.mul (StarDomain.mul (f a) (f b))
              (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))
          else StarDomain.zero)))))) =
      StarDomain.listSum ((List.range N).map (fun a =>
        StarDomain.listSum ((List.range N).map (fun b =>
          StarDomain.listSum (sys.oddChars.map (fun χ =>
            if 0 < a && 0 < b then
              StarDomain.mul (StarDomain.mul (f a) (f b))
                (StarDomain.mul (χ.eval a) (StarDomain.conj (χ.eval b)))
            else StarDomain.zero)))))) := by
    apply StarDomain.listSum_map_congr
    intro a _
    exact StarDomain.listSum_swap sys.oddChars (List.range N) _
  rw [hswap2]
  -- Pull factor 2 inside both range sums
  rw [← StarDomain.listSum_map_mul_left]
  rw [StarDomain.listSum_map_congr (g := fun a =>
      StarDomain.listSum ((List.range N).map (fun b =>
        if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
          StarDomain.mul (StarDomain.mul (f a) (f b))
            (StarDomain.sub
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
        StarDomain.mul_assoc, sys.odd_char_orthogonality a b]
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
  -- Step 2: Evaluate the inner sum over b ∈ 0..N-1 for each a ∈ 0..N-1
  -- Using range_eq_iff_mod_eq (b = a) and range_add_eq_iff_mod_add_zero (b = N - a)!
  have hinner : ∀ a ∈ List.range N,
      StarDomain.listSum ((List.range N).map (fun b =>
        if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
          StarDomain.mul (StarDomain.mul (f a) (f b))
            (StarDomain.sub
              (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
              (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero))
        else StarDomain.zero)) =
      StarDomain.mul (StarDomain.natCast sys.chars.length)
        (StarDomain.sub
          (if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f a) else StarDomain.zero)
          (if 0 < a && Nat.gcd a N == 1 then StarDomain.mul (f a) (f (N - a)) else StarDomain.zero)) := by
    intro a ha_mem
    have ha_lt : a < N := List.mem_range.mp ha_mem
    by_cases ha_ok : 0 < a ∧ Nat.gcd a N = 1
    · rcases ha_ok with ⟨ha0, ha_cop⟩
      have hcond : (0 < a && Nat.gcd a N == 1) = true := by simp [ha0, ha_cop]
      simp only [hcond, ↓reduceIte]
      -- Split inner sum into diagonal piece (b = a) minus anti-diagonal piece (b = N - a)
      have hsplit : StarDomain.listSum ((List.range N).map (fun b =>
          if 0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1 then
            StarDomain.mul (StarDomain.mul (f a) (f b))
              (StarDomain.sub
                (if a % N == b % N then StarDomain.natCast sys.chars.length else StarDomain.zero)
                (if (a + b) % N == 0 then StarDomain.natCast sys.chars.length else StarDomain.zero))
          else StarDomain.zero)) =
          StarDomain.sub
            (StarDomain.listSum ((List.range N).map (fun b =>
              if 0 < b && Nat.gcd b N == 1 && a % N == b % N then
                StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
              else StarDomain.zero)))
            (StarDomain.listSum ((List.range N).map (fun b =>
              if 0 < b && Nat.gcd b N == 1 && (a + b) % N == 0 then
                StarDomain.mul (StarDomain.natCast sys.chars.length) (StarDomain.mul (f a) (f b))
              else StarDomain.zero))) := by
        rw [← StarDomain.listSum_map_sub]
        apply StarDomain.listSum_map_congr
        intro b _
        by_cases hb : 0 < b ∧ Nat.gcd b N = 1
        · rcases hb with ⟨hb0, hb_cop⟩
          simp only [ha0, hb0, ha_cop, hb_cop, decide_true, beq_self_eq_true, Bool.and_self,
            Bool.true_and, ↓reduceIte, StarDomain.mul_sub]
          congr 1
          · by_cases hm : a % N = b % N
            · simp [hm, StarDomain.mul_comm]
            · simp [beq_false_of_ne hm, StarDomain.mul_zero]
          · by_cases hs : (a + b) % N = 0
            · simp [hs, StarDomain.mul_comm]
            · simp [beq_false_of_ne hs, StarDomain.mul_zero]
        · have hbf : (0 < b && Nat.gcd b N == 1) = false := by
            cases h1 : decide (0 < b) <;> cases h2 : (Nat.gcd b N == 1) <;> simp_all
          simp [ha0, ha_cop, hbf, StarDomain.sub_self]
      rw [hsplit]
      -- Diagonal inner sum collapses to b = a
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
      -- Anti-diagonal inner sum collapses to b = N - a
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
      rw [hdiag, hanti, StarDomain.mul_sub]
    · have hbf : (0 < a && Nat.gcd a N == 1) = false := by
        cases h1 : decide (0 < a) <;> cases h2 : (Nat.gcd a N == 1) <;> simp_all
      simp only [hbf, Bool.false_eq_true, ↓reduceIte, StarDomain.sub_self, StarDomain.mul_zero]
      rw [StarDomain.listSum_map_congr (g := fun _ => StarDomain.zero) (by
        intro b _
        have hbf2 : (0 < a && 0 < b && Nat.gcd a N == 1 && Nat.gcd b N == 1) = false := by
          cases h1 : decide (0 < a) <;> cases h2 : (Nat.gcd a N == 1) <;> simp_all
        simp [hbf2])]
      exact StarDomain.listSum_map_zero _
  rw [StarDomain.listSum_map_congr hinner]
  rw [StarDomain.listSum_map_mul_left, StarDomain.listSum_map_sub]
  rfl

/-- Rearranged Li & Liu Eq. (2.2) form:
    `φ(N) · G(N) = φ(N) · D(N) - 2 · M_odd(N)`. -/
theorem odd_char_goldbach_formula (f : Nat → R) :
    StarDomain.mul (StarDomain.natCast (totient N)) (goldbachWeightedCoprime (N := N) f) =
      StarDomain.sub
        (StarDomain.mul (StarDomain.natCast (totient N)) (diagSum (N := N) f))
        (StarDomain.mul (StarDomain.natCast 2) (sys.oddCharMoment f)) := by
  rw [← sys.card_chars_eq_totient, sys.odd_char_goldbach_extraction f, StarDomain.mul_sub]
  unfold StarDomain.sub
  rw [StarDomain.neg_add, StarDomain.neg_neg, StarDomain.add_comm (StarDomain.neg _),
    ← StarDomain.add_assoc,
    StarDomain.add_comm (StarDomain.mul (StarDomain.natCast sys.chars.length) (diagSum (N := N) f)),
    StarDomain.add_assoc, StarDomain.add_neg_cancel, StarDomain.add_zero]

end CompleteCharacterSystem

/-! ### 8. Concrete Non-Vacuity Instances (`Int`, Moduli `N = 8, 12, 24`) -/

/-- Concrete `StarDomain Int` with trivial involution `conj = id` (real Dirichlet characters). -/
instance instStarDomainInt : StarDomain Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  conj := id
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add
  mul_eq_zero := Int.mul_eq_zero.mp
  conj_zero := rfl
  conj_one := rfl
  conj_add := fun _ _ => rfl
  conj_neg := fun _ => rfl
  conj_mul := fun _ _ => rfl
  conj_conj := fun _ => rfl
  one_ne_zero := by decide
  natCast_inj := fun m n h => by
    have hcast : ∀ k : Nat, natMulOne (0 : Int) 1 (· + ·) k = (k : Int) := by
      intro k
      induction k with
      | zero => rfl
      | succ j ih => simp [natMulOne, ih]
    rw [hcast m, hcast n] at h
    exact Int.ofNat.inj h

/-- Helper builder for concrete real characters modulo `N` from a lookup function on `0..N-1`
    verified exhaustively on residues `a, b < N`. -/
def mkRealChar (N : Nat) (hN : N ≥ 2) (f : Nat → Int)
    (hcop : ∀ a < N, Nat.gcd a N ≠ 1 → f a = 0)
    (hmul : ∀ a < N, ∀ b < N, f ((a * b) % N) = f a * f b)
    (hone : f 1 = 1)
    (hsq : ∀ a < N, Nat.gcd a N = 1 → f a * f a = 1) : DirichletChar N Int where
  eval a := f (a % N)
  eval_zero_of_not_coprime a ha := by
    apply hcop (a % N) (Nat.mod_lt a (by omega))
    rw [gcd_mod_left]; exact ha
  eval_mod a := by rw [Nat.mod_mod]
  eval_mul a b := by
    rw [Nat.mul_mod]
    exact hmul (a % N) (Nat.mod_lt a (by omega)) (b % N) (Nat.mod_lt b (by omega))
  eval_one := by rw [Nat.mod_eq_of_lt (by omega)]; exact hone
  eval_unitary a ha := by
    apply hsq (a % N) (Nat.mod_lt a (by omega))
    rw [gcd_mod_left]; exact ha

/-! #### Explicit Complete Character System for `N = 8` (`(ℤ/8ℤ)ˣ = {1, 3, 5, 7} ≅ C₂ × C₂`) -/

def chi8_0 : DirichletChar 8 Int :=
  mkRealChar 8 (by decide) (fun a => if Nat.gcd a 8 == 1 then 1 else 0)
    (by decide) (by decide) (by decide) (by decide)

def chi8_1 : DirichletChar 8 Int :=
  mkRealChar 8 (by decide)
    (fun a => match a with | 1 => 1 | 3 => 1 | 5 => -1 | 7 => -1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

def chi8_2 : DirichletChar 8 Int :=
  mkRealChar 8 (by decide)
    (fun a => match a with | 1 => 1 | 3 => -1 | 5 => 1 | 7 => -1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

def chi8_3 : DirichletChar 8 Int :=
  mkRealChar 8 (by decide)
    (fun a => match a with | 1 => 1 | 3 => -1 | 5 => -1 | 7 => 1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

private theorem char8_ext {χ ψ : DirichletChar 8 Int}
    (h : ∀ a < 8, χ.eval a = ψ.eval a) : χ = ψ := by
  apply DirichletChar.ext
  intro a
  rw [← χ.eval_mod, ← ψ.eval_mod]
  exact h (a % 8) (Nat.mod_lt a (by decide))

/-- Verified `CompleteCharacterSystem 8 Int` with all 4 Dirichlet characters mod 8
    (2 even: `chi8_0, chi8_3`; 2 odd: `chi8_1, chi8_2`). -/
def sys8 : CompleteCharacterSystem 8 Int where
  hN := by decide
  chars := [chi8_0, chi8_1, chi8_2, chi8_3]
  chars_nodup := by
    have h01 : chi8_0 ≠ chi8_1 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    have h02 : chi8_0 ≠ chi8_2 := fun h => by have := congrArg (fun c => c.eval 3) h; contradiction
    have h03 : chi8_0 ≠ chi8_3 := fun h => by have := congrArg (fun c => c.eval 3) h; contradiction
    have h12 : chi8_1 ≠ chi8_2 := fun h => by have := congrArg (fun c => c.eval 3) h; contradiction
    have h13 : chi8_1 ≠ chi8_3 := fun h => by have := congrArg (fun c => c.eval 3) h; contradiction
    have h23 : chi8_2 ≠ chi8_3 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    simp [List.Nodup, h01, h02, h03, h12, h13, h23]
  principal_mem := by
    have hp : DirichletChar.principal 8 (R := Int) = chi8_0 := char8_ext (by decide)
    rw [hp]; simp
  mul_perm := by
    intro ψ hψ
    have h0 : DirichletChar.mul chi8_0 chi8_0 = chi8_0 := char8_ext (by decide)
    have h01 : DirichletChar.mul chi8_0 chi8_1 = chi8_1 := char8_ext (by decide)
    have h02 : DirichletChar.mul chi8_0 chi8_2 = chi8_2 := char8_ext (by decide)
    have h03 : DirichletChar.mul chi8_0 chi8_3 = chi8_3 := char8_ext (by decide)
    have h10 : DirichletChar.mul chi8_1 chi8_0 = chi8_1 := char8_ext (by decide)
    have h11 : DirichletChar.mul chi8_1 chi8_1 = chi8_0 := char8_ext (by decide)
    have h12 : DirichletChar.mul chi8_1 chi8_2 = chi8_3 := char8_ext (by decide)
    have h13 : DirichletChar.mul chi8_1 chi8_3 = chi8_2 := char8_ext (by decide)
    have h20 : DirichletChar.mul chi8_2 chi8_0 = chi8_2 := char8_ext (by decide)
    have h21 : DirichletChar.mul chi8_2 chi8_1 = chi8_3 := char8_ext (by decide)
    have h22 : DirichletChar.mul chi8_2 chi8_2 = chi8_0 := char8_ext (by decide)
    have h23 : DirichletChar.mul chi8_2 chi8_3 = chi8_1 := char8_ext (by decide)
    have h30 : DirichletChar.mul chi8_3 chi8_0 = chi8_3 := char8_ext (by decide)
    have h31 : DirichletChar.mul chi8_3 chi8_1 = chi8_2 := char8_ext (by decide)
    have h32 : DirichletChar.mul chi8_3 chi8_2 = chi8_1 := char8_ext (by decide)
    have h33 : DirichletChar.mul chi8_3 chi8_3 = chi8_0 := char8_ext (by decide)
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hψ
    rcases hψ with rfl | rfl | rfl | rfl
    · simp only [List.map_cons, List.map_nil, h0, h01, h02, h03]
      exact List.Perm.refl _
    · simp only [List.map_cons, List.map_nil, h10, h11, h12, h13]
      exact (List.Perm.swap chi8_0 chi8_1 _).trans
        (List.Perm.cons chi8_0 (List.Perm.cons chi8_1 (List.Perm.swap chi8_2 chi8_3 [])))
    · simp only [List.map_cons, List.map_nil, h20, h21, h22, h23]
      have p1 : [chi8_2, chi8_3, chi8_0, chi8_1].Perm [chi8_0, chi8_1, chi8_2, chi8_3] := by
        exact List.perm_append_comm (l₁ := [chi8_2, chi8_3]) (l₂ := [chi8_0, chi8_1])
      exact p1
    · simp only [List.map_cons, List.map_nil, h30, h31, h32, h33]
      have p1 : [chi8_3, chi8_2, chi8_1, chi8_0].Perm [chi8_1, chi8_0, chi8_3, chi8_2] :=
        List.perm_append_comm (l₁ := [chi8_3, chi8_2]) (l₂ := [chi8_1, chi8_0])
      exact p1.trans ((List.Perm.swap chi8_0 chi8_1 _).trans
        (List.Perm.cons chi8_0 (List.Perm.cons chi8_1 (List.Perm.swap chi8_2 chi8_3 []))))
  separates_units := by
    intro a ha hmod
    have hlt : a % 8 < 8 := Nat.mod_lt a (by decide)
    have hg : Nat.gcd (a % 8) 8 = 1 := by rw [gcd_mod_left]; exact ha
    have hcases : a % 8 = 3 ∨ a % 8 = 5 ∨ a % 8 = 7 := by
      have : ∀ r < 8, Nat.gcd r 8 = 1 → r ≠ 1 → r = 3 ∨ r = 5 ∨ r = 7 := by decide
      exact this (a % 8) hlt hg hmod
    rcases hcases with h3 | h5 | h7
    · refine ⟨chi8_2, by simp, ?_⟩
      rw [← chi8_2.eval_mod, h3]; decide
    · refine ⟨chi8_1, by simp, ?_⟩
      rw [← chi8_1.eval_mod, h5]; decide
    · refine ⟨chi8_1, by simp, ?_⟩
      rw [← chi8_1.eval_mod, h7]; decide
  isOddTag χ := decide (χ.eval 7 = -1)
  isOddTag_spec := by
    intro χ hψ
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hψ
    rcases hψ with rfl | rfl | rfl | rfl <;>
    exact ⟨by intro h; simp [DirichletChar.IsOdd] at h ⊢; exact h,
           by intro h; simp [DirichletChar.IsEven, StarDomain.one, chi8_0, chi8_1, chi8_2, chi8_3,
             mkRealChar] at h ⊢⟩

/-- Concrete Goldbach extraction check at `N = 8` with prime indicator `f = 1_prime`:
    primes coprime to 8 in `(0,8)` are `{3, 5, 7}` → `D(8) = 3`, `M_odd(8) = 2`,
    and `φ(8) · G(8) = 4 · 3 - 2 · 2 = 8`, hence `G(8) = 2` (pairs `(3,5)` and `(5,3)`)! -/
theorem goldbach_extraction_8_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    CompleteCharacterSystem.diagSum (N := 8) f = 3 ∧
    sys8.oddCharMoment f = 2 ∧
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 8) f = 2 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  have hd : CompleteCharacterSystem.diagSum (N := 8) f = 3 := by decide
  have hg : CompleteCharacterSystem.goldbachWeightedCoprime (N := 8) f = 2 := by decide
  refine ⟨hd, ?_, hg⟩
  have h := sys8.odd_char_goldbach_extraction f
  change (2 : Int) * sys8.oddCharMoment f =
      (4 : Int) * (CompleteCharacterSystem.diagSum (N := 8) f -
           CompleteCharacterSystem.goldbachWeightedCoprime (N := 8) f) at h
  rw [hd, hg] at h
  dsimp only [f] at h ⊢
  omega

/-! #### Explicit Complete Character System for `N = 12` (`(ℤ/12ℤ)ˣ = {1, 5, 7, 11} ≅ C₂ × C₂`) -/

def chi12_0 : DirichletChar 12 Int :=
  mkRealChar 12 (by decide) (fun a => if Nat.gcd a 12 == 1 then 1 else 0)
    (by decide) (by decide) (by decide) (by decide)

def chi12_1 : DirichletChar 12 Int :=
  mkRealChar 12 (by decide)
    (fun a => match a with | 1 => 1 | 5 => 1 | 7 => -1 | 11 => -1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

def chi12_2 : DirichletChar 12 Int :=
  mkRealChar 12 (by decide)
    (fun a => match a with | 1 => 1 | 5 => -1 | 7 => 1 | 11 => -1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

def chi12_3 : DirichletChar 12 Int :=
  mkRealChar 12 (by decide)
    (fun a => match a with | 1 => 1 | 5 => -1 | 7 => -1 | 11 => 1 | _ => 0)
    (by decide) (by decide) (by decide) (by decide)

private theorem char12_ext {χ ψ : DirichletChar 12 Int}
    (h : ∀ a < 12, χ.eval a = ψ.eval a) : χ = ψ := by
  apply DirichletChar.ext
  intro a
  rw [← χ.eval_mod, ← ψ.eval_mod]
  exact h (a % 12) (Nat.mod_lt a (by decide))

/-- Verified `CompleteCharacterSystem 12 Int` with all 4 Dirichlet characters mod 12
    (2 even, 2 odd). -/
def sys12 : CompleteCharacterSystem 12 Int where
  hN := by decide
  chars := [chi12_0, chi12_1, chi12_2, chi12_3]
  chars_nodup := by
    have h01 : chi12_0 ≠ chi12_1 := fun h => by have := congrArg (fun c => c.eval 7) h; contradiction
    have h02 : chi12_0 ≠ chi12_2 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    have h03 : chi12_0 ≠ chi12_3 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    have h12 : chi12_1 ≠ chi12_2 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    have h13 : chi12_1 ≠ chi12_3 := fun h => by have := congrArg (fun c => c.eval 5) h; contradiction
    have h23 : chi12_2 ≠ chi12_3 := fun h => by have := congrArg (fun c => c.eval 7) h; contradiction
    simp [List.Nodup, h01, h02, h03, h12, h13, h23]
  principal_mem := by
    have hp : DirichletChar.principal 12 (R := Int) = chi12_0 := char12_ext (by decide)
    rw [hp]; simp
  mul_perm := by
    intro ψ hψ
    have h0 : DirichletChar.mul chi12_0 chi12_0 = chi12_0 := char12_ext (by decide)
    have h01 : DirichletChar.mul chi12_0 chi12_1 = chi12_1 := char12_ext (by decide)
    have h02 : DirichletChar.mul chi12_0 chi12_2 = chi12_2 := char12_ext (by decide)
    have h03 : DirichletChar.mul chi12_0 chi12_3 = chi12_3 := char12_ext (by decide)
    have h10 : DirichletChar.mul chi12_1 chi12_0 = chi12_1 := char12_ext (by decide)
    have h11 : DirichletChar.mul chi12_1 chi12_1 = chi12_0 := char12_ext (by decide)
    have h12 : DirichletChar.mul chi12_1 chi12_2 = chi12_3 := char12_ext (by decide)
    have h13 : DirichletChar.mul chi12_1 chi12_3 = chi12_2 := char12_ext (by decide)
    have h20 : DirichletChar.mul chi12_2 chi12_0 = chi12_2 := char12_ext (by decide)
    have h21 : DirichletChar.mul chi12_2 chi12_1 = chi12_3 := char12_ext (by decide)
    have h22 : DirichletChar.mul chi12_2 chi12_2 = chi12_0 := char12_ext (by decide)
    have h23 : DirichletChar.mul chi12_2 chi12_3 = chi12_1 := char12_ext (by decide)
    have h30 : DirichletChar.mul chi12_3 chi12_0 = chi12_3 := char12_ext (by decide)
    have h31 : DirichletChar.mul chi12_3 chi12_1 = chi12_2 := char12_ext (by decide)
    have h32 : DirichletChar.mul chi12_3 chi12_2 = chi12_1 := char12_ext (by decide)
    have h33 : DirichletChar.mul chi12_3 chi12_3 = chi12_0 := char12_ext (by decide)
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hψ
    rcases hψ with rfl | rfl | rfl | rfl
    · simp only [List.map_cons, List.map_nil, h0, h01, h02, h03]
      exact List.Perm.refl _
    · simp only [List.map_cons, List.map_nil, h10, h11, h12, h13]
      exact (List.Perm.swap chi12_0 chi12_1 _).trans
        (List.Perm.cons chi12_0 (List.Perm.cons chi12_1 (List.Perm.swap chi12_2 chi12_3 [])))
    · simp only [List.map_cons, List.map_nil, h20, h21, h22, h23]
      exact List.perm_append_comm (l₁ := [chi12_2, chi12_3]) (l₂ := [chi12_0, chi12_1])
    · simp only [List.map_cons, List.map_nil, h30, h31, h32, h33]
      have p1 : [chi12_3, chi12_2, chi12_1, chi12_0].Perm [chi12_1, chi12_0, chi12_3, chi12_2] :=
        List.perm_append_comm (l₁ := [chi12_3, chi12_2]) (l₂ := [chi12_1, chi12_0])
      exact p1.trans ((List.Perm.swap chi12_0 chi12_1 _).trans
        (List.Perm.cons chi12_0 (List.Perm.cons chi12_1 (List.Perm.swap chi12_2 chi12_3 []))))
  separates_units := by
    intro a ha hmod
    have hlt : a % 12 < 12 := Nat.mod_lt a (by decide)
    have hg : Nat.gcd (a % 12) 12 = 1 := by rw [gcd_mod_left]; exact ha
    have hcases : a % 12 = 5 ∨ a % 12 = 7 ∨ a % 12 = 11 := by
      have : ∀ r < 12, Nat.gcd r 12 = 1 → r ≠ 1 → r = 5 ∨ r = 7 ∨ r = 11 := by decide
      exact this (a % 12) hlt hg hmod
    rcases hcases with h5 | h7 | h11
    · refine ⟨chi12_2, by simp, ?_⟩
      rw [← chi12_2.eval_mod, h5]; decide
    · refine ⟨chi12_1, by simp, ?_⟩
      rw [← chi12_1.eval_mod, h7]; decide
    · refine ⟨chi12_1, by simp, ?_⟩
      rw [← chi12_1.eval_mod, h11]; decide
  isOddTag χ := decide (χ.eval 11 = -1)
  isOddTag_spec := by
    intro χ hψ
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hψ
    rcases hψ with rfl | rfl | rfl | rfl <;>
    exact ⟨by intro h; simp [DirichletChar.IsOdd] at h ⊢; exact h,
           by intro h; simp [DirichletChar.IsEven, StarDomain.one, chi12_0, chi12_1, chi12_2, chi12_3,
             mkRealChar] at h ⊢⟩

/-- Concrete Goldbach extraction check at `N = 12`:
    primes coprime to 12 in `(0, 12)` are `{5, 7, 11}` → `D(12) = 3`, `M_odd(12) = 2`,
    and `φ(12) · G(12) = 4 · 3 - 2 · 2 = 8`, hence `G(12) = 2` (pairs `(5,7)` and `(7,5)`). -/
theorem goldbach_extraction_12_concrete :
    let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
    CompleteCharacterSystem.diagSum (N := 12) f = 3 ∧
    sys12.oddCharMoment f = 2 ∧
    CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 := by
  let f : Nat → Int := fun a => if isPrimeBool a then 1 else 0
  have hd : CompleteCharacterSystem.diagSum (N := 12) f = 3 := by decide
  have hg : CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f = 2 := by decide
  refine ⟨hd, ?_, hg⟩
  have h := sys12.odd_char_goldbach_extraction f
  change (2 : Int) * sys12.oddCharMoment f =
      (4 : Int) * (CompleteCharacterSystem.diagSum (N := 12) f -
           CompleteCharacterSystem.goldbachWeightedCoprime (N := 12) f) at h
  rw [hd, hg] at h
  dsimp only [f] at h ⊢
  omega

end GoldbachResearch
