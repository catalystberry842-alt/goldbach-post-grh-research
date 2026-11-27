/-
  GoldbachResearch/BoundedVerification.lean
  Certified finite-range verification of the Binary Goldbach Conjecture:

  Part I — Pure Lean 4 Kernel Verification (`B_kernel = 100,000`):
    Proves `goldbach_up_to_kernel : ∀ n, 4 ≤ n → n ≤ 100000 → n % 2 = 0 → IsGoldbach n`
    100% inside the Lean 4 kernel (`rfl`), with ZERO `native_decide`, ZERO `Lean.ofReduceBool`,
    ZERO `Lean.trustCompiler`, and ZERO `Classical.choice`.

    Architecture (>160× faster than naive per-integer trial division):
      1. **Bézout–Primorial Batch Prime Certification**:
         Let `P320 = ∏_{p < 320, prime} p`. Any integer `q ∈ [320, 102399]` dividing a batch
         product `Q` with Bézout witness `u · Q = v · P320 + 1` is coprime to every prime
         `p < 320` and therefore prime (since `√q < 320`). All 1629 covering primes
         (grouped into 51 batches of ≤ 32) are certified via GMP multiplication.
      2. **256-Bit Sliding-Window Bitmask Cover**:
         Let `pMask` encode all 96 odd primes `< 512` (bit `k` set iff `2k + 1` is prime).
         Each certified odd prime `q = 2j + 1` simultaneously proves Goldbach for every even
         `q + (2k + 1) = 2(j + k + 1)` via a single GMP bitshift + bitwise OR into a 256-bit
         sliding window `(base, mask)`, advancing `base` whenever the low `adv` bits are all 1.
         Just 1629 primes cover all 50,000 even integers in `[4, 100000]` (30.7× compression).

  Part II — Native-Compiled Verification (`B_native = 1,000,000`):
    Clearly separated theorem `goldbach_up_to_native` using `native_decide` on a verified
    `isPrimeBool` search up to `1,000,000` (500,000 even integers), explicitly documenting
    its additional trust axioms (`Lean.ofReduceBool`, `Lean.trustCompiler`).
-/
import GoldbachResearch.Defs

namespace GoldbachResearch

/-! ### Part I: Pure-Kernel Bounded Verification up to `B_kernel = 100,000` -/

/-- Pure-kernel verified upper bound (`50,000` even integers `4, 6, ..., 100000`). -/
def B_kernel : Nat := 100000

/-- Primorial `∏_{p < 320, p prime} p`. Since `320² = 102400 > 100000`, coprimality to `P320`
    certifies primality for every integer in `[320, 102399]`. -/
def P320 : Nat := 19361386640700823163471425054312320082662897612571563761906962414215012369856637179096947335243680669607531475629148240284399976570

/-- 256-bit mask of all odd primes `< 512`: bit `k` is `1` iff `2k + 1` is prime. -/
def pMask : Nat := 33542727543779740430490605455518991165603357328065026694872905989203690834798

/-! #### 1. Constructive Prime-Divisor & Bézout–Primorial Primality Soundness -/

/-- Constructive search for the smallest divisor `≥ d` of `k` (avoids `Classical.choice`). -/
def findMinDiv (k d : Nat) : Nat → Nat
  | 0 => k
  | fuel + 1 =>
    if k % d == 0 then d else findMinDiv k (d + 1) fuel

private theorem findMinDiv_spec (k d fuel : Nat)
    (hd2 : d ≥ 2) (hdk : d ≤ k) (hfuel : d + fuel ≥ k)
    (hnone : ∀ a, 2 ≤ a → a < d → ¬ (a ∣ k)) :
    let p := findMinDiv k d fuel
    IsPrime p ∧ p ∣ k ∧ p ≤ k := by
  induction fuel generalizing d with
  | zero =>
    have heq : d = k := by omega
    subst heq
    simp only [findMinDiv]
    refine ⟨?_, Nat.dvd_refl d, Nat.le_refl d⟩
    refine ⟨hd2, fun a ha => ?_⟩
    have hale : a ≤ d := Nat.le_of_dvd (by omega) ha
    by_cases ha0 : a = 0
    · subst ha0; simp at ha; omega
    by_cases ha1 : a = 1
    · exact Or.inl ha1
    by_cases had : a = d
    · exact Or.inr had
    exact False.elim (hnone a (by omega) (by omega) ha)
  | succ fuel ih =>
    unfold findMinDiv
    by_cases hdiv : k % d == 0
    · simp only [hdiv, ↓reduceIte]
      have hdvd : d ∣ k := Nat.dvd_iff_mod_eq_zero.mpr (beq_iff_eq.mp hdiv)
      refine ⟨⟨hd2, fun a ha => ?_⟩, hdvd, hdk⟩
      have hale : a ≤ d := Nat.le_of_dvd (by omega) ha
      by_cases ha0 : a = 0
      · subst ha0; simp at ha; omega
      by_cases ha1 : a = 1
      · exact Or.inl ha1
      by_cases had : a = d
      · exact Or.inr had
      exact False.elim (hnone a (by omega) (by omega) (Nat.dvd_trans ha hdvd))
    · simp only [hdiv]
      have hndvd : ¬ (d ∣ k) := fun h =>
        hdiv (beq_iff_eq.mpr (Nat.dvd_iff_mod_eq_zero.mp h))
      have hdk1 : d + 1 ≤ k := by
        by_cases heq : d = k
        · subst heq; exact False.elim (hndvd (Nat.dvd_refl d))
        · omega
      exact ih (d + 1) (by omega) hdk1 (by omega) (fun a ha2 halt => by
        by_cases had : a = d
        · subst had; exact hndvd
        · exact hnone a ha2 (by omega))

/-- Every integer `k ≥ 2` has a prime divisor `p ≤ k` (purely constructive, no `Classical.choice`). -/
theorem exists_prime_dvd {k : Nat} (hk : k ≥ 2) :
    ∃ p, IsPrime p ∧ p ∣ k ∧ p ≤ k :=
  ⟨findMinDiv k 2 k, findMinDiv_spec k 2 k (by omega) hk (by omega) (fun _ h1 h2 => by omega)⟩

/-- Specification that `P` is divisible by every prime `< L`. -/
def PrimorialValid (P L : Nat) : Prop :=
  ∀ p, IsPrime p → p < L → p ∣ P

/-- **Bézout–Primorial Primality Certificate Soundness**:
    If `P` is divisible by every prime `< L`, `L ≤ q < L²`, `q ∣ Q`, and `u * Q = v * P + 1`,
    then `q` is prime! -/
theorem isPrime_of_bezout_primorial {P L q Q u v : Nat}
    (hP : PrimorialValid P L)
    (hL2 : L ≥ 2)
    (hq_lo : L ≤ q) (hq_hi : q < L * L)
    (hq_dvd : q ∣ Q)
    (hbez : u * Q = v * P + 1) :
    IsPrime q := by
  rw [isPrime_iff_no_dvd_sq_le]
  refine ⟨by omega, fun k hk2 hksq hkdvd => ?_⟩
  have hk_lt : k < L := by
    by_cases hge : L ≤ k
    · have : L * L ≤ k * k := Nat.mul_le_mul hge hge
      omega
    · omega
  rcases exists_prime_dvd hk2 with ⟨p, hp, hpk, hple⟩
  have hp_lt : p < L := by omega
  have hpP : p ∣ P := hP p hp hp_lt
  have hpQ : p ∣ Q := Nat.dvd_trans (Nat.dvd_trans hpk hkdvd) hq_dvd
  have hpuQ : p ∣ u * Q := Nat.dvd_mul_left_of_dvd hpQ u
  have hpvP : p ∣ v * P := Nat.dvd_mul_left_of_dvd hpP v
  rw [hbez] at hpuQ
  have hp1 : p ∣ 1 := (Nat.dvd_add_right hpvP).mp hpuQ
  have hp_le1 : p ≤ 1 := Nat.le_of_dvd (by decide) hp1
  have := hp.1
  omega

/-! #### 2. Primorial & Small-Prime Mask Checkers -/

def checkPrimorialRange (start : Nat) : Nat → Bool
  | 0 => true
  | cnt + 1 =>
    match isPrimeBool start with
    | false => checkPrimorialRange (start + 1) cnt
    | true =>
      match Nat.beq (P320 % start) 0 with
      | true => checkPrimorialRange (start + 1) cnt
      | false => false

def checkPrimorialAll : Nat → Nat → Bool
  | _, 0 => true
  | start, blocks + 1 =>
    match checkPrimorialRange start 32 with
    | true => checkPrimorialAll (start + 32) blocks
    | false => false

private theorem checkPrimorialRange_sound (start cnt : Nat)
    (h : checkPrimorialRange start cnt = true) :
    ∀ p, start ≤ p → p < start + cnt → IsPrime p → p ∣ P320 := by
  induction cnt generalizing start with
  | zero => intro p h1 h2; omega
  | succ cnt ih =>
    unfold checkPrimorialRange at h
    intro p h1 h2 hp
    by_cases heq : p = start
    · subst heq
      have hpb : isPrimeBool p = true := isPrimeBool_of_isPrime hp
      rw [hpb] at h
      cases hmod : Nat.beq (P320 % p) 0
      · rw [hmod] at h; contradiction
      · exact Nat.dvd_iff_mod_eq_zero.mpr (Nat.eq_of_beq_eq_true hmod)
    · cases hpb : isPrimeBool start
      · rw [hpb] at h
        exact ih (start + 1) h p (by omega) (by omega) hp
      · rw [hpb] at h
        cases hmod : Nat.beq (P320 % start) 0
        · rw [hmod] at h; contradiction
        · rw [hmod] at h
          exact ih (start + 1) h p (by omega) (by omega) hp

private theorem checkPrimorialAll_sound (start blocks : Nat)
    (h : checkPrimorialAll start blocks = true) :
    ∀ p, start ≤ p → p < start + 32 * blocks → IsPrime p → p ∣ P320 := by
  induction blocks generalizing start with
  | zero => intro p h1 h2; omega
  | succ blocks ih =>
    unfold checkPrimorialAll at h
    cases hc : checkPrimorialRange start 32
    · rw [hc] at h; contradiction
    · rw [hc] at h
      intro p h1 h2 hp
      by_cases hlt : p < start + 32
      · exact checkPrimorialRange_sound start 32 hc p h1 hlt hp
      · exact ih (start + 32) h p (by omega) (by omega) hp

/-- Specification that every set bit `k` in `pmask` corresponds to an odd prime `2k + 1`. -/
def PMaskValid (pmask : Nat) : Prop :=
  ∀ k, pmask.testBit k = true → IsPrime (2 * k + 1)

def checkPMaskChunk (start : Nat) : Nat → Bool
  | 0 => true
  | cnt + 1 =>
    match pMask.testBit start with
    | false => checkPMaskChunk (start + 1) cnt
    | true =>
      match isPrimeBool (2 * start + 1) with
      | true => checkPMaskChunk (start + 1) cnt
      | false => false

def checkPMaskAll : Nat → Nat → Bool
  | _, 0 => true
  | start, blocks + 1 =>
    match checkPMaskChunk start 32 with
    | true => checkPMaskAll (start + 32) blocks
    | false => false

private theorem checkPMaskChunk_sound (start cnt : Nat)
    (h : checkPMaskChunk start cnt = true) :
    ∀ k, start ≤ k → k < start + cnt → pMask.testBit k = true → IsPrime (2 * k + 1) := by
  induction cnt generalizing start with
  | zero => intro k h1 h2; omega
  | succ cnt ih =>
    unfold checkPMaskChunk at h
    intro k h1 h2 hbit
    by_cases heq : k = start
    · subst heq
      rw [hbit] at h
      cases hp : isPrimeBool (2 * k + 1)
      · rw [hp] at h; contradiction
      · exact isPrime_of_isPrimeBool hp
    · cases hb : pMask.testBit start
      · rw [hb] at h
        exact ih (start + 1) h k (by omega) (by omega) hbit
      · rw [hb] at h
        cases hp : isPrimeBool (2 * start + 1)
        · rw [hp] at h; contradiction
        · rw [hp] at h
          exact ih (start + 1) h k (by omega) (by omega) hbit

private theorem checkPMaskAll_sound (start blocks : Nat)
    (h : checkPMaskAll start blocks = true) :
    ∀ k, start ≤ k → k < start + 32 * blocks → pMask.testBit k = true → IsPrime (2 * k + 1) := by
  induction blocks generalizing start with
  | zero => intro k h1 h2; omega
  | succ blocks ih =>
    unfold checkPMaskAll at h
    cases hc : checkPMaskChunk start 32
    · rw [hc] at h; contradiction
    · rw [hc] at h
      intro k h1 h2 hbit
      by_cases hlt : k < start + 32
      · exact checkPMaskChunk_sound start 32 hc k h1 hlt hbit
      · exact ih (start + 32) h k (by omega) (by omega) hbit

private theorem pMaskValid_of_checks
    (hzero : Nat.beq (Nat.shiftRight pMask 256) 0 = true)
    (hcheck : checkPMaskAll 0 8 = true) :
    PMaskValid pMask := by
  have hsh0 : pMask >>> 256 = 0 := Nat.eq_of_beq_eq_true hzero
  intro k hbit
  by_cases hlt : k < 256
  · exact checkPMaskAll_sound 0 8 hcheck k (Nat.zero_le k) (by omega) hbit
  · have htb : (pMask >>> 256).testBit (k - 256) = pMask.testBit (256 + (k - 256)) :=
      Nat.testBit_shiftRight pMask
    have hkeq : 256 + (k - 256) = k := by omega
    rw [hsh0, Nat.zero_testBit, hkeq, hbit] at htb
    contradiction

/-! #### 3. Sliding-Window Bitmask Engine & Soundness -/

/-- Sliding-window invariant:
    1. Every even integer `2m` with `2 ≤ m < base` is a sum of two primes.
    2. For every set bit `i` in `mask`, `2 * (base + i)` is a sum of two primes. -/
def WindowValid (base mask : Nat) : Prop :=
  (∀ m, 2 ≤ m → m < base → IsGoldbach (2 * m)) ∧
  (∀ i, mask.testBit i = true → IsGoldbach (2 * (base + i)))

private theorem windowValid_init : WindowValid 3 0 := by
  refine ⟨fun m hm2 hm3 => ?_, fun i hi => ?_⟩
  · have hm : m = 2 := by omega
    subst hm
    exact ⟨2, 2, isPrime_two, isPrime_two, rfl⟩
  · rw [Nat.zero_testBit] at hi
    contradiction

/-- Single step of the sliding-window verifier. -/
def stepWindow (base mask prod q adv : Nat) : Option (Nat × Nat × Nat) :=
  match Nat.beq (q % 2) 1 with
  | false => none
  | true =>
    let okProd : Option Nat :=
      match Nat.ble q 319 with
      | true =>
        match isPrimeBool q with
        | true => some prod
        | false => none
      | false =>
        match Nat.ble q 102399 with
        | true => some (prod * q)
        | false => none
    match okProd with
    | none => none
    | some prod' =>
      let j := q / 2
      let sh :=
        match Nat.ble base (j + 1) with
        | true => Nat.shiftLeft pMask (j + 1 - base)
        | false => Nat.shiftRight pMask (base - (j + 1))
      let mask1 := Nat.lor mask sh
      let powAdv := Nat.shiftLeft 1 adv
      match Nat.beq (mask1 % powAdv) (powAdv - 1) with
      | false => none
      | true =>
        let mask2 := Nat.shiftRight mask1 adv
        let base2 := base + adv
        match Nat.ble 0 mask2 with
        | true => some (base2, mask2, prod')
        | false => none

/-- Process one batch of `(q, adv)` pairs, accumulating the product of primes `q ≥ 320`. -/
def runBatchPairs (base mask prod : Nat) : List (Nat × Nat) → Option (Nat × Nat × Nat)
  | [] => some (base, mask, prod)
  | (q, adv) :: rest =>
    match stepWindow base mask prod q adv with
    | none => none
    | some (b', m', p') => runBatchPairs b' m' p' rest

/-- Process all batches, verifying the Bézout–Primorial equation `u * prod = v * P320 + 1`
    at the end of each batch. -/
def runBatches (base mask : Nat) : List (List (Nat × Nat) × Nat × Nat) → Option (Nat × Nat)
  | [] => some (base, mask)
  | (ps, u, v) :: rest =>
    match runBatchPairs base mask 1 ps with
    | none => none
    | some (b', m', prod) =>
      match Nat.beq (u * prod) (v * P320 + 1) with
      | false => none
      | true => runBatches b' m' rest

private theorem gt_of_ble_eq_false {a b : Nat} (h : Nat.ble a b = false) : b < a := by
  rcases Nat.lt_or_ge b a with hlt | hle
  · exact hlt
  · have ht : Nat.ble a b = true := by rw [Nat.ble_eq]; exact hle
    rw [h] at ht; contradiction

private theorem stepWindow_prod_spec {base mask prod q adv b' m' prod' : Nat}
    (h : stepWindow base mask prod q adv = some (b', m', prod')) :
    prod ∣ prod' ∧
    (q ≤ 319 → IsPrime q) ∧
    (q > 319 → q ≤ 102399 ∧ q ∣ prod') := by
  unfold stepWindow at h
  cases hodd : Nat.beq (q % 2) 1
  · rw [hodd] at h; contradiction
  · rw [hodd] at h; dsimp only at h
    cases hle : Nat.ble q 319
    · rw [hle] at h; dsimp only at h
      have hgt : q > 319 := gt_of_ble_eq_false hle
      cases hhi : Nat.ble q 102399
      · rw [hhi] at h; contradiction
      · rw [hhi] at h; dsimp only at h
        have hqhi : q ≤ 102399 := Nat.le_of_ble_eq_true hhi
        cases hmod : Nat.beq ((Nat.lor mask (match Nat.ble base (q / 2 + 1) with
            | true => Nat.shiftLeft pMask (q / 2 + 1 - base)
            | false => Nat.shiftRight pMask (base - (q / 2 + 1)))) % Nat.shiftLeft 1 adv)
            (Nat.shiftLeft 1 adv - 1)
        · rw [hmod] at h; contradiction
        · rw [hmod] at h; dsimp only at h
          cases hz : Nat.ble 0 (Nat.shiftRight (Nat.lor mask (match Nat.ble base (q / 2 + 1) with
              | true => Nat.shiftLeft pMask (q / 2 + 1 - base)
              | false => Nat.shiftRight pMask (base - (q / 2 + 1)))) adv)
          · rw [hz] at h; contradiction
          · rw [hz] at h
            injection h with hEq
            have hp : prod' = prod * q := by injection hEq with _ h2; injection h2 with _ h3; exact h3.symm
            subst hp
            exact ⟨⟨q, rfl⟩, fun hbad => by omega, fun _ => ⟨hqhi, ⟨prod, Nat.mul_comm _ _⟩⟩⟩
    · rw [hle] at h; dsimp only at h
      have hqle : q ≤ 319 := Nat.le_of_ble_eq_true hle
      cases hp : isPrimeBool q
      · rw [hp] at h; contradiction
      · rw [hp] at h; dsimp only at h
        cases hmod : Nat.beq ((Nat.lor mask (match Nat.ble base (q / 2 + 1) with
            | true => Nat.shiftLeft pMask (q / 2 + 1 - base)
            | false => Nat.shiftRight pMask (base - (q / 2 + 1)))) % Nat.shiftLeft 1 adv)
            (Nat.shiftLeft 1 adv - 1)
        · rw [hmod] at h; contradiction
        · rw [hmod] at h; dsimp only at h
          cases hz : Nat.ble 0 (Nat.shiftRight (Nat.lor mask (match Nat.ble base (q / 2 + 1) with
              | true => Nat.shiftLeft pMask (q / 2 + 1 - base)
              | false => Nat.shiftRight pMask (base - (q / 2 + 1)))) adv)
          · rw [hz] at h; contradiction
          · rw [hz] at h
            injection h with hEq
            have hp' : prod' = prod := by injection hEq with _ h2; injection h2 with _ h3; exact h3.symm
            rw [hp']
            exact ⟨Nat.dvd_refl prod, fun _ => isPrime_of_isPrimeBool hp, fun hbad => by omega⟩

private theorem runBatchPairs_dvd {base mask prod b' m' prod' : Nat} {ps : List (Nat × Nat)}
    (h : runBatchPairs base mask prod ps = some (b', m', prod')) :
    prod ∣ prod' := by
  induction ps generalizing base mask prod with
  | nil =>
    unfold runBatchPairs at h
    injection h with hEq
    injection hEq with _ h2
    injection h2 with _ h3
    subst h3
    exact Nat.dvd_refl _
  | cons pair rest ih =>
    rcases pair with ⟨q, adv⟩
    unfold runBatchPairs at h
    cases hs : stepWindow base mask prod q adv with
    | none => rw [hs] at h; contradiction
    | some st =>
      rcases st with ⟨b1, m1, p1⟩
      rw [hs] at h
      exact Nat.dvd_trans (stepWindow_prod_spec hs).1 (ih h)

private theorem testBit_of_mod_two_pow_all_ones {x adv i : Nat}
    (hmod : x % (Nat.shiftLeft 1 adv) = Nat.shiftLeft 1 adv - 1)
    (hi : i < adv) :
    x.testBit i = true := by
  have hpow : Nat.shiftLeft 1 adv = 2 ^ adv := by
    change 1 <<< adv = 2 ^ adv
    rw [Nat.shiftLeft_eq, Nat.one_mul]
  rw [hpow] at hmod
  have h1 : (x % 2 ^ adv).testBit i = (2 ^ adv - 1).testBit i := congrArg (fun n => n.testBit i) hmod
  rw [Nat.testBit_mod_two_pow, Nat.testBit_two_pow_sub_one] at h1
  simp only [hi, decide_true, Bool.true_and] at h1
  exact h1

private theorem stepWindow_window_sound
    (hM : PMaskValid pMask)
    {base mask prod q adv b' m' prod' : Nat}
    (hwin : WindowValid base mask)
    (hq : IsPrime q)
    (h : stepWindow base mask prod q adv = some (b', m', prod')) :
    WindowValid b' m' := by
  unfold stepWindow at h
  cases hodd : Nat.beq (q % 2) 1
  · rw [hodd] at h; contradiction
  · rw [hodd] at h; dsimp only at h
    have hqodd : q % 2 = 1 := Nat.eq_of_beq_eq_true hodd
    have hqeq : 2 * (q / 2) + 1 = q := by omega
    generalize hok : (match Nat.ble q 319 with
      | true => match isPrimeBool q with | true => some prod | false => none
      | false => match Nat.ble q 102399 with | true => some (prod * q) | false => none) = okp at h
    cases okp with
    | none => contradiction
    | some p1 =>
      dsimp only at h
      let j := q / 2
      let sh := match Nat.ble base (j + 1) with
        | true => Nat.shiftLeft pMask (j + 1 - base)
        | false => Nat.shiftRight pMask (base - (j + 1))
      let mask1 := Nat.lor mask sh
      let powAdv := Nat.shiftLeft 1 adv
      cases hmod : Nat.beq (mask1 % powAdv) (powAdv - 1)
      · rw [hmod] at h; contradiction
      · rw [hmod] at h; dsimp only at h
        cases hz : Nat.ble 0 (Nat.shiftRight mask1 adv)
        · rw [hz] at h; contradiction
        · rw [hz] at h
          injection h with hEq
          have hb' : b' = base + adv := by injection hEq with h1 _; exact h1.symm
          have hm' : m' = Nat.shiftRight mask1 adv := by
            injection hEq with _ h2; injection h2 with h3 _; exact h3.symm
          rw [hb', hm']
          have hmask1 : ∀ i, mask1.testBit i = true → IsGoldbach (2 * (base + i)) := by
            intro i hi
            change (mask ||| sh).testBit i = true at hi
            rw [Nat.testBit_or, Bool.or_eq_true] at hi
            rcases hi with hfold | hsh
            · exact hwin.2 i hfold
            · change (match Nat.ble base (j + 1) with
                | true => pMask <<< (j + 1 - base)
                | false => pMask >>> (base - (j + 1))).testBit i = true at hsh
              cases hcmp : Nat.ble base (j + 1)
              · rw [hcmp] at hsh; dsimp only at hsh
                have hlt : j + 1 < base := gt_of_ble_eq_false hcmp
                rw [Nat.testBit_shiftRight] at hsh
                have hp : IsPrime (2 * ((base - (j + 1)) + i) + 1) := hM _ hsh
                exact ⟨q, 2 * ((base - (j + 1)) + i) + 1, hq, hp, by omega⟩
              · rw [hcmp] at hsh; dsimp only at hsh
                have hle : base ≤ j + 1 := Nat.le_of_ble_eq_true hcmp
                rw [Nat.testBit_shiftLeft, Bool.and_eq_true] at hsh
                have hige : i ≥ j + 1 - base := of_decide_eq_true hsh.1
                have hp : IsPrime (2 * (i - (j + 1 - base)) + 1) := hM _ hsh.2
                exact ⟨q, 2 * (i - (j + 1 - base)) + 1, hq, hp, by omega⟩
          have hmodEq : mask1 % powAdv = powAdv - 1 := Nat.eq_of_beq_eq_true hmod
          refine ⟨fun m hm2 hmlt => ?_, fun i hi => ?_⟩
          · by_cases hmbase : m < base
            · exact hwin.1 m hm2 hmbase
            · have hi_lt : m - base < adv := by omega
              have htb : mask1.testBit (m - base) = true :=
                testBit_of_mod_two_pow_all_ones hmodEq hi_lt
              have hgb := hmask1 (m - base) htb
              have heq : 2 * (base + (m - base)) = 2 * m := by omega
              rw [heq] at hgb
              exact hgb
          · change (mask1 >>> adv).testBit i = true at hi
            rw [Nat.testBit_shiftRight] at hi
            have hgb := hmask1 (adv + i) hi
            have heq : 2 * (base + (adv + i)) = 2 * (base + adv + i) := by omega
            rw [heq] at hgb
            exact hgb

private theorem runBatchPairs_sound
    (hP : PrimorialValid P320 320)
    (hM : PMaskValid pMask)
    {base mask prod b' m' prod' : Nat} {ps : List (Nat × Nat)}
    (hwin : WindowValid base mask)
    (hrun : runBatchPairs base mask prod ps = some (b', m', prod'))
    (hbez : ∃ u v, u * prod' = v * P320 + 1) :
    WindowValid b' m' := by
  induction ps generalizing base mask prod with
  | nil =>
    unfold runBatchPairs at hrun
    injection hrun with hEq
    injection hEq with h1 h2
    injection h2 with h3 _
    subst h1; subst h3
    exact hwin
  | cons pair rest ih =>
    rcases pair with ⟨q, adv⟩
    unfold runBatchPairs at hrun
    cases hs : stepWindow base mask prod q adv with
    | none => rw [hs] at hrun; contradiction
    | some st =>
      rcases st with ⟨b1, m1, p1⟩
      rw [hs] at hrun
      have hspec := stepWindow_prod_spec hs
      have hp1_dvd : p1 ∣ prod' := runBatchPairs_dvd hrun
      have hq : IsPrime q := by
        by_cases hle : q ≤ 319
        · exact hspec.2.1 hle
        · have hgt : q > 319 := by omega
          have ⟨hqhi, hqdvd⟩ := hspec.2.2 hgt
          rcases hbez with ⟨u, v, huv⟩
          exact isPrime_of_bezout_primorial hP (by decide) (by omega) (by omega)
            (Nat.dvd_trans hqdvd hp1_dvd) huv
      have hwin1 : WindowValid b1 m1 := stepWindow_window_sound hM hwin hq hs
      exact ih hwin1 hrun

private theorem runBatches_sound
    (hP : PrimorialValid P320 320)
    (hM : PMaskValid pMask)
    {base mask b' m' : Nat} {bs : List (List (Nat × Nat) × Nat × Nat)}
    (hwin : WindowValid base mask)
    (hrun : runBatches base mask bs = some (b', m')) :
    WindowValid b' m' := by
  induction bs generalizing base mask with
  | nil =>
    unfold runBatches at hrun
    injection hrun with hEq
    injection hEq with h1 h2
    subst h1; subst h2
    exact hwin
  | cons batch rest ih =>
    rcases batch with ⟨ps, u, v⟩
    unfold runBatches at hrun
    cases hrp : runBatchPairs base mask 1 ps with
    | none => rw [hrp] at hrun; contradiction
    | some st =>
      rcases st with ⟨b1, m1, prod⟩
      rw [hrp] at hrun; dsimp only at hrun
      cases hbez : Nat.beq (u * prod) (v * P320 + 1)
      · rw [hbez] at hrun; contradiction
      · rw [hbez] at hrun; dsimp only at hrun
        have hwin1 : WindowValid b1 m1 :=
          runBatchPairs_sound hP hM hwin hrp ⟨u, v, Nat.eq_of_beq_eq_true hbez⟩
        exact ih hwin1 hrun

/-! #### 4. Pure-Kernel Certificate Data (`B_kernel = 100,000`, 1629 covering primes in 51 batches) -/

private def batch0 : List (Nat × Nat) × Nat × Nat := ([(3, 3), (5, 9), (7, 34), (79, 13), (113, 2), (97, 10), (137, 32), (199, 60), (313, 73), (461, 62), (599, 6), (607, 25), (661, 6), (653, 53), (769, 6), (787, 40), (857, 51), (971, 23), (1009, 54), (1123, 25), (1163, 17), (1201, 78), (1367, 26), (1399, 32), (1481, 45), (1559, 14), (1597, 21), (1609, 28), (1697, 20), (1723, 36), (1811, 15), (1831, 76)], 14341105378499501605495332546218254554283777651163085294635500299236003802380799176753537921951567984502747428771750658561638333819, 4698879358607786486212157316184403413334452120533910714253685264029029)
private def batch1 : List (Nat × Nat) × Nat × Nat := ([(1993, 18), (2027, 23), (1999, 37), (2141, 42), (2213, 5), (2239, 54), (2347, 1), (2351, 78), (2459, 11), (2521, 10), (2551, 44), (2539, 52), (2741, 45), (2833, 15), (2837, 45), (2953, 42), (3037, 3), (3041, 20), (3083, 18), (3109, 18), (3121, 99), (3343, 7), (3359, 42), (3449, 5), (3457, 24), (3499, 28), (3557, 11), (3583, 21), (3613, 1), (3623, 35), (3697, 57), (3739, 13)], 1316307385929080610227459310607780709138822281476266111885682548597438419043511973186962268142267150423144908067142989582918607431, 25055295616839897333266752942946316517851073251516326777886421607339435287607066426009537689827368556426577446)
private def batch2 : List (Nat × Nat) × Nat × Nat := ([(3833, 75), (3989, 22), (4027, 35), (4091, 17), (4129, 34), (4157, 2), (4201, 51), (4297, 15), (4339, 10), (4349, 11), (4357, 78), (4513, 10), (4547, 54), (4649, 5), (4651, 76), (4831, 18), (4817, 23), (4909, 28), (4967, 45), (5059, 30), (5099, 26), (5171, 30), (5227, 39), (5281, 31), (5333, 14), (5399, 6), (5407, 40), (5471, 17), (5521, 57), (5639, 27), (5683, 6), (5689, 88)], 16735476643687207015774703630208743564239783617637655012291675861397199592957218446926807265306114681284658052651421427523818840197, 4408151645785405822774552137559134870602974277350998158419251606311928375239216236237788440349809820720538009276329746)
private def batch3 : List (Nat × Nat) × Nat × Nat := ([(5879, 26), (5923, 4), (5927, 2), (5851, 28), (5981, 99), (6199, 27), (6197, 48), (6329, 8), (6361, 24), (6397, 15), (6379, 43), (6521, 41), (6607, 54), (6719, 61), (6841, 9), (6857, 32), (6907, 3), (6829, 1), (6911, 14), (6949, 85), (7127, 60), (7229, 29), (7297, 21), (7321, 40), (7331, 5), (7411, 4), (7433, 8), (7459, 43), (7547, 80), (7699, 11), (7727, 40), (7753, 16)], 2587692724729804295018750315863321143592639324469689692779918493550017577824025902843809265460227448228770522513299930515295443037, 54077098412090350739865795500073096861597968627706709549077262456455531454449589442981663600561008797339765513169632754155)
private def batch4 : List (Nat × Nat) × Nat × Nat := ([(7841, 20), (7873, 51), (7951, 7), (7949, 20), (8039, 61), (8161, 42), (8243, 14), (8269, 43), (8291, 42), (8443, 59), (8527, 1), (8543, 6), (8537, 17), (8599, 43), (8681, 23), (8737, 21), (8783, 56), (8893, 80), (9041, 11), (9067, 13), (9103, 6), (9059, 17), (9109, 97), (9341, 8), (9349, 37), (9433, 15), (9437, 45), (9551, 41), (9631, 4), (9629, 53), (9739, 61), (9857, 5)], 13750817923651147912425637174941052047821320919512414095030985329801912725957981884007817005929560824650796447081677859807766768661, 1118476971491862470898344291510344578455685541303197041056418495025914229345378019579991692942626640605449552774796787639450557)
private def batch5 : List (Nat × Nat) × Nat × Nat := ([(9871, 21), (9923, 15), (9949, 55), (10061, 29), (10111, 21), (10163, 99), (10357, 37), (10433, 15), (10457, 2), (10459, 52), (10559, 8), (10531, 27), (10639, 16), (10667, 42), (10739, 11), (10771, 51), (10867, 34), (10937, 63), (11069, 17), (11071, 21), (11149, 28), (11171, 51), (11311, 11), (11317, 19), (11369, 60), (11491, 41), (11497, 4), (11579, 30), (11633, 27), (11681, 44), (11779, 85), (11953, 24)], 1849989660069998995877548049799414284372960428201203788986890520437439411931681371639765863092748169665802981375478520765599225729, 128299689282983208991261042426977259200406742711663954597251678890950395881193318352927034445894403361824940648586878540784796568)
private def batch6 : List (Nat × Nat) × Nat × Nat := ([(11981, 17), (12007, 30), (12037, 4), (12101, 8), (12119, 37), (12149, 29), (12241, 21), (12289, 4), (12263, 119), (12539, 21), (12577, 24), (12613, 1), (12611, 74), (12763, 16), (12809, 32), (12841, 27), (12919, 1), (12917, 9), (12941, 68), (13009, 64), (13187, 14), (13171, 19), (13259, 71), (13417, 19), (13451, 35), (13513, 15), (13411, 16), (13577, 39), (13669, 54), (13757, 6), (13789, 15), (13781, 27)], 13514929000039242014937035295326747449031389386545257315471119920447117368127954071465394235147409575145260570561111379949621230981, 214750999910105377011393367088201684725708541361649458082686396506542112608984468268355005362147386072037698054906864504945582297868)
private def batch7 : List (Nat × Nat) × Nat × Nat := ([(13873, 41), (13921, 22), (13997, 60), (14081, 26), (14143, 45), (14251, 11), (14243, 41), (14327, 14), (14389, 4), (14401, 24), (14447, 92), (14633, 9), (14593, 7), (14657, 87), (14831, 20), (14869, 6), (14887, 90), (15061, 28), (15107, 21), (15161, 27), (15173, 2), (15217, 43), (15313, 23), (15359, 21), (15391, 49), (15497, 38), (15559, 15), (15601, 25), (15641, 63), (15773, 11), (15787, 48), (15889, 40)], 11120734766506034910717208005711907733109515890447237253121944475855473499799856614764805869386088542777100075795915448589414944997, 18562671322418724125667288985184297642072213623099328641495121783735847973637248203962841652797862425209146144581892142102110665941418)
private def batch8 : List (Nat × Nat) × Nat × Nat := ([(15971, 11), (15991, 22), (16007, 14), (16069, 109), (16253, 11), (16273, 16), (16319, 23), (16381, 67), (16487, 35), (16567, 9), (16603, 16), (16631, 63), (16763, 41), (16843, 18), (16889, 18), (16921, 40), (16979, 44), (17093, 6), (17077, 30), (17137, 10), (17183, 57), (17299, 11), (17321, 54), (17419, 37), (17483, 23), (17491, 28), (17597, 68), (17737, 7), (17729, 24), (17783, 66), (17921, 2), (17929, 21)], 14887886035266316590183894431763454134944285787765618615627311304195185252879115649647643832501875257051053108155743890006305676519, 1600588654946356494482594359420594640106302964232383074336984626311702700505777227369920715453952914538429674625359374186955627662343986)
private def batch9 : List (Nat × Nat) × Nat × Nat := ([(17977, 39), (18059, 18), (18061, 13), (18121, 70), (18257, 21), (18301, 14), (18329, 44), (18379, 25), (18461, 47), (18553, 39), (18637, 10), (18617, 53), (18757, 16), (18797, 2), (18803, 23), (18839, 10), (18859, 43), (18947, 77), (19081, 28), (19157, 17), (19183, 63), (19309, 16), (19301, 20), (19387, 21), (19423, 1), (19433, 99), (19571, 35), (19699, 22), (19753, 9), (19763, 42), (19841, 5), (19861, 19)], 4419391889826186200785395042256937764928861628067708456030245837488140993252008676893182139790713211194085206660810358270877005151, 16418604143719290436308235438866086843811076110969036003947443675686128351868652262556185162614120511577628279643350665511865784946172437)
private def batch10 : List (Nat × Nat) × Nat × Nat := ([(19889, 30), (19963, 9), (19979, 98), (20177, 21), (20161, 42), (20269, 40), (20369, 14), (20407, 21), (20443, 4), (20441, 60), (20543, 14), (20599, 67), (20743, 9), (20759, 35), (20731, 40), (20897, 2), (20899, 36), (20983, 34), (21011, 50), (21121, 7), (21149, 69), (21269, 8), (21313, 4), (21323, 17), (21169, 58), (21481, 30), (21521, 14), (21559, 21), (21611, 16), (21617, 41), (21661, 39), (21799, 7)], 485557495656906581326654885490530324259613622219595952835055256248889644493165515494010269013637088780911342666149576166199946123, 41640973162006777788977934151677644560704872707048348847585884301717911584241270202148031709260374652653466885681250971209684149733666105)
private def batch11 : List (Nat × Nat) × Nat × Nat := ([(21803, 63), (21943, 59), (22051, 34), (22109, 6), (22133, 42), (22157, 20), (22189, 18), (22291, 7), (22307, 57), (22409, 2), (22369, 54), (22531, 36), (22613, 58), (22727, 26), (22777, 19), (22811, 35), (22861, 22), (22907, 5), (22943, 18), (22963, 48), (23071, 9), (23059, 28), (23099, 66), (23279, 11), (23293, 54), (23371, 13), (23417, 27), (23447, 23), (23509, 76), (23689, 30), (23747, 11), (23761, 19)], 9223399293772537372872586536447099505392857682939900461689046651315539355080014266910350562949494402801718168366477853399634472567, 13439924067867263966282414493827106442066393539377246028632411918492887275697546353876253382764879632517753810585677651311376323189645013731)
private def batch12 : List (Nat × Nat) × Nat × Nat := ([(23801, 41), (23887, 21), (23893, 13), (23957, 8), (23971, 22), (23993, 138), (24281, 32), (24359, 18), (24391, 9), (24373, 45), (24499, 14), (24527, 21), (24571, 14), (24593, 42), (24683, 14), (24709, 88), (24889, 3), (24851, 8), (24907, 90), (25087, 22), (25127, 42), (25219, 12), (25229, 44), (25321, 7), (25343, 78), (25463, 17), (25471, 54), (25639, 10), (25643, 29), (25717, 22), (25763, 2), (25759, 13)], 3518511303097847069815620305066191522259754522484993107201703440935885105013701446888324245838043833269226174400451114713490592619, 76418426559689985421023813308636875794790094421516271801503834750003918488589165613617497523229401949844548523057323660223725819482505873131)
private def batch13 : List (Nat × Nat) × Nat × Nat := ([(25793, 15), (25799, 45), (25913, 23), (25951, 22), (25997, 56), (26113, 98), (26297, 25), (26347, 18), (26399, 15), (26371, 42), (26513, 45), (26539, 33), (26669, 31), (26731, 39), (26783, 26), (26833, 51), (26947, 1), (26951, 62), (27061, 7), (27077, 24), (27143, 41), (27109, 1), (27197, 62), (27283, 45), (27449, 16), (27481, 26), (27529, 44), (27617, 35), (27691, 21), (27689, 20), (27763, 64), (27901, 42)], 3123387188623896879423208447696560461757133420981137622582778310573870888556786078833929260543889566854494340923175218013877811359, 843263670755556072468229634282700428076292671947567027937515613632237774922479220047007481368623513166130927204479257221095263030691243857881)
private def batch14 : List (Nat × Nat) × Nat × Nat := ([(27983, 57), (28097, 2), (28099, 69), (28201, 7), (28229, 14), (28279, 10), (28283, 66), (28433, 8), (28447, 100), (28649, 14), (28663, 33), (28711, 10), (28751, 32), (28813, 19), (28867, 42), (28949, 2), (28921, 34), (29021, 65), (29153, 63), (29269, 37), (29327, 3), (29333, 14), (29383, 24), (29401, 39), (29473, 16), (29531, 20), (29581, 76), (29723, 44), (29761, 19), (29837, 5), (29863, 60), (29959, 6)], 12857816037795262395818127844909329616670738848311623279156253655587443928251138040300961727808643171528052645683630714899471115601, 39903518288272560590764986576540106906596564760454500204774657566082934334962355764786870300289632606757240730123451926868942118359787157247553)
private def batch15 : List (Nat × Nat) × Nat × Nat := ([(29989, 19), (30029, 59), (30161, 21), (30187, 36), (30271, 43), (30347, 20), (30391, 18), (30427, 13), (30449, 51), (30557, 33), (30631, 41), (30713, 15), (30727, 3), (30649, 33), (30781, 39), (30893, 58), (30971, 65), (31123, 15), (31159, 18), (31177, 25), (31253, 17), (31249, 28), (31337, 38), (31393, 16), (31397, 42), (31511, 56), (31649, 21), (31687, 42), (31741, 16), (31793, 26), (31849, 6), (31771, 31)], 3382082592333462148687437367963884888576276734742556149212928479338464300327968181746256917996739588586681144671304350924941410627, 86926509520947386478286028135724653283412545552836422240359250676025254628693332040115008020669248046074179274920269104295353871051410698547878)
private def batch16 : List (Nat × Nat) × Nat × Nat := ([(31907, 93), (32119, 42), (32183, 21), (32237, 2), (32233, 36), (32321, 15), (32341, 6), (32359, 58), (32479, 21), (32507, 35), (32587, 100), (32789, 20), (32803, 25), (32843, 32), (32941, 21), (32987, 33), (33049, 4), (33053, 33), (33107, 32), (33181, 51), (33289, 16), (33317, 27), (33377, 26), (33427, 21), (33469, 58), (33581, 41), (33613, 34), (33713, 24), (33767, 20), (33811, 46), (33911, 33), (33941, 5)], 4509499503307647429153808201061729381165210767871748730764043915020283120996435284648405265473775161075035744877633153454349874563, 886114317792205678329389944933047195863035470829540227640292462663108089657913460392502694648026764274016868232503951896705074931066236382439934)
private def batch17 : List (Nat × Nat) × Nat × Nat := ([(33967, 9), (33997, 78), (34159, 21), (34211, 39), (34273, 7), (34283, 60), (34421, 11), (34429, 15), (34471, 4), (34469, 17), (34501, 52), (34607, 26), (34673, 6), (34651, 84), (34849, 19), (34877, 50), (34981, 4), (34949, 17), (35023, 66), (35149, 36), (35227, 4), (35201, 57), (35339, 21), (35401, 44), (35461, 4), (35447, 12), (35521, 9), (35537, 77), (35677, 25), (35729, 39), (35801, 11), (35839, 49)], 15997383972236689994987399861304651829976965575128063159948954260758632719287707183555208069886852708630488901944308465999727428389, 19487909843947288980773437921265400852746759584214085644938722688180890461923366996342954630304370347250238815002515968149067885305361552461769570)
private def batch18 : List (Nat × Nat) × Nat × Nat := ([(35933, 14), (35911, 41), (36037, 37), (36109, 4), (36107, 3), (36137, 8), (36151, 99), (36353, 48), (36433, 10), (36467, 41), (36541, 4), (36559, 45), (36629, 38), (36721, 24), (36739, 7), (36767, 81), (36947, 17), (36973, 28), (37039, 11), (37061, 65), (37171, 14), (37199, 35), (37273, 33), (37339, 1), (37337, 21), (37397, 86), (37561, 19), (37589, 60), (37691, 17), (37747, 22), (37799, 12), (37831, 23)], 12617057752075208284886635379503909818821006796660515841907261023912772495433932952972496830410370889177165989373029478993498793739, 87571079624773147035941192171714355306315233681824866085529839957457149779480932615027503283581487645628387897426300948813640434240340624656892451)
private def batch19 : List (Nat × Nat) × Nat × Nat := ([(37861, 7), (37889, 11), (37879, 49), (37997, 26), (38053, 73), (38201, 5), (38219, 37), (38273, 5), (38299, 24), (38317, 75), (38501, 15), (38461, 31), (38593, 75), (38729, 30), (38803, 9), (38821, 24), (38867, 32), (38917, 36), (38971, 10), (39023, 57), (39139, 12), (39161, 53), (39241, 25), (39317, 32), (39373, 25), (39419, 29), (39451, 22), (39521, 2), (39499, 63), (39631, 24), (39703, 4), (39719, 60)], 6986130739733681834541542181086355538128898840606443128808579536478916434267638814709359971863907631643396773910387096030515648301, 251846798448043295485532679237982134001849126297911516968114517242591512670577525246046289568914721702646718051136631362710981142000514258149715652)
private def batch20 : List (Nat × Nat) × Nat × Nat := ([(39841, 45), (39929, 30), (39983, 26), (40039, 1), (40037, 68), (40177, 21), (40213, 16), (40241, 62), (40351, 42), (40459, 49), (40559, 20), (40597, 16), (40583, 21), (40637, 62), (40771, 28), (40853, 2), (40849, 39), (40933, 42), (41011, 21), (41047, 43), (41141, 12), (41117, 42), (41257, 33), (41243, 38), (41389, 22), (41443, 56), (41539, 28), (41609, 47), (41647, 10), (41681, 48), (41813, 5), (41761, 30)], 4343738530105049906357761972113496600885261446954068366338835391681186090718061497714813035874634620612850788917218196791302309831, 799530308889402152995718808459331070691212151358255191682427969964641376753978860222679821498666256513338080834285487160399104359910284631653792008)
private def batch21 : List (Nat × Nat) × Nat × Nat := ([(41887, 57), (41941, 4), (41999, 23), (42043, 46), (42131, 11), (42157, 16), (42197, 47), (42299, 15), (42223, 63), (42451, 63), (42577, 10), (42557, 11), (42589, 43), (42701, 40), (42787, 22), (42793, 3), (42839, 18), (42841, 82), (43037, 36), (43103, 7), (43117, 59), (43223, 38), (43291, 27), (43237, 1), (43331, 2), (43321, 12), (43403, 3), (43399, 103), (43607, 75), (43721, 17), (43783, 7), (43793, 26)], 15789298861354437956137608797554616087599850854026091154237482978291825664476726706806011847750212821033213537081568623538373959041, 13313171950821354166283934327039764462811966984749127363613423477985371759376718890994377469286367913456936906617187752885513767399922230871246761637)
private def batch22 : List (Nat × Nat) × Nat × Nat := ([(43801, 24), (43913, 27), (43963, 9), (43969, 15), (43987, 55), (44111, 96), (44279, 39), (44381, 8), (44383, 12), (44371, 33), (44497, 10), (44519, 30), (44537, 2), (44491, 59), (44701, 40), (44773, 64), (44909, 15), (44927, 38), (45013, 16), (44963, 5), (44959, 33), (45121, 61), (45233, 62), (45361, 37), (45377, 17), (45439, 19), (45491, 47), (45553, 36), (45667, 10), (45659, 54), (45767, 14), (45823, 10)], 256774827317822459958923034956531389093993340899129574869063894185569826596688831439477857743785012097884738083928055564693224501, 923742656746729193656693808122114979312706488501384066384320684368506755018456146705178508410136180280994349807858660383727727086884148174895636191)
private def batch23 : List (Nat × Nat) × Nat × Nat := ([(45821, 26), (45841, 21), (45953, 36), (46021, 34), (46093, 23), (46099, 63), (46261, 13), (46271, 26), (46327, 1), (46337, 66), (46477, 6), (46451, 27), (46523, 38), (46591, 12), (46639, 10), (46649, 96), (46853, 17), (46861, 28), (46919, 17), (46831, 40), (47059, 6), (47057, 38), (47143, 34), (47207, 29), (47269, 58), (47381, 5), (47389, 21), (47431, 49), (47513, 71), (47681, 33), (47743, 4), (47717, 17)], 18129007386232246821953913666810372221208939908959221444935420470515249050233497573013407227711388229136512457062528469918499083003, 255397043333889464928752943077109632063830056541578328272465948537845592394982071333738704883730125663628115331811744138742594264245128221677972841535)
private def batch24 : List (Nat × Nat) × Nat × Nat := ([(47779, 21), (47797, 1), (47819, 38), (47881, 91), (48091, 30), (48131, 35), (48193, 16), (48239, 9), (48271, 21), (48311, 5), (48313, 60), (48409, 4), (48449, 36), (48523, 63), (48647, 23), (48661, 13), (48677, 69), (48859, 26), (48907, 4), (48869, 45), (49009, 21), (49043, 50), (49123, 22), (49157, 56), (49297, 16), (49331, 12), (49363, 23), (49409, 36), (49477, 57), (49531, 16), (49613, 11), (49639, 28)], 10319061569378715689195312223769553188563824497784243268853605503003263447768737315223142330167110672279329499491469779836157607551, 537540327244253878443371816648609927466082492908371646588818861457255427303461182106902683211404221791503803510556860259310820985194236640968790036554)
private def batch25 : List (Nat × Nat) × Nat × Nat := ([(49697, 54), (49811, 38), (49831, 54), (49993, 10), (49991, 3), (50023, 42), (50087, 21), (50147, 53), (50227, 12), (50263, 15), (50131, 10), (50321, 8), (50341, 84), (50513, 91), (50651, 9), (50627, 8), (50671, 12), (50683, 30), (50773, 10), (50789, 11), (50839, 15), (50857, 31), (50891, 38), (50989, 24), (51071, 46), (51137, 24), (51203, 14), (51229, 21), (51241, 31), (51341, 14), (51343, 78), (51517, 7)], 11436021989052712128681597741294819604629520471644747481451482308515431629057310243175796458256323481640981831902497835002207470061, 2012310069660775981245034274766115107734707741909950459013597072351351160392014379794027644170138832052148522129526995738825109819949948125381791045058)
private def batch26 : List (Nat × Nat) × Nat × Nat := ([(51539, 44), (51613, 51), (51721, 7), (51719, 3), (51713, 42), (51827, 35), (51871, 66), (52027, 43), (52121, 23), (52153, 34), (52237, 12), (52259, 11), (52249, 19), (52313, 65), (52387, 40), (52517, 51), (52631, 47), (52711, 36), (52783, 15), (52813, 4), (52817, 6), (52769, 23), (52879, 15), (52861, 22), (52967, 105), (53171, 41), (53233, 13), (53267, 21), (53327, 11), (53323, 19), (53381, 8), (53401, 42)], 5585427978684054253021188838167882230601990406917575343972559768879298213297764953085257494022499755704573816883390802528552990183, 3231096497517797518313456998369546011883349322655804539043464642267422004326869662825257615631256611237558278385437037596239137354819785574002064016315)
private def batch27 : List (Nat × Nat) × Nat × Nat := ([(53479, 25), (53453, 53), (53617, 52), (53699, 26), (53791, 39), (53773, 12), (53899, 1), (53897, 33), (53951, 66), (54101, 14), (54121, 31), (54193, 15), (54167, 8), (54139, 40), (54311, 2), (54319, 57), (54437, 16), (54469, 84), (54629, 2), (54631, 39), (54709, 1), (54713, 20), (54751, 34), (54829, 21), (54869, 5), (54881, 100), (55079, 35), (55147, 35), (55201, 35), (55291, 30), (55343, 26), (55399, 1)], 5512656685047678571647456038085191938600510376721337046569237010330311954346868047113479644747584608648672359968561495714310142631, 9925372272047834098700500444273255706934607311228154336991801778164942649592563995573026207416950918914457595322755306261482462790936392044150011500599)
private def batch28 : List (Nat × Nat) × Nat × Nat := ([(55337, 72), (55547, 32), (55609, 13), (55619, 26), (55681, 60), (55807, 52), (55901, 5), (55921, 58), (56039, 30), (56101, 6), (56113, 42), (56171, 57), (56311, 6), (56267, 20), (56359, 55), (56453, 26), (56509, 34), (56591, 29), (56611, 49), (56747, 22), (56773, 16), (56821, 19), (56843, 51), (56957, 29), (56983, 6), (56929, 39), (57097, 1), (57089, 70), (57251, 43), (57331, 25), (57389, 29), (57349, 1)], 6293827214310949840155990545116124645051679971461962899609347198831192939365545036582968264347626615994319730172584300048315887331, 36753796398827167870452972970319400438796514376024194414577067268229289799994941933830703772603771115557935719646641791622466120348878865948262071992902)
private def batch29 : List (Nat × Nat) × Nat × Nat := ([(57413, 56), (57559, 4), (57557, 38), (57637, 21), (57689, 66), (57781, 39), (57899, 16), (57923, 47), (57991, 6), (58027, 21), (57973, 1), (58073, 72), (58217, 32), (58231, 1), (58271, 11), (58309, 90), (58477, 25), (58543, 6), (58511, 64), (58679, 13), (58699, 22), (58733, 21), (58787, 17), (58789, 36), (58897, 52), (58991, 38), (59077, 54), (59149, 45), (59263, 16), (59273, 27), (59351, 24), (59399, 11)], 16630634378028946347672754667083180118614224783132193987610374450469288218012704668857524895672890140796558550657709111539989600379, 289228740630449698870556003249227360187852362475727473151012962612043528933807787566192196882492054565003588079249788797329559437663539357352014350297061)
private def batch30 : List (Nat × Nat) × Nat × Nat := ([(59407, 19), (59473, 42), (59557, 63), (59663, 21), (59723, 2), (59671, 30), (59779, 46), (59879, 57), (59981, 14), (60013, 36), (60091, 1), (60089, 41), (60169, 26), (60223, 35), (60293, 17), (60331, 9), (60353, 31), (60413, 83), (60457, 22), (60617, 23), (60661, 21), (60679, 31), (60773, 30), (60821, 5), (60811, 39), (60913, 28), (60953, 74), (61099, 34), (61169, 8), (61153, 40), (61291, 42), (61331, 48)], 424170996654210775501757626747017756046399066524666358448511036258274617468341522737341921878825766268534940152606856300624332729, 21196481303850327693387507449532689353346411287693050841806539577110259032274575209972916453160340646005020204048796882633648225286432990618861861183056)
private def batch31 : List (Nat × Nat) × Nat × Nat := ([(61469, 30), (61487, 5), (61483, 87), (61687, 9), (61723, 18), (61729, 46), (61781, 30), (61871, 26), (61933, 6), (61981, 19), (61979, 15), (62053, 69), (62189, 2), (62191, 34), (62207, 63), (62351, 8), (62401, 24), (62383, 19), (62483, 62), (62581, 9), (62633, 33), (62683, 13), (62687, 50), (62791, 10), (62819, 44), (62929, 46), (62987, 53), (63131, 21), (63103, 9), (63127, 12), (63211, 28), (62981, 21)], 17438666447470159523276168548674240794341458958636211827785092784877595231914923051936109706671708722431641185792692872580699572163, 2442013178834330395278668556561763086877317957332832571763531202316880424581602586697496536542082032288692102532204545533207500784856795617495793880440819)
private def batch32 : List (Nat × Nat) × Nat × Nat := ([(63311, 65), (63439, 40), (63521, 2), (63527, 12), (63541, 46), (63629, 5), (63649, 69), (63781, 28), (63839, 8), (63863, 51), (63949, 33), (63997, 25), (64067, 39), (64151, 2), (64153, 55), (64271, 32), (64333, 28), (64373, 41), (64399, 7), (64489, 71), (64627, 7), (64577, 24), (64693, 45), (64781, 14), (64783, 43), (64877, 21), (64937, 30), (64997, 8), (65011, 52), (65119, 11), (65141, 60), (65257, 19)], 622661424828302552738740739945265231090996637108079159168347709569359207261415837085709983677304308229258750133647939165047719817, 232289673910350181880106967271815369989816824428458119910115461368522279739358816110849026810379854803250345861182276076518169211220477429281234312477457)
private def batch33 : List (Nat × Nat) × Nat × Nat := ([(65213, 2), (65293, 78), (65449, 25), (65423, 3), (65447, 75), (65651, 8), (65677, 31), (65729, 11), (65761, 21), (65713, 60), (65927, 18), (65929, 6), (65881, 79), (66107, 33), (66191, 12), (66221, 23), (66169, 6), (66271, 36), (66343, 51), (66361, 31), (66509, 5), (66523, 49), (66617, 80), (66751, 22), (66809, 17), (66853, 19), (66863, 17), (66931, 43), (67021, 41), (67103, 16), (67121, 29), (67189, 63)], 11807430021358768437364867785560482643793539777753788236255055649617219774758867214459383600581067623220229135090064453240671893029, 11386129700057377525952451705697193642381603675589677372271349527678665980579478726434555152121392954401709799935675493993845003549382583248449847888177129)
private def batch34 : List (Nat × Nat) × Nat × Nat := ([(67261, 27), (67369, 16), (67391, 9), (67409, 44), (67477, 75), (67651, 16), (67679, 9), (67709, 29), (67759, 16), (67757, 50), (67891, 21), (67943, 30), (67993, 36), (68071, 4), (67979, 39), (68147, 72), (68279, 5), (68311, 9), (68329, 10), (68351, 71), (68491, 9), (68473, 19), (68543, 66), (68669, 39), (68711, 35), (68821, 19), (68819, 2), (68863, 19), (68903, 41), (68993, 6), (69001, 54), (69109, 100)], 2944086707141845632521892320435084621586893853313538773772375945640638293455011324291434922738894468976187059979680770895435152719, 7262609941611272243340350442811767326575190982499131218619007492955352803643930421566550073972841916654327610709389122599708089317609162427831185173211405)
private def batch35 : List (Nat × Nat) × Nat × Nat := ([(69313, 21), (69341, 23), (69401, 12), (69247, 19), (69463, 30), (69497, 18), (69557, 35), (69481, 33), (69691, 9), (69709, 54), (69821, 66), (69877, 13), (69959, 14), (69991, 55), (70117, 12), (70139, 45), (70223, 2), (70201, 10), (70241, 17), (70249, 46), (70381, 26), (70429, 4), (70439, 60), (70457, 56), (70663, 43), (70709, 11), (70753, 25), (70823, 32), (70891, 35), (70949, 8), (70981, 11), (70999, 19)], 5517712988130593050011349472846036054485441255610376307747400502215477618458465041093788717380102368747070414150154483127222708199, 33288226021632355806812387637173045590858294796641786054678386172992479513507618559169085026249919806183792941448569641069949188915389853497180123143594843)
private def batch36 : List (Nat × Nat) × Nat × Nat := ([(71039, 60), (71161, 15), (71153, 26), (71233, 1), (71237, 57), (71359, 44), (71437, 37), (71483, 18), (71537, 62), (71671, 4), (71663, 33), (71741, 2), (71719, 39), (71837, 24), (71881, 9), (71899, 54), (71983, 61), (72089, 32), (72169, 7), (72167, 35), (72271, 4), (72287, 60), (72383, 23), (72421, 22), (72497, 47), (72559, 39), (72671, 36), (72733, 39), (72817, 39), (72889, 34), (72953, 32), (72997, 7)], 16685871302927688081648138552300212913819058781179432873811916759882846896478493824798751247327025091783130899438221342934428927953, 234003655054274126778156335465438444165934379007026268219124340151979644086336350704150459582308985104129704581950648208656088018632876889401891118753009294)
private def batch37 : List (Nat × Nat) × Nat × Nat := ([(73037, 54), (73133, 21), (73181, 23), (73237, 7), (73127, 17), (73189, 33), (73351, 42), (73369, 106), (73643, 12), (73637, 17), (73699, 21), (73751, 33), (73783, 13), (73823, 14), (73867, 21), (73897, 18), (73939, 7), (73961, 11), (73951, 48), (74077, 40), (74159, 36), (74231, 53), (74323, 16), (74363, 47), (74449, 8), (74471, 41), (74561, 2), (74527, 6), (74521, 52), (74597, 44), (74761, 41), (74843, 56)], 18713724060364746655036639631680262578117098356177585782516594428687800092049734807968801223611237248605022169418954833407981111209, 610048475840777908331075226022617320234202112081895289330248778719664964214372354819762206282994262433184340855524379033489682516809965616576140909244731145)
private def batch38 : List (Nat × Nat) × Nat × Nat := ([(74897, 14), (74959, 27), (75013, 27), (75037, 7), (75029, 27), (75167, 65), (75289, 34), (75353, 47), (75403, 42), (75541, 7), (75557, 14), (75577, 31), (75641, 33), (75707, 38), (75787, 67), (75869, 2), (75913, 40), (76001, 17), (76039, 16), (76031, 5), (76081, 21), (76099, 42), (76207, 16), (76243, 15), (76259, 135), (76541, 44), (76603, 1), (76631, 11), (76651, 4), (76649, 35), (76717, 18), (76753, 33)], 18787840934221109610381470758508568421467227700640920699751005150169571313930942619428904228972486086781955220548511696391692879169, 1397579492010950530148170828986044126889914664996350432945547755969366665158641093662877981341252852238596823323219008998112734457488131914005361157619837436)
private def batch39 : List (Nat × Nat) × Nat × Nat := ([(76831, 49), (76919, 9), (76943, 26), (76963, 36), (77041, 13), (77093, 57), (77201, 20), (77239, 79), (77369, 14), (77431, 6), (77419, 16), (77477, 38), (77557, 67), (77681, 38), (77761, 1), (77747, 33), (77839, 24), (77849, 46), (77977, 22), (77983, 13), (78041, 89), (78193, 6), (78229, 1), (78233, 66), (78347, 56), (78427, 15), (78511, 19), (78539, 44), (78607, 55), (78713, 29), (78781, 28), (78857, 2)], 4186712323106912776228150586899097876679725709758793668854196897889533950733359554512858961304486108360299332235593543923872859073, 703033934566191717708699463909139804195062283322032290506761359458473451490547780612050839371155105624874323071811161777829308973580582521654323927507691529)
private def batch40 : List (Nat × Nat) × Nat × Nat := ([(78853, 15), (78889, 16), (78929, 104), (79139, 33), (79201, 13), (79193, 50), (79273, 10), (79349, 26), (79399, 4), (79397, 17), (79411, 84), (79613, 69), (79693, 10), (79757, 20), (79801, 4), (79811, 2), (79813, 60), (79943, 21), (79861, 30), (79987, 19), (80039, 59), (80191, 40), (80279, 11), (80287, 36), (80341, 39), (80449, 4), (80447, 30), (80513, 42), (80603, 47), (80683, 33), (80761, 22), (80789, 20)], 6226480106162182066709328580730867513290642021022225593846508554985345144556154495441112643879977444028702262921586075186808526283, 2382317545718364289474897808016553111282703789954234555587407566143517300959206305596856826351230468409119413251822509184094405414325701614963177512115960810)
private def batch41 : List (Nat × Nat) × Nat × Nat := ([(80849, 39), (80923, 24), (80917, 15), (81001, 1), (80963, 57), (81119, 26), (81163, 4), (81173, 75), (81331, 42), (81401, 17), (81439, 22), (81359, 19), (81527, 56), (81629, 5), (81637, 15), (81649, 43), (81761, 5), (81769, 21), (81817, 70), (81953, 50), (82051, 46), (82139, 8), (82153, 1), (82171, 42), (82241, 14), (82267, 37), (82349, 33), (82421, 65), (82549, 4), (82561, 36), (82613, 23), (82651, 27)], 11139376383374492263276914324950421995112854194569170100512310980263869316022989834451436635744838537055321017014653517384997361289, 9053153785522204792757725234847327244930065700418458109863095198025605143307261966901959436231286236265365589963175039021688859489466828097600873648720682225)
private def batch42 : List (Nat × Nat) × Nat × Nat := ([(82723, 10), (82727, 90), (82913, 6), (82889, 14), (82963, 51), (83071, 10), (83093, 57), (83207, 2), (83203, 21), (83227, 30), (83311, 55), (83417, 59), (83449, 16), (83561, 38), (83641, 21), (83689, 4), (83663, 39), (83777, 47), (83869, 9), (83891, 45), (83911, 1), (83983, 45), (84059, 20), (83833, 21), (84127, 28), (84191, 66), (84317, 20), (84349, 25), (84431, 41), (84481, 39), (84589, 10), (84533, 59)], 5771982881462764137682040870723711553123399077319562656746871679796185846814460581582167898814924712035896923530612305002417999451, 9874025308442339260168271520619226150344054713670441689358043164467308083163345371248677951463262382123772185687080778722969618942948734882298888181601137521)
private def batch43 : List (Nat × Nat) × Nat × Nat := ([(84731, 21), (84697, 33), (84811, 7), (84827, 38), (84919, 7), (84857, 63), (85061, 42), (85133, 5), (85159, 24), (85201, 60), (85331, 6), (85333, 51), (85429, 3), (85451, 33), (85517, 70), (85643, 8), (85669, 9), (85691, 12), (85711, 63), (85831, 1), (85829, 5), (85853, 54), (85933, 25), (86011, 57), (86117, 29), (86179, 70), (86323, 33), (86381, 11), (86371, 1), (86399, 54), (86501, 8), (86533, 42)], 3696732544542788148763934564446679448307838015581417997042537402818760082084947722695559361700675273195965592159802096995844097341, 13210610145677539172239595918210600012612028575671131757659280152064428047587288733218633122498825562541434905510745513282151262646256430587733679457505780318)
private def batch44 : List (Nat × Nat) × Nat × Nat := ([(86587, 31), (86627, 9), (86693, 66), (86813, 8), (86689, 12), (86857, 36), (86929, 15), (86959, 10), (86981, 51), (87083, 2), (87037, 61), (87221, 29), (87277, 1), (87257, 83), (87421, 30), (87509, 15), (87523, 43), (87623, 5), (87631, 73), (87767, 24), (87803, 8), (87811, 9), (87853, 28), (87917, 68), (87991, 24), (88093, 16), (88079, 50), (88177, 1), (88223, 24), (88241, 29), (88339, 24), (88321, 25)], 178679924856356917894590549062207625200613964794143357899040941614726216693300140075896580741847914671444083427814657131388110511, 1275870375537983819194849215248781838852435507576125920187712399567805089569627390197837247033112453841980220723800772887297266785479217393533241723492800631)
private def batch45 : List (Nat × Nat) × Nat × Nat := ([(88427, 96), (88607, 23), (88651, 40), (88721, 2), (88747, 51), (88861, 7), (88853, 17), (88897, 18), (88873, 55), (89057, 50), (89119, 7), (89153, 21), (89213, 30), (89261, 5), (89269, 63), (89371, 45), (89501, 42), (89527, 19), (89603, 17), (89653, 43), (89657, 14), (89767, 24), (89819, 33), (89821, 12), (89899, 21), (89917, 37), (90023, 57), (90089, 21), (90173, 59), (90289, 21), (90313, 22), (90371, 23)], 9428829418731499361539526636251504895487543651370303108418257465149913259122625831828242761893513639025874744177942816369151873491, 135978011431811011754520237707415500301451452315954947830597677799542506465649102461631539729424043183450764323466148944236100241521693048663072890468451524778)
private def batch46 : List (Nat × Nat) × Nat × Nat := ([(90397, 31), (90473, 59), (90583, 2), (90599, 7), (90619, 31), (90677, 89), (90841, 7), (90863, 6), (90887, 38), (90931, 16), (90989, 47), (91081, 18), (91129, 28), (91163, 62), (91303, 34), (91367, 20), (91411, 19), (91459, 12), (91463, 21), (91499, 59), (91639, 9), (91621, 22), (91703, 23), (91711, 66), (91873, 39), (91961, 31), (92009, 68), (92143, 15), (92189, 18), (92221, 24), (92269, 4), (92243, 53)], 14092540035334917595519689149021435445510301758604000554420919422101762041313376309764184541497928240734788448066583563246132603629, 402727057450662399557351813544935131883431542530761109047308701769842354871571948367271086713487476670264491779626407366876259152604260867115294724054007886462)
private def batch47 : List (Nat × Nat) × Nat × Nat := ([(92387, 24), (92431, 24), (92479, 22), (92507, 83), (92693, 16), (92699, 23), (92761, 54), (92863, 10), (92861, 23), (92941, 24), (92993, 37), (93047, 23), (93103, 36), (93169, 40), (93263, 44), (93337, 16), (93377, 17), (93419, 18), (93427, 52), (93559, 59), (93637, 6), (93553, 13), (93701, 5), (93601, 63), (93851, 31), (93913, 15), (93923, 41), (94009, 19), (94063, 30), (94121, 26), (94117, 34), (94229, 9)], 6069642431695501486754492230486573670768661757611927318706356861536426561839182272372151653444799046117932752509967499081266551283, 342154077683928866324966550533349855702070229546072202387370961827632773826735438187474430498091802987333014976708058976193307274169971175611958812636379795826)
private def batch48 : List (Nat × Nat) × Nat × Nat := ([(94261, 90), (94433, 17), (94447, 25), (94427, 47), (94603, 7), (94613, 8), (94621, 42), (94723, 10), (94727, 26), (94777, 70), (94907, 39), (95021, 56), (95131, 22), (95177, 30), (95239, 39), (95317, 21), (95339, 62), (95483, 3), (95479, 21), (95527, 7), (95531, 92), (95713, 61), (95813, 14), (95869, 13), (95891, 24), (95819, 23), (95989, 18), (96001, 76), (96179, 32), (96223, 45), (96337, 10), (96353, 12)], 13498097330740179552078381696128680352242179996358492319098047519828295668899689605568167603525686771303925820012314645797924709899, 1498654729340596035643610165687886273563781110886337174389754913953750238492457129428276151025009744869762102903014184609154037498265661187111099499386400777528)
private def batch49 : List (Nat × Nat) × Nat × Nat := ([(96377, 2), (96331, 96), (96581, 21), (96589, 25), (96671, 57), (96787, 26), (96823, 18), (96847, 19), (96911, 15), (96893, 23), (96979, 22), (97007, 38), (97081, 52), (97213, 41), (97231, 4), (97301, 69), (97397, 9), (97459, 30), (97511, 26), (97561, 16), (97583, 50), (97687, 10), (97673, 26), (97771, 21), (97789, 31), (97871, 11), (97843, 22), (97943, 14), (97973, 57), (98047, 21), (98101, 13), (98129, 45)], 11713255372959614632593851896721481268410593994756407319460090348152804982979815144020528119466341151521161838835032100704187461753, 2527880043039870733680335766311486294458927246713590594188387249439391072690002730957663489962205092390311452071945091999865433589405669883636686906339574800474)
private def batch50 : List (Nat × Nat) × Nat × Nat := ([(98207, 44), (98323, 6), (98317, 40), (98411, 32), (98479, 7), (98459, 15), (98533, 39), (98597, 77), (98731, 7), (98729, 51), (98873, 32), (98929, 18), (98981, 33), (99013, 42), (99131, 6), (99133, 18), (99139, 52), (99257, 56), (99391, 10), (99401, 24), (99377, 29), (99487, 31), (99581, 11), (99571, 24), (99643, 18), (99689, 42), (99733, 83), (99929, 26), (99991, 30)], 6384757732380208443328206470885279254975319986666908572390446390491866806374421729359423296191937885361855137005247762865303868363, 2514108870586242595106280233174860333994454317833050021281514154988828364676066992772901935272452702629690912360618732229008339145364757268434438)

private def certBatches : List (List (Nat × Nat) × Nat × Nat) := [batch0, batch1, batch2, batch3, batch4, batch5, batch6, batch7, batch8, batch9, batch10, batch11, batch12, batch13, batch14, batch15, batch16, batch17, batch18, batch19, batch20, batch21, batch22, batch23, batch24, batch25, batch26, batch27, batch28, batch29, batch30, batch31, batch32, batch33, batch34, batch35, batch36, batch37, batch38, batch39, batch40, batch41, batch42, batch43, batch44, batch45, batch46, batch47, batch48, batch49, batch50]

/-- Top-level pure-kernel verifier certifying every even integer `4 ≤ n ≤ 100,000`. -/
def verifyGoldbach100k : Bool :=
  match checkPrimorialAll 0 10 with
  | false => false
  | true =>
    match Nat.beq (Nat.shiftRight pMask 256) 0 with
    | false => false
    | true =>
      match checkPMaskAll 0 8 with
      | false => false
      | true =>
        match runBatches 3 0 certBatches with
        | none => false
        | some (b, _) => Nat.ble 50001 b

/-- Kernel reduction certificate: evaluated 100% by the Lean 4 kernel (`rfl`), zero `native_decide`. -/
theorem verifyGoldbach100k_eq_true : verifyGoldbach100k = true := rfl

/-- **Pure-Kernel Bounded Goldbach Verification (`B_kernel = 100,000`)**:
    Every even integer `n` with `4 ≤ n ≤ 100,000` is a sum of two primes.
    Verified purely in the Lean 4 kernel (`#print axioms`: only `[propext]`, zero `native_decide`). -/
theorem goldbach_up_to_kernel :
    ∀ n, 4 ≤ n → n ≤ B_kernel → n % 2 = 0 → IsGoldbach n := by
  have h := verifyGoldbach100k_eq_true
  unfold verifyGoldbach100k at h
  cases hP : checkPrimorialAll 0 10
  · rw [hP] at h; contradiction
  · rw [hP] at h; dsimp only at h
    cases hZ : Nat.beq (Nat.shiftRight pMask 256) 0
    · rw [hZ] at h; contradiction
    · rw [hZ] at h; dsimp only at h
      cases hM : checkPMaskAll 0 8
      · rw [hM] at h; contradiction
      · rw [hM] at h; dsimp only at h
        cases hR : runBatches 3 0 certBatches with
        | none => rw [hR] at h; contradiction
        | some st =>
          rcases st with ⟨b, m⟩
          rw [hR] at h; dsimp only at h
          have hb : 50001 ≤ b := Nat.le_of_ble_eq_true h
          have hPValid : PrimorialValid P320 320 :=
            fun p hp hlt => checkPrimorialAll_sound 0 10 hP p (Nat.zero_le p) (by omega) hp
          have hMValid : PMaskValid pMask := pMaskValid_of_checks hZ hM
          have hwin : WindowValid b m := runBatches_sound hPValid hMValid windowValid_init hR
          intro n hn4 hnB heven
          have hm2 : 2 ≤ n / 2 := by omega
          have hmlt : n / 2 < b := by unfold B_kernel at hnB; omega
          have hgb := hwin.1 (n / 2) hm2 hmlt
          have hneq : 2 * (n / 2) = n := by omega
          rw [hneq] at hgb
          exact hgb

/-- Strict-inequality threshold corollary matching `Reductions.strongGoldbach_of_threshold_*`. -/
theorem goldbach_lt_kernel :
    ∀ n, 4 ≤ n → n < B_kernel + 1 → n % 2 = 0 → IsGoldbach n :=
  fun n hn4 hlt heven => goldbach_up_to_kernel n hn4 (by omega) heven

/-! ### Part II: Native-Compiled Verification up to `B_native = 1,000,000`
    NOTE: Unlike Part I (`goldbach_up_to_kernel`, 100% pure kernel), this theorem uses
    `native_decide` (relying on Lean's compiled runtime evaluator via `Lean.ofReduceBool`
    and `Lean.trustCompiler`) to extend the verified range by 10× to `1,000,000`. -/

/-- Native-verified upper bound (`500,000` even integers `4, 6, ..., 1,000,000`). -/
def B_native : Nat := 1000000

/-- Build a bitmask of odd primes `2k + 1` for `0 ≤ k < n`. -/
def makePMask : Nat → Nat → Nat
  | 0, acc => acc
  | k + 1, acc =>
    let acc' := if isPrimeBool (2 * k + 1) then acc ||| (1 <<< k) else acc
    makePMask k acc'

/-- Find an odd prime `q = 2*base - (2*k + 1)` using a set bit `k` of `pm`. -/
def findCoverPrime (pm base : Nat) : Nat → Nat → Option Nat
  | _, 0 => none
  | k, fuel + 1 =>
    if pm.testBit k then
      let p := 2 * k + 1
      if p < 2 * base then
        let q := 2 * base - p
        if isPrimeBool q then some q else findCoverPrime pm base (k + 1) fuel
      else none
    else findCoverPrime pm base (k + 1) fuel

/-- Shift out trailing 1-bits from `mask`, advancing `base` accordingly. -/
def advanceMask (base mask : Nat) : Nat → Nat × Nat
  | 0 => (base, mask)
  | fuel + 1 =>
    if mask % 2 == 1 then advanceMask (base + 1) (mask >>> 1) fuel
    else (base, mask)

/-- Self-sweeping sliding-window Goldbach verifier (zero precomputed certificate needed). -/
def sweepGoldbach (pm targetBase base mask : Nat) : Nat → Bool
  | 0 => Nat.ble targetBase base
  | fuel + 1 =>
    if targetBase ≤ base then true
    else
      match findCoverPrime pm base 1 300 with
      | none => false
      | some q =>
        let j := q / 2
        let sh := if base ≤ j + 1 then pm <<< (j + 1 - base) else pm >>> (base - (j + 1))
        let mask1 := mask ||| sh
        let (b', m') := advanceMask base mask1 600
        sweepGoldbach pm targetBase b' m' fuel

private theorem testBit_one_succ (d : Nat) : (1 : Nat).testBit (d + 1) = false := by
  have h1 : (1 : Nat) >>> (d + 1) = 0 := by
    rw [Nat.shiftRight_eq_div_pow]
    apply Nat.div_eq_of_lt
    have : 2 ^ 1 ≤ 2 ^ (d + 1) := Nat.pow_le_pow_right (by decide) (by omega)
    omega
  unfold Nat.testBit
  rw [h1]
  rfl

private theorem makePMask_sound (n acc : Nat) (hacc : PMaskValid acc) :
    PMaskValid (makePMask n acc) := by
  induction n generalizing acc with
  | zero => exact hacc
  | succ k ih =>
    unfold makePMask
    apply ih
    by_cases hp : isPrimeBool (2 * k + 1) = true
    · simp only [hp, ↓reduceIte]
      intro i hi
      rw [Nat.testBit_or, Bool.or_eq_true] at hi
      rcases hi with h1 | h2
      · exact hacc i h1
      · rw [Nat.testBit_shiftLeft, Bool.and_eq_true] at h2
        have hge : i ≥ k := of_decide_eq_true h2.1
        have h1bit : (1 : Nat).testBit (i - k) = true := h2.2
        have hik : i = k := by
          cases hd : i - k with
          | zero => omega
          | succ d =>
            rw [hd, testBit_one_succ] at h1bit
            contradiction
        subst hik
        exact isPrime_of_isPrimeBool hp
    · have hpf : isPrimeBool (2 * k + 1) = false := by
        cases hc : isPrimeBool (2 * k + 1)
        · rfl
        · exact False.elim (hp hc)
      simp only [hpf, Bool.false_eq_true, ↓reduceIte]
      exact hacc

private theorem findCoverPrime_sound {pm base k fuel q : Nat}
    (h : findCoverPrime pm base k fuel = some q) :
    IsPrime q ∧ q % 2 = 1 := by
  induction fuel generalizing k with
  | zero => unfold findCoverPrime at h; contradiction
  | succ fuel ih =>
    unfold findCoverPrime at h
    by_cases hbit : pm.testBit k = true
    · simp only [hbit, ↓reduceIte] at h
      by_cases hlt : 2 * k + 1 < 2 * base
      · simp only [hlt, ↓reduceIte] at h
        by_cases hq : isPrimeBool (2 * base - (2 * k + 1)) = true
        · simp only [hq, ↓reduceIte] at h
          injection h with hEq
          subst hEq
          exact ⟨isPrime_of_isPrimeBool hq, by omega⟩
        · have hqf : isPrimeBool (2 * base - (2 * k + 1)) = false := by
            cases hc : isPrimeBool (2 * base - (2 * k + 1))
            · rfl
            · exact False.elim (hq hc)
          simp only [hqf, Bool.false_eq_true, ↓reduceIte] at h
          exact ih h
      · simp only [hlt, ↓reduceIte] at h
        contradiction
    · have hbf : pm.testBit k = false := by
        cases hc : pm.testBit k
        · rfl
        · exact False.elim (hbit hc)
      simp only [hbf, Bool.false_eq_true, ↓reduceIte] at h
      exact ih h

private theorem advanceMask_sound (base mask fuel : Nat) (hwin : WindowValid base mask) :
    WindowValid (advanceMask base mask fuel).1 (advanceMask base mask fuel).2 := by
  induction fuel generalizing base mask with
  | zero => exact hwin
  | succ fuel ih =>
    unfold advanceMask
    by_cases hm : (mask % 2 == 1) = true
    · simp only [hm, ↓reduceIte]
      apply ih
      have hmod1 : mask % 2 = 1 := beq_iff_eq.mp hm
      have hbit0 : mask.testBit 0 = true := by
        rw [Nat.testBit_zero]; exact decide_eq_true hmod1
      refine ⟨fun m hm2 hmlt => ?_, fun i hi => ?_⟩
      · by_cases hlt : m < base
        · exact hwin.1 m hm2 hlt
        · have hmeq : m = base := by omega
          subst hmeq
          have hgb := hwin.2 0 hbit0
          simpa using hgb
      · rw [Nat.testBit_shiftRight] at hi
        have hgb := hwin.2 (1 + i) hi
        have heq : 2 * (base + (1 + i)) = 2 * (base + 1 + i) := by omega
        rw [heq] at hgb
        exact hgb
    · have hmf : (mask % 2 == 1) = false := by
        cases hc : (mask % 2 == 1)
        · rfl
        · exact False.elim (hm hc)
      simp only [hmf, Bool.false_eq_true, ↓reduceIte]
      exact hwin

private theorem sweepGoldbach_sound (pm targetBase base mask fuel : Nat)
    (hM : PMaskValid pm) (hwin : WindowValid base mask)
    (hsweep : sweepGoldbach pm targetBase base mask fuel = true) :
    ∀ m, 2 ≤ m → m < targetBase → IsGoldbach (2 * m) := by
  induction fuel generalizing base mask with
  | zero =>
    unfold sweepGoldbach at hsweep
    have hle : targetBase ≤ base := Nat.le_of_ble_eq_true hsweep
    intro m hm2 hmlt
    exact hwin.1 m hm2 (by omega)
  | succ fuel ih =>
    unfold sweepGoldbach at hsweep
    by_cases hdone : targetBase ≤ base
    · intro m hm2 hmlt
      exact hwin.1 m hm2 (by omega)
    · simp only [hdone, ↓reduceIte] at hsweep
      cases hf : findCoverPrime pm base 1 300 with
      | none => rw [hf] at hsweep; contradiction
      | some q =>
        rw [hf] at hsweep; dsimp only at hsweep
        have ⟨hq, hqodd⟩ := findCoverPrime_sound hf
        let j := q / 2
        let sh := if base ≤ j + 1 then pm <<< (j + 1 - base) else pm >>> (base - (j + 1))
        let mask1 := mask ||| sh
        have hwin1 : WindowValid base mask1 := by
          refine ⟨hwin.1, fun i hi => ?_⟩
          rw [Nat.testBit_or, Bool.or_eq_true] at hi
          rcases hi with h1 | h2
          · exact hwin.2 i h1
          · by_cases hcmp : base ≤ j + 1
            · simp only [sh, hcmp, ↓reduceIte] at h2
              rw [Nat.testBit_shiftLeft, Bool.and_eq_true] at h2
              have hige : i ≥ j + 1 - base := of_decide_eq_true h2.1
              have hp : IsPrime (2 * (i - (j + 1 - base)) + 1) := hM _ h2.2
              exact ⟨q, 2 * (i - (j + 1 - base)) + 1, hq, hp, by omega⟩
            · simp only [sh, hcmp, ↓reduceIte] at h2
              rw [Nat.testBit_shiftRight] at h2
              have hp : IsPrime (2 * ((base - (j + 1)) + i) + 1) := hM _ h2
              exact ⟨q, 2 * ((base - (j + 1)) + i) + 1, hq, hp, by omega⟩
        have hwin2 := advanceMask_sound base mask1 600 hwin1
        exact ih (advanceMask base mask1 600).1 (advanceMask base mask1 600).2 hwin2 hsweep

private theorem sweepGoldbach_1M_true :
    sweepGoldbach (makePMask 300 0) 500001 3 0 100000 = true := by native_decide

/-- **Native-Compiled Bounded Goldbach Verification (`B_native = 1,000,000`)**:
    Every even integer `n` with `4 ≤ n ≤ 1,000,000` is a sum of two primes.
    Uses `native_decide` (explicitly carrying Lean's compiled-evaluation axiom);
    see `goldbach_up_to_kernel` above for the 100% pure-kernel theorem up to `100,000`. -/
theorem goldbach_up_to_native :
    ∀ n, 4 ≤ n → n ≤ B_native → n % 2 = 0 → IsGoldbach n := by
  have hM0 : PMaskValid 0 := fun k hk => by rw [Nat.zero_testBit] at hk; contradiction
  have hM : PMaskValid (makePMask 300 0) := makePMask_sound 300 0 hM0
  have hall := sweepGoldbach_sound (makePMask 300 0) 500001 3 0 100000 hM windowValid_init
    sweepGoldbach_1M_true
  intro n hn4 hnB heven
  have hm2 : 2 ≤ n / 2 := by omega
  have hmlt : n / 2 < 500001 := by unfold B_native at hnB; omega
  have hgb := hall (n / 2) hm2 hmlt
  have hneq : 2 * (n / 2) = n := by omega
  rw [hneq] at hgb
  exact hgb

/-- Strict-inequality threshold corollary for `B_native = 1,000,000`. -/
theorem goldbach_lt_native :
    ∀ n, 4 ≤ n → n < B_native + 1 → n % 2 = 0 → IsGoldbach n :=
  fun n hn4 hlt heven => goldbach_up_to_native n hn4 (by omega) heven

end GoldbachResearch
