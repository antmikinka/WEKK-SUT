import Mathlib.Tactic

/-!
# Exact Rational Square Roots & Partial-Fraction Laurent Expansions (`LeanKovacic`)

Computable rational arithmetic (`ratSqrt?` over `ℚ` with soundness/completeness, plus
kernel-reducible `Frac` for fast `decide` certificates) for Kovacic exponent extraction and
automatic order-at-infinity computation from `r(x) = ∑ c_k x^k + ∑_p ∑_j a_{p,j}/(x - c_p)^j`.
-/

namespace LeanKovacic

/-- Exact nonnegative rational square root `ratSqrt? q`: returns `some r` with `r ≥ 0` and
`r ^ 2 = q` if `q` is a rational square, and `none` otherwise. -/
def ratSqrt? (q : ℚ) : Option ℚ :=
  let sn := Nat.sqrt q.num.natAbs
  let sd := Nat.sqrt q.den
  if decide (0 ≤ q.num) && (sn * sn == q.num.natAbs) && (sd * sd == q.den) then
    some ((sn : ℚ) / (sd : ℚ))
  else
    none

/-- Exact nonnegative integer square root of a rational `intSqrtOfRat? q`. -/
def intSqrtOfRat? (q : ℚ) : Option ℕ :=
  let sn := Nat.sqrt q.num.natAbs
  if (q.den == 1) && decide (0 ≤ q.num) && (sn * sn == q.num.natAbs) then
    some sn
  else
    none

/-- **Theorem 1 (`LeanKovacic.ratSqrt_sound`):**
Every output `some r` of `ratSqrt? q` satisfies `0 ≤ r ∧ r ^ 2 = q`. -/
theorem ratSqrt_sound (q r : ℚ) (h : ratSqrt? q = some r) : 0 ≤ r ∧ r ^ 2 = q := by
  unfold ratSqrt? at h
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at h
  split_ifs at h with hcond
  · rcases hcond with ⟨⟨h0, hsn⟩, hsd⟩
    cases h
    refine ⟨by positivity, ?_⟩
    have hnum_nat : (q.num.natAbs : ℤ) = q.num := Int.natAbs_of_nonneg h0
    have hnum_sq : ((Nat.sqrt q.num.natAbs : ℚ) ^ 2) = (q.num : ℚ) := by
      have h1 : (Nat.sqrt q.num.natAbs : ℤ) ^ 2 = q.num := by
        calc (Nat.sqrt q.num.natAbs : ℤ) ^ 2
            = ((Nat.sqrt q.num.natAbs * Nat.sqrt q.num.natAbs : ℕ) : ℤ) := by push_cast; ring
          _ = (q.num.natAbs : ℤ) := by exact_mod_cast hsn
          _ = q.num := hnum_nat
      exact_mod_cast h1
    have hden_sq : ((Nat.sqrt q.den : ℚ) ^ 2) = (q.den : ℚ) := by
      have h2 : Nat.sqrt q.den ^ 2 = q.den := by
        calc Nat.sqrt q.den ^ 2 = Nat.sqrt q.den * Nat.sqrt q.den := by ring
          _ = q.den := hsd
      exact_mod_cast h2
    rw [div_pow, hnum_sq, hden_sq, Rat.num_div_den]

/-- **Theorem 2 (`LeanKovacic.ratSqrt_complete`):**
If `ratSqrt? q = none`, then `q` has no rational square root `r : ℚ` with `r ^ 2 = q`. -/
theorem ratSqrt_complete (q : ℚ) (hnone : ratSqrt? q = none) : ∀ r : ℚ, r ^ 2 ≠ q := by
  intro r hr
  have hq0 : 0 ≤ q := by rw [← hr]; exact sq_nonneg r
  have hqnum0 : 0 ≤ q.num := Rat.num_nonneg.mpr hq0
  have hqabs_z : (q.num.natAbs : ℤ) = q.num := Int.natAbs_of_nonneg hqnum0
  have hqabs : (q.num.natAbs : ℚ) = (q.num : ℚ) := by
    rw [← Int.cast_natCast, hqabs_z]
  have hrabs_sq_z : ((r.num.natAbs ^ 2 : ℕ) : ℤ) = r.num ^ 2 := by
    rw [Nat.cast_pow]; exact Int.natAbs_sq r.num
  have hrabs_sq : ((r.num.natAbs ^ 2 : ℕ) : ℚ) = (r.num : ℚ) ^ 2 := by
    rw [← Int.cast_natCast, hrabs_sq_z, Int.cast_pow]
  have hr_eq : ((r.num.natAbs ^ 2 : ℕ) : ℚ) / ((r.den ^ 2 : ℕ) : ℚ) =
      ((q.num.natAbs : ℕ) : ℚ) / ((q.den : ℕ) : ℚ) := by
    calc ((r.num.natAbs ^ 2 : ℕ) : ℚ) / ((r.den ^ 2 : ℕ) : ℚ)
        = (r.num : ℚ) ^ 2 / (r.den : ℚ) ^ 2 := by rw [hrabs_sq, Nat.cast_pow]
      _ = ((r.num : ℚ) / (r.den : ℚ)) ^ 2 := by rw [div_pow]
      _ = r ^ 2 := by rw [Rat.num_div_den]
      _ = q := hr
      _ = (q.num : ℚ) / (q.den : ℚ) := (Rat.num_div_den q).symm
      _ = (q.num.natAbs : ℚ) / (q.den : ℚ) := by rw [hqabs]
  have hrden2_ne : ((r.den ^ 2 : ℕ) : ℚ) ≠ 0 := by
    have : (r.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr r.den_nz
    push_cast; positivity
  have hqden_ne : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
  have hcross_q : ((r.num.natAbs ^ 2 * q.den : ℕ) : ℚ) = ((q.num.natAbs * r.den ^ 2 : ℕ) : ℚ) := by
    have hmul := hr_eq
    rw [div_eq_div_iff hrden2_ne hqden_ne] at hmul
    exact_mod_cast hmul
  have hcross : r.num.natAbs ^ 2 * q.den = q.num.natAbs * r.den ^ 2 :=
    Nat.cast_injective hcross_q
  have hcop_r : Nat.Coprime (r.num.natAbs ^ 2) (r.den ^ 2) := r.reduced.pow 2 2
  have hcop_q : Nat.Coprime q.num.natAbs q.den := q.reduced
  have hdvd1 : q.den ∣ r.den ^ 2 := by
    apply hcop_q.symm.dvd_of_dvd_mul_left
    exact ⟨r.num.natAbs ^ 2, by linarith⟩
  have hdvd2 : r.den ^ 2 ∣ q.den := by
    apply hcop_r.symm.dvd_of_dvd_mul_left
    exact ⟨q.num.natAbs, by linarith⟩
  have hden_eq : r.den ^ 2 = q.den := Nat.dvd_antisymm hdvd2 hdvd1
  have hrden2_pos : 0 < r.den ^ 2 := pow_pos r.pos 2
  have hnum_eq : r.num.natAbs ^ 2 = q.num.natAbs := by
    have hmul : r.num.natAbs ^ 2 * r.den ^ 2 = q.num.natAbs * r.den ^ 2 := by
      calc r.num.natAbs ^ 2 * r.den ^ 2 = r.num.natAbs ^ 2 * q.den := by rw [hden_eq]
        _ = q.num.natAbs * r.den ^ 2 := hcross
    exact Nat.eq_of_mul_eq_mul_right hrden2_pos hmul
  have hsn : Nat.sqrt q.num.natAbs * Nat.sqrt q.num.natAbs = q.num.natAbs := by
    rw [← hnum_eq]
    have hs : Nat.sqrt (r.num.natAbs * r.num.natAbs) = r.num.natAbs := Nat.sqrt_eq r.num.natAbs
    rw [show r.num.natAbs ^ 2 = r.num.natAbs * r.num.natAbs by ring, hs]
  have hsd : Nat.sqrt q.den * Nat.sqrt q.den = q.den := by
    rw [← hden_eq]
    have hs : Nat.sqrt (r.den * r.den) = r.den := Nat.sqrt_eq r.den
    rw [show r.den ^ 2 = r.den * r.den by ring, hs]
  simp [ratSqrt?, hqnum0, hsn, hsd] at hnone

/-- Lightweight GCD-free exact rational fraction `(num : ℤ) / (den : ℕ)` for instant kernel `decide`
reduction without `WellFounded.fix` blockers. -/
structure Frac where
  num : ℤ
  den : ℕ
  deriving Repr, DecidableEq

namespace Frac

def zero : Frac := ⟨0, 1⟩
def one : Frac := ⟨1, 1⟩
def ofInt (z : ℤ) : Frac := ⟨z, 1⟩
def ofNat (n : ℕ) : Frac := ⟨(n : ℤ), 1⟩
def mkQ (n : ℤ) (d : ℕ) : Frac := ⟨n, d⟩

def add (a b : Frac) : Frac :=
  ⟨a.num * (b.den : ℤ) + b.num * (a.den : ℤ), a.den * b.den⟩

def mul (a b : Frac) : Frac :=
  ⟨a.num * b.num, a.den * b.den⟩

def pow (a : Frac) : ℕ → Frac
  | 0 => one
  | k + 1 => mul a (pow a k)

def isZero (a : Frac) : Bool :=
  a.num == 0

def eqQ (a b : Frac) : Bool :=
  a.num * (b.den : ℤ) == b.num * (a.den : ℤ)

noncomputable def toRat (a : Frac) : ℚ :=
  (a.num : ℚ) / (a.den : ℚ)

end Frac

private def natSqrtSearch (n lo hi : ℕ) : ℕ → Option ℕ
  | 0 => none
  | fuel + 1 =>
    if hi < lo then none
    else
      let mid := (lo + hi) / 2
      let sq := mid * mid
      if sq == n then some mid
      else if sq < n then natSqrtSearch n (mid + 1) hi fuel
      else if mid == 0 then none
      else natSqrtSearch n lo (mid - 1) fuel

/-- Kernel-reducible check whether `q : Frac` (`den > 0`) equals a nonnegative integer square `k²`. -/
def intSqrtOfFrac? (q : Frac) : Option ℕ :=
  if (0 < q.den) && decide (0 ≤ q.num) then
    let n := q.num.natAbs
    if n % q.den == 0 then
      natSqrtSearch (n / q.den) 0 (n / q.den) 64
    else none
  else none

/-- Finite pole `c ∈ ℚ` of `r(x)` specified by its principal Laurent list
`[a₁, a₂, ..., aₘ]` representing `∑_{j=1}^m aⱼ / (x - c)^j`. -/
structure PoleLaurent where
  loc : Frac
  principal : List Frac
  deriving Repr, DecidableEq

/-- Factored rational potential `r(x) = ∑ c_k x^k + ∑_p ∑_j a_{p,j}/(x - c_p)^j`. -/
structure RationalPotential where
  poly : List Frac
  poles : List PoleLaurent
  deriving Repr, DecidableEq

/-- Remove trailing zero coefficients from an ascending coefficient list. -/
def trimZeros (xs : List Frac) : List Frac :=
  (xs.reverse.dropWhile Frac.isZero).reverse

/-- Effective order `o(c) ≥ 0` of a pole `c` (length after trimming trailing zeros). -/
def poleOrder (p : PoleLaurent) : ℕ :=
  (trimZeros p.principal).length

/-- Leading principal coefficient (`a_{o(c)}`) at pole `c`, or `0` if empty. -/
def poleLeadingCoeff (p : PoleLaurent) : Frac :=
  (trimZeros p.principal).getLastD Frac.zero

/-- Exact coefficient of `x^{-n}` (`n ≥ 1`) contributed by one pole `p` via
`(x - c)^{-j} = ∑_{n ≥ j} C(n-1, j-1) c^{n-j} x^{-n}`. -/
def poleCoeffInfAux (loc : Frac) (n : ℕ) : ℕ → List Frac → Frac
  | _, [] => Frac.zero
  | j, a :: rest =>
    let term :=
      if j ≤ n then
        Frac.mul (Frac.mul a (Frac.ofNat (Nat.choose (n - 1) (j - 1)))) (Frac.pow loc (n - j))
      else Frac.zero
    Frac.add term (poleCoeffInfAux loc n (j + 1) rest)

/-- Exact Laurent coefficient of `x^{-n}` (`n ≥ 1`) at infinity across all finite poles. -/
def laurentCoeffInf (r : RationalPotential) (n : ℕ) : Frac :=
  if n == 0 then Frac.zero
  else r.poles.foldl (fun acc p => Frac.add acc (poleCoeffInfAux p.loc n 1 p.principal)) Frac.zero

/-- Find the smallest `n ∈ [1, ..., bound]` with `laurentCoeffInf r n ≠ 0`. -/
def findFirstNonzeroInf (r : RationalPotential) : ℕ → ℕ → Option ℤ
  | _, 0 => none
  | n, fuel + 1 =>
    if !(laurentCoeffInf r n).isZero then some (n : ℤ)
    else findFirstNonzeroInf r (n + 1) fuel

/-- Automatic exact order at infinity `ord_∞(r) = deg(denom) - deg(num)` computed directly from
the polynomial part and finite-pole Laurent expansion (`none` if `r ≡ 0`). -/
def ordInf (r : RationalPotential) : Option ℤ :=
  let pt := trimZeros r.poly
  if !pt.isEmpty then
    some (-((pt.length - 1 : ℕ) : ℤ))
  else
    let totalOrder := (r.poles.map poleOrder).sum + 1
    findFirstNonzeroInf r 1 totalOrder

/-- Leading coefficient `b_∞` of `x^{-2}` when `ord_∞(r) ≥ 2`. -/
def bInfOrder2 (r : RationalPotential) : Frac :=
  laurentCoeffInf r 2

/-- **Theorem 3 (`LeanKovacic.laurent_order_inf_benchmarks`):**
Kernel-verified automatic Laurent order-at-infinity and cancellation detection via `decide` on:
1. Airy `r(x) = x` (`ord_∞ = -1`),
2. Bessel `ν = 0` `r(x) = 1 - 1/(4x²)` (`ord_∞ = 0`),
3. WEKK-SUT pre-repair Case S `r(x) = 1/4 + 1/x³` (`ord_∞ = 0`),
4. WEKK-SUT Defect-#8 repaired slot `r(x) = -3/(16x²) + 3/(4x³)` (`ord_∞ = 2, b_∞ = -3/16`),
5. Exact `x^{-1}, x^{-2}` Fuchsian cancellation `1/x² + 1/(x-1)² - 2/(x-2)²` (`ord_∞ = 3`, `c₃ = -6`). -/
theorem laurent_order_inf_benchmarks :
    let airy : RationalPotential := ⟨[Frac.zero, Frac.one], []⟩
    let bessel0 : RationalPotential := ⟨[Frac.one], [⟨Frac.zero, [Frac.zero, ⟨-1, 4⟩]⟩]⟩
    let wekkCaseS : RationalPotential := ⟨[⟨1, 4⟩], [⟨Frac.zero, [Frac.zero, Frac.zero, Frac.one]⟩]⟩
    let wekkRepaired : RationalPotential := ⟨[], [⟨Frac.zero, [Frac.zero, ⟨-3, 16⟩, ⟨3, 4⟩]⟩]⟩
    let fuchsianCancel : RationalPotential :=
      ⟨[], [⟨Frac.zero, [Frac.zero, Frac.one]⟩,
            ⟨Frac.one, [Frac.zero, Frac.one]⟩,
            ⟨Frac.ofInt 2, [Frac.zero, Frac.ofInt (-2)]⟩]⟩
    ordInf airy = some (-1) ∧
    ordInf bessel0 = some 0 ∧
    ordInf wekkCaseS = some 0 ∧
    ordInf wekkRepaired = some 2 ∧
    Frac.eqQ (bInfOrder2 wekkRepaired) ⟨-3, 16⟩ = true ∧
    (laurentCoeffInf fuchsianCancel 1).isZero = true ∧
    (laurentCoeffInf fuchsianCancel 2).isZero = true ∧
    Frac.eqQ (laurentCoeffInf fuchsianCancel 3) (Frac.ofInt (-6)) = true ∧
    ordInf fuchsianCancel = some 3 := by
  decide

end LeanKovacic
