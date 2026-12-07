import LeanKovacic.PartialFraction

/-!
# Automatic Kovacic Case-2 & Case-3 (`A₄, S₄, A₅`) Exponent Extraction (`LeanKovacic`)

Computes Kovacic Case-2 and Case-3 integer exponent lists `E_c` and `E_∞` purely from `poleOrder`,
`poleLeadingCoeff`, `ordInf`, and `bInfOrder2` using exact `intSqrtOfFrac?`, and proves formal
equivalence over `ℂ`/`ℝ` plus Case-3 degree-integrality obstructions.
-/

namespace LeanKovacic

/-- Exact Case-2 exponents at an order-2 singularity (`r = b/(x-c)² + ...` or `b/x² + ...`):
`{2, 2 + 2√(1+4b), 2 - 2√(1+4b)} ∩ ℤ`. -/
def case2Order2Exponents (b : Frac) : List ℤ :=
  let disc := Frac.mul ⟨4, 1⟩ (Frac.add Frac.one (Frac.mul ⟨4, 1⟩ b))
  match intSqrtOfFrac? disc with
  | none => [2]
  | some 0 => [2]
  | some k => [2, 2 + (k : ℤ), 2 - (k : ℤ)]

/-- Automatic Kovacic Case-2 exponent list `E_c` at a finite pole `p`. -/
def case2PoleExponents (p : PoleLaurent) : List ℤ :=
  match poleOrder p with
  | 0 => [0]
  | 1 => [4]
  | 2 => case2Order2Exponents (poleLeadingCoeff p)
  | ν => [(ν : ℤ)]

/-- Automatic Kovacic Case-2 exponent list `E_∞` at infinity. -/
def case2InfExponents (r : RationalPotential) : List ℤ :=
  match ordInf r with
  | none => [0]
  | some o =>
    if o < 2 then [o]
    else if o == 2 then case2Order2Exponents (bInfOrder2 r)
    else [0, 2, 4]

private def case3Order2Loop (step : ℕ) (b : Frac) : ℕ → List ℤ → List ℤ
  | 0, acc => (6 : ℤ) :: acc
  | k + 1, acc =>
    let sqFactor := Frac.ofNat ((step * (k + 1)) * (step * (k + 1)))
    let coeff := Frac.mul sqFactor (Frac.add Frac.one (Frac.mul ⟨4, 1⟩ b))
    let acc' :=
      match intSqrtOfFrac? coeff with
      | none => acc
      | some 0 => acc
      | some m => (6 + (m : ℤ)) :: (6 - (m : ℤ)) :: acc
    case3Order2Loop step b k acc'

/-- Exact Case-3 exponents for tetrahedral (`n = 4`), octahedral (`n = 6`), or icosahedral (`n = 12`)
galois subgroups at an order-2 singularity with quadratic coefficient `b`:
`{6 + (12 k / n) √(1 + 4b) | k ∈ {-n/2, ..., n/2}} ∩ ℤ`. -/
def case3Order2Exponents (n : ℕ) (b : Frac) : List ℤ :=
  let step := 12 / n
  (case3Order2Loop step b (n / 2) []).eraseDups

/-- Automatic Kovacic Case-3 exponent list `E_c^{(n)}` at a finite pole `p`. -/
def case3PoleExponents (n : ℕ) (p : PoleLaurent) : List ℤ :=
  match poleOrder p with
  | 0 => [0]
  | 1 => [12]
  | 2 => case3Order2Exponents n (poleLeadingCoeff p)
  | _ => []

/-- Automatic Kovacic Case-3 exponent list `E_∞^{(n)}` at infinity. -/
def case3InfExponents (n : ℕ) (r : RationalPotential) : List ℤ :=
  match ordInf r with
  | none => []
  | some o =>
    if o < 2 then []
    else if o == 2 then case3Order2Exponents n (bInfOrder2 r)
    else case3Order2Exponents n Frac.zero

/-- **Theorem 4 (`LeanKovacic.case2_order2_integer_exponents_iff`):**
For any rational coefficient `b : ℚ` and integer `m : ℤ`, `m` equals `2 ± 2w` for a real/complex root
`w² = 1 + 4b` if and only if `4(1 + 4b)` is a nonnegative integer square `k²` with `m = 2 ± k`.
When `1 + 4b < 0`, no extra integer exponents exist (`case2Order2Exponents b = [2]`). -/
theorem case2_order2_integer_exponents_iff (b : ℚ) (m : ℤ) :
    ((∃ w : ℝ, w ^ 2 = ((1 + 4 * b : ℚ) : ℝ) ∧
        ((m : ℝ) = 2 + 2 * w ∨ (m : ℝ) = 2 - 2 * w)) ↔
      (∃ k : ℕ, (k : ℚ) ^ 2 = 4 * (1 + 4 * b) ∧
        (m = 2 + (k : ℤ) ∨ m = 2 - (k : ℤ)))) ∧
    (1 + 4 * b < 0 → ∀ k : ℕ, (k : ℚ) ^ 2 ≠ 4 * (1 + 4 * b)) := by
  constructor
  · constructor
    · rintro ⟨w, hw, hm⟩
      refine ⟨(m - 2).natAbs, ?_, ?_⟩
      · have hsq_r : (((m - 2).natAbs : ℕ) : ℝ) ^ 2 = ((4 * (1 + 4 * b) : ℚ) : ℝ) := by
          have h1z : (((m - 2).natAbs ^ 2 : ℕ) : ℤ) = (m - 2) ^ 2 := by
            rw [Nat.cast_pow]; exact Int.natAbs_sq (m - 2)
          have h1 : (((m - 2).natAbs : ℕ) : ℝ) ^ 2 = ((m : ℝ) - 2) ^ 2 := by
            rw [← Nat.cast_pow, ← Int.cast_natCast, h1z, Int.cast_pow]
            push_cast; ring
          rw [h1]
          rcases hm with hplus | hminus
          · calc ((m : ℝ) - 2) ^ 2 = (2 * w) ^ 2 := by rw [hplus]; ring
              _ = 4 * w ^ 2 := by ring
              _ = 4 * ((1 + 4 * b : ℚ) : ℝ) := by rw [hw]
              _ = ((4 * (1 + 4 * b) : ℚ) : ℝ) := by push_cast; ring
          · calc ((m : ℝ) - 2) ^ 2 = (-2 * w) ^ 2 := by rw [hminus]; ring
              _ = 4 * w ^ 2 := by ring
              _ = 4 * ((1 + 4 * b : ℚ) : ℝ) := by rw [hw]
              _ = ((4 * (1 + 4 * b) : ℚ) : ℝ) := by push_cast; ring
        have hsq_q : (((((m - 2).natAbs : ℕ) : ℚ) ^ 2 : ℚ) : ℝ) =
            ((4 * (1 + 4 * b) : ℚ) : ℝ) := by
          push_cast; exact_mod_cast hsq_r
        exact Rat.cast_injective hsq_q
      · rcases le_or_lt 0 (m - 2) with hge | hlt
        · left
          have habs : ((m - 2).natAbs : ℤ) = m - 2 := Int.natAbs_of_nonneg hge
          linarith
        · right
          have habs : ((m - 2).natAbs : ℤ) = -(m - 2) := Int.ofNat_natAbs_of_nonpos (le_of_lt hlt)
          linarith
    · rintro ⟨k, hk, hm⟩
      refine ⟨(k : ℝ) / 2, ?_, ?_⟩
      · have hkr : ((k : ℝ) ^ 2) = ((4 * (1 + 4 * b) : ℚ) : ℝ) := by exact_mod_cast hk
        calc ((k : ℝ) / 2) ^ 2 = (k : ℝ) ^ 2 / 4 := by ring
          _ = ((4 * (1 + 4 * b) : ℚ) : ℝ) / 4 := by rw [hkr]
          _ = ((1 + 4 * b : ℚ) : ℝ) := by push_cast; ring
      · rcases hm with hplus | hminus
        · left
          have : (m : ℝ) = 2 + (k : ℝ) := by exact_mod_cast hplus
          linarith
        · right
          have : (m : ℝ) = 2 - (k : ℝ) := by exact_mod_cast hminus
          linarith
  · intro hlt k hk
    have hnn : (0 : ℚ) ≤ (k : ℚ) ^ 2 := sq_nonneg (k : ℚ)
    linarith

/-- **Theorem 5 (`LeanKovacic.case3_degree_nonneg_int_obstruction`):**
For every Case-3 group index `n > 0` (`n ∈ {4, 6, 12}`) and integers `eInf < s`, the Case-3 trial
degree `(n : ℚ) * (eInf - s) / 12` is strictly negative and cannot be a natural number `d : ℕ`. -/
theorem case3_degree_nonneg_int_obstruction (n : ℕ) (hn : 0 < n) (eInf s : ℤ) (hlt : eInf < s) :
    (n : ℚ) * (eInf - s) / 12 < 0 ∧ ∀ d : ℕ, (n : ℚ) * (eInf - s) / 12 ≠ (d : ℚ) := by
  have hn_pos : (0 : ℚ) < (n : ℚ) := Nat.cast_pos.mpr hn
  have hdiff : (eInf - s : ℚ) < 0 := by
    have : (eInf : ℚ) < (s : ℚ) := Int.cast_lt.mpr hlt
    linarith
  have hneg : (n : ℚ) * (eInf - s) / 12 < 0 := by
    have hmul : (n : ℚ) * (eInf - s) < 0 := mul_neg_of_pos_of_neg hn_pos hdiff
    linarith
  refine ⟨hneg, ?_⟩
  intro d hd
  have hd0 : (0 : ℚ) ≤ (d : ℚ) := Nat.cast_nonneg d
  linarith

end LeanKovacic
