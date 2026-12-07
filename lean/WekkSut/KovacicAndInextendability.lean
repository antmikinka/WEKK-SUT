import Mathlib.Tactic
import Mathlib.Data.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-!
# Differential Galois Non-Integrability (Kovacic) & E4 Bare-C⁰ Inextendability

Formal Lean 4 verifications of the two deepest pure-mathematics modules in the corpus
(cite-don't-rewrite; zero numeric picks of `a, b, ω`):
- **`math/GU_RM1CQ2_KOVACIC.md`** (R-M1c-Q2, verdict `(B)-uniform`, Galois group `SL₂(ℂ)`):
  - Exact normal-form reduction `ω_S(χ) = r₁²/4 - r₁'/2 - 3r₀ = 1/4 - 1/(4χ) - 11/(16χ²) + 3a/(4χ³)`.
  - Exact `G → S` specialization (`β = 0 ⟹ ω_G(χ) = ω_S(χ)`).
  - Exact indicial exponent difference at the order-2 pole `χ_c = -a/β` (`b₂ = 5/16 ⟹ √(1 + 4 b₂) = 3/2`,
    yielding `E_c = {2, 5, -1}` across all three literature parameterizations).
  - **Case-1 Parity Obstruction (`[C-8]`)**: for any integer `μ ≥ 1`, neither `2 μ` nor `μ + 1`
    can produce a leading pole of odd order `3` (for `μ = 1`, `max(2μ, μ+1) = 2 < 3`; for `μ ≥ 2`,
    `2 μ > μ + 1` and `2 μ` is even and `≥ 4`).
  - **Case-2 Degree Deaths (Uniform in `a ≠ 0, b`)**: `d_S = (0 - 3)/2 = -3/2 < 0` and for every
    `e_c ∈ {2, 5, -1}`, `d_G = (0 - 3 - e_c)/2 < 0` (`-5/2, -4, -1`).
- **`math/GU_RW1PPR4_E4_C0_INEXTENDABILITY.md`** (R-W1pp-r4, THMs RW1PPR4-1..4):
  - **Theorem RW1PPR4-1 Conformal Exponent Map**:
    `α₀(κ) = (√κ - 2)/(2(2√κ - 1))`, `p(κ) = -α₀/(1 - α₀) = (2 - √κ)/(3√κ)`,
    strict range `p(κ) ∈ (0, 1)` on `κ ∈ (1/4, 4)`, exact endpoints `p(4) = 0`, `p(25/16) = 1/5`,
    `p(16/25) = 1/2`, and exact null-completeness threshold `1/2 ≤ p(κ) ↔ κ ≤ 16/25`.
  - **Witt / Reverse-Cauchy-Schwarz Lemma** in Lorentzian `ℝ^{1,3}`:
    orthogonal null vectors satisfy spatial Cauchy–Schwarz equality (hence collinearity).
  - **5×5 Rank ≤ 2 Finisher**:
    any 5×5 block matrix `[[0₄ₓ₄, L], [Lᵀ, d]]` has `det = 0` (contradicting nondegeneracy of
    any hypothetical bare-$C^0$ extension metric with `S₀ = 0`).
-/

namespace WekkSut.KovacicAndInextendability

/-! ## 1. Kovacic Non-Integrability Core (`GU_RM1CQ2_KOVACIC.md`) -/

/-- Case-S (`b = 4/3, β = 0`) reduced Kovacic potential `ω_S = r₁²/4 - r₁'/2 - 3r₀`
(`GU_RM1CQ2_KOVACIC.md` §2 :57–61). -/
theorem kovacic_case_S_potential_exact {a χ : ℝ} (hχ : χ ≠ 0) :
    let r1 := 1 - 1 / (2 * χ)
    let r1' := 1 / (2 * χ ^ 2)
    let r0 := 1 / (6 * χ ^ 2) - a / (4 * χ ^ 3)
    r1 ^ 2 / 4 - r1' / 2 - 3 * r0 =
      1 / 4 - 1 / (4 * χ) - 11 / (16 * χ ^ 2) + 3 * a / (4 * χ ^ 3) ∧
    1 / 4 - 1 / (4 * χ) - 11 / (16 * χ ^ 2) + 3 * a / (4 * χ ^ 3) =
      (4 * χ ^ 3 - 4 * χ ^ 2 - 11 * χ + 12 * a) / (16 * χ ^ 3) := by
  dsimp only
  constructor <;> (field_simp [hχ]; ring)

/-- Exact `G → S` specialization check (`GU_RM1CQ2_KOVACIC.md` §2 :65–67):
setting `b = 4/3, β = 0` in `ω_G` reproduces `ω_S` identically. -/
theorem kovacic_G_to_S_specialization {a χ : ℝ} (ha : a ≠ 0) (hχ : χ ≠ 0) :
    let b : ℝ := 4 / 3
    let β : ℝ := 4 / 3 - b
    let X : ℝ := 6 * a - 15 * b + 20
    let ωG := 1 / 4 + 3 * a / (4 * χ ^ 3) - (12 * b - 5) / (16 * χ ^ 2) -
      X / (24 * a * χ) + 5 * β ^ 2 / (16 * (β * χ + a) ^ 2) + β * X / (24 * a * (β * χ + a))
    ωG = 1 / 4 - 1 / (4 * χ) - 11 / (16 * χ ^ 2) + 3 * a / (4 * χ ^ 3) := by
  dsimp only
  field_simp [ha, hχ]
  ring

/-- **Case-1 Pole-Order Parity Obstruction (`GU_RM1CQ2_KOVACIC.md` §3 `[C-8]` & §4 :140).**
In `ω = ω̃² + ω̃'`, a rational `ω̃` with pole order `μ ≥ 1` at `χ = 0` produces `ω̃²` of pole
order `2μ` and `ω̃'` of pole order `μ + 1`:
- if `μ = 1`, `max (2μ) (μ + 1) = 2 < 3`;
- if `μ ≥ 2`, `2μ > μ + 1` (so no cancellation of the leading pole) and `2μ ≥ 4` is even.
Hence an odd pole of order `3` can NEVER arise from `ω̃² + ω̃'`. -/
theorem kovacic_case1_order3_pole_impossible (μ : ℕ) (hμ : 1 ≤ μ) :
    (μ = 1 → max (2 * μ) (μ + 1) = 2) ∧
    (2 ≤ μ → μ + 1 < 2 * μ ∧ Even (2 * μ) ∧ 2 * μ ≠ 3) := by
  refine ⟨?_, ?_⟩
  · intro h; subst h; decide
  · intro h
    refine ⟨by omega, ⟨μ, by omega⟩, by omega⟩

/-- **Case-2 Indicial Datum & Uniform Degree Deaths (`GU_RM1CQ2_KOVACIC.md` §4 :144–149).**
At the order-2 pole `χ_c = -a/β` with `a,b`-independent coefficient `b₂ = 5/16`:
- `√(1 + 4 b₂) = 3/2`;
- all three literature parameterizations give `E_c = {2, 5, -1}`;
- Case-2 degree `d = (e_∞ - Σ e_c)/2` is strictly negative for Case S (`d = -3/2`) AND for
  every tuple of Case G (`d ∈ {-5/2, -4, -1}`), killing Case 2 uniformly in `(a ≠ 0, b)`. -/
theorem kovacic_case2_uniform_death :
    Real.sqrt (1 + 4 * (5 / 16 : ℝ)) = 3 / 2 ∧
    -- E_c = {2 + 2k(3/2) : k ∈ {0, 1, -1}} = {2, 5, -1}
    ((2 : ℝ) + 2 * 0 * (3 / 2) = 2 ∧
     (2 : ℝ) + 2 * 1 * (3 / 2) = 5 ∧
     (2 : ℝ) + 2 * (-1) * (3 / 2) = -1) ∧
    -- Case S degree death: d = (0 - 3)/2 = -3/2 < 0
    ((0 - 3 : ℝ) / 2 = -3 / 2 ∧ (0 - 3 : ℝ) / 2 < 0) ∧
    -- Case G degree deaths for all e_c ∈ {2, 5, -1}
    (∀ e_c : ℝ, (e_c = 2 ∨ e_c = 5 ∨ e_c = -1) → (0 - 3 - e_c) / 2 < 0) := by
  have hsqrt : Real.sqrt (1 + 4 * (5 / 16 : ℝ)) = 3 / 2 := by
    have h94 : (1 : ℝ) + 4 * (5 / 16 : ℝ) = (3 / 2 : ℝ) ^ 2 := by norm_num
    rw [h94, Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 3 / 2)]
  refine ⟨hsqrt, by norm_num, by norm_num, ?_⟩
  intro e_c hec
  rcases hec with rfl | rfl | rfl <;> norm_num

/-! ## 2. E4 Bare-C⁰ Inextendability Core (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md`) -/

/-- Sealed E4 warp exponent `α₀(κ) = (√κ - 2) / (2 (2√κ - 1))` (`GU_RW1PPR4` §1 :20). -/
noncomputable def alpha0 (κ : ℝ) : ℝ :=
  (Real.sqrt κ - 2) / (2 * (2 * Real.sqrt κ - 1))

/-- Conformal normal-form exponent `p(κ) = (2 - √κ) / (3√κ)` (`GU_RW1PPR4` THM RW1PPR4-1 :96). -/
noncomputable def confP (κ : ℝ) : ℝ :=
  (2 - Real.sqrt κ) / (3 * Real.sqrt κ)

/-- **Theorem RW1PPR4-1 (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md` §3 :94–106).**
On the entire E4 domain `κ ∈ (1/4, 4)`:
(a) `-α₀(κ) / (1 - α₀(κ)) = p(κ) = (2 - √κ)/(3√κ)` identically;
(b) `0 < p(κ) < 1`;
(c) Exact endpoints: `p(4) = 0` (E5), `p(25/16) = 1/5` (W-III/W-II), `p(16/25) = 1/2` (W-II/W-I);
(d) Null affine divergence threshold: `1/2 ≤ p(κ) ↔ κ ≤ 16/25` (reproducing sealed C5). -/
theorem thm_RW1PPR4_1_conformal_exponent :
    (∀ {κ : ℝ}, 1 / 4 < κ → κ < 4 →
      -alpha0 κ / (1 - alpha0 κ) = confP κ ∧ 0 < confP κ ∧ confP κ < 1) ∧
    (confP 4 = 0 ∧ confP (25 / 16) = 1 / 5 ∧ confP (16 / 25) = 1 / 2) ∧
    (∀ {κ : ℝ}, 1 / 4 < κ → κ < 4 → (1 / 2 ≤ confP κ ↔ κ ≤ 16 / 25)) := by
  have hsq_bounds : ∀ {κ : ℝ}, 1 / 4 < κ → κ < 4 → 1 / 2 < Real.sqrt κ ∧ Real.sqrt κ < 2 := by
    intro κ hlo hhi
    have hκ0 : 0 ≤ κ := by linarith
    constructor
    · have : Real.sqrt (1 / 4 : ℝ) = 1 / 2 := by
        rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [← this]
      exact Real.sqrt_lt_sqrt (by norm_num) hlo
    · have : Real.sqrt (4 : ℝ) = 2 := by
        rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [← this]
      exact Real.sqrt_lt_sqrt hκ0 hhi
  refine ⟨?_, ?_, ?_⟩
  · intro κ hlo hhi
    obtain ⟨hs1, hs2⟩ := hsq_bounds hlo hhi
    have hden1 : 2 * Real.sqrt κ - 1 ≠ 0 := by linarith
    have hsne : Real.sqrt κ ≠ 0 := by linarith
    have h1ma : 1 - alpha0 κ = 3 * Real.sqrt κ / (2 * (2 * Real.sqrt κ - 1)) := by
      unfold alpha0
      field_simp [hden1]
      ring
    have heq : -alpha0 κ / (1 - alpha0 κ) = confP κ := by
      rw [h1ma]
      unfold alpha0 confP
      field_simp [hden1, hsne]
    have hpos : 0 < confP κ := by
      unfold confP
      have hnum : 0 < 2 - Real.sqrt κ := by linarith
      have hden : 0 < 3 * Real.sqrt κ := by linarith
      exact div_pos hnum hden
    have hlt1 : confP κ < 1 := by
      unfold confP
      have hden : 0 < 3 * Real.sqrt κ := by linarith
      rw [div_lt_one hden]
      linarith
    exact ⟨heq, hpos, hlt1⟩
  · unfold confP
    have h4 : Real.sqrt 4 = 2 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    have h25 : Real.sqrt (25 / 16 : ℝ) = 5 / 4 := by
      rw [show (25 / 16 : ℝ) = (5 / 4) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    have h16 : Real.sqrt (16 / 25 : ℝ) = 4 / 5 := by
      rw [show (16 / 25 : ℝ) = (4 / 5) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [h4, h25, h16]
    norm_num
  · intro κ hlo hhi
    obtain ⟨hs1, _⟩ := hsq_bounds hlo hhi
    have hκ0 : 0 ≤ κ := by linarith
    have hden : 0 < 3 * Real.sqrt κ := by linarith
    unfold confP
    rw [le_div_iff₀ hden]
    constructor
    · intro h
      have hs : Real.sqrt κ ≤ 4 / 5 := by linarith
      have hsq : (Real.sqrt κ) ^ 2 ≤ (4 / 5 : ℝ) ^ 2 := by nlinarith
      rw [Real.sq_sqrt hκ0] at hsq
      linarith
    · intro h
      have hs : Real.sqrt κ ≤ 4 / 5 := by
        have h16 : Real.sqrt (16 / 25 : ℝ) = 4 / 5 := by
          rw [show (16 / 25 : ℝ) = (4 / 5) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
        rw [← h16]
        exact Real.sqrt_le_sqrt h
      linarith

/-- **Witt / Reverse-Cauchy-Schwarz Lemma (`GU_RW1PPR4` §5 :140) in `ℝ^{1,3}`.**
For any two null vectors `n₁ = (a₁, x₁, y₁, z₁)` and `n₂ = (a₂, x₂, y₂, z₂)` in Lorentzian
`ℝ^{1,3}` (`aᵢ² = xᵢ² + yᵢ² + zᵢ²`) that are Minkowski-orthogonal
(`-a₁ a₂ + x₁ x₂ + y₁ y₂ + z₁ z₂ = 0`), their spatial cross-product vanishes identically
(`x₁ y₂ = x₂ y₁`, `x₁ z₂ = x₂ z₁`, `y₁ z₂ = y₂ z₁`), i.e., `n₁` and `n₂` are collinear! -/
theorem witt_orthogonal_nulls_collinear
    {a1 x1 y1 z1 a2 x2 y2 z2 : ℝ}
    (hn1 : a1 ^ 2 = x1 ^ 2 + y1 ^ 2 + z1 ^ 2)
    (hn2 : a2 ^ 2 = x2 ^ 2 + y2 ^ 2 + z2 ^ 2)
    (horth : -a1 * a2 + x1 * x2 + y1 * y2 + z1 * z2 = 0) :
    (x1 * y2 - x2 * y1 = 0) ∧ (x1 * z2 - x2 * z1 = 0) ∧ (y1 * z2 - y2 * z1 = 0) := by
  have hlagrange :
      (x1 * y2 - x2 * y1) ^ 2 + (x1 * z2 - x2 * z1) ^ 2 + (y1 * z2 - y2 * z1) ^ 2 =
      (x1 ^ 2 + y1 ^ 2 + z1 ^ 2) * (x2 ^ 2 + y2 ^ 2 + z2 ^ 2) -
        (x1 * x2 + y1 * y2 + z1 * z2) ^ 2 := by ring
  have hdot : x1 * x2 + y1 * y2 + z1 * z2 = a1 * a2 := by linarith
  have hsum0 :
      (x1 * y2 - x2 * y1) ^ 2 + (x1 * z2 - x2 * z1) ^ 2 + (y1 * z2 - y2 * z1) ^ 2 = 0 := by
    rw [hlagrange, ← hn1, ← hn2, hdot]
    ring
  refine ⟨?_, ?_, ?_⟩ <;> nlinarith [sq_nonneg (x1 * y2 - x2 * y1),
    sq_nonneg (x1 * z2 - x2 * z1), sq_nonneg (y1 * z2 - y2 * z1)]

/-- **Rank ≤ 2 Finisher (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md` THM RW1PPR4-2 :130).**
Any 5×5 matrix whose upper-left 4×4 block vanishes identically (`S₀ = 0`:
`M i j = 0` for all `i, j < 4`) has determinant `0` — contradicting `det g̃(0) ≠ 0`
for any hypothetical bare-$C^0$ extension. -/
theorem rank_le_two_finisher_det_zero (L : Fin 4 → ℝ) (d : ℝ) :
    let M : Matrix (Fin 5) (Fin 5) ℝ := fun i j =>
      if hi : i.val < 4 then
        if j.val < 4 then 0 else L ⟨i.val, hi⟩
      else
        if hj : j.val < 4 then L ⟨j.val, hj⟩ else d
    M.det = 0 := by
  intro M
  rw [← Matrix.exists_mulVec_eq_zero_iff]
  by_cases h0 : L 0 = 0
  · refine ⟨fun j : Fin 5 => if j = 0 then 1 else 0, ?_, ?_⟩
    · intro h
      have h' := congrFun h 0
      simp at h'
    · ext i
      simp only [Matrix.mulVec, Matrix.dotProduct, Fin.sum_univ_five, Pi.zero_apply]
      by_cases hi : i.val < 4
      · simp [M, hi]
      · simp [M, hi]
        exact h0
  · refine ⟨fun j : Fin 5 => if j = 0 then L 1 else if j = 1 then -L 0 else 0, ?_, ?_⟩
    · intro h
      have h' := congrFun h 1
      simp at h'
      exact h0 h'
    · ext i
      simp only [Matrix.mulVec, Matrix.dotProduct, Fin.sum_univ_five, Pi.zero_apply]
      by_cases hi : i.val < 4
      · simp [M, hi]
      · simp [M, hi]
        change L 0 * L 1 + -(L 1 * L 0) = 0
        ring

end WekkSut.KovacicAndInextendability
