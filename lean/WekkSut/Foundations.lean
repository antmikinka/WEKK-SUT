import Mathlib.Tactic
import Mathlib.Data.Real.Sqrt

/-!
# WEKK-SUT Foundations: Gauge / Exact 1-Form No-Go and KK Charge Ratio (U2)

Formal Lean 4 verifications anchored to the sealed WEKK-SUT corpus (cite-don't-rewrite):
- `math/A_MU_AND_F_IDENTITY.md` (§1–§3), `math/RES_B0_PARADOX.md`:
  Exact 1-form identity `A_μ = ∂_μ χ` / `Q_μ = ∂_μ (ln χ)` ⟹ `F_{μν} = 0` (and `B = ∇ × ∇χ = 0`),
  plus gauge invariance of `F_{μν}` under `A'_μ = A_μ + ∂_μ f`.
- `math/SM_STAGE6_VERIFICATION.md` (§4), `math/KK_REMAINDER_Q2.md`:
  Generalized 5D Kaluza–Klein charge-to-mass ratio `Q = p̂₅ / √(m̂² φ² + p̂₅²)`,
  its `m̂ = 1` reduction, strict sub-unity bound `0 ≤ Q² < 1`, and the Stage 6 §4 erratum
  verification (`q / β` without spurious `1/φ`).
-/

namespace WekkSut.Foundations

/-- Antisymmetric 2-form field strength `F_{μν} = ∂_μ A_ν - ∂_ν A_μ`,
represented abstractly by the partial derivative operator `D μ A ν = ∂_μ A_ν`. -/
def fieldStrength {ι : Type*} (D : ι → (ι → ℝ) → ι → ℝ) (A : ι → ℝ) (μ ν : ι) : ℝ :=
  D μ A ν - D ν A μ

/-- **Exact 1-form no-go (`A_MU_AND_F_IDENTITY.md` §1, `res_b0_paradox` / `spec_weyl_F_identity`).**
If a 1-form `A` is exact (`A_ν = ∂_ν f`, covering both Minderle's `A = ∇χ` and the Weyl twin
`Q = d(ln χ)`) and mixed partials commute (`∂_μ ∂_ν f = ∂_ν ∂_μ f`), then the field strength
`F_{μν}` vanishes identically. -/
theorem exact_one_form_field_strength_zero
    {ι : Type*} (D : ι → (ι → ℝ) → ι → ℝ) (A : ι → ℝ)
    (hcomm : ∀ μ ν, D μ A ν = D ν A μ) (μ ν : ι) :
    fieldStrength D A μ ν = 0 := by
  unfold fieldStrength
  linarith [hcomm μ ν]

/-- **3D Curl of a Gradient (`A_MU_AND_F_IDENTITY.md` §1): `B = ∇ × ∇χ = 0`.**
For any smooth scalar `χ` whose second partial derivatives `H i j = ∂_i ∂_j χ` are symmetric
(`H i j = H j i`), all three components of `B = ∇ × (∇χ)` vanish identically. -/
theorem curl_grad_zero (H : Fin 3 → Fin 3 → ℝ) (hsym : ∀ i j, H i j = H j i) :
    (H 1 2 - H 2 1 = 0) ∧ (H 2 0 - H 0 2 = 0) ∧ (H 0 1 - H 1 0 = 0) := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith [hsym 1 2, hsym 2 0, hsym 0 1]

/-- **Gauge / Weyl-Shift Invariance (`A_MU_AND_F_IDENTITY.md` §3).**
Adding an exact 1-form `g` (e.g., `d(ln χ)`) to the KK potential `A` leaves `F_{μν}` strictly
invariant whenever `D` is additive and `g` has commuting partials (`∂_μ g_ν = ∂_ν g_μ`).
Thus scale `χ` cannot generate `F`: `F(A + d ln χ) = F(A)`. -/
theorem fieldStrength_add_exact
    {ι : Type*} (D : ι → (ι → ℝ) → ι → ℝ) (A g : ι → ℝ)
    (hadd : ∀ μ ν, D μ (fun k => A k + g k) ν = D μ A ν + D μ g ν)
    (hg : ∀ μ ν, D μ g ν = D ν g μ) (μ ν : ι) :
    fieldStrength D (fun k => A k + g k) μ ν = fieldStrength D A μ ν := by
  unfold fieldStrength
  rw [hadd μ ν, hadd ν μ, hg μ ν]
  ring

/-- **Generalized KK charge-to-mass ratio (`SM_STAGE6_VERIFICATION.md` §4, `SM_CHARGED_MATTER.md`).**
`Q(m̂, φ, p̂₅) = p̂₅ / √(m̂² φ² + p̂₅²)`. -/
noncomputable def kkChargeQ (m_hat φ p5_hat : ℝ) : ℝ :=
  p5_hat / Real.sqrt (m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2)

/-- Exact square of `Q`: `Q² = p̂₅² / (m̂² φ² + p̂₅²)`. -/
theorem kkChargeQ_sq (m_hat φ p5_hat : ℝ) :
    (kkChargeQ m_hat φ p5_hat) ^ 2 = p5_hat ^ 2 / (m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2) := by
  unfold kkChargeQ
  rw [div_pow, Real.sq_sqrt (by positivity)]

/-- **Affine-gauge reduction (`SM_STAGE6_VERIFICATION.md` §4 :136–140).**
At `m̂ = 1`, `Q²` reduces verbatim to the locked `(U2)` value `p₅² / (p₅² + φ²)`. -/
theorem kkChargeQ_sq_unit_mass (φ p5 : ℝ) :
    (kkChargeQ 1 φ p5) ^ 2 = p5 ^ 2 / (p5 ^ 2 + φ ^ 2) := by
  rw [kkChargeQ_sq]
  ring

/-- **Strict sub-unity bound for massive 5D geodesics (`U2` scalar coefficient `1 - Q² > 0`).**
Whenever `m̂ ≠ 0` and `φ ≠ 0`, `0 ≤ Q² < 1`, hence `1 - Q² = m̂² φ² / (m̂² φ² + p̂₅²) > 0`. -/
theorem one_sub_kkChargeQ_sq (m_hat φ p5_hat : ℝ) (hm : m_hat ≠ 0) (hφ : φ ≠ 0) :
    1 - (kkChargeQ m_hat φ p5_hat) ^ 2 = (m_hat ^ 2 * φ ^ 2) / (m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2) ∧
    0 < 1 - (kkChargeQ m_hat φ p5_hat) ^ 2 := by
  have hpos1 : 0 < m_hat ^ 2 * φ ^ 2 := by positivity
  have hden : 0 < m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2 := by positivity
  have hne : m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2 ≠ 0 := ne_of_gt hden
  have hEq : 1 - (kkChargeQ m_hat φ p5_hat) ^ 2 =
      (m_hat ^ 2 * φ ^ 2) / (m_hat ^ 2 * φ ^ 2 + p5_hat ^ 2) := by
    rw [kkChargeQ_sq]
    field_simp [hne]
  exact ⟨hEq, by rw [hEq]; positivity⟩

/-- **Stage 6 §4 Erratum Verification (`SM_STAGE6_VERIFICATION.md` :144–150, `KK_REMAINDER_Q2.md` :72).**
With `q = p₅ / φ²` and `β = √(p₅² + φ²) / φ²` (`φ ≠ 0`), the ratio `q / β` equals
`p₅ / √(p₅² + φ²)` exactly — confirming that the extra `1 / φ` factor printed on line 72 of
`KK_REMAINDER_Q2.md` was a single-line typographical slip. -/
theorem stage6_kk_remainder_erratum_check (φ p5 : ℝ) (hφ : φ ≠ 0) :
    (p5 / φ ^ 2) / (Real.sqrt (p5 ^ 2 + φ ^ 2) / φ ^ 2) = p5 / Real.sqrt (p5 ^ 2 + φ ^ 2) := by
  have hφ2 : φ ^ 2 ≠ 0 := pow_ne_zero 2 hφ
  field_simp [hφ2]

end WekkSut.Foundations
