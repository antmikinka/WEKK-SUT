import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# Stage G4-3 — Geodesics on `(P)`, `p₅` Balance Law, & `(W)`-Side Force Law (`GU_G4_3_FORCE_LAW.md`)

Formal Lean 4 verifications anchored to the sealed corpus (`math/GU_G4_3_FORCE_LAW.md`, untouched by
G4-4's EOM correction because geodesics depend strictly on the metric `(P)`, not the field EOMs):
- **Theorem F1 (`p₅` balance law)**: `dp₅/dλ = σ' Ω² |U|²_4 + γ' B² W²`, conserved identically for
  arbitrary trajectories iff `σ' = 0 ∧ γ' = 0` (`∂_y` Killing).
- **Theorem F1' & Route 1 / Route 2 Equivalence (Control 1)**:
  At `A = 0`, expanding `dp₅/dλ = d(B² U⁵)/dλ` via `dB²/dλ = 2 B² (u·U + γ' U⁵)` reproduces the
  Christoffel 5-equation `dU⁵/dλ = e^(2(σ-γ)) σ' |U|²_4 - 2(u·U) U⁵ - γ' (U⁵)²` identically;
  and `2L / Ω² = |U|²_4 + e^(2(γ-σ)) (U⁵)²` matches Route 1's μ-equation term-for-term.
- **Theorem F3 (Guard Theorem)**: When `u_μ = ∂_μ ln φ = 0` (y-only scalar, e.g. `φ = 1`),
  every 4D gradient-force term `(2L/Ω²) u_μ` vanishes identically — no `y`-profile (`σ, γ, χ(y)`)
  generates a 4D fifth force.
- **Theorem F4 (Bulk-Ejection)**: At `W = 0`, `dW/dλ = σ' e^(2(σ-γ)) |U|²_4`, which vanishes if
  and only if `σ' = 0` (unwarped) or `|U|²_4 = 0` (4D-null). On any warped slice (`σ' ≠ 0`),
  timelike (`|U|²_4 < 0`) geodesics are ejected toward decreasing `σ`.
- **Control 2 (`(C)` limit)**: At `σ' = γ' = 0` (`Ω = B = φ`), `dp₅/dλ = 0` and the charge-running
  backforce `-(A^μ/Ω²) dp₅/dλ` vanishes identically, recovering `(U2)`'s structure.
-/

namespace WekkSut.GeodesicForceLaw

/-- Conformal weight `Ω = φ · e^σ` and bulk weight `B = φ · e^γ` (`GU_G4_3_FORCE_LAW.md` §1 :31). -/
noncomputable def weightOmega (φ σ : ℝ) : ℝ := φ * Real.exp σ
noncomputable def weightB (φ γ : ℝ) : ℝ := φ * Real.exp γ

/-- Norm first integral `2L = Ω² |U|²_4 + B² W²` (`GU_G4_3_FORCE_LAW.md` §1 :37). -/
noncomputable def twoL (Ω B U4sq W : ℝ) : ℝ := Ω ^ 2 * U4sq + B ^ 2 * W ^ 2

/-- Theorem F1 right-hand side: `dp₅/dλ = σ' Ω² |U|²_4 + γ' B² W²` (`GU_G4_3_FORCE_LAW.md` §3 :80). -/
noncomputable def dp5_dlam (σ' γ' Ω B U4sq W : ℝ) : ℝ :=
  σ' * Ω ^ 2 * U4sq + γ' * B ^ 2 * W ^ 2

/-- Theorem F1' right-hand side: `dW/dλ = σ' (Ω²/B²) |U|²_4 - γ' W² - 2 W (u·U)` (§3 :86). -/
noncomputable def dW_dlam (σ' γ' Ω B U4sq W uDotU : ℝ) : ℝ :=
  σ' * (Ω ^ 2 / B ^ 2) * U4sq - γ' * W ^ 2 - 2 * W * uDotU

/-- **Weight Ratio Identity (`GU_G4_3_FORCE_LAW.md` §2 :56, §4 :109).**
For any `φ ≠ 0`: `Ω² / B² = e^(2(σ - γ))` and `B² / Ω² = e^(2(γ - σ))` (`φ` cancels structurally). -/
theorem weight_ratio_phi_cancels {φ σ γ : ℝ} (hφ : φ ≠ 0) :
    (weightOmega φ σ) ^ 2 / (weightB φ γ) ^ 2 = Real.exp (2 * (σ - γ)) ∧
    (weightB φ γ) ^ 2 / (weightOmega φ σ) ^ 2 = Real.exp (2 * (γ - σ)) := by
  unfold weightOmega weightB
  have heσ : Real.exp σ ≠ 0 := Real.exp_ne_zero σ
  have heγ : Real.exp γ ≠ 0 := Real.exp_ne_zero γ
  have h1 : (Real.exp σ) ^ 2 / (Real.exp γ) ^ 2 = Real.exp (2 * (σ - γ)) := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_sub]
    congr 1; push_cast; ring
  have h2 : (Real.exp γ) ^ 2 / (Real.exp σ) ^ 2 = Real.exp (2 * (γ - σ)) := by
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_sub]
    congr 1; push_cast; ring
  constructor
  · calc (φ * Real.exp σ) ^ 2 / (φ * Real.exp γ) ^ 2
        = (Real.exp σ) ^ 2 / (Real.exp γ) ^ 2 := by field_simp [hφ, heγ]; ring
      _ = Real.exp (2 * (σ - γ)) := h1
  · calc (φ * Real.exp γ) ^ 2 / (φ * Real.exp σ) ^ 2
        = (Real.exp γ) ^ 2 / (Real.exp σ) ^ 2 := by field_simp [hφ, heσ]; ring
      _ = Real.exp (2 * (γ - σ)) := h2

/-- **Theorem F1 ↔ F1' Equivalence & Control 1 (`GU_G4_3_FORCE_LAW.md` §2–§4).**
With `p₅ = B² W` and `d(B²)/dλ = 2 B² (u·U + γ' W)` (`B ≠ 0`):
(a) `B² · dW/dλ + W · d(B²)/dλ = dp₅/dλ` identically (exact cancellation of `u·U` and `γ' W²`);
(b) `2L / Ω² = |U|²_4 + e^(2(γ - σ)) W²` (Route 2 reproduces Route 1's μ-equation term-for-term). -/
theorem theorem_F1_F1prime_and_control1
    {φ σ γ σ' γ' U4sq W uDotU : ℝ} (hφ : φ ≠ 0) :
    let Ω := weightOmega φ σ
    let B := weightB φ γ
    let dB2 := 2 * B ^ 2 * (uDotU + γ' * W)
    B ^ 2 * dW_dlam σ' γ' Ω B U4sq W uDotU + W * dB2 = dp5_dlam σ' γ' Ω B U4sq W ∧
    twoL Ω B U4sq W / Ω ^ 2 = U4sq + Real.exp (2 * (γ - σ)) * W ^ 2 := by
  dsimp only
  have hB : weightB φ γ ≠ 0 := mul_ne_zero hφ (Real.exp_ne_zero γ)
  have hΩ : weightOmega φ σ ≠ 0 := mul_ne_zero hφ (Real.exp_ne_zero σ)
  constructor
  · unfold dW_dlam dp5_dlam
    field_simp [hB]
    ring
  · unfold twoL
    have hrat := (weight_ratio_phi_cancels (σ := σ) (γ := γ) hφ).2
    rw [add_div, mul_div_cancel_left₀ _ (pow_ne_zero 2 hΩ), mul_div_right_comm, hrat]

/-- **Theorem F1 Killing Criterion & Control 2 (`(C)` Limit, `GU_G4_3_FORCE_LAW.md` §3–§5).**
For `Ω ≠ 0`, `B ≠ 0`: `dp₅/dλ = 0` for all trajectories `(U4sq, W)` if and only if
`σ' = 0 ∧ γ' = 0` (`∂_y` is Killing). In that `(C)` limit, the charge-running backforce
`-(A_μ / Ω²) dp₅/dλ` vanishes identically. -/
theorem theorem_F1_killing_iff {σ' γ' Ω B : ℝ} (hΩ : Ω ≠ 0) (hB : B ≠ 0) :
    (∀ U4sq W : ℝ, dp5_dlam σ' γ' Ω B U4sq W = 0) ↔ (σ' = 0 ∧ γ' = 0) := by
  unfold dp5_dlam
  constructor
  · intro hall
    have h1 := hall 1 0
    have h2 := hall 0 1
    simp only [mul_one, mul_zero, one_pow, zero_pow (by norm_num : 2 ≠ 0), add_zero, zero_add] at h1 h2
    have hΩ2 : Ω ^ 2 ≠ 0 := pow_ne_zero 2 hΩ
    have hB2 : B ^ 2 ≠ 0 := pow_ne_zero 2 hB
    exact ⟨(mul_eq_zero.mp h1).resolve_right hΩ2, (mul_eq_zero.mp h2).resolve_right hB2⟩
  · rintro ⟨rfl, rfl⟩ U4sq W
    ring

/-- **Theorem F3 (Guard Theorem, `GU_G4_3_FORCE_LAW.md` §5 :138–149).**
In the 4D force law `D U^μ/dλ = -2(u·U + σ' U⁵) U^μ + (2L/Ω²) u^μ + (p₅/Ω²) F^μ_ν U^ν - (A^μ/Ω²) ṗ₅`,
setting `u = 0` (any `y`-only scalar branch, `φ = const`) annihilates the entire 4D gradient-force
slot `(2L/Ω²) u^μ` and the conformal drag `-2(u·U) U^μ`, leaving strictly warp drag, running-charge
Lorentz force, and charge-running backforce — ZERO 4D fifth force from any `y`-profile. -/
theorem theorem_F3_guard_no_y_fifth_force
    (σ' U5 Uμ twoLval Ω p5 FdotU Aμ p5dot : ℝ) :
    -2 * (0 + σ' * U5) * Uμ + (twoLval / Ω ^ 2) * 0 + (p5 / Ω ^ 2) * FdotU -
        (Aμ / Ω ^ 2) * p5dot =
      -2 * σ' * U5 * Uμ + (p5 / Ω ^ 2) * FdotU - (Aμ / Ω ^ 2) * p5dot := by
  ring

/-- **Theorem F4 (Bulk-Ejection Theorem, `GU_G4_3_FORCE_LAW.md` §5 :150–157).**
At `W = 0` (instantaneously constant-`y` / horizontal geodesic) with `φ ≠ 0`:
(a) `dW/dλ = σ' e^(2(σ - γ)) |U|²_4`;
(b) `dW/dλ = 0 ↔ σ' = 0 ∨ |U|²_4 = 0` (no warped slice confines massive geodesics);
(c) under the stamped mostly-plus timelike reading (`|U|²_4 < 0`), `σ' · (dW/dλ) < 0` whenever
    `σ' ≠ 0` — i.e., bulk acceleration is strictly directed toward DECREASING `σ`. -/
theorem theorem_F4_bulk_ejection
    {φ σ γ σ' γ' U4sq uDotU : ℝ} (hφ : φ ≠ 0) :
    let Ω := weightOmega φ σ
    let B := weightB φ γ
    let dW0 := dW_dlam σ' γ' Ω B U4sq 0 uDotU
    dW0 = σ' * Real.exp (2 * (σ - γ)) * U4sq ∧
    (dW0 = 0 ↔ σ' = 0 ∨ U4sq = 0) ∧
    (σ' ≠ 0 → U4sq < 0 → σ' * dW0 < 0) := by
  dsimp only
  have hrat := (weight_ratio_phi_cancels (σ := σ) (γ := γ) hφ).1
  have hdW : dW_dlam σ' γ' (weightOmega φ σ) (weightB φ γ) U4sq 0 uDotU =
      σ' * Real.exp (2 * (σ - γ)) * U4sq := by
    unfold dW_dlam
    rw [hrat]
    ring
  have hexp_pos : 0 < Real.exp (2 * (σ - γ)) := Real.exp_pos _
  have hexp_ne : Real.exp (2 * (σ - γ)) ≠ 0 := ne_of_gt hexp_pos
  refine ⟨hdW, ?_, ?_⟩
  · rw [hdW, mul_eq_zero, mul_eq_zero]
    simp [hexp_ne]
  · intro hσ' htime
    rw [hdW]
    have hsq : 0 < σ' ^ 2 := sq_pos_of_ne_zero hσ'
    have hprod : 0 < σ' ^ 2 * Real.exp (2 * (σ - γ)) := mul_pos hsq hexp_pos
    have hneg : σ' ^ 2 * Real.exp (2 * (σ - γ)) * U4sq < 0 :=
      mul_neg_of_pos_of_neg hprod htime
    linarith

end WekkSut.GeodesicForceLaw
