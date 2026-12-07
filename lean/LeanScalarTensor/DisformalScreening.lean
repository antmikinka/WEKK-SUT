import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Topology.Algebra.Order.LiminfLimsup
import Mathlib.Tactic

/-!
# General Disformal Metrics, Sherman–Morrison Inverse & Horndeski Stability (`LeanScalarTensor`)

Standalone (`0 sorry`, `0` custom axioms, zero `WekkSut` imports) formalization of:
1. Exact 4×4 Lorentzian disformal metric `g_mat = A² η + B v ⊗ v`: closed-form determinant
   `det(g_mat) = -A⁶ (A² - 2 B X)`, Lorentzian causal signature condition `2 B X < A²`, and
   exact Sherman–Morrison inverse matrix identity `g_mat · g_mat⁻¹ = I₄`;
2. Universal disformal kinetic screening `α_eff²(ρ) = 1/(Z₀ + β_D ρ) → 0`;
3. Unitary-gauge Horndeski `(α_K, α_B, α_T)` no-ghost, luminal, and ISW-lock slip criteria.
-/

namespace LeanScalarTensor

open Filter Topology

/-- Diagonal sign entries of the 4D Minkowski metric `diag(-1, 1, 1, 1)`. -/
def etaSign (i : Fin 4) : ℝ :=
  if i = 0 then -1 else 1

/-- 4D Minkowski background metric `diag(-1, 1, 1, 1)` in Cartesian frame. -/
noncomputable def etaMat : Matrix (Fin 4) (Fin 4) ℝ :=
  fun i j => if i = j then etaSign i else 0

/-- Scalar canonical kinetic invariant `X = -(1/2) η^{μν} v_μ v_ν = (v₀² - v₁² - v₂² - v₃²)/2`. -/
noncomputable def kineticX (v : Fin 4 → ℝ) : ℝ :=
  (v 0 ^ 2 - v 1 ^ 2 - v 2 ^ 2 - v 3 ^ 2) / 2

/-- Disformal matter metric `(g_mat)_{μν} = A² η_{μν} + B v_μ v_ν`. -/
noncomputable def disformalMatrix (A B : ℝ) (v : Fin 4 → ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  fun i j => A ^ 2 * etaMat i j + B * v i * v j

/-- Explicit Sherman–Morrison inverse `(g_mat⁻¹)^{μν} = A⁻² [η^{μν} - (B / (A² - 2 B X)) v^μ v^ν]`
where `v^μ = η^{μα} v_α`. -/
noncomputable def disformalInv (A B : ℝ) (v : Fin 4 → ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  let D := A ^ 2 - 2 * B * kineticX v
  fun i j =>
    (1 / A ^ 2) * (etaMat i j - (B / D) * ((etaSign i * v i) * (etaSign j * v j)))

private theorem det_fin_four_explicit (M : Matrix (Fin 4) (Fin 4) ℝ) :
    M.det =
      M 0 0 * (M 1 1 * M 2 2 * M 3 3 - M 1 1 * M 2 3 * M 3 2 - M 1 2 * M 2 1 * M 3 3 +
               M 1 2 * M 2 3 * M 3 1 + M 1 3 * M 2 1 * M 3 2 - M 1 3 * M 2 2 * M 3 1) -
      M 0 1 * (M 1 0 * M 2 2 * M 3 3 - M 1 0 * M 2 3 * M 3 2 - M 1 2 * M 2 0 * M 3 3 +
               M 1 2 * M 2 3 * M 3 0 + M 1 3 * M 2 0 * M 3 2 - M 1 3 * M 2 2 * M 3 0) +
      M 0 2 * (M 1 0 * M 2 1 * M 3 3 - M 1 0 * M 2 3 * M 3 1 - M 1 1 * M 2 0 * M 3 3 +
               M 1 1 * M 2 3 * M 3 0 + M 1 3 * M 2 0 * M 3 1 - M 1 3 * M 2 1 * M 3 0) -
      M 0 3 * (M 1 0 * M 2 1 * M 3 2 - M 1 0 * M 2 2 * M 3 1 - M 1 1 * M 2 0 * M 3 2 +
               M 1 1 * M 2 2 * M 3 0 + M 1 2 * M 2 0 * M 3 1 - M 1 2 * M 2 1 * M 3 0) := by
  rw [Matrix.det_succ_row_zero, Fin.sum_univ_four]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply]
  have hs0 : (0 : Fin 4).succAbove = ![1, 2, 3] := by decide
  have hs1 : (1 : Fin 4).succAbove = ![0, 2, 3] := by decide
  have hs2 : (2 : Fin 4).succAbove = ![0, 1, 3] := by decide
  have hs3 : (3 : Fin 4).succAbove = ![0, 1, 2] := by decide
  have hsc : (Fin.succ : Fin 3 → Fin 4) = ![1, 2, 3] := by decide
  have h3 : ((3 : Fin 4) : ℕ) = 3 := rfl
  rw [hs0, hs1, hs2, hs3, hsc]
  simp only [h3, Fin.isValue, Fin.val_zero, Fin.val_one, Fin.val_two, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.head_cons]
  norm_num
  ring

/-- **Theorem 5 (`LeanScalarTensor.disformal_metric_det_and_sherman_morrison_inverse`):**
1. Exact 4D determinant: `det(A² η + B v ⊗ v) = -A⁶ (A² - 2 B X)`;
2. Lorentzian signature (`det < 0`) holds for `A ≠ 0` iff the causal stability bound `2 B X < A²` holds;
3. Exact matrix inverse: for `A ≠ 0` and `A² - 2 B X ≠ 0`, `disformalMatrix * disformalInv = 1`. -/
theorem disformal_metric_det_and_sherman_morrison_inverse (A B : ℝ) (v : Fin 4 → ℝ) :
    (disformalMatrix A B v).det = -A ^ 6 * (A ^ 2 - 2 * B * kineticX v) ∧
    (A ≠ 0 → ((disformalMatrix A B v).det < 0 ↔ 2 * B * kineticX v < A ^ 2)) ∧
    (A ≠ 0 → A ^ 2 - 2 * B * kineticX v ≠ 0 →
      disformalMatrix A B v * disformalInv A B v = 1) := by
  have hdet : (disformalMatrix A B v).det = -A ^ 6 * (A ^ 2 - 2 * B * kineticX v) := by
    rw [det_fin_four_explicit]
    simp only [disformalMatrix, etaMat, etaSign, kineticX, Fin.isValue, Fin.reduceEq, ↓reduceIte]
    ring
  refine ⟨hdet, ?_, ?_⟩
  · intro hA
    rw [hdet]
    have hA6 : 0 < A ^ 6 := by positivity
    constructor
    · intro h; nlinarith
    · intro h; nlinarith
  · intro hA hD
    set D := A ^ 2 - 2 * B * kineticX v with hD_def
    have hsum_ee : ∀ i j : Fin 4,
        ∑ k : Fin 4, etaMat i k * etaMat k j = (1 : Matrix (Fin 4) (Fin 4) ℝ) i j := by
      intro i j; fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_four, etaMat, etaSign]
    have hsum_ev : ∀ i : Fin 4, ∑ k : Fin 4, etaMat i k * (etaSign k * v k) = v i := by
      intro i; fin_cases i <;> simp [Fin.sum_univ_four, etaMat, etaSign]
    have hsum_ve : ∀ j : Fin 4, ∑ k : Fin 4, v k * etaMat k j = etaSign j * v j := by
      intro j; fin_cases j <;> simp [Fin.sum_univ_four, etaMat, etaSign]
    have hsum_vv : ∑ k : Fin 4, v k * (etaSign k * v k) = -2 * kineticX v := by
      simp [Fin.sum_univ_four, etaSign, kineticX]; ring
    ext i j
    rw [Matrix.mul_apply]
    have hterm : ∀ k : Fin 4,
        disformalMatrix A B v i k * disformalInv A B v k j =
          ((etaMat i k * etaMat k j - (B / D) * (etaMat i k * (etaSign k * v k)) * (etaSign j * v j))
          + (B / A ^ 2) * v i * (v k * etaMat k j))
          - (B ^ 2 / (A ^ 2 * D)) * v i * (v k * (etaSign k * v k)) * (etaSign j * v j) := by
      intro k
      unfold disformalMatrix disformalInv
      rw [← hD_def]
      field_simp [hA, hD]
      ring
    have hterm_eq : (∑ k : Fin 4, disformalMatrix A B v i k * disformalInv A B v k j) =
        (∑ k : Fin 4, etaMat i k * etaMat k j)
        - (B / D) * (∑ k : Fin 4, etaMat i k * (etaSign k * v k)) * (etaSign j * v j)
        + (B / A ^ 2) * v i * (∑ k : Fin 4, v k * etaMat k j)
        - (B ^ 2 / (A ^ 2 * D)) * v i * (∑ k : Fin 4, v k * (etaSign k * v k)) * (etaSign j * v j) := by
      simp only [hterm, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
    rw [hterm_eq, hsum_ee i j, hsum_ev i, hsum_ve j, hsum_vv]
    have hcancel : (-(B / D) + B / A ^ 2 - B ^ 2 / (A ^ 2 * D) * (-2 * kineticX v)) = 0 := by
      field_simp [hA, hD]
      rw [hD_def]
      ring
    calc (1 : Matrix (Fin 4) (Fin 4) ℝ) i j
        - B / D * v i * (etaSign j * v j)
        + B / A ^ 2 * v i * (etaSign j * v j)
        - B ^ 2 / (A ^ 2 * D) * v i * (-2 * kineticX v) * (etaSign j * v j)
        = (1 : Matrix (Fin 4) (Fin 4) ℝ) i j +
          (-(B / D) + B / A ^ 2 - B ^ 2 / (A ^ 2 * D) * (-2 * kineticX v)) *
            (v i * (etaSign j * v j)) := by ring
      _ = (1 : Matrix (Fin 4) (Fin 4) ℝ) i j := by rw [hcancel]; ring

/-- General disformal effective scalar coupling squared `α_eff²(ρ) = 1 / (Z₀ + β_D ρ)`. -/
noncomputable def alphaEffDisformalGen (Z0 βD ρ : ℝ) : ℝ :=
  1 / (Z0 + βD * ρ)

/-- **Theorem 6 (`LeanScalarTensor.disformal_kinetic_renormalization_screening`):**
For any positive bare kinetic normalization `Z₀ > 0` and positive disformal density coefficient
`β_D > 0`, `α_eff²(ρ) = 1/(Z₀ + β_D ρ)` is strictly decreasing with `HasDerivAt` slope
`-β_D/(Z₀ + β_D ρ)² < 0` on all `ρ ≥ 0` and screens completely (`→ 0`) at high density `ρ → ∞`. -/
theorem disformal_kinetic_renormalization_screening (Z0 βD : ℝ) (hZ : 0 < Z0) (hβ : 0 < βD) :
    (∀ ρ : ℝ, 0 ≤ ρ →
      HasDerivAt (alphaEffDisformalGen Z0 βD) (-βD / (Z0 + βD * ρ) ^ 2) ρ ∧
      -βD / (Z0 + βD * ρ) ^ 2 < 0) ∧
    Tendsto (alphaEffDisformalGen Z0 βD) atTop (𝓝 0) := by
  constructor
  · intro ρ hρ
    have hden_pos : 0 < Z0 + βD * ρ := by nlinarith
    have hden_ne : Z0 + βD * ρ ≠ 0 := ne_of_gt hden_pos
    have hlin : HasDerivAt (fun r : ℝ => Z0 + βD * r) βD ρ := by
      simpa using ((hasDerivAt_id ρ).const_mul βD).const_add Z0
    have hinv := hlin.inv hden_ne
    have hfun : alphaEffDisformalGen Z0 βD = fun r : ℝ => (Z0 + βD * r)⁻¹ := by
      ext r; unfold alphaEffDisformalGen; rw [one_div]
    rw [hfun]
    exact ⟨hinv, div_neg_of_neg_of_pos (by linarith) (sq_pos_of_pos hden_pos)⟩
  · have hlin_top : Tendsto (fun r : ℝ => Z0 + βD * r) atTop atTop :=
      tendsto_atTop_add_const_left atTop Z0 (Tendsto.const_mul_atTop hβ tendsto_id)
    have hfun : alphaEffDisformalGen Z0 βD = fun r : ℝ => (Z0 + βD * r)⁻¹ := by
      ext r; unfold alphaEffDisformalGen; rw [one_div]
    rw [hfun]
    exact tendsto_inv_atTop_zero.comp hlin_top

/-- **Theorem 7 (`LeanScalarTensor.horndeski_unitary_stability_and_slip_lock`):**
In the Bellini–Sawicki linear Horndeski parameterization `(α_K, α_B, α_T, B_grad, γ_c)`:
1. Tensor propagation is luminal `c_T² = 1 + α_T = 1` iff `α_T = 0`;
2. Whenever `α_K > 0`, the unitary scalar no-ghost coefficient `D = α_K + (3/2) α_B² > 0` holds;
3. For `B_grad > 0`, the quasistatic gravitational slip `η` locks identically to unity (`η = 1`)
   whenever `γ_c = 0` or along the destructive-interference manifold `α_B + 2 γ_c = 0`. -/
theorem horndeski_unitary_stability_and_slip_lock (αK αB αT Bgrad γc : ℝ) :
    (1 + αT = 1 ↔ αT = 0) ∧
    (0 < αK → 0 < αK + (3 / 2 : ℝ) * αB ^ 2) ∧
    (0 < Bgrad → (γc = 0 ∨ αB + 2 * γc = 0) →
      (Bgrad + (1 / 2 : ℝ) * αB ^ 2 - 2 * γc ^ 2) /
        (Bgrad + (1 / 2 : ℝ) * (αB + 2 * γc) ^ 2) = 1) := by
  refine ⟨by constructor <;> intro h <;> linarith, fun hK => by positivity, ?_⟩
  intro hB hcond
  have hden_pos : 0 < Bgrad + (1 / 2 : ℝ) * (αB + 2 * γc) ^ 2 := by positivity
  have hden_ne : Bgrad + (1 / 2 : ℝ) * (αB + 2 * γc) ^ 2 ≠ 0 := ne_of_gt hden_pos
  rcases hcond with hγ | hlock
  · rw [hγ]; field_simp [hden_ne]
  · have hαB : αB = -2 * γc := by linarith
    rw [hlock, hαB]
    have hB_ne : Bgrad ≠ 0 := ne_of_gt hB
    field_simp [hB_ne]
    ring

end LeanScalarTensor
