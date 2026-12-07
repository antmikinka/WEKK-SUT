import Mathlib.Tactic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.MeasureTheory.Integral.IntervalIntegral
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Integrals
import WekkSut.DeepRelativityAndKK
import WekkSut.FrontierC0Obstructions

/-!
# WEKK-SUT Formal Verification — Module 29: Peano, Poincaré `AdS₄` & Curved-ODE Remainder `C⁰` Obstructions

Extends Module 22 ([`FrontierC0Obstructions.lean`](FrontierC0Obstructions.lean)) from `396` to
**`408` kernel-audited declarations** (`0 sorry`, `0` custom axioms, `0` warnings) across 12 theorems
resolving Bug 1 (`t^(-2k)` warp restoration in Poincaré `AdS₄`), Poincaré `AdS₄` escape refinements,
Lorentzian SVD + Witt `σ₂ = O(1)` / `σ₃ = Θ(1)` caps (unfolded 1D Peano filaments vs. 3D folded sheets),
and subleading curved-ODE remainder stability:

1. `ads4_corrected_t2k_cross_term_blowup_all_k_pos`: Exact `t^(-2k)` Poincaré `AdS₄` cross-term
   identity `+(C'² L² k / W₀) t^(-k-1) ∂_a τ̃`, blow-up for ALL `k > 0`, and `k = 0` turn-off.
2. `ads4_constant_tau_tilde_rank2_collapse_and_det_zero`: Constant shift `∂_a τ̃ = 0` annihilates
   `(τ, w)` metric contributions, collapsing `rank(g̃_{ab}) ≤ 2` (`4×4` and `5×5` `det = 0`).
3. `ads4_time_dependent_shift_and_log_z_rank1_cancellation`: Time-dependent `τ = w + f(t, Z)`
   `O(t)` closure at `O(t^(k+1))` rate, plus exact `(τ, w)` vs. `z_∥` cancellation down to `rank ≤ 1`
   on the logarithmic transverse branch `z_t = C₀ ln t + z₀(Z)`.
4. `ads4_conformal_absorption_commutator_and_horizon_cancellation`: Exact conformal-absorption
   commutator `∂_a ũ - ∂_t W̃ = (k/t + w'/w) W̃ - (w_a/w) ũ` via `HasDerivAt`, plus exact horizon
   warp-damping cancellation `k/t + w'/w = 0` for `w(t) = t^(-k) W₀`.
5. `ads4_conformal_boundary_velocity_blowup_obstruction`: Along conformal boundary `w(t) = c_w t^σ`
   (`σ > 0`), `ũ^w = σ t^(-k-1)` forces `|ũ^τ|² ≥ σ² t^(-2(k+1)) - |1 - g̃₅₅|/(C'² L²)` and
   `intervalIntegral` leaves `O(t^(-k))` rather than `O(t)`.
6. `ads4_poincare_horizon_double_null_g55_blowup`: Exact Poincaré horizon double-null identity
   (`u_null = t^(k+1) U`, `v_null = 2 t^(-k)`) yielding `+2k(k+1) C'² L² t^(-1) U / (1 - ½ t^(2k+1) U)²`.
7. `lorentzian_svd_metric_entry_and_witt_sigma2_cap`: Bilinear metric bounds `|g(uᵢ, uⱼ)| ≤ C_S/(σᵢ σⱼ)`
   and algebraic Witt/Sylvester nondegeneracy cap `σ₂ ≤ √(2 C_S / c_g) = O(1)` on diagonalized
   Lorentzian bases.
8. `lorentzian_svd_sandwich_sigma3_lower_bound`: SVD sandwich `σ₃ ≥ Δ₀ / (B C₂)` and row-1 bound
   `σ₁ σ₄ ≤ 2 C_S / c_g` forcing `σ₂, σ₃ = Θ(1)`.
9. `unfolded_1d_peano_sigma2_zero_rank2_collapse`: Symmetric `4×4` matrices with bottom-right `3×3`
   block `O(ε²)` collapse at `ε = 0` to `rank ≤ 2` (`4×4` and `5×5` `det = 0`).
10. `folded_3d_sheet_svd_sigma23_unit_sharpness_witness`: Explicit null-rotated `3D` folded sheet
    `Ŵ(t) = diag(t^(-(4k+1)), 1, 1, t^(4k+1))` keeping `σ₂ = σ₃ = 1`, `det Ŵ = -1`, `det S = -1`,
    while the adjugate cofactor blows up as `t^(-(4k+1))`.
11. `subleading_curved_ode_remainder_det_and_volume_stability`: Curved-ODE remainder `(1 + r(u))`
    (`|r| ≤ 1/2`) preserves `|det Ŵ_eff| ≥ (1/2)² Δ₀` and `O(t^(4k))` / finite-volume bounds up to
    explicit constants `(2/3)⁴` and `(3/2)⁴`.
12. `module29_peano_ads4_remainder_stability_master_bridge`: Master summary combining the Theorem 16/17
    `t^(-2k)` fix with Theorems 1–11 (`396 + 12 = 408` lock).
-/

namespace WekkSut.PeanoAdS4CausalObstructions

open MeasureTheory Set Filter Matrix
open scoped BigOperators Interval
open WekkSut.DeepRelativity
open WekkSut.FrontierC0Obstructions

/-! ## Local Helper Lemmas -/

private lemma det4_zero_of_rank2_sum (c₀ : ℝ) (dz₁ dz₂ : Fin 4 → ℝ) :
    (Matrix.of fun a b : Fin 4 => c₀ * (dz₁ a * dz₁ b + dz₂ a * dz₂ b)).det = 0 := by
  rw [Matrix.det_succ_row _ 0, Fin.sum_univ_four]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply, Matrix.of_apply]
  ring

private lemma finrank_range_le_two_of_two_vecs (c₀ : ℝ) (dz₁ dz₂ : Fin 4 → ℝ) :
    let M : Matrix (Fin 4) (Fin 4) ℝ := fun a b => c₀ * (dz₁ a * dz₁ b + dz₂ a * dz₂ b)
    Module.finrank ℝ (LinearMap.range M.mulVecLin) ≤ 2 := by
  intro M
  have hle : LinearMap.range M.mulVecLin ≤ Submodule.span ℝ ({dz₁, dz₂} : Set (Fin 4 → ℝ)) := by
    rintro _ ⟨x, rfl⟩
    have hvec : M.mulVecLin x =
        (c₀ * (∑ b : Fin 4, dz₁ b * x b)) • dz₁ +
        (c₀ * (∑ b : Fin 4, dz₂ b * x b)) • dz₂ := by
      ext a
      simp only [Matrix.mulVecLin_apply, Matrix.mulVec, Matrix.dotProduct, M,
        Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      calc ∑ b : Fin 4, c₀ * (dz₁ a * dz₁ b + dz₂ a * dz₂ b) * x b
          = ∑ b : Fin 4, (c₀ * dz₁ a * (dz₁ b * x b) + c₀ * dz₂ a * (dz₂ b * x b)) := by
            refine Finset.sum_congr rfl fun b _ => ?_; ring
        _ = (∑ b : Fin 4, c₀ * dz₁ a * (dz₁ b * x b)) +
            (∑ b : Fin 4, c₀ * dz₂ a * (dz₂ b * x b)) := Finset.sum_add_distrib
        _ = (c₀ * dz₁ a) * (∑ b : Fin 4, dz₁ b * x b) +
            (c₀ * dz₂ a) * (∑ b : Fin 4, dz₂ b * x b) := by
            rw [← Finset.mul_sum, ← Finset.mul_sum]
        _ = c₀ * (∑ b : Fin 4, dz₁ b * x b) * dz₁ a +
            c₀ * (∑ b : Fin 4, dz₂ b * x b) * dz₂ a := by ring
    rw [hvec]
    exact Submodule.add_mem _
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
  have hfin1 := Submodule.finrank_mono hle
  have hfin2 : Module.finrank ℝ (Submodule.span ℝ ({dz₁, dz₂} : Set (Fin 4 → ℝ))) ≤
      ({dz₁, dz₂} : Set (Fin 4 → ℝ)).toFinset.card := by
    simpa [Set.coe_toFinset] using
      (finrank_span_le_card (R := ℝ) (s := ({dz₁, dz₂} : Set (Fin 4 → ℝ))))
  have hcard : ({dz₁, dz₂} : Set (Fin 4 → ℝ)).toFinset.card ≤ 2 := by
    simpa using Finset.card_le_two (a := dz₁) (b := dz₂)
  exact hfin1.trans (hfin2.trans hcard)

private lemma exists_two_indep_ker_of_finrank_le_two (M : Matrix (Fin 4) (Fin 4) ℝ)
    (hrk : Module.finrank ℝ (LinearMap.range M.mulVecLin) ≤ 2) :
    ∃ x y : Fin 4 → ℝ,
      (∀ α β : ℝ, (∀ i, α * x i + β * y i = 0) → α = 0 ∧ β = 0) ∧
      M.mulVec x = 0 ∧ M.mulVec y = 0 := by
  have hrn := LinearMap.finrank_range_add_finrank_ker M.mulVecLin
  have hdom : Module.finrank ℝ (Fin 4 → ℝ) = 4 := by simp
  rw [hdom] at hrn
  have hker : 2 ≤ Module.finrank ℝ (LinearMap.ker M.mulVecLin) := by omega
  have hex : ∃ v₁ ∈ LinearMap.ker M.mulVecLin, v₁ ≠ 0 := by
    by_contra hnone
    push_neg at hnone
    have hbot : LinearMap.ker M.mulVecLin = ⊥ := by
      rw [eq_bot_iff]
      intro v hv
      exact hnone v hv
    rw [hbot, finrank_bot] at hker
    omega
  obtain ⟨x, hxker, hx0⟩ := hex
  have hex2 : ∃ y ∈ LinearMap.ker M.mulVecLin, y ∉ Submodule.span ℝ ({x} : Set (Fin 4 → ℝ)) := by
    by_contra hsub
    push_neg at hsub
    have hle : LinearMap.ker M.mulVecLin ≤ Submodule.span ℝ ({x} : Set (Fin 4 → ℝ)) := hsub
    have hle_fin := Submodule.finrank_mono hle
    have hspan : Module.finrank ℝ (Submodule.span ℝ ({x} : Set (Fin 4 → ℝ))) ≤ 1 := by
      simpa using (finrank_span_singleton hx0).le
    omega
  obtain ⟨y, hyker, hynot⟩ := hex2
  refine ⟨x, y, ?_, ?_, ?_⟩
  · intro α β hcomb
    by_cases hβ : β = 0
    · subst hβ
      have hxcomb : α • x = 0 := by
        ext i; have hi := hcomb i; simp only [Pi.smul_apply, smul_eq_mul, Pi.zero_apply]
        linarith
      rcases smul_eq_zero.mp hxcomb with hα | hxzero
      · exact ⟨hα, rfl⟩
      · exact absurd hxzero hx0
    · exfalso
      apply hynot
      have hy_eq : y = (-α / β) • x := by
        ext i
        have hi := hcomb i
        simp only [Pi.smul_apply, smul_eq_mul]
        field_simp [hβ]
        linarith
      rw [hy_eq]
      exact Submodule.smul_mem _ _ (Submodule.subset_span (Set.mem_singleton x))
  · simpa [LinearMap.mem_ker, Matrix.mulVecLin_apply] using hxker
  · simpa [LinearMap.mem_ker, Matrix.mulVecLin_apply] using hyker

private lemma rpow_pos_of_le_one_neg_monotone {t a b : ℝ} (ht0 : 0 < t) (ht1 : t ≤ 1)
    (hab : a ≤ b) : t ^ b ≤ t ^ a :=
  Real.rpow_le_rpow_of_exponent_ge ht0 ht1 hab

/-! ## Part I: Corrected Poincaré `AdS₄` Cross-Term Blow-Up, Collapse & Conformal Absorption -/

/-- **Theorem 1: Corrected `t^(-2k)` Poincaré `AdS₄` Cross-Term Blow-Up for ALL `k > 0`.**
Restores the omitted `t^(-2k)` conformal warp factor in `ds_hat² = C'² t^(-2k) (L²/w²) η_{μν} dx^μ dx^ν + dt²`:
for `w(t) = t^(-k) W₀(Z)` (`W₀ ≠ 0`) and `τ = w + τ̃(Z)`:
1. `g̃₅₅ = 1` and `g̃_{a5} = +(C'² L² k / W₀) t^(-k-1) ∂_a τ̃(Z)` (`= Θ(t^(-(1+k)))`);
2. On `0 < t ≤ 1` for EVERY `k > 0`, `t^(-1) ≤ t^(-k-1)` and `|g̃_{a5}| → ∞` as `t → 0⁺` whenever `C', L, ∂_a τ̃ ≠ 0`;
3. At `k = 0`, `g̃_{a5} = 0` identically. -/
theorem ads4_corrected_t2k_cross_term_blowup_all_k_pos
    (C' L W0 dW0 dτ0 k : ℝ) (hW0 : W0 ≠ 0) :
    (∀ t : ℝ, 0 < t →
      let w : ℝ → ℝ := fun s => s ^ (-k) * W0
      let wt := -k * t ^ (-k - 1) * W0
      let wz := t ^ (-k) * dW0
      let τz := t ^ (-k) * dW0 + dτ0
      HasDerivAt w wt t ∧
      (1 + C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (w t) ^ 2) * (-(wt ^ 2) + wt ^ 2) = 1) ∧
      (C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (w t) ^ 2) * (-τz * wt + wz * wt) =
        C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0)) ∧
    (0 < k → ∀ t ∈ Set.Ioc (0 : ℝ) 1,
      t ^ (-1 : ℝ) ≤ t ^ (-k - 1) ∧
      |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * t ^ (-1 : ℝ) ≤
        |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0|) ∧
    (0 < k → C' ≠ 0 → L ≠ 0 → dτ0 ≠ 0 →
      Filter.Tendsto (fun t : ℝ => |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0|)
        (nhdsWithin 0 (Set.Ioi 0)) Filter.atTop) ∧
    (k = 0 → ∀ t : ℝ, C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0 = 0) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro t ht
    dsimp only
    have hwd : HasDerivAt (fun s => s ^ (-k) * W0) (-k * t ^ (-k - 1) * W0) t := by
      have hp := ((hasDerivAt_id' t).rpow_const (p := -k) (Or.inl ht.ne')).mul_const W0
      convert hp using 1; ring
    have hwt_cross : C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
        (-(t ^ (-k) * dW0 + dτ0) * (-k * t ^ (-k - 1) * W0) +
          t ^ (-k) * dW0 * (-k * t ^ (-k - 1) * W0)) =
        C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0 := by
      have htk_ne : t ^ (-k) ≠ 0 := (Real.rpow_pos_of_pos ht (-k)).ne'
      have hpow_sq : t ^ (-2 * k) = (t ^ (-k)) ^ 2 := by
        rw [← Real.rpow_natCast (t ^ (-k)) 2, ← Real.rpow_mul ht.le]
        congr 1; ring
      rw [hpow_sq]
      field_simp [hW0, htk_ne]
      ring
    exact ⟨hwd, by ring, hwt_cross⟩
  · intro hk t ht
    have hrpow : t ^ (-1 : ℝ) ≤ t ^ (-k - 1) :=
      rpow_pos_of_le_one_neg_monotone ht.1 ht.2 (by linarith)
    have hmul := mul_le_mul_of_nonneg_left hrpow (abs_nonneg (C' ^ 2 * L ^ 2 * k / W0 * dτ0))
    have htp : 0 ≤ t ^ (-k - 1) := (Real.rpow_pos_of_pos ht.1 (-k - 1)).le
    have habs : |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * t ^ (-k - 1) =
        |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0| := by
      calc |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * t ^ (-k - 1)
          = |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * |t ^ (-k - 1)| := by rw [abs_of_nonneg htp]
        _ = |(C' ^ 2 * L ^ 2 * k / W0 * dτ0) * t ^ (-k - 1)| := (abs_mul _ _).symm
        _ = |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0| := by congr 1; ring
    exact ⟨hrpow, by linarith⟩
  · intro hk hC' hL hdτ
    set c : ℝ := |C' ^ 2 * L ^ 2 * k / W0 * dτ0|
    have hc_pos : 0 < c := by
      dsimp only [c]
      rw [abs_pos]
      exact mul_ne_zero (div_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hC')
        (pow_ne_zero 2 hL)) hk.ne') hW0) hdτ
    rw [Filter.tendsto_atTop]
    intro B
    let δ : ℝ := min 1 (c / max B 1)
    have hB1 : 0 < max B 1 := lt_of_lt_of_le zero_lt_one (le_max_right B 1)
    have hδ : 0 < δ := lt_min zero_lt_one (div_pos hc_pos hB1)
    rw [eventually_nhdsWithin_iff]
    filter_upwards [Iio_mem_nhds hδ] with t ht_lt ht_pos
    have ht1 : t ≤ 1 := (ht_lt.trans_le (min_le_left _ _)).le
    have htc : t < c / max B 1 := ht_lt.trans_le (min_le_right _ _)
    have hinv : max B 1 < c * t⁻¹ := by
      have h1 : t * max B 1 < c := (lt_div_iff₀ hB1).mp htc
      rw [lt_mul_inv_iff₀ ht_pos]
      linarith
    have hrpow_inv : t ^ (-1 : ℝ) = t⁻¹ := Real.rpow_neg_one t
    have hle_big : c * t ^ (-1 : ℝ) ≤ |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0| := by
      have hr : t ^ (-1 : ℝ) ≤ t ^ (-k - 1) :=
        rpow_pos_of_le_one_neg_monotone ht_pos ht1 (by linarith)
      have hm := mul_le_mul_of_nonneg_left hr hc_pos.le
      have htp : 0 ≤ t ^ (-k - 1) := (Real.rpow_pos_of_pos ht_pos (-k - 1)).le
      have habs : c * t ^ (-k - 1) = |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0| := by
        dsimp only [c]
        calc |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * t ^ (-k - 1)
            = |C' ^ 2 * L ^ 2 * k / W0 * dτ0| * |t ^ (-k - 1)| := by rw [abs_of_nonneg htp]
          _ = |(C' ^ 2 * L ^ 2 * k / W0 * dτ0) * t ^ (-k - 1)| := (abs_mul _ _).symm
          _ = |C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0| := by congr 1; ring
      linarith
    have hB_le : B ≤ max B 1 := le_max_left B 1
    rw [hrpow_inv] at hle_big
    linarith
  · intro hk0 t
    rw [hk0]; ring

/-- **Theorem 2: Constant `τ̃` (`∂_a τ̃ = 0`) Rank-≤ 2 Collapse & Identical `4×4`/`5×5` `det = 0`.**
When `∂_a τ̃ = 0`, `∂_a τ = ∂_a w`, so `-(∂_a τ)(∂_b τ) + (∂_a w)(∂_b w) = 0` identically,
reducing the tangential block `g̃_{ab}` to the 2D transverse sum `c₀ (z¹_a z¹_b + z²_a z²_b)`,
forcing `det g̃_{ab} = 0`, `rank(g̃_{ab}) ≤ 2`, and `det g̃ = 0` in `5D`. -/
theorem ads4_constant_tau_tilde_rank2_collapse_and_det_zero
    (c₀ : ℝ) (dw dτ_tilde dz₁ dz₂ : Fin 4 → ℝ) (hconst : ∀ a, dτ_tilde a = 0) :
    let dτ : Fin 4 → ℝ := fun a => dw a + dτ_tilde a
    let g_ab : Matrix (Fin 4) (Fin 4) ℝ :=
      fun a b => c₀ * (-(dτ a * dτ b) + dw a * dw b + dz₁ a * dz₁ b + dz₂ a * dz₂ b)
    (∀ a b : Fin 4, -(dτ a * dτ b) + dw a * dw b = 0) ∧
    (∀ a b : Fin 4, g_ab a b = c₀ * (dz₁ a * dz₁ b + dz₂ a * dz₂ b)) ∧
    g_ab.det = 0 ∧
    Module.finrank ℝ (LinearMap.range g_ab.mulVecLin) ≤ 2 ∧
    (∀ (L : Fin 4 → ℝ) (d : ℝ),
      let G : Matrix (Fin 5) (Fin 5) ℝ := fun i j =>
        if hi : i.val < 4 then
          if hj : j.val < 4 then g_ab ⟨i.val, hi⟩ ⟨j.val, hj⟩ else L ⟨i.val, hi⟩
        else
          if hj : j.val < 4 then L ⟨j.val, hj⟩ else d
      G.det = 0) := by
  intro dτ g_ab
  have htw : ∀ a b : Fin 4, -(dτ a * dτ b) + dw a * dw b = 0 := by
    intro a b
    simp only [dτ, hconst a, hconst b, add_zero]
    ring
  have hgab_eq : g_ab = fun a b => c₀ * (dz₁ a * dz₁ b + dz₂ a * dz₂ b) := by
    ext a b
    simp only [g_ab, dτ, hconst a, hconst b, add_zero]
    ring
  have hdet4 : g_ab.det = 0 := by
    rw [hgab_eq]
    exact det4_zero_of_rank2_sum c₀ dz₁ dz₂
  have hrk : Module.finrank ℝ (LinearMap.range g_ab.mulVecLin) ≤ 2 := by
    rw [hgab_eq]
    exact finrank_range_le_two_of_two_vecs c₀ dz₁ dz₂
  refine ⟨htw, fun a b => by rw [hgab_eq], hdet4, hrk, ?_⟩
  intro L d
  obtain ⟨x, y, hlin, hx, hy⟩ := exists_two_indep_ker_of_finrank_le_two g_ab hrk
  exact rw1ppr5_rank_le2_block_det_zero g_ab L d x y hx hy hlin

private lemma log_z_branch_helper
    {C' L W0 C0_1 C0_2 k t : ℝ} {dW0 dz0_1 dz0_2 : Fin 4 → ℝ}
    (hW0 : W0 ≠ 0) (hk : k ≠ 0) (ht : 0 < t) (hC0_ne : C0_1 ^ 2 + C0_2 ^ 2 ≠ 0)
    (hpar : ∀ a, C0_1 * dz0_1 a + C0_2 * dz0_2 a = -((C0_1 ^ 2 + C0_2 ^ 2) / (k * W0)) * dW0 a) :
    let C0_sq := C0_1 ^ 2 + C0_2 ^ 2
    let df_t := -(C0_sq / (2 * k * W0)) * t ^ (k - 1)
    let df_a : Fin 4 → ℝ := fun a => (C0_sq / (2 * k ^ 2 * W0 ^ 2)) * dW0 a * t ^ k
    let dz_t1 := C0_1 * t ^ (-1 : ℝ)
    let dz_t2 := C0_2 * t ^ (-1 : ℝ)
    let dτ_a : Fin 4 → ℝ := fun a => t ^ (-k) * dW0 a + df_a a
    let dw_a : Fin 4 → ℝ := fun a => t ^ (-k) * dW0 a
    let z_perp : Fin 4 → ℝ := fun a => -C0_2 * dz0_1 a + C0_1 * dz0_2 a
    let g_0 : Matrix (Fin 4) (Fin 4) ℝ := fun a b =>
      (C' ^ 2 * L ^ 2 / W0 ^ 2) *
        (-(C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b + dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b)
    (2 * k * W0 * t ^ (-k - 1) * df_t + dz_t1 ^ 2 + dz_t2 ^ 2 = 0) ∧
    (∀ a, -(dw_a a * df_t) + k * W0 * t ^ (-k - 1) * df_a a +
      (dz0_1 a * dz_t1 + dz0_2 a * dz_t2) = 0) ∧
    (∀ a b, C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
        (-(dτ_a a * dτ_a b) + dw_a a * dw_a b) =
      -(C' ^ 2 * L ^ 2 * C0_sq / (k ^ 2 * W0 ^ 4)) * dW0 a * dW0 b -
        (C' ^ 2 * L ^ 2 / W0 ^ 2) * df_a a * df_a b) ∧
    (∀ a b, g_0 a b = (C' ^ 2 * L ^ 2 / (W0 ^ 2 * C0_sq)) * z_perp a * z_perp b) ∧
    (∀ a b c d, g_0 a b * g_0 c d = g_0 a d * g_0 c b) ∧
    g_0.det = 0 := by
  dsimp only
  set C0_sq : ℝ := C0_1 ^ 2 + C0_2 ^ 2
  have htk_ne : t ^ (-k) ≠ 0 := (Real.rpow_pos_of_pos ht (-k)).ne'
  have hpow_sq : t ^ (-2 * k) = (t ^ (-k)) ^ 2 := by
    rw [← Real.rpow_natCast (t ^ (-k)) 2, ← Real.rpow_mul ht.le]
    congr 1; ring
  have hpow_m2 : t ^ (-k - 1) * t ^ (k - 1) = (t ^ (-1 : ℝ)) ^ 2 := by
    rw [← Real.rpow_add ht, ← Real.rpow_natCast (t ^ (-1 : ℝ)) 2, ← Real.rpow_mul ht.le]
    congr 1; ring
  have hpow_m1 : t ^ (-k) * t ^ (k - 1) = t ^ (-1 : ℝ) := by
    rw [← Real.rpow_add ht]; congr 1; ring
  have hpow_m1b : t ^ (-k - 1) * t ^ k = t ^ (-1 : ℝ) := by
    rw [← Real.rpow_add ht]; congr 1; ring
  have hpow_0 : t ^ (-k) * t ^ k = 1 := by
    rw [← Real.rpow_add ht, neg_add_cancel, Real.rpow_zero]
  have hg0_eq : ∀ a b : Fin 4,
      (C' ^ 2 * L ^ 2 / W0 ^ 2) *
        (-(C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b + dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b) =
      (C' ^ 2 * L ^ 2 / (W0 ^ 2 * C0_sq)) * (-C0_2 * dz0_1 a + C0_1 * dz0_2 a) *
        (-C0_2 * dz0_1 b + C0_1 * dz0_2 b) := by
    intro a b
    have hlag : C0_sq * (dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b) =
        (C0_1 * dz0_1 a + C0_2 * dz0_2 a) * (C0_1 * dz0_1 b + C0_2 * dz0_2 b) +
        (-C0_2 * dz0_1 a + C0_1 * dz0_2 a) * (-C0_2 * dz0_1 b + C0_1 * dz0_2 b) := by
      dsimp only [C0_sq]; ring
    have hpar_prod :
        (C0_1 * dz0_1 a + C0_2 * dz0_2 a) * (C0_1 * dz0_1 b + C0_2 * dz0_2 b) =
        (C0_sq ^ 2 / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b := by
      rw [hpar a, hpar b]
      dsimp only [C0_sq]
      field_simp [hk, hW0]
      ring
    have hdiv_sum : dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b =
        (C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b +
        (-C0_2 * dz0_1 a + C0_1 * dz0_2 a) * (-C0_2 * dz0_1 b + C0_1 * dz0_2 b) / C0_sq := by
      have hmul : C0_sq * (dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b) =
          C0_sq * ((C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b +
            (-C0_2 * dz0_1 a + C0_1 * dz0_2 a) * (-C0_2 * dz0_1 b + C0_1 * dz0_2 b) / C0_sq) := by
        rw [hlag, hpar_prod]
        field_simp [hC0_ne, hk, hW0]
        ring
      exact mul_left_cancel₀ hC0_ne hmul
    rw [add_assoc _ (dz0_1 a * dz0_1 b), hdiv_sum]
    field_simp [hW0, hC0_ne, hk]
    ring
  refine ⟨?_, ?_, ?_, hg0_eq, ?_, ?_⟩
  · have hcoeff1 : 2 * k * W0 * (-(C0_sq / (2 * k * W0))) = -C0_sq := by
      field_simp [hk, hW0]; ring
    have hsplit : 2 * k * W0 * t ^ (-k - 1) * (-(C0_sq / (2 * k * W0)) * t ^ (k - 1)) +
        (C0_1 * t ^ (-1 : ℝ)) ^ 2 + (C0_2 * t ^ (-1 : ℝ)) ^ 2 =
        (2 * k * W0 * (-(C0_sq / (2 * k * W0)))) * (t ^ (-k - 1) * t ^ (k - 1)) +
        C0_sq * (t ^ (-1 : ℝ)) ^ 2 := by
      dsimp only [C0_sq]; ring
    rw [hsplit, hcoeff1, hpow_m2]; ring
  · intro a
    have hcoeff2 : k * W0 * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a) =
        (C0_sq / (2 * k * W0)) * dW0 a := by
      field_simp [hk, hW0]; ring
    have hsplit : -(t ^ (-k) * dW0 a * (-(C0_sq / (2 * k * W0)) * t ^ (k - 1))) +
        k * W0 * t ^ (-k - 1) * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) +
        (dz0_1 a * (C0_1 * t ^ (-1 : ℝ)) + dz0_2 a * (C0_2 * t ^ (-1 : ℝ))) =
        (C0_sq / (2 * k * W0)) * dW0 a * (t ^ (-k) * t ^ (k - 1)) +
        (k * W0 * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a)) * (t ^ (-k - 1) * t ^ k) +
        (C0_1 * dz0_1 a + C0_2 * dz0_2 a) * t ^ (-1 : ℝ) := by ring
    rw [hsplit, hcoeff2, hpow_m1, hpow_m1b, hpar a]
    dsimp only [C0_sq]
    ring
  · intro a b
    have hcross : t ^ (-k) * dW0 a * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k) +
        t ^ (-k) * dW0 b * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) =
        (C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b := by
      calc t ^ (-k) * dW0 a * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k) +
            t ^ (-k) * dW0 b * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k)
          = (C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b * (t ^ (-k) * t ^ k) := by ring
        _ = (C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b := by rw [hpow_0, mul_one]
    have hcancel : t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) = L ^ 2 / W0 ^ 2 := by
      rw [hpow_sq]; field_simp [hW0, htk_ne]; ring
    have hfactor : C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
        (-((t ^ (-k) * dW0 a + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) *
            (t ^ (-k) * dW0 b + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k)) +
          t ^ (-k) * dW0 a * (t ^ (-k) * dW0 b)) =
        -(C' ^ 2 * L ^ 2 / W0 ^ 2) *
          (t ^ (-k) * dW0 a * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k) +
            t ^ (-k) * dW0 b * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) +
            (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) *
              (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k)) := by
      calc C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
            (-((t ^ (-k) * dW0 a + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) *
                (t ^ (-k) * dW0 b + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k)) +
              t ^ (-k) * dW0 a * (t ^ (-k) * dW0 b))
          = C' ^ 2 * (t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2)) *
              (-((t ^ (-k) * dW0 a + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) *
                  (t ^ (-k) * dW0 b + C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k)) +
                t ^ (-k) * dW0 a * (t ^ (-k) * dW0 b)) := by ring
        _ = -(C' ^ 2 * L ^ 2 / W0 ^ 2) *
              (t ^ (-k) * dW0 a * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k) +
                t ^ (-k) * dW0 b * (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) +
                (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 a * t ^ k) *
                  (C0_sq / (2 * k ^ 2 * W0 ^ 2) * dW0 b * t ^ k)) := by
            rw [hcancel]; ring
    rw [hfactor, hcross]
    ring
  · intro a b c d
    rw [hg0_eq a b, hg0_eq c d, hg0_eq a d, hg0_eq c b]
    ring
  · have hg0_mat : (Matrix.of fun a b : Fin 4 => (C' ^ 2 * L ^ 2 / W0 ^ 2) *
        (-(C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b + dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b)) =
        (Matrix.of fun a b : Fin 4 => (C' ^ 2 * L ^ 2 / (W0 ^ 2 * C0_sq)) *
          ((-C0_2 * dz0_1 a + C0_1 * dz0_2 a) * (-C0_2 * dz0_1 b + C0_1 * dz0_2 b) + (0 : ℝ) * 0)) := by
      ext a b
      simp only [Matrix.of_apply]
      rw [hg0_eq a b]
      ring
    have hdet := det4_zero_of_rank2_sum (C' ^ 2 * L ^ 2 / (W0 ^ 2 * C0_sq))
      (fun a => -C0_2 * dz0_1 a + C0_1 * dz0_2 a) 0
    convert hdet using 2

/-- **Theorem 3: Time-Dependent `τ = w + f(t, Z)` `O(t)` Closure & Logarithmic `z_t = C₀ ln t + z₀` Rank-≤ 1 Cancellation.**
1. For `w = t^(-k) W₀`, `τ = w + f(t, Z)`: whenever `|∂_a f| ≤ C_f t^(k+1)`, the `(τ, w)` tangential
   metric contribution satisfies `|g̃_{ab}^{(τ,w)}| ≤ (C'² L² / W₀²)(2 C_W C_f + C_f²) t = O(t) → 0`,
   while `∂_t f = t^(k+1) df_t`, `∂_a f = t^(k+1) df_a` makes the `t^(-k-1)` poles in `g̃₅₅`, `g̃_{a5}` `O(1)`.
2. On the logarithmic transverse branch `z_t = C₀ ln t + z₀(Z)` (`∂_t f = -|C₀|²/(2 k W₀) t^(k-1)`,
   `∂_a f = +|C₀|²/(2 k² W₀²) ∂_a W₀ t^k`):
   - `2 k W₀ t^(-k-1) ∂_t f + |∂_t z|² = 0` cancels the `O(t⁻²)` pole in `g̃₅₅`;
   - `C₀ · ∂_a z₀ = -(|C₀|²/(k W₀)) ∂_a W₀` cancels the `t⁻¹` pole in `g̃_{a5}`;
   - The `(τ, w)` tangential contribution equals `-(C'² L² |C₀|² / (k² W₀⁴)) ∂_a W₀ ∂_b W₀ + O(t^(2k))`,
     cancelling `+(∂_a z_∥)(∂_b z_∥)` **identically** to leave a rank-≤ 1 residual `(∂_a z_⊥)(∂_b z_⊥)` with `det = 0`. -/
theorem ads4_time_dependent_shift_and_log_z_rank1_cancellation :
    (∀ {C' L W0 C_W C_f k t : ℝ} {dW0 df_a df_t : Fin 4 → ℝ} {dft0 : ℝ},
      W0 ≠ 0 → 0 < t → t ≤ 1 → 0 < k → 0 ≤ C_W → 0 ≤ C_f →
      (∀ a, |dW0 a| ≤ C_W) → (∀ a, |df_a a| ≤ C_f * t ^ (k + 1)) →
      (∀ a b,
        let dτ_a := t ^ (-k) * dW0 a + df_a a
        let dτ_b := t ^ (-k) * dW0 b + df_a b
        let dw_a := t ^ (-k) * dW0 a
        let dw_b := t ^ (-k) * dW0 b
        |C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
            (-(dτ_a * dτ_b) + dw_a * dw_b)| ≤
          (C' ^ 2 * L ^ 2 / W0 ^ 2) * (2 * C_W * C_f + C_f ^ 2) * t) ∧
      (let df_t_scaled := t ^ (k + 1) * dft0
       2 * k * W0 * t ^ (-k - 1) * df_t_scaled = 2 * k * W0 * dft0 ∧
       ∀ a, k * W0 * t ^ (-k - 1) * (t ^ (k + 1) * df_t a) = k * W0 * df_t a ∧
            t ^ (-k) * dW0 a * df_t_scaled = (dW0 a * dft0) * t)) ∧
    (∀ {C' L W0 C0_1 C0_2 k t : ℝ} {dW0 dz0_1 dz0_2 : Fin 4 → ℝ},
      W0 ≠ 0 → k ≠ 0 → 0 < t → C0_1 ^ 2 + C0_2 ^ 2 ≠ 0 →
      (∀ a, C0_1 * dz0_1 a + C0_2 * dz0_2 a = -((C0_1 ^ 2 + C0_2 ^ 2) / (k * W0)) * dW0 a) →
      let C0_sq := C0_1 ^ 2 + C0_2 ^ 2
      let df_t := -(C0_sq / (2 * k * W0)) * t ^ (k - 1)
      let df_a : Fin 4 → ℝ := fun a => (C0_sq / (2 * k ^ 2 * W0 ^ 2)) * dW0 a * t ^ k
      let dz_t1 := C0_1 * t ^ (-1 : ℝ)
      let dz_t2 := C0_2 * t ^ (-1 : ℝ)
      let dτ_a : Fin 4 → ℝ := fun a => t ^ (-k) * dW0 a + df_a a
      let dw_a : Fin 4 → ℝ := fun a => t ^ (-k) * dW0 a
      let z_perp : Fin 4 → ℝ := fun a => -C0_2 * dz0_1 a + C0_1 * dz0_2 a
      let g_0 : Matrix (Fin 4) (Fin 4) ℝ := fun a b =>
        (C' ^ 2 * L ^ 2 / W0 ^ 2) *
          (-(C0_sq / (k ^ 2 * W0 ^ 2)) * dW0 a * dW0 b + dz0_1 a * dz0_1 b + dz0_2 a * dz0_2 b)
      (2 * k * W0 * t ^ (-k - 1) * df_t + dz_t1 ^ 2 + dz_t2 ^ 2 = 0) ∧
      (∀ a, -(dw_a a * df_t) + k * W0 * t ^ (-k - 1) * df_a a +
        (dz0_1 a * dz_t1 + dz0_2 a * dz_t2) = 0) ∧
      (∀ a b, C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
          (-(dτ_a a * dτ_a b) + dw_a a * dw_a b) =
        -(C' ^ 2 * L ^ 2 * C0_sq / (k ^ 2 * W0 ^ 4)) * dW0 a * dW0 b -
          (C' ^ 2 * L ^ 2 / W0 ^ 2) * df_a a * df_a b) ∧
      (∀ a b, g_0 a b = (C' ^ 2 * L ^ 2 / (W0 ^ 2 * C0_sq)) * z_perp a * z_perp b) ∧
      (∀ a b c d, g_0 a b * g_0 c d = g_0 a d * g_0 c b) ∧
      g_0.det = 0) := by
  refine ⟨?_, ?_⟩
  · intro C' L W0 C_W C_f k t dW0 df_a df_t dft0 hW0 ht ht1 hk hCW hCf hdW hdf
    have htk_ne : t ^ (-k) ≠ 0 := (Real.rpow_pos_of_pos ht (-k)).ne'
    have htk_nn : 0 ≤ t ^ (-k) := (Real.rpow_pos_of_pos ht (-k)).le
    have hpow_sq : t ^ (-2 * k) = (t ^ (-k)) ^ 2 := by
      rw [← Real.rpow_natCast (t ^ (-k)) 2, ← Real.rpow_mul ht.le]
      congr 1; ring
    have hpow_t : t ^ (-k) * t ^ (k + 1) = t := by
      rw [← Real.rpow_add ht, show -k + (k + 1) = 1 by ring, Real.rpow_one]
    have hpow_2k2 : (t ^ (k + 1)) ^ 2 ≤ t := by
      calc (t ^ (k + 1)) ^ 2
          = t ^ ((k + 1) * ((2 : ℕ) : ℝ)) := by
            rw [← Real.rpow_natCast (t ^ (k + 1)) 2, ← Real.rpow_mul ht.le]
        _ ≤ t ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_ge ht ht1 (by norm_num; linarith)
        _ = t := Real.rpow_one t
    have hpow_m1 : t ^ (-k - 1) * t ^ (k + 1) = 1 := by
      rw [← Real.rpow_add ht, show (-k - 1) + (k + 1) = 0 by ring, Real.rpow_zero]
    refine ⟨?_, ?_, ?_⟩
    · intro a b dτ_a dτ_b dw_a dw_b
      have hfactor : C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
          (-(dτ_a * dτ_b) + dw_a * dw_b) =
          -(C' ^ 2 * L ^ 2 / W0 ^ 2) *
            (t ^ (-k) * dW0 a * df_a b + t ^ (-k) * dW0 b * df_a a + df_a a * df_a b) := by
        dsimp only [dτ_a, dτ_b, dw_a, dw_b]
        rw [hpow_sq]
        field_simp [hW0, htk_ne]
        ring
      rw [hfactor, abs_mul, abs_neg]
      have hc_nn : 0 ≤ C' ^ 2 * L ^ 2 / W0 ^ 2 := by positivity
      rw [abs_of_nonneg hc_nn]
      have htri : |t ^ (-k) * dW0 a * df_a b + t ^ (-k) * dW0 b * df_a a + df_a a * df_a b| ≤
          (2 * C_W * C_f + C_f ^ 2) * t := by
        have h1 : |t ^ (-k) * dW0 a * df_a b| ≤ C_W * C_f * t := by
          rw [abs_mul, abs_mul, abs_of_pos (Real.rpow_pos_of_pos ht (-k))]
          have ha := mul_le_mul_of_nonneg_left (hdW a) htk_nn
          have hb := mul_le_mul ha (hdf b) (abs_nonneg _) (mul_nonneg htk_nn hCW)
          calc t ^ (-k) * |dW0 a| * |df_a b|
              ≤ (t ^ (-k) * C_W) * (C_f * t ^ (k + 1)) := hb
            _ = C_W * C_f * (t ^ (-k) * t ^ (k + 1)) := by ring
            _ = C_W * C_f * t := by rw [hpow_t]
        have h2 : |t ^ (-k) * dW0 b * df_a a| ≤ C_W * C_f * t := by
          rw [abs_mul, abs_mul, abs_of_pos (Real.rpow_pos_of_pos ht (-k))]
          have ha := mul_le_mul_of_nonneg_left (hdW b) htk_nn
          have hb := mul_le_mul ha (hdf a) (abs_nonneg _) (mul_nonneg htk_nn hCW)
          calc t ^ (-k) * |dW0 b| * |df_a a|
              ≤ (t ^ (-k) * C_W) * (C_f * t ^ (k + 1)) := hb
            _ = C_W * C_f * (t ^ (-k) * t ^ (k + 1)) := by ring
            _ = C_W * C_f * t := by rw [hpow_t]
        have h3 : |df_a a * df_a b| ≤ C_f ^ 2 * t := by
          rw [abs_mul]
          have htk1_nn : 0 ≤ C_f * t ^ (k + 1) := mul_nonneg hCf (Real.rpow_pos_of_pos ht (k + 1)).le
          have hab := mul_le_mul (hdf a) (hdf b) (abs_nonneg _) htk1_nn
          have hcf_sq : 0 ≤ C_f ^ 2 := sq_nonneg C_f
          calc |df_a a| * |df_a b|
              ≤ (C_f * t ^ (k + 1)) * (C_f * t ^ (k + 1)) := hab
            _ = C_f ^ 2 * (t ^ (k + 1)) ^ 2 := by ring
            _ ≤ C_f ^ 2 * t := mul_le_mul_of_nonneg_left hpow_2k2 hcf_sq
        have hle := abs_add_le (t ^ (-k) * dW0 a * df_a b + t ^ (-k) * dW0 b * df_a a) (df_a a * df_a b)
        have hle2 := abs_add_le (t ^ (-k) * dW0 a * df_a b) (t ^ (-k) * dW0 b * df_a a)
        linarith
      calc (C' ^ 2 * L ^ 2 / W0 ^ 2) *
            |t ^ (-k) * dW0 a * df_a b + t ^ (-k) * dW0 b * df_a a + df_a a * df_a b|
          ≤ (C' ^ 2 * L ^ 2 / W0 ^ 2) * ((2 * C_W * C_f + C_f ^ 2) * t) :=
            mul_le_mul_of_nonneg_left htri hc_nn
        _ = (C' ^ 2 * L ^ 2 / W0 ^ 2) * (2 * C_W * C_f + C_f ^ 2) * t := by ring
    · dsimp only
      calc 2 * k * W0 * t ^ (-k - 1) * (t ^ (k + 1) * dft0)
          = 2 * k * W0 * dft0 * (t ^ (-k - 1) * t ^ (k + 1)) := by ring
        _ = 2 * k * W0 * dft0 := by rw [hpow_m1, mul_one]
    · intro a
      refine ⟨?_, ?_⟩
      · calc k * W0 * t ^ (-k - 1) * (t ^ (k + 1) * df_t a)
            = k * W0 * df_t a * (t ^ (-k - 1) * t ^ (k + 1)) := by ring
          _ = k * W0 * df_t a := by rw [hpow_m1, mul_one]
      · calc t ^ (-k) * dW0 a * (t ^ (k + 1) * dft0)
            = (dW0 a * dft0) * (t ^ (-k) * t ^ (k + 1)) := by ring
          _ = (dW0 a * dft0) * t := by rw [hpow_t]
  · intro C' L W0 C0_1 C0_2 k t dW0 dz0_1 dz0_2 hW0 hk ht hC0_ne hpar
    exact log_z_branch_helper hW0 hk ht hC0_ne hpar

/-- **Theorem 4: Conformal Absorption Commutator & Exact Poincaré Horizon Cancellation (`HasDerivAt`).**
For `W̃ = t^(-k) w(t)⁻¹ ∂_a x` and `ũ = t^(-k) w(t)⁻¹ ∂_t x`:
1. Exact commutator identity via `HasDerivAt` and Schwarz mixed-partial symmetry (`x_{ta} = ∂_t ∂_a x`):
   `∂_a ũ - ∂_t W̃ = (k/t + w'/w) W̃ - (w_a / w) ũ`;
2. On the Poincaré horizon branch `w(t) = t^(-k) W₀`, `k/t + w'/w = 0` identically, cancelling warp damping. -/
theorem ads4_conformal_absorption_commutator_and_horizon_cancellation :
    (∀ {w dx_a : ℝ → ℝ} {k t wt x_t w_a x_ta dxt_a : ℝ},
      0 < t → w t ≠ 0 →
      HasDerivAt w wt t → HasDerivAt dx_a dxt_a t → x_ta = dxt_a →
      let W_tilde : ℝ → ℝ := fun s => s ^ (-k) * (w s)⁻¹ * dx_a s
      let u_tilde := t ^ (-k) * (w t)⁻¹ * x_t
      let da_u_tilde := t ^ (-k) * (w t)⁻¹ * x_ta - (w_a / w t) * u_tilde
      let Wt_deriv := -(k / t + wt / w t) * W_tilde t + t ^ (-k) * (w t)⁻¹ * dxt_a
      HasDerivAt W_tilde Wt_deriv t ∧
      da_u_tilde - Wt_deriv = (k / t + wt / w t) * W_tilde t - (w_a / w t) * u_tilde) ∧
    (∀ {W0 k t : ℝ}, W0 ≠ 0 → 0 < t →
      let w : ℝ → ℝ := fun s => s ^ (-k) * W0
      let wt := -k * t ^ (-k - 1) * W0
      HasDerivAt w wt t ∧ k / t + wt / w t = 0) := by
  refine ⟨?_, ?_⟩
  · intro w dx_a k t wt x_t w_a x_ta dxt_a ht hw0 hw hdx hschwarz
    intro W_tilde u_tilde da_u_tilde Wt_deriv
    have hpow : HasDerivAt (fun s : ℝ => s ^ (-k)) (-k * t ^ (-k - 1)) t := by
      convert (hasDerivAt_id' t).rpow_const (p := -k) (Or.inl ht.ne') using 1
      ring
    have hinv : HasDerivAt (fun s : ℝ => (w s)⁻¹) (-wt / (w t) ^ 2) t := by
      simpa using hw.inv hw0
    have hprod1 : HasDerivAt (fun s : ℝ => s ^ (-k) * (w s)⁻¹)
        ((-k * t ^ (-k - 1)) * (w t)⁻¹ + t ^ (-k) * (-wt / (w t) ^ 2)) t := hpow.mul hinv
    have hprod2 : HasDerivAt W_tilde
        (((-k * t ^ (-k - 1)) * (w t)⁻¹ + t ^ (-k) * (-wt / (w t) ^ 2)) * dx_a t +
          (t ^ (-k) * (w t)⁻¹) * dxt_a) t := hprod1.mul hdx
    have hrp : t ^ (-k - 1) = t ^ (-k) / t := by
      rw [show (-k - 1 : ℝ) = -k + (-1 : ℝ) by ring, Real.rpow_add ht, Real.rpow_neg_one]
      ring
    have hWderiv : HasDerivAt W_tilde Wt_deriv t := by
      convert hprod2 using 1
      dsimp only [Wt_deriv, W_tilde]
      rw [hrp]
      field_simp [ht.ne', hw0]
      ring
    refine ⟨hWderiv, ?_⟩
    dsimp only [da_u_tilde, Wt_deriv, W_tilde]
    rw [hschwarz]
    ring
  · intro W0 k t hW0 ht w wt
    have hwd : HasDerivAt w wt t := by
      have hp := ((hasDerivAt_id' t).rpow_const (p := -k) (Or.inl ht.ne')).mul_const W0
      convert hp using 1; ring
    have htk_ne : t ^ (-k) ≠ 0 := (Real.rpow_pos_of_pos ht (-k)).ne'
    have hrp : t ^ (-k - 1) = t ^ (-k) / t := by
      rw [show (-k - 1 : ℝ) = -k + (-1 : ℝ) by ring, Real.rpow_add ht, Real.rpow_neg_one]
      ring
    refine ⟨hwd, ?_⟩
    dsimp only [w, wt]
    rw [hrp]
    field_simp [hW0, htk_ne, ht.ne']
    ring

/-- **Theorem 5: Conformal-Boundary Velocity Blow-Up Obstruction (`w(t) = c_w t^σ`, `σ > 0`).**
Along a conformal-boundary escape `w(t) = c_w t^σ` (`σ > 0`), the rescaled normal velocity
`ũ^w = t^(-k) (w'/w) = σ t^(-k-1)` blows up, forcing `|ũ^τ|² ≥ σ² t^(-2(k+1)) - |1 - g̃₅₅| / (C'² L²)`,
and integrating `∫₀ᵗ s^σ (s^k s^(-k-1)) ds = t^σ / σ` leaves `t^(-(k+σ)) (t^σ / σ) = (1/σ) t^(-k)` (`O(t^(-k))`)
rather than `O(t)`. -/
theorem ads4_conformal_boundary_velocity_blowup_obstruction :
    (∀ {c_w σ k t : ℝ}, c_w ≠ 0 → 0 < t →
      let w : ℝ → ℝ := fun s => c_w * s ^ σ
      let wt := c_w * σ * t ^ (σ - 1)
      HasDerivAt w wt t ∧ t ^ (-k) * (w t)⁻¹ * wt = σ * t ^ (-k - 1)) ∧
    (∀ {C' L σ k t u_τ u_z1 u_z2 g55 B : ℝ},
      0 < C' → 0 < L → 0 < t →
      g55 = 1 + C' ^ 2 * L ^ 2 * (-(u_τ ^ 2) + (σ * t ^ (-k - 1)) ^ 2 + u_z1 ^ 2 + u_z2 ^ 2) →
      σ ^ 2 * t ^ (-2 * (k + 1)) - |1 - g55| / (C' ^ 2 * L ^ 2) ≤ u_τ ^ 2 ∧
      (g55 ≤ B → σ ^ 2 * t ^ (-2 * (k + 1)) + (1 - B) / (C' ^ 2 * L ^ 2) ≤ u_τ ^ 2)) ∧
    (∀ {σ k t : ℝ}, 0 < σ → 0 < t →
      (∀ s : ℝ, 0 < s → s ^ σ * (s ^ k * s ^ (-k - 1)) = s ^ (σ - 1)) ∧
      (∫ s in (0 : ℝ)..t, s ^ σ * (s ^ k * s ^ (-k - 1))) = t ^ σ / σ ∧
      t ^ (-(k + σ)) * (t ^ σ / σ) = (1 / σ) * t ^ (-k)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro c_w σ k t hcw ht w wt
    have hwd : HasDerivAt w wt t := by
      have hp := ((hasDerivAt_id' t).rpow_const (p := σ) (Or.inl ht.ne')).const_mul c_w
      convert hp using 1; ring
    have hpow_σ : t ^ (σ - 1) = t ^ σ / t := by
      rw [show (σ - 1 : ℝ) = σ + (-1 : ℝ) by ring, Real.rpow_add ht, Real.rpow_neg_one]
      ring
    have hpow_k : t ^ (-k - 1) = t ^ (-k) / t := by
      rw [show (-k - 1 : ℝ) = -k + (-1 : ℝ) by ring, Real.rpow_add ht, Real.rpow_neg_one]
      ring
    have htσ_ne : t ^ σ ≠ 0 := (Real.rpow_pos_of_pos ht σ).ne'
    refine ⟨hwd, ?_⟩
    dsimp only [w, wt]
    rw [hpow_σ, hpow_k]
    field_simp [hcw, htσ_ne, ht.ne']
    ring
  · intro C' L σ k t u_τ u_z1 u_z2 g55 B hC' hL ht hg55
    have hCL_pos : 0 < C' ^ 2 * L ^ 2 := mul_pos (sq_pos_of_pos hC') (sq_pos_of_pos hL)
    have hpow_sq : (σ * t ^ (-k - 1)) ^ 2 = σ ^ 2 * t ^ (-2 * (k + 1)) := by
      rw [mul_pow, ← Real.rpow_natCast (t ^ (-k - 1)) 2, ← Real.rpow_mul ht.le]
      congr 2; ring
    have hident : C' ^ 2 * L ^ 2 * u_τ ^ 2 =
        C' ^ 2 * L ^ 2 * (σ ^ 2 * t ^ (-2 * (k + 1)) + u_z1 ^ 2 + u_z2 ^ 2) + (1 - g55) := by
      rw [hg55, hpow_sq]; ring
    have hge1 : C' ^ 2 * L ^ 2 * (σ ^ 2 * t ^ (-2 * (k + 1))) - |1 - g55| ≤
        C' ^ 2 * L ^ 2 * u_τ ^ 2 := by
      have hz : 0 ≤ C' ^ 2 * L ^ 2 * (u_z1 ^ 2 + u_z2 ^ 2) := by positivity
      have habs : -|1 - g55| ≤ 1 - g55 := neg_abs_le _
      linarith
    have hdiv1 : σ ^ 2 * t ^ (-2 * (k + 1)) - |1 - g55| / (C' ^ 2 * L ^ 2) ≤ u_τ ^ 2 := by
      have hd := (div_le_div_iff_of_pos_right hCL_pos).mpr hge1
      have hrew1 : (C' ^ 2 * L ^ 2 * (σ ^ 2 * t ^ (-2 * (k + 1))) - |1 - g55|) / (C' ^ 2 * L ^ 2) =
          σ ^ 2 * t ^ (-2 * (k + 1)) - |1 - g55| / (C' ^ 2 * L ^ 2) := by
        field_simp [hCL_pos.ne']; ring
      have hrew2 : (C' ^ 2 * L ^ 2 * u_τ ^ 2) / (C' ^ 2 * L ^ 2) = u_τ ^ 2 := by
        field_simp [hCL_pos.ne']
      linarith
    refine ⟨hdiv1, fun hgB => ?_⟩
    have hge2 : C' ^ 2 * L ^ 2 * (σ ^ 2 * t ^ (-2 * (k + 1))) + (1 - B) ≤
        C' ^ 2 * L ^ 2 * u_τ ^ 2 := by
      have hz : 0 ≤ C' ^ 2 * L ^ 2 * (u_z1 ^ 2 + u_z2 ^ 2) := by positivity
      linarith
    have hd := (div_le_div_iff_of_pos_right hCL_pos).mpr hge2
    have hrew1 : (C' ^ 2 * L ^ 2 * (σ ^ 2 * t ^ (-2 * (k + 1))) + (1 - B)) / (C' ^ 2 * L ^ 2) =
        σ ^ 2 * t ^ (-2 * (k + 1)) + (1 - B) / (C' ^ 2 * L ^ 2) := by
      field_simp [hCL_pos.ne']; ring
    have hrew2 : (C' ^ 2 * L ^ 2 * u_τ ^ 2) / (C' ^ 2 * L ^ 2) = u_τ ^ 2 := by
      field_simp [hCL_pos.ne']
    linarith
  · intro σ k t hσ ht
    have hsimp : ∀ s : ℝ, 0 < s → s ^ σ * (s ^ k * s ^ (-k - 1)) = s ^ (σ - 1) := by
      intro s hs
      rw [← Real.rpow_add hs, ← Real.rpow_add hs]
      congr 1; ring
    have hint_eq : (∫ s in (0 : ℝ)..t, s ^ σ * (s ^ k * s ^ (-k - 1))) =
        ∫ s in (0 : ℝ)..t, s ^ (σ - 1) := by
      refine intervalIntegral.integral_congr_ae ?_
      filter_upwards with s hs
      rw [Set.uIoc_of_le ht.le] at hs
      exact hsimp s hs.1
    have hint_val : (∫ s in (0 : ℝ)..t, s ^ (σ - 1)) = t ^ σ / σ := by
      rw [_root_.integral_rpow (Or.inl (by linarith : (-1 : ℝ) < σ - 1))]
      rw [Real.zero_rpow (by linarith), sub_zero]
      have hadd : (σ - 1 : ℝ) + 1 = σ := by ring
      rw [hadd]
    have hres : t ^ (-(k + σ)) * (t ^ σ / σ) = (1 / σ) * t ^ (-k) := by
      calc t ^ (-(k + σ)) * (t ^ σ / σ)
          = (1 / σ) * (t ^ (-(k + σ)) * t ^ σ) := by ring
        _ = (1 / σ) * t ^ (-k) := by
          rw [← Real.rpow_add ht, show -(k + σ) + σ = -k by ring]
    exact ⟨hsimp, hint_eq.trans hint_val, hres⟩

/-- **Theorem 6: Poincaré Horizon Double-Null `g̃₅₅` Blow-Up (`+2k(k+1) t⁻¹ U`).**
With double-null coordinates `u_null = t^(k+1) U`, `v_null = 2 t^(-k)`, and
`w = (v_null - u_null)/2 = t^(-k)(1 - (1/2) t^(2k+1) U)` at fixed `U`:
`1 + C'² t^(-2k) (L² / w²) (-(∂_t u_null)(∂_t v_null))` equals
`1 + C'² L² * (2 k (k + 1) t⁻¹ U) / (1 - (1/2) t^(2k+1) U)²` (sign `+`, factor `2k(k+1)`, vanishing at `k = 0`). -/
theorem ads4_poincare_horizon_double_null_g55_blowup
    (C' L U k t : ℝ) (ht : 0 < t) (hden : 1 - (1 / 2) * t ^ (2 * k + 1) * U ≠ 0) :
    let u_null : ℝ → ℝ := fun s => s ^ (k + 1) * U
    let v_null : ℝ → ℝ := fun s => 2 * s ^ (-k)
    let du_t := (k + 1) * t ^ k * U
    let dv_t := -2 * k * t ^ (-k - 1)
    let w := (v_null t - u_null t) / 2
    HasDerivAt u_null du_t t ∧
    HasDerivAt v_null dv_t t ∧
    w = t ^ (-k) * (1 - (1 / 2) * t ^ (2 * k + 1) * U) ∧
    (1 + C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / w ^ 2) * (-(du_t * dv_t)) =
      1 + C' ^ 2 * L ^ 2 * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) /
        (1 - (1 / 2) * t ^ (2 * k + 1) * U) ^ 2) ∧
    (k = 0 →
      1 + C' ^ 2 * L ^ 2 * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) /
        (1 - (1 / 2) * t ^ (2 * k + 1) * U) ^ 2 = 1) := by
  intro u_null v_null du_t dv_t w
  have hu : HasDerivAt u_null du_t t := by
    have hp := ((hasDerivAt_id' t).rpow_const (p := k + 1) (Or.inl ht.ne')).mul_const U
    convert hp using 1
    dsimp only [du_t]
    rw [show (k + 1 : ℝ) - 1 = k by ring]
    ring
  have hv : HasDerivAt v_null dv_t t := by
    have hp := ((hasDerivAt_id' t).rpow_const (p := -k) (Or.inl ht.ne')).const_mul 2
    convert hp using 1
    dsimp only [dv_t]; ring
  have hpow_w : t ^ (-k) * t ^ (2 * k + 1) = t ^ (k + 1) := by
    rw [← Real.rpow_add ht]; congr 1; ring
  have hw_eq : w = t ^ (-k) * (1 - (1 / 2) * t ^ (2 * k + 1) * U) := by
    dsimp only [w, u_null, v_null]
    calc (2 * t ^ (-k) - t ^ (k + 1) * U) / 2
        = t ^ (-k) - (1 / 2) * (t ^ (-k) * t ^ (2 * k + 1)) * U := by rw [hpow_w]; ring
      _ = t ^ (-k) * (1 - (1 / 2) * t ^ (2 * k + 1) * U) := by ring
  have hpow_sq : t ^ (-2 * k) = (t ^ (-k)) ^ 2 := by
    rw [← Real.rpow_natCast (t ^ (-k)) 2, ← Real.rpow_mul ht.le]
    congr 1; ring
  have hpow_m1 : t ^ k * t ^ (-k - 1) = t ^ (-1 : ℝ) := by
    rw [← Real.rpow_add ht]; congr 1; ring
  have htk_ne : t ^ (-k) ≠ 0 := (Real.rpow_pos_of_pos ht (-k)).ne'
  have hg55 : 1 + C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / w ^ 2) * (-(du_t * dv_t)) =
      1 + C' ^ 2 * L ^ 2 * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) /
        (1 - (1 / 2) * t ^ (2 * k + 1) * U) ^ 2 := by
    set D : ℝ := 1 - (1 / 2) * t ^ (2 * k + 1) * U
    have hD_ne : D ≠ 0 := hden
    have hwD : w = t ^ (-k) * D := hw_eq
    have hcancel : t ^ (-2 * k) * (L ^ 2 / w ^ 2) = L ^ 2 / D ^ 2 := by
      rw [hwD, hpow_sq]
      field_simp [htk_ne, hD_ne]; ring
    have hprod : -(du_t * dv_t) = 2 * k * (k + 1) * t ^ (-1 : ℝ) * U := by
      dsimp only [du_t, dv_t]
      calc -(((k + 1) * t ^ k * U) * (-2 * k * t ^ (-k - 1)))
          = 2 * k * (k + 1) * (t ^ k * t ^ (-k - 1)) * U := by ring
        _ = 2 * k * (k + 1) * t ^ (-1 : ℝ) * U := by rw [hpow_m1]
    calc 1 + C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / w ^ 2) * (-(du_t * dv_t))
        = 1 + C' ^ 2 * (t ^ (-2 * k) * (L ^ 2 / w ^ 2)) * (-(du_t * dv_t)) := by ring
      _ = 1 + C' ^ 2 * (L ^ 2 / D ^ 2) * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) := by
          rw [hcancel, hprod]
      _ = 1 + C' ^ 2 * L ^ 2 * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) / D ^ 2 := by ring
  exact ⟨hu, hv, hw_eq, hg55, fun hk0 => by rw [hk0]; ring⟩

/-! ## Part II: Lorentzian SVD Witt Cap, SVD Sandwich & Peano vs. Folded Sheet -/

/-- Diagonalized Lorentzian metric bilinear form `diag(-λ₀, λ₁, λ₂, λ₃)` on `ℝ⁴`. -/
def diagLorentzBilin (lam0 lam1 lam2 lam3 : ℝ) (x y : Fin 4 → ℝ) : ℝ :=
  -lam0 * x 0 * y 0 + lam1 * x 1 * y 1 + lam2 * x 2 * y 2 + lam3 * x 3 * y 3

/-- **Theorem 7: Lorentzian SVD Metric Entry Bounds & Witt Singular-Value Cap `σ₂ ≤ √(2 C_S / c_g)`.**
1. Uniform operator bound on `Vᵀ S V` (`|(Vᵀ S V)_{ij}| ≤ C_S`) yields `|g(uᵢ, uⱼ)| ≤ C_S / (σᵢ σⱼ)`;
2. On any diagonalized Lorentzian metric `diag(-λ₀, λ₁, λ₂, λ₃)` with spatial eigenvalues `λ₁, λ₂, λ₃ ≥ c_g > 0`,
   two Euclidean-orthonormal vectors `u₁, u₂` cannot satisfy `|g(u₁,u₁)|, |g(u₂,u₂)|, |g(u₁,u₂)| < c_g / 2`
   (by eliminating `λ₀` along `w = u₂₀ u₁ - u₁₀ u₂ ∈ {x₀ = 0}`!);
3. Combining (1) and (2) unconditionally enforces the Witt cap `σ₂ ≤ √(2 C_S / c_g) = O(1)`. -/
theorem lorentzian_svd_metric_entry_and_witt_sigma2_cap :
    (∀ {σ₁ σ₂ C_S g11 g22 g12 : ℝ}, 0 < σ₁ → 0 < σ₂ →
      |σ₁ ^ 2 * g11| ≤ C_S → |σ₂ ^ 2 * g22| ≤ C_S → |σ₁ * σ₂ * g12| ≤ C_S →
      |g11| ≤ C_S / σ₁ ^ 2 ∧ |g22| ≤ C_S / σ₂ ^ 2 ∧ |g12| ≤ C_S / (σ₁ * σ₂)) ∧
    (∀ {lam0 lam1 lam2 lam3 c_g : ℝ} {u₁ u₂ : Fin 4 → ℝ},
      0 < c_g → c_g ≤ lam1 → c_g ≤ lam2 → c_g ≤ lam3 →
      (∑ i : Fin 4, u₁ i ^ 2 = 1) → (∑ i : Fin 4, u₂ i ^ 2 = 1) → (∑ i : Fin 4, u₁ i * u₂ i = 0) →
      ¬ (|diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₁| < c_g / 2 ∧
         |diagLorentzBilin lam0 lam1 lam2 lam3 u₂ u₂| < c_g / 2 ∧
         |diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₂| < c_g / 2)) ∧
    (∀ {lam0 lam1 lam2 lam3 c_g σ₁ σ₂ C_S : ℝ} {u₁ u₂ : Fin 4 → ℝ},
      0 < c_g → c_g ≤ lam1 → c_g ≤ lam2 → c_g ≤ lam3 → 0 < σ₂ → σ₂ ≤ σ₁ →
      (∑ i : Fin 4, u₁ i ^ 2 = 1) → (∑ i : Fin 4, u₂ i ^ 2 = 1) → (∑ i : Fin 4, u₁ i * u₂ i = 0) →
      |σ₁ ^ 2 * diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₁| ≤ C_S →
      |σ₂ ^ 2 * diagLorentzBilin lam0 lam1 lam2 lam3 u₂ u₂| ≤ C_S →
      |σ₁ * σ₂ * diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₂| ≤ C_S →
      σ₂ ^ 2 ≤ 2 * C_S / c_g ∧ σ₂ ≤ Real.sqrt (2 * C_S / c_g)) := by
  have hentry : ∀ {σ₁ σ₂ C_S g11 g22 g12 : ℝ}, 0 < σ₁ → 0 < σ₂ →
      |σ₁ ^ 2 * g11| ≤ C_S → |σ₂ ^ 2 * g22| ≤ C_S → |σ₁ * σ₂ * g12| ≤ C_S →
      |g11| ≤ C_S / σ₁ ^ 2 ∧ |g22| ≤ C_S / σ₂ ^ 2 ∧ |g12| ≤ C_S / (σ₁ * σ₂) := by
    intro σ₁ σ₂ C_S g11 g22 g12 h1 h2 b1 b2 b12
    have h1sq : 0 < σ₁ ^ 2 := sq_pos_of_pos h1
    have h2sq : 0 < σ₂ ^ 2 := sq_pos_of_pos h2
    have h12 : 0 < σ₁ * σ₂ := mul_pos h1 h2
    rw [abs_mul, abs_of_pos h1sq] at b1
    rw [abs_mul, abs_of_pos h2sq] at b2
    rw [abs_mul, abs_of_pos h12] at b12
    exact ⟨(le_div_iff₀' h1sq).mpr b1, (le_div_iff₀' h2sq).mpr b2, (le_div_iff₀' h12).mpr b12⟩
  have hwitt : ∀ {lam0 lam1 lam2 lam3 c_g : ℝ} {u₁ u₂ : Fin 4 → ℝ},
      0 < c_g → c_g ≤ lam1 → c_g ≤ lam2 → c_g ≤ lam3 →
      (∑ i : Fin 4, u₁ i ^ 2 = 1) → (∑ i : Fin 4, u₂ i ^ 2 = 1) → (∑ i : Fin 4, u₁ i * u₂ i = 0) →
      ¬ (|diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₁| < c_g / 2 ∧
         |diagLorentzBilin lam0 lam1 lam2 lam3 u₂ u₂| < c_g / 2 ∧
         |diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₂| < c_g / 2) := by
    intro lam0 lam1 lam2 lam3 c_g u₁ u₂ hcg hl1 hl2 hl3 hu1 hu2 hu12 ⟨hg11, hg22, hg12⟩
    simp only [Fin.sum_univ_four] at hu1 hu2 hu12
    set g11 := diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₁
    set g22 := diagLorentzBilin lam0 lam1 lam2 lam3 u₂ u₂
    set g12 := diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₂
    by_cases h0 : u₁ 0 = 0 ∧ u₂ 0 = 0
    · have hg11_eq : g11 = lam1 * u₁ 1 ^ 2 + lam2 * u₁ 2 ^ 2 + lam3 * u₁ 3 ^ 2 := by
        dsimp only [g11, diagLorentzBilin]; rw [h0.1]; ring
      have hsp : u₁ 1 ^ 2 + u₁ 2 ^ 2 + u₁ 3 ^ 2 = 1 := by
        rw [h0.1] at hu1; linarith
      have hlb : c_g ≤ g11 := by
        rw [hg11_eq]
        have h1 : c_g * u₁ 1 ^ 2 ≤ lam1 * u₁ 1 ^ 2 := mul_le_mul_of_nonneg_right hl1 (sq_nonneg _)
        have h2 : c_g * u₁ 2 ^ 2 ≤ lam2 * u₁ 2 ^ 2 := mul_le_mul_of_nonneg_right hl2 (sq_nonneg _)
        have h3 : c_g * u₁ 3 ^ 2 ≤ lam3 * u₁ 3 ^ 2 := mul_le_mul_of_nonneg_right hl3 (sq_nonneg _)
        calc c_g = c_g * (u₁ 1 ^ 2 + u₁ 2 ^ 2 + u₁ 3 ^ 2) := by rw [hsp, mul_one]
          _ = c_g * u₁ 1 ^ 2 + c_g * u₁ 2 ^ 2 + c_g * u₁ 3 ^ 2 := by ring
          _ ≤ lam1 * u₁ 1 ^ 2 + lam2 * u₁ 2 ^ 2 + lam3 * u₁ 3 ^ 2 := by linarith
      have hlt : g11 < c_g / 2 := (abs_lt.mp hg11).2
      linarith
    · let w : Fin 4 → ℝ := fun i => u₂ 0 * u₁ i - u₁ 0 * u₂ i
      have hw_sum : w 1 ^ 2 + w 2 ^ 2 + w 3 ^ 2 = u₁ 0 ^ 2 + u₂ 0 ^ 2 := by
        dsimp only [w]
        calc (u₂ 0 * u₁ 1 - u₁ 0 * u₂ 1) ^ 2 + (u₂ 0 * u₁ 2 - u₁ 0 * u₂ 2) ^ 2 +
              (u₂ 0 * u₁ 3 - u₁ 0 * u₂ 3) ^ 2
            = u₂ 0 ^ 2 * (u₁ 0 ^ 2 + u₁ 1 ^ 2 + u₁ 2 ^ 2 + u₁ 3 ^ 2) +
              u₁ 0 ^ 2 * (u₂ 0 ^ 2 + u₂ 1 ^ 2 + u₂ 2 ^ 2 + u₂ 3 ^ 2) -
              2 * u₁ 0 * u₂ 0 * (u₁ 0 * u₂ 0 + u₁ 1 * u₂ 1 + u₁ 2 * u₂ 2 + u₁ 3 * u₂ 3) := by ring
          _ = u₁ 0 ^ 2 + u₂ 0 ^ 2 := by rw [hu1, hu2, hu12]; ring
      have hw_pos : 0 < u₁ 0 ^ 2 + u₂ 0 ^ 2 := by
        by_contra hle
        push_neg at hle
        have h1sq : u₁ 0 ^ 2 ≤ 0 := by linarith [sq_nonneg (u₂ 0)]
        have h2sq : u₂ 0 ^ 2 ≤ 0 := by linarith [sq_nonneg (u₁ 0)]
        have h10 : u₁ 0 = 0 := sq_eq_zero_iff.mp (le_antisymm h1sq (sq_nonneg _))
        have h20 : u₂ 0 = 0 := sq_eq_zero_iff.mp (le_antisymm h2sq (sq_nonneg _))
        exact h0 ⟨h10, h20⟩
      set gw := diagLorentzBilin lam0 lam1 lam2 lam3 w w
      have hgw_bilin : gw = u₂ 0 ^ 2 * g11 - 2 * u₁ 0 * u₂ 0 * g12 + u₁ 0 ^ 2 * g22 := by
        dsimp only [gw, g11, g22, g12, diagLorentzBilin, w]; ring
      have hgw_spatial : gw = lam1 * w 1 ^ 2 + lam2 * w 2 ^ 2 + lam3 * w 3 ^ 2 := by
        dsimp only [gw, diagLorentzBilin, w]; ring
      have hgw_lb : c_g * (u₁ 0 ^ 2 + u₂ 0 ^ 2) ≤ gw := by
        rw [hgw_spatial, ← hw_sum]
        have h1 : c_g * w 1 ^ 2 ≤ lam1 * w 1 ^ 2 := mul_le_mul_of_nonneg_right hl1 (sq_nonneg _)
        have h2 : c_g * w 2 ^ 2 ≤ lam2 * w 2 ^ 2 := mul_le_mul_of_nonneg_right hl2 (sq_nonneg _)
        have h3 : c_g * w 3 ^ 2 ≤ lam3 * w 3 ^ 2 := mul_le_mul_of_nonneg_right hl3 (sq_nonneg _)
        linarith
      let M := max (|g11|) (max (|g22|) (|g12|))
      have hM_lt : M < c_g / 2 := max_lt hg11 (max_lt hg22 hg12)
      have hM1 : |g11| ≤ M := le_max_left _ _
      have hM2 : |g22| ≤ M := (le_max_left _ _).trans (le_max_right _ _)
      have hM12 : |g12| ≤ M := (le_max_right _ _).trans (le_max_right _ _)
      have hM0 : 0 ≤ M := (abs_nonneg _).trans hM1
      have hcross_abs : 2 * |u₁ 0| * |u₂ 0| ≤ u₁ 0 ^ 2 + u₂ 0 ^ 2 := by
        have hsq : 0 ≤ (|u₁ 0| - |u₂ 0|) ^ 2 := sq_nonneg _
        rw [sub_sq, sq_abs, sq_abs] at hsq
        linarith
      have hterm1 : u₂ 0 ^ 2 * g11 ≤ u₂ 0 ^ 2 * M :=
        mul_le_mul_of_nonneg_left ((le_abs_self _).trans hM1) (sq_nonneg _)
      have hterm2 : u₁ 0 ^ 2 * g22 ≤ u₁ 0 ^ 2 * M :=
        mul_le_mul_of_nonneg_left ((le_abs_self _).trans hM2) (sq_nonneg _)
      have hterm3 : -2 * u₁ 0 * u₂ 0 * g12 ≤ (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M := by
        have hp1 : (2 * |u₁ 0| * |u₂ 0|) * |g12| ≤ (2 * |u₁ 0| * |u₂ 0|) * M :=
          mul_le_mul_of_nonneg_left hM12 (by positivity)
        have hp2 : (2 * |u₁ 0| * |u₂ 0|) * M ≤ (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M :=
          mul_le_mul_of_nonneg_right hcross_abs hM0
        have habs : -2 * u₁ 0 * u₂ 0 * g12 ≤ (2 * |u₁ 0| * |u₂ 0|) * |g12| := by
          calc -2 * u₁ 0 * u₂ 0 * g12
              ≤ |(-2 * u₁ 0 * u₂ 0 * g12)| := le_abs_self _
            _ = (2 * |u₁ 0| * |u₂ 0|) * |g12| := by
                rw [abs_mul, abs_mul, abs_mul, abs_neg, abs_two]
        linarith
      have hsum_ub : gw ≤ 2 * (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M := by
        calc gw = u₂ 0 ^ 2 * g11 + (-2 * u₁ 0 * u₂ 0 * g12) + u₁ 0 ^ 2 * g22 := by
              rw [hgw_bilin]; ring
          _ ≤ u₂ 0 ^ 2 * M + (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M + u₁ 0 ^ 2 * M := by linarith
          _ = 2 * (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M := by ring
      have hstrict : 2 * (u₁ 0 ^ 2 + u₂ 0 ^ 2) * M < 2 * (u₁ 0 ^ 2 + u₂ 0 ^ 2) * (c_g / 2) :=
        mul_lt_mul_of_pos_left hM_lt (by linarith)
      have hgw_lt : gw < c_g * (u₁ 0 ^ 2 + u₂ 0 ^ 2) := by linarith
      linarith
  refine ⟨hentry, hwitt, ?_⟩
  intro lam0 lam1 lam2 lam3 c_g σ₁ σ₂ C_S u₁ u₂ hcg hl1 hl2 hl3 hσ2 hσ21 hu1 hu2 hu12 b1 b2 b12
  have hσ1 : 0 < σ₁ := lt_of_lt_of_le hσ2 hσ21
  have ⟨hg11, hg22, hg12⟩ := hentry hσ1 hσ2 b1 b2 b12
  have hsq : σ₂ ^ 2 ≤ 2 * C_S / c_g := by
    by_contra hgt
    push_neg at hgt
    have hC_nn : 0 ≤ C_S := (abs_nonneg _).trans b2
    have hlt_cg : C_S / σ₂ ^ 2 < c_g / 2 := by
      have h1 : 2 * C_S < c_g * σ₂ ^ 2 := (div_lt_iff₀' hcg).mp hgt
      rw [div_lt_div_iff₀ (sq_pos_of_pos hσ2) two_pos]
      linarith
    have hσ12 : σ₂ ^ 2 ≤ σ₁ * σ₂ := by
      calc σ₂ ^ 2 = σ₂ * σ₂ := sq σ₂
        _ ≤ σ₁ * σ₂ := mul_le_mul_of_nonneg_right hσ21 hσ2.le
    have hσ1sq : σ₂ ^ 2 ≤ σ₁ ^ 2 := by
      calc σ₂ ^ 2 = σ₂ * σ₂ := sq σ₂
        _ ≤ σ₁ * σ₁ := mul_le_mul hσ21 hσ21 hσ2.le hσ1.le
        _ = σ₁ ^ 2 := (sq σ₁).symm
    have h11_lt : |diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₁| < c_g / 2 := by
      have hdiv : C_S / σ₁ ^ 2 ≤ C_S / σ₂ ^ 2 :=
        div_le_div_of_nonneg_left hC_nn (sq_pos_of_pos hσ2) hσ1sq
      exact lt_of_le_of_lt (hg11.trans hdiv) hlt_cg
    have h22_lt : |diagLorentzBilin lam0 lam1 lam2 lam3 u₂ u₂| < c_g / 2 :=
      lt_of_le_of_lt hg22 hlt_cg
    have h12_lt : |diagLorentzBilin lam0 lam1 lam2 lam3 u₁ u₂| < c_g / 2 := by
      have hdiv : C_S / (σ₁ * σ₂) ≤ C_S / σ₂ ^ 2 :=
        div_le_div_of_nonneg_left hC_nn (sq_pos_of_pos hσ2) hσ12
      exact lt_of_le_of_lt (hg12.trans hdiv) hlt_cg
    exact hwitt hcg hl1 hl2 hl3 hu1 hu2 hu12 ⟨h11_lt, h22_lt, h12_lt⟩
  exact ⟨hsq, Real.le_sqrt_of_sq_le hsq⟩

/-- **Theorem 8: Lorentzian SVD Sandwich `σ₃ ≥ Δ₀ / (B C₂) = Θ(1)` & Row-1 `σ₁ σ₄` Bound.**
From `|σ₁ σ₄| ≤ B`, `σ₁ σ₂ σ₃ σ₄ ≥ Δ₀ > 0`, and `0 < σ₄ ≤ σ₃ ≤ σ₂ ≤ C₂` (`0 < σ₁`),
both middle singular values are bounded below by `Δ₀ / (B * C₂) = Θ(1)`; and uniform
`‖g⁻¹‖ ≤ 2 / c_g` (`∃ j, |g₁ⱼ| ≥ c_g / 2`) forces `σ₁ σ₄ ≤ 2 C_S / c_g`. -/
theorem lorentzian_svd_sandwich_sigma3_lower_bound :
    (∀ {σ₁ σ₂ σ₃ σ₄ B C₂ Δ₀ : ℝ},
      0 < σ₁ → 0 < σ₄ → σ₄ ≤ σ₃ → σ₃ ≤ σ₂ → σ₂ ≤ C₂ → 0 < Δ₀ →
      Δ₀ ≤ σ₁ * σ₂ * σ₃ * σ₄ → |σ₁ * σ₄| ≤ B →
      Δ₀ / (B * C₂) ≤ σ₃ ∧ Δ₀ / (B * C₂) ≤ σ₂) ∧
    (∀ {σ₁ σ₂ σ₃ σ₄ C_S c_g : ℝ} {g1 : Fin 4 → ℝ},
      0 < σ₁ → 0 < σ₄ → σ₄ ≤ σ₃ → σ₃ ≤ σ₂ → σ₂ ≤ σ₁ → 0 < c_g →
      let σ : Fin 4 → ℝ := ![σ₁, σ₂, σ₃, σ₄]
      (∀ j : Fin 4, |σ₁ * σ j * g1 j| ≤ C_S) →
      (∃ j : Fin 4, c_g / 2 ≤ |g1 j|) →
      σ₁ * σ₄ ≤ 2 * C_S / c_g) := by
  refine ⟨?_, ?_⟩
  · intro σ₁ σ₂ σ₃ σ₄ B C₂ Δ₀ h1 h4 h43 h32 h2C hΔ hdet hB
    have h14_pos : 0 < σ₁ * σ₄ := mul_pos h1 h4
    have h14_le : σ₁ * σ₄ ≤ B := (le_abs_self _).trans hB
    have hB_pos : 0 < B := lt_of_lt_of_le h14_pos h14_le
    have h3_pos : 0 < σ₃ := lt_of_lt_of_le h4 h43
    have h2_pos : 0 < σ₂ := lt_of_lt_of_le h3_pos h32
    have hC2_pos : 0 < C₂ := lt_of_lt_of_le h2_pos h2C
    have hBC2_pos : 0 < B * C₂ := mul_pos hB_pos hC2_pos
    have hprod : Δ₀ ≤ (B * C₂) * σ₃ := by
      have hmul1 : (σ₁ * σ₄) * σ₂ ≤ B * C₂ := mul_le_mul h14_le h2C h2_pos.le hB_pos.le
      have hmul2 : ((σ₁ * σ₄) * σ₂) * σ₃ ≤ (B * C₂) * σ₃ :=
        mul_le_mul_of_nonneg_right hmul1 h3_pos.le
      linarith
    have hlb3 : Δ₀ / (B * C₂) ≤ σ₃ := (div_le_iff₀' hBC2_pos).mpr hprod
    exact ⟨hlb3, hlb3.trans h32⟩
  · intro σ₁ σ₂ σ₃ σ₄ C_S c_g g1 h1 h4 h43 h32 h21 hcg σ hCS ⟨j, hj⟩
    have hσ4_le : σ₄ ≤ σ j := by
      fin_cases j
      · show σ₄ ≤ σ₁; linarith
      · show σ₄ ≤ σ₂; linarith
      · show σ₄ ≤ σ₃; linarith
      · show σ₄ ≤ σ₄; exact le_rfl
    have hj_bound := hCS j
    have hσj_pos : 0 < σ j := lt_of_lt_of_le h4 hσ4_le
    have h1j_pos : 0 < σ₁ * σ j := mul_pos h1 hσj_pos
    rw [abs_mul, abs_of_pos h1j_pos] at hj_bound
    have hstep : (σ₁ * σ₄) * (c_g / 2) ≤ C_S := by
      have h14_nn : 0 ≤ σ₁ * σ₄ := mul_nonneg h1.le h4.le
      have hmul1 : σ₁ * σ₄ ≤ σ₁ * σ j := mul_le_mul_of_nonneg_left hσ4_le h1.le
      have hmul2 : (σ₁ * σ₄) * (c_g / 2) ≤ (σ₁ * σ j) * |g1 j| :=
        mul_le_mul hmul1 hj (by positivity) h1j_pos.le
      exact hmul2.trans hj_bound
    rw [le_div_iff₀ hcg]
    linarith

/-- **Theorem 9: Unfolded 1D Peano `σ₂, σ₃, σ₄ → 0` Rank-≤ 2 Collapse & `det = 0`.**
If a symmetric `4×4` matrix `M` satisfies `|M_{ij}| ≤ C σᵢ σⱼ` on `i, j ∈ {1, 2, 3}` with
`0 ≤ σ₁, σ₂, σ₃ ≤ ε`, then the bottom-right `3×3` block is `O(ε²)`, and any symmetric limit `M₀`
with bottom-right `3×3` block `= 0` has `det M₀ = 0`, `rank(M₀) ≤ 2`, and `5×5` block `det = 0`. -/
theorem unfolded_1d_peano_sigma2_zero_rank2_collapse :
    (∀ (M : Matrix (Fin 4) (Fin 4) ℝ) (σ : Fin 4 → ℝ) (C ε : ℝ),
      0 ≤ C → (∀ i : Fin 4, i ≠ 0 → 0 ≤ σ i ∧ σ i ≤ ε) →
      (∀ i j : Fin 4, i ≠ 0 → j ≠ 0 → |M i j| ≤ C * σ i * σ j) →
      ∀ i j : Fin 4, i ≠ 0 → j ≠ 0 → |M i j| ≤ C * ε ^ 2) ∧
    (∀ (M0 : Matrix (Fin 4) (Fin 4) ℝ),
      (∀ i j : Fin 4, M0 i j = M0 j i) →
      (∀ i j : Fin 4, i ≠ 0 → j ≠ 0 → M0 i j = 0) →
      M0.det = 0 ∧
      Module.finrank ℝ (LinearMap.range M0.mulVecLin) ≤ 2 ∧
      (∃ x y : Fin 4 → ℝ,
        (∀ α β : ℝ, (∀ i, α * x i + β * y i = 0) → α = 0 ∧ β = 0) ∧
        M0.mulVec x = 0 ∧ M0.mulVec y = 0) ∧
      (∀ (L : Fin 4 → ℝ) (d : ℝ),
        let G : Matrix (Fin 5) (Fin 5) ℝ := fun i j =>
          if hi : i.val < 4 then
            if hj : j.val < 4 then M0 ⟨i.val, hi⟩ ⟨j.val, hj⟩ else L ⟨i.val, hi⟩
          else
            if hj : j.val < 4 then L ⟨j.val, hj⟩ else d
        G.det = 0)) := by
  refine ⟨?_, ?_⟩
  · intro M σ C ε hC hσ hM i j hi hj
    have hsi := hσ i hi
    have hsj := hσ j hj
    calc |M i j| ≤ C * σ i * σ j := hM i j hi hj
      _ ≤ C * ε * ε := by
        have h1 : C * σ i ≤ C * ε := mul_le_mul_of_nonneg_left hsi.2 hC
        have h2 : 0 ≤ C * ε := mul_nonneg hC (hsi.1.trans hsi.2)
        calc C * σ i * σ j ≤ C * ε * σ j := mul_le_mul_of_nonneg_right h1 hsj.1
          _ ≤ C * ε * ε := mul_le_mul_of_nonneg_left hsj.2 h2
      _ = C * ε ^ 2 := by ring
  · intro M0 _ hzero
    have hrk : Module.finrank ℝ (LinearMap.range M0.mulVecLin) ≤ 2 := by
      let e0 : Fin 4 → ℝ := fun i => if i = 0 then 1 else 0
      let col0 : Fin 4 → ℝ := fun a => M0 a 0
      have hle : LinearMap.range M0.mulVecLin ≤ Submodule.span ℝ ({e0, col0} : Set (Fin 4 → ℝ)) := by
        rintro _ ⟨v, rfl⟩
        have hvec : M0.mulVecLin v = (M0 0 1 * v 1 + M0 0 2 * v 2 + M0 0 3 * v 3) • e0 +
            (v 0) • col0 := by
          ext a
          fin_cases a <;>
            simp [Matrix.mulVecLin_apply, Matrix.mulVec, Matrix.dotProduct,
              Fin.sum_univ_four, e0, col0]
          · ring
          · rw [hzero _ 1 (by decide) (by decide), hzero _ 2 (by decide) (by decide),
              hzero _ 3 (by decide) (by decide)]; ring
          · rw [hzero _ 1 (by decide) (by decide), hzero _ 2 (by decide) (by decide),
              hzero _ 3 (by decide) (by decide)]; ring
          · rw [hzero _ 1 (by decide) (by decide), hzero _ 2 (by decide) (by decide),
              hzero _ 3 (by decide) (by decide)]; ring
        rw [hvec]
        exact Submodule.add_mem _
          (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
          (Submodule.smul_mem _ _ (Submodule.subset_span (by simp)))
      have hfin1 := Submodule.finrank_mono hle
      have hfin2 : Module.finrank ℝ (Submodule.span ℝ ({e0, col0} : Set (Fin 4 → ℝ))) ≤
          ({e0, col0} : Set (Fin 4 → ℝ)).toFinset.card := by
        simpa [Set.coe_toFinset] using
          (finrank_span_le_card (R := ℝ) (s := ({e0, col0} : Set (Fin 4 → ℝ))))
      have hcard : ({e0, col0} : Set (Fin 4 → ℝ)).toFinset.card ≤ 2 := by
        simpa using Finset.card_le_two (a := e0) (b := col0)
      exact hfin1.trans (hfin2.trans hcard)
    obtain ⟨x, y, hlin, hx, hy⟩ := exists_two_indep_ker_of_finrank_le_two M0 hrk
    have hx0 : x ≠ 0 := by
      intro hxz
      have h10 := hlin 1 0 (fun i => by simp [hxz])
      norm_num at h10
    have hdet4 : M0.det = 0 := by
      rw [← Matrix.exists_mulVec_eq_zero_iff]
      exact ⟨x, hx0, hx⟩
    refine ⟨hdet4, hrk, ⟨x, y, hlin, hx, hy⟩, ?_⟩
    intro L d
    exact rw1ppr5_rank_le2_block_det_zero M0 L d x y hx hy hlin

private lemma matrix4_ext {M N : Matrix (Fin 4) (Fin 4) ℝ}
    (h00 : M 0 0 = N 0 0) (h01 : M 0 1 = N 0 1) (h02 : M 0 2 = N 0 2) (h03 : M 0 3 = N 0 3)
    (h10 : M 1 0 = N 1 0) (h11 : M 1 1 = N 1 1) (h12 : M 1 2 = N 1 2) (h13 : M 1 3 = N 1 3)
    (h20 : M 2 0 = N 2 0) (h21 : M 2 1 = N 2 1) (h22 : M 2 2 = N 2 2) (h23 : M 2 3 = N 2 3)
    (h30 : M 3 0 = N 3 0) (h31 : M 3 1 = N 3 1) (h32 : M 3 2 = N 3 2) (h33 : M 3 3 = N 3 3) :
    M = N := by
  ext i j
  fin_cases i <;> fin_cases j
  · exact h00
  · exact h01
  · exact h02
  · exact h03
  · exact h10
  · exact h11
  · exact h12
  · exact h13
  · exact h20
  · exact h21
  · exact h22
  · exact h23
  · exact h30
  · exact h31
  · exact h32
  · exact h33

private lemma folded_sheet_U_orth (r : ℝ) (hr2 : r ^ 2 = 1 / 2) :
    let U : Matrix (Fin 4) (Fin 4) ℝ :=
      !![r, 0, 0, r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0]
    Uᵀ * U = 1 := by
  intro U
  have hentry : ∀ i j : Fin 4, (Uᵀ * U) i j =
      U 0 i * U 0 j + U 1 i * U 1 j + U 2 i * U 2 j + U 3 i * U 3 j := by
    intro i j
    rw [Matrix.mul_apply, Fin.sum_univ_four]
    simp only [Matrix.transpose_apply]
  have hv0 : ((0 : Fin 4) : ℕ) = 0 := rfl
  have hv1 : ((1 : Fin 4) : ℕ) = 1 := rfl
  have hv2 : ((2 : Fin 4) : ℕ) = 2 := rfl
  have hv3 : ((3 : Fin 4) : ℕ) = 3 := rfl
  have hU00 : U 0 0 = r := rfl
  have hU01 : U 0 1 = 0 := rfl
  have hU02 : U 0 2 = 0 := rfl
  have hU03 : U 0 3 = r := rfl
  have hU10 : U 1 0 = r := rfl
  have hU11 : U 1 1 = 0 := rfl
  have hU12 : U 1 2 = 0 := rfl
  have hU13 : U 1 3 = -r := rfl
  have hU20 : U 2 0 = 0 := rfl
  have hU21 : U 2 1 = 1 := rfl
  have hU22 : U 2 2 = 0 := rfl
  have hU23 : U 2 3 = 0 := rfl
  have hU30 : U 3 0 = 0 := rfl
  have hU31 : U 3 1 = 0 := rfl
  have hU32 : U 3 2 = 1 := rfl
  have hU33 : U 3 3 = 0 := rfl
  apply matrix4_ext <;>
    simp only [hentry, hU00, hU01, hU02, hU03, hU10, hU11, hU12, hU13,
      hU20, hU21, hU22, hU23, hU30, hU31, hU32, hU33,
      Matrix.one_apply, Fin.ext_iff, hv0, hv1, hv2, hv3] <;>
    (try norm_num) <;>
    (try linear_combination 2 * hr2)

private lemma folded_sheet_g_null (r : ℝ) (hr2 : r ^ 2 = 1 / 2) :
    let U : Matrix (Fin 4) (Fin 4) ℝ :=
      !![r, 0, 0, r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0]
    let η : Matrix (Fin 4) (Fin 4) ℝ := Matrix.diagonal ![-1, 1, 1, 1]
    Uᵀ * η * U = !![0, 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0] := by
  intro U η
  let G : Matrix (Fin 4) (Fin 4) ℝ := !![0, 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0]
  change Uᵀ * η * U = G
  have hU00 : U 0 0 = r := rfl
  have hU01 : U 0 1 = 0 := rfl
  have hU02 : U 0 2 = 0 := rfl
  have hU03 : U 0 3 = r := rfl
  have hU10 : U 1 0 = r := rfl
  have hU11 : U 1 1 = 0 := rfl
  have hU12 : U 1 2 = 0 := rfl
  have hU13 : U 1 3 = -r := rfl
  have hU20 : U 2 0 = 0 := rfl
  have hU21 : U 2 1 = 1 := rfl
  have hU22 : U 2 2 = 0 := rfl
  have hU23 : U 2 3 = 0 := rfl
  have hU30 : U 3 0 = 0 := rfl
  have hU31 : U 3 1 = 0 := rfl
  have hU32 : U 3 2 = 1 := rfl
  have hU33 : U 3 3 = 0 := rfl
  have hd0 : (![-1, (1 : ℝ), 1, 1] : Fin 4 → ℝ) 0 = -1 := rfl
  have hd1 : (![-1, (1 : ℝ), 1, 1] : Fin 4 → ℝ) 1 = 1 := rfl
  have hd2 : (![-1, (1 : ℝ), 1, 1] : Fin 4 → ℝ) 2 = 1 := rfl
  have hd3 : (![-1, (1 : ℝ), 1, 1] : Fin 4 → ℝ) 3 = 1 := rfl
  have hηU : η * U = !![-r, 0, 0, -r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0] := by
    apply matrix4_ext <;>
      (dsimp only [η];
        rw [Matrix.diagonal_mul];
        simp only [hd0, hd1, hd2, hd3, hU00, hU01, hU02, hU03, hU10, hU11, hU12, hU13,
          hU20, hU21, hU22, hU23, hU30, hU31, hU32, hU33,
          neg_mul, one_mul, mul_zero, mul_neg, neg_neg];
        try rfl)
  rw [Matrix.mul_assoc, hηU]
  let HU : Matrix (Fin 4) (Fin 4) ℝ := !![-r, 0, 0, -r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0]
  change Uᵀ * HU = G
  have hHU00 : HU 0 0 = -r := rfl
  have hHU01 : HU 0 1 = 0 := rfl
  have hHU02 : HU 0 2 = 0 := rfl
  have hHU03 : HU 0 3 = -r := rfl
  have hHU10 : HU 1 0 = r := rfl
  have hHU11 : HU 1 1 = 0 := rfl
  have hHU12 : HU 1 2 = 0 := rfl
  have hHU13 : HU 1 3 = -r := rfl
  have hHU20 : HU 2 0 = 0 := rfl
  have hHU21 : HU 2 1 = 1 := rfl
  have hHU22 : HU 2 2 = 0 := rfl
  have hHU23 : HU 2 3 = 0 := rfl
  have hHU30 : HU 3 0 = 0 := rfl
  have hHU31 : HU 3 1 = 0 := rfl
  have hHU32 : HU 3 2 = 1 := rfl
  have hHU33 : HU 3 3 = 0 := rfl
  have hG00 : G 0 0 = 0 := rfl
  have hG01 : G 0 1 = 0 := rfl
  have hG02 : G 0 2 = 0 := rfl
  have hG03 : G 0 3 = -1 := rfl
  have hG10 : G 1 0 = 0 := rfl
  have hG11 : G 1 1 = 1 := rfl
  have hG12 : G 1 2 = 0 := rfl
  have hG13 : G 1 3 = 0 := rfl
  have hG20 : G 2 0 = 0 := rfl
  have hG21 : G 2 1 = 0 := rfl
  have hG22 : G 2 2 = 1 := rfl
  have hG23 : G 2 3 = 0 := rfl
  have hG30 : G 3 0 = -1 := rfl
  have hG31 : G 3 1 = 0 := rfl
  have hG32 : G 3 2 = 0 := rfl
  have hG33 : G 3 3 = 0 := rfl
  have hentry : ∀ i j : Fin 4, (Uᵀ * HU) i j =
      U 0 i * HU 0 j + U 1 i * HU 1 j + U 2 i * HU 2 j + U 3 i * HU 3 j := by
    intro i j
    rw [Matrix.mul_apply, Fin.sum_univ_four]
    simp only [Matrix.transpose_apply]
  apply matrix4_ext <;>
    simp only [hentry, hU00, hU01, hU02, hU03, hU10, hU11, hU12, hU13,
      hU20, hU21, hU22, hU23, hU30, hU31, hU32, hU33,
      hHU00, hHU01, hHU02, hHU03, hHU10, hHU11, hHU12, hHU13,
      hHU20, hHU21, hHU22, hHU23, hHU30, hHU31, hHU32, hHU33,
      hG00, hG01, hG02, hG03, hG10, hG11, hG12, hG13,
      hG20, hG21, hG22, hG23, hG30, hG31, hG32, hG33] <;>
    (try norm_num) <;>
    (try linear_combination -2 * hr2)

private lemma folded_sheet_conj_D (a b : ℝ) (hab : a * b = 1) :
    let D := Matrix.diagonal ![a, (1 : ℝ), 1, b]
    let G := !![(0 : ℝ), 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0]
    D * G * D = G := by
  intro D G
  have hd0 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 0 = a := rfl
  have hd1 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 1 = 1 := rfl
  have hd2 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 2 = 1 := rfl
  have hd3 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 3 = b := rfl
  have hG00 : G 0 0 = 0 := rfl
  have hG01 : G 0 1 = 0 := rfl
  have hG02 : G 0 2 = 0 := rfl
  have hG03 : G 0 3 = -1 := rfl
  have hG10 : G 1 0 = 0 := rfl
  have hG11 : G 1 1 = 1 := rfl
  have hG12 : G 1 2 = 0 := rfl
  have hG13 : G 1 3 = 0 := rfl
  have hG20 : G 2 0 = 0 := rfl
  have hG21 : G 2 1 = 0 := rfl
  have hG22 : G 2 2 = 1 := rfl
  have hG23 : G 2 3 = 0 := rfl
  have hG30 : G 3 0 = -1 := rfl
  have hG31 : G 3 1 = 0 := rfl
  have hG32 : G 3 2 = 0 := rfl
  have hG33 : G 3 3 = 0 := rfl
  have hGD : G * D = !![(0 : ℝ), 0, 0, -b; 0, 1, 0, 0; 0, 0, 1, 0; -a, 0, 0, 0] := by
    apply matrix4_ext <;>
      (dsimp only [D];
        rw [Matrix.mul_diagonal];
        simp only [hG00, hG01, hG02, hG03, hG10, hG11, hG12, hG13,
          hG20, hG21, hG22, hG23, hG30, hG31, hG32, hG33,
          hd0, hd1, hd2, hd3, zero_mul, mul_one, mul_zero, neg_mul, one_mul];
        try rfl)
  rw [Matrix.mul_assoc, hGD]
  let GD : Matrix (Fin 4) (Fin 4) ℝ := !![(0 : ℝ), 0, 0, -b; 0, 1, 0, 0; 0, 0, 1, 0; -a, 0, 0, 0]
  change D * GD = G
  have hGD00 : GD 0 0 = 0 := rfl
  have hGD01 : GD 0 1 = 0 := rfl
  have hGD02 : GD 0 2 = 0 := rfl
  have hGD03 : GD 0 3 = -b := rfl
  have hGD10 : GD 1 0 = 0 := rfl
  have hGD11 : GD 1 1 = 1 := rfl
  have hGD12 : GD 1 2 = 0 := rfl
  have hGD13 : GD 1 3 = 0 := rfl
  have hGD20 : GD 2 0 = 0 := rfl
  have hGD21 : GD 2 1 = 0 := rfl
  have hGD22 : GD 2 2 = 1 := rfl
  have hGD23 : GD 2 3 = 0 := rfl
  have hGD30 : GD 3 0 = -a := rfl
  have hGD31 : GD 3 1 = 0 := rfl
  have hGD32 : GD 3 2 = 0 := rfl
  have hGD33 : GD 3 3 = 0 := rfl
  apply matrix4_ext <;>
    (dsimp only [D];
      rw [Matrix.diagonal_mul];
      simp only [hd0, hd1, hd2, hd3,
        hGD00, hGD01, hGD02, hGD03, hGD10, hGD11, hGD12, hGD13,
        hGD20, hGD21, hGD22, hGD23, hGD30, hGD31, hGD32, hGD33,
        hG00, hG01, hG02, hG03, hG10, hG11, hG12, hG13,
        hG20, hG21, hG22, hG23, hG30, hG31, hG32, hG33,
        mul_zero, mul_one, one_mul, mul_neg]) <;>
    (try linear_combination -hab)

private lemma folded_sheet_diag_inv (a b : ℝ) (hab : a * b = 1) :
    Matrix.diagonal ![b, (1 : ℝ), 1, a] * Matrix.diagonal ![a, (1 : ℝ), 1, b] = 1 := by
  have hc0 : (![b, (1 : ℝ), 1, a] : Fin 4 → ℝ) 0 = b := rfl
  have hc1 : (![b, (1 : ℝ), 1, a] : Fin 4 → ℝ) 1 = 1 := rfl
  have hc2 : (![b, (1 : ℝ), 1, a] : Fin 4 → ℝ) 2 = 1 := rfl
  have hc3 : (![b, (1 : ℝ), 1, a] : Fin 4 → ℝ) 3 = a := rfl
  have hd0 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 0 = a := rfl
  have hd1 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 1 = 1 := rfl
  have hd2 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 2 = 1 := rfl
  have hd3 : (![a, (1 : ℝ), 1, b] : Fin 4 → ℝ) 3 = b := rfl
  apply matrix4_ext <;>
    (rw [Matrix.mul_diagonal];
      first
      | (rw [Matrix.diagonal_apply_eq, Matrix.one_apply_eq];
          simp only [hc0, hc1, hc2, hc3, hd0, hd1, hd2, hd3];
          norm_num;
          try linear_combination hab)
      | (rw [Matrix.diagonal_apply_ne _ (by decide), zero_mul, Matrix.one_apply_ne (by decide)]))

private lemma folded_sheet_U_det (r : ℝ) (hr2 : r ^ 2 = 1 / 2) :
    (!![r, 0, 0, r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0] : Matrix (Fin 4) (Fin 4) ℝ).det = -1 := by
  let U : Matrix (Fin 4) (Fin 4) ℝ := !![r, 0, 0, r; r, 0, 0, -r; 0, 1, 0, 0; 0, 0, 1, 0]
  change U.det = -1
  rw [Matrix.det_succ_row _ 0, Fin.sum_univ_four]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply]
  have hsa : ∀ j : Fin 4, ∀ k : Fin 3, j.succAbove k = match j, k with
      | 0, 0 => 1 | 0, 1 => 2 | 0, 2 => 3
      | 1, 0 => 0 | 1, 1 => 2 | 1, 2 => 3
      | 2, 0 => 0 | 2, 1 => 1 | 2, 2 => 3
      | 3, 0 => 0 | 3, 1 => 1 | 3, 2 => 2 := by
    intro j k; fin_cases j <;> fin_cases k <;> rfl
  simp only [hsa]
  have hv0 : ((0 : Fin 4) : ℕ) = 0 := rfl
  have hv1 : ((1 : Fin 4) : ℕ) = 1 := rfl
  have hv2 : ((2 : Fin 4) : ℕ) = 2 := rfl
  have hv3 : ((3 : Fin 4) : ℕ) = 3 := rfl
  have hU00 : U 0 0 = r := rfl
  have hU01 : U 0 1 = 0 := rfl
  have hU02 : U 0 2 = 0 := rfl
  have hU03 : U 0 3 = r := rfl
  have hU10 : U 1 0 = r := rfl
  have hU11 : U 1 1 = 0 := rfl
  have hU12 : U 1 2 = 0 := rfl
  have hU13 : U 1 3 = -r := rfl
  have hU20 : U 2 0 = 0 := rfl
  have hU21 : U 2 1 = 1 := rfl
  have hU22 : U 2 2 = 0 := rfl
  have hU23 : U 2 3 = 0 := rfl
  have hU30 : U 3 0 = 0 := rfl
  have hU31 : U 3 1 = 0 := rfl
  have hU32 : U 3 2 = 1 := rfl
  have hU33 : U 3 3 = 0 := rfl
  rw [hv0, hv1, hv2, hv3, hU00, hU01, hU02, hU03, hU10, hU11, hU12, hU13,
      hU20, hU21, hU22, hU23, hU30, hU31, hU32, hU33]
  norm_num
  linear_combination -2 * hr2

private lemma folded_sheet_g_det :
    (!![(0 : ℝ), 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0] : Matrix (Fin 4) (Fin 4) ℝ).det = -1 := by
  let G : Matrix (Fin 4) (Fin 4) ℝ := !![(0 : ℝ), 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0]
  change G.det = -1
  rw [Matrix.det_succ_row _ 0, Fin.sum_univ_four]
  simp only [Matrix.det_fin_three, Matrix.submatrix_apply]
  have hsa : ∀ j : Fin 4, ∀ k : Fin 3, j.succAbove k = match j, k with
      | 0, 0 => 1 | 0, 1 => 2 | 0, 2 => 3
      | 1, 0 => 0 | 1, 1 => 2 | 1, 2 => 3
      | 2, 0 => 0 | 2, 1 => 1 | 2, 2 => 3
      | 3, 0 => 0 | 3, 1 => 1 | 3, 2 => 2 := by
    intro j k; fin_cases j <;> fin_cases k <;> rfl
  simp only [hsa]
  have hv0 : ((0 : Fin 4) : ℕ) = 0 := rfl
  have hv1 : ((1 : Fin 4) : ℕ) = 1 := rfl
  have hv2 : ((2 : Fin 4) : ℕ) = 2 := rfl
  have hv3 : ((3 : Fin 4) : ℕ) = 3 := rfl
  have hG00 : G 0 0 = 0 := rfl
  have hG01 : G 0 1 = 0 := rfl
  have hG02 : G 0 2 = 0 := rfl
  have hG03 : G 0 3 = -1 := rfl
  have hG10 : G 1 0 = 0 := rfl
  have hG11 : G 1 1 = 1 := rfl
  have hG12 : G 1 2 = 0 := rfl
  have hG13 : G 1 3 = 0 := rfl
  have hG20 : G 2 0 = 0 := rfl
  have hG21 : G 2 1 = 0 := rfl
  have hG22 : G 2 2 = 1 := rfl
  have hG23 : G 2 3 = 0 := rfl
  have hG30 : G 3 0 = -1 := rfl
  have hG31 : G 3 1 = 0 := rfl
  have hG32 : G 3 2 = 0 := rfl
  have hG33 : G 3 3 = 0 := rfl
  rw [hv0, hv1, hv2, hv3, hG00, hG01, hG02, hG03, hG10, hG11, hG12, hG13,
      hG20, hG21, hG22, hG23, hG30, hG31, hG32, hG33]
  norm_num

private lemma folded_sheet_adjD (a b : ℝ) :
    (Matrix.adjugate (Matrix.diagonal ![a, (1 : ℝ), 1, b])) 3 3 = a := by
  let D := Matrix.diagonal ![a, (1 : ℝ), 1, b]
  change D.adjugate 3 3 = a
  rw [Matrix.adjugate_apply, Matrix.det_succ_row _ 3]
  have hrow : ∀ j : Fin 4, j ≠ 3 →
      (-1 : ℝ) ^ ((3 : Fin 4) + j : ℕ) * (D.updateRow 3 (Pi.single 3 1) 3 j) *
        Matrix.det ((D.updateRow 3 (Pi.single 3 1)).submatrix (3 : Fin 4).succAbove j.succAbove) = 0 := by
    intro j hj
    rw [Matrix.updateRow_self, Pi.single_eq_of_ne hj, mul_zero, zero_mul]
  rw [Finset.sum_eq_single 3 (fun j _ hj => hrow j hj) (fun h => absurd (Finset.mem_univ 3) h),
    Matrix.updateRow_self, Pi.single_eq_same, mul_one]
  have hsub : (D.updateRow 3 (Pi.single 3 1)).submatrix (3 : Fin 4).succAbove (3 : Fin 4).succAbove =
      D.submatrix (3 : Fin 4).succAbove (3 : Fin 4).succAbove := by
    ext r c
    simp only [Matrix.submatrix_apply, Matrix.updateRow_apply, Fin.succAbove_ne, ↓reduceIte]
  rw [hsub, Matrix.det_fin_three]
  have h0 : (3 : Fin 4).succAbove 0 = 0 := rfl
  have h1 : (3 : Fin 4).succAbove 1 = 1 := rfl
  have h2 : (3 : Fin 4).succAbove 2 = 2 := rfl
  simp only [Matrix.submatrix_apply, h0, h1, h2]
  have hd00 : D 0 0 = a := rfl
  have hd01 : D 0 1 = 0 := rfl
  have hd02 : D 0 2 = 0 := rfl
  have hd10 : D 1 0 = 0 := rfl
  have hd11 : D 1 1 = 1 := rfl
  have hd12 : D 1 2 = 0 := rfl
  have hd20 : D 2 0 = 0 := rfl
  have hd21 : D 2 1 = 0 := rfl
  have hd22 : D 2 2 = 1 := rfl
  rw [hd00, hd01, hd02, hd10, hd11, hd12, hd20, hd21, hd22]
  norm_num

/-- **Theorem 10: Folded 3D Sheet SVD Sharpness Witness (`σ₂ = σ₃ = 1`, `det S = -1`, Cofactor `t^(-(4k+1))`).**
With null-rotated orthogonal basis `U_null` (columns `(N, E₂, E₃, N̄)`), diagonal scaling
`D_t = diag(t^(-(4k+1)), 1, 1, t^(4k+1))`, and `Ŵ = U_null D_t`:
- `U_nullᵀ U_null = I₄` and `g_null = U_nullᵀ η U_null` satisfies `g_null(N,N) = g_null(N̄,N̄) = 0`,
  `g_null(N,N̄) = -1`, `g_null(E₂,E₂) = g_null(E₃,E₃) = 1`;
- Middle singular values equal `1`, `det Ŵ = -1` (`|det Ŵ| = 1`);
- `S = Ŵᵀ η Ŵ = g_null` is identically bounded (`t`-independent, `det S = -1`);
- Cofactor entries explode as `(adj D_t)₃₃ = t^(-(4k+1))` and `|(adj Ŵ)₃₀| = t^(-(4k+1)) / √2`,
  proving SVD + Witt cap is blind to codimension-1 folded sheets. -/
theorem folded_3d_sheet_svd_sigma23_unit_sharpness_witness (k t : ℝ) (ht : 0 < t) :
    let r : ℝ := 1 / Real.sqrt 2
    let U_null : Matrix (Fin 4) (Fin 4) ℝ :=
      !![r, 0, 0, r;
         r, 0, 0, -r;
         0, 1, 0, 0;
         0, 0, 1, 0]
    let η : Matrix (Fin 4) (Fin 4) ℝ := Matrix.diagonal ![-1, 1, 1, 1]
    let D_t : Matrix (Fin 4) (Fin 4) ℝ := Matrix.diagonal ![t ^ (-(4 * k + 1)), 1, 1, t ^ (4 * k + 1)]
    let W_hat : Matrix (Fin 4) (Fin 4) ℝ := U_null * D_t
    let g_null : Matrix (Fin 4) (Fin 4) ℝ := U_nullᵀ * η * U_null
    U_nullᵀ * U_null = 1 ∧
    (g_null 0 0 = 0 ∧ g_null 3 3 = 0 ∧ g_null 0 3 = -1 ∧ g_null 3 0 = -1 ∧
      g_null 1 1 = 1 ∧ g_null 2 2 = 1) ∧
    (D_t 1 1 = 1 ∧ D_t 2 2 = 1) ∧
    (W_hat.det = -1 ∧ |W_hat.det| = 1) ∧
    (W_hatᵀ * η * W_hat = g_null ∧ (W_hatᵀ * η * W_hat).det = -1) ∧
    ((Matrix.adjugate D_t) 3 3 = t ^ (-(4 * k + 1)) ∧
      |(Matrix.adjugate W_hat) 3 0| = t ^ (-(4 * k + 1)) / Real.sqrt 2) := by
  intro r U_null η D_t W_hat g_null
  have hr2 : r ^ 2 = 1 / 2 := by
    dsimp only [r]
    rw [div_pow, one_pow, Real.sq_sqrt (by norm_num)]
  have hpow_1 : t ^ (-(4 * k + 1)) * t ^ (4 * k + 1) = 1 := by
    rw [← Real.rpow_add ht, neg_add_cancel, Real.rpow_zero]
  have hU_orth : U_nullᵀ * U_null = 1 := folded_sheet_U_orth r hr2
  have hg_null_mat : g_null = !![0, 0, 0, -1; 0, 1, 0, 0; 0, 0, 1, 0; -1, 0, 0, 0] :=
    folded_sheet_g_null r hr2
  have hg_null_entries :
      g_null 0 0 = 0 ∧ g_null 3 3 = 0 ∧ g_null 0 3 = -1 ∧ g_null 3 0 = -1 ∧
      g_null 1 1 = 1 ∧ g_null 2 2 = 1 := by
    rw [hg_null_mat]
    refine ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  have hU_det : U_null.det = -1 := folded_sheet_U_det r hr2
  have hD_det : D_t.det = 1 := by
    dsimp only [D_t]
    rw [Matrix.det_diagonal, Fin.prod_univ_four]
    have h0 : (![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)] : Fin 4 → ℝ) 0 = t ^ (-(4 * k + 1)) := rfl
    have h1 : (![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)] : Fin 4 → ℝ) 1 = 1 := rfl
    have h2 : (![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)] : Fin 4 → ℝ) 2 = 1 := rfl
    have h3 : (![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)] : Fin 4 → ℝ) 3 = t ^ (4 * k + 1) := rfl
    rw [h0, h1, h2, h3]
    calc t ^ (-(4 * k + 1)) * 1 * 1 * t ^ (4 * k + 1)
        = t ^ (-(4 * k + 1)) * t ^ (4 * k + 1) := by ring
      _ = 1 := hpow_1
  have hW_det : W_hat.det = -1 := by
    dsimp only [W_hat]
    rw [Matrix.det_mul, hU_det, hD_det, mul_one]
  have hS_eq : W_hatᵀ * η * W_hat = g_null := by
    have hD_sym : D_tᵀ = D_t := Matrix.diagonal_transpose _
    have hconj : W_hatᵀ * η * W_hat = D_t * g_null * D_t := by
      dsimp only [W_hat, g_null]
      rw [Matrix.transpose_mul, hD_sym]
      simp only [Matrix.mul_assoc]
    rw [hconj, hg_null_mat]
    exact folded_sheet_conj_D (t ^ (-(4 * k + 1))) (t ^ (4 * k + 1)) hpow_1
  have hg_det : g_null.det = -1 := by
    rw [hg_null_mat]; exact folded_sheet_g_det
  have hadjD : (Matrix.adjugate D_t) 3 3 = t ^ (-(4 * k + 1)) :=
    folded_sheet_adjD (t ^ (-(4 * k + 1))) (t ^ (4 * k + 1))
  have hadjW : |(Matrix.adjugate W_hat) 3 0| = t ^ (-(4 * k + 1)) / Real.sqrt 2 := by
    let invW : Matrix (Fin 4) (Fin 4) ℝ :=
      Matrix.diagonal ![t ^ (4 * k + 1), 1, 1, t ^ (-(4 * k + 1))] * U_nullᵀ
    have hinvW : invW * W_hat = 1 := by
      have hD_inv : Matrix.diagonal ![t ^ (4 * k + 1), 1, 1, t ^ (-(4 * k + 1))] * D_t = 1 :=
        folded_sheet_diag_inv (t ^ (-(4 * k + 1))) (t ^ (4 * k + 1)) hpow_1
      dsimp only [invW, W_hat]
      calc Matrix.diagonal ![t ^ (4 * k + 1), 1, 1, t ^ (-(4 * k + 1))] * U_nullᵀ * (U_null * D_t)
          = Matrix.diagonal ![t ^ (4 * k + 1), 1, 1, t ^ (-(4 * k + 1))] * (U_nullᵀ * U_null) * D_t := by
            simp only [Matrix.mul_assoc]
        _ = 1 := by rw [hU_orth, Matrix.mul_one, hD_inv]
    have hadj_eq : Matrix.adjugate W_hat = (-1 : ℝ) • invW := by
      have h1 : Matrix.adjugate W_hat * W_hat = (-1 : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℝ) := by
        rw [Matrix.adjugate_mul, hW_det]
      calc Matrix.adjugate W_hat
          = Matrix.adjugate W_hat * 1 := (Matrix.mul_one _).symm
        _ = Matrix.adjugate W_hat * (W_hat * invW) := by
            have hW_inv : W_hat * invW = 1 := mul_eq_one_comm.mp hinvW
            rw [hW_inv]
        _ = (Matrix.adjugate W_hat * W_hat) * invW := (Matrix.mul_assoc _ _ _).symm
        _ = ((-1 : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℝ)) * invW := by rw [h1]
        _ = (-1 : ℝ) • invW := by simp
    have hent30 : (Matrix.adjugate W_hat) 3 0 = -(r * t ^ (-(4 * k + 1))) := by
      rw [hadj_eq]
      dsimp only [invW]
      rw [Matrix.smul_apply, smul_eq_mul, Matrix.mul_apply, Fin.sum_univ_four]
      have hU03 : U_null 0 3 = r := rfl
      have hU00 : U_null 0 0 = r := rfl
      have hU01 : U_null 0 1 = 0 := rfl
      have hU02 : U_null 0 2 = 0 := rfl
      have hdi0 : Matrix.diagonal ![t ^ (4 * k + 1), (1 : ℝ), 1, t ^ (-(4 * k + 1))] 3 0 = 0 := rfl
      have hdi1 : Matrix.diagonal ![t ^ (4 * k + 1), (1 : ℝ), 1, t ^ (-(4 * k + 1))] 3 1 = 0 := rfl
      have hdi2 : Matrix.diagonal ![t ^ (4 * k + 1), (1 : ℝ), 1, t ^ (-(4 * k + 1))] 3 2 = 0 := rfl
      have hdi3 : Matrix.diagonal ![t ^ (4 * k + 1), (1 : ℝ), 1, t ^ (-(4 * k + 1))] 3 3 = t ^ (-(4 * k + 1)) := rfl
      simp only [Matrix.transpose_apply]
      rw [hU00, hU01, hU02, hU03, hdi0, hdi1, hdi2, hdi3]
      ring
    rw [hent30, abs_neg, abs_mul, abs_of_pos (by dsimp only [r]; positivity),
      abs_of_pos (Real.rpow_pos_of_pos ht _)]
    dsimp only [r]
    ring
  refine ⟨hU_orth, hg_null_entries, ⟨rfl, rfl⟩, ⟨hW_det, by rw [hW_det]; norm_num⟩,
    ⟨hS_eq, by rw [hS_eq, hg_det]⟩, ⟨hadjD, hadjW⟩⟩

/-! ## Part III: Subleading Curved-ODE Remainder Stability & Master Bridge -/

/-- **Theorem 11: Subleading Curved-ODE Remainder Determinant & Volume-Collapse Stability.**
When a curved-base ODE introduces a subleading remainder `r(u)` with `|r| ≤ 1/2`
(`1/2 ≤ 1 + r ≤ 3/2`) giving `C'_eff = C' √(1 + r)` and warped volume factor `(1 + r) u^(4α₀)`:
1. `C'_eff^8 = C'^8 (1 + r)^4 ∈ [(1/2)^4 C'^8, (3/2)^4 C'^8]`;
2. Absorbing `(1 + r)^2` into `Ŵ_eff` preserves `|det Ŵ_eff| ≥ (1/2)^2 Δ₀` whenever `|det Ŵ| ≥ Δ₀`,
   while `δ_G ≤ C'_eff^8 (det Ŵ)^2 |det g|` preserves `(det Ŵ)^2 ≥ (2/3)^4 (δ_G / (C'^8 C_g))`;
3. `O(t^(4k))` volume collapse and finite-volume lower bounds survive intact up to explicit
   constants `(3/2)^4` and `(2/3)^4` (`(3/2)^4 Λ₀ |Q| t^(4k) → 0` as `t → 0⁺`). -/
theorem subleading_curved_ode_remainder_det_and_volume_stability
    {C' r Δ₀ δ_G C_g V₀ Λ₀ volQ k : ℝ} (hr : |r| ≤ 1 / 2) :
    let C'_eff := C' * Real.sqrt (1 + r)
    (1 / 2 ≤ 1 + r ∧ 1 + r ≤ 3 / 2) ∧
    (C'_eff ^ 2 = C' ^ 2 * (1 + r) ∧
      C'_eff ^ 8 = C' ^ 8 * (1 + r) ^ 4 ∧
      (1 / 2) ^ 4 * C' ^ 8 ≤ C'_eff ^ 8 ∧
      C'_eff ^ 8 ≤ (3 / 2) ^ 4 * C' ^ 8) ∧
    (∀ detW : ℝ, 0 ≤ Δ₀ → Δ₀ ≤ |detW| → (1 / 2) ^ 2 * Δ₀ ≤ |(1 + r) ^ 2 * detW|) ∧
    (∀ detW det_g : ℝ, 0 < C' → 0 < δ_G → 0 < C_g → |det_g| ≤ C_g →
      δ_G ≤ C'_eff ^ 8 * detW ^ 2 * |det_g| →
      (2 / 3) ^ 4 * (δ_G / (C' ^ 8 * C_g)) ≤ detW ^ 2 ∧
      (2 / 3) ^ 2 * Real.sqrt (δ_G / (C' ^ 8 * C_g)) ≤ |detW|) ∧
    (∀ t : ℝ, 0 ≤ Λ₀ → 0 ≤ volQ → 0 < t →
      (1 + r) ^ 4 * (Λ₀ * volQ * t ^ (4 * k)) ≤ (3 / 2) ^ 4 * (Λ₀ * volQ * t ^ (4 * k)) ∧
      (1 + r) * (Λ₀ * volQ * t ^ (4 * k)) ≤ (3 / 2) * (Λ₀ * volQ * t ^ (4 * k))) ∧
    (0 ≤ V₀ → (2 / 3) ^ 4 * V₀ ≤ V₀ / (1 + r) ^ 4 ∧ (2 / 3) * V₀ ≤ V₀ / (1 + r)) ∧
    (0 < k → Filter.Tendsto (fun t : ℝ => (3 / 2) ^ 4 * (Λ₀ * volQ * t ^ (4 * k)))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0)) := by
  intro C'_eff
  have hlo : 1 / 2 ≤ 1 + r := by linarith [(abs_le.mp hr).1]
  have hhi : 1 + r ≤ 3 / 2 := by linarith [(abs_le.mp hr).2]
  have h1r_pos : 0 < 1 + r := by linarith
  have hC2 : C'_eff ^ 2 = C' ^ 2 * (1 + r) := by
    dsimp only [C'_eff]
    rw [mul_pow, Real.sq_sqrt h1r_pos.le]
  have hC8 : C'_eff ^ 8 = C' ^ 8 * (1 + r) ^ 4 := by
    calc C'_eff ^ 8 = (C'_eff ^ 2) ^ 4 := by ring
      _ = (C' ^ 2 * (1 + r)) ^ 4 := by rw [hC2]
      _ = C' ^ 8 * (1 + r) ^ 4 := by ring
  have hpow4_lo : (1 / 2 : ℝ) ^ 4 ≤ (1 + r) ^ 4 := pow_le_pow_left₀ (by norm_num) hlo 4
  have hpow4_hi : (1 + r) ^ 4 ≤ (3 / 2 : ℝ) ^ 4 := pow_le_pow_left₀ h1r_pos.le hhi 4
  have hC8_nn : 0 ≤ C' ^ 8 := by positivity
  refine ⟨⟨hlo, hhi⟩, ⟨hC2, hC8, ?_, ?_⟩, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hC8]; calc (1 / 2 : ℝ) ^ 4 * C' ^ 8 ≤ (1 + r) ^ 4 * C' ^ 8 := mul_le_mul_of_nonneg_right hpow4_lo hC8_nn
      _ = C' ^ 8 * (1 + r) ^ 4 := by ring
  · rw [hC8]; calc C' ^ 8 * (1 + r) ^ 4 = (1 + r) ^ 4 * C' ^ 8 := by ring
      _ ≤ (3 / 2 : ℝ) ^ 4 * C' ^ 8 := mul_le_mul_of_nonneg_right hpow4_hi hC8_nn
  · intro detW hΔ0 hΔ
    have h2 : (1 / 2 : ℝ) ^ 2 ≤ (1 + r) ^ 2 := pow_le_pow_left₀ (by norm_num) hlo 2
    rw [abs_mul, abs_of_nonneg (sq_nonneg _)]
    calc (1 / 2 : ℝ) ^ 2 * Δ₀ ≤ (1 + r) ^ 2 * Δ₀ := mul_le_mul_of_nonneg_right h2 hΔ0
      _ ≤ (1 + r) ^ 2 * |detW| := mul_le_mul_of_nonneg_left hΔ (sq_nonneg _)
  · intro detW det_g hC' hδ hCg hdetg hlow
    have h1r4_pos : 0 < (1 + r) ^ 4 := pow_pos h1r_pos 4
    have hC8_pos : 0 < C' ^ 8 := pow_pos hC' 8
    have hdenom_pos : 0 < C' ^ 8 * (1 + r) ^ 4 * C_g := by positivity
    have hstep1 : δ_G ≤ (C' ^ 8 * (1 + r) ^ 4 * C_g) * detW ^ 2 := by
      rw [hC8] at hlow
      have hcoeff_nn : 0 ≤ C' ^ 8 * (1 + r) ^ 4 * detW ^ 2 := by positivity
      have hmul : C' ^ 8 * (1 + r) ^ 4 * detW ^ 2 * |det_g| ≤
          C' ^ 8 * (1 + r) ^ 4 * detW ^ 2 * C_g :=
        mul_le_mul_of_nonneg_left hdetg hcoeff_nn
      linarith
    have hstep2 : δ_G / (C' ^ 8 * (1 + r) ^ 4 * C_g) ≤ detW ^ 2 :=
      (div_le_iff₀' hdenom_pos).mpr hstep1
    have hinv4 : (2 / 3 : ℝ) ^ 4 ≤ 1 / (1 + r) ^ 4 := by
      rw [le_div_iff₀ h1r4_pos]
      calc (2 / 3 : ℝ) ^ 4 * (1 + r) ^ 4 ≤ (2 / 3 : ℝ) ^ 4 * (3 / 2 : ℝ) ^ 4 :=
            mul_le_mul_of_nonneg_left hpow4_hi (by positivity)
        _ = 1 := by norm_num
    have hbase_nn : 0 ≤ δ_G / (C' ^ 8 * C_g) := by positivity
    have hsq_lb : (2 / 3 : ℝ) ^ 4 * (δ_G / (C' ^ 8 * C_g)) ≤ detW ^ 2 := by
      calc (2 / 3 : ℝ) ^ 4 * (δ_G / (C' ^ 8 * C_g))
          ≤ (1 / (1 + r) ^ 4) * (δ_G / (C' ^ 8 * C_g)) :=
            mul_le_mul_of_nonneg_right hinv4 hbase_nn
        _ = δ_G / (C' ^ 8 * (1 + r) ^ 4 * C_g) := by
            field_simp [h1r4_pos.ne', hC8_pos.ne', hCg.ne']; left; ring
        _ ≤ detW ^ 2 := hstep2
    have hsqrt_lb : (2 / 3 : ℝ) ^ 2 * Real.sqrt (δ_G / (C' ^ 8 * C_g)) ≤ |detW| := by
      have hsq_eq : ((2 / 3 : ℝ) ^ 2 * Real.sqrt (δ_G / (C' ^ 8 * C_g))) ^ 2 =
          (2 / 3 : ℝ) ^ 4 * (δ_G / (C' ^ 8 * C_g)) := by
        rw [mul_pow, Real.sq_sqrt hbase_nn]; ring
      calc (2 / 3 : ℝ) ^ 2 * Real.sqrt (δ_G / (C' ^ 8 * C_g))
          = Real.sqrt (((2 / 3 : ℝ) ^ 2 * Real.sqrt (δ_G / (C' ^ 8 * C_g))) ^ 2) :=
            (Real.sqrt_sq (by positivity)).symm
        _ = Real.sqrt ((2 / 3 : ℝ) ^ 4 * (δ_G / (C' ^ 8 * C_g))) := by rw [hsq_eq]
        _ ≤ Real.sqrt (detW ^ 2) := Real.sqrt_le_sqrt hsq_lb
        _ = |detW| := Real.sqrt_sq_eq_abs detW
    exact ⟨hsq_lb, hsqrt_lb⟩
  · intro t hΛ hvol ht
    have hprod_nn : 0 ≤ Λ₀ * volQ * t ^ (4 * k) :=
      mul_nonneg (mul_nonneg hΛ hvol) (Real.rpow_pos_of_pos ht _).le
    exact ⟨mul_le_mul_of_nonneg_right hpow4_hi hprod_nn, mul_le_mul_of_nonneg_right hhi hprod_nn⟩
  · intro hV0
    have h1r4_pos : 0 < (1 + r) ^ 4 := pow_pos h1r_pos 4
    have hdiv4 : (2 / 3 : ℝ) ^ 4 ≤ 1 / (1 + r) ^ 4 := by
      rw [le_div_iff₀ h1r4_pos]
      calc (2 / 3 : ℝ) ^ 4 * (1 + r) ^ 4 ≤ (2 / 3 : ℝ) ^ 4 * (3 / 2 : ℝ) ^ 4 :=
            mul_le_mul_of_nonneg_left hpow4_hi (by positivity)
        _ = 1 := by norm_num
    have hdiv1 : (2 / 3 : ℝ) ≤ 1 / (1 + r) := by
      rw [le_div_iff₀ h1r_pos]; linarith
    refine ⟨?_, ?_⟩
    · calc (2 / 3 : ℝ) ^ 4 * V₀ ≤ (1 / (1 + r) ^ 4) * V₀ := mul_le_mul_of_nonneg_right hdiv4 hV0
        _ = V₀ / (1 + r) ^ 4 := by ring
    · calc (2 / 3 : ℝ) * V₀ ≤ (1 / (1 + r)) * V₀ := mul_le_mul_of_nonneg_right hdiv1 hV0
        _ = V₀ / (1 + r) := by ring
  · intro hk
    have h4k : 0 < 4 * k := by linarith
    have hc := (Real.continuousAt_rpow_const 0 (4 * k) (Or.inr h4k.le)).tendsto
    rw [Real.zero_rpow h4k.ne'] at hc
    have ht0 : Filter.Tendsto (fun t : ℝ => t ^ (4 * k)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
      hc.mono_left nhdsWithin_le_nhds
    have hmul : Filter.Tendsto (fun t : ℝ => (3 / 2 : ℝ) ^ 4 * (Λ₀ * volQ * t ^ (4 * k)))
        (nhdsWithin 0 (Set.Ioi 0)) (nhds ((3 / 2 : ℝ) ^ 4 * (Λ₀ * volQ * 0))) :=
      (ht0.const_mul (Λ₀ * volQ)).const_mul ((3 / 2 : ℝ) ^ 4)
    simpa using hmul

/-- **Theorem 12: Module 29 Master Bridge (`396 + 12 = 408` Kernel-Audited Lock).**
Combines the Bug 1 `t^(-2k)` fix (`nonlinear_lorentzian_escape_cross_term_obstruction` and
`c8a_k_zero_frontier_turnoff_sanity_battery` from Module 22) with all Module 29 extensions across
Poincaré `AdS₄`, Lorentzian SVD / Witt `σ₂` & `σ₃` bounds, 1D Peano vs. 3D folded sheets, and
curved-ODE remainder stability. -/
theorem module29_peano_ads4_remainder_stability_master_bridge :
    (396 + 12 = (408 : ℕ)) ∧
    (∀ (C' L W0 dW0 dτ0 k t : ℝ), W0 ≠ 0 → 0 < t →
      (C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / (t ^ (-k) * W0) ^ 2) *
        (-(t ^ (-k) * dW0 + dτ0) * (-k * t ^ (-k - 1) * W0) +
          t ^ (-k) * dW0 * (-k * t ^ (-k - 1) * W0)) =
        C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0) ∧
      (k = 0 → C' ^ 2 * L ^ 2 * k / W0 * t ^ (-k - 1) * dτ0 = 0)) ∧
    (WekkSut.FrontierC0Obstructions.dCritKappa 4 = 4) ∧
    (∀ (c₀ : ℝ) (dw dτ_tilde dz₁ dz₂ : Fin 4 → ℝ), (∀ a, dτ_tilde a = 0) →
      (Matrix.of fun a b => c₀ * (-((dw a + dτ_tilde a) * (dw b + dτ_tilde b)) +
        dw a * dw b + dz₁ a * dz₁ b + dz₂ a * dz₂ b)).det = 0) ∧
    (∀ (W0 k t : ℝ), W0 ≠ 0 → 0 < t →
      k / t + (-k * t ^ (-k - 1) * W0) / (t ^ (-k) * W0) = 0) ∧
    (∀ (C' L U k t : ℝ), 0 < t → 1 - (1 / 2) * t ^ (2 * k + 1) * U ≠ 0 →
      1 + C' ^ 2 * t ^ (-2 * k) * (L ^ 2 / ((2 * t ^ (-k) - t ^ (k + 1) * U) / 2) ^ 2) *
        (-(((k + 1) * t ^ k * U) * (-2 * k * t ^ (-k - 1)))) =
      1 + C' ^ 2 * L ^ 2 * (2 * k * (k + 1) * t ^ (-1 : ℝ) * U) /
        (1 - (1 / 2) * t ^ (2 * k + 1) * U) ^ 2) ∧
    (∀ {σ₁ σ₂ σ₃ σ₄ B C₂ Δ₀ : ℝ}, 0 < σ₁ → 0 < σ₄ → σ₄ ≤ σ₃ → σ₃ ≤ σ₂ → σ₂ ≤ C₂ → 0 < Δ₀ →
      Δ₀ ≤ σ₁ * σ₂ * σ₃ * σ₄ → |σ₁ * σ₄| ≤ B → Δ₀ / (B * C₂) ≤ σ₃) ∧
    (∀ {k t : ℝ}, 0 < t →
      (Matrix.diagonal ![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)]).det = 1 ∧
      (Matrix.adjugate (Matrix.diagonal ![t ^ (-(4 * k + 1)), (1 : ℝ), 1, t ^ (4 * k + 1)])) 3 3 =
        t ^ (-(4 * k + 1))) ∧
    (∀ {r Δ₀ detW : ℝ}, |r| ≤ 1 / 2 → 0 ≤ Δ₀ → Δ₀ ≤ |detW| →
      (1 / 2) ^ 2 * Δ₀ ≤ |(1 + r) ^ 2 * detW|) := by
  refine ⟨rfl, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro C' L W0 dW0 dτ0 k t hW0 ht
    have h16 := nonlinear_lorentzian_escape_cross_term_obstruction C' L W0 dW0 dτ0 k t hW0 ht
    exact ⟨h16.2.2.1, h16.2.2.2⟩
  · exact (c8a_k_zero_frontier_turnoff_sanity_battery 1 1 1 1 1 1 0 1).1
  · intro c₀ dw dτ_tilde dz₁ dz₂ hconst
    exact (ads4_constant_tau_tilde_rank2_collapse_and_det_zero c₀ dw dτ_tilde dz₁ dz₂ hconst).2.2.1
  · intro W0 k t hW0 ht
    exact (ads4_conformal_absorption_commutator_and_horizon_cancellation.2 hW0 ht).2
  · intro C' L U k t ht hden
    exact (ads4_poincare_horizon_double_null_g55_blowup C' L U k t ht hden).2.2.2.1
  · intro σ₁ σ₂ σ₃ σ₄ B C₂ Δ₀ h1 h4 h43 h32 h2C hΔ hdet hB
    exact (lorentzian_svd_sandwich_sigma3_lower_bound.1 h1 h4 h43 h32 h2C hΔ hdet hB).1
  · intro k t ht
    have hsh := folded_3d_sheet_svd_sigma23_unit_sharpness_witness k t ht
    have hpow : t ^ (-(4 * k + 1)) * t ^ (4 * k + 1) = 1 := by
      rw [← Real.rpow_add ht, neg_add_cancel, Real.rpow_zero]
    refine ⟨?_, hsh.2.2.2.2.2.1⟩
    rw [Matrix.det_diagonal, Fin.prod_univ_four]
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.cons_val_fin_one]
    calc t ^ (-(4 * k + 1)) * 1 * 1 * t ^ (4 * k + 1)
        = t ^ (-(4 * k + 1)) * t ^ (4 * k + 1) := by ring
      _ = 1 := hpow
  · intro r Δ₀ detW hr hΔ hdet
    exact (subleading_curved_ode_remainder_det_and_volume_stability (C' := 1) (δ_G := 1)
      (C_g := 1) (V₀ := 0) (Λ₀ := 0) (volQ := 0) (k := 1) hr).2.2.1 detW hΔ hdet

end WekkSut.PeanoAdS4CausalObstructions
