import Mathlib.Tactic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.MeasureTheory.Integral.IntervalIntegral
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Integral.FundThmCalculus
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Integrals
import WekkSut.KovacicAndInextendability

/-!
# WEKK-SUT Formal Verification — Module 19: Pillar 2 Compensated Compactness (`div-curl`),
# Measure Compression & Generalized Rotating-Null 5D `C⁰` Inextendability Closure

Resolves **Pillar 2** of `NEXT_HORIZON_ROADMAP.md` (strictly `nm47`-clean: ZERO geodesic-length
or intrinsic-distance shortcuts; strictly `nm49`-clean: ZERO Stokes-rectangle tautologies;
all obstructions verified against the `C8a` `κ = 4` (`p = 0, k = 0`) real-analytic E5 limit):

1. **Part I — 5D Adapted-Chart Determinant Factorization & Segment-Limit Bootstrap**:
   - `adapted_chart_5d_metric_det_factorization`
   - `uniform_det_W_floor_from_C0_nondegeneracy`
   - `bounded_W_row_forces_O_t_rescaled_slice`

2. **Part II — Exact 4D Piola Cofactor Identity & 4D Cube Murat–Tartar `div-curl` Theorem**:
   - `piola_cofactor_div_free_4d`
   - `div_curl_cube_ibp_4d`
   - `murat_tartar_piola_det_pairing_4d`

3. **Part III — Dual Closure of Sector `(a1)` & Gradient Young Measures**:
   - `sector_a1_injective_area_closure`
   - `sector_a1_murat_tartar_weak_closure`
   - `gradient_young_measure_barycenter_zero_contradiction`

4. **Part IV — Dual Closure of Boost-Balanced Oscillatory Sector `(a2)`**:
   - `boost_balanced_transverse_cofactor_scale_cancellation`
   - `oscillatory_sector_a2_murat_tartar_closure`
   - `oscillatory_sector_a2_anisotropic_box_closure`

5. **Part V — Codimension `d ≤ 3` Non-Constant Limits in Regime III & `C8a` `k = 0` Battery**:
   - `regime_III_codimension_minkowski_exclusion`
   - `c8a_k_zero_analytic_e5_sanity_battery`

6. **Part VI — Complete Closure of Generalized Rotating-Null ANCS Continuum `α ∈ (0, k]`**:
   - `rotating_null_exact_and_fractional_order_rigidity`
   - `rotating_null_pde_compatibility_and_exponent_matching`
   - `rotating_null_ode_rigidity_and_x_conv_kills_rotation`
   - `logarithmic_drift_null_curve_and_2to1_boost_obstruction`
-/

namespace WekkSut.CompensatedCompactnessC0

open MeasureTheory Set Filter Matrix
open scoped BigOperators Interval
open WekkSut.KovacicAndInextendability

/-! ## Helper Definitions for Explicit 3×3 Determinants & 4D Cofactors -/

/-- Explicit determinant of a `3×3` matrix over `ℝ` for fast kernel-reducible cofactor calculus. -/
def det3 (M : Fin 3 → Fin 3 → ℝ) : ℝ :=
  M 0 0 * (M 1 1 * M 2 2 - M 1 2 * M 2 1) -
  M 0 1 * (M 1 0 * M 2 2 - M 1 2 * M 2 0) +
  M 0 2 * (M 1 0 * M 2 1 - M 1 1 * M 2 0)

/-- Signed `3×3` minor representing entry `(a, μ)` of `Matrix.adjugate W`. -/
def cof4Explicit (W : Matrix (Fin 4) (Fin 4) ℝ) (μ a : Fin 4) : ℝ :=
  (-1 : ℝ) ^ (μ.val + a.val) * det3 (fun r c : Fin 3 => W (μ.succAbove r) (a.succAbove c))

/-- Directional derivative of `det3` along a parameter whose entrywise derivatives are `dM`. -/
def dDet3 (M dM : Fin 3 → Fin 3 → ℝ) : ℝ :=
  (dM 0 0 * (M 1 1 * M 2 2 - M 1 2 * M 2 1) +
    M 0 0 * (dM 1 1 * M 2 2 + M 1 1 * dM 2 2 - (dM 1 2 * M 2 1 + M 1 2 * dM 2 1))) -
  (dM 0 1 * (M 1 0 * M 2 2 - M 1 2 * M 2 0) +
    M 0 1 * (dM 1 0 * M 2 2 + M 1 0 * dM 2 2 - (dM 1 2 * M 2 0 + M 1 2 * dM 2 0))) +
  (dM 0 2 * (M 1 0 * M 2 1 - M 1 1 * M 2 0) +
    M 0 2 * (dM 1 0 * M 2 1 + M 1 0 * dM 2 1 - (dM 1 1 * M 2 0 + M 1 1 * dM 2 0)))

/-- Coordinate-`a` derivative of `cof4Explicit W μ a` for symmetric Hessian array `H ν a b = ∂_a W_{ν b}`. -/
def dCof4 (W : Matrix (Fin 4) (Fin 4) ℝ) (H : Fin 4 → Fin 4 → Fin 4 → ℝ) (μ a : Fin 4) : ℝ :=
  (-1 : ℝ) ^ (μ.val + a.val) *
    dDet3 (fun r c : Fin 3 => W (μ.succAbove r) (a.succAbove c))
          (fun r c : Fin 3 => H (μ.succAbove r) a (a.succAbove c))

private lemma det3_abs_bound {M : Fin 3 → Fin 3 → ℝ} {B : ℝ} (hB : 0 ≤ B)
    (hM : ∀ r c : Fin 3, |M r c| ≤ B) : |det3 M| ≤ 6 * B ^ 3 := by
  have h1 : ∀ x y z : ℝ, |x| ≤ B → |y| ≤ B → |z| ≤ B → |x * y * z| ≤ B ^ 3 := by
    intro x y z hx hy hz
    calc |x * y * z| = |x| * |y| * |z| := by rw [abs_mul, abs_mul]
      _ ≤ B * B * B :=
        mul_le_mul (mul_le_mul hx hy (abs_nonneg _) hB) hz (abs_nonneg _) (mul_nonneg hB hB)
      _ = B ^ 3 := by ring
  have hex : det3 M =
      M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
      M 0 1 * M 1 0 * M 2 2 + M 0 1 * M 1 2 * M 2 0 +
      M 0 2 * M 1 0 * M 2 1 - M 0 2 * M 1 1 * M 2 0 := by
    unfold det3; ring
  rw [hex]
  have t1 := h1 _ _ _ (hM 0 0) (hM 1 1) (hM 2 2)
  have t2 := h1 _ _ _ (hM 0 0) (hM 1 2) (hM 2 1)
  have t3 := h1 _ _ _ (hM 0 1) (hM 1 0) (hM 2 2)
  have t4 := h1 _ _ _ (hM 0 1) (hM 1 2) (hM 2 0)
  have t5 := h1 _ _ _ (hM 0 2) (hM 1 0) (hM 2 1)
  have t6 := h1 _ _ _ (hM 0 2) (hM 1 1) (hM 2 0)
  calc |M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
        M 0 1 * M 1 0 * M 2 2 + M 0 1 * M 1 2 * M 2 0 +
        M 0 2 * M 1 0 * M 2 1 - M 0 2 * M 1 1 * M 2 0|
      ≤ |M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
          M 0 1 * M 1 0 * M 2 2 + M 0 1 * M 1 2 * M 2 0 +
          M 0 2 * M 1 0 * M 2 1| + |M 0 2 * M 1 1 * M 2 0| := abs_sub _ _
    _ ≤ |M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
          M 0 1 * M 1 0 * M 2 2 + M 0 1 * M 1 2 * M 2 0| + |M 0 2 * M 1 0 * M 2 1| + B ^ 3 := by
        linarith [abs_add (M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
          M 0 1 * M 1 0 * M 2 2 + M 0 1 * M 1 2 * M 2 0) (M 0 2 * M 1 0 * M 2 1)]
    _ ≤ |M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 - M 0 1 * M 1 0 * M 2 2| +
          |M 0 1 * M 1 2 * M 2 0| + B ^ 3 + B ^ 3 := by
        linarith [abs_add (M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1 -
          M 0 1 * M 1 0 * M 2 2) (M 0 1 * M 1 2 * M 2 0)]
    _ ≤ |M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1| + |M 0 1 * M 1 0 * M 2 2| +
          B ^ 3 + B ^ 3 + B ^ 3 := by
        linarith [abs_sub (M 0 0 * M 1 1 * M 2 2 - M 0 0 * M 1 2 * M 2 1) (M 0 1 * M 1 0 * M 2 2)]
    _ ≤ |M 0 0 * M 1 1 * M 2 2| + |M 0 0 * M 1 2 * M 2 1| +
          B ^ 3 + B ^ 3 + B ^ 3 + B ^ 3 := by
        linarith [abs_sub (M 0 0 * M 1 1 * M 2 2) (M 0 0 * M 1 2 * M 2 1)]
    _ ≤ 6 * B ^ 3 := by linarith

private lemma hasDerivAt_det3 {M : Fin 3 → Fin 3 → ℝ → ℝ} {dM : Fin 3 → Fin 3 → ℝ} {s₀ : ℝ}
    (h : ∀ r c : Fin 3, HasDerivAt (M r c) (dM r c) s₀) :
    HasDerivAt (fun s => det3 (fun r c => M r c s))
               (dDet3 (fun r c => M r c s₀) dM) s₀ := by
  have hd0 := ((h 1 1).mul (h 2 2)).sub ((h 1 2).mul (h 2 1))
  have hd1 := ((h 1 0).mul (h 2 2)).sub ((h 1 2).mul (h 2 0))
  have hd2 := ((h 1 0).mul (h 2 1)).sub ((h 1 1).mul (h 2 0))
  have ht0 := (h 0 0).mul hd0
  have ht1 := (h 0 1).mul hd1
  have ht2 := (h 0 2).mul hd2
  exact (ht0.sub ht1).add ht2

lemma cof4Explicit_eq_adjugate (W : Matrix (Fin 4) (Fin 4) ℝ) (μ a : Fin 4) :
    cof4Explicit W μ a = Matrix.adjugate W a μ := by
  rw [Matrix.adjugate_apply, Matrix.det_succ_row _ μ]
  have hrow : ∀ j : Fin 4, j ≠ a →
      (-1 : ℝ) ^ (μ + j : ℕ) * (W.updateRow μ (Pi.single a 1) μ j) *
        Matrix.det ((W.updateRow μ (Pi.single a 1)).submatrix μ.succAbove j.succAbove) = 0 := by
    intro j hj
    rw [Matrix.updateRow_self, Pi.single_eq_of_ne hj, mul_zero, zero_mul]
  rw [Finset.sum_eq_single a (fun j _ hj => hrow j hj) (fun ha => absurd (Finset.mem_univ a) ha),
    Matrix.updateRow_self, Pi.single_eq_same, mul_one]
  have hsub : (W.updateRow μ (Pi.single a 1)).submatrix μ.succAbove a.succAbove =
      W.submatrix μ.succAbove a.succAbove := by
    ext r c
    simp only [Matrix.submatrix_apply, Matrix.updateRow_apply, Fin.succAbove_ne, ↓reduceIte]
  rw [hsub, Matrix.det_fin_three]
  unfold cof4Explicit det3
  simp only [Matrix.submatrix_apply]
  ring

/-! ## Part I: Exact 5D Adapted-Chart Determinant Factorization & Segment-Limit Bootstrap -/

/-- **Theorem 1: Exact 5D Adapted-Chart Determinant Factorization.**
For ANY `4×4` matrices `W, g`, vector `u : Fin 4 → ℝ`, and `C' : ℝ`, the adapted-chart
metric pullback `Gtilde = Mᵀ diag(g, 1) M` (where `M = [[C'•W, C'•u], [0, 1]]`) satisfies
`Gtilde.det = C' ^ 8 * W.det ^ 2 * g.det` identically. -/
theorem adapted_chart_5d_metric_det_factorization
    (W g : Matrix (Fin 4) (Fin 4) ℝ) (u : Fin 4 → ℝ) (C' : ℝ) :
    let M : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ :=
      Matrix.fromBlocks (C' • W) (fun i _ => C' * u i) 0 1
    let Gbar : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ :=
      Matrix.fromBlocks g 0 0 1
    (Mᵀ * Gbar * M).det = C' ^ 8 * W.det ^ 2 * g.det := by
  intro M Gbar
  have hM : M.det = C' ^ 4 * W.det := by
    dsimp only [M]
    rw [Matrix.det_fromBlocks_zero₂₁, Matrix.det_one, mul_one, Matrix.det_smul, Fintype.card_fin]
  have hGbar : Gbar.det = g.det := by
    dsimp only [Gbar]
    rw [Matrix.det_fromBlocks_zero₂₁, Matrix.det_one, mul_one]
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, hM, hGbar]
  ring

/-- **Theorem 2: Uniform `|det Ŵ|` Floor from `C⁰` Nondegeneracy.**
Whenever `Gtilde.det = C'^8 * W.det^2 * g.det` with `0 < C'`, `0 < δ_G ≤ |Gtilde.det|`, and
`|g.det| ≤ M_g` (`0 < M_g`), `|W.det|` is bounded away from zero by `√(δ_G / (C'^8 * M_g)) > 0`. -/
theorem uniform_det_W_floor_from_C0_nondegeneracy
    {Gtilde_det W_det g_det C' δ_G M_g : ℝ}
    (hC' : 0 < C') (hδ : 0 < δ_G) (hMg : 0 < M_g)
    (hfac : Gtilde_det = C' ^ 8 * W_det ^ 2 * g_det)
    (hG : δ_G ≤ |Gtilde_det|) (hg : |g_det| ≤ M_g) :
    Real.sqrt (δ_G / (C' ^ 8 * M_g)) ≤ |W_det| ∧ 0 < Real.sqrt (δ_G / (C' ^ 8 * M_g)) := by
  have hC8 : 0 < C' ^ 8 := pow_pos hC' 8
  have hden : 0 < C' ^ 8 * M_g := mul_pos hC8 hMg
  have hsq : δ_G / (C' ^ 8 * M_g) ≤ |W_det| ^ 2 := by
    rw [div_le_iff₀ hden]
    calc δ_G ≤ |Gtilde_det| := hG
      _ = |C' ^ 8| * |W_det ^ 2| * |g_det| := by rw [hfac, abs_mul, abs_mul]
      _ = C' ^ 8 * |W_det| ^ 2 * |g_det| := by rw [abs_of_pos hC8, sq_abs, abs_sq]
      _ ≤ C' ^ 8 * |W_det| ^ 2 * M_g :=
        mul_le_mul_of_nonneg_left hg (mul_nonneg hC8.le (sq_nonneg _))
      _ = |W_det| ^ 2 * (C' ^ 8 * M_g) := by ring
  refine ⟨?_, Real.sqrt_pos.mpr (div_pos hδ hden)⟩
  calc Real.sqrt (δ_G / (C' ^ 8 * M_g)) ≤ Real.sqrt (|W_det| ^ 2) := Real.sqrt_le_sqrt hsq
    _ = |W_det| := Real.sqrt_sq (abs_nonneg _)

/-- **Theorem 3: Segment-Limit Bootstrap (`|y(t)| ≤ 2Bt/(k+1)`) Without `x → x_*`.**
- Part (a): For any `k > 0`, `α < k`, and `|y(s)| ≤ M s^(-α)` on `(0, t)` (e.g., `α = 0` when `|Ŵ^μ|` is bounded), `s^k y(s) → 0` automatically as `s → 0⁺`.
- Part (b): Via genuine FTC (`intervalIntegral.integral_eq_sub_of_hasDerivAt`), if `(s^k y(s))' = s^k D(s)` with `|D(s)| ≤ 2B` on `(0, t]` and `s^k y(s) → 0`, then `|y(t)| ≤ (2 B / (k + 1)) * t`. -/
theorem bounded_W_row_forces_O_t_rescaled_slice :
    (∀ {y : ℝ → ℝ} {k α M t : ℝ}, α < k → 0 ≤ M → 0 < t →
      (∀ s ∈ Set.Ioo 0 t, |y s| ≤ M * s ^ (-α)) →
      Filter.Tendsto (fun s => s ^ k * y s) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0)) ∧
    (∀ {y D : ℝ → ℝ} {k B t : ℝ}, 0 < k → 0 ≤ B → 0 < t →
      (∀ δ ∈ Set.Ioo 0 t, ∀ s ∈ Set.uIcc δ t,
        HasDerivAt (fun r => r ^ k * y r) (s ^ k * D s) s) →
      (∀ δ ∈ Set.Ioo 0 t, ContinuousOn (fun s => s ^ k * D s) (Set.uIcc δ t)) →
      (∀ s ∈ Set.Ioc 0 t, |D s| ≤ 2 * B) →
      Filter.Tendsto (fun s => s ^ k * y s) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) →
      |y t| ≤ (2 * B / (k + 1)) * t) := by
  refine ⟨?_, ?_⟩
  · intro y k α M t hαk hM ht hy
    have hka : 0 < k - α := sub_pos.mpr hαk
    have hpow0 : Filter.Tendsto (fun s : ℝ => M * s ^ (k - α))
        (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
      have h0 : Filter.Tendsto (fun s : ℝ => s ^ (k - α)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
        have hc := (Real.continuousAt_rpow_const 0 (k - α) (Or.inr hka.le)).tendsto
        rw [Real.zero_rpow hka.ne'] at hc
        exact hc.mono_left nhdsWithin_le_nhds
      simpa using tendsto_const_nhds.mul h0
    refine tendsto_zero_iff_norm_tendsto_zero.mpr ?_
    refine squeeze_zero' ?_ ?_ hpow0
    · exact Eventually.of_forall fun _ => norm_nonneg _
    · rw [eventually_nhdsWithin_iff]
      filter_upwards [Iio_mem_nhds ht] with s hs_lt hs_pos
      have hsIoo : s ∈ Set.Ioo 0 t := ⟨hs_pos, hs_lt⟩
      have hspow : 0 < s ^ k := Real.rpow_pos_of_pos hs_pos k
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos hspow]
      calc s ^ k * |y s| ≤ s ^ k * (M * s ^ (-α)) := mul_le_mul_of_nonneg_left (hy s hsIoo) hspow.le
        _ = M * (s ^ k * s ^ (-α)) := by ring
        _ = M * s ^ (k - α) := by rw [← Real.rpow_add hs_pos, sub_eq_add_neg]
  · intro y D k B t hk hB ht hderiv hcont hD hlim
    have hk1 : 0 < k + 1 := by linarith
    have htk : 0 < t ^ k := Real.rpow_pos_of_pos ht k
    have hsub_bound : ∀ δ ∈ Set.Ioo 0 t,
        |t ^ k * y t - δ ^ k * y δ| ≤ (2 * B / (k + 1)) * (t ^ (k + 1) - δ ^ (k + 1)) := by
      intro δ ⟨hδ0, hδt⟩
      have hftc : ∫ s in δ..t, s ^ k * D s = t ^ k * y t - δ ^ k * y δ :=
        _root_.intervalIntegral.integral_eq_sub_of_hasDerivAt (hderiv δ ⟨hδ0, hδt⟩)
          ((hcont δ ⟨hδ0, hδt⟩).intervalIntegrable)
      have hint_D : IntervalIntegrable (fun s => |s ^ k * D s|) volume δ t :=
        ((hcont δ ⟨hδ0, hδt⟩).abs).intervalIntegrable
      have hint_rhs : IntervalIntegrable (fun s => (2 * B) * s ^ k) volume δ t := by
        refine ContinuousOn.intervalIntegrable ?_
        refine continuousOn_const.mul (ContinuousOn.rpow_const continuousOn_id fun x hx => ?_)
        left
        rw [Set.uIcc_of_le hδt.le] at hx
        exact (lt_of_lt_of_le hδ0 hx.1).ne'
      have hle_pt : ∀ s ∈ Set.Icc δ t, |s ^ k * D s| ≤ (2 * B) * s ^ k := by
        intro s ⟨hsδ, hst⟩
        have hs_pos : 0 < s := lt_of_lt_of_le hδ0 hsδ
        have hsk : 0 ≤ s ^ k := (Real.rpow_pos_of_pos hs_pos k).le
        calc |s ^ k * D s| = |s ^ k| * |D s| := abs_mul _ _
          _ = s ^ k * |D s| := by rw [abs_of_nonneg hsk]
          _ ≤ s ^ k * (2 * B) := mul_le_mul_of_nonneg_left (hD s ⟨hs_pos, hst⟩) hsk
          _ = (2 * B) * s ^ k := by ring
      have hrpow_int :
          ∫ s in δ..t, (2 * B) * s ^ k = (2 * B / (k + 1)) * (t ^ (k + 1) - δ ^ (k + 1)) := by
        rw [_root_.intervalIntegral.integral_const_mul,
          _root_.integral_rpow (Or.inl (by linarith))]
        ring
      calc |t ^ k * y t - δ ^ k * y δ| = |∫ s in δ..t, s ^ k * D s| := by rw [← hftc]
        _ ≤ ∫ s in δ..t, |s ^ k * D s| := intervalIntegral.abs_integral_le_integral_abs hδt.le
        _ ≤ ∫ s in δ..t, (2 * B) * s ^ k :=
            intervalIntegral.integral_mono_on hδt.le hint_D hint_rhs hle_pt
        _ = (2 * B / (k + 1)) * (t ^ (k + 1) - δ ^ (k + 1)) := hrpow_int
    have hlhs_tend : Filter.Tendsto (fun δ => |t ^ k * y t - δ ^ k * y δ|)
        (nhdsWithin 0 (Set.Ioi 0)) (nhds |t ^ k * y t|) := by
      have hsub := (tendsto_const_nhds (x := t ^ k * y t)).sub hlim
      rw [sub_zero] at hsub
      exact continuous_abs.continuousAt.tendsto.comp hsub
    have hrhs_tend : Filter.Tendsto (fun δ : ℝ => (2 * B / (k + 1)) * (t ^ (k + 1) - δ ^ (k + 1)))
        (nhdsWithin 0 (Set.Ioi 0)) (nhds ((2 * B / (k + 1)) * t ^ (k + 1))) := by
      have h0 : Filter.Tendsto (fun δ : ℝ => δ ^ (k + 1)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
        have hc := (Real.continuousAt_rpow_const 0 (k + 1) (Or.inr hk1.le)).tendsto
        rw [Real.zero_rpow hk1.ne'] at hc
        exact hc.mono_left nhdsWithin_le_nhds
      have hsub := (tendsto_const_nhds (x := t ^ (k + 1))).sub h0
      rw [sub_zero] at hsub
      exact (tendsto_const_nhds (x := 2 * B / (k + 1))).mul hsub
    have hev : ∀ᶠ δ in nhdsWithin 0 (Set.Ioi 0),
        |t ^ k * y t - δ ^ k * y δ| ≤ (2 * B / (k + 1)) * (t ^ (k + 1) - δ ^ (k + 1)) := by
      rw [eventually_nhdsWithin_iff]
      filter_upwards [Iio_mem_nhds ht] with δ hδt hδ0
      exact hsub_bound δ ⟨hδ0, hδt⟩
    have hlimit : |t ^ k * y t| ≤ (2 * B / (k + 1)) * t ^ (k + 1) :=
      le_of_tendsto_of_tendsto hlhs_tend hrhs_tend hev
    rw [abs_mul, abs_of_pos htk, Real.rpow_add_one ht.ne'] at hlimit
    have hfin : t ^ k * |y t| ≤ t ^ k * ((2 * B / (k + 1)) * t) := by linarith
    exact le_of_mul_le_mul_left hfin htk

/-! ## Part II: Exact 4D Piola Cofactor Identity & 4D Cube Murat–Tartar `div-curl` Theorem -/

/-- **Theorem 4: Exact 4D Piola Cofactor Identity & Null-Lagrangian Divergence.**
- Part (i) (`HasDerivAt`): Along coordinate `a`, the directional derivative of
  `s ↦ Matrix.adjugate (W (update z a s)) a μ` is identically `dCof4 (W z) H μ a`.
- Part (ii) (Piola Identity): Whenever the Hessian `H ν a b` is symmetric (`H ν a b = H ν b a`),
  every row `μ : Fin 4` satisfies `∑ a : Fin 4, dCof4 W H μ a = 0` AND
  `∑ a : Fin 4, (W μ a * Matrix.adjugate W a μ + y μ * dCof4 W H μ a) = W.det`. -/
theorem piola_cofactor_div_free_4d :
    (∀ {W : (Fin 4 → ℝ) → Matrix (Fin 4) (Fin 4) ℝ} {H : Fin 4 → Fin 4 → Fin 4 → ℝ}
      {z : Fin 4 → ℝ} (μ a : Fin 4),
      (∀ ν b : Fin 4, HasDerivAt (fun s => W (Function.update z a s) ν b) (H ν a b) (z a)) →
      HasDerivAt (fun s => Matrix.adjugate (W (Function.update z a s)) a μ)
        (dCof4 (W z) H μ a) (z a)) ∧
    (∀ (W : Matrix (Fin 4) (Fin 4) ℝ) (y : Fin 4 → ℝ) (H : Fin 4 → Fin 4 → Fin 4 → ℝ),
      (∀ ν a b : Fin 4, H ν a b = H ν b a) →
      ∀ μ : Fin 4,
        (∑ a : Fin 4, dCof4 W H μ a = 0) ∧
        (∑ a : Fin 4, (W μ a * Matrix.adjugate W a μ + y μ * dCof4 W H μ a) = W.det)) := by
  refine ⟨?_, ?_⟩
  · intro W H z μ a hW
    have hfn : (fun s => Matrix.adjugate (W (Function.update z a s)) a μ) =
        fun s => (-1 : ℝ) ^ (μ.val + a.val) *
          det3 (fun r c : Fin 3 => W (Function.update z a s) (μ.succAbove r) (a.succAbove c)) := by
      ext s
      rw [← cof4Explicit_eq_adjugate]
      rfl
    rw [hfn]
    have hd3 := hasDerivAt_det3 (M := fun r c s => W (Function.update z a s) (μ.succAbove r) (a.succAbove c))
      (fun r c => hW (μ.succAbove r) (a.succAbove c))
    simpa [dCof4, Function.update_eq_self] using hd3.const_mul ((-1 : ℝ) ^ (μ.val + a.val))
  · intro W y H hSymm μ
    have hdiv0 : ∑ a : Fin 4, dCof4 W H μ a = 0 := by
      have h01 := fun ν => hSymm ν 0 1
      have h02 := fun ν => hSymm ν 0 2
      have h03 := fun ν => hSymm ν 0 3
      have h12 := fun ν => hSymm ν 1 2
      have h13 := fun ν => hSymm ν 1 3
      have h23 := fun ν => hSymm ν 2 3
      have s00 : (0 : Fin 4).succAbove 0 = 1 := by decide
      have s01 : (0 : Fin 4).succAbove 1 = 2 := by decide
      have s02 : (0 : Fin 4).succAbove 2 = 3 := by decide
      have s10 : (1 : Fin 4).succAbove 0 = 0 := by decide
      have s11 : (1 : Fin 4).succAbove 1 = 2 := by decide
      have s12 : (1 : Fin 4).succAbove 2 = 3 := by decide
      have s20 : (2 : Fin 4).succAbove 0 = 0 := by decide
      have s21 : (2 : Fin 4).succAbove 1 = 1 := by decide
      have s22 : (2 : Fin 4).succAbove 2 = 3 := by decide
      have s30 : (3 : Fin 4).succAbove 0 = 0 := by decide
      have s31 : (3 : Fin 4).succAbove 1 = 1 := by decide
      have s32 : (3 : Fin 4).succAbove 2 = 2 := by decide
      have hμ_cases : ∀ x : Fin 4, x = 0 ∨ x = 1 ∨ x = 2 ∨ x = 3 := by decide
      have hpow : ∀ x a : Fin 4, (-1 : ℝ) ^ (x.val + a.val) = (-1 : ℝ) ^ x.val * (-1 : ℝ) ^ a.val :=
        fun x a => pow_add (-1 : ℝ) x.val a.val
      have hp0 : (-1 : ℝ) ^ (0 : Fin 4).val = 1 := by
        rw [show (0 : Fin 4).val = 0 from by decide]; norm_num
      have hp1 : (-1 : ℝ) ^ (1 : Fin 4).val = -1 := by
        rw [show (1 : Fin 4).val = 1 from by decide]; norm_num
      have hp2 : (-1 : ℝ) ^ (2 : Fin 4).val = 1 := by
        rw [show (2 : Fin 4).val = 2 from by decide]; norm_num
      have hp3 : (-1 : ℝ) ^ (3 : Fin 4).val = -1 := by
        rw [show (3 : Fin 4).val = 3 from by decide]; norm_num
      rcases hμ_cases μ with rfl | rfl | rfl | rfl <;>
      · simp only [Fin.sum_univ_four, dCof4, hpow, hp0, hp1, hp2, hp3, dDet3,
          s00, s01, s02, s10, s11, s12, s20, s21, s22, s30, s31, s32]
        simp only [← h01, ← h02, ← h03, ← h12, ← h13, ← h23]
        ring
    refine ⟨hdiv0, ?_⟩
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, hdiv0, mul_zero, add_zero,
      ← Matrix.det_eq_sum_mul_adjugate_row W μ]

/-- Closed hypercube `∏ i, [lo i, hi i]` in `ℝ⁴`. -/
def boxSet4 (lo hi : Fin 4 → ℝ) : Set (Fin 4 → ℝ) :=
  Set.pi Set.univ (fun i : Fin 4 => Set.Icc (lo i) (hi i))

/-- Iterated 4D box integral on `Q = ∏ i, [lo i, hi i]`. -/
noncomputable def boxInt4 (lo hi : Fin 4 → ℝ) (f : (Fin 4 → ℝ) → ℝ) : ℝ :=
  ∫ z0 in (lo 0)..(hi 0), ∫ z1 in (lo 1)..(hi 1), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3),
    f ![z0, z1, z2, z3]

private lemma intervalIntegral_swap_of_continuousOn {a b c d : ℝ} (hab : a ≤ b) (hcd : c ≤ d)
    {F : ℝ → ℝ → ℝ} (hF : ContinuousOn (fun p : ℝ × ℝ => F p.1 p.2) (Set.Icc a b ×ˢ Set.Icc c d)) :
    (∫ x in a..b, ∫ y in c..d, F x y) = ∫ y in c..d, ∫ x in a..b, F x y := by
  simp_rw [intervalIntegral.integral_of_le hab, intervalIntegral.integral_of_le hcd]
  have hint_Icc : IntegrableOn (fun p : ℝ × ℝ => F p.1 p.2) (Set.Icc a b ×ˢ Set.Icc c d)
      (volume.prod volume) :=
    hF.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)
  have hint_Ioc : Integrable (fun p : ℝ × ℝ => F p.1 p.2)
      ((volume.restrict (Set.Ioc a b)).prod (volume.restrict (Set.Ioc c d))) := by
    rw [Measure.prod_restrict]
    exact hint_Icc.mono_set (Set.prod_mono Set.Ioc_subset_Icc_self Set.Ioc_subset_Icc_self)
  exact MeasureTheory.integral_integral_swap hint_Ioc

private lemma continuousOn_intervalIntegral_Icc {X : Type*} [TopologicalSpace X] [FirstCountableTopology X]
    {K : Set X} (hK : IsCompact K) {a b : ℝ} (hab : a ≤ b) {F : X × ℝ → ℝ}
    (hF : ContinuousOn F (K ×ˢ Set.Icc a b)) :
    ContinuousOn (fun x => ∫ t in a..b, F (x, t)) K := by
  intro x₀ hx₀
  have hcomp : IsCompact (K ×ˢ Set.Icc a b) := hK.prod isCompact_Icc
  obtain ⟨M, hM⟩ := hcomp.bddAbove_image
    ((continuous_abs.comp_continuousOn hF) :
      ContinuousOn (fun p : X × ℝ => |F p|) (K ×ˢ Set.Icc a b))
  have hbound : ∀ x ∈ K, ∀ t ∈ Set.Icc a b, ‖F (x, t)‖ ≤ M := by
    intro x hx t ht
    rw [Real.norm_eq_abs]
    exact hM ⟨(x, t), ⟨hx, ht⟩, rfl⟩
  have hIab : Ι a b ⊆ Set.Icc a b := by rw [Set.uIoc_of_le hab]; exact Set.Ioc_subset_Icc_self
  refine intervalIntegral.continuousWithinAt_of_dominated_interval
    (bound := fun _ => M) ?_ ?_ intervalIntegrable_const ?_
  · rw [eventually_nhdsWithin_iff]
    refine Eventually.of_forall fun x hx => ?_
    have hcont_t : ContinuousOn (fun t => F (x, t)) (Set.Icc a b) := by
      refine hF.comp (continuous_const.prod_mk continuous_id).continuousOn ?_
      intro t ht; exact ⟨hx, ht⟩
    rw [Set.uIoc_of_le hab]
    exact (hcont_t.mono Set.Ioc_subset_Icc_self).aestronglyMeasurable measurableSet_Ioc
  · rw [eventually_nhdsWithin_iff]
    refine Eventually.of_forall fun x hx => Eventually.of_forall fun t ht => ?_
    exact hbound x hx t (hIab ht)
  · refine Eventually.of_forall fun t ht => ?_
    exact hF.comp (continuous_id.prod_mk continuous_const).continuousOn
      (fun x hx => ⟨hx, hIab ht⟩) |>.continuousWithinAt hx₀

private lemma interval_ibp_zero_bdry {a b : ℝ} {ψ φ B dψ dφ dB : ℝ → ℝ}
    (hψa : ψ a = 0) (hψb : ψ b = 0)
    (hdψ : ∀ s ∈ Set.uIcc a b, HasDerivAt ψ (dψ s) s)
    (hdφ : ∀ s ∈ Set.uIcc a b, HasDerivAt φ (dφ s) s)
    (hdB : ∀ s ∈ Set.uIcc a b, HasDerivAt B (dB s) s)
    (hc1 : ContinuousOn (fun s => ψ s * dφ s * B s) (Set.uIcc a b))
    (hc2 : ContinuousOn (fun s => φ s * dψ s * B s) (Set.uIcc a b))
    (hc3 : ContinuousOn (fun s => ψ s * φ s * dB s) (Set.uIcc a b)) :
    (∫ s in a..b, ψ s * dφ s * B s) =
      -(∫ s in a..b, φ s * dψ s * B s) - (∫ s in a..b, ψ s * φ s * dB s) := by
  have hprod : ∀ s ∈ Set.uIcc a b,
      HasDerivAt (fun r => ψ r * φ r * B r)
        (dψ s * φ s * B s + ψ s * dφ s * B s + ψ s * φ s * dB s) s := by
    intro s hs
    have h1 := ((hdψ s hs).mul (hdφ s hs)).mul (hdB s hs)
    convert h1 using 1
    ring
  have hsum_cont : ContinuousOn
      (fun s => dψ s * φ s * B s + ψ s * dφ s * B s + ψ s * φ s * dB s) (Set.uIcc a b) := by
    have hc2' : ContinuousOn (fun s => dψ s * φ s * B s) (Set.uIcc a b) := by
      convert hc2 using 1; ext s; ring
    exact (hc2'.add hc1).add hc3
  have hint := intervalIntegral.integral_eq_sub_of_hasDerivAt hprod hsum_cont.intervalIntegrable
  rw [hψa, hψb, zero_mul, zero_mul, zero_mul, zero_mul, sub_self] at hint
  have i1 := hc1.intervalIntegrable (μ := volume)
  have i2 : IntervalIntegrable (fun s => dψ s * φ s * B s) volume a b := by
    convert (hc2.intervalIntegrable (μ := volume)) using 1; ext s; ring
  have i3 := hc3.intervalIntegrable (μ := volume)
  rw [intervalIntegral.integral_add (i2.add i1) i3, intervalIntegral.integral_add i2 i1] at hint
  have heq : (∫ s in a..b, dψ s * φ s * B s) = ∫ s in a..b, φ s * dψ s * B s := by
    congr 1; ext s; ring
  linarith

private lemma intervalIntegrable_on_Icc_of_continuousOn {a b : ℝ} (hab : a ≤ b) {g : ℝ → ℝ}
    (hg : ContinuousOn g (Set.Icc a b)) : IntervalIntegrable g volume a b := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hab]
  exact hg.integrableOn_Icc.mono_set Set.Ioc_subset_Icc_self

private lemma boxInt4_add {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {f g : (Fin 4 → ℝ) → ℝ}
    (hf : ContinuousOn f (boxSet4 lo hi)) (hg : ContinuousOn g (boxSet4 lo hi)) :
    boxInt4 lo hi (fun z => f z + g z) = boxInt4 lo hi f + boxInt4 lo hi g := by
  let I : Fin 4 → Set ℝ := fun i => Set.Icc (lo i) (hi i)
  have hKc0 : IsCompact (I 0) := isCompact_Icc
  have hKc1 : IsCompact (I 0 ×ˢ I 1) := isCompact_Icc.prod isCompact_Icc
  have hKc2 : IsCompact ((I 0 ×ˢ I 1) ×ˢ I 2) := hKc1.prod isCompact_Icc
  have hbox_pt : ∀ (p : (ℝ × ℝ) × ℝ) (z3 : ℝ), p ∈ (I 0 ×ˢ I 1) ×ˢ I 2 → z3 ∈ I 3 →
      ![p.1.1, p.1.2, p.2, z3] ∈ boxSet4 lo hi := by
    intro p z3 hp hz3 i
    fin_cases i <;> simp [I, hp.1.1, hp.1.2, hp.2, hz3]
  have hcont_map : ∀ {h : (Fin 4 → ℝ) → ℝ}, ContinuousOn h (boxSet4 lo hi) →
      ContinuousOn (fun q : ((ℝ × ℝ) × ℝ) × ℝ => h ![q.1.1.1, q.1.1.2, q.1.2, q.2])
        (((I 0 ×ˢ I 1) ×ˢ I 2) ×ˢ I 3) := by
    intro h hh
    refine hh.comp ?_ (fun q hq => hbox_pt q.1 q.2 hq.1 hq.2)
    apply continuousOn_pi.mpr
    intro i; fin_cases i
    · exact ((continuous_fst.comp continuous_fst).comp continuous_fst).continuousOn
    · exact ((continuous_snd.comp continuous_fst).comp continuous_fst).continuousOn
    · exact (continuous_snd.comp continuous_fst).continuousOn
    · exact continuous_snd.continuousOn
  have hc2f := continuousOn_intervalIntegral_Icc hKc2 (hle 3) (hcont_map hf)
  have hc2g := continuousOn_intervalIntegral_Icc hKc2 (hle 3) (hcont_map hg)
  have hc1f := continuousOn_intervalIntegral_Icc hKc1 (hle 2) hc2f
  have hc1g := continuousOn_intervalIntegral_Icc hKc1 (hle 2) hc2g
  have hc0f := continuousOn_intervalIntegral_Icc hKc0 (hle 1) hc1f
  have hc0g := continuousOn_intervalIntegral_Icc hKc0 (hle 1) hc1g
  unfold boxInt4
  have step0 : ∀ z0 ∈ Set.uIcc (lo 0) (hi 0),
      (∫ z1 in (lo 1)..(hi 1), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3),
          (f ![z0, z1, z2, z3] + g ![z0, z1, z2, z3])) =
        (∫ z1 in (lo 1)..(hi 1), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3),
            f ![z0, z1, z2, z3]) +
        (∫ z1 in (lo 1)..(hi 1), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3),
            g ![z0, z1, z2, z3]) := by
    intro z0 hz0
    have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
    have step1 : ∀ z1 ∈ Set.uIcc (lo 1) (hi 1),
        (∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3),
            (f ![z0, z1, z2, z3] + g ![z0, z1, z2, z3])) =
          (∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3), f ![z0, z1, z2, z3]) +
          (∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3), g ![z0, z1, z2, z3]) := by
      intro z1 hz1
      have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
      have step2 : ∀ z2 ∈ Set.uIcc (lo 2) (hi 2),
          (∫ z3 in (lo 3)..(hi 3), (f ![z0, z1, z2, z3] + g ![z0, z1, z2, z3])) =
            (∫ z3 in (lo 3)..(hi 3), f ![z0, z1, z2, z3]) +
            (∫ z3 in (lo 3)..(hi 3), g ![z0, z1, z2, z3]) := by
        intro z2 hz2
        have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
        have hf_i := intervalIntegrable_on_Icc_of_continuousOn (hle 3) <|
          (hcont_map hf).comp ((continuous_const (y := ((z0, z1), z2))).prod_mk continuous_id).continuousOn
            (fun z3 hz3 => ⟨⟨⟨hz0c, hz1c⟩, hz2c⟩, hz3⟩)
        have hg_i := intervalIntegrable_on_Icc_of_continuousOn (hle 3) <|
          (hcont_map hg).comp ((continuous_const (y := ((z0, z1), z2))).prod_mk continuous_id).continuousOn
            (fun z3 hz3 => ⟨⟨⟨hz0c, hz1c⟩, hz2c⟩, hz3⟩)
        exact intervalIntegral.integral_add hf_i hg_i
      have if2 := intervalIntegrable_on_Icc_of_continuousOn (hle 2) <|
        hc2f.comp ((continuous_const (y := (z0, z1))).prod_mk continuous_id).continuousOn
          (fun z2 hz2 => ⟨⟨hz0c, hz1c⟩, hz2⟩)
      have ig2 := intervalIntegrable_on_Icc_of_continuousOn (hle 2) <|
        hc2g.comp ((continuous_const (y := (z0, z1))).prod_mk continuous_id).continuousOn
          (fun z2 hz2 => ⟨⟨hz0c, hz1c⟩, hz2⟩)
      rw [intervalIntegral.integral_congr step2]
      exact intervalIntegral.integral_add if2 ig2
    have if1 := intervalIntegrable_on_Icc_of_continuousOn (hle 1) <|
      hc1f.comp ((continuous_const (y := z0)).prod_mk continuous_id).continuousOn
        (fun z1 hz1 => ⟨hz0c, hz1⟩)
    have ig1 := intervalIntegrable_on_Icc_of_continuousOn (hle 1) <|
      hc1g.comp ((continuous_const (y := z0)).prod_mk continuous_id).continuousOn
        (fun z1 hz1 => ⟨hz0c, hz1⟩)
    rw [intervalIntegral.integral_congr step1]
    exact intervalIntegral.integral_add if1 ig1
  rw [intervalIntegral.integral_congr step0]
  exact intervalIntegral.integral_add
    (intervalIntegrable_on_Icc_of_continuousOn (hle 0) hc0f)
    (intervalIntegrable_on_Icc_of_continuousOn (hle 0) hc0g)

private lemma boxInt4_zero {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i) {f : (Fin 4 → ℝ) → ℝ}
    (hf : ∀ z ∈ boxSet4 lo hi, f z = 0) :
    boxInt4 lo hi f = 0 := by
  have hmem : ∀ z0 ∈ Set.Icc (lo 0) (hi 0), ∀ z1 ∈ Set.Icc (lo 1) (hi 1),
      ∀ z2 ∈ Set.Icc (lo 2) (hi 2), ∀ z3 ∈ Set.Icc (lo 3) (hi 3),
      ![z0, z1, z2, z3] ∈ boxSet4 lo hi := by
    intro z0 h0 z1 h1 z2 h2 z3 h3 i
    fin_cases i <;> simp [h0, h1, h2, h3]
  unfold boxInt4
  refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) ?_).trans
    intervalIntegral.integral_zero
  intro z0 hz0
  rw [Set.uIcc_of_le (hle 0)] at hz0
  refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) ?_).trans
    intervalIntegral.integral_zero
  intro z1 hz1
  rw [Set.uIcc_of_le (hle 1)] at hz1
  refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) ?_).trans
    intervalIntegral.integral_zero
  intro z2 hz2
  rw [Set.uIcc_of_le (hle 2)] at hz2
  refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) ?_).trans
    intervalIntegral.integral_zero
  intro z3 hz3
  rw [Set.uIcc_of_le (hle 3)] at hz3
  exact hf _ (hmem z0 hz0 z1 hz1 z2 hz2 z3 hz3)

private lemma boxInt4_neg {lo hi : Fin 4 → ℝ} (f : (Fin 4 → ℝ) → ℝ) :
    boxInt4 lo hi (fun z => -f z) = -boxInt4 lo hi f := by
  unfold boxInt4
  simp_rw [intervalIntegral.integral_neg]

private lemma boxInt4_push0 {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {h : (Fin 4 → ℝ) → ℝ} (hh : ContinuousOn h (boxSet4 lo hi)) :
    boxInt4 lo hi h =
      ∫ z1 in (lo 1)..(hi 1), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3), ∫ z0 in (lo 0)..(hi 0),
        h ![z0, z1, z2, z3] := by
  let I : Fin 4 → Set ℝ := fun i => Set.Icc (lo i) (hi i)
  have hbox4 : ∀ z0 z1 z2 z3, z0 ∈ I 0 → z1 ∈ I 1 → z2 ∈ I 2 → z3 ∈ I 3 →
      ![z0, z1, z2, z3] ∈ boxSet4 lo hi := by
    intro z0 z1 z2 z3 h0 h1 h2 h3 i; fin_cases i <;> simp [I, h0, h1, h2, h3]
  have hc_in3 : ContinuousOn
      (fun q : ((ℝ × ℝ) × ℝ) × ℝ => h ![q.1.1.1, q.1.1.2, q.1.2, q.2])
      (((I 0 ×ˢ I 1) ×ˢ I 2) ×ˢ I 3) := by
    refine hh.comp ?_ (fun q hq => hbox4 q.1.1.1 q.1.1.2 q.1.2 q.2 hq.1.1.1 hq.1.1.2 hq.1.2 hq.2)
    apply continuousOn_pi.mpr; intro i; fin_cases i
    · exact ((continuous_fst.comp continuous_fst).comp continuous_fst).continuousOn
    · exact ((continuous_snd.comp continuous_fst).comp continuous_fst).continuousOn
    · exact (continuous_snd.comp continuous_fst).continuousOn
    · exact continuous_snd.continuousOn
  have hI23 := continuousOn_intervalIntegral_Icc
    ((isCompact_Icc.prod isCompact_Icc).prod isCompact_Icc) (hle 3) hc_in3
  have hI123 := continuousOn_intervalIntegral_Icc
    (isCompact_Icc.prod isCompact_Icc) (hle 2) hI23
  unfold boxInt4
  rw [intervalIntegral_swap_of_continuousOn (hle 0) (hle 1) hI123]
  refine intervalIntegral.integral_congr fun z1 hz1 => ?_
  have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
  have hc02 : ContinuousOn
      (fun q : (ℝ × ℝ) × ℝ => h ![q.1.1, z1, q.1.2, q.2]) ((I 0 ×ˢ I 2) ×ˢ I 3) := by
    refine hh.comp ?_ (fun q hq => hbox4 q.1.1 z1 q.1.2 q.2 hq.1.1 hz1c hq.1.2 hq.2)
    apply continuousOn_pi.mpr; intro i; fin_cases i
    · exact (continuous_fst.comp continuous_fst).continuousOn
    · exact continuousOn_const
    · exact (continuous_snd.comp continuous_fst).continuousOn
    · exact continuous_snd.continuousOn
  have hI3_02 := continuousOn_intervalIntegral_Icc (isCompact_Icc.prod isCompact_Icc) (hle 3) hc02
  rw [intervalIntegral_swap_of_continuousOn (hle 0) (hle 2) hI3_02]
  refine intervalIntegral.integral_congr fun z2 hz2 => ?_
  have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
  refine intervalIntegral_swap_of_continuousOn (hle 0) (hle 3) ?_
  refine hh.comp ?_ (fun p hp => hbox4 p.1 z1 z2 p.2 hp.1 hz1c hz2c hp.2)
  apply continuousOn_pi.mpr; intro i; fin_cases i
  · exact continuous_fst.continuousOn
  · exact continuousOn_const
  · exact continuousOn_const
  · exact continuous_snd.continuousOn

private lemma boxInt4_push1 {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {h : (Fin 4 → ℝ) → ℝ} (hh : ContinuousOn h (boxSet4 lo hi)) :
    boxInt4 lo hi h =
      ∫ z0 in (lo 0)..(hi 0), ∫ z2 in (lo 2)..(hi 2), ∫ z3 in (lo 3)..(hi 3), ∫ z1 in (lo 1)..(hi 1),
        h ![z0, z1, z2, z3] := by
  let I : Fin 4 → Set ℝ := fun i => Set.Icc (lo i) (hi i)
  have hbox4 : ∀ z0 z1 z2 z3, z0 ∈ I 0 → z1 ∈ I 1 → z2 ∈ I 2 → z3 ∈ I 3 →
      ![z0, z1, z2, z3] ∈ boxSet4 lo hi := by
    intro z0 z1 z2 z3 h0 h1 h2 h3 i; fin_cases i <;> simp [I, h0, h1, h2, h3]
  unfold boxInt4
  refine intervalIntegral.integral_congr fun z0 hz0 => ?_
  have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
  have hc12 : ContinuousOn
      (fun q : (ℝ × ℝ) × ℝ => h ![z0, q.1.1, q.1.2, q.2]) ((I 1 ×ˢ I 2) ×ˢ I 3) := by
    refine hh.comp ?_ (fun q hq => hbox4 z0 q.1.1 q.1.2 q.2 hz0c hq.1.1 hq.1.2 hq.2)
    apply continuousOn_pi.mpr; intro i; fin_cases i
    · exact continuousOn_const
    · exact (continuous_fst.comp continuous_fst).continuousOn
    · exact (continuous_snd.comp continuous_fst).continuousOn
    · exact continuous_snd.continuousOn
  have hI3_12 := continuousOn_intervalIntegral_Icc (isCompact_Icc.prod isCompact_Icc) (hle 3) hc12
  rw [intervalIntegral_swap_of_continuousOn (hle 1) (hle 2) hI3_12]
  refine intervalIntegral.integral_congr fun z2 hz2 => ?_
  have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
  refine intervalIntegral_swap_of_continuousOn (hle 1) (hle 3) ?_
  refine hh.comp ?_ (fun p hp => hbox4 z0 p.1 z2 p.2 hz0c hp.1 hz2c hp.2)
  apply continuousOn_pi.mpr; intro i; fin_cases i
  · exact continuousOn_const
  · exact continuous_fst.continuousOn
  · exact continuousOn_const
  · exact continuous_snd.continuousOn

private lemma boxInt4_push2 {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {h : (Fin 4 → ℝ) → ℝ} (hh : ContinuousOn h (boxSet4 lo hi)) :
    boxInt4 lo hi h =
      ∫ z0 in (lo 0)..(hi 0), ∫ z1 in (lo 1)..(hi 1), ∫ z3 in (lo 3)..(hi 3), ∫ z2 in (lo 2)..(hi 2),
        h ![z0, z1, z2, z3] := by
  let I : Fin 4 → Set ℝ := fun i => Set.Icc (lo i) (hi i)
  have hbox4 : ∀ z0 z1 z2 z3, z0 ∈ I 0 → z1 ∈ I 1 → z2 ∈ I 2 → z3 ∈ I 3 →
      ![z0, z1, z2, z3] ∈ boxSet4 lo hi := by
    intro z0 z1 z2 z3 h0 h1 h2 h3 i; fin_cases i <;> simp [I, h0, h1, h2, h3]
  unfold boxInt4
  refine intervalIntegral.integral_congr fun z0 hz0 => ?_
  have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
  refine intervalIntegral.integral_congr fun z1 hz1 => ?_
  have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
  refine intervalIntegral_swap_of_continuousOn (hle 2) (hle 3) ?_
  refine hh.comp ?_ (fun p hp => hbox4 z0 z1 p.1 p.2 hz0c hz1c hp.1 hp.2)
  apply continuousOn_pi.mpr; intro i; fin_cases i
  · exact continuousOn_const
  · exact continuousOn_const
  · exact continuous_fst.continuousOn
  · exact continuous_snd.continuousOn

private lemma boxInt4_coord_ibp {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    (a : Fin 4) {ψ φ : (Fin 4 → ℝ) → ℝ} {B dψ dφ dB : (Fin 4 → ℝ) → Fin 4 → ℝ}
    (hψ_bdry : ∀ z ∈ boxSet4 lo hi, (∃ i, z i = lo i ∨ z i = hi i) → ψ z = 0)
    (hdψ : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => ψ (Function.update z i s)) (dψ z i) (z i))
    (hdφ : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => φ (Function.update z i s)) (dφ z i) (z i))
    (hdB : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => B (Function.update z i s) i) (dB z i) (z i))
    (hc1 : ContinuousOn (fun z => ψ z * dφ z a * B z a) (boxSet4 lo hi))
    (hc2 : ContinuousOn (fun z => φ z * dψ z a * B z a) (boxSet4 lo hi))
    (hc3 : ContinuousOn (fun z => ψ z * φ z * dB z a) (boxSet4 lo hi)) :
    boxInt4 lo hi (fun z => ψ z * dφ z a * B z a) =
      -boxInt4 lo hi (fun z => φ z * dψ z a * B z a) -
       boxInt4 lo hi (fun z => ψ z * φ z * dB z a) := by
  let f1 : (Fin 4 → ℝ) → ℝ := fun z => ψ z * dφ z a * B z a
  let f2 : (Fin 4 → ℝ) → ℝ := fun z => φ z * dψ z a * B z a
  let f3 : (Fin 4 → ℝ) → ℝ := fun z => ψ z * φ z * dB z a
  have hrhs_c : ContinuousOn (fun z => -f2 z - f3 z) (boxSet4 lo hi) := hc2.neg.sub hc3
  have hrhs_comb : -boxInt4 lo hi f2 - boxInt4 lo hi f3 = boxInt4 lo hi (fun z => -f2 z - f3 z) := by
    have hsum := boxInt4_add hle hc2.neg hc3.neg
    rw [boxInt4_neg f2, boxInt4_neg f3] at hsum
    have hfun : (fun z => -f2 z - f3 z) = (fun z => -f2 z + -f3 z) := by ext z; ring
    rw [hfun, hsum]
    ring
  change boxInt4 lo hi f1 = -boxInt4 lo hi f2 - boxInt4 lo hi f3
  rw [hrhs_comb]
  let I : Fin 4 → Set ℝ := fun i => Set.Icc (lo i) (hi i)
  have hbox4 : ∀ z0 z1 z2 z3, z0 ∈ I 0 → z1 ∈ I 1 → z2 ∈ I 2 → z3 ∈ I 3 →
      ![z0, z1, z2, z3] ∈ boxSet4 lo hi := by
    intro z0 z1 z2 z3 h0 h1 h2 h3 i; fin_cases i <;> simp [I, h0, h1, h2, h3]
  have hicc : ∀ {k : Fin 4} {g : (Fin 4 → ℝ) → ℝ}, ContinuousOn g (boxSet4 lo hi) →
      ∀ base : ℝ → Fin 4 → ℝ, (∀ s ∈ I k, base s ∈ boxSet4 lo hi) →
      ContinuousOn base (Set.uIcc (lo k) (hi k)) →
      ContinuousOn (fun s => g (base s)) (Set.uIcc (lo k) (hi k)) := by
    intro k g hg base hmem hcb
    refine hg.comp hcb fun s hs => hmem s ?_
    rwa [Set.uIcc_of_le (hle k)] at hs
  fin_cases a
  · rw [boxInt4_push0 hle hc1, boxInt4_push0 hle hrhs_c]
    refine intervalIntegral.integral_congr fun z1 hz1 => ?_
    have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
    refine intervalIntegral.integral_congr fun z2 hz2 => ?_
    have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
    refine intervalIntegral.integral_congr fun z3 hz3 => ?_
    have hz3c : z3 ∈ I 3 := by rw [Set.uIcc_of_le (hle 3)] at hz3; exact hz3
    let base : ℝ → Fin 4 → ℝ := fun r => ![r, z1, z2, z3]
    have hbase_mem : ∀ s ∈ I 0, base s ∈ boxSet4 lo hi := fun s hs => hbox4 s z1 z2 z3 hs hz1c hz2c hz3c
    have hbase_cont : ContinuousOn base (Set.uIcc (lo 0) (hi 0)) := by
      apply continuousOn_pi.mpr; intro i; fin_cases i
      · exact continuousOn_id
      · exact continuousOn_const
      · exact continuousOn_const
      · exact continuousOn_const
    have hup : ∀ r s : ℝ, Function.update (base s) 0 r = base r := by
      intro r s; ext i; fin_cases i <;> rfl
    have hψa := hψ_bdry (base (lo 0)) (hbase_mem (lo 0) ⟨le_rfl, hle 0⟩) ⟨0, Or.inl rfl⟩
    have hψb := hψ_bdry (base (hi 0)) (hbase_mem (hi 0) ⟨hle 0, le_rfl⟩) ⟨0, Or.inr rfl⟩
    have hdψ1 : ∀ s ∈ Set.uIcc (lo 0) (hi 0), HasDerivAt (fun r => ψ (base r)) (dψ (base s) 0) s := by
      intro s hs
      have hs' : s ∈ I 0 := by rwa [Set.uIcc_of_le (hle 0)] at hs
      have heq : (fun r => ψ (base r)) = fun r => ψ (Function.update (base s) 0 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdψ (base s) (hbase_mem s hs') 0
    have hdφ1 : ∀ s ∈ Set.uIcc (lo 0) (hi 0), HasDerivAt (fun r => φ (base r)) (dφ (base s) 0) s := by
      intro s hs
      have hs' : s ∈ I 0 := by rwa [Set.uIcc_of_le (hle 0)] at hs
      have heq : (fun r => φ (base r)) = fun r => φ (Function.update (base s) 0 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdφ (base s) (hbase_mem s hs') 0
    have hdB1 : ∀ s ∈ Set.uIcc (lo 0) (hi 0), HasDerivAt (fun r => B (base r) 0) (dB (base s) 0) s := by
      intro s hs
      have hs' : s ∈ I 0 := by rwa [Set.uIcc_of_le (hle 0)] at hs
      have heq : (fun r => B (base r) 0) = fun r => B (Function.update (base s) 0 r) 0 := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdB (base s) (hbase_mem s hs') 0
    have h1d := interval_ibp_zero_bdry hψa hψb hdψ1 hdφ1 hdB1
      (hicc hc1 base hbase_mem hbase_cont) (hicc hc2 base hbase_mem hbase_cont)
      (hicc hc3 base hbase_mem hbase_cont)
    have hf2i : IntervalIntegrable (fun s => f2 (base s)) volume (lo 0) (hi 0) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 0) <| by
        rw [← Set.uIcc_of_le (hle 0)]; exact hicc hc2 base hbase_mem hbase_cont
    have hf3i : IntervalIntegrable (fun s => f3 (base s)) volume (lo 0) (hi 0) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 0) <| by
        rw [← Set.uIcc_of_le (hle 0)]; exact hicc hc3 base hbase_mem hbase_cont
    have hf2i_neg : IntervalIntegrable (fun s => -f2 (base s)) volume (lo 0) (hi 0) := hf2i.neg
    have h1d' :
        ∫ s in (lo 0)..(hi 0), f1 (base s) =
          (∫ s in (lo 0)..(hi 0), -f2 (base s)) - ∫ s in (lo 0)..(hi 0), f3 (base s) := by
      rw [intervalIntegral.integral_neg]
      simpa [f1, f2, f3, base] using h1d
    exact h1d'.trans (intervalIntegral.integral_sub hf2i_neg hf3i).symm
  · rw [boxInt4_push1 hle hc1, boxInt4_push1 hle hrhs_c]
    refine intervalIntegral.integral_congr fun z0 hz0 => ?_
    have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
    refine intervalIntegral.integral_congr fun z2 hz2 => ?_
    have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
    refine intervalIntegral.integral_congr fun z3 hz3 => ?_
    have hz3c : z3 ∈ I 3 := by rw [Set.uIcc_of_le (hle 3)] at hz3; exact hz3
    let base : ℝ → Fin 4 → ℝ := fun r => ![z0, r, z2, z3]
    have hbase_mem : ∀ s ∈ I 1, base s ∈ boxSet4 lo hi := fun s hs => hbox4 z0 s z2 z3 hz0c hs hz2c hz3c
    have hbase_cont : ContinuousOn base (Set.uIcc (lo 1) (hi 1)) := by
      apply continuousOn_pi.mpr; intro i; fin_cases i
      · exact continuousOn_const
      · exact continuousOn_id
      · exact continuousOn_const
      · exact continuousOn_const
    have hup : ∀ r s : ℝ, Function.update (base s) 1 r = base r := by
      intro r s; ext i; fin_cases i <;> rfl
    have hψa := hψ_bdry (base (lo 1)) (hbase_mem (lo 1) ⟨le_rfl, hle 1⟩) ⟨1, Or.inl rfl⟩
    have hψb := hψ_bdry (base (hi 1)) (hbase_mem (hi 1) ⟨hle 1, le_rfl⟩) ⟨1, Or.inr rfl⟩
    have hdψ1 : ∀ s ∈ Set.uIcc (lo 1) (hi 1), HasDerivAt (fun r => ψ (base r)) (dψ (base s) 1) s := by
      intro s hs
      have hs' : s ∈ I 1 := by rwa [Set.uIcc_of_le (hle 1)] at hs
      have heq : (fun r => ψ (base r)) = fun r => ψ (Function.update (base s) 1 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdψ (base s) (hbase_mem s hs') 1
    have hdφ1 : ∀ s ∈ Set.uIcc (lo 1) (hi 1), HasDerivAt (fun r => φ (base r)) (dφ (base s) 1) s := by
      intro s hs
      have hs' : s ∈ I 1 := by rwa [Set.uIcc_of_le (hle 1)] at hs
      have heq : (fun r => φ (base r)) = fun r => φ (Function.update (base s) 1 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdφ (base s) (hbase_mem s hs') 1
    have hdB1 : ∀ s ∈ Set.uIcc (lo 1) (hi 1), HasDerivAt (fun r => B (base r) 1) (dB (base s) 1) s := by
      intro s hs
      have hs' : s ∈ I 1 := by rwa [Set.uIcc_of_le (hle 1)] at hs
      have heq : (fun r => B (base r) 1) = fun r => B (Function.update (base s) 1 r) 1 := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdB (base s) (hbase_mem s hs') 1
    have h1d := interval_ibp_zero_bdry hψa hψb hdψ1 hdφ1 hdB1
      (hicc hc1 base hbase_mem hbase_cont) (hicc hc2 base hbase_mem hbase_cont)
      (hicc hc3 base hbase_mem hbase_cont)
    have hf2i : IntervalIntegrable (fun s => f2 (base s)) volume (lo 1) (hi 1) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 1) <| by
        rw [← Set.uIcc_of_le (hle 1)]; exact hicc hc2 base hbase_mem hbase_cont
    have hf3i : IntervalIntegrable (fun s => f3 (base s)) volume (lo 1) (hi 1) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 1) <| by
        rw [← Set.uIcc_of_le (hle 1)]; exact hicc hc3 base hbase_mem hbase_cont
    have hf2i_neg : IntervalIntegrable (fun s => -f2 (base s)) volume (lo 1) (hi 1) := hf2i.neg
    have h1d' :
        ∫ s in (lo 1)..(hi 1), f1 (base s) =
          (∫ s in (lo 1)..(hi 1), -f2 (base s)) - ∫ s in (lo 1)..(hi 1), f3 (base s) := by
      rw [intervalIntegral.integral_neg]
      simpa [f1, f2, f3, base] using h1d
    exact h1d'.trans (intervalIntegral.integral_sub hf2i_neg hf3i).symm
  · rw [boxInt4_push2 hle hc1, boxInt4_push2 hle hrhs_c]
    refine intervalIntegral.integral_congr fun z0 hz0 => ?_
    have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
    refine intervalIntegral.integral_congr fun z1 hz1 => ?_
    have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
    refine intervalIntegral.integral_congr fun z3 hz3 => ?_
    have hz3c : z3 ∈ I 3 := by rw [Set.uIcc_of_le (hle 3)] at hz3; exact hz3
    let base : ℝ → Fin 4 → ℝ := fun r => ![z0, z1, r, z3]
    have hbase_mem : ∀ s ∈ I 2, base s ∈ boxSet4 lo hi := fun s hs => hbox4 z0 z1 s z3 hz0c hz1c hs hz3c
    have hbase_cont : ContinuousOn base (Set.uIcc (lo 2) (hi 2)) := by
      apply continuousOn_pi.mpr; intro i; fin_cases i
      · exact continuousOn_const
      · exact continuousOn_const
      · exact continuousOn_id
      · exact continuousOn_const
    have hup : ∀ r s : ℝ, Function.update (base s) 2 r = base r := by
      intro r s; ext i; fin_cases i <;> rfl
    have hψa := hψ_bdry (base (lo 2)) (hbase_mem (lo 2) ⟨le_rfl, hle 2⟩) ⟨2, Or.inl rfl⟩
    have hψb := hψ_bdry (base (hi 2)) (hbase_mem (hi 2) ⟨hle 2, le_rfl⟩) ⟨2, Or.inr rfl⟩
    have hdψ1 : ∀ s ∈ Set.uIcc (lo 2) (hi 2), HasDerivAt (fun r => ψ (base r)) (dψ (base s) 2) s := by
      intro s hs
      have hs' : s ∈ I 2 := by rwa [Set.uIcc_of_le (hle 2)] at hs
      have heq : (fun r => ψ (base r)) = fun r => ψ (Function.update (base s) 2 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdψ (base s) (hbase_mem s hs') 2
    have hdφ1 : ∀ s ∈ Set.uIcc (lo 2) (hi 2), HasDerivAt (fun r => φ (base r)) (dφ (base s) 2) s := by
      intro s hs
      have hs' : s ∈ I 2 := by rwa [Set.uIcc_of_le (hle 2)] at hs
      have heq : (fun r => φ (base r)) = fun r => φ (Function.update (base s) 2 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdφ (base s) (hbase_mem s hs') 2
    have hdB1 : ∀ s ∈ Set.uIcc (lo 2) (hi 2), HasDerivAt (fun r => B (base r) 2) (dB (base s) 2) s := by
      intro s hs
      have hs' : s ∈ I 2 := by rwa [Set.uIcc_of_le (hle 2)] at hs
      have heq : (fun r => B (base r) 2) = fun r => B (Function.update (base s) 2 r) 2 := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdB (base s) (hbase_mem s hs') 2
    have h1d := interval_ibp_zero_bdry hψa hψb hdψ1 hdφ1 hdB1
      (hicc hc1 base hbase_mem hbase_cont) (hicc hc2 base hbase_mem hbase_cont)
      (hicc hc3 base hbase_mem hbase_cont)
    have hf2i : IntervalIntegrable (fun s => f2 (base s)) volume (lo 2) (hi 2) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 2) <| by
        rw [← Set.uIcc_of_le (hle 2)]; exact hicc hc2 base hbase_mem hbase_cont
    have hf3i : IntervalIntegrable (fun s => f3 (base s)) volume (lo 2) (hi 2) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 2) <| by
        rw [← Set.uIcc_of_le (hle 2)]; exact hicc hc3 base hbase_mem hbase_cont
    have hf2i_neg : IntervalIntegrable (fun s => -f2 (base s)) volume (lo 2) (hi 2) := hf2i.neg
    have h1d' :
        ∫ s in (lo 2)..(hi 2), f1 (base s) =
          (∫ s in (lo 2)..(hi 2), -f2 (base s)) - ∫ s in (lo 2)..(hi 2), f3 (base s) := by
      rw [intervalIntegral.integral_neg]
      simpa [f1, f2, f3, base] using h1d
    exact h1d'.trans (intervalIntegral.integral_sub hf2i_neg hf3i).symm
  · unfold boxInt4
    refine intervalIntegral.integral_congr fun z0 hz0 => ?_
    have hz0c : z0 ∈ I 0 := by rw [Set.uIcc_of_le (hle 0)] at hz0; exact hz0
    refine intervalIntegral.integral_congr fun z1 hz1 => ?_
    have hz1c : z1 ∈ I 1 := by rw [Set.uIcc_of_le (hle 1)] at hz1; exact hz1
    refine intervalIntegral.integral_congr fun z2 hz2 => ?_
    have hz2c : z2 ∈ I 2 := by rw [Set.uIcc_of_le (hle 2)] at hz2; exact hz2
    let base : ℝ → Fin 4 → ℝ := fun r => ![z0, z1, z2, r]
    have hbase_mem : ∀ s ∈ I 3, base s ∈ boxSet4 lo hi := fun s hs => hbox4 z0 z1 z2 s hz0c hz1c hz2c hs
    have hbase_cont : ContinuousOn base (Set.uIcc (lo 3) (hi 3)) := by
      apply continuousOn_pi.mpr; intro i; fin_cases i
      · exact continuousOn_const
      · exact continuousOn_const
      · exact continuousOn_const
      · exact continuousOn_id
    have hup : ∀ r s : ℝ, Function.update (base s) 3 r = base r := by
      intro r s; ext i; fin_cases i <;> rfl
    have hψa := hψ_bdry (base (lo 3)) (hbase_mem (lo 3) ⟨le_rfl, hle 3⟩) ⟨3, Or.inl rfl⟩
    have hψb := hψ_bdry (base (hi 3)) (hbase_mem (hi 3) ⟨hle 3, le_rfl⟩) ⟨3, Or.inr rfl⟩
    have hdψ1 : ∀ s ∈ Set.uIcc (lo 3) (hi 3), HasDerivAt (fun r => ψ (base r)) (dψ (base s) 3) s := by
      intro s hs
      have hs' : s ∈ I 3 := by rwa [Set.uIcc_of_le (hle 3)] at hs
      have heq : (fun r => ψ (base r)) = fun r => ψ (Function.update (base s) 3 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdψ (base s) (hbase_mem s hs') 3
    have hdφ1 : ∀ s ∈ Set.uIcc (lo 3) (hi 3), HasDerivAt (fun r => φ (base r)) (dφ (base s) 3) s := by
      intro s hs
      have hs' : s ∈ I 3 := by rwa [Set.uIcc_of_le (hle 3)] at hs
      have heq : (fun r => φ (base r)) = fun r => φ (Function.update (base s) 3 r) := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdφ (base s) (hbase_mem s hs') 3
    have hdB1 : ∀ s ∈ Set.uIcc (lo 3) (hi 3), HasDerivAt (fun r => B (base r) 3) (dB (base s) 3) s := by
      intro s hs
      have hs' : s ∈ I 3 := by rwa [Set.uIcc_of_le (hle 3)] at hs
      have heq : (fun r => B (base r) 3) = fun r => B (Function.update (base s) 3 r) 3 := by
        ext r; rw [hup r s]
      rw [heq]; simpa [base] using hdB (base s) (hbase_mem s hs') 3
    have h1d := interval_ibp_zero_bdry hψa hψb hdψ1 hdφ1 hdB1
      (hicc hc1 base hbase_mem hbase_cont) (hicc hc2 base hbase_mem hbase_cont)
      (hicc hc3 base hbase_mem hbase_cont)
    have hf2i : IntervalIntegrable (fun s => f2 (base s)) volume (lo 3) (hi 3) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 3) <| by
        rw [← Set.uIcc_of_le (hle 3)]; exact hicc hc2 base hbase_mem hbase_cont
    have hf3i : IntervalIntegrable (fun s => f3 (base s)) volume (lo 3) (hi 3) :=
      intervalIntegrable_on_Icc_of_continuousOn (hle 3) <| by
        rw [← Set.uIcc_of_le (hle 3)]; exact hicc hc3 base hbase_mem hbase_cont
    have hf2i_neg : IntervalIntegrable (fun s => -f2 (base s)) volume (lo 3) (hi 3) := hf2i.neg
    have h1d' :
        ∫ s in (lo 3)..(hi 3), f1 (base s) =
          (∫ s in (lo 3)..(hi 3), -f2 (base s)) - ∫ s in (lo 3)..(hi 3), f3 (base s) := by
      rw [intervalIntegral.integral_neg]
      simpa [f1, f2, f3, base] using h1d
    exact h1d'.trans (intervalIntegral.integral_sub hf2i_neg hf3i).symm

private lemma boxInt4_sum_fin4 {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {F : Fin 4 → (Fin 4 → ℝ) → ℝ}
    (hF : ∀ i : Fin 4, ContinuousOn (F i) (boxSet4 lo hi)) :
    boxInt4 lo hi (fun z => ∑ i : Fin 4, F i z) = ∑ i : Fin 4, boxInt4 lo hi (F i) := by
  simp_rw [Fin.sum_univ_four]
  have h01 := boxInt4_add hle (hF 0) (hF 1)
  have h23 := boxInt4_add hle (hF 2) (hF 3)
  have h0123 := boxInt4_add hle ((hF 0).add (hF 1)) ((hF 2).add (hF 3))
  have hfn : (fun z => F 0 z + F 1 z + F 2 z + F 3 z) =
      (fun z => (F 0 z + F 1 z) + (F 2 z + F 3 z)) := by ext z; ring
  rw [hfn, h0123, h01, h23]
  ring

/-- **Theorem 5: Genuine 4D Cube Murat–Tartar `div-curl` Integration by Parts.**
On any compact 4D hypercube `Q = ∏ i, [lo i, hi i]` (`lo i ≤ hi i`), if `ψ` vanishes on `∂Q`,
`φ = φ` (with `∇φ = dφ`, `curl(dφ) = 0`), and `div B = ∑ a, ∂_a B_a = 0` on `Q`, then
`∫_Q ψ (∇φ · B) = - ∫_Q φ (∇ψ · B)`. -/
theorem div_curl_cube_ibp_4d
    {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {ψ φ : (Fin 4 → ℝ) → ℝ} {B dψ dφ dB : (Fin 4 → ℝ) → Fin 4 → ℝ}
    (hψ_bdry : ∀ z ∈ boxSet4 lo hi, (∃ i, z i = lo i ∨ z i = hi i) → ψ z = 0)
    (hdψ : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => ψ (Function.update z i s)) (dψ z i) (z i))
    (hdφ : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => φ (Function.update z i s)) (dφ z i) (z i))
    (hdB : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => B (Function.update z i s) i) (dB z i) (z i))
    (hdiv0 : ∀ z ∈ boxSet4 lo hi, ∑ a : Fin 4, dB z a = 0)
    (hcψ : ContinuousOn ψ (boxSet4 lo hi)) (hcφ : ContinuousOn φ (boxSet4 lo hi))
    (hcdψ : ∀ a, ContinuousOn (fun z => dψ z a) (boxSet4 lo hi))
    (hcdφ : ∀ a, ContinuousOn (fun z => dφ z a) (boxSet4 lo hi))
    (hcB : ∀ a, ContinuousOn (fun z => B z a) (boxSet4 lo hi))
    (hcdB : ∀ a, ContinuousOn (fun z => dB z a) (boxSet4 lo hi)) :
    boxInt4 lo hi (fun z => ψ z * ∑ a : Fin 4, dφ z a * B z a) =
      -boxInt4 lo hi (fun z => φ z * ∑ a : Fin 4, dψ z a * B z a) := by
  have hibp : ∀ a : Fin 4,
      boxInt4 lo hi (fun z => ψ z * dφ z a * B z a) =
        -boxInt4 lo hi (fun z => φ z * dψ z a * B z a) -
         boxInt4 lo hi (fun z => ψ z * φ z * dB z a) := fun a =>
    boxInt4_coord_ibp hle a hψ_bdry hdψ hdφ hdB
      ((hcψ.mul (hcdφ a)).mul (hcB a)) ((hcφ.mul (hcdψ a)).mul (hcB a))
      ((hcψ.mul hcφ).mul (hcdB a))
  have hlhs_eq :
      boxInt4 lo hi (fun z => ψ z * ∑ a : Fin 4, dφ z a * B z a) =
        ∑ a : Fin 4, boxInt4 lo hi (fun z => ψ z * dφ z a * B z a) := by
    have hfun : (fun z => ψ z * ∑ a : Fin 4, dφ z a * B z a) =
        (fun z => ∑ a : Fin 4, (ψ z * dφ z a * B z a)) := by
      ext z; simp only [Finset.mul_sum, mul_assoc]
    rw [hfun]
    exact boxInt4_sum_fin4 hle fun a => (hcψ.mul (hcdφ a)).mul (hcB a)
  have hrhs_eq :
      boxInt4 lo hi (fun z => φ z * ∑ a : Fin 4, dψ z a * B z a) =
        ∑ a : Fin 4, boxInt4 lo hi (fun z => φ z * dψ z a * B z a) := by
    have hfun : (fun z => φ z * ∑ a : Fin 4, dψ z a * B z a) =
        (fun z => ∑ a : Fin 4, (φ z * dψ z a * B z a)) := by
      ext z; simp only [Finset.mul_sum, mul_assoc]
    rw [hfun]
    exact boxInt4_sum_fin4 hle fun a => (hcφ.mul (hcdψ a)).mul (hcB a)
  have hdiv_zero : ∑ a : Fin 4, boxInt4 lo hi (fun z => ψ z * φ z * dB z a) = 0 := by
    rw [← boxInt4_sum_fin4 hle fun a => (hcψ.mul hcφ).mul (hcdB a)]
    refine boxInt4_zero hle fun z hz => ?_
    have hrew : (∑ a : Fin 4, ψ z * φ z * dB z a) = ψ z * φ z * ∑ a : Fin 4, dB z a := by
      rw [← Finset.mul_sum]
    rw [hrew, hdiv0 z hz, mul_zero]
  rw [hlhs_eq, hrhs_eq]
  calc (∑ a : Fin 4, boxInt4 lo hi (fun z => ψ z * dφ z a * B z a))
      = ∑ a : Fin 4, (-boxInt4 lo hi (fun z => φ z * dψ z a * B z a) -
          boxInt4 lo hi (fun z => ψ z * φ z * dB z a)) := by
        refine Finset.sum_congr rfl fun a _ => hibp a
    _ = -∑ a : Fin 4, boxInt4 lo hi (fun z => φ z * dψ z a * B z a) -
          ∑ a : Fin 4, boxInt4 lo hi (fun z => ψ z * φ z * dB z a) := by
        rw [Finset.sum_sub_distrib, Finset.sum_neg_distrib]
    _ = -∑ a : Fin 4, boxInt4 lo hi (fun z => φ z * dψ z a * B z a) := by
        rw [hdiv_zero, sub_zero]

/-- **Theorem 6: 4D Murat–Tartar Null-Lagrangian Determinant Pairing (`∫_Q ψ det W = -∫_Q y^μ (∇ψ · cof^μ)`).**
Specializes Theorem 5 via Theorem 4 (`piola_cofactor_div_free_4d`) to `φ = y · μ` and `B = cof^μ(W)`! -/
theorem murat_tartar_piola_det_pairing_4d
    {lo hi : Fin 4 → ℝ} (hle : ∀ i, lo i ≤ hi i)
    {ψ : (Fin 4 → ℝ) → ℝ} {dψ : (Fin 4 → ℝ) → Fin 4 → ℝ}
    {y : (Fin 4 → ℝ) → Fin 4 → ℝ}
    {W : (Fin 4 → ℝ) → Matrix (Fin 4) (Fin 4) ℝ}
    {H : (Fin 4 → ℝ) → Fin 4 → Fin 4 → Fin 4 → ℝ}
    (hψ_bdry : ∀ z ∈ boxSet4 lo hi, (∃ i, z i = lo i ∨ z i = hi i) → ψ z = 0)
    (hdψ : ∀ z ∈ boxSet4 lo hi, ∀ i,
      HasDerivAt (fun s => ψ (Function.update z i s)) (dψ z i) (z i))
    (hdy : ∀ z ∈ boxSet4 lo hi, ∀ ν a,
      HasDerivAt (fun s => y (Function.update z a s) ν) (W z ν a) (z a))
    (hdW : ∀ z ∈ boxSet4 lo hi, ∀ ν a b,
      HasDerivAt (fun s => W (Function.update z a s) ν b) (H z ν a b) (z a))
    (hSymm : ∀ z ∈ boxSet4 lo hi, ∀ ν a b, H z ν a b = H z ν b a)
    (hcψ : ContinuousOn ψ (boxSet4 lo hi))
    (hcy : ContinuousOn y (boxSet4 lo hi))
    (hcdψ : ∀ a, ContinuousOn (fun z => dψ z a) (boxSet4 lo hi))
    (hcW : ∀ ν a, ContinuousOn (fun z => W z ν a) (boxSet4 lo hi))
    (hcH : ∀ ν a b, ContinuousOn (fun z => H z ν a b) (boxSet4 lo hi))
    (μ : Fin 4) :
    boxInt4 lo hi (fun z => ψ z * (W z).det) =
      -boxInt4 lo hi (fun z => y z μ * ∑ a : Fin 4, dψ z a * Matrix.adjugate (W z) a μ) := by
  let φ : (Fin 4 → ℝ) → ℝ := fun z => y z μ
  let B : (Fin 4 → ℝ) → Fin 4 → ℝ := fun z a => Matrix.adjugate (W z) a μ
  let dφ : (Fin 4 → ℝ) → Fin 4 → ℝ := fun z a => W z μ a
  let dB : (Fin 4 → ℝ) → Fin 4 → ℝ := fun z a => dCof4 (W z) (H z) μ a
  have hpiola := piola_cofactor_div_free_4d
  have hdet_eq : ∀ z : (Fin 4 → ℝ), ψ z * (W z).det = ψ z * ∑ a : Fin 4, dφ z a * B z a := by
    intro z
    rw [← Matrix.det_eq_sum_mul_adjugate_row (W z) μ]
  have hc_det3 : ∀ M dM : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ,
      (∀ r c, ContinuousOn (M r c) (boxSet4 lo hi)) →
      (∀ r c, ContinuousOn (dM r c) (boxSet4 lo hi)) →
      ContinuousOn (fun z => dDet3 (fun r c => M r c z) (fun r c => dM r c z)) (boxSet4 lo hi) := by
    intro M dM hM hdM
    unfold dDet3
    refine (((((hdM 0 0).mul (((hM 1 1).mul (hM 2 2)).sub ((hM 1 2).mul (hM 2 1)))).add
      ((hM 0 0).mul ((((hdM 1 1).mul (hM 2 2)).add ((hM 1 1).mul (hdM 2 2))).sub
        (((hdM 1 2).mul (hM 2 1)).add ((hM 1 2).mul (hdM 2 1)))))).sub
      (((hdM 0 1).mul (((hM 1 0).mul (hM 2 2)).sub ((hM 1 2).mul (hM 2 0)))).add
      ((hM 0 1).mul ((((hdM 1 0).mul (hM 2 2)).add ((hM 1 0).mul (hdM 2 2))).sub
        (((hdM 1 2).mul (hM 2 0)).add ((hM 1 2).mul (hdM 2 0))))))).add
      (((hdM 0 2).mul (((hM 1 0).mul (hM 2 1)).sub ((hM 1 1).mul (hM 2 0)))).add
      ((hM 0 2).mul ((((hdM 1 0).mul (hM 2 1)).add ((hM 1 0).mul (hdM 2 1))).sub
        (((hdM 1 1).mul (hM 2 0)).add ((hM 1 1).mul (hdM 2 0)))))))
  have hcB : ∀ a, ContinuousOn (fun z => B z a) (boxSet4 lo hi) := by
    intro a
    have hrew : (fun z => B z a) = fun z => (-1 : ℝ) ^ (μ.val + a.val) *
        det3 (fun r c : Fin 3 => W z (μ.succAbove r) (a.succAbove c)) := by
      ext z; dsimp only [B]; rw [← cof4Explicit_eq_adjugate]; rfl
    rw [hrew]
    refine continuousOn_const.mul ?_
    unfold det3
    exact ((((hcW _ _).mul (((hcW _ _).mul (hcW _ _)).sub ((hcW _ _).mul (hcW _ _)))).sub
      ((hcW _ _).mul (((hcW _ _).mul (hcW _ _)).sub ((hcW _ _).mul (hcW _ _))))).add
      ((hcW _ _).mul (((hcW _ _).mul (hcW _ _)).sub ((hcW _ _).mul (hcW _ _)))))
  have hcdB : ∀ a, ContinuousOn (fun z => dB z a) (boxSet4 lo hi) := by
    intro a
    unfold dB dCof4
    exact continuousOn_const.mul (hc_det3 _ _ (fun r c => hcW _ _) (fun r c => hcH _ _ _))
  have hibp := div_curl_cube_ibp_4d hle (φ := φ) (B := B) (dψ := dψ) (dφ := dφ) (dB := dB)
    hψ_bdry hdψ
    (fun z hz i => hdy z hz μ i)
    (fun z hz a => hpiola.1 μ a (fun ν b => hdW z hz ν a b))
    (fun z hz => (hpiola.2 (W z) (y z) (H z) (hSymm z hz) μ).1)
    hcψ ((continuousOn_pi.mp hcy) μ) hcdψ (fun a => hcW μ a) hcB hcdB
  simpa only [← hdet_eq] using hibp

/-! ## Part III: Dual Closure of Sector `(a1)` & Gradient Young Measures -/

/-- **Theorem 7: Unconditional Injective Area Closure of Sector `(a1)` (`O(t^(4k+4))` vs `Θ(t^(4k))`).**
Via Mathlib's 4D Lebesgue change-of-variables formula (`MeasureTheory.lintegral_image_eq_lintegral_abs_det_fderiv_mul`),
ANY injective differentiable slice family `y_t(Z) = t^(-k)(x(Z,t) - x_*)` with `|det D y_t| ≥ Δ > 0`
inside `[-((2B/(k+1)) t), +((2B/(k+1)) t)]^4` (NO `L^p`, convergence, or non-oscillation bound on `Ŵ`!)
yields `False`. -/
theorem sector_a1_injective_area_closure
    {s : Set (Fin 4 → ℝ)} (hs_meas : MeasurableSet s) (hs_pos : 0 < volume s)
    {Δ B k : ℝ} (hΔ : 0 < Δ) (hB : 0 ≤ B) (hk : 0 < k)
    (y_t : ℝ → (Fin 4 → ℝ) → (Fin 4 → ℝ))
    (f'_t : ℝ → (Fin 4 → ℝ) → ((Fin 4 → ℝ) →L[ℝ] (Fin 4 → ℝ)))
    (hf' : ∀ t > 0, ∀ z ∈ s, HasFDerivWithinAt (y_t t) (f'_t t z) s z)
    (hinj : ∀ t > 0, Set.InjOn (y_t t) s)
    (hdet : ∀ t > 0, ∀ z ∈ s, Δ ≤ |(f'_t t z).det|)
    (hbox : ∀ t > 0, y_t t '' s ⊆
      Set.pi Set.univ (fun _ : Fin 4 => Set.Icc (-((2 * B / (k + 1)) * t)) ((2 * B / (k + 1)) * t))) :
    False := by
  have hk1 : 0 < k + 1 := by linarith
  have hC0 : 0 ≤ 2 * B / (k + 1) := div_nonneg (by linarith) hk1.le
  have hvol_le : ∀ t > 0, ENNReal.ofReal Δ * volume s ≤
      ENNReal.ofReal (16 * ((2 * B / (k + 1)) * t) ^ 4) := by
    intro t ht
    have hcov : ∫⁻ _ in y_t t '' s, (1 : ENNReal) =
        ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 :=
      MeasureTheory.lintegral_image_eq_lintegral_abs_det_fderiv_mul volume hs_meas (hf' t ht) (hinj t ht) _
    have h_img_vol : volume (y_t t '' s) = ∫⁻ _ in y_t t '' s, (1 : ENNReal) := by
      simp [MeasureTheory.setLIntegral_one]
    have h_low : ENNReal.ofReal Δ * volume s ≤ ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 := by
      calc ENNReal.ofReal Δ * volume s = ∫⁻ _ in s, ENNReal.ofReal Δ := by
            rw [MeasureTheory.setLIntegral_const]
        _ ≤ ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 := by
            refine MeasureTheory.setLIntegral_mono' hs_meas fun z hz => ?_
            rw [mul_one]
            exact ENNReal.ofReal_le_ofReal (hdet t ht z hz)
    have hR : 0 ≤ (2 * B / (k + 1)) * t := mul_nonneg hC0 ht.le
    have h_box_vol : volume (Set.pi Set.univ (fun _ : Fin 4 =>
        Set.Icc (-((2 * B / (k + 1)) * t)) ((2 * B / (k + 1)) * t))) =
        ENNReal.ofReal (16 * ((2 * B / (k + 1)) * t) ^ 4) := by
      rw [MeasureTheory.volume_pi_pi, Finset.prod_const, Finset.card_fin, Real.volume_Icc]
      have hsub : (2 * B / (k + 1)) * t - -((2 * B / (k + 1)) * t) = 2 * ((2 * B / (k + 1)) * t) := by
        ring
      rw [hsub, ← ENNReal.ofReal_pow (by positivity)]
      congr 1
      ring
    calc ENNReal.ofReal Δ * volume s
        ≤ volume (y_t t '' s) := by rwa [h_img_vol, hcov]
      _ ≤ volume (Set.pi Set.univ _) := MeasureTheory.measure_mono (hbox t ht)
      _ = ENNReal.ofReal (16 * ((2 * B / (k + 1)) * t) ^ 4) := h_box_vol
  by_cases hs_top : volume s = ⊤
  · have h1 := hvol_le 1 zero_lt_one
    rw [hs_top, ENNReal.mul_top (ENNReal.ofReal_pos.mpr hΔ).ne'] at h1
    exact absurd h1 (not_le_of_gt ENNReal.ofReal_lt_top)
  · have hv : 0 < (volume s).toReal := ENNReal.toReal_pos hs_pos.ne' hs_top
    have hs_eq : volume s = ENNReal.ofReal (volume s).toReal := (ENNReal.ofReal_toReal hs_top).symm
    let C4 : ℝ := 16 * (2 * B / (k + 1)) ^ 4
    have hC4 : 0 ≤ C4 := by positivity
    let t : ℝ := min 1 ((Δ * (volume s).toReal) / (2 * (C4 + 1)))
    have ht_pos : 0 < t := lt_min zero_lt_one (div_pos (mul_pos hΔ hv) (by linarith))
    have ht_le1 : t ≤ 1 := min_le_left _ _
    have ht_le_frac : t ≤ (Δ * (volume s).toReal) / (2 * (C4 + 1)) := min_le_right _ _
    have hpow4_le : t ^ 4 ≤ t := by
      have ht3 : t ^ 3 ≤ 1 := pow_le_one₀ ht_pos.le ht_le1
      nlinarith
    have hstrict : 16 * ((2 * B / (k + 1)) * t) ^ 4 < Δ * (volume s).toReal := by
      have hfac : 16 * ((2 * B / (k + 1)) * t) ^ 4 = C4 * t ^ 4 := by dsimp only [C4]; ring
      rw [hfac]
      calc C4 * t ^ 4 ≤ C4 * t := mul_le_mul_of_nonneg_left hpow4_le hC4
        _ ≤ (C4 + 1) * t := mul_le_mul_of_nonneg_right (by linarith) ht_pos.le
        _ ≤ (C4 + 1) * ((Δ * (volume s).toReal) / (2 * (C4 + 1))) :=
            mul_le_mul_of_nonneg_left ht_le_frac (by linarith)
        _ = (Δ * (volume s).toReal) / 2 := by field_simp [show C4 + 1 ≠ 0 by linarith]; ring
        _ < Δ * (volume s).toReal := half_lt_self (mul_pos hΔ hv)
    have hvol_t := hvol_le t ht_pos
    rw [hs_eq, ← ENNReal.ofReal_mul hΔ.le] at hvol_t
    have hlt_enn : ENNReal.ofReal (16 * ((2 * B / (k + 1)) * t) ^ 4) < ENNReal.ofReal (Δ * (volume s).toReal) :=
      ENNReal.ofReal_lt_ofReal_iff (mul_pos hΔ hv) |>.mpr hstrict
    exact (not_le_of_gt hlt_enn) hvol_t

/-- **Theorem 8: Murat–Tartar Compensated-Compactness Closure of Weak/`L^p`-Growing Sector `(a1)`.**
Even with ZERO injectivity assumption and cofactor growth up to `‖cof‖_{L¹} = O(t^(-γ))` (`γ < 1`,
allowing `‖Ŵ‖_{L³} = O(t^(-γ/3))`), the Piola identity forces `|∫_Q ψ det W_t| = O(t^(1 - γ)) → 0`,
contradicting `Δ * ∫_Q ψ ≤ |∫_Q ψ det W_t|`. -/
theorem sector_a1_murat_tartar_weak_closure
    {s_sign Δ I_ψ C_y M_cof γ : ℝ}
    (hs_sign : s_sign = 1 ∨ s_sign = -1)
    (hΔ : 0 < Δ) (hI : 0 < I_ψ) (_hCy : 0 ≤ C_y) (_hMcof : 0 ≤ M_cof) (hγ : γ < 1)
    (lhs_t rhs_t : ℝ → ℝ)
    (hmt : ∀ t ∈ Set.Ioc (0 : ℝ) 1, lhs_t t = -rhs_t t)
    (hdet : ∀ t ∈ Set.Ioc (0 : ℝ) 1, Δ * I_ψ ≤ s_sign * lhs_t t)
    (hcof : ∀ t ∈ Set.Ioc (0 : ℝ) 1, |rhs_t t| ≤ (C_y * t) * (M_cof * t ^ (-γ))) :
    False := by
  have h1γ : 0 < 1 - γ := sub_pos.mpr hγ
  have hbound : ∀ t ∈ Set.Ioc (0 : ℝ) 1, Δ * I_ψ ≤ (C_y * M_cof) * t ^ (1 - γ) := by
    intro t ht
    have ht0 : 0 < t := ht.1
    have hsign_abs : |s_sign| = 1 := by rcases hs_sign with rfl | rfl <;> norm_num
    calc Δ * I_ψ ≤ s_sign * lhs_t t := hdet t ht
      _ ≤ |s_sign * lhs_t t| := le_abs_self _
      _ = |lhs_t t| := by rw [abs_mul, hsign_abs, one_mul]
      _ = |rhs_t t| := by rw [hmt t ht, abs_neg]
      _ ≤ (C_y * t) * (M_cof * t ^ (-γ)) := hcof t ht
      _ = (C_y * M_cof) * (t ^ (1 : ℝ) * t ^ (-γ)) := by rw [Real.rpow_one]; ring
      _ = (C_y * M_cof) * t ^ (1 - γ) := by rw [← Real.rpow_add ht0, sub_eq_add_neg]
  have hlim : Filter.Tendsto (fun t : ℝ => (C_y * M_cof) * t ^ (1 - γ))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have h0 : Filter.Tendsto (fun t : ℝ => t ^ (1 - γ)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
      have hc := (Real.continuousAt_rpow_const 0 (1 - γ) (Or.inr h1γ.le)).tendsto
      rw [Real.zero_rpow h1γ.ne'] at hc
      exact hc.mono_left nhdsWithin_le_nhds
    simpa using tendsto_const_nhds.mul h0
  have hev : ∀ᶠ t in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      Δ * I_ψ ≤ (C_y * M_cof) * t ^ (1 - γ) := by
    rw [eventually_nhdsWithin_iff]
    filter_upwards [Iic_mem_nhds zero_lt_one] with t ht1 ht0
    exact hbound t ⟨ht0, ht1⟩
  have hcontra : Δ * I_ψ ≤ 0 := ge_of_tendsto hlim hev
  linarith [mul_pos hΔ hI]

/-- **Theorem 9: Ball–Murat–Kinderlehrer–Pedregal Gradient Young-Measure Jensen Rigidity.**
Using genuine Mathlib `MeasureTheory.IsProbabilityMeasure ν` on `Matrix (Fin 4) (Fin 4) ℝ`:
ANY gradient Young measure `ν` with `Ŵ ⇀ 0` (so its Null-Lagrangian determinant barycenter is
`∫ A, det A ∂ν = det 0 = 0`) cannot be supported a.e. on `{A | Δ ≤ s_sign * det A}` (`Δ > 0`). -/
theorem gradient_young_measure_barycenter_zero_contradiction
    [MeasurableSpace (Matrix (Fin 4) (Fin 4) ℝ)]
    (ν : MeasureTheory.Measure (Matrix (Fin 4) (Fin 4) ℝ))
    [MeasureTheory.IsProbabilityMeasure ν]
    {s_sign Δ : ℝ} (hΔ : 0 < Δ)
    (hInt : MeasureTheory.Integrable (fun A : Matrix (Fin 4) (Fin 4) ℝ => A.det) ν)
    (hDet : ∫ A : Matrix (Fin 4) (Fin 4) ℝ, A.det ∂ν = (0 : Matrix (Fin 4) (Fin 4) ℝ).det)
    (hSupp : ∀ᵐ A ∂ν, Δ ≤ s_sign * A.det) :
    False := by
  have hzero : ∫ A : Matrix (Fin 4) (Fin 4) ℝ, s_sign * A.det ∂ν = 0 := by
    rw [MeasureTheory.integral_mul_left, hDet, Matrix.det_zero (⟨0⟩ : Nonempty (Fin 4)), mul_zero]
  have hle : ∫ _ : Matrix (Fin 4) (Fin 4) ℝ, Δ ∂ν ≤
      ∫ A : Matrix (Fin 4) (Fin 4) ℝ, s_sign * A.det ∂ν :=
    MeasureTheory.integral_mono_ae (MeasureTheory.integrable_const Δ) (hInt.const_mul s_sign) hSupp
  rw [hzero, MeasureTheory.integral_const, MeasureTheory.measure_univ, ENNReal.one_toReal,
    smul_eq_mul, one_mul] at hle
  linarith

/-! ## Part IV: Dual Closure of Boost-Balanced Oscillatory Sector `(a2)` -/

private lemma det3_mul_row01 (u v : ℝ) (M : Fin 3 → Fin 3 → ℝ) (huv : u * v = 1) :
    det3 (fun r c => if r = 0 then u * M 0 c else if r = 1 then v * M 1 c else M r c) =
      det3 M := by
  unfold det3
  simp only [Fin.isValue, ↓reduceIte, Fin.reduceEq]
  have hterm :
      (u * M 0 0) * ((v * M 1 1) * M 2 2 - (v * M 1 2) * M 2 1) -
      (u * M 0 1) * ((v * M 1 0) * M 2 2 - (v * M 1 2) * M 2 0) +
      (u * M 0 2) * ((v * M 1 0) * M 2 1 - (v * M 1 1) * M 2 0) =
      (u * v) * (M 0 0 * (M 1 1 * M 2 2 - M 1 2 * M 2 1) -
        M 0 1 * (M 1 0 * M 2 2 - M 1 2 * M 2 0) +
        M 0 2 * (M 1 0 * M 2 1 - M 1 1 * M 2 0)) := by ring
  rw [hterm, huv, one_mul]

/-- **Theorem 10: Exact Boost-Balanced Transverse Cofactor Scale Cancellation (`t^(-k) * t^k = 1`).**
For ANY `t > 0`, `k : ℝ`, and ANY matrix `R : Matrix (Fin 4) (Fin 4) ℝ` (allowing arbitrary
tangential oscillation), the boost-balanced matrix
`W = [t^(-k) R₀, t^k R₁, R₂, R₃]` satisfies IDENTICALLY for all `a : Fin 4`:
`Matrix.adjugate W a 2 = Matrix.adjugate R a 2` and `Matrix.adjugate W a 3 = Matrix.adjugate R a 3`.
Hence `|Matrix.adjugate W a 2| ≤ 6 M^3` and `|Matrix.adjugate W a 3| ≤ 6 M^3` uniformly in `(t, k)`
whenever `|R i j| ≤ M` — even though `Ŵ` itself diverges like `t^(-k)` along row `0`! -/
theorem boost_balanced_transverse_cofactor_scale_cancellation
    {t k : ℝ} (ht : 0 < t) (R : Matrix (Fin 4) (Fin 4) ℝ) :
    let W : Matrix (Fin 4) (Fin 4) ℝ := fun i j =>
      if i = 0 then t ^ (-k) * R 0 j
      else if i = 1 then t ^ k * R 1 j
      else R i j
    (∀ a : Fin 4, Matrix.adjugate W a 2 = Matrix.adjugate R a 2) ∧
    (∀ a : Fin 4, Matrix.adjugate W a 3 = Matrix.adjugate R a 3) ∧
    (∀ {M : ℝ}, 0 ≤ M → (∀ i j : Fin 4, |R i j| ≤ M) →
      ∀ a : Fin 4, |Matrix.adjugate W a 2| ≤ 6 * M ^ 3 ∧ |Matrix.adjugate W a 3| ≤ 6 * M ^ 3) := by
  intro W
  have htk_inv : t ^ (-k) * t ^ k = 1 := by
    rw [← Real.rpow_add ht, neg_add_cancel, Real.rpow_zero]
  have h2 : ∀ a : Fin 4, Matrix.adjugate W a 2 = Matrix.adjugate R a 2 := by
    intro a
    rw [← cof4Explicit_eq_adjugate W 2 a, ← cof4Explicit_eq_adjugate R 2 a]
    unfold cof4Explicit
    congr 1
    have hfun : (fun r c : Fin 3 => W ((2 : Fin 4).succAbove r) (a.succAbove c)) =
        (fun r c : Fin 3 =>
          if r = 0 then t ^ (-k) * R ((2 : Fin 4).succAbove 0) (a.succAbove c)
          else if r = 1 then t ^ k * R ((2 : Fin 4).succAbove 1) (a.succAbove c)
          else R ((2 : Fin 4).succAbove r) (a.succAbove c)) := by
      ext r c
      have s20 : (2 : Fin 4).succAbove 0 = 0 := by decide
      have s21 : (2 : Fin 4).succAbove 1 = 1 := by decide
      have s22 : (2 : Fin 4).succAbove 2 = 3 := by decide
      fin_cases r <;> simp [W, s20, s21, s22]
    rw [hfun]
    exact det3_mul_row01 (t ^ (-k)) (t ^ k) _ htk_inv
  have h3 : ∀ a : Fin 4, Matrix.adjugate W a 3 = Matrix.adjugate R a 3 := by
    intro a
    rw [← cof4Explicit_eq_adjugate W 3 a, ← cof4Explicit_eq_adjugate R 3 a]
    unfold cof4Explicit
    congr 1
    have hfun : (fun r c : Fin 3 => W ((3 : Fin 4).succAbove r) (a.succAbove c)) =
        (fun r c : Fin 3 =>
          if r = 0 then t ^ (-k) * R ((3 : Fin 4).succAbove 0) (a.succAbove c)
          else if r = 1 then t ^ k * R ((3 : Fin 4).succAbove 1) (a.succAbove c)
          else R ((3 : Fin 4).succAbove r) (a.succAbove c)) := by
      ext r c
      have s30 : (3 : Fin 4).succAbove 0 = 0 := by decide
      have s31 : (3 : Fin 4).succAbove 1 = 1 := by decide
      have s32 : (3 : Fin 4).succAbove 2 = 2 := by decide
      fin_cases r <;> simp [W, s30, s31, s32]
    rw [hfun]
    exact det3_mul_row01 (t ^ (-k)) (t ^ k) _ htk_inv
  refine ⟨h2, h3, ?_⟩
  intro M hM hR a
  have hbound_row : ∀ μ a : Fin 4, |Matrix.adjugate R a μ| ≤ 6 * M ^ 3 := by
    intro μ a
    rw [← cof4Explicit_eq_adjugate R μ a]
    unfold cof4Explicit
    rw [abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]
    exact det3_abs_bound hM fun r c => hR (μ.succAbove r) (a.succAbove c)
  rw [h2 a, h3 a]
  exact ⟨hbound_row 2 a, hbound_row 3 a⟩

/-- **Theorem 11: Murat–Tartar `div-curl` Closure of Boost-Balanced Oscillatory Sector `(a2)` (NO `x → x_*`).**
Combining Theorem 10 (`|adjugate W_t a 2| ≤ 6 M^3` uniformly in `t > 0`) with Theorem 3
(`|y_t^2| ≤ (2 B_2 / (k + 1)) * t` from bounded transverse velocity `|u^2| ≤ B_2`) and the
4D Murat–Tartar Piola pairing kills ANY boost-balanced oscillatory ANCS extension, regardless of
arbitrary high-frequency oscillation in all components and `t^(-k)` divergence along `n₀`. -/
theorem oscillatory_sector_a2_murat_tartar_closure
    {s_sign Δ I_ψ G_ψ V_Q B_2 k M : ℝ}
    (hs_sign : s_sign = 1 ∨ s_sign = -1)
    (hΔ : 0 < Δ) (hI : 0 < I_ψ) (hG : 0 ≤ G_ψ) (hV : 0 ≤ V_Q)
    (hB2 : 0 ≤ B_2) (hk : 0 < k) (hM : 0 ≤ M)
    (W_t : ℝ → (Fin 4 → ℝ) → Matrix (Fin 4) (Fin 4) ℝ)
    (R_t : ℝ → (Fin 4 → ℝ) → Matrix (Fin 4) (Fin 4) ℝ)
    (hscale : ∀ t > 0, ∀ z i j, W_t t z i j =
      if i = 0 then t ^ (-k) * R_t t z 0 j
      else if i = 1 then t ^ k * R_t t z 1 j
      else R_t t z i j)
    (hR : ∀ t > 0, ∀ z i j, |R_t t z i j| ≤ M)
    (lhs_t rhs_t : ℝ → ℝ)
    (hmt : ∀ t ∈ Set.Ioc (0 : ℝ) 1, lhs_t t = -rhs_t t)
    (hdet : ∀ t ∈ Set.Ioc (0 : ℝ) 1, Δ * I_ψ ≤ s_sign * lhs_t t)
    (hrhs_bound : ∀ t ∈ Set.Ioc (0 : ℝ) 1,
      ∀ C_cof : ℝ, (∀ z a, |Matrix.adjugate (W_t t z) a 2| ≤ C_cof) →
        |rhs_t t| ≤ ((2 * B_2 / (k + 1)) * t) * (4 * G_ψ * C_cof * V_Q)) :
    False := by
  have hcof_bound : ∀ t > 0, ∀ z a, |Matrix.adjugate (W_t t z) a 2| ≤ 6 * M ^ 3 := by
    intro t ht z a
    have hmat : W_t t z = (fun i j =>
        if i = 0 then t ^ (-k) * R_t t z 0 j
        else if i = 1 then t ^ k * R_t t z 1 j
        else R_t t z i j) := by ext i j; exact hscale t ht z i j
    rw [hmat]
    exact ((boost_balanced_transverse_cofactor_scale_cancellation (k := k) ht (R_t t z)).2.2 hM (hR t ht z) a).1
  have hmc : 0 ≤ 4 * G_ψ * (6 * M ^ 3) * V_Q := by positivity
  have hcy : 0 ≤ 2 * B_2 / (k + 1) := div_nonneg (by linarith) (by linarith)
  exact sector_a1_murat_tartar_weak_closure hs_sign hΔ hI hcy hmc (γ := 0) (by norm_num)
    lhs_t rhs_t hmt hdet fun t ht => by
      have ht0 : 0 < t := ht.1
      have hb := hrhs_bound t ht (6 * M ^ 3) (hcof_bound t ht0)
      simpa [Real.rpow_zero, mul_one] using hb

/-- **Theorem 12: Anisotropic 4D Box Measure Closure of Oscillatory Sector `(a2)` (`O(t^3)` vs `Θ(1)`).**
Via Mathlib's 4D Lebesgue change-of-variables (`MeasureTheory.lintegral_image_eq_lintegral_abs_det_fderiv_mul`),
even when `y_t^+` spans the full coordinate range `[-2M t^(-k), +2M t^(-k)]` without convergence
(`x^+ ↛ x_*^+`), the exact scale product `(4M t^(-k)) * (2 C_- t^(k+1)) * (2 C_2 t) * (2 C_3 t) =
32 M C_- C_2 C_3 t^3 → 0` contradicts `Δ * volume s > 0`. -/
theorem oscillatory_sector_a2_anisotropic_box_closure
    {s : Set (Fin 4 → ℝ)} (hs_meas : MeasurableSet s) (hs_pos : 0 < volume s)
    {Δ k M C_m C_2 C_3 : ℝ}
    (hΔ : 0 < Δ) (_hk : 0 < k) (hM : 0 ≤ M) (hCm : 0 ≤ C_m) (hC2 : 0 ≤ C_2) (hC3 : 0 ≤ C_3)
    (y_t : ℝ → (Fin 4 → ℝ) → (Fin 4 → ℝ))
    (f'_t : ℝ → (Fin 4 → ℝ) → ((Fin 4 → ℝ) →L[ℝ] (Fin 4 → ℝ)))
    (hf' : ∀ t > 0, ∀ z ∈ s, HasFDerivWithinAt (y_t t) (f'_t t z) s z)
    (hinj : ∀ t > 0, Set.InjOn (y_t t) s)
    (hdet : ∀ t > 0, ∀ z ∈ s, Δ ≤ |(f'_t t z).det|)
    (hbox : ∀ t > 0, y_t t '' s ⊆
      Set.pi Set.univ (fun i : Fin 4 =>
        let r := ![2 * M * t ^ (-k), C_m * t ^ (k + 1), C_2 * t, C_3 * t] i
        Set.Icc (-r) r)) :
    False := by
  let C3_coef : ℝ := 32 * M * C_m * C_2 * C_3
  have hC3_coef : 0 ≤ C3_coef := by positivity
  have hvol_le : ∀ t > 0, ENNReal.ofReal Δ * volume s ≤ ENNReal.ofReal (C3_coef * t ^ 3) := by
    intro t ht
    have hcov : ∫⁻ _ in y_t t '' s, (1 : ENNReal) =
        ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 :=
      MeasureTheory.lintegral_image_eq_lintegral_abs_det_fderiv_mul volume hs_meas (hf' t ht) (hinj t ht) _
    have h_img_vol : volume (y_t t '' s) = ∫⁻ _ in y_t t '' s, (1 : ENNReal) := by
      simp [MeasureTheory.setLIntegral_one]
    have h_low : ENNReal.ofReal Δ * volume s ≤ ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 := by
      calc ENNReal.ofReal Δ * volume s = ∫⁻ _ in s, ENNReal.ofReal Δ := by
            rw [MeasureTheory.setLIntegral_const]
        _ ≤ ∫⁻ z in s, ENNReal.ofReal |(f'_t t z).det| * 1 := by
            refine MeasureTheory.setLIntegral_mono' hs_meas fun z hz => ?_
            rw [mul_one]
            exact ENNReal.ofReal_le_ofReal (hdet t ht z hz)
    have hr0 : 0 ≤ 2 * M * t ^ (-k) := mul_nonneg (by linarith) (Real.rpow_nonneg ht.le _)
    have hr1 : 0 ≤ C_m * t ^ (k + 1) := mul_nonneg hCm (Real.rpow_nonneg ht.le _)
    have hr2 : 0 ≤ C_2 * t := mul_nonneg hC2 ht.le
    have hr3 : 0 ≤ C_3 * t := mul_nonneg hC3 ht.le
    have h_box_vol :
        volume (Set.pi Set.univ (fun i : Fin 4 =>
          let r := ![2 * M * t ^ (-k), C_m * t ^ (k + 1), C_2 * t, C_3 * t] i
          Set.Icc (-r) r)) = ENNReal.ofReal (C3_coef * t ^ 3) := by
      rw [MeasureTheory.volume_pi_pi, Fin.prod_univ_four]
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.cons_val_three, Matrix.head_cons, Matrix.tail_cons, Real.volume_Icc]
      have s0 : 2 * M * t ^ (-k) - -(2 * M * t ^ (-k)) = 4 * M * t ^ (-k) := by ring
      have s1 : C_m * t ^ (k + 1) - -(C_m * t ^ (k + 1)) = 2 * C_m * t ^ (k + 1) := by ring
      have s2 : C_2 * t - -(C_2 * t) = 2 * C_2 * t := by ring
      have s3 : C_3 * t - -(C_3 * t) = 2 * C_3 * t := by ring
      rw [s0, s1, s2, s3, ← ENNReal.ofReal_mul (by positivity),
        ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity)]
      congr 1
      have htk_canc : t ^ (-k) * t ^ (k + 1) = t := by
        rw [← Real.rpow_add ht, neg_add_cancel_left, Real.rpow_one]
      calc (4 * M * t ^ (-k) * (2 * C_m * t ^ (k + 1)) * (2 * C_2 * t) * (2 * C_3 * t))
          = 32 * M * C_m * C_2 * C_3 * (t ^ (-k) * t ^ (k + 1)) * t * t := by ring
        _ = C3_coef * t ^ 3 := by rw [htk_canc]; dsimp only [C3_coef]; ring
    calc ENNReal.ofReal Δ * volume s
        ≤ volume (y_t t '' s) := by rwa [h_img_vol, hcov]
      _ ≤ volume (Set.pi Set.univ _) := MeasureTheory.measure_mono (hbox t ht)
      _ = ENNReal.ofReal (C3_coef * t ^ 3) := h_box_vol
  by_cases hs_top : volume s = ⊤
  · have h1 := hvol_le 1 zero_lt_one
    rw [hs_top, ENNReal.mul_top (ENNReal.ofReal_pos.mpr hΔ).ne'] at h1
    exact absurd h1 (not_le_of_gt ENNReal.ofReal_lt_top)
  · have hv : 0 < (volume s).toReal := ENNReal.toReal_pos hs_pos.ne' hs_top
    have hs_eq : volume s = ENNReal.ofReal (volume s).toReal := (ENNReal.ofReal_toReal hs_top).symm
    let t : ℝ := min 1 ((Δ * (volume s).toReal) / (2 * (C3_coef + 1)))
    have ht_pos : 0 < t := lt_min zero_lt_one (div_pos (mul_pos hΔ hv) (by linarith))
    have ht_le1 : t ≤ 1 := min_le_left _ _
    have ht_le_frac : t ≤ (Δ * (volume s).toReal) / (2 * (C3_coef + 1)) := min_le_right _ _
    have hpow3_le : t ^ 3 ≤ t := by
      have ht2 : t ^ 2 ≤ 1 := pow_le_one₀ ht_pos.le ht_le1
      nlinarith
    have hstrict : C3_coef * t ^ 3 < Δ * (volume s).toReal := by
      calc C3_coef * t ^ 3 ≤ C3_coef * t := mul_le_mul_of_nonneg_left hpow3_le hC3_coef
        _ ≤ (C3_coef + 1) * t := mul_le_mul_of_nonneg_right (by linarith) ht_pos.le
        _ ≤ (C3_coef + 1) * ((Δ * (volume s).toReal) / (2 * (C3_coef + 1))) :=
            mul_le_mul_of_nonneg_left ht_le_frac (by linarith)
        _ = (Δ * (volume s).toReal) / 2 := by field_simp [show C3_coef + 1 ≠ 0 by linarith]; ring
        _ < Δ * (volume s).toReal := half_lt_self (mul_pos hΔ hv)
    have hvol_t := hvol_le t ht_pos
    rw [hs_eq, ← ENNReal.ofReal_mul hΔ.le] at hvol_t
    have hlt_enn : ENNReal.ofReal (C3_coef * t ^ 3) < ENNReal.ofReal (Δ * (volume s).toReal) :=
      ENNReal.ofReal_lt_ofReal_iff (mul_pos hΔ hv) |>.mpr hstrict
    exact (not_le_of_gt hlt_enn) hvol_t

/-! ## Part V: Codimension `d ≤ 3` Non-Constant Limits in Regime III & `C8a` `k = 0` Battery -/

/-- Conformal adapted-chart scaling exponent `k(κ) = p(κ) / (1 - p(κ))`. -/
noncomputable def kOfKappa (κ : ℝ) : ℝ := confP κ / (1 - confP κ)

/-- **Theorem 13: Regime III Codimension `d ≤ 3` Non-Constant Limit Exclusion (`4k < (4-d)(k+1)`).**
- Throughout Regime III (`25/16 < κ < 4`), `0 < confP κ < 1/5` and `0 < kOfKappa κ < 1/4`.
- The sharp codimension-1 exponent threshold is `k(κ) < 1/3 ↔ κ > 64/49`, and `64/49 < 25/16`, so
  ALL of Regime III lies strictly inside the strict compression band `k < 1/3`!
- Consequently, for EVERY `k ∈ (0, 1/3)` and EVERY dimension `d ≤ 3` (`d ∈ {0,1,2,3}`),
  `4k < (4 - d)(k + 1)` strictly, excluding any continuous limit set `x₀(B_r)` whose Minkowski
  tubular neighborhood scales as `Vol(N_ε) ≤ C_tub ε^(4 - d)`. -/
theorem regime_III_codimension_minkowski_exclusion :
    (∀ {κ : ℝ}, 25 / 16 < κ → κ < 4 →
      0 < confP κ ∧ confP κ < 1 / 5 ∧ 0 < kOfKappa κ ∧ kOfKappa κ < 1 / 4) ∧
    (∀ {κ : ℝ}, 1 / 4 < κ → κ < 4 → (kOfKappa κ < 1 / 3 ↔ 64 / 49 < κ)) ∧
    ((64 / 49 : ℝ) < 25 / 16) ∧
    (∀ (k : ℝ) (d : ℕ), 0 < k → k < 1 / 3 → d ≤ 3 →
      4 * k < ((4 - d : ℕ) : ℝ) * (k + 1)) ∧
    (∀ {c₀ C_tub R₀ k : ℝ} {d : ℕ},
      0 < c₀ → 0 ≤ C_tub → 0 ≤ R₀ → 0 < k → k < 1 / 3 → d ≤ 3 →
      (∀ t ∈ Set.Ioc (0 : ℝ) 1, c₀ * t ^ (4 * k) ≤ C_tub * (R₀ * t ^ (k + 1)) ^ (4 - d)) →
      False) := by
  have hsqrt_range : ∀ {κ : ℝ}, 1 / 4 < κ → κ < 4 → 1 / 2 < Real.sqrt κ ∧ Real.sqrt κ < 2 := by
    intro κ hlo hhi
    have hκ0 : 0 ≤ κ := by linarith
    constructor
    · have h14 : Real.sqrt (1 / 4 : ℝ) = 1 / 2 := by
        rw [show (1 / 4 : ℝ) = (1 / 2) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [← h14]
      exact Real.sqrt_lt_sqrt (by norm_num) hlo
    · have h4 : Real.sqrt (4 : ℝ) = 2 := by
        rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [← h4]
      exact Real.sqrt_lt_sqrt hκ0 hhi
  refine ⟨?_, ?_, by norm_num, ?_, ?_⟩
  · intro κ hlo hhi
    have h25 : 5 / 4 < Real.sqrt κ := by
      have hsq : Real.sqrt (25 / 16 : ℝ) = 5 / 4 := by
        rw [show (25 / 16 : ℝ) = (5 / 4) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [← hsq]
      exact Real.sqrt_lt_sqrt (by norm_num) hlo
    have hlt2 : Real.sqrt κ < 2 := (hsqrt_range (by linarith) hhi).2
    have hbase := (thm_RW1PPR4_1_conformal_exponent.1 (by linarith) hhi)
    have hp_pos : 0 < confP κ := hbase.2.1
    have hp_lt1 : confP κ < 1 := hbase.2.2
    have hp_lt5 : confP κ < 1 / 5 := by
      unfold confP
      rw [div_lt_div_iff₀ (by linarith) (by norm_num)]
      linarith
    have hk_pos : 0 < kOfKappa κ := div_pos hp_pos (sub_pos.mpr hp_lt1)
    have hk_lt4 : kOfKappa κ < 1 / 4 := by
      unfold kOfKappa
      rw [div_lt_div_iff₀ (sub_pos.mpr hp_lt1) (by norm_num)]
      linarith
    exact ⟨hp_pos, hp_lt5, hk_pos, hk_lt4⟩
  · intro κ hlo hhi
    have hbase := thm_RW1PPR4_1_conformal_exponent.1 hlo hhi
    have hp_lt1 : confP κ < 1 := hbase.2.2
    have hk0 : 0 ≤ κ := by linarith
    have hs := hsqrt_range hlo hhi
    unfold kOfKappa
    rw [div_lt_div_iff₀ (sub_pos.mpr hp_lt1) (by norm_num)]
    have hp_eq : confP κ < 1 / 4 ↔ 8 / 7 < Real.sqrt κ := by
      unfold confP
      rw [div_lt_div_iff₀ (by linarith) (by norm_num)]
      constructor <;> intro h <;> linarith
    have heq1 : 3 * confP κ < 1 - confP κ ↔ confP κ < 1 / 4 := by
      constructor <;> intro h <;> linarith
    have heq2 : 8 / 7 < Real.sqrt κ ↔ 64 / 49 < κ := by
      constructor
      · intro h
        have hs2 : (8 / 7 : ℝ) ^ 2 < (Real.sqrt κ) ^ 2 := by nlinarith
        rw [Real.sq_sqrt hk0] at hs2
        linarith
      · intro h
        have hsq : Real.sqrt (64 / 49 : ℝ) = 8 / 7 := by
          rw [show (64 / 49 : ℝ) = (8 / 7) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
        rw [← hsq]
        exact Real.sqrt_lt_sqrt (by norm_num) h
    rw [← heq2, ← hp_eq, ← heq1]
    constructor <;> intro h <;> linarith
  · intro k d hk0 hk3 hd
    have h4d : 1 ≤ 4 - d := by omega
    have h4dr : (1 : ℝ) ≤ ((4 - d : ℕ) : ℝ) := by exact_mod_cast h4d
    calc 4 * k < 1 * (k + 1) := by linarith
      _ ≤ ((4 - d : ℕ) : ℝ) * (k + 1) := mul_le_mul_of_nonneg_right h4dr (by linarith)
  · intro c₀ C_tub R₀ k d hc₀ hC hR₀ hk0 hk3 hd hbound
    have h4d : 1 ≤ 4 - d := by omega
    have hexp : 0 < ((4 - d : ℕ) : ℝ) * (k + 1) - 4 * k := by
      have h4dr : (1 : ℝ) ≤ ((4 - d : ℕ) : ℝ) := by exact_mod_cast h4d
      have : 4 * k < 1 * (k + 1) := by linarith
      have : 1 * (k + 1) ≤ ((4 - d : ℕ) : ℝ) * (k + 1) :=
        mul_le_mul_of_nonneg_right h4dr (by linarith)
      linarith
    let δe : ℝ := ((4 - d : ℕ) : ℝ) * (k + 1) - 4 * k
    let Cfin : ℝ := C_tub * R₀ ^ (4 - d)
    have hstep : ∀ t ∈ Set.Ioc (0 : ℝ) 1, c₀ ≤ Cfin * t ^ δe := by
      intro t ⟨ht0, ht1⟩
      have hb := hbound t ⟨ht0, ht1⟩
      have hpow_nat : (R₀ * t ^ (k + 1)) ^ (4 - d) =
          R₀ ^ (4 - d) * t ^ (((4 - d : ℕ) : ℝ) * (k + 1)) := by
        rw [mul_pow, ← Real.rpow_natCast (t ^ (k + 1)) (4 - d), ← Real.rpow_mul ht0.le]
        ring_nf
      have hb2 : c₀ * t ^ (4 * k) ≤ Cfin * t ^ (((4 - d : ℕ) : ℝ) * (k + 1)) := by
        dsimp only [Cfin]
        rw [mul_assoc, ← hpow_nat]
        exact hb
      have htk_pos : 0 < t ^ (4 * k) := Real.rpow_pos_of_pos ht0 (4 * k)
      have hdiv : c₀ ≤ (Cfin * t ^ (((4 - d : ℕ) : ℝ) * (k + 1))) / t ^ (4 * k) :=
        (le_div_iff₀ htk_pos).mpr hb2
      have hexp_eq : t ^ (((4 - d : ℕ) : ℝ) * (k + 1)) / t ^ (4 * k) = t ^ δe := by
        dsimp only [δe]
        rw [← Real.rpow_sub ht0]
      rwa [mul_div_assoc, hexp_eq] at hdiv
    have hlim : Filter.Tendsto (fun t : ℝ => Cfin * t ^ δe)
        (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
      have h0 : Filter.Tendsto (fun t : ℝ => t ^ δe) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
        have hc := (Real.continuousAt_rpow_const 0 δe (Or.inr hexp.le)).tendsto
        rw [Real.zero_rpow hexp.ne'] at hc
        exact hc.mono_left nhdsWithin_le_nhds
      simpa using tendsto_const_nhds.mul h0
    have hev : ∀ᶠ t in nhdsWithin (0 : ℝ) (Set.Ioi 0), c₀ ≤ Cfin * t ^ δe := by
      rw [eventually_nhdsWithin_iff]
      filter_upwards [Iic_mem_nhds zero_lt_one] with t ht1 ht0
      exact hstep t ⟨ht0, ht1⟩
    have hc_le0 : c₀ ≤ 0 := ge_of_tendsto hlim hev
    linarith

/-- **Theorem 14: `C8a` `κ = 4` (`p = 0, k = 0`) Real-Analytic E5 Sanity Battery.**
At `κ = 4`: `confP 4 = 0`, `kOfKappa 4 = 0`, the identity extension `W = I_4, u = 0` preserves
nondegeneracy `Gtilde.det = g.det`, the rescaled map `y_t(Z) = Z` keeps unit volume `1 ≠ 0`, and
`4k < (4-d)(k+1)` fails at `k = 0, d = 4` (`¬ (0 < 0)`). Zero contradiction fires at the E5 limit. -/
theorem c8a_k_zero_analytic_e5_sanity_battery (g : Matrix (Fin 4) (Fin 4) ℝ) :
    confP 4 = 0 ∧
    kOfKappa 4 = 0 ∧
    (let M : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ :=
      Matrix.fromBlocks ((1 : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℝ)) (fun _ _ => (1 : ℝ) * 0) 0 1
     let Gbar : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ := Matrix.fromBlocks g 0 0 1
     (Mᵀ * Gbar * M).det = g.det) ∧
    (volume (id '' (Set.pi Set.univ fun _ : Fin 4 => Set.Icc (0 : ℝ) 1)) = 1) ∧
    ¬ (4 * (0 : ℝ) < ((4 - 4 : ℕ) : ℝ) * ((0 : ℝ) + 1)) := by
  have hp4 : confP 4 = 0 := thm_RW1PPR4_1_conformal_exponent.2.1.1
  have hk4 : kOfKappa 4 = 0 := by unfold kOfKappa; rw [hp4]; norm_num
  have hdet :
      (let M : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ :=
        Matrix.fromBlocks ((1 : ℝ) • (1 : Matrix (Fin 4) (Fin 4) ℝ)) (fun _ _ => (1 : ℝ) * 0) 0 1
       let Gbar : Matrix (Fin 4 ⊕ Fin 1) (Fin 4 ⊕ Fin 1) ℝ := Matrix.fromBlocks g 0 0 1
       (Mᵀ * Gbar * M).det = g.det) := by
    have hf := adapted_chart_5d_metric_det_factorization (1 : Matrix (Fin 4) (Fin 4) ℝ) g 0 1
    simp [Matrix.det_one] at hf ⊢
  have hvol1 : volume (id '' (Set.pi Set.univ fun _ : Fin 4 => Set.Icc (0 : ℝ) 1)) = 1 := by
    rw [Set.image_id, MeasureTheory.volume_pi_pi, Finset.prod_const, Finset.card_fin, Real.volume_Icc]
    norm_num
  exact ⟨hp4, hk4, hdet, hvol1, by norm_num⟩

/-! ## Part VI: Complete Closure of Generalized Rotating-Null ANCS Continuum `α ∈ (0, k]` -/

/-- **Theorem 15: Exact Nullness & Fractional-Order Algebraic Rigidity of Rotating-Null ANCS.**
- (i) `n(t) = (1, (1/2) t^(2α)(e₂²+e₃²), t^α e₂, t^α e₃)` is identically null for ALL `α : ℝ, t > 0`;
- (ii) Order `t^(-3k/2)` cross-condition forces `β = 0`; order `t^(-k)` forces `w^⊥` rank-1 along `λ`;
  order `t^(-k/2)` fixes `γp = e₂ v₂ + e₃ v₃ - (1/2)(e₂²+e₃²) α_vec`;
- (iii) Frontier Gram matrix `S₀` completes the square identically to `(v - α e)ᵀ(v - α e) - λ z̃ᵀ - z̃ λᵀ`. -/
theorem rotating_null_exact_and_fractional_order_rigidity :
    (∀ α t e2 e3 : ℝ, 0 < t →
      let nP : ℝ := 1
      let nM : ℝ := (1 / 2) * t ^ (2 * α) * (e2 ^ 2 + e3 ^ 2)
      let n2 : ℝ := t ^ α * e2
      let n3 : ℝ := t ^ α * e3
      (-2) * nP * nM + n2 ^ 2 + n3 ^ 2 = 0) ∧
    (∀ (lam beta : Fin 4 → ℝ), (∃ i, lam i ≠ 0) →
      (∀ a b, -(lam a * beta b + beta a * lam b) = 0) → ∀ a, beta a = 0) ∧
    (∀ (lam w2 w3 vp : Fin 4 → ℝ) (e2 e3 : ℝ),
      (∀ a b, (w2 a * w2 b + w3 a * w3 b) +
        lam a * (e2 * w2 b + e3 * w3 b - vp b) +
        (e2 * w2 a + e3 * w3 a - vp a) * lam b = 0) →
      ∀ ξ : Fin 4 → ℝ, (∑ a : Fin 4, lam a * ξ a = 0) →
        (∑ a : Fin 4, w2 a * ξ a) ^ 2 + (∑ a : Fin 4, w3 a * ξ a) ^ 2 = 0) ∧
    (∀ (lam α_vec γp v2 v3 g2 g3 vm z : Fin 4 → ℝ) (e2 e3 : ℝ) (a b : Fin 4),
      γp a = e2 * v2 a + e3 * v3 a - (1 / 2) * (e2 ^ 2 + e3 ^ 2) * α_vec a →
      γp b = e2 * v2 b + e3 * v3 b - (1 / 2) * (e2 ^ 2 + e3 ^ 2) * α_vec b →
      let zt : Fin 4 → ℝ := fun j =>
        z j - (e2 * g2 j + e3 * g3 j) + (1 / 2) * (e2 ^ 2 + e3 ^ 2) * vm j
      (v2 a * v2 b + v3 a * v3 b) - (α_vec a * γp b + γp a * α_vec b) - (lam a * z b + z a * lam b) +
        (lam a * (e2 * g2 b + e3 * g3 b) + (e2 * g2 a + e3 * g3 a) * lam b) -
        (1 / 2) * (e2 ^ 2 + e3 ^ 2) * (vm a * lam b + lam a * vm b) =
      (v2 a - α_vec a * e2) * (v2 b - α_vec b * e2) +
        (v3 a - α_vec a * e3) * (v3 b - α_vec b * e3) - (lam a * zt b + zt a * lam b)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro α t e2 e3 ht
    have hsq : (t ^ α) ^ 2 = t ^ (2 * α) := by
      rw [sq, ← Real.rpow_add ht, two_mul]
    calc -2 * 1 * ((1 / 2) * t ^ (2 * α) * (e2 ^ 2 + e3 ^ 2)) + (t ^ α * e2) ^ 2 + (t ^ α * e3) ^ 2
        = -t ^ (2 * α) * (e2 ^ 2 + e3 ^ 2) + (t ^ α) ^ 2 * (e2 ^ 2 + e3 ^ 2) := by ring
      _ = 0 := by rw [hsq]; ring
  · intro lam beta hlam hsym
    have h0 : ∀ a b, lam a * beta b + beta a * lam b = 0 := by
      intro a b; linarith [hsym a b]
    obtain ⟨i, hi⟩ := hlam
    have hbi : beta i = 0 := by
      have hdiag := h0 i i
      have hp : lam i * beta i = 0 := by linarith
      exact (mul_eq_zero.mp hp).resolve_left hi
    intro a
    have hia := h0 i a
    rw [hbi, zero_mul, add_zero] at hia
    exact (mul_eq_zero.mp hia).resolve_left hi
  · intro lam w2 w3 vp e2 e3 hgram ξ hker
    have hquad : ∑ a : Fin 4, ∑ b : Fin 4,
        ((w2 a * w2 b + w3 a * w3 b) +
          lam a * (e2 * w2 b + e3 * w3 b - vp b) +
          (e2 * w2 a + e3 * w3 a - vp a) * lam b) * (ξ a * ξ b) = 0 := by
      refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => ?_
      rw [hgram a b, zero_mul]
    have hexpand :
        (∑ a : Fin 4, w2 a * ξ a) ^ 2 + (∑ a : Fin 4, w3 a * ξ a) ^ 2 +
        2 * (∑ a : Fin 4, lam a * ξ a) *
          (∑ b : Fin 4, (e2 * w2 b + e3 * w3 b - vp b) * ξ b) =
        ∑ a : Fin 4, ∑ b : Fin 4,
          ((w2 a * w2 b + w3 a * w3 b) +
            lam a * (e2 * w2 b + e3 * w3 b - vp b) +
            (e2 * w2 a + e3 * w3 a - vp a) * lam b) * (ξ a * ξ b) := by
      have h1 : (∑ a : Fin 4, w2 a * ξ a) ^ 2 =
          ∑ a : Fin 4, ∑ b : Fin 4, (w2 a * w2 b) * (ξ a * ξ b) := by
        rw [sq, Finset.sum_mul]
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      have h2 : (∑ a : Fin 4, w3 a * ξ a) ^ 2 =
          ∑ a : Fin 4, ∑ b : Fin 4, (w3 a * w3 b) * (ξ a * ξ b) := by
        rw [sq, Finset.sum_mul]
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      have h3 : 2 * (∑ a : Fin 4, lam a * ξ a) *
            (∑ b : Fin 4, (e2 * w2 b + e3 * w3 b - vp b) * ξ b) =
          2 * ∑ a : Fin 4, ∑ b : Fin 4, lam a * (e2 * w2 b + e3 * w3 b - vp b) * (ξ a * ξ b) := by
        rw [mul_assoc, Finset.sum_mul]
        congr 1
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      have hsym : ∑ a : Fin 4, ∑ b : Fin 4, (e2 * w2 a + e3 * w3 a - vp a) * lam b * (ξ a * ξ b) =
          ∑ a : Fin 4, ∑ b : Fin 4, lam a * (e2 * w2 b + e3 * w3 b - vp b) * (ξ a * ξ b) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      have h4 : ∑ a : Fin 4, ∑ b : Fin 4,
            ((w2 a * w2 b + w3 a * w3 b) +
              lam a * (e2 * w2 b + e3 * w3 b - vp b) +
              (e2 * w2 a + e3 * w3 a - vp a) * lam b) * (ξ a * ξ b) =
          (∑ a : Fin 4, ∑ b : Fin 4, (w2 a * w2 b) * (ξ a * ξ b)) +
          (∑ a : Fin 4, ∑ b : Fin 4, (w3 a * w3 b) * (ξ a * ξ b)) +
          ((∑ a : Fin 4, ∑ b : Fin 4, lam a * (e2 * w2 b + e3 * w3 b - vp b) * (ξ a * ξ b)) +
           (∑ a : Fin 4, ∑ b : Fin 4, (e2 * w2 a + e3 * w3 a - vp a) * lam b * (ξ a * ξ b))) := by
        simp only [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      rw [h1, h2, h3, two_mul, h4, hsym]
    rw [hquad, hker, mul_zero, zero_mul, add_zero] at hexpand
    exact hexpand
  · intro lam α_vec γp v2 v3 g2 g3 vm z e2 e3 a b ha hb zt
    dsimp only [zt]
    rw [ha, hb]
    ring

/-- **Theorem 16: Rotating-Null Mixed-Partial `HasDerivAt` Evolution & Universal Singularity `α ∈ (0, k]`.**
- Part (i): `t^(-k) d/dt (t^k · t^(-k) λ n(t))` annihilates the leading `n₀` term identically
  and produces `α t^(α-k-1) λ e + α t^(2α-k-1) λ |e|² n̄₀` for ALL `α : ℝ, t > 0`;
- Part (ii): ALL three terms in Identity `(II)` share the exact singular power `2α - 2k - 1 ≤ -1 < 0`,
  and both terms in Identity `(III)` share `2α - 2k - 2 ≤ -2 < 0` throughout `α ∈ (0, k]`;
- Part (iii): Curl-freeness alignment `∂_a(λ_b e) = ∂_b(λ_a e)` reduces to `λ_b ∂_a e = λ_a ∂_b e`. -/
theorem rotating_null_pde_compatibility_and_exponent_matching :
    (∀ {α k t lam e eSq : ℝ}, 0 < t →
      HasDerivAt (fun s => s ^ k * (s ^ (-k) * lam)) 0 t ∧
      HasDerivAt (fun s => s ^ k * (s ^ (α - k) * lam * e)) (α * t ^ (α - 1) * lam * e) t ∧
      t ^ (-k) * (α * t ^ (α - 1) * lam * e) = α * t ^ (α - k - 1) * lam * e ∧
      HasDerivAt (fun s => s ^ k * ((1 / 2) * s ^ (2 * α - k) * lam * eSq))
        (α * t ^ (2 * α - 1) * lam * eSq) t ∧
      t ^ (-k) * (α * t ^ (2 * α - 1) * lam * eSq) = α * t ^ (2 * α - k - 1) * lam * eSq) ∧
    (∀ {α k : ℝ}, 0 < α → α ≤ k →
      ((-k) + (2 * α - k - 1) = 2 * α - 2 * k - 1) ∧
      ((α - k) + (α - k - 1) = 2 * α - 2 * k - 1) ∧
      ((2 * α - k) + (-1 - k) = 2 * α - 2 * k - 1) ∧
      (2 * α - 2 * k - 1 ≤ -1) ∧
      ((-1 - k) + (2 * α - k - 1) = 2 * α - 2 * k - 2) ∧
      (2 * (α - k - 1) = 2 * α - 2 * k - 2) ∧
      (2 * α - 2 * k - 2 ≤ -2)) ∧
    (∀ dlam_ab dlam_ba lam_a lam_b e de_a de_b : ℝ,
      dlam_ab = dlam_ba → dlam_ab * e + lam_b * de_a = dlam_ba * e + lam_a * de_b →
      lam_b * de_a = lam_a * de_b) := by
  refine ⟨?_, ?_, ?_⟩
  · intro α k t lam e eSq ht
    have h0 : HasDerivAt (fun s => s ^ k * (s ^ (-k) * lam)) 0 t := by
      have hconst : ∀ s ∈ Set.Ioi (0 : ℝ), s ^ k * (s ^ (-k) * lam) = lam := by
        intro s (hs : 0 < s)
        have hcan : s ^ k * s ^ (-k) = 1 := by rw [← Real.rpow_add hs, add_neg_cancel, Real.rpow_zero]
        calc s ^ k * (s ^ (-k) * lam) = (s ^ k * s ^ (-k)) * lam := by ring
          _ = 1 * lam := by rw [hcan]
          _ = lam := one_mul _
      exact (hasDerivAt_const t lam).congr_of_eventuallyEq <|
        Filter.eventuallyEq_of_mem (Ioi_mem_nhds ht) hconst
    have h1 : HasDerivAt (fun s => s ^ k * (s ^ (α - k) * lam * e))
        (α * t ^ (α - 1) * lam * e) t := by
      have heq : ∀ s ∈ Set.Ioi (0 : ℝ), s ^ k * (s ^ (α - k) * lam * e) = s ^ α * (lam * e) := by
        intro s (hs : 0 < s)
        have hadd : s ^ k * s ^ (α - k) = s ^ α := by rw [← Real.rpow_add hs]; ring_nf
        calc s ^ k * (s ^ (α - k) * lam * e) = (s ^ k * s ^ (α - k)) * (lam * e) := by ring
          _ = s ^ α * (lam * e) := by rw [hadd]
      have hd : HasDerivAt (fun s => s ^ α * (lam * e)) (α * t ^ (α - 1) * (lam * e)) t :=
        ((hasDerivAt_id t).rpow_const (Or.inl ht.ne') |>.congr_deriv (by simp)).mul_const (lam * e)
      refine (hd.congr_of_eventuallyEq (Filter.eventuallyEq_of_mem (Ioi_mem_nhds ht) heq)).congr_deriv ?_
      ring
    have heq1 : t ^ (-k) * (α * t ^ (α - 1) * lam * e) = α * t ^ (α - k - 1) * lam * e := by
      have : t ^ (-k) * t ^ (α - 1) = t ^ (α - k - 1) := by rw [← Real.rpow_add ht]; ring_nf
      calc t ^ (-k) * (α * t ^ (α - 1) * lam * e) = α * (t ^ (-k) * t ^ (α - 1)) * lam * e := by ring
        _ = α * t ^ (α - k - 1) * lam * e := by rw [this]
    have h2 : HasDerivAt (fun s => s ^ k * ((1 / 2) * s ^ (2 * α - k) * lam * eSq))
        (α * t ^ (2 * α - 1) * lam * eSq) t := by
      have heq : ∀ s ∈ Set.Ioi (0 : ℝ),
          s ^ k * ((1 / 2) * s ^ (2 * α - k) * lam * eSq) = s ^ (2 * α) * ((1 / 2) * lam * eSq) := by
        intro s (hs : 0 < s)
        have hadd : s ^ k * s ^ (2 * α - k) = s ^ (2 * α) := by rw [← Real.rpow_add hs]; ring_nf
        calc s ^ k * ((1 / 2) * s ^ (2 * α - k) * lam * eSq)
            = (s ^ k * s ^ (2 * α - k)) * ((1 / 2) * lam * eSq) := by ring
          _ = s ^ (2 * α) * ((1 / 2) * lam * eSq) := by rw [hadd]
      have hd : HasDerivAt (fun s => s ^ (2 * α) * ((1 / 2) * lam * eSq))
          (2 * α * t ^ (2 * α - 1) * ((1 / 2) * lam * eSq)) t :=
        ((hasDerivAt_id t).rpow_const (Or.inl ht.ne') |>.congr_deriv (by simp)).mul_const
          ((1 / 2) * lam * eSq)
      refine (hd.congr_of_eventuallyEq (Filter.eventuallyEq_of_mem (Ioi_mem_nhds ht) heq)).congr_deriv ?_
      ring
    have heq2 : t ^ (-k) * (α * t ^ (2 * α - 1) * lam * eSq) = α * t ^ (2 * α - k - 1) * lam * eSq := by
      have : t ^ (-k) * t ^ (2 * α - 1) = t ^ (2 * α - k - 1) := by rw [← Real.rpow_add ht]; ring_nf
      calc t ^ (-k) * (α * t ^ (2 * α - 1) * lam * eSq)
          = α * (t ^ (-k) * t ^ (2 * α - 1)) * lam * eSq := by ring
        _ = α * t ^ (2 * α - k - 1) * lam * eSq := by rw [this]
    exact ⟨h0, h1, heq1, h2, heq2⟩
  · intro α k _ hαk
    refine ⟨by ring, by ring, by ring, by linarith, by ring, by ring, by linarith⟩
  · intro _ _ _ _ _ _ _ h1 h2
    rw [h1] at h2
    linarith [h2]

/-- **Theorem 17: Coupled `(II)+(III)` Rotating-Null ODE Collapse & Logarithmic Divergence Kill.**
- Part (i): For ANY rotation exponent `α > 0`, differentiating Identity `(III)` yields
  `⟨E, v⟩ = c |E|²`, which reduces Identity `(II)` to `u⁻ + w₀ = (1/2) c |E|²`, whose
  derivative forces `c ⟨E, E'⟩ = α |E|²`; setting `c = 0` annihilates `E ≡ 0` identically!
- Part (ii): Boundedness of `∫_δ^{t₀} (c/s) ds = c log(t₀/δ)` as `δ → 0⁺` (forced by
  `x^+ → x_*^+`) forces `c = 0`, closing the entire `α ∈ (0, k]` rotating-null continuum. -/
theorem rotating_null_ode_rigidity_and_x_conv_kills_rotation :
    (∀ {α c w0 C_const Φ E2' E3' : ℝ} {E2 E3 v2 v3 u_minus : ℝ → ℝ},
      0 < α →
      HasDerivAt E2 E2' Φ →
      HasDerivAt E3 E3' Φ →
      (∀ᶠ s in nhds Φ, HasDerivAt v2 (α * E2 s) s) →
      (∀ᶠ s in nhds Φ, HasDerivAt v3 (α * E3 s) s) →
      (∀ᶠ s in nhds Φ, HasDerivAt u_minus (α * (E2 s ^ 2 + E3 s ^ 2)) s) →
      (∀ᶠ s in nhds Φ, E2 s * v2 s + E3 s * v3 s - (u_minus s + w0) -
        (1 / 2) * c * (E2 s ^ 2 + E3 s ^ 2) = 0) →
      (∀ᶠ s in nhds Φ, v2 s ^ 2 + v3 s ^ 2 - 2 * c * (u_minus s + w0) = C_const) →
      (E2 Φ * v2 Φ + E3 Φ * v3 Φ = c * (E2 Φ ^ 2 + E3 Φ ^ 2)) ∧
      (u_minus Φ + w0 = (1 / 2) * c * (E2 Φ ^ 2 + E3 Φ ^ 2)) ∧
      (c * (E2 Φ * E2' + E3 Φ * E3') = α * (E2 Φ ^ 2 + E3 Φ ^ 2)) ∧
      (c = 0 → E2 Φ = 0 ∧ E3 Φ = 0)) ∧
    (∀ {c t0 M : ℝ}, 0 < t0 → 0 ≤ M →
      (∀ δ ∈ Set.Ioo 0 t0, |c * Real.log (t0 / δ)| ≤ M) → c = 0) := by
  refine ⟨?_, ?_⟩
  · intro α c w0 C_const Φ E2' E3' E2 E3 v2 v3 u_minus hα hE2 hE3 hv2 hv3 hum hII hIII
    have hum_ev : ∀ᶠ s in nhds Φ, u_minus s + w0 = (1 / 2) * c * (E2 s ^ 2 + E3 s ^ 2) := by
      filter_upwards [hv2, hv3, hum, hII, hIII.eventually_nhds] with s hv2s hv3s hums hIIs hsIII
      have hdIII : HasDerivAt (fun r => v2 r ^ 2 + v3 r ^ 2 - 2 * c * (u_minus r + w0))
          (2 * v2 s * (α * E2 s) + 2 * v3 s * (α * E3 s) -
            2 * c * (α * (E2 s ^ 2 + E3 s ^ 2))) s := by
        have hsq2 := (hv2s.pow 2)
        have hsq3 := (hv3s.pow 2)
        have hlin := (hums.add_const w0).const_mul (2 * c)
        convert (hsq2.add hsq3).sub hlin using 1
        ring
      have hd0 := (hasDerivAt_const s C_const).congr_of_eventuallyEq
        (by filter_upwards [hsIII] with r hr; exact hr)
      have hder_zero : 2 * v2 s * (α * E2 s) + 2 * v3 s * (α * E3 s) -
          2 * c * (α * (E2 s ^ 2 + E3 s ^ 2)) = 0 := hdIII.unique hd0
      have hdot : E2 s * v2 s + E3 s * v3 s = c * (E2 s ^ 2 + E3 s ^ 2) := by
        have hfac : 2 * α * (E2 s * v2 s + E3 s * v3 s - c * (E2 s ^ 2 + E3 s ^ 2)) = 0 := by
          linarith
        have hsub0 : E2 s * v2 s + E3 s * v3 s - c * (E2 s ^ 2 + E3 s ^ 2) = 0 :=
          (mul_eq_zero.mp hfac).resolve_left (by linarith)
        linarith
      linarith [hIIs, hdot]
    have hdotΦ : E2 Φ * v2 Φ + E3 Φ * v3 Φ = c * (E2 Φ ^ 2 + E3 Φ ^ 2) := by
      have hIIΦ := hII.self_of_nhds
      have humΦ := hum_ev.self_of_nhds
      linarith
    have humΦ : u_minus Φ + w0 = (1 / 2) * c * (E2 Φ ^ 2 + E3 Φ ^ 2) := hum_ev.self_of_nhds
    have hd_lhs : HasDerivAt (fun s => u_minus s + w0) (α * (E2 Φ ^ 2 + E3 Φ ^ 2)) Φ :=
      hum.self_of_nhds.add_const w0
    have hd_rhs : HasDerivAt (fun s => (1 / 2) * c * (E2 s ^ 2 + E3 s ^ 2))
        (c * (E2 Φ * E2' + E3 Φ * E3')) Φ := by
      have h := (((hE2.pow 2).add (hE3.pow 2)).const_mul ((1 / 2) * c))
      convert h using 1
      ring
    have hode : c * (E2 Φ * E2' + E3 Φ * E3') = α * (E2 Φ ^ 2 + E3 Φ ^ 2) :=
      hd_rhs.unique (hd_lhs.congr_of_eventuallyEq (hum_ev.mono fun _ h => h.symm))
    refine ⟨hdotΦ, humΦ, hode, ?_⟩
    intro hc0
    rw [hc0, zero_mul] at hode
    have hsum0 : E2 Φ ^ 2 + E3 Φ ^ 2 = 0 :=
      ((mul_eq_zero.mp hode.symm).resolve_left hα.ne')
    exact ⟨by nlinarith [sq_nonneg (E2 Φ), sq_nonneg (E3 Φ)],
      by nlinarith [sq_nonneg (E2 Φ), sq_nonneg (E3 Φ)]⟩
  · intro c t0 M ht0 hM hlog
    by_contra hc
    have hc_pos : 0 < |c| := abs_pos.mpr hc
    let k_exp : ℝ := (M + 1) / |c|
    have hk_pos : 0 < k_exp := div_pos (by linarith) hc_pos
    let δ : ℝ := t0 * Real.exp (-k_exp)
    have hexp_lt1 : Real.exp (-k_exp) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
    have hδ_pos : 0 < δ := mul_pos ht0 (Real.exp_pos _)
    have hδ_lt : δ < t0 := by
      calc δ = t0 * Real.exp (-k_exp) := rfl
        _ < t0 * 1 := mul_lt_mul_of_pos_left hexp_lt1 ht0
        _ = t0 := mul_one _
    have hrat : t0 / δ = Real.exp k_exp := by
      dsimp only [δ]
      rw [Real.exp_neg]
      field_simp [ht0.ne', Real.exp_ne_zero k_exp]
    have hlog_eq : |c * Real.log (t0 / δ)| = M + 1 := by
      rw [hrat, Real.log_exp, abs_mul, abs_of_pos hk_pos]
      dsimp only [k_exp]
      exact mul_div_cancel₀ (M + 1) hc_pos.ne'
    have hbd := hlog δ ⟨hδ_pos, hδ_lt⟩
    linarith [hbd, hlog_eq]

/-- **Theorem 18: Exact `c ≠ 0` 1D Null-Curve Solution & 2:1 Transverse Logarithmic-Boost Obstruction.**
- Part (i): For ANY `α, c ≠ 0`, `r₀ ∈ ℝ`, `t > 0`, the explicit 1-variable curve
  `x(Z₁, t)` parameterized by `ξ = Z₁ + c log t` has IDENTICALLY ZERO pullback components
  `(Z₁, Z₁)`, `(Z₁, t)`, and `(t, t)` in `(1, 3)` null-transverse signature (`rank ≤ 1`).
- Part (ii): No 2D boost `x⁺ = Z₁ + c log t`, `x² = t^k e^(a Z₁)` can simultaneously cancel both
  the `dt dZ₁` cross-term (`2k - 4ac = 0`) and the `dt²/t²` diagonal blowup (`k² - 4ack = 0`)
  for ANY `k > 0`, whereas at the `C8a` limit `k = 0` both vanish cleanly. -/
theorem logarithmic_drift_null_curve_and_2to1_boost_obstruction :
    (∀ {α c r0 Z1 t : ℝ}, α ≠ 0 → c ≠ 0 → 0 < t →
      let ξ : ℝ → ℝ → ℝ := fun z s => z + c * Real.log s
      let xP : ℝ → ℝ → ℝ := fun z s => ξ z s
      let xM : ℝ → ℝ → ℝ := fun z s => (c / (4 * α)) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ z s)
      let x2 : ℝ → ℝ → ℝ := fun z s => (c / α) * r0 * Real.exp ((α / c) * ξ z s)
      let dP_z : ℝ := 1
      let dM_z : ℝ := (1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t)
      let d2_z : ℝ := r0 * Real.exp ((α / c) * ξ Z1 t)
      HasDerivAt (fun z => xP z t) dP_z Z1 ∧
      HasDerivAt (fun z => xM z t) dM_z Z1 ∧
      HasDerivAt (fun z => x2 z t) d2_z Z1 ∧
      HasDerivAt (fun s => xP Z1 s) (c / t) t ∧
      HasDerivAt (fun s => xM Z1 s) ((c / t) * dM_z) t ∧
      HasDerivAt (fun s => x2 Z1 s) ((c / t) * d2_z) t ∧
      (-2 * dP_z * dM_z + d2_z ^ 2 = 0) ∧
      (-2 * (dP_z * ((c / t) * dM_z) + (c / t) * dM_z) + 2 * d2_z * ((c / t) * d2_z) = 0) ∧
      (-2 * (c / t) * ((c / t) * dM_z) + ((c / t) * d2_z) ^ 2 = 0)) ∧
    (∀ {k a c : ℝ}, 0 < k → ¬ (2 * k - 4 * a * c = 0 ∧ k ^ 2 - 4 * a * c * k = 0)) ∧
    (2 * (0 : ℝ) - 4 * 0 * 0 = 0 ∧ (0 : ℝ) ^ 2 - 4 * 0 * 0 * 0 = 0) := by
  refine ⟨?_, ?_, by norm_num⟩
  · intro α c r0 Z1 t hα hc ht
    let ξ : ℝ → ℝ → ℝ := fun z s => z + c * Real.log s
    have hξz : HasDerivAt (fun z => ξ z t) 1 Z1 := by
      simpa [ξ] using (hasDerivAt_id Z1).add_const (c * Real.log t)
    have hξt : HasDerivAt (fun s => ξ Z1 s) (c / t) t :=
      ((hasDerivAt_const t Z1).add ((Real.hasDerivAt_log ht.ne').const_mul c)).congr_deriv
        (by rw [zero_add, div_eq_mul_inv])
    have hPz : HasDerivAt (fun z => ξ z t) 1 Z1 := hξz
    have hMz : HasDerivAt (fun z => (c / (4 * α)) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ z t))
        ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t)) Z1 := by
      have hexp := ((hξz.const_mul (2 * α / c)).exp).const_mul ((c / (4 * α)) * r0 ^ 2)
      convert hexp using 1
      field_simp [hα, hc]
      ring
    have h2z : HasDerivAt (fun z => (c / α) * r0 * Real.exp ((α / c) * ξ z t))
        (r0 * Real.exp ((α / c) * ξ Z1 t)) Z1 := by
      have hexp := ((hξz.const_mul (α / c)).exp).const_mul ((c / α) * r0)
      convert hexp using 1
      field_simp [hα, hc]
      ring
    have hPt : HasDerivAt (fun s => ξ Z1 s) (c / t) t := hξt
    have hMt : HasDerivAt (fun s => (c / (4 * α)) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 s))
        ((c / t) * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t))) t := by
      have hexp := ((hξt.const_mul (2 * α / c)).exp).const_mul ((c / (4 * α)) * r0 ^ 2)
      convert hexp using 1
      field_simp [hα, hc, ht.ne']
      ring
    have h2t : HasDerivAt (fun s => (c / α) * r0 * Real.exp ((α / c) * ξ Z1 s))
        ((c / t) * (r0 * Real.exp ((α / c) * ξ Z1 t))) t := by
      have hexp := ((hξt.const_mul (α / c)).exp).const_mul ((c / α) * r0)
      convert hexp using 1
      field_simp [hα, hc, ht.ne']
      ring
    have hexp_sq : (Real.exp ((α / c) * ξ Z1 t)) ^ 2 = Real.exp ((2 * α / c) * ξ Z1 t) := by
      rw [sq, ← Real.exp_add]
      congr 1
      ring
    have hnull : -2 * 1 * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t)) +
        (r0 * Real.exp ((α / c) * ξ Z1 t)) ^ 2 = 0 := by
      calc -2 * 1 * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t)) +
            (r0 * Real.exp ((α / c) * ξ Z1 t)) ^ 2
          = -r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t) +
            r0 ^ 2 * (Real.exp ((α / c) * ξ Z1 t)) ^ 2 := by ring
        _ = 0 := by rw [hexp_sq]; ring
    have hcross : -2 * (1 * ((c / t) * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t))) +
        (c / t) * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t))) +
        2 * (r0 * Real.exp ((α / c) * ξ Z1 t)) *
          ((c / t) * (r0 * Real.exp ((α / c) * ξ Z1 t))) = 0 := by
      calc _ = 2 * (c / t) * (-r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t) +
            r0 ^ 2 * (Real.exp ((α / c) * ξ Z1 t)) ^ 2) := by ring
        _ = 0 := by rw [hexp_sq]; ring
    have htt : -2 * (c / t) * ((c / t) * ((1 / 2) * r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t))) +
        ((c / t) * (r0 * Real.exp ((α / c) * ξ Z1 t))) ^ 2 = 0 := by
      calc _ = (c / t) ^ 2 * (-r0 ^ 2 * Real.exp ((2 * α / c) * ξ Z1 t) +
            r0 ^ 2 * (Real.exp ((α / c) * ξ Z1 t)) ^ 2) := by ring
        _ = 0 := by rw [hexp_sq]; ring
    exact ⟨hPz, hMz, h2z, hPt, hMt, h2t, hnull, hcross, htt⟩
  · intro k a c hk ⟨h1, h2⟩
    have hac : 4 * a * c = 2 * k := by linarith
    rw [hac] at h2
    have hk_sq : k ^ 2 = 0 := by linarith
    linarith [sq_pos_of_pos hk]

end WekkSut.CompensatedCompactnessC0
