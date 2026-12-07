import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.FundThmCalculus
import LeanThClock.HaloLineshape
import Mathlib.Tactic

/-!
# AION / MAGIS / AEDGE Atom Gradiometer Transfer & Dual-Channel Discriminator (`LeanThClock`)

Standalone (`0 sorry`, `0` custom axioms, zero `WekkSut` imports) verification of:
1. Exact `intervalIntegral` Mach–Zehnder two-gradiometer ULDM phase response,
2. Universal transfer-function envelopes & resonant peaks,
3. Parameter-free `^{229}\mathrm{Th} / ^{87}\mathrm{Sr}` dual-channel ratio `K_Th / 2`,
4. Certified AION-100 / MAGIS-100 & space AEDGE phase benchmarks.
-/

namespace LeanThClock

private theorem integral_cos_affine (m φ a b : ℝ) (hm : m ≠ 0) :
    ∫ t in a..b, Real.cos (m * t + φ) = (Real.sin (m * b + φ) - Real.sin (m * a + φ)) / m := by
  have hderiv : ∀ x ∈ Set.uIcc a b,
      HasDerivAt (fun t : ℝ => Real.sin (m * t + φ) / m) (Real.cos (m * x + φ)) x := by
    intro x _
    have harg : HasDerivAt (fun t : ℝ => m * t + φ) m x := by
      simpa using ((hasDerivAt_id x).const_mul m).add_const φ
    have hdiv := harg.sin.div_const m
    convert hdiv using 1
    field_simp [hm]
  have hint : IntervalIntegrable (fun t : ℝ => Real.cos (m * t + φ)) MeasureTheory.volume a b :=
    (Real.continuous_cos.comp
      ((continuous_const.mul continuous_id).add continuous_const)).intervalIntegrable a b
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  ring

private theorem sin_second_diff_identity (θ α : ℝ) :
    -Real.sin (θ + 2 * α) + 2 * Real.sin θ - Real.sin (θ - 2 * α) =
      4 * Real.sin α ^ 2 * Real.sin θ := by
  rw [Real.sin_add, Real.sin_sub, Real.cos_two_mul]
  have hsc : Real.cos α ^ 2 = 1 - Real.sin α ^ 2 := by
    linarith [Real.sin_sq_add_cos_sq α]
  rw [hsc]
  ring

/-- **Theorem 6 (`LeanThClock.mach_zehnder_gradiometer_exact_intervalIntegral`):**
Integrating the ULDM optical-transition oscillation `cos(m t + φ)` over two identical Mach–Zehnder
interferometers of interrogation time `T` separated by baseline `L` yields the exact closed-form
differential phase factor `(8 / m) sin²(m T / 2) sin(m L / 2) cos(m (t₀ + T + L / 2) + φ)`. -/
theorem mach_zehnder_gradiometer_exact_intervalIntegral
    (m T L t0 φ : ℝ) (hm : m ≠ 0) :
    ((∫ t in (t0 + L)..(t0 + L + T), Real.cos (m * t + φ)) -
      (∫ t in (t0 + L + T)..(t0 + L + 2 * T), Real.cos (m * t + φ))) -
    ((∫ t in t0..(t0 + T), Real.cos (m * t + φ)) -
      (∫ t in (t0 + T)..(t0 + 2 * T), Real.cos (m * t + φ))) =
      (8 / m) * Real.sin (m * T / 2) ^ 2 * Real.sin (m * L / 2) *
        Real.cos (m * (t0 + T + L / 2) + φ) := by
  rw [integral_cos_affine m φ (t0 + L) (t0 + L + T) hm,
      integral_cos_affine m φ (t0 + L + T) (t0 + L + 2 * T) hm,
      integral_cos_affine m φ t0 (t0 + T) hm,
      integral_cos_affine m φ (t0 + T) (t0 + 2 * T) hm]
  set α := m * T / 2
  set β := m * L / 2
  set u := m * (t0 + T + L / 2) + φ
  have e_L : m * (t0 + L) + φ = (u + β) - 2 * α := by dsimp [u, α, β]; ring
  have e_LT : m * (t0 + L + T) + φ = u + β := by dsimp [u, α, β]; ring
  have e_L2T : m * (t0 + L + 2 * T) + φ = (u + β) + 2 * α := by dsimp [u, α, β]; ring
  have e_0 : m * t0 + φ = (u - β) - 2 * α := by dsimp [u, α, β]; ring
  have e_T : m * (t0 + T) + φ = u - β := by dsimp [u, α, β]; ring
  have e_2T : m * (t0 + 2 * T) + φ = (u - β) + 2 * α := by dsimp [u, α, β]; ring
  rw [e_L, e_LT, e_L2T, e_0, e_T, e_2T]
  have hnum1 : -Real.sin (u + β + 2 * α) + 2 * Real.sin (u + β) - Real.sin (u + β - 2 * α) =
      4 * Real.sin α ^ 2 * Real.sin (u + β) := sin_second_diff_identity (u + β) α
  have hnum2 : -Real.sin (u - β + 2 * α) + 2 * Real.sin (u - β) - Real.sin (u - β - 2 * α) =
      4 * Real.sin α ^ 2 * Real.sin (u - β) := sin_second_diff_identity (u - β) α
  have hdiff : Real.sin (u + β) - Real.sin (u - β) = 2 * Real.sin β * Real.cos u := by
    rw [Real.sin_add, Real.sin_sub]; ring
  field_simp [hm]
  calc (Real.sin (u + β) - Real.sin (u + β - 2 * α) -
          (Real.sin (u + β + 2 * α) - Real.sin (u + β))) -
        (Real.sin (u - β) - Real.sin (u - β - 2 * α) -
          (Real.sin (u - β + 2 * α) - Real.sin (u - β)))
      = (-Real.sin (u + β + 2 * α) + 2 * Real.sin (u + β) - Real.sin (u + β - 2 * α)) -
        (-Real.sin (u - β + 2 * α) + 2 * Real.sin (u - β) - Real.sin (u - β - 2 * α)) := by ring
    _ = 4 * Real.sin α ^ 2 * Real.sin (u + β) - 4 * Real.sin α ^ 2 * Real.sin (u - β) := by
        rw [hnum1, hnum2]
    _ = 4 * Real.sin α ^ 2 * (Real.sin (u + β) - Real.sin (u - β)) := by ring
    _ = 4 * Real.sin α ^ 2 * (2 * Real.sin β * Real.cos u) := by rw [hdiff]
    _ = 8 * Real.sin α ^ 2 * Real.sin β * Real.cos u := by ring

/-- Atom-gradiometer transfer amplitude `G(m, T, L) = (8/m) sin²(mT/2) |sin(mL/2)|`. -/
noncomputable def gradiometerTransfer (m T L : ℝ) : ℝ :=
  (8 / m) * Real.sin (m * T / 2) ^ 2 * |Real.sin (m * L / 2)|

private theorem abs_sin_le_of_nonneg {x : ℝ} (hx : 0 ≤ x) : |Real.sin x| ≤ x := by
  have hftc : (∫ t in (0 : ℝ)..x, Real.cos t) = Real.sin x - Real.sin 0 :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => Real.hasDerivAt_sin t)
      (Real.continuous_cos.intervalIntegrable 0 x)
  rw [Real.sin_zero, sub_zero] at hftc
  rw [← hftc]
  calc |∫ t in (0 : ℝ)..x, Real.cos t|
      ≤ ∫ t in (0 : ℝ)..x, |Real.cos t| := intervalIntegral.abs_integral_le_integral_abs hx
    _ ≤ ∫ _t in (0 : ℝ)..x, (1 : ℝ) :=
      intervalIntegral.integral_mono_on hx (Real.continuous_cos.abs.intervalIntegrable 0 x)
        (continuous_const.intervalIntegrable 0 x) (fun t _ => Real.abs_cos_le_one t)
    _ = x := by simp

/-- **Theorem 7 (`LeanThClock.gradiometer_envelope_and_resonance_peaks`):**
For all `m, T, L > 0`, the gradiometer transfer function satisfies:
1. Sub-wavelength ceiling `G(m, T, L) ≤ 4 L`,
2. Deep IR `m²` suppression `G(m, T, L) ≤ m² T² L`,
3. High-mass envelope `G(m, T, L) ≤ 8 / m`,
4. Exact first interrogation resonance `G(π / T, T, L) = (8 T / π) |sin(π L / (2 T))|`. -/
theorem gradiometer_envelope_and_resonance_peaks (m T L : ℝ)
    (hm : 0 < m) (hT : 0 < T) (hL : 0 < L) :
    gradiometerTransfer m T L ≤ 4 * L ∧
    gradiometerTransfer m T L ≤ m ^ 2 * T ^ 2 * L ∧
    gradiometerTransfer m T L ≤ 8 / m ∧
    gradiometerTransfer (Real.pi / T) T L =
      (8 * T / Real.pi) * |Real.sin (Real.pi * L / (2 * T))| := by
  have hm_ne : m ≠ 0 := ne_of_gt hm
  have hT_ne : T ≠ 0 := ne_of_gt hT
  have h8m : 0 < 8 / m := by positivity
  have hsinT2_nonneg : 0 ≤ Real.sin (m * T / 2) ^ 2 := sq_nonneg _
  have hsinT2_le : Real.sin (m * T / 2) ^ 2 ≤ 1 := Real.sin_sq_le_one (m * T / 2)
  have hsinL_abs : |Real.sin (m * L / 2)| ≤ m * L / 2 := abs_sin_le_of_nonneg (by positivity)
  have hsinL_le1 : |Real.sin (m * L / 2)| ≤ 1 := Real.abs_sin_le_one (m * L / 2)
  have hsinT_abs : |Real.sin (m * T / 2)| ≤ m * T / 2 := abs_sin_le_of_nonneg (by positivity)
  have hsinT2_bound : Real.sin (m * T / 2) ^ 2 ≤ (m * T / 2) ^ 2 := by
    have hsq : |Real.sin (m * T / 2)| ^ 2 ≤ (m * T / 2) ^ 2 :=
      pow_le_pow_left₀ (abs_nonneg _) hsinT_abs 2
    simpa [sq_abs] using hsq
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold gradiometerTransfer
    calc (8 / m) * Real.sin (m * T / 2) ^ 2 * |Real.sin (m * L / 2)|
        ≤ (8 / m) * 1 * (m * L / 2) := by
          apply mul_le_mul
          · exact mul_le_mul_of_nonneg_left hsinT2_le h8m.le
          · exact hsinL_abs
          · exact abs_nonneg _
          · positivity
      _ = 4 * L := by field_simp [hm_ne]; ring
  · unfold gradiometerTransfer
    calc (8 / m) * Real.sin (m * T / 2) ^ 2 * |Real.sin (m * L / 2)|
        ≤ (8 / m) * (m * T / 2) ^ 2 * (m * L / 2) := by
          apply mul_le_mul
          · exact mul_le_mul_of_nonneg_left hsinT2_bound h8m.le
          · exact hsinL_abs
          · exact abs_nonneg _
          · positivity
      _ = m ^ 2 * T ^ 2 * L := by field_simp [hm_ne]; ring
  · unfold gradiometerTransfer
    calc (8 / m) * Real.sin (m * T / 2) ^ 2 * |Real.sin (m * L / 2)|
        ≤ (8 / m) * 1 * 1 := by
          apply mul_le_mul
          · exact mul_le_mul_of_nonneg_left hsinT2_le h8m.le
          · exact hsinL_le1
          · exact abs_nonneg _
          · positivity
      _ = 8 / m := by ring
  · unfold gradiometerTransfer
    have hargT : Real.pi / T * T / 2 = Real.pi / 2 := by field_simp [hT_ne]
    have hargL : Real.pi / T * L / 2 = Real.pi * L / (2 * T) := by ring
    rw [hargT, hargL, Real.sin_pi_div_two]
    have hdiv : 8 / (Real.pi / T) = 8 * T / Real.pi := by
      field_simp [hT_ne, Real.pi_ne_zero]
    rw [hdiv, one_pow, mul_one]

/-- **Theorem 8 (`LeanThClock.dual_channel_th229_sr87_parameter_free_discriminator`):**
Comparing a simultaneous $^{229}\mathrm{Th}$ nuclear clock frequency shift with a $^{87}\mathrm{Sr}$
optical/gradiometer transition (`K_Sr = 2`) cancels the unknown brane parameter `S`, local halo
density `ρ_DM`, scalar mass `m`, and random stochastic Rayleigh factor `a_stoch` identically,
yielding the parameter-free nuclear-enhancement signature `K_Th / 2`. -/
theorem dual_channel_th229_sr87_parameter_free_discriminator
    (KTh S ρDM m MP a_stoch : ℝ)
    (hS : -3 < S) (hρ : 0 < ρDM) (hm : 0 < m) (hMP : 0 < MP) (ha : 0 < a_stoch) :
    (a_stoch * th229Shift KTh S ρDM m MP) / (a_stoch * (2 * uldmDeltaAlpha S ρDM m MP)) = KTh / 2 := by
  have h3s : 0 < 3 + S := by linarith
  have ha_ne : a_stoch ≠ 0 := ne_of_gt ha
  have hd_pos : 0 < uldmDeltaAlpha S ρDM m MP := by
    unfold uldmDeltaAlpha deRigid
    have hnum : 0 < 2 / Real.sqrt (3 + S) * Real.sqrt (2 * ρDM) := by positivity
    exact div_pos hnum (mul_pos hm hMP)
  have hd_ne : uldmDeltaAlpha S ρDM m MP ≠ 0 := ne_of_gt hd_pos
  unfold th229Shift
  field_simp [ha_ne, hd_ne]; ring

/-- Peak LMT optical atom-gradiometer phase response `4 n_LMT L_{eV⁻¹} K_A ω_A |Δα/α|`. -/
noncomputable def lmtPeakPhase (nLMT L_eVInv KA ωA dα : ℝ) : ℝ :=
  4 * nLMT * L_eVInv * KA * ωA * dα

/-- **Theorem 9 (`LeanThClock.aion_magis_aedge_certified_benchmarks`):**
In the sub-wavelength LMT optical regime (`K_A = 2`, `ω_A = 1.775 eV`, `n_LMT = 1000`, `S = 5.5 × 10^{11}`,
`κ_dm > 7.19 × 10^{-31} eV`, `1 m ≈ 5.068 × 10^6 eV⁻¹`):
1. Terrestrial 100 m gradiometer (**AION-100 / MAGIS-100**, `m = 1.45 × 10^{-15} eV`, `f ≈ 0.35 Hz`):
   `ΔΦ_peak > 9 × 10^{-9} rad` (yielding `SNR > 5` over a `1 yr` run at `10^{-5} rad/√Hz`).
2. Space baseline (**AEDGE**, `L = 4.4 × 10^7 m`, `m = 4 × 10^{-18} eV`, `f ≈ 1 mHz`):
   `ΔΦ_peak > 3/2 rad` (`> 10^8 ×` above `10^{-8} rad` integrated sensitivity). -/
theorem aion_magis_aedge_certified_benchmarks (κ_dm L100m LAedge : ℝ)
    (hκ : (719 : ℝ) / 10 ^ 33 < κ_dm)
    (hL100 : (506 : ℝ) * 10 ^ 6 < L100m)
    (hLAedge : (222 : ℝ) * 10 ^ 12 < LAedge) :
    let S_ul : ℝ := 55 * 10 ^ 10
    let dα_100 := deRigid S_ul * κ_dm / (145 / 10 ^ 17)
    let dα_AEDGE := deRigid S_ul * κ_dm / (4 / 10 ^ 18)
    (9 : ℝ) / 10 ^ 9 < lmtPeakPhase 1000 L100m 2 (1775 / 1000) dα_100 ∧
    (3 / 2 : ℝ) < lmtPeakPhase 1000 LAedge 2 (1775 / 1000) dα_AEDGE := by
  dsimp only
  have hS_sq_up : Real.sqrt (3 + 55 * 10 ^ 10) < 741620 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  have hde_low : (2 : ℝ) / 741620 < deRigid (55 * 10 ^ 10) := by
    unfold deRigid
    exact div_lt_div_of_pos_left (by norm_num) (Real.sqrt_pos.mpr (by norm_num)) hS_sq_up
  have hd_100 : (133 : ℝ) / 10 ^ 23 < deRigid (55 * 10 ^ 10) * κ_dm / (145 / 10 ^ 17) := by
    have hmul : (2 : ℝ) / 741620 * (719 / 10 ^ 33) < deRigid (55 * 10 ^ 10) * κ_dm :=
      mul_lt_mul' hde_low.le hκ (by norm_num) (by unfold deRigid; positivity)
    have hnum : (133 : ℝ) / 10 ^ 23 < (2 : ℝ) / 741620 * (719 / 10 ^ 33) / (145 / 10 ^ 17) := by
      norm_num
    linarith
  have hd_aedge : (484 : ℝ) / 10 ^ 21 < deRigid (55 * 10 ^ 10) * κ_dm / (4 / 10 ^ 18) := by
    have hmul : (2 : ℝ) / 741620 * (719 / 10 ^ 33) < deRigid (55 * 10 ^ 10) * κ_dm :=
      mul_lt_mul' hde_low.le hκ (by norm_num) (by unfold deRigid; positivity)
    have hnum : (484 : ℝ) / 10 ^ 21 < (2 : ℝ) / 741620 * (719 / 10 ^ 33) / (4 / 10 ^ 18) := by
      norm_num
    linarith
  constructor
  · unfold lmtPeakPhase
    have hmul := mul_lt_mul' hL100.le hd_100 (by norm_num) (by positivity)
    nlinarith
  · unfold lmtPeakPhase
    have hmul := mul_lt_mul' hLAedge.le hd_aedge (by norm_num) (by positivity)
    nlinarith

end LeanThClock
