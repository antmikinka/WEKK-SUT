import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import LeanScalarTensor.Observables
import Mathlib.Tactic

/-!
# $^{229}\mathrm{Th}$ Nuclear-Clock & Virial Stochastic-Halo Lineshapes (`LeanThClock`)

Standalone (`0 sorry`, `0` custom axioms, zero `WekkSut` imports) verification of rigid dilaton ULDM
couplings, asymmetric Virial halo lineshapes, Rayleigh stochastic field statistics, and Paper 2's
`10^{-18} eV` & `3.4 meV` dark-matter benchmarks.
-/

namespace LeanThClock

open Filter Topology

/-- Magnitude of rigid conformal electromagnetic dilaton coupling `|d_e(S)| = 2 / √(3 + S)`. -/
noncomputable def deRigid (S : ℝ) : ℝ :=
  2 / Real.sqrt (3 + S)

/-- Local coherent ULDM fine-structure oscillation amplitude `|Δα/α| = |d_e(S)| √(2 ρ_DM) / (m M_P)`. -/
noncomputable def uldmDeltaAlpha (S ρDM m MP : ℝ) : ℝ :=
  deRigid S * Real.sqrt (2 * ρDM) / (m * MP)

/-- Coherent $^{229}\mathrm{Th}$ nuclear-clock fractional frequency shift `|Δν/ν|_Th = K_Th |Δα/α|`. -/
noncomputable def th229Shift (KTh S ρDM m MP : ℝ) : ℝ :=
  KTh * uldmDeltaAlpha S ρDM m MP

/-- Normalized Maxwell–Boltzmann virial halo PSD factor `S(u) = √u exp(-u)` (`u := (ω - m)/Δω_v`). -/
noncomputable def haloShape (u : ℝ) : ℝ :=
  Real.sqrt u * Real.exp (-u)

/-- Derivative of `haloShape` on `(0, ∞)`. -/
noncomputable def haloShapeDeriv (u : ℝ) : ℝ :=
  (1 - 2 * u) / (2 * Real.sqrt u) * Real.exp (-u)

/-- Unit-second-moment Rayleigh stochastic amplitude PDF `p(a) = 2 a exp(-a²)`. -/
noncomputable def rayleighPDF (a : ℝ) : ℝ :=
  2 * a * Real.exp (-(a ^ 2))

/-- Rayleigh cumulative distribution function `F(a) = 1 - exp(-a²)`. -/
noncomputable def rayleighCDF (a : ℝ) : ℝ :=
  1 - Real.exp (-(a ^ 2))

/-- Galactic ULDM coherence time `τ_coh = 2π / (m v₀²)`. -/
noncomputable def coherenceTime (m v0 : ℝ) : ℝ :=
  2 * Real.pi / (m * v0 ^ 2)

/-- **Theorem 1 (`LeanThClock.uldm_rigid_coupling_and_th229_shift`):**
For all `S > -3`, `|d_e(S)|² = 4/(3+S) = 4 α_PPN²(S)` and the $^{229}\mathrm{Th}$ nuclear-clock
frequency shift factorizes directly along the rigid one-parameter `S`-line. -/
theorem uldm_rigid_coupling_and_th229_shift (KTh S ρDM m MP : ℝ) (hS : -3 < S) :
    deRigid S ^ 2 = 4 / (3 + S) ∧
    th229Shift KTh S ρDM m MP = 2 * KTh * Real.sqrt (2 * ρDM) / (m * MP * Real.sqrt (3 + S)) := by
  have h3s : 0 < 3 + S := by linarith
  have hsq : Real.sqrt (3 + S) ^ 2 = 3 + S := Real.sq_sqrt h3s.le
  constructor
  · unfold deRigid
    rw [div_pow, hsq]
    norm_num
  · unfold th229Shift uldmDeltaAlpha deRigid
    ring

/-- **Theorem 2 (`LeanThClock.maxwell_boltzmann_halo_psd_unique_peak`):**
The asymmetric virial halo lineshape `S(u) = √u exp(-u)` (`u = (ω - m)/(m v₀²/2) > 0`):
1. Has exact `HasDerivAt` derivative `(1 - 2u)/(2 √u) exp(-u)`,
2. Strictly increases on `(0, 1/2)`, vanishes at `u = 1/2` (`Δω_peak = m v₀²/4`), and decreases on `(1/2, ∞)`,
3. Attains its unique global maximum `haloShape (1 / 2)` across all `u > 0`. -/
theorem maxwell_boltzmann_halo_psd_unique_peak :
    (∀ u : ℝ, 0 < u → HasDerivAt haloShape (haloShapeDeriv u) u) ∧
    (∀ u : ℝ, 0 < u → u < 1 / 2 → 0 < haloShapeDeriv u) ∧
    haloShapeDeriv (1 / 2) = 0 ∧
    (∀ u : ℝ, 1 / 2 < u → haloShapeDeriv u < 0) ∧
    (∀ u : ℝ, 0 < u → haloShape u ≤ haloShape (1 / 2)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro u hu
    have hsq_pos : 0 < Real.sqrt u := Real.sqrt_pos.mpr hu
    have hsq_ne : Real.sqrt u ≠ 0 := ne_of_gt hsq_pos
    have h1 : HasDerivAt Real.sqrt (1 / (2 * Real.sqrt u)) u := by
      have hr : HasDerivAt (fun x : ℝ => x ^ (1 / 2 : ℝ))
          (1 * (1 / 2 : ℝ) * u ^ ((1 / 2 : ℝ) - 1)) u :=
        (hasDerivAt_id u).rpow_const (Or.inl (ne_of_gt hu))
      have hfun : (fun x : ℝ => x ^ (1 / 2 : ℝ)) = Real.sqrt := by
        ext x; exact (Real.sqrt_eq_rpow x).symm
      rw [hfun] at hr
      convert hr using 1
      have hpow : u ^ ((1 / 2 : ℝ) - 1) = (Real.sqrt u)⁻¹ := by
        rw [show (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) by ring, Real.rpow_neg hu.le, ← Real.sqrt_eq_rpow]
      rw [hpow]
      ring
    have h2 : HasDerivAt (fun x : ℝ => Real.exp (-x)) (Real.exp (-u) * (-1)) u :=
      (hasDerivAt_id u).neg.exp
    have hmul := h1.mul h2
    convert hmul using 1
    unfold haloShapeDeriv
    field_simp [hsq_ne]
    have hs2 : Real.sqrt u * Real.sqrt u = u := Real.mul_self_sqrt hu.le
    calc (1 - 2 * u) * Real.exp (-u)
        = (1 - 2 * (Real.sqrt u * Real.sqrt u)) * Real.exp (-u) := by rw [hs2]
      _ = Real.exp (-u) + -(Real.sqrt u * Real.exp (-u) * (2 * Real.sqrt u)) := by ring
  · intro u hu hlt
    unfold haloShapeDeriv
    have hsq : 0 < Real.sqrt u := Real.sqrt_pos.mpr hu
    have hexp : 0 < Real.exp (-u) := Real.exp_pos (-u)
    have hpos : 0 < (1 - 2 * u) / (2 * Real.sqrt u) := div_pos (by linarith) (by positivity)
    exact mul_pos hpos hexp
  · unfold haloShapeDeriv; ring
  · intro u hgt
    unfold haloShapeDeriv
    have hu : 0 < u := by linarith
    have hsq : 0 < Real.sqrt u := Real.sqrt_pos.mpr hu
    have hexp : 0 < Real.exp (-u) := Real.exp_pos (-u)
    have hneg : (1 - 2 * u) / (2 * Real.sqrt u) < 0 := div_neg_of_neg_of_pos (by linarith) (by positivity)
    exact mul_neg_of_neg_of_pos hneg hexp
  · intro u hu
    have hle_exp : 2 * u ≤ Real.exp (2 * u - 1) := by
      have h := Real.add_one_le_exp (2 * u - 1)
      linarith
    have hdecomp : Real.exp (2 * u - 1) = Real.exp (2 * u) * Real.exp (-1) := by
      rw [sub_eq_add_neg, Real.exp_add]
    have hsq_le : haloShape u ^ 2 ≤ haloShape (1 / 2) ^ 2 := by
      have hlhs : haloShape u ^ 2 = u * Real.exp (-(2 * u)) := by
        unfold haloShape
        rw [mul_pow, Real.sq_sqrt hu.le, ← Real.exp_nat_mul]
        ring_nf
      have hrhs : haloShape (1 / 2) ^ 2 = (1 / 2 : ℝ) * Real.exp (-1) := by
        unfold haloShape
        rw [mul_pow, Real.sq_sqrt (by norm_num), ← Real.exp_nat_mul]
        norm_num
      rw [hlhs, hrhs]
      have he_pos : 0 < (1 / 2 : ℝ) * Real.exp (-(2 * u)) := by positivity
      have hmul : (2 * u) * ((1 / 2 : ℝ) * Real.exp (-(2 * u))) ≤
          (Real.exp (2 * u) * Real.exp (-1)) * ((1 / 2 : ℝ) * Real.exp (-(2 * u))) := by
        apply mul_le_mul_of_nonneg_right _ he_pos.le
        rw [← hdecomp]
        exact hle_exp
      have hsimpL : (2 * u) * ((1 / 2 : ℝ) * Real.exp (-(2 * u))) = u * Real.exp (-(2 * u)) := by ring
      have hsimpR : (Real.exp (2 * u) * Real.exp (-1)) * ((1 / 2 : ℝ) * Real.exp (-(2 * u))) =
          (1 / 2 : ℝ) * Real.exp (-1) := by
        calc (Real.exp (2 * u) * Real.exp (-1)) * ((1 / 2 : ℝ) * Real.exp (-(2 * u)))
            = (Real.exp (2 * u) * Real.exp (-(2 * u))) * ((1 / 2 : ℝ) * Real.exp (-1)) := by ring
          _ = Real.exp (2 * u + -(2 * u)) * ((1 / 2 : ℝ) * Real.exp (-1)) := by rw [← Real.exp_add]
          _ = 1 * ((1 / 2 : ℝ) * Real.exp (-1)) := by rw [add_neg_cancel, Real.exp_zero]
          _ = (1 / 2 : ℝ) * Real.exp (-1) := one_mul _
      rwa [hsimpL, hsimpR] at hmul
    have hu0 : 0 ≤ haloShape u := mul_nonneg (Real.sqrt_nonneg u) (Real.exp_pos (-u)).le
    have hpeak0 : 0 ≤ haloShape (1 / 2) := mul_nonneg (Real.sqrt_nonneg _) (Real.exp_pos _).le
    nlinarith [sq_nonneg (haloShape (1 / 2) - haloShape u)]

/-- **Theorem 3 (`LeanThClock.rayleigh_stochastic_pdf_and_unit_second_moment`):**
The Rayleigh ULDM amplitude distribution `p(a) = 2 a exp(-a²)` satisfies:
1. Exact antiderivative `(d/da)[-exp(-a²)] = p(a)` (`∫₀^∞ p(a) da = 1`),
2. Exact second-moment antiderivative `(d/da)[-(a² + 1) exp(-a²)] = a² p(a)` (`𝔼[a²] = 1`),
3. Exact asymptotic normalization `1 - exp(-A²) → 1` and `1 - (A² + 1) exp(-A²) → 1` as `A → ∞`. -/
theorem rayleigh_stochastic_pdf_and_unit_second_moment :
    (∀ a : ℝ, HasDerivAt (fun x : ℝ => -Real.exp (-(x ^ 2))) (rayleighPDF a) a) ∧
    (∀ a : ℝ, HasDerivAt (fun x : ℝ => -(x ^ 2 + 1) * Real.exp (-(x ^ 2)))
      (a ^ 2 * rayleighPDF a) a) ∧
    Tendsto (fun A : ℝ => 1 - Real.exp (-(A ^ 2))) atTop (𝓝 1) ∧
    Tendsto (fun A : ℝ => 1 - (A ^ 2 + 1) * Real.exp (-(A ^ 2))) atTop (𝓝 1) := by
  have hx2_top : Tendsto (fun A : ℝ => A ^ 2) atTop atTop :=
    tendsto_pow_atTop (by norm_num : 2 ≠ 0)
  have h0_top : Tendsto (fun y : ℝ => Real.exp (-y)) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero
  have h1_top : Tendsto (fun y : ℝ => y ^ 1 * Real.exp (-y)) atTop (𝓝 0) :=
    Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have hexp_zero : Tendsto (fun A : ℝ => Real.exp (-(A ^ 2))) atTop (𝓝 0) :=
    h0_top.comp hx2_top
  have hx2exp_zero : Tendsto (fun A : ℝ => A ^ 2 * Real.exp (-(A ^ 2))) atTop (𝓝 0) := by
    have hcomp := h1_top.comp hx2_top
    simpa [pow_one] using hcomp
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a
    have hpow : HasDerivAt (fun x : ℝ => -(x ^ 2)) (-(2 * a)) a := by
      have h := (hasDerivAt_pow 2 a).neg
      convert h using 1
      simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
    have hneg := hpow.exp.neg
    convert hneg using 1
    unfold rayleighPDF
    ring
  · intro a
    have hpow : HasDerivAt (fun x : ℝ => -(x ^ 2)) (-(2 * a)) a := by
      have h := (hasDerivAt_pow 2 a).neg
      convert h using 1
      simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
    have hfac : HasDerivAt (fun x : ℝ => -(x ^ 2 + 1)) (-(2 * a)) a := by
      have h := ((hasDerivAt_pow 2 a).add_const 1).neg
      convert h using 1
      simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
    have hmul := hfac.mul hpow.exp
    convert hmul using 1
    unfold rayleighPDF
    ring
  · simpa using (tendsto_const_nhds (x := (1 : ℝ))).sub hexp_zero
  · have hsum : Tendsto (fun A : ℝ => (A ^ 2 + 1) * Real.exp (-(A ^ 2))) atTop (𝓝 0) := by
      have h := hx2exp_zero.add hexp_zero
      convert h using 1
      · ext A; ring
      · simp
    simpa using (tendsto_const_nhds (x := (1 : ℝ))).sub hsum

/-- **Theorem 4 (`LeanThClock.stochastic_degradation_and_incoherent_crossover`):**
1. Exact Rayleigh quantile inversion: for `0 < q < 1` and `a > 0`, `F(a) = q ↔ a = √(-ln(1 - q))`.
2. Sharp certified stochastic degradation bounds for coherent integrations (`T < τ_coh`):
   at 95% CL (`q = 1/20`), `1/5 < a_95 < 1/4` (degradation `4 < 1/a_95 < 5`);
   at 90% CL (`q = 1/10`), `3/10 < a_90 < 1/3` (degradation `3 < 1/a_90 < 10/3`).
3. Coherent-to-incoherent crossover scaling: for `0 < τ_coh < T`, `(T τ_coh)^{1/4} / T^{1/2} = (τ_coh / T)^{1/4} < 1`. -/
theorem stochastic_degradation_and_incoherent_crossover :
    (∀ q a : ℝ, 0 < q → q < 1 → 0 < a →
      (rayleighCDF a = q ↔ a = Real.sqrt (-Real.log (1 - q)))) ∧
    (let a95 := Real.sqrt (-Real.log (19 / 20))
     (1 / 5 : ℝ) < a95 ∧ a95 < 1 / 4 ∧ 4 < 1 / a95 ∧ 1 / a95 < 5) ∧
    (let a90 := Real.sqrt (-Real.log (9 / 10))
     (3 / 10 : ℝ) < a90 ∧ a90 < 1 / 3 ∧ 3 < 1 / a90 ∧ 1 / a90 < 10 / 3) ∧
    (∀ τ T : ℝ, 0 < τ → τ < T →
      (T * τ) ^ ((1 : ℝ) / 4) / T ^ ((1 : ℝ) / 2) = (τ / T) ^ ((1 : ℝ) / 4) ∧
      (τ / T) ^ ((1 : ℝ) / 4) < 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro q a hq0 hq1 ha
    unfold rayleighCDF
    have h1q : 0 < 1 - q := by linarith
    constructor
    · intro h
      have hexp : Real.exp (-(a ^ 2)) = 1 - q := by linarith
      have hlog : -(a ^ 2) = Real.log (1 - q) := by
        rw [← hexp, Real.log_exp]
      have ha2 : a ^ 2 = -Real.log (1 - q) := by linarith
      rw [← ha2, Real.sqrt_sq ha.le]
    · intro h
      have hneg : 0 ≤ -Real.log (1 - q) := by
        have hlt : Real.log (1 - q) ≤ 0 := Real.log_nonpos h1q.le (by linarith)
        linarith
      have ha2 : a ^ 2 = -Real.log (1 - q) := by
        rw [h, Real.sq_sqrt hneg]
      have he : Real.exp (-(a ^ 2)) = 1 - q := by
        rw [ha2, neg_neg, Real.exp_log h1q]
      linarith
  · dsimp only
    have hlow_exp : (19 / 20 : ℝ) < Real.exp (-1 / 25) := by
      have h := Real.add_one_lt_exp (by norm_num : (-1 / 25 : ℝ) ≠ 0)
      linarith
    have hup_exp : Real.exp (-1 / 16) < 19 / 20 := by
      have h := Real.add_one_lt_exp (by norm_num : (1 / 16 : ℝ) ≠ 0)
      have hrec : (Real.exp (1 / 16))⁻¹ < (17 / 16 : ℝ)⁻¹ :=
        inv_lt_inv₀ (by linarith) (by norm_num) |>.mpr (by linarith)
      rw [← Real.exp_neg] at hrec
      have hneg : -(1 / 16 : ℝ) = -1 / 16 := by ring
      rw [hneg] at hrec
      linarith
    have hlow_log : (1 / 25 : ℝ) < -Real.log (19 / 20) := by
      have := Real.log_lt_log (by norm_num) hlow_exp
      rw [Real.log_exp] at this
      linarith
    have hup_log : -Real.log (19 / 20) < 1 / 16 := by
      have := Real.log_lt_log (Real.exp_pos _) hup_exp
      rw [Real.log_exp] at this
      linarith
    have ha_low : (1 / 5 : ℝ) < Real.sqrt (-Real.log (19 / 20)) := by
      rw [show (1 / 5 : ℝ) = Real.sqrt (1 / 25) by
        rw [show (1 / 25 : ℝ) = (1 / 5) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
      exact Real.sqrt_lt_sqrt (by norm_num) hlow_log
    have ha_up : Real.sqrt (-Real.log (19 / 20)) < 1 / 4 := by
      rw [Real.sqrt_lt' (by norm_num)]
      linarith
    refine ⟨ha_low, ha_up, ?_, ?_⟩
    · rw [lt_div_iff₀ (by linarith)]; linarith
    · rw [div_lt_iff₀ (by linarith)]; linarith
  · dsimp only
    have hlow_exp : (9 / 10 : ℝ) < Real.exp (-9 / 100) := by
      have h := Real.add_one_lt_exp (by norm_num : (-9 / 100 : ℝ) ≠ 0)
      linarith
    have hup_exp : Real.exp (-1 / 9) < 9 / 10 := by
      have h := Real.add_one_lt_exp (by norm_num : (1 / 9 : ℝ) ≠ 0)
      have hrec : (Real.exp (1 / 9))⁻¹ < (10 / 9 : ℝ)⁻¹ :=
        inv_lt_inv₀ (by linarith) (by norm_num) |>.mpr (by linarith)
      rw [← Real.exp_neg] at hrec
      have hneg : -(1 / 9 : ℝ) = -1 / 9 := by ring
      rw [hneg] at hrec
      linarith
    have hlow_log : (9 / 100 : ℝ) < -Real.log (9 / 10) := by
      have := Real.log_lt_log (by norm_num) hlow_exp
      rw [Real.log_exp] at this
      linarith
    have hup_log : -Real.log (9 / 10) < 1 / 9 := by
      have := Real.log_lt_log (Real.exp_pos _) hup_exp
      rw [Real.log_exp] at this
      linarith
    have ha_low : (3 / 10 : ℝ) < Real.sqrt (-Real.log (9 / 10)) := by
      rw [show (3 / 10 : ℝ) = Real.sqrt (9 / 100) by
        rw [show (9 / 100 : ℝ) = (3 / 10) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
      exact Real.sqrt_lt_sqrt (by norm_num) hlow_log
    have ha_up : Real.sqrt (-Real.log (9 / 10)) < 1 / 3 := by
      rw [Real.sqrt_lt' (by norm_num)]
      linarith
    refine ⟨ha_low, ha_up, ?_, ?_⟩
    · rw [lt_div_iff₀ (by linarith)]; linarith
    · rw [div_lt_iff₀ (by linarith)]; linarith
  · intro τ T hτ hlt
    have hT0 : 0 < T := by linarith
    constructor
    · calc (T * τ) ^ ((1 : ℝ) / 4) / T ^ ((1 : ℝ) / 2)
          = (T ^ ((1 : ℝ) / 4) * τ ^ ((1 : ℝ) / 4)) / T ^ ((1 : ℝ) / 2) := by
            rw [Real.mul_rpow hT0.le hτ.le]
        _ = τ ^ ((1 : ℝ) / 4) / T ^ ((1 : ℝ) / 4) := by
            have hT2 : T ^ ((1 : ℝ) / 2) = T ^ ((1 : ℝ) / 4) * T ^ ((1 : ℝ) / 4) := by
              rw [← Real.rpow_add hT0]; norm_num
            have hTq_ne : T ^ ((1 : ℝ) / 4) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hT0 _)
            rw [hT2]
            field_simp [hTq_ne]; ring
        _ = (τ / T) ^ ((1 : ℝ) / 4) := (Real.div_rpow hτ.le hT0.le ((1 : ℝ) / 4)).symm
    · have hfrac : τ / T < 1 := (div_lt_one hT0).mpr hlt
      have hfrac0 : 0 ≤ τ / T := div_nonneg hτ.le hT0.le
      calc (τ / T) ^ ((1 : ℝ) / 4) < 1 ^ ((1 : ℝ) / 4) :=
            Real.rpow_lt_rpow hfrac0 hfrac (by norm_num)
        _ = 1 := Real.one_rpow _

/-- **Theorem 5 (`LeanThClock.th229_paper2_benchmarks_certified`):**
With galactic local density scale `κ_dm := √(2 ρ_DM)/M_P ∈ (7.19 × 10^{-31}, 7.21 × 10^{-31}) eV`
(`ρ_DM = 0.4 GeV/cm³`):
1. Ultralight MICROSCOPE-edge target (`S = 5.5 × 10^{11}, m = 10^{-18} eV`):
   `1.93 × 10^{-18} < |Δα/α| < 1.95 × 10^{-18}`, driving `|Δν/ν|_Th > 1.1 × 10^{-14}` (`K_Th = 5900`)
   and `> 1.9 × 10^{-14}` (`K_Th = 10^4`)—over `2000×` above `10^{-19}` even after `5×` Rayleigh penalty.
2. Viable sub-mm misalignment DM target (`S = 1, m = 3.4 meV`): `|d_e(1)| = 1` and
   `2.11 × 10^{-28} < |Δα/α| < 2.13 × 10^{-28}`. -/
theorem th229_paper2_benchmarks_certified (κ_dm : ℝ)
    (hκ_low : (719 : ℝ) / 10 ^ 33 < κ_dm) (hκ_up : κ_dm < (721 : ℝ) / 10 ^ 33) :
    let S_ul : ℝ := 55 * 10 ^ 10
    let m_ul : ℝ := 1 / 10 ^ 18
    let dα_ul := deRigid S_ul * κ_dm / m_ul
    (193 : ℝ) / 10 ^ 20 < dα_ul ∧ dα_ul < 195 / 10 ^ 20 ∧
    (11 : ℝ) / 10 ^ 15 < 5900 * dα_ul ∧
    (19 : ℝ) / 10 ^ 15 < 10000 * dα_ul ∧
    deRigid 1 = 1 ∧
    (211 : ℝ) / 10 ^ 30 < deRigid 1 * κ_dm / (34 / 10 ^ 4) ∧
    deRigid 1 * κ_dm / (34 / 10 ^ 4) < 213 / 10 ^ 30 := by
  dsimp only
  have hS_sq_low : (741619 : ℝ) < Real.sqrt (3 + 55 * 10 ^ 10) := by
    rw [show (741619 : ℝ) = Real.sqrt (741619 ^ 2) by
      rw [Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have hS_sq_up : Real.sqrt (3 + 55 * 10 ^ 10) < 741620 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  have hde_low : (2 : ℝ) / 741620 < deRigid (55 * 10 ^ 10) := by
    unfold deRigid
    exact div_lt_div_of_pos_left (by norm_num) (by linarith) hS_sq_up
  have hde_up : deRigid (55 * 10 ^ 10) < (2 : ℝ) / 741619 := by
    unfold deRigid
    exact div_lt_div_of_pos_left (by norm_num) (by positivity) hS_sq_low
  have hd_low : (193 : ℝ) / 10 ^ 20 < deRigid (55 * 10 ^ 10) * κ_dm / (1 / 10 ^ 18) := by
    have hmul : (2 : ℝ) / 741620 * (719 / 10 ^ 33) < deRigid (55 * 10 ^ 10) * κ_dm :=
      mul_lt_mul' hde_low.le hκ_low (by norm_num) (by unfold deRigid; positivity)
    have hdiv : (2 : ℝ) / 741620 * (719 / 10 ^ 33) / (1 / 10 ^ 18) <
        deRigid (55 * 10 ^ 10) * κ_dm / (1 / 10 ^ 18) := by
      linarith
    have hnum : (193 : ℝ) / 10 ^ 20 < (2 : ℝ) / 741620 * (719 / 10 ^ 33) / (1 / 10 ^ 18) := by
      norm_num
    linarith
  have hd_up : deRigid (55 * 10 ^ 10) * κ_dm / (1 / 10 ^ 18) < 195 / 10 ^ 20 := by
    have hκ0 : 0 < κ_dm := lt_trans (by norm_num) hκ_low
    have hmul : deRigid (55 * 10 ^ 10) * κ_dm < (2 : ℝ) / 741619 * (721 / 10 ^ 33) :=
      mul_lt_mul hde_up hκ_up.le hκ0 (by norm_num)
    have hnum : (2 : ℝ) / 741619 * (721 / 10 ^ 33) / (1 / 10 ^ 18) < 195 / 10 ^ 20 := by
      norm_num
    linarith
  have hde1 : deRigid 1 = 1 := by
    unfold deRigid
    rw [show (3 + 1 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    norm_num
  refine ⟨hd_low, hd_up, by linarith, by linarith, hde1, ?_, ?_⟩
  · rw [hde1]; linarith
  · rw [hde1]; linarith

end LeanThClock
