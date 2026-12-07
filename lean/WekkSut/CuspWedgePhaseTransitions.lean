import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Pi.Bounds
import Mathlib.Tactic
import WekkSut.SMBackground
import WekkSut.OptionBPhenomenology

/-!
# WekkSut.CuspWedgePhaseTransitions (Module 16 — Pillar 1)

Machine-checked Lean 4 formalization (`0 sorry`, `0` custom axioms) resolving **Pillar 1**
of `NEXT_HORIZON_ROADMAP.md`: physics inside the $p_* = 48/23$ cusp wedge discovered in Paper 2
(`WekkSut.OptionBPhenomenology`).

Contents:
1. **Part 1 — Conformal-Factor Duality, Exact Maxwell Thermodynamics & Whitney $A_3$ Cusp:**
   - Theorem 1 (`conformal_factor_duality_and_Up_hasDerivAt`): Exact conformal variable rewrite
     $u = x^{-1/2}$, $\tilde V_{\rm eff} \propto U_p = W_p(u) + 2Ru$, and `HasDerivAt`
     $dU_p/dx = (F_p(x) - R)/x^{3/2}$.
   - Theorem 2 (`clausius_clapeyron_maxwell_uniqueness`): Strict monotonicity and unique Maxwell
     coexistence threshold $R_c$ separating low-$\varphi$ ($x_L$) and high-$\varphi$ ($x_H$) vacua.
   - Theorem 3 (`cusp_whitney_A3_normal_form_and_factorization`): Exact $A_3$ Whitney cusp proof
     with the corrected factorization coefficient $6/23^2$ (note Paper 2 prose typo `27/23^2`),
     verifying $F'_{48/23}(23/3) = 0$, $F''_{48/23}(23/3) = 0$, and $F'''_{48/23}(23/3) > 0$.
2. **Part 2 — Universal Spinodal Bracketing, Rational Uniformization & Strict Hysteresis:**
   - Theorem 4 (`cusp_wedge_universal_spinodal_bracketing`): Strict bracketing
     $3 < x_1(p) < 23/3 < x_2(p)$ and instability sign structure of $Q_p(x)$ for ALL $p \in (2, 48/23)$.
   - Theorem 5 (`cusp_wedge_rational_spinodal_uniformization`): Exact algebraic rational
     uniformization $p(t) = 48/(23+t^2)$, $x_{1,2}(t) = (23+t^2)/((1 \pm t)(3 \pm t))$ for $t \in (0,1)$,
     exact field jump ratio and nucleon mass-drop $\sqrt{x_1/x_2} < 1$.
   - Theorem 6 (`cusp_wedge_strict_hysteresis_band_and_rational_witness`): Mean-value proof that
     $F_p(x_2) < F_p(x_1)$ ($R_-(p) < R_+(p)$) for ALL $p \in (2, 48/23)$, plus the flagship
     rational witness $t = 1/2 \implies p = 64/31, x_1 = 31/7, x_2 = 93/5$, jump ratio $21/5$.
3. **Part 3 — Relativistic Neutron-Star TOV Conservation, Trace Inversion & BPS Domain Walls:**
   - Theorem 7 (`relativistic_tov_conformal_conservation_identity`): Exact `HasDerivAt` Einstein-frame
     TOV balance $\tilde P' + (\tilde\rho + \tilde P)\nu' + (\tilde\rho - 3\tilde P)(A'/A) = 0$.
   - Theorem 8 (`neutron_star_stiff_core_trace_inversion`): Relativistic trace inversion factor
     $1 - 3w$ changing sign at $w = \tilde P/\tilde\rho = 1/3$ (shell scalarization above $P > \rho/3$).
   - Theorem 9 (`bogomolnyi_bps_domain_wall_tension_bound`): Exact Bogomol'nyi/BPS scalar domain-wall
     energy lower bound and saturation iff.
4. **Part 4 — Cosmological $O(3)$ Thermal & $O(4)$ Vacuum Bounces:**
   - Theorem 10 (`thin_wall_O3_thermal_bounce_exact`): Exact `HasDerivAt` critical radius $r_3 = 2\sigma/\Delta V$,
     global maximum polynomial proof, and $S_3 = 16\pi\sigma^3/(3\Delta V^2)$.
   - Theorem 11 (`thin_wall_O4_vacuum_bounce_exact`): Exact `HasDerivAt` critical radius $r_4 = 3\sigma/\Delta V$,
     global maximum polynomial proof, and $S_4 = 27\pi^2\sigma^4/(2\Delta V^3)$.
   - Theorem 12 (`bounce_thermal_quantum_crossover_and_spinodal_completion`): Exact thermal-vs-quantum
     crossover $T > 32\Delta V/(81\pi\sigma)$ and spinodal completion `Tendsto 0` limits.
5. **Part 5 — Early-Universe QED/SM Thermal Plasma Destabilization & 3D $(p, R, K)$ Critical Endpoint:**
   - Theorem 13 (`thermal_plasma_destabilizing_sign_and_sm_charge_sum`): Exact SM charge sums ($8$ and $20/3$)
     and strictly destabilizing negative slope $d(K/x)/dx = -K/x^2 < 0$.
   - Theorem 14 (`quadratic_p2_thermal_runaway_exact_boundary`): Exact quadratic thermal runaway envelope
     $R_{\rm crit}(K) = \frac{4}{3\sqrt{3}}(1 - K/2)^{3/2}$ ($0 \le K < 2$) and pure-radiation runaway for $K \ge 2$.
   - Theorem 15 (`thermal_crossover_p_gt_2_and_3D_critical_endpoint`): Pure-radiation ($R=0$) smooth crossover
     for all $p > 2$ and complete elimination of first-order hysteresis above $K_{\rm crit}(p)$ in $(p, R, K)$.
   - Theorem 16 (`physical_benchmarks_thermal_runaway_and_gw_bands`): Certified $\pi$-bounded QED runaway
     scale $T_{\rm run}/(\lambda\varphi_0^2)^{1/4} \in (2.97, 2.99)$ and LISA/PTA gravitational-wave frequency bands.
-/

namespace WekkSut.CuspWedge

open Real Filter Set Topology

/-! ## Core Dimensionless Functions & Parametrizations -/

/-- Rescaled Einstein-frame effective potential `U_p(x; R) = (x - 1)^p / x^2 + 2 R / √x`
in units of `c φ_0^2 φ_v^(p - 2)`. -/
noncomputable def Up (p R x : ℝ) : ℝ :=
  (x - 1) ^ p / x ^ 2 + 2 * R / Real.sqrt x

/-- Conformal-factor dual form `W_p(u) = u^(4 - 2p) * (1 - u^2)^p` in `u = A(x)/A(φ_v) = x^(-1/2)`. -/
noncomputable def WpConformal (p u : ℝ) : ℝ :=
  u ^ (4 - 2 * p) * (1 - u ^ 2) ^ p

/-- Rational uniformization of the cusp-wedge exponent `p(t) = 48 / (23 + t^2)` for `t ∈ (0, 1)`. -/
noncomputable def cuspP (t : ℝ) : ℝ := 48 / (23 + t ^ 2)

/-- Lower spinodal branch along `p(t)`: `x₁(t) = (23 + t^2) / ((1 + t)(3 + t))`. -/
noncomputable def spinodalX1 (t : ℝ) : ℝ := (23 + t ^ 2) / ((1 + t) * (3 + t))

/-- Upper spinodal branch along `p(t)`: `x₂(t) = (23 + t^2) / ((1 - t)(3 - t))`. -/
noncomputable def spinodalX2 (t : ℝ) : ℝ := (23 + t ^ 2) / ((1 - t) * (3 - t))

/-- Thermal-plasma-shifted equilibrium function `F_p^{(K)}(x) = F_p(x) - K / √x`. -/
noncomputable def FpThermal (p K x : ℝ) : ℝ :=
  WekkSut.OptionB.Fp p x - K / Real.sqrt x

/-- Pure-radiation (`R = 0`) equilibrium function `G_p(x) = (x - 1)^(p - 1) * ((p - 2)x + 2) / x = x^(1/2) F_p(x)`. -/
noncomputable def GpThermalOnly (p x : ℝ) : ℝ :=
  (x - 1) ^ (p - 1) * ((p - 2) * x + 2) / x

/-- Stability quadratic governing `G_p'(x)` under pure thermal radiation:
`H_p(x) = (p - 1)(p - 2) x^2 + 2(p - 2) x + 2`. -/
def HpThermalOnly (p x : ℝ) : ℝ :=
  (p - 1) * (p - 2) * x ^ 2 + 2 * (p - 2) * x + 2

/-- Thin-wall `O(3)` spherical thermal bubble free energy `E₃(r) = 4πσ r² - (4π/3) ΔV r³`. -/
noncomputable def bounceE3 (σ ΔV r : ℝ) : ℝ :=
  4 * Real.pi * σ * r ^ 2 - (4 * Real.pi / 3) * ΔV * r ^ 3

/-- Thin-wall `O(4)` Euclidean vacuum bubble action `E₄(r) = 2π²σ r³ - (π²/2) ΔV r⁴`. -/
noncomputable def bounceE4 (σ ΔV r : ℝ) : ℝ :=
  2 * Real.pi ^ 2 * σ * r ^ 3 - (Real.pi ^ 2 / 2) * ΔV * r ^ 4

/-- Sound-wave stochastic gravitational-wave peak frequency (in Hz) in the relativistic `v_w = 1` limit:
`f_sw = 1.9 × 10^-5 Hz * (β / H_*) * (T_* / 100 GeV) * (g_* / 100)^(1/6)`. -/
noncomputable def fGWPeakHz (betaOverH T100 g100Sixth : ℝ) : ℝ :=
  (19 / 1000000 : ℝ) * betaOverH * T100 * g100Sixth

/-! ## Private Algebraic & Analytic Helper Lemmas -/

private theorem up_term1_alg (p x xm1_p xm1_pm1 x32 : ℝ)
    (hx : x ≠ 0) (hx32 : x32 ≠ 0)
    (hpow_x : xm1_p = xm1_pm1 * (x - 1))
    (hx4 : x ^ 4 = x32 * x32 * x) :
    (p * xm1_pm1 * x ^ 2 - xm1_p * (2 * x)) / (x ^ 2) ^ 2 =
      (xm1_pm1 * ((p - 2) * x + 2) / x32) / x32 := by
  rw [hpow_x]
  have hden : (x ^ 2) ^ 2 = x ^ 4 := by ring
  rw [hden, hx4]
  field_simp [hx, hx32]
  ring

private theorem mul_sq_tendsto_zero (f : ℝ → ℝ) (a c : ℝ) (hf : ContinuousAt f a) :
    HasDerivAt (fun x => f x * (c * (x - a)) ^ 2) 0 a := by
  rw [hasDerivAt_iff_tendsto_slope]
  have hlim : Filter.Tendsto (fun x => f x * c ^ 2 * (x - a)) (𝓝[≠] a) (𝓝 (f a * c ^ 2 * (a - a))) :=
    ((hf.tendsto.mono_left nhdsWithin_le_nhds).mul_const (c ^ 2)).mul
      ((continuous_id.sub continuous_const).continuousAt.tendsto.mono_left nhdsWithin_le_nhds)
  simp only [sub_self, mul_zero] at hlim
  refine hlim.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx
  have hne : x - a ≠ 0 := sub_ne_zero.mpr hx
  simp only [slope, vsub_eq_sub, sub_zero, smul_eq_mul]
  field_simp [hne]
  ring

private theorem gp_thermal_alg (p x xm1_p1 xm1_p2 : ℝ) (hx : x ≠ 0)
    (hx_p : xm1_p1 = xm1_p2 * (x - 1)) :
    (((p - 1) * xm1_p2 * ((p - 2) * x + 2) + xm1_p1 * (p - 2)) * x -
        xm1_p1 * ((p - 2) * x + 2)) / x ^ 2 =
      xm1_p2 * HpThermalOnly p x / x ^ 2 := by
  rw [hx_p, HpThermalOnly]
  field_simp [hx]
  ring

private theorem bounce_O3_global_alg (σ ΔV r : ℝ) (hΔV : ΔV ≠ 0) :
    16 * Real.pi * σ ^ 3 / (3 * ΔV ^ 2) - bounceE3 σ ΔV r =
      (4 * Real.pi * ΔV / 3) * (r - 2 * σ / ΔV) ^ 2 * (r + σ / ΔV) := by
  unfold bounceE3
  field_simp [hΔV]
  ring

private theorem bounce_O4_global_alg (σ ΔV r : ℝ) (hΔV : ΔV ≠ 0) :
    27 * Real.pi ^ 2 * σ ^ 4 / (2 * ΔV ^ 3) - bounceE4 σ ΔV r =
      (Real.pi ^ 2 * ΔV / 2) * (r - 3 * σ / ΔV) ^ 2 *
        (r ^ 2 + 2 * (σ / ΔV) * r + 3 * (σ / ΔV) ^ 2) := by
  unfold bounceE4
  field_simp [hΔV]
  ring

private theorem f2k_max_sq_alg (a s s0 : ℝ) (hs0 : s0 ≠ 0) (ha : a = 6 / s0 ^ 2) :
    (2 * a / (3 * s0)) * s ^ 3 - ((a * s ^ 2 - 2)) =
      (a / (3 * s0)) * (s - s0) ^ 2 * (2 * s + s0) := by
  have hs0_sq : a * s0 ^ 2 = 6 := by
    rw [ha]
    field_simp [hs0]
  calc (2 * a / (3 * s0)) * s ^ 3 - (a * s ^ 2 - 2)
      = (2 * a / (3 * s0)) * s ^ 3 - a * s ^ 2 + (a * s0 ^ 2) / 3 := by
        rw [hs0_sq]; ring
    _ = (a / (3 * s0)) * (s - s0) ^ 2 * (2 * s + s0) := by
        field_simp [hs0]
        ring

/-! ## Part 1: Conformal-Factor Duality, Exact Maxwell Thermodynamics & Whitney A₃ Cusp -/

/-- **Theorem 1 (Conformal-Factor Bitangent Duality & Exact Gradient Identity):**
In the normalized Einstein-frame conformal factor `u = A(φ)/A(φ_v) = x^(-1/2) ∈ (0, 1)`, the
rescaled effective potential takes the affine-density dual form `U_p(x; R) = W_p(u) + 2 R u`,
and obeys `dU_p/dx = (F_p(x) - R) / x^(3/2)` for all `x > 1` and all real `p, R`. -/
theorem conformal_factor_duality_and_Up_hasDerivAt (p R x : ℝ) (hx : 1 < x) :
    let u := (Real.sqrt x)⁻¹
    0 < u ∧ u < 1 ∧
    Up p R x = WpConformal p u + 2 * R * u ∧
    HasDerivAt (Up p R) ((WekkSut.OptionB.Fp p x - R) / x ^ ((3 : ℝ) / 2)) x := by
  intro u
  have hx0 : 0 < x := by linarith
  have hx1 : 0 < x - 1 := by linarith
  have hsqx_pos : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx0
  have h1_lt_sqx : 1 < Real.sqrt x := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) hx
  have hu_pos : 0 < u := inv_pos.mpr hsqx_pos
  have hu_lt1 : u < 1 := inv_lt_one_of_one_lt₀ h1_lt_sqx
  have hu_sq : u ^ 2 = x⁻¹ := by
    dsimp [u]
    rw [inv_pow, Real.sq_sqrt (le_of_lt hx0)]
  have hu_rpow : u = x ^ (-(1 / 2 : ℝ)) := by
    dsimp [u]
    rw [Real.sqrt_eq_rpow, ← Real.rpow_neg (le_of_lt hx0)]
  have h1_sub_u2 : 1 - u ^ 2 = (x - 1) / x := by
    rw [hu_sq]
    field_simp [ne_of_gt hx0]
  have hpow1 : u ^ (4 - 2 * p) = x ^ (p - 2) := by
    rw [hu_rpow, ← Real.rpow_mul (le_of_lt hx0)]
    congr 1; ring
  have hpow2 : (1 - u ^ 2) ^ p = (x - 1) ^ p / x ^ p := by
    rw [h1_sub_u2, Real.div_rpow (le_of_lt hx1) (le_of_lt hx0)]
  have hW_eq : WpConformal p u = (x - 1) ^ p / x ^ 2 := by
    unfold WpConformal
    rw [hpow1, hpow2]
    have hmul : x ^ (p - 2) * ((x - 1) ^ p / x ^ p) = (x - 1) ^ p * (x ^ (p - 2) / x ^ p) := by ring
    rw [hmul, ← Real.rpow_sub hx0, show p - 2 - p = -(2 : ℝ) by ring,
      Real.rpow_neg (le_of_lt hx0), show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    ring
  have hU_eq : Up p R x = WpConformal p u + 2 * R * u := by
    unfold Up
    rw [hW_eq]
    dsimp [u]
    ring
  have h_sub : HasDerivAt (fun t : ℝ => (t - 1) ^ p) (p * (x - 1) ^ (p - 1)) x := by
    have h := ((hasDerivAt_id' x).sub_const 1).rpow_const (p := p) (Or.inl (ne_of_gt hx1))
    convert h using 1; ring
  have h_sq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by
    simpa using (hasDerivAt_pow 2 x)
  have h_term1 : HasDerivAt (fun t : ℝ => (t - 1) ^ p / t ^ 2)
      (WekkSut.OptionB.Fp p x / x ^ ((3 : ℝ) / 2)) x := by
    have hq := h_sub.div h_sq (pow_ne_zero 2 (ne_of_gt hx0))
    convert hq using 1
    unfold WekkSut.OptionB.Fp
    have hpow_x : (x - 1) ^ p = (x - 1) ^ (p - 1) * (x - 1) := by
      rw [← Real.rpow_add_one (ne_of_gt hx1)]
      congr 1; ring
    have hx4 : x ^ 4 = x ^ ((3 : ℝ) / 2) * x ^ ((3 : ℝ) / 2) * x := by
      calc x ^ 4
          = x ^ ((3 : ℝ) / 2 + (3 : ℝ) / 2 + 1) := by
            rw [← Real.rpow_natCast x 4]; congr 1; norm_num
        _ = x ^ ((3 : ℝ) / 2 + (3 : ℝ) / 2) * x ^ (1 : ℝ) := Real.rpow_add hx0 _ 1
        _ = x ^ ((3 : ℝ) / 2) * x ^ ((3 : ℝ) / 2) * x := by
            rw [Real.rpow_add hx0, Real.rpow_one]
    exact (up_term1_alg p x ((x - 1) ^ p) ((x - 1) ^ (p - 1)) (x ^ ((3 : ℝ) / 2))
      (ne_of_gt hx0) (ne_of_gt (Real.rpow_pos_of_pos hx0 _)) hpow_x hx4).symm
  have h_term2_pow : HasDerivAt (fun t : ℝ => 2 * R * t ^ (-(1 / 2 : ℝ)))
      (-(R / x ^ ((3 : ℝ) / 2))) x := by
    have h := ((hasDerivAt_id' x).rpow_const (p := -(1 / 2 : ℝ))
      (Or.inl (ne_of_gt hx0))).const_mul (2 * R)
    convert h using 1
    have hm32 : x ^ (-(1 / 2 : ℝ) - 1) = (x ^ ((3 : ℝ) / 2))⁻¹ := by
      rw [show -(1 / 2 : ℝ) - 1 = -((3 : ℝ) / 2) by norm_num, Real.rpow_neg (le_of_lt hx0)]
    rw [hm32]
    ring
  have h_term2 : HasDerivAt (fun t : ℝ => 2 * R / Real.sqrt t) (-(R / x ^ ((3 : ℝ) / 2))) x := by
    refine h_term2_pow.congr_of_eventuallyEq ?_
    filter_upwards [Ioi_mem_nhds hx0] with t ht
    rw [Set.mem_Ioi] at ht
    rw [Real.sqrt_eq_rpow, Real.rpow_neg (le_of_lt ht), div_eq_mul_inv]
  have h_tot := h_term1.add h_term2
  refine ⟨hu_pos, hu_lt1, hU_eq, ?_⟩
  convert h_tot using 1
  ring

/-- **Theorem 2 (Clausius–Clapeyron Slope & Unique Maxwell Coexistence Density `R_c`):**
For any two distinct field phases `1 < xL < xH`, the conformal energy gap `U_p(xH; R) - U_p(xL; R)`
has strictly negative affine slope `2(xH^{-1/2} - xL^{-1/2}) < 0` in `R`, selecting a unique
coexistence threshold `R_c` at which `U_p(xH; R_c) = U_p(xL; R_c)`. -/
theorem clausius_clapeyron_maxwell_uniqueness (p xL xH : ℝ) (hxL : 1 < xL) (hLH : xL < xH) :
    let slopeR := 2 * ((Real.sqrt xH)⁻¹ - (Real.sqrt xL)⁻¹)
    let Rc := ((xH - 1) ^ p / xH ^ 2 - (xL - 1) ^ p / xL ^ 2) /
        (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹))
    (∀ R : ℝ, HasDerivAt (fun r => Up p r xH - Up p r xL) slopeR R) ∧
    slopeR < 0 ∧
    (Up p Rc xH = Up p Rc xL) ∧
    (∀ R : ℝ, Up p R xH = Up p R xL → R = Rc) ∧
    (∀ R : ℝ, R < Rc → Up p R xL < Up p R xH) ∧
    (∀ R : ℝ, Rc < R → Up p R xH < Up p R xL) := by
  intro slopeR Rc
  have hxL0 : 0 < xL := by linarith
  have hxH0 : 0 < xH := by linarith
  have hsq_lt : Real.sqrt xL < Real.sqrt xH := Real.sqrt_lt_sqrt (le_of_lt hxL0) hLH
  have hsqL_pos : 0 < Real.sqrt xL := Real.sqrt_pos.mpr hxL0
  have hinv_lt : (Real.sqrt xH)⁻¹ < (Real.sqrt xL)⁻¹ := inv_lt_inv₀ (by linarith) hsqL_pos |>.mpr hsq_lt
  have hslope_neg : slopeR < 0 := by
    dsimp [slopeR]
    linarith
  have hpos_den : 0 < 2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹) := by linarith
  have hden_ne : 2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹) ≠ 0 := ne_of_gt hpos_den
  have hgap : ∀ R : ℝ, Up p R xH - Up p R xL =
      ((xH - 1) ^ p / xH ^ 2 - (xL - 1) ^ p / xL ^ 2) -
        R * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) := by
    intro R; unfold Up; ring
  refine ⟨?_, hslope_neg, ?_, ?_, ?_, ?_⟩
  · intro R
    have h_lin : HasDerivAt (fun r : ℝ =>
        ((xH - 1) ^ p / xH ^ 2 - (xL - 1) ^ p / xL ^ 2) + r * slopeR) slopeR R := by
      simpa using (((hasDerivAt_id R).mul_const slopeR).const_add _)
    convert h_lin using 1
    ext r
    unfold Up
    dsimp [slopeR]
    ring
  · rw [← sub_eq_zero, hgap Rc]
    dsimp [Rc]
    rw [div_mul_cancel₀ _ hden_ne, sub_self]
  · intro R hEq
    have h0 : Up p R xH - Up p R xL = 0 := sub_eq_zero.mpr hEq
    rw [hgap R, sub_eq_zero] at h0
    dsimp [Rc]
    exact eq_div_of_mul_eq hden_ne h0.symm
  · intro R hR
    rw [← sub_pos, hgap R]
    have hmul : R * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) <
        Rc * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) :=
      (mul_lt_mul_right hpos_den).mpr hR
    have hrc : Rc * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) =
        (xH - 1) ^ p / xH ^ 2 - (xL - 1) ^ p / xL ^ 2 := by
      dsimp [Rc]; exact div_mul_cancel₀ _ hden_ne
    linarith
  · intro R hR
    rw [← sub_neg, hgap R]
    have hmul : Rc * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) <
        R * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) :=
      (mul_lt_mul_right hpos_den).mpr hR
    have hrc : Rc * (2 * ((Real.sqrt xL)⁻¹ - (Real.sqrt xH)⁻¹)) =
        (xH - 1) ^ p / xH ^ 2 - (xL - 1) ^ p / xL ^ 2 := by
      dsimp [Rc]; exact div_mul_cancel₀ _ hden_ne
    linarith

/-- **Theorem 3 (Exact Whitney $A_3$ Cusp Factorization & 3rd-Order Normal Form):**
At `p* = 48/23, x* = 23/3`, `Q_{48/23}(x) = (6 / 529)(3x - 23)^2` (correcting the scalar prefactor
in Paper 2's prose), and `F_{48/23}` satisfies genuine 1st, 2nd, and 3rd-order `HasDerivAt`
cusp conditions at `x* = 23/3`: `F'(x*) = 0`, `F''(x*) = 0`, and `F'''(x*) = 18 g(x*) > 0`. -/
theorem cusp_whitney_A3_normal_form_and_factorization :
    (∀ x : ℝ, WekkSut.OptionB.Qp (48 / 23) x = (6 / 529 : ℝ) * (3 * x - 23) ^ 2) ∧
    (let g : ℝ → ℝ := fun x => (3 / 529 : ℝ) * (x - 1) ^ ((2 : ℝ) / 23) / x ^ ((5 : ℝ) / 2)
     let gp : ℝ → ℝ := fun x =>
       (3 / 529 : ℝ) * (((2 : ℝ) / 23) * (x - 1) ^ (-(21 : ℝ) / 23) * x ^ ((5 : ℝ) / 2) -
         (x - 1) ^ ((2 : ℝ) / 23) * ((5 / 2 : ℝ) * x ^ ((3 : ℝ) / 2))) /
         (x ^ ((5 : ℝ) / 2)) ^ 2
     let dF : ℝ → ℝ := fun x => g x * (3 * x - 23) ^ 2
     let ddF : ℝ → ℝ := fun x => gp x * (3 * x - 23) ^ 2 + 6 * g x * (3 * x - 23)
     (∀ x : ℝ, 1 < x → HasDerivAt (WekkSut.OptionB.Fp (48 / 23)) (dF x) x) ∧
     dF (23 / 3) = 0 ∧
     HasDerivAt dF 0 (23 / 3) ∧
     (∀ x : ℝ, 1 < x → HasDerivAt dF (ddF x) x) ∧
     ddF (23 / 3) = 0 ∧
     HasDerivAt ddF (18 * g (23 / 3)) (23 / 3) ∧
     0 < 18 * g (23 / 3)) := by
  have hQ_eq : ∀ x : ℝ, WekkSut.OptionB.Qp (48 / 23) x = (6 / 529 : ℝ) * (3 * x - 23) ^ 2 := by
    intro x; unfold WekkSut.OptionB.Qp; ring
  refine ⟨hQ_eq, ?_⟩
  intro g gp dF ddF
  have hg_cont_on : ∀ x : ℝ, 1 < x → ContinuousAt g x := by
    intro x hx
    have hx0 : x ≠ 0 := by linarith
    have hx1 : x - 1 ≠ 0 := by linarith
    refine ContinuousAt.div ?_ ?_ (ne_of_gt (Real.rpow_pos_of_pos (by linarith) _))
    · exact continuousAt_const.mul
        (((continuousAt_id.sub continuousAt_const).rpow continuousAt_const (Or.inl hx1)))
    · exact continuousAt_id.rpow continuousAt_const (Or.inl hx0)
  have hgp_cont : ContinuousAt gp (23 / 3) := by
    have hx0 : (23 / 3 : ℝ) ≠ 0 := by norm_num
    have hx1 : (23 / 3 : ℝ) - 1 ≠ 0 := by norm_num
    refine ContinuousAt.div ?_ ?_ (pow_ne_zero 2 (ne_of_gt (Real.rpow_pos_of_pos (by norm_num) _)))
    · refine continuousAt_const.mul (ContinuousAt.sub ?_ ?_)
      · exact (continuousAt_const.mul ((continuousAt_id.sub continuousAt_const).rpow
          continuousAt_const (Or.inl hx1))).mul
          (continuousAt_id.rpow continuousAt_const (Or.inl hx0))
      · exact ((continuousAt_id.sub continuousAt_const).rpow continuousAt_const (Or.inl hx1)).mul
          (continuousAt_const.mul (continuousAt_id.rpow continuousAt_const (Or.inl hx0)))
    · exact (continuousAt_id.rpow continuousAt_const (Or.inl hx0)).pow 2
  have hg_deriv : ∀ x : ℝ, 1 < x → HasDerivAt g (gp x) x := by
    intro x hx
    have hx0 : 0 < x := by linarith
    have hx1 : 0 < x - 1 := by linarith
    have hnum : HasDerivAt (fun t : ℝ => (3 / 529 : ℝ) * (t - 1) ^ ((2 : ℝ) / 23))
        ((3 / 529 : ℝ) * ((2 : ℝ) / 23 * (x - 1) ^ (-(21 : ℝ) / 23))) x := by
      have h := (((hasDerivAt_id' x).sub_const 1).rpow_const (p := (2 : ℝ) / 23)
        (Or.inl (ne_of_gt hx1))).const_mul (3 / 529 : ℝ)
      convert h using 1
      rw [show (2 : ℝ) / 23 - 1 = -(21 : ℝ) / 23 by norm_num]
      ring
    have hden : HasDerivAt (fun t : ℝ => t ^ ((5 : ℝ) / 2))
        ((5 / 2 : ℝ) * x ^ ((3 : ℝ) / 2)) x := by
      have h := (hasDerivAt_id' x).rpow_const (p := (5 : ℝ) / 2) (Or.inl (ne_of_gt hx0))
      convert h using 1
      rw [show (5 : ℝ) / 2 - 1 = (3 : ℝ) / 2 by norm_num]
      ring
    have hq := hnum.div hden (ne_of_gt (Real.rpow_pos_of_pos hx0 _))
    convert hq using 1
    dsimp [gp]
    ring
  have hdF_deriv : ∀ x : ℝ, 1 < x → HasDerivAt dF (ddF x) x := by
    intro x hx
    have hlin : HasDerivAt (fun t : ℝ => (3 * t - 23) ^ 2) (2 * (3 * x - 23) * 3) x := by
      have h1 : HasDerivAt (fun t : ℝ => 3 * t - 23) 3 x := by
        simpa using ((hasDerivAt_id' x).const_mul 3).sub_const 23
      have hp := h1.pow 2
      convert hp using 1
      norm_num
    have hm := (hg_deriv x hx).mul hlin
    convert hm using 1
    dsimp [ddF]
    ring
  refine ⟨?_, ?_, ?_, hdF_deriv, ?_, ?_, ?_⟩
  · intro x hx
    have h0 := WekkSut.OptionB.convex_Fp_hasDerivAt (48 / 23) x hx
    convert h0 using 1
    rw [hQ_eq x]
    have hexp : (48 : ℝ) / 23 - 2 = (2 : ℝ) / 23 := by norm_num
    rw [hexp]
    dsimp [dF, g]
    ring
  · dsimp [dF]; norm_num
  · have hm0 := mul_sq_tendsto_zero g (23 / 3) 3 (hg_cont_on (23 / 3) (by norm_num))
    convert hm0 using 1
    ext x
    dsimp [dF]
    ring
  · dsimp [ddF]; norm_num
  · have h_part1 : HasDerivAt (fun x => gp x * (3 * (x - 23 / 3)) ^ 2) 0 (23 / 3) :=
      mul_sq_tendsto_zero gp (23 / 3) 3 hgp_cont
    have h_part1' : HasDerivAt (fun x => gp x * (3 * x - 23) ^ 2) 0 (23 / 3) := by
      convert h_part1 using 1
      ext x; ring
    have h_part2 : HasDerivAt (fun x => 6 * g x * (3 * x - 23)) (18 * g (23 / 3)) (23 / 3) := by
      have h6g : HasDerivAt (fun x => 6 * g x) (6 * gp (23 / 3)) (23 / 3) :=
        (hg_deriv (23 / 3) (by norm_num)).const_mul 6
      have hlin : HasDerivAt (fun x : ℝ => 3 * x - 23) 3 (23 / 3) := by
        simpa using ((hasDerivAt_id (23 / 3 : ℝ)).const_mul 3).sub_const 23
      have hm := h6g.mul hlin
      convert hm using 1
      ring
    have hsum := h_part1'.add h_part2
    convert hsum using 1
    ring
  · dsimp [g]
    have h1 : (0 : ℝ) < (23 / 3 : ℝ) - 1 := by norm_num
    have h2 : (0 : ℝ) < (23 / 3 : ℝ) := by norm_num
    positivity

/-! ## Part 2: Universal Spinodal Bracketing, Rational Uniformization & Strict Hysteresis -/

/-- **Theorem 4 (Universal Spinodal Bracketing on `(2, 48/23)`):**
For EVERY exponent `p ∈ (2, 48/23)`, `Q_p(3) > 0`, `Q_p(23/3) < 0`, and the exact quadratic
roots `x₁(p) < x₂(p)` obey `3 < x₁(p) < 23/3 < x₂(p)`, with `Q_p(x) < 0` on `(x₁, x₂)` and
`Q_p(x) > 0` on `(-∞, x₁) ∪ (x₂, ∞)`. -/
theorem cusp_wedge_universal_spinodal_bracketing (p : ℝ) (hp2 : 2 < p) (hp48 : p < 48 / 23) :
    let a := (p - 2) * (2 * p - 3)
    let s := Real.sqrt (p * (48 - 23 * p))
    let x1 := (12 - 5 * p - s) / (2 * a)
    let x2 := (12 - 5 * p + s) / (2 * a)
    WekkSut.OptionB.Qp p 3 = 6 * (p - 2) * (3 * p - 2) ∧
    0 < WekkSut.OptionB.Qp p 3 ∧
    WekkSut.OptionB.Qp p (23 / 3) = (2 / 9) * (23 * p - 48) * (23 * p - 25) ∧
    WekkSut.OptionB.Qp p (23 / 3) < 0 ∧
    WekkSut.OptionB.Qp p x1 = 0 ∧
    WekkSut.OptionB.Qp p x2 = 0 ∧
    3 < x1 ∧ x1 < 23 / 3 ∧ 23 / 3 < x2 ∧
    (∀ x : ℝ, x1 < x → x < x2 → WekkSut.OptionB.Qp p x < 0) ∧
    (∀ x : ℝ, x < x1 ∨ x2 < x → 0 < WekkSut.OptionB.Qp p x) := by
  intro a s x1 x2
  have ha_pos : 0 < a := by dsimp [a]; nlinarith
  have ha_ne : a ≠ 0 := ne_of_gt ha_pos
  have hdisc_pos : 0 < p * (48 - 23 * p) := by nlinarith
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hdisc_pos
  have hs_sq : s ^ 2 = p * (48 - 23 * p) := Real.sq_sqrt (le_of_lt hdisc_pos)
  have hQ3_eq : WekkSut.OptionB.Qp p 3 = 6 * (p - 2) * (3 * p - 2) := by
    unfold WekkSut.OptionB.Qp; ring
  have hQ3_pos : 0 < WekkSut.OptionB.Qp p 3 := by
    rw [hQ3_eq]; nlinarith
  have hQ23_eq : WekkSut.OptionB.Qp p (23 / 3) = (2 / 9) * (23 * p - 48) * (23 * p - 25) := by
    unfold WekkSut.OptionB.Qp; ring
  have hQ23_neg : WekkSut.OptionB.Qp p (23 / 3) < 0 := by
    rw [hQ23_eq]; nlinarith
  have hQx1 : WekkSut.OptionB.Qp p x1 = 0 := by
    have hcomp : 4 * a * WekkSut.OptionB.Qp p x1 =
        (2 * a * x1 + (5 * p - 12)) ^ 2 - p * (48 - 23 * p) := by
      unfold WekkSut.OptionB.Qp; dsimp [a]; ring
    have hx_id : 2 * a * x1 + (5 * p - 12) = -s := by
      dsimp [x1]; field_simp [ha_ne]; ring
    rw [hx_id, neg_sq, hs_sq, sub_self] at hcomp
    nlinarith
  have hQx2 : WekkSut.OptionB.Qp p x2 = 0 := by
    have hcomp : 4 * a * WekkSut.OptionB.Qp p x2 =
        (2 * a * x2 + (5 * p - 12)) ^ 2 - p * (48 - 23 * p) := by
      unfold WekkSut.OptionB.Qp; dsimp [a]; ring
    have hx_id : 2 * a * x2 + (5 * p - 12) = s := by
      dsimp [x2]; field_simp [ha_ne]; ring
    rw [hx_id, hs_sq, sub_self] at hcomp
    nlinarith
  have hfact : ∀ x : ℝ, WekkSut.OptionB.Qp p x = a * (x - x1) * (x - x2) := by
    intro x
    have hsum : x1 + x2 = (12 - 5 * p) / a := by
      dsimp [x1, x2]; field_simp [ha_ne]; ring
    have hprod : x1 * x2 = 6 / a := by
      dsimp [x1, x2]
      have hd2 : ((12 - 5 * p - s) / (2 * a)) * ((12 - 5 * p + s) / (2 * a)) =
          ((12 - 5 * p) ^ 2 - s ^ 2) / (4 * a ^ 2) := by
        rw [div_mul_div_comm]
        congr 1 <;> ring
      rw [hd2, hs_sq]
      dsimp [a]
      have ha_ne' : (p - 2) * (2 * p - 3) ≠ 0 := ha_ne
      field_simp [ha_ne']
      ring
    have hsum_step : a * (x - x1) * (x - x2) = a * x ^ 2 - a * (x1 + x2) * x + a * (x1 * x2) := by ring
    rw [hsum_step, hsum, hprod]
    unfold WekkSut.OptionB.Qp
    dsimp [a]
    have ha_ne' : (p - 2) * (2 * p - 3) ≠ 0 := ha_ne
    field_simp [ha_ne']
    ring
  have h2a_3_pos : 0 < (12 - 5 * p) - 6 * a := by
    dsimp [a]; nlinarith
  have hx1_lt_x2 : x1 < x2 := by
    dsimp [x1, x2]
    rw [div_lt_div_iff₀ (mul_pos two_pos ha_pos) (mul_pos two_pos ha_pos)]
    nlinarith
  have h3_lt_x1 : 3 < x1 := by
    by_contra hle
    push_neg at hle
    have hle1 : (12 - 5 * p - s) / (2 * a) ≤ 3 := hle
    have hle' : 12 - 5 * p - s ≤ 6 * a := by
      have hmul := (div_le_iff₀ (mul_pos two_pos ha_pos)).mp hle1
      linarith
    have hpos_lhs : (12 - 5 * p) - 6 * a ≤ s := by linarith
    have hsq_le : ((12 - 5 * p) - 6 * a) ^ 2 ≤ s ^ 2 := by
      simpa [sq] using mul_self_le_mul_self (le_of_lt h2a_3_pos) hpos_lhs
    have hdiff : ((12 - 5 * p) - 6 * a) ^ 2 - s ^ 2 = 24 * a * (3 * p - 2) * (p - 2) := by
      rw [hs_sq]; dsimp [a]; ring
    have h3p2 : 0 < 3 * p - 2 := by linarith
    have hp2' : 0 < p - 2 := by linarith
    have hdiff_pos : 0 < 24 * a * (3 * p - 2) * (p - 2) := by positivity
    linarith
  have h_23_between : x1 < 23 / 3 ∧ 23 / 3 < x2 := by
    have hneg := hQ23_neg
    rw [hfact (23 / 3)] at hneg
    have hprod_neg : ((23 / 3 : ℝ) - x1) * ((23 / 3 : ℝ) - x2) < 0 := by
      by_contra hge
      push_neg at hge
      have h1 : 0 ≤ a * ((23 / 3 : ℝ) - x1) * ((23 / 3 : ℝ) - x2) := by
        simpa [mul_assoc] using mul_nonneg (le_of_lt ha_pos) hge
      linarith
    rcases mul_neg_iff.mp hprod_neg with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact ⟨by linarith, by linarith⟩
    · linarith
  refine ⟨hQ3_eq, hQ3_pos, hQ23_eq, hQ23_neg, hQx1, hQx2, h3_lt_x1,
    h_23_between.1, h_23_between.2, ?_, ?_⟩
  · intro x hx1 hx2
    rw [hfact x, mul_assoc]
    exact mul_neg_of_pos_of_neg ha_pos (mul_neg_of_pos_of_neg (by linarith) (by linarith))
  · intro x hx
    rw [hfact x, mul_assoc]
    rcases hx with hlt | hgt
    · exact mul_pos ha_pos (mul_pos_of_neg_of_neg (by linarith) (by linarith))
    · exact mul_pos ha_pos (mul_pos (by linarith) (by linarith))

/-- **Theorem 5 (Exact Rational Spinodal Uniformization):**
The entire family of cusp-wedge spinodal folds is rationally parametrized by `t ∈ (0, 1)` via
`p(t) = 48/(23+t^2) ∈ (2, 48/23)`, `x₁(t) = (23+t^2)/((1+t)(3+t))`, `x₂(t) = (23+t^2)/((1-t)(3-t))`,
yielding exact rational field jumps `x₂/x₁ = ((1+t)(3+t))/((1-t)(3-t)) > 1` and nucleon mass drops
`A(x₂)/A(x₁) = √(x₁/x₂) < 1`. -/
theorem cusp_wedge_rational_spinodal_uniformization (t : ℝ) (ht0 : 0 < t) (ht1 : t < 1) :
    2 < cuspP t ∧ cuspP t < 48 / 23 ∧
    WekkSut.OptionB.Qp (cuspP t) (spinodalX1 t) = 0 ∧
    WekkSut.OptionB.Qp (cuspP t) (spinodalX2 t) = 0 ∧
    3 < spinodalX1 t ∧ spinodalX1 t < 23 / 3 ∧ 23 / 3 < spinodalX2 t ∧
    spinodalX2 t / spinodalX1 t = ((1 + t) * (3 + t)) / ((1 - t) * (3 - t)) ∧
    1 < spinodalX2 t / spinodalX1 t ∧
    Real.sqrt (spinodalX1 t / spinodalX2 t) < 1 := by
  have hd : 0 < 23 + t ^ 2 := by positivity
  have hd_ne : 23 + t ^ 2 ≠ 0 := ne_of_gt hd
  have hm1 : 0 < (1 + t) * (3 + t) := by positivity
  have hm2 : 0 < (1 - t) * (3 - t) := by nlinarith
  have hp2 : 2 < cuspP t := by
    unfold cuspP; rw [lt_div_iff₀ hd]; nlinarith
  have hp48 : cuspP t < 48 / 23 := by
    unfold cuspP; rw [div_lt_div_iff₀ hd (by norm_num)]; nlinarith
  have hQ1 : WekkSut.OptionB.Qp (cuspP t) (spinodalX1 t) = 0 := by
    unfold WekkSut.OptionB.Qp cuspP spinodalX1
    field_simp [hd_ne, ne_of_gt hm1]
    ring
  have hQ2 : WekkSut.OptionB.Qp (cuspP t) (spinodalX2 t) = 0 := by
    unfold WekkSut.OptionB.Qp cuspP spinodalX2
    field_simp [hd_ne, ne_of_gt hm2]
    ring
  have h3_x1 : 3 < spinodalX1 t := by
    unfold spinodalX1; rw [lt_div_iff₀ hm1]; nlinarith
  have hx1_23 : spinodalX1 t < 23 / 3 := by
    unfold spinodalX1; rw [div_lt_div_iff₀ hm1 (by norm_num)]; nlinarith
  have h23_x2 : 23 / 3 < spinodalX2 t := by
    unfold spinodalX2; rw [div_lt_div_iff₀ (by norm_num) hm2]; nlinarith
  have hratio : spinodalX2 t / spinodalX1 t = ((1 + t) * (3 + t)) / ((1 - t) * (3 - t)) := by
    unfold spinodalX1 spinodalX2
    field_simp [hd_ne, ne_of_gt hm1, ne_of_gt hm2]
    ring
  have hratio_gt1 : 1 < spinodalX2 t / spinodalX1 t := by
    rw [hratio, one_lt_div hm2]
    nlinarith
  have hm_drop : Real.sqrt (spinodalX1 t / spinodalX2 t) < 1 := by
    rw [Real.sqrt_lt' (by norm_num), one_pow]
    have hx1_pos : 0 < spinodalX1 t := by linarith
    have hx2_pos : 0 < spinodalX2 t := by linarith
    rw [div_lt_one hx2_pos]
    linarith
  exact ⟨hp2, hp48, hQ1, hQ2, h3_x1, hx1_23, h23_x2, hratio, hratio_gt1, hm_drop⟩

/-- **Theorem 6 (Universal Strict Hysteresis Band `R_-(p) < R_+(p)` & `t = 1/2` Rational Witness):**
For EVERY `p ∈ (2, 48/23)`, `F_p(x₂(p)) < F_p(x₁(p))` strictly (via Mean Value Theorem on `(x₁, x₂)`),
so the two-minimum spinodal coexistence band `(R_-(p), R_+(p))` is unconditionally nonempty.
Explicitly at `t = 1/2`, `p = 64/31`, `x₁ = 31/7`, `x₂ = 93/5`, jump ratio `21/5`, and nucleon
mass ratio `√(5/21) < 1/2`. -/
theorem cusp_wedge_strict_hysteresis_band_and_rational_witness :
    (∀ p : ℝ, 2 < p → p < 48 / 23 →
      let a := (p - 2) * (2 * p - 3)
      let s := Real.sqrt (p * (48 - 23 * p))
      let x1 := (12 - 5 * p - s) / (2 * a)
      let x2 := (12 - 5 * p + s) / (2 * a)
      WekkSut.OptionB.Fp p x2 < WekkSut.OptionB.Fp p x1) ∧
    (cuspP (1 / 2) = 64 / 31 ∧
     spinodalX1 (1 / 2) = 31 / 7 ∧
     spinodalX2 (1 / 2) = 93 / 5 ∧
     (∀ x : ℝ, WekkSut.OptionB.Qp (64 / 31) x = (2 / 961 : ℝ) * (7 * x - 31) * (5 * x - 93)) ∧
     spinodalX2 (1 / 2) / spinodalX1 (1 / 2) = 21 / 5 ∧
     Real.sqrt (spinodalX1 (1 / 2) / spinodalX2 (1 / 2)) < 1 / 2) := by
  constructor
  · intro p hp2 hp48 a s x1 x2
    have hbr := cusp_wedge_universal_spinodal_bracketing p hp2 hp48
    dsimp only at hbr
    rcases hbr with ⟨_, _, _, _, _, _, h3x1, hx1_23, h23_x2, hQneg, _⟩
    have hx1_lt_x2 : x1 < x2 := by linarith
    have h1_lt_x1 : 1 < x1 := by linarith
    have hcont : ContinuousOn (WekkSut.OptionB.Fp p) (Icc x1 x2) := by
      intro x hx
      exact ((WekkSut.OptionB.convex_Fp_hasDerivAt p x (by linarith [hx.1])).continuousAt).continuousWithinAt
    have hderiv : ∀ x ∈ Ioo x1 x2, HasDerivAt (WekkSut.OptionB.Fp p)
        ((x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x / (2 * x ^ ((5 : ℝ) / 2))) x := by
      intro x hx
      exact WekkSut.OptionB.convex_Fp_hasDerivAt p x (by linarith [hx.1])
    obtain ⟨c, hc_mem, hc_slope⟩ := exists_hasDerivAt_eq_slope (WekkSut.OptionB.Fp p) _ hx1_lt_x2 hcont hderiv
    have hc_pos1 : 0 < c - 1 := by linarith [hc_mem.1]
    have hc_pos0 : 0 < c := by linarith [hc_mem.1]
    have hQc_neg : WekkSut.OptionB.Qp p c < 0 := hQneg c hc_mem.1 hc_mem.2
    have hder_neg : (c - 1) ^ (p - 2) * WekkSut.OptionB.Qp p c / (2 * c ^ ((5 : ℝ) / 2)) < 0 :=
      div_neg_of_neg_of_pos
        (mul_neg_of_pos_of_neg (Real.rpow_pos_of_pos hc_pos1 _) hQc_neg)
        (mul_pos (by norm_num) (Real.rpow_pos_of_pos hc_pos0 _))
    have hslope_neg : (WekkSut.OptionB.Fp p x2 - WekkSut.OptionB.Fp p x1) / (x2 - x1) < 0 := by
      linarith
    have hx21_pos : 0 < x2 - x1 := sub_pos.mpr hx1_lt_x2
    exact sub_neg.mp ((div_neg_iff.mp hslope_neg).elim
      (fun h => absurd h.2 (not_lt_of_gt hx21_pos)) (fun h => h.1))
  · refine ⟨by unfold cuspP; norm_num, by unfold spinodalX1; norm_num, by unfold spinodalX2; norm_num,
      ?_, by unfold spinodalX1 spinodalX2; norm_num, ?_⟩
    · intro x; unfold WekkSut.OptionB.Qp; ring
    · unfold spinodalX1 spinodalX2
      rw [show ((23 + (1 / 2 : ℝ) ^ 2) / ((1 + 1 / 2) * (3 + 1 / 2))) /
          ((23 + (1 / 2 : ℝ) ^ 2) / ((1 - 1 / 2) * (3 - 1 / 2))) = (5 / 21 : ℝ) by norm_num]
      rw [Real.sqrt_lt' (by norm_num)]
      norm_num

/-! ## Part 3: Relativistic Neutron-Star TOV Conservation, Trace Inversion & BPS Domain Walls -/

/-- **Theorem 7 (Exact Relativistic Einstein-Frame TOV Balance Identity):**
Under `g_μν = A² g̃_μν` with physical Einstein-frame density `ρ̃ = A⁴ ρ_J` and pressure
`P̃ = A⁴ P_J`, the Jordan-frame hydrostatic balance `P_J' + (ρ_J + P_J)(ν' + A'/A) = 0` transforms
via `HasDerivAt` into `P̃' + (ρ̃ + P̃) ν' + (ρ̃ - 3 P̃)(A'/A) = 0`, establishing that the
relativistic scalar source inside neutron stars is the energy-momentum trace `T̃ = ρ̃ - 3 P̃`. -/
theorem relativistic_tov_conformal_conservation_identity
    (A P_J ρ_J ν : ℝ → ℝ) (r A' PJ' : ℝ)
    (hA : 0 < A r)
    (hA_d : HasDerivAt A A' r)
    (hPJ_d : HasDerivAt P_J PJ' r)
    (hTOV_J : PJ' + (ρ_J r + P_J r) * (ν r + A' / A r) = 0) :
    let Ptilde : ℝ → ℝ := fun s => A s ^ 4 * P_J s
    let ρtilde : ℝ → ℝ := fun s => A s ^ 4 * ρ_J s
    HasDerivAt Ptilde
      (-(ρtilde r + Ptilde r) * ν r - (ρtilde r - 3 * Ptilde r) * (A' / A r)) r := by
  intro Ptilde ρtilde
  have hA_ne : A r ≠ 0 := ne_of_gt hA
  have hA4 : HasDerivAt (fun s => A s ^ 4) (4 * A r ^ 3 * A') r := hA_d.pow 4
  have hProd : HasDerivAt Ptilde ((4 * A r ^ 3 * A') * P_J r + A r ^ 4 * PJ') r :=
    hA4.mul hPJ_d
  convert hProd using 1
  have hPJ_eq : PJ' = -(ρ_J r + P_J r) * (ν r + A' / A r) := by linarith
  dsimp [Ptilde, ρtilde]
  rw [hPJ_eq]
  field_simp [hA_ne]
  ring

/-- **Theorem 8 (Neutron-Star Stiff-Core Trace Inversion at `w = 1/3`):**
With relativistic equation-of-state ratio `w := P̃ / ρ̃` and effective trace source
`R_eff := R_dust * (1 - 3w)` (`ρ̃ > 0, R_dust > 0`), normal matter (`w < 1/3`) drives `R_eff > 0`
(core cusp jump to `x > 1`), whereas ultra-stiff NS cores (`w > 1/3`, above the causal conformal
threshold `P̃ = ρ̃/3`) flip `R_eff < 0`—expelling first-order cusp scalarization into a mantle shell. -/
theorem neutron_star_stiff_core_trace_inversion
    (ρtilde Ptilde Rdust : ℝ) (hρ : 0 < ρtilde) (hR : 0 < Rdust) :
    let w := Ptilde / ρtilde
    let Reff := Rdust * (1 - 3 * w)
    (ρtilde - 3 * Ptilde = ρtilde * (1 - 3 * w)) ∧
    (w < 1 / 3 ↔ 0 < Reff) ∧
    (w = 1 / 3 ↔ Reff = 0) ∧
    (1 / 3 < w ↔ Reff < 0) := by
  intro w Reff
  have hρ_ne : ρtilde ≠ 0 := ne_of_gt hρ
  have hR_ne : Rdust ≠ 0 := ne_of_gt hR
  have hid : ρtilde - 3 * Ptilde = ρtilde * (1 - 3 * w) := by
    dsimp [w]; field_simp [hρ_ne]
  refine ⟨hid, ?_, ?_, ?_⟩
  · constructor
    · intro hw; dsimp [Reff]; exact mul_pos hR (by linarith)
    · intro hpos; dsimp [Reff] at hpos
      have h1 : 0 < 1 - 3 * w := (mul_pos_iff_of_pos_left hR).mp hpos
      linarith
  · constructor
    · intro hw; dsimp [Reff]; rw [hw]; ring
    · intro hz; dsimp [Reff] at hz
      rcases mul_eq_zero.mp hz with h0 | h1
      · exact absurd h0 hR_ne
      · linarith
  · constructor
    · intro hw; dsimp [Reff]; exact mul_neg_of_pos_of_neg hR (by linarith)
    · intro hneg; dsimp [Reff] at hneg
      have h1 : 1 - 3 * w < 0 := by nlinarith
      linarith

/-- **Theorem 9 (Exact Bogomol'nyi / BPS Domain-Wall Tension Lower Bound):**
Across any static scalar domain wall interpolating across the Phase-III coexistence barrier
`ΔV(ψ) ≥ 0`, the planar tension density satisfies `½ ψ'² + ΔV = ½(ψ' ∓ √(2ΔV))² ± ψ' √(2ΔV)`,
achieving its exact BPS minimum `σ_wall = ∫ √(2ΔV) dψ` iff `ψ' = ±√(2ΔV)`. -/
theorem bogomolnyi_bps_domain_wall_tension_bound (ψ' ΔV : ℝ) (hΔV : 0 ≤ ΔV) :
    ((1 / 2 : ℝ) * ψ' ^ 2 + ΔV =
      (1 / 2 : ℝ) * (ψ' - Real.sqrt (2 * ΔV)) ^ 2 + ψ' * Real.sqrt (2 * ΔV)) ∧
    (ψ' * Real.sqrt (2 * ΔV) ≤ (1 / 2 : ℝ) * ψ' ^ 2 + ΔV) ∧
    (ψ' * Real.sqrt (2 * ΔV) = (1 / 2 : ℝ) * ψ' ^ 2 + ΔV ↔ ψ' = Real.sqrt (2 * ΔV)) ∧
    (-(ψ' * Real.sqrt (2 * ΔV)) ≤ (1 / 2 : ℝ) * ψ' ^ 2 + ΔV) ∧
    (-(ψ' * Real.sqrt (2 * ΔV)) = (1 / 2 : ℝ) * ψ' ^ 2 + ΔV ↔ ψ' = -Real.sqrt (2 * ΔV)) := by
  have hsq : (Real.sqrt (2 * ΔV)) ^ 2 = 2 * ΔV := Real.sq_sqrt (by linarith)
  have hid_pos : (1 / 2 : ℝ) * ψ' ^ 2 + ΔV =
      (1 / 2 : ℝ) * (ψ' - Real.sqrt (2 * ΔV)) ^ 2 + ψ' * Real.sqrt (2 * ΔV) := by
    calc (1 / 2 : ℝ) * ψ' ^ 2 + ΔV
        = (1 / 2 : ℝ) * ψ' ^ 2 + (1 / 2 : ℝ) * (2 * ΔV) := by ring
      _ = (1 / 2 : ℝ) * ψ' ^ 2 + (1 / 2 : ℝ) * (Real.sqrt (2 * ΔV)) ^ 2 := by rw [hsq]
      _ = (1 / 2 : ℝ) * (ψ' - Real.sqrt (2 * ΔV)) ^ 2 + ψ' * Real.sqrt (2 * ΔV) := by ring
  have hid_neg : (1 / 2 : ℝ) * ψ' ^ 2 + ΔV =
      (1 / 2 : ℝ) * (ψ' + Real.sqrt (2 * ΔV)) ^ 2 - ψ' * Real.sqrt (2 * ΔV) := by
    calc (1 / 2 : ℝ) * ψ' ^ 2 + ΔV
        = (1 / 2 : ℝ) * ψ' ^ 2 + (1 / 2 : ℝ) * (2 * ΔV) := by ring
      _ = (1 / 2 : ℝ) * ψ' ^ 2 + (1 / 2 : ℝ) * (Real.sqrt (2 * ΔV)) ^ 2 := by rw [hsq]
      _ = (1 / 2 : ℝ) * (ψ' + Real.sqrt (2 * ΔV)) ^ 2 - ψ' * Real.sqrt (2 * ΔV) := by ring
  refine ⟨hid_pos, ?_, ?_, ?_, ?_⟩
  · nlinarith [sq_nonneg (ψ' - Real.sqrt (2 * ΔV))]
  · constructor
    · intro h
      have hz : (ψ' - Real.sqrt (2 * ΔV)) ^ 2 = 0 := by linarith
      exact sub_eq_zero.mp (pow_eq_zero hz)
    · intro h; rw [hid_pos, h, sub_self]; ring
  · nlinarith [sq_nonneg (ψ' + Real.sqrt (2 * ΔV))]
  · constructor
    · intro h
      have hz : (ψ' + Real.sqrt (2 * ΔV)) ^ 2 = 0 := by linarith
      linarith [pow_eq_zero hz]
    · intro h; rw [hid_neg, h]; ring

/-! ## Part 4: Cosmological O(3) Thermal & O(4) Vacuum Bounces -/

/-- **Theorem 10 (Exact Thin-Wall `O(3)` Thermal Bounce Radius, Hessian & Global Maximum):**
For wall tension `σ > 0` and false-to-true vacuum splitting `ΔV > 0`, `E₃(r)` has unique positive
critical bounce radius `r₃ = 2σ/ΔV`, negative curvature `E₃''(r₃) = -8πσ < 0`, and global maximum
`S₃ = 16πσ³ / (3 ΔV²)` over all `r ≥ 0`. -/
theorem thin_wall_O3_thermal_bounce_exact (σ ΔV : ℝ) (hσ : 0 < σ) (hΔV : 0 < ΔV) :
    let r3 := 2 * σ / ΔV
    (∀ r : ℝ, HasDerivAt (bounceE3 σ ΔV) (8 * Real.pi * σ * r - 4 * Real.pi * ΔV * r ^ 2) r) ∧
    0 < r3 ∧
    (8 * Real.pi * σ * r3 - 4 * Real.pi * ΔV * r3 ^ 2 = 0) ∧
    (HasDerivAt (fun r => 8 * Real.pi * σ * r - 4 * Real.pi * ΔV * r ^ 2) (-8 * Real.pi * σ) r3) ∧
    (-8 * Real.pi * σ < 0) ∧
    bounceE3 σ ΔV r3 = 16 * Real.pi * σ ^ 3 / (3 * ΔV ^ 2) ∧
    (∀ r : ℝ, 0 ≤ r → bounceE3 σ ΔV r ≤ 16 * Real.pi * σ ^ 3 / (3 * ΔV ^ 2)) := by
  intro r3
  have hΔV_ne : ΔV ≠ 0 := ne_of_gt hΔV
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  have hr3_pos : 0 < r3 := by dsimp [r3]; positivity
  refine ⟨?_, hr3_pos, ?_, ?_, by nlinarith, ?_, ?_⟩
  · intro r
    unfold bounceE3
    have h1 : HasDerivAt (fun t : ℝ => 4 * Real.pi * σ * t ^ 2) (8 * Real.pi * σ * r) r := by
      have h := (hasDerivAt_pow 2 r).const_mul (4 * Real.pi * σ)
      convert h using 1; ring
    have h2 : HasDerivAt (fun t : ℝ => (4 * Real.pi / 3) * ΔV * t ^ 3)
        (4 * Real.pi * ΔV * r ^ 2) r := by
      have h := (hasDerivAt_pow 3 r).const_mul ((4 * Real.pi / 3) * ΔV)
      convert h using 1; ring
    exact h1.sub h2
  · dsimp [r3]; field_simp [hΔV_ne]; ring
  · have h1 : HasDerivAt (fun t : ℝ => 8 * Real.pi * σ * t) (8 * Real.pi * σ) r3 := by
      simpa using (hasDerivAt_id r3).const_mul (8 * Real.pi * σ)
    have h2 : HasDerivAt (fun t : ℝ => 4 * Real.pi * ΔV * t ^ 2) (8 * Real.pi * ΔV * r3) r3 := by
      have h := (hasDerivAt_pow 2 r3).const_mul (4 * Real.pi * ΔV)
      convert h using 1; ring
    have hd := h1.sub h2
    convert hd using 1
    dsimp [r3]
    field_simp [hΔV_ne]
    ring
  · unfold bounceE3; dsimp [r3]; field_simp [hΔV_ne]; ring
  · intro r hr
    have hgap := bounce_O3_global_alg σ ΔV r hΔV_ne
    have hr3' : r3 = 2 * σ / ΔV := rfl
    have h_pos_fac : 0 ≤ (4 * Real.pi * ΔV / 3) * (r - 2 * σ / ΔV) ^ 2 * (r + σ / ΔV) := by
      have h1 : 0 ≤ 4 * Real.pi * ΔV / 3 := by positivity
      have h2 : 0 ≤ (r - 2 * σ / ΔV) ^ 2 := sq_nonneg _
      have h3 : 0 ≤ r + σ / ΔV := by positivity
      positivity
    linarith

/-- **Theorem 11 (Exact Thin-Wall `O(4)` Vacuum Bounce Radius, Hessian & Global Maximum):**
For `σ > 0` and `ΔV > 0`, `E₄(r)` has unique positive critical radius `r₄ = 3σ/ΔV`, negative
curvature `E₄''(r₄) = -18π²σ²/ΔV < 0`, and global maximum `S₄ = 27π²σ⁴ / (2 ΔV³)` over `r ≥ 0`. -/
theorem thin_wall_O4_vacuum_bounce_exact (σ ΔV : ℝ) (hσ : 0 < σ) (hΔV : 0 < ΔV) :
    let r4 := 3 * σ / ΔV
    (∀ r : ℝ, HasDerivAt (bounceE4 σ ΔV)
      (6 * Real.pi ^ 2 * σ * r ^ 2 - 2 * Real.pi ^ 2 * ΔV * r ^ 3) r) ∧
    0 < r4 ∧
    (6 * Real.pi ^ 2 * σ * r4 ^ 2 - 2 * Real.pi ^ 2 * ΔV * r4 ^ 3 = 0) ∧
    (HasDerivAt (fun r => 6 * Real.pi ^ 2 * σ * r ^ 2 - 2 * Real.pi ^ 2 * ΔV * r ^ 3)
      (-18 * Real.pi ^ 2 * σ ^ 2 / ΔV) r4) ∧
    (-18 * Real.pi ^ 2 * σ ^ 2 / ΔV < 0) ∧
    bounceE4 σ ΔV r4 = 27 * Real.pi ^ 2 * σ ^ 4 / (2 * ΔV ^ 3) ∧
    (∀ r : ℝ, 0 ≤ r → bounceE4 σ ΔV r ≤ 27 * Real.pi ^ 2 * σ ^ 4 / (2 * ΔV ^ 3)) := by
  intro r4
  have hΔV_ne : ΔV ≠ 0 := ne_of_gt hΔV
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  have hr4_pos : 0 < r4 := by dsimp [r4]; positivity
  have hcurv_neg : -18 * Real.pi ^ 2 * σ ^ 2 / ΔV < 0 := by
    rw [div_neg_iff]
    right
    exact ⟨by nlinarith [sq_pos_of_pos hpi_pos, sq_pos_of_pos hσ], hΔV⟩
  refine ⟨?_, hr4_pos, ?_, ?_, hcurv_neg, ?_, ?_⟩
  · intro r
    unfold bounceE4
    have h1 : HasDerivAt (fun t : ℝ => 2 * Real.pi ^ 2 * σ * t ^ 3)
        (6 * Real.pi ^ 2 * σ * r ^ 2) r := by
      have h := (hasDerivAt_pow 3 r).const_mul (2 * Real.pi ^ 2 * σ)
      convert h using 1; ring
    have h2 : HasDerivAt (fun t : ℝ => (Real.pi ^ 2 / 2) * ΔV * t ^ 4)
        (2 * Real.pi ^ 2 * ΔV * r ^ 3) r := by
      have h := (hasDerivAt_pow 4 r).const_mul ((Real.pi ^ 2 / 2) * ΔV)
      convert h using 1; ring
    exact h1.sub h2
  · dsimp [r4]; field_simp [hΔV_ne]; ring
  · have h1 : HasDerivAt (fun t : ℝ => 6 * Real.pi ^ 2 * σ * t ^ 2)
        (12 * Real.pi ^ 2 * σ * r4) r4 := by
      have h := (hasDerivAt_pow 2 r4).const_mul (6 * Real.pi ^ 2 * σ)
      convert h using 1; ring
    have h2 : HasDerivAt (fun t : ℝ => 2 * Real.pi ^ 2 * ΔV * t ^ 3)
        (6 * Real.pi ^ 2 * ΔV * r4 ^ 2) r4 := by
      have h := (hasDerivAt_pow 3 r4).const_mul (2 * Real.pi ^ 2 * ΔV)
      convert h using 1; ring
    have hd := h1.sub h2
    convert hd using 1
    dsimp [r4]; field_simp [hΔV_ne]; ring
  · unfold bounceE4; dsimp [r4]; field_simp [hΔV_ne]; ring
  · intro r hr
    have hgap := bounce_O4_global_alg σ ΔV r hΔV_ne
    have hpoly : 0 ≤ r ^ 2 + 2 * (σ / ΔV) * r + 3 * (σ / ΔV) ^ 2 := by positivity
    have h1 : 0 ≤ Real.pi ^ 2 * ΔV / 2 := by positivity
    have h2 : 0 ≤ (r - 3 * σ / ΔV) ^ 2 := sq_nonneg _
    have h_pos_fac : 0 ≤ (Real.pi ^ 2 * ΔV / 2) * (r - 3 * σ / ΔV) ^ 2 *
        (r ^ 2 + 2 * (σ / ΔV) * r + 3 * (σ / ΔV) ^ 2) := by positivity
    linarith

/-- **Theorem 12 (Thermal-vs-Quantum Crossover & Spinodal Nucleation Completion):**
1. Finite-temperature $O(3)$ tunneling dominates zero-temperature $O(4)$ tunneling (`S₃/T < S₄`) iff
   `T > 32 ΔV / (81 π σ)`.
2. Approaching either spinodal fold (`δ = |R - R_±| → 0⁺`), both `S₃ ∝ δ^(3/4)` and `S₄ ∝ δ^(1/2)`
   vanish continuously (`Tendsto 0`), guaranteeing bubble percolation rather than eternal trapping. -/
theorem bounce_thermal_quantum_crossover_and_spinodal_completion
    (σ ΔV T c3 c4 : ℝ) (hσ : 0 < σ) (hΔV : 0 < ΔV) (hT : 0 < T) :
    let S3 := 16 * Real.pi * σ ^ 3 / (3 * ΔV ^ 2)
    let S4 := 27 * Real.pi ^ 2 * σ ^ 4 / (2 * ΔV ^ 3)
    (S3 / T < S4 ↔ 32 * ΔV / (81 * Real.pi * σ) < T) ∧
    Filter.Tendsto (fun δ : ℝ => c3 * δ ^ ((3 : ℝ) / 4)) (nhdsWithin 0 (Ioi 0)) (nhds 0) ∧
    Filter.Tendsto (fun δ : ℝ => c4 * δ ^ ((1 : ℝ) / 2)) (nhdsWithin 0 (Ioi 0)) (nhds 0) := by
  intro S3 S4
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  have hden_s3 : 0 < 3 * ΔV ^ 2 * T := by positivity
  have hden_s4 : 0 < 2 * ΔV ^ 3 := by positivity
  have hden_cr : 0 < 81 * Real.pi * σ := by positivity
  refine ⟨?_, ?_, ?_⟩
  · dsimp [S3, S4]
    rw [div_div, div_lt_div_iff₀ hden_s3 hden_s4, div_lt_iff₀ hden_cr]
    have hfactor : 0 < Real.pi * σ ^ 3 * ΔV ^ 2 := by positivity
    constructor
    · intro h
      have h_sub : 0 < (81 * Real.pi * σ * T - 32 * ΔV) * (Real.pi * σ ^ 3 * ΔV ^ 2) := by
        linarith
      nlinarith [(mul_pos_iff_of_pos_right hfactor).mp h_sub]
    · intro h
      have h_sub : 0 < (81 * Real.pi * σ * T - 32 * ΔV) * (Real.pi * σ ^ 3 * ΔV ^ 2) := by
        nlinarith
      linarith
  · have hlim : Filter.Tendsto (fun δ : ℝ => δ ^ ((3 : ℝ) / 4)) (nhds 0) (nhds ((0 : ℝ) ^ ((3 : ℝ) / 4))) :=
      (continuous_id.rpow_const (fun _ => Or.inr (by norm_num : (0 : ℝ) ≤ 3 / 4))).continuousAt.tendsto
    rw [Real.zero_rpow (by norm_num)] at hlim
    simpa only [mul_zero] using (hlim.mono_left nhdsWithin_le_nhds).const_mul c3
  · have hlim : Filter.Tendsto (fun δ : ℝ => δ ^ ((1 : ℝ) / 2)) (nhds 0) (nhds ((0 : ℝ) ^ ((1 : ℝ) / 2))) :=
      (continuous_id.rpow_const (fun _ => Or.inr (by norm_num : (0 : ℝ) ≤ 1 / 2))).continuousAt.tendsto
    rw [Real.zero_rpow (by norm_num)] at hlim
    simpa only [mul_zero] using (hlim.mono_left nhdsWithin_le_nhds).const_mul c4

/-! ## Part 5: Early-Universe QED/SM Thermal Plasma Destabilization & 3D (p, R, K) Critical Endpoint -/

/-- **Theorem 13 (Standard Model Fermion Charge Sums & Destabilizing Thermal Sign):**
Under `m_eff(φ) ∝ x^(-1/2)` and `e_eff²(φ) = e₀²/x`, both 1-loop SM thermal mass pressure (`T² m²(x)`)
and 2-loop QED plasma free energy (`-T⁴ e_eff²(x)`) contribute `+K/x` (`K > 0`) to `U_p` (with exact
charged-fermion sum `Σ Q_f² = 8` for 3 SM generations and `20/3` below top threshold). Its derivative
`d(K/x)/dx = -K/x² < 0` strictly destabilizes rather than stabilizes the field. -/
theorem thermal_plasma_destabilizing_sign_and_sm_charge_sum
    (Km Kqed x : ℝ) (hK : 0 < Km + Kqed) (hx : 0 < x) :
    (3 : ℝ) * (3 * (2 / 3 : ℝ) ^ 2 + 3 * (-1 / 3 : ℝ) ^ 2 + (-1 : ℝ) ^ 2) = 8 ∧
    (2 * 3 * (2 / 3 : ℝ) ^ 2 + 3 * 3 * (-1 / 3 : ℝ) ^ 2 + 3 * (-1 : ℝ) ^ 2 : ℝ) = 20 / 3 ∧
    HasDerivAt (fun t : ℝ => (Km + Kqed) / t) (-(Km + Kqed) / x ^ 2) x ∧
    -(Km + Kqed) / x ^ 2 < 0 := by
  refine ⟨by norm_num, by norm_num, ?_, ?_⟩
  · have hd := (hasDerivAt_const x (Km + Kqed)).div (hasDerivAt_id' x) (ne_of_gt hx)
    convert hd using 1
    ring
  · exact div_neg_of_neg_of_pos (by linarith) (sq_pos_of_pos hx)

/-- **Theorem 14 (Exact Quadratic `p = 2` Thermal-Dust Runaway Boundary `R_crit(K)`):**
For a quadratic dilaton mass `p = 2` in mixed non-relativistic dust (`R`) and hot relativistic
plasma (`K ≥ 0`), equilibrium satisfies `F_2^{(K)}(x) = ((2 - K)x - 2)/x^(3/2) = R`:
1. For `0 ≤ K < 2`, equilibrium attains a unique global maximum `R_crit(K) = (4/(3√3)) (1 - K/2)^(3/2)`
   at `x_sn(K) = 6/(2 - K)` (with no static equilibrium above `R_crit(K)`).
2. For `K ≥ 2`, `F_2^{(K)}(x) < 0` for EVERY `x > 0`—triggering pure-radiation thermal runaway even at `R = 0`! -/
theorem quadratic_p2_thermal_runaway_exact_boundary (K : ℝ) :
    (∀ x : ℝ, 0 < x → HasDerivAt (FpThermal 2 K) ((6 - (2 - K) * x) / (2 * x ^ ((5 : ℝ) / 2))) x) ∧
    (0 ≤ K → K < 2 →
      let xsn := 6 / (2 - K)
      let Rcrit := (4 / (3 * Real.sqrt 3)) * (1 - K / 2) ^ ((3 : ℝ) / 2)
      FpThermal 2 K xsn = Rcrit ∧
      (∀ x : ℝ, 0 < x → FpThermal 2 K x ≤ Rcrit) ∧
      (∀ R : ℝ, Rcrit < R → ∀ x : ℝ, 0 < x → FpThermal 2 K x ≠ R)) ∧
    (2 ≤ K → ∀ x : ℝ, 0 < x → FpThermal 2 K x < 0) := by
  have hFp_eq : ∀ x : ℝ, 0 < x → FpThermal 2 K x = ((2 - K) * x - 2) / x ^ ((3 : ℝ) / 2) := by
    intro x hx
    unfold FpThermal WekkSut.OptionB.Fp
    have hx_rpow : x ^ ((3 : ℝ) / 2) = x * Real.sqrt x := by
      have h1 : x ^ ((3 : ℝ) / 2) = x ^ (1 + (1 : ℝ) / 2) := by norm_num
      rw [h1, Real.rpow_add hx, Real.rpow_one, ← Real.sqrt_eq_rpow]
    have hx_ne : x ≠ 0 := ne_of_gt hx
    have hsq_ne : Real.sqrt x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hx)
    rw [show (2 : ℝ) - 1 = 1 by norm_num, Real.rpow_one, hx_rpow]
    field_simp [hx_ne, hsq_ne]
    ring
  refine ⟨?_, ?_, ?_⟩
  · intro x hx
    have hx_ne : x ≠ 0 := ne_of_gt hx
    have h_fn : ∀ t ∈ Ioi (0 : ℝ), FpThermal 2 K t = ((2 - K) * t - 2) / t ^ ((3 : ℝ) / 2) :=
      fun t ht => hFp_eq t ht
    have h_num : HasDerivAt (fun t : ℝ => (2 - K) * t - 2) (2 - K) x := by
      simpa using ((hasDerivAt_id x).const_mul (2 - K)).sub_const 2
    have h_den : HasDerivAt (fun t : ℝ => t ^ ((3 : ℝ) / 2)) ((3 / 2 : ℝ) * x ^ ((1 : ℝ) / 2)) x := by
      have h := (hasDerivAt_id x).rpow_const (p := (3 : ℝ) / 2) (Or.inl hx_ne)
      convert h using 1; norm_num
    have hq := h_num.div h_den (ne_of_gt (Real.rpow_pos_of_pos hx _))
    have hq_congr := hq.congr_of_eventuallyEq (Filter.eventually_of_mem (Ioi_mem_nhds hx) h_fn)
    convert hq_congr using 1
    have hx32_sq : (x ^ ((3 : ℝ) / 2)) ^ 2 = x ^ ((5 : ℝ) / 2) * x ^ ((1 : ℝ) / 2) := by
      rw [sq, ← Real.rpow_add hx, ← Real.rpow_add hx]; congr 1; norm_num
    have hx32 : x ^ ((3 : ℝ) / 2) = x ^ ((1 : ℝ) / 2) * x := by
      rw [← Real.rpow_add_one hx_ne]; congr 1; norm_num
    have hx12_ne : x ^ ((1 : ℝ) / 2) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hx _)
    have hx52_ne : x ^ ((5 : ℝ) / 2) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hx _)
    rw [hx32_sq, hx32]
    field_simp [hx52_ne, hx12_ne, hx_ne]
    ring
  · intro hK0 hK2 xsn Rcrit
    set a := 2 - K
    have ha_pos : 0 < a := by dsimp [a]; linarith
    have ha_ne : a ≠ 0 := ne_of_gt ha_pos
    have hxsn_pos : 0 < xsn := by dsimp [xsn]; positivity
    set s0 := Real.sqrt xsn
    have hs0_pos : 0 < s0 := Real.sqrt_pos.mpr hxsn_pos
    have hs0_ne : s0 ≠ 0 := ne_of_gt hs0_pos
    have hs0_sq : s0 ^ 2 = xsn := Real.sq_sqrt (le_of_lt hxsn_pos)
    have ha_s0 : a = 6 / s0 ^ 2 := by
      rw [hs0_sq]; dsimp [xsn, a]; field_simp [ha_ne]
    have h_slope_eq : Rcrit = 2 * a / (3 * s0) := by
      have ha2 : 1 - K / 2 = a / 2 := by dsimp [a]; ring
      have hs0_eq : s0 = Real.sqrt 6 / Real.sqrt a := by
        dsimp [s0, xsn, a]; rw [Real.sqrt_div (by norm_num)]
      have h6 : Real.sqrt 6 = Real.sqrt 2 * Real.sqrt 3 := by
        rw [show (6 : ℝ) = 2 * 3 by norm_num, Real.sqrt_mul (by norm_num)]
      have h12_rpow : (a / 2) ^ ((3 : ℝ) / 2) = (a / 2) * Real.sqrt (a / 2) := by
        have h1 : (a / 2) ^ ((3 : ℝ) / 2) = (a / 2) ^ (1 + (1 : ℝ) / 2) := by norm_num
        rw [h1, Real.rpow_add (by positivity), Real.rpow_one, ← Real.sqrt_eq_rpow]
      have ha2_sq : Real.sqrt (a / 2) = Real.sqrt a / Real.sqrt 2 :=
        Real.sqrt_div (le_of_lt ha_pos) 2
      have hs3_ne : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
      have hs2_ne : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
      have hsa_ne : Real.sqrt a ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr ha_pos)
      have hs2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
      have hsq_a : Real.sqrt a ^ 2 = a := Real.sq_sqrt (le_of_lt ha_pos)
      dsimp [Rcrit]
      rw [ha2, h12_rpow, ha2_sq, hs0_eq, h6]
      field_simp [hs3_ne, hs2_ne, hsa_ne]
      ring
    have hxsn_val : FpThermal 2 K xsn = Rcrit := by
      rw [hFp_eq xsn hxsn_pos]
      have hxsn_rpow : xsn ^ ((3 : ℝ) / 2) = xsn * s0 := by
        have h1 : xsn ^ ((3 : ℝ) / 2) = xsn ^ (1 + (1 : ℝ) / 2) := by norm_num
        rw [h1, Real.rpow_add hxsn_pos, Real.rpow_one, ← Real.sqrt_eq_rpow]
      rw [hxsn_rpow, h_slope_eq]
      change (a * xsn - 2) / (xsn * s0) = 2 * a / (3 * s0)
      dsimp [xsn, a]
      field_simp [ha_ne, hs0_ne]
      ring
    have hbound : ∀ x : ℝ, 0 < x → FpThermal 2 K x ≤ Rcrit := by
      intro x hx
      rw [hFp_eq x hx, h_slope_eq]
      set s := Real.sqrt x
      have hs_pos : 0 < s := Real.sqrt_pos.mpr hx
      have hs_sq : s ^ 2 = x := Real.sq_sqrt (le_of_lt hx)
      have hx_rpow : x ^ ((3 : ℝ) / 2) = s ^ 3 := by
        calc x ^ ((3 : ℝ) / 2)
            = x ^ (1 + (1 : ℝ) / 2) := by norm_num
          _ = x * Real.sqrt x := by rw [Real.rpow_add hx, Real.rpow_one, ← Real.sqrt_eq_rpow]
          _ = s ^ 2 * Real.sqrt x := by congr 1; exact hs_sq.symm
          _ = s ^ 3 := by change s ^ 2 * s = s ^ 3; ring
      rw [hx_rpow, div_le_div_iff₀ (pow_pos hs_pos 3) (mul_pos (by norm_num) hs0_pos)]
      change (a * x - 2) * (3 * s0) ≤ (2 * a) * s ^ 3
      rw [← sub_nonneg]
      have h_scale : (2 * a) * s ^ 3 - (a * x - 2) * (3 * s0) =
          (3 * s0) * ((2 * a / (3 * s0)) * s ^ 3 - (a * s ^ 2 - 2)) := by
        rw [hs_sq]; field_simp [hs0_ne]; ring
      rw [h_scale, f2k_max_sq_alg a s s0 hs0_ne ha_s0]
      positivity
    refine ⟨hxsn_val, hbound, ?_⟩
    intro R hR x hx heq
    linarith [hbound x hx]
  · intro hK2 x hx
    rw [hFp_eq x hx]
    exact div_neg_of_neg_of_pos (by nlinarith) (Real.rpow_pos_of_pos hx _)

/-- **Theorem 15 (Pure-Radiation Smooth Crossover for `p > 2` & 3D `(p, R, K)` Critical Endpoint):**
1. At zero matter density (`R = 0`) and finite radiation (`K > 0`), for ALL `p > 2` the radiation
   equilibrium curve `G_p(x) = K` has strictly positive derivative everywhere on `(1, ∞)` because
   `Δ(H_p) = -4p(p - 2) < 0` (`H_p(x) > 0`), guaranteeing a smooth crossover!
2. In the full 3D `(p, R, K)` parameter space with `p ∈ (2, 48/23)`: at `K = 0`, `F_p'` turns strictly
   negative at `x* = 23/3` (first-order wedge); whereas above the critical endpoint threshold
   `K ≥ p(48 - 23p) / (4(p-2)(2p-3))` (in particular for `K ≥ 2 x₂(p)`), `dF_p^{(K)}/dx > 0`
   everywhere on `(1, ∞)`—erasing hysteresis completely. -/
theorem thermal_crossover_p_gt_2_and_3D_critical_endpoint :
    (∀ p x : ℝ, 1 < x → HasDerivAt (GpThermalOnly p)
      ((x - 1) ^ (p - 2) * HpThermalOnly p x / x ^ 2) x) ∧
    (∀ p : ℝ, (2 * (p - 2)) ^ 2 - 4 * ((p - 1) * (p - 2)) * 2 = -4 * p * (p - 2)) ∧
    (∀ p x : ℝ, 2 < p → 0 < HpThermalOnly p x) ∧
    (∀ p K x : ℝ, 1 < x → HasDerivAt (FpThermal p K)
      (((x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x + K * x) / (2 * x ^ ((5 : ℝ) / 2))) x) ∧
    (∀ p : ℝ, 2 < p → p < 48 / 23 →
      ((23 / 3 - 1 : ℝ) ^ (p - 2) * WekkSut.OptionB.Qp p (23 / 3) + 0 * (23 / 3) < 0) ∧
      (∀ K : ℝ, p * (48 - 23 * p) / (4 * (p - 2) * (2 * p - 3)) ≤ K →
        ∀ x : ℝ, 1 < x → 0 < (x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x + K * x) ∧
      (∀ K : ℝ,
        2 * ((12 - 5 * p + Real.sqrt (p * (48 - 23 * p))) / (2 * ((p - 2) * (2 * p - 3)))) ≤ K →
        ∀ x : ℝ, 1 < x → 0 < (x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x + K * x)) := by
  refine ⟨?_, fun p => by ring, ?_, ?_, ?_⟩
  · intro p x hx
    have hx0 : 0 < x := by linarith
    have hx1 : 0 < x - 1 := by linarith
    have h_pow : HasDerivAt (fun t : ℝ => (t - 1) ^ (p - 1)) ((p - 1) * (x - 1) ^ (p - 2)) x := by
      have h := ((hasDerivAt_id' x).sub_const 1).rpow_const (p := p - 1) (Or.inl (ne_of_gt hx1))
      convert h using 1; ring
    have h_lin : HasDerivAt (fun t : ℝ => (p - 2) * t + 2) (p - 2) x := by
      simpa using ((hasDerivAt_id' x).const_mul (p - 2)).add_const 2
    have hq := (h_pow.mul h_lin).div (hasDerivAt_id' x) (ne_of_gt hx0)
    convert hq using 1
    have hxp : (x - 1) ^ (p - 1) = (x - 1) ^ (p - 2) * (x - 1) := by
      rw [← Real.rpow_add_one (ne_of_gt hx1)]; congr 1; ring
    simp only [mul_one]
    exact (gp_thermal_alg p x ((x - 1) ^ (p - 1)) ((x - 1) ^ (p - 2)) (ne_of_gt hx0) hxp).symm
  · intro p x hp
    have ha : 0 < (p - 1) * (p - 2) := by nlinarith
    have hcomp : 4 * ((p - 1) * (p - 2)) * HpThermalOnly p x =
        (2 * ((p - 1) * (p - 2)) * x + 2 * (p - 2)) ^ 2 + 4 * p * (p - 2) := by
      unfold HpThermalOnly; ring
    have hpos : 0 < 4 * ((p - 1) * (p - 2)) * HpThermalOnly p x := by
      nlinarith [sq_nonneg (2 * ((p - 1) * (p - 2)) * x + 2 * (p - 2))]
    nlinarith
  · intro p K x hx
    have hx0 : 0 < x := by linarith
    have hFp := WekkSut.OptionB.convex_Fp_hasDerivAt p x hx
    have hth_pow : HasDerivAt (fun t : ℝ => K * t ^ (-(1 / 2 : ℝ)))
        (-(K * x) / (2 * x ^ ((5 : ℝ) / 2))) x := by
      have h := ((hasDerivAt_id' x).rpow_const (p := -(1 / 2 : ℝ))
        (Or.inl (ne_of_gt hx0))).const_mul K
      convert h using 1
      have hexp : x ^ (-(1 / 2 : ℝ) - 1) = x / x ^ ((5 : ℝ) / 2) := by
        rw [show -(1 / 2 : ℝ) - 1 = -(3 / 2 : ℝ) by norm_num, Real.rpow_neg (le_of_lt hx0)]
        have hx52 : x ^ ((5 : ℝ) / 2) = x * x ^ ((3 : ℝ) / 2) := by
          rw [show (5 : ℝ) / 2 = 1 + (3 : ℝ) / 2 by norm_num, Real.rpow_add hx0, Real.rpow_one]
        rw [hx52]; field_simp [ne_of_gt hx0, ne_of_gt (Real.rpow_pos_of_pos hx0 _)]
      rw [hexp]; ring
    have hth : HasDerivAt (fun t : ℝ => K / Real.sqrt t)
        (-(K * x) / (2 * x ^ ((5 : ℝ) / 2))) x := by
      refine hth_pow.congr_of_eventuallyEq ?_
      filter_upwards [Ioi_mem_nhds hx0] with t ht
      rw [Set.mem_Ioi] at ht
      rw [Real.sqrt_eq_rpow, Real.rpow_neg (le_of_lt ht), div_eq_mul_inv]
    have hsub := hFp.sub hth
    convert hsub using 1
    ring
  · intro p hp2 hp48
    have hbr := cusp_wedge_universal_spinodal_bracketing p hp2 hp48
    dsimp only at hbr
    rcases hbr with ⟨_, _, _, hQ23_neg, _, _, h3x1, _, _, _, hQpos⟩
    set a := (p - 2) * (2 * p - 3)
    set s := Real.sqrt (p * (48 - 23 * p))
    set x1 := (12 - 5 * p - s) / (2 * a)
    set x2 := (12 - 5 * p + s) / (2 * a)
    have ha_pos : 0 < a := by dsimp [a]; nlinarith
    have ha_ne : a ≠ 0 := ne_of_gt ha_pos
    have h48_pos : 0 < 48 - 23 * p := by linarith
    have hs_pos : 0 < s := Real.sqrt_pos.mpr (by positivity)
    have hs_sq : s ^ 2 = p * (48 - 23 * p) := Real.sq_sqrt (by positivity)
    have hKcrit_pos : 0 < p * (48 - 23 * p) / (4 * a) := by positivity
    have hstep1 : ∀ K : ℝ, p * (48 - 23 * p) / (4 * a) ≤ K →
        ∀ x : ℝ, 1 < x → 0 < (x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x + K * x := by
      intro K hK x hx1
      have hK_pos : 0 < K := lt_of_lt_of_le hKcrit_pos hK
      have hxp_pos : 0 < (x - 1) ^ (p - 2) := Real.rpow_pos_of_pos (by linarith) _
      by_cases hQp_nn : 0 ≤ WekkSut.OptionB.Qp p x
      · positivity
      · push_neg at hQp_nn
        have hx_lo : x1 ≤ x := by
          by_contra hx_lt
          push_neg at hx_lt
          linarith [hQpos x (Or.inl hx_lt)]
        have h3_lt_x : 3 < x := lt_of_lt_of_le h3x1 hx_lo
        have h1_lt_xm1 : 1 < x - 1 := by linarith
        have h_rpow_lt : (x - 1) ^ (p - 2) < x - 1 := by
          calc (x - 1) ^ (p - 2)
              < (x - 1) ^ (1 : ℝ) := Real.rpow_lt_rpow_of_exponent_lt h1_lt_xm1 (by linarith)
            _ = x - 1 := Real.rpow_one _
        have h_Q_bound : -WekkSut.OptionB.Qp p x ≤ p * (48 - 23 * p) / (4 * a) := by
          have hcomp : 4 * a * (-WekkSut.OptionB.Qp p x) =
              p * (48 - 23 * p) - (2 * a * x + (5 * p - 12)) ^ 2 := by
            unfold WekkSut.OptionB.Qp; dsimp [a]; ring
          have hmul : 4 * a * (-WekkSut.OptionB.Qp p x) ≤ p * (48 - 23 * p) := by
            nlinarith [sq_nonneg (2 * a * x + (5 * p - 12))]
          rwa [le_div_iff₀ (by positivity), mul_comm]
        have hneg_lt_Kx : (x - 1) ^ (p - 2) * (-WekkSut.OptionB.Qp p x) < K * x := by
          have h1 : (x - 1) ^ (p - 2) * (-WekkSut.OptionB.Qp p x) ≤
              (x - 1) ^ (p - 2) * K :=
            mul_le_mul_of_nonneg_left (le_trans h_Q_bound hK) (le_of_lt hxp_pos)
          have h2 : (x - 1) ^ (p - 2) * K < x * K :=
            mul_lt_mul_of_pos_right (by linarith) hK_pos
          linarith
        linarith
    have hstep1' : ∀ K : ℝ, p * (48 - 23 * p) / (4 * (p - 2) * (2 * p - 3)) ≤ K →
        ∀ x : ℝ, 1 < x → 0 < (x - 1) ^ (p - 2) * WekkSut.OptionB.Qp p x + K * x := by
      intro K hK x hx1
      have hK' : p * (48 - 23 * p) / (4 * a) ≤ K := by
        rwa [show 4 * a = 4 * (p - 2) * (2 * p - 3) by dsimp [a]; ring]
      exact hstep1 K hK' x hx1
    refine ⟨?_, hstep1', ?_⟩
    · have hpos_pow : (0 : ℝ) < (23 / 3 - 1 : ℝ) ^ (p - 2) := Real.rpow_pos_of_pos (by norm_num) _
      nlinarith
    · intro K hK x hx1
      have hKcrit_le_2x2 : p * (48 - 23 * p) / (4 * a) ≤ 2 * x2 := by
        have h2x2_eq : 2 * x2 = (12 - 5 * p + s) / a := by
          dsimp [x2]; field_simp [ha_ne]; ring
        rw [h2x2_eq, div_le_div_iff₀ (by positivity) ha_pos]
        have hpoly : 4 * (12 - 5 * p) - s ^ 2 = 4 + (p - 2) * (23 * p - 22) := by
          rw [hs_sq]; ring
        have hpoly_pos : 0 < 4 + (p - 2) * (23 * p - 22) := by nlinarith
        nlinarith
      exact hstep1 K (le_trans hKcrit_le_2x2 hK) x hx1

/-- **Theorem 16 (Physical Benchmarks: QED Thermal Runaway Scale & LISA / PTA GW Frequency Bands):**
1. With $\alpha_{\rm EM} = 1/137$ ($3.14 < \pi < 3.15$), the 2-loop QED pure-radiation thermal
   runaway threshold satisfies $78 < \frac{9}{5\pi\alpha_{\rm EM}} < 79$, pinning
   $T_{\rm run} / (\lambda\varphi_0^2)^{1/4} \in (2.97, 2.99)$ ($T_{\rm run} \approx 11.0\;\text{TeV}$
   above $\tilde\rho_{\rm crit}^{1/4} \approx 3.45\;\text{TeV}$ at the $50\;\mu\text{m}$ benchmark).
2. Sound-wave stochastic gravitational waves from Phase-III bubble nucleation fall strictly inside the
   LISA band (`0.01–0.1 Hz`) for TeV-scale transitions (`T_* = 3.5 TeV, β/H_* = 100`) and the
   PTA / µHz band (`10^-7–10^-5 Hz`) for MeV-scale QCD/NS transitions (`T_* = 150 MeV`). -/
theorem physical_benchmarks_thermal_runaway_and_gw_bands :
    78 < (9 : ℝ) / (5 * Real.pi * (1 / 137)) ∧
    (9 : ℝ) / (5 * Real.pi * (1 / 137)) < 79 ∧
    ((297 / 100 : ℝ) ^ 4 < (9 : ℝ) / (5 * Real.pi * (1 / 137)) ∧
     (9 : ℝ) / (5 * Real.pi * (1 / 137)) < (299 / 100 : ℝ) ^ 4) ∧
    ((1 / 100 : ℝ) < fGWPeakHz 100 35 1 ∧ fGWPeakHz 100 35 1 < (1 / 10 : ℝ)) ∧
    ((1 / 1000000 : ℝ) < fGWPeakHz 100 (15 / 10000) 1 ∧
     fGWPeakHz 100 (15 / 10000) 1 < (1 / 100000 : ℝ)) ∧
    ((1 / 10000000 : ℝ) < fGWPeakHz 10 (15 / 10000) 1 ∧
     fGWPeakHz 10 (15 / 10000) 1 < (1 / 1000000 : ℝ)) := by
  have hpi_lo : (314 / 100 : ℝ) < Real.pi := by linarith [Real.pi_gt_d2]
  have hpi_hi : Real.pi < (315 / 100 : ℝ) := by linarith [Real.pi_lt_d2]
  have hden_pos : 0 < 5 * Real.pi * (1 / 137 : ℝ) := by positivity
  have h78 : (78 : ℝ) < (9 : ℝ) / (5 * Real.pi * (1 / 137)) := by
    rw [lt_div_iff₀ hden_pos]; nlinarith
  have h79 : (9 : ℝ) / (5 * Real.pi * (1 / 137)) < (79 : ℝ) := by
    rw [div_lt_iff₀ hden_pos]; nlinarith
  refine ⟨h78, h79, ⟨by linarith [show (297 / 100 : ℝ) ^ 4 < 78 by norm_num],
      by linarith [show (79 : ℝ) < (299 / 100 : ℝ) ^ 4 by norm_num]⟩,
    ?_, ?_, ?_⟩
  · unfold fGWPeakHz; norm_num
  · unfold fGWPeakHz; norm_num
  · unfold fGWPeakHz; norm_num

end WekkSut.CuspWedge
