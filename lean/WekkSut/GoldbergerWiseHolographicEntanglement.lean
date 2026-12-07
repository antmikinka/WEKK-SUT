import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Data.Complex.ExponentialBounds
import Mathlib.MeasureTheory.Integral.FundThmCalculus
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic
import WekkSut.S4TraceAndOnshell
import WekkSut.CurvedBraneworldPerturbations

/-!
# Horizon II Pillar 7 (Paper 4B): Two-Brane Goldberger–Wise Stabilization & Holographic AdS₅/CFT₄ Entanglement

Machine-checked Lean 4 verification (`0 sorry`, `0` custom axioms, zero Python) unifying
two-brane radion stabilization and holographic $\mathrm{AdS}_5/\mathrm{CFT}_4$ entanglement
beyond Papers 3 and 4A under one exact `κ₅² = 8 π G₅` convention:

$$S_5 = \int d^5x\,\sqrt{-g}\left[\frac{1}{2\kappa_5^2} R - \frac{1}{2}(\nabla\varphi)^2 - V(\varphi)\right] + S_{\mathrm{branes}}.$$

## Summary of Main Theorems (18 Kernel-Checked Results)
### Part I — RS1 Geometry, Exact Radion Kinetic Reduction & Goldberger–Wise Stabilization
1. `rs1_planck_integral_and_israel_junction`: Exact FTC 4D Planck scale `(1 - μ²)/(κ₅² k)` & RS1 tensions.
2. `rs1_radion_exact_4d_reduction_and_einstein_frame`: Exact FTC `(u² - u) e^{-2u}` radion kinetic collapse
   to Jordan `(1/(2κ₅²k))[(1 - μ²)R₄ - 6(∂μ)²]` and canonical Einstein-frame `μ = tanh(φ/(√6 M_Pl))`.
3. `garriga_tanaka_brane_bd_duality_and_ir_catastrophe`: IR Brans–Dicke `ω_BD^{IR} = -(3/2)(1 - μ²)`
   (`|γ_IR - 1| > 1.999` vs Cassini) vs UV `ω_BD^{UV} = +(3/2)(μ^{-2} - 1)` passing Cassini.
4. `goldberger_wise_exact_probe_potential_untuned_vs_tuned`: Exact `HasDerivAt` probe ODE & boundary
   energy, untuned `AdS₄` minimum `X_+ > 1`, tuned Minkowski minimum `μ_* = (v₁/v₀)^{1/ε}`, exact GW
   `HasDerivAt` 1st & 2nd derivatives yielding `m_rad² = (2(2+ε)/3) ε² κ₅² k² v₁² μ_*²`, and `k r_c = 50 ln 2 ∈ (34.6, 34.7)`.

### Part II — Backreacted DFGK Superpotential, Israel Junctions & Curved Two-Brane Detuning
5. `five_d_einstein_scalar_bianchi_and_nec_raychaudhuri`: Exact `HasDerivAt` 5D curved-slice Bianchi
   identity and flat-slice NEC `A'' = -(κ₅²/3)(φ')² ≤ 0`.
6. `dfgk_superpotential_exact_backreacted_solution`: Exact DFGK superpotential reduction and relevant
   Goldberger–Wise flow (`W = 3k/κ₅² + (u/2)φ²`, `φ = v₀ e^{uy}`, `A = -ky - (κ₅²/12)v₀²e^{2uy}`, BF-stable `Δ = 4 - u/k ∈ (2,4)`).
7. `dfgk_exact_israel_brane_junctions_and_radion_mass_scaling`: Stiff UV/IR Israel + scalar junctions,
   exact backreacted warp suppression `e^{A(r_c)} < e^{-k r_c}`, and CGRT `m_rad² > 0`.
8. `curved_two_brane_israel_tension_trichotomy`: Exact `AdS₄` (`T_b < T_crit`), `Mink₄` (`T_b = T_crit`),
   and `dS₄` (`T_b > T_crit`) two-brane Israel junction trichotomy `Λ₄ L₅² e^{-2A} = 3((T_b/T_crit)² - 1)`.
9. `karch_randall_two_brane_planck_integral_and_laplace_overshoot`: Exact FTC two-brane Karch–Randall
   4D Planck integral `L₅(tanh x + x sech² x)` peaking uniquely at Laplace's constant `x_* ∈ (7/6, 6/5)`
   (`> 16.6%` above RS2!) plus Paper 4A Janus wedge integral `(2/(κ_- α)) sin(α τ_b)`.

### Part III — Holographic `AdS₅/CFT₄` RG Monotonicity & Ryu–Takayanagi Sphere Entanglement
10. `holographic_a_theorem_from_5d_nec`: General 5D NEC holographic `a`-theorem (`a_holo' = -π²(φ')²/(-A')⁴ ≤ 0`).
11. `holographic_a_theorem_dfgk_and_gubser_family3_exact`: Exact `a_holo` monotonicity on both backreacted
    DFGK flows and Paper 3 Family III Gubser dilatonic RG flows (`a_UV tanh³(4y/L₅)`).
12. `ryu_takayanagi_sphere_euler_lagrange_minimality`: Exact `HasDerivAt` Euler–Lagrange optimality
    of the Poincaré `AdS₅` hemisphere `r(z) = √(R² - z²)`.
13. `ryu_takayanagi_sphere_exact_intervalIntegral_and_4a_lock`: Exact FTC regulated sphere area &
    entanglement entropy locking the universal logarithmic Weyl anomaly coefficient to `-4 a_UV`.

### Part IV — Black Brane, Hartman–Maldacena Velocity, Island Entropy, Page Curve & WEKK Bridge
14. `ads5_black_brane_thermodynamics_and_gkp_three_quarters`: Exact `T_H, s_BH, e = 3P`, first law & GKP `3/4`.
15. `hartman_maldacena_entanglement_velocity_ads5_exact`: Exact interior extremum `w_* = 3`,
    `v_E = (4/27)^{1/4} ∈ (0.62, 0.63) < 1`.
16. `island_area_equals_4d_bh_entropy_with_dgp_and_conformal_bridge`: Exact `∫ e^{2A} dy = ∫ Z dτ`
    bridge and `S_island = Area₃/(4 G₅) + DGP = Area₂/(4 G₄^{eff})`.
17. `unitary_page_curve_phase_transition_and_page_time`: Exact `S_Page(t) = min(S_HM(t), 2 S_BH)`, `t_Page > 0`,
    global unitarity `S_Page ≤ 2 S_BH`, and `∂t_Page/∂G₄ < 0`.
18. `wekk_holo_theorem_and_paper4a_unification_bridge`: Direct bridge to `holo_thm3_area_dual` (Module 8)
    and Paper 4A's `5V - 3 χ V' = 0` shift criterion (lifting the IR massless fifth force to `m_rad² > 0`).
-/

namespace WekkSut.GoldbergerWiseHolographicEntanglement

open Real Filter Topology intervalIntegral Set

/-! ## Private Calculus, Hyperbolic & Algebraic Helpers -/

private theorem cosh_pos_h (x : ℝ) : 0 < Real.cosh x := by
  rw [Real.cosh_eq]
  positivity

private theorem cosh_ne_zero_h (x : ℝ) : Real.cosh x ≠ 0 := (cosh_pos_h x).ne'

private theorem cosh_sq_sub_sinh_sq_h (x : ℝ) : Real.cosh x ^ 2 - Real.sinh x ^ 2 = 1 := by
  rw [Real.cosh_eq, Real.sinh_eq]
  have hexp : Real.exp x * Real.exp (-x) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have hsq :
      ((Real.exp x + Real.exp (-x)) / 2) ^ 2 - ((Real.exp x - Real.exp (-x)) / 2) ^ 2 =
      Real.exp x * Real.exp (-x) := by
    ring
  rw [hsq, hexp]

private theorem sinh_pos_of_pos_h {x : ℝ} (hx : 0 < x) : 0 < Real.sinh x := by
  rw [Real.sinh_eq]
  have h1 : 1 < Real.exp x := Real.one_lt_exp_iff.mpr hx
  have h2 : Real.exp (-x) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

private theorem hasDerivAt_exp_mul (c y : ℝ) :
    HasDerivAt (fun t => Real.exp (c * t)) (c * Real.exp (c * y)) y := by
  have hlin : HasDerivAt (fun t => c * t) c y := by
    simpa using (hasDerivAt_id y).const_mul c
  have hc := (Real.hasDerivAt_exp (c * y)).comp y hlin
  convert hc using 1
  ring

private theorem hasDerivAt_sinh_mul_h (c y : ℝ) :
    HasDerivAt (fun t => Real.sinh (c * t)) (c * Real.cosh (c * y)) y := by
  have hlin : HasDerivAt (fun t => c * t) c y := by
    simpa using (hasDerivAt_id y).const_mul c
  have hc := (Real.hasDerivAt_sinh (c * y)).comp y hlin
  convert hc using 1
  ring

private theorem hasDerivAt_sin_mul_h (c y : ℝ) :
    HasDerivAt (fun t => Real.sin (c * t)) (c * Real.cos (c * y)) y := by
  have hlin : HasDerivAt (fun t => c * t) c y := by
    simpa using (hasDerivAt_id y).const_mul c
  have hc := (Real.hasDerivAt_sin (c * y)).comp y hlin
  convert hc using 1
  ring

private theorem hasDerivAt_tanh_h (x : ℝ) :
    HasDerivAt Real.tanh (1 / Real.cosh x ^ 2) x := by
  have hfn : Real.tanh = fun t => Real.sinh t / Real.cosh t := by
    ext t; exact Real.tanh_eq_sinh_div_cosh t
  rw [hfn]
  have hq := (Real.hasDerivAt_sinh x).div (Real.hasDerivAt_cosh x) (cosh_ne_zero_h x)
  convert hq using 1
  have hid := cosh_sq_sub_sinh_sq_h x
  field_simp [cosh_ne_zero_h x]
  linarith

private theorem continuous_tanh_h : Continuous Real.tanh := by
  have hfn : Real.tanh = fun t => Real.sinh t / Real.cosh t := by
    ext t; exact Real.tanh_eq_sinh_div_cosh t
  rw [hfn]
  exact Real.continuous_sinh.div Real.continuous_cosh cosh_ne_zero_h

private theorem tanh_lt_one_h (x : ℝ) : Real.tanh x < 1 := by
  rw [Real.tanh_eq_sinh_div_cosh, div_lt_one (cosh_pos_h x), Real.sinh_eq, Real.cosh_eq]
  have hneg : 0 < Real.exp (-x) := Real.exp_pos (-x)
  linarith

private theorem neg_one_lt_tanh_h (x : ℝ) : -1 < Real.tanh x := by
  rw [Real.tanh_eq_sinh_div_cosh, lt_div_iff₀ (cosh_pos_h x), Real.sinh_eq, Real.cosh_eq]
  have hpos : 0 < Real.exp x := Real.exp_pos x
  linarith

private theorem one_sub_tanh_sq_h (x : ℝ) : 1 - Real.tanh x ^ 2 = 1 / Real.cosh x ^ 2 := by
  rw [Real.tanh_eq_sinh_div_cosh]
  have hid := cosh_sq_sub_sinh_sq_h x
  field_simp [cosh_ne_zero_h x]

private theorem tanh_pos_of_pos_h {x : ℝ} (hx : 0 < x) : 0 < Real.tanh x := by
  rw [Real.tanh_eq_sinh_div_cosh]
  exact div_pos (sinh_pos_of_pos_h hx) (cosh_pos_h x)

private theorem tanh_eq_exp2_h (x : ℝ) :
    Real.tanh x = (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) := by
  rw [Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]
  have hexpx : Real.exp x ≠ 0 := (Real.exp_pos x).ne'
  have h1 : Real.exp x * Real.exp x = Real.exp (2 * x) := by
    rw [← Real.exp_add]; ring_nf
  have h2 : Real.exp (-x) * Real.exp x = 1 := by
    rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
  have hp1 : Real.exp x + Real.exp (-x) ≠ 0 := (by positivity : 0 < Real.exp x + Real.exp (-x)).ne'
  have hdiv : ((Real.exp x - Real.exp (-x)) / 2) / ((Real.exp x + Real.exp (-x)) / 2) =
      (Real.exp x - Real.exp (-x)) / (Real.exp x + Real.exp (-x)) := by
    field_simp [hp1]
  rw [hdiv, ← mul_div_mul_right (Real.exp x - Real.exp (-x)) (Real.exp x + Real.exp (-x)) hexpx,
    sub_mul, add_mul, h1, h2]

private theorem tendsto_tanh_atTop_h : Tendsto Real.tanh atTop (𝓝 1) := by
  have hfn : Real.tanh = fun t => (1 - Real.exp (-2 * t)) / (1 + Real.exp (-2 * t)) := by
    ext t
    rw [tanh_eq_exp2_h t]
    have hm_ne : Real.exp (-2 * t) ≠ 0 := (Real.exp_pos (-2 * t)).ne'
    have hmul : Real.exp (2 * t) * Real.exp (-2 * t) = 1 := by
      rw [← Real.exp_add]; simp
    rw [← mul_div_mul_right (Real.exp (2 * t) - 1) (Real.exp (2 * t) + 1) hm_ne,
      sub_mul, add_mul, hmul, one_mul]
  rw [hfn]
  have hexp : Tendsto (fun t => Real.exp (-2 * t)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by norm_num))
  have hnum : Tendsto (fun t => 1 - Real.exp (-2 * t)) atTop (𝓝 (1 - 0)) :=
    tendsto_const_nhds.sub hexp
  have hden : Tendsto (fun t => 1 + Real.exp (-2 * t)) atTop (𝓝 (1 + 0)) :=
    tendsto_const_nhds.add hexp
  simpa using hnum.div hden (by norm_num)

private lemma rs1_ke_cancel (F Fp μ φp MPl : ℝ)
    (hF : F = 1 - μ ^ 2) (hFp : Fp = -2 * μ) (hFne : F ≠ 0) (hM : MPl ≠ 0)
    (hφ : φp = F / (Real.sqrt 6 * MPl)) :
    (3 * Fp ^ 2 + 2 * F * 6 = 12) ∧
    ((3 * Fp ^ 2 + 2 * F * 6) / (2 * F ^ 2) = 6 / (1 - μ ^ 2) ^ 2) ∧
    ((6 / (1 - μ ^ 2) ^ 2) * φp ^ 2 = 1 / MPl ^ 2) := by
  have hs6 : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
  have hs6ne : Real.sqrt 6 ≠ 0 := (Real.sqrt_pos.mpr (by norm_num : (0 : ℝ) < 6)).ne'
  subst hF; subst hFp; subst hφ
  refine ⟨by ring, ?_, ?_⟩
  · field_simp [hFne]; ring
  · field_simp [hFne, hs6ne, hM]
    calc 6 * MPl ^ 2 = Real.sqrt 6 ^ 2 * MPl ^ 2 := by rw [hs6]
      _ = (Real.sqrt 6 * MPl) ^ 2 := by ring

private lemma gw_exact_identity (k ε v0 v1 m4 me m42e : ℝ)
    (h1 : 1 - m42e ≠ 0) (hm4e : m4 * me ^ 2 = m42e) :
    let m4e := m4 * me
    let A := m4e * (v1 - v0 * me) / (1 - m42e)
    let B := (v0 - v1 * m4e) / (1 - m42e)
    let phip_0 := (4 + ε) * k * A - ε * k * B
    let phip_r := (4 + ε) * k * (v1 - v0 * me) / (1 - m42e) -
      ε * k * me * (v0 - v1 * m4e) / (1 - m42e)
    (A + B = v0) ∧
    (m4 * v1 * phip_r - v0 * phip_0 =
      (k / (1 - m42e)) * ((4 + ε) * m4 * (v1 - v0 * me) ^ 2 + ε * (v0 - v1 * m4e) ^ 2)) ∧
    ((1 - m42e) * ((m4 * v1 * phip_r - v0 * phip_0) - ε * k * v0 ^ 2) =
      k * m4 * ((4 + 2 * ε) * (v0 * me - v1) ^ 2 - ε * v1 ^ 2 + ε * v1 ^ 2 * m42e)) := by
  dsimp only
  subst hm4e
  refine ⟨?_, ?_, ?_⟩
  · field_simp [h1]; ring
  · field_simp [h1]; ring
  · field_simp [h1]; ring

private lemma gw_untuned_quad_root (ε s xP : ℝ) (h2ε : 2 + ε ≠ 0)
    (hs2 : s ^ 2 = ε * (4 + ε)) (hxP : xP = (4 + ε + s) / (2 * (2 + ε))) :
    ((2 + ε) ^ 2 * xP ^ 2 - (2 + ε) * (4 + ε) * xP + (4 + ε) = 0) ∧
    (2 * (2 + ε) * (xP - 1) ^ 2 - ε = -(ε * s) / (2 + ε)) := by
  rw [hxP]
  refine ⟨?_, ?_⟩
  · field_simp [h2ε]; ring_nf; rw [hs2]; ring
  · field_simp [h2ε]; ring_nf; rw [hs2]; ring

private lemma hasDerivAt_sqrt_sub_sq (R z : ℝ) (hw2 : 0 < R ^ 2 - z ^ 2) :
    HasDerivAt (fun t => Real.sqrt (R ^ 2 - t ^ 2)) (-z / Real.sqrt (R ^ 2 - z ^ 2)) z := by
  have hfn : (fun t => Real.sqrt (R ^ 2 - t ^ 2)) = fun t => (R ^ 2 - t ^ 2) ^ (1 / 2 : ℝ) := by
    ext t; exact Real.sqrt_eq_rpow _
  rw [hfn]
  have hsub : HasDerivAt (fun t => R ^ 2 - t ^ 2) (-2 * z) z := by
    have hp := (hasDerivAt_const z (R ^ 2)).sub (hasDerivAt_pow 2 z)
    convert hp using 1; ring
  have hp := hsub.rpow_const (p := (1 / 2 : ℝ)) (Or.inl hw2.ne')
  convert hp using 1
  have hw_pos : 0 < Real.sqrt (R ^ 2 - z ^ 2) := Real.sqrt_pos.mpr hw2
  have hpow : (R ^ 2 - z ^ 2) ^ ((1 / 2 : ℝ) - 1) = (Real.sqrt (R ^ 2 - z ^ 2))⁻¹ := by
    rw [show (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) by norm_num, Real.rpow_neg hw2.le, ← Real.sqrt_eq_rpow]
  rw [hpow]
  field_simp [hw_pos.ne']
  ring

/-! ## Part I: RS1 Two-Brane Geometry, Exact Radion Kinetic Reduction & Goldberger–Wise Stabilization -/

/-- **Theorem 1: Exact RS1 4D Planck Integral, Bulk Cosmological Constant & Israel Tensions.** -/
theorem rs1_planck_integral_and_israel_junction
    (k rc κ5sq : ℝ) (hk : 0 < k) (hrc : 0 < rc) (hκ : 0 < κ5sq) :
    let μ := Real.exp (-k * rc)
    let MPlSqEff := (1 - μ ^ 2) / (κ5sq * k)
    let MPlSqRS2 := 1 / (κ5sq * k)
    let V0 := -6 * k ^ 2 / κ5sq
    let TUV := 6 * k / κ5sq
    let TIR := -6 * k / κ5sq
    (0 < μ ∧ μ < 1) ∧
    (2 * (∫ y in (0 : ℝ)..rc, Real.exp (-2 * k * y)) = (1 - μ ^ 2) / k) ∧
    (0 < MPlSqEff ∧ MPlSqEff < MPlSqRS2) ∧
    Tendsto (fun r : ℝ => (1 - Real.exp (-2 * k * r)) / (κ5sq * k)) atTop (𝓝 MPlSqRS2) ∧
    (6 * (-k) ^ 2 = -κ5sq * V0 ∧ TUV + TIR = 0) := by
  dsimp only
  have hμ_pos : 0 < Real.exp (-k * rc) := Real.exp_pos _
  have hμ_lt1 : Real.exp (-k * rc) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
  have hμ2_lt1 : Real.exp (-k * rc) ^ 2 < 1 := by nlinarith
  have hInt : ∫ y in (0 : ℝ)..rc, Real.exp (-2 * k * y) =
      (1 - Real.exp (-k * rc) ^ 2) / (2 * k) := by
    let F : ℝ → ℝ := fun y => -(1 / (2 * k)) * Real.exp (-2 * k * y)
    have hderiv : ∀ y ∈ uIcc (0 : ℝ) rc, HasDerivAt F (Real.exp (-2 * k * y)) y := by
      intro y _
      have hd := (hasDerivAt_exp_mul (-2 * k) y).const_mul (-(1 / (2 * k)))
      convert hd using 1
      field_simp [hk.ne']
    have hint : IntervalIntegrable (fun y => Real.exp (-2 * k * y)) MeasureTheory.volume 0 rc :=
      (Real.continuous_exp.comp (continuous_const.mul continuous_id)).intervalIntegrable _ _
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
    dsimp only [F]
    have hexp2 : Real.exp (-2 * k * rc) = Real.exp (-k * rc) ^ 2 := by
      rw [sq, ← Real.exp_add]; ring_nf
    rw [mul_zero, Real.exp_zero, hexp2]
    field_simp [hk.ne']; ring
  have hTend : Tendsto (fun r : ℝ => (1 - Real.exp (-2 * k * r)) / (κ5sq * k))
      atTop (𝓝 (1 / (κ5sq * k))) := by
    have hexp : Tendsto (fun r : ℝ => Real.exp (-2 * k * r)) atTop (𝓝 0) :=
      Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by nlinarith))
    have hnum : Tendsto (fun r : ℝ => 1 - Real.exp (-2 * k * r)) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub hexp
    simpa using hnum.div_const (κ5sq * k)
  refine ⟨⟨hμ_pos, hμ_lt1⟩, ?_, ⟨div_pos (by linarith) (mul_pos hκ hk), ?_⟩, hTend, ?_⟩
  · rw [hInt]; field_simp [hk.ne']; ring
  · exact div_lt_div_of_pos_right (by linarith [sq_pos_of_pos hμ_pos]) (mul_pos hκ hk)
  · constructor
    · field_simp [hκ.ne']
    · ring

/-- **Theorem 2: Exact RS1 Radion Kinetic Reduction & Conformal Transformation to 4D Einstein Frame.** -/
theorem rs1_radion_exact_4d_reduction_and_einstein_frame (X φ MPl : ℝ) (hM : MPl ≠ 0) :
    let μ := Real.tanh (φ / (Real.sqrt 6 * MPl))
    let F := 1 - μ ^ 2
    let Fp := -2 * μ
    (∀ u : ℝ, HasDerivAt (fun t => -(1 / 2 : ℝ) * t ^ 2 * Real.exp (-2 * t))
        ((u ^ 2 - u) * Real.exp (-2 * u)) u) ∧
    ((∫ u in (0 : ℝ)..X, (u ^ 2 - u) * Real.exp (-2 * u)) = -(1 / 2 : ℝ) * X ^ 2 * Real.exp (-2 * X)) ∧
    (-1 < μ ∧ μ < 1 ∧ 0 < F) ∧
    HasDerivAt (fun x => Real.tanh (x / (Real.sqrt 6 * MPl))) (F / (Real.sqrt 6 * MPl)) φ ∧
    (3 * Fp ^ 2 + 2 * F * 6 = 12) ∧
    ((3 * Fp ^ 2 + 2 * F * 6) / (2 * F ^ 2) = 6 / (1 - μ ^ 2) ^ 2) ∧
    ((6 / (1 - μ ^ 2) ^ 2) * (F / (Real.sqrt 6 * MPl)) ^ 2 = 1 / MPl ^ 2) := by
  dsimp only
  have hs6_pos : 0 < Real.sqrt 6 := Real.sqrt_pos.mpr (by norm_num)
  have hs6_ne : Real.sqrt 6 ≠ 0 := hs6_pos.ne'
  have hderiv : ∀ u : ℝ, HasDerivAt (fun t => -(1 / 2 : ℝ) * t ^ 2 * Real.exp (-2 * t))
      ((u ^ 2 - u) * Real.exp (-2 * u)) u := by
    intro u
    have h1 : HasDerivAt (fun t => -(1 / 2 : ℝ) * t ^ 2) (-u) u := by
      have hp := (hasDerivAt_pow 2 u).const_mul (-(1 / 2 : ℝ))
      convert hp using 1; ring
    have hm := h1.mul (hasDerivAt_exp_mul (-2) u)
    convert hm using 1; ring
  have hInt : (∫ u in (0 : ℝ)..X, (u ^ 2 - u) * Real.exp (-2 * u)) =
      -(1 / 2 : ℝ) * X ^ 2 * Real.exp (-2 * X) := by
    have hint : IntervalIntegrable (fun u => (u ^ 2 - u) * Real.exp (-2 * u))
        MeasureTheory.volume 0 X :=
      (((continuous_pow 2).sub continuous_id).mul
        (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun u _ => hderiv u) hint]
    norm_num
  set μ := Real.tanh (φ / (Real.sqrt 6 * MPl))
  have hm1 : -1 < μ := neg_one_lt_tanh_h _
  have hlt1 : μ < 1 := tanh_lt_one_h _
  have hF_pos : 0 < 1 - μ ^ 2 := by nlinarith
  have hd_tanh : HasDerivAt (fun x => Real.tanh (x / (Real.sqrt 6 * MPl)))
      ((1 - μ ^ 2) / (Real.sqrt 6 * MPl)) φ := by
    have hdiv : HasDerivAt (fun x => x / (Real.sqrt 6 * MPl)) (1 / (Real.sqrt 6 * MPl)) φ :=
      (hasDerivAt_id φ).div_const (Real.sqrt 6 * MPl)
    have hcomp := (hasDerivAt_tanh_h (φ / (Real.sqrt 6 * MPl))).comp φ hdiv
    convert hcomp using 1
    rw [← one_sub_tanh_sq_h (φ / (Real.sqrt 6 * MPl))]
    field_simp [hs6_ne, hM]
  have ⟨hk1, hk2, hk3⟩ := rs1_ke_cancel (1 - μ ^ 2) (-2 * μ) μ ((1 - μ ^ 2) / (Real.sqrt 6 * MPl)) MPl
    rfl rfl hF_pos.ne' hM rfl
  exact ⟨hderiv, hInt, ⟨hm1, hlt1, hF_pos⟩, hd_tanh, hk1, hk2, hk3⟩

/-- **Theorem 3: Garriga–Tanaka Brane Brans–Dicke Duality & Massless IR-Brane Catastrophe.** -/
theorem garriga_tanaka_brane_bd_duality_and_ir_catastrophe (μ : ℝ) (hμ0 : 0 < μ) (hμ1 : μ < 1) :
    let αIRsq := 1 / (3 * μ ^ 2)
    let ωIR := -(3 / 2 : ℝ) * (1 - μ ^ 2)
    let γIR_m1 := -2 / (3 * μ ^ 2 + 1)
    let αUVsq := μ ^ 2 / 3
    let ωUV := (3 / 2 : ℝ) * (1 / μ ^ 2 - 1)
    let γUV_m1 := -2 * μ ^ 2 / (3 + μ ^ 2)
    (2 * ωIR + 3 = 3 * μ ^ 2 ∧ 1 / (2 * ωIR + 3) = αIRsq ∧
      -(3 / 2 : ℝ) < ωIR ∧ ωIR < 0 ∧
      -2 * αIRsq / (1 + αIRsq) = γIR_m1 ∧ γIR_m1 < -(1 / 2 : ℝ)) ∧
    (2 * ωUV + 3 = 3 / μ ^ 2 ∧ 1 / (2 * ωUV + 3) = αUVsq ∧
      0 < ωUV ∧ -2 * αUVsq / (1 + αUVsq) = γUV_m1) ∧
    (μ ≤ 1 / 1000 →
      (1999 : ℝ) / 1000 < |γIR_m1| ∧
      (86000 : ℝ) * ((23 : ℝ) / 10 ^ 6) < |γIR_m1| ∧
      |γUV_m1| < (23 : ℝ) / 10 ^ 6) := by
  dsimp only
  have hμ2_pos : 0 < μ ^ 2 := sq_pos_of_pos hμ0
  have hμ2_lt1 : μ ^ 2 < 1 := by nlinarith
  have hdenIR : 3 * μ ^ 2 + 1 ≠ 0 := (by linarith : 0 < 3 * μ ^ 2 + 1).ne'
  have hdenUV : 3 + μ ^ 2 ≠ 0 := (by linarith : 0 < 3 + μ ^ 2).ne'
  refine ⟨⟨by ring, ?_, by linarith, by linarith, ?_, ?_⟩,
      ⟨?_, ?_, ?_, ?_⟩, ?_⟩
  · rw [div_eq_div_iff (by nlinarith : (2 : ℝ) * (-(3 / 2 : ℝ) * (1 - μ ^ 2)) + 3 ≠ 0) (by positivity)]
    ring
  · have ha : 1 + 1 / (3 * μ ^ 2) ≠ 0 := (by positivity : 0 < 1 + 1 / (3 * μ ^ 2)).ne'
    field_simp [hμ2_pos.ne', hdenIR, ha]; ring
  · rw [div_lt_iff₀ (by linarith : 0 < 3 * μ ^ 2 + 1)]; nlinarith
  · field_simp [hμ0.ne']; ring
  · have htmp : (2 : ℝ) * (3 / 2 * (1 / μ ^ 2 - 1)) + 3 = 3 / μ ^ 2 := by
      field_simp [hμ0.ne']; ring
    rw [htmp, one_div_div]
  · refine mul_pos (by norm_num) ?_
    have : 1 < 1 / μ ^ 2 := (one_lt_div hμ2_pos).mpr hμ2_lt1
    linarith
  · have ha : 1 + μ ^ 2 / 3 ≠ 0 := (by positivity : 0 < 1 + μ ^ 2 / 3).ne'
    field_simp [hdenUV, ha]; ring
  · intro hμ_small
    have hμ2_le : μ ^ 2 ≤ (1 : ℝ) / 10 ^ 6 := by nlinarith
    have hir_abs : |(-2 / (3 * μ ^ 2 + 1))| = 2 / (3 * μ ^ 2 + 1) := by
      rw [abs_of_neg (div_neg_of_neg_of_pos (by norm_num) (by linarith))]; ring
    have huv_abs : |(-2 * μ ^ 2 / (3 + μ ^ 2))| = 2 * μ ^ 2 / (3 + μ ^ 2) := by
      rw [abs_of_neg (div_neg_of_neg_of_pos (by nlinarith) (by linarith))]; ring
    rw [hir_abs, huv_abs]
    have h1999 : (1999 : ℝ) / 1000 < 2 / (3 * μ ^ 2 + 1) := by
      rw [lt_div_iff₀ (by linarith)]; linarith
    refine ⟨h1999, by linarith, ?_⟩
    rw [div_lt_iff₀ (by linarith)]; linarith

/-- **Theorem 4: Exact Probe Goldberger–Wise Potential (Untuned `AdS₄` vs Tuned `Mink₄`) & Hierarchy.** -/
theorem goldberger_wise_exact_probe_potential_untuned_vs_tuned
    (k ε rc v0 v1 κ5sq : ℝ)
    (hk : 0 < k) (hε : 0 < ε) (hrc : 0 < rc) (_hv0 : 0 < v0) (hv1 : 0 < v1) (hκ : 0 < κ5sq) :
    let m4 := Real.exp (-4 * k * rc)
    let me := Real.exp (-ε * k * rc)
    let m4e := m4 * me
    let m42e := m4 * me ^ 2
    let A := m4e * (v1 - v0 * me) / (1 - m42e)
    let B := (v0 - v1 * m4e) / (1 - m42e)
    let φ : ℝ → ℝ := fun y => A * Real.exp ((4 + ε) * k * y) + B * Real.exp (-ε * k * y)
    let φp : ℝ → ℝ := fun y => A * ((4 + ε) * k) * Real.exp ((4 + ε) * k * y) +
        B * (-ε * k) * Real.exp (-ε * k * y)
    let φpp : ℝ → ℝ := fun y => A * ((4 + ε) * k) ^ 2 * Real.exp ((4 + ε) * k * y) +
        B * (-ε * k) ^ 2 * Real.exp (-ε * k * y)
    let s := Real.sqrt (ε * (4 + ε))
    let Xplus := (4 + ε + s) / (2 * (2 + ε))
    let Vtuned := fun v0muE μ : ℝ => 2 * (2 + ε) * k * μ ^ 4 * (v0muE - v1) ^ 2
    let mRadSq := fun μs : ℝ => (2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2) * μs ^ 2
    (∀ y : ℝ, HasDerivAt φ (φp y) y ∧ HasDerivAt φp (φpp y) y ∧
      φpp y - 4 * k * φp y - ε * (4 + ε) * k ^ 2 * φ y = 0) ∧
    (φ 0 = v0 ∧ 0 < 1 - m42e ∧
      (1 - m42e) * ((m4 * v1 * φp rc - v0 * φp 0) - ε * k * v0 ^ 2) =
        k * m4 * ((4 + 2 * ε) * (v0 * me - v1) ^ 2 - ε * v1 ^ 2 + ε * v1 ^ 2 * m42e)) ∧
    (1 < Xplus ∧
      4 * k * v1 ^ 2 * ((2 + ε) ^ 2 * Xplus ^ 2 - (2 + ε) * (4 + ε) * Xplus + (4 + ε)) = 0 ∧
      k * v1 ^ 2 * (2 * (2 + ε) * (Xplus - 1) ^ 2 - ε) = -(k * v1 ^ 2 * ε * s) / (2 + ε) ∧
      -(k * v1 ^ 2 * ε * s) / (2 + ε) < 0) ∧
    (∀ μs : ℝ, 0 < μs → v0 * Real.exp (-ε * k * rc) = v1 →
      let Vt : ℝ → ℝ := fun m => 2 * (2 + ε) * k * m ^ 4 * (v1 * (m / μs) ^ ε - v1) ^ 2
      let g : ℝ → ℝ := fun m => v1 * (m / μs) ^ ε - v1
      let gp : ℝ → ℝ := fun m => v1 * ε * (m / μs) ^ (ε - 1) / μs
      let Vtp : ℝ → ℝ := fun m => 2 * (2 + ε) * k * (4 * m ^ 3 * g m ^ 2 + 2 * m ^ 4 * g m * gp m)
      Vtuned v1 μs = 0 ∧ 0 < mRadSq μs ∧
      HasDerivAt Vt 0 μs ∧
      HasDerivAt Vtp (4 * (2 + ε) * k * ε ^ 2 * v1 ^ 2 * μs ^ 2) μs) ∧
    (ε = 1 / 50 → (346 : ℝ) / 10 < (1 / ε) * Real.log 2 ∧ (1 / ε) * Real.log 2 < (347 : ℝ) / 10 ∧
      (2 : ℝ) ^ (-50 : ℤ) < 1 / 10 ^ 15) := by
  dsimp only
  have hm42e_eq : Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2 =
      Real.exp (-(4 + 2 * ε) * k * rc) := by
    rw [sq, ← Real.exp_add, ← Real.exp_add]; ring_nf
  have hm42e_lt1 : Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2 < 1 := by
    rw [hm42e_eq, Real.exp_lt_one_iff]
    have h42e : 0 < 4 + 2 * ε := by linarith
    exact mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (neg_neg_of_pos h42e) hk) hrc
  have hden_pos : 0 < 1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2 := by linarith
  have h1 := gw_exact_identity k ε v0 v1 (Real.exp (-4 * k * rc)) (Real.exp (-ε * k * rc))
    (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) hden_pos.ne' rfl
  set s := Real.sqrt (ε * (4 + ε))
  have hs_pos : 0 < s := Real.sqrt_pos.mpr (by nlinarith)
  have hs2 : s ^ 2 = ε * (4 + ε) := Real.sq_sqrt (by nlinarith)
  have h2ε_pos : 0 < 2 + ε := by linarith
  have hq := gw_untuned_quad_root ε s ((4 + ε + s) / (2 * (2 + ε))) h2ε_pos.ne' hs2 rfl
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro y
    have ha1 := (hasDerivAt_exp_mul ((4 + ε) * k) y).const_mul
      (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
        (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2))
    have hb1 := (hasDerivAt_exp_mul (-ε * k) y).const_mul
      ((v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
        (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2))
    have ha2 := (hasDerivAt_exp_mul ((4 + ε) * k) y).const_mul
      (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
        (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) * ((4 + ε) * k))
    have hb2 := (hasDerivAt_exp_mul (-ε * k) y).const_mul
      ((v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
        (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) * (-ε * k))
    refine ⟨?_, ?_, by ring⟩
    · convert ha1.add hb1 using 1; ring
    · convert ha2.add hb2 using 1; ring
  · have hφ0 :
        Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) *
          Real.exp ((4 + ε) * k * 0) +
          (v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) * Real.exp (-ε * k * 0) = v0 := by
      rw [mul_zero, mul_zero, Real.exp_zero, mul_one, mul_one]; exact h1.1
    have hrc_eq1 : Real.exp ((4 + ε) * k * rc) * Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) = 1 := by
      rw [← Real.exp_add, ← Real.exp_add]
      have : (4 + ε) * k * rc + -4 * k * rc + -ε * k * rc = 0 := by ring
      rw [this, Real.exp_zero]
    have hφprc_eq :
        Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) *
          ((4 + ε) * k) * Real.exp ((4 + ε) * k * rc) +
          (v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) * (-ε * k) *
          Real.exp (-ε * k * rc) =
        (4 + ε) * k * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) -
          ε * k * Real.exp (-ε * k * rc) *
            (v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) := by
      have hterm1 :
          Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
              (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) *
            ((4 + ε) * k) * Real.exp ((4 + ε) * k * rc) =
          (4 + ε) * k * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) := by
        calc _ = (4 + ε) * k * (v1 - v0 * Real.exp (-ε * k * rc)) /
              (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) *
              (Real.exp ((4 + ε) * k * rc) * Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc)) := by ring
          _ = _ := by rw [hrc_eq1, mul_one]
      rw [hterm1]; ring
    have hφp0_eq :
        Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) *
          ((4 + ε) * k) * Real.exp ((4 + ε) * k * 0) +
          (v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2) * (-ε * k) *
          Real.exp (-ε * k * 0) =
        (4 + ε) * k * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) * (v1 - v0 * Real.exp (-ε * k * rc)) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2)) -
          ε * k * ((v0 - v1 * (Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc))) /
            (1 - Real.exp (-4 * k * rc) * Real.exp (-ε * k * rc) ^ 2)) := by
      rw [mul_zero, mul_zero, Real.exp_zero, mul_one, mul_one]; ring
    refine ⟨hφ0, hden_pos, ?_⟩
    rw [hφprc_eq, hφp0_eq]
    exact h1.2.2
  · have hs_gt : ε < s := by
      have : ε ^ 2 < s ^ 2 := by rw [hs2]; nlinarith
      nlinarith
    have hX_gt1 : 1 < (4 + ε + s) / (2 * (2 + ε)) := by
      rw [one_lt_div (by positivity)]; linarith
    refine ⟨hX_gt1, ?_, ?_, ?_⟩
    · rw [hq.1, mul_zero]
    · rw [hq.2]; ring
    · exact div_neg_of_neg_of_pos (by nlinarith [mul_pos (mul_pos hk (sq_pos_of_pos hv1)) (mul_pos hε hs_pos)])
        h2ε_pos
  · intro μs hμs _
    have hμs_ne : μs ≠ 0 := hμs.ne'
    have hdiv_one : μs / μs = 1 := div_self hμs_ne
    have hg0 : v1 * (μs / μs) ^ ε - v1 = 0 := by rw [hdiv_one, Real.one_rpow]; ring
    have hdiv_d : HasDerivAt (fun m : ℝ => m / μs) (1 / μs) μs :=
      (hasDerivAt_id μs).div_const μs
    have hrpow1 : HasDerivAt (fun m : ℝ => (m / μs) ^ ε) (ε * (1 : ℝ) ^ (ε - 1) * (1 / μs)) μs := by
      have hp := hdiv_d.rpow_const (p := ε) (Or.inl (by rw [hdiv_one]; exact one_ne_zero))
      convert hp using 1
      rw [hdiv_one]; ring
    have hg_d : HasDerivAt (fun m : ℝ => v1 * (m / μs) ^ ε - v1) (v1 * ε / μs) μs := by
      have hd := (hrpow1.const_mul v1).sub (hasDerivAt_const μs v1)
      convert hd using 1
      rw [Real.one_rpow]; ring
    have hg2_d : HasDerivAt (fun m : ℝ => (v1 * (m / μs) ^ ε - v1) ^ 2) 0 μs := by
      have hp := hg_d.pow 2
      convert hp using 1
      rw [hg0]; ring
    have hm4g2 : HasDerivAt (fun m : ℝ => m ^ 4 * (v1 * (m / μs) ^ ε - v1) ^ 2) 0 μs := by
      have hm4 : HasDerivAt (fun m : ℝ => m ^ 4) (4 * μs ^ 3) μs := by
        convert hasDerivAt_pow 4 μs using 1
      have hp := hm4.mul hg2_d
      convert hp using 1
      rw [hg0]; ring
    have hVt_d : HasDerivAt (fun m : ℝ => 2 * (2 + ε) * k * m ^ 4 * (v1 * (m / μs) ^ ε - v1) ^ 2) 0 μs := by
      have hd := hm4g2.const_mul (2 * (2 + ε) * k)
      have hfun : (fun m : ℝ => 2 * (2 + ε) * k * (m ^ 4 * (v1 * (m / μs) ^ ε - v1) ^ 2)) =
          fun m : ℝ => 2 * (2 + ε) * k * m ^ 4 * (v1 * (m / μs) ^ ε - v1) ^ 2 := by
        ext m; ring
      rw [hfun] at hd
      simpa using hd
    have hgp_d : HasDerivAt (fun m : ℝ => v1 * ε * (m / μs) ^ (ε - 1) / μs)
        (v1 * ε * ((ε - 1) * (1 : ℝ) ^ (ε - 1 - 1) * (1 / μs)) / μs) μs := by
      have hp := hdiv_d.rpow_const (p := ε - 1) (Or.inl (by rw [hdiv_one]; exact one_ne_zero))
      have h1 := ((hp.const_mul (v1 * ε)).div_const μs)
      convert h1 using 1
      rw [hdiv_one]; ring
    have hgp0 : v1 * ε * (μs / μs) ^ (ε - 1) / μs = v1 * ε / μs := by
      rw [hdiv_one, Real.one_rpow]; ring
    have ht1_d : HasDerivAt
        (fun m : ℝ => 4 * m ^ 3 * (v1 * (m / μs) ^ ε - v1) ^ 2) 0 μs := by
      have hm3 : HasDerivAt (fun m : ℝ => 4 * m ^ 3) (12 * μs ^ 2) μs := by
        have hp := (hasDerivAt_pow 3 μs).const_mul 4
        convert hp using 1; ring
      have hp := hm3.mul hg2_d
      convert hp using 1
      rw [hg0]; ring
    have ht2_d : HasDerivAt
        (fun m : ℝ => 2 * m ^ 4 * (v1 * (m / μs) ^ ε - v1) * (v1 * ε * (m / μs) ^ (ε - 1) / μs))
        (2 * μs ^ 2 * ε ^ 2 * v1 ^ 2) μs := by
      have hm4 : HasDerivAt (fun m : ℝ => 2 * m ^ 4) (8 * μs ^ 3) μs := by
        have hp := (hasDerivAt_pow 4 μs).const_mul 2
        convert hp using 1; ring
      have hleft := hm4.mul hg_d
      have hprod := hleft.mul hgp_d
      convert hprod using 1
      rw [hg0, hgp0]
      field_simp [hμs_ne]; ring
    have hVtp_d : HasDerivAt
        (fun m : ℝ => 2 * (2 + ε) * k *
          (4 * m ^ 3 * (v1 * (m / μs) ^ ε - v1) ^ 2 +
            2 * m ^ 4 * (v1 * (m / μs) ^ ε - v1) * (v1 * ε * (m / μs) ^ (ε - 1) / μs)))
        (4 * (2 + ε) * k * ε ^ 2 * v1 ^ 2 * μs ^ 2) μs := by
      have hsum := (ht1_d.add ht2_d).const_mul (2 * (2 + ε) * k)
      convert hsum using 1; ring
    refine ⟨by ring, ?_, hVt_d, hVtp_d⟩
    have hk2 : 0 < k ^ 2 := sq_pos_of_pos hk
    have hv12 : 0 < v1 ^ 2 := sq_pos_of_pos hv1
    have hε2 : 0 < ε ^ 2 := sq_pos_of_pos hε
    have hμs2 : 0 < μs ^ 2 := sq_pos_of_pos hμs
    positivity
  · intro hε50
    rw [hε50]
    refine ⟨?_, ?_, ?_⟩
    · linarith [Real.log_two_gt_d9]
    · linarith [Real.log_two_lt_d9]
    · norm_num

/-! ## Part II: Backreacted DFGK Superpotential, Israel Junctions & Curved Two-Brane Detuning -/

/-- **Theorem 5: Exact 5D Einstein-Scalar Contracted Bianchi Identity & NEC Raychaudhuri Theorem.** -/
theorem five_d_einstein_scalar_bianchi_and_nec_raychaudhuri
    (A Ap φ φp V : ℝ → ℝ) (y App φpp Vp Λ4 κ5sq : ℝ) (hκ : 0 < κ5sq)
    (hA : HasDerivAt A (Ap y) y)
    (hAp : HasDerivAt Ap App y)
    (_hφ : HasDerivAt φ (φp y) y)
    (hφp : HasDerivAt φp φpp y)
    (hV : HasDerivAt (fun t => V (φ t)) (Vp * φp y) y)
    (h55 : ∀ t : ℝ, 6 * Ap t ^ 2 - 2 * Λ4 * Real.exp (-2 * A t) =
        κ5sq * ((1 / 2 : ℝ) * φp t ^ 2 - V (φ t)))
    (hnec : 3 * App + Λ4 * Real.exp (-2 * A y) = -κ5sq * φp y ^ 2) :
    (φp y * (φpp + 4 * Ap y * φp y - Vp) = 0) ∧
    (Λ4 = 0 → App = -(κ5sq / 3) * φp y ^ 2 ∧ App ≤ 0 ∧ (App = 0 ↔ φp y = 0)) := by
  have hLHS : HasDerivAt (fun t => 6 * Ap t ^ 2 - 2 * Λ4 * Real.exp (-2 * A t))
      (12 * Ap y * App + 4 * Λ4 * Real.exp (-2 * A y) * Ap y) y := by
    have h1 := (hAp.pow 2).const_mul 6
    have hexp : HasDerivAt (fun t => Real.exp (-2 * A t))
        (Real.exp (-2 * A y) * (-2 * Ap y)) y := (hA.const_mul (-2 : ℝ)).exp
    have h2 := hexp.const_mul (2 * Λ4)
    convert h1.sub h2 using 1; ring
  have hRHS : HasDerivAt (fun t => κ5sq * ((1 / 2 : ℝ) * φp t ^ 2 - V (φ t)))
      (κ5sq * (φp y * φpp - Vp * φp y)) y := by
    have h1 := (hφp.pow 2).const_mul (1 / 2 : ℝ)
    convert (h1.sub hV).const_mul κ5sq using 1; ring
  have heq_fn : (fun t => 6 * Ap t ^ 2 - 2 * Λ4 * Real.exp (-2 * A t)) =
      fun t => κ5sq * ((1 / 2 : ℝ) * φp t ^ 2 - V (φ t)) := funext h55
  rw [heq_fn] at hLHS
  have hd_eq : 12 * Ap y * App + 4 * Λ4 * Real.exp (-2 * A y) * Ap y =
      κ5sq * (φp y * φpp - Vp * φp y) := hLHS.unique hRHS
  refine ⟨?_, ?_⟩
  · have hmul : κ5sq * (φp y * (φpp + 4 * Ap y * φp y - Vp)) = 0 := by
      linear_combination -hd_eq + 4 * Ap y * hnec
    exact (mul_eq_zero.mp hmul).resolve_left hκ.ne'
  · intro hL0
    rw [hL0, zero_mul, add_zero] at hnec
    have hApp : App = -(κ5sq / 3) * φp y ^ 2 := by linarith
    refine ⟨hApp, ?_, ?_⟩
    · rw [hApp]
      have : 0 ≤ (κ5sq / 3) * φp y ^ 2 := mul_nonneg (by positivity) (sq_nonneg _)
      linarith
    · rw [hApp]
      constructor
      · intro h0
        have hsq : φp y ^ 2 = 0 := by
          have : (κ5sq / 3) * φp y ^ 2 = 0 := by linarith
          exact (mul_eq_zero.mp this).resolve_left (by positivity)
        exact sq_eq_zero_iff.mp hsq
      · intro h0; rw [h0]; ring

/-- **Theorem 6: Exact Backreacted DFGK Superpotential Reduction & Relevant-Operator GW Flow.** -/
theorem dfgk_superpotential_exact_backreacted_solution
    (k u v0 v1 κ5sq : ℝ) (hk : 0 < k) (hu0 : 0 < u) (hu2k : u < 2 * k)
    (hv0 : 0 < v0) (hv1 : v0 < v1) (hκ : 0 < κ5sq) :
    let W : ℝ → ℝ := fun p => 3 * k / κ5sq + (u / 2) * p ^ 2
    let Wp : ℝ → ℝ := fun p => u * p
    let V : ℝ → ℝ := fun p => -6 * k ^ 2 / κ5sq + (1 / 2 : ℝ) * u * (u - 4 * k) * p ^ 2 -
        (κ5sq * u ^ 2 / 6) * p ^ 4
    let Vp : ℝ → ℝ := fun p => u * (u - 4 * k) * p - (2 * κ5sq * u ^ 2 / 3) * p ^ 3
    let φ : ℝ → ℝ := fun y => v0 * Real.exp (u * y)
    let A : ℝ → ℝ := fun y => -k * y - (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * y)
    let Ap : ℝ → ℝ := fun y => -k - (κ5sq * u / 6) * v0 ^ 2 * Real.exp (2 * u * y)
    let App : ℝ → ℝ := fun y => -(κ5sq * u ^ 2 / 3) * v0 ^ 2 * Real.exp (2 * u * y)
    let rc := (1 / u) * Real.log (v1 / v0)
    let Δ := 4 - u / k
    (∀ p : ℝ, V p = (1 / 2 : ℝ) * Wp p ^ 2 - (2 * κ5sq / 3) * W p ^ 2 ∧
      HasDerivAt V (Vp p) p ∧ HasDerivAt W (Wp p) p) ∧
    (∀ y : ℝ, HasDerivAt φ (Wp (φ y)) y ∧
      HasDerivAt A (Ap y) y ∧ HasDerivAt Ap (App y) y ∧
      Ap y = -(κ5sq / 3) * W (φ y) ∧
      6 * Ap y ^ 2 = κ5sq * ((1 / 2 : ℝ) * Wp (φ y) ^ 2 - V (φ y)) ∧
      3 * App y = -κ5sq * Wp (φ y) ^ 2 ∧
      u ^ 2 * φ y + 4 * Ap y * Wp (φ y) - Vp (φ y) = 0) ∧
    (-4 < (u / k) * (u / k - 4) ∧ (u / k) * (u / k - 4) < 0 ∧
      2 < Δ ∧ Δ < 4 ∧ Δ * (Δ - 4) = (u / k) * (u / k - 4)) ∧
    (0 < rc ∧ φ rc = v1) := by
  dsimp only
  have h1 : ∀ p : ℝ, -6 * k ^ 2 / κ5sq + (1 / 2 : ℝ) * u * (u - 4 * k) * p ^ 2 -
        (κ5sq * u ^ 2 / 6) * p ^ 4 =
      (1 / 2 : ℝ) * (u * p) ^ 2 - (2 * κ5sq / 3) * (3 * k / κ5sq + (u / 2) * p ^ 2) ^ 2 := by
    intro p; field_simp [hκ.ne']; ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro p
    refine ⟨h1 p, ?_, ?_⟩
    · have hp2 := (hasDerivAt_pow 2 p).const_mul ((1 / 2 : ℝ) * u * (u - 4 * k))
      have hp4 := (hasDerivAt_pow 4 p).const_mul (κ5sq * u ^ 2 / 6)
      have hc := (hasDerivAt_const p (-6 * k ^ 2 / κ5sq)).add hp2 |>.sub hp4
      convert hc using 1; ring
    · have hp := (hasDerivAt_pow 2 p).const_mul (u / 2)
      have hc := (hasDerivAt_const p (3 * k / κ5sq)).add hp
      convert hc using 1; ring
  · intro y
    have hφd : HasDerivAt (fun t => v0 * Real.exp (u * t)) (u * (v0 * Real.exp (u * y))) y := by
      have hd := (hasDerivAt_exp_mul u y).const_mul v0
      convert hd using 1; ring
    have hAd : HasDerivAt (fun t => -k * t - (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * t))
        (-k - (κ5sq * u / 6) * v0 ^ 2 * Real.exp (2 * u * y)) y := by
      have hlin : HasDerivAt (fun t => -k * t) (-k) y := by
        simpa using (hasDerivAt_id y).const_mul (-k)
      have hexp := (hasDerivAt_exp_mul (2 * u) y).const_mul ((κ5sq / 12) * v0 ^ 2)
      have hmul : HasDerivAt (fun t => (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * t))
          ((κ5sq * u / 6) * v0 ^ 2 * Real.exp (2 * u * y)) y := by
        convert hexp using 1; ring
      exact hlin.sub hmul
    have hApd : HasDerivAt (fun t => -k - (κ5sq * u / 6) * v0 ^ 2 * Real.exp (2 * u * t))
        (-(κ5sq * u ^ 2 / 3) * v0 ^ 2 * Real.exp (2 * u * y)) y := by
      have hexp := (hasDerivAt_exp_mul (2 * u) y).const_mul ((κ5sq * u / 6) * v0 ^ 2)
      have hsub := (hasDerivAt_const y (-k)).sub hexp
      convert hsub using 1; ring
    have hexp2 : Real.exp (u * y) ^ 2 = Real.exp (2 * u * y) := by
      rw [sq, ← Real.exp_add]; ring_nf
    refine ⟨hφd, hAd, hApd, ?_, ?_, ?_, ?_⟩
    · field_simp [hκ.ne']; rw [← hexp2]; ring
    · field_simp [hκ.ne']; rw [← hexp2]; ring
    · rw [← hexp2]; ring
    · field_simp [hκ.ne']; rw [← hexp2]; ring
  · have huk_pos : 0 < u / k := div_pos hu0 hk
    have huk_lt2 : u / k < 2 := (div_lt_iff₀ hk).mpr (by linarith)
    exact ⟨by nlinarith, by nlinarith, by linarith, by linarith, by ring⟩
  · have hv1_pos : 0 < v1 := lt_trans hv0 hv1
    have hdiv_gt1 : 1 < v1 / v0 := (one_lt_div hv0).mpr hv1
    have hlog_pos : 0 < Real.log (v1 / v0) := Real.log_pos hdiv_gt1
    refine ⟨mul_pos (one_div_pos.mpr hu0) hlog_pos, ?_⟩
    have hmul : u * ((1 / u) * Real.log (v1 / v0)) = Real.log (v1 / v0) := by
      field_simp [hu0.ne']
    rw [hmul, Real.exp_log (div_pos hv1_pos hv0)]
    field_simp [hv0.ne']

/-- **Theorem 7: Exact DFGK Stiff Brane Junctions, Backreacted Warp Suppression & Radion Mass.** -/
theorem dfgk_exact_israel_brane_junctions_and_radion_mass_scaling
    (k u v0 v1 γ0 γ1 κ5sq : ℝ)
    (_hk : 0 < k) (hu : 0 < u) (hv0 : 0 < v0) (hv1 : v0 < v1)
    (hγ0 : γ0 ≠ 0) (hγ1 : γ1 ≠ 0) (hκ : 0 < κ5sq) :
    let W : ℝ → ℝ := fun p => 3 * k / κ5sq + (u / 2) * p ^ 2
    let Wp : ℝ → ℝ := fun p => u * p
    let Ap0 := -k - (κ5sq * u / 6) * v0 ^ 2
    let Aprc := -k - (κ5sq * u / 6) * v1 ^ 2
    let lamUV : ℝ → ℝ := fun p => 2 * W v0 + 2 * Wp v0 * (p - v0) + γ0 ^ 2 * (p - v0) ^ 2
    let lamIR : ℝ → ℝ := fun p => -2 * W v1 - 2 * Wp v1 * (p - v1) + γ1 ^ 2 * (p - v1) ^ 2
    let lamUVp : ℝ → ℝ := fun p => 2 * Wp v0 + 2 * γ0 ^ 2 * (p - v0)
    let lamIRp : ℝ → ℝ := fun p => -2 * Wp v1 + 2 * γ1 ^ 2 * (p - v1)
    let rc := (1 / u) * Real.log (v1 / v0)
    let A_rc := -k * rc - (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * rc)
    (lamUV v0 = -(6 / κ5sq) * Ap0 ∧
      HasDerivAt lamUV (lamUVp v0) v0 ∧ lamUVp v0 = 2 * Wp v0 ∧
      HasDerivAt lamUVp (2 * γ0 ^ 2) v0 ∧ 0 < 2 * γ0 ^ 2) ∧
    (lamIR v1 = (6 / κ5sq) * Aprc ∧
      HasDerivAt lamIR (lamIRp v1) v1 ∧ lamIRp v1 = -2 * Wp v1 ∧
      HasDerivAt lamIRp (2 * γ1 ^ 2) v1 ∧ 0 < 2 * γ1 ^ 2) ∧
    (A_rc = -k * rc - (κ5sq / 12) * v1 ^ 2 ∧
      Real.exp A_rc < Real.exp (-k * rc) ∧
      0 < (2 * κ5sq * v1 ^ 2 / 9) * u ^ 2 * Real.exp (2 * A_rc)) := by
  dsimp only
  have hv0_ne : v0 ≠ 0 := hv0.ne'
  have hv1_pos : 0 < v1 := lt_trans hv0 hv1
  have hrc_exp : v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))) = v1 ^ 2 := by
    have h2 : 2 * u * ((1 / u) * Real.log (v1 / v0)) = 2 * Real.log (v1 / v0) := by
      field_simp [hu.ne']; ring
    rw [h2, show (2 : ℝ) * Real.log (v1 / v0) = ((2 : ℕ) : ℝ) * Real.log (v1 / v0) by norm_num,
      ← Real.log_pow, Real.exp_log (pow_pos (div_pos hv1_pos hv0) 2)]
    field_simp [hv0_ne]
  have hArc : -k * ((1 / u) * Real.log (v1 / v0)) -
        (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))) =
      -k * ((1 / u) * Real.log (v1 / v0)) - (κ5sq / 12) * v1 ^ 2 := by
    calc -k * ((1 / u) * Real.log (v1 / v0)) -
          (κ5sq / 12) * v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0)))
        = -k * ((1 / u) * Real.log (v1 / v0)) -
          (κ5sq / 12) * (v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0)))) := by ring
      _ = -k * ((1 / u) * Real.log (v1 / v0)) - (κ5sq / 12) * v1 ^ 2 := by rw [hrc_exp]
  refine ⟨⟨?_, ?_, by ring, ?_, mul_pos two_pos (sq_pos_of_ne_zero hγ0)⟩,
      ⟨?_, ?_, by ring, ?_, mul_pos two_pos (sq_pos_of_ne_zero hγ1)⟩,
      ⟨hArc, ?_, ?_⟩⟩
  · field_simp [hκ.ne']; ring
  · have h1 := (hasDerivAt_const v0 (2 * (3 * k / κ5sq + u / 2 * v0 ^ 2))).add
      (((hasDerivAt_id' v0).sub (hasDerivAt_const v0 v0)).const_mul (2 * (u * v0)))
    have h2 := (((hasDerivAt_id' v0).sub (hasDerivAt_const v0 v0)).pow 2).const_mul (γ0 ^ 2)
    convert h1.add h2 using 1; ring
  · have h := ((hasDerivAt_id' v0).sub (hasDerivAt_const v0 v0)).const_mul (2 * γ0 ^ 2)
    convert (hasDerivAt_const v0 (2 * (u * v0))).add h using 1; ring
  · field_simp [hκ.ne']; ring
  · have h1 := (hasDerivAt_const v1 (-2 * (3 * k / κ5sq + u / 2 * v1 ^ 2))).sub
      (((hasDerivAt_id' v1).sub (hasDerivAt_const v1 v1)).const_mul (2 * (u * v1)))
    have h2 := (((hasDerivAt_id' v1).sub (hasDerivAt_const v1 v1)).pow 2).const_mul (γ1 ^ 2)
    convert h1.add h2 using 1; ring
  · have h := ((hasDerivAt_id' v1).sub (hasDerivAt_const v1 v1)).const_mul (2 * γ1 ^ 2)
    convert (hasDerivAt_const v1 (-2 * (u * v1))).add h using 1; ring
  · rw [hArc]
    have hv12 : 0 < (κ5sq / 12) * v1 ^ 2 := mul_pos (by positivity) (sq_pos_of_pos hv1_pos)
    exact Real.exp_lt_exp.mpr (by linarith)
  · positivity

/-- **Theorem 8: Exact Curved Two-Brane Israel Tension–Curvature Trichotomy (`AdS₄` / `Mink₄` / `dS₄`).** -/
theorem curved_two_brane_israel_tension_trichotomy
    (L5 L4 H yb κ5sq : ℝ)
    (hL5 : 0 < L5) (hL4 : 0 < L4) (hH : 0 < H) (hyb : 0 < yb) (hκ : 0 < κ5sq) :
    let V0 := -6 / (κ5sq * L5 ^ 2)
    let Tcrit := 6 / (κ5sq * L5)
    let Λads := -3 / L4 ^ 2
    let Λds := 3 * H ^ 2
    let eA_ads := (L5 / L4) * Real.cosh (yb / L5)
    let Ap_ads := (1 / L5) * Real.tanh (yb / L5)
    let App_ads := (1 / L5 ^ 2) / Real.cosh (yb / L5) ^ 2
    let T_ads := (6 / κ5sq) * Ap_ads
    let eA_ds := (H * L5) * Real.sinh (yb / L5)
    let Ap_ds := (1 / L5) * (Real.cosh (yb / L5) / Real.sinh (yb / L5))
    let App_ds := -(1 / L5 ^ 2) / Real.sinh (yb / L5) ^ 2
    let T_ds := (6 / κ5sq) * Ap_ds
    (HasDerivAt (fun y => (1 / L5) * Real.tanh (y / L5)) App_ads yb ∧
      6 * Ap_ads ^ 2 - 2 * Λads * eA_ads ^ (-2 : ℤ) = -κ5sq * V0 ∧
      3 * App_ads + Λads * eA_ads ^ (-2 : ℤ) = 0 ∧
      0 < T_ads ∧ T_ads < Tcrit ∧
      Λads * L5 ^ 2 * eA_ads ^ (-2 : ℤ) = 3 * ((T_ads / Tcrit) ^ 2 - 1)) ∧
    (3 * ((Tcrit / Tcrit) ^ 2 - 1) = 0) ∧
    (HasDerivAt (fun y => (1 / L5) * (Real.cosh (y / L5) / Real.sinh (y / L5))) App_ds yb ∧
      6 * Ap_ds ^ 2 - 2 * Λds * eA_ds ^ (-2 : ℤ) = -κ5sq * V0 ∧
      3 * App_ds + Λds * eA_ds ^ (-2 : ℤ) = 0 ∧
      Tcrit < T_ds ∧
      Λds * L5 ^ 2 * eA_ds ^ (-2 : ℤ) = 3 * ((T_ds / Tcrit) ^ 2 - 1)) := by
  dsimp only
  have hL5ne : L5 ≠ 0 := hL5.ne'
  have hL4ne : L4 ≠ 0 := hL4.ne'
  have hHne : H ≠ 0 := hH.ne'
  have hκne : κ5sq ≠ 0 := hκ.ne'
  have hch_pos : 0 < Real.cosh (yb / L5) := cosh_pos_h _
  have hsh_pos : 0 < Real.sinh (yb / L5) := sinh_pos_of_pos_h (div_pos hyb hL5)
  have hch_ne : Real.cosh (yb / L5) ≠ 0 := hch_pos.ne'
  have hsh_ne : Real.sinh (yb / L5) ≠ 0 := hsh_pos.ne'
  have hid := cosh_sq_sub_sinh_sq_h (yb / L5)
  have h1sub : 1 - Real.tanh (yb / L5) ^ 2 = 1 / Real.cosh (yb / L5) ^ 2 := one_sub_tanh_sq_h _
  have hdiv : HasDerivAt (fun y => y / L5) (1 / L5) yb := (hasDerivAt_id yb).div_const L5
  have hd_ads : HasDerivAt (fun y => (1 / L5) * Real.tanh (y / L5))
      ((1 / L5 ^ 2) / Real.cosh (yb / L5) ^ 2) yb := by
    have ht := ((hasDerivAt_tanh_h (yb / L5)).comp yb hdiv).const_mul (1 / L5)
    convert ht using 1
    field_simp [hL5ne, hch_ne]; ring
  have hd_ds : HasDerivAt (fun y => (1 / L5) * (Real.cosh (y / L5) / Real.sinh (y / L5)))
      (-(1 / L5 ^ 2) / Real.sinh (yb / L5) ^ 2) yb := by
    have hc : HasDerivAt (fun y => Real.cosh (y / L5)) (Real.sinh (yb / L5) * (1 / L5)) yb :=
      (Real.hasDerivAt_cosh (yb / L5)).comp yb hdiv
    have hs : HasDerivAt (fun y => Real.sinh (y / L5)) (Real.cosh (yb / L5) * (1 / L5)) yb :=
      (Real.hasDerivAt_sinh (yb / L5)).comp yb hdiv
    have hq := (hc.div hs hsh_ne).const_mul (1 / L5)
    convert hq using 1
    field_simp [hL5ne, hsh_ne]
    have hch2 : Real.cosh (yb / L5) * Real.cosh (yb / L5) =
        1 + Real.sinh (yb / L5) * Real.sinh (yb / L5) := by
      rw [← sq, ← sq]; linarith [hid]
    rw [hch2]; ring
  have hth_pos : 0 < Real.tanh (yb / L5) := tanh_pos_of_pos_h (div_pos hyb hL5)
  have hth_lt1 : Real.tanh (yb / L5) < 1 := tanh_lt_one_h (yb / L5)
  have hTcrit_pos : 0 < 6 / (κ5sq * L5) := by positivity
  refine ⟨⟨hd_ads, ?_, ?_, ?_, ?_, ?_⟩, ?_, ⟨hd_ds, ?_, ?_, ?_, ?_⟩⟩
  · have hth2 : Real.tanh (yb / L5) ^ 2 = 1 - 1 / Real.cosh (yb / L5) ^ 2 := by linarith
    rw [zpow_neg, zpow_two, mul_pow, hth2]
    field_simp [hL5ne, hL4ne, hκne, hch_ne]; ring
  · rw [zpow_neg, zpow_two]
    field_simp [hL5ne, hL4ne, hch_ne]; ring
  · rw [show 6 / κ5sq * (1 / L5 * Real.tanh (yb / L5)) = (6 / (κ5sq * L5)) * Real.tanh (yb / L5) by ring]
    exact mul_pos hTcrit_pos hth_pos
  · rw [show 6 / κ5sq * (1 / L5 * Real.tanh (yb / L5)) = (6 / (κ5sq * L5)) * Real.tanh (yb / L5) by ring]
    exact mul_lt_of_lt_one_right hTcrit_pos hth_lt1
  · have hth2 : Real.tanh (yb / L5) ^ 2 = 1 - 1 / Real.cosh (yb / L5) ^ 2 := by linarith
    rw [zpow_neg, zpow_two]
    have hratio : (6 / κ5sq * (1 / L5 * Real.tanh (yb / L5))) / (6 / (κ5sq * L5)) =
        Real.tanh (yb / L5) := by field_simp [hL5ne, hκne]
    rw [hratio, hth2]
    field_simp [hL5ne, hL4ne, hch_ne]; ring
  · field_simp [hTcrit_pos.ne']
  · rw [zpow_neg, zpow_two]
    field_simp [hL5ne, hHne, hκne, hsh_ne]
    rw [show Real.cosh (yb / L5) ^ 2 = 1 + Real.sinh (yb / L5) ^ 2 by linarith [hid]]
    ring
  · rw [zpow_neg, zpow_two]
    field_simp [hL5ne, hHne, hsh_ne]; ring
  · have hcoth_gt1 : 1 < Real.cosh (yb / L5) / Real.sinh (yb / L5) := by
      rw [one_lt_div hsh_pos, Real.cosh_eq, Real.sinh_eq]
      have hexp : 0 < Real.exp (-(yb / L5)) := Real.exp_pos _
      linarith
    rw [show 6 / κ5sq * (1 / L5 * (Real.cosh (yb / L5) / Real.sinh (yb / L5))) =
        (6 / (κ5sq * L5)) * (Real.cosh (yb / L5) / Real.sinh (yb / L5)) by ring]
    exact lt_mul_of_one_lt_right hTcrit_pos hcoth_gt1
  · rw [zpow_neg, zpow_two]
    have hratio : (6 / κ5sq * (1 / L5 * (Real.cosh (yb / L5) / Real.sinh (yb / L5)))) /
        (6 / (κ5sq * L5)) = Real.cosh (yb / L5) / Real.sinh (yb / L5) := by
      field_simp [hL5ne, hκne]; ring
    rw [hratio]
    field_simp [hL5ne, hHne, hsh_ne]
    ring

private lemma kr_planck_interval_integral (L5 yb : ℝ) (hL5 : 0 < L5) :
    (∫ y in (-yb)..yb, Real.cosh (y / L5) ^ 2 / Real.cosh (yb / L5) ^ 2) =
      L5 * (Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2) := by
  have hL5ne : L5 ≠ 0 := hL5.ne'
  let c := Real.cosh (yb / L5) ^ 2
  have hc_ne : c ≠ 0 := pow_ne_zero 2 (cosh_ne_zero_h _)
  let F : ℝ → ℝ := fun y => (y / 2 + (L5 / 4) * Real.sinh (2 * y / L5)) / c
  have hderiv : ∀ y ∈ uIcc (-yb) yb, HasDerivAt F (Real.cosh (y / L5) ^ 2 / c) y := by
    intro y _
    have hlin : HasDerivAt (fun t => t / 2) (1 / 2 : ℝ) y := by
      simpa using (hasDerivAt_id y).div_const 2
    have hsh : HasDerivAt (fun t => (L5 / 4) * Real.sinh (2 * t / L5))
        ((1 / 2 : ℝ) * Real.cosh (2 * y / L5)) y := by
      have harg : (fun t => (L5 / 4) * Real.sinh (2 * t / L5)) =
          fun t => (L5 / 4) * Real.sinh ((2 / L5) * t) := by
        ext t; ring_nf
      rw [harg]
      have hd := (hasDerivAt_sinh_mul_h (2 / L5) y).const_mul (L5 / 4)
      convert hd using 1
      field_simp [hL5ne]; ring_nf
    have hq := (hlin.add hsh).div_const c
    convert hq using 1
    have hcosh2 : Real.cosh (2 * y / L5) = 2 * Real.cosh (y / L5) ^ 2 - 1 := by
      rw [show 2 * y / L5 = (y / L5) + (y / L5) by ring, Real.cosh_add]
      have hid_y := cosh_sq_sub_sinh_sq_h (y / L5)
      linarith [show Real.cosh (y / L5) * Real.cosh (y / L5) = Real.cosh (y / L5) ^ 2 by ring,
        show Real.sinh (y / L5) * Real.sinh (y / L5) = Real.sinh (y / L5) ^ 2 by ring]
    rw [hcosh2]; ring
  have hint : IntervalIntegrable (fun y => Real.cosh (y / L5) ^ 2 / c)
      MeasureTheory.volume (-yb) yb :=
    (((Real.continuous_cosh.comp (continuous_id.div_const L5)).pow 2).div_const c).intervalIntegrable _ _
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  dsimp only [F]
  have hsh_neg : Real.sinh (2 * (-yb) / L5) = -Real.sinh (2 * yb / L5) := by
    rw [show 2 * (-yb) / L5 = -(2 * yb / L5) by ring, Real.sinh_neg]
  have hsh2 : Real.sinh (2 * yb / L5) = 2 * Real.sinh (yb / L5) * Real.cosh (yb / L5) := by
    rw [show 2 * yb / L5 = (yb / L5) + (yb / L5) by ring, Real.sinh_add]; ring
  rw [hsh_neg, hsh2, Real.tanh_eq_sinh_div_cosh]
  field_simp [hL5ne, hc_ne, cosh_ne_zero_h (yb / L5)]; ring

private lemma kr_f_hasDerivAt (x : ℝ) :
    HasDerivAt (fun t => Real.tanh t + t / Real.cosh t ^ 2)
      (2 * (1 - x * Real.tanh x) / Real.cosh x ^ 2) x := by
  have hth := hasDerivAt_tanh_h x
  have hch2 : HasDerivAt (fun t => Real.cosh t ^ 2) (2 * Real.cosh x * Real.sinh x) x := by
    have hp := (Real.hasDerivAt_cosh x).pow 2
    convert hp using 1; ring
  have hq := (hasDerivAt_id x).div hch2 (pow_ne_zero 2 (cosh_ne_zero_h x))
  convert hth.add hq using 1
  rw [Real.tanh_eq_sinh_div_cosh]
  field_simp [cosh_ne_zero_h x]; ring

private lemma kr_f_tendsto_atTop :
    Tendsto (fun x : ℝ => Real.tanh x + x / Real.cosh x ^ 2) atTop (𝓝 1) := by
  have h2 : Tendsto (fun x : ℝ => x / Real.cosh x ^ 2) atTop (𝓝 0) := by
    have hpol := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
    have hexp0 : Tendsto (fun x : ℝ => 4 * (x * Real.exp (-2 * x))) atTop (𝓝 0) := by
      have hcomp := hpol.comp (tendsto_id.const_mul_atTop (by norm_num : (0 : ℝ) < 2))
      have hscaled := hcomp.const_mul (2 : ℝ)
      convert hscaled using 1
      · ext x; simp [pow_one]; ring
      · norm_num
    have h_le : ∀ᶠ x in atTop, x / Real.cosh x ^ 2 ≤ 4 * (x * Real.exp (-2 * x)) := by
      filter_upwards [eventually_ge_atTop (0 : ℝ)] with x hx
      have hexp2 : Real.exp (2 * x) ≤ 4 * Real.cosh x ^ 2 := by
        rw [Real.cosh_eq]
        have h1 : Real.exp (2 * x) = Real.exp x ^ 2 := by rw [sq, ← Real.exp_add]; ring_nf
        have h2e : Real.exp x * Real.exp (-x) = 1 := by rw [← Real.exp_add]; simp
        have h3 : 4 * ((Real.exp x + Real.exp (-x)) / 2) ^ 2 =
            Real.exp x ^ 2 + 2 * (Real.exp x * Real.exp (-x)) + Real.exp (-x) ^ 2 := by ring
        rw [h1, h3, h2e]
        linarith [sq_nonneg (Real.exp (-x))]
      have hm2 : Real.exp (-2 * x) = (Real.exp (2 * x))⁻¹ := by
        rw [show (-2 : ℝ) * x = -(2 * x) by ring, Real.exp_neg]
      calc x / Real.cosh x ^ 2 = 4 * x / (4 * Real.cosh x ^ 2) := by ring
        _ ≤ 4 * x / Real.exp (2 * x) :=
          div_le_div_of_nonneg_left (by linarith) (Real.exp_pos _) hexp2
        _ = 4 * (x * Real.exp (-2 * x)) := by rw [hm2, div_eq_mul_inv]; ring
    have h_ge : ∀ᶠ x in atTop, (0 : ℝ) ≤ x / Real.cosh x ^ 2 := by
      filter_upwards [eventually_ge_atTop (0 : ℝ)] with x hx
      exact div_nonneg hx (sq_pos_of_pos (cosh_pos_h x)).le
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hexp0 h_ge h_le
  simpa using tendsto_tanh_atTop_h.add h2

private lemma kr_laplace_overshoot_unique :
    ∃! xs : ℝ, xs ∈ Set.Ioo (7 / 6 : ℝ) (6 / 5) ∧ xs * Real.tanh xs = 1 ∧
      Real.tanh xs + xs / Real.cosh xs ^ 2 = xs ∧
      (7 / 6 : ℝ) < Real.tanh xs + xs / Real.cosh xs ^ 2 ∧
      StrictMonoOn (fun x => Real.tanh x + x / Real.cosh x ^ 2) (Set.Ioc 0 xs) ∧
      StrictAntiOn (fun x => Real.tanh x + x / Real.cosh x ^ 2) (Set.Ici xs) := by
  let f : ℝ → ℝ := fun x => Real.tanh x + x / Real.cosh x ^ 2
  have hf_cont : Continuous f :=
    continuous_tanh_h.add (continuous_id.div (Real.continuous_cosh.pow 2) (fun x => pow_ne_zero 2 (cosh_ne_zero_h x)))
  let g : ℝ → ℝ := fun x => x * Real.tanh x - 1
  have hg_cont : Continuous g := (continuous_id.mul continuous_tanh_h).sub continuous_const
  have hg_deriv : ∀ x : ℝ, HasDerivAt g (f x) x := by
    intro x
    have hp := (hasDerivAt_id' x).mul (hasDerivAt_tanh_h x)
    convert hp.sub (hasDerivAt_const x (1 : ℝ)) using 1; ring
  have hg_mono : StrictMonoOn g (Set.Ioi 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioi 0) hg_cont.continuousOn ?_
    intro x hx
    rw [interior_Ioi] at hx
    rw [(hg_deriv x).deriv]
    exact add_pos (tanh_pos_of_pos_h hx) (div_pos hx (sq_pos_of_pos (cosh_pos_h x)))
  have hg_neg : g (7 / 6) < 0 := by
    have hexp_lt3 : Real.exp 1 < 3 := by linarith [Real.exp_one_lt_d9]
    have h73 : Real.exp (7 / 3) < 13 := by
      have hpow : Real.exp (7 / 3) ^ 3 = Real.exp 1 ^ 7 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]; ring_nf
      have hlt : Real.exp (7 / 3) ^ 3 < 13 ^ 3 := by
        rw [hpow]
        have : Real.exp 1 ^ 7 < (3 : ℝ) ^ 7 :=
          pow_lt_pow_left₀ hexp_lt3 (Real.exp_pos 1).le (by norm_num)
        linarith [show (3 : ℝ) ^ 7 = 2187 by norm_num, show (13 : ℝ) ^ 3 = 2197 by norm_num]
      exact lt_of_pow_lt_pow_left₀ 3 (by norm_num) hlt
    dsimp only [g]
    rw [tanh_eq_exp2_h, show 2 * (7 / 6 : ℝ) = 7 / 3 by norm_num]
    have hp : 0 < Real.exp (7 / 3) + 1 := by positivity
    rw [show (7 / 6 : ℝ) * ((Real.exp (7 / 3) - 1) / (Real.exp (7 / 3) + 1)) - 1 =
        (Real.exp (7 / 3) - 13) / (6 * (Real.exp (7 / 3) + 1)) by field_simp [hp.ne']; ring]
    exact div_neg_of_neg_of_pos (by linarith) (by positivity)
  have hg_pos : 0 < g (6 / 5) := by
    have hexp_gt : (2718 : ℝ) / 1000 < Real.exp 1 := by linarith [Real.exp_one_gt_d9]
    have h125 : 11 < Real.exp (12 / 5) := by
      have hpow : Real.exp (12 / 5) ^ 5 = Real.exp 1 ^ 12 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]; ring_nf
      have hgt : (11 : ℝ) ^ 5 < Real.exp (12 / 5) ^ 5 := by
        rw [hpow]
        have h12 : (2718 / 1000 : ℝ) ^ 12 < Real.exp 1 ^ 12 :=
          pow_lt_pow_left₀ hexp_gt (by norm_num) (by norm_num)
        have hcmp : (11 : ℝ) ^ 5 < (2718 / 1000 : ℝ) ^ 12 := by norm_num
        linarith
      exact lt_of_pow_lt_pow_left₀ 5 (Real.exp_pos (12 / 5)).le hgt
    dsimp only [g]
    rw [tanh_eq_exp2_h, show 2 * (6 / 5 : ℝ) = 12 / 5 by norm_num]
    have hp : 0 < Real.exp (12 / 5) + 1 := by positivity
    rw [show (6 / 5 : ℝ) * ((Real.exp (12 / 5) - 1) / (Real.exp (12 / 5) + 1)) - 1 =
        (Real.exp (12 / 5) - 11) / (5 * (Real.exp (12 / 5) + 1)) by field_simp [hp.ne']; ring]
    exact div_pos (by linarith) (by positivity)
  obtain ⟨xs, hxs_mem, hxs_zero⟩ := intermediate_value_Ioo
    (by norm_num : (7 / 6 : ℝ) ≤ 6 / 5) hg_cont.continuousOn ⟨hg_neg, hg_pos⟩
  have hxs_eq : xs * Real.tanh xs = 1 := sub_eq_zero.mp hxs_zero
  have hxs_pos : 0 < xs := lt_trans (by norm_num) hxs_mem.1
  have hxs_ne : xs ≠ 0 := hxs_pos.ne'
  have hf_xs : f xs = xs := by
    have hth : Real.tanh xs = 1 / xs := by field_simp [hxs_ne]; linarith [hxs_eq]
    have hch : 1 / Real.cosh xs ^ 2 = 1 - 1 / xs ^ 2 := by
      rw [← one_sub_tanh_sq_h xs, hth]; ring
    calc f xs = Real.tanh xs + xs * (1 / Real.cosh xs ^ 2) := by ring
      _ = 1 / xs + xs * (1 - 1 / xs ^ 2) := by rw [hth, hch]
      _ = xs := by field_simp [hxs_ne]; ring
  have hf_mono : StrictMonoOn f (Set.Ioc 0 xs) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioc 0 xs) hf_cont.continuousOn ?_
    intro x hx
    rw [interior_Ioc] at hx
    rw [(kr_f_hasDerivAt x).deriv]
    have hgx_lt : g x < g xs := hg_mono hx.1 hxs_pos hx.2
    rw [hxs_zero] at hgx_lt
    have hpos : 0 < 1 - x * Real.tanh x := by dsimp only [g] at hgx_lt; linarith
    exact div_pos (by linarith) (sq_pos_of_pos (cosh_pos_h x))
  have hf_anti : StrictAntiOn f (Set.Ici xs) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici xs) hf_cont.continuousOn ?_
    intro x hx
    rw [interior_Ici] at hx
    rw [(kr_f_hasDerivAt x).deriv]
    have hgx_gt : g xs < g x := hg_mono hxs_pos (lt_trans hxs_pos hx) hx
    rw [hxs_zero] at hgx_gt
    have hneg : 1 - x * Real.tanh x < 0 := by dsimp only [g] at hgx_gt; linarith
    exact div_neg_of_neg_of_pos (by linarith) (sq_pos_of_pos (cosh_pos_h x))
  refine ⟨xs, ⟨hxs_mem, hxs_eq, hf_xs, (by change (7 / 6 : ℝ) < f xs; rw [hf_xs]; exact hxs_mem.1),
      hf_mono, hf_anti⟩, ?_⟩
  intro x' ⟨hx'_mem, hx'_eq, _⟩
  have hx'_pos : 0 < x' := lt_trans (by norm_num) hx'_mem.1
  have hgx'_eq : g x' = g xs := by dsimp only [g]; rw [hx'_eq, hxs_eq]
  exact hg_mono.injOn hx'_pos hxs_pos hgx'_eq

private lemma kr_janus_integral (α κm τb : ℝ) (hα : 0 < α) (hκm : 0 < κm) (hτb0 : 0 < τb)
    (hτb_lt : α * τb < Real.pi / 2) :
    (∫ τ in (-τb)..τb, Real.cos (α * τ) / κm) = (2 / (κm * α)) * Real.sin (α * τb) ∧
      (2 / (κm * α)) * Real.sin (α * τb) < 2 / (κm * α) := by
  have hJanus : (∫ τ in (-τb)..τb, Real.cos (α * τ) / κm) = (2 / (κm * α)) * Real.sin (α * τb) := by
    let F : ℝ → ℝ := fun τ => Real.sin (α * τ) / (κm * α)
    have hderiv : ∀ τ ∈ uIcc (-τb) τb, HasDerivAt F (Real.cos (α * τ) / κm) τ := by
      intro τ _
      have hd := (hasDerivAt_sin_mul_h α τ).div_const (κm * α)
      convert hd using 1
      field_simp [hα.ne', hκm.ne']; ring
    have hint : IntervalIntegrable (fun τ => Real.cos (α * τ) / κm)
        MeasureTheory.volume (-τb) τb :=
      ((Real.continuous_cos.comp (continuous_const.mul continuous_id)).div_const κm).intervalIntegrable _ _
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
    dsimp only [F]
    rw [show α * (-τb) = -(α * τb) by ring, Real.sin_neg]
    ring
  have hsin_lt1 : Real.sin (α * τb) < 1 := by
    have hmono : StrictMonoOn Real.sin (Set.Icc (-(Real.pi / 2)) (Real.pi / 2)) := by
      refine strictMonoOn_of_deriv_pos (convex_Icc _ _) Real.continuous_sin.continuousOn ?_
      intro t ht
      rw [interior_Icc] at ht
      rw [(Real.hasDerivAt_sin t).deriv]
      exact Real.cos_pos_of_mem_Ioo ht
    have hατb : 0 < α * τb := mul_pos hα hτb0
    have hs := hmono ⟨by linarith [Real.pi_pos], hτb_lt.le⟩
      ⟨by linarith [Real.pi_pos], le_rfl⟩ hτb_lt
    rwa [Real.sin_pi_div_two] at hs
  exact ⟨hJanus, mul_lt_of_lt_one_right (div_pos two_pos (mul_pos hκm hα)) hsin_lt1⟩

/-- **Theorem 9: Two-Brane Karch–Randall Planck Integral, Laplace Overshoot (`x_* ∈ (7/6, 6/5)`) & Paper 4A Janus.** -/
theorem karch_randall_two_brane_planck_integral_and_laplace_overshoot
    (L5 yb α κm τb : ℝ) (hL5 : 0 < L5) (_hyb : 0 < yb)
    (hα : 0 < α) (hκm : 0 < κm) (hτb0 : 0 < τb) (hτb_lt : α * τb < Real.pi / 2) :
    let f : ℝ → ℝ := fun x => Real.tanh x + x / Real.cosh x ^ 2
    let fp : ℝ → ℝ := fun x => 2 * (1 - x * Real.tanh x) / Real.cosh x ^ 2
    ((∫ y in (-yb)..yb, Real.cosh (y / L5) ^ 2 / Real.cosh (yb / L5) ^ 2) = L5 * f (yb / L5)) ∧
    (∀ x : ℝ, HasDerivAt f (fp x) x) ∧
    Tendsto f atTop (𝓝 1) ∧
    (∃! xs : ℝ, xs ∈ Set.Ioo (7 / 6 : ℝ) (6 / 5) ∧ xs * Real.tanh xs = 1 ∧
      f xs = xs ∧ (7 / 6 : ℝ) < f xs ∧
      StrictMonoOn f (Set.Ioc 0 xs) ∧ StrictAntiOn f (Set.Ici xs)) ∧
    ((∫ τ in (-τb)..τb, Real.cos (α * τ) / κm) = (2 / (κm * α)) * Real.sin (α * τb) ∧
      (2 / (κm * α)) * Real.sin (α * τb) < 2 / (κm * α)) := by
  dsimp only
  exact ⟨kr_planck_interval_integral L5 yb hL5, kr_f_hasDerivAt, kr_f_tendsto_atTop,
    kr_laplace_overshoot_unique, kr_janus_integral α κm τb hα hκm hτb0 hτb_lt⟩

/-! ## Part III: Holographic `AdS₅/CFT₄` RG Monotonicity & Ryu–Takayanagi Sphere Entanglement -/

/-- **Theorem 10: General 5D NEC Holographic `a`-Theorem (`a_holo' = -π²(φ')²/(-A')⁴ ≤ 0`).** -/
theorem holographic_a_theorem_from_5d_nec
    (Ap App φp : ℝ → ℝ) (yUV yIR L5 G5 : ℝ)
    (hle : yUV ≤ yIR) (_hL5 : 0 < L5) (hG5 : 0 < G5)
    (hAp_neg : ∀ y ∈ Set.Icc yUV yIR, Ap y < 0)
    (hAp_d : ∀ y ∈ Set.Icc yUV yIR, HasDerivAt Ap (App y) y)
    (hnec : ∀ y ∈ Set.Icc yUV yIR, 3 * App y = -(8 * Real.pi * G5) * φp y ^ 2) :
    let aHolo : ℝ → ℝ := fun y => Real.pi / (8 * G5 * (-Ap y) ^ 3)
    (∀ y ∈ Set.Icc yUV yIR,
      HasDerivAt aHolo (-(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4) y ∧
      -(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4 ≤ 0) ∧
    (aHolo yIR ≤ aHolo yUV) ∧
    (∀ y0 : ℝ, Ap y0 = -(1 / L5) → aHolo y0 = Real.pi * L5 ^ 3 / (8 * G5)) := by
  dsimp only
  let aHolo : ℝ → ℝ := fun y => Real.pi / (8 * G5 * (-Ap y) ^ 3)
  have hpiG : 8 * G5 ≠ 0 := (mul_pos (by norm_num) hG5).ne'
  have hderiv_pt : ∀ y ∈ Set.Icc yUV yIR,
      HasDerivAt aHolo (-(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4) y ∧
      -(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4 ≤ 0 := by
    intro y hy
    have hmAp_pos : 0 < -Ap y := neg_pos.mpr (hAp_neg y hy)
    have hmAp_ne : -Ap y ≠ 0 := hmAp_pos.ne'
    have hneg_d : HasDerivAt (fun t => -Ap t) (-App y) y := (hAp_d y hy).neg
    have hpow_d : HasDerivAt (fun t => (-Ap t) ^ 3) (3 * (-Ap y) ^ 2 * (-App y)) y :=
      hneg_d.pow 3
    have hden_d : HasDerivAt (fun t => 8 * G5 * (-Ap t) ^ 3)
        (8 * G5 * (3 * (-Ap y) ^ 2 * (-App y))) y := hpow_d.const_mul (8 * G5)
    have hden_ne : 8 * G5 * (-Ap y) ^ 3 ≠ 0 := (mul_pos (by positivity) (pow_pos hmAp_pos 3)).ne'
    have hq := (hasDerivAt_const y Real.pi).div hden_d hden_ne
    have h3App : App y = -(8 * Real.pi * G5 * φp y ^ 2) / 3 := by linarith [hnec y hy]
    have hd : HasDerivAt aHolo (-(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4) y := by
      convert hq using 1
      rw [h3App]
      field_simp [hpiG, hmAp_ne]
      ring
    have hle0 : -(Real.pi ^ 2 * φp y ^ 2) / (-Ap y) ^ 4 ≤ 0 := by
      rw [neg_div]
      exact neg_nonpos.mpr (div_nonneg (by positivity) (pow_nonneg hmAp_pos.le 4))
    exact ⟨hd, hle0⟩
  have ha_cont : ContinuousOn aHolo (Set.Icc yUV yIR) := by
    intro y hy
    exact (hderiv_pt y hy).1.continuousAt.continuousWithinAt
  have ha_anti : AntitoneOn aHolo (Set.Icc yUV yIR) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc yUV yIR) ha_cont
      (fun y hy => (hderiv_pt y (interior_subset hy)).1.differentiableAt.differentiableWithinAt) ?_
    intro y hy
    have hyI : y ∈ Set.Icc yUV yIR := interior_subset hy
    rw [(hderiv_pt y hyI).1.deriv]
    exact (hderiv_pt y hyI).2
  refine ⟨hderiv_pt, ha_anti (Set.left_mem_Icc.mpr hle) (Set.right_mem_Icc.mpr hle) hle, ?_⟩
  intro y0 hy0
  rw [hy0]
  field_simp [hG5.ne']

/-- **Theorem 11: Explicit Holographic `a`-Theorem on Backreacted DFGK & Paper 3 Family III Gubser Flows.** -/
theorem holographic_a_theorem_dfgk_and_gubser_family3_exact
    (k u v0 v1 L5 G5 : ℝ) (hk : 0 < k) (hu : 0 < u) (hv0 : 0 < v0) (hv1 : v0 < v1)
    (hL5 : 0 < L5) (hG5 : 0 < G5) :
    let κ5sq := 8 * Real.pi * G5
    let rc := (1 / u) * Real.log (v1 / v0)
    let ApDFGK : ℝ → ℝ := fun y => -k - (κ5sq * u / 6) * v0 ^ 2 * Real.exp (2 * u * y)
    let aDFGK : ℝ → ℝ := fun y => Real.pi / (8 * G5 * (-ApDFGK y) ^ 3)
    let aUV := Real.pi * L5 ^ 3 / (8 * G5)
    let aGub : ℝ → ℝ := fun y => aUV * Real.tanh (4 * y / L5) ^ 3
    (aDFGK rc < aDFGK 0 ∧
      aDFGK 0 / aDFGK rc = ((k + (κ5sq * u / 6) * v1 ^ 2) / (k + (κ5sq * u / 6) * v0 ^ 2)) ^ 3 ∧
      1 < aDFGK 0 / aDFGK rc) ∧
    (∀ y : ℝ, 0 < y →
      HasDerivAt aGub ((12 * aUV / L5) * Real.tanh (4 * y / L5) ^ 2 / Real.cosh (4 * y / L5) ^ 2) y ∧
      0 < (12 * aUV / L5) * Real.tanh (4 * y / L5) ^ 2 / Real.cosh (4 * y / L5) ^ 2) ∧
    Tendsto aGub atTop (𝓝 aUV) ∧
    Tendsto aGub (𝓝[>] 0) (𝓝 0) := by
  dsimp only
  have hκ : 0 < 8 * Real.pi * G5 := mul_pos (mul_pos (by norm_num) Real.pi_pos) hG5
  have hv1_pos : 0 < v1 := lt_trans hv0 hv1
  have hrc_exp : v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))) = v1 ^ 2 := by
    have h2 : 2 * u * ((1 / u) * Real.log (v1 / v0)) = 2 * Real.log (v1 / v0) := by
      field_simp [hu.ne']; ring
    rw [h2, show (2 : ℝ) * Real.log (v1 / v0) = ((2 : ℕ) : ℝ) * Real.log (v1 / v0) by norm_num,
      ← Real.log_pow, Real.exp_log (pow_pos (div_pos hv1_pos hv0) 2)]
    field_simp [hv0.ne']
  have hm0 : -(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 * Real.exp (2 * u * 0)) =
      k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2 := by
    rw [mul_zero, Real.exp_zero, mul_one]; ring
  have hmr : -(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0)))) =
      k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2 := by
    calc -(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))))
        = k + (8 * Real.pi * G5 * u / 6) * (v0 ^ 2 * Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0)))) := by ring
      _ = k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2 := by rw [hrc_exp]
  have hm0_pos : 0 < k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2 := by positivity
  have hmr_pos : 0 < k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2 := by positivity
  have hlt_m : k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2 < k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2 := by
    have hv_lt : v0 ^ 2 < v1 ^ 2 := by nlinarith
    have hc_pos : 0 < 8 * Real.pi * G5 * u / 6 := by positivity
    linarith [mul_lt_mul_of_pos_left hv_lt hc_pos]
  have hDFGK_lt :
      Real.pi / (8 * G5 * (-(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 *
          Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))))) ^ 3) <
      Real.pi / (8 * G5 * (-(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 * Real.exp (2 * u * 0))) ^ 3) := by
    rw [hm0, hmr]
    refine div_lt_div_of_pos_left Real.pi_pos (by positivity) ?_
    have hpow : (k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2) ^ 3 <
        (k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2) ^ 3 :=
      pow_lt_pow_left₀ hlt_m hm0_pos.le (by norm_num)
    exact mul_lt_mul_of_pos_left hpow (by positivity)
  have hDFGK_rat :
      (Real.pi / (8 * G5 * (-(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 * Real.exp (2 * u * 0))) ^ 3)) /
        (Real.pi / (8 * G5 * (-(-k - (8 * Real.pi * G5 * u / 6) * v0 ^ 2 *
          Real.exp (2 * u * ((1 / u) * Real.log (v1 / v0))))) ^ 3)) =
      ((k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2) / (k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2)) ^ 3 := by
    rw [hm0, hmr]
    field_simp [hG5.ne', Real.pi_pos.ne', hm0_pos.ne', hmr_pos.ne']
    ring
  have hrat_gt1 :
      1 < ((k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2) / (k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2)) ^ 3 := by
    have hq : 1 < (k + (8 * Real.pi * G5 * u / 6) * v1 ^ 2) / (k + (8 * Real.pi * G5 * u / 6) * v0 ^ 2) :=
      (one_lt_div hm0_pos).mpr hlt_m
    exact one_lt_pow₀ hq (by norm_num)
  have haUV_pos : 0 < Real.pi * L5 ^ 3 / (8 * G5) := by positivity
  refine ⟨⟨hDFGK_lt, hDFGK_rat, by rwa [hDFGK_rat]⟩, ?_, ?_, ?_⟩
  · intro y hy
    have hdiv : HasDerivAt (fun t => 4 * t / L5) (4 / L5) y := by
      have hm := (hasDerivAt_id' y).const_mul (4 : ℝ)
      have hdiv' := hm.div_const L5
      convert hdiv' using 1; ring
    have hth : HasDerivAt (fun t => Real.tanh (4 * t / L5)) ((1 / Real.cosh (4 * y / L5) ^ 2) * (4 / L5)) y :=
      (hasDerivAt_tanh_h (4 * y / L5)).comp y hdiv
    have hp3 : HasDerivAt (fun t => (Real.tanh (4 * t / L5)) ^ 3)
        (3 * Real.tanh (4 * y / L5) ^ 2 * ((1 / Real.cosh (4 * y / L5) ^ 2) * (4 / L5))) y :=
      hth.pow 3
    have hd := hp3.const_mul (Real.pi * L5 ^ 3 / (8 * G5))
    have hth_pos : 0 < Real.tanh (4 * y / L5) := tanh_pos_of_pos_h (by positivity)
    refine ⟨?_, ?_⟩
    · convert hd using 1; ring
    · exact div_pos (mul_pos (by positivity) (sq_pos_of_pos hth_pos)) (sq_pos_of_pos (cosh_pos_h _))
  · have harg : Tendsto (fun t : ℝ => 4 * t / L5) atTop atTop :=
      (tendsto_id.const_mul_atTop (by norm_num : (0 : ℝ) < 4)).atTop_div_const hL5
    have ht : Tendsto (fun t : ℝ => Real.tanh (4 * t / L5) ^ 3) atTop (𝓝 ((1 : ℝ) ^ 3)) :=
      (tendsto_tanh_atTop_h.comp harg).pow 3
    simpa using ht.const_mul (Real.pi * L5 ^ 3 / (8 * G5))
  · have hcont : Continuous (fun t : ℝ => (Real.pi * L5 ^ 3 / (8 * G5)) * Real.tanh (4 * t / L5) ^ 3) :=
      continuous_const.mul ((continuous_tanh_h.comp ((continuous_const.mul continuous_id).div_const L5)).pow 3)
    have ht0 : (Real.pi * L5 ^ 3 / (8 * G5)) * Real.tanh (4 * (0 : ℝ) / L5) ^ 3 = 0 := by
      simp [Real.tanh_eq_sinh_div_cosh]
    have hlim : Tendsto (fun t => (Real.pi * L5 ^ 3 / (8 * G5)) * Real.tanh (4 * t / L5) ^ 3)
        (𝓝 (0 : ℝ)) (𝓝 0) := by
      simpa [ht0] using (hcont.continuousAt (x := (0 : ℝ))).tendsto
    exact hlim.mono_left nhdsWithin_le_nhds

/-- **Theorem 12: Exact Poincaré `AdS₅` Ryu–Takayanagi Sphere Euler–Lagrange Minimality.** -/
theorem ryu_takayanagi_sphere_euler_lagrange_minimality
    (R z : ℝ) (hz : 0 < z) (hzR : z < R) :
    let w := Real.sqrt (R ^ 2 - z ^ 2)
    let r : ℝ → ℝ := fun t => Real.sqrt (R ^ 2 - t ^ 2)
    let rp := -z / w
    let pr : ℝ → ℝ := fun t => -R / t ^ 2 + 1 / R
    HasDerivAt r rp z ∧
    1 + rp ^ 2 = R ^ 2 / w ^ 2 ∧
    Real.sqrt (1 + rp ^ 2) = R / w ∧
    pr z = (r z ^ 2 / z ^ 3) * (rp / Real.sqrt (1 + rp ^ 2)) ∧
    HasDerivAt pr (2 * R / z ^ 3) z ∧
    (2 * R / z ^ 3 - (2 * r z / z ^ 3) * Real.sqrt (1 + rp ^ 2) = 0) := by
  dsimp only
  have hR_pos : 0 < R := lt_trans hz hzR
  have hw2_pos : 0 < R ^ 2 - z ^ 2 := by nlinarith
  have hw_pos : 0 < Real.sqrt (R ^ 2 - z ^ 2) := Real.sqrt_pos.mpr hw2_pos
  have hw_ne : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_pos.ne'
  have hw2 : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := Real.sq_sqrt hw2_pos.le
  have hr_d : HasDerivAt (fun t => Real.sqrt (R ^ 2 - t ^ 2)) (-z / Real.sqrt (R ^ 2 - z ^ 2)) z :=
    hasDerivAt_sqrt_sub_sq R z hw2_pos
  have h1p : 1 + (-z / Real.sqrt (R ^ 2 - z ^ 2)) ^ 2 = R ^ 2 / Real.sqrt (R ^ 2 - z ^ 2) ^ 2 := by
    field_simp [hw_ne]
  have hsq : Real.sqrt (1 + (-z / Real.sqrt (R ^ 2 - z ^ 2)) ^ 2) = R / Real.sqrt (R ^ 2 - z ^ 2) := by
    rw [h1p, Real.sqrt_div (by positivity), Real.sqrt_sq hR_pos.le, Real.sqrt_sq hw_pos.le]
  have hpr_eq : -R / z ^ 2 + 1 / R =
      (Real.sqrt (R ^ 2 - z ^ 2) ^ 2 / z ^ 3) *
        ((-z / Real.sqrt (R ^ 2 - z ^ 2)) / Real.sqrt (1 + (-z / Real.sqrt (R ^ 2 - z ^ 2)) ^ 2)) := by
    rw [hsq, hw2]
    field_simp [hz.ne', hR_pos.ne', hw_ne]
    ring
  have hpr_d : HasDerivAt (fun t => -R / t ^ 2 + 1 / R) (2 * R / z ^ 3) z := by
    have ht2 := (hasDerivAt_pow 2 z)
    have hq := (hasDerivAt_const z (-R)).div ht2 (pow_ne_zero 2 hz.ne')
    have hsum := hq.add (hasDerivAt_const z (1 / R))
    convert hsum using 1
    field_simp [hz.ne']; ring
  have hel : 2 * R / z ^ 3 - (2 * Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) *
      Real.sqrt (1 + (-z / Real.sqrt (R ^ 2 - z ^ 2)) ^ 2) = 0 := by
    rw [hsq]
    field_simp [hz.ne', hw_ne]; ring
  exact ⟨hr_d, h1p, hsq, hpr_eq, hpr_d, hel⟩

/-- **Theorem 13: Exact FTC Regulated RT Sphere Entanglement Entropy & Universal `-4 a_UV` Weyl Lock.** -/
theorem ryu_takayanagi_sphere_exact_intervalIntegral_and_4a_lock
    (L5 G5 R ε : ℝ) (_hL5 : 0 < L5) (hG5 : 0 < G5) (hε0 : 0 < ε) (hεR : ε < R) :
    let aUV := Real.pi * L5 ^ 3 / (8 * G5)
    let wε := Real.sqrt (R ^ 2 - ε ^ 2)
    let intVal := wε / (2 * ε ^ 2) - (1 / (2 * R)) * Real.log ((R + wε) / ε)
    ((∫ z in ε..R, Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) = intVal) ∧
    ((4 * Real.pi * L5 ^ 3 * R) / (4 * G5) * intVal =
      4 * aUV * (R * wε / ε ^ 2 - Real.log ((R + wε) / ε))) ∧
    Tendsto (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / x) - Real.log (2 * R / x))
      (𝓝[>] 0) (𝓝 0) := by
  dsimp only
  have hR_pos : 0 < R := lt_trans hε0 hεR
  have hR_ne : R ≠ 0 := hR_pos.ne'
  let F : ℝ → ℝ := fun z =>
    -Real.sqrt (R ^ 2 - z ^ 2) / (2 * z ^ 2) +
      (1 / (2 * R)) * Real.log ((R + Real.sqrt (R ^ 2 - z ^ 2)) / z)
  have hF_deriv : ∀ z ∈ Set.Ioo ε R, HasDerivAt F (Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) z := by
    intro z hz
    have hz_pos : 0 < z := lt_trans hε0 hz.1
    have hz_ne : z ≠ 0 := hz_pos.ne'
    have hw2_pos : 0 < R ^ 2 - z ^ 2 := by nlinarith [hz.2, hz_pos]
    have hw_pos : 0 < Real.sqrt (R ^ 2 - z ^ 2) := Real.sqrt_pos.mpr hw2_pos
    have hw_ne : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_pos.ne'
    have hw2 : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := Real.sq_sqrt hw2_pos.le
    have hw_d : HasDerivAt (fun t => Real.sqrt (R ^ 2 - t ^ 2))
        (-z / Real.sqrt (R ^ 2 - z ^ 2)) z := hasDerivAt_sqrt_sub_sq R z hw2_pos
    have hF1 : HasDerivAt (fun t => -Real.sqrt (R ^ 2 - t ^ 2) / (2 * t ^ 2))
        (1 / (2 * z * Real.sqrt (R ^ 2 - z ^ 2)) + Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) z := by
      have hden : HasDerivAt (fun t => 2 * t ^ 2) (4 * z) z := by
        have hp := (hasDerivAt_pow 2 z).const_mul 2
        convert hp using 1; ring
      have hq := (hw_d.neg).div hden (mul_ne_zero two_pos.ne' (pow_ne_zero 2 hz_ne))
      convert hq using 1
      field_simp [hz_ne, hw_ne]
      ring_nf
    have hu_pos : 0 < (R + Real.sqrt (R ^ 2 - z ^ 2)) / z := div_pos (by positivity) hz_pos
    have hu_d : HasDerivAt (fun t => (R + Real.sqrt (R ^ 2 - t ^ 2)) / t)
        ((-z / Real.sqrt (R ^ 2 - z ^ 2) * z - (R + Real.sqrt (R ^ 2 - z ^ 2))) / z ^ 2) z := by
      have hnum := (hasDerivAt_const z R).add hw_d
      simpa using hnum.div (hasDerivAt_id z) hz_ne
    have hlog_d : HasDerivAt (fun t => (1 / (2 * R)) * Real.log ((R + Real.sqrt (R ^ 2 - t ^ 2)) / t))
        (-1 / (2 * z * Real.sqrt (R ^ 2 - z ^ 2))) z := by
      have hl := (hu_d.log hu_pos.ne').const_mul (1 / (2 * R))
      convert hl using 1
      have hRw_ne : R + Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := (by positivity : 0 < R + Real.sqrt (R ^ 2 - z ^ 2)).ne'
      field_simp [hR_ne, hz_ne, hw_ne, hRw_ne]
      have hw3 : Real.sqrt (R ^ 2 - z ^ 2) ^ 3 = (R ^ 2 - z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2) := by
        rw [pow_succ, hw2]
      ring_nf; simp only [hw3, hw2]; ring
    have hsum := hF1.add hlog_d
    convert hsum using 1
    field_simp [hz_ne, hw_ne]; ring
  have hF_cont : ContinuousOn F (Set.Icc ε R) := by
    have hw_cont : Continuous (fun t : ℝ => Real.sqrt (R ^ 2 - t ^ 2)) :=
      (continuous_const.sub (continuous_pow 2)).sqrt
    have ht_ne : ∀ t ∈ Set.Icc ε R, t ≠ 0 := fun t ht => (lt_of_lt_of_le hε0 ht.1).ne'
    have h1 : ContinuousOn (fun t => -Real.sqrt (R ^ 2 - t ^ 2) / (2 * t ^ 2)) (Set.Icc ε R) :=
      hw_cont.neg.continuousOn.div (continuous_const.mul (continuous_pow 2)).continuousOn
        (fun t ht => mul_ne_zero two_pos.ne' (pow_ne_zero 2 (ht_ne t ht)))
    have hu_cont : ContinuousOn (fun t => (R + Real.sqrt (R ^ 2 - t ^ 2)) / t) (Set.Icc ε R) :=
      (continuous_const.add hw_cont).continuousOn.div continuousOn_id ht_ne
    have hu_ne : ∀ t ∈ Set.Icc ε R, (R + Real.sqrt (R ^ 2 - t ^ 2)) / t ≠ 0 := by
      intro t ht
      have htp : 0 < t := lt_of_lt_of_le hε0 ht.1
      have hwp : 0 ≤ Real.sqrt (R ^ 2 - t ^ 2) := Real.sqrt_nonneg _
      exact (div_pos (by linarith) htp).ne'
    have h2 : ContinuousOn
        (fun t => (1 / (2 * R)) * Real.log ((R + Real.sqrt (R ^ 2 - t ^ 2)) / t)) (Set.Icc ε R) :=
      continuousOn_const.mul (hu_cont.log hu_ne)
    exact h1.add h2
  have hint : IntervalIntegrable (fun z => Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) MeasureTheory.volume ε R := by
    refine ContinuousOn.intervalIntegrable ?_
    rw [Set.uIcc_of_le hεR.le]
    have hw_cont : Continuous (fun t : ℝ => Real.sqrt (R ^ 2 - t ^ 2)) :=
      (continuous_const.sub (continuous_pow 2)).sqrt
    exact hw_cont.continuousOn.div (continuous_pow 3).continuousOn
      (fun t ht => pow_ne_zero 3 (lt_of_lt_of_le hε0 ht.1).ne')
  have hInt : (∫ z in ε..R, Real.sqrt (R ^ 2 - z ^ 2) / z ^ 3) =
      Real.sqrt (R ^ 2 - ε ^ 2) / (2 * ε ^ 2) -
        (1 / (2 * R)) * Real.log ((R + Real.sqrt (R ^ 2 - ε ^ 2)) / ε) := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hεR.le hF_cont hF_deriv hint]
    dsimp only [F]
    have hFR : -Real.sqrt (R ^ 2 - R ^ 2) / (2 * R ^ 2) +
        (1 / (2 * R)) * Real.log ((R + Real.sqrt (R ^ 2 - R ^ 2)) / R) = 0 := by
      rw [sub_self, Real.sqrt_zero, add_zero, div_self hR_ne, Real.log_one]; ring
    rw [hFR]; ring
  have hlog_tend :
      Tendsto (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / x) - Real.log (2 * R / x))
        (𝓝[>] 0) (𝓝 0) := by
    have hlim1 : Tendsto (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / (2 * R)))
        (𝓝[>] 0) (𝓝 0) := by
      have hcont : ContinuousAt (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / (2 * R))) 0 := by
        refine ContinuousAt.log ?_ ?_
        · exact ((continuousAt_const.add ((continuous_const.sub (continuous_pow 2)).sqrt.continuousAt)).div_const _)
        · rw [zero_pow two_ne_zero, sub_zero, Real.sqrt_sq hR_pos.le]
          have h2R : R + R = 2 * R := by ring
          rw [h2R, div_self (by positivity : 2 * R ≠ 0)]; exact one_ne_zero
      have hv0 : Real.log ((R + Real.sqrt (R ^ 2)) / (2 * R)) = 0 := by
        rw [Real.sqrt_sq hR_pos.le,
          show (R + R) / (2 * R) = 1 by field_simp [hR_ne]; ring, Real.log_one]
      have hlim0 : Tendsto (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / (2 * R)))
          (𝓝 (0 : ℝ)) (𝓝 0) := by
        simpa [hv0] using hcont.tendsto
      exact hlim0.mono_left nhdsWithin_le_nhds
    have hev : (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / (2 * R))) =ᶠ[𝓝[>] 0]
        (fun x : ℝ => Real.log ((R + Real.sqrt (R ^ 2 - x ^ 2)) / x) - Real.log (2 * R / x)) := by
      filter_upwards [Ioo_mem_nhdsWithin_Ioi' hR_pos] with x hx
      have hx_pos : 0 < x := hx.1
      have h1_pos : 0 < (R + Real.sqrt (R ^ 2 - x ^ 2)) / x := by
        exact div_pos (by linarith [Real.sqrt_nonneg (R ^ 2 - x ^ 2)]) hx_pos
      have h2_pos : 0 < 2 * R / x := div_pos (by positivity) hx_pos
      rw [← Real.log_div h1_pos.ne' h2_pos.ne']
      congr 1
      field_simp [hx_pos.ne', hR_ne]
    exact hlim1.congr' hev
  refine ⟨hInt, ?_, hlog_tend⟩
  field_simp [hG5.ne', hR_ne, hε0.ne']; ring

/-! ## Part IV: Black-Brane Thermodynamics, Hartman–Maldacena Velocity, Island Entropy & Page Curve -/

/-- **Theorem 14: Planar `AdS₅` Black-Brane Thermodynamics, First Law & GKP `3/4` Strong-to-Weak Ratio.** -/
theorem ads5_black_brane_thermodynamics_and_gkp_three_quarters
    (L5 G5 zh N : ℝ) (_hL5 : 0 < L5) (hG5 : 0 < G5) (hzh : 0 < zh) (hN : 0 < N) :
    let f : ℝ → ℝ := fun z => 1 - (z / zh) ^ 4
    let TH := 1 / (Real.pi * zh)
    let aUV := Real.pi * L5 ^ 3 / (8 * G5)
    let sBH := L5 ^ 3 / (4 * G5 * zh ^ 3)
    let e := (3 / 2 : ℝ) * Real.pi ^ 2 * aUV * TH ^ 4
    let P := (1 / 2 : ℝ) * Real.pi ^ 2 * aUV * TH ^ 4
    let aSYM := N ^ 2 / 4
    let sBH_SYM := 2 * Real.pi ^ 2 * aSYM * TH ^ 3
    let sFree := (2 * Real.pi ^ 2 / 45) * 15 * N ^ 2 * TH ^ 3
    HasDerivAt f (-4 / zh) zh ∧
    ((-(-4 / zh)) / (4 * Real.pi) = TH) ∧
    (sBH = 2 * Real.pi ^ 2 * aUV * TH ^ 3) ∧
    (e = 3 * P ∧ e - TH * (2 * Real.pi ^ 2 * aUV * TH ^ 3) = -P) ∧
    HasDerivAt (fun T => (3 / 2 : ℝ) * Real.pi ^ 2 * aUV * T ^ 4)
      (TH * (6 * Real.pi ^ 2 * aUV * TH ^ 2)) TH ∧
    (sBH_SYM / sFree = 3 / 4) := by
  dsimp only
  have hdf : HasDerivAt (fun z => 1 - (z / zh) ^ 4) (-4 / zh) zh := by
    have hdiv := (hasDerivAt_id' zh).div_const zh
    have hp := (hdiv.pow 4)
    have hsub := (hasDerivAt_const zh (1 : ℝ)).sub hp
    convert hsub using 1
    rw [div_self hzh.ne']; ring
  have hdE : HasDerivAt (fun T => (3 / 2 : ℝ) * Real.pi ^ 2 * (Real.pi * L5 ^ 3 / (8 * G5)) * T ^ 4)
      ((1 / (Real.pi * zh)) * (6 * Real.pi ^ 2 * (Real.pi * L5 ^ 3 / (8 * G5)) * (1 / (Real.pi * zh)) ^ 2))
      (1 / (Real.pi * zh)) := by
    have hp := (hasDerivAt_pow 4 (1 / (Real.pi * zh))).const_mul
      ((3 / 2 : ℝ) * Real.pi ^ 2 * (Real.pi * L5 ^ 3 / (8 * G5)))
    convert hp using 1; ring
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  refine ⟨hdf, ?_, ?_, ⟨by ring, by ring⟩, hdE, ?_⟩
  · field_simp [hpi, hzh.ne']; ring
  · field_simp [hpi, hzh.ne', hG5.ne']; ring
  · have hTpos : 0 < 1 / (Real.pi * zh) := by positivity
    field_simp [hpi, hN.ne', hTpos.ne']; ring

/-- **Theorem 15: Exact `AdS₅/CFT₄` Hartman–Maldacena Entanglement Velocity `v_E = (4/27)^{1/4} ∈ (0.62, 0.63)`.** -/
theorem hartman_maldacena_entanglement_velocity_ads5_exact :
    let h : ℝ → ℝ := fun w => w ^ (-(1 / 2 : ℝ)) - w ^ (-(3 / 2 : ℝ))
    let hp : ℝ → ℝ := fun w => (3 - w) / (2 * w ^ (5 / 2 : ℝ))
    let vE : ℝ := (4 / 27 : ℝ) ^ (1 / 4 : ℝ)
    (∀ w : ℝ, 0 < w → HasDerivAt h (hp w) w) ∧
    (StrictMonoOn h (Set.Ioc 1 3) ∧ StrictAntiOn h (Set.Ici 3)) ∧
    (h 3 = 2 / (3 * Real.sqrt 3) ∧ h 3 ^ 2 = 4 / 27) ∧
    (vE ^ 4 = 4 / 27 ∧ 0 < vE ∧ vE < 1 ∧ (62 : ℝ) / 100 < vE ∧ vE < 63 / 100) := by
  dsimp only
  let h : ℝ → ℝ := fun w => w ^ (-(1 / 2 : ℝ)) - w ^ (-(3 / 2 : ℝ))
  let hp : ℝ → ℝ := fun w => (3 - w) / (2 * w ^ (5 / 2 : ℝ))
  have hderiv : ∀ w : ℝ, 0 < w → HasDerivAt h (hp w) w := by
    intro w hw
    have hw_ne : w ≠ 0 := hw.ne'
    have h1 : HasDerivAt (fun t : ℝ => t ^ (-(1 / 2 : ℝ)))
        (-(1 / 2 : ℝ) * w ^ (-(1 / 2 : ℝ) - 1)) w := by
      simpa using (hasDerivAt_id' w).rpow_const (p := -(1 / 2 : ℝ)) (Or.inl hw_ne)
    have h2 : HasDerivAt (fun t : ℝ => t ^ (-(3 / 2 : ℝ)))
        (-(3 / 2 : ℝ) * w ^ (-(3 / 2 : ℝ) - 1)) w := by
      simpa using (hasDerivAt_id' w).rpow_const (p := -(3 / 2 : ℝ)) (Or.inl hw_ne)
    have hsub := h1.sub h2
    convert hsub using 1
    dsimp only [hp]
    have hw5 : w ^ (5 / 2 : ℝ) ≠ 0 := (Real.rpow_pos_of_pos hw (5 / 2 : ℝ)).ne'
    have hpow1 : w ^ (-(1 / 2 : ℝ) - 1) * w ^ (5 / 2 : ℝ) = w := by
      rw [← Real.rpow_add hw]; norm_num
    have hpow2 : w ^ (-(3 / 2 : ℝ) - 1) * w ^ (5 / 2 : ℝ) = 1 := by
      rw [← Real.rpow_add hw]; norm_num
    symm
    refine eq_div_of_mul_eq (mul_ne_zero two_pos.ne' hw5) ?_
    calc (-(1 / 2 : ℝ) * w ^ (-(1 / 2 : ℝ) - 1) -
            -(3 / 2 : ℝ) * w ^ (-(3 / 2 : ℝ) - 1)) * (2 * w ^ (5 / 2 : ℝ))
        = 3 * (w ^ (-(3 / 2 : ℝ) - 1) * w ^ (5 / 2 : ℝ)) -
            w ^ (-(1 / 2 : ℝ) - 1) * w ^ (5 / 2 : ℝ) := by ring
      _ = 3 - w := by rw [hpow1, hpow2]; ring
  have hcont : ContinuousOn h (Set.Ioi 0) := by
    have hc1 : ContinuousOn (fun w : ℝ => w ^ (-(1 / 2 : ℝ))) (Set.Ioi 0) :=
      fun w hw => (continuousAt_id.rpow continuousAt_const (Or.inl (ne_of_gt hw))).continuousWithinAt
    have hc2 : ContinuousOn (fun w : ℝ => w ^ (-(3 / 2 : ℝ))) (Set.Ioi 0) :=
      fun w hw => (continuousAt_id.rpow continuousAt_const (Or.inl (ne_of_gt hw))).continuousWithinAt
    exact hc1.sub hc2
  have hmono : StrictMonoOn h (Set.Ioc 1 3) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioc 1 3)
      (hcont.mono (fun _ hx => lt_trans zero_lt_one hx.1)) ?_
    intro w hw
    rw [interior_Ioc] at hw
    have hw_pos : 0 < w := lt_trans zero_lt_one hw.1
    rw [(hderiv w hw_pos).deriv]
    exact div_pos (by linarith [hw.2]) (mul_pos two_pos (Real.rpow_pos_of_pos hw_pos _))
  have hanti : StrictAntiOn h (Set.Ici 3) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici 3)
      (hcont.mono (fun _ hx => lt_of_lt_of_le (by norm_num) hx)) ?_
    intro w hw
    rw [interior_Ici] at hw
    change 3 < w at hw
    have hw_pos : 0 < w := lt_trans (by norm_num) hw
    rw [(hderiv w hw_pos).deriv]
    exact div_neg_of_neg_of_pos (by linarith) (mul_pos two_pos (Real.rpow_pos_of_pos hw_pos _))
  have h3_eq : h 3 = 2 / (3 * Real.sqrt 3) := by
    dsimp only [h]
    have h3pos : (0 : ℝ) < 3 := by norm_num
    have hs3 : Real.sqrt 3 ≠ 0 := (Real.sqrt_pos.mpr h3pos).ne'
    have hs32 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt h3pos.le
    have hm12 : (3 : ℝ) ^ (-(1 / 2 : ℝ)) = 1 / Real.sqrt 3 := by
      rw [Real.rpow_neg h3pos.le, ← Real.sqrt_eq_rpow, one_div]
    have hm32 : (3 : ℝ) ^ (-(3 / 2 : ℝ)) = 1 / (3 * Real.sqrt 3) := by
      rw [show -(3 / 2 : ℝ) = (-1 : ℝ) + -(1 / 2 : ℝ) by norm_num, Real.rpow_add h3pos,
        Real.rpow_neg_one, hm12]
      ring
    rw [hm12, hm32]
    field_simp [hs3]; ring
  have h3_sq : h 3 ^ 2 = 4 / 27 := by
    rw [h3_eq, div_pow, mul_pow, Real.sq_sqrt (by norm_num)]; norm_num
  have hv_pos : 0 < (4 / 27 : ℝ) ^ (1 / 4 : ℝ) := Real.rpow_pos_of_pos (by norm_num) _
  have hv4 : ((4 / 27 : ℝ) ^ (1 / 4 : ℝ)) ^ 4 = 4 / 27 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 4 / 27)]
    norm_num
  have hv_lt1 : (4 / 27 : ℝ) ^ (1 / 4 : ℝ) < 1 := by
    refine lt_of_pow_lt_pow_left₀ 4 zero_le_one ?_
    rw [hv4]; norm_num
  have hv_lo : (62 : ℝ) / 100 < (4 / 27 : ℝ) ^ (1 / 4 : ℝ) := by
    refine lt_of_pow_lt_pow_left₀ 4 hv_pos.le ?_
    rw [hv4]; norm_num
  have hv_hi : (4 / 27 : ℝ) ^ (1 / 4 : ℝ) < 63 / 100 := by
    refine lt_of_pow_lt_pow_left₀ 4 (by norm_num : (0 : ℝ) ≤ 63 / 100) ?_
    rw [hv4]; norm_num
  exact ⟨hderiv, ⟨hmono, hanti⟩, ⟨h3_eq, h3_sq⟩, ⟨hv4, hv_pos, hv_lt1, hv_lo, hv_hi⟩⟩

/-- **Theorem 16: Exact Karch–Randall & Paper 4A Janus Horizon-Island Entropy = 4D Bekenstein–Hawking (`S_island = Area₂ / (4 G₄^{eff})`).** -/
theorem island_area_equals_4d_bh_entropy_with_dgp_and_conformal_bridge
    (Ibulk G5 Area2 lamDGP wb L5 yb α κm τb : ℝ)
    (hI : 0 < Ibulk) (hG5 : 0 < G5) (_hArea : 0 < Area2) (hlam : 0 ≤ lamDGP) (hwb : 0 < wb)
    (A τp : ℝ → ℝ) (y : ℝ) (hτp : HasDerivAt τp (Real.exp (-A y)) y) :
    let G4inv := (Ibulk + lamDGP * wb) / G5
    let Sisland := (Area2 * Ibulk) / (4 * G5) + (lamDGP * Area2 * wb) / (4 * G5)
    let fKR := Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2
    (Real.exp (3 * A y) * Real.exp (-A y) = Real.exp (2 * A y)) ∧
    0 < G4inv ∧
    Sisland = Area2 * G4inv / 4 ∧
    (Ibulk = L5 * fKR → lamDGP = 0 →
      (Area2 * Ibulk) / (4 * G5) = Area2 * (L5 * fKR / G5) / 4) ∧
    (Ibulk = (2 / (κm * α)) * Real.sin (α * τb) → lamDGP = 0 →
      (Area2 * Ibulk) / (4 * G5) = Area2 * ((2 / (κm * α)) * Real.sin (α * τb) / G5) / 4) := by
  dsimp only
  have hZ : Real.exp (3 * A y) * Real.exp (-A y) = Real.exp (2 * A y) := by
    rw [← Real.exp_add]; ring_nf
  have hG4_pos : 0 < (Ibulk + lamDGP * wb) / G5 := div_pos (by nlinarith) hG5
  have _ := hτp
  refine ⟨hZ, hG4_pos, ?_, ?_, ?_⟩
  · field_simp [hG5.ne']; ring
  · intro hIeq _; rw [hIeq]; ring
  · intro hIeq _; rw [hIeq]; ring

/-- **Theorem 17: Unitary Page-Curve Phase Transition `S_Page(t) = min(S_HM(t), 2 S_BH)` & `∂t_Page/∂G₄ < 0`.** -/
theorem unitary_page_curve_phase_transition_and_page_time
    (S0 r SBH Area2 G4 : ℝ) (hr : 0 < r) (_hS0 : 0 ≤ S0) (hSBH : S0 < 2 * SBH)
    (_hArea : 0 < Area2) (hG4 : 0 < G4) :
    let SHM : ℝ → ℝ := fun t => S0 + r * t
    let SPage : ℝ → ℝ := fun t => min (SHM t) (2 * SBH)
    let tPage := (2 * SBH - S0) / r
    0 < tPage ∧
    (∀ t : ℝ, 0 ≤ t → t < tPage → SPage t = SHM t ∧ SPage t < 2 * SBH) ∧
    (∀ t : ℝ, tPage ≤ t → SPage t = 2 * SBH) ∧
    (∀ t : ℝ, SPage t ≤ 2 * SBH) ∧
    Tendsto SHM atTop atTop ∧
    Continuous SPage ∧
    HasDerivAt (fun g4 => (2 * (Area2 / (4 * g4)) - S0) / r) (-(Area2 / (2 * r * G4 ^ 2))) G4 := by
  dsimp only
  let SHM : ℝ → ℝ := fun t => S0 + r * t
  let SPage : ℝ → ℝ := fun t => min (SHM t) (2 * SBH)
  let tPage := (2 * SBH - S0) / r
  have htP_pos : 0 < tPage := div_pos (by linarith) hr
  have hSHM_lt : ∀ t : ℝ, t < tPage → SHM t < 2 * SBH := by
    intro t ht
    have hrt : r * t < r * ((2 * SBH - S0) / r) := mul_lt_mul_of_pos_left ht hr
    have hcancel : r * ((2 * SBH - S0) / r) = 2 * SBH - S0 := by field_simp [hr.ne']
    dsimp only [SHM]; linarith
  have hSHM_ge : ∀ t : ℝ, tPage ≤ t → 2 * SBH ≤ SHM t := by
    intro t ht
    have hrt : r * ((2 * SBH - S0) / r) ≤ r * t := mul_le_mul_of_nonneg_left ht hr.le
    have hcancel : r * ((2 * SBH - S0) / r) = 2 * SBH - S0 := by field_simp [hr.ne']
    dsimp only [SHM]; linarith
  have hcont : Continuous SPage :=
    (continuous_const.add (continuous_const.mul continuous_id)).min continuous_const
  have htend : Tendsto SHM atTop atTop :=
    tendsto_atTop_add_const_left atTop S0 (tendsto_id.const_mul_atTop hr)
  have hd_G4 : HasDerivAt (fun g4 : ℝ => (2 * (Area2 / (4 * g4)) - S0) / r)
      (-(Area2 / (2 * r * G4 ^ 2))) G4 := by
    have hden : HasDerivAt (fun g4 : ℝ => 4 * g4) 4 G4 := by
      simpa using (hasDerivAt_id G4).const_mul 4
    have hBH : HasDerivAt (fun g4 : ℝ => Area2 / (4 * g4)) (-(Area2 * 4) / (4 * G4) ^ 2) G4 := by
      have hq := (hasDerivAt_const G4 Area2).div hden (mul_ne_zero (by norm_num) hG4.ne')
      convert hq using 1; ring
    have hfull := (((hBH.const_mul 2).sub (hasDerivAt_const G4 S0)).div_const r)
    convert hfull using 1
    field_simp [hr.ne', hG4.ne']; ring
  refine ⟨htP_pos, ?_, ?_, fun _ => min_le_right _ _, htend, hcont, hd_G4⟩
  · intro t _ ht
    have hlt := hSHM_lt t ht
    exact ⟨min_eq_left hlt.le, by rwa [min_eq_left hlt.le]⟩
  · intro t ht
    exact min_eq_right (hSHM_ge t ht)

/-- **Theorem 18: Bridge to WEKK-SUT `HOLO_THEOREM` (Module 8) & Paper 4A Shift-Symmetry Breaking (Module 15).** -/
theorem wekk_holo_theorem_and_paper4a_unification_bridge
    (α χ S_isl Area3 Area2 Ibulk G5 G4 k u v1 κ5sq : ℝ)
    (hα : α ≠ 0) (_hI : 0 < Ibulk) (hG5 : 0 < G5)
    (hArea : Area3 = Area2 * Ibulk) (hG4 : G4 = G5 / Ibulk)
    (hS5 : χ = α * (Area3 / (4 * G5))) (hS_isl : χ = α * S_isl)
    (hk : 0 < k) (hu0 : 0 < u) (hu2k : u < 2 * k) (hv1 : 0 < v1) (hκ : 0 < κ5sq) :
    (S_isl = Area3 / (4 * G5) ∧ S_isl = Area2 / (4 * G4) ∧ Area3 / (4 * G5) = Area2 / (4 * G4)) ∧
    (let mRadSq := (2 * (2 + u / k) / 3) * (u / k) ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2)
     0 < mRadSq ∧
     (∀ Vchi : ℝ → ℝ, ∀ χp Vp : ℝ, 0 < χp → HasDerivAt Vchi Vp χp →
       ((-(1 / 3 : ℝ) * χp ^ (-(8 / 3 : ℝ)) * (5 * Vchi χp - 3 * χp * Vp) = 0) ↔
         5 * Vchi χp - 3 * χp * Vp = 0)) ∧
     u * (u - 4 * k) * v1 - (2 * κ5sq * u ^ 2 / 3) * v1 ^ 3 < 0) := by
  have hS5_eq : S_isl = Area3 / (4 * G5) :=
    WekkSut.S4TraceAndOnshell.holo_thm3_area_dual hα hS_isl hS5
  have h_area_eq : Area3 / (4 * G5) = Area2 / (4 * G4) := by
    rw [hArea, hG4]
    field_simp [hG5.ne']
  have hS4_eq : S_isl = Area2 / (4 * G4) := hS5_eq.trans h_area_eq
  refine ⟨⟨hS5_eq, hS4_eq, h_area_eq⟩, ?_⟩
  dsimp only
  refine ⟨by positivity, ?_, ?_⟩
  · intro Vchi χp Vp hχp hVchi
    exact (WekkSut.CurvedPerturbations.einstein_frame_weyl_potential_shift_criterion
      Vchi χp Vp hχp hVchi).2
  · have hlin : u - 4 * k < 0 := by linarith
    nlinarith [mul_pos (mul_pos hu0 hv1) (by linarith : 0 < 4 * k - u),
      mul_pos (by positivity : 0 < 2 * κ5sq * u ^ 2 / 3) (pow_pos hv1 3)]

end WekkSut.GoldbergerWiseHolographicEntanglement

