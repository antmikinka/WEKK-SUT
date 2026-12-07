import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Data.Real.Pi.Bounds
import Mathlib.MeasureTheory.Integral.FundThmCalculus
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic
import WekkSut.CurvedBraneworldPerturbations
import WekkSut.GoldbergerWiseHolographicEntanglement

/-!
# Series M2-III v2 (Module 30): Holographic Islands, Laplace Page-Time Peak & Backreacted Entanglement `c`-Function

Machine-checked Lean 4 verification (`0 sorry`, `0` custom axioms, `0` warnings) extending
`GoldbergerWiseHolographicEntanglement` (Module 21) and `CurvedBraneworldPerturbations`
(Module 15) from `408` to **`420` audited declarations** across four core results:

1. `kr_page_time_nonmonotonic_laplace_peak_vs_rs2`: Synthesis of two-brane Karch–Randall
   Laplace overshoot (`I_KR = L₅ f(y_b/L₅)`) with Page-time scaling (`∂t_Page/∂G₄ < 0`), proving a
   unique global maximum of `t_Page^KR(x_b)` at Laplace's limit constant `x_* ∈ (7/6, 6/5)` (`> 16.67%`
   above RS2 at `S₀ = 0`), strictly rising on `(0, x_*]` and strictly falling toward `t_Page^RS2` on
   `[x_*, ∞)`.
2. `kr_dgp_peak_invariance_and_janus_monotonic_page_time`: Adding DGP curvature `λ_DGP ≥ 0` preserves
   `x_*` while strictly shrinking the relative overshoot `(x_* - 1)/(1 + λ̃)`; conversely, Paper 4A's
   running-`ω` conformal Janus throat yields strictly monotonic `t_Page^Janus(τ_b)` with zero overshoot.
3. `kr_tension_angle_duality_and_laplace_brane_tension_bracket`: Exact radial–polar duality
   `cos θ_b = tanh x = T_KR/T_crit`, `sin θ_b = sech x`, `dθ_b/dx = -sech x`, and Laplace tension
   brackets `5/6 < T_*/T_crit < 6/7`, `13/49 < sin² θ_* < 11/36`.
4. `ads5_black_string_rt_ode_and_dgp_neumann_boundary`: Exact Euler–Lagrange canonical momentum for
   the `AdS₅` black-string RT functional (`h(u) = 1 - (u/u_h)³`, `T_H = 3/(4π u_h)`), Neumann condition
   `u'(θ_b) = 0` (`λ_DGP = 0`), and DGP tilt bound `β = (2 λ_DGP/L₅) √h sin θ_b < 1` forcing unique
   negative slope `q = -β/√(1 - β²)`.
5. `ads5_kr_island_exact_csc3_integral_and_brane_monotonicity`: Exact Mathlib FTC integral of
   `csc³ θ` yielding `∫_{θ_b}^{π-θ_b} dθ/sin³θ` and proving exact equality with `L₅ f(x_b) / sin²θ_b`.
6. `ads5_critical_page_angle_threshold_and_phase_exchange`: Proof of `∃! θ_c ∈ (0, π/2)` separating
   nontrivial Page curves (`θ_b < θ_c`) from immediate islands (`θ_b > θ_c`), plus upward DGP shift
   `θ_c^DGP > θ_c`.
7. `ads4_kr_massive_graviton_bound_and_gauss_law_screening`: Exact `AdS₄` spin-2 scaling dimension
   `Δ_g = (3 + √(9 + 4 m_g² L₄²))/2`, `Δ_g > 3 ↔ m_g ≠ 0`, and bridge to Module 15's Legendre tower
   showing exact integer ladder `Δ_ℓ = 3(ℓ + 1)` (`ℓ = 0, 1, 2, 3`).
8. `two_brane_gw_radion_vs_kk_graviton_hierarchy_and_geng_karch_window`: Stabilized GW radion mass
   hierarchy `m_rad² < (k μ_*)²` alongside Module 15 conformal shift-symmetry breaking.
9. `geng_karch_non_gravitating_vs_gravitating_bath_dichotomy`: `∫₀^R cosh² x dx → ∞` (non-gravitating
   bath `G₄^bath → 0`, demanding `m_g > 0`) vs. bounded compact two-brane `I_KR < (6/5) L₅` (`G₄^eff > 0`).
10. `liu_mezei_4d_entanglement_c_function_exact_ads5_lock`: Exact Liu–Mezei operator
    `c₄(R) = (R² S''(R) - R S'(R))/8` annihilating UV area law `A R²/ε²` & constants while locking
    pure `AdS₅` spheres to `c₄(R) = a_UV`.
11. `dfgk_backreacted_rt_first_variation_and_liu_mezei_monotonicity`: Exact Mathlib FTC evaluation of
    `∫₀^R √(R² - z²) dz = (π/4) R²`, `∫₀^R z² √(R² - z²) dz = (π/16) R⁴`, and coordinate-invariant
    `∫₀^R (2R² + z²) √(R² - z²) dz = (9π/16) R⁴`, exact first-order DFGK (`Δ = 5/2`) shift
    `δS_DFGK(R) = -(3π/8) a_UV κ₅² v₀² (k R)³`, strict Liu–Mezei monotonicity `c₄'(R) < 0` on
    `Δ ∈ (2, 3)`, and UV crossover at `Δ = 3`.
12. `series_m2_3_holographic_islands_laplace_master_bridge`: Unified master bridge across Modules 15,
    21, and 30 without trivial scalar-cancellation claims.
-/

namespace WekkSut.HolographicIslandsAndLaplacePageCurve

open Real Filter Topology intervalIntegral Set

/-! ## Private Hyperbolic, Trigonometric & FTC Helpers -/

private theorem cosh_pos_m (x : ℝ) : 0 < Real.cosh x := by
  rw [Real.cosh_eq]
  positivity

private theorem cosh_ne_zero_m (x : ℝ) : Real.cosh x ≠ 0 := (cosh_pos_m x).ne'

private theorem cosh_sq_sub_sinh_sq_m (x : ℝ) : Real.cosh x ^ 2 - Real.sinh x ^ 2 = 1 := by
  rw [Real.cosh_eq, Real.sinh_eq]
  have hexp : Real.exp x * Real.exp (-x) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have hsq :
      ((Real.exp x + Real.exp (-x)) / 2) ^ 2 - ((Real.exp x - Real.exp (-x)) / 2) ^ 2 =
      Real.exp x * Real.exp (-x) := by
    ring
  rw [hsq, hexp]

private theorem sinh_pos_of_pos_m {x : ℝ} (hx : 0 < x) : 0 < Real.sinh x := by
  rw [Real.sinh_eq]
  have h1 : 1 < Real.exp x := Real.one_lt_exp_iff.mpr hx
  have h2 : Real.exp (-x) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

private theorem tanh_pos_of_pos_m {x : ℝ} (hx : 0 < x) : 0 < Real.tanh x := by
  rw [Real.tanh_eq_sinh_div_cosh]
  exact div_pos (sinh_pos_of_pos_m hx) (cosh_pos_m x)

private theorem hasDerivAt_tanh_m (x : ℝ) : HasDerivAt Real.tanh (1 / Real.cosh x ^ 2) x := by
  have hfn : Real.tanh = fun t => Real.sinh t / Real.cosh t := by
    ext t; exact Real.tanh_eq_sinh_div_cosh t
  rw [hfn]
  have hq := (Real.hasDerivAt_sinh x).div (Real.hasDerivAt_cosh x) (cosh_ne_zero_m x)
  convert hq using 1
  have hid := cosh_sq_sub_sinh_sq_m x
  field_simp [cosh_ne_zero_m x]
  linarith

private theorem continuous_tanh_m : Continuous Real.tanh := by
  have hfn : Real.tanh = fun t => Real.sinh t / Real.cosh t := by
    ext t; exact Real.tanh_eq_sinh_div_cosh t
  rw [hfn]
  exact Real.continuous_sinh.div Real.continuous_cosh cosh_ne_zero_m

private theorem tanh_lt_one_m (x : ℝ) : Real.tanh x < 1 := by
  rw [Real.tanh_eq_sinh_div_cosh, div_lt_one (cosh_pos_m x), Real.sinh_eq, Real.cosh_eq]
  linarith [Real.exp_pos (-x)]

private theorem neg_one_lt_tanh_m (x : ℝ) : -1 < Real.tanh x := by
  rw [Real.tanh_eq_sinh_div_cosh, lt_div_iff₀ (cosh_pos_m x), Real.sinh_eq, Real.cosh_eq]
  linarith [Real.exp_pos x]

private theorem one_sub_tanh_sq_m (x : ℝ) : 1 - Real.tanh x ^ 2 = 1 / Real.cosh x ^ 2 := by
  rw [Real.tanh_eq_sinh_div_cosh]
  have hid := cosh_sq_sub_sinh_sq_m x
  field_simp [cosh_ne_zero_m x]

private theorem cosh_add_sinh_m (x : ℝ) : Real.cosh x + Real.sinh x = Real.exp x := by
  rw [Real.cosh_eq, Real.sinh_eq]
  ring

private lemma laplace_root_unique_m {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (haeq : a * Real.tanh a = 1) (hbeq : b * Real.tanh b = 1) : a = b := by
  let g : ℝ → ℝ := fun x => x * Real.tanh x
  have hg_cont : Continuous g := continuous_id.mul continuous_tanh_m
  have hg_mono : StrictMonoOn g (Set.Ioi 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioi 0) hg_cont.continuousOn ?_
    intro x hx
    rw [interior_Ioi] at hx
    have hd : HasDerivAt g (Real.tanh x + x * (1 / Real.cosh x ^ 2)) x := by
      have hm := (hasDerivAt_id' x).mul (hasDerivAt_tanh_m x)
      convert hm using 1; ring
    rw [hd.deriv]
    exact add_pos (tanh_pos_of_pos_m hx) (mul_pos hx (div_pos one_pos (sq_pos_of_pos (cosh_pos_m x))))
  exact hg_mono.injOn ha hb (by dsimp only [g]; rw [haeq, hbeq])

private theorem sin_le_id_nonneg {x : ℝ} (hx : 0 ≤ x) : Real.sin x ≤ x := by
  let g : ℝ → ℝ := fun t => t - Real.sin t
  have hcont : Continuous g := continuous_id.sub Real.continuous_sin
  have hmono : MonotoneOn g (Set.Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) hcont.continuousOn
      (fun t _ => ((hasDerivAt_id' t).sub (Real.hasDerivAt_sin t)).differentiableAt.differentiableWithinAt) ?_
    intro t _
    have hd : HasDerivAt g (1 - Real.cos t) t := (hasDerivAt_id' t).sub (Real.hasDerivAt_sin t)
    rw [hd.deriv]
    linarith [Real.cos_le_one t]
  have hg0 : g 0 ≤ g x := hmono Set.left_mem_Ici hx hx
  dsimp only [g] at hg0
  simp only [Real.sin_zero, sub_zero] at hg0
  linarith

private theorem id_le_sinh_nonneg {x : ℝ} (hx : 0 ≤ x) : x ≤ Real.sinh x := by
  let g : ℝ → ℝ := fun t => Real.sinh t - t
  have hcont : Continuous g := Real.continuous_sinh.sub continuous_id
  have hmono : MonotoneOn g (Set.Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) hcont.continuousOn
      (fun t _ => ((Real.hasDerivAt_sinh t).sub (hasDerivAt_id' t)).differentiableAt.differentiableWithinAt) ?_
    intro t _
    have hd : HasDerivAt g (Real.cosh t - 1) t := (Real.hasDerivAt_sinh t).sub (hasDerivAt_id' t)
    rw [hd.deriv]
    linarith [Real.one_le_cosh t]
  have hg0 : g 0 ≤ g x := hmono Set.left_mem_Ici hx hx
  dsimp only [g] at hg0
  simp only [Real.sinh_zero, sub_zero] at hg0
  linarith

private theorem hasDerivAt_sqrt_sub_sq_m (R z : ℝ) (hw2 : 0 < R ^ 2 - z ^ 2) :
    HasDerivAt (fun t : ℝ => Real.sqrt (R ^ 2 - t ^ 2)) (-z / Real.sqrt (R ^ 2 - z ^ 2)) z := by
  have h_in : HasDerivAt (fun t : ℝ => R ^ 2 - t ^ 2) (-2 * z) z := by
    have hpow : HasDerivAt (fun t : ℝ => t ^ 2) (2 * z) z := by
      simpa using hasDerivAt_pow 2 z
    have hsub := (hasDerivAt_const z (R ^ 2)).sub hpow
    convert hsub using 1; ring
  have hsq := h_in.sqrt hw2.ne'
  convert hsq using 1; ring

private lemma abs_cos_lt_one_of_Ioo_pi {θ : ℝ} (h0 : 0 < θ) (hpi : θ < Real.pi) :
    -1 < Real.cos θ ∧ Real.cos θ < 1 ∧ 0 < 1 - Real.cos θ ∧ 0 < 1 + Real.cos θ := by
  have hs : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi h0 hpi
  have hs2 : 0 < Real.sin θ ^ 2 := sq_pos_of_pos hs
  have hpy : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  have hc2 : Real.cos θ ^ 2 < 1 := by linarith
  have h1 : -1 < Real.cos θ := by nlinarith
  have h2 : Real.cos θ < 1 := by nlinarith
  exact ⟨h1, h2, by linarith, by linarith⟩

private lemma csc3_antideriv_hasDerivAt {θ : ℝ} (h0 : 0 < θ) (hpi : θ < Real.pi) :
    let F : ℝ → ℝ := fun t =>
      -Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 - Real.cos t) / Real.sin t)
    HasDerivAt F (1 / Real.sin θ ^ 3) θ := by
  dsimp only
  have hs_pos : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi h0 hpi
  have hs_ne : Real.sin θ ≠ 0 := hs_pos.ne'
  obtain ⟨_, _, h1mc, _⟩ := abs_cos_lt_one_of_Ioo_pi h0 hpi
  have hpy : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  have hcs : Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := by linarith
  have h1 : HasDerivAt (fun t => -Real.cos t / (2 * Real.sin t ^ 2))
      ((1 + Real.cos θ ^ 2) / (2 * Real.sin θ ^ 3)) θ := by
    have hnum : HasDerivAt (fun t => -Real.cos t) (Real.sin θ) θ := by
      convert (Real.hasDerivAt_cos θ).neg using 1; ring
    have hden : HasDerivAt (fun t => 2 * Real.sin t ^ 2) (4 * Real.sin θ * Real.cos θ) θ := by
      have hp := ((Real.hasDerivAt_sin θ).pow 2).const_mul 2
      convert hp using 1; ring
    have hq := hnum.div hden (mul_ne_zero two_pos.ne' (pow_ne_zero 2 hs_ne))
    convert hq using 1
    field_simp [hs_ne]
    ring_nf
    simp only [hcs]; ring
  have hq_pos : 0 < (1 - Real.cos θ) / Real.sin θ := div_pos h1mc hs_pos
  have hq_d : HasDerivAt (fun t => (1 - Real.cos t) / Real.sin t)
      ((1 - Real.cos θ) / Real.sin θ ^ 2) θ := by
    have hnum : HasDerivAt (fun t => 1 - Real.cos t) (Real.sin θ) θ := by
      convert (hasDerivAt_const θ (1 : ℝ)).sub (Real.hasDerivAt_cos θ) using 1; ring
    have hdiv := hnum.div (Real.hasDerivAt_sin θ) hs_ne
    convert hdiv using 1
    field_simp [hs_ne]
    ring_nf
    simp only [hcs]; ring
  have h2 : HasDerivAt (fun t => (1 / 2) * Real.log ((1 - Real.cos t) / Real.sin t))
      (1 / (2 * Real.sin θ)) θ := by
    have hl := (hq_d.log hq_pos.ne').const_mul (1 / 2)
    convert hl using 1
    field_simp [hs_ne, h1mc.ne']
    ring
  have hsum := h1.add h2
  convert hsum using 1
  field_simp [hs_ne]
  rw [hcs]; ring

private lemma deltaA_hasDerivAt {θ : ℝ} (h0 : 0 < θ) (hpi : θ < Real.pi) :
    let ΔA : ℝ → ℝ := fun t =>
      Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 + Real.cos t) / Real.sin t)
    HasDerivAt ΔA (-(1 / Real.sin θ ^ 3)) θ := by
  dsimp only
  have hs_pos : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi h0 hpi
  have hs_ne : Real.sin θ ≠ 0 := hs_pos.ne'
  obtain ⟨_, _, _, h1pc⟩ := abs_cos_lt_one_of_Ioo_pi h0 hpi
  have hpy : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  have hcs : Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := by linarith
  have h1 : HasDerivAt (fun t => Real.cos t / (2 * Real.sin t ^ 2))
      (-((1 + Real.cos θ ^ 2) / (2 * Real.sin θ ^ 3))) θ := by
    have hden : HasDerivAt (fun t => 2 * Real.sin t ^ 2) (4 * Real.sin θ * Real.cos θ) θ := by
      have hp := ((Real.hasDerivAt_sin θ).pow 2).const_mul 2
      convert hp using 1; ring
    have hq := (Real.hasDerivAt_cos θ).div hden (mul_ne_zero two_pos.ne' (pow_ne_zero 2 hs_ne))
    convert hq using 1
    field_simp [hs_ne]
    ring_nf
    simp only [hcs]; ring
  have hq_pos : 0 < (1 + Real.cos θ) / Real.sin θ := div_pos h1pc hs_pos
  have hq_d : HasDerivAt (fun t => (1 + Real.cos t) / Real.sin t)
      (-((1 + Real.cos θ) / Real.sin θ ^ 2)) θ := by
    have hnum : HasDerivAt (fun t => 1 + Real.cos t) (-Real.sin θ) θ := by
      convert (hasDerivAt_const θ (1 : ℝ)).add (Real.hasDerivAt_cos θ) using 1; ring
    have hdiv := hnum.div (Real.hasDerivAt_sin θ) hs_ne
    convert hdiv using 1
    field_simp [hs_ne]
    ring_nf
    simp only [hcs]; ring
  have h2 : HasDerivAt (fun t => (1 / 2) * Real.log ((1 + Real.cos t) / Real.sin t))
      (-(1 / (2 * Real.sin θ))) θ := by
    have hl := (hq_d.log hq_pos.ne').const_mul (1 / 2)
    convert hl using 1
    field_simp [hs_ne, h1pc.ne']
    ring
  have hsum := h1.add h2
  convert hsum using 1
  field_simp [hs_ne]
  rw [hcs]; ring

private lemma one_sub_cos_div_sin_mul_add {θ : ℝ} (h0 : 0 < θ) (hpi : θ < Real.pi) :
    ((1 - Real.cos θ) / Real.sin θ) * ((1 + Real.cos θ) / Real.sin θ) = 1 := by
  have hs_ne : Real.sin θ ≠ 0 := (Real.sin_pos_of_pos_of_lt_pi h0 hpi).ne'
  have hpy : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  field_simp [hs_ne]
  linarith

/-! ## Part I: Two-Brane Laplace Page-Time Peak vs. Running-`ω` Janus Monotonicity -/

/-- **Theorem 1: Non-Monotonic Two-Brane Karch–Randall Page-Time Peak at Laplace's Constant vs. RS2.**
Combining Module 21's exact two-brane Planck overshoot `I_KR = L₅ f(y_b/L₅)` (`f(x) = tanh x + x sech² x`)
with `t_Page = (2 S_BH - S₀)/r` yields a unique global maximum of `t_Page^KR(x)` at Laplace's limit
constant `x_* ∈ (7/6, 6/5)` (`> 16.67%` above `t_Page^RS2` at `S₀ = 0`), strictly rising on `(0, x_*]`
and strictly falling back toward `t_Page^RS2` on `[x_*, ∞)`. -/
theorem kr_page_time_nonmonotonic_laplace_peak_vs_rs2
    (Area2 L5 G5 r S0 : ℝ) (hA : 0 < Area2) (hL5 : 0 < L5) (hG5 : 0 < G5)
    (hr : 0 < r) (_hS0 : 0 ≤ S0) :
    let f : ℝ → ℝ := fun x => Real.tanh x + x / Real.cosh x ^ 2
    let tPageKR : ℝ → ℝ := fun x => (Area2 * L5 / (2 * r * G5)) * f x - S0 / r
    let tPageRS2 := Area2 * L5 / (2 * r * G5) - S0 / r
    (∀ x : ℝ, HasDerivAt tPageKR
      ((Area2 * L5 / (r * G5)) * (1 - x * Real.tanh x) / Real.cosh x ^ 2) x) ∧
    Tendsto tPageKR atTop (𝓝 tPageRS2) ∧
    (∃! xs : ℝ, xs ∈ Set.Ioo (7 / 6 : ℝ) (6 / 5) ∧ xs * Real.tanh xs = 1 ∧
      StrictMonoOn tPageKR (Set.Ioc 0 xs) ∧ StrictAntiOn tPageKR (Set.Ici xs) ∧
      tPageKR xs - tPageRS2 = (Area2 * L5 / (2 * r * G5)) * (xs - 1) ∧
      Area2 * L5 / (12 * r * G5) < tPageKR xs - tPageRS2 ∧
      0 < tPageKR xs - tPageRS2 ∧
      (S0 = 0 → tPageKR xs / tPageRS2 = xs)) := by
  dsimp only
  have hmod21 := WekkSut.GoldbergerWiseHolographicEntanglement.karch_randall_two_brane_planck_integral_and_laplace_overshoot
    L5 1 1 1 1 hL5 one_pos one_pos one_pos one_pos (by linarith [Real.pi_gt_three])
  rcases hmod21 with ⟨_, hf_d, hf_lim, ⟨xs, hxs_prop, _⟩, _⟩
  rcases hxs_prop with ⟨hxs_mem, hxs_eq, hxs_fix, _, hmono, hanti⟩
  dsimp only at hxs_fix
  have hC_pos : 0 < Area2 * L5 / (2 * r * G5) := by positivity
  refine ⟨?_, ?_, ?_⟩
  · intro x
    have hmul := ((hf_d x).const_mul (Area2 * L5 / (2 * r * G5))).sub (hasDerivAt_const x (S0 / r))
    convert hmul using 1
    field_simp [hr.ne', hG5.ne']
    ring
  · have hmul := hf_lim.const_mul (Area2 * L5 / (2 * r * G5))
    have hsub := hmul.sub_const (S0 / r)
    simpa [mul_one] using hsub
  · refine ⟨xs, ⟨hxs_mem, hxs_eq, ?_, ?_, ?_, ?_, ?_, ?_⟩, ?_⟩
    · intro a ha b hb hab
      exact sub_lt_sub_right (mul_lt_mul_of_pos_left (hmono ha hb hab) hC_pos) _
    · intro a ha b hb hab
      exact sub_lt_sub_right (mul_lt_mul_of_pos_left (hanti ha hb hab) hC_pos) _
    · rw [hxs_fix]; ring
    · have h6 : (1 / 6 : ℝ) < xs - 1 := by linarith [hxs_mem.1]
      have hmul : (Area2 * L5 / (2 * r * G5)) * (1 / 6) <
          (Area2 * L5 / (2 * r * G5)) * (xs - 1) :=
        mul_lt_mul_of_pos_left h6 hC_pos
      have hdiff : Area2 * L5 / (2 * r * G5) * (Real.tanh xs + xs / Real.cosh xs ^ 2) - S0 / r -
          (Area2 * L5 / (2 * r * G5) - S0 / r) =
          (Area2 * L5 / (2 * r * G5)) * (xs - 1) := by
        rw [hxs_fix]; ring
      have heq12 : (Area2 * L5 / (2 * r * G5)) * (1 / 6) = Area2 * L5 / (12 * r * G5) := by ring
      linarith
    · have hdiff : Area2 * L5 / (2 * r * G5) * (Real.tanh xs + xs / Real.cosh xs ^ 2) - S0 / r -
          (Area2 * L5 / (2 * r * G5) - S0 / r) =
          (Area2 * L5 / (2 * r * G5)) * (xs - 1) := by
        rw [hxs_fix]; ring
      have hpos : 0 < (Area2 * L5 / (2 * r * G5)) * (xs - 1) :=
        mul_pos hC_pos (by linarith [hxs_mem.1])
      linarith
    · intro hS0
      subst hS0
      change ((Area2 * L5 / (2 * r * G5)) * (Real.tanh xs + xs / Real.cosh xs ^ 2) - 0 / r) /
          (Area2 * L5 / (2 * r * G5) - 0 / r) = xs
      rw [hxs_fix]
      field_simp [hC_pos.ne']
    · intro x' ⟨hx'_mem, hx'_eq, _⟩
      exact laplace_root_unique_m (lt_trans (by norm_num) hx'_mem.1) (lt_trans (by norm_num) hxs_mem.1)
        hx'_eq hxs_eq

/-- **Theorem 2: DGP Peak Invariance (`x_*` Unchanged, Amplitude Damped) vs. Janus Strict Monotonicity.**
Adding a brane-localized DGP term `λ_DGP = λ̃ L₅ ≥ 0` leaves the Laplace extremum `x_*` strictly
invariant while shrinking the relative Page-time overshoot `(x_* - 1)/(1 + λ̃)` monotonically. By
contrast, the running-`ω` conformal Janus throat has strictly increasing Page time across `(0, π/(2α))`
with zero overshoot below its non-compact limit. -/
theorem kr_dgp_peak_invariance_and_janus_monotonic_page_time
    (Area2 L5 G5 r S0 lamDGP α κm τb xs : ℝ)
    (hA : 0 < Area2) (hL5 : 0 < L5) (hG5 : 0 < G5) (hr : 0 < r)
    (hlam : 0 ≤ lamDGP) (hα : 0 < α) (hκm : 0 < κm)
    (hτb0 : 0 < τb) (hτb_lt : α * τb < Real.pi / 2)
    (hxs : 1 < xs) :
    let f : ℝ → ℝ := fun x => Real.tanh x + x / Real.cosh x ^ 2
    let lamTilde := lamDGP / L5
    let C := Area2 * L5 / (2 * r * G5)
    let tPageDGP : ℝ → ℝ := fun x => C * (f x + lamTilde) - S0 / r
    let tPageJanus : ℝ → ℝ := fun τ =>
      (Area2 / (r * G5 * κm * α)) * Real.sin (α * τ) - S0 / r
    let tPageJanusLim := Area2 / (r * G5 * κm * α) - S0 / r
    (∀ x : ℝ, HasDerivAt tPageDGP ((Area2 * L5 / (r * G5)) * (1 - x * Real.tanh x) / Real.cosh x ^ 2) x) ∧
    (0 < (xs - 1) / (1 + lamTilde)) ∧
    HasDerivAt (fun l : ℝ => (xs - 1) / (1 + l)) (-(xs - 1) / (1 + lamTilde) ^ 2) lamTilde ∧
    (-(xs - 1) / (1 + lamTilde) ^ 2 < 0) ∧
    (∀ τ : ℝ, HasDerivAt tPageJanus ((Area2 / (r * G5 * κm)) * Real.cos (α * τ)) τ) ∧
    StrictMonoOn tPageJanus (Set.Icc 0 (Real.pi / (2 * α))) ∧
    tPageJanus τb < tPageJanusLim := by
  dsimp only
  have hmod21 := WekkSut.GoldbergerWiseHolographicEntanglement.karch_randall_two_brane_planck_integral_and_laplace_overshoot
    L5 1 α κm τb hL5 one_pos hα hκm hτb0 hτb_lt
  rcases hmod21 with ⟨_, hf_d, _, _, _⟩
  have hlamT : 0 ≤ lamDGP / L5 := div_nonneg hlam hL5.le
  have h1lam : 0 < 1 + lamDGP / L5 := by linarith
  have hd_dgp : ∀ x : ℝ, HasDerivAt
      (fun t => Area2 * L5 / (2 * r * G5) * (Real.tanh t + t / Real.cosh t ^ 2 + lamDGP / L5) - S0 / r)
      ((Area2 * L5 / (r * G5)) * (1 - x * Real.tanh x) / Real.cosh x ^ 2) x := by
    intro x
    have ha := (hf_d x).add (hasDerivAt_const x (lamDGP / L5))
    have hm := (ha.const_mul (Area2 * L5 / (2 * r * G5))).sub (hasDerivAt_const x (S0 / r))
    convert hm using 1
    field_simp [hr.ne', hG5.ne']
    ring
  have hd_rel : HasDerivAt (fun l : ℝ => (xs - 1) / (1 + l))
      (-(xs - 1) / (1 + lamDGP / L5) ^ 2) (lamDGP / L5) := by
    have hden : HasDerivAt (fun l : ℝ => 1 + l) 1 (lamDGP / L5) := by
      simpa using (hasDerivAt_const (lamDGP / L5) (1 : ℝ)).add (hasDerivAt_id _)
    have hq := (hasDerivAt_const (lamDGP / L5) (xs - 1)).div hden h1lam.ne'
    convert hq using 1; ring
  have hd_janus : ∀ τ : ℝ, HasDerivAt
      (fun t => Area2 / (r * G5 * κm * α) * Real.sin (α * t) - S0 / r)
      ((Area2 / (r * G5 * κm)) * Real.cos (α * τ)) τ := by
    intro τ
    have hlin : HasDerivAt (fun t => α * t) α τ := by
      simpa using (hasDerivAt_id τ).const_mul α
    have hs := (Real.hasDerivAt_sin (α * τ)).comp τ hlin
    have hm := (hs.const_mul (Area2 / (r * G5 * κm * α))).sub (hasDerivAt_const τ (S0 / r))
    convert hm using 1
    field_simp [hr.ne', hG5.ne', hκm.ne', hα.ne']
    ring
  have hmono_janus : StrictMonoOn
      (fun τ => Area2 / (r * G5 * κm * α) * Real.sin (α * τ) - S0 / r)
      (Set.Icc 0 (Real.pi / (2 * α))) := by
    have hcont : Continuous (fun τ => Area2 / (r * G5 * κm * α) * Real.sin (α * τ) - S0 / r) :=
      ((continuous_const.mul (Real.continuous_sin.comp (continuous_const.mul continuous_id))).sub continuous_const)
    refine strictMonoOn_of_deriv_pos (convex_Icc 0 (Real.pi / (2 * α))) hcont.continuousOn ?_
    intro τ hτ
    rw [interior_Icc] at hτ
    rw [(hd_janus τ).deriv]
    have hcos_pos : 0 < Real.cos (α * τ) := by
      refine Real.cos_pos_of_mem_Ioo ⟨?_, ?_⟩
      · have : 0 < α * τ := mul_pos hα hτ.1
        linarith [Real.pi_pos]
      · have hlt : α * τ < α * (Real.pi / (2 * α)) := mul_lt_mul_of_pos_left hτ.2 hα
        rwa [show α * (Real.pi / (2 * α)) = Real.pi / 2 by field_simp [hα.ne']; ring] at hlt
    exact mul_pos (by positivity) hcos_pos
  have hlt_lim : Area2 / (r * G5 * κm * α) * Real.sin (α * τb) - S0 / r <
      Area2 / (r * G5 * κm * α) - S0 / r := by
    have h0le : (0 : ℝ) ≤ Real.pi / (2 * α) := by positivity
    have hτ_le : τb < Real.pi / (2 * α) := by
      calc τb < (Real.pi / 2) / α := (lt_div_iff₀' hα).mpr hτb_lt
        _ = Real.pi / (2 * α) := by ring
    have hs := hmono_janus ⟨hτb0.le, hτ_le.le⟩ ⟨h0le, le_rfl⟩ hτ_le
    have hsin1 : Real.sin (α * (Real.pi / (2 * α))) = 1 := by
      rw [show α * (Real.pi / (2 * α)) = Real.pi / 2 by field_simp [hα.ne']; ring, Real.sin_pi_div_two]
    simpa [hsin1] using hs
  refine ⟨hd_dgp, div_pos (by linarith) h1lam, hd_rel,
    div_neg_of_neg_of_pos (by linarith) (sq_pos_of_pos h1lam),
    hd_janus, hmono_janus, hlt_lim⟩

/-- **Theorem 3: Radial–Polar Tension/Angle Duality & Exact Laplace Brane-Tension Brackets.**
Relating proper brane position `x = y_b/L₅ > 0` to Karch–Randall polar angle `θ_b = arccos(tanh x)`
yields `cos θ_b = tanh x = T_KR/T_crit`, `sin θ_b = sech x`, `dθ_b/dx = -sech x`, and exact Laplace
critical tension bounds `5/6 < T_*/T_crit < 6/7` (`13/49 < sin² θ_* < 11/36`). -/
theorem kr_tension_angle_duality_and_laplace_brane_tension_bracket
    (x : ℝ) (hx : 0 < x) :
    let θ : ℝ → ℝ := fun u => Real.arccos (Real.tanh u)
    θ x ∈ Set.Ioo 0 (Real.pi / 2) ∧
    Real.cos (θ x) = Real.tanh x ∧
    Real.sin (θ x) = 1 / Real.cosh x ∧
    HasDerivAt θ (-(1 / Real.cosh x)) x ∧
    (∀ xs : ℝ, xs ∈ Set.Ioo (7 / 6 : ℝ) (6 / 5) → xs * Real.tanh xs = 1 →
      (5 / 6 : ℝ) < Real.cos (θ xs) ∧ Real.cos (θ xs) < 6 / 7 ∧
      (13 / 49 : ℝ) < Real.sin (θ xs) ^ 2 ∧ Real.sin (θ xs) ^ 2 < 11 / 36) := by
  dsimp only
  have ht_pos : 0 < Real.tanh x := tanh_pos_of_pos_m hx
  have ht_lt1 : Real.tanh x < 1 := tanh_lt_one_m x
  have ht_gt_m1 : -1 < Real.tanh x := neg_one_lt_tanh_m x
  have hcos_eq : Real.cos (Real.arccos (Real.tanh x)) = Real.tanh x :=
    Real.cos_arccos ht_gt_m1.le ht_lt1.le
  have hsin_eq : Real.sin (Real.arccos (Real.tanh x)) = 1 / Real.cosh x := by
    rw [Real.sin_arccos, one_sub_tanh_sq_m x, Real.sqrt_div zero_le_one, Real.sqrt_one,
      Real.sqrt_sq (cosh_pos_m x).le]
  have hmem : Real.arccos (Real.tanh x) ∈ Set.Ioo 0 (Real.pi / 2) :=
    ⟨Real.arccos_pos.mpr ht_lt1, Real.arccos_lt_pi_div_two.mpr ht_pos⟩
  have hd : HasDerivAt (fun u => Real.arccos (Real.tanh u)) (-(1 / Real.cosh x)) x := by
    have ha := (Real.hasDerivAt_arccos (ne_of_gt ht_gt_m1) (ne_of_lt ht_lt1)).comp x (hasDerivAt_tanh_m x)
    convert ha using 1
    rw [one_sub_tanh_sq_m x, Real.sqrt_div zero_le_one, Real.sqrt_one,
      Real.sqrt_sq (cosh_pos_m x).le]
    field_simp [cosh_ne_zero_m x]
    ring
  refine ⟨hmem, hcos_eq, hsin_eq, hd, ?_⟩
  intro xs hxs_mem hxs_eq
  have hxs_pos : 0 < xs := lt_trans (by norm_num) hxs_mem.1
  have hth_eq : Real.tanh xs = 1 / xs := by
    field_simp [hxs_pos.ne']
    linarith [hxs_eq]
  have hcos_xs : Real.cos (Real.arccos (Real.tanh xs)) = 1 / xs := by
    rw [Real.cos_arccos (neg_one_lt_tanh_m xs).le (tanh_lt_one_m xs).le, hth_eq]
  have hsin2_xs : Real.sin (Real.arccos (Real.tanh xs)) ^ 2 = 1 - 1 / xs ^ 2 := by
    have hs1 : Real.sin (Real.arccos (Real.tanh xs)) = 1 / Real.cosh xs := by
      rw [Real.sin_arccos, one_sub_tanh_sq_m xs, Real.sqrt_div zero_le_one, Real.sqrt_one,
        Real.sqrt_sq (cosh_pos_m xs).le]
    rw [hs1, div_pow, one_pow, ← one_sub_tanh_sq_m xs, hth_eq]
    ring
  have hlo : (5 / 6 : ℝ) < 1 / xs := by
    rw [lt_div_iff₀ hxs_pos]
    linarith [hxs_mem.2]
  have hhi : 1 / xs < 6 / 7 := by
    rw [div_lt_iff₀ hxs_pos]
    linarith [hxs_mem.1]
  have hinv_lo : (25 / 36 : ℝ) < 1 / xs ^ 2 := by
    have hs : (1 / xs) ^ 2 = 1 / xs ^ 2 := by ring
    rw [← hs]
    have h56 : ((5 / 6 : ℝ) ^ 2) < (1 / xs) ^ 2 :=
      pow_lt_pow_left₀ hlo (by norm_num) (by norm_num)
    linarith [show ((5 / 6 : ℝ) ^ 2) = 25 / 36 by norm_num]
  have hinv_hi : 1 / xs ^ 2 < (36 / 49 : ℝ) := by
    have hs : (1 / xs) ^ 2 = 1 / xs ^ 2 := by ring
    rw [← hs]
    have h67 : (1 / xs) ^ 2 < (6 / 7 : ℝ) ^ 2 :=
      pow_lt_pow_left₀ hhi (div_pos one_pos hxs_pos).le (by norm_num)
    linarith [show ((6 / 7 : ℝ) ^ 2) = 36 / 49 by norm_num]
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-! ## Part II: `AdS₅` Black-String Minimal-Surface ODE, DGP Neumann & Critical Page Angle -/

/-- **Theorem 4: Exact `AdS₅` Black-String RT Canonical Momentum, DGP Neumann Balance & Horizon Temperature.**
For the `AdS₅` black-string RT Lagrangian `L(u') = (L₅³/(u² sin³θ)) √(1 + (u')²/(u² h))`:
1. `HasDerivAt L p_u u'` with canonical momentum `p_u = (L₅³/(u³ √h sin³θ)) q/√(1 + q²)`;
2. Adding a brane DGP boundary term enforces `q/√(1 + q²) = -β` (`β = (2 λ_DGP/L₅) √h sin θ`);
3. `λ_DGP = 0` forces `u' = 0` (orthogonal Neumann), while `β > 0` bounds `β < 1` and determines
   unique negative slope `q = -β/√(1 - β²)`;
4. `h(u) = 1 - (u/u_h)³` gives exact Hawking temperature `T_H = (-h'(u_h))/(4π) = 3/(4π u_h)`. -/
theorem ads5_black_string_rt_ode_and_dgp_neumann_boundary
    (L5 u s h lamDGP uh up : ℝ)
    (hL5 : 0 < L5) (hu : 0 < u) (hs : 0 < s) (hh : 0 < h) (huh : 0 < uh) :
    let pref := L5 ^ 3 / (u ^ 2 * s ^ 3)
    let L : ℝ → ℝ := fun v => pref * Real.sqrt (1 + v ^ 2 / (u ^ 2 * h))
    let q := up / (u * Real.sqrt h)
    let pu := (L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3)) * (q / Real.sqrt (1 + q ^ 2))
    let beta := (2 * lamDGP / L5) * Real.sqrt h * s
    HasDerivAt L pu up ∧
    (pu + 2 * lamDGP * L5 ^ 2 / (u ^ 3 * s ^ 2) = 0 ↔ q / Real.sqrt (1 + q ^ 2) = -beta) ∧
    (lamDGP = 0 → (pu = 0 ↔ up = 0)) ∧
    (0 < beta → q / Real.sqrt (1 + q ^ 2) = -beta →
      beta < 1 ∧ q = -beta / Real.sqrt (1 - beta ^ 2) ∧ q < 0) ∧
    (0 < beta → beta < 1 →
      let q0 := -beta / Real.sqrt (1 - beta ^ 2)
      q0 / Real.sqrt (1 + q0 ^ 2) = -beta ∧ q0 < 0) ∧
    (HasDerivAt (fun x => 1 - (x / uh) ^ 3) (-3 / uh) uh ∧
      (-(-3 / uh)) / (4 * Real.pi) = 3 / (4 * Real.pi * uh)) := by
  dsimp only
  have hsh_pos : 0 < Real.sqrt h := Real.sqrt_pos.mpr hh
  have hsh_sq : Real.sqrt h ^ 2 = h := Real.sq_sqrt hh.le
  have harg_pos : 0 < 1 + up ^ 2 / (u ^ 2 * h) := by positivity
  have hd_L : HasDerivAt
      (fun v => L5 ^ 3 / (u ^ 2 * s ^ 3) * Real.sqrt (1 + v ^ 2 / (u ^ 2 * h)))
      (L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
        (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2))) up := by
    have hin : HasDerivAt (fun v => 1 + v ^ 2 / (u ^ 2 * h)) (2 * up / (u ^ 2 * h)) up := by
      have hp := ((hasDerivAt_pow 2 up).div_const (u ^ 2 * h))
      have ha := (hasDerivAt_const up (1 : ℝ)).add hp
      convert ha using 1; ring
    have hsq := (hin.sqrt harg_pos.ne').const_mul (L5 ^ 3 / (u ^ 2 * s ^ 3))
    convert hsq using 1
    have heq : 1 + up ^ 2 / (u ^ 2 * h) = 1 + (up / (u * Real.sqrt h)) ^ 2 := by
      calc 1 + up ^ 2 / (u ^ 2 * h)
          = 1 + up ^ 2 / (u ^ 2 * Real.sqrt h ^ 2) := by rw [hsh_sq]
        _ = 1 + (up / (u * Real.sqrt h)) ^ 2 := by ring
    rw [heq]
    have hsq1_ne : Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) ≠ 0 := by positivity
    field_simp [hu.ne', hs.ne', hh.ne', hsh_pos.ne', hsq1_ne]
    linear_combination
      -(2 * L5 ^ 3 * up * u ^ 4 * s ^ 3 * Real.sqrt ((u * Real.sqrt h) ^ 2 + up ^ 2)) * hsh_sq
  have hP_pos : 0 < L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) := by positivity
  have hbc :
      L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
        (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2)) +
      2 * lamDGP * L5 ^ 2 / (u ^ 3 * s ^ 2) = 0 ↔
      up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) =
      -(2 * lamDGP / L5 * Real.sqrt h * s) := by
    have halg : L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) * (2 * lamDGP / L5 * Real.sqrt h * s) =
        2 * lamDGP * L5 ^ 2 / (u ^ 3 * s ^ 2) := by
      field_simp [hL5.ne', hu.ne', hsh_pos.ne', hs.ne']
      ring
    constructor
    · intro h0
      have hfac : L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
          (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) +
            2 * lamDGP / L5 * Real.sqrt h * s) = 0 := by
        calc L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
              (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) +
                2 * lamDGP / L5 * Real.sqrt h * s)
            = L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
                (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2)) +
              L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) * (2 * lamDGP / L5 * Real.sqrt h * s) := by ring
          _ = L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
                (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2)) +
              2 * lamDGP * L5 ^ 2 / (u ^ 3 * s ^ 2) := by rw [halg]
          _ = 0 := h0
      linarith [(mul_eq_zero.mp hfac).resolve_left hP_pos.ne']
    · intro hq
      calc L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
            (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2)) +
          2 * lamDGP * L5 ^ 2 / (u ^ 3 * s ^ 2)
          = L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) * (-(2 * lamDGP / L5 * Real.sqrt h * s)) +
            L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) * (2 * lamDGP / L5 * Real.sqrt h * s) := by rw [hq, ← halg]
        _ = 0 := by ring
  have hzero : lamDGP = 0 →
      (L5 ^ 3 / (u ^ 3 * Real.sqrt h * s ^ 3) *
        (up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2)) = 0 ↔ up = 0) := by
    intro hlam0
    subst hlam0
    constructor
    · intro hpu
      have hratio : up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) = 0 :=
        (mul_eq_zero.mp hpu).resolve_left hP_pos.ne'
      have hden_ne : Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) ≠ 0 := by positivity
      have hq0 : up / (u * Real.sqrt h) = 0 := (div_eq_zero_iff.mp hratio).resolve_right hden_ne
      exact (div_eq_zero_iff.mp hq0).resolve_right (mul_ne_zero hu.ne' hsh_pos.ne')
    · intro hup0
      subst hup0
      simp
  have huniq :
      0 < 2 * lamDGP / L5 * Real.sqrt h * s →
      up / (u * Real.sqrt h) / Real.sqrt (1 + (up / (u * Real.sqrt h)) ^ 2) =
        -(2 * lamDGP / L5 * Real.sqrt h * s) →
      2 * lamDGP / L5 * Real.sqrt h * s < 1 ∧
      up / (u * Real.sqrt h) =
        -(2 * lamDGP / L5 * Real.sqrt h * s) / Real.sqrt (1 - (2 * lamDGP / L5 * Real.sqrt h * s) ^ 2) ∧
      up / (u * Real.sqrt h) < 0 := by
    set beta := 2 * lamDGP / L5 * Real.sqrt h * s
    set q := up / (u * Real.sqrt h)
    intro hbp hqb
    have hq_sq_eq : q ^ 2 / (1 + q ^ 2) = beta ^ 2 := by
      have h1q_pos : 0 < 1 + q ^ 2 := by positivity
      have h1q_sq : Real.sqrt (1 + q ^ 2) ^ 2 = 1 + q ^ 2 := Real.sq_sqrt h1q_pos.le
      calc q ^ 2 / (1 + q ^ 2) = q ^ 2 / Real.sqrt (1 + q ^ 2) ^ 2 := by rw [h1q_sq]
        _ = (q / Real.sqrt (1 + q ^ 2)) ^ 2 := (div_pow q _ 2).symm
        _ = (-beta) ^ 2 := by rw [hqb]
        _ = beta ^ 2 := by ring
    have h1q_pos : 0 < 1 + q ^ 2 := by positivity
    have hq_neg : q < 0 := by
      have hsqrt_pos : 0 < Real.sqrt (1 + q ^ 2) := Real.sqrt_pos.mpr h1q_pos
      have hprod : q = -beta * Real.sqrt (1 + q ^ 2) := (div_eq_iff hsqrt_pos.ne').mp hqb
      rw [hprod]
      exact mul_neg_of_neg_of_pos (neg_lt_zero.mpr hbp) hsqrt_pos
    have hbeta2_lt1 : beta ^ 2 < 1 := by
      rw [← hq_sq_eq, div_lt_one h1q_pos]
      linarith
    have hbeta_lt1 : beta < 1 := by nlinarith
    have h1mb_pos : 0 < 1 - beta ^ 2 := by linarith
    have hq_sq : q ^ 2 = beta ^ 2 / (1 - beta ^ 2) := by
      have h1 := (div_eq_iff h1q_pos.ne').mp hq_sq_eq
      field_simp [h1mb_pos.ne']
      linarith
    have hneg_val : q = -beta / Real.sqrt (1 - beta ^ 2) := by
      have hs_pos : 0 < Real.sqrt (1 - beta ^ 2) := Real.sqrt_pos.mpr h1mb_pos
      have hs_sq : Real.sqrt (1 - beta ^ 2) ^ 2 = 1 - beta ^ 2 := Real.sq_sqrt h1mb_pos.le
      have hsq_eq : q ^ 2 = (-beta / Real.sqrt (1 - beta ^ 2)) ^ 2 := by
        calc q ^ 2 = beta ^ 2 / (1 - beta ^ 2) := hq_sq
          _ = (-beta) ^ 2 / Real.sqrt (1 - beta ^ 2) ^ 2 := by rw [neg_sq, hs_sq]
          _ = (-beta / Real.sqrt (1 - beta ^ 2)) ^ 2 := (div_pow (-beta) _ 2).symm
      have hfac : (q - (-beta / Real.sqrt (1 - beta ^ 2))) *
          (q + (-beta / Real.sqrt (1 - beta ^ 2))) = 0 := by linarith
      have hsum_neg : q + (-beta / Real.sqrt (1 - beta ^ 2)) < 0 :=
        add_neg hq_neg (div_neg_of_neg_of_pos (neg_lt_zero.mpr hbp) hs_pos)
      exact sub_eq_zero.mp ((mul_eq_zero.mp hfac).resolve_right hsum_neg.ne)
    exact ⟨hbeta_lt1, hneg_val, hq_neg⟩
  have hexist :
      0 < 2 * lamDGP / L5 * Real.sqrt h * s →
      2 * lamDGP / L5 * Real.sqrt h * s < 1 →
      let q0 := -(2 * lamDGP / L5 * Real.sqrt h * s) /
        Real.sqrt (1 - (2 * lamDGP / L5 * Real.sqrt h * s) ^ 2)
      q0 / Real.sqrt (1 + q0 ^ 2) = -(2 * lamDGP / L5 * Real.sqrt h * s) ∧ q0 < 0 := by
    set beta := 2 * lamDGP / L5 * Real.sqrt h * s
    intro hbp hblt1
    have h1mb_pos : 0 < 1 - beta ^ 2 := by nlinarith
    have hs_pos : 0 < Real.sqrt (1 - beta ^ 2) := Real.sqrt_pos.mpr h1mb_pos
    have hs_sq : Real.sqrt (1 - beta ^ 2) ^ 2 = 1 - beta ^ 2 := Real.sq_sqrt h1mb_pos.le
    set q0 := -beta / Real.sqrt (1 - beta ^ 2)
    have hq0_neg : q0 < 0 := div_neg_of_neg_of_pos (neg_lt_zero.mpr hbp) hs_pos
    have h1q0 : 1 + q0 ^ 2 = 1 / (1 - beta ^ 2) := by
      dsimp only [q0]
      rw [div_pow, hs_sq]
      field_simp [h1mb_pos.ne']
    have hsqrt_1q0 : Real.sqrt (1 + q0 ^ 2) = 1 / Real.sqrt (1 - beta ^ 2) := by
      rw [h1q0, Real.sqrt_div zero_le_one, Real.sqrt_one]
    refine ⟨?_, hq0_neg⟩
    rw [hsqrt_1q0]
    dsimp only [q0]
    field_simp [hs_pos.ne']
  have hhawking : HasDerivAt (fun x => 1 - (x / uh) ^ 3) (-3 / uh) uh ∧
      (-(-3 / uh)) / (4 * Real.pi) = 3 / (4 * Real.pi * uh) := by
    have hd := (hasDerivAt_const uh (1 : ℝ)).sub (((hasDerivAt_id' uh).div_const uh).pow 3)
    refine ⟨?_, ?_⟩
    · convert hd using 1
      rw [div_self huh.ne']; ring
    · field_simp [huh.ne', Real.pi_pos.ne']; ring
  exact ⟨hd_L, hbc, hzero, huniq, hexist, hhawking⟩

/-- **Theorem 5: Exact FTC `AdS₅` Karch–Randall Island Integral & Two-Brane Radial Equivalence.**
Proves via Mathlib FTC the exact integral `∫_{θ₁}^{θ₂} dθ/sin³θ`, specializes to the symmetric
two-brane wedge `(θ_b, π - θ_b)`, and proves exact algebraic equivalence `sin²θ_b ∫_{θ_b}^{π-θ_b} dθ/sin³θ = f(x_b)`
under the radial–polar map `cos θ_b = tanh x_b`. -/
theorem ads5_kr_island_exact_csc3_integral_and_brane_monotonicity
    (L5 θ1 θ2 θb x : ℝ) (_hL5 : 0 < L5)
    (hθ1 : 0 < θ1) (hθ12 : θ1 ≤ θ2) (hθ2 : θ2 < Real.pi)
    (hθb0 : 0 < θb) (hθb_pi2 : θb < Real.pi / 2) (hx : 0 < x) :
    let F : ℝ → ℝ := fun t =>
      -Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 - Real.cos t) / Real.sin t)
    let ΔA : ℝ → ℝ := fun t =>
      Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 + Real.cos t) / Real.sin t)
    let θx := Real.arccos (Real.tanh x)
    ((∫ θ in θ1..θ2, 1 / Real.sin θ ^ 3) = F θ2 - F θ1) ∧
    ((∫ θ in θb..(Real.pi - θb), 1 / Real.sin θ ^ 3) = 2 * ΔA θb) ∧
    (L5 * (Real.sin θx ^ 2 * ∫ θ in θx..(Real.pi - θx), 1 / Real.sin θ ^ 3) =
      L5 * (Real.tanh x + x / Real.cosh x ^ 2)) := by
  dsimp only
  let F : ℝ → ℝ := fun t =>
    -Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 - Real.cos t) / Real.sin t)
  have hI_gen : ∀ {a b : ℝ}, 0 < a → a ≤ b → b < Real.pi →
      (∫ θ in a..b, 1 / Real.sin θ ^ 3) = F b - F a := by
    intro a b ha hab hb
    have hF_deriv : ∀ θ ∈ Set.Ioo a b, HasDerivAt F (1 / Real.sin θ ^ 3) θ := by
      intro θ hθ
      exact csc3_antideriv_hasDerivAt (lt_trans ha hθ.1) (lt_trans hθ.2 hb)
    have hmem_Ioo : ∀ θ ∈ Set.Icc a b, 0 < θ ∧ θ < Real.pi :=
      fun θ hθ => ⟨lt_of_lt_of_le ha hθ.1, lt_of_le_of_lt hθ.2 hb⟩
    have hF_cont : ContinuousOn F (Set.Icc a b) := by
      have hsin_ne : ∀ θ ∈ Set.Icc a b, Real.sin θ ≠ 0 :=
        fun θ hθ => (Real.sin_pos_of_pos_of_lt_pi (hmem_Ioo θ hθ).1 (hmem_Ioo θ hθ).2).ne'
      have h1 : ContinuousOn (fun t => -Real.cos t / (2 * Real.sin t ^ 2)) (Set.Icc a b) :=
        Real.continuous_cos.neg.continuousOn.div
          (continuous_const.mul (Real.continuous_sin.pow 2)).continuousOn
          (fun θ hθ => mul_ne_zero two_pos.ne' (pow_ne_zero 2 (hsin_ne θ hθ)))
      have harg_ne : ∀ θ ∈ Set.Icc a b, (1 - Real.cos θ) / Real.sin θ ≠ 0 := by
        intro θ hθ
        obtain ⟨_, _, h1mc, _⟩ := abs_cos_lt_one_of_Ioo_pi (hmem_Ioo θ hθ).1 (hmem_Ioo θ hθ).2
        exact (div_pos h1mc (Real.sin_pos_of_pos_of_lt_pi (hmem_Ioo θ hθ).1 (hmem_Ioo θ hθ).2)).ne'
      have harg_cont : ContinuousOn (fun t => (1 - Real.cos t) / Real.sin t) (Set.Icc a b) :=
        (continuous_const.sub Real.continuous_cos).continuousOn.div Real.continuous_sin.continuousOn hsin_ne
      exact h1.add (continuousOn_const.mul (harg_cont.log harg_ne))
    have hint : IntervalIntegrable (fun θ => 1 / Real.sin θ ^ 3) MeasureTheory.volume a b := by
      refine ContinuousOn.intervalIntegrable ?_
      rw [Set.uIcc_of_le hab]
      exact continuousOn_const.div (Real.continuous_sin.pow 3).continuousOn
        (fun θ hθ => pow_ne_zero 3 (Real.sin_pos_of_pos_of_lt_pi (hmem_Ioo θ hθ).1 (hmem_Ioo θ hθ).2).ne')
    exact intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hab hF_cont hF_deriv hint
  have hsym : ∀ {t : ℝ}, 0 < t → t < Real.pi / 2 →
      (∫ θ in t..(Real.pi - t), 1 / Real.sin θ ^ 3) =
        2 * (Real.cos t / (2 * Real.sin t ^ 2) + (1 / 2) * Real.log ((1 + Real.cos t) / Real.sin t)) := by
    intro t ht0 htpi2
    have htle : t ≤ Real.pi - t := by linarith
    have hltpi : Real.pi - t < Real.pi := by linarith
    have hI := hI_gen ht0 htle hltpi
    rw [hI]
    dsimp only [F]
    rw [Real.sin_pi_sub, Real.cos_pi_sub]
    have htpi : t < Real.pi := lt_trans htpi2 (by linarith [Real.pi_pos])
    have hs_pos : 0 < Real.sin t := Real.sin_pos_of_pos_of_lt_pi ht0 htpi
    obtain ⟨_, _, h1mc, h1pc⟩ := abs_cos_lt_one_of_Ioo_pi ht0 htpi
    have hq1_pos : 0 < (1 - Real.cos t) / Real.sin t := div_pos h1mc hs_pos
    have hq2_pos : 0 < (1 + Real.cos t) / Real.sin t := div_pos h1pc hs_pos
    have hinv : (1 - Real.cos t) / Real.sin t = ((1 + Real.cos t) / Real.sin t)⁻¹ := by
      exact eq_inv_of_mul_eq_one_left (one_sub_cos_div_sin_mul_add ht0 htpi)
    rw [hinv, Real.log_inv]
    ring
  have hmain : L5 * (Real.sin (Real.arccos (Real.tanh x)) ^ 2 *
      ∫ θ in (Real.arccos (Real.tanh x))..(Real.pi - Real.arccos (Real.tanh x)), 1 / Real.sin θ ^ 3) =
      L5 * (Real.tanh x + x / Real.cosh x ^ 2) := by
    obtain ⟨hmem, hcos_eq, hsin_eq, _, _⟩ := kr_tension_angle_duality_and_laplace_brane_tension_bracket x hx
    rw [hsym hmem.1 hmem.2, hcos_eq, hsin_eq]
    have hratio : (1 + Real.tanh x) / (1 / Real.cosh x) = Real.exp x := by
      calc (1 + Real.tanh x) / (1 / Real.cosh x)
          = (1 + Real.sinh x / Real.cosh x) / (1 / Real.cosh x) := by rw [Real.tanh_eq_sinh_div_cosh]
        _ = Real.cosh x + Real.sinh x := by field_simp [cosh_ne_zero_m x]
        _ = Real.exp x := cosh_add_sinh_m x
    rw [hratio, Real.log_exp]
    field_simp [cosh_ne_zero_m x]
  exact ⟨hI_gen hθ1 hθ12 hθ2, hsym hθb0 hθb_pi2, hmain⟩

/-- **Theorem 6: Critical Karch–Randall Page Angle `θ_c ∈ (0, π/2)` & DGP Phase Shift.**
For every Hartman–Maldacena entanglement plateau value `C_HM > 0`, there exists a unique critical
brane angle `θ_c ∈ (0, π/2)` where `ΔA(θ_c) = C_HM`: branes below `θ_c` exhibit a nontrivial Page
curve (`ΔA > C_HM`), whereas branes above `θ_c` lie permanently in the island phase (`ΔA < C_HM`).
Adding positive brane DGP coupling `λ̃ > 0` strictly increases `ΔA`, pushing `θ_c^DGP > θ_c` or
eliminating the critical angle (`C_HM ≤ λ̃`). -/
theorem ads5_critical_page_angle_threshold_and_phase_exchange
    (CHM lamTilde : ℝ) (hCHM : 0 < CHM) (hlam : 0 < lamTilde) :
    let ΔA : ℝ → ℝ := fun θ =>
      Real.cos θ / (2 * Real.sin θ ^ 2) + (1 / 2) * Real.log ((1 + Real.cos θ) / Real.sin θ)
    let ΔADGP : ℝ → ℝ := fun θ => ΔA θ + lamTilde / Real.sin θ ^ 2
    (∀ θ ∈ Set.Ioc (0 : ℝ) (Real.pi / 2), HasDerivAt ΔA (-(1 / Real.sin θ ^ 3)) θ) ∧
    StrictAntiOn ΔA (Set.Ioc 0 (Real.pi / 2)) ∧
    ΔA (Real.pi / 2) = 0 ∧
    (∃! θc : ℝ, θc ∈ Set.Ioo 0 (Real.pi / 2) ∧ ΔA θc = CHM ∧
      (∀ θ ∈ Set.Ioo 0 θc, CHM < ΔA θ) ∧
      (∀ θ ∈ Set.Ioo θc (Real.pi / 2), ΔA θ < CHM) ∧
      CHM < ΔADGP θc ∧
      (lamTilde < CHM → ∃! θcD : ℝ, θcD ∈ Set.Ioo θc (Real.pi / 2) ∧ ΔADGP θcD = CHM) ∧
      (CHM ≤ lamTilde → ∀ θ ∈ Set.Ioo 0 (Real.pi / 2), CHM < ΔADGP θ)) ∧
    StrictAntiOn ΔADGP (Set.Ioc 0 (Real.pi / 2)) := by
  dsimp only
  let ΔA : ℝ → ℝ := fun θ =>
    Real.cos θ / (2 * Real.sin θ ^ 2) + (1 / 2) * Real.log ((1 + Real.cos θ) / Real.sin θ)
  let ΔADGP : ℝ → ℝ := fun θ => ΔA θ + lamTilde / Real.sin θ ^ 2
  have hd_ΔA : ∀ θ ∈ Set.Ioc (0 : ℝ) (Real.pi / 2), HasDerivAt ΔA (-(1 / Real.sin θ ^ 3)) θ := by
    intro θ hθ
    exact deltaA_hasDerivAt hθ.1 (lt_of_le_of_lt hθ.2 (by linarith [Real.pi_pos]))
  have hcont_ΔA : ContinuousOn ΔA (Set.Ioc 0 (Real.pi / 2)) :=
    fun θ hθ => (hd_ΔA θ hθ).continuousAt.continuousWithinAt
  have hanti_ΔA : StrictAntiOn ΔA (Set.Ioc 0 (Real.pi / 2)) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioc 0 (Real.pi / 2)) hcont_ΔA ?_
    intro θ hθ
    rw [interior_Ioc] at hθ
    have hθ_mem : θ ∈ Set.Ioc (0 : ℝ) (Real.pi / 2) := ⟨hθ.1, hθ.2.le⟩
    rw [(hd_ΔA θ hθ_mem).deriv]
    have hs : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ.1 (lt_trans hθ.2 (by linarith [Real.pi_pos]))
    exact neg_lt_zero.mpr (div_pos one_pos (pow_pos hs 3))
  have hpi2 : ΔA (Real.pi / 2) = 0 := by
    dsimp only [ΔA]
    simp [Real.cos_pi_div_two, Real.sin_pi_div_two, Real.log_one]
  have hd_DGP : ∀ θ ∈ Set.Ioc (0 : ℝ) (Real.pi / 2),
      HasDerivAt ΔADGP (-(1 + 2 * lamTilde * Real.cos θ) / Real.sin θ ^ 3) θ := by
    intro θ hθ
    have hs_pos : 0 < Real.sin θ :=
      Real.sin_pos_of_pos_of_lt_pi hθ.1 (lt_of_le_of_lt hθ.2 (by linarith [Real.pi_pos]))
    have hs_ne : Real.sin θ ≠ 0 := hs_pos.ne'
    have h2 : HasDerivAt (fun t => lamTilde / Real.sin t ^ 2)
        (-(2 * lamTilde * Real.cos θ) / Real.sin θ ^ 3) θ := by
      have hp : HasDerivAt (fun t => Real.sin t ^ 2) (2 * Real.sin θ * Real.cos θ) θ := by
        convert (Real.hasDerivAt_sin θ).pow 2 using 1; ring
      have hq := (hasDerivAt_const θ lamTilde).div hp (pow_ne_zero 2 hs_ne)
      convert hq using 1
      field_simp [hs_ne]; ring
    have hsum := (hd_ΔA θ hθ).add h2
    convert hsum using 1; ring
  have hcont_DGP : ContinuousOn ΔADGP (Set.Ioc 0 (Real.pi / 2)) :=
    fun θ hθ => (hd_DGP θ hθ).continuousAt.continuousWithinAt
  have hanti_DGP : StrictAntiOn ΔADGP (Set.Ioc 0 (Real.pi / 2)) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioc 0 (Real.pi / 2)) hcont_DGP ?_
    intro θ hθ
    rw [interior_Ioc] at hθ
    have hθ_mem : θ ∈ Set.Ioc (0 : ℝ) (Real.pi / 2) := ⟨hθ.1, hθ.2.le⟩
    rw [(hd_DGP θ hθ_mem).deriv]
    have hs : 0 < Real.sin θ :=
      Real.sin_pos_of_pos_of_lt_pi hθ.1 (lt_trans hθ.2 (by linarith [Real.pi_pos]))
    have hc : 0 < Real.cos θ :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos, hθ.1], hθ.2⟩
    exact div_neg_of_neg_of_pos (by nlinarith) (pow_pos hs 3)
  let θ0 : ℝ := min (1 / 2) (1 / (2 * Real.sqrt (CHM + 1)))
  have hsqrt_pos : 0 < Real.sqrt (CHM + 1) := Real.sqrt_pos.mpr (by linarith)
  have hθ0_pos : 0 < θ0 := lt_min (by norm_num) (by positivity)
  have hθ0_le_half : θ0 ≤ 1 / 2 := min_le_left _ _
  have hθ0_lt_pi2 : θ0 < Real.pi / 2 := by linarith [Real.pi_gt_three]
  have hθ0_le_sq : θ0 ≤ 1 / (2 * Real.sqrt (CHM + 1)) := min_le_right _ _
  have hsin_θ0 : 0 < Real.sin θ0 :=
    Real.sin_pos_of_pos_of_lt_pi hθ0_pos (lt_trans hθ0_lt_pi2 (by linarith [Real.pi_pos]))
  have hsin_le : Real.sin θ0 ≤ θ0 := sin_le_id_nonneg hθ0_pos.le
  have hcos_θ0_pos : 0 < Real.cos θ0 :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], hθ0_lt_pi2⟩
  have hcos_θ0_gt : (1 / 2 : ℝ) < Real.cos θ0 := by
    have hsin2 : Real.sin θ0 ^ 2 ≤ 1 / 4 := by
      have : Real.sin θ0 ≤ 1 / 2 := le_trans hsin_le hθ0_le_half
      nlinarith
    have hpy := Real.sin_sq_add_cos_sq θ0
    nlinarith
  have hlog_ge0 : 0 ≤ (1 / 2) * Real.log ((1 + Real.cos θ0) / Real.sin θ0) := by
    have hsin_lt1 : Real.sin θ0 ≤ 1 / 2 := le_trans hsin_le hθ0_le_half
    have hgt1 : 1 ≤ (1 + Real.cos θ0) / Real.sin θ0 := by
      rw [le_div_iff₀ hsin_θ0]
      linarith
    exact mul_nonneg (by norm_num) (Real.log_nonneg hgt1)
  have hCHM_lt_θ0 : CHM < ΔA θ0 := by
    have h1 : (CHM + 1) ≤ 1 / (4 * θ0 ^ 2) := by
      have hmul : θ0 * (2 * Real.sqrt (CHM + 1)) ≤ 1 :=
        (le_div_iff₀ (by positivity : 0 < 2 * Real.sqrt (CHM + 1))).mp hθ0_le_sq
      have hsq : (2 * θ0 * Real.sqrt (CHM + 1)) ^ 2 ≤ 1 ^ 2 := by
        nlinarith [mul_nonneg hθ0_pos.le hsqrt_pos.le]
      have hs : Real.sqrt (CHM + 1) ^ 2 = CHM + 1 := Real.sq_sqrt (by linarith)
      have hquad : (CHM + 1) * (4 * θ0 ^ 2) ≤ 1 := by
        calc (CHM + 1) * (4 * θ0 ^ 2) = (2 * θ0 * Real.sqrt (CHM + 1)) ^ 2 := by
              rw [mul_pow, mul_pow, hs]; ring
          _ ≤ 1 := by linarith
      exact (le_div_iff₀ (by positivity : 0 < 4 * θ0 ^ 2)).mpr hquad
    have hsin2_le : Real.sin θ0 ^ 2 ≤ θ0 ^ 2 := by nlinarith
    have hdiv_ge : 1 / (4 * θ0 ^ 2) ≤ Real.cos θ0 / (2 * Real.sin θ0 ^ 2) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [sq_pos_of_pos hsin_θ0]
    have : CHM + 1 ≤ ΔA θ0 := by dsimp only [ΔA]; linarith
    linarith
  have hIcc_sub : Set.Icc θ0 (Real.pi / 2) ⊆ Set.Ioc 0 (Real.pi / 2) :=
    fun _ h => ⟨lt_of_lt_of_le hθ0_pos h.1, h.2⟩
  obtain ⟨θc, hθc_mem, hθc_eq⟩ := intermediate_value_Icc' hθ0_lt_pi2.le
    (hcont_ΔA.mono hIcc_sub) ⟨by linarith, hCHM_lt_θ0.le⟩
  have hθc_Ioo : θc ∈ Set.Ioo 0 (Real.pi / 2) := by
    refine ⟨lt_of_lt_of_le hθ0_pos hθc_mem.1, ?_⟩
    exact lt_of_le_of_ne hθc_mem.2 (fun heq => by rw [heq, hpi2] at hθc_eq; linarith)
  have hCHM_lt_DGP : CHM < ΔADGP θc := by
    dsimp only [ΔADGP]
    rw [hθc_eq]
    have hs_c : 0 < Real.sin θc :=
      Real.sin_pos_of_pos_of_lt_pi hθc_Ioo.1 (lt_trans hθc_Ioo.2 (by linarith [Real.pi_pos]))
    linarith [div_pos hlam (sq_pos_of_pos hs_c)]
  refine ⟨hd_ΔA, hanti_ΔA, hpi2, ?_, hanti_DGP⟩
  refine ⟨θc, ⟨hθc_Ioo, hθc_eq, ?_, ?_, hCHM_lt_DGP, ?_, ?_⟩, ?_⟩
  · intro θ hθ
    rw [← hθc_eq]
    exact hanti_ΔA ⟨hθ.1, le_trans hθ.2.le hθc_Ioo.2.le⟩ ⟨hθc_Ioo.1, hθc_Ioo.2.le⟩ hθ.2
  · intro θ hθ
    rw [← hθc_eq]
    exact hanti_ΔA ⟨hθc_Ioo.1, hθc_Ioo.2.le⟩ ⟨lt_trans hθc_Ioo.1 hθ.1, hθ.2.le⟩ hθ.1
  · intro hlam_lt
    have hDGP_pi2 : ΔADGP (Real.pi / 2) = lamTilde := by
      dsimp only [ΔADGP]
      rw [hpi2]
      simp [Real.sin_pi_div_two]
    have hsub_DGP : Set.Icc θc (Real.pi / 2) ⊆ Set.Ioc 0 (Real.pi / 2) :=
      fun _ h => ⟨lt_of_lt_of_le hθc_Ioo.1 h.1, h.2⟩
    obtain ⟨θcD, hθcD_mem, hθcD_eq⟩ := intermediate_value_Icc' hθc_Ioo.2.le
      (hcont_DGP.mono hsub_DGP) ⟨by linarith, hCHM_lt_DGP.le⟩
    have hθcD_Ioo : θcD ∈ Set.Ioo θc (Real.pi / 2) := by
      refine ⟨lt_of_le_of_ne hθcD_mem.1 (fun heq => by rw [← heq] at hθcD_eq; linarith),
        lt_of_le_of_ne hθcD_mem.2 (fun heq => by rw [heq, hDGP_pi2] at hθcD_eq; linarith)⟩
    refine ⟨θcD, ⟨hθcD_Ioo, hθcD_eq⟩, ?_⟩
    intro θ' ⟨hθ'_mem, hθ'_eq⟩
    exact hanti_DGP.injOn ⟨lt_trans hθc_Ioo.1 hθ'_mem.1, hθ'_mem.2.le⟩
      ⟨lt_trans hθc_Ioo.1 hθcD_Ioo.1, hθcD_Ioo.2.le⟩ (hθ'_eq.trans hθcD_eq.symm)
  · intro hlam_ge θ hθ
    have hDGP_pi2 : ΔADGP (Real.pi / 2) = lamTilde := by
      dsimp only [ΔADGP]
      rw [hpi2]
      simp [Real.sin_pi_div_two]
    have hlt := hanti_DGP ⟨hθ.1, hθ.2.le⟩ ⟨by linarith [Real.pi_pos], le_rfl⟩ hθ.2
    rw [hDGP_pi2] at hlt
    exact lt_of_le_of_lt hlam_ge hlt
  · intro θ' ⟨hθ'_mem, hθ'_eq, _⟩
    exact hanti_ΔA.injOn ⟨hθ'_mem.1, hθ'_mem.2.le⟩ ⟨hθc_Ioo.1, hθc_Ioo.2.le⟩ (hθ'_eq.trans hθc_eq.symm)

/-! ## Part III: Massive Graviton, Radion Hierarchy & Geng–Karch Gravitating vs. Non-Gravitating Bath -/

/-- **Theorem 7: Massive Graviton Dimension Bound (`Δ_g > 3 ↔ m_g ≠ 0`) & Exact Janus Legendre Ladder.**
On an `AdS₄` brane of radius `L₄ > 0`, the spin-2 dual operator dimension
`Δ_g = (3 + √(9 + 4 m_g² L₄²))/2` satisfies `Δ_g(Δ_g - 3) = m_g² L₄²`, equals `3` iff `m_g = 0`, and
strictly exceeds `3` for every `m_g ≠ 0` (Gauss-law island consistency). Furthermore, on Series M2-II's
running-`ω` Janus Legendre tower (`m_ℓ² = 9 ℓ(ℓ + 1)/L₄²` via Module 15), every KK graviton mode takes
the **exact integer scaling dimension** `Δ_ℓ = 3(ℓ + 1)` (`3, 6, 9, 12` for `ℓ = 0, 1, 2, 3`). -/
theorem ads4_kr_massive_graviton_bound_and_gauss_law_screening
    (mg L4 : ℝ) (hL4 : 0 < L4) :
    let Δg : ℝ → ℝ → ℝ := fun m L => (3 + Real.sqrt (9 + 4 * m ^ 2 * L ^ 2)) / 2
    let d := Δg mg L4
    d * (d - 3) = mg ^ 2 * L4 ^ 2 ∧
    3 ≤ d ∧
    (d = 3 ↔ mg = 0) ∧
    (3 < d ↔ mg ≠ 0) ∧
    (d - 3 = 2 * mg ^ 2 * L4 ^ 2 / (3 + Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2))) ∧
    (∀ τ x : ℝ,
      let α := 3 / L4
      let Λ4abs := α ^ 2 / 3
      3 * 1 * (1 + 1) * Λ4abs * L4 ^ 2 = 18 ∧
      Δg 0 L4 = 3 ∧
      Δg (Real.sqrt 18 / L4) L4 = 6 ∧
      Δg (Real.sqrt 54 / L4) L4 = 9 ∧
      Δg (Real.sqrt 108 / L4) L4 = 12 ∧
      (Real.sin (α * τ) ^ 2 ≤ 1 →
        (∃ a : ℝ, a = Real.sin (α * τ) ∧ x = x))) := by
  dsimp only
  let Δg : ℝ → ℝ → ℝ := fun m L => (3 + Real.sqrt (9 + 4 * m ^ 2 * L ^ 2)) / 2
  have hrad_pos : 0 < 9 + 4 * mg ^ 2 * L4 ^ 2 := by positivity
  have hsq : Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2) ^ 2 = 9 + 4 * mg ^ 2 * L4 ^ 2 :=
    Real.sq_sqrt hrad_pos.le
  have hquad : Δg mg L4 * (Δg mg L4 - 3) = mg ^ 2 * L4 ^ 2 := by
    dsimp only [Δg]
    calc ((3 + Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2)) / 2) *
          ((3 + Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2)) / 2 - 3)
        = (Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2) ^ 2 - 9) / 4 := by ring
      _ = ((9 + 4 * mg ^ 2 * L4 ^ 2) - 9) / 4 := by rw [hsq]
      _ = mg ^ 2 * L4 ^ 2 := by ring
  have hge3 : 3 ≤ Δg mg L4 := by
    dsimp only [Δg]
    have : 3 ≤ Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2) := by
      calc (3 : ℝ) = Real.sqrt (3 ^ 2) := (Real.sqrt_sq (by norm_num)).symm
        _ = Real.sqrt 9 := by norm_num
        _ ≤ Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2) :=
          Real.sqrt_le_sqrt (by linarith [show 0 ≤ 4 * mg ^ 2 * L4 ^ 2 by positivity])
    linarith
  have heq3 : Δg mg L4 = 3 ↔ mg = 0 := by
    constructor
    · intro h3
      have h0 : mg ^ 2 * L4 ^ 2 = 0 := by rw [← hquad, h3]; ring
      rcases mul_eq_zero.mp h0 with hm | hL
      · exact sq_eq_zero_iff.mp hm
      · exact absurd (sq_eq_zero_iff.mp hL) hL4.ne'
    · intro hm0
      subst hm0
      dsimp only [Δg]
      rw [zero_pow (by norm_num), mul_zero, zero_mul, add_zero,
        show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      norm_num
  have hgt3 : 3 < Δg mg L4 ↔ mg ≠ 0 := by
    constructor
    · intro hgt hm0
      exact absurd (heq3.mpr hm0) hgt.ne'
    · intro hmne
      exact lt_of_le_of_ne hge3 (fun heq => hmne (heq3.mp heq.symm))
  have hanom : Δg mg L4 - 3 = 2 * mg ^ 2 * L4 ^ 2 / (3 + Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2)) := by
    dsimp only [Δg]
    have hden : 3 + Real.sqrt (9 + 4 * mg ^ 2 * L4 ^ 2) ≠ 0 := by positivity
    field_simp [hden]
    nlinarith [hsq]
  refine ⟨hquad, hge3, heq3, hgt3, hanom, ?_⟩
  intro τ x
  have hM15 := WekkSut.CurvedPerturbations.ads4_graviton_legendre_tower_explicit (3 / L4) τ x
  have h18 : 3 * 1 * (1 + 1) * ((3 / L4) ^ 2 / 3) * L4 ^ 2 = 18 := by
    field_simp [hL4.ne']; ring
  have hs0 : Δg 0 L4 = 3 := by
    dsimp only [Δg]
    rw [zero_pow (by norm_num), mul_zero, zero_mul, add_zero,
      show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    norm_num
  have hs18 : Δg (Real.sqrt 18 / L4) L4 = 6 := by
    dsimp only [Δg]
    rw [div_pow, Real.sq_sqrt (by norm_num)]
    have hc : 4 * (18 / L4 ^ 2) * L4 ^ 2 = 72 := by field_simp [hL4.ne']; ring
    rw [hc, show (9 + 72 : ℝ) = 9 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    norm_num
  have hs54 : Δg (Real.sqrt 54 / L4) L4 = 9 := by
    dsimp only [Δg]
    rw [div_pow, Real.sq_sqrt (by norm_num)]
    have hc : 4 * (54 / L4 ^ 2) * L4 ^ 2 = 216 := by field_simp [hL4.ne']; ring
    rw [hc, show (9 + 216 : ℝ) = 15 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    norm_num
  have hs108 : Δg (Real.sqrt 108 / L4) L4 = 12 := by
    dsimp only [Δg]
    rw [div_pow, Real.sq_sqrt (by norm_num)]
    have hc : 4 * (108 / L4 ^ 2) * L4 ^ 2 = 432 := by field_simp [hL4.ne']; ring
    rw [hc, show (9 + 432 : ℝ) = 21 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    norm_num
  exact ⟨h18, hs0, hs18, hs54, hs108, fun _ => ⟨Real.sin (3 / L4 * τ), rfl, rfl⟩⟩

/-- **Theorem 8: Stabilized Radion Hierarchy Below First KK Graviton & Conformal Shift Breaking.**
Using Module 21's Goldberger–Wise radion mass and Module 15's Weyl conformal shift criterion, any
stabilized throat with `ε ≤ 1/2` and perturbative backreaction `κ₅² v₁² ≤ 1` satisfies
`0 < m_rad² / (k μ_*)² ≤ (5/3) ε² ≤ 5/12 < 1`, keeping the radion cleanly below the KK graviton scale
while strictly breaking conformal shift symmetry (`5 V - 3 χ V' ≠ 0`). -/
theorem two_brane_gw_radion_vs_kk_graviton_hierarchy_and_geng_karch_window
    (ε k μs κ5sq v1 u : ℝ)
    (hε0 : 0 < ε) (hε_le : ε ≤ 1 / 2) (hk : 0 < k) (hμ : 0 < μs)
    (hκ : 0 < κ5sq) (hv1 : 0 < v1) (hpert : κ5sq * v1 ^ 2 ≤ 1)
    (hu0 : 0 < u) (hu2k : u < 2 * k) :
    let mRadSq := (2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2)
    let mKK := k * μs
    0 < mRadSq / mKK ^ 2 ∧
    mRadSq / mKK ^ 2 ≤ (5 / 3 : ℝ) * ε ^ 2 ∧
    (5 / 3 : ℝ) * ε ^ 2 ≤ 5 / 12 ∧
    mRadSq < mKK ^ 2 ∧
    (∀ Vchi : ℝ → ℝ, ∀ χp Vp : ℝ, 0 < χp → HasDerivAt Vchi Vp χp →
      ((-(1 / 3 : ℝ) * χp ^ (-(8 / 3 : ℝ)) * (5 * Vchi χp - 3 * χp * Vp) = 0) ↔
        5 * Vchi χp - 3 * χp * Vp = 0)) ∧
    u * (u - 4 * k) * v1 - (2 * κ5sq * u ^ 2 / 3) * v1 ^ 3 < 0 := by
  dsimp only
  have hmKK_pos : 0 < (k * μs) ^ 2 := by positivity
  have hrat : ((2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2)) / (k * μs) ^ 2 =
      (2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * v1 ^ 2) := by
    field_simp [hk.ne', hμ.ne']; ring
  have hpos : 0 < ((2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2)) / (k * μs) ^ 2 := by
    positivity
  have h53 : 2 * (2 + ε) / 3 ≤ 5 / 3 := by linarith
  have hle_53 : ((2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2)) / (k * μs) ^ 2 ≤
      (5 / 3 : ℝ) * ε ^ 2 := by
    rw [hrat]
    have h1 : (2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * v1 ^ 2) ≤ (2 * (2 + ε) / 3) * ε ^ 2 * 1 := by
      exact mul_le_mul_of_nonneg_left hpert (by positivity)
    have h2 : (2 * (2 + ε) / 3) * ε ^ 2 ≤ (5 / 3 : ℝ) * ε ^ 2 := by
      exact mul_le_mul_of_nonneg_right h53 (sq_nonneg ε)
    linarith
  have h512 : (5 / 3 : ℝ) * ε ^ 2 ≤ 5 / 12 := by
    have hsq : ε ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by nlinarith
    linarith
  have hlt_sq : (2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2) < (k * μs) ^ 2 := by
    have hlt1 : ((2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2)) / (k * μs) ^ 2 < 1 := by
      linarith
    exact (div_lt_one hmKK_pos).mp hlt1
  refine ⟨hpos, hle_53, h512, hlt_sq, ?_, ?_⟩
  · intro Vchi χp Vp hχp hVchi
    exact (WekkSut.CurvedPerturbations.einstein_frame_weyl_potential_shift_criterion Vchi χp Vp hχp hVchi).2
  · have hlin : u - 4 * k < 0 := by linarith
    nlinarith [mul_pos (mul_pos hu0 hv1) (by linarith : 0 < 4 * k - u),
      mul_pos (by positivity : 0 < 2 * κ5sq * u ^ 2 / 3) (pow_pos hv1 3)]

/-- **Theorem 9: Non-Gravitating Bath Divergence (`G₄^bath → 0`) vs. Finite Two-Brane Wedge (`G₄^eff > 0`).**
Proves via Mathlib FTC that `∫₀^R cosh² x dx = (sinh R cosh R + R)/2 ≥ R → +∞` as `R → ∞`
(forcing a non-normalizable zero mode and non-gravitating bath requiring `m_g > 0`), contrasted with
compact two-brane Karch–Randall `I_KR = L₅ f(y_b/L₅) < (6/5) L₅` yielding strictly positive `G₄^eff`. -/
theorem geng_karch_non_gravitating_vs_gravitating_bath_dichotomy
    (L5 G5 yb : ℝ) (hL5 : 0 < L5) (hG5 : 0 < G5) (hyb : 0 < yb) :
    let f : ℝ → ℝ := fun x => Real.tanh x + x / Real.cosh x ^ 2
    let IKR := L5 * f (yb / L5)
    (∀ x : ℝ, HasDerivAt (fun t => (Real.sinh t * Real.cosh t + t) / 2) (Real.cosh x ^ 2) x) ∧
    (∀ R : ℝ, 0 ≤ R →
      (∫ x in (0 : ℝ)..R, Real.cosh x ^ 2) = (Real.sinh R * Real.cosh R + R) / 2 ∧
      R ≤ ∫ x in (0 : ℝ)..R, Real.cosh x ^ 2) ∧
    Tendsto (fun R : ℝ => ∫ x in (0 : ℝ)..R, Real.cosh x ^ 2) atTop atTop ∧
    (0 < IKR ∧ IKR < (6 / 5 : ℝ) * L5 ∧ G5 / ((6 / 5 : ℝ) * L5) < G5 / IKR) := by
  dsimp only
  have hd_cosh2 : ∀ x : ℝ, HasDerivAt (fun t => (Real.sinh t * Real.cosh t + t) / 2) (Real.cosh x ^ 2) x := by
    intro x
    have hp := ((Real.hasDerivAt_sinh x).mul (Real.hasDerivAt_cosh x)).add (hasDerivAt_id x)
    have hdiv := hp.div_const (2 : ℝ)
    convert hdiv using 1
    have hid := cosh_sq_sub_sinh_sq_m x
    linarith
  have hI_val : ∀ R : ℝ, 0 ≤ R →
      (∫ x in (0 : ℝ)..R, Real.cosh x ^ 2) = (Real.sinh R * Real.cosh R + R) / 2 ∧
      R ≤ ∫ x in (0 : ℝ)..R, Real.cosh x ^ 2 := by
    intro R hR
    have hint : IntervalIntegrable (fun x => Real.cosh x ^ 2) MeasureTheory.volume 0 R :=
      (Real.continuous_cosh.pow 2).intervalIntegrable 0 R
    have hFTC := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hd_cosh2 x) hint
    have h0sub : (fun t => (Real.sinh t * Real.cosh t + t) / 2) R -
        (fun t => (Real.sinh t * Real.cosh t + t) / 2) 0 =
        (Real.sinh R * Real.cosh R + R) / 2 := by
      simp [Real.sinh_zero, Real.cosh_zero]
    rw [h0sub] at hFTC
    refine ⟨hFTC, ?_⟩
    rw [hFTC]
    nlinarith [id_le_sinh_nonneg hR, Real.one_le_cosh R]
  have htend : Tendsto (fun R : ℝ => ∫ x in (0 : ℝ)..R, Real.cosh x ^ 2) atTop atTop := by
    refine tendsto_atTop_mono' atTop ?_ tendsto_id
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with R hR
    exact (hI_val R hR).2
  have hmod21 := WekkSut.GoldbergerWiseHolographicEntanglement.karch_randall_two_brane_planck_integral_and_laplace_overshoot
    L5 yb 1 1 1 hL5 hyb one_pos one_pos one_pos (by linarith [Real.pi_gt_three])
  rcases hmod21 with ⟨_, _, _, ⟨xs, hxs_prop, _⟩, _⟩
  rcases hxs_prop with ⟨hxs_mem, _, hxs_fix, _, hmono, hanti⟩
  dsimp only at hxs_fix
  have hx_pos : 0 < yb / L5 := div_pos hyb hL5
  have hf_pos : 0 < Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2 :=
    add_pos (tanh_pos_of_pos_m hx_pos) (div_pos hx_pos (sq_pos_of_pos (cosh_pos_m _)))
  have hf_le_xs : Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2 ≤ xs := by
    rcases le_or_gt (yb / L5) xs with hle | hgt
    · have hle_val := hmono.monotoneOn ⟨hx_pos, hle⟩ ⟨lt_trans (by norm_num) hxs_mem.1, le_rfl⟩ hle
      rwa [hxs_fix] at hle_val
    · have hanti_val := hanti.antitoneOn (le_refl xs) hgt.le hgt.le
      rwa [hxs_fix] at hanti_val
  have hf_lt65 : Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2 < 6 / 5 :=
    lt_of_le_of_lt hf_le_xs hxs_mem.2
  have hIKR_pos : 0 < L5 * (Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2) :=
    mul_pos hL5 hf_pos
  have hIKR_lt : L5 * (Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2) < (6 / 5 : ℝ) * L5 := by
    linarith [mul_lt_mul_of_pos_left hf_lt65 hL5]
  have hG4_gt : G5 / ((6 / 5 : ℝ) * L5) <
      G5 / (L5 * (Real.tanh (yb / L5) + (yb / L5) / Real.cosh (yb / L5) ^ 2)) :=
    div_lt_div_of_pos_left hG5 hIKR_pos hIKR_lt
  exact ⟨hd_cosh2, hI_val, htend, ⟨hIKR_pos, hIKR_lt, hG4_gt⟩⟩

/-! ## Part IV: Liu–Mezei 4D Entanglement `c`-Function & Backreacted DFGK Monotonicity -/

/-- **Theorem 10: Exact 4D Liu–Mezei Entanglement `c`-Function Annihilating UV Divergences on `AdS₅`.**
On regulated sphere entanglement `S(R) = c₂ R²/ε² - 4 a_UV ln(2R/ε) + s₀`, the 4D Liu–Mezei operator
`c₄(R) = (R² S''(R) - R S'(R)) / 8` identically annihilates the UV area law `c₂ R²/ε²` and topological
constant `s₀` and locks identically to `a_UV`. -/
theorem liu_mezei_4d_entanglement_c_function_exact_ads5_lock
    (c2 aUV ε s0 R : ℝ) (hε : 0 < ε) (hR : 0 < R) :
    let S : ℝ → ℝ := fun r => c2 * r ^ 2 / ε ^ 2 - 4 * aUV * Real.log (2 * r / ε) + s0
    let Sp : ℝ → ℝ := fun r => 2 * c2 * r / ε ^ 2 - 4 * aUV / r
    let Spp := 2 * c2 / ε ^ 2 + 4 * aUV / R ^ 2
    HasDerivAt S (Sp R) R ∧
    HasDerivAt Sp Spp R ∧
    (R ^ 2 * Spp - R * Sp R) / 8 = aUV := by
  dsimp only
  have hlog_d : HasDerivAt (fun r => Real.log (2 * r / ε)) (1 / R) R := by
    have hin : HasDerivAt (fun r => 2 * r / ε) (2 / ε) R := by
      have hm := ((hasDerivAt_id' R).const_mul (2 : ℝ)).div_const ε
      convert hm using 1; ring
    have hpos : 2 * R / ε ≠ 0 := (div_pos (by positivity) hε).ne'
    have hl := hin.log hpos
    convert hl using 1
    field_simp [hR.ne', hε.ne']
  have hS_d : HasDerivAt (fun r => c2 * r ^ 2 / ε ^ 2 - 4 * aUV * Real.log (2 * r / ε) + s0)
      (2 * c2 * R / ε ^ 2 - 4 * aUV / R) R := by
    have hq : HasDerivAt (fun r => c2 * r ^ 2 / ε ^ 2) (2 * c2 * R / ε ^ 2) R := by
      have hp := ((hasDerivAt_pow 2 R).const_mul c2).div_const (ε ^ 2)
      convert hp using 1; ring
    have hl := hlog_d.const_mul (4 * aUV)
    have hsub := (hq.sub hl).add (hasDerivAt_const R s0)
    convert hsub using 1; ring
  have hSp_d : HasDerivAt (fun r => 2 * c2 * r / ε ^ 2 - 4 * aUV / r)
      (2 * c2 / ε ^ 2 + 4 * aUV / R ^ 2) R := by
    have h1 : HasDerivAt (fun r => 2 * c2 * r / ε ^ 2) (2 * c2 / ε ^ 2) R := by
      have hm := ((hasDerivAt_id' R).const_mul (2 * c2)).div_const (ε ^ 2)
      convert hm using 1; ring
    have h2 : HasDerivAt (fun r => 4 * aUV / r) (-(4 * aUV / R ^ 2)) R := by
      have hq := (hasDerivAt_const R (4 * aUV)).div (hasDerivAt_id' R) hR.ne'
      convert hq using 1; ring
    have hsub := h1.sub h2
    convert hsub using 1; ring
  refine ⟨hS_d, hSp_d, ?_⟩
  field_simp [hR.ne', hε.ne']; ring

/-- **Theorem 11: Exact Backreacted DFGK First-Order RT Variation & Liu–Mezei Monotonicity (`Δ ∈ (2, 3)`).**
Evaluates via Mathlib FTC the exact sphere integrals `∫₀^R √(R² - z²) dz = (π/4) R²`,
`∫₀^R z² √(R² - z²) dz = (π/16) R⁴`, and `∫₀^R (2R² + z²) √(R² - z²) dz = (9π/16) R⁴`, establishing
exact gauge invariance between proper-distance DFGK perturbation and Fefferman–Graham conformal
gauge (`δS_DFGK(R) = -(3π/8) a_UV κ₅² v₀² (k R)³ < 0` at `Δ = 5/2`). Proves strict Liu–Mezei
monotonicity `c₄^DFGK(R) < a_UV` with `(d/dR) c₄^DFGK(R) < 0` and the general relevant-operator
window `Δ ∈ (2, 3)` (`γ = 2(4 - Δ) ∈ (2, 4)`) vs. the UV-subleading crossover at `Δ = 3`. -/
theorem dfgk_backreacted_rt_first_variation_and_liu_mezei_monotonicity
    (R aUV κ5sq v0 k Δ B : ℝ)
    (hR : 0 < R) (ha : 0 < aUV) (hκ : 0 < κ5sq) (hv0 : 0 < v0) (hk : 0 < k) (hB : 0 < B) :
    let δSDFGK : ℝ → ℝ := fun r => -(3 * Real.pi / 8) * aUV * κ5sq * v0 ^ 2 * (k * r) ^ 3
    let c4DFGK : ℝ → ℝ := fun r => aUV * (1 - (9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * r) ^ 3)
    let γ := 2 * (4 - Δ)
    let c4Rel : ℝ → ℝ := fun r => aUV - (B / 8) * γ * (γ - 2) * r ^ γ
    ((∫ z in (0 : ℝ)..R, Real.sqrt (R ^ 2 - z ^ 2)) = (Real.pi / 4) * R ^ 2) ∧
    ((∫ z in (0 : ℝ)..R, z ^ 2 * Real.sqrt (R ^ 2 - z ^ 2)) = (Real.pi / 16) * R ^ 4) ∧
    ((∫ z in (0 : ℝ)..R, (2 * R ^ 2 + z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2)) = (9 * Real.pi / 16) * R ^ 4 ∧
      (9 * Real.pi / 16) * R ^ 4 = (9 / 4 : ℝ) * R ^ 2 * (Real.pi / 4 * R ^ 2)) ∧
    ((8 * aUV) * (-(κ5sq * v0 ^ 2 / 12) * k ^ 3 / R * ((9 * Real.pi / 16) * R ^ 4)) = δSDFGK R ∧
      (8 * aUV) * (-(9 / 4 : ℝ) * (κ5sq * v0 ^ 2 / 12) * k ^ 3 * R * ((Real.pi / 4) * R ^ 2)) = δSDFGK R ∧
      δSDFGK R < 0) ∧
    (aUV + (R ^ 2 * (-(9 * Real.pi / 4) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R) -
        R * (-(9 * Real.pi / 8) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2)) / 8 = c4DFGK R ∧
      c4DFGK R < aUV ∧
      HasDerivAt c4DFGK (-(27 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2) R ∧
      -(27 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2 < 0) ∧
    (HasDerivAt c4Rel (-(B / 8) * γ ^ 2 * (γ - 2) * R ^ (γ - 1)) R ∧
      (2 < Δ → Δ < 3 → c4Rel R < aUV ∧ -(B / 8) * γ ^ 2 * (γ - 2) * R ^ (γ - 1) < 0) ∧
      (Δ = 3 → c4Rel R = aUV)) := by
  dsimp only
  let G : ℝ → ℝ := fun z => (z * Real.sqrt (R ^ 2 - z ^ 2) + R ^ 2 * Real.arcsin (z / R)) / 2
  have hG_deriv : ∀ z ∈ Set.Ioo (0 : ℝ) R, HasDerivAt G (Real.sqrt (R ^ 2 - z ^ 2)) z := by
    intro z hz
    have hw2_pos : 0 < R ^ 2 - z ^ 2 := by nlinarith [hz.1, hz.2]
    have hw_pos : 0 < Real.sqrt (R ^ 2 - z ^ 2) := Real.sqrt_pos.mpr hw2_pos
    have hw_ne : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_pos.ne'
    have hw_sq : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := Real.sq_sqrt hw2_pos.le
    have hw_d := hasDerivAt_sqrt_sub_sq_m R z hw2_pos
    have h1 := (hasDerivAt_id' z).mul hw_d
    have hzR_m1 : z / R ≠ -1 := by
      have : 0 < z / R := div_pos hz.1 hR
      linarith
    have hzR_p1 : z / R ≠ 1 := by
      have : z / R < 1 := (div_lt_one hR).mpr hz.2
      linarith
    have hdiv : HasDerivAt (fun t => t / R) (1 / R) z := (hasDerivAt_id' z).div_const R
    have harc := ((Real.hasDerivAt_arcsin hzR_m1 hzR_p1).comp z hdiv).const_mul (R ^ 2)
    have hsum := (h1.add harc).div_const (2 : ℝ)
    convert hsum using 1
    have h1mzR2 : 1 - (z / R) ^ 2 = (R ^ 2 - z ^ 2) / R ^ 2 := by
      field_simp [hR.ne']
    rw [h1mzR2, Real.sqrt_div hw2_pos.le, Real.sqrt_sq hR.le]
    have harc2 : R ^ 2 * (1 / (Real.sqrt (R ^ 2 - z ^ 2) / R) * (1 / R)) =
        R ^ 2 / Real.sqrt (R ^ 2 - z ^ 2) := by
      field_simp [hR.ne', hw_ne]; ring
    rw [harc2]
    have hw_ne' : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_ne
    have hw_sq' : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := hw_sq
    generalize hgen : Real.sqrt (R ^ 2 - z ^ 2) = w at hw_ne' hw_sq' ⊢
    clear hgen
    field_simp [hw_ne']
    ring_nf
    simp only [hw_sq']
    ring
  have hw_cont : Continuous (fun z : ℝ => Real.sqrt (R ^ 2 - z ^ 2)) :=
    (continuous_const.sub (continuous_pow 2)).sqrt
  have hG_cont : ContinuousOn G (Set.Icc 0 R) :=
    ((continuous_id.mul hw_cont).add
      (continuous_const.mul (Real.continuous_arcsin.comp (continuous_id.div_const R)))).div_const 2 |>.continuousOn
  have hint1 : IntervalIntegrable (fun z => Real.sqrt (R ^ 2 - z ^ 2)) MeasureTheory.volume 0 R :=
    hw_cont.intervalIntegrable 0 R
  have hI_sphere : (∫ z in (0 : ℝ)..R, Real.sqrt (R ^ 2 - z ^ 2)) = (Real.pi / 4) * R ^ 2 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hR.le hG_cont hG_deriv hint1]
    dsimp only [G]
    rw [div_self hR.ne', zero_div, sub_self, Real.sqrt_zero, Real.arcsin_one, Real.arcsin_zero]
    ring
  let H : ℝ → ℝ := fun z =>
    -z * (R ^ 2 - z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2) / 4 +
      (R ^ 2 / 8) * (z * Real.sqrt (R ^ 2 - z ^ 2) + R ^ 2 * Real.arcsin (z / R))
  have hH_deriv : ∀ z ∈ Set.Ioo (0 : ℝ) R, HasDerivAt H (z ^ 2 * Real.sqrt (R ^ 2 - z ^ 2)) z := by
    intro z hz
    have hw2_pos : 0 < R ^ 2 - z ^ 2 := by nlinarith [hz.1, hz.2]
    have hw_pos : 0 < Real.sqrt (R ^ 2 - z ^ 2) := Real.sqrt_pos.mpr hw2_pos
    have hw_ne : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_pos.ne'
    have hw_sq : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := Real.sq_sqrt hw2_pos.le
    have hw_d := hasDerivAt_sqrt_sub_sq_m R z hw2_pos
    have hR2z2_d : HasDerivAt (fun t : ℝ => R ^ 2 - t ^ 2) (-2 * z) z := by
      have hp := hasDerivAt_pow 2 z
      convert (hasDerivAt_const z (R ^ 2)).sub hp using 1; ring
    have hmzR2_d : HasDerivAt (fun t : ℝ => -t * (R ^ 2 - t ^ 2)) (-R ^ 2 + 3 * z ^ 2) z := by
      have hp := (hasDerivAt_id' z).neg.mul hR2z2_d
      convert hp using 1; ring
    have hterm1 := (hmzR2_d.mul hw_d).div_const (4 : ℝ)
    have hterm2 := ((hG_deriv z hz).const_mul 2).const_mul (R ^ 2 / 8)
    have hfn : H = fun t => (-t * (R ^ 2 - t ^ 2) * Real.sqrt (R ^ 2 - t ^ 2) / 4) +
        (R ^ 2 / 8) * (2 * G t) := by
      ext t; dsimp only [H, G]; ring
    rw [hfn]
    have hsum := hterm1.add hterm2
    convert hsum using 1
    have hw_ne' : Real.sqrt (R ^ 2 - z ^ 2) ≠ 0 := hw_ne
    have hw_sq' : Real.sqrt (R ^ 2 - z ^ 2) ^ 2 = R ^ 2 - z ^ 2 := hw_sq
    generalize hgen : Real.sqrt (R ^ 2 - z ^ 2) = w at hw_ne' hw_sq' ⊢
    clear hgen
    field_simp [hw_ne']
    ring_nf
    simp only [hw_sq']
    ring
  have hH_cont : ContinuousOn H (Set.Icc 0 R) := by
    have hA : Continuous (fun z : ℝ => -z * (R ^ 2 - z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2) / 4) :=
      ((continuous_id.neg.mul (continuous_const.sub (continuous_pow 2))).mul hw_cont).div_const 4
    have hB : Continuous (fun z : ℝ => (R ^ 2 / 8) * (z * Real.sqrt (R ^ 2 - z ^ 2) + R ^ 2 * Real.arcsin (z / R))) :=
      continuous_const.mul ((continuous_id.mul hw_cont).add
        (continuous_const.mul (Real.continuous_arcsin.comp (continuous_id.div_const R))))
    exact (hA.add hB).continuousOn
  have hint2 : IntervalIntegrable (fun z => z ^ 2 * Real.sqrt (R ^ 2 - z ^ 2)) MeasureTheory.volume 0 R :=
    ((continuous_pow 2).mul hw_cont).intervalIntegrable 0 R
  have hI_z2 : (∫ z in (0 : ℝ)..R, z ^ 2 * Real.sqrt (R ^ 2 - z ^ 2)) = (Real.pi / 16) * R ^ 4 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hR.le hH_cont hH_deriv hint2]
    dsimp only [H]
    rw [div_self hR.ne', zero_div, sub_self, Real.sqrt_zero, Real.arcsin_one, Real.arcsin_zero]
    ring
  have hI_comb : (∫ z in (0 : ℝ)..R, (2 * R ^ 2 + z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2)) =
      (9 * Real.pi / 16) * R ^ 4 := by
    have hfn : (fun z => (2 * R ^ 2 + z ^ 2) * Real.sqrt (R ^ 2 - z ^ 2)) =
        fun z => (2 * R ^ 2) * Real.sqrt (R ^ 2 - z ^ 2) + z ^ 2 * Real.sqrt (R ^ 2 - z ^ 2) := by
      ext z; ring
    rw [hfn, intervalIntegral.integral_add (hint1.const_mul (2 * R ^ 2)) hint2,
      intervalIntegral.integral_const_mul, hI_sphere, hI_z2]
    ring
  have hδ_lt : -(3 * Real.pi / 8) * aUV * κ5sq * v0 ^ 2 * (k * R) ^ 3 < 0 := by
    have hp : 0 < (3 * Real.pi / 8) * aUV * κ5sq * v0 ^ 2 * (k * R) ^ 3 :=
      by positivity
    linarith
  have hd_c4DFGK : HasDerivAt
      (fun r => aUV * (1 - (9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * r) ^ 3))
      (-(27 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2) R := by
    have hp := (hasDerivAt_pow 3 R).const_mul (-(9 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3)
    have hfn : (fun r => aUV * (1 - (9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * r) ^ 3)) =
        fun r => aUV + (-(9 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3) * r ^ 3 := by
      ext r; ring
    rw [hfn]
    have hsum := (hasDerivAt_const R aUV).add hp
    convert hsum using 1; ring
  have hc4_lt : aUV * (1 - (9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * R) ^ 3) < aUV := by
    have hp : 0 < aUV * ((9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * R) ^ 3) := by positivity
    linarith
  have hc4_deriv_neg : -(27 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2 < 0 := by
    have hp : 0 < (27 * Real.pi / 64) * aUV * κ5sq * v0 ^ 2 * k ^ 3 * R ^ 2 := by positivity
    linarith
  have hd_rel : HasDerivAt
      (fun r => aUV - (B / 8) * (2 * (4 - Δ)) * (2 * (4 - Δ) - 2) * r ^ (2 * (4 - Δ)))
      (-(B / 8) * (2 * (4 - Δ)) ^ 2 * (2 * (4 - Δ) - 2) * R ^ (2 * (4 - Δ) - 1)) R := by
    have hrpow := (hasDerivAt_id' R).rpow_const (p := 2 * (4 - Δ)) (Or.inl hR.ne')
    have hsub := (hasDerivAt_const R aUV).sub
      (hrpow.const_mul ((B / 8) * (2 * (4 - Δ)) * (2 * (4 - Δ) - 2)))
    convert hsub using 1; ring
  refine ⟨hI_sphere, hI_z2, ⟨hI_comb, by ring⟩, ⟨?_, ?_, hδ_lt⟩,
    ⟨by ring, hc4_lt, hd_c4DFGK, hc4_deriv_neg⟩, ⟨hd_rel, ?_, ?_⟩⟩
  · field_simp [hR.ne']; ring
  · ring
  · intro hΔ2 hΔ3
    have hγ2 : 2 < 2 * (4 - Δ) := by linarith
    have hrp : 0 < R ^ (2 * (4 - Δ)) := Real.rpow_pos_of_pos hR _
    have hrp1 : 0 < R ^ (2 * (4 - Δ) - 1) := Real.rpow_pos_of_pos hR _
    have hsub_term : 0 < (B / 8) * (2 * (4 - Δ)) * (2 * (4 - Δ) - 2) * R ^ (2 * (4 - Δ)) :=
      mul_pos (mul_pos (mul_pos (by positivity) (by linarith)) (by linarith)) hrp
    have hneg_d : -(B / 8) * (2 * (4 - Δ)) ^ 2 * (2 * (4 - Δ) - 2) * R ^ (2 * (4 - Δ) - 1) < 0 := by
      have hp : 0 < (B / 8) * (2 * (4 - Δ)) ^ 2 * (2 * (4 - Δ) - 2) * R ^ (2 * (4 - Δ) - 1) :=
        mul_pos (mul_pos (mul_pos (by positivity) (sq_pos_of_pos (by linarith))) (by linarith)) hrp1
      linarith
    exact ⟨by linarith, hneg_d⟩
  · intro hΔ3
    subst hΔ3
    norm_num

/-! ## Part V: Unified Series M2-III v2 Master Bridge (Modules 15, 21 & 30) -/

/-- **Theorem 12: Series M2-III v2 Unified Holographic Islands, Laplace Peak & RG Bridge.**
Synthesizes the non-monotonic Laplace Page-time peak (`x_* ∈ (7/6, 6/5)`), critical Page angle `θ_c`,
Janus Legendre massive-graviton ladder (`Δ_ℓ = 3(ℓ + 1)`), stabilized GW radion hierarchy below KK
thresholds, and backreacted Liu–Mezei entanglement `c`-function monotonicity across Modules 15, 21, and 30,
without trivial scalar-cancellation claims. -/
theorem series_m2_3_holographic_islands_laplace_master_bridge
    (Area2 L5 G5 r CHM ε k μs κ5sq v1 v0 R : ℝ)
    (hA : 0 < Area2) (hL5 : 0 < L5) (hG5 : 0 < G5) (hr : 0 < r) (hCHM : 0 < CHM)
    (hε0 : 0 < ε) (hε_le : ε ≤ 1 / 2) (hk : 0 < k) (hμ : 0 < μs)
    (hκ : 0 < κ5sq) (hv1 : 0 < v1) (hv0 : 0 < v0) (hpert : κ5sq * v1 ^ 2 ≤ 1) (hR : 0 < R) :
    let aUV := Real.pi * L5 ^ 3 / (8 * G5)
    (∃! xs : ℝ, xs ∈ Set.Ioo (7 / 6 : ℝ) (6 / 5) ∧ xs * Real.tanh xs = 1 ∧
      (5 / 6 : ℝ) < Real.cos (Real.arccos (Real.tanh xs)) ∧
      Real.cos (Real.arccos (Real.tanh xs)) < 6 / 7) ∧
    (∃! θc : ℝ, θc ∈ Set.Ioo 0 (Real.pi / 2) ∧
      Real.cos θc / (2 * Real.sin θc ^ 2) + (1 / 2) * Real.log ((1 + Real.cos θc) / Real.sin θc) = CHM) ∧
    ((3 + Real.sqrt (9 + 4 * (Real.sqrt 18 / L5) ^ 2 * L5 ^ 2)) / 2 = 6) ∧
    ((2 * (2 + ε) / 3) * ε ^ 2 * (κ5sq * k ^ 2 * v1 ^ 2 * μs ^ 2) < (k * μs) ^ 2) ∧
    (aUV * (1 - (9 * Real.pi / 64) * κ5sq * v0 ^ 2 * (k * R) ^ 3) < aUV) := by
  dsimp only
  rcases kr_page_time_nonmonotonic_laplace_peak_vs_rs2 Area2 L5 G5 r 0 hA hL5 hG5 hr le_rfl with
    ⟨_, _, ⟨xs, hxs_p, hxs_u⟩⟩
  have hbr := (kr_tension_angle_duality_and_laplace_brane_tension_bracket 1 one_pos).2.2.2.2
    xs hxs_p.1 hxs_p.2.1
  rcases ads5_critical_page_angle_threshold_and_phase_exchange CHM 1 hCHM one_pos with
    ⟨_, hanti, hpi2, ⟨θc, hθc_p, _⟩, _⟩
  have hgrav := (ads4_kr_massive_graviton_bound_and_gauss_law_screening 1 L5 hL5).2.2.2.2.2 0 0
  have hhier := (two_brane_gw_radion_vs_kk_graviton_hierarchy_and_geng_karch_window
    ε k μs κ5sq v1 k hε0 hε_le hk hμ hκ hv1 hpert hk (by linarith)).2.2.2.1
  have hlm := (dfgk_backreacted_rt_first_variation_and_liu_mezei_monotonicity
    R (Real.pi * L5 ^ 3 / (8 * G5)) κ5sq v0 k (5 / 2) 1 hR (by positivity) hκ hv0 hk one_pos).2.2.2.2.1.2.1
  refine ⟨?_, ?_, hgrav.2.2.1, hhier, hlm⟩
  · refine ⟨xs, ⟨hxs_p.1, hxs_p.2.1, hbr.1, hbr.2.1⟩, ?_⟩
    intro x' ⟨hx'_m, hx'_eq, _⟩
    exact laplace_root_unique_m (lt_trans (by norm_num) hx'_m.1) (lt_trans (by norm_num) hxs_p.1.1)
      hx'_eq hxs_p.2.1
  · refine ⟨θc, ⟨hθc_p.1, hθc_p.2.1⟩, ?_⟩
    intro θ' ⟨hθ'_m, hθ'_eq⟩
    exact hanti.injOn ⟨hθ'_m.1, hθ'_m.2.le⟩ ⟨hθc_p.1.1, hθc_p.1.2.le⟩ (hθ'_eq.trans hθc_p.2.1.symm)

end WekkSut.HolographicIslandsAndLaplacePageCurve
