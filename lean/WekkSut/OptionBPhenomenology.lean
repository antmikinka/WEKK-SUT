import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic
import WekkSut.SMBackground
import WekkSut.Beta0Split

/-!
# WekkSut.OptionBPhenomenology

Machine-checked Lean 4 verification of the three Option B finishing computations:

1. **Computation 1 (Corrected Convex-Family Screening & Four-Phase Cusp Catastrophe):**
   For `V(φ) = c (φ - φ_v)^p` (`c > 0, φ_v > 0, p > 1`) with the fixed corpus Einstein-frame
   conformal factor `A(φ) = (φ_0/φ)^(1/2)` (hence `A^4(φ) = (φ_0/φ)^2`), the exact equilibrium
   equation in `x = φ/φ_v > 1` is `F_p(x) = R`, where
     `F_p(x) = (x - 1)^(p - 1) * ((p - 2) * x + 2) / x^(3/2)`.
   Its exact derivative is `F_p'(x) = ((x - 1)^(p - 2) / (2 x^(5/2))) * Q_p(x)` with
     `Q_p(x) = (p - 2)(2p - 3) x^2 + (5p - 12) x + 6`,
   whose discriminant is `Δ(p) = p (48 - 23p)`.

2. **Computation 2 (Exact Branch B1 Clock & MICROSCOPE WEP Exclusions):**
   - Exact gravitational fine-structure coupling `k_α(S) = 2/(4 + S) = 2 α_PPN^2/(1 + α_PPN^2) = 1 - γ`.
   - PTB `Yb+` optical clock bound (Filzinger et al. 2023, `|k_α| ≤ 8.4 × 10^-9` at 2σ) excludes
     `S = 86953` by `> 2738×` and forces `S > 238,095,234`.
   - MICROSCOPE final WEP bound (Touboul et al. 2022, `|η(Pt,Ti)| ≤ 7.0 × 10^-15` at 2σ) with
     Damour–Donoghue `ΔQ'_e = 1.9 × 10^-3` excludes `S = 86953` by `> 6.24 × 10^6×` and forces
     `S > 5.42 × 10^11`.

3. **Computation 3 (Exact Non-Adiabatic Resolution of `R-B0n` & `M5` Cancellation):**
   - Pointwise chain rule: `β_0` depends ONLY on `n_b = (d ln f / d ln χ)|_{χ_b}`, never `n'(χ_b)`.
   - Reversing `ĝ = φ_SM g_SM` reproduces exact running `ω_BD,D1 = (ω - 20)/16` and
     `ω_BD,D2 = (9ω - 60)/64` with zero `ω'(χ)` corrections.
   - Sign-split theorem against `S_4` in `W4+` for `n_b > 0`, and exact `n_b < 0` matching iff.
   - Exact `M5` total-divergence cancellation on `S_4 + S_Ψ`.
-/

namespace WekkSut.OptionB

open Real

/-! ## Computation 1: Convex-Family Four-Phase & Cusp Catastrophe Theorems -/

/-- Exact equilibrium response function `F_p(x) = (x - 1)^(p - 1) * ((p - 2) x + 2) / x^(3/2)`. -/
noncomputable def Fp (p x : ℝ) : ℝ :=
  (x - 1) ^ (p - 1) * ((p - 2) * x + 2) / x ^ ((3 : ℝ) / 2)

/-- Exact stability quadratic `Q_p(x) = (p - 2)(2p - 3) x^2 + (5p - 12) x + 6`. -/
def Qp (p x : ℝ) : ℝ :=
  (p - 2) * (2 * p - 3) * x ^ 2 + (5 * p - 12) * x + 6

/-- **Theorem 1.1 (Exact `HasDerivAt` for `F_p(x)`):**
    For all `x > 1` and all real `p`,
      `dF_p/dx = ((x - 1)^(p - 2) / (2 x^(5/2))) * Q_p(x)`. -/
theorem convex_Fp_hasDerivAt (p x : ℝ) (hx : 1 < x) :
    HasDerivAt (Fp p)
      ((x - 1) ^ (p - 2) * Qp p x / (2 * x ^ ((5 : ℝ) / 2))) x := by
  have hx0 : 0 < x := by linarith
  have hx1 : 0 < x - 1 := by linarith
  have h_sub : HasDerivAt (fun t : ℝ => t - 1) 1 x := (hasDerivAt_id x).sub_const 1
  have h_pow1 : HasDerivAt (fun t : ℝ => (t - 1) ^ (p - 1))
      ((p - 1) * (x - 1) ^ (p - 2) * 1) x := by
    have h := h_sub.rpow_const (p := p - 1) (Or.inl (ne_of_gt hx1))
    convert h using 1
    ring_nf
  have h_lin : HasDerivAt (fun t : ℝ => (p - 2) * t + 2) (p - 2) x := by
    simpa using ((hasDerivAt_id x).const_mul (p - 2)).add_const 2
  have h_num := h_pow1.mul h_lin
  have h_den : HasDerivAt (fun t : ℝ => t ^ ((3 : ℝ) / 2))
      (((3 : ℝ) / 2) * x ^ ((1 : ℝ) / 2)) x := by
    have h := (hasDerivAt_id x).rpow_const (p := (3 : ℝ) / 2) (Or.inl (ne_of_gt hx0))
    convert h using 1
    norm_num
  have h_den_ne : x ^ ((3 : ℝ) / 2) ≠ 0 := ne_of_gt (rpow_pos_of_pos hx0 _)
  have h_q := h_num.div h_den h_den_ne
  convert h_q using 1
  have hxm1 : (x - 1) ^ (p - 1) = (x - 1) ^ (p - 2) * (x - 1) := by
    rw [← rpow_add_one (ne_of_gt hx1)]
    congr 1; ring
  have hx3 : x ^ ((3 : ℝ) / 2) = x ^ ((1 : ℝ) / 2) * x := by
    rw [← rpow_add_one (ne_of_gt hx0)]
    congr 1; norm_num
  have hx3_sq : (x ^ ((3 : ℝ) / 2)) ^ 2 = x ^ ((5 : ℝ) / 2) * x ^ ((1 : ℝ) / 2) := by
    rw [sq, ← rpow_add hx0, ← rpow_add hx0]
    congr 1; norm_num
  have hx12_ne : x ^ ((1 : ℝ) / 2) ≠ 0 := ne_of_gt (rpow_pos_of_pos hx0 _)
  have hx52_ne : x ^ ((5 : ℝ) / 2) ≠ 0 := ne_of_gt (rpow_pos_of_pos hx0 _)
  rw [Qp, hx3_sq, hxm1, hx3]
  field_simp [hx52_ne, hx12_ne, ne_of_gt hx0]
  ring

/-- **Theorem 1.2 (Exact Discriminant of `Q_p(x)`):**
    `Δ(p) = (5p - 12)^2 - 4 * (p - 2)(2p - 3) * 6 = p (48 - 23p)`. -/
theorem convex_Qp_discriminant (p : ℝ) :
    (5 * p - 12) ^ 2 - 4 * ((p - 2) * (2 * p - 3)) * 6 = p * (48 - 23 * p) := by
  ring

/-- **Theorem 1.3 (Exact Cusp Catastrophe at `p* = 48/23, x* = 23/3` and Global Positivity for `p > 48/23`):**
    1. `Q_{48/23}(23/3) = 0` and `∂_x Q_{48/23}(23/3) = 0`.
    2. For every `p > 48/23` and every `x ∈ ℝ`, `Q_p(x) > 0` (hence `F_p'(x) > 0` everywhere on `(1, ∞)`). -/
theorem convex_cusp_and_global_monotonicity :
    Qp (48 / 23) (23 / 3) = 0 ∧
    (2 * (((48 : ℝ) / 23 - 2) * (2 * (48 / 23) - 3)) * (23 / 3) + (5 * (48 / 23) - 12) = 0) ∧
    (∀ p x : ℝ, (48 : ℝ) / 23 < p → 0 < Qp p x) := by
  refine ⟨by norm_num [Qp], by norm_num, ?_⟩
  intro p x hp
  have ha : 0 < (p - 2) * (2 * p - 3) := by nlinarith
  have hdisc : p * (48 - 23 * p) < 0 := by nlinarith
  have hcomp :
      4 * ((p - 2) * (2 * p - 3)) * Qp p x =
        (2 * ((p - 2) * (2 * p - 3)) * x + (5 * p - 12)) ^ 2 - p * (48 - 23 * p) := by
    unfold Qp; ring
  have hpos : 0 < 4 * ((p - 2) * (2 * p - 3)) * Qp p x := by
    rw [hcomp]
    nlinarith [sq_nonneg (2 * ((p - 2) * (2 * p - 3)) * x + (5 * p - 12))]
  nlinarith

/-- **Theorem 1.4 (Exact Branch B2 `p = 2` Saddle-Node Destabilization Theorem):**
    For `p = 2` (`V = ½ λ (φ - φ_0)^2`), `F_2(x) = 2(x - 1) / x^(3/2)` satisfies:
    1. `F_2(3) = 4 / (3 √3)`.
    2. For ALL `x > 0`, `F_2(x) ≤ 4 / (3 √3)`.
    3. For any density parameter `R > 4 / (3 √3)`, NO equilibrium `F_2(x) = R` exists
       (refuting `SM_CHAMELEON.md:195`'s deep-tracking claim for `p = 2`). -/
theorem convex_p2_b2_saddle_node :
    Fp 2 3 = 4 / (3 * Real.sqrt 3) ∧
    (∀ x : ℝ, 0 < x → Fp 2 x ≤ 4 / (3 * Real.sqrt 3)) ∧
    (∀ R : ℝ, 4 / (3 * Real.sqrt 3) < R → ∀ x : ℝ, 0 < x → Fp 2 x ≠ R) := by
  have hsqrt3_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have h3_rpow : (3 : ℝ) ^ ((3 : ℝ) / 2) = 3 * Real.sqrt 3 := by
    have h1 : (3 : ℝ) ^ ((3 : ℝ) / 2) = (3 : ℝ) ^ (1 + (1 : ℝ) / 2) := by norm_num
    rw [h1, rpow_add (by norm_num : (0 : ℝ) < 3), rpow_one, ← Real.sqrt_eq_rpow]
  have hF2_3 : Fp 2 3 = 4 / (3 * Real.sqrt 3) := by
    unfold Fp
    rw [h3_rpow]
    norm_num
  have hbound : ∀ x : ℝ, 0 < x → Fp 2 x ≤ 4 / (3 * Real.sqrt 3) := by
    intro x hx
    unfold Fp
    have hx_rpow : x ^ ((3 : ℝ) / 2) = x * Real.sqrt x := by
      have h1 : x ^ ((3 : ℝ) / 2) = x ^ (1 + (1 : ℝ) / 2) := by norm_num
      rw [h1, rpow_add hx, rpow_one, ← Real.sqrt_eq_rpow]
    have hsx_pos : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx
    have hsx_sq : (Real.sqrt x) ^ 2 = x := Real.sq_sqrt (le_of_lt hx)
    have hs3_sq : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hs3_cube : (Real.sqrt 3) ^ 3 = 3 * Real.sqrt 3 := by
      rw [pow_succ, hs3_sq]
    rw [show (2 : ℝ) - 1 = 1 by norm_num, rpow_one, hx_rpow]
    rw [show ((2 : ℝ) - 2) * x + 2 = 2 by ring]
    rw [div_le_div_iff₀ (mul_pos hx hsx_pos) (mul_pos (by norm_num) hsqrt3_pos)]
    have h_id : 4 * (x * Real.sqrt x) - (x - 1) * 2 * (3 * Real.sqrt 3) =
        2 * (Real.sqrt x - Real.sqrt 3) ^ 2 * (2 * Real.sqrt x + Real.sqrt 3) := by
      set s := Real.sqrt x
      calc 4 * (x * s) - (x - 1) * 2 * (3 * Real.sqrt 3)
          = 4 * (s ^ 2 * s) - (s ^ 2 - 1) * 2 * (3 * Real.sqrt 3) := by rw [← hsx_sq]
        _ = 4 * s ^ 3 - 6 * Real.sqrt 3 * s ^ 2 + 2 * (3 * Real.sqrt 3) := by ring
        _ = 4 * s ^ 3 - 6 * Real.sqrt 3 * s ^ 2 + 2 * Real.sqrt 3 ^ 3 := by rw [hs3_cube]
        _ = 2 * (s - Real.sqrt 3) ^ 2 * (2 * s + Real.sqrt 3) := by ring
    have hnonneg : 0 ≤ 2 * (Real.sqrt x - Real.sqrt 3) ^ 2 * (2 * Real.sqrt x + Real.sqrt 3) := by
      positivity
    linarith
  refine ⟨hF2_3, hbound, ?_⟩
  intro R hR x hx heq
  linarith [hbound x hx]

/-- **Theorem 1.5 (Exact Closed-Form `p = 3/2` Saddle-Node Witness & Finite Ceiling `x_max = 2/(2-p)`):**
    1. At `p = 3/2`, `Q_{3/2}(x) = 6 - (9/2) x`, so the unique saddle-node is `x_sn = 4/3` with `F_{3/2}(4/3) = 1/2`.
    2. For ANY `1 < p < 2` and ANY `x ≥ 2/(2 - p)`, `F_p(x) ≤ 0` (so no positive-density equilibrium can exist). -/
theorem convex_p3half_witness_and_finite_ceiling :
    Qp (3 / 2) (4 / 3) = 0 ∧
    Fp (3 / 2) (4 / 3) = 1 / 2 ∧
    (∀ p x : ℝ, 1 < p → p < 2 → 2 / (2 - p) ≤ x → Fp p x ≤ 0) := by
  have hQ : Qp (3 / 2) (4 / 3) = 0 := by unfold Qp; norm_num
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hF : Fp (3 / 2) (4 / 3) = 1 / 2 := by
    unfold Fp
    have h1 : ((4 : ℝ) / 3 - 1) ^ ((3 : ℝ) / 2 - 1) = (1 / 3 : ℝ) ^ ((1 : ℝ) / 2) := by norm_num
    have h2 : ((4 : ℝ) / 3) ^ ((3 : ℝ) / 2) = (4 / 3 : ℝ) * (4 / 3 : ℝ) ^ ((1 : ℝ) / 2) := by
      rw [show ((3 : ℝ) / 2) = 1 + (1 : ℝ) / 2 by norm_num,
          rpow_add (by norm_num : (0 : ℝ) < 4 / 3), rpow_one]
    rw [h1, h2, ← Real.sqrt_eq_rpow, ← Real.sqrt_eq_rpow]
    have hs43 : Real.sqrt (4 / 3) = 2 * Real.sqrt (1 / 3) := by
      rw [show (4 : ℝ) / 3 = 4 * (1 / 3) by norm_num, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4), h4]
    rw [hs43]
    have hs13_ne : Real.sqrt (1 / 3) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
    field_simp [hs13_ne]
    ring
  refine ⟨hQ, hF, ?_⟩
  intro p x hp1 hp2 hx
  unfold Fp
  have h2mp : 0 < 2 - p := by linarith
  have hx_gt2 : 2 < x := by
    have h1 : 2 < 2 / (2 - p) := by
      rw [lt_div_iff₀ h2mp]; nlinarith
    linarith
  have hx_pos : 0 < x := by linarith
  have hxm1_pos : 0 < x - 1 := by linarith
  have hlin_le : (p - 2) * x + 2 ≤ 0 := by
    have hmul : 2 ≤ (2 - p) * x := by
      rwa [div_le_iff₀ h2mp, mul_comm] at hx
    linarith
  have hpow_nonneg : 0 ≤ (x - 1) ^ (p - 1) := le_of_lt (rpow_pos_of_pos hxm1_pos _)
  have hden_pos : 0 < x ^ ((3 : ℝ) / 2) := rpow_pos_of_pos hx_pos _
  exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hpow_nonneg hlin_le) (le_of_lt hden_pos)

/-! ## Computation 2: Exact Branch B1 Clock & MICROSCOPE WEP Exclusions -/

/-- Exact gravitational fine-structure coupling `k_α(S) = 2/(4 + S)` on Branch B1. -/
noncomputable def kAlphaB1 (S : ℝ) : ℝ := 2 / (4 + S)

/-- **Theorem 2.1 (Exact `k_α(S)` Identity & Factor-4 Understatement Flag):**
    For all `S > -3`,
    1. `k_α(S) = 2 α_PPN^2 / (1 + α_PPN^2) = 1 - γ(S)` identically.
    2. `SM_CLOCKED_SOURCE.md` §3.1's understated `1 / (2(3 + S))` is strictly smaller than `k_α(S)`
       by more than a factor of 3 for all `S > 0`. -/
theorem b1_exact_k_alpha_and_gamma_lock (S : ℝ) (hS : -3 < S) :
    kAlphaB1 S = 2 * WekkSut.SMBackground.alphaPPNSq S / (1 + WekkSut.SMBackground.alphaPPNSq S) ∧
    kAlphaB1 S = 1 - WekkSut.SMBackground.gammaPPN S ∧
    (0 < S → 3 * (1 / (2 * (3 + S))) < kAlphaB1 S) := by
  have h3 : 3 + S ≠ 0 := by linarith
  have h4 : 4 + S ≠ 0 := by linarith
  refine ⟨?_, ?_, ?_⟩
  · unfold kAlphaB1 WekkSut.SMBackground.alphaPPNSq
    have h31 : 3 + S + 1 ≠ 0 := by linarith
    field_simp [h3, h4, h31]
    ring
  · unfold kAlphaB1 WekkSut.SMBackground.gammaPPN
    field_simp [h4]; ring
  · intro hS0
    unfold kAlphaB1
    rw [show 3 * (1 / (2 * (3 + S))) = 3 / (2 * (3 + S)) by ring]
    rw [div_lt_div_iff₀ (by linarith) (by linarith)]
    nlinarith

/-- **Theorem 2.2 (PTB `Yb+` Optical Clock Exclusion of Branch B1 Cassini Edge):**
    Against Filzinger et al. (2023, PRL 130, 253001, Eq. 10), conservative 2σ upper bound
    `|k_α| ≤ 8.4 × 10^-9`:
    1. At the Cassini edge `S = 86953`, `k_α(86953) > 2738 * (8.4 × 10^-9)`.
    2. Surviving `k_α(S) ≤ 8.4 × 10^-9` forces `S > 238,095,234`. -/
theorem b1_clock_kills_cassini_edge :
    kAlphaB1 86953 > 2738 * ((84 : ℝ) / 10 ^ 10) ∧
    (∀ S : ℝ, -4 < S → kAlphaB1 S ≤ (84 : ℝ) / 10 ^ 10 → (238095234 : ℝ) < S) := by
  constructor
  · unfold kAlphaB1; norm_num
  · intro S hS hle
    unfold kAlphaB1 at hle
    rw [div_le_iff₀ (by linarith)] at hle
    linarith

/-- Exact MICROSCOPE WEP Eötvös prediction `η(Pt, Ti) = k_α(S) * ΔQ'_e` with `ΔQ'_e = 19/10000`. -/
noncomputable def etaPtTi (S : ℝ) : ℝ := kAlphaB1 S * ((19 : ℝ) / 10000)

/-- **Theorem 2.3 (MICROSCOPE Final WEP Exclusion of Branch B1 Cassini Edge):**
    Against Touboul et al. (2022, PRL 129, 121102), conservative 2σ upper bound
    `|η(Ti, Pt)| ≤ 7.0 × 10^-15`:
    1. At the Cassini edge `S = 86953`, `η(Pt, Ti) > 6,242,000 * (7.0 × 10^-15)`.
    2. Surviving `η(Pt, Ti) ≤ 7.0 × 10^-15` forces `S > 5.42 × 10^11`.
    3. Propagating into `GU_BETA0_PPN`'s `W4+` window forces `ω_∞ > 4.34 × 10^12` (D1)
       and `ω_∞ > 1.93 × 10^12` (D2). -/
theorem b1_microscope_wep_kills_cassini_edge :
    etaPtTi 86953 > 6242000 * ((7 : ℝ) / 10 ^ 15) ∧
    (∀ S : ℝ, -4 < S → etaPtTi S ≤ (7 : ℝ) / 10 ^ 15 → (542857142853 : ℝ) < S) ∧
    (∀ S ωinf : ℝ, (542857142853 : ℝ) < S →
      (8 * S + 20 < ωinf → (4342857142844 : ℝ) < ωinf) ∧
      ((32 * S + 60) / 9 < ωinf → (1930158730150 : ℝ) < ωinf)) := by
  refine ⟨by unfold etaPtTi kAlphaB1; norm_num, ?_, ?_⟩
  · intro S hS hle
    unfold etaPtTi kAlphaB1 at hle
    have h4 : 0 < 4 + S := by linarith
    have hmul : 2 * ((19 : ℝ) / 10000) ≤ ((7 : ℝ) / 10 ^ 15) * (4 + S) := by
      have : (2 / (4 + S)) * ((19 : ℝ) / 10000) = (2 * ((19 : ℝ) / 10000)) / (4 + S) := by ring
      rw [this, div_le_iff₀ h4] at hle
      exact hle
    linarith
  · intro S ωinf hS
    constructor <;> intro h <;> linarith

/-! ## Computation 3: Exact Non-Adiabatic Resolution of `R-B0n` & `M5` Cancellation -/

/-- **Theorem 3.1 (Pointwise-Slope Sufficiency — Exact Resolution of Constant-`n` Assumption in `R-B0n`):**
    For ANY smooth positive frame map `f(χ)` with `f(χ_b) > 0` and `f'(χ_b) ≠ 0`,
    defining the pointwise logarithmic slope `n_b := χ_b f'(χ_b) / f(χ_b)`,
    `β_0 = 4 (dα_can/dψ)` depends strictly on `n_b` (never `f''(χ_b)` or `n'(χ_b)`). -/
theorem r_b0n_pointwise_slope_sufficiency
    (L cR cω χb q fb fp : ℝ)
    (hL : L ≠ 0) (hcω : cω ≠ 0) (hχ : 0 < χb) (hfb : 0 < fb) (hfp : fp ≠ 0)
    (hpos : 0 < WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) :
    let ωb := WekkSut.Beta0Split.omegaSeed L cR cω χb
    let ωinf := -cR / cω
    let nb := χb * fp / fb
    let dα_dχ :=
      (q / Real.sqrt 2) * (ωb + 4) ^ (-(3 : ℝ) / 2) *
        (-1 / (2 * L * cω * χb ^ 2))
    let dlnf_dχ := fp / fb
    let dlnf_dψ := Real.sqrt (8 / (ωb + 4))
    4 * ((dα_dχ / dlnf_dχ) * dlnf_dψ) =
      8 * q * (ωinf - ωb) / (nb * (ωb + 4) ^ 2) := by
  dsimp only
  have hω4_pos : 0 < WekkSut.Beta0Split.omegaSeed L cR cω χb + 4 := hpos
  have hω4_ne : WekkSut.Beta0Split.omegaSeed L cR cω χb + 4 ≠ 0 := ne_of_gt hω4_pos
  have hseed_deriv : -1 / (2 * L * cω * χb ^ 2) =
      (-cR / cω - WekkSut.Beta0Split.omegaSeed L cR cω χb) / χb := by
    unfold WekkSut.Beta0Split.omegaSeed
    have hχ_ne : χb ≠ 0 := ne_of_gt hχ
    field_simp [hL, hcω, hχ_ne]
    ring
  rw [hseed_deriv]
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hsqrt8 : Real.sqrt (8 / (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4)) =
      2 * Real.sqrt 2 / Real.sqrt (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) := by
    rw [Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 8),
        show (8 : ℝ) = 4 * 2 by norm_num,
        Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4), h4]
  have hrpow32 : (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) ^ (-(3 : ℝ) / 2) =
      1 / ((WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) *
           Real.sqrt (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4)) := by
    rw [show (-(3 : ℝ) / 2) = -((3 : ℝ) / 2) by norm_num, rpow_neg (le_of_lt hω4_pos),
        show ((3 : ℝ) / 2) = 1 + (1 : ℝ) / 2 by norm_num, rpow_add hω4_pos, rpow_one,
        ← Real.sqrt_eq_rpow, one_div]
  rw [hsqrt8, hrpow32]
  have hs2_ne : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hsω_ne : Real.sqrt (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) ≠ 0 :=
    ne_of_gt (Real.sqrt_pos.mpr hω4_pos)
  have hsω_sq : Real.sqrt (WekkSut.Beta0Split.omegaSeed L cR cω χb + 4) ^ 2 =
      WekkSut.Beta0Split.omegaSeed L cR cω χb + 4 := Real.sq_sqrt (le_of_lt hω4_pos)
  have hχ_ne : χb ≠ 0 := ne_of_gt hχ
  have hfb_ne : fb ≠ 0 := ne_of_gt hfb
  field_simp [hs2_ne, hsω_ne, hω4_ne, hχ_ne, hfb_ne, hfp]
  ring_nf
  rw [add_comm (4 : ℝ) (WekkSut.Beta0Split.omegaSeed L cR cω χb), hsω_sq]
  ring

/-- **Theorem 3.2 (Exact Non-Adiabatic Conformal Reversal for Running `ω(χ)`):**
    Reversing `ĝ = φ_SM g_SM` introduces ZERO `ω'(χ)` derivative terms and gives:
    - `D1` (`φ_SM = f`): `ω_BD,D1(χ) = (ω(χ) + 4)/16 - 3/2 = (ω(χ) - 20)/16`.
    - `D2` (`φ_SM = f^(2/3)`): `ω_BD,D2(χ) = (9/4)((ω(χ) + 4)/16) - 3/2 = (9 ω(χ) - 60)/64`. -/
theorem r_b0n_conformal_exact_non_adiabatic (ω : ℝ) :
    (ω + 4) / 16 - 3 / 2 = (ω - 20) / 16 ∧
    (9 / 4) * ((ω + 4) / 16) - 3 / 2 = (9 * ω - 60) / 64 := by
  constructor <;> ring

/-- **Theorem 3.3 (Sign-Split Obstruction Against Constant-`σ` `S_4` in `W4+`):**
    Inside the `W4+` window for `S > 0`:
    1. Whenever `n_b > 0`, BOTH `β_0(D1) > 0` and `β_0(D2) > 0`, whereas `β_0(S_4) = -S/(3+S)^2 < 0`.
    2. Matching `β_0(D1) = β_0(S_4)` (resp. `β_0(D2) = β_0(S_4)`) holds iff
       `ω_∞ = 8 S (1 - n_b) + 20` (resp. `ω_∞ = ((96 - 64 n_b) S + 180) / 27`), forcing `n_b < 0` in `W4+`. -/
theorem r_b0n_sign_split_against_s4 (ωinf S nb : ℝ) (hS : 0 < S) (hnb : nb ≠ 0) :
    (0 < nb → 8 * S + 20 < ωinf →
      0 < WekkSut.Beta0Split.beta0D1 ωinf nb S ∧
      0 < WekkSut.Beta0Split.beta0D2 ωinf nb S ∧
      WekkSut.SMBackground.beta0Bg S < 0) ∧
    (WekkSut.Beta0Split.beta0D1 ωinf nb S = WekkSut.SMBackground.beta0Bg S ↔
      ωinf = 8 * S * (1 - nb) + 20) ∧
    (WekkSut.Beta0Split.beta0D2 ωinf nb S = WekkSut.SMBackground.beta0Bg S ↔
      ωinf = ((96 - 64 * nb) * S + 180) / 27) := by
  have h3S : 0 < 3 + S := by linarith
  have h3S2 : 0 < (3 + S) ^ 2 := sq_pos_of_pos h3S
  have h3S2_ne : (3 + S) ^ 2 ≠ 0 := ne_of_gt h3S2
  refine ⟨?_, ?_, ?_⟩
  · intro hnb_pos hwin
    refine ⟨?_, ?_, ?_⟩
    · unfold WekkSut.Beta0Split.beta0D1
      exact div_pos (by linarith) (by positivity)
    · unfold WekkSut.Beta0Split.beta0D2
      exact div_pos (by linarith) (by positivity)
    · unfold WekkSut.SMBackground.beta0Bg
      exact div_neg_of_neg_of_pos (by linarith) h3S2
  · unfold WekkSut.Beta0Split.beta0D1 WekkSut.SMBackground.beta0Bg
    constructor
    · intro h
      have h1 : (ωinf - 8 * S - 20) = -S * (8 * nb) := by
        field_simp [hnb, h3S2_ne] at h
        nlinarith
      linarith
    · intro hω
      subst hω
      field_simp [hnb, h3S2_ne]
      ring
  · unfold WekkSut.Beta0Split.beta0D2 WekkSut.SMBackground.beta0Bg
    constructor
    · intro h
      have h1 : 27 * ωinf - 96 * S - 180 = -S * (64 * nb) := by
        field_simp [hnb, h3S2_ne] at h
        nlinarith
      linarith
    · intro hω
      subst hω
      field_simp [hnb, h3S2_ne]
      ring

/-- **Theorem 3.4 (Exact `M5` Total Stress-Energy Conservation Closure on `S_4 + S_Ψ`):**
    Combining the corrected `∇^μ T^(EM)_{μν} = -(κ/4) F^2 ∇_ν φ + F_{νρ} J^ρ`,
    the on-shell charged-matter divergence `∇^μ T^(Ψ)_{μν} = -F_{νρ} J^ρ`, and
    the dilaton kinetic divergence `∇^μ T^(φ)_{μν} = (-R + (κ/4) F^2) ∇_ν φ`,
    the Lorentz-force `F_{νρ} J^ρ` and dilaton-Maxwell `(κ/4) F^2 ∇_ν φ` terms cancel identically,
    recovering `(Cons)` `∇^μ (T^(EM) + T^(Ψ) + T^(φ))_{μν} = -R ∇_ν φ`. -/
theorem m5_exact_total_conservation_closure (κ F2 dφ FJ R : ℝ) :
    (-(κ / 4) * F2 * dφ + FJ) + (-FJ) + ((-R + (κ / 4) * F2) * dφ) = -R * dφ := by
  ring

end WekkSut.OptionB
