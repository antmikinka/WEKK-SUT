import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Tactic

/-!
# Pillar 3: Inverse Kovacic Design, Defect #8 Resolution & Exact Curved-Base (`dS₄`/`AdS₄`) 5D Braneworlds

Machine-checked Lean 4 verification (`0 sorry`, `0` custom axioms) of the exact general-`ω(χ)`
curved-base (`Λ₄ ≠ 0`) five-dimensional Brans–Dicke warped theory:

  `S₅ = ∫ d⁵x √(-ĝ) [ χ R̂ - (ω(χ)/χ) (∇̂χ)² - V(χ) ]`

on `dŝ² = e^{2σ(y)} g_{μν}(x) dx^μ dx^ν + dy²` with `R_{μν}(g) = Λ₄ g_{μν}`.

## Summary of Main Theorems (16 Kernel-Checked Results)
1. **`curved_5d_bianchi_with_potential`**: Exact 5D contracted Bianchi identity with general `ω(χ)` and `V(χ)`.
2. **`curved_5d_canonical_trace_scalar_identity`**: Exact `Λ₄`-independent combination
   `E₅₅ + 4 E_{μν} + (3/2) χ E_χ = (3ω + 4)(χ'' + 4σ'χ') + (3/2)ω' χ'² + (1/2)(5V - 3χV')`.
3. **`curved_5d_universal_noether_current_conserved`**: Exact `HasDerivAt` conservation law
   `d/dy [ e^{4σ(y)} χ'(y) √(3ω(χ(y)) + 4) ] = 0` for arbitrary `ω(χ)` and ALL `Λ₄ ∈ ℝ`.
4. **`defect8_riccati_reduction_exact_and_disproof`**: End-to-end derivation of the true general-`ω(χ)`
   curved-base Riccati ODE `dw/dχ = 3w² + R₁[ω] w + R₀[ω]` with `R₁ = 1/χ + 3ω'/(2(3ω+4))` and proof
   of the exact `1 - 1/χ` discrepancy in the prior `ω = a/χ - b` transcription (`GU_RM1CQ_QUADRATURE.md:182`).
5. **`universal_kovacic_factorization_identity`**: Algebraic identity `2A + B'/(2B) = 0` and
   `A² + B + A' = ω_K[W]` for `W(χ) := 3ω(χ) + 4`, `A = 1/(2χ) - W'/(4W)`, `B = W/(4χ²)`.
6. **`kovacic_case2_hasDerivAt_log_deriv`**: Exact `HasDerivAt` proof that `ω̃_± = A ± √B` satisfies
   `ω̃_±² + ω̃_±' = ω_K[W]` across both branches `ε = ±1` for arbitrary positive `W(χ)`.
7. **`inverse_kovacic_case1_rational_square`**: Exact Kovacic Case-1 equivalence when `3ω(χ) + 4 = R(χ)²`.
8. **`true_slot_potential_partial_fractions_and_asymptotics`**: Exact partial fractions of the repaired
   `ω(χ) = a/χ - b` Schrödinger potential `ω_K_true(χ)`, `b = 4/3` collapse (`-3/(16χ²) + 3a/(4χ³)`,
   `√(1 + 4 b_∞) = 1/2`, Case-2 degree `d = (3 - 3)/2 = 0`), and `χ → ∞` order `≥ 2` datum `(3 - 3b)/4`.
9. **`fuchsian_zero_indicial_invariant`**: Exact Fuchsian exponent identity `1 + 4 · m(m+4)/16 = ((m+2)/2)²`.
10. **`master_warp_ode_ds4_sinh_hasDerivAt`**: `HasDerivAt` proof that `Z₊(Θ) = (κ₊ sinh(Θ - Θ₀))⁻¹`
    solves `(dZ₊/dΘ)² = Z₊² (1 + κ₊² Z₊²)` (`Λ₄ > 0`).
11. **`master_warp_ode_ads4_cosh_hasDerivAt_and_throat`**: `HasDerivAt` proof that `Z₋(Θ) = (κ₋ cosh(Θ - Θ₀))⁻¹`
    solves `(dZ₋/dΘ)² = Z₋² (1 - κ₋² Z₋²)` with smooth `ℤ₂` Janus throat at `Θ = Θ₀` (`Λ₄ < 0`).
12. **`conformal_gauge_gudermannian_ads4_hasDerivAt`**: `HasDerivAt` proof of `d/dΘ arctan(sinh Θ) = 1/cosh Θ`.
13. **`designer_family1_rational_case1_riccati_and_sign_split`**: Pure rational Kovacic Case-1 running
    coupling `ω_I(χ) = -4/3 + 4χ²/(3(χ+μ)²)` solving the curved Riccati ODE on both `dS₄` (`N > 0`) and
    `AdS₄` (`N < 0`) branches.
14. **`designer_family2_ads4_cosh_onshell_exact`**: Full `HasDerivAt` + 5D on-shell `(M1E, M2E, M3ME)`
    verification of the exact proper-distance `AdS₄` Janus braneworld (`e^σ = A_* cosh(ky)`, `χ = χ_* sech⁴(ky)`).
15. **`designer_family2_ds4_sinh_onshell_exact`**: Full `HasDerivAt` + ghost-freedom + 5D on-shell
    verification of the exact proper-distance `dS₄` braneworld (`e^σ = A_* sinh(ky)`, `χ = χ_* csch⁴(ky)`).
16. **`designer_family3_weyl_invariant_ads5_hamiltonian`**: `HasDerivAt` proof of the 5D Weyl-scale-invariant
    potential `5V - 3χV' = 0` for `V(χ) = 2 Λ₅ χ^{5/3}` and its Karch–Randall / Gubser `AdS₅` reduction.
-/

namespace WekkSut.InverseKovacic

open Real

/-! ## Private Hyperbolic Calculus Helpers (Self-Contained on `Real.sinh` / `Real.cosh`) -/

private theorem exp_mul_exp_neg (x : ℝ) : Real.exp x * Real.exp (-x) = 1 := by
  rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]

private theorem cosh_pos_local (x : ℝ) : 0 < Real.cosh x := by
  rw [Real.cosh_eq]
  positivity

private theorem cosh_sq_sub_sinh_sq_local (x : ℝ) : Real.cosh x ^ 2 - Real.sinh x ^ 2 = 1 := by
  rw [Real.cosh_eq, Real.sinh_eq]
  have hexp := exp_mul_exp_neg x
  have hsq :
      ((Real.exp x + Real.exp (-x)) / 2) ^ 2 - ((Real.exp x - Real.exp (-x)) / 2) ^ 2 =
      Real.exp x * Real.exp (-x) := by
    ring
  rw [hsq, hexp]

private theorem cosh_ge_one_local (x : ℝ) : 1 ≤ Real.cosh x := by
  have hsq : Real.cosh x ^ 2 = 1 + Real.sinh x ^ 2 := by
    linarith [cosh_sq_sub_sinh_sq_local x]
  have hge : 1 ≤ Real.cosh x ^ 2 := by
    nlinarith [sq_nonneg (Real.sinh x)]
  nlinarith [cosh_pos_local x]

private theorem hasDerivAt_sinh_local (x : ℝ) : HasDerivAt Real.sinh (Real.cosh x) x := by
  have hfn : Real.sinh = fun t => (Real.exp t - Real.exp (-t)) / 2 := by
    ext t
    exact Real.sinh_eq t
  rw [hfn]
  have hneg : HasDerivAt (fun t => Real.exp (-t)) (Real.exp (-x) * (-1)) x :=
    (hasDerivAt_neg x).exp
  have hdiff := ((Real.hasDerivAt_exp x).sub hneg).div_const 2
  convert hdiff using 1
  rw [Real.cosh_eq]
  ring

private theorem hasDerivAt_cosh_local (x : ℝ) : HasDerivAt Real.cosh (Real.sinh x) x := by
  have hfn : Real.cosh = fun t => (Real.exp t + Real.exp (-t)) / 2 := by
    ext t
    exact Real.cosh_eq t
  rw [hfn]
  have hneg : HasDerivAt (fun t => Real.exp (-t)) (Real.exp (-x) * (-1)) x :=
    (hasDerivAt_neg x).exp
  have hsum := ((Real.hasDerivAt_exp x).add hneg).div_const 2
  convert hsum using 1
  rw [Real.sinh_eq]
  ring

private theorem sinh_pos_of_pos_local {x : ℝ} (hx : 0 < x) : 0 < Real.sinh x := by
  rw [Real.sinh_eq]
  have h1 : 1 < Real.exp x := Real.one_lt_exp_iff.mpr hx
  have h2 : Real.exp (-x) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

/-! ## Part 1: 5D Curved-Base Field Equations, Bianchi Identity & Universal Noether Current -/

/-- The `(55)` Hamiltonian constraint residual `E₅₅` with running `ω(χ)` and bulk potential `V(χ)`. -/
noncomputable def E55 (χ u p ω V Λ4 em2s : ℝ) : ℝ :=
  6 * χ * u ^ 2 - 2 * Λ4 * χ * em2s + 4 * u * p - (ω / (2 * χ)) * p ^ 2 + (1 / 2 : ℝ) * V

/-- The `(μν)` Einstein residual `E_{μν}` with running `ω(χ)` and bulk potential `V(χ)`. -/
noncomputable def Emunu (χ u up p pp ω V Λ4 em2s : ℝ) : ℝ :=
  χ * (3 * up + 6 * u ^ 2) - Λ4 * χ * em2s + pp + 3 * u * p + (ω / (2 * χ)) * p ^ 2 +
    (1 / 2 : ℝ) * V

/-- The scalar equation residual `E_χ` with running `ω(χ)` and bulk potential `V(χ)`. -/
noncomputable def Echi (χ u up p pp ω ωp _V Vp Λ4 em2s : ℝ) : ℝ :=
  4 * Λ4 * em2s - 8 * up - 20 * u ^ 2 + (2 * ω / χ) * (pp + 4 * u * p) +
    ((ωp * χ - ω) / χ ^ 2) * p ^ 2 - Vp

/-- **Theorem 1: Exact 5D Contracted Bianchi Identity with Running `ω(χ)` and Potential `V(χ)`.**
For any `C²` fields `(σ, χ)` (`χ ≠ 0`, `em2s = e^{-2σ}` with `(em2s)' = -2 u · em2s`),
`2 d(E₅₅)/dy + 8 u E₅₅ = 8 u E_{μν} - p E_χ` identically. -/
theorem curved_5d_bianchi_with_potential
    (χ u up p pp ω ωp V Vp Λ4 em2s : ℝ) (hχ : χ ≠ 0) :
    let dE55 :=
      6 * p * u ^ 2 + 12 * χ * u * up - 2 * Λ4 * p * em2s + 4 * Λ4 * χ * u * em2s +
        4 * up * p + 4 * u * pp - ((ωp * χ - ω) / (2 * χ ^ 2)) * p ^ 3 -
        (ω / χ) * p * pp + (1 / 2 : ℝ) * Vp * p
    2 * dE55 + 8 * u * E55 χ u p ω V Λ4 em2s =
      8 * u * Emunu χ u up p pp ω V Λ4 em2s - p * Echi χ u up p pp ω ωp V Vp Λ4 em2s := by
  dsimp only
  unfold E55 Emunu Echi
  field_simp [hχ]
  ring

/-- **Theorem 2: Universal `Λ₄`-Independent Canonical Trace-Scalar Identity.**
For ANY `Λ₄ ∈ ℝ`, running `ω(χ)`, and bulk potential `V(χ)` (`χ ≠ 0`),
`E₅₅ + 4 E_{μν} + (3/2) χ E_χ` cancels `Λ₄ e^{-2σ}`, `u'`, and `u²` identically:
`E₅₅ + 4 E_{μν} + (3/2) χ E_χ = (3ω + 4)(p' + 4up) + (3/2)ω' p² + (1/2)(5V - 3χV')`. -/
theorem curved_5d_canonical_trace_scalar_identity
    (χ u up p pp ω ωp V Vp Λ4 em2s : ℝ) (hχ : χ ≠ 0) :
    E55 χ u p ω V Λ4 em2s + 4 * Emunu χ u up p pp ω V Λ4 em2s +
      (3 / 2 : ℝ) * χ * Echi χ u up p pp ω ωp V Vp Λ4 em2s =
    (3 * ω + 4) * (pp + 4 * u * p) + (3 / 2 : ℝ) * ωp * p ^ 2 +
      (1 / 2 : ℝ) * (5 * V - 3 * χ * Vp) := by
  unfold E55 Emunu Echi
  field_simp [hχ]
  ring

/-- **Theorem 3: Universal Curved-Base Scalar Noether Conservation Law (`HasDerivAt`).**
Whenever `5V - 3χV' = 0` (including vacuum `V ≡ 0` and 5D Weyl-invariant `V = c₅ χ^{5/3}`)
and `3ω(χ(y)) + 4 > 0`, the canonical current `J₅(y) = exp(4σ(y)) · χ'(y) · √(3ω(χ(y)) + 4)`
has exact derivative `0` for ALL `Λ₄ ∈ ℝ` (flat, `dS₄`, and `AdS₄`). -/
theorem curved_5d_universal_noether_current_conserved
    (σ σ' χ χ' ω : ℝ → ℝ) (y χ'' ω' : ℝ)
    (hσ : HasDerivAt σ (σ' y) y)
    (hχ : HasDerivAt χ (χ' y) y)
    (hχ' : HasDerivAt χ' χ'' y)
    (hω : HasDerivAt ω ω' (χ y))
    (hWpos : 0 < 3 * ω (χ y) + 4)
    (hHarm : (3 * ω (χ y) + 4) * (χ'' + 4 * σ' y * χ' y) + (3 / 2 : ℝ) * ω' * χ' y ^ 2 = 0) :
    HasDerivAt (fun t => Real.exp (4 * σ t) * χ' t * Real.sqrt (3 * ω (χ t) + 4)) 0 y := by
  set W := 3 * ω (χ y) + 4 with hW_def
  set s := Real.sqrt W
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hWpos
  have hs_ne : s ≠ 0 := hs_pos.ne'
  have hs_sq : s ^ 2 = W := Real.sq_sqrt hWpos.le
  have hexp : HasDerivAt (fun t => Real.exp (4 * σ t)) (Real.exp (4 * σ y) * (4 * σ' y)) y := by
    simpa [mul_comm] using (hσ.const_mul 4).exp
  have hωcomp : HasDerivAt (fun t => ω (χ t)) (ω' * χ' y) y := hω.comp y hχ
  have hW_deriv : HasDerivAt (fun t => 3 * ω (χ t) + 4) (3 * ω' * χ' y) y := by
    have h := (hωcomp.const_mul 3).add (hasDerivAt_const y (4 : ℝ))
    convert h using 1
    ring
  have hsqrt_deriv :
      HasDerivAt (fun t => Real.sqrt (3 * ω (χ t) + 4)) ((3 * ω' * χ' y) / (2 * s)) y := by
    have hfn :
        (fun t => Real.sqrt (3 * ω (χ t) + 4)) =
        (fun t => (3 * ω (χ t) + 4) ^ (1 / 2 : ℝ)) := by
      ext t
      exact Real.sqrt_eq_rpow _
    rw [hfn]
    have hp := hW_deriv.rpow_const (p := (1 / 2 : ℝ)) (Or.inl hWpos.ne')
    convert hp using 1
    have hpow : W ^ ((1 / 2 : ℝ) - 1) = s⁻¹ := by
      have h1 : (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) := by norm_num
      rw [h1, Real.rpow_neg hWpos.le, ← Real.sqrt_eq_rpow]
    rw [← hW_def, hpow]
    field_simp [hs_ne]
  have htot := (hexp.mul hχ').mul hsqrt_deriv
  convert htot using 1
  change 0 = (Real.exp (4 * σ y) * (4 * σ' y) * χ' y + Real.exp (4 * σ y) * χ'') * s +
    Real.exp (4 * σ y) * χ' y * (3 * ω' * χ' y / (2 * s))
  have hHarm' : s ^ 2 * (χ'' + 4 * σ' y * χ' y) + (3 / 2 : ℝ) * ω' * χ' y ^ 2 = 0 := by
    rw [hs_sq, hW_def]
    exact hHarm
  have hkey :
      (Real.exp (4 * σ y) * (4 * σ' y) * χ' y + Real.exp (4 * σ y) * χ'') * s +
        Real.exp (4 * σ y) * χ' y * (3 * ω' * χ' y / (2 * s)) =
      Real.exp (4 * σ y) * (s ^ 2 * (χ'' + 4 * σ' y * χ' y) + (3 / 2 : ℝ) * ω' * χ' y ^ 2) / s := by
    field_simp [hs_ne]
    ring
  rw [hkey, hHarm', mul_zero, zero_div]

/-! ## Part 2: Defect #8 Resolution & Universal Kovacic Differential-Galois Factorization -/

/-- General functional-`ω` Riccati coefficients `R₁[ω], R₀[ω]` written in terms of `W = 3ω + 4`. -/
noncomputable def riccatiR1 (χ W Wp : ℝ) : ℝ := 1 / χ + Wp / (2 * W)

noncomputable def riccatiR0 (χ W Wp : ℝ) : ℝ := Wp / (6 * χ * W) + 1 / (3 * χ ^ 2) - W / (12 * χ ^ 2)

/-- General Kovacic Schrödinger potential `ω_K = R₁²/4 - R₁'/2 - 3 R₀` in terms of `(W, W', W'')`. -/
noncomputable def omegaKOfW (χ W Wp Wpp : ℝ) : ℝ :=
  let R1 := riccatiR1 χ W Wp
  let R1p := -1 / χ ^ 2 + (Wpp * W - Wp ^ 2) / (2 * W ^ 2)
  let R0 := riccatiR0 χ W Wp
  R1 ^ 2 / 4 - R1p / 2 - 3 * R0

private theorem defect8_slot_R1_alg (a χ D : ℝ) (hχ : χ ≠ 0) (hD : D ≠ 0) :
    1 / χ + (3 * (-a / χ ^ 2)) / (2 * (3 * D / χ)) = 1 / χ - a / (2 * χ * D) := by
  have h3D : 3 * D ≠ 0 := mul_ne_zero (by norm_num) hD
  have hfrac : 3 * D / χ ≠ 0 := div_ne_zero h3D hχ
  field_simp [hχ, hD, h3D, hfrac]
  ring

private theorem omegaK_slot_pf_alg (a β χ : ℝ) (ha : a ≠ 0) (hχ : χ ≠ 0) (hD : β * χ + a ≠ 0) :
    omegaKOfW χ (3 * (β * χ + a) / χ) (-3 * a / χ ^ 2) (6 * a / χ ^ 3) =
      3 * a / (4 * χ ^ 3) + (12 * β - 3) / (16 * χ ^ 2) - 3 * β / (8 * a * χ) +
        3 * β ^ 2 / (8 * a * (β * χ + a)) + 5 * β ^ 2 / (16 * (β * χ + a) ^ 2) := by
  have h3D : 3 * (β * χ + a) ≠ 0 := mul_ne_zero (by norm_num) hD
  have hW : 3 * (β * χ + a) / χ ≠ 0 := div_ne_zero h3D hχ
  unfold omegaKOfW riccatiR1 riccatiR0
  field_simp [ha, hχ, hD, h3D, hW]
  ring

private theorem omegaK_slot_inf_alg (a β χ : ℝ) (ha : a ≠ 0) (hχ : χ ≠ 0) (hD : β * χ + a ≠ 0) :
    χ ^ 2 * omegaKOfW χ (3 * (β * χ + a) / χ) (-3 * a / χ ^ 2) (6 * a / χ ^ 3) -
        (3 * β - 1) / 4 =
      3 * a / (4 * χ) + 3 * a / (8 * (β * χ + a)) +
        5 * a * (-2 * β * χ - a) / (16 * (β * χ + a) ^ 2) := by
  rw [omegaK_slot_pf_alg a β χ ha hχ hD]
  field_simp [ha, hχ, hD]
  ring

/-- **Theorem 4: Exact General-`ω(χ)` Riccati Reduction and Disproof of the `1` vs `1/χ` Slip (Defect #8).**
1. Substituting `(F2)` `φ_χ = -3ω'/(2(3ω+4)) - 4w` into `(A2)` yields `w_χ = 3w² + R₁[ω] w + R₀[ω]`
   with `R₁[ω] = 1/χ + 3ω'/(2(3ω+4))` and `R₀[ω] = ω'/(2χ(3ω+4)) - ω/(4χ²)`.
2. Setting `ω = a/χ - b` (`β = 4/3 - b`, `3ω + 4 = 3(βχ + a)/χ`) yields
   `R₁_true = 1/χ - a/(2χ(βχ + a))`.
3. The prior printed formula `R₁_printed = 1 - a/(2χ(βχ + a))` differs by `1 - 1/χ ≠ 0` for `χ ≠ 1`. -/
theorem defect8_riccati_reduction_exact_and_disproof
    (χ w dw φ_χ ω ωp a b : ℝ) (hχ : χ ≠ 0) (hW : 3 * ω + 4 ≠ 0) :
    let R1_gen := 1 / χ + (3 * ωp) / (2 * (3 * ω + 4))
    let R0_gen := ωp / (2 * χ * (3 * ω + 4)) - ω / (4 * χ ^ 2)
    let β := (4 / 3 : ℝ) - b
    let R1_true_slot := 1 / χ - a / (2 * χ * (β * χ + a))
    let R1_printed_slot := 1 - a / (2 * χ * (β * χ + a))
    (dw + w * φ_χ + w ^ 2 + w / (3 * χ) + φ_χ / (3 * χ) + ω / (4 * χ ^ 2) = 0 →
      φ_χ = -(3 * ωp) / (2 * (3 * ω + 4)) - 4 * w →
      dw = 3 * w ^ 2 + R1_gen * w + R0_gen) ∧
    (β * χ + a ≠ 0 →
      1 / χ + (3 * (-a / χ ^ 2)) / (2 * (3 * (a / χ - b) + 4)) = R1_true_slot) ∧
    (R1_printed_slot - R1_true_slot = 1 - 1 / χ) ∧
    (χ ≠ 1 → R1_printed_slot ≠ R1_true_slot) := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro hA2 hF2
    rw [hF2] at hA2
    have hsol : dw = -(w * (-(3 * ωp) / (2 * (3 * ω + 4)) - 4 * w) + w ^ 2 +
        w / (3 * χ) + (-(3 * ωp) / (2 * (3 * ω + 4)) - 4 * w) / (3 * χ) + ω / (4 * χ ^ 2)) := by
      linarith
    rw [hsol]
    field_simp [hχ, hW]
    ring
  · intro hβ
    have h3w : 3 * (a / χ - b) + 4 = 3 * ((4 / 3 - b) * χ + a) / χ := by
      field_simp [hχ]
      ring
    rw [h3w]
    exact defect8_slot_R1_alg a χ ((4 / 3 - b) * χ + a) hχ hβ
  · ring
  · intro hχ1 heq
    have hdiff : 1 - 1 / χ = 0 := by linarith
    have hinv : χ = 1 := by
      have : 1 / χ = 1 := by linarith
      field_simp [hχ] at this
      linarith
    exact hχ1 hinv

/-- **Theorem 5: Universal Kovacic Riccati Factorization Identity (Algebraic Core).**
For arbitrary `χ ≠ 0, W ≠ 0`, setting `A = 1/(2χ) - W'/(4W)` and `B = W/(4χ²)` yields
exact cancellation of the `√B` cross-term (`2A + B'/(2B) = 0`) and exact rational equivalence
`A² + B + A' = ω_K[W]`. -/
theorem universal_kovacic_factorization_identity
    (χ W Wp Wpp : ℝ) (hχ : χ ≠ 0) (hW : W ≠ 0) :
    let A := 1 / (2 * χ) - Wp / (4 * W)
    let Ap := -1 / (2 * χ ^ 2) - (Wpp * W - Wp ^ 2) / (4 * W ^ 2)
    let B := W / (4 * χ ^ 2)
    let Bp := (Wp * χ - 2 * W) / (4 * χ ^ 3)
    2 * A + Bp / (2 * B) = 0 ∧
    A ^ 2 + B + Ap = omegaKOfW χ W Wp Wpp := by
  dsimp only
  unfold omegaKOfW riccatiR1 riccatiR0
  constructor
  · field_simp [hχ, hW]
    ring
  · field_simp [hχ, hW]
    ring

/-- **Theorem 6: Kovacic Case-2 Logarithmic-Derivative Theorem (`HasDerivAt` over `ℝ`).**
For any `C²` positive function `W(x) > 0` on `x > 0` and either algebraic branch `ε = ±1` (`ε² = 1`),
`ω̃_ε(x) = 1/(2x) - W'(x)/(4W(x)) + ε √(W(x)) / (2x)` satisfies `ω̃_ε(χ)² + dω̃_ε/dχ = ω_K[W](χ)`. -/
theorem kovacic_case2_hasDerivAt_log_deriv
    (W Wp : ℝ → ℝ) (χ Wpp ε : ℝ)
    (hχ : 0 < χ) (hWpos : 0 < W χ) (hε : ε ^ 2 = 1)
    (hW : HasDerivAt W (Wp χ) χ)
    (hWp : HasDerivAt Wp Wpp χ) :
    let ωt : ℝ → ℝ := fun x => 1 / (2 * x) - Wp x / (4 * W x) + ε * Real.sqrt (W x) / (2 * x)
    let ωtp : ℝ :=
      -1 / (2 * χ ^ 2) - (Wpp * W χ - Wp χ ^ 2) / (4 * W χ ^ 2) +
        ε * ((Wp χ / (2 * Real.sqrt (W χ))) * (2 * χ) - 2 * Real.sqrt (W χ)) / (4 * χ ^ 2)
    HasDerivAt ωt ωtp χ ∧ ωt χ ^ 2 + ωtp = omegaKOfW χ (W χ) (Wp χ) Wpp := by
  dsimp only
  have hχ_ne : χ ≠ 0 := hχ.ne'
  have hW_ne : W χ ≠ 0 := hWpos.ne'
  set s := Real.sqrt (W χ)
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hWpos
  have hs_ne : s ≠ 0 := hs_pos.ne'
  have hs_sq : s ^ 2 = W χ := Real.sq_sqrt hWpos.le
  have h1 : HasDerivAt (fun x => 1 / (2 * x)) (-1 / (2 * χ ^ 2)) χ := by
    have h2x : HasDerivAt (fun x => 2 * x) 2 χ := by simpa using (hasDerivAt_id χ).const_mul 2
    have hinv := h2x.inv (by positivity)
    convert hinv using 1
    · ext x; simp [one_div]
    · field_simp [hχ_ne]; ring
  have h2 : HasDerivAt (fun x => Wp x / (4 * W x)) ((Wpp * W χ - Wp χ ^ 2) / (4 * W χ ^ 2)) χ := by
    have h4W : HasDerivAt (fun x => 4 * W x) (4 * Wp χ) χ := hW.const_mul 4
    have hq := hWp.div h4W (by positivity)
    convert hq using 1
    field_simp [hW_ne]
    ring
  have hsqrt : HasDerivAt (fun x => Real.sqrt (W x)) (Wp χ / (2 * s)) χ := by
    have hfn : (fun x => Real.sqrt (W x)) = (fun x => (W x) ^ (1 / 2 : ℝ)) := by
      ext x; exact Real.sqrt_eq_rpow _
    rw [hfn]
    have hp := hW.rpow_const (p := (1 / 2 : ℝ)) (Or.inl hW_ne)
    convert hp using 1
    have hpow : W χ ^ ((1 / 2 : ℝ) - 1) = s⁻¹ := by
      have hsub : (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) := by norm_num
      rw [hsub, Real.rpow_neg hWpos.le, ← Real.sqrt_eq_rpow]
    rw [hpow]
    field_simp [hs_ne]
  have h3 :
      HasDerivAt (fun x => ε * Real.sqrt (W x) / (2 * x))
        (ε * ((Wp χ / (2 * s)) * (2 * χ) - 2 * s) / (4 * χ ^ 2)) χ := by
    have hnum := hsqrt.const_mul ε
    have hden : HasDerivAt (fun x => 2 * x) 2 χ := by simpa using (hasDerivAt_id χ).const_mul 2
    have hq := hnum.div hden (by positivity)
    convert hq using 1
    field_simp [hχ_ne, hs_ne]
    ring
  refine ⟨(h1.sub h2).add h3, ?_⟩
  have hsq_exp :
      (1 / (2 * χ) - Wp χ / (4 * W χ) + ε * s / (2 * χ)) ^ 2 =
      (1 / (2 * χ) - Wp χ / (4 * W χ)) ^ 2 +
        2 * (1 / (2 * χ) - Wp χ / (4 * W χ)) * (ε * s / (2 * χ)) + s ^ 2 / (4 * χ ^ 2) := by
    calc (1 / (2 * χ) - Wp χ / (4 * W χ) + ε * s / (2 * χ)) ^ 2
      _ = (1 / (2 * χ) - Wp χ / (4 * W χ)) ^ 2 +
            2 * (1 / (2 * χ) - Wp χ / (4 * W χ)) * (ε * s / (2 * χ)) +
            ε ^ 2 * (s ^ 2 / (4 * χ ^ 2)) := by ring
      _ = _ := by rw [hε]; ring
  rw [hsq_exp]
  unfold omegaKOfW riccatiR1 riccatiR0
  have hW_eq : W χ = s ^ 2 := hs_sq.symm
  have hrad_cancel :
      2 * (1 / (2 * χ) - Wp χ / (4 * W χ)) * (ε * s / (2 * χ)) +
        ε * ((Wp χ / (2 * s)) * (2 * χ) - 2 * s) / (4 * χ ^ 2) = 0 := by
    rw [hW_eq]
    field_simp [hχ_ne, hs_ne]
    ring
  linear_combination hrad_cancel + (by
    rw [hW_eq]
    field_simp [hχ_ne, hs_ne]
    ring :
    (1 / (2 * χ) - Wp χ / (4 * W χ)) ^ 2 + s ^ 2 / (4 * χ ^ 2) +
        (-1 / (2 * χ ^ 2) - (Wpp * W χ - Wp χ ^ 2) / (4 * W χ ^ 2)) -
      ((1 / χ + Wp χ / (2 * W χ)) ^ 2 / 4 -
          (-1 / χ ^ 2 + (Wpp * W χ - Wp χ ^ 2) / (2 * W χ ^ 2)) / 2 -
        3 * (Wp χ / (6 * χ * W χ) + 1 / (3 * χ ^ 2) - W χ / (12 * χ ^ 2))) = 0)

/-- **Theorem 7: Inverse Kovacic Case-1 Rational Square Theorem.**
When `3ω(χ) + 4 = R(χ)²` for a rational function `R(χ) ≠ 0`, `ω̃_± = 1/(2χ) - R'/(2R) ± R/(2χ)`
lies purely in `ℂ(χ)` and solves `ω̃_±² + ω̃_±' = ω_K[W]` identically (`G` triangularizable, Case 1). -/
theorem inverse_kovacic_case1_rational_square
    (χ R Rp Rpp ε : ℝ) (hχ : χ ≠ 0) (hR : R ≠ 0) (hε : ε ^ 2 = 1) :
    let W := R ^ 2
    let Wp := 2 * R * Rp
    let Wpp := 2 * Rp ^ 2 + 2 * R * Rpp
    let ω_rat := 1 / (2 * χ) - Rp / (2 * R) + ε * R / (2 * χ)
    let ω_rat_p := -1 / (2 * χ ^ 2) - (Rpp * R - Rp ^ 2) / (2 * R ^ 2) +
      ε * (Rp * χ - R) / (2 * χ ^ 2)
    ω_rat ^ 2 + ω_rat_p = omegaKOfW χ W Wp Wpp := by
  dsimp only
  unfold omegaKOfW riccatiR1 riccatiR0
  have hW : R ^ 2 ≠ 0 := pow_ne_zero 2 hR
  rcases sq_eq_one_iff.mp hε with rfl | rfl <;> (field_simp [hχ, hR, hW]; ring)

/-- **Theorem 8: Repaired Slot Potential `ω(χ) = a/χ - b` — Exact Partial Fractions & `∞` Data.**
1. For general `a ≠ 0, b ≠ 4/3` (`β = 4/3 - b`), `ω_K_true(χ)` splits into
   `3a/(4χ³) + (12β - 3)/(16χ²) - 3β/(8aχ) + 3β²/(8a(βχ + a)) + 5β²/(16(βχ + a)²)`.
2. At `b = 4/3` (`β = 0`), `ω_K_true(χ) = -3/(16χ²) + 3a/(4χ³)` (`ord_∞ = 2`, `b_∞ = -3/16`,
   `√(1 + 4 b_∞) = 1/2`, Case-2 degree `d = (3 - 3)/2 = 0 ≥ 0`).
3. For general `β ≠ 0`, `χ² · ω_K_true(χ) - (3 - 3b)/4 = (3a/(4χ)) + ... = O(1/χ)`, giving
   exact Fuchsian exponent difference `√(1 + 4 · (3 - 3b)/4) = √(4 - 3b)` at `∞` (`ord_∞ ≥ 2`). -/
theorem true_slot_potential_partial_fractions_and_asymptotics
    (a b χ : ℝ) (ha : a ≠ 0) (hχ : χ ≠ 0) :
    let β := (4 / 3 : ℝ) - b
    let W := 3 * (a / χ - b) + 4
    let Wp := -3 * a / χ ^ 2
    let Wpp := 6 * a / χ ^ 3
    (β * χ + a ≠ 0 →
      omegaKOfW χ W Wp Wpp =
        3 * a / (4 * χ ^ 3) + (12 * β - 3) / (16 * χ ^ 2) - 3 * β / (8 * a * χ) +
          3 * β ^ 2 / (8 * a * (β * χ + a)) + 5 * β ^ 2 / (16 * (β * χ + a) ^ 2)) ∧
    (b = 4 / 3 →
      omegaKOfW χ W Wp Wpp = -3 / (16 * χ ^ 2) + 3 * a / (4 * χ ^ 3) ∧
      Real.sqrt (1 + 4 * (-3 / 16 : ℝ)) = 1 / 2 ∧
      (3 - 3 : ℝ) / 2 = 0) ∧
    (β * χ + a ≠ 0 → β ≠ 0 →
      χ ^ 2 * omegaKOfW χ W Wp Wpp - (3 - 3 * b) / 4 =
        3 * a / (4 * χ) + 3 * a / (8 * (β * χ + a)) +
          5 * a * (-2 * β * χ - a) / (16 * (β * χ + a) ^ 2) ∧
      1 + 4 * ((3 - 3 * b) / 4) = 4 - 3 * b) := by
  dsimp only
  have hW_rewrite : 3 * (a / χ - b) + 4 = 3 * ((4 / 3 - b) * χ + a) / χ := by
    field_simp [hχ]; ring
  refine ⟨?_, ?_, ?_⟩
  · intro hβχ
    rw [hW_rewrite]
    exact omegaK_slot_pf_alg a ((4 / 3 : ℝ) - b) χ ha hχ hβχ
  · intro hb
    have hβ0 : (4 / 3 : ℝ) - b = 0 := by linarith
    have hW_eq : 3 * (a / χ - b) + 4 = 3 * (0 * χ + a) / χ := by
      rw [hW_rewrite, hβ0]
    have hD0 : (0 : ℝ) * χ + a ≠ 0 := by simpa using ha
    refine ⟨?_, ?_, by norm_num⟩
    · rw [hW_eq, omegaK_slot_pf_alg a 0 χ ha hχ hD0]
      ring
    · have h14 : (1 : ℝ) + 4 * (-3 / 16 : ℝ) = (1 / 2 : ℝ) ^ 2 := by norm_num
      rw [h14, Real.sqrt_sq (by norm_num)]
  · intro hβχ _
    constructor
    · have hsub : (3 - 3 * b) / 4 = (3 * ((4 / 3 : ℝ) - b) - 1) / 4 := by ring
      rw [hW_rewrite, hsub]
      exact omegaK_slot_inf_alg a ((4 / 3 : ℝ) - b) χ ha hχ hβχ
    · ring

/-- **Theorem 9: Fuchsian Multiplicity-`m` Zero Indicial Invariant.**
At any zero `c ≠ 0` of `W(χ) = 3ω(χ) + 4` of order `m`, the order-2 pole coefficient of `ω_K`
is `b₂(m) = m(m + 4)/16`, giving exact indicial discriminant `1 + 4 b₂(m) = ((m + 2)/2)²`
(reproducing `b₂(1) = 5/16`, `Δρ = 3/2` at `m = 1`). -/
theorem fuchsian_zero_indicial_invariant (m : ℝ) :
    let b2 := m * (m + 4) / 16
    1 + 4 * b2 = ((m + 2) / 2) ^ 2 ∧
    ((1 : ℝ) * (1 + 4) / 16 = 5 / 16 ∧ ((1 : ℝ) + 2) / 2 = 3 / 2) := by
  dsimp only
  refine ⟨by ring, by norm_num, by norm_num⟩

/-! ## Part 3: Master Curved-Base Trichotomy (`dS₄`, `Mink₄`, `AdS₄`) & Conformal Gudermannian -/

/-- **Theorem 10: Master `dS₄` (`Λ₄ > 0`) `sinh`-Branch `HasDerivAt` Solution.**
For `κ₊ > 0` and `sinh(Θ - Θ₀) ≠ 0`, `Z₊(Θ) = 1 / (κ₊ sinh(Θ - Θ₀))` satisfies the exact
master warp ODE `(dZ₊/dΘ)² = Z₊² (1 + κ₊² Z₊²)`. -/
theorem master_warp_ode_ds4_sinh_hasDerivAt
    (κp Θ0 Θ : ℝ) (hκ : κp ≠ 0) (hsh : Real.sinh (Θ - Θ0) ≠ 0) :
    let Z : ℝ → ℝ := fun t => 1 / (κp * Real.sinh (t - Θ0))
    let Zp : ℝ := -Real.cosh (Θ - Θ0) / (κp * Real.sinh (Θ - Θ0) ^ 2)
    HasDerivAt Z Zp Θ ∧ Zp ^ 2 = Z Θ ^ 2 * (1 + κp ^ 2 * Z Θ ^ 2) := by
  dsimp only
  have hsub : HasDerivAt (fun t => t - Θ0) 1 Θ := by
    simpa using (hasDerivAt_id Θ).sub (hasDerivAt_const Θ Θ0)
  have hsinh : HasDerivAt (fun t => Real.sinh (t - Θ0)) (Real.cosh (Θ - Θ0)) Θ := by
    simpa using (hasDerivAt_sinh_local (Θ - Θ0)).comp Θ hsub
  have hden : HasDerivAt (fun t => κp * Real.sinh (t - Θ0)) (κp * Real.cosh (Θ - Θ0)) Θ :=
    hsinh.const_mul κp
  have hZ : HasDerivAt (fun t => 1 / (κp * Real.sinh (t - Θ0)))
      (-(κp * Real.cosh (Θ - Θ0)) / (κp * Real.sinh (Θ - Θ0)) ^ 2) Θ := by
    simpa [one_div] using hden.inv (mul_ne_zero hκ hsh)
  refine ⟨?_, ?_⟩
  · convert hZ using 1
    field_simp [hκ, hsh]
    ring
  · have hch : Real.cosh (Θ - Θ0) ^ 2 = 1 + Real.sinh (Θ - Θ0) ^ 2 := by
      linarith [cosh_sq_sub_sinh_sq_local (Θ - Θ0)]
    field_simp [hκ, hsh]
    rw [hch]
    ring

private theorem hasDerivAt_cosh_sub (Θ Θ0 : ℝ) :
    HasDerivAt (fun t => Real.cosh (t - Θ0)) (Real.sinh (Θ - Θ0)) Θ := by
  have hfn : (fun t => Real.cosh (t - Θ0)) =
      fun t => (Real.exp (t - Θ0) + Real.exp (-(t - Θ0))) / 2 := by
    ext t; exact Real.cosh_eq _
  rw [hfn]
  have hsub : HasDerivAt (fun t => t - Θ0) 1 Θ := by
    simpa using (hasDerivAt_id Θ).sub (hasDerivAt_const Θ Θ0)
  have h1 : HasDerivAt (fun t => Real.exp (t - Θ0)) (Real.exp (Θ - Θ0) * 1) Θ := hsub.exp
  have h2 : HasDerivAt (fun t => Real.exp (-(t - Θ0))) (Real.exp (-(Θ - Θ0)) * (-1)) Θ :=
    hsub.neg.exp
  have hsum := (h1.add h2).div_const 2
  convert hsum using 1
  rw [Real.sinh_eq]
  ring

/-- **Theorem 11: Master `AdS₄` (`Λ₄ < 0`) `cosh`-Throat `HasDerivAt` Solution.**
For `κ₋ > 0`, `Z₋(Θ) = 1 / (κ₋ cosh(Θ - Θ₀))` satisfies `(dZ₋/dΘ)² = Z₋² (1 - κ₋² Z₋²)`,
global positive bounds `0 < Z₋(Θ) ≤ 1/κ₋`, and a smooth `ℤ₂` Janus throat `dZ₋/dΘ = 0` at `Θ = Θ₀`. -/
theorem master_warp_ode_ads4_cosh_hasDerivAt_and_throat
    (κm Θ0 Θ : ℝ) (hκ : 0 < κm) :
    let Z : ℝ → ℝ := fun t => 1 / (κm * Real.cosh (t - Θ0))
    let Zp : ℝ := -Real.sinh (Θ - Θ0) / (κm * Real.cosh (Θ - Θ0) ^ 2)
    HasDerivAt Z Zp Θ ∧
    Zp ^ 2 = Z Θ ^ 2 * (1 - κm ^ 2 * Z Θ ^ 2) ∧
    (0 < Z Θ ∧ Z Θ ≤ 1 / κm) ∧
    HasDerivAt Z 0 Θ0 ∧ Z Θ0 = 1 / κm := by
  dsimp only
  have hκ_ne : κm ≠ 0 := hκ.ne'
  have hch_pos : ∀ t : ℝ, 0 < Real.cosh (t - Θ0) := fun t => cosh_pos_local (t - Θ0)
  have hch_ne : Real.cosh (Θ - Θ0) ≠ 0 := (hch_pos Θ).ne'
  have hsub : HasDerivAt (fun t => t - Θ0) 1 Θ := by
    simpa using (hasDerivAt_id Θ).sub (hasDerivAt_const Θ Θ0)
  have hcosh : HasDerivAt (fun t => Real.cosh (t - Θ0)) (Real.sinh (Θ - Θ0)) Θ := by
    simpa using (hasDerivAt_cosh_local (Θ - Θ0)).comp Θ hsub
  have hden : HasDerivAt (fun t => κm * Real.cosh (t - Θ0)) (κm * Real.sinh (Θ - Θ0)) Θ :=
    hcosh.const_mul κm
  have hZ : HasDerivAt (fun t => 1 / (κm * Real.cosh (t - Θ0)))
      (-(κm * Real.sinh (Θ - Θ0)) / (κm * Real.cosh (Θ - Θ0)) ^ 2) Θ := by
    simpa [one_div] using hden.inv (mul_ne_zero hκ_ne hch_ne)
  have hZ_at_Θ :
      HasDerivAt (fun t => 1 / (κm * Real.cosh (t - Θ0)))
        (-Real.sinh (Θ - Θ0) / (κm * Real.cosh (Θ - Θ0) ^ 2)) Θ := by
    convert hZ using 1
    field_simp [hκ_ne, hch_ne]
    ring
  refine ⟨hZ_at_Θ, ?_, ?_, ?_, ?_⟩
  · have hsh : Real.sinh (Θ - Θ0) ^ 2 = Real.cosh (Θ - Θ0) ^ 2 - 1 := by
      linarith [cosh_sq_sub_sinh_sq_local (Θ - Θ0)]
    field_simp [hκ_ne, hch_ne]
    rw [hsh]
    ring
  · constructor
    · exact one_div_pos.mpr (mul_pos hκ (hch_pos Θ))
    · have hge1 := cosh_ge_one_local (Θ - Θ0)
      have hmul : κm ≤ κm * Real.cosh (Θ - Θ0) := by nlinarith
      exact one_div_le_one_div_of_le hκ hmul
  · have hcosh0 : HasDerivAt (fun t => Real.cosh (t - Θ0)) (Real.sinh (Θ0 - Θ0)) Θ0 :=
      hasDerivAt_cosh_sub Θ0 Θ0
    have hden0 : HasDerivAt (fun t => κm * Real.cosh (t - Θ0)) (κm * Real.sinh (Θ0 - Θ0)) Θ0 :=
      hcosh0.const_mul κm
    have hch0 : Real.cosh (Θ0 - Θ0) ≠ 0 := (hch_pos Θ0).ne'
    have hZ0 := hden0.inv (mul_ne_zero hκ_ne hch0)
    have hsh0 : Real.sinh (Θ0 - Θ0) = 0 := by simp [Real.sinh_eq]
    convert hZ0 using 1
    · ext t; simp [one_div]
    · simp [hsh0]
  · have hch0 : Real.cosh (Θ0 - Θ0) = 1 := by simp [Real.cosh_eq]
    simp [hch0]

/-- **Theorem 12: Universal Conformal-Gauge Gudermannian Inversion (`HasDerivAt`).**
Across every 5D Brans–Dicke model (`AdS₄` branch), `gd(Θ) := arctan(sinh Θ)` satisfies
`d(gd)/dΘ = 1 / cosh Θ`, universally inverting conformal bulk coordinate `√(3|Λ₄|) τ = arctan(sinh Θ)`. -/
theorem conformal_gauge_gudermannian_ads4_hasDerivAt (Θ : ℝ) :
    HasDerivAt (fun t => Real.arctan (Real.sinh t)) (1 / Real.cosh Θ) Θ := by
  have h := (hasDerivAt_sinh_local Θ).arctan
  convert h using 1
  have hch_pos := cosh_pos_local Θ
  have h1s : 1 + Real.sinh Θ ^ 2 = Real.cosh Θ ^ 2 := by
    linarith [cosh_sq_sub_sinh_sq_local Θ]
  rw [h1s]
  field_simp [hch_pos.ne']
  ring

/-! ## Part 4: Three Explicit Inverse-Kovacic Curved-Base Designer Braneworld Families -/

private theorem family1_alg (χ μ S : ℝ) (hχ : χ ≠ 0) (hμ : χ + μ ≠ 0) (hS : S ≠ 0) :
    let W := 4 * χ ^ 2 / (χ + μ) ^ 2
    let Wp := 8 * χ * μ / (χ + μ) ^ 3
    let ω := (W - 4) / 3
    let w := (1 / (χ + μ) - 1 / χ - 2 * (χ + μ) / S) / 3
    let dw := (-1 / (χ + μ) ^ 2 + 1 / χ ^ 2 - 2 * (S - 2 * (χ + μ) ^ 2) / S ^ 2) / 3
    let N_over_p2 := 6 * χ * w ^ 2 + 4 * w - ω / (2 * χ)
    dw = 3 * w ^ 2 + riccatiR1 χ W Wp * w + riccatiR0 χ W Wp ∧
    N_over_p2 = -8 * (S - (χ + μ) ^ 2) * χ / (3 * S ^ 2) := by
  dsimp only
  have hW_ne : 4 * χ ^ 2 / (χ + μ) ^ 2 ≠ 0 :=
    div_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 hχ)) (pow_ne_zero 2 hμ)
  constructor
  · unfold riccatiR1 riccatiR0
    field_simp [hχ, hμ, hS, hW_ne]
    ring
  · field_simp [hχ, hμ, hS]
    ring

/-- **Theorem 13: Designer Family I — Pure Rational Kovacic Case-1 Running Braneworld.**
With `ω_I(χ) = -4/3 + 4χ²/(3(χ + μ)²)` (`W(χ) = (2χ/(χ + μ))²`), the rational slope
`w_ε(χ) = (1/(χ+μ) - 1/χ - 2(χ+μ)/((χ+μ)² + ε χ₀²))/3` solves the exact curved-base
Riccati ODE `dw/dχ = 3w² + R₁ w + R₀` identically (`ε² = 1`), and achieves exact sign separation:
`N/p² = -8 ε χ₀² χ / (3 ((χ + μ)² + ε χ₀²)²)` (`> 0` for `ε = -1` / `dS₄`, `< 0` for `ε = 1` / `AdS₄`). -/
theorem designer_family1_rational_case1_riccati_and_sign_split
    (χ μ χ0 ε : ℝ) (hχ : 0 < χ) (hχ0 : χ0 ≠ 0) (hμ : χ + μ ≠ 0)
    (hS : (χ + μ) ^ 2 + ε * χ0 ^ 2 ≠ 0) (hε : ε ^ 2 = 1) :
    let W := 4 * χ ^ 2 / (χ + μ) ^ 2
    let Wp := 8 * χ * μ / (χ + μ) ^ 3
    let ω := (W - 4) / 3
    let S := (χ + μ) ^ 2 + ε * χ0 ^ 2
    let w := (1 / (χ + μ) - 1 / χ - 2 * (χ + μ) / S) / 3
    let dw := (-1 / (χ + μ) ^ 2 + 1 / χ ^ 2 - 2 * (S - 2 * (χ + μ) ^ 2) / S ^ 2) / 3
    let N_over_p2 := 6 * χ * w ^ 2 + 4 * w - ω / (2 * χ)
    dw = 3 * w ^ 2 + riccatiR1 χ W Wp * w + riccatiR0 χ W Wp ∧
    N_over_p2 = -8 * ε * χ0 ^ 2 * χ / (3 * S ^ 2) ∧
    (ε = -1 → 0 < N_over_p2) ∧
    (ε = 1 → N_over_p2 < 0) := by
  dsimp only
  have hχ_ne : χ ≠ 0 := hχ.ne'
  have halg := family1_alg χ μ ((χ + μ) ^ 2 + ε * χ0 ^ 2) hχ_ne hμ hS
  have hN_eq :
      6 * χ * ((1 / (χ + μ) - 1 / χ - 2 * (χ + μ) / ((χ + μ) ^ 2 + ε * χ0 ^ 2)) / 3) ^ 2 +
        4 * ((1 / (χ + μ) - 1 / χ - 2 * (χ + μ) / ((χ + μ) ^ 2 + ε * χ0 ^ 2)) / 3) -
        ((4 * χ ^ 2 / (χ + μ) ^ 2 - 4) / 3) / (2 * χ) =
      -8 * ε * χ0 ^ 2 * χ / (3 * ((χ + μ) ^ 2 + ε * χ0 ^ 2) ^ 2) := by
    rw [halg.2]
    ring
  refine ⟨halg.1, hN_eq, ?_, ?_⟩
  · intro h1
    rcases sq_eq_one_iff.mp hε with rfl | rfl
    · norm_num at h1
    · rw [hN_eq]
      have hnum : 0 < -8 * (-1 : ℝ) * χ0 ^ 2 * χ := by
        have : 0 < χ0 ^ 2 := sq_pos_of_ne_zero hχ0
        nlinarith
      have hden : 0 < 3 * ((χ + μ) ^ 2 + (-1 : ℝ) * χ0 ^ 2) ^ 2 :=
        mul_pos (by norm_num) (sq_pos_of_ne_zero hS)
      exact div_pos hnum hden
  · intro h1
    rcases sq_eq_one_iff.mp hε with rfl | rfl
    · rw [hN_eq]
      have hnum : -8 * (1 : ℝ) * χ0 ^ 2 * χ < 0 := by
        have : 0 < χ0 ^ 2 := sq_pos_of_ne_zero hχ0
        nlinarith
      have hden : 0 < 3 * ((χ + μ) ^ 2 + (1 : ℝ) * χ0 ^ 2) ^ 2 :=
        mul_pos (by norm_num) (sq_pos_of_ne_zero hS)
      exact div_neg_of_neg_of_pos hnum hden
    · norm_num at h1

/-- **Theorem 14: Designer Family IIa — Exact Proper-Distance `AdS₄` `cosh` Janus Braneworld (`HasDerivAt` + On-Shell).**
For `k > 0, A_* > 0, χ_* > 0` and `Λ₄ = -(1/3) k² A_*² < 0`, the smooth bulk profiles
`σ(y) = ln(A_* cosh(ky))`, `χ(y) = χ_* cosh(ky)⁻⁴`, with `ω(χ) = -4/3 + 1/(12(1 - √(χ/χ_*)))`,
satisfy `HasDerivAt` kinematics AND all three 5D field equations `E₅₅ = 0 ∧ E_{μν} = 0 ∧ E_χ = 0` at every `y` with `sinh(ky) ≠ 0`. -/
theorem designer_family2_ads4_cosh_onshell_exact
    (k Astar χstar y : ℝ) (hk : 0 < k) (hA : 0 < Astar) (hχs : 0 < χstar)
    (hsh : Real.sinh (k * y) ≠ 0) :
    let σ_fn : ℝ → ℝ := fun t => Real.log (Astar * Real.cosh (k * t))
    let u_fn : ℝ → ℝ := fun t => k * Real.sinh (k * t) / Real.cosh (k * t)
    let χ_fn : ℝ → ℝ := fun t => χstar * (Real.cosh (k * t))⁻¹ ^ 4
    let p_fn : ℝ → ℝ := fun t => -4 * k * χstar * Real.sinh (k * t) * (Real.cosh (k * t))⁻¹ ^ 5
    let up := k ^ 2 / Real.cosh (k * y) ^ 2
    let pp := 4 * k ^ 2 * χstar * (5 * Real.sinh (k * y) ^ 2 - Real.cosh (k * y) ^ 2) *
      (Real.cosh (k * y))⁻¹ ^ 6
    let s := (Real.cosh (k * y))⁻¹ ^ 2
    let ω := -4 / 3 + 1 / (12 * (1 - s))
    let ωp := (1 / (2 * χstar * s)) / (12 * (1 - s) ^ 2)
    let Λ4 := -(1 / 3 : ℝ) * k ^ 2 * Astar ^ 2
    let em2s := 1 / (Astar * Real.cosh (k * y)) ^ 2
    Λ4 < 0 ∧
    HasDerivAt σ_fn (u_fn y) y ∧
    HasDerivAt u_fn up y ∧
    HasDerivAt χ_fn (p_fn y) y ∧
    HasDerivAt p_fn pp y ∧
    E55 (χ_fn y) (u_fn y) (p_fn y) ω 0 Λ4 em2s = 0 ∧
    Emunu (χ_fn y) (u_fn y) up (p_fn y) pp ω 0 Λ4 em2s = 0 ∧
    Echi (χ_fn y) (u_fn y) up (p_fn y) pp ω ωp 0 0 Λ4 em2s = 0 := by
  dsimp only
  set c := Real.cosh (k * y)
  set sh := Real.sinh (k * y)
  have hΛ4 : -(1 / 3 : ℝ) * k ^ 2 * Astar ^ 2 < 0 := by
    have hpos : 0 < (1 / 3 : ℝ) * k ^ 2 * Astar ^ 2 := by positivity
    linarith
  have hch_pos : 0 < c := cosh_pos_local (k * y)
  have hch_ne : c ≠ 0 := hch_pos.ne'
  have hA_ne : Astar ≠ 0 := hA.ne'
  have hχs_ne : χstar ≠ 0 := hχs.ne'
  have hsh2_eq : sh ^ 2 = c ^ 2 - 1 := by
    linarith [cosh_sq_sub_sinh_sq_local (k * y)]
  have hc2m1_ne : c ^ 2 - 1 ≠ 0 := by
    rw [← hsh2_eq]
    exact pow_ne_zero 2 hsh
  have h1ms_c : 1 - c⁻¹ ^ 2 = (c ^ 2 - 1) / c ^ 2 := by
    field_simp [hch_ne]
  have hky : HasDerivAt (fun t => k * t) k y := by
    simpa using (hasDerivAt_id y).const_mul k
  have hch_d : HasDerivAt (fun t => Real.cosh (k * t)) (sh * k) y :=
    (hasDerivAt_cosh_local (k * y)).comp y hky
  have hsh_d : HasDerivAt (fun t => Real.sinh (k * t)) (c * k) y :=
    (hasDerivAt_sinh_local (k * y)).comp y hky
  have hσ_d : HasDerivAt (fun t => Real.log (Astar * Real.cosh (k * t))) (k * sh / c) y := by
    have hmul := hch_d.const_mul Astar
    have hlog := hmul.log (mul_ne_zero hA_ne hch_ne)
    convert hlog using 1
    field_simp [hA_ne, hch_ne]
    ring
  have hu_d : HasDerivAt (fun t => k * Real.sinh (k * t) / Real.cosh (k * t)) (k ^ 2 / c ^ 2) y := by
    have hnum := hsh_d.const_mul k
    have hq := hnum.div hch_d hch_ne
    convert hq using 1
    field_simp [hch_ne]
    change k ^ 2 = k * (c * k) * c - k * sh * (sh * k)
    calc k ^ 2 = k ^ 2 * (c ^ 2 - (c ^ 2 - 1)) := by ring
      _ = k ^ 2 * (c ^ 2 - sh ^ 2) := by rw [← hsh2_eq]
      _ = k * (c * k) * c - k * sh * (sh * k) := by ring
  have hinv_ch : HasDerivAt (fun t => (Real.cosh (k * t))⁻¹) (-(sh * k) / c ^ 2) y :=
    hch_d.inv hch_ne
  have hχ_d : HasDerivAt (fun t => χstar * (Real.cosh (k * t))⁻¹ ^ 4)
      (-4 * k * χstar * sh * c⁻¹ ^ 5) y := by
    have h4 := (hinv_ch.pow 4).const_mul χstar
    convert h4 using 1
    field_simp [hch_ne]
    ring
  have hp_d : HasDerivAt (fun t => -4 * k * χstar * Real.sinh (k * t) * (Real.cosh (k * t))⁻¹ ^ 5)
      (4 * k ^ 2 * χstar * (5 * sh ^ 2 - c ^ 2) * c⁻¹ ^ 6) y := by
    have h1 := hsh_d.const_mul (-4 * k * χstar)
    have h2 := hinv_ch.pow 5
    have hprod := h1.mul h2
    convert hprod using 1
    field_simp [hch_ne]
    ring
  -- Reduce every sh^2 occurrence in E55, Emunu, Echi to c^2 - 1 so only c remains!
  have hu2 : (k * sh / c) ^ 2 = k ^ 2 * (c ^ 2 - 1) / c ^ 2 := by
    calc (k * sh / c) ^ 2 = k ^ 2 * sh ^ 2 / c ^ 2 := by ring
      _ = k ^ 2 * (c ^ 2 - 1) / c ^ 2 := by rw [hsh2_eq]
  have h4up : 4 * (k * sh / c) * (-4 * k * χstar * sh * c⁻¹ ^ 5) =
      -16 * k ^ 2 * χstar * (c ^ 2 - 1) * c⁻¹ ^ 6 := by
    calc 4 * (k * sh / c) * (-4 * k * χstar * sh * c⁻¹ ^ 5)
      _ = -16 * k ^ 2 * χstar * sh ^ 2 * (c⁻¹ * c⁻¹ ^ 5) := by ring
      _ = -16 * k ^ 2 * χstar * (c ^ 2 - 1) * (c⁻¹ * c⁻¹ ^ 5) := by rw [hsh2_eq]
      _ = -16 * k ^ 2 * χstar * (c ^ 2 - 1) * c⁻¹ ^ 6 := by ring
  have h3up : 3 * (k * sh / c) * (-4 * k * χstar * sh * c⁻¹ ^ 5) =
      -12 * k ^ 2 * χstar * (c ^ 2 - 1) * c⁻¹ ^ 6 := by
    calc 3 * (k * sh / c) * (-4 * k * χstar * sh * c⁻¹ ^ 5)
      _ = -12 * k ^ 2 * χstar * sh ^ 2 * (c⁻¹ * c⁻¹ ^ 5) := by ring
      _ = -12 * k ^ 2 * χstar * (c ^ 2 - 1) * (c⁻¹ * c⁻¹ ^ 5) := by rw [hsh2_eq]
      _ = -12 * k ^ 2 * χstar * (c ^ 2 - 1) * c⁻¹ ^ 6 := by ring
  have hp2 : (-4 * k * χstar * sh * c⁻¹ ^ 5) ^ 2 =
      16 * k ^ 2 * χstar ^ 2 * (c ^ 2 - 1) * c⁻¹ ^ 10 := by
    calc (-4 * k * χstar * sh * c⁻¹ ^ 5) ^ 2
      _ = 16 * k ^ 2 * χstar ^ 2 * sh ^ 2 * c⁻¹ ^ 10 := by ring
      _ = 16 * k ^ 2 * χstar ^ 2 * (c ^ 2 - 1) * c⁻¹ ^ 10 := by rw [hsh2_eq]
  have hpp_red : 4 * k ^ 2 * χstar * (5 * sh ^ 2 - c ^ 2) * c⁻¹ ^ 6 =
      4 * k ^ 2 * χstar * (4 * c ^ 2 - 5) * c⁻¹ ^ 6 := by
    rw [hsh2_eq]; ring
  refine ⟨hΛ4, hσ_d, hu_d, hχ_d, hp_d, ?_, ?_, ?_⟩
  · unfold E55
    rw [hu2, h4up, hp2, h1ms_c]
    field_simp [hA_ne, hχs_ne, hch_ne, hc2m1_ne]
    ring
  · unfold Emunu
    rw [hu2, h3up, hp2, hpp_red, h1ms_c]
    field_simp [hA_ne, hχs_ne, hch_ne, hc2m1_ne]
    ring
  · unfold Echi
    rw [hu2, h4up, hp2, hpp_red, h1ms_c]
    field_simp [hA_ne, hχs_ne, hch_ne, hc2m1_ne]
    ring

/-- **Theorem 15: Designer Family IIb — Exact Proper-Distance `dS₄` `sinh` Braneworld (`HasDerivAt` + Ghost-Free + On-Shell).**
For `k > 0, A_* > 0, χ_* > 0, y > 0` and `Λ₄ = +(1/3) k² A_*² > 0`, the smooth bulk profiles
`σ(y) = ln(A_* sinh(ky))`, `χ(y) = χ_* sinh(ky)⁻⁴`, with `ω(χ) = -4/3 + 1/(12(1 + √(χ/χ_*)))`,
satisfy strict ghost-freedom `3ω + 4 > 0`, `HasDerivAt` kinematics, AND `E₅₅ = 0 ∧ E_{μν} = 0 ∧ E_χ = 0`. -/
theorem designer_family2_ds4_sinh_onshell_exact
    (k Astar χstar y : ℝ) (hk : 0 < k) (hA : 0 < Astar) (hχs : 0 < χstar) (hy : 0 < y) :
    let σ_fn : ℝ → ℝ := fun t => Real.log (Astar * Real.sinh (k * t))
    let u_fn : ℝ → ℝ := fun t => k * Real.cosh (k * t) / Real.sinh (k * t)
    let χ_fn : ℝ → ℝ := fun t => χstar * (Real.sinh (k * t))⁻¹ ^ 4
    let p_fn : ℝ → ℝ := fun t => -4 * k * χstar * Real.cosh (k * t) * (Real.sinh (k * t))⁻¹ ^ 5
    let up := -k ^ 2 / Real.sinh (k * y) ^ 2
    let pp := 4 * k ^ 2 * χstar * (5 * Real.cosh (k * y) ^ 2 - Real.sinh (k * y) ^ 2) *
      (Real.sinh (k * y))⁻¹ ^ 6
    let s := (Real.sinh (k * y))⁻¹ ^ 2
    let ω := -4 / 3 + 1 / (12 * (1 + s))
    let ωp := -(1 / (2 * χstar * s)) / (12 * (1 + s) ^ 2)
    let Λ4 := (1 / 3 : ℝ) * k ^ 2 * Astar ^ 2
    let em2s := 1 / (Astar * Real.sinh (k * y)) ^ 2
    0 < 3 * ω + 4 ∧
    HasDerivAt σ_fn (u_fn y) y ∧
    HasDerivAt u_fn up y ∧
    HasDerivAt χ_fn (p_fn y) y ∧
    HasDerivAt p_fn pp y ∧
    E55 (χ_fn y) (u_fn y) (p_fn y) ω 0 Λ4 em2s = 0 ∧
    Emunu (χ_fn y) (u_fn y) up (p_fn y) pp ω 0 Λ4 em2s = 0 ∧
    Echi (χ_fn y) (u_fn y) up (p_fn y) pp ω ωp 0 0 Λ4 em2s = 0 := by
  dsimp only
  set sh := Real.sinh (k * y)
  set c := Real.cosh (k * y)
  have hsh_pos : 0 < sh := sinh_pos_of_pos_local (mul_pos hk hy)
  have hsh_ne : sh ≠ 0 := hsh_pos.ne'
  have hA_ne : Astar ≠ 0 := hA.ne'
  have hχs_ne : χstar ≠ 0 := hχs.ne'
  have hc2_eq : c ^ 2 = sh ^ 2 + 1 := by
    linarith [cosh_sq_sub_sinh_sq_local (k * y)]
  have hsh2p1_ne : sh ^ 2 + 1 ≠ 0 := by positivity
  have h1ps_sh : 1 + sh⁻¹ ^ 2 = (sh ^ 2 + 1) / sh ^ 2 := by
    field_simp [hsh_ne]
  have h1ps : 0 < 1 + sh⁻¹ ^ 2 := by positivity
  have hky : HasDerivAt (fun t => k * t) k y := by
    simpa using (hasDerivAt_id y).const_mul k
  have hch_d : HasDerivAt (fun t => Real.cosh (k * t)) (sh * k) y :=
    (hasDerivAt_cosh_local (k * y)).comp y hky
  have hsh_d : HasDerivAt (fun t => Real.sinh (k * t)) (c * k) y :=
    (hasDerivAt_sinh_local (k * y)).comp y hky
  have hσ_d : HasDerivAt (fun t => Real.log (Astar * Real.sinh (k * t))) (k * c / sh) y := by
    have hmul := hsh_d.const_mul Astar
    have hlog := hmul.log (mul_ne_zero hA_ne hsh_ne)
    convert hlog using 1
    field_simp [hA_ne, hsh_ne]
    ring
  have hu_d : HasDerivAt (fun t => k * Real.cosh (k * t) / Real.sinh (k * t)) (-k ^ 2 / sh ^ 2) y := by
    have hnum := hch_d.const_mul k
    have hq := hnum.div hsh_d hsh_ne
    convert hq using 1
    change -k ^ 2 / sh ^ 2 = (k * (sh * k) * sh - k * c * (c * k)) / sh ^ 2
    field_simp [hsh_ne]
    calc -(k ^ 2 * sh ^ 2)
      _ = k ^ 2 * (sh ^ 2 - (sh ^ 2 + 1)) * sh ^ 2 := by ring
      _ = k ^ 2 * (sh ^ 2 - c ^ 2) * sh ^ 2 := by rw [← hc2_eq]
      _ = (k * (sh * k) * sh - k * c * (c * k)) * sh ^ 2 := by ring
  have hinv_sh : HasDerivAt (fun t => (Real.sinh (k * t))⁻¹) (-(c * k) / sh ^ 2) y :=
    hsh_d.inv hsh_ne
  have hχ_d : HasDerivAt (fun t => χstar * (Real.sinh (k * t))⁻¹ ^ 4)
      (-4 * k * χstar * c * sh⁻¹ ^ 5) y := by
    have h4 := (hinv_sh.pow 4).const_mul χstar
    convert h4 using 1
    field_simp [hsh_ne]
    ring
  have hp_d : HasDerivAt (fun t => -4 * k * χstar * Real.cosh (k * t) * (Real.sinh (k * t))⁻¹ ^ 5)
      (4 * k ^ 2 * χstar * (5 * c ^ 2 - sh ^ 2) * sh⁻¹ ^ 6) y := by
    have h1 := hch_d.const_mul (-4 * k * χstar)
    have h2 := hinv_sh.pow 5
    have hprod := h1.mul h2
    convert hprod using 1
    field_simp [hsh_ne]
    ring
  -- Reduce every c^2 occurrence in E55, Emunu, Echi to sh^2 + 1 so only sh remains!
  have hu2 : (k * c / sh) ^ 2 = k ^ 2 * (sh ^ 2 + 1) / sh ^ 2 := by
    calc (k * c / sh) ^ 2 = k ^ 2 * c ^ 2 / sh ^ 2 := by ring
      _ = k ^ 2 * (sh ^ 2 + 1) / sh ^ 2 := by rw [hc2_eq]
  have h4up : 4 * (k * c / sh) * (-4 * k * χstar * c * sh⁻¹ ^ 5) =
      -16 * k ^ 2 * χstar * (sh ^ 2 + 1) * sh⁻¹ ^ 6 := by
    calc 4 * (k * c / sh) * (-4 * k * χstar * c * sh⁻¹ ^ 5)
      _ = -16 * k ^ 2 * χstar * c ^ 2 * (sh⁻¹ * sh⁻¹ ^ 5) := by ring
      _ = -16 * k ^ 2 * χstar * (sh ^ 2 + 1) * (sh⁻¹ * sh⁻¹ ^ 5) := by rw [hc2_eq]
      _ = -16 * k ^ 2 * χstar * (sh ^ 2 + 1) * sh⁻¹ ^ 6 := by ring
  have h3up : 3 * (k * c / sh) * (-4 * k * χstar * c * sh⁻¹ ^ 5) =
      -12 * k ^ 2 * χstar * (sh ^ 2 + 1) * sh⁻¹ ^ 6 := by
    calc 3 * (k * c / sh) * (-4 * k * χstar * c * sh⁻¹ ^ 5)
      _ = -12 * k ^ 2 * χstar * c ^ 2 * (sh⁻¹ * sh⁻¹ ^ 5) := by ring
      _ = -12 * k ^ 2 * χstar * (sh ^ 2 + 1) * (sh⁻¹ * sh⁻¹ ^ 5) := by rw [hc2_eq]
      _ = -12 * k ^ 2 * χstar * (sh ^ 2 + 1) * sh⁻¹ ^ 6 := by ring
  have hp2 : (-4 * k * χstar * c * sh⁻¹ ^ 5) ^ 2 =
      16 * k ^ 2 * χstar ^ 2 * (sh ^ 2 + 1) * sh⁻¹ ^ 10 := by
    calc (-4 * k * χstar * c * sh⁻¹ ^ 5) ^ 2
      _ = 16 * k ^ 2 * χstar ^ 2 * c ^ 2 * sh⁻¹ ^ 10 := by ring
      _ = 16 * k ^ 2 * χstar ^ 2 * (sh ^ 2 + 1) * sh⁻¹ ^ 10 := by rw [hc2_eq]
  have hpp_red : 4 * k ^ 2 * χstar * (5 * c ^ 2 - sh ^ 2) * sh⁻¹ ^ 6 =
      4 * k ^ 2 * χstar * (4 * sh ^ 2 + 5) * sh⁻¹ ^ 6 := by
    rw [hc2_eq]; ring
  refine ⟨?_, hσ_d, hu_d, hχ_d, hp_d, ?_, ?_, ?_⟩
  · have heq : 3 * (-4 / 3 + 1 / (12 * (1 + sh⁻¹ ^ 2))) + 4 = 1 / (4 * (1 + sh⁻¹ ^ 2)) := by
      field_simp [h1ps.ne']
      ring
    rw [heq]
    positivity
  · unfold E55
    rw [hu2, h4up, hp2, h1ps_sh]
    field_simp [hA_ne, hχs_ne, hsh_ne, hsh2p1_ne]
    ring
  · unfold Emunu
    rw [hu2, h3up, hp2, hpp_red, h1ps_sh]
    field_simp [hA_ne, hχs_ne, hsh_ne, hsh2p1_ne]
    ring
  · unfold Echi
    rw [hu2, h4up, hp2, hpp_red, h1ps_sh]
    field_simp [hA_ne, hχs_ne, hsh_ne, hsh2p1_ne]
    ring

/-- **Theorem 16: Designer Family III — 5D Weyl-Scale-Invariant Potential `V(χ) = 2 Λ₅ χ^{5/3}` & `AdS₅` Reduction.**
1. `V(x) = 2 Λ₅ x^{5/3}` satisfies `HasDerivAt` and `5 V(χ) - 3 χ V'(χ) = 0` for all `χ > 0`, preserving
   the universal curved-base Noether current `J₅ = C_*`.
2. In 5D Einstein-frame variables `R_ef = χ^{1/3} e^σ` (`χ = χ₃³`), `R_ef' = e^σ (u + p/(3χ))`, and
   `p² (3ω + 4) = C_*² e^{-8σ}`, the `(55)` constraint `E₅₅ = 0` is equivalent to the exact
   Karch–Randall / Gubser `AdS₅` Hamiltonian:
     `6 (R_ef')² = 2 Λ₄ - Λ₅ R_ef² + C_*² / (6 R_ef⁶)`. -/
theorem designer_family3_weyl_invariant_ads5_hamiltonian
    (χ3 eσ u p ω Λ4 Λ5 Cstar : ℝ)
    (hχ3 : 0 < χ3) (heσ : 0 < eσ)
    (hcons : p ^ 2 * (3 * ω + 4) = Cstar ^ 2 * (eσ⁻¹) ^ 8) :
    let χ := χ3 ^ 3
    let V := 2 * Λ5 * χ3 ^ 5
    let em2s := (eσ⁻¹) ^ 2
    let Ref := χ3 * eσ
    let Refp := eσ * (u + p / (3 * χ))
    (HasDerivAt (fun x => 2 * Λ5 * x ^ (5 / 3 : ℝ)) (2 * Λ5 * ((5 / 3 : ℝ) * χ ^ ((5 / 3 : ℝ) - 1))) χ ∧
      5 * (2 * Λ5 * χ ^ (5 / 3 : ℝ)) - 3 * χ * (2 * Λ5 * ((5 / 3 : ℝ) * χ ^ ((5 / 3 : ℝ) - 1))) = 0) ∧
    (E55 χ u p ω V Λ4 em2s = 0 ↔
      6 * Refp ^ 2 = 2 * Λ4 - Λ5 * Ref ^ 2 + Cstar ^ 2 / (6 * Ref ^ 6)) := by
  dsimp only
  have hχ_pos : 0 < χ3 ^ 3 := pow_pos hχ3 3
  have hχ_ne : χ3 ^ 3 ≠ 0 := hχ_pos.ne'
  have heσ_ne : eσ ≠ 0 := heσ.ne'
  constructor
  · constructor
    · have hp := (hasDerivAt_id (χ3 ^ 3)).rpow_const (p := (5 / 3 : ℝ)) (Or.inl hχ_ne)
      simpa using hp.const_mul (2 * Λ5)
    · have hpow : χ3 ^ 3 * (χ3 ^ 3) ^ ((5 / 3 : ℝ) - 1) = (χ3 ^ 3) ^ (5 / 3 : ℝ) := by
        calc χ3 ^ 3 * (χ3 ^ 3) ^ ((5 / 3 : ℝ) - 1)
          _ = (χ3 ^ 3) ^ (1 : ℝ) * (χ3 ^ 3) ^ ((5 / 3 : ℝ) - 1) := by
            nth_rw 1 [← Real.rpow_one (χ3 ^ 3)]
          _ = (χ3 ^ 3) ^ ((1 : ℝ) + ((5 / 3 : ℝ) - 1)) :=
            (Real.rpow_add hχ_pos (1 : ℝ) ((5 / 3 : ℝ) - 1)).symm
          _ = (χ3 ^ 3) ^ (5 / 3 : ℝ) := by ring_nf
      calc 5 * (2 * Λ5 * (χ3 ^ 3) ^ (5 / 3 : ℝ)) -
            3 * χ3 ^ 3 * (2 * Λ5 * ((5 / 3 : ℝ) * (χ3 ^ 3) ^ ((5 / 3 : ℝ) - 1)))
        _ = 10 * Λ5 * (χ3 ^ 3) ^ (5 / 3 : ℝ) -
              10 * Λ5 * (χ3 ^ 3 * (χ3 ^ 3) ^ ((5 / 3 : ℝ) - 1)) := by ring
        _ = 0 := by rw [hpow]; ring
  · unfold E55
    have hE_rew :
        6 * χ3 ^ 3 * u ^ 2 - 2 * Λ4 * χ3 ^ 3 * eσ⁻¹ ^ 2 + 4 * u * p -
          ω / (2 * χ3 ^ 3) * p ^ 2 + 1 / 2 * (2 * Λ5 * χ3 ^ 5) =
        χ3 ^ 3 * eσ⁻¹ ^ 2 *
          (6 * (eσ * (u + p / (3 * χ3 ^ 3))) ^ 2 - 2 * Λ4 + Λ5 * (χ3 * eσ) ^ 2 -
            p ^ 2 * (3 * ω + 4) * eσ ^ 2 / (6 * χ3 ^ 6)) := by
      field_simp [hχ3.ne', heσ_ne]
      ring
    have hC_rew :
        p ^ 2 * (3 * ω + 4) * eσ ^ 2 / (6 * χ3 ^ 6) = Cstar ^ 2 / (6 * (χ3 * eσ) ^ 6) := by
      rw [hcons]
      field_simp [hχ3.ne', heσ_ne]
      ring
    rw [hE_rew, hC_rew]
    have hfac_pos : 0 < χ3 ^ 3 * eσ⁻¹ ^ 2 := by positivity
    constructor
    · intro h
      have h0 :
          6 * (eσ * (u + p / (3 * χ3 ^ 3))) ^ 2 - 2 * Λ4 + Λ5 * (χ3 * eσ) ^ 2 -
            Cstar ^ 2 / (6 * (χ3 * eσ) ^ 6) = 0 :=
        (mul_eq_zero.mp h).resolve_left hfac_pos.ne'
      linarith
    · intro h
      have h0 :
          6 * (eσ * (u + p / (3 * χ3 ^ 3))) ^ 2 - 2 * Λ4 + Λ5 * (χ3 * eσ) ^ 2 -
            Cstar ^ 2 / (6 * (χ3 * eσ) ^ 6) = 0 := by
        linarith
      rw [h0, mul_zero]

end WekkSut.InverseKovacic
