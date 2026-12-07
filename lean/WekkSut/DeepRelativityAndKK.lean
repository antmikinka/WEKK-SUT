import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

/-!
# WEKK-SUT Formal Verification — Module 12: Deep Relativity ODEs, `R-W1pp-r5(a2)` ANCS Closure & Witten (1981) Higher-D KK

Deepens the Lean 4 formalization into:
1. **`RM1-FAM` exact 5D ODEs & First Integral (`GU_RM1_DIRECT_ODES.md` §2–§3, `GU_WELL_SOURCE.md` §1)**:
   - `rm1_fam_M1_plus_M2_cancels_omega`: `(M1) + (M2)` cancels `ω(χ)` identically for ANY running `ω(χ)`.
   - `rm1_fam_first_integral_conserved`: `HasDerivAt` proof that along any `C²` solution of `(B1)`,
     `d/dy [exp(4σ(y)) * (χ'(y) + 3 χ(y) σ'(y))] = 0` (`(I-M)` conserved!).
   - `rm1_fam_sigma_quadrature_deriv`: `HasDerivAt` proof of the GEO-M1 `C5` quadrature identity
     `dI/dχ = √(α + β/χ) / χ`.
2. **2D $C^0$-Inextendability Core (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md` THM RW1PPR4-3)**:
   - `rw1ppr4_f1_gode_integrating_factor`: `HasDerivAt` proof of `(t^k G(t))' = t^k D(t)` for all
     real `k > 0`, plus the exact `k = 0` (`p = 0`, E5) loss of damping.
   - `rw1ppr4_2d_c0_inextendability_core`: full algebraic/limit reductio forcing `det g̃(0) = 0`.
3. **`R-W1pp-r5(a2)` ANCS Null-Tower Narrowing & Non-Oscillatory Closure (strictly `nm49`-clean: ZERO Stokes/rectangle route)**:
   - `rw1ppr5_rank1_sym_outer_zero`: exact Rank-1 Symmetrized Outer Product Lemma
     (`λ wᵀ + w λᵀ = 0` with `λ ≠ 0` ⟺ `w = 0`).
   - `rw1ppr5_null_perp_psd`: in `(1,3)` Minkowski space, `v ∈ n₀⊥` satisfies `η(v, v) = v₂² + v₃² ≥ 0`,
     hence `V₀ᵀ η V₀` is positive semidefinite of rank `≤ 2`.
   - `rw1ppr5_rank_le2_block_det_zero`: **Generalized Rank-≤2 Finisher** — any 5×5 symmetric matrix
     whose top-left 4×4 block `S₀` has a 2D kernel (`rank S₀ ≤ 2`) has `det = 0`!
   - `rw1ppr5_subcase2a_square_completion`: exact completion-of-the-square identity closing Subcase IIa
     of `rank S₀ = 3`.
4. **Beyond 5 — Witten (1981) Non-Abelian Higher-D KK Dimension Theorem**:
   - `witten_1981_kk_minimal_dimension`: exact Lie-group / homogeneous-space dimension count
     `dim(CP²) + dim(S²) + dim(S¹) = 4 + 2 + 1 = 7`, `D_min = 4 + 7 = 11 > 5`, Witten `M^{p,q,r}`
     quotient dimension `= 7`, and generator deficit `12 - 1 = 11`.
-/

namespace WekkSut.DeepRelativity

open Real Filter Matrix

/-! ### Part 1: `RM1-FAM` 5D ODE First Integral `(I-M)` and GEO-M1 Quadrature `C5` -/

/-- **Algebraic `(M1) + (M2)` `ω(χ)` Cancellation (`GU_RM1_DIRECT_ODES.md` §3 :91–94).**
For arbitrary running `ω(χ)` and `χ ≠ 0`, adding the 5D `(M1)` [55] constraint and `(M2)` [μν]
ODE cancels `(ω/2χ)χ'²` identically, yielding the `ω`-blind channel `(B1)`:
`3 χ σ'' + 12 χ σ'² + 7 σ' χ' + χ'' = 0`. -/
theorem rm1_fam_M1_plus_M2_cancels_omega
    (χ χ' χ'' σ' σ'' ω : ℝ)
    (hM1 : 6 * χ * σ' ^ 2 + 4 * σ' * χ' = (ω / (2 * χ)) * χ' ^ 2)
    (hM2 : χ * (3 * σ'' + 6 * σ' ^ 2) = -χ'' - 3 * σ' * χ' - (ω / (2 * χ)) * χ' ^ 2) :
    3 * χ * σ'' + 12 * χ * σ' ^ 2 + 7 * σ' * χ' + χ'' = 0 := by
  linarith

/-- **`RM1-FAM` Exact First Integral Conservation (`GU_RM1_DIRECT_ODES.md` §3 :99–101).**
Along any `C²` solution `(σ(y), χ(y))` of the `ω`-blind 5D ODE `(B1)`,
the dynamical invariant `Q(y) = exp(4 σ(y)) * (χ'(y) + 3 χ(y) σ'(y))` has exact derivative `0`. -/
theorem rm1_fam_first_integral_conserved
    (σ σ' χ χ' : ℝ → ℝ) (y σ'' χ'' : ℝ)
    (hσ : HasDerivAt σ (σ' y) y)
    (hσ' : HasDerivAt σ' σ'' y)
    (hχ : HasDerivAt χ (χ' y) y)
    (hχ' : HasDerivAt χ' χ'' y)
    (hB1 : 3 * χ y * σ'' + 12 * χ y * (σ' y) ^ 2 + 7 * σ' y * χ' y + χ'' = 0) :
    HasDerivAt (fun t => Real.exp (4 * σ t) * (χ' t + 3 * χ t * σ' t)) 0 y := by
  have hexp : HasDerivAt (fun t => Real.exp (4 * σ t)) (Real.exp (4 * σ y) * (4 * σ' y)) y := by
    have h4σ : HasDerivAt (fun t => 4 * σ t) (4 * σ' y) y := hσ.const_mul 4
    simpa [mul_comm] using h4σ.exp
  have hprod : HasDerivAt (fun t => 3 * χ t * σ' t)
      (3 * χ' y * σ' y + 3 * χ y * σ'') y := by
    have h3χ : HasDerivAt (fun t => 3 * χ t) (3 * χ' y) y := hχ.const_mul 3
    exact h3χ.mul hσ'
  have hsum : HasDerivAt (fun t => χ' t + 3 * χ t * σ' t)
      (χ'' + (3 * χ' y * σ' y + 3 * χ y * σ'')) y := hχ'.add hprod
  have htot := hexp.mul hsum
  have hzero :
      Real.exp (4 * σ y) * (4 * σ' y) * (χ' y + 3 * χ y * σ' y) +
      Real.exp (4 * σ y) * (χ'' + (3 * χ' y * σ' y + 3 * χ y * σ'')) = 0 := by
    have hfac :
        Real.exp (4 * σ y) * (4 * σ' y) * (χ' y + 3 * χ y * σ' y) +
        Real.exp (4 * σ y) * (χ'' + (3 * χ' y * σ' y + 3 * χ y * σ'')) =
        Real.exp (4 * σ y) * (3 * χ y * σ'' + 12 * χ y * (σ' y) ^ 2 + 7 * σ' y * χ' y + χ'') := by
      ring
    rw [hfac, hB1, mul_zero]
  rwa [hzero] at htot

/-- **GEO-M1 Exact Quadrature Derivative `C5` (`GU_OBSRB51` :128–159, `GU_WELL_SOURCE.md` §1.9).**
For `α > 0`, `β ≠ 0`, `χ ≠ 0`, and `D(χ) = α + β/χ > 0`, the closed-form integral
`I(χ) = -2 √D(χ) - √α * ln |(√D(χ) - √α) / (√D(χ) + √α)|` satisfies exact `HasDerivAt`:
`dI/dχ = √D(χ) / χ`. -/
theorem rm1_fam_sigma_quadrature_deriv
    (α β χ : ℝ) (hα : 0 < α) (hβ : β ≠ 0) (hχ : χ ≠ 0) (hD : 0 < α + β / χ) :
    HasDerivAt
      (fun x =>
        -2 * Real.sqrt (α + β / x) -
        Real.sqrt α * Real.log ((Real.sqrt (α + β / x) - Real.sqrt α) /
                                (Real.sqrt (α + β / x) + Real.sqrt α)))
      (Real.sqrt (α + β / χ) / χ) χ := by
  set D := α + β / χ with hD_def
  set q := Real.sqrt D with hq_def
  set a := Real.sqrt α with ha_def
  have hq_pos : 0 < q := Real.sqrt_pos.mpr hD
  have ha_pos : 0 < a := Real.sqrt_pos.mpr hα
  have hq_sq : q ^ 2 = D := Real.sq_sqrt hD.le
  have ha_sq : a ^ 2 = α := Real.sq_sqrt hα.le
  have hq_ne_a : q ≠ a := by
    intro h
    have hsq : α + β / χ = α := by rw [← hD_def, ← hq_sq, ← ha_sq, h]
    have hdiv : β / χ = 0 := by linarith
    exact hβ ((div_eq_zero_iff.mp hdiv).resolve_right hχ)
  have hq_sub_ne : q - a ≠ 0 := sub_ne_zero.mpr hq_ne_a
  have hq_add_pos : 0 < q + a := by linarith
  have hq_add_ne : q + a ≠ 0 := hq_add_pos.ne'
  have hD_deriv : HasDerivAt (fun x => α + β / x) (-β / χ ^ 2) χ := by
    have h1 : HasDerivAt (fun x => β * x⁻¹) (β * (-(χ ^ 2)⁻¹)) χ :=
      (hasDerivAt_inv hχ).const_mul β
    have h2 : HasDerivAt (fun x => α + β / x) (0 + β * (-(χ ^ 2)⁻¹)) χ := by
      simpa [div_eq_mul_inv] using (hasDerivAt_const χ α).add h1
    convert h2 using 1
    ring
  have hq_deriv : HasDerivAt (fun x => Real.sqrt (α + β / x)) ((-β / χ ^ 2) / (2 * q)) χ := by
    have hsqrt_fn : (fun x => Real.sqrt (α + β / x)) = (fun x => (α + β / x) ^ (1 / 2 : ℝ)) := by
      ext x; exact Real.sqrt_eq_rpow _
    rw [hsqrt_fn]
    have hs := hD_deriv.rpow_const (p := (1 / 2 : ℝ)) (Or.inl hD.ne')
    convert hs using 1
    have hpow : D ^ ((1 / 2 : ℝ) - 1) = q⁻¹ := by
      have h1 : (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) := by norm_num
      rw [h1, Real.rpow_neg hD.le, ← Real.sqrt_eq_rpow]
    rw [← hD_def, hpow]
    simp only [div_eq_mul_inv, mul_inv]
    ring
  have hnum : HasDerivAt (fun x => Real.sqrt (α + β / x) - a) ((-β / χ ^ 2) / (2 * q)) χ := by
    simpa using hq_deriv.sub (hasDerivAt_const χ a)
  have hden : HasDerivAt (fun x => Real.sqrt (α + β / x) + a) ((-β / χ ^ 2) / (2 * q)) χ := by
    simpa using hq_deriv.add (hasDerivAt_const χ a)
  have hrat : HasDerivAt
      (fun x => (Real.sqrt (α + β / x) - a) / (Real.sqrt (α + β / x) + a))
      (((-β / χ ^ 2) / (2 * q) * (q + a) - (q - a) * ((-β / χ ^ 2) / (2 * q))) / (q + a) ^ 2) χ :=
    hnum.div hden hq_add_ne
  have hrat_ne : (q - a) / (q + a) ≠ 0 := div_ne_zero hq_sub_ne hq_add_ne
  have hlog : HasDerivAt
      (fun x => Real.log ((Real.sqrt (α + β / x) - a) / (Real.sqrt (α + β / x) + a)))
      (((((-β / χ ^ 2) / (2 * q) * (q + a) - (q - a) * ((-β / χ ^ 2) / (2 * q))) / (q + a) ^ 2)) /
        ((q - a) / (q + a))) χ :=
    hrat.log hrat_ne
  have htot := (hq_deriv.const_mul (-2)).sub (hlog.const_mul a)
  convert htot using 1
  have hβ_eq : β = (q ^ 2 - a ^ 2) * χ := by
    have hD_eq : α + β / χ = q ^ 2 := by rw [← hD_def, hq_sq]
    have : β / χ = q ^ 2 - a ^ 2 := by linarith [hD_eq, ha_sq]
    field_simp [hχ] at this ⊢
    linarith
  have hdiff_ne : q ^ 2 - a ^ 2 ≠ 0 := by
    have : q ^ 2 - a ^ 2 = (q - a) * (q + a) := by ring
    rw [this]
    exact mul_ne_zero hq_sub_ne hq_add_ne
  rw [hβ_eq]
  field_simp [hχ, hq_pos.ne', hq_sub_ne, hq_add_ne, hdiff_ne]
  ring

/-! ### Part 2: 2D $C^0$-Inextendability Core (`THM RW1PPR4-3`) -/

/-- **F1 G-ODE Integrating Factor (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md` §5 :138).**
For any real `k > 0` and `t > 0`, if `G` satisfies `(k / t) G(t) + G'(t) = D(t)`, then
`(t^k G(t))' = t^k D(t)`. At the E5 boundary `k = 0` (`p = 0`), `t^0 = 1` and the damping
factor vanishes identically (`C8a` battery check). -/
theorem rw1ppr4_f1_gode_integrating_factor
    (G : ℝ → ℝ) (k t G' D : ℝ) (ht : 0 < t)
    (hG : HasDerivAt G G' t)
    (hODE : (k / t) * G t + G' = D) :
    HasDerivAt (fun s => s ^ k * G s) (t ^ k * D) t := by
  have hpow : HasDerivAt (fun s => s ^ k) (k * t ^ (k - 1)) t := by
    have h := (hasDerivAt_id t).rpow_const (p := k) (Or.inl ht.ne')
    simpa using h
  have hprod := hpow.mul hG
  convert hprod using 1
  have htk : t ^ (k - 1) * t = t ^ k := by
    rw [← Real.rpow_add_one ht.ne', sub_add_cancel]
  have htk_div : t ^ (k - 1) = t ^ k / t := by
    field_simp [ht.ne']
    exact htk
  rw [htk_div, ← hODE]
  field_simp [ht.ne']
  ring

/-- **2D Full Bare-$C^0$ Inextendability Reductio Core (`THM RW1PPR4-3` :142–148).**
Under the 2D adapted-chart identities `-W(t)² = g̃₁₁(t)/C'²`, `-W(t) u(t) = g̃₁₂(t)/C'²`,
with `W(t) → 0` (forced by F1 for `k > 0`) and `|u(t)| ≤ B` (forced by 1D coercivity `(III₂)`),
the frontier metric satisfies `g̃₁₁(0) = 0` and `g̃₁₂(0) = 0`, hence
`det [[g̃₁₁(0), g̃₁₂(0)], [g̃₁₂(0), g̃₂₂(0)]] = 0` — contradicting `det g̃(0) ≠ 0`. -/
theorem rw1ppr4_2d_c0_inextendability_core
    (W u g11 g12 : ℝ → ℝ) (C' B g11_0 g12_0 g22_0 : ℝ)
    (hC' : 0 < C') (hB : 0 ≤ B)
    (hI : ∀ t > 0, -(W t) ^ 2 = g11 t / C' ^ 2)
    (hII : ∀ t > 0, -(W t * u t) = g12 t / C' ^ 2)
    (hW_lim : Tendsto W (nhdsWithin 0 (Set.Ioi 0)) (nhds 0))
    (hu_bdd : ∀ t > 0, |u t| ≤ B)
    (hg11_lim : Tendsto g11 (nhdsWithin 0 (Set.Ioi 0)) (nhds g11_0))
    (hg12_lim : Tendsto g12 (nhdsWithin 0 (Set.Ioi 0)) (nhds g12_0)) :
    g11_0 = 0 ∧ g12_0 = 0 ∧ g11_0 * g22_0 - g12_0 ^ 2 = 0 := by
  have hg11_eq : ∀ᶠ t in nhdsWithin 0 (Set.Ioi 0), g11 t = -(C' ^ 2 * (W t) ^ 2) := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    have h := hI t ht
    have hC2 : C' ^ 2 ≠ 0 := (sq_pos_of_pos hC').ne'
    field_simp [hC2] at h
    linarith
  have hg11_to_zero : Tendsto g11 (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have h0 : Tendsto (fun t => -(C' ^ 2 * (W t) ^ 2)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
      have hsq : Tendsto (fun t => (W t) ^ 2) (nhdsWithin 0 (Set.Ioi 0)) (nhds (0 ^ 2)) :=
        hW_lim.pow 2
      simpa using (hsq.const_mul (C' ^ 2)).neg
    exact h0.congr' (hg11_eq.mono fun _ ht => ht.symm)
  have hg11_zero : g11_0 = 0 := tendsto_nhds_unique hg11_lim hg11_to_zero
  have hWu_zero : Tendsto (fun t => W t * u t) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    rw [Metric.tendsto_nhds]
    intro ε hε
    have hWε := (Metric.tendsto_nhds.mp hW_lim) (ε / (B + 1)) (by positivity)
    filter_upwards [hWε, self_mem_nhdsWithin] with t hWt ht
    rw [Real.dist_eq, sub_zero] at hWt ⊢
    calc |W t * u t| = |W t| * |u t| := abs_mul _ _
      _ ≤ |W t| * B := mul_le_mul_of_nonneg_left (hu_bdd t ht) (abs_nonneg _)
      _ < (ε / (B + 1)) * (B + 1) := by
        have h1 : |W t| * B ≤ |W t| * (B + 1) :=
          mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg _)
        have h2 : |W t| * (B + 1) < (ε / (B + 1)) * (B + 1) :=
          mul_lt_mul_of_pos_right hWt (by linarith)
        linarith
      _ = ε := div_mul_cancel₀ ε (by linarith)
  have hg12_eq : ∀ᶠ t in nhdsWithin 0 (Set.Ioi 0), g12 t = -(C' ^ 2 * (W t * u t)) := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    have h := hII t ht
    have hC2 : C' ^ 2 ≠ 0 := (sq_pos_of_pos hC').ne'
    field_simp [hC2] at h
    linarith
  have hg12_to_zero : Tendsto g12 (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have h0 : Tendsto (fun t => -(C' ^ 2 * (W t * u t))) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
      simpa using (hWu_zero.const_mul (C' ^ 2)).neg
    exact h0.congr' (hg12_eq.mono fun _ ht => ht.symm)
  have hg12_zero : g12_0 = 0 := tendsto_nhds_unique hg12_lim hg12_to_zero
  refine ⟨hg11_zero, hg12_zero, ?_⟩
  rw [hg11_zero, hg12_zero]
  ring

/-! ### Part 3: `R-W1pp-r5(a2)` ANCS Null-Tower Algebraic Closure (`nm49`-Clean) -/

/-- **Exact Rank-1 Symmetrized Outer Product Lemma (`R-W1pp-r5(a2)` Cross-Condition).**
In Sector (a2), Witt forces `N₀ = n₀ ⊗ λᵀ` (`λ ≠ 0`, `n₀` null). The `O(t^{-k})` cross-condition
`N₀ᵀ g_* V₀ + V₀ᵀ g_* N₀ = 0` takes the exact form `λ_i w_j + w_i λ_j = 0` with
`w_a = g_*(n₀, (V₀)_a)`, which forces `w = 0` identically (`im(V₀) ⊆ n₀⊥`). -/
theorem rw1ppr5_rank1_sym_outer_zero (lam w : Fin 4 → ℝ)
    (hlam : ∃ i, lam i ≠ 0)
    (hsym : ∀ i j, lam i * w j + w i * lam j = 0) :
    ∀ j, w j = 0 := by
  obtain ⟨i, hi⟩ := hlam
  have hwi : w i = 0 := by
    have hdiag := hsym i i
    have h2 : 2 * (lam i * w i) = 0 := by linarith
    have hprod : lam i * w i = 0 := by linarith
    exact (mul_eq_zero.mp hprod).resolve_left hi
  intro j
  have hij := hsym i j
  rw [hwi, zero_mul, add_zero] at hij
  exact (mul_eq_zero.mp hij).resolve_left hi

/-- **Lorentzian `n₀⊥` Positive-Semidefiniteness (`R-W1pp-r5(a2)`).**
In 4D Minkowski space `η = diag(-1, 1, 1, 1)` with null vector `n₀ = (1, 1, 0, 0)`,
any vector `v ∈ n₀⊥` (`-v₀ + v₁ = 0`) satisfies `η(v, v) = v₂² + v₃² ≥ 0`.
Consequently, for any 4×4 matrix `V₀` with `im(V₀) ⊆ n₀⊥`, the Gram matrix `V₀ᵀ η V₀`
is positive semidefinite and factors through the 2D transverse plane `(v₂, v₃)` (rank ≤ 2). -/
theorem rw1ppr5_null_perp_psd (V : Fin 4 → Fin 4 → ℝ)
    (hperp : ∀ a, -(V 0 a) + V 1 a = 0) (ξ : Fin 4 → ℝ) :
    let v : Fin 4 → ℝ := fun μ => ∑ a : Fin 4, V μ a * ξ a;
    -(v 0) ^ 2 + (v 1) ^ 2 + (v 2) ^ 2 + (v 3) ^ 2 = (v 2) ^ 2 + (v 3) ^ 2 ∧
    0 ≤ -(v 0) ^ 2 + (v 1) ^ 2 + (v 2) ^ 2 + (v 3) ^ 2 := by
  intro v
  have hv01 : v 0 = v 1 := by
    have hsub : v 1 - v 0 = 0 := by
      simp only [v]
      rw [← Finset.sum_sub_distrib]
      apply Finset.sum_eq_zero
      intro a _
      have ha : V 1 a = V 0 a := by linarith [hperp a]
      rw [ha, sub_self]
    linarith
  rw [hv01]
  constructor
  · ring
  · nlinarith [sq_nonneg (v 2), sq_nonneg (v 3)]

/-- **Generalized Rank-≤2 Finisher (`R-W1pp-r5(a2)` strengthening of `THM RW1PPR4-2`).**
Any 5×5 matrix `G` whose upper-left 4×4 block `S₀` has a 2D kernel (i.e. `rank(S₀) ≤ 2`, witnessed
by two linearly independent vectors `x, y ∈ ℝ⁴` with `S₀ x = S₀ y = 0`) has `det G = 0`!
Thus `S₀ = V₀ᵀ η V₀` alone (without a nonzero `O(t^k)` conjugate-null mode `z ≠ 0`) is IMMEDIATELY
excluded by bare-$C^0$ nondegeneracy `det g̃(0) ≠ 0`. -/
theorem rw1ppr5_rank_le2_block_det_zero
    (S : Matrix (Fin 4) (Fin 4) ℝ) (L : Fin 4 → ℝ) (d : ℝ)
    (x y : Fin 4 → ℝ)
    (hx : S.mulVec x = 0) (hy : S.mulVec y = 0)
    (hlin : ∀ α β : ℝ, (∀ i, α * x i + β * y i = 0) → α = 0 ∧ β = 0) :
    let G : Matrix (Fin 5) (Fin 5) ℝ := fun i j =>
      if hi : i.val < 4 then
        if hj : j.val < 4 then S ⟨i.val, hi⟩ ⟨j.val, hj⟩ else L ⟨i.val, hi⟩
      else
        if hj : j.val < 4 then L ⟨j.val, hj⟩ else d
    G.det = 0 := by
  intro G
  rw [← Matrix.exists_mulVec_eq_zero_iff]
  set lx : ℝ := ∑ j : Fin 4, L j * x j
  set ly : ℝ := ∑ j : Fin 4, L j * y j
  by_cases hboth : lx = 0 ∧ ly = 0
  · refine ⟨fun j : Fin 5 => if hj : j.val < 4 then x ⟨j.val, hj⟩ else 0, ?_, ?_⟩
    · intro hzero
      have h10 := hlin 1 0 (fun i => by
        have hi := congrFun hzero ⟨i.val, Nat.lt_trans i.isLt (by omega)⟩
        simpa [i.isLt] using hi)
      norm_num at h10
    · ext i
      simp only [Matrix.mulVec, Matrix.dotProduct, Pi.zero_apply]
      have hsplit : ∑ j : Fin 5, G i j * (if hj : j.val < 4 then x ⟨j.val, hj⟩ else 0) =
          ∑ j : Fin 4, G i ⟨j.val, Nat.lt_trans j.isLt (by omega)⟩ * x j := by
        rw [Fin.sum_univ_castSucc]
        simp
        rfl
      rw [hsplit]
      by_cases hi : i.val < 4
      · have hxi := congrFun hx ⟨i.val, hi⟩
        simpa [G, hi, Matrix.mulVec, Matrix.dotProduct] using hxi
      · simpa [G, hi, lx] using hboth.1
  · refine ⟨fun j : Fin 5 =>
        if hj : j.val < 4 then ly * x ⟨j.val, hj⟩ - lx * y ⟨j.val, hj⟩ else 0, ?_, ?_⟩
    · intro hzero
      have hcoeff := hlin ly (-lx) (fun i => by
        have hi := congrFun hzero ⟨i.val, Nat.lt_trans i.isLt (by omega)⟩
        have hi' : ly * x i - lx * y i = 0 := by simpa [i.isLt] using hi
        linarith)
      exact hboth ⟨by linarith [hcoeff.2], hcoeff.1⟩
    · ext i
      simp only [Matrix.mulVec, Matrix.dotProduct, Pi.zero_apply]
      have hsplit :
          ∑ j : Fin 5,
            G i j * (if hj : j.val < 4 then ly * x ⟨j.val, hj⟩ - lx * y ⟨j.val, hj⟩ else 0) =
          ∑ j : Fin 4, G i ⟨j.val, Nat.lt_trans j.isLt (by omega)⟩ * (ly * x j - lx * y j) := by
        rw [Fin.sum_univ_castSucc]
        simp
        rfl
      rw [hsplit]
      by_cases hi : i.val < 4
      · have hxi : ∑ j : Fin 4, S ⟨i.val, hi⟩ j * x j = 0 := by
          simpa [Matrix.mulVec, Matrix.dotProduct] using congrFun hx ⟨i.val, hi⟩
        have hyi : ∑ j : Fin 4, S ⟨i.val, hi⟩ j * y j = 0 := by
          simpa [Matrix.mulVec, Matrix.dotProduct] using congrFun hy ⟨i.val, hi⟩
        have hrew :
            ∑ j : Fin 4, G i ⟨j.val, Nat.lt_trans j.isLt (by omega)⟩ * (ly * x j - lx * y j) =
            ly * (∑ j : Fin 4, S ⟨i.val, hi⟩ j * x j) -
            lx * (∑ j : Fin 4, S ⟨i.val, hi⟩ j * y j) := by
          simp only [G, hi, Fin.isLt, dite_true, Finset.mul_sum, ← Finset.sum_sub_distrib]
          apply Finset.sum_congr rfl
          intro j _
          ring
        rw [hrew, hxi, hyi]
        ring
      · have hrew :
            ∑ j : Fin 4, G i ⟨j.val, Nat.lt_trans j.isLt (by omega)⟩ * (ly * x j - lx * y j) =
            ly * lx - lx * ly := by
          simp only [G, hi, dite_false, Fin.isLt, dite_true, lx, ly,
            Finset.mul_sum, ← Finset.sum_sub_distrib]
          apply Finset.sum_congr rfl
          intro j _
          ring
        rw [hrew]
        ring

/-- **Subcase IIa Exact Completion-of-the-Square Identity (`R-W1pp-r5(a2)` `rank S₀ = 3` Closure).**
When `z = c λ + c₂ v^{(2)} + c₃ v^{(3)}`, the quadratic form `S₀(ξ, ξ)` completes the square
with leading coefficient `(2c - c₂² - c₃²)` matching the negative of the `(t^k u^+)²` coefficient
in Identity `(III)`: if `2c = c₂² + c₃²`, `S₀` drops to rank `≤ 2` (killed by
`rw1ppr5_rank_le2_block_det_zero`); otherwise `t^k u^+ = O(1)` forces `u² = O(1), u³ = O(1)`. -/
theorem rw1ppr5_subcase2a_square_completion (v2 v3 lam c c2 c3 : ℝ) :
    v2 ^ 2 + v3 ^ 2 + 2 * lam * (c * lam + c2 * v2 + c3 * v3) =
    (v2 + c2 * lam) ^ 2 + (v3 + c3 * lam) ^ 2 + (2 * c - c2 ^ 2 - c3 ^ 2) * lam ^ 2 := by
  ring

/-! ### Part 4: Beyond 5 — Witten (1981) Non-Abelian Higher-D KK Dimension Theorem -/

/-- Dimension of the compact special unitary group `SU(n)` (`n² - 1`). -/
def dimSU (n : ℕ) : ℕ := n ^ 2 - 1

/-- Dimension of the compact unitary group `U(n)` (`n²`). -/
def dimU (n : ℕ) : ℕ := n ^ 2

/-- **Witten (1981, *Nucl. Phys. B* 186:412) Minimal Kaluza–Klein Dimension Theorem.**
To realize the Standard Model gauge group `G_SM = SU(3) × SU(2) × U(1)` as isometries of a
compact internal manifold `K_d`:
- Minimal quotients: `CP² = SU(3)/(SU(2)×U(1))` (`dim = 4`), `S² = SU(2)/U(1)` (`dim = 2`),
  `S¹ = U(1)/{1}` (`dim = 1`).
- Minimal internal dimension: `d_min = 4 + 2 + 1 = 7` (matching Witten's `M^{p,q,r}` spaces
  `dim((SU(3)×SU(2)×U(1))/(SU(2)×U(1)×U(1))) = 12 - 5 = 7`).
- Minimal total spacetime dimension: `D_min = 4 + 7 = 11 > 5` (5D `U(1)` KK falls short by
  `6` internal dimensions and `11` gauge generators). -/
theorem witten_1981_kk_minimal_dimension :
    let dimCP2 := dimSU 3 - (dimSU 2 + dimU 1)
    let dimS2 := dimSU 2 - dimU 1
    let dimS1 := dimU 1
    let dMin := dimCP2 + dimS2 + dimS1
    let dWittenMpqr := (dimSU 3 + dimSU 2 + dimU 1) - (dimSU 2 + dimU 1 + dimU 1)
    let DMin := 4 + dMin
    let smGenerators := dimSU 3 + dimSU 2 + dimU 1
    dimCP2 = 4 ∧ dimS2 = 2 ∧ dimS1 = 1 ∧
    dMin = 7 ∧ dWittenMpqr = 7 ∧
    DMin = 11 ∧ 5 < DMin ∧
    DMin - 5 = 6 ∧ smGenerators = 12 ∧ smGenerators - dimU 1 = 11 := by
  decide

end WekkSut.DeepRelativity
