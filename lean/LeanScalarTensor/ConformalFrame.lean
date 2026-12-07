import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic

/-!
# General Jordan ↔ Einstein Conformal Frame & `A⁴(φ)` Effective Potentials (`LeanScalarTensor`)

Standalone (`0 sorry`, `0` custom axioms, zero `WekkSut` imports) verification of conformal
scalar–tensor kinetic positivity, exact `HasDerivAt` Einstein-frame matter+potential derivatives,
Weyl-invariant `V ∝ A⁻⁴` potentials, and conformal anti-screening monotonicity.
-/

namespace LeanScalarTensor

/-- **Theorem 1 (`LeanScalarTensor.jordan_to_einstein_kinetic_positivity`):**
Under general conformal frame map `g̃_μν = F(φ) g_μν` (`F > 0`) with Jordan kinetic term
`-(1/2) K(φ) (∂φ)²`, the Einstein-frame kinetic norm `Z_EF = (3/2)(F'/F)² + K/F` is strictly
positive iff `3 (F')² + 2 F K > 0`; for Brans–Dicke `F = φ, K = ω_BD / φ` (`φ > 0`), this
reduces to `ω_BD > -3/2`. -/
theorem jordan_to_einstein_kinetic_positivity (F F' K ω_BD φ : ℝ)
    (hF : 0 < F) (hφ : 0 < φ) :
    ((3 / 2 : ℝ) * (F' / F) ^ 2 + K / F = (3 * F' ^ 2 + 2 * F * K) / (2 * F ^ 2)) ∧
    (0 < (3 / 2 : ℝ) * (F' / F) ^ 2 + K / F ↔ 0 < 3 * F' ^ 2 + 2 * F * K) ∧
    ((3 / 2 : ℝ) * (1 / φ) ^ 2 + (ω_BD / φ) / φ = (3 + 2 * ω_BD) / (2 * φ ^ 2)) ∧
    (0 < (3 + 2 * ω_BD) / (2 * φ ^ 2) ↔ -(3 / 2 : ℝ) < ω_BD) := by
  have hF_ne : F ≠ 0 := ne_of_gt hF
  have hφ_ne : φ ≠ 0 := ne_of_gt hφ
  have hdenF : 0 < 2 * F ^ 2 := by positivity
  have hdenφ : 0 < 2 * φ ^ 2 := by positivity
  have hIdF : (3 / 2 : ℝ) * (F' / F) ^ 2 + K / F = (3 * F' ^ 2 + 2 * F * K) / (2 * F ^ 2) := by
    field_simp [hF_ne]; ring
  have hIdφ : (3 / 2 : ℝ) * (1 / φ) ^ 2 + (ω_BD / φ) / φ = (3 + 2 * ω_BD) / (2 * φ ^ 2) := by
    field_simp [hφ_ne]; ring
  refine ⟨hIdF, ?_, hIdφ, ?_⟩
  · rw [hIdF, div_pos_iff_of_pos_right hdenF]
  · rw [div_pos_iff_of_pos_right hdenφ]
    constructor <;> intro h <;> linarith

/-- **Theorem 2 (`LeanScalarTensor.einstein_A4_effective_potential_hasDerivAt`):**
For any differentiable positive conformal factor `A(φ)` and Jordan potential `V(φ)` coupled to
conserved dust density `ρhat`, the Einstein-frame effective potential `V_eff(φ) = A(φ)⁴ V(φ) + ρhat A(φ)`
retains the mandatory `4 (A'/A) V` conformal-weight derivative term. -/
theorem einstein_A4_effective_potential_hasDerivAt
    (A V : ℝ → ℝ) (φ0 A' V' ρhat : ℝ)
    (hA : HasDerivAt A A' φ0) (hV : HasDerivAt V V' φ0) (hAne : A φ0 ≠ 0) :
    HasDerivAt (fun φ => A φ ^ 4 * V φ + ρhat * A φ)
      (A φ0 ^ 4 * (V' + 4 * (A' / A φ0) * V φ0) + ρhat * A') φ0 := by
  have hA4 : HasDerivAt (fun φ => A φ ^ 4) (4 * A φ0 ^ 3 * A') φ0 := by
    have h := hA.pow 4
    convert h using 1
  have htot := (hA4.mul hV).add (hA.const_mul ρhat)
  convert htot using 1
  field_simp [hAne]
  ring

/-- **Theorem 3 (`LeanScalarTensor.weyl_invariant_potential_exact_lock`):**
The pure Einstein-frame vacuum potential `V_EF(φ) = A(φ)⁴ V(φ)` is flat (`dV_EF/dφ = 0`) at `φ0`
if and only if `A(φ0) V'(φ0) + 4 A'(φ0) V(φ0) = 0` (`V ∝ A⁻⁴`). -/
theorem weyl_invariant_potential_exact_lock
    (A V : ℝ → ℝ) (φ0 A' V' : ℝ)
    (hA : HasDerivAt A A' φ0) (hV : HasDerivAt V V' φ0) (hAne : A φ0 ≠ 0) :
    HasDerivAt (fun φ => A φ ^ 4 * V φ) 0 φ0 ↔ A φ0 * V' + 4 * A' * V φ0 = 0 := by
  have hA4 : HasDerivAt (fun φ => A φ ^ 4) (4 * A φ0 ^ 3 * A') φ0 := by
    have h := hA.pow 4
    convert h using 1
  have hprod : HasDerivAt (fun φ => A φ ^ 4 * V φ)
      (A φ0 ^ 3 * (A φ0 * V' + 4 * A' * V φ0)) φ0 := by
    convert hA4.mul hV using 1
    ring
  constructor
  · intro hzero
    have heq := hzero.unique hprod
    rcases mul_eq_zero.mp heq.symm with hpow | hfac
    · exact False.elim (pow_ne_zero 3 hAne hpow)
    · exact hfac
  · intro hfac
    convert hprod using 1
    rw [hfac, mul_zero]

/-- **Theorem 4 (`LeanScalarTensor.conformal_anti_screening_general_criterion`):**
When the Einstein-frame conformal factor scales as `A² = φ₀/φ` with dilaton normalization
`Z(φ) = 3 + S(φ/φ₀)` (`S > 0`), the squared matter coupling `α_can²(φ) = 1 / (4(3 + S φ/φ₀))` has
strictly negative `φ`-derivative `-S / (4 φ₀ (3 + S φ/φ₀)²) < 0`, driving couplings stronger rather
than weaker as `φ` decreases. -/
theorem conformal_anti_screening_general_criterion (S φ0 φ : ℝ)
    (hS : 0 < S) (hφ0 : 0 < φ0) (hφ : 0 < φ) :
    let αSq : ℝ → ℝ := fun x => 1 / (4 * (3 + S * (x / φ0)))
    HasDerivAt αSq (-S / (4 * φ0 * (3 + S * (φ / φ0)) ^ 2)) φ ∧
    -S / (4 * φ0 * (3 + S * (φ / φ0)) ^ 2) < 0 := by
  dsimp only
  have hφ0_ne : φ0 ≠ 0 := ne_of_gt hφ0
  have hden_pos : 0 < 4 * (3 + S * (φ / φ0)) := by
    have : 0 < S * (φ / φ0) := by positivity
    linarith
  have hden_ne : 4 * (3 + S * (φ / φ0)) ≠ 0 := ne_of_gt hden_pos
  have hdiv : HasDerivAt (fun x : ℝ => x / φ0) (1 / φ0) φ := by
    simpa using (hasDerivAt_id φ).div_const φ0
  have hlin : HasDerivAt (fun x : ℝ => 4 * (3 + S * (x / φ0))) (4 * (S * (1 / φ0))) φ :=
    ((hdiv.const_mul S).const_add 3).const_mul 4
  have hinv := hlin.inv hden_ne
  have hfun : (fun x : ℝ => 1 / (4 * (3 + S * (x / φ0)))) =
      (fun x : ℝ => (4 * (3 + S * (x / φ0)))⁻¹) := by
    ext x; rw [one_div]
  rw [hfun]
  constructor
  · convert hinv using 1
    field_simp [hφ0_ne, hden_ne]
    ring
  · have hpos_den : 0 < 4 * φ0 * (3 + S * (φ / φ0)) ^ 2 := by
      have : 0 < 3 + S * (φ / φ0) := by positivity
      positivity
    exact div_neg_of_neg_of_pos (by linarith) hpos_den

end LeanScalarTensor
