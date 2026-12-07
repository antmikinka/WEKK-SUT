import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Analytic Riccati–Schrödinger Reductions & Liouvillian Soundness (`LeanKovacic`)

Standalone `HasDerivAt` analytic engine (zero `WekkSut` imports) proving:
1. Exact Riccati → damped linear → Schrödinger normal-form transformation and Abel–Liouville
   Wronskian conservation;
2. Unified Case-1 exponential solution soundness and Case-2 conjugate logarithmic-derivative
   minimal polynomial & nonzero Wronskian basis theorem.
-/

namespace LeanKovacic

/-- **Theorem 9 (`LeanKovacic.riccati_schrodinger_equivalence_hasDerivAt`):**
1. General Riccati `w = -z'/(α z)` (`α ≠ 0`, `z x ≠ 0`) ↔ damped linear residual
   `z'' - R₁ z' + α R₀ z = 0`;
2. Integrating factor `z = ζ v` (`v' = (R₁/2) v`) reduces damped linear to Schrödinger normal
   form `ζ'' = (R₁²/4 - R₁'/2 - α R₀) ζ`;
3. Abel–Liouville Wronskian `W(ζ₁, ζ₂) = ζ₁ ζ₂' - ζ₁' ζ₂` is conserved (`W' = 0`). -/
theorem riccati_schrodinger_equivalence_hasDerivAt :
    (∀ (z zp : ℝ → ℝ) (x zpp α R1 R0 : ℝ), α ≠ 0 → z x ≠ 0 →
      HasDerivAt z (zp x) x → HasDerivAt zp zpp x →
      let w : ℝ → ℝ := fun t => -zp t / (α * z t)
      let wp : ℝ := -(zpp * z x - zp x ^ 2) / (α * z x ^ 2)
      HasDerivAt w wp x ∧
      wp - (α * w x ^ 2 + R1 * w x + R0) = -(zpp - R1 * zp x + α * R0 * z x) / (α * z x)) ∧
    (∀ (ζ ζp v R1 : ℝ → ℝ) (x ζpp R1p α R0 : ℝ),
      HasDerivAt ζ (ζp x) x → HasDerivAt ζp ζpp x →
      HasDerivAt R1 R1p x → HasDerivAt v (R1 x / 2 * v x) x →
      let z : ℝ → ℝ := fun t => ζ t * v t
      let zp : ℝ → ℝ := fun t => ζp t * v t + ζ t * (R1 t / 2 * v t)
      let zpp : ℝ := (ζpp + R1 x * ζp x + (R1p / 2 + R1 x ^ 2 / 4) * ζ x) * v x
      HasDerivAt z (zp x) x ∧ HasDerivAt zp zpp x ∧
      zpp - R1 x * zp x + α * R0 * z x =
        v x * (ζpp - (R1 x ^ 2 / 4 - R1p / 2 - α * R0) * ζ x)) ∧
    (∀ (ζ1 ζ1p ζ2 ζ2p : ℝ → ℝ) (x r : ℝ),
      HasDerivAt ζ1 (ζ1p x) x → HasDerivAt ζ1p (r * ζ1 x) x →
      HasDerivAt ζ2 (ζ2p x) x → HasDerivAt ζ2p (r * ζ2 x) x →
      HasDerivAt (fun t => ζ1 t * ζ2p t - ζ1p t * ζ2 t) 0 x) := by
  refine ⟨?_, ?_, ?_⟩
  · intro z zp x zpp α R1 R0 hα hz_ne hz hzp w wp
    have hden : HasDerivAt (fun t => α * z t) (α * zp x) x := hz.const_mul α
    have hq := hzp.neg.div hden (mul_ne_zero hα hz_ne)
    constructor
    · dsimp only [w, wp]
      convert hq using 1
      field_simp [hα, hz_ne]
      ring
    · dsimp only [w, wp]
      field_simp [hα, hz_ne]
      ring
  · intro ζ ζp v R1 x ζpp R1p α R0 hζ hζp hR1 hv z zp zpp
    have hz := hζ.mul hv
    have hterm1 := hζp.mul hv
    have hR1h : HasDerivAt (fun t => R1 t / 2) (R1p / 2) x := hR1.div_const 2
    have hR1v := hR1h.mul hv
    have hterm2 := hζ.mul hR1v
    have hzp_sum := hterm1.add hterm2
    refine ⟨hz, ?_, by ring⟩
    convert hzp_sum using 1
    ring
  · intro ζ1 ζ1p ζ2 ζ2p x r h1 h1p h2 h2p
    convert (h1.mul h2p).sub (h1p.mul h2) using 1
    ring

/-- **Theorem 10 (`LeanKovacic.case1_case2_liouvillian_certificate_sound`):**
1. Case 1: `Θ' = ω̃` and `ω̃' + ω̃² = r` imply `ζ(t) = exp(Θ(t))` satisfies `ζ'' = r ζ`.
2. Case 2: Conjugate logarithmic derivatives `ω_± = A ± √B` (`B > 0`) both solve
   `ω² - 2 A ω + (A² - B) = 0`, and any nonzero solutions `ζ_±' = ω_± ζ_±` have nonvanishing
   Wronskian `-2 √B ζ₊ ζ₋ ≠ 0`. -/
theorem case1_case2_liouvillian_certificate_sound :
    (∀ (Θ ωt : ℝ → ℝ) (x ωtp r : ℝ),
      HasDerivAt Θ (ωt x) x → HasDerivAt ωt ωtp x → ωtp + ωt x ^ 2 = r →
      let ζ : ℝ → ℝ := fun t => Real.exp (Θ t)
      let ζp : ℝ → ℝ := fun t => ωt t * Real.exp (Θ t)
      HasDerivAt ζ (ζp x) x ∧ HasDerivAt ζp (r * ζ x) x) ∧
    (∀ (A B ζp_val ζm_val : ℝ), 0 < B → ζp_val ≠ 0 → ζm_val ≠ 0 →
      let ωp := A + Real.sqrt B
      let ωm := A - Real.sqrt B
      let W := ζp_val * (ωm * ζm_val) - (ωp * ζp_val) * ζm_val
      (ωp ^ 2 - 2 * A * ωp + (A ^ 2 - B) = 0) ∧
      (ωm ^ 2 - 2 * A * ωm + (A ^ 2 - B) = 0) ∧
      W = -2 * Real.sqrt B * ζp_val * ζm_val ∧
      W ≠ 0) := by
  constructor
  · intro Θ ωt x ωtp r hΘ hωt hRic ζ ζp
    have hζ : HasDerivAt (fun t => Real.exp (Θ t)) (ωt x * Real.exp (Θ x)) x := by
      convert hΘ.exp using 1; ring
    have hζp := hωt.mul hζ
    refine ⟨hζ, ?_⟩
    convert hζp using 1
    calc r * Real.exp (Θ x) = (ωtp + ωt x ^ 2) * Real.exp (Θ x) := by rw [hRic]
      _ = ωtp * Real.exp (Θ x) + ωt x * (ωt x * Real.exp (Θ x)) := by ring
  · intro A B ζp_val ζm_val hB hζp hζm ωp ωm W
    have hsq : Real.sqrt B ^ 2 = B := Real.sq_sqrt hB.le
    have hs_ne : Real.sqrt B ≠ 0 := (Real.sqrt_pos.mpr hB).ne'
    refine ⟨?_, ?_, by ring, ?_⟩
    · calc (A + Real.sqrt B) ^ 2 - 2 * A * (A + Real.sqrt B) + (A ^ 2 - B)
          = Real.sqrt B ^ 2 - B := by ring
        _ = 0 := sub_eq_zero.mpr hsq
    · calc (A - Real.sqrt B) ^ 2 - 2 * A * (A - Real.sqrt B) + (A ^ 2 - B)
          = Real.sqrt B ^ 2 - B := by ring
        _ = 0 := sub_eq_zero.mpr hsq
    · dsimp only [W, ωp, ωm]
      have hW : ζp_val * ((A - Real.sqrt B) * ζm_val) - (A + Real.sqrt B) * ζp_val * ζm_val =
          -2 * Real.sqrt B * ζp_val * ζm_val := by ring
      rw [hW]
      exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) hs_ne) hζp) hζm

end LeanKovacic
