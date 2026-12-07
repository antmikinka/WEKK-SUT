import LeanScalarTensor.ConformalFrame
import LeanScalarTensor.DisformalScreening
import LeanScalarTensor.Observables

/-!
# `LeanScalarTensor`: Standalone Formal Verification Library for Scalar–Tensor Gravity (Lean 4)

Standalone formal library (zero `WekkSut` dependencies) verifying:
1. **Conformal Jordan ↔ Einstein Frame (`ConformalFrame.lean`)**: general kinetic ghost-freedom
   `3 (F')² + 2 F K > 0`, exact `HasDerivAt` `A⁴(φ) V(φ) + ρ̂ A(φ)` effective potential,
   Weyl-invariant `V ∝ A⁻⁴` lock, and general conformal anti-screening criterion.
2. **Disformal Metrics & Screening (`DisformalScreening.lean`)**: exact 4×4 Lorentzian disformal
   metric determinant `det(g_mat) = -A⁶ (A² - 2 B X)`, Sherman–Morrison inverse, high-density
   disformal screening `α_eff²(ρ) → 0`, and unitary Horndeski `(α_K, α_B, α_T)` stability &
   ISW-lock gravitational slip `η = 1`.
3. **Universal PPN, DEF, Clock & WEP Observables (`Observables.lean`)**: model-independent
   interlocks (`γ_PPN`, `β_PPN`, `G_eff`, `k_α`, `η_Eotvos`) and exact experimental exclusion
   inversion floors.
-/
