import LeanKovacic.PartialFraction
import LeanKovacic.Exponents
import LeanKovacic.Classifier
import LeanKovacic.Analysis

/-!
# `LeanKovacic`: Standalone Certified Differential-Galois Kovacic Library (Lean 4)

Standalone formal library (zero `WekkSut` dependencies) accepting arbitrary rational potentials
`r(x) ∈ ℚ(x)` in partial-fraction / Laurent representation and performing:
1. Exact rational square-root checking (`ratSqrt?` / `intSqrtOfRat?`) with full soundness and
   completeness proofs;
2. Automatic Laurent expansion at `∞` computing `ord_∞(r)` and `b_∞` directly from finite poles
   and polynomial coefficients;
3. Automatic computation of Kovacic Case-2 and Case-3 (`A₄, S₄, A₅`) integer exponent sets `E_c`
   and `E_∞`, certified equivalent to the full condition over `ℂ`;
4. Decidable Case-1/2/3/4 classifier (`certifiesCase4SL2`, `classifyPotential`) with kernel
   certificates via `decide`;
5. General `HasDerivAt` Riccati → linear → Schrödinger normal-form equivalence, Abel–Liouville
   Wronskian invariance, and Case-1/Case-2 Liouvillian solution soundness.
-/
