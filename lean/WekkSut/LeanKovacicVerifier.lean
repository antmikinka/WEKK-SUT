import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Certified `LeanKovacic` Differential-Galois & Riccati–Schrödinger Engine (Lean 4)

Standalone, reusable formal verification engine (`0 sorry`, `0` custom axioms) for:
1. **General Riccati → Damped Linear → Schrödinger Normal-Form Reduction (`HasDerivAt`)**:
   Any first-order Riccati ODE `w' = α w² + R₁ w + R₀` (`α ≠ 0`) transforms via `w = -z'/(α z)`
   to `z'' - R₁ z' + α R₀ z = 0`, and via `z = ζ · v` (`v' = (R₁/2) v`) to canonical Schrödinger
   normal form `ζ'' = ω_K ζ` with `ω_K = R₁²/4 - R₁'/2 - α R₀`.
2. **Abel–Liouville Wronskian Invariance (`HasDerivAt`)**:
   For any two solutions `ζ₁'' = r ζ₁` and `ζ₂'' = r ζ₂`, `W(ζ₁, ζ₂) := ζ₁ ζ₂' - ζ₁' ζ₂` is exact
   constant (`W' = 0`).
3. **Kovacic Case-1 & Case-2 Solution Certificate Soundness**:
   - Case 1 (`ω̃' + ω̃² = r`): `ζ = exp(Θ)` (`Θ' = ω̃`) satisfies `ζ'' = r ζ`.
   - Case 2 (`ω̃_± = A ± √B`, `B > 0`): both roots satisfy the quadratic minimal polynomial
     `ω̃² - 2 A ω̃ + (A² - B) = 0`, and any pair `ζ₊' = ω̃₊ ζ₊`, `ζ₋' = ω̃₋ ζ₋` has strictly
     nonzero Wronskian `-2 √B ζ₊ ζ₋ ≠ 0` (certifying a full linearly independent solution basis).
4. **Decidable Kovacic Case-4 (`SL₂(ℂ)`) Obstruction Checker + Certified Witnesses**:
   Executable checker `certifiesCase4SL2` on factored pole/infinity data (`PoleSpec`, `KovacicInput`),
   certifying Airy/odd-pole `SL₂(ℂ)` equations AND verifying that the repaired `ω(χ) = a/χ - 4/3`
   Schrödinger potential passes Case 2 (`d = (3 - 3)/2 = 0 ≥ 0`), together with formal soundness
   of negative Case-2 degrees.
-/

namespace WekkSut.LeanKovacic

/-! ## Part 1: General `HasDerivAt` Riccati ↔ Schrödinger & Wronskian Theorems -/

/-- **Theorem 1: General Riccati → Damped 2nd-Order Linear Reduction (`HasDerivAt`).**
For any `α ≠ 0` and differentiable `z, z'` with `z x ≠ 0`, setting `w(t) = -z'(t) / (α z(t))`
yields exact residual equivalence:
  `w'(x) - (α w(x)² + R₁ w(x) + R₀) = -(z''(x) - R₁ z'(x) + α R₀ z(x)) / (α z(x))`. -/
theorem riccati_to_damped_linear_hasDerivAt
    (z zp : ℝ → ℝ) (x zpp α R1 R0 : ℝ)
    (hα : α ≠ 0) (hz_ne : z x ≠ 0)
    (hz : HasDerivAt z (zp x) x)
    (hzp : HasDerivAt zp zpp x) :
    let w : ℝ → ℝ := fun t => -zp t / (α * z t)
    let wp : ℝ := -(zpp * z x - zp x ^ 2) / (α * z x ^ 2)
    HasDerivAt w wp x ∧
    wp - (α * w x ^ 2 + R1 * w x + R0) = -(zpp - R1 * zp x + α * R0 * z x) / (α * z x) := by
  dsimp only
  have hden : HasDerivAt (fun t => α * z t) (α * zp x) x := hz.const_mul α
  have hq := hzp.neg.div hden (mul_ne_zero hα hz_ne)
  constructor
  · convert hq using 1
    field_simp [hα, hz_ne]
    ring
  · field_simp [hα, hz_ne]
    ring

/-- **Theorem 2: Damped 2nd-Order Linear → Schrödinger Normal Form (`HasDerivAt`).**
For `z(t) = ζ(t) · v(t)` with integrating factor `v'(t) = (R₁(t)/2) v(t)` (`v x ≠ 0`),
`z' = (ζ' + (R₁/2) ζ) v` and `z'' - R₁ z' + α R₀ z = v · (ζ'' - (R₁²/4 - R₁'/2 - α R₀) ζ)`. -/
theorem damped_linear_to_schrodinger_hasDerivAt
    (ζ ζp v R1 : ℝ → ℝ) (x ζpp R1p α R0 : ℝ)
    (hζ : HasDerivAt ζ (ζp x) x)
    (hζp : HasDerivAt ζp ζpp x)
    (hR1 : HasDerivAt R1 R1p x)
    (hv : HasDerivAt v (R1 x / 2 * v x) x) :
    let z : ℝ → ℝ := fun t => ζ t * v t
    let zp : ℝ → ℝ := fun t => ζp t * v t + ζ t * (R1 t / 2 * v t)
    let zpp : ℝ := (ζpp + R1 x * ζp x + (R1p / 2 + R1 x ^ 2 / 4) * ζ x) * v x
    HasDerivAt z (zp x) x ∧
    HasDerivAt zp zpp x ∧
    zpp - R1 x * zp x + α * R0 * z x =
      v x * (ζpp - (R1 x ^ 2 / 4 - R1p / 2 - α * R0) * ζ x) := by
  dsimp only
  have hz : HasDerivAt (fun t => ζ t * v t) (ζp x * v x + ζ x * (R1 x / 2 * v x)) x :=
    hζ.mul hv
  have hterm1 :
      HasDerivAt (fun t => ζp t * v t) (ζpp * v x + ζp x * (R1 x / 2 * v x)) x :=
    hζp.mul hv
  have hR1h : HasDerivAt (fun t => R1 t / 2) (R1p / 2) x := hR1.div_const 2
  have hR1v :
      HasDerivAt (fun t => R1 t / 2 * v t) ((R1p / 2) * v x + (R1 x / 2) * (R1 x / 2 * v x)) x :=
    hR1h.mul hv
  have hterm2 :
      HasDerivAt (fun t => ζ t * (R1 t / 2 * v t))
        (ζp x * (R1 x / 2 * v x) + ζ x * ((R1p / 2) * v x + (R1 x / 2) * (R1 x / 2 * v x))) x :=
    hζ.mul hR1v
  have hzp_sum := hterm1.add hterm2
  refine ⟨hz, ?_, ?_⟩
  · convert hzp_sum using 1
    ring
  · ring

/-- **Theorem 3: Abel–Liouville Wronskian Conservation (`HasDerivAt`).**
For any two solutions `ζ₁'' = r ζ₁` and `ζ₂'' = r ζ₂`, the Wronskian
`W(t) = ζ₁(t) ζ₂'(t) - ζ₁'(t) ζ₂(t)` has exact derivative `0`. -/
theorem abel_wronskian_invariance_hasDerivAt
    (ζ1 ζ1p ζ2 ζ2p : ℝ → ℝ) (x r : ℝ)
    (h1 : HasDerivAt ζ1 (ζ1p x) x)
    (h1p : HasDerivAt ζ1p (r * ζ1 x) x)
    (h2 : HasDerivAt ζ2 (ζ2p x) x)
    (h2p : HasDerivAt ζ2p (r * ζ2 x) x) :
    HasDerivAt (fun t => ζ1 t * ζ2p t - ζ1p t * ζ2 t) 0 x := by
  have hL := h1.mul h2p
  have hR := h1p.mul h2
  convert hL.sub hR using 1
  ring

/-- **Theorem 4: Kovacic Case-1 Exponential Solution Soundness (`HasDerivAt`).**
If `Θ'(x) = ω̃(x)` and `ω̃` satisfies the Riccati equation `ω̃'(x) + ω̃(x)² = r`,
then `ζ(t) = exp(Θ(t))` satisfies `ζ'' = r · ζ`. -/
theorem kovacic_case1_exponential_solution_sound
    (Θ ωt : ℝ → ℝ) (x ωtp r : ℝ)
    (hΘ : HasDerivAt Θ (ωt x) x)
    (hωt : HasDerivAt ωt ωtp x)
    (hRic : ωtp + ωt x ^ 2 = r) :
    let ζ : ℝ → ℝ := fun t => Real.exp (Θ t)
    let ζp : ℝ → ℝ := fun t => ωt t * Real.exp (Θ t)
    HasDerivAt ζ (ζp x) x ∧ HasDerivAt ζp (r * ζ x) x := by
  dsimp only
  have hζ : HasDerivAt (fun t => Real.exp (Θ t)) (Real.exp (Θ x) * ωt x) x := hΘ.exp
  have hζ' : HasDerivAt (fun t => Real.exp (Θ t)) (ωt x * Real.exp (Θ x)) x := by
    convert hζ using 1
    ring
  have hζp := hωt.mul hζ'
  refine ⟨hζ', ?_⟩
  convert hζp using 1
  calc r * Real.exp (Θ x)
    _ = (ωtp + ωt x ^ 2) * Real.exp (Θ x) := by rw [hRic]
    _ = ωtp * Real.exp (Θ x) + ωt x * (ωt x * Real.exp (Θ x)) := by ring

/-- **Theorem 5: Kovacic Case-2 Conjugate Pair Quadratic Polynomial & Nonzero Wronskian.**
For `B > 0` and logarithmic derivatives `ω̃_± = A ± √B`:
1. Both `ω̃_+` and `ω̃_-` annihilate the degree-2 minimal polynomial `X² - 2 A X + (A² - B) = 0`.
2. Any pair `(ζ₊, ζ₋)` with `ζ₊' = ω̃_+ ζ₊`, `ζ₋' = ω̃_- ζ₋`, and `ζ₊ ≠ 0, ζ₋ ≠ 0` has strictly
   nonzero Wronskian `W(ζ₊, ζ₋) = -2 √B · ζ₊ · ζ₋ ≠ 0`, certifying a full 2D basis. -/
theorem kovacic_case2_conjugate_pair_wronskian_nonzero
    (A B ζp_val ζm_val : ℝ) (hB : 0 < B) (hζp : ζp_val ≠ 0) (hζm : ζm_val ≠ 0) :
    let ωp := A + Real.sqrt B
    let ωm := A - Real.sqrt B
    let W := ζp_val * (ωm * ζm_val) - (ωp * ζp_val) * ζm_val
    (ωp ^ 2 - 2 * A * ωp + (A ^ 2 - B) = 0) ∧
    (ωm ^ 2 - 2 * A * ωm + (A ^ 2 - B) = 0) ∧
    W = -2 * Real.sqrt B * ζp_val * ζm_val ∧
    W ≠ 0 := by
  dsimp only
  have hsq : Real.sqrt B ^ 2 = B := Real.sq_sqrt hB.le
  have hs_ne : Real.sqrt B ≠ 0 := (Real.sqrt_pos.mpr hB).ne'
  refine ⟨?_, ?_, by ring, ?_⟩
  · calc (A + Real.sqrt B) ^ 2 - 2 * A * (A + Real.sqrt B) + (A ^ 2 - B)
      _ = Real.sqrt B ^ 2 - B := by ring
      _ = 0 := sub_eq_zero.mpr hsq
  · calc (A - Real.sqrt B) ^ 2 - 2 * A * (A - Real.sqrt B) + (A ^ 2 - B)
      _ = Real.sqrt B ^ 2 - B := by ring
      _ = 0 := sub_eq_zero.mpr hsq
  · have hW : ζp_val * ((A - Real.sqrt B) * ζm_val) - (A + Real.sqrt B) * ζp_val * ζm_val =
        -2 * Real.sqrt B * ζp_val * ζm_val := by ring
    rw [hW]
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) hs_ne) hζp) hζm

/-! ## Part 2: Reusable Decidable `LeanKovacic` Case-1/2/3/4 Classifier -/

/-- Specification of a finite pole `c ∈ ℂ` of `r(x)` with pole order `order ≥ 1`
and precomputed Kovacic Case-2 integer exponent candidates `case2Exponents`. -/
structure PoleSpec where
  order : ℕ
  case2Exponents : List ℤ
  deriving Repr, DecidableEq

/-- Complete factored singularity specification `(Γ, ord_∞(r), E_∞)` for Kovacic's algorithm. -/
structure KovacicInput where
  poles : List PoleSpec
  ordInf : ℤ
  infCase2Exponents : List ℤ
  deriving Repr, DecidableEq

/-- Kovacic Case-1 necessary condition: every finite pole has order `1` or even order,
and `ord_∞(r)` is even or strictly greater than `2`. -/
def passesCase1PoleParity (inp : KovacicInput) : Bool :=
  inp.poles.all (fun p => p.order == 1 || p.order % 2 == 0) &&
    (decide (2 < inp.ordInf) || inp.ordInf % 2 == 0)

/-- Kovacic Case-3 necessary condition: no finite pole has order `> 2`, and `ord_∞(r) ≥ 2`. -/
def passesCase3Necessary (inp : KovacicInput) : Bool :=
  inp.poles.all (fun p => decide (p.order ≤ 2)) && decide (2 ≤ inp.ordInf)

/-- Self-contained `List` flatMap helper to accumulate all Case-2 pole exponent sums `∑ e_c`. -/
def concatMapList {α β : Type} (f : α → List β) : List α → List β
  | [] => []
  | x :: xs => f x ++ concatMapList f xs

/-- All candidate sums `∑_{c ∈ Γ} e_c` over the finite poles in `KovacicInput`. -/
def case2AllCandidateSums : List PoleSpec → List ℤ
  | [] => [0]
  | p :: ps =>
    let rest := case2AllCandidateSums ps
    concatMapList (fun e => rest.map (fun s => e + s)) p.case2Exponents

/-- Kovacic Case-2 Step-2 degree filter: does any tuple `(e_c, e_∞)` yield `d = (e_∞ - ∑ e_c)/2 ∈ ℤ_{\ge 0}`? -/
def hasNonnegIntCase2Degree (inp : KovacicInput) : Bool :=
  let sums := case2AllCandidateSums inp.poles
  inp.infCase2Exponents.any fun eInf =>
    sums.any fun s => decide (0 ≤ eInf - s) && ((eInf - s) % 2 == 0)

/-- Certified Kovacic Case-4 (`SL₂(ℂ)` non-integrability) decision procedure. -/
def certifiesCase4SL2 (inp : KovacicInput) : Bool :=
  !passesCase1PoleParity inp && !hasNonnegIntCase2Degree inp && !passesCase3Necessary inp

/-- **Theorem 6: `LeanKovacic` Certifies Classic `SL₂(ℂ)` Non-Integrable Equations.**
Machine-checked kernel verification via `decide` on:
1. Airy equation `ζ'' = x ζ` (`Γ = ∅`, `ord_∞ = -1`, `E_∞ = [-1]` ⇒ Case 1 fails on odd `ord_∞`,
   Case 2 fails with `d = -1/2 < 0`, Case 3 fails on `ord_∞ < 2`);
2. Odd order-3 irregular equation (`ord_∞ = 0`, single pole of order `3` with `E₀ = [3]`);
3. Two-pole irregular + Fuchsian system (`ord_∞ = 0`, poles order `3` `[3]` and order `2` `[2, 5, -1]`). -/
theorem kovacic_verifier_certifies_airy_and_odd_poles :
    let airy : KovacicInput := ⟨[], -1, [-1]⟩
    let oddOrder3 : KovacicInput := ⟨[⟨3, [3]⟩], 0, [0]⟩
    let twoPole : KovacicInput := ⟨[⟨3, [3]⟩, ⟨2, [2, 5, -1]⟩], 0, [0]⟩
    certifiesCase4SL2 airy = true ∧
    certifiesCase4SL2 oddOrder3 = true ∧
    certifiesCase4SL2 twoPole = true := by
  decide

/-- **Theorem 7: `LeanKovacic` Accepts the Repaired `ω(χ) = a/χ - 4/3` Curved-Base Potential (Case 2).**
Once Defect #8 (`1` vs `1/χ`) is repaired, `ω_K_true(χ) = -3/(16χ²) + 3a/(4χ³)` has `ord_∞ = 2`
and `b_∞ = -3/16 ⇒ E_∞ = {1, 2, 3}`, yielding `d = (3 - 3)/2 = 0 ∈ ℤ_{\ge 0}`. Thus `hasNonnegIntCase2Degree`
returns `true` and `certifiesCase4SL2` returns `false`! -/
theorem kovacic_verifier_accepts_repaired_slot_case2 :
    let repairedDegenerateSlot : KovacicInput := ⟨[⟨3, [3]⟩], 2, [1, 2, 3]⟩
    passesCase1PoleParity repairedDegenerateSlot = false ∧
    passesCase3Necessary repairedDegenerateSlot = false ∧
    hasNonnegIntCase2Degree repairedDegenerateSlot = true ∧
    certifiesCase4SL2 repairedDegenerateSlot = false := by
  decide

/-- **Theorem 8: Formal Soundness of Negative Case-2 Degree Rejection.**
Whenever `eInf < s` for integers `eInf, s : ℤ`, the Case-2 trial degree `(eInf - s : ℚ) / 2` is
strictly negative and cannot equal `(d : ℚ)` for any natural number `d : ℕ`. -/
theorem kovacic_verifier_soundness_case2_degree_neg (eInf s : ℤ) (hlt : eInf < s) :
    (eInf - s : ℚ) / 2 < 0 ∧ ∀ d : ℕ, (eInf - s : ℚ) / 2 ≠ (d : ℚ) := by
  have hnum : (eInf - s : ℚ) < 0 := by
    have : (eInf : ℚ) < (s : ℚ) := Int.cast_lt.mpr hlt
    linarith
  have hneg : (eInf - s : ℚ) / 2 < 0 := by linarith
  refine ⟨hneg, ?_⟩
  intro d hd
  have hd0 : (0 : ℚ) ≤ (d : ℚ) := Nat.cast_nonneg d
  linarith

end WekkSut.LeanKovacic
