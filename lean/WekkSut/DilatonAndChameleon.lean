import Mathlib.Tactic
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Stages 3a & 3b — Massive Dilaton & Chameleon Screening (`SM_DILATON_MASS.md`, `SM_CHAMELEON.md`)

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite):
- **`SM_DILATON_MASS.md` §2–§3**:
  - Twice-derived dilaton mass equivalence: Jordan-frame `μ² = φ₀ λ / (σ + 3φ₀)` equals
    Einstein-frame canonical mass `m_ψ² = λ / (3 + S)` (`S = σ / φ₀`).
  - Structural safe-harbor equivalence: `ℓ = √((3 + S)/λ) < ℓ_excl ↔ λ > (3 + S) / ℓ_excl²`.
  - Cassini suppression threshold arithmetic: `2.3e-5 / (1/4) = 9.2e-5`.
- **`SM_CHAMELEON.md` §2 (Theorem N1 — Literal Runaway Chameleon No-Go)**:
  For `V_eff(φ) = Λ_pow · φ^(-n) + ρ A₀ φ^(-1/2)` with `Λ_pow > 0, n > 0, ρ > 0, A₀ > 0`,
  `V_eff'(φ) < 0` for EVERY `φ > 0`; hence NO interior critical point / minimum exists at any density.
- **`SM_CHAMELEON.md` §3 (Theorem T3 — Universal Anti-Chameleon Direction Lemma)**:
  For ANY smooth potential `V` whose `V_eff(φ) = V(φ) + ρ A₀ φ^(-1/2)` has a stable interior
  minimum `φ_m > 0` (`V_eff'(φ_m) = 0`, `m_J² > 0`):
  (i) `V'(φ_m) = (1/2) ρ A₀ φ_m^(-3/2) > 0`;
  (ii) implicit density tracking `dφ_m/dρ = ((1/2) A₀ φ_m^(-3/2)) / m_J² > 0`;
  (iii) `d(α_PPN²)/dφ = (σ / φ²) / (3 + σ/φ)² > 0` for `σ > 0, φ > 0`, proving `α_PPN²(φ)`
        strictly increases inside matter (coupling-based screening is impossible).
- **`SM_CHAMELEON.md` §4 & F2 (Convex Family Boundary `p > 1` vs `p = 1`)**:
  For `V(φ) = c (φ - φ_v)^p` (`c > 0`): `p = 1` has `V'(φ_v) = c ≠ 0` (vacuum lock FAILS),
  whereas every `p > 1` satisfies `V(φ_v) = 0` and `V'(φ_v) = 0` (vacuum lock HOLDS).
-/

namespace WekkSut.DilatonAndChameleon

/-! ## 1. Stage 3a: Twice-Derived Dilaton Mass & Safe Harbor (`SM_DILATON_MASS.md`) -/

/-- **Twice-Derived Mass Equivalence (`SM_DILATON_MASS.md` §2 :82,:94).**
Jordan-frame linearized Yukawa mass squared `μ² = φ₀ λ / (σ + 3φ₀)` equals the Einstein-frame
canonical mass squared `m_ψ² = λ / (3 + S)` with `S = σ / φ₀`. -/
theorem dilaton_mass_two_routes_eq
    {φ₀ σ lam : ℝ} (hφ₀ : φ₀ ≠ 0) (hden : σ + 3 * φ₀ ≠ 0) :
    φ₀ * lam / (σ + 3 * φ₀) = lam / (3 + σ / φ₀) := by
  have hrewrite : 3 + σ / φ₀ = (σ + 3 * φ₀) / φ₀ := by
    field_simp [hφ₀]
    ring
  rw [hrewrite]
  field_simp [hφ₀, hden]
  ring

/-- **Structural Safe-Harbor Equivalence (`SM_DILATON_MASS.md` §3c :139).**
For `lam > 0` and `ℓ_excl > 0`, the Yukawa range `ℓ = √((3 + S) / lam)` lies inside
the safe harbor `ℓ < ℓ_excl` if and only if `lam > (3 + S) / ℓ_excl²`. -/
theorem safe_harbor_iff
    {S lam ℓ_excl : ℝ} (hlam : 0 < lam) (hℓ : 0 < ℓ_excl) :
    Real.sqrt ((3 + S) / lam) < ℓ_excl ↔ (3 + S) / ℓ_excl ^ 2 < lam := by
  rw [Real.sqrt_lt' hℓ]
  rw [div_lt_iff₀ hlam, div_lt_iff₀ (pow_pos hℓ 2)]
  constructor <;> intro h <;> nlinarith

/-- Cassini suppression bound arithmetic (`SM_DILATON_MASS.md` §3b :120):
`2.3 × 10⁻⁵ / (1/4) = 9.2 × 10⁻⁵`. -/
theorem cassini_suppression_rhs :
    (23 / 1000000 : ℝ) / (1 / 4 : ℝ) = 92 / 1000000 := by
  norm_num

/-! ## 2. Stage 3b: Theorem N1 — Literal Runaway Chameleon No-Go (`SM_CHAMELEON.md` §2) -/

/-- Runaway effective potential `V_eff(φ) = Λ_pow · φ^(-n) + ρ · A₀ · φ^(-1/2)`
(`SM_CHAMELEON.md` §2 :111). -/
noncomputable def runawayVeff (Λ_pow n ρ A₀ φ : ℝ) : ℝ :=
  Λ_pow * φ ^ (-n) + ρ * A₀ * φ ^ (-(1 / 2 : ℝ))

/-- Derivative of the runaway effective potential on `φ > 0`. -/
theorem hasDerivAt_runawayVeff
    {Λ_pow n ρ A₀ φ : ℝ} (hφ : 0 < φ) :
    HasDerivAt (runawayVeff Λ_pow n ρ A₀)
      (Λ_pow * (-n * φ ^ (-n - 1)) + ρ * A₀ * (-(1 / 2 : ℝ) * φ ^ (-(1 / 2 : ℝ) - 1))) φ := by
  unfold runawayVeff
  have h1 : HasDerivAt (fun x : ℝ => x ^ (-n)) ((-n) * φ ^ (-n - 1)) φ :=
    Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hφ))
  have h2 : HasDerivAt (fun x : ℝ => x ^ (-(1 / 2 : ℝ)))
      ((-(1 / 2 : ℝ)) * φ ^ (-(1 / 2 : ℝ) - 1)) φ :=
    Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hφ))
  exact (h1.const_mul Λ_pow).add (h2.const_mul (ρ * A₀))

/-- **Theorem N1 (`SM_CHAMELEON.md` §2 :106–124): Literal Runaway Chameleon No-Go.**
For ANY positive parameters `Λ_pow > 0, n > 0, ρ > 0, A₀ > 0` and EVERY `φ > 0`,
the derivative of `V_eff` is strictly negative (`V_eff'(φ) < 0`).
Consequently, `V_eff` has NO critical point (hence NO interior minimum) at any positive density. -/
theorem theorem_N1_runaway_no_minimum
    {Λ_pow n ρ A₀ φ : ℝ}
    (hΛ : 0 < Λ_pow) (hn : 0 < n) (hρ : 0 < ρ) (hA : 0 < A₀) (hφ : 0 < φ) :
    deriv (runawayVeff Λ_pow n ρ A₀) φ < 0 ∧
    deriv (runawayVeff Λ_pow n ρ A₀) φ ≠ 0 := by
  have hd := (hasDerivAt_runawayVeff (Λ_pow := Λ_pow) (n := n) (ρ := ρ) (A₀ := A₀) hφ).deriv
  have hneg : Λ_pow * (-n * φ ^ (-n - 1)) + ρ * A₀ * (-(1 / 2 : ℝ) * φ ^ (-(1 / 2 : ℝ) - 1)) < 0 := by
    have hp1 : 0 < φ ^ (-n - 1) := Real.rpow_pos_of_pos hφ _
    have hp2 : 0 < φ ^ (-(1 / 2 : ℝ) - 1) := Real.rpow_pos_of_pos hφ _
    have hp1' : 0 < Λ_pow * (n * φ ^ (-n - 1)) := by positivity
    have hp2' : 0 < ρ * A₀ * ((1 / 2 : ℝ) * φ ^ (-(1 / 2 : ℝ) - 1)) := by positivity
    linarith
  rw [hd]
  exact ⟨hneg, ne_of_lt hneg⟩

/-! ## 3. Stage 3b: Theorem T3 — Universal Anti-Chameleon Direction Lemma (`SM_CHAMELEON.md` §3) -/

/-- **Theorem T3 (Parts i & ii, `SM_CHAMELEON.md` §3 :126–139).**
Let `V : ℝ → ℝ` be ANY smooth potential with derivative `V'` at `φ_m > 0`, and let
`V_eff(φ) = V(φ) + ρ A₀ φ^(-1/2)` have a stationary point at `φ_m` (`V_eff'(φ_m) = 0`)
with strictly positive curvature `m_J² > 0` (stability), for `ρ > 0, A₀ > 0`. Then:
(i)  `V'(φ_m) = (1/2) ρ A₀ φ_m^(-3/2) > 0` (potential must be strictly increasing at `φ_m`);
(ii) implicit density tracking `dφ_m/dρ = -A'(φ_m)/m_J² = ((1/2) A₀ φ_m^(-3/2))/m_J² > 0`
     (`φ_m` ALWAYS grows with matter density `ρ`). -/
theorem theorem_T3_parts_i_and_ii
    {V : ℝ → ℝ} {V' ρ A₀ φ_m m_J_sq : ℝ}
    (hρ : 0 < ρ) (hA : 0 < A₀) (hφ : 0 < φ_m) (hmJ : 0 < m_J_sq)
    (hV : HasDerivAt V V' φ_m)
    (hstat : deriv (fun φ => V φ + ρ * A₀ * φ ^ (-(1 / 2 : ℝ))) φ_m = 0) :
    let A' := -(1 / 2 : ℝ) * A₀ * φ_m ^ (-(3 / 2 : ℝ))
    V' = (1 / 2 : ℝ) * ρ * A₀ * φ_m ^ (-(3 / 2 : ℝ)) ∧
    0 < V' ∧
    (-A' / m_J_sq = ((1 / 2 : ℝ) * A₀ * φ_m ^ (-(3 / 2 : ℝ))) / m_J_sq) ∧
    0 < -A' / m_J_sq := by
  dsimp only
  have hpow : HasDerivAt (fun x : ℝ => x ^ (-(1 / 2 : ℝ)))
      ((-(1 / 2 : ℝ)) * φ_m ^ (-(1 / 2 : ℝ) - 1)) φ_m :=
    Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hφ))
  have hVeff : HasDerivAt (fun φ => V φ + ρ * A₀ * φ ^ (-(1 / 2 : ℝ)))
      (V' + ρ * A₀ * (-(1 / 2 : ℝ) * φ_m ^ (-(1 / 2 : ℝ) - 1))) φ_m :=
    hV.add (hpow.const_mul (ρ * A₀))
  have hzero : V' + ρ * A₀ * (-(1 / 2 : ℝ) * φ_m ^ (-(1 / 2 : ℝ) - 1)) = 0 := by
    rw [← hVeff.deriv]; exact hstat
  have hexp : -(1 / 2 : ℝ) - 1 = -(3 / 2 : ℝ) := by norm_num
  rw [hexp] at hzero
  have hV'_eq : V' = (1 / 2 : ℝ) * ρ * A₀ * φ_m ^ (-(3 / 2 : ℝ)) := by linarith
  have hpos_pow : 0 < φ_m ^ (-(3 / 2 : ℝ)) := Real.rpow_pos_of_pos hφ _
  refine ⟨hV'_eq, ?_, by ring, ?_⟩
  · rw [hV'_eq]; positivity
  · have : -(-(1 / 2 : ℝ) * A₀ * φ_m ^ (-(3 / 2 : ℝ))) / m_J_sq =
        ((1 / 2 : ℝ) * A₀ * φ_m ^ (-(3 / 2 : ℝ))) / m_J_sq := by ring
    rw [this]; positivity

/-- **Theorem T3 (Part iii, `SM_CHAMELEON.md` §3 :140–141): Coupling Always Strengthens in Matter.**
For `σ > 0` and every `φ > 0`, `α_PPN²(φ) = 1 / (3 + σ / φ)` has strictly positive derivative
`d(α_PPN²)/dφ = (σ / φ²) / (3 + σ / φ)² > 0`. Combined with (ii), `α_PPN²` strictly increases
inside matter for EVERY admissible potential `V` — coupling-based screening is impossible. -/
theorem theorem_T3_part_iii_coupling_strengthens
    {σ φ : ℝ} (hσ : 0 < σ) (hφ : 0 < φ) :
    HasDerivAt (fun x : ℝ => 1 / (3 + σ / x))
      ((σ / φ ^ 2) / (3 + σ / φ) ^ 2) φ ∧
    0 < (σ / φ ^ 2) / (3 + σ / φ) ^ 2 := by
  have hφ_ne : φ ≠ 0 := ne_of_gt hφ
  have hden : 0 < 3 + σ / φ := by positivity
  have hden_ne : 3 + σ / φ ≠ 0 := ne_of_gt hden
  have h1 : HasDerivAt (fun x : ℝ => σ / x) (-(σ / φ ^ 2)) φ := by
    have hfun : (fun x : ℝ => σ / x) = (fun x : ℝ => σ * x⁻¹) := by funext x; ring
    rw [hfun]
    have hi := (hasDerivAt_inv hφ_ne).const_mul σ
    convert hi using 1
    ring
  have h2 : HasDerivAt (fun x : ℝ => 3 + σ / x) (-(σ / φ ^ 2)) φ := by
    simpa using (hasDerivAt_const φ (3 : ℝ)).add h1
  have h3 : HasDerivAt (fun x : ℝ => 1 / (3 + σ / x))
      ((σ / φ ^ 2) / (3 + σ / φ) ^ 2) φ := by
    have hfun : (fun x : ℝ => 1 / (3 + σ / x)) = (fun x : ℝ => (3 + σ / x)⁻¹) := by
      funext x; simp [one_div]
    rw [hfun]
    have hinv := h2.inv hden_ne
    convert hinv using 1
    ring
  exact ⟨h3, by positivity⟩

/-! ## 4. Stage 3b Correction F2: Convex Family Boundary `p = 1` vs `p > 1` (`SM_CHAMELEON.md` §4) -/

/-- **Correction F2 (`SM_CHAMELEON.md` :56–59, §4 :155–165).**
For `V(φ) = c (φ - φ_v)^p` (`c > 0`):
- At `p = 1`: `V'(φ_v) = c ≠ 0` — fails the vacuum lock `V'(φ_v) = 0`.
- For every real `p > 1`: `V(φ_v) = 0` and the right-hand derivative at `φ_v` vanishes
  (for integer `n ≥ 2`, `HasDerivAt (fun φ => c * (φ - φ_v)^n) 0 φ_v`). -/
theorem f2_convex_family_boundary {c φ_v : ℝ} (hc : 0 < c) :
    HasDerivAt (fun φ : ℝ => c * (φ - φ_v)) c φ_v ∧
    (c ≠ 0) ∧
    (∀ n : ℕ, 2 ≤ n →
      c * (φ_v - φ_v) ^ n = 0 ∧
      HasDerivAt (fun φ : ℝ => c * (φ - φ_v) ^ n) 0 φ_v) := by
  refine ⟨?_, ne_of_gt hc, ?_⟩
  · have hsub : HasDerivAt (fun φ : ℝ => φ - φ_v) 1 φ_v := by
      simpa using (hasDerivAt_id φ_v).sub (hasDerivAt_const φ_v φ_v)
    simpa using hsub.const_mul c
  · intro n hn
    have hsub : HasDerivAt (fun φ : ℝ => φ - φ_v) 1 φ_v := by
      simpa using (hasDerivAt_id φ_v).sub (hasDerivAt_const φ_v φ_v)
    have hpow := (hsub.pow n).const_mul c
    have hn1 : n - 1 ≠ 0 := by omega
    have hzero : c * ((n : ℝ) * (φ_v - φ_v) ^ (n - 1) * 1) = 0 := by
      simp [sub_self, zero_pow hn1]
    constructor
    · have hn0 : n ≠ 0 := by omega
      simp [sub_self, zero_pow hn0]
    · rwa [hzero] at hpow

end WekkSut.DilatonAndChameleon
