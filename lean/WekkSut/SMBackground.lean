import Mathlib.Tactic
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Topology.Algebra.Order.LiminfLimsup

/-!
# S_m Background Maps, Monotonicity, Sign Maps, & FORK-3 (`SM_JORDAN_MINIMAL`, `SM_STAGE6`, `FORK-3`)

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite; zero `S` picks):
- `math/SM_JORDAN_MINIMAL.md` (Stage 6 corrected EF/PPN dictionary)
- `math/SM_STAGE6_VERIFICATION.md` (§1–§2: `γ`, `α_PPN² = 4c α_can²`, `β₀ = -S/(3+S)²`,
  unique peak `-1/12` at `S = 3`, BD decoupling limits, DEF scalarization negative `> -4.3`)
- `math/FORKED-PROCESS-DOCUMENT-FORK-3-S-AXIS.md` (DP-1 through DP-4: all five background maps,
  global monotonicity, exact sign maps, algebraic interlocks, exact Cassini edge integer `86953`,
  and all 8 sealed landmark rows).

**Naming guard (`SM_STAGE6_VERIFICATION.md` :86–88)**: `beta0Bg` is **DEF `β₀`**, NOT PPN `β`.
-/

namespace WekkSut.SMBackground

open Filter Topology

/-- PPN parameter `γ(S) = (2 + S) / (4 + S)` (`SM_STAGE6_VERIFICATION.md` :37). -/
noncomputable def gammaPPN (S : ℝ) : ℝ := (2 + S) / (4 + S)

/-- Canonical Einstein-frame coupling squared `α_can²(S) = 1 / (4(3 + S))` (`SM_JM` :190). -/
noncomputable def alphaCanSq (S : ℝ) : ℝ := 1 / (4 * (3 + S))

/-- PPN-convention coupling squared `α_PPN²(S) = 4c · α_can²(S) = 1 / (3 + S)` at `c = 1`
(`SM_STAGE6_VERIFICATION.md` :36). -/
noncomputable def alphaPPNSq (S : ℝ) : ℝ := 1 / (3 + S)

/-- Effective gravitational constant factor `G_eff · 16π = (4 + S) / (3 + S)` (`SM_JM` :200). -/
noncomputable def gEff16Pi (S : ℝ) : ℝ := (4 + S) / (3 + S)

/-- Effective Brans–Dicke parameter `ω_eff(S) = S / 2` (`SM_STAGE6_VERIFICATION.md` :39). -/
noncomputable def omegaEff (S : ℝ) : ℝ := S / 2

/-- Background DEF `β₀` on the `σ = const` channel: `β₀(bg)(S) = -S / (3 + S)²`
(`SM_STAGE6_VERIFICATION.md` :63,:75). NOT PPN `β`. -/
noncomputable def beta0Bg (S : ℝ) : ℝ := -S / (3 + S) ^ 2

/-! ## 1. Bridge & Structural Algebraic Interlocks (FORK-3 DP-3 & DP-4) -/

/-- Stage 6 bridge (`c = 1`): `α_PPN² = 4 * α_can²`. -/
theorem alpha_ppn_bridge (S : ℝ) (hS : 3 + S ≠ 0) :
    alphaPPNSq S = 4 * alphaCanSq S := by
  unfold alphaPPNSq alphaCanSq
  field_simp [hS]

/-- Deficit form: `γ(S) - 1 = -2 / (4 + S)` (`SM_STAGE6_VERIFICATION.md` :37). -/
theorem gammaPPN_sub_one (S : ℝ) (h4 : 4 + S ≠ 0) :
    gammaPPN S - 1 = -2 / (4 + S) := by
  unfold gammaPPN
  field_simp [h4]
  ring

/-- Interlock 1 (FORK-3 DP-3): `G_eff · 16π = 1 + α_PPN²` identically on `S ≠ -3`. -/
theorem gEff16Pi_eq_one_add_alphaPPNSq (S : ℝ) (h3 : 3 + S ≠ 0) :
    gEff16Pi S = 1 + alphaPPNSq S := by
  unfold gEff16Pi alphaPPNSq
  field_simp [h3]
  ring

/-- Interlock 2 (Möbius, FORK-3 DP-3): `γ = (1 - α_PPN²) / (1 + α_PPN²)`. -/
theorem gammaPPN_mobius_alphaPPNSq (S : ℝ) (h3 : 3 + S ≠ 0) (h4 : 4 + S ≠ 0) :
    gammaPPN S = (1 - alphaPPNSq S) / (1 + alphaPPNSq S) := by
  unfold gammaPPN alphaPPNSq
  have h1 : 1 + 1 / (3 + S) = (4 + S) / (3 + S) := by field_simp [h3]; ring
  have h2 : 1 - 1 / (3 + S) = (2 + S) / (3 + S) := by field_simp [h3]; ring
  rw [h1, h2]
  field_simp [h3, h4]

/-- Interlock 3 (FORK-3 DP-4): all five background maps algebraically interlocked with `β₀(bg)`. -/
theorem beta0Bg_interlocks (S : ℝ) (h3 : 3 + S ≠ 0) (h4 : 4 + S ≠ 0) :
    beta0Bg S = -S * (alphaPPNSq S) ^ 2 ∧
    beta0Bg S = -2 * omegaEff S * (alphaPPNSq S) ^ 2 ∧
    beta0Bg S = -S * (gEff16Pi S - 1) ^ 2 ∧
    beta0Bg S = -2 * (2 * gammaPPN S - 1) * (1 - gammaPPN S) / (1 + gammaPPN S) ^ 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold beta0Bg alphaPPNSq; field_simp [h3]
  · unfold beta0Bg omegaEff alphaPPNSq; field_simp [h3]; ring
  · rw [gEff16Pi_eq_one_add_alphaPPNSq S h3]
    unfold beta0Bg alphaPPNSq; field_simp [h3]
  · unfold beta0Bg gammaPPN
    have h1g : 1 + (2 + S) / (4 + S) = (6 + 2 * S) / (4 + S) := by field_simp [h4]; ring
    have h6 : 6 + 2 * S ≠ 0 := by
      intro h; apply h3; linarith
    rw [h1g]
    field_simp [h3, h4, h6]
    ring

/-! ## 2. Global Monotonicity, Ranges, and Exact Sign Maps on `S > -3` (FORK-3 DP-3) -/

/-- `γ(S)` is strictly increasing on `(-3, ∞)` and maps into `(-1, 1)`. -/
theorem gammaPPN_strictMono_and_bounds :
    (∀ {S₁ S₂ : ℝ}, -3 < S₁ → S₁ < S₂ → gammaPPN S₁ < gammaPPN S₂) ∧
    (∀ {S : ℝ}, -3 < S → -1 < gammaPPN S ∧ gammaPPN S < 1) := by
  constructor
  · intro S₁ S₂ h1 h12
    have h41 : 0 < 4 + S₁ := by linarith
    have h42 : 0 < 4 + S₂ := by linarith
    unfold gammaPPN
    rw [div_lt_div_iff₀ h41 h42]
    nlinarith
  · intro S hS
    have h4 : 0 < 4 + S := by linarith
    unfold gammaPPN
    constructor
    · rw [lt_div_iff₀ h4]; linarith
    · rw [div_lt_iff₀ h4]; linarith

/-- Exact sign map of `γ(S)` and `α_PPN²(S) - 1` on `S > -3`:
`γ(S) < 0 ↔ α_PPN²(S) > 1 ↔ S < -2` (R-III hinge sign flip at `S = -2`). -/
theorem gammaPPN_neg_iff_alpha_gt_one {S : ℝ} (hS : -3 < S) :
    (gammaPPN S < 0 ↔ S < -2) ∧ (1 < alphaPPNSq S ↔ S < -2) := by
  have h3 : 0 < 3 + S := by linarith
  have h4 : 0 < 4 + S := by linarith
  unfold gammaPPN alphaPPNSq
  constructor
  · rw [div_lt_iff₀ h4]; simp; constructor <;> intro h <;> linarith
  · rw [lt_div_iff₀ h3]; constructor <;> intro h <;> linarith

/-- `α_PPN²(S)` is strictly decreasing and strictly positive on `(-3, ∞)`. -/
theorem alphaPPNSq_strictAnti_and_pos :
    (∀ {S₁ S₂ : ℝ}, -3 < S₁ → S₁ < S₂ → alphaPPNSq S₂ < alphaPPNSq S₁) ∧
    (∀ {S : ℝ}, -3 < S → 0 < alphaPPNSq S) := by
  constructor
  · intro S₁ S₂ h1 h12
    have h31 : 0 < 3 + S₁ := by linarith
    have h32 : 0 < 3 + S₂ := by linarith
    unfold alphaPPNSq
    rw [div_lt_div_iff₀ h32 h31]
    linarith
  · intro S hS
    unfold alphaPPNSq
    have h3 : 0 < 3 + S := by linarith
    positivity

/-- `G_eff · 16π` is strictly decreasing and strictly greater than `1` on `(-3, ∞)`. -/
theorem gEff16Pi_strictAnti_and_gt_one :
    (∀ {S₁ S₂ : ℝ}, -3 < S₁ → S₁ < S₂ → gEff16Pi S₂ < gEff16Pi S₁) ∧
    (∀ {S : ℝ}, -3 < S → 1 < gEff16Pi S) := by
  constructor
  · intro S₁ S₂ h1 h12
    rw [gEff16Pi_eq_one_add_alphaPPNSq S₁ (by linarith),
        gEff16Pi_eq_one_add_alphaPPNSq S₂ (by linarith)]
    linarith [alphaPPNSq_strictAnti_and_pos.1 h1 h12]
  · intro S hS
    rw [gEff16Pi_eq_one_add_alphaPPNSq S (by linarith)]
    linarith [alphaPPNSq_strictAnti_and_pos.2 hS]

/-! ## 3. Calculus, Global Minimum, Decoupling, & DEF Scalarization No-Go (`SM_STAGE6` §2, FORK-3 DP-4) -/

/-- First derivative of `β₀(bg)` (`SM_STAGE6_VERIFICATION.md` :80):
`d/dS [-S / (3 + S)²] = (S - 3) / (3 + S)³` for all `S ≠ -3`. -/
theorem hasDerivAt_beta0Bg (S : ℝ) (h3 : 3 + S ≠ 0) :
    HasDerivAt beta0Bg ((S - 3) / (3 + S) ^ 3) S := by
  unfold beta0Bg
  have hnum : HasDerivAt (fun x : ℝ => -x) (-1) S := (hasDerivAt_id S).neg
  have hden1 : HasDerivAt (fun x : ℝ => 3 + x) 1 S := by
    simpa using (hasDerivAt_const S (3 : ℝ)).add (hasDerivAt_id S)
  have hden : HasDerivAt (fun x : ℝ => (3 + x) ^ 2) (2 * (3 + S) ^ (2 - 1) * 1) S :=
    hden1.pow 2
  have hq := hnum.div hden (pow_ne_zero 2 h3)
  convert hq using 1
  field_simp [h3]
  ring

/-- Second derivative of `β₀(bg)` (FORK-3 DP-4, inflection at `S = 6`):
`d/dS [(S - 3) / (3 + S)³] = 2(6 - S) / (3 + S)⁴` for all `S ≠ -3`. -/
theorem hasDerivAt_beta0Bg_deriv (S : ℝ) (h3 : 3 + S ≠ 0) :
    HasDerivAt (fun x : ℝ => (x - 3) / (3 + x) ^ 3) (2 * (6 - S) / (3 + S) ^ 4) S := by
  have hnum : HasDerivAt (fun x : ℝ => x - 3) 1 S := by
    simpa using (hasDerivAt_id S).sub (hasDerivAt_const S (3 : ℝ))
  have hden1 : HasDerivAt (fun x : ℝ => 3 + x) 1 S := by
    simpa using (hasDerivAt_const S (3 : ℝ)).add (hasDerivAt_id S)
  have hden : HasDerivAt (fun x : ℝ => (3 + x) ^ 3) (3 * (3 + S) ^ (3 - 1) * 1) S :=
    hden1.pow 3
  have hq := hnum.div hden (pow_ne_zero 3 h3)
  convert hq using 1
  field_simp [h3]
  ring

/-- Exact completion-of-the-square identity for the global minimum of `β₀(bg)` at `S = 3`. -/
theorem beta0Bg_add_one_twelfth (S : ℝ) (h3 : 3 + S ≠ 0) :
    beta0Bg S + 1 / 12 = (S - 3) ^ 2 / (12 * (3 + S) ^ 2) := by
  unfold beta0Bg
  field_simp [h3]
  ring

/-- **Global Minimum & Unique Stationary Point (`SM_STAGE6` :80, FORK-3 DP-4).**
For every `S > -3`, `β₀(bg)(S) ≥ -1/12`, with equality if and only if `S = 3`. -/
theorem beta0Bg_ge_neg_one_twelfth {S : ℝ} (hS : -3 < S) :
    -1 / 12 ≤ beta0Bg S ∧ (beta0Bg S = -1 / 12 ↔ S = 3) := by
  have h3 : 3 + S ≠ 0 := by linarith
  have hid := beta0Bg_add_one_twelfth S h3
  have hnonneg : 0 ≤ (S - 3) ^ 2 / (12 * (3 + S) ^ 2) := by positivity
  constructor
  · linarith
  · constructor
    · intro heq
      have h0 : (S - 3) ^ 2 / (12 * (3 + S) ^ 2) = 0 := by linarith
      have hden : 12 * (3 + S) ^ 2 ≠ 0 := by positivity
      have hsq : (S - 3) ^ 2 = 0 := (div_eq_zero_iff.mp h0).resolve_right hden
      have : S - 3 = 0 := pow_eq_zero hsq
      linarith
    · intro hEq3
      subst hEq3
      unfold beta0Bg
      norm_num

/-- **DEF Spontaneous Scalarization No-Go (`SM_STAGE6_VERIFICATION.md` :81–84, FORK-3 DP-4).**
For every admissible `S > -3`, `β₀(bg)(S) ≥ -1/12 > -4.3`: the minimal `S_m` branch can NEVER
reach the Damour–Esposito-Farèse spontaneous scalarization threshold `β₀ ≲ -4.3`. -/
theorem def_scalarization_unreachable {S : ℝ} (hS : -3 < S) :
    (-43 / 10 : ℝ) < beta0Bg S := by
  have hmin := (beta0Bg_ge_neg_one_twelfth hS).1
  linarith

/-- Exact sign map of `β₀(bg)` on `S > -3`: exact mirror of `ω_eff = S/2`. -/
theorem beta0Bg_sign_map {S : ℝ} (hS : -3 < S) :
    (beta0Bg S < 0 ↔ 0 < S) ∧
    (beta0Bg S = 0 ↔ S = 0) ∧
    (0 < beta0Bg S ↔ S < 0) := by
  have h3pos : 0 < 3 + S := by linarith
  have hden : 0 < (3 + S) ^ 2 := by positivity
  unfold beta0Bg
  refine ⟨?_, ?_, ?_⟩
  · rw [div_lt_iff₀ hden]; simp
  · rw [div_eq_zero_iff]; simp [ne_of_gt hden]
  · rw [lt_div_iff₀ hden]; simp

/-- **BD Decoupling Limit (`SM_STAGE6` :78–79): `β₀(bg)(S) → 0` as `S → +∞`.** -/
theorem beta0Bg_tendsto_zero_atTop : Tendsto beta0Bg atTop (nhds 0) := by
  have h1 : Tendsto (fun S : ℝ => (-1 : ℝ) / S) atTop (nhds 0) := by
    simpa using tendsto_const_nhds.div_atTop tendsto_id
  have h2 : Tendsto (fun _ : ℝ => (0 : ℝ)) atTop (nhds 0) := tendsto_const_nhds
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' h1 h2 ?_ ?_
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with S hS
    unfold beta0Bg
    have h3 : 0 < (3 + S) ^ 2 := by positivity
    rw [div_le_div_iff₀ hS h3]
    nlinarith
  · filter_upwards [eventually_gt_atTop (0 : ℝ)] with S hS
    unfold beta0Bg
    have h3 : 0 < (3 + S) ^ 2 := by positivity
    rw [div_le_iff₀ h3]
    linarith

/-! ## 4. Exact Cassini Edge Integer (`S = 86953`) & All 8 Sealed Landmark Rows -/

/-- **Exact Cassini Survival Edge (`SM_STAGE6` :39, `SM_JORDAN_MINIMAL` :240–246).**
The Cassini 1σ bound `|γ - 1| = 2 / (4 + S) ≤ 2.3 × 10⁻⁵ = 23 / 1000000` is satisfied at the
exact integer `S = 86953` (`2 / 86957 < 23 / 1000000`) and FAILS at `S = 86952`
(`2 / 86956 > 23 / 1000000`). Thus `86953` is the exact minimal integer survival threshold. -/
theorem cassini_edge_exact_integer :
    (1 - gammaPPN 86953 < (23 / 1000000 : ℝ)) ∧
    ((23 / 1000000 : ℝ) < 1 - gammaPPN 86952) := by
  unfold gammaPPN
  norm_num

/-- Face-value `S = 1` Cassini violation ratio: `|γ(1) - 1| / (2.3 × 10⁻⁵) = 400000 / 23 > 17391`. -/
theorem cassini_s1_violation_gt_17391 :
    (17391 : ℝ) < (1 - gammaPPN 1) / (23 / 1000000 : ℝ) ∧
    (1 - gammaPPN 1) / (23 / 1000000 : ℝ) < (17392 : ℝ) := by
  unfold gammaPPN
  norm_num

/-- **All 8 Sealed Landmark Rows (`FORK-3` DP-1/DP-4, `GU_C1_DECISION_SHEET` §5 :161–171).** -/
theorem sealed_landmark_rows :
    -- W1: S = -8/3
    (gammaPPN (-8 / 3) = -1 / 2 ∧ alphaPPNSq (-8 / 3) = 3 ∧
      omegaEff (-8 / 3) = -4 / 3 ∧ beta0Bg (-8 / 3) = 24) ∧
    -- M1: S = -5/2
    (gammaPPN (-5 / 2) = -1 / 3 ∧ alphaPPNSq (-5 / 2) = 2 ∧
      omegaEff (-5 / 2) = -5 / 4 ∧ beta0Bg (-5 / 2) = 10) ∧
    -- W2: S = -9/4
    (gammaPPN (-9 / 4) = -1 / 7 ∧ alphaPPNSq (-9 / 4) = 4 / 3 ∧
      omegaEff (-9 / 4) = -9 / 8 ∧ beta0Bg (-9 / 4) = 4) ∧
    -- M2: S = -15/8
    (gammaPPN (-15 / 8) = 1 / 17 ∧ alphaPPNSq (-15 / 8) = 8 / 9 ∧
      omegaEff (-15 / 8) = -15 / 16 ∧ beta0Bg (-15 / 8) = 40 / 27) ∧
    -- S = 0
    (gammaPPN 0 = 1 / 2 ∧ alphaPPNSq 0 = 1 / 3 ∧
      omegaEff 0 = 0 ∧ beta0Bg 0 = 0) ∧
    -- S = 1 (golden / face-value)
    (gammaPPN 1 = 3 / 5 ∧ alphaPPNSq 1 = 1 / 4 ∧
      omegaEff 1 = 1 / 2 ∧ beta0Bg 1 = -1 / 16) ∧
    -- S = 3 (DEF-β₀ stationary peak)
    (gammaPPN 3 = 5 / 7 ∧ alphaPPNSq 3 = 1 / 6 ∧
      omegaEff 3 = 3 / 2 ∧ beta0Bg 3 = -1 / 12) ∧
    -- E: S = 86953 (CITED Cassini edge)
    (gammaPPN 86953 = 86955 / 86957 ∧ alphaPPNSq 86953 = 1 / 86956 ∧
      omegaEff 86953 = 86953 / 2 ∧ beta0Bg 86953 = -86953 / 86956 ^ 2) := by
  unfold gammaPPN alphaPPNSq omegaEff beta0Bg
  norm_num

end WekkSut.SMBackground
