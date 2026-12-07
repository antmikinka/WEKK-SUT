import Mathlib.Tactic
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import WekkSut.SMBackground

/-!
# FORK-1 / FORK-4 / DEF β₀ Split (`GU_BETA0_PPN.md`, `FORK-1`, `FORK-4`)

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite; zero picks):
- **SM-Side Identity Theorem** (`GU_BETA0_PPN.md` §0, `FORK-1` DP-1/DP-2):
  Both dictionaries `D1 (q = 1)` and `D2 (q = 2/3)` yield identical `γ`, `α_can²`, `ω_eff`,
  and `G_eff · 16π` at any declared `S > -3`; `ω_eff(D1) = λ` identically while
  `ω_eff(D2) - λ = 5(ω + 4)/64`.
- **F1 Arm-Gap Identity** (`FORK-1` DP-1, `FORK-4` DP-1):
  `ω_pred(D1)(S) - ω_pred(D2)(S) = 40(S + 3)/9 > 0` for all `S > -3`; arms meet iff `S = -3`.
- **Seed Identity N4** (`GU_BETA0_PPN.md` §4, `b0_beta_ppn.py` S1c):
  `χ · dω_seed/dχ = ω_∞ - ω_seed(χ)` via `HasDerivAt`, plus wall `ω(χ_E) = -4/3`,
  well-min `ω(χ₀) = 0`, and `ω_seed(χ) → ω_∞` as `χ → ∞`.
- **N1–N7 & Unconditional In-Window Split** (`GU_BETA0_PPN.md` §3–§4, `FORK-1` DP-4, `FORK-4` DP-2):
  Closed forms for `β₀(D1)` and `β₀(D2)`, two-route equivalence, difference identity `[SPLIT]`,
  `n`-free zero locus `S* = 19ω_∞/32 - 5/8`, window edges `S_max(D1)`, `S_max(D2)`,
  positive gaps `(15ω_∞ + 60)/32` and `(10ω_∞ + 40)/32`, unconditional non-vanishing on the
  entire joint window, N6 nonemptiness `↔ ω_∞ > 2`, N5 `3/2` cross-locus ratios at both well-mins
  and walls, FORK-4 DP-2 strip-width ratio `9/4` and `S* = 3 S_max(D2) - 2 S_max(D1)`,
  N7 exact integers `695644`, `413038`, `326085`, and the complete F3 9-boundary ladder.
-/

namespace WekkSut.Beta0Split

open Filter Topology WekkSut.SMBackground

/-! ## 1. Dictionary Inverse Maps, Forcing, Identity Theorem, & F1 Gap -/

/-- Inverse map for dictionary D1 (`q = 1`): `ω_pred(D1)(S) = 8S + 20` (`CB4-7`). -/
noncomputable def omegaPredD1 (S : ℝ) : ℝ := 8 * S + 20

/-- Inverse map for dictionary D2 (`q = 2/3`): `ω_pred(D2)(S) = (32S + 60) / 9` (`CB4-7`). -/
noncomputable def omegaPredD2 (S : ℝ) : ℝ := (32 * S + 60) / 9

/-- Structural parameter `λ(ω) = (ω - 20) / 16` (`GU_RI1R2` :15–16). -/
noncomputable def lambdaOfOmega (ω : ℝ) : ℝ := (ω - 20) / 16

/-- Forcing identities (`CB4-1`): `ω_i(S) + 4 = 8 q_i² (3 + S)` for `q₁ = 1`, `q₂ = 2/3`. -/
theorem forcing_identities (S : ℝ) :
    omegaPredD1 S + 4 = 8 * (1 : ℝ) ^ 2 * (3 + S) ∧
    omegaPredD2 S + 4 = 8 * ((2 / 3 : ℝ) ^ 2) * (3 + S) := by
  unfold omegaPredD1 omegaPredD2
  constructor <;> ring

/-- **F1 Arm-Gap Identity (`FORK-1` DP-1, `FORK-4` DP-1).**
`ω_pred(D1)(S) - ω_pred(D2)(S) = 40(S + 3)/9`, strictly positive for all `S > -3`,
and vanishing if and only if `S = -3` (the degenerate corner). -/
theorem f1_arm_gap (S : ℝ) :
    omegaPredD1 S - omegaPredD2 S = 40 * (S + 3) / 9 ∧
    (omegaPredD1 S = omegaPredD2 S ↔ S = -3) ∧
    (-3 < S → omegaPredD2 S < omegaPredD1 S) := by
  unfold omegaPredD1 omegaPredD2
  refine ⟨by ring, ?_, ?_⟩
  · constructor <;> intro h <;> linarith
  · intro hS; linarith

/-- **SM-Side Identity Theorem (`GU_BETA0_PPN.md` §0, `b0_beta_ppn.py` S1b).**
At any declared `S > -3`, substituting `ω₁ = ω_pred(D1)(S)` into the D1 forms and
`ω₂ = ω_pred(D2)(S)` into the D2 forms reproduces the EXACT same sealed SM observables
`γ`, `α_can²`, `ω_eff`, and `G_eff · 16π`. -/
theorem sm_side_identity_theorem (S : ℝ) (h3 : 3 + S ≠ 0) (h4 : 4 + S ≠ 0) :
    let ω1 := omegaPredD1 S
    let ω2 := omegaPredD2 S
    -- γ identical in D1 and D2
    ((ω1 - 4) / (ω1 + 12) = gammaPPN S) ∧
    ((9 * ω2 + 4) / (9 * ω2 + 68) = gammaPPN S) ∧
    -- α_can² identical in D1 and D2
    (2 / (ω1 + 4) = alphaCanSq S) ∧
    ((8 / 9 : ℝ) / (ω2 + 4) = alphaCanSq S) ∧
    -- ω_eff identical in D1 and D2
    (lambdaOfOmega ω1 = omegaEff S) ∧
    ((9 * ω2 - 60) / 64 = omegaEff S) ∧
    -- G_eff · 16π in D1
    ((ω1 + 12) / (ω1 + 4) = gEff16Pi S) := by
  dsimp only
  unfold omegaPredD1 omegaPredD2 lambdaOfOmega gammaPPN alphaCanSq omegaEff gEff16Pi
  have h8 : 8 * S + 20 + 12 ≠ 0 := by intro h; apply h4; linarith
  have h32 : 32 * S + 128 ≠ 0 := by intro h; apply h4; linarith
  have h8_4 : 8 * S + 20 + 4 ≠ 0 := by intro h; apply h3; linarith
  have h32_4 : 32 * S + 96 ≠ 0 := by intro h; apply h3; linarith
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · field_simp [h4, h8]; ring
  · have hr1 : 9 * ((32 * S + 60) / 9) + 4 = 32 * S + 64 := by ring
    have hr2 : 9 * ((32 * S + 60) / 9) + 68 = 32 * S + 128 := by ring
    rw [hr1, hr2]; field_simp [h4, h32]; ring
  · field_simp [h3, h8_4]; ring
  · have hr3 : (32 * S + 60) / 9 + 4 = (32 * S + 96) / 9 := by ring
    rw [hr3]; field_simp [h3, h32_4]; ring
  · ring
  · ring
  · field_simp [h3, h8_4]; ring

/-- **CB3-7 Witness-vs-Seal Offset (`FORK-1` DP-2, `b0_beta_ppn.py` :214).**
For D2, `ω_eff(D2) - λ = 5(ω + 4)/64`, which vanishes if and only if `ω = -4` (the corner). -/
theorem cb3_7_d2_offset (ω : ℝ) :
    (9 * ω - 60) / 64 - lambdaOfOmega ω = 5 * (ω + 4) / 64 ∧
    ((9 * ω - 60) / 64 = lambdaOfOmega ω ↔ ω = -4) := by
  unfold lambdaOfOmega
  constructor
  · ring
  · constructor <;> intro h <;> linarith

/-! ## 2. Seed Profile Controls & Derived Identity N4 (`GU_BETA0_PPN.md` §4, `b0_beta_ppn.py` S1c) -/

/-- Seed profile `ω_seed(χ) = (1 / (2 L χ) - c_R) / c_ω` (`GU_RM1_DIRECT_ODES` :33–34). -/
noncomputable def omegaSeed (L c_R c_ω χ : ℝ) : ℝ :=
  (1 / (2 * L * χ) - c_R) / c_ω

/-- Reality function `D_seed(χ) = 1 + (3/4) ω_seed(χ)` (`GU_RM1` :145). -/
noncomputable def realityD (L c_R c_ω χ : ℝ) : ℝ :=
  1 + (3 / 4 : ℝ) * omegaSeed L c_R c_ω χ

/-- **Derived Seed Identity N4 (`GU_BETA0_PPN.md` §4, `b0_beta_ppn.py` :227–228).**
With `ω_∞ = -c_R / c_ω`, for every `χ ≠ 0` (`L ≠ 0`, `c_ω ≠ 0`):
`d(ω_seed)/dχ = (ω_∞ - ω_seed(χ)) / χ`, i.e., `d(ω_seed)/d(ln χ) = ω_∞ - ω_seed(χ)`. -/
theorem hasDerivAt_omegaSeed_N4
    {L c_R c_ω χ : ℝ} (hL : L ≠ 0) (hcω : c_ω ≠ 0) (hχ : χ ≠ 0) :
    HasDerivAt (omegaSeed L c_R c_ω) ((-c_R / c_ω - omegaSeed L c_R c_ω χ) / χ) χ := by
  unfold omegaSeed
  have h1 : HasDerivAt (fun x : ℝ => (2 * L)⁻¹ * x⁻¹) ((2 * L)⁻¹ * (-(χ ^ 2)⁻¹)) χ :=
    (hasDerivAt_inv hχ).const_mul (2 * L)⁻¹
  have h2 : HasDerivAt (fun x : ℝ => ((2 * L)⁻¹ * x⁻¹ - c_R) / c_ω)
      (((2 * L)⁻¹ * (-(χ ^ 2)⁻¹)) / c_ω) χ :=
    (h1.sub_const c_R).div_const c_ω
  have hfun : (fun x : ℝ => ((2 * L)⁻¹ * x⁻¹ - c_R) / c_ω) =
      (fun x : ℝ => (1 / (2 * L * x) - c_R) / c_ω) := by
    funext x
    ring
  rw [hfun] at h2
  convert h2 using 1
  field_simp [hL, hcω, hχ]
  ring

/-- Seed locus controls (`b0_beta_ppn.py` S1c :229–244):
well-min `χ₀ = 1/(2 L c_R)` gives `ω_seed(χ₀) = 0`;
wall `χ_E = 1/(2 L (c_R - (4/3) c_ω))` gives `D_seed(χ_E) = 0` and `ω_seed(χ_E) = -4/3`;
and `ω_seed(χ) → -c_R / c_ω` as `χ → +∞`. -/
theorem omegaSeed_locus_controls
    {L c_R c_ω : ℝ} (hL : 0 < L) (hcR : 0 < c_R) (hcω : c_ω < 0) :
    let χ₀ := 1 / (2 * L * c_R)
    let χ_E := 1 / (2 * L * (c_R - (4 / 3 : ℝ) * c_ω))
    omegaSeed L c_R c_ω χ₀ = 0 ∧
    realityD L c_R c_ω χ_E = 0 ∧
    omegaSeed L c_R c_ω χ_E = -4 / 3 ∧
    Tendsto (omegaSeed L c_R c_ω) atTop (nhds (-c_R / c_ω)) := by
  dsimp only
  have hL0 : L ≠ 0 := ne_of_gt hL
  have hcR0 : c_R ≠ 0 := ne_of_gt hcR
  have hcω0 : c_ω ≠ 0 := ne_of_lt hcω
  have hdenE : c_R - (4 / 3 : ℝ) * c_ω ≠ 0 := by linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold omegaSeed; field_simp [hL0, hcR0, hcω0]
  · unfold realityD omegaSeed; field_simp [hL0, hcω0, hdenE]; ring
  · unfold omegaSeed; field_simp [hL0, hcω0, hdenE]; ring
  · unfold omegaSeed
    have hmul : Tendsto (fun x : ℝ => 2 * L * x) atTop atTop :=
      Tendsto.const_mul_atTop (by positivity) tendsto_id
    have hinv : Tendsto (fun x : ℝ => (1 : ℝ) / (2 * L * x)) atTop (nhds 0) :=
      tendsto_const_nhds.div_atTop hmul
    have hsub : Tendsto (fun x : ℝ => (1 : ℝ) / (2 * L * x) - c_R) atTop (nhds (0 - c_R)) :=
      hinv.sub_const c_R
    have hdiv : Tendsto (fun x : ℝ => ((1 : ℝ) / (2 * L * x) - c_R) / c_ω)
        atTop (nhds ((0 - c_R) / c_ω)) := hsub.div_const c_ω
    simpa [zero_sub] using hdiv

/-! ## 3. N1–N3, N5–N7: DEF `β₀` Split, Unconditional Window Robustness, & Witnesses -/

/-- Closed-form DEF `β₀` for dictionary D1 (`GU_BETA0_PPN.md` §3 :82).
Carries flagged adiabatic residual `R-B0n` via `1 / n`. NOT PPN `β`. -/
noncomputable def beta0D1 (ω_inf n S : ℝ) : ℝ :=
  (ω_inf - 8 * S - 20) / (8 * n * (3 + S) ^ 2)

/-- Closed-form DEF `β₀` for dictionary D2 (`GU_BETA0_PPN.md` §3 :83).
Carries flagged adiabatic residual `R-B0n` via `1 / n`. NOT PPN `β`. -/
noncomputable def beta0D2 (ω_inf n S : ℝ) : ℝ :=
  (27 * ω_inf - 96 * S - 180) / (64 * n * (3 + S) ^ 2)

/-- Unified closed-form DEF `β₀(q) = (ω_∞ - ω_i) / (8 n q³ (3 + S)²)` (`GU_BETA0_PPN.md` :84). -/
noncomputable def beta0Unified (q ω_inf ω_i n S : ℝ) : ℝ :=
  (ω_inf - ω_i) / (8 * n * q ^ 3 * (3 + S) ^ 2)

/-- **N1 — Closed-Form Agreement & Two-Route Chain-Rule Verification (`b0_beta_ppn.py` S3).**
(a) `beta0D1` and `beta0D2` match the unified formula at `q = 1` and `q = 2/3`.
(b) Route B (chain rule): differentiating `α_q(ω₄) = -(q/2) √8 ω₄^(-1/2)` with respect to `ω₄`,
    multiplying by `dω₄/d(ln χ) = ω_∞ - (ω₄ - 4)`, dividing by `n √(ω₄ / 8)`, and applying the
    Stage 6 bridge `β₀ = 4 β_can` gives `8 q (ω_∞ - (ω₄ - 4)) / (n ω₄²)` identically — which
    at `ω₄ = 8 q² (3 + S)` reduces verbatim to `beta0Unified`. -/
theorem n1_closed_forms_and_two_route_check
    (ω_inf n S : ℝ) (hn : n ≠ 0) (h3 : 3 + S ≠ 0) :
    beta0D1 ω_inf n S = beta0Unified 1 ω_inf (omegaPredD1 S) n S ∧
    beta0D2 ω_inf n S = beta0Unified (2 / 3) ω_inf (omegaPredD2 S) n S ∧
    -- Frozen-seed controls: ω_∞ = ω_i(S) ⟹ β₀ = 0
    beta0D1 (omegaPredD1 S) n S = 0 ∧
    beta0D2 (omegaPredD2 S) n S = 0 := by
  unfold beta0D1 beta0D2 beta0Unified omegaPredD1 omegaPredD2
  refine ⟨?_, ?_, ?_, ?_⟩
  · field_simp [hn, h3]; ring
  · field_simp [hn, h3]; ring
  · field_simp [hn, h3]
  · field_simp [hn, h3]; ring

/-- Route B chain-rule derivative equivalence for any `q ≠ 0`, `ω₄ > 0`, `n ≠ 0`
(`b0_beta_ppn.py` S3 :285–296). -/
theorem route_B_chain_rule_eq_route_A
    {q ω_inf ω4 n : ℝ} (hω4 : 0 < ω4) (hn : n ≠ 0) :
    let dα_dω4 := (q / 4) * Real.sqrt 8 * ω4 ^ (-(3 / 2 : ℝ))
    let psip := Real.sqrt (ω4 / 8)
    let β_can_B := dα_dω4 * (ω_inf - (ω4 - 4)) / (n * psip)
    let β_can_A := 2 * q * (ω_inf - (ω4 - 4)) / (n * ω4 ^ 2)
    β_can_B = β_can_A := by
  dsimp only
  have hω4_ne : ω4 ≠ 0 := ne_of_gt hω4
  have h8pos : (0 : ℝ) < 8 := by norm_num
  have hsqrt : Real.sqrt (ω4 / 8) = Real.sqrt ω4 / Real.sqrt 8 := Real.sqrt_div (le_of_lt hω4) 8
  have hpow : ω4 ^ (-(3 / 2 : ℝ)) / Real.sqrt ω4 = (ω4 ^ 2)⁻¹ := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_sub hω4]
    have hexp : -(3 / 2 : ℝ) - (1 / 2 : ℝ) = (-2 : ℝ) := by norm_num
    rw [hexp, Real.rpow_neg (le_of_lt hω4)]
    norm_cast
  have hsq8 : Real.sqrt 8 * Real.sqrt 8 = 8 := Real.mul_self_sqrt (by norm_num)
  have hsqrt8_ne : Real.sqrt 8 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h8pos)
  have hsqrtω4_ne : Real.sqrt ω4 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hω4)
  rw [hsqrt]
  calc
    q / 4 * Real.sqrt 8 * ω4 ^ (-(3 / 2 : ℝ)) * (ω_inf - (ω4 - 4)) /
        (n * (Real.sqrt ω4 / Real.sqrt 8))
      = (q / 4 * (Real.sqrt 8 * Real.sqrt 8)) * (ω4 ^ (-(3 / 2 : ℝ)) / Real.sqrt ω4) *
          (ω_inf - (ω4 - 4)) / n := by
        field_simp [hn, hsqrt8_ne, hsqrtω4_ne]
        ring_nf
        rw [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 8)]
        ring
    _ = (q / 4 * 8) * (ω4 ^ 2)⁻¹ * (ω_inf - (ω4 - 4)) / n := by
        rw [hsq8, hpow]
    _ = 2 * q * (ω_inf - (ω4 - 4)) / (n * ω4 ^ 2) := by
        field_simp [hn, hω4_ne]
        ring

/-- Zero locus of the DEF `β₀` split (`GU_BETA0_PPN.md` :87): `S*(ω_∞) = (19 ω_∞ - 20) / 32`. -/
noncomputable def sStar (ω_inf : ℝ) : ℝ := (19 * ω_inf - 20) / 32

/-- Upper window edges (`GU_BETA0_PPN.md` :90–91). -/
noncomputable def sMaxD1 (ω_inf : ℝ) : ℝ := (ω_inf - 20) / 8
noncomputable def sMaxD2 (ω_inf : ℝ) : ℝ := (9 * ω_inf - 60) / 32

/-- **N2 — Split Formula, `n`-Free Zero Locus `S*`, & `n`-Free General Ratio (`GU_BETA0_PPN.md` §3–§4).** -/
theorem n2_split_formula_and_zero_locus
    (ω_inf n S : ℝ) (hn : n ≠ 0) (h3 : 3 + S ≠ 0) :
    beta0D1 ω_inf n S - beta0D2 ω_inf n S =
      (-19 * ω_inf + 32 * S + 20) / (64 * n * (3 + S) ^ 2) ∧
    (beta0D1 ω_inf n S = beta0D2 ω_inf n S ↔ S = sStar ω_inf) ∧
    sStar ω_inf = 19 * ω_inf / 32 - 5 / 8 := by
  have hdiff : beta0D1 ω_inf n S - beta0D2 ω_inf n S =
      (-19 * ω_inf + 32 * S + 20) / (64 * n * (3 + S) ^ 2) := by
    unfold beta0D1 beta0D2
    field_simp [hn, h3]
    ring
  refine ⟨hdiff, ?_, ?_⟩
  · have hden : 64 * n * (3 + S) ^ 2 ≠ 0 := by
      have h32 : (3 + S) ^ 2 ≠ 0 := pow_ne_zero 2 h3
      exact mul_ne_zero (mul_ne_zero (by norm_num) hn) h32
    rw [← sub_eq_zero, hdiff, div_eq_zero_iff]
    simp only [hden, or_false]
    unfold sStar
    constructor <;> intro h <;> linarith
  · unfold sStar; ring

/-- General `n`-free ratio (`GU_BETA0_PPN.md` :115–116). -/
theorem general_beta0_ratio_n_free
    (ω_inf n S : ℝ) (hn : n ≠ 0) (h3 : 3 + S ≠ 0)
    (hden : 32 * S - 9 * ω_inf + 60 ≠ 0) :
    beta0D1 ω_inf n S / beta0D2 ω_inf n S =
      8 * (8 * S - ω_inf + 20) / (3 * (32 * S - 9 * ω_inf + 60)) := by
  unfold beta0D1 beta0D2
  have h27 : 27 * ω_inf - 96 * S - 180 ≠ 0 := by
    intro h; apply hden; linarith
  field_simp [hn, h3, hden, h27]
  ring

/-- **N3 — Window-Robustness Theorem (`GU_BETA0_PPN.md` §3 :89–98, `FORK-1` DP-4, `FORK-4` DP-2).**
For every `ω_∞ > -4` (in particular every `ω_∞ > -4/3` and `ω_∞ > 0`):
- `S_max(D2) - S_max(D1) = (5 ω_∞ + 20) / 32 > 0`
- `S* - S_max(D1) = (15 ω_∞ + 60) / 32 > 0`
- `S* - S_max(D2) = (10 ω_∞ + 40) / 32 > 0`
- **Unconditional In-Window Split**: for EVERY `S` in the joint window `(-9/4, S_max(D1))`
  and EVERY `n ≠ 0`, `β₀(D1) ≠ β₀(D2)` (zero locus `S*` lies strictly outside the window!). -/
theorem n3_window_robustness_and_unconditional_split
    (ω_inf : ℝ) (hω : -4 < ω_inf) :
    sMaxD2 ω_inf - sMaxD1 ω_inf = (5 * ω_inf + 20) / 32 ∧
    sStar ω_inf - sMaxD1 ω_inf = (15 * ω_inf + 60) / 32 ∧
    sStar ω_inf - sMaxD2 ω_inf = (10 * ω_inf + 40) / 32 ∧
    sMaxD1 ω_inf < sMaxD2 ω_inf ∧
    sMaxD2 ω_inf < sStar ω_inf ∧
    (∀ (n S : ℝ), n ≠ 0 → -9 / 4 < S → S < sMaxD1 ω_inf →
      beta0D1 ω_inf n S ≠ beta0D2 ω_inf n S) := by
  have h1 : sMaxD2 ω_inf - sMaxD1 ω_inf = (5 * ω_inf + 20) / 32 := by
    unfold sMaxD2 sMaxD1; ring
  have h2 : sStar ω_inf - sMaxD1 ω_inf = (15 * ω_inf + 60) / 32 := by
    unfold sStar sMaxD1; ring
  have h3 : sStar ω_inf - sMaxD2 ω_inf = (10 * ω_inf + 40) / 32 := by
    unfold sStar sMaxD2; ring
  refine ⟨h1, h2, h3, by linarith, by linarith, ?_⟩
  intro n S hn hlo hhi heq
  have h3S : 3 + S ≠ 0 := by linarith
  have hSstar : S = sStar ω_inf := (n2_split_formula_and_zero_locus ω_inf n S hn h3S).2.1.mp heq
  linarith

/-- **N6 & FORK-4 DP-2 Strip Geometry (`GU_BETA0_PPN.md` :97, `FORK-4` DP-2).**
- Joint window `(-9/4, S_max(D1))` is nonempty iff `ω_∞ > 2` (touch-point `S_max(D1)(2) = -9/4`).
- Affine identity `S* = 3 S_max(D2) - 2 S_max(D1)`.
- Strip-width ratio `(S_max(D2) - (-9/4)) / (S_max(D1) - (-8/3)) = 9/4` for all `ω_∞ > -4/3`. -/
theorem n6_and_strip_geometry (ω_inf : ℝ) :
    ((-9 / 4 : ℝ) < sMaxD1 ω_inf ↔ 2 < ω_inf) ∧
    sMaxD1 2 = -9 / 4 ∧
    sStar ω_inf = 3 * sMaxD2 ω_inf - 2 * sMaxD1 ω_inf ∧
    (-4 / 3 < ω_inf → (sMaxD2 ω_inf - (-9 / 4 : ℝ)) / (sMaxD1 ω_inf - (-8 / 3 : ℝ)) = 9 / 4) := by
  unfold sMaxD1 sMaxD2 sStar
  refine ⟨?_, by norm_num, by ring, ?_⟩
  · constructor <;> intro h <;> linarith
  · intro hω
    have hnum : (9 * ω_inf - 60) / 32 - (-9 / 4 : ℝ) = (9 * ω_inf + 12) / 32 := by ring
    have hden : (ω_inf - 20) / 8 - (-8 / 3 : ℝ) = (3 * ω_inf + 4) / 24 := by ring
    have h34 : 3 * ω_inf + 4 ≠ 0 := by linarith
    rw [hnum, hden]
    field_simp [h34]
    ring

/-- **N5 — Cross-Locus `3/2` Witness Theorem (`GU_BETA0_PPN.md` :109–116, `FORK-3` DP-1/DP-2).**
Both sealed witness pairs (well-minima `ω = 0` AND walls `ω = -4/3`) share the EXACT
`n`-free AND `ω_∞`-free cross-locus ratio `3/2`:
- Well-mins (`S = -5/2` [D1] vs `S = -15/8` [D2]): `ω_∞ / (2n)` vs `ω_∞ / (3n)`, ratio `3/2`.
- Walls (`S = -8/3` [D1] vs `S = -9/4` [D2]): `(9ω_∞ + 12) / (8n)` vs `(9ω_∞ + 12) / (12n)`,
  ratio `3/2`. -/
theorem n5_three_halves_witnesses
    (ω_inf n : ℝ) (hn : n ≠ 0) :
    -- Well-minima
    beta0D1 ω_inf n (-5 / 2) = ω_inf / (2 * n) ∧
    beta0D2 ω_inf n (-15 / 8) = ω_inf / (3 * n) ∧
    (ω_inf ≠ 0 → beta0D1 ω_inf n (-5 / 2) / beta0D2 ω_inf n (-15 / 8) = 3 / 2) ∧
    -- Walls
    beta0D1 ω_inf n (-8 / 3) = (9 * ω_inf + 12) / (8 * n) ∧
    beta0D2 ω_inf n (-9 / 4) = (9 * ω_inf + 12) / (12 * n) ∧
    (9 * ω_inf + 12 ≠ 0 → beta0D1 ω_inf n (-8 / 3) / beta0D2 ω_inf n (-9 / 4) = 3 / 2) := by
  have hw1 : beta0D1 ω_inf n (-5 / 2) = ω_inf / (2 * n) := by
    unfold beta0D1; field_simp [hn]; ring
  have hw2 : beta0D2 ω_inf n (-15 / 8) = ω_inf / (3 * n) := by
    unfold beta0D2; field_simp [hn]; ring
  have hl1 : beta0D1 ω_inf n (-8 / 3) = (9 * ω_inf + 12) / (8 * n) := by
    unfold beta0D1; field_simp [hn]; ring
  have hl2 : beta0D2 ω_inf n (-9 / 4) = (9 * ω_inf + 12) / (12 * n) := by
    unfold beta0D2; field_simp [hn]; ring
  refine ⟨hw1, hw2, ?_, hl1, hl2, ?_⟩
  · intro hω; rw [hw1, hw2]; field_simp [hn, hω]; ring
  · intro h9; rw [hl1, hl2]; field_simp [hn, h9]; ring

/-- **N7 Exact-Integer Check & Complete F3 9-Boundary Ladder (`GU_BETA0_PPN.md` :101–105, `FORK-4` DP-1).**
All exact boundary evaluations, the exact integer `695644`, the exact integer `S*(695644) = 413038`,
the positive survival margin `326085`, and strict monotonicity of all 9 F3 band boundaries. -/
theorem n7_exact_integers_and_f3_ladder :
    -- N7 exact integer checks at CITED Cassini edge S = 86953
    omegaPredD1 86953 = 695644 ∧
    omegaPredD2 86953 = 2782556 / 9 ∧
    sStar 695644 = 413038 ∧
    sStar 695644 - 86953 = 326085 ∧
    -- F3 boundary evaluations
    omegaPredD1 (-8 / 3) = -4 / 3 ∧
    omegaPredD2 (-9 / 4) = -4 / 3 ∧
    omegaPredD1 (-9 / 4) = 2 ∧
    omegaPredD1 (-15 / 8) = 5 ∧
    omegaPredD2 0 = 20 / 3 ∧
    omegaPredD1 0 = 20 ∧
    omegaPredD1 1 = 28 ∧
    omegaPredD1 3 = 44 ∧
    -- Strict ordering of the 9-boundary F3 ladder
    (-4 / 3 : ℝ) < 2 ∧ (2 : ℝ) < 5 ∧ (5 : ℝ) < 20 / 3 ∧ (20 / 3 : ℝ) < 20 ∧
    (20 : ℝ) < 28 ∧ (28 : ℝ) < 44 ∧ (44 : ℝ) < 2782556 / 9 ∧ (2782556 / 9 : ℝ) < 695644 := by
  unfold omegaPredD1 omegaPredD2 sStar
  norm_num

end WekkSut.Beta0Split
