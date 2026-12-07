import Mathlib.Tactic

/-!
# Universal Scalar–Tensor PPN, DEF, Atomic-Clock & WEP Observables (`LeanScalarTensor`)

Standalone (`0 sorry`, `0` custom axioms, zero `WekkSut` imports) library computing model-independent
observables for any metric scalar–tensor theory parameterized by universal Einstein-frame coupling `α₀`,
Damour–Esposito-Farèse (DEF) quadratic coupling `β₀`, and electromagnetic dilaton charge `d_e`:
- `γ_PPN = (1 - α₀²) / (1 + α₀²)`,
- `β_PPN = 1 + β₀ α₀² / (2 (1 + α₀²)²)`,
- `G_eff / G_* = 1 + α₀²`,
- `k_α = d_e α₀ / (1 + α₀²)`, `η_WEP(ΔQ_e) = d_e α₀ ΔQ_e / (1 + α₀²)`.
-/

namespace LeanScalarTensor

/-- Model-independent linearized scalar–tensor observable tuple. -/
structure PPNParams where
  α0 : ℝ
  β0 : ℝ
  d_e : ℝ

/-- Eddington–Robertson–Schiff PPN light-bending parameter `γ_PPN`. -/
noncomputable def gammaPPN (p : PPNParams) : ℝ :=
  (1 - p.α0 ^ 2) / (1 + p.α0 ^ 2)

/-- Damour–Esposito-Farèse PPN perihelion-precession parameter `β_PPN`. -/
noncomputable def betaPPN (p : PPNParams) : ℝ :=
  1 + p.β0 * p.α0 ^ 2 / (2 * (1 + p.α0 ^ 2) ^ 2)

/-- Effective Newtonian gravitational constant ratio `G_eff / G_*`. -/
noncomputable def gEffRatio (p : PPNParams) : ℝ :=
  1 + p.α0 ^ 2

/-- Fractional gravitational redshift sensitivity coefficient `k_α` for clock comparisons. -/
noncomputable def kAlpha (p : PPNParams) : ℝ :=
  p.d_e * p.α0 / (1 + p.α0 ^ 2)

/-- Eötvös Weak Equivalence Principle violation parameter `η_WEP` for EM charge difference `ΔQ_e`. -/
noncomputable def etaEotvos (p : PPNParams) (dQe : ℝ) : ℝ :=
  p.d_e * p.α0 * dQe / (1 + p.α0 ^ 2)

/-- **Theorem 8 (`LeanScalarTensor.ppn_def_clock_wep_universal_interlocks`):**
For ANY scalar–tensor parameters `p : PPNParams`:
1. `-1 < γ_PPN ≤ 1` and `γ_PPN = 1 ↔ α₀ = 0`;
2. `1 - γ_PPN = 2 α₀² / (1 + α₀²)`;
3. For nonzero `α₀`, `β_PPN < 1 ↔ β₀ < 0`;
4. On the conformal dilaton–Maxwell coupling lock `d_e = 2 α₀`, `k_α = 1 - γ_PPN` and
   `η_WEP(ΔQ_e) = (1 - γ_PPN) ΔQ_e` hold identically. -/
theorem ppn_def_clock_wep_universal_interlocks (p : PPNParams) :
    (-1 < gammaPPN p ∧ gammaPPN p ≤ 1 ∧ (gammaPPN p = 1 ↔ p.α0 = 0)) ∧
    (1 - gammaPPN p = 2 * p.α0 ^ 2 / (1 + p.α0 ^ 2)) ∧
    (p.α0 ≠ 0 → (betaPPN p < 1 ↔ p.β0 < 0)) ∧
    (p.d_e = 2 * p.α0 → kAlpha p = 1 - gammaPPN p ∧
      ∀ dQe : ℝ, etaEotvos p dQe = (1 - gammaPPN p) * dQe) := by
  have hden_pos : 0 < 1 + p.α0 ^ 2 := by positivity
  have hden_ne : 1 + p.α0 ^ 2 ≠ 0 := ne_of_gt hden_pos
  have hgap : 1 - gammaPPN p = 2 * p.α0 ^ 2 / (1 + p.α0 ^ 2) := by
    unfold gammaPPN; field_simp [hden_ne]; ring
  refine ⟨⟨?_, ?_, ?_⟩, hgap, ?_, ?_⟩
  · unfold gammaPPN
    rw [lt_div_iff₀ hden_pos]
    nlinarith [sq_nonneg p.α0]
  · unfold gammaPPN
    rw [div_le_one hden_pos]
    linarith [sq_nonneg p.α0]
  · constructor
    · intro h
      have h0 : 1 - gammaPPN p = 0 := by linarith
      rw [hgap, div_eq_zero_iff] at h0
      rcases h0 with hnum | hden
      · have : p.α0 ^ 2 = 0 := by linarith
        exact sq_eq_zero_iff.mp this
      · exact False.elim (hden_ne hden)
    · intro hα
      unfold gammaPPN
      rw [hα]
      norm_num
  · intro hα
    unfold betaPPN
    have hα2 : 0 < p.α0 ^ 2 := sq_pos_of_pos (abs_pos.mpr hα) |> fun h => by simpa [sq_abs] using h
    have hdenom : 0 < 2 * (1 + p.α0 ^ 2) ^ 2 := by positivity
    constructor
    · intro hlt
      have hneg : p.β0 * p.α0 ^ 2 / (2 * (1 + p.α0 ^ 2) ^ 2) < 0 := by linarith
      have hmul : p.β0 * p.α0 ^ 2 < 0 :=
        (div_neg_iff.mp hneg).elim (fun ⟨_, hdn⟩ => absurd hdn (not_lt.mpr hdenom.le)) (fun ⟨hn, _⟩ => hn)
      nlinarith
    · intro hβ
      have hneg : p.β0 * p.α0 ^ 2 / (2 * (1 + p.α0 ^ 2) ^ 2) < 0 :=
        div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hβ hα2) hdenom
      linarith
  · intro hde
    have hk : kAlpha p = 1 - gammaPPN p := by
      unfold kAlpha
      rw [hgap, hde]
      ring
    refine ⟨hk, ?_⟩
    intro dQe
    unfold etaEotvos
    rw [hgap, hde]
    ring

/-- **Theorem 9 (`LeanScalarTensor.experimental_exclusion_ladder_general`):**
Under `d_e = 2 α₀`, exact experimental bounds `1 - γ_PPN ≤ ε_Cas`, `k_α ≤ ε_clk`, and
`η_WEP(ΔQ_e) ≤ ε_WEP` invert cleanly into exact coupling ceilings on `α₀²` and (for `α₀² = 1/(3+S)`)
exact lower bounds on the parameter `S`. -/
theorem experimental_exclusion_ladder_general (p : PPNParams)
    (ε_Cas ε_clk ε_WEP dQe : ℝ)
    (hde : p.d_e = 2 * p.α0)
    (_hCas0 : 0 < ε_Cas) (hCas2 : ε_Cas < 2)
    (_hClk0 : 0 < ε_clk) (hClk2 : ε_clk < 2)
    (hWEP0 : 0 < ε_WEP) (_hdQe : 0 < dQe) (hWEP2 : ε_WEP < 2 * dQe) :
    (1 - gammaPPN p ≤ ε_Cas ↔ p.α0 ^ 2 ≤ ε_Cas / (2 - ε_Cas)) ∧
    (kAlpha p ≤ ε_clk ↔ p.α0 ^ 2 ≤ ε_clk / (2 - ε_clk)) ∧
    (etaEotvos p dQe ≤ ε_WEP ↔ p.α0 ^ 2 ≤ ε_WEP / (2 * dQe - ε_WEP)) ∧
    (∀ S : ℝ, -3 < S → p.α0 ^ 2 = 1 / (3 + S) →
      (etaEotvos p dQe ≤ ε_WEP ↔ 2 * dQe / ε_WEP - 4 ≤ S)) := by
  have hden_pos : 0 < 1 + p.α0 ^ 2 := by positivity
  have hinter := ppn_def_clock_wep_universal_interlocks p
  have hgap := hinter.2.1
  have hk_eq := (hinter.2.2.2 hde).1
  have heta_eq := (hinter.2.2.2 hde).2 dQe
  have h1 : 1 - gammaPPN p ≤ ε_Cas ↔ p.α0 ^ 2 ≤ ε_Cas / (2 - ε_Cas) := by
    rw [hgap, div_le_iff₀ hden_pos, le_div_iff₀ (by linarith)]
    constructor <;> intro h <;> linarith
  have h2 : kAlpha p ≤ ε_clk ↔ p.α0 ^ 2 ≤ ε_clk / (2 - ε_clk) := by
    rw [hk_eq, hgap, div_le_iff₀ hden_pos, le_div_iff₀ (by linarith)]
    constructor <;> intro h <;> linarith
  have h3 : etaEotvos p dQe ≤ ε_WEP ↔ p.α0 ^ 2 ≤ ε_WEP / (2 * dQe - ε_WEP) := by
    rw [heta_eq, hgap]
    have hmul : 2 * p.α0 ^ 2 / (1 + p.α0 ^ 2) * dQe =
        (2 * dQe * p.α0 ^ 2) / (1 + p.α0 ^ 2) := by ring
    rw [hmul, div_le_iff₀ hden_pos, le_div_iff₀ (by linarith)]
    constructor <;> intro h <;> linarith
  refine ⟨h1, h2, h3, ?_⟩
  intro S hS hαS
  rw [h3, hαS]
  have h3s : 0 < 3 + S := by linarith
  have h2e : 0 < 2 * dQe - ε_WEP := by linarith
  rw [div_le_div_iff₀ h3s h2e]
  constructor <;> intro h
  · have hmul : 2 * dQe ≤ ε_WEP * (4 + S) := by linarith
    have hdiv : 2 * dQe / ε_WEP ≤ 4 + S := (div_le_iff₀ hWEP0).mpr (by linarith)
    linarith
  · have hdiv : 2 * dQe / ε_WEP ≤ 4 + S := by linarith
    have hmul : 2 * dQe ≤ (4 + S) * ε_WEP := (div_le_iff₀ hWEP0).mp hdiv
    linarith

end LeanScalarTensor
