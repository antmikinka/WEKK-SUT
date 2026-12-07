import Mathlib.Tactic

/-!
# Stage G1 — The ω Forks (`GU_OMEGA_FORKS.md`, `S5_PARENT_AMENDMENT_M.md`)

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite; zero numeric picks):
- **Lemma GU-G1-L1 (`GU_OMEGA_FORKS.md` §2 Leg 1 & §6)**: Frame-pinning by the conformally
  invariant 4D gauge term `(κ/4) φ F²` forces `Ω ≡ 1`.
- **Fork (iii) Dead by Proof (`GU_OMEGA_FORKS.md` §2 Leg 2)**: Under any non-degenerate field
  redefinition `σ̃ = s(σ)` (`s' ≠ 0`), the bulk-to-written kinetic ratio is `s'`-invariant and
  equals `2 L (c_R + c_ω ω) φ`. Matching `= 1` for constant `ω` forces `φ` to be constant
  (frozen dilaton) — no field redefinition exists for a dynamical dilaton.
- **Matching Condition (M) (`GU_OMEGA_FORKS.md` §4, `S5_PARENT_AMENDMENT_M.md`)**:
  Necessary, sufficient, and unique solution `ω(χ) = (1 / (2 L χ) - c_R) / c_ω` merging
  Fork (i) (running `ω(χ)`) and Fork (ii) (rewritten 5D kinetic density `ω(χ)/χ`).
-/

namespace WekkSut.OmegaForks

/-- **Lemma GU-G1-L1 (Frame-pinning, `GU_OMEGA_FORKS.md` §2 Leg 1 & §6).**
Under a 4D Weyl rescaling `g → Ω² g` (`Ω > 0`), the conformally invariant gauge coefficient
remains `φ` while the Ricci coefficient becomes `Ω² φ`. Requiring both to carry the same
single dilaton `φ > 0` pins `Ω = 1` uniquely. -/
theorem frame_pinning_lemma {Ω φ : ℝ} (hΩ : 0 < Ω) (hφ : 0 < φ)
    (hmatch : Ω ^ 2 * φ = φ) : Ω = 1 := by
  have hsq : Ω ^ 2 = 1 := by
    have h1 : (Ω ^ 2 - 1) * φ = 0 := by linarith
    rcases mul_eq_zero.mp h1 with h | h
    · linarith
    · linarith
  nlinarith

/-- **Fork (iii) Leg 2 — Redefinition Invariance of the Kinetic Ratio (`GU_OMEGA_FORKS.md` §2 :79–88).**
For any non-degenerate reparametrization Jacobian `s' ≠ 0`, the ratio of the bulk Jordan kinetic
coefficient `L (c_R + c_ω ω) φ · s'⁻²` to the written `S₄` kinetic coefficient `(1/2) · s'⁻²`
is strictly independent of `s'` and equals `2 L (c_R + c_ω ω) φ`. -/
theorem kinetic_ratio_redef_invariant
    (L c_R c_ω ω φ s' : ℝ) (hs' : s' ≠ 0) :
    (L * (c_R + c_ω * ω) * φ * (s' ^ 2)⁻¹) / ((1 / 2 : ℝ) * (s' ^ 2)⁻¹) =
      2 * L * (c_R + c_ω * ω) * φ := by
  have hs2 : s' ^ 2 ≠ 0 := pow_ne_zero 2 hs'
  field_simp [hs2]
  ring

/-- **Fork (iii) Dead by Proof (`GU_OMEGA_FORKS.md` §2 :89–93).**
For any CONSTANT `ω` (with `L`, `c_R`, `c_ω` constant), if the kinetic ratio matches `1` at two
distinct field values `φ₁ ≠ φ₂` (i.e., a dynamical dilaton), a contradiction follows.
Hence no field redefinition `σ̃(σ)` can eat the leftover multiplicative `φ`. -/
theorem fork_iii_impossible_for_dynamical_dilaton
    (L c_R c_ω ω φ₁ φ₂ s'₁ s'₂ : ℝ)
    (hs1 : s'₁ ≠ 0) (hs2 : s'₂ ≠ 0)
    (hdyn : φ₁ ≠ φ₂)
    (h1 : (L * (c_R + c_ω * ω) * φ₁ * (s'₁ ^ 2)⁻¹) / ((1 / 2 : ℝ) * (s'₁ ^ 2)⁻¹) = 1)
    (h2 : (L * (c_R + c_ω * ω) * φ₂ * (s'₂ ^ 2)⁻¹) / ((1 / 2 : ℝ) * (s'₂ ^ 2)⁻¹) = 1) :
    False := by
  rw [kinetic_ratio_redef_invariant L c_R c_ω ω φ₁ s'₁ hs1] at h1
  rw [kinetic_ratio_redef_invariant L c_R c_ω ω φ₂ s'₂ hs2] at h2
  have hcoeff_ne : 2 * L * (c_R + c_ω * ω) ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at h1
    norm_num at h1
  have hdiff : (2 * L * (c_R + c_ω * ω)) * (φ₁ - φ₂) = 0 := by linarith
  rcases mul_eq_zero.mp hdiff with h | h
  · exact hcoeff_ne h
  · exact hdyn (sub_eq_zero.mp h)

/-- **Derived Matching Condition (M) (`GU_OMEGA_FORKS.md` §4, `S5_PARENT_AMENDMENT_M.md`).**
`omegaM L c_R c_ω χ = (1 / (2 L χ) - c_R) / c_ω`. Symbolic function of `χ`; no numeric `ω` picked. -/
noncomputable def omegaM (L c_R c_ω χ : ℝ) : ℝ :=
  (1 / (2 * L * χ) - c_R) / c_ω

/-- **Necessary and Sufficient Characterization of (M) (`GU_OMEGA_FORKS.md` §4 :118–126).**
For `L ≠ 0`, `c_ω ≠ 0`, `χ ≠ 0`, the bulk Jordan kinetic coefficient matches the written `S₄`
coefficient `1/2` if and only if `ω = omegaM L c_R c_ω χ`. -/
theorem matching_condition_M_iff
    {L c_R c_ω χ ω : ℝ} (hL : L ≠ 0) (hcω : c_ω ≠ 0) (hχ : χ ≠ 0) :
    L * (c_R + c_ω * ω) * χ = 1 / 2 ↔ ω = omegaM L c_R c_ω χ := by
  unfold omegaM
  constructor
  · intro h
    field_simp [hL, hcω, hχ] at h ⊢
    linarith
  · intro h
    rw [h]
    field_simp [hL, hcω, hχ]
    ring

/-- **Fork (i) = Fork (ii) Merge Identity (`GU_OMEGA_FORKS.md` §4 :127–132).**
The rewritten 5D kinetic density `ω(χ) / χ` induced by `(M)` equals
`1 / (2 L c_ω χ²) - (c_R / c_ω) * χ⁻¹` identically. -/
theorem fork_i_ii_merge_kinetic_density
    {L c_R c_ω χ : ℝ} (hL : L ≠ 0) (hcω : c_ω ≠ 0) (hχ : χ ≠ 0) :
    omegaM L c_R c_ω χ / χ = 1 / (2 * L * c_ω * χ ^ 2) - (c_R / c_ω) * χ⁻¹ := by
  unfold omegaM
  field_simp [hL, hcω, hχ]
  ring

end WekkSut.OmegaForks
