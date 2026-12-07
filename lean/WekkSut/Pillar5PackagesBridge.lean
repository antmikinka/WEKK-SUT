import LeanKovacic
import LeanScalarTensor
import LeanThClock
import WekkSut.SMBackground
import WekkSut.OpenAndBeyondPaths
import WekkSut.LeanKovacicVerifier

/-!
# Pillar 5 Package Instantiation Bridge (Module 18)

Connects the three standalone, WEKK-SUT-independent formal libraries (`LeanKovacic`,
`LeanScalarTensor`, `LeanThClock`) directly to WEKK-SUT's sealed 4D/5D models (`WekkSut.SMBackground`,
`WekkSut.OpenAndBeyond`, `WekkSut.LeanKovacic`), without modifying any frozen module.
-/

namespace WekkSut.Pillar5Bridge

/-- **Bridge Theorem 1 (`WekkSut.Pillar5Bridge.wekk_sm_instantiates_leanScalarTensor`):**
Evaluating `LeanScalarTensor.PPNParams` at WEKK-SUT's minimal coupling `α₀ = -1/√(3+S)`,
`β₀ = -S/(3+S)²`, `d_e = -2/√(3+S)` (`S > -3`) reproduces `WekkSut.SMBackground.gammaPPN`,
`WekkSut.SMBackground.gEff16Pi`, `β_PPN = 1 - S / (2 (3 + S) (4 + S)²)`, and `k_α = 1 - γ = 2/(4+S)`. -/
theorem wekk_sm_instantiates_leanScalarTensor (S : ℝ) (hS : -3 < S) :
    let p : LeanScalarTensor.PPNParams :=
      ⟨-1 / Real.sqrt (3 + S), WekkSut.SMBackground.beta0Bg S, -2 / Real.sqrt (3 + S)⟩
    LeanScalarTensor.gammaPPN p = WekkSut.SMBackground.gammaPPN S ∧
    LeanScalarTensor.gEffRatio p = WekkSut.SMBackground.gEff16Pi S ∧
    LeanScalarTensor.betaPPN p = 1 - S / (2 * (3 + S) * (4 + S) ^ 2) ∧
    LeanScalarTensor.kAlpha p = 1 - WekkSut.SMBackground.gammaPPN S := by
  dsimp only
  have h3pos : 0 < 3 + S := by linarith
  have h3ne : 3 + S ≠ 0 := ne_of_gt h3pos
  have h4ne : 4 + S ≠ 0 := by linarith
  have hsq : Real.sqrt (3 + S) ^ 2 = 3 + S := Real.sq_sqrt h3pos.le
  have hα2 : (-1 / Real.sqrt (3 + S)) ^ 2 = 1 / (3 + S) := by
    rw [div_pow, hsq]; norm_num
  have hinter := LeanScalarTensor.ppn_def_clock_wep_universal_interlocks
    ⟨-1 / Real.sqrt (3 + S), WekkSut.SMBackground.beta0Bg S, -2 / Real.sqrt (3 + S)⟩
  have hγ : LeanScalarTensor.gammaPPN
      ⟨-1 / Real.sqrt (3 + S), WekkSut.SMBackground.beta0Bg S, -2 / Real.sqrt (3 + S)⟩ =
      WekkSut.SMBackground.gammaPPN S := by
    unfold LeanScalarTensor.gammaPPN WekkSut.SMBackground.gammaPPN
    rw [hα2]
    field_simp [h3ne, h4ne]
    ring
  refine ⟨hγ, ?_, ?_, ?_⟩
  · unfold LeanScalarTensor.gEffRatio WekkSut.SMBackground.gEff16Pi
    rw [hα2]
    field_simp [h3ne]
    ring
  · unfold LeanScalarTensor.betaPPN WekkSut.SMBackground.beta0Bg
    rw [hα2]
    field_simp [h3ne, h4ne]
    ring
  · have hde : (-2 / Real.sqrt (3 + S) : ℝ) = 2 * (-1 / Real.sqrt (3 + S)) := by ring
    rw [(hinter.2.2.2 hde).1, hγ]

/-- **Bridge Theorem 2 (`WekkSut.Pillar5Bridge.wekk_disformal_instantiates_leanScalarTensor`):**
WEKK-SUT's disformal coupling suppression `WekkSut.OpenAndBeyond.alphaEffDisformal S βD ρ` is
identically an instance of `LeanScalarTensor.alphaEffDisformalGen (3 + S) βD ρ`. -/
theorem wekk_disformal_instantiates_leanScalarTensor (S βD ρ : ℝ) :
    WekkSut.OpenAndBeyond.alphaEffDisformal S βD ρ =
      LeanScalarTensor.alphaEffDisformalGen (3 + S) βD ρ := by
  rfl

/-- **Bridge Theorem 3 (`WekkSut.Pillar5Bridge.wekk_uldm_instantiates_leanThClock`):**
Links WEKK-SUT's `beyond1_uldm_fixed_coupling_ratio` (`d_e = -2/√(3+S)`) directly to
`LeanThClock.deRigid S` and `WekkSut.SMBackground.alphaPPNSq S`. -/
theorem wekk_uldm_instantiates_leanThClock (S : ℝ) (hS : -3 < S) :
    let d_e := -2 / Real.sqrt (3 + S)
    d_e ^ 2 = LeanThClock.deRigid S ^ 2 ∧
    LeanThClock.deRigid S ^ 2 = 4 * WekkSut.SMBackground.alphaPPNSq S := by
  dsimp only
  have hde := (LeanThClock.uldm_rigid_coupling_and_th229_shift 1 S 1 1 1 hS).1
  have hb := (WekkSut.OpenAndBeyond.beyond1_uldm_fixed_coupling_ratio S hS).2
  rw [hb, hde]
  unfold WekkSut.SMBackground.alphaPPNSq
  exact ⟨by ring, by ring⟩

/-- **Bridge Theorem 4 (`WekkSut.Pillar5Bridge.wekk_kovacic_instantiates_leanKovacic`):**
Automatically re-certifies via `LeanKovacic`'s zero-manual-exponent partial-fraction engine both
WEKK-SUT's pre-repair Case S/G `SL₂(ℂ)` obstructions (matching Module 14's manual `KovacicInput`)
and the Defect-#8 repaired Case-2 slot `ω(χ) = a/χ - 4/3`. -/
theorem wekk_kovacic_instantiates_leanKovacic :
    let preRepairCaseS : LeanKovacic.RationalPotential :=
      ⟨[⟨1, 4⟩], [⟨LeanKovacic.Frac.zero, [LeanKovacic.Frac.zero, LeanKovacic.Frac.zero, LeanKovacic.Frac.one]⟩]⟩
    let preRepairCaseG : LeanKovacic.RationalPotential :=
      ⟨[⟨1, 4⟩], [⟨LeanKovacic.Frac.zero, [LeanKovacic.Frac.zero, LeanKovacic.Frac.zero, LeanKovacic.Frac.one]⟩,
                  ⟨LeanKovacic.Frac.one, [LeanKovacic.Frac.zero, ⟨5, 16⟩]⟩]⟩
    let repairedSlot : LeanKovacic.RationalPotential :=
      ⟨[], [⟨LeanKovacic.Frac.zero, [LeanKovacic.Frac.zero, ⟨-3, 16⟩, ⟨3, 4⟩]⟩]⟩
    let legacyRepaired : WekkSut.LeanKovacic.KovacicInput := ⟨[⟨3, [3]⟩], 2, [1, 2, 3]⟩
    _root_.LeanKovacic.classifyPotential preRepairCaseS = .CertifiedCase4SL2 ∧
    _root_.LeanKovacic.classifyPotential preRepairCaseG = .CertifiedCase4SL2 ∧
    _root_.LeanKovacic.classifyPotential repairedSlot = .Case2Candidate ∧
    _root_.LeanKovacic.certifiesCase4SL2 repairedSlot = false ∧
    WekkSut.LeanKovacic.certifiesCase4SL2 legacyRepaired = false := by
  decide

end WekkSut.Pillar5Bridge
