import Mathlib.Tactic

/-!
# Stages G4-1 / G4-2 / G4-4 — 5D Warped Einstein–Dilaton ODEs (`GU_G4_1`, `GU_G4_2`, `GU_G4_4`)

Formal Lean 4 verifications anchored to the sealed corpus (cite-don't-rewrite; zero `ω` picks):
- **`GU_G4_4_IDENTIFICATION.md` §2 (Corrected Vacuum ODE Set `(E1c)`, `(E2c)`, `(E3)`)**:
  - **Trace Lemma**: `(E1c) + (E2c) + (E3)` implies `(2ω + 8/3) □̂χ = 0`, so `ω ≠ -4/3 ⟹ □̂χ = 0`
    and `R̂ = (ω/χ²) χ'²`.
- **`GU_G4_4_IDENTIFICATION.md` §3 & `GU_G4_1_WARP_ODES.md` §3 (Theorem W1 — Exponential Ansatz No-Go)**:
  Inserting `σ' = k ≠ 0, σ'' = 0, χ' = kχ, χ'' = k²χ` (`χ > 0`) into `(E1c)`, `(E2c)`, `(E3)`
  demands `ω = 20 ∧ ω = -20 ∧ ω = 20/9` ⟹ `False` (no constant `ω : ℝ` solves the system).
  (Also verifies the original pre-correction G4-1 witness set `{12, -12, 20/9} ⟹ False`.)
- **`GU_G4_4_IDENTIFICATION.md` §3 (Theorem W2c — The `s`-Family & Reality Floor `ω ≥ -4/3`)**:
  - For EVERY `s ≠ 0`, `χ > 0`, and `σ'`, with `σ'' = -(s + 4) σ'²`, `χ' = s σ' χ`,
    `χ'' = (s σ'' + s² σ'²) χ`, and `ω = (12 + 8s)/s²`, ALL THREE equations `(E1c)`, `(E2c)`, `(E3)`
    hold identically!
  - **Reality Floor Theorem**: `(12 + 8s)/s² ≥ -4/3` for ALL `s ≠ 0`, with unique global minimum
    `-4/3` achieved if and only if `s = -3`.
  - Direct verification of the `s = -3, ω = -4/3` endpoint solution and the `s = 1, ω = 20` control.
- **`GU_G4_4_IDENTIFICATION.md` §1 (Disproof of G4-2's Retracted Mixed Solution)**:
  On the corrected curved-base 55 equation `(A)`, the G4-2 ansatz yields `LHS - RHS = -26 χ / u² ≠ 0`
  (exact margin `26 χ / u²`), while the omitted μν combination `χ'' + 3σ'χ'` vanishes identically
  (explaining why G4-2's μν check missed the error).
- **`GU_G4_1_WARP_ODES.md` §6 / `GU_G4_4` §3 (Corollary W4 — Cosmological Constant No-Go)**:
  Both bare `Λ` and `χ`-weighted `Λ` fail (`Λ = -6k² ∧ Λ = -10k² ⟹ k = 0`).
-/

namespace WekkSut.WarpDynamics

/-- Corrected 55-equation `(E1c)` (`GU_G4_4_IDENTIFICATION.md` §2 :60):
`6 χ σ'² + 4 σ' χ' = (1/2) (ω / χ) χ'²`. -/
def E1c (ω χ σ' χ' : ℝ) : Prop :=
  6 * χ * σ' ^ 2 + 4 * σ' * χ' = (1 / 2) * (ω / χ) * χ' ^ 2

/-- Corrected μν-equation `(E2c)` (`GU_G4_4_IDENTIFICATION.md` §2 :61):
`χ (3 σ'' + 6 σ'²) = -χ'' - 3 σ' χ' - (1/2) (ω / χ) χ'²`. -/
def E2c (ω χ σ' σ'' χ' χ'' : ℝ) : Prop :=
  χ * (3 * σ'' + 6 * σ' ^ 2) = -χ'' - 3 * σ' * χ' - (1 / 2) * (ω / χ) * χ' ^ 2

/-- Dilaton equation `(E3)` (`GU_G4_1` §2 :71, unchanged in `GU_G4_4` §2 :62):
`-8 σ'' - 20 σ'² + (2 ω / χ) (χ'' + 4 σ' χ') - (ω / χ²) χ'² = 0`. -/
def E3 (ω χ σ' σ'' χ' χ'' : ℝ) : Prop :=
  -8 * σ'' - 20 * σ' ^ 2 + (2 * ω / χ) * (χ'' + 4 * σ' * χ') - (ω / χ ^ 2) * χ' ^ 2 = 0

/-- 5D scalar d'Alembertian `□̂χ = χ'' + 4 σ' χ'` in `γ = 0` gauge. -/
def boxChi (σ' χ' χ'' : ℝ) : ℝ := χ'' + 4 * σ' * χ'

/-- 5D Ricci scalar `R̂ = -8 σ'' - 20 σ'²` in `γ = 0` flat-base gauge. -/
def ricciHat (σ' σ'' : ℝ) : ℝ := -8 * σ'' - 20 * σ' ^ 2

/-! ## 1. G4-4 Trace Lemma (`GU_G4_4_IDENTIFICATION.md` §2 :64–67) -/

/-- **G4-4 Trace Lemma (`GU_G4_4_IDENTIFICATION.md` §2 :64–67).**
Any solution of `(E1c)`, `(E2c)`, `(E3)` with `χ ≠ 0` satisfies `(2ω + 8/3) □̂χ = 0`.
Hence whenever `ω ≠ -4/3`, we have `□̂χ = 0` and `R̂ = (ω / χ²) χ'²`. -/
theorem trace_lemma_boxChi_zero
    {ω χ σ' σ'' χ' χ'' : ℝ} (hχ : χ ≠ 0)
    (h1 : E1c ω χ σ' χ') (h2 : E2c ω χ σ' σ'' χ' χ'') (h3 : E3 ω χ σ' σ'' χ' χ'') :
    (2 * ω + 8 / 3) * boxChi σ' χ' χ'' = 0 ∧
    (ω ≠ -4 / 3 → boxChi σ' χ' χ'' = 0 ∧ ricciHat σ' σ'' = (ω / χ ^ 2) * χ' ^ 2) := by
  unfold E1c at h1
  unfold E2c at h2
  unfold E3 at h3
  unfold boxChi ricciHat
  -- Trace of metric EOM: (E1c) + 4*(E2c) gives -(3/2) χ R̂ + 4 □̂χ + (3/2)(ω/χ) χ'² = 0
  have htrace : -(3 / 2 : ℝ) * χ * (-8 * σ'' - 20 * σ' ^ 2) +
      4 * (χ'' + 4 * σ' * χ') + (3 / 2 : ℝ) * (ω / χ) * χ' ^ 2 = 0 := by
    linarith [h1, h2]
  -- Multiply (E3) by (3/2) χ and add to htrace:
  have h3_scaled : (3 / 2 : ℝ) * χ *
      (-8 * σ'' - 20 * σ' ^ 2 + (2 * ω / χ) * (χ'' + 4 * σ' * χ') - (ω / χ ^ 2) * χ' ^ 2) = 0 := by
    rw [h3, mul_zero]
  have hcomb : (3 * ω + 4) * (χ'' + 4 * σ' * χ') = 0 := by
    have hsimp : (3 / 2 : ℝ) * χ *
        (-8 * σ'' - 20 * σ' ^ 2 + (2 * ω / χ) * (χ'' + 4 * σ' * χ') - (ω / χ ^ 2) * χ' ^ 2) +
        (-(3 / 2 : ℝ) * χ * (-8 * σ'' - 20 * σ' ^ 2) +
          4 * (χ'' + 4 * σ' * χ') + (3 / 2 : ℝ) * (ω / χ) * χ' ^ 2) =
        (3 * ω + 4) * (χ'' + 4 * σ' * χ') := by
      field_simp [hχ]
      ring
    linarith
  have hmain : (2 * ω + 8 / 3) * (χ'' + 4 * σ' * χ') = 0 := by linarith
  refine ⟨hmain, ?_⟩
  intro hω
  have hfac : 2 * ω + 8 / 3 ≠ 0 := by intro h; apply hω; linarith
  have hbox : χ'' + 4 * σ' * χ' = 0 := (mul_eq_zero.mp hmain).resolve_left hfac
  refine ⟨hbox, ?_⟩
  rw [hbox, mul_zero, add_zero] at h3
  linarith

/-! ## 2. Theorem W1 — Exponential Warp Ansatz No-Go (`GU_G4_4` §3, `GU_G4_1` §3) -/

/-- **Theorem W1 (Corrected, `GU_G4_4_IDENTIFICATION.md` §3 :87–95).**
Inserting the corpus exponential warp ansatz `σ' = k`, `σ'' = 0`, `χ' = k χ`, `χ'' = k² χ`
(with `k ≠ 0` and `χ > 0`) into `(E1c)`, `(E2c)`, `(E3)` forces `ω = 20`, `ω = -20`, and
`ω = 20/9` simultaneously — contradiction (`False`). No constant `ω : ℝ` solves the system. -/
theorem theorem_W1_exponential_ansatz_nogo_corrected
    {ω χ k : ℝ} (hχ : 0 < χ) (hk : k ≠ 0)
    (h1 : E1c ω χ k (k * χ))
    (h2 : E2c ω χ k 0 (k * χ) (k ^ 2 * χ))
    (h3 : E3 ω χ k 0 (k * χ) (k ^ 2 * χ)) :
    (ω = 20 ∧ ω = -20 ∧ ω = 20 / 9) ∧ False := by
  unfold E1c at h1
  unfold E2c at h2
  unfold E3 at h3
  have hχ_ne : χ ≠ 0 := ne_of_gt hχ
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hχ2k2 : χ ^ 2 * k ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 hχ_ne) hk2
  have hχ3k2 : χ ^ 3 * k ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 3 hχ_ne) hk2
  have hw1 : ω = 20 := by
    field_simp [hχ_ne] at h1
    have h' : (ω - 20) * (χ ^ 2 * k ^ 2) = 0 := by linear_combination -h1
    linarith [(mul_eq_zero.mp h').resolve_right hχ2k2]
  have hw2 : ω = -20 := by
    field_simp [hχ_ne] at h2
    have h' : (ω + 20) * (χ ^ 2 * k ^ 2) = 0 := by linear_combination h2
    linarith [(mul_eq_zero.mp h').resolve_right hχ2k2]
  have hw3 : ω = 20 / 9 := by
    field_simp [hχ_ne] at h3
    have h' : (9 * ω - 20) * (χ ^ 3 * k ^ 2) = 0 := by linear_combination h3
    linarith [(mul_eq_zero.mp h').resolve_right hχ3k2]
  exact ⟨⟨hw1, hw2, hw3⟩, by linarith⟩

/-- Historical provenance check (`GU_G4_1_WARP_ODES.md` §3 :78–84):
Under the original (pre-G4-4) equation set `(E1)`, `(E2)`, `(E3)`, the exponential ansatz forced
`ω = 12 ∧ ω = -12 ∧ ω = 20/9` ⟹ `False`. -/
theorem theorem_W1_original_g4_1_witnesses
    {ω χ k : ℝ} (hχ : 0 < χ) (hk : k ≠ 0)
    (h1 : 6 * χ * k ^ 2 = (1 / 2) * (ω / χ) * (k * χ) ^ 2)
    (h2 : χ * (6 * k ^ 2) = -(1 / 2) * (ω / χ) * (k * χ) ^ 2)
    (h3 : E3 ω χ k 0 (k * χ) (k ^ 2 * χ)) :
    (ω = 12 ∧ ω = -12 ∧ ω = 20 / 9) ∧ False := by
  unfold E3 at h3
  have hχ_ne : χ ≠ 0 := ne_of_gt hχ
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hχ2k2 : χ ^ 2 * k ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 hχ_ne) hk2
  have hχ3k2 : χ ^ 3 * k ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 3 hχ_ne) hk2
  have hw1 : ω = 12 := by
    field_simp [hχ_ne] at h1
    have h' : (ω - 12) * (χ ^ 2 * k ^ 2) = 0 := by linear_combination -h1
    linarith [(mul_eq_zero.mp h').resolve_right hχ2k2]
  have hw2 : ω = -12 := by
    field_simp [hχ_ne] at h2
    have h' : (ω + 12) * (χ ^ 2 * k ^ 2) = 0 := by linear_combination h2
    linarith [(mul_eq_zero.mp h').resolve_right hχ2k2]
  have hw3 : ω = 20 / 9 := by
    field_simp [hχ_ne] at h3
    have h' : (9 * ω - 20) * (χ ^ 3 * k ^ 2) = 0 := by linear_combination h3
    linarith [(mul_eq_zero.mp h').resolve_right hχ3k2]
  exact ⟨⟨hw1, hw2, hw3⟩, by linarith⟩

/-! ## 3. Theorem W2c — The `s`-Family & Reality Floor `ω ≥ -4/3` (`GU_G4_4_IDENTIFICATION.md` §3) -/

/-- The `s`-family parameter relation `ω(s) = (12 + 8s) / s²` (`GU_G4_4` §3 :107). -/
noncomputable def omegaOfS (s : ℝ) : ℝ := (12 + 8 * s) / s ^ 2

/-- **Theorem W2c (`GU_G4_4_IDENTIFICATION.md` §3 :105–114): Exact `s`-Family Solution.**
For EVERY `s ≠ 0`, `χ ≠ 0`, and `σ'`, setting `σ'' = -(s + 4) σ'²`, `χ' = s σ' χ`,
`χ'' = (s σ'' + s² σ'²) χ`, and `ω = (12 + 8s)/s²` satisfies ALL THREE corrected vacuum
equations `(E1c)`, `(E2c)`, `(E3)` identically, with `□̂χ = 0`. -/
theorem theorem_W2c_s_family_solves_all_three
    {s χ σ' : ℝ} (hs : s ≠ 0) (hχ : χ ≠ 0) :
    let σ'' := -(s + 4) * σ' ^ 2
    let χ' := s * σ' * χ
    let χ'' := (s * σ'' + s ^ 2 * σ' ^ 2) * χ
    let ω := omegaOfS s
    boxChi σ' χ' χ'' = 0 ∧
    E1c ω χ σ' χ' ∧
    E2c ω χ σ' σ'' χ' χ'' ∧
    E3 ω χ σ' σ'' χ' χ'' := by
  dsimp only
  unfold boxChi E1c E2c E3 omegaOfS
  refine ⟨by ring, ?_, ?_, ?_⟩
  · field_simp [hs, hχ]; ring
  · field_simp [hs, hχ]; ring
  · field_simp [hs, hχ]; ring

/-- **W2c Reality Floor Theorem (`GU_G4_4_IDENTIFICATION.md` §3 :116–119).**
For EVERY `s ≠ 0`, `ω(s) = (12 + 8s) / s² ≥ -4/3`, with exact identity
`ω(s) + 4/3 = (4/3) * (s + 3)² / s²`, attaining its unique global minimum `-4/3` iff `s = -3`. -/
theorem theorem_W2c_reality_floor {s : ℝ} (hs : s ≠ 0) :
    omegaOfS s + 4 / 3 = (4 / 3) * (s + 3) ^ 2 / s ^ 2 ∧
    -4 / 3 ≤ omegaOfS s ∧
    (omegaOfS s = -4 / 3 ↔ s = -3) := by
  have hid : omegaOfS s + 4 / 3 = (4 / 3) * (s + 3) ^ 2 / s ^ 2 := by
    unfold omegaOfS
    field_simp [hs]
    ring
  have hnn : 0 ≤ (4 / 3 : ℝ) * (s + 3) ^ 2 / s ^ 2 := by positivity
  refine ⟨hid, by linarith, ?_⟩
  constructor
  · intro heq
    have h0 : (4 / 3 : ℝ) * (s + 3) ^ 2 / s ^ 2 = 0 := by linarith
    have hs2 : s ^ 2 ≠ 0 := pow_ne_zero 2 hs
    have hnum : (4 / 3 : ℝ) * (s + 3) ^ 2 = 0 := (div_eq_zero_iff.mp h0).resolve_right hs2
    have hsq : (s + 3) ^ 2 = 0 := (mul_eq_zero.mp hnum).resolve_left (by norm_num)
    have : s + 3 = 0 := pow_eq_zero hsq
    linarith
  · intro hs3
    subst hs3
    unfold omegaOfS
    norm_num

/-- Direct verification of both named W2c checkpoints (`GU_G4_4` §2 :76–83 & §3 :119–121):
(a) `s = 1, ω = 20` pre-registered control (`σ' = 1/(5y), σ'' = -1/(5y²)`),
(b) `s = -3, ω = -4/3` degenerate endpoint (`σ' = 1/v, σ'' = -1/v²`). -/
theorem w2c_named_controls {χ y v : ℝ} (hχ : χ ≠ 0) (hy : y ≠ 0) (hv : v ≠ 0) :
    -- Control (a): s = 1, ω = 20
    (E1c 20 χ (1 / (5 * y)) (χ / (5 * y)) ∧
     E2c 20 χ (1 / (5 * y)) (-1 / (5 * y ^ 2)) (χ / (5 * y)) (-4 * χ / (25 * y ^ 2)) ∧
     E3 20 χ (1 / (5 * y)) (-1 / (5 * y ^ 2)) (χ / (5 * y)) (-4 * χ / (25 * y ^ 2))) ∧
    -- Control (b): s = -3, ω = -4/3
    (E1c (-4 / 3) χ (1 / v) (-3 * χ / v) ∧
     E2c (-4 / 3) χ (1 / v) (-1 / v ^ 2) (-3 * χ / v) (12 * χ / v ^ 2) ∧
     E3 (-4 / 3) χ (1 / v) (-1 / v ^ 2) (-3 * χ / v) (12 * χ / v ^ 2)) := by
  unfold E1c E2c E3
  refine ⟨⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩⟩
  · field_simp [hχ, hy]; ring
  · field_simp [hχ, hy]; ring
  · field_simp [hχ, hy]; ring
  · field_simp [hχ, hv]; ring
  · field_simp [hχ, hv]; ring
  · field_simp [hχ, hv]; ring

/-! ## 4. G4-4 Disproof of G4-2's Retracted Mixed Solution (`GU_G4_4` §1 :33–45) -/

/-- **Numerical Disproof of G4-2's Mixed Solution (`GU_G4_4_IDENTIFICATION.md` §1 :33–45).**
On the G4-2 profile (`σ' = 1/u`, `e^(2σ) = Λ₄ u²/9`, `χ' = -2χ/u`, `χ'' = 6χ/u²`, `ω = 3`):
- Corrected 55 equation `(A)`: `LHS = χ (6 σ'² - 2 Λ₄ e^(-2σ)) = -12 χ / u²`,
  `RHS = -4 σ' χ' + (1/2)(ω/χ) χ'² = +14 χ / u²`, giving exact residual
  `LHS - RHS = -26 χ / u² ≠ 0` (for `χ > 0, u ≠ 0`).
- Omitted μν combination `χ'' + 3 σ' χ' = 0` identically (explaining the μν blind spot). -/
theorem g4_2_mixed_solution_disproved
    {χ u Λ₄ : ℝ} (hχ : 0 < χ) (hu : u ≠ 0) (hΛ : Λ₄ ≠ 0) :
    let σ' := 1 / u
    let exp2σ := Λ₄ * u ^ 2 / 9
    let χ' := -2 * χ / u
    let χ'' := 6 * χ / u ^ 2
    let ω : ℝ := 3
    let lhs55 := χ * (6 * σ' ^ 2 - 2 * Λ₄ / exp2σ)
    let rhs55 := -4 * σ' * χ' + (1 / 2) * (ω / χ) * χ' ^ 2
    lhs55 = -12 * χ / u ^ 2 ∧
    rhs55 = 14 * χ / u ^ 2 ∧
    lhs55 - rhs55 = -26 * χ / u ^ 2 ∧
    lhs55 ≠ rhs55 ∧
    χ'' + 3 * σ' * χ' = 0 := by
  dsimp only
  have hχ_ne : χ ≠ 0 := ne_of_gt hχ
  have hu2 : u ^ 2 ≠ 0 := pow_ne_zero 2 hu
  have hexp : Λ₄ * u ^ 2 / 9 ≠ 0 := div_ne_zero (mul_ne_zero hΛ hu2) (by norm_num)
  have hlhs : χ * (6 * (1 / u) ^ 2 - 2 * Λ₄ / (Λ₄ * u ^ 2 / 9)) = -12 * χ / u ^ 2 := by
    field_simp [hu, hΛ]
    ring
  have hrhs : -4 * (1 / u) * (-2 * χ / u) + (1 / 2) * (3 / χ) * (-2 * χ / u) ^ 2 =
      14 * χ / u ^ 2 := by
    field_simp [hχ_ne, hu]
    ring
  have hdiff : -12 * χ / u ^ 2 - 14 * χ / u ^ 2 = -26 * χ / u ^ 2 := by ring
  refine ⟨hlhs, hrhs, by rw [hlhs, hrhs, hdiff], ?_, ?_⟩
  · rw [hlhs, hrhs]
    intro heq
    have h0 : -26 * χ / u ^ 2 = 0 := by linarith
    have hnum : -26 * χ = 0 := (div_eq_zero_iff.mp h0).resolve_right hu2
    linarith
  · field_simp [hu]; ring

/-! ## 5. Corollary W4 — Cosmological Constant No-Go (`GU_G4_1` §6, `GU_G4_4` §3) -/

/-- **Corollary W4 (`GU_G4_1` §6 :137–145, `GU_G4_4` §3 :129–131).**
For constant `χ` and AdS warp `σ' = k, σ'' = 0` (`R̂ = -20 k²`):
(a) A bare cosmological constant leaves `(E3)` as `R̂ = -20 k² = 0 ⟹ k = 0`.
(b) A `χ`-weighted cosmological constant forces `Λ = -6 k²` from `(E1c)/(E2c)` AND
    `R̂ - 2 Λ = -20 k² - 2 Λ = 0` (`Λ = -10 k²`) from `(E3)` ⟹ `k = 0`. -/
theorem corollary_W4_cosmological_constant_nogo (k Λ : ℝ) :
    (ricciHat k 0 = 0 → k = 0) ∧
    (Λ = -6 * k ^ 2 → ricciHat k 0 - 2 * Λ = 0 → k = 0) := by
  unfold ricciHat
  constructor
  · intro h
    have hk2 : k ^ 2 = 0 := by linarith
    exact pow_eq_zero hk2
  · intro h1 h2
    have hk2 : k ^ 2 = 0 := by linarith
    exact pow_eq_zero hk2

end WekkSut.WarpDynamics
