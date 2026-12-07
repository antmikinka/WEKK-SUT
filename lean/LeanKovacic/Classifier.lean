import LeanKovacic.Exponents

/-!
# Automatic Kovacic Case 1/2/3/4 Classifier & Kernel Certificates (`LeanKovacic`)

Computable decision procedures operating directly on raw `RationalPotential` values (zero manual
exponent input!) and certifying `SL₂(ℂ)` Galois non-integrability or Liouvillian candidacy.
-/

namespace LeanKovacic

/-- Kovacic differential-Galois verdict computed automatically from a `RationalPotential`. -/
inductive KovacicVerdict
  | TrivialZero
  | Case1Candidate
  | Case2Candidate
  | Case3Candidate
  | CertifiedCase4SL2
  deriving Repr, DecidableEq

/-- Necessary pole/infinity parity condition for Kovacic Case 1 (reducible Borel subgroup):
every nonzero finite pole has order `1` or even order, and `ord_∞(r)` is even or `> 2`. -/
def passesCase1Parity (r : RationalPotential) : Bool :=
  match ordInf r with
  | none => true
  | some o =>
    let polesOk := r.poles.all fun p =>
      let ord := poleOrder p
      ord == 0 || ord == 1 || ord % 2 == 0
    let infOk := decide (2 < o) || (o % 2 == 0)
    polesOk && infOk

private def flatMapList {α β : Type} (f : α → List β) : List α → List β
  | [] => []
  | x :: xs => f x ++ flatMapList f xs

private def allCandidateSums (f : PoleLaurent → List ℤ) : List PoleLaurent → List ℤ
  | [] => [0]
  | p :: ps =>
    if poleOrder p == 0 then allCandidateSums f ps
    else
      let rest := allCandidateSums f ps
      flatMapList (fun e => rest.map (fun s => e + s)) (f p)

/-- Necessary condition for Kovacic Case 2 (`D_∞`): some tuple `(e_c, e_∞)` yields a nonnegative
integer trial degree `d = (e_∞ - ∑ e_c) / 2 ∈ ℤ_{\ge 0}`. -/
def passesCase2Degree (r : RationalPotential) : Bool :=
  match ordInf r with
  | none => true
  | some _ =>
    let sums := allCandidateSums case2PoleExponents r.poles
    let infExps := case2InfExponents r
    infExps.any fun eInf =>
      sums.any fun s => decide (0 ≤ eInf - s) && ((eInf - s) % 2 == 0)

/-- Necessary condition for Kovacic Case 3 (`A₄, S₄, A₅` at index `n ∈ {4, 6, 12}`):
all nonzero finite poles have order `≤ 2`, `ord_∞(r) ≥ 2`, and some tuple yields
`d = n (e_∞ - ∑ e_c) / 12 ∈ ℤ_{\ge 0}`. -/
def passesCase3DegreeForN (n : ℕ) (r : RationalPotential) : Bool :=
  match ordInf r with
  | none => true
  | some o =>
    let polesOk := r.poles.all fun p => decide (poleOrder p ≤ 2)
    let infOk := decide (2 ≤ o)
    if polesOk && infOk then
      let sums := allCandidateSums (case3PoleExponents n) r.poles
      let infExps := case3InfExponents n r
      infExps.any fun eInf =>
        sums.any fun s => decide (0 ≤ eInf - s) && (((n : ℤ) * (eInf - s)) % 12 == 0)
    else false

/-- Full Kovacic Case-3 filter across all three finite primitive groups `n ∈ {4, 6, 12}`. -/
def passesCase3Degree (r : RationalPotential) : Bool :=
  passesCase3DegreeForN 4 r || passesCase3DegreeForN 6 r || passesCase3DegreeForN 12 r

/-- Certified Kovacic Case-4 (`SL₂(ℂ)` non-integrability) verdict: Cases 1, 2, and 3 all fail. -/
def certifiesCase4SL2 (r : RationalPotential) : Bool :=
  (ordInf r).isSome && !passesCase1Parity r && !passesCase2Degree r && !passesCase3Degree r

/-- Top-level classifier sorting a nonzero `RationalPotential` into `Case1Candidate`,
`Case2Candidate`, `Case3Candidate`, or `CertifiedCase4SL2`. -/
def classifyPotential (r : RationalPotential) : KovacicVerdict :=
  if (ordInf r).isNone then .TrivialZero
  else if passesCase1Parity r then .Case1Candidate
  else if passesCase2Degree r then .Case2Candidate
  else if passesCase3Degree r then .Case3Candidate
  else .CertifiedCase4SL2

/-- **Theorem 6 (`LeanKovacic.certifies_classic_sl2_potentials`):**
Automatic `decide` certification of non-integrable (`SL₂(ℂ)`) potentials directly from raw
partial-fraction inputs: Airy (`r = x`), odd cubic (`r = x³`), WEKK-SUT pre-repair Case S
(`1/4 + 1/x³`), and WEKK-SUT pre-repair Case G (`1/4 + 1/x³ + (5/16)/(x-1)²`). -/
theorem certifies_classic_sl2_potentials :
    let airy : RationalPotential := ⟨[Frac.zero, Frac.one], []⟩
    let oddCubic : RationalPotential := ⟨[Frac.zero, Frac.zero, Frac.zero, Frac.one], []⟩
    let wekkCaseS : RationalPotential := ⟨[⟨1, 4⟩], [⟨Frac.zero, [Frac.zero, Frac.zero, Frac.one]⟩]⟩
    let wekkCaseG : RationalPotential :=
      ⟨[⟨1, 4⟩], [⟨Frac.zero, [Frac.zero, Frac.zero, Frac.one]⟩, ⟨Frac.one, [Frac.zero, ⟨5, 16⟩]⟩]⟩
    classifyPotential airy = .CertifiedCase4SL2 ∧ certifiesCase4SL2 airy = true ∧
    classifyPotential oddCubic = .CertifiedCase4SL2 ∧ certifiesCase4SL2 oddCubic = true ∧
    classifyPotential wekkCaseS = .CertifiedCase4SL2 ∧ certifiesCase4SL2 wekkCaseS = true ∧
    classifyPotential wekkCaseG = .CertifiedCase4SL2 ∧ certifiesCase4SL2 wekkCaseG = true := by
  decide

/-- **Theorem 7 (`LeanKovacic.certifies_fuchsian_case2_case3_kill`):**
For the three-pole Fuchsian potential `r(x) = 1/x² + 1/(x-1)² - 2/(x-2)²`, automatic Laurent
cancellation yields `ord_∞(r) = 3`, irrational quadratic roots `√5, √(-7) ∉ ℚ` collapse Case 2 and
Case 3 exponents to middle singletons, and both Case 2 and all three Case 3 groups (`n = 4, 6, 12`)
are rejected. -/
theorem certifies_fuchsian_case2_case3_kill :
    let fuchsian : RationalPotential :=
      ⟨[], [⟨Frac.zero, [Frac.zero, Frac.one]⟩,
            ⟨Frac.one, [Frac.zero, Frac.one]⟩,
            ⟨Frac.ofInt 2, [Frac.zero, Frac.ofInt (-2)]⟩]⟩
    ordInf fuchsian = some 3 ∧
    passesCase2Degree fuchsian = false ∧
    passesCase3DegreeForN 4 fuchsian = false ∧
    passesCase3DegreeForN 6 fuchsian = false ∧
    passesCase3DegreeForN 12 fuchsian = false := by
  decide

/-- **Theorem 8 (`LeanKovacic.accepts_repaired_wekk_slot_and_bessel_limits`):**
1. Defect-#8 repaired WEKK-SUT slot `r(x) = -3/(16x²) + (3/4)/x³` passes Case 2 automatically
   (`ord_∞ = 2`, `E_∞ = {2, 3, 1}`, `E₀ = {3}`, `d = 0`), yielding `Case2Candidate`;
2. Half-integer Bessel limit `ν = 1/2` (`r(x) = 1`) classifies as `Case1Candidate`;
3. Integer Bessel `ν = 0` (`r(x) = 1 - 1/(4x²)`) fails both Case 2 (`d = -1 < 0`) and Case 3. -/
theorem accepts_repaired_wekk_slot_and_bessel_limits :
    let wekkRepaired : RationalPotential := ⟨[], [⟨Frac.zero, [Frac.zero, ⟨-3, 16⟩, ⟨3, 4⟩]⟩]⟩
    let besselHalf : RationalPotential := ⟨[Frac.one], []⟩
    let besselZero : RationalPotential := ⟨[Frac.one], [⟨Frac.zero, [Frac.zero, ⟨-1, 4⟩]⟩]⟩
    classifyPotential wekkRepaired = .Case2Candidate ∧ certifiesCase4SL2 wekkRepaired = false ∧
    classifyPotential besselHalf = .Case1Candidate ∧
    passesCase2Degree besselZero = false ∧ passesCase3Degree besselZero = false := by
  decide

end LeanKovacic
