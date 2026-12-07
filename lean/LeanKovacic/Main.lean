import LeanKovacic

/-!
# `leankovacic` Native CLI Tool (Pure Lean 4)

Runs the certified `LeanKovacic` classifier directly on factored rational potentials `r(x) ∈ ℚ(x)`
and prints `ord_∞(r)`, Case 1/2/3 filters, exponent lists, and `SL₂(ℂ)` Galois verdicts.
-/

open LeanKovacic

private def verdictStr : KovacicVerdict → String
  | .TrivialZero => "TrivialZero (r ≡ 0)"
  | .Case1Candidate => "Case1Candidate (reducible / Borel candidate)"
  | .Case2Candidate => "Case2Candidate (dihedral D_∞ candidate)"
  | .Case3Candidate => "Case3Candidate (finite A₄/S₄/A₅ candidate)"
  | .CertifiedCase4SL2 => "CertifiedCase4SL2 (NON-INTEGRABLE over ℂ⟨x⟩, Gal = SL₂(ℂ))"

private def fmtFrac (f : Frac) : String :=
  if f.den == 1 then toString f.num else s!"{f.num}/{f.den}"

private def reportPotential (label : String) (r : RationalPotential) : IO Unit := do
  let oi := match ordInf r with
    | some z => s!"{z}"
    | none => "none"
  let einf2 := case2InfExponents r
  let poles2 := r.poles.map fun p => (fmtFrac p.loc, poleOrder p, case2PoleExponents p)
  IO.println s!"[{label}]"
  IO.println s!"  ord_∞          = {oi}"
  IO.println s!"  poles (c,o,E₂) = {repr poles2}"
  IO.println s!"  E_∞ (Case 2)   = {repr einf2}"
  IO.println s!"  Case1Parity    = {passesCase1Parity r}, Case2Deg = {passesCase2Degree r}, Case3Deg(4,6,12) = ({passesCase3DegreeForN 4 r},{passesCase3DegreeForN 6 r},{passesCase3DegreeForN 12 r})"
  IO.println s!"  Verdict        = {verdictStr (classifyPotential r)}"

def main (_args : List String) : IO UInt32 := do
  IO.println "=== LeanKovacic v0.1.0 — Certified Differential-Galois Kovacic Engine (Lean 4) ==="
  reportPotential "Airy: r(x) = x" ⟨[Frac.zero, Frac.one], []⟩
  reportPotential "Odd Cubic: r(x) = x^3" ⟨[Frac.zero, Frac.zero, Frac.zero, Frac.one], []⟩
  reportPotential "Bessel nu=1/2: r(x) = 1" ⟨[Frac.one], []⟩
  reportPotential "Bessel nu=0: r(x) = 1 - 1/(4 x^2)" ⟨[Frac.one], [⟨Frac.zero, [Frac.zero, ⟨-1, 4⟩]⟩]⟩
  reportPotential "Fuchsian 3-Pole: 1/x^2 + 1/(x-1)^2 - 2/(x-2)^2"
    ⟨[], [⟨Frac.zero, [Frac.zero, Frac.one]⟩,
          ⟨Frac.one, [Frac.zero, Frac.one]⟩,
          ⟨Frac.ofInt 2, [Frac.zero, Frac.ofInt (-2)]⟩]⟩
  reportPotential "WEKK-SUT Case S (pre-repair): 1/4 + 1/x^3"
    ⟨[⟨1, 4⟩], [⟨Frac.zero, [Frac.zero, Frac.zero, Frac.one]⟩]⟩
  reportPotential "WEKK-SUT Case G (pre-repair): 1/4 + 1/x^3 + (5/16)/(x-1)^2"
    ⟨[⟨1, 4⟩], [⟨Frac.zero, [Frac.zero, Frac.zero, Frac.one]⟩, ⟨Frac.one, [Frac.zero, ⟨5, 16⟩]⟩]⟩
  reportPotential "WEKK-SUT Repaired Slot (a=1): -3/(16 x^2) + 3/(4 x^3)"
    ⟨[], [⟨Frac.zero, [Frac.zero, ⟨-3, 16⟩, ⟨3, 4⟩]⟩]⟩
  return 0
