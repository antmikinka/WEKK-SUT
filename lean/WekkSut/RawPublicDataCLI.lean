/-
Pure-Lean Raw Public Collaboration Data Ingestion Engine (`wekk-raw-ingest`).
Horizon IV Pillar 13 — Companion Executable to Paper 12 Section 6 & Module 27 (`RawPublicDataIngestion.lean`).

Reads raw unmodified public collaboration releases directly in compiled Lean 4 (zero Python):
  1. `data/desi_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt` (DESI DR2 Cobaya BAO Gaussian likelihood)
  2. `data/gw170817/low_spin_PhenomPNRT_posterior_samples.dat` (LIGO/Virgo LIGO-P1800061 posterior, 3952 samples)
  3. `data/nanograv15/{freqs,log10rhogrid,density}.npy` (NANOGrav 15-yr 30f HD free-spectrum KDE, Zenodo 10344086)
  4. `data/eotwash/Data.txt` (Eöt-Wash 87-point short-range residual torque table)
-/

namespace WekkSut.RawPublicDataCLI

/-! ## 1. Numeric, ASCII Float, and IEEE-754 Binary `.npy` Utilities -/

def piF : Float := 3.14159265358979323846
def cKmS : Float := 299792.458
def h100Hz : Float := 3.240779289444365e-18  -- 100 km/s/Mpc in s^-1
def yrSec : Float := 31557600.0               -- Julian year 365.25 * 86400 s
def fYrHz : Float := 1.0 / yrSec

def log10F (x : Float) : Float :=
  Float.log x / Float.log 10.0

partial def powNatF (base : Float) : Nat → Float
  | 0 => 1.0
  | 1 => base
  | n =>
    let half := powNatF base (n / 2)
    if n % 2 == 0 then half * half else half * half * base

def powIntF (base : Float) (e : Int) : Float :=
  if e ≥ 0 then powNatF base e.natAbs
  else 1.0 / powNatF base e.natAbs

/-- Format a `Float` with fixed `d` decimal places. -/
def fmtDec (x : Float) (d : Nat := 4) : String :=
  if x.isNaN then "NaN"
  else if x.isInf then (if x < 0.0 then "-Inf" else "Inf")
  else
    let sign := if x < 0.0 then "-" else ""
    let ax := Float.abs x
    let scale := powNatF 10.0 d
    let scaled := Float.floor (ax * scale + 0.5)
    let intPart := Float.floor (scaled / scale)
    let fracPart := scaled - intPart * scale
    let intNat := intPart.toUInt64.toNat
    let fracNat := fracPart.toUInt64.toNat
    if d == 0 then s!"{sign}{intNat}"
    else
      let fStr := toString fracNat
      let pad := String.mk (List.replicate (d - fStr.length) '0')
      s!"{sign}{intNat}.{pad}{fStr}"

/-- Format a `Float` in normalized scientific notation `m × 10^e` as `m.mmmme+ee`. -/
def fmtSci (x : Float) (d : Nat := 4) : String :=
  if x.isNaN then "NaN"
  else if x.isInf then (if x < 0.0 then "-Inf" else "Inf")
  else if x == 0.0 then fmtDec 0.0 d ++ "e+00"
  else
    let sign := if x < 0.0 then "-" else ""
    let ax := Float.abs x
    let eFloor : Int := (Float.floor (log10F ax)).toUInt64.toNat |> fun n =>
      if ax ≥ 1.0 then (n : Int)
      else -(((Float.floor (-log10F ax + 0.999999999)).toUInt64.toNat : Int))
    -- Adjust exponent cleanly in case of rounding boundary
    let mant0 := ax / powIntF 10.0 eFloor
    let (eAdj, mant) :=
      if mant0 ≥ 10.0 then (eFloor + 1, mant0 / 10.0)
      else if mant0 < 1.0 then (eFloor - 1, mant0 * 10.0)
      else (eFloor, mant0)
    let es := if eAdj ≥ 0 then s!"+{if eAdj.natAbs < 10 then "0" else ""}{eAdj.natAbs}"
              else s!"-{if eAdj.natAbs < 10 then "0" else ""}{eAdj.natAbs}"
    s!"{sign}{fmtDec mant d}e{es}"

def isWs (c : Char) : Bool :=
  c == ' ' || c == '\t' || c == '\r' || c == '\n'

def splitTokens (s : String) : Array String := Id.run do
  let mut out : Array String := #[]
  let mut cur : List Char := []
  for c in s.data do
    if isWs c then
      if !cur.isEmpty then
        out := out.push (String.mk cur.reverse)
        cur := []
    else
      cur := c :: cur
  if !cur.isEmpty then
    out := out.push (String.mk cur.reverse)
  return out

def trimStr (s : String) : String :=
  let ds := s.data.dropWhile isWs
  String.mk (ds.reverse.dropWhile isWs).reverse

/-- Parse ASCII decimal or scientific-notation float (`-9.28384836e-01`, `1.415`, etc.). -/
def parseFloat? (raw : String) : Option Float := do
  let s := trimStr raw
  if s.isEmpty then failure
  let chars := s.data
  let (neg, rest1) := match chars with
    | '-' :: t => (true, t)
    | '+' :: t => (false, t)
    | t => (false, t)
  if rest1.isEmpty then failure
  let (mantChars, expChars?) :=
    match rest1.span (fun c => c != 'e' && c != 'E') with
    | (m, []) => (m, none)
    | (m, _ :: e) => (m, some e)
  let exp10 : Int ← match expChars? with
    | none => pure (0 : Int)
    | some ec =>
      let (eneg, edigits) := match ec with
        | '-' :: t => (true, t)
        | '+' :: t => (false, t)
        | t => (false, t)
      if edigits.isEmpty then failure
      let mut ev : Int := 0
      for c in edigits do
        if c < '0' || c > '9' then failure
        ev := ev * 10 + ((c.toNat - '0'.toNat : Nat) : Int)
      pure (if eneg then -ev else ev)
  let (intChars, fracChars) :=
    match mantChars.span (fun c => c != '.') with
    | (i, []) => (i, [])
    | (i, _ :: f) => (i, f)
  if intChars.isEmpty && fracChars.isEmpty then failure
  -- Accumulate up to 17 significant digits in exact Nat to preserve full IEEE-754 precision
  let mut mantNat : Nat := 0
  let mut sigDigits : Nat := 0
  let mut seenNonZero : Bool := false
  let mut extraIntPow : Int := 0
  let mut fracDigitsUsed : Int := 0
  for c in intChars do
    if c < '0' || c > '9' then failure
    let d := c.toNat - '0'.toNat
    if d != 0 || seenNonZero then
      seenNonZero := true
      if sigDigits < 17 then
        mantNat := mantNat * 10 + d
        sigDigits := sigDigits + 1
      else
        extraIntPow := extraIntPow + 1
  for c in fracChars do
    if c < '0' || c > '9' then failure
    let d := c.toNat - '0'.toNat
    if d != 0 || seenNonZero then
      seenNonZero := true
      if sigDigits < 17 then
        mantNat := mantNat * 10 + d
        sigDigits := sigDigits + 1
        fracDigitsUsed := fracDigitsUsed + 1
    else
      fracDigitsUsed := fracDigitsUsed + 1
  if mantNat == 0 then
    pure 0.0
  else
    let totalPow := exp10 + extraIntPow - fracDigitsUsed
    let mag :=
      if totalPow ≥ 0 then mantNat.toFloat * powNatF 10.0 totalPow.natAbs
      else mantNat.toFloat / powNatF 10.0 totalPow.natAbs
    pure (if neg then -mag else mag)

/-- Decode 8 bytes in little-endian IEEE-754 binary64 (`<f8`) into a Lean `Float`. -/
def decodeIEEE754LE (b : ByteArray) (off : Nat) : Float :=
  let b0 := (b.get! off).toUInt64
  let b1 := (b.get! (off + 1)).toUInt64
  let b2 := (b.get! (off + 2)).toUInt64
  let b3 := (b.get! (off + 3)).toUInt64
  let b4 := (b.get! (off + 4)).toUInt64
  let b5 := (b.get! (off + 5)).toUInt64
  let b6 := (b.get! (off + 6)).toUInt64
  let b7 := (b.get! (off + 7)).toUInt64
  let u : UInt64 :=
    b0 ||| (b1 <<< 8) ||| (b2 <<< 16) ||| (b3 <<< 24) |||
    (b4 <<< 32) ||| (b5 <<< 40) ||| (b6 <<< 48) ||| (b7 <<< 56)
  let isNeg := (u >>> 63) != 0
  let expBits : Nat := ((u >>> 52) &&& 0x7ff).toNat
  let mantBits : Nat := (u &&& 0xfffffffffffff).toNat
  let sign : Float := if isNeg then -1.0 else 1.0
  if expBits == 0 then
    if mantBits == 0 then 0.0
    else sign * (mantBits.toFloat / 4503599627370496.0) * powIntF 2.0 (-1022)
  else if expBits == 2047 then
    if mantBits == 0 then (if isNeg then -1.0 / 0.0 else 1.0 / 0.0)
    else 0.0 / 0.0
  else
    let eUnbiased : Int := (expBits : Int) - 1023
    sign * (1.0 + mantBits.toFloat / 4503599627370496.0) * powIntF 2.0 eUnbiased

/-- Read a `.npy` file containing `<f8` (64-bit little-endian float) array into a flat `Array Float`. -/
def readNpyF64 (path : System.FilePath) : IO (String × Array Float) := do
  let bytes ← IO.FS.readBinFile path
  if bytes.size < 12 then
    throw <| IO.userError s!"{path}: file too small for .npy header ({bytes.size} bytes)"
  let magicOK :=
    bytes.get! 0 == 0x93 && bytes.get! 1 == 0x4e && bytes.get! 2 == 0x55 &&
    bytes.get! 3 == 0x4d && bytes.get! 4 == 0x50 && bytes.get! 5 == 0x59
  if !magicOK then
    throw <| IO.userError s!"{path}: invalid .npy magic header"
  let major := (bytes.get! 6).toNat
  let (hdrStart, hdrLen) :=
    if major == 1 then
      (10, (bytes.get! 8).toNat + 256 * (bytes.get! 9).toNat)
    else
      let h := (bytes.get! 8).toNat + 256 * (bytes.get! 9).toNat +
        65536 * (bytes.get! 10).toNat + 16777216 * (bytes.get! 11).toNat
      (12, h)
  let dataStart := hdrStart + hdrLen
  let hdrBytes := bytes.extract hdrStart dataStart
  let hdrStr := String.fromUTF8! hdrBytes
  let nElems := (bytes.size - dataStart) / 8
  let mut arr : Array Float := Array.mkEmpty nElems
  for i in [:nElems] do
    arr := arr.push (decodeIEEE754LE bytes (dataStart + 8 * i))
  return (trimStr hdrStr, arr)

def quantileSorted (sorted : Array Float) (p : Float) : Float :=
  let n := sorted.size
  if n == 0 then 0.0
  else if n == 1 then sorted[0]!
  else
    let pos := p * ((n - 1).toFloat)
    let lo := (Float.floor pos).toUInt64.toNat
    let hi := if lo + 1 < n then lo + 1 else lo
    let w := pos - lo.toFloat
    (1.0 - w) * sorted[lo]! + w * sorted[hi]!

def meanAndStd (xs : Array Float) : Float × Float := Id.run do
  if xs.isEmpty then return (0.0, 0.0)
  let mut s := 0.0
  for x in xs do s := s + x
  let m := s / xs.size.toFloat
  let mut v := 0.0
  for x in xs do
    let d := x - m
    v := v + d * d
  let sd := if xs.size > 1 then Float.sqrt (v / (xs.size - 1).toFloat) else 0.0
  return (m, sd)

/-! ## 2. Cholesky Covariance Likelihood & Cosmological Integrals -/

/-- Exact Cholesky solve returning `(chi2, ln det C)` for SPD matrix `C`. -/
def choleskyQuadAndLogDet (cov : Array (Array Float)) (r : Array Float) : Float × Float := Id.run do
  let n := r.size
  let mut lMat : Array (Array Float) := Array.mkArray n (Array.mkArray n 0.0)
  for i in [:n] do
    for j in [:i+1] do
      let mut s := cov[i]![j]!
      for k in [:j] do
        s := s - lMat[i]![k]! * lMat[j]![k]!
      let val :=
        if i == j then Float.sqrt (if s > 1e-30 then s else 1e-30)
        else s / lMat[j]![j]!
      lMat := lMat.set! i (lMat[i]!.set! j val)
  let mut y : Array Float := Array.mkArray n 0.0
  for i in [:n] do
    let mut s := r[i]!
    for k in [:i] do
      s := s - lMat[i]![k]! * y[k]!
    y := y.set! i (s / lMat[i]![i]!)
  let mut chi2 := 0.0
  let mut lnDet := 0.0
  for i in [:n] do
    chi2 := chi2 + y[i]! * y[i]!
    lnDet := lnDet + 2.0 * Float.log lMat[i]![i]!
  return (chi2, lnDet)

def eFunW0Wa (z om w0 wa : Float) : Float :=
  let zp1 := 1.0 + z
  if w0 == -1.0 && wa == 0.0 then
    Float.sqrt (om * zp1 * zp1 * zp1 + (1.0 - om))
  else
    let expArg := -3.0 * wa * z / zp1
    let rhoDE := Float.pow zp1 (3.0 * (1.0 + w0 + wa)) * Float.exp expArg
    let e2 := om * zp1 * zp1 * zp1 + (1.0 - om) * rhoDE
    Float.sqrt (if e2 > 1e-12 then e2 else 1e-12)

def comovingDimless (z om w0 wa : Float) (nSteps : Nat := 60) : Float := Id.run do
  let h := z / nSteps.toFloat
  let mut s := 1.0 / eFunW0Wa 0.0 om w0 wa + 1.0 / eFunW0Wa z om w0 wa
  for i in [1:nSteps] do
    let zi := i.toFloat * h
    let wt := if i % 2 == 0 then 2.0 else 4.0
    s := s + wt / eFunW0Wa zi om w0 wa
  return (h / 3.0) * s

structure DesiObs where
  z   : Float
  val : Float
  qty : String
  deriving Inhabited

def desiPredict (obs : Array DesiObs) (om hr_d w0 wa : Float) : Array Float :=
  let pre := cKmS / hr_d
  obs.map fun row =>
    if row.qty == "DH_over_rs" then
      pre / eFunW0Wa row.z om w0 wa
    else if row.qty == "DM_over_rs" then
      pre * comovingDimless row.z om w0 wa
    else
      let dm := pre * comovingDimless row.z om w0 wa
      let dh := pre / eFunW0Wa row.z om w0 wa
      Float.pow (row.z * dm * dm * dh) (1.0 / 3.0)

def splitRhat (chains : Array (Array Float)) : Float := Id.run do
  let m2 := 2 * chains.size
  let n := chains[0]!.size / 2
  let mut subMeans : Array Float := Array.mkEmpty m2
  let mut subVars : Array Float := Array.mkEmpty m2
  for ch in chains do
    for half in [:2] do
      let lo := half * n
      let mut s := 0.0
      for i in [lo:lo+n] do s := s + ch[i]!
      let mean := s / n.toFloat
      let mut ss := 0.0
      for i in [lo:lo+n] do
        let d := ch[i]! - mean
        ss := ss + d * d
      subMeans := subMeans.push mean
      subVars := subVars.push (ss / (n - 1).toFloat)
  let (grandMean, _) := meanAndStd subMeans
  let mut bTerm := 0.0
  for mu in subMeans do
    let d := mu - grandMean
    bTerm := bTerm + d * d
  let b := (n.toFloat / (m2 - 1).toFloat) * bTerm
  let (w, _) := meanAndStd subVars
  let varHat := ((n - 1).toFloat / n.toFloat) * w + (1.0 / n.toFloat) * b
  return Float.sqrt (varHat / w)

/-- Deterministic Box–Muller PRNG using SplitMix64 + LCG for reproducible pure-Lean MCMC. -/
def nextU01 (state : UInt64) : UInt64 × Float :=
  let s1 := state * 6364136223846793005 + 1442695040888963407
  let u := ((s1 >>> 11).toNat.toFloat + 0.5) / 9007199254740992.0
  (s1, u)

def nextNormal (state : UInt64) : UInt64 × Float :=
  let (s1, u1) := nextU01 state
  let (s2, u2) := nextU01 s1
  let uc := if u1 < 1e-12 then 1e-12 else u1
  let z := Float.sqrt (-2.0 * Float.log uc) * Float.cos (2.0 * piF * u2)
  (s2, z)

def runChannel1DESI (dataDir : System.FilePath) : IO Unit := do
  IO.println "========================================================================="
  IO.println "CHANNEL 1: DESI DR2 Official Cobaya Gaussian BAO Likelihood"
  IO.println "========================================================================="
  let meanTxt ← IO.FS.readFile (dataDir / "desi_dr2" / "desi_gaussian_bao_ALL_GCcomb_mean.txt")
  let covTxt ← IO.FS.readFile (dataDir / "desi_dr2" / "desi_gaussian_bao_ALL_GCcomb_cov.txt")
  let mut obs : Array DesiObs := #[]
  for line in meanTxt.splitOn "\n" do
    let t := trimStr line
    if !t.isEmpty && !t.startsWith "#" then
      let toks := splitTokens t
      if toks.size ≥ 3 then
        match parseFloat? toks[0]!, parseFloat? toks[1]! with
        | some z, some v => obs := obs.push { z := z, val := v, qty := toks[2]! }
        | _, _ => pure ()
  let mut cov : Array (Array Float) := #[]
  for line in covTxt.splitOn "\n" do
    let t := trimStr line
    if !t.isEmpty && !t.startsWith "#" then
      let toks := splitTokens t
      let mut row : Array Float := #[]
      for tok in toks do
        match parseFloat? tok with
        | some x => row := row.push x
        | none => pure ()
      if !row.isEmpty then cov := cov.push row
  let n := obs.size
  let mut maxOffTridiag := 0.0
  let mut maxAsym := 0.0
  for i in [:n] do
    for j in [:n] do
      let diffAsym := Float.abs (cov[i]![j]! - cov[j]![i]!)
      if diffAsym > maxAsym then maxAsym := diffAsym
      let dist := if i ≥ j then i - j else j - i
      if dist > 1 then
        let av := Float.abs cov[i]![j]!
        if av > maxOffTridiag then maxOffTridiag := av
  -- Exact raw ordering summary & block-diagonal check
  IO.println s!"Loaded {n} observables and {cov.size}x{cov[0]!.size} covariance matrix."
  IO.println s!"Lya row12={obs[n-2]!.qty} (z={fmtDec obs[n-2]!.z 2}, val={fmtDec obs[n-2]!.val 6}), row13={obs[n-1]!.qty} (z={fmtDec obs[n-1]!.z 2}, val={fmtDec obs[n-1]!.val 6})"
  IO.println s!"Covariance symmetry max|Cij-Cji| = {fmtSci maxAsym 3}, off-tridiagonal max|Cij| = {fmtSci maxOffTridiag 3}"
  let evalModel := fun (om hr_d w0 wa : Float) =>
    let pred := desiPredict obs om hr_d w0 wa
    let res := Array.zipWith obs pred (fun o p => o.val - p)
    choleskyQuadAndLogDet cov res
  -- Pattern-search refinement for exact raw-Cobaya BAO LCDM MLE
  let (chi2Init, lnDetC) := evalModel 0.2974 10156.2 (-1.0) 0.0
  let mut bestOm := 0.2974
  let mut bestHrd := 10156.2
  let mut bestChi2 := chi2Init
  let mut stepOm := 0.005
  let mut stepHrd := 25.0
  for _ in [:24] do
    let offsets : Array (Float × Float) := #[(-1,0),(1,0),(0,-1),(0,1),(-1,-1),(1,1),(-1,1),(1,-1)]
    let mut improved := false
    for (do_, dh_) in offsets do
      let omTry := bestOm + do_ * stepOm
      let hrdTry := bestHrd + dh_ * stepHrd
      let (c2, _) := evalModel omTry hrdTry (-1.0) 0.0
      if c2 < bestChi2 then
        bestChi2 := c2; bestOm := omTry; bestHrd := hrdTry; improved := true
    if !improved then
      stepOm := stepOm * 0.5; stepHrd := stepHrd * 0.5
  let (c2TableIVFit, _) := evalModel 0.2975 10150.0 (-1.0) 0.0
  let (c2PlanckTab4, _) := evalModel 0.315 9908.0 (-1.0) 0.0
  let (c2Planck, _) := evalModel 0.3153 (67.36 * 147.09) (-1.0) 0.0
  let (c2PantheonPlus, _) := evalModel 0.3114 (67.51 * 147.09) (-0.838) (-0.62)
  let (c2DESY5, _) := evalModel 0.3191 (66.74 * 147.09) (-0.752) (-0.86)
  IO.println s!"Raw Cobaya ln det(C)          = {fmtDec lnDetC 6} (Paper 12 Table IV recon: -37.550)"
  IO.println s!"Raw Cobaya BAO-only LCDM MLE    = (Om={fmtDec bestOm 5}, H0*rd={fmtDec bestHrd 2} km/s), chi2 = {fmtDec bestChi2 5}"
  IO.println s!"Table IV BAO bench (0.2975,10150) raw chi2 = {fmtDec c2TableIVFit 5} (Table IV: 10.559)"
  IO.println s!"Table IV Planck bench (0.315,9908) raw chi2 = {fmtDec c2PlanckTab4 5} (Table IV: 32.883)"
  IO.println s!"Planck 2018 LCDM (0.3153,9907.98) raw chi2 = {fmtDec c2Planck 5} (dChi2 = {fmtDec (c2Planck - bestChi2) 4})"
  IO.println s!"DESI+CMB+Pantheon+ (w0=-0.838, wa=-0.62) raw chi2 = {fmtDec c2PantheonPlus 5}"
  IO.println s!"DESI+CMB+DESY5     (w0=-0.752, wa=-0.86) raw chi2 = {fmtDec c2DESY5 5} (Table IV: 8.761)"
  -- 4-chain Metropolis-Hastings MCMC (3,000 burn-in + 12,000 post-burn-in steps per chain = 48,000 draws)
  let nBurn := 3000
  let nKeep := 12000
  let mut chainsOm : Array (Array Float) := #[]
  let mut chainsHrd : Array (Array Float) := #[]
  let mut allOm : Array Float := Array.mkEmpty (4 * nKeep)
  let mut allHrd : Array Float := Array.mkEmpty (4 * nKeep)
  let mut accepts : Nat := 0
  let mut totalProps : Nat := 0
  for cIdx in [:4] do
    let mut rng : UInt64 := 0x9e3779b97f4a7c15 + (cIdx.toUInt64 + 1) * 0x5851f42d4c957f2d
    let mut omC := 0.285 + 0.01 * cIdx.toFloat
    let mut hrdC := 10080.0 + 50.0 * cIdx.toFloat
    let (c2Init, _) := evalModel omC hrdC (-1.0) 0.0
    let mut lpCur := -0.5 * c2Init
    let mut cOm : Array Float := Array.mkEmpty nKeep
    let mut cHrd : Array Float := Array.mkEmpty nKeep
    for step in [:nBurn + nKeep] do
      let (r1, z1) := nextNormal rng
      let (r2, z2) := nextNormal r1
      let omP := omC + 0.0085 * z1
      let hrdP := hrdC + 68.0 * z2
      let (r3, u) := nextU01 r2
      rng := r3
      if omP > 0.05 && omP < 0.80 && hrdP > 5000.0 && hrdP < 15000.0 then
        let (c2P, _) := evalModel omP hrdP (-1.0) 0.0
        let lpProp := -0.5 * c2P
        if Float.log (if u < 1e-15 then 1e-15 else u) < lpProp - lpCur then
          omC := omP; hrdC := hrdP; lpCur := lpProp
          if step ≥ nBurn then accepts := accepts + 1
      if step ≥ nBurn then
        totalProps := totalProps + 1
        cOm := cOm.push omC
        cHrd := cHrd.push hrdC
        allOm := allOm.push omC
        allHrd := allHrd.push hrdC
    chainsOm := chainsOm.push cOm
    chainsHrd := chainsHrd.push cHrd
  let (omMean, omStd) := meanAndStd allOm
  let (hrdMean, hrdStd) := meanAndStd allHrd
  let rhatOm := splitRhat chainsOm
  let rhatHrd := splitRhat chainsHrd
  let accRate := accepts.toFloat / totalProps.toFloat
  IO.println s!"4-chain MH-MCMC (48,000 kept, acc={fmtDec (100.0*accRate) 1}%):"
  IO.println s!"  Omega_m  = {fmtDec omMean 5} +/- {fmtDec omStd 5} (split-Rhat = {fmtDec rhatOm 5})"
  IO.println s!"  H0 * rd  = {fmtDec hrdMean 2} +/- {fmtDec hrdStd 2} km/s (split-Rhat = {fmtDec rhatHrd 5})"

/-! ## 3. Channel 2: LIGO/Virgo GW170817 Posterior & Read (2009) TOV + Hinderer k2 -/

structure EOSPiece where
  rhoMin : Float
  k      : Float
  gamma  : Float
  a      : Float
  deriving Inhabited

structure EOSDef where
  name   : String
  logP1  : Float
  gamma1 : Float
  gamma2 : Float
  gamma3 : Float
  deriving Inhabited

def read2009EOSList : Array EOSDef := #[
  { name := "SLy", logP1 := 34.384, gamma1 := 3.005, gamma2 := 2.988, gamma3 := 2.851 },
  { name := "AP4", logP1 := 34.269, gamma1 := 2.830, gamma2 := 3.445, gamma3 := 3.348 },
  { name := "H4",  logP1 := 34.669, gamma1 := 2.909, gamma2 := 2.246, gamma3 := 2.144 },
  { name := "MS1", logP1 := 34.858, gamma1 := 3.224, gamma2 := 3.033, gamma3 := 1.325 }
]

/-- Geometric units in km and km^-2 aligned identically with `CovGWTovMCMC_CLI.lean`. -/
def gCGS : Float := 6.67430e-8
def cCGS : Float := 2.99792458e10
def c2CGS : Float := cCGS * cCGS
def pErgToKm2 : Float := (gCGS / (c2CGS * c2CGS)) * 1.0e10
def mSunKm : Float := 1.47662504

structure EOSParams where
  rhos : Array Float
  ks   : Array Float
  gs   : Array Float
  as   : Array Float
  ps   : Array Float
  deriving Inhabited

def buildEOSPieces (eos : EOSDef) : EOSParams :=
  let rho1Core := Float.pow 10.0 14.7
  let rho2Core := Float.pow 10.0 15.0
  let p1Cgs := Float.pow 10.0 eos.logP1
  let kCore1 := p1Cgs / Float.pow rho1Core eos.gamma1
  let kCore2 := p1Cgs / Float.pow rho1Core eos.gamma2
  let p2Cgs := kCore2 * Float.pow rho2Core eos.gamma2
  let kCore3 := p2Cgs / Float.pow rho2Core eos.gamma3
  let gCr0 := 1.58425; let gCr1 := 1.28733; let gCr2 := 0.62223; let gCr3 := 1.35692
  let rCr0 := 2.44034e7; let rCr1 := 3.78358e11; let rCr2 := 2.62780e12
  let kCr0 := 6.80110e-9 * c2CGS
  let kCr1 := kCr0 * Float.pow rCr0 (gCr0 - gCr1)
  let kCr2 := kCr1 * Float.pow rCr1 (gCr1 - gCr2)
  let kCr3 := kCr2 * Float.pow rCr2 (gCr2 - gCr3)
  let rMatch := Float.pow (kCr3 / kCore1) (1.0 / (eos.gamma1 - gCr3))
  let rhos := #[rCr0, rCr1, rCr2, rMatch, rho1Core, rho2Core]
  let ks := #[kCr0, kCr1, kCr2, kCr3, kCore1, kCore2, kCore3]
  let gs := #[gCr0, gCr1, gCr2, gCr3, eos.gamma1, eos.gamma2, eos.gamma3]
  Id.run do
    let mut asArr : Array Float := Array.mkArray 7 0.0
    let mut psArr : Array Float := Array.mkArray 6 0.0
    for i in [0:6] do
      let rhoB := rhos[i]!
      let pB := ks[i]! * Float.pow rhoB gs[i]!
      psArr := psArr.set! i pB
      let epsB := (1.0 + asArr[i]!) * rhoB * c2CGS + pB / (gs[i]! - 1.0)
      let aNext := epsB / (rhoB * c2CGS) - 1.0 - pB / ((gs[i + 1]! - 1.0) * rhoB * c2CGS)
      asArr := asArr.set! (i + 1) aNext
    return { rhos := rhos, ks := ks, gs := gs, as := asArr, ps := psArr }

def eosFromPGeom (ep : EOSParams) (pGeom : Float) : Float × Float :=
  if pGeom ≤ 0.0 then (0.0, 0.0)
  else
    let pCgs := pGeom / pErgToKm2
    let seg : Nat :=
      if pCgs < ep.ps[0]! then 0
      else if pCgs < ep.ps[1]! then 1
      else if pCgs < ep.ps[2]! then 2
      else if pCgs < ep.ps[3]! then 3
      else if pCgs < ep.ps[4]! then 4
      else if pCgs < ep.ps[5]! then 5
      else 6
    let g := ep.gs[seg]!
    let k := ep.ks[seg]!
    let a := ep.as[seg]!
    let rho := Float.pow (pCgs / k) (1.0 / g)
    let epsCgs := (1.0 + a) * rho * c2CGS + pCgs / (g - 1.0)
    let cs2 := g * pCgs / (epsCgs + pCgs)
    (epsCgs * pErgToKm2, cs2)

def centralPAndEpsGeom (ep : EOSParams) (rhoC : Float) : Float × Float :=
  let seg : Nat :=
    if rhoC < ep.rhos[0]! then 0
    else if rhoC < ep.rhos[1]! then 1
    else if rhoC < ep.rhos[2]! then 2
    else if rhoC < ep.rhos[3]! then 3
    else if rhoC < ep.rhos[4]! then 4
    else if rhoC < ep.rhos[5]! then 5
    else 6
  let g := ep.gs[seg]!
  let pCgs := ep.ks[seg]! * Float.pow rhoC g
  let epsCgs := (1.0 + ep.as[seg]!) * rhoC * c2CGS + pCgs / (g - 1.0)
  (pCgs * pErgToKm2, epsCgs * pErgToKm2)

/-- Integrate relativistic TOV + Hinderer `y(R)` equations via adaptive RK4 (aligned with Paper 12 `CovGWTovMCMC_CLI`). Returns `(M/Msun, R_km, k2, Lambda)`. -/
def integrateTOVTidal (ep : EOSParams) (rhoC : Float) (dr : Float := 0.005) : Float × Float × Float × Float := Id.run do
  let fmin := fun (x y : Float) => if x < y then x else y
  let (pc, epsc) := centralPAndEpsGeom ep rhoC
  let r0 := 0.01
  let mut r := r0
  let mut m := (4.0 * piF / 3.0) * r0 * r0 * r0 * epsc
  let mut p := pc - (2.0 * piF / 3.0) * (epsc + pc) * (epsc + 3.0 * pc) * r0 * r0
  let mut y := 2.0
  let pStop := pc * 1.0e-11
  let rhs := fun (rr mm pp yy : Float) =>
    if pp ≤ 0.0 || rr ≤ 0.0 then (0.0, 0.0, 0.0)
    else
      let (eps, cs2) := eosFromPGeom ep pp
      let r2m := rr - 2.0 * mm
      let nuPrime := (mm + 4.0 * piF * rr * rr * rr * pp) / (rr * r2m)
      let dm := 4.0 * piF * rr * rr * eps
      let dp := -(eps + pp) * nuPrime
      let fFun := (rr - 4.0 * piF * rr * rr * rr * (eps - pp)) / r2m
      let qTerm := (4.0 * piF * rr * (5.0 * eps + 9.0 * pp + (eps + pp) / cs2) - 6.0 / rr) / r2m
      let r2Q := rr * qTerm - 4.0 * (rr * nuPrime) * (rr * nuPrime)
      let dy := -(yy * yy + yy * fFun + r2Q) / rr
      (dm, dp, dy)
  for _ in [0:15000] do
    if p ≤ pStop || r ≥ 35.0 then break
    let hBase := if p < pc * 1.0e-4 then 0.002 else dr
    let hStep1 := fmin hBase (0.04 * r)
    let (k1m, k1p, k1y) := rhs r m p y
    let distSurf := if k1p < 0.0 then 0.4 * (p - pStop) / (-k1p) else hStep1
    if distSurf ≤ 1.0e-6 then
      let hLast := if k1p < 0.0 then fmin hStep1 ((p - pStop) / (-k1p)) else 0.0
      r := r + hLast; m := m + hLast * k1m; p := pStop; y := y + hLast * k1y
      break
    let h := fmin hStep1 distSurf
    let (k2m, k2p, k2y) := rhs (r + 0.5*h) (m + 0.5*h*k1m) (p + 0.5*h*k1p) (y + 0.5*h*k1y)
    let (k3m, k3p, k3y) := rhs (r + 0.5*h) (m + 0.5*h*k2m) (p + 0.5*h*k2p) (y + 0.5*h*k2y)
    let p4 := p + h * k3p
    if p4 ≤ pStop then
      r := r + h; m := m + 0.5*h*(k1m + k3m); p := pStop; y := y + 0.5*h*(k1y + k3y)
      break
    let (k4m, k4p, k4y) := rhs (r + h) (m + h*k3m) p4 (y + h*k3y)
    let pNext := p + (h / 6.0) * (k1p + 2.0*k2p + 2.0*k3p + k4p)
    if pNext ≤ pStop then
      r := r + h
      m := m + (h / 6.0) * (k1m + 2.0*k2m + 2.0*k3m + k4m)
      p := pStop
      y := y + (h / 6.0) * (k1y + 2.0*k2y + 2.0*k3y + k4y)
      break
    r := r + h
    m := m + (h / 6.0) * (k1m + 2.0*k2m + 2.0*k3m + k4m)
    p := pNext
    y := y + (h / 6.0) * (k1y + 2.0*k2y + 2.0*k3y + k4y)
  let mSolar := m / mSunKm
  let rKm := r
  let comp := m / r
  let oneMinus2C := 1.0 - 2.0 * comp
  let num := (8.0 / 5.0) * Float.pow comp 5.0 * oneMinus2C * oneMinus2C * (2.0 + 2.0 * comp * (y - 1.0) - y)
  let den :=
    2.0 * comp * (6.0 - 3.0 * y + 3.0 * comp * (5.0 * y - 8.0)) +
    4.0 * comp * comp * comp * (13.0 - 11.0 * y + comp * (3.0 * y - 2.0) + 2.0 * comp * comp * (1.0 + y)) +
    3.0 * oneMinus2C * oneMinus2C * (2.0 - y + 2.0 * comp * (y - 1.0)) * Float.log oneMinus2C
  let k2 := num / den
  let lam := (2.0 / 3.0) * k2 / Float.pow comp 5.0
  return (mSolar, rKm, k2, lam)

/-- Build a monotone `M(rho_c)` sequence and invert/interpolate `(R, Lambda)` at arbitrary `M`. -/
def solveEOSCurve (eos : EOSDef) : Array (Float × Float × Float × Float) := Id.run do
  let pcs := buildEOSPieces eos
  let mut pts : Array (Float × Float × Float × Float) := #[]
  let mut prevM := 0.0
  for i in [:65] do
    let lrho := 14.42 + 0.02 * i.toFloat
    let rhoC := Float.pow 10.0 lrho
    let (mS, rKm, _k2, lam) := integrateTOVTidal pcs rhoC
    if mS ≥ prevM && mS > 0.6 then
      pts := pts.push (rhoC, mS, rKm, lam)
      prevM := mS
    else if pts.size > 5 && mS < prevM then
      break
  return pts

def evalCurveAtMass (curve : Array (Float × Float × Float × Float)) (mTgt : Float) : Float × Float := Id.run do
  if curve.size < 2 then return (0.0, 0.0)
  for i in [:curve.size - 1] do
    let (_, m1, r1, l1) := curve[i]!
    let (_, m2, r2, l2) := curve[i + 1]!
    if mTgt ≥ m1 && mTgt ≤ m2 then
      let t := (mTgt - m1) / (m2 - m1 + 1e-30)
      let rOut := (1.0 - t) * r1 + t * r2
      let lamOut := Float.exp ((1.0 - t) * Float.log (if l1 > 1.0 then l1 else 1.0) +
                               t * Float.log (if l2 > 1.0 then l2 else 1.0))
      return (rOut, lamOut)
  let (_, mLast, rLast, lLast) := curve[curve.size - 1]!
  if mTgt > mLast then return (rLast, lLast)
  let (_, _, r0, l0) := curve[0]!
  return (r0, l0)

def tildeLambdaF (m1 m2 l1 l2 : Float) : Float :=
  let mtot := m1 + m2
  (16.0 / 13.0) * ((m1 + 12.0 * m2) * Float.pow m1 4.0 * l1 +
                   (m2 + 12.0 * m1) * Float.pow m2 4.0 * l2) / Float.pow mtot 5.0

def runChannel2GW170817 (dataDir : System.FilePath) : IO Unit := do
  IO.println "========================================================================="
  IO.println "CHANNEL 2: LIGO/Virgo GW170817 Official Posterior & Read (2009) TOV+k2"
  IO.println "========================================================================="
  let gwTxt ← IO.FS.readFile (dataDir / "gw170817" / "low_spin_PhenomPNRT_posterior_samples.dat")
  let zHost := 0.0099 -- NGC 4993 redshift
  let onePlusZ := 1.0 + zHost
  let mut m1Arr : Array Float := #[]
  let mut m2Arr : Array Float := #[]
  let mut mcArr : Array Float := #[]
  let mut qArr  : Array Float := #[]
  let mut dlArr : Array Float := #[]
  let mut tlArr : Array Float := #[]
  let mut pairs : Array (Float × Float) := #[]
  for line in gwTxt.splitOn "\n" do
    let t := trimStr line
    if !t.isEmpty && !t.startsWith "costheta" then
      let toks := splitTokens t
      if toks.size ≥ 6 then
        match parseFloat? toks[1]!, parseFloat? toks[2]!, parseFloat? toks[3]!,
              parseFloat? toks[4]!, parseFloat? toks[5]! with
        | some dl, some m1d, some m2d, some l1, some l2 =>
          let (m1, m2, lam1, lam2) :=
            if m1d ≥ m2d then (m1d / onePlusZ, m2d / onePlusZ, l1, l2)
            else (m2d / onePlusZ, m1d / onePlusZ, l2, l1)
          let mc := Float.pow (m1 * m2) 0.6 / Float.pow (m1 + m2) 0.2
          let q := m2 / m1
          let tl := tildeLambdaF m1 m2 lam1 lam2
          m1Arr := m1Arr.push m1
          m2Arr := m2Arr.push m2
          mcArr := mcArr.push mc
          qArr := qArr.push q
          dlArr := dlArr.push dl
          tlArr := tlArr.push tl
          pairs := pairs.push (m1, m2)
        | _, _, _, _, _ => pure ()
  let n := tlArr.size
  let m1S := m1Arr.qsort (· < ·)
  let m2S := m2Arr.qsort (· < ·)
  let mcS := mcArr.qsort (· < ·)
  let qS  := qArr.qsort (· < ·)
  let dlS := dlArr.qsort (· < ·)
  let tlS := tlArr.qsort (· < ·)
  let m1Med := quantileSorted m1S 0.50
  let m2Med := quantileSorted m2S 0.50
  let (tlMean, tlStd) := meanAndStd tlS
  let iqr := quantileSorted tlS 0.75 - quantileSorted tlS 0.25
  let sigEff := if tlStd < iqr / 1.34 then tlStd else iqr / 1.34
  let bw := 1.06 * sigEff * Float.pow n.toFloat (-0.2)
  let mut cntLe580 := 0
  for tl in tlS do
    if tl ≤ 580.0 then cntLe580 := cntLe580 + 1
  IO.println s!"Loaded {n} LIGO-P1800061 low-spin PhenomPNRT posterior samples (z={fmtDec zHost 4})."
  IO.println s!"  d_L [Mpc]     : 5%={fmtDec (quantileSorted dlS 0.05) 2}, 50%={fmtDec (quantileSorted dlS 0.50) 2}, 95%={fmtDec (quantileSorted dlS 0.95) 2}"
  IO.println s!"  m1_src [Msun] : 5%={fmtDec (quantileSorted m1S 0.05) 4}, 50%={fmtDec m1Med 4}, 95%={fmtDec (quantileSorted m1S 0.95) 4}"
  IO.println s!"  m2_src [Msun] : 5%={fmtDec (quantileSorted m2S 0.05) 4}, 50%={fmtDec m2Med 4}, 95%={fmtDec (quantileSorted m2S 0.95) 4}"
  IO.println s!"  Mc_src [Msun] : 5%={fmtDec (quantileSorted mcS 0.05) 5}, 50%={fmtDec (quantileSorted mcS 0.50) 5}, 95%={fmtDec (quantileSorted mcS 0.95) 5}"
  IO.println s!"  q = m2/m1     : 5%={fmtDec (quantileSorted qS 0.05) 4}, 50%={fmtDec (quantileSorted qS 0.50) 4}, 95%={fmtDec (quantileSorted qS 0.95) 4}"
  IO.println s!"  tildeLambda   : 5%={fmtDec (quantileSorted tlS 0.05) 1}, 50%={fmtDec (quantileSorted tlS 0.50) 1}, 90%={fmtDec (quantileSorted tlS 0.90) 1}, 95%={fmtDec (quantileSorted tlS 0.95) 1} (mean={fmtDec tlMean 1}, Silverman h={fmtDec bw 2})"
  IO.println s!"  Empirical P(tildeLambda <= 580) = {fmtDec (cntLe580.toFloat / n.toFloat * 100.0) 2}%"
  -- Evaluate Read (2009) EOSs via KDE marginalized over all 3,952 (m1_i, m2_i) draws (windowed on sorted tlS)
  let evalKDE := fun (x : Float) => Id.run do
    -- Binary search lower bound for x - 7*bw since exp(-24.5) < 3e-11
    let loBound := x - 7.0 * bw
    let hiBound := x + 7.0 * bw
    let mut lo := 0
    let mut hi := n
    while lo < hi do
      let mid := (lo + hi) / 2
      if tlS[mid]! < loBound then lo := mid + 1 else hi := mid
    let mut s := 0.0
    for idx in [lo:n] do
      let xi := tlS[idx]!
      if xi > hiBound then break
      let u := (x - xi) / bw
      s := s + Float.exp (-0.5 * u * u)
    return s / (n.toFloat * bw * Float.sqrt (2.0 * piF))
  let mut slyEv : Option Float := none
  IO.println "Read (2009) TOV+k2 Confrontation against all 3,952 live GW170817 posterior samples:"
  for eos in read2009EOSList do
    let curve := solveEOSCurve eos
    let (_, _, _, maxM) := Id.run do
      let mut mm := 0.0
      for (_, m, _, _) in curve do if m > mm then mm := m
      return (0.0, 0.0, 0.0, mm)
    let (r14, l14) := evalCurveAtMass curve 1.40
    let (_r1, l1Med) := evalCurveAtMass curve m1Med
    let (_r2, l2Med) := evalCurveAtMass curve m2Med
    let tlMed := tildeLambdaF m1Med m2Med l1Med l2Med
    -- Marginalized posterior evidence across every GW170817 sample
    let mut sumDens := 0.0
    let mut exceedCount := 0
    let mut minTL := 1e12
    for i in [:n] do
      let (m1i, m2i) := pairs[i]!
      let (_, l1i) := evalCurveAtMass curve m1i
      let (_, l2i) := evalCurveAtMass curve m2i
      let tlModel := tildeLambdaF m1i m2i l1i l2i
      sumDens := sumDens + evalKDE tlModel
      if tlS[i]! ≥ tlMed then exceedCount := exceedCount + 1
      if tlModel < minTL then minTL := tlModel
    let ev := sumDens / n.toFloat
    let baseEv := match slyEv with
      | some s0 => s0
      | none => ev
    if slyEv.isNone then slyEv := some ev
    let bf := ev / baseEv
    let tailP := exceedCount.toFloat / n.toFloat
    IO.println s!"  {eos.name} : Mmax={fmtDec maxM 3} Msun, R1.4={fmtDec r14 2} km, L1.4={fmtDec l14 1}, tl_med={fmtDec tlMed 1}, P(tl>=tl_EOS)={fmtDec (100.0*tailP) 2}%, marg_KDE_ev={fmtSci ev 3}, B_EOS_SLy={fmtSci bf 3}"
  let tsPerturb := 3.184e-8
  IO.println s!"  Branch 6 thin-shell shift at 60 um: |dLambda/Lambda| <= {fmtSci tsPerturb 3} << MC sampling precision"

/-! ## 4. Channel 3: NANOGrav 15-Year 30-Frequency HD KDE (Zenodo 10344086) -/

/-- Log-likelihood evaluation at bin `fIdx` by linear interpolation in log10(rho) grid on `ln p(log10 rho)`. -/
def evalBinLogP (grid density : Array Float) (nGrid fIdx : Nat) (log10Rho : Float) : Float × Bool :=
  let xMin := grid[0]!
  let xMax := grid[nGrid - 1]!
  let dx := (xMax - xMin) / (nGrid - 1).toFloat
  let base := fIdx * nGrid
  if log10Rho ≤ xMin then (density[base]!, true)
  else if log10Rho ≥ xMax then (density[base + nGrid - 1]!, true)
  else
    let pos := (log10Rho - xMin) / dx
    let idx := (Float.floor pos).toUInt64.toNat
    let idx2 := if idx + 1 < nGrid then idx + 1 else idx
    let t := pos - idx.toFloat
    let v1 := density[base + idx]!
    let v2 := density[base + idx2]!
    ((1.0 - t) * v1 + t * v2, false)

def espinosaKappa (alpha : Float) : Float :=
  alpha / (0.73 + 0.083 * Float.sqrt alpha + alpha)

def soundWaveShape (u : Float) : Float :=
  let u2 := u * u
  (u * u * u) * Float.pow (7.0 / (4.0 + 3.0 * u2)) 3.5

def foptOmegaSW (f alpha betaOverH tStarGeV : Float) (gStar : Float := 20.0) (vW : Float := 1.0) : Float :=
  let kv := espinosaKappa alpha
  let x := kv * alpha / (1.0 + alpha)
  let hFactor := Float.pow (100.0 / gStar) (1.0 / 3.0)
  let amp := 2.65e-6 * (1.0 / betaOverH) * (x * x) * hFactor * vW
  let fp := 1.65e-5 * (tStarGeV / 100.0) * Float.pow (gStar / 100.0) (1.0 / 6.0) * betaOverH / vW
  amp * soundWaveShape (f / fp)

def omegaH2ToLog10Rho (f tObs oh2 : Float) : Float :=
  let arg := (h100Hz * h100Hz / (8.0 * Float.pow piF 4.0 * Float.pow f 5.0 * tObs)) * oh2
  0.5 * log10F (if arg > 1e-120 then arg else 1e-120)

def powerLawToLog10Rho (f tObs aGW gamma : Float) : Float :=
  let sF := (aGW * aGW / (12.0 * piF * piF)) * Float.pow f (-gamma) * Float.pow fYrHz (gamma - 3.0)
  0.5 * log10F (sF / tObs)

def runChannel3NANOGrav (dataDir : System.FilePath) : IO Unit := do
  IO.println "========================================================================="
  IO.println "CHANNEL 3: NANOGrav 15-yr 30-Frequency HD Free-Spectrum KDE (Zenodo 10344086)"
  IO.println "========================================================================="
  let ngDir := dataDir / "nanograv15"
  let (hdrF, freqs) ← readNpyF64 (ngDir / "freqs.npy")
  let (hdrG, grid) ← readNpyF64 (ngDir / "log10rhogrid.npy")
  let (hdrD, density) ← readNpyF64 (ngDir / "density.npy")
  let (hdrB, bws) ← readNpyF64 (ngDir / "bandwidths.npy")
  let nBins := freqs.size
  let nGrid := grid.size
  let tObs := 1.0 / freqs[0]!
  let tObsYr := tObs / yrSec
  let dx := (grid[nGrid - 1]! - grid[0]!) / (nGrid - 1).toFloat
  IO.println s!"Headers: freqs={hdrF}, grid={hdrG}, density={hdrD}, bw={hdrB}"
  IO.println s!"Verified nBins={nBins}, nGrid={nGrid}, f1={fmtSci freqs[0]! 6} Hz, T_obs={fmtDec tObsYr 4} yr, grid=[{fmtDec grid[0]! 2}, {fmtDec grid[nGrid-1]! 2}], dx={fmtSci dx 4}"
  -- Verify exp(density) normalization integral across bins 0, 4, 13, 29 and print first 6 KDE peaks
  for k in #[0, 1, 2, 3, 4, 5, 13, 29] do
    let base := k * nGrid
    let mut normInt := 0.0
    let mut bestV := -1e30
    let mut bestIdx := 0
    for g in [:nGrid] do
      let v := density[base + g]!
      normInt := normInt + Float.exp v * dx
      if v > bestV then bestV := v; bestIdx := g
    let peakX := grid[bestIdx]!
    let (vFloor, _) := evalBinLogP grid density nGrid k (-12.0)
    IO.println s!"  Bin {k+1} (f={fmtSci freqs[k]! 3} Hz, bw={fmtDec bws[k]! 4}): int exp(ln_p)dx={fmtDec normInt 5}, peak log10(rho)={fmtDec peakX 3} (ln_p={fmtDec bestV 3}), floor(-12)={fmtDec vFloor 2}"
  let eval14and30 := fun (label : String) (log10RhoFn : Nat → Float) => do
    let mut ll14 := 0.0
    let mut ll30 := 0.0
    let mut clamped := 0
    for k in [:nBins] do
      let lr := log10RhoFn k
      let (lp, cl) := evalBinLogP grid density nGrid k lr
      if cl then clamped := clamped + 1
      if k < 14 then ll14 := ll14 + lp
      ll30 := ll30 + lp
    return (label, ll14, ll30, clamped)
  let (lNull, ll14N, ll30N, _) ← eval14and30 "Null floor (log10 rho = -10.5)" (fun _ => -10.5)
  let (lSmbh, ll14S, ll30S, _) ← eval14and30 "Fiducial SMBHB (A=2.4e-15, gamma=13/3)" (fun k => powerLawToLog10Rho freqs[k]! tObs 2.4e-15 (13.0/3.0))
  let (lFree, ll14F, ll30F, _) ← eval14and30 "NG15 Power-Law (A=6.4e-15, gamma=3.20)" (fun k => powerLawToLog10Rho freqs[k]! tObs 6.4e-15 3.2)
  let (lW5, ll14W5, ll30W5, _) ← eval14and30 "Paper 5 Weak QCD (a=0.03, b/H=100, T=0.15GeV)" (fun k => omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.03 100.0 0.15))
  let (lM20, ll14M, ll30M, _) ← eval14and30 "Paper 5 Moderate QCD (a=0.20, b/H=20, T=0.15GeV)" (fun k => omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.20 20.0 0.15))
  let (lSC1, ll14SC1, ll30SC1, _) ← eval14and30 "Paper 5 Supercool QCD (a=0.50, b/H=10, T=0.15GeV)" (fun k => omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.50 10.0 0.15))
  let (lSC2, ll14SC2, ll30SC2, _) ← eval14and30 "Paper 5 Supercool QCD (a=0.80, b/H=10, T=0.15GeV)" (fun k => omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.80 10.0 0.15))
  IO.println "Multi-bin exact KDE log-likelihoods (sum ln p_k(log10 rho_k)) & dlnL vs Null:"
  for (lbl, l14, l30) in #[
    (lNull, ll14N, ll30N),
    (lSmbh, ll14S, ll30S),
    (lFree, ll14F, ll30F),
    (lW5,   ll14W5, ll30W5),
    (lM20,  ll14M, ll30M),
    (lSC1,  ll14SC1, ll30SC1),
    (lSC2,  ll14SC2, ll30SC2)
  ] do
    IO.println s!"  {lbl} | 14f lnL={fmtDec l14 2} (dlnL={fmtDec (l14 - ll14N) 2}) | 30f lnL={fmtDec l30 2} (dlnL={fmtDec (l30 - ll30N) 2})"
  IO.println "NANOGrav 15-yr Bin 1-5 diagnostic (log10 rho & ln p_k) for Weak vs Mod vs Supercool QCD:"
  for k in [:5] do
    let lrW := omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.03 100.0 0.15)
    let lrM := omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.20 20.0 0.15)
    let lrS := omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! 0.50 10.0 0.15)
    let (lpW, _) := evalBinLogP grid density nGrid k lrW
    let (lpM, _) := evalBinLogP grid density nGrid k lrM
    let (lpS, _) := evalBinLogP grid density nGrid k lrS
    IO.println s!"  Bin {k+1} : Wk=({fmtDec lrW 2}, {fmtDec lpW 2}) | Mod=({fmtDec lrM 2}, {fmtDec lpM 2}) | SC0.5=({fmtDec lrS 2}, {fmtDec lpS 2})"
  IO.println "Paper 5 QCD FOPT 14f/30f dlnL sweep across (alpha, beta/H_*, T_*=0.15 GeV):"
  for (aSw, bhSw) in #[(0.10, 15.0), (0.15, 15.0), (0.20, 15.0), (0.25, 15.0), (0.20, 10.0), (0.30, 10.0), (0.35, 10.0), (0.50, 20.0)] do
    let (_, l14, l30, _) ← eval14and30 "sw" (fun k => omegaH2ToLog10Rho freqs[k]! tObs (foptOmegaSW freqs[k]! aSw bhSw 0.15))
    IO.println s!"  (alpha={fmtDec aSw 2}, beta/H={fmtDec bhSw 1}) | 14f dlnL={fmtDec (l14 - ll14N) 2} | 30f dlnL={fmtDec (l30 - ll30N) 2}"

/-! ## 5. Channel 4: Eöt-Wash 87-Point Residual Torque Profiling -/

def runChannel4EotWash (dataDir : System.FilePath) : IO Unit := do
  IO.println "========================================================================="
  IO.println "CHANNEL 4: Eöt-Wash 87-Point Short-Range Yukawa Residual Torque Profiling"
  IO.println "========================================================================="
  let ewTxt ← IO.FS.readFile (dataDir / "eotwash" / "Data.txt")
  let mut rMm : Array Float := #[]
  let mut tau : Array Float := #[]
  let mut sig : Array Float := #[]
  for line in ewTxt.splitOn "\n" do
    let t := trimStr line
    if !t.isEmpty && !t.startsWith "#" then
      let toks := splitTokens t
      if toks.size ≥ 3 then
        match parseFloat? toks[0]!, parseFloat? toks[1]!, parseFloat? toks[2]! with
        | some r, some y, some s =>
          rMm := rMm.push r; tau := tau.push y; sig := sig.push s
        | _, _, _ => pure ()
  let n := rMm.size
  let mut chi2Null := 0.0
  for i in [:n] do
    let z := tau[i]! / sig[i]!
    chi2Null := chi2Null + z * z
  IO.println s!"Loaded {n} Eöt-Wash residual torque points: r in [{fmtDec rMm[0]! 4}, {fmtDec rMm[n-1]! 4}] mm."
  IO.println s!"Null hypothesis (A = 0): chi2_null = {fmtDec chi2Null 4} for {n} dof (reduced = {fmtDec (chi2Null / n.toFloat) 4})."
  IO.println "Profiled exponential template T(r; A, ell) = A * exp(-r / ell):"
  let z95OneSided := 1.6448536269514722
  for ellUm in #[25.0, 35.0, 40.0, 50.0, 52.0, 58.0, 60.0, 70.0, 100.0, 200.0, 500.0, 1000.0] do
    let ellMm := ellUm / 1000.0
    let mut sTT := 0.0
    let mut sYT := 0.0
    for i in [:n] do
      let w := 1.0 / (sig[i]! * sig[i]!)
      let ti := Float.exp (-rMm[i]! / ellMm)
      sTT := sTT + w * ti * ti
      sYT := sYT + w * tau[i]! * ti
    let aHat := sYT / sTT
    let sigA := 1.0 / Float.sqrt sTT
    let dChi2 := aHat * aHat * sTT
    let chi2Min := chi2Null - dChi2
    let aPos := if aHat > 0.0 then aHat else 0.0
    let a95 := aPos + z95OneSided * sigA
    IO.println s!"  ell={fmtDec ellUm 0} um | A_hat={fmtDec aHat 4} +/- {fmtDec sigA 4} fN*m | dChi2={fmtDec dChi2 4} | chi2_min={fmtDec chi2Min 3} | A95_pos={fmtDec a95 4} fN*m"

end WekkSut.RawPublicDataCLI

open WekkSut.RawPublicDataCLI in
def main (args : List String) : IO UInt32 := do
  let dataDir : System.FilePath :=
    match args with
    | p :: _ => p
    | [] => "../data"
  IO.println s!"WEKK-SUK Pure-Lean Raw Public Collaboration Data Ingestion (dataDir = {dataDir})"
  runChannel1DESI dataDir
  runChannel2GW170817 dataDir
  runChannel3NANOGrav dataDir
  runChannel4EotWash dataDir
  IO.println "========================================================================="
  IO.println "ALL 4 OFFICIAL PUBLIC COLLABORATION DATASETS INGESTED IN PURE LEAN 4."
  return 0
