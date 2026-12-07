/-
Pure-Lean Submillimeter 3.4 meV Dark Matter & 20–52 μm Realistic Casimir Engine (`wekk-submm-dm`).
Horizon IV Pillar 14 — Companion Executable to Paper 14 & Module 28 (`SubmmDarkMatterCasimir.lean`).

Runs natively in compiled Lean 4 (zero Python):
  Part I   : Early-Universe Misalignment Cosmology (T_osc), p=2 Saddle-Node vs. SM Trace Anomaly
             Reheat Wall, Quartic/Whitney Cusp Stabilization (eps >= 1/800), Diphoton Lifetime, BBN/Thermal Safety.
  Part II  : Realistic 10–70 μm Lifshitz Thermal Casimir (300 K vs 4 K), Gold Plasma, PFA Roughness,
             50 mV Patch Potentials, Shield Flexural Sag vs Transmission, and live 87-pt Eöt-Wash Data.txt Calibration.
  Part III : Full (m_psi, S) 2D Complementarity Map vs HB Stellar Cooling & 0.822 THz Haloscopes
             (including exact CP-even grad(phi) x B_0 v_DM^2 velocity suppression).
-/

namespace WekkSut.SubmmDarkMatterCLI

/-! ## 1. Formatting, ASCII Float Parser & Physical Constants -/

def piF : Float := 3.14159265358979323846
def hbarSI : Float := 1.054571817e-34
def cSI : Float := 299792458.0
def hbarCeVm : Float := 1.973269804e-7
def kBSI : Float := 1.380649e-23
def kBeVK : Float := 8.617333262e-5
def gSI : Float := 6.67430e-11
def eps0SI : Float := 8.8541878128e-12
def zeta3 : Float := 1.2020569031595942
def eVToJ : Float := 1.602176634e-19
def mPlGeV : Float := 2.435323e18
def mPGeV : Float := 3.444067e18       -- sqrt(2) * M_Pl = (4 pi G)^(-1/2)
def hbarGeVs : Float := 6.582119569e-25
def t0Sec : Float := 4.35e17
def gStarSM : Float := 106.75
def gStarS0 : Float := 3.91
def tCMBGeV : Float := 2.7255 * kBeVK * 1.0e-9
def cmPerInvGeV : Float := 1.973269804e-14
def rhoDM0GeV4 : Float := 0.12 * 1.053672e-5 * Float.pow cmPerInvGeV 3.0
def rhoDMlocGeV4 : Float := 0.4 * Float.pow cmPerInvGeV 3.0
def alphaEM : Float := 1.0 / 137.035999
def s0Cm3 : Float := 2891.2
def rhoDM0GeVcm3 : Float := 0.12 * 1.053672e-5
def oneTeslaGeV2 : Float := 1.953528e-16
def gev2ToWatt : Float := 2.434135e14  -- (GeV -> J) / (GeV^-1 -> s)
def vDM : Float := 220.0 / 299792.458  -- ~ 7.3384e-4 c

partial def powNatF (base : Float) : Nat → Float
  | 0 => 1.0
  | 1 => base
  | n =>
    let half := powNatF base (n / 2)
    if n % 2 == 0 then half * half else half * half * base

def powIntF (base : Float) (e : Int) : Float :=
  if e ≥ 0 then powNatF base e.natAbs
  else 1.0 / powNatF base e.natAbs

def log10F (x : Float) : Float := Float.log x / Float.log 10.0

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

def fmtSci (x : Float) (d : Nat := 3) : String :=
  if x.isNaN then "NaN"
  else if x.isInf then (if x < 0.0 then "-Inf" else "Inf")
  else if x == 0.0 then fmtDec 0.0 d ++ "e+00"
  else
    let sign := if x < 0.0 then "-" else ""
    let ax := Float.abs x
    let eFloor : Int :=
      if ax ≥ 1.0 then ((Float.floor (log10F ax)).toUInt64.toNat : Int)
      else -(((Float.floor (-log10F ax + 0.999999999)).toUInt64.toNat : Int))
    let mant0 := ax / powIntF 10.0 eFloor
    let (eAdj, mant) :=
      if mant0 ≥ 10.0 then (eFloor + 1, mant0 / 10.0)
      else if mant0 < 1.0 then (eFloor - 1, mant0 * 10.0)
      else (eFloor, mant0)
    let es := if eAdj ≥ 0 then s!"+{if eAdj.natAbs < 10 then "0" else ""}{eAdj.natAbs}"
              else s!"-{if eAdj.natAbs < 10 then "0" else ""}{eAdj.natAbs}"
    s!"{sign}{fmtDec mant d}e{es}"

def isWs (c : Char) : Bool := c == ' ' || c == '\t' || c == '\r' || c == '\n'

def trimStr (s : String) : String :=
  let ds := s.data.dropWhile isWs
  String.mk (ds.reverse.dropWhile isWs).reverse

def splitTokens (s : String) : Array String := Id.run do
  let mut out : Array String := #[]
  let mut cur : List Char := []
  for c in s.data do
    if isWs c then
      if !cur.isEmpty then out := out.push (String.mk cur.reverse); cur := []
    else cur := c :: cur
  if !cur.isEmpty then out := out.push (String.mk cur.reverse)
  return out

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
      if sigDigits < 17 then mantNat := mantNat * 10 + d; sigDigits := sigDigits + 1
      else extraIntPow := extraIntPow + 1
  for c in fracChars do
    if c < '0' || c > '9' then failure
    let d := c.toNat - '0'.toNat
    if d != 0 || seenNonZero then
      seenNonZero := true
      if sigDigits < 17 then mantNat := mantNat * 10 + d; sigDigits := sigDigits + 1; fracDigitsUsed := fracDigitsUsed + 1
    else fracDigitsUsed := fracDigitsUsed + 1
  if mantNat == 0 then pure 0.0
  else
    let totalPow := exp10 + extraIntPow - fracDigitsUsed
    let mag :=
      if totalPow ≥ 0 then mantNat.toFloat * powNatF 10.0 totalPow.natAbs
      else mantNat.toFloat / powNatF 10.0 totalPow.natAbs
    pure (if neg then -mag else mag)

/-! ## 2. Part I — Early-Universe Trace-Anomaly Cosmology & Stabilization -/

def runPartICosmology : IO Unit := do
  IO.println "========================================================================="
  IO.println "PART I: Early-Universe Misalignment Cosmology & Trace-Anomaly Stabilization"
  IO.println "========================================================================="
  -- Scan exact quartic critical threshold eps_crit = max_{u>0} u / ((u+2)^2 (5u^2 + 34u + 60))
  let mut maxEps := 0.0
  let mut uPeak := 0.0
  for i in [1:20000] do
    let u := 0.0002 * i.toFloat
    let h := u / ((u + 2.0) * (u + 2.0) * (5.0 * u * u + 34.0 * u + 60.0))
    if h > maxEps then maxEps := h; uPeak := u
  IO.println s!"Exact quartic stabilization threshold eps_crit = {fmtSci maxEps 5} (~ 1/{fmtDec (1.0 / maxEps) 2}) at x = {fmtDec (3.0 + uPeak) 4}"
  let gConst := Float.sqrt (piF * piF * gStarSM / 90.0)
  let qedFactor := Float.pow (9.0 / (5.0 * piF * alphaEM)) 0.25
  IO.println s!"2-loop QED runaway ratio T_run / (lambda phi_0^2)^(1/4) = {fmtDec qedFactor 4}"
  IO.println "Mass/Coupling grid (g_* = 106.75):"
  for (mMeV, sVal) in #[(0.34, 1000.0), (1.00, 100.0), (2.20, 10.0), (3.40, 1.0), (3.95, 1.0), (4.93, 1.0), (10.0, 1.0)] do
    let mGeV := mMeV * 1.0e-12
    let ellUm := (hbarCeVm / (mMeV * 1.0e-3)) * 1.0e6
    let fTHz := (cSI / (ellUm * 1.0e-6)) / (2.0 * piF * 1.0e12)
    let tOsc := Float.sqrt (mGeV * mPlGeV / (3.0 * gConst))
    let rcGeV4 := (2.0 * (3.0 + sVal) / (3.0 * Float.sqrt 3.0)) * mGeV * mGeV * mPlGeV * mPlGeV
    let rcFourthTeV := Float.pow rcGeV4 0.25 / 1000.0
    let tRHMax3TeV := Float.pow (30.0 * rcGeV4 / (piF * piF * gStarSM * 1.0e-3)) 0.25 / 1000.0
    let tRHMax2TeV := Float.pow (30.0 * rcGeV4 / (piF * piF * gStarSM * 1.0e-2)) 0.25 / 1000.0
    let dilMassScale := Float.pow ((3.0 + sVal) * mGeV * mGeV * mPlGeV * mPlGeV / 2.0) 0.25 / 1000.0
    let tRunQEDTeV := qedFactor * dilMassScale
    let redS := (gStarS0 / gStarSM) * Float.pow (tCMBGeV / tOsc) 3.0
    let psiIGeV := Float.sqrt (2.0 * rhoDM0GeV4 / (mGeV * mGeV * redS))
    let dlnPhiI := 2.0 * psiIGeV / (mPGeV * Float.sqrt (3.0 + sVal))
    let gPhiGG := 2.0 / (mPGeV * Float.sqrt (3.0 + sVal))
    let width := gPhiGG * gPhiGG * Float.pow mGeV 3.0 / (64.0 * piF)
    let tauOverT0 := (hbarGeVs / width) / t0Sec
    let dAlphaBBN := (2.0 / Float.sqrt (3.0 + sVal)) * (psiIGeV / mPGeV) * Float.pow (1.0e-3 / tOsc) 1.5
    let yTh := (4.0 / (3.0 + sVal)) * alphaEM * (1.0e4 / mPlGeV)
    let fracTh := (mGeV * s0Cm3 / rhoDM0GeVcm3) * yTh
    IO.println s!"  m={fmtDec mMeV 2} meV (S={fmtDec sVal 0}, ell={fmtDec ellUm 1} um, f={fmtDec fTHz 3} THz) | T_osc={fmtDec tOsc 1} GeV | rho_c^1/4={fmtDec rcFourthTeV 3} TeV | T_RH^max(1e-2,1e-3)={fmtDec tRHMax2TeV 2},{fmtDec tRHMax3TeV 2} TeV | T_run^QED={fmtDec tRunQEDTeV 2} TeV | psi_i={fmtSci psiIGeV 2} | dlnPhi={fmtSci dlnPhiI 2} | tau/t0={fmtSci tauOverT0 2} | dAlpha_BBN={fmtSci dAlphaBBN 2} | Om_th/DM={fmtSci fracTh 2}"
  let gevPerKg := (cSI * cSI) / (1.0e9 * eVToJ)
  let mPerInvGeV := hbarCeVm * 1.0e-9
  let rhoWGeV4 := 19300.0 * gevPerKg * powNatF mPerInvGeV 3
  let rc34GeV4 := (8.0 / (3.0 * Float.sqrt 3.0)) * 3.4e-12 * 3.4e-12 * mPlGeV * mPlGeV
  IO.println s!"Tungsten slab linearity check: rho_W = {fmtSci rhoWGeV4 3} GeV^4, rho_crit(S=1,3.40meV) = {fmtSci rc34GeV4 3} GeV^4, rho_W/rho_crit = {fmtSci (rhoWGeV4 / rc34GeV4) 2}"

/-! ## 3. Part II — Realistic 10–70 μm Lifshitz, Patch, Sag & Raw Eöt-Wash Budget -/

def pCasimir0 (dM : Float) : Float :=
  piF * piF * hbarSI * cSI / (240.0 * Float.pow dM 4.0)

def pCasimirThPlasma (dM tempK : Float) : Float :=
  zeta3 * kBSI * tempK / (4.0 * piF * Float.pow dM 3.0)

def ewTorqueFn (sUm ellUm : Float) : Float :=
  ellUm * ellUm * Float.exp (-sUm / ellUm)

def runPartIIHardware (dataDir : System.FilePath) : IO Unit := do
  IO.println "========================================================================="
  IO.println "PART II: Realistic 10–70 μm Lifshitz, Roughness, Patch, Sag & Eöt-Wash Raw Budget"
  IO.println "========================================================================="
  let dT300Um := (hbarCeVm / (2.0 * piF * kBeVK * 300.0)) * 1.0e6
  let dT4Um := (hbarCeVm / (2.0 * piF * kBeVK * 4.0)) * 1.0e6
  IO.println s!"Thermal Casimir wavelength d_T(300 K) = {fmtDec dT300Um 4} um, d_T(4 K) = {fmtDec dT4Um 2} um (ratio = {fmtDec (dT4Um/dT300Um) 1}x)"
  IO.println s!"Brownian 300 K -> 4 K cooling: variance = {fmtDec (300.0 / 4.0) 1}x, fixed-Q amplitude = {fmtDec (Float.sqrt (300.0 / 4.0)) 2}x, Q_4K/Q_300K=10^3 amplitude = {fmtDec (Float.sqrt (75.0 * 1000.0)) 2}x"
  let rhoW := 19300.0
  let tSlab := 500.0e-6
  let ell58 := 58.0e-6
  let deltaP := 136.0e-9 / (2.0 * piF) -- Au plasma penetration depth ~ 21.65 nm
  let sigmaR := 20.0e-9
  let vPatch := 0.050 -- 50 mV RMS
  let ellPatch := 1.0e-6 -- 1 um grain correlation
  IO.println s!"Vacuum sub-gap 12.5 um vs 35 um amplification: d^-4 pressure = {fmtDec (powNatF (35.0 / 12.5) 4) 2}x, d^-5 gradient = {fmtDec (powNatF (35.0 / 12.5) 5) 2}x"
  IO.println "Gap d [um] budget (S=1, ell=58 um, t_slab=500 um tungsten, V_patch=50 mV, ell_p=1 um, sigma_r=20 nm):"
  for dUm in #[10.0, 12.5, 15.0, 20.0, 25.0, 35.0, 52.0, 70.0] do
    let dM := dUm * 1.0e-6
    let pc0 := pCasimir0 dM
    let pcthP := pCasimirThPlasma dM 300.0
    let pcthD := 0.5 * pcthP
    let thBoost := pcthP / pc0
    let u := deltaP / dM
    let etaPlasma := 1.0 - (16.0 / 3.0) * u + 24.0 * u * u
    let etaRoughQ := 1.0 + 10.0 * Float.pow (sigmaR / dM) 2.0
    let pPatch := (eps0SI * vPatch * vPatch / 2.0) * (ellPatch * ellPatch / Float.pow dM 4.0)
    let py := 2.0 * piF * gSI * rhoW * rhoW * 0.25 * ell58 * ell58 *
              Float.exp (-dM / ell58) * Float.pow (1.0 - Float.exp (-tSlab / ell58)) 2.0
    let pyShield := py * Float.exp (-10.0 / 58.0)
    IO.println s!"  d={fmtDec dUm 1} um | P_C0={fmtSci pc0 3} Pa | P_C^th(300K,P/D)={fmtSci pcthP 2}/{fmtSci pcthD 2} ({fmtDec thBoost 2}x) | eta_pl={fmtDec etaPlasma 5} | d_rough={fmtSci (etaRoughQ - 1.0) 2} | P_patch={fmtSci pPatch 2} | P_Y={fmtSci py 3} | P_Y^sh(10um)={fmtSci pyShield 3}"
  IO.println "Shield thickness, absolute sag, and modulated sub-gap bowing feedthrough (d_tot = 35 um, L_span = 10 mm, BeCu E = 131 GPa, nu = 0.30, T_tens = 100 N/m):"
  for tsUm in #[4.0, 6.0, 8.0, 10.0, 12.0] do
    let gSubUm := (35.0 - tsUm) / 2.0
    let gSubM := gSubUm * 1.0e-6
    let tM := tsUm * 1.0e-6
    let lenM := 0.010
    let eBeCu := 131.0e9
    let nuBeCu := 0.30
    let dRig := eBeCu * powNatF tM 3 / (12.0 * (1.0 - nuBeCu * nuBeCu))
    let qGrav := 8250.0 * 9.80665 * tM
    let wGravUntensUm := (qGrav * powNatF lenM 4 / (384.0 * dRig)) * 1.0e6
    let wGravTensUm := (qGrav * lenM * lenM / (8.0 * 100.0)) * 1.0e6
    let pCthSub := pCasimirThPlasma gSubM 300.0
    let pC0Sub := pCasimir0 gSubM
    let pPatch50 := (eps0SI * 0.050 * 0.050 / 2.0) * (ellPatch * ellPatch / powNatF gSubM 4)
    let pPatch200 := 16.0 * pPatch50
    let pEM300_50 := pCthSub + pPatch50
    let pEM4_50 := pC0Sub + pPatch50
    let pEM300_200 := pCthSub + pPatch200
    let wEM300 := pEM300_50 * powNatF lenM 4 / (384.0 * dRig)
    let wEM4 := pEM4_50 * powNatF lenM 4 / (384.0 * dRig)
    let wEM300_200 := pEM300_200 * powNatF lenM 4 / (384.0 * dRig)
    let dPLeak300_50 := (4.0 * pEM300_50 / gSubM) * wEM300
    let dPLeak4_50 := (4.0 * pEM4_50 / gSubM) * wEM4
    let dPLeak300_200 := (4.0 * pEM300_200 / gSubM) * wEM300_200
    let sagRel := Float.pow (10.0 / tsUm) 3.0
    let geomSh := Float.exp (-tsUm / 58.0)
    let geomTot35 := Float.exp (-35.0 / 58.0)
    IO.println s!"  t_s={fmtDec tsUm 0} um (g_sub={fmtDec gSubUm 1} um) | sag_rel={fmtDec sagRel 2}x | w_grav(un/100Nm)={fmtDec wGravUntensUm 3}/{fmtDec wGravTensUm 3} um | w_EM(300K,50mV)={fmtDec (wEM300 * 1.0e12) 2} pm | dP_leak(300K/4K,50mV)={fmtSci dPLeak300_50 2}/{fmtSci dPLeak4_50 2} Pa | dP_leak(300K,200mV)={fmtSci dPLeak300_200 2} Pa | geom_spacing exp(-t_s/58)={fmtDec (100.0*geomSh) 2}% | total exp(-35/58)={fmtDec (100.0*geomTot35) 2}%"
  -- Live ingestion of raw 87-point Eöt-Wash Data.txt comparing Kapner 2007 vs Lee 2020 52 um vs 35/25 um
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
        | some r, some y, some s => rMm := rMm.push r; tau := tau.push y; sig := sig.push s
        | _, _, _ => pure ()
  IO.println s!"Live Data.txt ingestion ({rMm.size} pts, r_min={fmtDec (1000.0*rMm[0]!) 2} um) vs Lee (2020) 52 um & 35/25 um protocols (S=1):"
  for ellUm in #[30.0, 35.0, 40.0, 50.0, 58.0] do
    let ellMm := ellUm / 1000.0
    let mut sTT := 0.0; let mut sYT := 0.0
    for i in [:rMm.size] do
      let w := 1.0 / (sig[i]! * sig[i]!)
      let ti := Float.exp (-rMm[i]! / ellMm)
      sTT := sTT + w * ti * ti; sYT := sYT + w * tau[i]! * ti
    let sigA := 1.0 / Float.sqrt sTT
    let aHat := sYT / sTT
    let a95 := (if aHat > 0.0 then aHat else 0.0) + 1.6448536 * sigA
    let eta95_52 := (4.0 * ewTorqueFn 52.0 38.6) / ewTorqueFn 52.0 ellUm
    let eta5s_52 := (5.0 / 1.96) * eta95_52
    let eta95_35 := (4.0 * ewTorqueFn 52.0 38.6) / ewTorqueFn 35.0 ellUm
    let eta5s_35 := (5.0 / 1.96) * eta95_35
    let eta5s_25 := (5.0 / 1.96) * ((4.0 * ewTorqueFn 52.0 38.6) / ewTorqueFn 25.0 ellUm)
    let boostVsRaw := ewTorqueFn 35.0 ellUm / ewTorqueFn (1000.0 * rMm[0]!) ellUm
    let mMeV := hbarCeVm * 1.0e9 / ellUm -- wait hbar*c = 197.327 MeV fm = 197.327 meV*um! Let's use 197.327 / ellUm
    let massMeV := 197.3269804 / ellUm
    IO.println s!"  ell={fmtDec ellUm 1} um ({fmtDec massMeV 2} meV) | Kapner_raw A95={fmtDec a95 4} fN*m | Lee52: 95%={fmtDec eta95_52 3}x, 5s={fmtDec eta5s_52 3}x | d=35um: 95%={fmtDec eta95_35 3}x, 5s={fmtDec eta5s_35 3}x ({fmtDec boostVsRaw 2}x vs 62.3um) | d=25um 5s={fmtDec eta5s_25 3}x"

/-! ## 4. Part III — Complete `(m_ψ, S)` Complementarity Map vs `0.822 THz` Haloscopes -/

def runPartIIIComplementarity : IO Unit := do
  IO.println "========================================================================="
  IO.println "PART III: Full (m_psi, S) Complementarity Map vs 0.822 THz Haloscopes & HB Cooling"
  IO.println "========================================================================="
  let bField := 10.0 * oneTeslaGeV2
  let invMtoGeV := 1.0 / (hbarCeVm * 1.0e-9)
  let area10m2 := 10.0 * invMtoGeV * invMtoGeV
  IO.println s!"Broadband magnetized dish (B = 10 T, A = 10 m^2, E_gamma(3.4 meV) = {fmtSci (3.4e-3 * eVToJ) 3} J):"
  for (sVal, mMeV) in #[
    (1.0,    3.40),
    (10.0,   2.20),
    (100.0,  1.00),
    (1000.0, 0.34),
    (1.0,    4.93)
  ] do
    let ellEdgeUm := 197.3269804 / mMeV
    let alphaYuk := 1.0 / (3.0 + sVal)
    let mGeV := mMeV * 1.0e-12
    let fExactTHz := (mMeV * 1.0e-3 * 2.417989242e14) / 1.0e12
    let gPhiGG := 2.0 / (mPGeV * Float.sqrt (3.0 + sVal))
    let hbMargin := 6.6e-11 / gPhiGG
    let breadRatioG := gPhiGG / 1.0e-12
    -- Axion-like ideal dish formula (c_pol = 1/4) vs true CP-even grad(phi) x B_0 with (v_DM)^2
    let pDishIdeal := 0.25 * gPhiGG * gPhiGG * bField * bField * (rhoDMlocGeV4 / (mGeV * mGeV)) * area10m2 * gev2ToWatt
    let pDishTrueCPEven := pDishIdeal * vDM * vDM
    let ratioE0 := Float.pow (1.0e8 / (cSI * 10.0)) 2.0
    let pDishEfield := pDishIdeal * ratioE0
    let ePhotJ := mMeV * 1.0e-3 * eVToJ
    let rateCPEven := pDishTrueCPEven / ePhotJ
    let dAlphaLoc := (2.0 / Float.sqrt (3.0 + sVal)) * (Float.sqrt (2.0 * rhoDMlocGeV4) / (mGeV * mPGeV))
    -- Exact (3 + S)/4 Yukawa coupling factor + finite 500 um tungsten slab saturation factor
    let eta5s35Inf := (5.0 / 1.96) * (((3.0 + sVal) * ewTorqueFn 52.0 38.6) / ewTorqueFn 35.0 ellEdgeUm)
    let slabFactor := Float.pow ((1.0 - Float.exp (-500.0 / 38.6)) / (1.0 - Float.exp (-500.0 / ellEdgeUm))) 2.0
    let eta5s35Slab := eta5s35Inf * slabFactor
    IO.println s!"  S={fmtDec sVal 0}, m={fmtDec mMeV 2} meV (ell={fmtDec ellEdgeUm 1} um, f={fmtDec fExactTHz 3} THz) | alpha_Y={fmtSci alphaYuk 3} | g_phigg={fmtSci gPhiGG 3} GeV^-1 | HB_margin={fmtSci hbMargin 2}x | P_ideal={fmtSci pDishIdeal 2} W | P_CPeven={fmtSci pDishTrueCPEven 2} W ({fmtSci rateCPEven 2} ph/s) | P_E1e8={fmtSci pDishEfield 2} W | dAlpha_loc={fmtSci dAlphaLoc 2} | d=35um eta_5s(inf/500um)={fmtDec eta5s35Inf 3}x/{fmtDec eta5s35Slab 3}x"

end WekkSut.SubmmDarkMatterCLI

open WekkSut.SubmmDarkMatterCLI in
def main (args : List String) : IO UInt32 := do
  let dataDir : System.FilePath :=
    match args with
    | p :: _ => p
    | [] => "../data"
  IO.println s!"WEKK-SUK Pure-Lean Submillimeter 3.4 meV Dark-Matter & 35 um Casimir Engine (dataDir = {dataDir})"
  runPartICosmology
  runPartIIHardware dataDir
  runPartIIIComplementarity
  IO.println "========================================================================="
  IO.println "HORIZON IV PILLAR 14 NUMERICAL SUITE COMPLETE IN PURE LEAN 4 (ZERO PYTHON)."
  return 0
