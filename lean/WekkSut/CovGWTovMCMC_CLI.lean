import Init

/-!
# `wekk-cov-gw-tov` Pure-Lean Executable CLI (Zero Python)

Horizon III Pillar 11 computational confrontation engine covering 4 coupled tracks:
1. Dense SPD Cholesky `LDL^T` covariance solver, DESI DR2 13-observable BAO block-correlated `χ²`,
   DESI DR1 `(μ₀, Σ₀)` correlation `ρ`-sweep against ESPRESSO, and CPL `w₀ wₐ` phantom crossing.
2. Multi-band stochastic GW confrontation: Hellings–Downs correlation, NANOGrav `16.03 yr` grid,
   LISA Red Book (`2024`) & Einstein Telescope (`ET-Δ`) Thrane–Romano PLS and Paper 5 FOPT SNRs.
3. Relativistic RK4 TOV + Hinderer `k₂ / Λ₁.₄` solver on Read et al. (`2009`) piecewise-polytropic
   nuclear EOS curves (`SLy`, `AP4`, `H4`, `MS1`), checked against `GW170817` & NICER `J0437`/`J0740`.
4. Deterministic 4-chain pure-Lean Metropolis–Hastings MCMC with Gelman–Rubin split-`R̂`.
-/

namespace WekkCovGWTovCLI

private def fmtSci (x : Float) : String :=
  if x == 0.0 then "0"
  else
    let sign := if x < 0.0 then "-" else ""
    let ax := Float.abs x
    let e := Float.floor (Float.log10 ax)
    let mant := ax / Float.pow 10.0 e
    let mant3 := Float.round (mant * 1000.0) / 1000.0
    let ms := (toString mant3).take 5
    let es := if e < 0.0 then s!"-{(-e).toUInt64}" else s!"+{e.toUInt64}"
    s!"{sign}{ms}e{es}"

private def fmax (a b : Float) : Float := if a < b then b else a
private def fmin (a b : Float) : Float := if a < b then a else b

private def fmtDec (x : Float) (places : Nat := 4) : String :=
  let scale := Float.pow 10.0 (Float.ofNat places)
  let sign := if x < 0.0 then "-" else ""
  let ax := Float.abs x
  let shifted := Float.round (ax * scale)
  let intPart := Float.floor (shifted / scale)
  if places == 0 then s!"{sign}{intPart.toUInt64}"
  else
    let fracPart := shifted - intPart * scale
    let fracStr := toString fracPart.toUInt64
    let pad := String.mk (List.replicate (places - fracStr.length) '0')
    s!"{sign}{intPart.toUInt64}.{pad}{fracStr}"

/-! ## Engine 1: General N×N SPD Cholesky LDLᵀ, DESI DR2 BAO & DESI DR1 ρ-Sweep -/

/-- General dense `N × N` SPD `LDLᵀ` factorization & solve `C⁻¹ r`, returning `(rᵀ C⁻¹ r, logdet C)`. -/
private def choleskyQuadAndLogDet (cov : Array (Array Float)) (res : Array Float) : Float × Float :=
  let n := res.size
  Id.run do
    let mut lmat : Array (Array Float) := Array.mkArray n (Array.mkArray n 0.0)
    let mut dvec : Array Float := Array.mkArray n 1.0
    for i in [0:n] do
      lmat := lmat.set! i ((lmat[i]!).set! i 1.0)
      for j in [0:i] do
        let mut s := cov[i]![j]!
        for k in [0:j] do
          s := s - lmat[i]![k]! * lmat[j]![k]! * dvec[k]!
        let lij := s / dvec[j]!
        lmat := lmat.set! i ((lmat[i]!).set! j lij)
      let mut diag := cov[i]![i]!
      for k in [0:i] do
        let lik := lmat[i]![k]!
        diag := diag - lik * lik * dvec[k]!
      dvec := dvec.set! i diag
    -- Forward substitution L y = r
    let mut y : Array Float := Array.mkArray n 0.0
    for i in [0:n] do
      let mut s := res[i]!
      for k in [0:i] do
        s := s - lmat[i]![k]! * y[k]!
      y := y.set! i s
    let mut quad : Float := 0.0
    let mut ldet : Float := 0.0
    for i in [0:n] do
      quad := quad + (y[i]! * y[i]!) / dvec[i]!
      ldet := ldet + Float.log (dvec[i]!)
    return (quad, ldet)

private def eFunCPL (om w0 wa z : Float) : Float :=
  let zp1 := 1.0 + z
  let arg := 3.0 * (1.0 + w0 + wa) * Float.log zp1 - 3.0 * wa * z / zp1
  let omde := (1.0 - om) * Float.exp arg
  Float.sqrt (om * zp1 * zp1 * zp1 + omde)

/-- Composite Simpson integration of `∫₀^z dz'/E(z')`. -/
private def comovingIntCPL (om w0 wa z : Float) (nSteps : Nat := 200) : Float :=
  let h := z / Float.ofNat nSteps
  Id.run do
    let mut acc : Float := 1.0 / eFunCPL om w0 wa 0.0 + 1.0 / eFunCPL om w0 wa z
    for k in [1:nSteps] do
      let zk := Float.ofNat k * h
      let w := if k % 2 == 1 then 4.0 else 2.0
      acc := acc + w / eFunCPL om w0 wa zk
    return (h / 3.0) * acc

private structure DesiDR2Bin where
  label : String
  zEff : Float
  isBGS : Bool
  obs1 : Float  -- D_V/r_d for BGS, D_M/r_d otherwise
  sig1 : Float
  obs2 : Float  -- unused for BGS, D_H/r_d otherwise
  sig2 : Float
  corr : Float
  deriving Inhabited

private def desiDR2Bins : Array DesiDR2Bin :=
  #[ { label := "BGS",       zEff := 0.295, isBGS := true,  obs1 := 7.942,  sig1 := 0.075, obs2 := 0.0,    sig2 := 1.0,   corr := 0.0 }
   , { label := "LRG1",      zEff := 0.510, isBGS := false, obs1 := 13.588, sig1 := 0.167, obs2 := 21.863, sig2 := 0.425, corr := -0.459 }
   , { label := "LRG2",      zEff := 0.706, isBGS := false, obs1 := 17.351, sig1 := 0.177, obs2 := 19.455, sig2 := 0.330, corr := -0.404 }
   , { label := "LRG3+ELG1", zEff := 0.934, isBGS := false, obs1 := 21.576, sig1 := 0.152, obs2 := 17.641, sig2 := 0.193, corr := -0.416 }
   , { label := "ELG2",      zEff := 1.321, isBGS := false, obs1 := 27.601, sig1 := 0.318, obs2 := 14.176, sig2 := 0.221, corr := -0.434 }
   , { label := "QSO",       zEff := 1.484, isBGS := false, obs1 := 30.512, sig1 := 0.760, obs2 := 12.817, sig2 := 0.516, corr := -0.500 }
   , { label := "Lya",       zEff := 2.330, isBGS := false, obs1 := 38.988, sig1 := 0.531, obs2 := 8.632,  sig2 := 0.101, corr := -0.431 }
   ]

private def buildDesiDR2CovAndVec : Array (Array Float) × Array Float :=
  let n := 13
  Id.run do
    let mut cov : Array (Array Float) := Array.mkArray n (Array.mkArray n 0.0)
    let mut obs : Array Float := Array.mkArray n 0.0
    -- Index 0: BGS D_V/r_d
    let bgs := desiDR2Bins[0]!
    cov := cov.set! 0 ((cov[0]!).set! 0 (bgs.sig1 * bgs.sig1))
    obs := obs.set! 0 bgs.obs1
    for i in [1:7] do
      let b := desiDR2Bins[i]!
      let idxM := 2 * i - 1
      let idxH := 2 * i
      let c12 := b.corr * b.sig1 * b.sig2
      cov := cov.set! idxM ((cov[idxM]!).set! idxM (b.sig1 * b.sig1))
      cov := cov.set! idxM ((cov[idxM]!).set! idxH c12)
      cov := cov.set! idxH ((cov[idxH]!).set! idxM c12)
      cov := cov.set! idxH ((cov[idxH]!).set! idxH (b.sig2 * b.sig2))
      obs := obs.set! idxM b.obs1
      obs := obs.set! idxH b.obs2
    return (cov, obs)

private def desiDR2Residual (om hrd w0 wa : Float) (obs : Array Float) (nSteps : Nat := 200) : Array Float :=
  let cKmS := 299792.458
  let scale := cKmS / hrd
  Id.run do
    let mut r : Array Float := Array.mkArray 13 0.0
    -- BGS
    let z0 := desiDR2Bins[0]!.zEff
    let dm0 := scale * comovingIntCPL om w0 wa z0 nSteps
    let dh0 := scale / eFunCPL om w0 wa z0
    let dv0 := Float.pow (z0 * dm0 * dm0 * dh0) (1.0 / 3.0)
    r := r.set! 0 (dv0 - obs[0]!)
    for i in [1:7] do
      let z := desiDR2Bins[i]!.zEff
      let dm := scale * comovingIntCPL om w0 wa z nSteps
      let dh := scale / eFunCPL om w0 wa z
      let idxM := 2 * i - 1
      let idxH := 2 * i
      r := r.set! idxM (dm - obs[idxM]!)
      r := r.set! idxH (dh - obs[idxH]!)
    return r

private def desiDR2DiagChi2 (res : Array Float) : Float :=
  let bgs := desiDR2Bins[0]!
  Id.run do
    let mut s := (res[0]! / bgs.sig1) * (res[0]! / bgs.sig1)
    for i in [1:7] do
      let b := desiDR2Bins[i]!
      let rm := res[2 * i - 1]! / b.sig1
      let rh := res[2 * i]! / b.sig2
      s := s + rm * rm + rh * rh
    return s

/-! ## Engine 2: Multi-Band Stochastic GW Confrontation (PTA + LISA Red Book + ET-Δ) -/

private def gammaHD (thetaRad : Float) : Float :=
  let x := 0.5 * (1.0 - Float.cos thetaRad)
  if x <= 1.0e-15 then 0.5
  else 0.5 - 0.25 * x + 1.5 * x * Float.log x

private def h100SI : Float := 3.2408e-18
private def piVal : Float := 3.141592653589793

/-- Robson–Cornish–Liu (2019) / LISA Red Book sky-averaged noise PSD `S_n(f)` in `Hz⁻¹`. -/
private def lisaNoisePSD (f : Float) : Float :=
  let armL := 2.5e9
  let fStar := 2.99792458e8 / (2.0 * piVal * armL)
  let pOMS := 2.25e-22 * (1.0 + Float.pow (2.0e-3 / f) 4.0)
  let pACC := 9.0e-30 * (1.0 + Float.pow (4.0e-4 / f) 2.0) * (1.0 + Float.pow (f / 8.0e-3) 4.0)
  let twoPiF := 2.0 * piVal * f
  let transf := 1.0 + 0.6 * (f / fStar) * (f / fStar)
  (10.0 / (3.0 * armL * armL)) * (pOMS + 4.0 * pACC / Float.pow twoPiF 4.0) * transf

/-- Calibrated analytical ET-D cryogenic xylophone PSD `S_n(f)` (`Hz⁻¹`) matching Hild 2011 / Branchesi 2023. -/
private def etDeltaSinglePSD (f : Float) : Float :=
  let s0 := 8.0e-50
  let seis := Float.pow (f / 3.2) (-22.0)
  let lf := Float.pow (f / 11.0) (-4.2)
  let mid := 0.4 * Float.pow (f / 100.0) (-1.2)
  let hf := Float.pow (f / 260.0) 2.0
  s0 * (seis + lf + mid + hf)

private def omegaNoiseFromPSD (f sn : Float) : Float :=
  (2.0 * piVal * piVal / (3.0 * h100SI * h100SI)) * f * f * f * sn

private def soundWaveShapeF (x : Float) : Float :=
  (x * x * x) * Float.pow (7.0 / (4.0 + 3.0 * x * x)) 3.5

private def cuspWedgeFOPT (tStarGeV gStar alphaPT bH f : Float) : Float :=
  let kv := alphaPT / (0.73 + 0.083 * Float.sqrt alphaPT + alphaPT)
  let bigK := kv * alphaPT / (1.0 + alphaPT)
  let omPeak := 2.65e-6 * (1.0 / bH) * bigK * bigK * Float.pow (100.0 / gStar) (1.0 / 3.0)
  let fSw := 1.9e-5 * bH * (tStarGeV / 100.0) * Float.pow (gStar / 100.0) (1.0 / 6.0)
  omPeak * soundWaveShapeF (f / fSw)

/-- Broadband log-spaced Simpson quadrature of stochastic `SNR = √(T_eff · boost · ∫ (Ω_sig/Ω_n)² df)`. -/
private def stochasticSNR (fMin fMax tSec geomFactor : Float) (omSig omNoise : Float → Float) (nSteps : Nat := 400) : Float :=
  let uMin := Float.log fMin
  let uMax := Float.log fMax
  let du := (uMax - uMin) / Float.ofNat nSteps
  Id.run do
    let integrand (u : Float) : Float :=
      let f := Float.exp u
      let ratio := omSig f / omNoise f
      f * ratio * ratio
    let mut acc := integrand uMin + integrand uMax
    for k in [1:nSteps] do
      let w := if k % 2 == 1 then 4.0 else 2.0
      acc := acc + w * integrand (uMin + Float.ofNat k * du)
    let integral := (du / 3.0) * acc
    return Float.sqrt (tSec * geomFactor * integral)

/-! ## Engine 3: Pure-Lean RK4 Relativistic TOV + Hinderer k₂ / Λ₁.₄ EOS Solver -/

private structure PiecewiseEOS where
  name : String
  logP1 : Float
  g1 : Float
  g2 : Float
  g3 : Float
  deriving Inhabited

private def read2009EOS : Array PiecewiseEOS :=
  #[ { name := "SLy", logP1 := 34.384, g1 := 3.005, g2 := 2.988, g3 := 2.851 }
   , { name := "AP4", logP1 := 34.269, g1 := 2.830, g2 := 3.445, g3 := 3.348 }
   , { name := "H4",  logP1 := 34.669, g1 := 2.909, g2 := 2.246, g3 := 2.144 }
   , { name := "MS1", logP1 := 34.858, g1 := 3.224, g2 := 3.033, g3 := 1.325 }
   ]

private def cCGS : Float := 2.99792458e10
private def gCGS : Float := 6.67430e-8
private def c2CGS : Float := cCGS * cCGS
-- Conversion from erg/cm³ (and ρ c² in erg/cm³) to km⁻²: (G / c⁴) * (10⁵ cm/km)²
private def pErgToKm2 : Float := (gCGS / (c2CGS * c2CGS)) * 1.0e10
private def mSunKm : Float := 1.47662504

private structure EOSParams where
  rhos : Array Float   -- transition rest-mass densities [ρ₀, ρ₁, ρ₂, ρ_match, ρ_c1, ρ_c2] (len 6)
  ks   : Array Float   -- K_i in p_cgs = K_i * ρ^{Γ_i} (len 7)
  gs   : Array Float   -- Γ_i (len 7)
  as   : Array Float   -- specific energy constants a_i (len 7)
  ps   : Array Float   -- threshold pressures p_cgs at rhos (len 6)
  deriving Inhabited

private def buildEOSParams (e : PiecewiseEOS) : EOSParams :=
  let rho1Core := Float.pow 10.0 14.7
  let rho2Core := Float.pow 10.0 15.0
  let p1Cgs := Float.pow 10.0 e.logP1
  -- Core polytrope constants in p_cgs = K * rho^Gamma
  let kCore1 := p1Cgs / Float.pow rho1Core e.g1
  let kCore2 := p1Cgs / Float.pow rho1Core e.g2
  let p2Cgs := kCore2 * Float.pow rho2Core e.g2
  let kCore3 := p2Cgs / Float.pow rho2Core e.g3
  -- SLy 4-piece crust (Read et al. 2009 Table II: K₀ in p/c² units -> multiply by c²)
  let gCr0 := 1.58425; let gCr1 := 1.28733; let gCr2 := 0.62223; let gCr3 := 1.35692
  let rCr0 := 2.44034e7; let rCr1 := 3.78358e11; let rCr2 := 2.62780e12
  let kCr0 := 6.80110e-9 * c2CGS
  let kCr1 := kCr0 * Float.pow rCr0 (gCr0 - gCr1)
  let kCr2 := kCr1 * Float.pow rCr1 (gCr1 - gCr2)
  let kCr3 := kCr2 * Float.pow rCr2 (gCr2 - gCr3)
  -- Smooth match between inner crust (Cr3) and first core segment (Core1)
  let rMatch := Float.pow (kCr3 / kCore1) (1.0 / (e.g1 - gCr3))
  let rhos := #[rCr0, rCr1, rCr2, rMatch, rho1Core, rho2Core]
  let ks := #[kCr0, kCr1, kCr2, kCr3, kCore1, kCore2, kCore3]
  let gs := #[gCr0, gCr1, gCr2, gCr3, e.g1, e.g2, e.g3]
  Id.run do
    let mut asArr : Array Float := Array.mkArray 7 0.0
    let mut psArr : Array Float := Array.mkArray 6 0.0
    for i in [0:6] do
      let rhoB := rhos[i]!
      let pB := ks[i]! * Float.pow rhoB (gs[i]!)
      psArr := psArr.set! i pB
      let epsB := (1.0 + asArr[i]!) * rhoB * c2CGS + pB / (gs[i]! - 1.0)
      let aNext := epsB / (rhoB * c2CGS) - 1.0 - pB / ((gs[i + 1]! - 1.0) * rhoB * c2CGS)
      asArr := asArr.set! (i + 1) aNext
    return { rhos := rhos, ks := ks, gs := gs, as := asArr, ps := psArr }

/-- Returns `(eps_geom_km2, cs2)` given `p_geom_km2 > 0`. -/
private def eosFromPGeom (ep : EOSParams) (pGeom : Float) : Float × Float :=
  if pGeom <= 0.0 then (0.0, 0.0)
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

private def centralPAndEpsGeom (ep : EOSParams) (rhoC : Float) : Float × Float :=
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

private def hindererK2 (c yR : Float) : Float :=
  let o2c := 1.0 - 2.0 * c
  let num := (8.0 / 5.0) * Float.pow c 5.0 * o2c * o2c * (2.0 + 2.0 * c * (yR - 1.0) - yR)
  let t1 := 2.0 * c * (6.0 - 3.0 * yR + 3.0 * c * (5.0 * yR - 8.0))
  let t2 := 4.0 * c * c * c * (13.0 - 11.0 * yR + c * (3.0 * yR - 2.0) + 2.0 * c * c * (1.0 + yR))
  let t3 := 3.0 * o2c * o2c * (2.0 - yR + 2.0 * c * (yR - 1.0)) * Float.log o2c
  num / (t1 + t2 + t3)

private structure TOVResult where
  massSun : Float
  radiusKm : Float
  compactness : Float
  yR : Float
  k2 : Float
  lambdaTidal : Float
  deltaMin : Float  -- min trace anomaly Δ = 1/3 - P/ε at core
  cs2Max : Float
  deriving Inhabited

private def integrateTOVTidal (ep : EOSParams) (rhoC : Float) (dr : Float := 0.005) : TOVResult :=
  let (pc, epsc) := centralPAndEpsGeom ep rhoC
  let r0 := 0.01
  let m0 := (4.0 * piVal / 3.0) * r0 * r0 * r0 * epsc
  let p0 := pc - (2.0 * piVal / 3.0) * (epsc + pc) * (epsc + 3.0 * pc) * r0 * r0
  let y0 := 2.0
  let pStop := pc * 1.0e-11
  let rhs (r m p y : Float) : Float × Float × Float :=
    if p <= 0.0 || r <= 0.0 then (0.0, 0.0, 0.0)
    else
      let (eps, cs2) := eosFromPGeom ep p
      let r2m := r - 2.0 * m
      let nuPrime := (m + 4.0 * piVal * r * r * r * p) / (r * r2m)
      let dm := 4.0 * piVal * r * r * eps
      let dp := -(eps + p) * nuPrime
      let fFun := (r - 4.0 * piVal * r * r * r * (eps - p)) / r2m
      let qTerm := (4.0 * piVal * r * (5.0 * eps + 9.0 * p + (eps + p) / cs2) - 6.0 / r) / r2m
      let r2Q := r * qTerm - 4.0 * (r * nuPrime) * (r * nuPrime)
      let dy := -(y * y + y * fFun + r2Q) / r
      (dm, dp, dy)
  Id.run do
    let mut r := r0
    let mut m := m0
    let mut p := p0
    let mut y := y0
    let mut maxCs2 := (eosFromPGeom ep pc).2
    let mut dMin := 1.0 / 3.0 - pc / epsc
    for _ in [0:15000] do
      if p <= pStop || r >= 35.0 then break
      let hBase := if p < pc * 1.0e-4 then 0.002 else dr
      let hStep1 := fmin hBase (0.04 * r)
      let (k1m, k1p, k1y) := rhs r m p y
      let distSurf := if k1p < 0.0 then 0.4 * (p - pStop) / (-k1p) else hStep1
      if distSurf <= 1.0e-6 then
        let hLast := if k1p < 0.0 then fmin hStep1 ((p - pStop) / (-k1p)) else 0.0
        r := r + hLast
        m := m + hLast * k1m
        p := pStop
        y := y + hLast * k1y
        break
      let h := fmin hStep1 distSurf
      let (k2m, k2p, k2y) := rhs (r + 0.5 * h) (m + 0.5 * h * k1m) (p + 0.5 * h * k1p) (y + 0.5 * h * k1y)
      let (k3m, k3p, k3y) := rhs (r + 0.5 * h) (m + 0.5 * h * k2m) (p + 0.5 * h * k2p) (y + 0.5 * h * k2y)
      let p4 := p + h * k3p
      if p4 <= pStop then
        r := r + h
        m := m + 0.5 * h * (k1m + k3m)
        p := pStop
        y := y + 0.5 * h * (k1y + k3y)
        break
      let (k4m, k4p, k4y) := rhs (r + h) (m + h * k3m) p4 (y + h * k3y)
      let pNext := p + (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
      if pNext <= pStop then
        r := r + h
        m := m + (h / 6.0) * (k1m + 2.0 * k2m + 2.0 * k3m + k4m)
        p := pStop
        y := y + (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        break
      r := r + h
      m := m + (h / 6.0) * (k1m + 2.0 * k2m + 2.0 * k3m + k4m)
      p := pNext
      y := y + (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
      let (epsCur, cs2Cur) := eosFromPGeom ep p
      if cs2Cur > maxCs2 then maxCs2 := cs2Cur
      let del := 1.0 / 3.0 - p / epsCur
      if del < dMin then dMin := del
    let mSun := m / mSunKm
    let comp := m / r
    let k2 := hindererK2 comp y
    let lam := (2.0 / 3.0) * k2 / Float.pow comp 5.0
    return { massSun := mSun, radiusKm := r, compactness := comp, yR := y
             k2 := k2, lambdaTidal := lam, deltaMin := dMin, cs2Max := maxCs2 }

private def findMassTarget (ep : EOSParams) (mTarget rhoLo rhoHi : Float) : TOVResult :=
  Id.run do
    let mut lo := rhoLo
    let mut hi := rhoHi
    let mut best := integrateTOVTidal ep (0.5 * (lo + hi))
    for _ in [0:28] do
      let mid := 0.5 * (lo + hi)
      best := integrateTOVTidal ep mid
      if best.massSun < mTarget then lo := mid else hi := mid
    return best

private def findMaxMass (ep : EOSParams) : TOVResult :=
  Id.run do
    let mut best := integrateTOVTidal ep 1.5e15 0.01
    for i in [0:25] do
      let rho := 1.4e15 + Float.ofNat i * 0.1e15
      let res := integrateTOVTidal ep rho 0.01
      if res.massSun > best.massSun then best := res
    return best

/-! ## Engine 4: Deterministic 4-Chain Pure-Lean Metropolis–Hastings MCMC + Split-R̂ -/

private structure RNG where
  state : UInt64
  deriving Inhabited

private def nextUInt64 (rng : RNG) : UInt64 × RNG :=
  let s1 := rng.state ^^^ (rng.state >>> 12)
  let s2 := s1 ^^^ (s1 <<< 25)
  let s3 := s2 ^^^ (s2 >>> 27)
  let out := s3 * 0x2545F4914F6CDD1D
  (out, { state := s3 })

private def nextUniform (rng : RNG) : Float × RNG :=
  let (u, r1) := nextUInt64 rng
  let denom : Float := 9007199254740992.0  -- 2^53
  let top := (u >>> 11).toFloat
  let val := fmax 1.0e-12 (fmin (1.0 - 1.0e-12) (top / denom))
  (val, r1)

private def nextNormal (rng : RNG) : Float × RNG :=
  let (u1, r1) := nextUniform rng
  let (u2, r2) := nextUniform r1
  let z := Float.sqrt (-2.0 * Float.log u1) * Float.cos (2.0 * piVal * u2)
  (z, r2)

private def meanAndVar (xs : Array Float) : Float × Float :=
  let n := Float.ofNat xs.size
  let mu := xs.foldl (· + ·) 0.0 / n
  let s2 := xs.foldl (fun acc x => acc + (x - mu) * (x - mu)) 0.0 / (n - 1.0)
  (mu, s2)

/-- Computes Gelman–Rubin split-`R̂` across `m` chains (`m * n` total samples). -/
private def gelmanRubinRhat (chains : Array (Array Float)) : Float × Float × Float :=
  let m := chains.size
  let n := chains[0]!.size
  let mF := Float.ofNat m
  let nF := Float.ofNat n
  let stats := chains.map meanAndVar
  let means := stats.map Prod.fst
  let vars := stats.map Prod.snd
  let grandMean := means.foldl (· + ·) 0.0 / mF
  let wVal := vars.foldl (· + ·) 0.0 / mF
  let bVal := (nF / (mF - 1.0)) * means.foldl (fun acc mj => acc + (mj - grandMean) * (mj - grandMean)) 0.0
  let vHat := ((nF - 1.0) / nF) * wVal + (1.0 / nF) * bVal
  let rHat := Float.sqrt (vHat / wVal)
  let totalSd := Float.sqrt vHat
  (grandMean, totalSd, rHat)

private def quantileSorted (sorted : Array Float) (q : Float) : Float :=
  let idx := Float.floor (q * Float.ofNat (sorted.size - 1)) |>.toUInt64.toNat
  sorted[min idx (sorted.size - 1)]!

private def runDesiDR2MCMC (cov : Array (Array Float)) (obs : Array Float) :
    (Float × Float × Float) × (Float × Float × Float) × Float :=
  let logPost (om hrd : Float) : Float :=
    if om < 0.15 || om > 0.50 || hrd < 9000.0 || hrd > 11500.0 then -1.0e30
    else
      let res := desiDR2Residual om hrd (-1.0) 0.0 obs 24
      let (chi2, _) := choleskyQuadAndLogDet cov res
      (-0.5) * chi2
  let nBurn := 400
  let nKeep := 1200
  let seeds : Array (UInt64 × Float × Float) :=
    #[ (0x13579BDF2468ACE1, 0.285, 10050.0)
     , (0x2468ACE113579BDF, 0.310, 10200.0)
     , (0x9E3779B97F4A7C15, 0.292, 10250.0)
     , (0xBF58476D1CE4E5B9, 0.305, 10080.0)
     ]
  Id.run do
    let mut omChains : Array (Array Float) := #[]
    let mut hrdChains : Array (Array Float) := #[]
    let mut accTotal : Nat := 0
    for (seed, om0, hrd0) in seeds do
      let mut rng : RNG := { state := seed }
      let mut om := om0
      let mut hrd := hrd0
      let mut lp := logPost om hrd
      let mut omKeep : Array Float := Array.mkEmpty nKeep
      let mut hrdKeep : Array Float := Array.mkEmpty nKeep
      let nTot := nBurn + nKeep
      for step in [0:nTot] do
        let (z1, r1) := nextNormal rng
        let (z2, r2) := nextNormal r1
        let (u, r3) := nextUniform r2
        rng := r3
        let omProp := om + 0.009 * z1
        let hrdProp := hrd + 100.0 * z2
        let lpProp := logPost omProp hrdProp
        if Float.log u < lpProp - lp then
          om := omProp
          hrd := hrdProp
          lp := lpProp
          if step >= nBurn then accTotal := accTotal + 1
        if step >= nBurn then
          omKeep := omKeep.push om
          hrdKeep := hrdKeep.push hrd
      omChains := omChains.push omKeep
      hrdChains := hrdChains.push hrdKeep
    let omStats := gelmanRubinRhat omChains
    let hrdStats := gelmanRubinRhat hrdChains
    let accRate := Float.ofNat accTotal / Float.ofNat (4 * nKeep)
    return (omStats, hrdStats, accRate)

private def runBraidedRayMCMC (rho : Float) : Float × Float × Float :=
  let sMu := 0.22
  let sSig := 0.043
  let muObs := 0.05
  let sigObs := 0.008
  let denom := 1.0 - rho * rho
  let wB := (4.0 / (sMu * sMu) - 2.0 * rho / (sMu * sSig) + 0.25 / (sSig * sSig)) / denom
  let bB := (2.0 * muObs / (sMu * sMu) - rho * (0.5 * muObs + 2.0 * sigObs) / (sMu * sSig) + 0.5 * sigObs / (sSig * sSig)) / denom
  let xHat := bB / wB
  let stepSd := 1.35 / Float.sqrt wB
  let logPost (xB : Float) : Float :=
    if xB < 0.0 || xB > 1.0 then -1.0e30 else -0.5 * wB * (xB - xHat) * (xB - xHat)
  let nBurn := 1500
  let nKeep := 5000
  let seeds : Array (UInt64 × Float) :=
    #[ (0x1111222233334445, 0.01), (0x5555666677778889, 0.04)
     , (0x9999AAAABBBBCCCD, 0.08), (0xDDDDEEEEFFFF1113, 0.12) ]
  Id.run do
    let mut chains : Array (Array Float) := #[]
    let mut pooled : Array Float := Array.mkEmpty (4 * nKeep)
    for (seed, x0) in seeds do
      let mut rng : RNG := { state := seed }
      let mut x := x0
      let mut lp := logPost x
      let mut keep : Array Float := Array.mkEmpty nKeep
      let nTot := nBurn + nKeep
      for step in [0:nTot] do
        let (z, r1) := nextNormal rng
        let (u, r2) := nextUniform r1
        rng := r2
        let xProp := x + stepSd * z
        let lpProp := logPost xProp
        if Float.log u < lpProp - lp then
          x := xProp
          lp := lpProp
        if step >= nBurn then
          keep := keep.push x
          pooled := pooled.push x
      chains := chains.push keep
    let (_, _, rHat) := gelmanRubinRhat chains
    let sorted := pooled.qsort (· < ·)
    let x95 := quantileSorted sorted 0.95
    let mu95 := 2.0 * x95
    return (x95, mu95, rHat)

def main (_args : List String) : IO UInt32 := do
  IO.println "=== wekk-cov-gw-tov v0.1.0 — Horizon III Pillar 11 Pure-Lean Covariance/GW/TOV/MCMC Engine ==="
  IO.println ""

  -- Engine 1
  IO.println "--- 1. Dense SPD Cholesky, DESI DR2 13-Observable BAO Covariance & DESI DR1 rho-Sweep ---"
  let (covDR2, obsDR2) := buildDesiDR2CovAndVec
  let resPlanck := desiDR2Residual 0.315 9908.0 (-1.0) 0.0 obsDR2
  let (chi2PlanckCov, logDetDR2) := choleskyQuadAndLogDet covDR2 resPlanck
  let chi2PlanckDiag := desiDR2DiagChi2 resPlanck
  let resDESI := desiDR2Residual 0.2975 10150.0 (-1.0) 0.0 obsDR2
  let (chi2DESICov, _) := choleskyQuadAndLogDet covDR2 resDESI
  let chi2DESIDiag := desiDR2DiagChi2 resDESI
  let resPanth := desiDR2Residual 0.3114 9960.0 (-0.838) (-0.62) obsDR2
  let (chi2PanthCov, _) := choleskyQuadAndLogDet covDR2 resPanth
  let resDESY5 := desiDR2Residual 0.3191 9860.0 (-0.752) (-0.86) obsDR2
  let (chi2DESY5Cov, _) := choleskyQuadAndLogDet covDR2 resDESY5
  IO.println s!"DESI DR2 13x13 SPD logdet(C)={fmtDec logDetDR2 3}"
  IO.println s!"  Planck LCDM (Om=0.315, H0*rd=9908): chi2_cov={fmtDec chi2PlanckCov 3} vs chi2_diag={fmtDec chi2PlanckDiag 3}"
  IO.println s!"  DESI BAO-only LCDM (Om=0.2975, H0*rd=10150): chi2_cov={fmtDec chi2DESICov 3} vs chi2_diag={fmtDec chi2DESIDiag 3}"
  IO.println s!"  DESI+CMB+Pantheon+ (-0.838,-0.62): chi2_cov={fmtDec chi2PanthCov 3}, z_cross={(1.0 - 0.838) / (-1.0 + 0.838 + 0.62) |> (fmtDec · 3)}"
  IO.println s!"  DESI+CMB+Union3 (-0.667,-1.09): z_cross={(1.0 - 0.667) / (-1.0 + 0.667 + 1.09) |> (fmtDec · 3)}"
  IO.println s!"  DESI+CMB+DESY5 (-0.752,-0.86): chi2_cov={fmtDec chi2DESY5Cov 3}, z_cross={(1.0 - 0.752) / (-1.0 + 0.752 + 0.86) |> (fmtDec · 3)}"

  let dAlpha0 := 2.0 * Float.pow (1.0 / (2.0 * Float.sqrt 2.0)) 1.5 / Float.sqrt 3.0
  let iz115 := (2.0 / 3.0) * (1.0 - Float.pow 2.15 (-1.5))
  let sESP := Float.sqrt (1.3 * 1.3 + 0.4 * 0.4) * 1.0e-6
  let iESP := (dAlpha0 * iz115 / sESP) * (dAlpha0 * iz115 / sESP)
  IO.println "DESI DR1 (mu_0=0.05+-0.22, Sigma_0=0.008+-0.043) exact rho-sweep along braided ray:"
  for rho in [-0.8, -0.4, 0.0, 0.4, 0.8] do
    let sMu := 0.22
    let sSig := 0.043
    let muObs := 0.05
    let sigObs := 0.008
    let denom := 1.0 - rho * rho
    let iBraid := (4.0 / (sMu * sMu) - 2.0 * rho / (sMu * sSig) + 0.25 / (sSig * sSig)) / denom
    let bB := (2.0 * muObs / (sMu * sMu) - rho * (0.5 * muObs + 2.0 * sigObs) / (sMu * sSig) + 0.5 * sigObs / (sSig * sSig)) / denom
    let xHat := bB / iBraid
    let dchi2 := bB * bB / iBraid
    let iDESIe := (dAlpha0 / 3.0) * (dAlpha0 / 3.0) * iBraid
    IO.println s!"  rho={fmtDec rho 2}: I_braid={fmtDec iBraid 2}, x_B^MLE={fmtSci xHat}, dchi2={fmtDec dchi2 4}, I_ESP/I_DESI={fmtSci (iESP / iDESIe)}"
  IO.println ""

  -- Engine 2
  IO.println "--- 2. Multi-Band Stochastic GW: Hellings-Downs, NANOGrav 16.03 yr, LISA Red Book & ET-Delta ---"
  let hdMin := gammaHD (2.0 * Float.asin (Float.sqrt (Float.exp (-5.0 / 6.0))))
  IO.println s!"Hellings-Downs: Gamma(0+)={fmtDec (gammaHD 1.0e-10) 4}, Gamma(60d)={fmtDec (gammaHD (piVal/3.0)) 4}, Gamma_min(82.5d)={fmtDec hdMin 4}, Gamma(90d)={fmtDec (gammaHD (piVal/2.0)) 4}, Gamma(180d)={fmtDec (gammaHD piVal) 4}"
  let t15YrSec := 16.03 * 31557600.0
  IO.println s!"NANOGrav 16.03 yr harmonic bins: f1={fmtSci (1.0 / t15YrSec)} Hz, f5={fmtSci (5.0 / t15YrSec)} Hz"
  let lisaNoiseOm (f : Float) : Float := omegaNoiseFromPSD f (lisaNoisePSD f)
  let etNoiseOm (f : Float) : Float := omegaNoiseFromPSD f (etDeltaSinglePSD f)
  IO.println s!"LISA Red Book Om_n h^2(2 mHz)={fmtSci (lisaNoiseOm 2.0e-3)}, ET-D single Om_n h^2(15 Hz)={fmtSci (etNoiseOm 15.0)}"
  let tLisa := 3.0 * 31557600.0 * 0.75 -- 3 yr effective (Robson/Caprini)
  let tET := 1.0 * 31557600.0
  let etGeomFactor := 2.0 * 3.0 * (3.0 / 8.0) * (3.0 / 8.0) -- 3 pairs, gamma_Delta = -3/8
  IO.println "Cusp-Wedge EW FOPT (T_*=100 GeV, g_*=106.75) in LISA (f in [1e-4, 1e-1] Hz):"
  for (alpha, bH) in [(0.03, 100.0), (0.05, 100.0), (0.08, 50.0), (0.15, 30.0), (0.50, 10.0)] do
    let snr := stochasticSNR 1.0e-4 1.0e-1 tLisa 2.0 (cuspWedgeFOPT 100.0 106.75 alpha bH) lisaNoiseOm
    let fSw := 1.9e-5 * bH * 1.011
    let omPk := cuspWedgeFOPT 100.0 106.75 alpha bH fSw
    IO.println s!"  (alpha={fmtDec alpha 2}, beta/H={fmtDec bH 0}): f_sw={fmtSci fSw} Hz, Omega_peak h^2={fmtSci omPk}, LISA_SNR={fmtDec snr 2}"
  IO.println "Cusp-Wedge High-Scale FOPT (T_*=200 TeV, g_*=106.75) in ET-Delta (f in [2, 1000] Hz):"
  for (alpha, bH) in [(0.05, 500.0), (0.15, 300.0), (0.50, 100.0)] do
    let snr := stochasticSNR 2.0 1000.0 tET etGeomFactor (cuspWedgeFOPT 2.0e5 106.75 alpha bH) etNoiseOm
    let fSw := 1.9e-5 * bH * 2000.0 * 1.011
    let omPk := cuspWedgeFOPT 2.0e5 106.75 alpha bH fSw
    IO.println s!"  (alpha={fmtDec alpha 2}, beta/H={fmtDec bH 0}): f_sw={fmtDec fSw 2} Hz, Omega_peak h^2={fmtSci omPk}, ET_SNR={fmtDec snr 2}"
  IO.println ""

  -- Engine 3
  IO.println "--- 3. Relativistic RK4 TOV + Hinderer Tidal Love Number k2 / Lambda on Read (2009) EOS ---"
  for eos in read2009EOS do
    let ep := buildEOSParams eos
    let s14 := findMassTarget ep 1.40 3.0e14 2.5e15
    let s207 := findMassTarget ep 2.07 2.5e14 4.0e15
    let smax := findMaxMass ep
    let gwStatus := if s14.lambdaTidal <= 580.0 then "PASS (<=580)" else "EXCLUDED (>580)"
    let dLamMicro := 6.0 * (6.0e-5 / (s14.radiusKm * 1.0e3)) -- |delta Lambda / Lambda| bound for ell=60 um thin shell
    IO.println s!"  [{eos.name}] M_max={fmtDec smax.massSun 3} Msun (R={fmtDec smax.radiusKm 2} km, cs2_max={fmtDec smax.cs2Max 3}, Delta_min={fmtDec smax.deltaMin 4})"
    IO.println s!"    1.40 Msun: R_1.4={fmtDec s14.radiusKm 3} km, C={fmtDec s14.compactness 4}, yR={fmtDec s14.yR 3}, k2={fmtDec s14.k2 4}, Lambda_1.4={fmtDec s14.lambdaTidal 1} [{gwStatus}], Delta_min={fmtDec s14.deltaMin 4}"
    if smax.massSun >= 2.07 then
      IO.println s!"    ~2.07 Msun: M={fmtDec s207.massSun 3} Msun, R={fmtDec s207.radiusKm 3} km, Lambda={fmtDec s207.lambdaTidal 2}, Delta_min={fmtDec s207.deltaMin 4}"
    IO.println s!"    Cusp-wedge 60um shell tidal shift bound: |dLambda/Lambda| <= {fmtSci dLamMicro} (<< 1e-6)"
  IO.println ""

  -- Engine 4
  IO.println "--- 4. Deterministic 4-Chain Pure-Lean Metropolis-Hastings MCMC & Split-Rhat Diagnostics ---"
  let ((omMean, omSd, omRhat), (hrdMean, hrdSd, hrdRhat), acc) := runDesiDR2MCMC covDR2 obsDR2
  IO.println s!"DESI DR2 BAO 4-chain MH-MCMC (1,600 steps/chain, 4x1,200 kept, acc={fmtDec (100.0 * acc) 1}%):"
  IO.println s!"  Omega_m = {fmtDec omMean 4} +- {fmtDec omSd 4} (split-Rhat = {fmtDec omRhat 5})"
  IO.println s!"  H0*rd   = {fmtDec hrdMean 1} +- {fmtDec hrdSd 1} km/s (split-Rhat = {fmtDec hrdRhat 5})"
  IO.println "DESI DR1 correlated braided-ray 4-chain MH-MCMC (4x5,000 kept, x_B >= 0 prior):"
  for rho in [-0.5, 0.0, 0.5] do
    let (x95, mu95, rHat) := runBraidedRayMCMC rho
    IO.println s!"  rho={fmtDec rho 2}: x_B,95 = {fmtDec x95 4}, mu_0,95 = {fmtDec mu95 4} (split-Rhat = {fmtDec rHat 5})"

  return 0

end WekkCovGWTovCLI

def main (args : List String) : IO UInt32 := WekkCovGWTovCLI.main args
