import LeanThClock.HaloLineshape
import LeanThClock.Interferometer

/-!
# `LeanThClock`: Standalone $^{229}\mathrm{Th}$ Nuclear Clock & Atom Interferometer Signal Library (Lean 4)

Standalone formal verification and computable signal-pipeline library (zero `WekkSut` imports; builds
on Mathlib + `LeanScalarTensor`) covering:
1. **$^{229}\mathrm{Th}$ Nuclear-Clock & Virial Halo Lineshapes (`HaloLineshape.lean`)**:
   - Exact rigid dilaton–Maxwell coupling line `|d_e(S)| = 2/√(3+S)` (`d_e² = 4 α_PPN²`),
   - Exact asymmetric Maxwell–Boltzmann Virial halo PSD peak at `Δω_peak = m v₀² / 4` (`u = 1/2`),
   - Exact Rayleigh stochastic amplitude PDF normalization & unit second moment (`HasDerivAt` + `Tendsto`),
   - Elementary `Real.add_one_lt_exp` brackets on 95% (`4 < 1/a_95 < 5`) and 90% (`3 < 1/a_90 < 10/3`) CL
     stochastic amplitude penalties plus coherent/incoherent `(τ_coh / T)^{1/4}` crossover,
   - Certified numerical bounds for Paper 2's `10^{-18} eV` nuclear-clock & `3.4 meV` sub-mm benchmarks.
2. **AION / MAGIS / AEDGE Atom Gradiometers & Dual-Channel Discriminator (`Interferometer.lean`)**:
   - Exact `intervalIntegral` Mach–Zehnder two-gradiometer ULDM phase response
     `(8/m) sin²(mT/2) sin(mL/2) cos(m(t₀ + T + L/2) + φ)`,
   - Global envelope & exact resonant transfer peaks,
   - Parameter-free `^{229}\mathrm{Th}/^{87}\mathrm{Sr}` dual-channel discriminator `K_Th / 2` cancelling
     `S`, `ρ_DM`, `m`, and stochastic Rayleigh amplitude `a_stoch`,
   - Certified AION-100 / MAGIS-100 & space AEDGE peak phase benchmarks.
-/
