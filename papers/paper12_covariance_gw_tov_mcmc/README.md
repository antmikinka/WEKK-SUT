# Series E1-I (Paper 12) — Full Covariance-Matrix Confrontation, Multi-Band Gravitational Waves, Relativistic Neutron-Star Tidal Deformability, Direct Raw Data Ingestion, and Pure-Lean MCMC

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, and standalone `arxiv_e1_1.tar.gz`) with four native vector TikZ figures and zero Python dependencies.

## Scope

Consolidates the summary-statistic empirical baselines (`RealDataConfrontation`: one-sided MICROSCOPE $S > 9.30\times 10^{11}$, DESI DR1 BIC, Beeks $K_{\mathrm{Th}} = 5900\pm 2300$, Eöt-Wash $3.4\,\mathrm{meV}$ island, QCD $1-3w=3\Delta$, and Double-Pulsar Yukawa shielding) together with full covariant, nonlinear, MCMC, and raw collaboration ingestion in **100% pure Lean 4**:

1. **Full $N\times N$ SPD Covariance Algebra, DESI DR2 Block BAO & DESI DR1 $\rho$-Sweep:** General `LDLᵀ` Cholesky factorization, Schur marginalization, and Woodbury updates; exact `ρ`-sweep over all cross-correlations $\rho \in (-1, 1)$ of `Ishak et al. (2025)` `(μ₀, Σ₀)` proving uniform `ESPRESSO` dominance (`I_ESP > 10⁸ I_DESI`); `DESI DR2 Table IV` (`Abdul-Karim et al. 2025`) 13-observable correlated BAO `χ²` and exact proof that canonical minimally coupled scalar quintessence (`w ≥ -1`) cannot cross the phantom divide (`z_cross ∈ (0.35, 0.45)`).
2. **Multi-Band Stochastic Gravitational Waves (NANOGrav 15-yr + LISA Red Book + Einstein Telescope `ET-Δ`):** Exact Hellings–Downs correlation (`x_min = exp(-5/6) ∈ (0.43, 0.44)`, antipodal `1/4`), Thrane–Romano matched-filter `SNR ∝ √T` & PLS Cauchy–Schwarz optimality, LISA Red Book `1–5 mHz` reach rescuing Series P1-II's perturbative electroweak cusp-wedge FOPTs (`α = 0.05, β/H_* = 100`), Einstein Telescope `60°` triangle overlap `γ_Δ(0) = -3/8` probing `T_* = 200 TeV`, and NANOGrav `16.03 yr` fundamental bin & prior-volume Bayes-factor sensitivity.
3. **Relativistic TOV + Hinderer Tidal Love Number `k₂ / Λ₁.₄`:** Exact TOV monotonicity and Buchdahl `C < 4/9` bound, Hinderer (`2008`) `k₂(C, y_R)` with black-hole zero-Love vanishing `k₂(1/2, y) = 0`, live pure-Lean RK4 integration of Read (`2009`) `SLy`, `AP4`, `H4`, `MS1` piecewise-polytropic EOS curves against `GW170817` (`Λ₁.₄ ≤ 580`) and NICER `J0437`/`J0740`, and relativistic Klein–Gordon thin-shell proof that submillimeter cusp-wedge ranges (`ℓ ≤ 60 μm`) shift `Λ₁.₄` by `< 10⁻⁶`.
4. **Deterministic Pure-Lean MCMC & Raw Public Data Ingestion:** Kernel-proved pointwise detailed balance and split-`R̂ < 1.01` convergence driving live 4-chain MCMC alongside direct byte-level ingestion of DESI DR2 Cobaya, GW170817 (`3,952` draws), NANOGrav 15-yr KDE (`Zenodo 10344086`), and Kapner (`2007`) 87-point Eöt-Wash residuals.

## Build Instructions

```bash
cd papers/paper12_covariance_gw_tov_mcmc
tectonic main.tex
```

## Lean 4 Verification & Pure-Lean CLI Anchors

- [`../../lean/WekkSut/RealDataConfrontation.lean`](../../lean/WekkSut/RealDataConfrontation.lean) (`18` summary-baseline theorems)
- [`../../lean/WekkSut/CovarianceGWTovMCMC.lean`](../../lean/WekkSut/CovarianceGWTovMCMC.lean) (`18` covariance/GW/TOV/MCMC theorems)
- [`../../lean/WekkSut/RawPublicDataIngestion.lean`](../../lean/WekkSut/RawPublicDataIngestion.lean) (`18` raw-ingestion soundness theorems)
- [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (**`420` audited declarations across `30` modules**, `0 sorry`, `0` custom axioms)
- Pure-Lean executables: `wekk-data-pipeline`, `wekk-cov-gw-tov`, `wekk-raw-ingest`
