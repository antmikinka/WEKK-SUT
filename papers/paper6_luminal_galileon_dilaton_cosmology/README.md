# Series P1-III (Paper 6): Cosmological Dynamics, Bellini–Sawicki Stability, ISW Interference, Quasar $\Delta\alpha/\alpha$ Confrontation, and Lunar Laser Ranging in Luminal Cubic Galileon–Dilaton Gravity

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, and standalone `arxiv_p1_3.tar.gz`) with native vector TikZ figures (zero Python scripts).

## Build Instructions

```bash
cd papers/paper6_luminal_galileon_dilaton_cosmology
tectonic main.tex
```

## Lean 4 Verification Anchors

All 16 theorems—covering canonical conformal couplings, exact FLRW covariant conservation & dust shift-symmetry first integral, Bellini–Sawicki unitary-gauge stability & `ε_H` cancellation, exact 2×2 quasistatic `(μ, Σ, η)`, the ISW-lock manifold & subluminal `c_s² < 2/3` braided attractor, ESPRESSO/VLT quasar saturation & `Λ_3^DE` falsification, exact Dvali–Gruzinov–Zaldarriaga LLR precession `(3/32) H_0`, the universal low-`Λ_3` survival window, and the mandatory `> 3333×` EFT cutoff trade-off—are formally verified inside our **`420`-declaration, `30`-module** Lean 4 suite (`v4.14.0` + Mathlib):
- [`../../lean/WekkSut/GalileonDilatonCosmology.lean`](../../lean/WekkSut/GalileonDilatonCosmology.lean) (`16` theorems)
- [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (`420` total audited declarations, `0 sorry`, `0` custom axioms)

## Companion Series

- **Series P1-I** ([`../paper2_4d_phenomenology_cusp/README.md`](../paper2_4d_phenomenology_cusp/README.md)) — Static Solar System Vainshtein rescue benchmark, cusp-catastrophe screening, and laboratory exclusions.
- **Series E1-I** ([`../paper12_covariance_gw_tov_mcmc/README.md`](../paper12_covariance_gw_tov_mcmc/README.md)) — Uniform ESPRESSO Fisher dominance over DESI DR1 across all $|\rho| \le 0.9$, DESI DR2 block BAO covariance, and pure-Lean 4-chain MCMC bounds on $x_B$.
