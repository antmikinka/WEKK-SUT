# Series P1-II (Paper 5): First-Order Scalar Phase Transitions Inside the $p_* = 48/23$ Cusp Wedge: Relativistic Neutron-Star Domain Walls, Stochastic Gravitational Waves, and Early-Universe Thermal QED Destabilization

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, and standalone `arxiv_p1_2.tar.gz`) with native vector TikZ figures (zero Python scripts).

## Build Instructions

```bash
cd papers/paper5_cusp_wedge_ns_gw_plasma
tectonic main.tex
```

## Lean 4 Verification Anchors

All 16 theorems—covering conformal-factor Maxwell thermodynamics, the Whitney $A_3$ cusp (`6/23^2`), rational spinodal uniformization `p(t) = 48/(23+t^2)`, relativistic TOV trace inversion (`w = 1/3`), Bogomol'nyi domain walls, exact $O(3)/O(4)$ bounces, early-universe SM/QED thermal destabilization `R_crit(K)`, the 3D `(p, R, K)` critical endpoint, and certified LISA/PTA/QED benchmarks—are machine-checked inside our **`420`-declaration, `30`-module** Lean 4 suite (`v4.14.0` + Mathlib):
- [`../../lean/WekkSut/CuspWedgePhaseTransitions.lean`](../../lean/WekkSut/CuspWedgePhaseTransitions.lean) (`16` theorems)
- [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (`420` total audited declarations, `0 sorry`, `0` custom axioms)

## Companion Series

- **Series P1-I** ([`../paper2_4d_phenomenology_cusp/README.md`](../paper2_4d_phenomenology_cusp/README.md)) — Cusp-catastrophe screening theorem and precision clock/WEP/torsion confrontation.
- **Series E1-I** ([`../paper12_covariance_gw_tov_mcmc/README.md`](../paper12_covariance_gw_tov_mcmc/README.md)) — NANOGrav 15-yr, LISA Red Book, Einstein Telescope `ET-Δ`, and relativistic RK4 TOV + GW170817 confrontation of cusp-wedge transitions and thin-shell tidal bounds.
