# Series P1-I (Paper 2) — Cusp-Catastrophe Screening, Equivalence-Principle Confrontation, and Viable Completions of Non-Minimal Dilaton–Maxwell Scalar–Tensor Gravity

- **Target venues:** *Physical Review D*, *JCAP* (`arXiv:gr-qc` / `hep-ph`).
- **Files:**
  - `main.tex` — Complete, self-contained LaTeX manuscript (7 sections, 5 tables, 2 multi-panel vector figures, full proofs and experimental confrontation).
  - `main.pdf`, `main.bbl`, `references.bib`, `arxiv_p1_1.tar.gz` — Clean compiled PDF and standalone arXiv source archive (including `figures/fig1_convex_cusp_catastrophe.pdf` and `figures/fig2_experimental_bounds_and_rescues.pdf`).
- **Sync Notes:** Corrected the $p_* = 48/23$ factorization typo ($27/23^2 \to 6/23^2$), synced Section 5.3's $\Lambda_3^{\mathrm{DE}}$ cubic-Galileon discussion explicitly to the FLRW/LLR/ESPRESSO falsification bound ($\Lambda_3 < 3\times 10^{-4}\Lambda_3^{\mathrm{DE}}$) in companion **Series P1-III**, and noted the one-sided MICROSCOPE tightening ($S > 9.30\times 10^{11}$) from **Series E1-I**.
- **Machine-checked backing:** All theorems in Table 5 are formally verified in Lean 4 (`v4.14.0` + Mathlib) under `../../lean/WekkSut/` (`SMBackground.lean`, `DilatonAndChameleon.lean`, `OptionBPhenomenology.lean`, `OpenAndBeyondPaths.lean`, `DeepRelativityAndKK.lean`) inside the `420`-declaration audited suite (`0 sorry`, `0` custom axioms).

## Local Build

```bash
cd papers/paper2_4d_phenomenology_cusp
tectonic main.tex
```

## Companion Series

- **Series P1-II** ([`../paper5_cusp_wedge_ns_gw_plasma/README.md`](../paper5_cusp_wedge_ns_gw_plasma/README.md)) — Cusp-wedge thermodynamics, relativistic neutron-star domain walls, $O(3)/O(4)$ bounces, LISA/PTA gravitational waves, and thermal QED plasma destabilization (`CuspWedgePhaseTransitions.lean`, `16` theorems).
- **Series P1-III** ([`../paper6_luminal_galileon_dilaton_cosmology/README.md`](../paper6_luminal_galileon_dilaton_cosmology/README.md)) — Full FLRW dynamics, Bellini–Sawicki subluminality ($c_s^2 < 2/3$), ISW interference, LLR/ESPRESSO $\Lambda_3^{\mathrm{DE}}$ falsification, and low-$\Lambda_3$ survival window (`GalileonDilatonCosmology.lean`, `16` theorems).
- **Series E1-I** ([`../paper12_covariance_gw_tov_mcmc/README.md`](../paper12_covariance_gw_tov_mcmc/README.md)) — Full covariance confrontation, raw public data ingestion, and 4-chain pure-Lean MCMC (`RealDataConfrontation.lean`, `CovarianceGWTovMCMC.lean`, `RawPublicDataIngestion.lean`).
- **Series H1-I precursors** (`../paper9_6d_monopole_11d_witten_kk/README.md` (`../paper9_6d_monopole_11d_witten_kk/README.md`)) & **Series S1-I** ([`../paper7_leankovacic_leanscalartensor_th229/README.md`](../paper7_leankovacic_leanscalartensor_th229/README.md)) — 6D/11D UV completions and standalone Lean 4 verification libraries.
