# Series M2-I — Exact Integrability, Differential-Galois Sensitivity, and Inverse-Kovacic Design of Five-Dimensional Scalar--Tensor Braneworlds

- **Target venues:** *Classical and Quantum Gravity (CQG)*, *Journal of Mathematical Physics (JMP)*; `arXiv:gr-qc` (cross-list `math-ph`, `hep-th`, `cs.LO`).
- **Scope & Lineage:** Unified publication manuscript establishing flat-base quadrature and the Kaluza--Klein zero-mode dichotomy, the Differential-Galois Sensitivity Theorem ($1/\chi \mapsto 1$ flow), the universal Noether current $\mathcal{J}_5$, Universal Kovacic Factorization, Master $\mathrm{dS}_4/\mathrm{Mink}_4/\mathrm{AdS}_4$ Gudermannian integration, 3 Inverse-Kovacic Designer Families, and the certified `LeanKovacic` engine. Cleanly separated from the 5D $C^0$ boundary regularity track in Series M1-I (*Continuous ($C^0$) Boundary Inextendability and Compensated Compactness in Five-Dimensional Scalar--Tensor Warped Spacetimes*, `https://github.com/antmikinka/wekk-suk`).
- **Files:**
  - `main.tex` — Complete `pdflatex`/arXiv-compatible LaTeX manuscript (7 sections, 3 vector figures, zero Python).
  - `references.bib` — DOI-audited BibTeX bibliography.
  - `figures/fig2_kovacic_resolution_and_master_phase.pdf` & `figures/fig3_inverse_kovacic_designer_braneworlds.pdf` — High-precision vector plots (with Figure 1 rendered in native TikZ).
  - `main.bbl` & `arxiv_m2_1.tar.gz` — Self-contained arXiv submission tarball.
  - `main.pdf` — Compiled PDF verified with zero errors, zero undefined references, zero warnings, and zero overfull hboxes.
- **Machine-Checked Lean 4 Backing (`34` Series M2-I declarations verified in `WekkSut.AxiomAudit` within the `408`-declaration / `29`-module suite at `https://github.com/antmikinka/wekk-suk`):**
  - `WekkSut.WarpDynamics` (1), `WekkSut.DeepRelativityAndKK` (3), `WekkSut.OpenAndBeyondPaths` (1), `WekkSut.KovacicAndInextendability` (4), `WekkSut.InverseKovacicAndCurvedBraneworlds` (16), `WekkSut.LeanKovacicVerifier` (8), `WekkSut.Pillar5PackagesBridge` (1).
  - Audited via `WekkSut.AxiomAudit` (`0 sorry`, standard foundational axioms only).
- **Companion Sequels:**
  - **Series M2-II:** *Universal Coupling-Blind Graviton Localization, Exact Tensor–Scalar Supersymmetric Spectra, and Higuchi Mass Gaps in Curved Five-Dimensional Scalar--Tensor Braneworlds* (`https://github.com/antmikinka/wekk-suk`)
  - **Series M2-III:** *Two-Brane Goldberger–Wise Radion Stabilization and Holographic $\mathrm{AdS}_5/\mathrm{CFT}_4$ Entanglement* (`https://github.com/antmikinka/wekk-suk`)

## Local Build & arXiv Packaging

Run inside this manuscript directory:

```bash
tectonic --keep-intermediates --keep-logs main.tex
```
