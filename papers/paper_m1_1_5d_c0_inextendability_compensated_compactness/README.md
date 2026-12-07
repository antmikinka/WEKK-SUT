# Series M1-I — Continuous ($C^0$) Boundary Inextendability and Compensated Compactness in Five-Dimensional Scalar--Tensor Warped Spacetimes

- **Target venues:** *Classical and Quantum Gravity (CQG)*, *Communications in Mathematical Physics (CMP)*, *Annales Henri Poincaré*; `arXiv:gr-qc` (cross-list `math-ph`, `math.DG`).
- **Scope & Lineage:** Publication manuscript on $C^0$ boundary regularity in five-dimensional scalar--tensor warped spacetimes (covering adapted-chart rigidity, non-oscillatory null-divergent closure, 4D Piola `div-curl` compensated compactness, Lebesgue measure compression, and the generalized rotating-null continuum), cleanly separated from the exact integrability and inverse differential-Galois background work in Series M2-I (*Exact Integrability, Differential-Galois Sensitivity, and Inverse-Kovacic Design of Five-Dimensional Scalar--Tensor Braneworlds*, `https://github.com/antmikinka/wekk-suk`).
- **Files:**
  - `main.tex` — Complete `pdflatex`/arXiv-compatible LaTeX manuscript (7 sections, 3 native TikZ vector figures, zero Python).
  - `references.bib` — DOI/arXiv-audited BibTeX bibliography (`Murat1978` typed properly as `@article`, plus 2018–2026 Lorentzian $C^0$/$C^{0,1}_{\mathrm{loc}}$ literature).
  - `main.bbl` & `arxiv_m1_1.tar.gz` — Self-contained arXiv submission tarball.
  - `main.pdf` — Compiled PDF verified with zero errors, zero undefined references, zero warnings, and zero overfull hboxes.
- **Machine-Checked Lean 4 Backing (`27` core declarations + Module 29 remainder stability, within `408` total audited declarations across `29` modules at `https://github.com/antmikinka/wekk-suk`):**
  - `WekkSut.KovacicAndInextendability` (3 declarations)
  - `WekkSut.DeepRelativityAndKK` (6 declarations)
  - `WekkSut.CompensatedCompactnessC0` (18 declarations)
  - `WekkSut.PeanoAdS4CausalObstructions` (`subleading_curved_ode_remainder_det_and_volume_stability`)
  - Audited via `WekkSut.AxiomAudit` (`0 sorry`, standard foundational axioms only).
- **Companion Sequel (Series M1-II):** *Pushing the 5D $C^0$ Frontier Fence: $W^{1,p}$/Orlicz Weak Continuity, Non-Compact Escape, and Box-Dimension-4 Obstructions in Warped Product Extensions* (`https://github.com/antmikinka/wekk-suk`) pushes the three delineated frontier axes ($W^{1,q}$/Orlicz $L\log L$, non-compact escape thresholds, and box-dim-4 Peano/cavitation obstructions).

## Local Build & arXiv Packaging

Run inside this manuscript directory:

```bash
tectonic --keep-intermediates --keep-logs main.tex
```
