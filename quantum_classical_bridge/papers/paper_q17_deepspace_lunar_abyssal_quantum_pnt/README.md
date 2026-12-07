# Paper Q17: Deep-Space (Lunar/Mars) & Abyssal-Ocean Quantum PNT and Passive Gravity Cartography (`SYS-17`)

**Track:** Track 17 (`quantum_classical_bridge/track17_deepspace_ocean_pnt/`)  
**Synthesis Chain:** Q3 (QFI Clocks) + Q6 (Vainshtein Screening Split) + Q7 & Q11 (Elastomer Cavitation $P_{\mathrm{crit}} = \frac{5}{2}\mu$ & `MUSCLKTHyperbolicSolver`) + Q8 & Q12 ($-109.57\,\mathrm{dB}$ $\mathrm{Si}_3\mathrm{N}_4$ Sagnac Gyro) + Q9 & Q13 (Dead-Time Chronometric Geodesy, 3-Cloud $667\times$ GGN Nulling, Anti-Stiction MEMS, Tikhonov Tomography)

## Included Files
- `main.tex` — Complete LaTeX manuscript with native vector TikZ dual-pod schematic (`positioning` + `\resizebox{0.98\textwidth}{!}`), itemized dual-pod BOM table matching `sys17_bom.csv` (`SYS-17L` Lunar + `SYS-17A` Abyssal AUV), and Societal Impact & Space/Maritime Treaty Governance section.
- `references.bib` & `main.bbl` — Self-contained bibliography and compiled `.bbl` for arXiv submission.
- `main.pdf` — Compiled PDF verified with zero LaTeX errors, zero undefined references/citations, zero rerun warnings, and zero bad overfull boxes (`> 10 pt`).
- `figures/` — Four 300-DPI PNG figures (`fig1_sys17_architecture_schematic.png`, `fig2_t171_ltc_clock_gyro_cavitation.png`, `fig3_t172_lunar_south_pole_ekf_mascon.png`, `fig4_t172_abyssal_trench_auv_survey.png`).
- `arxiv_q17.tar.gz` — Self-contained arXiv source bundle tested in an isolated 3-pass `pdflatex` build.

## Reproducing the Build
```powershell
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
