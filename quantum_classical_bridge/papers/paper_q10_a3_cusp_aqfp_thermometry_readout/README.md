# Paper Q10: Cryogenic $A_3$-Cusp AQFP Switching, Primary MQT Millikelvin Thermometry, Buckling-Arch Mechanical Memory, and Qubit-Bath Fisher-Zero Avoidance

## Contents
- `main.tex`: Self-contained LaTeX manuscript (`article`, 11pt, 0.85in margins)
- `references.bib`, `main.bbl`: Complete bibliography
- `main.pdf`: Compiled publication PDF
- `figures/`: Four 300-DPI PNG figures generated deterministically from `quantum_classical_bridge/track10_cryo_cusp_tech/run_track10_all.py`
- `arxiv_q10.tar.gz`: Self-contained arXiv source bundle

## Build Instructions
```powershell
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

## Reproducibility
All numbers, CSV schedules, and figures are produced deterministically by:
```powershell
python quantum_classical_bridge\track10_cryo_cusp_tech\run_track10_all.py
```
with 28 zero-residual SymPy symbolic proofs and full ledger output in `quantum_classical_bridge/track10_cryo_cusp_tech/results_track10.json`.
