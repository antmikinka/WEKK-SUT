# Paper Q15: Autonomous Quantum Cryo-Lab-on-a-Chip: Closed-Loop MQT Thermometry, AQFP Multiplexing, and Fisher-Zero Autotuning (`SYS-15`)

## Contents
- `main.tex`: Self-contained LaTeX manuscript (`article`, 11pt, 0.85in margins) with native vector TikZ cryostat-stack architecture diagram, itemized BOM table, and Societal Impact & World-Shaping Analysis
- `references.bib`, `main.bbl`: Complete bibliography
- `main.pdf`: Compiled publication PDF
- `figures/`: Four 300-DPI PNG figures generated deterministically from `quantum_classical_bridge/track15_autonomous_cryo_lab_system/run_track15_all.py`
- `arxiv_q15.tar.gz`: Self-contained arXiv source bundle

## Build Instructions
```powershell
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

## Reproducibility
All 14 zero-residual SymPy proofs, dual-range MQT thermometry, closed-loop Bayesian/Kalman benchmarks, DR thermal budget, itemized BOM (`sys15_bom.csv`), and figures are generated deterministically by:
```powershell
python quantum_classical_bridge\track15_autonomous_cryo_lab_system\run_track15_all.py
```
with full numerical ledger in `quantum_classical_bridge/track15_autonomous_cryo_lab_system/results_track15.json`.
