# Paper Q2: Whitney A3 Cusp Quantum Tunneling, Instantons & Quantum-Classical Crossover

Self-contained LaTeX source, figures, and arXiv bundle for Track 2 (`quantum_classical_bridge/track2_catastrophe/`).

## Files
- `main.tex`, `references.bib`, `main.bbl`, `main.pdf`
- `figures/` (`fig1_spinodal_barrier_and_crossover.png`, `fig2_quantum_tunneling_and_bounces.png`, `fig3_one_loop_cusp_shift.png`, `fig4_unified_3regime_and_analog_bridge.png`)
- `arxiv_q2.tar.gz`

## Build
```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
