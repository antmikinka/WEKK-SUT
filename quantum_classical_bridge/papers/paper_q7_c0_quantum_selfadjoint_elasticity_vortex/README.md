# Paper Q7: Classical 5D $C^0$ Boundary Inextendability vs. Quantum Horowitz–Marolf Self-Adjointness, Nonlinear-Elasticity Ball Cavitation, and Euler Vortex-Sheet Scaling

- **Manuscript:** [`main.tex`](main.tex) | [`main.pdf`](main.pdf)
- **Self-contained arXiv bundle:** [`arxiv_q7.tar.gz`](arxiv_q7.tar.gz)
- **Companion Track 7 Scripts & Data:** [`../../track7_c0_quantum_singularity/run_track7_all.py`](../../track7_c0_quantum_singularity/run_track7_all.py), [`../../track7_c0_quantum_singularity/results_track7.json`](../../track7_c0_quantum_singularity/results_track7.json)
- **Research Note:** [`../../notes/NOTE_07_c0_quantum_selfadjoint_elasticity_vortex.md`](../../notes/NOTE_07_c0_quantum_selfadjoint_elasticity_vortex.md)

## Build Instructions

```powershell
cd quantum_classical_bridge/papers/paper_q7_c0_quantum_selfadjoint_elasticity_vortex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
