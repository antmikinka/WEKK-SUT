# Paper Q11: Elastomer Cavitation Diagnostics, Sobolev–Piola FEA Pathology Detection, Miura-Ori Origami SVD Margins, <$80 Vacuum-Chamber Twin, and Singularity-Safe Scientific-Computing Kernels

- **Manuscript:** [`main.tex`](main.tex) | [`main.pdf`](main.pdf)
- **Self-contained arXiv bundle:** [`arxiv_q11.tar.gz`](arxiv_q11.tar.gz)
- **Companion Track 11 Scripts & Library:** [`../../track11_elastomer_solver_tech/run_track11_all.py`](../../track11_elastomer_solver_tech/run_track11_all.py), [`../../track11_elastomer_solver_tech/wekk_bridge_kernels.py`](../../track11_elastomer_solver_tech/wekk_bridge_kernels.py), [`../../track11_elastomer_solver_tech/results_track11.json`](../../track11_elastomer_solver_tech/results_track11.json)
- **Research Note:** [`../../notes/NOTE_11_piola_cavitation_origami_unitary_solvers_tech.md`](../../notes/NOTE_11_piola_cavitation_origami_unitary_solvers_tech.md)

## Build Instructions

```powershell
cd quantum_classical_bridge/papers/paper_q11_piola_cavitation_origami_unitary_solvers
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
