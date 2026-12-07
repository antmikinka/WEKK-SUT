# Paper Q5: Laplace Page-Time Extremality, Multi-Qubit Circuit Realizations, Backreacted Liu–Mezei Flow, and Classical Catenoid Collapse

- **Manuscript:** [`main.tex`](main.tex) | [`main.pdf`](main.pdf)
- **Self-contained arXiv bundle:** [`arxiv_q5.tar.gz`](arxiv_q5.tar.gz)
- **Companion Track 5 Scripts & Data:** [`../../track5_holography/run_track5_all.py`](../../track5_holography/run_track5_all.py), [`../../track5_holography/results_track5.json`](../../track5_holography/results_track5.json)
- **Research Note:** [`../../notes/NOTE_05_laplace_page_curve_circuits_catenoid.md`](../../notes/NOTE_05_laplace_page_curve_circuits_catenoid.md)

## Build Instructions

```powershell
cd quantum_classical_bridge/papers/paper_q5_laplace_page_curve_circuits_catenoid
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
