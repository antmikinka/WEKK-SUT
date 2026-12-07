# Paper Q1: Kovacic-to-SUSY-QM Isomorphism, Exact SWKB / Langer-WKB Correspondence, and Classical Graded-Index Waveguide Analogs

- **Manuscript:** [`main.tex`](main.tex) | [`main.pdf`](main.pdf)
- **Self-contained arXiv bundle:** [`arxiv_q1.tar.gz`](arxiv_q1.tar.gz)
- **Companion Track 1 Script & Data:** [`../../track1_spectral/run_track1_spectral.py`](../../track1_spectral/run_track1_spectral.py), [`../../track1_spectral/results_track1.json`](../../track1_spectral/results_track1.json)
- **Research Note:** [`../../notes/NOTE_01_spectral_kovacic_susy_wkb.md`](../../notes/NOTE_01_spectral_kovacic_susy_wkb.md)

## Build Instructions

```powershell
cd quantum_classical_bridge/papers/paper_q1_kovacic_susy_wkb_waveguide
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
