# Paper Q8 — Foundry $\mathrm{Si}_3\mathrm{N}_4$ Kovacic--SUSY Photonic Couplers, $10\,\mathrm{GHz}$ YIG Chern Isolators, and $<\$30$ 3D-Printed Acoustic Webster Horns

**Track:** Track 8 (`Q8`, chained from `Q1` & `Q4`) — Silicon Photonics, Topological Microwave RF & Acoustic Hardware  
**Technical Note:** [`../../notes/NOTE_08_kovacic_photonic_rf_acoustic_tech.md`](../../notes/NOTE_08_kovacic_photonic_rf_acoustic_tech.md)  
**Verification & CAD Code:** [`../../track8_photonics_rf_tech/run_track8_all.py`](../../track8_photonics_rf_tech/run_track8_all.py)  
**Deliverables:** `main.tex`, `main.pdf`, `references.bib`, `main.bbl`, `figures/*.png`, `arxiv_q8.tar.gz`

## Build

```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
