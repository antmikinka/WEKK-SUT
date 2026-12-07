# Paper Q12 — Cryogenic Quantum-Optical Interconnect & Chip-Scale Reflectionless $\mathrm{Si}_3\mathrm{N}_4$ Gyroscope / FMCW LiDAR

**Track:** Track 12 (`Q12`, `SYS-12`, integrating `Q1`, `Q4`, `Q8`, `Q10`)  
**Technical Note:** [`../../notes/NOTE_12_cryo_optical_interconnect_gyro_system.md`](../../notes/NOTE_12_cryo_optical_interconnect_gyro_system.md)  
**Verification & Simulation Code:** [`../../track12_cryo_optics_system/run_track12_all.py`](../../track12_cryo_optics_system/run_track12_all.py)  
**Deliverables:** `main.tex`, `main.pdf`, `references.bib`, `main.bbl`, `figures/*.png`, `arxiv_q12.tar.gz`

## Build

```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
