# Paper Q21: No-Go Theorems, Chip-Scale 3D Volumetric Holography, and 50-km Metropolitan Fiber Quantum Teleportation (`SYS-21`)

- **Manuscript:** [`main.tex`](main.tex) | [`main.pdf`](main.pdf)
- **Bibliography:** [`references.bib`](references.bib) | [`main.bbl`](main.bbl)
- **arXiv Source Bundle:** [`arxiv_q21.tar.gz`](arxiv_q21.tar.gz)
- **Simulation & Data Source:** [`../../track21_hologram_teleportation_systems/sim_holo_teleport_systems.py`](../../track21_hologram_teleportation_systems/sim_holo_teleport_systems.py), [`../../track21_hologram_teleportation_systems/results.json`](../../track21_hologram_teleportation_systems/results.json), [`../../track21_hologram_teleportation_systems/sys21_bom.csv`](../../track21_hologram_teleportation_systems/sys21_bom.csv)
- **Supporting Note:** [`../../notes/NOTE_21_volumetric_holography_quantum_teleportation.md`](../../notes/NOTE_21_volumetric_holography_quantum_teleportation.md)

## Local Compilation

```powershell
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
