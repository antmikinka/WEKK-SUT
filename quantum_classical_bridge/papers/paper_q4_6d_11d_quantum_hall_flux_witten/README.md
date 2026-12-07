# Paper Q4 — Quantum Hall Flux Isomorphisms, $\mathrm{dS}_4$ Instanton-to-Hawking--Moss Crossovers, and Eleven-Dimensional Witten $M^{m,n}$ Confrontation

**Track:** Track 4 (`Q4`) — Higher-Dimensional Gauge/Flux & Topological Quantum Matter  
**Technical Note:** [`../../notes/NOTE_04_6d_11d_quantum_hall_instanton_witten.md`](../../notes/NOTE_04_6d_11d_quantum_hall_instanton_witten.md)  
**Verification Code:** [`../../track4_higher_dim/run_track4_all.py`](../../track4_higher_dim/run_track4_all.py)  
**Deliverables:** `main.tex`, `main.pdf`, `references.bib`, `main.bbl`, `figures/*.png`, `arxiv_q4.tar.gz`

## Build

```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
