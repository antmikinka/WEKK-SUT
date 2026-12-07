# Paper Q19: Wall-Plug-Audited Cryo-Photonic Hybrid AI Accelerator & Autonomous Materials-Discovery Foundry (`SYS-19`)

## Build & Reproducibility

1. Regenerate deterministic Stage 1 simulation outputs, `14/14` SymPy zero-residual proofs, `sys19_bom.csv`, and all four 300-DPI figures:
   ```powershell
   python quantum_classical_bridge\track19_cryo_ai_foundry\run_track19_all.py
   ```
2. Compile Paper Q19 cleanly (3 passes + BibTeX):
   ```powershell
   cd quantum_classical_bridge\papers\paper_q19_cryo_photonic_ai_materials_foundry
   pdflatex -interaction=nonstopmode -halt-on-error main.tex
   bibtex main
   pdflatex -interaction=nonstopmode -halt-on-error main.tex
   pdflatex -interaction=nonstopmode -halt-on-error main.tex
   ```
3. Self-contained arXiv archive: `arxiv_q19.tar.gz` contains `main.tex`, `main.bbl`, `references.bib`, `README.md`, and `figures/*.png`.
