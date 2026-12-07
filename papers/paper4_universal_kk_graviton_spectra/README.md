# Series M2-II (Paper 4A): Universal Coupling-Blind Graviton Localization, Exact Tensor–Scalar Supersymmetric Spectra, and Higuchi Mass Gaps in Curved 5D Scalar–Tensor Braneworlds

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, and standalone `arxiv_m2_2.tar.gz`) with native vector TikZ figures (zero Python scripts).

## Build Instructions

```bash
cd papers/paper4_universal_kk_graviton_spectra
tectonic main.tex
```

## Lean 4 Verification Anchors

All 16 theorems—covering the universal `ω(χ)`-blind conformal collapse (`Z'' = 3 Λ₄ Z`), exact `N = 1` tensor–scalar SUSY factorization (`H_grav = Q†Q`, `H_rad = QQ†`), `AdS₄` finite zero-mode norm + Legendre `P_ℓ` / gapped radion `P_ℓ'` towers, `dS₄` Garriga–Sasaki `(9/4)H² > 2H²` Higuchi mass gap & conical Legendre reduction, Karch–Randall `+15/(4x²)` volcano transition, and non-critical `V(χ)` `SL₂(ℂ)` integrability breaking via `LeanKovacic`—are formally proved inside our **`420`-declaration, `30`-module** Lean 4 suite (`v4.14.0` + Mathlib):
- [`../../lean/WekkSut/CurvedBraneworldPerturbations.lean`](../../lean/WekkSut/CurvedBraneworldPerturbations.lean) (`16` theorems)
- [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (`420` total audited declarations, `0 sorry`, `0` custom axioms)

## Companion Series

- **Series M2-I** ([`../paper_m2_1_5d_kovacic_inverse_braneworlds/README.md`](../paper_m2_1_5d_kovacic_inverse_braneworlds/README.md)) — Exact integrability, differential-Galois sensitivity, and inverse-Kovacic design of 5D scalar–tensor braneworlds.
- **Series M2-III** ([`../paper4b_goldberger_wise_holographic_entanglement/README.md`](../paper4b_goldberger_wise_holographic_entanglement/README.md)) — Two-brane Goldberger–Wise stabilization, Laplace Page-time extremality, conformal dimension ladder `Δ_ℓ = 3(ℓ+1)`, and holographic $\mathrm{AdS}_5/\mathrm{CFT}_4$ entanglement (`GoldbergerWiseHolographicEntanglement.lean` + `HolographicIslandsAndLaplacePageCurve.lean`).
