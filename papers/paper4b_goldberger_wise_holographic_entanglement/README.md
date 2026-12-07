# Series M2-III (Paper 4B) — Two-Brane Goldberger–Wise Stabilization, Laplace Page-Time Extremality, and Holographic $\mathrm{AdS}_5/\mathrm{CFT}_4$ Entanglement

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`) and arXiv source tarball (`arxiv_m2_3.tar.gz`) with native vector TikZ figures (zero Python dependencies).

## Scope

Companion sequel in **Series M2** beyond **M2-I** ([`../paper_m2_1_5d_kovacic_inverse_braneworlds/README.md`](../paper_m2_1_5d_kovacic_inverse_braneworlds/README.md)) and **M2-II** ([`../paper4_universal_kk_graviton_spectra/README.md`](../paper4_universal_kk_graviton_spectra/README.md)): unifies two-brane Randall–Sundrum / Goldberger–Wise stabilization (probe `AdS₄` vs.\ `Mink₄`, backreacted DFGK superpotential flow, curved `AdS₄`/`dS₄` Israel junction detuning, and Laplace overshoot `x_* ∈ (7/6, 6/5)`) with four upgraded holographic results:

1. **Non-Monotonic Laplace Page-Time Peak vs. Running-$\omega$ Janus:** Proves `t_Page^{KR}(x_b)` attains a unique global maximum (`> 16.67%` above RS2 at `S₀ = 0`) at Laplace's constant `x_* ∈ (7/6, 6/5)` (`5/6 < T_*/T_crit < 6/7`), strictly preserved in position and damped in relative amplitude by DGP terms yet absent in monotonic running-$\omega$ Janus throats.
2. **$\mathrm{AdS}_5$ Black-String Minimal-Surface ODE & Critical Page Angle:** Derives the canonical momentum and DGP Neumann tilt bound `β < 1`, integrates `∫ csc³θ dθ` in closed form via Mathlib FTC showing exact equivalence with `L₅ f(x_b)`, and proves existence and uniqueness of the critical Page angle `θ_c ∈ (0, π/2)` and its upward DGP shift `θ_c^{DGP} > θ_c`.
3. **Geng–Karch Massive-Graviton Island & Radion Consistency:** Proves `Δ_g > 3 ↔ m_g ≠ 0` with an exact integer conformal dimension ladder `Δ_ℓ = 3(ℓ + 1)` along Janus KK towers, proves `m_rad² < (k μ_*)²` hierarchy safety under conformal shift-symmetry breaking, and contrasts non-gravitating bath divergence (`∫ cosh² x dx → ∞`) against compact two-brane finiteness.
4. **Coordinate-Invariant Backreacted Liu–Mezei $c$-Function:** Evaluates the exact first-order DFGK entanglement shift `δS_EE^{DFGK}(R) = -(3π/8) a_UV κ₅² v₀² (k R)³` in both proper-distance and Fefferman–Graham gauges and proves strict `c₄'(R) < 0` across `Δ ∈ (2, 3)`.

## Build Instructions

```bash
cd papers/paper4b_goldberger_wise_holographic_entanglement
tectonic main.tex
```

## Lean 4 Verification Anchors

Backed by **29 kernel-verified theorems** across two modules inside the **`420`-declaration** audited suite (`0 sorry`, `0` custom axioms, public repository `https://github.com/antmikinka/wekk-suk`):
- [`../../lean/WekkSut/GoldbergerWiseHolographicEntanglement.lean`](../../lean/WekkSut/GoldbergerWiseHolographicEntanglement.lean) (`17` stabilization, DFGK, NEC $a$-theorem, RT sphere & black-brane theorems)
- [`../../lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean`](../../lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean) (`12` Laplace Page-peak, black-string $\theta_c$, Geng–Karch & Liu–Mezei $c$-function theorems)
- [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (`420` total audited declarations across `30` modules)
