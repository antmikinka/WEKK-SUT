# Series H1-I — Six-Dimensional Monopole Flux Stabilization, Green–Schwarz Chiral Anomaly Cancellation, and Eleven-Dimensional Witten $M^{m,n}$ Geometry

**Series Track:** Series **H1-I** *(Higher-Dimensional UV Completions & Anomaly Cancellation)*  
**Target Venues:** *JHEP* / *Nuclear Physics B* (`hep-th`, `gr-qc`)  
**Deliverables:** [`main.pdf`](main.pdf), [`arxiv_h1_1.tar.gz`](arxiv_h1_1.tar.gz), [`main.tex`](main.tex), [`references.bib`](references.bib)

---

## Scope & Merged Provenance

This flagship monograph consolidates all results from the frozen archival precursors `../paper9_6d_monopole_11d_witten_kk/` (`../paper9_6d_monopole_11d_witten_kk/`) and `../paper10_6d_green_schwarz_chiral_sm/` (`../paper10_6d_green_schwarz_chiral_sm/`) into a single self-contained manuscript covering:

1. **6D $S^2$ Monopole Flux Compactifications:** General-$D$ Einstein-frame radion kinetic law ($C_{\mathrm{kin}} = -d(n+d-2)\beta^2/(n-2)$), exact $\mathrm{AdS}_4$ ($\Delta=6$, $L_{\AdS}=3R_+$), Minkowski, and $\mathrm{dS}_4$ (Coleman--De Luccia $\epsilon=3/25$ & principal-series $\epsilon=8/25$, spin-2 Higuchi safety) phase boundaries, monopole Dirac spectra bypassing Lichnerowicz, single-chirality no-go + Ramanujan chiral witness, and scale-free gauge lock $\sin^2\theta_{\mathrm{6D}} = 1/4$ at Minkowski $n_m=2$.
2. **6D $\mathcal{N}=(1,0)$ Green--Schwarz ($B_2\wedge F^2$) Completions:** $H - V + 29T = 273$, $SO(1,1)$ dilaton positivity cones, general $SU(N)$ quartic traces, heterotic $K3$ ($E_7\times E_7$, $E_7\times E_8$), Salam--Sezgin RSSS $E_6\times E_7\times U(1)_R$ 10-monomial factorization ($e^{2\phi}>9$), single-chirality $T<9$ bypass vs.\ $T>9$/rank-$>2$ obstructions, and St\"uckelberg massless hypercharge ($c_{YX}=0$).
3. **Bulk 6D Standard Model & Magnetized $T^2/\mathbb{Z}_2$ Orbifolds:** $\tr R^4 = 0 \iff n_\nu = 1$, exact single-$B_2$ 10-monomial factorization, global $\pi_6(SU(2)) = \mathbb{Z}_{12} \implies n_g = 3$, 4D hypercharge uniqueness, 6D $SU(5)/SO(10)$ GUTs ($\sin^2\theta_W = 3/8$), magnetized $T^2$ Landau levels, $T^2/\mathbb{Z}_2$ 3-generation fluxes ($M \in \{4,5,6,7,8\}$), Yukawa triads, and the flat-$T^2$ $\mathrm{AdS}_4$ obstruction ($m_{\mathrm{rad}}^2 L_{\AdS}^2 = 9$).
4. **11D Witten $M^{m,n} \to \mathbb{CP}^2 \times S^2$ Geometry:** Gysin Spin criterion ($m$ odd, $n$ even), O'Neill curvature, IVT Einstein metric existence and uniqueness $t \in (4,12)$, Sasakian-Einstein volume $\mathrm{Vol}(M^{3,2})/\mathrm{Vol}(S^7) = 27/128$, universal gauge-coupling trap $\frac{2}{3} < g_3^2/g_2^2 < 1$, and Lichnerowicz plus odd-dimension chirality obstruction.

---

## Verified Lean 4 Backing (`36` Audited Declarations)

All $36$ core theorems are verified with `0 sorry` and standard Lean axioms only inside [`../../lean/AxiomAudit.lean`](../../lean/AxiomAudit.lean) (`420` total audited declarations across `30` `WekkSut` modules + `3` standalone packages):

- [`../../lean/WekkSut/HigherDimFluxAndWittenKK.lean`](../../lean/WekkSut/HigherDimFluxAndWittenKK.lean) (`18` theorems)
- [`../../lean/WekkSut/GreenSchwarzChiral6D.lean`](../../lean/WekkSut/GreenSchwarzChiral6D.lean) (`18` theorems)

---

## Build

```bash
tectonic main.tex
```
