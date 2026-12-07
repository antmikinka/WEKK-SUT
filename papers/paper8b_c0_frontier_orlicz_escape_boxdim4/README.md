# Series M1-II (Paper 8B) — Pushing the 5D $C^0$ Frontier Fence: $W^{1,q}$/Orlicz Weak Continuity, Non-Compact Base Escape, and Box-Dimension-4 Obstructions

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`) and arXiv source tarball (`arxiv_m1_2.tar.gz`) with native vector TikZ figures (zero Python dependencies).

## Scope

Sequel to **Series M1-I** ([`../paper_m1_1_5d_c0_inextendability_compensated_compactness/README.md`](../paper_m1_1_5d_c0_inextendability_compensated_compactness/README.md); archival predecessor in `../paper8_compensated_compactness_5d_c0/README.md` (`../paper8_compensated_compactness_5d_c0/README.md`)), pushing all three frontier-fence boundaries using strictly distance-free, non-tautological proofs verified at the real-analytic $\kappa = 4$ ($k = 0$) limit:
- **$W^{1,q}$ / Orlicz Weak Continuity & Multi-Scale Cofactors:** 4D Sobolev–Piola pairing threshold $q \ge 16/5$, exact $L\log L$–$\exp L$ Orlicz Young duality and critical $o(t^{-1})$ modulus closure ($\omega(t) = (\ln(e + 1/t))^\beta$), generalized anisotropic row scaling $\operatorname{adj}(\widehat{W})_{a,\mu} = t^{\Sigma-\beta_\mu}\operatorname{adj}(R)_{a,\mu}$ with $\Sigma > -4/3$ pigeonhole closure vs.\ sharp wall $\beta = (1, -1/3, -1/3, -1/3)$, Ball's 4D cavitation sharpness at $q < 4$ vs.\ $q = 4$, and Müller $L\log L$ uniform equi-integrability.
- **Non-Compact Base Escape & Poincaré $\mathrm{AdS}_4$ Extensions:** Unconditional FTC trajectory trapping for sub-critical velocity $\beta < k+1$, unconditional closure of all polynomial $|\det g(x)| \le C_0(1+|x|)^{2m}$ escapes under logarithmic divergence, exponential threshold $\lambda c < 2\eta$ vs.\ runaway wall & Riemannian-coercive vs.\ Lorentzian-null dichotomy, Minkowski/Kerr–Schild/Schwarzschild/Poincaré $\mathrm{AdS}_4$ bases, restored $t^{-2k}$ conformal factor giving exact $\mathrm{AdS}_4$ cross-term blow-up $\tilde g_{a5} = +\frac{C'^2 L^2 k}{W_0} t^{-(1+k)} \partial_a\tilde\tau$ for **all** $k > 0$ under $\tilde g_{55}=1$ null cancellation, constant-$\tilde\tau$ ($\operatorname{rank} \le 2$) and time-dependent shift / logarithmic transverse ($\operatorname{rank} \le 1$) closures, conformal-absorption commutator ($w^{-1}$) horizon cancellation vs.\ $\tilde u^w \sim \sigma t^{-(k+1)}$ boundary blow-up, and double-null horizon $\tilde g_{55}$ $+2k(k+1)C'^2 L^2 t^{-1} U$ blow-up.
- **Box-Dimension-4 Obstructions, Lorentzian SVD Sandwich & Remainder Stability:** Exact continuous fractional Minkowski box-dimension ceiling $d_{\mathrm{crit}}(\kappa) = 4/(k+1) \in (16/5, 4)$ in Regime III, critical zero-content closure vs.\ supercritical fence, two-sided determinant sandwich & target volume collapse $\operatorname{Vol}_4(x_t(Q)) \le \Lambda_0 |Q| t^{4k} \to 0$ closing nonzero Brouwer-degree, Lipschitz/$W^{1,q}$ ($q>4$) Lusin-(N), and $K$-quasiregular $d=4$ limits, compact-base Lorentzian SVD sandwich ($\sigma_2,\sigma_3 = \Theta(1)$) closing unfolded straight-tube 1D filaments ($\sigma_2\to 0$) and uniform-$\sigma_1$ straight $N_t$-strands of radius $\delta_{\mathrm{fil}}=o(t^k)$ vs.\ the 3D folded sheet witness ($\widehat W_t=\operatorname{diag}(t^{-(4k+1)},1,1,t^{4k+1})$, $\sigma_2=\sigma_3=1$, $\det S=-1$), Steiner–Minkowski boundary cofactor explosion $C_{\mathrm{cof}}(t) \gtrsim t^{-(4k+1)}$ unifying Wall (b) into Wall (c), curved-ODE $(1+r(u))$ ($|r|\le 1/2$) remainder stability, and real-analytic $\kappa=4$ ($k=0$) turn-off checks.

## Build Instructions

```bash
cd papers/paper8b_c0_frontier_orlicz_escape_boxdim4
tectonic main.tex
```

## Lean 4 Verification Anchors

All 30 theorems across Modules 22 and 29 are formally verified in Lean 4 (`v4.14.0` + Mathlib `v4.14.0`; public repository `https://github.com/antmikinka/wekk-suk`) at:
- `WekkSut.FrontierC0Obstructions` (Module 22, 18 theorems)
- `WekkSut.PeanoAdS4CausalObstructions` (Module 29, 12 theorems)
- `WekkSut.AxiomAudit` (`408` total audited declarations across `29` modules, `0 sorry`, `0` custom axioms)
