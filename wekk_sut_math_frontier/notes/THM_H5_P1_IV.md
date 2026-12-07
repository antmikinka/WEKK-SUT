# Theorem Note H5-P1-IV — Unified Conformal + Disformal + Luminal Cubic Galileon Horndeski Theory

- **Track / Parent Series:** Horizon V `P1-IV`, extending [Paper 2 (`paper2_4d_phenomenology_cusp`)](../../papers/paper2_4d_phenomenology_cusp/main.tex), [Paper 5 (`paper5_cusp_wedge_ns_gw_plasma`)](../../papers/paper5_cusp_wedge_ns_gw_plasma/main.tex), [Paper 6 (`paper6_luminal_galileon_dilaton_cosmology`)](../../papers/paper6_luminal_galileon_dilaton_cosmology/main.tex), and `OPEN_AND_BEYOND_PATHS.md` (`OPEN_AND_BEYOND_PATHS.md`) (strictly read-only).
- **Primary Implementation:** [`p1_4_disformal_galileon_cusp.py`](../p1_4_disformal_galileon_cusp.py) · **SymPy Proofs:** `9/9` exact `0`-residual checks.

---

## 1. Hypotheses & Covariant Framework
Unify the conformal matter coupling $A^2(\varphi)=\varphi_0/\varphi$, positive disformal term $g_{\mu\nu}^{\mathrm{mat}} = A^2(\varphi)\tilde g_{\mu\nu} + B(\varphi)\partial_\mu\varphi\partial_\nu\varphi$ ($B = M_D^{-4}\varphi_0^{-2} > 0$), thermal/kinetic $+K/x$ contribution, and luminal ($c_T = 1$) cubic Galileon operator $\mathcal{L}_3 = -\Lambda_3^{-3}(\tilde\partial\psi)^2\tilde\Box\psi$.

---

## 2. Main Mathematical Theorems

### Theorem P1-IV.1 (Exact 4D Disformal Causality Cone & Static Cusp Invariance)
1. **Exact Determinant & Sherman–Morrison Inverse:** Evaluating $\det(g_{\mu\nu}^{\mathrm{mat}})$ explicitly across all $4\times 4$ Lorentzian components yields $\det(g^{\mathrm{mat}}) = -A^6(A^2 - 2BX)$, with non-singular ghost-free inverse $(g^{\mathrm{mat}})^{-1} = A^{-2}\tilde g^{-1} - \frac{B}{A^2(A^2-2BX)}\tilde\partial\varphi\tilde\partial\varphi$ strictly iff $A^2 - 2BX > 0$.
2. **Static Cusp Invariance & Kinetic Shrinkage:** Because a static pressureless solid ($w = 0, \dot\varphi = 0$) satisfies $T^{\mu\nu}\partial_\mu\varphi\partial_\nu\varphi = 0$, pure gradient disformal coupling leaves the static $A_3$ Whitney cusp **strictly invariant** at $(p_* = 48/23, x_* = 23/3)$. On thermal or relativistic backgrounds ($K > 0$), $U_p^{(K)}(x; R, K) = \frac{(x-1)^p}{x^2} + \frac{2R}{\sqrt{x}} + \frac{K}{x}$ shifts the $p = 2$ saddle-node threshold to $x_{\mathrm{sn}}(K) = \frac{3}{1 - K/2}$ and shrinks the stable envelope strictly via $R_{\mathrm{crit}}(K) = \frac{4}{3\sqrt{3}}(1 - K/2)^{3/2}$.

### Theorem P1-IV.2 (Exact Cosmological Disformal No-Rescue Theorem for $\Lambda_3^{\mathrm{DE}}$)
In Paper 6, ESPRESSO quasar spectroscopy ($2\gamma_{c0} \in (0.24, 0.25)$ at $S=1$) falsifies $\Lambda_3^{\mathrm{DE}} = 1.714\times 10^{-13}\,\mathrm{eV}$ by $\sim 2.4\times 10^5\times$ while preserving subluminal braided sound speed $c_s^2 = \frac{8 - x_B}{12 + 3x_B} < 2/3 < 1$. Introducing universal disformal screening $\alpha_{\mathrm{eff}}^2 = \bigl[(3+S) + \beta_D \rho_c/(1 - 2B_0 X)\bigr]^{-1}$ yields exact derivative $d\alpha_{\mathrm{eff}}^2/d\rho < 0$ (`T3` reversed), **yet cannot rescue $\Lambda_3^{\mathrm{DE}}$**:
- Achieving a $2.4\times 10^5\times$ suppression of $2\gamma_{c0}$ at $\rho_{\mathrm{crit}} = 3.678\times 10^{-11}\,\mathrm{eV}^4$ forces a disformal mass scale
  $$M_D \le M_D^{\mathrm{req}} = 7.868 \times 10^{-5}\,\mathrm{eV},$$
  which violates collider/BBN disformal lower bounds ($M_D \gtrsim 100\,\mathrm{GeV} = 10^{11}\,\mathrm{eV}$) by **$15.1$ orders of magnitude** (yielding only $\delta Z_{\mathrm{eff}} = 9.20\times 10^{-56}$ at the $100\,\mathrm{GeV}$ floor) and breaches the Lorentzian causal cone $\det(g^{\mathrm{mat}}) > 0$ once $\dot\psi^2 \sim \rho_{\mathrm{crit}}$.
- **Verdict:** The low-cutoff luminal Galileon window $\Lambda_3 < 5.14\times 10^{-17}\,\mathrm{eV}$ ($3\times 10^{-4}\Lambda_3^{\mathrm{DE}}$, $>3333\times$ EFT reduction) proved in Paper 6 remains the unique viable $c_T = 1, S = 1$ survivor.
