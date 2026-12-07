# Theorem Note H5-M1-III — 3D Folded Sheet $C^{0,\alpha}$ / Curvature Obstructions & Non-Ansatz Poincaré $\mathrm{AdS}_4$ Factorization

- **Track / Parent Series:** Horizon V `M1-III`, extending [Series M1-II (`paper8b`)](../../papers/paper8b_c0_frontier_orlicz_escape_boxdim4/main.tex), [`FrontierC0Obstructions.lean`](../../lean/WekkSut/FrontierC0Obstructions.lean), and [`PeanoAdS4CausalObstructions.lean`](../../lean/WekkSut/PeanoAdS4CausalObstructions.lean) (strictly read-only).
- **Primary Implementation:** [`m1_3_c0_folded_sheet_ads4.py`](../m1_3_c0_folded_sheet_ads4.py) · **SymPy Proofs:** `16/16` exact `0`-residual checks.

---

## 1. Hypotheses
Consider a 5D `RM1-FAM` Regime III vacuum with $\kappa \in (25/16, 4)$, conformal exponent $p(\kappa) = \frac{2-\sqrt{\kappa}}{3\sqrt{\kappa}}$, scaling exponent $k(\kappa) = \frac{p(\kappa)}{1-p(\kappa)} = \frac{2-\sqrt{\kappa}}{2(2\sqrt{\kappa}-1)} \in (0, 1/4)$, and critical Minkowski box-dimension ceiling $d_{\mathrm{crit}}(\kappa) = \frac{4}{k+1} = \frac{16}{3} - \frac{8}{3\sqrt{\kappa}} \in (16/5, 4)$.

Suppose an extension chart $x_t(Z)$ satisfies the Fundamental-Theorem-of-Calculus envelope $|x_t(Z) - x_0(Z)| \le C t^{k+1}$ and realizes the 3D folded-sheet witness $\widehat W_t = \operatorname{diag}(t^{-(4k+1)}, 1, 1, t^{4k+1})$ in a Witt null basis (`det W_t = 1`, $\sigma_2=\sigma_3=1$, $\det S = -1$).

---

## 2. Main Mathematical Theorems

### Theorem M1-III.1 (Exact $C^{0,\alpha}$ Hölder & Extrinsic-Curvature Obstruction of the 3D Folded Sheet)
1. **Slope & Wavelength Compression:** Along the compressed fold coordinate $Z_1$, $|\partial_1 x_t| = t^k \sigma_1 = t^{-(3k+1)} \to +\infty$. Confining the image inside $|x_t - x_0| \le C t^{k+1}$ forces the fold half-wavelength to shrink at rate $h_{\mathrm{fold}}(t) \le C' t^{4k+2}$.
2. **Exact Hölder Ceiling ($\alpha_{\mathrm{crit}} < 1/2$):** For any $C^{0,\alpha}$ extension ($|\Delta x| \le C_\alpha h^\alpha$), fold survival requires
   $$\alpha \le \alpha_{\mathrm{crit}}(\kappa) := \frac{k(\kappa) + 1}{4k(\kappa) + 2} = \frac{3\sqrt{\kappa}}{4(\sqrt{\kappa} + 1)} \in \left(\frac{5}{12}, \frac{1}{2}\right).$$
   The exact gap below $1/2$ is $\frac{1}{2} - \alpha_{\mathrm{crit}}(k) = \frac{k}{4k+2} > 0$ for all $k > 0$ ($\kappa < 4$). Consequently, **every $C^{0,\alpha}$ extension with $\alpha > \alpha_{\mathrm{crit}}(\kappa)$ — and in particular every $C^{0,1/2}$ extension across the entire Regime III — unconditionally closes the 3D folded sheet.**
3. **Second-Order & Extrinsic-Curvature Blow-Up:** At canonical Regime III witness $\kappa = 9/4$ ($p = 1/9, k = 1/8, d_{\mathrm{crit}} = 32/9, \alpha_{\mathrm{crit}} = 9/20 = 0.45$), the fold-reversal second derivative diverges as $|\partial_1^2 x_t| \gtrsim t^{-(7k+3)} = t^{-3.875}$ and the normalized Jacobian derivative diverges as $\|D\widehat W_t\| \gtrsim t^{-(8k+3)} = t^{-4.000}$, ruling out every $W^{2,1}$ or bounded-extrinsic-curvature (positive-reach) foliation.

### Theorem M1-III.2 (Non-Ansatz Poincaré $\mathrm{AdS}_4$ Horizon Factorization & Escape Thresholds)
Under general non-ansatz Poincaré $\mathrm{AdS}_4$ null coordinates $(u_{\mathrm{null}}(Z,t), v_{\mathrm{null}}(Z,t), \vec z(Z,t))$ with metric $d\hat s^2 = C'^2 t^{-2k}(L^2/w^2)(-du\,dv + d\vec z^{\,2}) + dt^2$:
1. The exact Lorentzian 4D determinant factorizes as $\det\tilde g_4 = -\frac{1}{4}\bigl(C'^2 t^{-2k} L^2/w^2\bigr)^4 D_{\mathrm{null}}^2$.
2. Along any horizon-stabilized slice $w = t^{-k}W_0(Z,t)$, the prefactor $C'^2 L^2/W_0^2 = O(1)$ locks $D_{\mathrm{null}} = \Theta(t^{4k})$ unconditionally (`det_at_horizon == 0` residual), propagating exact 4D volume collapse $\mathrm{Vol}_4 = O(t^{4k})$ across general non-ansatz horizon maps without assuming $\partial_a\tilde\tau = 0$.
3. Non-compact exponential runaway remains pinned strictly to $\lambda c \ge 2\eta$ (and conformal boundary saturation to $\sigma \ge \eta/4$), turning off cleanly at the real-analytic $\kappa = 4$ ($k = 0$) limit.

---

## 3. Sharp Scope Fence
- Low-regularity rough fractal $C^{0,\alpha}$ limits with $\alpha \le \alpha_{\mathrm{crit}}(\kappa) < 1/2$ and infinite-curvature multi-scale oscillations lie outside Theorem M1-III.1 and require global Einstein PDE regularity (`Sbierski` causal-diamond rigidity).
