# Theorem Note H5-H1-II — 8D $M_4 \times S^2 \times T^2/\mathbb{Z}_2$ Moduli No-Go & Uplift, 6D Rugby-Ball Deficits & Jacobi-Theta 3-Generation Yukawa Hierarchies

- **Track / Parent Series:** Horizon V `H1-II`, extending [Series H1-I (`paper_h1_1_6d_11d_flux_witten_green_schwarz`)](../../papers/paper_h1_1_6d_11d_flux_witten_green_schwarz/main.tex), [`HigherDimFluxAndWittenKK.lean`](../../lean/WekkSut/HigherDimFluxAndWittenKK.lean), and [`GreenSchwarzChiral6D.lean`](../../lean/WekkSut/GreenSchwarzChiral6D.lean) (strictly read-only).
- **Primary Implementation:** [`h1_2_flux_moduli_yukawa_theta.py`](../h1_2_flux_moduli_yukawa_theta.py) · **Verification:** `9/9` SymPy `0`-residual proofs + `50`-digit `mpmath` Jacobi-$\vartheta$ overlaps.

---

## 1. Main Mathematical Theorems

### Theorem H1-II.1 (8D Kinetic Positivity, Pure-Flux $\mathrm{AdS}_4$ No-Go & Orientifold/Casimir Two-Modulus Uplift)
Compactifying 8D gravity on $M_4 \times S^2(R) \times T^2(A)$ with Einstein-frame moduli $u_1 = R^{-2} > 0, u_2 = A^{-1} > 0$:
1. **Kinetic Positivity:** The exact $2\times 2$ radion kinetic matrix is $K = \begin{pmatrix}4 & 2\\ 2 & 4\end{pmatrix}$ ($\det K = 12 > 0$, quadratic form $3(b_1+b_2)^2 + (b_1-b_2)^2 > 0$), strictly ghost-free for all independent $(R, A)$ fluctuations.
2. **Exact Pure-Flux $\mathrm{AdS}_4$ Lock:** For *any* combination of bulk $\Lambda_8$, $S^2$ 2-form monopole flux $q_1$, $T^2$ magnetic flux $q_2$, and $S^2\times T^2$ 4-form flux $q_4$, the $T^2$ modulus $u_2$ enters strictly as $A(u_1)u_2 + B(u_1)u_2^3$ with $B(u_1) = \frac{1}{2}\chi_0(q_2^2 + q_4^2 u_1^2)u_1 > 0$. Consequently, $\partial_{u_2} V = 0$ forces
   $$V_* = -\chi_0(q_2^2 + q_4^2 u_1^{*2}) u_1^* u_2^{*3} < 0$$
   at every two-modulus critical point (**$\mathrm{AdS}_4$ only; zero $\mathrm{Mink}_4/\mathrm{dS}_4$ pure-flux vacua**).
3. **Orientifold / Casimir $S^2$-Wrapped Uplift:** Adding an $S^2$-wrapped brane/orientifold/Casimir contribution $+T_{\mathrm{br}} u_1 u_2^2$ shifts the critical relation to $V_* = -T_{\mathrm{br}} u_1 u_2^2 - \chi_0(q_2^2 + q_4^2 u_1^2)u_1 u_2^3$. For $T_{\mathrm{br}} < 0$ ($|T_{\mathrm{br}}| \ge \chi_0(q_2^2 + q_4^2 u_1^2)u_2$), numerical $2\times 2$ Hessian verification demonstrates **simultaneously stabilized, tachyon-free 2-modulus vacua**:
   - **$\mathrm{Mink}_4$ ($V_* = 0$):** Hessian eigenvalues strictly positive, canonical squared masses $m_{\mathrm{can}}^2 = [0.2358, 2.4308] > 0$;
   - **Metastable $\mathrm{dS}_4$ ($V_* = +0.05$):** Hessian eigenvalues strictly positive, canonical squared masses $m_{\mathrm{can}}^2 = [0.1356, 2.2644] > 0$.

### Theorem H1-II.2 (6D Conical Rugby-Ball Deficits & Exact Magnetized $T^2/\mathbb{Z}_2$ Jacobi-Theta Yukawas)
1. **Conical Rugby-Ball Stabilization:** Adding branes/deficits $\delta_1, \delta_2$ on $S^2$ reduces $\chi_{\mathrm{Euler}}/2$ to $\gamma_c = 1 - (\delta_1 + \delta_2)/(4\pi) \in (0, 1]$, rescaling the Minkowski radius to $u_0 = 2\gamma_c^2/q_m^2$, keeping $V_{\mathrm{RB}}''(u_0) = 2\gamma_c\chi_0 > 0$, and compressing the $\mathrm{dS}_4$ metastable window as $\Lambda_6^{\max}(\delta) = \gamma_c^2 \Lambda_6^{\max}(0)$.
2. **Exact 3-Generation Modular Flavor Hierarchies:** Evaluating exact `50`-digit Cremades–Ibáñez–Marchesano Jacobi-$\vartheta$ overlaps on the magnetized $T^2/\mathbb{Z}_2$ $\mathbb{Z}_2$-even triad $(M_L=4, M_R=4, M_H=8)$ ($n_{\mathrm{even}}(4) = 3$) yields exponential family hierarchies: at $\operatorname{Im}(\tau) = 2.0$, the singular-value spectrum spans $y_3 : y_2 : y_1 = 3.38\times 10^5 : 1.70\times 10^4 : 1$ ($y_3/y_2 = 19.86$, $y_2/y_1 = 17{,}014.7$) with zero extra arbitrary flavor parameters.
