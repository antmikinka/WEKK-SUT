# NOTE 05 — Laplace Page-Time Extremality, Multi-Qubit Quantum-Circuit Page Curves, Backreacted Liu–Mezei Flow & Classical Catenoid Collapse Isomorphism (Track 5)

**Author Role:** Holographic Entanglement, Quantum Information & Fluid-Gravity Physicist (`holography-theorist`)  
**Owned Artifacts:**
- Verification Scripts: [run_track5_all.py](../track5_holography/run_track5_all.py), [b5_1_laplace_page_qfi.py](../track5_holography/b5_1_laplace_page_qfi.py), [b5_2_quantum_circuit_page.py](../track5_holography/b5_2_quantum_circuit_page.py), [b5_3_liu_mezei_catenoid.py](../track5_holography/b5_3_liu_mezei_catenoid.py)
- Deterministic Output Ledger: [results_track5.json](../track5_holography/results_track5.json)
- 300-DPI Figures: [fig1_b51_laplace_page_angle_qfi.png](../track5_holography/figures/fig1_b51_laplace_page_angle_qfi.png), [fig2_b52_quantum_circuit_page_curves.png](../track5_holography/figures/fig2_b52_quantum_circuit_page_curves.png), [fig3_b53_liu_mezei_dfgk_flow.png](../track5_holography/figures/fig3_b53_liu_mezei_dfgk_flow.png), [fig4_b53_plateau_catenoid_isomorphism.png](../track5_holography/figures/fig4_b53_plateau_catenoid_isomorphism.png)
- Paper Manuscript Target: `quantum_classical_bridge/papers/paper_q5_laplace_page_curve_circuits_catenoid/`

---

## 0. Tooling Transparency & Structured Sequential-Thinking Chain

> [!NOTE]
> **Tooling Transparency:** In this swarm worker runtime, `call_mcp_tool` is not exposed in the declared toolset (`read_file`, `write_file`, `edit_file`, `run_command`, `read_board`, `post_message`, `swarm_wait`). No fabricated MCP calls are claimed; instead, the complete structured multi-step sequential-thinking chain (`Thought 1`–`Thought 7`) is documented explicitly inline below and verified via `SymPy` (`1.14.0`, `31` zero-residual identities), `mpmath` (`1.3.0`, 55-digit root), `SciPy` (`1.16.2`), and deterministic seeded `NumPy` (`2.3.0`) circuit simulations.

### Inline Sequential-Thinking Chain
- **Thought 1 (Read-Only Anchor Alignment):** Anchored every action/metric normalization (`\kappa_5^2 = 8\pi G_5`) to [paper4b/main.tex](../../papers/paper4b_goldberger_wise_holographic_entanglement/main.tex), [HolographicIslandsAndLaplacePageCurve.lean](../../lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean), [GoldbergerWiseHolographicEntanglement.lean](../../lean/WekkSut/GoldbergerWiseHolographicEntanglement.lean), [NOTE_01](NOTE_01_spectral_kovacic_susy_wkb.md), and [NOTE_03](NOTE_03_qfi_casimir_decoherence_realdata.md), while verifying `data/MANIFEST.sha256` (`9/9` OK, read-only).
- **Thought 2 (B5.1 Black-String ODE & DGP Tilt Algebra Catch):** Parameterizing $\beta \in (0, 1)$ via $\sin\phi$ in SymPy leaves $|\cos\phi|$ unevaluated unless positive-cosine assumptions are refined; re-parameterizing $\beta = \tanh\eta_b$ ($\eta_b > 0$) yields $q = -\sinh\eta_b$ and verifies $q/\sqrt{1+q^2} + \beta = 0$ identically (`0` residual).
- **Thought 3 (B5.1 $\to$ Q3 Chaining — Laplace Fisher-Zero):** Pulling back Q3's Markovian-dephasing QFI rate $F_Q(\vartheta; T)$ from dimensionless $G_4^{\mathrm{eff}}L_5/G_5 = [f(x_b) + \tilde\lambda]^{-1}$ to brane coordinate $x_b$ or tension ratio $\tau_b = T_{\mathrm{KR}}/T_{\mathrm{crit}}$ produces $(\partial\vartheta/\partial x_b)^2 \propto f'(x_b)^2$, creating an exact **Laplace Fisher-Zero** $F_Q(x_b)|_{x_*}=0$ at the Page-time extremum, whereas running-$\omega$ Janus has no interior Fisher blind spot.
- **Thought 4 (B5.2 Quantum Circuit Realization & Scope Fence):** Rather than handwaving gravity from qubits, we construct two clean, deterministic seeded circuits: (i) Haar/brickwork $N \in \{6,8,10,12,14\}$ demonstrating $O(1/N)$ convergence to the Page–Lubkin thermodynamic triangle $\min(f, 1-f)$, and (ii) a 10-qubit ($N_B=3, N_P=3, N_R=4$) brickwork + partial-SWAP simulator importing the B5.1 coupling ratio $(f(x_b)+\tilde\lambda)^{-1}$ vs. $\sin^{-1}(\alpha\tau_b)$, plus a 6-qubit exact density-matrix Kraus bath tracking $S_{\mathrm{vN}}(R) \neq S_{\mathrm{vN}}(B)$ and the radiation SLD QFI Page jump.
- **Thought 5 (B5.3 General $\Delta \in (2,3)$ Beta/Gamma Integral & Pole Cancellation):** For general relevant DFGK dimension $\Delta \in (2,3)$ ($\gamma = 2(4-\Delta) \in (2,4)$), the Hellmann–Feynman sphere integral evaluates in closed Beta/Gamma form with a $(\gamma-2)^{-1}$ UV-threshold pole in $\delta S_{\mathrm{EE}}^{\mathrm{DFGK}}$ that cancels **identically** against the $(\gamma-2)$ factor of the Liu–Mezei operator $\frac{1}{8}(R^2\partial_R^2 - R\partial_R)$, proving $c_4'(R) < 0$ across the entire $\Delta \in (2,3)$ window.
- **Thought 6 (B5.3 Numerical Shooting Catch):** In solving the full nonlinear DFGK RT minimal-surface ODE $z(r)$, post-hoc trapezoidal quadrature on $r$ near $z=\epsilon_{\mathrm{uv}}$ suffers $O(1/\epsilon_{\mathrm{uv}}^3)$ truncation noise that corrupts finite-difference $S''(R)$. Augmenting `solve_ivp` with the integrated area as a 3rd adaptive state variable ($y_2 = S(r)$) at `rtol=1e-12` restored $0.189\%$ agreement at $\Delta=2.25$ and strict $c_4'(R) < 0$ across all tested $\Delta$.
- **Thought 7 (B5.3 Plateau Catenoid Isomorphism & Q1 Link):** Evaluating $\mathcal{A}_{\mathrm{cat}}/\mathcal{A}_{\mathrm{disks}}$ for soap films between coaxial rings yields **identically** $f(x) = \tanh x + x\operatorname{sech}^2 x$, with Goldschmidt phase exchange at $f(x_G)=1$ ($x_G = 0.63923$) and spinodal neck collapse at $x_* \tanh x_* = 1$ ($x_* = 1.19968$). Transforming the catenoid second-variation Jacobi operator via $\psi = \eta/\cosh u$ maps it identically onto Q1's $\nu=1$ Pöschl–Teller operator $-\psi'' - 2\operatorname{sech}^2 u\,\psi = \lambda\psi$, whose zero mode $\psi_0(u) = 1 - u\tanh u = \frac{1}{2}\cosh^2 u\,f'(u)$ crosses zero precisely at $x_*$.

---

## 1. B5.1: Laplace Page-Time Extremality, Black-String RT ODE & Q3-Chained QFI

### 1.1 Exact Results & Symbolic Ledger (`13/13` SymPy Residuals = `0`)
1. **Two-Brane Karch–Randall Page-Time Peak vs. DGP & Running-$\omega$ Janus:**
   With $f(x) = \tanh x + x\operatorname{sech}^2 x$ ($x = y_b/L_5 > 0$), $f'(x) = 2(1 - x\tanh x)\operatorname{sech}^2 x$, and $\lim_{x\to\infty} f(x) = 1$:
   - Unique global extremum at **Laplace's limit constant** ($\coth x_* = x_*$):
     $$x_* = 1.1996786402577338339163698486411419442614587884186\ldots \in \left(\frac{7}{6}, \frac{6}{5}\right), \qquad f(x_*) = x_*.$$
   - At $S_0 = 0$, $t_{\mathrm{Page}}^{\mathrm{KR}}(x_*)/t_{\mathrm{Page}}^{\mathrm{RS2}} = x_*$, an exact **$+19.9679\%$ ($>16.67\%$) overshoot** above the RS2 asymptote.
   - Adding DGP brane curvature $\tilde\lambda = \lambda_{\mathrm{DGP}}/L_5 \ge 0$ leaves $x_*$ strictly invariant while damping the relative overshoot $(x_* - 1)/(1 + \tilde\lambda)$ monotonically. Conversely, Paper M2-II's running-$\omega$ conformal Janus throat $t_{\mathrm{Page}}^{\mathrm{Janus}}(\tau_b) \propto \sin(\alpha\tau_b)$ is strictly monotonic on $[0, \pi/(2\alpha)]$ with zero overshoot.
   - Under $\cos\theta_b = \tanh x_b = T_{\mathrm{KR}}/T_{\mathrm{crit}}$, $\sin\theta_b = \operatorname{sech} x_b$:
     $$\frac{T_*}{T_{\mathrm{crit}}} = \frac{1}{x_*} = 0.83355656 \in \left(\frac{5}{6}, \frac{6}{7}\right), \qquad \sin^2\theta_* = 1 - \frac{1}{x_*^2} = 0.3051835 \in \left(\frac{13}{49}, \frac{11}{36}\right), \qquad \theta_* = 0.58528\,\mathrm{rad}.$$
2. **$\mathrm{AdS}_5$ Black-String RT Minimal-Surface ODE & Critical Page Angle $\theta_c$:**
   - Horizon temperature $T_H = 3/(4\pi u_h)$, canonical momentum $p_u = \frac{L_5^3}{u^3\sqrt{h}\sin^3\theta}\frac{q}{\sqrt{1+q^2}}$, and DGP Neumann tilt bound $\beta = \frac{2\lambda_{\mathrm{DGP}}}{L_5}\sqrt{h(u_b)}\sin\theta_b < 1 \implies q = -\beta/\sqrt{1-\beta^2} < 0$.
   - Exact FTC $\csc^3\theta$ integral $\int_{\theta_b}^{\pi-\theta_b} \csc^3\theta\,d\theta = 2\Delta\mathcal{A}(\theta_b)$ matches 13-digit quadrature to max relative error $9.86\times 10^{-16}$ and radial equivalence $\sin^2\theta_b\cdot 2\Delta\mathcal{A}(\theta_b) = f(x_b)$ to $2.80\times 10^{-16}$.
   - Full nonlinear 2nd-order RT ODE $u''(\theta)$ integrated via `solve_ivp` from $\theta=\pi/2$ ($u_0/u_h \in \{0.4, 0.7, 0.9\}$) achieves max Euler–Lagrange residual $5.31\times 10^{-12}$, converges across `rtol` $= 10^{-5} \to 10^{-8} \to 10^{-11}$ (`abs_diff`: $1.70\times 10^{-7} \to 1.15\times 10^{-10}$), and satisfies $\beta < 1$ everywhere.
   - At $C_{\mathrm{HM}} = 0.80$, $\theta_c = 0.9352\,\mathrm{rad}$ shifts upward monotonically to $\theta_c^{\mathrm{DGP}} = 1.0517$ ($\tilde\lambda=0.15$), $1.2008$ ($\tilde\lambda=0.35$), and $1.3930$ ($\tilde\lambda=0.60$); for $C_{\mathrm{HM}} = 0.30$ and $\tilde\lambda \ge 0.35$, nontrivial Page curves persist for all $\theta_b \in (0, \pi/2)$.
3. **Q3-Chained Open-System QFI Sensitivity & Laplace Fisher-Zero:**
   Encoding the dimensionless effective 4D coupling $\vartheta(x_b, \tilde\lambda) = G_4^{\mathrm{eff}} L_5 / G_5 = [f(x_b) + \tilde\lambda]^{-1}$ into an $N$-qubit probe under Q3's Markovian dephasing $\gamma_\phi$:
   $$F_Q(x_b) = \left(\frac{\partial\vartheta}{\partial x_b}\right)^2 F_Q(\vartheta) = \frac{4(1 - x_b\tanh x_b)^2\operatorname{sech}^4 x_b}{(f(x_b)+\tilde\lambda)^4} F_Q(\vartheta) \implies F_Q(x_b)\big|_{x_*} = 0, \quad F_Q(\tau_b)\big|_{T_*/T_{\mathrm{crit}}} = 0.$$
   Numerically $|f'(x_*)| = 6.78\times 10^{-17}$, confirming an exact **Laplace Fisher-Zero** (first-order parameter estimation of brane tension/position from $G_4^{\mathrm{eff}}$ vanishes at the Page-time maximum), while bath/DGP sensitivity $F_Q(\tilde\lambda) \propto (f(x_b)+\tilde\lambda)^{-4}$ hits its global minimum $0.3623$ (normalized SSS $\xi_0^2 = 0.05$, $2.040\times$ over SQL/GHZ inside Q3's $e$-fold Escher ceiling) at $x_*$. By contrast, Janus $F_Q^{\mathrm{Janus}}(\tau_b) \propto \cos^2(\alpha\tau_b)/\sin^4(\alpha\tau_b)$ has no interior zero on $(0, \pi/(2\alpha))$.

---

## 2. B5.2: Exact Multi-Qubit Quantum-Circuit Realization of KR/DGP vs. Janus Page Curves

1. **Quantitative $N \to \infty$ Page–Lubkin Thermodynamic Limit Recovery:**
   Seeded multi-qubit Haar brickwork circuits ($N = 6, 8, 10, 12$; depths $16, 20, 24, 28$) and Haar state sampling ($N=14$) recover Page's exact von Neumann entropy to relative error $\le 6.48\times 10^{-3}$ (and $3.56\times 10^{-4}$ at $N=14$). At $f = n_R/N = 1/2$, the relative gap to the classical thermodynamic triangle $\min(f, 1-f)N\ln 2$ decreases strictly monotonically as $O(1/N)$:
   - $S_{\mathrm{vN}}$ gap: $0.2361$ ($N=6$) $\to 0.1795$ ($N=8$) $\to 0.1441$ ($N=10$) $\to 0.1202$ ($N=12$) $\to 0.1030$ ($N=14$).
   - $S_2$ (Lubkin purity) gap: $0.3259$ ($N=6$) $\to 0.2486$ ($N=8$) $\to 0.1997$ ($N=10$) $\to 0.1666$ ($N=12$) $\to 0.1428$ ($N=14$).
2. **10-Qubit Brickwork + Partial-SWAP Realization of KR/DGP Peak vs. Janus Monotonicity:**
   Simulating $N = 10$ qubits ($N_B=3$ black hole, $N_P=3$ purifying partner, $N_R=4$ radiation, $8$ seeded brickwork trials) with per-step partial-SWAP coupling $\sin^2\theta_{\mathrm{int}} \propto (f(x_b)+\tilde\lambda)^{-1}$ (KR/DGP) vs. $\sin^{-1}(\alpha\tau_b)$ (Janus):
   - **Pure KR ($\tilde\lambda = 0$):** Circuit Page turnover time peaks at $x_{\mathrm{peak}}^{\mathrm{circ}} = 1.1997$ with ratio **$1.1694$** ($+16.94\% > 16.67\%$ in $S_{\mathrm{vN}}$) and **$1.1837$** ($+18.37\%$ in $S_2$) above the RS2 limit.
   - **DGP ($\tilde\lambda = 0.35$):** Peak position $x_* = 1.1997$ is preserved while amplitude damps to **$1.1257$** ($S_{\mathrm{vN}}$) and **$1.1336$** ($S_2$).
   - **Running-$\omega$ Janus:** Strictly monotonic growth from $0.4305$ to $1.0000$ ($S_{\mathrm{vN}}$) and $0.3922$ to $1.0000$ ($S_2$) with zero overshoot.
3. **Open-System Kraus Bath Splitting & Radiation SLD QFI Page Jump ($N=6$ Density Matrix):**
   Under local $Z$-dephasing bath channel ($p_{\mathrm{bath}} \in \{0, 0.05, 0.20, 0.45\}$):
   - For $p_{\mathrm{bath}} = 0$, $S_{\mathrm{vN}}(R) = S_{\mathrm{vN}}(B)$ and the radiation SLD QFI $F_Q(\rho_R)$ for an interior perturbation jumps across the Page midpoint $n_R = 3$ from $0.0602$ ($n_R=1$) and $0.2028$ ($n_R=2$) to $0.5491$ ($n_R=3$), $0.8356$ ($n_R=4$), $0.9821$ ($n_R=5$), and $1.0000$ ($n_R=6$).
   - For $p_{\mathrm{bath}} > 0$, $S_{\mathrm{vN}}(R) \neq S_{\mathrm{vN}}(B)$ splits asymmetrically while $F_Q(\rho_R) \le F_Q^{\mathrm{tot}}$ obeys partial-trace monotonicity ($F_Q^{\mathrm{tot}} = 0.8274$ at $p=0.20$, $0.5049$ at $p=0.45$), realizing Q3's open-system dephasing bound.

---

## 3. B5.3: Backreacted Liu–Mezei $c$-Function & Classical Plateau Catenoid Collapse Isomorphism

### 3.1 Backreacted Liu–Mezei $c$-Function Across $\Delta \in (2, 3)$ (Chaining Q1)
1. **Conformal Shift Breaking & General $\Delta \in (2, 3)$ Exact Theorem (`10/10` Liu–Mezei SymPy Residuals = `0`):**
   DFGK backreaction ($W(\phi) = \frac{3k}{\kappa_5^2} + \frac{1}{2}u\phi^2$, $u = (4-\Delta)k$) explicitly breaks Q1's conformal shift condition ($5V - 3\phi V' \neq 0$) and drives a UV-finite first-order sphere entanglement shift across $\Delta \in (2, 3)$ ($\gamma = 2(4-\Delta) \in (2, 4)$):
   $$\delta S_{\mathrm{EE}}^{\mathrm{DFGK}}(R;\Delta) = -\frac{\sqrt{\pi}\,a_{\mathrm{UV}}\kappa_5^2 v_0^2 (kR)^\gamma \Gamma(\gamma/2 + 1)}{(\gamma - 2)\Gamma(\gamma/2 + 3/2)}, \qquad \delta c_4^{\mathrm{DFGK}}(R;\Delta) = -\frac{\sqrt{\pi}\,\gamma\,\Gamma(\gamma/2+1)}{8\,\Gamma(\gamma/2+3/2)} a_{\mathrm{UV}}\kappa_5^2 v_0^2 (kR)^\gamma.$$
   The $(\gamma-2)^{-1}$ pole cancels identically under $c_4(R) = \frac{1}{8}(R^2 S'' - R S')$, locking $\Delta=5/2$ ($\gamma=3$) to $c_4^{\mathrm{DFGK}}(R) = a_{\mathrm{UV}}(1 - \frac{9\pi}{64}\kappa_5^2 v_0^2(kR)^3)$, proving $c_4'(R) < 0$ across all $\Delta \in (2,3)$, and vanishing at the $\Delta=3$ ($\gamma=2$) crossover.
2. **Full Nonlinear Backreacted DFGK RT ODE Shooting:**
   At $\kappa_5^2 v_0^2 = 0.04$, adaptive nonlinear shooting of $z(r)$ reproduces the analytical $\delta S_{\mathrm{EE}}^{\mathrm{DFGK}}$ to $0.189\%$ ($\Delta=2.25$), $1.77\%$ ($\Delta=2.50$), and $13.5\%$ ($\Delta=2.75$, finite UV cutoff tail $\epsilon_{\mathrm{uv}}=0.004$), shrinks monotonically as $\eta_0 \to 0$ ($5.40\times 10^{-3} \to 4.24\times 10^{-3} \to 2.66\times 10^{-3}$ for $\kappa_5^2 v_0^2 = 0.40 \to 0.16 \to 0.04$), and confirms strict $c_4'(R) < 0$ non-perturbatively across all $\Delta \in \{2.25, 2.50, 2.75\}$.

### 3.2 Classical Plateau Soap-Film / Catenoid Collapse Isomorphism (`8/8` SymPy Residuals = `0`)
1. **Exact Functional & Spectral Isomorphism:**
   For a soap-film catenoid $r(z) = r_{\min}\cosh(z/r_{\min})$ spanning two coaxial rings of radius $R_0$ separated by $H = 2x\,r_{\min}$ (aspect ratio $\alpha = H/(2R_0) = x/\cosh x$):
   - **Exact Area Identity:** $\mathcal{A}_{\mathrm{cat}}(x)/\mathcal{A}_{\mathrm{disks}} = \tanh x + x\operatorname{sech}^2 x \equiv f(x)$, identical to the two-brane Karch–Randall Planck/island function.
   - **Goldschmidt Connected-to-Disconnected Transition:** $f(x_G) = 1$ at $x_G = 0.639232$, $\alpha_G = 0.527697$, where the connected catenoid yields globally to two disconnected disks (analogous to connected HM-to-Island minimal-surface exchange).
   - **Laplace Spinodal Collapse & Q1 Pöschl–Teller $\nu=1$ Jacobi Zero Mode:** $d\alpha/dx = (1 - x\tanh x)/\cosh x = 0 \iff x_* \tanh x_* = 1$ ($\alpha_{\max} = 0.662743$, $f(x_*) = x_* = 1.199679$). Under $\psi = \eta/\cosh u$, the second-variation Jacobi operator becomes Q1's $\nu=1$ Pöschl–Teller operator $-\psi'' - 2\operatorname{sech}^2 u\,\psi = \lambda\psi$, whose zero-energy mode $\psi_0(u) = 1 - u\tanh u = \frac{1}{2}\cosh^2 u\,f'(u)$ vanishes at $u = \pm x_*$. Numerical tridiagonal discretization confirms $\lambda_0(x_*) \to 0$ ($-1.44\times 10^{-5}$ at $N_{\mathrm{grid}}=320$), separating stable thick ($\lambda_0 > 0$) from collapsing thin ($\lambda_0 < 0$) catenoids; nonlinear catenoid ODE matches $r(H/2)=R_0$ to $2.13\times 10^{-14}$.

---

## 4. Honest Epistemic Scope Fences & No-Go Boundaries

1. **Quantum-Circuit Analog Scope:** The $N \le 14$ qubit circuit simulator (B5.2) is a finite-$N$ quantum-information analog that imports $G_4^{\mathrm{eff}}(x_b, \tilde\lambda)$ scaling into the BH-to-radiation SWAP schedule; it does not derive semiclassical 5D gravity from microscopic qubits.
2. **Classical Capillary vs. Quantum Gravity Fence (B5.3):** The Plateau soap-film / catenoid collapse shares the exact area ratio $f(x)$, Goldschmidt connected/disconnected phase exchange, and $\nu=1$ Pöschl–Teller Jacobi fold at $x_* \tanh x_* = 1$, yet classical soap films possess no Hilbert space, no unitary Page recovery, no entanglement entropy, and no 4D DGP gravity. Moreover, the soap film becomes globally subdominant for $x > x_G = 0.63923$ and linearly unstable for $x > x_*$, whereas in KR braneworlds $x_b$ is a fixed brane-modulus parameter.
3. **Static Black String & Perturbative DFGK Scope:** Black-string extremal surfaces (B5.1) are static/stationary slices; dynamical evaporating QES PDEs lie outside scope. Nonlinear DFGK sphere shooting (B5.3) confirms $c_4'(R) < 0$ at small $\kappa_5^2 v_0^2 \le 0.40$ within $\Delta \in (2, 3)$, while the UV-subleading $\Delta=3$ case exhibits logarithmic renormalization rather than UV-finite $R^\gamma$ flow.
