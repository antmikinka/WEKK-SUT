# NOTE 07 — Classical 5D $C^0$ Inextendability vs. Quantum Horowitz–Marolf Essential Self-Adjointness, Hyperelastic Ball Cavitation, Euler Vortex-Sheet Scaling & Unitary Wavepacket Bounce (Track 7)

**Author:** `c0-geometry-physicist`  
**Verification Scripts:**
- [`run_track7_all.py`](../track7_c0_quantum_singularity/run_track7_all.py)
- [`b71_sympy_horowitz_marolf.py`](../track7_c0_quantum_singularity/b71_sympy_horowitz_marolf.py)
- [`b72_elasticity_vortex_piola.py`](../track7_c0_quantum_singularity/b72_elasticity_vortex_piola.py)
- [`b73_wavepacket_geodesic_numerics.py`](../track7_c0_quantum_singularity/b73_wavepacket_geodesic_numerics.py)

**Deterministic Data:** [`results_track7.json`](../track7_c0_quantum_singularity/results_track7.json)  
**Figures (300 DPI):**
- [`fig1_hm_phase_diagram_kappa_xi.png`](../track7_c0_quantum_singularity/figures/fig1_hm_phase_diagram_kappa_xi.png)
- [`fig2_ball_cavitation_euler_piola.png`](../track7_c0_quantum_singularity/figures/fig2_ball_cavitation_euler_piola.png)
- [`fig3_wavepacket_limit_point_vs_circle.png`](../track7_c0_quantum_singularity/figures/fig3_wavepacket_limit_point_vs_circle.png)
- [`fig4_quantum_bounce_vs_classical_geodesic.png`](../track7_c0_quantum_singularity/figures/fig4_quantum_bounce_vs_classical_geodesic.png)

> **Structured-Thinking & Tooling Transparency Note:**  
> `call_mcp_tool` is not exposed in this worker's declared toolset. Accordingly, no fabricated MCP call is claimed; instead, the full multi-step sequential-thinking reasoning chain—including derivation checks, sign/exponent audits, and falsification tests—is documented explicitly inline below and verified deterministically via SymPy (38 zero-residual symbolic proofs), SciPy quadrature/root-finding, and unitary spectral/finite-difference Crank–Nicolson simulations.

---

## Read-Only Anchor Provenance

All derivations build strictly without modifying any tracked corpus files on:
- Series M1-I ([`paper_m1_1_5d_c0_inextendability_compensated_compactness/main.tex`](../../papers/paper_m1_1_5d_c0_inextendability_compensated_compactness/main.tex)) and [`CompensatedCompactnessC0.lean`](../../lean/WekkSut/CompensatedCompactnessC0.lean)
- Series M1-II ([`paper8b_c0_frontier_orlicz_escape_boxdim4/main.tex`](../../papers/paper8b_c0_frontier_orlicz_escape_boxdim4/main.tex)), [`FrontierC0Obstructions.lean`](../../lean/WekkSut/FrontierC0Obstructions.lean), and [`PeanoAdS4CausalObstructions.lean`](../../lean/WekkSut/PeanoAdS4CausalObstructions.lean)
- Wave 1 Friedrichs/Langer spectral anchor ([`NOTE_01_spectral_kovacic_susy_wkb.md`](NOTE_01_spectral_kovacic_susy_wkb.md))

---

## Milestone 1 (B7.1): Classical 5D $C^0$ Inextendability vs. Quantum Horowitz–Marolf Essential Self-Adjointness

### Inline Sequential-Thinking Derivation Chain
1. **Conformal Normal Form & Exponent Lock:**  
   In Series M1-I, the constant-coupling ($\kappa = 4 + 3\omega \in (1/4, 4)$) 5D scalar–tensor warped metric near the finite-distance power-law end $u = y - y_{\min} \to 0^+$ is
   $$d\hat{s}^2 = e^{2\sigma(u)} g_{\mu\nu}(x)\,dx^\mu dx^\nu + du^2, \qquad \sigma(u) = \alpha_0(\kappa)\ln u + \sigma_* + \frac{1}{2}\ln(1+r(u)),$$
   with $\alpha_0(\kappa) = \frac{\sqrt{\kappa} - 2}{2(2\sqrt{\kappa} - 1)} < 0$. Transforming to the conformal coordinate $z \equiv v = A u^{1-\alpha_0}$ ($dv = e^{-\sigma_{\text{lead}}(u)}du$) places the leading metric into conformal normal form
   $$d\hat{s}^2 = a(z)^2 \bigl(g_{\mu\nu}(x)\,dx^\mu dx^\nu + dz^2\bigr), \qquad a(z) = C^{1/2} z^{-p(\kappa)}, \qquad p(\kappa) = \frac{2-\sqrt{\kappa}}{3\sqrt{\kappa}} \in (0, 1),$$
   and adapted-chart exponent $k(\kappa) = \frac{p(\kappa)}{1-p(\kappa)} = -\alpha_0(\kappa) > 0$. Across Regime~III ($\frac{25}{16} < \kappa < 4$), $p \in (0, \frac{1}{5})$ and $k \in (0, \frac{1}{4})$: collar volume is finite, null geodesics are incomplete ($p < \frac{1}{2}$), and $C^0$ metric extension is excluded across Tiers I–IV of M1-I/M1-II.

2. **5D Klein–Gordon Liouville Reduction & Exact Ricci Coupling:**  
   Consider a massive, non-minimally coupled 5D scalar field satisfying $(-\Box_{\hat{g}} + M_5^2 + \xi\hat{R})\Phi = 0$ on a static 4D Einstein slice $R_{\mu\nu}(g) = \Lambda_4 g_{\mu\nu}$. Separating $\Phi(x,z) = a(z)^{-3/2}\psi(z)\varphi(x)$ (which is a unitary map $L^2((0,z_0), a^3 dz) \to L^2((0,z_0), dz)$ for the Horowitz–Marolf spatial operator) yields the exact 1D Schrödinger operator $H_{\mathrm{HM}} = -\partial_z^2 + V_{\mathrm{eff}}(z)$ with
   $$V_{\mathrm{eff}}(z) = \frac{(a^{3/2})''}{a^{3/2}} + \xi a(z)^2 \hat{R}(z) + a(z)^2 M_5^2.$$
   - Minimal kinetic term: $\frac{(a^{3/2})''}{a^{3/2}} = \frac{3p(3p+2)}{4z^2}$, giving $\nu_{\min}^2 - \frac{1}{4} = \frac{3p(3p+2)}{4} = \frac{(3p+1)^2 - 1}{4}$, hence $\nu_{\min}(\kappa) = \frac{3p+1}{2} = \frac{1}{\sqrt{\kappa}}$.
   - 5D conformal Ricci identity: $a(z)^2\hat{R} = 4\Lambda_4 - 8(\ln a)'' - 12[(\ln a)']^2 = 4\Lambda_4 - \frac{4p(3p+2)}{z^2}$, which matches M1-I's proper-distance curvature $\hat{R}_{\mathrm{lead}} = 4\alpha_0(2-5\alpha_0)u^{-2}$ identically (`ricci_m1_match = 0` in SymPy!).
   - Combining both terms isolates the inverse-square coefficient $c(\kappa, \xi) := \nu(\kappa, \xi)^2 - \frac{1}{4} = \frac{3 - 16\xi}{4}p(3p+2)$, yielding the exact closed-form Bessel index
   $$\nu(\kappa, \xi)^2 = \frac{3 - 4(4 - \kappa)\xi}{3\kappa}.$$

3. **Weyl Limit-Point vs. Limit-Circle Phase Diagram & Spin-2/Spin-0 SUSY Benchmark:**  
   By Weyl's alternative theorem on $(0, z_0)$ for $H_{\mathrm{HM}} = -\partial_z^2 + (\nu^2 - 1/4)/z^2 + O(1)$, Frobenius exponents $\alpha_\pm = \frac{1}{2} \pm \nu$ both lie in $L^2(0,\epsilon)$ iff $0 \le \nu < 1$ (with $z^{1/2}\ln z$ at $\nu = 0$). This partitions the $(\kappa, \xi)$ plane cleanly:
   - **Weyl Limit-Point ($\nu \ge 1$, essentially self-adjoint / quantum-regular):** $\xi \le \xi_{\mathrm{LP}}(\kappa) := \frac{3(1-\kappa)}{4(4-\kappa)}$. Unitary time evolution $U(T) = e^{-iT\sqrt{H_{\mathrm{HM}}}}$ is unique with no boundary condition at $z=0$, healing the classical $C^0$ singularity. For minimal coupling ($\xi = 0$), this holds throughout $\kappa \in (1/4, 1]$ (Regime~I and lower Regime~II), hitting $\nu_{\min}(1) = 1$ at $\kappa = 1$ ($\omega = -1$).
   - **Weyl Limit-Circle ($0 \le \nu < 1$, quantum-singular):** $\xi_{\mathrm{LP}}(\kappa) < \xi \le \xi_{\mathrm{stab}}(\kappa) := \frac{3}{4(4-\kappa)}$. Deficiency indices are $(1,1)$, admitting a $U(1)$ circle of self-adjoint extensions parametrized by $\theta_{\mathrm{SA}} \in [0,\pi)$: $\psi(z) \sim \cos\theta_{\mathrm{SA}}(\mu_0 z)^{1/2+\nu} + \sin\theta_{\mathrm{SA}}(\mu_0 z)^{1/2-\nu}$. Minimally coupled scalars ($\xi=0$) in **all of Regime~III** ($\kappa \in (25/16, 4)$) satisfy $\nu_{\min} \in (1/2, 4/5) \subset (0, 1)$, remaining quantum-singular unless stabilized by negative curvature coupling $\xi \le \xi_{\mathrm{LP}}(\kappa)$ (e.g., $\xi = -0.8$ at $\kappa=2.25$ yields $\nu = 1.1287 \ge 1$).
   - **Unstable / Unbounded Below ($\nu^2 < 0$):** $\xi > \xi_{\mathrm{stab}}(\kappa)$.
   - **5D Conformal Coupling ($\xi_c = 3/16$):** $\nu(\kappa, 3/16) \equiv 1/2$ and $c \equiv 0$ for all $\kappa$.
   - **Spin-2 Graviton vs. Spin-0 Radion Perturbations:** From the Einstein-frame warp cube $Z(z) \propto \chi^{\sqrt{\kappa}/2} \propto z$, $W_{\mathrm{SUSY}} = \frac{1}{2z}$ gives $V_{\mathrm{grav}}(z) = -\frac{1}{4z^2}$ ($\nu_{\mathrm{grav}} = 0$, limit-circle / Friedrichs threshold) versus $V_{\mathrm{rad}}(z) = +\frac{3}{4z^2}$ ($\nu_{\mathrm{rad}} = 1$, exact limit-point threshold).
   - **Exact Real-Analytic Turn-Off ($\kappa = 4$, $p = k = 0$):** At $\kappa = 4$, $\nu(4, \xi) \equiv 1/2$ and $V_{\mathrm{sing}}(z) \equiv 0$ for every $\xi$; the metric extends analytically across $z = 0$ to $(-z_0, z_0)$ with zero singular barrier.

4. **Exact Hankel S-Matrix & Wigner Delay:**  
   Matching $\psi(z) = \sqrt{z}[A J_\nu(k_z z) + B J_{-\nu}(k_z z)]$ to the $\theta_{\mathrm{SA}}$ Frobenius boundary condition yields $\gamma(\theta_{\mathrm{SA}}, k_z) = \tan\theta_{\mathrm{SA}}\frac{\Gamma(1-\nu)}{\Gamma(1+\nu)}\bigl(\frac{k_z}{2\mu_0}\bigr)^{2\nu}$ and exact reflection amplitude
   $$\mathcal{R}(k_z; \nu, \theta_{\mathrm{SA}}) = e^{-i(\nu+1/2)\pi}\frac{1 + \gamma e^{i\nu\pi}}{1 + \gamma e^{-i\nu\pi}}, \qquad |\mathcal{R}| \equiv 1,$$
   verified symbolically in SymPy (0 residual) and numerically to max unitarity error $6.66\times 10^{-16}$ at $\kappa = 2.25$ ($\nu = 2/3, k_z = 3.0$).

**SymPy Verification:** 18/18 checks in `prove_b71_symbolic()` pass with exact `0` residual.

---

## Milestone 2 (B7.2): Classical Nonlinear-Elasticity Ball Cavitation & 3D Euler Vortex-Sheet Piola Isomorphism

### Inline Sequential-Thinking Derivation Chain
1. **Universal $D$-Dimensional Sobolev–Piola Threshold:**  
   For any $D$-dimensional map $y \in W^{1,q}(Q; \mathbb{R}^D)$ with $F = Dy$ and Piola cofactor $\cof(F) = (\adj F)^T$ satisfying $\divop_Z(\cof(F)^\mu) = 0$ and $\divop_Z(y^\mu \cof(F)^\mu) = \det F$, $L^1$ Hölder pairing of $\cof(F) \in L^{q/(D-1)}$ with $y \in L^{q^*}$ ($q^* = \frac{Dq}{D-q}$, $q < D$) requires $\frac{D-q}{Dq} + \frac{D-1}{q} = \frac{D^2 - q}{Dq} \le 1$, giving the universal critical exponent
   $$q_{\mathrm{crit}}(D) = \frac{D^2}{D + 1},$$
   which maps Ball's (1977) 3D elasticity threshold $q_{\mathrm{crit}}(3) = 9/4 = 2.25$ directly onto M1-II's 4D $C^0$-relativity threshold $q_{\mathrm{crit}}(4) = 16/5 = 3.20$ (with Rellich–Kondrachov slack iff $q > q_{\mathrm{crit}}(D)$). Both $D=3$ and $D=4$ share the exact Orlicz $L\log L$–$\exp L$ Young duality (equality at $a = e^b - 1$) and Müller equi-integrability bound.

2. **$D$-Dimensional Ball (1982) Radial Cavitation & Exact Neo-Hookean Critical Pressure:**  
   In dimension $D \ge 2$, Ball's radial cavitation map $y(\rho\hat{e}) = (\rho^D + \lambda^D)^{1/D}\hat{e}$ obeys exact pointwise unit Jacobian $r'(\rho)(r/\rho)^{D-1} \equiv 1$, opens an interior cavity of volume $\Vol_D(B_\lambda) = \omega_D \lambda^D$ ($\frac{4\pi}{3}\lambda^3$ in 3D; $\frac{\pi^2}{2}\lambda^4$ in 4D), and satisfies $\int_\delta^1 s^{D-1-q}\,ds = (1-\delta^{D-q})/(D-q) < \infty$ for all $q < D$, breaking down logarithmically ($\ln(1/\delta) \to \infty$) at $q = D$.  
   Evaluating the incompressible neo-Hookean stored energy $W_{\mathrm{NH}}(F) = \frac{\mu}{2}(\mathrm{tr}(F^T F) - D)$ per unit cavity volume as $\lambda \to 0^+$ yields the exact $D$-dimensional critical cavitation pressure
   $$\frac{P_{\mathrm{crit}}^{(D)}}{\mu} = \frac{3D - 4}{2(D - 2)} \qquad (D \ge 3),$$
   recovering Ball's classical 3D value $\frac{5}{2}\mu$ ($D=3$), the exact integer $2\mu$ in 4D ($D=4$), $\frac{11}{6}\mu$ ($D=5$), and diverging to $+\infty$ at $D=2$ (where $q_{\mathrm{NH}} = 2 = D$ is critical). Numerical `scipy.integrate.quad` checks at $\lambda = 0.01$ match $2.50$, $2.00$, and $11/6$ to relative errors $2.67\times 10^{-7}$, $3.75\times 10^{-9}$, and $4.36\times 10^{-11}$, respectively.

3. **Lorentzian SVD Folded-Sheet Witness vs. Hyperelastic Origami / Thin-Sheet Folding:**  
   M1-II's 3D folded-sheet witness $\widehat{W}_t = \mathrm{diag}(t^{-(4k+1)}, 1, 1, t^{4k+1})$ in null-transverse frame $(N_t, E_2, E_3, \bar{N}_t)$ preserves $S = \widehat{W}_t^T g_* \widehat{W}_t = g_*$, $\det\widehat{W}_t = 1$, $\det S = -1$, and intermediate stretches $\sigma_2 = \sigma_3 = 1$, while driving boundary cofactor explosion $C_{\mathrm{cof}}(t) = t^{-(4k+1)}$ (evaluated at $\kappa = 2.25$, $k = 1/8$: $\sigma_1 = C_{\mathrm{cof}} = t^{-3/2}$ reaching $31{,}622.8$ at $t=10^{-3}$ while $A_t\delta_{\mathrm{sheet}} = t^{1/2} \to 0$ and $A_t\varepsilon_t \equiv 1$). This is algebraically isomorphic to incompressible thin-sheet origami / accordion folding ($\sigma_2 = \sigma_3 = 1$ isometric sheets with transverse fold compression $\sigma_1\sigma_4 = 1$ filling an $\varepsilon_t$-collar of unit volume), in sharp contrast to unfolded 1D Peano filaments ($\sigma_{2,3,4} \to 0 \implies \rank(S_0) \le 2$, $\det = 0$).

4. **3D Incompressible Euler Vortex-Sheet Onsager $1/3$ Scaling Isomorphism:**  
   In 3D incompressible Euler, the Constantin–E–Titi commutator energy flux at scale $\ell \to 0$ scales as $\Pi_\ell \sim \ell^{3\alpha - 1}$, vanishing iff the velocity Hölder exponent satisfies $\alpha > 1/3$ (with Birkhoff–Rott vortex-sheet roll-up for $\alpha \le 1/3$). In 5D $C^0$ geometry, the codimension-$1$ (3D sheet in 4D) ratio of slice 4-volume collapse $\Theta(t^{4k})$ to $\varepsilon_t$-tubular volume $\Theta(t^{k+1})$ scales as $t^{4k - (k+1)} = t^{3k-1}$, closing codimension-$1$ continuous limits iff $1 - 3k > 0 \iff k(\kappa) < \frac{1}{3} \iff \kappa > \frac{64}{49}$. Under the exact linear exponent map
   $$\alpha_{\mathrm{eff}}(\kappa) := \frac{2}{3} - k(\kappa), \qquad 3\alpha_{\mathrm{eff}}(\kappa) - 1 \equiv 1 - 3k(\kappa),$$
   the Onsager threshold $\alpha_{\mathrm{eff}} = 1/3$ maps identically to $\kappa = 64/49$ ($k = 1/3$, $d_{\mathrm{crit}} = 3$), and **all** of Regime~III ($\kappa \in (25/16, 4)$, $k \in (0, 1/4)$) sits strictly in the super-Onsager closed band $\alpha_{\mathrm{eff}} \in (5/12, 2/3) > 1/3$, reaching $\alpha_{\mathrm{eff}}(4) = 2/3$ ($1-3k = 1$) at the analytic endpoint. Independently, the 4D isotropic Piola cofactor wall $\beta_i = -1/(D-1) = -1/3$ ($\Sigma = -4/3$) arises from the same 3-factor minor scaling.

**SymPy Verification:** 20/20 checks in `prove_b72_symbolic()` pass with exact `0` residual.

---

## Milestone 3 (B7.3): Unitary Wavepacket Evolution vs. Classical Geodesic Focusing at $z \to 0$

Using both an **exact Bessel-spectral Crank–Nicolson** solver ($L = 30.0$, $N_{\mathrm{modes}} = 180$ orthonormalized via stretched quadrature $z = L u^2$, $\Delta\tau = 0.005$, $800$ steps) and an independent **real-space tridiagonal finite-difference Crank–Nicolson** solver ($N_z = 3000$), an incoming Gaussian wavepacket ($z_0 = 12.0$, $\sigma_0 = 1.2$, $k_0 = 3.0$) yields:

1. **Limit-Point Regime ($\nu \ge 1$, Unique Unitary Bounce):**
   - Regime~II minimal ($\kappa = 0.64, \xi = 0 \implies \nu = 1.25$): spectral unitarity drift $2.09\times 10^{-14}$, FD unitarity drift $5.88\times 10^{-15}$, spectral-vs.-FD $L^2$ discrepancy $3.30\times 10^{-3}$, rebounding cleanly from $\min\langle z\rangle = 1.728$ back to $\langle z\rangle(4.0) = 12.014$.
   - Regime~III non-minimal ($\kappa = 2.25, \xi = -0.8 \implies \nu = 1.1287$): spectral unitarity drift $4.22\times 10^{-15}$, FD unitarity drift $2.11\times 10^{-14}$, spectral-vs.-FD $L^2$ discrepancy $3.26\times 10^{-3}$, rebounding cleanly from $\min\langle z\rangle = 1.713$ to $\langle z\rangle(4.0) = 12.008$ with zero $\theta_{\mathrm{SA}}$ ambiguity.

2. **Limit-Circle Regime ($\kappa = 2.25, \xi = 0 \implies \nu = 2/3 < 1$, $\theta_{\mathrm{SA}}$-Dependent Reflection):**  
   All five self-adjoint extensions $\theta_{\mathrm{SA}} \in \{0, \pi/6, \pi/4, \pi/3, 5\pi/12\}$ conserve unitarity to $\le 5.46\times 10^{-14}$, while shifting both the final wavepacket centroid ($\langle z\rangle = 11.990 \to 11.623 \to 11.944$, reflecting the Wigner delay) and the reflected phase relative to Friedrichs ($\theta_{\mathrm{SA}} = 0$):
   - $\theta_{\mathrm{SA}} = \pi/6$: $\Delta\phi_{\mathrm{CN}} = -2.8012\,$rad vs. exact S-matrix $-2.7760\,$rad (diff $0.0252\,$rad due to finite packet bandwidth $\Delta k = 1/(2\sigma_0)$);
   - $\theta_{\mathrm{SA}} = \pi/4$: $-2.4808$ vs. $-2.4669\,$rad (diff $0.0139\,$rad);
   - $\theta_{\mathrm{SA}} = \pi/3$: $-2.3091$ vs. $-2.3017\,$rad (diff $0.0074\,$rad);
   - $\theta_{\mathrm{SA}} = 5\pi/12$: $-2.1910$ vs. $-2.1879\,$rad (diff $0.0031\,$rad).  
   At $\theta_{\mathrm{SA}} = 0$, spectral vs. FD Crank–Nicolson agrees to $L^2$ error $4.45\times 10^{-3}$.

3. **Real-Analytic $\kappa = 4$ ($k=0$, $V_{\mathrm{eff}} \equiv 0$) Smooth Control on $z \in [-30, 30]$:**  
   FD Crank–Nicolson achieves unitarity drift $5.45\times 10^{-13}$ and passes smoothly across $z = 0$ into $z < 0$ with transmission probability $P(z < 0) = 0.999643$, reflection $P(z > 0) = 3.53\times 10^{-4}$, and final mean position $\langle z\rangle = -11.982$.

4. **Relativistic Klein–Gordon Unitary Evolution ($e^{-iT\sqrt{H_{\mathrm{HM}}}$) vs. Classical Geodesic Focusing:**  
   At $\kappa = 2.25$ ($p = 1/9, \alpha_0 = -1/8$), the classical ingoing null geodesic $z_{\mathrm{null}}(T) = z_0 - T$ focuses onto $z = 0$ at $T_{\mathrm{hit}} = 12.0$ with finite affine parameter $\lambda(T)/\lambda_0 = (z/z_0)^{7/9} \to 0$ and proper distance $u(T)/u_0 = (z/z_0)^{8/9} \to 0$, terminating at the M1-I/M1-II $C^0$ obstruction. In contrast, the relativistic KG wavepacket remains strictly unitary (drift $2.22\times 10^{-16}$), reaches minimum mean position $\langle z\rangle(12.0) = 0.9987$ at $T_{\mathrm{hit}}$, and reflects back to $\langle z\rangle(24.0) = 12.0019$.

---

## Honest Scope Fences & No-Go Boundaries

1. **Test-Field Probe Assumption:** The Horowitz–Marolf operator $H_{\mathrm{HM}}$ treats the 5D scalar/graviton as a linear test field on the fixed singular Regime~III background; nonlinear quantum gravity backreaction near $u \to 0^+$ is outside the semiclassical scope.
2. **Limit-Circle Non-Uniqueness:** Throughout Regime~III under minimal coupling ($\xi = 0$, $\nu \in (1/2, 4/5)$), quantum evolution is unitary for each fixed $\theta_{\mathrm{SA}} \in [0,\pi)$, but physics is *not* uniquely determined without specifying $\theta_{\mathrm{SA}}$ (quantum-singular unless $\xi \le \xi_{\mathrm{LP}}(\kappa)$).
3. **Ball Cavitation vs. $L\log L$ Control:** Pointwise $\det F = 1$ in $W^{1,q}$ ($q < D$) does not rule out singular cavity creation ($\mathrm{Det}\,DF = 1 + \Vol_D(B_\lambda)\delta_0$) without Orlicz $L\log L$ equi-integrability or boundary/topological constraints.
4. **Scaling Isomorphism vs. PDE Existence:** The Onsager $\alpha > 1/3 \leftrightarrow k(\kappa) < 1/3$ correspondence is an exact scale-competition isomorphism between CET commutator exponents and 4D codimension-1 tubular bounds, not a new existence proof for 3D Euler weak solutions.
