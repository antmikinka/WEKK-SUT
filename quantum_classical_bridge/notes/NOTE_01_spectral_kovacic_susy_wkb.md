# NOTE 01 — Kovacic-to-SUSY-QM Isomorphism, Exact SWKB / Langer-WKB Correspondence, Källén–Lehmann Bridge & Classical Waveguide Analogs (Track 1)

**Author:** `spectral-theorist`  
**Verification Script:** [`run_track1_spectral.py`](../track1_spectral/run_track1_spectral.py)  
**Deterministic Data:** [`results_track1.json`](../track1_spectral/results_track1.json)  
**Figures (300 DPI):**
- [`fig1_kovacic_susy_potentials.png`](../track1_spectral/figures/fig1_kovacic_susy_potentials.png)
- [`fig2_swkb_langer_weyl_transmission.png`](../track1_spectral/figures/fig2_swkb_langer_weyl_transmission.png)
- [`fig3_kallen_lehmann_newton_crossover.png`](../track1_spectral/figures/fig3_kallen_lehmann_newton_crossover.png)
- [`fig4_waveguide_ray_caustic_vs_fullwave.png`](../track1_spectral/figures/fig4_waveguide_ray_caustic_vs_fullwave.png)

> **Structured-Thinking & Tooling Transparency Note:**  
> Governance specifies calling `call_mcp_tool` with `ServerName="sequential-thinking"`, `ToolName="sequentialthinking"` (the active Clear Thought / structured-thinking MCP tool) at each major derivation, sanity check, and paper-structuring milestone. That `sequential-thinking` MCP server ran at the coordinator level, while in this worker's tool runtime `call_mcp_tool` is not exposed in the declared toolset. Accordingly, no fabricated MCP call is claimed; instead, every sequential reasoning milestone, algebraic cross-check, sign-error catch, and falsification check is documented explicitly inline below and verified deterministically via SymPy (`1.14.0`), mpmath (`1.3.0`), and SciPy (`1.16.2`).

---

## Read-Only Anchor Provenance

All derivations build strictly without modifying any tracked corpus files on:
- Series M2-I ([`paper_m2_1_5d_kovacic_inverse_braneworlds/main.tex`](../../papers/paper_m2_1_5d_kovacic_inverse_braneworlds/main.tex)) and [`InverseKovacicAndCurvedBraneworlds.lean`](../../lean/WekkSut/InverseKovacicAndCurvedBraneworlds.lean)
- Series M2-II ([`paper4_universal_kk_graviton_spectra/main.tex`](../../papers/paper4_universal_kk_graviton_spectra/main.tex)) and [`CurvedBraneworldPerturbations.lean`](../../lean/WekkSut/CurvedBraneworldPerturbations.lean)
- $\chi_0$-hub pure-tension $\delta$-brane junction data (`GU_WELL_SOURCE.md` (`math/GU_WELL_SOURCE.md`) and `GU_RM1B_JUNCTIONS.md` (`math/GU_RM1B_JUNCTIONS.md`))
- WEKK-SUT $3.40\,\mathrm{meV}$ ($58.0\,\mu\mathrm{m}$, $S=1$, $\alpha_{\mathrm{Yuk}} = 1/4$) benchmark ([`paper14_submm_dark_matter_casimir_35um/main.tex`](../../papers/paper14_submm_dark_matter_casimir_35um/main.tex))

---

## Milestone 1 (B1.1): Kovacic-to-SUSY-QM Isomorphism & $\chi_0$-Hub $\delta$-Brane Classification

### Reasoning & Derivation Chain
1. **Background Kovacic Factorization in $\chi$-Space:**  
   For any non-ghost running coupling $W(\chi) := 3\omega(\chi) + 4 > 0$, the curved-slice Riccati equation $w'(\chi) = 3w^2 + R_1[W]w + R_0[W]$ transforms via $w = -z_{\mathrm{Ric}}'/(3z_{\mathrm{Ric}})$ and $z_{\mathrm{Ric}} = \zeta(\chi)\chi^{1/2}W(\chi)^{1/4}$ into $\zeta''(\chi) = \omega_{\mathrm{K}}[W](\chi)\zeta(\chi)$, with exact factorization:
   $$\omega_{\mathrm{K}}[W](\chi) = \tilde{\omega}_\pm(\chi)^2 + \tilde{\omega}_\pm'(\chi), \qquad \tilde{\omega}_\pm(\chi) = A_{\mathrm{K}}(\chi) \pm \sqrt{B_{\mathrm{K}}(\chi)},$$
   $$A_{\mathrm{K}}(\chi) = \frac{1}{2\chi} - \frac{W'(\chi)}{4W(\chi)}, \qquad B_{\mathrm{K}}(\chi) = \frac{W(\chi)}{4\chi^2}, \qquad 2A_{\mathrm{K}} + \frac{B_{\mathrm{K}}'}{2B_{\mathrm{K}}} = 0.$$
   Introducing canonical phase $d\Theta/d\chi = \sqrt{B_{\mathrm{K}}(\chi)} = \frac{\sqrt{W(\chi)}}{2\chi}$ reveals the exact **Schwarzian Liouville identity**:
   $$\omega_{\mathrm{K}}[W](\chi) = \bigl(\Theta'(\chi)\bigr)^2 - \frac{1}{2}\{\Theta, \chi\},$$
   mapping the Kovacic equation directly to the constant-potential Helmholtz equation $\tilde{\zeta}''(\Theta) = \tilde{\zeta}(\Theta)$.

2. **Exact Chain-Rule Isomorphism to Conformal-Coordinate Witten SUSY QM:**  
   Let $z \equiv \tau$ ($dz = e^{-\sigma(y)}dy$) be the conformal bulk coordinate and define the physical graviton zero-mode amplitude (5D Einstein-frame square-root warp cube):
   $$A(z) := \chi(z)^{1/2} e^{3\sigma(z)/2} = \sqrt{Z(z)}.$$
   Since the general Kovacic solution $\zeta(\chi) = \chi^{1/2} W^{-1/4}(c_+ e^\Theta + c_- e^{-\Theta})$ has logarithmic derivative $r_{\mathrm{K}}(\chi) := \zeta'(\chi)/\zeta(\chi)$, the Einstein-frame warp cube $Z(\chi) = \chi e^{3\sigma} \propto (c_+ e^\Theta + c_- e^{-\Theta})^{-1}$ satisfies:
   $$\frac{d\ln Z}{d\chi} = A_{\mathrm{K}}(\chi) - r_{\mathrm{K}}(\chi).$$
   Using $\frac{d\chi}{dz} = \frac{C_*}{2 Z \sqrt{B_{\mathrm{K}}(\chi)}}$ (from the conserved Noether current $\mathcal{J}_5 = e^{4\sigma}\chi'\sqrt{W} = C_*$), the Witten SUSY superpotential $W_{\mathrm{SUSY}}(z) := A'(z)/A(z) = Z'(z)/(2Z(z))$ is directly determined by the Kovacic logarithmic derivative:
   $$W_{\mathrm{SUSY}}(z) = \frac{C_*}{4 Z(z)\sqrt{B_{\mathrm{K}}(\chi)}}\bigl(A_{\mathrm{K}}(\chi) - r_{\mathrm{K}}(\chi)\bigr).$$
   Along the two Case-1/Case-2 Kovacic eigenspaces $r_{\mathrm{K}} = \tilde{\omega}_\pm$ (the $\mathrm{Mink}_4$ separatrix $c_- = 0$ or $c_+ = 0$), $A_{\mathrm{K}}$ cancels identically, yielding $W_{\mathrm{SUSY}}^{(\pm)}(z) = \mp \frac{C_*}{4Z(z)}$; on the positive-$Z$ conformal domain, $Z_+(z) = \frac{C_*}{2}(z_0 - z)$ for $z < z_0$ ($+$ branch, $W_{\mathrm{SUSY}}^{(+)} = -\frac{1}{2(z_0 - z)}$) and $Z_-(z) = \frac{C_*}{2}z$ for $z > 0$ ($-$ branch, $W_{\mathrm{SUSY}}^{(-)} = +\frac{1}{2z}$). In Designer Family~I ($\omega_{\mathrm{I}}(\chi) = -4/3 + 4\chi^2/(3(\chi+\mu)^2)$), $W(\chi) = (2\chi/(\chi+\mu))^2$ is a rational square (Kovacic Case~1) with rational $\tilde{\omega}_+ = \frac{3}{2(\chi+\mu)}$.

3. **Exact Partner Hamiltonians, Shape Invariance & Trichotomy:**  
   With $Q := \partial_z - W_{\mathrm{SUSY}}(z)$ and $Q^\dagger := -\partial_z - W_{\mathrm{SUSY}}(z)$:
   $$H_- \equiv H_{\mathrm{grav}} = Q^\dagger Q = -\partial_z^2 + V_{\mathrm{grav}}(z), \qquad H_+ \equiv H_{\mathrm{rad}} = Q Q^\dagger = -\partial_z^2 + V_{\mathrm{rad}}(z),$$
   $$V_{\mathrm{grav}}(z) = W_{\mathrm{SUSY}}^2 + W_{\mathrm{SUSY}}' = -\frac{1}{4}\left(\frac{Z'}{Z}\right)^2 + \frac{3}{2}\Lambda_4, \qquad V_{\mathrm{rad}}(z) = W_{\mathrm{SUSY}}^2 - W_{\mathrm{SUSY}}' = +\frac{3}{4}\left(\frac{Z'}{Z}\right)^2 - \frac{3}{2}\Lambda_4.$$
   - **$\mathrm{AdS}_4$ ($\Lambda_4 = -\alpha^2/3 < 0$):** $W_{\mathrm{SUSY}} = -a_0\tan(\alpha z)$ at $a_0 = \alpha/2$ obeys **trigonometric Pöschl–Teller I shape invariance**:
     $$V_+(z; a_0) = V_-(z; a_0+\alpha) + (a_0+\alpha)^2 - a_0^2,$$
     generating the discrete Legendre spectrum $m_\ell^2 = \ell(\ell+1)\alpha^2 = 3\ell(\ell+1)|\Lambda_4|$ ($\ell \ge 0$ for graviton, $\ell \ge 1$ for radion, verified symbolically in SymPy through $\ell = 4$ with 0 residual).
   - **$\mathrm{dS}_4$ ($\Lambda_4 = +\alpha^2/3 = 3H^2 > 0$):** $W_{\mathrm{SUSY}} = a_0\coth(\alpha z)$ at $a_0 = \alpha/2 = \frac{3}{2}H$ obeys **hyperbolic Pöschl–Teller II shape invariance**:
     $$V_+(z; a_0) = V_-(z; a_0+\alpha) + a_0^2 - (a_0+\alpha)^2,$$
     *(Sanity-check catch: SymPy caught that the constant shift carries a minus sign relative to $\mathrm{AdS}_4$ because $\coth^2 = 1 + \operatorname{csch}^2$ vs $\tan^2 = \sec^2 - 1$.)* Since $A(z) \sim e^{3Hz/2} \notin L^2(0,\infty)$, SUSY supports no discrete bound state and the continuum begins at the Garriga–Sasaki threshold $m_{\mathrm{gap}}^2 = \frac{9}{4}H^2 > 2H^2$ (strictly above the Higuchi bound).
   - **Reflectionless Pöschl–Teller Band:** Smoothing the kink via $W_{\mathrm{PT}}(z) = -\nu\alpha\tanh(\alpha z)$ gives $V_-(z) = \nu^2\alpha^2 - \nu(\nu+1)\alpha^2\operatorname{sech}^2(\alpha z)$, satisfying $V_+(z;\nu) = V_-(z;\nu-1) + \alpha^2(2\nu-1)$ and becoming reflectionless ($|T(E)|^2 \equiv 1$) whenever $\nu \in \mathbb{Z}_{\ge 1}$.

4. **$\chi_0$-Hub Positive-Tension $\delta$-Brane Junction Law:**  
   Because $W_{\mathrm{SUSY}}(z) = \frac{e^\sigma J(y)}{2\chi}$ where $J(y) := 3\chi\sigma' + \chi'$ and the Israel + scalar junction yields $T_b = -[J]/\kappa_5^2$ (`GU_WELL_SOURCE.md`), the superpotential jump across any $\delta$-brane is:
   $$[W_{\mathrm{SUSY}}]_{z_b} = -\frac{\kappa_5^2 e^{\sigma_b}}{2\chi_b} T_b =: -\gamma_0.$$
   For a positive-tension $\chi_0$-hub $\mathbb{Z}_2$ mirror brane ($\omega(\chi_0)=0$, $F_+$ extremum with $[\sigma']=0$ yet scalar kink $[\chi'] = -\kappa_5^2 T_b < 0$), $V_{\mathrm{grav}}(z)$ acquires an attractive $-\gamma_0\delta(z)$ well supporting a localized $m_0^2 = 0$ graviton, while $V_{\mathrm{rad}}(z)$ acquires a repulsive $+\gamma_0\delta(z)$ barrier.

**SymPy Verification Summary:** All 13 algebraic/differential identities in `prove_b1_1_symbolic()` pass with exact `0` residual.

---

## Milestone 2 (B1.2): SWKB, Langer-WKB, Weyl Law, Transmission & Källén–Lehmann Bridge

1. **Exactness of SWKB & Langer-WKB on $\mathrm{AdS}_4$:**  
   - **SWKB:** Integrating $\int_{-z_t}^{z_t}\sqrt{E - a_0^2\tan^2(\alpha z)}\,dz = \frac{\pi}{\alpha}(\sqrt{E + a_0^2} - a_0)$ (verified to $5.35\times 10^{-51}$ in 50-digit `mpmath`) and setting $I_{\mathrm{SWKB}} = n\pi\hbar_{\mathrm{eff}}$ at $a_0 = \alpha/2$, $\hbar_{\mathrm{eff}} = 1$ gives $m_n^2 = n(n+1)\alpha^2$ **exactly** for all $n \ge 0$.
   - **Langer-WKB vs. Naive WKB:** Because $V_{\mathrm{grav}}$ and $V_{\mathrm{rad}}$ behave as $-\frac{1}{4x^2}$ and $+\frac{3}{4x^2}$ near $x = \frac{\pi}{2\alpha} - |z| \to 0^+$, naive WKB has no real turning points on $V_{\mathrm{grav}}$ and systematically underpredicts $V_{\mathrm{rad}}$ ($1.616$ vs $2.0$ at $\ell=1$; $54.008$ vs $56.0$ at $\ell=7$). Applying the Langer shift $+\frac{1}{4x^2}$ restores exactness for BOTH graviton ($m_\ell^2 = \ell(\ell+1)\alpha^2$) and radion ($\ell \ge 1$).
2. **Broken Shape-Invariance Benchmark ($\chi_0$-Hub $\delta$-Brane on $\mathrm{AdS}_4$, $z_0 = 0.45$, $\gamma_0 = 0.9661\alpha$):**  
   Comparing the exact even-parity Legendre roots ($P_\nu'(\sin z_0) = 0$: $m_{2k}^2/\alpha^2 = 0, 11.7107, 39.2044, 82.4156, \dots$) against standard even-parity SWKB ($n = 2k$: $0, 11.9177, 39.4171, 82.6297, \dots$) and Langer-WKB ($0, 11.9350, 39.4338, 82.6463, \dots$) confirms that the $\delta$-kink breaks exact SWKB finiteness by an $O(1)$ offset ($\approx +0.21\alpha^2$, falling from $1.77\%$ relative error at $k=1$ to $0.070\%$ at $k=6$).
3. **$\hbar_{\mathrm{eff}} \to 0$ Weyl-Law Recovery:**  
   Counting exact bound states of $-\hbar_{\mathrm{eff}}^2 \psi'' + V_{\mathrm{rad}}(z)\psi = E\psi$ below $E = 25\alpha^2$ from $\hbar_{\mathrm{eff}} = 1.0$ ($N_{\mathrm{exact}} = 4$) down to $\hbar_{\mathrm{eff}} = 0.01$ ($N_{\mathrm{exact}} = 416$, $N_{\mathrm{Weyl}} = 415.891$) yields a relative error dropping cleanly from $3.97\%$ to $2.61\times 10^{-4}$, verifying $O(\hbar_{\mathrm{eff}})$ Weyl-law convergence.
4. **Exact Transmission $|T(E)|^2$ & SUSY Isospectrality:**  
   - Pöschl–Teller $|T(E)|^2 = \frac{\sinh^2(\pi k/\alpha)}{\sinh^2(\pi k/\alpha) + \sin^2(\pi\nu)}$ (confirmed against 4th-order RK scattering ODE integration across $\nu \in \{1.0, 1.5, 2.0\}$ to $< 2.3\times 10^{-8}$; note $\sin^2(\pi\nu)$, not $\cos^2(\pi\nu)$!) equals $1$ identically for $\nu \in \mathbb{Z}_{\ge 1}$.
   - Thin $\chi_0$-hub $\delta$-well $\mp\gamma_0\delta(z)$ has $|T_-(E)|^2 = |T_+(E)|^2 = \frac{4k^2}{4k^2+\gamma_0^2} < 1$ identically across both SUSY partners.
5. **Källén–Lehmann Spectral Bridge to Short-Range Gravity:**  
   - On the $\mathrm{AdS}_4$ Janus throat ($z=0$), the even-mode spectral sum $\Delta_{\mathrm{KK}}(r) = \sum_{k=1}^\infty (4k+1)[P_{2k}(0)]^2 e^{-\alpha\sqrt{2k(2k+1)}\,r}$ interpolates cleanly between the IR Yukawa gap $\frac{5}{4}e^{-\sqrt{6}\alpha r}$ ($\Delta_{\mathrm{KK}}(5/\alpha) = 5.997\times 10^{-6}$) and the UV 5D Newtonian crossover $\frac{2}{\pi\alpha r}$ ($\Delta_{\mathrm{KK}}(0.02/\alpha) = 30.854$ vs $31.831$, recovering $V(r) \propto 1/r^2$ at $\alpha r \ll 1$).
   - For the WEKK-SUT massive scalar pole ($m_\psi = 3.40\,\mathrm{meV}$, $\ell = \hbar c/m_\psi = 58.04\,\mu\mathrm{m}$, $S=1$), $\rho_\psi(m^2) = \alpha_{\mathrm{Yuk}}\delta(m^2 - m_\psi^2)$ yields $\alpha_{\mathrm{Yuk}} = 1/(3+S) = 1/4$ probed at the $35\,\mu\mathrm{m}$ torsion-balance gap.

---

## Milestone 3 (B1.3): Graded-Index Photonic & Acoustic Waveguide Analog

1. **Exact Refractive-Index & Acoustic-Impedance Isomorphisms:**  
   - **Photonic GRIN Map:** Monochromatic TE propagation $-\psi''(z) + k_0^2(1 - n_{\mathrm{eff}}^2(z))\psi = (k_0^2 - \beta^2)\psi$ maps identically to $H_{\mathrm{grav}}\psi = m^2\psi$ via:
     $$n_{\mathrm{eff}}^2(z) := \frac{n(z)^2}{n_0^2} = 1 - \frac{V_{\mathrm{KK}}(z)}{k_0^2}, \qquad m^2 = k_0^2 - \beta^2.$$
     At telecom $\lambda_0 = 1.55\,\mu\mathrm{m}$ in $\mathrm{SiO}_2$ ($n_0 = 1.444$, $k_0 = 5.8535\,\mu\mathrm{m}^{-1}$), a $d_{\mathrm{core}} = 40\,\mathrm{nm}$ $\mathrm{Si}_3\mathrm{N}_4$ film ($n_{\mathrm{core}} = 1.996$) realizes the $\chi_0$-hub $\delta$-well with $\gamma_0 = k_0^2 d_{\mathrm{core}}[(n_{\mathrm{core}}/n_0)^2 - 1] = 1.248\,\mu\mathrm{m}^{-1}$ and guided fundamental mode $n_{\mathrm{mode}} = 1.45218$; a $\nu=2$ reflectionless $\operatorname{sech}^2(z/w_b)$ GRIN profile ($w_b = 1.50\,\mu\mathrm{m}$, peak $\Delta n = 0.05514$) supports two guided modes ($n_0 = 1.48099$, $n_1 = 1.45334$).
   - **Acoustic Webster Horn Map:** In an air duct ($c_0 = 343\,\mathrm{m/s}$, $\rho_0 = 1.204\,\mathrm{kg/m}^3$) of cross-sectional area $S_{\mathrm{duct}}(z) \propto Z(z)$ (acoustic impedance $Z_{\mathrm{ac}}(z) = \rho_0 c_0 / S_{\mathrm{duct}}(z) \propto Z(z)^{-1}$), Webster's horn equation $-\frac{1}{S_{\mathrm{duct}}}(S_{\mathrm{duct}} p')' = (\omega_{\mathrm{ac}}/c_0)^2 p$ is **identical** to the 5D Sturm–Liouville equation. For a $L = 0.50\,\mathrm{m}$ cosine cavity ($\mathrm{AdS}_4$), resonant frequencies are $f_\ell = 343\sqrt{\ell(\ell+1)}\,\mathrm{Hz}$ ($f_1 = 485.1\,\mathrm{Hz}$, $f_2 = 840.2\,\mathrm{Hz}$); for a $\mathrm{dS}_4$ $\sinh$ flare horn, the Garriga–Sasaki continuum gap $m_{\mathrm{gap}}^2 = \frac{9}{4}H^2$ maps directly to the **classical Webster horn cutoff** $f_{\mathrm{cut}} = 171.5\,\mathrm{Hz}$ (above the $161.7\,\mathrm{Hz}$ Higuchi scale).
2. **Ray-Caustic vs. Full-Wave BPM Comparison:**  
   In a multimode ($\nu = 5$, $w_{\mathrm{grin}} = 4.0\,\mu\mathrm{m}$) GRIN waveguide illuminated by a $w_{\mathrm{beam}} = 6.0\,\mu\mathrm{m}$ collimated Gaussian beam, geometric optics predicts a sharp paraxial caustic at $x_f = 26.86\,\mu\mathrm{m}$, whereas full-wave split-step BPM (norm conserved to $< 6.1\times 10^{-6}$ over $180\,\mu\mathrm{m}$) softens the singularity by spherical-aberration diffraction and shifts the axial intensity peak downstream to $x_w = 40.20\,\mu\mathrm{m}$ ($\Delta x = +13.34\,\mu\mathrm{m}$).

---

## Honest Scope Fences & No-Go Boundaries

1. **No Discrete $\mathrm{dS}_4$ Bound States:** Because $Z_+(z) \propto \sinh(\alpha z)$ diverges exponentially as $z \to \infty$, $\mathrm{dS}_4$ supports no normalizable 4D graviton bound state; all states lie in the $\frac{9}{4}H^2$ continuum.
2. **Naive WKB Failure on Critical $-1/(4x^2)$ Potentials:** Without the Langer $+\frac{1}{4x^2}$ shift (or SWKB superpotential factorization), standard WKB breaks down at the Friedrichs endpoints of $\mathrm{AdS}_4$ braneworlds.
3. **$\mathrm{AdS}_4$ Graviton Photonic Clamping Caveat:** Because $V_{\mathrm{grav}}^{\mathrm{AdS}_4}(z) < 0$ diverges to $-\infty$ at $|z| \to \frac{\pi}{2\alpha}$, a direct photonic $n_{\mathrm{eff}}^2 = 1 - V_{\mathrm{grav}}/k_0^2$ analog requires either shifting the zero-point energy or truncating at reflective cladding walls $|z| \le z_{\max} < \frac{\pi}{2\alpha}$; by contrast, the radion $V_{\mathrm{rad}}^{\mathrm{AdS}_4}$, Pöschl–Teller $\operatorname{sech}^2$, and acoustic Webster cosine cavity $S_{\mathrm{duct}}(z) \propto \cos(\alpha z)$ require no truncation.
