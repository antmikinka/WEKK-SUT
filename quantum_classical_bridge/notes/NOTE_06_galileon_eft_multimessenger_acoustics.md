# Research Note 06: Galileon–Dilaton EFT Positivity, 4-Dataset Multi-Messenger Joint Posteriors, Vainshtein Clock Screening & Emergent Acoustic Shocks (Track 6)

**Author Role:** Cosmological EFT, Multi-Messenger Real-Data & Analog-Gravity Physicist (`galileon-cosmo-physicist`)  
**Owned Stage 1 Artifacts:**
- Pipeline & Modules: [run_track6_galileon_cosmo.py](../track6_galileon_cosmo/run_track6_galileon_cosmo.py), [b61_eft_positivity_vainshtein_cutoff.py](../track6_galileon_cosmo/b61_eft_positivity_vainshtein_cutoff.py), [b62_multimessenger_joint_likelihood.py](../track6_galileon_cosmo/b62_multimessenger_joint_likelihood.py), [b63_acoustic_metric_and_shock.py](../track6_galileon_cosmo/b63_acoustic_metric_and_shock.py)
- Deterministic Output Ledger: [results_track6.json](../track6_galileon_cosmo/results_track6.json)
- 300-DPI Figures: [fig1_b61_bs_vainshtein_cutoff_nogo.png](../track6_galileon_cosmo/figures/fig1_b61_bs_vainshtein_cutoff_nogo.png), [fig2_b62_multimessenger_posteriors.png](../track6_galileon_cosmo/figures/fig2_b62_multimessenger_posteriors.png), [fig3_b62_raw_data_confrontation.png](../track6_galileon_cosmo/figures/fig3_b62_raw_data_confrontation.png), [fig4_b63_acoustic_cones_and_shock.png](../track6_galileon_cosmo/figures/fig4_b63_acoustic_cones_and_shock.png)
- Paper Manuscript Target: `quantum_classical_bridge/papers/paper_q6_galileon_eft_multimessenger_acoustics/`

**Read-Only Anchors Cited (Unmodified):**
- [paper6/main.tex](../../papers/paper6_luminal_galileon_dilaton_cosmology/main.tex), [paper12/main.tex](../../papers/paper12_covariance_gw_tov_mcmc/main.tex)
- [GalileonDilatonCosmology.lean](../../lean/WekkSut/GalileonDilatonCosmology.lean), [RealDataConfrontation.lean](../../lean/WekkSut/RealDataConfrontation.lean)
- [data/MANIFEST.sha256](../../data/MANIFEST.sha256), [real_data_confrontation.py](../../real_life_physics_bridge/real_data_confrontation.py), [NOTE_02](NOTE_02_cusp_quantum_tunneling_crossover.md), [NOTE_03](NOTE_03_qfi_casimir_decoherence_realdata.md)

---

## 0. Tooling Transparency & Structured Sequential-Thinking Chain

> [!NOTE]
> **Tooling Transparency:** The `call_mcp_tool` primitive (`sequential-thinking` / `sequentialthinking`) is **not exposed in this worker agent's declared toolset**. To maintain strict methodological transparency without fabricating MCP tool calls, our structured 8-step sequential-thinking reasoning chain is documented explicitly inline below, with every algebraic identity verified to exact zero residual in `SymPy` and every numerical simulation cross-checked for convergence.

- **Thought 1 (B6.1 — Bellini–Sawicki Stability & ISW-Lock Manifold):**  
  Translating the Einstein-frame luminal cubic Galileon–dilaton Lagrangian $\mathcal{L}_{\mathrm{EF}} = \frac{M_{\mathrm{Pl}}^2}{2}\tilde{R} - \frac{1}{2}c_2(\tilde\partial\psi)^2 - g_3(\tilde\partial\psi)^2\tilde\Box\psi - \frac{\kappa}{4}\varphi\tilde{F}^2$ ($g_3 = \Lambda_3^{-3}$) into Bellini–Sawicki functions gives $\alpha_T = \alpha_M = 0$, $\alpha_B = x_B$, $\alpha_K = x_K + 6x_B$, and Jordan Planck-mass running $\alpha_M^{(J)} = 2\gamma_c = -d\ln\alpha_{\mathrm{EM}}/d\ln a$. Solving the unitary-gauge $(00)$ and $(0i)$ constraints yields $D = x_K + 6x_B + \frac{3}{2}x_B^2 > 0$, while $\epsilon_H = -\dot{H}/H^2$ cancels identically in $B_{\mathrm{grad}} = x_K + 4x_B - \frac{1}{2}x_B^2 + 2x_B\frac{\ddot\psi}{H\dot\psi}$. On the braided Vainshtein attractor ($x_K = 0, \ddot\psi = 0$), $0 < c_s^2 = \frac{8-x_B}{12+3x_B} < \frac{2}{3} < 1$ for all $x_B \in (0, 8)$, curing the superluminal $c_s^2 \to 4/3$ uncoupled tracker. Solving the $2\times 2$ quasistatic Poisson–Cramer system ($\det = 2 B_{\mathrm{grad}}$) exposes exact scalar decoupling ($\mu = \Sigma = 1$) along the **ISW-lock manifold** $\alpha_B + 2\gamma_c = 0$ and positive-ISW reinforcement ($\Sigma < 1$) for opposite-sign braiding.
- **Thought 2 (B6.1 — 4D Second Variation, Dressed-Loop Cutoff & Macroscopic EFT No-Go):**  
  Linearizing the full 4D static spherical Galileon EOM $\delta\mathcal{L}/\delta\phi = 0$ around $\psi_0(r)$ via SymPy yields exact directional kinetic normalizations $Z_r = 1 + 4g_3\psi_0'/r$, $Z_t = 1 + 4g_3\psi_0'/r + 2g_3\psi_0''$, and $Z_\Omega = 1 + 2g_3(\psi_0'/r + \psi_0'')$. Deep inside $r \ll r_V$ ($\psi_0' \propto r^{-1/2}$), $Z_r \simeq 4g_3\psi_0'/r$, $Z_t \simeq 3g_3\psi_0'/r$, and $Z_\Omega \simeq g_3\psi_0'/r$, giving $c_{s,r}^2 \to 4/3$ (static radial superluminality caveat!), $c_{s,\Omega}^2 \to 1/3$, and canonical fluctuation rescaling $\delta\psi = Z^{-1/2}\hat{\delta\psi}$ that dresses the quantum loop cutoff to $\Lambda_{\mathrm{eff}}(r) = Z(r)^{1/2}\Lambda_3 \propto (r_V/r)^{3/4}\Lambda_3$. Because $r_V \propto \Lambda_3^{-1}$, inside $r_V$ the dressed cutoff scales only as $\Lambda_{\mathrm{eff}} \propto \Lambda_3^{1/4}$ (`d ln Lambda_eff / d ln Lambda_3 = 1/4`, SymPy residual `0`), whereas outside $r_V$ it drops linearly with $\Lambda_3$. Enforcing $\Lambda_3 < 3\times 10^{-4}\Lambda_3^{\mathrm{DE}}$ ($>3333\times$ drop) from LLR ($\delta\dot\varpi = \frac{3}{32}H_0$) and ESPRESSO quasars drives the unscreened cosmological cutoff to $\Lambda_3^{-1} \gtrsim 3.8\times 10^9\,\mathrm{m}$ ($5.40\times 10^9\,\mathrm{m}$ in the universal window) and even Earth's Vainshtein-dressed cutoff down to $\Lambda_{\mathrm{eff}}(R_\oplus) = 0.855\,\mu\mathrm{eV}$ ($\ell = 23.1\,\mathrm{cm}$)—a macroscopic EFT breakdown window compounded by zero forward $s^2$ coefficient $c_2^{\mathrm{UV}} = 0$ in pure cubic Galileons relative to Adams *et al.* (2006) dispersion positivity.
- **Thought 3 (B6.2 — Read-Only 4-Dataset SHA-256 Ingestion & Braided Friedmann Likelihood):**  
  Verifying `data/MANIFEST.sha256` (`9/9 OK`: 5 raw-byte, 4 LF-normalized) and ingesting unmodified `desi_dr2/` ($13\times 13$ Cholesky covariance, $\ln\det C = -37.550$), `gw170817/` ($3{,}952$ samples, $\tilde\Lambda_{90} = 591.2$, $c_T$ bound $6.93\times 10^{-16}$), `nanograv15/` (30-bin KDE max norm err $1.97\times 10^{-3}$, 14-bin MLE $\log_{10}A = -14.124, \gamma = 3.129$), and `eotwash/` (87 points, $\chi^2_{\mathrm{null}} = 85.5282$), we combine them with LLR ($\sigma = 5\times 10^{-13}\,\mathrm{rad/yr}$) and ESPRESSO HE 0515--4414 ($\Delta\alpha/\alpha_{\mathrm{obs}} = 1.3\times 10^{-6}, \sigma = 1.360\times 10^{-6}$ at $z=1.1508$). On DESI DR2 alone, the braided background energy $\Omega_\psi(z) = \frac{1}{2}x_B E(z)$ shifts $\chi^2$ smoothly by $< 0.7$ for $x_B \le 0.4$.
- **Thought 4 (B6.2 — MCMC Degeneracy Reparameterization & Split-$\hat{R} < 1.01$):**  
  *Algorithmic catch during initial MCMC test:* naive sampling in $(\log_{10} q, \log_{10}(3+S))$ suffered slow random-walk diffusion along the flat likelihood plateau ($u_{\mathrm{deg}} = \log_{10} q - \frac{1}{2}\log_{10}(3+S) \lesssim -3.5$), stalling at $\max\hat{R} = 1.16$. Reparameterizing into the exact LLR/ESPRESSO degeneracy-aligned coordinates $(u_{\mathrm{deg}}, \log_{10}(3+S))$ with unit Jacobian and 2-block Metropolis-within-Gibbs (4 chains $\times 2{,}000$ kept, $8{,}000$ total draws) achieves $\max\hat{R} = 1.00911 < 1.01$ across all 5 monitored coordinates.
- **Thought 5 (B6.2 — Chaining Q3's $^{229}\mathrm{Th}/^{87}\mathrm{Sr}$ QFI & Babichev Clock Screening):**  
  Chaining Q3's $^{229}\mathrm{Th}$ SSS QFI ($K_{\mathrm{Th}} = 5900, \gamma_\phi = 0.25\,\mathrm{s}^{-1}, \xi_0^2 = 0.05$) with Babichev–Deffayet–Esposito-Farèse Earth screening $\mathrm{SCR} = (1+u(R_\oplus))^{-1}$ shows $\mathrm{SCR}_{\mathrm{DE}} = 9.14\times 10^{-16} \ll 10^{-8}$ and $\mathrm{SCR}_{\mathrm{viable}} = 2.74\times 10^{-21} \ll 10^{-8}$. Local linear drift at $S=1$ drops to $9.81\times 10^{-32}\,\mathrm{yr}^{-1}$ (passing Filzinger *et al.* 2023 PTB by $>10^{12}\times$), and local fluctuation QFI is suppressed by $Z_t(R_\oplus)^{-1} \sim 1.83\times 10^{-21}$, blinding local $^{229}\mathrm{Th}/^{87}\mathrm{Sr}$ clocks to bare $S=1$ couplings for $m_\phi \ge 10^{-16}\,\mathrm{eV}$ while leaving unscreened high-$z$ ESPRESSO quasars ($\mathrm{SCR}=1$) as the decisive probe.
- **Thought 6 (B6.3 — Emergent Acoustic Metric $G_{\mathrm{eff}}^{\mu\nu}$ & No-CTC Global Time Theorem):**  
  Constructing $G^{\mathrm{eff}}_{\mu\nu} = \Omega_{\mathrm{ac}}[g_{\mu\nu} + (1 - c_s^2)u_\mu u_\nu]$ and $G_{\mathrm{eff}}^{\mu\nu} = \Omega_{\mathrm{ac}}^{-1}[g^{\mu\nu} + (1 - c_s^{-2})u^\mu u^\nu]$ for arbitrary 3D inhomogeneous flow $\mathbf{v}$, SymPy verifies exact inverse contraction, $\det G^{\mathrm{eff}} = -\Omega_{\mathrm{ac}}^4 c_s^2 < 0$, Painlevé–Gullstrand metric form, strict acoustic-cone embedding $g_{\mu\nu} k^\mu k^\nu = -(1 - c_s^2)(u_\mu k^\mu)^2 < 0$ for $0 < c_s^2 < 2/3 < 1$, and $G_{\mathrm{eff}}^{\mu\nu}\partial_\mu\psi_0\partial_\nu\psi_0 = -2X/(\Omega_{\mathrm{ac}}c_s^2) < 0$, proving $\psi_0$ is a global acoustic time function with zero CTCs on the braided branch.
- **Thought 7 (B6.3 — Nonlinear Spherical Burgers Steepening & Numerical Flux Fix):**  
  Differentiating $c_s(x_B(\dot\psi))$ yields $\Gamma_{\mathrm{NL}}(x_B) = -6x_B / [(4+x_B)^2 c_{s0}] < 0$ and analytical spherical shock time $t_{\mathrm{shock}}^{\mathrm{sph}} = (r_0/c_{s0})[\exp(c_{s0} t_{\mathrm{shock}}^{\mathrm{planar}}/r_0) - 1]$. *Numerical PDE catches:* (i) setting $V = -U/c_0$ initialized an *incoming* wave toward $r \to 0$ (amplifying $u=U/r$!), corrected to outgoing $V = +U/c_0$; (ii) omitting $c_0^2$ in the quadratic flux $F_1(V)$ shifted $\lambda_+$ by $1/c_0$, corrected to $F_1(V) = c_0^2 V + c_0^2 \Gamma_{\mathrm{NL}} V^2/r^{\mathrm{geom}}$. With MC TVD reconstruction, the $N_r = 400 \to 800 \to 1600$ grid sequence converges cleanly to $t_{\mathrm{shock}}^{\mathrm{sph}} = 9.4326$ ($4.22\%$ relative error at $N_r = 1600$, $8.53\times$ slope amplification, $\max c_s = 0.7072 < 1$).
- **Thought 8 (Epistemic Scope Fence):**  
  Clearly separate verified mathematical theorems (Tier A) and real-data joint bounds (Tier B) from genuine physical caveats: (1) static radial Vainshtein perturbations still show $c_{s,r}^2 = 4/3$ deep inside $r_V$; (2) the low-$\Lambda_3$ survival window pays a genuine $>3333\times$ EFT strong-coupling penalty; and (3) cosmological shocks do not form within a Hubble time in the viable window ($x_B \lesssim 10^{-6} \implies H_0 t_{\mathrm{shock}} > 4\times 10^4$).

---

## 1. B6.1: Bellini–Sawicki Stability, Dressed-Loop Cutoff & Macroscopic EFT No-Go

All **33/33** symbolic identities in [`b61_eft_positivity_vainshtein_cutoff.py`](../track6_galileon_cosmo/b61_eft_positivity_vainshtein_cutoff.py) verify to exact `0` residual in `SymPy`:
- **Bellini–Sawicki & ISW-Lock Manifold:** $D = x_K + 6x_B + \frac{3}{2}x_B^2 > 0$, exact $\epsilon_H$ cancellation in $B_{\mathrm{grad}}$, braided attractor $0 < c_s^2 = \frac{8-x_B}{12+3x_B} < \frac{2}{3} < 1$ (vs. uncoupled EdS tracker $c_s^2 \to 4/3 > 1$), quasistatic $(\mu, \Sigma, \eta)$ with exact ISW-lock $\alpha_B + 2\gamma_c = 0 \iff \mu = \Sigma = 1$, and braided ray $\mu-1 = 2x_B, \Sigma-1 = x_B/2$.
- **Exact Static Vainshtein Renormalization & Dressed Loop Cutoff:** From 4D second variation around $\psi_0(r)$:
  $$Z_r = 1 + 4g_3\frac{\psi_0'}{r}, \qquad Z_t = 1 + 4g_3\frac{\psi_0'}{r} + 2g_3\psi_0'', \qquad Z_\Omega = 1 + 2g_3\left(\frac{\psi_0'}{r} + \psi_0''\right).$$
  Deep inside $r \ll r_V$: $Z_r/Z_t \to 4/3$, $Z_\Omega/Z_t \to 1/3$, and $\Lambda_{\mathrm{eff}}(r) = Z_t(r)^{1/2}\Lambda_3 \propto (r_V/r)^{3/4}\Lambda_3 \propto \Lambda_3^{1/4}$.
- **Quantitative EFT Breakdown Table ($S = 1$, $H_0 = 70\,\mathrm{km/s/Mpc} \implies \Lambda_3^{\mathrm{DE}} = 1.758\times 10^{-13}\,\mathrm{eV}$):**

| Environment ($r$) | $\Lambda_{\mathrm{eff}}(\Lambda_3^{\mathrm{DE}})$ [eV] | Length $\ell_{\mathrm{eff}}(\Lambda_3^{\mathrm{DE}})$ | $\Lambda_{\mathrm{eff}}(\Lambda_3^{\mathrm{univ}})$ [eV] ($q=2.08\times 10^{-4}$) | Length $\ell_{\mathrm{eff}}(\Lambda_3^{\mathrm{univ}})$ | Suppression Factor |
|---|---|---|---|---|---|
| Earth Surface ($R_\oplus = 6.371\times 10^6\,\mathrm{m}$) | $7.122\times 10^{-6}$ | $2.77\,\mathrm{cm}$ | $8.553\times 10^{-7}$ | $23.07\,\mathrm{cm}$ | $0.1201 = q^{1/4}$ |
| Moon Orbit ($3.844\times 10^8\,\mathrm{m}$) | $3.290\times 10^{-7}$ | $60.0\,\mathrm{cm}$ | $3.951\times 10^{-8}$ | $4.99\,\mathrm{m}$ | $0.1201 = q^{1/4}$ |
| Solar $1\,\mathrm{AU}$ ($1.496\times 10^{11}\,\mathrm{m}$) | $9.019\times 10^{-8}$ | $2.19\,\mathrm{m}$ | $1.083\times 10^{-8}$ | $18.22\,\mathrm{m}$ | $0.1201 = q^{1/4}$ |
| Cosmological Void ($10\,\mathrm{Mpc}$) | $1.758\times 10^{-13}$ | $1{,}123\,\mathrm{km}$ | $3.656\times 10^{-17}$ | $5.40\times 10^9\,\mathrm{m}$ | $2.08\times 10^{-4} = q$ |

*Figure 1:* [`fig1_b61_bs_vainshtein_cutoff_nogo.png`](../track6_galileon_cosmo/figures/fig1_b61_bs_vainshtein_cutoff_nogo.png)

---

## 2. B6.2: 4-Dataset SHA-256 Joint Posteriors & Chained $^{229}\mathrm{Th}/^{87}\mathrm{Sr}$ Clock Screening

- **Manifest & Raw Data Verification:** `9/9 OK` in [`data/MANIFEST.sha256`](../../data/MANIFEST.sha256) (`5` raw-byte, `4` LF-normalized).
  - **DESI DR2 (13 BAO observables, $\ln\det C = -37.550$):** $\Lambda\mathrm{CDM}$ best fit $\Omega_m = 0.29746$, $H_0 r_d = 10153.98\,\mathrm{km/s}$, $\chi^2 = 10.2710 / 11\,\mathrm{dof}$; braided $E(z)$ shifts $\Delta\chi^2 = -0.663$ at $x_B = 0.40$ and $-2.9\times 10^{-6}$ at $x_B = 10^{-6}$.
  - **GW170817 (3,952 samples):** $q$-Jacobian $\tilde{\Lambda}_{90} = 591.2 \le 720$, $|c_T/c - 1| \le 6.93\times 10^{-16}$, Vainshtein NS tidal shift $\delta\Lambda/\Lambda = 3.10\times 10^{-22}$ ($\alpha_T = 0 \implies \chi^2_{\mathrm{GW}} = 0$).
  - **NANOGrav 15-yr (30 KDE bins):** max norm error $1.97\times 10^{-3}$; 14-bin MLE $\log_{10}A_{\mathrm{GWB}} = -14.124, \gamma_{\mathrm{GW}} = 3.129$ ($\alpha_M = 0$ luminal tensor propagation).
  - **Eöt-Wash (87 points):** $\chi^2_{\mathrm{null}} = 85.5282/87$ ($\chi^2/\mathrm{dof} = 0.9831$); unscreened $c_3 = 0, S=1$ excluded at $\chi^2 = 2.257\times 10^7$, while Vainshtein screening restores $\Delta\chi^2 < 10^{-12}$.
- **Sequential Exclusion Cascade ($S = 1$) & 4-Chain MCMC ($N_{\mathrm{kept}} = 8{,}000$, $\max\hat{R} = 1.00911 < 1.01$):**
  - **4-Dataset Baseline:** $q_{95} = 0.419$ ($\Lambda_3 < 7.36\times 10^{-14}\,\mathrm{eV}$).
  - **+ LLR ($\sigma = 5\times 10^{-13}\,\mathrm{rad/yr}$, $6.71\times$ excl. at $\Lambda_3^{\mathrm{DE}}$):** $q_{95} = 0.0890$.
  - **+ ESPRESSO HE 0515--4414 ($z=1.1508$):** $q_{95} = 4.234\times 10^{-4}$ ($\Lambda_3 < 7.44\times 10^{-17}\,\mathrm{eV}$, $x_{B,95} = 7.050\times 10^{-7}$ at $S=1$; $\Delta\chi^2 = 2.22\times 10^{10}$ against $\Lambda_3 = \Lambda_3^{\mathrm{DE}}$).
  - **Marginalized 4-Chain MCMC ($S \in [1, 10^4]$):** $\Omega_m = 0.2968 \pm 0.0088$, $H_0 r_d = 10160.3 \pm 74.5\,\mathrm{km/s}$, $q_{68} = 2.21\times 10^{-4}$, $q_{95} = 5.09\times 10^{-3}$, $x_{B,95} = 7.37\times 10^{-7}$.
- **Chaining Q3 $^{229}\mathrm{Th}/^{87}\mathrm{Sr}$ QFI + Babichev Clock Screening ($\mathrm{SCR} \le 10^{-8}$):**
  - At $\Lambda_3^{\mathrm{DE}}$ ($S=1$): $\mathrm{SCR}_\oplus = 9.14\times 10^{-16} \ll 10^{-8}$, $\dot\alpha/\alpha = 3.27\times 10^{-26}\,\mathrm{yr}^{-1}$ (passing PTB $6.8\times 10^{-19}\,\mathrm{yr}^{-1}$).
  - At viable $q = 2.08\times 10^{-4}$ ($S=1$): $\mathrm{SCR}_\oplus = 2.74\times 10^{-21} \ll 10^{-8}$, $Z_t(R_\oplus) = 5.47\times 10^{20}$, degrading Q3's $^{229}\mathrm{Th}$ $5\sigma$ reach from $|d_e|_{5\sigma}^{\mathrm{SSS}} = 8.49\times 10^{-11}$ ($10^{-16}\,\mathrm{eV}$) and $1.14\times 10^{-8}$ ($10^{-14}\,\mathrm{eV}$) to bare $|d_e|_{5\sigma}^{\mathrm{screened}} = 1.62$ and $217.8$ ($>1$), shielding $S=1$ locally while ESPRESSO remains unscreened.

*Figures 2 & 3:* [`fig2_b62_multimessenger_posteriors.png`](../track6_galileon_cosmo/figures/fig2_b62_multimessenger_posteriors.png), [`fig3_b62_raw_data_confrontation.png`](../track6_galileon_cosmo/figures/fig3_b62_raw_data_confrontation.png)

---

## 3. B6.3: Emergent Acoustic Metric $G_{\mathrm{eff}}^{\mu\nu}$, No-CTC Causality & Spherical Shock Formation

All **13/13** symbolic identities in [`b63_acoustic_metric_and_shock.py`](../track6_galileon_cosmo/b63_acoustic_metric_and_shock.py) verify to exact `0` residual in `SymPy`:
- **Emergent Acoustic Geometry:** $G^{\mathrm{eff}}_{\mu\nu} = \Omega_{\mathrm{ac}}[g_{\mu\nu} + (1 - c_s^2)u_\mu u_\nu]$, $G_{\mathrm{eff}}^{\mu\nu} = \Omega_{\mathrm{ac}}^{-1}[g^{\mu\nu} + (1 - c_s^{-2})u^\mu u^\nu]$, $\det G^{\mathrm{eff}} = -\Omega_{\mathrm{ac}}^4 c_s^2 < 0$, and exact Painlevé–Gullstrand horizon at $|\mathbf{v}| = c_s$.
- **Subluminal Causality & No-CTC Theorem:** Every $G^{\mathrm{eff}}$-null ray obeys $g_{\mu\nu}k^\mu k^\nu = -(1-c_s^2)(u\cdot k)^2 < 0$ for $0 < c_s^2 < 2/3 < 1$, and $G_{\mathrm{eff}}^{\mu\nu}\partial_\mu\psi_0\partial_\nu\psi_0 = -2X/(\Omega_{\mathrm{ac}}c_s^2) < 0$ guarantees $\psi_0$ is a global acoustic time function (zero CTCs).
- **Nonlinear Spherical Burgers Steepening & Grid Convergence ($x_B = 1.0, c_{s0} = 0.6831, \Gamma_{\mathrm{NL}} = -0.3514, r_0 = 12.0, k = \pi, \tilde{u}_0 = 0.12$):**
  - Exact analytical times: $t_{\mathrm{shock}}^{\mathrm{planar}} = 7.5502$, $t_{\mathrm{shock}}^{\mathrm{sph}} = 9.4326$ ($1.249\times$ geometric delay).
  - Numerical MUSCL-KT convergence: $N_r = 400$ ($2.29\times$ amp), $N_r = 800$ ($t_{\mathrm{num}} = 10.884$, $15.4\%$ err, $4.39\times$ amp), $N_r = 1600$ ($t_{\mathrm{num}} = 9.830$, **$4.22\%$ err**, $8.53\times$ amp, $\max c_s = 0.7072 < 1$).

*Figure 4:* [`fig4_b63_acoustic_cones_and_shock.png`](../track6_galileon_cosmo/figures/fig4_b63_acoustic_cones_and_shock.png)
