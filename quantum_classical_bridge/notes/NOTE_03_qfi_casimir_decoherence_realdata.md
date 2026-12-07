# Research Note 03: Quantum Fisher Information, Lifshitz–Matsubara Crossover, Nanosphere Decoherence & Real-Data Confrontation (Track 3)

**Author Role:** Open Quantum Systems & Empirical Metrology Physicist (`quantum-metrologist`)  
**Owned Artifacts:**
- Pipeline & Scripts: [run_track3_all.py](../track3_metrology/run_track3_all.py), [b3_1_qfi_uldm.py](../track3_metrology/b3_1_qfi_uldm.py), [b3_2_lifshitz_eotwash.py](../track3_metrology/b3_2_lifshitz_eotwash.py), [b3_3_nanosphere_decoherence.py](../track3_metrology/b3_3_nanosphere_decoherence.py)
- Deterministic Output Ledger: [results_track3.json](../track3_metrology/results_track3.json)
- 300-DPI Figures: [fig1_b31_qfi_entanglement_ceiling.png](../track3_metrology/fig1_b31_qfi_entanglement_ceiling.png), [fig2_b32_lifshitz_phase_boundary.png](../track3_metrology/fig2_b32_lifshitz_phase_boundary.png), [fig3_b32_eotwash_realdata_bounds.png](../track3_metrology/fig3_b32_eotwash_realdata_bounds.png), [fig4_b33_nanosphere_decoherence.png](../track3_metrology/fig4_b33_nanosphere_decoherence.png)
- Paper Manuscript Target: `quantum_classical_bridge/papers/paper_q3_quantum_metrology_casimir_gravity/`

**Read-Only Anchors Cited (Unmodified):**
- [paper13/main.tex](../../papers/paper13_pre_registered_discovery_protocols/main.tex), [paper14/main.tex](../../papers/paper14_submm_dark_matter_casimir_35um/main.tex)
- [real_data_confrontation.py](../../real_life_physics_bridge/real_data_confrontation.py), [data/MANIFEST.sha256](../../data/MANIFEST.sha256), [data/eotwash/Data.txt](../../data/eotwash/Data.txt)

---

## 0. Transparent MCP & Structured Sequential-Thinking Log

> [!NOTE]
> **Tooling Transparency:** The swarm worker environment exposes standard file, shell, and board tools (`read_file`, `write_file`, `edit_file`, `run_command`, `read_board`, `post_message`, `swarm_wait`) and does **not** expose `call_mcp_tool` to call the `sequential-thinking` (`sequentialthinking`) Clear Thought MCP server directly. To preserve full methodological traceability without fabricating MCP calls, every derivation milestone, numerical sanity check, and epistemic scope fence below documents its explicit structured sequential-thinking chain (`Thought 1`–`Thought 8`).

- **Thought 1 (B3.1 Formulation — Markovian Dephasing vs. Virial Coherence):**  
  For $N$ two-level clock/interferometer atoms coupled to WEKK-SUT's rigid dilaton $|d_e(S)| = 2/\sqrt{3+S}$, local Markovian dephasing at rate $\gamma_\phi$ damps the off-diagonal $|0\rangle^{\otimes N}\langle 1|^{\otimes N}$ GHZ coherence at $N\gamma_\phi$, collapsing the optimal interrogation time to $T_{\mathrm{opt}}^{\mathrm{GHZ}} = 1/(2N\gamma_\phi)$ and locking the maximum Fisher rate strictly equal to SQL ($R_{\mathrm{GHZ}}^{\max} = R_{\mathrm{SQL}}^{\max} = N\Omega_0^2/(2e\gamma_\phi)$, Huelga *et al.* 1997). By contrast, a Spin-Squeezed State (SSS) with initial Wineland parameter $\xi_0^2 \in (0, 1)$ and contrast $C_0$ obeys $F_{\mathrm{SSS}}(T) = N C_0^2(\Omega_0 T)^2/(e^{2\gamma_\phi T}-1+\xi_0^2)$, whose rate maximum satisfies $(1-x_{\mathrm{opt}})e^{x_{\mathrm{opt}}} = 1-\xi_0^2$ ($x = 2\gamma_\phi T_{\mathrm{opt}}$) and hits the exact Escher–Huelga ceiling $e \approx 2.71828\times$ in QFI rate ($\sqrt{e} \approx 1.649\times$ in $|d_e|$ reach), restoring $\sqrt{N}$ scaling whenever $T$ is unconstrained.
- **Thought 2 (B3.1 Nuance — Capped $T$ & Numerical Precision Catch):**  
  In ULDM searches where $T$ cannot be chosen freely at $1/(2\gamma_\phi)$—either because the oscillation half-period $T_{\mathrm{half}} = 1/(2f_0)$ caps $T$ (e.g., $m_\phi = 10^{-14}\,\mathrm{eV}$, $T_{\mathrm{half}} = 0.207\,\mathrm{s} < 1/(2\gamma_\phi)$) or dead time $T_d$ constrains repetition—$2\gamma_\phi T \ll 1$ leaves squeezing unsaturated ($6.98\times$ QFI gain at $10^{-14}\,\mathrm{eV}$ for $\xi_0^2 = 0.05$). *Numerical catch during verification:* evaluating the Ornstein–Uhlenbeck virial filter $W_{\mathrm{OU}}(x) = \frac{2}{x}(1 - \frac{1-e^{-x}}{x})$ directly in `float64` at $x = T/\tau_{\mathrm{coh}} \sim 2.6\times 10^{-8}$ caused catastrophic cancellation in `m = 1e-16 eV`; switching to the 4-term Taylor series $1 - x/3 + x^2/12 - x^3/60$ for $x < 10^{-4}$ restored exact machine-precision smoothness.
- **Thought 3 (B3.2 Formulation — Lifshitz Matsubara Quadrature Across 3 Decades of $T$):**  
  Across $(d, T) \in [1\,\mu\mathrm{m}, 100\,\mu\mathrm{m}] \times [0.1\,\mathrm{K}, 300\,\mathrm{K}]$, the dimensionless parameter $\tau = d / d_T(T)$ spans $2.74 \times 10^{-4}$ (at $1\,\mu\mathrm{m}, 0.1\,\mathrm{K}$, requiring $n \sim 80{,}000$ Matsubara terms!) up to $82.3$ (at $100\,\mu\mathrm{m}, 300\,\mathrm{K}$). Direct brute-force summation is slow at small $\tau$. Separating $n = 0$ analytically/quadrature-exact and applying 60-term direct sum plus 32-node Gauss–Legendre Euler–Maclaurin continuation on $[60, 22/\tau]$ achieves relative error $3.49 \times 10^{-14}$ at $(1\,\mu\mathrm{m}, 0.1\,\mathrm{K})$ and $7.18 \times 10^{-16}$ at $(35\,\mu\mathrm{m}, 4\,\mathrm{K})$.
- **Thought 4 (B3.2 Phase Boundary & Honest Drude/Plasma Split):**  
  Setting $P_{n=0}(d, T_{\mathrm{qc}}) = P_{n\ge 1}(d, T_{\mathrm{qc}})$ yields universal dimensionless crossover constants $\tau_{\mathrm{qc}}^{\mathrm{Plasma}} = 1.36670$ and $\tau_{\mathrm{qc}}^{\mathrm{Drude}} = 1.87601$ in the $d \gg \delta_p$ limit ($\delta_p = c/\omega_p = 21.926\,\mathrm{nm}$ for $\hbar\omega_p = 9.0\,\mathrm{eV}$). At $d = 35\,\mu\mathrm{m}$, $T_{\mathrm{qc}}^{\mathrm{Plasma}} = 14.21\,\mathrm{K}$ and $T_{\mathrm{qc}}^{\mathrm{Drude}} = 19.45\,\mathrm{K}$: thus $300\,\mathrm{K}$ is $100.00\%$ classical equipartition ($P_{\mathrm{Plasma}}/P_{\mathrm{Drude}} = 1.9963\times$), whereas $4\,\mathrm{K}$ sits firmly in the $n \ge 1$ quantum-vacuum regime ($f_{\mathrm{cl}}^{\mathrm{Plasma}} = 14.24\%$, $f_{\mathrm{cl}}^{\mathrm{Drude}} = 7.72\%$).
- **Thought 5 (B3.2 Real-Data Confrontation & Green's-Theorem MC Stabilization):**  
  Read-only SHA-256 verification confirms `9/9` files in `data/MANIFEST.sha256` (`5` raw byte-exact including `eotwash/Data.txt`, `4` Windows CRLF$\to$LF normalized). Wait: `data/eotwash/Data.txt` has $r_{\min} = 56.67\,\mu\mathrm{m}$ (row 55), not $62.32\,\mu\mathrm{m}$ (row 1). *MC variance catch:* naive 3D pair sampling of the 21-hole Mo ring torque integral had $\sim 50\%$ seed-to-seed variance due to antisymmetric $1/r^3$ near-field cancellation. Applying Green's divergence theorem on the second hole boundary plus exponential importance sampling in $(z_1, z_2)$ stabilizes $\tau_0^{\mathrm{MC}}(58\,\mu\mathrm{m}) = 0.01451\,\mathrm{fN\cdot m}$ and $\alpha_{95}^{\mathrm{MC}}(58\,\mu\mathrm{m}) = 0.9844$, matching `real_data_confrontation.py` (`0.9708`) while reducing variance $>10\times$.
- **Thought 6 (B3.3 Formulation — Nanosphere Decoherence & Free-Fall / Laser-Heating Reality Check):**  
  For a $R = 100\,\mathrm{nm}$ $\mathrm{SiO}_2$ sphere at $d = 35\,\mu\mathrm{m}$, naive gas-limited XHV sensitivity ($\alpha_{95} = 1.85\times 10^{-4}$ for $\Delta x = 1\,\mu\mathrm{m}, \tau_{\mathrm{opt}} = 6.04\,\mathrm{s}$) hides three experimental obstructions: (i) $6.04\,\mathrm{s}$ of free-fall drops $179\,\mathrm{m}$; (ii) optical trapping heats internal temperature $T_{\mathrm{int}} \sim 500\,\mathrm{K}$, exploding $\Gamma_{\mathrm{BB,em}} \propto T_{\mathrm{int}}^6$ to $8.42\times 10^7\,\mathrm{s^{-1}}$ ($\alpha_{95} = 5.91$, losing to torsion balances!); and (iii) Newtonian slab acceleration $a_N = 4.05\times 10^{-9}\,\mathrm{m/s^2}$ ($63\times$ $a_Y$) and Casimir-Polder $a_{\mathrm{CP}} = 1.1\times 10^{-11}\,\mathrm{m/s^2}$ require isoelectronic differential modulation or Faraday shielding.
- **Thought 7 (B3.3 Exact Crossover Conditions):**  
  In the gas-limited regime ($\Delta x \gg \lambda_{\mathrm{th}}$), MWI strictly beats the classical Epstein thermal limit of the *same* sphere by $S_a^{\mathrm{MWI}}/S_a^{\mathrm{cl}} = \frac{3e}{16\pi}(\lambda_{\mathrm{th}}/\Delta x)^2 \ll 1$. Against macroscopic $4\,\mathrm{K}$ torsion balances ($\alpha_{95} \approx 0.0243$ at $58\,\mu\mathrm{m}$), MWI loses whenever $T_{\mathrm{int}} \gtrsim 100\,\mathrm{K}$, at $300\,\mathrm{K}$, or in terrestrial $0.2\,\mathrm{s}$ drops with $\Delta x < 25.1\,\mathrm{nm}$; MWI wins when operated in dark cryogenic XHV ($T_{\mathrm{int}} = T_{\mathrm{env}} = 4\,\mathrm{K}$, $P_{\mathrm{gas}} \le 10^{-12}\,\mathrm{Pa}$, $n_q = 0$) with $\Delta x > 25.1\,\mathrm{nm}$ (or at $d < 15\,\mu\mathrm{m}$ inside the planar-torsion crash wall if vibration-isolated to $\sqrt{S_d} \le 10^{-14}\,\mathrm{m/\sqrt{Hz}}$).
- **Thought 8 (Epistemic Scope Fence & Paper Q3 Structuring):**  
  Structure Paper Q3 around three rigorous theorems (B3.1 QFI/Entanglement Ceiling, B3.2 Lifshitz Phase Boundary & Raw Eöt-Wash Confrontation, B3.3 Open-Quantum-System Decoherence vs. Torsion Showdown) with explicit no-go clauses and zero overstated claims.

---

## 1. B3.1: Quantum Fisher Information & Entanglement Ceiling for ULDM

### 1.1 Exact SymPy-Verified Theorems
For $N$ probe qubits evolving under collective ULDM coupling $H(\theta) = \theta \Omega_0 J_z$ ($\theta \equiv |d_e| = 2/\sqrt{3+S}$) and independent local Lindblad dephasing $\mathcal{L}\rho = \frac{\gamma_\phi}{2}\sum_{j=1}^N(\sigma_z^{(j)}\rho\sigma_z^{(j)} - \rho)$:

1. **SQL (CSS) vs. GHZ Huelga Equivalence:**
   $$F_Q^{\mathrm{SQL}}(\theta; T) = N (\Omega_0 T)^2 e^{-2\gamma_\phi T}, \qquad F_Q^{\mathrm{GHZ}}(\theta; T) = N^2 (\Omega_0 T)^2 e^{-2 N \gamma_\phi T}.$$
   Maximizing Fisher information rate $F_Q(T)/T$ yields exact optimal times and identical peak rates (SymPy residual `0`):
   $$T_{\mathrm{opt}}^{\mathrm{SQL}} = \frac{1}{2\gamma_\phi}, \qquad T_{\mathrm{opt}}^{\mathrm{GHZ}} = \frac{1}{2 N \gamma_\phi}, \qquad R_{\mathrm{GHZ}}^{\max} = R_{\mathrm{SQL}}^{\max} = \frac{N \Omega_0^2}{2 e \gamma_\phi}.$$
   Exact $2^N \times 2^N$ Lindblad density-matrix SLD QFI evaluations for $N = 4, 6$ match these formulas to relative error $\le 2.27 \times 10^{-15}$ (SQL) and $\le 9.55 \times 10^{-16}$ (GHZ).

2. **Spin-Squeezed State (SSS) Transcendental Optimality & Escher Ceiling:**  
   For an initial spin-squeezed state with contrast $C_0$ and Wineland squeezing $\xi_0^2 < 1$,
   $$F_{\mathrm{SSS}}(\theta; T) = \frac{N C_0^2 (\Omega_0 T)^2}{e^{2\gamma_\phi T} - 1 + \xi_0^2}.$$
   Setting $x = 2\gamma_\phi T$, maximizing $g(x) = x/(e^x - 1 + \xi_0^2)$ produces the exact transcendental optimality equation (SymPy residual `0`):
   $$(1 - x_{\mathrm{opt}}) e^{x_{\mathrm{opt}}} = 1 - \xi_0^2, \qquad g(x_{\mathrm{opt}}) = e^{-x_{\mathrm{opt}}}, \qquad \frac{R_{\mathrm{SSS}}^{\max}}{R_{\mathrm{SQL}}^{\max}} = C_0^2 e^{1 - x_{\mathrm{opt}}} \xrightarrow{\xi_0^2 \to 0} e \approx 2.71828.$$
   Thus, for unconstrained $T$, Markovian dephasing limits any entangled probe to at most an $e$-fold QFI rate improvement ($\sqrt{e} \approx 1.6487\times$ in $|d_e|$ amplitude), restoring classical $\sqrt{N}$ scaling.

3. **WEKK-SUT Coupling Jacobian & Finite Virial Coherence $\tau_{\mathrm{coh}}$:**  
   Under $|d_e(S)| = 2/\sqrt{3+S}$, the exact parameter QFI transforms as $F_Q(S) = F_Q(|d_e|) / (3+S)^3$ (SymPy residual `0`). Finite ULDM virial coherence $\tau_{\mathrm{coh}} = 2\pi\hbar/(m_\phi v_0^2)$ ($v_0 = 220\,\mathrm{km/s}$) introduces the Ornstein–Uhlenbeck filter $W_{\mathrm{OU}}(T/\tau_{\mathrm{coh}}) = \frac{2\tau_{\mathrm{coh}}}{T}[1 - \frac{\tau_{\mathrm{coh}}}{T}(1 - e^{-T/\tau_{\mathrm{coh}}})]$ within each shot and complex-Gaussian incoherent cell Fisher information $I_{\mathrm{cell}}(\theta) = 4\theta^2/(\theta^2 + \sigma_{\mathrm{cell}}^2)^2$ for campaigns $T_{\mathrm{tot}} > \tau_{\mathrm{coh}}$, recovering $(T_{\mathrm{tot}}\tau_{\mathrm{coh}})^{1/4}$ amplitude SNR scaling.

### 1.2 Quantitative Benchmarks ($^{229}\mathrm{Th}$ Clock & `AION`/`AEDGE` Gradiometers)
For a $N = 10^5$ $^{229}\mathrm{Th}$ clock ($\gamma_\phi = 0.25\,\mathrm{s^{-1}}$, $T_d = 0.2\,\mathrm{s}$, $\xi_0^2 = 0.05$ [$13\,\mathrm{dB}$], $T_{\mathrm{tot}} = 10^5\,\mathrm{s}$):
- At $m_\phi \in [10^{-21}, 10^{-16}]\,\mathrm{eV}$, $T_{\mathrm{opt}}^{\mathrm{SQL}} = 2.169\,\mathrm{s}$, $T_{\mathrm{opt}}^{\mathrm{SSS}} = 0.975\,\mathrm{s}$, QFI rate gain is **$1.777\times$** (inside the $e$-fold ceiling), reaching $|d_e|_{5\sigma}^{\mathrm{SSS}} = 8.491\times 10^{-11}$ ($S = 5.55\times 10^{20}$) at $10^{-16}\,\mathrm{eV}$.
- At $m_\phi = 10^{-14}\,\mathrm{eV}$, the half-period cap $T_{\mathrm{cap}} = 0.207\,\mathrm{s}$ prevents Markovian saturation ($2\gamma_\phi T = 0.103$), unlocking **$6.978\times$** QFI rate gain ($|d_e|_{5\sigma}^{\mathrm{SSS}} = 1.140\times 10^{-8}$, $S = 3.08\times 10^{16}$).
- For resonant atom gradiometers (`AION-100` Goal at $T=1.40\,\mathrm{s}$, `AION-km` at $T=5.00\,\mathrm{s}$, `AEDGE` at $T=600\,\mathrm{s}$ with $\xi_0^2 = 0.01$), SSS achieves $2.861\times$, $1.801\times$, and $2.190\times$ single-shot QFI gains, whereas GHZ collapses exponentially whenever $N > N_{\mathrm{sat}}^{\mathrm{GHZ}} = (2\gamma_\phi T)^{-1} \sim 1.25\text{--}2.38$.

---

## 2. B3.2: Quantum-Vacuum to Classical-Thermal Casimir–Yukawa Phase Boundary & Raw Eöt-Wash Confrontation

### 2.1 Exact Lifshitz–Matsubara Decomposition & Crossover Curve $T_{\mathrm{qc}}(d)$
Separating the exact $n=0$ classical equipartition branch from the $n \ge 1$ quantum Matsubara sum across $(d, T) \in [1, 100]\,\mu\mathrm{m} \times [0.1, 300]\,\mathrm{K}$ for Au ($\hbar\omega_p = 9.0\,\mathrm{eV}, \delta_p = 21.926\,\mathrm{nm}$; Drude $\hbar\gamma = 0.035\,\mathrm{eV}$):
- **Exact $n=0$ Equipartition Limit (SymPy residual `0`):**  
  $P_{n=0}^{\mathrm{Drude}}(d, T) = \frac{\zeta(3) k_B T}{8\pi d^3}$ ($r_{\mathrm{TE},0} = 0$) vs. $P_{n=0}^{\mathrm{Plasma}}(d, T) \to \frac{\zeta(3) k_B T}{4\pi d^3}$ ($r_{\mathrm{TE},0} \to -1$), an exact factor-of-2 divergence at high $T$.
- **Exact Phase Boundary $P_{n=0}(d, T_{\mathrm{qc}}) = P_{n\ge 1}(d, T_{\mathrm{qc}})$:**  
  In the $d \gg \delta_p$ limit, $T_{\mathrm{qc}}(d) = \frac{\hbar c}{2\pi k_B d}\tau_{\mathrm{qc}}$ with universal constants $\tau_{\mathrm{qc}}^{\mathrm{Plasma}} = 1.36670$ and $\tau_{\mathrm{qc}}^{\mathrm{Drude}} = 1.87601$. Including full finite-conductivity Au dispersion:

| Gap $d$ $[\mu\mathrm{m}]$ | $T_{\mathrm{qc}}^{\mathrm{Plasma}}$ $[\mathrm{K}]$ | $T_{\mathrm{qc}}^{\mathrm{Drude}}$ $[\mathrm{K}]$ | $P_C^{\mathrm{P}}(4\,\mathrm{K})$ $[\mathrm{Pa}]$ ($f_{\mathrm{cl}}$) | $P_C^{\mathrm{P}}(300\,\mathrm{K})$ $[\mathrm{Pa}]$ ($f_{\mathrm{cl}}$) | $P_Y^{\mathrm{W}}(S=1,58\,\mu\mathrm{m})$ $[\mathrm{Pa}]$ |
|---:|---:|---:|---:|---:|---:|
| $1.0$ | $474.27$ | $633.43$ | $1.162\times 10^{-3}$ ($0.0043$) | $1.165\times 10^{-3}$ ($0.3197$) | $1.291\times 10^{-10}$ |
| $12.5$ (sub-gap) | $39.69$ | $54.22$ | $5.276\times 10^{-8}$ ($0.0510$) | $2.018\times 10^{-7}$ ($1.0000$) | $1.059\times 10^{-10}$ |
| $35.0$ (target) | $14.21$ | $19.45$ | $8.636\times 10^{-10}$ ($0.1424$) | $9.224\times 10^{-9}$ ($1.0000$) | $7.182\times 10^{-11}$ |
| $58.0$ (WEKK) | $8.58$ | $11.75$ | $1.147\times 10^{-10}$ ($0.2357$) | $2.028\times 10^{-9}$ ($1.0000$) | $4.831\times 10^{-11}$ |
| $100.0$ | $4.98$ | $6.82$ | $1.305\times 10^{-11}$ ($0.4045$) | $3.959\times 10^{-10}$ ($1.0000$) | $2.342\times 10^{-11}$ |

At $35\,\mu\mathrm{m}, 300\,\mathrm{K}$, $P_C^{\mathrm{Plasma}}/P_C^{\mathrm{Drude}} = 1.9963\times$ and $f_{\mathrm{cl}} = 100.00\%$; cooling to $4\,\mathrm{K}$ shifts the cell well below $T_{\mathrm{qc}} = 14.21\,\mathrm{K}$ into the $n \ge 1$ quantum-vacuum regime ($f_{\mathrm{cl}} = 14.24\%$) while shrinking Plasma vs. Drude discrepancy to $8.24\%$.

### 2.2 Raw SHA-256 Eöt-Wash Confrontation & Upgrade Map
- **Manifest Verification (Read-Only):** `9/9` files in [data/MANIFEST.sha256](../../data/MANIFEST.sha256) verified (`5` exact raw bytes including `eotwash/Data.txt`; `4` Windows CRLF$\to$LF normalized).
- **87-Point Kapner *et al.* (2007) Fit (`s_min = 56.67 um`):** $\chi^2_{\mathrm{null}} = 85.5282 / 87\,\mathrm{dof}$ ($\chi^2/\mathrm{dof} = 0.9831$). Confronting WEKK-SUT ($S=1, \ell=58.0\,\mu\mathrm{m}, m_\psi=3.40\,\mathrm{meV}$) yields $\chi^2 = 85.7700$ ($\Delta\chi^2_{\min} = 0.2526 < 3.841$, viable). First-principles Green's-theorem 3D MC integration of the 21-hole Mo ring gives $\tau_0^{\mathrm{MC}}(58\,\mu\mathrm{m}) = 0.01451\,\mathrm{fN\cdot m} \implies \alpha_{95}^{\mathrm{MC}}(58\,\mu\mathrm{m}) = 0.9844$.
- **Lee *et al.* (2020) vs. $4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ Shielded Torsion & Levitated Microspheres:** Moving to $35\,\mu\mathrm{m}$ at $4\,\mathrm{K}$ ($75\times$ Brownian variance cooling $\implies 8.66\times$ fixed-$Q$ amplitude gain) reaches $\alpha_{95}(58\,\mu\mathrm{m}) = 0.0243$ ($5\sigma$ discovery needs only $2.148\times$ over Lee 2020), whereas existing levitated-microsphere bounds (Rider *et al.* 2016: $\alpha_{95}(20\,\mu\mathrm{m}) \sim 10^8$; Blakemore *et al.* 2021: $\alpha_{95}(58\,\mu\mathrm{m}) \sim 1.2\times 10^6$) sit $\sim 10^6\times$ above Eöt-Wash.

---

## 3. B3.3: Macroscopic Nanosphere Decoherence vs. Classical Gravity

### 3.1 Open-Quantum-System Lindblad Budget & Exact Regimes ($R = 100\,\mathrm{nm}$ $\mathrm{SiO}_2$ at $35\,\mu\mathrm{m}$)
Combining residual gas collisions $\Gamma_{\mathrm{gas}}$, blackbody scattering ($\propto R^6 T_{\mathrm{env}}^9$), absorption/emission ($\propto R^3 T^6$), near-field Johnson–Nyquist charge noise ($\Lambda_{\mathrm{JN},q} \propto q^2 T/(\sigma_{\mathrm{Au}} d^3)$), patch-dipole fluctuations ($\propto d^{-9}$), and Casimir–Polder gradient vibration:
- **Optimal interrogation time:** $\tau_{\mathrm{opt}} = 1/(2\Gamma_{\mathrm{tot}})$ yields $\sqrt{S_a^{\mathrm{MWI}}} = \frac{\hbar}{M\Delta x}\sqrt{2e\Gamma_{\mathrm{tot}}}$ (SymPy residual `0`).
- **Beating the classical sphere:** In the gas-limited regime ($\Delta x \gg \lambda_{\mathrm{th}}$), MWI beats the classical Epstein Brownian limit of the *same* sphere by $S_a^{\mathrm{MWI}}/S_a^{\mathrm{cl}} = \frac{3e}{16\pi}(\lambda_{\mathrm{th}}/\Delta x)^2$ (SymPy residual `0`; $83.9\times$ in amplitude at $\Delta x = 50\,\mathrm{nm}$, $5687\times$ at $\Delta x = 1\,\mu\mathrm{m}$).

| Scenario ($R=100\,\mathrm{nm}$ except S6) | $\Gamma_{\mathrm{tot}}$ $[\mathrm{s^{-1}}]$ | Dominant Channel | $\tau_{\mathrm{eff}}$ $[\mathrm{s}]$ | $\sqrt{S_a^{\mathrm{MWI}}}$ $[\mathrm{m\,s^{-2}\,Hz^{-1/2}}]$ | $\alpha_{95}(58\,\mu\mathrm{m}, 10^5\,\mathrm{s})$ | vs. $4\,\mathrm{K}$ Torsion ($0.0243$) |
|---|---:|---|---:|---:|---:|---|
| S1: Cryo Dark Drop ($\Delta x=50\,\mathrm{nm}, \tau_{\mathrm{kin}}=0.2\,\mathrm{s}$) | $8.28\times 10^{-2}$ | Gas ($4\,\mathrm{K}, 10^{-12}\,\mathrm{Pa}$) | $0.200$ | $5.20\times 10^{-10}$ | $1.26\times 10^{-2}$ | **Beats** ($1.9\times$) if $\Delta x > 25.1\,\mathrm{nm}$ |
| S2: Cryo Dark Levitated ($\Delta x=1\,\mu\mathrm{m}, 10^{-12}\,\mathrm{Pa}$) | $8.28\times 10^{-2}$ | Gas | $6.038$ | $7.68\times 10^{-12}$ | $1.85\times 10^{-4}$ | **Beats** ($131\times$; needs zero-g/trap) |
| S3: Cryo Laser-Heated ($T_{\mathrm{int}}=500\,\mathrm{K}$) | $8.42\times 10^{7}$ | BB emission ($T_{\mathrm{int}}^6$) | $5.9\times 10^{-9}$ | $2.45\times 10^{-7}$ | $5.91$ | **Loses** by $243\times$ (and $0.18\times$ vs cl. sphere!) |
| S4: Room Temp ($300\,\mathrm{K}, 10^{-10}\,\mathrm{Pa}$) | $7.86\times 10^{6}$ | BB abs/em ($300\,\mathrm{K}$) | $6.4\times 10^{-8}$ | $7.48\times 10^{-8}$ | $1.81$ | **Loses** by $74\times$ |
| S5: Cryo Charged ($n_q=1, 35\,\mu\mathrm{m}$) | $1.42\times 10^{-1}$ | Gas + JN ($q=e$) | $3.522$ | $1.01\times 10^{-11}$ | $2.43\times 10^{-4}$ | Static $q E_{\mathrm{patch}}$ overwhelms gravity! |
| S6: Macro Target ($R=300\,\mathrm{nm}, \Delta x=10\,\mu\mathrm{m}$) | $2.61$ | Patch/CP + Gas | $0.192$ | $1.60\times 10^{-13}$ | $3.85\times 10^{-6}$ | **Beats** ($6{,}300\times$) |
| S7: Short Gap ($d=5\,\mu\mathrm{m}$, vib-isolated) | $4.79\times 10^{1}$ | Lateral patch vib | $0.010$ | $1.85\times 10^{-10}$ | $2.66\times 10^{-3}$ ($\ell=5\,\mu\mathrm{m}$) | **Beats** planar-torsion crash wall ($d<15\,\mu\mathrm{m}$) |

### 3.2 Honest Scope Fence & Experimental No-Gos
1. **No-Go for Optical Tweezers / Room-Temperature MWI:** Whenever laser heating elevates $T_{\mathrm{int}} \gtrsim 100\,\mathrm{K}$ or the apparatus sits at $300\,\mathrm{K}$, blackbody emission ($\Gamma_{\mathrm{BB}} \sim 10^7\text{--}10^8\,\mathrm{s^{-1}}$) destroys superposition coherence before a gravitational phase accumulates ($\alpha_{95} \sim 1.8\text{--}5.9$), losing decisively to classical torsion balances.
2. **Wavepacket Expansion & Free-Fall Kinematic Bottleneck:** Achieving $\Delta x = 1\,\mu\mathrm{m}$ for $M \approx 9.2\times 10^{-18}\,\mathrm{kg}$ has free-expansion time $M(\Delta x)^2/\hbar \approx 8.7\times 10^4\,\mathrm{s}$, requiring Stern–Gerlach / magnetic squeezing kicks, while $\tau_{\mathrm{opt}} = 6.04\,\mathrm{s}$ implies $179\,\mathrm{m}$ terrestrial free-fall unless levitated magnetically/electrodynamically or flown in microgravity.
3. **Background Separation Requirement:** At $d = 35\,\mu\mathrm{m}$, Newtonian slab gravity $a_N = 4.05\times 10^{-9}\,\mathrm{m/s^2}$ ($63\times$ $a_Y$) and Casimir–Polder $a_{\mathrm{CP}} = 1.1\times 10^{-11}\,\mathrm{m/s^2}$ require isoelectronic Au/Si source-mass modulation or Faraday shielding, plus strict $n_q = 0$ UV discharging.
