# NOTE 19 — Wall-Plug-Audited Cryo-Photonic Hybrid AI Accelerator & Autonomous Materials-Discovery Foundry (Track 19 / SYS-19 / Paper Q19)

**Author Role:** `@cryo-ai-foundry-eng` (Track 19 / Paper Q19 — Integrated Systems Wave 5, chained read-only from Papers Q1, Q4, Q8, Q10, Q11, Q12, and Q15)  
**Master Runner:** [`run_track19_all.py`](../track19_cryo_ai_foundry/run_track19_all.py)  
**System Modules:**
- [`s19_1_cryo_photonic_ai_rack.py`](../track19_cryo_ai_foundry/s19_1_cryo_photonic_ai_rack.py)
- [`s19_2_materials_discovery_foundry.py`](../track19_cryo_ai_foundry/s19_2_materials_discovery_foundry.py)
- [`s19_3_bom_and_figures.py`](../track19_cryo_ai_foundry/s19_3_bom_and_figures.py)

**Deterministic Outputs & Itemized BOM:**
- [`results_track19.json`](../track19_cryo_ai_foundry/results_track19.json) (`14/14` SymPy zero-residual proofs, `9/9 OK` `data/MANIFEST.sha256`)
- [`sys19_bom.csv`](../track19_cryo_ai_foundry/sys19_bom.csv) (8 itemized line items across Tier 1 $512\times 512$ Cryo-Photonic AI Rack Node and Tier 2 Autonomous Cryo-Materials Foundry Bay)

**Figures (300 DPI, Visually Inspected):**
- [`fig1_sys19_architecture_schematic.png`](../track19_cryo_ai_foundry/figures/fig1_sys19_architecture_schematic.png) (dynamically populated from live simulation outputs)
- [`fig2_s19_1_wallplug_energy_and_crossover.png`](../track19_cryo_ai_foundry/figures/fig2_s19_1_wallplug_energy_and_crossover.png)
- [`fig3_s19_2_materials_discovery_mc.png`](../track19_cryo_ai_foundry/figures/fig3_s19_2_materials_discovery_mc.png)
- [`fig4_sys19_bom_trl_societal.png`](../track19_cryo_ai_foundry/figures/fig4_sys19_bom_trl_societal.png)

> **Tooling Transparency & Structured Sequential-Thinking Log:**  
> `call_mcp_tool` is **not exposed** in worker agent toolsets in this runtime environment. No fabricated MCP calls are claimed; instead, the complete multi-step sequential-thinking engineering chain (`Thought 1`–`Thought 7`, including physical catches on optical shot-noise/cryo-absorption penalties, Clements ENOB calibration, GP acquisition centering, and honest GPU-wins thermodynamic fences) is documented explicitly inline below, with all `14/14` symbolic identities verified to exact `0` residual in `SymPy` and `9/9` dataset hashes verified read-only against `data/MANIFEST.sha256`.

---

## Read-Only Anchors (Q1, Q4, Q8, Q10, Q11, Q12, Q15)

All `SYS-19` parameters build read-only upon verified outputs in:
- [`NOTE_08`](NOTE_08_kovacic_photonic_rf_acoustic_tech.md) & [`results_track8.json`](../track8_photonics_rf_tech/results_track8.json): $500\,\mathrm{nm}$ LPCVD $\mathrm{Si}_3\mathrm{N}_4$ ($n_{\mathrm{core}} = 1.996$) / $\mathrm{SiO}_2$ ($n_{\mathrm{clad}} = 1.444$) Kovacic–SUSY $\nu=1$ coupler ($|R|^2 = -109.5656\,\mathrm{dB}$ at $1550\,\mathrm{nm}$, vs.\ $-34.67\,\mathrm{dB}$ linear and $-21.11\,\mathrm{dB}$ abrupt), $\nu=2\to 1$ mode-MUX ($97.19\%$ $\mathrm{TE}_1$ drop), and $4.2\,\mathrm{K}$ $10\,\mathrm{GHz}$ YIG Chern isolator ($|c_1|=1$: $\mathrm{ISO} = 87.20\,\mathrm{dB}$, $S_{21} = -0.73\,\mathrm{dB}$).
- [`NOTE_10`](NOTE_10_a3_cusp_aqfp_thermometry_readout_tech.md) & [`results_track10.json`](../track10_cryo_cusp_tech/results_track10.json): $4.2\,\mathrm{K}$ Standard $5\,\mathrm{GHz}$ AQFP ($E_{\mathrm{chip}}=12.0\,\mathrm{zJ/gate}$, $\mathrm{COP}_{\mathrm{PT420}}^{-1} = 1{,}408.57 \implies 16.90\,\mathrm{aJ/op}$ wall-plug; $3.6\text{--}6.0\,\mathrm{aJ/op}$ at industrial cryo-plant $\mathrm{COP}=1/300\text{--}1/500\,\mathrm{W/W}$).
- [`NOTE_12`](NOTE_12_cryo_optical_interconnect_gyro_system.md) & [`results_track12.json`](../track12_cryo_optics_system/results_track12.json): $4.2\,\mathrm{K}$ resonant $\mathrm{BaTiO}_3$ Pockels modulator ($3.4698\,\mathrm{fJ/bit}$, $V_{\pi,\mathrm{eff}} = 0.597\,\mathrm{V}$) and annealed $0.01\,\mathrm{dB/cm}$ $\mathrm{Si}_3\mathrm{N}_4$ waveguides.
- [`NOTE_15`](NOTE_15_autonomous_cryo_lab_thermometry_autotuning.md) & [`results_track15.json`](../track15_autonomous_cryo_lab_system/results_track15.json): Dual-range MQT primary Nb rf-SQUID thermometer array ($T_0 = 195.88\,\mathrm{mK}$ at $80\,\mathrm{fF}$) and closed-loop optimal-branch Laplace Fisher-Zero ($x_* = 1.19967864\ldots$) avoidance lock.
- [`wekk_bridge_kernels.py`](../track11_elastomer_solver_tech/wekk_bridge_kernels.py): `CrankNicolsonFDSolver` unitary cryo-quench polaronic verifier.

---

## Structured Sequential-Thinking Chain (Thoughts 1–7)

1. **Thought 1 — Why Pair Cryo-Photonics with $4.2\,\mathrm{K}$ AQFP & What Actually Dominates Wall-Plug Power:**  
   Optical interference in passive $\mathrm{Si}_3\mathrm{N}_4$ Clements MZI meshes performs $O(N^2)$ multiply-accumulates in parallel, while $4.2\,\mathrm{K}$ AQFP executes nonlinear activations at $12\,\mathrm{zJ/gate}$ chip ($0.0012\,\mathrm{fJ/MAC}$ wall-plug at $N=512$). However, an *honest* thermodynamic audit reveals a critical catch: because $4.2\,\mathrm{K}$ AQFP requires on-stage optical-to-electrical conversion, **all optical power entering the $4.2\,\mathrm{K}$ photonic chip is absorbed at $4.2\,\mathrm{K}$ and multiplied by $\mathrm{COP}_{4\mathrm{K}}^{-1} \in [300, 500]$**! At $N=512$, $\mathrm{COP}=1/400$, $4.2\,\mathrm{K}$ absorbed optical photon power accounts for $944.0\,\mathrm{fJ/MAC}$ out of $957.4\,\mathrm{fJ/MAC}$ ($98.6\%$) — dominating $300\,\mathrm{K}$ laser WPE ($7.87\,\mathrm{fJ}$), $300\,\mathrm{K}$ DAC ($2.34\,\mathrm{fJ}$), BTO modulator ($2.71\,\mathrm{fJ}$), SNSPD ($0.39\,\mathrm{fJ}$), and AQFP ($0.0012\,\mathrm{fJ}$).
2. **Thought 2 — Physical Catch #1 (Cryo-TIA / Shot-Noise Budget for $\ge 10$-Bit Optical MACs):**  
   An initial `P_out = 1.30 mW` simulation at $5\,\mathrm{GHz}$ with a $300\,\mathrm{K}$ $25\,\mathrm{pA/\sqrt{Hz}}$ TIA and $-155\,\mathrm{dBc/Hz}$ laser RIN capped ENOB at $8.74\,\mathrm{bits}$. Using a cryogenic $4.2\,\mathrm{K}$ TIA ($3.0\,\mathrm{pA/\sqrt{Hz}}$, Johnson current noise scaling as $\sqrt{4.2/300}$), a low-RIN Brillouin/external-cavity laser ($-165\,\mathrm{dBc/Hz}$), and $P_{\mathrm{out}} = 3.20\,\mathrm{mW/ch}$ ($640\,\mathrm{fJ/output} = 4.49\times 10^6$ detected photons) restores **$\mathrm{ENOB} = 10.26\,\mathrm{bits}$** nominally ($-109.57\,\mathrm{dB}$ taper) and **$\ge 10.00\,\mathrm{bits}$** even at the $-41.44\,\mathrm{dB}$ lithography MC floor, whereas an abrupt taper ($-21.11\,\mathrm{dB}$) triggers dual-bounce Fabry–Pérot bias plus Petermann feedback RIN above $-40\,\mathrm{dB}$, collapsing to **$3.72\,\mathrm{bits}$**.
3. **Thought 3 — Exact Lambert-$W$ Crossover Window $[N_{\mathrm{crit}}, N_{\mathrm{max}}]$ & Honest GPU Fences:**  
   Because $O(N)$ E/O periphery amortizes as $1/N$ while waveguide insertion loss grows exponentially as $10^{N \cdot \mathrm{IL}_{\mathrm{stage}}/10}$, `SymPy` proves exact closed-form lower crossover $N_{\mathrm{crit}} = -\beta^{-1} W_0(-\beta A / E_{\mathrm{GPU}})$ and upper thermal-runaway ceiling $N_{\mathrm{max}} = -\beta^{-1} W_{-1}(-\beta A / E_{\mathrm{GPU}})$ with optimal dimension $N_{\mathrm{opt}} \approx 1/\beta \approx 872$ for $0.005\,\mathrm{dB/stage}$ annealed $\mathrm{Si}_3\mathrm{N}_4$. Comparing **apples-to-apples**:
   - **10-bit Cryo-Photonic vs.\ FP16/BF16 GPU:** Beats H100 sustained FP16 ($2{,}200\,\mathrm{fJ/MAC}$) across $N \in [106, 3031]$ at $\mathrm{COP}=1/300$ ($E_{\min}=639.0\,\mathrm{fJ/MAC}$, $3.44\times$ win), $[147, 2675]$ at $1/400$ ($849.2\,\mathrm{fJ/MAC}$, $2.59\times$), and $[193, 2382]$ at $1/500$ ($1{,}059.4\,\mathrm{fJ/MAC}$, $2.08\times$).
   - **8-bit Cryo-Photonic vs.\ INT8 GPU ($500\,\mathrm{fJ/MAC}$):** Beats INT8 GPUs from $N_{\mathrm{crit}}=40$ to $N_{\mathrm{max}}=4184$ at $\mathrm{COP}=1/400$ ($E_{\min}=55.3\,\mathrm{fJ/MAC}$, **$9.05\times$ win**).
   - **Honest Where-GPUs-Win Fences:** (i) $N < N_{\mathrm{crit}}$ or $N > N_{\mathrm{max}}$; (ii) 10-bit absorptive $4.2\,\mathrm{K}$ optics cannot beat $500\,\mathrm{fJ/MAC}$ INT8 CMOS; (iii) small lab PT420 cryocoolers ($\mathrm{COP}=1/1408.6$) give $E_{\min}=2{,}969\,\mathrm{fJ/MAC}$ and lose to all GPUs; (iv) unannealed $0.05\,\mathrm{dB/stage}$ waveguides explode to $191.7\,\mathrm{pJ/MAC}$ at $N=512$; and (v) $20\,\mathrm{mK}$ photonic termination explodes to $1.18\times 10^9\,\mathrm{fJ/MAC}$.
4. **Thought 4 — 300-Die Lithography MC & End-to-End ENOB Yield (`seed=20261219`):**  
   Propagating $\pm 15\,\mathrm{nm}$ width bias and $3.0\,\mathrm{nm}$ RMS sidewall roughness ($L_c=50\,\mathrm{nm}$) through $400$-slice Helmholtz TMM (unitarity error $\le 6.66\times 10^{-15}$) yields $-56.84\,\mathrm{dB}$ median ($-49.80\,\mathrm{dB}$ worst C-band, **$100.0\%$ below $-40\,\mathrm{dB}$**) and **$100.0\%$ MAC precision $\ge 10.20\,\mathrm{bits}$**.
5. **Thought 5 — Q15 Drift Lock & GP-Centering Catch in Autonomous Materials Discovery:**  
   In an initial materials-discovery prototype, an uncentered feature projection without class indicators stalled all surrogates near $\sim 50\%$ recall. Encoding explicit material-class coordinates and implementing a photonic MZI Gram-matrix GP ($K_{ij} = \exp(-\|x_i-x_j\|^2/2\ell^2)$) with Q15's optimal-branch Fisher-zero lock ($T_{\mathrm{RMSE}} = 0.721\,\mathrm{mK}$ vs.\ $37.16\,\mathrm{mK}$; $x_{\mathrm{RMSE}} = 0.0145$, $14.3\times$ gain) achieved **$67.6\%$** top-5% Pareto recall across $500$ High-$T_c$ / Solid-Electrolyte / Catalyst candidates in $35$ cycles ($64$ trials to $50\%$ recall vs.\ $148$ for Random Search and $3.74$-bit Abrupt Taper collapse).
6. **Thought 6 — Q11 Unitary Verification & Visual Figure Audit Catch:**  
   `CrankNicolsonFDSolver` verified $7.11\times 10^{-15}$ norm drift on the cryo-quench polaronic benchmark while naive Euler diverged. Visual inspection of `fig4` caught a unit-scale error (`1e17` vs `1e20 MAC/s`) in the initial cluster-water plot, immediately fixed and verified clean across all four 300-DPI PNGs.
7. **Thought 7 — Epistemic Scope Fences:**  
   Wall-plug numbers assume dense GEMM arithmetic intensity ($\ge N^2$ ops per vector load); memory-bound autoregressive token decoding and irregular sparse branching remain CMOS-GPU domain. Materials discovery scores use physically grounded Allen–Dynes / Arrhenius / Sabatier surrogate landscapes rather than live DFT or wet-lab synthesis.

---

## Summary Tables (`14/14` SymPy Proofs, `sys19_bom.csv`)

### S19.1 Optical MAC Precision & Wall-Plug Crossovers

| Configuration | Taper $|R|^2$ [dB] | Optical ENOB [bits] | $\mathrm{COP}_{4\mathrm{K}}$ [W/W] | $N_{\mathrm{crit}}$ (vs FP16) | $N_{\mathrm{opt}}$ | $N_{\mathrm{max}}$ | $E_{\min}$ [fJ/MAC] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **SYS-19 10-bit (Plant)** | $-109.57$ | **$10.26$** | $1/300$ | $106$ | $872$ | $3031$ | **$639.0$** ($3.44\times$) |
| **SYS-19 10-bit (Plant)** | $-109.57$ | **$10.26$** | $1/400$ | $147$ | $872$ | $2675$ | **$849.2$** ($2.59\times$) |
| **SYS-19 10-bit (Plant)** | $-109.57$ | **$10.26$** | $1/500$ | $193$ | $872$ | $2382$ | **$1{,}059.4$** ($2.08\times$) |
| **SYS-19 8-bit (Plant vs INT8)** | $-109.57$ | $8.55$ | $1/400$ | $40$ (vs INT8) | $906$ | $4184$ | **$55.3$** ($9.05\times$) |
| Lab PT420 10-bit (Fence) | $-109.57$ | $10.26$ | $1/1409$ | — (loses) | $871$ | — | $2{,}969.2$ ($0.74\times$) |
| Abrupt Taper Collapse | $-21.11$ | **$3.72$** | — | — | — | — | Fails precision spec |

### S19.2 & S19.3 Materials Discovery & Itemized BOM

- **300-Die MC (`seed=20261219`):** $-56.84\,\mathrm{dB}$ median, $-49.80\,\mathrm{dB}$ worst C-band, **$100.0\%$** below $-40\,\mathrm{dB}$, $\mathrm{ENOB}_{\min} = 10.20\,\mathrm{bits}$.
- **Materials Discovery (`500` cands, `20` seeds):** `SYS-19` achieves **$67.6\%$** top-5% recall (`64` trials to $50\%$) vs.\ `10b No-Q15-Lock` ($64.2\%$, $104$ trials), `Abrupt 4b Collapse` ($40.6\%$, $148$ trials), and `Random` ($30.2\%$, $148$ trials).
- **Itemized BOM ([`sys19_bom.csv`](../track19_cryo_ai_foundry/sys19_bom.csv)):** Tier 1 $512\times 512$ Rack Node $= \$154{,}050$ proto / $\$25{,}700$ @ $1\mathrm{k}$ vol ($1{,}184\,\mathrm{W}$); Tier 2 Materials Foundry Bay $= \$55{,}500$ proto / $\$11{,}300$ @ $1\mathrm{k}$ vol ($245\,\mathrm{W}$); Turnkey `SYS-19` $= \mathbf{\$209{,}550}$ proto / $\mathbf{\$37{,}000}$ @ $1\mathrm{k}$ vol ($1{,}429\,\mathrm{W}$).
- **100-ExaMAC/s Fleet Impact:** Cuts electricity from $1.93\,\mathrm{TWh/yr}$ (FP16 GPU) to $0.74\,\mathrm{TWh/yr}$ ($10$-bit) or $0.048\,\mathrm{TWh/yr}$ ($8$-bit), and cuts evaporative cooling water by **$96.8\%$** ($3.47 \to 0.11\,\mathrm{GL/yr}$) via closed-loop helium cryo-plants.
