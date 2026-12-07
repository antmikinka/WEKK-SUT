# Research Note 13: Planetary Chronometric Geodesy, 3-Cloud Atom-Gradiometer Network & Subsurface Gravity-Imaging Architecture (Track 13 / SYS-13)

**Author Role:** Planetary Chronometric Geodesy & Subsurface Quantum Gravity-Imaging Architect (`planetary-geodesy-eng`)  
**Chained From:** Track 3 ([NOTE_03](NOTE_03_qfi_casimir_decoherence_realdata.md)), Track 6 ([NOTE_06](NOTE_06_galileon_eft_multimessenger_acoustics.md)), Track 9 ([NOTE_09](NOTE_09_qfi_geodesy_mems_cryo_metrology_tech.md)), and Track 11 ([NOTE_11](NOTE_11_piola_cavitation_origami_unitary_solvers_tech.md))  
**Owned Stage 1 Artifacts:**
- Engineering Pipeline & Modules: [run_track13_all.py](../track13_planetary_geodesy_system/run_track13_all.py), [t13_1_chronometric_3cloud_network.py](../track13_planetary_geodesy_system/t13_1_chronometric_3cloud_network.py), [t13_2_subsurface_tomography_twin.py](../track13_planetary_geodesy_system/t13_2_subsurface_tomography_twin.py), [t13_3_network_bom_societal.py](../track13_planetary_geodesy_system/t13_3_network_bom_societal.py)
- Deterministic Ledger & CSV Blueprints: [results_track13.json](../track13_planetary_geodesy_system/results_track13.json), [geodesy_network_schedule.csv](../track13_planetary_geodesy_system/geodesy_network_schedule.csv), [tomography_targets_catalog.csv](../track13_planetary_geodesy_system/tomography_targets_catalog.csv), [sys13_bom.csv](../track13_planetary_geodesy_system/sys13_bom.csv)
- 300-DPI Figures: [fig1_sys13_architecture_schematic.png](../track13_planetary_geodesy_system/figures/fig1_sys13_architecture_schematic.png), [fig2_t131_geodesy_3cloud_nav.png](../track13_planetary_geodesy_system/figures/fig2_t131_geodesy_3cloud_nav.png), [fig3_t132_subsurface_tomography_twin.png](../track13_planetary_geodesy_system/figures/fig3_t132_subsurface_tomography_twin.png), [fig4_t132_depth_roc_nonuniqueness.png](../track13_planetary_geodesy_system/figures/fig4_t132_depth_roc_nonuniqueness.png)
- Paper Manuscript Target: `quantum_classical_bridge/papers/paper_q13_planetary_geodesy_gravity_imaging/`

**Read-Only Anchors Cited (Unmodified):**
- [NOTE_09](NOTE_09_qfi_geodesy_mems_cryo_metrology_tech.md), [NOTE_06](NOTE_06_galileon_eft_multimessenger_acoustics.md), [results_track9.json](../track9_quantum_sensor_tech/results_track9.json)
- [wekk_bridge_kernels.py](../track11_elastomer_solver_tech/wekk_bridge_kernels.py), [data/MANIFEST.sha256](../../data/MANIFEST.sha256)

---

## 0. Tooling Transparency & Structured Sequential-Thinking Chain

> [!NOTE]
> **Tooling Transparency:** `call_mcp_tool` is **not exposed in this worker agent's declared toolset**. Rather than fabricating MCP calls, our structured 8-step sequential-thinking reasoning chain (`Thought 1`–`Thought 8`) is documented explicitly inline below, with every symbolic identity verified to exact `0` residual in `SymPy` (`14/14` checks across T13.1 and T13.2) and all dataset checksums verified read-only (`9/9` in `data/MANIFEST.sha256`).

- **Thought 1 (SYS-13 Network Architecture & Q6 Vainshtein Screening Split):**  
  Integrating Q3/Q9's dead-time generalized Spin-Squeezed State (SSS) optical/nuclear clocks ($\Delta f/f = g\Delta h/c^2 = 1.09114\times 10^{-18}$ per $1\,\mathrm{cm}$ geopotential height) with a stabilized $1550\,\mathrm{nm}$ Doppler-canceled fiber link ($\sigma_{\mathrm{link}}(\tau) = 3.0\times 10^{-17}/\tau$, reaching $0.542\,\mathrm{cm}$ 2-node differential uncertainty in $1000\,\mathrm{s}$ with $^{87}\mathrm{Sr}$ mobile clocks) creates a continental chronometric reference layer. SymPy explicitly proves the Q6 Vainshtein split: while Babichev Earth screening ($\mathrm{SCR}_\oplus = 2.741\times 10^{-21}, Z_t = 5.473\times 10^{20}$) blinds local bare $S=1$ ULDM scalar searches, GR proper-time redshift obeys $\mathrm{SCR}_{\mathrm{GR}} \equiv 1$ (`0` residual), preserving $100\%$ of chronometric geodesy and subsurface gravity-tomography sensitivity.
- **Thought 2 (3-Cloud AION/MAGIS Mobile Gradiometer, Q9 MEMS Anti-Stiction & Q11 Shock Mounts):**  
  Unique 3-cloud weights $(w_1, w_2, w_3) = (L_{23}/L_{12}, -(L_{12}+L_{23})/L_{12}, 1)$ cancel laser phase noise, platform vibration, and linear gravity gradients identically (`0` SymPy residual), suppressing $1\,\mathrm{km}$ Rayleigh seismic GGN by $667.2\times$ in the mobile van truss ($L = 1.5\,\mathrm{m}, n_{\mathrm{LMT}}=40, 10\,\mathrm{dB}$ SSS, $0.0216\,\mathrm{E/\sqrt{Hz}}$) and $100.5\times$ in the $L=10\,\mathrm{m}$ tower ($n_{\mathrm{LMT}}=200, 13\,\mathrm{dB}$ SSS, $0.102\,\mathrm{mE/\sqrt{Hz}}$). Because $10\,\mathrm{dB}$ squeezing narrows single-shot phase ambiguity to $3.13\times 10^{-9}\,g$, Q9's Casimir–Lifshitz + $50\,\mathrm{mV}$ Speake–Trenkel anti-stiction MEMS IMU ($\mathrm{DR}_{\mathrm{safe}} = 0.345\,\mu\mathrm{m}$ / $3.285\,\mu\mathrm{m}$, $3.45\%$ Drude–Plasma split) unwraps fringe hops, while Q11's elastomer cavitation theorem ($P_{\mathrm{crit}} = \frac{5}{2}\mu$) disqualifies soft silicone ($\mu = 75\,\mathrm{kPa}, P_{\mathrm{crit}} = 187.5\,\mathrm{kPa} < 1030\,\mathrm{kPa}$ at $5g$) in favor of Shore 60A polyurethane ($\mu = 2.5\,\mathrm{MPa}, P_{\mathrm{crit}} = 6250\,\mathrm{kPa}$, $6.07\times$ safety factor).
- **Thought 3 (Closed-Loop GPS-Free EKF Fusion):**  
  Running a 25-run seeded ($20261204$) 4-hr EKF simulation fusing 3-cloud gravity-gradient map matching ($60\,\mathrm{s}$ updates), MEMS fringe-unwrapping, and chronometric altimetry bounds horizontal drift to **$2.57\,\mathrm{m}$** ($1\,\mathrm{hr}$) and **$0.92\,\mathrm{m}$** ($4\,\mathrm{hr}$, bounded $\le 4.50\,\mathrm{m}$), versus $135.7\,\mathrm{km}$ / $465.7\,\mathrm{km}$ (tactical MEMS), $755.9\,\mathrm{m}$ / $2{,}356.0\,\mathrm{m}$ (navigation RLG/FOG), and $4.96\,\mathrm{m}$ / $158.7\,\mathrm{m}$ (unmapped cold-atom hybrid).
- **Thought 4 (T13.2 Kernel Consistency & Tikhonov Depth-Weighting Calibration Catch):**  
  *Physical & numerical catches during development:* (i) Initial Li–Oldenburg depth weighting with $\beta = 2.4$ over-penalized shallow cells and pushed inverted magma/aquifer centroids too deep ($4.92\,\mathrm{km}$ vs. $3.5\,\mathrm{km}$); calibrating to 2D potential-field decay ($\beta = 0.9\text{--}1.1$) and symmetric colorbars centered at $0$ restored clean anomaly localization ($4.36\,\mathrm{km}$ magma, $197\,\mathrm{m}$ aquifer, $22.7\,\mathrm{m}$ tunnel). (ii) Setting Mogi volume $\Delta V = 1.8\times 10^8\,\mathrm{m^3}$ produced an unrealistic $3.51\,\mathrm{m}$ ground uplift; calibrating to $\Delta V = 1.8\times 10^6\,\mathrm{m^3}$ yielded realistic $3.51\,\mathrm{cm}$ pre-eruption uplift ($\Delta f/f = 3.83\times 10^{-18}$), clearly demonstrating how clocks measure geometric uplift while $\Gamma_{zz}$ measures subsurface mass recharge $\Delta M$.
- **Thought 5 (Q11 `wekk_bridge_kernels.py` API Catch & Seismic Shock Integration):**  
  *Code catch during first run:* `MUSCLKTHyperbolicSolver` exposes classmethods `solve_system_1d(...)` rather than `__init__`. Calling `MUSCLKTHyperbolicSolver.solve_system_1d(...)` (read-only from Track 11) models nonlinear seismic/magma-conduit wave steepening with $\mathrm{TVD\ ratio} = 1.000001$ and mass error $1.78\times 10^{-15}$ (vs. Lax–Wendroff Gibbs overshoot $+0.210$, $\mathrm{TVD} = 1.48$).
- **Thought 6 (Three Subsurface Tomography Targets & Mandatory Atmospheric-Loading Fence):**  
  Across the three digital twins: (a) **Volcanic magma inflation** ($3.5\,\mathrm{km}$ depth) produces $547.5\,\mu\mathrm{Gal}$, $1.55\,\mathrm{E}$, and $3.51\,\mathrm{cm}$ Mogi uplift; (b) **Groundwater aquifer depletion** ($120\,\mathrm{m}$ depth) produces $46.3\,\mu\mathrm{Gal}$ and $0.73\,\mathrm{E}$ edge gradients, where a $12\,\mathrm{hPa}$ barometric storm front injects a $-4.20\,\mu\mathrm{Gal}$ false bias unless co-located MEMS barometers subtract it down to $0.21\,\mu\mathrm{Gal}$; (c) **Buried tunnel/void** ($15\,\mathrm{m}$ depth, $R_{\mathrm{eq}} = 2.5\,\mathrm{m}$) produces $73.1\,\mu\mathrm{Gal}$ and $49.5\,\mathrm{E}$ with exact $\Gamma_{zz} = 0$ zero-crossing at $|x| = z_0$.
- **Thought 7 (Depth-Resolution Limits, Monte Carlo ROC & Gauss Non-Uniqueness Witness):**  
  Extending the depth-SNR curve ($5\text{--}140\,\mathrm{m}$) reveals interior $\mathrm{SNR}=5$ detection ceilings of **$12.1\,\mathrm{m}$** (2-cloud GGN-limited), **$54.2\,\mathrm{m}$** (3-cloud GGN-nulled), and **$129.0\,\mathrm{m}$** (SYS-13 fused). At $z_0 = 60\,\mathrm{m}$ ($1{,}000$-trial Monte Carlo ROC), $\mathrm{AUC}$ jumps from $0.617$ (2-cloud) to $0.998$ (3-cloud) and $1.000$ (SYS-13 fused). Simultaneously, SymPy proves $\nabla^2 U = 0$ and Gauss's flux theorem $\iint \Delta g_z\,\mathrm{d}A = 2\pi G\Delta M$ (depth-invariant), and our numerical witness comparing $R_1=2\,\mathrm{m}$ vs. $R_2=4\,\mathrm{m}$ equi-mass spheres at $z_0=25\,\mathrm{m}$ yields `0.0` exterior field difference—enforcing the mandatory non-uniqueness fence.
- **Thought 8 (BOM Cost Rollup & Dual-Use Governance):**  
  Dynamically assembling `sys13_bom.csv` yields **$410.0\,\mathrm{kg}$**, **$1{,}388\,\mathrm{W}$**, and **$\$1{,}017\mathrm{k}$** per complete van-mountable SYS-13 node, motivating shared regional survey fleets and requiring explicit dual-use subsurface privacy licensing.

---

## 1. T13.1: SYS-13 Chronometric Network, 3-Cloud Gradiometer & EKF Navigation

All **9/9** symbolic identities in [`t13_1_chronometric_3cloud_network.py`](../track13_planetary_geodesy_system/t13_1_chronometric_3cloud_network.py) pass with exact `0` residual in `SymPy`.

| Node / Architecture | Key Spec ($\xi_0^2$, $L$ or Bias) | Primary Metric | Secondary Metric |
|---|---|---|---|
| $^{87}\mathrm{Sr}$ Mobile Van Clock | $\xi_0^2 = 0.05$ ($13\,\mathrm{dB}$), $T_{\mathrm{opt}} = 0.737\,\mathrm{s}$ | $\tau_{1\mathrm{cm}} = 146.7\,\mathrm{s}$ ($1.45\times$ QFI) | 2-node $1000\,\mathrm{s}$ $\Delta h = 0.542\,\mathrm{cm}$ |
| $^{87}\mathrm{Sr}$ Regional Lab Hub | $\xi_0^2 = 0.05$, $T_{\mathrm{opt}} = 1.095\,\mathrm{s}$ | $\tau_{1\mathrm{cm}} = 5.55\,\mathrm{s}$ ($1.62\times$ QFI) | 2-node $1000\,\mathrm{s}$ $\Delta h = 0.109\,\mathrm{cm}$ |
| $^{229}\mathrm{Th}:\mathrm{CaF}_2$ Solid-State | $\xi_0^2 = 0.05$, $T_{\mathrm{opt}} = 0.975\,\mathrm{s}$ | $\tau_{1\mathrm{cm}} = 46.3\,\mathrm{ms}$ ($1.68\times$ QFI) | 2-node $1000\,\mathrm{s}$ $\Delta h = 0.029\,\mathrm{cm}$ |
| Van 3-Cloud Gradiometer | $L=1.5\,\mathrm{m}, n_{\mathrm{LMT}}=40, 10\,\mathrm{dB}$ | $0.0216\,\mathrm{E/\sqrt{Hz}}$ ($667\times$ GGN null) | Unwrapped $3.13\times 10^{-9}\,g$ (MEMS-aided) |
| Tower 3-Cloud Gradiometer | $L=10\,\mathrm{m}, n_{\mathrm{LMT}}=200, 13\,\mathrm{dB}$ | $0.102\,\mathrm{mE/\sqrt{Hz}}$ ($100.5\times$ GGN null) | $1000\,\mathrm{s}$ floor $3.24\,\mu\mathrm{E}$ |
| SYS-13 Closed-Loop EKF Nav | Map-matched + Clock + Q9 MEMS | 1-hr / 4-hr RMS: $2.57\,\mathrm{m}$ / $0.92\,\mathrm{m}$ | Vertical geoid lock: **$0.01\,\mathrm{m}$** |

*Figures 1 & 2:* [`fig1_sys13_architecture_schematic.png`](../track13_planetary_geodesy_system/figures/fig1_sys13_architecture_schematic.png), [`fig2_t131_geodesy_3cloud_nav.png`](../track13_planetary_geodesy_system/figures/fig2_t131_geodesy_3cloud_nav.png) · CSV: [`geodesy_network_schedule.csv`](../track13_planetary_geodesy_system/geodesy_network_schedule.csv)

---

## 2. T13.2: Subsurface Tomography Digital Twin, Depth-ROC & Noise Fences

All **5/5** SymPy identities and **9/9** `data/MANIFEST.sha256` read-only checksums pass in [`t13_2_subsurface_tomography_twin.py`](../track13_planetary_geodesy_system/t13_2_subsurface_tomography_twin.py):
- **Target Summary ([`tomography_targets_catalog.csv`](../track13_planetary_geodesy_system/tomography_targets_catalog.csv)):**
  - *(a) Magma Inflation ($z_{\mathrm{true}} = 3{,}500\,\mathrm{m}$):* $\hat{z} = 4{,}355\,\mathrm{m}$, $\Delta g_z = 547.5\,\mu\mathrm{Gal}$, $\Gamma_{zz} = 1.55\,\mathrm{E}$, Mogi uplift $3.51\,\mathrm{cm}$ ($\Delta f/f = 3.83\times 10^{-18}$).
  - *(b) Aquifer Depletion ($z_{\mathrm{true}} = 120\,\mathrm{m}$):* $\hat{z} = 197\,\mathrm{m}$, $\Delta g_z = 46.3\,\mu\mathrm{Gal}$, $\Gamma_{zz} = 0.73\,\mathrm{E}$; $12\,\mathrm{hPa}$ barometric storm bias ($4.20\,\mu\mathrm{Gal}$) cut to $0.21\,\mu\mathrm{Gal}$.
  - *(c) Buried Tunnel ($z_{\mathrm{true}} = 15\,\mathrm{m}$):* $\hat{z} = 22.7\,\mathrm{m}$, $\Delta g_z = 73.1\,\mu\mathrm{Gal}$, $\Gamma_{zz} = 49.5\,\mathrm{E}$.
- **Depth Limits ($\mathrm{SNR}=5$) & $60\,\mathrm{m}$ ROC:** 2-Cloud GGN-limited $z_{\max} = 12.1\,\mathrm{m}$ ($\mathrm{AUC} = 0.617$) $\to$ 3-Cloud GGN-nulled $54.2\,\mathrm{m}$ ($\mathrm{AUC} = 0.998$) $\to$ SYS-13 Fused $129.0\,\mathrm{m}$ ($\mathrm{AUC} = 1.000$).
- **Mandatory Non-Uniqueness Fence:** Equal-mass concentric spheres ($R_1 = 2\,\mathrm{m}$ vs. $R_2 = 4\,\mathrm{m}$ at $z_0 = 25\,\mathrm{m}$) yield `0.0` relative exterior field difference.

*Figures 3 & 4:* [`fig3_t132_subsurface_tomography_twin.png`](../track13_planetary_geodesy_system/figures/fig3_t132_subsurface_tomography_twin.png), [`fig4_t132_depth_roc_nonuniqueness.png`](../track13_planetary_geodesy_system/figures/fig4_t132_depth_roc_nonuniqueness.png)

---

## 3. T13.3: Node BOM (`sys13_bom.csv`) & Societal Impact Summary

Total van-mountable SYS-13 node budget ([`sys13_bom.csv`](../track13_planetary_geodesy_system/sys13_bom.csv)): **$410.0\,\mathrm{kg}$**, **$1{,}388\,\mathrm{W}$**, **$\$1{,}017\mathrm{k}$ USD** across `SYS13-CLK` ($\$380\mathrm{k}$), `SYS13-LNK` ($\$115\mathrm{k}$), `SYS13-GRD` ($\$440\mathrm{k}$), `SYS13-IMU` ($\$42\mathrm{k}$), `SYS13-MNT` ($\$18\mathrm{k}$), and `SYS13-ATM` ($\$22\mathrm{k}$). Full five-pillar Societal Impact & dual-use subsurface privacy analysis is archived in [`results_track13.json`](../track13_planetary_geodesy_system/results_track13.json) and Paper Q13.
