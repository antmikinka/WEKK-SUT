# Research Note 09: QFI Chronometric Geodesy, Casimir–Lifshitz MEMS Anti-Stiction & 4 K Cryogenic Metrology Engineering (Track 9)

**Author Role:** Quantum Navigation, MEMS Anti-Stiction & Cryogenic Metrology Engineer (`quantum-sensor-eng`)  
**Chained From:** Track 3 ([NOTE_03](NOTE_03_qfi_casimir_decoherence_realdata.md)) & Track 6 ([NOTE_06](NOTE_06_galileon_eft_multimessenger_acoustics.md))  
**Owned Stage 1 Artifacts:**
- Engineering Pipeline & Modules: [run_track9_all.py](../track9_quantum_sensor_tech/run_track9_all.py), [t9_1_qfi_geodesy_nav_scheduler.py](../track9_quantum_sensor_tech/t9_1_qfi_geodesy_nav_scheduler.py), [t9_2_mems_antistiction_engine.py](../track9_quantum_sensor_tech/t9_2_mems_antistiction_engine.py), [t9_3_cryo_torsion_nanosphere_blueprint.py](../track9_quantum_sensor_tech/t9_3_cryo_torsion_nanosphere_blueprint.py)
- Design Maps, BOMs & Output Ledger: [geodesy_navigation_schedule.csv](../track9_quantum_sensor_tech/geodesy_navigation_schedule.csv), [mems_antistiction_map.csv](../track9_quantum_sensor_tech/mems_antistiction_map.csv), [cryo_torsion_nanosphere_bom.csv](../track9_quantum_sensor_tech/cryo_torsion_nanosphere_bom.csv), [results_track9.json](../track9_quantum_sensor_tech/results_track9.json)
- 300-DPI Figures: [fig1_t91_geodesy_nav_scheduler.png](../track9_quantum_sensor_tech/figures/fig1_t91_geodesy_nav_scheduler.png), [fig2_t92_mems_antistiction_map.png](../track9_quantum_sensor_tech/figures/fig2_t92_mems_antistiction_map.png), [fig3_t93_shield_bom_4k_torsion.png](../track9_quantum_sensor_tech/figures/fig3_t93_shield_bom_4k_torsion.png), [fig4_t93_dark_cryo_vs_laser_nogo.png](../track9_quantum_sensor_tech/figures/fig4_t93_dark_cryo_vs_laser_nogo.png)
- Paper Manuscript Target: `quantum_classical_bridge/papers/paper_q9_qfi_geodesy_casimir_mems_metrology/`

**Read-Only Anchors Cited (Unmodified):**
- [NOTE_03](NOTE_03_qfi_casimir_decoherence_realdata.md), [NOTE_06](NOTE_06_galileon_eft_multimessenger_acoustics.md)
- [data/MANIFEST.sha256](../../data/MANIFEST.sha256), [data/eotwash/Data.txt](../../data/eotwash/Data.txt)

---

## 0. Tooling Transparency & Structured Sequential-Thinking Chain

> [!NOTE]
> **Tooling Transparency:** `call_mcp_tool` is **not exposed in this worker agent's toolset**. To preserve strict methodological transparency without fabricating MCP calls, every engineering derivation, numerical catch, and scope fence below is documented inline as a structured 8-step sequential-thinking chain (`Thought 1`–`Thought 8`).

- **Thought 1 (T9.1 Formulation — Dead-Time Geodesy Scheduler vs. Q3 Escher Ceiling):**  
  Translating Q3's Markovian spin-squeezed Fisher rate into 1-cm chronometric geodesy ($\Delta f/f = g\Delta h/c^2 = 1.09114\times 10^{-18}$ at $g = 9.80665\,\mathrm{m/s^2}$) requires incorporating real preparation/readout dead time $T_d$ ($x_d = 2\gamma_\phi T_d$). Differentiating $g_d(x) = x^2/[(x+x_d)(e^x - 1 + \xi_0^2)]$ in SymPy yields the exact optimality condition $(x + 2x_d)(e^x - 1 + \xi_0^2) = x(x+x_d)e^x$, which reduces identically to Q3's $(1-x)e^x = 1-\xi_0^2$ when $x_d \to 0$. Including realistic Kitagawa–Ueda OAT contrast $C_0(\xi_0^2, N)$ bounds 1-cm geodesy speed-ups to $1.45\times$–$1.73\times$ at $\xi_0^2 = 0.05$ across $^{87}\mathrm{Sr}$, $^{171}\mathrm{Yb}$, and $^{229}\mathrm{Th}$ clocks.
- **Thought 2 (T9.1 Catch — Clock $T^2$ vs. Atom-Accelerometer $T^4$ Optimality):**  
  *Physical catch during initial run:* Applying a clock-optimized $T_{\mathrm{opt}}$ ($\phi \propto T$) to a cold-atom accelerometer ($\phi = k_{\mathrm{eff}} a T^2$) initially *degraded* $\sqrt{S_a}$ under squeezing! Why? Because accelerometer Fisher information scales as $T^4/(e^{2\gamma_\phi T}-1+\xi_0^2)$: at unconstrained $T$, the rate peaks at $(3-x)e^x = 3(1-\xi_0^2)$ ($x_{\mathrm{SQL}} = 3$, yielding at most a $1.057\times$ gain over SQL!). Only when $T$ is cycle-rate/kinematically capped at $T_{\mathrm{cap}} \ll 3/(2\gamma_\phi)$ (e.g., $T_{\mathrm{cap}} = 0.08\,\mathrm{s}$ in dynamic navigation) does $10\,\mathrm{dB}$ squeezing cut quantum acceleration ASD by $2.365\times$ ($2.857\times 10^{-9} \to 1.208\times 10^{-9}\,\mathrm{m\,s^{-2}\,Hz^{-1/2}}$). Meanwhile, AION/MAGIS 3-cloud weights $(w_1, w_2, w_3) = (L_{23}/L_{12}, -(L_{12}+L_{23})/L_{12}, 1)$ null common-mode laser noise and linear GGN identically (SymPy residual `0`), suppressing $1\,\mathrm{km}$ Rayleigh seismic GGN by $97.0\times$ at $L=10\,\mathrm{m}$ over a 2-cloud gradiometer.
- **Thought 3 (T9.1 Honesty — Dynamic Range & Q6 Vainshtein Clock-Screening Split):**  
  Squeezing narrows the unwrapped single-shot dynamic range by $\sqrt{\xi_0^2}$ ($0.139\,\mu g \to 0.044\,\mu g$ at $n_{\mathrm{LMT}}=10, 10\,\mathrm{dB}$), requiring hybrid IMU fringe-unwrapping, while 1-hr inertial navigation drift remains gyro-ARW limited ($4.96\,\mathrm{m}$) unless gyro ARW or 3-cloud gravity-map matching ($4.50\,\mathrm{m}$) is used. Crucially, chaining Q6's Babichev Earth screening ($\mathrm{SCR}_\oplus = 2.74\times 10^{-21}, Z_t = 5.47\times 10^{20}$) exposes an asymmetric screening split: local bare $S=1$ ULDM scalar fluctuations are suppressed by $4.27\times 10^{-11}$ (blinding squeezed clocks for $m_\phi \ge 10^{-16}\,\mathrm{eV}$), whereas GR chronometric geodesy ($\Delta U/c^2$) has $\mathrm{SCR}_{\mathrm{GR}} = 1.0$ and retains full QFI gain.
- **Thought 4 (T9.2 Formulation & Speedup — Vectorized Lifshitz MEMS Anti-Stiction):**  
  For a MEMS parallel plate with spring $k_{\mathrm{mech}}$ and area $A_{\mathrm{eff}}$ under Lifshitz Casimir + Speake–Trenkel Lorentzian patch pressure $P_{\mathrm{patch}}(d) = \frac{\varepsilon_0 V_p^2 \ell_p^2}{2d^2(d^2+\ell_p^2)}$, saddle-node pull-in occurs at $k_{\mathrm{mech}} = -A_{\mathrm{eff}}\partial_d P_{\mathrm{attr}}(d_{\mathrm{stict}}, T)$. SymPy proves exact critical pull-in ratios $d_{\mathrm{stict}}/d_{0,\mathrm{crit}} = n/(n+1)$ ($2/3 \to 3/4 \to 4/5$). *Performance & numerical catch:* scalar Python loops inside 4 K Euler–Maclaurin Matsubara quadrature stalled $>60\,\mathrm{s}$ and triggered a `0/0` overflow warning at $n=0$; vectorizing all Matsubara modes in 2D NumPy and masking $n>0$ eliminated all warnings and reduced full 324-case Drude/Plasma sweeps to $\sim 15\,\mathrm{s}$ while matching Q3's $(35\,\mu\mathrm{m}, 4\,\mathrm{K})$ and $(35\,\mu\mathrm{m}, 300\,\mathrm{K})$ benchmarks to machine precision.
- **Thought 5 (T9.2 Insights — Where Drude/Plasma & Patches Govern MEMS):**  
  For stiff $100\,\mu\mathrm{m}\times 100\,\mu\mathrm{m}$ actuators ($k \in [0.01, 1.0]\,\mathrm{N/m}$), $d_{\mathrm{stict}} \approx 0.12\text{--}0.37\,\mu\mathrm{m} < d_T(300\,\mathrm{K}) = 1.215\,\mu\mathrm{m}$, so $4\,\mathrm{K}$ and $300\,\mathrm{K}$ differ by $<1\%$, while $50\,\mathrm{mV}$ patches inflate $d_{\mathrm{stict}}$ by up to $13.4\%$ (and $n_{\mathrm{eff}}$ dips below $3.0$ near $k \sim 3\times 10^{-3}\,\mathrm{N/m}$). For soft mm-scale sensors ($1\,\mathrm{mm}^2, k=1\,\mathrm{mN/m}$), $d_{\mathrm{stict}} \approx 1.36\,\mu\mathrm{m} > d_T(300\,\mathrm{K})$ opens a $3.45\%$ Drude–Plasma gap ($1.362\,\mu\mathrm{m}$ vs. $1.317\,\mu\mathrm{m}$) and requires $\mathrm{DR}_{\mathrm{safe}} = 3.285\,\mu\mathrm{m}$ at $50\,\mathrm{mV}$ patch noise.
- **Thought 6 (T9.3 Formulation — 100 N/m Shield Mechanics & Read-Only Eöt-Wash Anchor):**  
  Verifying `9/9` files in `data/MANIFEST.sha256` read-only anchors the $4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ W/Si torsion balance at $\alpha_{95}(58\,\mu\mathrm{m}) = 0.02431$ above Kapner *et al.*'s 87-point raw residual ($\chi^2_{\mathrm{null}} = 85.5282$, $\Delta\chi^2_{S=1,58\,\mu\mathrm{m}} = 0.2526$). Modeling the intervening $t_s = 10\,\mu\mathrm{m}$ BeCu/Au foil ($L = 10\,\mathrm{mm}, T_{\mathrm{tens}} = 100\,\mathrm{N/m}, g_{\mathrm{sub}} = 12.5\,\mu\mathrm{m}$) with combined tensioned-membrane + Euler–Bernoulli stiffness $k_{\mathrm{area,eff}} = 8T_{\mathrm{tens}}/L^2 + 384 D_{\mathrm{flex}}/L^4 = 8.461\times 10^6\,\mathrm{N/m^3}$ cuts static sag from $1.756\,\mu\mathrm{m}$ to $0.1011\,\mu\mathrm{m}$, holds $4\,\mathrm{K}$ $50\,\mathrm{mV}$ bowing leakage to $9.55\times 10^{-15}\,\mathrm{Pa}$ ($7{,}523\times$ below $P_Y^{\mathrm{W-W}}(35\,\mu\mathrm{m}) = 7.182\times 10^{-11}\,\mathrm{Pa}$), and guarantees a $2.64\times 10^7\times$ sub-gap anti-stiction safety margin.
- **Thought 7 (T9.3 Optical-Kink Fix & Exact Laser-Heating Failure Boundary):**  
  *Physical modeling catch:* A discontinuous step in far-IR $\mathrm{SiO}_2$ loss $\mathrm{Im}[(\varepsilon-1)/(\varepsilon+2)]$ at $20\,\mathrm{K}$ created an artificial kink in $T_{\mathrm{int}}$ sweeps; replacing it with smooth log-$T$ interpolation between $0.01$ ($4\,\mathrm{K}$) and $0.10$ ($300\,\mathrm{K}$) preserves exact endpoint physics while exposing a smooth failure boundary at $T_{\mathrm{int}}^{\mathrm{fail}} = 89.23\,\mathrm{K}$ ($\Delta x = 1\,\mu\mathrm{m}$) and $88.91\,\mathrm{K}$ ($0.2\,\mathrm{s}$ drop), above which $\Gamma_{\mathrm{BB,em}} \propto T_{\mathrm{int}}^6$ loses decisively to $4\,\mathrm{K}$ torsion.
- **Thought 8 (Scope Fences & Stage 2 Continuity):**  
  Explicitly fence all idealizations (local Markovian dephasing without $1/f$ LO noise; planar parallel-plate Lifshitz neglecting finite-edge fringing; dark cryo XHV needing magnetic/Paul release + isoelectronic Au/Si subtraction of $a_N = 4.05\times 10^{-9}\,\mathrm{m/s^2}$).

---

## 1. T9.1: QFI Chronometric Geodesy (1 cm) & GPS-Free Navigation Scheduler

All **8/8** symbolic checks in [`t9_1_qfi_geodesy_nav_scheduler.py`](../track9_quantum_sensor_tech/t9_1_qfi_geodesy_nav_scheduler.py) pass with exact `0` residual in `SymPy`:
- **Dead-Time Generalized Escher–Huelga Law:** Maximizing $R_{\mathrm{SSS}}(T) = \frac{N C_0^2 \Omega_0^2}{2\gamma_\phi}\frac{x^2}{(x+x_d)(e^x-1+\xi_0^2)}$ ($x = 2\gamma_\phi T, x_d = 2\gamma_\phi T_d$) gives $(x+2x_d)(e^x-1+\xi_0^2) = x(x+x_d)e^x$, reducing identically to Q3's $(1-x)e^x = 1-\xi_0^2$ at $x_d = 0$.
- **Clock ($T^2$) vs. Accelerometer ($T^4$) Optimality:** For $\phi = k_{\mathrm{eff}} a T^2$, the $T_d=0$ Fisher rate scales as $g_a(x) = x^3/(e^x - 1 + \xi_0^2)$ with optimum $(3-x)e^x = 3(1-\xi_0^2)$ (at most $1.057\times$ free-$T$ gain over SQL $x_{\mathrm{SQL}}=3$, versus $e = 2.718\times$ for clocks), whereas cycle-capped navigation ($2\gamma_\phi T_{\mathrm{cap}} \ll 1$) unlocks $C_0^2 e^{x_{\mathrm{cap}}}/(e^{x_{\mathrm{cap}}}-1+\xi_0^2)$.
- **3-Cloud AION/MAGIS GGN Nulling:** Unique weights $(w_1, w_2, w_3) = (L_{23}/L_{12}, -(L_{12}+L_{23})/L_{12}, 1)$ cancel common-mode laser phase noise and linear gravity gradients identically (`0` residual), suppressing $1\,\mathrm{km}$ Rayleigh seismic GGN by **$97.05\times$** over a 2-cloud gradiometer at $L = 10\,\mathrm{m}$.

| Clock / Navigation Platform | $\xi_0^2$ | $T_{\mathrm{opt}}$ [s] | QFI Gain vs. SQL | $\sigma_y(1\,\mathrm{s})$ or $\sqrt{S_a}$ | $\tau_{1\mathrm{cm}}$ [s] or 1-hr Drift |
|---|---:|---:|---:|---:|---:|
| $^{87}\mathrm{Sr}$ Transportable ($N=2000$) | $1.00$ / $0.05$ | $1.243$ / $0.737$ | $1.000\times$ / $1.451\times$ | $1.59\times 10^{-17}$ / $1.32\times 10^{-17}$ | $212.8\,\mathrm{s}$ / $146.7\,\mathrm{s}$ |
| $^{87}\mathrm{Sr}$ Lab Lattice ($N=2\times 10^4$) | $1.00$ / $0.05$ | $2.237$ / $1.095$ | $1.000\times$ / $1.615\times$ | $3.27\times 10^{-18}$ / $2.57\times 10^{-18}$ | $8.96\,\mathrm{s}$ / $5.55\,\mathrm{s}$ |
| $^{171}\mathrm{Yb}$ Lab Lattice ($N=2\times 10^4$) | $1.00$ / $0.05$ | $2.237$ / $1.095$ | $1.000\times$ / $1.615\times$ | $2.71\times 10^{-18}$ / $2.13\times 10^{-18}$ | $6.14\,\mathrm{s}$ / $3.80\,\mathrm{s}$ |
| $^{229}\mathrm{Th}$ Ion ($N=10^3$) | $1.00$ / $0.05$ | $2.635$ / $1.067$ | $1.000\times$ / $1.727\times$ | $2.67\times 10^{-18}$ / $2.03\times 10^{-18}$ | $6.00\,\mathrm{s}$ / $3.47\,\mathrm{s}$ |
| $^{229}\mathrm{Th}:\mathrm{CaF}_2$ ($N=10^5$) | $1.00$ / $0.05$ | $2.169$ / $0.975$ | $1.000\times$ / $1.677\times$ | $3.05\times 10^{-19}$ / $2.36\times 10^{-19}$ | $0.078\,\mathrm{s}$ / $0.046\,\mathrm{s}$ |
| Tactical MEMS IMU ($50\,\mu g, 1^\circ/\mathrm{hr}$) | $1.00$ | — | — | $9.81\times 10^{-4}\,\mathrm{m/s^2/\sqrt{Hz}}$ | $1.36\times 10^5\,\mathrm{m}$ (1 hr) |
| Nav RLG/FOG IMU ($10\,\mu g, 0.005^\circ/\mathrm{hr}$) | $1.00$ | — | — | $9.81\times 10^{-5}\,\mathrm{m/s^2/\sqrt{Hz}}$ | $755.9\,\mathrm{m}$ (1 hr) |
| Cold-Atom Hybrid SQL ($n_{\mathrm{LMT}}=10$) | $1.00$ | $0.080$ | $1.000\times$ | $2.86\times 10^{-9}\,\mathrm{m/s^2/\sqrt{Hz}}$ | $4.96\,\mathrm{m}$ ($\mathrm{VRW}=3.56\times 10^{-4}\,\mathrm{m}$) |
| Cold-Atom Hybrid SSS ($n_{\mathrm{LMT}}=10, 10\,\mathrm{dB}$) | $0.10$ | $0.080$ | $5.59\times$ ($2.365\times$ ASD) | $1.21\times 10^{-9}\,\mathrm{m/s^2/\sqrt{Hz}}$ | $4.96\,\mathrm{m}$ ($\mathrm{VRW}=1.51\times 10^{-4}\,\mathrm{m}$) |
| AION-3C Map-Matched ($n_{\mathrm{LMT}}=200, 13\,\mathrm{dB}$) | $0.05$ | $0.250$ | — | $1.45\times 10^{-12}\,\mathrm{m/s^2/\sqrt{Hz}}$ | $4.50\,\mathrm{m}$ (bounded @ 1 & 4 hr) |

- **Honest Squeezing Rules & Q6 Clock-Screening Split:** Squeezing fails when contrast drops below $C_0 < e^{(x_{\mathrm{opt}}-1)/2}$ (or under Dick-effect LO aliasing), or in unwrapped dynamic navigation when platform accelerations exceed $\delta a_{\max} = \pi\xi_0/(2k_{\mathrm{eff}}T^2)$ ($0.044\,\mu g$ at $10\,\mathrm{dB}, n_{\mathrm{LMT}}=10$ vs. $0.139\,\mu g$ SQL). Moreover, Q6's Babichev Earth screening ($\mathrm{SCR}_\oplus = 2.74\times 10^{-21}, Z_t = 5.47\times 10^{20}$) suppresses bare $S=1$ ULDM clock sensitivity by $4.27\times 10^{-11}$ (blinding squeezed clocks for $m_\phi \ge 10^{-16}\,\mathrm{eV}$), whereas GR chronometric geodesy ($\Delta U/c^2$) has $\mathrm{SCR}_{\mathrm{GR}} = 1.0$.

*Figure 1:* [fig1_t91_geodesy_nav_scheduler.png](../track9_quantum_sensor_tech/figures/fig1_t91_geodesy_nav_scheduler.png) · CSV: [geodesy_navigation_schedule.csv](../track9_quantum_sensor_tech/geodesy_navigation_schedule.csv)

---

## 2. T9.2: Casimir–Lifshitz MEMS/NEMS Anti-Stiction Design Engine (4 K – 300 K)

All **6/6** SymPy pull-in and patch-saturation theorems in [`t9_2_mems_antistiction_engine.py`](../track9_quantum_sensor_tech/t9_2_mems_antistiction_engine.py) pass with exact `0` residual:
- **Exact Saddle-Node Pull-In Theorem:** For $P_{\mathrm{attr}}(d) = C_n/d^n$, equilibrium $k_{\mathrm{mech}}(d_0 - d) = A_{\mathrm{eff}} P_{\mathrm{attr}}(d)$ loses stability at $d_{\mathrm{stict}}/d_{0,\mathrm{crit}} = n/(n+1)$, giving $2/3$ ($n=2$ electrostatic), $3/4$ ($n=3$ $300\,\mathrm{K}$ thermal Casimir), and $4/5$ ($n=4$ $T=0$ quantum Casimir).
- **Q3 Lifshitz Cross-Check:** Vectorized Euler–Maclaurin Matsubara quadrature reproduces Q3 at $(35\,\mu\mathrm{m}, 4\,\mathrm{K})$ ($P_C^{\mathrm{Plasma}} = 8.636\times 10^{-10}\,\mathrm{Pa}$) and $(35\,\mu\mathrm{m}, 300\,\mathrm{K})$ ($9.224\times 10^{-9}\,\mathrm{Pa}$ Plasma vs. $4.620\times 10^{-9}\,\mathrm{Pa}$ Drude, $1.9963\times$ split).

| Geometry ($A_{\mathrm{eff}}$) | $T$ [K] | $V_{\mathrm{patch}}$ [mV] | $k_{\mathrm{mech}}$ [N/m] | $d_{\mathrm{stict}}^{\mathrm{Plasma}}$ [$\mu$m] | $d_{\mathrm{stict}}^{\mathrm{Drude}}$ [$\mu$m] | P/D Split | $\mathrm{DR}_{\mathrm{safe}}$ ($1.25\,d_{0,\mathrm{crit}}$) [$\mu$m] |
|---|---:|---:|---:|---:|---:|---:|---:|
| $100\times 100\,\mu\mathrm{m}^2$ | $4$ | $0$ / $50$ | $0.01$ | $0.3229$ / $0.3661$ | $0.3216$ / $0.3652$ | $0.40\%$ / $0.25\%$ | $0.5121$ / $0.6166$ |
| $100\times 100\,\mu\mathrm{m}^2$ | $4$ | $0$ / $50$ | $0.10$ | $0.1956$ / $0.2081$ | $0.1949$ / $0.2075$ | $0.36\%$ / $0.29\%$ | $0.3125$ / $0.3451$ |
| $100\times 100\,\mu\mathrm{m}^2$ | $300$ | $0$ / $50$ | $0.10$ | $0.1956$ / $0.2081$ | $0.1944$ / $0.2070$ | $0.62\%$ / $0.53\%$ | $0.3125$ / $0.3451$ |
| $1\times 1\,\mathrm{mm}^2$ | $4$ | $0$ / $50$ | $0.001$ | $1.3621$ / $2.0620$ | $1.3568$ / $2.0609$ | $0.39\%$ / $0.05\%$ | $2.1370$ / $3.2821$ |
| $1\times 1\,\mathrm{mm}^2$ | $300$ | $0$ / $50$ | $0.001$ | $1.3622$ / $2.0621$ | $1.3168$ / $2.0480$ | **$3.45\%$** / $0.69\%$ | $2.1399$ / $3.2848$ |

*Figure 2:* [fig2_t92_mems_antistiction_map.png](../track9_quantum_sensor_tech/figures/fig2_t92_mems_antistiction_map.png) · CSV: [mems_antistiction_map.csv](../track9_quantum_sensor_tech/mems_antistiction_map.csv)

---

## 3. T9.3: 4 K 35 µm Shielded W/Si Torsion Balance & Dark Cryo XHV Nanosphere Blueprint

- **Read-Only SHA-256 Eöt-Wash Anchor:** `9/9` files in [data/MANIFEST.sha256](../../data/MANIFEST.sha256) verified (`5` raw-byte exact including [data/eotwash/Data.txt](../../data/eotwash/Data.txt), SHA-256 `d2e1f40e1ccc786b0a9b0d55ac727513cbc36f4392e06c336d4a1e1b063f6514`). Raw 87-point Kapner *et al.* (2007) confrontation ($s_{\min} = 56.67\,\mu\mathrm{m}$) yields $\chi^2_{\mathrm{null}} = 85.5282$, $\chi^2_{\mathrm{WEKK}}(S=1, 58\,\mu\mathrm{m}) = 85.7700$ ($\Delta\chi^2 = 0.2526$), anchoring the $4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ fixed-$Q$ torsion balance at $\alpha_{95}(58\,\mu\mathrm{m}) = 0.02431$ ($5\sigma$ discovery at $2.148\times$ Lee *et al.* 2020).
- **100 N/m BeCu/Au Shield Deflection & Sub-Gap Anti-Stiction Budget ($d_{\mathrm{tot}}=35\,\mu\mathrm{m}, L=10\,\mathrm{mm}$):**

| $t_s$ ($g_{\mathrm{sub}}$) [$\mu$m] | $w_{\mathrm{grav}}$ Untens. / $100\,\mathrm{N/m}$ [$\mu$m] | $w_{\mathrm{EM}}(4\,\mathrm{K})$ [pm] | $\delta P_{\mathrm{leak}}(4\,\mathrm{K}, 50\,\mathrm{mV})$ [Pa] | $\delta P_{\mathrm{leak}}(300\,\mathrm{K}, 200\,\mathrm{mV})$ [Pa] | Spacing $e^{-t_s/58}$ | 4 K Stiction SF |
|---:|---:|---:|---:|---:|---:|---:|
| $4$ ($15.5$) | $10.977$ / $0.0405$ | $0.0254$ | $1.59\times 10^{-15}$ | $3.18\times 10^{-13}$ | $93.34\%$ | $7.31\times 10^{7}$ |
| $8$ ($13.5$) | $2.744$ / $0.0809$ | $0.0445$ | $5.29\times 10^{-15}$ | $1.07\times 10^{-12}$ | $87.12\%$ | $3.65\times 10^{7}$ |
| $10$ ($12.5$) | $1.756$ / $0.1011$ | $0.0595$ | $9.55\times 10^{-15}$ | $2.06\times 10^{-12}$ | $84.16\%$ | $2.64\times 10^{7}$ |
| $12$ ($11.5$) | $1.220$ / $0.1214$ | $0.0800$ | $1.90\times 10^{-14}$ | $4.24\times 10^{-12}$ | $81.31\%$ | $1.85\times 10^{7}$ |

- **Dark Cryo XHV Nanosphere Blueprint & Laser-Heating No-Go Boundary ($R = 100\,\mathrm{nm}$ $\mathrm{SiO}_2$):**  
  - **Where Nanospheres Fail:** Room-temperature ($300\,\mathrm{K}, \Gamma_{\mathrm{BB}} = 7.85\times 10^6\,\mathrm{s^{-1}} \implies \alpha_{95} = 1.806$) and laser-trapped cryo ($T_{\mathrm{int}} = 500\,\mathrm{K}, \Gamma_{\mathrm{BB,em}} = 8.42\times 10^7\,\mathrm{s^{-1}} \implies \alpha_{95} = 5.911$) fail by $74\times$ and $243\times$ against $4\,\mathrm{K}$ torsion ($\alpha_{95} = 0.02431$). Sweeping $T_{\mathrm{int}}$ locates the exact laser-heating failure threshold at **$T_{\mathrm{int}}^{\mathrm{fail}} = 89.23\,\mathrm{K}$** ($\Delta x = 1\,\mu\mathrm{m}$ levitated) and **$88.91\,\mathrm{K}$** ($0.2\,\mathrm{s}$ drop).
  - **Where Dark Cryo XHV Wins:** Operating strictly laser-free at $T_{\mathrm{int}} = T_{\mathrm{env}} = 4\,\mathrm{K}$, $P_{\mathrm{gas}} \le 10^{-12}\,\mathrm{Pa}$, UV-discharged $n_q = 0$, with isoelectronic Au/Si subtraction of $a_N = 4.05\times 10^{-9}\,\mathrm{m/s^2}$ ($63\times a_Y$) achieves $\alpha_{95} = 0.01256$ in a $0.2\,\mathrm{s}$ drop ($\Delta x = 50\,\mathrm{nm} > 25.1\,\mathrm{nm}$), $\alpha_{95} = 1.854\times 10^{-4}$ at $\Delta x = 1\,\mu\mathrm{m}$ (zero-$g$/dark trap), and $\alpha_{95}(\ell=5\,\mu\mathrm{m}) = 2.658\times 10^{-3}$ inside the $d < 15\,\mu\mathrm{m}$ planar-torsion crash wall (requiring $\sqrt{S_d} \le 10^{-14}\,\mathrm{m/\sqrt{Hz}}$).

*Figures 3 & 4:* [fig3_t93_shield_bom_4k_torsion.png](../track9_quantum_sensor_tech/figures/fig3_t93_shield_bom_4k_torsion.png), [fig4_t93_dark_cryo_vs_laser_nogo.png](../track9_quantum_sensor_tech/figures/fig4_t93_dark_cryo_vs_laser_nogo.png) · CSV: [cryo_torsion_nanosphere_bom.csv](../track9_quantum_sensor_tech/cryo_torsion_nanosphere_bom.csv)
