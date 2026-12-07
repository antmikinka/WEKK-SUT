# Series E1-II (Paper 14): Early-Universe Trace-Anomaly Stabilization, Realistic 20–52 μm Casimir Systematics, and the 3.4 meV Submillimeter Misalignment Dark-Matter Map

**Series E1-II** — Companion monograph (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, arXiv tarball `arxiv_e1_2.tar.gz`) backed by Lean 4 Module 28 ([`../../lean/WekkSut/SubmmDarkMatterCasimir.lean`](../../lean/WekkSut/SubmmDarkMatterCasimir.lean), **20 kernel-checked theorems**; **`408` total audited declarations**) and the pure-Lean executable engine (`wekk-submm-dm`, [`../../lean/WekkSut/SubmmDarkMatterCLI.lean`](../../lean/WekkSut/SubmmDarkMatterCLI.lean)).

## Scope & Honest Framing

- **$58.0\,\mu\mathrm{m}$ ($m_\psi = 3.40\,\mathrm{meV}$):** Low-mass survival edge of the natural $S = 1$ ($\alpha_{\mathrm{Yuk}} = 1/4$) WEKK–SUT quadratic misalignment dark-matter window next to Lee *et al.* (2020) and Tan *et al.* (2020).
- **$35\,\mu\mathrm{m}$ (and $25\,\mu\mathrm{m}$):** Proposed experimental gap housing a grounded $8\text{--}10\,\mu\mathrm{m}$ BeCu/Au Casimir & Faraday shield for static fifth-force torsion/cantilever searches—**not** a physical size of all dark matter. Matter remains deep inside the unscreened linear Yukawa regime ($\rho_W/\tilde\rho_{\mathrm{crit}} = 7.88\times 10^{-31}$), so $e^{-t_s/\ell}$ represents pure geometric spacing rather than scalar screening.

## Key Verified Results

1. **Early-Universe Cosmology & Stabilization:** Misalignment oscillations begin at $T_{\mathrm{osc}} = 898.2\,\mathrm{GeV}$ below the $p=2$ saddle-node wall ($\tilde\rho_{\mathrm{crit}}^{1/4} = 3.205\,\mathrm{TeV}$); SM radiation trace anomalies enforce a pure-$p=2$ reheating ceiling $T_{\mathrm{RH}}^{\max} = 4.16\text{--}7.40\,\mathrm{TeV}$, which is eliminated for all $T_{\mathrm{RH}}$ by either Whitney cusp exponents $p > 48/23$ or a sub-percent quartic coupling $\varepsilon = c_4 \varphi_0^2 / c_2 \ge 1/800 > \varepsilon_{\mathrm{crit}} = 1.1313\times 10^{-3}$. Exact $(3+S)^{-1}$-suppressed thermal scatter yields $\Omega_{\mathrm{th}}/\Omega_{\mathrm{DM}} = 2.33\times 10^{-19}$ ($S=1$) down to $9.29\times 10^{-23}$ ($S=1000$).
2. **Realistic $12.5\,\mu\mathrm{m}$ Sub-Gap Hardware & Cryogenic Shutdown:** Cooling from $300\,\mathrm{K}$ ($d_T = 1.2148\,\mu\mathrm{m}$, $10.67\times$ thermal Lifshitz boost at $35\,\mu\mathrm{m}$) to $4\,\mathrm{K}$ ($d_T = 91.11\,\mu\mathrm{m}$) collapses thermal Casimir enhancement alongside a model-independent $75.0\times$ Brownian torque-variance cooling ($8.66\times$ fixed-$Q$ amplitude; $273.86\times$ at $Q_{4\mathrm{K}}/Q_{300\mathrm{K}} = 10^3$). Inside $g_{\mathrm{sub}} = 12.5\,\mu\mathrm{m}$ sub-gaps ($61.47\times$ pressure jump), $100\,\mathrm{N/m}$-tensioned $8\text{--}10\,\mu\mathrm{m}$ BeCu/Au shielding limits static gravity sag to $\le 0.101\,\mu\mathrm{m}$ and keeps modulated bowing feedthrough below $3.1\times 10^{-13}\,\mathrm{Pa}$ ($\approx 200\times$ beneath the $6.045\times 10^{-11}\,\mathrm{Pa}$ Yukawa signal at $50\,\mathrm{mV}$).
3. **Complementarity Map & $0.822\,\mathrm{THz}$ Haloscopes:** Restoring exact $(3+S)/4$ coupling scaling keeps $5\sigma$ discovery upgrades along the $(m_\psi, S)$ edge near $2.145\times$--$3.125\times$ for infinite slabs ($2.146\times$--$9.372\times$ at $500\,\mu\mathrm{m}$ finite thickness). Magnetized $0.822\,\mathrm{THz}$ dish haloscopes suffer both $g/10^{-12} = 2.90\times 10^{-7}$ coupling suppression and $(v_{\mathrm{DM}}/c)^2 = 5.38\times 10^{-7}$ gradient suppression ($P_{\mathrm{CP\text{-}even}} = 7.20\times 10^{-46}\,\mathrm{W}$), while static-$E$ dishes remain breakdown-limited ($P_E \le 1.49\times 10^{-42}\,\mathrm{W}$).

## Reproducing All Checks

```bash
cd ../../lean
lake build WekkSut
lake env lean AxiomAudit.lean
# Link and execute pure-Lean CLI:
LEAN_CC=/usr/bin/clang LIBRARY_PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.14.0/lib" lake build wekk-submm-dm
./.lake/build/bin/wekk-submm-dm ../data
```

Compile this manuscript with:
```bash
tectonic main.tex
```