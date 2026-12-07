# Series E1-III (Paper 13) — Pre-Registered Optical/Nuclear Clock Cross-Correlation, Long-Baseline Atom Gradiometer, and Casimir-Shielded Submillimeter Discovery Protocols

Self-contained LaTeX manuscript (`main.tex`, `references.bib`, `main.bbl`, `main.pdf`, and standalone `arxiv_e1_3.tar.gz`) with four native vector TikZ figures and zero Python dependencies.

## Scope

Translates the surviving WEKK--SUT parameter windows from **Series P1-I**, **P1-II**, **S1-I**, and **E1-I** into executable, kernel-verified laboratory discovery and veto protocols (synced directly to **Series E1-II** for $12.5\,\mu\mathrm{m}$ sub-gap, Brownian $75\times$ variance vs. $Q=10^3$ gain, and $(3+S)/4$ complementarity):

1. **Optical--Nuclear Clock Network Cross-Correlation (`²²⁹Th / ⁸⁷Sr`):** Gaussian spatial coherence `C_DM(D) > 1 - 10⁻⁶` across Earth fiber links (`1415 km` PTB--SYRTE and global baselines), `√N_seg` cross-PSD noise suppression, Beeks (`2025`) species ratio veto `K_Th/2 ∈ [1800, 4100]`, exact coherent-to-incoherent Allan crossover `(T τ_coh)^{1/4}`, and `N_bins = 10⁶` Bonferroni look-elsewhere thresholds (`z_thresh = 28.88`).
2. **Long-Baseline Atom Gradiometers (`AION / MAGIS / AEDGE`):** Common-mode laser phase noise rejection bridged to `LeanThClock`'s `intervalIntegral` transfer function, LMT scaling curves (`AION-10` to `AEDGE`), Newtonian seismic `GGN ~ f⁻⁴` corner vs. 3-cloud linear gradient nulling and space bypass, and full-rank `2×2` `²²⁹Th + ⁸⁷Sr` `(d_e, d_{m_e})` Jacobian separation (`det J = K_Th`).
3. **Submillimeter `3.4 meV` (`ℓ ≈ 58 μm`) Short-Range Gravity Protocol:** Exact `intervalIntegral` finite-slab Yukawa pressure & tungsten/silicon `(19.3/2.33)² > 68×` gain, `10 μm` BeCu/Au Faraday shield inside `35 μm` gap (`12.5 μm` sub-gaps, `84.16%` unscreened geometric spacing, `61.47×` sub-gap pressure / `≤ 3.0×10⁻¹³ Pa` bowing feedthrough), `4 K` cryogenic cooling (`75.0×` model-independent thermal variance reduction / `273.86×` at `Q_{4K}/Q_{300K} = 10³`), exact Lee (`2020`) upgrade factors at `52 μm` (`1.129×` 95% CL, `2.880×` 5σ) and `35 μm` (`2.148×` at `S=1`, synced to Series E1-II's `(3+S)/4` complementarity for `S > 1`), plus Au/Si isoelectronic subtraction.
4. **4-Gate Blind-Injection Protocol:** Monotone Neyman--Pearson power (`≥ 95%`), formal zero mimic leakage across local glitches and common-mode drifts, and live `2,000`-trial pure-Lean Monte Carlo verification (`98.70%` ULDM power, `0.00%` false-positive leakage).

## Build & Verify

```bash
cd papers/paper13_pre_registered_discovery_protocols
tectonic main.tex

cd ../../lean
lake build WekkSut && lake env lean AxiomAudit.lean
lake env lean --run WekkSut/ProtocolSimulatorCLI.lean
```

Backed by `18` protocol theorems in [`../../lean/WekkSut/ClockInterferometerTorsionProtocol.lean`](../../lean/WekkSut/ClockInterferometerTorsionProtocol.lean) within our **`420`-declaration, `30`-module** audited suite (`0 sorry`, `0` custom axioms).
