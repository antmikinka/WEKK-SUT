"""Master Track 10 Pipeline: Cryogenic AQFP Switch Optimizer, MQT Primary Thermometer,
<$100 DIY Buckling-Arch Memory/Harvester, and Fisher-Zero Avoidance Diagnostic.

Produces:
  - results_track10.json
  - CSV schedules (aqfp_zepto_benchmark_schedule.csv, mqt_thermometry_3rate_table.csv,
                   diy_buckling_arch_bom.csv, fisher_zero_avoidance_schedule.csv)
  - 4 publication-grade 300-DPI PNG figures under figures/
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from t10_1_aqfp_zepto_optimizer import run_t10_1
from t10_2_mqt_thermometer_and_diy_arch import SquidPrimaryThermometer, run_t10_2
from t10_3_fisher_zero_diagnostic import run_t10_3

# Publication style
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
})

NAVY = "#124E78"
CRIMSON = "#A63446"
GREEN = "#2B6E46"
AMBER = "#C97A16"
SLATE = "#4A5568"


def plot_fig1_aqfp_carnot(t10_1: Dict[str, Any], fig_dir: Path) -> Path:
    """Fig 1: T10.1 A3-Cusp Zeptojoule AQFP Switching Energy vs Landauer & Honest Carnot/DR Wall-Plug."""
    sched = t10_1["temperature_schedule_1GHz"]
    T_arr = np.array([r["T_mK"] for r in sched])
    E_rev = np.array([r["E_chip_rev_zJ"] for r in sched])
    E_irrev = np.array([r["E_chip_irrev_zJ"] for r in sched])
    E_land = np.array([r["landauer_kBTln2_zJ"] for r in sched])
    T0_arr = np.array([r["T0_mK"] for r in sched])

    freq_sw = t10_1["frequency_sweep_20mK"]
    f_arr = np.array([r["f_clk_GHz"] for r in freq_sw])
    E_f_rev = np.array([r["e_total_rev_zJ"] for r in freq_sw])
    E_f_jj = np.array([r["e_diss_jj_zJ"] for r in freq_sw])

    bms = t10_1["platform_benchmarks"]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)

    # Panel (a): Chip-level Energy vs T (10..300 mK) at 1 GHz, BER <= 1e-15
    ax = axes[0]
    ax.semilogy(T_arr, E_irrev, "o--", color=CRIMSON, ms=4, lw=1.6, label=r"Irrev. AQFP ($\mathrm{BER}\leq 10^{-15}$)")
    ax.semilogy(T_arr, E_rev, "s-", color=NAVY, ms=4, lw=1.8, label=r"Rev. AQFP ($Q_{\mathrm{tank}}=2000$)")
    ax.semilogy(T_arr, E_land, ":", color=GREEN, lw=2.0, label=r"Landauer $k_B T \ln 2$")
    T0_mean = float(np.mean(T0_arr))
    ax.axvline(T0_mean, color=AMBER, ls="-.", lw=1.3)
    ax.text(T0_mean + 6.0, 4e-4, r"$T_0 \approx 189\,\mathrm{mK}$" + "\n(MQT | Kramers)", color=AMBER, fontsize=8)
    ax.set_xlabel(r"Stage Temperature $T$ [mK]")
    ax.set_ylabel(r"Chip Energy / Op [zJ = $10^{-21}\,\mathrm{J}$]")
    ax.set_title(r"(a) 1 GHz Switch Energy ($\mathrm{BER}\leq 10^{-15}$)")
    ax.set_xlim(5, 310)
    ax.set_ylim(5e-5, 1e-1)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): Clock-frequency adiabatic scaling at 20 mK
    ax = axes[1]
    ax.loglog(f_arr, E_f_rev, "s-", color=NAVY, ms=4.5, lw=1.8, label=r"Total Rev. ($E_{\mathrm{JJ}}+E_{\mathrm{tank}}$)")
    ax.loglog(f_arr, E_f_jj, "o--", color=SLATE, ms=4, lw=1.4, label=r"JJ Quasiparticle $E_{\mathrm{JJ}}\propto f_{\mathrm{clk}}$")
    ax.axhline(freq_sw[0]["landauer_300mK_zJ"], color=GREEN, ls=":", lw=1.6, label=r"$k_B T \ln 2$ (300 mK)")
    ax.axhline(freq_sw[0]["landauer_20mK_zJ"], color=CRIMSON, ls="-.", lw=1.4, label=r"$k_B T \ln 2$ (20 mK)")
    ax.set_xlabel(r"Clock Frequency $f_{\mathrm{clk}}$ [GHz]")
    ax.set_ylabel(r"Chip Energy / Op [zJ]")
    ax.set_title(r"(b) Adiabatic $1/\tau_{\mathrm{sw}}$ Scaling ($20\,\mathrm{mK}$)")
    ax.set_ylim(1e-4, 2e-1)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (c): Honest Chip vs Carnot vs Real Cryocooler Wall-Plug Energy
    ax = axes[2]
    labels = ["AQFP\n20 mK", "AQFP\n300 mK", "AQFP\n4.2 K", "Cryo-CMOS\n4.2 K", "CMOS\n300 K"]
    x_pos = np.arange(len(labels))
    w = 0.25
    e_chip = np.array([b["E_chip_zJ"] for b in bms])
    e_carnot = np.array([b["E_wall_carnot_zJ"] for b in bms])
    e_real = np.array([b["E_wall_realistic_zJ"] for b in bms])
    ax.bar(x_pos - w, e_chip, width=w, color=NAVY, label="Chip Energy")
    ax.bar(x_pos, e_carnot, width=w, color=AMBER, label="Wall-Plug (Carnot)")
    ax.bar(x_pos + w, e_real, width=w, color=CRIMSON, label="Wall-Plug (Real DR/Cryo)")
    ax.set_yscale("log")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel(r"Energy per Logic Op [zJ]")
    ax.set_title(r"(c) Honest Chip vs. Wall-Plug Penalty")
    ax.set_ylim(1e-2, 5e9)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    out_path = fig_dir / "fig1_t10_1_aqfp_zepto_carnot.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_fig2_mqt_thermometer(t10_2: Dict[str, Any], fig_dir: Path) -> Path:
    """Fig 2: T10.2 Self-Calibrating A3-Cusp MQT Primary Millikelvin Thermometer."""
    mqt = t10_2["mqt_thermometer"]
    sweep = mqt["primary_calibration_sweep"]
    thermo = SquidPrimaryThermometer(Ic=2.0e-6, L=250e-12, C=80e-15)
    T0_mK = mqt["q2_benchmark_device"]["T0_pi_mK"]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)

    # Panel (a): Switching-flux histograms across 3 ramp rates at T = 320 mK
    ax = axes[0]
    rng = np.random.default_rng(2026102)
    colors = [NAVY, GREEN, CRIMSON]
    for r_val, col in zip(mqt["ramp_rates_rad_s"], colors):
        s = thermo.sample_switching_flux(320.0, r_val, 4000, rng)
        ax.hist(s * 1e3, bins=32, density=True, alpha=0.45, color=col, edgecolor=col, lw=0.8, label=rf"$\dot{{\phi}}={r_val:.0f}\,\mathrm{{rad/s}}$")
    ax.axvline(thermo.dphi_crit * 1e3, color="black", ls="--", lw=1.2, label=rf"Spinodal $\delta\phi_c={thermo.dphi_crit*1e3:.1f}\,\mathrm{{mrad}}$")
    ax.set_xlabel(r"Switching Flux Offset $\delta\phi_{\mathrm{sw}}$ [mrad]")
    ax.set_ylabel(r"Probability Density [$\mathrm{mrad}^{-1}$]")
    ax.set_title(r"(a) 3-Rate Switching Histograms ($320\,\mathrm{mK}$)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): 3-rate Kurkijarvi extrapolation (delta_crit - <dphi>)^(3/2) vs ln(r)
    ax = axes[1]
    ln_r = np.log(np.array(mqt["ramp_rates_rad_s"]))
    for idx_T, col in [(2, NAVY), (4, GREEN), (6, CRIMSON)]:
        row = sweep[idx_T]
        d32 = np.array([
            max(1e-8, thermo.dphi_crit - row["mean_dphi_r5"]) ** 1.5,
            max(1e-8, thermo.dphi_crit - row["mean_dphi_r50"]) ** 1.5,
            max(1e-8, thermo.dphi_crit - row["mean_dphi_r500"]) ** 1.5,
        ])
        ax.plot(ln_r, d32 * 1e3, "o-", color=col, ms=5, lw=1.6, label=rf"$T={row['T_true_mK']:.0f}\,\mathrm{{mK}}$")
    ax.set_xlabel(r"$\ln(\dot{\phi}_{\mathrm{ext}}\;/\;\mathrm{rad\,s^{-1}})$")
    ax.set_ylabel(r"$(\delta\phi_c - \langle\delta\phi\rangle)^{3/2}\times 10^3$")
    ax.set_title(r"(b) Kurkijärvi $A_3$-Spinodal Extrapolation")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (c): Primary Temperature Accuracy (%) vs T, showing T0 MQT saturation fence & low-T0 sensor
    ax = axes[2]
    T_vals = np.array([r["T_true_mK"] for r in sweep])
    err_vals = np.array([r["rel_err_pct"] for r in sweep])
    low_ext = mqt["low_T0_shunted_extension_mK"]
    T_low = np.array([r["T_true_mK"] for r in low_ext["rows"]])
    err_low = np.array([r["rel_err_pct"] for r in low_ext["rows"]])

    ax.semilogy(T_vals, err_vals, "s-", color=NAVY, ms=5, lw=1.8, label=rf"Nb rf-SQUID ($T_0={T0_mK:.1f}\,\mathrm{{mK}}$)")
    ax.semilogy(T_low, err_low, "o--", color=GREEN, ms=5, lw=1.6, label=rf"Shunted $2\,\mathrm{{pF}}$ ($T_0={low_ext['T0_mK']:.1f}\,\mathrm{{mK}}$)")
    ax.axhline(1.0, color=CRIMSON, ls=":", lw=1.8, label=r"$1\%$ Primary Accuracy Target")
    ax.axvline(T0_mK, color=AMBER, ls="-.", lw=1.4)
    ax.text(T0_mK + 10.0, 0.006, r"$T_0=195.88\,\mathrm{mK}$" + "\n(MQT Floor)", color=AMBER, fontsize=8)
    ax.set_xlabel(r"True Stage Temperature $T_{\mathrm{true}}$ [mK]")
    ax.set_ylabel(r"Relative Thermometry Error $|T_{\mathrm{MLE}}-T|/T$ [%]")
    ax.set_title(r"(c) Self-Calibrated 3-Rate MLE Accuracy")
    ax.set_xlim(40, 410)
    ax.set_ylim(3e-3, 5e0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    out_path = fig_dir / "fig2_t10_2_mqt_thermometer_3rate.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_fig3_diy_arch(t10_2: Dict[str, Any], fig_dir: Path) -> Path:
    """Fig 3: T10.2 <$100 DIY Buckling-Arch Mechanical Memory & Vibration Energy Harvester."""
    arch = t10_2["diy_buckling_arch"]
    hyst = arch["hysteresis_loop"]
    b_sc = arch["spinodal_barrier_scaling"]
    harv = arch["harvester_sweep"]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)

    # Panel (a): 1-bit mechanical memory snap-through hysteresis
    ax = axes[0]
    ax.plot(hyst["F_up_mN"], hyst["q_up_mm"], "-", color=NAVY, lw=2.0, label="Ramp Up ($-F \\to +F$)")
    ax.plot(hyst["F_dn_mN"], hyst["q_dn_mm"], "--", color=CRIMSON, lw=1.8, label="Ramp Down ($+F \\to -F$)")
    F_sp = hyst["F_spin_analytic_mN"]
    ax.axvline(+F_sp, color=AMBER, ls=":", lw=1.3)
    ax.axvline(-F_sp, color=AMBER, ls=":", lw=1.3, label=rf"$F_{{\mathrm{{spin}}}}=\pm {F_sp:.1f}\,\mathrm{{mN}}$")
    ax.set_xlabel(r"Transverse Bias Force $F_{\mathrm{bias}}$ [mN]")
    ax.set_ylabel(r"Midspan Deflection $q$ [mm]")
    ax.set_title(r"(a) 1-Bit Mechanical Memory Hysteresis")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): Spinodal barrier delta^(3/2) scaling
    ax = axes[1]
    dF_frac = np.array([r["delta_F_over_Fspin"] for r in b_sc])
    dU_num = np.array([r["dU_num_uJ"] for r in b_sc])
    dU_as = np.array([r["dU_asymp_uJ"] for r in b_sc])
    ax.loglog(dF_frac, dU_num, "s", color=NAVY, ms=6, label="Exact Quartic Barrier")
    ax.loglog(dF_frac, dU_as, "-", color=CRIMSON, lw=1.6, label=r"$A_3$ Spinodal $\propto (F_{\mathrm{spin}}-F)^{3/2}$")
    ax.set_xlabel(r"Normalized Distance $(F_{\mathrm{spin}} - F_{\mathrm{bias}})/F_{\mathrm{spin}}$")
    ax.set_ylabel(r"Snap-Through Barrier $\Delta U$ [$\mu$J]")
    ax.set_title(r"(b) Exact $\delta^{3/2}$ Spinodal Barrier Law")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (c): Broadband Vibration Harvester Power (Bistable vs Linear)
    ax = axes[2]
    f_arr = np.array([r["f_drive_Hz"] for r in harv])
    p_bi = np.array([r["P_bistable_mW"] for r in harv])
    p_lin = np.array([r["P_linear_mW"] for r in harv])
    ax.plot(f_arr, p_bi, "s-", color=GREEN, ms=4, lw=1.9, label="Bistable $A_3$-Arch Harvester")
    ax.plot(f_arr, p_lin, "o--", color=SLATE, ms=4, lw=1.5, label="Linear Monostable Baseline")
    ax.axvspan(12, 30, color=AMBER, alpha=0.10, label=rf"Off-res gain ${arch['off_resonance_power_gain_12_30Hz']:.1f}\times$")
    ax.set_xlabel(r"Base Drive Frequency $f_{\mathrm{drive}}$ [Hz]")
    ax.set_ylabel(r"Harvested Electrical Power [mW]")
    ax.set_title(rf"(c) Harvester (BOM {arch['total_bom_usd']:.0f} USD < 100 USD)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    out_path = fig_dir / "fig3_t10_2_diy_buckling_arch.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_fig4_fisher_zero(t10_3: Dict[str, Any], fig_dir: Path) -> Path:
    """Fig 4: T10.3 Qubit-Bath Fisher-Zero Blind-Spot Diagnostic & Avoidance Schedule."""
    scans = t10_3["kr_scans"]
    x_star = t10_3["x_star"]
    disp = t10_3["dispersive_detuning_scan"]["curve"]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)

    # Panel (a): Exact Dissipative SLD QFI across x_b showing F_Q(x_*)=0 blind spot
    ax = axes[0]
    for key, col, lbl in [
        ("lam_0.00", NAVY, r"$\tilde{\lambda}=0.00$"),
        ("lam_0.25", GREEN, r"$\tilde{\lambda}=0.25$"),
        ("lam_0.60", CRIMSON, r"$\tilde{\lambda}=0.60$"),
    ]:
        c = scans[key]["curve"]
        xs = np.array([r["x_b"] for r in c])
        fqs = np.array([max(r["FQ_SSS_enhanced"], 1e-8) for r in c])
        ax.semilogy(xs, fqs, lw=1.8, color=col, label=lbl)
    ax.axvline(x_star, color="black", ls="--", lw=1.3)
    ax.text(x_star + 0.06, 2e-7, rf"$x_*={x_star:.4f}$" + "\n(Fisher-Zero)", fontsize=8)
    ax.set_xlabel(r"Control Coordinate $x_b$")
    ax.set_ylabel(r"SSS-Enhanced SLD QFI $F_Q(x_b)$")
    ax.set_title(r"(a) Dissipative Qubit-Bath Fisher-Zero")
    ax.set_ylim(1e-8, 3e0)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): Relative CRLB error at M=1000 vs 5% budget + two-point modulation lift
    ax = axes[1]
    c0 = scans["lam_0.00"]["curve"]
    xs0 = np.array([r["x_b"] for r in c0])
    crlb0 = np.array([min(r["rel_CRLB_M1000"] * 100.0, 200.0) for r in c0])
    ax.semilogy(xs0, crlb0, lw=1.9, color=NAVY, label=r"Unmodulated ($\tilde\lambda=0$)")
    ax.axhline(5.0, color=CRIMSON, ls=":", lw=1.7, label=r"$5\%$ Target Budget")
    bw = scans["lam_0.00"]["blind_window"]
    ax.axvspan(bw[0], bw[1], color=CRIMSON, alpha=0.12, label=rf"Flagged Blind [{bw[0]:.2f}, {bw[1]:.2f}]")
    # Plot two-point modulation recovery point right at x_*
    mod_pt = scans["lam_0.00"]["two_point_modulation_at_x_star"][-1]
    ax.plot([x_star], [mod_pt["rel_CRLB_at_xstar"] * 100.0], "*", color=GREEN, ms=10,
            label=rf"2-Pt Mod $\delta x={mod_pt['delta_x_mod']:.2f}$ ({mod_pt['rel_CRLB_at_xstar']*100:.2f}%)")
    ax.set_xlabel(r"Control Coordinate $x_b$")
    ax.set_ylabel(r"Relative CRLB $\sigma_x / x$ ($M=1000$) [%]")
    ax.set_title(r"(b) Blind-Spot Exclusion & Modulated Lift")
    ax.set_ylim(0.5, 250.0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel (c): Dispersive Resonator-Qubit Detuning Blind Spot at delta_r = 1
    ax = axes[2]
    drs = np.array([r["delta_r"] for r in disp])
    fqd = np.array([max(r["FQ_disp_SLD"], 1e-8) for r in disp])
    ax.semilogy(drs, fqd, lw=1.9, color=AMBER, label=r"Dispersive SLD $F_Q(\delta_r)$")
    ax.axvline(1.0, color="black", ls="--", lw=1.3)
    ax.text(1.05, 5e-7, r"$\delta_r = \Delta_r/(\kappa_r/2) = 1$" + "\n(Readout Blind Spot)", fontsize=8)
    ax.set_xlabel(r"Normalized Detuning $\delta_r = 2\Delta_r / \kappa_r$")
    ax.set_ylabel(r"Dispersive Readout SLD QFI $F_Q(\delta_r)$")
    ax.set_title(r"(c) Resonator-Detuning Fisher-Zero ($\delta_r=1$)")
    ax.set_ylim(1e-8, 2e0)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    out_path = fig_dir / "fig4_t10_3_fisher_zero_diagnostic.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    fig_dir = base_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    print("Running T10.1 AQFP Zeptojoule Optimizer & Carnot Benchmark...")
    res_10_1 = run_t10_1(base_dir)
    print("Running T10.2 MQT Primary Thermometer & DIY Buckling Arch...")
    res_10_2 = run_t10_2(base_dir)
    print("Running T10.3 Fisher-Zero Diagnostic & Avoidance Scheduler...")
    res_10_3 = run_t10_3(base_dir)

    print("Generating 300-DPI Track 10 figures...")
    f1 = plot_fig1_aqfp_carnot(res_10_1, fig_dir)
    f2 = plot_fig2_mqt_thermometer(res_10_2, fig_dir)
    f3 = plot_fig3_diy_arch(res_10_2, fig_dir)
    f4 = plot_fig4_fisher_zero(res_10_3, fig_dir)

    ledger = {
        "track": "track10_cryo_cusp_tech",
        "symbolic_summary": {
            "t10_1_all_zero": res_10_1["symbolic"]["all_zero_residuals"],
            "t10_1_count": len(res_10_1["symbolic"]["residuals"]),
            "t10_2_all_zero": res_10_2["symbolic"]["all_zero_residuals"],
            "t10_2_count": len(res_10_2["symbolic"]["residuals"]),
            "t10_3_all_zero": res_10_3["symbolic"]["all_zero_residuals"],
            "t10_3_count": len(res_10_3["symbolic"]["residuals"]),
            "total_zero_residual_proofs": (
                len(res_10_1["symbolic"]["residuals"])
                + len(res_10_2["symbolic"]["residuals"])
                + len(res_10_3["symbolic"]["residuals"])
            ),
        },
        "figures": [
            str(f1.relative_to(base_dir).as_posix()),
            str(f2.relative_to(base_dir).as_posix()),
            str(f3.relative_to(base_dir).as_posix()),
            str(f4.relative_to(base_dir).as_posix()),
        ],
        "t10_1": res_10_1,
        "t10_2": res_10_2,
        "t10_3": res_10_3,
    }
    out_json = base_dir / "results_track10.json"
    out_json.write_text(json.dumps(ledger, indent=2), encoding="utf-8")
    print(f"Saved {out_json} (total SymPy proofs: {ledger['symbolic_summary']['total_zero_residual_proofs']}).")


if __name__ == "__main__":
    main()
