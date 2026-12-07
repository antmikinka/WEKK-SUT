"""Master Runner & 300-DPI Figure Generator for Track 9 (Quantum Sensor Engineering).

Executes:
  - T9.1: QFI-Optimal Chronometric Geodesy (1 cm) & GPS-Free Navigation Scheduler
  - T9.2: Casimir-Lifshitz MEMS/NEMS Anti-Stiction Design Engine (4 K - 300 K)
  - T9.3: 4 K 35 um Shielded W/Si Torsion Balance & Dark Cryo XHV Nanosphere Blueprint

Saves:
  - `results_track9.json`
  - `geodesy_navigation_schedule.csv`, `mems_antistiction_map.csv`, `cryo_torsion_nanosphere_bom.csv`
  - 4 publication-grade 300-DPI PNG figures in `figures/`
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from t9_1_qfi_geodesy_nav_scheduler import run_t91
from t9_2_mems_antistiction_engine import run_t92
from t9_3_cryo_torsion_nanosphere_blueprint import run_t93


def _style_matplotlib() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "figure.titlesize": 11.5,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "lines.linewidth": 1.8,
    })


def plot_fig1_t91(res91: Dict[str, Any], out_path: Path) -> None:
    """Fig 1: QFI Geodesy Scheduler (tau_{1cm} & dead-time ceiling) + 3-Cloud GGN & Nav Drift."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))

    # Panel (a): Averaging time tau_{1cm} vs squeezing across clocks
    ax = axes[0]
    rows = res91["chronometric_geodesy"]["schedule_rows"]
    clocks = [
        ("Sr-87 Transportable Geodesy", "#124E78", "-o"),
        ("Sr-87 Optical Lattice (Lab)", "#2B6E46", "-s"),
        ("Yb-171 Optical Lattice (Lab)", "#B07D2B", "-^"),
        ("Th-229 Nuclear Ion Clock", "#A63446", "--D"),
        ("Th-229:CaF2 Solid-State", "#5B3A70", "-v"),
    ]
    for cname, col, fmt in clocks:
        sub = [r for r in rows if r["clock"] == cname]
        sub.sort(key=lambda r: r["squeezing_dB"])
        dbs = [r["squeezing_dB"] for r in sub]
        taus = [r["tau_1cm_s"] for r in sub]
        ax.semilogy(dbs, taus, fmt, color=col, markersize=4.8, label=cname.replace(" Optical Lattice", "").replace(" Nuclear", ""))

    ax.axhline(3600.0, color="#555555", linestyle=":", linewidth=1.2)
    ax.text(18.5, 4300.0, "1 hr", fontsize=8, color="#555555", ha="right")
    ax.axhline(60.0, color="#555555", linestyle=":", linewidth=1.2)
    ax.text(18.5, 72.0, "1 min", fontsize=8, color="#555555", ha="right")
    ax.set_xlabel(r"Initial Spin Squeezing $-10\log_{10}(\xi_0^2)$ [dB]")
    ax.set_ylabel(r"1-cm Geodesy Averaging Time $\tau_{1\mathrm{cm}}$ [s]")
    ax.set_title(r"(a) 1-cm Chronometric Geodesy ($\Delta f/f = 1.091\times 10^{-18}$)")
    ax.set_xlim(-0.5, 20.8)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): GPS-Free Navigation 1-hr & 4-hr Position Drift + 3-Cloud GGN inset info
    ax = axes[1]
    nav = res91["gps_free_navigation"]["navigation_drift_comparison"]
    short_names = [
        "MEMS\nIMU",
        "Nav RLG/\nFOG",
        "Atom SQL\n($n_{\\mathrm{LMT}}=10$)",
        "Atom SSS\n(10 dB)",
        "AION-3C\nMap-Match",
    ]
    x_pos = np.arange(len(nav))
    w = 0.35
    d1 = [n["drift_1hr_m"] for n in nav]
    d4 = [n["drift_4hr_m"] for n in nav]
    ax.bar(x_pos - w / 2, d1, width=w, color="#124E78", label="1-hr Drift [m]")
    ax.bar(x_pos + w / 2, d4, width=w, color="#A63446", label="4-hr Drift [m]")
    ax.set_yscale("log")
    ax.set_ylim(1e-1, 2e6)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(short_names, fontsize=8.0)
    ax.set_ylabel("GPS-Denied Position Drift [m]")
    ax.set_title("(b) GPS-Free Navigation Drift & 3-Cloud GGN Nulling")
    for idx_v, val in enumerate(d1):
        ax.text(idx_v - w / 2, val * 1.35, f"{val:.1f}" if val < 100 else f"{val:.0e}", ha="center", va="bottom", fontsize=7.0, color="#124E78")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Annotate 3-cloud GGN suppression benchmark inside panel (b)
    ggn_10m_1km = [
        r["suppression_factor_3C_over_2C"]
        for r in res91["gps_free_navigation"]["ggn_3cloud_suppression"]
        if abs(r["L_m"] - 10.0) < 1e-6 and 900.0 <= r["lambda_R_m"] <= 1150.0
    ][0]
    ax.text(
        0.97, 0.72,
        f"3-Cloud GGN Nulling:\n$L=10\\,\\mathrm{{m}}, \\lambda_R\\approx 1\\,\\mathrm{{km}}$\n$\\Rightarrow {ggn_10m_1km:.0f}\\times$ over 2-cloud",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F9FB", edgecolor="#124E78", alpha=0.92),
    )

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_t92(res92: Dict[str, Any], out_path: Path) -> None:
    """Fig 2: Casimir-Lifshitz MEMS/NEMS Anti-Stiction Critical Pull-In Gaps (4 K vs 300 K)."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fc = res92["design_map"]["fine_pullin_curves_100um2"]
    k_arr = np.array(fc["k_mech_N_m"])
    c = fc["curves"]

    # Panel (a): d_stict(k_mech, T) Drude vs Plasma at 4 K and 300 K (V_p = 0 & 50 mV)
    ax = axes[0]
    ax.loglog(k_arr, c["T300K_Vp0mV_plasma"]["d_stict_um"], "-", color="#A63446", label="300 K Plasma ($V_p=0$)")
    ax.loglog(k_arr, c["T300K_Vp0mV_drude"]["d_stict_um"], "--", color="#D96B27", label="300 K Drude ($V_p=0$)")
    ax.loglog(k_arr, c["T4K_Vp0mV_plasma"]["d_stict_um"], "-", color="#124E78", label="4 K Plasma ($V_p=0$)")
    ax.loglog(k_arr, c["T4K_Vp0mV_drude"]["d_stict_um"], ":", color="#2B6E46", linewidth=2.1, label="4 K Drude ($V_p=0$)")
    ax.loglog(k_arr, c["T300K_Vp50mV_plasma"]["d_stict_um"], "-.", color="#5B3A70", label="300 K Plasma + 50 mV Patch")
    ax.set_xlabel(r"Spring Constant $k_{\mathrm{mech}}$ [N/m] ($A_{\mathrm{eff}} = 100\times 100\,\mu\mathrm{m}^2$)")
    ax.set_ylabel(r"Critical Pull-In Gap $d_{\mathrm{stict}}$ [$\mu\mathrm{m}$]")
    ax.set_title("(a) MEMS Pull-In Gap: Lifshitz (Drude/Plasma) + Patch")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): Effective pull-in exponent n_eff & pull-in ratio d_stict/d_{0,crit}
    ax = axes[1]
    ax.semilogx(k_arr, c["T300K_Vp0mV_plasma"]["n_eff"], "-", color="#A63446", label="300 K Plasma $n_{\\mathrm{eff}}$")
    ax.semilogx(k_arr, c["T300K_Vp0mV_drude"]["n_eff"], "--", color="#D96B27", label="300 K Drude $n_{\\mathrm{eff}}$")
    ax.semilogx(k_arr, c["T4K_Vp0mV_plasma"]["n_eff"], "-", color="#124E78", label="4 K Plasma $n_{\\mathrm{eff}}$")
    ax.semilogx(k_arr, c["T300K_Vp50mV_plasma"]["n_eff"], "-.", color="#5B3A70", label="300 K + 50 mV Patch")
    ax.axhline(4.0, color="#124E78", linestyle=":", linewidth=1.1)
    ax.text(1.5e-4, 4.03, "$n=4$ Quantum Casimir ($d_{\\mathrm{stict}}/d_0=4/5$)", fontsize=7.6, color="#124E78")
    ax.axhline(3.0, color="#A63446", linestyle=":", linewidth=1.1)
    ax.text(1.5e-4, 3.03, "$n=3$ Thermal Casimir ($d_{\\mathrm{stict}}/d_0=3/4$)", fontsize=7.6, color="#A63446")
    ax.axhline(2.0, color="#5B3A70", linestyle=":", linewidth=1.1)
    ax.text(1.5e-4, 2.04, "$n=2$ Patch Near-Field ($2/3$)", fontsize=7.6, color="#5B3A70")
    ax.set_ylim(1.85, 4.35)
    ax.set_xlabel(r"Spring Constant $k_{\mathrm{mech}}$ [N/m]")
    ax.set_ylabel(r"Effective Force Exponent $n_{\mathrm{eff}} = -\mathrm{d}\ln P/\mathrm{d}\ln d$")
    ax.set_title("(b) Exact Saddle-Node Exponent Crossover ($2/3 \\to 3/4 \\to 4/5$)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_t93(res93: Dict[str, Any], out_path: Path) -> None:
    """Fig 3: 100 N/m BeCu/Au Shield Deflection/Leakage Budget & Eot-Wash Calibration Anchor."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    sweep = res93["shield_100Nm_budget"]["shield_sweep"]
    ts = [s["t_s_um"] for s in sweep]

    # Panel (a): Dynamic bowing leakage feedthrough vs Yukawa signal & 4 K / 300 K
    ax = axes[0]
    py_ww = res93["shield_100Nm_budget"]["P_Yukawa_W_W_35um_S1_Pa"]
    py_wsi = res93["shield_100Nm_budget"]["P_Yukawa_W_Si_35um_S1_Pa"]
    ax.semilogy(ts, [s["dP_leak_4K_50mV_Pa"] for s in sweep], "-o", color="#124E78", label=r"4 K, $50\,\mathrm{mV}$ Patch Leakage")
    ax.semilogy(ts, [s["dP_leak_300K_50mV_Pa"] for s in sweep], "-s", color="#B07D2B", label=r"300 K, $50\,\mathrm{mV}$ Patch Leakage")
    ax.semilogy(ts, [s["dP_leak_300K_200mV_Pa"] for s in sweep], "--^", color="#A63446", label=r"300 K, $200\,\mathrm{mV}$ Dirty Foil")
    ax.axhline(py_ww, color="#2B6E46", linestyle="-", linewidth=1.8, label=r"WEKK Yukawa $P_Y^{\mathrm{W-W}}$ ($S=1, 35\,\mu\mathrm{m}$)")
    ax.axhline(py_wsi, color="#2B6E46", linestyle=":", linewidth=1.6, label=r"WEKK Yukawa $P_Y^{\mathrm{W-Si}}$ ($S=1, 35\,\mu\mathrm{m}$)")
    ax.axvspan(8.0, 10.0, color="#2B6E46", alpha=0.12, label=r"Optimal Shield ($8$--$10\,\mu\mathrm{m}$)")
    ax.set_xlabel(r"BeCu/Au Shield Thickness $t_s$ [$\mu\mathrm{m}$] ($d_{\mathrm{tot}}=35\,\mu\mathrm{m}, T_{\mathrm{tens}}=100\,\mathrm{N/m}$)")
    ax.set_ylabel(r"Leakage Pressure $\delta P_{\mathrm{leak}}$ vs. Signal [Pa]")
    ax.set_title("(a) Sub-Gap Bowing Feedthrough vs. Yukawa Signal")
    ax.set_ylim(2e-15, 3e-10)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.3)

    # Panel (b): Static gravity sag (untensioned vs 100 N/m) & sub-gap anti-stiction safety factor
    ax = axes[1]
    ax.semilogy(ts, [s["w_grav_untens_um"] for s in sweep], "--o", color="#A63446", label="Untensioned Clamped Sag [$\\mu$m]")
    ax.semilogy(ts, [s["w_grav_100Nm_um"] for s in sweep], "-s", color="#124E78", label="$100\\,\\mathrm{N/m}$ Tensioned Sag [$\\mu$m]")
    ax.axhline(1.0, color="#555555", linestyle=":", linewidth=1.1)
    ax.text(4.1, 1.15, "$1.0\\,\\mu\\mathrm{m}$ Clearance Budget", fontsize=7.6, color="#555555")
    ax.set_xlabel(r"BeCu/Au Shield Thickness $t_s$ [$\mu\mathrm{m}$]")
    ax.set_ylabel(r"Gravity Sag $w_{\mathrm{grav}}$ [$\mu\mathrm{m}$]")
    ax.set_title("(b) Foil Gravity Sag & Sub-Gap Anti-Stiction Margin")
    ax.set_ylim(2e-2, 30.0)

    ax2 = ax.twinx()
    ax2.plot(ts, [s["stiction_safety_4K"] / 1e6 for s in sweep], "-^", color="#2B6E46", label=r"4 K Anti-Stiction SF [$\times 10^6$]")
    ax2.set_ylabel(r"4 K Sub-Gap Anti-Stiction Safety Factor [$\times 10^6$]", color="#2B6E46")
    ax2.tick_params(axis="y", labelcolor="#2B6E46")
    ax2.grid(False)

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper center", frameon=True, framealpha=0.92, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_t93(res93: Dict[str, Any], out_path: Path) -> None:
    """Fig 4: Dark Cryo XHV Nanosphere vs Laser-Heated / Room-T No-Go & Torsion Benchmark."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    bn = res93["boms_and_nanosphere_boundary"]
    ew = res93["eotwash_manifest_anchor"]
    alpha_4k_tor = ew["alpha95_4K_35um_fixedQ_58um"]
    alpha_lee = ew["alpha95_Lee2020_58um"]

    # Panel (a): Internal-temperature thermal emission failure boundary T_int^fail
    ax = axes[0]
    sw = bn["T_int_sweep"]
    t_arr = [r["T_int_K"] for r in sw]
    a_1um = [r["alpha95_1um_lev"] for r in sw]
    a_drop = [r["alpha95_50nm_drop"] for r in sw]
    ax.loglog(t_arr, a_1um, "-", color="#124E78", label=r"Dark Cryo XHV ($T_{\mathrm{env}}=4\,\mathrm{K}, \Delta x=1\,\mu\mathrm{m}$)")
    ax.loglog(t_arr, a_drop, "--", color="#5B3A70", label=r"Cryo Drop $0.2\,\mathrm{s}$ ($\Delta x=50\,\mathrm{nm}$)")
    ax.axhline(alpha_4k_tor, color="#2B6E46", linestyle="-", linewidth=1.7, label=f"4 K 35 $\\mu$m Torsion ($\\alpha_{{95}}={alpha_4k_tor:.4f}$)")
    ax.axhline(0.25, color="#A63446", linestyle=":", linewidth=1.6, label=r"WEKK-SUT $S=1$ ($\alpha = 0.25$)")
    ax.axvline(bn["T_int_fail_1um_K"], color="#D96B27", linestyle="-.", linewidth=1.3)
    ax.text(
        bn["T_int_fail_1um_K"] * 1.08, 2.0e-3,
        f"$T_{{\\mathrm{{int}}}}^{{\\mathrm{{fail}}}} = {bn['T_int_fail_1um_K']:.1f}\\,\\mathrm{{K}}$\n(Laser-heating limit)",
        fontsize=7.7, color="#D96B27",
    )
    ax.set_xlabel(r"Nanosphere Internal Temperature $T_{\mathrm{int}}$ [K]")
    ax.set_ylabel(r"95% CL Yukawa Reach $\alpha_{95}(58\,\mu\mathrm{m}, 10^5\,\mathrm{s})$")
    ax.set_title("(a) Laser-Heating Failure Boundary ($\\Gamma_{\\mathrm{BB,em}} \\propto T_{\\mathrm{int}}^6$)")
    ax.set_ylim(8e-5, 20.0)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel (b): Architecture comparison bar chart
    ax = axes[1]
    reg = bn["nanosphere_regimes"]
    labels = [
        "Laser-Trapped\n(500 K int.)",
        "Room-Temp\n(300 K)",
        "Lee et al.\n(2020) 52um",
        "4 K 35 um\nTorsion",
        "Dark Cryo\nDrop 0.2s",
        "Dark Cryo\nLev. 1um",
    ]
    vals = [
        reg["Laser_Trapped_Cryo_500K"]["alpha_95_1e5s"],
        reg["Room_Temp_300K"]["alpha_95_1e5s"],
        alpha_lee,
        alpha_4k_tor,
        reg["Dark_Cryo_XHV_Drop_0p2s"]["alpha_95_1e5s"],
        reg["Dark_Cryo_XHV_Lev_1um"]["alpha_95_1e5s"],
    ]
    colors = ["#A63446", "#D96B27", "#7A7A7A", "#2B6E46", "#124E78", "#1B7F9E"]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, vals, color=colors, width=0.62)
    ax.set_yscale("log")
    ax.axhline(0.25, color="#A63446", linestyle="--", linewidth=1.3, label="WEKK-SUT $S=1$ ($\\alpha=0.25$)")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel(r"$\alpha_{95}(58\,\mu\mathrm{m})$ (Lower = Better)")
    ax.set_title("(b) Architecture Showdown: Dark Cryo XHV vs. Failures")
    ax.set_ylim(5e-5, 40.0)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.25, f"{v:.2e}" if v < 1e-2 or v >= 10 else f"{v:.3f}",
                ha="center", va="bottom", fontsize=7.2)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _style_matplotlib()
    out_dir = Path(__file__).resolve().parent
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    res91 = run_t91(out_dir)
    res92 = run_t92(out_dir)
    res93 = run_t93(out_dir)

    plot_fig1_t91(res91, fig_dir / "fig1_t91_geodesy_nav_scheduler.png")
    plot_fig2_t92(res92, fig_dir / "fig2_t92_mems_antistiction_map.png")
    plot_fig3_t93(res93, fig_dir / "fig3_t93_shield_bom_4k_torsion.png")
    plot_fig4_t93(res93, fig_dir / "fig4_t93_dark_cryo_vs_laser_nogo.png")

    ledger = {
        "track": "track9_quantum_sensor_tech",
        "t9_1_geodesy_nav_scheduler": res91,
        "t9_2_mems_antistiction_engine": res92,
        "t9_3_cryo_torsion_nanosphere_blueprint": res93,
    }
    json_path = out_dir / "results_track9.json"
    json_path.write_text(json.dumps(ledger, indent=2), encoding="utf-8")
    print(f"[Track 9] Complete! Saved {json_path.name}, 3 CSVs, and 4 300-DPI PNGs in figures/.")


if __name__ == "__main__":
    main()
