"""Master Runner & 300-DPI Figure Generator for Track 13 (SYS-13 Planetary Geodesy & Gravity Imaging).

Executes:
  - T13.1: Planetary Chronometric Geodesy, 3-Cloud GGN Nulling & MEMS-Backup Network
  - T13.2: Subsurface Tomography Digital Twin (Magma, Aquifer, Tunnel), Depth-ROC & Non-Uniqueness
  - T13.3: Itemized Node BOM (`sys13_bom.csv`) & Societal Impact Ledger

Saves:
  - `results_track13.json`
  - `geodesy_network_schedule.csv`, `tomography_targets_catalog.csv`, `sys13_bom.csv`
  - 4 publication-grade 300-DPI PNG figures in `figures/`
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

from t13_1_chronometric_3cloud_network import run_t13_1
from t13_2_subsurface_tomography_twin import run_t13_2
from t13_3_network_bom_societal import run_t13_3


def _style_matplotlib() -> None:
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.6,
        "figure.titlesize": 11.2,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "lines.linewidth": 1.8,
    })


def plot_fig1_architecture(res13_1: Dict[str, Any], res13_2: Dict[str, Any], out_path: Path) -> None:
    """Fig 1: SYS-13 Closed-Loop Planetary Geodesy & Subsurface Gravity-Imaging Architecture."""
    fig, ax = plt.subplots(figsize=(11.8, 6.2))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 62)
    ax.axis("off")

    def _box(x: float, y: float, w: float, h: float, title: str, body: str, fc: str, ec: str) -> None:
        patch = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.6,rounding_size=1.4",
            facecolor=fc, edgecolor=ec, linewidth=1.7,
        )
        ax.add_patch(patch)
        ax.text(x + w / 2, y + h - 2.4, title, ha="center", va="top", fontsize=8.8, fontweight="bold", color=ec)
        ax.text(x + w / 2, y + h / 2 - 1.1, body, ha="center", va="center", fontsize=7.6, color="#1F2933")

    def _arrow(x1: float, y1: float, x2: float, y2: float, label: str = "", color: str = "#2F3E4E") -> None:
        ax.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.7", lw=1.6, color=color),
        )
        if label:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2 + 1.1, label, ha="center", va="bottom",
                    fontsize=7.1, color=color, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85))

    ax.text(
        50, 60.2,
        "SYS-13: Planetary Chronometric Geodesy & 3-Cloud Atom-Gradiometer Subsurface Imaging Architecture",
        ha="center", va="top", fontsize=11.0, fontweight="bold", color="#124E78",
    )

    # Pull exact computed values dynamically so schematic matches JSON/CSV
    grad_van = res13_1["gradiometer_mems_mounts"]["gradiometer_nodes"][0]
    grad_twr = res13_1["gradiometer_mems_mounts"]["gradiometer_nodes"][1]
    dr = res13_2["depth_roc_and_fences"]["depth_resolution"]
    q11 = res13_2["depth_roc_and_fences"]["q11_muscl_seismic_shock"]
    sr_mob = [r for r in res13_1["clock_network"]["schedule_rows"]
              if r["node"] == "Sr-87 Mobile Van Clock" and abs(r["xi0_sq"] - 0.05) < 1e-6][0]

    # Top tier: Quantum Clocks + Fiber Link + Q6 Screening Fence
    _box(
        3, 42, 27, 13.5,
        "1. QFI Clock Hub (Q3/Q9)",
        f"87Sr / 171Yb / 229Th:CaF2\nDead-time SSS: 1.45-1.73x QFI gain\n1 cm geoid (df/f = 1.091e-18)\nSr mobile: {sr_mob['tau_1cm_single_s']:.1f} s | Th-CaF2: 46.3 ms",
        "#EDF4FA", "#124E78",
    )
    _box(
        36, 42, 27, 13.5,
        "2. Stabilized Optical Link",
        f"1550 nm Doppler-canceled fiber\nLink floor: 3e-17 / tau (1e-19 @ 1000 s)\n2-node 1000s dh: {sr_mob['dh_diff_1000s_cm']:.3f} cm\nQ6 Split: SCR_GR = 1.0 (unscreened)",
        "#EDF4FA", "#124E78",
    )
    _box(
        69, 42, 28, 13.5,
        "Q6 Vainshtein Fence (Read-Only)",
        "Galileon SCR_Earth = 2.74e-21\nZ_t = 5.47e20 -> ULDM S=1 blinded\nGR geodesy & Newtonian gravity\ntomography retain 100% signal",
        "#FDF2F4", "#A63446",
    )

    # Middle tier: Mobile Survey Node (3-Cloud Gradiometer + MEMS Backup + Q11 Mounts)
    _box(
        3, 21, 29, 14.5,
        "3. 3-Cloud Atom Gradiometer",
        f"AION/MAGIS Sr-87 (w1, w2, w3)\n{grad_van['ggn_suppression_3C_over_2C_1km']:.0f}x (1.5m) / {grad_twr['ggn_suppression_3C_over_2C_1km']:.1f}x (10m) GGN null\nVan: {grad_van['gradient_asd_E_rtHz']:.3f} E/rtHz | Twr: {grad_twr['gradient_asd_E_rtHz']*1e3:.2f} mE/rtHz\nSeparates g_zz from seismic wavefield",
        "#EEF7F2", "#2B6E46",
    )
    _box(
        36, 21, 27, 14.5,
        "4. Q9 Anti-Stiction MEMS + FOG",
        f"Au/Si Casimir+Patch (Vp=50 mV)\nDR_safe = 0.345 / 3.285 um (3.45% P/D)\nUnwraps {grad_van['a_max_nowrap_g']:.2e} g fringe hops\n+ Q11 PU Shore 60A mounts (6.07x SF)",
        "#FBF6EC", "#B07D2B",
    )
    _box(
        69, 21, 28, 14.5,
        "5. Atmospheric & Seismic Fence",
        f"Dual MEMS barometers (0.02 hPa)\nCuts 4.20 uGal storm front -> 0.21 uGal\nQ11 MUSCL-KT seismic shock solver\n(TVD={q11['muscl_tvd_ratio']:.4f} vs LW={q11['lax_wendroff_tvd_ratio']:.2f})",
        "#FBF6EC", "#B07D2B",
    )

    # Bottom tier: Closed-Loop Fusion & Subsurface Tomography Outputs
    _box(
        8, 2.5, 38, 12.5,
        "6. Closed-Loop EKF GPS-Free PNT",
        "Gravity-gradient map match + chronometric tie\n4-hr horizontal drift <= 4.50 m (vs 466 km MEMS)\nContinuous 1 cm vertical geopotential lock",
        "#F3EFF8", "#5B3A70",
    )
    _box(
        52, 2.5, 42, 12.5,
        "7. Tikhonov Subsurface Tomography Twin",
        f"Depth-weighted inversion + Gauss non-uniqueness fence\n(a) Magma 3.5 km + Mogi uplift (3.5 cm)\n(b) Aquifer 120 m | (c) Void z_max = {dr['z_max_snr5_fused_m']:.1f} m (SNR=5)",
        "#F3EFF8", "#5B3A70",
    )

    _arrow(30.6, 48.8, 35.4, 48.8, "df/f")
    _arrow(63.6, 48.8, 68.4, 48.8, "SCR check", "#A63446")
    _arrow(49.5, 41.4, 49.5, 36.1, "Geoid ref")
    _arrow(17.5, 41.4, 17.5, 36.1, "Clock sync")
    _arrow(32.6, 28.2, 35.4, 28.2, "Fringe unwrap")
    _arrow(68.4, 28.2, 63.6, 28.2, "Atm corr.")
    # Route clean channels in open gap without crossing any box interior
    _arrow(20.0, 20.4, 20.0, 15.6, "g_zz + a_IMU")
    _arrow(43.0, 20.4, 36.0, 15.6, "EKF fusion")
    _arrow(26.0, 20.4, 57.0, 15.6, "Gamma_zz")
    _arrow(82.0, 20.4, 82.0, 15.6, "Clean gz")
    # Route dU/c^2 down the clean x=66 vertical corridor between Box 4 and Box 5
    ax.plot([61.0, 66.0, 66.0], [41.4, 38.0, 18.2], color="#124E78", lw=1.6)
    _arrow(66.0, 18.2, 68.5, 15.6, "dU/c^2", "#124E78")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_network_nav(res13_1: Dict[str, Any], out_path: Path) -> None:
    """Fig 2: QFI Chronometric Geodesy Schedule & GPS-Free EKF Navigation Drift."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))

    ax = axes[0]
    rows = res13_1["clock_network"]["schedule_rows"]
    clocks = [
        ("Sr-87 Mobile Van Clock", "#124E78", "-o"),
        ("Sr-87 Regional Hub (Lab)", "#2B6E46", "-s"),
        ("Yb-171 Regional Hub (Lab)", "#B07D2B", "-^"),
        ("Th-229 Nuclear Ion Reference", "#A63446", "--D"),
        ("Th-229:CaF2 Solid-State Node", "#5B3A70", "-v"),
    ]
    for cname, col, fmt in clocks:
        sub = sorted([r for r in rows if r["node"] == cname], key=lambda r: r["squeezing_dB"])
        ax.semilogy(
            [r["squeezing_dB"] for r in sub],
            [r["tau_1cm_single_s"] for r in sub],
            fmt, color=col, markersize=4.8, label=cname.replace(" Regional Hub", ""),
        )
    ax.axhline(60.0, color="#666666", linestyle=":", linewidth=1.1)
    ax.text(13.2, 72.0, "1 min", fontsize=7.6, color="#555555", ha="right")
    ax.set_xlabel(r"Initial Spin Squeezing $-10\log_{10}(\xi_0^2)$ [dB]")
    ax.set_ylabel(r"1-cm Geodesy Time $\tau_{1\mathrm{cm}}$ [s]")
    ax.set_title(r"(a) QFI 1-cm Chronometric Network ($\Delta f/f = 1.091\times 10^{-18}$)")
    ax.set_xlim(-0.5, 13.8)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.3)

    ax = axes[1]
    archs = res13_1["closed_loop_navigation"]["architectures"]
    labels = ["MEMS\nIMU", "Nav\nRLG/FOG", "Atom\nHybrid", "SYS-13\n3-Cloud+Clk"]
    x_pos = np.arange(len(archs))
    w = 0.35
    d1 = [a["drift_1hr_m"] for a in archs]
    d4 = [a["drift_4hr_m"] for a in archs]
    ax.bar(x_pos - w / 2, d1, width=w, color="#124E78", label="1-hr Horizontal Drift [m]")
    ax.bar(x_pos + w / 2, d4, width=w, color="#A63446", label="4-hr Horizontal Drift [m]")
    ax.set_yscale("log")
    ax.set_ylim(0.5, 2e6)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel("GPS-Denied Horizontal Drift [m]")
    ax.set_title("(b) Closed-Loop GPS-Free Navigation & GGN Nulling")
    for idx_v, val in enumerate(d4):
        ax.text(
            idx_v + w / 2, val * 1.35,
            f"{val:.2f} m" if val < 20 else f"{val:.0e}",
            ha="center", va="bottom", fontsize=7.2, color="#A63446",
        )
    grad_van = res13_1["gradiometer_mems_mounts"]["gradiometer_nodes"][0]
    grad_twr = res13_1["gradiometer_mems_mounts"]["gradiometer_nodes"][1]
    ax.text(
        0.97, 0.71,
        f"3-Cloud GGN Nulling (1 km Rayleigh):\n"
        f"Mobile van (L=1.5 m): {grad_van['ggn_suppression_3C_over_2C_1km']:.0f}x\n"
        f"Tower (L=10 m): {grad_twr['ggn_suppression_3C_over_2C_1km']:.1f}x\n"
        f"SYS-13 vertical lock: 1.0 cm",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F9FB", ec="#124E78", alpha=0.92),
    )
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_tomography(res13_2: Dict[str, Any], out_path: Path) -> None:
    """Fig 3: 3x2 Subsurface Tomography Digital Twin (Magma, Aquifer + Atm Fence, Buried Tunnel)."""
    tw = res13_2["tomography_twins"]
    fig, axes = plt.subplots(3, 2, figsize=(11.6, 10.6))

    # --- Row 0: Magma ---
    mg = tw["magma"]
    ax = axes[0, 0]
    ax.plot(mg["x_obs_km"], mg["gz_clean_uGal"], "-", color="#124E78", label=r"$\Delta g_z$ [$\mu$Gal]")
    ax.plot(mg["x_obs_km"], mg["gz_obs_uGal"], "o", color="#124E78", markersize=3.0, alpha=0.65)
    ax2 = ax.twinx()
    ax2.plot(mg["x_obs_km"], mg["dh_mogi_cm"], "--", color="#A63446", label=r"Mogi Uplift $\Delta h$ [cm]")
    ax2.plot(mg["x_obs_km"], np.array(mg["gzz_clean_E"]) * 2.0, ":", color="#2B6E46", label=r"$2\times \Gamma_{zz}$ [E]")
    ax2.grid(False)
    ax.set_ylabel(r"$\Delta g_z$ [$\mu$Gal]", color="#124E78")
    ax2.set_ylabel(r"Uplift [cm] / $2\Gamma_{zz}$ [E]", color="#A63446")
    ax.set_title("(a) Volcanic Magma Inflation (3.5 km): Signals & Uplift")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=7.0, framealpha=0.9)

    ax = axes[0, 1]
    m2d = np.array(mg["m_inv"]).reshape(mg["nz"], mg["nx"])
    x_unique = np.linspace(-9.0, 9.0, mg["nx"])
    z_unique = np.linspace(0.5, 7.5, mg["nz"])
    vlim_a = max(abs(float(np.min(m2d))), abs(float(np.max(m2d))), 40.0)
    im = ax.pcolormesh(x_unique, z_unique, m2d, shading="auto", cmap="RdBu_r", vmin=-vlim_a, vmax=vlim_a)
    ax.invert_yaxis()
    ax.plot([-0.70, 0.70, 0.70, -0.70, -0.70], [2.9, 2.9, 4.1, 4.1, 2.9], "k--", lw=1.2, label="True chamber")
    ax.set_ylabel("Depth $z$ [km]")
    ax.set_title(r"(b) Magma Tikhonov Inversion $\Delta\hat{\rho}$ [kg/m$^3$]")
    fig.colorbar(im, ax=ax, pad=0.02)
    ax.legend(loc="lower right", fontsize=7.2)

    # --- Row 1: Aquifer + Atmospheric Fence ---
    aq = tw["aquifer"]
    ax = axes[1, 0]
    ax.plot(aq["x_obs_m"], aq["gz_clean_uGal"], "-", color="#2B6E46", label=r"True Aquifer $\Delta g_z$")
    ax.plot(aq["x_obs_m"], aq["gz_obs_uncorr_uGal"], "--^", color="#A63446", markersize=3.0, label="Raw (12 hPa Atm Bias)")
    ax.plot(aq["x_obs_m"], aq["gz_obs_corr_uGal"], "o", color="#124E78", markersize=3.2, label="Barometer-Corrected")
    ax.set_ylabel(r"$\Delta g_z$ [$\mu$Gal]")
    ax.set_title("(c) Aquifer Depletion (120 m) & Barometric Noise Fence")
    ax.legend(loc="lower right", fontsize=7.0, framealpha=0.9)

    ax = axes[1, 1]
    m2d_b = np.array(aq["m_inv"]).reshape(aq["nz"], aq["nx"])
    xb_u = np.linspace(-1800.0, 1800.0, aq["nx"])
    zb_u = np.linspace(20.0, 320.0, aq["nz"])
    vlim_b = max(abs(float(np.min(m2d_b))), abs(float(np.max(m2d_b))), 15.0)
    im_b = ax.pcolormesh(xb_u, zb_u, m2d_b, shading="auto", cmap="RdBu_r", vmin=-vlim_b, vmax=vlim_b)
    ax.invert_yaxis()
    ax.plot([-900, 900, 900, -900, -900], [98, 98, 142, 142, 98], "k--", lw=1.2, label="True aquifer")
    ax.set_ylabel("Depth $z$ [m]")
    ax.set_title(r"(d) Aquifer Tikhonov Inversion $\Delta\hat{\rho}$ [kg/m$^3$]")
    fig.colorbar(im_b, ax=ax, pad=0.02)
    ax.legend(loc="lower right", fontsize=7.2)

    # --- Row 2: Buried Tunnel ---
    tn = tw["tunnel"]
    ax = axes[2, 0]
    ax.plot(tn["x_obs_m"], tn["gzz_clean_E"], "-", color="#5B3A70", label=r"$\Gamma_{zz}$ [E] (Zero at $|x|=z_0$)")
    ax.plot(tn["x_obs_m"], tn["gzz_obs_E"], "s", color="#5B3A70", markersize=3.0, alpha=0.6)
    ax2_t = ax.twinx()
    ax2_t.plot(tn["x_obs_m"], tn["gz_clean_uGal"], "--", color="#124E78", label=r"$\Delta g_z$ [$\mu$Gal]")
    ax2_t.grid(False)
    ax.axvline(15.0, color="#D96B27", linestyle=":", lw=1.2)
    ax.axvline(-15.0, color="#D96B27", linestyle=":", lw=1.2)
    ax.set_xlabel("Lateral Position $x$ [m] (Row 1 in km)")
    ax.set_ylabel(r"$\Gamma_{zz}$ [E]", color="#5B3A70")
    ax2_t.set_ylabel(r"$\Delta g_z$ [$\mu$Gal]", color="#124E78")
    ax.set_title("(e) Buried Tunnel / Void (15 m): Zero-Crossing Depth Lock")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2_t.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower right", fontsize=7.0, framealpha=0.9)

    ax = axes[2, 1]
    m2d_c = np.array(tn["m_inv"]).reshape(tn["nz"], tn["nx"])
    xc_u = np.linspace(-50.0, 50.0, tn["nx"])
    zc_u = np.linspace(2.0, 42.0, tn["nz"])
    vlim_c = max(abs(float(np.min(m2d_c))), abs(float(np.max(m2d_c))), 400.0)
    im_c = ax.pcolormesh(xc_u, zc_u, m2d_c, shading="auto", cmap="RdBu_r", vmin=-vlim_c, vmax=vlim_c)
    ax.invert_yaxis()
    ax.plot([-3.4, 3.4, 3.4, -3.4, -3.4], [12.4, 12.4, 17.6, 17.6, 12.4], "k--", lw=1.2, label="True void")
    ax.set_xlabel("Lateral Position $x$ [m]")
    ax.set_ylabel("Depth $z$ [m]")
    ax.set_title(r"(f) Tunnel Tikhonov Inversion $\Delta\hat{\rho}$ [kg/m$^3$]")
    fig.colorbar(im_c, ax=ax, pad=0.02)
    ax.legend(loc="lower right", fontsize=7.2)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_depth_roc(res13_2: Dict[str, Any], out_path: Path) -> None:
    """Fig 4: Depth-Resolution SNR Limits, ROC Curves (28 m Void), and Non-Uniqueness Fence."""
    fences = res13_2["depth_roc_and_fences"]
    dr = fences["depth_resolution"]
    roc = fences["roc_at_28m"]
    nu = fences["non_uniqueness_witness"]
    q11 = fences["q11_muscl_seismic_shock"]

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))

    ax = axes[0]
    d_m = dr["depths_m"]
    ax.semilogy(d_m, dr["snr_2cloud_ggn_limited"], "--o", color="#A63446", markersize=3.5,
                label=f"2-Cloud GGN-Limited ($z_{{max}}={dr['z_max_snr5_2cloud_m']:.1f}$ m)")
    ax.semilogy(d_m, dr["snr_3cloud_ggn_nulled"], "-s", color="#124E78", markersize=3.5,
                label=f"3-Cloud GGN-Nulled ($z_{{max}}={dr['z_max_snr5_3cloud_m']:.1f}$ m)")
    ax.semilogy(d_m, dr["snr_sys13_fused"], "-^", color="#2B6E46", markersize=3.8,
                label=f"SYS-13 Fused ($z_{{max}}={dr['z_max_snr5_fused_m']:.1f}$ m)")
    ax.axhline(5.0, color="#333333", linestyle=":", linewidth=1.3)
    ax.text(6.0, 3.6, "Detection Threshold (SNR = 5)", ha="left", va="top", fontsize=7.6, color="#333333")
    ax.set_xlabel("Buried Void Depth $z_0$ [m] ($R=2.5\\,\\mathrm{m}, \\Delta\\rho=-2400\\,\\mathrm{kg/m^3}$)")
    ax.set_ylabel("Matched-Filter Array SNR")
    ax.set_title("(a) Subsurface Void Depth-Resolution Limits")
    ax.set_ylim(0.15, 5e3)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    ax = axes[1]
    ax.plot(roc["2cloud"]["fpr"], roc["2cloud"]["tpr"], "--", color="#A63446",
            label=f"2-Cloud GGN-Limited (AUC = {roc['2cloud']['auc']:.3f})")
    ax.plot(roc["3cloud"]["fpr"], roc["3cloud"]["tpr"], "-", color="#124E78",
            label=f"3-Cloud GGN-Nulled (AUC = {roc['3cloud']['auc']:.3f})")
    ax.plot(roc["sys13_fused"]["fpr"], roc["sys13_fused"]["tpr"], "-", color="#2B6E46", linewidth=2.1,
            label=f"SYS-13 Fused (AUC = {roc['sys13_fused']['auc']:.3f})")
    ax.plot([0, 1], [0, 1], ":", color="#888888", linewidth=1.1)
    ax.set_xlabel("False Positive Rate (FPR)")
    ax.set_ylabel("True Positive Rate (TPR)")
    ax.set_title(r"(b) Monte Carlo ROC ($z_0=60\,\mathrm{m}$, 1000 Trials) & Fences")
    ax.text(
        0.97, 0.25,
        f"Gauss Non-Uniqueness Witness:\n"
        f"R=2m vs R=4m equal mass $\\Delta M$\n"
        f"Max exterior diff = {nu['max_rel_surface_field_diff']:.1e}\n\n"
        f"Q11 MUSCL-KT Seismic Shock:\n"
        f"TVD={q11['muscl_tvd_ratio']:.4f} (LW={q11['lax_wendroff_tvd_ratio']:.2f})",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F7F9FB", ec="#5B3A70", alpha=0.92),
    )
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _style_matplotlib()
    out_dir = Path(__file__).resolve().parent
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    res13_1 = run_t13_1(out_dir)
    res13_2 = run_t13_2(out_dir)
    res13_3 = run_t13_3(res13_1, res13_2, out_dir)

    plot_fig1_architecture(res13_1, res13_2, fig_dir / "fig1_sys13_architecture_schematic.png")
    plot_fig2_network_nav(res13_1, fig_dir / "fig2_t131_geodesy_3cloud_nav.png")
    plot_fig3_tomography(res13_2, fig_dir / "fig3_t132_subsurface_tomography_twin.png")
    plot_fig4_depth_roc(res13_2, fig_dir / "fig4_t132_depth_roc_nonuniqueness.png")

    ledger = {
        "track": "track13_planetary_geodesy_system",
        "t13_1_chronometric_3cloud_network": res13_1,
        "t13_2_subsurface_tomography_twin": res13_2,
        "t13_3_network_bom_societal": res13_3,
    }
    json_path = out_dir / "results_track13.json"
    json_path.write_text(json.dumps(ledger, indent=2), encoding="utf-8")
    print(f"[Track 13] Complete! Saved {json_path.name}, 3 CSVs, and 4 300-DPI PNGs in figures/.")


if __name__ == "__main__":
    main()
