"""Track 11 Master Runner: Soft-Robotics Cavitation, DIY Experiment Twin & Reusable Bridge Kernels.

Executes:
  - T11.1: Elastomer / Hydrogel Cavitation Predictor, FEA Mesh-Pathology Detector & Miura-Ori SVD Margins
  - T11.2: <$80 DIY PDMS / Silicone-Gel Vacuum-Chamber Cavitation & Miura-Ori Buckling Digital Twin
  - T11.3: `wekk_bridge_kernels.py` Singularity-Safe Unitary, Langer-SWKB & MUSCL-KT Benchmarks

Generates:
  - `results_track11.json`
  - 4 publication-grade 300-DPI PNG figures in `figures/`
  - CSV schedules (`material_cavitation_catalog.csv`, `fea_pathology_audit.csv`,
    `diy_experiment_bom.csv`, `diy_digital_twin_curves.csv`, `kernel_benchmarks.csv`)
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

from t11_1_cavitation_fea_detector import run_t11_1
from t11_2_diy_cavitation_origami_exp import run_t11_2
from t11_3_kernels_benchmark import run_t11_3

TRACK_DIR = Path(__file__).resolve().parent
FIG_DIR = TRACK_DIR / "figures"
RESULTS_PATH = TRACK_DIR / "results_track11.json"

WEKK_BLUE = "#124E78"
WEKK_RED = "#A63446"
WEKK_GREEN = "#2B6E46"
WEKK_GOLD = "#B07D2B"
WEKK_GRAY = "#4A5568"
WEKK_PURPLE = "#5B3A70"

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.2,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.8,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def make_fig1_cavitation_and_fea(t11_1_res: Dict[str, Any]) -> Path:
    """Figure 1: (a) Material P_crit(mu) cavitation map; (b) FEA Sobolev-Piola pathology detector."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.5), constrained_layout=True)

    # Panel (a)
    mu_grid = np.geomspace(0.8, 1.2e4, 200)  # kPa
    ax1.loglog(mu_grid, 2.5 * mu_grid, color=WEKK_BLUE, lw=2.2, label=r"Ball 3D Neo-Hookean $P_{\mathrm{crit}} = \frac{5}{2}\mu$")
    ax1.axhspan(1.0, 98.0, color=WEKK_GREEN, alpha=0.10, label=r"Direct Vacuum Chamber Ceiling ($\leq 98$ kPa)")
    ax1.axhline(98.0, color=WEKK_GREEN, lw=1.3, ls="--")

    mats = t11_1_res["materials"]
    for m in mats:
        col = WEKK_GREEN if m["vacuum_testable_98kPa"] else WEKK_RED
        mk = "o" if m["vacuum_testable_98kPa"] else "s"
        ax1.scatter(m["mu_kPa"], m["P_onset_total_kPa"], color=col, marker=mk, s=42, edgecolor="black", lw=0.6, zorder=5)
        ax1.scatter(m["mu_kPa"], m["P_crit_NH_kPa"], color=WEKK_BLUE, marker="x", s=26, zorder=4)

    # Annotate key materials cleanly
    label_offsets = {
        "Alginate/Gelatin 2wt% Hydrogel": (1.15, 0.55),
        "Gelatin 4wt% Bio-Hydrogel": (1.25, 0.72),
        "Ecoflex 00-10 Silicone": (0.28, 1.45),
        "Ecoflex 00-30 Soft-Actuator Rubber": (1.22, 0.62),
        "Sylgard 184 PDMS (10:1 standard)": (0.25, 1.35),
        "Polyurethane Elastomer (Shore 85A)": (0.18, 0.78),
    }
    short_names = {
        "Alginate/Gelatin 2wt% Hydrogel": "Alginate 2wt%",
        "Gelatin 4wt% Bio-Hydrogel": "Gelatin 4wt%",
        "Ecoflex 00-10 Silicone": "Ecoflex 00-10",
        "Ecoflex 00-30 Soft-Actuator Rubber": "Ecoflex 00-30",
        "Sylgard 184 PDMS (10:1 standard)": "Sylgard 184 (10:1)",
        "Polyurethane Elastomer (Shore 85A)": "PU 85A",
    }
    for m in mats:
        if m["name"] in label_offsets:
            xf, yf = label_offsets[m["name"]]
            ax1.annotate(
                short_names[m["name"]],
                xy=(m["mu_kPa"], m["P_onset_total_kPa"]),
                xytext=(m["mu_kPa"] * xf, m["P_onset_total_kPa"] * yf),
                arrowprops=dict(arrowstyle="->", lw=0.6, color=WEKK_GRAY),
                fontsize=7.3,
            )

    ax1.set_xlim(0.7, 1.5e4)
    ax1.set_ylim(1.5, 4.0e4)
    ax1.set_xlabel(r"Shear Modulus $\mu$ [kPa]")
    ax1.set_ylabel(r"Cavitation Pressure [kPa]")
    ax1.set_title(r"(a) Elastomer / Hydrogel 3D Cavitation Map ($\mu \in [1\,\mathrm{kPa}, 10\,\mathrm{MPa}]$)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)
    ax1.grid(True, which="both", alpha=0.18)

    # Panel (b): FEA Mesh-Pathology Detector
    fea = t11_1_res["fea_pathology_audit"]
    labels = ["P1/T4\n(disp)", "H8 1-pt\n(reduced)", "H8 8-pt\n(locked)", "P2/T10\n(disp)", "Q2-P1\n(LBB mixed)"]
    ratios = [max(row["spurious_to_Pcrit_ratio"], 1e-3) for row in fea]
    colors = [WEKK_GREEN if not row["cavitation_artifact_warning"] else WEKK_RED for row in fea]

    x_pos = np.arange(len(labels))
    bars = ax2.bar(x_pos, ratios, color=colors, alpha=0.85, edgecolor="black", lw=0.7, width=0.58)
    ax2.set_yscale("log")
    ax2.axhline(0.25, color=WEKK_GOLD, lw=1.4, ls="--", label=r"Artifact Warning Threshold ($0.25\,P_{\mathrm{crit}}$)")
    ax2.axhline(1.0, color="black", lw=1.0, ls=":", label=r"Spurious Pressure $= P_{\mathrm{crit}}$")

    for bar, row in zip(bars, fea):
        tag = "PASS" if not row["cavitation_artifact_warning"] else "FLAG"
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() * 1.25,
            f"{tag}\n$q_{{\\max}}={row['q_max_integrable']:.2f}$",
            ha="center",
            va="bottom",
            fontsize=7.1,
            color="black",
        )

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(labels, fontsize=7.8)
    ax2.set_ylim(3e-4, 2.0e5)
    ax2.set_ylabel(r"Spurious Hydrostatic Spike / $P_{\mathrm{crit}}$")
    ax2.set_title(r"(b) 3D FEA Pathology Audit ($q_{\mathrm{crit}}(3)=9/4=2.25$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax2.grid(True, axis="y", which="both", alpha=0.18)

    out_path = FIG_DIR / "fig1_t11_1_elastomer_cavitation_fea.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def make_fig2_origami_svd(t11_1_res: Dict[str, Any]) -> Path:
    """Figure 2: (a) Miura-ori SVD singular values & cofactor blow-up; (b) Crease cavitation safety margin."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.3), constrained_layout=True)

    nom = t11_1_res["miura_ori_nominal"]["sweep"]
    agg = t11_1_res["miura_ori_aggressive"]["sweep"]
    th_n = np.array([r["theta_fold_deg"] for r in nom])
    s1_n = np.array([r["sigma_1_crease"] for r in nom])
    s2_n = np.array([r["sigma_2_panel"] for r in nom])
    s3_n = np.array([r["sigma_3_transverse"] for r in nom])
    sm_n = np.array([r["cavitation_safety_margin"] for r in nom])

    s1_a = np.array([r["sigma_1_crease"] for r in agg])
    cof_a = np.array([r["cofactor_amp_C_cof"] for r in agg])
    sm_a = np.array([r["cavitation_safety_margin"] for r in agg])

    ax1.plot(th_n, s1_n, color=WEKK_BLUE, lw=2.0, label=r"Nominal ($h/w_c=0.33$): $\sigma_1$ crease")
    ax1.plot(th_n, s2_n, color=WEKK_GRAY, lw=1.6, ls="--", label=r"Isometric Panel: $\sigma_2 \approx 1$")
    ax1.plot(th_n, s3_n, color=WEKK_GREEN, lw=1.8, ls="-.", label=r"Transverse: $\sigma_3 = (\sigma_1\sigma_2)^{-1}$")
    ax1.plot(th_n, cof_a, color=WEKK_RED, lw=2.1, label=r"Thick Hinge ($h/w_c=1.50$): $C_{\mathrm{cof}}=\sigma_1\sigma_2$")
    ax1.invert_xaxis()
    ax1.set_xlabel(r"Miura-Ori Fold Angle $\theta_{\mathrm{fold}}$ [deg] ($90^\circ$ flat $\rightarrow$ $15^\circ$ folded)")
    ax1.set_ylabel(r"SVD Principal Stretch / Cofactor Ratio")
    ax1.set_title(r"(a) Miura-Ori Crease SVD Stretches ($\det F = 1$)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.5)
    ax1.grid(True, alpha=0.2)

    ax2.semilogy(th_n, sm_n, color=WEKK_BLUE, lw=2.2, label=r"Nominal Hinge ($h/w_c = 0.33$, safe)")
    ax2.semilogy(th_n, sm_a, color=WEKK_RED, lw=2.2, label=r"Thick Hinge ($h/w_c = 1.50$, cavitates)")
    ax2.axhline(1.0, color="black", lw=1.4, ls="--", label=r"Cavitation Failure Limit ($\mathrm{SM}_{\mathrm{cav}} = 1$)")
    ax2.fill_between(th_n, 0.05, 1.0, color=WEKK_RED, alpha=0.12, label="Crease Cavitation / Delamination Zone")
    hw_crit = t11_1_res["miura_ori_nominal"]["critical_h_over_w_crease_at_160deg"]
    ax2.text(
        52.0,
        0.18,
        f"Critical $(h/w_c)_{{\\mathrm{{crit}}}} = {hw_crit:.2f}$\nat $\\phi_{{\\mathrm{{fold}}}}=160^\\circ$",
        fontsize=8.0,
        color=WEKK_RED,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.85, edgecolor=WEKK_RED),
    )
    ax2.invert_xaxis()
    ax2.set_ylim(0.08, 1.0e3)
    ax2.set_xlabel(r"Miura-Ori Fold Angle $\theta_{\mathrm{fold}}$ [deg]")
    ax2.set_ylabel(r"Cavitation Safety Margin $\mathrm{SM}_{\mathrm{cav}} = P_{\mathrm{crit}} / \sigma_{h,\mathrm{crease}}$")
    ax2.set_title(r"(b) Crease Hydrostatic Cavitation Safety Margin (Ecoflex 00-30)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.grid(True, which="both", alpha=0.18)

    out_path = FIG_DIR / "fig2_t11_1_origami_svd_margins.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def make_fig3_diy_digital_twin(t11_2_res: Dict[str, Any], curves_csv: Path) -> Path:
    """Figure 3: (a) <$80 DIY vacuum-chamber cavitation twin; (b) Miura-ori bistable snap-through."""
    import csv

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)

    # Read curve rows back from exported CSV to prove single-source consistency
    grouped: Dict[str, tuple[list[float], list[float]]] = {}
    with curves_csv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            sp_name = row["specimen"]
            if sp_name not in grouped:
                grouped[sp_name] = ([], [])
            grouped[sp_name][0].append(float(row["P_vac_kPa"]))
            grouped[sp_name][1].append(float(row["R_over_R0"]))

    color_map = {
        "Gelatin 4wt% Hydrogel": WEKK_GREEN,
        "Ecoflex 00-10 Silicone": WEKK_BLUE,
        "Ecoflex 00-30 Silicone": WEKK_GOLD,
        "Sylgard 184 PDMS 10:1 (Null Control)": WEKK_RED,
    }
    for sp_name, (p_vals, r_vals) in grouped.items():
        ls = "--" if "Sylgard" in sp_name else "-"
        ax1.plot(p_vals, r_vals, color=color_map[sp_name], lw=1.9, ls=ls, label=sp_name)

    ax1.set_xlim(0.0, 96.0)
    ax1.set_ylim(0.5, 9.8)
    ax1.set_xlabel(r"Vacuum Chamber Differential $\Delta P_{\mathrm{vac}}$ [kPa]")
    ax1.set_ylabel(r"Normalized Cavity Radius $R / R_0$")
    ax1.set_title(r"(a) $<\$80$ Vacuum-Chamber Cavitation Digital Twin")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)
    ax1.grid(True, alpha=0.2)

    # Inset: P_crit_corr vs mu slope confirmation
    ax_in = ax1.inset_axes([0.52, 0.16, 0.44, 0.42])
    specs = [s for s in t11_2_res["digital_twin"]["specimens"] if s["observed_onset_mean_kPa"] is not None]
    mus = np.array([s["mu_nominal_kPa"] for s in specs])
    p_corr = np.array([s["observed_onset_mean_kPa"] - s["P_laplace_kPa"] for s in specs])
    p_err = np.array([s["observed_onset_std_kPa"] for s in specs])
    m_line = np.linspace(0.0, 38.0, 50)
    ax_in.fill_between(m_line, 2.15 * m_line, 2.85 * m_line, color=WEKK_GOLD, alpha=0.20, label="Falsif. band")
    ax_in.plot(m_line, 2.5 * m_line, color="black", lw=1.2, ls="--", label="2.5 mu")
    ax_in.errorbar(mus, p_corr, yerr=p_err, fmt="o", color=WEKK_BLUE, ms=4, capsize=2.5)
    slope_fit = t11_2_res["digital_twin"]["fitted_ball_slope_Pcrit_over_mu"]
    ax_in.set_title(f"Fit Slope = {slope_fit:.3f} (Ball: 2.50)", fontsize=7.0, pad=2)
    ax_in.set_xlabel(r"$\mu$ [kPa]", fontsize=6.8)
    ax_in.set_ylabel(r"$P_{\mathrm{corr}}$ [kPa]", fontsize=6.8)
    ax_in.tick_params(labelsize=6.5)

    # Panel (b): Miura-ori bistable snap-through
    miura_tw = t11_2_res["digital_twin"]["miura_ori_bistable_twin"]
    disp = np.array(miura_tw["displacement_mm"])
    f_th = np.array(miura_tw["force_theory_N"])
    f_meas = np.array(miura_tw["force_measured_N"])
    ax2.plot(disp, f_th, color=WEKK_BLUE, lw=2.0, label="Bistable Hinge/Panel Model")
    ax2.scatter(disp[::2], f_meas[::2], color=WEKK_RED, s=22, alpha=0.85, label="Seeded Table-Top Measurements")
    ax2.axhline(0.0, color=WEKK_GRAY, lw=0.9, ls=":")
    ax2.set_xlabel(r"Axial Compression $\delta$ [mm]")
    ax2.set_ylabel(r"Reaction Force $F(\delta)$ [N]")
    ax2.set_title(r"(b) Miura-Ori Bistable Snap-Through Twin (PET + Ecoflex 00-30)")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)
    ax2.grid(True, alpha=0.2)

    out_path = FIG_DIR / "fig3_t11_2_diy_cavitation_twin.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def make_fig4_kernels_benchmark(t11_3_res: Dict[str, Any]) -> Path:
    """Figure 4: 3-panel benchmark of `wekk_bridge_kernels.py` (Q7, Q1, Q6)."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 4.1), constrained_layout=True)

    # Panel (a): Q7 Bessel-Spectral Unitary Bounce trajectories
    q7_traj = t11_3_res["q7_benchmark"]["trajectories"]
    t_lp = q7_traj["LimitPoint_nu1p25"]["taus"]
    z_lp = q7_traj["LimitPoint_nu1p25"]["mean_z"]
    t_lc = q7_traj["LimitCircle_nu0p667_thPi4"]["taus"]
    z_lc = q7_traj["LimitCircle_nu0p667_thPi4"]["mean_z"]
    ax1.plot(t_lp, z_lp, color=WEKK_GREEN, lw=2.0, label=r"LP $\nu=1.25$ ($\theta$-independent)")
    ax1.plot(t_lc, z_lc, color=WEKK_BLUE, lw=1.9, ls="--", label=r"LC $\nu=2/3$, $\theta_{\mathrm{SA}}=\pi/4$")
    max_d = t11_3_res["q7_benchmark"]["max_spectral_drift"]
    ax1.text(
        2.0,
        7.8,
        f"Max norm drift: {max_d:.2e}\n(Naive Euler: DIVERGES)",
        ha="center",
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4F8FB", edgecolor=WEKK_BLUE),
    )
    ax1.set_xlabel(r"Conformal Time $\tau$")
    ax1.set_ylabel(r"Wavepacket Mean $\langle z(\tau)\rangle$")
    ax1.set_title(r"(a) Q7 Kernel: Unitary $1/z^2$ Bounce")
    ax1.set_ylim(0.5, 13.8)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.0)
    ax1.grid(True, alpha=0.2)

    # Panel (b): Q1 Langer-WKB & SWKB vs Naive WKB relative error
    ads4_rows = t11_3_res["q1_benchmark"]["ads4_rows"]
    n_vals = np.array([r["n"] + 1 for r in ads4_rows])  # radion ell = n+1
    err_langer = np.maximum(np.array([r["langer_rel_err"] for r in ads4_rows]), 1e-13)
    err_naive = np.array([r["naive_rel_err"] for r in ads4_rows])
    err_swkb = np.maximum(np.array([r["swkb_abs_err"] for r in ads4_rows]) / np.maximum(np.array([r["exact_graviton"] for r in ads4_rows]), 1.0), 1e-13)
    ax2.semilogy(n_vals, err_naive, "o-", color=WEKK_RED, lw=1.8, ms=4.5, label="Naive WKB (Radion)")
    ax2.semilogy(n_vals, err_langer, "s-", color=WEKK_BLUE, lw=1.8, ms=4.5, label="Langer-WKB (Radion)")
    ax2.semilogy(n_vals, err_swkb, "^--", color=WEKK_GREEN, lw=1.6, ms=4.5, label="SWKB (Graviton)")
    ax2.set_xlabel(r"Mode Index $\ell$")
    ax2.set_ylabel(r"Relative Eigenvalue Error")
    ax2.set_title(r"(b) Q1 Kernel: Langer-SWKB vs. Naive WKB")
    ax2.set_ylim(1e-14, 1.0)
    ax2.legend(loc="center right", frameon=True, framealpha=0.92, fontsize=7.2)
    ax2.grid(True, which="both", alpha=0.2)

    # Panel (c): Q6 MUSCL-KT shock profile vs Naive Lax-Wendroff
    prof = t11_3_res["q6_benchmark"]["shock_profiles"]["burgers_400"]
    x_p = np.array(prof["x"])
    ax3.plot(x_p, prof["u0"], color=WEKK_GRAY, lw=1.2, ls=":", label=r"Initial $u_0(x)$")
    ax3.plot(x_p, prof["u_lax_wendroff"], color=WEKK_RED, lw=1.4, alpha=0.85, label="Lax-Wendroff (Gibbs)")
    ax3.plot(x_p, prof["u_muscl_kt"], color=WEKK_BLUE, lw=2.0, label="Q6 MUSCL-KT (MC TVD)")
    ax3.set_xlim(0.0, 2.0 * math.pi)
    ax3.set_xlabel(r"Spatial Coordinate $x$")
    ax3.set_ylabel(r"State $u(x, t=1.4)$")
    ax3.set_title(r"(c) Q6 Kernel: TVD Shock Capture ($N=400$)")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)
    ax3.grid(True, alpha=0.2)

    out_path = FIG_DIR / "fig4_t11_3_bridge_kernels_bench.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    t11_1 = run_t11_1(TRACK_DIR)
    t11_2 = run_t11_2(TRACK_DIR)
    t11_3 = run_t11_3(TRACK_DIR)

    fig1 = make_fig1_cavitation_and_fea(t11_1)
    fig2 = make_fig2_origami_svd(t11_1)
    fig3 = make_fig3_diy_digital_twin(t11_2, TRACK_DIR / "diy_digital_twin_curves.csv")
    fig4 = make_fig4_kernels_benchmark(t11_3)

    # Keep results_track11.json crisp and deterministic without massive raw trajectory blobs
    t11_3_compact = {
        "q7_benchmark": {k: v for k, v in t11_3["q7_benchmark"].items() if k != "trajectories"},
        "q1_benchmark": t11_3["q1_benchmark"],
        "q6_benchmark": {k: v for k, v in t11_3["q6_benchmark"].items() if k != "shock_profiles"},
        "summary_table": t11_3["summary_table"],
    }

    ledger = {
        "track": "Track 11 (Soft-Robotics Elastomer Cavitation, <$80 DIY Twin & Reusable Bridge Kernels)",
        "t11_1_cavitation_fea_origami": t11_1,
        "t11_2_diy_cavitation_experiment": t11_2,
        "t11_3_bridge_kernels_benchmarks": t11_3_compact,
        "figures": [
            str(fig1.relative_to(TRACK_DIR)),
            str(fig2.relative_to(TRACK_DIR)),
            str(fig3.relative_to(TRACK_DIR)),
            str(fig4.relative_to(TRACK_DIR)),
        ],
        "csv_exports": [
            "material_cavitation_catalog.csv",
            "fea_pathology_audit.csv",
            "diy_experiment_bom.csv",
            "diy_digital_twin_curves.csv",
            "kernel_benchmarks.csv",
        ],
        "summary_checks": {
            "sympy_zero_residual_proofs": t11_1["symbolic"]["sympy_checks_passed"],
            "all_sympy_zero_residual": t11_1["symbolic"]["all_zero_residual"],
            "total_diy_bom_usd": t11_2["total_bom_cost_usd"],
            "under_80_usd_budget": t11_2["under_80_usd_budget"],
            "fitted_ball_slope": t11_2["digital_twin"]["fitted_ball_slope_Pcrit_over_mu"],
            "q7_max_spectral_norm_drift": t11_3["q7_benchmark"]["max_spectral_drift"],
            "q7_max_fd_norm_drift": t11_3["q7_benchmark"]["max_fd_drift"],
            "q1_max_langer_rel_err": t11_3["q1_benchmark"]["max_langer_ads4_rel_err"],
            "q6_burgers_400_tvd_ratio": t11_3["q6_benchmark"]["burgers_grid_rows"][1]["kt_tvd_ratio"],
        },
    }
    RESULTS_PATH.write_text(json.dumps(ledger, indent=2), encoding="utf-8")
    print("[Track 11] Completed cleanly. Summary checks:")
    print(json.dumps(ledger["summary_checks"], indent=2))


if __name__ == "__main__":
    main()
