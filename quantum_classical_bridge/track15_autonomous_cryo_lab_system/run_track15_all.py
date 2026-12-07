"""Track 15 Master Pipeline: SYS-15 Autonomous Quantum Cryo-Lab-on-a-Chip.

Executes end-to-end:
  1. T15.1: 14 zero-residual SymPy proofs, dual-range MQT primary thermometry (20-360 mK),
            and Q11 wekk_bridge_kernels verification (Langer-SWKB, Crank-Nicolson, MUSCL-KT).
  2. T15.2: Closed-loop Bayesian/Kalman cryostat & Fisher-Zero adaptive autotuning simulator
            (25 Monte Carlo seeds x 100 control cycles).
  3. T15.3: Honest 5-stage DR Carnot/wall-plug thermal budget & itemized BOM (`sys15_bom.csv`).
  4. Generates four 300-DPI PNG figures in `figures/` and exports `results_track15.json`.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from t15_1_sympy_and_physics import (  # noqa: E402
    run_dual_range_thermometry_benchmark,
    run_q11_kernel_verification,
    verify_sys15_sympy,
)
from t15_2_closed_loop_controller import simulate_closed_loop_autotuning  # noqa: E402
from t15_3_thermal_budget_and_bom import (  # noqa: E402
    compute_dr_thermal_budget,
    generate_sys15_bom,
)

plt.rcParams.update(
    {
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "figure.dpi": 300,
    }
)


def make_fig1_architecture_schematic(
    out_path: Path, tb: Dict[str, Any], bom: Dict[str, Any], cl: Dict[str, Any]
) -> None:
    """Create 300-DPI SYS-15 multi-stage autonomous cryo-lab closed-loop schematic."""
    fig, ax = plt.subplots(figsize=(12.2, 6.8), dpi=300)
    ax.set_xlim(0, 12.2)
    ax.set_ylim(0, 6.8)
    ax.axis("off")

    ax.text(
        6.1,
        6.48,
        "SYS-15: Autonomous Quantum Cryo-Lab-on-a-Chip Closed-Loop Architecture",
        ha="center",
        va="center",
        fontsize=12.5,
        fontweight="bold",
        color="#124E78",
    )
    ax.text(
        6.1,
        6.15,
        f"Unifying Q2/Q10 MQT Thermometry & AQFP + Q5/Q10 Fisher-Zero Control + Q9 4 K Shield + Q11 Kernels  "
        f"(Kit BOM: ${bom['kit_total_usd']:,.0f})",
        ha="center",
        va="center",
        fontsize=8.8,
        color="#333333",
    )

    def draw_box(x: float, y: float, w: float, h: float, title: str, body: str, fc: str, ec: str) -> None:
        box = patches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.10", facecolor=fc, edgecolor=ec, linewidth=1.5
        )
        ax.add_patch(box)
        ax.text(x + 0.14, y + h - 0.18, title, ha="left", va="top", fontsize=9.0, fontweight="bold", color=ec)
        ax.text(x + 0.14, y + h - 0.42, body, ha="left", va="top", fontsize=7.8, color="#222222", linespacing=1.28)

    # 300 K Host
    draw_box(
        0.35,
        4.35,
        3.45,
        1.45,
        "300 K Host Rack & Q11 Engine",
        "• RFSoC Bayesian/Kalman Controller\n"
        "• Dual-Range MQT T(t) Estimator\n"
        "• Fisher-Zero Guard (x* = 1.1997)\n"
        "• Q11 Kernels: CN, Langer-SWKB, MUSCL-KT",
        "#EAF2F8",
        "#124E78",
    )

    # 50 K + 4.2 K Cryo Stage
    draw_box(
        4.35,
        4.35,
        3.60,
        1.45,
        "50 K -> 4.2 K Multiplexed & Shielded Stage",
        "• 8 NbTi + 4 Optical Mux Links (vs 128 coax)\n"
        "• 4.2 K AQFP 8:1 Mux (12 zJ/op; 17.7x < CMOS)\n"
        "• Q9 10 um BeCu/Au Shield (100 N/m, 9.55e-15 Pa)\n"
        f"• 4.2 K Load: {tb['stages'][1]['Q_sys15_W']*1e3:.0f} mW / {tb['stages'][1]['P_cap_W']*1e3:.0f} mW cap",
        "#EDF7F1",
        "#2B6E46",
    )

    # 800 mK Still + 100 mK CP
    draw_box(
        8.45,
        4.35,
        3.40,
        1.45,
        "800 mK Still & 100 mK Cold Plate",
        "• NbTi/FO Thermal Intercepts\n"
        "• Unit A MQT Thermometer (80 fF)\n"
        "  T0 = 195.88 mK (0.03-0.09% @ 210-360 mK)\n"
        "• In-Situ Ic = 2.000 uA Self-Calibration",
        "#FDF6EC",
        "#B07D2B",
    )

    # 20 mK Mixing Chamber Stage (Bottom Full Width)
    draw_box(
        0.35,
        1.00,
        11.50,
        2.10,
        "",
        "",
        "#F9FBFD",
        "#124E78",
    )
    ax.text(
        6.10,
        3.10,
        "20 mK Mixing Chamber Stage (P_cap = 20 uW | SYS-15 Load = 2.15 uW | 8.19x Coax Reduction | 89.3% Margin)",
        ha="center",
        va="center",
        fontsize=8.6,
        fontweight="bold",
        color="#124E78",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFFFFF", edgecolor="#124E78", lw=1.0),
    )

    draw_box(
        0.60,
        1.18,
        3.45,
        1.60,
        "Unit B/C Primary MQT Array",
        "• Nb/Al-AlOx-Al rf-SQUID (L=250 pH)\n"
        "• Unit B (2.0 pF): T0 = 39.18 mK\n"
        "• Unit C (20 pF): T0 = 12.39 mK\n"
        "• <0.86% SI-traceable 20-360 mK",
        "#FFFFFF",
        "#A63446",
    )

    draw_box(
        4.35,
        1.18,
        3.55,
        1.60,
        "20 mK Co-Located AQFP Bias Switch",
        "• A3-Cusp Reversible AQFP (0.0232 zJ/op)\n"
        "• Flux-Bias Lock: x_eff -> x_opt +/- 0.12\n"
        "• Escapes Fisher-Zero Trap (F_Q(x*)=0)\n"
        "• Justified for cryo-ctrl (COP^-1=5e8)",
        "#FFFFFF",
        "#2B6E46",
    )

    draw_box(
        8.20,
        1.18,
        3.40,
        1.60,
        "64-Qubit QPU + Readout Resonator",
        "• Pullback Coupling theta(x) = [f(x)+lam]^-1\n"
        "• T-Dependent Dephasing p_deph(T(t))\n"
        "• SLD QFI Preserved: F_Q_eff > 0.50\n"
        "• Multiplexed 4.2 K HEMT Return",
        "#FFFFFF",
        "#124E78",
    )

    # Arrows
    arrow_kw = dict(arrowstyle="-|>,head_width=0.22,head_length=0.32", lw=1.6)
    ax.annotate("", xy=(4.32, 5.08), xytext=(3.83, 5.08), arrowprops=dict(color="#124E78", **arrow_kw))
    ax.annotate("", xy=(8.42, 5.08), xytext=(7.98, 5.08), arrowprops=dict(color="#2B6E46", **arrow_kw))
    # Downward control path from 4.2 K AQFP to 20 mK AQFP (routed cleanly at x=6.12 -> ends above pill at 3.25 or side)
    ax.annotate("", xy=(6.12, 3.28), xytext=(6.12, 4.32), arrowprops=dict(color="#2B6E46", **arrow_kw))
    ax.text(6.24, 3.82, "Adaptive Bias & Dither\n(Mux NbTi/Optical)", fontsize=7.6, color="#2B6E46", fontweight="bold")
    # 20 mK AQFP -> QPU
    ax.annotate("", xy=(8.16, 1.98), xytext=(7.93, 1.98), arrowprops=dict(color="#2B6E46", **arrow_kw))
    # MQT -> Host feedback (left vertical loop)
    ax.annotate("", xy=(1.85, 4.32), xytext=(1.85, 3.16), arrowprops=dict(color="#A63446", **arrow_kw))
    ax.text(1.97, 3.82, "3-Rate MQT T(t)\nKalman Feedback", fontsize=7.6, color="#A63446", fontweight="bold")
    # QPU -> 800 mK -> 4.2 K -> Host readout return
    ax.annotate("", xy=(10.35, 4.32), xytext=(10.35, 3.16), arrowprops=dict(color="#124E78", **arrow_kw))
    ax.text(10.47, 3.82, "Qubit SLD\nReadout", fontsize=7.6, color="#124E78", fontweight="bold")

    # Bottom summary banner (pulled dynamically from cl)
    s_ad = cl["summary_sys15_adaptive"]
    ax.text(
        6.1,
        0.55,
        f"Closed-Loop Performance ({cl['n_seeds']} MC Seeds): T_RMSE = {s_ad['T_rmse_mK']:.3f} mK ({s_ad['T_rel_rmse_pct']:.2f}%)  |  "
        f"x_RMSE Gain: {cl['crlb_improvement_vs_blind']:.2f}x vs Blind, {cl['crlb_improvement_vs_ekf']:.2f}x vs Uncalib EKF  |  "
        f"{int(round(s_ad['escaped_fisher_trap']*100))}% Fisher-Zero Escape",
        ha="center",
        va="center",
        fontsize=8.3,
        fontweight="bold",
        color="#124E78",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#EAF2F8", edgecolor="#124E78", lw=1.0),
    )

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_closed_loop(out_path: Path, cl: Dict[str, Any]) -> None:
    """Create 3-panel closed-loop Bayesian/Kalman & Fisher-Zero autotuning figure."""
    tr = cl["representative_trace"]
    t = np.array(tr["t_s"])
    x_star = cl["x_star"]

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), dpi=300)

    # Panel (a): Cryostat Temperature Tracking
    ax = axes[0]
    ax.plot(t, tr["T_true_mK"], color="#111111", lw=1.8, label="True $T(t)$ (Step + 1.4 Hz)")
    ax.plot(t, tr["T_est_blind_mK"], color="#888888", ls="--", lw=1.4, label="Uncalib. Fixed ($24$ mK)")
    ax.plot(t, tr["T_est_sys15_mK"], color="#A63446", lw=1.5, label="SYS-15 MQT Kalman")
    ax.set_xlabel("Time $t$ [s]")
    ax.set_ylabel("Mixing Chamber $T$ [mK]")
    ax.set_title("(a) Primary MQT Temperature Tracking")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", framealpha=0.92)

    # Panel (b): Coupling Drift x(t) across Laplace Fisher-Zero x_*
    ax = axes[1]
    x_sys = np.array(tr["x_est_sys15"])
    x_sd = np.array(tr["x_std_sys15"])
    ax.axhspan(0.80, 1.60, color="#FADBD8", alpha=0.35, label="Fisher-Zero Trap Zone")
    ax.axhline(x_star, color="#A63446", ls=":", lw=1.2, label=f"$x_* = {x_star:.4f}$")
    ax.plot(t, tr["x_true"], color="#111111", lw=1.8, label="True $x(t)$")
    ax.plot(t, tr["x_est_blind"], color="#999999", ls=":", lw=1.1, alpha=0.85, label="Blind Fixed-Bias")
    ax.plot(t, tr["x_est_ekf"], color="#B07D2B", ls="--", lw=1.5, label="Uncalib. EKF (Stalled)")
    ax.plot(t, x_sys, color="#124E78", lw=1.6, label="SYS-15 Adaptive")
    ax.fill_between(t, x_sys - x_sd, x_sys + x_sd, color="#124E78", alpha=0.20)
    ax.set_xlabel("Time $t$ [s]")
    ax.set_ylabel("Coupling Parameter $x(t)$")
    ax.set_title("(b) Fisher-Zero Trap Crossing ($x \\to x_*$)")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.2, framealpha=0.92)

    # Panel (c): SLD QFI Preservation
    ax = axes[2]
    ax.semilogy(t, np.maximum(tr["fq_unmodulated"], 1e-6), color="#B07D2B", ls="--", lw=1.5, label="Unmodulated $F_Q(x(t))$")
    ax.semilogy(t, tr["fq_effective_sys15"], color="#2B6E46", lw=1.7, label="SYS-15 Locked $F_Q^{\\mathrm{eff}}$")
    ax.axhline(0.25, color="#124E78", ls=":", lw=1.1, label="Guard Threshold ($0.25$)")
    ax.set_xlabel("Time $t$ [s]")
    ax.set_ylabel("SLD Quantum Fisher Info $F_Q$")
    ax.set_title("(c) SLD QFI Floor Preservation")
    ax.set_ylim(1e-5, 20.0)
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="lower right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_thermal_and_q11(out_path: Path, tb: Dict[str, Any], q11: Dict[str, Any]) -> None:
    """Create 3-panel DR thermal/Carnot budget, logic wall-plug fence, and Q11 kernel plot."""
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), dpi=300)

    # Panel (a): Stage-by-Stage DR Heat Load vs Capacity
    ax = axes[0]
    labels = ["50 K\nPT-1", "4.2 K\nPT-2", "800 mK\nStill", "100 mK\nCP", "20 mK\nMXC"]
    x_idx = np.arange(len(labels))
    w = 0.27
    cap = [s["P_cap_W"] for s in tb["stages"]]
    q_conv = [s["Q_conv_W"] for s in tb["stages"]]
    q_sys = [s["Q_sys15_W"] for s in tb["stages"]]
    ax.bar(x_idx - w, cap, width=w, color="#D5DBDB", edgecolor="#555555", label="Stage Capacity $P_{\\mathrm{cap}}$")
    ax.bar(x_idx, q_conv, width=w, color="#A63446", label="Conv. 128-Coax")
    ax.bar(x_idx + w, q_sys, width=w, color="#2B6E46", label="SYS-15 Mux + AQFP")
    ax.set_yscale("log")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Thermal Power [W]")
    ax.set_title("(a) 5-Stage DR Thermal Budget")
    ax.grid(axis="y", alpha=0.25, which="both")
    ax.legend(loc="upper right", fontsize=7.3)

    # Panel (b): Wall-Plug Logic Energy Comparison (Q10/Q15)
    ax = axes[1]
    lf = tb["logic_fence"]
    plats = ["20 mK\nRev AQFP", "4.2 K\nAQFP", "300 K\nCMOS", "4.2 K\nCryo-CMOS"]
    e_chip = [lf["aqfp_20mK_chip_zJ"], lf["aqfp_4K_chip_zJ"], lf["rt_cmos_300K_zJ"], lf["cryocmos_4K_chip_zJ"]]
    e_wall = [lf["aqfp_20mK_wall_zJ"], lf["aqfp_4K_wall_zJ"], lf["rt_cmos_300K_zJ"], lf["cryocmos_4K_wall_zJ"]]
    xi = np.arange(len(plats))
    ax.bar(xi - 0.18, e_chip, width=0.35, color="#5499C7", label="Chip Energy [zJ/op]")
    ax.bar(xi + 0.18, e_wall, width=0.35, color="#124E78", label="Real Wall-Plug [zJ/op]")
    ax.set_yscale("log")
    ax.set_xticks(xi)
    ax.set_xticklabels(plats)
    ax.set_ylabel("Energy per Operation [zJ]")
    ax.set_title("(b) Chip vs. Real-DR Wall-Plug Fence")
    ax.grid(axis="y", alpha=0.25, which="both")
    ax.legend(loc="upper left", fontsize=7.5)

    # Panel (c): Q11 Solver Verification (Langer-SWKB, CN, MUSCL-KT)
    ax = axes[2]
    cats = ["Langer-SWKB\nMax Rel Err", "Crank-Nicolson\nUnitarity Drift", "MUSCL-KT\nMass Err", "MUSCL-KT\nTVD Excess"]
    vals_q11 = [
        q11["langer_swkb"]["langer_max_rel_err"],
        q11["crank_nicolson_squid"]["max_unitarity_drift"],
        max(q11["muscl_kt_dr_capillary"]["max_mass_err"], 1e-17),
        max(abs(q11["muscl_kt_dr_capillary"]["tvd_ratio"] - 1.0), 1e-16),
    ]
    vals_naive = [
        q11["langer_swkb"]["naive_max_rel_err"],
        1.0,  # Diverged marker (inf -> capped at 1.0 for display)
        0.1067,  # Lax-Wendroff overshoot
        q11["muscl_kt_dr_capillary"]["naive_lw_tvd_ratio"] - 1.0,
    ]
    ci = np.arange(len(cats))
    ax.bar(ci - 0.18, vals_q11, width=0.35, color="#2B6E46", label="Q11 Singularity-Safe")
    ax.bar(ci + 0.18, vals_naive, width=0.35, color="#A63446", label="Naive Baseline (Div/Gibbs)")
    ax.set_yscale("log")
    ax.set_xticks(ci)
    ax.set_xticklabels(cats, fontsize=7.5)
    ax.set_ylabel("Error / Drift / TVD Excess")
    ax.set_title("(c) Q11 Kernels vs. Naive Baselines")
    ax.set_ylim(1e-18, 10.0)
    ax.grid(axis="y", alpha=0.25, which="both")
    ax.legend(loc="lower right", fontsize=7.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4_mqt_and_bom(out_path: Path, thermo: Dict[str, Any], bom: Dict[str, Any]) -> None:
    """Create 2-panel dual-range MQT thermometry accuracy & itemized BOM breakdown figure."""
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.3), dpi=300)

    # Panel (a): Dual-Range MQT Primary Thermometry Error (20-360 mK)
    ax = axes[0]
    rows = thermo["benchmark_rows"]
    colors = {"C_20pF": "#A63446", "C_2p0pF": "#2B6E46", "C_80fF": "#124E78"}
    labels_map = {
        "C_20pF": "Unit C ($20$ pF, $T_0=12.4$ mK)",
        "C_2p0pF": "Unit B ($2.0$ pF, $T_0=39.2$ mK)",
        "C_80fF": "Unit A ($80$ fF, $T_0=195.9$ mK)",
    }
    seen = set()
    for r in rows:
        sk = r["active_sensor"]
        lbl = labels_map[sk] if sk not in seen else None
        seen.add(sk)
        ax.bar(str(int(r["T_true_mK"])), r["rel_err_pct"], color=colors[sk], label=lbl, width=0.62)

    ax.axhline(1.0, color="#111111", ls="--", lw=1.2, label="1.0% Primary Spec Limit")
    ax.set_xlabel("True Cryostat Temperature $T_{\\mathrm{true}}$ [mK]")
    ax.set_ylabel("Primary Thermometry Rel. Error [%]")
    ax.set_title(f"(a) Dual-Range MQT Primary Accuracy (Max = {thermo['max_rel_err_pct']:.3f}%)")
    ax.set_ylim(0, 1.25)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.6)

    # Panel (b): Itemized SYS-15 Instrumentation Kit BOM
    ax = axes[1]
    short_names = {
        "SYS15-01": "SYS15-01: Dual-Range MQT Array (x2)",
        "SYS15-02": "SYS15-02: 20 mK AQFP Modulator",
        "SYS15-03": "SYS15-03: 4.2 K AQFP 8:1 Mux (x2)",
        "SYS15-04": "SYS15-04: Q9 4 K BeCu/Au Shield",
        "SYS15-05": "SYS15-05: Mux NbTi/Optical Loom",
        "SYS15-06": "SYS15-06: RFSoC Bayesian/Kalman Host",
        "SYS15-07": "SYS15-07: 4.2 K HEMT LNA Pair (x2)",
    }
    kit_items = [it for it in bom["items"] if it["subsystem"] == "SYS15_Autocalib_Kit"]
    kit_items_sorted = sorted(kit_items, key=lambda x: x["total_cost_usd"])
    names = [short_names.get(it["item_id"], it["item_name"][:32]) for it in kit_items_sorted]
    costs = [it["total_cost_usd"] / 1e3 for it in kit_items_sorted]
    bars = ax.barh(names, costs, color="#124E78", height=0.62)
    for bar, cval in zip(bars, costs):
        ax.text(cval + 0.25, bar.get_y() + bar.get_height() / 2.0, f"${cval:.2f}k", va="center", fontsize=8.0)
    ax.set_xlabel("Extended Cost [kUSD]")
    ax.set_title(f"(b) SYS-15 Instrumentation Kit BOM (Total = ${bom['kit_total_usd']:,.0f})")
    ax.set_xlim(0, max(costs) * 1.24)
    ax.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    fig_dir = THIS_DIR / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    print("[1/5] Running 14 SymPy proofs...")
    sym_res = verify_sys15_sympy()

    print("[2/5] Running Dual-Range MQT Primary Thermometry (20-360 mK)...")
    thermo_res = run_dual_range_thermometry_benchmark()

    print("[3/5] Verifying Q11 wekk_bridge_kernels integration...")
    q11_res = run_q11_kernel_verification()

    print("[4/5] Running Closed-Loop Bayesian/Kalman & Fisher-Zero Simulator (25 seeds)...")
    cl_res = simulate_closed_loop_autotuning()

    print("[5/5] Computing DR Thermal/Carnot Budget & Itemized BOM...")
    tb_res = compute_dr_thermal_budget()
    bom_res = generate_sys15_bom(out_dir=THIS_DIR)

    # Figures
    f1 = fig_dir / "fig1_sys15_architecture_schematic.png"
    f2 = fig_dir / "fig2_sys15_closed_loop_autotuning.png"
    f3 = fig_dir / "fig3_sys15_thermal_budget_carnot.png"
    f4 = fig_dir / "fig4_sys15_bom_and_mqt_fusion.png"

    make_fig1_architecture_schematic(f1, tb_res, bom_res, cl_res)
    make_fig2_closed_loop(f2, cl_res)
    make_fig3_thermal_and_q11(f3, tb_res, q11_res)
    make_fig4_mqt_and_bom(f4, thermo_res, bom_res)

    results: Dict[str, Any] = {
        "track": "track15_autonomous_cryo_lab_system",
        "system_id": "SYS-15",
        "symbolic": sym_res,
        "dual_range_mqt_thermometry": thermo_res,
        "q11_kernels": q11_res,
        "closed_loop_autotuning": cl_res,
        "dr_thermal_budget": tb_res,
        "bom": bom_res,
        "figures": [
            "figures/fig1_sys15_architecture_schematic.png",
            "figures/fig2_sys15_closed_loop_autotuning.png",
            "figures/fig3_sys15_thermal_budget_carnot.png",
            "figures/fig4_sys15_bom_and_mqt_fusion.png",
        ],
    }

    out_json = THIS_DIR / "results_track15.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Done! Exported {out_json} and 4 figures.")


if __name__ == "__main__":
    main()
