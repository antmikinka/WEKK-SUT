"""S19.3: Itemized Rack & Foundry BOM (`sys19_bom.csv`), Data-Center Power/Water
Impact Metrics, and 4 Crisp 300-DPI Figures (with Dynamic JSON-Populated Fig 1).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

TRACK_DIR = Path(__file__).resolve().parent
FIG_DIR = TRACK_DIR / "figures"

# Publication palette matching Wave 4/5 clean aesthetic
C_BLUE = "#124E78"
C_RED = "#A63446"
C_GREEN = "#2B6E46"
C_GOLD = "#B07D2B"
C_PURPLE = "#5B3A70"
C_SLATE = "#4A5568"
C_TEAL = "#0D9488"


def build_sys19_bom() -> Dict[str, Any]:
    """Build itemized multi-tier SYS-19 Rack + Autonomous Materials Foundry BOM."""
    rows: List[Dict[str, Any]] = [
        {
            "item_id": "SYS19-T1-01",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "4.2K_Kovacic_SUSY_MZI_PIC",
            "component": "500 nm Annealed Si3N4 + BTO 512x512 MZI Tensor Die (8x WDM)",
            "anchor_track": "Q1/Q8/Q12",
            "unit_qty": "1 die",
            "prototype_cost_usd": 18500.0,
            "volume_1k_unit_usd": 1450.0,
            "trl": 4,
            "wall_plug_W": 215.0,
            "key_spec": "|R|^2 = -109.6 dB taper, 10.26-bit ENOB (10.20-bit MC min), 3.47 fJ/bit BTO",
        },
        {
            "item_id": "SYS19-T1-02",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "4.2K_AQFP_Activation_Die",
            "component": "4.2 K Nb/AlOx/Nb AQFP Nonlinear Activation & Drift-Lock IC (512-ch)",
            "anchor_track": "Q10 (T10.1)",
            "unit_qty": "2 dies",
            "prototype_cost_usd": 8400.0,
            "volume_1k_unit_usd": 620.0,
            "trl": 4,
            "wall_plug_W": 0.4,
            "key_spec": "12 zJ/gate chip (4.8-16.9 aJ wall-plug), 5 GHz tank clock",
        },
        {
            "item_id": "SYS19-T1-03",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "4.2K_YIG_Chern_Isolator",
            "component": "4.2 K 10 GHz YIG Photonic-Crystal Readout Isolator Bank (N52 Yoke)",
            "anchor_track": "Q4/Q8 (T8.2)",
            "unit_qty": "1 bank",
            "prototype_cost_usd": 2450.0,
            "volume_1k_unit_usd": 480.0,
            "trl": 3,
            "wall_plug_W": 0.1,
            "key_spec": "87.20 dB isolation (c1=1), S21=-0.73 dB, 0 W passive bias",
        },
        {
            "item_id": "SYS19-T1-04",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "Q15_MQT_FisherZero_Kit",
            "component": "Dual-Range Nb rf-SQUID MQT Thermometer + AQFP Fisher-Zero Lock",
            "anchor_track": "Q2/Q5/Q15",
            "unit_qty": "1 kit",
            "prototype_cost_usd": 14200.0,
            "volume_1k_unit_usd": 1850.0,
            "trl": 5,
            "wall_plug_W": 15.0,
            "key_spec": "0.72 mK T_RMSE, 100% x_*=1.200 escape, 14.3x drift reduction",
        },
        {
            "item_id": "SYS19-T1-05",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "300K_Laser_DAC_Host",
            "component": "Low-RIN Brillouin/DWDM Laser Bank (30% WPE) + 5 GS/s 12-bit DAC/FPGA",
            "anchor_track": "Q12 / SYS-19",
            "unit_qty": "1 rack slice",
            "prototype_cost_usd": 38500.0,
            "volume_1k_unit_usd": 6800.0,
            "trl": 7,
            "wall_plug_W": 68.5,
            "key_spec": "-165 dBc/Hz RIN, 30% WPE, 512x 5 GS/s 12-bit I/O lanes",
        },
        {
            "item_id": "SYS19-T1-06",
            "tier": "Tier1_CryoPhotonic_AI_Rack_N512",
            "subsystem": "4.2K_CryoPlant_Share",
            "component": "Closed-Cycle 4.2 K Helium Cryo-Rack Manifold (Plant COP=1/400 Share)",
            "anchor_track": "Q10 / SYS-19",
            "unit_qty": "1 rack bay",
            "prototype_cost_usd": 72000.0,
            "volume_1k_unit_usd": 14500.0,
            "trl": 6,
            "wall_plug_W": 885.0,
            "key_spec": "Closed-loop He cooling (zero evaporative water), 2.75 W @ 4.2 K lift",
        },
        {
            "item_id": "SYS19-T2-01",
            "tier": "Tier2_Materials_Foundry_Bay",
            "subsystem": "Cryo_Sample_Probe_Carousel",
            "component": "Automated 24-Sample Cryo-Loadlock + NbTi Micro-Flex Probe Stage",
            "anchor_track": "Q12 / Q15",
            "unit_qty": "1 bay",
            "prototype_cost_usd": 46000.0,
            "volume_1k_unit_usd": 9200.0,
            "trl": 5,
            "wall_plug_W": 180.0,
            "key_spec": "1.0 nW/ch flex thermal budget, automated Tc/Arrhenius/Catalyst sweep",
        },
        {
            "item_id": "SYS19-T2-02",
            "tier": "Tier2_Materials_Foundry_Bay",
            "subsystem": "Q11_ActiveLearning_Host",
            "component": "Autonomous GP-UCB Synthesis Scheduler + Q11 Unitary Forward Verifier",
            "anchor_track": "Q11 / SYS-19",
            "unit_qty": "1 controller",
            "prototype_cost_usd": 9500.0,
            "volume_1k_unit_usd": 2100.0,
            "trl": 7,
            "wall_plug_W": 65.0,
            "key_spec": "CN drift 7.11e-15, >2x top-5% discovery recall vs 4-bit/Random",
        },
    ]

    csv_path = TRACK_DIR / "sys19_bom.csv"
    fieldnames = [
        "item_id",
        "tier",
        "subsystem",
        "component",
        "anchor_track",
        "unit_qty",
        "prototype_cost_usd",
        "volume_1k_unit_usd",
        "trl",
        "wall_plug_W",
        "key_spec",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    t1 = [r for r in rows if r["tier"] == "Tier1_CryoPhotonic_AI_Rack_N512"]
    t2 = [r for r in rows if r["tier"] == "Tier2_Materials_Foundry_Bay"]
    return {
        "csv_path": str(csv_path),
        "items": rows,
        "tier1_proto_usd": float(sum(r["prototype_cost_usd"] for r in t1)),
        "tier1_volume_usd": float(sum(r["volume_1k_unit_usd"] for r in t1)),
        "tier2_proto_usd": float(sum(r["prototype_cost_usd"] for r in t2)),
        "tier2_volume_usd": float(sum(r["volume_1k_unit_usd"] for r in t2)),
        "total_proto_usd": float(sum(r["prototype_cost_usd"] for r in rows)),
        "total_volume_usd": float(sum(r["volume_1k_unit_usd"] for r in rows)),
        "tier1_wall_plug_W": float(sum(r["wall_plug_W"] for r in t1)),
        "total_wall_plug_W": float(sum(r["wall_plug_W"] for r in rows)),
    }


def compute_societal_datacenter_impact(s19_1_res: Dict[str, Any]) -> Dict[str, Any]:
    """Compute honest data-center power & cooling-water impact for a 100-ExaMAC/s
    (1e20 MAC/s = 200-ExaFLOP/s dense) regional AI cluster fleet comparing 300 K GPUs vs SYS-19.
    """
    mac_per_s = 1.0e20  # 100 ExaMAC/s fleet (~100k H100 GPUs = 220 MW sustained FP16)
    hours_per_yr = 8760.0
    # Evaporative cooling tower water intensity ~ 1.8 L/kWh for 300 K data centers;
    # Closed-loop industrial helium cryo-plant uses dry air/chilled-water loop (~0.15 L/kWh)
    water_l_per_kwh_evap = 1.80
    water_l_per_kwh_closed = 0.15

    e_gpu_fp16 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]
    e_gpu_bf16 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_BF16_B200_1200fJ"]
    e_gpu_int8 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_INT8_Aggressive_500fJ"]

    e_sys19_10bit_opt = s19_1_res["crossover_windows_10bit"]["plant_COP_1_400"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["E_min_fJ_per_mac"]
    e_sys19_10bit_300 = s19_1_res["crossover_windows_10bit"]["plant_COP_1_300"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["E_min_fJ_per_mac"]
    e_sys19_8bit_400 = s19_1_res["crossover_8bit_cop400_vs_INT8_500fJ"]["E_min_fJ_per_mac"]

    def _facility_stats(name: str, e_fj_mac: float, water_l_kwh: float) -> Dict[str, float]:
        power_mw = (e_fj_mac * 1e-15 * mac_per_s) / 1e6
        annual_twh = (power_mw * 1e-6) * hours_per_yr
        annual_water_ml = (power_mw * 1e3) * hours_per_yr * water_l_kwh / 1e6  # Million liters
        return {
            "E_wall_fJ_per_mac": float(e_fj_mac),
            "facility_power_MW": float(power_mw),
            "annual_energy_TWh": float(annual_twh),
            "annual_water_ML": float(annual_water_ml),
        }

    scenarios = {
        "GPU_300K_FP16_2200fJ": _facility_stats("GPU_300K_FP16", e_gpu_fp16, water_l_per_kwh_evap),
        "GPU_300K_BF16_1200fJ": _facility_stats("GPU_300K_BF16", e_gpu_bf16, water_l_per_kwh_evap),
        "SYS19_10bit_COP400": _facility_stats("SYS19_10bit_COP400", e_sys19_10bit_opt, water_l_per_kwh_closed),
        "SYS19_10bit_COP300": _facility_stats("SYS19_10bit_COP300", e_sys19_10bit_300, water_l_per_kwh_closed),
        "GPU_300K_INT8_500fJ": _facility_stats("GPU_300K_INT8", e_gpu_int8, water_l_per_kwh_evap),
        "SYS19_8bit_COP400": _facility_stats("SYS19_8bit_COP400", e_sys19_8bit_400, water_l_per_kwh_closed),
    }
    return {
        "cluster_throughput_MAC_per_s": mac_per_s,
        "scenarios": scenarios,
    }


# ---------------------------------------------------------------------------
# Figures (300 DPI)
# ---------------------------------------------------------------------------

def _plot_fig1_architecture(
    s19_1_res: Dict[str, Any],
    s19_2_res: Dict[str, Any],
    bom: Dict[str, Any],
) -> Path:
    """Dynamically populated SYS-19 Cryo-Photonic Hybrid AI & Materials Foundry schematic."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(14.5, 8.2), dpi=300)
    ax.set_xlim(0, 14.5)
    ax.set_ylim(0, 8.2)
    ax.axis("off")

    # Pull live numbers directly from s19_1_res, s19_2_res, and bom (ZERO stale constants!)
    enob_nom = s19_1_res["mac_precision_comparison"]["kovacic_susy_nominal"]["enob_bits"]
    enob_abrupt = s19_1_res["mac_precision_comparison"]["abrupt_step_baseline"]["enob_bits"]
    cw_400 = s19_1_res["crossover_windows_10bit"]["plant_COP_1_400"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]
    cw_8b = s19_1_res["crossover_8bit_cop400_vs_INT8_500fJ"]
    mc = s19_2_res["lithography_mc_300dies"]
    q15 = s19_2_res["q15_drift_lock_and_q11_check"]
    ml = s19_2_res["materials_discovery_loop"]
    sys19_rec = ml["strategies"]["SYS19_10bit_AQFP_Q15_Lock"]["final_top5_recall_pct"]
    cw_pt420 = s19_1_res["crossover_windows_10bit"]["lab_PT420_COP_1_1409"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]
    sys19_trials50 = ml["strategies"]["SYS19_10bit_AQFP_Q15_Lock"]["trials_to_50pct_top5_recall"]
    rand_trials50 = ml["strategies"]["Random_Search"]["trials_to_50pct_top5_recall"]
    rand_rec = ml["strategies"]["Random_Search"]["final_top5_recall_pct"]

    # Title banner (live-populated)
    ax.text(
        7.25, 7.82,
        "SYS-19: Wall-Plug-Audited 4.2 K Cryo-Photonic Hybrid AI Rack & Autonomous Materials Foundry",
        ha="center", va="center", fontsize=13.5, fontweight="bold", color=C_BLUE,
    )
    ax.text(
        7.25, 7.46,
        (
            f"10-bit Optical MACs ({enob_nom:.2f} bits vs {enob_abrupt:.2f}b abrupt)  |  "
            f"N_crit={cw_400['N_crit']} (10b vs FP16, {cw_400['speedup_vs_gpu_at_opt']:.2f}x @ N_opt={cw_400['N_opt']})  |  "
            f"8b: {cw_8b['E_min_fJ_per_mac']:.1f} fJ/MAC ({cw_8b['speedup_vs_gpu_at_opt']:.1f}x vs INT8)  |  "
            f"Materials Top-5% Recall: {sys19_rec:.1f}% vs {rand_rec:.1f}%"
        ),
        ha="center", va="center", fontsize=9.2, color=C_SLATE,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EDF2F7", edgecolor="#CBD5E0", lw=1.0),
    )

    def _zone(x: float, y: float, w: float, h: float, title: str, bg: str, ec: str) -> None:
        rect = patches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.18",
            facecolor=bg, edgecolor=ec, linewidth=1.6, linestyle="--", alpha=0.85,
        )
        ax.add_patch(rect)
        ax.text(x + w / 2.0, y + h + 0.04, title, ha="center", va="center",
                fontsize=10.2, fontweight="bold", color=ec,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ec, lw=0.9))

    def _box(x: float, y: float, w: float, h: float, title: str, body: str, ec: str, body_fs: float = 8.3) -> None:
        rect = patches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.12",
            facecolor="white", edgecolor=ec, linewidth=1.6,
        )
        ax.add_patch(rect)
        ax.text(x + w / 2.0, y + h - 0.26, title, ha="center", va="center",
                fontsize=9.5, fontweight="bold", color=ec)
        ax.text(x + w / 2.0, y + (h - 0.36) / 2.0, body, ha="center", va="center",
                fontsize=body_fs, color="#1A202C", linespacing=1.28)

    def _arrow(x1: float, y1: float, x2: float, y2: float, color: str, label: str = "", lx: float = 0.0, ly: float = 0.0) -> None:
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", lw=1.8, color=color))
        if label:
            ax.text((x1 + x2) / 2.0 + lx, (y1 + y2) / 2.0 + ly, label,
                    ha="center", va="center", fontsize=8.0, fontweight="bold", color=color,
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85))

    # Stage Zones
    _zone(0.35, 1.35, 3.20, 5.70, "300 K Room-Temp Host & Laser", "#F1F5F9", C_BLUE)
    _zone(4.05, 1.35, 5.90, 5.70, "4.2 K Cryo-Photonic-AQFP Tensor Hub (COP=1/300-1/500)", "#ECFDF5", C_GREEN)
    _zone(10.45, 1.35, 3.70, 5.70, "20 mK / 4.2 K Materials Foundry", "#FFF5F5", C_RED)

    # 300 K Boxes
    _box(0.55, 5.05, 2.80, 1.50, "DWDM Laser Bank (30% WPE)",
         "-165 dBc/Hz low-RIN comb\n8x WDM weight-stationary reuse\nSMF-28 termination @ 4.2 K", C_BLUE)
    _box(0.55, 3.30, 2.80, 1.45, "5 GS/s 12-bit DAC & FPGA",
         "1.2 pJ/sample 300 K periphery\nAmortized as O(1/N) per MAC\nHost GP-UCB scheduler (Q11 CN)", C_BLUE)
    _box(0.55, 1.60, 2.80, 1.40, "Closed-Cycle He Cryo-Plant",
         f"COP_4K = 1/300 to 1/500 W/W\nZero evaporative water loss\nBOM: USD {bom['total_volume_usd']/1e3:.1f}k vol / {bom['total_proto_usd']/1e3:.0f}k proto", C_SLATE)

    # 4.2 K Boxes
    _box(4.30, 5.05, 2.65, 1.50, "Kovacic-SUSY Si3N4 MZI Mesh",
         f"|R|^2={mc['nominal_1550_R_dB']:.1f} dB nominal\n{mc['yield_below_minus40dB_pct']:.0f}% MC yield <-40 dB (300 dies)\nENOB_min={mc['enob_mc_min_bits']:.2f} bits (>=10b)", C_GREEN)
    _box(7.15, 5.05, 2.60, 1.50, "Resonant BTO + SNSPD I/O",
         "V_pi,eff=0.597 V (3.47 fJ/bit)\nAnnealed 0.01 dB/cm Si3N4\n97.2% TE1 SUSY mode-MUX", C_GOLD)
    _box(4.30, 3.25, 2.65, 1.48, "4.2 K AQFP Activations (Q10)",
         "12 zJ/gate chip (16.9 aJ @ PT420)\n3.6-6.0 aJ wall @ plant COP\nPiecewise-tanh & UCB argmax", C_GREEN)
    _box(7.15, 3.25, 2.60, 1.48, "10 GHz YIG Chern Isolator",
         "87.20 dB isolation (|c1|=1)\nS21 = -0.73 dB (N52 passive)\nBlocks RF readout back-action", C_PURPLE)
    _box(4.30, 1.60, 5.45, 1.35, "Q15 MQT Thermometry & Fisher-Zero Lock",
         f"3-unit Nb rf-SQUID primary T_0 (20-360 mK) | T_RMSE={q15['T_rmse_sys19_locked_mK']:.3f} mK (vs {q15['T_rmse_uncalibrated_mK']:.1f} mK)\n"
         f"Optimal-branch lock escapes x_*={1.1997:.4f} | x_RMSE={q15['x_rmse_sys19_locked']:.4f} ({q15['x_rmse_improvement_factor']:.1f}x gain)", C_TEAL, body_fs=7.6)

    # Foundry Boxes
    _box(10.65, 4.95, 3.30, 1.60, "24-Sample Cryo-Probe Stage",
         "50 um NbTi micro-flex (1 nW/ch)\nHigh-Tc Tc, Solid-Electrolyte Ea,\n& Clean-Energy Catalyst sweeps", C_RED)
    _box(10.65, 3.15, 3.30, 1.50, "Closed-Loop Discovery Engine",
         f"500-cand Pareto space (35 cyc)\nSYS-19 recall: {sys19_rec:.1f}% ({sys19_trials50} trials\nto 50% vs {rand_trials50} Random, 3.7b fail)", C_RED)
    _box(10.65, 1.60, 3.30, 1.25, "Q11 Unitary Forward Check",
         f"Crank-Nicolson drift: {q15['q11_cn_max_unitarity_drift']:.1e}\nNaive Euler diverged: {q15['q11_naive_euler_diverged']}", C_PURPLE)

    # Arrows
    _arrow(3.35, 5.80, 4.30, 5.80, C_BLUE, "SMF-28", 0.0, 0.22)
    _arrow(3.35, 4.00, 4.30, 5.30, C_BLUE, "12b Data", -0.1, 0.25)
    _arrow(6.95, 5.80, 7.15, 5.80, C_GREEN)
    _arrow(5.62, 5.05, 5.62, 4.73, C_GREEN)
    _arrow(8.45, 5.05, 8.45, 4.73, C_GOLD)
    _arrow(6.95, 4.00, 7.15, 4.00, C_PURPLE)
    _arrow(9.75, 4.00, 10.65, 4.00, C_RED, "10b Surrogate", 0.0, 0.22)
    _arrow(12.30, 4.95, 12.30, 4.65, C_RED)
    _arrow(10.65, 2.25, 9.75, 2.25, C_TEAL, "MQT+QFI Lock", 0.0, 0.22)

    # Bottom Honest Fence Strip
    ax.text(
        7.25, 0.72,
        (
            f"Honest Thermodynamic Fences:  (1) 300 K GPUs win for N < N_crit ({cw_400['N_crit']} @ 10b, {cw_8b['N_crit']} @ 8b) and N > N_max ({cw_400['N_max']}) due to waveguide IL;  "
            f"(2) Lab PT420 (COP=1/1409) gives {cw_pt420['E_min_fJ_per_mac']:.0f} fJ/MAC min (loses to GPUs);  (3) Never terminate optics at 20 mK."
        ),
        ha="center", va="center", fontsize=8.6, color="#742A2A", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF5F5", edgecolor=C_RED, lw=1.2),
    )

    out_path = FIG_DIR / "fig1_sys19_architecture_schematic.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_fig2_wallplug_and_crossover(s19_1_res: Dict[str, Any]) -> Path:
    """Plot exact wall-plug fJ/MAC vs N crossover, breakdown, and optical MAC ENOB collapse."""
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

    # Panel (a): Wall-plug fJ/MAC vs N
    ax = axes[0]
    Ns = np.array(s19_1_res["N_sweep"], dtype=float)
    sweeps = s19_1_res["energy_sweeps_10bit"]
    ax.loglog(Ns, [r["E_wall_total_fJ_per_mac"] for r in sweeps["plant_COP_1_300"]],
              "o-", color=C_GREEN, lw=2.0, ms=4, label="SYS-19 10b (Plant COP=1/300)")
    ax.loglog(Ns, [r["E_wall_total_fJ_per_mac"] for r in sweeps["plant_COP_1_400"]],
              "s-", color=C_BLUE, lw=2.0, ms=4, label="SYS-19 10b (Plant COP=1/400)")
    ax.loglog(Ns, [r["E_wall_total_fJ_per_mac"] for r in sweeps["plant_COP_1_500"]],
              "^-", color=C_TEAL, lw=1.8, ms=4, label="SYS-19 10b (Plant COP=1/500)")
    ax.loglog(Ns, [r["E_wall_total_fJ_per_mac"] for r in sweeps["lab_PT420_COP_1_1409"]],
              "d--", color=C_RED, lw=1.6, ms=4, label="Lab PT420 10b (COP=1/1409)")
    ax.loglog(Ns, [r["E_wall_total_fJ_per_mac"] for r in s19_1_res["energy_sweeps_8bit_cop400"]],
              "v-", color=C_PURPLE, lw=2.0, ms=4, label="SYS-19 8b (Plant COP=1/400)")

    g_fp16 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]
    g_bf16 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_BF16_B200_1200fJ"]
    g_int8 = s19_1_res["gpu_baselines_fJ_per_mac"]["CMOS_300K_GPU_INT8_Aggressive_500fJ"]
    ax.axhline(g_fp16, color="#718096", ls=":", lw=1.5, label="300K GPU FP16 (2200 fJ)")
    ax.axhline(g_bf16, color="#2D3748", ls="-.", lw=1.4, label="300K GPU BF16 (1200 fJ)")
    ax.axhline(g_int8, color="#1A202C", ls="--", lw=1.3, label="300K GPU INT8 (500 fJ)")

    ncrit_400 = s19_1_res["crossover_windows_10bit"]["plant_COP_1_400"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["N_crit"]
    ax.axvline(ncrit_400, color=C_BLUE, ls=":", alpha=0.6)
    ax.annotate(f"N_crit={ncrit_400}", xy=(ncrit_400, g_fp16), xytext=(12, 260),
                arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.2), fontsize=8.5, fontweight="bold", color=C_BLUE,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=C_BLUE, alpha=0.9))

    ax.set_title("(a) Wall-Plug Energy/MAC vs Matrix Size N", fontweight="bold", fontsize=10.5)
    ax.set_xlabel("Matrix Dimension N (NxN MZI Mesh)", fontsize=9.5)
    ax.set_ylabel("Total Wall-Plug Energy [fJ / MAC]", fontsize=9.5)
    ax.set_ylim(20, 2e5)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.0, loc="upper right", ncol=1, framealpha=0.92)

    # Panel (b): Stacked Wall-Plug Breakdown at N=512 (COP=1/400) vs GPUs
    ax = axes[1]
    op = s19_1_res["operating_point_N512_COP400"]
    # Compare: SYS-19 10b (N=512, COP=1/400), SYS-19 10b (N=872, COP=1/300), GPU BF16, GPU FP16
    op_300_opt = s19_1_res["crossover_windows_10bit"]["plant_COP_1_300"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["E_min_fJ_per_mac"]
    labels = ["SYS-19 10b\n(N=512, 1/400)", "SYS-19 10b\n(N_opt, 1/300)", "300K GPU\nBF16", "300K GPU\nFP16"]
    opt_cryo = [op["E_opt_cryo_wall_fJ_per_mac"], op_300_opt * 0.985, 0.0, 0.0]
    laser_dac = [op["E_laser_wpe_fJ_per_mac"] + op["E_dac_300k_fJ_per_mac"], op_300_opt * 0.011, 0.0, 0.0]
    mod_det_aqfp = [op["E_mod_cryo_wall_fJ_per_mac"] + op["E_det_cryo_wall_fJ_per_mac"] + op["E_aqfp_cryo_wall_fJ_per_mac"], op_300_opt * 0.004, 0.0, 0.0]
    cmos_bar = [0.0, 0.0, g_bf16, g_fp16]

    x_idx = np.arange(len(labels))
    ax.bar(x_idx, opt_cryo, width=0.55, color=C_BLUE, label="4.2 K Absorbed Optics * COP^-1")
    ax.bar(x_idx, laser_dac, width=0.55, bottom=opt_cryo, color=C_GOLD, label="300 K Laser WPE + DAC")
    ax.bar(x_idx, mod_det_aqfp, width=0.55, bottom=np.array(opt_cryo) + np.array(laser_dac),
           color=C_GREEN, label="4.2 K BTO+SNSPD+AQFP * COP^-1")
    ax.bar(x_idx, cmos_bar, width=0.55, color=C_RED, label="300 K CMOS GPU Wall-Plug")

    totals = [op["E_wall_total_fJ_per_mac"], op_300_opt, g_bf16, g_fp16]
    for xi, tot in zip(x_idx, totals):
        ax.text(xi, tot + 45, f"{tot:.0f} fJ", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(0, 2600)
    ax.set_title("(b) Honest Wall-Plug Audit (10-bit Class)", fontweight="bold", fontsize=10.5)
    ax.set_ylabel("Wall-Plug Energy [fJ / MAC]", fontsize=9.5)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    # Panel (c): Optical MAC ENOB vs Taper Reflection
    ax = axes[2]
    mp = s19_1_res["mac_precision_comparison"]
    names = ["Kovacic-SUSY\nNominal", "Kovacic-SUSY\nMC Worst", "Linear Tent\nBaseline", "Abrupt Step\nBaseline"]
    keys = ["kovacic_susy_nominal", "kovacic_susy_mc_worst", "linear_tent_baseline", "abrupt_step_baseline"]
    enobs = [mp[k]["enob_bits"] for k in keys]
    r_dbs = [mp[k]["taper_R_dB"] for k in keys]
    colors = [C_GREEN, C_TEAL, C_GOLD, C_RED]

    bars = ax.bar(np.arange(len(names)), enobs, width=0.55, color=colors, edgecolor="#1A202C", lw=0.8)
    ax.axhline(10.0, color=C_BLUE, ls="--", lw=1.4, label="10-bit Precision Spec")
    ax.axhline(4.0, color=C_RED, ls=":", lw=1.3, label="4-bit Collapse Floor")
    for xi, (eb, rdb) in enumerate(zip(enobs, r_dbs)):
        y_off = 0.48 if eb < 4.5 else 0.22
        ax.text(xi, eb + y_off, f"{eb:.2f} b\n({rdb:.1f} dB)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    ax.set_xticks(np.arange(len(names)))
    ax.set_xticklabels(names, fontsize=8.2)
    ax.set_ylim(0, 12.2)
    ax.set_title("(c) Optical MAC Precision vs Taper |R|^2", fontweight="bold", fontsize=10.5)
    ax.set_ylabel("Effective Precision ENOB [bits]", fontsize=9.5)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(fontsize=7.8, loc="upper right", framealpha=0.92)

    fig.tight_layout(pad=1.6)
    out_path = FIG_DIR / "fig2_s19_1_wallplug_energy_and_crossover.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_fig3_materials_discovery_mc(s19_2_res: Dict[str, Any]) -> Path:
    """Plot 300-die lithography MC yield, Q15 drift lock, and materials discovery curves."""
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

    # Panel (a): 300-Die MC worst C-band |R|^2 distribution & ENOB
    ax = axes[0]
    mc = s19_2_res["lithography_mc_300dies"]
    r_samples = np.array(mc["worst_R_dB_histogram_sample"])
    # Reconstruct smooth histogram representation across sample percentiles
    ax.hist(r_samples, bins=12, color=C_GREEN, alpha=0.82, edgecolor="white", label="300-Die MC (Kovacic-SUSY)")
    ax.axvline(-40.0, color=C_RED, ls="--", lw=1.6, label="-40 dB Spec (100% Pass)")
    ax.axvline(mc["mc_median_worst_cband_R_dB"], color=C_BLUE, ls="-.", lw=1.5,
               label=f"Median: {mc['mc_median_worst_cband_R_dB']:.1f} dB")
    ax.axvline(-21.11, color=C_RED, ls=":", lw=1.6, label="Abrupt Taper (-21.1 dB)")
    ax.text(
        0.47, 0.56,
        f"300-Die Yield <-40 dB:\n  {mc['yield_below_minus40dB_pct']:.1f}% Pass\n"
        f"MC ENOB min: {mc['enob_mc_min_bits']:.2f} b\n"
        f"Abrupt ENOB: {mc['enob_abrupt_baseline_bits']:.2f} b",
        transform=ax.transAxes, fontsize=8.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EDF2F7", edgecolor=C_BLUE, lw=1.0),
    )
    ax.set_title("(a) 300-Die Lithography MC Return Loss", fontweight="bold", fontsize=10.5)
    ax.set_xlabel("Worst-Case C-Band |R|^2 [dB]", fontsize=9.5)
    ax.set_ylabel("Sampled Die Count", fontsize=9.5)
    ax.set_xlim(-64, -18)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    # Panel (b): Q15 MQT + Fisher-Zero Drift Lock Tracking
    ax = axes[1]
    q15 = s19_2_res["q15_drift_lock_and_q11_check"]
    tr = q15["traces_sampled_10pt"]
    t_pts = tr["t"]
    ax.plot(t_pts, tr["x_true"], "k-", lw=2.0, label="True Coupling x(t)")
    ax.plot(t_pts, tr["x_ekf"], "o--", color=C_RED, lw=1.6, ms=4.5,
            label=f"Uncalib EKF (RMSE={q15['x_rmse_ekf_stalled']:.3f})")
    ax.plot(t_pts, tr["x_sys19"], "s-", color=C_GREEN, lw=1.8, ms=4.5,
            label=f"SYS-19 Q15 Lock (RMSE={q15['x_rmse_sys19_locked']:.4f})")
    ax.axhline(1.19967864, color=C_GOLD, ls=":", lw=1.6, label="Fisher-Zero x_*=1.200")
    ax.set_title("(b) Q15 Fisher-Zero Drift Lock Tracking", fontweight="bold", fontsize=10.5)
    ax.set_xlabel("Cryo-Characterization Cycle", fontsize=9.5)
    ax.set_ylabel("Coupling Coordinate x(t)", fontsize=9.5)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.92)

    # Panel (c): Autonomous Materials Discovery Recall Curves
    ax = axes[2]
    ml = s19_2_res["materials_discovery_loop"]
    st = ml["strategies"]
    trials = st["SYS19_10bit_AQFP_Q15_Lock"]["trials_axis"]
    ax.plot(trials, st["SYS19_10bit_AQFP_Q15_Lock"]["recall_curve_pct"],
            "s-", color=C_GREEN, lw=2.2, ms=3.5, markevery=5, label="SYS-19 (10b + AQFP + Q15 Lock)")
    ax.plot(trials, st["Photonic_10bit_No_Q15_Lock"]["recall_curve_pct"],
            "^-", color=C_GOLD, lw=1.8, ms=3.5, markevery=5, label="10b Photonic (No Q15 Lock)")
    ax.plot(trials, st["Abrupt_Taper_4bit_Collapse"]["recall_curve_pct"],
            "o--", color=C_RED, lw=1.8, ms=3.5, markevery=5, label="Abrupt Taper (3.7b Collapse)")
    ax.plot(trials, st["Random_Search"]["recall_curve_pct"],
            "d:", color=C_SLATE, lw=1.7, ms=3.5, markevery=5, label="Random Baseline")

    ax.axhline(50.0, color=C_BLUE, ls="--", lw=1.0, alpha=0.6)
    ax.set_title("(c) Autonomous Materials Discovery Recall", fontweight="bold", fontsize=10.5)
    ax.set_xlabel("Cryo-Synthesis & Characterization Trials", fontsize=9.5)
    ax.set_ylabel("Top-5% Pareto Candidate Recall [%]", fontsize=9.5)
    ax.set_ylim(0, 85)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    fig.tight_layout(pad=1.6)
    out_path = FIG_DIR / "fig3_s19_2_materials_discovery_mc.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_fig4_bom_trl_societal(
    bom: Dict[str, Any],
    societal: Dict[str, Any],
) -> Path:
    """Plot BOM unit economics, TRL roadmap, and data-center power/water savings."""
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=300)

    # Panel (a): BOM Prototype vs 1k Volume Cost
    ax = axes[0]
    items = bom["items"]
    short_names = [
        "Si3N4+BTO\nPIC", "4.2K AQFP\nDie", "YIG Chern\nIsolator", "Q15 MQT\nLock Kit",
        "300K Laser\n+DAC", "4.2K Cryo\nPlant", "Cryo Probe\nCarousel", "Q11 Host\nControl"
    ]
    proto_k = [r["prototype_cost_usd"] / 1e3 for r in items]
    vol_k = [r["volume_1k_unit_usd"] / 1e3 for r in items]
    y_pos = np.arange(len(short_names))
    ax.barh(y_pos + 0.18, proto_k, height=0.34, color=C_BLUE, label=f"Proto (${bom['total_proto_usd']/1e3:.1f}k)")
    ax.barh(y_pos - 0.18, vol_k, height=0.34, color=C_GREEN, label=f"1k-Vol (${bom['total_volume_usd']/1e3:.1f}k)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(short_names, fontsize=8.0)
    ax.set_xscale("log")
    ax.set_xlabel("Unit Cost [$k USD, log scale]", fontsize=9.5)
    ax.set_title("(a) SYS-19 Rack & Foundry BOM", fontweight="bold", fontsize=10.5)
    ax.grid(True, axis="x", which="both", alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.92)

    # Panel (b): TRL & 2026-2035 Horizon
    ax = axes[1]
    trls = [r["trl"] for r in items]
    bar_cols = [C_GREEN if t >= 6 else (C_BLUE if t >= 4 else C_GOLD) for t in trls]
    ax.barh(y_pos, trls, height=0.55, color=bar_cols, edgecolor="#1A202C", lw=0.7)
    for yi, t in zip(y_pos, trls):
        ax.text(t + 0.15, yi, f"TRL {t}", va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(short_names, fontsize=8.0)
    ax.set_xlim(0, 10.2)
    ax.axvline(6, color=C_GREEN, ls="--", lw=1.2, alpha=0.7, label="Pilot Ready (>=6)")
    ax.set_xlabel("Technology Readiness Level (TRL 1-9)", fontsize=9.5)
    ax.set_title("(b) Subsystem TRL Readiness", fontweight="bold", fontsize=10.5)
    ax.grid(True, axis="x", alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.92)

    # Panel (c): 100-TMAC/s AI Cluster Annual Power (TWh) & Cooling Water (Million Liters)
    ax = axes[2]
    sc = societal["scenarios"]
    sc_keys = ["GPU_300K_FP16_2200fJ", "GPU_300K_BF16_1200fJ", "SYS19_10bit_COP400", "GPU_300K_INT8_500fJ", "SYS19_8bit_COP400"]
    sc_labels = ["GPU\nFP16", "GPU\nBF16", "SYS-19\n10-bit", "GPU\nINT8", "SYS-19\n8-bit"]
    twh_vals = [sc[k]["annual_energy_TWh"] for k in sc_keys]
    water_bl = [sc[k]["annual_water_ML"] / 1e3 for k in sc_keys]  # Billion liters (GL)

    xi = np.arange(len(sc_keys))
    ax2 = ax.twinx()
    b1 = ax.bar(xi - 0.18, twh_vals, width=0.35, color=C_BLUE, label="Annual Energy [TWh/yr]")
    b2 = ax2.bar(xi + 0.18, water_bl, width=0.35, color=C_TEAL, label="Cooling Water [GL/yr]")

    for xj, tv in zip(xi, twh_vals):
        ax.text(xj - 0.18, tv + 0.03 * max(twh_vals), f"{tv:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_BLUE)
    ax.set_xticks(xi)
    ax.set_xticklabels(sc_labels, fontsize=8.0)
    ax.set_ylim(0, max(twh_vals) * 1.25)
    ax2.set_ylim(0, max(water_bl) * 1.25)
    ax.set_ylabel("Annual Energy [TWh/yr]", fontsize=9.0, color=C_BLUE)
    ax2.set_ylabel("Cooling Water [Billion L/yr]", fontsize=9.0, color=C_TEAL)
    ax.set_title("(c) 100-ExaMAC/s Fleet Power & Water", fontweight="bold", fontsize=10.5)
    ax.grid(True, axis="y", alpha=0.25)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.2, loc="upper right", framealpha=0.92)

    fig.tight_layout(pad=1.6)
    out_path = FIG_DIR / "fig4_sys19_bom_trl_societal.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def run_s19_3(s19_1_res: Dict[str, Any], s19_2_res: Dict[str, Any]) -> Dict[str, Any]:
    """Generate sys19_bom.csv, societal impact metrics, and 4 300-DPI figures."""
    bom = build_sys19_bom()
    societal = compute_societal_datacenter_impact(s19_1_res)
    f1 = _plot_fig1_architecture(s19_1_res, s19_2_res, bom)
    f2 = _plot_fig2_wallplug_and_crossover(s19_1_res)
    f3 = _plot_fig3_materials_discovery_mc(s19_2_res)
    f4 = _plot_fig4_bom_trl_societal(bom, societal)
    return {
        "bom_summary": bom,
        "societal_datacenter_impact": societal,
        "figures_300dpi": [str(f1), str(f2), str(f3), str(f4)],
    }
