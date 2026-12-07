"""
T14.3: SYS-14 Integrated Architecture, Dual-Tier BOM (<$150 DIY & <$15/tile Industrial),
Societal Impact Metrics, and 300-DPI Publication Figures.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np


# ---------------------------------------------------------------------------
# 1. Dual-Tier Itemized BOM (DIY <$150 + Industrial <$15/tile + Gripper)
# ---------------------------------------------------------------------------

def build_sys14_bom(out_dir: Path | None = None) -> Dict[str, Any]:
    """Generate itemized DIY (<$150) and Industrial 10k-scale (<$15/tile) BOM and export sys14_bom.csv."""
    rows: List[Dict[str, Any]] = [
        # --- Tier 1: DIY Tabletop Bench Kit (<$150 USD total for Tile + Gripper) ---
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Tile_Memory_Harvester",
            "item_id": "DIY-01",
            "component": "1095 Spring-steel feeler ribbon assortment",
            "spec": "50, 60, 75, 100 um x 6 mm strips (4-bit arches + harvester)",
            "qty": 1,
            "unit_cost_usd": 14.00,
            "ext_cost_usd": 14.00,
            "notes": "38x below yield strain; >1e5 cycle endurance",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Tile_Webster_Acoustic",
            "item_id": "DIY-02",
            "component": "3D-printed PLA tile frame & folded dS4 Webster core",
            "spec": "120x120x28 mm, 2-pass serpentine sinh channels (180 g PLA)",
            "qty": 1,
            "unit_cost_usd": 4.50,
            "ext_cost_usd": 4.50,
            "notes": "Fits 220 mm FDM bed; f_cut = 343.0 Hz",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Tile_Memory_Harvester",
            "item_id": "DIY-03",
            "component": "N52 NdFeB magnet kit (proof masses + harvester)",
            "spec": "4x 4x2 mm proof magnets + 2x 8x4 mm harvester magnet (8 g)",
            "qty": 1,
            "unit_cost_usd": 8.00,
            "ext_cost_usd": 8.00,
            "notes": "Sets 2g/4g/8g/16g thresholds & 0.85 N/A coil coupling",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Tile_RF_Power",
            "item_id": "DIY-04",
            "component": "1000-turn 38 AWG pickup coil + Schottky + 470 uF cap",
            "spec": "120 Ohm coil, BAT54S bridge, low-leakage tantalum bank",
            "qty": 1,
            "unit_cost_usd": 11.50,
            "ext_cost_usd": 11.50,
            "notes": "Zero electrochemical batteries; 225 uJ/burst",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Tile_RF_Power",
            "item_id": "DIY-05",
            "component": "4x Micro-reed switches + ultra-low-power BLE/433MHz beacon",
            "spec": "Passive 0-W bit readout + 0 dBm sub-GHz/BLE TX module",
            "qty": 1,
            "unit_cost_usd": 16.50,
            "ext_cost_usd": 16.50,
            "notes": "Burst cadence ~0.16 s at 1g / ~1.05 s at 0.35g",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Soft_Gripper",
            "item_id": "DIY-06",
            "component": "Ecoflex 00-30 & Dragon Skin 10 NV trial kit",
            "spec": "mu=34 kPa (surgical) & 75 kPa (prosthetic) + latch pads",
            "qty": 1,
            "unit_cost_usd": 36.00,
            "ext_cost_usd": 36.00,
            "notes": "Castable 2-finger Miura-ori fingers + rebound dampers",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Soft_Gripper",
            "item_id": "DIY-07",
            "component": "3D-printed Miura-ori split mold + 0.3 mm PET stiffeners",
            "spec": "h/w_c = 0.333 (< 0.6095 crit), 6 pleats/finger",
            "qty": 1,
            "unit_cost_usd": 6.00,
            "ext_cost_usd": 6.00,
            "notes": "Enforces SM_cav >= 1.98 across full grip stroke",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Soft_Gripper",
            "item_id": "DIY-08",
            "component": "60 mL syringe + silicone tubing + pressure/vacuum gauge",
            "spec": "-100 to +150 kPa dial gauge, Luer tees",
            "qty": 1,
            "unit_cost_usd": 18.50,
            "ext_cost_usd": 18.50,
            "notes": "Manual pneumatic actuation & release verification",
        },
        {
            "tier": "DIY_Tabletop_SYS14",
            "subsystem": "Test_Rig",
            "item_id": "DIY-09",
            "component": "50 mm 5 W shaker exciter + PAM8403 amp + M3/M4 hardware",
            "spec": "12-56 Hz broadband drive + fine pre-compression screws",
            "qty": 1,
            "unit_cost_usd": 16.00,
            "ext_cost_usd": 16.00,
            "notes": "Tabletop vibration & shock calibration fixture",
        },
        # --- Tier 2: Industrial 10k-Unit Injection-Molded / Stamped Tile (<$15/tile) ---
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_Memory_Harvester",
            "item_id": "IND-T01",
            "component": "Progressive-die stamped 1095/301 spring array",
            "spec": "Integrated 4-bit graded arches + broadband harvester strip",
            "qty": 1,
            "unit_cost_usd": 1.85,
            "ext_cost_usd": 1.85,
            "notes": "10k-unit reel stamping; precision cam pre-compression",
        },
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_Webster_Acoustic",
            "item_id": "IND-T02",
            "component": "Injection-molded GF-PP/ABS tile + folded dS4 channels",
            "spec": "120x120x28 mm snap-fit clamshell with 4 Webster ducts",
            "qty": 1,
            "unit_cost_usd": 2.40,
            "ext_cost_usd": 2.40,
            "notes": "Amortized 2-cavity steel mold over 10k tiles",
        },
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_Elastomer",
            "item_id": "IND-T03",
            "component": "Overmolded silicone latch damper pads + IP67 seal",
            "spec": "Shore 00-30 rebound-arrest cushions + perimeter gasket",
            "qty": 1,
            "unit_cost_usd": 0.85,
            "ext_cost_usd": 0.85,
            "notes": "Prevents >5x shock rebound unlatching",
        },
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_Sensors",
            "item_id": "IND-T04",
            "component": "Bonded NdFeB magnets + 4x SMD micro-reed/Hall sensors",
            "spec": "Passive non-volatile state sensing (0 W standby)",
            "qty": 1,
            "unit_cost_usd": 2.10,
            "ext_cost_usd": 2.10,
            "notes": "Polled only during RF wake window",
        },
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_RF_Power",
            "item_id": "IND-T05",
            "component": "Planar PCB coil + nanopower PMIC + 470 uF supercap",
            "spec": "BQ25570-class cold-start boost, zero batteries",
            "qty": 1,
            "unit_cost_usd": 3.35,
            "ext_cost_usd": 3.35,
            "notes": "20+ year maintenance-free deployment life",
        },
        {
            "tier": "Industrial_Tile_10k",
            "subsystem": "Tile_RF_Power",
            "item_id": "IND-T06",
            "component": "Sub-GHz / BLE SoC + PCB antenna + automated RF test",
            "spec": "STM32WL/nRF52 class, conformal coated",
            "qty": 1,
            "unit_cost_usd": 2.65,
            "ext_cost_usd": 2.65,
            "notes": "Total industrial tile = $13.20 < $15.00",
        },
        # --- Tier 3: Industrial 10k-Unit Prosthetic/Surgical Gripper Module ---
        {
            "tier": "Industrial_Gripper_10k",
            "subsystem": "Soft_Gripper",
            "item_id": "IND-G01",
            "component": "LSR injection-overmolded Miura-ori 2-finger bellows",
            "spec": "Medical-grade silicone (h/w_c=0.333), PA12 inserts",
            "qty": 1,
            "unit_cost_usd": 8.40,
            "ext_cost_usd": 8.40,
            "notes": "LBB Q2-P1 verified; cavitation-proof to >1e5 cycles",
        },
        {
            "tier": "Industrial_Gripper_10k",
            "subsystem": "Soft_Gripper",
            "item_id": "IND-G02",
            "component": "Injection-molded palm manifold + A3 overload fuse",
            "spec": "Quick-swap bayonet wrist + mechanical relief valve",
            "qty": 1,
            "unit_cost_usd": 4.20,
            "ext_cost_usd": 4.20,
            "notes": "Protects hinge from external impact spikes",
        },
        {
            "tier": "Industrial_Gripper_10k",
            "subsystem": "Soft_Gripper",
            "item_id": "IND-G03",
            "component": "Micro-diaphragm pneumatic pump + solenoid + P-sensor",
            "spec": "0-75 kPa closed-loop drive, 6 V Li-ion/USB-C pack",
            "qty": 1,
            "unit_cost_usd": 14.80,
            "ext_cost_usd": 14.80,
            "notes": "Total industrial gripper = $27.40 vs $5k-$30k hands",
        },
    ]

    diy_total = sum(r["ext_cost_usd"] for r in rows if r["tier"] == "DIY_Tabletop_SYS14")
    ind_tile_total = sum(r["ext_cost_usd"] for r in rows if r["tier"] == "Industrial_Tile_10k")
    ind_gripper_total = sum(r["ext_cost_usd"] for r in rows if r["tier"] == "Industrial_Gripper_10k")

    assert diy_total < 150.0, f"DIY total {diy_total} exceeds $150"
    assert ind_tile_total < 15.0, f"Industrial tile {ind_tile_total} exceeds $15"

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / "sys14_bom.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)

    return {
        "diy_total_usd": round(diy_total, 2),
        "diy_budget_limit_usd": 150.0,
        "diy_under_budget": diy_total < 150.0,
        "industrial_tile_10k_usd": round(ind_tile_total, 2),
        "industrial_tile_limit_usd": 15.0,
        "industrial_tile_under_budget": ind_tile_total < 15.0,
        "industrial_gripper_10k_usd": round(ind_gripper_total, 2),
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# 2. Societal Impact & Economic Lifecycle Model
# ---------------------------------------------------------------------------

def compute_societal_impact_metrics(bom: Dict[str, Any], t14_1: Dict[str, Any], t14_2: Dict[str, Any]) -> Dict[str, Any]:
    """Compute quantitative TCO and societal impact metrics for infrastructure SHM, prosthetics, and noise shielding."""
    # 1. Bridge / Pipeline SHM 20-year Lifecycle TCO for 1,000-node deployment
    # Battery IoT node: $45 unit + $120 labor/lane-closure battery swap every 3 years (6 swaps in 20 yr)
    n_nodes = 1000
    years = np.arange(0, 21)
    bat_unit = 45.0
    bat_swap_visit = 120.0  # truck roll / bridge inspection lane closure per node
    tco_battery_k = []
    tco_sys14_k = []
    tile_cost = bom["industrial_tile_10k_usd"]
    install_cost = 18.0
    for yr in years:
        swaps = yr // 3
        tco_battery_k.append(float(n_nodes * (bat_unit + install_cost + swaps * bat_swap_visit) / 1e3))
        # SYS-14: 0 battery swaps, only 1x initial install (spring-steel endurance >1e5 shocks, 0 W standby)
        tco_sys14_k.append(float(n_nodes * (tile_cost + install_cost) / 1e3))

    savings_20yr_usd = (tco_battery_k[-1] - tco_sys14_k[-1]) * 1e3
    batteries_avoided_per_1k = n_nodes * (20 // 3)

    # 2. Prosthetic Affordability Comparison
    commercial_myoelectric_mid_usd = 15000.0
    sys14_prosthetic_usd = bom["industrial_gripper_10k_usd"]
    cost_reduction_factor = commercial_myoelectric_mid_usd / sys14_prosthetic_usd

    return {
        "shm_1000_node_20yr": {
            "years": [int(y) for y in years],
            "tco_battery_iot_kUSD": tco_battery_k,
            "tco_sys14_zeropower_kUSD": tco_sys14_k,
            "savings_20yr_usd": savings_20yr_usd,
            "batteries_avoided_20yr": int(batteries_avoided_per_1k),
        },
        "prosthetic_affordability": {
            "sys14_gripper_10k_usd": sys14_prosthetic_usd,
            "diy_full_kit_usd": bom["diy_total_usd"],
            "commercial_body_powered_usd": 4500.0,
            "commercial_myoelectric_low_usd": 10000.0,
            "commercial_myoelectric_high_usd": 30000.0,
            "cost_reduction_vs_15k_myoelectric_x": round(cost_reduction_factor, 1),
        },
        "acoustic_shielding_dB": round(t14_1["webster_acoustic_shield"]["transfer_summary"]["stopband_rejection_dB"], 2),
        "gripper_safe_cycles": int(t14_2["gripper_digital_twin"]["fatigue_and_viscoelastic_limits"]["safe_SM2p0_predicted_cycles"]),
    }


# ---------------------------------------------------------------------------
# 3. 300-DPI Publication Figures (4 Figures)
# ---------------------------------------------------------------------------

def _box(ax, x, y, w, h, title, body, fc="#EAF2F8", ec="#124E78", lw=1.6, title_color="#0D3B5E"):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.015",
                           facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h - 0.025, title, ha="center", va="top",
            fontsize=8.5, fontweight="bold", color=title_color, zorder=3)
    ax.text(x + w / 2, y + (h - 0.035) / 2, body, ha="center", va="center",
            fontsize=7.3, color="#1A1A1A", linespacing=1.28, zorder=3)


def _arrow(ax, x1, y1, x2, y2, label="", color="#124E78", rad=0.0, lx_off=0.0, ly_off=0.0):
    arr = FancyArrowPatch((x1, y1), (x2, y2),
                          connectionstyle=f"arc3,rad={rad}",
                          arrowstyle="-|>,head_length=5.5,head_width=3.2",
                          color=color, linewidth=1.5, zorder=4)
    ax.add_patch(arr)
    if label:
        mx, my = (x1 + x2) / 2 + lx_off, (y1 + y2) / 2 + ly_off
        ax.text(mx, my, label, ha="center", va="center", fontsize=7.0,
                fontweight="bold", color=color,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.88),
                zorder=5)


def generate_all_figures(fig_dir: Path, t14_1: Dict[str, Any], t14_2: Dict[str, Any],
                         bom: Dict[str, Any], impact: Dict[str, Any]) -> List[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
    })
    out_paths: List[str] = []

    # ---- Figure 1: SYS-14 Integrated System Architecture Schematic ----
    fig, ax = plt.subplots(figsize=(11.0, 6.2), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.5, 0.97, "SYS-14: Physical-Intelligence Metamaterial Tile & Cavitation-Proof Soft Gripper Architecture",
            ha="center", va="top", fontsize=11.5, fontweight="bold", color="#0D3B5E")
    ax.text(0.5, 0.935, "Cross-Track Synthesis: Q2/Q10 (A3 Cusp Memory & Harvester) + Q8/Q1 (Webster Acoustic Channels) + Q7/Q11 (P_crit=5/2 mu, Q2-P1 LBB, Miura SVD)",
            ha="center", va="top", fontsize=8.0, color="#444444")

    # Subsystem A Header Box
    subA = FancyBboxPatch((0.02, 0.43), 0.46, 0.46, boxstyle="round,pad=0.01,rounding_size=0.018",
                          facecolor="#F4F8FB", edgecolor="#124E78", linewidth=1.8, linestyle="--", zorder=1)
    ax.add_patch(subA)
    ax.text(0.25, 0.878, "SUBSYSTEM A: Zero-Power Tile (120x120x28 mm, USD 13.20/tile)",
            ha="center", va="top", fontsize=7.6, fontweight="bold", color="#124E78")

    _box(ax, 0.035, 0.67, 0.20, 0.16, "4-Bit A3 Shock Memory",
         "1095 steel arches (Q2/Q10)\nThresholds: 2g, 4g, 8g, 16g\n0.00 W standby power\nElastomer anti-rebound pad",
         fc="#E8F4F8", ec="#124E78")
    _box(ax, 0.265, 0.67, 0.20, 0.16, "5x Broadband Harvester",
         f"Bistable 1095 arch (8.14 g)\nGain: {t14_1['broadband_harvester_rf']['off_resonance_power_gain_12_30Hz']:.2f}x (12-30 Hz)\nCoil + Schottky + 470 uF cap\n0 electrochemical batteries",
         fc="#E8F6EF", ec="#2B6E46", title_color="#1D4E31")
    _box(ax, 0.035, 0.45, 0.20, 0.15, "Folded dS4 Webster Shield",
         f"4 parallel 2-pass channels\nGarriga-Sasaki f_cut={t14_1['webster_acoustic_shield']['channel_geometry']['f_cut_GS_Hz']:.0f} Hz\nStopband rej: {t14_1['webster_acoustic_shield']['transfer_summary']['stopband_rejection_dB']:.1f} dB",
         fc="#FEF5E7", ec="#B76E00", title_color="#8A5200")
    _box(ax, 0.265, 0.45, 0.20, 0.15, "Battery-Free RF Burst",
         f"4-bit passive reed/Hall poll\nE_pkt = 225 uJ @ 0 dBm\nCadence: {t14_1['broadband_harvester_rf']['rf_burst_budget']['tau_burst_1g_s']:.2f} s @ 1g\nBridge / Pipeline SHM TX",
         fc="#F5EEF8", ec="#6C3483", title_color="#4A235A")

    _arrow(ax, 0.235, 0.74, 0.265, 0.74, "", color="#2B6E46")
    _arrow(ax, 0.365, 0.67, 0.365, 0.60, "225 uJ", color="#2B6E46", lx_off=0.038)
    _arrow(ax, 0.15, 0.67, 0.265, 0.54, "4-bit word", color="#124E78", lx_off=-0.01, ly_off=0.025)

    # Subsystem B Header Box
    subB = FancyBboxPatch((0.52, 0.43), 0.46, 0.46, boxstyle="round,pad=0.01,rounding_size=0.018",
                          facecolor="#FDF6F6", edgecolor="#A63446", linewidth=1.8, linestyle="--", zorder=1)
    ax.add_patch(subB)
    ax.text(0.75, 0.878, "SUBSYSTEM B: Soft Prosthetic/Surgical Gripper (USD 27.40/hand)",
            ha="center", va="top", fontsize=7.6, fontweight="bold", color="#A63446")

    _box(ax, 0.535, 0.67, 0.20, 0.16, "Miura-Ori Pneumatic Finger",
         "6 pleats, L=78 mm, h/w_c=0.333\nRule: (h/w_c)_crit = 0.6095\nSurgical: Ecoflex 00-30 (34 kPa)\nProsthetic: Dragon Skin 10 (75 kPa)",
         fc="#FDEDEC", ec="#A63446", title_color="#78212F")
    _box(ax, 0.765, 0.67, 0.20, 0.16, "Ball P_crit & LBB Q2-P1 FEA",
         "P_crit = (5/2) mu cavitation bound\nSobolev-Piola q_crit(3) = 9/4\nQ2-P1 spur: 1.4e-14 P_crit\n(vs 1.77e4x P1_T4 artifact)",
         fc="#EBF5FB", ec="#1B4F72", title_color="#154360")
    _box(ax, 0.535, 0.45, 0.20, 0.15, "A3 Wrist Overload Fuse",
         "Shared Q2/Q10 snap-switch\nProtects creases from impact\nPassive tactile release\nZero-power fault latch",
         fc="#E8F4F8", ec="#124E78")
    _box(ax, 0.765, 0.45, 0.20, 0.15, "Fatigue & Creep Envelope",
         "SM_cav >= 1.98 -> >2e5 cycles\n(vs <10^3 cycles if SM<1)\nMullins 12%, 60s creep 4.3%\n0-75 kPa -> 0-10.5 N pinch",
         fc="#FEF9E7", ec="#9A7D0A", title_color="#7D6608")

    _arrow(ax, 0.765, 0.75, 0.735, 0.75, "", color="#1B4F72")
    _arrow(ax, 0.635, 0.67, 0.635, 0.60, "Fuse", color="#124E78", lx_off=-0.032)
    _arrow(ax, 0.735, 0.525, 0.765, 0.525, "", color="#A63446")

    # Bottom Integrated Deployment & Impact Bar
    _box(ax, 0.04, 0.04, 0.92, 0.31, "CLOSED-LOOP DEPLOYMENT & QUANTITATIVE SOCIETAL IMPACT (SYS-14)",
         (
             f"1. Battery-Free Bridge/Pipeline SHM + Acoustic Shield: 1,000-node 20-yr TCO = USD {impact['shm_1000_node_20yr']['tco_sys14_zeropower_kUSD'][-1]:.1f}k "
             f"vs USD {impact['shm_1000_node_20yr']['tco_battery_iot_kUSD'][-1]:.1f}k (saves USD {impact['shm_1000_node_20yr']['savings_20yr_usd']/1e3:.1f}k & avoids {impact['shm_1000_node_20yr']['batteries_avoided_20yr']:,} battery swaps)\n"
             f"2. Affordable Upper-Limb Prosthetics & Surgical Grippers: USD {bom['industrial_gripper_10k_usd']:.2f}/hand (10k LSR) vs USD 5k-30k commercial myoelectric ({impact['prosthetic_affordability']['cost_reduction_vs_15k_myoelectric_x']}x cheaper)\n"
             f"3. Passive Urban/Industrial Noise Barriers: {impact['acoustic_shielding_dB']} dB low-frequency stopband attenuation (<343 Hz) in a ventilated 28 mm tile\n"
             f"4. Complete Open-Source DIY Bench Kit: USD {bom['diy_total_usd']:.2f} (<USD 150 budget) | Industrial Tile: USD {bom['industrial_tile_10k_usd']:.2f}/tile (<USD 15 target)"
         ),
         fc="#F8F9F9", ec="#2C3E50", lw=1.8, title_color="#1C2833")

    _arrow(ax, 0.365, 0.45, 0.365, 0.35, "RF Telemetry", color="#6C3483", lx_off=0.058)
    _arrow(ax, 0.635, 0.45, 0.635, 0.35, "Safe Actuation", color="#A63446", lx_off=0.065)

    p1 = fig_dir / "fig1_sys14_architecture.png"
    fig.savefig(p1, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out_paths.append(str(p1))

    # ---- Figure 2: T14.1 Metamaterial Tile (4-bit Memory, Harvester, Webster, RF Burst) ----
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0), dpi=300)
    mem = t14_1["mechanical_memory_4bit"]
    harv = t14_1["broadband_harvester_rf"]
    ac = t14_1["webster_acoustic_shield"]

    # Panel (a): 4-bit transient latching traces at 6.0g (word 1100) & 20.0g (word 1111) + hysteresis inset
    ax = axes[0, 0]
    t_ms = np.array(mem["shock_t_eval_ms"])
    # Plot 6.0g pulse response for all 4 bits -> bits 0,1 latch (+q_eq), bits 2,3 stay (-q_eq) => 1100!
    shock_6g = [s for s in mem["shock_tests"] if abs(s["a_peak_g"] - 6.0) < 0.1][0]
    colors4 = ["#124E78", "#2B6E46", "#D47A00", "#A63446"]
    for idx, tr in enumerate(shock_6g["bit_trajectories"]):
        arch_i = mem["arches"][idx]
        norm_q = np.array(tr["q_mm_trace"]) / arch_i["q_eq_mm"]
        lbl = f"b{idx} ({arch_i['target_g']:.0f}g): {'LATCH=1' if tr['latched'] else 'HOLD=0'}"
        ax.plot(t_ms, norm_q, color=colors4[idx], lw=1.8, label=lbl)
    ax.axvspan(0, 15, color="#F5B7B1", alpha=0.35, label="15 ms 6.0g shock pulse")
    ax.axhline(0.0, color="#666666", ls=":", lw=1.0)
    ax.set_title("(a) 4-Bit A3 Memory Response to 6.0g Shock (Word = 1100, 0 W)")
    ax.set_xlabel("Time [ms]")
    ax.set_ylabel("Normalized Arch Displacement $q / q_{\\mathrm{eq}}$")
    ax.set_ylim(-1.45, 1.45)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", ncol=2, frameon=True)

    # Panel (b): 5x Broadband Vibration Harvester vs Linear Resonator
    ax = axes[0, 1]
    f_h = [r["f_drive_Hz"] for r in harv["harvester_sweep"]]
    p_b = [r["P_bistable_mW"] for r in harv["harvester_sweep"]]
    p_l = [r["P_linear_mW"] for r in harv["harvester_sweep"]]
    ax.plot(f_h, p_b, "o-", color="#124E78", lw=2.0, ms=4.2, label="A3 Bistable Harvester")
    ax.plot(f_h, p_l, "s--", color="#A63446", lw=1.7, ms=3.8, label="Matched Linear (46 Hz)")
    ax.axvspan(12, 30, color="#D4EFDF", alpha=0.45,
               label=f"Off-res band: {harv['off_resonance_power_gain_12_30Hz']:.2f}x gain")
    ax.set_title("(b) Broadband Vibration Energy Harvesting (1.0g Base Drive)")
    ax.set_xlabel("Excitation Frequency [Hz]")
    ax.set_ylabel("Harvested Power [mW]")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True)

    # Panel (c): Folded dS4 Webster Acoustic Shield S21(f)
    ax = axes[1, 0]
    f_ac = ac["freqs_Hz"]
    ax.plot(f_ac, ac["S21_dS4_dB"], color="#124E78", lw=2.1, label="Folded dS4 sinh Channel (28 mm tile)")
    ax.plot(f_ac, ac["S21_straight_dB"], color="#888888", ls="--", lw=1.5, label="Straight 5 mm Reference Duct")
    f_cut = ac["channel_geometry"]["f_cut_GS_Hz"]
    ax.axvline(f_cut, color="#A63446", ls="-.", lw=1.5, label=f"Garriga-Sasaki cutoff {f_cut:.1f} Hz")
    ax.axvspan(40, 200, color="#FADBD8", alpha=0.35,
               label=f"Stopband rej: {ac['transfer_summary']['stopband_rejection_dB']:.1f} dB")
    ax.set_title("(c) Folded dS4 Webster Acoustic Shield Transmission")
    ax.set_xlabel("Frequency [Hz]")
    ax.set_ylabel("Acoustic Transmission $S_{21}$ [dB]")
    ax.set_ylim(-42, 2)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    # Panel (d): Zero-Battery Supercapacitor Voltage & RF Burst Cadence
    ax = axes[1, 1]
    rf = harv["rf_burst_budget"]
    ax.plot(rf["t_trace_s"], rf["V_cap_trace_V"], color="#2B6E46", lw=2.0, label="470 uF Cap Voltage (0 Batteries)")
    ax.axhline(rf["V_hi_V"], color="#A63446", ls="--", lw=1.2, label=f"RF Burst Trigger ({rf['V_hi_V']:.1f} V)")
    for idx_b, tb in enumerate(rf["burst_times_s"]):
        ax.axvline(tb, color="#6C3483", ls=":", lw=1.1, label="225 uJ BLE/Sub-GHz Burst" if idx_b == 0 else None)
    ax.set_title(f"(d) Zero-Battery RF Burst Cadence ($\\tau_{{\\mathrm{{1g}}}} = {rf['tau_burst_1g_s']:.2f}$ s)")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Storage Capacitor Voltage [V]")
    ax.set_ylim(0, 3.85)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    fig.tight_layout(pad=1.6)
    p2 = fig_dir / "fig2_t14_1_metamaterial_tile_4bit_webster.png"
    fig.savefig(p2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out_paths.append(str(p2))

    # ---- Figure 3: T14.2 Cavitation-Proof Soft Prosthetic/Surgical Gripper ----
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0), dpi=300)
    hd = t14_2["miura_hinge_design"]
    fea = t14_2["fea_lbb_audit_34kPa"]
    gt = t14_2["gripper_digital_twin"]

    # Panel (a): Miura-ori hinge SM_cav vs theta_fold
    ax = axes[0, 0]
    styles = [
        ("hw_0.3330", "#2B6E46", "-", "h/w_c = 0.333 (Safe Nominal)"),
        (f"hw_{hd['critical_h_over_wc_160deg']:.4f}", "#D47A00", "-.", f"(h/w_c)_crit = {hd['critical_h_over_wc_160deg']:.4f}"),
        ("hw_1.0000", "#124E78", "--", "h/w_c = 1.000 (Over-thick)"),
        ("hw_1.5000", "#A63446", ":", "h/w_c = 1.500 (Cavitates)"),
    ]
    for key, col, ls, lbl in styles:
        pts = hd["sweeps_ecoflex30"][key]
        ax.plot([p["theta_fold_deg"] for p in pts], [p["SM_cav"] for p in pts], color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(1.0, color="#000000", ls="--", lw=1.2, label="Cavitation Threshold (SM_cav = 1)")
    ax.axhspan(0, 1.0, color="#FADBD8", alpha=0.35)
    ax.set_title("(a) Miura-Ori Hinge Cavitation Margin (Ecoflex 00-30)")
    ax.set_xlabel("Fold Angle $\\theta_{\\mathrm{fold}}$ [deg] (15=tight, 88=flat)")
    ax.set_ylabel("Cavitation Safety Margin $\\mathrm{SM}_{\\mathrm{cav}} = P_{\\mathrm{crit}}/\\sigma_h$")
    ax.set_ylim(0, 8.5)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True)

    # Panel (b): LBB-Safe Q2-P1 vs Non-LBB FEA Spurious Pressure Spikes
    ax = axes[0, 1]
    labels_fea = ["P1/T4\n(disp)", "H8 1-pt\n(reduced)", "H8 8-pt\n(full)", "P2/T10\n(disp)", "Q2-P1\n(LBB)"]
    ratios_fea = [max(r["spurious_to_Pcrit_ratio"], 1e-15) for r in fea]
    bar_cols = ["#A63446", "#A63446", "#A63446", "#D47A00", "#2B6E46"]
    bars = ax.bar(labels_fea, ratios_fea, color=bar_cols, edgecolor="#222222", linewidth=0.8)
    ax.set_yscale("log")
    ax.axhline(1.0, color="#000000", ls="--", lw=1.2, label="Physical Cavitation $P_{\\mathrm{crit}} = 85$ kPa")
    ax.set_ylim(1e-16, 1e6)
    for b_rect, val in zip(bars, ratios_fea):
        ax.text(b_rect.get_x() + b_rect.get_width() / 2, val * 2.2, f"{val:.1e}",
                ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    ax.set_title("(b) 3D FEA Spurious Cavitation Spike Audit ($q_{\\mathrm{crit}}(3)=9/4$)")
    ax.set_ylabel("Spurious Spike Ratio $P_{\\mathrm{spur}} / P_{\\mathrm{crit}}$ (log)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True)

    # Panel (c): Pneumatic Gripper Pinch Force & Combined Safety Margin
    ax = axes[1, 0]
    p_dr = [c["P_drive_kPa"] for c in gt["prosthetic_safe"]["curve"]]
    f_pr = [c["F_pinch_N"] for c in gt["prosthetic_safe"]["curve"]]
    f_su = [c["F_pinch_N"] for c in gt["surgical_safe"]["curve"]]
    sm_pr = [c["combined_SM_cav"] for c in gt["prosthetic_safe"]["curve"]]
    sm_su = [c["combined_SM_cav"] for c in gt["surgical_safe"]["curve"]]
    l1 = ax.plot(p_dr, f_pr, "-", color="#124E78", lw=2.0, label="Prosthetic Pinch Force [N] (Dragon Skin 10)")
    l2 = ax.plot(p_dr, f_su, "-", color="#2B6E46", lw=2.0, label="Surgical Pinch Force [N] (Ecoflex 00-30)")
    ax.set_xlabel("Pneumatic Drive Pressure $P_{\\mathrm{drive}}$ [kPa]")
    ax.set_ylabel("2-Finger Pinch Force $F_{\\mathrm{pinch}}$ [N]")
    ax.grid(True, alpha=0.25)
    ax2 = ax.twinx()
    l3 = ax2.plot(p_dr, sm_su, "--", color="#A63446", lw=1.6, label="Surgical Combined $\\mathrm{SM}_{\\mathrm{cav}}$")
    ax2.axhline(1.0, color="#A63446", ls=":", lw=1.1)
    ax2.set_ylabel("Combined Safety Margin $\\mathrm{SM}_{\\mathrm{cav}}$", color="#A63446")
    ax2.set_ylim(0, 8.0)
    lines = l1 + l2 + l3
    ax.legend(lines, [l.get_label() for l in lines], loc="upper center", bbox_to_anchor=(0.56, 0.98), frameon=True)
    ax.set_title("(c) Soft Gripper Pinch Force & Cavitation Safety Margin")

    # Panel (d): Cyclic Fatigue Life vs SM_cav & 60s Viscoelastic Creep Inset
    ax = axes[1, 1]
    fv = gt["fatigue_and_viscoelastic_limits"]
    ax.semilogy(fv["SM_grid"], fv["fatigue_cycles"], color="#124E78", lw=2.2, label="Predicted Crack/Void Fatigue Life")
    ax.axvline(1.0, color="#A63446", ls="--", lw=1.3, label="Cavitation Onset ($\\mathrm{SM}_{\\mathrm{cav}}=1$)")
    ax.scatter([2.0, 0.85],
               [fv["safe_SM2p0_predicted_cycles"], fv["cavitating_SM0p85_predicted_cycles"]],
               color=["#2B6E46", "#A63446"], s=55, zorder=5)
    ax.annotate(f"Safe h/w_c=0.333\nSM=2.0: {fv['safe_SM2p0_predicted_cycles']/1e3:.0f}k cyc",
                xy=(2.0, fv["safe_SM2p0_predicted_cycles"]), xytext=(1.95, 1.8e4),
                arrowprops=dict(arrowstyle="->", color="#2B6E46"), fontsize=7.2, color="#2B6E46", fontweight="bold")
    ax.annotate(f"Thick h/w_c=1.5\nSM=0.85: {fv['cavitating_SM0p85_predicted_cycles']:.0f} cyc",
                xy=(0.85, fv["cavitating_SM0p85_predicted_cycles"]), xytext=(1.05, 800),
                arrowprops=dict(arrowstyle="->", color="#A63446"), fontsize=7.2, color="#A63446", fontweight="bold")
    ax.set_title(f"(d) Cyclic Fatigue Life (60 s Creep={fv['creep_60s_force_drop_pct']:.1f}%, Mullins={fv['mullins_first_cycle_softening_pct']:.0f}%)")
    ax.set_xlabel("Cavitation Safety Margin $\\mathrm{SM}_{\\mathrm{cav}}$")
    ax.set_ylabel("Cycles to Internal Tear / Failure")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    fig.tight_layout(pad=1.6)
    p3 = fig_dir / "fig3_t14_2_soft_gripper_cavitation_fea.png"
    fig.savefig(p3, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out_paths.append(str(p3))

    # ---- Figure 4: Dual-Tier BOM Economics & 20-Year Societal Impact ----
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), dpi=300)

    # Panel (a): Cost Comparison (Log Bar)
    ax = axes[0]
    cats = ["Industrial Tile\n(10k/unit)", "Industrial Hand\n(10k/unit)", "DIY Full Kit\n(SYS-14)",
            "Body-Powered\nProsthetic", "Myoelectric\nHand (Mid)"]
    costs = [bom["industrial_tile_10k_usd"], bom["industrial_gripper_10k_usd"], bom["diy_total_usd"],
             4500.0, 15000.0]
    cols = ["#2B6E46", "#124E78", "#2E86C1", "#D47A00", "#A63446"]
    bars = ax.bar(cats, costs, color=cols, edgecolor="#222222", linewidth=0.8)
    ax.set_yscale("log")
    ax.axhline(15.0, color="#2B6E46", ls="--", lw=1.1, label="$15/tile industrial target")
    ax.axhline(150.0, color="#2E86C1", ls=":", lw=1.2, label="$150 DIY kit ceiling")
    ax.set_ylim(1, 60000)
    for b_r, val in zip(bars, costs):
        ax.text(b_r.get_x() + b_r.get_width() / 2, val * 1.28, f"${val:,.2f}" if val < 200 else f"${val:,.0f}",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_title("(a) SYS-14 BOM Targets vs. Commercial Prosthetics")
    ax.set_ylabel("Unit / System Cost [USD, log scale]")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True)

    # Panel (b): 20-Year 1,000-Node SHM Lifecycle TCO
    ax = axes[1]
    shm = impact["shm_1000_node_20yr"]
    ax.step(shm["years"], shm["tco_battery_iot_kUSD"], where="post", color="#A63446", lw=2.2,
            label="Battery IoT SHM (3-yr swap + lane closure)")
    ax.plot(shm["years"], shm["tco_sys14_zeropower_kUSD"], color="#2B6E46", lw=2.4,
            label="SYS-14 Zero-Power Tile (0 battery swaps)")
    ax.fill_between(shm["years"], shm["tco_sys14_zeropower_kUSD"], shm["tco_battery_iot_kUSD"],
                    step="post", color="#D5F5E3", alpha=0.55,
                    label=f"20-yr savings: ${shm['savings_20yr_usd']/1e3:.1f}k / 1k nodes")
    ax.set_title("(b) 20-Year Infrastructure SHM TCO (1,000-Node Bridge/Pipe Fleet)")
    ax.set_xlabel("Deployment Year")
    ax.set_ylabel("Cumulative Cost [$k USD]")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True)

    fig.tight_layout(pad=1.5)
    p4 = fig_dir / "fig4_t14_3_bom_cost_and_societal_impact.png"
    fig.savefig(p4, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out_paths.append(str(p4))

    return out_paths
