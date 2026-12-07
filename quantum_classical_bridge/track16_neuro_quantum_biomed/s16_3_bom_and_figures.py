"""S16.3: Itemized Multi-Tier BOM (sys16_bom.csv), Clinical TCO/Societal Impact Metrics,
and 4 Dynamic 300-DPI Publication Figures for SYS-16.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

BLUE = "#124E78"
RED = "#A63446"
GREEN = "#2B6E46"
AMBER = "#B76E00"
PURPLE = "#6C3483"
SLATE = "#3B4A54"


def build_sys16_bom(out_dir: Path | None = None) -> Dict[str, Any]:
    """Build itemized multi-tier BOM for SYS-16 OPM & Cryo-SQUID helmets and export sys16_bom.csv."""
    rows: List[Dict[str, Any]] = [
        # Tier 1: SYS-16 Wearable 32-ch Spin-Squeezed OPM MEG + Cavitation-Safe Bio-Interface
        {
            "tier": "SYS16_OPM_Wearable_32ch",
            "subsystem": "Quantum_MEG_OPM",
            "item_id": "OPM-01",
            "component": "Spin-squeezed 87Rb OPM sensor pods (3x3x3 mm cell)",
            "spec": "795 nm VCSEL + micro-coil + aerogel thermal barrier (7.5 mm standoff)",
            "qty": 32,
            "proto_unit_usd": 680.00,
            "proto_ext_usd": 21760.00,
            "vol1k_unit_usd": 195.00,
            "vol1k_ext_usd": 6240.00,
            "notes": "7.33 fT/rt(Hz) SSS (10 dB) vs 12.41 fT/rt(Hz) SQL (6.20 vs 11.78 atomic)",
        },
        {
            "tier": "SYS16_OPM_Wearable_32ch",
            "subsystem": "Cavitation_Safe_BioInterface",
            "item_id": "OPM-02",
            "component": "Conformal hydrogel + Miura-ori elastomer bio-interface pads",
            "spec": "Alginate 2wt% (mu=1 kPa) + Ecoflex 00-30 h/w_c=0.333 + A3 3.5 N clip",
            "qty": 32,
            "proto_unit_usd": 45.00,
            "proto_ext_usd": 1440.00,
            "vol1k_unit_usd": 12.00,
            "vol1k_ext_usd": 384.00,
            "notes": "Static scalp pressure 1.60 kPa < 2.50 kPa Ball P_crit (SM>=1.56); Miura min SM>=1.76",
        },
        {
            "tier": "SYS16_OPM_Wearable_32ch",
            "subsystem": "Helmet_And_FUS_Port",
            "item_id": "OPM-03",
            "component": "Ergonomic carbon/PA12 helmet frame + 0.50 MHz FUS port",
            "spec": "Adjustable pediatric-to-adult suspension, MI<=0.22 acoustic coupler",
            "qty": 1,
            "proto_unit_usd": 2850.00,
            "proto_ext_usd": 2850.00,
            "vol1k_unit_usd": 780.00,
            "vol1k_ext_usd": 780.00,
            "notes": "Rigid head-mounted frame eliminates 5 mm pediatric motion blur",
        },
        {
            "tier": "SYS16_OPM_Wearable_32ch",
            "subsystem": "Magnetic_Shielding",
            "item_id": "OPM-04",
            "component": "Portable 2-layer mu-metal + active bi-planar nulling booth",
            "spec": "Compact 1.2x1.2x2.0 m clinic footprint, 2.5 fT/rt(Hz) Johnson floor",
            "qty": 1,
            "proto_unit_usd": 14200.00,
            "proto_ext_usd": 14200.00,
            "vol1k_unit_usd": 4600.00,
            "vol1k_ext_usd": 4600.00,
            "notes": "Zero MSR room renovation or 10 L/day liquid-He boiloff",
        },
        {
            "tier": "SYS16_OPM_Wearable_32ch",
            "subsystem": "Readout_Localization",
            "item_id": "OPM-05",
            "component": "32-ch FPGA lock-in + real-time Tikhonov sLORETA workstation",
            "spec": "250 Hz MEG bandwidth, automated L-curve regularization",
            "qty": 1,
            "proto_unit_usd": 8250.00,
            "proto_ext_usd": 8250.00,
            "vol1k_unit_usd": 2196.00,
            "vol1k_ext_usd": 2196.00,
            "notes": "Sub-5 mm cortical focus localization in real time",
        },
        # Tier 2: SYS-16 4.2 K Cryo-Compact Nb rf-SQUID + -109 dB Si3N4 Optical MEG Helmet
        {
            "tier": "SYS16_CryoSQUID_Optical_32ch",
            "subsystem": "Quantum_MEG_SQUID",
            "item_id": "SQD-01",
            "component": "4.2 K Nb rf-SQUID chips + 12 mm superconducting pickup coils",
            "spec": "I_c=2.0 uA, L=250 pH, C=80 fF, beta_L=1.519; 2.03 fT/rt(Hz) intrinsic",
            "qty": 32,
            "proto_unit_usd": 420.00,
            "proto_ext_usd": 13440.00,
            "vol1k_unit_usd": 115.00,
            "vol1k_ext_usd": 3680.00,
            "notes": "Anchored to Q2/Q10 Nb rf-SQUID benchmark",
        },
        {
            "tier": "SYS16_CryoSQUID_Optical_32ch",
            "subsystem": "Cryo_Optical_Readout",
            "item_id": "SQD-02",
            "component": "Kovacic-SUSY Si3N4 (-109.57 dB) optical MUX + 4.2 K AQFP",
            "spec": "16-DWDM x 2-mode (TE0/TE1) BTO/Si3N4 PICs, 2 fibers for 32 ch",
            "qty": 2,
            "proto_unit_usd": 11200.00,
            "proto_ext_usd": 22400.00,
            "vol1k_unit_usd": 3100.00,
            "vol1k_ext_usd": 6200.00,
            "notes": "22.6x 4.2 K heat-load cut (0.82 mW vs 18.5 mW coax); zero RIN collapse",
        },
        {
            "tier": "SYS16_CryoSQUID_Optical_32ch",
            "subsystem": "Micro_Cryostat",
            "item_id": "SQD-03",
            "component": "Vacuum-MLI 4.2 K conformal cap + umbilical closed-loop cryocooler",
            "spec": "12.0 mm scalp standoff, 1.15 W wall-plug optical/AQFP cryo overhead",
            "qty": 1,
            "proto_unit_usd": 58000.00,
            "proto_ext_usd": 58000.00,
            "vol1k_unit_usd": 21500.00,
            "vol1k_ext_usd": 21500.00,
            "notes": "Closed-loop dry 4.2 K cooling; zero liquid-He refills",
        },
        {
            "tier": "SYS16_CryoSQUID_Optical_32ch",
            "subsystem": "Cavitation_Safe_BioInterface",
            "item_id": "SQD-04",
            "component": "Conformal hydrogel + Miura-ori elastomer bio-interface pads",
            "spec": "Alginate 2wt% + Ecoflex 00-30 h/w_c=0.333 + A3 3.5 N clip",
            "qty": 32,
            "proto_unit_usd": 45.00,
            "proto_ext_usd": 1440.00,
            "vol1k_unit_usd": 12.00,
            "vol1k_ext_usd": 384.00,
            "notes": "Identical cavitation-safe bio-coupling interface",
        },
        {
            "tier": "SYS16_CryoSQUID_Optical_32ch",
            "subsystem": "Room_Temp_Optical_DAQ",
            "item_id": "SQD-05",
            "component": "1550 nm DWDM laser bank + optical RX + FPGA sLORETA processor",
            "spec": "2.59 fT/rt(Hz) combined helmet floor across 32 ch",
            "qty": 1,
            "proto_unit_usd": 17120.00,
            "proto_ext_usd": 17120.00,
            "vol1k_unit_usd": 5036.00,
            "vol1k_ext_usd": 5036.00,
            "notes": "Complete warm optical transceiver & clinical workstation",
        },
    ]

    # Exact reconciliation check
    for r in rows:
        assert abs(r["qty"] * r["proto_unit_usd"] - r["proto_ext_usd"]) < 1e-6
        assert abs(r["qty"] * r["vol1k_unit_usd"] - r["vol1k_ext_usd"]) < 1e-6

    opm_proto = sum(r["proto_ext_usd"] for r in rows if r["tier"] == "SYS16_OPM_Wearable_32ch")
    opm_vol = sum(r["vol1k_ext_usd"] for r in rows if r["tier"] == "SYS16_OPM_Wearable_32ch")
    sqd_proto = sum(r["proto_ext_usd"] for r in rows if r["tier"] == "SYS16_CryoSQUID_Optical_32ch")
    sqd_vol = sum(r["vol1k_ext_usd"] for r in rows if r["tier"] == "SYS16_CryoSQUID_Optical_32ch")

    if out_dir is not None:
        csv_path = out_dir / "sys16_bom.csv"
        fieldnames = [
            "tier", "subsystem", "item_id", "component", "spec", "qty",
            "proto_unit_usd", "proto_ext_usd", "vol1k_unit_usd", "vol1k_ext_usd", "notes",
        ]
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)

    # 10-year Clinical TCO comparison
    lhe_capex = 2_000_000.0
    lhe_annual_opex = 75_000.0  # liquid He refills + MSR maintenance
    lhe_10yr_tco = lhe_capex + 10.0 * lhe_annual_opex

    opm_annual_opex = 2_000.0  # consumables/hydrogel pads
    opm_10yr_tco_proto = opm_proto + 10.0 * opm_annual_opex
    opm_10yr_tco_vol = opm_vol + 10.0 * opm_annual_opex

    sqd_annual_opex = 4_500.0  # cryocooler service + hydrogel pads
    sqd_10yr_tco_proto = sqd_proto + 10.0 * sqd_annual_opex
    sqd_10yr_tco_vol = sqd_vol + 10.0 * sqd_annual_opex

    return {
        "opm_proto_usd": opm_proto,
        "opm_vol1k_usd": opm_vol,
        "cryosquid_proto_usd": sqd_proto,
        "cryosquid_vol1k_usd": sqd_vol,
        "fixed_306ch_lhe_capex_usd": lhe_capex,
        "fixed_306ch_lhe_10yr_tco_usd": lhe_10yr_tco,
        "opm_10yr_tco_proto_usd": opm_10yr_tco_proto,
        "opm_10yr_tco_vol1k_usd": opm_10yr_tco_vol,
        "cryosquid_10yr_tco_proto_usd": sqd_10yr_tco_proto,
        "cryosquid_10yr_tco_vol1k_usd": sqd_10yr_tco_vol,
        "tco_reduction_opm_vol_vs_lhe": lhe_10yr_tco / opm_10yr_tco_vol,
        "capex_reduction_opm_vol_vs_lhe": lhe_capex / opm_vol,
        "items": rows,
    }


def _box(
    ax: plt.Axes, x: float, y: float, w: float, h: float,
    title: str, sub: str, fc: str, ec: str, fs_t: float = 8.4, fs_s: float = 6.9
) -> None:
    p = patches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.010,rounding_size=0.016",
        facecolor=fc, edgecolor=ec, linewidth=1.5
    )
    ax.add_patch(p)
    ax.text(x + w / 2, y + h * 0.67, title, ha="center", va="center",
            fontsize=fs_t, fontweight="bold", color="#111111")
    if sub:
        ax.text(x + w / 2, y + h * 0.28, sub, ha="center", va="center",
                fontsize=fs_s, color="#222222")


def generate_fig1_architecture(
    s16_1: Dict[str, Any], s16_2: Dict[str, Any], bom: Dict[str, Any], out_path: Path
) -> None:
    """Fig 1 (300 DPI): Integrated SYS-16 Schematic dynamically populated from simulation results."""
    nb = s16_1["noise_budgets"]
    opm_sss = nb["opm_room_temp"]["asd_total_sss_fT_rthz"]
    opm_sql = nb["opm_room_temp"]["asd_total_sql_fT_rthz"]
    sqd_asd = nb["cryo_squid_optical"]["asd_total_fT_rthz"]
    ep_opm = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["SYS16_OPM_SSS_32ch"]["mean_loc_err_mm"]
    ep_sqd = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["SYS16_CryoSQUID_Optical_32ch"]["mean_loc_err_mm"]
    ep_ped = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["Fixed_306ch_Pediatric_5mmMotion"]["mean_loc_err_mm"]

    mi_intra = s16_2["cavitation_map"]["acoustic_mi_safety"]["mi_intracranial"]
    sm_hinge = s16_2["miura_and_lbb_fea"]["hinge_min_sm"]["safe_0p333"]
    tvd_fus = s16_2["muscl_kt_fus"]["safe_tvd_ratio"]
    opm_vol_k = bom["opm_vol1k_usd"] / 1e3
    sqd_vol_k = bom["cryosquid_vol1k_usd"] / 1e3
    tco_x = bom["tco_reduction_opm_vol_vs_lhe"]

    fig, ax = plt.subplots(figsize=(13.2, 6.8), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(
        0.5, 0.96,
        "SYS-16 Integrated Architecture: Wearable Quantum MEG Helmet & Cavitation-Safe Neural Bio-Interface",
        ha="center", va="center", fontsize=12.3, fontweight="bold", color=BLUE
    )

    # Background Zone Containers
    zones = [
        (0.02, 0.16, 0.30, 0.74, "1. Brain & Bio-Coupling (Q7/Q11/Q14)", "#FFF7ED", AMBER),
        (0.345, 0.16, 0.315, 0.74, "2. 32-Ch Quantum MEG (Q2/Q3/Q8/Q10/Q12)", "#EBF8FF", BLUE),
        (0.685, 0.16, 0.295, 0.74, "3. Localization & Clinical Governance", "#F0FFF4", GREEN),
    ]
    for zx, zy, zw, zh, zlbl, zfc, zec in zones:
        ax.add_patch(patches.FancyBboxPatch(
            (zx, zy), zw, zh, boxstyle="round,pad=0.008,rounding_size=0.015",
            facecolor=zfc, edgecolor=zec, linewidth=1.4, linestyle="--"
        ))
        ax.text(zx + zw / 2, zy + zh - 0.032, zlbl, ha="center", va="center",
                fontsize=7.7, fontweight="bold", color=zec)

    # Zone 1 Boxes
    _box(ax, 0.04, 0.67, 0.26, 0.16,
         "Cortical Parenchyma (mu = 1-3 kPa)",
         "Ball P_crit = 2.5-7.5 kPa; Sarvas tangential dipole\n"
         "Epilepsy (56 mm) & Motor M1 (70 mm) foci",
         "#FFFFFF", AMBER)
    _box(ax, 0.04, 0.44, 0.26, 0.17,
         "Alginate/Ecoflex Coupling + Miura Liner",
         f"Z=1.51 MRayl (0.017% refl); P_contact=1.6 kPa\n"
         f"Miura h/w_c=0.333 (SM_cav>={sm_hinge:.2f}) + A3 3.5 N clip",
         "#FFFFFF", RED)
    _box(ax, 0.04, 0.20, 0.26, 0.18,
         "Shock-Free FUS Port (0.50 MHz)",
         f"Intracranial MI={mi_intra:.3f} (<0.45 BBB, <1.9 FDA)\n"
         f"Q11 MUSCL-KT TVD={tvd_fus:.4f}, Q2-P1 LBB verified",
         "#FFFFFF", PURPLE)

    # Zone 2 Boxes
    _box(ax, 0.37, 0.56, 0.27, 0.27,
         "Option A: Room-Temp Spin-Squeezed OPM",
         f"32x 87Rb pods (7.5 mm standoff, skin <=36.2 C)\n"
         f"Escher-Huelga 250 Hz MEG: {opm_sss:.2f} fT/rt(Hz)\n"
         f"(vs {opm_sql:.2f} SQL) | Zero cryogens",
         "#FFFFFF", BLUE)
    _box(ax, 0.365, 0.20, 0.275, 0.29,
         "Option B: 4.2 K Nb rf-SQUID\n+ -109 dB Si3N4 Readout",
         f"32x Nb SQUIDs (beta_L=1.519, 12 mm standoff)\n"
         f"2 fibers (16-DWDM x 2 SUSY modes + AQFP MUX)\n"
         f"{sqd_asd:.2f} fT/rt(Hz) | 22.6x cryo heat cut (0.82 mW)",
         "#FFFFFF", GREEN, fs_t=8.0, fs_s=6.7)

    # Zone 3 Boxes
    _box(ax, 0.705, 0.57, 0.255, 0.26,
         "Tikhonov sLORETA Localization",
         f"Epilepsy error: {ep_opm:.2f} mm (OPM SSS) /\n"
         f"{ep_sqd:.2f} mm (Cryo-SQUID) vs {ep_ped:.2f} mm\n"
         f"in fixed 306-ch LHe w/ pediatric motion",
         "#FFFFFF", GREEN)
    _box(ax, 0.705, 0.20, 0.255, 0.30,
         "Clinical Access & Neurorights",
         f"1k-scale: USD {opm_vol_k:.1f}k (OPM) / {sqd_vol_k:.1f}k (SQUID)\n"
         f"vs USD 2,000k fixed LHe ({tco_x:.1f}x 10-yr TCO cut)\n"
         "FDA Class II/III + Local Edge Encryption",
         "#FFFFFF", SLATE)

    # Connecting Arrows
    arrow_kw = dict(arrowstyle="-|>", mutation_scale=13, lw=1.7)
    ax.annotate("", xy=(0.365, 0.70), xytext=(0.30, 0.74), arrowprops=dict(color=BLUE, **arrow_kw))
    ax.annotate("", xy=(0.365, 0.35), xytext=(0.30, 0.52), arrowprops=dict(color=GREEN, **arrow_kw))
    ax.annotate("", xy=(0.705, 0.70), xytext=(0.64, 0.70), arrowprops=dict(color=BLUE, **arrow_kw))
    ax.annotate("", xy=(0.705, 0.65), xytext=(0.64, 0.35), arrowprops=dict(color=GREEN, **arrow_kw))
    ax.annotate("", xy=(0.832, 0.50), xytext=(0.832, 0.57), arrowprops=dict(color=SLATE, **arrow_kw))

    # Dynamic Bottom KPI Banner (100% derived from live outputs)
    banner_txt = (
        f"VERIFIED SYS-16 KPIs: OPM-SSS {opm_sss:.2f} fT/rt(Hz) | Cryo-SQUID {sqd_asd:.2f} fT/rt(Hz) | "
        f"Epilepsy Loc {ep_sqd:.2f}-{ep_opm:.2f} mm (vs {ep_ped:.2f} mm Fixed Motion)\n"
        f"Intracranial MI={mi_intra:.3f} (<0.45 BBB) | Miura SM>={sm_hinge:.2f} | "
        f"MUSCL-KT TVD={tvd_fus:.4f} | 10-Yr TCO {tco_x:.1f}x Lower (Zero LHe)"
    )
    _box(ax, 0.02, 0.025, 0.96, 0.10, banner_txt, "", "#124E78", "#124E78", fs_t=7.7, fs_s=0)
    ax.texts[-1].set_color("#FFFFFF")
    ax.texts[-1].set_position((0.5, 0.075))

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_fig2_meg_and_localization(s16_1: Dict[str, Any], out_path: Path) -> None:
    """Fig 2 (300 DPI): Escher-Huelga MEG Noise Budget & 32-Ch vs 306-Ch Cortical Localization."""
    nb = s16_1["noise_budgets"]
    opm = nb["opm_room_temp"]
    sqd = nb["cryo_squid_optical"]
    loc = s16_1["localization"]

    fig, axs = plt.subplots(2, 2, figsize=(12.8, 8.6), dpi=300)

    # Panel (a): Escher-Huelga T_int sweep
    ax = axs[0, 0]
    t_ms = np.array(opm["sweep_T_ms"])
    ax.plot(t_ms, opm["sweep_asd_sql"], color=RED, lw=2.0, label="87Rb OPM SQL (xi0^2=1.0)")
    ax.plot(t_ms, opm["sweep_asd_sss"], color=BLUE, lw=2.2, label="87Rb OPM SSS (10 dB, C0=0.90)")
    ax.axhline(sqd["asd_total_fT_rthz"], color=GREEN, ls="--", lw=1.8,
               label=f"4.2 K Nb rf-SQUID + -109 dB Si3N4 ({sqd['asd_total_fT_rthz']:.2f} fT)")
    ax.axvline(opm["T_cap_meg_ms"], color=AMBER, ls=":", lw=1.8,
               label=f"250 Hz MEG Cap T={opm['T_cap_meg_ms']:.1f} ms")
    ax.scatter([opm["T_opt_escher_sql_ms"], opm["T_opt_escher_sss_ms"]],
               [opm["asd_opt_escher_sql_fT_rthz"], opm["asd_opt_escher_sss_fT_rthz"]],
               color=[RED, BLUE], zorder=5, s=45)
    ax.set_xlabel("Interrogation Time T [ms]")
    ax.set_ylabel("Atomic / Total ASD [fT / sqrt(Hz)]")
    ax.set_title("(a) Escher-Huelga Spin-Exchange Dephasing Limit")
    ax.set_ylim(0, 22)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper right")

    # Panel (b): Noise floor breakdown
    ax = axs[0, 1]
    labels = ["OPM SQL\n(300K)", "OPM SSS\n(300K, 10dB)", "Cryo-SQUID\n(-109 dB Si3N4)", "Cryo-SQUID\n(Abrupt -21 dB)"]
    vals = [
        opm["asd_total_sql_fT_rthz"],
        opm["asd_total_sss_fT_rthz"],
        sqd["asd_total_fT_rthz"],
        sqd["asd_total_abrupt_fail_fT_rthz"],
    ]
    colors = [AMBER, BLUE, GREEN, RED]
    bars = ax.bar(labels, vals, color=colors, width=0.56, edgecolor="#222222", lw=0.8)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.45, f"{v:.2f}", ha="center", va="bottom",
                fontsize=8.5, fontweight="bold")
    ax.axhline(3.0, color=SLATE, ls="--", lw=1.4, label="Fixed 306-ch LHe Ref (3.0 fT)")
    ax.set_ylabel("Total Sensor Noise [fT / sqrt(Hz)]")
    ax.set_title("(b) Sensor Noise Budget & -109 dB Optical RIN Guard")
    ax.set_ylim(0, max(vals) * 1.18)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper left")

    # Panel (c): Cortical Dipole Localization Error (M1 vs Epilepsy)
    ax = axs[1, 0]
    m_keys = [
        "SYS16_CryoSQUID_Optical_32ch",
        "SYS16_OPM_SSS_32ch",
        "SYS16_OPM_SQL_32ch",
        "Fixed_306ch_Adult_Static",
        "Fixed_306ch_Pediatric_5mmMotion",
    ]
    m_lbls = ["32ch Cryo\nSQUID", "32ch OPM\nSSS", "32ch OPM\nSQL", "306ch LHe\nStatic", "306ch LHe\n5mm Motion"]
    x_idx = np.arange(len(m_keys))
    w = 0.34
    err_m1 = [loc["foci"]["Motor_Cortex_M1"]["modalities"][k]["mean_loc_err_mm"] for k in m_keys]
    err_ep = [loc["foci"]["Temporal_Epilepsy_Focus"]["modalities"][k]["mean_loc_err_mm"] for k in m_keys]
    b1 = ax.bar(x_idx - w / 2, err_m1, width=w, color=BLUE, label="Motor Cortex M1 (r=70 mm)")
    b2 = ax.bar(x_idx + w / 2, err_ep, width=w, color=PURPLE, label="Temporal Epilepsy (r=56 mm)")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.15, f"{h:.2f}", ha="center", va="bottom", fontsize=7.2)
    ax.axhline(5.0, color=RED, ls="--", lw=1.4, label="5.0 mm Neurosurgical Spec")
    ax.set_xticks(x_idx)
    ax.set_xticklabels(m_lbls, fontsize=8.0)
    ax.set_ylabel("Mean Localization Error [mm]")
    ax.set_title("(c) 32-Ch Conformal Helmet vs. 306-Ch Fixed Dewar (N=40 MC)")
    ax.set_ylim(0, max(max(err_m1), max(err_ep)) * 1.25)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel (d): Tikhonov Regularization Sweep (Falsification of lambda->0 and lambda->1e6)
    ax = axs[1, 1]
    sw = loc["tikhonov_sweep_opm_sss"]
    alps = [r["alpha_reg"] for r in sw]
    errs_slo = [r["loc_err_mm"] for r in sw]
    errs_mne = [r["loc_err_mne_mm"] for r in sw]
    ax.semilogx(alps, errs_slo, "o-", color=BLUE, lw=2.0, ms=6, label="sLORETA (Variance-Normalized)")
    ax.semilogx(alps, errs_mne, "s--", color=AMBER, lw=1.7, ms=5, label="Unnormalized Tikhonov MNE")
    ax.axvline(loc["alpha_reg_opt"], color=GREEN, ls="--", lw=1.6,
               label=f"Optimal alpha={loc['alpha_reg_opt']:.2f}")
    ax.axhline(5.0, color=RED, ls=":", lw=1.4, label="5.0 mm Clinical Ceiling")
    ax.set_xlabel("Tikhonov Regularization Ratio alpha_reg")
    ax.set_ylabel("Localization Error [mm]")
    ax.set_title("(d) Tikhonov Stability vs. Under/Over-Regularization")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_fig3_cavitation_biointerface(s16_2: Dict[str, Any], out_path: Path) -> None:
    """Fig 3 (300 DPI): Cavitation-Safe Tissue/Hydrogel Map, MI Safety, LBB/Miura, and MUSCL-KT."""
    cav = s16_2["cavitation_map"]
    mi_s = cav["acoustic_mi_safety"]
    fea = s16_2["miura_and_lbb_fea"]
    mus = s16_2["muscl_kt_fus"]

    fig, axs = plt.subplots(2, 2, figsize=(12.8, 8.6), dpi=300)

    # Panel (a): Ball P_crit = 2.5*mu & Laplace P_onset across tissue & coupling pads
    ax = axs[0, 0]
    cat = cav["catalog"]
    short_names = [
        "Brain\nGray", "Brain\nMean", "Brain\nWhite",
        "Alginate\n2wt%", "Gelatin\n4wt%", "Agarose\n1.5wt%", "Ecoflex\n00-10", "Ecoflex\n00-30"
    ]
    sub_cat = cat[:8]
    p_nh = [c["P_crit_NH_kPa"] for c in sub_cat]
    p_on = [c["P_onset_kPa"] for c in sub_cat]
    x_i = np.arange(len(sub_cat))
    ax.bar(x_i - 0.18, p_nh, width=0.35, color=BLUE, label="Ball P_crit = (5/2) mu")
    ax.bar(x_i + 0.18, p_on, width=0.35, color=AMBER, label="Laplace P_onset (R0=5-15 um)")
    ax.axhline(cav["scalp_contact_pressure_kPa"], color=GREEN, ls="--", lw=1.8,
               label=f"SYS-16 Static Contact ({cav['scalp_contact_pressure_kPa']:.2f} kPa)")
    ax.set_xticks(x_i)
    ax.set_xticklabels(short_names, fontsize=7.5)
    ax.set_ylabel("Tensile Cavitation Threshold [kPa]")
    ax.set_title("(a) Brain Parenchyma & Hydrogel Ball Cavitation Limits")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel (b): Acoustic Mechanical Index (MI) safe operating window
    ax = axs[0, 1]
    freqs = np.array(mi_s["freqs_MHz"])
    ax.plot(freqs, mi_s["p_neg_fda_kPa"], color=RED, lw=2.0, ls="--", label="FDA Diagnostic Limit (MI=1.90)")
    ax.plot(freqs, mi_s["p_neg_bbb_kPa"], color=AMBER, lw=2.0, label="Neuro BBB Opening Threshold (MI=0.45)")
    ax.plot(freqs, mi_s["p_neg_sys16_kPa"], color=GREEN, lw=2.2, label="SYS-16 External Target (MI=0.22)")
    ax.fill_between(freqs, 0, mi_s["p_neg_bbb_kPa"], color=GREEN, alpha=0.12)
    ax.scatter([mi_s["f0_MHz"], mi_s["f0_MHz"]],
               [mi_s["p_neg_external_kPa"], mi_s["p_neg_intracranial_kPa"]],
               color=[BLUE, PURPLE], s=55, zorder=5)
    ax.annotate(f"Ext: {mi_s['p_neg_external_kPa']:.1f} kPa\n(MI={mi_s['mi_nominal_external']:.2f})",
                xy=(mi_s["f0_MHz"], mi_s["p_neg_external_kPa"]),
                xytext=(mi_s["f0_MHz"] + 0.35, mi_s["p_neg_external_kPa"] + 280),
                arrowprops=dict(arrowstyle="->", color=BLUE), fontsize=7.6, color=BLUE)
    ax.annotate(f"Intracranial: {mi_s['p_neg_intracranial_kPa']:.1f} kPa\n(MI={mi_s['mi_intracranial']:.3f})",
                xy=(mi_s["f0_MHz"], mi_s["p_neg_intracranial_kPa"]),
                xytext=(mi_s["f0_MHz"] + 0.75, mi_s["p_neg_intracranial_kPa"] + 580),
                arrowprops=dict(arrowstyle="->", color=PURPLE), fontsize=7.6, color=PURPLE)
    ax.set_xlabel("Ultrasound Frequency f [MHz]")
    ax.set_ylabel("Peak Rarefactional Pressure |P_neg| [kPa]")
    ax.set_title("(b) Cavitation-Safe Transcranial MI Envelope")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, loc="upper left")

    # Panel (c): Miura-ori hinge SM_cav & Q2-P1 LBB audit inset text
    ax = axs[1, 0]
    th = np.array(fea["thetas_deg"])
    ax.plot(th, fea["hinge_sm_curves"]["safe_0p333"], color=GREEN, lw=2.3,
            label=f"Safe Hinge h/w_c=0.333 (min SM={fea['hinge_min_sm']['safe_0p333']:.2f})")
    ax.plot(th, fea["hinge_sm_curves"]["critical_0p6095"], color=AMBER, lw=1.8, ls="--",
            label="Critical (h/w_c)_crit=0.6095 (Q11/Q14)")
    ax.plot(th, fea["hinge_sm_curves"]["unsafe_1p500"], color=RED, lw=2.0,
            label=f"Unsafe Hinge h/w_c=1.50 (min SM={fea['hinge_min_sm']['unsafe_1p500']:.2f})")
    ax.axhline(1.0, color="#111111", ls=":", lw=1.4, label="Cavitation Threshold SM_cav = 1.0")
    ax.text(0.97, 0.95,
            "LBB FEA Audit (q_crit=9/4):\n"
            "Q2-P1 mixed: 1.44e-14 P_crit (PASS)\n"
            "P1-T4 disp:  1.77e+04 P_crit (FAIL)\n"
            "H8-1pt red:  1.64e+03 P_crit (FAIL)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.35", fc="#F7FAFC", ec=SLATE, alpha=0.95))
    ax.set_xlabel("Miura-Ori Conformal Fold Angle theta [deg]")
    ax.set_ylabel("Cavitation Safety Margin SM_cav")
    ax.set_title("(c) Miura-Ori Helmet Liner Safety & LBB FEA Audit")
    ax.set_ylim(0, 6.0)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, loc="center right")

    # Panel (d): Q11 MUSCL-KT FUS Acoustic Pulse vs High-MI / Lax-Wendroff
    ax = axs[1, 1]
    x_mm = np.array(mus["x_c"]) * 60.0
    ax.axvspan(0, 15, color="#D6EAF8", alpha=0.65, label="Hydrogel Pad")
    ax.axvspan(15, 22.8, color="#D5D8DC", alpha=0.75, label="Cranial Bone")
    ax.axvspan(22.8, 60, color="#FADBD8", alpha=0.45, label="Brain Parenchyma")
    ax.plot(x_mm, mus["p_init_safe"], color=SLATE, lw=1.2, ls=":", label="Initial FUS Pulse (MI=0.22)")
    ax.plot(x_mm, mus["p_final_safe"], color=GREEN, lw=2.1,
            label=f"Safe Intracranial MUSCL-KT (TVD={mus['safe_tvd_ratio']:.4f})")
    ax.plot(x_mm, np.array(mus["p_final_shock_lax_wendroff"]) * 0.25, color=RED, lw=1.1, alpha=0.75,
            label=f"Naive Lax-Wendroff x0.25 (TVD={mus['shock_lw_tvd_ratio']:.2f} Gibbs)")
    ax.set_xlabel("Transcranial Propagation Depth x [mm]")
    ax.set_ylabel("Scaled Acoustic Pressure [MI units]")
    ax.set_title("(d) Q11 MUSCL-KT Shock-Free FUS Verification")
    ax.set_ylim(-0.7, 0.7)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, loc="lower right")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_fig4_bom_and_societal_impact(
    s16_1: Dict[str, Any], bom: Dict[str, Any], out_path: Path
) -> None:
    """Fig 4 (300 DPI): Multi-Tier BOM, 10-Yr Clinical TCO, and Societal Impact Metrics."""
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 5.2), dpi=300)

    # Panel (a): Capital & 10-yr TCO Comparison (log scale)
    ax = axs[0]
    cats = [
        "Fixed 306-ch\nLHe MEG",
        "SYS-16 CryoSQUID\n(Proto)",
        "SYS-16 OPM\n(Proto)",
        "SYS-16 CryoSQUID\n(1k Scale)",
        "SYS-16 OPM\n(1k Scale)",
    ]
    capex_k = [
        bom["fixed_306ch_lhe_capex_usd"] / 1e3,
        bom["cryosquid_proto_usd"] / 1e3,
        bom["opm_proto_usd"] / 1e3,
        bom["cryosquid_vol1k_usd"] / 1e3,
        bom["opm_vol1k_usd"] / 1e3,
    ]
    tco_k = [
        bom["fixed_306ch_lhe_10yr_tco_usd"] / 1e3,
        bom["cryosquid_10yr_tco_proto_usd"] / 1e3,
        bom["opm_10yr_tco_proto_usd"] / 1e3,
        bom["cryosquid_10yr_tco_vol1k_usd"] / 1e3,
        bom["opm_10yr_tco_vol1k_usd"] / 1e3,
    ]
    x_i = np.arange(len(cats))
    b1 = ax.bar(x_i - 0.18, capex_k, width=0.35, color=BLUE, label="System CapEx [$k USD]")
    b2 = ax.bar(x_i + 0.18, tco_k, width=0.35, color=AMBER, label="10-Yr Clinical TCO [$k USD]")
    ax.set_yscale("log")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h * 1.12, f"${h:,.0f}k" if h >= 100 else f"${h:.1f}k",
                ha="center", va="bottom", fontsize=7.1, fontweight="bold")
    ax.set_xticks(x_i)
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylabel("Cost [$k USD, log scale]")
    ax.set_title("(a) Hospital CapEx & 10-Year TCO (Zero Liquid-He Refills)")
    ax.set_ylim(5, 8000)
    ax.grid(axis="y", which="both", alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper right")

    # Panel (b): Clinical & Societal Impact Summary Card + Pediatric/Epilepsy SNR Gain
    ax = axs[1]
    ep_opm = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["SYS16_OPM_SSS_32ch"]
    ep_sqd = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["SYS16_CryoSQUID_Optical_32ch"]
    ep_ped = s16_1["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]["Fixed_306ch_Pediatric_5mmMotion"]

    metrics = [
        "Epilepsy Peak Signal\n(OPM vs Fixed Ped.)",
        "Pediatric Localization\nGain (vs 5mm Motion)",
        "4.2 K Cryo Heat Cut\n(Optical vs Coax)",
        "10-Yr Hospital TCO\nReduction (OPM 1k)",
    ]
    gains = [
        ep_opm["peak_signal_fT"] / max(ep_ped["peak_signal_fT"], 1e-6),
        ep_ped["mean_loc_err_mm"] / max(ep_sqd["mean_loc_err_mm"], 1e-6),
        s16_1["noise_budgets"]["cryo_squid_optical"]["heat_load_reduction_factor"],
        bom["tco_reduction_opm_vol_vs_lhe"],
    ]
    cols = [BLUE, GREEN, PURPLE, AMBER]
    y_i = np.arange(len(metrics))
    bars = ax.barh(y_i, gains, color=cols, height=0.52, edgecolor="#222222", lw=0.8)
    for b, g in zip(bars, gains):
        ax.text(g + 1.2, b.get_y() + b.get_height() / 2, f"{g:.1f}x", va="center", ha="left",
                fontsize=9.0, fontweight="bold")
    ax.set_yticks(y_i)
    ax.set_yticklabels(metrics, fontsize=8.3)
    ax.set_xlabel("Verified System Improvement Factor [x]")
    ax.set_title("(b) Clinical Access, Pediatric Precision & Economic Gains")
    ax.set_xlim(0, max(gains) * 1.22)
    ax.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
