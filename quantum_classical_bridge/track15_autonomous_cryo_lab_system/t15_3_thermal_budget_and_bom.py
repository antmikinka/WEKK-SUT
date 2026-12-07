"""T15.3: Stage-by-Stage Dilution Refrigerator Thermal/Carnot Budget & Itemized BOM (SYS-15).

Computes:
  1. Honest 5-stage DR Carnot and real-DR wall-plug penalty budget:
     300 K -> 50 K -> 4.2 K -> 800 mK -> 100 mK -> 20 mK
  2. Coax elimination & co-located AQFP thermal load comparison (64-qubit Conventional vs SYS-15)
  3. Q9 4.2 K tensioned BeCu/Au shield mechanical/leakage/anti-stiction verification
  4. Itemized Bill of Materials exported to `sys15_bom.csv` with exact cost checksums
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parents[2]
T9_DIR = REPO_ROOT / "quantum_classical_bridge" / "track9_quantum_sensor_tech"
if str(T9_DIR) not in sys.path:
    sys.path.insert(0, str(T9_DIR))

from t9_2_mems_antistiction_engine import total_attractive_pressure_and_gradient  # noqa: E402


def compute_dr_thermal_budget() -> Dict[str, Any]:
    """Compute honest stage-by-stage DR thermal, Carnot, and real-DR wall-plug budgets."""
    T_hot = 300.0

    # Stage definitions matching Q10's 10 kW DR benchmark (20 uW @ 20 mK, invCOP_real = 5e8)
    stages = [
        {
            "stage": "PT-1 (50 K Shield)",
            "T_K": 50.0,
            "P_cap_W": 45.0,
            "eta_2nd": 0.12,
            "Q_conv_W": 26.5,     # 128 Cu coax + radiation + brackets
            "Q_sys15_W": 11.2,    # 8 mux coax + optical + radiation
            "hosted_hardware": "50 K radiation shield, upper NbTi/CuNi thermal intercepts",
        },
        {
            "stage": "PT-2 (4.2 K Plate)",
            "T_K": 4.2,
            "P_cap_W": 1.50,
            "eta_2nd": 0.05,
            "Q_conv_W": 0.720,    # 128 coax + 16 HEMTs + attenuators (or Cryo-CMOS 1.1 W overload)
            "Q_sys15_W": 0.145,   # 2 mux HEMTs (20 mW) + 4.2K AQFP mux (0.01 uW) + Q9 4K shield + 8 lines
            "hosted_hardware": "4.2 K AQFP 8:1 mux (12 zJ/op), Q9 10 um BeCu/Au Faraday shield, 2x HEMT",
        },
        {
            "stage": "Still (800 mK)",
            "T_K": 0.80,
            "P_cap_W": 30.0e-3,
            "eta_2nd": 0.015,
            "Q_conv_W": 14.8e-3,
            "Q_sys15_W": 2.90e-3,
            "hosted_hardware": "Still NbTi thermalization, optical fiber feedthroughs, 10 dB attenuators",
        },
        {
            "stage": "Cold Plate (100 mK)",
            "T_K": 0.10,
            "P_cap_W": 400.0e-6,
            "eta_2nd": 7.5e-4,
            "Q_conv_W": 215.0e-6,
            "Q_sys15_W": 36.0e-6,
            "hosted_hardware": "Unit A MQT primary thermometer (80 fF, T0=195.88 mK), NbTi mux looms",
        },
        {
            "stage": "Mixing Chamber (20 mK)",
            "T_K": 0.02,
            "P_cap_W": 20.0e-6,
            "eta_2nd": 3.0e-5,
            "Q_conv_W": 17.6e-6,  # 128 coax conductive + RF attenuation dissipation (~88% saturation)
            "Q_sys15_W": 2.15e-6, # 8 mux lines + Unit B/C MQT sensors + 20 mK AQFP switch (0.0232 zJ/op)
            "hosted_hardware": "64-qubit QPU, Unit B/C MQT sensors (T0=39.18/12.39 mK), 20 mK AQFP switch",
        },
    ]

    stage_rows: List[Dict[str, Any]] = []
    tot_wall_conv_W = 0.0
    tot_wall_sys15_W = 0.0

    for st in stages:
        Tc = st["T_K"]
        inv_cop_carnot = (T_hot - Tc) / Tc
        inv_cop_real = inv_cop_carnot / st["eta_2nd"]
        wall_conv = st["Q_conv_W"] * inv_cop_real
        wall_sys15 = st["Q_sys15_W"] * inv_cop_real
        margin_conv_pct = (1.0 - st["Q_conv_W"] / st["P_cap_W"]) * 100.0
        margin_sys15_pct = (1.0 - st["Q_sys15_W"] / st["P_cap_W"]) * 100.0
        tot_wall_conv_W += wall_conv
        tot_wall_sys15_W += wall_sys15

        assert st["Q_sys15_W"] < st["P_cap_W"], f"Thermal budget exceeded at {st['stage']}"
        stage_rows.append(
            {
                **st,
                "inv_COP_carnot": inv_cop_carnot,
                "inv_COP_real": inv_cop_real,
                "wall_plug_conv_W": wall_conv,
                "wall_plug_sys15_W": wall_sys15,
                "thermal_margin_conv_pct": margin_conv_pct,
                "thermal_margin_sys15_pct": margin_sys15_pct,
                "heat_reduction_factor": st["Q_conv_W"] / st["Q_sys15_W"],
            }
        )

    # Logic energy & Cryo-CMOS vs AQFP fence (at 10,000 mux/control ops/s on 4.2 K & 1e9 ops/s burst on 20 mK)
    # Using exact Q10 per-op figures:
    e_aqfp_20mK_zJ = 0.023235
    e_aqfp_4K_zJ = 12.0
    e_cryocmos_4K_zJ = 1.0e6
    e_rt_cmos_zJ = 3.0e5

    inv_cop_4k = stage_rows[1]["inv_COP_real"]
    inv_cop_20mk = stage_rows[4]["inv_COP_real"]

    # Q9 4.2 K BeCu/Au Faraday Shield audit (t_s = 10 um, L = 10 mm, T_tens = 100 N/m, g_sub = 12.5 um)
    # Uses Q9's exact Lifshitz-Matsubara + Speake-Trenkel patch pressure engine read-only
    E_becu = 131.0e9
    nu_becu = 0.30
    t_s = 10.0e-6
    L_sh = 10.0e-3
    T_tens = 100.0
    g_sub = 12.5e-6
    D_flex = E_becu * t_s**3 / (12.0 * (1.0 - nu_becu**2))
    k_area_eff = 8.0 * T_tens / (L_sh**2) + 384.0 * D_flex / (L_sh**4)
    em_4k_p = total_attractive_pressure_and_gradient(g_sub, 4.0, mode="plasma", v_rms_v=0.050)
    w_em_4k_m = em_4k_p["P_total_Pa"] / k_area_eff
    dP_leak_4k = em_4k_p["neg_dP_total_dd_Pa_m"] * w_em_4k_m
    stiction_sf_4k = k_area_eff / (2.0 * em_4k_p["neg_dP_total_dd_Pa_m"])

    return {
        "n_qubits_target": 64,
        "coax_lines_conventional": 128,
        "mux_lines_sys15": 8,
        "stages": stage_rows,
        "mxc_20mK_heat_conv_uW": stage_rows[4]["Q_conv_W"] * 1e6,
        "mxc_20mK_heat_sys15_uW": stage_rows[4]["Q_sys15_W"] * 1e6,
        "mxc_20mK_reduction_factor": stage_rows[4]["heat_reduction_factor"],
        "mxc_20mK_margin_conv_pct": stage_rows[4]["thermal_margin_conv_pct"],
        "mxc_20mK_margin_sys15_pct": stage_rows[4]["thermal_margin_sys15_pct"],
        "total_dynamic_wall_conv_W": tot_wall_conv_W,
        "total_dynamic_wall_sys15_W": tot_wall_sys15_W,
        "logic_fence": {
            "aqfp_20mK_chip_zJ": e_aqfp_20mK_zJ,
            "aqfp_20mK_wall_zJ": e_aqfp_20mK_zJ * inv_cop_20mk,
            "aqfp_4K_chip_zJ": e_aqfp_4K_zJ,
            "aqfp_4K_wall_zJ": e_aqfp_4K_zJ * inv_cop_4k,
            "cryocmos_4K_chip_zJ": e_cryocmos_4K_zJ,
            "cryocmos_4K_wall_zJ": e_cryocmos_4K_zJ * inv_cop_4k,
            "rt_cmos_300K_zJ": e_rt_cmos_zJ,
            "aqfp_4K_vs_rt_cmos_gain": e_rt_cmos_zJ / (e_aqfp_4K_zJ * inv_cop_4k),
        },
        "q9_4K_shield": {
            "t_s_um": 10.0,
            "T_tens_N_per_m": T_tens,
            "g_sub_um": 12.5,
            "k_area_eff_N_per_m3": k_area_eff,
            "w_em_4K_pm": w_em_4k_m * 1e12,
            "dP_leak_4K_Pa": dP_leak_4k,
            "stiction_safety_factor_4K": stiction_sf_4k,
        },
    }


def generate_sys15_bom(out_dir: Path | None = None) -> Dict[str, Any]:
    """Build itemized SYS-15 Bill of Materials and export `sys15_bom.csv`."""
    items = [
        {
            "item_id": "SYS15-01",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "20 mK / 100 mK",
            "item_name": "Dual-Range Nb rf-SQUID MQT Primary Thermometer Array",
            "specification": "Nb/Al-AlOx-Al die (Ic=2.0 uA, L=250 pH; C=80 fF, 2 pF, 20 pF MIM shunts)",
            "qty": 2,
            "unit_cost_usd": 3200.0,
        },
        {
            "item_id": "SYS15-02",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "20 mK",
            "item_name": "Co-Located Reversible AQFP Fast-Bias & Fisher-Zero Modulator IC",
            "specification": "Nb 4-phase A3-cusp AQFP cells (0.0232 zJ/op @ 1 GHz, BER <= 1e-15)",
            "qty": 1,
            "unit_cost_usd": 4800.0,
        },
        {
            "item_id": "SYS15-03",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "4.2 K",
            "item_name": "4.2 K AQFP 8:1 Multiplexer & Superconducting Tank Resonator",
            "specification": "Nb AQFP 8:1 mux/demux (12 zJ/op @ 5 GHz, Q_tank=2000 resonant clock)",
            "qty": 2,
            "unit_cost_usd": 5500.0,
        },
        {
            "item_id": "SYS15-04",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "4.2 K",
            "item_name": "Q9 Tensioned BeCu/Au Faraday & Thermal Shield Assembly",
            "specification": "10 um Au-coated BeCu foil (100 N/m tension, g_sub=12.5 um, OFHC Cu frame)",
            "qty": 1,
            "unit_cost_usd": 12500.0,
        },
        {
            "item_id": "SYS15-05",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "300 K - 20 mK",
            "item_name": "Multiplexed NbTi Coax & Cryogenic Optical Loom",
            "specification": "8-ch NbTi/CuNi superconducting harness + 4 SM optical links (replaces 128 coax)",
            "qty": 1,
            "unit_cost_usd": 9800.0,
        },
        {
            "item_id": "SYS15-06",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "300 K",
            "item_name": "RFSoC Bayesian/Kalman & Fisher-Zero Host Controller",
            "specification": "Zynq UltraScale+ FPGA/SoC + 16-bit low-noise flux DAC + Q11 solver firmware",
            "qty": 1,
            "unit_cost_usd": 11450.0,
        },
        {
            "item_id": "SYS15-07",
            "subsystem": "SYS15_Autocalib_Kit",
            "stage_T": "4.2 K",
            "item_name": "4.2 K Cryogenic HEMT LNA & Dual Isolator Pair",
            "specification": "4-8 GHz ultra-low-noise amplifier (T_n < 2.2 K, 10 mW/ch) + cryo-isolator",
            "qty": 2,
            "unit_cost_usd": 4250.0,
        },
        {
            "item_id": "DR-01",
            "subsystem": "DR_Base_Platform",
            "stage_T": "300 K - 20 mK",
            "item_name": "Dry Pulse-Tube Dilution Refrigerator Core",
            "specification": "10 kW compressor, 45 W@50 K, 1.5 W@4.2 K, 30 mW@800 mK, 20 uW@20 mK",
            "qty": 1,
            "unit_cost_usd": 340000.0,
        },
        {
            "item_id": "DR-02",
            "subsystem": "DR_Base_Platform",
            "stage_T": "300 K",
            "item_name": "Vibration Isolation Frame & Closed-Cycle 3He/4He Gas Rack",
            "specification": "Minus-K / pneumatic isolator + turbopump + automated 3He/4He mixture manifold",
            "qty": 1,
            "unit_cost_usd": 45000.0,
        },
    ]

    for row in items:
        row["total_cost_usd"] = round(float(row["qty"]) * float(row["unit_cost_usd"]), 2)

    kit_total = sum(r["total_cost_usd"] for r in items if r["subsystem"] == "SYS15_Autocalib_Kit")
    dr_total = sum(r["total_cost_usd"] for r in items if r["subsystem"] == "DR_Base_Platform")
    grand_total = sum(r["total_cost_usd"] for r in items)

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / "sys15_bom.csv"
        fieldnames = [
            "item_id",
            "subsystem",
            "stage_T",
            "item_name",
            "specification",
            "qty",
            "unit_cost_usd",
            "total_cost_usd",
        ]
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in items:
                w.writerow({k: r[k] for k in fieldnames})

    return {
        "items": items,
        "kit_total_usd": round(kit_total, 2),
        "dr_base_total_usd": round(dr_total, 2),
        "grand_total_usd": round(grand_total, 2),
        "n_line_items": len(items),
    }


if __name__ == "__main__":
    tb = compute_dr_thermal_budget()
    print(f"20 mK load: Conv={tb['mxc_20mK_heat_conv_uW']:.2f} uW vs SYS-15={tb['mxc_20mK_heat_sys15_uW']:.2f} uW ({tb['mxc_20mK_reduction_factor']:.2f}x reduction)")
    bom = generate_sys15_bom()
    print(f"BOM Kit=${bom['kit_total_usd']:,.0f}, DR=${bom['dr_base_total_usd']:,.0f}, Grand=${bom['grand_total_usd']:,.0f}")
