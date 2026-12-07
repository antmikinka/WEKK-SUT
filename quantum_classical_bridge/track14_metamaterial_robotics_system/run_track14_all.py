"""
Master Runner for Track 14 (SYS-14): Physical-Intelligence Metamaterial Tile &
Cavitation-Proof Soft Prosthetic / Surgical Gripper.

Combines read-only anchors from Q2, Q7, Q8, Q10, and Q11.
Generates:
  - results_track14.json
  - sys14_bom.csv
  - figures/fig1_sys14_architecture.png
  - figures/fig2_t14_1_metamaterial_tile_4bit_webster.png
  - figures/fig3_t14_2_soft_gripper_cavitation_fea.png
  - figures/fig4_t14_3_bom_cost_and_societal_impact.png
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

from t14_1_metamaterial_tile_memory_harvester import run_t14_1
from t14_2_cavitation_proof_soft_gripper import run_t14_2
from t14_3_system_bom_and_figures import (
    build_sys14_bom,
    compute_societal_impact_metrics,
    generate_all_figures,
)

TRACK_DIR = Path(__file__).resolve().parent
FIG_DIR = TRACK_DIR / "figures"


def run_all() -> Dict[str, Any]:
    t14_1 = run_t14_1(seed=20261401)
    t14_2 = run_t14_2()
    bom = build_sys14_bom(out_dir=TRACK_DIR)
    impact = compute_societal_impact_metrics(bom, t14_1, t14_2)
    figs = generate_all_figures(FIG_DIR, t14_1, t14_2, bom, impact)

    total_sympy = t14_1["symbolic"]["count"] + t14_2["symbolic"]["count"]
    all_zero = t14_1["symbolic"]["all_zero_residuals"] and t14_2["symbolic"]["all_zero_residuals"]
    assert all_zero, "SymPy symbolic check failed!"

    payload: Dict[str, Any] = {
        "track": "track14_metamaterial_robotics_system",
        "system": "SYS-14",
        "paper": "paper_q14_physical_intelligence_metamaterials_prosthetics",
        "read_only_anchors": ["Q2", "Q7", "Q8", "Q10", "Q11"],
        "symbolic_summary": {
            "t14_1_count": t14_1["symbolic"]["count"],
            "t14_2_count": t14_2["symbolic"]["count"],
            "total_zero_residual_proofs": total_sympy,
            "all_zero_residuals": all_zero,
        },
        "t14_1": t14_1,
        "t14_2": t14_2,
        "sys14_bom": bom,
        "societal_impact": impact,
        "figures_300dpi": [str(Path(p).relative_to(TRACK_DIR)).replace("\\", "/") for p in figs],
    }

    out_json = TRACK_DIR / "results_track14.json"
    with out_json.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    return payload


if __name__ == "__main__":
    res = run_all()
    print("=== Track 14 (SYS-14) Master Suite Complete ===")
    print("Total SymPy zero-residual proofs:", res["symbolic_summary"]["total_zero_residual_proofs"],
          "| all_zero=", res["symbolic_summary"]["all_zero_residuals"])
    print("4-Bit Shock Words:", [(s["a_peak_g"], s["memory_word"]) for s in res["t14_1"]["mechanical_memory_4bit"]["shock_tests"]])
    print("Harvester 12-30 Hz gain:", round(res["t14_1"]["broadband_harvester_rf"]["off_resonance_power_gain_12_30Hz"], 3),
          "| Burst tau_1g (s):", round(res["t14_1"]["broadband_harvester_rf"]["rf_burst_budget"]["tau_burst_1g_s"], 3))
    print("Webster Folded Stopband Rej (dB):", round(res["t14_1"]["webster_acoustic_shield"]["transfer_summary"]["stopband_rejection_dB"], 2))
    print("Miura (h/w_c)_crit:", round(res["t14_2"]["miura_hinge_design"]["critical_h_over_wc_160deg"], 4),
          "| Nominal min SM_cav:", round(res["t14_2"]["miura_hinge_design"]["nominal_min_SM_cav_ecoflex30"], 3))
    print("DIY Full Kit ($):", res["sys14_bom"]["diy_total_usd"],
          "| Industrial Tile ($):", res["sys14_bom"]["industrial_tile_10k_usd"],
          "| Industrial Hand ($):", res["sys14_bom"]["industrial_gripper_10k_usd"])
    print("Figures:", res["figures_300dpi"])
