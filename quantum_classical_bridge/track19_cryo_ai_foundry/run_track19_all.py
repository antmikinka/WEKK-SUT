"""Master Runner for Track 19 (SYS-19 / Paper Q19):
Wall-Plug-Audited Cryo-Photonic Hybrid AI Rack & Autonomous Materials-Discovery Foundry.

Read-only anchors:
  - data/MANIFEST.sha256 (9/9 verified read-only)
  - Track 8 (results_track8.json), Track 10 (results_track10.json),
    Track 12 (results_track12.json), Track 15 (results_track15.json),
    and Track 11 (wekk_bridge_kernels.py)
Outputs (all new untracked files in track19_cryo_ai_foundry/):
  - results_track19.json
  - sys19_bom.csv
  - figures/fig1_sys19_architecture_schematic.png
  - figures/fig2_s19_1_wallplug_energy_and_crossover.png
  - figures/fig3_s19_2_materials_discovery_mc.png
  - figures/fig4_sys19_bom_trl_societal.png
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict

TRACK_DIR = Path(__file__).resolve().parent
BRIDGE_ROOT = TRACK_DIR.parent
REPO_ROOT = BRIDGE_ROOT.parent
DATA_DIR = REPO_ROOT / "data"

if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

from s19_1_cryo_photonic_ai_rack import (  # noqa: E402
    ANCHOR_Q8_PT_R_DB,
    ANCHOR_Q8_YIG_ISO_DB,
    ANCHOR_Q10_AQFP_4K_WALL_AJ,
    ANCHOR_Q12_BTO_MOD_FJ,
    run_s19_1,
)
from s19_2_materials_discovery_foundry import run_s19_2  # noqa: E402
from s19_3_bom_and_figures import run_s19_3  # noqa: E402


def verify_data_manifest() -> Dict[str, Any]:
    """Read-only SHA-256 verification of all 9 files in data/MANIFEST.sha256."""
    manifest_path = DATA_DIR / "MANIFEST.sha256"
    assert manifest_path.is_file(), f"Missing {manifest_path}"
    text_exts = {".txt", ".dat", ".csv", ".md"}
    files = []
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        expected, rel = s.split(maxsplit=1)
        rel = rel.strip()
        fpath = DATA_DIR / rel
        raw = fpath.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        ok = digest == expected.lower()
        if not ok and fpath.suffix.lower() in text_exts:
            digest = hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
            ok = digest == expected.lower()
        files.append({"file": rel, "sha256": expected.lower(), "ok": ok})
        assert ok, f"SHA-256 mismatch on {rel}"
    return {"verified_count": len(files), "all_ok": True, "files": files}


def verify_read_only_anchors() -> Dict[str, Any]:
    """Cross-check read-only anchors against Tracks 8, 10, 12, and 15 JSONs."""
    t8 = json.loads((BRIDGE_ROOT / "track8_photonics_rf_tech" / "results_track8.json").read_text(encoding="utf-8"))
    t10 = json.loads((BRIDGE_ROOT / "track10_cryo_cusp_tech" / "results_track10.json").read_text(encoding="utf-8"))
    t12 = json.loads((BRIDGE_ROOT / "track12_cryo_optics_system" / "results_track12.json").read_text(encoding="utf-8"))
    t15 = json.loads((BRIDGE_ROOT / "track15_autonomous_cryo_lab_system" / "results_track15.json").read_text(encoding="utf-8"))

    r8_pt = t8["t81_si3n4_kovacic_susy_cad"]["cband_performance_summary"]["pt_nu1_1550_R_dB"]
    r8_yig = t8["t82_yig_chern_isolator"]["chern_bands_summary"]["c1_1"]["clean_10GHz"]["isolation_dB"]
    r10_aqfp_4k = next(
        p for p in t10["t10_1"]["platform_benchmarks"] if p["platform"] == "AQFP_4p2K_Standard_5GHz"
    )
    e_wall_aj = r10_aqfp_4k["E_wall_realistic_zJ"] * 1e-3
    r12_bto_mod = next(
        m for m in t12["s12_1_cryo_optical_interconnect"]["pockels_modulator_accounting"]["modulators"]
        if m["name"] == "BTO_on_Si3N4_Resonant_4K"
    )
    r12_bto_e_mod_fJ = r12_bto_mod["E_mod_fJ_per_bit"]
    r15_t0_80ff = t15["dual_range_mqt_thermometry"]["sensors"]["C_80fF"]["T0_pi_mK"]

    assert abs(r8_pt - ANCHOR_Q8_PT_R_DB) < 1e-9
    assert abs(r8_yig - ANCHOR_Q8_YIG_ISO_DB) < 1e-9
    assert abs(e_wall_aj - ANCHOR_Q10_AQFP_4K_WALL_AJ) < 1e-9
    assert abs(r12_bto_e_mod_fJ - ANCHOR_Q12_BTO_MOD_FJ) < 1e-4

    return {
        "q8_pt_1550_R_dB": r8_pt,
        "q8_yig_c1_1_ISO_dB": r8_yig,
        "q10_aqfp_4p2K_wall_aJ": e_wall_aj,
        "q12_bto_mod_fJ_per_bit": r12_bto_e_mod_fJ,
        "q15_mqt_80fF_T0_mK": r15_t0_80ff,
        "anchors_verified": True,
    }


def main() -> None:
    manifest = verify_data_manifest()
    anchors = verify_read_only_anchors()
    s19_1_res = run_s19_1()
    s19_2_res = run_s19_2()
    s19_3_res = run_s19_3(s19_1_res, s19_2_res)

    sym_1 = s19_1_res["symbolic"]["residuals"]
    sym_2 = s19_2_res["symbolic"]["residuals"]
    total_sympy = len(sym_1) + len(sym_2)
    assert s19_1_res["symbolic"]["all_zero_residuals"]
    assert s19_2_res["symbolic"]["all_zero_residuals"]

    payload: Dict[str, Any] = {
        "track": "track19_cryo_ai_foundry",
        "paper": "paper_q19_cryo_photonic_ai_materials_foundry",
        "system_id": "SYS-19",
        "data_manifest_sha256": manifest,
        "read_only_anchors": anchors,
        "symbolic_summary": {
            "total_zero_residual_proofs": total_sympy,
            "s19_1_count": len(sym_1),
            "s19_2_count": len(sym_2),
            "all_zero_residuals": True,
        },
        "s19_1_cryo_photonic_ai_rack": s19_1_res,
        "s19_2_materials_discovery_foundry": s19_2_res,
        "s19_3_bom_and_figures": s19_3_res,
    }

    out_json = TRACK_DIR / "results_track19.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"MANIFEST_OK: {manifest['verified_count']}/9")
    print(f"SYMPY_ZERO_RESIDUALS: {total_sympy}/{total_sympy}")
    print(f"WROTE_JSON: {out_json}")
    print(f"WROTE_BOM: {s19_3_res['bom_summary']['csv_path']}")
    for fig in s19_3_res["figures_300dpi"]:
        print(f"WROTE_FIG: {fig}")


if __name__ == "__main__":
    main()
