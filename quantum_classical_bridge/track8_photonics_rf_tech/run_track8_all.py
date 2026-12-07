"""
Track 8 Master Verification & Engineering Blueprint Runner (T8.1, T8.2, T8.3):
Foundry Si3N4/SiO2 Kovacic-SUSY Photonic Coupler/MUX, 10 GHz YIG Chern Isolator,
and <$30 3D-Printable Acoustic Webster-Horn High-Pass Filter.

Chained read-only from Track 1 (Q1) and Track 4 (Q4).
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

from t81_si3n4_kovacic_susy_cad import run_t81
from t82_yig_chern_isolator import run_t82
from t83_webster_horn_experiment import run_t83


def verify_data_manifest() -> Dict[str, Any]:
    """Read-only SHA-256 verification of data/MANIFEST.sha256 (9/9 public datasets, LF-normalized)."""
    manifest = REPO_ROOT / "data" / "MANIFEST.sha256"
    assert manifest.is_file(), f"Missing manifest: {manifest}"
    text_exts = {".txt", ".dat", ".csv", ".md"}
    checks = []
    for raw in manifest.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        expected_hex, rel_path = line.split(None, 1)
        rel_path = rel_path.strip()
        fpath = REPO_ROOT / "data" / rel_path
        raw_bytes = fpath.read_bytes()
        actual_raw = hashlib.sha256(raw_bytes).hexdigest()
        actual_lf = (
            hashlib.sha256(raw_bytes.replace(b"\r\n", b"\n")).hexdigest()
            if fpath.suffix.lower() in text_exts
            else None
        )
        ok = (actual_raw == expected_hex) or (actual_lf is not None and actual_lf == expected_hex)
        assert ok, f"SHA-256 mismatch for {rel_path}: {actual_raw} != {expected_hex}"
        checks.append({"file": rel_path, "sha256": expected_hex, "ok": ok})
    return {"verified_count": len(checks), "all_ok": all(c["ok"] for c in checks), "files": checks}


def verify_q1_q4_anchors() -> Dict[str, Any]:
    """Read-only verification of chained Q1 & Q4 anchor parameters."""
    r1_path = REPO_ROOT / "quantum_classical_bridge" / "track1_spectral" / "results_track1.json"
    r4_path = REPO_ROOT / "quantum_classical_bridge" / "track4_higher_dim" / "results_track4.json"
    r1 = json.loads(r1_path.read_text(encoding="utf-8"))
    r4 = json.loads(r4_path.read_text(encoding="utf-8"))
    return {
        "q1_n0_SiO2": r1["B1_3_graded_index_waveguide"]["photonic_grin_delta_well"]["n0_SiO2"],
        "q1_n_core_Si3N4": r1["B1_3_graded_index_waveguide"]["photonic_grin_delta_well"]["n_core_Si3N4"],
        "q1_pt_nu2_bound_n_modes": r1["B1_3_graded_index_waveguide"]["photonic_grin_delta_well"]["pt_nu2_bound_n_modes"],
        "q1_ds4_cutoff_hz": r1["B1_3_graded_index_waveguide"]["acoustic_webster_horn"]["ds4_sinh_horn_garriga_sasaki_cutoff_hz"],
        "q4_f0_GHz": r4["b43_witten_m32_pdg_rg_chern_analog"]["classical_photonic_chern_analog"]["resonator_params"]["f0_GHz"],
        "q4_M_edge_modes": r4["b43_witten_m32_pdg_rg_chern_analog"]["classical_photonic_chern_analog"]["chern_ribbon_summary"]["M_edge_modes"],
    }


def main() -> None:
    manifest_res = verify_data_manifest()
    anchors = verify_q1_q4_anchors()
    res_t81 = run_t81()
    res_t82 = run_t82()
    res_t83 = run_t83()

    figs = res_t81["figures"] + res_t82["figures"] + res_t83["figures"]
    for fp in figs:
        assert Path(fp).is_file(), f"Missing figure: {fp}"

    blueprints = [
        TRACK_DIR / "cad_si3n4_pt_coupler.csv",
        TRACK_DIR / "cad_si3n4_pt_coupler.json",
        TRACK_DIR / "cad_yig_chern_isolator.json",
        TRACK_DIR / "cad_webster_horn_profile.csv",
        TRACK_DIR / "cad_webster_horn_profile.json",
    ]
    for bp in blueprints:
        assert bp.is_file(), f"Missing CAD blueprint: {bp}"

    # Strip dense curve arrays from top-level results_track8.json (full curves live in cad_*.json)
    summary = {
        "track": "track8_photonics_rf_tech",
        "paper": "paper_q8_kovacic_susy_photonic_chern_rf",
        "data_manifest_sha256": manifest_res,
        "q1_q4_read_only_anchors": anchors,
        "t81_si3n4_kovacic_susy_cad": {
            "symbolic": res_t81["symbolic"],
            "platform": res_t81["platform"],
            "coupler_design": res_t81["coupler_design"],
            "cband_performance_summary": res_t81["cband_performance_summary"],
            "monte_carlo_yield": res_t81["monte_carlo_yield"],
            "susy_mode_multiplexer": res_t81["susy_mode_multiplexer"],
            "bom_and_trl": res_t81["bom_and_trl"],
            "honest_scope_fences": res_t81["honest_scope_fences"],
        },
        "t82_yig_chern_isolator": {
            "symbolic": res_t82["symbolic"],
            "hardware_dimensions": res_t82["hardware_dimensions"],
            "yig_material_and_polder_tensor": res_t82["yig_material_and_polder_tensor"],
            "chern_bands_summary": res_t82["chern_bands_summary"],
            "trivial_baseline_10GHz": res_t82["trivial_baseline_10GHz"],
            "disorder_monte_carlo_10GHz": res_t82["disorder_monte_carlo_10GHz"],
            "bom_and_trl": res_t82["bom_and_trl"],
            "honest_scope_fences": res_t82["honest_scope_fences"],
        },
        "t83_webster_horn_experiment": {
            "symbolic": res_t83["symbolic"],
            "q1_acoustic_parameters": res_t83["q1_acoustic_parameters"],
            "cad_geometry": res_t83["cad_geometry"],
            "simulated_transfer_summary": res_t83["simulated_transfer_summary"],
            "bom_and_trl": res_t83["bom_and_trl"],
            "diy_experiment_protocol": res_t83["diy_experiment_protocol"],
            "honest_scope_fences": res_t83["honest_scope_fences"],
        },
        "all_symbolic_zero_residuals": (
            res_t81["symbolic"]["all_zero_residuals"]
            and res_t82["symbolic"]["all_zero_residuals"]
            and res_t83["symbolic"]["all_zero_residuals"]
        ),
        "blueprints": [str(bp) for bp in blueprints],
        "figures_300dpi": figs,
    }

    out_json = TRACK_DIR / "results_track8.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("=== Track 8 Complete ===")
    print(f"Manifest verified: {manifest_res['verified_count']}/9 OK")
    print(f"All SymPy 0-residuals: {summary['all_symbolic_zero_residuals']}")
    print(f"Blueprints: {len(blueprints)} files; Figures: {len(figs)} PNGs")
    print(f"Output JSON: {out_json}")


if __name__ == "__main__":
    main()
