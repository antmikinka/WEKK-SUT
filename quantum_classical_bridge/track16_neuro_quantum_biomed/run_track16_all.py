"""Master Runner for Track 16 (SYS-16 / Paper Q16):
Wearable Quantum MEG Helmet & Cavitation-Safe Neural Bio-Interface.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict

from s16_1_meg_qfi_and_localization import run_s16_1
from s16_2_cavitation_safe_biointerface import run_s16_2
from s16_3_bom_and_figures import (
    build_sys16_bom,
    generate_fig1_architecture,
    generate_fig2_meg_and_localization,
    generate_fig3_cavitation_biointerface,
    generate_fig4_bom_and_societal_impact,
)

TRACK16_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK16_DIR.parents[1]
FIG_DIR = TRACK16_DIR / "figures"


def verify_data_manifest_readonly() -> Dict[str, Any]:
    """Read-only SHA-256 verification of the 9 public datasets in data/MANIFEST.sha256."""
    data_dir = REPO_ROOT / "data"
    manifest_path = data_dir / "MANIFEST.sha256"
    entries = {}
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        digest, rel = s.split(maxsplit=1)
        entries[rel.strip()] = digest.lower()

    verified = 0
    for rel, expected in entries.items():
        fpath = data_dir / rel
        raw = fpath.read_bytes()
        if hashlib.sha256(raw).hexdigest() == expected:
            verified += 1
        elif hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() == expected:
            verified += 1
        else:
            raise AssertionError(f"SHA-256 mismatch on {rel}")
    return {"total": len(entries), "verified": verified, "all_ok": verified == len(entries)}


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    manifest_status = verify_data_manifest_readonly()
    s16_1 = run_s16_1()
    s16_2 = run_s16_2()
    bom = build_sys16_bom(out_dir=TRACK16_DIR)

    # Verify all SymPy proofs passed with 0 residual
    assert s16_1["sympy_proofs"]["all_zero_residual"], "S16.1 SymPy check failed!"
    assert s16_2["sympy_proofs"]["all_zero_residual"], "S16.2 SymPy check failed!"

    generate_fig1_architecture(s16_1, s16_2, bom, FIG_DIR / "fig1_sys16_architecture_schematic.png")
    generate_fig2_meg_and_localization(s16_1, FIG_DIR / "fig2_s16_1_meg_noise_and_localization.png")
    generate_fig3_cavitation_biointerface(s16_2, FIG_DIR / "fig3_s16_2_cavitation_biointerface_muscl.png")
    generate_fig4_bom_and_societal_impact(s16_1, bom, FIG_DIR / "fig4_s16_3_bom_clinical_societal_impact.png")

    results = {
        "track": "Track 16 (SYS-16 / Paper Q16)",
        "manifest_verification": manifest_status,
        "total_sympy_proofs": (
            s16_1["sympy_proofs"]["n_proofs"] + s16_2["sympy_proofs"]["n_proofs"]
        ),
        "all_sympy_zero_residual": True,
        "s16_1_meg_and_localization": s16_1,
        "s16_2_cavitation_biointerface": s16_2,
        "s16_3_bom_and_tco": bom,
    }
    out_json = TRACK16_DIR / "results_track16.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")

    print("=== TRACK 16 (SYS-16) RUN COMPLETE ===")
    print(f"Manifest: {manifest_status['verified']}/{manifest_status['total']} OK")
    print(f"SymPy Proofs: {results['total_sympy_proofs']}/{results['total_sympy_proofs']} zero residual")
    print(f"OPM SSS ASD: {s16_1['noise_budgets']['opm_room_temp']['asd_total_sss_fT_rthz']:.3f} fT/rt(Hz)")
    print(f"Cryo-SQUID ASD: {s16_1['noise_budgets']['cryo_squid_optical']['asd_total_fT_rthz']:.3f} fT/rt(Hz)")
    print(
        f"Epilepsy Loc Err: OPM-SSS={s16_1['localization']['foci']['Temporal_Epilepsy_Focus']['modalities']['SYS16_OPM_SSS_32ch']['mean_loc_err_mm']:.2f} mm, "
        f"CryoSQUID={s16_1['localization']['foci']['Temporal_Epilepsy_Focus']['modalities']['SYS16_CryoSQUID_Optical_32ch']['mean_loc_err_mm']:.2f} mm, "
        f"Fixed306-PedMotion={s16_1['localization']['foci']['Temporal_Epilepsy_Focus']['modalities']['Fixed_306ch_Pediatric_5mmMotion']['mean_loc_err_mm']:.2f} mm"
    )
    print(f"Intracranial MI: {s16_2['cavitation_map']['acoustic_mi_safety']['mi_intracranial']:.4f}")
    print(f"MUSCL-KT Safe TVD: {s16_2['muscl_kt_fus']['safe_tvd_ratio']:.6f}")
    print(f"BOM OPM 1k: ${bom['opm_vol1k_usd']:,.2f} | CryoSQUID 1k: ${bom['cryosquid_vol1k_usd']:,.2f}")


if __name__ == "__main__":
    main()
