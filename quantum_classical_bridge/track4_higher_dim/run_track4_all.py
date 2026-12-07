"""
Track 4 Master Verification Runner (B4.1, B4.2, B4.3):
6D S^2 Monopole / T^2/Z_2 Quantum Hall Isomorphism, dS_4 Instanton-to-HM Crossover,
11D Witten M^{m,n} PDG RG Confrontation & Classical Photonic Chern Resonator Analog.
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

from b41_quantum_hall_orbifold_yukawa import run_b41
from b42_ds4_instanton_bounce_crossover import run_b42
from b43_witten_m32_pdg_rg_chern_analog import run_b43


def verify_data_manifest() -> Dict[str, Any]:
    """Read-only SHA-256 verification of data/MANIFEST.sha256 (9/9 public datasets, LF-normalized for Windows CRLF)."""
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
        actual_lf = hashlib.sha256(raw_bytes.replace(b"\r\n", b"\n")).hexdigest() if fpath.suffix.lower() in text_exts else None
        ok = (actual_raw == expected_hex) or (actual_lf is not None and actual_lf == expected_hex)
        assert ok, f"SHA-256 mismatch for {rel_path}: {actual_raw} != {expected_hex}"
        checks.append({"file": rel_path, "sha256": expected_hex, "ok": ok})
    return {"verified_count": len(checks), "all_ok": all(c["ok"] for c in checks), "files": checks}


def main() -> None:
    manifest_res = verify_data_manifest()
    res_b41 = run_b41()
    res_b42 = run_b42()
    res_b43 = run_b43()

    figs = [
        res_b41["figure_path"],
        res_b42["figure_path"],
        res_b43["figure3_path"],
        res_b43["figure4_path"],
    ]
    for fp in figs:
        assert Path(fp).is_file(), f"Missing figure: {fp}"

    summary = {
        "track": "track4_higher_dim",
        "paper": "paper_q4_6d_11d_quantum_hall_flux_witten",
        "data_manifest_sha256": manifest_res,
        "b41_quantum_hall_orbifold_yukawa": res_b41,
        "b42_ds4_instanton_bounce_crossover": res_b42,
        "b43_witten_m32_pdg_rg_chern_analog": res_b43,
        "all_symbolic_zero_residuals": (
            res_b41["symbolic"]["all_zero_residuals"]
            and res_b42["symbolic"]["all_zero_residuals"]
            and res_b43["symbolic"]["all_zero_residuals"]
        ),
        "figures_300dpi": figs,
    }
    out_json = TRACK_DIR / "results_track4.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("=== Track 4 Complete ===")
    print(f"Manifest SHA-256: {manifest_res['verified_count']}/{manifest_res['verified_count']} OK")
    print(f"All SymPy 0-residual proofs: {summary['all_symbolic_zero_residuals']}")
    print(f"Saved results: {out_json}")
    for fp in figs:
        print(f"  Figure: {fp}")


if __name__ == "__main__":
    main()
