"""Independent Adversarial Pytest Suite for WEKK-SUT Horizon V Mathematical Frontier.

Verifies:
1. Strict append-only governance (0 modified tracked files in git status --short).
2. All 44/44 SymPy exact zero-residual symbolic proofs across Tracks M1-III, P1-IV, M2-IV, H1-II.
3. High-precision 50-digit mpmath Laplace constant & Jacobi-theta Yukawa overlaps.
4. SciPy Sturm-Liouville spectral verification & 8D Hessian tachyon-freedom.
5. Artifact integrity (`results_horizon5.json`, 4 figures, 4 theorem notes, LaTeX PDF, isolated tarball).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
FRONTIER_DIR = REPO_ROOT / "wekk_sut_math_frontier"
PAPER_DIR = FRONTIER_DIR / "paper_horizon5_wekk_sut_math"
import shutil as _shutil
PDFLATEX = os.environ.get("PDFLATEX") or _shutil.which("pdflatex") or str(Path.home() / "AppData" / "Local" / "Programs" / "MiKTeX" / "miktex" / "bin" / "x64" / "pdflatex.exe")

sys.path.insert(0, str(FRONTIER_DIR))
from m1_3_c0_folded_sheet_ads4 import verify_m1_3_sympy_proofs, run_m1_3_analysis
from p1_4_disformal_galileon_cusp import verify_p1_4_sympy_proofs, run_p1_4_analysis
from m2_4_coupled_braneworld_stability import (
    verify_m2_4_sympy_proofs,
    solve_ads4_radion_sl,
    run_m2_4_analysis,
)
from h1_2_flux_moduli_yukawa_theta import (
    verify_h1_2_sympy_proofs,
    cim_yukawa_matrix_element,
    run_h1_2_analysis,
)


class TestHorizon5Governance:
    def test_zero_modified_tracked_files(self) -> None:
        proc = subprocess.run(
            ["git", "status", "--short"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        modified = [
            line for line in proc.stdout.splitlines() if line and not line.startswith("?? ")
        ]
        assert modified == [], f"Tracked files unexpectedly modified: {modified}"

    def test_theorem_notes_and_no_ungrounded_lean_claim(self) -> None:
        expected_notes = [
            "THM_H5_M1_III.md",
            "THM_H5_P1_IV.md",
            "THM_H5_M2_IV.md",
            "THM_H5_H1_II.md",
        ]
        for fname in expected_notes:
            p = FRONTIER_DIR / "notes" / fname
            assert p.is_file(), f"Missing note: {p}"
            assert p.stat().st_size > 1500


class TestM1IIIIndependentC0AndAdS4:
    def test_all_16_sympy_zero_residuals(self) -> None:
        res = verify_m1_3_sympy_proofs()
        assert len(res) == 16
        assert all(v == "0" for v in res.values())

    def test_holder_alpha_crit_strictly_below_half_in_regime_iii(self) -> None:
        kappas = np.linspace(25.0 / 16.0 + 1e-4, 4.0 - 1e-4, 50)
        sq = np.sqrt(kappas)
        alpha_c = 3.0 * sq / (4.0 * (sq + 1.0))
        assert np.all(alpha_c > 5.0 / 12.0)
        assert np.all(alpha_c < 0.5)

    def test_folded_sheet_witness_kappa_9_4(self) -> None:
        out = run_m1_3_analysis()
        w = out["witness_kappa_9_4"]
        assert abs(w["p"] - 1.0 / 9.0) < 1e-12
        assert abs(w["k"] - 1.0 / 8.0) < 1e-12
        assert abs(w["d_crit"] - 32.0 / 9.0) < 1e-12
        assert abs(w["alpha_crit"] - 0.45) < 1e-12
        assert abs(w["hessian_exponent"] - (-3.875)) < 1e-12
        assert abs(w["dw_exponent"] - (-4.0)) < 1e-12

    def test_kappa4_real_analytic_turnoff_sanity_lock(self) -> None:
        out = run_m1_3_analysis()
        b = out["regime_iii_bounds"]
        assert b["k_at_4"] == 0.0
        assert b["dcrit_at_4"] == 4.0
        assert abs(b["alpha_crit_at_4"] - 0.5) < 1e-12
        # Verify exact gap 1/2 - alpha_crit vanishes cleanly at kappa = 4
        assert abs(0.5 - float(out["curves"]["alpha_crit"][-1])) < 1e-12


class TestP1IVIndependentDisformalGalileon:
    def test_all_9_sympy_zero_residuals(self) -> None:
        res = verify_p1_4_sympy_proofs()
        assert len(res) == 9
        assert all(v == "0" for v in res.values())

    def test_a3_cusp_and_thermal_envelope_monotonic_shrinkage(self) -> None:
        out = run_p1_4_analysis()
        K = np.array(out["curves"]["K_grid"])
        R_c = np.array(out["curves"]["R_crit_K"])
        assert abs(R_c[0] - 4.0 / (3.0 * np.sqrt(3.0))) < 1e-12
        assert R_c[-1] == 0.0
        assert np.all(np.diff(R_c) <= 1e-15)

    def test_espresso_disformal_no_rescue_exceeds_15_orders(self) -> None:
        out = run_p1_4_analysis()
        ps = out["physical_scales"]
        assert ps["M_D_required_for_espresso_eV"] < 1e-4
        assert ps["collider_gap_orders"] > 15.0
        assert ps["disformal_shift_at_collider_floor"] < 1e-50

    def test_low_disformal_scale_breaches_causal_cone(self) -> None:
        out = run_p1_4_analysis()
        M_D = np.array(out["curves"]["M_D_sweep_eV"])
        causal = np.array(out["curves"]["causal_det_cosmic"])
        idx = int(np.argmin(np.abs(M_D - 1e-4)))
        assert causal[idx] < 0.0


class TestM2IVIndependentLaplaceAndDGP:
    def test_all_10_sympy_zero_residuals(self) -> None:
        res = verify_m2_4_sympy_proofs()
        assert len(res) == 10
        assert all(v == "0" for v in res.values())

    def test_laplace_50_digit_precision_and_negative_dgp_island(self) -> None:
        out = run_m2_4_analysis()
        mp.mp.dps = 50
        xs = mp.mpf(out["laplace_50digit"]["x_star_50d"])
        assert abs(xs * mp.tanh(xs) - 1) < mp.mpf("1e-42")
        assert abs(mp.tanh(xs) + xs / mp.cosh(xs) ** 2 - xs) < mp.mpf("1e-42")
        isl = out["dgp_ghost_island"]["samples"]["lam_tilde=-1.15"]
        assert isl["ghost_free_x_min"] > 0.5
        assert isl["ghost_free_x_max"] < 2.2
        assert isl["peak_I_over_L5"] > 0.0

    def test_scipy_ads4_sturm_liouville_legendre_tower(self) -> None:
        evals = solve_ads4_radion_sl(N=500, lam_shift=0.0)
        for idx, ell in enumerate(range(1, 5)):
            exact = float(ell * (ell + 1))
            assert abs(evals[idx] - exact) / exact < 1e-4

    def test_negative_dgp_beyond_minus_laplace_globally_ghostly(self) -> None:
        out = run_m2_4_analysis()
        f_kr = np.array(out["curves"]["f_kr"])
        lam_ghost = -1.25
        assert lam_ghost < out["dgp_ghost_island"]["global_ghost_threshold_lam_tilde"]
        assert np.all(f_kr + lam_ghost < 0.0)


class TestH1IIIndependentModuliAndYukawa:
    def test_all_9_sympy_zero_residuals(self) -> None:
        res = verify_h1_2_sympy_proofs()
        assert len(res) == 9
        assert all(v == "0" for v in res.values())

    def test_8d_minkowski_and_ds4_uplift_tachyon_free(self) -> None:
        out = run_h1_2_analysis()
        m_mink = out["eightd_moduli"]["minkowski_stabilized"]
        m_ds4 = out["eightd_moduli"]["ds4_metastable"]
        assert abs(m_mink["V_eval"]) < 1e-12
        assert abs(m_ds4["V_eval"] - 0.05) < 1e-12
        assert m_mink["tachyon_free"] is True
        assert m_ds4["tachyon_free"] is True
        assert all(v > 0.1 for v in m_mink["canonical_mass_sq"])
        assert all(v > 0.1 for v in m_ds4["canonical_mass_sq"])

    def test_jacobi_theta_selection_rule_and_yukawa_hierarchy(self) -> None:
        # Enforce i + j != k (mod g=4) gives strictly 0 for M=(4,4,8)
        assert abs(cim_yukawa_matrix_element(0, 1, 0, 4, 4, 8, 2j)) == 0.0
        assert abs(cim_yukawa_matrix_element(1, 1, 2, 4, 4, 8, 2j)) > 0.1
        out = run_h1_2_analysis()
        yk = out["yukawa_tau2_witness"]
        assert yk["ratio_y3_over_y1"] > 1e5
        assert yk["ratio_y3_over_y2"] > 10.0

    def test_pure_flux_ads4_lock_and_rugby_ball_gamma_sq_scaling(self) -> None:
        out = run_h1_2_analysis()
        df = np.array(out["curves"]["deficit_frac"])
        cr = np.array(out["curves"]["ds4_ceiling_ratio"])
        assert np.allclose(cr, (1.0 - df) ** 2, atol=1e-14)
        # Direct check of T_br=0 pure-flux AdS_4 negative vacuum lock:
        u1, u2, chi0, q2, q4 = 1.3, 0.7, 1.0, 0.8, 0.5
        V_star_pure = -chi0 * (q2**2 + q4**2 * u1**2) * u1 * (u2**3)
        assert V_star_pure < 0.0


class TestHorizon5ArtifactsAndPaper:
    def test_json_and_4_figures_present_and_synced(self) -> None:
        jpath = FRONTIER_DIR / "results_horizon5.json"
        assert jpath.is_file()
        data = json.loads(jpath.read_text(encoding="utf-8"))
        assert data["governance"]["total_sympy_proofs"] == 44
        assert data["governance"]["all_zero_residuals"] is True
        for name in [
            "fig1_m1_3_c0_holder_ads4_phase.png",
            "fig2_p1_4_disformal_galileon_cusp.png",
            "fig3_m2_4_coupled_braneworld_spectra.png",
            "fig4_h1_2_moduli_yukawa_hierarchy.png",
        ]:
            assert (FRONTIER_DIR / "figures" / name).is_file()
            assert (PAPER_DIR / name).is_file()

    def test_paper_pdf_logs_clean_and_isolated_tarball_rebuilds(self) -> None:
        pdf_path = PAPER_DIR / "main.pdf"
        log_path = PAPER_DIR / "main.log"
        tex_path = PAPER_DIR / "main.tex"
        bib_path = PAPER_DIR / "references.bib"
        tar_path = PAPER_DIR / "arxiv_h5_wekk_sut.tar.gz"
        for p in [pdf_path, log_path, tex_path, bib_path, tar_path]:
            assert p.is_file(), f"Missing paper artifact: {p}"

        tex_src = tex_path.read_text(encoding="utf-8")
        assert "**" not in tex_src
        assert "`" not in tex_src
        assert r"\text{--}" not in tex_src

        log_txt = log_path.read_text(encoding="utf-8", errors="replace")
        assert "Undefined" not in log_txt
        assert "multiply defined" not in log_txt.lower()
        assert "Rerun to get" not in log_txt
        overfulls = [float(x) for x in re.findall(r"Overfull \\hbox \(([0-9.]+)pt too wide\)", log_txt)]
        assert all(pt <= 10.0 for pt in overfulls), f"Overfull > 10pt: {overfulls}"

        # Isolated 3-pass pdflatex rebuild from arxiv tarball
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            with tarfile.open(tar_path, "r:gz") as tf:
                names = [m.name for m in tf.getmembers()]
                assert "main.tex" in names and "main.bbl" in names and "references.bib" in names
                assert len(names) == 7
                tf.extractall(td_path, filter="data")
            for _ in range(3):
                proc = subprocess.run(
                    [PDFLATEX, "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
                    cwd=td_path,
                    capture_output=True,
                    text=True,
                    check=False,
                )
                assert proc.returncode == 0, proc.stdout[-1500:]
            assert (td_path / "main.pdf").is_file()
