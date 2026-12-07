"""Strict Unittest / Pytest Suite for the Real-Life Physics Verification Bridge.

Covers:
  1. SHA-256 verification of all 9 files in ``data/`` (explicitly distinguishing
     5 exact raw-byte matches including ``.npy`` + ``eotwash/Data.txt`` vs
     4 Windows CRLF->LF normalized text files).
  2. All 15 SymPy symbolic correspondence, dimensional, and limit proofs.
  3. All 4 real public collaboration datasets + explicit negative falsification tests.
  4. All 24 experimental twins (18 Wave 1 + 6 Wave 2) + determinism + falsifications.
  5. Existence and non-emptiness of generated JSON ledgers and 5 PNG figures.
"""

from __future__ import annotations

import sys
from pathlib import Path
import unittest

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from verify_data_manifest import DEFAULT_DATA_DIR, verify_manifest, assert_manifest_ok, summarize_manifest
from symbolic_bridges import run_all_symbolic_bridges
from real_data_confrontation import (
    analyze_eotwash,
    analyze_gw170817,
    analyze_desi_dr2,
    analyze_nanograv15,
    evaluate_eotwash_model_chi2,
    evaluate_desi_chi2,
    evaluate_nanograv_powerlaw_lnL,
)
from experiment_simulator import ROOT_SEED, run_all_experiments

EXPECTED_WAVE1_IDS = [
    "EXP-CL-01", "EXP-CL-02", "EXP-CL-03",
    "EXP-EM-01", "EXP-EM-02", "EXP-EM-03",
    "EXP-TH-01", "EXP-TH-02", "EXP-TH-03",
    "EXP-GR-01", "EXP-GR-02", "EXP-GR-03",
    "EXP-QM-01", "EXP-QM-02", "EXP-QM-03",
    "EXP-QF-01", "EXP-QF-02", "EXP-QF-03",
]
EXPECTED_WAVE2_IDS = [
    "EXP-W2-01", "EXP-W2-02", "EXP-W2-03",
    "EXP-W2-04", "EXP-W2-05", "EXP-W2-06",
]
EXPECTED_ALL_IDS = EXPECTED_WAVE1_IDS + EXPECTED_WAVE2_IDS


class TestDataManifest(unittest.TestCase):
    def test_all_9_sha256_checksums_and_raw_binary_flags(self) -> None:
        res = verify_manifest(DEFAULT_DATA_DIR)
        self.assertEqual(len(res), 9)
        for fname, info in res.items():
            self.assertTrue(info["ok"], f"Checksum mismatch for {fname}: {info}")
            self.assertEqual(info["expected"], info["actual"])
            if fname.endswith(".npy") or fname == "eotwash/Data.txt":
                self.assertFalse(
                    info["line_ending_normalized"],
                    f"Binary/exact raw file {fname} should match raw bytes without normalization",
                )
        summary = summarize_manifest(res)
        self.assertEqual(summary["ok"], 9)
        self.assertEqual(summary["raw_ok"], 5)
        self.assertEqual(summary["lf_normalized"], 4)
        assert_manifest_ok(DEFAULT_DATA_DIR, expected_count=9)


class TestSymbolicBridges(unittest.TestCase):
    def test_all_15_sympy_bridges_pass(self) -> None:
        results = run_all_symbolic_bridges()
        self.assertEqual(len(results), 15)
        for key, val in results.items():
            self.assertTrue(val["passed"], f"Symbolic bridge {key} failed: {val}")
        self.assertEqual(results["EXP-CL-01"]["taylor_diff"], "0")
        self.assertEqual(results["EXP-CL-01"]["dE_dt"], "0")
        self.assertEqual(results["EXP-CL-02"]["whitney_resultant"], "4*a**3 + 27*b**2")
        self.assertEqual(results["EXP-CL-02"]["paper5_Fp_prime_xstar"], "0")
        self.assertEqual(results["EXP-CL-02"]["paper5_Fp_double_prime_xstar"], "0")
        self.assertAlmostEqual(results["EXP-CL-03"]["ell_um_at_3p40meV"], 58.037347, places=4)
        self.assertTrue(results["EXP-EM-01"]["pi_absent"])
        self.assertEqual(results["EXP-EM-02"]["limit_over_n_minus_1"], "2/3")
        self.assertEqual(results["EXP-EM-03/EXP-TH-02"]["dT_4K_over_300K"], 75)
        self.assertEqual(results["EXP-TH-03"]["jarzynski_residual"], "0")
        self.assertEqual(results["EXP-QM-02"]["4det_rho_minus_complementarity"], "0")
        self.assertTrue(results["EXP-QM-03"]["tsirelson_identity_residual_zero"])
        self.assertEqual(results["EXP-QF-02/03"]["dilaton_1loop_integral"], "3/2")
        self.assertEqual(results["EXP-QF-02/03"]["th229_sr87_ratio"], "K_Th/2")
        self.assertEqual(results["EXP-W2-01"]["wien_condition_residual"], "0")
        self.assertEqual(results["EXP-W2-04"]["g2_fock_n1"], "0")
        self.assertEqual(results["EXP-W2-05"]["periodicity_residual"], "0")
        self.assertTrue(results["EXP-W2-06"]["ggn_linear_cancelled"])
        self.assertEqual(results["EXP-W2-06"]["det_J"], "K_Th")


class TestRealDataConfrontation(unittest.TestCase):
    def test_eotwash_87_points_mc_and_falsification(self) -> None:
        ew = analyze_eotwash(DEFAULT_DATA_DIR)
        self.assertEqual(ew["n_points"], 87)
        self.assertAlmostEqual(ew["chi2_null"], 85.52815, places=3)
        # Non-circular uncalibrated residual torque & first-principles 3D MC checks
        self.assertLess(ew["benchmark_58um"]["A_exp_95_pos_fNm"], 0.02)
        mc56 = ew["first_principles_mc_check"]["56um"]["alpha95_first_principles_mc"]
        mc58 = ew["first_principles_mc_check"]["58um"]["alpha95_first_principles_mc"]
        self.assertGreater(mc56, 0.5)
        self.assertLess(mc56, 2.0)
        self.assertGreater(mc58, 0.5)
        self.assertLess(mc58, 2.0)
        self.assertLess(ew["wekk_sut_S1_58um"]["dchi2_vs_min"], 3.841)
        self.assertFalse(ew["wekk_sut_S1_58um"]["excluded_at_95cl_kapner87"])

        # Negative falsification test: large fifth force (alpha = 10 at 58 um) must be strongly excluded
        chi2_excluded = evaluate_eotwash_model_chi2(DEFAULT_DATA_DIR, alpha=10.0, ell_um=58.0)
        self.assertGreater(chi2_excluded - ew["chi2_null"], 100.0)

    def test_gw170817_posterior_and_stiff_eos_falsification(self) -> None:
        gw = analyze_gw170817(DEFAULT_DATA_DIR)
        self.assertEqual(gw["n_samples"], 3952)
        mc = gw["chirp_mass_src_Msun"]["median"]
        self.assertGreater(mc, 1.15)
        self.assertLess(mc, 1.22)
        self.assertLessEqual(gw["tilde_lambda_90"], 720.0)
        self.assertLess(gw["wekk_sut_luminal_cT_constraint_at_p05_dL"], 1e-15)
        self.assertLess(gw["wekk_sut_thin_shell_dynamic"]["delta_Lambda_over_Lambda_tidal"], 1e-6)
        self.assertTrue(gw["luminal_and_tidal_consistent"])

        # Negative falsification test: stiff MS1 EOS (Lambda_1.4 ~ 1380) exceeds tildeLambda_90 bound
        ms1_tilde_lambda = 1380.0
        self.assertGreater(ms1_tilde_lambda, gw["tilde_lambda_90"])

    def test_desi_dr2_bao_lcdm_w0wacdm_and_falsification(self) -> None:
        de = analyze_desi_dr2(DEFAULT_DATA_DIR)
        self.assertEqual(de["n_observables"], 13)
        self.assertEqual(de["dof"], 11)
        self.assertEqual(de["row12_qty"], "DH_over_rs")
        self.assertEqual(de["row13_qty"], "DM_over_rs")
        self.assertLess(de["cov_max_asymmetry"], 1e-12)
        bf = de["best_fit_lcdm"]
        self.assertLess(bf["chi2_per_dof"], 1.2)
        self.assertGreater(de["planck18_lcdm"]["delta_chi2_vs_desi_best"], 10.0)
        self.assertLessEqual(de["best_fit_w0wacdm"]["chi2_min"], bf["chi2_min"])

        # Negative falsification test: evaluate actual DESI likelihood at wrong (Omega_m=0.60, H0*rd=8500)
        chi2_wrong = evaluate_desi_chi2(DEFAULT_DATA_DIR, om=0.60, h0_rd=8500.0)
        self.assertGreater(chi2_wrong - bf["chi2_min"], 500.0)

    def test_nanograv_15yr_14bin_primary_and_falsification(self) -> None:
        ng = analyze_nanograv15(DEFAULT_DATA_DIR)
        self.assertEqual(ng["n_bins"], 30)
        self.assertEqual(ng["n_grid"], 10000)
        self.assertLess(ng["kde_max_norm_error"], 5e-3)
        self.assertGreater(ng["T_obs_yr"], 16.0)
        self.assertLess(ng["T_obs_yr"], 16.1)
        m14 = ng["primary_14bin"]
        self.assertGreater(m14["dlnL_vs_grid_floor"], 30.0)
        self.assertGreater(m14["dlnL_vs_smbhb_profile"], 0.0)

        # Negative falsification test: severely suppressed GWB amplitude log10_A = -16.5 fails strongly
        lnL_wrong = evaluate_nanograv_powerlaw_lnL(DEFAULT_DATA_DIR, log10_A=-16.5, gamma=13.0 / 3.0, n_bins=14)
        self.assertGreater(m14["lnL_14"] - lnL_wrong, 40.0)


class TestWave1AndWave2Experiments(unittest.TestCase):
    def test_all_24_experiments_pass_deterministically_with_falsifications(self) -> None:
        ledger1 = run_all_experiments(ROOT_SEED, save_json=False)
        ledger2 = run_all_experiments(ROOT_SEED, save_json=False)
        self.assertEqual(ledger1["n_experiments"], 24)
        self.assertEqual(ledger1["n_wave1"], 18)
        self.assertEqual(ledger1["n_wave2"], 6)
        self.assertEqual(ledger1["n_passed"], 24)
        self.assertTrue(ledger1["all_passed"])
        self.assertEqual(list(ledger1["experiments"].keys()), EXPECTED_ALL_IDS)

        for eid in EXPECTED_ALL_IDS:
            r1 = ledger1["experiments"][eid]
            r2 = ledger2["experiments"][eid]
            self.assertTrue(r1["passed"], f"{eid} failed: {r1}")
            self.assertGreater(r1["p_value"], 0.01, f"{eid} p-value <= 0.01: {r1}")
            self.assertEqual(r1["measured_value"], r2["measured_value"])
            self.assertEqual(r1["chi2"], r2["chi2"])

        exps = ledger1["experiments"]
        # Wave 1 falsification checks
        self.assertGreater(exps["EXP-CL-01"]["details"]["small_angle_chi2"], 1e4)
        self.assertGreater(exps["EXP-GR-01"]["details"]["galilean_chi2"], 1e4)
        qf03_d = exps["EXP-QF-03"]["details"]
        self.assertGreaterEqual(qf03_d["uldm_power"], 0.95)
        self.assertEqual(qf03_d["null_false_positives"], 0)
        self.assertEqual(qf03_d["glitch_false_positives"], 0)
        self.assertEqual(qf03_d["drift_false_positives"], 0)

        # Wave 2 quantum-classical falsification checks
        self.assertGreater(exps["EXP-W2-01"]["details"]["dchi2_rayleigh_jeans_rejection"], 1e4)
        self.assertGreater(exps["EXP-W2-02"]["details"]["dchi2_continuous_charge_null"], 1e4)
        self.assertGreater(exps["EXP-W2-03"]["details"]["chi2_uncoupled_rejection"], 1e4)
        self.assertGreater(exps["EXP-W2-03"]["details"]["chi2_tls_saturation_rejection"], 1e4)
        self.assertLess(exps["EXP-W2-04"]["measured_value"], 0.10)
        self.assertGreater(exps["EXP-W2-04"]["details"]["classical_violation_sigma"], 30.0)
        self.assertGreater(exps["EXP-W2-05"]["details"]["chi2_classical_zero_shift"], 1e4)
        self.assertGreater(exps["EXP-W2-06"]["measured_value"], 500.0)
        self.assertAlmostEqual(exps["EXP-W2-06"]["details"]["det_J"], 5900.0, places=6)

    def test_outputs_and_5_figures_exist(self) -> None:
        real_json = THIS_DIR / "results" / "real_data_summary.json"
        exp_json = THIS_DIR / "results" / "experiment_ledger.json"
        self.assertTrue(real_json.is_file() and real_json.stat().st_size > 10_000)
        self.assertTrue(exp_json.is_file() and exp_json.stat().st_size > 10_000)
        expected_figs = [
            "fig1_real_data_eotwash_and_cosmology.png",
            "fig2_classical_catastrophe_and_casimir.png",
            "fig3_quantum_correspondence_and_bell.png",
            "fig4_statmech_relativity_and_wekk_protocols.png",
            "fig5_wave2_quantum_classical_boundaries.png",
        ]
        for fname in expected_figs:
            p = THIS_DIR / "figures" / fname
            self.assertTrue(p.is_file(), f"Missing figure: {p}")
            self.assertGreater(p.stat().st_size, 50_000, f"Figure suspiciously small: {p}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
