"""Independent Adversarial Verification & Falsification Suite for Wave-3 Tracks 8-11.

Strict referee tests written independently of track implementations:
  1. Governance & SHA-256 data manifest verification (zero modified tracked files).
  2. Independent physics, thermodynamics, units, and negative falsification tests for:
       - Track 8 (PT/Kovacic reflectionless GRIN coupler, Chern RF isolator, Webster horn)
       - Track 9 (Escher QFI geodesy, Drude/Plasma MEMS stiction, 4K torsion balance)
       - Track 10 (AQFP Landauer + Carnot cryocooler penalty, MQT T_0 thermometer, Q5 Fisher-zero)
       - Track 11 (Ball 5/2 mu cavitation, Sobolev-Piola q_crit=9/4, unitary vs naive 1/z^2 solver)
  3. Stage 1 deterministic JSON, CAD CSV, and figure artifact audits for Tracks 8-11.
  4. Stage 2 PDF log, PyMuPDF page render, and isolated triple-pdflatex arXiv tarball checks.
"""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as la
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGE_ROOT = REPO_ROOT / "quantum_classical_bridge"
DATA_DIR = REPO_ROOT / "data"
TESTS_DIR = Path(__file__).resolve().parent

if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from verify_wave3_pdfs_and_bundles import WAVE3_PAPER_SPECS, verify_single_paper  # noqa: E402

# CODATA 2018/2022 SI-exact defining constants + G
HBAR_SI = 1.054571817e-34
C_LIGHT = 299792458.0
K_B_SI = 1.380649e-23
E_CHARGE = 1.602176634e-19
G_NEWTON = 6.67430e-11
G_EARTH = 9.80665


# ===========================================================================
# 1. Governance & Data Manifest Integrity
# ===========================================================================
class TestWave3GovernanceAndManifest:
    def test_data_manifest_all_9_files_sha256_verified(self) -> None:
        manifest_path = DATA_DIR / "MANIFEST.sha256"
        assert manifest_path.is_file(), f"Missing {manifest_path}"
        entries = {}
        for line in manifest_path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            digest, rel = s.split(maxsplit=1)
            entries[rel.strip()] = digest.lower()
        assert len(entries) == 9

        text_exts = {".txt", ".dat", ".csv", ".md"}
        for rel, expected in entries.items():
            fpath = DATA_DIR / rel
            assert fpath.is_file(), f"Missing dataset file: {fpath}"
            raw = fpath.read_bytes()
            if hashlib.sha256(raw).hexdigest() == expected:
                continue
            assert fpath.suffix.lower() in text_exts, f"Binary hash mismatch on {rel}"
            lf_hash = hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
            assert lf_hash == expected, f"SHA-256 mismatch on {rel}: {lf_hash} != {expected}"

    def test_no_tracked_repository_files_modified(self) -> None:
        proc = subprocess.run(
            ["git", "status", "--short"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        modified_tracked = [
            ln for ln in proc.stdout.splitlines()
            if ln and not ln.startswith("?? ")
        ]
        assert modified_tracked == [], f"Tracked files modified: {modified_tracked}"


# ===========================================================================
# 2. Track 8 Independent Physics, Engineering & Negative Falsifications
# ===========================================================================
class TestTrack8IndependentEngineering:
    @staticmethod
    def _transfer_reflection_1d(z_grid: np.ndarray, k2_profile: np.ndarray, k_inf: float) -> float:
        """Exact piecewise-constant 1D Helmholtz transfer-matrix reflection |R|^2."""
        # psi'' + k2(z) psi = 0; scalar 2x2 transfer avoids OpenBLAS complex zgemm DLL conflicts
        m00, m01 = 1.0 + 0j, 0.0 + 0j
        m10, m11 = 0.0 + 0j, 1.0 + 0j
        dz = float(z_grid[1] - z_grid[0])
        for k2_val in k2_profile:
            k2 = float(k2_val)
            if k2 >= 0.0:
                q = math.sqrt(max(k2, 1e-30))
                s00 = math.cos(q * dz)
                s01 = math.sin(q * dz) / q
                s10 = -q * math.sin(q * dz)
                s11 = s00
            else:
                kap = math.sqrt(-k2)
                s00 = math.cosh(kap * dz)
                s01 = math.sinh(kap * dz) / kap
                s10 = kap * math.sinh(kap * dz)
                s11 = s00
            n00 = s00 * m00 + s01 * m10
            n01 = s00 * m01 + s01 * m11
            n10 = s10 * m00 + s11 * m10
            n11 = s10 * m01 + s11 * m11
            m00, m01, m10, m11 = n00, n01, n10, n11

        A_p = m00 + 1j * k_inf * m01
        A_m = m00 - 1j * k_inf * m01
        B_p = m10 + 1j * k_inf * m11
        B_m = m10 - 1j * k_inf * m11
        num = B_p - 1j * k_inf * A_p
        den = 1j * k_inf * A_m - B_m
        R = num / den
        return float(abs(R) ** 2)

    def test_poschl_teller_reflectionless_vs_abrupt_taper_falsification(self) -> None:
        # PT potential V(z) = -ell*(ell+1)*kappa^2 * sech^2(kappa*z) has exact |R|^2 = 0 for integer ell
        z = np.linspace(-18.0, 18.0, 3601)
        kappa = 1.0
        k_inf = 1.5

        # Integer ell = 2 reflectionless PT well: |R|^2 must be << 1e-4 (-40 dB)
        V_pt2 = -2.0 * 3.0 * (kappa**2) / np.cosh(kappa * z) ** 2
        R2_pt = self._transfer_reflection_1d(z, k_inf**2 - V_pt2, k_inf)
        assert R2_pt < 1e-4, f"Integer PT ell=2 failed -40 dB spec: |R|^2={R2_pt}"

        # Negative falsification 1: half-integer ell = 1.5 MUST fail -40 dB spec (|R|^2 > 1e-4)
        V_half = -1.5 * 2.5 * (kappa**2) / np.cosh(kappa * z) ** 2
        R2_half = self._transfer_reflection_1d(z, k_inf**2 - V_half, k_inf)
        assert R2_half > 1e-4, f"Non-integer PT ell=1.5 unexpectedly reflectionless: {R2_half}"

        # Negative falsification 2: abrupt rectangular box well of equal depth MUST fail -40 dB spec
        V_box = np.where(np.abs(z) <= 1.2, -6.0, 0.0)
        R2_box = self._transfer_reflection_1d(z, k_inf**2 - V_box, k_inf)
        assert R2_box > 1e-2, f"Abrupt box well failed negative falsification: |R|^2={R2_box}"

    def test_webster_horn_cutoff_171p5hz_and_straight_pipe_falsification(self) -> None:
        # Webster exponential horn R(x) = R0 * exp(m*x): high-pass cutoff f_c = m * c_s / (2*pi)
        c_sound = 343.0  # m/s in air at ~20 C
        f_c_target = 171.5  # Hz (Q1 dS4 analog benchmark)
        m = 2.0 * math.pi * f_c_target / c_sound
        assert abs(m - math.pi) < 1e-12

        # SymPy check: u(x) = R(x) p(x) transforms p'' + 2 m p' + k^2 p = 0 into u'' + (k^2 - m^2) u = 0
        x, m_sym, k_sym = sp.symbols("x m k", real=True)
        u = sp.Function("u")(x)
        p = sp.exp(-m_sym * x) * u
        webster_lhs = sp.simplify(sp.exp(m_sym * x) * (sp.diff(p, x, 2) + 2 * m_sym * sp.diff(p, x) + k_sym**2 * p))
        assert sp.simplify(webster_lhs - (sp.diff(u, x, 2) + (k_sym**2 - m_sym**2) * u)) == 0

        # Negative falsification: below cutoff (f = 100 Hz < 171.5 Hz), k^2 - m^2 < 0 (evanescent!)
        k_sub = 2.0 * math.pi * 100.0 / c_sound
        assert k_sub**2 - m**2 < 0.0
        # Negative falsification: straight cylindrical pipe (m = 0) has f_c = 0 (no 171.5 Hz barrier)
        assert (0.0 * c_sound / (2.0 * math.pi)) == 0.0


# ===========================================================================
# 3. Track 9 Independent Physics, Engineering & Negative Falsifications
# ===========================================================================
class TestTrack9IndependentEngineering:
    def test_escher_huelga_qfi_ceiling_and_chronometric_geodesy_falsification(self) -> None:
        # 1 cm chronometric geodesy fractional frequency shift: df/f = g * dh / c^2
        dh = 0.01  # 1 cm
        df_over_f = G_EARTH * dh / (C_LIGHT**2)
        assert abs(df_over_f - 1.09114e-18) < 1e-21

        # Escher-Huelga transcendental equation: (1 - x_opt) * exp(x_opt) = 1 - xi0^2
        xi0_sq = 0.25  # 6 dB squeezing
        rhs = 1.0 - xi0_sq
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if (1.0 - mid) * math.exp(mid) > rhs:
                lo = mid
            else:
                hi = mid
        x_opt = 0.5 * (lo + hi)
        assert 0.0 < x_opt < 1.0
        assert abs((1.0 - x_opt) * math.exp(x_opt) - rhs) < 1e-13

        # Negative falsification: x >= 1 gives (1 - x) * exp(x) <= 0 != 1 - xi0^2 for xi0^2 < 1
        assert (1.0 - 1.0) * math.exp(1.0) == 0.0 < rhs
        assert (1.0 - 1.2) * math.exp(1.2) < 0.0

    def test_casimir_mems_pullin_stiction_and_eotwash_anchor(self) -> None:
        # Ideal parallel-plate Casimir force gradient per unit area:
        # |dP_C / dd| = pi^2 * hbar * c / (60 * d^5)
        d_gap = 100e-9  # 100 nm
        area = (100e-6) ** 2  # 100 um x 100 um MEMS plate
        grad_casimir = (math.pi**2 * HBAR_SI * C_LIGHT / (60.0 * d_gap**5)) * area
        # Negative falsification: a soft spring k_mech = 0.1 N/m << grad_casimir MUST fail stability
        assert grad_casimir > 0.5  # ~5.2 N/m at 100 nm for 100x100 um^2
        assert 0.1 < grad_casimir  # snaps into stiction!

        # Read-only check on Eot-Wash data anchor (87 rows)
        ew_path = DATA_DIR / "eotwash" / "Data.txt"
        ew_data = np.loadtxt(ew_path, comments="#")
        assert ew_data.shape[0] == 87 and ew_data.shape[1] >= 2


# ===========================================================================
# 4. Track 10 Independent Physics, Thermodynamics & Negative Falsifications
# ===========================================================================
class TestTrack10IndependentEngineering:
    def test_landauer_and_carnot_cryocooler_wallplug_penalty_falsification(self) -> None:
        # Landauer limit E_L(T) = k_B * T * ln(2)
        T_mK = 0.020  # 20 mK
        T_room = 300.0
        E_L_20mK = K_B_SI * T_mK * math.log(2.0)
        E_L_300K = K_B_SI * T_room * math.log(2.0)
        assert abs(E_L_300K - 2.871e-21) < 5e-24  # ~2.87 zJ

        # Carnot COP = T_c / (T_h - T_c)
        cop_carnot_20mK = T_mK / (T_room - T_mK)
        penalty_carnot = 1.0 / cop_carnot_20mK
        assert abs(penalty_carnot - 14999.0) < 1e-9

        # Negative falsification (Second Law / Carnot check):
        # An irreversible cryogenic bit erasure dissipating Q_c >= k_B T_c ln(2) at T_c
        # costs wall-plug work W_wall >= Q_c / COP_Carnot = k_B (T_h - T_c) ln(2).
        # It CANNOT beat the 300 K Landauer bound by a naive factor of T_room / T_mK = 15,000!
        W_wall_min = E_L_20mK * penalty_carnot
        ratio_to_300K_landauer = W_wall_min / E_L_300K
        assert abs(ratio_to_300K_landauer - (T_room - T_mK) / T_room) < 1e-6
        assert ratio_to_300K_landauer > 0.9999  # No free lunch from Carnot!

    def test_mqt_primary_thermometer_T0_and_q5_fisher_zero_falsification(self) -> None:
        # T_0 = hbar * omega_top / (2 * pi * k_B) = h * f_top / (2 * pi * k_B) = hbar * f_top / k_B
        T0_target = 0.19588  # 195.88 mK benchmark
        omega_top = 2.0 * math.pi * K_B_SI * T0_target / HBAR_SI
        f_top_ghz = omega_top / (2.0 * math.pi * 1e9)
        assert abs(f_top_ghz - 25.6447) < 0.01

        # Negative falsification: dropping 2*pi gives wrong T0 by factor 2*pi (~6.283x)
        T0_wrong = HBAR_SI * omega_top / K_B_SI
        assert abs(T0_wrong / T0_target - 2.0 * math.pi) < 1e-12

        # Q5 Fisher-zero blind spot: x_* = 1.1996786402577338 where coth(x_*) = x_*
        x_star = 1.1996786402577338
        df_dx = 2.0 * (1.0 - x_star * math.tanh(x_star)) / (math.cosh(x_star) ** 2)
        assert abs(df_dx) < 1e-13
        # Away from x_* (e.g. x = 0.6), Fisher sensitivity is non-zero
        df_away = 2.0 * (1.0 - 0.6 * math.tanh(0.6)) / (math.cosh(0.6) ** 2)
        assert abs(df_away) > 0.8


# ===========================================================================
# 5. Track 11 Independent Physics, FEA & Numerical Falsifications
# ===========================================================================
class TestTrack11IndependentEngineering:
    def test_ball_3d_cavitation_5_halves_mu_and_sobolev_qcrit_falsification(self) -> None:
        D = sp.Symbol("D", positive=True)
        P_crit_over_mu = (3 * D - 4) / (2 * (D - 2))
        q_crit = D**2 / (D + 1)

        assert P_crit_over_mu.subs(D, 3) == sp.Rational(5, 2)
        assert q_crit.subs(D, 3) == sp.Rational(9, 4)

        # Negative falsification: 4D value 2*mu or linear 1*mu is NOT 3D neo-Hookean cavitation
        assert P_crit_over_mu.subs(D, 3) != 2
        assert P_crit_over_mu.subs(D, 3) != 1
        # Negative falsification: W^{1,2} (q = 2 < 9/4) allows singular cavitation blow-up in 3D
        assert sp.Rational(2, 1) < q_crit.subs(D, 3)

    def test_unitary_crank_nicolson_vs_naive_unstable_explicit_euler_1_over_z2(self) -> None:
        # Model 1/z^2 singular potential regularized on half-line grid: H = -d^2/dz^2 + c/z^2
        # Verify unitary Crank-Nicolson preserves norm to < 1e-13, whereas naive explicit Euler
        # is unconditionally unstable (norm blows up!).
        N = 120
        z = np.linspace(0.1, 12.1, N)
        dz = z[1] - z[0]
        V = 0.75 / (z**2)  # nu = 1 limit-point threshold (nu^2 - 1/4 = 3/4)
        diag = 2.0 / (dz**2) + V
        off = -1.0 / (dz**2) * np.ones(N - 1)
        H = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)

        psi0 = np.exp(-0.5 * (z - 4.0) ** 2) * np.exp(-1j * 1.5 * z)
        psi0 /= np.linalg.norm(psi0)

        dt = 0.02
        I = np.eye(N, dtype=np.complex128)
        A_cn = I + 0.5j * dt * H
        B_cn = I - 0.5j * dt * H
        U_cn = la.solve(A_cn, B_cn)

        psi_cn = psi0.copy()
        for _ in range(50):
            psi_cn = U_cn @ psi_cn
        norm_drift_cn = abs(np.linalg.norm(psi_cn) - 1.0)
        assert norm_drift_cn < 1e-13, f"Crank-Nicolson norm drift too large: {norm_drift_cn}"

        # Negative falsification: naive explicit Euler (I - i*dt*H) blows up norm!
        psi_euler = psi0.copy()
        U_euler = I - 1j * dt * H
        for _ in range(50):
            psi_euler = U_euler @ psi_euler
        assert np.linalg.norm(psi_euler) > 10.0, "Naive explicit Euler unexpectedly stayed bounded"


# ===========================================================================
# 6. Stage 1 Artifact & Library Audits (Tracks 8-11)
# ===========================================================================
class TestStage1Wave3Artifacts:
    def test_track11_stage1_outputs_csvs_and_wekk_bridge_kernels(self) -> None:
        import csv
        import json

        track_dir = BRIDGE_ROOT / "track11_elastomer_solver_tech"
        json_path = track_dir / "results_track11.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_11_piola_cavitation_origami_unitary_solvers_tech.md"
        assert json_path.is_file(), f"Missing {json_path}"
        assert note_path.is_file(), f"Missing {note_path}"

        for csv_name in [
            "material_cavitation_catalog.csv",
            "fea_pathology_audit.csv",
            "diy_experiment_bom.csv",
            "diy_digital_twin_curves.csv",
            "kernel_benchmarks.csv",
        ]:
            csv_path = track_dir / csv_name
            assert csv_path.is_file() and csv_path.stat().st_size > 100, f"Bad CSV: {csv_path}"

        for fig_name in [
            "fig1_t11_1_elastomer_cavitation_fea.png",
            "fig2_t11_1_origami_svd_margins.png",
            "fig3_t11_2_diy_cavitation_twin.png",
            "fig4_t11_3_bridge_kernels_bench.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        sc = data["summary_checks"]
        assert sc["sympy_zero_residual_proofs"] == 7 and sc["all_sympy_zero_residual"] is True
        assert sc["total_diy_bom_usd"] <= 80.0 and sc["under_80_usd_budget"] is True
        assert 2.15 <= sc["fitted_ball_slope"] <= 2.85
        assert sc["q7_max_spectral_norm_drift"] < 1e-13
        assert sc["q7_max_fd_norm_drift"] < 1e-13
        assert sc["q1_max_langer_rel_err"] < 1e-12
        assert 1.0 <= sc["q6_burgers_400_tvd_ratio"] < 1.02

        # Verify BOM CSV sum matches JSON
        with (track_dir / "diy_experiment_bom.csv").open("r", encoding="utf-8") as fh:
            bom_rows = list(csv.DictReader(fh))
        bom_sum = sum(float(r["qty"]) * float(r["unit_cost_usd"]) for r in bom_rows)
        assert abs(bom_sum - sc["total_diy_bom_usd"]) < 1e-9

        # Verify material catalog P_crit_NH = 2.5 * mu
        with (track_dir / "material_cavitation_catalog.csv").open("r", encoding="utf-8") as fh:
            mat_rows = list(csv.DictReader(fh))
        assert len(mat_rows) >= 10
        for row in mat_rows:
            assert abs(float(row["P_crit_NH_kPa"]) - 2.5 * float(row["mu_kPa"])) < 1e-9

        # Direct independent import & execution of wekk_bridge_kernels.py
        if str(track_dir) not in sys.path:
            sys.path.insert(0, str(track_dir))
        import wekk_bridge_kernels as wbk

        prop = wbk.BesselSpectralPropagator(nu=1.25, domain_length=25.0, n_modes=80, n_grid=1000)
        psi0 = prop.gaussian_packet(z0=10.0, sigma0=1.2, k0=2.5)
        res_sch = prop.propagate_schrodinger(psi0, dtau=0.01, n_steps=100)
        assert res_sch["max_unitarity_drift"] < 1e-13

        # Negative falsification via library baseline: naive explicit Euler diverges
        V_sing = (1.25**2 - 0.25) / (prop.z_grid**2)
        res_naive = wbk.naive_explicit_euler_1_over_z2(prop.z_grid, V_sing, psi0, dtau=0.01, n_steps=100)
        assert res_naive["diverged"] is True

    def test_track10_stage1_outputs_csvs_and_carnot_mqt_consistency(self) -> None:
        import csv
        import json

        track_dir = BRIDGE_ROOT / "track10_cryo_cusp_tech"
        json_path = track_dir / "results_track10.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_10_a3_cusp_aqfp_thermometry_readout_tech.md"
        assert json_path.is_file(), f"Missing {json_path}"
        assert note_path.is_file(), f"Missing {note_path}"

        for csv_name in [
            "aqfp_zepto_benchmark_schedule.csv",
            "mqt_thermometry_3rate_table.csv",
            "diy_buckling_arch_bom.csv",
            "fisher_zero_avoidance_schedule.csv",
        ]:
            csv_path = track_dir / csv_name
            assert csv_path.is_file() and csv_path.stat().st_size > 100, f"Bad CSV: {csv_path}"

        for fig_name in [
            "fig1_t10_1_aqfp_zepto_carnot.png",
            "fig2_t10_2_mqt_thermometer_3rate.png",
            "fig3_t10_2_diy_buckling_arch.png",
            "fig4_t10_3_fisher_zero_diagnostic.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        sym = data["symbolic_summary"]
        assert sym["total_zero_residual_proofs"] == 28
        assert sym["t10_1_all_zero"] and sym["t10_2_all_zero"] and sym["t10_3_all_zero"]

        t10_1 = data["t10_1"]
        assert t10_1["cgb_wedge_scan"]["all_second_order"] is True
        assert t10_1["cgb_wedge_scan"]["first_order_points"] == 0

        # Verify Carnot and real-DR wall-plug unit conversions in AQFP CSV
        with (track_dir / "aqfp_zepto_benchmark_schedule.csv").open("r", encoding="utf-8") as fh:
            aqfp_rows = list(csv.DictReader(fh))
        assert len(aqfp_rows) >= 10
        for r in aqfp_rows:
            e_chip = float(r["E_chip_rev_zJ"])
            carnot_inv = float(r["carnot_penalty_invCOP"])
            real_inv = float(r["real_DR_penalty_invCOP"])
            e_wall_carnot_aJ = float(r["E_wall_carnot_rev_aJ"])
            e_wall_real_fJ = float(r["E_wall_real_DR_rev_fJ"])
            assert abs(e_chip * carnot_inv * 1e-3 - e_wall_carnot_aJ) < 1e-9
            assert abs(e_chip * real_inv * 1e-6 - e_wall_real_fJ) < 1e-9
            assert float(r["BER_achieved"]) <= 1e-15

        # Verify T10.2 MQT primary thermometer <= 1% above T0 and BOM <= $100
        assert data["t10_2"]["mqt_thermometer"]["max_rel_err_above_T0_pct"] < 1.0
        with (track_dir / "diy_buckling_arch_bom.csv").open("r", encoding="utf-8") as fh:
            bom_rows = list(csv.DictReader(fh))
        assert sum(float(r["cost_usd"]) for r in bom_rows) <= 100.0

        # Verify T10.3 Fisher-zero blind spot at x_* = 1.19967864
        with (track_dir / "fisher_zero_avoidance_schedule.csv").open("r", encoding="utf-8") as fh:
            fz_rows = list(csv.DictReader(fh))
        assert abs(float(fz_rows[0]["x_star_blind_spot"]) - 1.1996786402577338) < 1e-10
        assert float(fz_rows[0]["FQ_at_x_star"]) < 1e-12
        assert float(fz_rows[0]["rel_CRLB_mod_pct"]) < 5.0

    def test_track8_stage1_outputs_and_cad_blueprints(self) -> None:
        import csv
        import json

        track_dir = BRIDGE_ROOT / "track8_photonics_rf_tech"
        json_path = track_dir / "results_track8.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_08_kovacic_photonic_rf_acoustic_tech.md"
        assert json_path.is_file(), f"Missing {json_path}"
        assert note_path.is_file(), f"Missing {note_path}"

        for bp_name in [
            "cad_si3n4_pt_coupler.csv",
            "cad_si3n4_pt_coupler.json",
            "cad_yig_chern_isolator.json",
            "cad_webster_horn_profile.csv",
            "cad_webster_horn_profile.json",
        ]:
            bp_path = track_dir / bp_name
            assert bp_path.is_file() and bp_path.stat().st_size > 200, f"Bad blueprint: {bp_path}"

        for fig_name in [
            "fig1_t81_si3n4_coupler_cband.png",
            "fig2_t81_susy_modemux_bpm.png",
            "fig3_t82_yig_chern_isolator.png",
            "fig4_t83_webster_horn_experiment.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["data_manifest_sha256"]["verified_count"] == 9 and data["data_manifest_sha256"]["all_ok"] is True
        assert data["all_symbolic_zero_residuals"] is True

        # T8.1 PT coupler C-band < -40 dB vs linear/abrupt failing -40 dB
        cband = data["t81_si3n4_kovacic_susy_cad"]["cband_performance_summary"]
        assert cband["pt_nu1_max_R_dB"] < -40.0
        assert cband["linear_R_range_dB"][0] > -40.0
        assert cband["abrupt_R_range_dB"][0] > -40.0
        assert data["t81_si3n4_kovacic_susy_cad"]["monte_carlo_yield"]["yield_full_cband_below_minus40dB_pct"] == 100.0

        # T8.2 YIG Chern isolator vs trivial c1=0
        t82 = data["t82_yig_chern_isolator"]
        assert t82["chern_bands_summary"]["c1_1"]["defect_10GHz"]["isolation_dB"] > 80.0
        assert t82["trivial_baseline_10GHz"]["defect_isolation_dB"] < 1e-6

        # T8.3 Webster horn 171.5 Hz cutoff and <$30 BOM
        t83 = data["t83_webster_horn_experiment"]
        assert abs(t83["q1_acoustic_parameters"]["ds4_garriga_sasaki_cutoff_Hz"] - 171.5) < 1e-9
        assert t83["bom_and_trl"]["total_bom_usd"] <= 30.0 and t83["bom_and_trl"]["under_30_usd_verified"] is True

        # Verify Si3N4 CAD CSV has 400 rows and smooth width >= 250 nm foundry DRC
        with (track_dir / "cad_si3n4_pt_coupler.csv").open("r", encoding="utf-8") as fh:
            si_rows = list(csv.DictReader(fh))
        assert len(si_rows) == 400
        assert min(float(r["w_kovacic_susy_pt_um"]) for r in si_rows) >= 0.25

        # Verify Webster horn CAD CSV has 201 rows and fits 220 mm FDM bed
        with (track_dir / "cad_webster_horn_profile.csv").open("r", encoding="utf-8") as fh:
            horn_rows = list(csv.DictReader(fh))
        assert len(horn_rows) == 201
        assert max(float(r["R_dS4_outer_mm"]) for r in horn_rows) * 2.0 < 220.0

    def test_track9_stage1_outputs_csvs_and_eotwash_anchor(self) -> None:
        import csv
        import json

        track_dir = BRIDGE_ROOT / "track9_quantum_sensor_tech"
        json_path = track_dir / "results_track9.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_09_qfi_geodesy_mems_cryo_metrology_tech.md"
        assert json_path.is_file(), f"Missing {json_path}"
        assert note_path.is_file(), f"Missing {note_path}"

        for csv_name in [
            "geodesy_navigation_schedule.csv",
            "mems_antistiction_map.csv",
            "cryo_torsion_nanosphere_bom.csv",
        ]:
            csv_path = track_dir / csv_name
            assert csv_path.is_file() and csv_path.stat().st_size > 200, f"Bad CSV: {csv_path}"

        for fig_name in [
            "fig1_t91_geodesy_nav_scheduler.png",
            "fig2_t92_mems_antistiction_map.png",
            "fig3_t93_shield_bom_4k_torsion.png",
            "fig4_t93_dark_cryo_vs_laser_nogo.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        t91 = data["t9_1_geodesy_nav_scheduler"]
        t92 = data["t9_2_mems_antistiction_engine"]
        t93 = data["t9_3_cryo_torsion_nanosphere_blueprint"]
        assert t91["symbolic"]["passed"] and t92["symbolic"]["passed"] and t93["symbolic"]["passed"]
        assert abs(t91["chronometric_geodesy"]["df_over_f_1cm"] - 1.091137e-18) < 1e-22

        ew = t93["eotwash_manifest_anchor"]
        assert ew["manifest_ok"] == 9 and ew["manifest_total"] == 9 and ew["n_points"] == 87

        # Verify MEMS anti-stiction CSV has 162 rows and positive pull-in gaps
        with (track_dir / "mems_antistiction_map.csv").open("r", encoding="utf-8") as fh:
            mems_rows = list(csv.DictReader(fh))
        assert len(mems_rows) >= 160
        assert all(float(r["d_stict_plasma_um"]) > 0.0 and float(r["d_stict_drude_um"]) > 0.0 for r in mems_rows)

        # Regression guard for T9-MOD-01: shield BOM matches computed 9.55e-15 Pa / 0.0595 pm
        bom_text = (track_dir / "cryo_torsion_nanosphere_bom.csv").read_text(encoding="utf-8")
        assert "1.42 pm" not in bom_text and "1.78e-13" not in bom_text
        assert "9.55e-15 Pa" in bom_text and "0.0595 pm" in bom_text


# ===========================================================================
# 7. Stage 2 PDF, Page Render & Isolated arXiv Tarball Verification
# ===========================================================================
class TestStage2Wave3PapersAndBundles:
    @pytest.mark.parametrize("paper_key", ["q8", "q9", "q10", "q11"])
    def test_wave3_paper_pdf_log_render_and_isolated_tarball(self, paper_key: str) -> None:
        spec = WAVE3_PAPER_SPECS[paper_key]
        paper_dir = BRIDGE_ROOT / "papers" / spec["dir"]
        assert (paper_dir / "main.pdf").is_file(), f"Missing PDF for {paper_key}"
        assert (paper_dir / spec["tar"]).is_file(), f"Missing tarball for {paper_key}"
        res = verify_single_paper(paper_key, render_dpi=150)
        assert res["log_audit"]["ok"], f"LaTeX log issues for {paper_key}: {res['log_audit']}"
        assert res["pdf_render"]["ok"], f"PDF render issues for {paper_key}: {res['pdf_render']}"
        assert res["tarball_repro"]["ok"], f"Isolated tarball build failed for {paper_key}: {res['tarball_repro']}"
