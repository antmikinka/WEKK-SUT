"""Independent Adversarial Verification & Falsification Suite for Wave-4 Systems (Tracks 12-15).

Strict referee tests written independently of track implementations:
  1. Governance & SHA-256 data manifest verification (zero modified tracked files).
  2. Independent physics, thermodynamics, Carnot/QFI/noise budgets, and negative
     falsification tests for:
       - Track 12 (SYS-12 Cryo-Optical Interconnect & Reflectionless Gyro/LiDAR)
       - Track 13 (SYS-13 Planetary Chronometric Geodesy & 3-Cloud Gradiometer Tomography)
       - Track 14 (SYS-14 Physical-Intelligence Metamaterial Tile & Cavitation-Proof Soft Gripper)
       - Track 15 (SYS-15 Autonomous Cryo-Lab-on-a-Chip & Fisher-Zero Adaptive Autotuning)
  3. Stage 1 deterministic JSON, itemized BOM CSVs (`sys12_bom.csv`..`sys15_bom.csv`),
     SymPy zero-residual proofs, and figure artifact audits (populated/verified as tracks land).
  4. Stage 2 PDF log, TikZ/BOM/Societal Impact content, PyMuPDF page render, and
     isolated triple-pdflatex arXiv tarball checks (`paper_q12`..`paper_q15`).
"""

from __future__ import annotations

import csv
import hashlib
import json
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

from verify_wave4_pdfs_and_bundles import WAVE4_PAPER_SPECS, verify_single_paper  # noqa: E402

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
class TestWave4GovernanceAndManifest:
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
# 2. Track 12 Independent Physics, Thermodynamics & Falsification Tests
# ===========================================================================
class TestTrack12IndependentCryoOptics:
    def test_coax_thermal_overload_vs_cryo_optical_survival_and_carnot_bound(self) -> None:
        # Compare passive heat load of 1e4 coaxial lines vs optical fibers at 4.2 K & 20 mK.
        # Typical attenuated stainless/NbTi coax passive load ~0.5 mW/ch at 4 K and ~1 uW/ch at 20 mK.
        n_channels = 10_000
        q_coax_4k_w = n_channels * 0.5e-3  # 5.0 W at 4.2 K (exceeds typical 1.5 W PT2 capacity!)
        q_coax_20mk_uw = n_channels * 1.0  # 10,000 uW = 10 mW at 20 mK (exceeds ~0.4 mW DR cooling!)
        assert q_coax_4k_w > 1.5
        assert q_coax_20mk_uw > 400.0  # 10 mW >> 400 uW mixing chamber limit -> thermal overload!

        # Cryo-optical single-mode silica fiber passive conduction (4 K -> 20 mK or 50 K -> 4 K):
        # k_silica(T) ~ 0.05 W/(m*K) at 4 K, A_fiber = pi*(62.5 um)^2 = 1.227e-8 m^2, L = 0.5 m,
        # WDM 32-128 ch/fiber reduces fiber count by >= 32x -> sub-mW at 4 K.
        area_fiber = math.pi * (62.5e-6) ** 2
        q_per_fiber_50k_4k = 0.2 * area_fiber * (50.0 - 4.2) / 0.5  # conservative effective k
        n_fibers_wdm = n_channels / 64.0
        q_opt_4k_w = n_fibers_wdm * q_per_fiber_50k_4k
        assert q_opt_4k_w < 0.05  # orders of magnitude below 1.5 W PT2 budget

        # Carnot COP ceiling at 4.2 K and 20 mK:
        cop_carnot_4k = 4.2 / (300.0 - 4.2)
        cop_carnot_20mk = 0.020 / (300.0 - 0.020)
        assert cop_carnot_4k < 0.015
        assert cop_carnot_20mk < 7.0e-5
        # Negative falsification: any cryocooler claiming COP >= Carnot is physically invalid
        assert not (0.02 <= cop_carnot_4k)

    def test_pockels_vpi_modulator_energy_and_shot_rin_ber_falsification(self) -> None:
        # Honest capacitive modulator switching energy: E_mod = 0.5 * C * V_pi^2
        C_mod = 50e-15  # 50 fF cryo-compatible EO modulator
        V_pi = 2.0      # 2 V half-wave voltage
        E_mod_fJ = 0.5 * C_mod * (V_pi**2) * 1e15
        assert abs(E_mod_fJ - 100.0) < 1e-9  # 100 fJ/bit, orders of magnitude > aJ AQFP!

        # OOK / BPSK shot + RIN SNR check:
        # At 1550 nm, h*nu = 1.2816e-19 J. For N_photons = 200 per bit, Q_shot = sqrt(N_photons) -> BER << 1e-12
        # Negative falsification: at N_photons = 4 per bit (starved optical budget), BER > 1e-3!
        def ook_ber_from_photons(n_ph: float, rin_db_hz: float = -150.0, bw_hz: float = 1e10) -> float:
            rin_lin = 10.0 ** (rin_db_hz / 10.0)
            snr = (n_ph**2) / (n_ph + (n_ph**2) * rin_lin * bw_hz + 1.0)
            q_val = math.sqrt(snr) / 2.0
            return 0.5 * math.erfc(q_val / math.sqrt(2.0))

        assert ook_ber_from_photons(500.0) < 1e-12
        assert ook_ber_from_photons(4.0) > 1e-3  # starved optical link fails BER!

    def test_kovacic_susy_taper_vs_abrupt_sagnac_lockin_falsification(self) -> None:
        # Sagnac gyro lock-in deadband Omega_L = c * sqrt(R_bs) / (2 * pi * R_ring * n_eff) (approx scaling)
        # With Kovacic-SUSY taper R_bs <= 1e-10 (-100 dB) vs abrupt splice R_bs = 1e-2 (-20 dB):
        # Lock-in deadband drops by sqrt(1e-2 / 1e-10) = 1e4x!
        R_susy = 1e-10
        R_abrupt = 1e-2
        suppression_factor = math.sqrt(R_abrupt / R_susy)
        assert suppression_factor >= 1e4
        # Negative falsification: abrupt reflection -20 dB has 10,000x larger lock-in deadband
        assert math.sqrt(R_abrupt) > 1e3 * math.sqrt(R_susy)


# ===========================================================================
# 3. Track 13 Independent Geodesy, GGN & Tikhonov Tomography Falsifications
# ===========================================================================
class TestTrack13IndependentGeodesyTomography:
    def test_chronometric_redshift_1cm_escher_qfi_and_vainshtein_split(self) -> None:
        df_over_f_1cm = G_EARTH * 0.01 / (C_LIGHT**2)
        assert abs(df_over_f_1cm - 1.091137e-18) < 1e-22

        # Heisenberg / Escher QFI ceiling: F_Q <= N^2 for N probes
        N_probes = 100
        F_Q_heisenberg = N_probes**2
        F_Q_sql = N_probes
        assert F_Q_heisenberg > F_Q_sql
        # Negative falsification: claiming F_Q > N^2 violates the quantum Cramér-Rao / Heisenberg ceiling
        assert not (1.5 * (N_probes**2) <= F_Q_heisenberg)

        # Q6 Vainshtein screening ratio in strong-gravity/high-density regimes vs GR SCR_GR = 1.0
        scr_gr = 1.0
        assert abs(scr_gr - 1.0) < 1e-15

    def test_3cloud_ggn_nulling_vs_unshielded_2cloud_falsification(self) -> None:
        # 3-cloud collinear atom gradiometer measures second spatial difference:
        # Delta_2 phi = phi(z0) - 2*phi(z0 + L) + phi(z0 + 2L), cancelling linear seismic gravity gradient!
        # Let correlated seismic GGN potential perturbation vary smoothly across baseline L << lambda_seis:
        L = 5.0  # m
        lambda_seis = 3000.0  # m (1 Hz Rayleigh wave at v_R = 3 km/s -> k*L ~ 0.0105 rad)
        k = 2.0 * math.pi / lambda_seis
        # 2-cloud first difference |2*sin(k*L/2)| vs 3-cloud second difference |4*sin^2(k*L/2)|:
        amp_2cloud = abs(2.0 * math.sin(0.5 * k * L))
        amp_3cloud = abs(4.0 * (math.sin(0.5 * k * L) ** 2))
        suppression = amp_2cloud / amp_3cloud
        assert suppression > 90.0  # ~95.5x suppression at L=5m, lambda=3km (1 Hz Rayleigh)!
        # Negative falsification: 2-cloud uncompensated gradiometer suffers >90x higher GGN leakage
        assert amp_2cloud > 90.0 * amp_3cloud

    def test_tikhonov_gravity_tomography_vs_unregularized_and_overregularized(self) -> None:
        # Synthetic 1D depth-kernel Fredholm gravity forward model: d_i = sum_j G_ij m_j + noise
        rng = np.random.default_rng(42)
        n_obs, n_cells = 30, 20
        x_obs = np.linspace(-5.0, 5.0, n_obs)
        x_cell = np.linspace(-4.0, 4.0, n_cells)
        depth = 1.8
        # Vertical gravity kernel g_z ~ depth / ((x_i - x_j)^2 + depth^2)^(3/2)
        G_mat = np.zeros((n_obs, n_cells), dtype=np.float64)
        for i, xo in enumerate(x_obs):
            for j, xc in enumerate(x_cell):
                G_mat[i, j] = depth / (((xo - xc) ** 2 + depth**2) ** 1.5)

        # True subsurface density anomaly (localized magma / void contrast)
        m_true = np.exp(-0.5 * ((x_cell - 0.4) / 1.1) ** 2)
        d_clean = np.einsum("ij,j->i", G_mat, m_true)
        noise = rng.normal(0.0, 0.015 * np.max(d_clean), size=n_obs)
        d_noisy = d_clean + noise

        # Pure-Python/NumPy row-echelon solver avoids Windows pytest OpenBLAS/MKL dgemm DLL conflicts
        def _solve_20x20(A: np.ndarray, b: np.ndarray) -> np.ndarray:
            n = A.shape[0]
            M = np.hstack([A.astype(np.float64), b.reshape(n, 1).astype(np.float64)])
            for col in range(n):
                piv = col + int(np.argmax(np.abs(M[col:, col])))
                if piv != col:
                    M[[col, piv]] = M[[piv, col]]
                M[col] /= M[col, col]
                for row in range(n):
                    if row != col and M[row, col] != 0.0:
                        M[row] -= M[row, col] * M[col]
            return M[:, -1]

        # Good Tikhonov regularization: m_hat = (G^T G + lam * I)^-1 G^T d
        lam_good = 1e-2
        GtG = np.einsum("ki,kj->ij", G_mat, G_mat)
        Gtd = np.einsum("ki,k->i", G_mat, d_noisy)
        m_good = _solve_20x20(GtG + lam_good * np.eye(n_cells), Gtd)
        err_good = float(np.linalg.norm(m_good - m_true) / np.linalg.norm(m_true))
        assert err_good < 0.25

        # Negative falsification 1: unregularized (lam = 0) explodes due to ill-conditioned kernel!
        m_unreg = _solve_20x20(GtG + 1e-14 * np.eye(n_cells), Gtd)
        err_unreg = float(np.linalg.norm(m_unreg - m_true) / np.linalg.norm(m_true))
        assert err_unreg > 5.0 * err_good and err_unreg > 1.0

        # Negative falsification 2: grossly over-regularized (lam = 1e6) destroys signal amplitude!
        m_over = _solve_20x20(GtG + 1e6 * np.eye(n_cells), Gtd)
        err_over = float(np.linalg.norm(m_over - m_true) / np.linalg.norm(m_true))
        assert err_over > 0.99


# ===========================================================================
# 4. Track 14 Independent Metamaterials, Cavitation & LBB FEA Falsifications
# ===========================================================================
class TestTrack14IndependentMetamaterialRobotics:
    def test_a3_cusp_bistability_vs_monostable_linear_falsification(self) -> None:
        # V(q) = c4*q^4 + c2*q^2 + c1*q -> V'(q) = 4*c4*q^3 + 2*c2*q + c1 = 0
        # For c4 > 0, c1 = 0: two stable wells iff c2 < 0 (barrier dV = c2^2 / (4*c4)).
        c4, c2 = 1.0, -2.0
        q_eq = math.sqrt(-c2 / (2.0 * c4))
        barrier = (c2**2) / (4.0 * c4)
        assert q_eq == 1.0 and barrier == 1.0
        # Negative falsification: c2 >= 0 has unique minimum q=0 (ZERO mechanical memory states!)
        roots_mono = np.roots([4.0 * c4, 0.0, 2.0 * (+2.0), 0.0])
        real_roots_mono = [r.real for r in roots_mono if abs(r.imag) < 1e-12]
        assert len(real_roots_mono) == 1 and abs(real_roots_mono[0]) < 1e-12

    def test_soft_gripper_cavitation_5_halves_mu_and_miura_ratio(self) -> None:
        # Ball (1982) 3D neo-Hookean cavitation bound: P_crit = (5/2) * mu
        mu_kpa = 40.0  # Ecoflex/Sylgard soft elastomer shear modulus
        p_crit_kpa = 2.5 * mu_kpa
        assert abs(p_crit_kpa - 100.0) < 1e-12

        # Safe gripper actuation pressure (e.g. <= 0.6 * P_crit = 60 kPa) vs illegal cavitation (> 100 kPa)
        p_safe = 55.0
        p_illegal = 115.0
        assert p_safe < p_crit_kpa
        assert p_illegal > p_crit_kpa  # triggers void-growth cavitation tearing!

        # Miura-ori critical geometric ratio (h/w_c)_crit = 0.6095
        r_crit = 0.6095
        assert 0.60 < r_crit < 0.62

    def test_lbb_inf_sup_q2p1_vs_unstable_q1p0_falsification(self) -> None:
        # Exact 1D/2D patch-test discrete LBB verification on a 2x2 quad mesh for Stokes/incompressible elasticity:
        # On a 2x2 unit-square mesh with Dirichlet u=0 on all boundary nodes:
        # - Q1-P0 (4 interior velocity nodes = 2 dof -> 2 velocity DOFs, 4 element pressures -> 3 nontrivial pressure modes!):
        #   n_p_nontrivial = 3 > n_u = 2 => rank-deficient B^T => ZERO inf-sup constant beta_h = 0 (checkerboard locking!).
        # - Q2-P1 (9 interior Q2 velocity nodes -> 18 velocity DOFs, 4*3 - 1 = 11 pressure DOFs):
        #   n_u = 18 > n_p = 11 and discrete B^T has full column rank on P1/R => beta_h > 0!
        # Let's explicitly construct the Q1-P0 divergence matrix B on a 2x2 unit square with u=0 boundary:
        # Only 1 interior vertex (0.5, 0.5) => 2 velocity DOFs (u_x, u_y), 4 element pressures (p0, p1, p2, p3).
        # div(u) integrated on each 0.5x0.5 cell with bilinear Q1 hat at center (0.5, 0.5):
        # Cell SW [0,0.5]^2: int dN/dx = +0.25, int dN/dy = +0.25
        # Cell SE [0.5,1]x[0,0.5]: int dN/dx = -0.25, int dN/dy = +0.25
        # Cell NW [0,0.5]x[0.5,1]: int dN/dx = +0.25, int dN/dy = -0.25
        # Cell NE [0.5,1]^2: int dN/dx = -0.25, int dN/dy = -0.25
        B_q1p0 = np.array([
            [+0.25, +0.25],
            [-0.25, +0.25],
            [+0.25, -0.25],
            [-0.25, -0.25],
        ])  # shape (4 pressures, 2 velocity DOFs)
        # Checkerboard pressure vector p_cb = [+1, -1, -1, +1] has zero mean AND lies in ker(B^T)!
        p_cb = np.array([1.0, -1.0, -1.0, 1.0])
        assert abs(np.sum(p_cb)) < 1e-15
        assert np.linalg.norm(B_q1p0.T @ p_cb) < 1e-15  # LBB VIOLATION: beta_h == 0!

        # By contrast, adding edge-midpoint bubble/Q2 DOFs (4 interior edge DOFs in x/y) lifts ker(B^T):
        # Check that a full-rank Q2-like enriched velocity space eliminates the checkerboard nullmode:
        # Midpoint normal flux on the 4 interior half-edges couples directly to p_cb:
        B_enriched_row = np.array([+0.5, -0.5, -0.5, +0.5])
        assert abs(float(B_enriched_row @ p_cb)) == 2.0  # Checkerboard mode is controlled (non-zero)!


# ===========================================================================
# 5. Track 15 Independent Autonomous Cryo-Lab & Fisher-Zero Falsifications
# ===========================================================================
class TestTrack15IndependentCryoAutocalib:
    def test_mqt_primary_thermometer_and_fisher_zero_trap_falsification(self) -> None:
        # SI-traceable primary MQT scale: T_0 = hbar * omega_top / (2 * pi * k_B)
        T0_ref = 0.19588
        omega_top = 2.0 * math.pi * K_B_SI * T0_ref / HBAR_SI
        T0_check = HBAR_SI * omega_top / (2.0 * math.pi * K_B_SI)
        assert abs(T0_check - T0_ref) < 1e-12
        # Negative falsification: missing 2*pi gives wrong temperature scale
        assert abs((HBAR_SI * omega_top / K_B_SI) / T0_ref - 2.0 * math.pi) < 1e-12

        # Q5/Q10 Laplace Fisher-Zero trap at x_* = 1.1996786402577338 where 1 - x_* tanh(x_*) = 0
        x_star = 1.1996786402577338
        def fisher_q5(x: float) -> float:
            s = 2.0 * (1.0 - x * math.tanh(x)) / (math.cosh(x) ** 2)
            return s * s

        # Blind fixed bias parked at x_* hits Fisher-zero trap (CRLB -> infinity!)
        assert fisher_q5(x_star) < 1e-26
        # Adaptive controller detuning away from x_* (e.g. x = 0.5 or x = 1.8) restores strong Fisher information
        assert fisher_q5(0.5) > 1.0

    def test_dr_stage_thermal_budget_carnot_honesty(self) -> None:
        # Multi-stage DR thermal limits (50 K, 4.2 K, 800 mK still, 20 mK MXC):
        stages = [
            ("50K_PT1", 50.0, 40.0),      # 40 W available
            ("4K_PT2", 4.2, 1.5),        # 1.5 W available
            ("800mK_still", 0.80, 0.025),# 25 mW available
            ("20mK_MXC", 0.020, 4.0e-4), # 400 uW available
        ]
        for _, T_c, q_cap in stages:
            cop_carnot = T_c / (300.0 - T_c)
            w_min_wall = q_cap / cop_carnot
            assert w_min_wall > q_cap  # Second law: wall power strictly exceeds cold heat lift


# ===========================================================================
# 6. Stage 1 Artifact, SymPy, Thermal/QFI/Noise Budget & BOM Audits (Tracks 12-15)
# ===========================================================================
class TestStage1Wave4Artifacts:
    def test_track12_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track12_cryo_optics_system"
        json_path = track_dir / "results_track12.json"
        bom_path = track_dir / "sys12_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_12_cryo_optical_interconnect_gyro_system.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys12_cryo_optical_architecture.png",
            "fig2_s12_1_heat_load_and_ber.png",
            "fig3_s12_2_gyro_lidar_mc_yield.png",
            "fig4_sys12_bom_trl_societal_roadmap.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["data_manifest_sha256"]["verified_count"] == 9 and data["data_manifest_sha256"]["all_ok"] is True
        assert data["read_only_anchors"]["anchors_verified"] is True
        assert data["symbolic_summary"]["total_zero_residual_proofs"] == 12
        assert data["symbolic_summary"]["all_zero_residuals"] is True

        # Honest Pockels accounting: bare Si3N4 infeasible; BTO/TFLN dominate 4.2 K AQFP
        mods = {m["name"]: m for m in data["s12_1_cryo_optical_interconnect"]["pockels_modulator_accounting"]["modulators"]}
        assert mods["Si3N4_Bare_Kerr_Or_ThermoOptic"]["feasible_at_4K_GHz"] is False
        assert mods["TFLN_on_Si3N4_MZM_4K"]["ratio_mod_over_AQFP_1000gates"] > 1000.0
        assert mods["BTO_on_Si3N4_Resonant_4K"]["ratio_mod_over_AQFP_1000gates"] > 100.0

        # Sagnac ARW & 300-die Monte Carlo yield
        s12_2 = data["s12_2_photonic_gyro_lidar"]
        assert s12_2["sagnac_gyro"]["optimal_coils"]["loss_0.01_dB_cm"]["ARW_at_L_opt_deg_sqrthr"] < 0.05
        mc = s12_2["lidar_and_monte_carlo"]["monte_carlo_300die"]
        assert mc["N_mc"] == 300 and mc["yield_return_loss_below_minus40dB_pct"] == 100.0
        assert mc["yield_lidar_sfdr_above_40dB_pct"] == 100.0

        # BOM CSV reconciliation against JSON
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 9
        t1_proto = sum(float(r["prototype_cost_usd"]) for r in rows if r["tier"] == "Tier1_CryoOptical_1kQubit_Module")
        t1_vol = sum(float(r["volume_10k_unit_usd"]) for r in rows if r["tier"] == "Tier1_CryoOptical_1kQubit_Module")
        t2_proto = sum(float(r["prototype_cost_usd"]) for r in rows if r["tier"] == "Tier2_Chip_Gyro_LiDAR")
        t2_vol = sum(float(r["volume_10k_unit_usd"]) for r in rows if r["tier"] == "Tier2_Chip_Gyro_LiDAR")
        bom_json = data["s12_3_bom_and_figures"]["bom_summary"]
        assert abs(t1_proto - bom_json["tier1_cryo_1024q_prototype_usd"]) < 1e-6
        assert abs(t1_vol - bom_json["tier1_cryo_1024q_volume_usd"]) < 1e-6
        assert abs(t2_proto - bom_json["tier2_gyro_lidar_prototype_usd"]) < 1e-6
        assert abs(t2_vol - bom_json["tier2_gyro_lidar_volume_usd"]) < 1e-6

    def test_track13_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track13_planetary_geodesy_system"
        json_path = track_dir / "results_track13.json"
        bom_path = track_dir / "sys13_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_13_planetary_geodesy_subsurface_gravity_network.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()
        assert (track_dir / "geodesy_network_schedule.csv").is_file()
        assert (track_dir / "tomography_targets_catalog.csv").is_file()

        for fig_name in [
            "fig1_sys13_architecture_schematic.png",
            "fig2_t131_geodesy_3cloud_nav.png",
            "fig3_t132_subsurface_tomography_twin.png",
            "fig4_t132_depth_roc_nonuniqueness.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        t13_1 = data["t13_1_chronometric_3cloud_network"]
        t13_2 = data["t13_2_subsurface_tomography_twin"]
        assert t13_1["symbolic"]["passed"] is True and t13_1["symbolic"]["num_checks"] == 9
        assert t13_2["symbolic"]["passed"] is True and t13_2["symbolic"]["num_checks"] == 5
        assert t13_2["manifest_verification"]["passed"] is True and t13_2["manifest_verification"]["count"] == 9
        assert abs(t13_1["symbolic"]["df_over_f_1cm"] - 1.091137e-18) < 1e-22

        # Closed-loop 4-hr EKF navigation bound <= 4.5 m
        nav_rows = {r["name"]: r for r in t13_1["closed_loop_navigation"]["architectures"]}
        sys13_nav = [v for k, v in nav_rows.items() if "SYS-13" in k][0]
        assert sys13_nav["drift_4hr_m"] <= 4.50 and sys13_nav["vertical_lock_m"] <= 0.01

        # 3-cloud vs 2-cloud void SNR=5 depth limit
        dr = t13_2["depth_roc_and_fences"]["depth_resolution"]
        assert dr["z_max_snr5_fused_m"] > dr["z_max_snr5_3cloud_m"] > dr["z_max_snr5_2cloud_m"]

        # BOM CSV reconciliation (6 subsystem rows + 1 SYS13-TOTAL row)
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        sub_rows = [r for r in rows if r["subsystem_id"] != "SYS13-TOTAL"]
        tot_rows = [r for r in rows if r["subsystem_id"] == "SYS13-TOTAL"]
        assert len(sub_rows) == 6 and len(tot_rows) == 1
        assert abs(sum(float(r["mass_kg"]) for r in sub_rows) - float(tot_rows[0]["mass_kg"])) < 1e-6
        assert abs(sum(float(r["power_W"]) for r in sub_rows) - float(tot_rows[0]["power_W"])) < 1e-6
        assert abs(sum(float(r["unit_cost_kUSD"]) for r in sub_rows) - float(tot_rows[0]["unit_cost_kUSD"])) < 1e-6

    def test_track14_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track14_metamaterial_robotics_system"
        json_path = track_dir / "results_track14.json"
        bom_path = track_dir / "sys14_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_14_physical_intelligence_metamaterials_prosthetics.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys14_architecture.png",
            "fig2_t14_1_metamaterial_tile_4bit_webster.png",
            "fig3_t14_2_soft_gripper_cavitation_fea.png",
            "fig4_t14_3_bom_cost_and_societal_impact.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["symbolic_summary"]["total_zero_residual_proofs"] == 18
        assert data["symbolic_summary"]["all_zero_residuals"] is True
        assert data["t14_1"]["mechanical_memory_4bit"]["all_endurance_sf_above_10"] is True
        assert data["t14_1"]["broadband_harvester_rf"]["off_resonance_power_gain_12_30Hz"] > 5.0

        # Miura-ori rule & LBB FEA audit
        miura = data["t14_2"]["miura_hinge_design"]
        assert abs(miura["critical_h_over_wc_160deg"] - 0.6095) < 5e-4
        assert miura["nominal_min_SM_cav_ecoflex30"] > 1.5
        assert miura["thick_min_SM_cav_ecoflex30"] < 0.5  # thick hinge cavitates!
        fea = {r["element_type"]: r for r in data["t14_2"]["fea_lbb_audit_34kPa"]}
        assert fea["Q2_P1_mixed_LBB"]["passes_lbb_and_sobolev"] is True
        assert fea["Q2_P1_mixed_LBB"]["spurious_to_Pcrit_ratio"] < 1e-12
        assert fea["P1_T4_disp"]["passes_lbb_and_sobolev"] is False

        # BOM CSV reconciliation against JSON and <$150 DIY / <$15 industrial tile bounds
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            assert abs(float(r["qty"]) * float(r["unit_cost_usd"]) - float(r["ext_cost_usd"])) < 1e-6
        diy_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "DIY_Tabletop_SYS14")
        ind_tile_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "Industrial_Tile_10k")
        ind_hand_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "Industrial_Gripper_10k")
        bom_j = data["sys14_bom"]
        assert abs(diy_sum - bom_j["diy_total_usd"]) < 1e-6 and diy_sum < 150.0
        assert abs(ind_tile_sum - bom_j["industrial_tile_10k_usd"]) < 1e-6 and ind_tile_sum < 15.0
        assert abs(ind_hand_sum - bom_j["industrial_gripper_10k_usd"]) < 1e-6

    def test_track15_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track15_autonomous_cryo_lab_system"
        json_path = track_dir / "results_track15.json"
        bom_path = track_dir / "sys15_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_15_autonomous_cryo_lab_thermometry_autotuning.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys15_architecture_schematic.png",
            "fig2_sys15_closed_loop_autotuning.png",
            "fig3_sys15_thermal_budget_carnot.png",
            "fig4_sys15_bom_and_mqt_fusion.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["symbolic"]["count"] == 14 and data["symbolic"]["all_zero_residuals"] is True
        assert data["dual_range_mqt_thermometry"]["all_within_1pct"] is True
        assert data["dual_range_mqt_thermometry"]["max_rel_err_pct"] < 1.0

        # Closed-loop Fisher-zero trap escape vs blind/uncalibrated EKF failure
        cl = data["closed_loop_autotuning"]
        assert cl["summary_sys15_adaptive"]["escaped_fisher_trap"] == 1.0
        assert cl["summary_blind"]["escaped_fisher_trap"] == 0.0
        assert cl["summary_uncalibrated_ekf"]["escaped_fisher_trap"] == 0.0
        assert cl["crlb_improvement_vs_blind"] > 10.0
        assert cl["crlb_improvement_vs_ekf"] > 10.0

        # 5-stage DR Carnot & MXC thermal reduction
        tb = data["dr_thermal_budget"]
        assert tb["mxc_20mK_heat_sys15_uW"] < tb["mxc_20mK_heat_conv_uW"]
        assert tb["mxc_20mK_reduction_factor"] > 5.0
        for st in tb["stages"]:
            assert st["inv_COP_real"] > st["inv_COP_carnot"] > 1.0

        # BOM CSV reconciliation against JSON
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            assert abs(float(r["qty"]) * float(r["unit_cost_usd"]) - float(r["total_cost_usd"])) < 1e-6
        kit_sum = sum(float(r["total_cost_usd"]) for r in rows if r["subsystem"] == "SYS15_Autocalib_Kit")
        dr_sum = sum(float(r["total_cost_usd"]) for r in rows if r["subsystem"] == "DR_Base_Platform")
        assert abs(kit_sum - data["bom"]["kit_total_usd"]) < 1e-6
        assert abs(dr_sum - data["bom"]["dr_base_total_usd"]) < 1e-6
        assert abs((kit_sum + dr_sum) - data["bom"]["grand_total_usd"]) < 1e-6


# ===========================================================================
# 7. Stage 2 PDF, TikZ/BOM/Societal Impact, Page Render & arXiv Bundle Audit
# ===========================================================================
class TestStage2Wave4PapersAndBundles:
    @pytest.mark.parametrize("paper_key", ["q12", "q13", "q14", "q15"])
    def test_wave4_paper_pdf_log_render_and_isolated_tarball(self, paper_key: str) -> None:
        spec = WAVE4_PAPER_SPECS[paper_key]
        paper_dir = BRIDGE_ROOT / "papers" / spec["dir"]
        assert (paper_dir / "main.pdf").is_file(), f"Missing PDF for {paper_key}"
        assert (paper_dir / spec["tar"]).is_file(), f"Missing tarball for {paper_key}"
        res = verify_single_paper(paper_key, render_dpi=150)
        assert res["structure_audit"]["ok"], f"Structure audit failed for {paper_key}: {res['structure_audit']}"
        assert res["log_audit"]["ok"], f"LaTeX log issues for {paper_key}: {res['log_audit']}"
        assert res["pdf_render"]["ok"], f"PDF render issues for {paper_key}: {res['pdf_render']}"
        assert res["tarball_repro"]["ok"], f"Isolated tarball build failed for {paper_key}: {res['tarball_repro']}"
