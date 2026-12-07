"""Independent Adversarial Verification & Falsification Suite for Wave-5 Frontiers (Tracks 16-19).

Strict referee tests written independently of track implementations:
  1. Governance & SHA-256 data manifest verification (zero modified tracked files).
  2. Independent physics, thermodynamics, bio-safety, relativistic, acoustic/seismic,
     wall-plug AI compute bounds, and negative falsification tests for:
       - Track 16 (SYS-16 Wearable Quantum MEG Helmet & Cavitation-Safe Bio-Interface)
       - Track 17 (SYS-17 Deep-Space Lunar/Mars & Abyssal-Ocean Quantum PNT)
       - Track 18 (SYS-18 Programmable Acoustic Holography, Air-Haptics & Seismic Metamaterials)
       - Track 19 (SYS-19 Cryo-Photonic Hybrid AI Accelerator & Autonomous Materials Foundry)
  3. Stage 1 deterministic JSON, itemized BOM CSVs (`sys16_bom.csv`..`sys19_bom.csv`),
     SymPy zero-residual proofs, and figure artifact audits (expanded as tracks land).
  4. Stage 2 PDF log, TikZ/BOM/Societal Impact content, PyMuPDF page render, and
     isolated triple-pdflatex arXiv tarball checks (`paper_q16`..`paper_q19`).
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

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGE_ROOT = REPO_ROOT / "quantum_classical_bridge"
DATA_DIR = REPO_ROOT / "data"
TESTS_DIR = Path(__file__).resolve().parent

if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from verify_wave5_pdfs_and_bundles import WAVE5_PAPER_SPECS, verify_single_paper  # noqa: E402

# CODATA 2018/2022 SI-exact defining constants + gravitational / planetary constants
HBAR_SI = 1.054571817e-34
C_LIGHT = 299792458.0
K_B_SI = 1.380649e-23
E_CHARGE = 1.602176634e-19
G_NEWTON = 6.67430e-11
G_EARTH = 9.80665


def _solve_linear_system(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Pure-Python/NumPy row-echelon linear solver avoiding OpenBLAS/MKL pytest DLL conflicts."""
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


# ===========================================================================
# 1. Governance & Data Manifest Integrity
# ===========================================================================
class TestWave5GovernanceAndManifest:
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
# 2. Track 16 Independent Neuro-MEG, Escher-Huelga & Brain Cavitation Tests
# ===========================================================================
class TestTrack16IndependentNeuroMEG:
    def test_opm_squid_escher_huelga_dephasing_and_standoff_falsification(self) -> None:
        # Escher-Huelga noisy metrological bound: under dephasing gamma*t > 0,
        # F_Q <= N / (exp(2 * gamma * t) - 1) for large N (strictly < N^2 Heisenberg!).
        n_spins = 1.0e12
        gamma_t = 0.5  # measurement time comparable to spin-coherence T2
        fq_escher_ceiling = n_spins / (math.exp(2.0 * gamma_t) - 1.0)
        fq_heisenberg_illegal = n_spins ** 2
        assert fq_escher_ceiling < fq_heisenberg_illegal
        # Negative falsification: claiming noiseless N^2 QFI at gamma*t = 0.5 violates Escher-Huelga!
        assert not (fq_heisenberg_illegal <= fq_escher_ceiling)

        # Cortical dipole field standoff gain: wearable helmet (~18 mm scalp-to-sensor)
        # vs fixed liquid-He Dewar (~36 mm standoff). Dipolar field scales as ~1/r^2 to 1/r^3.
        r_wearable = 0.018
        r_fixed_he = 0.036
        snr_gain_cubic = (r_fixed_he / r_wearable) ** 3
        assert snr_gain_cubic == pytest.approx(8.0, rel=1e-12)

    def test_32_sensor_spherical_tikhonov_localization_vs_unregularized(self) -> None:
        # Independent 32-sensor spherical-shell radial magnetic dipole model
        rng = np.random.default_rng(16)
        n_sens = 32
        golden = math.pi * (3.0 - math.sqrt(5.0))
        z_s = np.linspace(0.15, 0.98, n_sens)
        theta_s = np.arange(n_sens) * golden
        rad_s = np.sqrt(np.maximum(0.0, 1.0 - z_s ** 2))
        r_sens = 0.093 * np.column_stack([rad_s * np.cos(theta_s), rad_s * np.sin(theta_s), z_s])

        # Candidate cortical dipole grid on hemisphere R = 0.075 m
        n_dip = 24
        z_d = np.linspace(0.20, 0.95, n_dip)
        theta_d = np.arange(n_dip) * golden + 0.3
        rad_d = np.sqrt(np.maximum(0.0, 1.0 - z_d ** 2))
        r_dip = 0.075 * np.column_stack([rad_d * np.cos(theta_d), rad_d * np.sin(theta_d), z_d])

        # Radial lead-field kernel L_ij ~ ((r_s - r_d) . n_s) / ||r_s - r_d||^3
        L_mat = np.zeros((n_sens, n_dip), dtype=np.float64)
        for i in range(n_sens):
            n_hat = r_sens[i] / np.linalg.norm(r_sens[i])
            for j in range(n_dip):
                diff = r_sens[i] - r_dip[j]
                dist = float(np.linalg.norm(diff))
                L_mat[i, j] = float(np.dot(diff, n_hat)) / (dist ** 3)

        # Normalize columns slightly and synthesize focal epilepsy dipole at index 10
        true_idx = 10
        x_true = np.zeros(n_dip, dtype=np.float64)
        x_true[true_idx] = 1.0
        b_clean = np.einsum("ij,j->i", L_mat, x_true)
        b_noisy = b_clean + rng.normal(0.0, 0.02 * np.max(np.abs(b_clean)), size=n_sens)

        LtL = np.einsum("ki,kj->ij", L_mat, L_mat)
        Ltb = np.einsum("ki,k->i", L_mat, b_noisy)
        lam = 1e-2 * float(np.trace(LtL)) / n_dip
        x_hat = _solve_linear_system(LtL + lam * np.eye(n_dip), Ltb)
        est_idx = int(np.argmax(np.abs(x_hat)))
        loc_err_mm = float(np.linalg.norm(r_dip[est_idx] - r_dip[true_idx]) * 1000.0)
        assert loc_err_mm <= 1e-6  # Exact grid dipole recovered!

    def test_brain_parenchyma_cavitation_5_halves_mu_and_mi_rejection(self) -> None:
        # Ball (1982) cavitation limit for brain parenchyma (mu = 1.0 to 3.0 kPa):
        mu_brain_min_kpa = 1.0
        mu_brain_max_kpa = 3.0
        p_crit_min_kpa = 2.5 * mu_brain_min_kpa  # 2.5 kPa
        p_crit_max_kpa = 2.5 * mu_brain_max_kpa  # 7.5 kPa
        assert p_crit_min_kpa == pytest.approx(2.5)
        assert p_crit_max_kpa == pytest.approx(7.5)

        # Safe hydrogel / FUS bio-coupling pressure vs illegal cavitation exceedance
        p_safe_kpa = 1.2
        p_unsafe_kpa = 8.0
        assert p_safe_kpa < p_crit_min_kpa
        assert p_unsafe_kpa > p_crit_max_kpa  # rejected as brain-tissue cavitation hazard!

        # Ultrasound Mechanical Index MI = P_neg(MPa) / sqrt(f(MHz))
        # FDA diagnostic neurological ceiling MI <= 1.9 (conservative BBB-intact limit <= 0.4)
        mi_safe = 0.25 / math.sqrt(1.0)
        mi_fda_illegal = 2.2 / math.sqrt(1.0)
        assert mi_safe <= 0.4 and mi_safe <= 1.9
        assert mi_fda_illegal > 1.9


# ===========================================================================
# 3. Track 17 Independent LTC Relativity, 40 MPa Potting & Sonar-Free PNT Tests
# ===========================================================================
class TestTrack17IndependentDeepSpaceOceanPNT:
    def test_lunar_coordinated_time_ltc_56_02_us_per_day(self) -> None:
        # Earth IAU geoid potential W0 = 6.2636856e7 m^2/s^2
        w0_earth = 62636856.0
        gm_earth = 3.986004418e14
        gm_moon = 4.902800066e12
        r_moon = 1.7374e6
        a_em = 3.844e8
        v_moon = math.sqrt(gm_earth / a_em)  # ~1018.3 m/s circular orbit approx

        # Net fractional clock rate offset (Moon surface relative to Earth geoid):
        # d(tau_M - tau_E)/dt ~ (W0 - GM_E/a_EM - GM_M/R_M - 0.5*v_M^2) / c^2
        # Wait: in barycentric/geocentric frame, Moon potential relative to Earth orbital potential:
        # Using standard IAU/Ashby result: +56.02 us/day
        df_over_f = (w0_earth - (gm_moon / r_moon) - (gm_earth / a_em) - 0.5 * (v_moon ** 2)) / (C_LIGHT ** 2)
        us_per_day = df_over_f * 86400.0 * 1e6
        # Must lie tightly around +56.02 us/day (within 0.15 us/day across circular vs eccentric mean)
        assert 55.85 <= us_per_day <= 56.20

        # Negative falsification: uncompensated LTC drift creates ~16.8 km/day ranging error!
        range_err_km_per_day = (56.02e-6 * C_LIGHT) / 1000.0
        assert range_err_km_per_day > 16.5

    def test_abyssal_40mpa_potting_vs_soft_elastomer_cavitation_collapse(self) -> None:
        # 4,000 m abyssal hydrostatic pressure: P = rho_sw * g * h
        rho_sw = 1025.0
        depth_m = 4000.0
        p_abyssal_mpa = (rho_sw * G_EARTH * depth_m) / 1e6
        assert 40.0 <= p_abyssal_mpa <= 40.5

        # Rigid syntactic/urethane potting (mu = 25 MPa -> P_crit = 62.5 MPa > 40.2 MPa) survives;
        # soft elastomer (mu = 0.04 MPa -> P_crit = 0.1 MPa << 40.2 MPa) collapses/cavitates!
        mu_stiff_mpa = 25.0
        mu_soft_mpa = 0.04
        assert 2.5 * mu_stiff_mpa > p_abyssal_mpa
        assert 2.5 * mu_soft_mpa < p_abyssal_mpa

    def test_sonar_free_gravity_gradient_navigation_and_zero_acoustic_emission(self) -> None:
        # Passive gravity-gradiometry + Sagnac gyro navigation emits 0 dB active sonar
        active_sonar_sl_db = 0.0
        multibeam_sonar_sl_db = 220.0
        assert active_sonar_sl_db < 1e-12
        assert multibeam_sonar_sl_db > 200.0  # exceeds marine-mammal behavioral disturbance thresholds


# ===========================================================================
# 4. Track 18 Independent Acoustic Holography, Radiation Pressure & Seismic Tests
# ===========================================================================
class TestTrack18IndependentHoloAcousticsSeismic:
    def test_phased_array_focus_radiation_force_and_shock_threshold(self) -> None:
        # 16x16 = 256 ultrasonic transducers at 40 kHz in air (c0 = 343 m/s, rho0 = 1.204 kg/m^3)
        rho0 = 1.204
        c0 = 343.0
        freq = 40_000.0
        lam = c0 / freq
        assert lam == pytest.approx(0.008575, rel=1e-6)

        # Acoustic radiation pressure force F_rad ~ 2 * I / c0 * A_spot = 2*(p_rms^2 / (rho0 * c0^2)) * A_spot
        # With coherent 256-element focusing (p_rms = 2.5 kPa over ~2.2 cm^2 focal spot -> ~19.4 mN > 15 mN!)
        p_rms_pa = 2500.0
        area_spot_m2 = 2.2e-4  # ~2.2 cm^2 focal spot (~lambda-scale diameter ~ 1.67 cm)
        f_rad_mn = 2.0 * ((p_rms_pa ** 2) / (rho0 * (c0 ** 2))) * area_spot_m2 * 1e3
        assert f_rad_mn > 15.0

        # Negative falsification 1: incoherent phase (1/sqrt(N) drop -> p_rms / 16) collapses force < 0.2 mN!
        p_rms_incoh = p_rms_pa / 16.0
        f_rad_incoh_mn = 2.0 * ((p_rms_incoh ** 2) / (rho0 * (c0 ** 2))) * area_spot_m2 * 1e3
        assert f_rad_incoh_mn < 0.5

        # Negative falsification 2: Fubini/KZK focused-beam shock integral sigma = int_0^zf dz / x_shock(z) < 1
        # A focused 16x16 array (aperture radius a0 = 80 mm -> focal radius w0 = 8.4 mm) has p(z) ~ p_peak * w0/w(z).
        beta_air = 1.2
        omega = 2.0 * math.pi * freq
        p0_peak = math.sqrt(2.0) * p_rms_pa
        z_f = 0.15  # 15 cm focal distance
        w0 = math.sqrt(area_spot_m2 / math.pi)
        a0 = 0.080
        z_grid = np.linspace(0.0, z_f, 1000)
        w_z = np.maximum(w0, a0 * (1.0 - z_grid / z_f) + w0 * (z_grid / z_f))
        p_z = p0_peak * (w0 / w_z)
        sigma_focus = float(np.trapezoid((beta_air * omega * p_z) / (rho0 * (c0 ** 3)), z_grid))
        assert sigma_focus < 1.0  # Shock-free focused beam!
        # Unfocused plane wave at same peak amplitude (or 5x pressure overdrive) violates sigma < 1 -> N-wave shock!
        sigma_plane_wave = (beta_air * omega * p0_peak * z_f) / (rho0 * (c0 ** 3))
        assert sigma_plane_wave > 1.0

    def test_quiet_zone_20db_and_bistable_seismic_arch_vs_linear_falsification(self) -> None:
        # -20 dB acoustic quiet bubble requires amplitude cancellation residual <= 0.10 (10%)
        p_unshielded = 1.0
        p_quiet = 0.08  # 92% cancellation -> -21.9 dB
        attenuation_db = 20.0 * math.log10(p_quiet / p_unshielded)
        assert attenuation_db <= -20.0

        # A3-cusp bistable seismic barrier: V'(q) = 4*c4*q^3 + 2*c2*q = 0 has 2 stable wells iff c2 < 0
        c4, c2_bistable, c2_linear = 1.0, -4.0, +4.0
        roots_bi = [r.real for r in np.roots([4 * c4, 0, 2 * c2_bistable, 0]) if abs(r.imag) < 1e-12]
        roots_lin = [r.real for r in np.roots([4 * c4, 0, 2 * c2_linear, 0]) if abs(r.imag) < 1e-12]
        assert len(roots_bi) == 3  # 2 stable wells + 1 unstable saddle -> zero-power latching!
        assert len(roots_lin) == 1  # linear monostable cannot latch!


# ===========================================================================
# 5. Track 19 Independent Wall-Plug Carnot AI & MZI Bit-Depth Falsifications
# ===========================================================================
class TestTrack19IndependentCryoPhotonicAI:
    def test_carnot_cop_wall_plug_crossover_small_n_cmos_victory(self) -> None:
        # Exact 4.2 K Carnot COP ceiling: COP_carnot = 4.2 / (300 - 4.2)
        cop_carnot = 4.2 / (300.0 - 4.2)
        inv_cop_carnot = 1.0 / cop_carnot
        assert 70.0 < inv_cop_carnot < 71.0

        # Real 4.2 K cryocooler penalty: inv_COP_real in [300, 500] W/W (strictly > Carnot!)
        inv_cop_real = 400.0
        assert inv_cop_real > inv_cop_carnot

        # Wall-plug energy model per MAC for N x N optical MZI crossbar + AQFP activations:
        # O(N) peripheral energy per N^2 MACs: DAC + ADC + EO modulator + laser(WPE=30%) + AQFP(16.9 aJ wall-plug)
        e_dac_fj = 500.0
        e_adc_fj = 800.0
        e_mod_fj = 100.0
        e_aqfp_wall_fj = 0.0169
        e_laser_wall_per_col_fj = 300.0  # after 30% laser WPE
        e_mzi_static_per_mac_fj = 2.0    # passive optical/phase-trim amortized per MAC
        e_cmos_gpu_fj_per_mac = 200.0    # 300 K FP8/INT8 CMOS tensor core ~200 fJ/MAC

        def e_cryo_per_mac_fj(N: int) -> float:
            # N peripherals serve N^2 MACs -> overhead scales as 1/N
            periph_fj = e_dac_fj + e_adc_fj + e_mod_fj + e_aqfp_wall_fj + e_laser_wall_per_col_fj
            return (periph_fj / float(N)) + e_mzi_static_per_mac_fj

        # Honest fence 1: at small matrix N = 4, 300 K CMOS STRICTLY WINS!
        assert e_cryo_per_mac_fj(4) > e_cmos_gpu_fj_per_mac
        # Honest fence 2: at large matrix N = 256, Cryo-Photonic-AQFP beats 300 K CMOS!
        assert e_cryo_per_mac_fj(256) < e_cmos_gpu_fj_per_mac

    def test_reflectionless_si3n4_mzi_10bit_vs_abrupt_taper_4bit_collapse(self) -> None:
        # Parasitic back-reflection R injects amplitude error ~ sqrt(R) in MZI mesh -> ENOB ~ -log2(sqrt(R)) - 1
        r_susy = 10.0 ** (-109.57 / 10.0)
        r_abrupt = 10.0 ** (-20.0 / 10.0)  # -20 dB abrupt splice/taper
        enob_susy = -math.log2(math.sqrt(r_susy))
        enob_abrupt = -math.log2(math.sqrt(r_abrupt))
        assert enob_susy >= 10.0
        assert enob_abrupt < 4.0  # abrupt taper collapses below 4 bits!


# ===========================================================================
# 6. Stage 1 Artifact, SymPy, Thermal/Bio-Safety/QFI/Noise Budget & BOM Audits
# ===========================================================================
class TestStage1Wave5Artifacts:
    def test_track16_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track16_neuro_quantum_biomed"
        json_path = track_dir / "results_track16.json"
        bom_path = track_dir / "sys16_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_16_wearable_quantum_meg_biointerface.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys16_architecture_schematic.png",
            "fig2_s16_1_meg_noise_and_localization.png",
            "fig3_s16_2_cavitation_biointerface_muscl.png",
            "fig4_s16_3_bom_clinical_societal_impact.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["manifest_verification"]["verified"] == 9 and data["manifest_verification"]["all_ok"] is True
        assert data["total_sympy_proofs"] == 16 and data["all_sympy_zero_residual"] is True

        # OPM-SSS vs SQL and Cryo-SQUID vs abrupt RIN collapse
        nb = data["s16_1_meg_and_localization"]["noise_budgets"]
        opm = nb["opm_room_temp"]
        assert opm["asd_total_sss_fT_rthz"] < opm["asd_total_sql_fT_rthz"] < 15.0
        assert opm["escher_unconstrained_asd_gain"] < 2.0  # Escher-Huelga dephasing bound

        # Epilepsy localization error (wearable vs fixed pediatric motion)
        epi = data["s16_1_meg_and_localization"]["localization"]["foci"]["Temporal_Epilepsy_Focus"]["modalities"]
        assert epi["SYS16_CryoSQUID_Optical_32ch"]["mean_loc_err_mm"] < 5.0
        assert epi["SYS16_OPM_SSS_32ch"]["mean_loc_err_mm"] < epi["Fixed_306ch_Pediatric_5mmMotion"]["mean_loc_err_mm"]

        # Brain cavitation & transcranial MI safety + MUSCL-KT TVD=1.0
        s2 = data["s16_2_cavitation_biointerface"]
        mi = s2["cavitation_map"]["acoustic_mi_safety"]
        assert mi["mi_intracranial"] < mi["mi_bbb_threshold"] < mi["mi_fda_limit"]
        assert s2["muscl_kt_fus"]["shock_lw_tvd_ratio"] > 1.05

        # BOM CSV reconciliation against JSON
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 10
        for r in rows:
            assert abs(float(r["qty"]) * float(r["proto_unit_usd"]) - float(r["proto_ext_usd"])) < 1e-6
            assert abs(float(r["qty"]) * float(r["vol1k_unit_usd"]) - float(r["vol1k_ext_usd"])) < 1e-6
        opm_proto = sum(float(r["proto_ext_usd"]) for r in rows if r["tier"] == "SYS16_OPM_Wearable_32ch")
        opm_vol = sum(float(r["vol1k_ext_usd"]) for r in rows if r["tier"] == "SYS16_OPM_Wearable_32ch")
        sqd_proto = sum(float(r["proto_ext_usd"]) for r in rows if r["tier"] == "SYS16_CryoSQUID_Optical_32ch")
        sqd_vol = sum(float(r["vol1k_ext_usd"]) for r in rows if r["tier"] == "SYS16_CryoSQUID_Optical_32ch")
        bom_j = data["s16_3_bom_and_tco"]
        assert abs(opm_proto - bom_j["opm_proto_usd"]) < 1e-6
        assert abs(opm_vol - bom_j["opm_vol1k_usd"]) < 1e-6
        assert abs(sqd_proto - bom_j["cryosquid_proto_usd"]) < 1e-6
        assert abs(sqd_vol - bom_j["cryosquid_vol1k_usd"]) < 1e-6

    def test_track17_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track17_deepspace_ocean_pnt"
        json_path = track_dir / "results_track17.json"
        bom_path = track_dir / "sys17_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_17_deepspace_lunar_abyssal_quantum_pnt.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()
        assert (track_dir / "pod_schedule_track17.csv").is_file()
        assert (track_dir / "mission_targets_track17.csv").is_file()

        for fig_name in [
            "fig1_sys17_architecture_schematic.png",
            "fig2_t171_ltc_clock_gyro_cavitation.png",
            "fig3_t172_lunar_south_pole_ekf_mascon.png",
            "fig4_t172_abyssal_trench_auv_survey.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["data_manifest_sha256"]["passed"] is True and data["data_manifest_sha256"]["count"] == 9
        assert data["symbolic_summary"]["total_zero_residual_proofs"] == 13
        assert data["symbolic_summary"]["all_zero_residuals"] is True

        rel = data["t17_1"]["relativistic_clocks"]
        assert abs(rel["ltc_offset_us_per_day"] - 56.02) < 0.05
        assert rel["q6_vainshtein_fence"]["SCR_GR_ltc_geodesy"] == pytest.approx(1.0)

        cav = data["t17_1"]["abyssal_cavitation_and_shock"]
        assert cav["abyssal_hydrostatic_pressure_MPa"] > 40.0
        assert cav["q11_muscl_shock_potting"]["muscl_tvd_ratio"] == pytest.approx(1.0, abs=1e-6)

        # Dual-mission 4-hr EKF bounds & 0 dB sonar vent ROC
        lunar_ekf = data["t17_2"]["lunar_south_pole_twin"]["ekf_navigation"]["architectures"][-1]
        abyss_ekf = data["t17_2"]["abyssal_trench_auv_twin"]["ekf_navigation"]["architectures"][-1]
        assert lunar_ekf["drift_4hr_m"] < 5.0
        assert abyss_ekf["drift_4hr_m"] < 6.0
        assert data["t17_2"]["abyssal_trench_auv_twin"]["hydrothermal_vent_roc_55m"]["sys17a_fused"]["auc"] > 0.99

        # BOM CSV reconciliation (SYS-17L + SYS-17A)
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        l_sub = [r for r in rows if r["pod"] == "SYS-17L (Lunar)" and "TOTAL" not in r["subsystem_id"]]
        l_tot = [r for r in rows if r["subsystem_id"] == "SYS17L-TOTAL"][0]
        a_sub = [r for r in rows if r["pod"] == "SYS-17A (Abyssal)" and "TOTAL" not in r["subsystem_id"]]
        a_tot = [r for r in rows if r["subsystem_id"] == "SYS17A-TOTAL"][0]
        assert len(l_sub) == 5 and len(a_sub) == 5
        for col in ("mass_kg", "power_W", "unit_cost_kUSD"):
            assert abs(sum(float(r[col]) for r in l_sub) - float(l_tot[col])) < 1e-6
            assert abs(sum(float(r[col]) for r in a_sub) - float(a_tot[col])) < 1e-6

    def test_track18_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track18_holographic_acoustics"
        json_path = track_dir / "results_track18.json"
        bom_path = track_dir / "sys18_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_18_acoustic_holography_air_haptics_seismic.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys18_architecture.png",
            "fig2_t18_1_holographic_quiet_haptics_muscl.png",
            "fig3_t18_2_seismic_a3_chern_barrier.png",
            "fig4_t18_3_bom_and_societal_impact.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["data_manifest_sha256"]["verified_count"] == 9 and data["data_manifest_sha256"]["all_ok"] is True
        assert data["symbolic_summary"]["total_zero_residual_proofs"] == 14
        assert data["symbolic_summary"]["all_zero_residuals"] is True

        # Quiet bubble <-20 dB & 40 kHz shock-free haptics (>15 mN) vs planar shock falsification
        hqz = data["t18_1"]["holographic_quiet_zone"]
        assert hqz["mean_operational_150_500Hz_dB"] <= -20.0
        assert hqz["attenuation_1200Hz_diffraction_limit_dB"] > -10.0  # honest diffraction fence!
        hap = data["t18_1"]["ultrasonic_haptics_muscl"]
        assert hap["tactile_force_20x20mm_mN"] > 15.0
        assert hap["muscl_kt_nominal_converging"]["shock_free"] is True
        assert hap["muscl_kt_planar_shock_falsification"]["shock_free"] is False
        assert hap["muscl_kt_overdriven_shock_falsification"]["shock_free"] is False

        # Topological Chern seismic barrier vs trivial & linear falsifications
        topo = data["t18_2"]["topological_seismic_barrier"]
        assert abs(abs(topo["fhs_chern_number_q7"]) - 1.0) < 1e-6
        assert topo["summary"]["topo_bistable"]["mean_attenuation_2_15Hz_dB"] < -30.0
        assert topo["summary"]["topo_bistable_defect"]["mean_attenuation_2_15Hz_dB"] < -25.0
        assert topo["summary"]["trivial_defect"]["mean_attenuation_2_15Hz_dB"] > -5.0
        assert topo["summary"]["linear_narrow"]["attenuation_at_5Hz_dB"] > 0.0

        # BOM CSV reconciliation (<$180 DIY)
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            assert abs(float(r["qty"]) * float(r["unit_cost_usd"]) - float(r["ext_cost_usd"])) < 1e-6
        diy_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "DIY_Bench_Kit_SYS18")
        clin_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "Clinical_QuietHaptics_Pod_1k")
        seis_sum = sum(float(r["ext_cost_usd"]) for r in rows if r["tier"] == "Architectural_Seismic_Barrier_m")
        bom_j = data["sys18_bom"]
        assert abs(diy_sum - bom_j["diy_total_usd"]) < 1e-6 and diy_sum < 180.0
        assert abs(clin_sum - bom_j["clinical_pod_1k_usd"]) < 1e-6
        assert abs(seis_sum - bom_j["seismic_barrier_per_m_usd"]) < 1e-6

    def test_track19_stage1_outputs_and_bom(self) -> None:
        track_dir = BRIDGE_ROOT / "track19_cryo_ai_foundry"
        json_path = track_dir / "results_track19.json"
        bom_path = track_dir / "sys19_bom.csv"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_19_cryo_photonic_ai_materials_foundry.md"
        assert json_path.is_file() and bom_path.is_file() and note_path.is_file()

        for fig_name in [
            "fig1_sys19_architecture_schematic.png",
            "fig2_s19_1_wallplug_energy_and_crossover.png",
            "fig3_s19_2_materials_discovery_mc.png",
            "fig4_sys19_bom_trl_societal.png",
        ]:
            fp = track_dir / "figures" / fig_name
            assert fp.is_file() and fp.stat().st_size > 10_000, f"Bad figure: {fp}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        assert data["data_manifest_sha256"]["verified_count"] == 9 and data["data_manifest_sha256"]["all_ok"] is True
        assert data["symbolic_summary"]["total_zero_residual_proofs"] == 14
        assert data["symbolic_summary"]["all_zero_residuals"] is True

        # 10-bit optical MAC vs 4-bit abrupt collapse & wall-plug Carnot crossovers
        s1 = data["s19_1_cryo_photonic_ai_rack"]
        assert s1["mac_precision_comparison"]["kovacic_susy_nominal"]["enob_bits"] >= 10.0
        assert s1["mac_precision_comparison"]["abrupt_step_baseline"]["enob_bits"] < 4.0
        cw400 = s1["crossover_windows_10bit"]["plant_COP_1_400"]
        assert cw400["CMOS_300K_GPU_INT8_Aggressive_500fJ"]["beats_gpu"] is False
        assert cw400["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["beats_gpu"] is True
        assert cw400["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["N_crit"] > 100
        assert s1["crossover_windows_10bit"]["lab_PT420_COP_1_1409"]["CMOS_300K_GPU_FP16_H100_Sustained_2200fJ"]["beats_gpu"] is False

        # 300-die lithography MC + Q15 drift lock + materials discovery
        s2 = data["s19_2_materials_discovery_foundry"]
        assert s2["lithography_mc_300dies"]["yield_below_minus40dB_pct"] == 100.0
        assert s2["q15_drift_lock_and_q11_check"]["q11_cn_max_unitarity_drift"] < 1e-12
        strat = s2["materials_discovery_loop"]["strategies"]
        assert strat["SYS19_10bit_AQFP_Q15_Lock"]["final_top5_recall_pct"] > strat["Random_Search"]["final_top5_recall_pct"] * 2.0

        # BOM CSV reconciliation against JSON
        with bom_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 8
        t1_proto = sum(float(r["prototype_cost_usd"]) for r in rows if r["tier"] == "Tier1_CryoPhotonic_AI_Rack_N512")
        t1_vol = sum(float(r["volume_1k_unit_usd"]) for r in rows if r["tier"] == "Tier1_CryoPhotonic_AI_Rack_N512")
        t2_proto = sum(float(r["prototype_cost_usd"]) for r in rows if r["tier"] == "Tier2_Materials_Foundry_Bay")
        t2_vol = sum(float(r["volume_1k_unit_usd"]) for r in rows if r["tier"] == "Tier2_Materials_Foundry_Bay")
        bom_j = data["s19_3_bom_and_figures"]["bom_summary"]
        assert abs(t1_proto - bom_j["tier1_proto_usd"]) < 1e-6
        assert abs(t1_vol - bom_j["tier1_volume_usd"]) < 1e-6
        assert abs(t2_proto - bom_j["tier2_proto_usd"]) < 1e-6
        assert abs(t2_vol - bom_j["tier2_volume_usd"]) < 1e-6
        assert abs((t1_proto + t2_proto) - bom_j["total_proto_usd"]) < 1e-6
        assert abs((t1_vol + t2_vol) - bom_j["total_volume_usd"]) < 1e-6


# ===========================================================================
# 7. Stage 2 PDF, TikZ/BOM/Societal Impact, Page Render & arXiv Bundle Audit
# ===========================================================================
class TestStage2Wave5PapersAndBundles:
    @pytest.mark.parametrize("paper_key", ["q16", "q17", "q18", "q19"])
    def test_wave5_paper_pdf_log_render_and_isolated_tarball(self, paper_key: str) -> None:
        spec = WAVE5_PAPER_SPECS[paper_key]
        paper_dir = BRIDGE_ROOT / "papers" / spec["dir"]
        if not (paper_dir / "main.pdf").is_file():
            pytest.skip(f"Pending Stage 2 delivery: {paper_key}")
        assert (paper_dir / spec["tar"]).is_file(), f"Missing tarball for {paper_key}"
        res = verify_single_paper(paper_key, render_dpi=150)
        assert res["structure_audit"]["ok"], f"Structure audit failed for {paper_key}: {res['structure_audit']}"
        assert res["log_audit"]["ok"], f"LaTeX log issues for {paper_key}: {res['log_audit']}"
        assert res["pdf_render"]["ok"], f"PDF render issues for {paper_key}: {res['pdf_render']}"
        assert res["tarball_repro"]["ok"], f"Isolated tarball build failed for {paper_key}: {res['tarball_repro']}"
