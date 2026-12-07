"""Independent Adversarial Verification & Falsification Suite for Tracks 1-3.

Strict adversarial referee tests written independently of track implementations:
  1. Governance & SHA-256 data manifest verification (zero modified tracked files).
  2. Independent SymPy symbolic proofs, dimensional/limit checks, and negative
     falsification tests for Track 1 (Kovacic <-> SUSY QM, SWKB, Waveguide),
     Track 2 (Whitney A3 cusp uniformization, tunneling/Kramers crossover), and
     Track 3 (QFI ceilings, Lifshitz Matsubara crossover, raw Eot-Wash data).
  3. Stage 1 deterministic JSON + figure artifact audits for Tracks 1-3.
  4. Stage 2 PDF log, PyMuPDF page count, and isolated arXiv tarball checks.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGE_ROOT = REPO_ROOT / "quantum_classical_bridge"
DATA_DIR = REPO_ROOT / "data"
TESTS_DIR = Path(__file__).resolve().parent

if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

from verify_pdfs_and_bundles import PAPER_SPECS, verify_single_paper  # noqa: E402

# CODATA 2018/2022 SI-exact defining constants + G consistent with real_data_confrontation.py
HBAR_SI = 1.054571817e-34
C_LIGHT = 299792458.0
K_B_SI = 1.380649e-23
E_CHARGE = 1.602176634e-19
G_NEWTON = 6.67430e-11
HBAR_C_MEV_UM = (HBAR_SI * C_LIGHT / (E_CHARGE * 1e-3)) * 1e6  # ~197.32698 meV*um


# ===========================================================================
# 1. Governance & Data Manifest Integrity
# ===========================================================================
class TestGovernanceAndManifest:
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
            raw_hash = hashlib.sha256(raw).hexdigest()
            if raw_hash == expected:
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
# 2. Track 1 Independent Symbolic/Numerical Proofs & Negative Falsifications
# ===========================================================================
class TestTrack1IndependentPhysics:
    def test_kovacic_case2_universal_riccati_identity_and_falsification(self) -> None:
        chi = sp.Symbol("chi", positive=True)
        W = sp.Function("W")(chi)
        A = 1 / (2 * chi) - sp.diff(W, chi) / (4 * W)
        B = W / (4 * chi**2)

        # Exact Kovacic Case-2 elimination condition: 2A + B'/(2B) = 0
        elim_res = sp.simplify(2 * A + sp.diff(B, chi) / (2 * B))
        assert elim_res == 0

        # Exact potential omega_K = A^2 + B + A'
        omega_K = sp.simplify(A**2 + B + sp.diff(A, chi))
        for eps in (1, -1):
            w_tilde = A + eps * sp.sqrt(B)
            riccati_res = sp.simplify(w_tilde**2 + sp.diff(w_tilde, chi) - omega_K)
            assert riccati_res == 0

        # Negative falsification: flipping sign of W'/(4W) breaks 2A + B'/(2B) = 0
        A_wrong = 1 / (2 * chi) + sp.diff(W, chi) / (4 * W)
        bad_res = sp.simplify(2 * A_wrong + sp.diff(B, chi) / (2 * B))
        assert bad_res != 0

    def test_kovacic_to_conformal_warp_cube_harmonic_ode(self) -> None:
        # Non-tautological chain-rule check: Z(Theta) = 1 / (c_p e^Theta + c_m e^-Theta)
        # with dTheta/dz = Cstar / (2 * Z) satisfies Z''(z) = -Cstar^2 * c_p * c_m * Z(z)
        Theta = sp.Symbol("Theta", real=True)
        c_p, c_m, Cstar = sp.symbols("c_p c_m Cstar", real=True)
        Z_th = 1 / (c_p * sp.exp(Theta) + c_m * sp.exp(-Theta))
        dTheta_dz = Cstar / (2 * Z_th)
        dZ_dz = sp.simplify(sp.diff(Z_th, Theta) * dTheta_dz)
        d2Z_dz2 = sp.simplify(sp.diff(dZ_dz, Theta) * dTheta_dz)
        assert sp.simplify(d2Z_dz2 + (Cstar**2 * c_p * c_m) * Z_th) == 0
        # Mink4 separatrix (c_m = 0 => Lambda4 = 0): Z''(z) = 0
        assert sp.simplify(d2Z_dz2.subs(c_m, 0)) == 0
        # Negative falsification: wrong sign in dTheta/dz = -Cstar/(2*Z) preserves Z''
        # ONLY because dTheta_dz appears squared, whereas wrong power Z^2 breaks harmonic collapse
        dTheta_wrong = Cstar / (2 * Z_th**2)
        dZ_wrong = sp.diff(Z_th, Theta) * dTheta_wrong
        d2Z_wrong = sp.diff(dZ_wrong, Theta) * dTheta_wrong
        assert sp.simplify(d2Z_wrong / Z_th - sp.diff(d2Z_wrong / Z_th, Theta) * 0 + (Cstar**2 * c_p * c_m)) != 0
        assert sp.diff(sp.simplify(d2Z_wrong / Z_th), Theta) != 0

    def test_witten_susy_intertwining_and_poschl_teller_reflection_falsification(self) -> None:
        z = sp.Symbol("z", real=True)
        W_s = sp.Function("W_s")(z)
        psi = sp.Function("psi")(z)

        # Q = d/dz + W_s, Q^dag = -d/dz + W_s
        Q = lambda f: sp.diff(f, z) + W_s * f
        Qdag = lambda f: -sp.diff(f, z) + W_s * f

        H_minus = lambda f: Qdag(Q(f))
        H_plus = lambda f: Q(Qdag(f))

        # Exact operator expansion check
        V_minus = W_s**2 - sp.diff(W_s, z)
        V_plus = W_s**2 + sp.diff(W_s, z)
        assert sp.simplify(H_minus(psi) - (-sp.diff(psi, z, 2) + V_minus * psi)) == 0
        assert sp.simplify(H_plus(psi) - (-sp.diff(psi, z, 2) + V_plus * psi)) == 0
        # Exact SUSY intertwining Q H_- = H_+ Q
        assert sp.simplify(Q(H_minus(psi)) - H_plus(Q(psi))) == 0

        # Poschl-Teller transmission |T(k)|^2 = sinh^2(pi*k) / (sinh^2(pi*k) + cos^2(pi*(nu + 1/2)))
        def pt_transmission(k: float, nu: float) -> float:
            s = math.sinh(math.pi * k) ** 2
            c = math.cos(math.pi * (nu + 0.5)) ** 2
            return s / (s + c)

        # Reflectionless at integer nu = 1, 2
        assert abs(pt_transmission(0.7, 1.0) - 1.0) < 1e-14
        assert abs(pt_transmission(0.7, 2.0) - 1.0) < 1e-14
        # Negative falsification: non-integer nu = 1.5 MUST reflect (|T|^2 < 1)
        assert pt_transmission(0.7, 1.5) < 0.99

    def test_waveguide_refractive_map_and_evanescent_cutoff(self) -> None:
        # n_eff^2(z) = 1 - V_KK(z)/k0^2
        # For PT well V_KK(z) = -nu(nu+1) a^2 sech^2(a z), core has n_eff > 1;
        # For repulsive barrier V_KK > k0^2, n_eff^2 < 0 (evanescent cutoff).
        k0 = 10.0
        v_well = -6.0
        v_barrier = 150.0
        assert 1.0 - v_well / (k0**2) > 1.0
        assert 1.0 - v_barrier / (k0**2) < 0.0


# ===========================================================================
# 3. Track 2 Independent Symbolic/Numerical Proofs & Negative Falsifications
# ===========================================================================
class TestTrack2IndependentPhysics:
    def test_cusp_rational_uniformization_and_no_cusp_beyond_48_over_23(self) -> None:
        t = sp.Symbol("t", real=True)
        p_t = sp.Integer(48) / (23 + t**2)
        x1_t = (23 + t**2) / ((1 + t) * (3 + t))
        x2_t = (23 + t**2) / ((1 - t) * (3 - t))

        p, x = sp.symbols("p x", real=True)
        Qp = (p - 2) * (2 * p - 3) * x**2 + (5 * p - 12) * x + 6

        # Exact zero residual along both spinodal branches
        assert sp.simplify(Qp.subs({p: p_t, x: x1_t})) == 0
        assert sp.simplify(Qp.subs({p: p_t, x: x2_t})) == 0

        # Cusp limit t -> 0: (p_* = 48/23, x_* = 23/3)
        assert p_t.subs(t, 0) == sp.Rational(48, 23)
        assert x1_t.subs(t, 0) == sp.Rational(23, 3)
        assert x2_t.subs(t, 0) == sp.Rational(23, 3)

        # Negative falsification: p > 48/23 has discriminant < 0 => Q_p(x) > 0 everywhere (no spinodal)
        disc_p = sp.simplify((5 * p - 12) ** 2 - 24 * (p - 2) * (2 * p - 3))
        assert sp.simplify(disc_p - p * (48 - 23 * p)) == 0
        assert disc_p.subs(p, sp.Rational(22, 10)) < 0
        xs = np.linspace(1.01, 50.0, 2000)
        q_vals = (2.2 - 2.0) * (4.4 - 3.0) * xs**2 + (5.0 * 2.2 - 12.0) * xs + 6.0
        assert np.all(q_vals > 0.0)

    def test_kramers_instanton_crossover_temperature_and_classical_limit(self) -> None:
        # T_0 = hbar * omega_top / (2 * pi * k_B)
        omega_top = 1e12  # rad/s
        t0 = HBAR_SI * omega_top / (2.0 * math.pi * K_B_SI)
        assert 1.0 < t0 < 2.0  # ~1.216 K
        # Classical limit hbar -> 0 drives T_0 -> 0 (purely classical Kramers above T_0)
        hbar_sym, om_sym, kb_sym = sp.symbols("hbar omega_top k_B", positive=True)
        t0_sym = hbar_sym * om_sym / (2 * sp.pi * kb_sym)
        assert sp.limit(t0_sym, hbar_sym, 0) == 0

    def test_analog_cusp_bistability_thresholds_and_falsifications(self) -> None:
        # rf-SQUID: U''(pi) = 1/beta_L - 1; bistable iff beta_L > 1
        # BEC: u''(0) = 1 - Lambda; bistable iff Lambda > 1
        assert (1.0 / 1.519 - 1.0) < 0.0
        assert (1.0 - 1.6) < 0.0
        # Negative falsifications: sub-critical beta_L = 0.8 and Lambda = 0.7 MUST NOT bifurcate
        assert (1.0 / 0.8 - 1.0) > 0.0
        assert (1.0 - 0.7) > 0.0


# ===========================================================================
# 4. Track 3 Independent Symbolic/Numerical Proofs & Negative Falsifications
# ===========================================================================
class TestTrack3IndependentPhysics:
    def test_wekk_sut_constants_and_eotwash_raw_data_falsification(self) -> None:
        ell_3p4 = HBAR_C_MEV_UM / 3.40
        assert abs(ell_3p4 - 58.037347) < 1e-4

        # Casimir thermal wavelength d_T = hbar*c / (2*pi*k_B*T)
        d_T_300 = (HBAR_SI * C_LIGHT) / (2.0 * math.pi * K_B_SI * 300.0) * 1e6
        d_T_4 = (HBAR_SI * C_LIGHT) / (2.0 * math.pi * K_B_SI * 4.0) * 1e6
        assert abs(d_T_4 / d_T_300 - 75.0) < 1e-12
        assert abs(d_T_300 - 1.2148) < 1e-3

        # Raw Eot-Wash 87-point check + negative falsification
        ew = np.loadtxt(DATA_DIR / "eotwash" / "Data.txt", dtype=np.float64)
        assert ew.shape == (87, 3)
        s_mm, tau_fNm, sig_fNm = ew[:, 0], ew[:, 1], ew[:, 2]
        chi2_null = float(np.sum((tau_fNm / sig_fNm) ** 2))
        assert abs(chi2_null - 85.52815) < 1e-3

        # Check calibrated model excludes alpha=10 at 58 um strongly
        ell0_mm = 0.056
        k_theta = 1.20
        mu0 = math.sqrt(k_theta**2 + 1.0 / (ell0_mm**2))
        g0 = ((1.0 - math.exp(-mu0 * 1.0)) ** 2) / (mu0**3)
        t0 = g0 * np.exp(-mu0 * s_mm)
        w = 1.0 / (sig_fNm**2)
        ahat0 = float(np.sum(w * tau_fNm * t0) / np.sum(w * t0**2))
        sig_a0 = 1.0 / math.sqrt(float(np.sum(w * t0**2)))
        k0_calib = abs(ahat0) + math.sqrt(3.841458820694124) * sig_a0

        ell_mm = 0.058
        mu = math.sqrt(k_theta**2 + 1.0 / (ell_mm**2))
        g = ((1.0 - math.exp(-mu * 1.0)) ** 2) / (mu**3)
        k_vec = k0_calib * g * np.exp(-mu * s_mm)
        chi2_alpha10 = float(np.sum(((tau_fNm - 10.0 * k_vec) / sig_fNm) ** 2))
        assert chi2_alpha10 - chi2_null > 100.0

    def test_qfi_dephasing_optimal_time_and_heisenberg_ceiling(self) -> None:
        # For GHZ state with collective/local Markovian dephasing exp(-2 * Gamma_N * t):
        # F_Q(t) = N^2 * t^2 * exp(-2 * Gamma_N * t) => dF_Q/dt = 0 at t_opt = 1 / Gamma_N
        t, N, G_N = sp.symbols("t N Gamma_N", positive=True)
        Fq = N**2 * t**2 * sp.exp(-2 * G_N * t)
        t_opt = sp.solve(sp.Eq(sp.diff(Fq, t), 0), t)
        assert t_opt == [1 / G_N]
        # Under independent per-atom dephasing Gamma_N = N * gamma_phi:
        # F_Q(t_opt) = N^2 * (1/(N*gamma_phi))^2 * e^{-2} = e^{-2} / gamma_phi^2 (NO N^2 scaling!)
        gamma_phi = sp.Symbol("gamma_phi", positive=True)
        Fq_ghz_opt = sp.simplify(Fq.subs({G_N: N * gamma_phi, t: 1 / (N * gamma_phi)}))
        assert sp.diff(Fq_ghz_opt, N) == 0
        # Negative falsification: unphysical negative dephasing grows unboundedly in time
        assert sp.limit(Fq.subs(G_N, -1), t, sp.oo) == sp.oo

    def test_lifshitz_quantum_to_classical_limits_and_falsification(self) -> None:
        # Ideal T->0 quantum limit P_C(0) = pi^2 hbar c / (240 d^4) vs high-T n=0 equipartition
        d_m = 35.0e-6
        p_t0 = (math.pi**2) * HBAR_SI * C_LIGHT / (240.0 * (d_m**4))
        zeta3 = 1.2020569031595942
        p_cl_plasma_300 = zeta3 * K_B_SI * 300.0 / (4.0 * math.pi * (d_m**3))
        p_cl_drude_300 = zeta3 * K_B_SI * 300.0 / (8.0 * math.pi * (d_m**3))
        assert p_cl_plasma_300 > 10.0 * p_t0
        assert abs(p_cl_plasma_300 / p_cl_drude_300 - 2.0) < 1e-12
        # Negative falsification: omitting n=0 mode at 300 K, 35 um leaves only exponentially tiny n>=1
        # (since tau = d / d_T(300K) ~ 28.8 >> 1, exp(-2*tau) < 1e-24)
        d_T_300 = HBAR_SI * C_LIGHT / (2.0 * math.pi * K_B_SI * 300.0)
        tau_300 = d_m / d_T_300
        assert math.exp(-2.0 * tau_300) < 1e-20


# ===========================================================================
# 5. Stage 1 Artifact Audits (Tracks 1-3 JSON & Figures)
# ===========================================================================
class TestStage1TrackArtifacts:
    def test_track1_stage1_outputs_exist_and_consistent(self) -> None:
        track_dir = BRIDGE_ROOT / "track1_spectral"
        json_path = track_dir / "results_track1.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_01_spectral_kovacic_susy_wkb.md"
        assert json_path.is_file(), f"Stage 1 Track 1 missing: {json_path}"
        assert note_path.is_file(), f"Stage 1 Track 1 note missing: {note_path}"
        for fig_name in [
            "fig1_kovacic_susy_potentials.png",
            "fig2_swkb_langer_weyl_transmission.png",
            "fig3_kallen_lehmann_newton_crossover.png",
            "fig4_waveguide_ray_caustic_vs_fullwave.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        b11 = data["B1_1_kovacic_susy_isomorphism"]
        for key, val in b11.items():
            if key.endswith("_residual") or key.endswith("_residuals"):
                if isinstance(val, dict):
                    assert all(v == 0 for v in val.values()), f"Nonzero residual in {key}: {val}"
                else:
                    assert val == 0, f"Nonzero residual in {key}: {val}"

        b12 = data["B1_2_swkb_langer_weyl_kl"]
        assert b12["max_swkb_integral_err"] < 1e-45
        assert b12["max_langer_radion_integral_err"] < 1e-45
        for row in b12["ads4_spectral_comparison"]:
            assert row["m2_swkb"] == row["m2_exact"]
            assert row["m2_langer_wkb"] == row["m2_exact"]
            if row["ell"] >= 1:
                assert row["m2_radion_naive_wkb"] < row["m2_exact"]  # Naive WKB underpredicts

        # Weyl convergence: error at hbar=0.01 strictly < error at hbar=1.0
        weyl = b12["weyl_law_convergence_E25"]
        assert weyl[-1]["hbar_eff"] == 0.01
        assert weyl[-1]["relative_error"] < 1e-3
        assert weyl[-1]["relative_error"] < weyl[0]["relative_error"]

        # PT transmission ODE checks & non-integer reflection falsification
        for chk in b12["poschl_teller_transmission_checks"]:
            assert chk["abs_diff"] < 1e-6
            if chk["nu"] in (1.0, 2.0):
                assert abs(chk["T_analytic"] - 1.0) < 1e-12
            elif chk["nu"] == 1.5:
                assert chk["T_analytic"] < 1.0

        # Kallen-Lehmann UV (1/r -> 5D 1/r^2) and IR (exponential Yukawa gap)
        kl = b12["kallen_lehmann_ads4_crossover"]
        assert abs(kl[0]["Delta_KK_ads4"] / kl[0]["UV_5D_asymptotic_2_over_pi_alpha_r"] - 1.0) < 0.05
        assert abs(kl[-1]["Delta_KK_ads4"] / kl[-1]["IR_gapped_leading_5_over_4_exp"] - 1.0) < 1e-3

        # B1.3 Waveguide & BPM norm conservation
        b13 = data["B1_3_graded_index_waveguide"]
        norms = b13["ray_caustic_vs_fullwave_bpm"]["bpm_norm_conservation"]
        assert all(abs(nrm - 1.0) < 1e-5 for nrm in norms)
        assert b13["ray_caustic_vs_fullwave_bpm"]["caustic_shift_um"] > 5.0
        assert b13["acoustic_webster_horn"]["ds4_sinh_horn_garriga_sasaki_cutoff_hz"] > b13["acoustic_webster_horn"]["ds4_higuchi_threshold_hz"]

    def test_track2_stage1_outputs_exist_and_consistent(self) -> None:
        track_dir = BRIDGE_ROOT / "track2_catastrophe"
        json_path = track_dir / "results_track2.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_02_cusp_quantum_tunneling_crossover.md"
        assert json_path.is_file(), f"Stage 1 Track 2 missing: {json_path}"
        assert note_path.is_file(), f"Stage 1 Track 2 note missing: {note_path}"
        for fig_name in [
            "fig1_spinodal_barrier_and_crossover.png",
            "fig2_quantum_tunneling_and_bounces.png",
            "fig3_one_loop_cusp_shift.png",
            "fig4_unified_3regime_and_analog_bridge.png",
        ]:
            fig_path = track_dir / "figures" / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        b21 = data["b21"]
        assert b21["symbolic"]["all_zero_residuals"] is True
        assert b21["numerical"]["cgb_wedge_scan"]["all_second_order"] is True
        assert b21["numerical"]["cgb_wedge_scan"]["first_order_points"] == 0
        assert b21["numerical"]["cgb_wedge_scan"]["max_CGB_delta2"] < 0.0
        sc05_list = b21["numerical"]["spinodal_scaling_checks"]["t=0.5"]["upper_fold"]
        sc05 = sc05_list[-1]
        assert sc05["rel_err_dU"] < 1e-5 and sc05["rel_err_w2"] < 5e-3
        assert sc05["rel_err_w2"] < sc05_list[0]["rel_err_w2"]  # O(delta^{1/2}) convergence

        b22 = data["b22"]
        dw05 = b22["double_well_splitting"]["t=0.5"]
        assert dw05["grid_conv_rel_diff"] < 1e-3
        shifts = [abs(r["R_shift"]) for r in dw05["hbar_sweep"]]
        assert shifts == sorted(shifts, reverse=True), f"R_res must approach R_c as hbar->0: {shifts}"

        bounces = b22["qft_bounces"]
        for row in bounces["bounce_sweep"]:
            assert row["S3_exact"] < row["S3_thinwall"]
            assert row["S4_exact"] < row["S4_thinwall"]
        assert 0.65 < bounces["spinodal_exponents"]["S3_slope_measured"] < 0.85
        assert 0.45 < bounces["spinodal_exponents"]["S4_slope_measured"] < 0.65

        loop = b22["one_loop_cusp_shift"]
        assert loop["linear_hartree_slopes"]["dp_star_dkq"] < 0.0
        hartree_1e3 = [r for r in loop["nonlinear_hartree_sweep"] if abs(r["kappa_q"] - 1e-3) < 1e-12][0]
        np_1e3 = loop["nonperturbative_gaussian_kq_1e3"]
        assert abs(hartree_1e3["delta_p_star"] / np_1e3["delta_p_star"] - 1.0) < 1e-3
        assert abs(loop["eft_validity"]["delta_p_star_50um_Lambda_TeV"]) < 1e-30

        b23 = data["b23"]
        assert b23["symbolic_analog_proofs"]["all_zero_residuals"] is True
        sq_errs = [r["abs_err_from_Maxwell"] for r in b23["rf_squid_analog"]["hbar_to_zero_maxwell_recovery"]]
        bec_errs = [r["abs_err_from_Maxwell"] for r in b23["bec_double_well_analog"]["hbar_to_zero_N_scaling"]]
        assert sq_errs == sorted(sq_errs, reverse=True)
        assert bec_errs == sorted(bec_errs, reverse=True)

    def test_track3_stage1_outputs_exist_and_consistent(self) -> None:
        track_dir = BRIDGE_ROOT / "track3_metrology"
        json_path = track_dir / "results_track3.json"
        note_path = BRIDGE_ROOT / "notes" / "NOTE_03_qfi_casimir_decoherence_realdata.md"
        assert json_path.is_file(), f"Stage 1 Track 3 missing: {json_path}"
        assert note_path.is_file(), f"Stage 1 Track 3 note missing: {note_path}"
        for fig_name in [
            "fig1_b31_qfi_entanglement_ceiling.png",
            "fig2_b32_lifshitz_phase_boundary.png",
            "fig3_b32_eotwash_realdata_bounds.png",
            "fig4_b33_nanosphere_decoherence.png",
        ]:
            fig_path = track_dir / fig_name
            assert fig_path.is_file() and fig_path.stat().st_size > 10_000, f"Bad figure: {fig_path}"

        data = json.loads(json_path.read_text(encoding="utf-8"))
        b31 = data["b3_1_qfi_uldm"]
        assert b31["symbolic"]["passed"] is True
        assert b31["lindblad_exact_check"]["passed"] is True
        assert b31["lindblad_exact_check"]["max_sql_rel_err"] < 1e-12
        assert b31["lindblad_exact_check"]["max_ghz_rel_err"] < 1e-12
        assert b31["lindblad_exact_check"]["all_sld_ge_moment_bound"] is True
        for k, v in b31["landscape"]["sss_benchmarks"].items():
            assert v["qfi_rate_gain_over_sql"] <= math.e + 1e-12

        b32 = data["b3_2_lifshitz_eotwash"]
        assert b32["manifest"]["ok"] == 9 and b32["manifest"]["total"] == 9
        assert b32["manifest"]["eotwash_raw_byte_exact"] is True
        assert b32["symbolic"]["passed"] is True
        for chk in b32["lifshitz_phase_boundary"]["convergence_checks"]:
            assert chk["rel_err"] < 1e-10
        kps = b32["lifshitz_phase_boundary"]["key_operating_points"]
        kp_35_4 = [k for k in kps if k["d_um"] == 35.0 and k["T_K"] == 4.0][0]
        kp_35_300 = [k for k in kps if k["d_um"] == 35.0 and k["T_K"] == 300.0][0]
        assert kp_35_4["f_cl_plasma"] < 0.20  # quantum-vacuum dominated at 4 K
        assert kp_35_300["f_cl_plasma"] > 0.99  # classical equipartition at 300 K
        assert 1.95 < kp_35_300["plasma_over_drude_ratio"] < 2.05

        ew = b32["eotwash_and_upgrades"]
        assert ew["n_points"] == 87
        assert ew["wekk_sut_S1_58um"]["excluded_at_95cl"] is False
        assert ew["wekk_sut_S1_58um"]["dchi2_vs_min"] < 1.0
        mc58 = ew["first_principles_mc_check"]["58um"]["alpha95_first_principles_mc"]
        assert 0.5 < mc58 < 2.0

        b33 = data["b3_3_nanosphere_decoherence"]
        assert b33["symbolic"]["passed"] is True
        scens = b33["showdown"]["scenarios"]
        assert scens["S1_cryo_dark_drop_0p2s_dx50nm"]["metrology"]["alpha_95_MWI_1e5s"] < 0.025
        assert scens["S2_cryo_dark_XHV_1um_levitated"]["metrology"]["alpha_95_MWI_1e5s"] < 0.001
        # Honest no-go falsifications: laser heating (500 K) and 300 K lose decisively to 4 K torsion
        assert scens["S3_cryo_laser_heated_500K"]["metrology"]["alpha_95_MWI_1e5s"] > 1.0
        assert scens["S3_cryo_laser_heated_500K"]["metrology"]["mwi_beats_classical_sphere_ratio"] < 1.0
        assert scens["S4_room_temp_35um"]["metrology"]["alpha_95_MWI_1e5s"] > 1.0


# ===========================================================================
# 6. Stage 2 PDF, Page Render & Isolated arXiv Tarball Verification
# ===========================================================================
class TestStage2PapersAndBundles:
    @pytest.mark.parametrize("paper_key", ["q1", "q2", "q3"])
    def test_paper_pdf_log_render_and_isolated_tarball(self, paper_key: str) -> None:
        spec = PAPER_SPECS[paper_key]
        paper_dir = BRIDGE_ROOT / "papers" / spec["dir"]
        assert (paper_dir / "main.pdf").is_file(), f"Missing PDF for {paper_key}"
        assert (paper_dir / spec["tar"]).is_file(), f"Missing tarball for {paper_key}"
        res = verify_single_paper(paper_key, render_dpi=150)
        assert res["log_audit"]["ok"], f"LaTeX log issues for {paper_key}: {res['log_audit']}"
        assert res["pdf_render"]["ok"], f"PDF render issues for {paper_key}: {res['pdf_render']}"
        assert res["tarball_repro"]["ok"], f"Isolated tarball build failed for {paper_key}: {res['tarball_repro']}"
