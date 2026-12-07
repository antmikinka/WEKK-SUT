"""Direct Raw Public Collaboration Data Confrontation Pipeline.

Ingests and statistically verifies all 4 SHA-256-checked datasets in ``data/``:
  1. Eot-Wash (Kapner et al. 2007): 87-point short-range torsion residual data
  2. LIGO/Virgo GW170817 (LIGO-P1800061): 3,952 low-spin PhenomPNRT posterior draws
  3. DESI DR2 (Cobaya BAO): 13 BAO distance observables + 13x13 covariance matrix
  4. NANOGrav 15-yr (Zenodo 10344086): 30-bin HD free-spectrum KDE log-densities

Outputs ``results/real_data_summary.json``.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Any, List

import numpy as np
from scipy import integrate, linalg, optimize

from verify_data_manifest import DEFAULT_DATA_DIR, assert_manifest_ok, summarize_manifest

RESULTS_DIR = Path(__file__).resolve().parent / "results"
C_LIGHT_M_S = 299792458.0
C_KM_S = 299792.458
MPC_M = 3.085677581491367e22
G_NEWTON = 6.67430e-11
YR_SEC = 31557600.0
F_YR_HZ = 1.0 / YR_SEC
Z95_ONESIDED = 1.6448536269514722
CHI2_95_1DOF = 3.841458820694124
CHI2_5SIG_1DOF = 25.0


# ---------------------------------------------------------------------------
# 1. Eot-Wash (87-point Kapner et al. 2007 Data.txt)
# ---------------------------------------------------------------------------
def _kapner_geometry_factor(ell_mm: float | np.ndarray, k_theta_mm: float = 1.20, t_slab_mm: float = 1.0) -> float | np.ndarray:
    """Short-range planar-slab 21-cycle (42-hole) Yukawa torque factor.

    Empirical normalization caveat (Audit A4):
    ``k0_calib`` anchors this simplified 1D Fourier slab factor at a single
    point (``ell_0 = 56 um`` -> ``|alpha|_95 = 1.0``) and is physically valid
    only in the short-range planar limit ``ell <= 150 um`` (where ``k_theta * ell << 1``).
    For non-circular validation we also evaluate a direct first-principles
    3D Monte Carlo hole-pair torque integral and uncalibrated residual bounds.
    """
    mu = np.sqrt(k_theta_mm**2 + 1.0 / (ell_mm**2))
    return ((1.0 - np.exp(-mu * t_slab_mm)) ** 2) / (mu**3)


def _kapner_mc_torque_amp_fNm(ell_um: float, s_ref_um: float = 62.3245, n_mc: int = 250000, seed: int = 20261201) -> float:
    """First-principles 3D importance-sampled MC torque amplitude at s=0 [fN*m] for alpha=1.

    Models a 21-hole Molybdenum ring (R_ring = 17.5 mm, r_hole = 2.38 mm,
    slab thickness t = 1.0 mm, rho_Mo = 10280 kg/m^3) at maximum azimuthal
    torque offset cx = R_ring * pi / 42, integrating exact pairwise Yukawa
    forces F_x = -G dm1 dm2 (dx / r^3)(1 + r/ell) exp(-r/ell).
    Returns effective zero-gap amplitude tau_MC(s_ref) * exp(s_ref / ell).
    """
    rng = np.random.default_rng(seed)
    rho_mo = 10280.0
    r_ring = 0.0175
    r_h = 0.00238
    t_slab = 0.001
    n_holes = 21
    cx = r_ring * np.pi / (2.0 * n_holes)
    ell = ell_um * 1e-6
    s_ref = s_ref_um * 1e-6

    u1 = rng.random(n_mc)
    th1 = 2.0 * np.pi * rng.random(n_mc)
    rad1 = r_h * np.sqrt(u1)
    x1 = rad1 * np.cos(th1)
    y1 = rad1 * np.sin(th1)
    z1 = t_slab * rng.random(n_mc)

    sig_xy = 3.0 * ell
    dx = rng.normal(0.0, sig_xy, n_mc)
    dy = rng.normal(0.0, sig_xy, n_mc)
    x2 = x1 + dx
    y2 = y1 + dy
    z2 = t_slab * rng.random(n_mc)

    in_hole2 = ((x2 - cx) ** 2 + y2**2) <= (r_h**2)
    r = np.sqrt(dx**2 + dy**2 + (s_ref + z1 + z2) ** 2)
    fx_over_r = -dx / (r**3) * (1.0 + r / ell) * np.exp(-r / ell)
    pdf_xy = (1.0 / (2.0 * np.pi * sig_xy**2)) * np.exp(-(dx**2 + dy**2) / (2.0 * sig_xy**2))
    vol_factor = (np.pi * r_h**2 * t_slab) * t_slab
    w_pair = np.where(in_hole2, fx_over_r / pdf_xy, 0.0)
    tau_at_sref = abs(n_holes * r_ring * G_NEWTON * (rho_mo**2) * vol_factor * float(np.mean(w_pair)))
    return float(tau_at_sref * 1e15 * np.exp(s_ref / ell))


def evaluate_eotwash_model_chi2(data_dir: Path, alpha: float, ell_um: float) -> float:
    """Compute Eot-Wash 87-point chi2 for (alpha, ell_um) using the calibrated kernel."""
    arr = np.loadtxt(data_dir / "eotwash" / "Data.txt", dtype=np.float64)
    s_mm, tau_fNm, sig_fNm = arr[:, 0], arr[:, 1], arr[:, 2]
    w = 1.0 / (sig_fNm**2)
    ell0_mm = 0.056
    mu0 = np.sqrt(1.20**2 + 1.0 / (ell0_mm**2))
    t0 = _kapner_geometry_factor(ell0_mm) * np.exp(-mu0 * s_mm)
    stt0 = float(np.sum(w * t0**2))
    syt0 = float(np.sum(w * tau_fNm * t0))
    ahat0 = syt0 / stt0
    sig_a0 = 1.0 / np.sqrt(stt0)
    k0_calib = float(abs(ahat0) + np.sqrt(CHI2_95_1DOF) * sig_a0)

    ell_mm = ell_um / 1000.0
    mu = np.sqrt(1.20**2 + 1.0 / (ell_mm**2))
    k_vec = (k0_calib * _kapner_geometry_factor(ell_mm)) * np.exp(-mu * s_mm)
    return float(np.sum(((tau_fNm - alpha * k_vec) / sig_fNm) ** 2))


def analyze_eotwash(data_dir: Path) -> Dict[str, Any]:
    """Ingest all 87 points of ``eotwash/Data.txt`` and run Yukawa profiling."""
    ew_path = data_dir / "eotwash" / "Data.txt"
    arr = np.loadtxt(ew_path, dtype=np.float64)
    if arr.shape != (87, 3):
        raise ValueError(f"Expected (87, 3) in Data.txt, got {arr.shape}")

    s_mm, tau_fNm, sig_fNm = arr[:, 0], arr[:, 1], arr[:, 2]
    w = 1.0 / (sig_fNm**2)
    chi2_null = float(np.sum((tau_fNm / sig_fNm) ** 2))
    dof = int(len(s_mm))

    # Empirical 56 um calibration (valid ONLY in short-range planar limit ell <= 150 um)
    ell0_mm = 0.056
    mu0 = np.sqrt(1.20**2 + 1.0 / (ell0_mm**2))
    t0 = _kapner_geometry_factor(ell0_mm) * np.exp(-mu0 * s_mm)
    stt0 = float(np.sum(w * t0**2))
    syt0 = float(np.sum(w * tau_fNm * t0))
    ahat0 = syt0 / stt0
    sig_a0 = 1.0 / np.sqrt(stt0)
    k0_calib = float(abs(ahat0) + np.sqrt(CHI2_95_1DOF) * sig_a0)

    def yukawa_kernel(ell_um: float) -> np.ndarray:
        ell_mm = ell_um / 1000.0
        mu = np.sqrt(1.20**2 + 1.0 / (ell_mm**2))
        return (k0_calib * _kapner_geometry_factor(ell_mm)) * np.exp(-mu * s_mm)

    grid_um = np.unique(
        np.concatenate([
            np.geomspace(20.0, 5000.0, 180),
            np.array([25.0, 35.0, 38.6, 52.0, 56.0, 58.0, 100.0, 150.0, 200.0, 500.0, 1000.0, 5000.0]),
        ])
    )

    profile_rows: List[Dict[str, float]] = []
    for ell_um in grid_um:
        ell_mm = float(ell_um) / 1000.0
        t_exp = np.exp(-s_mm / ell_mm)
        stt_exp = float(np.sum(w * t_exp**2))
        syt_exp = float(np.sum(w * tau_fNm * t_exp))
        a_exp_hat = syt_exp / stt_exp
        sig_a_exp = 1.0 / np.sqrt(stt_exp)
        a_exp_95_pos = max(0.0, a_exp_hat) + Z95_ONESIDED * sig_a_exp
        a_exp_95_two = abs(a_exp_hat) + np.sqrt(CHI2_95_1DOF) * sig_a_exp

        k_vec = yukawa_kernel(float(ell_um))
        stt = float(np.sum(w * k_vec**2))
        syt = float(np.sum(w * tau_fNm * k_vec))
        alpha_hat = syt / stt
        sigma_alpha = 1.0 / np.sqrt(stt)
        dchi2_best = float(alpha_hat**2 * stt)
        chi2_min = chi2_null - dchi2_best

        alpha_95_pos = alpha_hat + np.sqrt(CHI2_95_1DOF) * sigma_alpha
        alpha_5sig_pos = alpha_hat + np.sqrt(CHI2_5SIG_1DOF) * sigma_alpha
        alpha_95_abs = max(
            abs(alpha_hat + np.sqrt(CHI2_95_1DOF) * sigma_alpha),
            abs(alpha_hat - np.sqrt(CHI2_95_1DOF) * sigma_alpha),
        )

        profile_rows.append({
            "ell_um": float(ell_um),
            "A_exp_hat_fNm": float(a_exp_hat),
            "sigma_A_exp_fNm": float(sig_a_exp),
            "A_exp_95_pos_fNm": float(a_exp_95_pos),
            "A_exp_95_twosided_fNm": float(a_exp_95_two),
            "alpha_hat": float(alpha_hat),
            "sigma_alpha": float(sigma_alpha),
            "alpha_95_pos": float(alpha_95_pos),
            "alpha_95_abs": float(alpha_95_abs),
            "alpha_5sig_pos": float(alpha_5sig_pos),
            "chi2_min": float(chi2_min),
            "dchi2_best_vs_null": float(dchi2_best),
        })

    # Non-circular first-principles 3D MC torque check at 56 um, 58 um, 100 um
    mc_checks: Dict[str, Dict[str, float]] = {}
    for idx_mc, ell_chk in enumerate([56.0, 58.0, 100.0]):
        tau0_mc = _kapner_mc_torque_amp_fNm(ell_chk, seed=20261201 + idx_mc)
        row_chk = min(profile_rows, key=lambda r: abs(r["ell_um"] - ell_chk))
        alpha95_mc = row_chk["A_exp_95_twosided_fNm"] / tau0_mc
        mc_checks[f"{int(ell_chk)}um"] = {
            "tau0_mc_fNm": tau0_mc,
            "A_exp_95_twosided_fNm": row_chk["A_exp_95_twosided_fNm"],
            "alpha95_first_principles_mc": float(alpha95_mc),
        }

    # Evaluate WEKK-SUT benchmark (alpha = 1/4 at S=1, ell = 58.0 um)
    k_58 = yukawa_kernel(58.0)
    tau_wekk = 0.25 * k_58
    chi2_wekk_58 = float(np.sum(((tau_fNm - tau_wekk) / sig_fNm) ** 2))
    row_58 = min(profile_rows, key=lambda r: abs(r["ell_um"] - 58.0))
    row_56 = min(profile_rows, key=lambda r: abs(r["ell_um"] - 56.0))
    row_1000 = min(profile_rows, key=lambda r: abs(r["ell_um"] - 1000.0))

    return {
        "n_points": dof,
        "s_min_mm": float(np.min(s_mm)),
        "s_max_mm": float(np.max(s_mm)),
        "chi2_null": chi2_null,
        "chi2_null_reduced": chi2_null / dof,
        "calibration_note": (
            "Empirical single-point normalization k0_calib at ell_0 = 56 um (valid only for ell <= 150 um "
            "planar regime where k_theta*ell << 1). Non-circular validation provided via uncalibrated "
            "exponential residual bounds A_exp_95 and first-principles 3D MC 21-hole Mo ring integration."
        ),
        "valid_empirical_band_um": [20.0, 150.0],
        "k0_calib_fNm_mm3": k0_calib,
        "first_principles_mc_check": mc_checks,
        "benchmark_56um": row_56,
        "benchmark_58um": row_58,
        "benchmark_1000um": row_1000,
        "wekk_sut_S1_58um": {
            "alpha": 0.25,
            "ell_um": 58.0,
            "chi2": chi2_wekk_58,
            "dchi2_vs_null": chi2_wekk_58 - chi2_null,
            "dchi2_vs_min": chi2_wekk_58 - row_58["chi2_min"],
            "excluded_at_95cl_kapner87": bool((chi2_wekk_58 - row_58["chi2_min"]) >= CHI2_95_1DOF),
        },
        "s_mm": s_mm.tolist(),
        "tau_fNm": tau_fNm.tolist(),
        "sig_fNm": sig_fNm.tolist(),
        "contour_grid": profile_rows,
    }


# ---------------------------------------------------------------------------
# 2. GW170817 (3,952 low-spin PhenomPNRT posterior samples)
# ---------------------------------------------------------------------------
def analyze_gw170817(data_dir: Path) -> Dict[str, Any]:
    """Ingest all 3,952 GW170817 posterior draws with q-Jacobian & dynamic thin-shell check."""
    gw_path = data_dir / "gw170817" / "low_spin_PhenomPNRT_posterior_samples.dat"
    raw = np.loadtxt(gw_path, skiprows=1, dtype=np.float64)
    if raw.shape[0] != 3952 or raw.shape[1] < 6:
        raise ValueError(f"Unexpected GW170817 posterior shape: {raw.shape}")

    d_L = raw[:, 1]
    m1d, m2d = raw[:, 2], raw[:, 3]
    l1, l2 = raw[:, 4], raw[:, 5]

    swap = m1d < m2d
    m1_det = np.where(swap, m2d, m1d)
    m2_det = np.where(swap, m1d, m2d)
    lam1 = np.where(swap, l2, l1)
    lam2 = np.where(swap, l1, l2)

    z_host = 0.0099
    one_plus_z = 1.0 + z_host
    m1_src = m1_det / one_plus_z
    m2_src = m2_det / one_plus_z
    mc_src = ((m1_src * m2_src) ** 0.6) / ((m1_src + m2_src) ** 0.2)
    q = m2_src / m1_src

    c1_q = (16.0 / 13.0) * (1.0 + 12.0 * q) / ((1.0 + q) ** 5)
    c2_q = (16.0 / 13.0) * (q + 12.0) * (q**4) / ((1.0 + q) ** 5)
    tilde_lambda = c1_q * lam1 + c2_q * lam2

    def summarize(arr: np.ndarray) -> Dict[str, float]:
        q05, q50, q90, q95 = np.percentile(arr, [5.0, 50.0, 90.0, 95.0])
        return {
            "median": float(q50),
            "p05": float(q05),
            "p90": float(q90),
            "p95": float(q95),
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr, ddof=1)),
        }

    # Exact q-dependent Jacobian reweighting for uniform-(Lambda_1, Lambda_2) -> flat-tildeLambda prior:
    # pi(tildeLambda | q) ~ tildeLambda / (c1(q) * c2(q)) => w_i = c1(q_i)*c2(q_i) / tildeLambda_i
    idx_tl = np.argsort(tilde_lambda)
    tl_sorted = tilde_lambda[idx_tl]
    jac_q_sorted = c1_q[idx_tl] * c2_q[idx_tl]
    w_flat_qjac = jac_q_sorted / np.maximum(tl_sorted, 1e-6)
    kish_n_eff_flat = float((np.sum(w_flat_qjac) ** 2) / np.sum(w_flat_qjac**2))
    cdf_flat = np.cumsum(w_flat_qjac) / np.sum(w_flat_qjac)
    tl_flat_50 = float(np.interp(0.50, cdf_flat, tl_sorted))
    tl_flat_90 = float(np.interp(0.90, cdf_flat, tl_sorted))

    # Conservative c_T bound using posterior p05(d_L) (~ 24.4 Mpc) and dt = 1.74 s
    d_L_p05_Mpc = float(np.percentile(d_L, 5.0))
    t_travel_p05 = (d_L_p05_Mpc * MPC_M) / C_LIGHT_M_S
    c_T_bound_p05 = float(1.74 / t_travel_p05)

    # Dynamic WEKK-SUT thin-shell tidal perturbation at ell = 58.0 um, S = 1 (alpha = 1/4)
    # on a canonical R_NS = 11.9 km neutron star (thin-shell factor eps = ell / R_NS):
    # surface scalar mantle shift dLambda/Lambda ~ (6 * alpha_Yuk / C_NS) * (ell / R_NS)^2 * ...
    # and linear exterior force skin shift ~ 2 * alpha_Yuk * (ell / R_NS)
    ell_m = 58.0e-6
    alpha_yuk_s1 = 1.0 / (3.0 + 1.0)
    r_ns_m = 11.9e3
    c_ns = 0.174  # G M / (R c^2) for 1.4 Msun, 11.9 km
    eps_shell = ell_m / r_ns_m
    thin_shell_linear_skin = float(2.0 * alpha_yuk_s1 * eps_shell)
    thin_shell_quad_tidal = float((2.0 * alpha_yuk_s1 / c_ns) * eps_shell)

    return {
        "n_samples": int(raw.shape[0]),
        "z_host": z_host,
        "d_L_Mpc": summarize(d_L),
        "m1_src_Msun": summarize(m1_src),
        "m2_src_Msun": summarize(m2_src),
        "chirp_mass_src_Msun": summarize(mc_src),
        "mass_ratio_q": summarize(q),
        "tilde_lambda_raw_uniform_L1L2": summarize(tilde_lambda),
        "tilde_lambda_90_raw_uniform_L1L2_prior": float(np.percentile(tilde_lambda, 90.0)),
        "tilde_lambda_flat_prior_q_jacobian": {
            "median": tl_flat_50,
            "p90_upper": tl_flat_90,
            "abbott2019_bound": 720.0,
            "kish_n_eff": kish_n_eff_flat,
        },
        "eos_coupled_Lambda1p4_abbott2018_bounds": [70.0, 580.0],
        "tilde_lambda_90": tl_flat_90,
        "p_tilde_lambda_le_580": float(np.mean(tilde_lambda <= 580.0)),
        "p_tilde_lambda_le_720": float(np.mean(tilde_lambda <= 720.0)),
        "wekk_sut_thin_shell_dynamic": {
            "ell_m": ell_m,
            "R_NS_m": r_ns_m,
            "eps_shell": eps_shell,
            "delta_Lambda_over_Lambda_skin": thin_shell_linear_skin,
            "delta_Lambda_over_Lambda_tidal": thin_shell_quad_tidal,
        },
        "wekk_sut_luminal_cT_constraint_at_p05_dL": c_T_bound_p05,
        "luminal_and_tidal_consistent": bool(tl_flat_90 <= 720.0 and c_T_bound_p05 < 1e-15),
        "samples_mc_src": mc_src.tolist(),
        "samples_tilde_lambda": tilde_lambda.tolist(),
    }


# ---------------------------------------------------------------------------
# 3. DESI DR2 (13 BAO observables + 13x13 Covariance Matrix)
# ---------------------------------------------------------------------------
def _comoving_dimless_quad(z: float, om: float, w0: float = -1.0, wa: float = 0.0) -> float:
    def inv_e(zp: float) -> float:
        if w0 == -1.0 and wa == 0.0:
            e2 = om * (1.0 + zp) ** 3 + (1.0 - om)
        else:
            rho_de = ((1.0 + zp) ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * zp / (1.0 + zp))
            e2 = om * (1.0 + zp) ** 3 + (1.0 - om) * rho_de
        return 1.0 / np.sqrt(max(e2, 1e-12))

    val, _ = integrate.quad(inv_e, 0.0, z, epsabs=1e-10, epsrel=1e-10)
    return float(val)


def _load_desi_dr2_raw(data_dir: Path) -> tuple[List[float], np.ndarray, List[str], Any, float, float, np.ndarray]:
    desi_dir = data_dir / "desi_dr2"
    mean_path = desi_dir / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
    cov_path = desi_dir / "desi_gaussian_bao_ALL_GCcomb_cov.txt"

    z_arr: List[float] = []
    val_arr: List[float] = []
    qty_arr: List[str] = []
    for line in mean_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        z_s, v_s, q_s = s.split()
        z_arr.append(float(z_s))
        val_arr.append(float(v_s))
        qty_arr.append(q_s)

    cov = np.loadtxt(cov_path, dtype=np.float64)
    n_obs = len(val_arr)
    if n_obs != 13 or cov.shape != (13, 13):
        raise ValueError(f"Expected 13 DESI observables and (13,13) cov, got {n_obs}, {cov.shape}")

    obs_vec = np.array(val_arr, dtype=np.float64)
    max_asym = float(np.max(np.abs(cov - cov.T)))
    cov_sym = 0.5 * (cov + cov.T)
    cho_fac = linalg.cho_factor(cov_sym, lower=True)
    ln_det_cov = float(2.0 * np.sum(np.log(np.diag(cho_fac[0]))))
    return z_arr, obs_vec, qty_arr, cho_fac, max_asym, ln_det_cov, cov_sym


def evaluate_desi_chi2(
    data_dir: Path, om: float, h0_rd: float, w0: float = -1.0, wa: float = 0.0
) -> float:
    """Evaluate exact Cholesky DESI DR2 chi2 for arbitrary (Omega_m, H0*rd, w0, wa)."""
    z_arr, obs_vec, qty_arr, cho_fac, _, _, _ = _load_desi_dr2_raw(data_dir)
    pre = C_KM_S / h0_rd
    preds = np.empty(len(obs_vec), dtype=np.float64)
    for i, (z_i, q_i) in enumerate(zip(z_arr, qty_arr)):
        if w0 == -1.0 and wa == 0.0:
            e2 = om * (1.0 + z_i) ** 3 + (1.0 - om)
        else:
            rho_de = ((1.0 + z_i) ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * z_i / (1.0 + z_i))
            e2 = om * (1.0 + z_i) ** 3 + (1.0 - om) * rho_de
        e_z = np.sqrt(max(e2, 1e-12))
        if q_i == "DH_over_rs":
            preds[i] = pre / e_z
        elif q_i == "DM_over_rs":
            preds[i] = pre * _comoving_dimless_quad(z_i, om, w0, wa)
        elif q_i == "DV_over_rs":
            dm = pre * _comoving_dimless_quad(z_i, om, w0, wa)
            dh = pre / e_z
            preds[i] = (z_i * dm * dm * dh) ** (1.0 / 3.0)
        else:
            raise ValueError(f"Unknown DESI BAO quantity {q_i!r}")
    res = obs_vec - preds
    return float(res @ linalg.cho_solve(cho_fac, res))


def analyze_desi_dr2(data_dir: Path) -> Dict[str, Any]:
    """Ingest DESI DR2 13-point BAO vector + 13x13 covariance; fit LCDM, wCDM, and w0waCDM."""
    z_arr, obs_vec, qty_arr, cho_fac, max_asym, ln_det_cov, cov_sym = _load_desi_dr2_raw(data_dir)
    n_obs = len(obs_vec)

    def predict(om: float, h0_rd: float, w0: float = -1.0, wa: float = 0.0) -> np.ndarray:
        pre = C_KM_S / h0_rd
        preds = np.empty(n_obs, dtype=np.float64)
        for i, (z_i, q_i) in enumerate(zip(z_arr, qty_arr)):
            if w0 == -1.0 and wa == 0.0:
                e2 = om * (1.0 + z_i) ** 3 + (1.0 - om)
            else:
                rho_de = ((1.0 + z_i) ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * z_i / (1.0 + z_i))
                e2 = om * (1.0 + z_i) ** 3 + (1.0 - om) * rho_de
            e_z = np.sqrt(max(e2, 1e-12))
            if q_i == "DH_over_rs":
                preds[i] = pre / e_z
            elif q_i == "DM_over_rs":
                preds[i] = pre * _comoving_dimless_quad(z_i, om, w0, wa)
            elif q_i == "DV_over_rs":
                dm = pre * _comoving_dimless_quad(z_i, om, w0, wa)
                dh = pre / e_z
                preds[i] = (z_i * dm * dm * dh) ** (1.0 / 3.0)
            else:
                raise ValueError(f"Unknown DESI BAO quantity {q_i!r}")
        return preds

    def chi2_fn(om: float, h0_rd: float, w0: float = -1.0, wa: float = 0.0) -> float:
        if not (0.05 < om < 0.80 and 5000.0 < h0_rd < 15000.0):
            return 1e12
        res = obs_vec - predict(om, h0_rd, w0, wa)
        return float(res @ linalg.cho_solve(cho_fac, res))

    # 1) Flat LCDM fit
    opt_lcdm = optimize.minimize(
        lambda x: chi2_fn(float(x[0]), float(x[1])),
        x0=np.array([0.2975, 10150.0]),
        method="Nelder-Mead",
        options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 2000},
    )
    om_best, h0_rd_best = float(opt_lcdm.x[0]), float(opt_lcdm.x[1])
    chi2_min = float(opt_lcdm.fun)
    dof = n_obs - 2

    eps_om, eps_hrd = 1e-5, 1e-2
    H = np.zeros((2, 2))
    f0 = chi2_min
    H[0, 0] = (chi2_fn(om_best + eps_om, h0_rd_best) - 2 * f0 + chi2_fn(om_best - eps_om, h0_rd_best)) / (eps_om**2)
    H[1, 1] = (chi2_fn(om_best, h0_rd_best + eps_hrd) - 2 * f0 + chi2_fn(om_best, h0_rd_best - eps_hrd)) / (eps_hrd**2)
    H[0, 1] = H[1, 0] = (
        chi2_fn(om_best + eps_om, h0_rd_best + eps_hrd)
        - chi2_fn(om_best + eps_om, h0_rd_best - eps_hrd)
        - chi2_fn(om_best - eps_om, h0_rd_best + eps_hrd)
        + chi2_fn(om_best - eps_om, h0_rd_best - eps_hrd)
    ) / (4.0 * eps_om * eps_hrd)
    param_cov = 2.0 * linalg.inv(H)
    sig_om = float(np.sqrt(param_cov[0, 0]))
    sig_h0_rd = float(np.sqrt(param_cov[1, 1]))

    # 2) Flat wCDM comparison fit
    opt_wcdm = optimize.minimize(
        lambda x: chi2_fn(float(x[0]), float(x[1]), float(x[2]), 0.0),
        x0=np.array([om_best, h0_rd_best, -1.0]),
        bounds=[(0.1, 0.6), (7000.0, 13000.0), (-2.5, -0.2)],
        method="L-BFGS-B",
    )

    # 3) Flat w0waCDM comparison fit (BAO-only with weak physical bounds on w0, wa)
    opt_w0wa = optimize.minimize(
        lambda x: chi2_fn(float(x[0]), float(x[1]), float(x[2]), float(x[3])),
        x0=np.array([0.31, 10050.0, -0.85, -0.5]),
        bounds=[(0.15, 0.50), (7500.0, 12500.0), (-2.0, 0.0), (-3.0, 2.0)],
        method="L-BFGS-B",
    )

    chi2_planck18 = chi2_fn(0.3153, 67.36 * 147.09)
    pred_best = predict(om_best, h0_rd_best)
    diag_sig = np.sqrt(np.diag(cov_sym))

    return {
        "n_observables": n_obs,
        "dof": dof,
        "row12_qty": qty_arr[-2],
        "row13_qty": qty_arr[-1],
        "cov_max_asymmetry": max_asym,
        "ln_det_cov": ln_det_cov,
        "modeling_caveat": (
            "BAO-only likelihood constrains the degenerate combination H_0 * r_d without an external CMB "
            "sound-horizon prior on r_d, and assumes DESI DR2's fiducial power-spectrum BAO reconstruction template."
        ),
        "best_fit_lcdm": {
            "Omega_m": om_best,
            "Omega_m_err": sig_om,
            "H0_rd_kms": h0_rd_best,
            "H0_rd_err_kms": sig_h0_rd,
            "chi2_min": chi2_min,
            "chi2_per_dof": chi2_min / dof,
        },
        "best_fit_wcdm": {
            "Omega_m": float(opt_wcdm.x[0]),
            "H0_rd_kms": float(opt_wcdm.x[1]),
            "w0": float(opt_wcdm.x[2]),
            "chi2_min": float(opt_wcdm.fun),
            "dof": n_obs - 3,
            "dchi2_vs_lcdm": chi2_min - float(opt_wcdm.fun),
        },
        "best_fit_w0wacdm": {
            "Omega_m": float(opt_w0wa.x[0]),
            "H0_rd_kms": float(opt_w0wa.x[1]),
            "w0": float(opt_w0wa.x[2]),
            "wa": float(opt_w0wa.x[3]),
            "chi2_min": float(opt_w0wa.fun),
            "dof": n_obs - 4,
            "dchi2_vs_lcdm": chi2_min - float(opt_w0wa.fun),
        },
        "planck18_lcdm": {
            "Omega_m": 0.3153,
            "H0_rd_kms": 67.36 * 147.09,
            "chi2": chi2_planck18,
            "delta_chi2_vs_desi_best": chi2_planck18 - chi2_min,
        },
        "z": z_arr,
        "quantities": qty_arr,
        "observed": obs_vec.tolist(),
        "diag_sigma": diag_sig.tolist(),
        "predicted_best": pred_best.tolist(),
        "residuals_sigma": ((obs_vec - pred_best) / diag_sig).tolist(),
    }


# ---------------------------------------------------------------------------
# 4. NANOGrav 15-year (30-bin HD Free-Spectrum KDE)
# ---------------------------------------------------------------------------
def evaluate_nanograv_powerlaw_lnL(data_dir: Path, log10_A: float, gamma: float, n_bins: int = 14) -> float:
    """Evaluate exact NANOGrav 15-yr KDE log-likelihood across the lowest ``n_bins`` frequencies."""
    ng_dir = data_dir / "nanograv15"
    freqs = np.load(ng_dir / "freqs.npy")
    grid = np.load(ng_dir / "log10rhogrid.npy")
    density_raw = np.load(ng_dir / "density.npy")
    density = density_raw[0] if density_raw.shape == (1, 30, 10000) else density_raw
    t_obs = float(1.0 / freqs[0])
    A_gw = 10.0**log10_A
    s_f = (A_gw**2 / (12.0 * np.pi**2)) * (freqs[:n_bins] ** (-gamma)) * (F_YR_HZ ** (gamma - 3.0))
    lr = 0.5 * np.log10(np.maximum(s_f / t_obs, 1e-120))
    return float(
        sum(float(np.interp(lr[k], grid, density[k], left=density[k, 0], right=density[k, -1])) for k in range(n_bins))
    )


def analyze_nanograv15(data_dir: Path) -> Dict[str, Any]:
    """Ingest NANOGrav 15-yr 30-bin KDE arrays; primary 14-bin low-f GWB + 30-bin check."""
    ng_dir = data_dir / "nanograv15"
    freqs = np.load(ng_dir / "freqs.npy")
    grid = np.load(ng_dir / "log10rhogrid.npy")
    density_raw = np.load(ng_dir / "density.npy")
    bws = np.load(ng_dir / "bandwidths.npy")
    density = density_raw[0] if density_raw.shape == (1, 30, 10000) else density_raw

    if freqs.shape != (30,) or grid.shape != (10000,) or density.shape != (30, 10000) or bws.shape != (30,):
        raise ValueError(f"Unexpected NANOGrav shapes: {freqs.shape}, {grid.shape}, {density_raw.shape}, {bws.shape}")

    t_obs = float(1.0 / freqs[0])
    t_obs_yr = t_obs / YR_SEC

    pdf = np.exp(density)
    norms = np.trapezoid(pdf, grid, axis=1)
    max_norm_err = float(np.max(np.abs(norms - 1.0)))
    if max_norm_err > 5e-3:
        raise AssertionError(f"NANOGrav KDE normalization error too large: {max_norm_err}")

    dx = float(grid[1] - grid[0])
    map_log10rho = np.empty(30, dtype=np.float64)
    med_log10rho = np.empty(30, dtype=np.float64)
    lo68_log10rho = np.empty(30, dtype=np.float64)
    hi68_log10rho = np.empty(30, dtype=np.float64)
    for k in range(30):
        map_log10rho[k] = float(grid[np.argmax(density[k])])
        cdf = np.cumsum(pdf[k]) * dx
        cdf /= cdf[-1]
        lo68_log10rho[k] = float(np.interp(0.158655, cdf, grid))
        med_log10rho[k] = float(np.interp(0.50, cdf, grid))
        hi68_log10rho[k] = float(np.interp(0.841345, cdf, grid))

    def power_law_log10rho(log10_A: float, gamma: float) -> np.ndarray:
        A_gw = 10.0**log10_A
        s_f = (A_gw**2 / (12.0 * np.pi**2)) * (freqs ** (-gamma)) * (F_YR_HZ ** (gamma - 3.0))
        return 0.5 * np.log10(np.maximum(s_f / t_obs, 1e-120))

    def kde_loglike(log10_A: float, gamma: float, n_bins: int) -> float:
        lr = power_law_log10rho(log10_A, gamma)
        return float(
            sum(
                float(np.interp(lr[k], grid, density[k], left=density[k, 0], right=density[k, -1]))
                for k in range(n_bins)
            )
        )

    # Primary: 14-bin low-frequency GWB inference (Agazie et al. 2023 standard)
    res_14 = optimize.minimize(
        lambda x: -kde_loglike(float(x[0]), float(x[1]), 14),
        x0=np.array([-14.2, 3.2]),
        bounds=[(-17.0, -11.0), (0.5, 7.0)],
        method="L-BFGS-B",
    )
    log10A_14, gamma_14 = float(res_14.x[0]), float(res_14.x[1])
    ll14_mle = float(-res_14.fun)

    # High-f white-noise sensitivity check: all 30 bins
    res_30 = optimize.minimize(
        lambda x: -kde_loglike(float(x[0]), float(x[1]), 30),
        x0=np.array([-14.2, 3.2]),
        bounds=[(-17.0, -11.0), (0.5, 7.0)],
        method="L-BFGS-B",
    )
    log10A_30, gamma_30 = float(res_30.x[0]), float(res_30.x[1])
    ll30_mle = float(-res_30.fun)

    gamma_smbhb = 13.0 / 3.0
    res_smbhb_14 = optimize.minimize_scalar(
        lambda lA: -kde_loglike(float(lA), gamma_smbhb, 14),
        bounds=(-16.5, -12.0),
        method="bounded",
    )
    log10A_smbhb_14 = float(res_smbhb_14.x)
    ll14_smbhb = float(-res_smbhb_14.fun)

    res_smbhb_30 = optimize.minimize_scalar(
        lambda lA: -kde_loglike(float(lA), gamma_smbhb, 30),
        bounds=(-16.5, -12.0),
        method="bounded",
    )
    log10A_smbhb_30 = float(res_smbhb_30.x)
    ll30_smbhb = float(-res_smbhb_30.fun)

    # Actual grid noise-floor / Savage-Dickey density at grid[0] = -15.1 (Audit A9)
    floor_grid_val = float(grid[0])
    ll14_grid_floor = float(np.sum(density[:14, 0]))
    ll30_grid_floor = float(np.sum(density[:30, 0]))

    return {
        "n_bins": 30,
        "n_grid": 10000,
        "f1_Hz": float(freqs[0]),
        "T_obs_yr": t_obs_yr,
        "kde_norm_min": float(np.min(norms)),
        "kde_norm_max": float(np.max(norms)),
        "kde_max_norm_error": max_norm_err,
        "grid_noise_floor_log10rho": floor_grid_val,
        "lnL_null_grid_floor_14bin": ll14_grid_floor,
        "lnL_null_grid_floor_30bin": ll30_grid_floor,
        "primary_14bin": {
            "log10_A_GWB": log10A_14,
            "A_GWB": float(10.0**log10A_14),
            "gamma_GW": gamma_14,
            "lnL_14": ll14_mle,
            "dlnL_vs_smbhb_profile": ll14_mle - ll14_smbhb,
            "dlnL_vs_grid_floor": ll14_mle - ll14_grid_floor,
        },
        "sensitivity_30bin_white_noise_check": {
            "log10_A_GWB": log10A_30,
            "A_GWB": float(10.0**log10A_30),
            "gamma_GW": gamma_30,
            "lnL_30": ll30_mle,
            "dlnL_vs_smbhb_profile": ll30_mle - ll30_smbhb,
            "dlnL_vs_grid_floor": ll30_mle - ll30_grid_floor,
        },
        "smbhb_gamma_13_over_3": {
            "gamma_GW": gamma_smbhb,
            "log10_A_GWB_14bin": log10A_smbhb_14,
            "A_GWB_14bin": float(10.0**log10A_smbhb_14),
            "lnL_14": ll14_smbhb,
            "log10_A_GWB_30bin": log10A_smbhb_30,
            "lnL_30": ll30_smbhb,
        },
        "freqs_Hz": freqs.tolist(),
        "map_log10rho": map_log10rho.tolist(),
        "med_log10rho": med_log10rho.tolist(),
        "lo68_log10rho": lo68_log10rho.tolist(),
        "hi68_log10rho": hi68_log10rho.tolist(),
        "mle_14bin_pred_log10rho": power_law_log10rho(log10A_14, gamma_14).tolist(),
        "mle_30bin_pred_log10rho": power_law_log10rho(log10A_30, gamma_30).tolist(),
        "smbhb_pred_log10rho": power_law_log10rho(log10A_smbhb_14, gamma_smbhb).tolist(),
    }


def run_all_real_data(data_dir: Path | str | None = None, save_json: bool = True) -> Dict[str, Any]:
    """Run SHA-256 verification and all 4 real-data confrontation pipelines."""
    base = Path(data_dir) if data_dir is not None else DEFAULT_DATA_DIR
    manifest = assert_manifest_ok(base, expected_count=9)
    m_sum = summarize_manifest(manifest)

    eotwash = analyze_eotwash(base)
    gw170817 = analyze_gw170817(base)
    desi_dr2 = analyze_desi_dr2(base)
    nanograv15 = analyze_nanograv15(base)

    summary = {
        "manifest_verified_files": m_sum["ok"],
        "manifest_raw_ok": m_sum["raw_ok"],
        "manifest_lf_normalized": m_sum["lf_normalized"],
        "manifest_raw_files": m_sum["raw_files"],
        "manifest_normalized_files": m_sum["normalized_files"],
        "eotwash": eotwash,
        "gw170817": gw170817,
        "desi_dr2": desi_dr2,
        "nanograv15": nanograv15,
    }
    if save_json:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        out_path = RESULTS_DIR / "real_data_summary.json"
        out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    summary = run_all_real_data(DEFAULT_DATA_DIR, save_json=True)
    ew = summary["eotwash"]
    gw = summary["gw170817"]
    de = summary["desi_dr2"]
    ng = summary["nanograv15"]

    print(
        f"=== Manifest: {summary['manifest_verified_files']}/9 OK "
        f"(raw={summary['manifest_raw_ok']}, LF-norm={summary['manifest_lf_normalized']}) ==="
    )
    print("=== Eot-Wash (87 pts) ===")
    print(f"  chi2_null = {ew['chi2_null']:.4f} / {ew['n_points']} dof (red={ew['chi2_null_reduced']:.4f})")
    mc56 = ew["first_principles_mc_check"]["56um"]
    mc58 = ew["first_principles_mc_check"]["58um"]
    print(f"  First-principles 3D MC: alpha95(56um)={mc56['alpha95_first_principles_mc']:.3f}, alpha95(58um)={mc58['alpha95_first_principles_mc']:.3f}")
    print(f"  WEKK-SUT (S=1, 58 um): dchi2_vs_min={ew['wekk_sut_S1_58um']['dchi2_vs_min']:.4f}")

    print("=== GW170817 (3,952 samples) ===")
    print(f"  Mc_src = {gw['chirp_mass_src_Msun']['median']:.5f} Msun [5%={gw['chirp_mass_src_Msun']['p05']:.5f}, 95%={gw['chirp_mass_src_Msun']['p95']:.5f}]")
    print(f"  tildeLambda: flat+qJac med={gw['tilde_lambda_flat_prior_q_jacobian']['median']:.1f}, 90%={gw['tilde_lambda_90']:.1f} (<=720), cT_bound@p05(dL)={gw['wekk_sut_luminal_cT_constraint_at_p05_dL']:.2e}")

    print("=== DESI DR2 (13 observables) ===")
    bf = de["best_fit_lcdm"]
    w0wa = de["best_fit_w0wacdm"]
    print(f"  LCDM: Om={bf['Omega_m']:.5f}+/-{bf['Omega_m_err']:.5f}, H0*rd={bf['H0_rd_kms']:.2f}+/-{bf['H0_rd_err_kms']:.2f}, chi2={bf['chi2_min']:.4f}/11, dchi2(P18)={de['planck18_lcdm']['delta_chi2_vs_desi_best']:.2f}")
    print(f"  w0waCDM: w0={w0wa['w0']:.3f}, wa={w0wa['wa']:.3f}, chi2={w0wa['chi2_min']:.4f}/9 (dchi2={w0wa['dchi2_vs_lcdm']:.2f})")

    print("=== NANOGrav 15-yr (Primary 14-bin & 30-bin white-noise check) ===")
    m14 = ng["primary_14bin"]
    m30 = ng["sensitivity_30bin_white_noise_check"]
    print(f"  14-bin primary: log10_A={m14['log10_A_GWB']:.4f}, gamma={m14['gamma_GW']:.4f}, dlnL_vs_floor={m14['dlnL_vs_grid_floor']:.2f}, dlnL_vs_13/3={m14['dlnL_vs_smbhb_profile']:.3f}")
    print(f"  30-bin check:   log10_A={m30['log10_A_GWB']:.4f}, gamma={m30['gamma_GW']:.4f}, dlnL_vs_13/3={m30['dlnL_vs_smbhb_profile']:.3f}")


if __name__ == "__main__":
    main()
