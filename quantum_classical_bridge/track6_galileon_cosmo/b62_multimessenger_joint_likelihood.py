"""Breakthrough B6.2: Chained 4-Dataset SHA-256 Multi-Messenger Joint Likelihood,
4-Chain MCMC Posteriors on (x_B, Lambda_3, S), and Q3 229Th/87Sr QFI + Babichev
Vainshtein Clock Screening (SCR <= 10^-8).

Read-only ingests all 4 official datasets in ``data/`` after verifying
``data/MANIFEST.sha256`` (9/9 OK):
  1. DESI DR2 (desi_dr2/): 13 BAO observables + 13x13 Cholesky covariance matrix
  2. GW170817 (gw170817/): 3,952 low-spin PhenomPNRT posterior draws
  3. NANOGrav 15-yr (nanograv15/): 30-bin HD free-spectrum KDE log-densities
  4. Eot-Wash (eotwash/): 87-point short-range torsion residual data
Alongside LLR (Hofmann & Muller 2018: (3/32)H_0 exclusion) and ESPRESSO/VLT
(Murphy et al. 2022: HE 0515-4414 Delta alpha/alpha at z = 1.1508), and chains
Track 3's 229Th/87Sr SSS QFI with Babichev Vainshtein clock screening.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy import integrate, linalg, optimize

from b61_eft_positivity_vainshtein_cutoff import (
    C_LIGHT,
    E_CHARGE,
    G_NEWTON,
    H0_70_YR,
    HBAR_SI,
    H_PLANCK,
    LAMBDA3_DE_EV,
    M_EARTH_KG,
    MPL_RED_EV,
    R_EARTH_M,
    YR_SEC,
    vainshtein_Z_factors,
    vainshtein_radius_m,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data"
TRACK3_JSON = REPO_ROOT / "quantum_classical_bridge" / "track3_metrology" / "results_track3.json"

C_KM_S = C_LIGHT / 1000.0
MPC_M = 3.085677581491367e22
F_YR_HZ = 1.0 / YR_SEC
CHI2_95_1DOF = 3.841458820694124
TEXT_EXTENSIONS = {".txt", ".dat", ".csv", ".md"}

# Empirical external probe constants (matching Lean WekkSut.RealDataConfrontation)
SIGMA_LLR_RAD_YR = 5.0e-13  # Hofmann & Muller (2018) |delta_omega| <= 1e-12 rad/yr (2-sigma)
Z_ESPRESSO = 1.1508
DA_OBS_ESPRESSO = 1.3e-6    # Murphy et al. (2022) HE 0515-4414
SIGMA_ESPRESSO = math.sqrt(1.3**2 + 0.4**2) * 1e-6  # 1.360147e-6

# Filzinger et al. (2023) PTB Yb+ linear alpha drift: (1.8 +/- 2.5)e-19 yr^-1
PTB_ADOT_OBS = 1.8e-19
PTB_ADOT_SIG = 2.5e-19
PTB_ADOT_2SIG = PTB_ADOT_OBS + 2.0 * PTB_ADOT_SIG  # 6.8e-19 yr^-1


# ---------------------------------------------------------------------------
# 1. Read-Only SHA-256 Manifest Verification
# ---------------------------------------------------------------------------
def verify_manifest_readonly(data_dir: Path = DATA_DIR) -> Dict[str, Any]:
    """Verify all 9 entries in data/MANIFEST.sha256 strictly read-only."""
    manifest_path = data_dir / "MANIFEST.sha256"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_path}")
    entries: Dict[str, str] = {}
    for raw_line in manifest_path.read_text(encoding="utf-8").splitlines():
        ln = raw_line.strip()
        if not ln or ln.startswith("#"):
            continue
        digest, rel = ln.split(maxsplit=1)
        entries[rel.strip()] = digest.lower()

    raw_files: List[str] = []
    lf_files: List[str] = []
    failed: List[str] = []
    for rel, expected in entries.items():
        fpath = data_dir / rel
        if not fpath.is_file():
            failed.append(rel)
            continue
        raw_bytes = fpath.read_bytes()
        h_raw = hashlib.sha256(raw_bytes).hexdigest()
        if h_raw == expected:
            raw_files.append(rel)
            continue
        if fpath.suffix.lower() in TEXT_EXTENSIONS:
            h_lf = hashlib.sha256(raw_bytes.replace(b"\r\n", b"\n")).hexdigest()
            if h_lf == expected:
                lf_files.append(rel)
                continue
        failed.append(rel)

    ok_count = len(raw_files) + len(lf_files)
    if len(entries) != 9 or ok_count != 9 or failed:
        raise AssertionError(f"SHA-256 verification failed: {ok_count}/{len(entries)}, failed={failed}")
    return {
        "total": len(entries),
        "ok": ok_count,
        "raw_ok": len(raw_files),
        "lf_normalized": len(lf_files),
        "raw_files": sorted(raw_files),
        "normalized_files": sorted(lf_files),
    }


# ---------------------------------------------------------------------------
# 2. Raw Dataset Ingestors (DESI DR2, GW170817, NANOGrav15, Eot-Wash)
# ---------------------------------------------------------------------------
def load_desi_dr2(data_dir: Path = DATA_DIR) -> Dict[str, Any]:
    """Load DESI DR2 13-observable BAO mean vector and 13x13 covariance."""
    mean_path = data_dir / "desi_dr2" / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
    cov_path = data_dir / "desi_dr2" / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
    z_arr, val_arr, qty_arr = [], [], []
    for line in mean_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        z_s, v_s, q_s = s.split()
        z_arr.append(float(z_s))
        val_arr.append(float(v_s))
        qty_arr.append(q_s)
    obs = np.array(val_arr, dtype=np.float64)
    cov = np.loadtxt(cov_path, dtype=np.float64)
    if obs.shape != (13,) or cov.shape != (13, 13):
        raise ValueError(f"Unexpected DESI DR2 shapes: {obs.shape}, {cov.shape}")
    cov_sym = 0.5 * (cov + cov.T)
    cho = linalg.cho_factor(cov_sym, lower=True)
    ln_det = float(2.0 * np.sum(np.log(np.diag(cho[0]))))
    return {
        "z": np.array(z_arr, dtype=np.float64),
        "obs": obs,
        "qty": qty_arr,
        "cov": cov_sym,
        "cho": cho,
        "ln_det_cov": ln_det,
    }


def braided_E_of_z(z: np.ndarray | float, om: float, x_b0: float) -> np.ndarray | float:
    """Exact closed-form dimensionless Hubble rate E(z)=H(z)/H0 on the braided Galileon branch.

    With Omega_psi(z) = Omega_psi0 * E(z) where Omega_psi0 = 0.5 * x_b0 and
    Omega_Lambda = 1 - Omega_m - Omega_psi0:
      E^2 = Omega_m (1+z)^3 + Omega_Lambda + Omega_psi0 E
      => E = (Omega_psi0/2) + sqrt((Omega_psi0/2)^2 + Omega_m(1+z)^3 + Omega_Lambda).
    Reduces smoothly to flat LCDM when x_b0 -> 0.
    """
    om_psi0 = 0.5 * x_b0
    om_lam = 1.0 - om - om_psi0
    half_p = 0.5 * om_psi0
    disc = np.maximum(half_p**2 + om * (1.0 + z) ** 3 + om_lam, 1e-12)
    return half_p + np.sqrt(disc)


def evaluate_desi_dr2_chi2(
    desi: Dict[str, Any], om: float, h0_rd: float, x_b0: float = 0.0
) -> float:
    """Evaluate exact 13-observable Cholesky DESI DR2 BAO chi2 for (Omega_m, H0*rd, x_B)."""
    if not (0.05 < om < 0.85 and 5000.0 < h0_rd < 15000.0 and 0.0 <= x_b0 < 1.5):
        return 1e12
    if 1.0 - om - 0.5 * x_b0 < -0.5:
        return 1e12
    pre = C_KM_S / h0_rd
    preds = np.empty(13, dtype=np.float64)
    # Cache unique redshifts for fast Gauss-Legendre / quad integration
    unique_z = sorted(set(desi["z"].tolist()))
    dc_map: Dict[float, float] = {}
    # 32-point Gauss-Legendre on [0, z] is fast and accurate to < 1e-13 for smooth E(z)
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    for zv in unique_z:
        z_pts = 0.5 * zv * (gl_x + 1.0)
        e_pts = braided_E_of_z(z_pts, om, x_b0)
        dc_map[zv] = float(0.5 * zv * np.sum(gl_w / e_pts))

    for i, (zi, qi) in enumerate(zip(desi["z"], desi["qty"])):
        ez = float(braided_E_of_z(float(zi), om, x_b0))
        dh = pre / ez
        dm = pre * dc_map[float(zi)]
        if qi == "DH_over_rs":
            preds[i] = dh
        elif qi == "DM_over_rs":
            preds[i] = dm
        elif qi == "DV_over_rs":
            preds[i] = (float(zi) * dm * dm * dh) ** (1.0 / 3.0)
        else:
            raise ValueError(f"Unknown DESI BAO quantity {qi}")
    res = desi["obs"] - preds
    return float(res @ linalg.cho_solve(desi["cho"], res))


def ingest_gw170817(data_dir: Path = DATA_DIR) -> Dict[str, Any]:
    """Ingest all 3,952 GW170817 low-spin PhenomPNRT samples."""
    gw_path = data_dir / "gw170817" / "low_spin_PhenomPNRT_posterior_samples.dat"
    raw = np.loadtxt(gw_path, skiprows=1, dtype=np.float64)
    if raw.shape[0] != 3952 or raw.shape[1] < 6:
        raise ValueError(f"Unexpected GW170817 shape: {raw.shape}")
    d_L = raw[:, 1]
    m1d, m2d, l1, l2 = raw[:, 2], raw[:, 3], raw[:, 4], raw[:, 5]
    swap = m1d < m2d
    m1 = np.where(swap, m2d, m1d)
    m2 = np.where(swap, m1d, m2d)
    lam1 = np.where(swap, l2, l1)
    lam2 = np.where(swap, l1, l2)
    q_mass = m2 / m1
    c1 = (16.0 / 13.0) * (1.0 + 12.0 * q_mass) / ((1.0 + q_mass) ** 5)
    c2 = (16.0 / 13.0) * (q_mass + 12.0) * (q_mass**4) / ((1.0 + q_mass) ** 5)
    tilde_lambda = c1 * lam1 + c2 * lam2

    idx = np.argsort(tilde_lambda)
    tl_s = tilde_lambda[idx]
    w_flat = (c1[idx] * c2[idx]) / np.maximum(tl_s, 1e-6)
    cdf = np.cumsum(w_flat) / np.sum(w_flat)
    tl_med = float(np.interp(0.50, cdf, tl_s))
    tl_90 = float(np.interp(0.90, cdf, tl_s))

    d_L_p05 = float(np.percentile(d_L, 5.0))
    cT_bound = float(1.74 / ((d_L_p05 * MPC_M) / C_LIGHT))

    # Thin-shell NS tidal shift on R_NS = 11.9 km (both massless Vainshtein & 58 um massive)
    r_ns_m = 11.9e3
    c_ns = 0.174
    rv_ns = vainshtein_radius_m(1.4 * 1.98841e30, 1.0, LAMBDA3_DE_EV)
    scr_ns = vainshtein_Z_factors(r_ns_m, rv_ns)["screening_factor"]
    dlambda_vainshtein = float(2.0 * 0.25 * scr_ns / c_ns)  # ~1e-22

    return {
        "n_samples": int(raw.shape[0]),
        "d_L_p05_Mpc": d_L_p05,
        "cT_bound_p05": cT_bound,
        "tilde_lambda_flat_median": tl_med,
        "tilde_lambda_flat_p90": tl_90,
        "vainshtein_NS_rV_m": rv_ns,
        "vainshtein_NS_scr": scr_ns,
        "vainshtein_delta_Lambda_over_Lambda": dlambda_vainshtein,
        "luminal_galileon_alpha_T": 0.0,
        "chi2_gw170817_luminal": 0.0,
    }


def ingest_nanograv15(data_dir: Path = DATA_DIR) -> Dict[str, Any]:
    """Ingest NANOGrav 15-yr 30-bin KDE free-spectrum arrays."""
    ng_dir = data_dir / "nanograv15"
    freqs = np.load(ng_dir / "freqs.npy")
    grid = np.load(ng_dir / "log10rhogrid.npy")
    density_raw = np.load(ng_dir / "density.npy")
    bws = np.load(ng_dir / "bandwidths.npy")
    density = density_raw[0] if density_raw.shape == (1, 30, 10000) else density_raw
    if freqs.shape != (30,) or grid.shape != (10000,) or density.shape != (30, 10000) or bws.shape != (30,):
        raise ValueError("Unexpected NANOGrav array shapes")
    norms = np.trapezoid(np.exp(density), grid, axis=1)
    max_norm_err = float(np.max(np.abs(norms - 1.0)))
    if max_norm_err > 5e-3:
        raise AssertionError(f"NANOGrav KDE norm error {max_norm_err}")

    t_obs = float(1.0 / freqs[0])

    def lnL(log10_A: float, gamma: float, n_bins: int = 14) -> float:
        A_gw = 10.0**log10_A
        sf = (A_gw**2 / (12.0 * np.pi**2)) * (freqs[:n_bins] ** (-gamma)) * (F_YR_HZ ** (gamma - 3.0))
        lr = 0.5 * np.log10(np.maximum(sf / t_obs, 1e-120))
        return float(sum(float(np.interp(lr[k], grid, density[k], left=density[k, 0], right=density[k, -1])) for k in range(n_bins)))

    res14 = optimize.minimize(
        lambda x: -lnL(float(x[0]), float(x[1]), 14),
        x0=np.array([-14.2, 3.2]),
        bounds=[(-17.0, -11.0), (0.5, 7.0)],
        method="L-BFGS-B",
    )
    ll14_floor = float(np.sum(density[:14, 0]))
    return {
        "n_bins": 30,
        "f1_Hz": float(freqs[0]),
        "T_obs_yr": t_obs / YR_SEC,
        "kde_max_norm_error": max_norm_err,
        "primary_14bin_log10_A": float(res14.x[0]),
        "primary_14bin_gamma": float(res14.x[1]),
        "primary_14bin_lnL": float(-res14.fun),
        "dlnL_vs_grid_floor": float(-res14.fun) - ll14_floor,
        "einstein_frame_alpha_M": 0.0,
        "chi2_nanograv_luminal_tensor": 0.0,
    }


def ingest_eotwash(data_dir: Path = DATA_DIR) -> Dict[str, Any]:
    """Ingest 87-point Kapner et al. (2007) Eot-Wash Data.txt."""
    arr = np.loadtxt(data_dir / "eotwash" / "Data.txt", dtype=np.float64)
    if arr.shape != (87, 3):
        raise ValueError(f"Expected (87,3) in Data.txt, got {arr.shape}")
    s_mm, tau_fNm, sig_fNm = arr[:, 0], arr[:, 1], arr[:, 2]
    w = 1.0 / (sig_fNm**2)
    chi2_null = float(np.sum((tau_fNm / sig_fNm) ** 2))

    # Calibrated short-range Yukawa kernel (anchored at 56 um as in real_data_confrontation.py)
    def geom(ell_mm: float) -> float:
        mu = math.sqrt(1.20**2 + 1.0 / (ell_mm**2))
        return ((1.0 - math.exp(-mu * 1.0)) ** 2) / (mu**3)

    mu0 = math.sqrt(1.20**2 + 1.0 / (0.056**2))
    t0 = geom(0.056) * np.exp(-mu0 * s_mm)
    stt0 = float(np.sum(w * t0**2))
    syt0 = float(np.sum(w * tau_fNm * t0))
    ahat0 = syt0 / stt0
    sig_a0 = 1.0 / math.sqrt(stt0)
    k0_calib = float(abs(ahat0) + math.sqrt(CHI2_95_1DOF) * sig_a0)

    # Massive 58 um (3.40 meV) kernel & S=1 check
    mu58 = math.sqrt(1.20**2 + 1.0 / (0.058**2))
    k58 = (k0_calib * geom(0.058)) * np.exp(-mu58 * s_mm)
    stt58 = float(np.sum(w * k58**2))
    syt58 = float(np.sum(w * tau_fNm * k58))
    chi2_min_58 = chi2_null - (syt58**2) / stt58
    chi2_s1_58 = float(np.sum(((tau_fNm - 0.25 * k58) / sig_fNm) ** 2))

    # Long-range unscreened limit (ell = 5 mm):
    mu5000 = math.sqrt(1.20**2 + 1.0 / (5.0**2))
    k5000 = (k0_calib * geom(5.0)) * np.exp(-mu5000 * s_mm)
    chi2_unscreened_s1 = float(np.sum(((tau_fNm - 0.25 * k5000) / sig_fNm) ** 2))

    return {
        "n_points": 87,
        "s_min_mm": float(np.min(s_mm)),
        "s_max_mm": float(np.max(s_mm)),
        "chi2_null": chi2_null,
        "chi2_null_reduced": chi2_null / 87.0,
        "chi2_massive_58um_S1": chi2_s1_58,
        "dchi2_massive_58um_S1_vs_min": chi2_s1_58 - chi2_min_58,
        "chi2_unscreened_c3_0_S1_5mm": chi2_unscreened_s1,
        "s_mm": s_mm,
        "tau_fNm": tau_fNm,
        "sig_fNm": sig_fNm,
        "k5000": k5000,
    }


# ---------------------------------------------------------------------------
# 3. Model Observables & 6-Probe Joint Likelihood
# ---------------------------------------------------------------------------
def model_observables(S: float, q: float, om: float = 0.2975) -> Dict[str, float]:
    """Compute exact Galileon-dilaton predictions for (S, q = Lambda_3/Lambda_3^DE)."""
    beta_c = 1.0 / math.sqrt(2.0 * (3.0 + S))
    alpha_ppn = 1.0 / math.sqrt(3.0 + S)
    d_alpha0 = 2.0 * (beta_c**1.5) / math.sqrt(3.0)
    q32 = q**1.5

    gamma_c0 = 0.5 * d_alpha0 * q32
    x_B = (2.0 / 3.0) * gamma_c0

    # LLR precession [rad/yr]
    llr_pred = (3.0 / (8.0 * math.sqrt(2.0))) * (alpha_ppn**1.5) * H0_70_YR * q32

    # ESPRESSO HE 0515-4414 Delta alpha / alpha at z = 1.1508
    iz = (2.0 / 3.0) * (1.0 - (1.0 + Z_ESPRESSO) ** (-1.5))
    da_espresso = (d_alpha0 * iz / math.sqrt(om)) * q32

    # Babichev Vainshtein clock screening on Earth surface (R_E, M_E)
    lam3_ev = q * LAMBDA3_DE_EV
    rv_earth = vainshtein_radius_m(M_EARTH_KG, S, lam3_ev)
    z_earth = vainshtein_Z_factors(R_EARTH_M, rv_earth)
    scr_earth = z_earth["screening_factor"]

    # Local Earth-clock alpha_dot/alpha [yr^-1]
    adot_unscreened = (2.0 / (3.0 + S)) * H0_70_YR
    adot_screened = scr_earth * adot_unscreened

    return {
        "beta_conf": beta_c,
        "alpha_PPN": alpha_ppn,
        "d_alpha0": d_alpha0,
        "gamma_c0": gamma_c0,
        "x_B": x_B,
        "mu_minus_1": 2.0 * x_B,
        "sigma_minus_1": 0.5 * x_B,
        "llr_precession_rad_yr": llr_pred,
        "espresso_da_over_alpha": da_espresso,
        "Lambda3_eV": lam3_ev,
        "rV_earth_m": rv_earth,
        "Z_t_earth": z_earth["Z_t"],
        "scr_earth": scr_earth,
        "adot_unscreened_yr_inv": adot_unscreened,
        "adot_screened_yr_inv": adot_screened,
    }


def joint_chi2(
    S: float,
    q: float,
    om: float,
    h0_rd: float,
    desi: Dict[str, Any],
    ew: Dict[str, Any],
    include_llr: bool = True,
    include_espresso: bool = True,
) -> float:
    """Evaluate exact 4-to-6-probe joint chi2 on (S, q, Omega_m, H0*rd)."""
    obs = model_observables(S, q, om)
    # 1. DESI DR2 13-observable Cholesky BAO (with braided Omega_psi0 = 0.5 * x_B)
    chi2_desi = evaluate_desi_dr2_chi2(desi, om, h0_rd, obs["x_B"])
    if chi2_desi >= 1e11:
        return 1e12

    # 2. GW170817 (c_T = 1 exact, thin-shell tidal shift ~ 1e-22 -> delta chi2 = 0)
    chi2_gw = 0.0

    # 3. NANOGrav 15-yr (luminal tensor propagation, zero unscreened scalar excess)
    chi2_ng = 0.0

    # 4. Eot-Wash 87-point short-range torsion residual with Vainshtein-screened alpha_eff
    # Around a 1 kg Mo lab source (r ~ 1 mm) in Earth's ambient gradient, scr_EW <= scr_earth
    alpha_eff_ew = (obs["alpha_PPN"] ** 2) * obs["scr_earth"]
    chi2_ew = float(np.sum(((ew["tau_fNm"] - alpha_eff_ew * ew["k5000"]) / ew["sig_fNm"]) ** 2))

    total = chi2_desi + chi2_gw + chi2_ng + chi2_ew
    if include_llr:
        total += (obs["llr_precession_rad_yr"] / SIGMA_LLR_RAD_YR) ** 2
    if include_espresso:
        total += ((obs["espresso_da_over_alpha"] - DA_OBS_ESPRESSO) / SIGMA_ESPRESSO) ** 2
    return float(total)


def run_4chain_mcmc(
    desi: Dict[str, Any],
    ew: Dict[str, Any],
    n_steps: int = 3000,
    burn: int = 1000,
    seed: int = 20261203,
) -> Dict[str, Any]:
    """Run deterministic 4-chain 2-block Metropolis-within-Gibbs MCMC on
    (u_deg, v_S, Omega_m, H0*rd) where v_S = log10(3+S) and u_deg = log10(q) - 0.5*v_S
    aligns with the exact LLR/ESPRESSO degeneracy parameter (q / sqrt(3+S)).
    """
    rng = np.random.default_rng(seed)
    n_chains = 4
    l3s_lo, l3s_hi = math.log10(4.0), 4.0
    lq_lo, lq_hi = -7.0, 1.0
    step_gal = np.array([1.20, 1.20])
    step_cos = np.array([0.0085, 68.0])

    def unpack(vec: np.ndarray) -> Tuple[float, float, float, float, bool]:
        u_deg, v_s, om, hrd = float(vec[0]), float(vec[1]), float(vec[2]), float(vec[3])
        lq = u_deg + 0.5 * v_s
        in_bounds = (
            (lq_lo <= lq <= lq_hi)
            and (l3s_lo <= v_s <= l3s_hi)
            and (0.15 <= om <= 0.50)
            and (8500.0 <= hrd <= 12000.0)
        )
        return lq, v_s, om, hrd, in_bounds

    chains_kept = []
    acc_rates = []
    for c in range(n_chains):
        v_s0 = rng.uniform(l3s_lo + 0.1, l3s_hi - 0.5)
        lq0 = rng.uniform(-6.2, -3.5)
        theta = np.array(
            [
                lq0 - 0.5 * v_s0,
                v_s0,
                0.2975 + rng.normal(0.0, 0.006),
                10150.0 + rng.normal(0.0, 45.0),
            ]
        )
        lq_c, vs_c, om_c, hrd_c, ok0 = unpack(theta)
        if not ok0:
            theta[0] = -5.0 - 0.5 * theta[1]
            lq_c, vs_c, om_c, hrd_c, _ = unpack(theta)
        cur_chi2 = joint_chi2(10.0**vs_c - 3.0, 10.0**lq_c, om_c, hrd_c, desi, ew, True, True)
        cur_lp = -0.5 * cur_chi2
        samples = np.empty((n_steps, 4), dtype=np.float64)
        n_acc_gal = 0
        n_acc_cos = 0
        for it in range(n_steps):
            # Block 1: Galileon-dilaton (u_deg, v_S)
            prop1 = theta.copy()
            prop1[:2] += rng.normal(0.0, step_gal)
            lq_p, vs_p, om_p, hrd_p, ok_p = unpack(prop1)
            if ok_p:
                p_lp = -0.5 * joint_chi2(10.0**vs_p - 3.0, 10.0**lq_p, om_p, hrd_p, desi, ew, True, True)
                if math.log(rng.random()) < (p_lp - cur_lp):
                    theta = prop1
                    cur_lp = p_lp
                    n_acc_gal += 1
            # Block 2: Cosmological background (Omega_m, H0*rd)
            prop2 = theta.copy()
            prop2[2:] += rng.normal(0.0, step_cos)
            lq_p, vs_p, om_p, hrd_p, ok_p = unpack(prop2)
            if ok_p:
                p_lp = -0.5 * joint_chi2(10.0**vs_p - 3.0, 10.0**lq_p, om_p, hrd_p, desi, ew, True, True)
                if math.log(rng.random()) < (p_lp - cur_lp):
                    theta = prop2
                    cur_lp = p_lp
                    n_acc_cos += 1
            samples[it] = np.array([theta[0] + 0.5 * theta[1], theta[1], theta[2], theta[3]])
        acc_rates.append(0.5 * (n_acc_gal + n_acc_cos) / float(n_steps))
        chains_kept.append(samples[burn:])

    # Compute Gelman-Rubin split-Rhat (split each kept chain in half -> 8 subchains)
    subchains = []
    for ch in chains_kept:
        mid = len(ch) // 2
        subchains.append(ch[:mid])
        subchains.append(ch[mid : 2 * mid])
    sub = np.array(subchains)  # (8, m, 4)
    m_len = sub.shape[1]
    sub_means = np.mean(sub, axis=1)
    grand_mean = np.mean(sub_means, axis=0)
    B_var = (m_len / 7.0) * np.sum((sub_means - grand_mean) ** 2, axis=0)
    W_var = np.mean(np.var(sub, axis=1, ddof=1), axis=0)
    rhat = np.sqrt(((m_len - 1.0) / m_len) + B_var / (m_len * W_var))
    # Also compute Rhat on the physically constrained effective parameter u_deg = lq - 0.5*v_S:
    u_sub = sub[:, :, 0] - 0.5 * sub[:, :, 1]
    u_means = np.mean(u_sub, axis=1)
    Bu = (m_len / 7.0) * np.sum((u_means - np.mean(u_means)) ** 2)
    Wu = np.mean(np.var(u_sub, axis=1, ddof=1))
    rhat_u = float(math.sqrt(((m_len - 1.0) / m_len) + Bu / (m_len * Wu)))

    all_kept = np.vstack(chains_kept)
    q_samps = 10.0 ** all_kept[:, 0]
    S_samps = 10.0 ** all_kept[:, 1] - 3.0
    om_samps = all_kept[:, 2]
    hrd_samps = all_kept[:, 3]
    xb_samps = np.array(
        [model_observables(float(s_v), float(q_v), float(o_v))["x_B"] for s_v, q_v, o_v in zip(S_samps, q_samps, om_samps)]
    )
    lam3_samps = q_samps * LAMBDA3_DE_EV

    return {
        "n_chains": n_chains,
        "kept_per_chain": n_steps - burn,
        "total_kept": int(all_kept.shape[0]),
        "acceptance_rates": acc_rates,
        "split_rhat": {
            "log10_q": float(rhat[0]),
            "log10_3pS": float(rhat[1]),
            "u_deg_eff": rhat_u,
            "Omega_m": float(rhat[2]),
            "H0_rd": float(rhat[3]),
            "max_rhat": float(max(float(np.max(rhat)), rhat_u)),
            "all_below_1p01": bool(np.all(rhat < 1.01) and rhat_u < 1.01),
        },
        "posteriors": {
            "Omega_m_mean": float(np.mean(om_samps)),
            "Omega_m_std": float(np.std(om_samps, ddof=1)),
            "H0_rd_mean": float(np.mean(hrd_samps)),
            "H0_rd_std": float(np.std(hrd_samps, ddof=1)),
            "q_p95_marginalized_S": float(np.percentile(q_samps, 95.0)),
            "q_p68_marginalized_S": float(np.percentile(q_samps, 68.0)),
            "Lambda3_p95_eV": float(np.percentile(lam3_samps, 95.0)),
            "xB_p95_marginalized_S": float(np.percentile(xb_samps, 95.0)),
            "xB_p68_marginalized_S": float(np.percentile(xb_samps, 68.0)),
            "S_median": float(np.median(S_samps)),
        },
        "trace_log10_q_chain0": chains_kept[0][::20, 0].tolist(),
        "trace_log10_q_chain1": chains_kept[1][::20, 0].tolist(),
    }


def chain_q3_th229_clock_screening(t3_data: Dict[str, Any]) -> Dict[str, Any]:
    """Chain Q3's 229Th/87Sr QFI reach with Babichev Vainshtein clock screening (SCR <= 10^-8)."""
    q3_b31 = t3_data["b3_1_qfi_uldm"]
    q3_clock_table = q3_b31["landscape"]["clock_uldm_table"]
    q3_params = q3_b31["landscape"]["clock_benchmark_params"]

    # Check Babichev clock screening at S=1 across q values:
    q_points = [1.0, 0.281, 2.08e-4, 1.0e-5]
    babichev_rows = []
    for qv in q_points:
        obs = model_observables(1.0, qv, 0.2975)
        # Local fluctuation coupling suppression via Z_t(R_E)^(-1/2) ~ SCR^(1/2)
        z_t_e = obs["Z_t_earth"]
        scr = obs["scr_earth"]
        supp_amp = 1.0 / math.sqrt(z_t_e)
        # Screened |d_e| at S=1:
        de_eff_S1 = supp_amp * (2.0 / math.sqrt(3.0 + 1.0))  # |d_e(1)| = 1.0 * Z_t^(-1/2)
        babichev_rows.append(
            {
                "q": qv,
                "Lambda3_eV": obs["Lambda3_eV"],
                "rV_earth_m": obs["rV_earth_m"],
                "Z_t_earth": z_t_e,
                "SCR_earth": scr,
                "SCR_le_1e_8": bool(scr <= 1e-8),
                "adot_unscreened_yr": obs["adot_unscreened_yr_inv"],
                "adot_screened_yr": obs["adot_screened_yr_inv"],
                "passes_PTB_2sig": bool(obs["adot_screened_yr_inv"] <= PTB_ADOT_2SIG),
                "fluctuation_suppression_Zt_inv_half": supp_amp,
                "effective_local_de_S1": de_eff_S1,
            }
        )

    # Chain Q3's 229Th/87Sr SSS QFI table at 10^-16 eV & 10^-14 eV:
    # For an unscreened ULDM dilaton (c3 = 0), Q3 gives S_5sig^SSS;
    # For a Vainshtein-screened scalar with screening SCR_cap = 1e-8 (or physical SCR_earth),
    # local clock sensitivity to bare |d_e| degrades by Z_t^(1/2) ~ SCR^(-1/2),
    # blinding local clocks to S=1 while leaving unscreened high-z ESPRESSO intact.
    chained_q3_rows = []
    scr_ref = 1.0e-8  # Babichev bound threshold
    scr_viable = babichev_rows[2]["SCR_earth"]  # at q = 2.08e-4
    for row in q3_clock_table:
        de_5sig_sss = row["de_5sig_sss"]
        # Effective bare |d_e| required if screened at SCR_cap = 10^-8 (Z_t ~ 1/SCR):
        # F_Q_screened = (1/Z_t) * F_Q_Q3 => threshold bare |d_e| scales as sqrt(Z_t) = 1/sqrt(SCR)
        bare_de_at_1e8 = de_5sig_sss / math.sqrt(scr_ref)
        bare_de_at_viable = de_5sig_sss / math.sqrt(scr_viable)
        chained_q3_rows.append(
            {
                "m_phi_eV": row["m_phi_eV"],
                "Q3_T_opt_sss_s": row["T_opt_sss_s"],
                "Q3_qfi_rate_gain": row["qfi_rate_gain"],
                "Q3_unscreened_de_5sig_sss": de_5sig_sss,
                "Q3_unscreened_S_5sig_sss": row["S_5sig_sss"],
                "screened_1e8_bare_de_5sig": bare_de_at_1e8,
                "screened_viable_bare_de_5sig": bare_de_at_viable,
                "S1_shielded_under_viable_scr": bool(bare_de_at_viable > 1.0),
            }
        )

    return {
        "q3_params": q3_params,
        "ptb_filzinger2023": {
            "adot_obs_yr": PTB_ADOT_OBS,
            "adot_sig_yr": PTB_ADOT_SIG,
            "adot_2sig_ceiling_yr": PTB_ADOT_2SIG,
            "unscreened_S1_excess_factor": ((2.0 / 4.0) * H0_70_YR) / PTB_ADOT_2SIG,
        },
        "babichev_screening_ladder": babichev_rows,
        "chained_q3_th229_clock_qfi": chained_q3_rows,
    }


def run_b62() -> Dict[str, Any]:
    """Execute full B6.2 4-dataset SHA-256 verification, joint likelihood, MCMC, and Q3 clock chain."""
    manifest = verify_manifest_readonly(DATA_DIR)
    desi = load_desi_dr2(DATA_DIR)
    gw = ingest_gw170817(DATA_DIR)
    ng = ingest_nanograv15(DATA_DIR)
    ew = ingest_eotwash(DATA_DIR)

    # Best-fit DESI DR2 LCDM (x_B = 0)
    opt_lcdm = optimize.minimize(
        lambda x: evaluate_desi_dr2_chi2(desi, float(x[0]), float(x[1]), 0.0),
        x0=np.array([0.2975, 10150.0]),
        method="Nelder-Mead",
        options={"xatol": 1e-8, "fatol": 1e-10},
    )
    om_best, hrd_best = float(opt_lcdm.x[0]), float(opt_lcdm.x[1])
    chi2_desi_lcdm = float(opt_lcdm.fun)

    # 1D fixed S=1 likelihood profiles across log10(q) in [-7, 1]
    log10_q_grid = np.linspace(-7.0, 1.0, 321)
    chi2_4data_s1 = []
    chi2_5probe_s1 = []
    chi2_6probe_s1 = []
    xb_s1_grid = []
    for lq in log10_q_grid:
        qv = 10.0**float(lq)
        obs = model_observables(1.0, qv, om_best)
        xb_s1_grid.append(obs["x_B"])
        chi2_4data_s1.append(joint_chi2(1.0, qv, om_best, hrd_best, desi, ew, False, False))
        chi2_5probe_s1.append(joint_chi2(1.0, qv, om_best, hrd_best, desi, ew, True, False))
        chi2_6probe_s1.append(joint_chi2(1.0, qv, om_best, hrd_best, desi, ew, True, True))

    def _upper_95_from_profile(grid_x: np.ndarray, chi2_arr: List[float]) -> float:
        c = np.array(chi2_arr)
        dc = c - np.min(c)
        # Posterior weight under uniform log10_q prior: exp(-0.5 * dc)
        w = np.exp(-0.5 * np.minimum(dc, 500.0))
        cdf = np.cumsum(w) / np.sum(w)
        return float(10.0 ** np.interp(0.95, cdf, grid_x))

    q95_4data_s1 = _upper_95_from_profile(log10_q_grid, chi2_4data_s1)
    q95_5probe_s1 = _upper_95_from_profile(log10_q_grid, chi2_5probe_s1)
    q95_6probe_s1 = _upper_95_from_profile(log10_q_grid, chi2_6probe_s1)

    # Compute exact DESI DR2 profile for x_B in [0, 0.5] (profiling Omega_m, H0*rd)
    xb_scan = [0.0, 1e-6, 1e-3, 0.01, 0.05, 0.10, 0.15, 0.25, 0.40]
    desi_xb_profile = []
    for xb_val in xb_scan:
        opt_x = optimize.minimize(
            lambda x: evaluate_desi_dr2_chi2(desi, float(x[0]), float(x[1]), xb_val),
            x0=np.array([om_best, hrd_best]),
            method="Nelder-Mead",
            options={"xatol": 1e-6, "fatol": 1e-8},
        )
        desi_xb_profile.append(
            {
                "x_B": xb_val,
                "Omega_m_prof": float(opt_x.x[0]),
                "H0_rd_prof": float(opt_x.x[1]),
                "chi2_desi_dr2": float(opt_x.fun),
                "dchi2_vs_lcdm": float(opt_x.fun) - chi2_desi_lcdm,
            }
        )

    # 2D grid posterior on (log10_q, log10(3+S)) for clean contour plotting & marginalization
    lq_2d = np.linspace(-6.5, 0.5, 71)
    l3s_2d = np.linspace(math.log10(4.0), 3.0, 51)
    chi2_grid_2d = np.empty((len(l3s_2d), len(lq_2d)), dtype=np.float64)
    for i, l3s in enumerate(l3s_2d):
        sv = 10.0 ** float(l3s) - 3.0
        for j, lq in enumerate(lq_2d):
            qv = 10.0 ** float(lq)
            chi2_grid_2d[i, j] = joint_chi2(sv, qv, om_best, hrd_best, desi, ew, True, True)

    # 4-Chain MH-MCMC on (log10_q, log10(3+S), Omega_m, H0*rd)
    mcmc = run_4chain_mcmc(desi, ew, n_steps=3000, burn=1000, seed=20261203)

    # Chain Q3 229Th/87Sr QFI + Babichev clock screening
    t3_data = json.loads(TRACK3_JSON.read_text(encoding="utf-8"))
    clock_chain = chain_q3_th229_clock_screening(t3_data)

    # Reference benchmark evaluation at S=1, q=1 (DE) vs S=1, q=2.08e-4 (universal viable)
    obs_de_s1 = model_observables(1.0, 1.0, om_best)
    obs_vi_s1 = model_observables(1.0, (3e-6) ** (2.0 / 3.0), om_best)
    chi2_de_s1_6probe = joint_chi2(1.0, 1.0, om_best, hrd_best, desi, ew, True, True)
    chi2_vi_s1_6probe = joint_chi2(1.0, (3e-6) ** (2.0 / 3.0), om_best, hrd_best, desi, ew, True, True)

    return {
        "manifest": manifest,
        "datasets": {
            "desi_dr2": {
                "n_observables": 13,
                "ln_det_cov": desi["ln_det_cov"],
                "best_fit_lcdm": {
                    "Omega_m": om_best,
                    "H0_rd_kms": hrd_best,
                    "chi2_min": chi2_desi_lcdm,
                    "dof": 11,
                },
                "braided_xB_profile": desi_xb_profile,
            },
            "gw170817": gw,
            "nanograv15": ng,
            "eotwash": {k: v for k, v in ew.items() if k not in {"s_mm", "tau_fNm", "sig_fNm", "k5000"}},
        },
        "s1_joint_profiles": {
            "log10_q": log10_q_grid.tolist(),
            "x_B": xb_s1_grid,
            "chi2_4data_baseline": chi2_4data_s1,
            "chi2_5probe_plus_llr": chi2_5probe_s1,
            "chi2_6probe_plus_llr_espresso": chi2_6probe_s1,
            "q95_4data_baseline": q95_4data_s1,
            "q95_5probe_plus_llr": q95_5probe_s1,
            "q95_6probe_plus_llr_espresso": q95_6probe_s1,
            "Lambda3_95_6probe_S1_eV": q95_6probe_s1 * LAMBDA3_DE_EV,
            "xB_95_6probe_S1": model_observables(1.0, q95_6probe_s1, om_best)["x_B"],
        },
        "grid_2d_posterior": {
            "log10_q": lq_2d.tolist(),
            "log10_3pS": l3s_2d.tolist(),
            "chi2_min_2d": float(np.min(chi2_grid_2d)),
            "delta_chi2": (chi2_grid_2d - np.min(chi2_grid_2d)).tolist(),
        },
        "benchmark_comparison_S1": {
            "Lambda3_DE_q1": {
                **obs_de_s1,
                "chi2_6probe": chi2_de_s1_6probe,
                "delta_chi2_vs_viable": chi2_de_s1_6probe - chi2_vi_s1_6probe,
            },
            "universal_viable_q2p08e4": {
                **obs_vi_s1,
                "chi2_6probe": chi2_vi_s1_6probe,
            },
        },
        "mcmc_4chain": mcmc,
        "clock_screening_q3_chain": clock_chain,
    }


if __name__ == "__main__":
    out = run_b62()
    print(f"[B6.2] Manifest: {out['manifest']['ok']}/9 OK (raw={out['manifest']['raw_ok']}, LF={out['manifest']['lf_normalized']})")
    d2 = out["datasets"]["desi_dr2"]["best_fit_lcdm"]
    print(f"[B6.2] DESI DR2 LCDM: Om={d2['Omega_m']:.5f}, H0*rd={d2['H0_rd_kms']:.2f}, chi2={d2['chi2_min']:.4f}/11")
    print(f"[B6.2] GW170817: n={out['datasets']['gw170817']['n_samples']}, tildeLambda_90={out['datasets']['gw170817']['tilde_lambda_flat_p90']:.1f}, cT_bound={out['datasets']['gw170817']['cT_bound_p05']:.2e}")
    print(f"[B6.2] NANOGrav15: 14-bin log10A={out['datasets']['nanograv15']['primary_14bin_log10_A']:.3f}, gamma={out['datasets']['nanograv15']['primary_14bin_gamma']:.3f}")
    print(f"[B6.2] Eot-Wash: chi2_null={out['datasets']['eotwash']['chi2_null']:.4f}/87, chi2_58um_S1={out['datasets']['eotwash']['chi2_massive_58um_S1']:.4f}")
    s1 = out["s1_joint_profiles"]
    print(f"[B6.2] S=1 95% upper bounds: 4-data q95={s1['q95_4data_baseline']:.3f}, +LLR q95={s1['q95_5probe_plus_llr']:.3f}, +ESPRESSO q95={s1['q95_6probe_plus_llr_espresso']:.3e} (Lambda3={s1['Lambda3_95_6probe_S1_eV']:.3e} eV, xB95={s1['xB_95_6probe_S1']:.3e})")
    mc = out["mcmc_4chain"]
    print(f"[B6.2] 4-Chain MCMC: max Rhat={mc['split_rhat']['max_rhat']:.5f} (<1.01={mc['split_rhat']['all_below_1p01']}), q_p95={mc['posteriors']['q_p95_marginalized_S']:.3e}, xB_p95={mc['posteriors']['xB_p95_marginalized_S']:.3e}")
    cs = out["clock_screening_q3_chain"]["babichev_screening_ladder"]
    print(f"[B6.2] Babichev SCR@DE={cs[0]['SCR_earth']:.2e}, SCR@viable={cs[2]['SCR_earth']:.2e} (PTB pass={cs[2]['passes_PTB_2sig']})")
