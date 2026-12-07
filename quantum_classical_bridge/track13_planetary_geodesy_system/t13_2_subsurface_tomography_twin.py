"""T13.2: Subsurface Gravity/Redshift Tomography Digital Twin, Depth-ROC & Non-Uniqueness Fences.

Models forward and Tikhonov-regularized inverse gravity / gravity-gradient /
chronometric-redshift tomography for three real-world targets:
  (a) Pre-eruption volcanic magma inflation (Mogi chamber + crustal uplift)
  (b) Regional groundwater aquifer depletion (with barometric loading fence)
  (c) Buried tunnel / void detection (depth-resolution limits & ROC curves)

Also verifies read-only `data/MANIFEST.sha256` (9/9) and integrates Track 11's
`MUSCLKTHyperbolicSolver` (`wekk_bridge_kernels.py`) to model nonlinear seismic
wave-front steepening feeding the Rayleigh GGN noise spectrum.
"""

from __future__ import annotations

import csv
import hashlib
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import sympy as sp

# Read-only import of Track 11 reusable kernels
REPO_ROOT = Path(__file__).resolve().parents[2]
TRACK11_DIR = REPO_ROOT / "quantum_classical_bridge" / "track11_elastomer_solver_tech"
if str(TRACK11_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK11_DIR))

from wekk_bridge_kernels import MUSCLKTHyperbolicSolver, naive_lax_wendroff_burgers  # noqa: E402

DATA_DIR = REPO_ROOT / "data"
TEXT_EXTENSIONS = {".txt", ".dat", ".csv", ".md"}

G_NEWTON = 6.67430e-11
G_ACCEL = 9.80665
C_LIGHT = 299792458.0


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

    verified: List[Dict[str, str]] = []
    for rel, expected in entries.items():
        fp = data_dir / rel
        raw = fp.read_bytes()
        sha_raw = hashlib.sha256(raw).hexdigest().lower()
        if sha_raw == expected:
            mode = "raw_exact"
        elif fp.suffix.lower() in TEXT_EXTENSIONS:
            sha_lf = hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest().lower()
            if sha_lf != expected:
                raise AssertionError(f"SHA-256 mismatch for {rel}: {sha_lf} != {expected}")
            mode = "lf_normalized"
        else:
            raise AssertionError(f"SHA-256 mismatch for binary {rel}: {sha_raw} != {expected}")
        verified.append({"file": rel, "mode": mode, "sha256": expected})

    return {"passed": len(verified) == 9, "count": len(verified), "files": verified}


def verify_t13_2_symbolic() -> Dict[str, Any]:
    """Verify harmonicity, Gauss non-uniqueness, Mogi/tunnel zero-crossings, and Tikhonov gradient in SymPy."""
    x, y, z, z0, G, dM, dlam = sp.symbols("x y z z_0 G Delta_M Delta_lambda", positive=True)
    x_r = sp.Symbol("x_r", real=True)

    # 1. Laplace harmonicity of exterior 3D potential U = -G * dM / sqrt(x^2 + y^2 + z^2)
    r3d = sp.sqrt(x_r**2 + y**2 + z**2)
    U_3d = -G * dM / r3d
    lap_U = sp.simplify(sp.diff(U_3d, x_r, 2) + sp.diff(U_3d, y, 2) + sp.diff(U_3d, z, 2))

    # 2. 3D Mogi sphere vertical gravity & gradient zero-crossing |x| = sqrt(2)*z0
    r2d = sp.sqrt(x_r**2 + z0**2)
    gz_mogi = G * dM * z0 / r2d**3
    gamma_zz_mogi = sp.simplify(sp.diff(-G * dM * z / sp.sqrt(x_r**2 + z**2) ** 3, z).subs(z, z0))
    # Note: gz = -dU/dz (downward positive), so d(gz)/dz = G*dM*(x^2 - 2*z^2)/r^5 -> |d(gz)/dz| = G*dM*(2*z^2 - x^2)/r^5
    # Verify Mogi zero-crossing at x = sqrt(2)*z0
    mogi_zero_res = sp.simplify(gamma_zz_mogi.subs(x_r, sp.sqrt(2) * z0))

    # 3. 2D horizontal cylinder (tunnel) vertical gravity & gradient zero-crossing |x| = z0
    gz_cyl = 2 * G * dlam * z0 / (x_r**2 + z0**2)
    gamma_zz_cyl = sp.simplify(sp.diff(2 * G * dlam * z / (x_r**2 + z**2), z).subs(z, z0))
    cyl_zero_res = sp.simplify(gamma_zz_cyl.subs(x_r, z0))

    # 4. Gauss's Flux Theorem over z=0 surface (non-uniqueness of concentric spheres):
    # int_0^2pi int_0^inf [G*dM*z0 / (rho^2 + z0^2)^(3/2)] rho drho dtheta = 2*pi*G*dM (independent of z0!)
    rho = sp.Symbol("rho", positive=True)
    flux_integral = 2 * sp.pi * sp.integrate(
        G * dM * z0 * rho / (rho**2 + z0**2) ** sp.Rational(3, 2), (rho, 0, sp.oo)
    )
    gauss_flux_res = sp.simplify(flux_integral - 2 * sp.pi * G * dM)

    # 5. Depth-weighted Tikhonov normal-equation stationarity
    m1, d1, g11, lam_t, w1 = sp.symbols("m_1 d_1 g_11 lambda_T w_1", positive=True)
    obj = (g11 * m1 - d1) ** 2 + lam_t * (w1 * m1) ** 2
    m_hat = sp.solve(sp.Eq(sp.diff(obj, m1), 0), m1)[0]
    tikh_res = sp.simplify(m_hat - (g11 * d1) / (g11**2 + lam_t * w1**2))

    residuals = {
        "exterior_potential_laplace_residual": str(lap_U),
        "mogi_gradient_zero_crossing_residual": str(mogi_zero_res),
        "tunnel_gradient_zero_crossing_residual": str(cyl_zero_res),
        "gauss_flux_depth_invariance_residual": str(gauss_flux_res),
        "tikhonov_normal_eq_residual": str(tikh_res),
    }
    passed = all(v == "0" for v in residuals.values())
    return {
        "passed": bool(passed),
        "num_checks": len(residuals),
        "residuals": residuals,
    }


def prism_2d_kernels(
    x_obs: np.ndarray, xc: float, zc: float, dx: float, dz: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact 2D rectangular prism kernels (per unit delta_rho) for delta_U, delta_gz, Gamma_zz.

    Uses 4x4 Gauss-Legendre sub-quadrature over each cell [xc-dx/2, xc+dx/2] x [zc-dz/2, zc+dz/2]
    so kernel derivatives are singularity-free and guaranteed mutually consistent.
    Coordinate convention: z > 0 downward, gz > 0 downward for +delta_rho,
    Gamma_zz = -d(gz)/dz (positive peak directly above +delta_rho body, i.e. 2*G*dlam*(z^2 - x^2)/r^4).
    """
    gl_n, gl_w = np.polynomial.legendre.leggauss(4)
    sx = xc + 0.5 * dx * gl_n  # (4,)
    sz = zc + 0.5 * dz * gl_n  # (4,)
    wx = 0.5 * dx * gl_w
    wz = 0.5 * dz * gl_w

    # Sub-cell grid (16 quadrature points)
    qx, qz = np.meshgrid(sx, sz, indexing="ij")
    qw = np.outer(wx, wz).ravel()  # sum(qw) == dx * dz
    qx = qx.ravel()[None, :]        # (1, 16)
    qz = qz.ravel()[None, :]        # (1, 16)

    dx_obs = x_obs[:, None] - qx    # (N_obs, 16)
    r2 = dx_obs**2 + qz**2
    r = np.sqrt(r2)

    # 2D logarithmic potential relative to reference R_ref = 10000 m:
    # dU_2d = -2 * G * d_rho * area * ln(R_ref / r)  (negative over positive mass -> clock runs slower)
    k_u = (-2.0 * G_NEWTON * np.log(1.0e4 / r)) @ qw
    # Vertical gravity gz = +2 * G * d_rho * area * z / r^2
    k_gz = (2.0 * G_NEWTON * qz / r2) @ qw
    # Vertical gradient magnitude |dgz/dz| = 2 * G * d_rho * area * (z^2 - dx^2) / r^4
    k_gzz = (2.0 * G_NEWTON * (qz**2 - dx_obs**2) / (r2**2)) @ qw
    return k_u, k_gz, k_gzz


def build_2d_tomography_operators(
    x_obs: np.ndarray, x_edges: np.ndarray, z_edges: np.ndarray
) -> Dict[str, Any]:
    """Assemble 2D forward operators (U, gz, Gamma_zz) over rectangular subsurface mesh."""
    nx = len(x_edges) - 1
    nz = len(z_edges) - 1
    n_obs = len(x_obs)
    n_cells = nx * nz

    g_u = np.zeros((n_obs, n_cells))
    g_z = np.zeros((n_obs, n_cells))
    g_zz = np.zeros((n_obs, n_cells))
    xc_arr = np.zeros(n_cells)
    zc_arr = np.zeros(n_cells)

    idx = 0
    for iz in range(nz):
        z1, z2 = z_edges[iz], z_edges[iz + 1]
        zc = 0.5 * (z1 + z2)
        dz = z2 - z1
        for ix in range(nx):
            x1, x2 = x_edges[ix], x_edges[ix + 1]
            xc = 0.5 * (x1 + x2)
            dx = x2 - x1
            ku, kz, kzz = prism_2d_kernels(x_obs, xc, zc, dx, dz)
            g_u[:, idx] = ku
            g_z[:, idx] = kz
            g_zz[:, idx] = kzz
            xc_arr[idx] = xc
            zc_arr[idx] = zc
            idx += 1

    return {
        "G_U": g_u,
        "G_gz": g_z,
        "G_gzz": g_zz,
        "xc": xc_arr,
        "zc": zc_arr,
        "nx": nx,
        "nz": nz,
    }


def solve_tikhonov_depth_weighted(
    g_gz: np.ndarray,
    g_gzz: np.ndarray,
    d_gz: np.ndarray,
    d_gzz: np.ndarray,
    sigma_gz: float,
    sigma_gzz: float,
    zc: np.ndarray,
    beta_depth: float = 2.4,
    lam_reg: float = 2.0e-3,
) -> np.ndarray:
    """Solve joint gravity + gravity-gradient Tikhonov inversion with Li-Oldenburg depth weighting."""
    a_joint = np.vstack([g_gz / sigma_gz, g_gzz / sigma_gzz])
    b_joint = np.concatenate([d_gz / sigma_gz, d_gzz / sigma_gzz])

    # Li-Oldenburg depth weighting w(z) = (z + z_0)^(-beta/2), normalized to median
    z0_bias = float(np.min(zc))
    w_raw = (zc + z0_bias) ** (-0.5 * beta_depth)
    w_norm = w_raw / np.median(w_raw)

    # Scale regularization relative to trace(A^T A) so lam_reg is dimensionless across target scales
    ata = a_joint.T @ a_joint
    scale = float(np.trace(ata) / len(zc))
    reg_mat = lam_reg * scale * np.diag(w_norm**2)
    m_hat = np.linalg.solve(ata + reg_mat, a_joint.T @ b_joint)
    return m_hat


def run_target_tomography_twins(seed: int = 20261204, out_dir: Path | None = None) -> Dict[str, Any]:
    """Run forward + noisy + Tikhonov-inverted twins for (a) Magma, (b) Aquifer, and (c) Buried Tunnel."""
    rng = np.random.default_rng(seed)

    # ------------------------------------------------------------------
    # Target (a): Pre-Eruption Volcanic Magma Inflation (3.5 km depth)
    # ------------------------------------------------------------------
    x_obs_a = np.linspace(-9000.0, 9000.0, 37)
    x_ed_a = np.linspace(-9000.0, 9000.0, 31)
    z_ed_a = np.linspace(500.0, 7500.0, 15)
    ops_a = build_2d_tomography_operators(x_obs_a, x_ed_a, z_ed_a)

    # True intrusion centered at (x=0, z=3500 m): 1400 m x 1200 m zone, delta_rho = +120 kg/m^3
    m_true_a = np.where(
        (np.abs(ops_a["xc"]) <= 700.0) & (np.abs(ops_a["zc"] - 3500.0) <= 600.0),
        120.0,
        0.0,
    )
    # 3D Mogi uplift reference (delta_V = 1.8e6 m^3, nu = 0.25) -> 3.51 cm chronometric redshift
    delta_v_mogi = 1.8e6
    nu_crust = 0.25
    z_mogi = 3500.0
    dh_mogi_m = ((1.0 - nu_crust) * delta_v_mogi * z_mogi) / (math.pi * (x_obs_a**2 + z_mogi**2) ** 1.5)
    df_f_mogi = G_ACCEL * dh_mogi_m / (C_LIGHT**2)

    gz_clean_a = ops_a["G_gz"] @ m_true_a
    gzz_clean_a = ops_a["G_gzz"] @ m_true_a
    sigma_gz_a = 1.5e-8     # 1.5 uGal
    sigma_gzz_a = 0.08e-9   # 0.08 E (1000s 3-cloud tower)
    gz_obs_a = gz_clean_a + rng.normal(0.0, sigma_gz_a, size=len(x_obs_a))
    gzz_obs_a = gzz_clean_a + rng.normal(0.0, sigma_gzz_a, size=len(x_obs_a))
    m_inv_a = solve_tikhonov_depth_weighted(
        ops_a["G_gz"], ops_a["G_gzz"], gz_obs_a, gzz_obs_a, sigma_gz_a, sigma_gzz_a, ops_a["zc"],
        beta_depth=1.1, lam_reg=0.04,
    )
    pos_w_a = np.maximum(m_inv_a, 0.0)
    z_est_a = float(np.sum(pos_w_a * ops_a["zc"]) / max(np.sum(pos_w_a), 1e-12))

    # ------------------------------------------------------------------
    # Target (b): Regional Groundwater Aquifer Depletion (120 m depth)
    # + Mandatory Atmospheric-Loading Barometric Noise Fence
    # ------------------------------------------------------------------
    x_obs_b = np.linspace(-1800.0, 1800.0, 37)
    x_ed_b = np.linspace(-1800.0, 1800.0, 31)
    z_ed_b = np.linspace(20.0, 320.0, 16)
    ops_b = build_2d_tomography_operators(x_obs_b, x_ed_b, z_ed_b)

    # 1800 m wide aquifer x 40 m thick (z in [100, 140] m), delta_rho = -30 kg/m^3
    m_true_b = np.where(
        (np.abs(ops_b["xc"]) <= 900.0) & (np.abs(ops_b["zc"] - 120.0) <= 22.0),
        -30.0,
        0.0,
    )
    gz_clean_b = ops_b["G_gz"] @ m_true_b
    gzz_clean_b = ops_b["G_gzz"] @ m_true_b

    # Barometric atmospheric-loading front: 12 hPa drop (-0.35 uGal/hPa -> -4.20 uGal bias)
    atm_front_hpa = 12.0 * np.exp(-((x_obs_b - 400.0) / 1400.0) ** 2)
    atm_bias_mps2 = -0.35e-8 * atm_front_hpa  # 1 uGal = 1e-8 m/s^2
    # After co-located MEMS barometer correction (5% residual uncertainty ~ 0.21 uGal):
    atm_residual_mps2 = 0.05 * atm_bias_mps2
    sigma_gz_b = 1.0e-8
    sigma_gzz_b = 0.25e-9
    gz_obs_uncorr_b = gz_clean_b + atm_bias_mps2 + rng.normal(0.0, sigma_gz_b, size=len(x_obs_b))
    gz_obs_corr_b = gz_clean_b + atm_residual_mps2 + rng.normal(0.0, sigma_gz_b, size=len(x_obs_b))
    gzz_obs_b = gzz_clean_b + rng.normal(0.0, sigma_gzz_b, size=len(x_obs_b))

    m_inv_b = solve_tikhonov_depth_weighted(
        ops_b["G_gz"], ops_b["G_gzz"], gz_obs_corr_b, gzz_obs_b, sigma_gz_b, sigma_gzz_b, ops_b["zc"],
        beta_depth=0.9, lam_reg=0.04,
    )
    neg_w_b = np.maximum(-m_inv_b, 0.0)
    z_est_b = float(np.sum(neg_w_b * ops_b["zc"]) / max(np.sum(neg_w_b), 1e-12))

    # ------------------------------------------------------------------
    # Target (c): Buried Tunnel / Void Detection (15 m nominal depth)
    # ------------------------------------------------------------------
    x_obs_c = np.linspace(-50.0, 50.0, 41)
    x_ed_c = np.linspace(-50.0, 50.0, 31)
    z_ed_c = np.linspace(2.0, 42.0, 17)
    ops_c = build_2d_tomography_operators(x_obs_c, x_ed_c, z_ed_c)

    # 6.6 m x 5.0 m void centered at (0, 15 m), delta_rho = -2400 kg/m^3
    m_true_c = np.where(
        (np.abs(ops_c["xc"]) <= 3.4) & (np.abs(ops_c["zc"] - 15.0) <= 2.6),
        -2400.0,
        0.0,
    )
    gz_clean_c = ops_c["G_gz"] @ m_true_c
    gzz_clean_c = ops_c["G_gzz"] @ m_true_c
    sigma_gz_c = 1.5e-8
    sigma_gzz_c = 1.5e-9  # 1.5 E (mobile van 3-cloud 100s survey)
    gz_obs_c = gz_clean_c + rng.normal(0.0, sigma_gz_c, size=len(x_obs_c))
    gzz_obs_c = gzz_clean_c + rng.normal(0.0, sigma_gzz_c, size=len(x_obs_c))

    m_inv_c = solve_tikhonov_depth_weighted(
        ops_c["G_gz"], ops_c["G_gzz"], gz_obs_c, gzz_obs_c, sigma_gz_c, sigma_gzz_c, ops_c["zc"],
        beta_depth=1.1, lam_reg=0.05,
    )
    neg_w_c = np.maximum(-m_inv_c, 0.0)
    z_est_c = float(np.sum(neg_w_c * ops_c["zc"]) / max(np.sum(neg_w_c), 1e-12))

    targets_summary = [
        {
            "target": "Pre-Eruption Magma Inflation",
            "true_depth_m": 3500.0,
            "recovered_centroid_m": z_est_a,
            "peak_delta_gz_uGal": float(np.max(np.abs(gz_clean_a)) * 1e8),
            "peak_Gamma_zz_E": float(np.max(np.abs(gzz_clean_a)) * 1e9),
            "peak_clock_redshift_or_uplift": float(np.max(df_f_mogi)),
            "peak_mogi_uplift_cm": float(np.max(dh_mogi_m) * 100.0),
            "noise_floor_gz_uGal": sigma_gz_a * 1e8,
            "noise_floor_gzz_E": sigma_gzz_a * 1e9,
        },
        {
            "target": "Groundwater Aquifer Depletion",
            "true_depth_m": 120.0,
            "recovered_centroid_m": z_est_b,
            "peak_delta_gz_uGal": float(np.max(np.abs(gz_clean_b)) * 1e8),
            "peak_Gamma_zz_E": float(np.max(np.abs(gzz_clean_b)) * 1e9),
            "atm_loading_raw_bias_uGal": float(np.max(np.abs(atm_bias_mps2)) * 1e8),
            "atm_loading_post_baro_uGal": float(np.max(np.abs(atm_residual_mps2)) * 1e8),
            "noise_floor_gz_uGal": sigma_gz_b * 1e8,
            "noise_floor_gzz_E": sigma_gzz_b * 1e9,
        },
        {
            "target": "Buried Tunnel / Void (2.5m eq. radius)",
            "true_depth_m": 15.0,
            "recovered_centroid_m": z_est_c,
            "peak_delta_gz_uGal": float(np.max(np.abs(gz_clean_c)) * 1e8),
            "peak_Gamma_zz_E": float(np.max(np.abs(gzz_clean_c)) * 1e9),
            "noise_floor_gz_uGal": sigma_gz_c * 1e8,
            "noise_floor_gzz_E": sigma_gzz_c * 1e9,
        },
    ]

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        with (out_dir / "tomography_targets_catalog.csv").open("w", newline="", encoding="utf-8") as fh:
            keys = [
                "target", "true_depth_m", "recovered_centroid_m",
                "peak_delta_gz_uGal", "peak_Gamma_zz_E", "noise_floor_gz_uGal", "noise_floor_gzz_E",
            ]
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            for row in targets_summary:
                w.writerow({k: row[k] for k in keys})

    return {
        "seed": seed,
        "targets_summary": targets_summary,
        "magma": {
            "x_obs_km": (x_obs_a * 1e-3).tolist(),
            "xc_km": (ops_a["xc"] * 1e-3).tolist(),
            "zc_km": (ops_a["zc"] * 1e-3).tolist(),
            "nx": ops_a["nx"],
            "nz": ops_a["nz"],
            "m_true": m_true_a.tolist(),
            "m_inv": m_inv_a.tolist(),
            "gz_clean_uGal": (gz_clean_a * 1e8).tolist(),
            "gz_obs_uGal": (gz_obs_a * 1e8).tolist(),
            "gzz_clean_E": (gzz_clean_a * 1e9).tolist(),
            "gzz_obs_E": (gzz_obs_a * 1e9).tolist(),
            "dh_mogi_cm": (dh_mogi_m * 100.0).tolist(),
            "df_f_mogi": df_f_mogi.tolist(),
        },
        "aquifer": {
            "x_obs_m": x_obs_b.tolist(),
            "xc_m": ops_b["xc"].tolist(),
            "zc_m": ops_b["zc"].tolist(),
            "nx": ops_b["nx"],
            "nz": ops_b["nz"],
            "m_true": m_true_b.tolist(),
            "m_inv": m_inv_b.tolist(),
            "gz_clean_uGal": (gz_clean_b * 1e8).tolist(),
            "gz_obs_uncorr_uGal": (gz_obs_uncorr_b * 1e8).tolist(),
            "gz_obs_corr_uGal": (gz_obs_corr_b * 1e8).tolist(),
            "gzz_clean_E": (gzz_clean_b * 1e9).tolist(),
        },
        "tunnel": {
            "x_obs_m": x_obs_c.tolist(),
            "xc_m": ops_c["xc"].tolist(),
            "zc_m": ops_c["zc"].tolist(),
            "nx": ops_c["nx"],
            "nz": ops_c["nz"],
            "m_true": m_true_c.tolist(),
            "m_inv": m_inv_c.tolist(),
            "gz_clean_uGal": (gz_clean_c * 1e8).tolist(),
            "gz_obs_uGal": (gz_obs_c * 1e8).tolist(),
            "gzz_clean_E": (gzz_clean_c * 1e9).tolist(),
            "gzz_obs_E": (gzz_obs_c * 1e9).tolist(),
        },
    }


def compute_depth_resolution_roc_and_fences(seed: int = 20261204) -> Dict[str, Any]:
    """Quantify depth-resolution limits, ROC curves (2-cloud vs 3-cloud vs fused), and non-uniqueness."""
    rng = np.random.default_rng(seed + 17)

    # 1. Depth-resolution SNR curve for a buried tunnel (R = 2.5 m, delta_rho = -2400 kg/m^3)
    # Station array x in [-40, 40] m (17 stations, dx = 5 m)
    x_arr = np.linspace(-40.0, 40.0, 17)
    r_tun = 2.5
    dlam = math.pi * (r_tun**2) * (-2400.0)
    depths_m = np.linspace(5.0, 140.0, 55)

    # Noise models (per station, 100 s integration):
    # - 2-cloud un-nulled seismic Rayleigh GGN at L=10m -> sigma_gzz_2c = 12.0 E
    # - 3-cloud GGN-nulled (100x suppression) -> quantum+residual floor sigma_gzz_3c = 1.2 E
    # - 3-cloud + clock/gravimeter fusion adds matched-filter gz SNR (sigma_gz = 4.0 uGal)
    sigma_2c_E = 12.0
    sigma_3c_E = 1.20
    sigma_gz_uGal = 4.00

    snr_2c, snr_3c, snr_fused = [], [], []
    for z0 in depths_m:
        r2 = x_arr**2 + z0**2
        gzz_sig_E = 2.0 * G_NEWTON * dlam * (z0**2 - x_arr**2) / (r2**2) * 1e9
        gz_sig_uGal = 2.0 * G_NEWTON * dlam * z0 / r2 * 1e8
        snr_2c.append(float(np.linalg.norm(gzz_sig_E) / sigma_2c_E))
        s3 = float(np.linalg.norm(gzz_sig_E) / sigma_3c_E)
        sgz = float(np.linalg.norm(gz_sig_uGal) / sigma_gz_uGal)
        snr_3c.append(s3)
        snr_fused.append(float(math.hypot(s3, sgz)))

    def _max_depth_at_snr5(snrs: List[float]) -> float:
        arr = np.array(snrs)
        idx = np.where(arr >= 5.0)[0]
        if len(idx) == 0:
            return 0.0
        i = int(idx[-1])
        if i == len(depths_m) - 1:
            return float(depths_m[-1])
        # Linear interpolation
        frac = (arr[i] - 5.0) / max(arr[i] - arr[i + 1], 1e-12)
        return float(depths_m[i] + frac * (depths_m[i + 1] - depths_m[i]))

    zmax_2c = _max_depth_at_snr5(snr_2c)
    zmax_3c = _max_depth_at_snr5(snr_3c)
    zmax_fused = _max_depth_at_snr5(snr_fused)

    # 2. Seeded Monte Carlo ROC curves at challenging depth z0 = 60 m (1000 H0 + 1000 H1 trials)
    z_roc = 60.0
    r2_roc = x_arr**2 + z_roc**2
    tmpl_gzz = 2.0 * G_NEWTON * dlam * (z_roc**2 - x_arr**2) / (r2_roc**2) * 1e9
    tmpl_gz = 2.0 * G_NEWTON * dlam * z_roc / r2_roc * 1e8
    n_mc = 1000

    def _roc_curve(sig_a: np.ndarray, noise_std: float, sig_b: np.ndarray | None = None, noise_b: float = 1.0) -> Dict[str, Any]:
        norm_a = np.linalg.norm(sig_a)
        unit_a = sig_a / norm_a
        h0_scores = rng.normal(0.0, noise_std, size=n_mc)
        h1_scores = norm_a + rng.normal(0.0, noise_std, size=n_mc)
        if sig_b is not None:
            # Optimal SNR-weighted matched filter combining uncorrelated channels
            snr_a = norm_a / noise_std
            norm_b = np.linalg.norm(sig_b)
            snr_b = norm_b / noise_b
            snr_tot = math.hypot(snr_a, snr_b)
            h0_scores = (snr_a * (h0_scores / noise_std) + snr_b * rng.normal(0.0, 1.0, size=n_mc)) / snr_tot
            h1_scores = snr_tot + (
                snr_a * rng.normal(0.0, 1.0, size=n_mc) + snr_b * rng.normal(0.0, 1.0, size=n_mc)
            ) / snr_tot
            _ = unit_a
        thresholds = np.linspace(np.min(h0_scores) - 0.5, np.max(h1_scores) + 0.5, 120)
        fpr = [float(np.mean(h0_scores >= th)) for th in thresholds]
        tpr = [float(np.mean(h1_scores >= th)) for th in thresholds]
        # Sort by FPR ascending for trapezoidal AUC
        order = np.argsort(fpr)
        fpr_s = np.array(fpr)[order]
        tpr_s = np.array(tpr)[order]
        auc = float(np.trapezoid(tpr_s, fpr_s))
        return {"fpr": fpr_s.tolist(), "tpr": tpr_s.tolist(), "auc": auc}

    roc_2c = _roc_curve(tmpl_gzz, sigma_2c_E)
    roc_3c = _roc_curve(tmpl_gzz, sigma_3c_E)
    roc_fused = _roc_curve(tmpl_gzz, sigma_3c_E, tmpl_gz, sigma_gz_uGal)

    # 3. Quantitative Non-Uniqueness Witness (Equi-Mass Concentric Sources)
    # Two concentric spheres at z0 = 25 m with identical total mass dM = -8.0e4 kg:
    # Sphere 1: R1 = 2.0 m, d_rho1 = -2387.324 kg/m^3; Sphere 2: R2 = 4.0 m, d_rho2 = -298.416 kg/m^3
    dM_nu = -8.0e4
    z_nu = 25.0
    r_sph = np.sqrt(x_arr**2 + z_nu**2)
    gz_s1 = G_NEWTON * (4.0 / 3.0 * math.pi * 2.0**3 * (dM_nu / (4.0 / 3.0 * math.pi * 2.0**3))) * z_nu / (r_sph**3)
    gz_s2 = G_NEWTON * (4.0 / 3.0 * math.pi * 4.0**3 * (dM_nu / (4.0 / 3.0 * math.pi * 4.0**3))) * z_nu / (r_sph**3)
    rel_diff_nonunique = float(np.max(np.abs(gz_s1 - gz_s2)) / np.max(np.abs(gz_s1)))

    # 4. Q11 MUSCL-KT Seismic / Magma-Conduit Nonlinear Wave Steepening (driving GGN)
    n_cells = 320
    x_c = np.linspace(0.0, 10.0, n_cells, endpoint=False) + (10.0 / (2.0 * n_cells))
    u0 = 0.4 + 0.6 * np.exp(-((x_c - 2.5) ** 2) / 0.5)
    muscl_res = MUSCLKTHyperbolicSolver.solve_system_1d(
        x_centers=x_c,
        q0=u0,
        flux_fn=lambda q, _x: 0.5 * (q**2),
        max_wave_speed_fn=lambda q, _x: np.abs(q[0]),
        t_end=1.8,
        cfl=0.45,
        limiter="mc",
        bc="periodic",
    )
    lw_res = naive_lax_wendroff_burgers(x_c, u0, t_end=1.8, cfl=0.45)

    return {
        "depth_resolution": {
            "depths_m": depths_m.tolist(),
            "snr_2cloud_ggn_limited": snr_2c,
            "snr_3cloud_ggn_nulled": snr_3c,
            "snr_sys13_fused": snr_fused,
            "z_max_snr5_2cloud_m": zmax_2c,
            "z_max_snr5_3cloud_m": zmax_3c,
            "z_max_snr5_fused_m": zmax_fused,
        },
        "roc_at_28m": {
            "2cloud": roc_2c,
            "3cloud": roc_3c,
            "sys13_fused": roc_fused,
        },
        "non_uniqueness_witness": {
            "equal_mass_kg": dM_nu,
            "depth_m": z_nu,
            "radius_1_m": 2.0,
            "radius_2_m": 4.0,
            "max_rel_surface_field_diff": rel_diff_nonunique,
        },
        "q11_muscl_seismic_shock": {
            "n_cells": n_cells,
            "t_end": 1.8,
            "muscl_tvd_ratio": float(muscl_res["tvd_ratio_max_over_init"]),
            "muscl_mass_err": float(muscl_res["max_mass_conservation_err"]),
            "lax_wendroff_tvd_ratio": float(lw_res["tvd_ratio_max_over_init"]),
            "lax_wendroff_overshoot": float(lw_res["overshoot_above_max_u0"]),
        },
    }


def run_t13_2(out_dir: Path | None = None) -> Dict[str, Any]:
    """Execute read-only manifest verification, SymPy proofs, tomography twins, and ROC/fences."""
    manifest = verify_manifest_readonly()
    sym = verify_t13_2_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"T13.2 SymPy verification failed: {sym}")
    twins = run_target_tomography_twins(out_dir=out_dir)
    fences = compute_depth_resolution_roc_and_fences()
    return {
        "manifest_verification": manifest,
        "symbolic": sym,
        "tomography_twins": twins,
        "depth_roc_and_fences": fences,
    }


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    res = run_t13_2(here)
    print("[T13.2] Manifest:", res["manifest_verification"]["count"], "/9 OK; SymPy:", res["symbolic"]["passed"])
    for row in res["tomography_twins"]["targets_summary"]:
        print(f"  {row['target']}: z_true={row['true_depth_m']}m, z_est={row['recovered_centroid_m']:.1f}m, max_gzz={row['peak_Gamma_zz_E']:.2f} E")
    dr = res["depth_roc_and_fences"]["depth_resolution"]
    print(f"  Depth limit (SNR=5): 2C={dr['z_max_snr5_2cloud_m']:.1f}m -> 3C={dr['z_max_snr5_3cloud_m']:.1f}m -> Fused={dr['z_max_snr5_fused_m']:.1f}m")
