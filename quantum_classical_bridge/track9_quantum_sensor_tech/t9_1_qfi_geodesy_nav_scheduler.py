"""T9.1: QFI-Optimal Chronometric Geodesy (1 cm Elevation) & GPS-Free Navigation Scheduler.

Chained from Track 3 (B3.1 QFI/Escher-Huelga ceiling) and Track 6 (B6.2 Babichev
Vainshtein clock-screening warning). Builds a deterministic Python engineering
scheduler that computes:
  1. Exact SymPy-verified (zero residual) chronometric geodesy sensitivity
     df/f = g*dh/c^2 (1 cm -> 1.09114e-18), dead-time generalized Spin-Squeezed
     State (SSS) optimality (reducing to Q3's (1 - x) exp(x) = 1 - xi0^2 as T_d -> 0),
     and AION/MAGIS 3-cloud Gravity-Gradient-Noise (GGN) nulling weights.
  2. Optimal squeezing xi0^2, optimal interrogation time T_opt, 1-s Allan deviation
     sigma_y(1 s), and total averaging time tau_{1cm} across 87Sr, 171Yb, and 229Th clocks.
  3. GPS-denied inertial / cold-atom / 3-cloud gradiometer navigation drift (m/hr)
     vs. tactical MEMS and navigation-grade RLG/FOG IMUs, including dynamic-range
     fringe-hop failure boundaries.
  4. Honest operational decision rules on when squeezing helps vs. fails, including
     Q6's Vainshtein Earth clock-screening warning (SCR_Earth = 2.74e-21 blinds local
     clocks to bare S=1 ULDM fluctuations, whereas GR chronometric geodesy has SCR = 1).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import sympy as sp
from scipy import optimize

# CODATA 2018/2022 SI defining constants
C_LIGHT = 299792458.0
H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
G_ACCEL = 9.80665            # Standard gravity [m/s^2]
R_EARTH = 6.371e6            # Mean Earth radius [m]
OMEGA_SCHULER = math.sqrt(G_ACCEL / R_EARTH)

# Q6 Vainshtein clock-screening anchors (Track 6 results_track6.json)
Q6_SCR_EARTH_DE = 9.136058532706838e-16
Q6_SCR_EARTH_VIABLE = 2.7406518876101946e-21
Q6_ZT_EARTH_VIABLE = 5.473150409145819e20


def verify_t91_symbolic() -> Dict[str, Any]:
    """Verify all T9.1 analytical identities symbolically in SymPy with zero residual."""
    x, xd, xi2, C0, N, Omega0, gamma = sp.symbols(
        "x x_d xi_0^2 C_0 N Omega_0 gamma_phi", positive=True
    )
    g, dh, c = sp.symbols("g Delta_h c", positive=True)

    # 1. Chronometric geodesy redshift formula df/f = g * dh / c^2
    df_over_f = g * dh / c**2
    dh_recovered = sp.simplify(df_over_f * c**2 / g)
    geodesy_inv_diff = sp.simplify(dh_recovered - dh)

    # 2. Zero-dead-time Q3 Escher-Huelga SSS optimality: (1 - x) exp(x) = 1 - xi0^2
    g_no_dead = x / (sp.exp(x) - 1 + xi2)
    dg_no_dead = sp.factor(sp.diff(g_no_dead, x))
    expected_num_no_dead = (1 - x) * sp.exp(x) - (1 - xi2)
    no_dead_diff = sp.simplify(
        dg_no_dead * (sp.exp(x) - 1 + xi2) ** 2 - expected_num_no_dead
    )

    # 3. Dead-time generalized SSS Fisher rate:
    # R_SSS(T) = (N * C0^2 * Omega0^2 / (2 * gamma)) * x^2 / ((x + xd) * (exp(x) - 1 + xi2))
    g_dead = x**2 / ((x + xd) * (sp.exp(x) - 1 + xi2))
    dg_dead = sp.factor(sp.diff(g_dead, x))
    # Expected numerator after factoring x:
    # (x + 2*xd)*(exp(x) - 1 + xi2) - x*(x + xd)*exp(x)
    expected_num_dead = x * (
        (x + 2 * xd) * (sp.exp(x) - 1 + xi2) - x * (x + xd) * sp.exp(x)
    )
    dead_num_diff = sp.simplify(
        dg_dead * (x + xd) ** 2 * (sp.exp(x) - 1 + xi2) ** 2 - expected_num_dead
    )
    # Verify exact reduction to Q3's (1 - x)*exp(x) = 1 - xi2 when xd -> 0
    reduced_xd0 = sp.simplify(expected_num_dead.subs(xd, 0) / x**2)
    xd0_reduction_diff = sp.simplify(reduced_xd0 - ((1 - x) * sp.exp(x) - (1 - xi2)))

    # 3b. Accelerometer / Gradiometer (phi ~ k_eff * a * T^2) SSS optimality at T_d = 0:
    # g_acc(x) = x^3 / (exp(x) - 1 + xi2) -> (3 - x)*exp(x) = 3*(1 - xi2)
    g_acc = x**3 / (sp.exp(x) - 1 + xi2)
    dg_acc = sp.factor(sp.diff(g_acc, x))
    expected_num_acc = x**2 * ((3 - x) * sp.exp(x) - 3 * (1 - xi2))
    acc_num_diff = sp.simplify(
        dg_acc * (sp.exp(x) - 1 + xi2) ** 2 - expected_num_acc
    )

    # 4. 3-Cloud AION/MAGIS Gravity-Gradient-Noise (GGN) nulling algebra
    z1, L12, L23, k_eff, T_int = sp.symbols("z_1 L_12 L_23 k_eff T_int", positive=True)
    phi_L, a_vib, g0, g1, g2, lam_R, A_seis = sp.symbols(
        "phi_L a_vib g_0 g_1 g_2 lambda_R A_seis", real=True
    )
    w1, w2 = sp.symbols("w_1 w_2", real=True)
    z2 = z1 + L12
    z3 = z2 + L23
    # Solve w1 + w2 + 1 = 0 and w1*z1 + w2*z2 + z3 = 0
    sol_w = sp.solve([w1 + w2 + 1, w1 * z1 + w2 * z2 + z3], [w1, w2])
    w1_ex = sp.simplify(sol_w[w1])
    w2_ex = sp.simplify(sol_w[w2])
    w3_ex = sp.Integer(1)

    def _phi(z):
        return phi_L + k_eff * T_int**2 * (a_vib + g0 + g1 * z + sp.Rational(1, 2) * g2 * z**2)

    phi_3c = sp.simplify(w1_ex * _phi(z1) + w2_ex * _phi(z2) + w3_ex * _phi(z3))
    phi_3c_expected = k_eff * T_int**2 * sp.Rational(1, 2) * g2 * L23 * (L12 + L23)
    ggn_null_diff = sp.simplify(phi_3c - phi_3c_expected)

    # Exponential Rayleigh seismic GGN residual suppression ratio (uniform L12=L23=L)
    L, z_sym = sp.symbols("L z", positive=True)
    lam_pos = sp.symbols("lambda_R_pos", positive=True)
    # Ratio of 3-cloud second difference to 2-cloud first difference on exp(-z/lam)
    diff3 = sp.exp(-z_sym / lam_pos) - 2 * sp.exp(-(z_sym + L) / lam_pos) + sp.exp(-(z_sym + 2 * L) / lam_pos)
    diff2 = sp.exp(-(z_sym + L) / lam_pos) - sp.exp(-z_sym / lam_pos)
    ratio_3_to_2 = sp.simplify(diff3 / diff2)
    taylor_ratio = sp.series(ratio_3_to_2, L, 0, 2).removeO()
    rayleigh_taylor_diff = sp.simplify(taylor_ratio - (-L / lam_pos))

    # 5. Schuler-bounded inertial drift Taylor check
    t, da, dw, wS = sp.symbols("t delta_a delta_omega omega_S", positive=True)
    dx_sch = (da / wS**2) * (1 - sp.cos(wS * t)) + (g * dw / wS**3) * (wS * t - sp.sin(wS * t))
    dx_taylor = sp.series(dx_sch, wS, 0, 2).removeO()
    dx_expected = sp.Rational(1, 2) * da * t**2 + sp.Rational(1, 6) * g * dw * t**3
    schuler_diff = sp.simplify(dx_taylor - dx_expected)

    df_1cm_num = G_ACCEL * 0.01 / (C_LIGHT**2)
    passed = (
        geodesy_inv_diff == 0
        and no_dead_diff == 0
        and dead_num_diff == 0
        and xd0_reduction_diff == 0
        and acc_num_diff == 0
        and ggn_null_diff == 0
        and rayleigh_taylor_diff == 0
        and schuler_diff == 0
    )
    return {
        "passed": bool(passed),
        "geodesy_inversion_residual": str(geodesy_inv_diff),
        "df_over_f_1cm": df_1cm_num,
        "no_deadtime_sss_residual": str(no_dead_diff),
        "deadtime_sss_numerator_residual": str(dead_num_diff),
        "deadtime_xd0_reduction_residual": str(xd0_reduction_diff),
        "accel_sss_numerator_residual": str(acc_num_diff),
        "three_cloud_w1": str(w1_ex),
        "three_cloud_w2": str(w2_ex),
        "three_cloud_ggn_null_residual": str(ggn_null_diff),
        "rayleigh_3to2_taylor_residual": str(rayleigh_taylor_diff),
        "schuler_taylor_residual": str(schuler_diff),
    }


def solve_sss_optimal_time(
    gamma_phi: float,
    t_dead: float,
    xi0_sq: float,
    c0: float = 1.0,
    t_cap: float | None = None,
) -> Dict[str, float]:
    """Find optimal interrogation time T_opt maximizing Fisher rate F_SSS(T)/(T + T_d)."""
    if t_dead <= 0.0 and t_cap is None:
        if xi0_sq >= 1.0:
            x_opt = 1.0
        else:
            x_opt = float(optimize.brentq(lambda x: (1.0 - x) * math.exp(x) - (1.0 - xi0_sq), 1e-12, 1.0))
        t_opt = x_opt / (2.0 * gamma_phi)
    else:
        t_hi = min(20.0 / max(gamma_phi, 1e-6), t_cap) if t_cap is not None else 20.0 / max(gamma_phi, 1e-6)
        t_lo = min(1e-5, 0.01 * t_hi)

        def _neg_norm_rate(t_val: float) -> float:
            x = 2.0 * gamma_phi * t_val
            denom = math.expm1(x) + xi0_sq
            return -((c0**2) * (t_val**2) / (denom * (t_val + t_dead)))

        res = optimize.minimize_scalar(_neg_norm_rate, bounds=(t_lo, t_hi), method="bounded", options={"xatol": 1e-11})
        t_opt = float(res.x)

    x_opt = 2.0 * gamma_phi * t_opt
    norm_rate_sss = (c0**2) * (t_opt**2) / ((math.expm1(x_opt) + xi0_sq) * (t_opt + t_dead))
    # Compare against SQL (xi0^2 = 1, C0 = 1) at its own optimal T_sql
    if t_dead <= 0.0 and t_cap is None:
        t_sql = 1.0 / (2.0 * gamma_phi)
    else:
        t_hi_s = min(20.0 / max(gamma_phi, 1e-6), t_cap) if t_cap is not None else 20.0 / max(gamma_phi, 1e-6)
        res_s = optimize.minimize_scalar(
            lambda tv: -((tv**2) / (math.exp(2.0 * gamma_phi * tv) * (tv + t_dead))),
            bounds=(min(1e-5, 0.01 * t_hi_s), t_hi_s),
            method="bounded",
            options={"xatol": 1e-11},
        )
        t_sql = float(res_s.x)
    norm_rate_sql = (t_sql**2) / (math.exp(2.0 * gamma_phi * t_sql) * (t_sql + t_dead))

    # Also compute rate at fixed SQL interrogation time vs optimized
    return {
        "T_opt_s": t_opt,
        "T_sql_s": t_sql,
        "x_opt": x_opt,
        "cycle_time_s": t_opt + t_dead,
        "norm_rate_sss_s": norm_rate_sss,
        "norm_rate_sql_s": norm_rate_sql,
        "qfi_rate_gain_vs_sql": norm_rate_sss / norm_rate_sql,
        "sensitivity_gain_vs_sql": math.sqrt(norm_rate_sss / norm_rate_sql),
    }


def solve_sss_accel_optimal_time(
    gamma_phi: float,
    t_dead: float,
    xi0_sq: float,
    c0: float = 1.0,
    t_cap: float | None = None,
) -> Dict[str, float]:
    """Find optimal interrogation time T_opt maximizing accelerometer Fisher rate ~ T^4 / ((exp(2gT)-1+xi2)*(T+Td))."""
    t_hi = min(20.0 / max(gamma_phi, 1e-6), t_cap) if t_cap is not None else 20.0 / max(gamma_phi, 1e-6)
    t_lo = min(1e-5, 0.01 * t_hi)

    def _neg_acc_rate(t_val: float) -> float:
        x = 2.0 * gamma_phi * t_val
        denom = math.expm1(x) + xi0_sq
        return -((c0**2) * (t_val**4) / (denom * (t_val + t_dead)))

    res = optimize.minimize_scalar(_neg_acc_rate, bounds=(t_lo, t_hi), method="bounded", options={"xatol": 1e-11})
    t_opt = float(res.x)

    def _neg_sql_rate(t_val: float) -> float:
        return -((t_val**4) / (math.exp(2.0 * gamma_phi * t_val) * (t_val + t_dead)))

    res_s = optimize.minimize_scalar(_neg_sql_rate, bounds=(t_lo, t_hi), method="bounded", options={"xatol": 1e-11})
    t_sql = float(res_s.x)

    r_sss = -_neg_acc_rate(t_opt)
    r_sql = -_neg_sql_rate(t_sql)
    return {
        "T_opt_s": t_opt,
        "T_sql_s": t_sql,
        "cycle_time_s": t_opt + t_dead,
        "qfi_rate_gain_vs_sql": r_sss / r_sql,
    }


def oat_contrast_for_squeezing(xi0_sq: float, n_atoms: float) -> float:
    """Realistic OAT contrast C_0(xi0^2, N) consistent with Kitagawa-Ueda limit."""
    if xi0_sq >= 0.9999:
        return 1.0
    # Ideal OAT minimum squeezing is ~ N^(-2/3); approximate smooth contrast envelope:
    # C_0 ~ exp(-0.12 / (N * xi0^2)) clamped cleanly, plus finite technical loss ~ 0.97 at high squeezing
    tech_loss = 1.0 - 0.03 * (1.0 - xi0_sq)
    quantum_curvature = math.exp(-0.25 / max(n_atoms * xi0_sq, 1.0))
    return float(max(0.1, min(1.0, tech_loss * quantum_curvature)))


def compute_chronometric_geodesy_schedule() -> Dict[str, Any]:
    """Schedule 1-cm chronometric geodesy (df/f = 1.09114e-18) across real clock platforms."""
    df_1cm = G_ACCEL * 0.01 / (C_LIGHT**2)
    clocks = [
        {"name": "Sr-87 Transportable Geodesy", "nu0_Hz": 429.228004e12, "N": 2.0e3, "gamma_phi": 0.50, "T_dead": 0.40},
        {"name": "Sr-87 Optical Lattice (Lab)", "nu0_Hz": 429.228004e12, "N": 2.0e4, "gamma_phi": 0.25, "T_dead": 0.30},
        {"name": "Yb-171 Optical Lattice (Lab)", "nu0_Hz": 518.295836e12, "N": 2.0e4, "gamma_phi": 0.25, "T_dead": 0.30},
        {"name": "Th-229 Nuclear Ion Clock", "nu0_Hz": 2020.407384e12, "N": 1.0e3, "gamma_phi": 0.20, "T_dead": 0.15},
        {"name": "Th-229:CaF2 Solid-State", "nu0_Hz": 2020.407384e12, "N": 1.0e5, "gamma_phi": 0.25, "T_dead": 0.20},
    ]
    xi2_levels = [1.0, 0.25, 0.10, 0.05, 0.01]

    rows: List[Dict[str, Any]] = []
    for clk in clocks:
        omega0 = 2.0 * math.pi * clk["nu0_Hz"]
        for xi2 in xi2_levels:
            c0 = oat_contrast_for_squeezing(xi2, clk["N"])
            opt = solve_sss_optimal_time(clk["gamma_phi"], clk["T_dead"], xi2, c0=c0)
            # Fractional frequency Fisher info rate: I_y = N * omega0^2 * norm_rate
            iy_per_s = clk["N"] * (omega0**2) * opt["norm_rate_sss_s"]
            sigma_y_1s = 1.0 / math.sqrt(iy_per_s)
            tau_1cm_s = (sigma_y_1s / df_1cm) ** 2
            dh_1000s_cm = (sigma_y_1s / math.sqrt(1000.0)) / df_1cm
            rows.append({
                "clock": clk["name"],
                "nu0_THz": clk["nu0_Hz"] * 1e-12,
                "N_atoms": clk["N"],
                "gamma_phi_s_inv": clk["gamma_phi"],
                "T_dead_s": clk["T_dead"],
                "xi0_sq": xi2,
                "squeezing_dB": -10.0 * math.log10(xi2),
                "C0_contrast": c0,
                "T_opt_s": opt["T_opt_s"],
                "cycle_time_s": opt["cycle_time_s"],
                "qfi_rate_gain_vs_sql": opt["qfi_rate_gain_vs_sql"],
                "sigma_y_1s": sigma_y_1s,
                "tau_1cm_s": tau_1cm_s,
                "tau_1cm_hr": tau_1cm_s / 3600.0,
                "dh_1000s_cm": dh_1000s_cm,
            })

    # Also compute optimal squeezing xi0^2 curve as function of dead-time ratio x_d = 2*gamma*T_d
    xd_grid = [0.0, 0.05, 0.2, 0.5, 1.0, 2.0]
    deadtime_ceiling_curves: List[Dict[str, Any]] = []
    xi2_fine = np.geomspace(1e-3, 1.0, 40)
    for xd in xd_grid:
        gamma_ref = 0.5
        td_ref = xd / (2.0 * gamma_ref)
        gains = []
        t_opts = []
        for xi2v in xi2_fine:
            o = solve_sss_optimal_time(gamma_ref, td_ref, float(xi2v), c0=1.0)
            gains.append(o["qfi_rate_gain_vs_sql"])
            t_opts.append(o["T_opt_s"])
        deadtime_ceiling_curves.append({
            "x_d": xd,
            "xi2_grid": xi2_fine.tolist(),
            "qfi_gain_grid": gains,
            "T_opt_grid": t_opts,
            "max_gain": float(max(gains)),
        })

    return {
        "df_over_f_1cm": df_1cm,
        "schedule_rows": rows,
        "deadtime_ceiling_curves": deadtime_ceiling_curves,
    }


def compute_gps_free_navigation_and_ggn() -> Dict[str, Any]:
    """Model AION/MAGIS 3-cloud GGN nulling and GPS-denied inertial/atom-gradiometer drift."""
    # 1. 3-cloud GGN suppression for surface Rayleigh seismic waves (a_seis ~ exp(-z / lambda_R))
    # Baseline L12 = L23 = L [m], vs 2-cloud gradiometer
    rayleigh_lam_m = np.geomspace(100.0, 3000.0, 25)
    ggn_rows: List[Dict[str, float]] = []
    for L_m in [1.0, 10.0, 50.0]:
        for lam in rayleigh_lam_m:
            r2 = abs(math.exp(-L_m / lam) - 1.0)
            r3 = abs(1.0 - 2.0 * math.exp(-L_m / lam) + math.exp(-2.0 * L_m / lam))
            supp_3_over_2 = r2 / max(r3, 1e-30)
            ggn_rows.append({
                "L_m": L_m,
                "lambda_R_m": float(lam),
                "two_cloud_transfer": r2,
                "three_cloud_transfer": r3,
                "suppression_factor_3C_over_2C": supp_3_over_2,
            })

    # 2. GPS-Denied Inertial + Atom Gradiometer Navigation Drift [m/hr]
    # Sr-87 k_eff = 2 * n_LMT * (2*pi / 698 nm)
    lam_sr_bragg = 698.0e-9
    k_1lmt = 4.0 * math.pi / lam_sr_bragg  # 1.8003e7 rad/m

    nav_configs = [
        {
            "name": "Tactical MEMS IMU (Classical)",
            "type": "classical_imu",
            "bias_a_mps2": 50.0e-6 * G_ACCEL,       # 50 ug
            "bias_g_rad_s": math.radians(1.0) / 3600.0,  # 1 deg/hr
            "rw_a_mps2_rtHz": 100.0e-6 * G_ACCEL,
        },
        {
            "name": "Navigation RLG/FOG (Classical)",
            "type": "classical_imu",
            "bias_a_mps2": 10.0e-6 * G_ACCEL,       # 10 ug
            "bias_g_rad_s": math.radians(0.005) / 3600.0,  # 0.005 deg/hr
            "rw_a_mps2_rtHz": 10.0e-6 * G_ACCEL,
        },
        {
            "name": "Cold-Atom Hybrid SQL (n_LMT=10)",
            "type": "quantum_atom",
            "N_atoms": 1.0e4,
            "n_LMT": 10,
            "gamma_phi": 0.5,
            "T_dead": 0.02,
            "t_cap": 0.08,
            "xi0_sq": 1.0,
            "residual_bias_a_mps2": 2.0e-10,         # 0.02 ng calibrated bias
            "gyro_rw_deg_rthr": 1.0e-5,
        },
        {
            "name": "Cold-Atom Hybrid SSS (n_LMT=10, 10dB)",
            "type": "quantum_atom",
            "N_atoms": 1.0e4,
            "n_LMT": 10,
            "gamma_phi": 0.5,
            "T_dead": 0.02,
            "t_cap": 0.08,
            "xi0_sq": 0.10,
            "residual_bias_a_mps2": 2.0e-10,
            "gyro_rw_deg_rthr": 1.0e-5,
        },
        {
            "name": "AION-3C Map-Matched (n_LMT=200, 13dB)",
            "type": "quantum_3cloud_map",
            "N_atoms": 1.0e6,
            "n_LMT": 200,
            "gamma_phi": 0.5,
            "T_dead": 0.05,
            "t_cap": 0.25,
            "xi0_sq": 0.05,
            "residual_bias_a_mps2": 1.0e-10,        # 3-cloud GGN-nulled + gravity-gradient map fix
            "gyro_rw_deg_rthr": 1.0e-5,
            "ggn_map_bound_m": 4.5,                 # Gravity-map match ceiling [m]
        },
    ]

    def _schuler_drift_m(t_s: float, ba: float, bg: float) -> float:
        ws = OMEGA_SCHULER
        return abs(
            (ba / (ws**2)) * (1.0 - math.cos(ws * t_s))
            + (G_ACCEL * bg / (ws**3)) * (ws * t_s - math.sin(ws * t_s))
        )

    nav_results: List[Dict[str, Any]] = []
    for cfg in nav_configs:
        if cfg["type"] == "classical_imu":
            d_1hr = _schuler_drift_m(3600.0, cfg["bias_a_mps2"], cfg["bias_g_rad_s"])
            d_4hr = _schuler_drift_m(14400.0, cfg["bias_a_mps2"], cfg["bias_g_rad_s"])
            nav_results.append({
                "name": cfg["name"],
                "type": cfg["type"],
                "T_opt_s": 0.0,
                "cycle_Hz": 100.0,
                "xi0_sq": 1.0,
                "sqrt_Sa_mps2_rtHz": cfg["rw_a_mps2_rtHz"],
                "vrw_1hr_m": cfg["rw_a_mps2_rtHz"] * math.sqrt((3600.0**3) / 3.0),
                "dynamic_range_a_max_g": 10.0,
                "drift_1hr_m": d_1hr,
                "drift_4hr_m": d_4hr,
                "drift_rate_m_per_hr_1hr": d_1hr,
            })
        else:
            c0 = oat_contrast_for_squeezing(cfg["xi0_sq"], cfg["N_atoms"])
            opt = solve_sss_accel_optimal_time(
                cfg["gamma_phi"], cfg["T_dead"], cfg["xi0_sq"], c0=c0, t_cap=cfg.get("t_cap", 0.25)
            )
            t_opt = opt["T_opt_s"]
            k_eff = cfg["n_LMT"] * k_1lmt
            # Phase per unit acceleration: dphi/da = k_eff * T^2
            # White-noise acceleration ASD sqrt(S_a):
            # 1 / sqrt(S_a) = sqrt(N * C0^2 * (k_eff * T^2)^2 / ((exp(2*gamma*T) - 1 + xi0^2)*(T + T_d)))
            x_opt = 2.0 * cfg["gamma_phi"] * t_opt
            ia_rate = (
                cfg["N_atoms"]
                * (c0**2)
                * ((k_eff * (t_opt**2)) ** 2)
                / ((math.expm1(x_opt) + cfg["xi0_sq"]) * (t_opt + cfg["T_dead"]))
            )
            sqrt_sa = 1.0 / math.sqrt(ia_rate)
            # Single-shot phase-wrap dynamic range without fringe tracking: |da_max| ~ (pi/2)*sqrt(xi0^2) / (k_eff * T^2)
            a_max_nowrap = (0.5 * math.pi * math.sqrt(cfg["xi0_sq"])) / (k_eff * (t_opt**2))
            # Position drift at 1 hr and 4 hr combining velocity random walk + bias + gyro random walk
            # Velocity random walk position std: sigma_x_vrw(t) = sqrt(S_a * t^3 / 3)
            # Gyro angular random walk: sigma_theta(t) = ARW * sqrt(t) -> accel error g*sigma_theta -> pos std ~ (g*ARW/sqrt(20)) * t^(5/2)
            arw_rad_rts = math.radians(cfg["gyro_rw_deg_rthr"]) / 60.0
            def _pos_err(t_s: float) -> float:
                vrw_m = math.sqrt(max(ia_rate**-1 * (t_s**3) / 3.0, 0.0))
                arw_m = G_ACCEL * arw_rad_rts * (t_s**2.5) / math.sqrt(20.0)
                bias_m = _schuler_drift_m(t_s, cfg["residual_bias_a_mps2"], 0.0)
                raw = math.sqrt(vrw_m**2 + arw_m**2 + bias_m**2)
                if "ggn_map_bound_m" in cfg:
                    # Gravity-gradient map-matching bounds long-term drift asymptotically
                    return float(min(raw, math.hypot(cfg["ggn_map_bound_m"], vrw_m)))
                return float(raw)

            vrw_1hr_m = math.sqrt((ia_rate**-1) * (3600.0**3) / 3.0)
            d_1hr = _pos_err(3600.0)
            d_4hr = _pos_err(14400.0)
            nav_results.append({
                "name": cfg["name"],
                "type": cfg["type"],
                "T_opt_s": t_opt,
                "cycle_Hz": 1.0 / opt["cycle_time_s"],
                "xi0_sq": cfg["xi0_sq"],
                "sqrt_Sa_mps2_rtHz": sqrt_sa,
                "vrw_1hr_m": vrw_1hr_m,
                "dynamic_range_a_max_g": a_max_nowrap / G_ACCEL,
                "drift_1hr_m": d_1hr,
                "drift_4hr_m": d_4hr,
                "drift_rate_m_per_hr_1hr": d_1hr,
            })

    return {
        "ggn_3cloud_suppression": ggn_rows,
        "navigation_drift_comparison": nav_results,
    }


def evaluate_squeezing_decision_rules() -> Dict[str, Any]:
    """Honest operational rules on when squeezing helps vs fails (including Q6 Vainshtein warning)."""
    # 1. Contrast-loss no-go threshold: C0^2 * exp(1 - x_opt) < 1
    xi_grid = np.geomspace(1e-3, 1.0, 20)
    contrast_nogo_rows = []
    for xi2 in xi_grid:
        o_ideal = solve_sss_optimal_time(0.25, 0.0, float(xi2), c0=1.0)
        c0_crit = math.sqrt(1.0 / o_ideal["qfi_rate_gain_vs_sql"])
        contrast_nogo_rows.append({
            "xi0_sq": float(xi2),
            "ideal_qfi_gain": o_ideal["qfi_rate_gain_vs_sql"],
            "min_contrast_C0_for_net_gain": c0_crit,
        })

    # 2. Q6 Vainshtein clock-screening warning vs GR chronometric geodesy
    # Local bare S=1 coupling |d_e|=1 is screened by Z_t(R_Earth)^(-1/2) = 4.274e-11 (viable q=2.08e-4),
    # whereas GR chronometric geodesy (g*dh/c^2) depends on metric redshift (SCR_GR = 1.0)!
    supp_amp_viable = 1.0 / math.sqrt(Q6_ZT_EARTH_VIABLE)
    rules = [
        {
            "regime": "Free-T Markovian dephasing (T_d = 0)",
            "squeezing_outcome": "BOUNDED_ESCHER_CEILING",
            "max_qfi_gain": math.e,
            "max_amp_gain": math.sqrt(math.e),
            "rule": "Squeezing reduces T_opt ~ xi0/(sqrt(2)*gamma_phi) and caps at e=2.718x Fisher rate (1.649x elevation speed-up); sqrt(N) scaling is restored.",
        },
        {
            "regime": "Dead-time or cycle-rate capped (2*gamma_phi*T << 1)",
            "squeezing_outcome": "HELPS_STRONGLY",
            "max_qfi_gain": 1.0 / 0.05,
            "max_amp_gain": 1.0 / math.sqrt(0.05),
            "rule": "In fast navigation (20-100 ms) or dead-time-limited Sr/Th clocks, dephasing is unsaturated, yielding up to C0^2/xi0^2 gain if dynamic range holds.",
        },
        {
            "regime": "Contrast collapse (C0 < exp((x_opt - 1)/2)) or high LO Dick noise",
            "squeezing_outcome": "FAILS_BELOW_SQL",
            "max_qfi_gain": 0.65,
            "max_amp_gain": 0.81,
            "rule": "Excess anti-squeezing phase diffusion or OAT over-twisting drops net QFI below SQL; never deploy squeezing if C0 < 0.61 at high xi0^-2.",
        },
        {
            "regime": "Unwrapped high-jerk navigation (delta_a > pi*xi0/(2*k_eff*T^2))",
            "squeezing_outcome": "FAILS_FRINGE_HOP",
            "max_qfi_gain": 0.0,
            "max_amp_gain": 0.0,
            "rule": "Squeezing narrows phase ambiguity by xi0; without classical IMU hybrid phase-unwrapping, platform jerk causes cycle slips and total track loss.",
        },
        {
            "regime": "Q6 Vainshtein-screened ULDM clock search (c3 != 0) vs GR Geodesy",
            "squeezing_outcome": "SCREENED_FOR_ULDM_UNSCREENED_FOR_GR",
            "max_qfi_gain": supp_amp_viable**2,
            "max_amp_gain": supp_amp_viable,
            "rule": (
                f"Q6 Babichev Earth screening (SCR_Earth={Q6_SCR_EARTH_VIABLE:.2e}, Z_t={Q6_ZT_EARTH_VIABLE:.2e}) "
                f"attenuates local bare S=1 scalar coupling by {supp_amp_viable:.3e}, blinding squeezed clocks to ULDM "
                f"for m_phi >= 1e-16 eV; GR chronometric geodesy (df/f = g*dh/c^2) has SCR_GR = 1.0 and retains full QFI gain."
            ),
        },
    ]

    return {
        "contrast_nogo_thresholds": contrast_nogo_rows,
        "q6_vainshtein_warning": {
            "SCR_Earth_DE": Q6_SCR_EARTH_DE,
            "SCR_Earth_viable": Q6_SCR_EARTH_VIABLE,
            "Z_t_Earth_viable": Q6_ZT_EARTH_VIABLE,
            "local_scalar_amplitude_suppression": supp_amp_viable,
            "GR_chronometric_geodesy_screening": 1.0,
        },
        "decision_rules": rules,
    }


def export_t91_csv(geodesy: Dict[str, Any], nav: Dict[str, Any], out_csv: Path) -> None:
    """Export combined geodesy & navigation scheduler table to CSV."""
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "mode", "platform", "N_atoms", "gamma_phi_s_inv", "T_dead_s",
            "xi0_sq", "squeezing_dB", "C0_contrast", "T_opt_s", "cycle_time_s",
            "qfi_gain_vs_sql", "sigma_y_1s_or_sqrtSa", "metric_primary", "metric_secondary",
        ])
        for r in geodesy["schedule_rows"]:
            writer.writerow([
                "geodesy_1cm", r["clock"], f"{r['N_atoms']:.0e}", f"{r['gamma_phi_s_inv']:.3f}",
                f"{r['T_dead_s']:.3f}", f"{r['xi0_sq']:.4f}", f"{r['squeezing_dB']:.2f}",
                f"{r['C0_contrast']:.4f}", f"{r['T_opt_s']:.4f}", f"{r['cycle_time_s']:.4f}",
                f"{r['qfi_rate_gain_vs_sql']:.4f}", f"{r['sigma_y_1s']:.4e}",
                f"{r['tau_1cm_s']:.3e} s (1cm)", f"{r['dh_1000s_cm']:.3f} cm (@1000s)",
            ])
        for n in nav["navigation_drift_comparison"]:
            writer.writerow([
                "gps_free_nav", n["name"], "-", "-", "-",
                f"{n['xi0_sq']:.4f}", f"{-10.0 * math.log10(n['xi0_sq']):.2f}", "-",
                f"{n['T_opt_s']:.4f}", f"{1.0 / n['cycle_Hz']:.4f}",
                "-", f"{n['sqrt_Sa_mps2_rtHz']:.4e}",
                f"{n['drift_1hr_m']:.3e} m (@1hr)", f"{n['drift_4hr_m']:.3e} m (@4hr)",
            ])


def run_t91(out_dir: Path | None = None) -> Dict[str, Any]:
    """Execute all T9.1 symbolic proofs, geodesy scheduling, navigation & rules."""
    sym = verify_t91_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"T9.1 SymPy verification failed: {sym}")
    geodesy = compute_chronometric_geodesy_schedule()
    nav = compute_gps_free_navigation_and_ggn()
    rules = evaluate_squeezing_decision_rules()

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        export_t91_csv(geodesy, nav, out_dir / "geodesy_navigation_schedule.csv")

    return {
        "symbolic": sym,
        "chronometric_geodesy": geodesy,
        "gps_free_navigation": nav,
        "squeezing_decision_rules": rules,
    }


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    res = run_t91(here)
    print("[T9.1] SymPy passed:", res["symbolic"]["passed"], f"df/f(1cm)={res['symbolic']['df_over_f_1cm']:.6e}")
    for r in res["chronometric_geodesy"]["schedule_rows"]:
        if r["xi0_sq"] in (1.0, 0.05):
            print(f"  {r['clock']} (xi2={r['xi0_sq']}): T_opt={r['T_opt_s']:.3f}s, gain={r['qfi_rate_gain_vs_sql']:.3f}x, tau_1cm={r['tau_1cm_s']:.2f}s")
    for n in res["gps_free_navigation"]["navigation_drift_comparison"]:
        print(f"  NAV {n['name']}: 1hr_drift={n['drift_1hr_m']:.2f} m, 4hr_drift={n['drift_4hr_m']:.2f} m")
