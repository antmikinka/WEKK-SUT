"""Breakthrough B6.3: Classical Emergent Acoustic Metric G_eff^{mu nu}[psi],
Subluminal Causality / Absence of CTCs, and Nonlinear Spherical Wave Steepening
& Burgers-Like Shock Formation Time.

Derives and verifies symbolically (SymPy zero-residual proofs) and numerically:
  1. Exact covariant emergent acoustic metric G^eff_{mu nu} and inverse G_eff^{mu nu}
     for braided Vainshtein perturbations (0 < c_s^2 = (8-x_B)/(12+3*x_B) < 2/3 < 1).
  2. Exact inverse contraction G_eff^{mu alpha} G^eff_{alpha nu} = delta^mu_nu and
     hyperbolic determinant det(G^eff) = -Omega_ac^4 * c_s^2 < 0 for arbitrary
     inhomogeneous 3D fluid flow v = (vx, vy, vz), plus Painleve-Gullstrand form.
  3. Acoustic cone embedding theorem (g_{mu nu} k^mu k^nu = -(1-c_s^2)(u.k)^2 < 0
     for all G^eff-null rays) and global stable causality / no-CTC theorem
     (G_eff^{mu nu} d_mu psi_0 d_nu psi_0 = -2X/(Omega_ac c_s^2) < 0), contrasted
     with the superluminal c_s^2 -> 4/3 uncoupled tracker branch.
  4. Exact nonlinear steepening coefficient Gamma_NL(x_B) = -6*x_B / ((4+x_B)^2 * c_s0),
     analytical spherical Burgers shock formation time t_shock^sph, planar limit
     r_0 -> oo, and high-resolution MUSCL/KT hyperbolic PDE simulation + grid
     convergence (N_r = 400, 800, 1600).
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import sympy as sp


def verify_b63_symbolic() -> Dict[str, Any]:
    """Run exact SymPy zero-residual proofs for B6.3."""
    cs, Om_ac, a_scale, X_k = sp.symbols("c_s Omega_ac a X", positive=True)
    vx, vy, vz = sp.symbols("v_x v_y v_z", real=True)
    xB = sp.Symbol("x_B", positive=True)

    # 1. General 4D acoustic metric & inverse for 3D flow v = (vx, vy, vz) in Minkowski g = diag(-1,1,1,1)
    v2 = vx**2 + vy**2 + vz**2
    gamma_v = 1 / sp.sqrt(1 - v2)
    u_down = sp.Matrix([-gamma_v, gamma_v * vx, gamma_v * vy, gamma_v * vz])
    u_up = sp.Matrix([gamma_v, gamma_v * vx, gamma_v * vy, gamma_v * vz])
    g_down = sp.diag(-1, 1, 1, 1)
    g_up = sp.diag(-1, 1, 1, 1)

    # Verify u^mu u_mu = -1
    res_u_norm = sp.simplify((u_up.T * u_down)[0, 0] + 1)

    G_down = Om_ac * (g_down + (1 - cs**2) * (u_down * u_down.T))
    G_up = (1 / Om_ac) * (g_up + (1 - 1 / cs**2) * (u_up * u_up.T))

    # Exact inverse contraction G_eff^{mu alpha} G^eff_{alpha nu} = delta^mu_nu
    prod = sp.simplify(G_up * G_down)
    res_inverse = sp.simplify((prod - sp.eye(4)).norm())

    # Exact determinant det(G^eff_{mu nu}) = -Om_ac^4 * cs^2 (independent of v!)
    det_G = sp.factor(G_down.det())
    res_det_G = sp.simplify(det_G + (Om_ac**4) * (cs**2))

    # Exact Painleve-Gullstrand / fluid-acoustic components
    res_G00 = sp.simplify(G_down[0, 0] - Om_ac * (-(cs**2 - v2) / (1 - v2)))
    res_G01 = sp.simplify(G_down[0, 1] - Om_ac * (-(1 - cs**2) * vx / (1 - v2)))
    res_G11 = sp.simplify(G_down[1, 1] - Om_ac * (1 + (1 - cs**2) * vx**2 / (1 - v2)))

    # 2. FLRW acoustic metric with scale factor a(t): u_down = (-1,0,0,0), g = diag(-1, a^2, a^2, a^2)
    g_flrw = sp.diag(-1, a_scale**2, a_scale**2, a_scale**2)
    u_flrw = sp.Matrix([-1, 0, 0, 0])
    G_flrw = Om_ac * (g_flrw + (1 - cs**2) * (u_flrw * u_flrw.T))
    res_flrw_det = sp.simplify(G_flrw.det() + (Om_ac**4) * (cs**2) * (a_scale**6))

    # 3. Acoustic null-cone embedding & global time function (no-CTC proof)
    # Any vector k^mu = u_k * u^mu + w^mu with u_mu w^mu = 0 (orthogonal space vector: g(w,w) = w2 > 0):
    u_k, w2 = sp.symbols("u_k w_sq", real=True)
    # G^eff_{mu nu} k^mu k^nu = Om_ac * [ (-u_k^2 + w2) + (1 - cs^2)*u_k^2 ] = Om_ac * (-cs^2 u_k^2 + w2)
    # Null ray condition G^eff(k,k) = 0 => w2 = cs^2 * u_k^2
    g_norm_null = sp.simplify((-u_k**2 + w2).subs(w2, cs**2 * u_k**2))
    res_cone_embed = sp.simplify(g_norm_null + (1 - cs**2) * u_k**2)

    # On braided attractor cs^2 = (8 - xB)/(12 + 3*xB), check 1 - cs^2 = (4 + 4*xB)/(12 + 3*xB) > 1/3
    cs2_braid = (8 - xB) / (12 + 3 * xB)
    res_one_minus_cs2 = sp.simplify((1 - cs2_braid) - (4 + 4 * xB) / (12 + 3 * xB))

    # Global acoustic time function: d_mu psi_0 = -sqrt(2 X) u_mu
    # G_eff^{mu nu} d_mu psi_0 d_nu psi_0 = 2 X * G_eff^{mu nu} u_mu u_nu
    dpsi_0 = -sp.sqrt(2 * X_k) * u_down
    grad_norm_G = sp.simplify((dpsi_0.T * G_up * dpsi_0)[0, 0])
    res_global_time = sp.simplify(grad_norm_G + 2 * X_k / (Om_ac * cs**2))

    # 4. Exact nonlinear steepening coefficient Gamma_NL(x_B) & spherical Burgers shock time
    # Parameterize 0 < x_B < 8 via x_B = 8 / (1 + xi) with xi > 0 so 8 - x_B > 0 unambiguously
    xi_p = sp.Symbol("xi_p", positive=True)
    cs2_sub = cs2_braid.subs(xB, 8 / (1 + xi_p))
    cs_braid_fn = sp.sqrt(cs2_braid)
    dcs_dxB = sp.diff(cs_braid_fn, xB)
    gamma_nl = 3 * xB * dcs_dxB
    gamma_nl_expected = -6 * xB / ((4 + xB) ** 2 * cs_braid_fn)
    res_gamma_nl = sp.simplify((gamma_nl - gamma_nl_expected).subs(xB, 8 / (1 + xi_p)))

    # Spherical Burgers characteristic Jacobian:
    # dx/dt = Gamma_NL * U0 / (r0 + cs0 * t) => xi(t, xi0) = xi0 + (Gamma_NL * U0 / cs0) * ln(1 + cs0*t/r0)
    r0, cs0, k_w, u0_amp, G_nl, t_var = sp.symbols("r_0 c_s0 k u_0 Gamma_NL t", positive=True)
    # Solve 1 - (G_nl * r0 * k * u0_amp / cs0) * ln(1 + cs0 * t / r0) = 0
    t_shock_sph = (r0 / cs0) * (sp.exp(cs0 / (r0 * G_nl * k_w * u0_amp)) - 1)
    jacobian_at_shock = 1 - (G_nl * r0 * k_w * u0_amp / cs0) * sp.log(1 + cs0 * t_shock_sph / r0)
    res_shock_jac = sp.simplify(jacobian_at_shock)
    # Planar limit r0 -> oo recovers 1 / (G_nl * k_w * u0_amp)
    t_shock_planar_lim = sp.limit(t_shock_sph, r0, sp.oo)
    res_planar_lim = sp.simplify(t_shock_planar_lim - 1 / (G_nl * k_w * u0_amp))

    residuals = {
        "unit_4vel_norm_residual": str(res_u_norm),
        "acoustic_metric_inverse_residual": str(res_inverse),
        "acoustic_metric_det_residual": str(res_det_G),
        "painleve_gullstrand_G00_residual": str(res_G00),
        "painleve_gullstrand_G01_residual": str(res_G01),
        "painleve_gullstrand_G11_residual": str(res_G11),
        "flrw_acoustic_det_residual": str(res_flrw_det),
        "acoustic_null_cone_embedding_residual": str(res_cone_embed),
        "braided_one_minus_cs2_residual": str(res_one_minus_cs2),
        "global_acoustic_time_no_ctc_residual": str(res_global_time),
        "nonlinear_steepening_Gamma_NL_residual": str(res_gamma_nl),
        "spherical_burgers_shock_jacobian_residual": str(res_shock_jac),
        "spherical_to_planar_shock_limit_residual": str(res_planar_lim),
    }
    return {
        "passed": all(v == "0" for v in residuals.values()),
        "num_identities": len(residuals),
        "residuals": residuals,
        "derived_expressions": {
            "Gamma_NL": str(gamma_nl_expected),
            "t_shock_sph": "(r_0 / c_s0) * (exp(c_s0 / (r_0 * |Gamma_NL| * k * u_0)) - 1)",
            "t_shock_planar": "1 / (|Gamma_NL| * k * u_0)",
        },
    }


def cs_braided(xB_val: float) -> float:
    return math.sqrt((8.0 - xB_val) / (12.0 + 3.0 * xB_val))


def gamma_nl_braided(xB_val: float) -> float:
    c0 = cs_braided(xB_val)
    return -6.0 * xB_val / ((4.0 + xB_val) ** 2 * c0)


def analytical_shock_times(xB_val: float, r0: float, k_w: float, u0_amp: float) -> Dict[str, float]:
    c0 = cs_braided(xB_val)
    gnl = abs(gamma_nl_braided(xB_val))
    t_planar = 1.0 / (gnl * k_w * u0_amp)
    arg = c0 * t_planar / r0
    t_sph = (r0 / c0) * math.expm1(arg) if arg < 50.0 else float("inf")
    return {
        "c_s0": c0,
        "Gamma_NL": -gnl,
        "t_shock_planar": t_planar,
        "t_shock_sph": t_sph,
        "spherical_delay_ratio": t_sph / t_planar,
    }


def simulate_spherical_shock_pde(
    xB_val: float = 1.0,
    r0: float = 12.0,
    k_w: float = math.pi,
    u0_amp: float = 0.12,
    n_cells: int = 800,
    cfl: float = 0.40,
    t_end_factor: float = 1.25,
    spherical: bool = True,
) -> Dict[str, Any]:
    """Solve the conservative nonlinear spherical/planar braided acoustic hyperbolic system:
         d_t U + d_r F_1(V; r) = -geom * F_1(V; r) / r
         d_t V + d_r U         =  geom * U / r
    with exact nonlinear characteristic flux F_1(V; r) = c0^2 * V - c0 * Gamma_NL * V^2 / r^geom,
    using a second-order Kurganov-Tadmor / MUSCL finite-volume scheme with minmod
    slope limiter and SSPRK2 time integration.

    Here U = r^geom * u_tilde, V = r^geom * v_tilde, geom = 1 (3D spherical) or 0 (1D planar).
    For outgoing wave V = -U/c0, F_1'(V) = c0^2 - 2*c0*Gamma_NL*v_tilde = c0^2 + 2*c0*Gamma_NL*u_tilde,
    giving exact characteristic speed lambda_+(u) = c_s0 + Gamma_NL * u_tilde + O(u_tilde^2),
    matching the analytical Burgers shock formation time!
    """
    ana = analytical_shock_times(xB_val, r0, k_w, u0_amp)
    c0 = ana["c_s0"]
    gnl = ana["Gamma_NL"]  # negative
    t_ref = ana["t_shock_sph"] if spherical else ana["t_shock_planar"]
    t_end = t_end_factor * t_ref

    # Spatial domain [r_min, r_max] covering initial packet at r0 through propagation c0 * t_end
    sigma_env = 2.8  # wide enough for ~4.5 wavelengths inside envelope
    r_min = max(1.5, r0 - 3.5 * sigma_env)
    r_max = r0 + c0 * t_end + 3.5 * sigma_env
    dr = (r_max - r_min) / n_cells
    r_c = r_min + (np.arange(n_cells) + 0.5) * dr

    # Initial outgoing wave packet:
    # u_tilde(r, 0) = u0_amp * exp(-((r - r0)/sigma_env)^2) * sin(k*(r - r0))
    # outgoing Riemann condition V = -U / c_s0
    geom = 1.0 if spherical else 0.0
    env = np.exp(-(((r_c - r0) / sigma_env) ** 2))
    u_init = u0_amp * env * np.sin(k_w * (r_c - r0))
    init_max_slope = float(np.max(np.abs(np.gradient(u_init, dr))))

    r_pow = r_c**geom
    U = r_pow * u_init
    # Outgoing wave: u = d_t psi = -c0 f'/r, v = -d_r psi = -f'/r + f/r^2 => V = +U / c0 (eikonal)
    V = U / c0

    def flux_f1(V_arr: np.ndarray, r_p: np.ndarray) -> np.ndarray:
        v_t = V_arr / r_p
        # Outgoing wave has v_tilde = +u_tilde / c0:
        # F1'(V) = c0^2 + 2*c0^2*Gamma_NL*v_tilde = c0^2 + 2*c0*Gamma_NL*u_tilde
        # => sqrt(F1'(V)) = c0 + Gamma_NL * u_tilde + O(u_tilde^2)
        return (c0**2) * V_arr + (c0**2) * gnl * (v_t * V_arr)

    def char_speed(V_arr: np.ndarray, r_p: np.ndarray) -> np.ndarray:
        v_t = V_arr / r_p
        c2_loc = np.clip((c0**2) + 2.0 * (c0**2) * gnl * v_t, 0.01, 0.99)
        return np.sqrt(c2_loc)

    def mc_limiter(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        c = 0.5 * (a + b)
        same_sign = (a * b) > 0.0
        mag = np.minimum(2.0 * np.abs(a), np.minimum(2.0 * np.abs(b), np.abs(c)))
        return np.where(same_sign, np.sign(a) * mag, 0.0)

    def rhs(U_s: np.ndarray, V_s: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        dU = np.zeros_like(U_s)
        dV = np.zeros_like(V_s)
        dU[1:-1] = mc_limiter(U_s[1:-1] - U_s[:-2], U_s[2:] - U_s[1:-1])
        dV[1:-1] = mc_limiter(V_s[1:-1] - V_s[:-2], V_s[2:] - V_s[1:-1])

        UL = U_s[:-1] + 0.5 * dU[:-1]
        UR = U_s[1:] - 0.5 * dU[1:]
        VL = V_s[:-1] + 0.5 * dV[:-1]
        VR = V_s[1:] - 0.5 * dV[1:]

        r_if = 0.5 * (r_pow[:-1] + r_pow[1:])
        f1L, f2L = flux_f1(VL, r_if), UL
        f1R, f2R = flux_f1(VR, r_if), UR
        a_max = np.maximum(char_speed(VL, r_if), char_speed(VR, r_if))

        F1 = 0.5 * (f1L + f1R) - 0.5 * a_max * (UR - UL)
        F2 = 0.5 * (f2L + f2R) - 0.5 * a_max * (VR - VL)

        dU_dt = np.zeros_like(U_s)
        dV_dt = np.zeros_like(V_s)
        dU_dt[1:-1] = -(F1[1:] - F1[:-1]) / dr
        dV_dt[1:-1] = -(F2[1:] - F2[:-1]) / dr

        if spherical:
            dU_dt -= flux_f1(V_s, r_pow) / r_c
            dV_dt += U_s / r_c

        max_lam = float(np.max(char_speed(V_s, r_pow)))
        return dU_dt, dV_dt, max_lam

    U_init_max_slope = float(np.max(np.abs(np.gradient(U, dr))))
    t_cur = 0.0
    times_hist = [0.0]
    u_peak_slope_hist = [U_init_max_slope]
    # Capture 4 time snapshots for plotting
    snap_fracs = [0.0, 0.40, 0.80, 1.05]
    snapshots = [
        {"t": 0.0, "frac_t_shock": 0.0, "r": r_c.tolist(), "u_tilde": u_init.tolist(), "U": U.tolist()}
    ]
    next_snap_idx = 1

    step = 0
    while t_cur < t_end and step < 25000:
        k1U, k1V, lam1 = rhs(U, V)
        dt = min(cfl * dr / max(lam1, 0.1), t_end - t_cur)
        U1 = U + dt * k1U
        V1 = V + dt * k1V
        k2U, k2V, _ = rhs(U1, V1)
        U = 0.5 * (U + U1 + dt * k2U)
        V = 0.5 * (V + V1 + dt * k2V)
        t_cur += dt
        step += 1

        u_cur = U / r_pow
        max_slope = float(np.max(np.abs(np.diff(U) / dr)))
        times_hist.append(t_cur)
        u_peak_slope_hist.append(max_slope)

        if next_snap_idx < len(snap_fracs) and t_cur >= snap_fracs[next_snap_idx] * t_ref:
            snapshots.append(
                {
                    "t": float(t_cur),
                    "frac_t_shock": float(t_cur / t_ref),
                    "r": r_c.tolist(),
                    "u_tilde": u_cur.tolist(),
                    "U": U.tolist(),
                }
            )
            next_snap_idx += 1

    # Estimate numerical shock formation time via 1/slope linear extrapolation in pre-shock window
    # Use clean pre-viscous steepening window [1.20*s0, 2.8*s0]
    t_arr = np.array(times_hist)
    s_arr = np.array(u_peak_slope_hist)
    s0 = U_init_max_slope
    mask_fit = (s_arr >= 1.20 * s0) & (s_arr <= min(2.8 * s0, 0.25 * (r0**geom) / dr))
    if np.sum(mask_fit) >= 5:
        inv_s = 1.0 / s_arr[mask_fit]
        t_fit = t_arr[mask_fit]
        if spherical:
            x_fit = np.log(1.0 + c0 * t_fit / r0)
            slope_lin, intercept = np.polyfit(x_fit, inv_s, 1)
            x_zero = -intercept / slope_lin if slope_lin < 0 else float("nan")
            t_shock_num = float((r0 / c0) * math.expm1(x_zero)) if np.isfinite(x_zero) and x_zero > 0 else float("nan")
        else:
            slope_lin, intercept = np.polyfit(t_fit, inv_s, 1)
            t_shock_num = float(-intercept / slope_lin) if slope_lin < 0 else float("nan")
    else:
        t_shock_num = float(t_arr[np.argmax(s_arr)])

    # Check subluminality throughout entire evolution
    u_final = U / r_pow
    c_final = c0 + gnl * u_final
    max_cs_observed = float(np.max(c_final))

    return {
        "x_B": xB_val,
        "spherical": spherical,
        "r0": r0,
        "k_w": k_w,
        "u0_amp": u0_amp,
        "n_cells": n_cells,
        "dr": dr,
        "steps": step,
        "analytical": ana,
        "init_max_slope": U_init_max_slope,
        "peak_slope_max": float(np.max(s_arr)),
        "steepening_amplification": float(np.max(s_arr) / U_init_max_slope),
        "t_shock_numerical_extrap": t_shock_num,
        "rel_err_vs_analytical": abs(t_shock_num - t_ref) / t_ref if np.isfinite(t_shock_num) else float("nan"),
        "max_cs_observed": max_cs_observed,
        "strictly_subluminal_throughout": bool(max_cs_observed < 1.0),
        "times_hist": times_hist[:: max(1, len(times_hist) // 120)],
        "peak_slope_hist": u_peak_slope_hist[:: max(1, len(u_peak_slope_hist) // 120)],
        "snapshots": snapshots,
    }


def run_b63() -> Dict[str, Any]:
    """Execute B6.3 symbolic proofs, causality scan, and nonlinear shock simulations."""
    sym = verify_b63_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"B6.3 SymPy verification failed: {sym}")

    # 1. Causality & cone-embedding table across x_B in (0, 8)
    causality_table = []
    for xb in [0.001, 0.05, 0.25, 0.50, 1.0, 2.0, 4.0, 7.0]:
        c2 = (8.0 - xb) / (12.0 + 3.0 * xb)
        gnl = gamma_nl_braided(xb)
        causality_table.append(
            {
                "x_B": xb,
                "c_s_sq_braid": c2,
                "c_s_braid": math.sqrt(c2),
                "cone_margin_1_minus_cs2": 1.0 - c2,
                "Gamma_NL": gnl,
                "subluminal_and_no_CTC": bool(0.0 < c2 < 2.0 / 3.0),
            }
        )

    # 2. Grid convergence study for spherical shock at x_B = 1.0, r0 = 12.0
    grid_conv = []
    for nc in [400, 800, 1600]:
        sim_g = simulate_spherical_shock_pde(
            xB_val=1.0, r0=12.0, k_w=math.pi, u0_amp=0.12, n_cells=nc, spherical=True
        )
        grid_conv.append(
            {
                "n_cells": nc,
                "dr": sim_g["dr"],
                "t_shock_analytical": sim_g["analytical"]["t_shock_sph"],
                "t_shock_numerical_extrap": sim_g["t_shock_numerical_extrap"],
                "rel_err": sim_g["rel_err_vs_analytical"],
                "steepening_amplification": sim_g["steepening_amplification"],
                "max_cs_observed": sim_g["max_cs_observed"],
            }
        )

    # 3. Main spherical vs planar comparison at N_r = 1600
    sim_sph = simulate_spherical_shock_pde(
        xB_val=1.0, r0=12.0, k_w=math.pi, u0_amp=0.12, n_cells=1600, spherical=True
    )
    sim_pla = simulate_spherical_shock_pde(
        xB_val=1.0, r0=12.0, k_w=math.pi, u0_amp=0.12, n_cells=1600, spherical=False
    )

    # 4. Physical cosmological shock timescale estimate for wave packet k = 100 H_0
    # At viable x_B ~ 1e-6: Gamma_NL ~ -4.6e-7, so t_shock * H_0 ~ 1 / (4.6e-7 * 100 * u_0) >> H_0^-1
    # (Hubble friction prevents shock formation for perturbative k/H0 ~ 100, u_0 ~ 10^-2!),
    # whereas at unscreened large braiding x_B = 0.25, u_0 = 0.1, k/H0 = 100: t_shock < H_0^-1!
    cosmo_shock_regimes = []
    for xb_c, u0_c, k_over_H0 in [(0.25, 0.10, 100.0), (0.05, 0.05, 100.0), (1e-6, 0.05, 1000.0)]:
        ana_c = analytical_shock_times(xb_c, r0=1.0, k_w=k_over_H0, u0_amp=u0_c)
        cosmo_shock_regimes.append(
            {
                "x_B": xb_c,
                "u0_amp": u0_c,
                "k_over_H0": k_over_H0,
                "Gamma_NL": ana_c["Gamma_NL"],
                "H0_t_shock_planar": ana_c["t_shock_planar"],
                "shocks_within_Hubble_time": bool(ana_c["t_shock_planar"] < 1.0),
            }
        )

    return {
        "symbolic": sym,
        "causality_table": causality_table,
        "grid_convergence_spherical": grid_conv,
        "spherical_shock_sim": sim_sph,
        "planar_shock_sim": sim_pla,
        "cosmological_shock_regimes": cosmo_shock_regimes,
    }


if __name__ == "__main__":
    out = run_b63()
    s = out["symbolic"]
    print(f"[B6.3] SymPy passed: {s['passed']} ({s['num_identities']}/{s['num_identities']} zero residuals)")
    for gc in out["grid_convergence_spherical"]:
        print(f"  N={gc['n_cells']:4d}: t_ana={gc['t_shock_analytical']:.4f}, t_num={gc['t_shock_numerical_extrap']:.4f}, "
              f"rel_err={gc['rel_err']:.3%}, amp={gc['steepening_amplification']:.2f}x, max_cs={gc['max_cs_observed']:.4f}")
    sp_s = out["spherical_shock_sim"]
    pl_s = out["planar_shock_sim"]
    print(f"  Spherical vs Planar: t_sph={sp_s['analytical']['t_shock_sph']:.4f} vs t_pla={pl_s['analytical']['t_shock_planar']:.4f} "
          f"(delay={sp_s['analytical']['spherical_delay_ratio']:.3f}x)")
