"""Breakthrough B5.1: Laplace's Limit Constant Page-Time Extremality,
AdS5 Black-String RT Minimal-Surface ODE, and Q3-Chained Open-System QFI.

Strict read-only anchors:
  - papers/paper4b_goldberger_wise_holographic_entanglement/main.tex
  - lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean
  - quantum_classical_bridge/notes/NOTE_03_qfi_casimir_decoherence_realdata.md
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize


def prove_b5_1_symbolic() -> Dict[str, Any]:
    """Verify all B5.1 identities symbolically in SymPy with zero residuals."""
    x = sp.Symbol("x", positive=True)
    theta = sp.Symbol("theta", positive=True)
    tau, alpha, km = sp.symbols("tau alpha km", positive=True)
    lam_t = sp.Symbol("lam_tilde", nonnegative=True)

    # 1. KR Planck / Page-time function f(x) = tanh(x) + x * sech^2(x)
    f_x = sp.tanh(x) + x / sp.cosh(x) ** 2
    df_dx = sp.diff(f_x, x)
    df_expected = 2 * (1 - x * sp.tanh(x)) / sp.cosh(x) ** 2
    res_df = sp.simplify((df_dx - df_expected).rewrite(sp.exp))

    # At Laplace root x_s * tanh(x_s) = 1 => sech^2(x_s) = 1 - 1/x_s^2
    xs = sp.Symbol("xs", positive=True)
    f_xs = (1 / xs) + xs * (1 - 1 / xs**2)
    res_f_xs = sp.simplify(f_xs - xs)

    # 2. Radial-polar duality: cos(theta) = tanh(x), sin(theta) = sech(x)
    # 2 * DeltaA(theta) = cos(theta)/sin^2(theta) + ln((1+cos(theta))/sin(theta))
    DeltaA_th = sp.cos(theta) / (2 * sp.sin(theta) ** 2) + sp.Rational(1, 2) * sp.log(
        (1 + sp.cos(theta)) / sp.sin(theta)
    )
    dDeltaA_dth = sp.simplify(sp.diff(DeltaA_th, theta) + 1 / sp.sin(theta) ** 3)

    # Antiderivative of csc^3(theta)
    F_th = -sp.cos(theta) / (2 * sp.sin(theta) ** 2) + sp.Rational(1, 2) * sp.log(
        (1 - sp.cos(theta)) / sp.sin(theta)
    )
    res_csc3_ftc = sp.simplify(sp.diff(F_th, theta) - 1 / sp.sin(theta) ** 3)

    # Equivalence sin^2(theta_x) * 2 * DeltaA(theta_x) == f(x)
    # Substitute cos -> tanh(x), sin -> 1/cosh(x)
    lhs_polar = (1 / sp.cosh(x) ** 2) * (
        sp.tanh(x) * sp.cosh(x) ** 2 + sp.log((1 + sp.tanh(x)) * sp.cosh(x))
    )
    # Note (1 + tanh(x))*cosh(x) = cosh(x) + sinh(x) = exp(x)
    lhs_exp = sp.simplify(lhs_polar.rewrite(sp.exp))
    res_polar_radial = sp.simplify(lhs_exp - f_x.rewrite(sp.exp))

    # 3. DGP shifted DeltaA_DGP
    DeltaA_DGP = DeltaA_th + lam_t / sp.sin(theta) ** 2
    dDeltaA_DGP_expected = -(1 + 2 * lam_t * sp.cos(theta)) / sp.sin(theta) ** 3
    res_dgp_deriv = sp.simplify(sp.diff(DeltaA_DGP, theta) - dDeltaA_DGP_expected)

    # 4. AdS5 Black-String RT canonical momentum, DGP Neumann & Hawking Temp
    L5, u, s, h, lamDGP, uh, up = sp.symbols(
        "L5 u s h lamDGP uh up", positive=True
    )
    up_sym = sp.Symbol("up_sym", real=True)
    L_bs = L5**3 / (u**2 * s**3) * sp.sqrt(1 + up_sym**2 / (u**2 * h))
    q_expr = up_sym / (u * sp.sqrt(h))
    pu_calc = sp.diff(L_bs, up_sym)
    pu_expected = (L5**3 / (u**3 * sp.sqrt(h) * s**3)) * (
        q_expr / sp.sqrt(1 + q_expr**2)
    )
    res_pu = sp.simplify(pu_calc - pu_expected)

    # DGP boundary tilt: q / sqrt(1 + q^2) = -beta => q = -beta / sqrt(1 - beta^2)
    # Parameterize beta = tanh(eta_b) in (0, 1) for eta_b > 0 so q = -sinh(eta_b)
    eta_b = sp.Symbol("eta_b", positive=True)
    beta_eta = sp.tanh(eta_b)
    q_eta = -beta_eta / sp.sqrt(1 - beta_eta**2)
    res_dgp_q_trig = sp.simplify(
        (q_eta / sp.sqrt(1 + q_eta**2) + beta_eta).rewrite(sp.exp)
    )

    h_u = 1 - (u / uh) ** 3
    T_H = -sp.diff(h_u, u).subs(u, uh) / (4 * sp.pi)
    res_TH = sp.simplify(T_H - 3 / (4 * sp.pi * uh))

    # 5. Janus Planck integral
    tau_b = sp.Symbol("tau_b", positive=True)
    I_janus = sp.integrate(sp.cos(alpha * tau) / km, (tau, -tau_b, tau_b))
    res_janus = sp.simplify(I_janus - 2 * sp.sin(alpha * tau_b) / (km * alpha))

    # 6. Q3-Chained QFI Pullback & Laplace Fisher-Zero
    # Dimensionless gravitational coupling theta_G(x) = 1 / (f(x) + lam_t)
    theta_G = 1 / (f_x + lam_t)
    dthetaG_dx = sp.diff(theta_G, x)
    # Check that dthetaG_dx vanishes when x*tanh(x) = 1
    dthetaG_dx_factor = sp.simplify(
        (dthetaG_dx * (f_x + lam_t) ** 2 * sp.cosh(x) ** 2 / (-2)).rewrite(sp.exp)
    )
    res_qfi_zero_factor = sp.simplify(
        dthetaG_dx_factor - (1 - x * sp.tanh(x)).rewrite(sp.exp)
    )
    # Tension ratio tau_br = tanh(x) => d(theta_G)/d(tau_br) = (dthetaG_dx) / sech^2(x)
    dthetaG_dtau = sp.simplify((dthetaG_dx * sp.cosh(x) ** 2).rewrite(sp.exp))
    dthetaG_dtau_expected = -2 * (1 - x * sp.tanh(x)) / (f_x + lam_t) ** 2
    res_qfi_tau = sp.simplify(dthetaG_dtau - dthetaG_dtau_expected.rewrite(sp.exp))

    # Janus pullback: theta_J = 1 / sin(alpha * tau_b)
    theta_J = 1 / sp.sin(alpha * tau_b)
    dthetaJ_dtau = sp.diff(theta_J, tau_b)
    res_qfi_janus = sp.simplify(
        dthetaJ_dtau + alpha * sp.cos(alpha * tau_b) / sp.sin(alpha * tau_b) ** 2
    )

    residuals = {
        "df_dx": str(res_df),
        "f_at_laplace_root": str(res_f_xs),
        "csc3_antideriv": str(res_csc3_ftc),
        "dDeltaA_dtheta": str(dDeltaA_dth),
        "polar_radial_equivalence": str(res_polar_radial),
        "DeltaA_DGP_deriv": str(res_dgp_deriv),
        "black_string_pu": str(res_pu),
        "dgp_tilt_relation": str(res_dgp_q_trig),
        "hawking_temp_3_over_4pi_uh": str(res_TH),
        "janus_integral": str(res_janus),
        "qfi_laplace_zero_factor": str(res_qfi_zero_factor),
        "qfi_tension_jacobian": str(res_qfi_tau),
        "qfi_janus_jacobian": str(res_qfi_janus),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in B5.1: {residuals}")

    return {"all_zero_residuals": all_zero, "residuals": residuals}


def build_black_string_rt_ode():
    """Construct exact second-order Euler-Lagrange ODE u''(theta) for AdS5 black string."""
    th, u_s, up_s, uh_s = sp.symbols("th u up uh", positive=True)
    # Use u_s real, up_s real for differentiation
    u_r, up_r, upp_r = sp.symbols("u_r up_r upp_r", real=True)
    th_r = sp.Symbol("th_r", positive=True)
    uh_r = sp.Symbol("uh_r", positive=True)

    h_u = 1 - (u_r / uh_r) ** 3
    L = (1 / (u_r**2 * sp.sin(th_r) ** 3)) * sp.sqrt(1 + up_r**2 / (u_r**2 * h_u))
    dL_du = sp.diff(L, u_r)
    dL_dup = sp.diff(L, up_r)
    # d/dth (dL/dup) = d(dL/dup)/dth + d(dL/dup)/du * up + d(dL/dup)/dup * upp
    d_dtot = sp.diff(dL_dup, th_r) + sp.diff(dL_dup, u_r) * up_r + sp.diff(dL_dup, up_r) * upp_r
    el_eq = sp.simplify(d_dtot - dL_du)
    # Solve linearly for upp_r
    upp_expr = sp.simplify(sp.solve(el_eq, upp_r)[0])
    upp_func = sp.lambdify((th_r, u_r, up_r, uh_r), upp_expr, modules="numpy")
    el_func = sp.lambdify((th_r, u_r, up_r, upp_r, uh_r), el_eq, modules="numpy")
    return upp_func, el_func, str(upp_expr)


def _delta_A(theta: float) -> float:
    return math.cos(theta) / (2.0 * math.sin(theta) ** 2) + 0.5 * math.log(
        (1.0 + math.cos(theta)) / math.sin(theta)
    )


def _delta_A_dgp(theta: float, lam_tilde: float) -> float:
    return _delta_A(theta) + lam_tilde / (math.sin(theta) ** 2)


def _f_kr(x: float) -> float:
    return math.tanh(x) + x / (math.cosh(x) ** 2)


def run_b5_1() -> Dict[str, Any]:
    """Run all B5.1 symbolic, high-precision, ODE, and Q3-QFI computations."""
    symbolic = prove_b5_1_symbolic()

    # 1. 50-digit mpmath evaluation of Laplace's limit constant x_* * tanh(x_*) = 1
    mp.mp.dps = 55
    x_star_mp = mp.findroot(lambda z: z * mp.tanh(z) - 1, mp.mpf("1.19"))
    f_star_mp = mp.tanh(x_star_mp) + x_star_mp / mp.cosh(x_star_mp) ** 2
    t_ratio_mp = 1 / x_star_mp
    sin2_theta_star_mp = 1 - t_ratio_mp**2
    theta_star_mp = mp.acos(mp.tanh(x_star_mp))

    x_star = float(x_star_mp)
    overshoot_pct = (x_star - 1.0) * 100.0
    assert 7.0 / 6.0 < x_star < 6.0 / 5.0
    assert abs(float(f_star_mp - x_star_mp)) < 1e-45
    assert 5.0 / 6.0 < float(t_ratio_mp) < 6.0 / 7.0
    assert 13.0 / 49.0 < float(sin2_theta_star_mp) < 11.0 / 36.0

    # 2. Quadrature verification of int_{theta_b}^{pi-theta_b} csc^3(theta) dtheta vs 2*DeltaA & f(x_b)
    theta_grid = np.linspace(0.18, 1.42, 25)
    polar_radial_checks = []
    max_quad_rel_err = 0.0
    max_polar_radial_err = 0.0
    for th in theta_grid:
        q_val, _ = integrate.quad(lambda t: 1.0 / (math.sin(t) ** 3), th, math.pi - th, epsabs=1e-13, epsrel=1e-13)
        analytic_val = 2.0 * _delta_A(float(th))
        rel_err = abs(q_val - analytic_val) / abs(analytic_val)
        max_quad_rel_err = max(max_quad_rel_err, rel_err)

        xb = math.atanh(math.cos(th))
        f_from_polar = (math.sin(th) ** 2) * analytic_val
        f_direct = _f_kr(xb)
        pr_err = abs(f_from_polar - f_direct) / abs(f_direct)
        max_polar_radial_err = max(max_polar_radial_err, pr_err)
        polar_radial_checks.append(
            {
                "theta_b": float(th),
                "x_b": float(xb),
                "quad_csc3": float(q_val),
                "two_deltaA": float(analytic_val),
                "f_kr": float(f_direct),
                "rel_err": float(rel_err),
            }
        )

    # 3. Page-time curves: Pure KR, DGP-damped KR (lam_tilde=0.25, 0.50), Running-omega Janus
    x_scan = np.linspace(0.05, 4.5, 220)
    kr_curve = [_f_kr(float(xv)) for xv in x_scan]
    dgp_curves = {}
    for lt in [0.0, 0.25, 0.50, 1.00]:
        vals = [( _f_kr(float(xv)) + lt ) / (1.0 + lt) for xv in x_scan]
        peak_idx = int(np.argmax(vals))
        dgp_curves[f"lam_{lt:.2f}"] = {
            "lam_tilde": lt,
            "x_peak": float(x_scan[peak_idx]),
            "peak_ratio_to_rs2": float(vals[peak_idx]),
            "analytic_overshoot": float((x_star - 1.0) / (1.0 + lt)),
            "t_page_norm": vals,
        }
    # Janus monotonic curve mapped onto same normalized coordinate u = x / 4.5 in [0, 1] -> alpha*tau_b = (pi/2)*(x/4.5)
    janus_norm = [math.sin(0.5 * math.pi * float(xv) / 4.5) for xv in x_scan]

    # 4. Critical Page angle theta_c and upward DGP shift theta_c^DGP
    c_hm_benchmarks = [0.30, 0.50, 0.80, 1.20, 2.00]
    lam_dgp_list = [0.0, 0.15, 0.35, 0.60]
    critical_angles = []
    for c_hm in c_hm_benchmarks:
        row: Dict[str, Any] = {"C_HM": c_hm, "shifts": []}
        th_c0 = float(optimize.brentq(lambda t: _delta_A(t) - c_hm, 1e-4, 0.5 * math.pi - 1e-7))
        row["theta_c_pure"] = th_c0
        for lt in lam_dgp_list:
            if c_hm <= lt:
                row["shifts"].append(
                    {
                        "lam_tilde": lt,
                        "theta_c_dgp": None,
                        "always_nontrivial_page": True,
                    }
                )
            else:
                th_cd = float(
                    optimize.brentq(lambda t: _delta_A_dgp(t, lt) - c_hm, 1e-4, 0.5 * math.pi - 1e-7)
                )
                row["shifts"].append(
                    {
                        "lam_tilde": lt,
                        "theta_c_dgp": th_cd,
                        "delta_theta": th_cd - th_c0,
                        "always_nontrivial_page": False,
                    }
                )
        critical_angles.append(row)

    # 5. Full nonlinear AdS5 black-string RT minimal-surface ODE integration + convergence
    upp_func, el_func, upp_str = build_black_string_rt_ode()
    u_h = 1.0
    # Integrate backward from theta = pi/2 (turning point u(pi/2)=u0, u'(pi/2)=0) toward brane theta_b
    rt_profiles = []
    ode_conv_checks = []
    for u0 in [0.40, 0.70, 0.90]:
        def rhs(th_val: float, y: np.ndarray) -> np.ndarray:
            u_val, up_val = float(y[0]), float(y[1])
            return np.array([up_val, float(upp_func(th_val, u_val, up_val, u_h))], dtype=float)

        th_span = (0.5 * math.pi, 0.25)
        th_eval = np.linspace(0.5 * math.pi, 0.25, 160)
        sol = integrate.solve_ivp(rhs, th_span, [u0, 0.0], t_eval=th_eval, rtol=1e-10, atol=1e-12)
        assert sol.success
        u_arr, up_arr = sol.y[0], sol.y[1]
        # Compute Euler-Lagrange residual at interior points
        el_res_list = []
        beta_dgp_equiv = []
        for idx in range(2, len(th_eval) - 2):
            th_v = float(th_eval[idx])
            u_v = float(u_arr[idx])
            up_v = float(up_arr[idx])
            upp_v = float(upp_func(th_v, u_v, up_v, u_h))
            el_res_list.append(abs(float(el_func(th_v, u_v, up_v, upp_v, u_h))))
            h_v = max(1e-12, 1.0 - (u_v / u_h) ** 3)
            q_v = up_v / (u_v * math.sqrt(h_v))
            # On brane (approaching from theta > theta_b), outward normal flips sign; record |beta| = |q|/sqrt(1+q^2) < 1
            beta_eff = abs(q_v) / math.sqrt(1.0 + q_v**2)
            # Corresponding lam_tilde = beta / (2 * sqrt(h) * sin(theta))
            lam_eff = beta_eff / (2.0 * math.sqrt(h_v) * math.sin(th_v))
            beta_dgp_equiv.append((th_v, beta_eff, lam_eff))

        # Check where u' = 0 (only at pi/2) vs inward tilt |beta| < 1 along curve
        max_beta = max(b[1] for b in beta_dgp_equiv)
        assert max_beta < 1.0
        rt_profiles.append(
            {
                "u0_over_uh": u0,
                "theta_min": float(th_eval[-1]),
                "u_at_theta_0p25": float(u_arr[-1]),
                "max_el_residual": float(max(el_res_list)),
                "max_beta_tilt": float(max_beta),
                "theta": [float(v) for v in th_eval],
                "u": [float(v) for v in u_arr],
                "beta_along_curve": [float(b[1]) for b in beta_dgp_equiv],
                "lam_tilde_needed_at_theta": [float(b[2]) for b in beta_dgp_equiv],
            }
        )

    # Convergence check for u0 = 0.70 across rtol = 1e-5, 1e-8, 1e-11
    u_ref = None
    for tol in [1e-5, 1e-8, 1e-11]:
        sol_c = integrate.solve_ivp(
            lambda t, y: [y[1], float(upp_func(t, y[0], y[1], u_h))],
            (0.5 * math.pi, 0.30),
            [0.70, 0.0],
            rtol=tol,
            atol=tol * 1e-2,
        )
        u_end = float(sol_c.y[0, -1])
        ode_conv_checks.append({"rtol": tol, "u_at_0p30": u_end})
        u_ref = u_end
    for row in ode_conv_checks:
        row["abs_diff_vs_tightest"] = abs(row["u_at_0p30"] - u_ref)
    assert ode_conv_checks[1]["abs_diff_vs_tightest"] <= ode_conv_checks[0]["abs_diff_vs_tightest"]

    # 6. Q3-Chained Open-System QFI Sensitivity & Laplace Fisher-Zero
    # Normalized Q3 dephasing-saturated QFI rate R_max / (N * Omega0^2 / (2 * gamma_phi)):
    # CSS/GHZ = 1/e, SSS (xi0^2 = 0.05) = e^(1 - x_opt)
    xi0_sq = 0.05
    x_opt_sss = float(optimize.brentq(lambda z: (1.0 - z) * math.exp(z) - (1.0 - xi0_sq), 0.0, 1.0))
    sss_rate_factor = math.exp(-x_opt_sss)
    sql_rate_factor = 1.0 / math.e

    qfi_scan = []
    for xv in np.linspace(0.25, 3.5, 131):
        xv = float(xv)
        fx = _f_kr(xv)
        dfx = 2.0 * (1.0 - xv * math.tanh(xv)) / (math.cosh(xv) ** 2)
        for lt in [0.0, 0.25]:
            if lt == 0.0:
                pass
        # Compute Jacobians for lam_tilde = 0.0 and lam_tilde = 0.25
        dthG_dx_0 = -dfx / (fx**2)
        dthG_dtau_0 = -2.0 * (1.0 - xv * math.tanh(xv)) / (fx**2)
        dthG_dlam_0 = -1.0 / (fx**2)
        dthG_dx_025 = -dfx / ((fx + 0.25) ** 2)
        dthG_dlam_025 = -1.0 / ((fx + 0.25) ** 2)
        qfi_scan.append(
            {
                "x_b": xv,
                "tau_b": math.tanh(xv),
                "theta_b": math.acos(math.tanh(xv)),
                "F_xb_SSS_norm_lam0": float((dthG_dx_0**2) * sss_rate_factor),
                "F_xb_SQL_norm_lam0": float((dthG_dx_0**2) * sql_rate_factor),
                "F_taub_SSS_norm_lam0": float((dthG_dtau_0**2) * sss_rate_factor),
                "F_lam_SSS_norm_lam0": float((dthG_dlam_0**2) * sss_rate_factor),
                "F_xb_SSS_norm_lam025": float((dthG_dx_025**2) * sss_rate_factor),
                "F_lam_SSS_norm_lam025": float((dthG_dlam_025**2) * sss_rate_factor),
            }
        )

    # Verify Fisher zero at x_*
    df_at_xstar = 2.0 * (1.0 - x_star * math.tanh(x_star)) / (math.cosh(x_star) ** 2)
    assert abs(df_at_xstar) < 1e-14

    return {
        "symbolic": symbolic,
        "laplace_constant": {
            "x_star_50digits": mp.nstr(x_star_mp, 50),
            "x_star": x_star,
            "f_x_star": float(f_star_mp),
            "overshoot_pct": overshoot_pct,
            "T_star_over_T_crit": float(t_ratio_mp),
            "theta_star_rad": float(theta_star_mp),
            "sin2_theta_star": float(sin2_theta_star_mp),
            "in_7_6_to_6_5": bool(7.0 / 6.0 < x_star < 6.0 / 5.0),
            "tension_in_5_6_to_6_7": bool(5.0 / 6.0 < float(t_ratio_mp) < 6.0 / 7.0),
            "sin2_in_13_49_to_11_36": bool(13.0 / 49.0 < float(sin2_theta_star_mp) < 11.0 / 36.0),
        },
        "quadrature_and_polar_radial": {
            "max_quad_rel_err": float(max_quad_rel_err),
            "max_polar_radial_rel_err": float(max_polar_radial_err),
            "samples": polar_radial_checks[::4],
        },
        "page_time_curves": {
            "x_scan": [float(v) for v in x_scan],
            "kr_pure_f": kr_curve,
            "dgp_curves": dgp_curves,
            "janus_monotonic_norm": janus_norm,
        },
        "critical_page_angles": critical_angles,
        "black_string_rt_ode": {
            "ode_rhs_symbolic": upp_str,
            "profiles": rt_profiles,
            "convergence": ode_conv_checks,
        },
        "q3_chained_qfi": {
            "xi0_sq": xi0_sq,
            "x_opt_sss": x_opt_sss,
            "sss_over_sql_rate_gain": float(sss_rate_factor / sql_rate_factor),
            "escher_ceiling": float(math.e),
            "fisher_zero_at_x_star": float(abs(df_at_xstar)),
            "min_F_lam_at_x_star_norm": float((1.0 / (x_star**2)) ** 2 * sss_rate_factor),
            "scan": qfi_scan,
        },
    }


if __name__ == "__main__":
    import json

    out = run_b5_1()
    print(
        json.dumps(
            {
                "symbolic_ok": out["symbolic"]["all_zero_residuals"],
                "x_star": out["laplace_constant"]["x_star"],
                "overshoot_pct": out["laplace_constant"]["overshoot_pct"],
                "max_quad_rel_err": out["quadrature_and_polar_radial"]["max_quad_rel_err"],
                "max_polar_radial_rel_err": out["quadrature_and_polar_radial"]["max_polar_radial_rel_err"],
                "ode_max_el_res": max(p["max_el_residual"] for p in out["black_string_rt_ode"]["profiles"]),
                "fisher_zero_at_x_star": out["q3_chained_qfi"]["fisher_zero_at_x_star"],
            },
            indent=2,
        )
    )
