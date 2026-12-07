"""Breakthrough B5.3: Backreacted Liu-Mezei Entanglement c-Function across
Delta in (2, 3) (Chaining Q1) and Exact Classical Plateau Soap-Film /
Catenoid Collapse Isomorphism.

Strict read-only anchors:
  - papers/paper4b_goldberger_wise_holographic_entanglement/main.tex
  - lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean
  - quantum_classical_bridge/notes/NOTE_01_spectral_kovacic_susy_wkb.md

Honest Epistemic Scope:
  Classical Plateau soap-film geometry shares the exact area functional ratio
  f(x) = tanh(x) + x*sech^2(x), fold condition x_* tanh(x_*) = 1, and
  connected-to-disconnected phase exchange, but is strictly a 3D Euclidean
  capillary phenomenon with no Hilbert space, unitarity, or 4D DGP gravity.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import sympy as sp
from scipy import integrate, linalg, optimize


def prove_b5_3_symbolic() -> Dict[str, Any]:
    """Verify all B5.3 Liu-Mezei DFGK & Plateau catenoid proofs in SymPy."""
    R, z, eps, c2, aUV, s0 = sp.symbols("R z eps c2 aUV s0", positive=True)
    kap5sq, v0, k, g, B, Delta = sp.symbols("kap5sq v0 k gamma B Delta", positive=True)

    # 1. Liu-Mezei operator c4(R) = (R^2 S'' - R S')/8 locks pure AdS5 sphere to aUV
    S_ads = c2 * R**2 / eps**2 - 4 * aUV * sp.log(2 * R / eps) + s0
    c4_ads = sp.simplify((R**2 * sp.diff(S_ads, R, 2) - R * sp.diff(S_ads, R)) / 8)
    res_lm_lock = sp.simplify(c4_ads - aUV)

    # 2. Exact FTC sphere integrals at Delta = 5/2 (gamma = 3)
    phi_s = sp.Symbol("phi_s", real=True)
    # Via trig substitution z = R * sin(phi_s), dz = R * cos(phi_s) dphi_s on [0, pi/2]
    I1 = sp.integrate(R * sp.cos(phi_s) * R * sp.cos(phi_s), (phi_s, 0, sp.pi / 2))
    I2 = sp.integrate((R * sp.sin(phi_s)) ** 2 * R * sp.cos(phi_s) * R * sp.cos(phi_s), (phi_s, 0, sp.pi / 2))
    I3 = sp.integrate((2 * R**2 + (R * sp.sin(phi_s)) ** 2) * R**2 * sp.cos(phi_s) ** 2, (phi_s, 0, sp.pi / 2))
    # Also verify FTC antiderivatives directly: G'(z) = sqrt(R^2-z^2), H'(z) = z^2 sqrt(R^2-z^2)
    G_ftc = (z * sp.sqrt(R**2 - z**2) + R**2 * sp.asin(z / R)) / 2
    H_ftc = -z * (R**2 - z**2) * sp.sqrt(R**2 - z**2) / 4 + (R**2 / 8) * (
        z * sp.sqrt(R**2 - z**2) + R**2 * sp.asin(z / R)
    )
    res_I1 = sp.simplify(I1 - sp.pi * R**2 / 4)
    res_I2 = sp.simplify(I2 - sp.pi * R**4 / 16)
    res_I3 = sp.simplify(I3 - 9 * sp.pi * R**4 / 16)
    # Verify H'(z) = z^2 * sqrt(R^2 - z^2) assuming 0 < z < R (parameterize z = R*sin(phi_s) on (0, pi/2)):
    w_pos = sp.Symbol("w_pos", positive=True)
    dH_expr = sp.diff(H_ftc, z).subs(sp.sqrt(R**2 - z**2), w_pos).subs(sp.sqrt(1 - z**2 / R**2), w_pos / R)
    res_H_ftc = sp.simplify((dH_expr - z**2 * w_pos).subs(R**2, w_pos**2 + z**2))

    # 3. Coordinate invariance at Delta = 5/2: proper-distance vs Fefferman-Graham
    eta0 = kap5sq * v0**2 / 12
    dS_prop = -8 * aUV * eta0 * k**3 / R * (9 * sp.pi * R**4 / 16)
    dS_fg = -8 * aUV * (sp.Rational(9, 4) * eta0 * k**3 * R) * (sp.pi * R**2 / 4)
    dS_expected = -sp.Rational(3, 8) * sp.pi * aUV * kap5sq * v0**2 * (k * R) ** 3
    res_gauge_prop = sp.simplify(dS_prop - dS_expected)
    res_gauge_fg = sp.simplify(dS_fg - dS_expected)

    c4_dfgk = aUV + sp.simplify((R**2 * sp.diff(dS_expected, R, 2) - R * sp.diff(dS_expected, R)) / 8)
    c4_dfgk_expected = aUV * (1 - sp.Rational(9, 64) * sp.pi * kap5sq * v0**2 * (k * R) ** 3)
    res_c4_dfgk = sp.simplify(c4_dfgk - c4_dfgk_expected)

    # 4. General Delta in (2, 3) => gamma = 2*(4 - Delta) in (2, 4) exact Beta/Gamma formula
    # int_0^R (2R^2+z^2) z^{gamma-3} sqrt(R^2-z^2) dz = 3*sqrt(pi)*gamma*R^{gamma+1}*Gamma(gamma/2-1)/(8*Gamma((gamma+3)/2))
    I_gen = 3 * sp.sqrt(sp.pi) * g * R ** (g + 1) * sp.gamma(g / 2 - 1) / (8 * sp.gamma((g + 3) / 2))
    dS_gen = -8 * aUV * eta0 * k**g / R * I_gen
    dc4_gen = sp.simplify(
        sp.expand_func((R**2 * sp.diff(dS_gen, R, 2) - R * sp.diff(dS_gen, R)) / 8)
    )
    dc4_gen_expected = (
        -sp.sqrt(sp.pi) * aUV * g * kap5sq * v0**2 * (k * R) ** g * sp.gamma(g / 2 + 1)
        / (8 * sp.gamma((g + 3) / 2))
    )
    res_dc4_gen = sp.simplify(sp.expand_func(dc4_gen - dc4_gen_expected))
    res_dc4_gen_at3 = sp.simplify(dc4_gen_expected.subs(g, 3) - (c4_dfgk_expected - aUV))

    # Crossover at Delta = 3 (gamma = 2) for pure power law R^gamma:
    dS_pow = -B * R ** (2 * (4 - Delta))
    dc4_pow = sp.simplify((R**2 * sp.diff(dS_pow, R, 2) - R * sp.diff(dS_pow, R)) / 8)
    res_delta3_zero = sp.simplify(dc4_pow.subs(Delta, 3))

    # Q1 conformal shift breaking in DFGK: 5V - 3 phi V' != 0
    phi_s, u_s = sp.symbols("phi_s u_s", positive=True)
    V_dfgk = -6 * k**2 / kap5sq + sp.Rational(1, 2) * u_s * (u_s - 4 * k) * phi_s**2 - (kap5sq * u_s**2 / 6) * phi_s**4
    shift_cond = sp.simplify(5 * V_dfgk - 3 * phi_s * sp.diff(V_dfgk, phi_s))
    assert shift_cond != 0  # Conformal shift symmetry is explicitly broken

    # 5. Classical Plateau Soap-Film Catenoid Isomorphism
    u_cat = sp.Symbol("u_cat", real=True)
    x_cat, rmin = sp.symbols("x_cat rmin", positive=True)
    r_cat = rmin * sp.cosh(u_cat)
    rp_cat = sp.diff(r_cat, u_cat) / rmin  # dr/dz where z = rmin * u_cat
    rpp_cat = sp.diff(rp_cat, u_cat) / rmin
    # Beltrami first integral r / sqrt(1 + (r')^2) = rmin
    res_beltrami = sp.simplify(r_cat / sp.sqrt(1 + rp_cat**2) - rmin)
    # 2nd-order EL equation r * r'' - (1 + (r')^2) = 0
    res_cat_ode = sp.simplify(r_cat * rpp_cat - (1 + rp_cat**2))

    # Area ratio A_cat / A_disks = (2*pi*rmin^2 * int_{-x}^x cosh^2 u du) / (2*pi*(rmin*cosh x)^2)
    A_cat = 2 * sp.pi * rmin**2 * sp.integrate(sp.cosh(u_cat) ** 2, (u_cat, -x_cat, x_cat))
    A_disks = 2 * sp.pi * (rmin * sp.cosh(x_cat)) ** 2
    f_x = sp.tanh(x_cat) + x_cat / sp.cosh(x_cat) ** 2
    res_area_iso = sp.simplify((A_cat / A_disks - f_x).rewrite(sp.exp))

    # Fold condition d(alpha)/dx = 0 where alpha(x) = x / cosh(x)
    alpha_x = x_cat / sp.cosh(x_cat)
    dalpha_dx = sp.diff(alpha_x, x_cat)
    dalpha_expected = (1 - x_cat * sp.tanh(x_cat)) / sp.cosh(x_cat)
    res_alpha_fold = sp.simplify((dalpha_dx - dalpha_expected).rewrite(sp.exp))

    # Second-variation Jacobi operator & Poschl-Teller nu=1 zero mode (chaining Q1!)
    eta = sp.Function("eta")(u_cat)
    eps_s = sp.Symbol("eps_s", real=True)
    r_pert = sp.cosh(u_cat) + eps_s * eta
    L_cat = r_pert * sp.sqrt(1 + sp.diff(r_pert, u_cat) ** 2)
    L2 = sp.series(L_cat, eps_s, 0, 3).coeff(eps_s, 2)
    jac_eta = sp.simplify(sp.diff(L2, eta) - sp.diff(sp.diff(L2, sp.diff(eta, u_cat)), u_cat))
    eta0_cat = sp.cosh(u_cat) - u_cat * sp.sinh(u_cat)
    res_jac_eta0 = sp.simplify(jac_eta.subs(eta, eta0_cat).doit())

    # Self-adjoint Poschl-Teller nu=1 form psi = eta / cosh(u) -> -psi'' - 2*sech^2(u)*psi = 0 for psi0 = 1 - u*tanh(u)
    psi0 = 1 - u_cat * sp.tanh(u_cat)
    res_pt_jac = sp.simplify(-sp.diff(psi0, u_cat, 2) - 2 * sp.sech(u_cat) ** 2 * psi0)
    # Also exact link psi0(x) == (cosh^2(x)/2) * f'(x)
    res_psi0_fprime = sp.simplify(
        (psi0.subs(u_cat, x_cat) - (sp.cosh(x_cat) ** 2 / 2) * sp.diff(f_x, x_cat)).rewrite(sp.exp)
    )

    residuals = {
        "liu_mezei_ads5_lock": str(res_lm_lock),
        "sphere_integral_1": str(res_I1),
        "sphere_integral_z2": str(res_I2),
        "sphere_integral_combined": str(res_I3),
        "sphere_H_ftc": str(res_H_ftc),
        "dfgk_proper_gauge": str(res_gauge_prop),
        "dfgk_fg_gauge": str(res_gauge_fg),
        "dfgk_c4_delta_2p5": str(res_c4_dfgk),
        "dfgk_general_delta_c4": str(res_dc4_gen),
        "dfgk_general_at_gamma3": str(res_dc4_gen_at3),
        "delta3_crossover_zero": str(res_delta3_zero),
        "catenoid_beltrami": str(res_beltrami),
        "catenoid_ode": str(res_cat_ode),
        "catenoid_area_equals_f_kr": str(res_area_iso),
        "catenoid_fold_laplace": str(res_alpha_fold),
        "catenoid_jacobi_zero_mode": str(res_jac_eta0),
        "catenoid_pt_nu1_zero_mode": str(res_pt_jac),
        "psi0_equals_cosh2_fprime_half": str(res_psi0_fprime),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in B5.3: {residuals}")

    return {
        "all_zero_residuals": all_zero,
        "residuals": residuals,
        "q1_conformal_shift_broken_nonzero": True,
    }


def _solve_dfgk_nonlinear_rt(
    R_target: float, delta_dim: float, eta0: float, k: float = 1.0, eps_uv: float = 0.015
) -> Tuple[float, float]:
    """Solve the full nonlinear DFGK RT minimal surface ODE z(r) with z(0)=z0, z'(0)=0
    via shooting for z(R_target) = eps_uv, returning (S_DFGK_norm, S_AdS5_norm).

    Metric: ds^2 = (1/(k z)^2) [dz^2 + W(z)(-dt^2 + dr^2 + r^2 dOmega_2^2)],
            W(z) = exp(-2 * eta0 * (k z)^gamma), gamma = 2*(4 - Delta).
    """
    gamma = 2.0 * (4.0 - delta_dim)

    def integrate_for_z0(z0: float, eta_val: float) -> Tuple[float, float]:
        def w_fun(zv: float) -> Tuple[float, float]:
            if eta_val == 0.0 or zv <= 0.0:
                return 1.0, 0.0
            arg = -2.0 * eta_val * ((k * zv) ** gamma)
            wv = math.exp(arg)
            dwdz = wv * (-2.0 * eta_val * gamma * (k**gamma) * (zv ** (gamma - 1.0)))
            return wv, dwdz

        def rhs(rv: float, y: np.ndarray) -> np.ndarray:
            zv, zp, _ = float(y[0]), float(y[1]), float(y[2])
            if zv <= 1e-7:
                return np.array([zp, 0.0, 0.0])
            wv, dwdz = w_fun(zv)
            s_sq = zp * zp + wv
            zpp = (
                -(2.0 / max(rv, 1e-12)) * zp * (s_sq / wv)
                - (3.0 / zv) * s_sq
                + (dwdz / wv) * (1.5 * wv + 2.0 * zp * zp)
            )
            dS = 8.0 * (rv**2) * wv / ((k * zv) ** 3) * math.sqrt(s_sq)
            return np.array([zp, zpp, dS], dtype=float)

        w0, dw0 = w_fun(z0)
        r_init = 1e-4
        zpp0 = -w0 / z0 + 0.5 * dw0
        S0 = 8.0 * (r_init**3 / 3.0) * (w0**1.5) / ((k * z0) ** 3)
        y0 = np.array([z0 + 0.5 * zpp0 * r_init**2, zpp0 * r_init, S0], dtype=float)

        def hit_uv(rv: float, y: np.ndarray) -> float:
            return float(y[0] - eps_uv)

        hit_uv.terminal = True
        hit_uv.direction = -1.0

        sol = integrate.solve_ivp(
            rhs,
            (r_init, R_target * 2.5),
            y0,
            events=hit_uv,
            rtol=1e-12,
            atol=1e-14,
        )
        if len(sol.t_events[0]) == 0:
            return float("nan"), float("nan")
        r_end = float(sol.t_events[0][0])
        area_norm = float(sol.y_events[0][0][2])
        return r_end, area_norm

    def shoot(eta_val: float) -> float:
        # Find z0 such that r_end(z0) == R_target
        z_lo = max(eps_uv * 2.0, 0.3 * R_target)
        z_hi = 1.8 * R_target
        z0_sol = optimize.brentq(lambda zz: integrate_for_z0(zz, eta_val)[0] - R_target, z_lo, z_hi, xtol=1e-12)
        _, area_val = integrate_for_z0(float(z0_sol), eta_val)
        return area_val

    s_dfgk = shoot(eta0)
    s_ads = shoot(0.0)
    return s_dfgk, s_ads


def _dc4_dfgk_analytic(R: float, delta_dim: float, kap5sq_v0sq: float, k: float = 1.0) -> float:
    gamma = 2.0 * (4.0 - delta_dim)
    coeff = (
        math.sqrt(math.pi)
        * gamma
        * math.gamma(0.5 * gamma + 1.0)
        / (8.0 * math.gamma(0.5 * (gamma + 3.0)))
    )
    return -coeff * kap5sq_v0sq * ((k * R) ** gamma)


def _dS_dfgk_analytic(R: float, delta_dim: float, kap5sq_v0sq: float, k: float = 1.0) -> float:
    gamma = 2.0 * (4.0 - delta_dim)
    coeff = (
        math.sqrt(math.pi)
        * math.gamma(0.5 * gamma + 1.0)
        / ((gamma - 2.0) * math.gamma(0.5 * (gamma + 3.0)))
    )
    return -coeff * kap5sq_v0sq * ((k * R) ** gamma)


def _catenoid_jacobi_min_eig(x_val: float, n_grid: int = 160) -> float:
    """Compute lowest Dirichlet eigenvalue lambda_0(x) of -psi'' - 2*sech^2(u)*psi = lam*psi on [-x, x]."""
    u = np.linspace(-x_val, x_val, n_grid)
    du = u[1] - u[0]
    u_int = u[1:-1]
    m = len(u_int)
    main_diag = 2.0 / (du**2) - 2.0 / (np.cosh(u_int) ** 2)
    off_diag = np.full(m - 1, -1.0 / (du**2))
    evals = linalg.eigh_tridiagonal(main_diag, off_diag, select="i", select_range=(0, 0), eigvals_only=True)
    return float(evals[0])


def run_b5_3() -> Dict[str, Any]:
    """Run all B5.3 Liu-Mezei DFGK & Plateau catenoid collapse verifications."""
    symbolic = prove_b5_3_symbolic()

    # 1. Liu-Mezei DFGK across Delta in (2, 3) + nonlinear shooting verification
    kap5sq_v0sq = 0.04  # small perturbative backreaction eta0 = 0.04/12
    eta0 = kap5sq_v0sq / 12.0
    r_grid = [0.25, 0.40, 0.55, 0.70, 0.85, 1.00]
    delta_list = [2.25, 2.50, 2.75]
    liu_mezei_curves: Dict[str, Any] = {}

    for delta_dim in delta_list:
        rows = []
        for rv in r_grid:
            s_nl, s_ads_nl = _solve_dfgk_nonlinear_rt(rv, delta_dim, eta0, k=1.0, eps_uv=0.004)
            ds_nl = s_nl - s_ads_nl
            ds_ana = _dS_dfgk_analytic(rv, delta_dim, kap5sq_v0sq, k=1.0)
            c4_ana = 1.0 + _dc4_dfgk_analytic(rv, delta_dim, kap5sq_v0sq, k=1.0)
            rel_err_ds = abs(ds_nl - ds_ana) / abs(ds_ana)
            rows.append(
                {
                    "R": rv,
                    "dS_analytic": ds_ana,
                    "dS_nonlinear_ode": ds_nl,
                    "rel_err_dS": rel_err_ds,
                    "c4_over_aUV": c4_ana,
                }
            )
        # Compute c4 numerically from finite-difference on dS_nl across R in [0.25, 1.00]
        r_dense = np.linspace(0.25, 1.00, 7)
        ds_dense = []
        for rv in r_dense:
            s_nl, s_ads_nl = _solve_dfgk_nonlinear_rt(float(rv), delta_dim, eta0, k=1.0, eps_uv=0.008)
            ds_dense.append(s_nl - s_ads_nl)
        dr = float(r_dense[1] - r_dense[0])
        c4_nl_vals = []
        for i in range(1, len(r_dense) - 1):
            sp_r = (ds_dense[i + 1] - ds_dense[i - 1]) / (2.0 * dr)
            spp_r = (ds_dense[i + 1] - 2.0 * ds_dense[i] + ds_dense[i - 1]) / (dr**2)
            c4_nl = 1.0 + 0.125 * ((r_dense[i] ** 2) * spp_r - r_dense[i] * sp_r)
            c4_nl_vals.append(
                {
                    "R": float(r_dense[i]),
                    "c4_nl_over_aUV": float(c4_nl),
                    "c4_ana_over_aUV": float(1.0 + _dc4_dfgk_analytic(float(r_dense[i]), delta_dim, kap5sq_v0sq)),
                }
            )
        # Assert strict monotonicity c4'(R) < 0
        c4_seq = [r["c4_over_aUV"] for r in rows]
        assert c4_seq == sorted(c4_seq, reverse=True)
        c4_nl_seq = [r["c4_nl_over_aUV"] for r in c4_nl_vals]
        assert c4_nl_seq == sorted(c4_nl_seq, reverse=True)

        liu_mezei_curves[f"Delta_{delta_dim:.2f}"] = {
            "Delta": delta_dim,
            "gamma": 2.0 * (4.0 - delta_dim),
            "rows": rows,
            "nonlinear_c4_check": c4_nl_vals,
            "strictly_decreasing": True,
        }

    # Check eta0 -> 0 convergence at R=0.70, Delta=2.50: relative error between nonlinear & 1st-order drops monotonically
    eta_conv = []
    for kv in [0.40, 0.16, 0.04]:
        s_nl, s_ads_nl = _solve_dfgk_nonlinear_rt(0.70, 2.50, kv / 12.0, k=1.0, eps_uv=0.002)
        ds_nl = s_nl - s_ads_nl
        ds_ana = _dS_dfgk_analytic(0.70, 2.50, kv, k=1.0)
        eta_conv.append(
            {
                "kap5sq_v0sq": kv,
                "rel_err": abs(ds_nl - ds_ana) / abs(ds_ana),
            }
        )
    assert eta_conv[2]["rel_err"] < eta_conv[1]["rel_err"] < eta_conv[0]["rel_err"]

    # 2. Classical Plateau Soap-Film Catenoid Collapse Isomorphism
    x_star = float(optimize.brentq(lambda z: z * math.tanh(z) - 1.0, 1.1, 1.3))
    alpha_max = x_star / math.cosh(x_star)
    x_gold = float(optimize.brentq(lambda z: math.tanh(z) + z / (math.cosh(z) ** 2) - 1.0, 0.3, 1.1))
    alpha_gold = x_gold / math.cosh(x_gold)

    # Check Jacobi eigenvalue crossing 0 at x_star across grid refinement
    jac_conv = []
    for ng in [80, 160, 320]:
        lam0_xs = _catenoid_jacobi_min_eig(x_star, n_grid=ng)
        jac_conv.append({"n_grid": ng, "lambda0_at_x_star": lam0_xs})
    assert abs(jac_conv[-1]["lambda0_at_x_star"]) < 1e-4
    assert abs(jac_conv[2]["lambda0_at_x_star"]) < abs(jac_conv[0]["lambda0_at_x_star"])

    # Scan x in [0.2, 2.4]: aspect ratio alpha(x), area ratio f(x), Jacobi eigenvalue lambda_0(x)
    cat_scan = []
    for xv in np.linspace(0.20, 2.40, 89):
        xv = float(xv)
        alph = xv / math.cosh(xv)
        f_val = math.tanh(xv) + xv / (math.cosh(xv) ** 2)
        lam0 = _catenoid_jacobi_min_eig(xv, n_grid=160)
        branch = "stable_thick" if xv < x_star else "unstable_thin"
        cat_scan.append(
            {
                "x": xv,
                "alpha_aspect": alph,
                "A_cat_over_A_disks": f_val,
                "jacobi_lambda0": lam0,
                "branch": branch,
            }
        )

    # Multi-branch vs aspect ratio alpha in [0.15, alpha_max]
    alpha_branches = []
    for alph in np.linspace(0.20, alpha_max * 0.9999, 25):
        alph = float(alph)
        x_st = float(optimize.brentq(lambda z: z / math.cosh(z) - alph, 1e-6, x_star))
        x_un = float(optimize.brentq(lambda z: z / math.cosh(z) - alph, x_star, 6.0))
        a_st = math.tanh(x_st) + x_st / (math.cosh(x_st) ** 2)
        a_un = math.tanh(x_un) + x_un / (math.cosh(x_un) ** 2)
        alpha_branches.append(
            {
                "alpha": alph,
                "x_stable": x_st,
                "x_unstable": x_un,
                "A_stable_over_disks": a_st,
                "A_unstable_over_disks": a_un,
                "A_goldschmidt_min": min(a_st, 1.0),
            }
        )

    # Numerical ODE verification of catenoid profile r(z) at alpha = 0.5277 (Goldschmidt)
    r_min_gold = 1.0 / math.cosh(x_gold)
    z_half = alpha_gold
    sol_cat = integrate.solve_ivp(
        lambda zv, y: [y[1], (1.0 + y[1] ** 2) / y[0]],
        (0.0, z_half),
        [r_min_gold, 0.0],
        rtol=1e-11,
        atol=1e-13,
    )
    r_cat_end_num = float(sol_cat.y[0, -1])
    catenoid_ode_err = abs(r_cat_end_num - 1.0)

    return {
        "symbolic": symbolic,
        "liu_mezei_dfgk": {
            "kap5sq_v0sq": kap5sq_v0sq,
            "eta_convergence_check": eta_conv,
            "curves_by_delta": liu_mezei_curves,
        },
        "plateau_catenoid_isomorphism": {
            "x_star_fold": x_star,
            "alpha_max_collapse": alpha_max,
            "f_at_collapse": math.tanh(x_star) + x_star / (math.cosh(x_star) ** 2),
            "x_goldschmidt": x_gold,
            "alpha_goldschmidt": alpha_gold,
            "jacobi_convergence": jac_conv,
            "catenoid_ode_boundary_err": catenoid_ode_err,
            "scan": cat_scan,
            "alpha_branches": alpha_branches,
        },
    }


if __name__ == "__main__":
    import json

    out = run_b5_3()
    print(
        json.dumps(
            {
                "symbolic_ok": out["symbolic"]["all_zero_residuals"],
                "eta_conv_rel_errs": [r["rel_err"] for r in out["liu_mezei_dfgk"]["eta_convergence_check"]],
                "alpha_goldschmidt": out["plateau_catenoid_isomorphism"]["alpha_goldschmidt"],
                "alpha_max_collapse": out["plateau_catenoid_isomorphism"]["alpha_max_collapse"],
                "f_at_collapse": out["plateau_catenoid_isomorphism"]["f_at_collapse"],
                "jacobi_lambda0_xstar": out["plateau_catenoid_isomorphism"]["jacobi_convergence"][-1]["lambda0_at_x_star"],
                "catenoid_ode_err": out["plateau_catenoid_isomorphism"]["catenoid_ode_boundary_err"],
            },
            indent=2,
        )
    )
