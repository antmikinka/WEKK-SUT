"""
B2.1: Exact Spinodal Barrier, Well/Top Curvatures, Quantum-Thermal Crossover,
and Chudnovsky-Gorokhov-Blatter Order Criterion inside the Rational Uniformization.

Anchors (read-only):
- WekkSut.CuspWedgePhaseTransitions (lean/WekkSut/CuspWedgePhaseTransitions.lean)
- Paper 2 (papers/paper2_4d_phenomenology_cusp/main.tex)
- Paper 5 (papers/paper5_cusp_wedge_ns_gw_plasma/main.tex)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.optimize as opt
import sympy as sp


# ---------------------------------------------------------------------------
# 1. Exact Symbolic Proofs in SymPy (Zero Residuals)
# ---------------------------------------------------------------------------

def run_symbolic_b21_proofs() -> Dict[str, Any]:
    """Verify all B2.1 algebraic and calculus identities symbolically with 0 residuals."""
    x = sp.Symbol("x", positive=True)
    p = sp.Symbol("p", real=True)
    R = sp.Symbol("R", real=True)
    t = sp.Symbol("t", positive=True)
    u = sp.Symbol("u", positive=True)
    sv = sp.Symbol("sv", nonnegative=True)  # sigma_v = sigma / phi_v

    # Core definitions matching WekkSut.CuspWedge.Up / OptionB.Fp / OptionB.Qp
    Up = (x - 1) ** p / x**2 + 2 * R / sp.sqrt(x)
    Wp = u ** (4 - 2 * p) * (1 - u**2) ** p
    Fp = (x - 1) ** (p - 1) * ((p - 2) * x + 2) / x ** sp.Rational(3, 2)
    Qp = (p - 2) * (2 * p - 3) * x**2 + (5 * p - 12) * x + 6

    # (1) Conformal-factor duality Up(x; R) = Wp(1/sqrt(x)) + 2*R/sqrt(x)
    # Substitute x = 1 + y (y > 0) for branch-clean simplification
    y = sp.Symbol("y", positive=True)
    duality_diff = sp.simplify(
        (Up - (Wp.subs(u, 1 / sp.sqrt(x)) + 2 * R / sp.sqrt(x))).subs(x, 1 + y)
    )

    # (2) Gradient identity dUp/dx = (Fp - R) / x^(3/2)
    dUp_dx = sp.diff(Up, x)
    grad_diff = sp.simplify((dUp_dx - (Fp - R) / x ** sp.Rational(3, 2)).subs(x, 1 + y))

    # (3) Derivative of Fp: dFp/dx = (x-1)^(p-2) * Qp / (2 x^(5/2))
    dFp_dx = sp.diff(Fp, x)
    dFp_expected = (x - 1) ** (p - 2) * Qp / (2 * x ** sp.Rational(5, 2))
    dFp_diff = sp.simplify((dFp_dx - dFp_expected).subs(x, 1 + y))

    # (4) Canonical coordinate transformation d(psi_tilde)/dx = sqrt(3 + sv/x) / x
    # Verify closed-form antiderivative for sv > 0:
    sv_pos = sp.Symbol("sv_pos", positive=True)
    # Let w = sqrt(3 + sv_pos / x), so x = sv_pos / (w^2 - 3), dx/x = -2w dw / (w^2 - 3)
    # Antiderivative of sqrt(3 + sv_pos/x)/x wrt x:
    # psi_tilde(x) = 2*sqrt(3 + sv/x) - sqrt(3)*ln((sqrt(3 + sv/x) + sqrt(3))/(sqrt(3 + sv/x) - sqrt(3))) + const
    w_expr = sp.sqrt(3 + sv_pos / x)
    psi_antideriv = (
        -2 * w_expr
        + sp.sqrt(3) * sp.log((w_expr + sp.sqrt(3)) / (w_expr - sp.sqrt(3)))
    )
    dpsi_diff = sp.simplify(sp.diff(psi_antideriv, x) - w_expr / x)

    # (5) Canonical curvature at equilibrium Fp(x) = R:
    # d^2 Up / d(psi_tilde)^2 |_{R=Fp} = (x-1)^(p-2) Qp / (2 x^2 (3 + sv/x))
    # Using chain rule d/dpsi = (x / sqrt(3 + sv/x)) d/dx:
    factor = x / sp.sqrt(3 + sv / x)
    dUp_dpsi = factor * dUp_dx
    d2Up_dpsi2 = factor * sp.diff(dUp_dpsi, x)
    d2Up_at_eq = sp.simplify(
        (d2Up_dpsi2.subs(R, Fp) - (x - 1) ** (p - 2) * Qp / (2 * x**2 * (3 + sv / x))).subs(x, 1 + y)
    )

    # (6) Rational uniformization identities (t in (0, 1))
    p_t = sp.Rational(48, 1) / (23 + t**2)
    x1_t = (23 + t**2) / ((1 + t) * (3 + t))
    x2_t = (23 + t**2) / ((1 - t) * (3 - t))

    Qp_x1_res = sp.simplify(Qp.subs({p: p_t, x: x1_t}))
    Qp_x2_res = sp.simplify(Qp.subs({p: p_t, x: x2_t}))

    disc_t = sp.simplify((p * (48 - 23 * p)).subs(p, p_t) - (48 * t / (23 + t**2)) ** 2)

    dQp_dx = sp.diff(Qp, x)
    dQp_x1_diff = sp.simplify(dQp_dx.subs({p: p_t, x: x1_t}) + 48 * t / (23 + t**2))
    dQp_x2_diff = sp.simplify(dQp_dx.subs({p: p_t, x: x2_t}) - 48 * t / (23 + t**2))

    # (7) Exact spinodal barrier coefficient C_+(t) and C_-(t) in Delta U_pm = C_pm(t) * delta_pm^(3/2)
    # Using d^3 Up / dx^3 at spinodal x_s (where Fp(x_s) = R_s and Fp'(x_s) = 0):
    # U_p'''(x_s; R_s) = Fp''(x_s) / x_s^(3/2) = (x_s-1)^(p-2) Qp'(x_s) / (2 x_s^4)
    # Wait: let's verify exact Taylor expansion of Up(x_s + dy; R_s - sgn*delta) directly in SymPy!
    # At x_s: U' = sgn*delta / x_s^(3/2), U'' = 0, U''' = (x_s-1)^(p-2) Q'(x_s) / (2 x_s^4)
    # For x_1 (upper fold R_+): delta_+ = R_+ - R > 0, U'(x_1) = +delta_+ / x_1^(3/2), Q'(x_1) = -48t/(23+t^2) < 0
    # So U(x_1 + dy) - U(x_1) = (delta_+ / x_1^(3/2)) dy - (kappa_+ / 6) dy^3 + ...
    # Barrier Delta U_+ = (4 sqrt(2) / 3) * delta_+^(3/2) / (x_1^(3/2) * sqrt(|Fp''(x_1)|))
    #                   = (2 / (3 x_1^(1/4) (x_1-1)^((p-2)/2))) * sqrt((23+t^2)/(3t)) * delta_+^(3/2)
    Fp2_x1_abs = (x1_t - 1) ** (p_t - 2) * (48 * t / (23 + t**2)) / (2 * x1_t ** sp.Rational(5, 2))
    C_plus_raw = sp.Rational(4, 3) * sp.sqrt(2) / (x1_t ** sp.Rational(3, 2) * sp.sqrt(Fp2_x1_abs))
    C_plus_clean = (
        sp.Rational(2, 3)
        * sp.sqrt((23 + t**2) / (3 * t))
        / (x1_t ** sp.Rational(1, 4) * (x1_t - 1) ** ((p_t - 2) / 2))
    )
    # Check ratio on t in (0, 1) by substituting t = 1/(1 + z^2) or direct simplification with 0 < t < 1
    z = sp.Symbol("z", positive=True)
    t_sub = z / (1 + z)  # maps (0, oo) -> (0, 1)
    C_plus_diff = sp.simplify((C_plus_raw - C_plus_clean).subs(t, t_sub))

    # Similarly for lower fold x_2:
    Fp2_x2_abs = (x2_t - 1) ** (p_t - 2) * (48 * t / (23 + t**2)) / (2 * x2_t ** sp.Rational(5, 2))
    C_minus_raw = sp.Rational(4, 3) * sp.sqrt(2) / (x2_t ** sp.Rational(3, 2) * sp.sqrt(Fp2_x2_abs))
    C_minus_clean = (
        sp.Rational(2, 3)
        * sp.sqrt((23 + t**2) / (3 * t))
        / (x2_t ** sp.Rational(1, 4) * (x2_t - 1) ** ((p_t - 2) / 2))
    )
    C_minus_diff = sp.simplify((C_minus_raw - C_minus_clean).subs(t, t_sub))

    # (8) Asymptotic omega_top scaling at spinodals: omega_top^2 = A_pm(t) * delta_pm^(1/2)
    # omega_hat^2 = (x_s-1)^(p-2) * |Qp'(x_s)| * dy_0 / (2 x_s^2 (3 + sv/x_s))
    # where dy_0 = sqrt(2 * delta / |Fp''(x_s)|)
    dy0_expr = sp.sqrt(2 / Fp2_x1_abs)  # coefficient of delta_+^(1/2)
    A_plus_raw = (x1_t - 1) ** (p_t - 2) * (48 * t / (23 + t**2)) * dy0_expr / (
        2 * x1_t**2 * (3 + sv / x1_t)
    )
    A_plus_clean = (
        (x1_t - 1) ** ((p_t - 2) / 2)
        / (x1_t ** sp.Rational(3, 4) * (3 + sv / x1_t))
        * sp.sqrt(48 * t / (23 + t**2))
    )
    log_ratio = sp.log(A_plus_raw.subs(t, t_sub)) - sp.log(A_plus_clean.subs(t, t_sub))
    log_ratio_factored = log_ratio.replace(
        lambda expr: isinstance(expr, sp.Pow),
        lambda expr: sp.factor(expr.base) ** expr.exp,
    )
    # Factor arguments of any log(...) subexpressions before expand_log
    log_ratio_factored = log_ratio_factored.replace(
        lambda expr: isinstance(expr, sp.log),
        lambda expr: sp.log(sp.factor(expr.args[0])),
    )
    A_plus_diff = sp.simplify(sp.expand_log(log_ratio_factored, force=True))

    # (9) Exact Cusp Whitney A_3 normal form in canonical variable psi_tilde
    # At p_* = 48/23, x_* = 23/3, R_* = F_{48/23}(23/3):
    p_star = sp.Rational(48, 23)
    x_star = sp.Rational(23, 3)
    R_star = Fp.subs({p: p_star, x: x_star})
    Up_star = Up.subs({p: p_star, R: R_star})
    d1_psi = factor * sp.diff(Up_star, x)
    d2_psi = factor * sp.diff(d1_psi, x)
    d3_psi = factor * sp.diff(d2_psi, x)
    d4_psi = factor * sp.diff(d3_psi, x)

    psi_d1_at_star = sp.simplify(d1_psi.subs(x, x_star))
    psi_d2_at_star = sp.simplify(d2_psi.subs(x, x_star))
    psi_d3_at_star = sp.simplify(d3_psi.subs(x, x_star))
    psi_d4_at_star = sp.simplify(d4_psi.subs(x, x_star))

    # Expected 4th derivative in psi_tilde at cusp:
    # Since U'(x_*)=U''(x_*)=U'''(x_*)=0, d^4 U / d(psi_tilde)^4 = (x_* / sqrt(3 + sv/x_*))^4 * U''''(x_*)
    # where U''''(x_*) = F'''(x_*)/x_*^(3/2) = 18 * (3/529) * (20/3)^(2/23) / (23/3)^4
    U4_expected = (
        (x_star / sp.sqrt(3 + sv / x_star)) ** 4
        * sp.Rational(54, 529)
        * sp.Rational(20, 3) ** sp.Rational(2, 23)
        / x_star**4
    )
    psi_d4_diff = sp.simplify(psi_d4_at_star - U4_expected)

    residuals = {
        "conformal_duality_residual": str(duality_diff),
        "gradient_identity_residual": str(grad_diff),
        "dFp_Qp_residual": str(dFp_diff),
        "canonical_psi_antideriv_residual": str(dpsi_diff),
        "canonical_curvature_residual": str(d2Up_at_eq),
        "Qp_x1_uniformization_residual": str(Qp_x1_res),
        "Qp_x2_uniformization_residual": str(Qp_x2_res),
        "discriminant_uniformization_residual": str(disc_t),
        "dQp_x1_uniformization_residual": str(dQp_x1_diff),
        "dQp_x2_uniformization_residual": str(dQp_x2_diff),
        "C_plus_spinodal_barrier_residual": str(C_plus_diff),
        "C_minus_spinodal_barrier_residual": str(C_minus_diff),
        "A_plus_spinodal_omega_residual": str(A_plus_diff),
        "cusp_psi_d1": str(psi_d1_at_star),
        "cusp_psi_d2": str(psi_d2_at_star),
        "cusp_psi_d3": str(psi_d3_at_star),
        "cusp_psi_d4_residual": str(psi_d4_diff),
    }
    all_zero = all(v == "0" for v in residuals.values())

    return {
        "residuals": residuals,
        "all_zero_residuals": bool(all_zero),
        "R_star_exact": str(sp.simplify(R_star)),
        "R_star_float": float(sp.N(R_star, 30)),
        "U4_cusp_sv1_float": float(sp.N(psi_d4_at_star.subs(sv, 1), 30)),
    }


# ---------------------------------------------------------------------------
# 2. High-Precision Numerical Evaluation across the Rational Uniformization
# ---------------------------------------------------------------------------

def p_of_t(t: float) -> float:
    return 48.0 / (23.0 + t * t)


def x1_of_t(t: float) -> float:
    return (23.0 + t * t) / ((1.0 + t) * (3.0 + t))


def x2_of_t(t: float) -> float:
    return (23.0 + t * t) / ((1.0 - t) * (3.0 - t))


def Fp_val(p: float, x: float) -> float:
    return ((x - 1.0) ** (p - 1.0)) * ((p - 2.0) * x + 2.0) / (x**1.5)


def Qp_val(p: float, x: float) -> float:
    return (p - 2.0) * (2.0 * p - 3.0) * x**2 + (5.0 * p - 12.0) * x + 6.0


def Up_val(p: float, R: float, x: float) -> float:
    return ((x - 1.0) ** p) / (x**2) + 2.0 * R / np.sqrt(x)


def dUp_dx_val(p: float, R: float, x: float) -> float:
    return (Fp_val(p, x) - R) / (x**1.5)


def canonical_omega_sq_at_eq(p: float, x: float, sv: float = 1.0) -> float:
    """Signed canonical curvature d^2 Up / d(psi_tilde)^2 at equilibrium Fp(x) = R."""
    return ((x - 1.0) ** (p - 2.0)) * Qp_val(p, x) / (2.0 * x**2 * (3.0 + sv / x))


def canonical_derivatives_at_x(p: float, R: float, x: float, sv: float = 1.0) -> Tuple[float, float, float, float]:
    """Return (U', U'', U''', U'''') wrt canonical variable psi_tilde at any x > 1."""
    # Use exact chain rule with D_psi = (x / sqrt(3 + sv/x)) d/dx evaluated numerically via SymPy-generated lambdas
    # or exact closed-form derivative polynomials! Here we build exact SymPy lambdas once.
    raise NotImplementedError("Use CanonicalDerivatives evaluator")


class CanonicalDerivatives:
    """Exact SymPy-compiled derivatives up to 4th order in canonical psi_tilde."""

    def __init__(self) -> None:
        x, p, R, sv = sp.symbols("x p R sv", positive=True)
        Up = (x - 1) ** p / x**2 + 2 * R / sp.sqrt(x)
        fac = x / sp.sqrt(3 + sv / x)
        d1 = sp.simplify(fac * sp.diff(Up, x))
        d2 = sp.simplify(fac * sp.diff(d1, x))
        d3 = sp.simplify(fac * sp.diff(d2, x))
        d4 = sp.simplify(fac * sp.diff(d3, x))
        self._f1 = sp.lambdify((p, R, x, sv), d1, "numpy")
        self._f2 = sp.lambdify((p, R, x, sv), d2, "numpy")
        self._f3 = sp.lambdify((p, R, x, sv), d3, "numpy")
        self._f4 = sp.lambdify((p, R, x, sv), d4, "numpy")

    def eval_all(self, p: float, R: float, x: float, sv: float = 1.0) -> Tuple[float, float, float, float]:
        return (
            float(self._f1(p, R, x, sv)),
            float(self._f2(p, R, x, sv)),
            float(self._f3(p, R, x, sv)),
            float(self._f4(p, R, x, sv)),
        )


def find_three_equilibria(p: float, R: float, x1: float, x2: float) -> Tuple[float, float, float]:
    """Find (x_L, x_top, x_H) for R in (R_minus, R_plus) with x_L < x1 < x_top < x2 < x_H."""
    # x_L in (1, x1): Fp strictly increasing from 0 to R_+
    x_L = opt.brentq(lambda x: Fp_val(p, x) - R, 1.0 + 1e-13, x1, xtol=1e-14, rtol=1e-14)
    # x_top in (x1, x2): Fp strictly decreasing from R_+ to R_-
    x_top = opt.brentq(lambda x: Fp_val(p, x) - R, x1, x2, xtol=1e-14, rtol=1e-14)
    # x_H in (x2, inf): Fp strictly increasing from R_- to +inf
    hi = max(x2 * 1.5, x2 + 10.0)
    while Fp_val(p, hi) <= R:
        hi *= 2.0
    x_H = opt.brentq(lambda x: Fp_val(p, x) - R, x2, hi, xtol=1e-14, rtol=1e-14)
    return float(x_L), float(x_top), float(x_H)


def find_maxwell_coexistence(t: float) -> Dict[str, float]:
    """Find exact Maxwell coexistence R_c(t) inside (R_-, R_+) where Up(x_L; R_c) == Up(x_H; R_c)."""
    p = p_of_t(t)
    x1 = x1_of_t(t)
    x2 = x2_of_t(t)
    R_plus = Fp_val(p, x1)
    R_minus = Fp_val(p, x2)

    def gap(R: float) -> float:
        xL, _, xH = find_three_equilibria(p, R, x1, x2)
        return Up_val(p, R, xH) - Up_val(p, R, xL)

    # Strictly decreasing in R by Clausius-Clapeyron Theorem 2
    Rc = opt.brentq(gap, R_minus + 1e-13 * (R_plus - R_minus), R_plus - 1e-13 * (R_plus - R_minus), xtol=1e-14)
    xL_c, xtop_c, xH_c = find_three_equilibria(p, Rc, x1, x2)
    barrier_c = Up_val(p, Rc, xtop_c) - Up_val(p, Rc, xL_c)
    return {
        "t": float(t),
        "p": float(p),
        "x1": float(x1),
        "x2": float(x2),
        "R_minus": float(R_minus),
        "R_plus": float(R_plus),
        "R_c": float(Rc),
        "xL_c": float(xL_c),
        "xtop_c": float(xtop_c),
        "xH_c": float(xH_c),
        "barrier_c": float(barrier_c),
        "gap_residual": float(abs(Up_val(p, Rc, xH_c) - Up_val(p, Rc, xL_c))),
    }


def C_plus_analytic(t: float) -> float:
    p = p_of_t(t)
    x1 = x1_of_t(t)
    return (2.0 / 3.0) * np.sqrt((23.0 + t * t) / (3.0 * t)) / (
        (x1**0.25) * ((x1 - 1.0) ** (0.5 * (p - 2.0)))
    )


def C_minus_analytic(t: float) -> float:
    p = p_of_t(t)
    x2 = x2_of_t(t)
    return (2.0 / 3.0) * np.sqrt((23.0 + t * t) / (3.0 * t)) / (
        (x2**0.25) * ((x2 - 1.0) ** (0.5 * (p - 2.0)))
    )


def A_plus_analytic(t: float, sv: float = 1.0) -> float:
    p = p_of_t(t)
    x1 = x1_of_t(t)
    return ((x1 - 1.0) ** (0.5 * (p - 2.0))) / ((x1**0.75) * (3.0 + sv / x1)) * np.sqrt(
        48.0 * t / (23.0 + t * t)
    )


def A_minus_analytic(t: float, sv: float = 1.0) -> float:
    p = p_of_t(t)
    x2 = x2_of_t(t)
    return ((x2 - 1.0) ** (0.5 * (p - 2.0))) / ((x2**0.75) * (3.0 + sv / x2)) * np.sqrt(
        48.0 * t / (23.0 + t * t)
    )


def run_numerical_b21_checks(sv: float = 1.0) -> Dict[str, Any]:
    deriv_eval = CanonicalDerivatives()

    # (A) Rational benchmarks & Maxwell coexistence across t
    t_grid = [0.1, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85]
    benchmarks = [find_maxwell_coexistence(t) for t in t_grid]

    # Add curvatures, dimensionless T0_hat = omega_top_hat / (2*pi), and CGB crossover order delta_2
    for row in benchmarks:
        p = row["p"]
        Rc = row["R_c"]
        xL, xtop, xH = row["xL_c"], row["xtop_c"], row["xH_c"]
        omega_L = np.sqrt(canonical_omega_sq_at_eq(p, xL, sv))
        omega_top = np.sqrt(-canonical_omega_sq_at_eq(p, xtop, sv))
        omega_H = np.sqrt(canonical_omega_sq_at_eq(p, xH, sv))
        d1, d2, d3, d4 = deriv_eval.eval_all(p, Rc, xtop, sv)
        # Chudnovsky-Gorokhov-Blatter coefficient delta_2 in Omega^2 = omega_top^2 + eps^2 * delta_2:
        # delta_2 = -(1/8) * (V^(4) + 5*(V^(3))^2 / (3 * omega_top^2))
        cgb_delta2 = -(1.0 / 8.0) * (d4 + 5.0 * (d3**2) / (3.0 * omega_top**2))
        row["omega_L_hat"] = float(omega_L)
        row["omega_top_hat"] = float(omega_top)
        row["omega_H_hat"] = float(omega_H)
        row["T0_hat_at_Rc"] = float(omega_top / (2.0 * np.pi))
        row["V3_top"] = float(d3)
        row["V4_top"] = float(d4)
        row["CGB_delta2"] = float(cgb_delta2)
        row["crossover_order"] = "first_order" if cgb_delta2 > 0 else "second_order"

    # (B) Spinodal scaling verification at t = 0.5 (flagship p = 64/31) and t = 0.25
    spinodal_checks: Dict[str, Any] = {}
    for t_val in [0.25, 0.5, 0.75]:
        p = p_of_t(t_val)
        x1, x2 = x1_of_t(t_val), x2_of_t(t_val)
        Rp, Rm = Fp_val(p, x1), Fp_val(p, x2)
        Cp_exact = C_plus_analytic(t_val)
        Cm_exact = C_minus_analytic(t_val)
        Ap_exact = A_plus_analytic(t_val, sv)
        Am_exact = A_minus_analytic(t_val, sv)

        span = Rp - Rm
        deltas = [d for d in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] if d < 0.45 * span]
        if len(deltas) < 4:
            deltas = [0.2 * span, 1e-3, 1e-4, 1e-5, 1e-6]
        upper_rows = []
        lower_rows = []
        for d in deltas:
            # Upper spinodal R = R_+ - d (barrier against low-x -> high-x)
            R_u = Rp - d
            xL, xtop, _ = find_three_equilibria(p, R_u, x1, x2)
            dU_num = Up_val(p, R_u, xtop) - Up_val(p, R_u, xL)
            w_top_sq = -canonical_omega_sq_at_eq(p, xtop, sv)
            w_meta_sq = canonical_omega_sq_at_eq(p, xL, sv)
            upper_rows.append(
                {
                    "delta": d,
                    "dU_num": float(dU_num),
                    "dU_asymp": float(Cp_exact * (d**1.5)),
                    "rel_err_dU": float(abs(dU_num / (Cp_exact * d**1.5) - 1.0)),
                    "omega_top_sq_num": float(w_top_sq),
                    "omega_top_sq_asymp": float(Ap_exact * (d**0.5)),
                    "rel_err_w2": float(abs(w_top_sq / (Ap_exact * d**0.5) - 1.0)),
                    "omega_meta_over_top": float(np.sqrt(w_meta_sq / w_top_sq)),
                }
            )
            # Lower spinodal R = R_- + d (barrier against high-x -> low-x)
            R_l = Rm + d
            _, xtop_l, xH_l = find_three_equilibria(p, R_l, x1, x2)
            dU_num_l = Up_val(p, R_l, xtop_l) - Up_val(p, R_l, xH_l)
            w_top_sq_l = -canonical_omega_sq_at_eq(p, xtop_l, sv)
            lower_rows.append(
                {
                    "delta": d,
                    "dU_num": float(dU_num_l),
                    "dU_asymp": float(Cm_exact * (d**1.5)),
                    "rel_err_dU": float(abs(dU_num_l / (Cm_exact * d**1.5) - 1.0)),
                    "omega_top_sq_num": float(w_top_sq_l),
                    "omega_top_sq_asymp": float(Am_exact * (d**0.5)),
                    "rel_err_w2": float(abs(w_top_sq_l / (Am_exact * d**0.5) - 1.0)),
                }
            )
        spinodal_checks[f"t={t_val}"] = {
            "C_plus": float(Cp_exact),
            "C_minus": float(Cm_exact),
            "A_plus": float(Ap_exact),
            "A_minus": float(Am_exact),
            "upper_fold": upper_rows,
            "lower_fold": lower_rows,
        }

    # (C) Scan CGB crossover order across (t, R) wedge to verify if CGB_delta2 ever turns positive!
    max_cgb = -np.inf
    min_cgb = np.inf
    first_order_count = 0
    total_pts = 0
    for t_val in np.linspace(0.05, 0.85, 17):
        p = p_of_t(t_val)
        x1, x2 = x1_of_t(t_val), x2_of_t(t_val)
        Rp, Rm = Fp_val(p, x1), Fp_val(p, x2)
        for frac in np.linspace(0.02, 0.98, 25):
            R = Rm + frac * (Rp - Rm)
            _, xtop, _ = find_three_equilibria(p, R, x1, x2)
            w_top = np.sqrt(-canonical_omega_sq_at_eq(p, xtop, sv))
            _, _, d3, d4 = deriv_eval.eval_all(p, R, xtop, sv)
            cgb = -(1.0 / 8.0) * (d4 + 5.0 * (d3**2) / (3.0 * w_top**2))
            max_cgb = max(max_cgb, cgb)
            min_cgb = min(min_cgb, cgb)
            if cgb > 0:
                first_order_count += 1
            total_pts += 1

    # (D) Physical WEKK-SUT benchmark T0 values at ell = 50 um, S = 1
    # Recall Paper 2: m_psi = hbar*c / ell = 3.9465 meV at ell = 50 um; S = 1 -> sv = 1
    # At x=1, p=2: m_psi^2 = phi_0 * lambda / (3 + S) = 2*c*phi_0 / (3+S), so omega_0 = sqrt(c*phi_0*phi_v^(p-2))
    # For p near 2 (p_* = 48/23 = 2.087), fixing vacuum curvature scale sqrt(c*phi_0*phi_v^(p-2)) ~ m_psi*sqrt(3+S)/sqrt(2):
    hbar_c_eV_m = 1.973269804e-7  # CODATA 2018/2022 exact hbar*c in eV*m
    kB_eV_per_K = 8.617333262e-5  # CODATA 2018/2022 exact k_B in eV/K
    m_psi_50um_eV = hbar_c_eV_m / 50e-6
    # Wait: for p=2, c=lambda/2, m_psi = sqrt(2*c*phi_0 / (3+S)) -> omega_0 = sqrt(c*phi_0) = m_psi * sqrt((3+S)/2)
    omega0_50um_eV = m_psi_50um_eV * np.sqrt((3.0 + sv) / 2.0)
    T0_50um_at_Rc_t05_K = (omega0_50um_eV * benchmarks[3]["T0_hat_at_Rc"]) / kB_eV_per_K

    return {
        "benchmarks_maxwell": benchmarks,
        "spinodal_scaling_checks": spinodal_checks,
        "cgb_wedge_scan": {
            "total_points": total_pts,
            "first_order_points": first_order_count,
            "max_CGB_delta2": float(max_cgb),
            "min_CGB_delta2": float(min_cgb),
            "all_second_order": bool(first_order_count == 0),
        },
        "physical_benchmark_50um_S1": {
            "m_psi_eV": float(m_psi_50um_eV),
            "omega0_eV": float(omega0_50um_eV),
            "T0_at_Rc_t05_K": float(T0_50um_at_Rc_t05_K),
        },
    }


def main() -> None:
    sym_res = run_symbolic_b21_proofs()
    num_res = run_numerical_b21_checks(sv=1.0)
    out = {"symbolic": sym_res, "numerical": num_res}
    out_path = Path(__file__).resolve().parent / "results_b21.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("B2.1 Symbolic all_zero_residuals:", sym_res["all_zero_residuals"])
    for k, v in sym_res["residuals"].items():
        if v != "0":
            print("NONZERO:", k, v)
    print("CGB wedge scan:", num_res["cgb_wedge_scan"])
    print("t=0.5 benchmark:", num_res["benchmarks_maxwell"][3])
    print("t=0.5 upper spinodal delta=1e-6 rel_err_dU:", num_res["spinodal_scaling_checks"]["t=0.5"]["upper_fold"][-1]["rel_err_dU"])
    print("t=0.5 upper spinodal delta=1e-6 rel_err_w2:", num_res["spinodal_scaling_checks"]["t=0.5"]["upper_fold"][-1]["rel_err_w2"])
    print("50 um S=1 T0 at Rc (t=0.5):", num_res["physical_benchmark_50um_S1"]["T0_at_Rc_t05_K"], "K")


if __name__ == "__main__":
    main()
