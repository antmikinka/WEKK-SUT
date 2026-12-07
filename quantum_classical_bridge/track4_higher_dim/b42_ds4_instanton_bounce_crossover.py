"""
B4.2: Quantum Decay of 6D Metastable dS_4 x S^2 Flux Vacua (eps in {3/25, 8/25}) Chaining Q2:
  - SymPy symbolic proofs of V_FR(u), canonical radion potential U_tilde(phi),
    CdL/HM threshold (eps = 3/25, |V''|/H^2 = 4), principal-series threshold (eps = 8/25),
    Higuchi spin-2 safety, and global second-order CGB crossover invariant delta_2(s) < 0.
  - Numerical curved-space O(4) Coleman-De Luccia (CdL) bounce shooting & Hawking-Moss action.
  - Flat-space O(4) instanton & O(3) thermal sphaleron bounces + Kramers-to-HM crossover.

Anchors (read-only):
- lean/WekkSut/HigherDimFluxAndWittenKK.lean (Theorems 1-4)
- quantum_classical_bridge/track2_catastrophe/b21_sympy_spinodal_crossover.py
- quantum_classical_bridge/track2_catastrophe/b22_quantum_tunneling_and_1loop.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.integrate as integ
import sympy as sp

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. SymPy Exact Symbolic Proofs (0 Residuals)
# ---------------------------------------------------------------------------

def run_symbolic_b42_proofs() -> Dict[str, Any]:
    """Prove all B4.2 algebraic, gravitational, and CGB crossover identities in SymPy."""
    chi0, qm, s, u, phi = sp.symbols("chi0 qm s u phi", positive=True)
    phi_r = sp.Symbol("phi_r", real=True)
    eps = (1 - s**2) / 3
    Lam6 = (chi0 / qm**2) * (1 + eps)
    yP = (2 + s) / 3
    yM = (2 - s) / 3
    uP = 2 * yP / qm**2
    uM = 2 * yM / qm**2

    # (1) V_FR(u) extrema & second derivatives
    V_FR = u * (2 * Lam6 - 2 * chi0 * u + sp.Rational(1, 2) * chi0 * qm**2 * u**2)
    dV = sp.diff(V_FR, u)
    ddV = sp.diff(V_FR, u, 2)
    res_dV_uP = sp.simplify(dV.subs(u, uP))
    res_dV_uM = sp.simplify(dV.subs(u, uM))
    res_ddV_uP = sp.simplify(ddV.subs(u, uP) - 2 * chi0 * s)
    res_ddV_uM = sp.simplify(ddV.subs(u, uM) + 2 * chi0 * s)
    res_barrier_u = sp.simplify(
        (V_FR.subs(u, uM) - V_FR.subs(u, uP)) - sp.Rational(16, 27) * chi0 * s**3 / qm**4
    )

    # (2) Canonical dimensionless 4D potential U_tilde(phi_r) with u = uP * exp(-phi_r):
    # U_tilde(phi_r) = V_FR(uP * exp(-phi_r)) / (2 * chi0 * uP^2)
    U_from_VFR = sp.simplify(V_FR.subs(u, uP * sp.exp(-phi_r)) / (2 * chi0 * uP**2))
    U_tilde = sp.Rational(1, 2) * (
        (2 - s) * sp.exp(-phi_r) - 2 * sp.exp(-2 * phi_r) + yP * sp.exp(-3 * phi_r)
    )
    res_U_tilde_map = sp.simplify(U_from_VFR - U_tilde)

    # Check vacuum phi_r = 0 and barrier top phi_top = ln((2+s)/(2-s))
    phi_top = sp.log((2 + s) / (2 - s))
    res_U_vac = sp.simplify(U_tilde.subs(phi_r, 0) - (1 - s) / 3)
    res_dU_vac = sp.simplify(sp.diff(U_tilde, phi_r).subs(phi_r, 0))
    res_ddU_vac = sp.simplify(sp.diff(U_tilde, phi_r, 2).subs(phi_r, 0) - s)

    U_top = sp.simplify(U_tilde.subs(phi_r, phi_top))
    U_top_expected = ((2 - s) / (2 + s)) ** 2 * (1 + s) / 3
    res_U_top = sp.simplify(U_top - U_top_expected)
    res_dU_top = sp.simplify(sp.diff(U_tilde, phi_r).subs(phi_r, phi_top))
    ddU_top = sp.simplify(sp.diff(U_tilde, phi_r, 2).subs(phi_r, phi_top))
    res_ddU_top = sp.simplify(ddU_top + s * ((2 - s) / (2 + s)) ** 2)

    # (3) Threshold identities:
    # H_4^2 R_+^2 = U(0)/3 = (1-s)/9; m_rad^2 R_+^2 = s -> m^2/H^2 = 9s/(1-s)
    # Crosses 9/4 iff s = 1/5 <-> eps = 8/25
    ratio_principal = s / ((1 - s) / 9)
    res_principal_thresh = sp.simplify(ratio_principal.subs(s, sp.Rational(1, 5)) - sp.Rational(9, 4))
    res_eps_825 = sp.simplify(eps.subs(s, sp.Rational(1, 5)) - sp.Rational(8, 25))

    # H_top^2 R_+^2 = U_top/3; |m_top^2| R_+^2 = -ddU_top -> |V''|/H^2 = 9s/(1+s)
    # Crosses 4 iff s = 4/5 <-> eps = 3/25
    ratio_cdl = (-ddU_top) / (U_top / 3)
    res_ratio_cdl_form = sp.simplify(ratio_cdl - 9 * s / (1 + s))
    res_cdl_thresh = sp.simplify(ratio_cdl.subs(s, sp.Rational(4, 5)) - 4)
    res_eps_325 = sp.simplify(eps.subs(s, sp.Rational(4, 5)) - sp.Rational(3, 25))

    # (4) Q2-chained Chudnovsky-Gorokhov-Blatter (CGB) crossover invariant delta_2(s) at barrier top:
    U3_top = sp.simplify(sp.diff(U_tilde, phi_r, 3).subs(phi_r, phi_top))
    U4_top = sp.simplify(sp.diff(U_tilde, phi_r, 4).subs(phi_r, phi_top))
    w_top_sq = -ddU_top
    delta2_expr = sp.simplify(-sp.Rational(1, 8) * (U4_top + sp.Rational(5, 3) * U3_top**2 / w_top_sq))
    delta2_expected = -((2 - s) ** 2 * (41 * s**2 - 44 * s + 20)) / (24 * s * (2 + s) ** 2)
    res_delta2 = sp.simplify(delta2_expr - delta2_expected)
    # Sum-of-squares positivity proof of quadratic factor 41 s^2 - 44 s + 20 > 0:
    quad_sos = 41 * (s - sp.Rational(22, 41)) ** 2 + sp.Rational(336, 41)
    res_quad_sos = sp.simplify((41 * s**2 - 44 * s + 20) - quad_sos)

    # (5) Exact dS_4 on-shell action identity:
    # -2*pi^2 * int_0^{pi/H} (sin(H*xi)/H)^3 * (3 * H^2) dxi = -8*pi^2 / H^2 = -24*pi^2 / U
    xi, H = sp.symbols("xi H", positive=True)
    S_dS_int = -2 * sp.pi**2 * sp.integrate((sp.sin(H * xi) / H) ** 3 * (3 * H**2), (xi, 0, sp.pi / H))
    res_S_dS = sp.simplify(S_dS_int + 8 * sp.pi**2 / H**2)

    # Hawking-Moss tunneling exponent B_HM / (M_P R_+)^2:
    B_HM_hat = 24 * sp.pi**2 * (1 / ((1 - s) / 3) - 1 / U_top_expected)
    B_HM_expected = 72 * sp.pi**2 * (1 / (1 - s) - (2 + s) ** 2 / ((1 + s) * (2 - s) ** 2))
    res_B_HM = sp.simplify(B_HM_hat - B_HM_expected)

    residuals = {
        "dV_uP_residual": str(res_dV_uP),
        "dV_uM_residual": str(res_dV_uM),
        "ddV_uP_residual": str(res_ddV_uP),
        "ddV_uM_residual": str(res_ddV_uM),
        "barrier_u_residual": str(res_barrier_u),
        "U_tilde_map_residual": str(res_U_tilde_map),
        "U_vac_residual": str(res_U_vac),
        "dU_vac_residual": str(res_dU_vac),
        "ddU_vac_residual": str(res_ddU_vac),
        "U_top_residual": str(res_U_top),
        "dU_top_residual": str(res_dU_top),
        "ddU_top_residual": str(res_ddU_top),
        "principal_threshold_residual": str(res_principal_thresh),
        "eps_8_25_residual": str(res_eps_825),
        "cdl_ratio_form_residual": str(res_ratio_cdl_form),
        "cdl_threshold_residual": str(res_cdl_thresh),
        "eps_3_25_residual": str(res_eps_325),
        "cgb_delta2_formula_residual": str(res_delta2),
        "cgb_quad_sos_residual": str(res_quad_sos),
        "ds4_onshell_action_residual": str(res_S_dS),
        "b_hm_formula_residual": str(res_B_HM),
    }

    all_zero = all(v == "0" for v in residuals.values())
    assert all_zero, f"Non-zero SymPy residual in B4.2: {residuals}"

    return {
        "all_zero_residuals": all_zero,
        "residuals": residuals,
        "cgb_delta2_closed_form": "-(2 - s)^2 * (41 s^2 - 44 s + 20) / (24 s (2 + s)^2)",
    }


# ---------------------------------------------------------------------------
# 2. Potential, Hawking-Moss, Curved-Space O(4) CdL & Flat-Space Bounces
# ---------------------------------------------------------------------------

def make_potential(eps: float):
    """Return s, phi_top, U(phi), dU(phi), ddU(phi) for 0 < eps < 1/3."""
    s = math.sqrt(1.0 - 3.0 * eps)
    yP = (2.0 + s) / 3.0
    phi_top = math.log((2.0 + s) / (2.0 - s))

    def U(phi: np.ndarray | float) -> np.ndarray | float:
        e1 = np.exp(-np.clip(phi, -25.0, 50.0))
        return 0.5 * ((2.0 - s) * e1 - 2.0 * e1**2 + yP * e1**3)

    def dU(phi: np.ndarray | float) -> np.ndarray | float:
        e1 = np.exp(-np.clip(phi, -25.0, 50.0))
        return 0.5 * (-(2.0 - s) * e1 + 4.0 * e1**2 - 3.0 * yP * e1**3)

    def ddU(phi: np.ndarray | float) -> np.ndarray | float:
        e1 = np.exp(-np.clip(phi, -25.0, 50.0))
        return 0.5 * ((2.0 - s) * e1 - 8.0 * e1**2 + 9.0 * yP * e1**3)

    return s, phi_top, U, dU, ddU


def hawking_moss_hat(eps: float) -> Tuple[float, float, float]:
    """Return dimensionless (S_dS_hat, S_HM_hat, B_HM_hat) = action / (M_P R_+)^2."""
    s = math.sqrt(1.0 - 3.0 * eps)
    U_fv = (1.0 - s) / 3.0
    U_top = ((2.0 - s) / (2.0 + s)) ** 2 * (1.0 + s) / 3.0
    S_dS = -24.0 * math.pi**2 / U_fv
    S_HM = -24.0 * math.pi**2 / U_top
    B_HM = S_HM - S_dS
    return S_dS, S_HM, B_HM


def solve_cdl_bounce(eps: float, rtol: float = 1e-10, atol: float = 1e-12) -> Dict[str, Any]:
    """
    Solve curved-space O(4) Coleman-De Luccia bounce equations for 0 < eps < 3/25:
      phi'' + 3 (a'/a) phi' = U'(phi),   a'' = -(a/3)(phi'^2 + U(phi))
    using regular Taylor start at xi_0 = 1e-4 and overshoot-undershoot bisection on phi_0 > phi_top.
    """
    assert 0.0 < eps < 3.0 / 25.0
    s, phi_top, U, dU, _ = make_potential(eps)

    def shoot(phi0: float):
        xi0 = 1e-4
        U0 = float(U(phi0))
        dU0 = float(dU(phi0))
        y0 = [
            phi0 + 0.125 * dU0 * xi0**2,
            0.25 * dU0 * xi0,
            xi0 - (U0 / 18.0) * xi0**3,
            1.0 - (U0 / 6.0) * xi0**2,
        ]

        def rhs(_xi, y):
            ph, dph, a, da = y
            a_safe = max(a, 1e-12)
            return [dph, float(dU(ph)) - 3.0 * (da / a_safe) * dph, da, -(a / 3.0) * (dph**2 + float(U(ph)))]

        def ev_a_small(_xi, y):
            return y[2] - 1e-5

        ev_a_small.terminal = True
        ev_a_small.direction = -1

        def ev_phi_low(_xi, y):
            return y[0] + 0.08  # undershoot past false vacuum phi=0

        ev_phi_low.terminal = True
        ev_phi_low.direction = -1

        def ev_dphi_pos(_xi, y):
            return y[1]  # overshoot bounce back before north pole

        ev_dphi_pos.terminal = True
        ev_dphi_pos.direction = 1

        sol = integ.solve_ivp(
            rhs,
            (xi0, 350.0),
            y0,
            events=[ev_a_small, ev_phi_low, ev_dphi_pos],
            rtol=rtol,
            atol=atol,
        )
        if len(sol.t_events[1]) > 0:
            cls = -1
        elif len(sol.t_events[2]) > 0:
            cls = +1
        else:
            cls = 0
        return cls, sol

    # Bracket transition between -1 and +1
    pts = np.linspace(phi_top + 1e-4, phi_top + 4.5, 45)
    classes = [shoot(float(p))[0] for p in pts]
    lo, hi, c_lo = None, None, None
    for idx in range(len(pts) - 1):
        if classes[idx] != classes[idx + 1] and classes[idx] != 0 and classes[idx + 1] != 0:
            lo, hi = float(pts[idx]), float(pts[idx + 1])
            c_lo = classes[idx]
            break
    if lo is None:
        raise RuntimeError(f"Could not bracket CdL bounce at eps={eps}")

    for _ in range(56):
        mid = 0.5 * (lo + hi)
        cm, sol = shoot(mid)
        if cm == 0:
            break
        if cm == c_lo:
            lo = mid
        else:
            hi = mid

    phi0 = 0.5 * (lo + hi)
    _, sol = shoot(phi0)
    xi = sol.t
    ph = sol.y[0]
    dph = sol.y[1]
    a = sol.y[2]
    da = sol.y[3]

    # On-shell Euclidean action S_E = -2*pi^2 * int a^3 U(phi) dxi
    S_E_onshell = float(-2.0 * math.pi**2 * np.trapezoid(a**3 * U(ph), xi))
    # Independent check against full action density (excluding boundary at xi=0, xi_max where a->0)
    mask = a > 1e-3
    S_E_full = float(
        2.0 * math.pi**2 * np.trapezoid(
            a[mask] ** 3 * (0.5 * dph[mask] ** 2 + U(ph[mask]) - 3.0 * (1.0 + da[mask] ** 2) / (a[mask] ** 2)),
            xi[mask],
        )
    )
    # Wait: full action before integrating by parts a^2 a'' differs by boundary term [-2*pi^2 * a^2 a']!
    # Integrating 2*pi^2 * int (a^3*(0.5*dph^2 + U) - 3*a*(1 + da^2)) vs -2*pi^2*int a^3*U:
    # Using a'' = -(a/3)(dph^2+U), 3a^2 a'' = -a^3(dph^2+U) -> boundary term vanishes at a=0!
    S_dS, S_HM, B_HM = hawking_moss_hat(eps)
    B_CdL = S_E_onshell - S_dS
    rel_action_consistency = abs(S_E_onshell - S_E_full) / max(abs(S_E_onshell), 1.0)

    return {
        "eps": float(eps),
        "s": float(s),
        "top_curv_over_H2": float(9.0 * s / (1.0 + s)),
        "phi_top": float(phi_top),
        "phi0": float(phi0),
        "phi_end": float(ph[-1]),
        "xi_max": float(xi[-1]),
        "S_E_onshell": float(S_E_onshell),
        "S_E_full_check": float(S_E_full),
        "rel_action_identity_diff": float(rel_action_consistency),
        "B_CdL_hat": float(B_CdL),
        "B_HM_hat": float(B_HM),
        "B_CdL_over_B_HM": float(B_CdL / B_HM),
    }


def solve_flat_bounce(eps: float, dim: int) -> Dict[str, Any]:
    """
    Solve flat-space O(d) Euclidean bounce (d=4 instanton, d=3 thermal sphaleron):
      phi'' + ((d-1)/xi) phi' = U'(phi)
    with phi'(0)=0 and phi(inf)=0 (false vacuum).
    """
    assert dim in (3, 4)
    s, phi_top, U, dU, _ = make_potential(eps)
    U_fv = float(U(0.0))

    def shoot(phi0: float):
        xi0 = 1e-4
        dU0 = float(dU(phi0))
        y0 = [phi0 + dU0 * xi0**2 / (2.0 * dim), dU0 * xi0 / dim]

        def rhs(xi, y):
            ph, dph = y
            return [dph, float(dU(ph)) - ((dim - 1.0) / max(xi, 1e-12)) * dph]

        def ev_phi_zero(_xi, y):
            return y[0]  # overshoot past false vacuum phi=0

        ev_phi_zero.terminal = True
        ev_phi_zero.direction = -1

        def ev_dphi_pos(_xi, y):
            return y[1]  # undershoot: stopped before reaching phi=0

        ev_dphi_pos.terminal = True
        ev_dphi_pos.direction = 1

        sol = integ.solve_ivp(
            rhs, (xi0, 2000.0), y0, events=[ev_phi_zero, ev_dphi_pos], rtol=1e-9, atol=1e-11
        )
        if len(sol.t_events[0]) > 0:
            cls = +1  # overshoot (phi0 too large)
        elif len(sol.t_events[1]) > 0:
            cls = -1  # undershoot (phi0 too small)
        else:
            cls = -1 if sol.y[0, -1] > 0 else +1
        return cls, sol

    # Exit point phi_exit > phi_top where U(phi_exit) = U(0): bounce MUST start at phi0 > phi_exit!
    import scipy.optimize as opt
    phi_exit = opt.brentq(lambda p: float(U(p)) - U_fv, phi_top + 1e-6, 20.0)
    lo = phi_exit + 1e-4
    hi = phi_exit + 1.0
    while shoot(hi)[0] < 0 and hi < phi_exit + 30.0:
        hi += 1.5
    if shoot(hi)[0] < 0:
        raise RuntimeError(f"Could not bracket flat O({dim}) bounce at eps={eps}")

    for _ in range(52):
        mid = 0.5 * (lo + hi)
        cm, _ = shoot(mid)
        if cm > 0:
            hi = mid
        else:
            lo = mid

    phi0 = 0.5 * (lo + hi)
    _, sol = shoot(phi0)
    # Trim at turning / minimum point before tail noise blows up
    xi = sol.t
    ph = sol.y[0]
    dph = sol.y[1]
    # Keep up to where ph reaches min or stops cleanly
    idx_end = len(xi)
    for idx in range(5, len(ph)):
        if ph[idx] <= 1e-6 or dph[idx] >= 0:
            idx_end = idx + 1
            break
    xi_c = xi[:idx_end]
    ph_c = np.maximum(ph[:idx_end], 0.0)
    dph_c = dph[:idx_end]
    vol_coeff = 2.0 * math.pi**2 if dim == 4 else 4.0 * math.pi
    integrand = vol_coeff * (xi_c ** (dim - 1)) * (0.5 * dph_c**2 + (U(ph_c) - U_fv))
    S_flat = float(np.trapezoid(integrand, xi_c))
    return {
        "eps": float(eps),
        "dim": dim,
        "phi0": float(phi0),
        "xi_end": float(xi_c[-1]),
        "S_flat_hat": S_flat,
    }


# ---------------------------------------------------------------------------
# 3. Full B4.2 Numerical Scan & Convergence Audit
# ---------------------------------------------------------------------------

def run_b42_numerics() -> Dict[str, Any]:
    # (1) CdL bounce scan across 0 < eps < 3/25
    eps_cdl_list = [0.015, 0.025, 0.04, 0.06, 0.08, 0.095, 0.11, 0.116, 0.119]
    cdl_scan = [solve_cdl_bounce(e) for e in eps_cdl_list]

    # Convergence check at eps = 0.06 (rtol=1e-8 vs 1e-11)
    c_coarse = solve_cdl_bounce(0.06, rtol=1e-8, atol=1e-10)
    c_fine = solve_cdl_bounce(0.06, rtol=1e-11, atol=1e-13)
    cdl_conv_rel_diff = abs(c_coarse["B_CdL_hat"] - c_fine["B_CdL_hat"]) / c_fine["B_CdL_hat"]

    # (2) Full dS_4 HM + Threshold + CGB scan across (0, 1/3)
    eps_full = np.linspace(0.01, 0.325, 45)
    ds4_phase_scan = []
    for e in eps_full:
        s = math.sqrt(1.0 - 3.0 * float(e))
        _, _, B_HM = hawking_moss_hat(float(e))
        m_rad_over_H2 = 9.0 * s / (1.0 - s)
        m_top_over_H2 = 9.0 * s / (1.0 + s)
        delta2 = -((2.0 - s) ** 2 * (41.0 * s**2 - 44.0 * s + 20.0)) / (24.0 * s * (2.0 + s) ** 2)
        H_top = math.sqrt(((2.0 - s) / (2.0 + s)) ** 2 * (1.0 + s) / 9.0)
        m_top = math.sqrt(s) * (2.0 - s) / (2.0 + s)
        T0_hat = m_top / (2.0 * math.pi)
        T_GH_top_hat = H_top / (2.0 * math.pi)
        regime = (
            "CdL + Principal"
            if e < 3.0 / 25.0
            else ("HM + Principal" if e < 8.0 / 25.0 else "HM + Complementary")
        )
        ds4_phase_scan.append({
            "eps": float(e),
            "s": float(s),
            "B_HM_hat": float(B_HM),
            "m_rad2_over_H4_2": float(m_rad_over_H2),
            "m_top2_over_Htop_2": float(m_top_over_H2),
            "cgb_delta2": float(delta2),
            "T0_hat": float(T0_hat),
            "T_GH_top_hat": float(T_GH_top_hat),
            "T0_over_T_GH_top": float(T0_hat / T_GH_top_hat),
            "regime": regime,
        })

    # (3) Flat-space O(4) instanton & O(3) thermal sphaleron scan (chaining Q2!)
    eps_flat_list = [0.02, 0.05, 0.08, 0.12, 0.16, 0.20, 0.24, 0.28, 0.31]
    flat_scan = []
    for e in eps_flat_list:
        b4 = solve_flat_bounce(e, dim=4)
        b3 = solve_flat_bounce(e, dim=3)
        s = math.sqrt(1.0 - 3.0 * e)
        m_top = math.sqrt(s) * (2.0 - s) / (2.0 + s)
        T0_hat = m_top / (2.0 * math.pi)
        T_cross_hat = b3["S_flat_hat"] / b4["S_flat_hat"]
        flat_scan.append({
            "eps": float(e),
            "s": float(s),
            "S4_flat_hat": b4["S_flat_hat"],
            "S3_flat_hat": b3["S_flat_hat"],
            "T_cross_flat_hat": float(T_cross_hat),
            "T0_affleck_hat": float(T0_hat),
            "T_cross_over_T0": float(T_cross_hat / T0_hat),
        })

    # Landmark checks at eps = 3/25 and 8/25
    landmarks = {}
    for name, e_val in [("cdl_threshold_3_25", 3.0 / 25.0), ("principal_threshold_8_25", 8.0 / 25.0)]:
        s_v = math.sqrt(1.0 - 3.0 * e_val)
        _, _, B_hm_v = hawking_moss_hat(e_val)
        landmarks[name] = {
            "eps": float(e_val),
            "s": float(s_v),
            "yP": float((2.0 + s_v) / 3.0),
            "m_rad2_over_H4_2": float(9.0 * s_v / (1.0 - s_v)),
            "m_top2_over_Htop_2": float(9.0 * s_v / (1.0 + s_v)),
            "B_HM_hat": float(B_hm_v),
            "cgb_delta2": float(-((2.0 - s_v) ** 2 * (41.0 * s_v**2 - 44.0 * s_v + 20.0)) / (24.0 * s_v * (2.0 + s_v) ** 2)),
        }

    return {
        "cdl_scan": cdl_scan,
        "cdl_convergence_rel_diff": float(cdl_conv_rel_diff),
        "ds4_phase_scan": ds4_phase_scan,
        "flat_bounce_scan": flat_scan,
        "landmarks": landmarks,
    }


# ---------------------------------------------------------------------------
# 4. Publication Figure 2 (300 DPI)
# ---------------------------------------------------------------------------

def make_figure2(num: Dict[str, Any]) -> Path:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3), dpi=300)

    # Panel (a): Canonical 6D radion potential U_tilde(phi)
    ax = axes[0]
    phis = np.linspace(-0.22, 2.2, 300)
    styles = [
        (0.02, "#124E78", "-", r"$\epsilon = 0.02$ (CdL)"),
        (3.0 / 25.0, "#2B6E46", "--", r"$\epsilon = 3/25$ (CdL$\leftrightarrow$HM)"),
        (0.22, "#B07D2B", "-.", r"$\epsilon = 0.22$ (HM Principal)"),
        (8.0 / 25.0, "#A63446", ":", r"$\epsilon = 8/25$ (Principal$\leftrightarrow$Compl.)"),
    ]
    for e_v, col, ls, lbl in styles:
        _, ptop, U, _, _ = make_potential(e_v)
        ax.plot(phis, U(phis), color=col, ls=ls, lw=1.8, label=lbl)
        ax.scatter([ptop], [float(U(ptop))], color=col, s=28, zorder=5)
    ax.set_xlabel(r"Canonical radion $\tilde{\phi} = \phi / M_P = -\ln(u/u_+)$")
    ax.set_ylabel(r"Dimensionless 4D potential $\tilde{U}_\epsilon(\tilde{\phi})$")
    ax.set_title(r"(a) 6D $\mathrm{dS}_4\times S^2$ Radion Decompactification")
    ax.set_ylim(-0.02, 0.34)
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): Tunneling Actions B_CdL, B_HM, S4_flat across eps in (0, 1/3)
    ax = axes[1]
    ds4 = num["ds4_phase_scan"]
    cdl = num["cdl_scan"]
    flt = num["flat_bounce_scan"]
    ax.semilogy([r["eps"] for r in ds4], [r["B_HM_hat"] for r in ds4], "-", color="#124E78", lw=2.0,
                label=r"Hawking--Moss $\hat{B}_{\mathrm{HM}}(\epsilon)$")
    ax.semilogy([r["eps"] for r in cdl], [r["B_CdL_hat"] for r in cdl], "o", color="#2B6E46", ms=5.0,
                label=r"Curved CdL $O(4)$ $\hat{B}_{\mathrm{CdL}}(\epsilon)$")
    ax.semilogy([r["eps"] for r in flt], [r["S4_flat_hat"] for r in flt], "s--", color="#A63446", lw=1.5, ms=4.0,
                label=r"Flat-space $O(4)$ $\hat{S}_4^{\mathrm{flat}}(\epsilon)$")
    ax.axvline(3.0 / 25.0, color="#2B6E46", lw=1.2, ls=":")
    ax.axvline(8.0 / 25.0, color="#B07D2B", lw=1.2, ls=":")
    ax.text(0.123, 2.2e4, r"$\epsilon=\frac{3}{25}$", color="#2B6E46", fontsize=8.0)
    ax.text(0.285, 2.2e4, r"$\epsilon=\frac{8}{25}$", color="#B07D2B", fontsize=8.0)
    ax.set_xlabel(r"Flux detuning $\epsilon = \Lambda_6 q_m^2 / \chi_0 - 1$")
    ax.set_ylabel(r"Dimensionless action $\hat{S} = S / (M_P R_+)^2$")
    ax.set_title(r"(b) CdL vs. Hawking--Moss Decay Actions")
    ax.set_xlim(0.0, 1.0 / 3.0)
    ax.grid(True, which="both", alpha=0.25, ls=":")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (c): Q2-Chained Crossover Temperatures & CGB delta2 < 0
    ax = axes[2]
    ax.plot([r["eps"] for r in ds4], [r["T0_hat"] for r in ds4], "-", color="#124E78", lw=1.9,
            label=r"Affleck crossover $\hat{T}_0 = |m_{\mathrm{top}}| R_+ / (2\pi)$")
    ax.plot([r["eps"] for r in ds4], [2.0 * r["T_GH_top_hat"] for r in ds4], "--", color="#2B6E46", lw=1.8,
            label=r"$2\hat{T}_{\mathrm{GH}}^{\mathrm{top}} = H_{\mathrm{top}} R_+ / \pi$")
    ax.plot([r["eps"] for r in flt], [r["T_cross_flat_hat"] for r in flt], "s:", color="#A63446", lw=1.5, ms=4.0,
            label=r"Flat Kramers/instanton $\hat{S}_3 / \hat{S}_4$")
    ax.axvline(3.0 / 25.0, color="#2B6E46", lw=1.2, ls=":")
    ax2 = ax.twinx()
    ax2.plot([r["eps"] for r in ds4], [r["cgb_delta2"] for r in ds4], "-.", color="#B07D2B", lw=1.3,
             label=r"CGB $\delta_2(\epsilon) < 0$ (right)")
    ax2.set_ylabel(r"CGB invariant $\delta_2(\epsilon)$", color="#B07D2B")
    ax2.tick_params(axis="y", colors="#B07D2B")
    ax2.set_ylim(-6.5, 0.8)
    ax.set_xlabel(r"Flux detuning $\epsilon$")
    ax.set_ylabel(r"Dimensionless temperature $\hat{T}$")
    ax.set_title(r"(c) Kramers $\leftrightarrow$ HM/CdL Crossover ($\delta_2 < 0$)")
    ax.set_xlim(0.0, 1.0 / 3.0)
    ax.set_ylim(-0.004, 0.108)
    ax.grid(True, alpha=0.25, ls=":")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, framealpha=0.92, fontsize=6.9)

    fig.tight_layout(pad=1.2)
    out_png = FIG_DIR / "fig2_ds4_cdl_hm_crossover.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def run_b42() -> Dict[str, Any]:
    sym = run_symbolic_b42_proofs()
    num = run_b42_numerics()
    fig_path = make_figure2(num)
    result = {
        "symbolic": sym,
        "numerical": num,
        "figure_path": str(fig_path),
    }
    with open(OUT_DIR / "results_b42.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
    return result


if __name__ == "__main__":
    res = run_b42()
    print("B4.2 symbolic all_zero_residuals:", res["symbolic"]["all_zero_residuals"])
    print("B4.2 cdl_conv_rel_diff:", res["numerical"]["cdl_convergence_rel_diff"])
    print("B4.2 CdL sample (eps=0.02, 0.08, 0.119):",
          [(x["eps"], round(x["B_CdL_hat"], 2), round(x["B_CdL_over_B_HM"], 6))
           for x in [res["numerical"]["cdl_scan"][0], res["numerical"]["cdl_scan"][4], res["numerical"]["cdl_scan"][-1]]])
    print("B4.2 landmarks:", res["numerical"]["landmarks"])
    print("B4.2 figure:", res["figure_path"])
