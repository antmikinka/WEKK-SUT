"""B7.1: Classical 5D C^0 Inextendability vs. Quantum Horowitz-Marolf Essential Self-Adjointness.

Derives symbolically (SymPy zero-residual proofs) and evaluates numerically:
  1. Exact 5D warped-to-conformal reduction:
       ds^2 = e^{2 sigma(u)} g_{mu nu}(x) dx^mu dx^nu + du^2
            = C z^{-2p} (g_{mu nu}(x) dx^mu dx^nu + dz^2)
     with alpha_0(kappa) = (sqrt(kappa) - 2) / (2*(2*sqrt(kappa) - 1)),
     p(kappa) = (2 - sqrt(kappa)) / (3*sqrt(kappa)), k(kappa) = p/(1-p) = -alpha_0.
  2. Exact Liouville reduction of the non-minimally coupled 5D Klein-Gordon
     operator (-Box_g + M_5^2 + xi * Rhat) Phi = 0 via Phi = a(z)^(-3/2) psi(z) phi(x):
       H_HM = -d^2/dz^2 + V_eff(z),  V_eff(z) = (nu^2 - 1/4)/z^2 + 4*xi*Lam4 + a(z)^2*M_5^2,
     proving exact 5D Ricci identity a^2 Rhat = 4*Lam4 - 4*p*(3*p+2)/z^2 (matching M1-I)
     and exact index formula:
       nu(kappa, xi)^2 = (3 - 4*(4 - kappa)*xi) / (3*kappa).
  3. Weyl limit-point (nu >= 1) vs. limit-circle (0 <= nu < 1) vs. unstable (nu^2 < 0)
     phase boundaries across kappa in (1/4, 4]:
       xi_LP(kappa)   = 3*(1 - kappa) / (4*(4 - kappa)),
       xi_stab(kappa) = 3 / (4*(4 - kappa)),
     plus conformal coupling xi_c = 3/16 (nu = 1/2), minimal coupling nu_min = 1/sqrt(kappa),
     spin-2 graviton (nu_grav = 0) vs. spin-0 radion (nu_rad = 1), and exact smooth
     turn-off at real-analytic kappa = 4 (p = k = 0 => nu = 1/2, V_sing = 0).
  4. Exact Bessel/Hankel self-adjoint extension S-matrix R(kz; nu, theta_SA),
     proving |R|^2 = 1 identically and computing Wigner reflection phase & time delay.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import scipy.special as sps
import sympy as sp


def prove_b71_symbolic() -> Dict[str, Any]:
    """Run zero-residual SymPy proofs for B7.1."""
    kappa = sp.Symbol("kappa", positive=True)
    xi = sp.Symbol("xi", real=True)
    z, C, Lam4 = sp.symbols("z C Lam4", positive=True)
    Lam4_r = sp.Symbol("Lam4_r", real=True)
    p = sp.Symbol("p", real=True)

    # 1. Exact M1-I exponent relations
    alpha0 = (sp.sqrt(kappa) - 2) / (2 * (2 * sp.sqrt(kappa) - 1))
    p_k = (2 - sp.sqrt(kappa)) / (3 * sp.sqrt(kappa))
    k_k = sp.simplify(p_k / (1 - p_k))
    res_k_alpha0 = sp.simplify(k_k + alpha0)
    res_p_k = sp.simplify(p_k - k_k / (k_k + 1))

    # 2. Exact Liouville reduction of 5D Klein-Gordon radial part:
    #    a(z)^(-3/2) * (a(z)^(-3) * d/dz (a(z)^3 * d/dz (a(z)^(-3/2) * psi(z))))
    psi = sp.Function("psi")(z)
    a = sp.sqrt(C) * z ** (-p)
    Phi_z = a ** (-sp.Rational(3, 2)) * psi
    radial_op = sp.simplify(a ** (-5) * sp.diff(a**3 * sp.diff(Phi_z, z), z))
    # Multiply by a^(7/2) to compare with psi'' - ((a^(3/2))'' / a^(3/2)) * psi
    a32 = a ** sp.Rational(3, 2)
    V_min_expr = sp.simplify(sp.diff(a32, z, 2) / a32)
    schro_expected = a ** (-sp.Rational(7, 2)) * (sp.diff(psi, z, 2) - V_min_expr * psi)
    res_liouville = sp.simplify(radial_op - schro_expected)
    res_vmin_formula = sp.simplify(V_min_expr - 3 * p * (3 * p + 2) / (4 * z**2))

    # 3. Exact 5D Ricci scalar under conformal rescaling ghat = a(z)^2 gbar
    #    Rhat = a^-2 [ Rbar - 8 Boxbar(ln a) - 12 (nabla ln a)^2 ]
    Phi_conf = sp.log(a)
    a2_Rhat = sp.simplify(4 * Lam4_r - 8 * sp.diff(Phi_conf, z, 2) - 12 * sp.diff(Phi_conf, z) ** 2)
    # Cross-check against M1-I proper-distance Ricci scalar Rhat ~ 4*alpha0*(2-5*alpha0) u^-2
    alpha_p = -p / (1 - p)
    a2_Rhat_m1 = sp.simplify(4 * alpha_p * (2 - 5 * alpha_p) / ((1 - alpha_p) ** 2 * z**2))
    res_ricci_m1 = sp.simplify(a2_Rhat.subs(Lam4_r, 0) - a2_Rhat_m1)
    res_ricci_p = sp.simplify(a2_Rhat.subs(Lam4_r, 0) + 4 * p * (3 * p + 2) / z**2)

    # 4. Combined effective potential V_eff = V_min + xi * a^2 * Rhat(Lam4=0)
    V_sing = sp.simplify(V_min_expr + xi * a2_Rhat.subs(Lam4_r, 0))
    res_vsing_p = sp.simplify(V_sing - (3 - 16 * xi) * p * (3 * p + 2) / (4 * z**2))

    # Substitute p = p(kappa) to derive nu(kappa, xi)^2
    V_sing_kappa = sp.simplify(V_sing.subs(p, p_k))
    nu_sq_expr = sp.simplify(V_sing_kappa * z**2 + sp.Rational(1, 4))
    nu_sq_closed = (3 - 4 * (4 - kappa) * xi) / (3 * kappa)
    res_nu_sq = sp.simplify(nu_sq_expr - nu_sq_closed)

    # Check special cases: minimal (xi=0), conformal (xi=3/16), analytic endpoint (kappa=4)
    res_minimal = sp.simplify(nu_sq_expr.subs(xi, 0) - 1 / kappa)
    res_conformal = sp.simplify(nu_sq_expr.subs(xi, sp.Rational(3, 16)) - sp.Rational(1, 4))
    res_kappa4_nu = sp.simplify(nu_sq_expr.subs(kappa, 4) - sp.Rational(1, 4))
    res_kappa4_vsing = sp.simplify(V_sing_kappa.subs(kappa, 4))

    # Phase boundaries: nu^2 = 1 (limit-point) and nu^2 = 0 (Friedrichs stability)
    xi_LP = sp.simplify(sp.solve(nu_sq_closed - 1, xi)[0])
    xi_stab = sp.simplify(sp.solve(nu_sq_closed, xi)[0])
    res_xi_lp = sp.simplify(xi_LP - 3 * (1 - kappa) / (4 * (4 - kappa)))
    res_xi_stab = sp.simplify(xi_stab - 3 / (4 * (4 - kappa)))
    res_lp_at_1 = sp.simplify(xi_LP.subs(kappa, 1))

    # 5. Graviton (Z(z) ~ z => A = sqrt(Z) ~ z^(1/2)) and Radion (W_SUSY = 1/(2z))
    A_grav = z ** sp.Rational(1, 2)
    W_susy = sp.diff(A_grav, z) / A_grav
    V_grav = sp.simplify(W_susy**2 + sp.diff(W_susy, z))
    V_rad = sp.simplify(W_susy**2 - sp.diff(W_susy, z))
    res_vgrav = sp.simplify(V_grav - (-sp.Rational(1, 4) / z**2))
    res_vrad = sp.simplify(V_rad - (sp.Rational(3, 4) / z**2))

    # 6. Scattering S-matrix unitarity |R|^2 = 1 for real self-adjoint extension parameter gamma
    gamma_r, nu_r = sp.symbols("gamma_r nu_r", real=True)
    R_sym = (
        sp.exp(-sp.I * (nu_r + sp.Rational(1, 2)) * sp.pi)
        * (1 + gamma_r * sp.exp(sp.I * nu_r * sp.pi))
        / (1 + gamma_r * sp.exp(-sp.I * nu_r * sp.pi))
    )
    res_smatrix_unitary = sp.simplify(sp.expand_complex(R_sym * sp.conjugate(R_sym)) - 1)

    residuals = {
        "k_plus_alpha0": str(res_k_alpha0),
        "p_from_k": str(res_p_k),
        "liouville_5d_kg": str(res_liouville),
        "vmin_p_formula": str(res_vmin_formula),
        "ricci_m1_match": str(res_ricci_m1),
        "ricci_p_formula": str(res_ricci_p),
        "vsing_p_formula": str(res_vsing_p),
        "nu_sq_closed": str(res_nu_sq),
        "nu_sq_minimal": str(res_minimal),
        "nu_sq_conformal_xi_3_16": str(res_conformal),
        "kappa4_nu_sq": str(res_kappa4_nu),
        "kappa4_vsing": str(res_kappa4_vsing),
        "xi_LP_formula": str(res_xi_lp),
        "xi_stab_formula": str(res_xi_stab),
        "xi_LP_at_kappa1": str(res_lp_at_1),
        "graviton_V_eff": str(res_vgrav),
        "radion_V_eff": str(res_vrad),
        "smatrix_unitarity": str(res_smatrix_unitary),
    }
    assert all(v == "0" for v in residuals.values()), f"Non-zero SymPy residual: {residuals}"

    return {
        "sympy_checks_passed": len(residuals),
        "all_zero_residual": True,
        "residuals": residuals,
        "formulas": {
            "nu_sq": "(3 - 4*(4 - kappa)*xi)/(3*kappa)",
            "nu_minimal": "1/sqrt(kappa)",
            "xi_LP": "3*(1 - kappa)/(4*(4 - kappa))",
            "xi_stab": "3/(4*(4 - kappa))",
            "xi_conformal_5d": "3/16",
            "nu_graviton": 0.0,
            "nu_radion": 1.0,
        },
    }


def compute_nu_kappa_xi(kappa: float, xi: float) -> float:
    """Compute signed-root nu = sqrt(max(0, nu^2)) or NaN if unstable (nu^2 < 0)."""
    nu_sq = (3.0 - 4.0 * (4.0 - kappa) * xi) / (3.0 * kappa)
    return math.sqrt(nu_sq) if nu_sq >= 0.0 else float("nan")


def classify_hm_phase(kappa: float, xi: float) -> str:
    """Classify Horowitz-Marolf Weyl regime at (kappa, xi)."""
    if abs(kappa - 4.0) < 1e-12:
        return "analytic_turnoff"
    nu_sq = (3.0 - 4.0 * (4.0 - kappa) * xi) / (3.0 * kappa)
    if nu_sq < 0.0:
        return "unstable_unbounded_below"
    if nu_sq < 1.0 - 1e-12:
        return "limit_circle_quantum_singular"
    return "limit_point_quantum_regular"


def reflection_amplitude(kz: float, nu: float, theta_sa: float, mu0: float = 1.0) -> complex:
    """Exact Bessel/Hankel reflection amplitude R(kz; nu, theta_SA) on (0, inf)."""
    if nu >= 1.0 - 1e-12 or abs(theta_sa) < 1e-15:
        gamma = 0.0
    else:
        gamma = (
            math.tan(theta_sa)
            * math.gamma(1.0 - nu)
            / math.gamma(1.0 + nu)
            * (kz / (2.0 * mu0)) ** (2.0 * nu)
        )
    return np.exp(-1j * (nu + 0.5) * math.pi) * (1.0 + gamma * np.exp(1j * nu * math.pi)) / (
        1.0 + gamma * np.exp(-1j * nu * math.pi)
    )


def compute_b71_phase_data() -> Dict[str, Any]:
    """Compute Regime I/II/III landmarks, phase boundaries, and S-matrix phase curves."""
    landmarks_kappa = [
        ("regime_I_II_boundary", 16.0 / 25.0),
        ("minimal_LP_LC_transition", 1.0),
        ("codim3_threshold", 64.0 / 49.0),
        ("regime_II_III_boundary", 25.0 / 16.0),
        ("regime_III_interior_low", 2.0),
        ("regime_III_interior_mid", 2.25),
        ("regime_III_interior_high", 3.0),
        ("analytic_endpoint", 4.0),
    ]
    landmarks: List[Dict[str, Any]] = []
    for label, kap in landmarks_kappa:
        alpha0 = (math.sqrt(kap) - 2.0) / (2.0 * (2.0 * math.sqrt(kap) - 1.0))
        p_val = (2.0 - math.sqrt(kap)) / (3.0 * math.sqrt(kap))
        k_val = p_val / (1.0 - p_val)
        nu_min = 1.0 / math.sqrt(kap)
        if abs(kap - 4.0) < 1e-12:
            xi_lp = None
            xi_st = None
        else:
            xi_lp = 3.0 * (1.0 - kap) / (4.0 * (4.0 - kap))
            xi_st = 3.0 / (4.0 * (4.0 - kap))
        landmarks.append(
            {
                "label": label,
                "kappa": kap,
                "alpha0": alpha0,
                "p": p_val,
                "k": k_val,
                "nu_minimal": nu_min,
                "c_minimal": nu_min**2 - 0.25,
                "hm_regime_minimal": classify_hm_phase(kap, 0.0),
                "xi_LP": xi_lp,
                "xi_stab": xi_st,
            }
        )

    # S-matrix reflection phase vs theta_SA at Regime III benchmark kappa = 2.25 (nu = 2/3)
    nu_bench = 2.0 / 3.0
    kz_bench = 3.0
    thetas = np.linspace(0.0, math.pi, 181, endpoint=False)
    phases = []
    unitarity_errs = []
    wigner_delays = []
    dk = 1e-5
    for th in thetas:
        r0 = reflection_amplitude(kz_bench, nu_bench, float(th))
        rp = reflection_amplitude(kz_bench + dk, nu_bench, float(th))
        rm = reflection_amplitude(kz_bench - dk, nu_bench, float(th))
        ph0 = float(np.angle(r0))
        dphi_dk = float(np.angle(rp / rm) / (2.0 * dk))
        tau_w = dphi_dk / (2.0 * kz_bench)  # tau_W = 2 * d(delta)/dE = (1/(2k)) * d(arg R)/dk
        phases.append(ph0)
        unitarity_errs.append(abs(abs(r0) ** 2 - 1.0))
        wigner_delays.append(tau_w)

    return {
        "landmarks": landmarks,
        "smatrix_bench": {
            "kappa": 2.25,
            "nu": nu_bench,
            "kz": kz_bench,
            "max_unitarity_err": float(max(unitarity_errs)),
            "theta_grid_rad": [float(x) for x in thetas[::15]],
            "arg_R_rad": [phases[i] for i in range(0, len(thetas), 15)],
            "wigner_delay": [wigner_delays[i] for i in range(0, len(thetas), 15)],
        },
    }


def run_b71() -> Dict[str, Any]:
    return {
        "symbolic": prove_b71_symbolic(),
        "numerical": compute_b71_phase_data(),
    }


if __name__ == "__main__":
    import json

    out = run_b71()
    print(json.dumps(out["symbolic"], indent=2))
    print("Landmarks:", len(out["numerical"]["landmarks"]))
    print("Max S-matrix unitarity err:", out["numerical"]["smatrix_bench"]["max_unitarity_err"])
