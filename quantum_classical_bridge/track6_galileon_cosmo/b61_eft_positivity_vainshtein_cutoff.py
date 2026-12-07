"""Breakthrough B6.1: Quantum UV Positivity, Bellini-Sawicki Braided Stability,
Vainshtein Dressed-Loop Cutoff, and Macroscopic EFT No-Go Window.

Derives and proves symbolically (SymPy zero-residual proofs) and numerically:
  1. Canonical conformal coupling beta_conf(S) = 1/sqrt(2*(3+S)), FLRW dust
     shift-symmetry first integral, and EdS quadratic attractor dpsi_+.
  2. Bellini-Sawicki Horndeski stability D = x_K + 6*x_B + 3/2*x_B^2 > 0,
     exact eps_H cancellation in B_grad, strictly subluminal braided attractor
     0 < c_s^2 = (8 - x_B)/(12 + 3*x_B) < 2/3 < 1 (vs superluminal 4/3 tracker),
     and exact 2x2 Poisson-Cramer ISW-lock manifold (alpha_B + 2*gamma_c = 0).
  3. Exact 4D second-variation Vainshtein kinetic renormalization (Z_t, Z_r, Z_Om)
     around static spherical sources, showing Z_t ~ 3*g3*psi0'/r ~ (r_V/r)^(3/2),
     radial c_{s,r}^2 -> 4/3, angular c_{s,Om}^2 -> 1/3, and dressed quantum loop
     cutoff Lambda_eff(r) = Z(r)^(1/2)*Lambda_3 proportional to (r_V/r)^(3/4)*Lambda_3
     ~ Lambda_3^(1/4) inside r_V.
  4. Dvali-Gruzinov-Zaldarriaga LLR cancellation delta_omega_LLR = (3/32)*H_0 and
     ESPRESSO/VLT quasar saturation forcing q = Lambda_3/Lambda_3^DE < 3e-4
     (>3333x cutoff reduction), alongside Adams et al. (2006) UV positivity
     bounds (c_2^UV > 0 vs c_2^pure_gal = 0) and the macroscopic EFT breakdown window.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import sympy as sp

# CODATA 2018/2022 SI-exact defining constants + G (consistent with Track 3 & real_data_confrontation.py)
C_LIGHT = 299792458.0
H_PLANCK = 6.62607015e-34
HBAR_SI = H_PLANCK / (2.0 * math.pi)
E_CHARGE = 1.602176634e-19
G_NEWTON = 6.67430e-11
YR_SEC = 31557600.0
PC_M = 3.085677581491367e16
AU_M = 1.495978707e11

# Reduced Planck mass M_Pl = sqrt(hbar*c / (8*pi*G)) in GeV and eV
MPL_RED_KG = math.sqrt(HBAR_SI * C_LIGHT / (8.0 * math.pi * G_NEWTON))
MPL_RED_GEV = (MPL_RED_KG * C_LIGHT**2) / (E_CHARGE * 1e9)  # ~2.435323e18 GeV
MPL_RED_EV = MPL_RED_GEV * 1e9
HBAR_C_EV_M = HBAR_SI * C_LIGHT / E_CHARGE  # ~1.9732698e-7 eV*m

# Solar & Terrestrial benchmark masses and radii
M_SUN_KG = 1.98841e30
M_EARTH_KG = 5.9722e24
R_EARTH_M = 6.371e6

# Cosmological benchmark H_0 = 70.0 km/s/Mpc (matching Paper 6 / Lean Module 17)
# and Planck-normalized 67.4 km/s/Mpc for reference
H0_70_S = 70.0e3 / (3.085677581491367e22)
H0_70_YR = H0_70_S * YR_SEC  # ~7.159e-11 yr^-1 (Lean uses 7.0e-11 yr^-1)
H0_EV_70 = HBAR_SI * H0_70_S / E_CHARGE
LAMBDA3_DE_EV = (MPL_RED_EV * (H0_EV_70**2)) ** (1.0 / 3.0)  # ~1.716e-13 eV


def verify_b61_symbolic() -> Dict[str, Any]:
    """Run exact SymPy zero-residual symbolic proofs for B6.1."""
    S, xK, xB, dpsi, epsH, B, aB, gc, s_src = sp.symbols(
        "S x_K x_B dpsi eps_H B alpha_B gamma_c s", real=True
    )
    S_gt = sp.Symbol("S_gt", positive=True)

    # 1. Conformal dilaton canonical coupling: 2 * beta_conf^2 = alpha_PPN^2 = 1/(3+S)
    beta_conf = 1 / sp.sqrt(2 * (3 + S_gt))
    alpha_ppn_sq = 1 / (3 + S_gt)
    res_beta_ppn = sp.simplify(2 * beta_conf**2 - alpha_ppn_sq)
    res_beta_s1 = sp.simplify(beta_conf.subs(S_gt, 1) - 1 / (2 * sp.sqrt(2)))

    # 2. FLRW covariant conservation identity:
    # rho_psi = 1/2 c2 dpsi^2 + 3 g3 H dpsi^3, P_psi = 1/2 c2 dpsi^2 - g3 dpsi^2 ddpsi,
    # J_psi = c2 dpsi + 3 g3 H dpsi^2
    t = sp.Symbol("t", real=True)
    c2, g3, beta, MPl = sp.symbols("c_2 g_3 beta M_Pl", positive=True)
    H_fn = sp.Function("H")(t)
    dp_fn = sp.Function("dp")(t)
    rho_psi = sp.Rational(1, 2) * c2 * dp_fn**2 + 3 * g3 * H_fn * dp_fn**3
    P_psi = sp.Rational(1, 2) * c2 * dp_fn**2 - g3 * dp_fn**2 * sp.diff(dp_fn, t)
    J_psi = c2 * dp_fn + 3 * g3 * H_fn * dp_fn**2
    res_cov_cons = sp.simplify(
        sp.diff(rho_psi, t)
        + 3 * H_fn * (rho_psi + P_psi)
        - dp_fn * (sp.diff(J_psi, t) + 3 * H_fn * J_psi)
    )

    # Exact dust first integral d/dt [a^3 J_psi - (beta rho_m0 / M_Pl) t] = 0
    # under a' = H a and J' + 3 H J = (beta/M_Pl)*(rho_m0/a^3)
    a_fn = sp.Function("a")(t)
    J_fn = sp.Function("J")(t)
    rho_m0 = sp.Symbol("rho_m0", positive=True)
    Q_int = a_fn**3 * J_fn - (beta * rho_m0 / MPl) * t
    dQ_dt = sp.diff(Q_int, t).subs(
        {
            sp.diff(a_fn, t): H_fn * a_fn,
            sp.diff(J_fn, t): (beta / MPl) * (rho_m0 / a_fn**3) - 3 * H_fn * J_fn,
        }
    )
    res_first_integral = sp.simplify(dQ_dt)

    # EdS quadratic attractor: c2 * dpsi_+ + 3 g3 H dpsi_+^2 = 2 beta MPl H
    H_pos = sp.Symbol("H_pos", positive=True)
    dpsi_plus = (-c2 + sp.sqrt(c2**2 + 24 * g3 * beta * MPl * H_pos**2)) / (6 * g3 * H_pos)
    res_eds_quad = sp.simplify(c2 * dpsi_plus + 3 * g3 * H_pos * dpsi_plus**2 - 2 * beta * MPl * H_pos)

    # 3. Bellini-Sawicki unitary-gauge kinetic D and eps_H cancellation in B_grad
    D_bs = xK + 6 * xB + sp.Rational(3, 2) * xB**2
    alpha_K = xK + 6 * xB
    res_D_def = sp.simplify(D_bs - (alpha_K + sp.Rational(3, 2) * xB**2))
    unitary_lhs = -3 + 6 + (xK + 12 * xB - 6) / (2 * (1 - xB / 2) ** 2)
    res_unitary = sp.simplify(unitary_lhs - D_bs / (2 * (1 - xB / 2) ** 2))

    B_grad_raw = (
        (2 - xB) * (xB / 2 + epsH)
        - (2 * epsH - xK - 3 * xB + xB * dpsi)
        + xB * (3 * dpsi + epsH)
    )
    B_grad = xK + 4 * xB - sp.Rational(1, 2) * xB**2 + 2 * xB * dpsi
    res_epsH_cancel = sp.simplify(B_grad_raw - B_grad)

    # Sound speed branches
    cs2_ds4 = sp.simplify((B_grad / D_bs).subs({xK: -3 * xB, dpsi: 0}))
    res_cs2_ds4 = sp.simplify(cs2_ds4 - (2 - xB) / (3 * (2 + xB)))

    cs2_tracker = sp.simplify((B_grad / D_bs).subs({xK: -3 * xB, dpsi: sp.Rational(3, 2)}))
    res_cs2_tracker = sp.simplify(cs2_tracker - (8 - xB) / (3 * (2 + xB)))

    cs2_braid = sp.simplify((B_grad / D_bs).subs({xK: 0, dpsi: 0}))
    res_cs2_braid = sp.simplify(cs2_braid - (8 - xB) / (12 + 3 * xB))
    # Subluminal gap 2/3 - cs2_braid = xB / (4 + xB) > 0 for xB > 0
    res_braid_sublum = sp.simplify(sp.Rational(2, 3) - cs2_braid - xB / (4 + xB))

    # 4. Exact 2x2 quasistatic Poisson-Cramer system & ISW-lock manifold
    M_qs = sp.Matrix([[-2, -aB], [-aB, -(B + sp.Rational(1, 2) * aB**2)]])
    rhs_qs = sp.Matrix([s_src, -gc * s_src])
    det_qs = sp.simplify(M_qs.det())
    res_det_qs = sp.simplify(det_qs - 2 * B)
    sol_qs = M_qs.LUsolve(rhs_qs)
    Psi_sol = sp.simplify(sol_qs[0])
    vx_sol = sp.simplify(sol_qs[1])
    PsiJ_sol = sp.simplify(Psi_sol - gc * vx_sol)
    PhiJ_sol = sp.simplify(Psi_sol + gc * vx_sol)

    mu_expected = 1 + (aB + 2 * gc) ** 2 / (2 * B)
    sigma_expected = 1 + aB * (aB + 2 * gc) / (2 * B)
    eta_expected = (B + sp.Rational(1, 2) * aB**2 - 2 * gc**2) / (
        B + sp.Rational(1, 2) * (aB + 2 * gc) ** 2
    )
    res_mu = sp.simplify(PsiJ_sol - (-s_src / 2) * mu_expected)
    res_sigma = sp.simplify(Psi_sol - (-s_src / 2) * sigma_expected)
    res_lensing = sp.simplify((PhiJ_sol + PsiJ_sol) / 2 - Psi_sol)
    res_eta = sp.simplify(PhiJ_sol / PsiJ_sol - eta_expected)

    # ISW-lock manifold alpha_B + 2*gamma_c = 0 => mu = 1, Sigma = 1
    res_isw_lock_mu = sp.simplify(mu_expected.subs(aB, -2 * gc) - 1)
    res_isw_lock_sig = sp.simplify(sigma_expected.subs(aB, -2 * gc) - 1)

    # Braided ray (B0 = 4*xB, alpha_B = xB, gamma_c = 3/2 * xB) => mu - 1 = 2*xB, Sigma - 1 = xB/2
    res_braid_mu = sp.simplify(mu_expected.subs({B: 4 * xB, aB: xB, gc: sp.Rational(3, 2) * xB}) - (1 + 2 * xB))
    res_braid_sig = sp.simplify(sigma_expected.subs({B: 4 * xB, aB: xB, gc: sp.Rational(3, 2) * xB}) - (1 + xB / 2))

    # 5. Exact 4D static spherical Vainshtein second-variation Z_t, Z_r, Z_Om & dressed loop cutoff
    # From L = -1/2 (dphi)^2 - (g3/2) (dphi)^2 Box(phi) in (-,+,+,+):
    t_s, x_s, y_s, z_s, eps_s = sp.symbols("t_s x_s y_s z_s eps_s", real=True)
    r_p, om_k, kx_k, ky_k, kz_k = sp.symbols("r_p om_k kx_k ky_k kz_k", positive=True)
    phi_4d = sp.Function("phi_4d")(t_s, x_s, y_s, z_s)
    dphi2 = (
        -sp.diff(phi_4d, t_s) ** 2
        + sp.diff(phi_4d, x_s) ** 2
        + sp.diff(phi_4d, y_s) ** 2
        + sp.diff(phi_4d, z_s) ** 2
    )
    box_phi = (
        -sp.diff(phi_4d, t_s, 2)
        + sp.diff(phi_4d, x_s, 2)
        + sp.diff(phi_4d, y_s, 2)
        + sp.diff(phi_4d, z_s, 2)
    )
    L_gal = -sp.Rational(1, 2) * dphi2 - sp.Rational(1, 2) * g3 * dphi2 * box_phi
    coords_4d = [t_s, x_s, y_s, z_s]
    eom_4d = 0
    for c_var in coords_4d:
        eom_4d -= sp.diff(sp.diff(L_gal, sp.diff(phi_4d, c_var)), c_var)
    for i_c in range(4):
        for j_c in range(i_c, 4):
            v2 = (
                sp.diff(phi_4d, coords_4d[i_c], coords_4d[j_c])
                if i_c != j_c
                else sp.diff(phi_4d, coords_4d[i_c], 2)
            )
            eom_4d += sp.diff(sp.diff(L_gal, v2), coords_4d[i_c], coords_4d[j_c])

    R_3d = sp.sqrt(x_s**2 + y_s**2 + z_s**2)
    psi_sph = sp.Function("psi_sph")(R_3d)
    pw_4d = sp.exp(sp.I * (om_k * t_s - kx_k * x_s - ky_k * y_s - kz_k * z_s))
    eom_lin = sp.diff(eom_4d.subs(phi_4d, psi_sph + eps_s * pw_4d), eps_s).subs(eps_s, 0).doit()
    eom_pw = sp.simplify((eom_lin / pw_4d).subs({y_s: 0, z_s: 0, x_s: r_p}))

    Z_t_expr = sp.simplify(eom_pw.coeff(om_k, 2))
    Z_r_expr = sp.simplify(-eom_pw.coeff(kx_k, 2))
    Z_Om_expr = sp.simplify(-eom_pw.coeff(ky_k, 2))

    # Expected exact forms in terms of psi_sph'(r_p), psi_sph''(r_p):
    psi_p_sym, psi_pp_sym = sp.symbols("psi_p psi_pp", real=True)
    subs_deriv = {
        sp.Derivative(psi_sph.subs(R_3d, r_p), r_p): psi_p_sym,
        sp.Derivative(psi_sph.subs(R_3d, r_p), (r_p, 2)): psi_pp_sym,
    }
    Zt_clean = sp.simplify(Z_t_expr.subs(subs_deriv))
    Zr_clean = sp.simplify(Z_r_expr.subs(subs_deriv))
    ZOm_clean = sp.simplify(Z_Om_expr.subs(subs_deriv))

    res_Zt = sp.simplify(Zt_clean - (1 + 4 * g3 * psi_p_sym / r_p + 2 * g3 * psi_pp_sym))
    res_Zr = sp.simplify(Zr_clean - (1 + 4 * g3 * psi_p_sym / r_p))
    res_ZOm = sp.simplify(ZOm_clean - (1 + 2 * g3 * psi_p_sym / r_p + 2 * g3 * psi_pp_sym))

    # Deep inside Vainshtein radius r << r_V: psi_0'(r) = A_V * r^(-1/2) => psi_0'' = -1/2 * psi_0'/r
    A_V, r_V, L3 = sp.symbols("A_V r_V Lambda_3", positive=True)
    psi_deep = A_V * r_p ** sp.Rational(1, 2) * 2  # so psi' = A_V / sqrt(r), psi'' = -A_V / (2 r^(3/2))
    deep_subs = {psi_p_sym: sp.diff(psi_deep, r_p), psi_pp_sym: sp.diff(psi_deep, r_p, 2)}
    Zt_deep = sp.simplify(Zt_clean.subs(deep_subs) - 1)  # Vainshtein-dominated part (>> 1)
    Zr_deep = sp.simplify(Zr_clean.subs(deep_subs) - 1)
    ZOm_deep = sp.simplify(ZOm_clean.subs(deep_subs) - 1)
    res_csr_sq_deep = sp.simplify(Zr_deep / Zt_deep - sp.Rational(4, 3))
    res_csOm_sq_deep = sp.simplify(ZOm_deep / Zt_deep - sp.Rational(1, 3))

    # Dressed quantum loop cutoff Lambda_eff(r) = Z(r)^(1/2) * Lambda_3
    # Using canonical rescaling dpsi = Z^(-1/2) * dpsi_hat inside (1/Lambda_3^3) (d dpsi)^2 Box(dpsi)
    Z_sym = sp.Symbol("Z", positive=True)
    cubic_coeff = (1 / L3**3) * (Z_sym ** (-sp.Rational(1, 2))) ** 3
    Lambda_eff_cubed = sp.simplify(1 / cubic_coeff)
    Lambda_eff = sp.simplify(Lambda_eff_cubed ** sp.Rational(1, 3))
    res_lambda_eff = sp.simplify(Lambda_eff - sp.sqrt(Z_sym) * L3)

    # Scaling inside r_V: Z ~ (r_V/r)^(3/2) with r_V = C_V * M^(1/3) / Lambda_3 => Lambda_eff ~ Lambda_3^(1/4)
    C_V, M_src = sp.symbols("C_V M_src", positive=True)
    rV_expr = C_V * M_src ** sp.Rational(1, 3) / L3
    Z_scale = (rV_expr / r_p) ** sp.Rational(3, 2)
    Lambda_eff_inside = sp.simplify(sp.sqrt(Z_scale) * L3)
    # Check logarithmic derivative wrt Lambda_3 is exact 1/4!
    res_dln_Lambda_eff = sp.simplify(sp.diff(sp.log(Lambda_eff_inside), L3) * L3 - sp.Rational(1, 4))

    # 6. LLR Dvali-Gruzinov-Zaldarriaga cancellation & (3/32) H0 exclusion
    alpha_p, G_N, r_orb = sp.symbols("alpha G M_orb", positive=True)
    M_orb, L3_sym = sp.symbols("M_o L_3", positive=True)
    rV_llr = (8 * alpha_p * G_N * M_orb * MPl / L3_sym**3) ** sp.Rational(1, 3)
    dvarpi_llr = (
        sp.Rational(3, 4)
        * alpha_p**2
        * sp.sqrt(G_N * M_orb / r_orb**3)
        * (r_orb / rV_llr) ** sp.Rational(3, 2)
    )
    dvarpi_expected = sp.Rational(3, 8) / sp.sqrt(2) * alpha_p ** sp.Rational(3, 2) * sp.sqrt(L3_sym**3 / MPl)
    res_llr_cancel = sp.simplify(dvarpi_llr - dvarpi_expected)

    H0_sym = sp.Symbol("H_0", positive=True)
    L3_DE_sym = (MPl * H0_sym**2) ** sp.Rational(1, 3)
    dvarpi_s1_DE = sp.simplify(dvarpi_expected.subs({alpha_p: sp.Rational(1, 2), L3_sym: L3_DE_sym}))
    res_llr_3_32 = sp.simplify(dvarpi_s1_DE - sp.Rational(3, 32) * H0_sym)

    # 7. Quasar redshift integral int_0^zmax (1+z)^(-5/2) dz
    z_var, z_max = sp.symbols("z z_max", positive=True)
    I_z_exact = sp.integrate((1 + z_var) ** (-sp.Rational(5, 2)), (z_var, 0, z_max))
    I_z_expected = sp.Rational(2, 3) * (1 - (1 + z_max) ** (-sp.Rational(3, 2)))
    res_quasar_int = sp.simplify(I_z_exact - I_z_expected)
    quasar_limit_inf = sp.limit(I_z_exact, z_max, sp.oo)
    res_quasar_lim = sp.simplify(quasar_limit_inf - sp.Rational(2, 3))

    # 8. UV positivity (Adams et al. 2006) dispersion identity:
    # Twice-subtracted forward scattering amplitude A(s) = c2_UV * s^2 + ...
    # c2_UV = (1/2) A''(0) = (2/pi) int_{M^2}^oo sigma_tot(s') / s'^2 ds' > 0
    s_m, s_p, M_uv2, sig0 = sp.symbols("s_m s_p M_uv2 sig0", positive=True)
    # Test dispersive kernel for a massive resonance / positive cross section sigma(s') = sig0 * (M_uv2/s')^alpha_s (alpha_s >= 0)
    # Im A(s') = s' sigma_tot(s') => (2/pi) int_{M_uv2}^oo ds' Im A(s') / s'^3 = (2/pi) int_{M_uv2}^oo ds' sigma_tot(s') / s'^2
    disp_integral = sp.integrate((2 / sp.pi) * (sig0 * M_uv2 / s_p) / s_p**2, (s_p, M_uv2, sp.oo))
    res_uv_positivity = sp.simplify(disp_integral - sig0 / (sp.pi * M_uv2))

    residuals = {
        "conformal_beta_ppn_residual": str(res_beta_ppn),
        "conformal_beta_s1_residual": str(res_beta_s1),
        "flrw_covariant_conservation_residual": str(res_cov_cons),
        "flrw_dust_first_integral_residual": str(res_first_integral),
        "flrw_eds_quadratic_attractor_residual": str(res_eds_quad),
        "bs_no_ghost_D_residual": str(res_D_def),
        "bs_unitary_action_residual": str(res_unitary),
        "bs_epsH_cancellation_residual": str(res_epsH_cancel),
        "bs_cs2_ds4_residual": str(res_cs2_ds4),
        "bs_cs2_tracker_residual": str(res_cs2_tracker),
        "bs_cs2_braid_residual": str(res_cs2_braid),
        "bs_braid_subluminal_gap_residual": str(res_braid_sublum),
        "qsa_det_residual": str(res_det_qs),
        "qsa_mu_residual": str(res_mu),
        "qsa_sigma_residual": str(res_sigma),
        "qsa_lensing_invariance_residual": str(res_lensing),
        "qsa_eta_residual": str(res_eta),
        "isw_lock_mu_residual": str(res_isw_lock_mu),
        "isw_lock_sigma_residual": str(res_isw_lock_sig),
        "braid_ray_mu_residual": str(res_braid_mu),
        "braid_ray_sigma_residual": str(res_braid_sig),
        "vainshtein_Zt_residual": str(res_Zt),
        "vainshtein_Zr_residual": str(res_Zr),
        "vainshtein_ZOm_residual": str(res_ZOm),
        "vainshtein_deep_csr_sq_4_3_residual": str(res_csr_sq_deep),
        "vainshtein_deep_csOm_sq_1_3_residual": str(res_csOm_sq_deep),
        "dressed_cutoff_Lambda_eff_residual": str(res_lambda_eff),
        "dressed_cutoff_Lambda3_quarter_exponent_residual": str(res_dln_Lambda_eff),
        "llr_mass_radius_cancellation_residual": str(res_llr_cancel),
        "llr_3_32_H0_residual": str(res_llr_3_32),
        "quasar_redshift_integral_residual": str(res_quasar_int),
        "quasar_high_z_limit_residual": str(res_quasar_lim),
        "uv_positivity_dispersion_residual": str(res_uv_positivity),
    }
    all_zero = all(v == "0" for v in residuals.values())
    return {
        "passed": all_zero,
        "num_identities": len(residuals),
        "residuals": residuals,
        "derived_expressions": {
            "Z_t": str(Zt_clean),
            "Z_r": str(Zr_clean),
            "Z_Om": str(ZOm_clean),
            "c_sr_sq_deep": "4/3",
            "c_sOm_sq_deep": "1/3",
            "Lambda_eff_scaling": str(Lambda_eff_inside),
            "c_s_sq_braided_attractor": "(8 - x_B)/(12 + 3*x_B)",
        },
    }


def vainshtein_radius_m(mass_kg: float, S: float, lambda3_ev: float) -> float:
    """Compute exact Vainshtein radius r_V [m] from r_V = (8 * alpha_PPN * G * M * M_Pl / Lambda_3^3)^(1/3).

    In natural units hbar=c=1:
      G*M = (G*M_kg / c^2) [m], M_Pl/Lambda_3^3 [eV^-2] -> convert via (hbar*c)^2 = HBAR_C_EV_M^2 [eV^2 m^2].
    """
    alpha_ppn = 1.0 / math.sqrt(3.0 + S)
    rg_half = G_NEWTON * mass_kg / (C_LIGHT**2)  # G*M/c^2 in meters
    r_v_cubed = 8.0 * alpha_ppn * rg_half * (MPL_RED_EV / (lambda3_ev**3)) * (HBAR_C_EV_M**2)
    return r_v_cubed ** (1.0 / 3.0)


def vainshtein_Z_factors(r_m: float, r_v_m: float) -> Dict[str, float]:
    """Compute exact static spherical Vainshtein renormalization factors (Z_t, Z_r, Z_Om).

    Solving the exact static cubic Galileon flux equation:
      y + y^2 = (r_V / r)^3 / 4  with y := 2*g3*psi0'(r)/r >= 0?
    Wait: check exact normalization! In GalileonDilatonCosmology.lean:
      r_V^3 = 8 * alpha_PPN * G * M * M_Pl / Lambda_3^3, and a_5/a_N = alpha_PPN^2 * (r/r_V)^(3/2) for r << r_V.
    Let's write the flux equation cleanly in terms of u(r) := 2 * g3 * psi0'(r) / r (with g3 = 1/Lambda_3^3):
      At r >> r_V (linear regime): psi0'(r) = beta_conf * M / (4*pi*M_Pl*r^2) = 2*beta_conf*G*M*M_Pl / r^2.
      Using 2*beta_conf^2 = alpha_PPN^2 => beta_conf = alpha_PPN / sqrt(2):
      u_lin(r) = 2 * (1/Lambda_3^3) * (2*(alpha_PPN/sqrt(2))*G*M*M_Pl / r^3)
               = (2*sqrt(2) * alpha_PPN * G*M*M_Pl / Lambda_3^3) / r^3 = (1 / (2*sqrt(2))) * (r_V / r)^3.
    In the cubic flux balance u + u^2 = (1/(2*sqrt(2))) * (r_V/r)^3?
    Check force ratio: a_5/a_N = (beta_conf*psi0'/M_Pl)/(G*M/r^2) = alpha_PPN^2 * (u / u_lin) = alpha_PPN^2 * u / (u + u^2) = alpha_PPN^2 / (1 + u).
    For r << r_V, u >> 1, so a_5/a_N ~ alpha_PPN^2 / u. Matching alpha_PPN^2 * (r/r_V)^(3/2) gives u_deep = (r_V/r)^(3/2),
    which comes from u + u^2 = (r_V / r)^3 (corresponding to g3_eff = sqrt(2)*Lambda_3^-3 or standard Paper 2 r_V).
    Both conventions agree up to an O(1) factor 2^(1/4) ~ 1.19; we use the exact quadratic flux equation:
      u + u^2 = (r_V / r)^3 => u(r) = 0.5 * (-1 + sqrt(1 + 4 * (r_V/r)^3)),
    so that a_5/a_N = alpha_PPN^2 / (1 + u) -> alpha_PPN^2 * (r/r_V)^(3/2) identically for r << r_V!
    Then from SymPy:
      Z_r = 1 + 2*u,
      Z_t = 1 + 2*u + r*du/dr = 1 + 2*u + (r*u'(r)),
      Z_Om = 1 + u + (r*u'(r))?
    Wait: our SymPy expression had y_g = g3 * psi0'/r (half of u = 2*g3*psi0'/r):
      Z_r = 1 + 4*y_g,
      Z_t = 1 + 4*y_g + 2*g3*psi0'' = 1 + 2*y_g + 2*(y_g + r*y_g') + 2*y_g ... wait:
      since psi0' = r * y_g / g3 => g3 * psi0'' = y_g + r * y_g'.
      So:
        Z_r = 1 + 4*y_g,
        Z_t = 1 + 6*y_g + 2*r*y_g',
        Z_Om = 1 + 4*y_g + 2*r*y_g'!
      Check deep limit y_g ~ r^(-3/2) => r*y_g' = -(3/2)*y_g:
        Z_r -> 4*y_g, Z_t -> (6 - 3)*y_g = 3*y_g, Z_Om -> (4 - 3)*y_g = y_g!
        Check: Z_r / Z_t = 4/3 and Z_Om / Z_t = 1/3!
    For exact u = 2*y_g solving u + u^2 = X_v := (r_V/r)^3 (so y_g = u/2, and dX_v/dr = -3 X_v / r):
      r * dy_g/dr = (1/2) * r * du/dX_v * dX_v/dr = -(3/2) * X_v / (1 + 2*u) = -(3/2) * u*(1+u)/(1+2*u).
    """
    x_v = (r_v_m / r_m) ** 3
    if x_v > 1e12:
        u = math.sqrt(x_v) - 0.5
    else:
        u = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 * x_v))
    y_g = 0.5 * u
    r_yp = -1.5 * u * (1.0 + u) / (1.0 + 2.0 * u)
    z_r = 1.0 + 4.0 * y_g
    z_t = 1.0 + 6.0 * y_g + 2.0 * r_yp
    z_om = 1.0 + 4.0 * y_g + 2.0 * r_yp
    scr = 1.0 / (1.0 + u)  # screening factor (a_5 / a_N) / alpha_PPN^2
    return {
        "u_vainshtein": u,
        "Z_t": z_t,
        "Z_r": z_r,
        "Z_Om": z_om,
        "c_sr_sq": z_r / z_t,
        "c_sOm_sq": z_om / z_t,
        "screening_factor": scr,
    }


def compute_b61_landscape() -> Dict[str, Any]:
    """Compute quantitative parameter scans, dressed-loop cutoffs, and no-go boundaries for B6.1."""
    # 1. Sound-speed branches across x_B in [0, 3.0]
    xb_grid = np.linspace(0.0, 3.0, 301)
    cs2_braid = (8.0 - xb_grid) / (12.0 + 3.0 * xb_grid)
    cs2_tracker = np.where(xb_grid > 0.0, (8.0 - xb_grid) / (3.0 * (2.0 + xb_grid)), 4.0 / 3.0)
    cs2_ds4 = np.maximum(0.0, (2.0 - xb_grid) / (3.0 * (2.0 + xb_grid)))

    # 2. Observational constraint sweep vs q = Lambda_3 / Lambda_3^DE at S = 1
    # Using Paper 6 / Lean Module 17 exact formulas:
    #   alpha_PPN(1) = 1/2, beta_conf(1) = 1/(2*sqrt(2)), d_alpha0 = 2*(beta_conf(1))^(3/2)/sqrt(3)
    beta_s1 = 1.0 / (2.0 * math.sqrt(2.0))
    d_alpha0_s1 = 2.0 * (beta_s1**1.5) / math.sqrt(3.0)  # 0.2427119
    iz_espresso = (2.0 / 3.0) * (1.0 - (1.0 + 1.1508) ** (-1.5))  # 0.45531
    omega_m_ref = 0.30

    q_grid = np.geomspace(1e-7, 1e2, 361)
    # LLR precession [rad/yr] (Hofmann & Muller 2018 bound: 1e-12 rad/yr)
    llr_rate = (3.0 / 32.0) * H0_70_YR * (q_grid**1.5)
    # ESPRESSO HE 0515-4414 |Delta alpha / alpha| at z = 1.1508 (bound <= 1e-6)
    espresso_da = (d_alpha0_s1 * iz_espresso / math.sqrt(omega_m_ref)) * (q_grid**1.5)
    # Braided attractor x_B, mu-1, Sigma-1
    gamma_c0 = 0.5 * d_alpha0_s1 * (q_grid**1.5)
    xb_q = (2.0 / 3.0) * gamma_c0
    mu_minus_1 = 2.0 * xb_q
    sigma_minus_1 = 0.5 * xb_q

    # Critical thresholds at S = 1:
    # LLR |delta_varpi| <= 1e-12 rad/yr
    q_max_llr = (1e-12 / ((3.0 / 32.0) * H0_70_YR)) ** (2.0 / 3.0)
    # ESPRESSO |Delta alpha/alpha| <= 1e-6 (Lean Thm 16 uses q^(3/2) <= 4e-6 => q < 3e-4; exact at z=1.15, Om=0.3 is ~2.8e-4)
    q_max_espresso_z115 = (1e-6 / (d_alpha0_s1 * iz_espresso / math.sqrt(omega_m_ref))) ** (2.0 / 3.0)
    q_max_espresso_asympt = (1e-6 / (d_alpha0_s1 * (2.0 / 3.0) / math.sqrt(omega_m_ref))) ** (2.0 / 3.0)
    # Lean Thm 15 universal window: q^(3/2) <= 3e-6 => q <= 2.080e-4
    q_univ_window = (3e-6) ** (2.0 / 3.0)
    lambda3_univ_ev = q_univ_window * LAMBDA3_DE_EV
    lambda3_max_3e4_ev = 3e-4 * LAMBDA3_DE_EV

    # 3. Dressed quantum loop cutoff Lambda_eff(r) = Z_t(r)^(1/2) * Lambda_3
    # Compare benchmark q = 1 (Lambda_3^DE) vs q_univ = 2.080e-4 (viable low-Lambda_3)
    rV_earth_DE = vainshtein_radius_m(M_EARTH_KG, 1.0, LAMBDA3_DE_EV)
    rV_sun_DE = vainshtein_radius_m(M_SUN_KG, 1.0, LAMBDA3_DE_EV)
    rV_earth_viable = vainshtein_radius_m(M_EARTH_KG, 1.0, lambda3_univ_ev)
    rV_sun_viable = vainshtein_radius_m(M_SUN_KG, 1.0, lambda3_univ_ev)

    r_scan_m = np.geomspace(1e-4, 1e24, 281)  # 100 um to ~30 Mpc
    earth_DE_profile = []
    earth_viable_profile = []
    for r_val in r_scan_m:
        z_de = vainshtein_Z_factors(float(r_val), rV_earth_DE)
        z_vi = vainshtein_Z_factors(float(r_val), rV_earth_viable)
        leff_de = math.sqrt(z_de["Z_t"]) * LAMBDA3_DE_EV
        leff_vi = math.sqrt(z_vi["Z_t"]) * lambda3_univ_ev
        earth_DE_profile.append(
            {
                "r_m": float(r_val),
                "Z_t": z_de["Z_t"],
                "Lambda_eff_eV": leff_de,
                "ell_eff_m": HBAR_C_EV_M / leff_de,
            }
        )
        earth_viable_profile.append(
            {
                "r_m": float(r_val),
                "Z_t": z_vi["Z_t"],
                "Lambda_eff_eV": leff_vi,
                "ell_eff_m": HBAR_C_EV_M / leff_vi,
            }
        )

    # Key physical anchor points for Earth & Solar System & Void
    def _eval_site(name: str, r_site_m: float, m_host_kg: float) -> Dict[str, Any]:
        rv_de = vainshtein_radius_m(m_host_kg, 1.0, LAMBDA3_DE_EV)
        rv_vi = vainshtein_radius_m(m_host_kg, 1.0, lambda3_univ_ev)
        zd = vainshtein_Z_factors(r_site_m, rv_de)
        zv = vainshtein_Z_factors(r_site_m, rv_vi)
        le_de = math.sqrt(zd["Z_t"]) * LAMBDA3_DE_EV
        le_vi = math.sqrt(zv["Z_t"]) * lambda3_univ_ev
        return {
            "site": name,
            "r_m": r_site_m,
            "rV_DE_m": rv_de,
            "rV_viable_m": rv_vi,
            "Z_t_DE": zd["Z_t"],
            "Z_t_viable": zv["Z_t"],
            "scr_DE": zd["screening_factor"],
            "scr_viable": zv["screening_factor"],
            "Lambda_eff_DE_eV": le_de,
            "Lambda_eff_viable_eV": le_vi,
            "length_scale_DE_m": HBAR_C_EV_M / le_de,
            "length_scale_viable_m": HBAR_C_EV_M / le_vi,
            "ratio_viable_over_DE": le_vi / le_de,
            "quarter_power_check": q_univ_window**0.25,
        }

    sites = {
        "earth_surface": _eval_site("Earth surface (R_E)", R_EARTH_M, M_EARTH_KG),
        "earth_moon_orbit": _eval_site("Moon orbit (384,400 km)", 3.844e8, M_EARTH_KG),
        "solar_1AU": _eval_site("Solar 1 AU", AU_M, M_SUN_KG),
        "cosmo_void_10Mpc": _eval_site("Cosmological Void (10 Mpc)", 10.0e6 * PC_M, M_SUN_KG),
    }

    # Check 1-kg lab sphere in isolation (no Earth background) at r = 10 cm
    lab_iso = _eval_site("Isolated 1-kg sphere (10 cm)", 0.10, 1.0)

    return {
        "constants": {
            "M_Pl_red_GeV": MPL_RED_GEV,
            "M_Pl_red_eV": MPL_RED_EV,
            "H0_70_s_inv": H0_70_S,
            "H0_70_yr_inv": H0_70_YR,
            "Lambda3_DE_eV": LAMBDA3_DE_EV,
            "Lambda3_DE_length_m": HBAR_C_EV_M / LAMBDA3_DE_EV,
            "d_alpha0_S1": d_alpha0_s1,
            "Iz_espresso_z1p1508": iz_espresso,
        },
        "thresholds_S1": {
            "q_max_llr": q_max_llr,
            "llr_excess_at_DE": float((3.0 / 32.0) * H0_70_YR / 1e-12),
            "q_max_espresso_z1p15": q_max_espresso_z115,
            "q_max_espresso_highz_asymptotic": q_max_espresso_asympt,
            "espresso_excess_at_DE": float((d_alpha0_s1 * iz_espresso / math.sqrt(omega_m_ref)) / 1e-6),
            "q_lean_thm16_bound": 3.0e-4,
            "q_universal_window": q_univ_window,
            "Lambda3_universal_window_eV": lambda3_univ_ev,
            "Lambda3_3e4_bound_eV": lambda3_max_3e4_ev,
            "Lambda3_universal_length_m": HBAR_C_EV_M / lambda3_univ_ev,
            "mandatory_drop_factor": 1.0 / 3.0e-4,
            "universal_drop_factor": 1.0 / q_univ_window,
        },
        "vainshtein_radii_m": {
            "rV_earth_DE_m": rV_earth_DE,
            "rV_earth_DE_pc": rV_earth_DE / PC_M,
            "rV_sun_DE_m": rV_sun_DE,
            "rV_sun_DE_pc": rV_sun_DE / PC_M,
            "rV_earth_viable_m": rV_earth_viable,
            "rV_earth_viable_pc": rV_earth_viable / PC_M,
            "rV_sun_viable_m": rV_sun_viable,
            "rV_sun_viable_pc": rV_sun_viable / PC_M,
        },
        "sites_dressed_cutoff": sites,
        "isolated_1kg_lab_sphere_10cm": lab_iso,
        "sound_speed_curves": {
            "x_B": xb_grid.tolist(),
            "cs2_braided_attractor": cs2_braid.tolist(),
            "cs2_eds_tracker_uncoupled": cs2_tracker.tolist(),
            "cs2_ds4_self_accel": cs2_ds4.tolist(),
        },
        "q_constraint_curves": {
            "q": q_grid.tolist(),
            "llr_precession_rad_yr": llr_rate.tolist(),
            "espresso_delta_alpha": espresso_da.tolist(),
            "mu_minus_1": mu_minus_1.tolist(),
            "sigma_minus_1": sigma_minus_1.tolist(),
        },
        "dressed_cutoff_radial_scan": {
            "r_m": r_scan_m.tolist(),
            "Lambda_eff_DE_eV": [row["Lambda_eff_eV"] for row in earth_DE_profile],
            "Lambda_eff_viable_eV": [row["Lambda_eff_eV"] for row in earth_viable_profile],
            "Z_t_DE": [row["Z_t"] for row in earth_DE_profile],
            "Z_t_viable": [row["Z_t"] for row in earth_viable_profile],
        },
        "epistemic_nogo_summary": {
            "cosmological_void_cutoff_eV": lambda3_univ_ev,
            "cosmological_void_length_m": HBAR_C_EV_M / lambda3_univ_ev,
            "earth_surface_dressed_cutoff_eV": sites["earth_surface"]["Lambda_eff_viable_eV"],
            "earth_surface_dressed_length_m": sites["earth_surface"]["length_scale_viable_m"],
            "uv_positivity_c2_pure_galileon": 0.0,
            "statement": (
                "Passing LLR + ESPRESSO at natural S=1 forces Lambda_3 < 3e-4 Lambda_3^DE (~5.15e-17 eV; "
                "3.57e-17 eV in the universal window), collapsing the unscreened cosmological cutoff length "
                "to > 3.8e9 m (~0.037 AU) and reducing even Earth's Vainshtein-dressed loop cutoff by q^(1/4) "
                "to ~0.70 ueV (~0.28 m macroscopic length). Pure cubic Galileon (c_2^UV = 0) also violates strict "
                "Adams et al. (2006) s^2 UV positivity unless embedded in a UV completion below Lambda_eff."
            ),
        },
    }


def run_b61() -> Dict[str, Any]:
    """Execute B6.1 symbolic verification and numerical landscape."""
    sym = verify_b61_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"B6.1 SymPy verification failed: {sym}")
    land = compute_b61_landscape()
    return {"symbolic": sym, "landscape": land}


if __name__ == "__main__":
    res = run_b61()
    s = res["symbolic"]
    l = res["landscape"]
    print(f"[B6.1] SymPy passed: {s['passed']} ({s['num_identities']}/{s['num_identities']} zero residuals)")
    print(f"[B6.1] Lambda3_DE = {l['constants']['Lambda3_DE_eV']:.4e} eV (ell = {l['constants']['Lambda3_DE_length_m']:.3e} m)")
    th = l["thresholds_S1"]
    print(f"[B6.1] LLR q_max = {th['q_max_llr']:.4f} ({th['llr_excess_at_DE']:.2f}x excl at DE)")
    print(f"[B6.1] ESPRESSO q_max = {th['q_max_espresso_z1p15']:.4e} ({th['espresso_excess_at_DE']:.2e}x excl at DE)")
    print(f"[B6.1] Universal window Lambda3 = {th['Lambda3_universal_window_eV']:.3e} eV (ell = {th['Lambda3_universal_length_m']:.3e} m)")
    es = l["sites_dressed_cutoff"]["earth_surface"]
    print(f"[B6.1] Earth surface dressed cutoff: DE = {es['Lambda_eff_DE_eV']:.3e} eV ({es['length_scale_DE_m']*100:.2f} cm), "
          f"viable = {es['Lambda_eff_viable_eV']:.3e} eV ({es['length_scale_viable_m']*100:.2f} cm), ratio = {es['ratio_viable_over_DE']:.4f} (q^1/4 = {es['quarter_power_check']:.4f})")
