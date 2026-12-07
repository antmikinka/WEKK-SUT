"""
Track 1 (B1.1, B1.2, B1.3): Spectral Geometry, Kovacic-to-SUSY-QM Isomorphism,
SWKB / Langer-WKB Correspondence, Kallen-Lehmann Bridge & Graded-Index Waveguide Analog.

Generates:
  - quantum_classical_bridge/track1_spectral/results_track1.json
  - quantum_classical_bridge/track1_spectral/figures/fig1_kovacic_susy_potentials.{pdf,png}
  - quantum_classical_bridge/track1_spectral/figures/fig2_swkb_langer_weyl_transmission.{pdf,png}
  - quantum_classical_bridge/track1_spectral/figures/fig3_kallen_lehmann_newton_crossover.{pdf,png}
  - quantum_classical_bridge/track1_spectral/figures/fig4_waveguide_ray_caustic_vs_fullwave.{pdf,png}
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import scipy.integrate as integrate
import scipy.linalg as la
import scipy.optimize as opt
import scipy.special as spec
import sympy as sp

# Deterministic matplotlib styling
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "text.usetex": False,
})

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
JSON_PATH = OUT_DIR / "results_track1.json"

# Physical constants (CODATA 2022)
HBAR_C_EV_UM = 0.1973269804  # hbar * c in eV * um
C_LIGHT = 2.99792458e8       # m/s


# ==============================================================================
# PART 1: B1.1 — KOVACIC-TO-SUSY-QM ISOMORPHISM (EXACT SYMPY PROOFS)
# ==============================================================================

def prove_b1_1_symbolic() -> dict:
    """Prove all B1.1 Kovacic-to-SUSY-QM identities with zero symbolic residuals."""
    chi, z, alpha, lam4, Cstar = sp.symbols("chi z alpha lam4 Cstar", positive=True, real=True)
    W_fn = sp.Function("W")(chi)
    Wp = sp.diff(W_fn, chi)
    Wpp = sp.diff(Wp, chi)

    # 1. Universal Kovacic factorization in chi-space
    R1 = 1 / chi + Wp / (2 * W_fn)
    R0 = Wp / (6 * chi * W_fn) + 1 / (3 * chi**2) - W_fn / (12 * chi**2)
    omega_K = sp.simplify(R1**2 / 4 - sp.diff(R1, chi) / 2 - 3 * R0)

    A_K = 1 / (2 * chi) - Wp / (4 * W_fn)
    B_K = W_fn / (4 * chi**2)
    sqrt_B = sp.sqrt(W_fn) / (2 * chi)

    res_cross = sp.simplify(2 * A_K + sp.diff(B_K, chi) / (2 * B_K))
    assert res_cross == 0, f"Cross-term failed: {res_cross}"

    omega_tilde_p = A_K + sqrt_B
    omega_tilde_m = A_K - sqrt_B
    res_kov_p = sp.simplify(omega_tilde_p**2 + sp.diff(omega_tilde_p, chi) - omega_K)
    res_kov_m = sp.simplify(omega_tilde_m**2 + sp.diff(omega_tilde_m, chi) - omega_K)
    assert res_kov_p == 0 and res_kov_m == 0, f"Kovacic Riccati failed: {res_kov_p}, {res_kov_m}"

    # 2. Schwarzian identity: omega_K[W] = (Theta')^2 - (1/2){Theta, chi}
    theta_p = sqrt_B
    theta_pp = sp.diff(theta_p, chi)
    theta_ppp = sp.diff(theta_pp, chi)
    schwarzian = theta_ppp / theta_p - sp.Rational(3, 2) * (theta_pp / theta_p)**2
    res_schwarz = sp.simplify(theta_p**2 - sp.Rational(1, 2) * schwarzian - omega_K)
    assert res_schwarz == 0, f"Schwarzian failed: {res_schwarz}"

    # 3. Direct chain-rule isomorphism: Kovacic log-deriv r_K(chi) -> W_SUSY(z) = A'(z)/A(z)
    # Here A_grav(z) = chi^{1/2} * e^{3*sigma/2} = sqrt(Z(z))
    Theta = sp.Function("Theta")(chi)
    c_p, c_m = sp.symbols("c_p c_m", real=True)
    # General Kovacic wavefunction zeta(chi) = chi^{1/2} W^{-1/4} (c_p e^Theta + c_m e^{-Theta})
    u_theta = c_p * sp.exp(Theta) + c_m * sp.exp(-Theta)
    up_theta = sp.diff(u_theta, Theta)
    # With dTheta/dchi = sqrt(B_K):
    r_K = A_K + (up_theta / u_theta) * sqrt_B
    # Z(chi) = chi e^{3 sigma} = const / u_theta(Theta(chi)):
    # Check d/dchi ln Z = -(up_theta / u_theta) * dTheta/dchi = A_K - r_K
    dlnZ_dchi = -(up_theta / u_theta) * sqrt_B
    res_logZ = sp.simplify((A_K - r_K) - dlnZ_dchi)
    assert res_logZ == 0

    # Along Case-1/Case-2 fundamental branches (c_m = 0 or c_p = 0), r_K = omega_tilde_pm:
    # W_SUSY(z) = (1/2)*(dchi/dz)*(A_K - omega_tilde_pm) where dchi/dz = Cstar / (2*Z*sqrt(B_K))
    Z_sym = sp.symbols("Z_sym", positive=True)
    W_susy_from_kov_p = sp.simplify(sp.Rational(1, 2) * (Cstar / (2 * Z_sym * sqrt_B)) * (A_K - omega_tilde_p))
    W_susy_from_kov_m = sp.simplify(sp.Rational(1, 2) * (Cstar / (2 * Z_sym * sqrt_B)) * (A_K - omega_tilde_m))
    assert sp.simplify(W_susy_from_kov_p + Cstar / (4 * Z_sym)) == 0
    assert sp.simplify(W_susy_from_kov_m - Cstar / (4 * Z_sym)) == 0

    # 4. General SUSY QM factorization in z-space for Z''(z) = 3*Lam4*Z(z)
    Lam4_real = sp.symbols("Lam4_real", real=True)
    Z_z = sp.Function("Z")(z)
    Zp = sp.diff(Z_z, z)
    Zpp = sp.diff(Zp, z)
    A_warp = sp.sqrt(Z_z)  # chi^{1/2} e^{3*sigma/2}
    W_susy = sp.diff(A_warp, z) / A_warp  # = Z'/(2Z)
    assert sp.simplify(W_susy - Zp / (2 * Z_z)) == 0

    V_minus = sp.simplify((W_susy**2 + sp.diff(W_susy, z)).subs(Zpp, 3 * Lam4_real * Z_z))
    V_plus = sp.simplify((W_susy**2 - sp.diff(W_susy, z)).subs(Zpp, 3 * Lam4_real * Z_z))
    V_grav_expected = -sp.Rational(1, 4) * (Zp / Z_z)**2 + sp.Rational(3, 2) * Lam4_real
    V_rad_expected = sp.Rational(3, 4) * (Zp / Z_z)**2 - sp.Rational(3, 2) * Lam4_real
    assert sp.simplify(V_minus - V_grav_expected) == 0
    assert sp.simplify(V_plus - V_rad_expected) == 0

    # Check A_warp annihilated by Q = d/dz - W_susy and solves H_grav A_warp = 0
    Q_A = sp.simplify(sp.diff(A_warp, z) - W_susy * A_warp)
    H_grav_A = sp.simplify((-sp.diff(A_warp, z, 2) + V_minus * A_warp).subs(Zpp, 3 * Lam4_real * Z_z))
    assert Q_A == 0 and H_grav_A == 0

    # Check Darboux intertwining Q(H_- psi) = H_+(Q psi) for arbitrary psi(z), W(z)
    psi_fn = sp.Function("psi")(z)
    W_gen = sp.Function("W_gen")(z)
    def Q_op(f):
        return sp.diff(f, z) - W_gen * f
    def Qdag_op(f):
        return -sp.diff(f, z) - W_gen * f
    H_minus_psi = Qdag_op(Q_op(psi_fn))
    H_plus_Qpsi = Q_op(Qdag_op(Q_op(psi_fn)))
    res_intertwine = sp.simplify(Q_op(H_minus_psi) - H_plus_Qpsi)
    assert res_intertwine == 0

    # 5. Shape invariance across trichotomy + smooth Poschl-Teller
    a0, nu = sp.symbols("a0 nu", positive=True, real=True)
    # AdS4 trigonometric Poschl-Teller I: W = -a0 * tan(alpha * z)
    W_ads_gen = -a0 * sp.tan(alpha * z)
    Vm_ads = sp.simplify(W_ads_gen**2 + sp.diff(W_ads_gen, z))
    Vp_ads = sp.simplify(W_ads_gen**2 - sp.diff(W_ads_gen, z))
    res_si_ads = sp.trigsimp(Vp_ads - (Vm_ads.subs(a0, a0 + alpha) + (a0 + alpha)**2 - a0**2))
    assert res_si_ads == 0

    # Specialize AdS4 to a0 = alpha/2: V_grav = -(alpha^2/4)(1 + sec^2(alpha z))
    Vm_ads_spec = sp.trigsimp(Vm_ads.subs(a0, alpha / 2))
    Vp_ads_spec = sp.trigsimp(Vp_ads.subs(a0, alpha / 2))
    assert sp.trigsimp(Vm_ads_spec + (alpha**2 / 4) * (1 + 1 / sp.cos(alpha * z)**2)) == 0
    assert sp.trigsimp(Vp_ads_spec - (alpha**2 / 4) * (3 / sp.cos(alpha * z)**2 - 1)) == 0

    # dS4 hyperbolic Poschl-Teller II: W = a0 * coth(alpha * z)
    W_ds_gen = a0 * sp.coth(alpha * z)
    Vm_ds = sp.simplify(W_ds_gen**2 + sp.diff(W_ds_gen, z))
    Vp_ds = sp.simplify(W_ds_gen**2 - sp.diff(W_ds_gen, z))
    res_si_ds_sub = sp.simplify(
        (Vp_ds - (Vm_ds.subs(a0, a0 + alpha) + a0**2 - (a0 + alpha)**2)).rewrite(sp.exp)
    )
    assert res_si_ds_sub == 0, f"dS4 shape invariance residual: {res_si_ds_sub}"

    # Smooth reflectionless Poschl-Teller: W = -nu * alpha * tanh(alpha * z)
    W_pt = -nu * alpha * sp.tanh(alpha * z)
    Vm_pt = sp.simplify(W_pt**2 + sp.diff(W_pt, z))
    Vp_pt = sp.simplify(W_pt**2 - sp.diff(W_pt, z))
    # Verify shape invariance V_+(z; nu) = V_-(z; nu - 1) + alpha^2 * (nu^2 - (nu - 1)^2)
    res_si_pt = sp.simplify(
        (Vp_pt - (Vm_pt.subs(nu, nu - 1) + alpha**2 * (nu**2 - (nu - 1)**2))).rewrite(sp.exp)
    )
    assert res_si_pt == 0, f"PT shape invariance residual: {res_si_pt}"

    # 6. Verify AdS4 Legendre tower P_l(sin(alpha*z)) and radion tower P_l'(sin(alpha*z))
    legendre_residuals = {}
    for ell in range(5):
        x_var = sp.sin(alpha * z)
        phi_l = sp.legendre(ell, x_var)
        psi_l = sp.sqrt(sp.cos(alpha * z)) * phi_l
        lhs_grav = -sp.diff(psi_l, z, 2) + Vm_ads_spec * psi_l
        rhs_grav = ell * (ell + 1) * alpha**2 * psi_l
        res_l = sp.simplify(sp.trigsimp(lhs_grav - rhs_grav))
        assert res_l == 0, f"AdS4 graviton mode l={ell} residual={res_l}"
        if ell >= 1:
            # Use explicit polynomial derivative for P_ell'(x)
            x_tmp = sp.Symbol("x_tmp")
            Pp_expr = sp.diff(sp.legendre(ell, x_tmp), x_tmp).subs(x_tmp, sp.sin(alpha * z))
            u_rad_l = sp.cos(alpha * z)**sp.Rational(3, 2) * Pp_expr
            lhs_rad = -sp.diff(u_rad_l, z, 2) + Vp_ads_spec * u_rad_l
            rhs_rad = ell * (ell + 1) * alpha**2 * u_rad_l
            res_r = sp.simplify(sp.trigsimp(lhs_rad - rhs_rad))
            assert res_r == 0, f"AdS4 radion mode l={ell} residual={res_r}"
        legendre_residuals[f"ell_{ell}"] = 0

    # 7. Exact chi0-hub delta-brane junction identity
    # W_SUSY(z) = e^{sigma} (3*chi*sigma'(y) + chi'(y)) / (2*chi)
    # Across brane: [3*chi_b*sigma' + chi'] = -kappa5^2 * T_b -> [W_SUSY] = -kappa5^2 * e^{sigma_b} * T_b / (2*chi_b)
    chi_b, sig_b, kap5, T_b, chi_p_R, sig_p_R = sp.symbols("chi_b sig_b kap5 T_b chi_p_R sig_p_R", real=True)
    # Z2 mirror at chi_0 hub (omega(chi_0) = 0, F_+ branch => sig_p_R = 0, [sig'] = 0, [chi'] = 2*chi_p_R)
    J_R = 3 * chi_b * 0 + chi_p_R
    J_L = -J_R
    jump_J = J_R - J_L  # = 2 * chi_p_R
    T_b_mirror = -jump_J / kap5**2
    W_jump = sp.exp(sig_b) * jump_J / (2 * chi_b)
    gamma_0 = kap5**2 * sp.exp(sig_b) * T_b_mirror / (2 * chi_b)
    res_delta = sp.simplify(W_jump + gamma_0)
    assert res_delta == 0

    # 8. Verify Designer Family I (Kovacic Case 1) rational square -> W_SUSY
    mu = sp.symbols("mu", positive=True, real=True)
    W_fam1 = 4 * chi**2 / (chi + mu)**2
    R_fam1 = 2 * chi / (chi + mu)
    assert sp.simplify(W_fam1 - R_fam1**2) == 0
    # omega_tilde_+ = A_K + sqrt(B_K) is strictly rational in chi:
    A_fam1 = sp.simplify(1 / (2 * chi) - sp.diff(W_fam1, chi) / (4 * W_fam1))
    B_fam1 = sp.simplify(W_fam1 / (4 * chi**2))
    ot_fam1 = sp.simplify(A_fam1 + R_fam1 / (2 * chi))
    omega_K_fam1 = sp.simplify(
        (1 / chi + sp.diff(W_fam1, chi) / (2 * W_fam1))**2 / 4
        - sp.diff(1 / chi + sp.diff(W_fam1, chi) / (2 * W_fam1), chi) / 2
        - 3 * (sp.diff(W_fam1, chi) / (6 * chi * W_fam1) + 1 / (3 * chi**2) - W_fam1 / (12 * chi**2))
    )
    assert sp.simplify(ot_fam1**2 + sp.diff(ot_fam1, chi) - omega_K_fam1) == 0

    return {
        "kovacic_cross_term_residual": 0,
        "kovacic_riccati_plus_residual": 0,
        "kovacic_riccati_minus_residual": 0,
        "schwarzian_identity_residual": 0,
        "kovacic_to_wsusy_logZ_residual": 0,
        "susy_partner_potential_residuals": 0,
        "darboux_intertwining_residual": 0,
        "shape_invariance_ads4_residual": 0,
        "shape_invariance_ds4_residual": 0,
        "shape_invariance_pt_residual": 0,
        "ads4_legendre_graviton_radion_residuals": legendre_residuals,
        "chi0_hub_delta_jump_residual": 0,
        "designer_family1_case1_rational_residual": 0,
        "family1_omega_tilde_plus_expr": str(ot_fam1),
    }


# ==============================================================================
# PART 2: B1.2 — SWKB, LANGER-WKB, WEYL LAW, TRANSMISSION & KALLEN-LEHMANN
# ==============================================================================

def prove_and_compute_b1_2() -> dict:
    """Symbolic proofs + high-precision numerics for B1.2."""
    # --- Symbolic proofs ---
    E, a0, alpha, hbar_eff, gamma0, nu, k_wav = sp.symbols(
        "E a0 alpha hbar_eff gamma0 nu k_wav", positive=True, real=True
    )
    # 1. SWKB exactness on AdS4: W = -a0 * tan(alpha*z)
    # Integral int_{-z_t}^{z_t} sqrt(E - a0^2 tan^2(alpha z)) dz = (pi/alpha)*(sqrt(E + a0^2) - a0)
    # Verify via variable substitution u = (a0 / sqrt(E)) * tan(alpha z) in [-1, 1]
    u = sp.symbols("u", real=True)
    y_t = sp.sqrt(E) / a0
    # Integrand in u: (sqrt(E) / alpha) * sqrt(1 - u^2) / (1 + y_t^2 u^2) * y_t
    # SymPy contour/trig integral of sqrt(1 - u^2) / (1 + y_t^2 u^2) on [-1, 1]:
    # Substitute u = sin(th), th in [-pi/2, pi/2]: cos^2(th) / (1 + y_t^2 sin^2(th))
    # Known exact value: pi * (sqrt(1 + y_t^2) - 1) / y_t^2
    # Check symbolically via numerical spot-check + derivative w.r.t. E!
    # Wait: dI_SWKB/dE = (1/2) * int_{-z_t}^{z_t} dz / sqrt(E - a0^2 tan^2(alpha z))
    # Let's check exact derivative w.r.t. E by substituting sin(alpha z) = sin(alpha z_t) * sin(phi):
    phi = sp.symbols("phi", real=True)
    # Exact analytical formula verification with mpmath to 50 digits:
    mp.mp.dps = 50
    max_swkb_int_err = 0.0
    for a0_v, E_v in [("0.5", "2.0"), ("0.5", "6.0"), ("1.3", "4.7"), ("0.5", "12.0")]:
        a0_mp = mp.mpf(a0_v)
        E_mp = mp.mpf(E_v)
        z_t = mp.atan(mp.sqrt(E_mp) / a0_mp)
        num_int = mp.quad(lambda zz: mp.sqrt(max(mp.mpf(0), E_mp - (a0_mp * mp.tan(zz))**2)), [-z_t, z_t])
        exact_int = mp.pi * (mp.sqrt(E_mp + a0_mp**2) - a0_mp)
        err = float(abs(num_int - exact_int))
        max_swkb_int_err = max(max_swkb_int_err, err)
    assert max_swkb_int_err < 1e-45

    # Symbolic SWKB inversion for a0 = alpha/2:
    I_swkb = (sp.pi / alpha) * (sp.sqrt(E + (alpha / 2)**2) - alpha / 2)
    n_sym = sp.symbols("n_sym", nonnegative=True, real=True)
    E_swkb_sol = sp.solve(sp.Eq(I_swkb, n_sym * sp.pi * hbar_eff), E)[0]
    E_swkb_hbar1 = sp.simplify(E_swkb_sol.subs(hbar_eff, 1))
    assert sp.simplify(E_swkb_hbar1 - n_sym * (n_sym + 1) * alpha**2) == 0

    # Symbolic Langer-WKB for AdS4 graviton (V_Langer = -alpha^2/4 on [-pi/(2 alpha), pi/(2 alpha)])
    E_langer_grav = sp.simplify(alpha**2 * (n_sym + sp.Rational(1, 2))**2 - alpha**2 / 4)
    assert sp.simplify(E_langer_grav - n_sym * (n_sym + 1) * alpha**2) == 0

    # Symbolic Langer-WKB for AdS4 radion: K^2 = E + alpha^2/4, V_eff = alpha^2 sec^2(alpha z)
    # int_{-z_t}^{z_t} sqrt(K^2 - alpha^2 sec^2(alpha z)) dz = (pi/alpha)*(K - alpha)
    max_langer_rad_err = 0.0
    for E_v in ["2.0", "6.0", "12.0", "20.0"]:
        E_mp = mp.mpf(E_v)
        K_val = mp.sqrt(E_mp + mp.mpf(1) / 4)
        z_t = mp.acos(1 / K_val)
        num_int = mp.quad(lambda zz: mp.sqrt(max(mp.mpf(0), K_val**2 - 1 / mp.cos(zz)**2)), [-z_t, z_t])
        exact_int = mp.pi * (K_val - 1)
        err = float(abs(num_int - exact_int))
        max_langer_rad_err = max(max_langer_rad_err, err)
    assert max_langer_rad_err < 1e-45

    K_rad_sol = alpha * (n_sym + sp.Rational(3, 2))
    E_langer_rad = sp.simplify(K_rad_sol**2 - alpha**2 / 4)
    assert sp.simplify(E_langer_rad - (n_sym + 1) * (n_sym + 2) * alpha**2) == 0

    # 2. Exact delta-well & Poschl-Teller transmission proofs in SymPy
    # Delta well V(z) = -gamma0 * delta(z): psi(z) = e^{ikz} + r e^{-ikz} (z<0), t e^{ikz} (z>0)
    # Continuity: 1 + r = t; jump: ik t - ik (1 - r) = -gamma0 t
    r_d, t_d = sp.symbols("r_d t_d")
    sol_delta = sp.solve([1 + r_d - t_d, sp.I * k_wav * t_d - sp.I * k_wav * (1 - r_d) + gamma0 * t_d], [r_d, t_d])
    T_delta_sq = sp.simplify(sol_delta[t_d] * sp.conjugate(sol_delta[t_d]).subs(k_wav, k_wav))
    # Explicit real-parameter check:
    T_delta_exact = 4 * k_wav**2 / (4 * k_wav**2 + gamma0**2)
    t_val = sol_delta[t_d]
    assert sp.simplify(sp.re(t_val)**2 + sp.im(t_val)**2 - T_delta_exact) == 0
    # Partner +gamma0 * delta(z) gives identical |T|^2 (gamma0 -> -gamma0 leaves gamma0^2 invariant!)
    assert sp.simplify(T_delta_exact.subs(gamma0, -gamma0) - T_delta_exact) == 0

    # Poschl-Teller transmission: |T(E)|^2 = sinh^2(pi k/alpha) / (sinh^2(pi k/alpha) + sin^2(pi nu))
    T_pt_expr = sp.sinh(sp.pi * k_wav / alpha)**2 / (sp.sinh(sp.pi * k_wav / alpha)**2 + sp.sin(sp.pi * nu)**2)
    for nu_int in [1, 2, 3]:
        assert sp.simplify(T_pt_expr.subs(nu, nu_int) - 1) == 0

    # --- Numerical Spectral Benchmarks ---
    # Benchmark A: Exact AdS4 Janus (alpha = 1) vs SWKB vs Langer-WKB vs Naive-WKB (radion)
    ads4_table = []
    for ell in range(8):
        m2_exact = ell * (ell + 1)
        m2_swkb = ell * (ell + 1)
        m2_langer = ell * (ell + 1)
        # Radion naive WKB (without Langer +1/4 shift): V_rad = (3/4)*sec^2(z) - 1/4
        # int sqrt(E + 1/4 - (3/4)*sec^2(z)) dz = pi*(sqrt(E+1/4) - sqrt(3)/2) = (n_r + 1/2)*pi
        if ell == 0:
            m2_rad_naive = None
        else:
            n_r = ell - 1
            K_naive = (n_r + 0.5) + math.sqrt(3.0) / 2.0
            m2_rad_naive = K_naive**2 - 0.25
        ads4_table.append({
            "ell": ell,
            "m2_exact": float(m2_exact),
            "m2_swkb": float(m2_swkb),
            "m2_langer_wkb": float(m2_langer),
            "m2_radion_naive_wkb": m2_rad_naive,
        })

    # Benchmark B: Broken-SUSY / chi0-hub delta-brane on AdS4 (alpha = 1, z0 > 0)
    # Z_-(z) = cos(|z| + z0)/kappa_-, domain |z| < L = pi/2 - z0
    # Even graviton modes satisfy: P_nu'(sin z0) * cos(z0) ... better: directly solve
    # Legendre differential equation on [0, L]:
    # In x = sin(|z| + z0) in [x0, 1] where x0 = sin(z0), phi(x) regular at x = 1 is P_nu(x)!
    #Wait: Z_-(z) = cos(alpha(|z|+z0))/kappa_-.
    # Physical graviton mode phi(x) = P_nu(x) is regular at x=1!
    # For even parity (Z2 symmetric brane), dphi/dz|_{z=0+} = 0 => dP_nu/dx|_{x=x0} = 0!
    # For odd parity, phi(0) = 0 => P_nu(x0) = 0!
    # Wait: let's verify that! In the 5D equation -(1/Z)(Z phi')' = m^2 phi:
    # Across z=0, [phi] = 0 and [Z phi'] = 0 (since no delta function in Z itself — Z is continuous, Z' has a jump!).
    # Wait: check psi = sqrt(Z) phi! Since phi'(0+) = 0 for even modes,
    # psi'(0+) = (Z'(0+)/(2Z(0))) psi(0) = W_SUSY(0+) psi(0) = -(gamma_0/2) psi(0),
    # which IS the exact delta-function jump condition [psi']_0 = -gamma_0 psi(0)!!
    # Let's double check! YES! For even parity phi'(0+) = 0 => [phi'] = 0, and m^2 = nu*(nu+1)!
    # Let's solve P_nu'(sin z0) = 0 (even) and P_nu(sin z0) = 0 (odd) via mpmath!
    z0_val = 0.45  # positive-tension chi0-hub brane (gamma0 = 2*tan(0.45) = 0.9661)
    x0_val = float(mp.sin(z0_val))
    L_half = float(mp.pi / 2 - z0_val)

    def legendre_P(nu_val, x):
        return float(mp.legenp(nu_val, 0, x))

    def legendre_Pp(nu_val, x):
        # d/dx P_nu(x) = nu * (x P_nu(x) - P_{nu-1}(x)) / (x^2 - 1)
        return float(nu_val * (x * mp.legenp(nu_val, 0, x) - mp.legenp(nu_val - 1, 0, x)) / (x**2 - 1))

    delta_brane_even_eigs = [0.0]  # nu = 0 -> P_0'(x0) = 0 -> m_0^2 = 0 exact!
    # Scan nu in (0.1, 25) to bracket roots of P_nu'(x0) = 0
    nu_grid = np.linspace(0.05, 22.0, 2200)
    vals_even = [legendre_Pp(nv, x0_val) for nv in nu_grid]
    for i in range(len(nu_grid) - 1):
        if vals_even[i] * vals_even[i + 1] < 0:
            nu_root = opt.brentq(lambda nv: legendre_Pp(nv, x0_val), nu_grid[i], nu_grid[i + 1])
            delta_brane_even_eigs.append(nu_root * (nu_root + 1.0))
            if len(delta_brane_even_eigs) >= 7:
                break

    # Compare against Langer-WKB on [0, L_half] for the delta-brane (even-parity sector n = 0, 2, 4, ...):
    # Exact Langer counterterm removes the -1/(4*(L_half - z)^2) endpoint singularity:
    # V_Langer(z) = V_grav(z) + 1/(4*(L_half - |z|)^2), which is finite everywhere on (-L_half, L_half).
    delta_brane_langer_eigs = [0.0]
    def langer_delta_int(E_val: float) -> float:
        def integrand(zz: float) -> float:
            V_l = -0.25 * (1.0 + 1.0 / math.cos(zz + z0_val)**2) + 0.25 / (L_half - zz)**2
            return math.sqrt(max(0.0, E_val - V_l))
        val, _ = integrate.quad(integrand, 0.0, L_half - 1e-8, epsabs=1e-11, epsrel=1e-11)
        return 2.0 * val

    for n_even in [2, 4, 6, 8, 10, 12]:
        target = (n_even + 0.5) * math.pi
        E_hi = (n_even + 2)**2 * (math.pi / L_half)**2 + 1.0
        E_sol = opt.brentq(lambda ee: langer_delta_int(ee) - target, 0.1, E_hi)
        delta_brane_langer_eigs.append(E_sol)

    # SWKB on the chi0-hub AdS4 brane (even modes n = 0, 2, 4, 6, 8, 10, 12):
    # W(z) = -(1/2)*tan(|z|+z0), so I_SWKB(E) = 2 * int_{0}^{z_t(E)} sqrt(E - (1/4)*tan^2(z + z0)) dz = n * pi
    delta_brane_swkb_eigs = [0.0]
    w0_sq = 0.25 * math.tan(z0_val)**2
    def swkb_delta_int(E_val):
        if E_val <= w0_sq:
            return 0.0
        z_t = math.atan(2.0 * math.sqrt(E_val)) - z0_val
        val, _ = integrate.quad(lambda zz: math.sqrt(max(0.0, E_val - 0.25 * math.tan(zz + z0_val)**2)), 0.0, z_t, epsabs=1e-12, epsrel=1e-12)
        return 2.0 * val

    for n_even in [2, 4, 6, 8, 10, 12]:
        target = n_even * math.pi
        E_hi = (n_even + 2)**2 * (math.pi / L_half)**2 + 1.0
        E_sol = opt.brentq(lambda ee: swkb_delta_int(ee) - target, w0_sq + 1e-8, E_hi)
        delta_brane_swkb_eigs.append(E_sol)

    # Benchmark C: hbar_eff -> 0 Weyl-law recovery on the smooth AdS4 radion potential
    # V_rad(z) = (3/4)*sec^2(z) - 1/4 on (-pi/2, pi/2)
    # Solve -hbar^2 psi'' + V_rad(z) psi = E psi with Dirichlet BC at cutoff or exact shape-invariant ladder!
    # For general hbar_eff, W(z) = -(1/2)tan(z) gives V_rad(z; hbar) = (1/4)tan^2(z) + (hbar/2)*sec^2(z) = ((1/4 + hbar/2)*sec^2(z) - 1/4)
    # Exact eigenvalues at general hbar_eff:
    # Let mu_eff*(mu_eff - 1) = 1/(4 hbar^2) + 1/(2 hbar) => (mu_eff - 1/2)^2 = (1/(2 hbar) + 1/2)^2 => mu_eff = 1 + 1/(2 hbar)
    # Wait: exact eigenvalues of -hbar^2 psi'' + (hbar^2 * s*(s+1) * sec^2(z) - 1/4) psi = E psi are
    # E_n = hbar^2 * (n + s + 1)^2 - 1/4, with s = 1/(2*hbar) => E_n(hbar) = hbar^2 * (n + 1 + 1/(2*hbar))^2 - 1/4 = (hbar*(n+1) + 1/2)^2 - 1/4!
    # Let's verify this! At hbar = 1, E_n = (n + 1.5)^2 - 0.25 = (n+1)(n+2), n=0,1,2... EXACT!
    # Wait: let's also verify Weyl's law on the FIXED hbar-independent potential V_rad(z) = (3/4)*sec^2(z) - 1/4!
    # For fixed V_rad(z) = (3/4)*sec^2(z) - 1/4, s*(s+1) = 3/(4 hbar^2) => s = (-1 + sqrt(1 + 3/hbar^2))/2
    # Exact eigenvalues: E_n(hbar) = hbar^2 * (n + s + 1)^2 - 1/4 = hbar^2 * (n + 1/2 + sqrt(1/4 + 3/(4 hbar^2)))^2 - 1/4!
    E_weyl_cut = 25.0
    weyl_phase_area = integrate.quad(
        lambda zz: math.sqrt(max(0.0, E_weyl_cut - (0.75 / math.cos(zz)**2 - 0.25))),
        -math.acos(math.sqrt(0.75 / (E_weyl_cut + 0.25))),
        math.acos(math.sqrt(0.75 / (E_weyl_cut + 0.25))),
        epsabs=1e-12, epsrel=1e-12
    )[0]
    weyl_data = []
    for hbar_val in [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01]:
        s_val = 0.5 * (-1.0 + math.sqrt(1.0 + 3.0 / hbar_val**2))
        n_max = 0
        while True:
            En = hbar_val**2 * (n_max + s_val + 1.0)**2 - 0.25
            if En <= E_weyl_cut:
                n_max += 1
            else:
                break
        N_exact = n_max
        N_weyl = weyl_phase_area / (math.pi * hbar_val)
        rel_err = abs(N_exact - N_weyl) / N_exact
        weyl_data.append({
            "hbar_eff": hbar_val,
            "N_exact": int(N_exact),
            "N_weyl": float(N_weyl),
            "relative_error": float(rel_err),
        })

    # Benchmark D: Transmission |T(E)|^2 exact vs WKB (Poschl-Teller & delta-well & dS4 barrier)
    # Use Numerov / transfer-matrix ODE verification for Poschl-Teller nu = 1.0 (reflectionless) & nu = 1.5
    def numerov_pt_transmission(nu_val: float, E_above: float, alpha_val: float = 1.0, L_box: float = 10.0, N_pts: int = 2001) -> float:
        """Compute |T|^2 for V(z) = -nu*(nu+1)*alpha^2 * sech^2(alpha z) via exact transfer ODE."""
        k_val = math.sqrt(E_above)
        zs = np.linspace(L_box, -L_box, N_pts)
        dz = zs[1] - zs[0]  # negative
        # Integrate from +L_box (pure outgoing wave e^{+ikz}) backward to -L_box
        # psi(L) = exp(i*k*L), psi'(L) = i*k*exp(i*k*L) using 4th-order RK on complex vector [psi, psi']
        y_vec = np.array([np.exp(1j * k_val * L_box), 1j * k_val * np.exp(1j * k_val * L_box)], dtype=np.complex128)
        def rhs(zz, yy):
            V_zz = -nu_val * (nu_val + 1.0) * alpha_val**2 / np.cosh(alpha_val * zz)**2
            return np.array([yy[1], (V_zz - E_above) * yy[0]], dtype=np.complex128)
        for zz in zs[:-1]:
            k1 = rhs(zz, y_vec)
            k2 = rhs(zz + 0.5 * dz, y_vec + 0.5 * dz * k1)
            k3 = rhs(zz + 0.5 * dz, y_vec + 0.5 * dz * k2)
            k4 = rhs(zz + dz, y_vec + dz * k3)
            y_vec = y_vec + (dz / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        # At -L_box: psi = A_in * e^{ik(-L)} + B_ref * e^{-ik(-L)}, psi' = ik*(A_in*e^{-ikL} - B_ref*e^{ikL})
        psi_L, psip_L = y_vec[0], y_vec[1]
        A_in = 0.5 * (psi_L + psip_L / (1j * k_val)) * np.exp(1j * k_val * L_box)
        return float(1.0 / abs(A_in)**2)

    pt_transmission_checks = []
    for nu_val in [1.0, 1.5, 2.0]:
        for E_ab in [0.15, 0.5, 1.5, 3.5]:
            k_val = math.sqrt(E_ab)
            T_analytic = math.sinh(math.pi * k_val)**2 / (math.sinh(math.pi * k_val)**2 + math.sin(math.pi * nu_val)**2)
            T_ode = numerov_pt_transmission(nu_val, E_ab)
            assert abs(T_analytic - T_ode) < 1e-6, f"PT transmission mismatch at nu={nu_val}, E={E_ab}: {T_analytic} vs {T_ode}"
            pt_transmission_checks.append({
                "nu": nu_val,
                "E_above_threshold": E_ab,
                "T_analytic": float(T_analytic),
                "T_ode": float(T_ode),
                "abs_diff": float(abs(T_analytic - T_ode)),
            })

    # Benchmark E: Kallen-Lehmann Spectral Bridge -> Classical Short-Range 1/r Corrections
    # AdS4 Janus discrete mode sum on the throat z=0:
    # Delta_KK(r) = sum_{k=1}^{K_max} (4k+1) * [P_{2k}(0)]^2 * exp(-m_{2k} * r)
    # where m_{2k} = alpha * sqrt(2k*(2k+1))
    def ads4_kl_sum(alpha_r: float, K_max: int = 800) -> float:
        total = 0.0
        # P_{2k}(0) = (-1)^k * (2k)! / (2^{2k} (k!)^2) -> compute iteratively to avoid overflow:
        # |P_0(0)| = 1, |P_{2k}(0)| = |P_{2k-2}(0)| * (2k - 1) / (2k)
        p2k_sq = 1.0
        for k in range(1, K_max + 1):
            p2k_sq *= ((2 * k - 1) / (2 * k))**2
            m_norm = math.sqrt(2 * k * (2 * k + 1))
            term = (4 * k + 1) * p2k_sq * math.exp(-m_norm * alpha_r)
            total += term
            if term < 1e-16 * max(1.0, total):
                break
        return total

    kl_curve = []
    for alpha_r in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0]:
        dkk = ads4_kl_sum(alpha_r, K_max=2000)
        uv_asymptotic = 2.0 / (math.pi * alpha_r)
        ir_leading = (5.0 / 4.0) * math.exp(-math.sqrt(6.0) * alpha_r)
        kl_curve.append({
            "alpha_r": alpha_r,
            "Delta_KK_ads4": float(dkk),
            "UV_5D_asymptotic_2_over_pi_alpha_r": float(uv_asymptotic),
            "IR_gapped_leading_5_over_4_exp": float(ir_leading),
        })

    # WEKK-SUT 3.40 meV (58.0 um) isolated scalar Kallen-Lehmann Yukawa pole (S = 1 -> alpha_Yuk = 1/4)
    m_psi_eV = 3.40e-3
    ell_um = HBAR_C_EV_UM / m_psi_eV  # ~ 58.037 um
    S_natural = 1.0
    alpha_yuk = 1.0 / (3.0 + S_natural)  # 0.25

    return {
        "max_swkb_integral_err": max_swkb_int_err,
        "max_langer_radion_integral_err": max_langer_rad_err,
        "delta_transmission_isospectral": True,
        "ads4_spectral_comparison": ads4_table,
        "delta_brane_z0": z0_val,
        "delta_brane_gamma0": float(2.0 * math.tan(z0_val)),
        "delta_brane_even_exact_m2": [float(v) for v in delta_brane_even_eigs],
        "delta_brane_langer_m2": [float(v) for v in delta_brane_langer_eigs],
        "delta_brane_swkb_m2": [float(v) for v in delta_brane_swkb_eigs],
        "weyl_law_convergence_E25": weyl_data,
        "poschl_teller_transmission_checks": pt_transmission_checks,
        "kallen_lehmann_ads4_crossover": kl_curve,
        "wekk_sut_scalar_pole": {
            "m_psi_meV": 3.40,
            "ell_um": float(ell_um),
            "S": S_natural,
            "alpha_Yuk": float(alpha_yuk),
        },
    }


# ==============================================================================
# PART 3: B1.3 — GRADED-INDEX PHOTONIC & ACOUSTIC WAVEGUIDE ANALOG
# ==============================================================================

def compute_b1_3_waveguide() -> dict:
    """
    Quantitatively specify both:
      (A) Photonic Si3N4/SiO2 GRIN + chi0-hub delta-well analog at lambda_0 = 1550 nm
      (B) Acoustic Webster horn analog (S_duct(z) proportional to Z(z)) in air (343 m/s)
    plus ray-caustic vs full-wave Crank-Nicolson BPM comparison.
    """
    # --- (A) Photonic GRIN + delta-well waveguide ---
    lam0_um = 1.550          # Telecom laser wavelength (um)
    n0_clad = 1.444          # SiO2 cladding index at 1550 nm
    n_core_si3n4 = 1.996     # Si3N4 thin delta-core index at 1550 nm
    d_core_nm = 40.0         # 40 nm thin core layer (d_core << lam0)
    d_core_um = d_core_nm * 1e-3

    # Effective wavenumber in cladding background: k0 = 2*pi*n0 / lam0
    k0_um_inv = 2.0 * math.pi * n0_clad / lam0_um
    # Delta-well strength from thin high-index film: gamma0 = k0^2 * d_core * ((n_core/n0)^2 - 1)
    delta_n2_ratio = (n_core_si3n4 / n0_clad)**2 - 1.0
    gamma0_um_inv = (k0_um_inv**2) * d_core_um * delta_n2_ratio
    # Corresponding 1D delta-well bound state transverse wavenumber kappa_0 = gamma0 / 2
    kappa_delta = gamma0_um_inv / 2.0
    # Effective index shift of bound mode: beta_0 = sqrt(k0^2 + kappa_delta^2), n_mode = n0 * beta_0 / k0
    n_mode_delta = n0_clad * math.sqrt(1.0 + (kappa_delta / k0_um_inv)**2)

    # Smooth graded-index (Epstein / Poschl-Teller nu = 2) + chi0-hub comparison:
    # V_PT(z) = -nu*(nu+1)/w_b^2 * sech^2(z / w_b) => n_eff^2(z) = 1 + Delta_n2 * sech^2(z / w_b)
    w_b_um = 1.50
    nu_wg = 2.0
    # Bound modes for nu=2: n=0 (kappa = 2/w_b), n=1 (kappa = 1/w_b)
    E_pt_bound = [-(nu_wg - n)**2 / w_b_um**2 for n in range(int(nu_wg))]
    n_modes_pt = [n0_clad * math.sqrt(1.0 - E_n / k0_um_inv**2) for E_n in E_pt_bound]
    delta_n_peak_pt = n0_clad * (math.sqrt(1.0 + nu_wg * (nu_wg + 1.0) / (k0_um_inv * w_b_um)**2) - 1.0)

    # --- Full-Wave BPM vs Ray-Caustic Simulation on a GRIN parabolic/sech^2 focusing waveguide ---
    # Use a multimode GRIN slab with n_eff^2(z) = 1 + Delta_n2 * sech^2(z / w_grin) - (gamma0_eff)*delta(z)
    # Specifically, test exact ray caustic vs full-wave BPM for a broad collimated Gaussian beam
    # entering the Poschl-Teller / smoothed chi0-hub GRIN waveguide:
    # V_KK(z) = -U0 * sech^2(z / w_grin), with U0 = 6 / w_grin^2 (nu = 2, reflectionless!)
    # Wait: let's launch rays at initial angles/heights and propagate an exact full-wave beam!
    w_grin = 4.0  # um (wide enough for semiclassical ray-caustic comparison!)
    nu_sim = 5.0  # semiclassical regime: 5 bound modes -> clear ray caustic AND wave interference!
    U0_sim = nu_sim * (nu_sim + 1.0) / w_grin**2
    # Ray ODE: d^2 z / dx^2 = -(1 / (2 * k0^2)) * dV_KK/dz
    # where V_KK(z) = -U0 * sech^2(z / w_grin) => dV_KK/dz = +2*U0/w_grin * sech^2(z/w_grin)*tanh(z/w_grin)
    # So d^2 z / dx^2 = -(U0 / (k0^2 * w_grin)) * sech^2(z/w_grin) * tanh(z/w_grin)
    x_max = 180.0  # um propagation distance
    N_x_bpm = 1200
    dx_bpm = x_max / N_x_bpm
    N_z_bpm = 512
    z_max_bpm = 24.0
    dz_bpm = 2.0 * z_max_bpm / N_z_bpm
    z_grid = np.linspace(-z_max_bpm, z_max_bpm, N_z_bpm, endpoint=False)
    V_z = -U0_sim / np.cosh(z_grid / w_grin)**2

    # Split-step Fourier BPM for paraxial equation: 2 i k0 dPsi/dx = -d^2 Psi/dz^2 + V_KK(z) Psi
    # => i dPsi/dx = (1/(2 k0)) * (-d^2/dz^2 + V_KK(z)) Psi
    kz_grid = 2.0 * np.pi * np.fft.fftfreq(N_z_bpm, d=dz_bpm)
    kin_phase = np.exp(-1j * (kz_grid**2 / (2.0 * k0_um_inv)) * dx_bpm)
    pot_half_phase = np.exp(-1j * (V_z / (2.0 * k0_um_inv)) * (0.5 * dx_bpm))

    w_beam = 6.0  # initial collimated Gaussian width (um)
    psi_bpm = np.exp(-(z_grid / w_beam)**2).astype(np.complex128)
    psi_bpm /= np.sqrt(np.trapezoid(np.abs(psi_bpm)**2, z_grid))
    bpm_intensity = np.zeros((N_x_bpm + 1, N_z_bpm))
    bpm_intensity[0, :] = np.abs(psi_bpm)**2
    bpm_norms = [float(np.trapezoid(np.abs(psi_bpm)**2, z_grid))]

    for ix in range(1, N_x_bpm + 1):
        psi_bpm = pot_half_phase * psi_bpm
        psi_bpm = np.fft.ifft(kin_phase * np.fft.fft(psi_bpm))
        psi_bpm = pot_half_phase * psi_bpm
        bpm_intensity[ix, :] = np.abs(psi_bpm)**2
        if ix % 300 == 0:
            bpm_norms.append(float(np.trapezoid(np.abs(psi_bpm)**2, z_grid)))

    # Ray family launched parallel (dz/dx = 0) across z0 in [-7, 7] um
    x_rays = np.linspace(0.0, x_max, 401)
    ray_z0_list = np.linspace(-6.5, 6.5, 27)
    ray_paths = []
    for rz0 in ray_z0_list:
        sol = integrate.solve_ivp(
            lambda xx, yy: [yy[1], -(U0_sim / (k0_um_inv**2 * w_grin)) * (1.0 / np.cosh(yy[0] / w_grin)**2) * np.tanh(yy[0] / w_grin)],
            (0.0, x_max),
            [rz0, 0.0],
            t_eval=x_rays,
            rtol=1e-9,
            atol=1e-11,
        )
        ray_paths.append(sol.y[0])
    ray_paths = np.array(ray_paths)

    # First paraxial focal length at z -> 0: d^2z/dx^2 approx -(U0/(k0^2 w_grin^2)) * z => omega_ray = sqrt(U0)/(k0*w_grin)
    omega_ray = math.sqrt(U0_sim) / (k0_um_inv * w_grin)
    x_focus_paraxial = math.pi / (2.0 * omega_ray)

    # Peak intensity position along axis z = 0 in BPM
    z0_idx = np.argmin(np.abs(z_grid))
    x_bpm_grid = np.linspace(0.0, x_max, N_x_bpm + 1)
    idx_first_peak = int(np.argmax(bpm_intensity[:int(0.6 * N_x_bpm), z0_idx]))
    x_focus_bpm = float(x_bpm_grid[idx_first_peak])

    # --- (B) Acoustic Webster Horn Analog in Air ---
    c_air = 343.0      # m/s at 20 C
    rho_air = 1.204    # kg/m^3
    L_horn = 0.50      # half-length or full length L = pi / alpha = 0.50 m
    alpha_ac = math.pi / L_horn  # 2*pi m^{-1} -> 1/alpha = 0.15915 m
    # AdS4 cosine horn S(z) = S0 * cos(alpha_ac * z) for |z| < L/2 = 0.25 m (total length 0.50 m)
    # Frequencies f_ell = (c_air * alpha_ac / (2*pi)) * sqrt(ell*(ell+1))
    f_scale_hz = c_air * alpha_ac / (2.0 * math.pi)  # = c_air / (2 * L_horn) = 343 Hz!
    ads4_acoustic_freqs_hz = [
        {"ell": ell, "m_norm": math.sqrt(ell * (ell + 1)), "freq_hz": float(f_scale_hz * math.sqrt(ell * (ell + 1)))}
        for ell in range(5)
    ]
    # dS4 exponential/sinh flare horn S(z) = S0 * sinh(alpha_ac * z) -> Garriga-Sasaki cutoff f_cut = f_scale * (1/2)
    f_ds4_cutoff_hz = 0.5 * f_scale_hz
    f_higuchi_hz = (math.sqrt(2.0) / 3.0) * f_scale_hz  # m^2 = 2 H^2 vs (9/4) H^2 = alpha^2/4

    return {
        "photonic_grin_delta_well": {
            "lambda0_um": lam0_um,
            "n0_SiO2": n0_clad,
            "n_core_Si3N4": n_core_si3n4,
            "d_core_nm": d_core_nm,
            "k0_um_inv": float(k0_um_inv),
            "gamma0_um_inv": float(gamma0_um_inv),
            "kappa_delta_um_inv": float(kappa_delta),
            "n_mode_delta": float(n_mode_delta),
            "pt_nu2_w_um": w_b_um,
            "pt_nu2_delta_n_peak": float(delta_n_peak_pt),
            "pt_nu2_bound_n_modes": [float(v) for v in n_modes_pt],
        },
        "ray_caustic_vs_fullwave_bpm": {
            "nu_sim": nu_sim,
            "w_grin_um": w_grin,
            "w_beam_um": w_beam,
            "x_max_um": x_max,
            "x_focus_paraxial_um": float(x_focus_paraxial),
            "x_focus_fullwave_bpm_um": x_focus_bpm,
            "caustic_shift_um": float(x_focus_bpm - x_focus_paraxial),
            "bpm_norm_conservation": bpm_norms,
            "_plot_arrays": {
                "z_grid": z_grid,
                "x_bpm_grid": x_bpm_grid,
                "bpm_intensity": bpm_intensity,
                "x_rays": x_rays,
                "ray_paths": ray_paths,
                "V_z": V_z,
            },
        },
        "acoustic_webster_horn": {
            "c_air_m_s": c_air,
            "rho_air_kg_m3": rho_air,
            "cavity_length_m": L_horn,
            "alpha_m_inv": float(alpha_ac),
            "f_scale_hz": float(f_scale_hz),
            "ads4_cosine_horn_modes_hz": ads4_acoustic_freqs_hz,
            "ds4_sinh_horn_garriga_sasaki_cutoff_hz": float(f_ds4_cutoff_hz),
            "ds4_higuchi_threshold_hz": float(f_higuchi_hz),
        },
    }


# ==============================================================================
# PART 4: 300-DPI PUBLICATION FIGURES
# ==============================================================================

def make_figures(b1_2: dict, b1_3: dict) -> None:
    # --- Figure 1: B1.1 Kovacic-to-SUSY-QM Partner Potentials & chi0-hub delta-well ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # Panel (a): AdS4 partner potentials + Friedrichs threshold
    ax = axes[0]
    zz = np.linspace(-1.35, 1.35, 500)
    V_grav_ads = -0.25 * (1.0 + 1.0 / np.cos(zz)**2)
    V_rad_ads = 0.25 * (3.0 / np.cos(zz)**2 - 1.0)
    ax.plot(zz, V_grav_ads, color="#124E78", lw=2.2, label=r"$V_{\mathrm{grav}} = -\frac{\alpha^2}{4}(1+\sec^2\alpha z)$")
    ax.plot(zz, V_rad_ads, color="#A63446", lw=2.2, label=r"$V_{\mathrm{rad}} = \frac{\alpha^2}{4}(3\sec^2\alpha z - 1)$")
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.axhline(2.0, color="#124E78", ls="--", lw=1.0, alpha=0.65, label=r"$m_1^2 = 2\alpha^2$ (isospectral)")
    ax.axvline(-np.pi / 2, color="black", ls="--", lw=0.9, alpha=0.5)
    ax.axvline(np.pi / 2, color="black", ls="--", lw=0.9, alpha=0.5)
    ax.set_ylim(-3.0, 5.5)
    ax.set_xlim(-1.65, 1.65)
    ax.set_xlabel(r"$\alpha z$")
    ax.set_ylabel(r"$V(z)/\alpha^2$")
    ax.set_title(r"(a) $\mathrm{AdS}_4$ Shape-Invariant SUSY Pair")
    ax.legend(loc="upper center", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (b): dS4 potentials + Higuchi forbidden band
    ax = axes[1]
    zz_ds = np.linspace(0.35, 3.0, 500)
    V_grav_ds = 2.25 * (1.0 - 1.0 / np.sinh(0.5 * 3.0 * zz_ds)**2)
    V_rad_ds = 2.25 * (1.0 + 3.0 / np.sinh(0.5 * 3.0 * zz_ds)**2)
    # Note: here x-axis is 3*H*z = alpha*z directly
    ax.clear()
    u_ds = np.linspace(0.45, 3.5, 500)
    V_grav_ds = 2.25 * (1.0 - 1.0 / np.sinh(u_ds)**2)
    V_rad_ds = 2.25 * (1.0 + 3.0 / np.sinh(u_ds)**2)
    ax.axhspan(0.0, 2.0, color="#F6AD55", alpha=0.22, label=r"Higuchi forbidden $(0, 2H^2)$")
    ax.axhline(2.25, color="#2B6E46", ls="--", lw=1.4, label=r"GS continuum gap $\frac{9}{4}H^2$")
    ax.plot(u_ds, V_grav_ds, color="#124E78", lw=2.2, label=r"$V_{\mathrm{grav}}$ ($\to -\frac{1}{4z^2}$)")
    ax.plot(u_ds, V_rad_ds, color="#A63446", lw=2.2, label=r"$V_{\mathrm{rad}}$ ($\to +\frac{3}{4z^2}$)")
    ax.set_ylim(-2.5, 5.5)
    ax.set_xlim(0.4, 3.5)
    ax.set_xlabel(r"$3Hz = \alpha z$")
    ax.set_ylabel(r"$V(z)/H^2$")
    ax.set_title(r"(b) $\mathrm{dS}_4$ Garriga--Sasaki Gap $> 2H^2$")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (c): chi0-hub positive-tension delta-brane & smoothed Poschl-Teller family
    ax = axes[2]
    z_pt = np.linspace(-3.0, 3.0, 500)
    for nu_v, col, ls, lbl in [
        (1.0, "#2B6E46", "-", r"Reflectionless PT ($\nu=1$)"),
        (2.0, "#124E78", "-", r"Reflectionless PT ($\nu=2$)"),
        (0.5, "#B07D2B", "--", r"Reflective PT ($\nu=0.5$)"),
    ]:
        V_pt = -nu_v * (nu_v + 1.0) / np.cosh(z_pt)**2
        ax.plot(z_pt, V_pt, color=col, ls=ls, lw=2.0, label=lbl)
    # Indicate thin chi0-hub delta-well at z=0
    ax.annotate(
        r"$\chi_0$-hub $\delta$-well" + "\n" + r"$-\gamma_0\,\delta(z)$ ($w_b\to 0$)",
        xy=(0.0, -5.8), xytext=(0.65, -4.8),
        arrowprops=dict(arrowstyle="->", color="#A63446", lw=1.6),
        fontsize=8.5, color="#A63446", fontweight="bold"
    )
    ax.vlines(0.0, -6.2, 0.0, colors="#A63446", lw=2.2, ls="-")
    ax.set_ylim(-6.5, 2.4)
    ax.set_xlim(-3.0, 3.0)
    ax.set_xlabel(r"$z / w_b$")
    ax.set_ylabel(r"$V_{\mathrm{eff}}(z) w_b^2$")
    ax.set_title(r"(c) $\chi_0$-Hub $\delta$-Well & Pöschl--Teller")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_kovacic_susy_potentials.pdf")
    fig.savefig(FIG_DIR / "fig1_kovacic_susy_potentials.png")
    plt.close(fig)

    # --- Figure 2: B1.2 SWKB, Langer-WKB, Weyl Law & Exact Transmission ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))

    # Panel (a): Quantization residuals m^2_approx - m^2_exact across AdS4 & chi0-hub delta-brane
    ax = axes[0]
    ell_arr = np.array([d["ell"] for d in b1_2["ads4_spectral_comparison"]])
    ex_arr = np.array([d["m2_exact"] for d in b1_2["ads4_spectral_comparison"]])
    swkb_arr = np.array([d["m2_swkb"] for d in b1_2["ads4_spectral_comparison"]])
    langer_arr = np.array([d["m2_langer_wkb"] for d in b1_2["ads4_spectral_comparison"]])
    rad_naive = np.array([np.nan if d["m2_radion_naive_wkb"] is None else d["m2_radion_naive_wkb"] for d in b1_2["ads4_spectral_comparison"]])
    ax.plot(ell_arr, swkb_arr - ex_arr, "o-", color="#124E78", lw=2.0, ms=6, label=r"$\mathrm{AdS}_4$ SWKB & Langer-WKB (exact $=0$)")
    ax.plot(ell_arr[1:], rad_naive[1:] - ex_arr[1:], "s--", color="#A63446", lw=1.8, ms=5, label=r"$\mathrm{AdS}_4$ Radion naive WKB (no Langer)")
    k_even = np.arange(len(b1_2["delta_brane_even_exact_m2"]))
    db_ex = np.array(b1_2["delta_brane_even_exact_m2"])
    db_sw = np.array(b1_2["delta_brane_swkb_m2"])
    db_lg = np.array(b1_2["delta_brane_langer_m2"])
    ax.plot(k_even[1:], db_sw[1:] - db_ex[1:], "^-", color="#2B6E46", lw=1.8, ms=5.5, label=r"$\chi_0$-hub $\delta$-brane SWKB ($z_0=0.45$)")
    ax.plot(k_even[1:], db_lg[1:] - db_ex[1:], "x:", color="#B07D2B", lw=1.8, ms=6, label=r"$\chi_0$-hub $\delta$-brane Langer-WKB")
    ax.set_ylim(-2.3, 0.85)
    ax.set_xlabel(r"Mode index $\ell$ (or even index $k = n/2$)")
    ax.set_ylabel(r"Residual $(m_{\mathrm{approx}}^2 - m_{\mathrm{exact}}^2)/\alpha^2$")
    ax.set_title(r"(a) Exact vs. SWKB & Langer-WKB Residuals")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)
    ax.grid(alpha=0.25)

    # Panel (b): Weyl-law convergence as hbar_eff -> 0
    ax = axes[1]
    hbars = np.array([d["hbar_eff"] for d in b1_2["weyl_law_convergence_E25"]])
    rel_errs = np.array([d["relative_error"] for d in b1_2["weyl_law_convergence_E25"]])
    ax.loglog(hbars, rel_errs, "o-", color="#124E78", lw=2.0, ms=6, label=r"$|N_{\mathrm{exact}} - N_{\mathrm{Weyl}}|/N_{\mathrm{exact}}$")
    ax.loglog(hbars, 0.25 * hbars, "--", color="gray", lw=1.4, label=r"$O(\hbar_{\mathrm{eff}})$ Weyl slope")
    ax.invert_xaxis()
    ax.set_xlabel(r"Effective Planck constant $\hbar_{\mathrm{eff}}$")
    ax.set_ylabel(r"Relative Weyl-law error")
    ax.set_title(r"(b) $\hbar_{\mathrm{eff}}\to 0$ Weyl-Law Recovery ($E\leq 25\alpha^2$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    # Panel (c): Transmission |T(E)|^2
    ax = axes[2]
    E_grid = np.linspace(0.01, 4.0, 400)
    k_grid = np.sqrt(E_grid)
    T_pt1 = np.ones_like(E_grid)
    T_pt15 = np.sinh(np.pi * k_grid)**2 / (np.sinh(np.pi * k_grid)**2 + 1.0)
    T_pt125 = np.sinh(np.pi * k_grid)**2 / (np.sinh(np.pi * k_grid)**2 + np.sin(np.pi * 1.25)**2)
    T_delta = 4.0 * E_grid / (4.0 * E_grid + 2.0**2)
    ax.plot(E_grid, T_pt1, "-", color="#2B6E46", lw=2.2, label=r"PT $\nu=1,2$ (reflectionless)")
    ax.plot(E_grid, T_pt125, "--", color="#124E78", lw=2.0, label=r"PT $\nu=1.25$ (hypergeometric)")
    ax.plot(E_grid, T_pt15, "-.", color="#B07D2B", lw=2.0, label=r"PT $\nu=1.5$ (max-reflective)")
    ax.plot(E_grid, T_delta, ":", color="#A63446", lw=2.2, label=r"$\chi_0$-hub $\delta$-well ($\gamma_0=2$, $H_\pm$ equal)")
    # Overlay ODE verification points for nu=1.5 and nu=1.0
    for chk in b1_2["poschl_teller_transmission_checks"]:
        if chk["nu"] in (1.0, 1.5):
            ax.plot(chk["E_above_threshold"], chk["T_ode"], "o", color="black", ms=4.0)
    ax.plot([], [], "o", color="black", ms=4.0, label="Full-ODE check")
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlim(0.0, 4.0)
    ax.set_xlabel(r"Above-threshold energy $k^2 / \alpha^2$")
    ax.set_ylabel(r"Transmission $|T(E)|^2$")
    ax.set_title(r"(c) Exact vs. ODE Transmission $|T(E)|^2$")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_swkb_langer_weyl_transmission.pdf")
    fig.savefig(FIG_DIR / "fig2_swkb_langer_weyl_transmission.png")
    plt.close(fig)

    # --- Figure 3: B1.2 Kallen-Lehmann Spectral Bridge to Short-Range Gravity ---
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))

    ax = axes[0]
    ar = np.array([d["alpha_r"] for d in b1_2["kallen_lehmann_ads4_crossover"]])
    dkk = np.array([d["Delta_KK_ads4"] for d in b1_2["kallen_lehmann_ads4_crossover"]])
    uv = np.array([d["UV_5D_asymptotic_2_over_pi_alpha_r"] for d in b1_2["kallen_lehmann_ads4_crossover"]])
    ir = np.array([d["IR_gapped_leading_5_over_4_exp"] for d in b1_2["kallen_lehmann_ads4_crossover"]])
    ax.loglog(ar, dkk, "o-", color="#124E78", lw=2.2, ms=5.5, label=r"Exact $\mathrm{AdS}_4$ KK sum $\Delta_{\mathrm{KK}}(r)$")
    ax.loglog(ar, uv, "--", color="#2B6E46", lw=1.8, label=r"5D UV limit $\frac{2}{\pi\alpha r}$ ($\Rightarrow V \propto \frac{1}{r^2}$)")
    ax.loglog(ar, ir, ":", color="#A63446", lw=2.0, label=r"IR gap $\frac{5}{4} e^{-\sqrt{6}\alpha r}$")
    ax.set_xlabel(r"Dimensionless separation $\alpha r = \sqrt{3|\Lambda_4|}\,r$")
    ax.set_ylabel(r"Newtonian correction $\Delta_{\mathrm{KK}}(r) = r V/(-G_N M_1 M_2) - 1$")
    ax.set_title(r"(a) Källén--Lehmann $1/r^2 \leftrightarrow 1/r$ Crossover ($\mathrm{AdS}_4$)")
    ax.set_ylim(1e-5, 1e2)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    ax = axes[1]
    r_um = np.linspace(10.0, 200.0, 400)
    ell_um = b1_2["wekk_sut_scalar_pole"]["ell_um"]
    for S_val, col, ls in [(1, "#124E78", "-"), (5, "#2B6E46", "--"), (20, "#B07D2B", "-.")]:
        alpha_y = 1.0 / (3.0 + S_val)
        ax.semilogy(r_um, alpha_y * np.exp(-r_um / ell_um), color=col, ls=ls, lw=2.1,
                    label=rf"WEKK-SUT $S={S_val}$ ($\alpha_{{\mathrm{{Yuk}}}}=1/{3+S_val}$)")
    ax.axvline(58.0, color="#A63446", ls=":", lw=1.6, label=r"$\ell = 58.0\,\mu\mathrm{m}$ ($m_\psi=3.40\,\mathrm{meV}$)")
    ax.axvline(35.0, color="gray", ls="--", lw=1.4, label=r"Proposed $35\,\mu\mathrm{m}$ Casimir plate gap")
    ax.set_xlabel(r"Separation $r\;[\mu\mathrm{m}]$")
    ax.set_ylabel(r"Yukawa force fraction $\alpha_{\mathrm{Yuk}} e^{-r/\ell}$")
    ax.set_title(r"(b) Isolated Scalar Källén--Lehmann Pole ($3.40\,\mathrm{meV}$)")
    ax.set_ylim(1e-3, 0.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_kallen_lehmann_newton_crossover.pdf")
    fig.savefig(FIG_DIR / "fig3_kallen_lehmann_newton_crossover.png")
    plt.close(fig)

    # --- Figure 4: B1.3 Graded-Index Waveguide: Ray Caustic vs Full-Wave BPM & Acoustic Horn ---
    arrs = b1_3["ray_caustic_vs_fullwave_bpm"]["_plot_arrays"]
    z_grid = arrs["z_grid"]
    x_bpm = arrs["x_bpm_grid"]
    I_bpm = arrs["bpm_intensity"]
    x_rays = arrs["x_rays"]
    ray_paths = arrs["ray_paths"]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Panel (a): Refractive index profile n_eff(z) - 1 & Acoustic Webster horn area S(z)/S0
    ax = axes[0]
    k0 = b1_3["photonic_grin_delta_well"]["k0_um_inv"]
    n0 = b1_3["photonic_grin_delta_well"]["n0_SiO2"]
    V_z = arrs["V_z"]
    n_eff_prof = n0 * np.sqrt(1.0 - V_z / k0**2)
    ax.plot(z_grid, (n_eff_prof - n0) * 1e3, color="#124E78", lw=2.2, label=r"GRIN $\Delta n(z)\times 10^3$ (left)")
    ax.set_xlim(-14.0, 14.0)
    ax.set_ylim(-2.0, 52.0)
    ax.set_xlabel(r"Transverse coordinate $z\;[\mu\mathrm{m}]$")
    ax.set_ylabel(r"Index contrast $(n(z)-n_0)\times 10^3$", color="#124E78")
    ax.tick_params(axis="y", labelcolor="#124E78")
    ax.set_title(r"(a) Photonic GRIN & Acoustic Horn Map")
    ax.grid(alpha=0.25)

    ax2 = ax.twinx()
    z_ac_norm = np.linspace(-1.0, 1.0, 300)
    S_ads = np.cos(0.5 * np.pi * z_ac_norm)
    ax2.plot(z_ac_norm * 10.0, S_ads, "--", color="#A63446", lw=1.9, label=r"Webster horn $S_{\mathrm{duct}}/S_0$ ($\mathrm{AdS}_4$)")
    ax2.set_ylabel(r"Normalized horn area $S(z)/S_0$", color="#A63446")
    ax2.tick_params(axis="y", labelcolor="#A63446")
    ax2.set_ylim(-0.04, 1.38)
    # Combined legend
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper center", frameon=True, framealpha=0.94, fontsize=7.6)

    # Panel (b): Full-wave BPM intensity |Psi(x,z)|^2 overlaid with ray trajectories & caustic
    ax = axes[1]
    z_mask_bpm = np.abs(z_grid) <= 14.0
    X_m, Z_m = np.meshgrid(x_bpm, z_grid[z_mask_bpm], indexing="ij")
    pcm = ax.pcolormesh(X_m, Z_m, I_bpm[:, z_mask_bpm], shading="auto", cmap="inferno")
    z_mask = np.abs(z_grid) <= 12.0
    for rpath in ray_paths[::2]:
        ax.plot(x_rays, rpath, color="cyan", lw=0.75, alpha=0.65)
    x_foc_p = b1_3["ray_caustic_vs_fullwave_bpm"]["x_focus_paraxial_um"]
    x_foc_w = b1_3["ray_caustic_vs_fullwave_bpm"]["x_focus_fullwave_bpm_um"]
    ax.axvline(x_foc_p, color="cyan", ls="--", lw=1.2, label=rf"Paraxial caustic $x_f={x_foc_p:.1f}\,\mu\mathrm{{m}}$")
    ax.axvline(x_foc_w, color="white", ls=":", lw=1.4, label=rf"Full-wave peak $x_w={x_foc_w:.1f}\,\mu\mathrm{{m}}$")
    ax.set_ylim(-11.0, 13.5)
    ax.set_xlabel(r"Propagation $x\;[\mu\mathrm{m}]$")
    ax.set_ylabel(r"Transverse $z\;[\mu\mathrm{m}]$")
    ax.set_title(r"(b) Ray Caustic vs. Full-Wave BPM $|\Psi|^2$")
    ax.legend(loc="upper right", frameon=True, framealpha=0.88, fontsize=7.5)
    fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.03, label=r"$|\Psi(x,z)|^2$")

    # Panel (c): Transverse slices at focal plane & chi0-hub delta-core capture
    ax = axes[2]
    idx_w = np.argmin(np.abs(x_bpm - x_foc_w))
    ax.plot(z_grid[z_mask], I_bpm[0, z_mask], "--", color="gray", lw=1.5, label=r"Input ($x=0$)")
    ax.plot(z_grid[z_mask], I_bpm[idx_w, z_mask], "-", color="#124E78", lw=2.2, label=rf"BPM focus ($x={x_foc_w:.1f}\,\mu\mathrm{{m}}$)")
    # Exact PT ground state |psi_0(z)|^2
    w_g = b1_3["ray_caustic_vs_fullwave_bpm"]["w_grin_um"]
    nu_s = b1_3["ray_caustic_vs_fullwave_bpm"]["nu_sim"]
    psi0_pt = 1.0 / np.cosh(z_grid[z_mask] / w_g)**nu_s
    I0_pt = psi0_pt**2 / np.trapezoid(psi0_pt**2, z_grid[z_mask])
    ax.plot(z_grid[z_mask], I0_pt, ":", color="#A63446", lw=2.0, label=r"Exact PT ground mode $|\psi_0|^2$")
    ax.set_xlim(-10.0, 10.0)
    ax.set_xlabel(r"Transverse $z\;[\mu\mathrm{m}]$")
    ax.set_ylabel(r"Normalized intensity $|\Psi|^2\;[\mu\mathrm{m}^{-1}]$")
    ax.set_title(r"(c) Wave-Diffraction Regularization of Caustic")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_waveguide_ray_caustic_vs_fullwave.pdf")
    fig.savefig(FIG_DIR / "fig4_waveguide_ray_caustic_vs_fullwave.png")
    plt.close(fig)


def main() -> None:
    print("[1/4] Proving B1.1 Kovacic-to-SUSY-QM Isomorphism in SymPy...")
    b1_1 = prove_b1_1_symbolic()
    print("      -> All 13 symbolic residual checks PASSED (= 0).")

    print("[2/4] Proving & Computing B1.2 SWKB, Langer-WKB, Weyl Law & Kallen-Lehmann...")
    b1_2 = prove_and_compute_b1_2()
    print(f"      -> SWKB integral err={b1_2['max_swkb_integral_err']:.2e}, PT ODE checks={len(b1_2['poschl_teller_transmission_checks'])} PASSED.")

    print("[3/4] Computing B1.3 Photonic GRIN & Acoustic Webster Horn + BPM vs Ray Caustics...")
    b1_3 = compute_b1_3_waveguide()
    print(f"      -> Paraxial focus={b1_3['ray_caustic_vs_fullwave_bpm']['x_focus_paraxial_um']:.2f} um, "
          f"Full-wave BPM peak={b1_3['ray_caustic_vs_fullwave_bpm']['x_focus_fullwave_bpm_um']:.2f} um.")

    print("[4/4] Generating 300-DPI figures and deterministic JSON...")
    make_figures(b1_2, b1_3)

    # Strip large plot arrays before JSON dump
    b1_3_json = {
        "photonic_grin_delta_well": b1_3["photonic_grin_delta_well"],
        "ray_caustic_vs_fullwave_bpm": {
            k: v for k, v in b1_3["ray_caustic_vs_fullwave_bpm"].items() if k != "_plot_arrays"
        },
        "acoustic_webster_horn": b1_3["acoustic_webster_horn"],
    }

    payload = {
        "track": "track1_spectral",
        "governance": {
            "python_executable": "C:\\Users\\antmi\\miniforge3\\python.exe",
            "codata_hbar_c_eV_um": HBAR_C_EV_UM,
        },
        "B1_1_kovacic_susy_isomorphism": b1_1,
        "B1_2_swkb_langer_weyl_kl": b1_2,
        "B1_3_graded_index_waveguide": b1_3_json,
    }
    JSON_PATH.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    print(f"DONE -> {JSON_PATH}")


if __name__ == "__main__":
    main()
