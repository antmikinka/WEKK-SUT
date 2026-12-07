"""
B4.3: 11D Witten M^{m,n} Sasakian-Einstein Spectrum, PDG 2024 1-Loop RG Confrontation,
and Classical Spherical Photonic Monopole / Microwave Chern-Waveguide Analog.

Anchors (read-only):
- lean/WekkSut/HigherDimFluxAndWittenKK.lean (Theorems 9-18)
- papers/paper_h1_1_6d_11d_flux_witten_green_schwarz/main.tex (Section 6)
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
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# CODATA 2022 + PDG 2024 constants
C_LIGHT = 299_792_458.0
H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
E_CHARGE = 1.602176634e-19
G_NEWTON = 6.67430e-11
# Reduced Planck mass M_Pl,red in GeV: sqrt(hbar*c / (8*pi*G)) * c^2 / (e * 1e9)
M_PL_RED_GEV = math.sqrt(HBAR * C_LIGHT / (8.0 * math.pi * G_NEWTON)) * (C_LIGHT**2) / (E_CHARGE * 1e9)

# PDG 2024 MS-bar electroweak couplings at M_Z
PDG_2024 = {
    "M_Z_GeV": 91.1876,
    "alpha_s_MZ": 0.1180,
    "alpha_s_err": 0.0009,
    "alpha_em_inv_MZ": 127.951,
    "alpha_em_inv_err": 0.009,
    "sin2_thetaW_MZ": 0.23122,
    "sin2_thetaW_err": 0.00004,
}


# ---------------------------------------------------------------------------
# 1. SymPy Exact Symbolic Proofs (0 Residuals)
# ---------------------------------------------------------------------------

def run_symbolic_b43_proofs() -> Dict[str, Any]:
    """Prove all B4.3 O'Neill Einstein, volume ratio, coupling trap, RG, and Dirac-SUSY identities."""
    m, n = sp.symbols("m n", positive=True)
    a, b, c, t, tau = sp.symbols("a b c t tau", positive=True)

    # (1) O'Neill Ricci eigenvalues & scalar curvature
    ricCP2 = 6 * a - 2 * c * m**2 * a**2
    ricS2 = b - sp.Rational(1, 8) * c * n**2 * b**2
    ricS1 = 4 * c * m**2 * a**2 + sp.Rational(1, 8) * c * n**2 * b**2
    scalM7 = 4 * ricCP2 + 2 * ricS2 + ricS1
    res_scal = sp.simplify(scalM7 - (24 * a + 2 * b - 4 * c * m**2 * a**2 - sp.Rational(1, 8) * c * n**2 * b**2))

    # (2) Einstein cubic reduction at c = 1, b = t * a
    Dmn = 48 * m**2 + n**2 * t**2
    a_ein = 48 / Dmn
    P_mn = n**2 * t**2 * (t - 12) + 48 * m**2 * (t - 4)
    diff_cp_s1 = sp.simplify((ricCP2 - ricS1).subs({c: 1, b: t * a}).subs(a, a_ein))
    diff_s2_s1 = sp.simplify((ricS2 - ricS1).subs({c: 1, b: t * a}).subs(a, a_ein))
    # diff_s2_s1 should vanish modulo P_mn = 0
    res_einstein_cubic = sp.simplify(diff_s2_s1 * Dmn**2 - 48 * P_mn)

    # (3) Monotone ratio g(t) = t^2*(12 - t)/(t - 4)
    g_t = t**2 * (12 - t) / (t - 4)
    dg_t = sp.diff(g_t, t)
    dg_expected = -2 * t * ((t - 6) ** 2 + 12) / (t - 4) ** 2
    res_dg = sp.simplify(dg_t - dg_expected)

    # M^{3,2} exact check: t=6, a=4/3, b=8, c=1/16 -> Ric = 6, Vol ratio = 27/128
    res_P32 = sp.simplify(P_mn.subs({m: 3, n: 2, t: 6}))
    res_ric32_cp2 = sp.simplify(ricCP2.subs({m: 3, a: sp.Rational(4, 3), c: sp.Rational(1, 16)}) - 6)
    res_ric32_s2 = sp.simplify(ricS2.subs({n: 2, b: 8, c: sp.Rational(1, 16)}) - 6)
    res_ric32_s1 = sp.simplify(ricS1.subs({m: 3, n: 2, a: sp.Rational(4, 3), b: 8, c: sp.Rational(1, 16)}) - 6)

    vol_CP2 = sp.Rational(3, 4) ** 2 * (sp.pi**2 / 2)
    vol_S2 = sp.Rational(1, 8) * (4 * sp.pi)
    len_S1 = sp.Rational(1, 4) * (2 * sp.pi)
    vol_M32 = vol_CP2 * vol_S2 * len_S1
    vol_S7 = sp.pi**4 / 3
    res_vol_M32 = sp.simplify(vol_M32 - 9 * sp.pi**4 / 128)
    res_vol_ratio = sp.simplify(vol_M32 / vol_S7 - sp.Rational(27, 128))

    # (4) Universal coupling trap g3^2/g2^2 = 32*(7t - 12)/(t^2*(36 - t))
    m2_a = (12 - t) / 8
    n2_b = 6 * (t - 4) / t
    # Using a_ein, replace m^2 = (12-t)/(8a) and n^2 = 6(t-4)/(t^2 a):
    m2_sub = (12 - t) / (8 * a)
    n2_sub = 6 * (t - 4) / (t**2 * a)
    ratio_raw = (2 / (3 * t * a) + n2_sub / 12) / (1 / (8 * a) + m2_sub / 24)
    trap_fn = 32 * (7 * t - 12) / (t**2 * (36 - t))
    res_trap_formula = sp.simplify(ratio_raw - trap_fn)
    dtrap = sp.diff(trap_fn, t)
    dtrap_expected = 64 * (7 * t**2 - 144 * t + 432) / (t**3 * (36 - t) ** 2)
    res_dtrap = sp.simplify(dtrap - dtrap_expected)
    # Check quadratic negative on [4, 12]:
    # 7t^2 - 144t + 432 = -7*(t-4)*(12-t) - 4*(12-t) - 36*(t-4)
    res_quad_trap = sp.simplify((7 * t**2 - 144 * t + 432) - (-7 * (t - 4) * (12 - t) - 4 * (12 - t) - 36 * (t - 4)))
    res_trap_4 = sp.simplify(trap_fn.subs(t, 4) - 1)
    res_trap_6 = sp.simplify(trap_fn.subs(t, 6) - sp.Rational(8, 9))
    res_trap_12 = sp.simplify(trap_fn.subs(t, 12) - sp.Rational(2, 3))

    # (5) 1-Loop RG overshoot identity
    b2, b3, a20, a30, r = sp.symbols("b2 b3 a20 a30 r", real=True)
    L_cross = 2 * sp.pi * (a20 - a30) / (b2 - b3)
    L_r = 2 * sp.pi * (a20 - r * a30) / (b2 - r * b3)
    a2_cross = a20 - (b2 / (2 * sp.pi)) * L_cross
    res_rg_overshoot = sp.simplify((L_r - L_cross) - 2 * sp.pi * (1 - r) * a2_cross / (b2 - r * b3))

    # (6) Classical spherical photonic Dirac-monopole SUSY partner check:
    # chi_0 = sqrt(sin(th)) * cos^{((N-1)/2 + m)}(th/2) * sin^{((N-1)/2 - m)}(th/2)
    th, N_sym, m_sym = sp.symbols("th N_sym m_sym")
    chi0 = sp.sqrt(sp.sin(th)) * sp.cos(th / 2) ** ((N_sym - 1) / 2 + m_sym) * sp.sin(th / 2) ** ((N_sym - 1) / 2 - m_sym)
    W_m = (m_sym - (N_sym / 2) * sp.cos(th)) / sp.sin(th)
    Lp_chi0 = sp.diff(chi0, th) + W_m * chi0
    res_dirac_susy_zero = sp.simplify(sp.trigsimp(Lp_chi0 / chi0))

    residuals = {
        "oneill_scalar_curvature_residual": str(res_scal),
        "einstein_cp2_s1_residual": str(diff_cp_s1),
        "einstein_cubic_reduction_residual": str(res_einstein_cubic),
        "monotone_ratio_deriv_residual": str(res_dg),
        "m32_cubic_root_residual": str(res_P32),
        "m32_ricci_cp2_residual": str(res_ric32_cp2),
        "m32_ricci_s2_residual": str(res_ric32_s2),
        "m32_ricci_s1_residual": str(res_ric32_s1),
        "m32_volume_residual": str(res_vol_M32),
        "m32_volume_ratio_s7_residual": str(res_vol_ratio),
        "coupling_trap_formula_residual": str(res_trap_formula),
        "coupling_trap_deriv_residual": str(res_dtrap),
        "coupling_trap_negativity_id_residual": str(res_quad_trap),
        "coupling_trap_t4_residual": str(res_trap_4),
        "coupling_trap_t6_residual": str(res_trap_6),
        "coupling_trap_t12_residual": str(res_trap_12),
        "one_loop_rg_overshoot_residual": str(res_rg_overshoot),
        "classical_dirac_susy_zero_mode_residual": str(res_dirac_susy_zero),
    }

    all_zero = all(v == "0" for v in residuals.values())
    assert all_zero, f"Non-zero SymPy residual in B4.3: {residuals}"

    return {
        "all_zero_residuals": all_zero,
        "residuals": residuals,
    }


# ---------------------------------------------------------------------------
# 2. Spin M^{m,n} Family & PDG 2024 1-Loop RG Confrontation
# ---------------------------------------------------------------------------

def solve_mpqr_catalog() -> List[Dict[str, Any]]:
    """Compute exact unique Einstein roots t_* in (4,12) across Spin M^{m,n} (m odd, n even)."""
    pairs = [(1, 2), (1, 4), (3, 2), (3, 4), (5, 2), (5, 4), (7, 2)]
    catalog = []
    for m_val, n_val in pairs:
        assert m_val % 2 == 1 and n_val % 2 == 0, "Gysin spin condition violated"
        P = lambda t: (n_val**2) * (t**2) * (t - 12.0) + 48.0 * (m_val**2) * (t - 4.0)
        t_star = opt.brentq(P, 4.0001, 11.9999, xtol=1e-14)
        a_val = 48.0 / (48.0 * m_val**2 + n_val**2 * t_star**2)
        b_val = t_star * a_val
        R7 = 84.0 * (t_star + 12.0) / (48.0 * m_val**2 + n_val**2 * t_star**2)
        alpha3_over_alpha2 = 32.0 * (7.0 * t_star - 12.0) / (t_star**2 * (36.0 - t_star))
        assert 4.0 < t_star < 12.0
        assert 2.0 / 3.0 < alpha3_over_alpha2 < 1.0
        assert R7 > 0.0
        catalog.append({
            "label": f"M^{{{m_val},{n_val}}}",
            "m": m_val,
            "n": n_val,
            "spin_structure": True,
            "t_star": float(t_star),
            "a_scale": float(a_val),
            "b_scale": float(b_val),
            "R7_scalar_curv": float(R7),
            "alpha3_over_alpha2": float(alpha3_over_alpha2),
        })
    return catalog


def run_pdg_rg_confrontation() -> Dict[str, Any]:
    """Confront M^{m,n} trap (2/3 < alpha_3/alpha_2 < 1) against PDG 2024 M_Z couplings."""
    MZ = PDG_2024["M_Z_GeV"]
    a3_inv = 1.0 / PDG_2024["alpha_s_MZ"]
    da3_inv = PDG_2024["alpha_s_err"] / (PDG_2024["alpha_s_MZ"] ** 2)

    a_em_inv = PDG_2024["alpha_em_inv_MZ"]
    da_em_inv = PDG_2024["alpha_em_inv_err"]
    sw2 = PDG_2024["sin2_thetaW_MZ"]
    dsw2 = PDG_2024["sin2_thetaW_err"]

    a2_inv = a_em_inv * sw2
    da2_inv = math.sqrt((sw2 * da_em_inv) ** 2 + (a_em_inv * dsw2) ** 2)
    a1_inv = (3.0 / 5.0) * a_em_inv * (1.0 - sw2)
    da1_inv = (3.0 / 5.0) * math.sqrt(((1.0 - sw2) * da_em_inv) ** 2 + (a_em_inv * dsw2) ** 2)

    L_Pl = math.log(M_PL_RED_GEV / MZ)

    # 1-loop beta coefficients: d(alpha_i^-1)/dL = -b_i / (2*pi)
    b_SM = (41.0 / 10.0, -19.0 / 6.0, -7.0)
    b_MSSM = (33.0 / 5.0, 1.0, -3.0)

    def crossing_L(a10: float, a20: float, a30: float, r_target: float, b_low: Tuple[float, float, float],
                   b_high: Tuple[float, float, float], M_SUSY: float) -> Dict[str, float]:
        L_susy = math.log(M_SUSY / MZ)
        # Run SM from 0 to L_susy
        a1_s = a10 - (b_low[0] / (2.0 * math.pi)) * L_susy
        a2_s = a20 - (b_low[1] / (2.0 * math.pi)) * L_susy
        a3_s = a30 - (b_low[2] / (2.0 * math.pi)) * L_susy
        # Solve a3(L) / a2(L) = r_target <-> a2_inv(L) = r_target * a3_inv(L)
        dL = 2.0 * math.pi * (a2_s - r_target * a3_s) / (b_high[1] - r_target * b_high[2])
        L_tot = L_susy + dL
        mu_GeV = MZ * math.exp(min(L_tot, 65.0))
        a1_at = a1_s - (b_high[0] / (2.0 * math.pi)) * dL
        a2_at = a2_s - (b_high[1] / (2.0 * math.pi)) * dL
        a3_at = a3_s - (b_high[2] / (2.0 * math.pi)) * dL
        return {
            "L": float(L_tot),
            "log10_mu_GeV": float(math.log10(MZ) + L_tot / math.log(10.0)),
            "mu_over_MPl_red": float(math.exp(L_tot - L_Pl)) if L_tot - L_Pl < 30.0 else float("inf"),
            "alpha1_inv_at_L": float(a1_at),
            "alpha2_inv_at_L": float(a2_at),
            "alpha3_inv_at_L": float(a3_at),
            "alpha1_minus_alpha2_inv": float(a1_at - a2_at),
        }

    # Evaluate Lean benchmark (8.5, 29.6) + PDG 2024 central + 1-sigma Monte Carlo uncertainty
    rng = np.random.default_rng(202612)
    n_mc = 4000
    a3_mc = 1.0 / rng.normal(PDG_2024["alpha_s_MZ"], PDG_2024["alpha_s_err"], n_mc)
    a_em_mc = rng.normal(a_em_inv, da_em_inv, n_mc)
    sw2_mc = rng.normal(sw2, dsw2, n_mc)
    a2_mc = a_em_mc * sw2_mc

    def mc_std_L(r_target: float, b_low, b_high, M_SUSY: float) -> float:
        L_susy = math.log(M_SUSY / MZ)
        a2_s = a2_mc - (b_low[1] / (2.0 * math.pi)) * L_susy
        a3_s = a3_mc - (b_low[2] / (2.0 * math.pi)) * L_susy
        L_arr = L_susy + 2.0 * math.pi * (a2_s - r_target * a3_s) / (b_high[1] - r_target * b_high[2])
        return float(np.std(L_arr))

    scenarios = {}
    configs = [
        ("Lean_benchmark_SM", 59.0, 29.6, 8.5, b_SM, b_SM, MZ, 0.0),
        ("Lean_benchmark_MSSM", 59.0, 29.6, 8.5, b_MSSM, b_MSSM, MZ, 0.0),
        ("PDG2024_SM", a1_inv, a2_inv, a3_inv, b_SM, b_SM, MZ, None),
        ("PDG2024_MSSM_MZ", a1_inv, a2_inv, a3_inv, b_MSSM, b_MSSM, MZ, None),
        ("PDG2024_MSSM_1TeV", a1_inv, a2_inv, a3_inv, b_SM, b_MSSM, 1000.0, None),
        ("PDG2024_MSSM_10TeV", a1_inv, a2_inv, a3_inv, b_SM, b_MSSM, 10000.0, None),
    ]
    for name, c1, c2, c3, blow, bhi, msusy, err_ovr in configs:
        c_1 = crossing_L(c1, c2, c3, 1.0, blow, bhi, msusy)
        c_89 = crossing_L(c1, c2, c3, 8.0 / 9.0, blow, bhi, msusy)
        c_23 = crossing_L(c1, c2, c3, 2.0 / 3.0, blow, bhi, msusy)
        c_1["L_1sigma"] = 0.0 if err_ovr == 0.0 else mc_std_L(1.0, blow, bhi, msusy)
        c_89["L_1sigma"] = 0.0 if err_ovr == 0.0 else mc_std_L(8.0 / 9.0, blow, bhi, msusy)
        c_23["L_1sigma"] = 0.0 if err_ovr == 0.0 else mc_std_L(2.0 / 3.0, blow, bhi, msusy)
        scenarios[name] = {
            "r_1_crossing": c_1,
            "r_8_9_M32_crossing": c_89,
            "r_2_3_bound_crossing": c_23,
        }

    return {
        "pdg_2024_inputs": {
            **PDG_2024,
            "alpha3_inv_MZ": float(a3_inv),
            "alpha3_inv_err": float(da3_inv),
            "alpha2_inv_MZ": float(a2_inv),
            "alpha2_inv_err": float(da2_inv),
            "alpha1_inv_MZ": float(a1_inv),
            "alpha1_inv_err": float(da1_inv),
            "M_Pl_red_GeV": float(M_PL_RED_GEV),
            "L_Pl_red": float(L_Pl),
        },
        "scenarios": scenarios,
    }


# ---------------------------------------------------------------------------
# 3. Classical Spherical Photonic Monopole & Microwave Chern Resonator Analog
# ---------------------------------------------------------------------------

def solve_spherical_dirac_monopole_resonator(
    N: int, m_half_or_int: float, n_grid: int = 400, n_eigs: int = 5
) -> Dict[str, Any]:
    """
    Solve the regular spin-weighted monopole Sturm-Liouville operator in x = cos(theta) in (-1, 1):
      -d/dx[(1 - x^2) d/dx u] + [(m - Q_eff x)^2 / (1 - x^2) + c_0] u = (lambda R)^2 u
    where Q_eff = (N - 1)/2, c_0 = -Q_eff for N >= 1 (Dirac zero modes at k=0),
    and Q_eff = 1/2, c_0 = +1/2 for N = 0 (Lichnerowicz gap (k+1)^2 >= 1).
    Finite-volume discretization automatically enforces natural regularity at poles x = +-1.
    """
    x_edges = np.linspace(-1.0, 1.0, n_grid + 1)
    dx = x_edges[1] - x_edges[0]
    xc = 0.5 * (x_edges[:-1] + x_edges[1:])
    p_face = 1.0 - x_edges[1:-1] ** 2

    diag = np.zeros(n_grid)
    diag[:-1] += p_face / (dx**2)
    diag[1:] += p_face / (dx**2)
    if N >= 1:
        Q_eff = 0.5 * (N - 1)
        V_eff = (m_half_or_int - Q_eff * xc) ** 2 / (1.0 - xc**2) - Q_eff
    else:
        V_eff = (m_half_or_int - 0.5 * xc) ** 2 / (1.0 - xc**2) + 0.5
    diag += V_eff
    off = -p_face / (dx**2)

    evals, _ = la.eigh_tridiagonal(diag, off, select="i", select_range=(0, n_eigs - 1))

    if N == 0:
        j_min = max(abs(m_half_or_int), 0.5)
        exact_lam2 = [float((j_min + 0.5 + idx) ** 2) for idx in range(n_eigs)]
    else:
        k_start = int(round(max(0.0, abs(m_half_or_int) - 0.5 * (N - 1))))
        exact_lam2 = [float((k_start + idx) * (k_start + idx + N)) for idx in range(n_eigs)]

    abs_errs = [abs(float(evals[i]) - exact_lam2[i]) for i in range(n_eigs)]
    return {
        "N": N,
        "m": float(m_half_or_int),
        "n_grid": n_grid,
        "numerical_lam2_R2": [float(v) for v in evals],
        "exact_lam2_R2": exact_lam2,
        "abs_errors": abs_errs,
    }


def compute_classical_photonic_chern_analog() -> Dict[str, Any]:
    """
    Build classical spherical Pancharatnam-Berry photonic monopole resonator (f_0 = 10 GHz,
    R_sph = 25 mm, n_eff = 1.50) and microwave Hofstadter-YIG Chern strip (c_1 = M edge modes).
    """
    R_sph = 0.025  # 25 mm spherical microwave/millimeter resonator
    n_eff = 1.50
    f0_GHz = 10.0  # X-band cavity carrier frequency
    f_R_GHz = (C_LIGHT / (2.0 * math.pi * n_eff * R_sph)) / 1e9  # ~ 1.2732 GHz

    # Solve polar Dirac-monopole Sturm-Liouville across N = 0, 1, 2, 3, 4
    monopole_spectra = {}
    for N in [0, 1, 2, 3, 4]:
        # Lowest allowed m: m_0 = (N-1)/2 if N >= 1 else 0.5
        m_test = 0.5 * (N - 1) if N >= 1 else 0.5
        sol = solve_spherical_dirac_monopole_resonator(N, m_test, n_grid=400, n_eigs=5)
        # Physical microwave resonance frequencies f_k = sqrt(f0^2 + f_R^2 * lam_k^2)
        freqs_GHz = [math.sqrt(f0_GHz**2 + (f_R_GHz**2) * max(lam2, 0.0)) for lam2 in sol["numerical_lam2_R2"]]
        # Count total zero modes across all half-integer/integer m in [-(N-1)/2, (N-1)/2]
        zero_mode_ms = []
        if N >= 1:
            m_vals = [-0.5 * (N - 1) + r for r in range(N)]
            for mv in m_vals:
                s_m = solve_spherical_dirac_monopole_resonator(N, mv, n_grid=300, n_eigs=2)
                if s_m["numerical_lam2_R2"][0] < 0.05:
                    zero_mode_ms.append(float(mv))
        monopole_spectra[f"N={N}"] = {
            **sol,
            "freqs_GHz": freqs_GHz,
            "zero_mode_count_verified": len(zero_mode_ms),
            "zero_mode_m_values": zero_mode_ms,
        }

    # Grid convergence check on N=2, m=0.5 (n_grid = 200 vs 400)
    s_200 = solve_spherical_dirac_monopole_resonator(2, 0.5, n_grid=200, n_eigs=3)
    s_400 = solve_spherical_dirac_monopole_resonator(2, 0.5, n_grid=400, n_eigs=3)
    grid_conv_k1 = abs(s_200["numerical_lam2_R2"][1] - s_400["numerical_lam2_R2"][1])

    # Microwave YIG Chern waveguide ribbon (open along y, periodic along x) for M=3 chiral edge modes
    M_edge = 3
    q_lat = 2 * M_edge + 5  # 11
    Ly = 5 * q_lat  # 55 sites wide for dense bulk bands and clean chiral edge branches
    kxs = np.linspace(-math.pi, math.pi, 121)
    ribbon_bands = []
    for kx in kxs:
        H_rib = np.zeros((Ly, Ly), dtype=complex)
        for y in range(Ly):
            H_rib[y, y] = -2.0 * math.cos(kx + 2.0 * math.pi * y / q_lat)
            if y + 1 < Ly:
                H_rib[y, y + 1] = -1.0
                H_rib[y + 1, y] = -1.0
        evals = np.linalg.eigvalsh(H_rib)
        ribbon_bands.append([float(v) for v in evals])

    return {
        "resonator_params": {
            "R_sph_m": R_sph,
            "n_eff": n_eff,
            "f0_GHz": f0_GHz,
            "f_R_GHz": float(f_R_GHz),
            "lichnerowicz_gap_GHz": float(math.sqrt(f0_GHz**2 + 0.5 * f_R_GHz**2) - f0_GHz),
            "n0_lowest_mode_GHz": float(math.sqrt(f0_GHz**2 + 1.0 * f_R_GHz**2)),
        },
        "monopole_spectra": monopole_spectra,
        "polar_grid_conv_k1_err": float(grid_conv_k1),
        "chern_ribbon_M3": {
            "M_edge_modes": M_edge,
            "q_lat": q_lat,
            "Ly": Ly,
            "kx": [float(v) for v in kxs],
            "bands": ribbon_bands,
        },
        "honest_scope_fences": [
            "Classical Maxwell/photonic modes simulate the linear 2D Dirac-monopole spatial eigenproblem and Chern edge count c_1 = M, NOT 6D quantum chiral anomalies (tr R^4 = 0, B_2 ^ F^2 Green-Schwarz inflow) or non-Abelian SU(3)xSU(2) gauge interactions.",
            "Photonic polarizations are classical bosonic fields; fermion chirality corresponds strictly to classical circular-polarization / sublattice handedness, not Pauli-Dirac statistics.",
            "Spherical Pancharatnam-Berry gauge fields A_PB are synthetic geometric phases valid in a narrow carrier-frequency band around f_0, not true magnetic monopoles (div B = 0).",
        ],
    }


# ---------------------------------------------------------------------------
# 4. Publication Figures 3 & 4 (300 DPI)
# ---------------------------------------------------------------------------

def make_figure3(catalog: List[Dict[str, Any]], rg_data: Dict[str, Any]) -> Path:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5), dpi=300)

    # Panel (a): Universal 11D M^{m,n} Coupling Trap 2/3 < alpha_3/alpha_2 < 1
    ax = axes[0]
    ts = np.linspace(4.0, 12.0, 200)
    r_curve = 32.0 * (7.0 * ts - 12.0) / (ts**2 * (36.0 - ts))
    ax.plot(ts, r_curve, "-", color="#124E78", lw=2.2, label=r"Universal $M^{m,n}$ curve $\frac{32(7t-12)}{t^2(36-t)}$")
    ax.axhspan(2.0 / 3.0, 1.0, color="#124E78", alpha=0.08, label=r"Universal trap $\frac{2}{3} < \alpha_3/\alpha_2 < 1$")
    for item in catalog:
        col = "#A63446" if item["label"] == "M^{3,2}" else "#2B6E46"
        ms = 8 if item["label"] == "M^{3,2}" else 5
        ax.plot(item["t_star"], item["alpha3_over_alpha2"], "o", color=col, ms=ms, zorder=5)
        offsets = {
            "M^{3,2}": (0.28, 0.014),
            "M^{7,2}": (-0.10, -0.032),
            "M^{5,2}": (0.20, 0.010),
            "M^{5,4}": (0.22, 0.012),
            "M^{3,4}": (-0.25, -0.028),
            "M^{1,2}": (0.05, 0.018),
            "M^{1,4}": (0.08, 0.010),
        }
        dx, dy = offsets.get(item["label"], (0.15, 0.015))
        ax.annotate(f"${item['label']}$", (item["t_star"], item["alpha3_over_alpha2"]),
                    xytext=(item["t_star"] + dx, item["alpha3_over_alpha2"] + dy),
                    fontsize=7.6, color=col)
    ax.plot([4.0, 12.0], [1.0, 2.0 / 3.0], "s", color="#4A5568", ms=5)
    ax.text(4.15, 1.008, r"$S^5\!\times\!S^2\,(t=4)$", fontsize=7.6, color="#4A5568")
    ax.text(10.1, 0.642, r"$\mathbb{CP}^2\!\times\!S^3\,(t=12)$", fontsize=7.6, color="#4A5568")
    ax.set_xlabel(r"O'Neill metric ratio $t = b / a$")
    ax.set_ylabel(r"Gauge coupling ratio $\alpha_3 / \alpha_2$")
    ax.set_title(r"(a) Universal 11D Spin-$M^{m,n}$ Coupling Trap")
    ax.set_xlim(3.6, 12.4)
    ax.set_ylim(0.62, 1.05)
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): PDG 2024 1-Loop SM & MSSM RG Confrontation
    ax = axes[1]
    inp = rg_data["pdg_2024_inputs"]
    MZ = inp["M_Z_GeV"]
    L_grid = np.linspace(0.0, 48.0, 300)
    a2_0, a3_0 = inp["alpha2_inv_MZ"], inp["alpha3_inv_MZ"]
    b_SM = (41.0 / 10.0, -19.0 / 6.0, -7.0)
    b_MSSM = (33.0 / 5.0, 1.0, -3.0)

    # Ratio alpha_3(mu)/alpha_2(mu) = alpha_2^-1(mu) / alpha_3^-1(mu)
    r_SM = (a2_0 - (b_SM[1] / (2.0 * math.pi)) * L_grid) / (a3_0 - (b_SM[2] / (2.0 * math.pi)) * L_grid)
    r_MSSM_mz = (a2_0 - (b_MSSM[1] / (2.0 * math.pi)) * L_grid) / (a3_0 - (b_MSSM[2] / (2.0 * math.pi)) * L_grid)
    # 1 TeV MSSM
    L_s1 = math.log(1000.0 / MZ)
    a2_s1 = a2_0 - (b_SM[1] / (2.0 * math.pi)) * L_s1
    a3_s1 = a3_0 - (b_SM[2] / (2.0 * math.pi)) * L_s1
    r_MSSM_1t = np.where(
        L_grid <= L_s1,
        r_SM,
        (a2_s1 - (b_MSSM[1] / (2.0 * math.pi)) * (L_grid - L_s1))
        / (a3_s1 - (b_MSSM[2] / (2.0 * math.pi)) * (L_grid - L_s1)),
    )

    ax.plot(L_grid, r_SM, "--", color="#A63446", lw=1.9, label=r"1-Loop SM (PDG 2024)")
    ax.plot(L_grid, r_MSSM_mz, "-", color="#124E78", lw=2.0, label=r"1-Loop MSSM ($M_{\mathrm{SUSY}}=M_Z$)")
    ax.plot(L_grid, r_MSSM_1t, "-.", color="#2B6E46", lw=1.8, label=r"1-Loop MSSM ($M_{\mathrm{SUSY}}=1\,\mathrm{TeV}$)")
    ax.axhspan(2.0 / 3.0, 1.0, color="#124E78", alpha=0.08)
    ax.axhline(8.0 / 9.0, color="#B07D2B", lw=1.4, ls=":", label=r"$M^{3,2}$ prediction $\alpha_3/\alpha_2 = 8/9$")
    ax.axvline(inp["L_Pl_red"], color="#4A5568", lw=1.5, ls="--", label=r"$M_{\mathrm{Pl,red}}$ ($L=37.82$)")

    sc = rg_data["scenarios"]
    for key, col in [("PDG2024_MSSM_MZ", "#124E78"), ("PDG2024_MSSM_1TeV", "#2B6E46"), ("PDG2024_SM", "#A63446")]:
        L_hit = sc[key]["r_8_9_M32_crossing"]["L"]
        ax.scatter([L_hit], [8.0 / 9.0], color=col, s=42, zorder=6)

    ax.set_xlabel(r"RG scale $L = \ln(\mu / M_Z)$")
    ax.set_ylabel(r"Running ratio $\alpha_3(\mu) / \alpha_2(\mu)$")
    ax.set_title(r"(b) PDG 2024 1-Loop RG Confrontation ($M^{3,2}$ vs. Planck)")
    ax.set_xlim(25.0, 48.0)
    ax.set_ylim(0.55, 1.35)
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    fig.tight_layout(pad=1.2)
    out_png = FIG_DIR / "fig3_witten_m32_pdg_rg_trap.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def make_figure4(analog: Dict[str, Any]) -> Path:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5), dpi=300)

    # Panel (a): Classical Spherical Photonic Monopole Resonator Spectrum
    ax = axes[0]
    rp = analog["resonator_params"]
    specs = analog["monopole_spectra"]
    Ns = [0, 1, 2, 3, 4]
    for k_idx in range(4):
        freqs = [specs[f"N={N}"]["freqs_GHz"][k_idx] for N in Ns]
        ex_freqs = [
            math.sqrt(rp["f0_GHz"] ** 2 + (rp["f_R_GHz"] ** 2) * specs[f"N={N}"]["exact_lam2_R2"][k_idx])
            for N in Ns
        ]
        col = "#A63446" if k_idx == 0 else "#124E78"
        ax.plot(Ns, freqs, "o", color=col, ms=6, label="Polar solver" if k_idx == 1 else (r"$k=0$ zero-detuning modes ($g_0=N$)" if k_idx == 0 else None))
        ax.plot(Ns, ex_freqs, "--", color=col, lw=1.2, alpha=0.75)

    # Shade N=0 Lichnerowicz curvature gap
    f0 = rp["f0_GHz"]
    f_lich = math.sqrt(f0**2 + 0.5 * rp["f_R_GHz"] ** 2)
    ax.axhspan(f0, f_lich, color="#B07D2B", alpha=0.16, label=r"Lichnerowicz barrier ($\frac{1}{2R^2}$ analog)")
    ax.axhline(f0, color="#A63446", lw=1.0, ls=":")
    for N in [1, 2, 3, 4]:
        ax.text(N, f0 - 0.14, f"$g_0={N}$", ha="center", va="top", fontsize=7.8, color="#A63446")
    ax.set_xlabel(r"Synthetic Pancharatnam--Berry monopole flux $N$")
    ax.set_ylabel(r"Resonator mode frequency $f_{k,N}$ [GHz]")
    ax.set_title(r"(a) Classical Spherical Photonic Monopole Cavity ($R=25\,\mathrm{mm}$)")
    ax.set_xticks(Ns)
    ax.set_ylim(9.75, 11.9)
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): Microwave YIG Chern Waveguide Ribbon (M = 3 chiral edge states)
    ax = axes[1]
    rib = analog["chern_ribbon_M3"]
    kx = np.array(rib["kx"])
    bands = np.array(rib["bands"])
    # Highlight the 3rd bulk gap [-1.60, -0.96] where c_1 = M = 3 chiral edge pairs cross
    ax.axhspan(-1.60, -0.96, color="#A63446", alpha=0.07)
    for b_idx in range(bands.shape[1]):
        y_b = bands[:, b_idx]
        ax.plot(kx / math.pi, y_b, color="#124E78", lw=0.75, alpha=0.65)
        y_gap = np.where((y_b > -1.61) & (y_b < -0.95), y_b, np.nan)
        if np.any(np.isfinite(y_gap)):
            ax.plot(kx / math.pi, y_gap, color="#A63446", lw=1.6, alpha=0.95)
    ax.set_xlabel(r"Waveguide Bloch momentum $k_x / \pi$")
    ax.set_ylabel(r"Normalized detuning $(f - f_0) / J_{\mathrm{hop}}$")
    ax.set_title(r"(b) Microwave Chern Waveguide ($q=11$, $c_1 = M = 3$ Edge Gap)")
    ax.set_xlim(-1.0, 1.0)
    ax.set_ylim(-3.65, -0.70)
    ax.grid(True, alpha=0.25, ls=":")
    ax.text(0.03, 0.16, r"3rd bulk gap hosts $c_1 = M = 3$" + "\nchiral edge-mode pairs",
            transform=ax.transAxes, va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.25", fc="#FDF2F4", ec="#A63446", lw=0.7))

    fig.tight_layout(pad=1.2)
    out_png = FIG_DIR / "fig4_classical_photonic_chern_resonator.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def run_b43() -> Dict[str, Any]:
    sym = run_symbolic_b43_proofs()
    catalog = solve_mpqr_catalog()
    rg = run_pdg_rg_confrontation()
    analog = compute_classical_photonic_chern_analog()
    fig3_path = make_figure3(catalog, rg)
    fig4_path = make_figure4(analog)

    result = {
        "symbolic": sym,
        "spin_mpqr_catalog": catalog,
        "pdg_rg_confrontation": rg,
        "classical_photonic_chern_analog": {
            "resonator_params": analog["resonator_params"],
            "monopole_spectra": analog["monopole_spectra"],
            "polar_grid_conv_k1_err": analog["polar_grid_conv_k1_err"],
            "chern_ribbon_summary": {
                "M_edge_modes": analog["chern_ribbon_M3"]["M_edge_modes"],
                "q_lat": analog["chern_ribbon_M3"]["q_lat"],
                "Ly": analog["chern_ribbon_M3"]["Ly"],
            },
            "honest_scope_fences": analog["honest_scope_fences"],
        },
        "figure3_path": str(fig3_path),
        "figure4_path": str(fig4_path),
    }
    with open(OUT_DIR / "results_b43.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
    return result


if __name__ == "__main__":
    res = run_b43()
    print("B4.3 symbolic all_zero_residuals:", res["symbolic"]["all_zero_residuals"])
    print("B4.3 M^{3,2} entry:", [x for x in res["spin_mpqr_catalog"] if x["label"] == "M^{3,2}"][0])
    sc = res["pdg_rg_confrontation"]["scenarios"]
    for k in ["Lean_benchmark_SM", "Lean_benchmark_MSSM", "PDG2024_SM", "PDG2024_MSSM_MZ", "PDG2024_MSSM_1TeV"]:
        r89 = sc[k]["r_8_9_M32_crossing"]
        print(f"  {k}: L_8/9 = {r89['L']:.4f} +/- {r89['L_1sigma']:.4f}, log10(mu) = {r89['log10_mu_GeV']:.2f}, d_a12 = {r89['alpha1_minus_alpha2_inv']:.2f}")
    print("B4.3 polar grid conv err:", res["classical_photonic_chern_analog"]["polar_grid_conv_k1_err"])
    print("B4.3 N=2 monopole zero modes:", res["classical_photonic_chern_analog"]["monopole_spectra"]["N=2"]["zero_mode_count_verified"])
    print("B4.3 figures:", res["figure3_path"], res["figure4_path"])
