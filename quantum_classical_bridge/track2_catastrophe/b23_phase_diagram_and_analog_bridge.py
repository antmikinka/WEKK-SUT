"""
B2.3: Unified 3-Regime Classical-Quantum Phase Diagram & Macroscopic Quantum
Tunneling (rf-SQUID & Double-Well BEC) Analog Bridge with hbar -> 0 Recovery.

Depends on b21_sympy_spinodal_crossover.py and b22_quantum_tunneling_and_1loop.py.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp

from b21_sympy_spinodal_crossover import (
    Fp_val,
    Qp_val,
    Up_val,
    canonical_omega_sq_at_eq,
    find_maxwell_coexistence,
    find_three_equilibria,
    p_of_t,
    x1_of_t,
    x2_of_t,
)
from b22_quantum_tunneling_and_1loop import CanonicalMap, psi_of_x


# CODATA 2018/2022 exact SI & natural conversion constants
HBAR_SI = 1.054571817e-34      # J*s
KB_SI = 1.380649e-23           # J/K
E_CHARGE_SI = 1.602176634e-19  # C
PHI0_SI = 2.067833848e-15      # Wb (h / 2e)
HBAR_C_EV_M = 1.973269804e-7   # eV*m
KB_EV_K = 8.617333262e-5       # eV/K


# ---------------------------------------------------------------------------
# 1. Exact SymPy Proofs for rf-SQUID and Double-Well BEC Whitney A3 Mappings
# ---------------------------------------------------------------------------

def verify_analog_cusp_sympy() -> Dict[str, Any]:
    """Symbolically prove exact Whitney A3 normal forms for rf-SQUID and BEC."""
    th, bL, phi_ext = sp.symbols("th bL phi_ext", real=True)
    # U_SQ / E_J around phi = pi + th, phi_ext = pi + dphi_ext
    dphi_ext = sp.Symbol("dphi_ext", real=True)
    U_sq = (sp.pi + th - (sp.pi + dphi_ext)) ** 2 / (2 * bL) - sp.cos(sp.pi + th)
    # Expand to 4th order in th around th = 0
    series_sq = sp.series(U_sq, th, 0, 5).removeO()
    d1_sq = sp.simplify(sp.diff(series_sq, th).subs({bL: 1, dphi_ext: 0, th: 0}))
    d2_sq = sp.simplify(sp.diff(series_sq, th, 2).subs({bL: 1, dphi_ext: 0, th: 0}))
    d3_sq = sp.simplify(sp.diff(series_sq, th, 3).subs({bL: 1, dphi_ext: 0, th: 0}))
    d4_sq = sp.simplify(sp.diff(series_sq, th, 4).subs({bL: 1, dphi_ext: 0, th: 0}))

    # Exact rf-SQUID spinodal condition: dU_sq/dphi = 0 and d^2 U_sq / dphi^2 = 0
    # (phi - phi_ext)/bL + sin(phi) = 0 and 1/bL + cos(phi) = 0
    # So cos(phi_s) = -1/bL, sin(phi_s) = +/- sqrt(1 - 1/bL^2), phi_ext_c = phi_s + bL*sin(phi_s)
    phi_s = sp.pi - sp.acos(1 / bL)
    sin_s = sp.sqrt(1 - 1 / bL**2)
    phi_ext_spin = phi_s + bL * sin_s
    # Check dphi_ext_c ~ (2/3)*sqrt(2)*(bL - 1)^(3/2) as bL -> 1^+
    eps = sp.Symbol("eps", positive=True)
    asymp_sq = sp.series(phi_ext_spin.subs(bL, 1 + eps) - sp.pi, eps, 0, 2)
    # Wait: around bL = 1 + eps, acos(1/(1+eps)) = sqrt(2*eps) - ..., let's check leading coeff:
    lead_sq = sp.simplify(sp.limit((phi_ext_spin.subs(bL, 1 + eps) - sp.pi) / (eps ** sp.Rational(3, 2)), eps, 0))

    # Double-well BEC potential: u_BEC(z; Lam, dmu) = -0.5*Lam*z^2 - sqrt(1 - z^2) + dmu*z
    z, Lam, dmu = sp.symbols("z Lam dmu", real=True)
    u_bec = -sp.Rational(1, 2) * Lam * z**2 - sp.sqrt(1 - z**2) + dmu * z
    d1_bec = sp.simplify(sp.diff(u_bec, z).subs({Lam: 1, dmu: 0, z: 0}))
    d2_bec = sp.simplify(sp.diff(u_bec, z, 2).subs({Lam: 1, dmu: 0, z: 0}))
    d3_bec = sp.simplify(sp.diff(u_bec, z, 3).subs({Lam: 1, dmu: 0, z: 0}))
    d4_bec = sp.simplify(sp.diff(u_bec, z, 4).subs({Lam: 1, dmu: 0, z: 0}))

    # Exact BEC spinodal curve: du/dz = -Lam*z + z/sqrt(1-z^2) + dmu = 0, d2u/dz2 = -Lam + (1-z^2)^(-3/2) = 0
    # => 1 - z_s^2 = Lam^(-2/3) => z_s = sqrt(1 - Lam^(-2/3)), dmu_s = (Lam^(2/3) - 1)^(3/2)
    z_s = sp.sqrt(1 - Lam ** (-sp.Rational(2, 3)))
    Lam_pos = sp.Symbol("Lam_pos", positive=True)
    du_dz_bec = sp.diff(u_bec, z)
    d2u_dz2_bec = sp.diff(u_bec, z, 2)
    dmu_spin = (Lam ** sp.Rational(2, 3) - 1) ** sp.Rational(3, 2)
    # Verify d2u/dz2(z_s) = 0 and du/dz(z_s, dmu_spin) = 0 for Lam = 1 + eps > 1
    L1 = 1 + eps
    zs1 = sp.sqrt(1 - L1 ** (-sp.Rational(2, 3)))
    dmu1 = (L1 ** sp.Rational(2, 3) - 1) ** sp.Rational(3, 2)
    bec_d2_res = sp.simplify(d2u_dz2_bec.subs({Lam: L1, z: zs1}))
    bec_d1_res = sp.simplify(du_dz_bec.subs({Lam: L1, z: zs1, dmu: dmu1}))

    residuals = {
        "squid_cusp_d1": str(d1_sq),
        "squid_cusp_d2": str(d2_sq),
        "squid_cusp_d3": str(d3_sq),
        "squid_cusp_d4_minus_1": str(d4_sq - 1),
        "bec_cusp_d1": str(d1_bec),
        "bec_cusp_d2": str(d2_bec),
        "bec_cusp_d3": str(d3_bec),
        "bec_cusp_d4_minus_3": str(d4_bec - 3),
        "bec_spinodal_d2_res": str(bec_d2_res),
        "bec_spinodal_d1_res": str(bec_d1_res),
    }
    return {
        "residuals": residuals,
        "all_zero_residuals": all(v == "0" for v in residuals.values()),
        "squid_spinodal_leading_coeff": str(lead_sq),
    }


# ---------------------------------------------------------------------------
# 2. Unified 3-Regime Phase Diagram for WEKK-SUT (t = 0.5 & wedge)
# ---------------------------------------------------------------------------

def build_wekk_3regime_phase_diagram(sv: float = 1.0) -> Dict[str, Any]:
    """Compute exact 3-regime phase boundaries across (p, R, T) for ell = 50 um, S = 1."""
    m_psi_eV = HBAR_C_EV_M / 50e-6
    omega0_eV = m_psi_eV * np.sqrt((3.0 + sv) / 2.0)

    # (a) Along the wedge t in [0.05, 0.90] at Maxwell coexistence R_c(p)
    wedge_boundary = []
    for t_val in np.linspace(0.05, 0.90, 18):
        bm = find_maxwell_coexistence(float(t_val))
        p = bm["p"]
        w_top = np.sqrt(-canonical_omega_sq_at_eq(p, bm["xtop_c"], sv))
        w_L = np.sqrt(canonical_omega_sq_at_eq(p, bm["xL_c"], sv))
        T0_hat = w_top / (2.0 * np.pi)
        T0_K = (omega0_eV * T0_hat) / KB_EV_K
        wedge_boundary.append(
            {
                "t": float(t_val),
                "p": float(p),
                "R_minus": bm["R_minus"],
                "R_c": bm["R_c"],
                "R_plus": bm["R_plus"],
                "barrier_c": bm["barrier_c"],
                "omega_top_hat": float(w_top),
                "omega_L_hat": float(w_L),
                "T0_hat_at_Rc": float(T0_hat),
                "T0_K_50um": float(T0_K),
            }
        )

    # (b) Detailed (R, T) slice at flagship t = 0.5 (p = 64/31)
    bm05 = find_maxwell_coexistence(0.5)
    p05 = bm05["p"]
    x1_05, x2_05 = bm05["x1"], bm05["x2"]
    Rm05, Rc05, Rp05 = bm05["R_minus"], bm05["R_c"], bm05["R_plus"]
    cmap = CanonicalMap(sv=sv)

    R_slice = []
    # Dense near both spinodal endpoints so T0(R) -> 0 cleanly at R_- and R_+
    eps_edge = np.geomspace(1e-9, 1e-2, 14) * (Rp05 - Rm05)
    R_grid = np.unique(np.concatenate([
        Rm05 + eps_edge,
        np.linspace(Rm05 + 0.01 * (Rp05 - Rm05), Rp05 - 0.01 * (Rp05 - Rm05), 33),
        Rp05 - eps_edge[::-1],
    ]))
    for R in R_grid:
        xL, xtop, xH = find_three_equilibria(p05, float(R), x1_05, x2_05)
        w_top = np.sqrt(-canonical_omega_sq_at_eq(p05, xtop, sv))
        w_L = np.sqrt(canonical_omega_sq_at_eq(p05, xL, sv))
        w_H = np.sqrt(canonical_omega_sq_at_eq(p05, xH, sv))
        # Metastable branch is low-x for R >= R_c, high-x for R < R_c
        if R >= Rc05:
            dU = Up_val(p05, float(R), xtop) - Up_val(p05, float(R), xL)
            w_meta = w_L
            branch = "low-x_metastable"
        else:
            dU = Up_val(p05, float(R), xtop) - Up_val(p05, float(R), xH)
            w_meta = w_H
            branch = "high-x_metastable"
        T0_hat = w_top / (2.0 * np.pi)
        T0_K = (omega0_eV * T0_hat) / KB_EV_K
        # Also compute Kramers-vs-1D-instanton ratio at T0: (Delta U / T0_hat) vs S_B^{(1D)}
        R_slice.append(
            {
                "R": float(R),
                "branch": branch,
                "barrier_dU": float(dU),
                "omega_meta_hat": float(w_meta),
                "omega_top_hat": float(w_top),
                "T0_hat": float(T0_hat),
                "T0_K_50um": float(T0_K),
            }
        )

    return {
        "ell_benchmark_m": 50e-6,
        "m_psi_eV": float(m_psi_eV),
        "omega0_eV": float(omega0_eV),
        "wedge_coexistence_T0": wedge_boundary,
        "t05_RT_slice": R_slice,
    }


# ---------------------------------------------------------------------------
# 3. Quantitative rf-SQUID MQT & Double-Well BEC Analog Bridges
# ---------------------------------------------------------------------------

def build_rf_squid_analog() -> Dict[str, Any]:
    """
    Explicit Nb/Al-AlOx-Al rf-SQUID MQT analog mapped onto the A3 cusp wedge.
    Parameters: I_c = 2.0 uA, L = 250 pH (beta_L = 1.519 > 1), C = 80 fF.
    """
    Ic = 2.0e-6
    L = 250.0e-12
    C = 80.0e-15
    EJ = PHI0_SI * Ic / (2.0 * np.pi)
    beta_L = 2.0 * np.pi * L * Ic / PHI0_SI
    M_sq = C * (PHI0_SI / (2.0 * np.pi)) ** 2
    omega_J = np.sqrt(EJ / M_sq)  # plasma frequency scale sqrt(2*pi*Ic / (C*Phi0))
    hbar_eff_sq = HBAR_SI / np.sqrt(EJ * M_sq)  # dimensionless hbar_eff = hbar*omega_J / EJ

    # Spinodal critical external flux offset from pi:
    phi_s = np.pi - np.arccos(1.0 / beta_L)
    dphi_ext_crit = (phi_s + beta_L * np.sin(phi_s)) - np.pi  # positive upper fold

    # Compute barrier, omega_top, T0, and 1D WKB bounce across detuning f in [0, 0.99]
    sweep = []
    for frac in np.linspace(0.0, 0.98, 25):
        dphi_ext = frac * dphi_ext_crit
        phi_ext = np.pi + dphi_ext

        # Equilibria of dU/dphi = (phi - phi_ext)/beta_L + sin(phi) = 0
        # Left well in (0, phi_s), top in (phi_s, pi + arccos(1/beta_L)), right well in (pi + arccos(1/beta_L), 2*pi)
        phi_top_max = np.pi + np.arccos(1.0 / beta_L)
        phi_L = opt.brentq(lambda ph: (ph - phi_ext) / beta_L + np.sin(ph), 0.01, phi_s, xtol=1e-13)
        phi_top = opt.brentq(lambda ph: (ph - phi_ext) / beta_L + np.sin(ph), phi_s, phi_top_max, xtol=1e-13)
        phi_R = opt.brentq(lambda ph: (ph - phi_ext) / beta_L + np.sin(ph), phi_top_max, 2.0 * np.pi - 0.01, xtol=1e-13)

        def u_dimless(ph: np.ndarray | float) -> np.ndarray | float:
            return ((ph - phi_ext) ** 2) / (2.0 * beta_L) - np.cos(ph)

        dU_dimless = float(u_dimless(phi_top) - u_dimless(phi_L))
        w_meta = omega_J * np.sqrt(1.0 / beta_L + np.cos(phi_L))
        w_top = omega_J * np.sqrt(-(1.0 / beta_L + np.cos(phi_top)))
        T0_K = HBAR_SI * w_top / (2.0 * np.pi * KB_SI)

        # WKB bounce action S_B / hbar for escape from phi_L at base energy u_L:
        u_L = float(u_dimless(phi_L))
        if frac == 0.0:
            phi_exit = phi_R
        else:
            phi_exit = opt.brentq(lambda ph: float(u_dimless(ph)) - u_L, phi_top, phi_R, xtol=1e-13)
        gl_x, gl_w = np.polynomial.legendre.leggauss(96)
        mid = 0.5 * (phi_L + phi_exit)
        half = 0.5 * (phi_exit - phi_L)
        S_dimless = float(2.0 * half * np.sum(gl_w * np.sqrt(np.maximum(2.0 * (u_dimless(mid + half * gl_x) - u_L), 0.0))))
        S_B_over_hbar = S_dimless / hbar_eff_sq

        # Escape rates at T = 20 mK (MQT) and T = 300 mK (Kramers)
        Gamma_MQT_s = (w_meta / (2.0 * np.pi)) * np.exp(-S_B_over_hbar)
        Gamma_Kr_300mK_s = (w_meta / (2.0 * np.pi)) * np.exp(-(dU_dimless * EJ) / (KB_SI * 0.300))

        sweep.append(
            {
                "frac_crit": float(frac),
                "dphi_ext_rad": float(dphi_ext),
                "dU_over_EJ": dU_dimless,
                "dU_over_kB_K": float(dU_dimless * EJ / KB_SI),
                "omega_meta_GHz": float(w_meta / (2.0 * np.pi * 1e9)),
                "omega_top_GHz": float(w_top / (2.0 * np.pi * 1e9)),
                "T0_mK": float(T0_K * 1e3),
                "S_B_over_hbar": float(S_B_over_hbar),
                "Gamma_MQT_Hz": float(Gamma_MQT_s),
                "Gamma_Kr_300mK_Hz": float(Gamma_Kr_300mK_s),
            }
        )

    # Exact hbar -> 0 Maxwell coexistence recovery test in rf-SQUID:
    # Perturb beta_L asymmetry? No, symmetric cos(phi) has exact phi_ext_c = pi, whereas adding tiny 2nd harmonic
    # or asymmetric inductance shifts wells, OR in our asymmetric WEKK-SUT / tilted BEC we test hbar -> 0!
    # For rf-SQUID with small 2nd harmonic eps_2 * sin(2*phi) breaking Z2 symmetry around phi = pi:
    eps2 = 0.08
    # Classical coexistence phi_ext_c where min_L == min_R:
    def sq_asym_gap(pext: float) -> float:
        def u_as(ph: float) -> float:
            return ((ph - pext) ** 2) / (2.0 * beta_L) - np.cos(ph) - eps2 * np.sin(2.0 * ph)

        pL = opt.minimize_scalar(u_as, bounds=(0.1, phi_s), method="bounded").x
        pR = opt.minimize_scalar(u_as, bounds=(np.pi + 0.2, 2 * np.pi - 0.1), method="bounded").x
        return u_as(pR) - u_as(pL)

    phi_ext_c_asym = opt.brentq(sq_asym_gap, np.pi - 0.5, np.pi + 0.5, xtol=1e-13)
    # Solve 1D Schrodinger avoided crossing for decreasing hbar_eff in [0.18, 0.12, 0.08, 0.05]
    phi_grid = np.linspace(-0.5, 2 * np.pi + 0.5, 900)
    dph = phi_grid[1] - phi_grid[0]
    hbar_recovery = []
    for hb in [0.18, 0.12, 0.08, 0.05]:
        def gap_sq(pext: float) -> float:
            V = ((phi_grid - pext) ** 2) / (2.0 * beta_L) - np.cos(phi_grid) - eps2 * np.sin(2.0 * phi_grid)
            diag = (hb**2) / (dph**2) + V
            off = -0.5 * (hb**2) / (dph**2) * np.ones(len(phi_grid) - 1)
            ev = la.eigh_tridiagonal(diag, off, select="i", select_range=(0, 1), eigvals_only=True)
            return float(ev[1] - ev[0])

        res = opt.minimize_scalar(gap_sq, bounds=(phi_ext_c_asym - 0.15, phi_ext_c_asym + 0.15), method="bounded", options={"xatol": 1e-10})
        hbar_recovery.append(
            {
                "hbar_eff": float(hb),
                "phi_ext_res": float(res.x),
                "phi_ext_classical_Rc": float(phi_ext_c_asym),
                "abs_err_from_Maxwell": float(abs(res.x - phi_ext_c_asym)),
                "splitting_min": float(res.fun),
            }
        )

    return {
        "device_params": {
            "Ic_uA": float(Ic * 1e6),
            "L_pH": float(L * 1e12),
            "C_fF": float(C * 1e15),
            "beta_L": float(beta_L),
            "EJ_over_kB_K": float(EJ / KB_SI),
            "omega_J_over_2pi_GHz": float(omega_J / (2.0 * np.pi * 1e9)),
            "hbar_eff_squid": float(hbar_eff_sq),
            "dphi_ext_crit_rad": float(dphi_ext_crit),
        },
        "sweep": sweep,
        "hbar_to_zero_maxwell_recovery": hbar_recovery,
    }


def build_bec_double_well_analog() -> Dict[str, Any]:
    """
    Two-mode Bose-Hubbard / Double-Well BEC (87Rb) with exact hbar_eff = 1/N -> 0 recovery.
    H_BH / (2J) = -(Lam / (2*N)) * (n_L - n_R)^2 / N - (a_L^dag a_R + a_R^dag a_L)/(2N) + (dmu/2)*(n_L - n_R)/N.
    In Schwinger spin representation S_z = (n_L - n_R)/2, z = 2 S_z / N in [-1, 1]:
    Classical limit (N -> inf): u_BEC(z) = -0.5*Lam*z^2 - sqrt(1 - z^2) + dmu*z.
    """
    Lam = 1.6  # inside bistable cusp wedge (Lam > Lam_* = 1)
    dmu_crit = (Lam ** (2.0 / 3.0) - 1.0) ** 1.5
    # Exact classical barrier & omega_top at dmu = 0 (symmetric coexistence) and dmu = 0.5*dmu_crit
    z_m = np.sqrt(1.0 - 1.0 / (Lam**2))  # stationary point du/dz = -Lam*z + z/sqrt(1-z^2) = 0 => sqrt(1-z^2) = 1/Lam
    u_min_0 = -0.5 * Lam * (z_m**2) - np.sqrt(1.0 - z_m**2)
    u_top_0 = -1.0
    barrier_0 = float(u_top_0 - u_min_0)
    # Effective kinetic mass in z from canonical momentum conjugate to z: [z, phi] = 2i/N -> hbar_eff = 1/N
    # Small-amplitude Josephson plasma frequency around z=0: omega_top = 2*J * sqrt(Lam - 1) (in units of 2J, sqrt(Lam - 1))

    # Quantum Bose-Hubbard avoided crossing for asymmetric tilt/asymmetry?
    # Add small interaction asymmetry eps_u * z^3 (breaking Z2 symmetry) to test non-trivial Maxwell coexistence dmu_eq != 0!
    eps_u = 0.12

    def u_bec_asym(zv: float, dmu: float) -> float:
        return -0.5 * Lam * (zv**2) - np.sqrt(max(1.0 - zv**2, 0.0)) + dmu * zv + eps_u * (zv**3)

    def gap_bec_cl(dmu: float) -> float:
        zL = opt.minimize_scalar(lambda z: u_bec_asym(z, dmu), bounds=(-0.99, -0.05), method="bounded").x
        zR = opt.minimize_scalar(lambda z: u_bec_asym(z, dmu), bounds=(0.05, 0.99), method="bounded").x
        return u_bec_asym(zR, dmu) - u_bec_asym(zL, dmu)

    dmu_eq_classical = float(opt.brentq(gap_bec_cl, -0.3, 0.3, xtol=1e-13))

    # Solve exact (N+1)x(N+1) Bose-Hubbard Hamiltonian divided by (2*J*N) as N increases (hbar_eff = 1/N -> 0):
    N_list = [20, 40, 80, 160, 320]
    bec_recovery = []
    for N in N_list:
        m_vals = np.arange(-N / 2.0, N / 2.0 + 1.0)
        z_vals = 2.0 * m_vals / N
        # Off-diagonal tunneling <m+1 | -(a_L^dag a_R + a_R^dag a_L)/(2N) | m> = -sqrt((N/2-m)(N/2+m+1)) / N
        # Wait: standard J*(a_L^dag a_R + a_R^dag a_L) / (2*J*N) has factor 0.5/N * sqrt(...) -> for z=0, -1!
        # Check: at z=0 (m=0), sqrt((N/2)(N/2+1)) / N -> 0.5, times 2 (since 2*J*S_x / (2*J*N) = S_x / N? Wait: S_x = (a_L^dag a_R + a_R^dag a_L)/2 -> H_tun = -2 J S_x, so H_tun/(J*N) = -2 S_x / N = -(a_L^dag a_R + a_R^dag a_L)/N!)
        # Check at m=0: <1|S_x|0> + <-1|S_x|0> -> eigenvalue of -2 S_x / N at m=0 is -2*(N/2)/N = -1, matching -sqrt(1-z^2) = -1!
        m_sub = m_vals[:-1]
        off = -np.sqrt((N / 2.0 - m_sub) * (N / 2.0 + m_sub + 1.0)) / N

        def gap_bh(dmu: float) -> float:
            diag = -0.5 * Lam * (z_vals**2) + dmu * z_vals + eps_u * (z_vals**3)
            ev = la.eigh_tridiagonal(diag, off, select="i", select_range=(0, 1), eigvals_only=True)
            return float(ev[1] - ev[0])

        res = opt.minimize_scalar(gap_bh, bounds=(dmu_eq_classical - 0.1, dmu_eq_classical + 0.1), method="bounded", options={"xatol": 1e-11})
        bec_recovery.append(
            {
                "N_atoms": int(N),
                "hbar_eff_1_over_N": float(1.0 / N),
                "dmu_res": float(res.x),
                "dmu_classical_Maxwell": dmu_eq_classical,
                "abs_err_from_Maxwell": float(abs(res.x - dmu_eq_classical)),
                "tunneling_gap": float(res.fun),
            }
        )

    return {
        "Lam": float(Lam),
        "dmu_spinodal_crit": float(dmu_crit),
        "symmetric_barrier": barrier_0,
        "eps_asymmetry": float(eps_u),
        "dmu_classical_Maxwell": dmu_eq_classical,
        "hbar_to_zero_N_scaling": bec_recovery,
    }


def main() -> None:
    sym_analog = verify_analog_cusp_sympy()
    wekk_pd = build_wekk_3regime_phase_diagram(sv=1.0)
    squid = build_rf_squid_analog()
    bec = build_bec_double_well_analog()

    out = {
        "symbolic_analog_proofs": sym_analog,
        "wekk_3regime_phase_diagram": wekk_pd,
        "rf_squid_analog": squid,
        "bec_double_well_analog": bec,
    }
    out_path = Path(__file__).resolve().parent / "results_b23.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("B2.3 Symbolic analog all_zero_residuals:", sym_analog["all_zero_residuals"])
    print("rf-SQUID beta_L:", squid["device_params"]["beta_L"], "T0 at dphi=0:", squid["sweep"][0]["T0_mK"], "mK")
    print("rf-SQUID hbar->0 errors:", [(r["hbar_eff"], round(r["abs_err_from_Maxwell"], 6)) for r in squid["hbar_to_zero_maxwell_recovery"]])
    print("BEC N->inf (hbar=1/N->0) errors:", [(r["N_atoms"], round(r["abs_err_from_Maxwell"], 6)) for r in bec["hbar_to_zero_N_scaling"]])


if __name__ == "__main__":
    main()
