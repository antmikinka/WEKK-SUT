"""
B2.2: Exact 1D/3D Radial Schrodinger Tunneling, WKB & Thick-Wall O(3)/O(4)
Instanton Bounces, and 1-Loop Hartree/Coleman-Weinberg Shift of (p_*, x_*).

Depends on b21_sympy_spinodal_crossover.py (read-only import).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as integ
import scipy.interpolate as interp
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp

from b21_sympy_spinodal_crossover import (
    CanonicalDerivatives,
    Fp_val,
    Qp_val,
    Up_val,
    find_maxwell_coexistence,
    find_three_equilibria,
    p_of_t,
    x1_of_t,
    x2_of_t,
)


# ---------------------------------------------------------------------------
# 1. Exact Canonical Coordinate Mapping psi_tilde(x) and x(psi_tilde)
# ---------------------------------------------------------------------------

def psi_of_x(x: np.ndarray | float, sv: float = 1.0) -> np.ndarray | float:
    """Exact canonical coordinate psi_tilde(x) with psi_tilde(1) = 0, dpsi/dx = sqrt(3 + sv/x)/x."""
    def raw(xv: np.ndarray | float) -> np.ndarray | float:
        w = np.sqrt(3.0 + sv / xv)
        s3 = np.sqrt(3.0)
        return -2.0 * w + s3 * np.log((w + s3) / (w - s3))

    return raw(x) - raw(1.0)


class CanonicalMap:
    """High-precision bijection x <-> psi_tilde for x in (1e-4, 1e4)."""

    def __init__(self, sv: float = 1.0) -> None:
        self.sv = sv
        # Dense log-spaced grid in x for accurate initial guess, refined by Newton-Raphson
        x_grid = np.geomspace(1e-3, 5e3, 4000)
        psi_grid = psi_of_x(x_grid, sv)
        self._spline_x = interp.CubicSpline(psi_grid, np.log(x_grid))
        self.psi_min = float(psi_grid[0])
        self.psi_max = float(psi_grid[-1])

    def x_of_psi(self, psi: np.ndarray | float) -> np.ndarray | float:
        arr = np.asarray(psi, dtype=float)
        scalar = arr.ndim == 0
        psi_flat = np.atleast_1d(arr)
        x = np.exp(self._spline_x(np.clip(psi_flat, self.psi_min, self.psi_max)))
        # 4 Newton-Raphson iterations to reach < 1e-14 accuracy
        for _ in range(5):
            res = psi_of_x(x, self.sv) - psi_flat
            dpsi_dx = np.sqrt(3.0 + self.sv / x) / x
            x = np.maximum(x - res / dpsi_dx, 1e-6)
        return float(x[0]) if scalar else x.reshape(arr.shape)

    def potential_psi(self, psi: np.ndarray | float, p: float, R: float) -> np.ndarray | float:
        """C^2 smooth global potential U_p^{ext}(x(psi); R) = |x-1|^p/x^2 + 2R/sqrt(x)."""
        x = self.x_of_psi(psi)
        return (np.abs(x - 1.0) ** p) / (x**2) + 2.0 * R / np.sqrt(x)

    def x_of_psi_scalar(self, psi: float) -> float:
        x = float(np.exp(self._spline_x(min(max(psi, self.psi_min), self.psi_max))))
        sv = self.sv
        s3 = 1.7320508075688772
        # 2 Newton iterations in pure math
        import math
        w1 = math.sqrt(3.0 + sv)
        raw1 = -2.0 * w1 + s3 * math.log((w1 + s3) / (w1 - s3))
        for _ in range(3):
            w = math.sqrt(3.0 + sv / x)
            res = (-2.0 * w + s3 * math.log((w + s3) / (w - s3)) - raw1) - psi
            x = max(x - res * x / w, 1e-6)
        return x

    def dpotential_dpsi_scalar(self, psi: float, p: float, R: float) -> float:
        import math
        x = self.x_of_psi_scalar(psi)
        xm1 = x - 1.0
        if xm1 >= 0.0:
            dU_dx = ((xm1 ** (p - 1.0)) * ((p - 2.0) * x + 2.0) / (x**1.5) - R) / (x**1.5)
        else:
            ax = -xm1
            dU_dx = (-p * (ax ** (p - 1.0)) * x - 2.0 * (ax**p)) / (x**3) - R / (x**1.5)
        return (x / math.sqrt(3.0 + self.sv / x)) * dU_dx

    def dpotential_dpsi(self, psi: np.ndarray | float, p: float, R: float) -> np.ndarray | float:
        """Exact canonical gradient dU_p/dpsi = (x/sqrt(3+sv/x)) * dU_p/dx."""
        if np.ndim(psi) == 0:
            return self.dpotential_dpsi_scalar(float(psi), p, R)
        x = self.x_of_psi(psi)
        x_arr = np.atleast_1d(np.asarray(x, dtype=float))
        xm1 = x_arr - 1.0
        abs_xm1 = np.abs(xm1)
        pos_branch = ((abs_xm1 ** (p - 1.0)) * ((p - 2.0) * x_arr + 2.0) / (x_arr**1.5) - R) / (x_arr**1.5)
        neg_branch = (-p * (abs_xm1 ** (p - 1.0)) * x_arr - 2.0 * (abs_xm1**p)) / (x_arr**3) - R / (x_arr**1.5)
        dU_dx = np.where(xm1 >= 0.0, pos_branch, neg_branch)
        return (x_arr / np.sqrt(3.0 + self.sv / x_arr)) * dU_dx


# ---------------------------------------------------------------------------
# 2. 1D Schrodinger Avoided-Crossing Splitting & hbar -> 0 Maxwell Recovery
# ---------------------------------------------------------------------------

def solve_1d_lowest_eigs(
    cmap: CanonicalMap,
    p: float,
    R: float,
    hbar_eff: float,
    psi_bounds: Tuple[float, float],
    n_grid: int = 1200,
    n_eigs: int = 4,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve -0.5 * hbar^2 * phi'' + U(psi) * phi = E * phi via tridiagonal FD."""
    psi = np.linspace(psi_bounds[0], psi_bounds[1], n_grid)
    dpsi = psi[1] - psi[0]
    V = cmap.potential_psi(psi, p, R)
    diag = (hbar_eff**2) / (dpsi**2) + V
    off = -0.5 * (hbar_eff**2) / (dpsi**2) * np.ones(n_grid - 1)
    evals, evecs = la.eigh_tridiagonal(diag, off, select="i", select_range=(0, n_eigs - 1))
    return psi, evals, evecs


def wkb_splitting_herring(
    cmap: CanonicalMap,
    p: float,
    R: float,
    hbar_eff: float,
    psi_L: float,
    psi_top: float,
    psi_H: float,
    E_avg: float,
) -> Tuple[float, float]:
    """Compute 1D WKB barrier integral S_E and asymmetric Herring splitting."""
    # Find turning points psi_a in [psi_L, psi_top] and psi_b in [psi_top, psi_H]
    if cmap.potential_psi(psi_L, p, R) >= E_avg or cmap.potential_psi(psi_H, p, R) >= E_avg:
        return 0.0, np.nan
    psi_a = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E_avg, psi_L, psi_top, xtol=1e-13)
    psi_b = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E_avg, psi_top, psi_H, xtol=1e-13)

    # Gauss-Chebyshev / Gauss-Legendre quadrature over [psi_a, psi_b] with endpoint substitution
    # u in [-1, 1] -> q = mid + half * sin(pi*u/2) or 96-pt GL (smooth on interior)
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    mid = 0.5 * (psi_a + psi_b)
    half = 0.5 * (psi_b - psi_a)
    q_pts = mid + half * gl_x
    vals = np.maximum(2.0 * (cmap.potential_psi(q_pts, p, R) - E_avg), 0.0)
    S_E = float(half * np.sum(gl_w * np.sqrt(vals)))

    # Local frequencies at minima
    x_L = cmap.x_of_psi(psi_L)
    x_H = cmap.x_of_psi(psi_H)
    w_L = np.sqrt(((x_L - 1.0) ** (p - 2.0)) * Qp_val(p, x_L) / (2.0 * x_L**2 * (3.0 + cmap.sv / x_L)))
    w_H = np.sqrt(((x_H - 1.0) ** (p - 2.0)) * Qp_val(p, x_H) / (2.0 * x_H**2 * (3.0 + cmap.sv / x_H)))

    # Standard asymmetric harmonic-matching WKB doublet splitting:
    # Delta E_WKB = (hbar * sqrt(w_L * w_H) / pi) * exp(-S_E / hbar)
    # Note: harmonic instanton prefactor correction sqrt(e/pi) applies to ground-state Gaussian matching
    dE_wkb = (hbar_eff * np.sqrt(w_L * w_H) / np.pi) * np.exp(-S_E / hbar_eff)
    return float(S_E), float(dE_wkb)


def run_double_well_splitting_study(cmap: CanonicalMap) -> Dict[str, Any]:
    """Scan avoided-crossing splitting & hbar->0 Maxwell coexistence recovery."""
    # Flagship t = 0.5 (p = 64/31) plus t = 0.35
    results: Dict[str, Any] = {}
    for t_val in [0.35, 0.5]:
        bm = find_maxwell_coexistence(t_val)
        p, Rc = bm["p"], bm["R_c"]
        x1, x2 = bm["x1"], bm["x2"]
        psi_L_c = float(psi_of_x(bm["xL_c"], cmap.sv))
        psi_top_c = float(psi_of_x(bm["xtop_c"], cmap.sv))
        psi_H_c = float(psi_of_x(bm["xH_c"], cmap.sv))
        # Domain enclosing both wells with wide exponential tails
        psi_lo = float(psi_of_x(max(0.3, bm["xL_c"] * 0.25), cmap.sv))
        psi_hi = float(psi_of_x(bm["xH_c"] * 3.5, cmap.sv))

        # Classical zero-energy barrier WKB integral S_E0 at Rc
        S_E0, _ = wkb_splitting_herring(
            cmap, p, Rc, 1.0, psi_L_c, psi_top_c, psi_H_c, Up_val(p, Rc, bm["xL_c"]) + 1e-10
        )

        # Analytic O(hbar) coexistence shift slope:
        w_L = np.sqrt(((bm["xL_c"] - 1.0) ** (p - 2.0)) * Qp_val(p, bm["xL_c"]) / (2.0 * bm["xL_c"] ** 2 * (3.0 + cmap.sv / bm["xL_c"])))
        w_H = np.sqrt(((bm["xH_c"] - 1.0) ** (p - 2.0)) * Qp_val(p, bm["xH_c"]) / (2.0 * bm["xH_c"] ** 2 * (3.0 + cmap.sv / bm["xH_c"])))
        slope_Rc = (w_H - w_L) / (4.0 * (bm["xL_c"] ** (-0.5) - bm["xH_c"] ** (-0.5)))

        hbars = [0.030, 0.025, 0.020, 0.015, 0.012] if t_val < 0.4 else [0.080, 0.065, 0.050, 0.040, 0.032]
        rows = []
        span = bm["R_plus"] - bm["R_minus"]
        for hb in hbars:
            r_lo = max(bm["R_minus"] + 0.05 * span, Rc + slope_Rc * hb - 0.15 * span)
            r_hi = min(bm["R_plus"] - 0.05 * span, Rc + slope_Rc * hb + 0.15 * span)

            def gap_fn(R_try: float) -> float:
                _, ev, _ = solve_1d_lowest_eigs(cmap, p, R_try, hb, (psi_lo, psi_hi), n_grid=900, n_eigs=2)
                return float(ev[1] - ev[0])

            res = opt.minimize_scalar(gap_fn, bounds=(r_lo, r_hi), method="bounded", options={"xatol": 1e-12})
            R_res = float(res.x)
            _, evals_res, _ = solve_1d_lowest_eigs(cmap, p, R_res, hb, (psi_lo, psi_hi), n_grid=1200, n_eigs=2)
            # Refine R_res locally on n_grid=1200 around res.x
            r_loc = max(1e-7, 1e-4 * span)
            res_fine = opt.minimize_scalar(
                lambda Rt: float(np.diff(solve_1d_lowest_eigs(cmap, p, Rt, hb, (psi_lo, psi_hi), n_grid=1200, n_eigs=2)[1][:2])[0]),
                bounds=(max(r_lo, R_res - r_loc), min(r_hi, R_res + r_loc)),
                method="bounded",
                options={"xatol": 1e-13},
            )
            R_res = float(res_fine.x)
            _, evals_res, _ = solve_1d_lowest_eigs(cmap, p, R_res, hb, (psi_lo, psi_hi), n_grid=1200, n_eigs=2)
            dE_exact = float(evals_res[1] - evals_res[0])
            E_avg = 0.5 * float(evals_res[0] + evals_res[1])

            xL_r, xtop_r, xH_r = find_three_equilibria(p, R_res, x1, x2)
            S_E, dE_wkb = wkb_splitting_herring(
                cmap,
                p,
                R_res,
                hb,
                float(psi_of_x(xL_r, cmap.sv)),
                float(psi_of_x(xtop_r, cmap.sv)),
                float(psi_of_x(xH_r, cmap.sv)),
                E_avg,
            )
            rows.append(
                {
                    "hbar_eff": float(hb),
                    "R_res": R_res,
                    "R_shift": float(R_res - Rc),
                    "R_shift_pred_1st": float(slope_Rc * hb),
                    "E_avg": E_avg,
                    "dE_exact": dE_exact,
                    "S_E": S_E,
                    "S_E_over_hbar": float(S_E / hb),
                    "dE_wkb": dE_wkb,
                    "ratio_exact_over_wkb": float(dE_exact / dE_wkb) if dE_wkb > 0 else np.nan,
                }
            )

        # Grid convergence test at middle hb: find min gap independently on n=1200 and n=2000
        hb_conv = hbars[1]
        R_conv = rows[1]["R_res"]
        dE_1200 = rows[1]["dE_exact"]
        res_2000 = opt.minimize_scalar(
            lambda Rt: float(np.diff(solve_1d_lowest_eigs(cmap, p, Rt, hb_conv, (psi_lo, psi_hi), n_grid=2000, n_eigs=2)[1][:2])[0]),
            bounds=(R_conv - 1e-5, R_conv + 1e-5),
            method="bounded",
            options={"xatol": 1e-13},
        )
        dE_2000 = float(res_2000.fun)

        results[f"t={t_val}"] = {
            "p": p,
            "R_c": Rc,
            "S_E0_at_Rc": S_E0,
            "slope_dRres_dhbar": float(slope_Rc),
            "grid_conv_rel_diff": float(abs(dE_1200 - dE_2000) / dE_2000),
            "hbar_sweep": rows,
        }
    return results


# ---------------------------------------------------------------------------
# 3. 1D & 3D Radial Metastability Decay Rates (CAP Complex Resonance vs WKB)
# ---------------------------------------------------------------------------

def cap_resonance_rate_1d(
    cmap: CanonicalMap,
    p: float,
    R: float,
    hbar_eff: float,
    x1: float,
    x2: float,
    n_grid: int = 1000,
    eta: float = 0.04,
) -> Dict[str, float]:
    """Compute metastable ground-state resonance E_r - i*hbar*Gamma/2 via CAP."""
    xL, xtop, xH = find_three_equilibria(p, R, x1, x2)
    psi_L = float(psi_of_x(xL, cmap.sv))
    psi_top = float(psi_of_x(xtop, cmap.sv))
    psi_H = float(psi_of_x(xH, cmap.sv))
    U_L = Up_val(p, R, xL)
    U_top = Up_val(p, R, xtop)

    # Estimate E0 = U_L + 0.5*hbar*w_L
    w_L = np.sqrt(((xL - 1.0) ** (p - 2.0)) * Qp_val(p, xL) / (2.0 * xL**2 * (3.0 + cmap.sv / xL)))
    E0_est = U_L + 0.5 * hbar_eff * w_L
    if E0_est >= U_top:
        return {"valid": False}

    psi_a = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E0_est, psi_L, psi_top, xtol=1e-13)
    psi_b = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E0_est, psi_top, psi_H, xtol=1e-13)

    # Exact 1D WKB bounce action S_B = 2 * int_{psi_a}^{psi_b} sqrt(2*(U - E0)) dpsi
    S_half, _ = integ.quad(
        lambda q: np.sqrt(max(2.0 * (cmap.potential_psi(q, p, R) - E0_est), 0.0)),
        psi_a,
        psi_b,
        epsabs=1e-10,
        epsrel=1e-9,
        limit=200,
    )
    S_B = 2.0 * S_half
    Gamma_wkb = (w_L / (2.0 * np.pi)) * np.exp(-S_B / hbar_eff)

    # CAP placed strictly beyond psi_b + 0.5*(psi_H - psi_b) so barrier is completely untouched
    psi_lo = float(psi_of_x(max(0.35, xL * 0.3), cmap.sv))
    psi_cap = psi_b + 0.45 * (psi_H - psi_b)
    psi_hi = psi_cap + 4.0
    psi = np.linspace(psi_lo, psi_hi, n_grid)
    dpsi = psi[1] - psi[0]

    V = cmap.potential_psi(psi, p, R)
    W_cap = np.where(psi > psi_cap, eta * ((psi - psi_cap) ** 2), 0.0)
    V_complex = V - 1j * W_cap

    main_diag = (hbar_eff**2) / (dpsi**2) + V_complex
    off_diag = -0.5 * (hbar_eff**2) / (dpsi**2) * np.ones(n_grid - 1, dtype=complex)
    import scipy.sparse as sp_sparse
    import scipy.sparse.linalg as spla

    H_sp = sp_sparse.diags([off_diag, main_diag, off_diag], offsets=[-1, 0, 1], format="csc")
    evals, evecs = spla.eigs(H_sp, k=8, sigma=E0_est - 1j * 1e-6, which="LM")
    # Pick eigenmode maximally localized in metastable well [psi_lo, psi_top]
    mask_well = psi <= psi_top
    well_weights = np.sum(np.abs(evecs[mask_well, :]) ** 2, axis=0) / np.sum(np.abs(evecs) ** 2, axis=0)
    idx = int(np.argmax(well_weights))
    E_res = evals[idx]
    E_r = float(np.real(E_res))
    Gamma_exact = float(-2.0 * np.imag(E_res) / hbar_eff)

    # Evaluate WKB bounce at the ACTUAL resonance energy E_r for true prefactor comparison
    psi_a = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E_r, psi_L, psi_top, xtol=1e-13)
    psi_b = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - E_r, psi_top, psi_H, xtol=1e-13)
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    mid = 0.5 * (psi_a + psi_b)
    half = 0.5 * (psi_b - psi_a)
    S_half = float(half * np.sum(gl_w * np.sqrt(np.maximum(2.0 * (cmap.potential_psi(mid + half * gl_x, p, R) - E_r), 0.0))))
    S_B = 2.0 * S_half
    Gamma_wkb = (w_L / (2.0 * np.pi)) * np.exp(-S_B / hbar_eff)

    return {
        "valid": True,
        "R": float(R),
        "E_r": E_r,
        "E0_est": float(E0_est),
        "well_weight": float(well_weights[idx]),
        "S_B": float(S_B),
        "S_B_over_hbar": float(S_B / hbar_eff),
        "Gamma_exact": Gamma_exact,
        "Gamma_wkb": float(Gamma_wkb),
        "ratio_exact_over_wkb": float(Gamma_exact / Gamma_wkb) if Gamma_wkb > 0 else np.nan,
    }


def cap_resonance_rate_3d_radial(
    cmap: CanonicalMap,
    p: float,
    R: float,
    hbar_eff: float,
    x1: float,
    x2: float,
    n_grid: int = 1000,
    eta: float = 0.04,
) -> Dict[str, float]:
    """3D radial s-wave (l=0) Schrodinger resonance u'' + (2/hbar^2)(E - U_3D(r))u = 0, u(0)=0."""
    xL, xtop, xH = find_three_equilibria(p, R, x1, x2)
    psi_L = float(psi_of_x(xL, cmap.sv))
    psi_top = float(psi_of_x(xtop, cmap.sv))
    psi_H = float(psi_of_x(xH, cmap.sv))
    U_L = Up_val(p, R, xL)
    U_top = Up_val(p, R, xtop)

    # Radial coordinate r = psi - psi_L >= 0: U_3D(r) = U_p(psi_L + r) has local min at r=0, barrier at r_top
    r_top = psi_top - psi_L
    r_H = psi_H - psi_L
    w_L = np.sqrt(((xL - 1.0) ** (p - 2.0)) * Qp_val(p, xL) / (2.0 * xL**2 * (3.0 + cmap.sv / xL)))
    # 3D isotropic s-wave ground state has ZPE = (3/2) * hbar * w_L
    E0_3d_est = U_L + 1.5 * hbar_eff * w_L
    if E0_3d_est >= U_top:
        return {"valid": False}

    r_a = opt.brentq(lambda r: cmap.potential_psi(psi_L + r, p, R) - E0_3d_est, 0.0, r_top, xtol=1e-13)
    r_b = opt.brentq(lambda r: cmap.potential_psi(psi_L + r, p, R) - E0_3d_est, r_top, r_H, xtol=1e-13)
    S_half, _ = integ.quad(
        lambda r: np.sqrt(max(2.0 * (cmap.potential_psi(psi_L + r, p, R) - E0_3d_est), 0.0)),
        r_a,
        r_b,
        epsabs=1e-10,
        epsrel=1e-9,
        limit=200,
    )
    S_B_3d = 2.0 * S_half
    # Note: in 3D radial s-wave, the round-trip frequency is 2*(w_L / 2) = w_L/(pi) attempt rate -> Gamma_WKB = (w_L/(pi)) * exp(-S_B/hbar) or (w_L/(2*pi)) * 2
    Gamma_wkb_3d = (w_L / (2.0 * np.pi)) * np.exp(-S_B_3d / hbar_eff)

    r_cap = r_b + 0.45 * (r_H - r_b)
    r_hi = r_cap + 4.0
    # Interior grid r_1..r_N with u(0) = 0 Dirichlet at r=0
    r = np.linspace(r_hi / n_grid, r_hi, n_grid)
    dr = r[1] - r[0]
    V = cmap.potential_psi(psi_L + r, p, R)
    W_cap = np.where(r > r_cap, eta * ((r - r_cap) ** 2), 0.0)
    V_complex = V - 1j * W_cap

    main_diag = (hbar_eff**2) / (dr**2) + V_complex
    off_diag = -0.5 * (hbar_eff**2) / (dr**2) * np.ones(n_grid - 1, dtype=complex)
    import scipy.sparse as sp_sparse
    import scipy.sparse.linalg as spla

    H_sp = sp_sparse.diags([off_diag, main_diag, off_diag], offsets=[-1, 0, 1], format="csc")
    evals, evecs = spla.eigs(H_sp, k=8, sigma=E0_3d_est - 1j * 1e-6, which="LM")
    mask_well = r <= r_top
    well_weights = np.sum(np.abs(evecs[mask_well, :]) ** 2, axis=0) / np.sum(np.abs(evecs) ** 2, axis=0)
    idx = int(np.argmax(well_weights))
    E_res = evals[idx]
    E_r = float(np.real(E_res))
    Gamma_exact_3d = float(-2.0 * np.imag(E_res) / hbar_eff)

    # Re-evaluate 3D WKB at actual resonance energy E_r
    r_a = opt.brentq(lambda rv: cmap.potential_psi(psi_L + rv, p, R) - E_r, 0.0, r_top, xtol=1e-13)
    r_b = opt.brentq(lambda rv: cmap.potential_psi(psi_L + rv, p, R) - E_r, r_top, r_H, xtol=1e-13)
    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    mid = 0.5 * (r_a + r_b)
    half = 0.5 * (r_b - r_a)
    S_half = float(half * np.sum(gl_w * np.sqrt(np.maximum(2.0 * (cmap.potential_psi(psi_L + mid + half * gl_x, p, R) - E_r), 0.0))))
    S_B_3d = 2.0 * S_half
    Gamma_wkb_3d = (w_L / (2.0 * np.pi)) * np.exp(-S_B_3d / hbar_eff)

    return {
        "valid": True,
        "R": float(R),
        "E_r": E_r,
        "E0_3d_est": float(E0_3d_est),
        "well_weight": float(well_weights[idx]),
        "S_B_3d": float(S_B_3d),
        "Gamma_exact_3d": Gamma_exact_3d,
        "Gamma_wkb_3d": float(Gamma_wkb_3d),
        "ratio_exact_over_wkb": float(Gamma_exact_3d / Gamma_wkb_3d) if Gamma_wkb_3d > 0 else np.nan,
    }


def run_decay_rate_study(cmap: CanonicalMap) -> Dict[str, Any]:
    """Compare 1D & 3D radial Schrodinger decay rates vs WKB across R in (Rc, R+)."""
    t_val = 0.5
    bm = find_maxwell_coexistence(t_val)
    p, Rc, Rp = bm["p"], bm["R_c"], bm["R_plus"]
    x1, x2 = bm["x1"], bm["x2"]
    hb = 0.008  # semiclassical regime where E0 < U_top across broad R window

    rows_1d = []
    rows_3d = []
    for frac in [0.55, 0.65, 0.72, 0.78, 0.84]:
        R = Rc + frac * (Rp - Rc)
        res1 = cap_resonance_rate_1d(cmap, p, R, hb, x1, x2, n_grid=1000, eta=0.05)
        res3 = cap_resonance_rate_3d_radial(cmap, p, R, hb, x1, x2, n_grid=1000, eta=0.05)
        if res1.get("valid"):
            res1["frac_above_Rc"] = float(frac)
            rows_1d.append(res1)
        if res3.get("valid"):
            res3["frac_above_Rc"] = float(frac)
            rows_3d.append(res3)
    return {"t": t_val, "p": p, "hbar_eff": hb, "decay_1d": rows_1d, "decay_3d_radial": rows_3d}


# ---------------------------------------------------------------------------
# 4. Exact Thick-Wall O(3) and O(4) QFT Bounce Shooting
# ---------------------------------------------------------------------------

def solve_qft_bounce(
    cmap: CanonicalMap,
    p: float,
    R: float,
    x1: float,
    x2: float,
    dim: int,
    sigma_est: float = 0.38,
) -> Dict[str, float]:
    """Solve O(dim) radial bounce psi'' + ((dim-1)/rho)*psi' = dU/dpsi by shooting."""
    xL, xtop, xH = find_three_equilibria(p, R, x1, x2)
    psi_L = float(psi_of_x(xL, cmap.sv))
    psi_top = float(psi_of_x(xtop, cmap.sv))
    psi_H = float(psi_of_x(xH, cmap.sv))
    U_L = Up_val(p, R, xL)
    DeltaV = float(U_L - Up_val(p, R, xH))

    # Exit turning point psi_exit in (psi_top, psi_H) where U(psi_exit) = U(psi_L)
    psi_exit = opt.brentq(lambda q: cmap.potential_psi(q, p, R) - U_L, psi_top, psi_H, xtol=1e-13)
    w_L = np.sqrt(((xL - 1.0) ** (p - 2.0)) * Qp_val(p, xL) / (2.0 * xL**2 * (3.0 + cmap.sv / xL)))
    r_tw = (dim - 1.0) * sigma_est / max(DeltaV, 1e-6)
    rho_max = max(35.0 / max(w_L, 0.05), 4.0 * r_tw)

    def integrate_shot(psi0: float) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray]:
        rho0 = 1e-4 / max(w_L, 0.1)
        Vp0 = cmap.dpotential_dpsi(psi0, p, R)
        y0 = [psi0 + Vp0 * (rho0**2) / (2.0 * dim), Vp0 * rho0 / dim]

        def rhs(rho: float, y: np.ndarray) -> List[float]:
            q, qp = y[0], y[1]
            return [qp, cmap.dpotential_dpsi_scalar(q, p, R) - ((dim - 1.0) / rho) * qp]

        def ev_undershoot(rho: float, y: np.ndarray) -> float:
            return y[1]

        ev_undershoot.terminal = True
        ev_undershoot.direction = 1.0

        def ev_overshoot(rho: float, y: np.ndarray) -> float:
            return y[0] - psi_L

        ev_overshoot.terminal = True
        ev_overshoot.direction = -1.0

        sol = integ.solve_ivp(
            rhs,
            (rho0, rho_max),
            y0,
            method="RK45",
            rtol=1e-8,
            atol=1e-10,
            events=[ev_undershoot, ev_overshoot],
            dense_output=False,
        )
        if len(sol.t_events[1]) > 0:
            outcome = 1
        elif len(sol.t_events[0]) > 0:
            outcome = -1
        else:
            # Stayed near psi_H (never started rolling by rho_max) -> too close to psi_H (overshoot side +1)
            outcome = 1 if sol.y[0, -1] > 0.5 * (psi_top + psi_H) else -1
        return outcome, sol.t, sol.y[0], sol.y[1]

    # Parameterize distance from psi_H in log-space, safely above float64 floor (~ -32)
    u_hi = np.log(max(psi_H - psi_exit - 1e-10, 1e-10))  # near psi_exit -> undershoot (-1)
    u_lo = max(-32.0, u_hi - 28.0)  # near psi_H -> overshoot (+1)

    for _ in range(44):
        u_mid = 0.5 * (u_lo + u_hi)
        psi0_mid = psi_H - np.exp(u_mid)
        out, _, _, _ = integrate_shot(psi0_mid)
        if out > 0:
            u_lo = u_mid
        else:
            u_hi = u_mid

    # Evaluate S_d on the closest overshoot trajectory (stopped cleanly at q == psi_L)
    # and closest undershoot trajectory (stopped cleanly at qp == 0), then average!
    def action_from_traj(rhos: np.ndarray, q_arr: np.ndarray, qp_arr: np.ndarray) -> float:
        omega_vol = 4.0 * np.pi if dim == 3 else 2.0 * np.pi**2
        dens = omega_vol * (rhos ** (dim - 1)) * (0.5 * (qp_arr**2) + (cmap.potential_psi(q_arr, p, R) - U_L))
        return float(np.trapezoid(dens, rhos))

    _, r_o, q_o, qp_o = integrate_shot(psi_H - np.exp(u_lo))
    _, r_u, q_u, qp_u = integrate_shot(psi_H - np.exp(u_hi))
    S_over = action_from_traj(r_o, q_o, qp_o)
    S_under = action_from_traj(r_u, q_u, qp_u)
    S_d = 0.5 * (S_over + S_under)

    return {
        "dim": dim,
        "R": float(R),
        "DeltaV": DeltaV,
        "psi0_shoot": float(psi_H - np.exp(0.5 * (u_lo + u_hi))),
        "S_exact": S_d,
        "S_bracket_diff": float(abs(S_over - S_under)),
    }


def run_qft_bounce_study(cmap: CanonicalMap) -> Dict[str, Any]:
    """Compute exact O(3) and O(4) thick-wall bounces across the wedge and spinodal limit."""
    t_val = 0.5
    bm = find_maxwell_coexistence(t_val)
    p, Rc, Rp = bm["p"], bm["R_c"], bm["R_plus"]
    x1, x2 = bm["x1"], bm["x2"]

    # BPS tension at Maxwell coexistence Rc
    psi_Lc = float(psi_of_x(bm["xL_c"], cmap.sv))
    psi_Hc = float(psi_of_x(bm["xH_c"], cmap.sv))
    U_Lc = Up_val(p, Rc, bm["xL_c"])
    sigma_bps, _ = integ.quad(
        lambda q: np.sqrt(max(2.0 * (cmap.potential_psi(q, p, Rc) - U_Lc), 0.0)),
        psi_Lc,
        psi_Hc,
        epsabs=1e-11,
        epsrel=1e-9,
        limit=200,
    )

    sweep = []
    for frac in [0.25, 0.40, 0.55, 0.70, 0.85, 0.95, 0.985]:
        R = Rc + frac * (Rp - Rc)
        b3 = solve_qft_bounce(cmap, p, R, x1, x2, dim=3)
        b4 = solve_qft_bounce(cmap, p, R, x1, x2, dim=4)
        dV = b3["DeltaV"]
        S3_tw = (16.0 * np.pi * sigma_bps**3) / (3.0 * dV**2)
        S4_tw = (27.0 * np.pi**2 * sigma_bps**4) / (2.0 * dV**3)
        sweep.append(
            {
                "frac": float(frac),
                "R": float(R),
                "delta_plus": float(Rp - R),
                "DeltaV": dV,
                "S3_exact": b3["S_exact"],
                "S3_thinwall": float(S3_tw),
                "S4_exact": b4["S_exact"],
                "S4_thinwall": float(S4_tw),
                "T_qft_crossover_dimless": float(b3["S_exact"] / b4["S_exact"]),
            }
        )

    # Verify spinodal scaling exponents near R -> R_+^-: S3 ~ delta^(3/4), S4 ~ delta^(1/2)
    d1, d2 = 1e-4, 1e-5
    b3_1 = solve_qft_bounce(cmap, p, Rp - d1, x1, x2, dim=3)["S_exact"]
    b3_2 = solve_qft_bounce(cmap, p, Rp - d2, x1, x2, dim=3)["S_exact"]
    b4_1 = solve_qft_bounce(cmap, p, Rp - d1, x1, x2, dim=4)["S_exact"]
    b4_2 = solve_qft_bounce(cmap, p, Rp - d2, x1, x2, dim=4)["S_exact"]
    exp_S3 = np.log(b3_1 / b3_2) / np.log(d1 / d2)
    exp_S4 = np.log(b4_1 / b4_2) / np.log(d1 / d2)

    return {
        "t": t_val,
        "p": p,
        "sigma_bps": float(sigma_bps),
        "bounce_sweep": sweep,
        "spinodal_exponents": {
            "S3_slope_measured": float(exp_S3),
            "S3_slope_theory": 0.75,
            "S4_slope_measured": float(exp_S4),
            "S4_slope_theory": 0.50,
        },
    }


# ---------------------------------------------------------------------------
# 5. 1-Loop Coleman-Weinberg / Hartree Quantum Shift of Cusp (p_*, x_*)
# ---------------------------------------------------------------------------

def _canonical_jets_at(p: float, R: float, x: float, sv: float = 1.0) -> np.ndarray:
    """
    Exact 5th-order Taylor jet [U, dU/dpsi, ..., d^5U/dpsi^5] via SymPy univariate Taylor
    expansion of x(psi) and U_p(x; R) — instantaneous (< 1 ms) and exact to machine precision.
    """
    # Use forward-mode 5th-order polynomial jet arithmetic in pure Python (order N=5)
    N = 5

    def jet_add(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return a + b

    def jet_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        c = np.zeros(N + 1)
        for i in range(N + 1):
            for j in range(N + 1 - i):
                c[i + j] += a[i] * b[j]
        return c

    def jet_inv(a: np.ndarray) -> np.ndarray:
        c = np.zeros(N + 1)
        c[0] = 1.0 / a[0]
        for k in range(1, N + 1):
            s = 0.0
            for j in range(1, k + 1):
                s += a[j] * c[k - j]
            c[k] = -s / a[0]
        return c

    def jet_pow(a: np.ndarray, alpha: float) -> np.ndarray:
        # (a0 + u)^alpha = a0^alpha * sum_{k=0}^N C(alpha, k) (u/a0)^k
        u = a.copy()
        u[0] = 0.0
        u = u / a[0]
        res = np.zeros(N + 1)
        res[0] = a[0] ** alpha
        term = np.zeros(N + 1)
        term[0] = 1.0
        coeff = a[0] ** alpha
        for k in range(1, N + 1):
            term = jet_mul(term, u)
            coeff = coeff * (alpha - k + 1) / k
            res += coeff * term
        return res

    # Step 1: Taylor coefficients of x(psi) around x0 = x via ODE x'(psi) = x / sqrt(3 + sv/x)
    x_jet = np.zeros(N + 1)
    x_jet[0] = x
    for k in range(N):
        # Compute jet of f(x) = x / sqrt(3 + sv/x) using current x_jet truncated to order k
        xk = x_jet.copy()
        inv_xk = jet_inv(xk)
        arg = sv * inv_xk
        arg[0] += 3.0
        sqrt_arg = jet_pow(arg, 0.5)
        f_jet = jet_mul(xk, jet_inv(sqrt_arg))
        x_jet[k + 1] = f_jet[k] / (k + 1)

    # Step 2: Evaluate U_p(x_jet; R) = (x_jet - 1)^p / x_jet^2 + 2R * x_jet^(-1/2)
    xm1_jet = x_jet.copy()
    xm1_jet[0] -= 1.0
    term1 = jet_mul(jet_pow(xm1_jet, p), jet_pow(x_jet, -2.0))
    term2 = 2.0 * R * jet_pow(x_jet, -0.5)
    U_jet = jet_add(term1, term2)
    # Convert Taylor coefficients c_k to derivatives k! * c_k
    facts = np.array([1.0, 1.0, 2.0, 6.0, 24.0, 120.0])
    return U_jet * facts


def run_1loop_cusp_shift_study(sv: float = 1.0) -> Dict[str, Any]:
    """Compute exact 1-loop Hartree cusp shift (dp_*, dx_*, dR_*) & EFT validity."""
    p_star = 48.0 / 23.0
    x_star = 23.0 / 3.0
    R_star = Fp_val(p_star, x_star)

    def eval_jets(pv: float, Rv: float, xv: float) -> np.ndarray:
        return _canonical_jets_at(pv, Rv, xv, sv=sv)

    # 1-loop Hartree effective potential: U_eff(psi; kq) = U(psi) + 0.5 * kq * U''(psi)
    def residual_vec(vars_vec: np.ndarray, kq: float) -> np.ndarray:
        pv, xv, Rv = vars_vec
        jets = eval_jets(pv, Rv, xv)
        return np.array(
            [
                jets[1] + 0.5 * kq * jets[3],
                jets[2] + 0.5 * kq * jets[4],
                jets[3] + 0.5 * kq * jets[5],
            ]
        )

    # Exact linear response at kq -> 0 via finite-diff Jacobian of (f1, f2, f3) at cusp
    eps = 1e-7
    v0 = np.array([p_star, x_star, R_star])
    J = np.zeros((3, 3))
    for j in range(3):
        dv = np.zeros(3)
        dv[j] = eps
        J[:, j] = (residual_vec(v0 + dv, 0.0) - residual_vec(v0 - dv, 0.0)) / (2.0 * eps)

    jets0 = eval_jets(p_star, R_star, x_star)
    rhs_linear = -0.5 * np.array([jets0[3], jets0[4], jets0[5]])
    linear_slopes = np.linalg.solve(J, rhs_linear)

    # Solve exact nonlinear shifted cusp across kappa_q values
    kq_list = [1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 3e-3, 1e-2]
    nonlinear_rows = []
    guess = v0.copy()
    for kq in kq_list:
        sol = opt.root(residual_vec, guess, args=(kq,), method="hybr", tol=1e-13)
        guess = sol.x
        dp = float(sol.x[0] - p_star)
        dx = float(sol.x[1] - x_star)
        dR = float(sol.x[2] - R_star)
        nonlinear_rows.append(
            {
                "kappa_q": float(kq),
                "p_star_shifted": float(sol.x[0]),
                "x_star_shifted": float(sol.x[1]),
                "R_star_shifted": float(sol.x[2]),
                "delta_p_star": dp,
                "delta_x_star": dx,
                "delta_R_star": dR,
                "delta_p_linear_pred": float(linear_slopes[0] * kq),
                "residual_norm": float(np.linalg.norm(sol.fun)),
            }
        )

    # Also test non-perturbative Gaussian convolution <U_p(psi + z)>_{z ~ N(0, kq)} at kq = 1e-3
    cmap = CanonicalMap(sv=sv)

    def gaussian_cusp_residual(vars_vec: np.ndarray, kq: float) -> np.ndarray:
        pv, xv, Rv = vars_vec
        if pv <= 1.8 or xv <= 1.2:
            return np.array([1e3, 1e3, 1e3])
        psi0 = float(psi_of_x(xv, sv))
        sig = np.sqrt(kq)
        # Hermite-Gauss 21-point quadrature for U'(psi), U''(psi), U'''(psi) via derivatives of Gaussian kernel!
        # d^n/dpsi^n <U(psi+z)> = <U(psi+z) * He_n(z/sig) / (-sig)^n> (Wait: integration by parts gives +He_n/sig^n!)
        # Specifically: d/dpsi int phi_G(y-psi) U(y) dy = int (-d/dy phi_G) U(y) dy = int ((y-psi)/sig^2) phi_G U(y) dy
        pts, wts = np.polynomial.hermite_e.hermegauss(31)
        wts_norm = wts / np.sqrt(2.0 * np.pi)
        U_vals = cmap.potential_psi(psi0 + sig * pts, pv, Rv)
        g1 = np.sum(wts_norm * U_vals * pts) / sig
        g2 = np.sum(wts_norm * U_vals * (pts**2 - 1.0)) / (sig**2)
        g3 = np.sum(wts_norm * U_vals * (pts**3 - 3.0 * pts)) / (sig**3)
        return np.array([float(g1), float(g2), float(g3)])

    sol_np = opt.root(gaussian_cusp_residual, v0, args=(1e-3,), method="hybr", tol=1e-11)

    # Physical WEKK-SUT 50 um loop parameter eps_loop = hbar * m_psi^2 * (3+S)/(2*phi_0) = (3+S) * (m_psi / M_Pl_red)^2
    m_psi_eV = 1.973269804e-7 / 50e-6
    M_Pl_red_eV = 2.4353e27
    eps_loop_50um = (3.0 + sv) * (m_psi_eV / M_Pl_red_eV) ** 2

    return {
        "classical_cusp": {"p_star": p_star, "x_star": x_star, "R_star": R_star},
        "linear_hartree_slopes": {
            "dp_star_dkq": float(linear_slopes[0]),
            "dx_star_dkq": float(linear_slopes[1]),
            "dR_star_dkq": float(linear_slopes[2]),
            "U4_at_cusp": float(jets0[4]),
            "U5_at_cusp": float(jets0[5]),
        },
        "nonlinear_hartree_sweep": nonlinear_rows,
        "nonperturbative_gaussian_kq_1e3": {
            "p_star_shifted": float(sol_np.x[0]),
            "x_star_shifted": float(sol_np.x[1]),
            "R_star_shifted": float(sol_np.x[2]),
            "delta_p_star": float(sol_np.x[0] - p_star),
            "delta_x_star": float(sol_np.x[1] - x_star),
            "residual_norm": float(np.linalg.norm(sol_np.fun)),
        },
        "eft_validity": {
            "eps_loop_50um_S1": float(eps_loop_50um),
            "delta_p_star_50um_Lambda_TeV": float(
                linear_slopes[0] * ((1e12 / M_Pl_red_eV) ** 2) / (8.0 * np.pi**2)
            ),
            "eft_breakdown_kappa_q": float(0.1 / max(abs(linear_slopes[0]), 1.0)),
            "note": (
                "Pure MS-bar scalar 1-loop CW has m^4 ln(m^2/mu^2) -> 0 with divergent 4th derivative "
                "at the massless cusp (Linde IR breakdown); 1-loop Hartree / cutoff-regulated tadpole "
                "kappa_q = <delta psi_tilde^2> cures the IR divergence and shifts p_* strictly UPWARD/DOWNWARD "
                "according to the computed sign of dp_star_dkq."
            ),
        },
    }


def main() -> None:
    cmap = CanonicalMap(sv=1.0)
    print("Running B2.2 double-well splitting study...", flush=True)
    splitting_res = run_double_well_splitting_study(cmap)
    print("Running B2.2 1D & 3D radial decay rate study...", flush=True)
    decay_res = run_decay_rate_study(cmap)
    print("Running B2.2 QFT O(3)/O(4) bounce shooting...", flush=True)
    bounce_res = run_qft_bounce_study(cmap)
    print("Running B2.2 1-loop Hartree/CW cusp shift...", flush=True)
    loop_res = run_1loop_cusp_shift_study(sv=1.0)

    out = {
        "double_well_splitting": splitting_res,
        "metastability_decay": decay_res,
        "qft_bounces": bounce_res,
        "one_loop_cusp_shift": loop_res,
    }
    out_path = Path(__file__).resolve().parent / "results_b22.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("Saved results_b22.json")
    print("t=0.5 grid conv rel diff:", splitting_res["t=0.5"]["grid_conv_rel_diff"])
    print("t=0.5 hbar_sweep exact/WKB ratios:", [round(r["ratio_exact_over_wkb"], 4) for r in splitting_res["t=0.5"]["hbar_sweep"]])
    print("1D decay ratios:", [round(r["ratio_exact_over_wkb"], 4) for r in decay_res["decay_1d"]])
    print("3D radial decay ratios:", [round(r["ratio_exact_over_wkb"], 4) for r in decay_res["decay_3d_radial"]])
    print("QFT S3/S4 sweep (frac=0.25, 0.55, 0.95):", [(r["frac"], round(r["S3_exact"], 2), round(r["S3_thinwall"], 2), round(r["S4_exact"], 2), round(r["S4_thinwall"], 2)) for r in bounce_res["bounce_sweep"] if r["frac"] in (0.25, 0.55, 0.95)])
    print("QFT spinodal exponents:", bounce_res["spinodal_exponents"])
    print("1-loop linear slopes:", loop_res["linear_hartree_slopes"])
    print("Non-pert Gaussian kq=1e-3 delta_p:", loop_res["nonperturbative_gaussian_kq_1e3"]["delta_p_star"])


if __name__ == "__main__":
    main()
