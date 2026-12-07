"""B7.3: Numerical Quantum Wavepacket Evolution vs. Classical Geodesic Focusing at z -> 0.

Implements:
  1. Exact Bessel-spectral unitary Crank-Nicolson propagation for
       i d(psi)/dtau = (-d^2/dz^2 + (nu^2 - 1/4)/z^2) psi
     on (0, L] in BOTH:
       - Limit-point regime (nu >= 1: unique unitary bounce, no theta_SA ambiguity)
       - Limit-circle regime (0 < nu < 1: theta_SA-dependent U(1) reflection phase)
     with exact eigenvalue root-finding and orthonormalized Bessel eigenmodes.
  2. Independent real-space tridiagonal finite-difference Crank-Nicolson cross-check
     for limit-point (nu >= 1), limit-circle Friedrichs (theta_SA = 0), and the
     kappa = 4 smooth C^omega control on (-L, L) (100% transmission across z = 0).
  3. Relativistic Klein-Gordon unitary propagation U(T) = exp(-i T sqrt(H)) vs.
     classical ingoing null geodesic focusing z_geod(T) = z0 - T -> 0 and
     finite affine-parameter / proper-distance collapse lambda(T), u(T) -> 0.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.linalg as spla
import scipy.optimize as spo
import scipy.special as sps

from b71_sympy_horowitz_marolf import reflection_amplitude


def _bessel_secular_func(
    k: float, nu: float, L: float, theta_sa: float, mu0: float = 1.0
) -> float:
    """Secular equation F(k) = 0 for self-adjoint extension theta_SA on (0, L]."""
    if nu >= 1.0 - 1e-12 or abs(theta_sa) < 1e-14:
        return float(sps.jv(nu, k * L))
    c1 = math.cos(theta_sa) * math.gamma(1.0 + nu) * ((2.0 * mu0 / k) ** nu)
    c2 = math.sin(theta_sa) * math.gamma(1.0 - nu) * ((2.0 * mu0 / k) ** (-nu))
    return float(c1 * sps.jv(nu, k * L) + c2 * sps.jv(-nu, k * L))


def compute_bessel_modes(
    nu: float,
    theta_sa: float,
    L: float = 30.0,
    n_modes: int = 180,
    z_grid: np.ndarray | None = None,
    mu0: float = 1.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact eigenvalues k_n^2 and orthonormal eigenfunctions phi_n(z) on (0, L]."""
    if z_grid is None:
        z_grid = np.linspace(1e-4, L, 3000)

    # Fine quadrature grid z = L * u^2 that resolves z^(1/2 - nu) cleanly near z -> 0+
    u_quad = np.linspace(1e-5, 1.0, 6000)
    z_quad = L * (u_quad**2)
    w_quad = 2.0 * L * u_quad  # dz / du

    k_max = (n_modes + 12) * math.pi / L
    k_scan = np.linspace(1e-3, k_max, max(10000, n_modes * 80))
    f_scan = np.array([_bessel_secular_func(float(kv), nu, L, theta_sa, mu0) for kv in k_scan])

    roots: List[float] = []
    for i in range(len(k_scan) - 1):
        if f_scan[i] == 0.0:
            roots.append(float(k_scan[i]))
        elif f_scan[i] * f_scan[i + 1] < 0.0:
            rt = spo.brentq(
                lambda kv: _bessel_secular_func(kv, nu, L, theta_sa, mu0),
                float(k_scan[i]),
                float(k_scan[i + 1]),
                xtol=1e-13,
            )
            roots.append(float(rt))
        if len(roots) >= n_modes:
            break

    if len(roots) < n_modes:
        raise RuntimeError(f"Found only {len(roots)} < {n_modes} Bessel roots for nu={nu}, theta={theta_sa}")

    k_roots = np.array(roots[:n_modes], dtype=np.float64)
    Phi = np.zeros((n_modes, len(z_grid)), dtype=np.float64)
    is_friedrichs = (nu >= 1.0 - 1e-12) or (abs(theta_sa) < 1e-14)
    for idx, kn in enumerate(k_roots):
        if is_friedrichs:
            raw_quad = np.sqrt(z_quad) * sps.jv(nu, kn * z_quad)
            raw_grid = np.sqrt(z_grid) * sps.jv(nu, kn * z_grid)
        else:
            c1 = math.cos(theta_sa) * math.gamma(1.0 + nu) * ((2.0 * mu0 / kn) ** nu)
            c2 = math.sin(theta_sa) * math.gamma(1.0 - nu) * ((2.0 * mu0 / kn) ** (-nu))
            raw_quad = np.sqrt(z_quad) * (c1 * sps.jv(nu, kn * z_quad) + c2 * sps.jv(-nu, kn * z_quad))
            raw_grid = np.sqrt(z_grid) * (c1 * sps.jv(nu, kn * z_grid) + c2 * sps.jv(-nu, kn * z_grid))
        norm = math.sqrt(float(np.trapezoid((raw_quad * raw_quad) * w_quad, u_quad)))
        Phi[idx] = raw_grid / norm

    return k_roots, k_roots**2, Phi


def make_initial_wavepacket(
    z_grid: np.ndarray, z0: float = 12.0, sigma0: float = 1.2, k0: float = 3.0
) -> np.ndarray:
    """Normalized incoming Gaussian wavepacket moving toward z -> 0 (exp(-i k0 z))."""
    psi = np.exp(-((z_grid - z0) ** 2) / (4.0 * sigma0**2) - 1j * k0 * (z_grid - z0))
    norm = math.sqrt(float(np.trapezoid(np.abs(psi) ** 2, z_grid)))
    return psi / norm


def propagate_spectral_crank_nicolson(
    E_n: np.ndarray,
    Phi: np.ndarray,
    z_grid: np.ndarray,
    psi0: np.ndarray,
    dtau: float = 0.005,
    n_steps: int = 800,
) -> Dict[str, Any]:
    """Unitary spectral Crank-Nicolson propagation for i d(psi)/dtau = H psi."""
    c0 = np.array([np.trapezoid(Phi[n] * psi0, z_grid) for n in range(len(E_n))], dtype=np.complex128)
    proj_norm_sq = float(np.sum(np.abs(c0) ** 2))

    # Crank-Nicolson Cayley multiplier (exact unit modulus)
    step_mult = (1.0 - 0.5j * dtau * E_n) / (1.0 + 0.5j * dtau * E_n)

    taus = [0.0]
    norms_sq = [proj_norm_sq]
    mean_z = [float(np.trapezoid(z_grid * np.abs(c0 @ Phi) ** 2, z_grid))]
    snapshots: Dict[str, np.ndarray] = {"tau_0.0": c0 @ Phi}

    c = c0.copy()
    record_steps = {n_steps // 4, n_steps // 2, (3 * n_steps) // 4, n_steps}
    for m in range(1, n_steps + 1):
        c *= step_mult
        if m % 20 == 0 or m in record_steps:
            tau = m * dtau
            psi_t = c @ Phi
            n_sq = float(np.sum(np.abs(c) ** 2))
            mz = float(np.trapezoid(z_grid * np.abs(psi_t) ** 2, z_grid))
            taus.append(float(tau))
            norms_sq.append(n_sq)
            mean_z.append(mz)
            if m in record_steps:
                snapshots[f"tau_{tau:.2f}"] = psi_t

    return {
        "c_final": c,
        "psi_final": c @ Phi,
        "proj_norm_sq": proj_norm_sq,
        "max_unitarity_drift": float(max(abs(ns - proj_norm_sq) for ns in norms_sq)),
        "taus": taus,
        "mean_z": mean_z,
        "snapshots": snapshots,
    }


def propagate_fd_crank_nicolson(
    z_grid: np.ndarray,
    V_grid: np.ndarray,
    psi0: np.ndarray,
    dtau: float = 0.005,
    n_steps: int = 800,
) -> Dict[str, Any]:
    """Real-space tridiagonal finite-difference Crank-Nicolson with Dirichlet boundaries."""
    dz = float(z_grid[1] - z_grid[0])
    # Interior points 1 .. N-2
    N = len(z_grid)
    M = N - 2
    V_int = V_grid[1:-1]
    diag_H = 2.0 / (dz**2) + V_int
    off_H = -1.0 / (dz**2) * np.ones(M - 1, dtype=np.float64)

    # LHS: I + i*(dtau/2)*H, RHS: I - i*(dtau/2)*H
    alpha = 0.5j * dtau
    lhs_main = 1.0 + alpha * diag_H
    lhs_off = alpha * off_H
    rhs_main = 1.0 - alpha * diag_H
    rhs_off = -alpha * off_H

    # Banded matrix ab of shape (3, M) for scipy.linalg.solve_banded((1, 1), ab, b)
    ab = np.zeros((3, M), dtype=np.complex128)
    ab[0, 1:] = lhs_off
    ab[1, :] = lhs_main
    ab[2, :-1] = lhs_off

    psi = psi0.copy().astype(np.complex128)
    psi[0] = 0.0
    psi[-1] = 0.0
    norm0_sq = float(np.trapezoid(np.abs(psi) ** 2, z_grid))

    max_drift = 0.0
    mean_z = [float(np.trapezoid(z_grid * np.abs(psi) ** 2, z_grid))]
    taus = [0.0]

    for m in range(1, n_steps + 1):
        u = psi[1:-1]
        rhs = rhs_main * u
        rhs[:-1] += rhs_off * u[1:]
        rhs[1:] += rhs_off * u[:-1]
        u_next = spla.solve_banded((1, 1), ab, rhs, overwrite_b=True, check_finite=False)
        psi[1:-1] = u_next
        if m % 20 == 0 or m == n_steps:
            nsq = float(np.trapezoid(np.abs(psi) ** 2, z_grid))
            max_drift = max(max_drift, abs(nsq - norm0_sq))
            taus.append(float(m * dtau))
            mean_z.append(float(np.trapezoid(z_grid * np.abs(psi) ** 2, z_grid)))

    return {
        "psi_final": psi,
        "norm0_sq": norm0_sq,
        "max_unitarity_drift": float(max_drift),
        "taus": taus,
        "mean_z": mean_z,
    }


def propagate_relativistic_kg_spectral(
    k_n: np.ndarray,
    Phi: np.ndarray,
    z_grid: np.ndarray,
    psi0: np.ndarray,
    T_max: float = 24.0,
    n_times: int = 121,
) -> Dict[str, Any]:
    """Unitary relativistic KG propagation psi(z, T) = sum_n c_n exp(-i k_n T) phi_n(z)."""
    c0 = np.array([np.trapezoid(Phi[n] * psi0, z_grid) for n in range(len(k_n))], dtype=np.complex128)
    proj_norm_sq = float(np.sum(np.abs(c0) ** 2))
    T_grid = np.linspace(0.0, T_max, n_times)
    density = np.zeros((n_times, len(z_grid)), dtype=np.float64)
    mean_z = np.zeros(n_times, dtype=np.float64)
    peak_z = np.zeros(n_times, dtype=np.float64)
    max_drift = 0.0

    for it, T_val in enumerate(T_grid):
        cT = c0 * np.exp(-1j * k_n * T_val)
        psiT = cT @ Phi
        dens = np.abs(psiT) ** 2
        density[it] = dens
        mean_z[it] = float(np.trapezoid(z_grid * dens, z_grid))
        peak_z[it] = float(z_grid[int(np.argmax(dens))])
        max_drift = max(max_drift, abs(float(np.sum(np.abs(cT) ** 2)) - proj_norm_sq))

    return {
        "T_grid": T_grid,
        "density": density,
        "mean_z": mean_z,
        "peak_z": peak_z,
        "max_unitarity_drift": float(max_drift),
    }


def run_b73() -> Dict[str, Any]:
    """Run all B7.3 wavepacket vs. classical geodesic focusing simulations."""
    L = 30.0
    z_grid = np.linspace(0.005, L, 3000)
    z0, sigma0, k0 = 12.0, 1.2, 3.0
    psi0 = make_initial_wavepacket(z_grid, z0=z0, sigma0=sigma0, k0=k0)
    dtau = 0.005
    n_steps = 800  # tau_final = 4.0; bounce at tau_hit = z0/(2*k0) = 2.0 -> returns to z ~ 12

    # 1. Limit-point regime:
    #    (a) Regime II kappa = 0.64, xi = 0 -> nu = 1.25
    #    (b) Regime III kappa = 2.25, xi = -0.8 -> nu = sqrt((3 + 5.6)/6.75) = 1.128749
    lp_cases = [
        ("regime_II_minimal_k0p64", 0.64, 0.0, 1.25),
        ("regime_III_nonmin_k2p25_xim0p8", 2.25, -0.8, math.sqrt((3.0 + 4.0 * 1.75 * 0.8) / 6.75)),
    ]
    lp_results: Dict[str, Any] = {}
    for name, kap, xi_val, nu_val in lp_cases:
        k_n, E_n, Phi = compute_bessel_modes(nu_val, theta_sa=0.0, L=L, n_modes=180, z_grid=z_grid)
        spec_res = propagate_spectral_crank_nicolson(E_n, Phi, z_grid, psi0, dtau=dtau, n_steps=n_steps)
        # Cross-check with real-space FD Crank-Nicolson
        V_grid = (nu_val**2 - 0.25) / (z_grid**2)
        fd_res = propagate_fd_crank_nicolson(z_grid, V_grid, psi0, dtau=dtau, n_steps=n_steps)
        l2_diff = math.sqrt(
            float(np.trapezoid(np.abs(spec_res["psi_final"] - fd_res["psi_final"]) ** 2, z_grid))
        )
        lp_results[name] = {
            "kappa": kap,
            "xi": xi_val,
            "nu": nu_val,
            "proj_norm_sq": spec_res["proj_norm_sq"],
            "spectral_unitarity_drift": spec_res["max_unitarity_drift"],
            "fd_unitarity_drift": fd_res["max_unitarity_drift"],
            "spectral_vs_fd_l2_diff": l2_diff,
            "final_mean_z": spec_res["mean_z"][-1],
            "min_mean_z_during_bounce": float(min(spec_res["mean_z"])),
        }

    # 2. Limit-circle regime: Regime III benchmark kappa = 2.25, xi = 0 => nu = 2/3
    #    Sweep theta_SA in {0, pi/6, pi/4, pi/3, 5*pi/12} (tan(theta_SA) >= 0: pure scattering)
    nu_lc = 2.0 / 3.0
    theta_list = [0.0, math.pi / 6.0, math.pi / 4.0, math.pi / 3.0, 5.0 * math.pi / 12.0]
    lc_results: List[Dict[str, Any]] = []
    psi_friedrichs_final = None

    # Also FD cross-check at Friedrichs theta_SA = 0
    k_f, E_f, Phi_f = compute_bessel_modes(nu_lc, theta_sa=0.0, L=L, n_modes=180, z_grid=z_grid)
    fd_lc_friedrichs = propagate_fd_crank_nicolson(
        z_grid, (nu_lc**2 - 0.25) / (z_grid**2), psi0, dtau=dtau, n_steps=n_steps
    )

    for th in theta_list:
        k_n, E_n, Phi = compute_bessel_modes(nu_lc, theta_sa=th, L=L, n_modes=180, z_grid=z_grid)
        spec_res = propagate_spectral_crank_nicolson(E_n, Phi, z_grid, psi0, dtau=dtau, n_steps=n_steps)
        if psi_friedrichs_final is None:
            psi_friedrichs_final = spec_res["psi_final"]
            fd_l2_diff = math.sqrt(
                float(
                    np.trapezoid(
                        np.abs(psi_friedrichs_final - fd_lc_friedrichs["psi_final"]) ** 2, z_grid
                    )
                )
            )
        else:
            fd_l2_diff = None

        overlap = complex(np.trapezoid(np.conj(psi_friedrichs_final) * spec_res["psi_final"], z_grid))
        num_phase_diff = float(np.angle(overlap))
        ana_r0 = reflection_amplitude(k0, nu_lc, 0.0)
        ana_rth = reflection_amplitude(k0, nu_lc, th)
        ana_phase_diff = float(np.angle(ana_rth / ana_r0))
        # Wrap phase residual to [-pi, pi]
        phase_err = abs(float(np.angle(np.exp(1j * (num_phase_diff - ana_phase_diff)))))

        lc_results.append(
            {
                "theta_SA": th,
                "theta_over_pi": th / math.pi,
                "proj_norm_sq": spec_res["proj_norm_sq"],
                "spectral_unitarity_drift": spec_res["max_unitarity_drift"],
                "final_mean_z": spec_res["mean_z"][-1],
                "overlap_abs_with_friedrichs": abs(overlap),
                "wavepacket_phase_shift_rad": num_phase_diff,
                "analytic_smatrix_phase_shift_rad": ana_phase_diff,
                "phase_match_err_rad": phase_err,
                "fd_friedrichs_l2_diff": fd_l2_diff,
            }
        )

    # 3. kappa = 4 smooth C^omega control on extended domain z in [-L, L]
    z_ext = np.linspace(-L, L, 6001)
    psi0_ext = make_initial_wavepacket(z_ext, z0=z0, sigma0=sigma0, k0=k0)
    V_ext = np.zeros_like(z_ext)
    fd_kap4 = propagate_fd_crank_nicolson(z_ext, V_ext, psi0_ext, dtau=dtau, n_steps=n_steps)
    psi_k4_final = fd_kap4["psi_final"]
    mask_trans = z_ext < 0.0
    trans_prob = float(np.trapezoid(np.abs(psi_k4_final[mask_trans]) ** 2, z_ext[mask_trans]))
    refl_prob = float(np.trapezoid(np.abs(psi_k4_final[~mask_trans]) ** 2, z_ext[~mask_trans]))

    # 4. Relativistic Klein-Gordon unitary bounce vs. classical null geodesic focusing at kappa = 2.25
    #    p(2.25) = (2 - 1.5)/(3*1.5) = 1/9, k = 1/8, alpha_0 = -1/8
    p_b = 1.0 / 9.0
    alpha0_b = -1.0 / 8.0
    kg_res = propagate_relativistic_kg_spectral(k_f, Phi_f, z_grid, psi0, T_max=24.0, n_times=121)
    T_vals = kg_res["T_grid"]
    # Classical ingoing null geodesic z_null(T) = z0 - T terminates at T_hit = z0 = 12.0
    z_null = np.maximum(0.0, z0 - T_vals)
    lam_ratio = (z_null / z0) ** (1.0 - 2.0 * p_b)  # finite affine parameter collapse
    u_ratio = (z_null / z0) ** (1.0 / (1.0 - alpha0_b))  # finite proper distance collapse

    return {
        "grid_params": {"L": L, "nz": len(z_grid), "n_modes": 180, "z0": z0, "sigma0": sigma0, "k0": k0},
        "limit_point": lp_results,
        "limit_circle_kappa_2p25": lc_results,
        "kappa4_analytic_control": {
            "final_mean_z": fd_kap4["mean_z"][-1],
            "unitarity_drift": fd_kap4["max_unitarity_drift"],
            "transmission_prob_z_lt_0": trans_prob,
            "reflection_prob_z_gt_0": refl_prob,
        },
        "relativistic_kg_vs_geodesic": {
            "kappa": 2.25,
            "p": p_b,
            "T_hit_classical": z0,
            "kg_unitarity_drift": kg_res["max_unitarity_drift"],
            "kg_mean_z_at_T0": float(kg_res["mean_z"][0]),
            "kg_mean_z_at_Thit": float(kg_res["mean_z"][len(T_vals) // 2]),
            "kg_mean_z_at_T24": float(kg_res["mean_z"][-1]),
            "classical_z_at_Thit": float(z_null[len(T_vals) // 2]),
            "classical_affine_at_Thit": float(lam_ratio[len(T_vals) // 2]),
            "classical_u_at_Thit": float(u_ratio[len(T_vals) // 2]),
        },
    }


if __name__ == "__main__":
    import json

    out = run_b73()
    print(json.dumps(out, indent=2))
