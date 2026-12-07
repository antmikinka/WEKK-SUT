"""wekk_bridge_kernels: Singularity-Safe Unitary, Langer-SWKB, and Shock-Capturing Solver Library.

Reusable scientific-computing kernels packaged from the WEKK-SUT Quantum-Classical Bridge:
  1. BesselSpectralPropagator & CrankNicolsonFDSolver (from Paper Q7):
       Unitary evolution for i d(psi)/dtau = (-d^2/dz^2 + (nu^2 - 1/4)/z^2 + V_reg(z)) psi
       in Weyl limit-point (nu >= 1) and limit-circle (0 < nu < 1, theta_SA in [0, pi))
       regimes, achieving machine-precision norm drift (< 1e-13), plus relativistic
       Klein-Gordon evolution exp(-i T sqrt(H)).
  2. LangerSWKBEigensolver (from Paper Q1):
       Singular Sturm-Liouville & SUSY-QM eigensolver applying the Langer +1/(4 x^2)
       endpoint counterterm and exact supersymmetric SWKB quantization, eliminating
       naive WKB failure at regular singular endpoints (-1/(4 x^2), +3/(4 x^2), l(l+1)/r^2).
  3. MUSCLKTHyperbolicSolver (from Paper Q6):
       Conservative 2nd-order MUSCL finite-volume + Kurganov-Tadmor local Lax-Friedrichs
       Riemann solver with TVD slope limiters (MC, Minmod, Van Leer) and SSPRK2 time
       integration for planar and spherical nonlinear hyperbolic PDEs & shock capture.

Baselines included strictly for benchmark comparisons:
  - naive_explicit_euler_1_over_z2
  - naive_wkb_quantize
  - naive_lax_wendroff_burgers
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Literal, Optional, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as spla
import scipy.optimize as spo
import scipy.special as sps

__all__ = [
    "BesselSpectralPropagator",
    "CrankNicolsonFDSolver",
    "LangerSWKBEigensolver",
    "MUSCLKTHyperbolicSolver",
    "hankel_reflection_amplitude",
    "naive_explicit_euler_1_over_z2",
    "naive_lax_wendroff_burgers",
    "naive_wkb_quantize",
]


# ==============================================================================
# 1. Q7 KERNEL: Singularity-Safe Unitary 1/z^2 Bessel-Spectral & CN Solvers
# ==============================================================================


def hankel_reflection_amplitude(
    k_z: float, nu: float, theta_sa: float, mu0: float = 1.0
) -> complex:
    """Exact Hankel S-matrix reflection coefficient R(k_z; nu, theta_SA) with |R| == 1."""
    if nu >= 1.0 - 1e-12 or abs(theta_sa) < 1e-14:
        gamma = 0.0
    else:
        gamma = (
            math.tan(theta_sa)
            * (math.gamma(1.0 - nu) / math.gamma(1.0 + nu))
            * ((k_z / (2.0 * mu0)) ** (2.0 * nu))
        )
    phase_pre = np.exp(-1j * (nu + 0.5) * math.pi)
    num = 1.0 + gamma * np.exp(1j * nu * math.pi)
    den = 1.0 + gamma * np.exp(-1j * nu * math.pi)
    return complex(phase_pre * (num / den))


@dataclass
class BesselSpectralPropagator:
    """Unitary spectral Crank-Nicolson & Klein-Gordon propagator for H_nu = -d_z^2 + (nu^2-1/4)/z^2."""

    nu: float
    theta_sa: float = 0.0
    domain_length: float = 30.0
    n_modes: int = 180
    n_grid: int = 3000
    mu0: float = 1.0

    def __post_init__(self) -> None:
        if self.nu <= 0.0:
            raise ValueError("Bessel order nu must be strictly positive (nu > 0).")
        self.z_grid = np.linspace(0.005, self.domain_length, self.n_grid, dtype=np.float64)
        self.k_roots, self.eigenvalues, self.modes = self._build_orthonormal_basis()

    def _secular(self, k: float) -> float:
        L = self.domain_length
        if self.nu >= 1.0 - 1e-12 or abs(self.theta_sa) < 1e-14:
            return float(sps.jv(self.nu, k * L))
        c1 = math.cos(self.theta_sa) * math.gamma(1.0 + self.nu) * ((2.0 * self.mu0 / k) ** self.nu)
        c2 = math.sin(self.theta_sa) * math.gamma(1.0 - self.nu) * ((2.0 * self.mu0 / k) ** (-self.nu))
        return float(c1 * sps.jv(self.nu, k * L) + c2 * sps.jv(-self.nu, k * L))

    def _build_orthonormal_basis(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        L = self.domain_length
        u_quad = np.linspace(1e-5, 1.0, 5000)
        z_quad = L * (u_quad**2)
        w_quad = 2.0 * L * u_quad

        k_max = (self.n_modes + 12) * math.pi / L
        k_scan = np.linspace(1e-3, k_max, max(8000, self.n_modes * 70))
        f_scan = np.array([self._secular(float(kv)) for kv in k_scan])

        roots: List[float] = []
        for i in range(len(k_scan) - 1):
            if f_scan[i] == 0.0:
                roots.append(float(k_scan[i]))
            elif f_scan[i] * f_scan[i + 1] < 0.0:
                rt = spo.brentq(self._secular, float(k_scan[i]), float(k_scan[i + 1]), xtol=1e-13)
                roots.append(float(rt))
            if len(roots) >= self.n_modes:
                break

        if len(roots) < self.n_modes:
            raise RuntimeError(f"Found {len(roots)} < {self.n_modes} Bessel roots for nu={self.nu}.")

        k_roots = np.array(roots[: self.n_modes], dtype=np.float64)
        Phi = np.zeros((self.n_modes, len(self.z_grid)), dtype=np.float64)
        is_friedrichs = (self.nu >= 1.0 - 1e-12) or (abs(self.theta_sa) < 1e-14)
        for idx, kn in enumerate(k_roots):
            if is_friedrichs:
                raw_q = np.sqrt(z_quad) * sps.jv(self.nu, kn * z_quad)
                raw_g = np.sqrt(self.z_grid) * sps.jv(self.nu, kn * self.z_grid)
            else:
                c1 = math.cos(self.theta_sa) * math.gamma(1.0 + self.nu) * ((2.0 * self.mu0 / kn) ** self.nu)
                c2 = math.sin(self.theta_sa) * math.gamma(1.0 - self.nu) * ((2.0 * self.mu0 / kn) ** (-self.nu))
                raw_q = np.sqrt(z_quad) * (c1 * sps.jv(self.nu, kn * z_quad) + c2 * sps.jv(-self.nu, kn * z_quad))
                raw_g = np.sqrt(self.z_grid) * (c1 * sps.jv(self.nu, kn * self.z_grid) + c2 * sps.jv(-self.nu, kn * self.z_grid))
            norm = math.sqrt(float(np.trapezoid((raw_q * raw_q) * w_quad, u_quad)))
            Phi[idx] = raw_g / norm
        return k_roots, k_roots**2, Phi

    def gaussian_packet(
        self, z0: float = 12.0, sigma0: float = 1.2, k0: float = 3.0
    ) -> np.ndarray:
        """Create normalized incoming Gaussian wavepacket moving toward z -> 0."""
        psi = np.exp(-((self.z_grid - z0) ** 2) / (4.0 * sigma0**2) - 1j * k0 * (self.z_grid - z0))
        norm = math.sqrt(float(np.trapezoid(np.abs(psi) ** 2, self.z_grid)))
        return psi / norm

    def propagate_schrodinger(
        self, psi0: np.ndarray, dtau: float = 0.005, n_steps: int = 800
    ) -> Dict[str, Any]:
        """Propagate i d(psi)/dtau = H_nu psi via exact Cayley unitary multipliers."""
        c0 = np.array(
            [np.trapezoid(self.modes[n] * psi0, self.z_grid) for n in range(self.n_modes)],
            dtype=np.complex128,
        )
        proj_norm_sq = float(np.sum(np.abs(c0) ** 2))
        step_mult = (1.0 - 0.5j * dtau * self.eigenvalues) / (1.0 + 0.5j * dtau * self.eigenvalues)

        c = c0.copy()
        max_drift = 0.0
        taus = [0.0]
        mean_z = [float(np.trapezoid(self.z_grid * np.abs(c0 @ self.modes) ** 2, self.z_grid))]
        for m in range(1, n_steps + 1):
            c *= step_mult
            nsq = float(np.sum(np.abs(c) ** 2))
            max_drift = max(max_drift, abs(nsq - proj_norm_sq))
            if m % 20 == 0 or m == n_steps:
                psi_t = c @ self.modes
                taus.append(float(m * dtau))
                mean_z.append(float(np.trapezoid(self.z_grid * np.abs(psi_t) ** 2, self.z_grid)))

        return {
            "psi_final": c @ self.modes,
            "proj_norm_sq": proj_norm_sq,
            "max_unitarity_drift": float(max_drift),
            "taus": taus,
            "mean_z": mean_z,
        }

    def propagate_klein_gordon(
        self, psi0: np.ndarray, T_max: float = 24.0, n_times: int = 121
    ) -> Dict[str, Any]:
        """Unitary relativistic evolution psi(z, T) = sum_n c_n exp(-i k_n T) phi_n(z)."""
        c0 = np.array(
            [np.trapezoid(self.modes[n] * psi0, self.z_grid) for n in range(self.n_modes)],
            dtype=np.complex128,
        )
        proj_norm_sq = float(np.sum(np.abs(c0) ** 2))
        T_grid = np.linspace(0.0, T_max, n_times)
        mean_z = np.zeros(n_times, dtype=np.float64)
        max_drift = 0.0
        for it, t_val in enumerate(T_grid):
            cT = c0 * np.exp(-1j * self.k_roots * t_val)
            psi_t = cT @ self.modes
            mean_z[it] = float(np.trapezoid(self.z_grid * np.abs(psi_t) ** 2, self.z_grid))
            max_drift = max(max_drift, abs(float(np.sum(np.abs(cT) ** 2)) - proj_norm_sq))
        return {"T_grid": T_grid, "mean_z": mean_z, "max_unitarity_drift": float(max_drift)}


class CrankNicolsonFDSolver:
    """Real-space tridiagonal finite-difference Crank-Nicolson solver for 1D Schrodinger."""

    @staticmethod
    def propagate(
        z_grid: np.ndarray,
        V_grid: np.ndarray,
        psi0: np.ndarray,
        dtau: float = 0.005,
        n_steps: int = 800,
    ) -> Dict[str, Any]:
        dz = float(z_grid[1] - z_grid[0])
        M = len(z_grid) - 2
        diag_H = 2.0 / (dz**2) + V_grid[1:-1]
        off_H = -1.0 / (dz**2) * np.ones(M - 1, dtype=np.float64)

        alpha = 0.5j * dtau
        ab = np.zeros((3, M), dtype=np.complex128)
        ab[0, 1:] = alpha * off_H
        ab[1, :] = 1.0 + alpha * diag_H
        ab[2, :-1] = alpha * off_H

        rhs_main = 1.0 - alpha * diag_H
        rhs_off = -alpha * off_H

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
            psi[1:-1] = spla.solve_banded((1, 1), ab, rhs, overwrite_b=True, check_finite=False)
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


def naive_explicit_euler_1_over_z2(
    z_grid: np.ndarray,
    V_grid: np.ndarray,
    psi0: np.ndarray,
    dtau: float = 0.005,
    n_steps: int = 800,
) -> Dict[str, Any]:
    """Naive explicit forward-Euler FD baseline (non-unitary / CFL-unstable on 1/z^2)."""
    dz = float(z_grid[1] - z_grid[0])
    psi = psi0.copy().astype(np.complex128)
    psi[0] = 0.0
    psi[-1] = 0.0
    norm0_sq = float(np.trapezoid(np.abs(psi) ** 2, z_grid))
    max_drift = 0.0
    diverged = False
    for _ in range(n_steps):
        lap = (psi[2:] - 2.0 * psi[1:-1] + psi[:-2]) / (dz**2)
        h_psi = -lap + V_grid[1:-1] * psi[1:-1]
        psi[1:-1] = psi[1:-1] - 1j * dtau * h_psi
        if not np.all(np.isfinite(psi)) or np.max(np.abs(psi)) > 1e6:
            diverged = True
            max_drift = float("inf")
            break
        nsq = float(np.trapezoid(np.abs(psi) ** 2, z_grid))
        max_drift = max(max_drift, abs(nsq - norm0_sq))
    return {
        "diverged": diverged,
        "max_unitarity_drift": float(max_drift),
        "final_norm_sq": float(np.trapezoid(np.abs(psi) ** 2, z_grid)) if not diverged else float("inf"),
    }


# ==============================================================================
# 2. Q1 KERNEL: Langer-WKB & Supersymmetric SWKB Eigensolver
# ==============================================================================


class LangerSWKBEigensolver:
    """Singularity-safe Langer-WKB and exact Supersymmetric SWKB eigensolver."""

    @staticmethod
    def solve_langer_wkb(
        potential_fn: Callable[[float], float],
        domain: Tuple[float, float],
        n_states: int,
        hbar_eff: float = 1.0,
        singular_left: bool = False,
        singular_right: bool = False,
        endpoint_geometry: Literal["planar", "trigonometric"] = "planar",
        e_bounds: Tuple[float, float] = (1e-6, 500.0),
    ) -> np.ndarray:
        """Compute bound eigenvalues via Langer-modified Bohr-Sommerfeld quantization.

        Applies Langer counterterms:
          - endpoint_geometry='planar': +1/(4*(z-a)^2) and/or +1/(4*(b-z)^2)
            (exact for single-endpoint radial problems such as 3D Coulomb / HO).
          - endpoint_geometry='trigonometric': +(pi/(2*L))^2 * sec^2(pi*(z - m)/L)
            where L = b - a, m = (a + b)/2 (exact Olver-Langer map on bounded
            two-sided regular singular intervals such as AdS4 braneworlds).
        """
        a, b = domain
        length = b - a
        mid = 0.5 * (a + b)

        def v_langer(z: float) -> float:
            val = potential_fn(z)
            if endpoint_geometry == "trigonometric" and singular_left and singular_right:
                arg = math.pi * (z - mid) / length
                c_val = math.cos(arg)
                val += 0.25 * ((math.pi / length) ** 2) / max(c_val * c_val, 1e-24)
            else:
                if singular_left:
                    val += 0.25 / max((z - a) ** 2, 1e-24)
                if singular_right:
                    val += 0.25 / max((b - z) ** 2, 1e-24)
            return val

        # Sample interior to bracket turning points robustly
        z_samp = np.linspace(a + 1e-5 * (b - a), b - 1e-5 * (b - a), 1200)
        v_samp = np.array([v_langer(float(zv)) for zv in z_samp])
        v_min = float(np.min(v_samp))

        def phase_integral(E_val: float) -> float:
            mask = v_samp < E_val
            if not np.any(mask):
                return 0.0
            idx_true = np.where(mask)[0]
            i_l, i_r = int(idx_true[0]), int(idx_true[-1])
            zl = (
                spo.brentq(lambda zz: v_langer(zz) - E_val, float(z_samp[i_l - 1]), float(z_samp[i_l]))
                if i_l > 0
                else a + 1e-8 * (b - a)
            )
            zr = (
                spo.brentq(lambda zz: v_langer(zz) - E_val, float(z_samp[i_r]), float(z_samp[i_r + 1]))
                if i_r < len(z_samp) - 1
                else b - 1e-8 * (b - a)
            )
            val, _ = spi.quad(
                lambda zz: math.sqrt(max(0.0, E_val - v_langer(zz))),
                zl,
                zr,
                epsabs=1e-10,
                epsrel=1e-10,
                limit=150,
            )
            return float(val)

        e_lo = max(e_bounds[0], v_min + 1e-5)
        e_hi = e_bounds[1]
        eigs: List[float] = []
        for n in range(n_states):
            target = (n + 0.5) * math.pi * hbar_eff
            # Expand upper bound dynamically if needed
            hi_cur = e_hi
            while phase_integral(hi_cur) < target:
                hi_cur *= 2.0
                if hi_cur > 1e8:
                    raise RuntimeError("Failed to bracket Langer-WKB eigenvalue.")
            e_sol = spo.brentq(lambda ee: phase_integral(ee) - target, e_lo, hi_cur, xtol=1e-11)
            eigs.append(float(e_sol))
            e_lo = float(e_sol) + 1e-7
        return np.array(eigs, dtype=np.float64)

    @staticmethod
    def solve_swkb(
        superpotential_fn: Callable[[float], float],
        domain: Tuple[float, float],
        n_states: int,
        hbar_eff: float = 1.0,
        unbroken_susy_ground: bool = True,
        e_bounds: Tuple[float, float] = (1e-6, 500.0),
    ) -> np.ndarray:
        """Compute eigenvalues via exact Comtet-Bandrauk-Campbell SWKB quantization.

        Solves int_{z_-}^{z_+} sqrt(E - W(z)^2) dz = n * pi * hbar_eff.
        """
        a, b = domain
        z_samp = np.linspace(a + 1e-5 * (b - a), b - 1e-5 * (b - a), 1200)
        w2_samp = np.array([superpotential_fn(float(zv)) ** 2 for zv in z_samp])
        w2_min = float(np.min(w2_samp))

        def swkb_integral(E_val: float) -> float:
            if E_val <= w2_min:
                return 0.0
            mask = w2_samp < E_val
            if not np.any(mask):
                return 0.0
            idx_true = np.where(mask)[0]
            i_l, i_r = int(idx_true[0]), int(idx_true[-1])
            zl = (
                spo.brentq(
                    lambda zz: superpotential_fn(zz) ** 2 - E_val,
                    float(z_samp[i_l - 1]),
                    float(z_samp[i_l]),
                )
                if i_l > 0
                else a + 1e-8 * (b - a)
            )
            zr = (
                spo.brentq(
                    lambda zz: superpotential_fn(zz) ** 2 - E_val,
                    float(z_samp[i_r]),
                    float(z_samp[i_r + 1]),
                )
                if i_r < len(z_samp) - 1
                else b - 1e-8 * (b - a)
            )
            val, _ = spi.quad(
                lambda zz: math.sqrt(max(0.0, E_val - superpotential_fn(zz) ** 2)),
                zl,
                zr,
                epsabs=1e-10,
                epsrel=1e-10,
                limit=150,
            )
            return float(val)

        eigs: List[float] = []
        start_n = 0
        if unbroken_susy_ground:
            eigs.append(0.0)
            start_n = 1

        e_lo = max(e_bounds[0], w2_min + 1e-6)
        for n in range(start_n, n_states):
            target = n * math.pi * hbar_eff
            hi_cur = e_bounds[1]
            while swkb_integral(hi_cur) < target:
                hi_cur *= 2.0
            e_sol = spo.brentq(lambda ee: swkb_integral(ee) - target, e_lo, hi_cur, xtol=1e-11)
            eigs.append(float(e_sol))
            e_lo = float(e_sol) + 1e-7
        return np.array(eigs, dtype=np.float64)


def naive_wkb_quantize(
    potential_fn: Callable[[float], float],
    domain: Tuple[float, float],
    n_states: int,
    hbar_eff: float = 1.0,
    e_bounds: Tuple[float, float] = (1e-4, 500.0),
) -> np.ndarray:
    """Naive Bohr-Sommerfeld WKB without Langer +1/(4 x^2) shift (baseline for error comparison)."""
    return LangerSWKBEigensolver.solve_langer_wkb(
        potential_fn=potential_fn,
        domain=domain,
        n_states=n_states,
        hbar_eff=hbar_eff,
        singular_left=False,
        singular_right=False,
        e_bounds=e_bounds,
    )


# ==============================================================================
# 3. Q6 KERNEL: Conservative MUSCL-KT Hyperbolic Shock-Capturing Solver
# ==============================================================================


class MUSCLKTHyperbolicSolver:
    """2nd-order MUSCL-Kurganov-Tadmor finite-volume solver with TVD limiters and SSPRK2."""

    @staticmethod
    def slope_limit(a: np.ndarray, b: np.ndarray, limiter: Literal["mc", "minmod", "vanleer"] = "mc") -> np.ndarray:
        same_sign = (a * b) > 0.0
        if limiter == "minmod":
            mag = np.minimum(np.abs(a), np.abs(b))
            return np.where(same_sign, np.sign(a) * mag, 0.0)
        if limiter == "vanleer":
            denom = np.where(same_sign, np.abs(a) + np.abs(b), 1.0)
            return np.where(same_sign, np.sign(a) * (2.0 * np.abs(a) * np.abs(b)) / denom, 0.0)
        # Monotonized Central (MC)
        c = 0.5 * (a + b)
        mag = np.minimum(2.0 * np.abs(a), np.minimum(2.0 * np.abs(b), np.abs(c)))
        return np.where(same_sign, np.sign(a) * mag, 0.0)

    @classmethod
    def solve_system_1d(
        cls,
        x_centers: np.ndarray,
        q0: np.ndarray,
        flux_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
        max_wave_speed_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
        source_fn: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
        t_end: float = 1.0,
        cfl: float = 0.40,
        limiter: Literal["mc", "minmod", "vanleer"] = "mc",
        bc: Literal["outflow", "periodic"] = "outflow",
    ) -> Dict[str, Any]:
        """Integrate d_t q + d_x F(q, x) = S(q, x) for shape (n_vars, n_cells) state array `q`."""
        q = np.array(q0, dtype=np.float64, copy=True)
        if q.ndim == 1:
            q = q[None, :]
        n_vars, n_cells = q.shape
        dx = float(x_centers[1] - x_centers[0])
        x_if = 0.5 * (x_centers[:-1] + x_centers[1:])

        def step_rhs(q_s: np.ndarray) -> Tuple[np.ndarray, float]:
            # Pad 1 ghost cell on each side
            q_pad = np.empty((n_vars, n_cells + 2), dtype=np.float64)
            q_pad[:, 1:-1] = q_s
            if bc == "periodic":
                q_pad[:, 0] = q_s[:, -1]
                q_pad[:, -1] = q_s[:, 0]
            else:
                q_pad[:, 0] = q_s[:, 0]
                q_pad[:, -1] = q_s[:, -1]

            dq = cls.slope_limit(
                q_pad[:, 1:-1] - q_pad[:, :-2],
                q_pad[:, 2:] - q_pad[:, 1:-1],
                limiter=limiter,
            )
            # Reconstruct at interior interfaces (n_cells - 1 interfaces)
            qL = q_s[:, :-1] + 0.5 * dq[:, :-1]
            qR = q_s[:, 1:] - 0.5 * dq[:, 1:]

            fL = flux_fn(qL, x_if)
            fR = flux_fn(qR, x_if)
            a_if = np.maximum(max_wave_speed_fn(qL, x_if), max_wave_speed_fn(qR, x_if))
            F_if = 0.5 * (fL + fR) - 0.5 * a_if[None, :] * (qR - qL)

            dq_dt = np.zeros_like(q_s)
            dq_dt[:, 1:-1] = -(F_if[:, 1:] - F_if[:, :-1]) / dx
            if bc == "periodic":
                # Boundary interface between cell -1 and cell 0
                qL_b = q_s[:, -1:] + 0.5 * dq[:, -1:]
                qR_b = q_s[:, :1] - 0.5 * dq[:, :1]
                xb = np.array([x_centers[-1] + 0.5 * dx])
                a_b = np.maximum(max_wave_speed_fn(qL_b, xb), max_wave_speed_fn(qR_b, xb))
                F_b = 0.5 * (flux_fn(qL_b, xb) + flux_fn(qR_b, xb)) - 0.5 * a_b[None, :] * (qR_b - qL_b)
                dq_dt[:, 0] = -(F_if[:, 0] - F_b[:, 0]) / dx
                dq_dt[:, -1] = -(F_b[:, 0] - F_if[:, -1]) / dx

            if source_fn is not None:
                dq_dt += source_fn(q_s, x_centers)

            max_spd = float(np.max(max_wave_speed_fn(q_s, x_centers)))
            return dq_dt, max_spd

        t_cur = 0.0
        steps = 0
        tv_hist = [float(np.sum(np.abs(np.diff(q[0]))))]
        mass0 = float(np.sum(q[0]) * dx)
        max_mass_err = 0.0

        while t_cur < t_end and steps < 40000:
            k1, spd1 = step_rhs(q)
            dt = min(cfl * dx / max(spd1, 1e-6), t_end - t_cur)
            q1 = q + dt * k1
            k2, _ = step_rhs(q1)
            q = 0.5 * (q + q1 + dt * k2)
            t_cur += dt
            steps += 1
            tv_hist.append(float(np.sum(np.abs(np.diff(q[0])))))
            max_mass_err = max(max_mass_err, abs(float(np.sum(q[0]) * dx) - mass0))

        return {
            "q_final": q,
            "steps": steps,
            "t_final": t_cur,
            "tv_initial": tv_hist[0],
            "tv_max": float(max(tv_hist)),
            "tv_final": tv_hist[-1],
            "tvd_ratio_max_over_init": float(max(tv_hist) / max(tv_hist[0], 1e-15)),
            "max_mass_conservation_err": float(max_mass_err),
        }

    @classmethod
    def solve_braided_acoustic_shock(
        cls,
        x_b: float = 1.0,
        r0: float = 12.0,
        k_w: float = math.pi,
        u0_amp: float = 0.12,
        n_cells: int = 800,
        spherical: bool = True,
        t_end_factor: float = 1.15,
    ) -> Dict[str, Any]:
        """Q6 Galileon-dilaton braided acoustic spherical/planar shock benchmark."""
        c0 = math.sqrt((8.0 - x_b) / (12.0 + 3.0 * x_b))
        gnl = -6.0 * x_b / ((4.0 + x_b) ** 2 * c0)
        t_planar = 1.0 / (abs(gnl) * k_w * u0_amp)
        t_sph = (r0 / c0) * math.expm1(c0 * t_planar / r0)
        t_ref = t_sph if spherical else t_planar
        t_end = t_end_factor * t_ref

        sigma_env = 2.8
        r_min = max(1.5, r0 - 3.5 * sigma_env)
        r_max = r0 + c0 * t_end + 3.5 * sigma_env
        dr = (r_max - r_min) / n_cells
        r_c = r_min + (np.arange(n_cells) + 0.5) * dr
        geom = 1.0 if spherical else 0.0

        u_init = u0_amp * np.exp(-(((r_c - r0) / sigma_env) ** 2)) * np.sin(k_w * (r_c - r0))
        U0 = (r_c**geom) * u_init
        V0 = U0 / c0
        q0 = np.vstack([U0, V0])

        def flux_fn(q_arr: np.ndarray, r_arr: np.ndarray) -> np.ndarray:
            U_s, V_s = q_arr[0], q_arr[1]
            v_t = V_s / (r_arr**geom)
            F1 = (c0**2) * V_s + (c0**2) * gnl * (v_t * V_s)
            F2 = U_s
            return np.vstack([F1, F2])

        def speed_fn(q_arr: np.ndarray, r_arr: np.ndarray) -> np.ndarray:
            V_s = q_arr[1]
            v_t = V_s / (r_arr**geom)
            return np.sqrt(np.clip((c0**2) + 2.0 * (c0**2) * gnl * v_t, 0.01, 0.99))

        def source_fn(q_arr: np.ndarray, r_arr: np.ndarray) -> np.ndarray:
            if not spherical:
                return np.zeros_like(q_arr)
            U_s, V_s = q_arr[0], q_arr[1]
            v_t = V_s / r_arr
            F1 = (c0**2) * V_s + (c0**2) * gnl * (v_t * V_s)
            return np.vstack([-F1 / r_arr, U_s / r_arr])

        out = cls.solve_system_1d(
            x_centers=r_c,
            q0=q0,
            flux_fn=flux_fn,
            max_wave_speed_fn=speed_fn,
            source_fn=source_fn,
            t_end=t_end,
            cfl=0.40,
            limiter="mc",
            bc="outflow",
        )
        U_fin = out["q_final"][0]
        u_fin = U_fin / (r_c**geom)
        max_cs = float(np.max(c0 + gnl * u_fin))
        out.update(
            {
                "r_grid": r_c,
                "u_init": u_init,
                "u_final": u_fin,
                "t_shock_analytical": float(t_ref),
                "max_cs_observed": max_cs,
                "subluminal": bool(max_cs < 1.0),
            }
        )
        return out


def naive_lax_wendroff_burgers(
    x_grid: np.ndarray, u0: np.ndarray, t_end: float = 0.6, cfl: float = 0.45
) -> Dict[str, Any]:
    """Naive 2nd-order Lax-Wendroff scheme for d_t u + d_x(u^2/2) = 0 (produces Gibbs oscillations)."""
    u = u0.copy().astype(np.float64)
    dx = float(x_grid[1] - x_grid[0])
    tv0 = float(np.sum(np.abs(np.diff(u))))
    tv_max = tv0
    t_cur = 0.0
    while t_cur < t_end:
        max_spd = max(float(np.max(np.abs(u))), 1e-4)
        dt = min(cfl * dx / max_spd, t_end - t_cur)
        lam = dt / dx
        u_pad = np.concatenate([[u[-1]], u, [u[0]]])
        f_pad = 0.5 * (u_pad**2)
        # Lax-Wendroff two-step Richtmyer
        u_half = 0.5 * (u_pad[1:] + u_pad[:-1]) - 0.5 * lam * (f_pad[1:] - f_pad[:-1])
        f_half = 0.5 * (u_half**2)
        u = u - lam * (f_half[1:] - f_half[:-1])
        t_cur += dt
        tv_max = max(tv_max, float(np.sum(np.abs(np.diff(u)))))
    return {
        "u_final": u,
        "tv_initial": tv0,
        "tv_max": float(tv_max),
        "tv_final": float(np.sum(np.abs(np.diff(u)))),
        "tvd_ratio_max_over_init": float(tv_max / max(tv0, 1e-15)),
        "overshoot_above_max_u0": float(np.max(u) - np.max(u0)),
    }
