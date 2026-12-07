"""Breakthrough B3.1: Quantum Fisher Information (QFI) & Entanglement Ceiling
for Ultralight Dilaton Dark Matter (ULDM) Clocks and Atom Gradiometers.

Derives and verifies symbolically (SymPy) and numerically (exact Lindblad
density-matrix evolution + optimization):
  1. Exact analytical QFI for N-atom Coherent Spin States (SQL), GHZ states,
     and Spin-Squeezed States (SSS / Kitagawa-Ueda One-Axis Twisting) under
     local Markovian Lindblad dephasing gamma_phi.
  2. Exact optimal interrogation time T_opt (Huelga SQL=GHZ equivalence and
     exact SSS transcendental optimality (1 - x) exp(x) = 1 - xi_0^2), proving
     the exact Escher-Huelga e-fold QFI rate ceiling where phase diffusion
     restores classical sqrt(N) scaling.
  3. Exact WEKK-SUT parameter coupling |d_e(S)| = 2 / sqrt(3 + S) QFI Jacobian
     F_Q(S) = F_Q(|d_e|) / (3 + S)^3, combined with finite ULDM virial coherence
     tau_coh = 2*pi*hbar / (m_phi * v_0^2), Ornstein-Uhlenbeck filter W_OU,
     and coherent-to-incoherent Fisher information crossover.
  4. Application to 229Th/87Sr nuclear-optical clocks and AION/MAGIS/AEDGE
     atom gradiometers, mapping entanglement-enhanced vs. SQL-saturated regimes.
"""

from __future__ import annotations

import math
from typing import Dict, Any, List

import numpy as np
import sympy as sp
from scipy import linalg, optimize


# CODATA 2018 / SI exact constants (consistent with real_life_physics_bridge)
C_LIGHT = 299792458.0
H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
E_CHARGE = 1.602176634e-19
EV_TO_J = E_CHARGE
MPL_RED_GEV = 2.4353e18
MPL_RED_EV = MPL_RED_GEV * 1e9
RHO_DM_GEV_CM3 = 0.40
V0_VIRIAL = 220.0e3  # m/s standard halo virial speed
K_TH = 5900.0        # Beeks et al. (2025) 229Th sensitivity factor
DE_MICROSCOPE = 2.074e-6


def verify_b31_symbolic() -> Dict[str, Any]:
    """Run exact SymPy symbolic proofs for B3.1 with zero residuals."""
    N = sp.Symbol("N", positive=True)
    theta, Omega0, T, gamma, xi2, C0 = sp.symbols(
        "theta Omega_0 T gamma_phi xi_0^2 C_0", positive=True
    )
    S = sp.Symbol("S", positive=True)
    x = sp.Symbol("x", positive=True)

    # 1. Exact QFI for CSS (SQL) and GHZ under local Lindblad dephasing gamma_phi
    fq_sql = N * (Omega0 * T) ** 2 * sp.exp(-2 * gamma * T)
    fq_ghz = N**2 * (Omega0 * T) ** 2 * sp.exp(-2 * N * gamma * T)

    rate_sql = fq_sql / T
    rate_ghz = fq_ghz / T

    # Solve d(rate)/dT = 0
    T_opt_sql = sp.solve(sp.Eq(sp.diff(rate_sql, T), 0), T)[0]
    T_opt_ghz = sp.solve(sp.Eq(sp.diff(rate_ghz, T), 0), T)[0]

    rate_sql_max = sp.simplify(rate_sql.subs(T, T_opt_sql))
    rate_ghz_max = sp.simplify(rate_ghz.subs(T, T_opt_ghz))
    huelga_diff = sp.simplify(rate_ghz_max - rate_sql_max)

    # 2. Exact Spin-Squeezed State (SSS) Fisher rate:
    # F_SSS(T) = N * C0^2 * (Omega0 * T)^2 / (exp(2*gamma*T) - 1 + xi0^2)
    # Dimensionless variable x = 2 * gamma * T:
    # rate_SSS = (N * C0^2 * Omega0^2 / (2 * gamma)) * x / (exp(x) - 1 + xi2)
    g_sss = x / (sp.exp(x) - 1 + xi2)
    dg_dx = sp.factor(sp.diff(g_sss, x))
    expected_num = (1 - x) * sp.exp(x) - (1 - xi2)
    sss_deriv_diff = sp.simplify(
        dg_dx * (sp.exp(x) - 1 + xi2) ** 2 - expected_num
    )

    # At x_opt where (1 - x_opt)*exp(x_opt) = 1 - xi2,
    # exp(x_opt) - 1 + xi2 = x_opt * exp(x_opt), so g_sss(x_opt) = exp(-x_opt)
    x_opt = sp.Symbol("x_opt", positive=True)
    g_at_opt = sp.simplify(
        (x_opt / (sp.exp(x_opt) - 1 + xi2)).subs(
            xi2, 1 - (1 - x_opt) * sp.exp(x_opt)
        )
    )
    escher_ratio_at_opt = sp.simplify((g_at_opt / (1 / sp.E)))
    escher_ceiling = sp.limit(escher_ratio_at_opt, x_opt, 0)

    # Small-xi2 asymptotic expansion of optimality equation (1 - x)*exp(x) = 1 - xi2
    lhs_series = sp.series((1 - x) * sp.exp(x) - 1, x, 0, 4).removeO()
    lhs_diff = sp.simplify(lhs_series - (-x**2 / 2 - x**3 / 3))

    # 3. Exact Kitagawa-Ueda One-Axis Twisting (OAT) contrast and variance identities
    mu = sp.Symbol("mu", real=True)
    Jx_oat = (N / 2) * sp.cos(mu / 2) ** (N - 1)
    # Check Taylor expansion for small mu: <Jx> = N/2 * (1 - (N-1)/8 * mu^2 + ...)
    Jx_series = sp.series(Jx_oat, mu, 0, 3).removeO()
    Jx_expected = (N / 2) * (1 - (N - 1) * mu**2 / 8)
    oat_jx_diff = sp.simplify(Jx_series - Jx_expected)

    # 4. WEKK-SUT coupling Jacobian |d_e(S)| = 2 / sqrt(3 + S)
    de_S = 2 / sp.sqrt(3 + S)
    dde_dS = sp.diff(de_S, S)
    jacobian_sq = sp.simplify(dde_dS**2)
    expected_jac_sq = 1 / (3 + S) ** 3
    wekk_jac_diff = sp.simplify(jacobian_sq - expected_jac_sq)

    # 5. Exact Ornstein-Uhlenbeck finite virial coherence integral:
    # Var(\int_0^T dt cos/phase) filter W_OU(T, tau_c) = (2/T^2) \int_0^T (T - s) exp(-s/tau_c) ds
    s, tau_c = sp.symbols("s tau_c", positive=True)
    w_ou = sp.simplify(
        (2 / T**2) * sp.integrate((T - s) * sp.exp(-s / tau_c), (s, 0, T))
    )
    w_ou_expected = (2 * tau_c / T) * (1 - (tau_c / T) * (1 - sp.exp(-T / tau_c)))
    ou_diff = sp.simplify(w_ou - w_ou_expected)
    ou_lim_coh = sp.limit(w_ou, tau_c, sp.oo)
    ou_lim_incoh = sp.simplify(sp.limit(w_ou * (T / (2 * tau_c)), T, sp.oo))

    # 6. Complex-Gaussian incoherent cell Fisher information I_cell(theta)
    sigma_c2 = sp.Symbol("sigma_c2", positive=True)
    z_sq = sp.Symbol("z_sq", positive=True)
    Sigma = theta**2 + sigma_c2
    ln_p = -sp.log(sp.pi * Sigma) - z_sq / Sigma
    score = sp.diff(ln_p, theta)
    # E[(z_sq/Sigma - 1)^2] = 1 for exponential z_sq ~ Exp(1/Sigma)
    score_factor = sp.simplify(score / (z_sq / Sigma - 1))
    I_cell = sp.simplify(score_factor**2)
    I_cell_expected = 4 * theta**2 / (theta**2 + sigma_c2) ** 2
    incoh_fi_diff = sp.simplify(I_cell - I_cell_expected)

    checks = {
        "T_opt_sql": str(T_opt_sql),
        "T_opt_ghz": str(T_opt_ghz),
        "rate_sql_max": str(rate_sql_max),
        "huelga_ghz_minus_sql_residual": str(huelga_diff),
        "sss_deriv_numerator_residual": str(sss_deriv_diff),
        "sss_g_at_opt": str(g_at_opt),
        "escher_ceiling_ratio": str(escher_ceiling),
        "sss_small_xi_series_residual": str(lhs_diff),
        "oat_jx_series_residual": str(oat_jx_diff),
        "wekk_coupling_jacobian_residual": str(wekk_jac_diff),
        "ou_filter_integral_residual": str(ou_diff),
        "ou_coherent_limit": str(ou_lim_coh),
        "ou_incoherent_limit_normalized": str(ou_lim_incoh),
        "incoherent_cell_fi_residual": str(incoh_fi_diff),
    }

    passed = (
        T_opt_sql == 1 / (2 * gamma)
        and T_opt_ghz == 1 / (2 * N * gamma)
        and huelga_diff == 0
        and sss_deriv_diff == 0
        and sp.simplify(g_at_opt - sp.exp(-x_opt)) == 0
        and escher_ceiling == sp.E
        and lhs_diff == 0
        and oat_jx_diff == 0
        and wekk_jac_diff == 0
        and ou_diff == 0
        and ou_lim_coh == 1
        and ou_lim_incoh == 1
        and incoh_fi_diff == 0
    )
    return {"passed": bool(passed), "proofs": checks}


def _sld_qfi_numerical(rho: np.ndarray, drho_dtheta: np.ndarray) -> float:
    """Compute exact SLD Quantum Fisher Information F_Q = 2 sum_{j,k} |<j|drho|k>|^2 / (l_j + l_k)."""
    evals, evecs = np.linalg.eigh(rho)
    evals = np.maximum(evals, 0.0)
    drho_eig = evecs.conj().T @ drho_dtheta @ evecs
    fq = 0.0
    dim = len(evals)
    for j in range(dim):
        for k in range(dim):
            denom = evals[j] + evals[k]
            if denom > 1e-14:
                fq += 2.0 * (abs(drho_eig[j, k]) ** 2) / denom
    return float(np.real(fq))


def _collective_spin_ops(n_qubits: int) -> Dict[str, np.ndarray]:
    """Construct exact 2^N x 2^N collective spin operators Jx, Jy, Jz and local sz_list."""
    dim = 1 << n_qubits
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    id2 = np.eye(2, dtype=np.complex128)

    jx = np.zeros((dim, dim), dtype=np.complex128)
    jy = np.zeros((dim, dim), dtype=np.complex128)
    jz = np.zeros((dim, dim), dtype=np.complex128)
    sz_list: List[np.ndarray] = []

    for j in range(n_qubits):
        ops_x = [id2] * n_qubits
        ops_y = [id2] * n_qubits
        ops_z = [id2] * n_qubits
        ops_x[j] = sx
        ops_y[j] = sy
        ops_z[j] = sz
        mx = ops_x[0]
        my = ops_y[0]
        mz = ops_z[0]
        for k in range(1, n_qubits):
            mx = np.kron(mx, ops_x[k])
            my = np.kron(my, ops_y[k])
            mz = np.kron(mz, ops_z[k])
        jx += 0.5 * mx
        jy += 0.5 * my
        jz += 0.5 * mz
        sz_list.append(mz)

    return {"Jx": jx, "Jy": jy, "Jz": jz, "sz_list": sz_list}


def _apply_local_dephasing_and_rotation(
    psi0: np.ndarray,
    n_qubits: int,
    theta_val: float,
    omega0: float,
    t_int: float,
    gamma_phi: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact Lindblad solution for commuting H = omega0*theta*Jz + local dephasing."""
    # Exact closed-form action in computational basis |b1...bN>:
    # Under H = theta*Omega0*Jz, |b> acquires phase exp(-i * theta * Omega0 * m_z(b) * T)
    # Under local dephasing (gamma_phi/2)(sz rho sz - rho), |b><b'| decays by exp(-gamma_phi * T * d_H(b, b'))
    # where d_H is Hamming distance between bitstrings b and b'!
    dim = 1 << n_qubits
    idx = np.arange(dim, dtype=np.int64)
    # Compute z-projection m_z = (N - 2*popcount)/2 and pairwise Hamming distance
    bits = ((idx[:, None] >> np.arange(n_qubits)) & 1).astype(np.int64)
    popcount = np.sum(bits, axis=1)
    mz = 0.5 * (n_qubits - 2.0 * popcount)
    hamming = np.sum(bits[:, None, :] != bits[None, :, :], axis=2)

    rho0 = np.outer(psi0, psi0.conj())
    phase_diff = -1.0j * omega0 * t_int * (mz[:, None] - mz[None, :])
    damp = np.exp(-gamma_phi * t_int * hamming)
    phase = np.exp(theta_val * phase_diff)
    rho_t = rho0 * damp * phase
    drho_dtheta = rho_t * phase_diff
    return rho_t, drho_dtheta


def verify_exact_lindblad_density_matrix() -> Dict[str, Any]:
    """Verify analytical CSS, GHZ, and OAT QFI formulas against exact 2^N Lindblad matrices."""
    omega0 = 1.5
    theta_val = 0.2
    gamma_phi = 0.25
    t_vals = [0.2, 0.8, 2.0]
    results = []

    for n_q in [4, 6]:
        dim = 1 << n_q
        ops = _collective_spin_ops(n_q)
        # 1. CSS |+>_x^{\otimes N}
        psi_css = np.ones(dim, dtype=np.complex128) / math.sqrt(dim)
        # 2. GHZ (|0...0> + |1...1>)/sqrt(2)
        psi_ghz = np.zeros(dim, dtype=np.complex128)
        psi_ghz[0] = 1.0 / math.sqrt(2.0)
        psi_ghz[-1] = 1.0 / math.sqrt(2.0)
        # 3. Kitagawa-Ueda OAT squeezed state rotated to squeeze Jy
        mu = 0.65
        u_oat = linalg.expm(-1.0j * (mu / 2.0) * (ops["Jz"] @ ops["Jz"]))
        psi_oat_raw = u_oat @ psi_css
        # Optimal rotation around Jx to align squeezed quadrature with Jy
        a_ku = 1.0 - math.cos(mu) ** (n_q - 2)
        b_ku = 4.0 * math.sin(mu / 2.0) * (math.cos(mu / 2.0) ** (n_q - 2))
        delta_opt = 0.5 * math.atan2(b_ku, a_ku)
        # Rotate around Jx by (pi/2 - delta_opt) so minimal variance is along Jy?
        # Let's determine exact optimal rotation around Jx numerically from covariance of (Jy, Jz)
        jy_ev = np.real(psi_oat_raw.conj() @ ops["Jy"] @ psi_oat_raw)
        jz_ev = np.real(psi_oat_raw.conj() @ ops["Jz"] @ psi_oat_raw)
        v_yy = np.real(psi_oat_raw.conj() @ (ops["Jy"] @ ops["Jy"]) @ psi_oat_raw) - jy_ev**2
        v_zz = np.real(psi_oat_raw.conj() @ (ops["Jz"] @ ops["Jz"]) @ psi_oat_raw) - jz_ev**2
        v_yz = 0.5 * np.real(
            psi_oat_raw.conj() @ (ops["Jy"] @ ops["Jz"] + ops["Jz"] @ ops["Jy"]) @ psi_oat_raw
        ) - jy_ev * jz_ev
        phi_rot = 0.5 * math.atan2(2.0 * v_yz, v_zz - v_yy)
        u_rot = linalg.expm(-1.0j * phi_rot * ops["Jx"])
        psi_oat = u_rot @ psi_oat_raw
        c0_oat = float(np.real(psi_oat.conj() @ ops["Jx"] @ psi_oat) / (0.5 * n_q))
        var_jy0 = float(np.real(psi_oat.conj() @ (ops["Jy"] @ ops["Jy"]) @ psi_oat))
        xi0_sq = float(var_jy0 / (0.25 * n_q))

        for t_int in t_vals:
            rho_c, dr_c = _apply_local_dephasing_and_rotation(psi_css, n_q, theta_val, omega0, t_int, gamma_phi)
            fq_c_num = _sld_qfi_numerical(rho_c, dr_c)
            fq_c_ana = n_q * (omega0 * t_int) ** 2 * math.exp(-2.0 * gamma_phi * t_int)

            rho_g, dr_g = _apply_local_dephasing_and_rotation(psi_ghz, n_q, theta_val, omega0, t_int, gamma_phi)
            fq_g_num = _sld_qfi_numerical(rho_g, dr_g)
            fq_g_ana = (n_q**2) * (omega0 * t_int) ** 2 * math.exp(-2.0 * n_q * gamma_phi * t_int)

            rho_o, dr_o = _apply_local_dephasing_and_rotation(psi_oat, n_q, theta_val, omega0, t_int, gamma_phi)
            fq_o_sld = _sld_qfi_numerical(rho_o, dr_o)
            # Moment-based Cramér-Rao lower bound F_SSS <= F_Q(SLD)
            f_sss_cr = (
                n_q
                * (c0_oat**2)
                * (omega0 * t_int) ** 2
                / (math.exp(2.0 * gamma_phi * t_int) - 1.0 + xi0_sq)
            )
            results.append({
                "N": n_q,
                "T": t_int,
                "fq_sql_num": fq_c_num,
                "fq_sql_ana": fq_c_ana,
                "sql_rel_err": abs(fq_c_num - fq_c_ana) / fq_c_ana,
                "fq_ghz_num": fq_g_num,
                "fq_ghz_ana": fq_g_ana,
                "ghz_rel_err": abs(fq_g_num - fq_g_ana) / max(fq_g_ana, 1e-30),
                "fq_oat_sld": fq_o_sld,
                "f_sss_moment_bound": f_sss_cr,
                "sld_ge_moment": bool(fq_o_sld + 1e-9 >= f_sss_cr),
                "xi0_sq_oat": xi0_sq,
                "c0_oat": c0_oat,
            })

    max_sql_err = max(r["sql_rel_err"] for r in results)
    max_ghz_err = max(r["ghz_rel_err"] for r in results)
    all_sld_ge_cr = all(r["sld_ge_moment"] for r in results)
    passed = (max_sql_err < 1e-10) and (max_ghz_err < 1e-10) and all_sld_ge_cr
    return {
        "passed": bool(passed),
        "max_sql_rel_err": max_sql_err,
        "max_ghz_rel_err": max_ghz_err,
        "all_sld_ge_moment_bound": all_sld_ge_cr,
        "cases": results,
    }


def solve_sss_optimal_x(xi0_sq: float) -> float:
    """Solve (1 - x) exp(x) = 1 - xi0^2 for x = 2 * gamma_phi * T_opt in (0, 1]."""
    if xi0_sq >= 1.0:
        return 1.0
    if xi0_sq <= 0.0:
        return 0.0
    rhs = 1.0 - xi0_sq
    return float(
        optimize.brentq(lambda x: (1.0 - x) * math.exp(x) - rhs, 1e-12, 1.0)
    )


def uldm_halo_params(m_phi_ev: float, rho_dm_gev_cm3: float = RHO_DM_GEV_CM3) -> Dict[str, float]:
    """Compute ULDM frequency, virial coherence time tau_coh, and |d_e|=1 fractional alpha shift."""
    f0_hz = m_phi_ev * EV_TO_J / H_PLANCK
    omega_phi = 2.0 * math.pi * f0_hz
    tau_coh_s = H_PLANCK / (m_phi_ev * EV_TO_J * (V0_VIRIAL / C_LIGHT) ** 2)
    lambda_c_m = HBAR / ((m_phi_ev * EV_TO_J / C_LIGHT) * (V0_VIRIAL / math.sqrt(2.0)))
    # Convert rho_DM from GeV/cm^3 to eV^4 using hbar*c in eV*cm
    hbar_c_ev_cm = (HBAR * C_LIGHT / E_CHARGE) * 100.0
    rho_ev4 = rho_dm_gev_cm3 * 1e9 * (hbar_c_ev_cm**3)
    # RMS fractional alpha amplitude at |d_e| = 1 (matching Paper 13 Table 1)
    delta_alpha_unit_de = math.sqrt(rho_ev4) / (MPL_RED_EV * m_phi_ev)
    return {
        "m_phi_eV": m_phi_ev,
        "f0_Hz": f0_hz,
        "omega_phi_rad_s": omega_phi,
        "tau_coh_s": tau_coh_s,
        "lambda_c_m": lambda_c_m,
        "delta_alpha_per_unit_de": delta_alpha_unit_de,
    }


def _w_ou_filter(t_val: float, tau_c: float) -> float:
    """Numerically stable Ornstein-Uhlenbeck coherence filter W_OU(T / tau_coh)."""
    x = t_val / tau_c
    if x < 1e-4:
        return 1.0 - x / 3.0 + (x * x) / 12.0 - (x * x * x) / 60.0
    return (2.0 / x) * (1.0 - (-math.expm1(-x)) / x)


def compute_uldm_entanglement_landscape() -> Dict[str, Any]:
    """Evaluate B3.1 QFI, T_opt, entanglement advantage ceiling, and 229Th/AION benchmarks."""
    # 1. Dimensionless Fisher rate curves vs x = 2 * gamma_phi * T
    x_grid = np.geomspace(1e-4, 4.0, 200)
    curves = {
        "x_grid": x_grid.tolist(),
        "sql_rate_norm": (x_grid * np.exp(-x_grid)).tolist(),
    }
    xi_benchmarks = [1.0, 0.1, 0.01, 1e-3]
    sss_benchmarks: Dict[str, Any] = {}
    for xi2 in xi_benchmarks:
        x_opt = solve_sss_optimal_x(xi2)
        g_max = math.exp(-x_opt)
        gain_over_sql = g_max / math.exp(-1.0)
        t_ratio_to_sql = x_opt
        sss_benchmarks[f"xi2_{xi2:g}"] = {
            "xi0_sq": xi2,
            "squeezing_dB": -10.0 * math.log10(xi2),
            "x_opt": x_opt,
            "T_opt_over_T_sql": t_ratio_to_sql,
            "g_max": g_max,
            "qfi_rate_gain_over_sql": gain_over_sql,
            "amplitude_gain_over_sql": math.sqrt(gain_over_sql),
            "escher_ceiling_e": math.e,
            "rate_curve": (x_grid / (np.exp(x_grid) - 1.0 + xi2)).tolist(),
        }

    # 2. Finite dead-time T_d and finite ULDM coherence tau_coh impact on entanglement advantage
    # If T is constrained by dead time (T_d * 2*gamma_phi = eta_d) or ULDM virial coherence
    # (tau_coh * 2*gamma_phi = eta_c), evaluate actual optimal QFI rate gain over SQL!
    n_scan = np.geomspace(1e2, 1e8, 37)
    n_scaling_rows: List[Dict[str, float]] = []
    # Example benchmark regimes:
    # (A) Dephasing-limited regime: gamma_phi = 0.5 s^-1, tau_coh >> T_opt (e.g. m_phi = 1e-16 eV), T_d = 0
    # (B) Dead-time / short-coherence regime: gamma_phi = 0.05 s^-1, T_cap = 0.5 s (2*gamma*T_cap = 0.05)
    #     e.g. resonant half-cycle at f0 = 1 Hz (m_phi = 4.14e-15 eV) or fast cycle
    for n_val in n_scan:
        xi2_oat = max(1.0 / n_val, float(n_val ** (-2.0 / 3.0)))
        c0_oat = math.exp(-0.25 * (n_val ** (-1.0 / 3.0)))  # contrast near OAT optimum
        # Regime A: free T under Markovian dephasing (x_opt free)
        x_opt_oat = solve_sss_optimal_x(xi2_oat)
        gain_free_oat = (c0_oat**2) * math.exp(1.0 - x_opt_oat)
        gain_free_ghz = 1.0  # Huelga theorem: exact 1.0
        # Regime B: coherence/resonant capped at x_cap = 0.02 (e.g. 2*gamma_phi*T_cap = 0.02)
        x_cap = 0.02
        rate_sql_cap = x_cap * math.exp(-x_cap)
        rate_oat_cap = (c0_oat**2) * x_cap / (math.exp(x_cap) - 1.0 + xi2_oat)
        rate_ghz_cap = n_val * x_cap * math.exp(-n_val * x_cap)
        n_scaling_rows.append({
            "N": float(n_val),
            "xi2_oat": xi2_oat,
            "c0_oat": c0_oat,
            "qfi_gain_free_oat": gain_free_oat,
            "qfi_gain_free_ghz": gain_free_ghz,
            "qfi_gain_capped_oat": rate_oat_cap / rate_sql_cap,
            "qfi_gain_capped_ghz": rate_ghz_cap / rate_sql_cap,
        })

    # 3. WEKK-SUT 229Th / 87Sr Clock and AION Atom Gradiometer Concrete Table
    # Benchmark parameters:
    # - 229Th solid-state / ion clock: N_Th = 1e4 (ion/lattice) vs 1e12 (CaF2 crystal),
    #   gamma_phi = 0.2 s^-1 (T_opt^SQL = 2.5 s), xi0^2 = 0.05 (13 dB squeezing, achievable)
    # - AION-100 Goal: N = 1e8 Sr atoms, T = 1.4 s, n_LMT = 40000, gamma_phi = 0.05 s^-1,
    #   xi0^2 = 0.01 (20 dB squeezing)
    masses_ev = [1e-21, 1e-19, 1e-18, 1e-16, 1e-15, 1e-14]
    clock_table: List[Dict[str, Any]] = []
    # Reference 229Th clock: N = 1e5, Omega_0 at |d_e|=1 from K_Th * delta_alpha * 2*pi*nu_Th
    nu_th_hz = 2.020407384e15  # 229Th nuclear clock frequency ~ 2.02 PHz (Zhang et al. 2024)
    gamma_clock = 0.25         # s^-1 (T_opt^SQL = 2.0 s)
    t_dead_clock = 0.2         # s preparation/readout dead time
    xi2_clock = 0.05           # 13 dB spin squeezing
    n_atoms_clock = 1.0e5
    t_tot_campaign = 1.0e5     # ~1.16 days benchmark campaign

    for m_ev in masses_ev:
        hp = uldm_halo_params(m_ev)
        # Effective signal coupling rate Omega_0 (rad/s per unit |d_e|)
        # Note: for oscillating field at f0, resonant or quasi-static half-cycle T_eff = min(T, 1/(2*f0))
        omega0_unit_de = 2.0 * math.pi * nu_th_hz * K_TH * hp["delta_alpha_per_unit_de"]
        # Effective interrogation cap set by half-period 1/(2*f0) and tau_coh
        t_half_period = 0.5 / hp["f0_Hz"]
        t_cap = min(t_half_period, hp["tau_coh_s"])

        # Optimize T in (0, t_cap] maximizing Fisher rate F_Q(T)/(T + T_d) * W_OU(T/tau_coh)
        def _rate_sql(t_val: float) -> float:
            w_ou = _w_ou_filter(t_val, hp["tau_coh_s"])
            return n_atoms_clock * (omega0_unit_de * t_val) ** 2 * math.exp(-2.0 * gamma_clock * t_val) * w_ou / (t_val + t_dead_clock)

        def _rate_sss(t_val: float) -> float:
            w_ou = _w_ou_filter(t_val, hp["tau_coh_s"])
            denom = math.exp(2.0 * gamma_clock * t_val) - 1.0 + xi2_clock
            return n_atoms_clock * (omega0_unit_de * t_val) ** 2 * w_ou / (denom * (t_val + t_dead_clock))

        res_sql = optimize.minimize_scalar(lambda t: -_rate_sql(t), bounds=(1e-4, min(t_cap, 20.0)), method="bounded")
        res_sss = optimize.minimize_scalar(lambda t: -_rate_sss(t), bounds=(1e-4, min(t_cap, 20.0)), method="bounded")
        t_opt_sql_num = float(res_sql.x)
        t_opt_sss_num = float(res_sss.x)
        r_sql_best = float(-res_sql.fun)
        r_sss_best = float(-res_sss.fun)

        # Total Fisher info over t_tot_campaign (accounting for coherent vs incoherent cells)
        if t_tot_campaign <= hp["tau_coh_s"]:
            fq_tot_sql = r_sql_best * t_tot_campaign
            fq_tot_sss = r_sss_best * t_tot_campaign
            de_5sig_sql = 5.0 / math.sqrt(fq_tot_sql)
            de_5sig_sss = 5.0 / math.sqrt(fq_tot_sss)
            regime = "coherent"
        else:
            # Incoherent power SNR ~ theta^2 * sqrt(T_tot * tau_coh) * R_rate
            # 5-sigma amplitude threshold: theta^2 * sqrt(T_tot * tau_coh) * R_rate = 5^2 (or Bonferroni)
            n_coh_cells = t_tot_campaign / hp["tau_coh_s"]
            de_5sig_sql = math.sqrt(5.0 / (math.sqrt(n_coh_cells) * hp["tau_coh_s"] * r_sql_best))
            de_5sig_sss = math.sqrt(5.0 / (math.sqrt(n_coh_cells) * hp["tau_coh_s"] * r_sss_best))
            regime = "incoherent"

        # Convert |d_e| threshold to WEKK-SUT S reach: S = (2/|d_e|)^2 - 3
        s_5sig_sql = (2.0 / de_5sig_sql) ** 2 - 3.0
        s_5sig_sss = (2.0 / de_5sig_sss) ** 2 - 3.0

        clock_table.append({
            **hp,
            "omega0_unit_de_rad_s": omega0_unit_de,
            "t_cap_s": t_cap,
            "regime_at_1e5s": regime,
            "T_opt_sql_s": t_opt_sql_num,
            "T_opt_sss_s": t_opt_sss_num,
            "rate_sql_per_s": r_sql_best,
            "rate_sss_per_s": r_sss_best,
            "qfi_rate_gain": r_sss_best / r_sql_best,
            "de_5sig_sql": de_5sig_sql,
            "de_5sig_sss": de_5sig_sss,
            "S_5sig_sql": s_5sig_sql,
            "S_5sig_sss": s_5sig_sss,
        })

    # 4. Atom Gradiometer Entanglement Ceiling (AION-100, AION-km, AEDGE)
    # Using resonant Mach-Zehnder phase kernel from Paper 13:
    # Phi_res = 8 * n_LMT * (omega_Sr / m_phi) * (sqrt(rho_DM)/(M_Pl * m_phi)) * sin^2(m_phi*T/2) * sin(m_phi*L/2)
    # Wait: in gradiometer at resonance m_phi * T = pi, effective per-atom phase per unit |de| is:
    # phi_unit(T) = (4 * delta_alpha_unit * 2*pi*nu_Sr / m_phi_rad_s) * sin^2(m_phi_rad_s*T/2) * |sin(m_phi_rad_s*L/(2c))|
    # Actually Paper 13 Table 2 gives exact Phi(MIC) at |d_e|=2.074e-6:
    # AION-100 Goal: L=100 m, T=1.40 s, n_LMT=40000, f_res=0.3571 Hz -> Phi(MIC)=2.91e-7 rad
    # AION-km: L=2000 m, T=5.00 s, n_LMT=40000, f_res=0.1000 Hz -> Phi(MIC)=2.08e-5 rad
    # AEDGE: L=4.4e7 m, T=600 s, n_LMT=1000, f_res=8.33e-4 Hz -> Phi(MIC)=1.338 rad
    gradiometer_benchmarks = [
        {"name": "AION-100 (Goal)", "L_m": 100.0, "T_s": 1.40, "n_LMT": 40000, "Phi_MIC_rad": 2.91e-7, "N_atoms": 1.0e8, "gamma_phi": 0.15, "xi2_target": 0.01},
        {"name": "AION-km (2km)",   "L_m": 2000.0, "T_s": 5.00, "n_LMT": 40000, "Phi_MIC_rad": 2.08e-5, "N_atoms": 1.0e8, "gamma_phi": 0.08, "xi2_target": 0.01},
        {"name": "AEDGE (MEO)",     "L_m": 4.4e7, "T_s": 600.0, "n_LMT": 1000,  "Phi_MIC_rad": 1.338,   "N_atoms": 1.0e8, "gamma_phi": 5.0e-4, "xi2_target": 0.01},
    ]
    gradiometer_table: List[Dict[str, Any]] = []
    for gb in gradiometer_benchmarks:
        t_shot = gb["T_s"]
        g_phi = gb["gamma_phi"]
        xi2 = gb["xi2_target"]
        n_at = gb["N_atoms"]
        phi_unit = gb["Phi_MIC_rad"] / DE_MICROSCOPE
        f_res = 1.0 / (2.0 * t_shot)
        m_res_ev = f_res * H_PLANCK / EV_TO_J
        tau_c_res = uldm_halo_params(m_res_ev)["tau_coh_s"]
        w_ou = _w_ou_filter(t_shot, tau_c_res)
        # Single-shot QFI per atom for SQL vs SSS at fixed resonant T_s
        x_shot = 2.0 * g_phi * t_shot
        fq_sql_shot = n_at * (phi_unit**2) * math.exp(-x_shot) * w_ou
        fq_sss_shot = n_at * (phi_unit**2) * w_ou / (math.exp(x_shot) - 1.0 + xi2)
        # Note: GHZ on N=1e8 atoms has exp(-2*N*gamma*T) ~ exp(-1e7) = 0 (total collapse!)
        qfi_gain_sss = fq_sss_shot / fq_sql_shot
        # Saturation atom number N_sat for OAT where xi_OAT^2 ~ N^(-2/3) equals exp(x_shot) - 1
        n_sat_oat = (max(math.exp(x_shot) - 1.0, 1e-12)) ** (-1.5)
        n_sat_ghz = 1.0 / max(x_shot, 1e-12)
        gradiometer_table.append({
            **gb,
            "f_res_Hz": f_res,
            "m_res_eV": m_res_ev,
            "tau_coh_s": tau_c_res,
            "x_2gammaT": x_shot,
            "fq_sql_shot": fq_sql_shot,
            "fq_sss_shot": fq_sss_shot,
            "sss_qfi_gain_at_resonant_T": qfi_gain_sss,
            "sss_amp_gain_at_resonant_T": math.sqrt(qfi_gain_sss),
            "N_sat_GHZ": n_sat_ghz,
            "N_sat_OAT": n_sat_oat,
        })

    return {
        "curves": curves,
        "sss_benchmarks": sss_benchmarks,
        "n_scaling_rows": n_scaling_rows,
        "clock_benchmark_params": {
            "nu_Th_Hz": nu_th_hz,
            "K_Th": K_TH,
            "N_atoms": n_atoms_clock,
            "gamma_phi_s_inv": gamma_clock,
            "T_dead_s": t_dead_clock,
            "xi0_sq": xi2_clock,
            "T_tot_s": t_tot_campaign,
        },
        "clock_uldm_table": clock_table,
        "gradiometer_uldm_table": gradiometer_table,
    }


def run_b31() -> Dict[str, Any]:
    """Execute all B3.1 symbolic proofs, exact Lindblad checks, and ULDM landscape."""
    sym = verify_b31_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"B3.1 SymPy verification failed: {sym}")
    lind = verify_exact_lindblad_density_matrix()
    if not lind["passed"]:
        raise AssertionError(f"B3.1 Lindblad density-matrix check failed: {lind}")
    land = compute_uldm_entanglement_landscape()
    return {
        "symbolic": sym,
        "lindblad_exact_check": lind,
        "landscape": land,
    }


if __name__ == "__main__":
    out = run_b31()
    print("[B3.1] SymPy passed:", out["symbolic"]["passed"])
    print("[B3.1] Lindblad 2^N exact check passed:", out["lindblad_exact_check"]["passed"],
          f"(max SQL err={out['lindblad_exact_check']['max_sql_rel_err']:.2e}, GHZ err={out['lindblad_exact_check']['max_ghz_rel_err']:.2e})")
    for k, v in out["landscape"]["sss_benchmarks"].items():
        print(f"  {k}: x_opt={v['x_opt']:.4f}, gain={v['qfi_rate_gain_over_sql']:.4f}x (ceiling e={v['escher_ceiling_e']:.4f})")
    for row in out["landscape"]["clock_uldm_table"]:
        print(f"  m={row['m_phi_eV']:.0e} eV: tau_coh={row['tau_coh_s']:.2e} s, T_opt(SQL/SSS)=({row['T_opt_sql_s']:.3f}/{row['T_opt_sss_s']:.3f})s, gain={row['qfi_rate_gain']:.3f}x, |de|_5sig_SSS={row['de_5sig_sss']:.2e}")
