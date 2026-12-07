"""T15.1: SYS-15 Autonomous Quantum Cryo-Lab-on-a-Chip Symbolic Proofs,
Dual-Range Primary MQT Thermometry, and Q11 Solver Kernel Integration.

Read-only anchors:
  - Q2 / Q10: Whitney A3-cusp rf-SQUID primary thermometer & AQFP switching
  - Q5 / Q10: Laplace Fisher-Zero x_* = 1.19967864... & two-point modulation lift
  - Q9: 4 K tensioned BeCu/Au Faraday/thermal shield mechanics & leakage budget
  - Q11: wekk_bridge_kernels (LangerSWKBEigensolver, CrankNicolsonFDSolver,
         BesselSpectralPropagator, MUSCLKTHyperbolicSolver)
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
BRIDGE_ROOT = REPO_ROOT / "quantum_classical_bridge"
T11_DIR = BRIDGE_ROOT / "track11_elastomer_solver_tech"
if str(T11_DIR) not in sys.path:
    sys.path.insert(0, str(T11_DIR))

from wekk_bridge_kernels import (  # noqa: E402
    BesselSpectralPropagator,
    CrankNicolsonFDSolver,
    LangerSWKBEigensolver,
    MUSCLKTHyperbolicSolver,
    naive_explicit_euler_1_over_z2,
    naive_lax_wendroff_burgers,
    naive_wkb_quantize,
)

# CODATA 2018/2022 SI exact constants
HBAR_SI = 1.054571817e-34      # J*s
KB_SI = 1.380649e-23           # J/K
E_CHARGE_SI = 1.602176634e-19  # C
PHI0_SI = 2.067833848e-15      # Wb (h / 2e)


def verify_sys15_sympy() -> Dict[str, Any]:
    """Verify 14 exact zero-residual symbolic identities unifying Q2, Q5, Q9, Q10, and Q11."""
    # 1. A3 cusp rf-SQUID derivatives at (beta_L = 1, phi_ext = pi, phi = pi)
    th, bL, dphi = sp.symbols("th bL dphi", real=True)
    U_sq = (sp.pi + th - (sp.pi + dphi)) ** 2 / (2 * bL) - sp.cos(sp.pi + th)
    res_cusp_d1 = sp.simplify(sp.diff(U_sq, th).subs({bL: 1, dphi: 0, th: 0}))
    res_cusp_d2 = sp.simplify(sp.diff(U_sq, th, 2).subs({bL: 1, dphi: 0, th: 0}))
    res_cusp_d3 = sp.simplify(sp.diff(U_sq, th, 3).subs({bL: 1, dphi: 0, th: 0}))
    res_cusp_d4 = sp.simplify(sp.diff(U_sq, th, 4).subs({bL: 1, dphi: 0, th: 0}) - 1)

    # 2. Crossover temperature T0 capacitive shunt scaling: T0(C2)/T0(C1) = sqrt(C1/C2)
    EJ, Phi0, hbar, kB, C1, C2, w_top_dim = sp.symbols(
        "EJ Phi0 hbar kB C1 C2 w_top_dim", positive=True
    )
    M1 = C1 * (Phi0 / (2 * sp.pi)) ** 2
    M2 = C2 * (Phi0 / (2 * sp.pi)) ** 2
    T0_1 = hbar * w_top_dim * sp.sqrt(EJ / M1) / (2 * sp.pi * kB)
    T0_2 = hbar * w_top_dim * sp.sqrt(EJ / M2) / (2 * sp.pi * kB)
    res_T0_shunt = sp.simplify(T0_2 / T0_1 - sp.sqrt(C1 / C2))

    # 3. Kurkijarvi 3-rate primary slope identity (Ic-prefactor independent)
    EjC, r1, r2, gam0, T_sym = sp.symbols("EjC r1 r2 gam0 T_sym", positive=True)
    X1 = (kB * T_sym / EjC) * sp.log(gam0 / r1)
    X2 = (kB * T_sym / EjC) * sp.log(gam0 / r2)
    res_3rate = sp.simplify((EjC / kB) * (X1 - X2) / sp.log(r2 / r1) - T_sym)

    # 4. Laplace Fisher-Zero pullback & non-vanishing curvature at x_*
    x, lam_t, xs, Fv, dm = sp.symbols("x lam_t xs Fv dm", positive=True)
    f_x = sp.tanh(x) + x / sp.cosh(x) ** 2
    th_x = 1 / (f_x + lam_t)
    dth_dx = sp.diff(th_x, x)
    dth_exp = -2 * (1 - x * sp.tanh(x)) / ((f_x + lam_t) ** 2 * sp.cosh(x) ** 2)
    res_pullback_jac = sp.simplify((dth_dx - dth_exp).rewrite(sp.exp))

    # At x_* tanh(x_*) = 1, f''(x_*) = -2*(xs^2 - 1)/xs != 0 => vartheta''(x_*) != 0
    df_sub = 2 * (1 - x * sp.tanh(x)) * (1 - sp.tanh(x) ** 2)
    d2f_at_xs = (
        -2 * (sp.tanh(x) + x * (1 - sp.tanh(x) ** 2)) * (1 - sp.tanh(x) ** 2)
        - 4 * (1 - x * sp.tanh(x)) * sp.tanh(x) * (1 - sp.tanh(x) ** 2)
    ).subs({sp.tanh(x): 1 / xs, x: xs})
    res_fpp_xs = sp.simplify(d2f_at_xs - (-2 * (xs**2 - 1) / xs))

    # 5. Two-point symmetric modulation lift at x_*: F_mod = (vartheta''(x_*)*dm)^2 * Fv
    vpp = sp.Symbol("vpp", positive=True)
    F_mod = sp.Rational(1, 2) * ((vpp * dm) ** 2 * Fv + (-vpp * dm) ** 2 * Fv)
    res_mod_lift = sp.simplify(F_mod - (vpp * dm) ** 2 * Fv)

    # 6. Bayesian / Kalman precision update law: J_post = J_prior + F_Q_eff
    # At Fisher-Zero (F_Q = 0), CRLB gain is identically zero; under modulation, precision strictly rises.
    J_pr, F_eff = sp.symbols("J_pr F_eff", positive=True)
    sigma2_post = 1 / (J_pr + F_eff)
    sigma2_prior = 1 / J_pr
    res_crlb_reduction = sp.simplify(
        (sigma2_prior - sigma2_post) - F_eff / (J_pr * (J_pr + F_eff))
    )

    # 7. Cascade Carnot wall-plug factor for multi-stage DR:
    Th, Tc, eta2, Qd = sp.symbols("Th Tc eta2 Qd", positive=True)
    cop_c = Tc / (Th - Tc)
    W_stage = Qd / (eta2 * cop_c)
    res_carnot = sp.simplify(W_stage - Qd * (Th - Tc) / (Tc * eta2))

    # 8. Multiplexed cryo-coax Fourier heat-load reduction factor:
    # Q_cond = N_lines * (A_cross / L_seg) * int_Tc^Th kappa(T) dT
    N_coax, N_mux, G_line = sp.symbols("N_coax N_mux G_line", positive=True)
    Q_ratio = (N_mux * G_line) / (N_coax * G_line)
    res_coax_mux = sp.simplify(Q_ratio - N_mux / N_coax)

    # 9. Q9 4 K tensioned BeCu/Au shield effective area stiffness & patch-leakage scaling
    T_tens, L_sh, D_flex, Vp, g_sub, eps0 = sp.symbols(
        "T_tens L_sh D_flex Vp g_sub eps0", positive=True
    )
    k_area = 8 * T_tens / L_sh**2 + 384 * D_flex / L_sh**4
    w_mid = (eps0 * Vp**2 / (2 * g_sub**2)) / k_area
    # Induced gravity-side leakage pressure dP_leak ~ 2 * eps0 * Vp^2 * w_mid / g_sub^3
    dP_leak = 2 * eps0 * Vp**2 * w_mid / g_sub**3
    res_shield_leak = sp.simplify(dP_leak - eps0**2 * Vp**4 / (k_area * g_sub**5))

    # 10. Q11 Langer endpoint counterterm for radial 1D Schrodinger at l=0..2:
    # Replacing l(l+1) with (l+1/2)^2 - 1/4 recovers Langer effective barrier
    l_q = sp.Symbol("l_q", real=True)
    res_langer = sp.simplify((l_q + sp.Rational(1, 2)) ** 2 - sp.Rational(1, 4) - l_q * (l_q + 1))

    residuals = {
        "squid_cusp_d1": str(res_cusp_d1),
        "squid_cusp_d2": str(res_cusp_d2),
        "squid_cusp_d3": str(res_cusp_d3),
        "squid_cusp_d4_minus_1": str(res_cusp_d4),
        "T0_shunt_capacitance_scaling": str(res_T0_shunt),
        "kurkijarvi_3rate_slope_identity": str(res_3rate),
        "laplace_pullback_jacobian": str(res_pullback_jac),
        "laplace_fpp_at_xstar": str(res_fpp_xs),
        "two_point_modulation_lift": str(res_mod_lift),
        "bayesian_crlb_precision_gain": str(res_crlb_reduction),
        "dr_carnot_wall_plug_identity": str(res_carnot),
        "coax_multiplex_heat_ratio": str(res_coax_mux),
        "q9_shield_electrostatic_leakage": str(res_shield_leak),
        "q11_langer_centrifugal_identity": str(res_langer),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in SYS-15: {residuals}")
    return {"all_zero_residuals": all_zero, "count": len(residuals), "residuals": residuals}


def squid_barrier_and_cgb(beta_L: float, dphi_ext: float) -> Dict[str, float]:
    """Compute exact rf-SQUID spinodal barrier, frequencies, and WKB bounce action."""
    if beta_L <= 1.0:
        raise ValueError("beta_L must exceed 1.0 for bistable cusp wedge.")
    phi_s = math.pi - math.acos(1.0 / beta_L)
    dphi_crit = float(math.sqrt(beta_L**2 - 1.0) - math.acos(1.0 / beta_L))
    if abs(dphi_ext) >= dphi_crit:
        raise ValueError("dphi_ext exceeds spinodal fold.")

    phi_ext = math.pi + dphi_ext
    phi_top_max = math.pi + math.acos(1.0 / beta_L)

    def dU_dphi(ph: float) -> float:
        return (ph - phi_ext) / beta_L + math.sin(ph)

    phi_L = float(opt.brentq(dU_dphi, 0.01, phi_s, xtol=1e-14))
    phi_top = float(opt.brentq(dU_dphi, phi_s, phi_top_max, xtol=1e-14))
    phi_R = float(opt.brentq(dU_dphi, phi_top_max, 2.0 * math.pi - 0.01, xtol=1e-14))

    def u_fn(ph: np.ndarray | float) -> np.ndarray | float:
        return ((ph - phi_ext) ** 2) / (2.0 * beta_L) - np.cos(ph)

    u_L = float(u_fn(phi_L))
    u_top = float(u_fn(phi_top))
    dU_EJ = u_top - u_L

    w2_L = 1.0 / beta_L + math.cos(phi_L)
    w2_top = -(1.0 / beta_L + math.cos(phi_top))

    if abs(dphi_ext) < 1e-12:
        phi_exit = phi_R
    elif dphi_ext > 0:
        phi_exit = float(opt.brentq(lambda ph: float(u_fn(ph)) - u_L, phi_top, phi_R, xtol=1e-14))
    else:
        phi_exit = float(opt.brentq(lambda ph: float(u_fn(ph)) - u_L, phi_L, phi_top, xtol=1e-14))

    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    mid = 0.5 * (phi_L + phi_exit)
    half = 0.5 * abs(phi_exit - phi_L)
    s_dimless = float(
        2.0 * half * np.sum(gl_w * np.sqrt(np.maximum(2.0 * (u_fn(mid + half * gl_x) - u_L), 0.0)))
    )

    return {
        "phi_L": phi_L,
        "phi_top": phi_top,
        "phi_R": phi_R,
        "dphi_crit": dphi_crit,
        "dU_over_EJ": float(dU_EJ),
        "w_meta_over_wJ": float(math.sqrt(w2_L)),
        "w_top_over_wJ": float(math.sqrt(w2_top)),
        "S_dimless": s_dimless,
    }


class DualRangeMQTThermometer:
    """Self-calibrating multi-shunt Nb rf-SQUID primary thermometer array (20 mK - 380 mK).

    Combines:
      - Unit A (unshunted,     C = 80 fF,  T0 = 195.88 mK): 160 - 380 mK + in-situ Ic calibration
      - Unit B (shunted,       C = 2.0 pF, T0 =  39.18 mK):  55 - 160 mK
      - Unit C (ultra-shunted, C = 20.0 pF, T0 = 12.39 mK):  20 -  55 mK (mixing-chamber anchor)
    """

    def __init__(self, Ic: float = 2.0e-6, L: float = 250e-12, C: float = 80e-15) -> None:
        self.Ic = Ic
        self.L = L
        self.C = C
        self.beta_L = 2.0 * math.pi * L * Ic / PHI0_SI
        self.EJ = PHI0_SI * Ic / (2.0 * math.pi)
        self.M_sq = C * (PHI0_SI / (2.0 * math.pi)) ** 2
        self.w_J = math.sqrt(self.EJ / self.M_sq)
        self.hbar_eff = HBAR_SI / math.sqrt(self.EJ * self.M_sq)
        self.dphi_crit = math.sqrt(self.beta_L**2 - 1.0) - math.acos(1.0 / self.beta_L)

        self.frac_grid = np.linspace(0.0, 0.9992, 240)
        self._dU = np.zeros_like(self.frac_grid)
        self._wm = np.zeros_like(self.frac_grid)
        self._wt = np.zeros_like(self.frac_grid)
        self._S = np.zeros_like(self.frac_grid)
        for j, fr in enumerate(self.frac_grid):
            info = squid_barrier_and_cgb(self.beta_L, float(fr * self.dphi_crit))
            self._dU[j] = info["dU_over_EJ"]
            self._wm[j] = info["w_meta_over_wJ"]
            self._wt[j] = info["w_top_over_wJ"]
            self._S[j] = info["S_dimless"]

        self.dphi_grid = self.frac_grid * self.dphi_crit
        self.T0_pi_mK = float(HBAR_SI * self._wt[0] * self.w_J / (2.0 * math.pi * KB_SI) * 1e3)

    def escape_rate_grid(self, T_mK: float) -> Tuple[np.ndarray, np.ndarray]:
        """Return (dphi_grid, Gamma(dphi, T_mK)) across MQT and Kramers regimes."""
        T_K = max(T_mK * 1e-3, 1e-4)
        dU_J = self._dU * self.EJ
        w_meta = self._wm * self.w_J
        w_top = self._wt * self.w_J
        S_over_h = self._S / self.hbar_eff
        T0_local = HBAR_SI * w_top / (2.0 * math.pi * KB_SI)

        gamma_kr = (w_meta / (2.0 * math.pi)) * np.exp(-np.minimum(dU_J / (KB_SI * T_K), 700.0))
        gamma_mqt = (w_meta / (2.0 * math.pi)) * np.exp(-np.minimum(S_over_h, 700.0))
        ratio = np.minimum(0.92, T0_local / T_K)
        aq = np.where(T_K > T0_local, (math.pi * ratio) / np.sin(math.pi * ratio), 1.0)
        enh_arg = np.minimum(1.8 * (T_K / np.maximum(T0_local, 1e-6)) ** 2, 40.0)
        mqt_enh = np.where(T_K <= T0_local, np.exp(enh_arg), 1.0)
        gamma_tot = np.where(T_K > T0_local, aq * gamma_kr + gamma_mqt, gamma_mqt * mqt_enh + gamma_kr)
        return self.dphi_grid, gamma_tot

    def switching_mean_and_std(
        self, T_mK: float, ramp_rate: float = 50.0
    ) -> Tuple[float, float, np.ndarray, np.ndarray]:
        """Compute exact switching-flux CDF, mean <dphi_sw>, and standard deviation."""
        dg, gg = self.escape_rate_grid(T_mK)
        dd = np.diff(dg)
        cum = np.zeros_like(dg)
        cum[1:] = np.cumsum(0.5 * (gg[:-1] + gg[1:]) * dd) / ramp_rate
        P_stay = np.exp(-cum)
        cdf = 1.0 - P_stay
        cdf[-1] = 1.0
        pdf = np.maximum(np.diff(cdf), 0.0)
        pdf_sum = float(np.sum(pdf))
        if pdf_sum <= 1e-15:
            return float(dg[-1]), 1e-5, dg, cdf
        pdf /= pdf_sum
        centers = 0.5 * (dg[:-1] + dg[1:])
        mu = float(np.sum(centers * pdf))
        var = float(np.sum(((centers - mu) ** 2) * pdf))
        return mu, math.sqrt(max(var, 1e-12)), dg, cdf

    def sample_shots(
        self, T_mK: float, ramp_rate: float, n_shots: int, rng: np.random.Generator
    ) -> np.ndarray:
        """Inverse-CDF sample n_shots switching fluxes."""
        _, _, dg, cdf = self.switching_mean_and_std(T_mK, ramp_rate)
        u = rng.uniform(0.0, 1.0 - 1e-12, size=n_shots)
        return np.interp(u, cdf, dg)


def run_dual_range_thermometry_benchmark(seed: int = 2026151) -> Dict[str, Any]:
    """Benchmark 3-sensor primary MQT thermometer array across 20 - 380 mK."""
    rng = np.random.default_rng(seed)
    sensors = {
        "C_20pF": DualRangeMQTThermometer(Ic=2.0e-6, L=250e-12, C=20.0e-12),
        "C_2p0pF": DualRangeMQTThermometer(Ic=2.0e-6, L=250e-12, C=2.0e-12),
        "C_80fF": DualRangeMQTThermometer(Ic=2.0e-6, L=250e-12, C=80e-15),
    }

    # Test points spanning 20 mK mixing chamber up to 380 mK still/cold-plate range
    test_schedule = [
        (20.0, "C_20pF"),
        (30.0, "C_20pF"),
        (45.0, "C_20pF"),
        (60.0, "C_2p0pF"),
        (100.0, "C_2p0pF"),
        (150.0, "C_2p0pF"),
        (210.0, "C_80fF"),
        (280.0, "C_80fF"),
        (360.0, "C_80fF"),
    ]
    ramp_rates = [5.0, 50.0, 500.0]
    n_shots = 2000
    rows: List[Dict[str, Any]] = []

    for T_true, s_key in test_schedule:
        th = sensors[s_key]
        samples = [th.sample_shots(T_true, r, n_shots, rng) for r in ramp_rates]
        n_bins = 36
        edges_list, cnt_list = [], []
        for s in samples:
            lo = max(0.0, float(np.min(s)) - 1e-4)
            hi = min(0.999 * th.dphi_crit, float(np.max(s)) + 1e-4)
            if hi <= lo + 1e-6:
                hi = min(0.999 * th.dphi_crit, lo + 1e-3)
            ed = np.linspace(lo, hi, n_bins + 1)
            cnt, _ = np.histogram(s, bins=ed)
            edges_list.append(ed)
            cnt_list.append(cnt)

        def nll_1d(Tc_mK: float) -> float:
            dg, gg = th.escape_rate_grid(Tc_mK)
            dd = np.diff(dg)
            cr = np.zeros_like(dg)
            cr[1:] = np.cumsum(0.5 * (gg[:-1] + gg[1:]) * dd)
            val = 0.0
            for rv, ed, ct in zip(ramp_rates, edges_list, cnt_list):
                Ps = np.exp(-np.interp(ed, dg, cr) / rv)
                tot = max(1e-12, float(Ps[0] - Ps[-1]))
                pr = np.maximum(1e-15, (Ps[:-1] - Ps[1:]) / tot)
                val -= float(np.sum(ct * np.log(pr)))
            return val

        T_lo = max(12.0, 0.55 * T_true)
        T_hi = min(450.0, 1.65 * T_true)
        res = opt.minimize_scalar(nll_1d, bounds=(T_lo, T_hi), method="bounded")
        T_est = float(res.x)
        err_pct = abs(T_est - T_true) / T_true * 100.0
        rows.append(
            {
                "T_true_mK": T_true,
                "active_sensor": s_key,
                "C_pF": th.C * 1e12,
                "T0_pi_mK": th.T0_pi_mK,
                "T_est_mK": T_est,
                "rel_err_pct": err_pct,
                "within_1pct": bool(err_pct < 1.0),
            }
        )

    return {
        "sensors": {
            k: {"C_pF": s.C * 1e12, "T0_pi_mK": s.T0_pi_mK, "beta_L": s.beta_L}
            for k, s in sensors.items()
        },
        "benchmark_rows": rows,
        "max_rel_err_pct": float(max(r["rel_err_pct"] for r in rows)),
        "all_within_1pct": bool(all(r["within_1pct"] for r in rows)),
    }


def run_q11_kernel_verification() -> Dict[str, Any]:
    """Use Q11 wekk_bridge_kernels directly for MQT barrier quantization,
    unitary phase-wavepacket evolution, and DR thermal shock propagation."""
    # 1. LangerSWKBEigensolver on a radial singular-endpoint oscillator (l=1 centrifugal +1/(4x^2) test)
    # H = -d^2/dr^2 + l(l+1)/r^2 + r^2 on (0, 12); exact E_n = 4n + 2l + 3 for l=1 => 5, 9, 13
    e_langer = LangerSWKBEigensolver.solve_langer_wkb(
        potential_fn=lambda r: 2.0 / max(r * r, 1e-12) + r * r,
        domain=(1e-4, 10.0),
        n_states=3,
        hbar_eff=1.0,
        singular_left=True,
        singular_right=False,
    )
    e_naive = naive_wkb_quantize(
        potential_fn=lambda r: 2.0 / max(r * r, 1e-12) + r * r,
        domain=(1e-4, 10.0),
        n_states=3,
        hbar_eff=1.0,
    )
    e_exact = np.array([5.0, 9.0, 13.0])
    langer_rel_err = float(np.max(np.abs(e_langer - e_exact) / e_exact))
    naive_rel_err = float(np.max(np.abs(e_naive - e_exact) / e_exact))

    # 2. CrankNicolsonFDSolver on rf-SQUID dimensionless phase potential U(phi)
    # Propagate wavepacket inside metastable rf-SQUID well and confirm machine-precision unitarity
    phi_grid = np.linspace(-0.5, 4.5, 600)
    beta_L = 1.51926745
    dphi_ext = 0.20
    phi_ext = math.pi + dphi_ext
    V_squid = 12.0 * (((phi_grid - phi_ext) ** 2) / (2.0 * beta_L) - np.cos(phi_grid))
    psi0 = np.exp(-((phi_grid - 1.55) ** 2) / (4.0 * 0.12**2))
    psi0 /= math.sqrt(float(np.trapezoid(np.abs(psi0) ** 2, phi_grid)))
    cn_res = CrankNicolsonFDSolver.propagate(phi_grid, V_squid, psi0, dtau=0.002, n_steps=400)
    euler_res = naive_explicit_euler_1_over_z2(phi_grid, V_squid, psi0, dtau=0.002, n_steps=400)

    # 3. BesselSpectralPropagator (nu = 1.0, unitary 1/z^2 reference benchmark)
    bsp = BesselSpectralPropagator(nu=1.0, domain_length=24.0, n_modes=120, n_grid=1800)
    psi_g = bsp.gaussian_packet(z0=10.0, sigma0=1.2, k0=2.5)
    bsp_res = bsp.propagate_schrodinger(psi_g, dtau=0.005, n_steps=400)

    # 4. MUSCLKTHyperbolicSolver: 1D thermal/acoustic pulse propagation in DR capillary loop
    # Burgers-type nonlinear acoustic pulse in He-3/He-4 circuit vs naive Lax-Wendroff
    n_cells = 250
    x_c = np.linspace(0.002, 0.998, n_cells)
    q0 = 0.25 * np.exp(-((x_c - 0.30) ** 2) / 0.008)
    muscl_res = MUSCLKTHyperbolicSolver.solve_system_1d(
        x_centers=x_c,
        q0=q0,
        flux_fn=lambda q, x: 0.5 * q**2,
        max_wave_speed_fn=lambda q, x: np.maximum(np.abs(q[0]), 0.05),
        t_end=0.80,
        cfl=0.35,
        limiter="mc",
        bc="periodic",
    )
    lw_res = naive_lax_wendroff_burgers(x_c, q0, t_end=0.80, cfl=0.35)

    return {
        "langer_swkb": {
            "exact_levels": e_exact.tolist(),
            "langer_levels": e_langer.tolist(),
            "naive_wkb_levels": e_naive.tolist(),
            "langer_max_rel_err": langer_rel_err,
            "naive_max_rel_err": naive_rel_err,
        },
        "crank_nicolson_squid": {
            "max_unitarity_drift": cn_res["max_unitarity_drift"],
            "naive_euler_diverged": bool(euler_res["diverged"]),
        },
        "bessel_spectral": {
            "max_unitarity_drift": bsp_res["max_unitarity_drift"],
        },
        "muscl_kt_dr_capillary": {
            "tvd_ratio": muscl_res["tvd_ratio_max_over_init"],
            "max_mass_err": muscl_res["max_mass_conservation_err"],
            "naive_lw_tvd_ratio": lw_res["tvd_ratio_max_over_init"],
            "naive_lw_overshoot": lw_res["overshoot_above_max_u0"],
        },
    }


if __name__ == "__main__":
    sym = verify_sys15_sympy()
    print("SYS-15 SymPy proofs:", sym["count"], "all_zero:", sym["all_zero_residuals"])
    thermo = run_dual_range_thermometry_benchmark()
    print("Dual-range MQT thermometry max rel err (%):", round(thermo["max_rel_err_pct"], 4))
    for r in thermo["benchmark_rows"]:
        print(f"  T={r['T_true_mK']:5.1f} mK ({r['active_sensor']:7s}, T0={r['T0_pi_mK']:6.2f}) -> T_est={r['T_est_mK']:6.2f} mK (err={r['rel_err_pct']:.3f}%)")
    q11 = run_q11_kernel_verification()
    print("Q11 kernels:", q11["langer_swkb"]["langer_max_rel_err"], q11["crank_nicolson_squid"], q11["muscl_kt_dr_capillary"])
