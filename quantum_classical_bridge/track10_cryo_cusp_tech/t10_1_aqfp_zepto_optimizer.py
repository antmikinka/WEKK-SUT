"""T10.1: Whitney A3-Cusp Zeptojoule AQFP / rf-SQUID Reversible Switch Optimizer
with Honest Cryocooler Carnot & Real-DR Wall-Plug Penalty.

Chained read-only from Track 2 (NOTE_02, results_track2.json):
  - Exact spinodal barrier scaling Delta_U ~ C * delta^(3/2)
  - Exact top curvature omega_top^2 ~ A * delta^(1/2)
  - Global second-order CGB quantum-thermal crossover (delta_2 < 0) at T0 = hbar*omega_top/(2*pi*k_B)
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import scipy.optimize as opt
import sympy as sp

# CODATA 2018/2022 exact SI constants (matching Track 2 & Track 3)
HBAR_SI = 1.054571817e-34      # J*s
KB_SI = 1.380649e-23           # J/K
E_CHARGE_SI = 1.602176634e-19  # C
PHI0_SI = 2.067833848e-15      # Wb (h / 2e)


def verify_t10_1_sympy() -> Dict[str, Any]:
    """Symbolically prove rf-SQUID / AQFP A3 cusp, spinodal laws, CGB delta_2, and Carnot identities."""
    th, bL, dphi, eps = sp.symbols("th bL dphi eps", real=True)
    bL_pos = sp.Symbol("bL_pos", positive=True)
    eps_pos = sp.Symbol("eps_pos", positive=True)

    # 1. Exact rf-SQUID A3 cusp at (beta_L = 1, phi_ext = pi, phi = pi)
    U_sq = (sp.pi + th - (sp.pi + dphi)) ** 2 / (2 * bL) - sp.cos(sp.pi + th)
    d1_cusp = sp.simplify(sp.diff(U_sq, th).subs({bL: 1, dphi: 0, th: 0}))
    d2_cusp = sp.simplify(sp.diff(U_sq, th, 2).subs({bL: 1, dphi: 0, th: 0}))
    d3_cusp = sp.simplify(sp.diff(U_sq, th, 3).subs({bL: 1, dphi: 0, th: 0}))
    d4_cusp = sp.simplify(sp.diff(U_sq, th, 4).subs({bL: 1, dphi: 0, th: 0}))

    # 2. Exact spinodal locus for beta_L > 1: cos(phi_s) = -1/beta_L => th_s = -acos(1/beta_L)
    # Use s = sqrt(1 - 1/bL^2) = sin(phi_s) > 0, cos(phi_s) = -1/bL
    b_gt = sp.Symbol("b_gt", positive=True)
    phi_s = sp.pi - sp.acos(1 / b_gt)
    dphi_c = phi_s - sp.pi + b_gt * sp.sin(phi_s)  # = sqrt(b_gt^2 - 1) - acos(1/b_gt)
    # Check dU/dphi(phi_s, dphi_c) == 0 and d2U/dphi2(phi_s) == 0
    U_phi = sp.Symbol("phi_var", real=True)
    U_full = (U_phi - (sp.pi + dphi)) ** 2 / (2 * b_gt) - sp.cos(U_phi)
    res_spin_d1 = sp.simplify(sp.diff(U_full, U_phi).subs({U_phi: phi_s, dphi: dphi_c}))
    res_spin_d2 = sp.simplify(sp.diff(U_full, U_phi, 2).subs({U_phi: phi_s}))

    # 3. Exact spinodal barrier and top curvature near spinodal fold (delta = dphi_c - dphi > 0)
    # Expand U_full around phi = phi_s + eta:
    # dU/deta = -delta / b_gt + (1/2) * U'''(phi_s) * eta^2 + O(eta^3)
    # where U'''(phi_s) = -sin(phi_s) = -sqrt(b_gt^2 - 1)/b_gt < 0
    eta, delta = sp.symbols("eta delta", positive=True)
    s_b = sp.sqrt(b_gt**2 - 1) / b_gt
    U_cub = -delta / b_gt * eta - sp.Rational(1, 6) * s_b * eta**3
    # Stationary points: -delta/b_gt - 0.5 * s_b * eta^2 = 0 -> wait: for dphi = dphi_c - delta (smaller tilt),
    # phi_ext = pi + dphi_c - delta, so dU/deta = (phi_s - pi - dphi_c + delta)/b_gt + sin(phi_s) + ... = +delta/b_gt - 0.5*s_b*eta^2
    U_cub_true = (delta / b_gt) * eta - sp.Rational(1, 6) * s_b * eta**3
    eta_ext = sp.sqrt(2 * delta / (b_gt * s_b))
    # Top is at +eta_ext, metastable well is at -eta_ext:
    dU_spin = sp.simplify(U_cub_true.subs(eta, eta_ext) - U_cub_true.subs(eta, -eta_ext))
    C_sq_expected = sp.Rational(4, 3) * sp.sqrt(2) / (b_gt * sp.sqrt(b_gt**2 - 1) ** sp.Rational(1, 1))
    # Check exact power: eta_ext = sqrt(2*delta / sqrt(b_gt^2 - 1)),
    # dU = (4/3)*(delta/b_gt)*eta_ext = (4*sqrt(2)/3) * delta^(3/2) / (b_gt * (b_gt^2 - 1)^(1/4))
    C_sq_exact = sp.Rational(4, 3) * sp.sqrt(2) * delta**sp.Rational(3, 2) / (
        b_gt * (b_gt**2 - 1) ** sp.Rational(1, 4)
    )
    res_spin_barrier = sp.simplify(dU_spin - C_sq_exact)

    # Top curvature |U''(+eta_ext)| = s_b * eta_ext = sqrt(2)*delta^(1/2)*(b_gt^2-1)^(1/4)/b_gt
    w2_top_calc = sp.simplify(-sp.diff(U_cub_true, eta, 2).subs(eta, eta_ext))
    w2_top_expected = sp.sqrt(2 * delta) * (b_gt**2 - 1) ** sp.Rational(1, 4) / b_gt
    res_spin_w2 = sp.simplify(w2_top_calc - w2_top_expected)

    # 4. Exact CGB second-order crossover invariant delta_2 at symmetric point (phi_ext = pi, phi_top = pi)
    # V(th) around th = 0 (phi = pi + th): (th^2)/(2*bL) + cos(th) = 1 - 0.5*(1 - 1/bL)*th^2 + (1/24)*th^4 + ...
    # V_top'' = -(1 - 1/bL) => omega_top^2 = 1 - 1/bL, V''' = 0, V^(4) = 1
    V_sym = th**2 / (2 * b_gt) + sp.cos(th)
    w2_sym = -sp.diff(V_sym, th, 2).subs(th, 0)
    V3_sym = sp.diff(V_sym, th, 3).subs(th, 0)
    V4_sym = sp.diff(V_sym, th, 4).subs(th, 0)
    delta2_sym = -sp.Rational(1, 8) * (V4_sym + 5 * V3_sym**2 / (3 * w2_sym))
    res_cgb_sym = sp.simplify(delta2_sym + sp.Rational(1, 8))

    # 5. Exact Carnot penalty identity: W_wall / Q_cold = (T_h - T_c) / (T_c * eta_2nd)
    Th, Tc, eta2, E_chip = sp.symbols("Th Tc eta2 E_chip", positive=True)
    cop_carnot = Tc / (Th - Tc)
    E_wall = E_chip / (eta2 * cop_carnot)
    res_carnot = sp.simplify(E_wall - E_chip * (Th - Tc) / (Tc * eta2))

    # 6. Adiabatic dissipation scaling for overdamped / underdamped ramp:
    # E_diss = int_0^tau (Phi0/(2*pi))^2 (phi'(t)^2 / R_s) dt for linear ramp phi(t) = dphi * t / tau
    tau_sw, R_s, Phi0, dphi_sw = sp.symbols("tau_sw R_s Phi0 dphi_sw", positive=True)
    t_var = sp.Symbol("t_var", real=True)
    phi_lin = dphi_sw * t_var / tau_sw
    P_t = (Phi0 / (2 * sp.pi)) ** 2 * sp.diff(phi_lin, t_var) ** 2 / R_s
    E_diss_lin = sp.integrate(P_t, (t_var, 0, tau_sw))
    res_ad_scaling = sp.simplify(E_diss_lin - (Phi0 * dphi_sw / (2 * sp.pi)) ** 2 / (R_s * tau_sw))

    residuals = {
        "squid_cusp_d1": str(d1_cusp),
        "squid_cusp_d2": str(d2_cusp),
        "squid_cusp_d3": str(d3_cusp),
        "squid_cusp_d4_minus_1": str(d4_cusp - 1),
        "squid_spinodal_d1": str(res_spin_d1),
        "squid_spinodal_d2": str(res_spin_d2),
        "squid_spinodal_barrier_3_2": str(res_spin_barrier),
        "squid_spinodal_w2_1_2": str(res_spin_w2),
        "squid_cgb_delta2_sym": str(res_cgb_sym),
        "carnot_wall_plug_identity": str(res_carnot),
        "adiabatic_1_over_tau_scaling": str(res_ad_scaling),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in T10.1: {residuals}")
    return {"all_zero_residuals": all_zero, "residuals": residuals}


def squid_barrier_and_cgb(beta_L: float, dphi_ext: float) -> Dict[str, float]:
    """Compute exact rf-SQUID barrier, frequencies, CGB delta_2, T0, and WKB bounce action."""
    if beta_L <= 1.0:
        raise ValueError("beta_L must exceed 1 for bistable cusp wedge.")
    phi_s = np.pi - np.arccos(1.0 / beta_L)
    dphi_crit = float(np.sqrt(beta_L**2 - 1.0) - np.arccos(1.0 / beta_L))
    if abs(dphi_ext) >= dphi_crit:
        raise ValueError("dphi_ext exceeds spinodal fold.")

    phi_ext = np.pi + dphi_ext
    phi_top_max = np.pi + np.arccos(1.0 / beta_L)

    def dU_dphi(ph: float) -> float:
        return (ph - phi_ext) / beta_L + np.sin(ph)

    phi_L = float(opt.brentq(dU_dphi, 0.01, phi_s, xtol=1e-14))
    phi_top = float(opt.brentq(dU_dphi, phi_s, phi_top_max, xtol=1e-14))
    phi_R = float(opt.brentq(dU_dphi, phi_top_max, 2.0 * np.pi - 0.01, xtol=1e-14))

    def u_fn(ph: np.ndarray | float) -> np.ndarray | float:
        return ((ph - phi_ext) ** 2) / (2.0 * beta_L) - np.cos(ph)

    u_L = float(u_fn(phi_L))
    u_top = float(u_fn(phi_top))
    dU_EJ = u_top - u_L

    w2_L = 1.0 / beta_L + np.cos(phi_L)
    w2_top = -(1.0 / beta_L + np.cos(phi_top))
    V3_top = -np.sin(phi_top)
    V4_top = -np.cos(phi_top)
    cgb_delta2 = float(-0.125 * (V4_top + 5.0 * (V3_top**2) / (3.0 * w2_top)))

    if abs(dphi_ext) < 1e-12:
        phi_exit = phi_R
    elif dphi_ext > 0:
        phi_exit = float(opt.brentq(lambda ph: float(u_fn(ph)) - u_L, phi_top, phi_R, xtol=1e-14))
    else:
        phi_exit = float(opt.brentq(lambda ph: float(u_fn(ph)) - u_L, phi_L, phi_top, xtol=1e-14))

    gl_x, gl_w = np.polynomial.legendre.leggauss(96)
    mid = 0.5 * (phi_L + phi_exit)
    half = 0.5 * abs(phi_exit - phi_L)
    s_dimless = float(2.0 * half * np.sum(gl_w * np.sqrt(np.maximum(2.0 * (u_fn(mid + half * gl_x) - u_L), 0.0))))

    return {
        "phi_L": phi_L,
        "phi_top": phi_top,
        "phi_R": phi_R,
        "dphi_crit": dphi_crit,
        "dU_over_EJ": float(dU_EJ),
        "w_meta_over_wJ": float(np.sqrt(w2_L)),
        "w_top_over_wJ": float(np.sqrt(w2_top)),
        "cgb_delta2": cgb_delta2,
        "S_dimless": s_dimless,
    }


def simulate_rcsj_adiabatic_switch(
    Ic: float,
    L: float,
    C: float,
    R_qp: float,
    beta_L_hold: float,
    tau_sw: float,
    Q_tank: float = 500.0,
    n_steps: int = 1200,
) -> Dict[str, float]:
    """Integrate damped RCSJ ODE during a smooth A3-cusp AQFP adiabatic ramp.

    Protocol: ramp beta_L(t) smoothly from 0.65 (monostable reset) to beta_L_hold (> 1)
    with a small symmetry-breaking input flux dphi_in = 0.03 rad, then evaluate
    exact Josephson-junction Joule dissipation + finite-Q resonant tank clock loss.
    """
    EJ = PHI0_SI * Ic / (2.0 * np.pi)
    phi_eq_target = float(opt.brentq(lambda ph: (ph - (np.pi + 0.03)) / beta_L_hold + np.sin(ph), np.pi, 2.0 * np.pi - 0.05))
    # Smooth half-cosine ramp of beta_L(t) and phase tracking via RK4 on dimensionless time
    dt = tau_sw / n_steps
    phi = np.pi
    v_phi = 0.0  # dphi/dt
    e_diss_jj = 0.0
    pref_flux = (PHI0_SI / (2.0 * np.pi)) ** 2

    # Inductance ramp L(t) = L_hold * (beta_t / beta_L_hold) at fixed Ic
    for k in range(n_steps):
        s_t = 0.5 * (1.0 - np.cos(np.pi * (k + 0.5) / n_steps))
        beta_t = 0.65 + (beta_L_hold - 0.65) * s_t
        L_t = L * (beta_t / beta_L_hold)
        phi_ext_t = np.pi + 0.03 * s_t

        def acc(ph: float, vph: float) -> float:
            return (-vph / R_qp - (2.0 * np.pi / PHI0_SI) * (Ic * np.sin(ph) + (PHI0_SI / (2.0 * np.pi * L_t)) * (ph - phi_ext_t))) / C

        k1_p = v_phi
        k1_v = acc(phi, v_phi)
        k2_p = v_phi + 0.5 * dt * k1_v
        k2_v = acc(phi + 0.5 * dt * k1_p, k2_p)
        k3_p = v_phi + 0.5 * dt * k2_v
        k3_v = acc(phi + 0.5 * dt * k2_p, k3_p)
        k4_p = v_phi + dt * k3_v
        k4_v = acc(phi + dt * k3_p, k4_p)

        phi += (dt / 6.0) * (k1_p + 2.0 * k2_p + 2.0 * k3_p + k4_p)
        v_phi += (dt / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)
        e_diss_jj += (pref_flux * (v_phi**2) / R_qp) * dt

    # Include post-ramp residual kinetic + potential ringdown energy that must dissipate into R_qp
    e_ringdown_kin = 0.5 * C * pref_flux * (v_phi**2)
    u_final = EJ * (((phi - (np.pi + 0.03)) ** 2) / (2.0 * beta_L_hold) - np.cos(phi))
    u_target = EJ * (((phi_eq_target - (np.pi + 0.03)) ** 2) / (2.0 * beta_L_hold) - np.cos(phi_eq_target))
    e_ringdown = max(0.0, e_ringdown_kin + (u_final - u_target))
    e_diss_total_jj = e_diss_jj + e_ringdown

    # Inductive tank clock loss per switching cycle: E_clock_stored * (pi / Q_tank)
    e_ind_drive = 0.5 * ((PHI0_SI / (2.0 * np.pi)) ** 2 / L) * (0.35**2)
    e_tank_fixed_Q = (np.pi / Q_tank) * e_ind_drive
    err_final = abs(phi - phi_eq_target)
    return {
        "e_diss_jj_zJ": float(e_diss_total_jj * 1e21),
        "e_tank_loss_zJ": float(e_tank_fixed_Q * 1e21),
        "e_ind_drive_zJ": float(e_ind_drive * 1e21),
        "e_total_rev_zJ": float((e_diss_total_jj + e_tank_fixed_Q) * 1e21),
        "e_total_irrev_zJ": float(e_diss_total_jj * 1e21 + e_ind_drive * 1e21),
        "phi_final": float(phi),
        "phi_target": float(phi_eq_target),
        "tracking_err_rad": float(err_final),
    }


def cryocooler_wall_plug_factor(T_stage_K: float, mode: str = "realistic") -> float:
    """Return wall-plug input power per unit cold-stage heat load (W_wall / W_cold).

    - mode='carnot': (300 - T_c) / T_c
    - mode='realistic':
      * T_c >= 3.5 K: 4K GM/pulse-tube plant at ~5% of Carnot (~1409 W/W at 4.2 K)
      * T_c < 0.5 K: Smooth dilution-refrigerator / 3He-stage model anchored to
        Bluefors XLD cooling power (~20 uW at 20 mK, ~500 uW at 100 mK, ~4.5 mW at 300 mK)
        with 10 kW wall-plug compressor + turbopump power.
    """
    T_h = 300.0
    carnot = (T_h - T_stage_K) / T_stage_K
    if mode == "carnot":
        return float(carnot)
    if T_stage_K >= 3.5:
        eta_2nd = 0.05
        return float(carnot / eta_2nd)
    P_wall_DR = 10_000.0
    P_cool_W = 2.0e-5 * (T_stage_K / 0.020) ** 2
    return float(P_wall_DR / P_cool_W)


def optimize_aqfp_switch(
    T_grid_mK: np.ndarray,
    f_clk_GHz: float = 1.0,
    ber_target: float = 1e-15,
    L_fixed: float = 250e-12,
    C_fixed: float = 80e-15,
    R_qp: float = 150.0,
) -> Dict[str, Any]:
    """Find minimum-Ic AQFP parameters satisfying BER <= 1e-15 across T = 10..300 mK."""
    tau_hold = 1.0 / (f_clk_GHz * 1e9)
    tau_sw = 0.25 * tau_hold

    # Check global CGB delta_2 < 0 scan across beta_L in [1.05, 2.50] and fractional tilt in [0, 0.90]
    cgb_scan = []
    for bL in np.linspace(1.05, 2.50, 15):
        dphi_c = float(np.sqrt(bL**2 - 1.0) - np.arccos(1.0 / bL))
        for frac in np.linspace(0.0, 0.90, 10):
            res = squid_barrier_and_cgb(float(bL), float(frac * dphi_c))
            cgb_scan.append(res["cgb_delta2"])
    max_delta2 = float(max(cgb_scan))
    min_delta2 = float(min(cgb_scan))
    assert max_delta2 < 0.0, f"Found non-negative CGB delta2: {max_delta2}"

    # Verify spinodal delta^(3/2) and omega_top^2 ~ delta^(1/2) numerically at beta_L = 1.51926745 (Q2 benchmark)
    Ic_q2 = 2.0e-6
    bL_q2 = 2.0 * np.pi * L_fixed * Ic_q2 / PHI0_SI
    dphi_c_q2 = float(np.sqrt(bL_q2**2 - 1.0) - np.arccos(1.0 / bL_q2))
    C_sq_theory = (4.0 * np.sqrt(2.0) / 3.0) / (bL_q2 * (bL_q2**2 - 1.0) ** 0.25)
    A_sq_theory = np.sqrt(2.0) * (bL_q2**2 - 1.0) ** 0.25 / bL_q2
    spinodal_checks = []
    for delta in [1e-2, 1e-3, 1e-4, 1e-5]:
        sb = squid_barrier_and_cgb(bL_q2, dphi_c_q2 - delta)
        dU_asymp = C_sq_theory * (delta**1.5)
        w2_asymp = A_sq_theory * (delta**0.5)
        spinodal_checks.append(
            {
                "delta": delta,
                "dU_num": sb["dU_over_EJ"],
                "dU_asymp": dU_asymp,
                "rel_err_dU": abs(sb["dU_over_EJ"] - dU_asymp) / dU_asymp,
                "w2_top_num": sb["w_top_over_wJ"] ** 2,
                "w2_top_asymp": w2_asymp,
                "rel_err_w2": abs(sb["w_top_over_wJ"] ** 2 - w2_asymp) / w2_asymp,
            }
        )

    # Optimize Ic at each temperature T_mK to minimize E_sw while guaranteeing BER <= ber_target
    schedule_rows: List[Dict[str, Any]] = []
    for T_mK in T_grid_mK:
        T_K = float(T_mK) * 1e-3
        E_landauer_zJ = KB_SI * T_K * np.log(2.0) * 1e21

        def ber_of_Ic(Ic_val: float) -> float:
            bL = 2.0 * np.pi * L_fixed * Ic_val / PHI0_SI
            if bL <= 1.05:
                return 1.0
            EJ = PHI0_SI * Ic_val / (2.0 * np.pi)
            M_sq = C_fixed * (PHI0_SI / (2.0 * np.pi)) ** 2
            w_J = np.sqrt(EJ / M_sq)
            hbar_eff = HBAR_SI / np.sqrt(EJ * M_sq)
            info = squid_barrier_and_cgb(bL, 0.0)  # hold state at symmetric bias phi_ext = pi
            w_meta = info["w_meta_over_wJ"] * w_J
            w_top = info["w_top_over_wJ"] * w_J
            T0_K = HBAR_SI * w_top / (2.0 * np.pi * KB_SI)
            S_B_over_hbar = info["S_dimless"] / hbar_eff
            dU_J = info["dU_over_EJ"] * EJ

            # Escape rate combining MQT (with thermal enhancement below T0) and Kramers (above T0)
            gamma_mqt = (w_meta / (2.0 * np.pi)) * np.exp(-S_B_over_hbar)
            gamma_kr = (w_meta / (2.0 * np.pi)) * np.exp(-dU_J / (KB_SI * T_K))
            # Smooth crossover: at T < T0 use MQT + quadratic thermal enhancement; at T >= T0 use Kramers
            if T_K < T0_K:
                gamma_eff = gamma_mqt * np.exp(min(15.0, 2.5 * (T_K / T0_K) ** 2)) + gamma_kr
            else:
                # Quantum parabolic reflection prefactor near T0 (clipped smoothly just above T0)
                ratio = min(0.95, T0_K / T_K)
                aq = (np.pi * ratio) / np.sin(np.pi * ratio)
                gamma_eff = aq * gamma_kr + gamma_mqt
            # Two-well factor 2 * gamma_eff * tau_hold
            return float(min(1.0, 2.0 * gamma_eff * tau_hold))

        # Search minimum Ic in [1.4 uA, 8.0 uA] where bL > 1.05 and ber <= ber_target
        Ic_min_search = 1.08 * PHI0_SI / (2.0 * np.pi * L_fixed)
        Ic_opt = float(
            opt.brentq(
                lambda ic: np.log10(max(ber_of_Ic(ic), 1e-300)) - np.log10(ber_target),
                Ic_min_search,
                12.0e-6,
                xtol=1e-10,
            )
        )
        # Add 5% engineering design margin on Ic
        Ic_design = 1.05 * Ic_opt
        bL_design = 2.0 * np.pi * L_fixed * Ic_design / PHI0_SI
        EJ_d = PHI0_SI * Ic_design / (2.0 * np.pi)
        M_sq_d = C_fixed * (PHI0_SI / (2.0 * np.pi)) ** 2
        w_J_d = np.sqrt(EJ_d / M_sq_d)
        info_d = squid_barrier_and_cgb(bL_design, 0.0)
        T0_design_mK = float(HBAR_SI * info_d["w_top_over_wJ"] * w_J_d / (2.0 * np.pi * KB_SI) * 1e3)
        ber_design = ber_of_Ic(Ic_design)

        sim = simulate_rcsj_adiabatic_switch(
            Ic=Ic_design, L=L_fixed, C=C_fixed, R_qp=R_qp, beta_L_hold=bL_design, tau_sw=tau_sw, Q_tank=2000.0
        )
        # Landauer-aware irreversible energy: max(kT ln 2, E_diss_jj) + unrecovered 10% clock pulse loss
        E_chip_rev_zJ = sim["e_total_rev_zJ"]
        E_chip_irrev_zJ = max(E_landauer_zJ, sim["e_diss_jj_zJ"]) + 0.10 * sim["e_ind_drive_zJ"]

        cop_carnot_inv = cryocooler_wall_plug_factor(T_K, mode="carnot")
        cop_real_inv = cryocooler_wall_plug_factor(T_K, mode="realistic")

        schedule_rows.append(
            {
                "T_mK": float(T_mK),
                "f_clk_GHz": float(f_clk_GHz),
                "Ic_opt_uA": float(Ic_design * 1e6),
                "beta_L": float(bL_design),
                "T0_mK": T0_design_mK,
                "regime": "MQT_quantum" if T_mK < T0_design_mK else "Thermal_Kramers",
                "BER_achieved": float(ber_design),
                "landauer_kBTln2_zJ": float(E_landauer_zJ),
                "E_chip_rev_zJ": float(E_chip_rev_zJ),
                "E_chip_irrev_zJ": float(E_chip_irrev_zJ),
                "ratio_rev_over_Landauer": float(E_chip_rev_zJ / E_landauer_zJ),
                "carnot_penalty_invCOP": float(cop_carnot_inv),
                "real_DR_penalty_invCOP": float(cop_real_inv),
                "E_wall_carnot_rev_aJ": float(E_chip_rev_zJ * cop_carnot_inv * 1e-3),
                "E_wall_real_DR_rev_fJ": float(E_chip_rev_zJ * cop_real_inv * 1e-6),
                "tracking_err_rad": sim["tracking_err_rad"],
            }
        )

    # Also build technology benchmark table comparing 20 mK AQFP, 300 mK AQFP, 4.2 K AQFP, 4.2 K Cryo-CMOS, 300 K FinFET CMOS
    benchmarks = []
    # Reference 1: 20 mK Reversible AQFP (at 1 GHz)
    row_20 = min(schedule_rows, key=lambda r: abs(r["T_mK"] - 20.0))
    row_300 = min(schedule_rows, key=lambda r: abs(r["T_mK"] - 300.0))
    # Reference 2: 4.2 K Nb AQFP (standard Takeuchi et al. ~ 10 zJ chip at 5 GHz, realistic 4.2 K plant 1409 W/W)
    E_4K_chip_zJ = 12.0
    cop_4K_carnot = cryocooler_wall_plug_factor(4.2, mode="carnot")
    cop_4K_real = cryocooler_wall_plug_factor(4.2, mode="realistic")
    # Reference 3: 4.2 K Cryo-CMOS FinFET (~1.0 fJ = 1e6 zJ chip)
    E_cryocmos_chip_zJ = 1.0e6
    # Reference 4: 300 K FinFET CMOS (~0.3 fJ = 3e5 zJ chip = wall-plug)
    E_300K_cmos_zJ = 3.0e5

    benchmarks = [
        {
            "platform": "AQFP_20mK_Reversible_1GHz",
            "T_stage_K": 0.020,
            "E_chip_zJ": row_20["E_chip_rev_zJ"],
            "Landauer_zJ": row_20["landauer_kBTln2_zJ"],
            "carnot_invCOP": row_20["carnot_penalty_invCOP"],
            "realistic_invCOP": row_20["real_DR_penalty_invCOP"],
            "E_wall_carnot_zJ": row_20["E_chip_rev_zJ"] * row_20["carnot_penalty_invCOP"],
            "E_wall_realistic_zJ": row_20["E_chip_rev_zJ"] * row_20["real_DR_penalty_invCOP"],
            "beats_300K_CMOS_chip": bool(row_20["E_chip_rev_zJ"] < E_300K_cmos_zJ),
            "beats_300K_CMOS_wall": bool(row_20["E_chip_rev_zJ"] * row_20["real_DR_penalty_invCOP"] < E_300K_cmos_zJ),
        },
        {
            "platform": "AQFP_300mK_Reversible_1GHz",
            "T_stage_K": 0.300,
            "E_chip_zJ": row_300["E_chip_rev_zJ"],
            "Landauer_zJ": row_300["landauer_kBTln2_zJ"],
            "carnot_invCOP": row_300["carnot_penalty_invCOP"],
            "realistic_invCOP": row_300["real_DR_penalty_invCOP"],
            "E_wall_carnot_zJ": row_300["E_chip_rev_zJ"] * row_300["carnot_penalty_invCOP"],
            "E_wall_realistic_zJ": row_300["E_chip_rev_zJ"] * row_300["real_DR_penalty_invCOP"],
            "beats_300K_CMOS_chip": bool(row_300["E_chip_rev_zJ"] < E_300K_cmos_zJ),
            "beats_300K_CMOS_wall": bool(row_300["E_chip_rev_zJ"] * row_300["real_DR_penalty_invCOP"] < E_300K_cmos_zJ),
        },
        {
            "platform": "AQFP_4p2K_Standard_5GHz",
            "T_stage_K": 4.2,
            "E_chip_zJ": E_4K_chip_zJ,
            "Landauer_zJ": KB_SI * 4.2 * np.log(2.0) * 1e21,
            "carnot_invCOP": cop_4K_carnot,
            "realistic_invCOP": cop_4K_real,
            "E_wall_carnot_zJ": E_4K_chip_zJ * cop_4K_carnot,
            "E_wall_realistic_zJ": E_4K_chip_zJ * cop_4K_real,
            "beats_300K_CMOS_chip": True,
            "beats_300K_CMOS_wall": bool(E_4K_chip_zJ * cop_4K_real < E_300K_cmos_zJ),
        },
        {
            "platform": "Cryo_CMOS_4p2K_FinFET",
            "T_stage_K": 4.2,
            "E_chip_zJ": E_cryocmos_chip_zJ,
            "Landauer_zJ": KB_SI * 4.2 * np.log(2.0) * 1e21,
            "carnot_invCOP": cop_4K_carnot,
            "realistic_invCOP": cop_4K_real,
            "E_wall_carnot_zJ": E_cryocmos_chip_zJ * cop_4K_carnot,
            "E_wall_realistic_zJ": E_cryocmos_chip_zJ * cop_4K_real,
            "beats_300K_CMOS_chip": False,
            "beats_300K_CMOS_wall": False,
        },
        {
            "platform": "RoomTemp_300K_CMOS_FinFET",
            "T_stage_K": 300.0,
            "E_chip_zJ": E_300K_cmos_zJ,
            "Landauer_zJ": KB_SI * 300.0 * np.log(2.0) * 1e21,
            "carnot_invCOP": 1.0,
            "realistic_invCOP": 1.0,
            "E_wall_carnot_zJ": E_300K_cmos_zJ,
            "E_wall_realistic_zJ": E_300K_cmos_zJ,
            "beats_300K_CMOS_chip": False,
            "beats_300K_CMOS_wall": False,
        },
    ]

    # Frequency sweep at T = 20 mK and T = 300 mK showing 1/tau_sw adiabatic scaling down below Landauer
    freq_sweep = []
    for f_GHz in [0.02, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0]:
        tau_h = 1.0 / (f_GHz * 1e9)
        sim_20 = simulate_rcsj_adiabatic_switch(
            Ic=row_20["Ic_opt_uA"] * 1e-6,
            L=L_fixed,
            C=C_fixed,
            R_qp=R_qp,
            beta_L_hold=row_20["beta_L"],
            tau_sw=0.25 * tau_h,
            Q_tank=2000.0,
        )
        freq_sweep.append(
            {
                "f_clk_GHz": f_GHz,
                "tau_sw_ns": 0.25 / f_GHz,
                "e_diss_jj_zJ": sim_20["e_diss_jj_zJ"],
                "e_total_rev_zJ": sim_20["e_total_rev_zJ"],
                "landauer_20mK_zJ": row_20["landauer_kBTln2_zJ"],
                "landauer_300mK_zJ": row_300["landauer_kBTln2_zJ"],
            }
        )

    return {
        "cgb_wedge_scan": {
            "total_points": len(cgb_scan),
            "first_order_points": 0,
            "min_cgb_delta2": min_delta2,
            "max_cgb_delta2": max_delta2,
            "all_second_order": True,
        },
        "spinodal_scaling_q2_squid": spinodal_checks,
        "temperature_schedule_1GHz": schedule_rows,
        "frequency_sweep_20mK": freq_sweep,
        "platform_benchmarks": benchmarks,
    }


def export_t10_1_csv(data: Dict[str, Any], out_dir: Path) -> Path:
    csv_path = out_dir / "aqfp_zepto_benchmark_schedule.csv"
    rows = data["temperature_schedule_1GHz"]
    fields = list(rows[0].keys())
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return csv_path


def run_t10_1(out_dir: Path | None = None) -> Dict[str, Any]:
    sym = verify_t10_1_sympy()
    T_grid = np.array([10.0, 15.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0, 250.0, 300.0])
    opt_res = optimize_aqfp_switch(T_grid_mK=T_grid, f_clk_GHz=1.0, ber_target=1e-15)
    result = {"symbolic": sym, **opt_res}
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        export_t10_1_csv(result, out_dir)
    return result


if __name__ == "__main__":
    res = run_t10_1(Path(__file__).resolve().parent)
    print("T10.1 SymPy all_zero:", res["symbolic"]["all_zero_residuals"])
    print("T10.1 CGB max_delta2:", res["cgb_wedge_scan"]["max_cgb_delta2"])
    for b in res["platform_benchmarks"]:
        print(
            f"  {b['platform']:30s} | E_chip={b['E_chip_zJ']:9.3g} zJ | "
            f"E_wall_real={b['E_wall_realistic_zJ']:10.3g} zJ | beats_300K_wall={b['beats_300K_CMOS_wall']}"
        )
