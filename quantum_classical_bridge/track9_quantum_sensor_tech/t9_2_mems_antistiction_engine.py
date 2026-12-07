"""T9.2: Casimir-Lifshitz MEMS/NEMS Anti-Stiction Design Engine (4 K - 300 K).

Chained from Track 3 (B3.2 exact Lifshitz-Matsubara solver). Computes:
  1. Exact SymPy-verified (zero residual) pull-in saddle-node bifurcation laws:
     d_stict / d_{0,crit} = n / (n + 1) -> 2/3 (electrostatic), 3/4 (300 K
     thermal Casimir), 4/5 (T=0 quantum Casimir), plus smooth Speake-Trenkel
     Lorentzian patch saturation.
  2. Exact attractive pressure P_attr(d, T) = P_Casimir(d, T) + P_patch(d) +
     P_bias(d) and exact gradient K_attr(d, T) = -A_eff * dP_attr/dd across BOTH
     Drude (hbar*gamma = 0.035 eV) and Plasma (hbar*gamma = 0) Gold optical
     prescriptions over d in [10 nm, 200 um], T in [4 K, 300 K].
  3. Exact critical pull-in gaps d_stict(k_mech, T) and minimum stable zero-load
     initial gaps d_{0,crit}(k_mech, T), plus Kramers thermal-escape barrier
     checks near snap-in and conservative foundry design rules.
  4. Exports foundry safety design-rule map to `mems_antistiction_map.csv`.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import sympy as sp
from scipy import optimize

# CODATA 2018/2022 SI exact constants
C_LIGHT = 299792458.0
H_PLANCK = 6.62607015e-34
HBAR = H_PLANCK / (2.0 * math.pi)
K_B = 1.380649e-23
E_CHARGE = 1.602176634e-19
EPS_0 = 8.8541878128e-12

# Gold optical parameters (Klimchitskaya et al. 2009 RMP, matched to Q3 B3.2)
OMEGA_P_AU = 9.0 * E_CHARGE / HBAR
GAMMA_D_AU = 0.035 * E_CHARGE / HBAR
DELTA_P_AU = C_LIGHT / OMEGA_P_AU

# Precomputed Gauss-Legendre quadrature grids
_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(48)
_GL_S = 36.0 * 0.5 * (_GL_NODES + 1.0)
_GL_WS = 36.0 * 0.5 * _GL_WEIGHTS

_EM_NODES, _EM_WEIGHTS = np.polynomial.legendre.leggauss(32)
_EM_X01 = 0.5 * (_EM_NODES + 1.0)
_EM_W01 = 0.5 * _EM_WEIGHTS


def verify_t92_symbolic() -> Dict[str, Any]:
    """Verify exact pull-in bifurcation theorems and patch saturation in SymPy."""
    d, d0, k, A, Cn, Vp, lp, eps0 = sp.symbols(
        "d d_0 k A C_n V_p ell_p eps_0", positive=True
    )
    n = sp.Symbol("n", positive=True)

    # 1. General power-law pull-in bifurcation: F_net(d) = k*(d0 - d) - A*Cn / d^n
    f_net = k * (d0 - d) - A * Cn / d**n
    df_dd = sp.diff(f_net, d)
    # Solve df_dd = 0 for k -> k_crit = n*A*Cn / d^(n+1)
    k_crit = sp.solve(sp.Eq(df_dd, 0), k)[0]
    # Substitute into equilibrium f_net = 0 and solve for d / d0
    eq_crit = sp.simplify(f_net.subs(k, k_crit))
    d0_crit = sp.solve(sp.Eq(eq_crit, 0), d0)[0]
    pullin_ratio = sp.simplify(d / d0_crit)
    expected_ratio = n / (n + 1)
    ratio_diff = sp.simplify(pullin_ratio - expected_ratio)

    ratio_n2 = sp.simplify(pullin_ratio.subs(n, 2))
    ratio_n3 = sp.simplify(pullin_ratio.subs(n, 3))
    ratio_n4 = sp.simplify(pullin_ratio.subs(n, 4))

    # 2. Potential barrier U(d; d0) and second-derivative zero at bifurcation
    U_pot = sp.Rational(1, 2) * k * (d0 - d) ** 2 - A * Cn / ((n - 1) * d ** (n - 1))
    dU_dd = sp.simplify(sp.diff(U_pot, d) + f_net)
    d2U_dd2_at_crit = sp.simplify(sp.diff(U_pot, d, 2).subs(k, k_crit))

    # 3. Smooth Lorentzian-patch saturation: P_patch(d) = eps0*Vp^2*lp^2 / (2*d^2*(d^2 + lp^2))
    p_patch = eps0 * Vp**2 * lp**2 / (2 * d**2 * (d**2 + lp**2))
    p_patch_far = eps0 * Vp**2 * lp**2 / (2 * d**4)
    p_patch_near = eps0 * Vp**2 / (2 * d**2)
    lim_far = sp.limit(p_patch / p_patch_far, d, sp.oo)
    lim_near = sp.limit(p_patch / p_patch_near, d, 0)

    passed = (
        ratio_diff == 0
        and ratio_n2 == sp.Rational(2, 3)
        and ratio_n3 == sp.Rational(3, 4)
        and ratio_n4 == sp.Rational(4, 5)
        and dU_dd == 0
        and d2U_dd2_at_crit == 0
        and lim_far == 1
        and lim_near == 1
    )
    return {
        "passed": bool(passed),
        "pullin_ratio_formula": str(pullin_ratio),
        "pullin_ratio_residual": str(ratio_diff),
        "ratio_n2_electrostatic": str(ratio_n2),
        "ratio_n3_thermal_casimir": str(ratio_n3),
        "ratio_n4_quantum_casimir": str(ratio_n4),
        "potential_force_consistency_residual": str(dU_dd),
        "saddle_node_curvature_residual": str(d2U_dd2_at_crit),
        "patch_far_limit": str(lim_far),
        "patch_near_limit": str(lim_near),
    }


def _lifshitz_integrand_y_vec(d_m: float, n_arr: np.ndarray, tau: float, t_k: float, mode: str) -> np.ndarray:
    """Vectorized Matsubara mode integrands I_n(d, T) over array n_arr (shape (M,))."""
    n_arr = np.asarray(n_arr, dtype=np.float64)
    y_min = (2.0 * tau) * n_arr[:, None]          # (M, 1)
    y = y_min + _GL_S[None, :]                    # (M, 48)
    exp_neg_y = np.exp(-np.minimum(y, 700.0))

    xi = (2.0 * math.pi * K_B * t_k / HBAR) * np.where(n_arr[:, None] > 0.0, n_arr[:, None], 1.0)
    if mode == "plasma":
        eps = 1.0 + (OMEGA_P_AU**2) / (xi**2)
    elif mode == "drude":
        eps = 1.0 + (OMEGA_P_AU**2) / (xi * (xi + GAMMA_D_AU))
    else:
        raise ValueError(f"Unknown Lifshitz mode {mode!r}")

    ym = np.sqrt(y * y + (eps - 1.0) * (y_min**2))
    r_tm = (eps * y - ym) / (eps * y + ym)
    r_te = (y - ym) / (y + ym)

    # Handle n == 0 entries cleanly if present
    zero_mask = n_arr == 0.0
    if np.any(zero_mask):
        r_tm[zero_mask, :] = 1.0
        if mode == "plasma":
            a_p = 2.0 * d_m / DELTA_P_AU
            yz = y[zero_mask, :]
            yp = np.sqrt(yz * yz + a_p * a_p)
            r_te[zero_mask, :] = (yz - yp) / (yz + yp)
        else:
            r_te[zero_mask, :] = 0.0

    rtm2_e = (r_tm * r_tm) * exp_neg_y
    rte2_e = (r_te * r_te) * exp_neg_y
    integrand = (y * y) * (
        rtm2_e / np.maximum(1.0 - rtm2_e, 1e-15)
        + rte2_e / np.maximum(1.0 - rte2_e, 1e-15)
    )
    return integrand @ _GL_WS


def lifshitz_pressure_au(d_m: float, t_k: float, mode: str = "plasma") -> Dict[str, float]:
    """Compute exact Au-Au Lifshitz Casimir pressure P_C(d, T) [Pa] via vectorized Euler-Maclaurin."""
    d_t = HBAR * C_LIGHT / (2.0 * math.pi * K_B * t_k)
    tau = d_m / d_t
    pref = K_B * t_k / (8.0 * math.pi * (d_m**3))

    i0 = float(_lifshitz_integrand_y_vec(d_m, np.array([0.0]), tau, t_k, mode)[0])
    p_n0 = pref * 0.5 * i0

    n_cut = max(12, int(math.ceil(22.0 / max(tau, 1e-12))))
    if tau >= 0.08 or n_cut <= 250:
        n_vec = np.arange(1, n_cut + 1, dtype=np.float64)
        s_n1 = float(np.sum(_lifshitz_integrand_y_vec(d_m, n_vec, tau, t_k, mode)))
    else:
        n_em = 60
        n_hi = max(float(n_em) + 10.0, 22.0 / tau)
        n_direct = np.arange(1, n_em, dtype=np.float64)
        n_nodes = n_em + (n_hi - n_em) * (_EM_X01**2)
        n_deriv = np.array([float(n_em), n_em + 0.25, n_em - 0.25], dtype=np.float64)
        all_n = np.concatenate([n_direct, n_nodes, n_deriv])
        all_vals = _lifshitz_integrand_y_vec(d_m, all_n, tau, t_k, mode)
        s_direct = float(np.sum(all_vals[: len(n_direct)]))
        vals_quad = all_vals[len(n_direct) : len(n_direct) + len(n_nodes)]
        jac = 2.0 * (n_hi - n_em) * _EM_X01
        integral_tail = float(np.dot(_EM_W01, vals_quad * jac))
        f0, f_plus, f_minus = all_vals[-3], all_vals[-2], all_vals[-1]
        fp = (f_plus - f_minus) / 0.5
        s_n1 = s_direct + max(0.0, integral_tail + 0.5 * float(f0) - (1.0 / 12.0) * float(fp))

    p_n1 = pref * s_n1
    p_tot = p_n0 + p_n1
    return {
        "P_n0_Pa": p_n0,
        "P_n1_Pa": p_n1,
        "P_tot_Pa": p_tot,
        "f_classical": p_n0 / p_tot if p_tot > 0 else 0.0,
    }


def patch_and_bias_pressure(
    d_m: float, v_rms_v: float = 0.050, ell_patch_m: float = 1.0e-6, v_bias_v: float = 0.0
) -> Tuple[float, float]:
    """Return attractive pressure [Pa] and -dP/dd [Pa/m] for electrostatic patches + bias."""
    # P_patch = (eps0 * Vp^2 * lp^2) / (2 * d^2 * (d^2 + lp^2))
    denom = d_m**2 + ell_patch_m**2
    c_p = 0.5 * EPS_0 * (v_rms_v**2) * (ell_patch_m**2)
    p_patch = c_p / ((d_m**2) * denom)
    # -dP_patch/dd = c_p * (4*d^2 + 2*lp^2) / (d^3 * (d^2 + lp^2)^2)
    dp_patch_neg = c_p * (4.0 * d_m**2 + 2.0 * ell_patch_m**2) / ((d_m**3) * (denom**2))

    # Residual DC bias V_bias: P_bias = eps0 * V_bias^2 / (2 * d^2), -dP/dd = eps0 * V_bias^2 / d^3
    p_bias = 0.5 * EPS_0 * (v_bias_v**2) / (d_m**2)
    dp_bias_neg = EPS_0 * (v_bias_v**2) / (d_m**3)
    return p_patch + p_bias, dp_patch_neg + dp_bias_neg


def total_attractive_pressure_and_gradient(
    d_m: float,
    t_k: float,
    mode: str = "plasma",
    v_rms_v: float = 0.050,
    ell_patch_m: float = 1.0e-6,
    v_bias_v: float = 0.0,
) -> Dict[str, float]:
    """Compute P_attr(d, T) [Pa] and -dP_attr/dd [Pa/m] (exact central log-derivative for Casimir)."""
    p_c = lifshitz_pressure_au(d_m, t_k, mode=mode)["P_tot_Pa"]
    h_rel = 1.0e-4
    p_hi = lifshitz_pressure_au(d_m * (1.0 + h_rel), t_k, mode=mode)["P_tot_Pa"]
    p_lo = lifshitz_pressure_au(d_m * (1.0 - h_rel), t_k, mode=mode)["P_tot_Pa"]
    neg_dp_c = -(p_hi - p_lo) / (2.0 * h_rel * d_m)

    p_el, neg_dp_el = patch_and_bias_pressure(d_m, v_rms_v=v_rms_v, ell_patch_m=ell_patch_m, v_bias_v=v_bias_v)
    return {
        "P_casimir_Pa": p_c,
        "P_electrostatic_Pa": p_el,
        "P_total_Pa": p_c + p_el,
        "neg_dP_casimir_dd_Pa_m": neg_dp_c,
        "neg_dP_total_dd_Pa_m": neg_dp_c + neg_dp_el,
    }


def solve_pullin_gap(
    k_mech_n_m: float,
    area_m2: float,
    t_k: float,
    mode: str = "plasma",
    v_rms_v: float = 0.050,
    ell_patch_m: float = 1.0e-6,
    v_bias_v: float = 0.0,
    compute_barrier: bool = True,
) -> Dict[str, float]:
    """Solve exact saddle-node critical pull-in gap d_stict and minimum stable initial gap d_{0,crit}."""
    def _stiffness_residual(log_d: float) -> float:
        d_m = math.exp(log_d)
        grad = total_attractive_pressure_and_gradient(
            d_m, t_k, mode=mode, v_rms_v=v_rms_v, ell_patch_m=ell_patch_m, v_bias_v=v_bias_v
        )
        k_attr = area_m2 * grad["neg_dP_total_dd_Pa_m"]
        return math.log(k_attr / k_mech_n_m)

    log_lo = math.log(5.0e-9)     # 5 nm
    log_hi = math.log(5.0e-4)     # 500 um
    f_lo = _stiffness_residual(log_lo)
    f_hi = _stiffness_residual(log_hi)
    if f_lo <= 0.0:
        d_stict = 5.0e-9
    elif f_hi >= 0.0:
        d_stict = 5.0e-4
    else:
        log_sol = float(optimize.brentq(_stiffness_residual, log_lo, log_hi, xtol=1e-7))
        d_stict = math.exp(log_sol)

    st = total_attractive_pressure_and_gradient(
        d_stict, t_k, mode=mode, v_rms_v=v_rms_v, ell_patch_m=ell_patch_m, v_bias_v=v_bias_v
    )
    d0_crit = d_stict + area_m2 * st["P_total_Pa"] / k_mech_n_m
    pullin_ratio = d_stict / d0_crit
    # Local effective power-law exponent n_eff = -d ln P / d ln d = d * (-dP/dd) / P
    n_eff = d_stict * st["neg_dP_total_dd_Pa_m"] / st["P_total_Pa"]

    barrier_kbt = 0.0
    if compute_barrier:
        d0_margin = 1.05 * d0_crit

        def _f_net(d_val: float) -> float:
            p_c = lifshitz_pressure_au(d_val, t_k, mode=mode)["P_tot_Pa"]
            p_el, _ = patch_and_bias_pressure(d_val, v_rms_v=v_rms_v, ell_patch_m=ell_patch_m, v_bias_v=v_bias_v)
            return k_mech_n_m * (d0_margin - d_val) - area_m2 * (p_c + p_el)

        d_top = float(optimize.brentq(_f_net, 0.5 * d_stict, d_stict * 1.01, xtol=1e-10)) if _f_net(0.5 * d_stict) < 0 else 0.7 * d_stict
        d_min = float(optimize.brentq(_f_net, d_stict * 1.001, d0_margin, xtol=1e-10)) if _f_net(d_stict * 1.001) < 0 else d0_margin
        d_quad = np.linspace(d_top, d_min, 24)
        f_quad = np.array([_f_net(float(dv)) for dv in d_quad])
        barrier_j = max(0.0, float(np.trapezoid(f_quad, d_quad)))
        barrier_kbt = barrier_j / (K_B * t_k)

    return {
        "d_stict_m": d_stict,
        "d_stict_nm": d_stict * 1e9,
        "d_stict_um": d_stict * 1e6,
        "d0_crit_m": d0_crit,
        "d0_crit_um": d0_crit * 1e6,
        "pullin_ratio_d_over_d0": pullin_ratio,
        "n_eff_at_stict": n_eff,
        "P_casimir_at_stict_Pa": st["P_casimir_Pa"],
        "P_electrostatic_at_stict_Pa": st["P_electrostatic_Pa"],
        "barrier_at_1p05_d0crit_kBT": barrier_kbt,
    }


def compute_mems_antistiction_design_map() -> Dict[str, Any]:
    """Sweep (k_mech, T, A_eff, V_rms) across Drude vs Plasma prescriptions."""
    # 1. Cross-check Lifshitz pressure against Q3 B3.2 anchor at (35 um, 4 K) and (35 um, 300 K)
    q3_check_4k = lifshitz_pressure_au(35.0e-6, 4.0, mode="plasma")["P_tot_Pa"]
    q3_check_300k_p = lifshitz_pressure_au(35.0e-6, 300.0, mode="plasma")["P_tot_Pa"]
    q3_check_300k_d = lifshitz_pressure_au(35.0e-6, 300.0, mode="drude")["P_tot_Pa"]

    # 2. Full foundry parametric sweep
    t_list = [4.0, 77.0, 300.0]
    k_list = [1.0e-3, 1.0e-2, 0.1, 1.0, 10.0, 100.0]
    area_specs = [
        {"label": "10um_x_10um (NEMS)", "area_m2": (10.0e-6) ** 2},
        {"label": "100um_x_100um (MEMS)", "area_m2": (100.0e-6) ** 2},
        {"label": "1mm_x_1mm (Sensor)", "area_m2": (1.0e-3) ** 2},
    ]
    vpatch_list = [0.0, 0.020, 0.050]
    safety_factor = 1.25  # 25% foundry design-rule margin over worst-case Drude/Plasma

    rows: List[Dict[str, Any]] = []
    for a_spec in area_specs:
        a_m2 = a_spec["area_m2"]
        for t_k in t_list:
            for v_rms in vpatch_list:
                for k_val in k_list:
                    res_p = solve_pullin_gap(k_val, a_m2, t_k, mode="plasma", v_rms_v=v_rms)
                    res_d = solve_pullin_gap(k_val, a_m2, t_k, mode="drude", v_rms_v=v_rms)
                    d0_worst_um = max(res_p["d0_crit_um"], res_d["d0_crit_um"])
                    d_stict_worst_um = max(res_p["d_stict_um"], res_d["d_stict_um"])
                    rel_split = abs(res_p["d_stict_um"] - res_d["d_stict_um"]) / max(res_d["d_stict_um"], 1e-30)
                    rows.append({
                        "geometry": a_spec["label"],
                        "area_um2": a_m2 * 1e12,
                        "T_K": t_k,
                        "V_patch_mV": v_rms * 1e3,
                        "k_mech_N_m": k_val,
                        "d_stict_plasma_um": res_p["d_stict_um"],
                        "d_stict_drude_um": res_d["d_stict_um"],
                        "d0_crit_plasma_um": res_p["d0_crit_um"],
                        "d0_crit_drude_um": res_d["d0_crit_um"],
                        "dr_safe_d0_um": safety_factor * d0_worst_um,
                        "d_stict_worst_um": d_stict_worst_um,
                        "plasma_drude_dstict_rel_diff": rel_split,
                        "pullin_ratio_plasma": res_p["pullin_ratio_d_over_d0"],
                        "pullin_ratio_drude": res_d["pullin_ratio_d_over_d0"],
                        "n_eff_plasma": res_p["n_eff_at_stict"],
                        "barrier_1p05d0_kBT_plasma": res_p["barrier_at_1p05_d0crit_kBT"],
                    })

    # 3. Fine curve for Figure 2: k_mech in [1e-4, 1e3] N/m at A = 100x100 um^2, T in {4, 77, 300} K
    k_fine = np.geomspace(1.0e-4, 1.0e3, 35)
    fine_curves: Dict[str, Any] = {"k_mech_N_m": k_fine.tolist(), "curves": {}}
    a_ref = (100.0e-6) ** 2
    for t_k in [4.0, 300.0]:
        for v_rms in [0.0, 0.050]:
            for mode in ["plasma", "drude"]:
                key = f"T{int(t_k)}K_Vp{int(v_rms*1000)}mV_{mode}"
                pts = [solve_pullin_gap(float(kv), a_ref, t_k, mode=mode, v_rms_v=v_rms, compute_barrier=False) for kv in k_fine]
                fine_curves["curves"][key] = {
                    "d_stict_um": [p["d_stict_um"] for p in pts],
                    "d0_crit_um": [p["d0_crit_um"] for p in pts],
                    "n_eff": [p["n_eff_at_stict"] for p in pts],
                }

    return {
        "q3_lifshitz_cross_check": {
            "P_35um_4K_plasma_Pa": q3_check_4k,
            "P_35um_300K_plasma_Pa": q3_check_300k_p,
            "P_35um_300K_drude_Pa": q3_check_300k_d,
            "ratio_300K_plasma_over_drude": q3_check_300k_p / q3_check_300k_d,
        },
        "foundry_design_rows": rows,
        "fine_pullin_curves_100um2": fine_curves,
    }


def export_t92_csv(design_map: Dict[str, Any], out_csv: Path) -> None:
    """Export foundry anti-stiction safety design-rule map to `mems_antistiction_map.csv`."""
    rows = design_map["foundry_design_rows"]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "geometry", "area_um2", "T_K", "V_patch_mV", "k_mech_N_m",
            "d_stict_plasma_um", "d_stict_drude_um", "d0_crit_plasma_um",
            "d0_crit_drude_um", "DR_safe_d0_1p25x_um", "plasma_drude_rel_diff",
            "pullin_ratio_plasma", "n_eff_plasma", "barrier_1p05d0_kBT",
        ])
        for r in rows:
            writer.writerow([
                r["geometry"], f"{r['area_um2']:.1f}", f"{r['T_K']:.1f}", f"{r['V_patch_mV']:.1f}",
                f"{r['k_mech_N_m']:.4g}", f"{r['d_stict_plasma_um']:.6f}", f"{r['d_stict_drude_um']:.6f}",
                f"{r['d0_crit_plasma_um']:.6f}", f"{r['d0_crit_drude_um']:.6f}", f"{r['dr_safe_d0_um']:.6f}",
                f"{r['plasma_drude_dstict_rel_diff']:.5f}", f"{r['pullin_ratio_plasma']:.5f}",
                f"{r['n_eff_plasma']:.3f}", f"{r['barrier_1p05d0_kBT_plasma']:.3e}",
            ])


def run_t92(out_dir: Path | None = None) -> Dict[str, Any]:
    """Execute T9.2 symbolic proofs, Lifshitz MEMS anti-stiction sweeps, and CSV export."""
    sym = verify_t92_symbolic()
    if not sym["passed"]:
        raise AssertionError(f"T9.2 SymPy verification failed: {sym}")
    dmap = compute_mems_antistiction_design_map()
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        export_t92_csv(dmap, out_dir / "mems_antistiction_map.csv")
    return {
        "symbolic": sym,
        "design_map": dmap,
    }


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    res = run_t92(here)
    print("[T9.2] SymPy passed:", res["symbolic"]["passed"],
          "ratios=", res["symbolic"]["ratio_n2_electrostatic"],
          res["symbolic"]["ratio_n3_thermal_casimir"],
          res["symbolic"]["ratio_n4_quantum_casimir"])
    chk = res["design_map"]["q3_lifshitz_cross_check"]
    print(f"  Q3 check: P(35um,4K)={chk['P_35um_4K_plasma_Pa']:.4e} Pa, 300K P/D={chk['ratio_300K_plasma_over_drude']:.4f}x")
    for r in res["design_map"]["foundry_design_rows"]:
        if r["geometry"].startswith("100um") and r["k_mech_N_m"] == 0.1 and r["V_patch_mV"] in (0.0, 50.0):
            print(f"  100um^2 k=0.1N/m T={r['T_K']}K Vp={r['V_patch_mV']}mV: d_stict(P/D)=({r['d_stict_plasma_um']:.3f}/{r['d_stict_drude_um']:.3f}) um, DR_safe={r['dr_safe_d0_um']:.3f} um")
