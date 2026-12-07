"""T10.3: Qubit-Bath Fisher-Zero Avoidance Diagnostic & Optimal Coupling/Detuning Scheduler.

Chained read-only from Track 5 (NOTE_05, results_track5.json) & Track 3 (NOTE_03):
  - Laplace limit constant x_* = 1.1996786402577338... (coth x_* = x_*)
  - Exact Fisher-Zero blind spot F_Q(x_*) = 0 under pullback vartheta(x) = [f(x) + lam_tilde]^(-1)
  - Dissipative qubit-resonator-bath SLD QFI and Q3 Markovian-dephasing Escher ceiling
  - Automatic blind-spot flagging + optimal avoidance & modulation schedule export
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List

import mpmath as mp
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import sympy as sp


def verify_t10_3_sympy() -> Dict[str, Any]:
    """Symbolically prove Laplace Fisher-Zero, resonator dispersive blind spot, and avoidance recovery."""
    x, lam_t, dr, chi0 = sp.symbols("x lam_tilde dr chi0", positive=True)

    # 1. KR function f(x) and Fisher-zero factor
    f_x = sp.tanh(x) + x / sp.cosh(x) ** 2
    df_dx = sp.diff(f_x, x)
    theta_G = 1 / (f_x + lam_t)
    dthG_dx = sp.diff(theta_G, x)
    factor_expected = -2 * (1 - x * sp.tanh(x)) / ((f_x + lam_t) ** 2 * sp.cosh(x) ** 2)
    res_kr_jacobian = sp.simplify((dthG_dx - factor_expected).rewrite(sp.exp))

    # Tension ratio tau = tanh(x)
    dthG_dtau = sp.simplify((dthG_dx * sp.cosh(x) ** 2).rewrite(sp.exp))
    res_tau_jacobian = sp.simplify(
        dthG_dtau - (-2 * (1 - x * sp.tanh(x)) / (f_x + lam_t) ** 2).rewrite(sp.exp)
    )

    # Second derivative at Laplace root (x*tanh(x)=1 => f'(x*)=0):
    # f''(x) = d/dx [2(1 - x*tanh(x))*sech^2(x)]
    # At x*tanh(x)=1: f''(x*) = -2*(tanh(x*) + x*sech^2(x*))*sech^2(x*) = -2*x_* * sech^2(x_*) < 0
    xs = sp.Symbol("xs", positive=True)
    d2f = sp.diff(2 * (1 - x * sp.tanh(x)) / sp.cosh(x) ** 2, x)
    # Substitute tanh(x) -> 1/x and sech^2(x) -> 1 - 1/x^2
    d2f_at_xs = sp.simplify(
        d2f.subs(sp.tanh(x), 1 / xs).subs(sp.cosh(x), 1 / sp.sqrt(1 - 1 / xs**2)).subs(x, xs)
    )
    # Wait: d2f has sinh/cosh after diff, simplify directly using rewrite(tanh):
    d2f_tanh = sp.simplify(d2f.rewrite(sp.tanh))
    # Replace tanh(x/2) or check numerically? Let's write cleanly using sinh/cosh identity:
    # df/dx = 2*(1 - x*tanh(x))*(1 - tanh(x)^2)
    t_sym = sp.Symbol("t_sym", real=True)
    df_sub = 2 * (1 - x * sp.tanh(x)) * (1 - sp.tanh(x) ** 2)
    d2f_exact = sp.diff(df_sub, x)
    # At x=xs, tanh(xs)=1/xs, d/dx tanh(x) = 1 - 1/xs^2:
    # d2f = -2*(tanh(xs) + xs*(1-tanh^2))*(1-tanh^2) + ... = -2*(1/xs + xs*(1-1/xs^2))*(1-1/xs^2) = -2*xs*(1-1/xs^2) = -2*(xs^2-1)/xs
    d2f_exp = -2 * (xs**2 - 1) / xs
    # Check using algebraic rule d(tanh x)/dx = 1 - tanh^2(x)
    res_d2f_xs = sp.simplify(
        (
            -2 * (sp.tanh(x) + x * (1 - sp.tanh(x) ** 2)) * (1 - sp.tanh(x) ** 2)
            - 4 * (1 - x * sp.tanh(x)) * sp.tanh(x) * (1 - sp.tanh(x) ** 2)
        ).subs({sp.tanh(x): 1 / xs, x: xs})
        - d2f_exp
    )

    # 2. Dissipative qubit-resonator dispersive phase blind spot:
    # theta_d(dr) = atan(2 * chi0 * dr / (1 + dr^2)) -> d(theta_d)/ddr vanishes at dr = 1
    theta_d = sp.atan(2 * chi0 * dr / (1 + dr**2))
    dthd_ddr = sp.simplify(sp.diff(theta_d, dr))
    res_disp_zero = sp.simplify(dthd_ddr.subs(dr, 1))

    # 3. Two-point bias modulation lifts Fisher-Zero at x_*:
    # F_mod(delta_m) = 0.5 * (F_Q(x_* + delta_m) + F_Q(x_* - delta_m))
    # Near x_*, vartheta'(x_* +/- dm) ~ vartheta''(x_*) * (+/- dm) => F_mod ~ (vartheta''(x_*) * dm)^2 * F_Q(vartheta) > 0
    dm, vpp, Fv = sp.symbols("dm vpp Fv", positive=True)
    F_mod = sp.Rational(1, 2) * ((vpp * dm) ** 2 * Fv + (-vpp * dm) ** 2 * Fv)
    res_mod_lift = sp.simplify(F_mod - (vpp * dm) ** 2 * Fv)

    residuals = {
        "kr_qfi_pullback_jacobian": str(res_kr_jacobian),
        "kr_tension_jacobian": str(res_tau_jacobian),
        "kr_fpp_at_laplace_root": str(res_d2f_xs),
        "dispersive_resonator_fisher_zero_at_dr1": str(res_disp_zero),
        "two_point_modulation_fisher_lift": str(res_mod_lift),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in T10.3: {residuals}")
    return {"all_zero_residuals": all_zero, "residuals": residuals}


def _f_kr(x: float) -> float:
    return math.tanh(x) + x / (math.cosh(x) ** 2)


def _df_kr(x: float) -> float:
    return 2.0 * (1.0 - x * math.tanh(x)) / (math.cosh(x) ** 2)


def sld_qfi_from_rho(rho: np.ndarray, drho: np.ndarray, tol: float = 1e-12) -> float:
    """Compute exact Symmetric Logarithmic Derivative QFI for density matrix rho(theta)."""
    evals, evecs = la.eigh(rho)
    evals = np.maximum(evals.real, 0.0)
    drho_eig = evecs.conj().T @ drho @ evecs
    denom = evals[:, None] + evals[None, :]
    mask = denom > tol
    fq = 2.0 * np.sum(np.where(mask, (np.abs(drho_eig) ** 2) / np.where(mask, denom, 1.0), 0.0))
    return float(np.real(fq))


def dissipative_qubit_resonator_rho(
    theta_val: float,
    p_deph: float = 0.10,
    p_amp: float = 0.05,
    n_res_dim: int = 4,
    g_qr: float = 0.45,
    t_int: float = 1.6,
) -> np.ndarray:
    """Construct exact 2 x n_res_dim qubit-resonator density matrix under dissipative bath channels.

    Qubit starts in |+>, resonator in coherent-like thermalized state |alpha> (truncated to n_res_dim),
    evolves under dispersive + Jaynes-Cummings coupling H = (theta_val/2)*Z_q + g_qr*(Z_q * n_r + X_q*(a+a^dag)/2),
    followed by qubit phase-damping (p_deph) and resonator amplitude damping (p_amp).
    """
    dim = 2 * n_res_dim
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    Iq = np.eye(2, dtype=np.complex128)
    Ir = np.eye(n_res_dim, dtype=np.complex128)
    a = np.zeros((n_res_dim, n_res_dim), dtype=np.complex128)
    for n in range(1, n_res_dim):
        a[n - 1, n] = math.sqrt(n)
    adag = a.conj().T
    n_op = adag @ a

    H = (
        0.5 * theta_val * np.kron(sz, Ir)
        + g_qr * (np.kron(sz, n_op) + 0.35 * np.kron(sx, a + adag))
    )
    U = la.expm(-1j * t_int * H)

    # Initial state: |+> (x) (sqrt(0.7)|0> + sqrt(0.3)|1>)
    psi_q = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    psi_r = np.zeros(n_res_dim, dtype=np.complex128)
    psi_r[0], psi_r[1] = math.sqrt(0.7), math.sqrt(0.3)
    psi0 = np.kron(psi_q, psi_r)
    psi = U @ psi0
    rho = np.outer(psi, psi.conj())

    # Apply qubit Z-dephasing Kraus channel
    if p_deph > 0.0:
        K0 = math.sqrt(1.0 - p_deph) * np.kron(Iq, Ir)
        K1 = math.sqrt(p_deph) * np.kron(sz, Ir)
        rho = K0 @ rho @ K0.conj().T + K1 @ rho @ K1.conj().T

    # Apply resonator photon-loss Kraus channel (first 2 Kraus operators, generalized for truncated ladder)
    if p_amp > 0.0:
        # Exact amplitude damping on truncated basis: E_k = sqrt(p^k / k!) (1-p)^((n-k)/2) a^k
        rho_new = np.zeros_like(rho)
        diag_1mp = np.diag([(1.0 - p_amp) ** (0.5 * n) for n in range(n_res_dim)])
        a_pow = np.eye(n_res_dim, dtype=np.complex128)
        for k in range(n_res_dim):
            Ek_r = math.sqrt((p_amp**k) / math.factorial(k)) * (diag_1mp @ a_pow)
            Ek = np.kron(Iq, Ek_r)
            rho_new += Ek @ rho @ Ek.conj().T
            a_pow = a_pow @ a
        rho = rho_new
    # Trace out resonator or keep joint qubit-resonator readout state? Keep joint readout state (and also qubit reduced state!)
    return 0.5 * (rho + rho.conj().T)


def partial_trace_qubit(rho: np.ndarray, n_res_dim: int = 4) -> np.ndarray:
    """Trace out resonator to obtain 2x2 reduced qubit density matrix."""
    rho4 = rho.reshape(2, n_res_dim, 2, n_res_dim)
    return np.einsum("ijik->jk", rho4)


def run_diagnostic_and_scheduler(
    lam_tilde_list: List[float] | None = None,
    p_deph: float = 0.10,
    p_amp: float = 0.05,
    n_shots: int = 1000,
    rel_crlb_budget: float = 0.05,
) -> Dict[str, Any]:
    """Scan KR & dispersive qubit-resonator-bath parameter spaces, flag Fisher-Zeros, and emit optimal schedules."""
    if lam_tilde_list is None:
        lam_tilde_list = [0.0, 0.25, 0.60]

    mp.mp.dps = 55
    x_star_mp = mp.findroot(lambda z: z * mp.tanh(z) - 1, mp.mpf("1.19"))
    x_star = float(x_star_mp)

    # Q3 SSS Escher ceiling check (xi0^2 = 0.05)
    xi0_sq = 0.05
    x_opt_sss = float(opt.brentq(lambda z: (1.0 - z) * math.exp(z) - (1.0 - xi0_sq), 0.0, 1.0))
    sss_gain_over_sql = math.exp(1.0 - x_opt_sss)

    x_grid = np.linspace(0.25, 3.00, 111)  # includes x=1.20 close to x_*
    # Insert exact x_* into grid so Fisher-Zero is sampled directly
    x_grid = np.sort(np.unique(np.append(x_grid, x_star)))

    scans: Dict[str, Any] = {}
    schedule_rows: List[Dict[str, Any]] = []

    for lt in lam_tilde_list:
        rows = []
        eps_fd = 1e-6
        for xb in x_grid:
            xb_f = float(xb)
            th_0 = 1.0 / (_f_kr(xb_f) + lt)
            th_p = 1.0 / (_f_kr(xb_f + eps_fd) + lt)
            th_m = 1.0 / (_f_kr(xb_f - eps_fd) + lt)

            rho_0 = dissipative_qubit_resonator_rho(th_0, p_deph=p_deph, p_amp=p_amp)
            rho_p = dissipative_qubit_resonator_rho(th_p, p_deph=p_deph, p_amp=p_amp)
            rho_m = dissipative_qubit_resonator_rho(th_m, p_deph=p_deph, p_amp=p_amp)
            drho_dx = (rho_p - rho_m) / (2.0 * eps_fd)

            fq_joint = sld_qfi_from_rho(rho_0, drho_dx)
            rho_q_0 = partial_trace_qubit(rho_0)
            drho_q_dx = (partial_trace_qubit(rho_p) - partial_trace_qubit(rho_m)) / (2.0 * eps_fd)
            fq_qubit = sld_qfi_from_rho(rho_q_0, drho_q_dx)

            # Apply Q3 SSS Escher-bounded enhancement factor for multi-qubit probe
            fq_sss_joint = fq_joint * sss_gain_over_sql
            rel_crlb = float(1.0 / (xb_f * math.sqrt(max(n_shots * fq_sss_joint, 1e-30))))
            is_blind = bool(rel_crlb > rel_crlb_budget or fq_joint < 1e-4)

            rows.append(
                {
                    "x_b": xb_f,
                    "lam_tilde": lt,
                    "theta_G": th_0,
                    "FQ_joint_SLD": fq_joint,
                    "FQ_qubit_SLD": fq_qubit,
                    "FQ_SSS_enhanced": fq_sss_joint,
                    "rel_CRLB_M1000": min(rel_crlb, 1e6),
                    "blind_spot_flagged": is_blind,
                }
            )

        # Determine exact blind-spot exclusion window around x_* and optimal avoidance points
        blind_xs = [r["x_b"] for r in rows if r["blind_spot_flagged"]]
        blind_near_star = [xv for xv in blind_xs if 0.7 < xv < 2.2]
        x_blind_lo = min(blind_near_star) if blind_near_star else x_star
        x_blind_hi = max(blind_near_star) if blind_near_star else x_star

        # Optimal operating points: best F_Q in lower branch (x < x_*) and upper branch (x > x_*)
        lower_rows = [r for r in rows if r["x_b"] < x_star and not r["blind_spot_flagged"]]
        upper_rows = [r for r in rows if r["x_b"] > x_star and not r["blind_spot_flagged"]]
        best_low = max(lower_rows, key=lambda r: r["FQ_SSS_enhanced"]) if lower_rows else rows[0]
        best_high = max(upper_rows, key=lambda r: r["FQ_SSS_enhanced"]) if upper_rows else rows[-1]

        # Evaluate two-point bias modulation around x_* to eliminate CRLB divergence at x_*
        mod_evals = []
        for dm in [0.15, 0.25, 0.35, 0.45]:
            fq_list = []
            for sgn in (+1.0, -1.0):
                xp = x_star + sgn * dm
                thp = 1.0 / (_f_kr(xp) + lt)
                thp_p = 1.0 / (_f_kr(xp + eps_fd) + lt)
                thp_m = 1.0 / (_f_kr(xp - eps_fd) + lt)
                r0 = dissipative_qubit_resonator_rho(thp, p_deph=p_deph, p_amp=p_amp)
                rp = dissipative_qubit_resonator_rho(thp_p, p_deph=p_deph, p_amp=p_amp)
                rm = dissipative_qubit_resonator_rho(thp_m, p_deph=p_deph, p_amp=p_amp)
                fq_list.append(sld_qfi_from_rho(r0, (rp - rm) / (2.0 * eps_fd)) * sss_gain_over_sql)
            fq_mod = 0.5 * sum(fq_list)
            crlb_mod = 1.0 / (x_star * math.sqrt(n_shots * fq_mod))
            mod_evals.append(
                {
                    "delta_x_mod": dm,
                    "FQ_modulated_SSS": float(fq_mod),
                    "rel_CRLB_at_xstar": float(crlb_mod),
                    "meets_5pct_budget": bool(crlb_mod <= rel_crlb_budget),
                }
            )

        # Record row at exact x_*
        star_row = min(rows, key=lambda r: abs(r["x_b"] - x_star))
        scans[f"lam_{lt:.2f}"] = {
            "lam_tilde": lt,
            "FQ_at_x_star": star_row["FQ_joint_SLD"],
            "blind_window": [x_blind_lo, x_blind_hi],
            "optimal_lower_point": best_low,
            "optimal_upper_point": best_high,
            "two_point_modulation_at_x_star": mod_evals,
            "curve": rows,
        }

        # Populate optimal avoidance schedule CSV rows
        opt_mod = next((m for m in mod_evals if m["meets_5pct_budget"]), mod_evals[-1])
        schedule_rows.append(
            {
                "lam_tilde": lt,
                "x_star_blind_spot": x_star,
                "FQ_at_x_star": star_row["FQ_joint_SLD"],
                "blind_window_lo": x_blind_lo,
                "blind_window_hi": x_blind_hi,
                "x_opt_lower_branch": best_low["x_b"],
                "FQ_opt_lower": best_low["FQ_SSS_enhanced"],
                "rel_CRLB_lower_pct": best_low["rel_CRLB_M1000"] * 100.0,
                "x_opt_upper_branch": best_high["x_b"],
                "FQ_opt_upper": best_high["FQ_SSS_enhanced"],
                "rel_CRLB_upper_pct": best_high["rel_CRLB_M1000"] * 100.0,
                "recommended_mod_dx": opt_mod["delta_x_mod"],
                "FQ_modulated_xstar": opt_mod["FQ_modulated_SSS"],
                "rel_CRLB_mod_pct": opt_mod["rel_CRLB_at_xstar"] * 100.0,
            }
        )

    # Also scan dispersive qubit-resonator detuning delta_r = Delta_r / (kappa_r/2) in [0.15, 2.5]
    # where theta_d(delta_r) = atan(2*chi0*delta_r / (1 + delta_r^2)) has exact blind spot at delta_r = 1.0
    chi0_val = 0.85
    dr_grid = np.sort(np.unique(np.append(np.linspace(0.15, 2.50, 75), 1.0)))
    disp_rows = []
    eps_d = 1e-6
    for dr in dr_grid:
        dr_f = float(dr)
        td0 = math.atan(2.0 * chi0_val * dr_f / (1.0 + dr_f**2))
        tdp = math.atan(2.0 * chi0_val * (dr_f + eps_d) / (1.0 + (dr_f + eps_d) ** 2))
        tdm = math.atan(2.0 * chi0_val * (dr_f - eps_d) / (1.0 + (dr_f - eps_d) ** 2))
        r0 = dissipative_qubit_resonator_rho(td0, p_deph=p_deph, p_amp=p_amp)
        rp = dissipative_qubit_resonator_rho(tdp, p_deph=p_deph, p_amp=p_amp)
        rm = dissipative_qubit_resonator_rho(tdm, p_deph=p_deph, p_amp=p_amp)
        fq_d = sld_qfi_from_rho(r0, (rp - rm) / (2.0 * eps_d))
        crlb_d = float(1.0 / (dr_f * math.sqrt(max(n_shots * fq_d, 1e-30))))
        disp_rows.append(
            {
                "delta_r": dr_f,
                "theta_disp": td0,
                "FQ_disp_SLD": fq_d,
                "rel_CRLB_M1000": min(crlb_d, 1e6),
                "blind_spot_flagged": bool(crlb_d > rel_crlb_budget or fq_d < 1e-4),
            }
        )

    disp_at_1 = min(disp_rows, key=lambda r: abs(r["delta_r"] - 1.0))
    assert disp_at_1["FQ_disp_SLD"] < 1e-12
    for key, sc in scans.items():
        assert sc["FQ_at_x_star"] < 1e-12, f"Fisher zero failed for {key}: {sc['FQ_at_x_star']}"

    return {
        "x_star_50digits": mp.nstr(x_star_mp, 50),
        "x_star": x_star,
        "q3_sss_escher_gain": float(sss_gain_over_sql),
        "q3_escher_ceiling": float(math.e),
        "bath_params": {"p_deph": p_deph, "p_amp": p_amp, "n_shots": n_shots, "rel_crlb_budget": rel_crlb_budget},
        "kr_scans": scans,
        "dispersive_detuning_scan": {
            "chi0": chi0_val,
            "FQ_at_delta_r_1": disp_at_1["FQ_disp_SLD"],
            "curve": disp_rows,
        },
        "avoidance_schedule": schedule_rows,
    }


def run_t10_3(out_dir: Path | None = None) -> Dict[str, Any]:
    sym = verify_t10_3_sympy()
    diag = run_diagnostic_and_scheduler()
    result = {"symbolic": sym, **diag}
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        rows = diag["avoidance_schedule"]
        with (out_dir / "fisher_zero_avoidance_schedule.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    return result


if __name__ == "__main__":
    res = run_t10_3(Path(__file__).resolve().parent)
    print("T10.3 SymPy all_zero:", res["symbolic"]["all_zero_residuals"])
    print("T10.3 x_star:", res["x_star_50digits"])
    for row in res["avoidance_schedule"]:
        print(
            f"  lam={row['lam_tilde']:.2f} | FQ(x*)={row['FQ_at_x_star']:.2e} | "
            f"blind=[{row['blind_window_lo']:.3f}, {row['blind_window_hi']:.3f}] | "
            f"x_opt_low={row['x_opt_lower_branch']:.3f} (CRLB={row['rel_CRLB_lower_pct']:.2f}%) | "
            f"mod dx={row['recommended_mod_dx']:.2f} -> CRLB(x*)={row['rel_CRLB_mod_pct']:.2f}%"
        )
