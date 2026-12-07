"""
Master Track 2 Runner & 300-DPI Figure Generator:
Executes B2.1, B2.2, and B2.3, writes deterministic `results_track2.json`,
and generates 4 publication-grade 300-DPI figures in `figures/`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b21_sympy_spinodal_crossover import (
    C_minus_analytic,
    C_plus_analytic,
    A_plus_analytic,
    Fp_val,
    Up_val,
    find_maxwell_coexistence,
    p_of_t,
    run_numerical_b21_checks,
    run_symbolic_b21_proofs,
)
from b22_quantum_tunneling_and_1loop import (
    CanonicalMap,
    psi_of_x,
    run_1loop_cusp_shift_study,
    run_decay_rate_study,
    run_double_well_splitting_study,
    run_qft_bounce_study,
)
from b23_phase_diagram_and_analog_bridge import (
    build_bec_double_well_analog,
    build_rf_squid_analog,
    build_wekk_3regime_phase_diagram,
    verify_analog_cusp_sympy,
)


plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.grid": True,
        "grid.alpha": 0.25,
    }
)


def make_figures(results: Dict[str, Any], fig_dir: Path) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    cmap = CanonicalMap(sv=1.0)

    # -----------------------------------------------------------------------
    # Figure 1: Spinodal Potential, Barrier 3/2 Scaling & Crossover Temperature
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Panel (a): Double-well U_p(x; R) at t = 0.5 (p = 64/31)
    ax = axes[0]
    bm05 = find_maxwell_coexistence(0.5)
    p05 = bm05["p"]
    Rc05, Rp05, Rm05 = bm05["R_c"], bm05["R_plus"], bm05["R_minus"]
    psi_grid = np.linspace(float(psi_of_x(1.2, 1.0)), float(psi_of_x(70.0, 1.0)), 600)
    for label, Rval, col, ls in [
        (r"$R = R_- + 0.15\Delta R$", Rm05 + 0.15 * (Rp05 - Rm05), "#1f77b4", "--"),
        (r"$R = R_c$ (Maxwell)", Rc05, "#d62728", "-"),
        (r"$R = R_+ - 0.15\Delta R$", Rp05 - 0.15 * (Rp05 - Rm05), "#2ca02c", "-."),
    ]:
        Uvals = cmap.potential_psi(psi_grid, p05, Rval)
        ax.plot(psi_grid, Uvals - np.min(Uvals), color=col, linestyle=ls, lw=1.8, label=label)
    ax.set_ylim(-0.002, 0.055)
    ax.set_xlabel(r"Canonical Field $\tilde{\psi}$ ($S=1$)")
    ax.set_ylabel(r"$U_{64/31}(\tilde{\psi}; R) - U_{\min}$")
    ax.set_title(r"(a) Bistable Potential ($t=1/2, p=64/31$)")
    ax.legend(loc="upper center", frameon=True)

    # Panel (b): Spinodal barrier delta^(3/2) & top curvature delta^(1/2)
    ax = axes[1]
    sc05 = results["b21"]["numerical"]["spinodal_scaling_checks"]["t=0.5"]
    deltas = np.array([r["delta"] for r in sc05["upper_fold"]])
    dU_num = np.array([r["dU_num"] for r in sc05["upper_fold"]])
    dU_asy = np.array([r["dU_asymp"] for r in sc05["upper_fold"]])
    w2_num = np.array([r["omega_top_sq_num"] for r in sc05["upper_fold"]])
    w2_asy = np.array([r["omega_top_sq_asymp"] for r in sc05["upper_fold"]])
    ax.loglog(deltas, dU_num, "o", color="#d62728", ms=6, label=r"$\Delta U_+$ (exact)")
    ax.loglog(deltas, dU_asy, "-", color="#d62728", lw=1.5, label=r"$C_+(1/2)\,\delta_+^{3/2}$")
    ax.loglog(deltas, w2_num, "s", color="#1f77b4", ms=5.5, label=r"$\hat{\omega}_{\mathrm{top}}^2$ (exact)")
    ax.loglog(deltas, w2_asy, "--", color="#1f77b4", lw=1.5, label=r"$A_+(1/2)\,\delta_+^{1/2}$")
    ax.set_xlabel(r"Spinodal Detuning $\delta_+ = R_+ - R$")
    ax.set_ylabel("Dimensionless Barrier / Curvature")
    ax.set_title(r"(b) Exact $\delta_+^{3/2}$ & $\delta_+^{1/2}$ Spinodal Scaling")
    ax.legend(loc="lower right", frameon=True)

    # Panel (c): T0(p, R_c) across cusp wedge & CGB delta_2 < 0
    ax = axes[2]
    wb = results["b23"]["wekk_3regime_phase_diagram"]["wedge_coexistence_T0"]
    p_arr = np.array([r["p"] for r in wb])
    T0_arr = np.array([r["T0_K_50um"] for r in wb])
    ax.plot(p_arr, T0_arr, "o-", color="#6a3d9a", lw=1.8, ms=4.5, label=r"$T_0(p, R_c)$ at $\ell=50\;\mu\mathrm{m}$")
    ax.axvline(48.0 / 23.0, color="k", ls=":", lw=1.3, label=r"Cusp $p_* = 48/23$")
    ax.axvline(2.0, color="#7f7f7f", ls="--", lw=1.2, label=r"Quadratic $p = 2$")
    ax.set_xlabel(r"Potential Exponent $p = 48/(23+t^2)$")
    ax.set_ylabel(r"Crossover Temperature $T_0$ [K]")
    ax.set_title(r"(c) Coexistence $T_0(p, R_c)$ ($S=1, \ell=50\;\mu\mathrm{m}$)")
    ax.legend(loc="lower left", frameon=True)

    fig.savefig(fig_dir / "fig1_spinodal_barrier_and_crossover.png", dpi=300)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 2: 1D/3D Schrodinger Tunneling, Decay Rates & QFT O(3)/O(4) Bounces
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), constrained_layout=True)

    # Panel (a): 1D avoided-crossing splitting vs WKB
    ax = axes[0]
    for t_key, col, mk in [("t=0.35", "#1f77b4", "o"), ("t=0.5", "#d62728", "s")]:
        sw = results["b22"]["double_well_splitting"][t_key]["hbar_sweep"]
        inv_hb = np.array([1.0 / r["hbar_eff"] for r in sw])
        dE_ex = np.array([r["dE_exact"] for r in sw])
        dE_wk = np.array([r["dE_wkb"] for r in sw])
        ax.semilogy(inv_hb, dE_ex, mk, color=col, ms=6, label=f"Exact 1D ({t_key})")
        ax.semilogy(inv_hb, dE_wk, "-", color=col, lw=1.5, label=f"WKB Herring ({t_key})")
    ax.set_xlabel(r"Inverse Effective Planck $1/\hbar_{\mathrm{eff}}$")
    ax.set_ylabel(r"Tunneling Splitting $\Delta E_{\min}$")
    ax.set_title(r"(a) Exact 1D Double-Well Splitting vs. WKB")
    ax.legend(loc="upper right", frameon=True, fontsize=7.8)

    # Panel (b): 1D & 3D radial CAP decay rates vs WKB
    ax = axes[1]
    d1 = results["b22"]["metastability_decay"]["decay_1d"]
    d3 = results["b22"]["metastability_decay"]["decay_3d_radial"]
    f1 = np.array([r["frac_above_Rc"] for r in d1])
    g1_ex = np.array([r["Gamma_exact"] for r in d1])
    g1_wk = np.array([r["Gamma_wkb"] for r in d1])
    f3 = np.array([r["frac_above_Rc"] for r in d3])
    g3_ex = np.array([r["Gamma_exact_3d"] for r in d3])
    g3_wk = np.array([r["Gamma_wkb_3d"] for r in d3])
    ax.semilogy(f1, g1_ex, "o", color="#d62728", ms=6, label=r"1D CAP $\Gamma_{\mathrm{exact}}$")
    ax.semilogy(f1, g1_wk, "-", color="#d62728", lw=1.5, label=r"1D WKB $\Gamma_{\mathrm{WKB}}$")
    ax.semilogy(f3, g3_ex, "^", color="#2ca02c", ms=6.5, label=r"3D $s$-wave $\Gamma_{\mathrm{exact}}$")
    ax.semilogy(f3, g3_wk, "--", color="#2ca02c", lw=1.5, label=r"3D WKB $\Gamma_{\mathrm{WKB}}$")
    ax.set_xlabel(r"Normalized Overdensity $(R - R_c)/(R_+ - R_c)$")
    ax.set_ylabel(r"Metastability Decay Rate $\Gamma$")
    ax.set_title(r"(b) 1D & 3D Radial Tunneling Decay ($\hbar_{\mathrm{eff}}=0.008$)")
    ax.legend(loc="lower right", frameon=True, fontsize=8.0)

    # Panel (c): QFT O(3)/O(4) exact thick-wall vs thin-wall
    ax = axes[2]
    bs = results["b22"]["qft_bounces"]["bounce_sweep"]
    dp_arr = np.array([r["delta_plus"] for r in bs])
    s3_ex = np.array([r["S3_exact"] for r in bs])
    s3_tw = np.array([r["S3_thinwall"] for r in bs])
    s4_ex = np.array([r["S4_exact"] for r in bs])
    s4_tw = np.array([r["S4_thinwall"] for r in bs])
    ax.loglog(dp_arr, s3_ex, "o-", color="#1f77b4", ms=5.5, lw=1.6, label=r"$S_3$ Exact Shooting")
    ax.loglog(dp_arr, s3_tw, "--", color="#1f77b4", lw=1.3, label=r"$S_3$ Thin-Wall")
    ax.loglog(dp_arr, s4_ex, "s-", color="#ff7f0e", ms=5.5, lw=1.6, label=r"$S_4$ Exact Shooting")
    ax.loglog(dp_arr, s4_tw, ":", color="#ff7f0e", lw=1.5, label=r"$S_4$ Thin-Wall")
    ax.set_xlabel(r"Spinodal Detuning $\delta_+ = R_+ - R$")
    ax.set_ylabel(r"Euclidean Bounce Action $S_3, S_4$")
    ax.set_title(r"(c) $O(3)$ & $O(4)$ Thick-Wall Bounces ($t=1/2$)")
    ax.legend(loc="lower right", frameon=True, fontsize=7.8)

    fig.savefig(fig_dir / "fig2_quantum_tunneling_and_bounces.png", dpi=300)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 3: 1-Loop Hartree / Gaussian Quantum Shift of Cusp (p_*, x_*)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), constrained_layout=True)

    sw1 = results["b22"]["one_loop_cusp_shift"]["nonlinear_hartree_sweep"]
    kq = np.array([r["kappa_q"] for r in sw1])
    dp_nl = np.array([-r["delta_p_star"] for r in sw1])
    dp_lin = np.array([-r["delta_p_linear_pred"] for r in sw1])
    dx_nl = np.array([r["delta_x_star"] for r in sw1])
    np_pt = results["b22"]["one_loop_cusp_shift"]["nonperturbative_gaussian_kq_1e3"]

    ax = axes[0]
    ax.loglog(kq, dp_nl, "o", color="#d62728", ms=6, label=r"$-\delta p_*$ (nonlinear Hartree)")
    ax.loglog(kq, dp_lin, "-", color="#d62728", lw=1.4, label=r"Linear slope $0.01630\,\kappa_q$")
    ax.loglog([1e-3], [-np_pt["delta_p_star"]], "*", color="k", ms=10, label=r"Non-pert. Gaussian ($\kappa_q=10^{-3}$)")
    ax.loglog(kq, dx_nl, "s--", color="#1f77b4", ms=5.5, lw=1.4, label=r"$+\delta x_*$ ($\approx +2.851\,\kappa_q$)")
    ax.set_xlabel(r"Quantum Fluctuation Variance $\kappa_q = \langle \delta\tilde{\psi}^2 \rangle$")
    ax.set_ylabel(r"1-Loop Cusp Shift $|\delta p_*|, |\delta x_*|$")
    ax.set_title(r"(a) 1-Loop Shift of $(p_*=48/23, x_*=23/3)$")
    ax.legend(loc="upper left", frameon=True, fontsize=8.2)

    ax = axes[1]
    p_sh = np.array([r["p_star_shifted"] for r in sw1])
    R_sh = np.array([r["R_star_shifted"] for r in sw1])
    # Also draw classical spinodal curves R_pm(p) near the cusp
    t_dense = np.linspace(0.0, 0.35, 200)
    p_cl = np.array([p_of_t(tv) for tv in t_dense])
    x1_cl = (23.0 + t_dense**2) / ((1.0 + t_dense) * (3.0 + t_dense))
    x2_cl = (23.0 + t_dense**2) / ((1.0 - t_dense) * (3.0 - t_dense))
    Rp_cl = np.array([Fp_val(p_cl[i], x1_cl[i]) for i in range(len(t_dense))])
    Rm_cl = np.array([Fp_val(p_cl[i], x2_cl[i]) for i in range(len(t_dense))])
    ax.plot(p_cl, Rp_cl, "k-", lw=1.5, label=r"Classical Spinodals $R_\pm(p)$")
    ax.plot(p_cl, Rm_cl, "k-", lw=1.5)
    ax.fill_between(p_cl, Rm_cl, Rp_cl, color="#ffeda0", alpha=0.6, label="Classical Bistable Wedge")
    ax.plot(p_sh, R_sh, "o-", color="#d62728", ms=5.5, lw=1.6, label=r"1-Loop Cusp Trajectory ($\kappa_q \uparrow$)")
    ax.plot([48.0 / 23.0], [results["b22"]["one_loop_cusp_shift"]["classical_cusp"]["R_star"]], "*", color="#1f77b4", ms=11, label=r"Classical Cusp $(48/23, R_*)$")
    ax.set_xlim(2.076, 2.0875)
    ax.set_ylim(0.955, 0.990)
    ax.set_xlabel(r"Exponent $p$")
    ax.set_ylabel(r"Dimensionless Density $R$")
    ax.set_title(r"(b) Quantum Cusp Drift & Wedge Contraction")
    ax.legend(loc="lower right", frameon=True, fontsize=8.0)

    # Add inset zoom showing the 1-loop trajectory near (48/23, R_*)
    ax_ins = ax.inset_axes([0.08, 0.50, 0.45, 0.43])
    ax_ins.plot(p_cl, Rp_cl, "k-", lw=1.2)
    ax_ins.plot(p_cl, Rm_cl, "k-", lw=1.2)
    ax_ins.fill_between(p_cl, Rm_cl, Rp_cl, color="#ffeda0", alpha=0.6)
    ax_ins.plot(p_sh, R_sh, "o-", color="#d62728", ms=4.0, lw=1.4)
    ax_ins.plot([48.0 / 23.0], [results["b22"]["one_loop_cusp_shift"]["classical_cusp"]["R_star"]], "*", color="#1f77b4", ms=8)
    ax_ins.set_xlim(2.08675, 2.08702)
    ax_ins.set_ylim(0.98675, 0.98780)
    ax_ins.tick_params(labelsize=7)
    ax_ins.set_title(r"Zoom ($\kappa_q \leq 10^{-2}$)", fontsize=7.5)
    ax.indicate_inset_zoom(ax_ins, edgecolor="gray", lw=0.8)

    fig.savefig(fig_dir / "fig3_one_loop_cusp_shift.png", dpi=300)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 4: Unified 3-Regime Phase Diagram, rf-SQUID MQT & hbar->0 Bridge
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4), constrained_layout=True)

    # Panel (a): 3-regime (R, T) phase diagram at p = 64/31 (50 um, S = 1)
    ax = axes[0]
    rt = results["b23"]["wekk_3regime_phase_diagram"]["t05_RT_slice"]
    R_sl = np.array([r["R"] for r in rt])
    T0_sl = np.array([r["T0_K_50um"] for r in rt])
    ax.plot(R_sl, T0_sl, "-", color="#6a3d9a", lw=2.2, label=r"$T_0(R) = \hbar\omega_{\mathrm{top}}/(2\pi k_B)$")
    ax.fill_between(R_sl, 0.0, T0_sl, color="#ccebc5", alpha=0.75, label="III: Quantum Instanton")
    ax.fill_between(R_sl, T0_sl, 1.8, color="#fed9a6", alpha=0.65, label="II: Thermal Kramers")
    ax.axvspan(0.835, Rm05, color="#fbb4ae", alpha=0.6, label="I: Spinodal Roll-off")
    ax.axvspan(Rp05, 0.920, color="#fbb4ae", alpha=0.6)
    ax.axvline(Rc05, color="#d62728", ls="--", lw=1.6, label=r"Maxwell $R_c(1/2) = 0.8816$")
    ax.set_xlim(0.835, 0.920)
    ax.set_ylim(0.0, 1.55)
    ax.set_xlabel(r"Dimensionless Trace Density $R$")
    ax.set_ylabel(r"Temperature $T$ [K] ($\ell=50\;\mu\mathrm{m}$)")
    ax.set_title(r"(a) 3-Regime Phase Diagram ($p = 64/31$)")
    ax.legend(loc="upper center", frameon=True, fontsize=7.4)

    # Panel (b): rf-SQUID MQT vs Kramers escape rates
    ax = axes[1]
    sq_sw = results["b23"]["rf_squid_analog"]["sweep"]
    f_sq = np.array([r["frac_crit"] for r in sq_sw])
    gm_sq = np.array([r["Gamma_MQT_Hz"] for r in sq_sw])
    gk_sq = np.array([r["Gamma_Kr_300mK_Hz"] for r in sq_sw])
    T0_sq = np.array([r["T0_mK"] for r in sq_sw])
    ax.semilogy(f_sq, gm_sq, "o-", color="#1f77b4", ms=4, lw=1.7, label=r"MQT ($T \ll T_0 \sim 196\;\mathrm{mK}$)")
    ax.semilogy(f_sq, gk_sq, "s--", color="#d62728", ms=4, lw=1.7, label=r"Kramers ($T = 300\;\mathrm{mK}$)")
    ax.set_xlabel(r"Flux Bias $\delta\phi_{\mathrm{ext}} / \delta\phi_{\mathrm{ext},c}$ ($\beta_L=1.519$)")
    ax.set_ylabel(r"Escape Rate $\Gamma$ [Hz]")
    ax.set_title(r"(b) Nb rf-SQUID Analog: MQT vs. Kramers")
    ax.set_ylim(1e-16, 1e12)
    ax.legend(loc="lower right", frameon=True, fontsize=8.0)

    # Panel (c): hbar -> 0 Maxwell Coexistence Recovery across ALL 3 systems!
    ax = axes[2]
    wekk_sw = results["b22"]["double_well_splitting"]["t=0.5"]["hbar_sweep"]
    hb_w = np.array([r["hbar_eff"] for r in wekk_sw])
    err_w = np.array([abs(r["R_shift"]) for r in wekk_sw])
    sq_rec = results["b23"]["rf_squid_analog"]["hbar_to_zero_maxwell_recovery"]
    hb_s = np.array([r["hbar_eff"] for r in sq_rec])
    err_s = np.array([r["abs_err_from_Maxwell"] for r in sq_rec])
    bec_rec = results["b23"]["bec_double_well_analog"]["hbar_to_zero_N_scaling"]
    hb_b = np.array([r["hbar_eff_1_over_N"] for r in bec_rec])
    err_b = np.array([r["abs_err_from_Maxwell"] for r in bec_rec])
    ax.loglog(hb_w, err_w, "o-", color="#d62728", ms=5.5, lw=1.6, label=r"WEKK-SUT $|R_{\mathrm{res}} - R_c|$")
    ax.loglog(hb_s, err_s, "s-", color="#1f77b4", ms=5.5, lw=1.6, label=r"rf-SQUID $|\phi_{\mathrm{res}} - \phi_{\mathrm{eq}}|$")
    ax.loglog(hb_b, err_b, "^-", color="#2ca02c", ms=6, lw=1.6, label=r"$^{87}$Rb BEC $|\Delta\mu_{\mathrm{res}} - \Delta\mu_{\mathrm{eq}}|$")
    # Reference O(hbar) slope line
    hb_ref = np.geomspace(4e-3, 0.2, 50)
    ax.loglog(hb_ref, 0.055 * hb_ref, "k:", lw=1.2, label=r"$O(\hbar_{\mathrm{eff}})$ Scaling")
    ax.set_xlabel(r"Effective Planck Parameter $\hbar_{\mathrm{eff}}$ (or $1/N$)")
    ax.set_ylabel(r"Coexistence Shift from Classical Maxwell")
    ax.set_title(r"(c) Exact $\hbar_{\mathrm{eff}} \to 0$ Maxwell Recovery")
    ax.legend(loc="upper left", frameon=True, fontsize=7.6)

    fig.savefig(fig_dir / "fig4_unified_3regime_and_analog_bridge.png", dpi=300)
    plt.close(fig)


def main() -> None:
    root = Path(__file__).resolve().parent
    cmap = CanonicalMap(sv=1.0)

    print("Running B2.1 symbolic & numerical checks...", flush=True)
    b21 = {
        "symbolic": run_symbolic_b21_proofs(),
        "numerical": run_numerical_b21_checks(sv=1.0),
    }

    print("Running B2.2 quantum tunneling, bounces & 1-loop cusp shift...", flush=True)
    b22 = {
        "double_well_splitting": run_double_well_splitting_study(cmap),
        "metastability_decay": run_decay_rate_study(cmap),
        "qft_bounces": run_qft_bounce_study(cmap),
        "one_loop_cusp_shift": run_1loop_cusp_shift_study(sv=1.0),
    }

    print("Running B2.3 3-regime phase diagram & rf-SQUID/BEC bridge...", flush=True)
    b23 = {
        "symbolic_analog_proofs": verify_analog_cusp_sympy(),
        "wekk_3regime_phase_diagram": build_wekk_3regime_phase_diagram(sv=1.0),
        "rf_squid_analog": build_rf_squid_analog(),
        "bec_double_well_analog": build_bec_double_well_analog(),
    }

    results: Dict[str, Any] = {
        "track": "track2_catastrophe",
        "anchors": {
            "p_star": 48.0 / 23.0,
            "x_star": 23.0 / 3.0,
            "R_star": float(Fp_val(48.0 / 23.0, 23.0 / 3.0)),
            "rational_uniformization": "p(t) = 48/(23+t^2), x1(t) = (23+t^2)/((1+t)(3+t)), x2(t) = (23+t^2)/((1-t)(3-t))",
        },
        "b21": b21,
        "b22": b22,
        "b23": b23,
    }

    out_path = root / "results_track2.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Wrote {out_path}", flush=True)

    print("Generating 4 300-DPI figures...", flush=True)
    make_figures(results, root / "figures")
    print("Track 2 complete!", flush=True)
    print("B2.1 symbolic all_zero:", b21["symbolic"]["all_zero_residuals"])
    print("B2.3 symbolic all_zero:", b23["symbolic_analog_proofs"]["all_zero_residuals"])
    print("rf-SQUID hbar->0 errors:", [(r["hbar_eff"], round(r["abs_err_from_Maxwell"], 6)) for r in b23["rf_squid_analog"]["hbar_to_zero_maxwell_recovery"]])


if __name__ == "__main__":
    main()
