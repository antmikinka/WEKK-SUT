"""Generate 5 Publication-Grade 300-DPI Verification Figures.

Reads ``results/real_data_summary.json`` and ``results/experiment_ledger.json``
and saves PNG figures inside ``figures/``:
  - fig1_real_data_eotwash_and_cosmology.png
  - fig2_classical_catastrophe_and_casimir.png
  - fig3_quantum_correspondence_and_bell.png
  - fig4_statmech_relativity_and_wekk_protocols.png
  - fig5_wave2_quantum_classical_boundaries.png
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Any, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from experiment_simulator import ROOT_SEED, run_all_experiments
from real_data_confrontation import run_all_real_data

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})


def _load_or_run_results() -> tuple[Dict[str, Any], Dict[str, Any]]:
    real_path = RESULTS_DIR / "real_data_summary.json"
    exp_path = RESULTS_DIR / "experiment_ledger.json"
    if real_path.is_file():
        real_data = json.loads(real_path.read_text(encoding="utf-8"))
    else:
        real_data = run_all_real_data(save_json=True)
    if exp_path.is_file():
        exp_data = json.loads(exp_path.read_text(encoding="utf-8"))
    else:
        exp_data = run_all_experiments(ROOT_SEED, save_json=True)
    return real_data, exp_data


def make_fig1_real_data(real_data: Dict[str, Any], out_path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.4), dpi=300)

    # Panel A: Eot-Wash Yukawa 95% CL & 5-sigma + First-Principles 3D MC Check
    ax = axes[0, 0]
    ew = real_data["eotwash"]
    grid = ew["contour_grid"]
    ells = np.array([r["ell_um"] for r in grid])
    a95 = np.array([r["alpha_95_abs"] for r in grid])
    a5s = np.array([r["alpha_5sig_pos"] for r in grid])
    short_mask = ells <= 150.0
    ax.loglog(ells[short_mask], a95[short_mask], color="#1f4e79", lw=2.2,
              label="Eöt-Wash 95% CL ($\\ell \\leq 150\\,\\mu$m planar norm.)")
    ax.loglog(ells[~short_mask], a95[~short_mask], color="#1f4e79", lw=1.2, ls=":",
              label="Empirical extrap. ($\\ell > 150\\,\\mu$m)")
    ax.loglog(ells, a5s, color="#d95f02", lw=1.5, ls="--", label="Eöt-Wash 5$\\sigma$ discovery")
    ax.fill_between(ells[short_mask], a95[short_mask], 1e3, color="#1f4e79", alpha=0.10)

    mc = ew["first_principles_mc_check"]
    ax.scatter([56.0, 58.0, 100.0],
               [mc["56um"]["alpha95_first_principles_mc"],
                mc["58um"]["alpha95_first_principles_mc"],
                mc["100um"]["alpha95_first_principles_mc"]],
               color="#1b9e77", marker="D", s=45, zorder=5, edgecolor="black",
               label="First-principles 3D MC 95% CL")
    ax.scatter([58.0], [0.25], color="#b2182b", s=70, zorder=6, edgecolor="black",
               label="WEKK-SUT ($S=1,\\, \\ell=58\\,\\mu\\mathrm{m},\\, \\alpha=1/4$)")
    ax.axhline(0.25, color="#b2182b", lw=0.9, ls=":")
    ax.set_xlim(20, 5000)
    ax.set_ylim(1e-4, 5e2)
    ax.set_xlabel("Yukawa range $\\ell$ [$\\mu$m]")
    ax.set_ylabel("Coupling strength $|\\alpha|$")
    ax.set_title("A. Eöt-Wash 87-pt Exclusion ($\\chi^2_{\\mathrm{null}}=85.53/87$)")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    inset = ax.inset_axes([0.13, 0.08, 0.43, 0.27])
    s_mm = np.array(ew["s_mm"])
    tau = np.array(ew["tau_fNm"])
    sig = np.array(ew["sig_fNm"])
    mask = s_mm <= 0.35
    inset.errorbar(s_mm[mask] * 1000.0, tau[mask], yerr=sig[mask], fmt=".", ms=3.5, elinewidth=0.7, color="#333333")
    inset.axhline(0.0, color="#1f4e79", lw=0.8)
    inset.set_title("Raw Data.txt ($s < 350\\,\\mu$m)", fontsize=7.5)
    inset.set_xlabel("$s$ [$\\mu$m]", fontsize=7.0)
    inset.set_ylabel("$\\tau$ [fN$\\cdot$m]", fontsize=7.0)
    inset.tick_params(labelsize=6.8)

    # Panel B: DESI DR2 13-pt BAO normalized residuals
    ax = axes[0, 1]
    de = real_data["desi_dr2"]
    z_arr = np.array(de["z"])
    res_sig = np.array(de["residuals_sigma"])
    qtys = de["quantities"]
    x_idx = np.arange(len(z_arr))
    colors = ["#2b83ba" if q == "DV_over_rs" else ("#1b9e77" if q == "DM_over_rs" else "#7570b3") for q in qtys]
    ax.bar(x_idx, res_sig, color=colors, edgecolor="black", linewidth=0.5, alpha=0.85)
    ax.axhline(0.0, color="black", lw=1.0)
    ax.axhspan(-1.0, 1.0, color="gray", alpha=0.14)
    ax.axhspan(-2.0, 2.0, color="gray", alpha=0.07)
    labels = [f"{q.split('_')[0]}\n{z:.2f}" for z, q in zip(z_arr, qtys)]
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=7.0, rotation=35, ha="right")
    ax.set_ylabel("Normalized residual $(\\mathrm{obs}-\\mathrm{pred})/\\sigma$")
    ax.set_ylim(-2.1, 2.65)
    bf = de["best_fit_lcdm"]
    w0wa = de["best_fit_w0wacdm"]
    ax.set_title(f"B. DESI DR2 BAO ($\\Omega_m={bf['Omega_m']:.4f},\\, \\chi^2/\\mathrm{{dof}}={bf['chi2_min']:.2f}/11$)")
    ax.text(
        0.50, 0.80,
        f"$H_0 r_d = {bf['H0_rd_kms']:.1f} \\pm {bf['H0_rd_err_kms']:.1f}$ km/s\n"
        f"$\\Delta\\chi^2(\\mathrm{{Planck18}}) = {de['planck18_lcdm']['delta_chi2_vs_desi_best']:.2f}$\n"
        f"$w_0 w_a$CDM $\\chi^2 = {w0wa['chi2_min']:.2f}/9$",
        transform=ax.transAxes, fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.92),
    )

    # Panel C: GW170817 (Mc_src, tildeLambda) posterior
    ax = axes[1, 0]
    gw = real_data["gw170817"]
    mc = np.array(gw["samples_mc_src"])
    tl = np.array(gw["samples_tilde_lambda"])
    hb = ax.hexbin(mc, tl, gridsize=36, cmap="viridis", mincnt=1)
    fig.colorbar(hb, ax=ax, label="Posterior sample count")
    ax.axhline(720.0, color="#d73027", lw=1.8, ls="--", label="Abbott (2019) $\\tilde{\\Lambda}_{90} \\leq 720$")
    ax.axhline(gw["tilde_lambda_90"], color="#fc8d59", lw=1.6, ls="-.",
               label=f"Flat+$q$-Jac. $\\tilde{{\\Lambda}}_{{90}} = {gw['tilde_lambda_90']:.1f}$")
    ax.set_xlabel("Source-frame chirp mass $\\mathcal{M}_c^{\\mathrm{src}}$ [$M_\\odot$]")
    ax.set_ylabel("Binary tidal deformability $\\tilde{\\Lambda}$")
    ax.set_title(f"C. GW170817 Posterior ($N={gw['n_samples']:,}$, $z=0.0099$)")
    ax.legend(loc="upper right", framealpha=0.92)

    # Panel D: NANOGrav 15-yr 14-bin Primary & 30-bin Sensitivity Check
    ax = axes[1, 1]
    ng = real_data["nanograv15"]
    freqs_nHz = np.array(ng["freqs_Hz"]) * 1e9
    med = np.array(ng["med_log10rho"])
    lo = med - np.array(ng["lo68_log10rho"])
    hi = np.array(ng["hi68_log10rho"]) - med
    ax.errorbar(freqs_nHz, med, yerr=[lo, hi], fmt="o", ms=4.0, capsize=2.5, color="#252525",
                label="NANOGrav 15-yr KDE (median $\\pm$ 68% CI)")
    m14 = ng["primary_14bin"]
    m30 = ng["sensitivity_30bin_white_noise_check"]
    ax.plot(freqs_nHz[:14], np.array(ng["mle_14bin_pred_log10rho"])[:14], color="#1b9e77", lw=2.2,
            label=f"14-bin primary ($\\gamma={m14['gamma_GW']:.2f}$, $\\log_{{10}} A={m14['log10_A_GWB']:.2f}$)")
    ax.plot(freqs_nHz, ng["mle_30bin_pred_log10rho"], color="#7570b3", lw=1.4, ls=":",
            label=f"30-bin white-noise check ($\\gamma={m30['gamma_GW']:.2f}$)")
    ax.plot(freqs_nHz, ng["smbhb_pred_log10rho"], color="#d95f02", lw=1.7, ls="--",
            label="SMBHB fixed $\\gamma=13/3$")
    ax.set_xscale("log")
    ax.set_xlabel("Frequency $f$ [nHz]")
    ax.set_ylabel("$\\log_{10}(\\rho\\,[\\mathrm{s}])$")
    ax.set_title("D. NANOGrav 15-yr HD KDE Spectrum (14-bin Primary)")
    ax.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_classical_and_casimir(exp_data: Dict[str, Any], out_path: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), dpi=300)
    exps = exp_data["experiments"]

    # Panel A: EXP-CL-01 Nonlinear Pendulum
    ax = axes[0]
    cl01 = exps["EXP-CL-01"]
    d01 = cl01["details"]
    ang = np.array(d01["angles_deg"])
    ax.plot(ang, d01["exact_ratio"], color="#1f4e79", lw=2.0, label="Exact $\\frac{2}{\\pi} K(\\sin(\\theta_0/2))$")
    ax.errorbar(ang, d01["measured_ratio"], yerr=d01["sigma_ratio"], fmt="o", ms=4.5, capsize=2.5,
                color="#b2182b", label=f"Photogate twin ($\\chi^2/\\mathrm{{dof}}={cl01['chi2_per_dof']:.2f}$)")
    ax.axhline(1.0, color="gray", lw=1.4, ls="--", label="Small-angle approx ($T/T_0=1$)")
    ax.set_xlabel("Initial amplitude $\\theta_0$ [deg]")
    ax.set_ylabel("Period ratio $T(\\theta_0)/T_0$")
    ax.set_title("EXP-CL-01: Nonlinear Pendulum")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel B: EXP-CL-02 Whitney A3 Cusp Hysteresis
    ax = axes[1]
    cl02 = exps["EXP-CL-02"]
    d02 = cl02["details"]
    b_grid = np.array(d02["b_grid"])
    ax.plot(b_grid, d02["x_forward"], color="#1b9e77", lw=2.0, label="Forward sweep ($b$ increasing)")
    ax.plot(b_grid, d02["x_backward"], color="#7570b3", lw=2.0, ls="--", label="Backward sweep ($b$ decreasing)")
    b_sn = cl02["predicted_value"]
    ax.axvline(b_sn, color="#d95f02", lw=1.2, ls=":", label=f"$\\pm b_{{\\mathrm{{sn}}}} = \\pm {b_sn:.4f}$")
    ax.axvline(-b_sn, color="#d95f02", lw=1.2, ls=":")
    ax.set_xlabel("Asymmetry control $b$")
    ax.set_ylabel("Equilibrium state $x$")
    ax.set_title(f"EXP-CL-02: Whitney $A_3$ Hysteresis ($a={d02['a_control']}$)")
    ax.legend(loc="upper right", framealpha=0.92)

    # Panel C: EXP-EM-03 Matsubara Lifshitz Casimir + Tensioned Shield Bowing
    ax = axes[2]
    em03 = exps["EXP-EM-03"]
    d03 = em03["details"]
    gaps = np.array(d03["gaps_um"])
    ax.loglog(gaps, d03["P_300K_pred_Pa"], color="#d95f02", lw=2.0, label="Matsubara Plasma + patch (300 K)")
    ax.loglog(gaps, d03["P_300K_drude_Pa"], color="#e6ab02", lw=1.5, ls=":", label="Matsubara Drude + patch (300 K)")
    ax.errorbar(gaps, d03["P_300K_meas_Pa"], yerr=d03["P_300K_sigma_Pa"], fmt="o", ms=3.8, color="#d95f02", capsize=2.0)
    ax.loglog(gaps, d03["P_4K_pred_Pa"], color="#1f4e79", lw=2.0, ls="-.", label="Matsubara Plasma + patch (4 K)")
    ax.scatter([35.0], [d03["P_Y_35um_Pa"]], color="#1b9e77", s=70, marker="s", zorder=5,
               label=f"$P_Y(35\\,\\mu\\mathrm{{m}})$ = {d03['P_Y_35um_Pa']:.2e} Pa")
    ax.scatter([35.0], [d03["dP_leak_4K_Pa"]], color="#b2182b", s=70, marker="^", zorder=5,
               label=f"4 K tensioned leak ({d03['shield_margin_4K']:.0f}$\\times$ margin)")
    ax.set_xlim(8.5, 82.0)
    ax.set_xlabel("Separation $d$ [$\\mu$m]")
    ax.set_ylabel("Pressure $|P|$ [Pa]")
    ax.set_title("EXP-EM-03: Matsubara Casimir & Tensioned Bowing")
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig3_quantum(exp_data: Dict[str, Any], out_path: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), dpi=300)
    exps = exp_data["experiments"]

    # Panel A: EXP-QM-01 5-LED Noisy I-V Shockley Fit
    ax = axes[0]
    qm01 = exps["EXP-QM-01"]
    d01 = qm01["details"]
    nu = np.array(d01["nu_THz"])
    V_th = np.array(d01["V_th_corr_V"])
    V_err = np.array(d01["V_th_err_V"])
    ax.errorbar(nu, V_th, yerr=V_err, fmt="o", ms=5.5, capsize=3.0, color="#1f4e79",
                label="5-LED $I$-$V$ fit ($\\sigma_{\\mathrm{sys+\\lambda}}$)")
    nu_line = np.linspace(nu.min() * 0.95, nu.max() * 1.05, 100)
    slope = (qm01["measured_value"] * 1e-34 * 1e12) / 1.602176634e-19
    intercept = np.mean(V_th) - slope * np.mean(nu)
    ax.plot(nu_line, slope * nu_line + intercept, color="#b2182b", lw=1.8,
            label=f"Fit $h = {qm01['measured_value']:.2f} \\pm {qm01['measured_uncertainty']:.2f}\\times 10^{{-34}}$")
    ax.set_xlabel("Frequency $\\nu = c/\\lambda$ [THz]")
    ax.set_ylabel("Fitted bandgap voltage $V_g$ [V]")
    ax.set_title("EXP-QM-01: 5-LED Full $I$-$V$ Planck Fit")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel B: EXP-QM-02 Single-Mode Optical Complementarity
    ax = axes[1]
    qm02 = exps["EXP-QM-02"]
    d02 = qm02["details"]
    D_arr = np.array(d02["D_meas"])
    V_arr = np.array(d02["V_meas"])
    th = np.linspace(0, np.pi / 2, 120)
    ax.plot(np.cos(th), np.sin(th), color="#1f4e79", lw=1.8, label="$V^2 + D^2 = 1$ pure boundary")
    ax.fill_between(np.cos(th), 0, np.sin(th), color="#1f4e79", alpha=0.08)
    ax.scatter(D_arr, V_arr, color="#1b9e77", s=45, zorder=5, edgecolor="black", label="Variable BS pure states")
    V_dec = np.array(d02["V_dec_meas"])
    ax.scatter(np.zeros_like(V_dec), V_dec, color="#d95f02", s=30, marker="s", zorder=4,
               label="Dephased mixed ($\\gamma_\\phi t \\in [0, 2.5]$)")
    ax.set_xlim(-0.06, 1.05)
    ax.set_ylim(0.0, 1.08)
    ax.set_xlabel("Path distinguishability $D$")
    ax.set_ylabel("Fringe visibility $V$")
    ax.set_title("EXP-QM-02: Single-Mode $V^2 + D^2 \\leq 1$")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.92)

    # Panel C: EXP-QM-03 Bell-CHSH
    ax = axes[2]
    qm03 = exps["EXP-QM-03"]
    d03 = qm03["details"]
    deltas = np.array(d03["deltas_deg"])
    ax.plot(deltas, d03["E_scan_pred"], color="#7570b3", lw=2.0, label="QM singlet $-0.985\\cos(2\\Delta\\theta)$")
    ax.errorbar(deltas, d03["E_scan_meas"], yerr=d03["E_scan_sig"], fmt="o", ms=4.0, capsize=2.5,
                color="#1f4e79", label="Coincidence data ($N=4000$/pt)")
    ax.set_xlabel("Relative analyzer angle $\\Delta\\theta$ [deg]")
    ax.set_ylabel("Correlation $E(\\Delta\\theta)$")
    ax.set_title(f"EXP-QM-03: Bell-CHSH $|S| = {qm03['measured_value']:.3f} \\pm {qm03['measured_uncertainty']:.3f}$")
    ax.text(
        0.04, 0.78,
        f"Classical LHV bound: $|S| \\leq 2$\n"
        f"Tsirelson bound: $2\\sqrt{{2}} = 2.828$\n"
        f"Violation: ${d03['bell_violation_sigma']:.1f}\\sigma$",
        transform=ax.transAxes, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.92),
    )
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig4_statmech_gr_and_protocols(exp_data: Dict[str, Any], out_path: Path) -> None:
    fig = plt.figure(figsize=(14.0, 8.6), dpi=300)
    gs = fig.add_gridspec(2, 3, hspace=0.35, wspace=0.28)
    exps = exp_data["experiments"]

    # Panel A: EXP-TH-01 Brownian MSD
    ax = fig.add_subplot(gs[0, 0])
    th01 = exps["EXP-TH-01"]
    d01 = th01["details"]
    tau_ind = np.array(d01["tau_s"])
    ax.errorbar(tau_ind, d01["msd_meas_um2"], yerr=d01["msd_err_um2"], fmt="o", ms=5.0, capsize=3.0,
                color="#1f4e79", label="Independent lag ensembles")
    ax.plot(tau_ind, d01["msd_pred_um2"], color="#b2182b", lw=1.8,
            label=f"Stokes-Einstein ($D={th01['predicted_value']:.3f}$)")
    ax.set_xlabel("Lag time $\\tau$ [s]")
    ax.set_ylabel("2D MSD [$\\mu\\mathrm{m}^2$]")
    ax.set_title("EXP-TH-01: Brownian Diffusion MSD")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel B: EXP-TH-02 Johnson-Nyquist 300 K vs 77 K (correlated 0.25% gain sys)
    ax = fig.add_subplot(gs[0, 1])
    th02 = exps["EXP-TH-02"]
    d02 = th02["details"]
    R_k = np.array(d02["R_kOhm"])
    ax.errorbar(R_k, d02["Sv_300K_nV2Hz"], yerr=d02["Sv_300K_err_nV2Hz"], fmt="o", ms=4.5, capsize=2.5,
                color="#d95f02", label="300.0 K PSD")
    ax.errorbar(R_k, d02["Sv_77K_nV2Hz"], yerr=d02["Sv_77K_err_nV2Hz"], fmt="s", ms=4.5, capsize=2.5,
                color="#1f4e79", label="77.36 K (LN$_2$) PSD")
    R_line = np.linspace(0, 105, 50)
    kB = th02["measured_value"] * 1e-23
    ax.plot(R_line, 4.0 * kB * 300.0 * R_line * 1e3 * 1e18, color="#d95f02", lw=1.2, alpha=0.7)
    ax.plot(R_line, 4.0 * kB * 77.36 * R_line * 1e3 * 1e18, color="#1f4e79", lw=1.2, alpha=0.7)
    ax.set_xlabel("Resistance $R$ [k$\\Omega$]")
    ax.set_ylabel("Noise PSD $S_V$ [$\\mathrm{nV}^2/\\mathrm{Hz}$]")
    ax.set_title(f"EXP-TH-02: Johnson-Nyquist ($k_B = {th02['measured_value']:.3f}\\times 10^{{-23}}$)")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel C: EXP-TH-03 Jarzynski
    ax = fig.add_subplot(gs[0, 2])
    th03 = exps["EXP-TH-03"]
    d03 = th03["details"]
    ax.hist(d03["work_samples"], bins=36, density=True, color="#7570b3", alpha=0.65, edgecolor="black", linewidth=0.4)
    ax.axvline(d03["mean_W_kBT"], color="#d95f02", lw=1.8, ls="--",
               label=f"$\\langle W\\rangle = {d03['mean_W_kBT']:.2f}\\,k_B T$")
    ax.axvline(th03["measured_value"], color="#1b9e77", lw=2.0,
               label=f"$\\Delta F_{{\\mathrm{{Jarz}}}} = {th03['measured_value']:.3f} \\pm {th03['measured_uncertainty']:.3f}$")
    ax.set_xlabel("Work $W / (k_B T)$")
    ax.set_ylabel("Probability density")
    ax.set_title("EXP-TH-03: Jarzynski Work Equality")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    # Panel D: EXP-GR-01 Cosmic Muon (Bethe-Bloch SR vs Galilean)
    ax = fig.add_subplot(gs[1, 0])
    gr01 = exps["EXP-GR-01"]
    d_gr = gr01["details"]
    alt = np.array(d_gr["altitudes_m"])
    ax.plot(alt, d_gr["p_sr"], color="#1f4e79", lw=2.0, label=f"Bethe-Bloch SR ($\\gamma_0={d_gr['gamma_top']:.1f}$)")
    ax.plot(alt, d_gr["p_gal"], color="#b2182b", lw=1.8, ls="--", label="Galilean ($\\gamma=1$)")
    ax.errorbar(alt, d_gr["p_meas"], yerr=d_gr["sigma_p"], fmt="o", ms=5.0, capsize=3.0,
                color="#1b9e77", label="Simulated detector counts")
    ax.set_xlabel("Atmospheric path $h$ [m]")
    ax.set_ylabel("Survival fraction $N(h)/N_0$")
    ax.set_title("EXP-GR-01: Cosmic Muon Time Dilation")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.92)

    # Panel E: EXP-QF-03 REAL Time-Series FFT 4-Gate MC (NO hardcoded 210.0!)
    ax = fig.add_subplot(gs[1, 1:])
    qf03 = exps["EXP-QF-03"]
    d_qf = qf03["details"]
    ax.scatter(d_qf["uldm_r_samples"], np.maximum(0.35, d_qf["uldm_z_samples"]), s=14, alpha=0.65, color="#1b9e77",
               label=f"True ULDM FFT ($P_{{4\\text{{-gate}}}}={100*d_qf['uldm_power']:.1f}\\%$)")
    ax.scatter(d_qf["drift_r_samples"], np.maximum(0.35, d_qf["drift_z_samples"]), s=16, alpha=0.6,
               color="#d95f02", marker="x", label=f"Common-mode drift (0/{d_qf['n_trials_per_mode']} pass)")
    ax.scatter(d_qf["null_r_samples"], np.maximum(0.35, d_qf["null_z_samples"]), s=10, alpha=0.45, color="#7570b3",
               label=f"Null noise (0/{d_qf['n_trials_per_mode']} pass)")
    ax.axvspan(1800, 4100, color="#1b9e77", alpha=0.10, label="Gate 4 veto band $K_{\\mathrm{Th}}/2 \\in [1800, 4100]$")
    ax.axhline(d_qf["z_global_threshold"], color="#b2182b", lw=1.6, ls="--",
               label=f"Gate 1 Bonferroni $5\\sigma$ ($Z={d_qf['z_global_threshold']:.2f}$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 6000)
    ax.set_ylim(0.3, 600)
    ax.set_xlabel("Dual-clock amplitude ratio $R = \\delta y_{\\mathrm{Th}} / \\delta y_{\\mathrm{Sr}}$")
    ax.set_ylabel("FFT cross-spectral statistic $Z$")
    ax.set_title(f"EXP-QF-03: $^{{229}}\\mathrm{{Th}}/^{{87}}\\mathrm{{Sr}}$ Time-Series FFT 4-Gate Discovery & Veto ({d_qf['n_trials_per_mode']} trials/mode)")
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.92, ncol=2)

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig5_wave2(exp_data: Dict[str, Any], out_path: Path) -> None:
    fig = plt.figure(figsize=(14.0, 8.6), dpi=300)
    gs = fig.add_gridspec(2, 6, hspace=0.36, wspace=0.45)
    exps = exp_data["experiments"]

    # Panel A: EXP-W2-01 Blackbody Spectral Radiance vs Rayleigh-Jeans UV Catastrophe
    ax = fig.add_subplot(gs[0, 0:2])
    w1 = exps["EXP-W2-01"]
    d1 = w1["details"]
    lam = np.array(d1["lam_nm"])
    for T_str, col in [("2000", "#7570b3"), ("2600", "#1b9e77"), ("3600", "#d95f02")]:
        sp = d1["spectra"][T_str]
        ax.plot(lam, np.array(sp["B_planck"]) * 1e-12, color=col, lw=1.8, label=f"Planck {T_str} K")
        ax.errorbar(lam[::2], np.array(sp["B_meas"])[::2] * 1e-12, yerr=np.array(sp["B_err"])[::2] * 1e-12,
                    fmt="o", ms=3.5, color=col, capsize=2.0)
    sp_rj = d1["spectra"]["3600"]
    ax.plot(lam, np.array(sp_rj["B_rj"]) * 1e-12, color="#b2182b", lw=1.8, ls="--",
            label="Rayleigh-Jeans 3600 K (UV cat.)")
    ax.set_ylim(0.0, 14.0)
    ax.set_xlabel("Wavelength $\\lambda$ [nm]")
    ax.set_ylabel("Spectral radiance $B_\\lambda$ [TW/($\\mathrm{m}^2\\,\\mathrm{sr}\\,\\mathrm{m}$)]")
    ax.set_title(f"EXP-W2-01: Planck vs UV Catastrophe\n($b={w1['measured_value']:.3f}$ mm$\\cdot$K)", fontsize=9.8)
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    # Panel B: EXP-W2-02 Shot Noise (2eI) + Johnson-Nyquist (4kBT/Rf)
    ax = fig.add_subplot(gs[0, 2:4])
    w2 = exps["EXP-W2-02"]
    d2 = w2["details"]
    I_mA = np.array(d2["I_dc_mA"])
    ax.errorbar(I_mA, d2["S_I_295K_pA2Hz"], yerr=d2["S_I_295K_err_pA2Hz"], fmt="o", ms=4.5, capsize=2.5,
                color="#d95f02", label="295.0 K PSD (shot + Johnson)")
    ax.errorbar(I_mA, d2["S_I_77K_pA2Hz"], yerr=d2["S_I_77K_err_pA2Hz"], fmt="s", ms=4.5, capsize=2.5,
                color="#1f4e79", label="77.36 K PSD (shot + Johnson)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("DC photocurrent $I_{\\mathrm{dc}}$ [mA]")
    ax.set_ylabel("Current noise PSD $S_I$ [$\\mathrm{pA}^2/\\mathrm{Hz}$]")
    ax.set_title(f"EXP-W2-02: Shot + Johnson GLS\n($e={w2['measured_value']:.3f}\\times 10^{{-19}}$ C)", fontsize=9.8)
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)

    # Panel C: EXP-W2-04 Heralded SPDC g^(2)(0) vs Laser Control
    ax = fig.add_subplot(gs[0, 4:6])
    w4 = exps["EXP-W2-04"]
    d4 = w4["details"]
    labels = ["Heralded SPDC\n$g^{(2)}_H(0)$", "Attenuated Laser\n$g^{(2)}_{\\mathrm{coh}}(0)$"]
    vals = [w4["measured_value"], d4["laser_g2_0"]]
    errs = [w4["measured_uncertainty"], d4["laser_g2_err"]]
    bars = ax.bar([0, 1], vals, yerr=errs, width=0.48, capsize=5,
                  color=["#1b9e77", "#7570b3"], edgecolor="black", alpha=0.88)
    ax.axhline(1.0, color="#b2182b", lw=1.8, ls="--", label="Classical Cauchy-Schwarz $g^{(2)}(0) \\geq 1$")
    ax.axhline(0.10, color="#d95f02", lw=1.2, ls=":", label="Quantum threshold $g^{(2)} < 0.10$")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels)
    ax.set_ylim(0.0, 1.32)
    ax.set_ylabel("Second-order coherence $g^{(2)}(0)$")
    ax.set_title(f"EXP-W2-04: Heralded Antibunching\n(${d4['classical_violation_sigma']:.0f}\\sigma$ below $g^{{(2)}}=1$)", fontsize=9.8)
    ax.text(bars[0].get_x() + bars[0].get_width() / 2.0, vals[0] + 0.12, f"{vals[0]:.4f}",
            ha="center", fontsize=8.5, fontweight="bold")
    ax.text(bars[1].get_x() + bars[1].get_width() / 2.0, vals[1] - 0.18, f"{vals[1]:.4f}",
            ha="center", fontsize=8.5, fontweight="bold", color="white")
    ax.legend(loc="upper left", fontsize=7.3, framealpha=0.92)

    # Panel D: EXP-W2-05 Aharonov-Bohm Interferometry (Phi_0 = h/e)
    ax = fig.add_subplot(gs[1, 0:3])
    w5 = exps["EXP-W2-05"]
    d5 = w5["details"]
    ax.plot(d5["flux_over_Phi0"], d5["p_pred"], color="#1f4e79", lw=1.8, label=f"AB phase $\\Phi_0={w5['measured_value']:.3f}$ fWb")
    ax.errorbar(d5["flux_over_Phi0"], d5["p_meas"], yerr=d5["sigma_p"], fmt="o", ms=4.2, capsize=2.2, color="#1f4e79")
    ax.axhline(0.5, color="gray", lw=1.3, ls="--", label="Classical $B_{\\mathrm{path}}=0$ zero-shift")
    ax.set_xlabel("Enclosed flux $\\Phi_B / \\Phi_0$ ($\\Phi_0 = h/e$)")
    ax.set_ylabel("Transmission probability $P(\\Phi_B)$")
    ax.set_title(f"EXP-W2-05: Aharonov-Bohm Interferometry ($\\chi^2/\\mathrm{{dof}}={w5['chi2_per_dof']:.2f}$)")
    ax.set_ylim(0.05, 1.05)
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    # Panel E: EXP-W2-06 3-Cloud GGN Nulling
    ax = fig.add_subplot(gs[1, 3:6])
    w6 = exps["EXP-W2-06"]
    d6 = w6["details"]
    f6 = np.array(d6["freqs_Hz"])
    ax.loglog(f6, d6["psd_2cloud"], color="#d95f02", lw=1.6, label="2-cloud gradiometer ($\\phi_C - \\phi_A$)")
    ax.loglog(f6, d6["psd_3cloud"], color="#1b9e77", lw=1.8, label="3-cloud ($\\phi_C - 2\\phi_B + \\phi_A$)")
    ax.set_xlabel("Frequency $f$ [Hz]")
    ax.set_ylabel("GGN residual power [arb. units]")
    ax.set_title(f"EXP-W2-06: 3-Cloud GGN Nulling ({w6['measured_value']:.0f}$\\times$ PSD suppression)")
    ax.legend(loc="lower left", fontsize=8.0, framealpha=0.92)

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_all_figures() -> List[Path]:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    real_data, exp_data = _load_or_run_results()
    paths = [
        FIGURES_DIR / "fig1_real_data_eotwash_and_cosmology.png",
        FIGURES_DIR / "fig2_classical_catastrophe_and_casimir.png",
        FIGURES_DIR / "fig3_quantum_correspondence_and_bell.png",
        FIGURES_DIR / "fig4_statmech_relativity_and_wekk_protocols.png",
        FIGURES_DIR / "fig5_wave2_quantum_classical_boundaries.png",
    ]
    make_fig1_real_data(real_data, paths[0])
    make_fig2_classical_and_casimir(exp_data, paths[1])
    make_fig3_quantum(exp_data, paths[2])
    make_fig4_statmech_gr_and_protocols(exp_data, paths[3])
    make_fig5_wave2(exp_data, paths[4])
    return paths


def main() -> None:
    paths = generate_all_figures()
    for p in paths:
        print(f"Generated {p} ({p.stat().st_size:,} B)")


if __name__ == "__main__":
    main()
