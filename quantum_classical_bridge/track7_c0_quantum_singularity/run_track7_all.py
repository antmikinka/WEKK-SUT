"""Track 7 Master Runner: Generates `results_track7.json` and 4 300-DPI PNG figures.

Covers:
  - B7.1: 5D C^0 Inextendability vs. Quantum Horowitz-Marolf Essential Self-Adjointness
  - B7.2: Classical Nonlinear-Elasticity Ball Cavitation & 3D Euler Vortex-Sheet Piola Isomorphism
  - B7.3: Unitary Crank-Nicolson / Spectral Wavepacket Evolution vs. Classical Geodesic Focusing
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b71_sympy_horowitz_marolf import reflection_amplitude, run_b71
from b72_elasticity_vortex_piola import run_b72
from b73_wavepacket_geodesic_numerics import (
    compute_bessel_modes,
    make_initial_wavepacket,
    propagate_fd_crank_nicolson,
    propagate_relativistic_kg_spectral,
    propagate_spectral_crank_nicolson,
    run_b73,
)

TRACK_DIR = Path(__file__).resolve().parent
FIG_DIR = TRACK_DIR / "figures"
RESULTS_PATH = TRACK_DIR / "results_track7.json"

WEKK_BLUE = "#124E78"
WEKK_RED = "#A63446"
WEKK_GREEN = "#2B6E46"
WEKK_GOLD = "#B07D2B"
WEKK_GRAY = "#4A5568"

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def make_fig1_hm_phase_diagram(b71_res: Dict[str, Any]) -> Path:
    """Figure 1: (a) (kappa, xi) Horowitz-Marolf phase diagram; (b) nu(kappa) & S-matrix phase."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    kap = np.linspace(0.30, 3.96, 500)
    xi_lp = 3.0 * (1.0 - kap) / (4.0 * (4.0 - kap))
    xi_st = 3.0 / (4.0 * (4.0 - kap))

    # Regions in (kappa, xi)
    ax1.fill_between(kap, -1.2, xi_lp, color=WEKK_GREEN, alpha=0.14, label=r"Limit-Point ($\nu \geq 1$: Quantum-Regular)")
    ax1.fill_between(kap, xi_lp, xi_st, color=WEKK_GOLD, alpha=0.18, label=r"Limit-Circle ($0 \leq \nu < 1$: $\theta_{\mathrm{SA}}$ Ambiguity)")
    ax1.fill_between(kap, xi_st, 1.0, color=WEKK_RED, alpha=0.13, label=r"Unstable ($\nu^2 < 0$: Unbounded Below)")

    ax1.plot(kap, xi_lp, color=WEKK_BLUE, lw=2.0, label=r"$\xi_{\mathrm{LP}}(\kappa)=\frac{3(1-\kappa)}{4(4-\kappa)}$")
    ax1.plot(kap, xi_st, color=WEKK_RED, lw=1.8, ls="--", label=r"$\xi_{\mathrm{stab}}(\kappa)=\frac{3}{4(4-\kappa)}$")
    ax1.axhline(0.0, color="black", lw=0.9, ls=":")
    ax1.axhline(3.0 / 16.0, color=WEKK_GRAY, lw=1.1, ls="-.")
    ax1.text(2.45, 0.225, r"5D Conformal $\xi_c = 3/16$ ($\nu=1/2$)", fontsize=7.5, color=WEKK_GRAY)

    # Regime III shading/lines
    ax1.axvline(25.0 / 16.0, color=WEKK_BLUE, lw=1.2, ls="--")
    ax1.axvline(4.0, color="black", lw=1.5, ls="-")
    ax1.axvspan(25.0 / 16.0, 4.0, ymin=0.0, ymax=1.0, color=WEKK_BLUE, alpha=0.04)
    ax1.text(3.32, -1.06, "Regime III\n($C^0$-Inextendable)", fontsize=7.6, color=WEKK_BLUE, ha="center")
    ax1.text(0.88, -1.06, "Regime I/II", fontsize=7.8, color=WEKK_GRAY, ha="center")
    ax1.scatter([1.0, 2.25, 2.25], [0.0, 0.0, -0.8], color=[WEKK_BLUE, WEKK_GOLD, WEKK_GREEN], s=36, zorder=5, edgecolor="black", lw=0.6)
    ax1.annotate(r"$\kappa=1, \xi=0$ ($\nu=1$)", xy=(1.0, 0.0), xytext=(0.45, -0.34),
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="black"), fontsize=7.3)
    ax1.annotate(r"Bench: $\kappa=2.25, \xi=0$", xy=(2.25, 0.0), xytext=(2.45, 0.06),
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="black"), fontsize=7.3)
    ax1.annotate(r"$\xi=-0.8$ ($\nu=1.13$)", xy=(2.25, -0.8), xytext=(0.68, -0.78),
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="black"), fontsize=7.3)

    ax1.set_xlim(0.25, 4.12)
    ax1.set_ylim(-1.2, 0.95)
    ax1.set_xlabel(r"Brans-Dicke Coupling Parameter $\kappa = 4 + 3\omega$")
    ax1.set_ylabel(r"Curvature Coupling $\xi$")
    ax1.set_title(r"(a) Classical $C^0$ vs. Quantum Horowitz-Marolf Phase Diagram")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)

    # Panel (b): Minimal-coupling nu(kappa), graviton/radion lines, and S-matrix phase vs theta_SA
    kap_full = np.linspace(0.26, 4.0, 400)
    nu_min = 1.0 / np.sqrt(kap_full)
    ax2.plot(kap_full, nu_min, color=WEKK_BLUE, lw=2.2, label=r"Minimal KG $\nu_{\min}(\kappa)=1/\sqrt{\kappa}$")
    ax2.axhline(1.0, color=WEKK_GREEN, lw=1.4, ls="--", label=r"Weyl LP/LC & Radion ($\nu_{\mathrm{rad}}=1$)")
    ax2.axhline(0.5, color=WEKK_GRAY, lw=1.1, ls=":", label=r"Conformal / $\kappa=4$ Turn-Off ($\nu=1/2$)")
    ax2.axhline(0.0, color=WEKK_RED, lw=1.3, ls="-.", label=r"Spin-2 Graviton ($\nu_{\mathrm{grav}}=0$)")
    ax2.axvline(25.0 / 16.0, color=WEKK_BLUE, lw=1.1, ls="--", alpha=0.7)
    ax2.fill_between(kap_full, 0.0, 1.0, color=WEKK_GOLD, alpha=0.10)
    ax2.fill_between(kap_full, 1.0, 2.1, color=WEKK_GREEN, alpha=0.08)
    ax2.scatter([1.0, 2.25, 4.0], [1.0, 2.0 / 3.0, 0.5], color=[WEKK_GREEN, WEKK_GOLD, "black"], s=38, zorder=5)
    ax2.text(3.92, 0.56, r"$\kappa=4$ ($k=0$)", fontsize=7.5, ha="right")

    # Inset showing S-matrix phase arg(R) vs theta_SA at kappa=2.25 (nu=2/3)
    ax_in = ax2.inset_axes([0.48, 0.50, 0.48, 0.44])
    th_grid = np.linspace(0.0, math.pi * 0.96, 120)
    arg_r = [float(np.angle(reflection_amplitude(3.0, 2.0 / 3.0, float(th)))) for th in th_grid]
    ax_in.plot(th_grid / math.pi, np.unwrap(arg_r), color=WEKK_RED, lw=1.7)
    ax_in.set_title(r"$\kappa=2.25$ ($\nu=2/3$) S-Matrix Phase", fontsize=7.2, pad=3)
    ax_in.set_xlabel(r"$\theta_{\mathrm{SA}} / \pi$", fontsize=7.0)
    ax_in.set_ylabel(r"$\arg\mathcal{R}$ (rad)", fontsize=7.0)
    ax_in.tick_params(labelsize=6.5)

    ax2.set_xlim(0.25, 4.1)
    ax2.set_ylim(-0.08, 2.05)
    ax2.set_xlabel(r"Coupling Parameter $\kappa$")
    ax2.set_ylabel(r"Bessel Order $\nu = \sqrt{c + 1/4}$")
    ax2.set_title(r"(b) Bessel Order $\nu(\kappa)$ & Limit-Circle Phase Ambiguity")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.0)

    fig.tight_layout()
    out_path = FIG_DIR / "fig1_hm_phase_diagram_kappa_xi.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def make_fig2_elasticity_euler_piola(b72_res: Dict[str, Any]) -> Path:
    """Figure 2: (a) Sobolev-Piola & Ball cavitation vs D; (b) Folded sheet & Onsager 1/3."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Panel (a): q_crit(D) = D^2/(D+1) vs cavitation cutoff q=D, plus neo-Hookean P_crit/mu
    Ds = np.linspace(2.0, 5.2, 200)
    ax1.plot(Ds, Ds**2 / (Ds + 1.0), color=WEKK_BLUE, lw=2.2, label=r"Sobolev-Piola $q_{\mathrm{crit}}(D)=D^2/(D+1)$")
    ax1.plot(Ds, Ds, color=WEKK_RED, lw=1.9, ls="--", label=r"Ball Cavitation Cutoff $q = D$")
    ax1.fill_between(Ds, Ds**2 / (Ds + 1.0), Ds, color=WEKK_GOLD, alpha=0.16, label=r"Cavitation Window $q_{\mathrm{crit}} \leq q < D$")

    for dim, q_c, lbl, x_off, y_off in [
        (3, 2.25, "3D Elast.\n(9/4, 3)", 3.07, 2.52),
        (4, 3.2, "4D M1-II\n(16/5, 4)", 3.72, 4.28),
    ]:
        ax1.scatter([dim, dim], [q_c, dim], color=[WEKK_BLUE, WEKK_RED], s=42, zorder=5)
        ax1.plot([dim, dim], [q_c, dim], color="black", lw=1.0, ls=":")
        ax1.text(x_off, y_off, lbl, fontsize=7.5)

    # Inset: D=3, 4, 5 neo-Hookean P_crit / mu
    ax_in = ax1.inset_axes([0.56, 0.07, 0.41, 0.30])
    nh = b72_res["numerical"]["neo_hookean_cavitation"]
    dims_nh = [item["D"] for item in nh]
    p_exact = [item["P_crit_exact_over_mu"] for item in nh]
    bars = ax_in.bar(dims_nh, p_exact, width=0.52, color=[WEKK_BLUE, WEKK_GREEN, WEKK_GRAY], alpha=0.88)
    for b_bar, pv in zip(bars, p_exact):
        ax_in.text(b_bar.get_x() + b_bar.get_width() / 2.0, pv + 0.08, f"{pv:.2f}", ha="center", fontsize=6.8)
    ax_in.set_xticks(dims_nh)
    ax_in.set_ylim(0, 3.0)
    ax_in.set_title(r"Neo-Hookean $P_{\mathrm{crit}}^{(D)}/\mu$", fontsize=7.1, pad=2)
    ax_in.tick_params(labelsize=6.8)

    ax1.set_xlim(2.0, 5.1)
    ax1.set_ylim(1.2, 5.4)
    ax1.set_xlabel(r"Spatial / Slice Dimension $D$")
    ax1.set_ylabel(r"Sobolev Integrability Exponent $q$")
    ax1.set_title(r"(a) Ball Cavitation vs. $D$-Dim Sobolev-Piola Threshold")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.3)

    # Panel (b): Onsager 1/3 vs k(kappa) < 1/3 and folded-sheet singular values / cofactor
    kap = np.linspace(0.64, 4.0, 400)
    p_k = (2.0 - np.sqrt(kap)) / (3.0 * np.sqrt(kap))
    k_k = p_k / (1.0 - p_k)
    alpha_eff = 2.0 / 3.0 - k_k

    ax2.plot(kap, k_k, color=WEKK_RED, lw=2.1, label=r"Adapted Exponent $k(\kappa)$")
    ax2.plot(kap, alpha_eff, color=WEKK_BLUE, lw=2.1, label=r"Onsager Map $\alpha_{\mathrm{eff}}(\kappa) = \frac{2}{3} - k(\kappa)$")
    ax2.axhline(1.0 / 3.0, color=WEKK_GREEN, lw=1.5, ls="--", label=r"Onsager / Codim-1 Threshold $1/3$")
    ax2.axvline(64.0 / 49.0, color=WEKK_GOLD, lw=1.3, ls=":", label=r"$\kappa = 64/49$ ($k=\alpha_{\mathrm{eff}}=1/3$)")
    ax2.axvline(25.0 / 16.0, color=WEKK_BLUE, lw=1.2, ls="-.")
    ax2.axvspan(25.0 / 16.0, 4.0, color=WEKK_BLUE, alpha=0.06)
    ax2.text(2.48, 0.67, r"Regime III: $\alpha_{\mathrm{eff}} > 1/3$ ($k < 1/4$)" "\n" r"Codim-1 Closed", fontsize=7.5, color=WEKK_BLUE, ha="center")

    # Inset: Folded-sheet singular values & cofactor blow-up vs t
    ax_in2 = ax2.inset_axes([0.50, 0.15, 0.46, 0.31])
    ts = np.logspace(-3, 0, 80)
    k_b = 0.125
    ax_in2.loglog(ts, ts ** (-(4 * k_b + 1)), color=WEKK_RED, lw=1.6, label=r"$\sigma_1=\|\mathrm{cof}\|$")
    ax_in2.loglog(ts, np.ones_like(ts), color=WEKK_GREEN, lw=1.4, ls="--", label=r"$\sigma_{2,3}=1$")
    ax_in2.loglog(ts, ts ** (4 * k_b + 1), color=WEKK_BLUE, lw=1.5, label=r"$\sigma_4$")
    ax_in2.set_title(r"Folded Sheet ($\kappa=2.25, k=1/8$)", fontsize=7.0, pad=2)
    ax_in2.tick_params(labelsize=6.5)
    ax_in2.legend(fontsize=6.0, frameon=True, framealpha=0.85, loc="lower left")

    ax2.set_xlim(0.60, 4.05)
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_xlabel(r"Coupling Parameter $\kappa$")
    ax2.set_ylabel(r"Scaling Exponent ($k$ or $\alpha_{\mathrm{eff}}$)")
    ax2.set_title(r"(b) Euler Onsager $1/3$ vs. 5D Codim-1 & Folded-Sheet Scaling")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.0)

    fig.tight_layout()
    out_path = FIG_DIR / "fig2_ball_cavitation_euler_piola.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def make_fig3_wavepacket_lp_vs_lc() -> Path:
    """Figure 3: Unitary Crank-Nicolson wavepacket bounce in LP vs LC vs kappa=4 control."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    L = 30.0
    z_grid = np.linspace(0.005, L, 3000)
    z0, sigma0, k0 = 12.0, 1.2, 3.0
    psi0 = make_initial_wavepacket(z_grid, z0=z0, sigma0=sigma0, k0=k0)
    dtau, n_steps = 0.005, 800

    # Panel (a): Probability density |psi(z, tau_final)|^2 after bounce vs kappa=4 smooth control
    # 1) Limit-point nu = 1.1287 (kappa=2.25, xi=-0.8)
    nu_lp = math.sqrt((3.0 + 4.0 * 1.75 * 0.8) / 6.75)
    _, E_lp, Phi_lp = compute_bessel_modes(nu_lp, 0.0, L=L, n_modes=180, z_grid=z_grid)
    res_lp = propagate_spectral_crank_nicolson(E_lp, Phi_lp, z_grid, psi0, dtau=dtau, n_steps=n_steps)

    # 2) Limit-circle nu = 2/3 (kappa=2.25, xi=0), theta_SA = 0 and pi/3
    nu_lc = 2.0 / 3.0
    _, E_lc0, Phi_lc0 = compute_bessel_modes(nu_lc, 0.0, L=L, n_modes=180, z_grid=z_grid)
    res_lc0 = propagate_spectral_crank_nicolson(E_lc0, Phi_lc0, z_grid, psi0, dtau=dtau, n_steps=n_steps)

    _, E_lc3, Phi_lc3 = compute_bessel_modes(nu_lc, math.pi / 3.0, L=L, n_modes=180, z_grid=z_grid)
    res_lc3 = propagate_spectral_crank_nicolson(E_lc3, Phi_lc3, z_grid, psi0, dtau=dtau, n_steps=n_steps)

    # 3) kappa = 4 smooth control on z in [-L, L]
    z_ext = np.linspace(-L, L, 6001)
    psi0_ext = make_initial_wavepacket(z_ext, z0=z0, sigma0=sigma0, k0=k0)
    res_k4 = propagate_fd_crank_nicolson(z_ext, np.zeros_like(z_ext), psi0_ext, dtau=dtau, n_steps=n_steps)

    ax1.plot(z_grid, np.abs(psi0) ** 2, color=WEKK_GRAY, lw=1.2, ls=":", label=r"Initial ($\tau=0$)")
    ax1.plot(z_grid, np.abs(res_lp["psi_final"]) ** 2, color=WEKK_GREEN, lw=2.0, label=r"Limit-Point ($\nu=1.13, \tau=4$)")
    ax1.plot(z_grid, np.abs(res_lc0["psi_final"]) ** 2, color=WEKK_BLUE, lw=1.7, ls="--", label=r"Limit-Circle ($\nu=2/3, \theta_{\mathrm{SA}}=0$)")
    ax1.plot(z_ext, np.abs(res_k4["psi_final"]) ** 2, color=WEKK_RED, lw=1.9, label=r"$\kappa=4$ Smooth ($z<0$ transmitted)")
    ax1.axvline(0.0, color="black", lw=1.2, ls="-.")
    ax1.set_xlim(-22.0, 22.0)
    ax1.set_ylim(-0.01, 0.38)
    ax1.set_xlabel(r"Conformal Coordinate $z$")
    ax1.set_ylabel(r"Probability Density $|\psi(z,\tau)|^2$")
    ax1.set_title(r"(a) Unitary Crank-Nicolson Bounce vs. $\kappa=4$ Transmission")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)

    # Panel (b): Reflected Re(psi) detail showing theta_SA-dependent phase shift + phase curve
    mask_zoom = (z_grid >= 7.5) & (z_grid <= 16.5)
    ax2.plot(z_grid[mask_zoom], np.real(res_lc0["psi_final"])[mask_zoom], color=WEKK_BLUE, lw=1.9,
             label=r"$\theta_{\mathrm{SA}} = 0$ (Friedrichs)")
    ax2.plot(z_grid[mask_zoom], np.real(res_lc3["psi_final"])[mask_zoom], color=WEKK_RED, lw=1.8, ls="--",
             label=r"$\theta_{\mathrm{SA}} = \pi/3$")
    ax2.set_xlim(7.5, 16.5)
    ax2.set_ylim(-0.92, 0.56)
    ax2.set_xlabel(r"Conformal Coordinate $z$ (Post-Bounce $\tau=4.0$)")
    ax2.set_ylabel(r"$\operatorname{Re}\,\psi(z,\tau=4)$")
    ax2.set_title(r"(b) Limit-Circle $\theta_{\mathrm{SA}}$-Dependent Reflection Phase ($\kappa=2.25$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Inset: wavepacket overlap phase shift vs analytic S-matrix phase (continuous branch [0, 2pi))
    ax_in = ax2.inset_axes([0.12, 0.09, 0.44, 0.28])
    thetas = [0.0, math.pi / 6.0, math.pi / 4.0, math.pi / 3.0, 5.0 * math.pi / 12.0]
    num_phases = []
    for th in thetas:
        _, E_t, Phi_t = compute_bessel_modes(nu_lc, th, L=L, n_modes=180, z_grid=z_grid)
        r_t = propagate_spectral_crank_nicolson(E_t, Phi_t, z_grid, psi0, dtau=dtau, n_steps=n_steps)
        ov = complex(np.trapezoid(np.conj(res_lc0["psi_final"]) * r_t["psi_final"], z_grid))
        ang = float(np.angle(ov))
        if ang < -0.5:
            ang += 2.0 * math.pi
        num_phases.append(ang)
    th_dense = np.linspace(0.0, 5.0 * math.pi / 12.0, 80)
    ana_dense = np.unwrap([
        float(np.angle(reflection_amplitude(k0, nu_lc, float(th)) / reflection_amplitude(k0, nu_lc, 0.0)))
        for th in th_dense
    ])
    ax_in.plot(th_dense / math.pi, ana_dense, color=WEKK_GRAY, lw=1.4, label="Exact S-matrix")
    ax_in.scatter([t / math.pi for t in thetas], num_phases, color=WEKK_RED, s=22, zorder=5, label="CN Wavepacket")
    ax_in.set_xlabel(r"$\theta_{\mathrm{SA}}/\pi$", fontsize=6.8, labelpad=1)
    ax_in.set_ylabel(r"$\Delta\phi_{\mathrm{refl}}$ (rad)", fontsize=6.8, labelpad=1)
    ax_in.tick_params(labelsize=6.3)
    ax_in.legend(fontsize=6.0, frameon=False, loc="lower right")

    fig.tight_layout()
    out_path = FIG_DIR / "fig3_wavepacket_limit_point_vs_circle.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def make_fig4_kg_vs_geodesic() -> Path:
    """Figure 4: (a) Relativistic KG unitary bounce vs classical null geodesic; (b) affine collapse & norm."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    L = 30.0
    z_grid = np.linspace(0.005, L, 3000)
    z0, sigma0, k0 = 12.0, 1.2, 3.0
    psi0 = make_initial_wavepacket(z_grid, z0=z0, sigma0=sigma0, k0=k0)

    nu_lc = 2.0 / 3.0
    k_n, _, Phi = compute_bessel_modes(nu_lc, 0.0, L=L, n_modes=180, z_grid=z_grid)
    kg_res = propagate_relativistic_kg_spectral(k_n, Phi, z_grid, psi0, T_max=24.0, n_times=121)

    T_grid = kg_res["T_grid"]
    dens = kg_res["density"]
    mask_z = z_grid <= 20.0
    im = ax1.pcolormesh(
        T_grid,
        z_grid[mask_z],
        dens[:, mask_z].T,
        shading="auto",
        cmap="Blues",
        vmax=float(np.max(dens)) * 0.85,
    )
    fig.colorbar(im, ax=ax1, label=r"$|\psi_{\mathrm{KG}}(z, T)|^2$", pad=0.02)

    # Overlay quantum expectation <z>(T) vs classical ingoing geodesic z_null = z0 - T
    ax1.plot(T_grid, kg_res["mean_z"], color=WEKK_GOLD, lw=2.0, label=r"Quantum KG $\langle z\rangle(T)$")
    T_in = T_grid[T_grid <= z0]
    ax1.plot(T_in, z0 - T_in, color=WEKK_RED, lw=2.0, ls="--", label=r"Classical Geodesic $z_0 - T$ (Terminates)")
    ax1.scatter([z0], [0.0], color=WEKK_RED, s=55, marker="X", zorder=6, label=r"Classical $C^0$ Wall ($T_{\mathrm{hit}}=12$)")

    ax1.set_xlim(0.0, 24.0)
    ax1.set_ylim(0.0, 20.0)
    ax1.set_xlabel(r"Static Coordinate Time $T$")
    ax1.set_ylabel(r"Conformal Bulk Coordinate $z$")
    ax1.set_title(r"(a) Relativistic KG Unitary Bounce vs. Classical Geodesic Termination")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)

    # Panel (b): Classical affine parameter & proper distance collapse vs quantum unitarity
    p_b = 1.0 / 9.0
    alpha0_b = -1.0 / 8.0
    T_in_fine = np.linspace(0.0, z0, 400)
    z_cl = np.maximum(0.0, z0 - T_in_fine)
    lam_ratio = (z_cl / z0) ** (1.0 - 2.0 * p_b)
    u_ratio = (z_cl / z0) ** (1.0 / (1.0 - alpha0_b))

    ax2.plot(T_in_fine, z_cl / z0, color=WEKK_GRAY, lw=1.6, ls=":", label=r"Conformal $z(T)/z_0$")
    ax2.plot(T_in_fine, lam_ratio, color=WEKK_RED, lw=2.1, label=r"Null Affine $\lambda(T)/\lambda_0 = (z/z_0)^{1-2p}$")
    ax2.plot(T_in_fine, u_ratio, color=WEKK_BLUE, lw=1.9, ls="--", label=r"Proper Dist. $u(T)/u_0 = (z/z_0)^{1/(1+k)}$")
    # Smooth kappa=4 geodesic continuation past T=12
    T_k4 = np.linspace(0.0, 24.0, 400)
    ax2.plot(T_k4, (z0 - T_k4) / z0, color=WEKK_GREEN, lw=1.7, ls="-.", label=r"$\kappa=4$ Smooth Analytic Geodesic")
    ax2.axhline(0.0, color="black", lw=0.9)
    ax2.axvline(z0, color=WEKK_RED, lw=1.1, ls=":")
    ax2.text(12.4, 0.55, r"Regime III ($\kappa=2.25$):" "\n" r"Finite $\lambda_{\mathrm{hit}}$ & $C^0$ Wall", fontsize=7.6, color=WEKK_RED)

    ax2.set_xlim(0.0, 24.0)
    ax2.set_ylim(-1.05, 1.08)
    ax2.set_xlabel(r"Static Coordinate Time $T$")
    ax2.set_ylabel(r"Normalized Trajectory / Affine Parameter")
    ax2.set_title(r"(b) Finite-Affine Classical Focusing vs. $\kappa=4$ Continuation")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.1)

    fig.tight_layout()
    out_path = FIG_DIR / "fig4_quantum_bounce_vs_classical_geodesic.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    b71_res = run_b71()
    b72_res = run_b72()
    b73_res = run_b73()

    fig1 = make_fig1_hm_phase_diagram(b71_res)
    fig2 = make_fig2_elasticity_euler_piola(b72_res)
    fig3 = make_fig3_wavepacket_lp_vs_lc()
    fig4 = make_fig4_kg_vs_geodesic()

    results = {
        "track": "Track 7 (C^0 Geometry <-> Quantum Singularity, Elasticity Cavitation & Euler Vortex Sheets)",
        "b71_horowitz_marolf": b71_res,
        "b72_elasticity_vortex_piola": b72_res,
        "b73_wavepacket_geodesic": b73_res,
        "figures": [
            str(fig1.relative_to(TRACK_DIR)),
            str(fig2.relative_to(TRACK_DIR)),
            str(fig3.relative_to(TRACK_DIR)),
            str(fig4.relative_to(TRACK_DIR)),
        ],
        "summary_checks": {
            "total_sympy_zero_residual_proofs": (
                b71_res["symbolic"]["sympy_checks_passed"]
                + b72_res["symbolic"]["sympy_checks_passed"]
            ),
            "all_sympy_zero_residual": bool(
                b71_res["symbolic"]["all_zero_residual"]
                and b72_res["symbolic"]["all_zero_residual"]
            ),
            "max_smatrix_unitarity_err": b71_res["numerical"]["smatrix_bench"]["max_unitarity_err"],
            "kappa4_smooth_transmission": b73_res["kappa4_analytic_control"]["transmission_prob_z_lt_0"],
        },
    }

    RESULTS_PATH.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Wrote {RESULTS_PATH}")
    print("Total SymPy zero-residual proofs:", results["summary_checks"]["total_sympy_zero_residual_proofs"])
    print("Figures:", results["figures"])


if __name__ == "__main__":
    main()
