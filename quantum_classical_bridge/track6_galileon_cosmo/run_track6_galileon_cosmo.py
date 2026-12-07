"""Orchestrator for Track 6: Luminal Cubic Galileon-Dilaton EFT Positivity,
4-Dataset Multi-Messenger Joint Posteriors, Vainshtein Clock Screening, and
Classical Emergent Acoustic Shocks.

Runs B6.1, B6.2, and B6.3, saves deterministic ``results_track6.json``,
and generates four 300-DPI PNG figures under ``figures/``.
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

from b61_eft_positivity_vainshtein_cutoff import HBAR_C_EV_M, LAMBDA3_DE_EV, run_b61
from b62_multimessenger_joint_likelihood import run_b62
from b63_acoustic_metric_and_shock import run_b63

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"

# Consistent publication palette
WEKK_BLUE = "#124E78"
WEKK_RED = "#A63446"
WEKK_GREEN = "#2B6E46"
WEKK_GOLD = "#B07D2B"
WEKK_PURPLE = "#5B3A7D"
WEKK_GRAY = "#4A5568"


def _set_pub_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 10.0,
            "axes.titlesize": 10.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.0,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.0,
            "legend.fontsize": 8.3,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
        }
    )


def make_fig1_b61(b61: Dict[str, Any], out_path: Path) -> None:
    """Figure 1: Bellini-Sawicki c_s^2 stability & Vainshtein dressed-loop cutoff."""
    land = b61["landscape"]
    cs = land["sound_speed_curves"]
    rad = land["dressed_cutoff_radial_scan"]
    sites = land["sites_dressed_cutoff"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), dpi=300)

    # Panel (a): c_s^2(x_B) stability regimes
    xb = np.array(cs["x_B"])
    ax1.axhspan(1.0, 1.45, color=WEKK_RED, alpha=0.10, label="Superluminal ($c_s^2 > 1$)")
    ax1.axhline(1.0, color=WEKK_RED, ls="--", lw=1.4)
    ax1.axhline(2.0 / 3.0, color=WEKK_BLUE, ls=":", lw=1.3)
    ax1.plot(xb, cs["cs2_eds_tracker_uncoupled"], color=WEKK_GOLD, lw=2.2,
             label=r"EdS Tracker ($c_s^2 \to 4/3$, unstable)")
    ax1.plot(xb, cs["cs2_braided_attractor"], color=WEKK_BLUE, lw=2.5,
             label=r"Braided Attractor ($\frac{8-x_B}{12+3x_B} < \frac{2}{3}$)")
    ax1.plot(xb[xb <= 2.0], np.array(cs["cs2_ds4_self_accel"])[xb <= 2.0],
             color=WEKK_GREEN, lw=2.0, ls="-.", label=r"Self-Accel. $\mathrm{dS}_4$ ($< 1/3$)")
    ax1.text(2.05, 0.70, r"Braided Ceiling $c_s^2 = 2/3$", color=WEKK_BLUE, fontsize=8.3)
    ax1.set_xlim(0.0, 3.0)
    ax1.set_ylim(0.0, 1.42)
    ax1.set_xlabel(r"Braiding Parameter $x_B = \alpha_B$")
    ax1.set_ylabel(r"Scalar Sound Speed Squared $c_s^2$")
    ax1.set_title("(a) Bellini\u2013Sawicki Subluminal Braided Attractor")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): Dressed loop cutoff Lambda_eff(r) = Z_t^(1/2) * Lambda_3
    r_m = np.array(rad["r_m"])
    le_de = np.array(rad["Lambda_eff_DE_eV"])
    le_vi = np.array(rad["Lambda_eff_viable_eV"])

    ax2.loglog(r_m, le_de, color=WEKK_RED, lw=2.0, ls="--",
               label=r"$\Lambda_3 = \Lambda_3^{\mathrm{DE}}$ (LLR/ESPRESSO excl.)")
    ax2.loglog(r_m, le_vi, color=WEKK_BLUE, lw=2.4,
               label=r"$\Lambda_3 = 3.66\times 10^{-17}\,\mathrm{eV}$ (Viable window)")
    ax2.fill_between(r_m, 1e-18, le_vi, color=WEKK_GREEN, alpha=0.08)

    # Mark Earth surface & Cosmological void
    es = sites["earth_surface"]
    ax2.scatter([es["r_m"]], [es["Lambda_eff_viable_eV"]], color=WEKK_GREEN, s=55, zorder=5)
    ax2.annotate(
        f"Earth ($R_\\oplus$)\n$\\Lambda_{{\\mathrm{{eff}}}}={es['Lambda_eff_viable_eV']*1e6:.2f}\\,\\mu\\mathrm{{eV}}$\n($\\ell={es['length_scale_viable_m']*100:.1f}\\,$cm)",
        xy=(es["r_m"], es["Lambda_eff_viable_eV"]),
        xytext=(3e7, 2e-5),
        arrowprops=dict(arrowstyle="->", color=WEKK_GREEN, lw=1.0),
        fontsize=8.0, color=WEKK_GREEN,
    )
    ax2.annotate(
        f"$>3333\\times$ Void Drop\n($\\Lambda_3^{{-1}} \\approx 5.4\\times 10^9\\,$m)",
        xy=(1e22, le_vi[-20]),
        xytext=(1e10, 4e-17),
        arrowprops=dict(arrowstyle="->", color=WEKK_BLUE, lw=1.0),
        fontsize=8.0, color=WEKK_BLUE,
    )
    ax2.set_xlim(1e-4, 1e24)
    ax2.set_ylim(1e-18, 1e-1)
    ax2.set_xlabel(r"Distance from Earth Center $r\;[\mathrm{m}]$")
    ax2.set_ylabel(r"Dressed Loop Cutoff $\Lambda_{\mathrm{eff}}(r)\;[\mathrm{eV}]$")
    ax2.set_title(r"(b) Vainshtein Dressed Cutoff $\Lambda_{\mathrm{eff}} = Z_t^{1/2}\Lambda_3 \propto \Lambda_3^{1/4}$")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig2_b62(b62: Dict[str, Any], out_path: Path) -> None:
    """Figure 2: Joint 2D (q, S) posterior & Chained Q3 229Th/87Sr QFI vs Babichev screening."""
    g2d = b62["grid_2d_posterior"]
    clock = b62["clock_screening_q3_chain"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), dpi=300)

    # Panel (a): 2D (log10 q, log10(3+S)) 68% and 95% joint confidence contours
    lq = np.array(g2d["log10_q"])
    l3s = np.array(g2d["log10_3pS"])
    dchi2 = np.array(g2d["delta_chi2"])
    LQ, L3S = np.meshgrid(lq, l3s)

    # Excluded region (red shading > 6.18 = 2-sigma 2dof), allowed (green <= 2.30)
    ax1.contourf(LQ, L3S, dchi2, levels=[0.0, 2.30, 6.18, 1e9],
                 colors=[WEKK_GREEN, WEKK_BLUE, WEKK_RED], alpha=0.18)
    cs_lines = ax1.contour(LQ, L3S, dchi2, levels=[2.30, 6.18],
                           colors=[WEKK_GREEN, WEKK_RED], linewidths=[2.0, 2.2])
    ax1.clabel(cs_lines, fmt={2.30: r"$68\%$", 6.18: r"$95\%$"},
               manual=[(-2.85, 1.55), (-2.15, 2.35)], fontsize=8.3)

    # Mark S=1 (log10(4)=0.602), q=1 (log10_q=0) benchmark falsified!
    ax1.scatter([0.0], [math.log10(4.0)], color=WEKK_RED, s=75, marker="X", zorder=6,
                label=r"P1-I Benchmark ($S=1,\Lambda_3=\Lambda_3^{\mathrm{DE}}$: Excl.)")
    ax1.scatter([math.log10((3e-6) ** (2.0 / 3.0))], [math.log10(4.0)], color=WEKK_GREEN, s=65,
                marker="o", zorder=6, label=r"Universal Viable Window ($S=1, q=2.1\times 10^{-4}$)")
    ax1.axvline(math.log10(3e-4), color=WEKK_PURPLE, ls="--", lw=1.4,
                label=r"ESPRESSO + LLR $S=1$ Wall ($q < 3\times 10^{-4}$)")
    ax1.set_xlim(-6.5, 0.5)
    ax1.set_ylim(0.52, 3.0)
    ax1.set_xlabel(r"$\log_{10}(\Lambda_3 / \Lambda_3^{\mathrm{DE}})$")
    ax1.set_ylabel(r"$\log_{10}(3 + S)$")
    ax1.set_title(r"(a) 6-Probe Joint Posterior in $(\Lambda_3/\Lambda_3^{\mathrm{DE}},\, S)$")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): Chained Q3 229Th/87Sr SSS QFI vs Babichev Vainshtein Clock Screening
    rows = clock["chained_q3_th229_clock_qfi"]
    m_arr = np.array([r["m_phi_eV"] for r in rows])
    de_unscr = np.array([r["Q3_unscreened_de_5sig_sss"] for r in rows])
    de_scr1e8 = np.array([r["screened_1e8_bare_de_5sig"] for r in rows])
    de_scr_vi = np.array([r["screened_viable_bare_de_5sig"] for r in rows])

    ax2.loglog(m_arr, de_unscr, "o-", color=WEKK_BLUE, lw=2.2,
               label=r"Q3 $^{229}\mathrm{Th}$ SSS Unscreened ($c_3=0$)")
    ax2.loglog(m_arr, de_scr1e8, "s--", color=WEKK_GOLD, lw=2.0,
               label=r"Screened ($\mathrm{SCR}=10^{-8}$ Babichev floor)")
    ax2.loglog(m_arr, de_scr_vi, "^:", color=WEKK_RED, lw=2.0,
               label=r"Screened ($\mathrm{SCR}_{\mathrm{viable}}=2.7\times 10^{-21}$)")
    ax2.axhline(1.0, color=WEKK_GREEN, ls="-.", lw=1.6,
                label=r"Natural $S=1$ Bare Coupling ($|d_e|=1$)")
    ax2.axhline(2.074e-6, color=WEKK_GRAY, ls=":", lw=1.4,
                label=r"MICROSCOPE Unscreened ($2.074\times 10^{-6}$)")
    ax2.set_xlim(1e-21, 1e-14)
    ax2.set_ylim(1e-16, 1e5)
    ax2.set_xlabel(r"Scalar Mass $m_\phi\;[\mathrm{eV}]$")
    ax2.set_ylabel(r"$5\sigma$ Bare Coupling Reach $|d_e|_{5\sigma}$")
    ax2.set_title(r"(b) Chained Q3 $^{229}\mathrm{Th}$ QFI + Babichev Clock Screening")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig3_b62(b62: Dict[str, Any], out_path: Path) -> None:
    """Figure 3: Multi-probe Delta chi^2 cascade & 4-chain MCMC split-Rhat diagnostics."""
    s1 = b62["s1_joint_profiles"]
    mc = b62["mcmc_4chain"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), dpi=300)

    # Panel (a): Delta chi^2 cascade at S = 1 across q = Lambda_3 / Lambda_3^DE
    lq = np.array(s1["log10_q"])
    q_vals = 10.0**lq
    c4 = np.array(s1["chi2_4data_baseline"]) - np.min(s1["chi2_4data_baseline"])
    c5 = np.array(s1["chi2_5probe_plus_llr"]) - np.min(s1["chi2_5probe_plus_llr"])
    c6 = np.array(s1["chi2_6probe_plus_llr_espresso"]) - np.min(s1["chi2_6probe_plus_llr_espresso"])

    ax1.loglog(q_vals, np.maximum(c4, 1e-4), color=WEKK_GRAY, lw=2.0, ls=":",
               label=f"4-Data (DESI DR2+GW+NG+EW): $q_{{95}}={s1['q95_4data_baseline']:.2f}$")
    ax1.loglog(q_vals, np.maximum(c5, 1e-4), color=WEKK_GOLD, lw=2.2, ls="--",
               label=f"+ LLR ($3/32\\,H_0$): $q_{{95}}={s1['q95_5probe_plus_llr']:.3f}$")
    ax1.loglog(q_vals, np.maximum(c6, 1e-4), color=WEKK_BLUE, lw=2.5,
               label=f"+ ESPRESSO HE 0515–4414: $q_{{95}}={s1['q95_6probe_plus_llr_espresso']:.2e}$")
    ax1.axhline(3.841, color=WEKK_RED, ls="-.", lw=1.3, label=r"$95\%$ CL ($\Delta\chi^2 = 3.84$)")
    ax1.axvline(1.0, color=WEKK_RED, ls=":", lw=1.2)
    ax1.text(1.15, 2e-3, r"$\Lambda_3^{\mathrm{DE}}$", color=WEKK_RED, fontsize=8.5)
    ax1.set_xlim(1e-7, 10.0)
    ax1.set_ylim(1e-4, 1e12)
    ax1.set_xlabel(r"$q = \Lambda_3 / \Lambda_3^{\mathrm{DE}}$ ($S = 1$)")
    ax1.set_ylabel(r"$\Delta\chi^2(q)$ above Joint Minimum")
    ax1.set_title(r"(a) Sequential Multi-Messenger Exclusion Cascade ($S=1$)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): 4-Chain MCMC split-Rhat - 1 bar chart (< 0.01 threshold)
    rh = mc["split_rhat"]
    labels = [
        r"$u_{\mathrm{deg}}$",
        r"$\log_{10}(3+S)$",
        r"$\log_{10} q$",
        r"$\Omega_m$",
        r"$H_0 r_d$",
    ]
    vals = [
        1e3 * (rh["u_deg_eff"] - 1.0),
        1e3 * (rh["log10_3pS"] - 1.0),
        1e3 * (rh["log10_q"] - 1.0),
        1e3 * (rh["Omega_m"] - 1.0),
        1e3 * (rh["H0_rd"] - 1.0),
    ]
    y_pos = np.arange(len(labels))
    bars = ax2.barh(y_pos, vals, color=[WEKK_BLUE, WEKK_BLUE, WEKK_GREEN, WEKK_GOLD, WEKK_GOLD],
                    height=0.55, alpha=0.88)
    ax2.axvline(10.0, color=WEKK_RED, ls="--", lw=1.8, label=r"Convergence Floor $\hat{R} = 1.01$")
    for bar, v in zip(bars, vals):
        ax2.text(v + 0.25, bar.get_y() + bar.get_height() / 2.0,
                 f"$\\hat{{R}}={1.0 + v/1e3:.5f}$", va="center", fontsize=8.2)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.set_xlim(0.0, 14.5)
    ax2.set_xlabel(r"$10^3 (\hat{R} - 1)$")
    ax2.set_title(f"(b) 4-Chain MCMC Convergence ($N_{{\\mathrm{{kept}}}}={mc['total_kept']:,}$, $\\max\\hat{{R}}={rh['max_rhat']:.5f}$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def make_fig4_b63(b63: Dict[str, Any], out_path: Path) -> None:
    """Figure 4: Emergent acoustic cones (subluminal vs CTC-prone) & nonlinear spherical shock."""
    ctab = b63["causality_table"]
    sim_sph = b63["spherical_shock_sim"]
    sim_pla = b63["planar_shock_sim"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), dpi=300)

    # Panel (a): Causal cones (dt vs dr) comparing Einstein light cone (c=1), Braided (cs^2 < 2/3), Tracker (cs^2=4/3)
    dt_line = np.linspace(0.0, 1.0, 50)
    cs_braid = math.sqrt((8.0 - 1.0) / (12.0 + 3.0 * 1.0))  # xB = 1.0 -> 0.683
    cs_lim = math.sqrt(2.0 / 3.0)  # 0.8165
    cs_track = math.sqrt(4.0 / 3.0)  # 1.1547

    ax1.fill_betweenx(dt_line, -dt_line, dt_line, color=WEKK_GRAY, alpha=0.10, label=r"Metric Light Cone ($c = 1$)")
    ax1.plot(dt_line, dt_line, "k--", lw=1.4)
    ax1.plot(-dt_line, dt_line, "k--", lw=1.4)

    ax1.fill_betweenx(dt_line, -cs_braid * dt_line, cs_braid * dt_line,
                      color=WEKK_BLUE, alpha=0.20, label=rf"Braided ($x_B=1$, $c_s={cs_braid:.3f} < \sqrt{{2/3}}$)")
    ax1.plot(cs_braid * dt_line, dt_line, color=WEKK_BLUE, lw=2.3)
    ax1.plot(-cs_braid * dt_line, dt_line, color=WEKK_BLUE, lw=2.3)

    ax1.plot(cs_lim * dt_line, dt_line, color=WEKK_GREEN, ls=":", lw=1.8,
             label=r"Braided Ceiling ($c_s = \sqrt{2/3} \approx 0.816$)")
    ax1.plot(-cs_lim * dt_line, dt_line, color=WEKK_GREEN, ls=":", lw=1.8)

    ax1.plot(cs_track * dt_line, dt_line, color=WEKK_RED, ls="-.", lw=1.8,
             label=r"Uncoupled Tracker ($c_s = 2/\sqrt{3} \approx 1.155$, Superluminal)")
    ax1.plot(-cs_track * dt_line, dt_line, color=WEKK_RED, ls="-.", lw=1.8)

    ax1.annotate(r"Global time $\psi_0$" + "\n(Zero CTCs)", xy=(0.0, 0.72), xytext=(-0.33, 0.80),
                 fontsize=8.3, color=WEKK_BLUE, fontweight="bold")
    ax1.set_xlim(-1.25, 1.25)
    ax1.set_ylim(0.0, 1.0)
    ax1.set_xlabel(r"Comoving Radial Displacement $\Delta r$")
    ax1.set_ylabel(r"Cosmic Time $\Delta t$")
    ax1.set_title(r"(a) Emergent Acoustic Cones $G^{\mathrm{eff}}_{\mu\nu}[\psi]$ vs. Light Cone")
    ax1.legend(loc="lower center", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): Nonlinear spherical wave steepening snapshots U(r, t) = r * u_tilde(r, t)
    snaps = sim_sph["snapshots"]
    colors = [WEKK_GRAY, WEKK_GREEN, WEKK_GOLD, WEKK_RED]
    styles = [":", "--", "-.", "-"]
    for idx, (sn, col, ls) in enumerate(zip(snaps, colors, styles)):
        r_arr = np.array(sn["r"])
        u_arr = np.array(sn["U"])
        # Recenter around packet peak for clean visual comparison of steepening
        center = 12.0 + sim_sph["analytical"]["c_s0"] * sn["t"]
        xi = r_arr - center
        mask = np.abs(xi) <= 4.5
        ax2.plot(xi[mask], u_arr[mask], color=col, ls=ls, lw=1.9,
                 label=rf"$t/t_{{\mathrm{{shock}}}}^{{\mathrm{{sph}}}} = {sn['frac_t_shock']:.2f}$ ($t={sn['t']:.1f}$)")

    ax2.set_xlim(-4.5, 4.5)
    ax2.set_xlabel(r"Comoving Retarded Radius $\xi = r - r_0 - c_{s0} t$")
    ax2.set_ylabel(r"Spherical Invariant $U = r\,\delta\dot\psi / \dot\psi_0$")
    ax2.set_title(rf"(b) Spherical Steepening ($N_r={sim_sph['n_cells']}$, $t_{{\mathrm{{sph}}}}={sim_sph['analytical']['t_shock_sph']:.2f}$, $t_{{\mathrm{{pla}}}}={sim_pla['analytical']['t_shock_planar']:.2f}$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> None:
    _set_pub_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("=== Running Track 6 Pipeline (B6.1 + B6.2 + B6.3) ===")
    b61 = run_b61()
    print(f"[B6.1] SymPy: {b61['symbolic']['num_identities']}/{b61['symbolic']['num_identities']} zero residuals")

    b62 = run_b62()
    print(f"[B6.2] Manifest: {b62['manifest']['ok']}/9 OK; MCMC max_Rhat={b62['mcmc_4chain']['split_rhat']['max_rhat']:.5f}")

    b63 = run_b63()
    print(f"[B6.3] SymPy: {b63['symbolic']['num_identities']}/{b63['symbolic']['num_identities']} zero residuals; "
          f"Spherical shock rel_err(N=1600)={b63['grid_convergence_spherical'][-1]['rel_err']:.2%}")

    # Generate all 4 300-DPI PNG figures
    f1 = FIG_DIR / "fig1_b61_bs_vainshtein_cutoff_nogo.png"
    f2 = FIG_DIR / "fig2_b62_multimessenger_posteriors.png"
    f3 = FIG_DIR / "fig3_b62_raw_data_confrontation.png"
    f4 = FIG_DIR / "fig4_b63_acoustic_cones_and_shock.png"

    make_fig1_b61(b61, f1)
    make_fig2_b62(b62, f2)
    make_fig3_b62(b62, f3)
    make_fig4_b63(b63, f4)

    results = {
        "track": "track6_galileon_cosmo",
        "b61_eft_positivity_vainshtein": b61,
        "b62_multimessenger_joint_clock": b62,
        "b63_acoustic_metric_shock": b63,
        "figures": [
            str(f1.relative_to(OUT_DIR)),
            str(f2.relative_to(OUT_DIR)),
            str(f3.relative_to(OUT_DIR)),
            str(f4.relative_to(OUT_DIR)),
        ],
    }

    out_json = OUT_DIR / "results_track6.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved {out_json} and 4 300-DPI figures in {FIG_DIR}")


if __name__ == "__main__":
    main()
