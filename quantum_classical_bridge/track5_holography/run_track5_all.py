"""Orchestrator for Track 5 (Paper Q5):
  - B5.1 Laplace Page-time extremality, AdS5 black-string RT ODE & Q3 QFI
  - B5.2 Multi-qubit brickwork/Haar + dissipative-bath Page curve & QFI simulator
  - B5.3 Backreacted Liu-Mezei c-function & Plateau catenoid collapse isomorphism
  - Read-only SHA-256 verification of data/MANIFEST.sha256 (9/9)
  - Four 300-DPI publication-grade PNG figures + deterministic results_track5.json
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b5_1_laplace_page_qfi import run_b5_1
from b5_2_quantum_circuit_page import run_b5_2
from b5_3_liu_mezei_catenoid import run_b5_3

TRACK_DIR = Path(__file__).resolve().parent
FIG_DIR = TRACK_DIR / "figures"
REPO_ROOT = TRACK_DIR.parents[1]
DATA_DIR = REPO_ROOT / "data"

# Publication matplotlib styling
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.7,
        "savefig.dpi": 300,
    }
)


def verify_manifest_readonly() -> Dict[str, Any]:
    """Read-only verification of all 9 SHA-256 checksums in data/MANIFEST.sha256."""
    manifest_path = DATA_DIR / "MANIFEST.sha256"
    entries = {}
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        digest, rel = s.split(maxsplit=1)
        entries[rel.strip()] = digest.lower()

    text_exts = {".txt", ".dat", ".csv", ".md"}
    ok_count = 0
    for rel, expected in entries.items():
        fpath = DATA_DIR / rel
        raw = fpath.read_bytes()
        if hashlib.sha256(raw).hexdigest() == expected:
            ok_count += 1
        elif fpath.suffix.lower() in text_exts:
            if hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() == expected:
                ok_count += 1
    assert ok_count == len(entries) == 9
    return {"ok": ok_count, "total": len(entries), "verified": True}


def make_fig1_b51(b51: Dict[str, Any], out_path: Path) -> None:
    """Figure 1: Laplace Page-time peak, black-string critical angle + RT ODE, & Q3 QFI."""
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))
    xs = b51["laplace_constant"]["x_star"]

    # Panel (a): KR vs DGP vs Janus Page time
    ax = axes[0]
    x_grid = np.array(b51["page_time_curves"]["x_scan"])
    kr_f = np.array(b51["page_time_curves"]["kr_pure_f"])
    dgp_025 = np.array(b51["page_time_curves"]["dgp_curves"]["lam_0.25"]["t_page_norm"])
    dgp_050 = np.array(b51["page_time_curves"]["dgp_curves"]["lam_0.50"]["t_page_norm"])
    janus = np.array(b51["page_time_curves"]["janus_monotonic_norm"])

    ax.axhline(1.0, color="#666666", ls="--", lw=1.0, label=r"RS2 / Janus limit ($1$)")
    ax.plot(x_grid, kr_f, color="#124E78", lw=2.0, label=r"KR ($\tilde{\lambda}=0$)")
    ax.plot(x_grid, dgp_025, color="#2B6E46", ls="-.", label=r"KR+DGP ($\tilde{\lambda}=0.25$)")
    ax.plot(x_grid, dgp_050, color="#0072B2", ls=":", lw=1.8, label=r"KR+DGP ($\tilde{\lambda}=0.50$)")
    ax.plot(x_grid, janus, color="#D55E00", lw=1.8, label=r"Running-$\omega$ Janus")
    ax.plot([xs], [xs], "o", color="#A63446", ms=5.5, zorder=5)
    ax.axvline(xs, color="#A63446", ls=":", lw=1.0, alpha=0.8)
    ax.annotate(
        rf"Laplace peak $x_*={xs:.4f}$" + "\n" + rf"$f(x_*)={xs:.4f}$ ($+19.97\%$)",
        xy=(xs, xs),
        xytext=(1.75, 1.19),
        fontsize=7.6,
        color="#A63446",
        arrowprops={"arrowstyle": "->", "color": "#A63446", "lw": 0.9},
    )
    ax.set_xlabel(r"$x_b = y_b / L_5$  (Janus: $\frac{\pi}{2}\tau_b/\tau_{\max}\times 4.5$)")
    ax.set_ylabel(r"$t_{\mathrm{Page}} / t_{\mathrm{Page}}^{\mathrm{RS2}}$ ($S_0=0$)")
    ax.set_title("(a) Laplace Page-Time Peak vs. DGP & Janus")
    ax.set_xlim(0.0, 4.5)
    ax.set_ylim(0.0, 1.32)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (b): Critical Page angle theta_c -> theta_c^DGP + RT ODE inset
    ax = axes[1]
    th_grid = np.linspace(0.32, 0.5 * math.pi - 1e-4, 200)
    da_pure = [math.cos(t) / (2 * math.sin(t) ** 2) + 0.5 * math.log((1 + math.cos(t)) / math.sin(t)) for t in th_grid]
    da_dgp = [v + 0.35 / (math.sin(t) ** 2) for v, t in zip(da_pure, th_grid)]
    c_hm = 0.80
    row_080 = [r for r in b51["critical_page_angles"] if abs(r["C_HM"] - 0.80) < 1e-9][0]
    th_c0 = row_080["theta_c_pure"]
    th_cd = [s["theta_c_dgp"] for s in row_080["shifts"] if abs(s["lam_tilde"] - 0.35) < 1e-9][0]

    ax.axvspan(0.32, th_c0, color="#124E78", alpha=0.07)
    ax.axvspan(th_c0, 0.5 * math.pi, color="#A63446", alpha=0.07)
    ax.plot(th_grid, da_pure, color="#124E78", lw=2.0, label=r"$\Delta\mathcal{A}(\theta_b)$ ($\tilde{\lambda}=0$)")
    ax.plot(th_grid, da_dgp, color="#2B6E46", ls="-.", lw=1.8, label=r"$\Delta\mathcal{A}_{\mathrm{DGP}}(\theta_b)$ ($\tilde{\lambda}=0.35$)")
    ax.axhline(c_hm, color="#333333", ls="--", lw=1.1, label=r"$C_{\mathrm{HM}} = 0.80$")
    ax.plot([th_c0, th_cd], [c_hm, c_hm], "o", color="#A63446", ms=5.0, zorder=5)
    ax.annotate(
        rf"$\theta_c={th_c0:.3f} \to \theta_c^{{\mathrm{{DGP}}}}={th_cd:.3f}$",
        xy=(th_cd, c_hm),
        xytext=(0.40, 0.35),
        fontsize=7.6,
        color="#2B6E46",
        arrowprops={"arrowstyle": "->", "color": "#2B6E46", "lw": 0.9},
    )
    ax.text(0.41, 2.35, "Nontrivial\nPage curve", fontsize=7.6, color="#124E78")
    ax.text(1.18, 1.52, "Immediate\nisland", fontsize=7.6, color="#A63446")
    ax.set_xlabel(r"KR brane polar angle $\theta_b$ [rad]")
    ax.set_ylabel(r"$\Delta\mathcal{A}(\theta_b)$")
    ax.set_title(r"(b) Critical Page Angle & $\mathrm{AdS}_5$ RT ODE")
    ax.set_xlim(0.32, 1.58)
    ax.set_ylim(0.0, 2.80)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Inset: Nonlinear black-string RT profiles u(theta)/u_h
    ax_in = ax.inset_axes([0.48, 0.37, 0.48, 0.32])
    for prof, col in zip(b51["black_string_rt_ode"]["profiles"], ["#124E78", "#2B6E46", "#D55E00"]):
        ax_in.plot(prof["theta"], prof["u"], color=col, lw=1.2, label=rf"$u_0={prof['u0_over_uh']:.1f}$")
    ax_in.set_title(r"RT $u(\theta)/u_h$", fontsize=7.2, pad=2)
    ax_in.tick_params(labelsize=6.5)
    ax_in.set_xlim(0.25, 1.57)
    ax_in.set_ylim(0.15, 1.02)
    ax_in.grid(alpha=0.2)

    # Panel (c): Q3-Chained QFI Sensitivity & Laplace Fisher-Zero
    ax = axes[2]
    scan = b51["q3_chained_qfi"]["scan"]
    xq = np.array([r["x_b"] for r in scan])
    f_xb_sss = np.array([r["F_xb_SSS_norm_lam0"] for r in scan])
    f_xb_sql = np.array([r["F_xb_SQL_norm_lam0"] for r in scan])
    f_lam_sss = np.array([r["F_lam_SSS_norm_lam0"] for r in scan])

    ax.semilogy(xq, np.maximum(f_xb_sss, 1e-8), color="#124E78", lw=1.9, label=r"$F_Q(x_b)$ SSS ($\xi_0^2=0.05$)")
    ax.semilogy(xq, np.maximum(f_xb_sql, 1e-8), color="#56B4E9", ls="--", lw=1.6, label=r"$F_Q(x_b)$ SQL/GHZ")
    ax.semilogy(xq, f_lam_sss, color="#2B6E46", ls="-.", lw=1.8, label=r"$F_Q(\tilde{\lambda})$ SSS")
    ax.axvline(xs, color="#A63446", ls=":", lw=1.1)
    ax.annotate(
        r"Laplace Fisher-Zero" + "\n" + rf"$F_Q(x_b)|_{{x_*}}=0$",
        xy=(xs, 1.2e-7),
        xytext=(1.55, 2.5e-6),
        fontsize=7.6,
        color="#A63446",
        arrowprops={"arrowstyle": "->", "color": "#A63446", "lw": 0.9},
    )
    ax.set_xlabel(r"Brane coordinate $x_b = y_b / L_5$")
    ax.set_ylabel(r"Normalized QFI rate $F_Q / (N\Omega_0^2 / 2\gamma_\phi)$")
    ax.set_title("(c) Q3-Chained Open-System QFI Sensitivity")
    ax.set_xlim(0.25, 3.5)
    ax.set_ylim(1e-7, 2.0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_b52(b52: Dict[str, Any], out_path: Path) -> None:
    """Figure 2: Multi-qubit quantum circuit Page curves, N->inf limit, & bath QFI."""
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # Panel (a): Page-Lubkin N -> inf recovery
    ax = axes[0]
    curves = b52["n_scaling"]["curves"]
    f_th = np.linspace(0.0, 1.0, 200)
    ax.plot(f_th, np.minimum(f_th, 1.0 - f_th), color="#222222", ls="--", lw=1.4, label=r"$N\to\infty$ $\min(f, 1-f)$")
    for n_key, col, lbl in [("N_6", "#D55E00", "N=6 (vN)"), ("N_10", "#2B6E46", "N=10 (vN)"), ("N_14", "#124E78", "N=14 (vN)")]:
        c = curves[n_key]
        ax.plot(c["f_grid"], c["S_vN_norm"], "-o", ms=3.2, color=col, label=lbl)
    c14 = curves["N_14"]
    ax.plot(c14["f_grid"], c14["S_2_norm"], ":s", ms=2.8, color="#A63446", label=r"N=14 ($S_2$)")
    ax.set_xlabel(r"Radiation qubit fraction $f = n_R / N$")
    ax.set_ylabel(r"Normalized entropy $S / (N \ln 2)$")
    ax.set_title(r"(a) $N \to \infty$ Page--Lubkin Limit Recovery")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 0.56)
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Inset: log-log scaling gap vs 1/N
    ax_in = ax.inset_axes([0.33, 0.14, 0.34, 0.28])
    ns = [r["N"] for r in b52["n_scaling"]["scaling_table"]]
    gaps_vn = [r["thermo_rel_gap_vN"] for r in b52["n_scaling"]["scaling_table"]]
    gaps_s2 = [r["thermo_rel_gap_S2"] for r in b52["n_scaling"]["scaling_table"]]
    ax_in.loglog(ns, gaps_vn, "o-", color="#124E78", ms=3, lw=1.1, label=r"vN")
    ax_in.loglog(ns, gaps_s2, "s--", color="#A63446", ms=3, lw=1.1, label=r"$S_2$")
    ax_in.set_title(r"$\Delta S/S_\infty$ vs $N$", fontsize=6.8, pad=2)
    ax_in.tick_params(labelsize=6.0)
    ax_in.grid(alpha=0.2)

    # Panel (b): 10-qubit brickwork + partial-SWAP KR/DGP vs Janus Page-time peak
    ax = axes[1]
    tfd = b52["kr_dgp_vs_janus_circuit"]
    kr0_rows = tfd["kr_dgp"]["lam_0.00"]["rows"]
    krd_rows = tfd["kr_dgp"]["lam_0.35"]["rows"]
    jan_rows = tfd["janus"]

    xb_pts = [r["x_b"] for r in kr0_rows]
    ax.plot(xb_pts, [r["theory_ratio_to_rs2"] for r in kr0_rows], "-", color="#124E78", alpha=0.55, lw=1.3, label="Theory KR")
    ax.plot(xb_pts, [r["circ_ratio_to_rs2_vN"] for r in kr0_rows], "o", color="#124E78", ms=5.0, label=r"Circuit KR ($S_{\mathrm{vN}}$)")
    ax.plot(xb_pts, [r["circ_ratio_to_rs2_S2"] for r in kr0_rows], "s", color="#A63446", ms=4.0, label=r"Circuit KR ($S_2$)")
    ax.plot(xb_pts, [r["theory_ratio_to_rs2"] for r in krd_rows], "-.", color="#2B6E46", alpha=0.65, lw=1.3)
    ax.plot(xb_pts, [r["circ_ratio_to_rs2_vN"] for r in krd_rows], "^", color="#2B6E46", ms=4.8, label=r"Circuit DGP ($\tilde{\lambda}=0.35$)")
    u_mapped = [r["u_janus"] * 3.60 for r in jan_rows]
    ax.plot(u_mapped, [r["circ_ratio_to_lim_vN"] for r in jan_rows], "D-", color="#D55E00", ms=4.0, lw=1.4, label="Circuit Janus")
    ax.axhline(1.0, color="#666666", ls="--", lw=1.0)
    ax.axvline(1.19967864, color="#A63446", ls=":", lw=1.0)
    ax.set_xlabel(r"$x_b = y_b / L_5$  (Janus mapped $u \times 3.6$)")
    ax.set_ylabel(r"Circuit $t_{\mathrm{Page}}^{\mathrm{circ}} / t_{\mathrm{Page}}^{\mathrm{RS2}}$")
    ax.set_title("(b) 10-Qubit Circuit KR/DGP Peak vs. Janus")
    ax.set_xlim(0.3, 3.75)
    ax.set_ylim(0.35, 1.28)
    ax.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (c): Open-system Markovian bath splitting & radiation QFI Page jump
    ax = axes[2]
    b0 = b52["open_system_bath_qfi"]["bath_curves"]["p_bath_0.00"]["rows"]
    b20 = b52["open_system_bath_qfi"]["bath_curves"]["p_bath_0.20"]["rows"]
    nr_grid = [r["n_R"] for r in b0]
    s_norm = 6.0 * math.log(2.0)

    ax.plot(nr_grid, [r["S_vN_R"] / math.log(2.0) for r in b0], "o-", color="#124E78", label=r"$S_{\mathrm{vN}}(R)$ ($p=0$)")
    ax.plot(nr_grid, [r["S_vN_R"] / math.log(2.0) for r in b20], "^--", color="#2B6E46", label=r"$S_{\mathrm{vN}}(R)$ ($p=0.20$)")
    ax.plot(nr_grid, [r["S_vN_B"] / math.log(2.0) for r in b20], "v:", color="#D55E00", label=r"$S_{\mathrm{vN}}(B)$ ($p=0.20$)")
    ax2 = ax.twinx()
    ax2.plot(nr_grid, [r["F_Q_radiation"] for r in b0], "s-", color="#A63446", lw=1.6, label=r"$F_Q(\rho_R)$ ($p=0$)")
    ax2.plot(nr_grid, [r["F_Q_radiation"] for r in b20], "d-.", color="#882255", lw=1.4, label=r"$F_Q(\rho_R)$ ($p=0.20$)")
    ax2.set_ylabel(r"Radiation SLD QFI $F_Q(\rho_R)$", color="#A63446")
    ax2.tick_params(axis="y", labelcolor="#A63446")
    ax2.set_ylim(-0.05, 1.12)

    ax.axvline(3.0, color="#555555", ls=":", lw=1.0)
    ax.set_xlabel(r"Radiation qubit count $n_R$ ($N=6$)")
    ax.set_ylabel(r"Entropy $S_{\mathrm{vN}}$ [bits]")
    ax.set_title(r"(c) Bath Splitting & Radiation QFI Page Jump")
    ax.set_xlim(0, 6)
    ax.set_ylim(-0.1, 4.4)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=6.6, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_b53_liu_mezei(b53: Dict[str, Any], out_path: Path) -> None:
    """Figure 3: Backreacted Liu-Mezei c-function c_4(R) across Delta in (2, 3)."""
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2))
    lm = b53["liu_mezei_dfgk"]["curves_by_delta"]
    styles = {
        "Delta_2.25": ("#124E78", "-", "o", r"$\Delta=2.25$ ($\gamma=3.5$)"),
        "Delta_2.50": ("#A63446", "-.", "s", r"$\Delta=2.50$ ($\gamma=3.0$)"),
        "Delta_2.75": ("#2B6E46", "--", "^", r"$\Delta=2.75$ ($\gamma=2.5$)"),
    }

    # Panel (a): delta S_EE(R) / a_UV analytical vs nonlinear ODE
    ax = axes[0]
    for key, (col, ls, mk, lbl) in styles.items():
        rows = lm[key]["rows"]
        r_vals = [r["R"] for r in rows]
        ax.plot(r_vals, [r["dS_analytic"] for r in rows], ls=ls, color=col, lw=1.8, label=lbl + " (analytic)")
        ax.plot(r_vals, [r["dS_nonlinear_ode"] for r in rows], mk, color=col, ms=5.0, label=lbl + " (NL ODE)")
    ax.axhline(0.0, color="#666666", ls=":", lw=1.0)
    ax.set_xlabel(r"Sphere radius $k R$")
    ax.set_ylabel(r"$\delta S_{\mathrm{EE}}^{\mathrm{DFGK}}(R) / a_{\mathrm{UV}}$ ($\kappa_5^2 v_0^2 = 0.04$)")
    ax.set_title("(a) Gauge-Invariant Backreacted RT Shift")
    ax.set_ylim(-0.115, 0.012)
    ax.legend(loc="lower left", fontsize=7.0, ncol=1, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Inset: eta0 -> 0 convergence
    ax_in = ax.inset_axes([0.58, 0.65, 0.38, 0.28])
    etas = [r["kap5sq_v0sq"] for r in b53["liu_mezei_dfgk"]["eta_convergence_check"]]
    errs = [r["rel_err"] for r in b53["liu_mezei_dfgk"]["eta_convergence_check"]]
    ax_in.loglog(etas, errs, "o-", color="#A63446", ms=4, lw=1.2)
    ax_in.set_title(r"NL vs 1st-order ($\Delta=2.5$)", fontsize=6.6, pad=2)
    ax_in.set_xlabel(r"$\kappa_5^2 v_0^2$", fontsize=6.3, labelpad=1)
    ax_in.tick_params(labelsize=5.8)
    ax_in.grid(alpha=0.2)

    # Panel (b): c_4(R) / a_UV monotonic decay c_4'(R) < 0
    ax = axes[1]
    r_ref = np.linspace(0.20, 1.02, 50)
    ax.plot(r_ref, np.ones_like(r_ref), color="#555555", ls=":", lw=1.4, label=r"Pure $\mathrm{AdS}_5$ / $\Delta=3$ lock ($1$)")
    for key, (col, ls, mk, lbl) in styles.items():
        nl_pts = lm[key]["nonlinear_c4_check"]
        ax.plot([p["R"] for p in nl_pts], [p["c4_ana_over_aUV"] for p in nl_pts], ls=ls, color=col, lw=1.8, label=lbl + " (analytic)")
        ax.plot([p["R"] for p in nl_pts][::2], [p["c4_nl_over_aUV"] for p in nl_pts][::2], mk, color=col, ms=4.8, label=lbl + " (NL ODE)")
    ax.set_xlabel(r"Sphere radius $k R$")
    ax.set_ylabel(r"$c_4^{\mathrm{DFGK}}(R) / a_{\mathrm{UV}}$")
    ax.set_title(r"(b) Liu--Mezei $c$-Function Monotonicity $c_4'(R) < 0$")
    ax.set_xlim(0.22, 1.02)
    ax.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4_b53_catenoid(b53: Dict[str, Any], out_path: Path) -> None:
    """Figure 4: Classical Plateau catenoid collapse isomorphism & Jacobi spectrum."""
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2))
    cat = b53["plateau_catenoid_isomorphism"]
    xs = cat["x_star_fold"]
    xg = cat["x_goldschmidt"]
    ag = cat["alpha_goldschmidt"]
    amax = cat["alpha_max_collapse"]

    # Panel (a): Area ratio vs aspect ratio alpha = H/(2R0)
    ax = axes[0]
    br = cat["alpha_branches"]
    al_list = [r["alpha"] for r in br]
    a_st = [r["A_stable_over_disks"] for r in br]
    a_un = [r["A_unstable_over_disks"] for r in br]
    ax.plot(al_list, a_st, "-", color="#124E78", lw=2.0, label=r"Stable thick catenoid ($x < x_*$)")
    ax.plot(al_list, a_un, "--", color="#D55E00", lw=1.8, label=r"Unstable thin catenoid ($x > x_*$)")
    ax.axhline(1.0, color="#2B6E46", ls="-.", lw=1.6, label=r"Goldschmidt 2-disk phase ($=1$)")
    ax.plot([ag], [1.0], "o", color="#2B6E46", ms=5.5, zorder=5)
    ax.plot([amax], [xs], "o", color="#A63446", ms=6.0, zorder=5)
    ax.axvline(amax, color="#A63446", ls=":", lw=1.0)
    ax.annotate(
        rf"Goldschmidt" + "\n" + rf"$\alpha_G={ag:.4f}$",
        xy=(ag, 1.0),
        xytext=(0.35, 0.84),
        fontsize=7.6,
        color="#2B6E46",
        arrowprops={"arrowstyle": "->", "color": "#2B6E46", "lw": 0.9},
    )
    ax.annotate(
        rf"Laplace fold / collapse" + "\n" + rf"$\alpha_{{\max}}={amax:.4f}$, $f(x_*)={xs:.4f}$",
        xy=(amax, xs),
        xytext=(0.36, 1.23),
        fontsize=7.6,
        color="#A63446",
        arrowprops={"arrowstyle": "->", "color": "#A63446", "lw": 0.9},
    )
    ax.set_xlabel(r"Aspect ratio $\alpha = H / (2 R_0) = x / \cosh x$")
    ax.set_ylabel(r"Area ratio $\mathcal{A}_{\mathrm{cat}} / \mathcal{A}_{\mathrm{disks}} = f(x)$")
    ax.set_title("(a) Plateau Catenoid vs. Two-Disk Goldschmidt Phase")
    ax.set_xlim(0.18, 0.72)
    ax.set_ylim(0.45, 1.48)
    ax.legend(loc="lower right", fontsize=7.1, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Panel (b): Poschl-Teller nu=1 Jacobi lowest eigenvalue lambda_0(x)
    ax = axes[1]
    scan = cat["scan"]
    x_sc = [r["x"] for r in scan]
    lam_sc = [r["jacobi_lambda0"] for r in scan]
    ax.axhline(0.0, color="#333333", ls="--", lw=1.1)
    ax.axvline(xs, color="#A63446", ls=":", lw=1.1)
    ax.plot(x_sc, lam_sc, color="#124E78", lw=2.0, label="Jacobi $\\lambda_0(x)$ ($\\nu=1$ Pöschl-Teller)")
    ax.fill_between(x_sc, lam_sc, 0.0, where=[v >= 0 for v in lam_sc], color="#124E78", alpha=0.10, label=r"Stable ($\lambda_0 > 0$)")
    ax.fill_between(x_sc, lam_sc, 0.0, where=[v < 0 for v in lam_sc], color="#A63446", alpha=0.10, label=r"Collapse ($\lambda_0 < 0$)")
    ax.plot([xs], [0.0], "o", color="#A63446", ms=5.8, zorder=5)
    ax.annotate(
        rf"Zero-mode $\psi_0 = 1 - x\tanh x$" + "\n" + rf"$x_* = {xs:.5f}$",
        xy=(xs, 0.0),
        xytext=(0.45, -0.78),
        fontsize=7.5,
        color="#A63446",
        arrowprops={"arrowstyle": "->", "color": "#A63446", "lw": 0.9},
    )
    ax.set_xlabel(r"Dimensionless neck parameter $x = H / (2 r_{\min})$")
    ax.set_ylabel(r"Lowest Dirichlet eigenvalue $\lambda_0(x)$")
    ax.set_title("(b) Catenoid Neck Instability & Jacobi Zero-Mode")
    ax.set_xlim(0.35, 2.40)
    ax.set_ylim(-1.1, 4.2)
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # Inset: catenoid neck profiles r(z)/R0 at alpha=0.35, alpha_G, alpha_max
    ax_in = ax.inset_axes([0.52, 0.42, 0.43, 0.34])
    for xv, col, lbl in [(0.38, "#124E78", r"$\alpha=0.35$"), (xg, "#2B6E46", r"$\alpha_G$"), (xs, "#A63446", r"$\alpha_{\max}$")]:
        z_u = np.linspace(-xv, xv, 60)
        r_u = np.cosh(z_u) / math.cosh(xv)
        z_norm = z_u / math.cosh(xv)
        ax_in.plot(z_norm, r_u, color=col, lw=1.2, label=lbl)
    ax_in.set_title(r"Catenoid $r(z)/R_0$", fontsize=6.8, pad=2)
    ax_in.tick_params(labelsize=6.0)
    ax_in.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    manifest = verify_manifest_readonly()
    b51 = run_b5_1()
    b52 = run_b5_2()
    b53 = run_b5_3()

    fig1 = FIG_DIR / "fig1_b51_laplace_page_angle_qfi.png"
    fig2 = FIG_DIR / "fig2_b52_quantum_circuit_page_curves.png"
    fig3 = FIG_DIR / "fig3_b53_liu_mezei_dfgk_flow.png"
    fig4 = FIG_DIR / "fig4_b53_plateau_catenoid_isomorphism.png"

    make_fig1_b51(b51, fig1)
    make_fig2_b52(b52, fig2)
    make_fig3_b53_liu_mezei(b53, fig3)
    make_fig4_b53_catenoid(b53, fig4)

    payload = {
        "track": "track5_holography",
        "manifest": manifest,
        "b5_1": b51,
        "b5_2": b52,
        "b5_3": b53,
        "figures": [
            str(fig1.relative_to(TRACK_DIR)),
            str(fig2.relative_to(TRACK_DIR)),
            str(fig3.relative_to(TRACK_DIR)),
            str(fig4.relative_to(TRACK_DIR)),
        ],
    }

    out_json = TRACK_DIR / "results_track5.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Track 5 complete: wrote {out_json} and 4 figures in {FIG_DIR}")


if __name__ == "__main__":
    main()
