#!/usr/bin/env python3
"""
Generate self-contained, jargon-free publication vector figures (PDF, SVG, and 300-DPI PNG)
for Paper 1 (5D Differential Galois Non-Integrability & Bare-C0 Inextendability) and
Paper 2 (4D Cusp-Catastrophe Screening, Equivalence-Principle Confrontation & Completions).
"""

import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Computer Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 10.3,
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.0,
    "axes.linewidth": 0.9,
    "grid.linewidth": 0.45,
    "grid.alpha": 0.35,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_NAVY   = "#003f5c"
C_BLUE   = "#2f6b9e"
C_TEAL   = "#00897b"
C_ORANGE = "#d95f02"
C_RED    = "#b2182b"
C_PURPLE = "#6a3d9a"
C_GOLD   = "#d4a017"
C_GRAY   = "#555555"

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P1_FIG = os.path.join(ROOT, "paper1_5d_kovacic_c0", "figures")
P2_FIG = os.path.join(ROOT, "paper2_4d_phenomenology_cusp", "figures")
os.makedirs(P1_FIG, exist_ok=True)
os.makedirs(P2_FIG, exist_ok=True)


def save_all(fig, out_dir, stem):
    for ext in ("pdf", "svg", "png"):
        path = os.path.join(out_dir, f"{stem}.{ext}")
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.06}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(path, **kwargs)
    plt.close(fig)
    print(f"Saved {os.path.join(out_dir, stem)}.{{pdf,svg,png}}")


# =====================================================================
# PAPER 1 — FIGURE 1: Conformal Boundary Regimes & KK Zero-Mode Split
# =====================================================================
def make_paper1_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.15), constrained_layout=True)

    # --- Panel (a): Conformal exponent p(kappa) and boundary regimes ---
    kap = np.linspace(0.252, 4.0, 800)
    p_kap = (2.0 - np.sqrt(kap)) / (3.0 * np.sqrt(kap))

    ax1.axvspan(0.25, 16/25, color="#cfe2f3", alpha=0.55,
                label=r"Regime I: null-complete ($\int d\hat{V}=\infty$)")
    ax1.axvspan(16/25, 25/16, color="#fff2cc", alpha=0.65,
                label=r"Regime II: null-incomplete ($\int d\hat{V}=\infty$)")
    ax1.axvspan(25/16, 4.0, color="#f4cccc", alpha=0.50,
                label=r"Regime III: finite volume ($\int d\hat{V}<\infty$)")

    ax1.plot(kap, p_kap, color=C_NAVY, lw=2.4, zorder=4,
             label=r"$p(\kappa) = \frac{2-\sqrt{\kappa}}{3\sqrt{\kappa}}$")

    for x0, y0, col in [(16/25, 0.5, C_BLUE), (25/16, 0.2, C_ORANGE)]:
        ax1.axvline(x0, color=col, ls="--", lw=0.9, alpha=0.8)
        ax1.plot([0.25, x0], [y0, y0], color=col, ls=":", lw=0.9, alpha=0.8)

    pts = [
        (16/25, 1/2, r"$(\frac{16}{25},\frac{1}{2})$ null threshold", (0.78, 0.57)),
        (1.0,   1/3, r"$(1,\frac{1}{3})$ reference locus", (1.20, 0.39)),
        (25/16, 1/5, r"$(\frac{25}{16},\frac{1}{5})$ volume threshold", (1.82, 0.27)),
        (4.0,   0.0, r"$(4,0)$ analytic ($C^\omega$) limit", (2.82, 0.10)),
    ]
    for x0, y0, txt, (tx, ty) in pts:
        ax1.scatter([x0], [y0], color=C_RED if x0 == 4.0 else C_NAVY,
                    s=36, zorder=5, edgecolor="white", linewidth=0.7)
        ax1.annotate(
            txt, xy=(x0, y0), xytext=(tx, ty),
            fontsize=7.9, color="#111111",
            arrowprops=dict(arrowstyle="->", lw=0.75, color="#444444", shrinkA=1, shrinkB=3),
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.80),
            zorder=6,
        )

    ax1.set_xlim(0.22, 4.25)
    ax1.set_ylim(-0.04, 1.05)
    ax1.set_xlabel(r"Asymptotic boundary parameter $\kappa$")
    ax1.set_ylabel(r"Conformal exponent $p(\kappa)$")
    ax1.set_title(r"(a) Singular-Boundary Conformal Normal Form")
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.6)

    # --- Panel (b): Flat-base KK graviton zero-mode normalizability ---
    alpha = np.linspace(1.0, 6.0, 500)
    beta_plus = -1.0 + 2.0 * np.sqrt(alpha)
    beta_minus = -1.0 - 2.0 * np.sqrt(alpha)

    ax2.axhspan(-1.0, 5.0, color="#fde0dd", alpha=0.45)
    ax2.axhspan(-6.8, -1.0, color="#e0f3db", alpha=0.55)
    ax2.axhline(-1.0, color="#222222", ls="--", lw=1.2,
                label=r"Normalizability threshold $\beta_{\mathrm{KK}} = -1$")

    ax2.plot(alpha, beta_plus, color=C_ORANGE, lw=2.4,
             label=r"$F_+$ root: $\beta_+ = -1 + 2\sqrt{\alpha} > +1$ (non-normalizable)")
    ax2.plot(alpha, beta_minus, color=C_TEAL, lw=2.4,
             label=r"$F_-$ root: $\beta_- = -1 - 2\sqrt{\alpha} < -3$ (normalizable)")
    ax2.scatter([1.0, 1.0], [1.0, -3.0], color=[C_ORANGE, C_TEAL],
                s=36, zorder=5, edgecolor="white", linewidth=0.7)

    ax2.text(3.45, 0.35, r"Divergent $M_{\mathrm{Pl},4}^2 = \infty$ (two-brane compactification)",
             fontsize=8.0, color=C_RED, ha="center",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_RED, lw=0.6, alpha=0.88))
    ax2.text(3.45, -2.15, r"Convergent $M_{\mathrm{Pl},4}^2 < \infty$ (localized 4D graviton)",
             fontsize=8.0, color="#005a32", ha="center",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_TEAL, lw=0.6, alpha=0.88))

    ax2.set_xlim(0.9, 6.05)
    ax2.set_ylim(-6.5, 4.6)
    ax2.set_xlabel(r"Asymptotic coupling parameter $\alpha = 1 + \frac{3}{4}\omega_\infty$")
    ax2.set_ylabel(r"Zero-mode integrand exponent $\beta_{\mathrm{KK}}$")
    ax2.set_title(r"(b) Flat-Base Graviton Zero-Mode Normalizability")
    ax2.grid(True)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.5)

    save_all(fig, P1_FIG, "fig1_e4_windows_and_kk")


# =====================================================================
# PAPER 1 — FIGURE 2: Kovacic Degree Obstruction & C0 Classification
# =====================================================================
def make_paper1_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.35),
                                   gridspec_kw={"width_ratios": [1.0, 1.18]},
                                   constrained_layout=True)

    labels = [
        r"Degenerate ($\beta=0$):" + "\n" + r"$(e_0,e_\infty)=(3,0)$",
        r"Generic ($e_{\chi_c}=-1$):" + "\n" + r"$(3,-1,0)$",
        r"Generic ($e_{\chi_c}=2$):" + "\n" + r"$(3,2,0)$",
        r"Generic ($e_{\chi_c}=5$):" + "\n" + r"$(3,5,0)$",
    ]
    d_vals = [-1.5, -1.0, -2.5, -4.0]
    y_pos = np.arange(len(labels))[::-1]
    colors = [C_NAVY, C_RED, C_ORANGE, C_PURPLE]

    ax1.axvspan(-4.9, 0.0, color="#f4cccc", alpha=0.38)
    ax1.axvspan(0.0, 1.6, color="#d9ead3", alpha=0.55)
    ax1.axvline(0.0, color="#111111", ls="--", lw=1.3)

    for y, dv, col in zip(y_pos, d_vals, colors):
        ax1.hlines(y, 0.0, dv, color=col, lw=3.2, zorder=4)
        ax1.scatter([dv], [y], color=col, s=62, zorder=5, edgecolor="white", lw=0.8)
        frac = {-1.5: r"$-\frac{3}{2}$", -1.0: r"$-1$", -2.5: r"$-\frac{5}{2}$", -4.0: r"$-4$"}[dv]
        ax1.text(dv - 0.14, y, frac, va="center", ha="right", fontsize=9.2, fontweight="bold", color=col)

    ax1.text(0.80, 3.22, "Case 2\nsurvival\n" + r"($d \in \mathbb{Z}_{\geq 0}$)",
             ha="center", va="top", fontsize=8.2, color="#1b5e20", fontweight="bold")
    ax1.text(-2.45, -0.58,
             r"Parameter-independent for all $a \neq 0, b \in \mathbb{C}$:" + "\n"
             + r"$\chi=0$: order 3 (kills Cases 1 & 3); $\chi_c$: $b_2 = \frac{5}{16} \Rightarrow E_c=\{2,5,-1\}$",
             ha="center", va="center", fontsize=7.5, color="#222222",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#888888", lw=0.7, alpha=0.95))

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.2)
    ax1.set_xlim(-4.85, 1.55)
    ax1.set_ylim(-0.98, 3.55)
    ax1.set_xlabel(r"Kovacic Case-2 candidate degree $d = \frac{1}{2}(e_\infty - \sum_{c\in\Gamma} e_c)$")
    ax1.set_title(r"(a) Uniform Kovacic Obstruction ($G = \mathrm{SL}_2(\mathbb{C})$)")
    ax1.grid(True, axis="x")

    # --- Panel (b): 5D Continuous (C0) Extension Classification ---
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    ax2.axis("off")
    ax2.set_title(r"(b) 5D Continuous ($C^0$) Extension Classification ($\frac{25}{16}<\kappa<4$)")

    def draw_box(x, y, w, h, text, fc, ec, tc="#111111", fs=7.7, bold=False):
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.14,rounding_size=0.2",
                             fc=fc, ec=ec, lw=1.15)
        ax2.add_patch(box)
        ax2.text(x + w/2, y + h/2, text, ha="center", va="center",
                 fontsize=fs, color=tc, fontweight="bold" if bold else "normal")

    def draw_arrow(x1, y1, x2, y2):
        arr = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=10,
                              lw=1.0, color="#444444")
        ax2.add_patch(arr)

    draw_box(1.3, 8.45, 7.4, 1.15,
             "Hypothetical 5D Continuous ($C^0$) Metric Extension\n"
             + r"Adapted chart $(Z^a, t)$: $\det\tilde{g}(0)\neq 0$, Integrating-Factor ODE, Witt Lemma",
             fc="#e8eef5", ec=C_NAVY, tc=C_NAVY, fs=7.7, bold=True)

    draw_box(0.25, 5.75, 2.85, 1.45,
             r"$\widehat{W}(\cdot,t)\to \widehat{W}_0$" + "\n(Convergent Jacobian)\n" + r"$x \to x_*$",
             fc="#f4f6f9", ec=C_BLUE, fs=7.6, bold=True)
    draw_box(3.55, 5.75, 2.95, 1.45,
             r"$\widehat{W} = t^{-k}N + V$" + "\n(Null-Divergent Jacobian)\n" + r"$\mathrm{rank}(N_0)\leq 1$",
             fc="#f4f6f9", ec=C_PURPLE, fs=7.6, bold=True)
    draw_box(6.95, 5.75, 2.80, 1.45,
             "Non-Convergent\nOscillatory Jacobian\nor Non-Compact Escape",
             fc="#f4f6f9", ec=C_GRAY, fs=7.5, bold=True)

    draw_arrow(3.2, 8.45, 1.68, 7.25)
    draw_arrow(5.0, 8.45, 5.02, 7.25)
    draw_arrow(6.8, 8.45, 8.35, 7.25)

    draw_box(0.20, 3.05, 2.95, 1.65,
             "Bounded-$u$ & Unbounded-$u$\nConvergent Regimes\nEXCLUDED (Thm 5.6)",
             fc="#d9ead3", ec="#2e7d32", tc="#1b5e20", fs=7.4, bold=True)
    draw_box(3.45, 3.05, 3.15, 1.65,
             "Non-Oscillatory Null-Divergent\n" + r"All $\mathrm{rank}(S_0)\in\{0..4\}$" + "\nEXCLUDED (Thm 6.5)",
             fc="#c8e6c9", ec="#1b5e20", tc="#0d3b12", fs=7.1, bold=True)
    draw_box(3.45, 0.55, 3.15, 1.55,
             r"Oscillatory $V^\perp$ or Rotating" + "\n" + r"Null $n(t)=n_0+t^{k/2}e+\dots$" + "\n(Surviving Open Question)",
             fc="#fff2cc", ec=C_ORANGE, tc="#7f4000", fs=7.4)
    draw_box(6.90, 3.05, 2.90, 1.65,
             "High-Frequency Co-Oscillation\n(Open: No Known Realization)\nBase Escape: Empty if Compact",
             fc="#fff2cc", ec=C_ORANGE, tc="#7f4000", fs=7.3)

    draw_arrow(1.68, 5.75, 1.68, 4.75)
    draw_arrow(5.02, 5.75, 5.02, 4.75)
    draw_arrow(5.02, 3.05, 5.02, 2.15)
    draw_arrow(8.35, 5.75, 8.35, 4.75)

    draw_box(0.20, 0.55, 2.95, 1.55,
             "Curl-PDE Stokes Circulation:\nEXACT IDENTITY\n(Remark 5.4 — Non-Restrictive)",
             fc="#f4cccc", ec=C_RED, tc="#7f0000", fs=7.3)

    save_all(fig, P1_FIG, "fig2_kovacic_and_c0_map")


# =====================================================================
# PAPER 2 — FIGURE 1: Convex Four-Phase & Cusp-Catastrophe Diagram
# =====================================================================
def F_p(x, p):
    return ((x - 1.0) ** (p - 1.0)) * ((p - 2.0) * x + 2.0) / (x ** 1.5)


def Q_roots(p):
    A = (p - 2.0) * (2.0 * p - 3.0)
    B = 5.0 * p - 12.0
    C = 6.0
    if abs(A) < 1e-14:
        return [-C / B]
    disc = p * (48.0 - 23.0 * p)
    if disc < 0:
        return []
    sd = math.sqrt(max(0.0, disc))
    r1 = (-B - sd) / (2.0 * A)
    r2 = (-B + sd) / (2.0 * A)
    return sorted([r for r in (r1, r2) if r > 1.0])


def make_paper2_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.3), constrained_layout=True)

    x_grid = np.geomspace(1.005, 65.0, 1200)

    x_32 = np.linspace(1.002, 3.998, 400)
    ax1.plot(x_32, F_p(x_32, 1.5), color=C_PURPLE, lw=2.0,
             label=r"$p = 3/2$ (Phase I: ceiling $x_{\max}=4$)")
    ax1.scatter([4/3], [0.5], color=C_PURPLE, s=36, zorder=5, edgecolor="white", lw=0.7)

    ax1.plot(x_grid, F_p(x_grid, 2.0), color=C_RED, lw=2.5,
             label=r"$p = 2$ (Quadratic mass: $x_{\mathrm{sn}}=3, R_{\mathrm{crit}}=\frac{4}{3\sqrt{3}}$)")
    ax1.scatter([3.0], [4.0 / (3.0 * math.sqrt(3.0))], color=C_RED, s=46, zorder=6, edgecolor="white", lw=0.7)

    r_204 = Q_roots(2.04)
    x1, x2 = r_204[0], r_204[1]
    xs1 = np.geomspace(1.005, x1, 250)
    xsu = np.geomspace(x1, x2, 250)
    xs2 = np.geomspace(x2, 65.0, 250)
    ax1.plot(xs1, F_p(xs1, 2.04), color=C_ORANGE, lw=2.1,
             label=r"$p = 2.04$ (Phase III: bistable S-curve)")
    ax1.plot(xsu, F_p(xsu, 2.04), color=C_ORANGE, lw=1.7, ls="--")
    ax1.plot(xs2, F_p(xs2, 2.04), color=C_ORANGE, lw=2.1)
    ax1.scatter([x1, x2], [F_p(x1, 2.04), F_p(x2, 2.04)], color=C_ORANGE,
                s=34, zorder=5, edgecolor="white", lw=0.6)

    p_star = 48.0 / 23.0
    x_star = 23.0 / 3.0
    R_star = F_p(x_star, p_star)
    ax1.plot(x_grid, F_p(x_grid, p_star), color=C_NAVY, lw=2.3,
             label=r"$p_* = \frac{48}{23}\approx 2.087$ (Cusp: $x_*=\frac{23}{3}$)")
    ax1.scatter([x_star], [R_star], color=C_GOLD, marker="*", s=130, zorder=7, edgecolor=C_NAVY, lw=0.8)

    ax1.plot(x_grid, F_p(x_grid, 2.30), color=C_TEAL, lw=2.1,
             label=r"$p = 2.30$ (Phase IV: unique tracking)")

    ax1.set_xscale("log")
    ax1.set_xlim(1.0, 65.0)
    ax1.set_ylim(0.0, 1.42)
    ax1.set_xlabel(r"Dimensionless field ratio $x = \varphi / \varphi_v$ (log scale)")
    ax1.set_ylabel(r"Dimensionless density $R = F_p(x)$")
    ax1.set_title(r"(a) Equilibrium Curves $F_p(x) = R$ (dashed = unstable)")
    ax1.grid(True, which="both")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.5)

    p_lo = np.linspace(1.15, 2.0, 300)
    R_crit_lo = []
    for pv in p_lo:
        if abs(pv - 1.5) < 1e-6:
            R_crit_lo.append(0.5)
        elif abs(pv - 2.0) < 1e-6:
            R_crit_lo.append(4.0 / (3.0 * math.sqrt(3.0)))
        else:
            x_max = 2.0 / (2.0 - pv)
            roots = [r for r in Q_roots(pv) if 1.0 < r < x_max]
            R_crit_lo.append(F_p(roots[0], pv))
    R_crit_lo = np.array(R_crit_lo)

    p_mid = np.linspace(2.0005, p_star, 400)
    R_hi = np.zeros_like(p_mid)
    R_lo = np.zeros_like(p_mid)
    for i, pv in enumerate(p_mid):
        rs = Q_roots(pv)
        if len(rs) == 2:
            R_hi[i] = F_p(rs[0], pv)
            R_lo[i] = F_p(rs[1], pv)
        else:
            R_hi[i] = R_star
            R_lo[i] = R_star

    ax2.fill_between(p_lo, R_crit_lo, 1.42, color="#f4cccc", alpha=0.58)
    ax2.fill_between(p_lo, 0.0, R_crit_lo, color="#e8f4f8", alpha=0.55)
    ax2.fill_between(p_mid, R_lo, R_hi, color="#ffe599", alpha=0.80)
    ax2.fill_between(p_mid, R_hi, 1.42, color="#e0f3db", alpha=0.50)
    ax2.fill_between(p_mid, 0.0, R_lo, color="#e0f3db", alpha=0.50)
    ax2.axvspan(p_star, 2.35, color="#e0f3db", alpha=0.50)

    ax2.plot(p_lo, R_crit_lo, color=C_RED, lw=2.3, label=r"Destabilization boundary $R_{\mathrm{crit}}(p)$")
    ax2.plot(p_mid, R_hi, color=C_ORANGE, lw=2.2, label=r"Spinodal folds $R_\pm(p)$ (hysteresis)")
    ax2.plot(p_mid, R_lo, color=C_ORANGE, lw=2.2)
    ax2.axvline(2.0, color=C_RED, ls=":", lw=1.1, alpha=0.85)

    ax2.scatter([1.5], [0.5], color=C_PURPLE, s=38, zorder=6, edgecolor="white", lw=0.7)
    ax2.scatter([2.0], [4.0 / (3.0 * math.sqrt(3.0))], color=C_RED, s=46, zorder=6, edgecolor="white", lw=0.7)
    ax2.scatter([p_star], [R_star], color=C_GOLD, marker="*", s=140, zorder=7, edgecolor=C_NAVY, lw=0.8)

    ax2.text(1.52, 1.12, "Phase I/II:\nNo Equilibrium\n(Runaway)", ha="center", va="center",
             fontsize=8.6, color="#7f0000", fontweight="bold")
    ax2.text(1.52, 0.22, "Single Stable\nMinimum", ha="center", va="center",
             fontsize=8.2, color=C_NAVY)
    ax2.text(2.22, 0.55, "Phase IV:\nGlobally Unique\nTracking", ha="center", va="center",
             fontsize=8.3, color="#1b5e20", fontweight="bold")

    ax2.annotate(r"Cusp $(p_*=\frac{48}{23}, R_*\approx 0.988)$",
                 xy=(p_star, R_star), xytext=(1.88, 1.24),
                 fontsize=8.0, color=C_NAVY, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.9, color=C_NAVY),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_NAVY, lw=0.6, alpha=0.92))
    ax2.annotate("Phase III\n(Bistable)",
                 xy=(2.035, 0.72), xytext=(2.15, 0.16),
                 fontsize=7.9, color="#7f4000", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.85, color=C_ORANGE),
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=C_ORANGE, lw=0.6, alpha=0.92))
    ax2.annotate(r"Quadratic $(2, \frac{4}{3\sqrt{3}})$",
                 xy=(2.0, 0.7698), xytext=(1.60, 0.86),
                 fontsize=7.8, color=C_RED,
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=C_RED))

    ax2.set_xlim(1.15, 2.35)
    ax2.set_ylim(0.0, 1.42)
    ax2.set_xlabel(r"Potential exponent $p$ in $V(\varphi) = c(\varphi - \varphi_v)^p$")
    ax2.set_ylabel(r"Dimensionless density $R$")
    ax2.set_title(r"(b) Exact $(p, R)$ Four-Phase & Cusp-Catastrophe Map")
    ax2.grid(True)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.6)

    save_all(fig, P2_FIG, "fig1_convex_cusp_catastrophe")


# =====================================================================
# PAPER 2 — FIGURE 2: Experimental Bounds & Phase-2 Completions
# =====================================================================
def make_paper2_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4), constrained_layout=True)

    S = np.geomspace(1.0, 3e12, 600)
    k_alpha = 2.0 / (4.0 + S)
    eta_wep = 3.8e-3 / (4.0 + S)

    ax1.loglog(S, k_alpha, color=C_NAVY, lw=2.4,
               label=r"Massless ($V=0$): $|\gamma-1| = k_\alpha(S) = \frac{2}{4+S}$")
    ax1.loglog(S, eta_wep, color=C_RED, lw=2.4,
               label=r"Massless ($V=0$): $\eta(\mathrm{Pt,Ti}) = \frac{3.8\times 10^{-3}}{4+S}$")

    b_cass = 2.3e-5
    b_clk  = 8.4e-9
    b_mic  = 6.99e-15

    ax1.axhline(b_cass, color=C_GRAY, ls="--", lw=1.1)
    ax1.axhline(b_clk,  color=C_BLUE, ls="--", lw=1.1)
    ax1.axhline(b_mic,  color=C_RED,  ls="--", lw=1.1)

    ax1.text(2.5e12, b_cass * 1.5, "Cassini 2003", ha="right", va="bottom", fontsize=7.6, color=C_GRAY)
    ax1.text(2.5e12, b_clk * 1.5, "PTB Clocks 2023", ha="right", va="bottom", fontsize=7.6, color=C_BLUE)
    ax1.text(1.5e6, b_mic * 0.55, "MICROSCOPE 2022", ha="center", va="top", fontsize=7.6, color=C_RED)

    intersections = [
        (86953.0, b_cass, C_GRAY),
        (2.38e8,  b_clk,  C_BLUE),
        (5.44e11, b_mic,  C_RED),
    ]
    for sx, sy, col in intersections:
        ax1.scatter([sx], [sy], color=col, s=44, zorder=6, edgecolor="white", lw=0.7)
        ax1.vlines(sx, 1e-20, sy, color=col, ls=":", lw=0.9, alpha=0.8)

    ax1.scatter([1.4], [2.75e-12], color=C_TEAL, marker="*", s=140, zorder=8, edgecolor="#003d33", lw=0.7,
                label=r"Cubic Galileon ($S=1, \Lambda_3^{\mathrm{DE}}$)")
    ax1.scatter([1.4], [9.81e-19], color=C_TEAL, marker="*", s=140, zorder=8, edgecolor="#003d33", lw=0.7)
    ax1.annotate(r"Vainshtein $S=1$: $|\gamma-1|=k_\alpha=2.75\times 10^{-12}$",
                 xy=(1.4, 2.75e-12), xytext=(22.0, 2.0e-11),
                 fontsize=7.3, color="#004d40", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.85, color=C_TEAL),
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=C_TEAL, lw=0.6, alpha=0.92))
    ax1.annotate(r"Vainshtein $S=1$: $\eta=9.81\times 10^{-19}$ (passes $7.1\times 10^3\times$)",
                 xy=(1.4, 9.81e-19), xytext=(22.0, 5.0e-19),
                 fontsize=7.3, color="#004d40", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.85, color=C_TEAL),
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=C_TEAL, lw=0.6, alpha=0.92))

    ax1.annotate("", xy=(5.44e11, 2e-17), xytext=(86953.0, 2e-17),
                 arrowprops=dict(arrowstyle="<->", lw=1.2, color=C_RED))
    ax1.text(2.2e8, 3.8e-17, r"$6.25\times 10^6\times$ tighter", ha="center", va="bottom",
             fontsize=7.6, color=C_RED, fontweight="bold")

    ax1.set_xlim(0.7, 3.5e12)
    ax1.set_ylim(5e-20, 2.0)
    ax1.set_xlabel(r"Dimensionless kinetic parameter $S = \sigma / \varphi_0$")
    ax1.set_ylabel(r"Signal amplitude ($|\gamma-1|$, $k_\alpha$, $\eta$)")
    ax1.set_title(r"(a) Massless Exclusions & Cubic Galileon Rescue")
    ax1.grid(True, which="major")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.3)

    m_grid = np.geomspace(1e-21, 1e-1, 700)
    hbar_c_eV_m = 1.9732698e-7

    de_mic_floor = 2.0 / math.sqrt(5.44e11)
    h_eff = 710e3
    ell_grid = hbar_c_eV_m / m_grid
    m_cal = 5.75e-12
    ell_cal = hbar_c_eV_m / m_cal
    k_exp = math.log(1.0 / de_mic_floor) / (h_eff / ell_cal)
    de_mic = de_mic_floor * np.exp(k_exp * np.minimum(h_eff / ell_grid, 40.0))
    de_mic = np.minimum(de_mic, 3.0)

    pts_m = np.array([3.4e-3, 2.2e-3, 0.96e-3, 0.34e-3, 1e-4, 1e-5])
    pts_de = np.array([1.0,   0.555,  0.197,   0.063,  0.015, 0.002])
    de_tb = 10.0 ** np.interp(np.log10(m_grid), np.log10(pts_m[::-1]), np.log10(pts_de[::-1]),
                              left=-8.0, right=1.0)
    de_tb = np.where(m_grid < 1e-5, 3.0, np.where(m_grid > 3.5e-3, 3.0, de_tb))

    de_uldm = 4.1e-8 * (m_grid / 1e-20)
    de_uldm_mask = m_grid <= 5e-16

    ax2.fill_between(m_grid, de_mic, 3.0, color="#f4cccc", alpha=0.58, label="MICROSCOPE WEP (2018/2022)")
    ax2.plot(m_grid, de_mic, color=C_RED, lw=1.8)

    tb_mask = (m_grid >= 1e-5) & (m_grid <= 3.5e-3)
    ax2.fill_between(m_grid[tb_mask], de_tb[tb_mask], 3.0, color="#cfe2f3", alpha=0.65, label="Torsion balance (Lee/Tan 2020)")
    ax2.plot(m_grid[tb_mask], de_tb[tb_mask], color=C_BLUE, lw=1.8)

    ax2.fill_between(m_grid[de_uldm_mask], np.minimum(de_uldm[de_uldm_mask], 3.0), 3.0,
                     color="#e1d5e7", alpha=0.62, label="ULDM optical clocks (Filzinger 2023)")
    ax2.plot(m_grid[de_uldm_mask], np.minimum(de_uldm[de_uldm_mask], 3.0), color=C_PURPLE, lw=1.6, ls="--")

    de_ns = m_grid / 1.54e-11
    ns_mask = (de_ns >= 1e-8) & (de_ns <= 2.0)
    ax2.plot(m_grid[ns_mask], de_ns[ns_mask], color=C_ORANGE, lw=1.5, ls="-.",
             label=r"Quadratic ($p=2$) NS runaway ($\tilde{\rho}_{\mathrm{crit}}<\rho_{\mathrm{NS}}$)")

    ax2.scatter([3.4e-3], [1.0], color=C_TEAL, marker="*", s=160, zorder=8, edgecolor="#003d33", lw=0.8)
    ax2.annotate(r"Viable meV DM" + "\n" + r"($S=1, 3.4\mathrm{meV}$)",
                 xy=(3.4e-3, 1.0), xytext=(4.0e-9, 0.18),
                 fontsize=7.6, color="#004d40", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.9, color=C_TEAL),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_TEAL, lw=0.65, alpha=0.94))

    ax2.scatter([1e-18], [2.70e-6], color=C_GOLD, marker="*", s=160, zorder=8, edgecolor=C_NAVY, lw=0.8)
    ax2.annotate(r"Live $^{229}\mathrm{Th}$ nuclear-" + "\nclock target ($10^{-18}$ eV)",
                 xy=(1e-18, 2.70e-6), xytext=(2.5e-16, 6.5e-7),
                 fontsize=7.5, color=C_NAVY, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.9, color=C_NAVY),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_NAVY, lw=0.65, alpha=0.94))

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1e-21, 5e-2)
    ax2.set_ylim(1e-8, 2.2)
    ax2.set_xlabel(r"Dilaton mass $m_\psi$ (eV)")
    ax2.set_ylabel(r"Photon/DM coupling $|d_e| = 2/\sqrt{3+S}$")
    ax2.set_title(r"(b) Massive Dilaton Space & Dark-Matter Discovery Map")
    ax2.grid(True, which="major")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="#cccccc", fontsize=7.0)

    save_all(fig, P2_FIG, "fig2_experimental_bounds_and_rescues")


if __name__ == "__main__":
    make_paper1_fig1()
    make_paper1_fig2()
    make_paper2_fig1()
    make_paper2_fig2()
    print("ALL 4 SELF-CONTAINED PUBLICATION FIGURES GENERATED SUCCESSFULLY.")
