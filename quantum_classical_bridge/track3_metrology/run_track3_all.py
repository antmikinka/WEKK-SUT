"""Track 3 Master Runner: Generates deterministic results_track3.json and
four 300-DPI publication figures for Breakthroughs B3.1, B3.2, and B3.3.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from b3_1_qfi_uldm import run_b31
from b3_2_lifshitz_eotwash import run_b32
from b3_3_nanosphere_decoherence import run_b33

OUT_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def make_fig1_b31(b31: Dict[str, Any], out_path: Path) -> None:
    """Fig 1: B3.1 QFI rate vs dimensionless time x=2*gamma*T and N-scaling crossover."""
    land = b31["landscape"]
    curves = land["curves"]
    x = np.array(curves["x_grid"])
    sql_rate = np.array(curves["sql_rate_norm"])
    sss = land["sss_benchmarks"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel (a): Normalized Fisher rate g(x) = F_Q(T)/(T * N * Omega0^2 / (2*gamma))
    ax1.loglog(x, sql_rate, "k-", lw=2.2, label=r"SQL / CSS ($\xi_0^2 = 1$)")
    # GHZ at N=10, N=100 (illustrating Huelga identical peak at x=1/N)
    ax1.loglog(x, 10.0 * x * np.exp(-10.0 * x), color="#A63446", ls="--", lw=1.7, label="GHZ ($N=10$, same peak)")
    ax1.loglog(x, 100.0 * x * np.exp(-100.0 * x), color="#B07D2B", ls=":", lw=1.7, label="GHZ ($N=100$, same peak)")

    colors = {"xi2_0.1": "#124E78", "xi2_0.01": "#2B6E46", "xi2_0.001": "#6A4C93"}
    labels = {"xi2_0.1": r"SSS ($\xi_0^2=0.1$, 10 dB)", "xi2_0.01": r"SSS ($\xi_0^2=0.01$, 20 dB)", "xi2_0.001": r"SSS ($\xi_0^2=10^{-3}$, 30 dB)"}
    for key in ["xi2_0.1", "xi2_0.01", "xi2_0.001"]:
        b = sss[key]
        ax1.loglog(x, b["rate_curve"], color=colors[key], lw=2.0, label=labels[key])
        ax1.scatter([b["x_opt"]], [b["g_max"]], color=colors[key], s=32, zorder=5)

    ax1.axhline(1.0 / np.e, color="gray", ls="-.", lw=1.0, label=r"SQL max $= 1/e \approx 0.368$")
    ax1.axhline(1.0, color="#2B6E46", ls="-.", lw=1.0, label=r"Escher ceiling $= 1$ ($e\times$ SQL)")
    ax1.set_xlim(1e-3, 4.0)
    ax1.set_ylim(1e-3, 2.0)
    ax1.set_xlabel(r"Dimensionless Interrogation Time $x = 2\gamma_\phi T$")
    ax1.set_ylabel(r"Normalized Fisher Rate $g(x)$")
    ax1.set_title(r"(a) Optimal $T_{\mathrm{opt}}$ & Huelga–Escher $e$-Fold Ceiling")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): QFI Gain over SQL vs Atom Number N (free Markovian vs T_cap-limited)
    rows = land["n_scaling_rows"]
    n_arr = np.array([r["N"] for r in rows])
    ax2.loglog(n_arr, [r["qfi_gain_free_oat"] for r in rows], color="#124E78", lw=2.3, label=r"OAT SSS (free $T_{\mathrm{opt}}$, saturated $\leq e$)")
    ax2.loglog(n_arr, [r["qfi_gain_free_ghz"] for r in rows], color="#A63446", ls="--", lw=2.0, label=r"GHZ (free $T_{\mathrm{opt}}$, Huelga $=1\times$)")
    ax2.loglog(n_arr, [r["qfi_gain_capped_oat"] for r in rows], color="#2B6E46", lw=2.2, label=r"OAT SSS ($2\gamma_\phi T_{\mathrm{cap}}=0.02$, $m_\phi$-capped)")
    ax2.loglog(n_arr, [r["qfi_gain_capped_ghz"] for r in rows], color="#B07D2B", ls="-.", lw=2.0, label=r"GHZ ($2\gamma_\phi T_{\mathrm{cap}}=0.02$, collapse $N>50$)")
    ax2.axhline(np.e, color="gray", ls=":", lw=1.2)
    ax2.text(1.5e2, 3.05, r"Escher ceiling $e \approx 2.718$", fontsize=8.5, color="#333333")
    ax2.set_xlim(1e2, 1e8)
    ax2.set_ylim(0.5, 200.0)
    ax2.set_xlabel(r"Atom Number $N$")
    ax2.set_ylabel(r"QFI Rate Gain $R_{\mathrm{ent}} / R_{\mathrm{SQL}}$")
    ax2.set_title(r"(b) Entanglement Advantage vs. Restored $\sqrt{N}$ Ceiling")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2_b32(b32: Dict[str, Any], out_path: Path) -> None:
    """Fig 2: B3.2 Lifshitz Quantum-Classical Phase Map & Drude/Plasma Decomposition."""
    pm = b32["lifshitz_phase_boundary"]
    d_grid = np.array(pm["d_grid_um"])
    t_grid = np.array(pm["T_grid_K"])
    fcl_p = np.array(pm["f_cl_plasma_grid"])
    tqc = pm["T_qc_curve"]
    d_c = np.array([r["d_um"] for r in tqc])
    tqc_p = np.array([r["T_qc_plasma_K"] for r in tqc])
    tqc_d = np.array([r["T_qc_drude_K"] for r in tqc])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))

    # Panel (a): 2D Phase Boundary Heatmap
    dd, tt = np.meshgrid(d_grid, t_grid)
    pcm = ax1.pcolormesh(dd, tt, fcl_p, shading="auto", cmap="RdYlBu_r", vmin=0.0, vmax=1.0)
    cbar = fig.colorbar(pcm, ax=ax1, pad=0.02)
    cbar.set_label(r"Classical $n=0$ Fraction $f_{\mathrm{cl}} = P_{n=0}/P_C$ (Plasma)")

    ax1.loglog(d_c, tqc_p, "k-", lw=2.3, label=r"$T_{\mathrm{qc}}^{\mathrm{Plasma}}(d)$ ($f_{\mathrm{cl}}=0.5$)")
    ax1.loglog(d_c, tqc_d, "k--", lw=2.0, label=r"$T_{\mathrm{qc}}^{\mathrm{Drude}}(d)$ ($f_{\mathrm{cl}}=0.5$)")

    pts = [
        (12.5, 4.0, r"Sub-gap $(12.5\,\mu\mathrm{m}, 4\,\mathrm{K})$", (3.0, 1.5)),
        (35.0, 4.0, r"Cryo $(35\,\mu\mathrm{m}, 4\,\mathrm{K})$", (16.0, 1.2)),
        (35.0, 300.0, r"Room-T $(35\,\mu\mathrm{m}, 300\,\mathrm{K})$", (5.5, 160.0)),
        (58.0, 4.0, r"$(58\,\mu\mathrm{m}, 4\,\mathrm{K})$", (40.0, 0.45)),
    ]
    for dx, tx, lbl, xy_txt in pts:
        ax1.scatter([dx], [tx], c="white", edgecolors="black", s=50, zorder=8, clip_on=False)
        ax1.annotate(
            lbl, xy=(dx, tx), xytext=xy_txt,
            fontsize=7.8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.4", alpha=0.88),
            arrowprops=dict(arrowstyle="->", color="black", lw=0.9),
            zorder=7,
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.0, 100.0)
    ax1.set_ylim(0.1, 300.0)
    ax1.set_xlabel(r"Plate Separation $d\;[\mu\mathrm{m}]$")
    ax1.set_ylabel(r"Temperature $T\;[\mathrm{K}]$")
    ax1.set_title(r"(a) Quantum ($n\geq 1$) to Classical ($n=0$) Phase Boundary")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)

    # Panel (b): Pressure decomposition at 4 K and 300 K vs S=1, 58 um Yukawa
    kps = pm["key_operating_points"]
    d_4 = np.array([k["d_um"] for k in kps if k["T_K"] == 4.0])
    p_p_4 = np.array([k["P_C_plasma_Pa"] for k in kps if k["T_K"] == 4.0])
    p_d_4 = np.array([k["P_C_drude_Pa"] for k in kps if k["T_K"] == 4.0])
    p_p_300 = np.array([k["P_C_plasma_Pa"] for k in kps if k["T_K"] == 300.0])
    p_d_300 = np.array([k["P_C_drude_Pa"] for k in kps if k["T_K"] == 300.0])
    p_y = np.array([k["P_Yukawa_W_S1_58um_Pa"] for k in kps if k["T_K"] == 4.0])

    ax2.loglog(d_4, p_p_300, color="#A63446", lw=2.2, label=r"$300\,\mathrm{K}$ Plasma ($n=0$ dom.)")
    ax2.loglog(d_4, p_d_300, color="#A63446", ls="--", lw=1.9, label=r"$300\,\mathrm{K}$ Drude ($0.5\times$ $n=0$)")
    ax2.loglog(d_4, p_p_4, color="#124E78", lw=2.2, label=r"$4\,\mathrm{K}$ Plasma ($n\geq 1$ quantum)")
    ax2.loglog(d_4, p_d_4, color="#124E78", ls=":", lw=1.9, label=r"$4\,\mathrm{K}$ Drude")
    ax2.loglog(d_4, p_y, color="#2B6E46", lw=2.4, ls="-.", label=r"WEKK-SUT W-slab Yukawa ($S=1, 58\,\mu\mathrm{m}$)")
    ax2.axvline(35.0, color="gray", ls=":", lw=1.2)
    ax2.text(36.5, 2e-6, r"$35\,\mu\mathrm{m}$ gap", fontsize=8.5, color="0.3")
    ax2.set_xlim(1.0, 100.0)
    ax2.set_ylim(1e-11, 1e-2)
    ax2.set_xlabel(r"Plate Separation $d\;[\mu\mathrm{m}]$")
    ax2.set_ylabel(r"Pressure $|P|\;[\mathrm{Pa}]$")
    ax2.set_title(r"(b) Lifshitz Drude vs. Plasma & $58\,\mu\mathrm{m}$ Yukawa")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3_b32_eotwash(b32: Dict[str, Any], out_path: Path) -> None:
    """Fig 3: Raw 87-pt Eot-Wash Data.txt residuals + (ell, alpha) exclusion/upgrade limits."""
    ew = b32["eotwash_and_upgrades"]
    s_um = np.array(ew["s_mm"]) * 1000.0
    tau = np.array(ew["tau_fNm"])
    sig = np.array(ew["sig_fNm"])
    tau_w = np.array(ew["tau_wekk_58um_fNm"])
    idx_sort = np.argsort(s_um)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Panel (a): Raw 87-pt Eot-Wash torque residuals at short range <= 250 um
    mask = s_um[idx_sort] <= 250.0
    s_sub = s_um[idx_sort][mask]
    ax1.errorbar(
        s_sub, tau[idx_sort][mask], yerr=sig[idx_sort][mask],
        fmt="o", ms=3.8, color="#124E78", ecolor="#5A8AB0", elinewidth=1.0, capsize=2,
        label=r"Kapner et al. (2007) raw 87 pts ($r\leq 250\,\mu\mathrm{m}$)"
    )
    ax1.axhline(0.0, color="black", lw=1.0, ls="-")
    dchi2_w = ew["wekk_sut_S1_58um"]["dchi2_vs_min"]
    ax1.plot(s_sub, tau_w[idx_sort][mask], color="#A63446", lw=2.2,
             label=r"WEKK-SUT ($S=1, 58\,\mu\mathrm{m}$, $\Delta\chi^2=" + f"{dchi2_w:.3f}" + r"$)")
    ax1.set_xlim(50.0, 250.0)
    ax1.set_ylim(-0.06, 0.13)
    ax1.set_xlabel(r"Separation $s\;[\mu\mathrm{m}]$")
    ax1.set_ylabel(r"Residual Torque $\tau\;[\mathrm{fN\cdot m}]$")
    ax1.set_title(r"(a) Raw SHA-256 Eöt-Wash Residuals vs. $3.4\,\mathrm{meV}$ Signal")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    # Panel (b): (ell, alpha_95) landscape: Kapner87, Lee2020, 4K 35um Torsion, Levitated Microspheres
    prof = ew["profile_grid"]
    ell_p = np.array([r["ell_um"] for r in prof if 20.0 <= r["ell_um"] <= 150.0])
    alp_kap = np.array([r["alpha_95_abs"] for r in prof if 20.0 <= r["ell_um"] <= 150.0])
    tew_386 = (38.6**2) * np.exp(-52.0 / 38.6)
    ell_dense = np.geomspace(20.0, 150.0, 120)
    alp_lee = tew_386 / ((ell_dense**2) * np.exp(-52.0 / ell_dense))
    alp_4k35 = (tew_386 / ((ell_dense**2) * np.exp(-35.0 / ell_dense))) / np.sqrt(75.0)

    ax2.loglog(ell_p, alp_kap, color="#124E78", lw=2.1, label=r"Kapner 87-pt ($r_{\min}=56.7\,\mu\mathrm{m}$)")
    ax2.loglog(ell_dense, alp_lee, color="#A63446", lw=2.3, label=r"Lee et al. (2020) $52\,\mu\mathrm{m}$ 95% CL")
    ax2.loglog(ell_dense, alp_4k35, color="#2B6E46", lw=2.3, ls="--", label=r"$4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ W-Shielded (fixed-$Q$)")

    # Levitated microsphere empirical bounds
    lev = ew["levitated_sphere_benchmarks"]
    ax2.scatter([r["ell_um"] for r in lev], [r["alpha_95"] for r in lev],
                marker="s", s=45, color="#B07D2B", zorder=6,
                label="Levitated microspheres (Rider '16, Blakemore '21)")

    # Mark WEKK-SUT S=1, 58 um point
    ax2.scatter([58.0], [0.25], marker="*", s=160, color="#2B6E46", edgecolors="black", zorder=8,
                label=r"WEKK-SUT $S=1$, $58\,\mu\mathrm{m}$ ($3.4\,\mathrm{meV}$)")

    ax2.set_xlim(15.0, 160.0)
    ax2.set_ylim(1e-2, 5e8)
    ax2.set_xlabel(r"Yukawa Range $\ell\;[\mu\mathrm{m}]$")
    ax2.set_ylabel(r"95% CL Coupling Bound $|\alpha|$")
    ax2.set_title(r"(b) Short-Range Constraints vs. $4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ Reach")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4_b33(b33: Dict[str, Any], out_path: Path) -> None:
    """Fig 4: B3.3 Nanosphere Lindblad decoherence budget & MWI vs torsion showdown."""
    sd = b33["showdown"]
    scens = sd["scenarios"]
    d_rows = sd["distance_scan"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))

    # Panel (a): Scenario Decoherence Breakdown (log10 Gamma_tot and components)
    scen_keys = [
        ("S1_cryo_dark_drop_0p2s_dx50nm", "Cryo Dark\n50 nm, 0.2 s"),
        ("S2_cryo_dark_XHV_1um_levitated", "Cryo Dark\n1 $\\mu$m, $10^{-12}$ Pa"),
        ("S5_cryo_single_charge_35um", "Cryo Charged\n($n_q=1$)"),
        ("S7_short_gap_5um_vib_isolated", "Short Gap\n5 $\\mu$m (iso)"),
        ("S4_room_temp_35um", "Room Temp\n300 K"),
        ("S3_cryo_laser_heated_500K", "Laser Heated\n$T_{\\mathrm{int}}=500$ K"),
    ]
    x_pos = np.arange(len(scen_keys))
    w = 0.20
    g_gas = [max(scens[k]["rates_s_inv"]["Gamma_gas"], 1e-10) for k, _ in scen_keys]
    g_bb = [max(scens[k]["rates_s_inv"]["Gamma_bb_total"], 1e-10) for k, _ in scen_keys]
    g_jn = [max(scens[k]["rates_s_inv"]["Gamma_jn_charge"] + scens[k]["rates_s_inv"]["Gamma_patch_jn"] + scens[k]["rates_s_inv"]["Gamma_cp_vib"], 1e-10) for k, _ in scen_keys]
    g_tot = [max(scens[k]["rates_s_inv"]["Gamma_total"], 1e-10) for k, _ in scen_keys]

    ax1.bar(x_pos - 1.5 * w, g_gas, width=w, color="#124E78", label="Gas collisions")
    ax1.bar(x_pos - 0.5 * w, g_bb, width=w, color="#A63446", label="Blackbody (sc/abs/em)")
    ax1.bar(x_pos + 0.5 * w, g_jn, width=w, color="#B07D2B", label="Near-field JN/patch/CP")
    ax1.bar(x_pos + 1.5 * w, g_tot, width=w, color="#2B6E46", label="Total $\\Gamma_{\\mathrm{dec}}$")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-8, 5e8)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels([lbl for _, lbl in scen_keys], fontsize=7.6)
    ax1.set_ylabel(r"Decoherence Rate $\Gamma\;[\mathrm{s}^{-1}]$")
    ax1.set_title(r"(a) Lindblad Decoherence Budget ($R=100\,\mathrm{nm}$ $\mathrm{SiO}_2$)")
    ax1.grid(True, axis="y", which="both", alpha=0.25)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): Yukawa alpha_95 reach vs separation/range ell = d
    d_arr = np.array([r["d_um"] for r in d_rows])
    ax2.loglog(d_arr, [r["alpha95_MWI_S1_ell_eq_d"] for r in d_rows],
               color="#124E78", lw=2.2, label=r"Cryo Dark MWI ($50\,\mathrm{nm}, 0.2\,\mathrm{s}$)")
    ax2.loglog(d_arr, [r["alpha95_MWI_S5_ell_eq_d"] for r in d_rows],
               color="#2B6E46", lw=2.3, label=r"Cryo Dark MWI ($1\,\mu\mathrm{m}$, vib-iso)")
    ax2.loglog(d_arr, [r["alpha95_Lee2020_ell_eq_d"] for r in d_rows],
               color="#A63446", ls="--", lw=2.0, label=r"Lee et al. (2020) $52\,\mu\mathrm{m}$ Torsion")
    ax2.loglog(d_arr, [r["alpha95_4K35_ell_eq_d"] for r in d_rows],
               color="#B07D2B", ls="-.", lw=2.1, label=r"$4\,\mathrm{K}$ $35\,\mu\mathrm{m}$ Torsion (fixed-$Q$)")

    # Also plot Laser-heated S3 point at 35 um
    s3_a95 = scens["S3_cryo_laser_heated_500K"]["metrology"]["alpha_95_MWI_1e5s"]
    ax2.scatter([58.0], [s3_a95], color="#A63446", marker="X", s=70, zorder=7,
                label=r"Laser-heated MWI ($500\,\mathrm{K}$, loses!)")
    ax2.scatter([58.0], [0.25], color="#2B6E46", marker="*", s=150, edgecolors="black", zorder=8,
                label=r"WEKK-SUT $S=1, 58\,\mu\mathrm{m}$")

    ax2.axvspan(1.0, 15.0, color="gray", alpha=0.12, label=r"Planar-torsion gap wall ($d<15\,\mu\mathrm{m}$)")
    ax2.set_xlim(1.0, 100.0)
    ax2.set_ylim(1e-5, 1e4)
    ax2.set_xlabel(r"Source-Sensor Gap & Target Range $\ell = d\;[\mu\mathrm{m}]$")
    ax2.set_ylabel(r"95% CL Yukawa Reach $\alpha_{95}$ ($10^5\,\mathrm{s}$)")
    ax2.set_title(r"(b) Quantum MWI vs. Classical Torsion Balances")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    b31 = run_b31()
    b32 = run_b32()
    b33 = run_b33()

    results = {
        "track": "track3_metrology",
        "b3_1_qfi_uldm": b31,
        "b3_2_lifshitz_eotwash": b32,
        "b3_3_nanosphere_decoherence": b33,
    }
    json_path = OUT_DIR / "results_track3.json"
    json_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved {json_path} ({json_path.stat().st_size:,} bytes)")

    figs = [
        (make_fig1_b31, b31, OUT_DIR / "fig1_b31_qfi_entanglement_ceiling.png"),
        (make_fig2_b32, b32, OUT_DIR / "fig2_b32_lifshitz_phase_boundary.png"),
        (make_fig3_b32_eotwash, b32, OUT_DIR / "fig3_b32_eotwash_realdata_bounds.png"),
        (make_fig4_b33, b33, OUT_DIR / "fig4_b33_nanosphere_decoherence.png"),
    ]
    for fn, data, fpath in figs:
        fn(data, fpath)
        print(f"Generated {fpath.name} ({fpath.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
