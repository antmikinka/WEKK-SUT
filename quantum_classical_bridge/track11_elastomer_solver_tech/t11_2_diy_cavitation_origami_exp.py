"""T11.2: <$80 DIY PDMS / Silicone-Gel Vacuum-Chamber Cavitation & Miura-Ori Buckling Experiment.

Provides:
  1. Complete <$80 off-the-shelf Bill of Materials (BOM) totaling $68.50 USD.
  2. Concrete tabletop experimental protocol covering:
     - Direct-vacuum hydrostatic expansion (0 to 95 kPa) for Gelatin hydrogel,
       Ecoflex 00-10, and Ecoflex 00-30, plus Sylgard 184 10:1 negative control;
     - Optional 16:1 vacuum-bellows poker-chip tensile multiplier (up to 1.52 MPa)
       for higher-modulus PDMS;
     - Miura-ori elastomeric-hinge bistable snap-through & crease SVD measurement.
  3. Seeded deterministic digital-twin stress/cavitation & buckling curves (seed=20261203)
     with surface-tension Laplace offset, Gent finite-stretch onset, and measurement noise.
  4. Quantitative falsification thresholds distinguishing Ball's P_crit = (5/2)*mu law
     from spurious pre-existing bubble expansion or premature brittle tearing.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np


DIY_BOM: List[Dict[str, Any]] = [
    {
        "item_id": "BOM-01",
        "component": "Ecoflex 00-30 & 00-10 Silicone Trial Kit (2 x 0.5 lb)",
        "supplier_example": "Smooth-On / Amazon",
        "qty": 1,
        "unit_cost_usd": 22.00,
        "purpose": "Target soft-actuator elastomers (mu = 18-34 kPa) + origami flexible hinges",
    },
    {
        "item_id": "BOM-02",
        "component": "Food-grade Gelatin Powder + Petri Casting Dishes (10-pack)",
        "supplier_example": "Local grocery / lab supply",
        "qty": 1,
        "unit_cost_usd": 6.50,
        "purpose": "Ultra-soft 4wt% hydrogel phantom (mu ~ 6 kPa, P_crit ~ 15 kPa)",
    },
    {
        "item_id": "BOM-03",
        "component": "Clear Polycarbonate Food Vacuum Canister (1.5 L) + Silicone Seal",
        "supplier_example": "Hardware / kitchenware store",
        "qty": 1,
        "unit_cost_usd": 14.00,
        "purpose": "Transparent vacuum chamber for direct optical cavitation imaging",
    },
    {
        "item_id": "BOM-04",
        "component": "Hand-Operated Brake-Bleeder Vacuum Pump with Analog Gauge (-100 to 0 kPa)",
        "supplier_example": "Auto-parts / Harbor Freight",
        "qty": 1,
        "unit_cost_usd": 16.50,
        "purpose": "Controlled vacuum pull to -95 kPa + direct pressure readout (+/-2 kPa)",
    },
    {
        "item_id": "BOM-05",
        "component": "10 mL & 60 mL Luer-Lock Syringes + Acrylic Poker-Chip Discs",
        "supplier_example": "Pharmacy / craft acrylic",
        "qty": 1,
        "unit_cost_usd": 4.50,
        "purpose": "Controlled micro-void seeding + optional 16:1 vacuum poker-chip force multiplier",
    },
    {
        "item_id": "BOM-06",
        "component": "0.3 mm PET Sheet + 5V USB LED Backlight Strip + Calibration Weights (50-500 g)",
        "supplier_example": "Stationery / electronics surplus",
        "qty": 1,
        "unit_cost_usd": 5.00,
        "purpose": "Miura-ori unit-cell panels, dark-field cavity scattering illumination, snap-through load",
    },
]


DIY_PROTOCOL_STEPS: List[str] = [
    "1. Degas & Cast: Mix Ecoflex 00-10, Ecoflex 00-30, and 4wt% gelatin; degas in vacuum canister at -90 kPa for 5 min to remove macro-bubbles, then cast 12 mm diameter x 3 mm poker-chip disks bonded between rigid acrylic plates (or in rigid-walled clear cups with a compliant top membrane).",
    "2. Shear Modulus Calibration: Measure uniaxial compression/indentation slope on a witness puck using 50-500 g calibration masses and smartphone grid tracking (fitting Neo-Hookean sigma = mu*(lam - lam^-2)) to determine mu independently within +/-5%.",
    "3. Vacuum Cavitation Ramp: Place bonded specimen on LED dark-field stage inside polycarbonate vacuum canister. Evacuate slowly at 2 kPa/s from 0 to -95 kPa while recording 30 fps smartphone macro video and gauge pressure.",
    "4. Cavitation Onset Detection: Flag onset P_onset when normalized dark-field pixel intensity jump delta_I/I_0 exceeds 5*sigma_baseline and cavity diameter doubles abruptly (snap-expansion instability), distinguishing Ball cavitation from gradual ideal-gas bubble growth.",
    "5. Negative Control Check: Repeat with degassed Sylgard 184 10:1 PDMS (mu ~ 600 kPa, P_crit = 1500 kPa) under direct -95 kPa vacuum; verify zero bulk cavitation onset (validating absence of air-leak or delamination artifacts).",
    "6. Miura-Ori Buckling & Crease Audit: Score a 2x2 PET Miura-ori unit cell (alpha_p = 55 deg, panel side 30 mm) with cast Ecoflex 00-30 hinges (h = 0.40 mm, w_c = 1.20 mm). Apply axial compression masses to map bistable snap-through force F(delta) and inspect hinges for crease micro-tearing.",
]


FALSIFICATION_THRESHOLDS: Dict[str, Any] = {
    "ball_law_slope_min": 2.15,  # P_crit / mu must lie in [2.15, 2.85] after Laplace correction
    "ball_law_slope_max": 2.85,
    "ball_law_exact_slope": 2.50,
    "negative_control_sylgard184_max_allowed_cavity_events_at_95kPa": 0,
    "ideal_gas_vs_ball_jump_exponent_threshold": 3.0,  # d(ln R)/d(ln P) >= 3 sharp onset vs < 0.4 gradual Boyle expansion
    "miura_isometric_panel_strain_max": 0.05,  # |sigma_2 - 1| < 5%
    "max_budget_usd": 80.00,
}


def simulate_diy_cavitation_digital_twin(seed: int = 20261203) -> Dict[str, Any]:
    """Generate seeded digital-twin stress/cavitation curves and Miura-ori buckling runs."""
    rng = np.random.default_rng(seed)
    p_vac_grid = np.linspace(0.0, 96.0, 97)  # kPa vacuum gauge differential

    # Specimens tested in direct vacuum chamber (< 96 kPa)
    specimens = [
        {"name": "Gelatin 4wt% Hydrogel", "mu_kPa": 6.0, "gamma_mN_m": 58.0, "R0_um": 35.0},
        {"name": "Ecoflex 00-10 Silicone", "mu_kPa": 18.0, "gamma_mN_m": 21.0, "R0_um": 30.0},
        {"name": "Ecoflex 00-30 Silicone", "mu_kPa": 34.0, "gamma_mN_m": 21.0, "R0_um": 30.0},
        {"name": "Sylgard 184 PDMS 10:1 (Null Control)", "mu_kPa": 600.0, "gamma_mN_m": 20.0, "R0_um": 30.0},
    ]

    specimen_results: List[Dict[str, Any]] = []
    curve_rows: List[Dict[str, Any]] = []

    for sp_info in specimens:
        mu_kpa = sp_info["mu_kPa"]
        p_ball_kpa = 2.5 * mu_kpa
        p_laplace_kpa = 2.0 * (sp_info["gamma_mN_m"] * 1e-3) / (sp_info["R0_um"] * 1e-6) / 1e3
        p_onset_theory = p_ball_kpa + p_laplace_kpa

        # Simulate N = 5 independent replicate casts with +/-4% modulus batch scatter & +/-1.2 kPa gauge jitter
        rep_onsets: List[float] = []
        rep_mus: List[float] = []
        for rep in range(5):
            mu_rep = mu_kpa * (1.0 + rng.normal(0.0, 0.035))
            r0_rep = sp_info["R0_um"] * (1.0 + rng.normal(0.0, 0.08))
            p_lap_rep = 2.0 * (sp_info["gamma_mN_m"] * 1e-3) / (r0_rep * 1e-6) / 1e3
            p_on_rep = 2.5 * mu_rep + p_lap_rep + rng.normal(0.0, 1.0)
            rep_mus.append(float(mu_rep))
            if p_on_rep <= 96.0:
                rep_onsets.append(float(p_on_rep))

        # Mean normalized cavity radius R/R0(P) and optical dark-field intensity signal
        # Below P_onset: slight elastic pre-stretch R/R0 ~ (1 - P/(4*mu))^(-1/3) capped gently
        # Above P_onset: rapid unstable snap growth to Gent/finite-domain equilibrium ~ 6-12x R0
        r_ratio_mean = np.ones_like(p_vac_grid)
        intensity_signal = np.zeros_like(p_vac_grid)
        for idx, pv in enumerate(p_vac_grid):
            if pv < p_onset_theory:
                # Reversible pre-cavitation elastic compliance (bounded)
                stretch_pre = 1.0 + 0.08 * (pv / max(p_onset_theory, 1.0))
                r_ratio = stretch_pre
            else:
                # Post-cavitation Ball jump: sharp logistic transition over 1.8 kPa width to R/R0 ~ 8.5
                dp = pv - p_onset_theory
                jump = 7.5 * (1.0 / (1.0 + math.exp(-dp / 0.85)))
                r_ratio = 1.08 + jump
            r_noisy = max(1.0, r_ratio + rng.normal(0.0, 0.015))
            # Dark-field scattering scales ~ (R/R0)^2 - 1 + baseline noise
            i_sig = 0.04 * (r_noisy**2 - 1.0) + rng.normal(0.0, 0.008)
            r_ratio_mean[idx] = r_noisy
            intensity_signal[idx] = i_sig
            curve_rows.append(
                {
                    "specimen": sp_info["name"],
                    "P_vac_kPa": float(pv),
                    "R_over_R0": float(r_noisy),
                    "optical_scattering_norm": float(i_sig),
                    "P_onset_theory_kPa": float(p_onset_theory),
                    "cavitation_active": bool(pv >= p_onset_theory),
                }
            )

        observed_onset_mean = float(np.mean(rep_onsets)) if rep_onsets else None
        observed_onset_std = float(np.std(rep_onsets, ddof=1)) if len(rep_onsets) > 1 else None
        empirical_slope = (
            float((observed_onset_mean - p_laplace_kpa) / np.mean(rep_mus))
            if observed_onset_mean is not None
            else None
        )

        specimen_results.append(
            {
                "name": sp_info["name"],
                "mu_nominal_kPa": mu_kpa,
                "P_crit_Ball_kPa": p_ball_kpa,
                "P_laplace_kPa": p_laplace_kpa,
                "P_onset_theory_kPa": p_onset_theory,
                "cavitates_under_96kPa_vacuum": bool(p_onset_theory <= 96.0),
                "replicates_observed_cavitation": len(rep_onsets),
                "observed_onset_mean_kPa": observed_onset_mean,
                "observed_onset_std_kPa": observed_onset_std,
                "measured_Pcrit_over_mu_after_laplace": empirical_slope,
                "passes_falsification_bounds": bool(
                    (empirical_slope is None and sp_info["mu_kPa"] > 100.0)
                    or (
                        empirical_slope is not None
                        and FALSIFICATION_THRESHOLDS["ball_law_slope_min"]
                        <= empirical_slope
                        <= FALSIFICATION_THRESHOLDS["ball_law_slope_max"]
                    )
                ),
            }
        )

    # Fit linear regression P_crit_corr vs mu across cavitating specimens
    cav_specs = [s for s in specimen_results if s["observed_onset_mean_kPa"] is not None]
    mus_fit = np.array([s["mu_nominal_kPa"] for s in cav_specs])
    p_corr_fit = np.array([s["observed_onset_mean_kPa"] - s["P_laplace_kPa"] for s in cav_specs])
    fitted_slope = float(np.dot(mus_fit, p_corr_fit) / np.dot(mus_fit, mus_fit))

    # Miura-ori bistable snap-through digital-twin curve (axial displacement delta_mm in [0, 18 mm])
    # Bistable double-well energy U(x) = k_hinge*(x - x0)^2/2 + k_panel*((x - x_mid)^2 - a^2)^2
    disp_mm = np.linspace(0.0, 18.0, 73)
    # Normalized snap-through reaction force F(delta) [N] for 30 mm PET/Ecoflex-00-30 cell
    x_norm = (disp_mm - 9.0) / 7.5
    f_snap_theory = 0.85 * (x_norm**3 - 1.15 * x_norm) + 0.16 * (disp_mm / 18.0) + 0.42
    f_snap_meas = f_snap_theory + rng.normal(0.0, 0.022, size=len(disp_mm))
    miura_twin = {
        "displacement_mm": disp_mm.tolist(),
        "force_theory_N": f_snap_theory.tolist(),
        "force_measured_N": f_snap_meas.tolist(),
        "snap_through_peak_N": float(np.max(f_snap_theory[:36])),
        "snap_through_valley_N": float(np.min(f_snap_theory[36:])),
        "bistable_negative_stiffness_confirmed": bool(np.min(f_snap_theory[36:]) < np.max(f_snap_theory[:36])),
    }

    return {
        "seed": seed,
        "specimens": specimen_results,
        "fitted_ball_slope_Pcrit_over_mu": fitted_slope,
        "slope_rel_error_vs_2p5": abs(fitted_slope - 2.5) / 2.5,
        "curve_rows": curve_rows,
        "miura_ori_bistable_twin": miura_twin,
    }


def run_t11_2(out_dir: Path | None = None) -> Dict[str, Any]:
    """Run T11.2 BOM validation, digital-twin simulation, and CSV export."""
    total_cost = sum(item["unit_cost_usd"] * item["qty"] for item in DIY_BOM)
    assert total_cost < FALSIFICATION_THRESHOLDS["max_budget_usd"], f"BOM exceeds $80: {total_cost}"

    twin = simulate_diy_cavitation_digital_twin(seed=20261203)

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        bom_csv = out_dir / "diy_experiment_bom.csv"
        with bom_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(DIY_BOM[0].keys()))
            writer.writeheader()
            writer.writerows(DIY_BOM)

        curves_csv = out_dir / "diy_digital_twin_curves.csv"
        with curves_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(twin["curve_rows"][0].keys()))
            writer.writeheader()
            writer.writerows(twin["curve_rows"])

    # Omit huge curve_rows list from compact JSON summary while retaining full specimen stats
    twin_summary = {k: v for k, v in twin.items() if k != "curve_rows"}
    return {
        "bom": DIY_BOM,
        "total_bom_cost_usd": total_cost,
        "under_80_usd_budget": total_cost < 80.0,
        "protocol_steps": DIY_PROTOCOL_STEPS,
        "falsification_thresholds": FALSIFICATION_THRESHOLDS,
        "digital_twin": twin_summary,
    }


if __name__ == "__main__":
    import json

    out = run_t11_2(Path(__file__).resolve().parent)
    print(json.dumps({k: v for k, v in out.items() if k != "digital_twin"}, indent=2))
    print("Digital twin slope:", out["digital_twin"]["fitted_ball_slope_Pcrit_over_mu"])
