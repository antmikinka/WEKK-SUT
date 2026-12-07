"""S12.1: Cryo-Optical Million-Qubit I/O Architecture Simulator (SYS-12).

Integrates read-only anchors from:
  - Paper Q10 / Track 10: 4.2 K Standard AQFP (12 zJ chip, 16.9 aJ wall-plug, COP_real^-1 = 1408.6)
    and 20 mK Reversible AQFP (0.0232 zJ chip, 11.6 fJ wall-plug, COP_real^-1 = 5e8).
  - Paper Q8 / Track 8 (T8.1): 500 nm Si3N4 Kovacic-SUSY nu=1 coupler (-109.57 dB at 1550 nm)
    and nu=2->1 SUSY mode-MUX (97.19% TE1 drop, -30.26 dB TE0 crosstalk).
  - Paper Q8 / Track 8 (T8.2) & Paper Q4: 4.2 K 10 GHz YIG Chern readout isolator
    (|c1|=1: S21 = -0.73 dB, ISO = 87.20 dB clean / 87.17 dB 3-rod defect; |c1|=2: 45.73 dB).

Models:
  1. Stage-by-stage dilution-refrigerator heat load budget (50 K, 4.2 K, 800 mK, 100 mK, 20 mK)
     in mW/channel, mW/qubit, and total wall-plug kW across N_q = 10^2 .. 10^6 qubits.
  2. Honest 4.2 K electro-optic Pockels modulator accounting (TFLN-on-Si3N4 MZM vs.
     cryo-BTO-on-Si3N4 resonant modulator, V_pi*L, capacitive switching 0.5*C*V^2, optical IL,
     and photodiode bias vs. AQFP logic and passive permanent-magnet YIG Chern isolator).
  3. Optical shot + RIN + TIA thermal + multipath-interference (MPI) BER link budget.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import sympy as sp
from scipy.special import erfc

# CODATA 2018/2022 exact SI constants
H_PLANCK = 6.62607015e-34
HBAR_SI = 1.054571817e-34
C_LIGHT = 299792458.0
K_B_SI = 1.380649e-23
Q_E_SI = 1.602176634e-19

# Read-only anchor constants from Track 8 & Track 10
ANCHOR_Q8_PT_R_DB = -109.56559780000275
ANCHOR_Q8_PT_WORST_CBAND_DB = -76.41228084926881
ANCHOR_Q8_LINEAR_R_DB = -34.67
ANCHOR_Q8_ABRUPT_R_DB = -21.11
ANCHOR_Q8_MUX_DROP = 0.9718632727244029
ANCHOR_Q8_MUX_XT_DB = -30.259213964063242
ANCHOR_Q8_YIG_S21_DB = -0.7252990413189504
ANCHOR_Q8_YIG_ISO_DB = 87.19798322011702
ANCHOR_Q10_AQFP_4K_CHIP_ZJ = 12.0
ANCHOR_Q10_AQFP_4K_WALL_AJ = 16.902857142857142
ANCHOR_Q10_AQFP_4K_INVCOP = 1408.5714285714284
ANCHOR_Q10_AQFP_20MK_CHIP_ZJ = 0.023235082702525004
ANCHOR_Q10_AQFP_20MK_WALL_FJ = 11.6175413512625
ANCHOR_Q10_AQFP_20MK_INVCOP = 5.0e8


def verify_s12_1_sympy() -> Dict[str, Any]:
    """Symbolically prove cryo-optical wall-plug, Pockels E/O, MPI, and BER identities."""
    # 1. Carnot + 2nd-law cryocooler wall-plug penalty: P_wall = P_cold * (T_h - T_c)/(T_c * eta_2)
    P_cold, Th, Tc, eta2 = sp.symbols("P_cold Th Tc eta2", positive=True)
    cop_real = eta2 * Tc / (Th - Tc)
    res_wall_plug = sp.simplify(P_cold / cop_real - P_cold * (Th - Tc) / (Tc * eta2))

    # 2. Capacitive NRZ modulator switching energy per bit (50% transition probability, C*V^2/4)
    # and half-wave Pockels voltage V_pi * L = lambda * g / (n_e^3 * r_eff * Gamma)
    C_mod, V_pp, lam, g_gap, n_e, r_eff, Gamma_eo, L_mod = sp.symbols(
        "C_mod V_pp lam g_gap n_e r_eff Gamma_eo L_mod", positive=True
    )
    V_pi = lam * g_gap / (n_e**3 * r_eff * Gamma_eo * L_mod)
    res_vpi_L = sp.simplify(V_pi * L_mod - lam * g_gap / (n_e**3 * r_eff * Gamma_eo))
    E_bit_nrz = sp.Rational(1, 4) * C_mod * V_pp**2
    # Express V_pp = alpha_drv * V_pi => E_bit = (1/4) * C_L * L_mod * alpha_drv^2 * (V_pi*L)^2 / L_mod^2
    C_per_L, alpha_drv, VpiL = sp.symbols("C_per_L alpha_drv VpiL", positive=True)
    E_bit_scaled = sp.Rational(1, 4) * (C_per_L * L_mod) * (alpha_drv * VpiL / L_mod) ** 2
    res_mod_length_scaling = sp.simplify(
        E_bit_scaled - sp.Rational(1, 4) * C_per_L * alpha_drv**2 * VpiL**2 / L_mod
    )

    # 3. Optical fiber vs coax conduction ratio: (A_fib / A_coax) * (int_k_fib / int_k_coax)
    A_f, A_c, L_f, L_c, K_f, K_c = sp.symbols("A_f A_c L_f L_c K_f K_c", positive=True)
    Q_f = (A_f / L_f) * K_f
    Q_c = (A_c / L_c) * K_c
    res_cond_ratio = sp.simplify((Q_f / Q_c) - (A_f * L_c * K_f) / (A_c * L_f * K_c))

    # 4. Optical SNR / Q-factor with Shot + RIN + Thermal + Laser-Feedback/MPI Penalty
    I_ph, q_e, B, RIN0, sigma_th_sq, R_refl, R_coh_crit, K_fb = sp.symbols(
        "I_ph q_e B RIN0 sigma_th_sq R_refl R_coh_crit K_fb", positive=True
    )
    # Coherent dual-reflection MPI (2*R_refl^2) + external-cavity feedback RIN above coherence-collapse threshold
    RIN_eff = RIN0 + K_fb * (R_refl / R_coh_crit) ** 2
    sigma_shot_sq = 2 * q_e * I_ph * B
    sigma_rin_sq = RIN_eff * I_ph**2 * B
    sigma_mpi_sq = 2 * R_refl**2 * I_ph**2
    Q_opt = I_ph / sp.sqrt(sigma_shot_sq + sigma_rin_sq + sigma_th_sq + sigma_mpi_sq)
    # High-power asymptotic Q-ceiling limited by effective RIN and MPI:
    Q_ceil_sq = sp.simplify(sp.limit(Q_opt**2, I_ph, sp.oo))
    res_q_ceil = sp.simplify(Q_ceil_sq - 1 / (RIN_eff * B + 2 * R_refl**2))

    # 5. Multiplexed fiber reduction factor: N_fib = N_q / (N_WDM * N_mode * M_TDM)
    N_q, N_wdm, N_mode, M_tdm = sp.symbols("N_q N_wdm N_mode M_tdm", positive=True)
    res_mux_conservation = sp.simplify(
        (N_q / (N_wdm * N_mode * M_tdm)) * (N_wdm * N_mode * M_tdm) - N_q
    )

    residuals = {
        "cryo_wall_plug_identity": str(res_wall_plug),
        "pockels_vpi_L_identity": str(res_vpi_L),
        "modulator_capacitive_1_over_L": str(res_mod_length_scaling),
        "fiber_vs_coax_conduction_ratio": str(res_cond_ratio),
        "optical_Q_rin_mpi_ceiling": str(res_q_ceil),
        "wdm_susy_tdm_conservation": str(res_mux_conservation),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in S12.1: {residuals}")
    return {"all_zero_residuals": all_zero, "residuals": residuals}


# ---------------------------------------------------------------------------
# 1. Stage-by-Stage Thermal Conduction & Dilution-Refrigerator Heat Budget
# ---------------------------------------------------------------------------

# Thermal conductivity integrals int_{T_C}^{T_H} kappa(T) dT [W/m]
# Calibrated to standard NIST/CryoComp material tables for SS304, CuNi, NbTi, and fused silica (SiO2)
STAGE_CONDUCTION_INTEGRALS_W_M = {
    "300K_to_50K": {"T_hot": 300.0, "T_cold": 50.0, "SS304": 3100.0, "CuNi": 4200.0, "SiO2": 290.0},
    "50K_to_4p2K": {"T_hot": 50.0, "T_cold": 4.2, "SS304": 150.0, "CuNi": 240.0, "SiO2": 13.0},
    "4p2K_to_800mK": {"T_hot": 4.2, "T_cold": 0.8, "NbTi": 0.24, "CuNi": 1.85, "SiO2": 0.14},
    "800mK_to_100mK": {"T_hot": 0.8, "T_cold": 0.1, "NbTi": 0.015, "CuNi": 0.12, "SiO2": 0.012},
    "100mK_to_20mK": {"T_hot": 0.1, "T_cold": 0.02, "NbTi": 0.0012, "CuNi": 0.011, "SiO2": 0.0011},
}

# Realistic Dilution Refrigerator + Pulse-Tube Cryocooler stage capacities (Bluefors XLD-1000 class)
DR_STAGE_CAPACITIES_MW = {
    "50K": 40000.0,   # 40 W (2x PT420/425 first stage)
    "4.2K": 2000.0,   # 2.0 W (PT420 second stage)
    "800mK": 40.0,    # 40 mW (Still)
    "100mK": 0.50,    # 500 uW (Cold plate)
    "20mK": 0.020,    # 20 uW (Mixing chamber continuous lift)
}

# Realistic Cryocooler wall-plug penalty factors (inv_COP = W_wall / W_cold)
# Consistent with Track 10 at 4.2 K (1408.6) and 20 mK (5e8)
STAGE_REAL_INVCOP = {
    "50K": 25.0,
    "4.2K": ANCHOR_Q10_AQFP_4K_INVCOP,   # 1408.57
    "800mK": 1.2e4,
    "100mK": 1.5e6,
    "20mK": ANCHOR_Q10_AQFP_20MK_INVCOP, # 5.0e8
}


def compute_pockels_modulator_accounting() -> Dict[str, Any]:
    """Honest electro-optic Pockels V_pi, capacitance, switching energy & 4.2 K heating audit."""
    lam_um = 1.55
    # Material options on 500 nm Si3N4 photonics (since bare Si3N4 has chi^(2) = 0!)
    configs = [
        {
            "name": "Si3N4_Bare_Kerr_Or_ThermoOptic",
            "feasible_at_4K_GHz": False,
            "reason": "Amorphous Si3N4 has zero bulk Pockels chi^(2); thermo-optic heaters dissipate >5 mW/pi at ms speed (unacceptable at 4.2 K).",
            "V_pi_V": None,
            "L_mm": None,
            "C_fF": None,
            "E_mod_fJ_bit": None,
        },
        {
            "name": "TFLN_on_Si3N4_MZM_4K",
            "feasible_at_4K_GHz": True,
            "n_e": 2.138,
            "r_eff_pm_V": 28.5,          # ~7% cryo reduction of LiNbO3 r33 (30.8 pm/V -> 28.5 pm/V at 4.2 K)
            "Gamma_eo": 0.42,            # Hybrid Si3N4/TFLN optical overlap factor
            "g_gap_um": 3.5,             # Electrode gap to avoid plasmonic metal loss
            "L_mm": 12.0,                # Active push-pull MZM length
            "C_per_mm_fF": 38.0,         # Travelling-wave / segmented capacitor
            "drive_ratio_Vpp_over_Vpi": 0.80,
            "optical_IL_dB": 2.6,
            "optical_in_uW": 100.0,
            "bitrate_Gbps": 1.0,
        },
        {
            "name": "BTO_on_Si3N4_Resonant_4K",
            "feasible_at_4K_GHz": True,
            "n_e": 2.28,
            "r_eff_pm_V": 135.0,         # Cryo BTO drops from ~923 pm/V (300 K) to ~100-150 pm/V (4.2 K, Eltes et al.)
            "Gamma_eo": 0.38,            # Hybrid Si3N4/BTO mode overlap
            "g_gap_um": 3.0,
            "L_mm": 0.40,                # 400 um racetrack ring resonator circumference (Finesse ~ 150)
            "cavity_finesse_enhancement": 32.0,  # Resonant cavity enhancement of phase shift -> V_pp_eff = V_pi / finesse_eff
            "C_per_mm_fF": 120.0,        # Cryo BTO capacitance per mm (C_mod = 48 fF)
            "drive_ratio_Vpp_over_Vpi": 0.90,
            "optical_IL_dB": 2.2,
            "optical_in_uW": 50.0,
            "bitrate_Gbps": 1.0,
        },
    ]

    results = []
    for cfg in configs:
        if not cfg["feasible_at_4K_GHz"]:
            results.append(cfg)
            continue
        # Compute V_pi*L [V*cm] = push_pull * (lam * g) / (n_e^3 * r_eff * Gamma)
        push_pull = 0.5 if "MZM" in cfg["name"] else 1.0
        lam_m = lam_um * 1e-6
        g_m = cfg["g_gap_um"] * 1e-6
        r_m_v = cfg["r_eff_pm_V"] * 1e-12
        vpi_L_Vm = push_pull * (lam_m * g_m) / (cfg["n_e"] ** 3 * r_m_v * cfg["Gamma_eo"])
        vpi_L_Vcm = vpi_L_Vm * 100.0
        v_pi_single_pass = vpi_L_Vm / (cfg["L_mm"] * 1e-3)
        cav_enh = cfg.get("cavity_finesse_enhancement", 1.0)
        v_pi_eff = v_pi_single_pass / cav_enh
        v_pp = cfg["drive_ratio_Vpp_over_Vpi"] * v_pi_eff
        c_mod_fF = cfg["C_per_mm_fF"] * cfg["L_mm"]
        # NRZ capacitive switching energy per bit (0.5 transition density * 0.5 * C * V_pp^2)
        e_mod_fJ = 0.25 * (c_mod_fF * 1e-15) * (v_pp**2) * 1e15
        p_mod_uW = e_mod_fJ * cfg["bitrate_Gbps"]  # fJ * Gbps = uW
        il_lin = 10.0 ** (-cfg["optical_IL_dB"] / 10.0)
        p_opt_diss_uW = cfg["optical_in_uW"] * (1.0 - il_lin)
        results.append({
            "name": cfg["name"],
            "feasible_at_4K_GHz": True,
            "Vpi_L_Vcm": vpi_L_Vcm,
            "V_pi_V": v_pi_eff,
            "V_pp_drive_V": v_pp,
            "L_mm": cfg["L_mm"],
            "C_mod_fF": c_mod_fF,
            "E_mod_fJ_per_bit": e_mod_fJ,
            "P_eo_drive_uW_at_1Gbps": p_mod_uW,
            "P_opt_loss_uW": p_opt_diss_uW,
            "P_total_mod_4K_uW": p_mod_uW + p_opt_diss_uW,
            "ratio_mod_over_AQFP_1000gates": (p_mod_uW + p_opt_diss_uW) / 0.060,
        })

    return {
        "si3n4_intrinsic_pockels_zero_caveat": "Bare Si3N4 has chi^(2)=0; GHz cryogenic modulation requires heterogeneous TFLN or BTO integration.",
        "modulators": results,
    }


def compute_stage_heat_budgets(mod_accounting: Dict[str, Any]) -> Dict[str, Any]:
    """Compute exact stage-by-stage heat load (mW/channel, mW/qubit) across 4 architectures."""
    # Conductor cross-sections:
    # UT-034 SS304/CuNi coax: OD 0.86 mm, wall 0.13 mm -> A_outer = 0.298 mm^2, inner d=0.20 mm -> A_in = 0.031 mm^2 => A_eff = 0.33 mm^2
    A_coax_m2 = 0.33e-6
    # SMF-28 bare glass (125 um diameter): A_fib = pi*(62.5 um)^2 = 1.227e-8 m^2
    A_fiber_m2 = math.pi * (62.5e-6) ** 2
    # 50 um-pitch NbTi superconducting micro-flex (between 4.2 K and 20 mK): 25 um x 2 um trace -> A = 5e-11 m^2 (+ thin polyimide)
    A_nbti_flex_m2 = 6.0e-10  # including polyimide carrier equivalent

    L_50K = 0.35
    L_4K = 0.30
    L_800mK = 0.25
    L_100mK = 0.20
    L_20mK = 0.20

    # Passive conduction per physical wire/fiber [mW]
    q_coax_pass_mW = {
        "50K": (A_coax_m2 / L_50K) * STAGE_CONDUCTION_INTEGRALS_W_M["300K_to_50K"]["SS304"] * 1e3,
        "4.2K": (A_coax_m2 / L_4K) * STAGE_CONDUCTION_INTEGRALS_W_M["50K_to_4p2K"]["SS304"] * 1e3,
        "800mK": (A_coax_m2 / L_800mK) * STAGE_CONDUCTION_INTEGRALS_W_M["4p2K_to_800mK"]["CuNi"] * 1e3,
        "100mK": (A_coax_m2 / L_100mK) * STAGE_CONDUCTION_INTEGRALS_W_M["800mK_to_100mK"]["NbTi"] * 1e3,
        "20mK": (A_coax_m2 / L_20mK) * STAGE_CONDUCTION_INTEGRALS_W_M["100mK_to_20mK"]["NbTi"] * 1e3,
    }
    # Active RF attenuation heat per coax line [mW/line] (averaged over drive/flux/readout lines)
    q_coax_act_mW = {
        "50K": 0.45,
        "4.2K": 0.055,
        "800mK": 0.0040,
        "100mK": 0.00025,
        "20mK": 0.000055,  # 55 nW active attenuation heat at MXC
    }

    # Passive conduction per SMF-28 optical fiber (stops at 4.2 K!) [mW/fiber]
    q_fiber_pass_mW = {
        "50K": (A_fiber_m2 / L_50K) * STAGE_CONDUCTION_INTEGRALS_W_M["300K_to_50K"]["SiO2"] * 1e3,
        "4.2K": (A_fiber_m2 / L_4K) * STAGE_CONDUCTION_INTEGRALS_W_M["50K_to_4p2K"]["SiO2"] * 1e3,
        "800mK": 0.0,
        "100mK": 0.0,
        "20mK": 0.0,
    }

    # Passive conduction per NbTi micro-flex line (4.2 K -> 20 mK, shared 8:1 TDM bus per qubit group) [mW/line]
    q_flex_pass_mW = {
        "50K": 0.0,
        "4.2K": 0.0,
        "800mK": (A_nbti_flex_m2 / L_800mK) * STAGE_CONDUCTION_INTEGRALS_W_M["4p2K_to_800mK"]["NbTi"] * 1e3,
        "100mK": (A_nbti_flex_m2 / L_100mK) * STAGE_CONDUCTION_INTEGRALS_W_M["800mK_to_100mK"]["NbTi"] * 1e3,
        "20mK": (A_nbti_flex_m2 / L_20mK) * STAGE_CONDUCTION_INTEGRALS_W_M["100mK_to_20mK"]["NbTi"] * 1e3,
    }

    # SYS-12 multiplexing hierarchy:
    # 32 DWDM C-band wavelengths x 2 Kovacic-SUSY spatial modes (TE0 + TE1) = 64 optical channels/fiber
    # 16 qubits TDM per 1 Gbps optical channel via 4.2 K AQFP demux/syndrome engine -> 1024 qubits/fiber
    n_wdm = 32
    n_susy_modes = 2
    n_channels_per_fiber = n_wdm * n_susy_modes  # 64
    qubits_per_channel = 16
    qubits_per_fiber = n_channels_per_fiber * qubits_per_channel  # 1024
    # Between 4.2 K and 20 mK: 4:1 cryo-TDM superconducting flex lines (0.25 flex lines per qubit)
    flex_lines_per_qubit = 0.25

    tfln_mod = next(m for m in mod_accounting["modulators"] if m["name"] == "TFLN_on_Si3N4_MZM_4K")
    bto_mod = next(m for m in mod_accounting["modulators"] if m["name"] == "BTO_on_Si3N4_Resonant_4K")

    # 4.2 K active power per optical channel (1 Gbps):
    # - AQFP 1000-gate syndrome/TDM controller @ 5 GHz: 1000 * 12 zJ * 5e9 Hz = 60 nW = 6e-5 mW/ch
    p_aqfp_4k_mW_ch = 1000.0 * (ANCHOR_Q10_AQFP_4K_CHIP_ZJ * 1e-21) * 5.0e9 * 1e3  # 6.0e-5 mW
    # - 10 GHz YIG Chern readout isolator (4.2 K, passive magnet; 0.73 dB IL on 1 nW qubit readout):
    yig_il_frac = 1.0 - 10.0 ** (ANCHOR_Q8_YIG_S21_DB / 10.0)
    p_yig_4k_mW_ch = 1.0e-6 * yig_il_frac  # ~1.5e-7 mW
    # - Downlink optical RX at 4.2 K:
    #   Tier A (TFLN + PIN PD + cryo-TIA): 10 uW opt + 5 uA*1 V + 25 uW TIA = 40 uW = 0.040 mW/ch
    #   Tier B (BTO resonant + SNSPD / low-power comparator): 0.5 uW opt + 2 uW SNSPD bias/reset = 2.5 uW = 0.0025 mW/ch
    p_rx_tfln_mW_ch = 0.040
    p_rx_bto_mW_ch = 0.0025

    # Active 20 mK dissipation per qubit (short NbTi flex + heavily attenuated XY/flux pulse dissipation at MXC):
    # Realistic ~1.0 nW/qubit (1e-6 mW/qubit) when 4.2 K AQFP handles logic/demux
    p_mxc_active_mW_qubit = 1.0e-6  # 1 nW/qubit

    def make_arch(
        name: str,
        lines_per_qubit: float,
        stage_mW_per_qubit: Dict[str, float],
        mW_per_opt_channel_4K: float | None,
    ) -> Dict[str, Any]:
        wall_mW_per_qubit = sum(stage_mW_per_qubit[s] * STAGE_REAL_INVCOP[s] for s in stage_mW_per_qubit)
        return {
            "name": name,
            "lines_per_qubit": lines_per_qubit,
            "stage_mW_per_qubit": stage_mW_per_qubit,
            "mW_per_optical_channel_4K": mW_per_opt_channel_4K,
            "wall_plug_mW_per_qubit": wall_mW_per_qubit,
            "wall_plug_W_per_qubit": wall_mW_per_qubit * 1e-3,
        }

    # 1. Baseline Unmultiplexed Coax (1.5 lines/qubit)
    coax_15 = {
        s: 1.5 * (q_coax_pass_mW[s] + q_coax_act_mW[s])
        for s in ["50K", "4.2K", "800mK", "100mK", "20mK"]
    }
    # 2. Cryo-MUX Coax (0.35 lines/qubit, 4:1 readout + shared flux)
    coax_mux = {
        s: 0.35 * (q_coax_pass_mW[s] + q_coax_act_mW[s])
        for s in ["50K", "4.2K", "800mK", "100mK", "20mK"]
    }
    # 3. SYS-12A (TFLN MZM + PIN PD + 4.2 K AQFP + YIG Chern + NbTi micro-flex)
    p_ch_tfln_4K_mW = (
        (q_fiber_pass_mW["4.2K"] / n_channels_per_fiber)
        + (tfln_mod["P_total_mod_4K_uW"] * 1e-3)
        + p_rx_tfln_mW_ch
        + p_aqfp_4k_mW_ch
        + p_yig_4k_mW_ch
    )
    sys12_tfln = {
        "50K": q_fiber_pass_mW["50K"] / qubits_per_fiber,
        "4.2K": p_ch_tfln_4K_mW / qubits_per_channel,
        "800mK": flex_lines_per_qubit * q_flex_pass_mW["800mK"],
        "100mK": flex_lines_per_qubit * q_flex_pass_mW["100mK"],
        "20mK": flex_lines_per_qubit * q_flex_pass_mW["20mK"] + p_mxc_active_mW_qubit,
    }
    # 4. SYS-12B (Cryo-BTO Resonant + SNSPD + 4.2 K AQFP + YIG Chern + NbTi micro-flex)
    p_ch_bto_4K_mW = (
        (q_fiber_pass_mW["4.2K"] / n_channels_per_fiber)
        + (bto_mod["P_total_mod_4K_uW"] * 1e-3)
        + p_rx_bto_mW_ch
        + p_aqfp_4k_mW_ch
        + p_yig_4k_mW_ch
    )
    sys12_bto = {
        "50K": q_fiber_pass_mW["50K"] / qubits_per_fiber,
        "4.2K": p_ch_bto_4K_mW / qubits_per_channel,
        "800mK": flex_lines_per_qubit * q_flex_pass_mW["800mK"],
        "100mK": flex_lines_per_qubit * q_flex_pass_mW["100mK"],
        "20mK": flex_lines_per_qubit * q_flex_pass_mW["20mK"] + p_mxc_active_mW_qubit,
    }

    architectures = [
        make_arch("Coax_Unmuxed_1p5_per_qubit", 1.5, coax_15, None),
        make_arch("Coax_CryoMUX_0p35_per_qubit", 0.35, coax_mux, None),
        make_arch("SYS12_TFLN_MZM_AQFP_YIG", 1.0 / qubits_per_fiber, sys12_tfln, p_ch_tfln_4K_mW),
        make_arch("SYS12_BTO_Res_SNSPD_AQFP_YIG", 1.0 / qubits_per_fiber, sys12_bto, p_ch_bto_4K_mW),
    ]

    # Sweep N_q = 10^2 .. 10^6 qubits and compute required DR modules & total wall-plug power
    nq_grid = [100, 1000, 10000, 100000, 1000000]
    scaling_table: List[Dict[str, Any]] = []
    for nq in nq_grid:
        row: Dict[str, Any] = {"N_qubits": nq}
        for arch in architectures:
            stage_tot_mW = {s: arch["stage_mW_per_qubit"][s] * nq for s in DR_STAGE_CAPACITIES_MW}
            # Bottleneck DR count = max over stages of (stage_tot_mW / stage_capacity)
            dr_ratios = {s: stage_tot_mW[s] / DR_STAGE_CAPACITIES_MW[s] for s in DR_STAGE_CAPACITIES_MW}
            bottleneck_stage = max(dr_ratios, key=dr_ratios.get)  # type: ignore[arg-type]
            min_drs = max(1, math.ceil(dr_ratios[bottleneck_stage]))
            row[arch["name"]] = {
                "stage_total_mW": stage_tot_mW,
                "wall_plug_kW": arch["wall_plug_W_per_qubit"] * nq * 1e-3,
                "min_DRs_required": min_drs,
                "bottleneck_stage": bottleneck_stage,
                "physical_300K_to_4K_feedthroughs": math.ceil(nq * arch["lines_per_qubit"]),
            }
        scaling_table.append(row)

    return {
        "multiplexing_hierarchy": {
            "n_wdm_wavelengths": n_wdm,
            "n_susy_spatial_modes": n_susy_modes,
            "channels_per_fiber": n_channels_per_fiber,
            "qubits_per_channel_tdm": qubits_per_channel,
            "qubits_per_fiber": qubits_per_fiber,
        },
        "passive_conduction_mW_per_line": {
            "coax_UT034": q_coax_pass_mW,
            "fiber_SMF28": q_fiber_pass_mW,
            "nbti_microflex": q_flex_pass_mW,
        },
        "four_kelvin_channel_breakdown_mW": {
            "aqfp_4K_1000gates_5GHz_mW": p_aqfp_4k_mW_ch,
            "yig_chern_passive_4K_mW": p_yig_4k_mW_ch,
            "tfln_mod_total_mW": tfln_mod["P_total_mod_4K_uW"] * 1e-3,
            "tfln_rx_pd_tia_mW": p_rx_tfln_mW_ch,
            "bto_mod_total_mW": bto_mod["P_total_mod_4K_uW"] * 1e-3,
            "bto_rx_snspd_mW": p_rx_bto_mW_ch,
            "fiber_conduction_per_ch_mW": q_fiber_pass_mW["4.2K"] / n_channels_per_fiber,
        },
        "architectures": architectures,
        "qubit_scaling_100_to_1M": scaling_table,
    }


# ---------------------------------------------------------------------------
# 2. Optical Shot + RIN + Thermal + Multipath Interference (MPI) BER Budget
# ---------------------------------------------------------------------------

def compute_optical_ber_budget() -> Dict[str, Any]:
    """Compute BER vs received power (dBm) comparing Kovacic-SUSY (-109.6 dB) vs linear/abrupt couplers."""
    p_rx_dBm = np.linspace(-38.0, -4.0, 69)
    p_rx_W = 1e-3 * 10.0 ** (p_rx_dBm / 10.0)

    responsivity_A_W = 0.85   # InGaAs PIN / waveguide PD at 1550 nm (4.2 K)
    bandwidth_Hz = 10.0e9     # 10 GHz high-speed optical channel (10 Gbps NRZ)
    rin_0_per_Hz = 10.0 ** (-150.0 / 10.0)  # -150 dBc/Hz intrinsic laser RIN
    r_coh_crit = 10.0 ** (-40.0 / 10.0)     # -40 dB coherence-collapse optical feedback threshold (Petermann)
    k_fb_rin = 10.0 ** (-131.0 / 10.0)      # Feedback-induced RIN penalty at R = R_coh_crit
    t_tia_K = 4.2
    noise_figure_lin = 10.0 ** (3.0 / 10.0)  # 3 dB cryo-TIA NF
    r_load_ohm = 50.0
    sigma_th_sq = 4.0 * K_B_SI * t_tia_K * noise_figure_lin * bandwidth_Hz / r_load_ohm
    ext_ratio_lin = 10.0 ** (12.0 / 10.0)  # 12 dB MZM extinction ratio

    # Taper/coupler reflection profiles from Track 8
    coupler_cases = [
        ("Kovacic_SUSY_PT_Nominal", ANCHOR_Q8_PT_R_DB),
        ("Kovacic_SUSY_MC_Worst_CBand", -41.43684320939474),
        ("Linear_Tent_Baseline", ANCHOR_Q8_LINEAR_R_DB),
        ("Abrupt_Step_Baseline", ANCHOR_Q8_ABRUPT_R_DB),
    ]

    curves: Dict[str, Any] = {}
    summary: Dict[str, Any] = {}
    for label, r_dB in coupler_cases:
        r_lin = 10.0 ** (r_dB / 10.0)
        rin_eff = rin_0_per_Hz + k_fb_rin * (r_lin / r_coh_crit) ** 2
        q_vals = []
        ber_vals = []
        for pw in p_rx_W:
            i_avg = responsivity_A_W * pw
            # NRZ OOK levels I1 and I0 with finite extinction ratio
            i1 = 2.0 * i_avg * ext_ratio_lin / (ext_ratio_lin + 1.0)
            i0 = 2.0 * i_avg / (ext_ratio_lin + 1.0)
            sig1 = math.sqrt(
                2.0 * Q_E_SI * i1 * bandwidth_Hz
                + rin_eff * (i1**2) * bandwidth_Hz
                + 2.0 * (r_lin**2) * (i1**2)
                + sigma_th_sq
            )
            sig0 = math.sqrt(
                2.0 * Q_E_SI * i0 * bandwidth_Hz
                + rin_eff * (i0**2) * bandwidth_Hz
                + 2.0 * (r_lin**2) * (i0**2)
                + sigma_th_sq
            )
            q_fac = (i1 - i0) / (sig1 + sig0)
            ber = float(0.5 * erfc(q_fac / math.sqrt(2.0)))
            q_vals.append(float(q_fac))
            ber_vals.append(max(ber, 1e-300))

        ber_arr = np.array(ber_vals)
        idx_pass = np.where(ber_arr <= 1e-15)[0]
        sens_dBm = float(p_rx_dBm[idx_pass[0]]) if len(idx_pass) > 0 else None
        curves[label] = {
            "R_coupler_dB": r_dB,
            "RIN_eff_dBc_Hz": float(10.0 * math.log10(rin_eff)),
            "Q_factor": q_vals,
            "BER": ber_vals,
        }
        summary[label] = {
            "R_coupler_dB": r_dB,
            "RIN_eff_dBc_Hz": float(10.0 * math.log10(rin_eff)),
            "sensitivity_BER_1e_15_dBm": sens_dBm,
            "floor_BER_at_minus4dBm": float(ber_vals[-1]),
            "passes_BER_1e_15": sens_dBm is not None,
        }

    return {
        "parameters": {
            "lambda_nm": 1550.0,
            "bitrate_Gbps": 10.0,
            "responsivity_A_W": responsivity_A_W,
            "laser_RIN_dBc_Hz": -150.0,
            "TIA_temp_K": t_tia_K,
            "TIA_NF_dB": 3.0,
            "extinction_ratio_dB": 12.0,
        },
        "p_rx_dBm": p_rx_dBm.tolist(),
        "curves": curves,
        "summary": summary,
    }


def run_s12_1() -> Dict[str, Any]:
    """Run all S12.1 Cryo-Optical Interconnect proofs & simulations."""
    sym = verify_s12_1_sympy()
    mod_acc = compute_pockels_modulator_accounting()
    heat_budget = compute_stage_heat_budgets(mod_acc)
    ber_budget = compute_optical_ber_budget()
    return {
        "symbolic": sym,
        "pockels_modulator_accounting": mod_acc,
        "stage_heat_budgets": heat_budget,
        "optical_ber_budget": ber_budget,
    }
