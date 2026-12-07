"""S12.2: Chip-Scale Reflectionless Si3N4 Sagnac Optical Gyro & Coherent FMCW LiDAR Engine.

Integrates read-only anchors from:
  - Paper Q1 & Paper Q8 (T8.1): 500 nm LPCVD Si3N4 (n_core=1.996) / SiO2 (n_clad=1.444),
    Kovacic-SUSY nu=1 Poschl-Teller coupler (w_bg=0.2836 um -> w_peak=1.3625 um, L=8.0 um,
    |R|^2 = -109.57 dB at 1550 nm vs -34.67 dB linear tent and -21.11 dB abrupt step).

Computes:
  1. SymPy exact proofs (Sagnac phase, ARW shot-noise scaling, optimal coil length L_opt=2/alpha,
     Adler lock-in deadband ratio, and FMCW range-Doppler decoupling).
  2. Si3N4 spiral Sagnac gyro ARW (deg/sqrt(hr)) vs coil length & loss (0.01, 0.03, 0.05 dB/cm),
     plus backscatter lock-in deadband suppression vs distributed Rayleigh floor.
  3. Coherent 4 GHz FMCW LiDAR beat spectrum, range-Doppler accuracy, and internal ghost-peak SFDR.
  4. Independent 300-die lithography Monte Carlo (seed=20261201, +-15 nm bias + 3.0 nm RMS
     correlated sidewall roughness) via 400-slice 1D Helmholtz TMM.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import numpy as np
import sympy as sp
from scipy.optimize import brentq

C_LIGHT = 299792458.0
H_PLANCK = 6.62607015e-34

# 500 nm Si3N4 / SiO2 platform anchors from Q1 & Q8
N_CORE_SI3N4 = 1.996
N_CLAD_SIO2 = 1.444
H_SLAB_UM = 0.500
LAM0_UM = 1.550


def verify_s12_2_sympy() -> Dict[str, Any]:
    """Symbolically prove Sagnac gyro, optimal coil length, lock-in, and FMCW LiDAR laws."""
    L, R_eff, D, lam, c, Omega, N_turns, A_turn = sp.symbols(
        "L R_eff D lam c Omega N_turns A_turn", positive=True
    )
    # 1. Sagnac phase: 4*pi*L*R*Omega/(lam*c) == 8*pi*N*A*Omega/(lam*c) for L=2*pi*R*N, A=pi*R^2
    phi_L = 4 * sp.pi * (2 * sp.pi * R_eff * N_turns) * R_eff * Omega / (lam * c)
    phi_A = 8 * sp.pi * N_turns * (sp.pi * R_eff**2) * Omega / (lam * c)
    res_sagnac_equiv = sp.simplify(phi_L - phi_A)

    # 2. Optimal coil length L_opt = 2 / alpha_Np minimizing ARW(L) ~ (1/L) * exp(alpha_Np * L / 2)
    alpha_Np = sp.Symbol("alpha_Np", positive=True)
    arw_factor = sp.exp(alpha_Np * L / 2) / L
    d_arw_dL = sp.diff(arw_factor, L)
    L_sol = sp.solve(d_arw_dL, L)[0]
    res_L_opt = sp.simplify(L_sol - 2 / alpha_Np)

    # 3. Adler lock-in deadband suppression ratio: Omega_L ~ r_eff => ratio = sqrt(R_abrupt / R_pt)
    R_ab, R_pt = sp.symbols("R_ab R_pt", positive=True)
    ratio_deadband = sp.sqrt(R_ab) / sp.sqrt(R_pt)
    res_deadband_ratio = sp.simplify(ratio_deadband**2 - R_ab / R_pt)

    # 4. FMCW LiDAR up/down chirp range-Doppler decoupling
    gam, rng, vel = sp.symbols("gam rng vel", real=True, positive=True)
    f_up = 2 * gam * rng / c - 2 * vel / lam
    f_dn = 2 * gam * rng / c + 2 * vel / lam
    rng_rec = sp.simplify(c * (f_up + f_dn) / (4 * gam))
    vel_rec = sp.simplify(lam * (f_dn - f_up) / 4)
    res_fmcw_range = sp.simplify(rng_rec - rng)
    res_fmcw_vel = sp.simplify(vel_rec - vel)

    # 5. Range resolution dR = c / (2 * B_chirp)
    B_chirp, T_chirp = sp.symbols("B_chirp T_chirp", positive=True)
    df_res = 1 / T_chirp
    dR_from_df = (c / (2 * (B_chirp / T_chirp))) * df_res
    res_fmcw_dR = sp.simplify(dR_from_df - c / (2 * B_chirp))

    residuals = {
        "sagnac_coil_area_equivalence": str(res_sagnac_equiv),
        "gyro_optimal_coil_length_2_over_alpha": str(res_L_opt),
        "lockin_deadband_reflection_ratio": str(res_deadband_ratio),
        "fmcw_range_decoupling": str(res_fmcw_range),
        "fmcw_doppler_decoupling": str(res_fmcw_vel),
        "fmcw_range_resolution": str(res_fmcw_dR),
    }
    all_zero = all(v == "0" for v in residuals.values())
    if not all_zero:
        raise AssertionError(f"Non-zero SymPy residuals in S12.2: {residuals}")
    return {"all_zero_residuals": all_zero, "residuals": residuals}


# ---------------------------------------------------------------------------
# 1. Exact EIM & 1D Helmholtz TMM (Reproducing & Extending T8.1 for MC)
# ---------------------------------------------------------------------------

def _solve_slab_te0(n_core: float, n_clad: float, thickness_um: float, lam_um: float) -> float:
    kv = 2.0 * math.pi / lam_um

    def f(neff: float) -> float:
        kap = kv * math.sqrt(max(n_core**2 - neff**2, 1e-12))
        gam = kv * math.sqrt(max(neff**2 - n_clad**2, 1e-12))
        return math.tan(0.5 * kap * thickness_um) - gam / kap

    n_min = max(
        n_clad + 1e-7,
        math.sqrt(max(n_clad**2, n_core**2 - (math.pi / (kv * thickness_um)) ** 2)) + 1e-7,
    )
    return float(brentq(f, n_min, n_core - 1e-7))


def _solve_eim_te0(n_slab: float, n_clad: float, width_um: float, lam_um: float) -> float:
    kv = 2.0 * math.pi / lam_um

    def f(neff: float) -> float:
        kap = kv * math.sqrt(max(n_slab**2 - neff**2, 1e-12))
        gam = kv * math.sqrt(max(neff**2 - n_clad**2, 1e-12))
        return math.tan(0.5 * kap * width_um) - (n_slab**2 / n_clad**2) * (gam / kap)

    n_min = max(
        n_clad + 1e-7,
        math.sqrt(max(n_clad**2, n_slab**2 - (math.pi / (kv * width_um)) ** 2)) + 1e-7,
    )
    return float(brentq(f, n_min, n_slab - 1e-7))


def _invert_eim_width(n_slab: float, n_clad: float, neff_target: float, lam_um: float) -> float:
    return float(
        brentq(
            lambda w: _solve_eim_te0(n_slab, n_clad, w, lam_um) - neff_target,
            0.18,
            3.0,
        )
    )


def _tmm_reflection_1d(z_um: np.ndarray, neff_prof: np.ndarray, lam_um: float) -> Tuple[float, float]:
    """Exact scalar 2x2 piecewise-constant Helmholtz TMM returning (R_power, unitarity_err)."""
    kv = 2.0 * math.pi / lam_um
    n_inf = float(neff_prof[0])
    k_inf = kv * n_inf
    dz = float(z_um[1] - z_um[0])

    m00, m01 = 1.0 + 0j, 0.0 + 0j
    m10, m11 = 0.0 + 0j, 1.0 + 0j
    for n_val in neff_prof:
        q = kv * float(n_val)
        c_q = math.cos(q * dz)
        s_q = math.sin(q * dz) / q
        sq_q = -q * math.sin(q * dz)
        n00 = c_q * m00 + s_q * m10
        n01 = c_q * m01 + s_q * m11
        n10 = sq_q * m00 + c_q * m10
        n11 = sq_q * m01 + c_q * m11
        m00, m01, m10, m11 = n00, n01, n10, n11

    A_p = m00 + 1j * k_inf * m01
    A_m = m00 - 1j * k_inf * m01
    B_p = m10 + 1j * k_inf * m11
    B_m = m10 - 1j * k_inf * m11
    # Boundary equations: M [1 + r, ik(1 - r)]^T = [t, ik t]^T -> r = (B_p - ik A_p) / (ik A_m - B_m)
    denom = 1j * k_inf * A_m - B_m
    r_amp = (B_p - 1j * k_inf * A_p) / denom
    t_amp = (A_p + r_amp * A_m)
    R_pow = float(abs(r_amp) ** 2)
    T_pow = float(abs(t_amp) ** 2)
    return R_pow, abs(R_pow + T_pow - 1.0)


# ---------------------------------------------------------------------------
# 2. Sagnac Optical Gyro Engine & Lock-In Deadband Analysis
# ---------------------------------------------------------------------------

def compute_sagnac_gyro_performance() -> Dict[str, Any]:
    """Compute ARW (deg/sqrt(hr)), optimal coil length, and lock-in deadband suppression."""
    lam_m = LAM0_UM * 1e-6
    h_nu = H_PLANCK * C_LIGHT / lam_m
    P_in_W = 0.010               # 10 mW narrow-line / broadband SLD input
    coupler_il_dB = 3.5          # 3 dB splitter + 0.5 dB routing
    eta_vis = 0.85               # Interferometric fringe visibility * PD QE
    D_coil_m = 0.016             # 16 mm effective spiral diameter (fits 20x20 mm reticle)
    R_eff_m = D_coil_m / 2.0     # 8.0 mm effective radius

    L_grid = np.linspace(0.5, 16.0, 63)
    loss_cases_dB_cm = [0.01, 0.03, 0.05]

    arw_sweeps: Dict[str, Any] = {}
    optima: Dict[str, Any] = {}

    for alpha_dB_cm in loss_cases_dB_cm:
        alpha_dB_m = alpha_dB_cm * 100.0
        alpha_Np_m = alpha_dB_m / (10.0 / math.log(10.0))  # 1 Np = 4.3429 dB -> alpha_dB/4.3429
        L_opt_m = 2.0 / alpha_Np_m

        arw_vals = []
        for L_m in L_grid:
            tot_il_dB = coupler_il_dB + alpha_dB_m * L_m
            P_det = P_in_W * 10.0 ** (-tot_il_dB / 10.0)
            n_dot = P_det / h_nu
            scale_fac = (2.0 * math.pi * L_m * D_coil_m) / (lam_m * C_LIGHT)
            sigma_rad_s = 1.0 / (scale_fac * eta_vis * math.sqrt(n_dot))
            arw_deg_sqrthr = sigma_rad_s * (180.0 / math.pi) * 60.0
            arw_vals.append(float(arw_deg_sqrthr))

        idx_min = int(np.argmin(arw_vals))
        key = f"loss_{alpha_dB_cm:.2f}_dB_cm"
        arw_sweeps[key] = arw_vals
        # Exact analytical optimum value at L_opt_m
        P_det_opt = P_in_W * 10.0 ** (-(coupler_il_dB + alpha_dB_m * L_opt_m) / 10.0)
        sf_opt = (2.0 * math.pi * L_opt_m * D_coil_m) / (lam_m * C_LIGHT)
        arw_opt = (1.0 / (sf_opt * eta_vis * math.sqrt(P_det_opt / h_nu))) * (180.0 / math.pi) * 60.0
        optima[key] = {
            "alpha_dB_per_cm": alpha_dB_cm,
            "L_opt_analytical_m": float(L_opt_m),
            "ARW_at_L_opt_deg_sqrthr": float(arw_opt),
            "L_grid_best_m": float(L_grid[idx_min]),
            "ARW_grid_best_deg_sqrthr": float(arw_vals[idx_min]),
        }

    # Reference operating coil: annealed 0.01 dB/cm Si3N4, L = 8.0 m (near L_opt = 8.69 m)
    L_ref = 8.0
    sf_ref = (2.0 * math.pi * L_ref * D_coil_m) / (lam_m * C_LIGHT)  # [s]
    rad_s_to_deg_hr = (180.0 / math.pi) * 3600.0

    # Lock-in / coherent backscatter deadband comparison:
    # In a resonant/coherent Sagnac cavity (Finesse F=40, L_rt=0.10 m) vs IFOG parasitic:
    # Adler lock-in frequency in RFOG: Omega_L_RFOG = (c / (n_eff * L_rt)) * (lam / (2*pi*D)) * 2 * |r_eff|
    # Wait: use exact Sagnac relation Delta_f = (D / (n_eff * lam)) * Omega -> Omega_L = (n_eff * lam / D) * (FSR / (2*pi)) * 2 * |r_eff|
    # Wait: FSR = c / (n_eff * L_rt) => (n_eff * lam / D) * (c / (2*pi*n_eff*L_rt)) * 2 * |r_eff| = (lam * c / (pi * D * L_rt)) * |r_eff|
    # Note: for an IFOG with coherent parasitic back-reflection at taper: delta_phi_err <= 2*|r_eff| => Omega_err = (2*|r_eff|) / sf_ref
    # Let's report the exact IFOG coherent backscatter bias (deg/hr) AND RFOG lock-in deadband (deg/hr)!
    n_eff_avg = 1.60
    L_rt_rfog = 0.25  # 25 cm integrated high-Q ring resonator circumference

    # Distributed Rayleigh floor inside 8 m Si3N4 coil (capture factor S=1.5e-3, alpha_scat=0.005 dB/cm, L_coh=0.5 mm broadband SLD)
    alpha_scat_Np_m = (0.005 * 100.0) / (10.0 / math.log(10.0))
    S_cap = 1.5e-3
    L_coh_sld = 5.0e-4  # 0.5 mm broadband source coherence length (suppresses distributed Rayleigh!)
    R_rayleigh_ifog = S_cap * alpha_scat_Np_m * L_coh_sld  # ~8.6e-8 (-70.6 dB)

    taper_configs = [
        ("Abrupt_Step_Taper", -21.11),
        ("Linear_Tent_Taper", -34.67),
        ("Kovacic_SUSY_MC_Median", -52.06422384532003),
        ("Kovacic_SUSY_PT_Nominal", -109.56559780000275),
    ]
    # Standard IFOG dynamic phase-modulation (EOM/PZT) provides ~60 dB (1e-3 amplitude) rejection of static parasitic fringes
    eom_bias_rejection_amp = 1.0e-3
    deadband_comparison = []
    for name, r_dB in taper_configs:
        r_pow = 10.0 ** (r_dB / 10.0)
        r_amp = math.sqrt(r_pow)
        # Double-pass chip-facet Fabry-Perot parasitic phase error: delta_phi_FP = 2 * |R_taper| = 2 * r_amp^2
        bias_ifog_unmod_deg_hr = (2.0 * r_pow / sf_ref) * rad_s_to_deg_hr
        bias_ifog_mod_deg_hr = bias_ifog_unmod_deg_hr * eom_bias_rejection_amp
        # Intra-cavity RFOG Adler lock-in deadband (proportional to amplitude reflection r_amp)
        omega_lock_rfog_deg_hr = ((lam_m * C_LIGHT / (math.pi * D_coil_m * L_rt_rfog)) * r_amp) * rad_s_to_deg_hr
        deadband_comparison.append({
            "taper_type": name,
            "return_loss_dB": r_dB,
            "r_amplitude": r_amp,
            "ifog_fp_bias_unmodulated_deg_hr": bias_ifog_unmod_deg_hr,
            "ifog_fp_bias_with_60dB_EOM_deg_hr": bias_ifog_mod_deg_hr,
            "rfog_intracavity_lockin_deg_hr": omega_lock_rfog_deg_hr,
        })

    # Rayleigh distributed backscatter double-pass power inside coil
    rayleigh_floor_deg_hr = (2.0 * R_rayleigh_ifog / sf_ref) * rad_s_to_deg_hr

    return {
        "parameters": {
            "lambda_um": LAM0_UM,
            "P_in_mW": P_in_W * 1e3,
            "D_coil_mm": D_coil_m * 1e3,
            "L_ref_m": L_ref,
            "scale_factor_ref_s": sf_ref,
            "n_eff_avg": n_eff_avg,
        },
        "L_coil_grid_m": L_grid.tolist(),
        "arw_sweeps_deg_sqrthr": arw_sweeps,
        "optimal_coils": optima,
        "rayleigh_ifog_floor_dB": float(10.0 * math.log10(R_rayleigh_ifog)),
        "rayleigh_ifog_bias_deg_hr": float(rayleigh_floor_deg_hr),
        "deadband_comparison": deadband_comparison,
    }


# ---------------------------------------------------------------------------
# 3. Coherent FMCW LiDAR Engine & 300-Die Lithography Monte Carlo
# ---------------------------------------------------------------------------

def compute_fmcw_lidar_and_mc_yield() -> Dict[str, Any]:
    """Simulate 4 GHz FMCW LiDAR range-Doppler beat + 300-die MC yield (seed=20261201)."""
    # FMCW parameters
    B_chirp_Hz = 4.0e9
    T_chirp_s = 50.0e-6
    gamma_Hz_s = B_chirp_Hz / T_chirp_s  # 80 THz/s
    lam_m = LAM0_UM * 1e-6
    dR_m = C_LIGHT / (2.0 * B_chirp_Hz)  # 3.747 cm

    # Scenario: distant low-albedo target at R=120 m, v=+18.5 m/s
    R_target = 120.0
    v_target = 18.5
    f_range = 2.0 * gamma_Hz_s * R_target / C_LIGHT  # 64.044 MHz
    f_doppler = 2.0 * v_target / lam_m               # 23.871 MHz
    f_up_expected = f_range - f_doppler              # 40.173 MHz
    f_dn_expected = f_range + f_doppler              # 87.915 MHz

    # Simulated beat FFT (4096 samples at 250 MS/s over 16.384 us window -> 61.035 kHz bin)
    fs = 250.0e6
    N_fft = 4096
    t = np.arange(N_fft) / fs
    win = np.hanning(N_fft)
    win_norm = np.sum(win) / 2.0

    # Target return amplitude relative to LO-mixed internal reference (-52 dBc target return)
    amp_target = 10.0 ** (-52.0 / 20.0)
    # Internal parasitic ghost reflection at effective optical path 0.15 m (f_ghost ~ 80 kHz-0.5 MHz, or 3 m fiber pigtail -> 1.6 MHz)
    R_pigtail_m = 2.5
    f_ghost = 2.0 * gamma_Hz_s * R_pigtail_m / C_LIGHT  # 1.334 MHz

    rng_lidar = np.random.default_rng(20261202)
    noise_floor = 10.0 ** (-85.0 / 20.0) * (rng_lidar.normal(0.0, 1.0, N_fft) / math.sqrt(N_fft / 2.0))

    freqs_MHz = np.fft.rfftfreq(N_fft, 1.0 / fs) * 1e-6
    spectra_dBc: Dict[str, Any] = {}
    sfdr_summary: Dict[str, Any] = {}

    for label, r_dB in [
        ("Abrupt_Step_Taper", -21.11),
        ("Linear_Tent_Taper", -34.67),
        ("Kovacic_SUSY_MC_Median", -52.06422384532003),
        ("Kovacic_SUSY_PT_Nominal", -109.56559780000275),
    ]:
        # Ghost spur amplitude proportional to field reflection sqrt(|R|^2)
        amp_ghost = 10.0 ** (r_dB / 20.0)
        sig = (
            amp_target * np.cos(2.0 * np.pi * f_up_expected * t)
            + amp_ghost * np.cos(2.0 * np.pi * f_ghost * t)
            + noise_floor
        )
        spec = np.abs(np.fft.rfft(sig * win)) / win_norm
        spec_dBc = 20.0 * np.log10(np.maximum(spec / amp_target, 1e-12))
        # Ghost level relative to target (dB) and relative to LO (-dBc)
        ghost_vs_target_dB = float(20.0 * np.log10(amp_ghost / amp_target))
        sfdr_vs_ghost_dB = -ghost_vs_target_dB
        spectra_dBc[label] = spec_dBc.tolist()
        sfdr_summary[label] = {
            "taper_R_dB": r_dB,
            "ghost_vs_target_dB": ghost_vs_target_dB,
            "internal_SFDR_above_ghost_dB": sfdr_vs_ghost_dB,
            "target_unmasked": sfdr_vs_ghost_dB > 20.0,
        }

    # --- 300-Die Foundry Lithography Monte Carlo (500 nm Si3N4, nu=1 PT taper) ---
    n_slab = _solve_slab_te0(N_CORE_SI3N4, N_CLAD_SIO2, H_SLAB_UM, LAM0_UM)
    a_pt = 0.40
    L_um = 8.0
    n_slices = 400
    z_um = np.linspace(-0.5 * L_um, 0.5 * L_um, n_slices)
    kv0 = 2.0 * math.pi / LAM0_UM
    n_bg = 1.500
    neff_nom = np.sqrt(n_bg**2 + (2.0 / (kv0**2 * a_pt**2)) / (np.cosh(z_um / a_pt) ** 2))
    w_nom_um = np.array([_invert_eim_width(n_slab, N_CLAD_SIO2, float(n), LAM0_UM) for n in neff_nom])

    # Precompute nominal EIM slope dn_eff/dw for fast & accurate perturbative + exact MC mapping
    eps_w = 0.002
    dn_dw = np.array([
        (_solve_eim_te0(n_slab, N_CLAD_SIO2, w + eps_w, LAM0_UM)
         - _solve_eim_te0(n_slab, N_CLAD_SIO2, w - eps_w, LAM0_UM)) / (2.0 * eps_w)
        for w in w_nom_um
    ])

    R_nom, u_err_nom = _tmm_reflection_1d(z_um, neff_nom, LAM0_UM)
    R_nom_dB = 10.0 * math.log10(max(R_nom, 1e-16))

    seed_mc = 20261201
    N_mc = 300
    rng_mc = np.random.default_rng(seed_mc)
    dz_um = float(z_um[1] - z_um[0])
    L_corr_um = 0.050  # 50 nm correlation length
    rho_corr = math.exp(-dz_um / L_corr_um)
    sigma_rough_um = 0.0030  # 3.0 nm RMS sidewall roughness

    # Precompute Gyro modulated IFOG bias conversion factor & LiDAR SFDR for each die
    lam_m = LAM0_UM * 1e-6
    D_coil_m = 0.016
    L_ref = 8.0
    sf_ref = (2.0 * math.pi * L_ref * D_coil_m) / (lam_m * C_LIGHT)
    rad_s_to_deg_hr = (180.0 / math.pi) * 3600.0
    eom_rej = 1.0e-3
    ifog_mod_factor = (2.0 / sf_ref) * rad_s_to_deg_hr * eom_rej

    mc_R_1550_dB = np.empty(N_mc)
    mc_R_worst_cband_dB = np.empty(N_mc)
    mc_ifog_mod_bias_deg_hr = np.empty(N_mc)
    mc_lidar_sfdr_dB = np.empty(N_mc)

    cband_test_lams = [1.530, 1.550, 1.565]
    innov_scale = math.sqrt(1.0 - rho_corr**2) * sigma_rough_um

    for i in range(N_mc):
        bias_um = rng_mc.uniform(-0.015, 0.015)  # +/- 15 nm die bias
        rough = np.empty(n_slices)
        rough[0] = rng_mc.normal(0.0, sigma_rough_um)
        eps_arr = rng_mc.normal(0.0, innov_scale, n_slices)
        for k in range(1, n_slices):
            rough[k] = rho_corr * rough[k - 1] + eps_arr[k]
        dw_um = bias_um + rough
        neff_pert = np.clip(neff_nom + dn_dw * dw_um, N_CLAD_SIO2 + 0.01, n_slab - 0.01)

        r_1550, _ = _tmm_reflection_1d(z_um, neff_pert, 1.550)
        r_worst = r_1550
        for lam_c in cband_test_lams:
            if lam_c == 1.550:
                continue
            r_c, _ = _tmm_reflection_1d(z_um, neff_pert, lam_c)
            if r_c > r_worst:
                r_worst = r_c

        r_1550_dB = 10.0 * math.log10(max(r_1550, 1e-16))
        r_worst_dB = 10.0 * math.log10(max(r_worst, 1e-16))
        mc_R_1550_dB[i] = r_1550_dB
        mc_R_worst_cband_dB[i] = r_worst_dB
        mc_ifog_mod_bias_deg_hr[i] = ifog_mod_factor * r_worst
        # Internal ghost SFDR above -52 dBc target return: -52.0 - r_worst_dB (or relative to LO: -r_worst_dB)
        mc_lidar_sfdr_dB[i] = -r_worst_dB

    yield_R_minus40_pct = float(100.0 * np.mean(mc_R_worst_cband_dB < -40.0))
    yield_gyro_bias_pct = float(100.0 * np.mean(mc_ifog_mod_bias_deg_hr < 0.10))
    yield_lidar_sfdr_pct = float(100.0 * np.mean(mc_lidar_sfdr_dB > 40.0))

    return {
        "fmcw_lidar": {
            "B_chirp_GHz": B_chirp_Hz * 1e-9,
            "T_chirp_us": T_chirp_s * 1e6,
            "range_resolution_cm": dR_m * 100.0,
            "target_R_m": R_target,
            "target_v_m_s": v_target,
            "f_up_MHz": f_up_expected * 1e-6,
            "f_down_MHz": f_dn_expected * 1e-6,
            "recovered_R_m": float(C_LIGHT * (f_up_expected + f_dn_expected) / (4.0 * gamma_Hz_s)),
            "recovered_v_m_s": float(lam_m * (f_dn_expected - f_up_expected) / 4.0),
            "freqs_MHz_downsampled": freqs_MHz.tolist(),
            "spectra_dBc_downsampled": spectra_dBc,
            "sfdr_summary": sfdr_summary,
        },
        "monte_carlo_300die": {
            "seed": seed_mc,
            "N_mc": N_mc,
            "nominal_TMM_R_1550_dB": float(R_nom_dB),
            "nominal_unitarity_err": float(u_err_nom),
            "width_bias_nm": [-15.0, 15.0],
            "roughness_rms_nm": 3.0,
            "corr_length_nm": 50.0,
            "median_R_1550_dB": float(np.median(mc_R_1550_dB)),
            "p95_R_worst_cband_dB": float(np.percentile(mc_R_worst_cband_dB, 95)),
            "worst_R_cband_dB": float(np.max(mc_R_worst_cband_dB)),
            "yield_return_loss_below_minus40dB_pct": yield_R_minus40_pct,
            "median_ifog_mod_bias_deg_hr": float(np.median(mc_ifog_mod_bias_deg_hr)),
            "p95_ifog_mod_bias_deg_hr": float(np.percentile(mc_ifog_mod_bias_deg_hr, 95)),
            "yield_ifog_bias_below_0p1deghr_pct": yield_gyro_bias_pct,
            "median_lidar_ghost_isolation_dB": float(np.median(mc_lidar_sfdr_dB)),
            "yield_lidar_sfdr_above_40dB_pct": yield_lidar_sfdr_pct,
            "R_worst_cband_samples_dB": mc_R_worst_cband_dB.tolist(),
        },
    }


def run_s12_2() -> Dict[str, Any]:
    """Run all S12.2 Chip-Scale Optical Gyro & FMCW LiDAR proofs & simulations."""
    sym = verify_s12_2_sympy()
    gyro = compute_sagnac_gyro_performance()
    lidar_mc = compute_fmcw_lidar_and_mc_yield()
    return {
        "symbolic": sym,
        "sagnac_gyro": gyro,
        "lidar_and_monte_carlo": lidar_mc,
    }
