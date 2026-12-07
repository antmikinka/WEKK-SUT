"""T15.2: Closed-Loop Bayesian/Kalman Cryostat & Fisher-Zero Adaptive Autotuning Simulator.

Compares three controllers over drifted temperature T(t) (step + 1.4 Hz pulse-tube ripple)
and drifted qubit-bath coupling x(t) crossing the Laplace Fisher-Zero trap x_* = 1.19967864...:
  1. Blind Fixed-Bias (no T tracking, fixed bias, naive inversion)
  2. Uncalibrated Single-Point EKF (no T tracking, no modulation -> Fisher-Zero trap stall)
  3. SYS-15 Autonomous Adaptive Controller (Dual-range MQT Kalman T-tracker +
     temperature-compensated Bayesian x-posterior + adaptive two-point modulation +/-0.45)
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np
import scipy.linalg as la

from t15_1_sympy_and_physics import DualRangeMQTThermometer


def _f_kr(x: np.ndarray | float) -> np.ndarray | float:
    return np.tanh(x) + x / (np.cosh(x) ** 2)


def _dissipative_qubit_resonator_rho(
    theta_val: float,
    p_deph: float,
    p_amp: float = 0.05,
    n_res_dim: int = 4,
    g_qr: float = 0.45,
    t_int: float = 1.6,
) -> np.ndarray:
    """Exact 2 x n_res_dim dissipative qubit-resonator density matrix (from T10.3)."""
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    Iq = np.eye(2, dtype=np.complex128)
    Ir = np.eye(n_res_dim, dtype=np.complex128)
    a = np.zeros((n_res_dim, n_res_dim), dtype=np.complex128)
    for n in range(1, n_res_dim):
        a[n - 1, n] = math.sqrt(n)
    adag = a.conj().T
    n_op = adag @ a

    H = 0.5 * theta_val * np.kron(sz, Ir) + g_qr * (
        np.kron(sz, n_op) + 0.35 * np.kron(sx, a + adag)
    )
    U = la.expm(-1j * t_int * H)

    psi_q = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    psi_r = np.zeros(n_res_dim, dtype=np.complex128)
    psi_r[0], psi_r[1] = math.sqrt(0.7), math.sqrt(0.3)
    psi = U @ np.kron(psi_q, psi_r)
    rho = np.outer(psi, psi.conj())

    if p_deph > 0.0:
        K0 = math.sqrt(1.0 - p_deph) * np.kron(Iq, Ir)
        K1 = math.sqrt(p_deph) * np.kron(sz, Ir)
        rho = K0 @ rho @ K0.conj().T + K1 @ rho @ K1.conj().T

    if p_amp > 0.0:
        rho_new = np.zeros_like(rho)
        diag_1mp = np.diag([(1.0 - p_amp) ** (0.5 * n) for n in range(n_res_dim)])
        a_pow = np.eye(n_res_dim, dtype=np.complex128)
        for k in range(n_res_dim):
            Ek_r = math.sqrt((p_amp**k) / math.factorial(k)) * (diag_1mp @ a_pow)
            Ek = np.kron(Iq, Ek_r)
            rho_new += Ek @ rho @ Ek.conj().T
            a_pow = a_pow @ a
        rho = rho_new
    return 0.5 * (rho + rho.conj().T)


def _sld_qfi_from_rho(rho: np.ndarray, drho: np.ndarray, tol: float = 1e-12) -> float:
    evals, evecs = la.eigh(rho)
    evals = np.maximum(evals.real, 0.0)
    drho_eig = evecs.conj().T @ drho @ evecs
    denom = evals[:, None] + evals[None, :]
    mask = denom > tol
    fq = 2.0 * np.sum(np.where(mask, (np.abs(drho_eig) ** 2) / np.where(mask, denom, 1.0), 0.0))
    return float(np.real(fq))


class CryoQubitPlantTables:
    """Precomputed exact physical lookup tables for fast multi-seed closed-loop control."""

    def __init__(self, lam_tilde: float = 0.0) -> None:
        self.lam_tilde = lam_tilde
        mp.mp.dps = 50
        self.x_star = float(mp.findroot(lambda z: z * mp.tanh(z) - 1, mp.mpf("1.19")))

        # Thermometry lookup (Unit C: 20 pF for <55 mK, Unit B: 2.0 pF for >=55 mK)
        self.thermo_low = DualRangeMQTThermometer(Ic=2.0e-6, L=250e-12, C=20.0e-12)
        self.thermo_mid = DualRangeMQTThermometer(Ic=2.0e-6, L=250e-12, C=2.0e-12)
        self.T_lut = np.linspace(14.0, 140.0, 127)
        self.mu_low_lut = np.zeros_like(self.T_lut)
        self.std_low_lut = np.zeros_like(self.T_lut)
        self.mu_mid_lut = np.zeros_like(self.T_lut)
        self.std_mid_lut = np.zeros_like(self.T_lut)
        for i, TmK in enumerate(self.T_lut):
            ml, sl, _, _ = self.thermo_low.switching_mean_and_std(float(TmK), ramp_rate=50.0)
            mm, sm, _, _ = self.thermo_mid.switching_mean_and_std(float(TmK), ramp_rate=50.0)
            self.mu_low_lut[i], self.std_low_lut[i] = ml, sl
            self.mu_mid_lut[i], self.std_mid_lut[i] = mm, sm

        # Readout observable M_1 = 0.5*(I + sigma_y) (x) I_r (phase-sensitive quadrature)
        sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
        self.M1 = np.kron(0.5 * (np.eye(2, dtype=np.complex128) + sy), np.eye(4, dtype=np.complex128))

        # 2D table in (T_mK, x_eff) for P1(x, T), dP1/dx, and SLD QFI F_Q(x, T)
        self.T_q_grid = np.linspace(15.0, 125.0, 23)
        self.x_eff_grid = np.linspace(-2.50, 2.75, 211)
        nT, nX = len(self.T_q_grid), len(self.x_eff_grid)
        self.P1_table = np.zeros((nT, nX))
        self.dP1_dx_table = np.zeros((nT, nX))
        self.FQ_table = np.zeros((nT, nX))

        eps_x = 1e-5
        for it, TmK in enumerate(self.T_q_grid):
            p_deph = self.p_deph_of_T(float(TmK))
            for ix, xv in enumerate(self.x_eff_grid):
                # Symmetric positive-magnitude coupling |x| maps to physical distance parameter
                xa = max(0.05, abs(float(xv)))
                th0 = 1.0 / (float(_f_kr(xa)) + lam_tilde)
                thp = 1.0 / (float(_f_kr(xa + eps_x)) + lam_tilde)
                thm = 1.0 / (float(_f_kr(xa - eps_x)) + lam_tilde)
                r0 = _dissipative_qubit_resonator_rho(th0, p_deph=p_deph)
                rp = _dissipative_qubit_resonator_rho(thp, p_deph=p_deph)
                rm = _dissipative_qubit_resonator_rho(thm, p_deph=p_deph)
                p1_0 = float(np.real(np.trace(r0 @ self.M1)))
                p1_p = float(np.real(np.trace(rp @ self.M1)))
                p1_m = float(np.real(np.trace(rm @ self.M1)))
                sgn = 1.0 if xv >= 0.0 else -1.0
                self.P1_table[it, ix] = np.clip(p1_0, 0.01, 0.99)
                self.dP1_dx_table[it, ix] = sgn * (p1_p - p1_m) / (2.0 * eps_x)
                self.FQ_table[it, ix] = _sld_qfi_from_rho(r0, (rp - rm) / (2.0 * eps_x))

    @staticmethod
    def p_deph_of_T(T_mK: float) -> float:
        """Thermal + quasiparticle dephasing probability vs mixing-chamber temperature."""
        return float(np.clip(0.05 + 0.14 * (T_mK / 100.0) ** 2, 0.04, 0.45))

    def mqt_observation_stats(self, T_mK: float, use_mid: bool) -> Tuple[float, float]:
        if use_mid:
            mu = float(np.interp(T_mK, self.T_lut, self.mu_mid_lut))
            sd = float(np.interp(T_mK, self.T_lut, self.std_mid_lut))
        else:
            mu = float(np.interp(T_mK, self.T_lut, self.mu_low_lut))
            sd = float(np.interp(T_mK, self.T_lut, self.std_low_lut))
        return mu, sd

    def eval_readout_vec(self, x_arr: np.ndarray, T_mK: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Bilinear interpolation in T_mK and linear in x_eff."""
        Tc = float(np.clip(T_mK, self.T_q_grid[0], self.T_q_grid[-1]))
        it = int(np.searchsorted(self.T_q_grid, Tc) - 1)
        it = max(0, min(len(self.T_q_grid) - 2, it))
        wt = (Tc - self.T_q_grid[it]) / (self.T_q_grid[it + 1] - self.T_q_grid[it])
        p_row = (1.0 - wt) * self.P1_table[it] + wt * self.P1_table[it + 1]
        dp_row = (1.0 - wt) * self.dP1_dx_table[it] + wt * self.dP1_dx_table[it + 1]
        fq_row = (1.0 - wt) * self.FQ_table[it] + wt * self.FQ_table[it + 1]
        P1 = np.interp(x_arr, self.x_eff_grid, p_row)
        dP1 = np.interp(x_arr, self.x_eff_grid, dp_row)
        FQ = np.interp(x_arr, self.x_eff_grid, fq_row)
        return P1, dP1, FQ


def simulate_closed_loop_autotuning(
    n_seeds: int = 25,
    n_steps: int = 100,
    n_qubit_shots: int = 400,
    n_mqt_shots: int = 400,
    base_seed: int = 2026152,
) -> Dict[str, Any]:
    """Run seeded Monte Carlo closed-loop comparison across Blind, EKF, and SYS-15 controllers."""
    tables = CryoQubitPlantTables(lam_tilde=0.0)
    dt = 0.25  # 4 Hz control loop (25 s total)
    t_arr = np.arange(n_steps) * dt
    x_star = tables.x_star

    # True physical trajectory template (with per-seed stochastic drift added)
    # T_true: 24 mK -> step load at t=8s toward 68 mK + 1.4 Hz pulse-tube ripple
    T_base = 24.0 + 44.0 * np.where(t_arr >= 8.0, 1.0 - np.exp(-(t_arr - 8.0) / 1.5), 0.0)
    T_base += 1.6 * np.sin(2.0 * math.pi * 1.4 * t_arr)
    # x_true: drifts smoothly from 0.55 across Laplace Fisher-Zero x_*=1.1997 up to 1.65
    x_base = 0.55 + 1.10 * (1.0 / (1.0 + np.exp(-(t_arr - 11.5) / 2.2)))

    # Posterior grid for SYS-15 Bayesian x-tracker
    x_grid = np.linspace(0.25, 2.20, 196)
    dx_g = float(x_grid[1] - x_grid[0])

    # Collectors across seeds
    metrics_blind: List[Dict[str, float]] = []
    metrics_ekf: List[Dict[str, float]] = []
    metrics_sys15: List[Dict[str, float]] = []
    rep_trace: Dict[str, Any] = {}

    for s_idx in range(n_seeds):
        rng = np.random.default_rng(base_seed + s_idx)
        # Add realistic stochastic OU process disturbance per run
        T_dist = np.zeros(n_steps)
        x_dist = np.zeros(n_steps)
        for k in range(1, n_steps):
            T_dist[k] = 0.92 * T_dist[k - 1] + rng.normal(0.0, 0.35)
            x_dist[k] = 0.94 * x_dist[k - 1] + rng.normal(0.0, 0.008)
        T_true = np.clip(T_base + T_dist, 18.0, 115.0)
        x_true = np.clip(x_base + x_dist, 0.30, 2.05)

        # State arrays
        T_est_blind = np.full(n_steps, 24.0)
        x_est_blind = np.zeros(n_steps)

        T_est_ekf = np.full(n_steps, 24.0)
        x_est_ekf = np.zeros(n_steps)
        x_ekf_cur = 0.55
        P_ekf = 0.04

        T_est_sys15 = np.zeros(n_steps)
        x_est_sys15 = np.zeros(n_steps)
        x_std_sys15 = np.zeros(n_steps)
        fq_eff_sys15 = np.zeros(n_steps)
        fq_unmod_arr = np.zeros(n_steps)
        crlb_sys15 = np.zeros(n_steps)
        mod_active_arr = np.zeros(n_steps, dtype=bool)

        # SYS-15 Kalman T filter state
        T_kal = 24.0
        P_T_kal = 9.0

        # SYS-15 Bayesian x posterior (Gaussian prior around 0.55)
        post_x = np.exp(-0.5 * ((x_grid - 0.55) / 0.12) ** 2)
        post_x /= np.sum(post_x)

        # Precompute blind lookup curve at T_nom = 24 mK
        P1_nom_grid, _, _ = tables.eval_readout_vec(x_grid, 24.0)

        for k in range(n_steps):
            Tk = float(T_true[k])
            xk = float(x_true[k])

            # ------------------------------------------------------------------
            # 1. SYS-15 Dual-Range MQT Primary Thermometer Kalman Update
            # ------------------------------------------------------------------
            use_mid = T_kal >= 52.0
            mu_true, sd_true = tables.mqt_observation_stats(Tk, use_mid)
            obs_dphi = mu_true + rng.normal(0.0, sd_true / math.sqrt(n_mqt_shots))

            # Predict T_kal with random-walk process variance
            P_T_pred = P_T_kal + 4.5
            mu_pred, sd_pred = tables.mqt_observation_stats(T_kal, use_mid)
            mu_p, _ = tables.mqt_observation_stats(T_kal + 0.5, use_mid)
            mu_m, _ = tables.mqt_observation_stats(T_kal - 0.5, use_mid)
            H_T = (mu_p - mu_m) / 1.0  # d(mean_dphi)/dT
            R_T = (sd_pred**2) / n_mqt_shots
            S_T = H_T * P_T_pred * H_T + R_T
            K_T = (P_T_pred * H_T) / max(S_T, 1e-18)
            T_kal = float(np.clip(T_kal + K_T * (obs_dphi - mu_pred), 16.0, 125.0))
            P_T_kal = float((1.0 - K_T * H_T) * P_T_pred)
            T_est_sys15[k] = T_kal

            # ------------------------------------------------------------------
            # 2. Blind Fixed-Bias Controller (no T, no filtering, fixed bias=0)
            # ------------------------------------------------------------------
            p1_b_true, _, _ = tables.eval_readout_vec(np.array([xk]), Tk)
            y_b = rng.binomial(n_qubit_shots, float(p1_b_true[0])) / n_qubit_shots
            # Naive nearest-match inversion at T_nom = 24 mK
            idx_b = int(np.argmin(np.abs(P1_nom_grid - y_b)))
            x_est_blind[k] = float(x_grid[idx_b])

            # ------------------------------------------------------------------
            # 3. Uncalibrated Single-Point EKF (no T, bias=0 -> Fisher-Zero trap!)
            # ------------------------------------------------------------------
            P_ekf_pred = P_ekf + 0.0012
            p1_e_true = float(p1_b_true[0])
            y_e = rng.binomial(n_qubit_shots, p1_e_true) / n_qubit_shots
            p1_pred_arr, dp1_pred_arr, _ = tables.eval_readout_vec(np.array([x_ekf_cur]), 24.0)
            p1_pred = float(p1_pred_arr[0])
            H_x = float(dp1_pred_arr[0])  # Vanishes at x_* -> EKF gain K_x -> 0!
            R_x = max(p1_pred * (1.0 - p1_pred) / n_qubit_shots, 1e-5)
            S_x = H_x * P_ekf_pred * H_x + R_x
            K_x = (P_ekf_pred * H_x) / S_x
            x_ekf_cur = float(np.clip(x_ekf_cur + K_x * (y_e - p1_pred), 0.25, 2.20))
            P_ekf = float((1.0 - K_x * H_x) * P_ekf_pred)
            x_est_ekf[k] = x_ekf_cur

            # ------------------------------------------------------------------
            # 4. SYS-15 Autonomous Adaptive Bayesian + Fisher-Zero Modulator
            # ------------------------------------------------------------------
            # Process diffusion on Bayesian grid (1D Gaussian kernel blur)
            kernel_x = np.exp(-0.5 * ((x_grid[:, None] - x_grid[None, :]) / 0.032) ** 2)
            kernel_x /= np.sum(kernel_x, axis=0, keepdims=True)
            prior_x = kernel_x @ post_x
            prior_x = np.maximum(prior_x, 1e-12)
            prior_x /= np.sum(prior_x)

            x_hat_prior = float(np.sum(x_grid * prior_x))
            _, _, fq_unmod = tables.eval_readout_vec(np.array([x_hat_prior]), T_kal)
            fq_unmod_val = float(fq_unmod[0])
            fq_unmod_arr[k] = fq_unmod_val

            # Engage closed-loop AQFP flux-bias locking + symmetric dither around x_opt = 0.45
            # whenever posterior mean enters the Fisher-Zero guard band or FQ drops < 0.25.
            # This translates the probe point to x_eff = x_true + (x_opt - x_hat_prior) +/- dm,
            # keeping the coupler on the steep high-QFI slope outside [0.80, 2.18]!
            engage_mod = bool(abs(x_hat_prior - x_star) < 0.55 or fq_unmod_val < 0.25)
            mod_active_arr[k] = engage_mod

            if engage_mod:
                x_opt_target = 0.45
                dm = 0.12
                bias_center = x_opt_target - x_hat_prior
                bias_plus = bias_center + dm
                bias_minus = bias_center - dm
                m_half = n_qubit_shots // 2

                p1_tp_arr, _, _ = tables.eval_readout_vec(
                    np.array([xk + bias_plus, xk + bias_minus]), Tk
                )
                k_plus = rng.binomial(m_half, float(p1_tp_arr[0]))
                k_minus = rng.binomial(m_half, float(p1_tp_arr[1]))

                p_grid_plus, dp_gp, _ = tables.eval_readout_vec(x_grid + bias_plus, T_kal)
                p_grid_minus, dp_gm, _ = tables.eval_readout_vec(x_grid + bias_minus, T_kal)
                log_lik = (
                    k_plus * np.log(np.clip(p_grid_plus, 1e-6, 1.0 - 1e-6))
                    + (m_half - k_plus) * np.log(np.clip(1.0 - p_grid_plus, 1e-6, 1.0 - 1e-6))
                    + k_minus * np.log(np.clip(p_grid_minus, 1e-6, 1.0 - 1e-6))
                    + (m_half - k_minus) * np.log(np.clip(1.0 - p_grid_minus, 1e-6, 1.0 - 1e-6))
                )
                _, _, fq_true_pm = tables.eval_readout_vec(
                    np.array([xk + bias_plus, xk + bias_minus]), Tk
                )
                fq_eff = 0.5 * (float(fq_true_pm[0]) + float(fq_true_pm[1]))
                ic_p = float(np.interp(xk, x_grid, dp_gp**2 / np.maximum(p_grid_plus * (1.0 - p_grid_plus), 1e-4)))
                ic_m = float(np.interp(xk, x_grid, dp_gm**2 / np.maximum(p_grid_minus * (1.0 - p_grid_minus), 1e-4)))
                ic_eff = 0.5 * (ic_p + ic_m)
            else:
                # Shift bias away from x_* toward optimal sensitivity or probe direct
                p1_tp_arr, _, fq_true_0 = tables.eval_readout_vec(np.array([xk]), Tk)
                k_obs = rng.binomial(n_qubit_shots, float(p1_tp_arr[0]))
                p_grid_0, dp_g0, _ = tables.eval_readout_vec(x_grid, T_kal)
                log_lik = (
                    k_obs * np.log(np.clip(p_grid_0, 1e-6, 1.0 - 1e-6))
                    + (n_qubit_shots - k_obs) * np.log(np.clip(1.0 - p_grid_0, 1e-6, 1.0 - 1e-6))
                )
                fq_eff = float(fq_true_0[0])
                ic_eff = float(np.interp(xk, x_grid, dp_g0**2 / np.maximum(p_grid_0 * (1.0 - p_grid_0), 1e-4)))

            log_lik -= float(np.max(log_lik))
            post_x = prior_x * np.exp(log_lik)
            post_x = np.maximum(post_x, 1e-15)
            post_x /= np.sum(post_x)

            x_hat = float(np.sum(x_grid * post_x))
            x_var = float(np.sum(((x_grid - x_hat) ** 2) * post_x))
            x_est_sys15[k] = x_hat
            x_std_sys15[k] = math.sqrt(max(x_var, 1e-10))
            fq_eff_sys15[k] = fq_eff
            crlb_sys15[k] = 1.0 / math.sqrt(max(n_qubit_shots * ic_eff, 1e-6))

        # Per-seed summary metrics
        def _summarize(T_est: np.ndarray, x_est: np.ndarray) -> Dict[str, float]:
            t_rmse = float(np.sqrt(np.mean((T_est - T_true) ** 2)))
            x_rmse = float(np.sqrt(np.mean((x_est - x_true) ** 2)))
            x_post_trap = float(np.mean(np.abs(x_est[75:] - x_true[75:])))
            escaped = float(np.mean(np.abs(x_est[80:] - x_true[80:])) < 0.12)
            # Cycles after step (t>=8s, k>=32) for T error to drop < 5% (or total cycles in >5% error)
            t_err_rel = np.abs(T_est[32:] - T_true[32:]) / T_true[32:]
            bad_cycles = np.where(t_err_rel > 0.05)[0]
            conv_cycles = int(bad_cycles[-1] + 1) if len(bad_cycles) > 0 and bad_cycles[-1] < 30 else (
                0 if len(bad_cycles) == 0 else len(t_err_rel)
            )
            return {
                "T_rmse_mK": t_rmse,
                "T_rel_rmse_pct": float(np.sqrt(np.mean(((T_est - T_true) / T_true) ** 2)) * 100.0),
                "x_rmse": x_rmse,
                "x_post_trap_err": x_post_trap,
                "escaped_fisher_trap": escaped,
                "T_step_settle_cycles": float(conv_cycles),
            }

        metrics_blind.append(_summarize(T_est_blind, x_est_blind))
        metrics_ekf.append(_summarize(T_est_ekf, x_est_ekf))
        metrics_sys15.append(_summarize(T_est_sys15, x_est_sys15))

        if s_idx == 0:
            rep_trace = {
                "t_s": t_arr.tolist(),
                "T_true_mK": T_true.tolist(),
                "T_est_blind_mK": T_est_blind.tolist(),
                "T_est_sys15_mK": T_est_sys15.tolist(),
                "x_true": x_true.tolist(),
                "x_est_blind": x_est_blind.tolist(),
                "x_est_ekf": x_est_ekf.tolist(),
                "x_est_sys15": x_est_sys15.tolist(),
                "x_std_sys15": x_std_sys15.tolist(),
                "fq_unmodulated": fq_unmod_arr.tolist(),
                "fq_effective_sys15": fq_eff_sys15.tolist(),
                "crlb_single_cycle_sys15": crlb_sys15.tolist(),
                "modulation_active": mod_active_arr.tolist(),
            }

    def _agg(m_list: List[Dict[str, float]]) -> Dict[str, float]:
        keys = m_list[0].keys()
        return {k: float(np.mean([m[k] for m in m_list])) for k in keys}

    agg_blind = _agg(metrics_blind)
    agg_ekf = _agg(metrics_ekf)
    agg_sys15 = _agg(metrics_sys15)

    return {
        "n_seeds": n_seeds,
        "n_steps": n_steps,
        "dt_s": dt,
        "x_star": x_star,
        "n_qubit_shots_per_cycle": n_qubit_shots,
        "n_mqt_shots_per_cycle": n_mqt_shots,
        "summary_blind": agg_blind,
        "summary_uncalibrated_ekf": agg_ekf,
        "summary_sys15_adaptive": agg_sys15,
        "crlb_improvement_vs_blind": float(agg_blind["x_rmse"] / max(agg_sys15["x_rmse"], 1e-9)),
        "crlb_improvement_vs_ekf": float(agg_ekf["x_rmse"] / max(agg_sys15["x_rmse"], 1e-9)),
        "post_trap_improvement_vs_ekf": float(
            agg_ekf["x_post_trap_err"] / max(agg_sys15["x_post_trap_err"], 1e-9)
        ),
        "representative_trace": rep_trace,
    }


if __name__ == "__main__":
    res = simulate_closed_loop_autotuning()
    print("Blind:", res["summary_blind"])
    print("Uncalib EKF:", res["summary_uncalibrated_ekf"])
    print("SYS-15 Adaptive:", res["summary_sys15_adaptive"])
    print(
        f"RMSE gains -> vs Blind: {res['crlb_improvement_vs_blind']:.2f}x | "
        f"vs EKF: {res['crlb_improvement_vs_ekf']:.2f}x | "
        f"Post-trap vs EKF: {res['post_trap_improvement_vs_ekf']:.2f}x"
    )
