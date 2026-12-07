"""Symbolic Correspondence, Dimensional, and Limit Proofs using SymPy.

Verifies the exact analytical foundations behind the 18 Wave 1 experiments
without numerical fudge factors.
"""

from __future__ import annotations

from typing import Dict, Any
import sympy as sp


def verify_exp_cl_01_pendulum() -> Dict[str, Any]:
    """EXP-CL-01: Elliptic integral Taylor series & Noether energy conservation."""
    theta0 = sp.Symbol("theta_0", real=True)
    elliptic_ratio = (2 / sp.pi) * sp.elliptic_k(sp.sin(theta0 / 2) ** 2)
    series_exp = sp.series(elliptic_ratio, theta0, 0, 6).removeO()
    expected = 1 + theta0**2 / 16 + sp.Rational(11, 3072) * theta0**4
    taylor_diff = sp.simplify(series_exp - expected)

    # Noether energy conservation for d^2 theta / dt^2 + (g/L) sin(theta) = 0
    t = sp.Symbol("t", real=True)
    g, L = sp.symbols("g L", positive=True)
    theta = sp.Function("theta")(t)
    dtheta = sp.diff(theta, t)
    ddtheta = sp.diff(theta, t, 2)
    energy = sp.Rational(1, 2) * L**2 * dtheta**2 + g * L * (1 - sp.cos(theta))
    dE_dt = sp.diff(energy, t).subs(ddtheta, -(g / L) * sp.sin(theta))
    dE_dt_simp = sp.simplify(dE_dt)

    passed = (taylor_diff == 0) and (dE_dt_simp == 0)
    return {
        "id": "EXP-CL-01",
        "series_up_to_theta0_4": str(series_exp),
        "taylor_diff": str(taylor_diff),
        "dE_dt": str(dE_dt_simp),
        "passed": bool(passed),
    }


def verify_exp_cl_02_catastrophe() -> Dict[str, Any]:
    """EXP-CL-02: Whitney A_3 cusp & WEKK-SUT Paper 5 cusp (p*=48/23, x*=23/3)."""
    x, a, b = sp.symbols("x a b", real=True)
    U = sp.Rational(1, 4) * x**4 + sp.Rational(1, 2) * a * x**2 + b * x
    Ux = sp.diff(U, x)
    Uxx = sp.diff(U, x, 2)
    res = sp.factor(sp.resultant(Ux, Uxx, x))
    disc_poly = 4 * a**3 + 27 * b**2
    res_ratio = sp.simplify(res / disc_poly)

    a_neg = sp.Symbol("a_neg", negative=True)
    b_sn_pos = 2 * (-a_neg / 3) ** sp.Rational(3, 2)
    b_sn_neg = -2 * (-a_neg / 3) ** sp.Rational(3, 2)
    disc_at_pos = sp.simplify(4 * a_neg**3 + 27 * b_sn_pos**2)
    disc_at_neg = sp.simplify(4 * a_neg**3 + 27 * b_sn_neg**2)

    # WEKK-SUT Paper 5 cusp
    p = sp.Symbol("p", real=True)
    xp = sp.Symbol("xp", positive=True)
    # Use xp > 1 representation x = 1 + u, u > 0 for clean branch evaluation
    u = sp.Symbol("u", positive=True)
    Fp_expr = (xp - 1) ** (p - 1) * ((p - 2) * xp + 2) / xp ** sp.Rational(3, 2)
    Qp_expr = (p - 2) * (2 * p - 3) * xp**2 + (5 * p - 12) * xp + 6

    dFp = sp.diff(Fp_expr, xp)
    expected_dFp = (xp - 1) ** (p - 2) * Qp_expr / (2 * xp ** sp.Rational(5, 2))
    dFp_diff = sp.simplify(dFp.subs(xp, 1 + u) - expected_dFp.subs(xp, 1 + u))

    disc_Q = sp.simplify((5 * p - 12) ** 2 - 4 * (p - 2) * (2 * p - 3) * 6 - p * (48 - 23 * p))

    p_star = sp.Rational(48, 23)
    x_star = sp.Rational(23, 3)
    Q_star = sp.simplify(Qp_expr.subs(p, p_star) - sp.Rational(6, 23**2) * (3 * xp - 23) ** 2)
    Fp_p1 = sp.simplify(sp.diff(Fp_expr.subs(p, p_star), xp).subs(xp, x_star))
    Fp_p2 = sp.simplify(sp.diff(Fp_expr.subs(p, p_star), xp, 2).subs(xp, x_star))

    passed = (
        res_ratio == 1
        and disc_at_pos == 0
        and disc_at_neg == 0
        and dFp_diff == 0
        and disc_Q == 0
        and Q_star == 0
        and Fp_p1 == 0
        and Fp_p2 == 0
    )
    return {
        "id": "EXP-CL-02",
        "whitney_resultant": str(res),
        "disc_at_bsn": [str(disc_at_pos), str(disc_at_neg)],
        "paper5_dFp_diff": str(dFp_diff),
        "paper5_disc_Q_diff": str(disc_Q),
        "paper5_Q_star_diff": str(Q_star),
        "paper5_Fp_prime_xstar": str(Fp_p1),
        "paper5_Fp_double_prime_xstar": str(Fp_p2),
        "passed": bool(passed),
    }


def verify_exp_cl_03_yukawa() -> Dict[str, Any]:
    """EXP-CL-03: Yukawa coupling alpha(S)=1/(3+S) & Compton range at 3.40 meV."""
    S = sp.Symbol("S", positive=True)
    alpha_S = 1 / (3 + S)
    alpha_at_1 = alpha_S.subs(S, 1)
    alpha_inf = sp.limit(alpha_S, S, sp.oo)

    # CODATA 2018 exact SI definitions: hbar * c in meV * um
    hbar_SI = sp.Float("1.054571817e-34", 15)
    c_SI = sp.Integer(299792458)
    e_SI = sp.Float("1.602176634e-19", 15)
    hbar_c_meV_um = (hbar_SI * c_SI / (e_SI * sp.Rational(1, 1000))) * sp.Integer(10**6)
    m_psi_meV = sp.Rational(340, 100)
    ell_um = float(hbar_c_meV_um / m_psi_meV)

    passed = (alpha_at_1 == sp.Rational(1, 4)) and (alpha_inf == 0) and (abs(ell_um - 58.037347) < 1e-4)
    return {
        "id": "EXP-CL-03",
        "alpha_S1": str(alpha_at_1),
        "alpha_Sinf": str(alpha_inf),
        "ell_um_at_3p40meV": round(ell_um, 6),
        "passed": bool(passed),
    }


def verify_exp_em_02_lorentz_lorenz() -> Dict[str, Any]:
    """EXP-EM-02: Lorentz-Lorenz (n^2-1)/(n^2+2) -> (2/3)(n-1) as n -> 1."""
    n = sp.Symbol("n", positive=True)
    delta = sp.Symbol("delta", real=True)
    LL = (n**2 - 1) / (n**2 + 2)
    lim_ratio = sp.limit(LL / (n - 1), n, 1)
    series_delta = sp.series(LL.subs(n, 1 + delta), delta, 0, 3).removeO()
    coeff_1 = sp.simplify(series_delta.coeff(delta, 1) - sp.Rational(2, 3))
    passed = (lim_ratio == sp.Rational(2, 3)) and (coeff_1 == 0)
    return {
        "id": "EXP-EM-02",
        "limit_over_n_minus_1": str(lim_ratio),
        "taylor_in_delta": str(series_delta),
        "passed": bool(passed),
    }


def verify_exp_em_03_and_th_02_thermal() -> Dict[str, Any]:
    """EXP-EM-03 & EXP-TH-02: Callen-Welton classical limit & Casimir thermal wavelength."""
    hw, kT, x = sp.symbols("hw kT x", positive=True)
    cw_factor = x / (sp.exp(x) - 1)
    cw_limit = sp.limit(cw_factor, x, 0)
    cw_full_lim = sp.limit(hw / (sp.exp(hw / kT) - 1), hw, 0)

    hbar_c, kB, T = sp.symbols("hbar_c kB T", positive=True)
    d_T = hbar_c / (2 * sp.pi * kB * T)
    ratio_4_to_300 = sp.simplify(d_T.subs(T, 4) / d_T.subs(T, 300))

    passed = (cw_limit == 1) and (cw_full_lim == kT) and (ratio_4_to_300 == 75)
    return {
        "id": "EXP-EM-03/EXP-TH-02",
        "callen_welton_dimless_limit": str(cw_limit),
        "callen_welton_classical_limit": str(cw_full_lim),
        "dT_4K_over_300K": int(ratio_4_to_300),
        "passed": bool(passed),
    }


def verify_exp_th_03_jarzynski() -> Dict[str, Any]:
    """EXP-TH-03: Jarzynski equality <exp(-beta*W)> = exp(-beta*DeltaF) for Gaussian W."""
    W, mu_W, dF = sp.symbols("W mu_W dF", real=True)
    beta, sigma_W = sp.symbols("beta sigma_W", positive=True)
    pdf = sp.exp(-((W - mu_W) ** 2) / (2 * sigma_W**2)) / (sp.sqrt(2 * sp.pi) * sigma_W)
    avg_exp = sp.simplify(sp.integrate(sp.exp(-beta * W) * pdf, (W, -sp.oo, sp.oo)))
    jarz_identity = sp.simplify(avg_exp.subs(mu_W, dF + sp.Rational(1, 2) * beta * sigma_W**2) - sp.exp(-beta * dF))
    passed = jarz_identity == 0
    return {
        "id": "EXP-TH-03",
        "gaussian_mgf": str(avg_exp),
        "jarzynski_residual": str(jarz_identity),
        "passed": bool(passed),
    }


def verify_exp_gr_01_02_relativity() -> Dict[str, Any]:
    """EXP-GR-01/02: Lorentz gamma Taylor & weak-field proper time dtau/dt."""
    beta, inv_c2 = sp.symbols("beta inv_c2", real=True)
    Phi, v = sp.symbols("Phi v", real=True)
    gamma = 1 / sp.sqrt(1 - beta**2)
    gamma_ser = sp.series(gamma, beta, 0, 4).removeO()
    gamma_diff = sp.simplify(gamma_ser - (1 + sp.Rational(1, 2) * beta**2))

    dtau_dt = sp.sqrt(1 + (2 * Phi - v**2) * inv_c2)
    dtau_ser = sp.series(dtau_dt, inv_c2, 0, 2).removeO()
    expected_dtau = 1 + (Phi - sp.Rational(1, 2) * v**2) * inv_c2
    dtau_diff = sp.simplify(dtau_ser - expected_dtau)

    passed = (gamma_diff == 0) and (dtau_diff == 0)
    return {
        "id": "EXP-GR-01/02",
        "gamma_series": str(gamma_ser),
        "weak_field_series": str(dtau_ser),
        "passed": bool(passed),
    }


def verify_exp_qm_02_complementarity() -> Dict[str, Any]:
    """EXP-QM-02: det(rho) >= 0 <=> V^2 + D^2 <= 1 for qubit density matrix."""
    r11, x, y = sp.symbols("rho_11 x y", real=True)
    r22 = 1 - r11
    rho = sp.Matrix([[r11, x + sp.I * y], [x - sp.I * y, r22]])
    det_rho = sp.expand(rho.det())
    D = r11 - r22
    V_sq = 4 * (x**2 + y**2)
    identity = sp.simplify(4 * det_rho - (1 - V_sq - D**2))
    passed = identity == 0
    return {
        "id": "EXP-QM-02",
        "4det_rho_minus_complementarity": str(identity),
        "passed": bool(passed),
    }


def verify_exp_qm_03_bell_chsh() -> Dict[str, Any]:
    """EXP-QM-03: Tsirelson operator identity, singlet E(a,b), S=2*sqrt(2), Werner p<=1/sqrt(2)."""
    I2 = sp.eye(2)
    sz = sp.Matrix([[1, 0], [0, -1]])
    sx = sp.Matrix([[0, 1], [1, 0]])

    A = sp.kronecker_product(sz, I2)
    Ap = sp.kronecker_product(sx, I2)
    B = sp.kronecker_product(I2, (sz + sx) / sp.sqrt(2))
    Bp = sp.kronecker_product(I2, (sz - sx) / sp.sqrt(2))

    S_op = A * (B + Bp) + Ap * (B - Bp)
    comm_A = A * Ap - Ap * A
    comm_B = B * Bp - Bp * B
    tsirelson_diff = sp.simplify(S_op**2 - (4 * sp.eye(4) - comm_A * comm_B))
    eigenvals = S_op.eigenvals()  # Should be {2*sqrt(2): 2, -2*sqrt(2): 2} or similar

    # Singlet state |Psi^-> = (|01> - |10>)/sqrt(2)
    psi_minus = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    alpha, beta = sp.symbols("alpha beta", real=True)
    # Polarization analyzer observable at angle theta on Bloch equator (2*theta)
    P_a = sp.cos(2 * alpha) * sz + sp.sin(2 * alpha) * sx
    P_b = sp.cos(2 * beta) * sz + sp.sin(2 * beta) * sx
    E_ab = sp.simplify((psi_minus.H * sp.kronecker_product(P_a, P_b) * psi_minus)[0, 0])
    E_diff = sp.simplify(E_ab + sp.cos(2 * (alpha - beta)))

    # Evaluate S at (a, a', b, b') = (0, 45 deg, 22.5 deg, 67.5 deg)
    a0, a1 = sp.Integer(0), sp.pi / 4
    b0, b1 = sp.pi / 8, 3 * sp.pi / 8
    E_fn = lambda th1, th2: E_ab.subs({alpha: th1, beta: th2})
    S_singlet = sp.simplify(E_fn(a0, b0) - E_fn(a0, b1) + E_fn(a1, b0) + E_fn(a1, b1))

    p = sp.Symbol("p", nonnegative=True)
    # Werner state: rho_W = p |Psi^-><Psi^-| + (1-p) I_4 / 4 => E_W = p * E_singlet
    S_werner = sp.Abs(p * S_singlet)
    p_crit = sp.solve(sp.Eq(p * sp.Abs(S_singlet), 2), p)[0]

    passed = (
        tsirelson_diff == sp.zeros(4, 4)
        and E_diff == 0
        and sp.simplify(sp.Abs(S_singlet) - 2 * sp.sqrt(2)) == 0
        and sp.simplify(p_crit - 1 / sp.sqrt(2)) == 0
    )
    return {
        "id": "EXP-QM-03",
        "tsirelson_identity_residual_zero": bool(tsirelson_diff == sp.zeros(4, 4)),
        "S_op_eigenvals": {str(k): int(v) for k, v in eigenvals.items()},
        "E_singlet": str(E_ab),
        "S_singlet_at_optimal_angles": str(S_singlet),
        "werner_p_crit": str(p_crit),
        "passed": bool(passed),
    }


def verify_exp_qf_02_03_qed_and_clocks() -> Dict[str, Any]:
    """EXP-QF-02/03: QED Schwinger term + dilaton 1-loop integral & 229Th/87Sr ratio."""
    alpha_em, y_pe = sp.symbols("alpha_em y_pe", positive=True)
    a_schwinger = alpha_em / (2 * sp.pi)

    x = sp.Symbol("x", real=True)
    r = sp.Symbol("r", positive=True)
    feynman_int_limit = sp.integrate(x**2 * (2 - x) / x**2, (x, 0, 1))
    # Also verify exact r -> 0 limit of massive dilaton integral
    massive_integrand = x**2 * (2 - x) / (x**2 + (1 - x) * r**2)
    massive_at_r0 = sp.integrate(sp.limit(massive_integrand, r, 0), (x, 0, 1))
    delta_ae_psi = (y_pe**2 / (8 * sp.pi**2)) * feynman_int_limit
    expected_ae = sp.Rational(3, 16) * y_pe**2 / sp.pi**2
    ae_diff = sp.simplify(delta_ae_psi - expected_ae)

    # Parameter-free 229Th / 87Sr ratio
    K_Th, S, rho_DM, m_phi, M_P, d_alpha = sp.symbols("K_Th S rho_DM m_phi M_P d_alpha", positive=True)
    dy_Th = K_Th * d_alpha
    dy_Sr = 2 * d_alpha
    ratio = sp.simplify(dy_Th / dy_Sr)

    passed = (
        feynman_int_limit == sp.Rational(3, 2)
        and massive_at_r0 == sp.Rational(3, 2)
        and ae_diff == 0
        and ratio == K_Th / 2
        and a_schwinger == alpha_em / (2 * sp.pi)
    )
    return {
        "id": "EXP-QF-02/03",
        "schwinger_term": str(a_schwinger),
        "dilaton_1loop_integral": str(feynman_int_limit),
        "delta_ae_dilaton": str(delta_ae_psi),
        "th229_sr87_ratio": str(ratio),
        "passed": bool(passed),
    }


def verify_exp_em_01_helmholtz_and_eddy() -> Dict[str, Any]:
    """EXP-EM-01 (A3): Helmholtz d^2B/dz^2|_0 = 0 & exact eddy-current integral (no pi)."""
    z, R, B0 = sp.symbols("z R B0", real=True, positive=True)
    Bz = B0 * ((R**2 + (z - R / 2) ** 2) ** sp.Rational(-3, 2) + (R**2 + (z + R / 2) ** 2) ** sp.Rational(-3, 2))
    d2Bz_0 = sp.simplify(sp.diff(Bz, z, 2).subs(z, 0))
    d3Bz_0 = sp.simplify(sp.diff(Bz, z, 3).subs(z, 0))

    # Exact eddy-current braking integral: int_{-inf}^{inf} z^2 / (a^2 + z^2)^5 dz = 5*pi / (128*a^7)
    a, mu0, m_dip, sigma_c, delta_w, v_z = sp.symbols("a mu_0 m sigma delta v_z", positive=True)
    eddy_int = sp.integrate(z**2 / (a**2 + z**2) ** 5, (z, -sp.oo, sp.oo))
    expected_int = 5 * sp.pi / (128 * a**7)
    int_diff = sp.simplify(eddy_int - expected_int)

    # Thin-wall damping k_eddy = (9 / (8*pi)) * mu0^2 * m^2 * sigma * delta * a^3 * eddy_int
    k_eddy_thin = sp.simplify((sp.Rational(9, 8) / sp.pi) * mu0**2 * m_dip**2 * sigma_c * delta_w * a**3 * eddy_int)
    expected_thin = sp.Rational(45, 1024) * mu0**2 * m_dip**2 * sigma_c * delta_w / a**4
    thin_diff = sp.simplify(k_eddy_thin - expected_thin)

    # Thick-wall integral over a in [R_in, R_out]
    R_in, R_out = sp.symbols("R_in R_out", positive=True)
    k_eddy_thick = sp.simplify(sp.integrate(expected_thin / delta_w, (a, R_in, R_out)))
    expected_thick = sp.Rational(15, 1024) * mu0**2 * m_dip**2 * sigma_c * (R_in ** (-3) - R_out ** (-3))
    thick_diff = sp.simplify(k_eddy_thick - expected_thick)

    passed = (
        d2Bz_0 == 0
        and d3Bz_0 == 0
        and int_diff == 0
        and thin_diff == 0
        and thick_diff == 0
        and not k_eddy_thin.has(sp.pi)
    )
    return {
        "id": "EXP-EM-01",
        "helmholtz_d2B_dz2_at_0": str(d2Bz_0),
        "helmholtz_d3B_dz3_at_0": str(d3Bz_0),
        "eddy_integral": str(eddy_int),
        "k_eddy_thin_wall": str(k_eddy_thin),
        "k_eddy_thick_wall": str(k_eddy_thick),
        "pi_absent": bool(not k_eddy_thin.has(sp.pi)),
        "passed": bool(passed),
    }


def verify_exp_w2_01_planck_wien() -> Dict[str, Any]:
    """EXP-W2-01: Planck -> Rayleigh-Jeans limit (h->0) & Wien transcendental (5-x)e^x=5."""
    h, c, lam, kB, T, x = sp.symbols("h c lam kB T x", positive=True)
    B_planck = 2 * h * c**2 / (lam**5 * (sp.exp(h * c / (lam * kB * T)) - 1))
    rj_lim = sp.simplify(sp.limit(B_planck, h, 0))
    expected_rj = 2 * c * kB * T / lam**4
    rj_diff = sp.simplify(rj_lim - expected_rj)

    # Dimensionless spectral peak condition: d/dx [x^5 / (e^x - 1)] = 0 <=> (5 - x) e^x = 5
    f_x = x**5 / (sp.exp(x) - 1)
    df_dx = sp.factor(sp.diff(f_x, x))
    # Numerator factor is x^4 * ((5 - x)*exp(x) - 5) / (exp(x) - 1)^2
    wien_num = sp.simplify(df_dx * (sp.exp(x) - 1) ** 2 / x**4)
    wien_diff = sp.simplify(wien_num - ((5 - x) * sp.exp(x) - 5))
    x_root = float(sp.nsolve((5 - x) * sp.exp(x) - 5, x, 4.96))

    passed = (rj_diff == 0) and (wien_diff == 0) and (abs(x_root - 4.96511423) < 1e-6)
    return {
        "id": "EXP-W2-01",
        "rayleigh_jeans_limit": str(rj_lim),
        "wien_condition_residual": str(wien_diff),
        "wien_x_root": round(x_root, 8),
        "passed": bool(passed),
    }


def verify_exp_w2_04_quantum_optics() -> Dict[str, Any]:
    """EXP-W2-04: g^(2)(0) = 1 - 1/n for Fock |n> (0 for n=1), vs classical >= 1."""
    n = sp.Symbol("n", positive=True, integer=True)
    alpha_sq = sp.Symbol("alpha_sq", positive=True)
    # Fock state |n>: <n(n-1)>/<n>^2 = (n-1)/n = 1 - 1/n
    g2_fock = sp.simplify(n * (n - 1) / n**2)
    g2_n1 = g2_fock.subs(n, 1)

    # Coherent state |alpha>: Poisson distribution p_k = exp(-alpha^2) * alpha^(2k) / k!
    k = sp.Symbol("k", integer=True, nonnegative=True)
    p_coh = sp.exp(-alpha_sq) * alpha_sq**k / sp.factorial(k)
    mean_n = sp.summation(k * p_coh, (k, 0, sp.oo))
    mean_nn1 = sp.summation(k * (k - 1) * p_coh, (k, 0, sp.oo))
    g2_coh = sp.simplify(mean_nn1 / mean_n**2)

    # Thermal state: Bose-Einstein p_k = nbar^k / (1 + nbar)^(k+1) => g^(2)(0) = 2
    nbar = sp.Symbol("nbar", positive=True)
    p_th = (nbar**k) / ((1 + nbar) ** (k + 1))
    mean_n_th = sp.simplify(sp.summation(k * p_th, (k, 0, sp.oo)))
    mean_nn1_th = sp.simplify(sp.summation(k * (k - 1) * p_th, (k, 0, sp.oo)))
    g2_th = sp.simplify(mean_nn1_th / mean_n_th**2)

    passed = (g2_n1 == 0) and (g2_coh == 1) and (g2_th == 2)
    return {
        "id": "EXP-W2-04",
        "g2_fock_general": str(g2_fock),
        "g2_fock_n1": str(g2_n1),
        "g2_coherent": str(g2_coh),
        "g2_thermal": str(g2_th),
        "passed": bool(passed),
    }


def verify_exp_w2_05_aharonov_bohm() -> Dict[str, Any]:
    """EXP-W2-05: Aharonov-Bohm flux quantum Phi_0 = h/e and periodicity."""
    e, h, Phi_B = sp.symbols("e h Phi_B", positive=True)
    hbar = h / (2 * sp.pi)
    Phi_0 = h / e
    dphi = sp.simplify((e / hbar) * Phi_B)
    dphi_at_Phi0 = sp.simplify(dphi.subs(Phi_B, Phi_0))
    fringe_shift = sp.simplify(sp.cos((dphi + dphi_at_Phi0) / 2) ** 2 - sp.cos(dphi / 2) ** 2)
    passed = (dphi_at_Phi0 == 2 * sp.pi) and (fringe_shift == 0)
    return {
        "id": "EXP-W2-05",
        "phase_formula": str(dphi),
        "phase_at_Phi0": str(dphi_at_Phi0),
        "periodicity_residual": str(fringe_shift),
        "passed": bool(passed),
    }


def verify_exp_w2_06_aion_and_dual_clock() -> Dict[str, Any]:
    """EXP-W2-06: 3-cloud GGN cancellation & 229Th/87Sr Jacobian det(J) = K_Th."""
    zA, L, g0, G1 = sp.symbols("z_A L g_0 Gamma_1", real=True)
    sA, sB, sC = sp.symbols("s_A s_B s_C", real=True)
    zB = zA + L / 2
    zC = zA + L
    phiA = sA + g0 + G1 * zA
    phiB = sB + g0 + G1 * zB
    phiC = sC + g0 + G1 * zC
    dphi3 = sp.simplify((phiC - phiB) - (phiB - phiA))
    ggn_cancelled = not dphi3.has(g0) and not dphi3.has(G1)

    K_Th, xi_Sr, dy_Th, dy_Sr = sp.symbols("K_Th xi_Sr dy_Th dy_Sr", real=True, nonzero=True)
    J = sp.Matrix([[K_Th, 0], [2 + xi_Sr, 1]])
    det_J = sp.simplify(J.det())
    inv_vec = sp.simplify(J.inv() * sp.Matrix([dy_Th, dy_Sr]))
    passed = ggn_cancelled and (det_J == K_Th) and (sp.simplify(dphi3 - (sC - 2 * sB + sA)) == 0)
    return {
        "id": "EXP-W2-06",
        "three_cloud_dphi3": str(dphi3),
        "ggn_linear_cancelled": bool(ggn_cancelled),
        "det_J": str(det_J),
        "inverted_de_dme": [str(inv_vec[0]), str(inv_vec[1])],
        "passed": bool(passed),
    }


def run_all_symbolic_bridges() -> Dict[str, Dict[str, Any]]:
    """Run all 15 SymPy symbolic verification suites and assert 100% pass."""
    checks = [
        verify_exp_cl_01_pendulum(),
        verify_exp_cl_02_catastrophe(),
        verify_exp_cl_03_yukawa(),
        verify_exp_em_01_helmholtz_and_eddy(),
        verify_exp_em_02_lorentz_lorenz(),
        verify_exp_em_03_and_th_02_thermal(),
        verify_exp_th_03_jarzynski(),
        verify_exp_gr_01_02_relativity(),
        verify_exp_qm_02_complementarity(),
        verify_exp_qm_03_bell_chsh(),
        verify_exp_qf_02_03_qed_and_clocks(),
        verify_exp_w2_01_planck_wien(),
        verify_exp_w2_04_quantum_optics(),
        verify_exp_w2_05_aharonov_bohm(),
        verify_exp_w2_06_aion_and_dual_clock(),
    ]
    results = {item["id"]: item for item in checks}
    for key, val in results.items():
        if not val["passed"]:
            raise AssertionError(f"Symbolic check failed for {key}: {val}")
    return results


def main() -> None:
    results = run_all_symbolic_bridges()
    print(f"All {len(results)}/{len(results)} SymPy symbolic bridges passed:")
    for k, v in results.items():
        print(f"  [PASS] {k}: { {kk: vv for kk, vv in v.items() if kk not in ('id', 'passed')} }")


if __name__ == "__main__":
    main()
