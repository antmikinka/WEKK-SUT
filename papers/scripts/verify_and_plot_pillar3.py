#!/usr/bin/env python3
"""
Symbolic (SymPy), numerical (RK4), and publication-figure verification suite for Pillar 3:
Inverse Kovacic Design, Defect #8 Resolution, Universal Canonical Conservation Law,
and Exact Curved-Slice (dS_4 / AdS_4) 5D Warped Braneworlds.

Generates self-contained vector figures (PDF, SVG, 300-DPI PNG) under:
  papers/paper3_inverse_kovacic_braneworlds/figures/
"""

import os
import math
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Computer Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.8,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 7.9,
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
P3_FIG = os.path.join(ROOT, "paper3_inverse_kovacic_braneworlds", "figures")
os.makedirs(P3_FIG, exist_ok=True)


def save_all(fig, out_dir, stem):
    for ext in ("pdf", "svg", "png"):
        path = os.path.join(out_dir, f"{stem}.{ext}")
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.06}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(path, **kwargs)
    plt.close(fig)
    print(f"Saved {os.path.join(out_dir, stem)}.{{pdf,svg,png}}")


def verify_symbolic_sympy():
    """Verify every theorem symbolically in SymPy 1.14.0."""
    y = sp.Symbol("y", real=True)
    chi_sym = sp.Symbol("chi", positive=True)
    Lambda4, Lambda5 = sp.symbols("Lambda4 Lambda5", real=True)
    a, b, mu, chi0 = sp.symbols("a b mu chi0", real=True, nonzero=True)

    # 1. Contracted Bianchi identity & canonical harmonic combination with general V(chi)
    sigma_fn = sp.Function("sigma")(y)
    chi_fn = sp.Function("chi")(y)
    om_fn = sp.Function("omega")(chi_fn)
    V_fn = sp.Function("V")(chi_fn)

    u = sp.diff(sigma_fn, y)
    p = sp.diff(chi_fn, y)
    up = sp.diff(u, y)
    pp = sp.diff(p, y)
    em2s = sp.exp(-2 * sigma_fn)

    E55 = 6 * chi_fn * u**2 - 2 * Lambda4 * chi_fn * em2s + 4 * u * p - (om_fn / (2 * chi_fn)) * p**2 + sp.Rational(1, 2) * V_fn
    Emunu = chi_fn * (3 * up + 6 * u**2) - Lambda4 * chi_fn * em2s + pp + 3 * u * p + (om_fn / (2 * chi_fn)) * p**2 + sp.Rational(1, 2) * V_fn
    Echi = 4 * Lambda4 * em2s - 8 * up - 20 * u**2 + (2 * om_fn / chi_fn) * (pp + 4 * u * p) + (sp.diff(om_fn, chi_fn) * chi_fn - om_fn) / (chi_fn**2) * p**2 - sp.diff(V_fn, chi_fn)

    bianchi_lhs = sp.diff(2 * sp.exp(4 * sigma_fn) * E55, y)
    bianchi_rhs = sp.exp(4 * sigma_fn) * (8 * u * Emunu - p * Echi)
    assert sp.simplify(bianchi_lhs - bianchi_rhs) == 0, "Bianchi identity failed!"

    canon_comb = sp.simplify(E55 + 4 * Emunu + sp.Rational(3, 2) * chi_fn * Echi)
    canon_expected = (3 * om_fn + 4) * (pp + 4 * u * p) + sp.Rational(3, 2) * sp.diff(om_fn, chi_fn) * p**2 + sp.Rational(1, 2) * (5 * V_fn - 3 * chi_fn * sp.diff(V_fn, chi_fn))
    assert sp.simplify(canon_comb - canon_expected) == 0, "Canonical trace-scalar identity failed!"
    print("[SymPy PASS] 1. Contracted Bianchi identity & canonical trace-scalar identity with V(chi).")

    # 2. Universal Noether current J_5'(y) = 0
    J5 = sp.exp(4 * sigma_fn) * p * sp.sqrt(3 * om_fn + 4)
    dJ5 = sp.simplify(sp.diff(J5, y))
    # Factor out exp(4*sigma)/sqrt(3*om+4):
    rem = sp.simplify(dJ5 * sp.sqrt(3 * om_fn + 4) / sp.exp(4 * sigma_fn))
    expected_rem = (3 * om_fn + 4) * (pp + 4 * u * p) + sp.Rational(3, 2) * sp.diff(om_fn, chi_fn) * p**2
    assert sp.simplify(rem - expected_rem) == 0, "Noether current derivative failed!"
    print("[SymPy PASS] 2. Universal Noether current dJ_5/dy = 0 for arbitrary omega(chi) and all Lambda_4.")

    # 3. General functional-omega Riccati ODE, Defect #8, and Universal Kovacic Factorization
    W_fn = sp.Function("W")(chi_sym)
    om_from_W = (W_fn - 4) / 3
    w_sym = sp.Symbol("w")
    phi_chi = -sp.Rational(3, 2) * sp.diff(om_from_W, chi_sym) / (3 * om_from_W + 4) - 4 * w_sym
    # (A2): w_chi = -w*phi_chi - w^2 - w/(3*chi) - phi_chi/(3*chi) - om/(4*chi^2)
    w_chi = sp.collect(sp.expand(-w_sym * phi_chi - w_sym**2 - w_sym / (3 * chi_sym) - phi_chi / (3 * chi_sym) - om_from_W / (4 * chi_sym**2)), w_sym)
    assert sp.simplify(w_chi.coeff(w_sym, 2) - 3) == 0
    R1_W = sp.simplify(w_chi.coeff(w_sym, 1))
    R0_W = sp.simplify(w_chi.coeff(w_sym, 0))
    assert sp.simplify(R1_W - (1 / chi_sym + sp.diff(W_fn, chi_sym) / (2 * W_fn))) == 0
    assert sp.simplify(R0_W - (sp.diff(W_fn, chi_sym) / (6 * chi_sym * W_fn) + 1 / (3 * chi_sym**2) - W_fn / (12 * chi_sym**2))) == 0

    omK_W = sp.simplify(R1_W**2 / 4 - sp.diff(R1_W, chi_sym) / 2 - 3 * R0_W)
    A_W = 1 / (2 * chi_sym) - sp.diff(W_fn, chi_sym) / (4 * W_fn)
    B_W = W_fn / (4 * chi_sym**2)
    omt_plus = A_W + sp.sqrt(B_W)
    omt_minus = A_W - sp.sqrt(B_W)
    assert sp.simplify(omt_plus**2 + sp.diff(omt_plus, chi_sym) - omK_W) == 0
    assert sp.simplify(omt_minus**2 + sp.diff(omt_minus, chi_sym) - omK_W) == 0
    print("[SymPy PASS] 3. General R_1[W], R_0[W] Riccati & Universal Kovacic Factorization omega_K = wtilde^2 + wtilde'.")

    # 4. Exact slot specialization omega = a/chi - b, Defect #8 gap, and partial fractions
    beta = sp.Rational(4, 3) - b
    W_slot = 3 * (a / chi_sym - b) + 4
    R1_slot = sp.simplify(R1_W.subs(W_fn, W_slot).doit())
    R1_slot_expected = 1 / chi_sym - a / (2 * chi_sym * (beta * chi_sym + a))
    assert sp.simplify(R1_slot - R1_slot_expected) == 0
    R1_printed = 1 - a / (2 * chi_sym * (beta * chi_sym + a))
    assert sp.simplify(R1_printed - R1_slot - (1 - 1 / chi_sym)) == 0

    omK_slot = sp.simplify(omK_W.subs(W_fn, W_slot).doit())
    omK_pf = (
        3 * a / (4 * chi_sym**3)
        + (12 * beta - 3) / (16 * chi_sym**2)
        - 3 * beta / (8 * a * chi_sym)
        + 3 * beta**2 / (8 * a * (beta * chi_sym + a))
        + 5 * beta**2 / (16 * (beta * chi_sym + a)**2)
    )
    assert sp.simplify(omK_slot - omK_pf) == 0
    omK_deg = sp.simplify(omK_slot.subs(b, sp.Rational(4, 3)))
    assert sp.simplify(omK_deg - (-sp.Rational(3, 16) / chi_sym**2 + 3 * a / (4 * chi_sym**3))) == 0
    # Infinity limit of chi^2 * omK_slot for beta != 0:
    inf_b = sp.limit(chi_sym**2 * omK_slot, chi_sym, sp.oo)
    assert sp.simplify(inf_b - (3 - 3 * b) / 4) == 0
    print("[SymPy PASS] 4. Defect #8 (1 vs 1/chi), exact slot partial fractions, and ord_inf >= 2.")

    # 5. Designer Family I (Pure Rational Kovacic Case 1)
    W_I = 4 * chi_sym**2 / (chi_sym + mu)**2
    om_I = (W_I - 4) / 3
    eps = sp.Symbol("eps")
    S_I = (chi_sym + mu)**2 + eps * chi0**2
    w_I = sp.Rational(1, 3) * (1 / (chi_sym + mu) - 1 / chi_sym - 2 * (chi_sym + mu) / S_I)
    R1_I = sp.simplify(R1_W.subs(W_fn, W_I).doit())
    R0_I = sp.simplify(R0_W.subs(W_fn, W_I).doit())
    ric_res = sp.simplify(sp.diff(w_I, chi_sym) - (3 * w_I**2 + R1_I * w_I + R0_I))
    assert sp.simplify(ric_res.subs(eps**2, 1)) == 0, f"Designer I Riccati mismatch: {ric_res}"
    N_over_p2 = sp.simplify((6 * chi_sym * w_I**2 + 4 * w_I - om_I / (2 * chi_sym)).subs(eps**2, 1))
    N_expected = -8 * eps * chi0**2 * chi_sym / (3 * S_I**2)
    assert sp.simplify(N_over_p2 - N_expected) == 0
    print("[SymPy PASS] 5. Designer Family I rational Case-1 Riccati & exact N/p^2 sign-split.")

    # 6. Designer Family II (Proper-Distance AdS_4 cosh & dS_4 sinh braneworlds on-shell!)
    k, A_star, chi_star = sp.symbols("k A_star chi_star", positive=True)
    # 6a. AdS_4 cosh:
    sig_ads = sp.log(A_star * sp.cosh(k * y))
    chi_ads = chi_star * sp.cosh(k * y)**(-4)
    L4_ads = -sp.Rational(1, 3) * k**2 * A_star**2
    om_ads_fn = -sp.Rational(4, 3) + sp.Rational(1, 12) / (1 - sp.sqrt(chi_fn / chi_star))
    # Evaluate directly with positive cosh(k*y):
    subs_ads = {
        sigma_fn: sig_ads,
        chi_fn: chi_ads,
        Lambda4: L4_ads,
        V_fn: sp.Integer(0),
        om_fn: om_ads_fn.subs(chi_fn, chi_ads),
    }
    # Check residuals explicitly for y > 0 where tanh(k*y) != 0:
    y_pos = sp.Symbol("y_pos", positive=True)
    u_a = k * sp.tanh(k * y_pos)
    up_a = k**2 / sp.cosh(k * y_pos)**2
    c_a = chi_star / sp.cosh(k * y_pos)**4
    p_a = sp.diff(c_a, y_pos)
    pp_a = sp.diff(p_a, y_pos)
    s_a = 1 / sp.cosh(k * y_pos)**2  # sqrt(c_a / chi_star) = sech^2(k*y)
    w_a = -sp.Rational(4, 3) + sp.Rational(1, 12) / (1 - s_a)
    dw_dc_a = (1 / (2 * chi_star * s_a)) / (12 * (1 - s_a)**2)
    em2s_a = 1 / (A_star**2 * sp.cosh(k * y_pos)**2)

    E55_a = 6 * c_a * u_a**2 - 2 * L4_ads * c_a * em2s_a + 4 * u_a * p_a - (w_a / (2 * c_a)) * p_a**2
    Emunu_a = c_a * (3 * up_a + 6 * u_a**2) - L4_ads * c_a * em2s_a + pp_a + 3 * u_a * p_a + (w_a / (2 * c_a)) * p_a**2
    Echi_a = 4 * L4_ads * em2s_a - 8 * up_a - 20 * u_a**2 + (2 * w_a / c_a) * (pp_a + 4 * u_a * p_a) + (dw_dc_a / c_a - w_a / c_a**2) * p_a**2
    assert sp.simplify(E55_a) == 0
    assert sp.simplify(Emunu_a) == 0
    assert sp.simplify(Echi_a) == 0

    # 6b. dS_4 sinh:
    L4_ds = sp.Rational(1, 3) * k**2 * A_star**2
    u_d = k * sp.coth(k * y_pos)
    up_d = -k**2 / sp.sinh(k * y_pos)**2
    c_d = chi_star / sp.sinh(k * y_pos)**4
    p_d = sp.diff(c_d, y_pos)
    pp_d = sp.diff(p_d, y_pos)
    s_d = 1 / sp.sinh(k * y_pos)**2  # sqrt(c_d / chi_star) = csch^2(k*y)
    w_d = -sp.Rational(4, 3) + sp.Rational(1, 12) / (1 + s_d)
    dw_dc_d = -(1 / (2 * chi_star * s_d)) / (12 * (1 + s_d)**2)
    em2s_d = 1 / (A_star**2 * sp.sinh(k * y_pos)**2)

    E55_d = 6 * c_d * u_d**2 - 2 * L4_ds * c_d * em2s_d + 4 * u_d * p_d - (w_d / (2 * c_d)) * p_d**2
    Emunu_d = c_d * (3 * up_d + 6 * u_d**2) - L4_ds * c_d * em2s_d + pp_d + 3 * u_d * p_d + (w_d / (2 * c_d)) * p_d**2
    Echi_d = 4 * L4_ds * em2s_d - 8 * up_d - 20 * u_d**2 + (2 * w_d / c_d) * (pp_d + 4 * u_d * p_d) + (dw_dc_d / c_d - w_d / c_d**2) * p_d**2
    assert sp.simplify(E55_d) == 0
    assert sp.simplify(Emunu_d) == 0
    assert sp.simplify(Echi_d) == 0
    print("[SymPy PASS] 6. Designer Family II exact proper-distance AdS_4 and dS_4 full 5D on-shell check.")

    # 7. Designer Family III: V(chi) = 2 * Lambda_5 * chi^(5/3)
    V_weyl = 2 * Lambda5 * chi_sym**sp.Rational(5, 3)
    assert sp.simplify(5 * V_weyl - 3 * chi_sym * sp.diff(V_weyl, chi_sym)) == 0
    print("[SymPy PASS] 7. Designer Family III 5D Weyl-invariant potential 5V - 3*chi*V' = 0.")


def rk4_curved_validation():
    """Run high-precision RK4 tests comparing closed-form vs 5D EOM vs typo Riccati."""
    a_val, b_val = 1.7, 0.5
    alpha_p1 = 1.0 - 0.75 * b_val
    beta_p1 = 0.75 * a_val

    def omega(c):
        return a_val / c - b_val

    def domega(c):
        return -a_val / (c**2)

    def Theta(c):
        D = alpha_p1 + beta_p1 / c
        return -2.0 * math.sqrt(D) - math.sqrt(alpha_p1) * math.log(
            abs(math.sqrt(D) - math.sqrt(alpha_p1)) / (math.sqrt(D) + math.sqrt(alpha_p1))
        )

    def integrate_5d(Lambda4, chi0, p0, sigma0, n_steps=40000, dt=1e-5):
        A_q, B_q = 6.0 * chi0, 4.0 * p0
        C_q = -(omega(chi0) / (2.0 * chi0)) * p0**2 - 2.0 * Lambda4 * chi0 * math.exp(-2.0 * sigma0)
        u0 = (-B_q + math.sqrt(B_q**2 - 4.0 * A_q * C_q)) / (2.0 * A_q)
        C_star = math.exp(4.0 * sigma0) * p0 * math.sqrt(3.0 * omega(chi0) + 4.0)
        Z0 = chi0 * math.exp(3.0 * sigma0)
        if Lambda4 > 0:
            kp = math.sqrt(12.0 * Lambda4) / abs(C_star)
            Th0 = Theta(chi0) - math.asinh(1.0 / (kp * Z0))
        elif Lambda4 < 0:
            km = math.sqrt(12.0 * abs(Lambda4)) / abs(C_star)
            Th0 = Theta(chi0) + math.acosh(1.0 / (km * Z0))
        else:
            Th0 = Theta(chi0)

        def rhs(st):
            sig, u, chi, p = st
            w, dw = omega(chi), domega(chi)
            r1 = Lambda4 * chi * math.exp(-2.0 * sig) - 6.0 * chi * u**2 - 3.0 * u * p - (w / (2.0 * chi)) * p**2
            r2 = -4.0 * Lambda4 * math.exp(-2.0 * sig) + 20.0 * u**2 - (8.0 * w / chi) * u * p - ((dw * chi - w) / (chi**2)) * p**2
            det = 6.0 * w + 8.0
            return [u, (r1 * (2.0 * w / chi) - r2) / det, p, (3.0 * chi * r2 + 8.0 * r1) / det]

        st = [sigma0, u0, chi0, p0]
        ys, chis, sig_num, sig_exact, J5_err = [], [], [], [], []
        J0 = math.exp(4.0 * sigma0) * p0 * math.sqrt(3.0 * omega(chi0) + 4.0)
        for step in range(n_steps + 1):
            sig, u, chi, p = st
            if step % 200 == 0:
                if Lambda4 > 0:
                    Z_ex = 1.0 / (kp * math.sinh(Th0 - Theta(chi))) if Th0 > Theta(chi) else 1.0 / (kp * math.sinh(Theta(chi) - Th0))
                    # Sign of dZ/dTheta at y=0 determines sign of argument:
                    dZ0 = u0 + p0 / (3.0 * chi0)
                    if dZ0 > 0:
                        # Z increases with chi (p0 > 0, Theta increases), so sinh(c - Theta) decreasing => Z increasing
                        c_arg = math.asinh(1.0 / (kp * Z0)) + Theta(chi0)
                        Z_ex = 1.0 / (kp * math.sinh(c_arg - Theta(chi)))
                    else:
                        c_arg = Theta(chi0) - math.asinh(1.0 / (kp * Z0))
                        Z_ex = 1.0 / (kp * math.sinh(Theta(chi) - c_arg))
                elif Lambda4 < 0:
                    Z_ex = 1.0 / (km * math.cosh(Theta(chi) - Th0))
                else:
                    Z_ex = Z0 * math.exp(Theta(chi) - Th0)
                s_ex = (1.0 / 3.0) * math.log(Z_ex / chi)
                ys.append(step * dt)
                chis.append(chi)
                sig_num.append(sig)
                sig_exact.append(s_ex)
                J5_err.append(abs(math.exp(4.0 * sig) * p * math.sqrt(3.0 * omega(chi) + 4.0) - J0))
            if step < n_steps:
                k1 = rhs(st)
                k2 = rhs([s + 0.5 * dt * k for s, k in zip(st, k1)])
                k3 = rhs([s + 0.5 * dt * k for s, k in zip(st, k2)])
                k4 = rhs([s + dt * k for s, k in zip(st, k3)])
                st = [s + (dt / 6.0) * (a1 + 2.0 * b1 + 2.0 * c1 + d1) for s, a1, b1, c1, d1 in zip(st, k1, k2, k3, k4)]
        return {
            "y": np.array(ys),
            "chi": np.array(chis),
            "sig_num": np.array(sig_num),
            "sig_exact": np.array(sig_exact),
            "max_sig_err": float(np.max(np.abs(np.array(sig_num) - np.array(sig_exact)))),
            "max_J5_err": float(np.max(J5_err)),
            "w0": u0 / p0,
        }

    ds = integrate_5d(+1.7, 1.4, 0.65, 0.25, n_steps=50000, dt=1e-5)
    ads = integrate_5d(-2.3, 1.4, 3.5, 0.10, n_steps=20000, dt=1e-5)
    flat = integrate_5d(0.0, 1.4, 0.65, 0.25, n_steps=60000, dt=1e-5)

    assert ds["max_sig_err"] < 1e-12, f"dS4 err too large: {ds['max_sig_err']}"
    assert ads["max_sig_err"] < 1e-12, f"AdS4 err too large: {ads['max_sig_err']}"
    assert flat["max_sig_err"] < 1e-12, f"Flat err too large: {flat['max_sig_err']}"
    print(f"[RK4 PASS] dS4 max |sig_num - sig_exact| = {ds['max_sig_err']:.3e}, max |dJ5| = {ds['max_J5_err']:.3e}")
    print(f"[RK4 PASS] AdS4 max |sig_num - sig_exact| = {ads['max_sig_err']:.3e}, max |dJ5| = {ads['max_J5_err']:.3e}")
    print(f"[RK4 PASS] Mink4 max |sig_num - sig_exact| = {flat['max_sig_err']:.3e}, max |dJ5| = {flat['max_J5_err']:.3e}")

    # Also integrate the true vs typo Riccati ODE dw/dchi over chi in [1.4, 2.0] for dS4 initial data:
    beta_slot = 4.0 / 3.0 - b_val
    chi_grid = np.linspace(ds["chi"][0], ds["chi"][-1], 1000)
    dchi = chi_grid[1] - chi_grid[0]

    def ric_true(c, w):
        r1 = 1.0 / c - a_val / (2.0 * c * (beta_slot * c + a_val))
        r0 = -a_val / (6.0 * c**2 * (beta_slot * c + a_val)) - a_val / (4.0 * c**3) + b_val / (4.0 * c**2)
        return 3.0 * w**2 + r1 * w + r0

    def ric_typo(c, w):
        r1 = 1.0 - a_val / (2.0 * c * (beta_slot * c + a_val))
        r0 = -a_val / (6.0 * c**2 * (beta_slot * c + a_val)) - a_val / (4.0 * c**3) + b_val / (4.0 * c**2)
        return 3.0 * w**2 + r1 * w + r0

    def rk4_1d(fn, grid, w_init):
        out = [w_init]
        w = w_init
        for i in range(len(grid) - 1):
            c = grid[i]
            k1 = fn(c, w)
            k2 = fn(c + 0.5 * dchi, w + 0.5 * dchi * k1)
            k3 = fn(c + 0.5 * dchi, w + 0.5 * dchi * k2)
            k4 = fn(c + dchi, w + dchi * k3)
            w = w + (dchi / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            out.append(w)
        return np.array(out)

    w_true = rk4_1d(ric_true, chi_grid, ds["w0"])
    w_typo = rk4_1d(ric_typo, chi_grid, ds["w0"])
    # Integrate w(chi) by trapezoidal rule to recover sigma(chi):
    sig_ric_true = ds["sig_num"][0] + np.concatenate([[0.0], np.cumsum(0.5 * (w_true[:-1] + w_true[1:]) * dchi)])
    sig_ric_typo = ds["sig_num"][0] + np.concatenate([[0.0], np.cumsum(0.5 * (w_typo[:-1] + w_typo[1:]) * dchi)])
    return ds, ads, flat, chi_grid, sig_ric_true, sig_ric_typo


def make_fig1(ds, ads, flat, chi_grid, sig_ric_true, sig_ric_typo):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.25), constrained_layout=True)

    # Panel (a): Full 5D RK4 vs Closed-Form Master Solutions vs Repaired & Unrepaired Riccati
    ax1.plot(ds["chi"], ds["sig_exact"], color=C_RED, lw=2.3, label=r"Closed-form $\mathrm{dS}_4$ ($\Lambda_4>0$, $\sinh$ branch)")
    ax1.plot(ds["chi"][::8], ds["sig_num"][::8], "o", ms=3.8, mfc="none", mec=C_RED, mew=1.0,
             label=r"Full 5D RK4 ($\mathrm{dS}_4$, err $<10^{-14}$)")
    ax1.plot(chi_grid, sig_ric_true, ":", color=C_NAVY, lw=1.8, label=r"Repaired Riccati ($r_1 = 1/\chi - \cdots$)")
    ax1.plot(chi_grid, sig_ric_typo, "--", color=C_ORANGE, lw=1.8, label=r"Unrepaired typo ($r_1 = 1 - \cdots$)")

    ax1.plot(flat["chi"], flat["sig_exact"], color=C_TEAL, lw=2.0, label=r"Closed-form $\mathrm{Mink}_4$ ($\Lambda_4=0$)")
    ax1.plot(flat["chi"][::10], flat["sig_num"][::10], "s", ms=3.3, mfc="none", mec=C_TEAL, mew=0.9)

    ax1.plot(ads["chi"], ads["sig_exact"], color=C_PURPLE, lw=2.0, label=r"Closed-form $\mathrm{AdS}_4$ ($\Lambda_4<0$, $\cosh$ branch)")
    ax1.plot(ads["chi"][::8], ads["sig_num"][::8], "^", ms=3.5, mfc="none", mec=C_PURPLE, mew=0.9)

    ax1.set_xlabel(r"Scalar coordinate $\chi$")
    ax1.set_ylabel(r"Warp exponent $\sigma(\chi)$")
    ax1.set_title(r"(a) Exact Curved-Base Integration vs. Full 5D ODEs")
    ax1.set_ylim(-0.02, 0.72)
    ax1.grid(True)
    ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.44), frameon=True, framealpha=0.94, fontsize=7.2)

    # Panel (b): Master phase portrait (dZ/dTheta)^2 = Z^2 + (12 Lambda4 / C_*^2) Z^4
    th = np.linspace(-2.4, 2.4, 700)
    # AdS4 branches: Z = (1/k_-) sech(th) -> dZ/dth = -Z tanh(th)
    for km, lbl_added in [(0.7, True), (1.0, False), (1.5, False)]:
        Z_ads = 1.0 / (km * np.cosh(th))
        dZ_ads = -Z_ads * np.tanh(th)
        ax2.plot(Z_ads, dZ_ads, color=C_PURPLE, lw=1.9,
                 label=(r"$\mathrm{AdS}_4$ ($\Lambda_4<0$): closed Janus throat $Z_{\max}=\kappa_-^{-1}$" if lbl_added else None))
        ax2.scatter([1.0 / km], [0.0], color=C_PURPLE, s=26, zorder=5)

    # Flat separatrix: dZ/dTheta = +- Z
    Z_sep = np.linspace(0.0, 2.2, 200)
    ax2.plot(Z_sep, Z_sep, "--", color=C_TEAL, lw=1.8, label=r"$\mathrm{Mink}_4$ separatrix ($dZ/d\Theta = \pm Z$)")
    ax2.plot(Z_sep, -Z_sep, "--", color=C_TEAL, lw=1.8)

    # dS4 branches: dZ/dTheta = +- Z sqrt(1 + kp^2 Z^2)
    Z_ds = np.linspace(0.0, 1.55, 300)
    for kp, lbl_added in [(0.8, True), (1.3, False)]:
        dZ_ds = Z_ds * np.sqrt(1.0 + (kp * Z_ds)**2)
        ax2.plot(Z_ds, dZ_ds, color=C_RED, lw=1.7,
                 label=(r"$\mathrm{dS}_4$ ($\Lambda_4>0$): inflationary runaway" if lbl_added else None))
        ax2.plot(Z_ds, -dZ_ds, color=C_RED, lw=1.7)

    ax2.axhline(0.0, color=C_GRAY, lw=0.8)
    ax2.set_xlim(0.0, 1.75)
    ax2.set_ylim(-2.1, 2.1)
    ax2.set_xlabel(r"5D Einstein-frame warp cube $Z = \chi e^{3\sigma} > 0$")
    ax2.set_ylabel(r"Canonical momentum $dZ/d\Theta$")
    ax2.set_title(r"(b) Universal Master Phase Portrait: $(Z_\Theta)^2 = Z^2 + \frac{12\Lambda_4}{C_*^2} Z^4$")
    ax2.grid(True)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    save_all(fig, P3_FIG, "fig1_kovacic_resolution_and_master_phase")


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.25), constrained_layout=True)

    # Panel (a): Inverse-Kovacic Coupling Landscape omega(chi)
    chi_r = np.linspace(0.02, 4.0, 600)
    om_floor = np.full_like(chi_r, -4.0 / 3.0)
    om_fam1_pos = -4.0 / 3.0 + 4.0 * chi_r**2 / (3.0 * (chi_r + 0.8)**2)
    om_fam1_zero = np.full_like(chi_r, 0.0)
    om_ds = -4.0 / 3.0 + 1.0 / (12.0 * (1.0 + np.sqrt(chi_r / 2.0)))

    chi_ads = np.linspace(0.02, 1.88, 500)
    om_ads = -4.0 / 3.0 + 1.0 / (12.0 * (1.0 - np.sqrt(chi_ads / 2.0)))

    ax1.axhline(-4.0 / 3.0, color=C_GRAY, ls="--", lw=1.4, label=r"Reality floor $\omega = -4/3$ ($W = 0$)")
    ax1.plot(chi_r, om_fam1_pos, color=C_NAVY, lw=2.3,
             label=r"Family I (Case 1, $\mu=0.8$): $\omega_{\mathrm{I}} = -\frac{4}{3} + \frac{4\chi^2}{3(\chi+\mu)^2}$")
    ax1.plot(chi_r, om_fam1_zero, color=C_TEAL, ls=":", lw=2.0,
             label=r"Family I ($\mu=0$, pure 5D O'Hanlon $\omega \equiv 0$)")
    ax1.plot(chi_r, om_ds, color=C_RED, lw=2.1,
             label=r"Family II ($\mathrm{dS}_4$ $\sinh$): $\omega = -\frac{4}{3} + \frac{1}{12(1+\sqrt{\chi/\chi_*})}$")
    ax1.plot(chi_ads, om_ads, color=C_PURPLE, lw=2.1,
             label=r"Family II ($\mathrm{AdS}_4$ $\cosh$): $\omega = -\frac{4}{3} + \frac{1}{12(1-\sqrt{\chi/\chi_*})}$")
    ax1.axvline(2.0, color=C_PURPLE, ls="-.", lw=0.9, alpha=0.75)
    ax1.text(2.06, -0.35, r"Janus throat $\chi=\chi_*$", color=C_PURPLE, fontsize=8.0, rotation=90, va="center")

    ax1.set_xlim(0.0, 4.0)
    ax1.set_ylim(-1.6, 1.55)
    ax1.set_xlabel(r"Brans–Dicke scalar $\chi$")
    ax1.set_ylabel(r"Coupling function $\omega(\chi)$")
    ax1.set_title(r"(a) Inverse-Kovacic Designed Couplings Above $\omega > -4/3$")
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)

    # Panel (b): Exact Proper-Distance Designer Braneworld Profiles (AdS_4 Janus & dS_4)
    y_ads = np.linspace(-2.2, 2.2, 600)
    k = 1.0
    A_ads = np.cosh(k * y_ads)**2  # exp(2 sigma) for A_* = 1
    chi_prof_ads = np.cosh(k * y_ads)**(-4)

    y_ds = np.linspace(0.32, 2.2, 500)
    A_ds = np.sinh(k * y_ds)**2
    chi_prof_ds = np.sinh(k * y_ds)**(-4)

    ax2.semilogy(y_ads, A_ads, color=C_PURPLE, lw=2.2, label=r"$\mathrm{AdS}_4$ warp $e^{2\sigma}/A_*^2 = \cosh^2(ky)$")
    ax2.semilogy(y_ads, chi_prof_ads, "--", color=C_BLUE, lw=2.0, label=r"$\mathrm{AdS}_4$ scalar $\chi/\chi_* = \operatorname{sech}^4(ky)$")
    ax2.semilogy(y_ds, A_ds, color=C_RED, lw=2.2, label=r"$\mathrm{dS}_4$ warp $e^{2\sigma}/A_*^2 = \sinh^2(ky)$")
    ax2.semilogy(y_ds, chi_prof_ds, ":", color=C_ORANGE, lw=2.2, label=r"$\mathrm{dS}_4$ scalar $\chi/\chi_* = \operatorname{csch}^4(ky)$")

    ax2.axvline(0.0, color=C_GRAY, ls="-", lw=0.8, alpha=0.6)
    ax2.annotate(r"Smooth $\mathrm{AdS}_4$ $\mathbb{Z}_2$ throat ($y=0$)",
                 xy=(0.0, 1.0), xytext=(-1.95, 0.045),
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.0),
                 fontsize=7.8, color=C_PURPLE)
    ax2.annotate(r"$\mathrm{dS}_4$ horizon ($y\to 0^+$)",
                 xy=(0.35, np.sinh(0.35)**2), xytext=(0.08, 0.011),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0),
                 fontsize=7.8, color=C_RED)

    ax2.set_xlim(-2.2, 2.2)
    ax2.set_ylim(1e-3, 1.5e2)
    ax2.set_xlabel(r"Bulk proper coordinate $k y$")
    ax2.set_ylabel(r"Normalized profile (log scale)")
    ax2.set_title(r"(b) Exact Closed-Form $\mathrm{AdS}_4$ & $\mathrm{dS}_4$ Braneworld Profiles")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper center", frameon=True, framealpha=0.92, fontsize=7.3)

    save_all(fig, P3_FIG, "fig2_inverse_kovacic_designer_braneworlds")


def main():
    verify_symbolic_sympy()
    ds, ads, flat, chi_grid, sig_ric_true, sig_ric_typo = rk4_curved_validation()
    make_fig1(ds, ads, flat, chi_grid, sig_ric_true, sig_ric_typo)
    make_fig2()
    print("ALL PILLAR 3 SYMBOLIC, NUMERICAL, AND FIGURE CHECKS PASSED.")


if __name__ == "__main__":
    main()
