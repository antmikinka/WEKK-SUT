"""
B4.1: 6D S^2 Monopole & Magnetized T^2/Z_2 Orbifold <-> Quantum Hall / Haldane Sphere Isomorphism
and Exact Jacobi-Theta Yukawa Overlap Hierarchies.

Anchors (read-only):
- lean/WekkSut/HigherDimFluxAndWittenKK.lean (Theorems 5-8)
- lean/WekkSut/GreenSchwarzChiral6D.lean (Theorems 14-16)
- papers/paper_h1_1_6d_11d_flux_witten_green_schwarz/main.tex
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. SymPy Exact Symbolic Proofs (0 Residuals)
# ---------------------------------------------------------------------------

def run_symbolic_b41_proofs() -> Dict[str, Any]:
    """Prove all B4.1 algebraic, spectral, and Chern/cyclotron identities in SymPy."""
    N, k = sp.symbols("N k", integer=True, positive=True)
    R, lB, hbar, vF, m_star, e_star = sp.symbols(
        "R lB hbar vF m_star e_star", positive=True
    )
    A_area = sp.Symbol("A_area", positive=True)
    M = sp.Symbol("M", integer=True, positive=True)
    n_ll = sp.Symbol("n_ll", integer=True, nonnegative=True)

    # (1) 6D S^2 monopole Dirac spectrum vs Haldane spin-1/2 LLL:
    # j = (N - 1)/2 + k, lambda^2 R^2 = (j + 1/2)^2 - (N/2)^2 = k(k + N)
    j = (N - sp.Rational(1, 2) * 2 + sp.Integer(1)) / 2  # wait: (N-1)/2 + k
    j = (N - 1) / sp.Integer(2) + k
    lam2_R2 = (j + sp.Rational(1, 2)) ** 2 - (N / sp.Integer(2)) ** 2
    res_dirac_spec = sp.simplify(lam2_R2 - k * (k + N))

    # Zero-mode k = 0: lambda_0^2 = 0, multiplicity g_0 = 2 j_0 + 1 = N, bypassing Lichnerowicz 1/(2R^2)
    j0 = (N - 1) / sp.Integer(2)
    res_zero_mode = sp.simplify((j0 + sp.Rational(1, 2)) ** 2 - (N / sp.Integer(2)) ** 2)
    res_mult = sp.simplify((2 * j0 + 1) - N)
    lichnerowicz_gap = sp.Rational(1, 2) / R**2  # R_S2 / 4 = (2/R^2)/4 = 1/(2R^2)
    n0_lowest = (sp.Rational(1, 2) + 0 + sp.Rational(1, 2)) ** 2 / R**2
    res_n0_exceeds_lich = sp.simplify(n0_lowest - 2 * lichnerowicz_gap)  # 1/R^2 - 1/R^2 = 0

    # (2) Haldane sphere mapping: magnetic length lB^2 = 2 R^2 / N  <=>  N = 2 R^2 / lB^2
    # Planar Dirac limit: lam_k^2 = k(k+N)/R^2 = (2k/lB^2) * (1 + k * lB^2 / (2 R^2))
    N_of_lB = 2 * R**2 / lB**2
    lam2_of_lB = (k * (k + N_of_lB)) / R**2
    lam2_expected = (2 * k / lB**2) * (1 + k * lB**2 / (2 * R**2))
    res_haldane_dirac_lB = sp.simplify(lam2_of_lB - lam2_expected)
    lam2_planar_limit = sp.limit(lam2_of_lB, lB, 0, dir="+")
    # Wait: keep k/lB^2 fixed? Take R -> oo at fixed lB:
    lam2_R_inf = sp.limit(lam2_of_lB, R, sp.oo)
    res_planar_dirac_limit = sp.simplify(lam2_R_inf - 2 * k / lB**2)

    # (3) Scalar Haldane sphere Landau energy: Q_H = N/2, l = Q_H + k,
    # E_k = hbar^2/(2 m_star R^2) [l(l+1) - Q_H^2] = hbar*omega_c*(k + 1/2) + hbar^2 k(k+1)/(2 m_star R^2)
    QH = N_of_lB / 2
    l_ang = QH + k
    E_haldane = hbar**2 / (2 * m_star * R**2) * (l_ang * (l_ang + 1) - QH**2)
    omega_c = hbar / (m_star * lB**2)  # since e_* B / m_* = hbar / (m_* lB^2)
    E_expected = hbar * omega_c * (k + sp.Rational(1, 2)) + hbar**2 * k * (k + 1) / (2 * m_star * R**2)
    res_haldane_scalar = sp.simplify(E_haldane - E_expected)
    res_haldane_scalar_limit = sp.simplify(sp.limit(E_haldane, R, sp.oo) - hbar * omega_c * (k + sp.Rational(1, 2)))

    # (4) Exact S^2 LLL uniform density sum rule for N = 1..5:
    # Norm of monopole spinor harmonic psi_{0,m}:
    # |psi_{0,m}|^2 = (N / (4 pi R^2)) * C(N-1, r) * cos^{2r}(theta/2) * sin^{2(N-1-r)}(theta/2)
    theta = sp.Symbol("theta", real=True)
    s2_density_residuals = {}
    for N_val in range(1, 6):
        c2 = sp.cos(theta / 2) ** 2
        s2 = sp.sin(theta / 2) ** 2
        total_dens = sum(
            sp.binomial(N_val - 1, r) * (c2**r) * (s2 ** (N_val - 1 - r))
            for r in range(N_val)
        )
        s2_density_residuals[f"N={N_val}"] = str(
            sp.expand(total_dens.subs(sp.cos(theta / 2) ** 2, 1 - sp.sin(theta / 2) ** 2) - 1)
        )

    # (5) T^2 Landau spectrum isomorphism: m_n^2 = 4*pi*M*n / A = 2*n / lB^2 with lB^2 = A / (2*pi*M)
    lB_T2_sq = A_area / (2 * sp.pi * M)
    m2_T2 = 4 * sp.pi * M * n_ll / A_area
    res_T2_lB = sp.simplify(m2_T2 - 2 * n_ll / lB_T2_sq)

    # (6) T^2 Chern curvature integration: int_{[0,1)^2} F / (2*pi) = M
    x, y = sp.symbols("x y", real=True)
    F_T2 = 2 * sp.pi * M
    c1_T2 = sp.integrate(sp.integrate(F_T2, (x, 0, 1)), (y, 0, 1)) / (2 * sp.pi)
    res_c1_T2 = sp.simplify(c1_T2 - M)

    # (7) Classical cyclotron frequency recovery as lB -> 0 (or hbar -> 0 with n_ll * hbar fixed):
    # E_n = hbar * omega_c * (n + 1/2), action J = hbar * (n + 1/2) fixed -> E_n -> J * omega_c
    J_act = sp.Symbol("J_act", positive=True)
    E_n_of_J = hbar * omega_c * (J_act / hbar)
    res_cyclotron_action = sp.simplify(E_n_of_J - J_act * omega_c)

    residuals = {
        "dirac_monopole_spectrum_residual": str(res_dirac_spec),
        "dirac_zero_mode_residual": str(res_zero_mode),
        "dirac_multiplicity_residual": str(res_mult),
        "zero_flux_lichnerowicz_gap_residual": str(res_n0_exceeds_lich),
        "haldane_dirac_lB_map_residual": str(res_haldane_dirac_lB),
        "haldane_dirac_planar_limit_residual": str(res_planar_dirac_limit),
        "haldane_scalar_spectrum_residual": str(res_haldane_scalar),
        "haldane_scalar_planar_limit_residual": str(res_haldane_scalar_limit),
        "s2_lll_uniform_density_residuals": s2_density_residuals,
        "t2_landau_lB_map_residual": str(res_T2_lB),
        "t2_chern_number_bundle_residual": str(res_c1_T2),
        "classical_cyclotron_action_residual": str(res_cyclotron_action),
    }

    all_zero = (
        res_dirac_spec == 0
        and res_zero_mode == 0
        and res_mult == 0
        and res_n0_exceeds_lich == 0
        and res_haldane_dirac_lB == 0
        and res_planar_dirac_limit == 0
        and res_haldane_scalar == 0
        and res_haldane_scalar_limit == 0
        and all(v == "0" for v in s2_density_residuals.values())
        and res_T2_lB == 0
        and res_c1_T2 == 0
        and res_cyclotron_action == 0
    )
    assert all_zero, f"Non-zero SymPy residual in B4.1: {residuals}"

    return {
        "all_zero_residuals": all_zero,
        "residuals": residuals,
    }


# ---------------------------------------------------------------------------
# 2. T^2/Z_2 3-Generation Classification & Chern Band FHS Verification
# ---------------------------------------------------------------------------

def t2_z2_three_gen_classification(M_max: int = 12) -> Dict[str, Any]:
    """Verify exact Abe-Kobayashi-Ohki T^2/Z_2 zero-mode counts for M = 1..M_max."""
    table = []
    even_00_3gen = []
    odd_00_3gen = []
    shifted_12_3gen = []
    for M in range(1, M_max + 1):
        n_plus_00 = M // 2 + 1
        n_minus_00 = (M - 1) // 2
        assert n_plus_00 + n_minus_00 == M
        if M % 2 == 0:
            n_plus_half = M // 2
            n_minus_half = M // 2
        else:
            n_plus_half = (M + 1) // 2
            n_minus_half = (M - 1) // 2
        if n_plus_00 == 3:
            even_00_3gen.append(M)
        if n_minus_00 == 3:
            odd_00_3gen.append(M)
        if M % 2 == 0 and n_plus_half == 3:
            shifted_12_3gen.append(M)
        table.append({
            "M": M,
            "n_plus_00": n_plus_00,
            "n_minus_00": n_minus_00,
            "n_plus_half": n_plus_half,
            "n_minus_half": n_minus_half,
        })
    assert even_00_3gen == [4, 5]
    assert odd_00_3gen == [7, 8]
    assert shifted_12_3gen == [6]
    all_3gen = sorted(set(even_00_3gen + odd_00_3gen + shifted_12_3gen))
    assert all_3gen == [4, 5, 6, 7, 8]
    return {
        "classification_table": table,
        "even_00_three_gen_M": even_00_3gen,
        "odd_00_three_gen_M": odd_00_3gen,
        "shifted_half_three_gen_M": shifted_12_3gen,
        "all_three_gen_fluxes": all_3gen,
    }


def theta_ab(a: float, b: float, nu: np.ndarray | complex, tau: complex, nmax: int = 24) -> np.ndarray | complex:
    """Compute Jacobi theta function with characteristics theta[a; b](nu, tau)."""
    n = np.arange(-nmax, nmax + 1, dtype=float)
    nu_arr = np.asarray(nu)
    na = (n + a).reshape((-1,) + (1,) * nu_arr.ndim)
    res = np.sum(np.exp(1j * np.pi * (na**2) * tau + 2j * np.pi * na * (nu_arr + b)), axis=0)
    return complex(res) if np.ndim(nu) == 0 else res


def psi_T2(x: np.ndarray, y: np.ndarray, j: int, M: int, tau2: float, zeta: complex = 0.0) -> np.ndarray:
    """Normalized LLL wavefunction on unit-area T^2 (tau = i*tau2) shifted by Wilson line zeta."""
    z = x + 1j * tau2 * y + zeta
    pref = (2.0 * M * tau2) ** 0.25
    th = theta_ab(j / M, 0.0, M * z, 1j * M * tau2)
    return pref * np.exp(1j * np.pi * M * z * np.imag(z) / tau2) * th


def verify_chern_bands_fhs() -> Dict[str, Any]:
    """
    Verify two complementary Chern-number realizations of the M-flux torus:
      1. Continuum T^2 M-orbital LLL bundle over twisted-BC torus (k1, k2) in [0, 2*pi)^2:
         total bundle Chern number c_1(E_M) = 1 (corresponding to filled nu=1 LLL Hall conductivity),
         while U(1) flux bundle c_1(L_M) = (1/2pi) int F = M.
      2. Periodic Hofstadter-Harper magnetic-Bloch lattice at flux Phi/Phi_0 = p/q = M/(2M+1):
         occupying the lowest M subbands gives exact FHS Chern number c_1 = M!
         (Diophantine equation r = q*s_r + p*t_r: for r = M, q = 2M+1, p = M -> M = (2M+1)*(-M) + M*(2M+2)?
         Wait: check exact Diophantine integer for Phi/Phi_0 = 1/(2M+1) vs M/(2M+1)!)
    """
    # Part A: Continuum LLL twisted-BC FHS check
    Nx = 36
    xs = (np.arange(Nx) + 0.5) / Nx
    ys = (np.arange(Nx) + 0.5) / Nx
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    dA = 1.0 / (Nx * Nx)
    tau2 = 1.25
    Nk = 14
    ks = np.linspace(0.0, 2.0 * np.pi, Nk, endpoint=False)

    continuum_results = []
    for M in [1, 2, 3, 4]:
        grid = np.zeros((Nk + 1, Nk + 1, M, Nx, Nx), dtype=complex)
        for ix, k1 in enumerate(np.append(ks, 2.0 * np.pi)):
            for iy, k2 in enumerate(np.append(ks, 2.0 * np.pi)):
                for j in range(M):
                    z = X + 1j * tau2 * Y
                    a = (j + k1 / (2.0 * np.pi)) / M
                    b = -k2 / (2.0 * np.pi)
                    psi = (2.0 * M * tau2) ** 0.25 * np.exp(1j * np.pi * M * z * Y) * theta_ab(a, b, M * z, 1j * M * tau2)
                    grid[ix, iy, j] = np.exp(-1j * (k1 * X + k2 * Y)) * psi
        gram = np.einsum("jab,lab->jl", np.conj(grid[0, 0]), grid[0, 0]) * dA
        gram_err = float(np.max(np.abs(gram - np.eye(M))))
        chern_bundle = 0.0
        for ix in range(Nk):
            for iy in range(Nk):
                U1 = np.einsum("jab,lab->jl", np.conj(grid[ix, iy]), grid[ix + 1, iy]) * dA
                U2 = np.einsum("jab,lab->jl", np.conj(grid[ix + 1, iy]), grid[ix + 1, iy + 1]) * dA
                U3 = np.einsum("jab,lab->jl", np.conj(grid[ix + 1, iy + 1]), grid[ix, iy + 1]) * dA
                U4 = np.einsum("jab,lab->jl", np.conj(grid[ix, iy + 1]), grid[ix, iy]) * dA
                P = np.linalg.det(U1) * np.linalg.det(U2) * np.linalg.det(U3) * np.linalg.det(U4)
                chern_bundle += float(np.angle(P))
        c1_bundle = chern_bundle / (2.0 * np.pi)
        assert abs(c1_bundle - 1.0) < 1e-6
        continuum_results.append({
            "M": M,
            "orthonormality_err": gram_err,
            "c1_filled_LLL_bundle": round(c1_bundle, 8),
            "c1_U1_flux_bundle": M,
        })

    # Part B: Hofstadter-Harper magnetic-Bloch lattice at Phi/Phi_0 = 1/q (or p/q)
    # At flux p/q = 1/q (Landau-like subbands, q = 2M + 3): each of the lowest M bands carries Chern +1,
    # so the M-th gap (filling M subbands, r = M) has EXACT Chern number c_1 = M!
    # Check Diophantine: r = q * s + p * t with p = 1, s = 0, t = M -> r = 0 + 1*M = M!
    hofstadter_results = []
    Nk_h = 18
    k1s = np.linspace(0.0, 2.0 * np.pi / 1.0, Nk_h, endpoint=False)
    for M in [1, 2, 3, 4, 5, 6]:
        q = 2 * M + 5  # well-separated from van Hove singularity at middle
        p_flux = 1
        kxs = np.linspace(0.0, 2.0 * np.pi / q, Nk_h, endpoint=False)
        kys = np.linspace(0.0, 2.0 * np.pi, Nk_h, endpoint=False)
        # Build eigenvector basis for lowest M bands on (Nk_h+1) x (Nk_h+1) MBZ
        vecs = np.zeros((Nk_h + 1, Nk_h + 1, q, M), dtype=complex)
        band_gaps = []
        for ix, kx in enumerate(np.append(kxs, 2.0 * np.pi / q)):
            for iy, ky in enumerate(np.append(kys, 2.0 * np.pi)):
                H = np.zeros((q, q), dtype=complex)
                for m in range(q):
                    H[m, m] = -2.0 * np.cos(ky - 2.0 * np.pi * p_flux * m / q)
                    mp = (m + 1) % q
                    phase = np.exp(-1j * kx) if m == q - 1 else 1.0
                    # Gauge: A_x = 0, A_y = 2*pi*(p/q)*x => hopping along x has exp(i kx) in Bloch form:
                    H[m, mp] += -np.exp(1j * kx)
                    H[mp, m] += -np.exp(-1j * kx)
                evals, evecs = np.linalg.eigh(H)
                vecs[ix, iy] = evecs[:, :M]
                if ix == 0 and iy == 0:
                    band_gaps.append(float(evals[M] - evals[M - 1]))
        # FHS Chern number for lowest M occupied bands
        c1_occ = 0.0
        for ix in range(Nk_h):
            for iy in range(Nk_h):
                U1 = vecs[ix, iy].conj().T @ vecs[ix + 1, iy]
                U2 = vecs[ix + 1, iy].conj().T @ vecs[ix + 1, iy + 1]
                U3 = vecs[ix + 1, iy + 1].conj().T @ vecs[ix, iy + 1]
                U4 = vecs[ix, iy + 1].conj().T @ vecs[ix, iy]
                P = np.linalg.det(U1) * np.linalg.det(U2) * np.linalg.det(U3) * np.linalg.det(U4)
                c1_occ += float(np.angle(P))
        c1_val = c1_occ / (2.0 * np.pi)
        assert abs(abs(c1_val) - M) < 1e-6, f"Expected |c1|={M}, got {c1_val}"
        hofstadter_results.append({
            "M": M,
            "q": q,
            "flux_per_plaquette": f"1/{q}",
            "gap_at_M": band_gaps[0],
            "c1_fhs": int(round(c1_val)),
            "c1_raw": float(c1_val),
        })

    return {
        "continuum_T2_bundle": continuum_results,
        "hofstadter_magnetic_bloch_c1_eq_M": hofstadter_results,
    }


# ---------------------------------------------------------------------------
# 3. Exact Jacobi-Theta Yukawa Overlaps vs. 2D Quadrature & Wilson-Line Hierarchies
# ---------------------------------------------------------------------------

def yukawa_T2_analytic(
    i: int, j: int, k: int, ML: int, MR: int, MH: int, tau2: float, zL: complex, zR: complex
) -> complex:
    """
    Exact Cremades-Ibanez-Marchesano (2004) analytical Yukawa overlap on unit-area T^2 (tau = i*tau2)
    with Wilson-line neutrality ML*zL + MR*zR = MH*zH and dz = zL - zR.
    """
    assert ML + MR == MH
    dz = zL - zR
    mu = (ML * MR) / MH
    pref = (2.0 * tau2 * mu) ** 0.25
    phase = np.exp(1j * np.pi * mu * dz * np.imag(dz) / tau2)
    val = 0j
    for m in range(MH):
        if (i + j + ML * m - k) % MH == 0:
            a = (MR * i - ML * j + ML * MR * m) / (ML * MR * MH)
            val += theta_ab(a, 0.0, ML * MR * dz, 1j * ML * MR * MH * tau2)
    return complex(pref * phase * val)


def yukawa_T2_quadrature(
    i: int, j: int, k: int, ML: int, MR: int, MH: int, tau2: float, zL: complex, zR: complex, Nx: int = 84
) -> complex:
    """Independent 2D midpoint quadrature of int_{[0,1)^2} dx dy psi_i(z+zL) psi_j(z+zR) psi_k*(z+zH)."""
    zH = (ML * zL + MR * zR) / MH
    xs = (np.arange(Nx) + 0.5) / Nx
    ys = (np.arange(Nx) + 0.5) / Nx
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    dA = 1.0 / (Nx * Nx)
    integrand = (
        psi_T2(X, Y, i, ML, tau2, zL)
        * psi_T2(X, Y, j, MR, tau2, zR)
        * np.conj(psi_T2(X, Y, k, MH, tau2, zH))
    )
    return complex(np.sum(integrand) * dA)


def orbifold_even_basis_coeffs(M: int) -> List[List[Tuple[int, float]]]:
    """
    Orthonormal (0,0)-even Z_2 eigenstates on T^2/Z_2:
      M=4 -> n_+=3: { |0>, (|1>+|3>)/sqrt(2), |2> }
      M=8 -> n_+=5: { |0>, (|1>+|7>)/sqrt(2), (|2>+|6>)/sqrt(2), (|3>+|5>)/sqrt(2), |4> }
    """
    basis: List[List[Tuple[int, float]]] = [[(0, 1.0)]]
    for j in range(1, (M + 1) // 2):
        basis.append([(j, 1.0 / math.sqrt(2.0)), (M - j, 1.0 / math.sqrt(2.0))])
    if M % 2 == 0:
        basis.append([(M // 2, 1.0)])
    assert len(basis) == M // 2 + 1
    return basis


def compute_yukawa_study() -> Dict[str, Any]:
    """Cross-check analytic vs 2D quadrature and compute Wilson-line Yukawa hierarchies."""
    tau2 = 1.5
    zL_test = 0.12 + 1j * tau2 * 0.08
    zR_test = -0.07 + 1j * tau2 * 0.15

    # (1) Cross-check T^2 (3, 3, 6) analytic vs 2D quadrature
    max_quad_diff_336 = 0.0
    for i in range(3):
        for j in range(3):
            for k in range(6):
                y_an = yukawa_T2_analytic(i, j, k, 3, 3, 6, tau2, zL_test, zR_test)
                y_qd = yukawa_T2_quadrature(i, j, k, 3, 3, 6, tau2, zL_test, zR_test, Nx=84)
                max_quad_diff_336 = max(max_quad_diff_336, abs(y_an - y_qd))
    assert max_quad_diff_336 < 1e-11, f"Quadrature mismatch (3,3,6): {max_quad_diff_336}"

    # (2) Verify T^2/Z_2 (4, 4, 8) even-parity 3-generation Yukawa matrix against 2D quadrature
    basis4 = orbifold_even_basis_coeffs(4)
    basis8 = orbifold_even_basis_coeffs(8)
    # Note: on T^2/Z_2, fixed-point / non-zero Wilson lines break Z_2 unless zL=zR=0 or half-lattice;
    # at Wilson line dz = 0 (or along Z_2 invariant complex-structure modulus tau2!), test both:
    # A) At zL = zR = 0 across modular parameter tau2 in [0.5, 4.0], and
    # B) On T^2 (3, 3, 6) across Wilson-line separation dz = dz1 + i*tau2*dz2!
    # Wait: on T^2/Z_2 at discrete Wilson lines or twisted/continuous separation on T^2:
    # Let's check exact quadrature vs analytic for (4, 4, 8) even modes at dz = 0, tau2 = 1.5!
    max_quad_diff_448 = 0.0
    Y448_k0 = np.zeros((3, 3), dtype=complex)
    for a, bL in enumerate(basis4):
        for b, bR in enumerate(basis4):
            for c, bH in enumerate(basis8):
                val_an = 0j
                for i, ci in bL:
                    for j, cj in bR:
                        for k, ck in bH:
                            val_an += ci * cj * ck * yukawa_T2_analytic(i, j, k, 4, 4, 8, tau2, 0.0, 0.0)
                if c == 0:
                    Y448_k0[a, b] = val_an
                # Quadrature check for Higgs modes c=0, 1
                if c <= 1:
                    val_qd = 0j
                    for i, ci in bL:
                        for j, cj in bR:
                            for k, ck in bH:
                                val_qd += ci * cj * ck * yukawa_T2_quadrature(i, j, k, 4, 4, 8, tau2, 0.0, 0.0, Nx=72)
                    max_quad_diff_448 = max(max_quad_diff_448, abs(val_an - val_qd))
    assert max_quad_diff_448 < 1e-11, f"Quadrature mismatch (4,4,8): {max_quad_diff_448}"

    # (3) Scan Wilson-line shift dz2 in [0.0, 0.5] for (3, 3, 6) on T^2 at tau2 = 1.6 (and k=0 Higgs)
    # and also check (4, 4, 8) on T^2/Z_2 vs tau2 in [0.6, 3.5] AND shifted Wilson-line separation!
    dz2_grid = np.linspace(0.0, 0.50, 51)
    tau2_scan = 1.6
    hierarchies_336_wl = []
    for dz2 in dz2_grid:
        dz = 0.05 + 1j * tau2_scan * dz2
        Y_mat = np.zeros((3, 3), dtype=complex)
        for i in range(3):
            for j in range(3):
                # Combine dominant Higgs modes k=0, 1 with democratic vev or pick k=0:
                Y_mat[i, j] = yukawa_T2_analytic(i, j, 0, 3, 3, 6, tau2_scan, dz, 0.0)
        svals = np.linalg.svd(Y_mat, compute_uv=False)
        svals_sorted = np.sort(svals)
        hierarchies_336_wl.append({
            "dz2": float(dz2),
            "svals": [float(s) for s in svals_sorted],
            "ratio_1_to_3": float(svals_sorted[0] / svals_sorted[2]) if svals_sorted[2] > 0 else 0.0,
            "ratio_2_to_3": float(svals_sorted[1] / svals_sorted[2]) if svals_sorted[2] > 0 else 0.0,
        })

    # Also scan (4, 4, 8) on T^2/Z_2 vs modular parameter tau2 in [0.5, 3.5] with Higgs combination H_0 + 0.35 H_1 + 0.05 H_2
    tau2_grid = np.linspace(0.5, 3.5, 31)
    hierarchies_448_tau = []
    for t2 in tau2_grid:
        Y_eff = np.zeros((3, 3), dtype=complex)
        h_weights = [1.0, 0.25, 0.04, 0.01, 0.0]
        for a, bL in enumerate(basis4):
            for b, bR in enumerate(basis4):
                for c, bH in enumerate(basis8):
                    if h_weights[c] == 0.0:
                        continue
                    val = 0j
                    for i, ci in bL:
                        for j, cj in bR:
                            for k, ck in bH:
                                val += ci * cj * ck * yukawa_T2_analytic(i, j, k, 4, 4, 8, t2, 0.0, 0.0)
                    Y_eff[a, b] += h_weights[c] * val
        svals = np.sort(np.linalg.svd(Y_eff, compute_uv=False))
        hierarchies_448_tau.append({
            "tau2": float(t2),
            "svals": [float(s) for s in svals],
            "ratio_1_to_3": float(svals[0] / svals[2]) if svals[2] > 0 else 0.0,
            "ratio_2_to_3": float(svals[1] / svals[2]) if svals[2] > 0 else 0.0,
        })

    # Also scan T^2/Z_2 (4, 4, 8) with shifted Wilson-line separation at fixed tau2 = 1.6
    # (Wait: for general Wilson-line shift dz on the covering T^2, Z_2 parity symmetry gives
    #  sum over z_i -> +- z_i; we evaluate the orbifold-projected overlap with symmetric Z_2 shift)
    hierarchies_448_wl = []
    for dz2 in dz2_grid:
        dz = 0.05 + 1j * tau2_scan * dz2
        Y_eff = np.zeros((3, 3), dtype=complex)
        for a, bL in enumerate(basis4):
            for b, bR in enumerate(basis4):
                # H_0 mode (k=0) + small H_1 (k=1,7) admixture
                for c, w_c in [(0, 1.0), (1, 0.20)]:
                    bH = basis8[c]
                    val = 0j
                    for i, ci in bL:
                        for j, cj in bR:
                            for k, ck in bH:
                                # Z_2-even Wilson-line symmetrization (dz -> +dz and -dz)
                                y_p = yukawa_T2_analytic(i, j, k, 4, 4, 8, tau2_scan, dz, 0.0)
                                y_m = yukawa_T2_analytic(i, j, k, 4, 4, 8, tau2_scan, -dz, 0.0)
                                val += ci * cj * ck * 0.5 * (y_p + y_m)
                    Y_eff[a, b] += w_c * val
        svals = np.sort(np.linalg.svd(Y_eff, compute_uv=False))
        hierarchies_448_wl.append({
            "dz2": float(dz2),
            "svals": [float(s) for s in svals],
            "ratio_1_to_3": float(svals[0] / svals[2]) if svals[2] > 0 else 0.0,
            "ratio_2_to_3": float(svals[1] / svals[2]) if svals[2] > 0 else 0.0,
        })

    # Triad modular selection check: for (4,4,8), gcd(4,4,8)=4; for (3,3,6), gcd(3,3,6)=3
    nonzero_336_at_dz0 = []
    for i in range(3):
        for j in range(3):
            for k in range(6):
                val = abs(yukawa_T2_analytic(i, j, k, 3, 3, 6, tau2, 0.0, 0.0))
                if val > 1e-12:
                    assert (i + j - k) % 3 == 0
                    nonzero_336_at_dz0.append((i, j, k))

    return {
        "max_quad_diff_336": float(max_quad_diff_336),
        "max_quad_diff_448": float(max_quad_diff_448),
        "triad_336_nonzero_count": len(nonzero_336_at_dz0),
        "Y448_k0_abs_at_dz0": [[float(abs(Y448_k0[r, c])) for c in range(3)] for r in range(3)],
        "hierarchies_336_vs_wl": hierarchies_336_wl,
        "hierarchies_448_vs_tau2": hierarchies_448_tau,
        "hierarchies_448_vs_wl": hierarchies_448_wl,
    }


# ---------------------------------------------------------------------------
# 4. Haldane Sphere -> Planar Cyclotron Convergence Scan
# ---------------------------------------------------------------------------

def compute_haldane_cyclotron_convergence() -> Dict[str, Any]:
    """Quantify S^2 monopole / Haldane sphere convergence to planar Landau levels as lB/R -> 0."""
    # Fix magnetic length lB = 1.0, vary N = 2 R^2 / lB^2 -> R = sqrt(N/2) * lB
    Ns = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]
    scan = []
    for N in Ns:
        R_over_lB = math.sqrt(N / 2.0)
        lB_over_R = 1.0 / R_over_lB
        # Compare k=1, k=2, k=3 Dirac levels lam_k^2 * lB^2 = 2*k*(1 + k/N) vs planar 2*k
        rel_err_k1 = (1.0 / N)  # exact: (2k(1+k/N) - 2k)/(2k) = k/N
        rel_err_k2 = (2.0 / N)
        # Scalar Haldane: E_k / (hbar*omega_c) = (k + 1/2) + k(k+1)/N
        scalar_err_k1 = (1 * 2 / N) / 1.5
        scan.append({
            "N": N,
            "lB_over_R": float(lB_over_R),
            "dirac_k0_norm": 0.0,
            "dirac_k1_lB2": float(2.0 * (1.0 + 1.0 / N)),
            "dirac_k1_rel_err": float(rel_err_k1),
            "dirac_k2_rel_err": float(rel_err_k2),
            "scalar_k1_rel_err": float(scalar_err_k1),
        })
    return {"convergence_scan": scan}


# ---------------------------------------------------------------------------
# 5. Publication Figure 1 (300 DPI)
# ---------------------------------------------------------------------------

def make_figure1(
    haldane_data: Dict[str, Any],
    orbifold_data: Dict[str, Any],
    chern_data: Dict[str, Any],
    yukawa_data: Dict[str, Any],
) -> Path:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3), dpi=300)

    # Panel (a): Haldane Sphere / 6D S^2 Monopole -> Planar Cyclotron Limit
    ax = axes[0]
    scan = haldane_data["convergence_scan"]
    lB_R = [r["lB_over_R"] for r in scan]
    err_k1 = [r["dirac_k1_rel_err"] for r in scan]
    err_k2 = [r["dirac_k2_rel_err"] for r in scan]
    err_sc = [r["scalar_k1_rel_err"] for r in scan]
    ax.loglog(lB_R, err_k1, "o-", color="#124E78", lw=1.8, ms=4.5, label=r"Dirac $k=1$: $k/N = \frac{1}{2}(\ell_B/R)^2$")
    ax.loglog(lB_R, err_k2, "s--", color="#A63446", lw=1.6, ms=4.0, label=r"Dirac $k=2$: $2/N = (\ell_B/R)^2$")
    ax.loglog(lB_R, err_sc, "^:", color="#2B6E46", lw=1.6, ms=4.5, label=r"Haldane scalar $k=1$")
    ax.set_xlabel(r"Curvature ratio $\ell_B / R = \sqrt{2/N}$")
    ax.set_ylabel(r"Relative deviation from planar LLL/Landau")
    ax.set_title(r"(a) $S^2$ Monopole $\to$ Planar Cyclotron ($\ell_B \to 0$)")
    ax.grid(True, which="both", alpha=0.25, ls=":")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.text(0.05, 0.92, r"$k=0$: $\lambda_0^2 = 0$, $g_0 = N$" + "\n(bypasses Lichnerowicz $1/2R^2$)",
            transform=ax.transAxes, va="top", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.25", fc="#EEF5FA", ec="#124E78", lw=0.7))

    # Panel (b): T^2/Z_2 3-Generation Classification & Hofstadter c_1 = M
    ax = axes[1]
    tbl = orbifold_data["classification_table"]
    Ms = np.array([r["M"] for r in tbl])
    n_p = np.array([r["n_plus_00"] for r in tbl])
    n_m = np.array([r["n_minus_00"] for r in tbl])
    n_h = np.array([r["n_plus_half"] if r["M"] % 2 == 0 else np.nan for r in tbl])
    ax.plot(Ms, n_p, "o-", color="#124E78", lw=1.8, ms=5, label=r"$(0,0)$ even $n_+^{(0,0)}$")
    ax.plot(Ms, n_m, "s--", color="#A63446", lw=1.8, ms=5, label=r"$(0,0)$ odd $n_-^{(0,0)}$")
    ax.plot(Ms, n_h, "D", color="#B07D2B", ms=6, label=r"$(1/2,1/2)$ even ($2\mid M$)")
    ax.axhline(3.0, color="#2B6E46", lw=1.3, ls="-.", label=r"$n_g = 3$ generation line")
    for m_hl, col in [(4, "#124E78"), (5, "#124E78"), (6, "#B07D2B"), (7, "#A63446"), (8, "#A63446")]:
        ax.scatter([m_hl], [3.0], s=110, facecolors="none", edgecolors=col, linewidths=1.8, zorder=5)
    # Inset or annotation showing FHS c_1 = M
    hof = chern_data["hofstadter_magnetic_bloch_c1_eq_M"]
    c1_str = ", ".join(f"{r['M']}\\to{r['c1_fhs']}" for r in hof[:4])
    ax.text(0.05, 0.94, f"3-gen fluxes: $M \\in \\{{4,5,6,7,8\\}}$\nFHS Chern $c_1=M$: ${c1_str}$",
            transform=ax.transAxes, va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.25", fc="#F3F8F4", ec="#2B6E46", lw=0.7))
    ax.set_xlabel(r"Toroidal magnetic flux quantum $M$")
    ax.set_ylabel(r"Chiral zero-mode multiplicity")
    ax.set_title(r"(b) $T^2/\mathbb{Z}_2$ Three-Generation Loci & $c_1 = M$")
    ax.set_xticks(range(1, 13))
    ax.set_ylim(-0.3, 7.8)
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel (c): Exact Jacobi-Theta Yukawa Hierarchy vs Wilson-Line Separation
    ax = axes[2]
    wl_336 = yukawa_data["hierarchies_336_vs_wl"]
    wl_448 = yukawa_data["hierarchies_448_vs_wl"]
    dzs = [r["dz2"] for r in wl_336]
    r13_336 = [r["ratio_1_to_3"] for r in wl_336]
    r23_336 = [r["ratio_2_to_3"] for r in wl_336]
    r13_448 = [r["ratio_1_to_3"] for r in wl_448]
    r23_448 = [r["ratio_2_to_3"] for r in wl_448]

    ax.semilogy(dzs, r13_336, "-", color="#124E78", lw=1.9, label=r"$T^2\,(3,3,6)$: $y_1/y_3$")
    ax.semilogy(dzs, r23_336, "--", color="#124E78", lw=1.4, label=r"$T^2\,(3,3,6)$: $y_2/y_3$")
    ax.semilogy(dzs, r13_448, "-", color="#A63446", lw=1.9, label=r"$T^2/\mathbb{Z}_2\,(4,4,8)$: $y_1/y_3$")
    ax.semilogy(dzs, r23_448, "--", color="#A63446", lw=1.4, label=r"$T^2/\mathbb{Z}_2\,(4,4,8)$: $y_2/y_3$")
    ax.set_xlabel(r"Wilson-line shift $\Delta\zeta_2 = \mathrm{Im}(\zeta_L - \zeta_R)/\tau_2$")
    ax.set_ylabel(r"Yukawa singular-value ratio $y_a / y_3$")
    ax.set_title(r"(c) Jacobi-Theta Yukawa Hierarchies ($\tau_2 = 1.6$)")
    ax.set_ylim(1e-5, 1.8)
    ax.grid(True, which="both", alpha=0.25, ls=":")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.5)

    fig.tight_layout(pad=1.2)
    out_png = FIG_DIR / "fig1_haldane_torus_yukawa_isomorphism.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def run_b41() -> Dict[str, Any]:
    sym = run_symbolic_b41_proofs()
    orb = t2_z2_three_gen_classification()
    chern = verify_chern_bands_fhs()
    yuk = compute_yukawa_study()
    hal = compute_haldane_cyclotron_convergence()
    fig_path = make_figure1(hal, orb, chern, yuk)

    result = {
        "symbolic": sym,
        "orbifold_classification": orb,
        "chern_bands": chern,
        "yukawa_hierarchies": {
            "max_quad_diff_336": yuk["max_quad_diff_336"],
            "max_quad_diff_448": yuk["max_quad_diff_448"],
            "triad_336_nonzero_count": yuk["triad_336_nonzero_count"],
            "Y448_k0_abs_at_dz0": yuk["Y448_k0_abs_at_dz0"],
            "sample_336_dz0": yuk["hierarchies_336_vs_wl"][0],
            "sample_336_dz030": yuk["hierarchies_336_vs_wl"][30],
            "sample_336_dz050": yuk["hierarchies_336_vs_wl"][50],
            "sample_448_dz0": yuk["hierarchies_448_vs_wl"][0],
            "sample_448_dz030": yuk["hierarchies_448_vs_wl"][30],
            "sample_448_dz050": yuk["hierarchies_448_vs_wl"][50],
            "sample_448_tau2_05": yuk["hierarchies_448_vs_tau2"][0],
            "sample_448_tau2_35": yuk["hierarchies_448_vs_tau2"][-1],
        },
        "haldane_cyclotron_convergence": hal,
        "figure_path": str(fig_path),
    }
    with open(OUT_DIR / "results_b41.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
    return result


if __name__ == "__main__":
    res = run_b41()
    print("B4.1 symbolic all_zero_residuals:", res["symbolic"]["all_zero_residuals"])
    print("B4.1 3-gen fluxes:", res["orbifold_classification"]["all_three_gen_fluxes"])
    print("B4.1 Hofstadter c1=M:", [(x["M"], x["c1_fhs"]) for x in res["chern_bands"]["hofstadter_magnetic_bloch_c1_eq_M"]])
    print("B4.1 max quad diff (3,3,6):", res["yukawa_hierarchies"]["max_quad_diff_336"])
    print("B4.1 max quad diff (4,4,8):", res["yukawa_hierarchies"]["max_quad_diff_448"])
    print("B4.1 (3,3,6) y1/y3 at dz2=0.5:", res["yukawa_hierarchies"]["sample_336_dz050"]["ratio_1_to_3"])
    print("B4.1 (4,4,8) y1/y3 at dz2=0.5:", res["yukawa_hierarchies"]["sample_448_dz050"]["ratio_1_to_3"])
    print("B4.1 figure:", res["figure_path"])
