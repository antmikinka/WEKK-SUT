# Theorem Note H5-M2-IV — Non-Critical Coupled Perturbations, 50-Digit Laplace Peak & Negative-DGP Ghost Islands

- **Track / Parent Series:** Horizon V `M2-IV`, extending [Paper 4A (`paper4_universal_kk_graviton_spectra`)](../../papers/paper4_universal_kk_graviton_spectra/main.tex), [Paper 4B v2 (`paper4b_goldberger_wise_holographic_entanglement`)](../../papers/paper4b_goldberger_wise_holographic_entanglement/main.tex), [`CurvedBraneworldPerturbations.lean`](../../lean/WekkSut/CurvedBraneworldPerturbations.lean), and [`HolographicIslandsAndLaplacePageCurve.lean`](../../lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean) (strictly read-only).
- **Primary Implementation:** [`m2_4_coupled_braneworld_stability.py`](../m2_4_coupled_braneworld_stability.py) · **Verification:** `10/10` SymPy `0`-residual proofs + `50`-digit `mpmath` + SciPy Sturm–Liouville solver.

---

## 1. Main Mathematical Theorems

### Theorem M2-IV.1 (Universal $\mathcal{N}=1$ SUSY Partner Tower & Non-Critical Shift-Breaking $\Delta_V$)
1. With superpotential $W = Z'/(2Z)$ ($Q = \partial_\tau - W$, $H_{\mathrm{grav}} = -\partial_\tau^2 + W^2 + W'$, $H_{\mathrm{rad}} = -\partial_\tau^2 + W^2 - W'$), operator intertwining $Q(H_{\mathrm{grav}}\psi) = H_{\mathrm{rad}}(Q\psi)$ holds identically (`0` residual).
2. On $\mathrm{AdS}_4$ critical braneworlds ($Z = \cos(\alpha\tau)/\kappa_-$, $\alpha^2 = 3|\Lambda_4|$), $V_{\mathrm{rad}}(\tau) = \frac{\alpha^2}{4}\bigl(3\sec^2(\alpha\tau) - 1\bigr)$ has exact analytic eigenfunctions $\phi_1 = \cos^{3/2}(\alpha\tau)$ ($m_1^2 = 2\alpha^2 = 6|\Lambda_4|$) and $\phi_2 = \cos^{3/2}(\alpha\tau)\sin(\alpha\tau)$ ($m_2^2 = 6\alpha^2$), confirmed by our SciPy Sturm–Liouville solver (`N=500`) to `6.82e-5` max relative error across $\ell=1..4$.
3. Perturbing the 5D scalar potential away from Weyl shift-invariance via $V = c_v \chi^{5/3} + \lambda_m \chi^q$ ($q \neq 5/3$) induces exact non-critical source $\Delta_V := 5V - 3\chi V' = (5 - 3q)\lambda_m \chi^q$, continuously shifting the $\mathrm{AdS}_4$ radion eigenvalues across the $\sec^2(\alpha\tau)$ perturbation parameter $\delta_\Delta$ down toward the Breitenlohner–Freedman boundary while preserving bulk kinetic positivity whenever $3\omega(\chi) + 4 > 0$.

### Theorem M2-IV.2 (50-Digit Laplace Limit Certification & Negative-DGP Ghost-Island Window)
For the two-brane Karch–Randall + DGP Planck integral ratio $I_{\mathrm{KR+DGP}}(x_b; \tilde\lambda) / L_5 = f(x_b) + \tilde\lambda$ with $f(x_b) = \tanh x_b + x_b\operatorname{sech}^2 x_b$:
1. Its first derivative is $f'(x_b) = 2(1 - x_b\tanh x_b)\operatorname{sech}^2 x_b$, vanishing uniquely at Laplace's limit constant ($x_*\tanh x_* = 1$):
   $$x_* = 1.19967864025773383391636984864114194426145879\dots$$
   with exact second derivative $f''(x_*) = -2x_*(1 - x_*^{-2}) = -0.7322279221\dots < 0$ (strict global maximum).
2. Extending Paper 4B v2 into negative DGP brane curvature ($\tilde\lambda = \lambda_{\mathrm{DGP}}/L_5 < 0$) reveals three exact ghost regimes:
   - $\tilde\lambda \ge -1$: ghost-free for all large $x_b$, with relative Page-time overshoot $\frac{x_* - 1}{1 + \tilde\lambda}$ amplifying monotonically as $\tilde\lambda \to -1^+$;
   - $\tilde\lambda \in (-x_*, -1)$: **a finite ghost-free Laplace island** centered on $x_*$ where $f(x_b) > -\tilde\lambda$ (e.g., at $\tilde\lambda = -1.15$, ghost-free window $x_b \in [0.850, 1.816]$ with peak $I/L_5 = 0.0497$);
   - $\tilde\lambda \le -x_*$: global 4D spin-2 ghost instability everywhere ($I_{\mathrm{KR+DGP}} \le 0$).
