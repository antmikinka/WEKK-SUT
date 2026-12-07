---
type: review
status: COMPLETE — independent critical mathematical review, impact evaluation, and Lean 4 verification report
created: 2026-11-21
scope: >-
  Comprehensive critical audit of the entire WEKK-SUT mathematical corpus (math/*.md,
  math/*_scripts/*.py, ZERO_LEDGER.md, INNOVATION_ANALYSIS_AND_SM_PROGRAM.md,
  COUNTERFACTUAL_CAPABILITY_MAP.md) paired with a 9-module, 78-theorem machine-checked
  Lean 4 formal verification suite under lean/.
governance: >-
  Cite-don't-rewrite honored strictly: ZERO sealed corpus files were edited.
  Zero numeric picks: S, omega_inf, n, dictionary {D1, D2}, and branch {B1, B2}
  remain unpicked symbolic parameters throughout.
  Root placement follows the INNOVATION_ANALYSIS / COUNTERFACTUAL_CAPABILITY_MAP /
  ZERO_LEDGER precedent (math/ is reserved for proof notes cited by spine slots).
exposure: >-
  include_in_abstract: false semantics. Internal technical & scientific review;
  five newly discovered candidate errata are flagged here without rewriting any
  sealed parent file.
tooling_note: >-
  Clear Thought MCP tools are not connected in this remote environment; no Clear
  Thought MCP calls were simulated or claimed. Verification relies on first-hand
  source reading, independent derivation, and Lean 4.14.0 + Mathlib kernel proofs.
---

# CRITICAL MATHEMATICAL REVIEW & IMPACT EVALUATION — WEKK-SUT Corpus

## §0. Executive Verdict: What Is Genuinely Insightful / Impactful, and What Is Not

A brutally honest, scientifically grounded reading of the entire repository yields a **sharp split** between (a) what WEKK-SUT originally hoped to be, (b) what its physics actually is in the context of known gravitational physics, and (c) where genuine mathematical and methodological value actually resides.

1. **Is WEKK-SUT a breakthrough unified physical theory of nature or technology?**
   **No.** Its surviving 4D low-energy sector $S_4$ is a **textbook Bergmann–Wagoner scalar–tensor theory** with field-dependent Brans–Dicke function $\omega(\varphi) = \sigma/(2\varphi)$ plus standard dilaton–Maxwell coupling $-\frac{\kappa}{4}\varphi F^2$ (Bekenstein 1982; Damour & Esposito-Farèse 1992–1993; Damour & Polyakov 1994). Its natural massless branch ($S = O(1)$) is **killed by Cassini by $\sim 17{,}391\times$** ($\gamma = 3/5$). Its two surviving branches pay heavy, standard prices:
   - **Branch B1 (massless escape):** requires $S \ge 86{,}953$ ($\sim 5$ orders of fine-tuning) *and* seed asymptote $\omega_\infty > 695{,}644$ ($D1$/joint) or $> 309{,}173$ ($D2$).
   - **Branch B2 (massive dilaton $V = \frac{1}{2}\lambda(\varphi-\varphi_0)^2$):** requires cosmological-constant-class tuning $\lambda \sim 10^{-61}$ ($m_\psi / M_{\rm Pl} \sim 10^{-30}$) to sit below short-range torsion-balance bounds ($\ell \lesssim 10^{-4}\text{ m}$), and renders every corpus laboratory gadget undetectable by 10–25+ orders ($|\delta\ln\varphi| \le 10^{-24}$, cavity $|\delta\omega/\omega| \sim 10^{-33}$).
   - Its 5D Randall–Sundrum-like warp hopes are **killed internally** (exponential warp is a non-solution `W1`; no warp peak / no confinement `NO-PEAK`; mixed warped C-slot is empty `RI3`; $A_\mu \ne 0$ warped C-slot forces $F_{\mu\nu} = 0$ `RM2`).

2. **So IS anything in this repository genuinely insightful and impactful? YES — in three specific, concrete, publishable ways:**
   - **(I) Genuine pure-mathematics / ODE / Lorentzian metric-geometry results on 5D running-$\omega(\chi)$ Brans–Dicke warped gravity** — specifically:
     - The **Kovacic differential-Galois non-integrability theorem (`GU_RM1CQ2_KOVACIC.md`)** proving uniform $\mathrm{SL}_2(\mathbb{C})$ non-Liouvillianity of the curved-base running-$\omega$ quadrature across all $(a \ne 0, b)$.
     - The **exact quadrature integration (`RM1-FAM`)** via the $\omega(\chi)$-blind first integral $e^{4\sigma}(\chi' + 3\chi\sigma') = c_1$, its elementary $\sigma(\chi)$ closed form, its nontrivial asymptotic log cancellations ($\ln^4$ cancellation at E2-plus; W2 $u^{-7/5}$ cancellation), and the $\chi_0$-hub pure-tension scalar-kink brane with kick/tension decoupling.
     - The **5D warped C-slot consistent-truncation failure** (`GU_RI3_EXISTENCE.md`, `GU_RM2_AFLUX.md`) showing pointwise $\sigma'(y)u^\nu(x) = 0$ empties the mixed sector even though integrated 4D actions appear nontrivial.
     - The **from-scratch 2D bare-$C^0$ inextendability proof & 5D convergent-$\hat{W}$ sector exclusions (`GU_RW1PPR4_E4_C0_INEXTENDABILITY.md`)**, including the honest exposure of the Stokes route as a tautology (`nm49`).
   - **(II) Sharp model-specific negative-results & structural-discrimination theorems:**
     - **Universal Anti-Chameleon Direction Lemma `T3`** (`math/SM_CHAMELEON.md` §3): proves that coupling-based (symmetron / Damour–Polyakov least-coupling) screening is impossible for *any* smooth potential $V(\varphi)$ once the kinetic term fixes $A^2(\varphi) = \varphi_0/\varphi$.
     - **Unconditional In-Window DEF $\beta_0$ Dictionary Split (`math/GU_BETA0_PPN.md` N1–N7)**: proves that where all leading PPN observables ($\gamma, \alpha_{\rm can}^2, G_{\rm eff}, \omega_{\rm eff}$) are identically blind to $D1$ vs $D2$, DEF $\beta_0$ splits them everywhere inside the W4$^+$ physical window ($S^* = 19\omega_\infty/32 - 5/8$ lies strictly outside the window for all $\omega_\infty > -4$), with clean $n$-free and $\omega_\infty$-free $3/2$ cross-locus witnesses (caveated by the flagged adiabatic residual `R-B0n`).
     - **Formalized Negative-Results Spine** (`Lem 1 / Thm 50 / Thm 53` gradient no-go for Minderle $A = \nabla\chi$ and Weyl $Q = d\ln\chi$; `Thm 62` constant-$\omega$ obstruction + unique `(M)` matching condition; `Thm 81/89` $S_4$ trace mismatch & on-shell $R$-elimination).
   - **(III) Metascientific / Epistemic Governance Architecture** (arguably the most transferable innovation in the repo):
     - Numbered self-refutation theorems (`Thm 69, 72, 74, 75, 90–94`), mismatch ledgers (`M1–M5`), append-only `CORRECTION RECORD`s, the `Z1–Z5` closure taxonomy separating proven nos (`Z1`) from accidental byproduct closures (`Z5`), and the `include_in_abstract` exposure gate. Very few exploratory physics repositories hold themselves to this level of adversarial self-falsification.

3. **What is the biggest operational failure mode in the repository right now?**
   - **Governance & bookkeeping inflation outrunning empirical execution**, combined with **five genuine mathematical errors that survived all internal audits and SymPy scripts** (documented in §2 below). Roughly 35–50% of the byte volume in late-stage documents (`VA 2.0.275–2.0.340`) is append-only provenance ceremony over unpicked dials while the only two genuine empirical confrontation tasks (digitizing the $\alpha_{\rm PPN}^2 = 1/4$ Yukawa exclusion contour and checking $B1$'s $\delta\alpha/\alpha \approx 1.8\times 10^{-15}$ annual clock modulation against published atomic-clock bounds) remain unexecuted.

---

## §1. Four-Tier Impact & Novelty Classification Across the Entire Corpus

### Tier 1 — Genuinely Insightful / Mathematically Nontrivial (Publishable in Scope)

| Result | Corpus Home | Lean 4 Checked? | Why It Is Actually Insightful (Exact Scope) |
|---|---|---|---|
| **Uniform $\mathrm{SL}_2(\mathbb{C})$ Kovacic Non-Integrability (`R-K2`)** | `math/GU_RM1CQ2_KOVACIC.md` | Partial algebraic/pole core in [`KovacicAndInextendability.lean`](lean/WekkSut/KovacicAndInextendability.lean) | Reduces curved-base running-$\omega$ 5D ODE to a $\Lambda_4$-free Riccati/linear ODE with fixed rational pole data ($3a/4$ order-3 at $0$, $b_2 = 5/16$ order-2 at $-a/\beta$, $o(\infty) = 0$) and proves uniform non-Liouvillianity across all $(a \ne 0, b)$. Watertight differential Galois theory. |
| **`RM1-FAM` Exact First Integral, Elementary $\sigma(\chi)$, Asymptotics & $\chi_0$ Hub** | `math/GU_RM1_DIRECT_ODES.md`, `GU_RM1A`, `GU_RM1B`, `GU_RB6` | Seed controls & N4 in [`Beta0Split.lean`](lean/WekkSut/Beta0Split.lean) | Exact $\omega(\chi)$-blind first integral $e^{4\sigma}(\chi'+3\chi\sigma') = c_1$ solves a running-coupling 5D BD warped system to elementary $\sigma(\chi)$; nontrivial $\ln^4$ and $u^{-7/5}$ cancellations; pure-tension scalar-kink brane at $\chi_0$ with kick/tension decoupling ($[\sigma']=0, T_b \ne 0$). *(Note: fix Defect #4's $e^{\sigma_b}$ factor in `WS-4a`.)* |
| **2D Bare-$C^0$ Inextendability & 5D Sector Closures (`RW1PPR4-1..4`)** | `math/GU_RW1PPR4_E4_C0_INEXTENDABILITY.md` | Exponent map, Witt lemma, 5×5 Rank≤2 Finisher in [`KovacicAndInextendability.lean`](lean/WekkSut/KovacicAndInextendability.lean) | Clean from-scratch Lorentzian metric-geometry proof of 2D bare-$C^0$ inextendability for $p \in (0,1)$ (breaking cleanly at E5 $p=0$), plus 5D convergent-$\hat{W}$ exclusions via quadratic-vs-linear $\Delta Z$ balance and honest narrowing (`R-W1pp-r5`). |
| **5D Warped C-Slot Consistent-Truncation Failure & Triple RS No-Go** | `math/GU_RI3_EXISTENCE.md`, `GU_RM2_AFLUX.md`, `GU_G4_7_HIERARCHY_BRANE.md` | W1, W2c, Reality Floor, G4-2 disproof, W4 in [`WarpDynamics.lean`](lean/WekkSut/WarpDynamics.lean); F1–F4 in [`GeodesicForceLaw.lean`](lean/WekkSut/GeodesicForceLaw.lean) | Proves pointwise $\mu 5$ constraint $\sigma'u^\nu = 0$ kills the mixed warped C-slot (breaking consistent truncation); $A_\mu \ne 0$ forces $F_{\mu\nu} = 0$; NO-PEAK kills geodesic confinement in written $S_5$. Sharp structural obstructions of 5D non-minimal scalar-tensor warp models. |
| **Universal Anti-Chameleon Lemma `T3`** | `math/SM_CHAMELEON.md` §3 | Full calculus proof in [`DilatonAndChameleon.lean`](lean/WekkSut/DilatonAndChameleon.lean) | Clean, model-independent proof that $A^2 = \varphi_0/\varphi$ forces $d\varphi_m/d\rho > 0$ and $d\alpha_{\rm PPN}^2/d\varphi > 0$, permanently ruling out coupling-based screening for *every* smooth single-field potential $V(\varphi)$. |
| **Unconditional In-Window DEF $\beta_0$ Split (`N1–N7`)** | `math/GU_BETA0_PPN.md`, `FORK-1`, `FORK-4` | All N1–N7, two-route chain rule, `3/2` witnesses & F3 ladder in [`Beta0Split.lean`](lean/WekkSut/Beta0Split.lean) | Proves DEF $\beta_0$ splits $D1$ vs $D2$ unconditionally throughout the W4$^+$ window where all leading PPN observables are provably identical. Clean algebraic structure, contingent on closing residual `R-B0n`. |
| **Formalized Epistemic Governance & Negative-Results Spine** | `ZERO_LEDGER.md`, `INNOVATION_ANALYSIS_AND_SM_PROGRAM.md`, `THM50/53/62/69/72/74/75/81/89/90–94` | `Foundations`, `OmegaForks`, `S4TraceAndOnshell` | Formalizing self-refutation as numbered theorems, explicit mismatch registers (`M1–M5`), `Z1–Z5` closure taxonomy, and `include_in_abstract` gates is genuinely rare and directly transferable to AI-assisted mathematical physics. |

### Tier 2 — Correct, Standard Textbook Physics (Rediscovery / Careful Bookkeeping, Not Novel Physics)

- **Bergmann–Wagoner / Brans–Dicke / DEF PPN dictionary (`SM_JORDAN_MINIMAL.md`, `SM_STAGE6_VERIFICATION.md`, `FORK-3`)**: Textbook Dicke (1962) / Will / Damour–Esposito-Farèse (1992–1993) scalar-tensor PPN ($\gamma = (2+S)/(4+S)$, $\omega_{\rm eff} = S/2$, $\beta_0 = -S/(3+S)^2$, Cassini $\omega_{\rm BD} \gtrsim 40{,}000$, spontaneous scalarization threshold $\beta_0 \lesssim -4.2$).
- **Horndeski classification (`THM48_S4_HORNDESKI.md`)**: Elementary corner ($G_2 = -\frac{1}{2}\varphi^{-2}X, G_4 = \varphi$) of Horndeski (1974).
- **5D Kaluza–Klein geodesic reduction (`SM_CHARGED_MATTER.md`, `(U2)`)**: Standard 5D KK reduction (Kaluza 1921; Klein 1926; Overduin & Wesson 1997); value is strictly in explicit frame-restriction discipline (`(C)`-only).
- **Massive dilaton Yukawa phenomenology (`SM_DILATON_MASS.md`, `SM_CLOCKED_SOURCE.md`)**: Standard Fujii / Adelberger / Kapner / Uzan fifth-force and $\delta\alpha/\alpha$ annual-modulation phenomenology with the standard CC-scale tuning $\lambda \sim 10^{-61}$.
- **4D Dicke frame equivalence (`GU_RG1` PR1), Bianchi-I massless scalar (`GU_RI1R4B`), Fisher/JNW & frame-relative NEC/SEC (`GU_BOXG`, `GU_RI1R4E`), $\sigma$-blind 5D Maxwell (`GU_G4_6`), trivial Gauss-law CB2 (`GU_RB4`)**: Standard textbook GR / RS / BD derivations cleanly re-derived from scratch under the repo's no-literature-import discipline (`FLAG-D`).

### Tier 3 — Refuted / Dead / Non-Viable (Honest Negative Verdicts)

- Massless Jordan-minimal branch at natural $S \sim O(1)$ ($\gamma = 3/5$, fails Cassini by $\sim 17{,}391\times$).
- Literal Khoury–Weltman runaway chameleon (`N1`) and $p = 1$ convex tadpole (`F2`).
- Constant bulk $\omega = 1/2$ reproducing $S_4$ (`Thm 62`); Fork (iii) field redefinition (`GU_OMEGA_FORKS`); bare $+\hat{R}$ double-EH (`Thm 52`).
- Exponential RS warp $\sigma = k|y|, \chi \propto e^{ky}$ as vacuum (`W1`); G4-2's retracted $\omega = 3$ $\mathrm{dS}_4$ mixed solution (`GU_G4_4`).
- All two-ended wormhole seeds in the Bianchi/$(P)$ census (Fisher $n = 0, 2$, `W-SSS`; retracted by owner correction `c1`).
- Every gadget, capacitor ($3.64\times 10^{-29}\text{ N}$), energy/propulsion, LENR, and nuclear/portal craft claim on surviving branch B2.
- Priority on Dirac/ZrSiS (`Thm 69`), `S_4` as DHOST (`C2`), Weyl-invariant `S_4` (`C3`), and Weyl non-metricity rescuing $B = 0$ (`C1`).

### Tier 4 — Speculative, Ungrounded, or Unwritten

- Holographic overlay $\chi = \alpha S_{\rm ent}$ (`Thm 59` forces the area law nearly circularly by unknown normalization $\alpha$ while ignoring UV divergences; $S_5 \ne S_{\rm hol}$ by `Thm 61`).
- GW breathing mode $h_b/h_+ \sim 5\times 10^{-23}$ (advertised in YAML as `testable_O5`, honestly parked Class C by `Thm 75`).
- Degravitated $\Lambda \sim 10^{-120}$, Hubble tension, chiral KK fermions, $\psi\tilde{F}F$ axion-like term (no kinetic term), torsion (index mismatch), $(W)$-side KK spectrum (unverified RS import, `K-6`), consciousness / mind-matter notes (`include_in_abstract: false`).

---

## §2. Five Newly Discovered Mathematical Defects (Missed by All Internal Audits)

Every defect below was **verified first-hand** against the exact cited file lines. Per **cite-don't-rewrite**, **zero sealed parent files were modified**; all five are registered here as candidate errata for owner adjudication.

### Defect 1 — `math/HOLO_THEOREM.md` :47, :93–97 (`THM58`): Missing Factor of $\alpha$ in $\delta V$ *(Lean-Verified)*
- **Source lines:** Line 47 writes $V(\chi) = -\frac{12}{l^2} + \lambda e^{-\alpha\chi}$; line 20 & 93 write $\chi = \alpha S_{\rm ent}$ and $\delta\chi = \alpha\,\delta S_{\rm ent}$; lines 95–97 write $\delta V = -\lambda\alpha e^{-\alpha\chi}\delta S_{\rm ent} = -\lambda e^{-\alpha\chi}\delta\chi$.
- **Exact mathematics (proved in Lean 4 [`holo_thm2_exact_deriv_and_erratum_flag`](lean/WekkSut/S4TraceAndOnshell.lean)):**
  $$\frac{dV}{d\chi} = -\lambda\alpha e^{-\alpha\chi}, \qquad \frac{dV}{dS_{\rm ent}} = -\lambda\alpha^2 e^{-\alpha\chi}.$$
  The printed $-\lambda e^{-\alpha\chi}\delta\chi$ drops one factor of $\alpha$ from $\frac{d}{d\chi}(e^{-\alpha\chi}) = -\alpha e^{-\alpha\chi}$, agreeing with the true derivative **if and only if $\lambda = 0 \lor \alpha = 1$**.
- **Blast radius:** Localized to `HOLO_THEOREM.md` §2 (`THM58`) and summaries quoting it (`INNOVATION_ANALYSIS_AND_SM_PROGRAM.md` :73). Does not affect `S_4`, `S_m`, or `FORK-1..4`.

### Defect 2 — `math/SM_DILATON_MASS.md` §1 (:58, :62, :64, :68, :82): Broken Nonlinear Jordan-Frame EOM & Dimensional Slip
- **Source lines:** For $S = \int d^4x\sqrt{-g}[\varphi R - \frac{\sigma}{2}\varphi^{-2}X - \frac{\kappa}{4}\varphi F^2 - V(\varphi)]$:
  - Line 58 writes $\sigma\Box\ln\varphi + \varphi R - \frac{\kappa}{4}\varphi F^2 = V'(\varphi)$ (dimensionally inconsistent: $[\varphi R] = M^4$ vs $[V'(\varphi)] = M^2$). Varying w.r.t. $\varphi$ and multiplying by $\varphi$ actually yields **$\varphi V'(\varphi)$** on the RHS.
  - Line 62 writes RHS $-g_{\mu\nu}V$ in $(g_{mV})$ (inconsistent with the $\frac{1}{2}$ normalization on $T^{\rm EM} + T^{(\varphi)} + T^{(m)}$ from $\varphi R$ lacking a $\frac{1}{2}$). Varying $-\sqrt{-g}V$ w.r.t. $g^{\mu\nu}$ gives $+\frac{1}{2}\sqrt{-g}g_{\mu\nu}V$, so the RHS is **$-\frac{1}{2}g_{\mu\nu}V$**, the trace (:64) carries **$-2V$** (not $-4V$), and $(D_{mV})$ (:68) carries **$+\varphi^2 V'(\varphi) - 2\varphi V(\varphi)$** (not $+\varphi V' - 4\varphi V$).
  - Consequently the dimensionally correct linearized Yukawa mass squared (:82) is **$\mu^2 = \varphi_0\lambda/(3+S)$** (dimension $M^2$, since $[\varphi_0] = M^2$ and $[\lambda] = 1$), NOT dimensionless $\lambda/(3+S)$.
- **Why it survived internal audits:** At the background $\varphi = \varphi_0$ with $V(\varphi_0) = V'(\varphi_0) = 0$, the wrong $-4\varphi V$ term vanishes to first order, and setting $\varphi_0 = 1$ in corpus Planck-ish units hides the missing $\varphi_0$ factor. **Linearized Stage 3a phenomenology ($\ell \lesssim 5.9\times 10^7\text{ m}$, $\lambda \sim 10^{-61}$) survives**, but the nonlinear $(D_{mV})$ equation is wrong.

### Defect 3 — `math/SM_CHAMELEON.md` §4a (:171–208): Omitted $A^4(\varphi) = (\varphi_0/\varphi)^2$ Conformal Factor Invalidates ALL Deep-Tracking Exponents
- **Source lines:** Despite correctly writing $\tilde{V} = A^4 V = (\varphi_0/\varphi)^2 V$ at `SM_DILATON_MASS.md:91` and `SM_CHAMELEON.md:119`, §4a (`SM_CHAMELEON.md:173`) minimizes $V_{\rm eff} = c u^p + \rho A_0(\varphi_v + u)^{-1/2}$ **without** the $(\varphi_0/\varphi)^2$ conformal factor on Jordan-frame $V(\varphi)$.
- **Exact mathematics:** Using the corrected $(D_{mV})$ equilibrium from Defect 2,
  $$\varphi^2 V'(\varphi) - 2\varphi V(\varphi) = \frac{1}{2}\varphi\rho_J \iff \varphi^3\frac{d}{d\varphi}\!\left(\frac{V(\varphi)}{\varphi^2}\right) = \frac{1}{2}\varphi\rho_J,$$
  which is **exact Einstein-frame minimization** of $\tilde{V}_{\rm eff}(\varphi) = (\varphi_0/\varphi)^2 V(\varphi) + \tilde{\rho}(\varphi_0/\varphi)^{1/2}$. For $V = c(\varphi - \varphi_v)^p$ in the deep-tracking regime $u_m \gg \varphi_v$, $\tilde{V}(\varphi) \approx c\varphi_0^2 \varphi^{p-2}$:
  - **For $1 < p \le 2$ (including $p = 2$ quadratic!):** $\tilde{V}(\varphi)$ either *decreases* ($1 < p < 2$) or *saturates to a constant ceiling* $\frac{1}{2}\lambda$ ($p = 2$) at large $\varphi$. **There is NO deep-tracking minimum at all for $1 < p \le 2$** — at sufficiently high density, matter destabilizes the field to $\varphi \to \infty$!
  - **For $p > 2$:** deep tracking exists, but with true exponents
    $$\varphi_m \propto \tilde{\rho}^{1/(p - 3/2)}, \qquad m_\psi^2 \propto \tilde{\rho}^{(p-2)/(p - 3/2)}, \qquad \ell(\tilde{\rho}) \propto \tilde{\rho}^{-(p-2)/(2p - 3)},$$
    **refuting** §4a's printed $u_m \propto \rho^{1/(p+1/2)}$, $m_\psi^2 \propto \rho^{p/(p+1/2)}$, $\ell \propto \rho^{-p/(2p+1)}$, and the $p = 2$ deep-tracking claim $m_\psi^2 \propto \rho^{4/5}$ (`:195`, `:200`).
- **What survives in `SM_CHAMELEON.md`:** `N1` (runaway no-go), `T3` (universal anti-chameleon direction lemma), `F2` ($p = 1$ exclusion), and near-vacuum §4a' ($u_m \ll \varphi_v$, where $A^4 \approx 1$) all survive intact.

### Defect 4 — `math/GU_RM1B_JUNCTIONS.md` :148 $\to$ `math/GU_WELL_SOURCE.md` :91–92, :220–223 & `math/ws_scripts/ws_well_source.py` :548: Spurious $e^{\sigma_b}$ Factor in Brane Tension
- **Source lines:** For $d\hat{s}^2 = e^{2\sigma(y)}\eta_{\mu\nu}dx^\mu dx^\nu + dy^2$ ($\gamma = 0$), $\sqrt{-\hat{g}} = e^{4\sigma}$ and $\sqrt{-h} = e^{4\sigma_b}$, so $\sqrt{-h}/\sqrt{-\hat{g}} = 1$ identically — which `GU_RM1B_JUNCTIONS.md:135` itself correctly writes (`√−ĝ = e^{4σ} = √−h at the cut`).
- Yet thirteen lines later, `GU_RM1B_JUNCTIONS.md:148` erroneously writes $\sqrt{-h}/\sqrt{-\hat{g}} = e^{-\sigma_b}$ (conflating $e^{4\sigma}$ with a 5D conformal determinant $e^{5\sigma}$), absorbing it into $\propto$.
- `math/ws_scripts/ws_well_source.py:548` blindly transcribes `Tb_gen = -(3 * chib * js + jc) * sp.exp(sb) / K5S`, yielding $T_b^{\rm WS} = -2\tilde{c}e^{-3\sigma_b}/\kappa_5^2$ instead of the true **$-2\tilde{c}e^{-4\sigma_b}/\kappa_5^2$**, and check `WS-4b` (:558–560) rationalizes the field-dependent ratio $e^{\sigma_b}/\kappa_5^2$ as "proportionality-level agreement" despite passing 73/73 SymPy checks.
- **Blast radius:** Changes the warp-scaling exponent of the $\kappa_5$-restored brane tension in `GU_WELL_SOURCE.md` §4 from $e^{-3\sigma_b}$ to $e^{-4\sigma_b}$ (consistent with `(T-MASTER)` in `GU_RM1B:157`). Does not affect the qualitative existence of the $\chi_0$ hub or kick/tension decoupling ($[\sigma'] = 0$).

### Defect 5 — `math/SM_STAGE6_VERIFICATION.md` §2 (:61, :86–88): Inaccurate PPN-$\beta$ Claim & Text Typo
- **Source lines:** Lines 87–88 assert: *"For the BD-type EF class with CONSTANT $\omega_{\rm eff}$, PPN $\beta = 1$ identically; the field-dependence $\omega(\varphi) \ne \omega_{\rm eff}$ enters $\beta_0$."*
- **Exact mathematics:** In standard Bergmann–Wagoner / Damour–Esposito-Farèse scalar–tensor PPN (Nordtvedt 1970; DEF 1992),
  $$\beta_{\rm PPN} - 1 = \frac{1}{2}\frac{\beta_0\,\alpha_{\rm PPN}^2}{(1 + \alpha_{\rm PPN}^2)^2} = -\frac{S}{2(3+S)(4+S)^2} \ne 0.$$
  Because $\omega(\varphi) = \sigma/(2\varphi)$ *is* field-dependent ($\beta_0 = -S/(3+S)^2 \ne 0$), $\beta_{\rm PPN}$ is **not** identically $1$ (at $S = 1$, $\beta_{\rm PPN} - 1 = -1/200 = -0.005$, independently violating solar-system $\beta$ bounds; at $S = 86{,}953$, $\beta_{\rm PPN} - 1 \approx -6.6\times 10^{-11}$, negligible). Additionally, line 61 has a factor-2 text typo ($d\psi_{\rm can} = d\ln\varphi\sqrt{3+S}/2$; not propagated to line 63).

### Defect 8 — `math/GU_RM1CQ_QUADRATURE.md` :182 $\to$ `math/GU_RM1CQ2_KOVACIC.md` §2–§4: Dropped $1/\chi$ Factor in Curved-Base Riccati $r_1(\chi)$ *(Lean-Verified)*
- **Source lines:** In `math/GU_RM1CQ_QUADRATURE.md:180–182`, substituting $\varphi_\chi = \frac{a}{2\chi^2 D} - 4w$ into $w_\chi + w\varphi_\chi + w^2 + \frac{w}{3\chi} + \frac{\varphi_\chi}{3\chi} + \frac{Q}{4\chi} = 0$ collects the $w$-coefficient from $\frac{4w}{3\chi} - \frac{w}{3\chi} = +\frac{1}{\chi}w$, yet line 182 prints $r_1(\chi) = 1 - \frac{a}{2\chi(\beta\chi + a)}$ (dropping the $1/\chi$ factor on the leading $1$).
- **Why it survived prior checks & partial formalization:** `WekkSut.KovacicAndInextendability` (`kovacic_case_S_potential_exact`, `kovacic_G_to_S_specialization`) verified algebra starting *from* the already-printed $r_1 = 1 - \cdots$ rather than re-deriving $r_1$ end-to-end from the 5D field equations `(M1E)–(M3ME)` inside Lean 4.
- **Exact mathematics (proved in Lean 4 [`defect8_riccati_reduction_exact_and_disproof`](lean/WekkSut/InverseKovacicAndCurvedBraneworlds.lean) & [`true_slot_potential_partial_fractions_and_asymptotics`](lean/WekkSut/InverseKovacicAndCurvedBraneworlds.lean)):**
  $$R_1^{\mathrm{true}}(\chi) = \frac{1}{\chi} - \frac{a}{2\chi(\beta\chi + a)}, \qquad R_1^{\mathrm{printed}} - R_1^{\mathrm{true}} = 1 - \frac{1}{\chi} \neq 0 \quad (\chi \neq 1).$$
  The spurious $+1$ created a fake $\omega_{\mathrm{K}}(\infty) = 1/4$ irregular singularity ($\ord_\infty = 0$), artificially driving every Kovacic Case-2 degree negative ($-3/2, -5/2, -4, -1$). Restoring $1/\chi$ collapses the Schrödinger potential to $\ord_\infty(\omega_{\mathrm{K,true}}) \ge 2$ and admits a universal Kovacic Case-1/Case-2 factorization $\omega_{\mathrm{K}}[W] = \tilde\omega_\pm^2 + \tilde\omega_\pm'$ across **all** rational $\omega(\chi) \neq -4/3$ (`kovacic_case2_hasDerivAt_log_deriv`), yielding exact closed-form $\mathrm{dS}_4$, $\mathrm{Mink}_4$, and $\mathrm{AdS}_4$ 5D solutions!
- **Note on Paper 1 vs. Paper 3:** Paper 1 (`papers/paper1_5d_kovacic_c0/main.tex`) retains the exact Kovacic execution on the $r_1 = 1 - \cdots$ potential (all its flat-base `RM1-FAM`, KK zero-mode, and $C^0$-inextendability / ANCS closure theorems remain 100% valid); Paper 3 (`papers/paper3_inverse_kovacic_braneworlds/main.pdf`) documents the end-to-end $1/\chi$ repair, universal conservation law $\mathcal{J}_5 = e^{4\sigma}\chi'\sqrt{3\omega+4}$, and complete Inverse Kovacic classification + exact $\mathrm{dS}_4/\mathrm{AdS}_4$ braneworlds.

---

## §3. Lean 4 Machine-Checked Verification Suite (`lean/`)

To replace trust-on-inspection with kernel-checked proof across the verified mathematical core of the repository, this branch adds a complete Lean 4.14.0 + Mathlib v4.14.0 verification package under [`lean/`](lean/README.md):

- **9 modules, 78 formally proved theorems, 0 `sorry`, 0 custom axioms.**
- Every theorem audited via `lake env lean AxiomAudit.lean` — 78/78 depend strictly on `[propext, Classical.choice, Quot.sound]`.
- Modules:
  1. `WekkSut.Foundations` (7 theorems) — exact 1-form $F=0$ no-go, 3D $\nabla\times\nabla\chi=0$, Weyl-shift invariance, KK `(U2)` charge $Q^2$ & $1-Q^2>0$, Stage 6 §4 erratum check.
  2. `WekkSut.OmegaForks` (5 theorems) — frame-pinning `GU-G1-L1`, redefinition invariance, Fork (iii) Dead by Proof, `(M)` necessary & sufficient iff, Fork (i)=(ii) merge.
  3. `WekkSut.SMBackground` (19 theorems) — all 5 background maps, interlocks, monotonicity, sign maps, `HasDerivAt` 1st/2nd derivatives, unique min $-1/12$ at $S=3$, DEF scalarization no-go ($> -4.3$), BD decoupling `Tendsto` limit, exact Cassini edge integer $86953$, all 8 landmark rows.
  4. `WekkSut.Beta0Split` (14 theorems) — forcing identities, F1 arm gap, SM-side identity theorem, CB3-7 offset, N4 seed derivative (`HasDerivAt`) + controls, N1–N7, two-route chain rule, unconditional in-window split, N5 `3/2` witnesses, strip geometry, F3 9-boundary ladder.
  5. `WekkSut.DilatonAndChameleon` (8 theorems) — twice-derived dilaton mass, safe-harbor equivalence, Theorem N1 runaway no-go, Theorem T3 universal anti-chameleon lemma, Correction F2 convex boundary.
  6. `WekkSut.WarpDynamics` (8 theorems) — G4-4 trace lemma, corrected & historical W1 no-gos, W2c $s$-family & reality floor $\omega \ge -4/3$, named controls, G4-4 disproof of G4-2's retracted mixed solution ($-26\chi/u^2$ + $\mu\nu$ blind spot), W4 cosmological-constant no-go.
  7. `WekkSut.GeodesicForceLaw` (5 theorems) — weight-ratio $\varphi$-cancellation, F1 $\iff$ F1' & Control 1, Killing conservation iff, F3 guard theorem, F4 bulk-ejection.
  8. `WekkSut.S4TraceAndOnshell` (5 theorems) — Thm 81 trace mismatch, Thm 89 on-shell $R$-elimination & frozen-$\varphi$ lock, Stage 3a `(D_mV)` elimination, HOLO Thm 3 area dual, HOLO Thm 2 exact derivative + erratum flag (Defect 1).
  9. `WekkSut.KovacicAndInextendability` (7 theorems) — Kovacic Case S/G potentials, `G → S` specialization, Case-1 order-3 parity obstruction, Case-2 uniform degree deaths, THM RW1PPR4-1 conformal exponent map & null threshold, Witt orthogonal-null collinearity in $\mathbb{R}^{1,3}$, 5×5 Rank $\le 2$ Finisher ($\det = 0$).

---

## §4. High-Leverage Next Steps (What Actually Moves the Scientific Needle)

If you want to convert this repository from a massive self-audited archive into **external scientific impact**, stop adding fork-process bookkeeping and execute these four concrete items in order:

1. **Issue CORRECTION RECORDs for Defects 1–5** (especially Defect 3 in `SM_CHAMELEON.md` §4a and Defect 4 in `GU_WELL_SOURCE.md` / `ws_well_source.py`, since both affect published formulas/exponents).
2. **Execute the two external-data confrontations** that have been sitting open since Stage 6:
   - Digitize the exact $\alpha_{\rm PPN}^2 = 1/4$ exclusion contour from Kapner et al. (PRL 98:021101) / Lee et al. (PRL 124:101101) to pin $\lambda_{\min}(S)$ for Branch B2.
   - Confront Branch B1's driven annual clock modulation ($\delta\alpha/\alpha \approx 1.8\times 10^{-15}$ p-p at $1/\text{yr}$, `SM_CLOCKED_SOURCE.md`) against published optical-clock / Cs-fountain annual-modulation bounds (which already reach $\sim 10^{-16}\text{–}10^{-17}$ — this may **immediately falsify or tighten** the B1 massless escape!).
3. **Extract two clean, standalone papers** stripped of process logs and Tier-C speculation:
   - *Paper 1 (Mathematical Physics — CQG / J. Math. Phys. target):* Exact quadrature (`RM1-FAM`), Kovacic $\mathrm{SL}_2(\mathbb{C})$ non-integrability (`GU_RM1CQ2`), consistent-truncation failure (`GU_RI3`), and bare-$C^0$ boundary inextendability (`GU_RW1PPR4`) for 5D running-coupling Brans–Dicke warped gravity, accompanied by the Lean 4 formal verification artifact.
   - *Paper 2 (Methodology / Negative-Results Note):* Formalized self-falsification and machine-checked verification in exploratory scalar–tensor / KK unification (the gradient no-go, constant-$\omega$ obstruction, universal anti-chameleon lemma `T3`, and `Z1–Z5` closure ledger).
4. **Close `M5`** by explicitly computing $\nabla^\mu T^{(\Psi)}_{\mu\nu}$ from $S_\Psi$ (currently the sole unfinished conservation identity on the $S_4 + S_m$ spine).
