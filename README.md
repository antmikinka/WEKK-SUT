# WEKK-SUT

**Weyl-Enhanced Kaluza-Klein Scalar-Tensor Unification** — an independent theoretical-physics and formal-verification research program started in August 2025, pairing **420 kernel-checked Lean 4 declarations** (`0 sorry`, `0` custom axioms) with **SHA-256 verified public observational datasets**, a **Horizon V symbolic/numerical continuation**, **companion experimental/applied bridges**, and an open record of refuted branches and caught mathematical defects ([`CRITICAL_MATH_REVIEW_AND_IMPACT.md`](CRITICAL_MATH_REVIEW_AND_IMPACT.md)).

> **Pre-submission & Negative-Results Notice:** None of the 14 mathematical manuscripts or companion applied drafts in this repository have been submitted to arXiv or peer-reviewed. As documented candidly in [`CRITICAL_MATH_REVIEW_AND_IMPACT.md`](CRITICAL_MATH_REVIEW_AND_IMPACT.md), the surviving 4D low-energy sector reduces to a standard Bergmann–Wagoner scalar–tensor theory whose natural massless branch (`S ~ O(1)`) is ruled out by Cassini (`>17,391×`), whose Cassini-threshold massless regime (`S = 86,953`) fails PTB optical-clock (`2,738×`) and MICROSCOPE WEP (`6.24 × 10⁶×`) bounds, and whose naive 5D warp and laboratory-device hopes fail internally. Dead branches and caught errors stay documented in the open.

---

## Verification Layers (Kept Strictly Separate)

| Layer | Directory | Verification Basis | Scope & Status |
|---|---|---|---|
| **Horizons I–IV** | [`lean/`](lean/README.md) · [`papers/`](papers/CATALOG.md) | **Lean 4.14.0 + Mathlib**: `420` audited declarations across `30` `WekkSut` modules + `3` standalone packages (`417` standard axioms + `3` constructive certificates, `0 sorry`, `0` custom axioms) | **13 pre-submission manuscripts** across 6 series (`M1`, `M2`, `P1`, `E1`, `H1`, `S1`), `7` pure-Lean CLIs |
| **Public Data** | [`data/`](data/README.md) | **SHA-256 manifest** ([`data/MANIFEST.sha256`](data/MANIFEST.sha256)): `9/9 OK` | Raw `DESI DR2` BAO, `LIGO/Virgo GW170817`, `NANOGrav 15-yr` KDE, `Eöt-Wash` |
| **Horizon V** | [`wekk_sut_math_frontier/`](wekk_sut_math_frontier/paper_horizon5_wekk_sut_math/main.tex) | **`44/44` zero-residual SymPy proofs**, 50-digit `mpmath`, SciPy Sturm–Liouville, **`20/20` pytest** | **14th pre-submission math manuscript** (`M1-III`, `P1-IV`, `M2-IV`, `H1-II`); Lean 4 modules cited read-only |
| **Real-Life Bridge** | [`real_life_physics_bridge/`](real_life_physics_bridge/MASTER_PHYSICS_BRIDGE_COMPENDIUM.md) | **`15/15` SymPy proofs**, **`24/24` seeded experiments**, `4/4` live public datasets, `8/8` test groups | Correspondence & experimental twins across DIY, benchtop, and precision-lab tiers (`14` internal defects closed) |
| **Quantum-Classical Bridge** | [`quantum_classical_bridge/`](quantum_classical_bridge/README.md) | **Waves 1–6 (`Q1`–`Q23`)**: **`119/119` pytest**, including Wave 6's **`53/53` SymPy no-go & feasibility audit** | Companion applied/instrumentation tracks separating physical no-gos (ZPE motors, FTL, warp, portals) from lab hardware |

---

## Six Active Series (`papers/`, Horizons I–IV)

Full index with bundle digests and theorem mappings: [`papers/CATALOG.md`](papers/CATALOG.md).

| ID | Series Title & Directory | Bundle | Lean 4 & Data Backing | Target Venues |
|---|---|---|---|---|
| **M1-I** | [5D C⁰ Inextendability via Compensated Compactness](papers/paper_m1_1_5d_c0_inextendability_compensated_compactness/README.md) | `arxiv_m1_1.tar.gz` | `KovacicAndInextendability`, `DeepRelativityAndKK`, `CompensatedCompactnessC0` (`27` decls) | *CQG* / *CMP* / *AHP* |
| **M1-II** | [5D C⁰ Frontier: Orlicz, Non-Compact Escape & Box-Dim-4 Obstructions](papers/paper8b_c0_frontier_orlicz_escape_boxdim4/README.md) | `arxiv_m1_2.tar.gz` | `FrontierC0Obstructions` (`18`), `PeanoAdS4CausalObstructions` (`12`) (`30` decls) | *CQG* / *AHP* / *CMP* |
| **M2-I** | [5D Kovacic Integrability & Inverse-Kovacic Curved Braneworlds](papers/paper_m2_1_5d_kovacic_inverse_braneworlds/README.md) | `arxiv_m2_1.tar.gz` | `WarpDynamics`, `InverseKovacicAndCurvedBraneworlds`, `LeanKovacicVerifier` + 4 modules (`34` decls) | *CQG* / *JMP* |
| **M2-II** | [Universal KK Graviton & Radion SUSY Spectra](papers/paper4_universal_kk_graviton_spectra/README.md) | `arxiv_m2_2.tar.gz` | `CurvedBraneworldPerturbations` (`16` decls) | *JHEP* / *CQG* |
| **M2-III** | [Goldberger-Wise Stabilization, Holographic Islands & Laplace Page Curve](papers/paper4b_goldberger_wise_holographic_entanglement/README.md) | `arxiv_m2_3.tar.gz` | `GoldbergerWiseHolographicEntanglement` + `HolographicIslandsAndLaplacePageCurve` (`29` cited / `30` module decls) | *JHEP* / *PRD* |
| **P1-I** | [4D Scalar-Tensor Screening, PPN/WEP Bounds & Convex Cusp Catastrophe](papers/paper2_4d_phenomenology_cusp/README.md) | `arxiv_p1_1.tar.gz` | `Beta0Split`, `DilatonAndChameleon`, `OptionBPhenomenology`, `GeodesicForceLaw` | *PRD* |
| **P1-II** | [Cusp-Wedge (2 < p < 48/23) Neutron-Star Domain Walls & GW Transitions](papers/paper5_cusp_wedge_ns_gw_plasma/README.md) | `arxiv_p1_2.tar.gz` | `CuspWedgePhaseTransitions` (`16` decls) | *PRD* / *JCAP* |
| **P1-III** | [Luminal (c_T = 1) Cubic Galileon + Dilaton Cosmology](papers/paper6_luminal_galileon_dilaton_cosmology/README.md) | `arxiv_p1_3.tar.gz` | `GalileonDilatonCosmology` (`16` decls) | *JCAP* / *PRD* |
| **E1-I** | [Full-Covariance DESI DR2, Multi-Band GW, RK4 TOV/k₂ & Raw-Data MCMC](papers/paper12_covariance_gw_tov_mcmc/README.md) | `arxiv_e1_1.tar.gz` | `RealDataConfrontation` + `CovarianceGWTovMCMC` + `RawPublicDataIngestion` (`54` decls) + 3 CLIs + [`data/`](data/README.md) | *PRD* / *JCAP* |
| **E1-II** | [Submillimeter 3.4 meV Dark Matter & Casimir/Sub-Gap Systematics](papers/paper14_submm_dark_matter_casimir_35um/README.md) | `arxiv_e1_2.tar.gz` | `SubmmDarkMatterCasimir` (`20` decls) + `wekk-submm-dm` + `eotwash/Data.txt` | *PRD* |
| **E1-III** | [Pre-Registered Clock, Atom-Gradiometer & Casimir Discovery Protocols](papers/paper13_pre_registered_discovery_protocols/README.md) | `arxiv_e1_3.tar.gz` | `ClockInterferometerTorsionProtocol` (`18` decls) + `wekk-discovery-protocol` | *PRD* / *PRApplied* / *CQG* |
| **H1-I** | [6D S² Monopole Flux, 11D Witten M^(m,n) & 6D Green-Schwarz Chiral Anomalies](papers/paper_h1_1_6d_11d_flux_witten_green_schwarz/README.md) | `arxiv_h1_1.tar.gz` | `HigherDimFluxAndWittenKK` (`18`) + `GreenSchwarzChiral6D` (`18`) (`36` decls) | *JHEP* / *Nucl. Phys. B* |
| **S1-I** | [Certified Lean 4 Libraries (`LeanKovacic`, `LeanScalarTensor`, `LeanThClock`)](papers/paper7_leankovacic_leanscalartensor_th229/README.md) | `arxiv_s1_1.tar.gz` | `LeanKovacic` (`10`), `LeanScalarTensor` (`9`), `LeanThClock` (`9`), `Pillar5PackagesBridge` (`4`), `420` total decls, `7` CLIs | *CPP* / *ITP* / *JOSS* |

---

## Horizon V — Mathematical Frontier (`wekk_sut_math_frontier/`)

- **Manuscript:** [`wekk_sut_math_frontier/paper_horizon5_wekk_sut_math/main.pdf`](wekk_sut_math_frontier/paper_horizon5_wekk_sut_math/main.pdf) (`arxiv_h5_wekk_sut.tar.gz`)
- **M1-III** ([note](wekk_sut_math_frontier/notes/THM_H5_M1_III.md), `16` SymPy proofs): closes the 3D folded sheet above sharp Hölder ceiling `α_crit(κ) = 3√κ/(4(√κ+1)) ∈ (5/12, 1/2)` (ruling out `C^(0,1/2)` extensions across Regime III), proves `O(t^(-(7k+3)))` Hessian blow-up, and proves non-ansatz Poincaré `AdS₄` volume collapse.
- **P1-IV** ([note](wekk_sut_math_frontier/notes/THM_H5_P1_IV.md), `9` SymPy proofs): unifies `p* = 48/23` cusp, 4×4 Lorentzian disformal coupling, and luminal (`c_T = 1`) cubic Galileon; proves static cusp invariance and a **Cosmological Disformal No-Rescue Theorem** (15.1-order collider/BBN violation).
- **M2-IV** ([note](wekk_sut_math_frontier/notes/THM_H5_M2_IV.md), `10` SymPy proofs + 50d `mpmath` + SciPy): certifies Laplace's constant `x* = 1.19967864...` to 50 digits, maps a finite ghost-free Laplace island for `λ̃ ∈ (-x*, -1)`, verifies `N=1` SUSY & `AdS₄` Legendre spectra, and tracks `5V - 3χV' ≠ 0`.
- **H1-II** ([note](wekk_sut_math_frontier/notes/THM_H5_H1_II.md), `9` SymPy proofs + 50d `mpmath`): proves an 8D `M₄ × S² × T²` Pure-Flux `AdS₄` Lock (`V* < 0`), demonstrates tachyon-free `Mink₄`/metastable `dS₄` uplift via `S²`-wrapped orientifold/Casimir tension, and evaluates 50-digit magnetized `T²/ℤ₂` Jacobi-`ϑ` Yukawa hierarchies (`3.38 × 10⁵ : 1.70 × 10⁴ : 1`).

---

## Quickstart Verification

### 1. Lean 4 Kernel Build, Axiom Audit & 7 Pure-Lean CLIs

```bash
cd lean
lake exe cache get
lake build
lake env lean AxiomAudit.lean

lake env lean --run LeanKovacic/Main.lean
lake env lean --run LeanThClock/Main.lean
lake env lean --run WekkSut/RealDataCLI.lean
lake env lean --run WekkSut/CovGWTovMCMC_CLI.lean
lake env lean --run WekkSut/ProtocolSimulatorCLI.lean
lake env lean --run WekkSut/RawPublicDataCLI.lean
lake env lean --run WekkSut/SubmmDarkMatterCLI.lean
```

### 2. Public Data Checksums & Python Symbolic / Test Suites

```bash
# SHA-256 dataset manifest (9/9 OK)
python real_life_physics_bridge/verify_data_manifest.py

# Horizon V mathematical frontier (20/20)
python -m pytest wekk_sut_math_frontier/tests/ -v

# Real-Life Physics Bridge (8/8 test groups, 24 experiments)
python -m pytest -p no:randomly real_life_physics_bridge/test_physics_bridge.py -v

# Quantum-Classical Bridge Waves 1-6 (119/119)
python -m pytest -p no:randomly quantum_classical_bridge/tests/ -v
```

---

## Licensing

- **Code, Lean 4 modules, and Python verification scripts:** [MIT License](LICENSE).
- **Manuscripts, figures, and documentation:** CC BY 4.0 unless noted otherwise inside individual third-party public data releases under `data/`.
