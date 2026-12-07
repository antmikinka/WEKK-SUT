# WEKK-SUK Master Paper Catalog & 6-Series Taxonomy

This index classifies all **19 manuscript directories** (`13` active series manuscripts + `6` frozen archival drafts) under [`papers/`](.) (plus utility scripts in [`scripts/`](scripts/)) into **six cohesive publication tracks (`M1`, `M2`, `P1`, `E1`, `H1`, `S1`)** alongside an explicit **Frozen Provenance Archive**. Every active manuscript links directly to machine-checked Lean 4 theorems in [`lean/AxiomAudit.lean`](../lean/AxiomAudit.lean) (**420 audited declarations across 30 `WekkSut` modules + 3 standalone packages**, `0 sorry`, `0` custom axioms) and, where applicable, SHA-256 verified public collaboration data in [`data/MANIFEST.sha256`](../data/MANIFEST.sha256).

---

## 1. Six Active Publication Series

### Series M1 — Five-Dimensional Continuous ($C^0$) Mathematical Relativity
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 Verification Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **M1-I** *(Flagship)* | [`paper_m1_1_5d_c0_inextendability_compensated_compactness/`](paper_m1_1_5d_c0_inextendability_compensated_compactness/README.md) | `main.pdf`, `arxiv_m1_1.tar.gz` | `KovacicAndInextendability`, `DeepRelativityAndKK`, `CompensatedCompactnessC0` (`27` audited declarations) | **READY** | *CQG* / *CMP* / *AHP* (`gr-qc`, `math-ph`, `math.DG`) |
| **M1-II** *(Sequel)* | [`paper8b_c0_frontier_orlicz_escape_boxdim4/`](paper8b_c0_frontier_orlicz_escape_boxdim4/README.md) | `main.pdf`, `arxiv_m1_2.tar.gz` | `FrontierC0Obstructions` (`18`), `PeanoAdS4CausalObstructions` (`12`) (`30` total declarations) | **READY** | *CQG* / *AHP* / *CMP* |

### Series M2 — Exact Integrable 5D Braneworlds, KK Spectra & $\mathrm{AdS}_5/\mathrm{CFT}_4$ Holography
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 Verification Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **M2-I** *(Flagship)* | [`paper_m2_1_5d_kovacic_inverse_braneworlds/`](paper_m2_1_5d_kovacic_inverse_braneworlds/README.md) | `main.pdf`, `arxiv_m2_1.tar.gz` | `WarpDynamics`, `DeepRelativityAndKK`, `OpenAndBeyondPaths`, `KovacicAndInextendability`, `InverseKovacicAndCurvedBraneworlds`, `LeanKovacicVerifier`, `Pillar5PackagesBridge` (`34` declarations) | **READY** | *CQG* / *JMP* (`gr-qc`, `math-ph`, `hep-th`, `cs.LO`) |
| **M2-II** *(Sequel)* | [`paper4_universal_kk_graviton_spectra/`](paper4_universal_kk_graviton_spectra/README.md) | `main.pdf`, `arxiv_m2_2.tar.gz` | `CurvedBraneworldPerturbations` (`16` declarations) | **READY** | *JHEP* / *CQG* |
| **M2-III** *(Sequel)* | [`paper4b_goldberger_wise_holographic_entanglement/`](paper4b_goldberger_wise_holographic_entanglement/README.md) | `main.pdf`, `arxiv_m2_3.tar.gz` | `GoldbergerWiseHolographicEntanglement` (`17` cited / `18` decls) + `HolographicIslandsAndLaplacePageCurve` (`12`) (`29` theorems cited in M2-III v2) | **READY** | *JHEP* / *PRD* |

### Series P1 — 4D Scalar–Tensor Screening, Cusp Catastrophe & Cosmology
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 Verification Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **P1-I** | [`paper2_4d_phenomenology_cusp/`](paper2_4d_phenomenology_cusp/README.md) | `main.pdf`, `arxiv_p1_1.tar.gz` | Core 4D screening, PPN/WEP & cusp modules (`Beta0Split`, `DilatonAndChameleon`, `OptionBPhenomenology`, `GeodesicForceLaw`) | **READY** | *PRD* |
| **P1-II** | [`paper5_cusp_wedge_ns_gw_plasma/`](paper5_cusp_wedge_ns_gw_plasma/README.md) | `main.pdf`, `arxiv_p1_2.tar.gz` | `CuspWedgePhaseTransitions` (`16` declarations) | **READY** | *PRD* / *JCAP* |
| **P1-III** | [`paper6_luminal_galileon_dilaton_cosmology/`](paper6_luminal_galileon_dilaton_cosmology/README.md) | `main.pdf`, `arxiv_p1_3.tar.gz` | `GalileonDilatonCosmology` (`16` declarations) | **READY** | *JCAP* / *PRD* |

### Series E1 — Empirical Public-Data Confrontation, Submillimeter DM & Discovery Protocols
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 & Data Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **E1-I** | [`paper12_covariance_gw_tov_mcmc/`](paper12_covariance_gw_tov_mcmc/README.md) | `main.pdf`, `arxiv_e1_1.tar.gz` | `RealDataConfrontation` (`18`) + `CovarianceGWTovMCMC` (`18`) + `RawPublicDataIngestion` (`18`) (`54` declarations); CLIs `wekk-data-pipeline`, `wekk-cov-gw-tov`, `wekk-raw-ingest`; raw SHA-256 [`../data/`](../data/README.md) | **READY** | *PRD* / *JCAP* |
| **E1-II** | [`paper14_submm_dark_matter_casimir_35um/`](paper14_submm_dark_matter_casimir_35um/README.md) | `main.pdf`, `arxiv_e1_2.tar.gz` | `SubmmDarkMatterCasimir` (`20`); CLI `wekk-submm-dm`; raw `eotwash/Data.txt` | **READY** | *PRD* |
| **E1-III** | [`paper13_pre_registered_discovery_protocols/`](paper13_pre_registered_discovery_protocols/README.md) | `main.pdf`, `arxiv_e1_3.tar.gz` | `ClockInterferometerTorsionProtocol` (`18`); CLI `wekk-discovery-protocol` | **READY** | *PRD* / *PRApplied* / *CQG* |

### Series H1 — Higher-Dimensional (6D/11D) Flux Stabilization & Anomaly Cancellation
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 Verification Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **H1-I** *(Flagship)* | [`paper_h1_1_6d_11d_flux_witten_green_schwarz/`](paper_h1_1_6d_11d_flux_witten_green_schwarz/README.md) | `main.pdf`, `arxiv_h1_1.tar.gz` | `HigherDimFluxAndWittenKK` (`18`) + `GreenSchwarzChiral6D` (`18`) (`36` declarations) | **READY** | *JHEP* / *Nucl. Phys. B* |

### Series S1 — Certified Lean 4 Mathematical-Physics Software & Verification Libraries
| ID | Directory | Manuscript & arXiv Bundle | Lean 4 Verification Backing | Status | Target Venues |
|---|---|---|---|---|---|
| **S1-I** | [`paper7_leankovacic_leanscalartensor_th229/`](paper7_leankovacic_leanscalartensor_th229/README.md) | `main.pdf`, `arxiv_s1_1.tar.gz` | `LeanKovacic` (`10`), `LeanScalarTensor` (`9`), `LeanThClock` (`9`), `Pillar5PackagesBridge` (`4`), plus full `420`-declaration suite (`30` `WekkSut` modules, `7` pure-Lean CLIs) | **READY** | *CPP* / *ITP* / *JOSS* |

---

## 2. Frozen Provenance Archive (Do Not Submit)

The six superseded provenance drafts below remain preserved untouched in the private archival history (`wekk-suk`) and are omitted from this clean release tree; each is superseded by one or more active series papers above:

| Archived Directory | Provenance Role | Superseded By | Why Frozen |
|---|---|---|---|
| `paper1_5d_kovacic_c0/` (`paper1_5d_kovacic_c0/`) | Original monolithic 5D relativity draft | **M1-I** & **M2-I** | Split cleanly into $C^0$ inextendability (**M1-I**) and Kovacic/inverse braneworlds (**M2-I**); archival Paper 1 retains historical `1/\chi` transcription (`Defect #8`) repaired in **M2-I**. |
| `paper3_inverse_kovacic_braneworlds/` (`paper3_inverse_kovacic_braneworlds/`) | Early inverse-Kovacic curved-brane draft | **M2-I** | Fully absorbed and expanded in **M2-I**. |
| `paper8_compensated_compactness_5d_c0/` (`paper8_compensated_compactness_5d_c0/README.md`) | Intermediate `div-curl` $C^0$ manuscript | **M1-I** | Fully absorbed in **M1-I**; retains internal ledger terminology (`nm47`, `nm49`, `C8a`). |
| `paper9_6d_monopole_11d_witten_kk/` (`paper9_6d_monopole_11d_witten_kk/README.md`) | Standalone 6D $S^2$ monopole + 11D Witten $M^{m,n}$ draft | **H1-I** | Merged cleanly with Green--Schwarz anomaly cancellation into **H1-I**. |
| `paper10_6d_green_schwarz_chiral_sm/` (`paper10_6d_green_schwarz_chiral_sm/README.md`) | Companion 6D Green--Schwarz & bulk $T^2/\mathbb{Z}_2$ SM draft | **H1-I** | Merged cleanly with 6D/11D radion & Witten $M^{m,n}$ geometry into **H1-I**. |
| `paper11_real_data_confrontation_pipeline/` (`paper11_real_data_confrontation_pipeline/README.md`) | Summary-statistic confrontation precursor | **E1-I** | Superseded by full covariance + raw public SHA-256 data ingestion in **E1-I** (Paper 12). |

---

## 3. Wave 1–4 Execution & Consistency Tracker

| Wave | Scope & Deliverables | Status |
|---|---|---|
| **Wave 1** | Create [`CATALOG.md`](CATALOG.md), link from [`NEXT_HORIZON_ROADMAP.md`](../NEXT_HORIZON_ROADMAP.md), polish **M1-II** (`paper8b`) & **E1-II** (`paper14`), verify clean PDF builds and standalone arXiv tarballs (`arxiv_m1_2.tar.gz`, `arxiv_e1_2.tar.gz`) so **M1-I, M1-II, M2-I, E1-II** are submission-ready. | **COMPLETED** |
| **Wave 2** | Deep remake of **M2-III** ([`paper4b_goldberger_wise_holographic_entanglement/`](paper4b_goldberger_wise_holographic_entanglement/)) + Lean 4 **Module 30** ([`HolographicIslandsAndLaplacePageCurve.lean`](../lean/WekkSut/HolographicIslandsAndLaplacePageCurve.lean), `12` theorems $\to$ `420` audited declarations across `30` modules): non-monotonic Page-time peak at Laplace's constant $x_* \in (7/6, 6/5)$, bulk KR/Janus minimal-surface ODE & critical angle $\theta_c$, Geng–Karch massive-graviton + GW/DFGK radion synthesis, coordinate-invariant DFGK/Liu–Mezei entanglement $c$-function, dropped trivial `holo_thm3_area_dual`, packaged `arxiv_m2_3.tar.gz`. | **COMPLETED** |
| **Wave 3** | Empirical & phenomenology sync: resolved **Contradiction #1** (updated **P1-I** Sec. 5.3 $\Lambda_3^{\mathrm{DE}}$ & `6/23^2`, polished & packaged **P1-II**, **P1-III**, **M2-II**), resolved **Contradiction #2** (synced **E1-III** to **E1-II v2** $12.5\,\mu\mathrm{m}$ sub-gap / Brownian / $(3+S)/4$ coupling & TikZ spacing), remade **E1-I** (`54` declarations across `RealDataConfrontation` + `CovarianceGWTovMCMC` + `RawPublicDataIngestion`) absorbing Paper 11 baselines. | **COMPLETED** |
| **Wave 4** | UV-completion & software consolidation: created merged **H1-I** (`paper_h1_1_6d_11d_flux_witten_green_schwarz`, `36` audited declarations uniting `HigherDimFluxAndWittenKK` + `GreenSchwarzChiral6D`) while freezing Paper 9 & Paper 10 untouched; resolved **Contradiction #3** in **S1-I** (`paper7`, `420` audited declarations across `30` `WekkSut` modules + `3` standalone packages + `7` pure-Lean CLIs); verified `0/0/0/0/0` PDF builds, visual PNGs, and standalone arXiv bundles (`arxiv_h1_1.tar.gz`, `arxiv_s1_1.tar.gz`). | **COMPLETED** |
