# Series S1-I — Standalone Lean 4 Libraries (`LeanKovacic`, `LeanScalarTensor`, `LeanThClock`) & 420-Declaration Multi-CLI Verification Ecosystem

**Series Track:** Series **S1-I** *(Certified Mathematical-Physics Software & Pure-Lean CLIs)*  
**Target Venues:** *CPP* / *ITP* / *JOSS* (`cs.LO`, `cs.MS`, `gr-qc`)  
**Deliverables:** [`main.pdf`](main.pdf), [`arxiv_s1_1.tar.gz`](arxiv_s1_1.tar.gz), [`main.tex`](main.tex), [`references.bib`](references.bib)

---

## Build Instructions

```bash
cd papers/paper7_leankovacic_leanscalartensor_th229
tectonic main.tex
```

---

## Pure-Lean 4 Workspace & All 7 CLI Executables (`lean/lakefile.toml`)

```bash
cd lean
lake build                                        # builds WekkSut (30 modules) + LeanKovacic + LeanScalarTensor + LeanThClock
lake env lean AxiomAudit.lean                     # kernel-audits all 420 declarations (0 sorry, std axioms only)
lake env lean --run LeanKovacic/Main.lean         # CLI 1: leankovacic (partial-fraction Case 1/2/3/4 analyzer)
lake env lean --run LeanThClock/Main.lean         # CLI 2: th229-clock-pipeline (229Th & AION/MAGIS/AEDGE benchmarks)
lake env lean --run WekkSut/RealDataCLI.lean      # CLI 3: wekk-data-pipeline (summary-statistic bounds)
lake env lean --run WekkSut/CovGWTovMCMC_CLI.lean # CLI 4: wekk-cov-gw-tov (13x13 DR2, GW PLS, RK4 TOV, 4-chain MCMC)
lake env lean --run WekkSut/RawPublicDataCLI.lean ../data # CLI 5: wekk-raw-ingest (SHA-256 public releases)
lake env lean --run WekkSut/SubmmDarkMatterCLI.lean # CLI 6: wekk-submm-dm (Lifshitz/Casimir & 3.4 meV DM map)
lake env lean --run WekkSut/ProtocolSimulatorCLI.lean # CLI 7: wekk-discovery-protocol (4-gate blind MC simulator)
```

> Note: `lean/lakefile.toml` defines native `[[lean_exe]]` targets for all 7 CLIs; `lake env lean --run` is the portable zero-link invocation across macOS toolchains where Apple `ld-1230` + Lean `v4.14.0` `leanc` flags omit `__DATA_CONST` `SG_READ_ONLY`.

---

## Audited Declaration Breakdown (`420` Total in `lean/AxiomAudit.lean`)

- `LeanKovacic` (`10` declarations, zero `WekkSut` imports): `PartialFraction`, `Exponents`, `Classifier`, `Analysis`
- `LeanScalarTensor` (`9` declarations, zero `WekkSut` imports): `ConformalFrame`, `DisformalScreening`, `Observables`
- `LeanThClock` (`9` declarations, zero `WekkSut` imports): `HaloLineshape`, `Interferometer`
- `WekkSut` (`392` declarations across `30` proof modules, including `4` bridge proofs in `Pillar5PackagesBridge`)
