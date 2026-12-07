# Public Collaboration Datasets (`data/`)

This directory stores unmodified public collaboration data releases used directly by the pure-Lean 4 executable **`wekk-raw-ingest`** (`lean/WekkSut/RawPublicDataCLI.lean`) and formally backed by Lean 4 Module 27 (`lean/WekkSut/RawPublicDataIngestion.lean`).

## Checksum Verification

```bash
cd data
shasum -a 256 -c MANIFEST.sha256
```

All 9 files must report `OK`.

## Dataset Inventory & Provenance

### 1. DESI DR2 Official BAO Gaussian Likelihood (`desi_dr2/`)
- **Files:** `desi_gaussian_bao_ALL_GCcomb_mean.txt` (14 lines, 13 observables), `desi_gaussian_bao_ALL_GCcomb_cov.txt` ($13 \times 13$ covariance matrix)
- **Source:** Official `CobayaSampler/bao_data` repository (`desi_bao_dr2/`):
  - `https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt`
  - `https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt`
- **Reference:** M. Abdul-Karim *et al.* (DESI Collaboration), *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints* (2025).
- **Schema Notes:** Rows 12–13 (Ly$\alpha$ at $z_{\mathrm{eff}} = 2.33$) list `DH_over_rs` before `DM_over_rs`; the pure-Lean parser dispatches dynamically on the column-3 quantity tag.

### 2. LIGO/Virgo GW170817 Low-Spin Posterior Samples (`gw170817/`)
- **File:** `low_spin_PhenomPNRT_posterior_samples.dat` (3,953 lines = 1 header + 3,952 posterior draws, unpacked from `.dat.gz`)
- **Source:** Official LIGO Document Control Center record **LIGO-P1800061-v11**:
  - `https://dcc.ligo.org/public/0150/P1800061/011/low_spin_PhenomPNRT_posterior_samples.dat.gz`
- **Reference:** B. P. Abbott *et al.* (LIGO Scientific and Virgo Collaborations), *Properties of the Binary Neutron Star Merger GW170817*, Phys. Rev. X **9**, 011001 (2019).
- **Schema Notes:** Whitespace-delimited ASCII table (`costheta_jn`, `luminosity_distance_Mpc`, `m1_detector_frame_Msun`, `m2_detector_frame_Msun`, `lambda1`, `lambda2`, `spin1`, `spin2`, `costilt1`, `costilt2`). Detector-frame masses convert to source frame via $m_i^{\mathrm{src}} = m_i^{\mathrm{det}}/(1 + z)$ with host galaxy NGC 4993 redshift $z = 0.0099$.

### 3. NANOGrav 15-Year HD-Correlated Free-Spectrum KDE (`nanograv15/`)
- **Files:** `freqs.npy` (`(30,)` `<f8`), `log10rhogrid.npy` (`(10000,)` `<f8`), `density.npy` (`(1, 30, 10000)` `<f8`), `bandwidths.npy`, `log.txt`
- **Source:** Official Zenodo release **10344086** (`NANOGrav15yr_KDE-FreeSpectra_v1.1.0.zip`, `ceffyl_data/30f_fs{hd}_ceffyl/`):
  - `https://zenodo.org/api/records/10344086/files/NANOGrav15yr_KDE-FreeSpectra_v1.1.0.zip/content`
- **References:** W. G. Lamb *et al.*, Phys. Rev. D **108**, 103019 (2023); G. Agazie *et al.* (NANOGrav), Astrophys. J. Lett. **951**, L8 (2023).
- **Schema Notes:** Little-endian IEEE-754 float64 `.npy` arrays (`128`-byte headers). `density.npy` stores natural log-density $\ln p_k(\log_{10}\rho)$ normalized such that $\int e^{\ln p_k(u)}\,\mathrm{d}u \approx 1$ across `log10rhogrid ∈ [-15.1, -0.9]`.

### 4. Eöt-Wash 87-Point Short-Range Gravity Torque Residuals (`eotwash/`)
- **File:** `Data.txt` (87 rows: `separation_r [mm]`, `residual_torque [fN*m]`, `sigma_torque [fN*m]`)
- **Source:** Public reproduction archive accompanying Krishak & Desai (2020):
  - `https://raw.githubusercontent.com/aditikrishak/EotWash_analysis/master/Data.txt`
- **References:** D. J. Kapner *et al.*, Phys. Rev. Lett. **98**, 021101 (2007); A. Krishak & S. Desai, JCAP **07**, 006 (2020), `arXiv:2003.10127`.
- **Schema Notes:** Innermost separation bin is $r_{\min} = 0.06232\,\mathrm{mm} = 62.32\,\mu\mathrm{m}$, directly anchoring weighted least-squares Yukawa residual fits against Paper 2/13's $58\,\mu\mathrm{m}$ ($3.4\,\mathrm{meV}$) island.

## Running Pure-Lean Raw Ingestion

```bash
cd lean
lake build wekk-raw-ingest
lake exe wekk-raw-ingest ../data
```

*(Note: on macOS 26+ with Xcode 17 and Lean v4.14.0, linking native binaries with `LEAN_CC=/usr/bin/clang LIBRARY_PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.14.0/lib"` avoids `dyld` `SG_READ_ONLY` aborts on `__DATA_CONST`.)*
