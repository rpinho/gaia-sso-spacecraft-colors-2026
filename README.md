# Blind Search for Spacecraft-Material Reflectance Signatures in 60,518 Gaia DR3 Solar System Objects

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25163258.svg)](https://doi.org/10.5281/zenodo.25163258)

A blind, pre-registered technosignature search of all **60,518** ESA Gaia DR3 Solar System Object reflectance spectra (`gaiadr3.sso_reflectance_spectrum`, DOI `10.17876/gaia/dr.3/70`, Galluccio et al. 2023) for optical reflectance signatures of canonical artificial spacecraft surface materials (Kapton/MLI thermal blankets, photovoltaic solar cells, TiO2/ZnO white thermal control paints, spacecraft aluminum, and composite buses) against the 24-class Bus-DeMeo (2009) natural asteroid taxonomy.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance; all counts, controls, and real-catalog-weighted upper limits are reproduced bit-for-bit from public ESA Gaia DR3, NASA PDS, USGS Spectral Library v7, Gonçalves+2026 BRDF, and CC0 optical-constant datasets and locked by 9 automated pytest regression tests. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md)), after resolving all R1 items ([`REFEREE_R1.md`](REFEREE_R1.md)) with zero post-freeze modifications to templates, equations, or thresholds.

---

## Headline Result

**Clean null result (`0` verified spacecraft-material technosignatures across `60,518` Gaia DR3 SSOs; `53,344` quality-eligible):**

- **Raw Joint (Model A + B + C) yield:** **`2 / 53,344`** — `(16645) Aldalara` and `(57108) 2001 OS74`, both matched to `BRDF_Spacecraft_Aluminum`.
- **Empirical scrambled-real-data null (`N = 60,518`):** **`13`** joint survivors (`FPR = 2.15e-4`) — the observed real-data yield (`2`) is strictly below chance expectation.
- **Physical refutation of both raw survivors:** External JPL SBDB and NEOWISE data refute both objects as km-scale hydrated `Ch/Cgh` main-belt carbonaceous asteroids whose 0.70–0.85 µm phyllosilicate band plus Gaia RP 1034 nm red-edge upturn mimicked aluminum (`(57108) 2001 OS74`: $D = 22.31\,\text{km}$, NEOWISE albedo $p_V = 0.034$, `R_1034 = 1.715`; `(16645) Aldalara`: $H = 14.71$, $a = 2.32\,\text{AU}$, `R_1034 = 1.420`).
- **Kapton/MLI, Solar-Cell, White Thermal Paint, and Composite yields:** **`0 / 53,344`**.
- **Real-catalog-weighted 95% CL upper limits** (`results/real_catalog_completeness.json`, `N_draws = 2,500` real quality-eligible Gaia DR3 error/flag/transit vectors per template; real median core SNR `p50 = 25.88`, `37.8% < 22`; `N_uv = 12,322 / 53,344 = 23.1%` with both 374 and 418 nm unflagged; conservatively rounded upward):

| Material Family | Template / Benchmark | Real-Catalog `TPR_real` | 95% CL Upper Limit (Conservative Up) |
|---|---|---:|---:|
| **Kapton / MLI** | `Au_MLI_Foil` | `0.8564` | **`< 6.6e-5`** |
| **Kapton / MLI** | `VDA_Kapton_25um` | `0.8280` | **`< 6.8e-5`** |
| **Kapton / MLI** | `BRDF_Aluminized_MLI` | `0.6088` | **`< 9.3e-5`** |
| **Solar Cells** | `BRDF_SolarCell_Cover` | `0.7180` | **`< 7.9e-5`** |
| **Solar Cells** | `BRDF_SolarCell_NewCover` | `0.6196` | **`< 9.1e-5`** |
| **Solar Cells** | `BRDF_SolarCell_Bare` | `0.5368` | **`< 1.1e-4`** |
| **White Thermal Paint** | `USGS_TiO2_WhitePaint` | `0.1312` | **`< 4.3e-4`** |
| **White Thermal Paint** | `USGS_ZnO_WhitePaint` | `0.1180` | **`< 4.8e-4`** |
| **Artificial Benchmark** | `Centaur_Probe_Composite` | `0.3656` | **`< 1.6e-4`** |
| **Artificial Benchmark** | `J002E3_Apollo12_SIVB` | `0.1004` | **`< 5.6e-4`** |
| **Artificial Benchmark** | `2020_SO_CentaurD` (bare steel) | `0.0000` | Unconstrained (X-type optical degeneracy) |

### Key Physical Caveats (see [`GRIEF.md`](GRIEF.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md))

1. **Size selection bias:** Gaia DR3 `sso_reflectance_spectrum` predominantly samples kilometer-scale main-belt asteroids ($H \lesssim 16$, $D \gtrsim 1\text{--}100\,\text{km}$); these limits constrain macroscopic artificial or spacecraft-coated bodies in the Gaia DR3 catalog, not meter-scale probes or cis-lunar debris.
2. **Bare-metal optical blind spot:** Bare austenitic stainless steel (`SS_Austenitic_Centaur`, `2020_SO_CentaurD`) and titanium (`Ti_Johnson`) are optically degenerate with natural X-complex asteroids (`0.0%` recovery) and remain unconstrained by Gaia BP/RP reflectance alone.
3. **Space weathering:** Limits apply to fresh or recently exposed artificial optical surfaces rather than ancient heavily dust-mantled or carbonized relics.

---

## Pre-Unblinding Controls & Unblinded Funnel

| Stage / Control | Count / Rate | Notes |
|---|---:|---|
| Synthetic spacecraft injections (`N = 2,400`) | `81.22%` distinct recovery | Kapton `89.0%`, Au MLI `91.0%`, Al-MLI `100%`, Solar Cells `99.0–100%`, TiO2 `81.0%`, ZnO `64.0%` |
| Known artificial benchmarks (`N = 900`) | J002E3 `75.0%`, Centaur comp `86.7%`, 2020 SO `0.0%` | Confirms bare-steel optical degeneracy |
| Synthetic Bus-DeMeo natural nulls (`N = 2,400`) | `0 / 2,400` (`0.0000` FPR) | Pre-unblinding |
| Synthetic wavelength-scrambled nulls (`N = 2,400`) | `0 / 2,400` (`0.0000` FPR) | Pre-unblinding |
| Synthetic artifact-stress nulls (`N = 1,000`) | `2 / 1,000` (`0.0020` FPR) | Pre-unblinding |
| **Gaia DR3 total / quality-eligible** | **`60,518` / `53,344`** | All 20 bulk shards (`SsoReflectanceSpectrum_00..19.csv.gz`) |
| Pass Model A (template $\Delta\chi^2$/BIC) | `85` | Frozen thresholds (`FREEZE.md`) |
| Pass Model B (natural-manifold OOD) | `11,429` | `11,114` optical OOD + `315` `is_wp` bypasses (`src/pipeline.py:110`) |
| Pass Model A + B (pre-veto) | `3` | `(16645) Aldalara`, `(57108) 2001 OS74`, `(10369) Sinden` |
| Pass Joint (Model A + B + C) | `2` | Both `BRDF_Spacecraft_Aluminum`; refuted as hydrated `Ch/Cgh` asteroids |
| Empirical scrambled real Gaia DR3 null (`N = 60,518`) | `13` (`FPR = 2.15e-4`) | Observed raw yield (`2`) < empirical null (`13`) |
| **Final verified technosignature yield** | **`0 / 60,518`** | Clean null |

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                      # Physical & statistical assumptions and bare-metal degeneracy proof
├── CITATION.cff                        # Machine-readable citation metadata
├── FREEZE.md                           # Pre-unblinding freeze specification (committed before Gaia download)
├── GRIEF.md                            # Adversarial self-critique & post-freeze transparency disclosures
├── LICENSE                             # CC-BY-4.0
├── README.md                           # This file
├── REFEREE_R1.md                       # Independent blind CLEAN_ROOM referee audit (Round 1)
├── REFEREE_R2.md                       # Independent blind CLEAN_ROOM referee re-audit (VERDICT: ACCEPT)
├── STATUS.md                           # Chronological log, exact metrics & audit receipt
├── pyproject.toml                      # Pytest configuration
├── data/
│   └── templates/                      # Frozen 16-band Bus-DeMeo & spacecraft templates (< 140 KB total)
├── results/
│   ├── assumption_checks.json          # Pre-unblinding assumption verification outputs
│   ├── gaia_dr3_unblinded.json         # Unblinded Gaia DR3 counts, vetoes, scrambled null & raw survivors
│   ├── pre_unblind_controls.json       # 8,100-object pre-unblinding synthetic control swarm
│   └── real_catalog_completeness.json  # Real-catalog-weighted completeness & 95% CL upper limits
├── scripts/
│   └── fetch_gaia_sso.sh               # Reproducible downloader for the 20 ESA Gaia DR3 bulk shards
├── src/
│   ├── build_templates.py              # Lab & PDS template builder (16 Gaia DR3 bands, 550 nm norm)
│   ├── check_assumptions.py            # Pre-unblinding assumption checks
│   ├── gaia_loader.py                  # Vectorized ECSV gzipped shard loader
│   ├── model_a_chi2_bic.py             # Model A: 16-band chi2 / BIC spacecraft vs Bus-DeMeo classifier
│   ├── model_b_ood.py                  # Model B: natural-manifold PCA + IsolationForest OOD detector
│   ├── model_c_veto.py                 # Model C: transit, completeness, SNR, single-band & phase-tilt veto
│   ├── pipeline.py                     # Frozen 3-model joint pipeline
│   ├── real_catalog_completeness.py    # Real-catalog-weighted completeness & conservative 95% CL ULs
│   ├── run_unblind.py                  # Full 60,518-object Gaia DR3 unblinding runner
│   ├── swarm_controls.py               # Pre-unblinding injection & null control suite
│   └── templates.py                    # Template loader & wavelength grid constants
└── tests/
    └── test_pipeline.py                # 9 permanent pytest regression tests
```

---

## Quick Reproduction

Only `numpy` (and `pytest` to run tests) is required — no external ML or astronomy packages are needed.

```bash
# 1. Run all 9 permanent regression tests (works directly against bundled templates & results/*.json)
python3 -m pytest -v

# 2. (Optional) Download the 20 public ESA Gaia DR3 SSO reflectance shards (~45 MB total)
./scripts/fetch_gaia_sso.sh raw_gaia_dr3

# 3. Re-run the full 60,518-object unblinded search (~35s on Apple Silicon)
GAIA_SSO_DIR=raw_gaia_dr3 python3 -m src.run_unblind

# 4. Recompute real-catalog-weighted completeness & 95% CL upper limits (N_draws = 2,500)
GAIA_SSO_DIR=raw_gaia_dr3 python3 -m src.real_catalog_completeness
```

---

## Citation

If you use this code, templates, or analysis, please cite:

- Pinho, R. (2026). *Blind Search for Spacecraft-Material Reflectance Signatures in 60,518 Gaia DR3 Solar System Objects* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25163258 (Concept DOI: https://doi.org/10.5281/zenodo.25163257)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).
