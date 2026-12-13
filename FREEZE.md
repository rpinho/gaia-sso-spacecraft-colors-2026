# FREEZE.md — Pre-Unblinding Protocol & Frozen Gates

**Timestamp (UTC):** 2026-12-13T18:01:00Z  
**Status:** FROZEN BEFORE UNBLINDING (zero real Gaia DR3 SSO spectra downloaded or scored prior to this commit).

## 1. Exact Target Sample
- **Catalog:** ESA Gaia DR3 `gaiadr3.sso_reflectance_spectrum` (DOI: `10.17876/gaia/dr.3/70`, Galluccio et al. 2023, A&A 674, A35), all 20 bulk shards `SsoReflectanceSpectrum_00.csv.gz` through `SsoReflectanceSpectrum_19.csv.gz` from `https://cdn.gea.esac.esa.int/Gaia/gdr3/Solar_system/sso_reflectance_spectrum/`.
- **Expected size:** 60,518 Solar System objects, 16 optical reflectance bands (`374, 418, 462, 506, 550, 594, 638, 682, 726, 770, 814, 858, 902, 946, 990, 1034 nm`), normalized at 550 nm.

## 2. Frozen Reference Template Libraries
- **Natural Asteroid Library (`data/templates/busdemeo_templates.json`):** All 24 Bus-DeMeo (2009) taxonomic classes (`A, B, C, Cb, Cg, Cgh, Ch, D, K, L, O, Q, R, S, Sa, Sq, Sr, Sv, T, V, X, Xc, Xe, Xk`) from NASA PDS `EAR-A-VARGBDET-5-BUSDEMEOTAX-V1.0` (`meanspectra.tab`).
- **Spacecraft Material Library (`data/templates/spacecraft_templates.json`):** 12 laboratory-measured spacecraft materials + 4 canonical 50/50 spacecraft-bus composites built strictly from peer-reviewed public laboratory datasets:
  - **Kapton / MLI:** `VDA_Kapton_25um` (1-mil DuPont Kapton HN, French+2009 + Arakawa+1981 on Al Rakic+1998), `Au_MLI_Foil` (Johnson & Christy 1974), `BRDF_Aluminized_MLI` (Gonçalves+2026, Zenodo `10.5281/zenodo.22766264`).
  - **White Thermal Paint:** `USGS_TiO2_WhitePaint` (Apollo S-IVB / J002E3 pigment, USGS `splib07a`), `USGS_ZnO_WhitePaint` (Z-93/S13GLO pigment, USGS `splib07a`).
  - **Solar Cells:** `BRDF_SolarCell_Bare`, `BRDF_SolarCell_Cover`, `BRDF_SolarCell_NewCover` (Gonçalves+2026).
  - **Aerospace Metals:** `BRDF_Spacecraft_Aluminum` (Gonçalves+2026), `USGS_Aluminum_Brushed` (USGS `splib07a`), `Ti_Johnson` (Johnson & Christy 1974), `SS_Austenitic_Centaur` (Karlsson+1982, Centaur-D / 2020 SO).
  - **Composites:** `Composite_Kapton_Solar`, `Composite_Kapton_WhitePaint`, `Composite_WhitePaint_Al`, `Composite_Solar_Al`.

## 3. Three Independent Models & Frozen Thresholds (`src/pipeline.py`)
1. **Model A — Template-Ratio $\chi^2$/BIC Classifier (`src/model_a_chi2_bic.py`):**
   - Optimal scale-factor weighted least squares with Gaia calibration floor $\sigma_{\text{sys}} = 0.015$ and Bus-DeMeo UV extrapolation floor $(0.06, 0.03)$ at $(374, 418)\,\text{nm}$.
   - Pass gate: $\Delta\chi^2_{\text{full}} = \chi^2_{\text{nat}} - \chi^2_{\text{sc}} \ge 30.0$ AND $\chi^2_{\nu,\text{sc,full}} \le 5.0$.
   - White-paint branch additionally requires $\Delta\chi^2_{\text{full}} \ge 35.0$ and $R_{374}/R_{550} \le 0.35$.
2. **Model B — Natural-Manifold OOD Detector (`src/model_b_ood.py`):**
   - Trained **exclusively** on 12,000 synthetic realizations of the 24 Bus-DeMeo classes (zero spacecraft templates, zero real Gaia spectra).
   - Combines 5-component PCA Mahalanobis + orthogonal residual ($Z_{\text{PCA,14}} \ge 2.5$) AND deterministic 200-tree Pure-NumPy IsolationForest ($S_{\text{IF,14}} \ge 0.52$) on 462–1034 nm + curvature/residual features.
   - White-paint branch (flat in 462–1034 nm, diagnostic UV cliff <450 nm) is gated by Model A UV $\Delta\chi^2$ + Model C UV trough significance & core flatness.
3. **Model C — Quality / Flag / Phase-Tilt / Red-Edge Artifact Veto (`src/model_c_veto.py`):**
   - `num_of_spectra >= 5`, $\ge 12/16$ finite `flag == 0` bands, $\ge 10/12$ core (462–946 nm) `flag == 0` bands.
   - Median core-band $\text{SNR} \ge 15.0$.
   - Single-band glitch veto: no single band may contribute $> 72\%$ of $\Delta\chi^2_{\text{full}}$ (except physically validated white-paint 374 nm bandgap when 418 nm also drops $< 0.88$ and both UV bands are `flag == 0`).
   - Red/UV edge-only veto: non-white-paint must achieve $\Delta\chi^2_{\text{core}} \ge 15.0$ AND (either $\Delta\chi^2_{\text{core}} \ge 40.0$ or $\Delta\chi^2_{\text{core}} \ge 0.35\,\Delta\chi^2_{\text{full}}$); white-paint must have $(1 - R_{374})/\sigma_{374} \ge 6.0$, $\text{SNR}_{418} \ge 10.0$, $R_{418} < 0.88$, and $\chi^2_{\nu,\text{core}} \le 2.0$.
   - Phase-reddening / linear-slope tilt veto: $\Delta\chi^2_{\text{tilted}} \ge 15.0$ against Bus-DeMeo templates with free linear tilt $|\beta| \le 0.30\,\mu\text{m}^{-1}$.

## 4. Pre-Unblinding Control Pass Gates (Verified in `results/pre_unblind_controls.json`)
- **Synthetic Spacecraft Injections (N=2,400):** Distinct spacecraft-material recovery = **81.22%** (`VDA_Kapton_25um` 89.0%, `Au_MLI_Foil` 91.0%, `BRDF_Aluminized_MLI` 100.0%, `BRDF_SolarCell_*` 99.0–100.0%, `USGS_TiO2_WhitePaint` 81.0%, `USGS_ZnO_WhitePaint` 64.0%).
- **Known Artificial Benchmarks (N=900):** `J002E3_Apollo12_SIVB` **75.0%**, `Centaur_Probe_Composite` **86.7%**, `2020_SO_CentaurD` **0.0%** (confirmed physical X-type optical degeneracy per Battle+2024).
- **Natural Bus-DeMeo Nulls (N=2,400):** Joint FPR = **0.0000** (0 / 2,400; A/V/D FPR = 0.0000, B/C FPR = 0.0000).
- **Wavelength-Scrambled Nulls (N=2,400):** Joint FPR = **0.0000** (0 / 2,400).
- **Corrupted Artifact Stress Controls (N=1,000):** Joint FPR = **0.0020** (2 / 1,000).
- **Pytest Regression Suite (`tests/test_pipeline.py`):** 7 / 7 passed.

All pre-unblinding gates PASS. Proceeding to commit and unblind Gaia DR3 `sso_reflectance_spectrum`.
