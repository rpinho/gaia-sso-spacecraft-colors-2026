# REFEREE_R1.md — Independent Blind CLEAN_ROOM Audit (Lead #10)

- **Target Repository:** `gaia-sso-spacecraft-colors-2026` (internal lane `alien_sso_spacecraft_colors`)
- **Audited Commit:** `HEAD = f2a38f3` (`f2a38f3c0181a35fbbd930cb1161ab493fbc711a`)
- **Audit Standard:** Blind CLEAN_ROOM independent verification protocol
- **Audit Date (UTC):** 2026-12-13T18:16Z
- **VERDICT:** **`VERDICT: MINOR REVISION`**

---

## Executive Summary

The core pre-registration, deterministic reproducibility, and null detection claim (`0 / 60,518` verified spacecraft-material detections in Gaia DR3 `sso_reflectance_spectrum`, with `2` raw `BRDF_Spacecraft_Aluminum` survivors physically refuted as km-scale hydrated `Ch/Cgh` asteroids and `13` empirical scrambled-real-data nulls) are **verified bit-for-bit in a clean-room clone**.

However, **the headline 95% CL upper limits in `STATUS.md:19` (`< 6.3e-5` Kapton/MLI, `< 5.7e-5` Solar Cell, `< 8.8e-5` White Paint) and `GRIEF.md:7` (`< 6e-5`) are quantitatively overstated — by a factor of 5.5–6.2× for White Thermal Paint and 1.1–1.9× for Kapton/Solar Cells** — because they were computed using synthetic injection efficiencies (`TPR_syn`) generated at `SNR ~ Uniform(22, 80)` and `p_flag_edge = 0.08` (`src/swarm_controls.py:24-41,58-60`) rather than the actual Gaia DR3 error and flag distribution of the `53,344` quality-eligible SSOs (where median core SNR is `25.88`, `37.8%` have `SNR < 22`, and only **`23.1%`** have both `374 nm` and `418 nm` unflagged as required by the white-paint gate). Re-computing catalog-weighted 95% CL upper limits using the frozen pipeline on real Gaia DR3 errors/flags requires no threshold changes or re-unblinding, warranting **`MINOR REVISION`**.

---

## 1. Git Pre-Registration & Post-Freeze Diff Audit — **PASS**

- **Commit chronology verified (`git log --format=fuller`):**
  1. `4f41a27` (`2026-12-13 13:01:44 -0500` / `18:01:44Z`): Committed `FREEZE.md`, `ASSUMPTIONS.md`, frozen templates, `results/pre_unblind_controls.json`, and all three model implementations prior to unblinding.
  2. `bb79509` (`2026-12-13 13:07:51 -0500` / `18:07:51Z`): Unblinded Gaia DR3 (`results/gaia_dr3_unblinded.json`), added `GRIEF.md`.
  3. `f2a38f3` (`2026-12-13 13:09:10 -0500` / `18:09:10Z`): Updated `STATUS.md` with fresh-clone check.
- **Post-freeze code diff (`git diff 4f41a27..bb79509 -- src/ tests/`):** Strictly two non-scientific engineering edits, both transparently disclosed in `GRIEF.md:29-33`:
  - `src/gaia_loader.py:19-20,94-96,108-110`: Added `_is_null()` to parse Gaia DR3 ECSV literal `'null'` tokens, paired with permanent regression test `test_regression_gaia_ecsv_null_parsing` (`tests/test_pipeline.py:126-146`).
  - `src/model_b_ood.py:30,106`: Precomputed `_C_LOOKUP` table (`len = 1025`) for `_c_factor(s)`. Since `max_samples = 256` (`src/model_b_ood.py:124`), `leaf_sizes <= 256 < 1025` is guaranteed and the math is bit-identical.
- Zero templates, model equations, or frozen thresholds were altered after `4f41a27`.

---

## 2. Clean-Room Rerun Verification — **PASS**

Cloned `HEAD = f2a38f3` via git bundle into a fresh clean-room directory and verified against raw ESA Gaia DR3 bulk shards:

| Verification Check | Expected (Committed) | Clean-Room Observed | Status |
| :--- | :--- | :--- | :--- |
| Gaia DR3 shard integrity (`_MD5SUM.txt`) | 20 / 20 shards | `20 OK, 0 BAD` | **PASS** |
| `python3 -m pytest -v` | 8 / 8 passed | `8 passed in 10.72s` | **PASS** |
| `src.swarm_controls` (`results/pre_unblind_controls.json`) | Exact JSON match | `CONTROLS_EXACT_MATCH: True` | **PASS** |
| `src.run_unblind` (`results/gaia_dr3_unblinded.json`) | Exact JSON match (excl. `timing_sec`) | `UNBLIND_EXACT_MATCH: True` (`36.3s`) | **PASS** |
| Total Gaia DR3 SSOs / Quality-eligible base | `60,518` / `53,344` | `60,518` / `53,344` | **PASS** |
| Pass Model A / B / C / A+B / Joint (A+B+C) | `85` / `11,429` / `5` / `3` / `2` | `85` / `11,429` / `5` / `3` / `2` | **PASS** |
| Raw Joint Survivors | `(16645) Aldalara`, `(57108) 2001 OS74` | Identical (`BRDF_Spacecraft_Aluminum`) | **PASS** |
| Empirical Scrambled Real Null (`N = 60,518`) | `13` (`FPR = 2.15e-4`) | `13` (`FPR = 0.0002148`) | **PASS** |

---

## 3. Critical Technical Audit

### 3(a). Lab Template Provenance & Normalization Across 16 Gaia DR3 Bands — **PASS (Minor Caveats)**

- **550 nm Normalization:** Verified across all 24 Bus-DeMeo classes (`data/templates/busdemeo_templates.json`), 12 lab spacecraft templates (`data/templates/spacecraft_templates.json`), 4 composites (`src/model_a_chi2_bic.py:58-74`), and 3 benchmarks (`NORM_IDX = 4`, exact `1.00000`).
- **Minor provenance/implementation items to note or fix:**
  1. **Doc-vs-code composite weight mismatch:** `FREEZE.md:12` states *"4 canonical 50/50 spacecraft-bus composites"*, whereas `src/model_a_chi2_bic.py:61` defines `Composite_WhitePaint_Al` as **75/25** (`0.75` `USGS_TiO2_WhitePaint` + `0.25` `BRDF_Spacecraft_Aluminum`).
  2. **VDA-Kapton two-pass Fresnel truncation:** `src/build_templates.py:250` computes `R_front + ((1 - R_front)**2) * R_al_g * exp(-2 * alpha * 25.4)`, omitting the infinite-bounce internal reflection denominator `1 / (1 - R_front * R_al_g * exp(-2 * alpha * 25.4))`. Quantified max normalized discrepancy across the 16 bands is `0.0154` (comparable to `sigma_sys = 0.015`; negligible impact on `VDA_Kapton_25um` where median `delta_chi2 = 780.5`).
  3. **BRDF flat-field & 374 nm extrapolation:** `src/build_templates.py:188-225` normalizes all Gonçalves+2026 observer angles against a single reference spectrum (`White/Incidente_45/Observer_60.SSM`) and linearly extrapolates `374 nm` (`med[0] = max(0.05, med[1] - (med[2] - med[1]))`) due to low lamp counts. Acceptable given core-band gating (`462–946 nm`), but should be explicitly acknowledged.
  4. **Default parameter comment drift:** `src/model_c_veto.py:33,88` defaults `max_single_band_frac = 0.60` (`>60%`), which is overridden to `0.72` by `FrozenThresholds` (`src/pipeline.py:29`, matching `FREEZE.md:31`).

### 3(b). 95% CL Upper-Limit Accounting (`2.996 / (N_eligible * TPR)`) — **REVISION REQUIRED**

In `STATUS.md:19`, the lane reports 95% CL upper limits of `< 6.3e-5` (Kapton/MLI), `< 5.7e-5` (Solar Cell), and `< 8.8e-5` (White Paint), and `GRIEF.md:7` summarizes this as `f < 6e-5`. Auditing the exact `2.995732 / (53,344 * TPR)` calculation uncovers **two issues**:

1. **Downward rounding & summary inconsistency (Minor):**
   - Using `N_eligible = 53,344` and `results/pre_unblind_controls.json` synthetic TPRs:
     - `VDA_Kapton_25um` (`TPR_syn = 0.890`): `2.995732 / (53344 * 0.890) = 6.310e-5`, which was rounded **down** to `< 6.3e-5` in `STATUS.md:19` (upper limits must be rounded *up*, i.e., `< 6.4e-5`).
     - `GRIEF.md:7` states `f < 6 x 10^{-5}` for all three families, contradicting `< 8.8e-5` for White Paint in `STATUS.md:19`.
2. **Severe TPR overestimation from synthetic SNR & UV flag mismatch (Major):**
   - `src/swarm_controls.py:24-41,58-60` evaluates `TPR_syn` at `SNR ~ Uniform(22, 80)` (median ~51), `p_flag_edge = 0.08` (`84.6%` with both `374 & 418 nm` unflagged), and `band_rel = [2.6, 1.7]` at `(374, 418) nm`.
   - **Actual `53,344` quality-eligible Gaia DR3 SSOs:**
     - `median_core_snr` quantiles `[5, 10, 25, 50, 75, 90, 95]` = **`[15.71, 16.44, 19.09, 25.88, 40.92, 71.79, 110.90]`** — **`37.79%`** lie below the synthetic injection floor (`SNR < 22`).
     - Band `374 nm` is `flag == 0` in only **`29.3%`** of eligible SSOs (`med_err = 0.1088`, `2.99× e550`), `418 nm` in `92.7%` (`med_err = 0.0766`, `2.11× e550`), and **both `374 & 418 nm` are simultaneously `flag == 0` in only `23.1%`** (`~12,322 / 53,344`).
   - Because `src/model_c_veto.py:108-128` requires `uv_both_good`, `(1 - R_374)/e_374 >= 6.0`, and `SNR_418 >= 10.0` for `white_paint`, **76.9% of the `53,344` quality-eligible catalog has zero detection efficiency for white paint**.
   - **Independent catalog-weighted injection audit** (injecting each template onto `N = 2,000` random draws of actual quality-eligible Gaia DR3 error, flag, and `num_of_spectra` vectors using the frozen pipeline):

| Template | `TPR_syn` (`Uniform(22,80)`) | Claimed / Syn 95% UL | **`TPR_real` (Actual Gaia DR3)** | **True Catalog-Weighted 95% UL** | Ratio (`UL_real / UL_syn`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `VDA_Kapton_25um` | `0.890` | `6.31e-5` (rep. `<6.3e-5`) | **`0.815`** | **`6.89e-5`** (`< 6.9e-5`) | `1.09×` |
| `Au_MLI_Foil` | `0.910` | `6.17e-5` | **`0.840`** | **`6.69e-5`** (`< 6.7e-5`) | `1.08×` |
| `BRDF_Aluminized_MLI` | `1.000` | `5.62e-5` | **`0.605`** | **`9.29e-5`** (`< 9.3e-5`) | `1.65×` |
| `BRDF_SolarCell_Cover` | `0.995` | `5.64e-5` | **`0.709`** | **`7.93e-5`** (`< 8.0e-5`) | `1.41×` |
| `BRDF_SolarCell_NewCover` | `1.000` | `5.62e-5` | **`0.615`** | **`9.14e-5`** (`< 9.2e-5`) | `1.63×` |
| `BRDF_SolarCell_Bare` | `0.990` | `5.67e-5` (rep. `<5.7e-5`) | **`0.536`** | **`1.05e-4`** (`< 1.1e-4`) | `1.85×` |
| `USGS_TiO2_WhitePaint` | `0.810` | `6.93e-5` | **`0.131`** | **`4.30e-4`** (`< 4.3e-4`) | **`6.20×`** |
| `USGS_ZnO_WhitePaint` | `0.640` | `8.77e-5` (rep. `<8.8e-5`) | **`0.116`** | **`4.84e-4`** (`< 4.9e-4`) | **`5.52×`** |

### 3(c). Model B (PCA + IsolationForest) OOD Leakage & Threshold Sensitivity — **PASS (Minor Caveats)**

- **No target/label leakage:** `src/model_b_ood.py:183-212` trains both PCA and the 200-tree IsolationForest exclusively on `12,000` synthetic Bus-DeMeo realizations; neither spacecraft templates nor real Gaia DR3 spectra enter training.
- **Physics-informed feature engineering:** `src/model_b_ood.py:218-220` augments the 14-band IsolationForest input with 3 spacecraft-motivated features (`blue_curv` for 500 nm Kapton/Au edge, `al_dip` for 814 nm Al dip, `nir_jump` for solar-cell >900 nm rebound). While not data leakage, this should be described as physics-informed OOD feature augmentation rather than strictly template-agnostic OOD.
- **`pass_model_b` accounting quirk:** `src/pipeline.py:110` sets `pass_b = np.where(is_wp, True, pass_b_optical)`, which unconditionally passes `315` objects whose best Model A template is `white_paint` even when `delta_chi2 < 0` and `pass_b_optical == False` (actual `pass_b_optical = 11,114`; `is_wp_bypass_only = 315`; total `11,429`). Harmless to `pass_joint`, but slightly inflates the reported `pass_model_b` count.
- **Threshold sensitivity:** Sweeping `min_z_pca_14 in [1.5, 2.0, 2.5, 3.0, 3.5]` × `min_iforest_14 in [0.45, 0.50, 0.52, 0.55, 0.60]` yields `0–3` joint survivors across the entire 25-point grid, all matched to aluminum. Even removing Model B completely (`pass_model_a & pass_model_c`) yields only **3** objects (`(15917) Rosahavel`, `(16645) Aldalara`, `(57108) 2001 OS74`, all aluminum) and **0** Kapton/MLI, Solar-Cell, or White-Paint candidates. The null result is completely insensitive to Model B thresholds.

### 3(d). Honest Disclosure of Bare Metal Degeneracy & Km-Scale Scope — **PASS (Exemplary)**

- **Bare stainless steel / titanium X-type degeneracy:** Quantitatively proved as a counterexample in `ASSUMPTIONS.md:27-33` (A4: `SS_Austenitic_Centaur` `dChi2 = 2.05` vs `Xc`; `Ti_Johnson` `dChi2 = 15.23` vs `Cg`; `2020_SO_CentaurD` `0.0%` recovery) and prominently disclosed in `GRIEF.md:9-11`.
- **Km-scale main-belt scope & space weathering:** Explicitly disclosed in `GRIEF.md:5-7,25-27` (acknowledging `H <= 16` / `D >= 1–100 km` selection bias and inability to constrain meter-scale NEO probes or heavily space-weathered relics).

---

## 4. Required Revisions for Acceptance

1. **[Required] Recompute and report real-Gaia-DR3 catalog-weighted 95% CL upper limits** by injecting spacecraft templates onto the actual error, flag, and `num_of_spectra` vectors of the `53,344` quality-eligible Gaia DR3 SSOs (or, for white paint, additionally reporting the UV-eligible subsample `N_uv = 12,322` with both 374 & 418 nm `flag == 0`). Update `STATUS.md:19` and `GRIEF.md:7` so all upper limits are rounded conservatively *upward* and consistent across files (`< 6.9e-5` VDA-Kapton, `< 8.0e-5`–`< 1.1e-4` Solar Cells, `< 4.3e-4`–`< 4.9e-4` TiO2/ZnO White Paint).
2. **[Recommended] Document minor code/doc discrepancies:** Correct `FREEZE.md:12` / `STATUS.md` note on `Composite_WhitePaint_Al` (75/25, not 50/50), note the `is_wp` bypass contribution (`315` of `11,429`) to `pass_model_b`, and disclose the physics-informed curvature features in Model B and two-pass Fresnel / BRDF 374 nm extrapolation in template construction.

---

**Final Determination:** **`VERDICT: MINOR REVISION`**
