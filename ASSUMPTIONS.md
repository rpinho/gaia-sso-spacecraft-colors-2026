# ASSUMPTIONS.md — Explicit Assumptions, Proofs & Counterexamples

Every implicit assumption in this blind Gaia DR3 SSO spacecraft-material search is listed below with a quantitative numerical proof or concrete counterexample (verified in `src/check_assumptions.py` -> `results/assumption_checks.json`).

## A1. Extreme A/V/D-Type Asteroid Mimicry of Kapton / Gold MLI
- **Assumption:** Ultra-red natural asteroids (olivine-rich A-types, pyroxene-rich V-types, organic-rich D-types such as (269) Justitia or (3552) Don Quixote) do not falsely trigger `VDA_Kapton_25um` or `Au_MLI_Foil`.
- **Numerical Test (`A1_extreme_AVD_mimicry_of_Kapton`):** Simulated 900 extreme reddened A, V, and D-type spectra with additional continuum reddening up to $\beta = +0.60\,\mu\text{m}^{-1}$ at SNR=50.
- **Result (PROVED under Model C phase-tilt veto):**
  - Without the phase-tilt veto, extreme reddened A/D-types reach $\max \Delta\chi^2_{\text{full}} = +160.02$.
  - With the Model C phase-tilt veto ($\Delta\chi^2_{\text{tilted}} \ge 15.0$), $\max \Delta\chi^2_{\text{tilted}} = -60.21$, yielding **0 / 900** joint false positives (`pass_joint = 0`).
  - **Physical reason:** Kapton HN and Gold MLI exhibit a sharp electronic cut-on edge between 462 and 550 nm followed by a flat red plateau, whereas reddened A/D-types have a smooth linear/concave slope across 462–1034 nm and V-types have a deep 900–950 nm pyroxene band.

## A2. Blue B-Type / C-Type Asteroid Mimicry of Solar Cells / Aluminum / Aluminized MLI
- **Assumption:** Strongly blue-sloped B-type and C-type asteroids (e.g., (3200) Phaethon, (2) Pallas) do not mimic solar cells (`BRDF_SolarCell_*`), aluminized MLI (`BRDF_Aluminized_MLI`), or spacecraft aluminum.
- **Numerical Test (`A2_blue_BC_mimicry_of_solar_Al_MLI`):** Simulated 900 blue-sloped B, C, and Cb-type spectra with slopes down to $\beta = -0.60\,\mu\text{m}^{-1}$, plus a deterministic grid of B-type slopes down to $\beta = -0.90\,\mu\text{m}^{-1}$.
- **Result (PROVED):** **0 / 900** random draws and **0 / 19** extreme blue-slope grid points passed (`pass_a = 0`, `pass_b = 0`, `pass_joint = 0`).
- **Physical reason:** Solar cells combine a blue anti-reflection peak (462–506 nm) with a sharp >946 nm silicon/GaAs bandgap reflectance rebound (`1.19–1.83` at 1034 nm), whereas B-type asteroids continue monotonically downward into the NIR.

## A3. Gaia BP/RP Red-End (>900 nm) Systematic Scatter
- **Assumption:** Known Gaia DR3 RP red-edge systematic scatter at 946, 990, and 1034 nm (Galluccio et al. 2023, A&A 674, A35) does not create false solar-cell or aluminum detections.
- **Numerical Test (`A3_gaia_red_edge_gt900nm_scatter`):** Injected severe multiplicative red-edge scatter (`0.85–1.25x` at 946 nm, `0.75–1.50x` at 990 nm, `0.60–2.20x` at 1034 nm) onto 1,000 natural Bus-DeMeo asteroids.
- **Result (PROVED by Joint A+B+C, COUNTEREXAMPLE for Model B alone):**
  - Model B alone fires on **232 / 1,000 (23.2%)** of red-edge-corrupted asteroids!
  - Model A alone fires on **2 / 1,000 (0.2%)**.
  - Joint Models A + B + C (with Model C's core 462–946 nm requirement) yields **0 / 1,000 (0.0%)** false positives.

## A4. Bare Metal (Stainless Steel / Titanium) Detectability in Gaia Optical Bands
- **Assumption:** Can Gaia DR3 374–1034 nm spectra detect bare stainless steel (Centaur-D / 2020 SO) or bare titanium spacecraft?
- **Result (CONCRETE COUNTEREXAMPLE / DISPROVED):**
  - Even at SNR=100, `SS_Austenitic_Centaur` matches natural Bus-DeMeo `Xc` with $\Delta\chi^2_{\text{full}} = 2.05$ (`pass_joint = False`), and `2020_SO_CentaurD` has median $\Delta\chi^2_{\text{full}} = -30.7$ (`0.0%` recovery).
  - `Ti_Johnson` matches `Cg` with $\Delta\chi^2_{\text{full}} = 15.23$ (`pass_joint = False`).
  - **Disclosure:** This search is physically sensitive to **Kapton/Gold/Aluminized MLI, Solar Cells, and TiO2/ZnO White Thermal Paint**, and is **physically blind** to bare stainless-steel / bare titanium rocket bodies (confirming Battle et al. 2024, PSJ 5:96).

## A5. Natural UV Charge-Transfer Drop-Off vs White Thermal Paint (TiO2 / ZnO)
- **Assumption:** A deep UV drop at 374 nm ($R_{374} \le 0.35$) combined with a flat 462–946 nm continuum uniquely identifies TiO2/ZnO white thermal paint (J002E3).
- **Result (CONCRETE COUNTEREXAMPLE):**
  - On a synthetic C-type asteroid with an artificially steep UV charge-transfer drop (`R_374 <= 0.30`, `R_418 = 0.65`, SNR >= 65), `r374 = 0.30` and `0.25` DO pass the `white_paint` gate.
  - **Mitigation:** Any unblinded Gaia DR3 survivor matched to `white_paint` MUST be independently vetted against Gaia BP UV calibration systematics (374 nm is the noisiest BP edge band in Gaia DR3) and external geometric albedo ($p_V > 0.40$ for white paint vs $p_V \approx 0.05$ for hydrated C/Ch/Cgh-type asteroids).

## A6. Single-Epoch / Phase-Angle Averaging in Gaia DR3 Mean Spectra
- **Assumption:** Gaia DR3 `sso_reflectance_spectrum` averages multiple transits over 2014–2017, smearing out rotational phase variations and single-transit cosmic rays when `num_of_spectra >= 5`.
- **Caveat:** A rapidly tumbling artificial body with mixed facets (e.g., specular solar panel + matte MLI) observed at few transits could exhibit inflated transit-to-transit scatter (`reflectance_spectrum_err`), which reduces $\Delta\chi^2$ and lowers sensitivity rather than creating false positives.
