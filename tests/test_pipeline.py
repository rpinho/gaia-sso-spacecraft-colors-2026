"""Permanent pytest regression suite for the Gaia DR3 SSO spacecraft-material search."""

from __future__ import annotations

import numpy as np
import pytest

from src.pipeline import FrozenThresholds, SpacecraftSearchPipeline
from src.templates import load_busdemeo_templates, load_spacecraft_templates


@pytest.fixture(scope="module")
def pipeline() -> SpacecraftSearchPipeline:
    return SpacecraftSearchPipeline(FrozenThresholds())


def test_template_integrity():
    nat_names, nat_means, nat_stds = load_busdemeo_templates()
    assert len(nat_names) == 24
    assert nat_means.shape == (24, 16)
    assert nat_stds.shape == (24, 16)
    assert np.all(np.isfinite(nat_means))
    assert np.allclose(nat_means[:, 4], 1.0, atol=1e-4)

    sc_names, sc_fams, sc_means, benchmarks = load_spacecraft_templates()
    assert len(sc_names) == 12
    assert sc_means.shape == (12, 16)
    assert np.all(np.isfinite(sc_means))
    assert np.allclose(sc_means[:, 4], 1.0, atol=1e-4)
    assert set(benchmarks.keys()) == {
        "J002E3_Apollo12_SIVB",
        "2020_SO_CentaurD",
        "Centaur_Probe_Composite",
    }


def test_regression_kapton_recovery(pipeline: SpacecraftSearchPipeline):
    """Bug #2 regression: VDA-Kapton 25um must pass Models A, B, and C at SNR=50."""
    sc_names, _, sc_means, _ = load_spacecraft_templates()
    k = sc_names.index("VDA_Kapton_25um")
    r = sc_means[k][None, :]
    e = np.full((1, 16), 0.02)
    f = np.zeros((1, 16), dtype=int)
    t = np.array([20])
    res = pipeline.score_batch(r, e, f, t)
    assert res.pass_model_a[0], f"Kapton failed Model A: dChi2={res.model_a.delta_chi2_full[0]}"
    assert res.pass_model_b[0], f"Kapton failed Model B: zPCA={res.model_b.z_pca_14[0]}, IF={res.model_b.iforest_14[0]}"
    assert res.pass_model_c[0], "Kapton failed Model C veto"
    assert res.pass_joint[0]


def test_regression_white_paint_and_j002e3_recovery(pipeline: SpacecraftSearchPipeline):
    """Bug #1 regression: TiO2 white paint & J002E3 must pass without single-band veto."""
    sc_names, _, sc_means, benchmarks = load_spacecraft_templates()
    k = sc_names.index("USGS_TiO2_WhitePaint")
    r = np.vstack([sc_means[k], benchmarks["J002E3_Apollo12_SIVB"]["reflectance"]])
    e = np.full((2, 16), 0.015)
    # Realistic UV error still gives SNR >= 10 at 374 nm for bright objects
    e[:, 0] = 0.008
    e[:, 1] = 0.015
    f = np.zeros((2, 16), dtype=int)
    t = np.array([20, 20])
    res = pipeline.score_batch(r, e, f, t)
    assert res.pass_joint[0], f"TiO2 white paint failed: dChi2={res.model_a.delta_chi2_full[0]}"
    assert res.pass_joint[1], f"J002E3 failed: dChi2={res.model_a.delta_chi2_full[1]}"


def test_regression_composite_spacecraft_recovery(pipeline: SpacecraftSearchPipeline):
    """Bug #3 regression: multi-material Centaur_Probe_Composite must be recovered."""
    _, _, _, benchmarks = load_spacecraft_templates()
    r = benchmarks["Centaur_Probe_Composite"]["reflectance"][None, :]
    e = np.full((1, 16), 0.02)
    f = np.zeros((1, 16), dtype=int)
    t = np.array([20])
    res = pipeline.score_batch(r, e, f, t)
    assert res.pass_joint[0], (
        f"Centaur composite failed: dChi2={res.model_a.delta_chi2_full[0]:.1f}, "
        f"A={res.pass_model_a[0]}, B={res.pass_model_b[0]}, C={res.pass_model_c[0]}"
    )


def test_all_natural_busdemeo_classes_rejected(pipeline: SpacecraftSearchPipeline):
    """Every natural Bus-DeMeo class (including extreme A/V/D and B/C) must be rejected."""
    _, nat_means, _ = load_busdemeo_templates()
    e = np.full_like(nat_means, 0.02)
    f = np.zeros(nat_means.shape, dtype=int)
    t = np.full(len(nat_means), 20)
    res = pipeline.score_batch(nat_means, e, f, t)
    assert not np.any(res.pass_joint), f"Natural classes falsely passed: {np.where(res.pass_joint)[0]}"


def test_single_band_glitch_and_red_edge_scatter_vetoed(pipeline: SpacecraftSearchPipeline):
    """Corrupted single-band spikes and >950 nm Gaia RP scatter must be vetoed."""
    _, nat_means, _ = load_busdemeo_templates()
    # B-type asteroid with huge 1034 nm RP scatter (mimicking solar cell NIR rise)
    r_rp = nat_means[1].copy()
    r_rp[14] = 1.35
    r_rp[15] = 1.90
    # C-type asteroid with single-band glitch at 462 nm
    r_glitch = nat_means[2].copy()
    r_glitch[2] = 0.15
    r = np.vstack([r_rp, r_glitch])
    e = np.full((2, 16), 0.02)
    f = np.zeros((2, 16), dtype=int)
    t = np.array([20, 20])
    res = pipeline.score_batch(r, e, f, t)
    assert not res.pass_joint[0], "Red-edge >950 nm RP scatter was not vetoed"
    assert not res.pass_joint[1], "Single-band glitch was not vetoed"


def test_deterministic_scoring():
    """Fresh pipeline instances must produce bit-identical scores."""
    p1 = SpacecraftSearchPipeline(FrozenThresholds())
    p2 = SpacecraftSearchPipeline(FrozenThresholds())
    _, _, sc_means, _ = load_spacecraft_templates()
    e = np.full_like(sc_means, 0.02)
    f = np.zeros(sc_means.shape, dtype=int)
    t = np.full(len(sc_means), 15)
    r1 = p1.score_batch(sc_means, e, f, t)
    r2 = p2.score_batch(sc_means, e, f, t)
    assert np.array_equal(r1.model_a.delta_chi2_full, r2.model_a.delta_chi2_full)
    assert np.array_equal(r1.model_b.iforest_14, r2.model_b.iforest_14)
    assert np.array_equal(r1.pass_joint, r2.pass_joint)


def test_regression_gaia_ecsv_null_parsing(tmp_path):
    """Bug #4 regression: Gaia DR3 ECSV encodes missing fields as literal 'null'."""
    import gzip
    from src.gaia_loader import load_gaia_sso_spectra

    shard = tmp_path / "SsoReflectanceSpectrum_00.csv.gz"
    lines = [
        "# %ECSV 1.0",
        "source_id,solution_id,number_mp,denomination,nb_samples,num_of_spectra,reflectance_spectrum,reflectance_spectrum_err,wavelength,reflectance_spectrum_flag",
        "12345,1,null,2020 XX,16,12,null,null,374.0,2",
        "12345,1,null,2020 XX,16,12,1.0,0.02,550.0,0",
    ]
    with gzip.open(shard, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    out = load_gaia_sso_spectra(tmp_path)
    assert out["source_id"][0] == 12345
    assert out["number_mp"][0] == -1
    assert np.isnan(out["refl"][0, 0])
    assert out["flags"][0, 0] == 2
    assert out["refl"][0, 4] == pytest.approx(1.0)
    assert out["flags"][0, 4] == 0


def test_regression_real_catalog_upper_limits_and_upward_rounding():
    """R1 regression: 95% CL upper limits must use real-catalog TPR and round conservatively UPWARD."""
    import json
    from pathlib import Path
    from src.real_catalog_completeness import (
        POISSON_95_ZERO,
        round_up_sig,
        upper_limit_95_poisson_zero,
    )

    # Specifically locks against the R1 downward-rounding bug (6.310e-5 -> 6.4e-5, never 6.3e-5)
    ul_exact, ul_up = upper_limit_95_poisson_zero(53344, 0.890, sig_figs=2)
    assert ul_exact == pytest.approx(6.310e-5, rel=1e-3)
    assert ul_up >= ul_exact
    assert ul_up == pytest.approx(6.4e-5, rel=1e-12)
    assert round_up_sig(4.2804e-4, 2) == pytest.approx(4.3e-4, rel=1e-12)
    assert round_up_sig(1.0462e-4, 2) == pytest.approx(1.1e-4, rel=1e-12)

    # Verify committed real_catalog_completeness.json internal consistency
    rc_path = Path(__file__).resolve().parents[1] / "results" / "real_catalog_completeness.json"
    assert rc_path.exists(), "results/real_catalog_completeness.json missing"
    d = json.loads(rc_path.read_text(encoding="utf-8"))
    cs = d["catalog_stats"]
    assert cs["n_total_gaia_dr3_ssos"] == 60518
    assert cs["n_quality_eligible"] == 53344
    assert cs["n_uv_both_unflagged"] == 12322
    assert 0.22 <= cs["frac_uv_both_unflagged"] <= 0.24
    assert d["n_draws_per_template"] >= 2000

    for name, v in d["per_template"].items():
        if v["tpr_real"] > 0:
            expected_exact = POISSON_95_ZERO / (cs["n_quality_eligible"] * v["tpr_real"])
            assert v["ul95_exact"] == pytest.approx(expected_exact, rel=1e-3), name
            assert v["ul95_conservative_up"] >= v["ul95_exact"], f"{name} rounded downward!"
    # White-paint real-catalog upper limits must reflect the ~23.1% UV-unflagged rate
    assert d["per_template"]["USGS_TiO2_WhitePaint"]["ul95_conservative_up"] >= 4.0e-4
    assert d["per_template"]["USGS_ZnO_WhitePaint"]["ul95_conservative_up"] >= 4.5e-4
