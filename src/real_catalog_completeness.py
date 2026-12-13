"""Real-catalog-weighted completeness & 95% CL upper limits on Gaia DR3 SSOs.

Injects each frozen spacecraft template (and known artificial benchmarks) onto
N >= 2,000 random draws of the ACTUAL error, flag, and num_of_spectra vectors
from the 53,344 quality-eligible Gaia DR3 SSOs, using the exact frozen pipeline.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import time
import numpy as np

from .gaia_loader import load_gaia_sso_spectra
from .pipeline import FrozenThresholds, SpacecraftSearchPipeline
from .templates import CORE_IDX, GAIA_WAVELENGTHS_NM, UV_IDX, load_spacecraft_templates

POISSON_95_ZERO = -math.log(0.05)  # 2.995732273553991


def round_up_sig(value: float, sig_figs: int = 2) -> float:
    """Conservatively round a positive upper limit UPWARD to `sig_figs` significant digits."""
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"Expected positive finite value, got {value}")
    exp = math.floor(math.log10(value))
    scale = 10.0 ** (exp - (sig_figs - 1))
    # Avoid floating-point overshoot on exact multiples
    rounded = math.ceil((value / scale) - 1e-12) * scale
    return float(f"{rounded:.{sig_figs - 1}e}")


def upper_limit_95_poisson_zero(
    n_eligible: int,
    tpr: float,
    sig_figs: int = 2,
) -> tuple[float, float]:
    """Compute exact and conservatively-rounded-upward 95% CL Poisson upper limit for 0 detections."""
    if n_eligible <= 0:
        raise ValueError("n_eligible must be positive")
    if tpr <= 0.0:
        return math.inf, math.inf
    ul_exact = POISSON_95_ZERO / (float(n_eligible) * float(tpr))
    ul_up = round_up_sig(ul_exact, sig_figs=sig_figs)
    return ul_exact, ul_up


def compute_real_catalog_completeness(
    data_dir: Path,
    n_draws: int = 2500,
    seed: int = 20261213,
    out_json: Path | None = None,
) -> dict:
    t0 = time.time()
    data = load_gaia_sso_spectra(data_dir)
    pipe = SpacecraftSearchPipeline(FrozenThresholds())

    refl = data["refl"]
    err = data["err"]
    flags = data["flags"]
    nspec = data["num_of_spectra"]
    n_total = len(nspec)

    # Identify exact quality-eligible base using frozen Model C criteria
    good = (flags == 0) & np.isfinite(refl) & np.isfinite(err) & (err > 0) & (refl > 0)
    n_good_full = np.sum(good, axis=1)
    n_good_core = np.sum(good[:, CORE_IDX], axis=1)
    snr = np.where(good, refl / np.maximum(err, 1e-12), np.nan)
    with np.errstate(all="ignore"):
        med_core_snr = np.nanmedian(snr[:, CORE_IDX], axis=1)
    med_core_snr = np.where(np.isfinite(med_core_snr), med_core_snr, 0.0)

    t = pipe.thresholds
    eligible_mask = (
        (nspec >= t.min_transits)
        & (n_good_full >= t.min_valid_full)
        & (n_good_core >= t.min_valid_core)
        & (med_core_snr >= t.min_median_core_snr)
    )
    elig_idx = np.where(eligible_mask)[0]
    n_eligible = int(len(elig_idx))

    # Real-catalog error & flag diagnostics on the quality-eligible base
    elig_flags = flags[elig_idx]
    elig_err = err[elig_idx]
    elig_snr = med_core_snr[elig_idx]
    uv374_good = (elig_flags[:, UV_IDX[0]] == 0) & np.isfinite(elig_err[:, UV_IDX[0]]) & (elig_err[:, UV_IDX[0]] > 0)
    uv418_good = (elig_flags[:, UV_IDX[1]] == 0) & np.isfinite(elig_err[:, UV_IDX[1]]) & (elig_err[:, UV_IDX[1]] > 0)
    uv_both_mask = uv374_good & uv418_good
    n_uv_eligible = int(np.sum(uv_both_mask))

    snr_quantiles = {
        f"p{q:02d}": round(float(np.percentile(elig_snr, q)), 2)
        for q in (5, 10, 25, 50, 75, 90, 95)
    }
    catalog_stats = {
        "n_total_gaia_dr3_ssos": n_total,
        "n_quality_eligible": n_eligible,
        "median_core_snr_quantiles": snr_quantiles,
        "frac_snr_below_22": round(float(np.mean(elig_snr < 22.0)), 4),
        "frac_374nm_unflagged": round(float(np.mean(uv374_good)), 4),
        "frac_418nm_unflagged": round(float(np.mean(uv418_good)), 4),
        "n_uv_both_unflagged": n_uv_eligible,
        "frac_uv_both_unflagged": round(float(np.mean(uv_both_mask)), 4),
    }

    sc_names, sc_fams, sc_means, benchmarks = load_spacecraft_templates()
    dl_um = (GAIA_WAVELENGTHS_NM - 550.0) / 1000.0
    rng = np.random.default_rng(seed)

    # Fixed pool of real quality-eligible Gaia DR3 error/flag/transit draws
    draw_pos = rng.choice(elig_idx, size=n_draws, replace=False)
    draw_err = err[draw_pos].copy()
    draw_flags = flags[draw_pos].copy()
    draw_nspec = nspec[draw_pos].copy()
    draw_uv_both = (
        (draw_flags[:, UV_IDX[0]] == 0)
        & (draw_flags[:, UV_IDX[1]] == 0)
        & np.isfinite(draw_err[:, UV_IDX[0]])
        & np.isfinite(draw_err[:, UV_IDX[1]])
        & (draw_err[:, UV_IDX[0]] > 0)
        & (draw_err[:, UV_IDX[1]] > 0)
    )
    # Replace non-finite errors on flagged bands with harmless positive sentinel so rng.normal is finite
    safe_err = np.where(np.isfinite(draw_err) & (draw_err > 0), draw_err, 0.05)

    def eval_template(template_r: np.ndarray, add_tilt: bool = True) -> dict:
        if add_tilt:
            beta = rng.normal(0.0, 0.04, size=(n_draws, 1))
            base = template_r[None, :] * (1.0 + beta * dl_um[None, :])
        else:
            base = np.tile(template_r, (n_draws, 1))
        noisy = np.maximum(base + rng.normal(0.0, safe_err), 0.01)
        # Normalize at 550 nm (matching Gaia DR3 convention)
        noisy = noisy / noisy[:, 4:5]
        # Mask bands that were NaN/flagged in the real Gaia DR3 spectrum
        inj_r = np.where(draw_flags == 0, noisy, np.nan)
        inj_e = np.where(draw_flags == 0, draw_err, np.nan)

        res = pipe.score_batch(inj_r, inj_e, draw_flags, draw_nspec)
        tpr = float(np.mean(res.pass_joint))
        ul_exact, ul_up = upper_limit_95_poisson_zero(n_eligible, tpr)

        entry = {
            "n_draws": int(n_draws),
            "pass_a": round(float(np.mean(res.pass_model_a)), 4),
            "pass_b": round(float(np.mean(res.pass_model_b)), 4),
            "pass_c": round(float(np.mean(res.pass_model_c)), 4),
            "tpr_real": round(tpr, 4),
            "ul95_exact": round(ul_exact, 8) if math.isfinite(ul_exact) else None,
            "ul95_conservative_up": ul_up if math.isfinite(ul_up) else None,
        }
        # Also record conditional recovery on the UV-eligible subsample (both 374 & 418 nm unflagged)
        if np.any(draw_uv_both):
            tpr_uv = float(np.mean(res.pass_joint[draw_uv_both]))
            ul_uv_exact, ul_uv_up = upper_limit_95_poisson_zero(n_uv_eligible, tpr_uv)
            entry["tpr_uv_eligible"] = round(tpr_uv, 4)
            entry["ul95_uv_exact"] = round(ul_uv_exact, 8) if math.isfinite(ul_uv_exact) else None
            entry["ul95_uv_conservative_up"] = ul_uv_up if math.isfinite(ul_uv_up) else None
        return entry

    per_template = {}
    for k, name in enumerate(sc_names):
        info = eval_template(sc_means[k], add_tilt=True)
        info["family"] = sc_fams[k]
        per_template[name] = info

    per_benchmark = {}
    for bname, binfo in benchmarks.items():
        info = eval_template(binfo["reflectance"], add_tilt=False)
        info["expected_detectable_optical"] = binfo["expected_detectable_optical"]
        per_benchmark[bname] = info

    out = {
        "seed": seed,
        "n_draws_per_template": n_draws,
        "poisson_95_zero": POISSON_95_ZERO,
        "catalog_stats": catalog_stats,
        "per_template": per_template,
        "per_benchmark": per_benchmark,
        "timing_sec": round(time.time() - t0, 2),
    }

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(out, indent=2, sort_keys=True), encoding="utf-8")
    return out


if __name__ == "__main__":
    raw_dir = Path(
        os.environ.get(
            "GAIA_SSO_DIR",
            str(Path.home() / "dev/agy_swarm_m4_1213/alien_sso_spacecraft_colors/raw_gaia_dr3"),
        )
    )
    out_path = Path(__file__).resolve().parents[1] / "results" / "real_catalog_completeness.json"
    res = compute_real_catalog_completeness(raw_dir, n_draws=2500, out_json=out_path)
    print(f"Real-catalog completeness saved to {out_path} ({res['timing_sec']}s)")
    print("Catalog stats:", json.dumps(res["catalog_stats"]))
    for name, v in res["per_template"].items():
        ul_s = f"{v['ul95_conservative_up']:.2e}" if v["ul95_conservative_up"] else "inf"
        print(
            f"  {name:26s} [{v['family']:11s}]: TPR_real={v['tpr_real']:.4f} "
            f"UL95_exact={str(v['ul95_exact']):>10s} UL95_up={ul_s}"
        )
    print("Benchmarks:")
    for name, v in res["per_benchmark"].items():
        ul_s = f"{v['ul95_conservative_up']:.2e}" if v["ul95_conservative_up"] else "inf"
        print(f"  {name:26s}: TPR_real={v['tpr_real']:.4f} UL95_up={ul_s}")
