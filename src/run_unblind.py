"""Frozen unblinding script for Gaia DR3 SSO reflectance spectra (60,518 asteroids).

DO NOT RUN until FREEZE.md is committed to git and pre-unblinding controls pass.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np

from .gaia_loader import load_gaia_sso_spectra
from .pipeline import FrozenThresholds, SpacecraftSearchPipeline


def _summarize_candidate(idx: int, data: dict, res, sc_names: list[str], nat_names: list[str]) -> dict:
    ma = res.model_a
    mb = res.model_b
    mc = res.model_c
    return {
        "source_id": int(data["source_id"][idx]),
        "number_mp": int(data["number_mp"][idx]),
        "denomination": str(data["denomination"][idx]),
        "num_of_spectra": int(data["num_of_spectra"][idx]),
        "best_sc": sc_names[int(ma.best_sc_idx[idx])],
        "best_nat": nat_names[int(ma.best_nat_idx[idx])],
        "delta_chi2_full": round(float(ma.delta_chi2_full[idx]), 3),
        "delta_chi2_core": round(float(ma.delta_chi2_core[idx]), 3),
        "delta_chi2_tilted": round(float(ma.delta_chi2_tilted[idx]), 3),
        "chi2_nu_sc_full": round(float(ma.chi2_nu_sc_full[idx]), 3),
        "chi2_nu_sc_core": round(float(ma.chi2_nu_sc_core[idx]), 3),
        "max_single_band_frac": round(float(ma.max_single_band_frac[idx]), 4),
        "z_pca_14": round(float(mb.z_pca_14[idx]), 3),
        "iforest_14": round(float(mb.iforest_14[idx]), 4),
        "z_pca_core": round(float(mb.z_pca_core[idx]), 3),
        "iforest_core": round(float(mb.iforest_core[idx]), 4),
        "median_core_snr": round(float(mc.median_core_snr[idx]), 2),
        "n_valid_full": int(ma.n_valid_full[idx]),
        "n_valid_core": int(ma.n_valid_core[idx]),
        "pass_a": bool(res.pass_model_a[idx]),
        "pass_b": bool(res.pass_model_b[idx]),
        "pass_c": bool(res.pass_model_c[idx]),
        "pass_joint": bool(res.pass_joint[idx]),
        "veto_reasons": [
            name
            for name, arr in [
                ("transits", mc.veto_transits),
                ("completeness", mc.veto_completeness),
                ("low_snr", mc.veto_low_snr),
                ("single_band", mc.veto_single_band),
                ("edge_only", mc.veto_edge_only),
                ("phase_tilt", mc.veto_phase_tilt),
            ]
            if bool(arr[idx])
        ],
        "refl": [round(float(x), 4) if np.isfinite(x) else None for x in data["refl"][idx]],
        "err": [round(float(x), 4) if np.isfinite(x) else None for x in data["err"][idx]],
        "flags": [int(x) for x in data["flags"][idx]],
    }


def run_unblind(data_dir: Path, out_json: Path) -> dict:
    t0 = time.time()
    data = load_gaia_sso_spectra(data_dir)
    n_total = len(data["source_id"])
    t_load = time.time() - t0

    pipe = SpacecraftSearchPipeline(FrozenThresholds())
    res = pipe.score_batch(
        data["refl"], data["err"], data["flags"], data["num_of_spectra"]
    )
    t_score = time.time() - t0 - t_load

    # Empirical real-data wavelength-scrambled null control (fixed seed)
    rng = np.random.default_rng(20261213)
    scr_r = data["refl"].copy()
    scr_e = data["err"].copy()
    scr_f = data["flags"].copy()
    for i in range(n_total):
        perm = rng.permutation(16)
        scr_r[i] = scr_r[i, perm]
        scr_e[i] = scr_e[i, perm]
        scr_f[i] = scr_f[i, perm]
    res_scr = pipe.score_batch(scr_r, scr_e, scr_f, data["num_of_spectra"])

    mc = res.model_c
    pass_ab = res.pass_model_a & res.pass_model_b
    joint_idx = np.where(res.pass_joint)[0]
    joint_order = joint_idx[np.argsort(-res.model_a.delta_chi2_full[joint_idx])]

    # Top 25 A+B candidates (including those vetoed by C) for full transparency
    ab_idx = np.where(pass_ab)[0]
    ab_order = ab_idx[np.argsort(-res.model_a.delta_chi2_full[ab_idx])][:25]

    # Family breakdown of joint survivors and A+B pre-veto candidates
    sc_names = pipe.model_a.sc_names
    nat_names = pipe.model_a.nat_names
    ab_by_sc = {}
    for i in ab_idx:
        nm = sc_names[int(res.model_a.best_sc_idx[i])]
        ab_by_sc[nm] = ab_by_sc.get(nm, 0) + 1
    joint_by_sc = {}
    for i in joint_idx:
        nm = sc_names[int(res.model_a.best_sc_idx[i])]
        joint_by_sc[nm] = joint_by_sc.get(nm, 0) + 1

    # Veto breakdown among A+B candidates
    ab_veto_counts = {
        "veto_transits": int(np.sum(pass_ab & mc.veto_transits)),
        "veto_completeness": int(np.sum(pass_ab & mc.veto_completeness)),
        "veto_low_snr": int(np.sum(pass_ab & mc.veto_low_snr)),
        "veto_single_band": int(np.sum(pass_ab & mc.veto_single_band)),
        "veto_edge_only": int(np.sum(pass_ab & mc.veto_edge_only)),
        "veto_phase_tilt": int(np.sum(pass_ab & mc.veto_phase_tilt)),
    }

    summary = {
        "n_total_gaia_dr3_ssos": int(n_total),
        "thresholds": pipe.thresholds.__dict__,
        "counts": {
            "quality_eligible_base": int(
                np.sum(~(mc.veto_transits | mc.veto_completeness | mc.veto_low_snr))
            ),
            "pass_model_a": int(np.sum(res.pass_model_a)),
            "pass_model_b": int(np.sum(res.pass_model_b)),
            "pass_model_c": int(np.sum(res.pass_model_c)),
            "pass_a_and_b": int(np.sum(pass_ab)),
            "pass_joint_abc": int(np.sum(res.pass_joint)),
        },
        "veto_breakdown_all": {
            "veto_transits": int(np.sum(mc.veto_transits)),
            "veto_completeness": int(np.sum(mc.veto_completeness)),
            "veto_low_snr": int(np.sum(mc.veto_low_snr)),
            "veto_single_band": int(np.sum(mc.veto_single_band)),
            "veto_edge_only": int(np.sum(mc.veto_edge_only)),
            "veto_phase_tilt": int(np.sum(mc.veto_phase_tilt)),
        },
        "veto_breakdown_among_ab": ab_veto_counts,
        "ab_by_template": ab_by_sc,
        "joint_by_template": joint_by_sc,
        "empirical_scrambled_real_null": {
            "n_total": int(n_total),
            "pass_a": int(np.sum(res_scr.pass_model_a)),
            "pass_b": int(np.sum(res_scr.pass_model_b)),
            "pass_joint": int(np.sum(res_scr.pass_joint)),
            "fpr_joint": float(np.mean(res_scr.pass_joint)),
        },
        "joint_survivors": [
            _summarize_candidate(int(i), data, res, sc_names, nat_names) for i in joint_order[:100]
        ],
        "top_ab_candidates": [
            _summarize_candidate(int(i), data, res, sc_names, nat_names) for i in ab_order
        ],
        "timing_sec": {"load": round(t_load, 2), "score": round(t_score, 2)},
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(summary, indent=2, sort_keys=True)
    out_json.write_text(payload, encoding="utf-8")
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    print(f"Unblinded N={n_total} Gaia DR3 SSOs in {t_load + t_score:.1f}s (SHA256={digest[:16]})")
    print("Counts:", json.dumps(summary["counts"]))
    print("A+B Veto Breakdown:", json.dumps(ab_veto_counts))
    print("Joint by template:", json.dumps(joint_by_sc))
    print("Empirical scrambled real null:", json.dumps(summary["empirical_scrambled_real_null"]))
    for c in summary["joint_survivors"][:20]:
        print(
            f"  SURVIVOR: mp={c['number_mp']} ({c['denomination']}) sc={c['best_sc']} "
            f"nat={c['best_nat']} dChi2={c['delta_chi2_full']} core={c['delta_chi2_core']} "
            f"tilt={c['delta_chi2_tilted']} chi2nu={c['chi2_nu_sc_full']} "
            f"zPCA={c['z_pca_14']} IF={c['iforest_14']} snr={c['median_core_snr']} nspec={c['num_of_spectra']}"
        )
    return summary


if __name__ == "__main__":
    raw_dir = Path(
        os.environ.get(
            "GAIA_SSO_DIR",
            str(Path.home() / "dev/agy_swarm_m4_1213/alien_sso_spacecraft_colors/raw_gaia_dr3"),
        )
    )
    out = Path(__file__).resolve().parents[1] / "results" / "gaia_dr3_unblinded.json"
    run_unblind(raw_dir, out)
