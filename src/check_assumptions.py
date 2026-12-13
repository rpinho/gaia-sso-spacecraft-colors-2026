"""Numerical proof & counterexample tests for ASSUMPTIONS.md (purely synthetic, pre-unblinding)."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from .pipeline import FrozenThresholds, SpacecraftSearchPipeline
from .templates import GAIA_WAVELENGTHS_NM, load_busdemeo_templates, load_spacecraft_templates


def run_assumption_checks(seed: int = 20261214) -> dict:
    rng = np.random.default_rng(seed)
    pipe = SpacecraftSearchPipeline(FrozenThresholds())
    nat_names, nat_means, nat_stds = load_busdemeo_templates()
    sc_names, _, sc_means, _ = load_spacecraft_templates()
    dl_um = (GAIA_WAVELENGTHS_NM - 550.0) / 1000.0

    out: dict = {}

    # 1. Extreme A/V/D-type asteroid mimicry of Kapton/MLI
    avd_idx = [nat_names.index(c) for c in ("A", "V", "D")]
    n1 = 900
    r1 = np.zeros((n1, 16))
    e1 = np.full((n1, 16), 0.02)
    f1 = np.zeros((n1, 16), dtype=int)
    t1 = np.full(n1, 20)
    for j, ci in enumerate(avd_idx):
        sl = slice(j * 300, (j + 1) * 300)
        # Extreme reddening up to +0.60 / um (ultra-red TNO/Justitia-like!)
        beta = rng.uniform(0.0, 0.60, size=(300, 1))
        sim = nat_means[ci][None, :] * (1.0 + beta * dl_um[None, :]) + rng.normal(0.0, 0.02, size=(300, 16))
        sim = np.maximum(sim, 0.05)
        r1[sl] = sim / sim[:, 4:5]
    res1 = pipe.score_batch(r1, e1, f1, t1)
    out["A1_extreme_AVD_mimicry_of_Kapton"] = {
        "n": n1,
        "pass_a": int(np.sum(res1.pass_model_a)),
        "pass_b": int(np.sum(res1.pass_model_b)),
        "pass_joint": int(np.sum(res1.pass_joint)),
        "max_delta_chi2_full": round(float(np.max(res1.model_a.delta_chi2_full)), 2),
        "max_delta_chi2_tilted": round(float(np.max(res1.model_a.delta_chi2_tilted)), 2),
        "vetoed_by_phase_tilt": int(np.sum(res1.pass_model_a & res1.model_c.veto_phase_tilt)),
    }

    # 2. Extreme blue B-type / C-type mimicry of solar cells / aluminum / aluminized MLI
    bc_idx = [nat_names.index(c) for c in ("B", "C", "Cb")]
    n2 = 900
    r2 = np.zeros((n2, 16))
    e2 = np.full((n2, 16), 0.02)
    f2 = np.zeros((n2, 16), dtype=int)
    t2 = np.full(n2, 20)
    for j, ci in enumerate(bc_idx):
        sl = slice(j * 300, (j + 1) * 300)
        # Extreme blue slopes down to -0.60 / um (Phaethon-like and beyond!)
        beta = rng.uniform(-0.60, 0.0, size=(300, 1))
        sim = nat_means[ci][None, :] * (1.0 + beta * dl_um[None, :]) + rng.normal(0.0, 0.02, size=(300, 16))
        sim = np.maximum(sim, 0.05)
        r2[sl] = sim / sim[:, 4:5]
    res2 = pipe.score_batch(r2, e2, f2, t2)
    # Find concrete counterexample threshold where extreme blue slope mimics BRDF_Aluminized_MLI
    betas_grid = np.linspace(0.0, -0.90, 19)
    r_grid = np.array([
        np.maximum(nat_means[nat_names.index("B")] * (1.0 + b * dl_um), 0.05) for b in betas_grid
    ])
    r_grid /= r_grid[:, 4:5]
    res_grid = pipe.score_batch(r_grid, np.full_like(r_grid, 0.02), np.zeros(r_grid.shape, int), np.full(len(betas_grid), 20))
    passing_betas = [round(float(betas_grid[i]), 2) for i in range(len(betas_grid)) if res_grid.pass_joint[i]]
    out["A2_blue_BC_mimicry_of_solar_Al_MLI"] = {
        "n": n2,
        "pass_a": int(np.sum(res2.pass_model_a)),
        "pass_b": int(np.sum(res2.pass_model_b)),
        "pass_joint": int(np.sum(res2.pass_joint)),
        "best_sc_among_pass_joint": [
            pipe.model_a.sc_names[int(i)] for i in res2.model_a.best_sc_idx[res2.pass_joint]
        ][:10],
        "counterexample_blue_slope_betas_passing_joint": passing_betas,
    }

    # 3. Gaia BP/RP red-end >900 nm systematic scatter
    n3 = 1000
    r3 = np.zeros((n3, 16))
    e3 = np.full((n3, 16), 0.02)
    f3 = np.zeros((n3, 16), dtype=int)
    t3 = np.full(n3, 20)
    cls_pick = rng.integers(0, len(nat_names), size=n3)
    for i in range(n3):
        sim = nat_means[cls_pick[i]].copy() + rng.normal(0.0, 0.02, size=16)
        # Inject systematic RP red-end scatter at 946, 990, 1034 nm
        sim[13] *= rng.uniform(0.85, 1.25)
        sim[14] *= rng.uniform(0.75, 1.50)
        sim[15] *= rng.uniform(0.60, 2.20)
        sim = np.maximum(sim, 0.05)
        r3[i] = sim / sim[4]
    res3 = pipe.score_batch(r3, e3, f3, t3)
    out["A3_gaia_red_edge_gt900nm_scatter"] = {
        "n": n3,
        "pass_a": int(np.sum(res3.pass_model_a)),
        "pass_b": int(np.sum(res3.pass_model_b)),
        "pass_joint": int(np.sum(res3.pass_joint)),
        "vetoed_by_edge_only": int(np.sum(res3.pass_model_a & res3.model_c.veto_edge_only)),
        "vetoed_by_single_band": int(np.sum(res3.pass_model_a & res3.model_c.veto_single_band)),
    }

    # 4. Bare metal (SS 301 / Ti) optical degeneracy with X-complex asteroids
    ss_idx = sc_names.index("SS_Austenitic_Centaur")
    ti_idx = sc_names.index("Ti_Johnson")
    r4 = np.vstack([sc_means[ss_idx], sc_means[ti_idx]])
    res4 = pipe.score_batch(r4, np.full((2, 16), 0.01), np.zeros((2, 16), int), np.array([30, 30]))
    out["A4_bare_metal_X_type_degeneracy"] = {
        "SS_301_best_nat": pipe.model_a.nat_names[int(res4.model_a.best_nat_idx[0])],
        "SS_301_delta_chi2_at_SNR100": round(float(res4.model_a.delta_chi2_full[0]), 2),
        "SS_301_pass_joint": bool(res4.pass_joint[0]),
        "Ti_best_nat": pipe.model_a.nat_names[int(res4.model_a.best_nat_idx[1])],
        "Ti_delta_chi2_at_SNR100": round(float(res4.model_a.delta_chi2_full[1]), 2),
        "Ti_pass_joint": bool(res4.pass_joint[1]),
    }

    # 5. Natural UV charge-transfer drop-off counterexample for white paint
    uv_grid = np.linspace(0.70, 0.10, 13)
    r5 = np.tile(nat_means[nat_names.index("C")], (len(uv_grid), 1))
    r5[:, 0] = uv_grid
    r5[:, 1] = 0.5 * (uv_grid + 1.0)
    e5 = np.full_like(r5, 0.015)
    e5[:, 0] = 0.01
    res5 = pipe.score_batch(r5, e5, np.zeros(r5.shape, int), np.full(len(uv_grid), 20))
    passing_uv = [round(float(uv_grid[i]), 2) for i in range(len(uv_grid)) if res5.pass_joint[i]]
    out["A5_natural_UV_dropoff_counterexample"] = {
        "r374_values_passing_white_paint_gate": passing_uv,
    }

    return out


if __name__ == "__main__":
    out_path = Path(__file__).resolve().parents[1] / "results" / "assumption_checks.json"
    res = run_assumption_checks()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))
