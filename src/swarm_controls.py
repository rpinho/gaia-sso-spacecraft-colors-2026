"""Pre-unblinding control swarm: >=2,000 synthetic spacecraft injections + >=2,000 natural/scrambled nulls.

Run BEFORE unblinding real Gaia DR3 SSO reflectance spectra.
Verifies:
1. Synthetic planted spacecraft-material injections (2,400 spectra across 12 lab templates
   at realistic Gaia DR3 SSO SNR, band-dependent errors, and missing/flagged bands).
2. Known artificial/rocket-body benchmarks (J002E3, 2020 SO, Centaur composite; 300 draws each).
3. Natural Bus-DeMeo asteroid nulls (2,400 spectra across all 24 classes, including extreme
   A/V/D-type and B/C-type realizations, phase reddening, and Gaia >900 nm RP red-edge scatter).
4. Wavelength-scrambled nulls (2,400 scrambled natural spectra).
5. Single-band glitch & red-edge artifact stress tests (1,000 corrupted natural spectra).
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from .pipeline import FrozenThresholds, SpacecraftSearchPipeline
from .templates import GAIA_WAVELENGTHS_NM, load_busdemeo_templates, load_spacecraft_templates


def _realistic_gaia_errors(rng: np.random.Generator, n: int, snr_range=(20.0, 80.0)) -> np.ndarray:
    """Simulate Gaia DR3 BP/RP band-dependent reflectance uncertainties (higher at UV & >950 nm)."""
    # Relative error profile matching Gaia DR3 SSO spectra (Galluccio+2023):
    # best in 550-850 nm, ~2.5x worse at 374 nm and 1034 nm
    band_rel = np.array([2.6, 1.7, 1.2, 1.05, 1.0, 1.0, 1.0, 1.0, 1.0, 1.05, 1.1, 1.15, 1.3, 1.6, 2.0, 2.8])
    base_snr = rng.uniform(snr_range[0], snr_range[1], size=(n, 1))
    return (1.0 / base_snr) * band_rel[None, :]


def _apply_missing_flags(rng: np.random.Generator, n: int, p_flag_edge: float = 0.08, p_flag_core: float = 0.015) -> np.ndarray:
    """Simulate realistic Gaia DR3 reflectance_spectrum_flag (0=good, 1/2=flagged)."""
    flags = np.zeros((n, 16), dtype=int)
    edge_idx = [0, 1, 14, 15]
    core_idx = list(range(2, 14))
    flags[:, edge_idx] = (rng.random((n, len(edge_idx))) < p_flag_edge).astype(int)
    flags[:, core_idx] = (rng.random((n, len(core_idx))) < p_flag_core).astype(int)
    flags[:, 4] = 0  # 550 nm normalization band always present
    return flags


def run_control_swarm(seed: int = 20261213, out_json: Path | None = None) -> dict:
    rng = np.random.default_rng(seed)
    pipe = SpacecraftSearchPipeline(FrozenThresholds())

    nat_names, nat_means, nat_stds = load_busdemeo_templates()
    sc_names, sc_fams, sc_means, benchmarks = load_spacecraft_templates()
    dl_um = (GAIA_WAVELENGTHS_NM - 550.0) / 1000.0

    results: dict = {"seed": seed, "thresholds": pipe.thresholds.__dict__}

    # --- 1. 2,400 Synthetic Spacecraft Material Injections (200 per template) ---
    n_per_sc = 200
    n_inj = len(sc_names) * n_per_sc
    inj_r = np.zeros((n_inj, 16))
    inj_e = _realistic_gaia_errors(rng, n_inj, snr_range=(22.0, 80.0))
    inj_f = _apply_missing_flags(rng, n_inj)
    inj_t = rng.integers(6, 40, size=n_inj)
    inj_labels = []
    for k, name in enumerate(sc_names):
        sl = slice(k * n_per_sc, (k + 1) * n_per_sc)
        # Mild physical weathering / illumination tilt (+/- 5%/um)
        beta = rng.normal(0.0, 0.04, size=(n_per_sc, 1))
        base = sc_means[k][None, :] * (1.0 + beta * dl_um[None, :])
        noisy = base + rng.normal(0.0, inj_e[sl])
        noisy = np.maximum(noisy, 0.01)
        inj_r[sl] = noisy / noisy[:, 4:5]
        inj_labels.extend([name] * n_per_sc)
    inj_labels = np.array(inj_labels)

    res_inj = pipe.score_batch(inj_r, inj_e, inj_f, inj_t)
    per_template = {}
    for k, name in enumerate(sc_names):
        m = inj_labels == name
        per_template[name] = {
            "family": sc_fams[k],
            "n": int(np.sum(m)),
            "pass_a": float(np.mean(res_inj.pass_model_a[m])),
            "pass_b": float(np.mean(res_inj.pass_model_b[m])),
            "pass_c": float(np.mean(res_inj.pass_model_c[m])),
            "pass_joint": float(np.mean(res_inj.pass_joint[m])),
            "median_delta_chi2": float(np.median(res_inj.model_a.delta_chi2_full[m])),
            "median_z_pca14": float(np.median(res_inj.model_b.z_pca_14[m])),
            "median_if14": float(np.median(res_inj.model_b.iforest_14[m])),
        }
    # Distinct non-degenerate spacecraft materials (excluding bare Ti & bare 301 SS which mimic X-types)
    distinct_sc = [
        "VDA_Kapton_25um", "Au_MLI_Foil", "BRDF_Aluminized_MLI",
        "USGS_TiO2_WhitePaint", "USGS_ZnO_WhitePaint",
        "BRDF_SolarCell_Bare", "BRDF_SolarCell_Cover", "BRDF_SolarCell_NewCover",
        "BRDF_Spacecraft_Aluminum",
    ]
    distinct_mask = np.isin(inj_labels, distinct_sc)
    results["injections"] = {
        "n_total": int(n_inj),
        "overall_recovery": float(np.mean(res_inj.pass_joint)),
        "distinct_materials_recovery": float(np.mean(res_inj.pass_joint[distinct_mask])),
        "per_template": per_template,
    }

    # --- 2. Known Artificial / Rocket-Body Benchmarks (300 draws each) ---
    bench_out = {}
    for bname, binfo in benchmarks.items():
        nb = 300
        be = _realistic_gaia_errors(rng, nb, snr_range=(25.0, 80.0))
        bf = _apply_missing_flags(rng, nb, p_flag_edge=0.05, p_flag_core=0.01)
        bt = rng.integers(8, 35, size=nb)
        br = binfo["reflectance"][None, :] + rng.normal(0.0, be)
        br = np.maximum(br, 0.01)
        br = br / br[:, 4:5]
        rb = pipe.score_batch(br, be, bf, bt)
        bench_out[bname] = {
            "expected_detectable_optical": binfo["expected_detectable_optical"],
            "n": nb,
            "pass_a": float(np.mean(rb.pass_model_a)),
            "pass_b": float(np.mean(rb.pass_model_b)),
            "pass_c": float(np.mean(rb.pass_model_c)),
            "pass_joint": float(np.mean(rb.pass_joint)),
            "median_delta_chi2": float(np.median(rb.model_a.delta_chi2_full)),
            "median_delta_chi2_core": float(np.median(rb.model_a.delta_chi2_core)),
            "median_z_pca14": float(np.median(rb.model_b.z_pca_14)),
            "median_if14": float(np.median(rb.model_b.iforest_14)),
        }
    results["known_artificial_benchmarks"] = bench_out

    # --- 3. 2,400 Natural Bus-DeMeo Null Controls (100 per class, with phase reddening & red-edge scatter) ---
    n_per_nat = 100
    n_nat = len(nat_names) * n_per_nat
    nat_r = np.zeros((n_nat, 16))
    nat_e = _realistic_gaia_errors(rng, n_nat, snr_range=(15.0, 80.0))
    nat_f = _apply_missing_flags(rng, n_nat)
    nat_t = rng.integers(5, 40, size=n_nat)
    nat_labels = []
    for k, cls_name in enumerate(nat_names):
        sl = slice(k * n_per_nat, (k + 1) * n_per_nat)
        beta = rng.normal(0.0, 0.12, size=(n_per_nat, 1))
        # Realistic intra-class smooth variation + measurement noise + Gaia >900 nm RP systematic scatter
        cls_var = rng.normal(0.0, 0.6, size=(n_per_nat, 1)) * nat_stds[k][None, :]
        base = nat_means[k][None, :] * (1.0 + beta * dl_um[None, :]) + cls_var
        rp_sys = np.zeros((n_per_nat, 16))
        rp_sys[:, 14] = rng.normal(0.0, 0.04, size=n_per_nat)
        rp_sys[:, 15] = rng.normal(0.0, 0.07, size=n_per_nat)
        noisy = np.maximum(base + rp_sys + rng.normal(0.0, nat_e[sl]), 0.05)
        nat_r[sl] = noisy / noisy[:, 4:5]
        nat_labels.extend([cls_name] * n_per_nat)
    nat_labels = np.array(nat_labels)

    res_nat = pipe.score_batch(nat_r, nat_e, nat_f, nat_t)
    results["natural_nulls"] = {
        "n_total": int(n_nat),
        "fpr_model_a": float(np.mean(res_nat.pass_model_a)),
        "fpr_model_b": float(np.mean(res_nat.pass_model_b)),
        "fpr_joint": float(np.mean(res_nat.pass_joint)),
        "n_fp_joint": int(np.sum(res_nat.pass_joint)),
        "extreme_AVD_fpr": float(np.mean(res_nat.pass_joint[np.isin(nat_labels, ["A", "V", "D"])])),
        "blue_BC_fpr": float(np.mean(res_nat.pass_joint[np.isin(nat_labels, ["B", "C", "Cb", "Cg", "Cgh", "Ch"])])),
    }

    # --- 4. 2,400 Wavelength-Scrambled Null Controls ---
    scr_r = nat_r.copy()
    scr_e = nat_e.copy()
    scr_f = nat_f.copy()
    for i in range(n_nat):
        perm = rng.permutation(16)
        scr_r[i] = scr_r[i, perm]
        scr_e[i] = scr_e[i, perm]
        scr_f[i] = scr_f[i, perm]
    res_scr = pipe.score_batch(scr_r, scr_e, scr_f, nat_t)
    results["scrambled_nulls"] = {
        "n_total": int(n_nat),
        "fpr_model_a": float(np.mean(res_scr.pass_model_a)),
        "fpr_model_b": float(np.mean(res_scr.pass_model_b)),
        "fpr_joint": float(np.mean(res_scr.pass_joint)),
        "n_fp_joint": int(np.sum(res_scr.pass_joint)),
    }

    # --- 5. 1,000 Corrupted-Artifact Stress Controls (single-band glitches + extreme >950 nm scatter) ---
    n_art = 1000
    art_r = nat_r[:n_art].copy()
    art_e = nat_e[:n_art].copy()
    art_f = nat_f[:n_art].copy()
    art_t = nat_t[:n_art].copy()
    # Half: inject 0.40 single-band spike; half: inject huge red-edge (>950 nm) jump
    for i in range(n_art // 2):
        b = int(rng.integers(0, 16))
        if b == 4:
            b = 0
        art_r[i, b] *= rng.choice([0.2, 2.0])
    for i in range(n_art // 2, n_art):
        art_r[i, 14] *= rng.uniform(1.3, 1.8)
        art_r[i, 15] *= rng.uniform(1.5, 2.5)
    res_art = pipe.score_batch(art_r, art_e, art_f, art_t)
    results["artifact_stress_nulls"] = {
        "n_total": int(n_art),
        "fpr_model_a": float(np.mean(res_art.pass_model_a)),
        "fpr_joint": float(np.mean(res_art.pass_joint)),
        "n_fp_joint": int(np.sum(res_art.pass_joint)),
    }

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        with open(out_json, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)
    return results


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "results" / "pre_unblind_controls.json"
    res = run_control_swarm(out_json=out)
    print(f"=== PRE-UNBLINDING CONTROL SWARM (saved to {out}) ===")
    print(f"Injections (N={res['injections']['n_total']}): distinct_recovery={res['injections']['distinct_materials_recovery']:.4f}, overall={res['injections']['overall_recovery']:.4f}")
    for k, v in res["injections"]["per_template"].items():
        print(f"  {k:26s} [{v['family']:11s}]: A={v['pass_a']:.3f} B={v['pass_b']:.3f} C={v['pass_c']:.3f} JOINT={v['pass_joint']:.3f} (med dChi2={v['median_delta_chi2']:6.1f}, zPCA={v['median_z_pca14']:.2f}, IF={v['median_if14']:.3f})")
    print("Known Artificial Benchmarks:")
    for k, v in res["known_artificial_benchmarks"].items():
        print(f"  {k:26s} (exp={str(v['expected_detectable_optical']):5s}): A={v['pass_a']:.3f} B={v['pass_b']:.3f} C={v['pass_c']:.3f} JOINT={v['pass_joint']:.3f} (med dChi2={v['median_delta_chi2']:6.1f}, core={v['median_delta_chi2_core']:5.1f})")
    print(f"Natural Nulls   (N={res['natural_nulls']['n_total']}): A_FPR={res['natural_nulls']['fpr_model_a']:.4f}, B_FPR={res['natural_nulls']['fpr_model_b']:.4f}, JOINT_FPR={res['natural_nulls']['fpr_joint']:.4f} (n_FP={res['natural_nulls']['n_fp_joint']}, AVD={res['natural_nulls']['extreme_AVD_fpr']:.4f}, BC={res['natural_nulls']['blue_BC_fpr']:.4f})")
    print(f"Scrambled Nulls (N={res['scrambled_nulls']['n_total']}): A_FPR={res['scrambled_nulls']['fpr_model_a']:.4f}, B_FPR={res['scrambled_nulls']['fpr_model_b']:.4f}, JOINT_FPR={res['scrambled_nulls']['fpr_joint']:.4f} (n_FP={res['scrambled_nulls']['n_fp_joint']})")
    print(f"Artifact Stress (N={res['artifact_stress_nulls']['n_total']}): A_FPR={res['artifact_stress_nulls']['fpr_model_a']:.4f}, JOINT_FPR={res['artifact_stress_nulls']['fpr_joint']:.4f} (n_FP={res['artifact_stress_nulls']['n_fp_joint']})")
