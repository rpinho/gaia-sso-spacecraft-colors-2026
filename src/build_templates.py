"""Build frozen 16-band Gaia DR3 reflectance templates from public datasets.

Sources:
1. Natural asteroids (24 Bus-DeMeo classes):
   NASA PDS EAR-A-VARGBDET-5-BUSDEMEOTAX-V1.0 (meanspectra.tab, DeMeo+2009).
2. Spacecraft materials (12 lab-measured templates + 3 known artificial benchmarks):
   - USGS Spectral Library Version 7 (splib07a, Kokaly+2017): TiO2 white paint,
     ZnO white paint (Z-93/S13GLO pigment), brushed aluminum.
   - Space Materials Spectral BRDF Database (Goncalves+2026, Zenodo 10.5281/zenodo.22766264):
     Aluminized MLI, Bare Solar Cell, Solar Cell + Cover Glass, Solar Cell + New Cover Glass,
     Spacecraft Aluminum.
   - RefractiveIndex.info CC0 optical constants:
     1-mil VDA-Kapton HN (French+2009 + Arakawa+1981 on Al Rakic+1998),
     Gold MLI foil (Johnson & Christy 1974),
     Titanium (Johnson & Christy 1974),
     Austenitic Stainless Steel 301/304 (Karlsson+1982, Centaur-D / 2020 SO).
"""

from __future__ import annotations

import glob
import json
import os
from pathlib import Path
import numpy as np

GAIA_WAVELENGTHS_NM = np.array(
    [374, 418, 462, 506, 550, 594, 638, 682, 726, 770, 814, 858, 902, 946, 990, 1034],
    dtype=float,
)
NORM_IDX = 4  # 550 nm (Gaia DR3 SSO reflectance normalization convention)

BUSDEMEO_CLASSES = [
    "A", "B", "C", "Cb", "Cg", "Cgh", "Ch", "D",
    "K", "L", "O", "Q", "R", "S", "Sa", "Sq",
    "Sr", "Sv", "T", "V", "X", "Xc", "Xe", "Xk",
]


def parse_yml_nk(path: Path):
    """Parse refractiveindex.info YAML file (tabulated nk, or separate n and k)."""
    wn, ns, wk, ks = [], [], [], []
    mode = None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if "type: tabulated nk" in line:
                mode = "nk_wait"
                continue
            if "type: tabulated n" in line:
                mode = "n_wait"
                continue
            if "type: tabulated k" in line:
                mode = "k_wait"
                continue
            if mode and mode.endswith("_wait") and "data: |" in line:
                mode = mode.split("_")[0]
                continue
            if mode in ("nk", "n", "k"):
                s = line.strip()
                if not s or s.startswith("-") or s.startswith("SPECS") or ":" in s:
                    mode = None
                    continue
                parts = s.split()
                try:
                    w = float(parts[0]) * 1000.0  # um -> nm
                    if mode == "nk" and len(parts) >= 3:
                        wn.append(w)
                        ns.append(float(parts[1]))
                        wk.append(w)
                        ks.append(float(parts[2]))
                    elif mode == "n" and len(parts) >= 2:
                        wn.append(w)
                        ns.append(float(parts[1]))
                    elif mode == "k" and len(parts) >= 2:
                        wk.append(w)
                        ks.append(float(parts[1]))
                except ValueError:
                    pass
    return np.array(wn), np.array(ns), np.array(wk), np.array(ks)


def fresnel_normal_reflectance(n: np.ndarray, k: np.ndarray) -> np.ndarray:
    return ((n - 1.0) ** 2 + k ** 2) / ((n + 1.0) ** 2 + k ** 2)


def build_busdemeo_templates(meanspectra_tab: Path) -> dict:
    """Parse Bus-DeMeo meanspectra.tab and resample onto Gaia DR3 16 bands."""
    raw = np.loadtxt(meanspectra_tab)
    wl_nm = raw[:, 0] * 1000.0  # 450..2450 nm

    # Compute median per-wavelength class stddev across classes with valid stddev (>0)
    all_stds = []
    for idx in range(len(BUSDEMEO_CLASSES)):
        std_col = raw[:, 1 + 2 * idx + 1]
        if np.all(std_col >= 0):
            all_stds.append(std_col)
    median_std_curve = np.median(np.vstack(all_stds), axis=0)

    templates = {}
    for idx, cls_name in enumerate(BUSDEMEO_CLASSES):
        mean_col = raw[:, 1 + 2 * idx]
        std_col = raw[:, 1 + 2 * idx + 1].copy()
        # Single-object archetypes (Cg, O, R) have -0.999 sentinel in PDS table
        bad = std_col < 0
        std_col[bad] = median_std_curve[bad]
        # Floor stddev at 0.015 (minimum intra-class diversity + calibration)
        std_col = np.maximum(std_col, 0.015)

        # Interpolate on overlapping bands (>=450 nm) and linearly extrapolate 374, 418 nm
        r_gaia = np.interp(GAIA_WAVELENGTHS_NM, wl_nm, mean_col)
        s_gaia = np.interp(GAIA_WAVELENGTHS_NM, wl_nm, std_col)

        # Linear extrapolation for 374 nm and 418 nm using 450-500 nm slope, with inflated UV sigma
        slope_blue = (mean_col[1] - mean_col[0]) / (wl_nm[1] - wl_nm[0])
        for b_idx in (0, 1):
            r_extrap = mean_col[0] + slope_blue * (GAIA_WAVELENGTHS_NM[b_idx] - wl_nm[0])
            r_gaia[b_idx] = max(0.35, float(r_extrap))
        s_gaia[0] = max(float(s_gaia[0]), 0.15)  # 374 nm UV uncertainty
        s_gaia[1] = max(float(s_gaia[1]), 0.08)  # 418 nm blue uncertainty

        # Normalize at 550 nm
        scale = r_gaia[NORM_IDX]
        r_gaia = r_gaia / scale
        s_gaia = s_gaia / scale

        templates[cls_name] = {
            "reflectance": [round(float(x), 5) for x in r_gaia],
            "stddev": [round(float(x), 5) for x in s_gaia],
            "source": "NASA PDS EAR-A-VARGBDET-5-BUSDEMEOTAX-V1.0 (DeMeo+2009)",
        }

    return {
        "wavelengths_nm": GAIA_WAVELENGTHS_NM.tolist(),
        "norm_wavelength_nm": float(GAIA_WAVELENGTHS_NM[NORM_IDX]),
        "classes": templates,
    }


def _boxcar_resample(wl: np.ndarray, refl: np.ndarray, half_width: float = 22.0) -> np.ndarray:
    out = np.full(len(GAIA_WAVELENGTHS_NM), np.nan, dtype=float)
    valid = np.isfinite(refl) & (refl > -1e10)
    for i, gw in enumerate(GAIA_WAVELENGTHS_NM):
        m = valid & (np.abs(wl - gw) <= half_width)
        if np.any(m):
            out[i] = float(np.median(refl[m]))
    return out


def build_spacecraft_templates(raw_templates_dir: Path) -> dict:
    """Build 12 laboratory spacecraft material templates + 3 known artificial benchmarks."""
    templates = {}

    # 1. USGS splib07a
    usgs_dir = raw_templates_dir / "ASCIIdata_splib07a"
    wl_usgs = np.loadtxt(
        usgs_dir / "splib07a_Wavelengths_ASD_0.35-2.5_microns_2151_ch.txt",
        skiprows=1,
    ) * 1000.0
    usgs_map = {
        "USGS_TiO2_WhitePaint": (
            "white_paint",
            "ChapterA_ArtificialMaterials/splib07a_Titanium_dioxide_GDS798_TiO2_ASDFRa_AREF.txt",
            "USGS splib07a TiO2 (Apollo S-IVB / J002E3 white thermal paint pigment)",
        ),
        "USGS_ZnO_WhitePaint": (
            "white_paint",
            "ChapterA_ArtificialMaterials/splib07a_Zinc_oxide_GDS807_(ZnO)_ASDFRa_AREF.txt",
            "USGS splib07a ZnO (Z-93 / S13GLO spacecraft white thermal paint pigment)",
        ),
        "USGS_Aluminum_Brushed": (
            "metal",
            "ChapterA_ArtificialMaterials/splib07a_Aluminum_brushed_293K_ASDFRa_AREF.txt",
            "USGS splib07a brushed aluminum 293K",
        ),
    }
    for name, (family, relpath, desc) in usgs_map.items():
        r = np.loadtxt(usgs_dir / relpath, skiprows=1)
        b = _boxcar_resample(wl_usgs, r)
        b = b / b[NORM_IDX]
        templates[name] = {
            "family": family,
            "reflectance": [round(float(x), 5) for x in b],
            "source": desc,
        }

    # 2. BRDF_CAD_Spectrometer (Goncalves+2026)
    brdf_dir = raw_templates_dir / "BRDF_CAD_Spectrometer" / "Spectral_Measurements"
    flat = np.loadtxt(brdf_dir / "White" / "Incidente_45" / "Observer_60.SSM", skiprows=2)
    wl_flat = flat[:, 0]
    val_flat = flat[:, 1] - np.mean(flat[:100, 1])

    brdf_map = {
        "BRDF_Aluminized_MLI": ("mli_kapton", "MLI", "Goncalves+2026 lab BRDF MLI (aluminized Mylar)"),
        "BRDF_SolarCell_Bare": ("solar_cell", "SolarCell", "Goncalves+2026 lab BRDF bare solar cell"),
        "BRDF_SolarCell_Cover": ("solar_cell", "SolarCell_Cover", "Goncalves+2026 lab BRDF solar cell + cover glass"),
        "BRDF_SolarCell_NewCover": ("solar_cell", "SolarCell_NewCover", "Goncalves+2026 lab BRDF solar cell + new cover glass"),
        "BRDF_Spacecraft_Aluminum": ("metal", "Aluminio", "Goncalves+2026 lab BRDF spacecraft aluminum"),
    }
    for name, (family, subdir, desc) in brdf_map.items():
        files = sorted(glob.glob(str(brdf_dir / subdir / "Incidente_45" / "Observer_*.SSM")))
        if not files:
            files = sorted(glob.glob(str(brdf_dir / subdir / "Incidente_*" / "Observer_*.SSM")))
        curves = []
        for fp in files:
            d = np.loadtxt(fp, skiprows=2)
            w, v = d[:, 0], d[:, 1]
            v = v - np.mean(v[:100])
            if len(w) != len(wl_flat):
                v = np.interp(wl_flat, w, v)
            m550 = (wl_flat >= 528) & (wl_flat <= 572)
            if np.median(v[m550]) < 200 or np.max(v) > 60000:
                continue
            bvals = []
            for gw in GAIA_WAVELENGTHS_NM:
                m = np.abs(wl_flat - gw) <= 22.0
                f_med = np.median(val_flat[m])
                v_med = np.median(v[m])
                bvals.append(v_med / f_med if f_med > 20 else np.nan)
            bvals = np.array(bvals)
            if np.isfinite(bvals[NORM_IDX]) and bvals[NORM_IDX] > 0:
                curves.append(bvals / bvals[NORM_IDX])
        med = np.nanmedian(curves, axis=0)
        # Lamp flux at 374 nm is ~20 counts (noise floor); extrapolate 374 nm from 418-462 nm
        if not np.isfinite(med[0]):
            med[0] = max(0.05, float(med[1] - (med[2] - med[1])))
        templates[name] = {
            "family": family,
            "reflectance": [round(float(x), 5) for x in med],
            "source": f"{desc} (n={len(curves)} geometries)",
        }

    # 3. RefractiveIndex.info CC0 optical constants (first-principles Fresnel / two-pass VDA)
    oc_dir = raw_templates_dir / "optical_constants"
    wn_al, n_al, wk_al, k_al = parse_yml_nk(oc_dir / "Al_Rakic.yml")
    R_al_g = fresnel_normal_reflectance(
        np.interp(GAIA_WAVELENGTHS_NM, wn_al, n_al),
        np.interp(GAIA_WAVELENGTHS_NM, wk_al, k_al),
    )

    # Combined Kapton HN optical constants: Arakawa+1981 (<480 nm) + French+2009 (>=480 nm)
    wn_kf, n_kf, wk_kf, k_kf = parse_yml_nk(oc_dir / "Kapton_French.yml")
    wn_ka, n_ka, wk_ka, k_ka = parse_yml_nk(oc_dir / "Kapton_Arakawa.yml")
    n_k = np.interp(GAIA_WAVELENGTHS_NM, wn_kf, n_kf)
    wk_comb = np.concatenate([wk_ka[wk_ka < 480.0], wk_kf[wk_kf >= 480.0]])
    k_comb = np.concatenate([k_ka[wk_ka < 480.0], k_kf[wk_kf >= 480.0]])
    order = np.argsort(wk_comb)
    k_k = np.interp(GAIA_WAVELENGTHS_NM, wk_comb[order], k_comb[order])
    R_front = fresnel_normal_reflectance(n_k, k_k)
    alpha = 4.0 * np.pi * k_k / (GAIA_WAVELENGTHS_NM * 1e-3)  # um^-1
    R_vda_kapton = R_front + ((1.0 - R_front) ** 2) * R_al_g * np.exp(-2.0 * alpha * 25.4)
    R_vda_kapton /= R_vda_kapton[NORM_IDX]
    templates["VDA_Kapton_25um"] = {
        "family": "mli_kapton",
        "reflectance": [round(float(x), 5) for x in R_vda_kapton],
        "source": "1-mil (25.4 um) VDA-Kapton HN: French+2009 + Arakawa+1981 on Al Rakic+1998",
    }

    metal_map = {
        "Au_MLI_Foil": ("mli_kapton", "Au_Johnson.yml", "Gold thermal foil (Johnson & Christy 1974)"),
        "Ti_Johnson": ("metal", "Ti_Johnson.yml", "Titanium (Johnson & Christy 1974)"),
        "SS_Austenitic_Centaur": (
            "metal",
            "SS_Karlsson_austenitic.yml",
            "Austenitic 301/304 stainless steel (Karlsson+1982, Centaur-D / 2020 SO)",
        ),
    }
    for name, (family, fname, desc) in metal_map.items():
        wn, n, wk, k = parse_yml_nk(oc_dir / fname)
        R = fresnel_normal_reflectance(
            np.interp(GAIA_WAVELENGTHS_NM, wn, n),
            np.interp(GAIA_WAVELENGTHS_NM, wk, k),
        )
        R /= R[NORM_IDX]
        templates[name] = {
            "family": family,
            "reflectance": [round(float(x), 5) for x in R],
            "source": desc,
        }

    # 4. Known Artificial / Rocket-Body Validation Benchmarks (3 published archetypes)
    def mix(components: list[tuple[str, float]]) -> list[float]:
        arr = np.zeros(len(GAIA_WAVELENGTHS_NM), dtype=float)
        for tname, weight in components:
            arr += weight * np.array(templates[tname]["reflectance"])
        arr /= arr[NORM_IDX]
        return [round(float(x), 5) for x in arr]

    benchmarks = {
        "J002E3_Apollo12_SIVB": {
            "reflectance": mix([("USGS_TiO2_WhitePaint", 0.80), ("BRDF_Spacecraft_Aluminum", 0.20)]),
            "description": "Apollo 12 S-IVB upper stage (Jorgensen+2003: TiO2 white paint + Al)",
            "expected_detectable_optical": True,
        },
        "2020_SO_CentaurD": {
            "reflectance": mix([("SS_Austenitic_Centaur", 0.85), ("VDA_Kapton_25um", 0.15)]),
            "description": "Surveyor 2 Centaur-D rocket body (Battle+2024: 301 stainless steel + minor MLI)",
            "expected_detectable_optical": False,  # Test honestly: bare SS resembles X-type in optical
        },
        "Centaur_Probe_Composite": {
            "reflectance": mix([
                ("VDA_Kapton_25um", 0.45),
                ("BRDF_SolarCell_NewCover", 0.35),
                ("USGS_TiO2_WhitePaint", 0.20),
            ]),
            "description": "Typical upper-stage/spacecraft bus (VDA-Kapton MLI + solar array + TiO2 paint)",
            "expected_detectable_optical": True,
        },
    }

    return {
        "wavelengths_nm": GAIA_WAVELENGTHS_NM.tolist(),
        "norm_wavelength_nm": float(GAIA_WAVELENGTHS_NM[NORM_IDX]),
        "templates": templates,
        "known_artificial_benchmarks": benchmarks,
    }


def main():
    repo_root = Path(__file__).resolve().parents[1]
    raw_dir = Path(
        os.environ.get(
            "RAW_TEMPLATES_DIR",
            str(Path.home() / "dev/agy_swarm_m4_1213/alien_sso_spacecraft_colors/raw_templates"),
        )
    )
    out_dir = repo_root / "data" / "templates"
    out_dir.mkdir(parents=True, exist_ok=True)

    busdemeo = build_busdemeo_templates(out_dir / "busdemeo_meanspectra.tab")
    with open(out_dir / "busdemeo_templates.json", "w", encoding="utf-8") as f:
        json.dump(busdemeo, f, indent=2)

    spacecraft = build_spacecraft_templates(raw_dir)
    with open(out_dir / "spacecraft_templates.json", "w", encoding="utf-8") as f:
        json.dump(spacecraft, f, indent=2)

    print(f"Wrote {len(busdemeo['classes'])} Bus-DeMeo classes -> {out_dir / 'busdemeo_templates.json'}")
    print(f"Wrote {len(spacecraft['templates'])} spacecraft templates + {len(spacecraft['known_artificial_benchmarks'])} benchmarks -> {out_dir / 'spacecraft_templates.json'}")
    for name, info in spacecraft["templates"].items():
        r = info["reflectance"]
        print(f"  {name:26s} [{info['family']:11s}]: " + " ".join(f"{v:5.2f}" for v in r))
    print("Benchmarks:")
    for name, info in spacecraft["known_artificial_benchmarks"].items():
        r = info["reflectance"]
        print(f"  {name:26s}: " + " ".join(f"{v:5.2f}" for v in r))


if __name__ == "__main__":
    main()
