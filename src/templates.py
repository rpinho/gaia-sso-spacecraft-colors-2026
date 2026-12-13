"""Load frozen Bus-DeMeo and spacecraft reflectance templates."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

GAIA_WAVELENGTHS_NM = np.array(
    [374, 418, 462, 506, 550, 594, 638, 682, 726, 770, 814, 858, 902, 946, 990, 1034],
    dtype=float,
)
NORM_IDX = 4  # 550 nm
FULL_IDX = np.arange(16)
OVERLAP_IDX = np.arange(2, 16)  # 462..1034 nm (14 bands overlapping Bus-DeMeo)
CORE_IDX = np.arange(2, 14)     # 462..946 nm (12 bands immune to UV & >950 nm RP scatter)
UV_IDX = np.array([0, 1])       # 374, 418 nm
RED_EDGE_IDX = np.array([14, 15])  # 990, 1034 nm

DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "templates"


def load_busdemeo_templates(path: Path | None = None):
    p = path or (DATA_DIR / "busdemeo_templates.json")
    with open(p, "r", encoding="utf-8") as f:
        d = json.load(f)
    names = sorted(d["classes"].keys())
    means = np.array([d["classes"][k]["reflectance"] for k in names], dtype=float)
    stds = np.array([d["classes"][k]["stddev"] for k in names], dtype=float)
    return names, means, stds


def load_spacecraft_templates(path: Path | None = None):
    p = path or (DATA_DIR / "spacecraft_templates.json")
    with open(p, "r", encoding="utf-8") as f:
        d = json.load(f)
    names = sorted(d["templates"].keys())
    means = np.array([d["templates"][k]["reflectance"] for k in names], dtype=float)
    families = [d["templates"][k]["family"] for k in names]
    benchmarks = {
        k: {
            "reflectance": np.array(v["reflectance"], dtype=float),
            "description": v["description"],
            "expected_detectable_optical": bool(v["expected_detectable_optical"]),
        }
        for k, v in d["known_artificial_benchmarks"].items()
    }
    return names, families, means, benchmarks
