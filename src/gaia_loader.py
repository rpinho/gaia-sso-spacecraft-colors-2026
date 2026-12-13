"""Loader for ESA Gaia DR3 sso_reflectance_spectrum and sso_source CSV.gz files.

Parses the 20 bulk ECSV gzipped shards (SsoReflectanceSpectrum_00..19.csv.gz) into
contiguous NumPy arrays of shape (N_sso, 16) for fast vectorized scoring.
"""

from __future__ import annotations

import csv
import gzip
from pathlib import Path
import numpy as np

from .templates import GAIA_WAVELENGTHS_NM

WL_TO_IDX = {int(round(w)): i for i, w in enumerate(GAIA_WAVELENGTHS_NM)}


def _is_null(s: str) -> bool:
    return (not s) or (s.lower() in ("null", "nan", "none"))


def load_gaia_sso_spectra(data_dir: Path) -> dict[str, np.ndarray]:
    """Load all SsoReflectanceSpectrum_*.csv.gz shards in sorted order.

    Returns dict with:
      source_id: (N,) int64
      number_mp: (N,) int64 (-1 if unnumbered)
      denomination: (N,) str array
      num_of_spectra: (N,) int32
      refl: (N, 16) float64
      err: (N, 16) float64
      flags: (N, 16) int8
    """
    shards = sorted(data_dir.glob("SsoReflectanceSpectrum_*.csv.gz"))
    if not shards:
        raise FileNotFoundError(f"No SsoReflectanceSpectrum_*.csv.gz files in {data_dir}")

    # Accumulate per source_id (each SSO has up to 16 consecutive rows in a shard)
    source_ids: list[int] = []
    number_mps: list[int] = []
    denoms: list[str] = []
    n_specs: list[int] = []
    refls: list[np.ndarray] = []
    errs: list[np.ndarray] = []
    flags_list: list[np.ndarray] = []

    cur_sid: int | None = None
    cur_r = np.full(16, np.nan, dtype=np.float64)
    cur_e = np.full(16, np.nan, dtype=np.float64)
    cur_f = np.full(16, 2, dtype=np.int8)
    cur_nmp = -1
    cur_den = ""
    cur_nspec = 0

    def flush():
        if cur_sid is not None:
            source_ids.append(cur_sid)
            number_mps.append(cur_nmp)
            denoms.append(cur_den)
            n_specs.append(cur_nspec)
            refls.append(cur_r.copy())
            errs.append(cur_e.copy())
            flags_list.append(cur_f.copy())

    for shard in shards:
        with gzip.open(shard, "rt", encoding="utf-8") as fh:
            # Skip ECSV comment header lines
            header_line = None
            for line in fh:
                if not line.startswith("#"):
                    header_line = line.strip()
                    break
            if header_line is None:
                continue
            cols = header_line.split(",")
            idx_sid = cols.index("source_id")
            idx_nmp = cols.index("number_mp")
            idx_den = cols.index("denomination")
            idx_nspec = cols.index("num_of_spectra")
            idx_r = cols.index("reflectance_spectrum")
            idx_e = cols.index("reflectance_spectrum_err")
            idx_wl = cols.index("wavelength")
            idx_fl = cols.index("reflectance_spectrum_flag")

            reader = csv.reader(fh)
            for row in reader:
                if not row:
                    continue
                sid = int(row[idx_sid])
                if sid != cur_sid:
                    flush()
                    cur_sid = sid
                    cur_nmp = -1 if _is_null(row[idx_nmp]) else int(row[idx_nmp])
                    cur_den = "" if _is_null(row[idx_den]) else row[idx_den].strip()
                    cur_nspec = 0 if _is_null(row[idx_nspec]) else int(row[idx_nspec])
                    cur_r.fill(np.nan)
                    cur_e.fill(np.nan)
                    cur_f.fill(2)

                wl_nm = int(round(float(row[idx_wl])))
                b = WL_TO_IDX.get(wl_nm)
                if b is None:
                    continue
                r_str = row[idx_r]
                e_str = row[idx_e]
                f_str = row[idx_fl]
                cur_r[b] = np.nan if _is_null(r_str) else float(r_str)
                cur_e[b] = np.nan if _is_null(e_str) else float(e_str)
                cur_f[b] = 2 if _is_null(f_str) else int(f_str)

    flush()

    return {
        "source_id": np.array(source_ids, dtype=np.int64),
        "number_mp": np.array(number_mps, dtype=np.int64),
        "denomination": np.array(denoms, dtype=object),
        "num_of_spectra": np.array(n_specs, dtype=np.int32),
        "refl": np.vstack(refls),
        "err": np.vstack(errs),
        "flags": np.vstack(flags_list),
    }
