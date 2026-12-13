"""Model C: Quality, Flag, SNR, Red/UV-Edge Artifact, Phase-Tilt & Known-Object Veto."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .model_a_chi2_bic import ModelAResult
from .templates import CORE_IDX, UV_IDX


@dataclass
class ModelCResult:
    pass_all: np.ndarray                # (N,) bool
    veto_transits: np.ndarray           # (N,) bool
    veto_completeness: np.ndarray       # (N,) bool
    veto_low_snr: np.ndarray            # (N,) bool
    veto_single_band: np.ndarray        # (N,) bool
    veto_edge_only: np.ndarray          # (N,) bool
    veto_phase_tilt: np.ndarray         # (N,) bool
    median_core_snr: np.ndarray         # (N,) float


class ArtifactVetoModel:
    """Model C: Independent instrumental & physical artifact veto."""

    def __init__(
        self,
        min_transits: int = 5,
        min_valid_full: int = 12,
        min_valid_core: int = 10,
        min_median_core_snr: float = 15.0,
        max_single_band_frac: float = 0.60,
        min_core_delta_chi2: float = 15.0,
        min_core_frac: float = 0.35,
        min_tilted_delta_chi2: float = 15.0,
        white_paint_uv_min_snr: float = 10.0,
        white_paint_max_core_chi2_nu: float = 2.0,
    ):
        self.min_transits = int(min_transits)
        self.min_valid_full = int(min_valid_full)
        self.min_valid_core = int(min_valid_core)
        self.min_median_core_snr = float(min_median_core_snr)
        self.max_single_band_frac = float(max_single_band_frac)
        self.min_core_delta_chi2 = float(min_core_delta_chi2)
        self.min_core_frac = float(min_core_frac)
        self.min_tilted_delta_chi2 = float(min_tilted_delta_chi2)
        self.white_paint_uv_min_snr = float(white_paint_uv_min_snr)
        self.white_paint_max_core_chi2_nu = float(white_paint_max_core_chi2_nu)

    def evaluate_batch(
        self,
        refl: np.ndarray,
        err: np.ndarray,
        flags: np.ndarray,
        num_of_spectra: np.ndarray,
        model_a: ModelAResult,
        sc_families: list[str],
    ) -> ModelCResult:
        refl = np.asarray(refl, dtype=float)
        err = np.asarray(err, dtype=float)
        flags = np.asarray(flags, dtype=int)
        num_of_spectra = np.asarray(num_of_spectra, dtype=int)
        if refl.ndim == 1:
            refl = refl[None, :]
            err = err[None, :]
            flags = flags[None, :]
            num_of_spectra = num_of_spectra[None]

        good = (flags == 0) & np.isfinite(refl) & np.isfinite(err) & (err > 0) & (refl > 0)
        n_good_full = np.sum(good, axis=1)
        n_good_core = np.sum(good[:, CORE_IDX], axis=1)

        snr = np.where(good, refl / np.maximum(err, 1e-12), np.nan)
        with np.errstate(all="ignore"):
            med_core_snr = np.nanmedian(snr[:, CORE_IDX], axis=1)
        med_core_snr = np.where(np.isfinite(med_core_snr), med_core_snr, 0.0)

        veto_transits = num_of_spectra < self.min_transits
        veto_completeness = (n_good_full < self.min_valid_full) | (n_good_core < self.min_valid_core)
        veto_low_snr = med_core_snr < self.min_median_core_snr
        # Edge-only veto: distinguish white-paint (UV bandgap diagnostic) from other families
        fam_arr = np.array([sc_families[i] for i in model_a.best_sc_idx])
        is_white_paint = fam_arr == "white_paint"

        # Single-band glitch veto: for white-paint, the 374 nm UV bandgap cliff is physically expected
        # when 418 nm also shows the bandgap edge (R_418/R_550 < 0.88) and both UV bands are clean;
        # for all other families, no single band may drive >60% of delta_chi2.
        r418_norm = np.where(
            good[:, UV_IDX[1]] & good[:, 4] & (refl[:, 4] > 0.1),
            refl[:, UV_IDX[1]] / np.maximum(refl[:, 4], 1e-6),
            1.0,
        )
        veto_single_band = np.where(
            is_white_paint & (r418_norm < 0.88),
            False,
            model_a.max_single_band_frac > self.max_single_band_frac,
        )

        # Non-white-paint must have genuine core (462..946 nm) support
        # (If core delta_chi2 >= 40, do not veto even if full delta_chi2 is huge from UV/blue cut-on)
        edge_veto_non_wp = (model_a.delta_chi2_core < self.min_core_delta_chi2) | (
            (model_a.delta_chi2_core < 40.0)
            & (model_a.delta_chi2_core < self.min_core_frac * np.maximum(model_a.delta_chi2_full, 0.0))
        )
        # White-paint must have clean UV bands (both 374 & 418 nm flag==0), a significant
        # UV absorption trough (1 - R_374)/err_374 >= 6.0, R_418 < 0.88, AND flat core
        uv_both_good = good[:, UV_IDX[0]] & good[:, UV_IDX[1]]
        r374_norm = np.where(
            good[:, UV_IDX[0]] & good[:, 4] & (refl[:, 4] > 0.1),
            refl[:, UV_IDX[0]] / np.maximum(refl[:, 4], 1e-6),
            1.0,
        )
        e374_norm = np.where(
            good[:, UV_IDX[0]] & good[:, 4] & (refl[:, 4] > 0.1),
            err[:, UV_IDX[0]] / np.maximum(refl[:, 4], 1e-6),
            1.0,
        )
        trough_snr_374 = (1.0 - r374_norm) / np.maximum(e374_norm, 1e-6)
        uv_snr_ok = (trough_snr_374 >= 6.0) & (
            np.nan_to_num(snr[:, UV_IDX[1]], nan=0.0) >= self.white_paint_uv_min_snr
        )
        edge_veto_wp = (
            (~uv_both_good)
            | (~uv_snr_ok)
            | (r418_norm >= 0.88)
            | (model_a.chi2_nu_sc_core > self.white_paint_max_core_chi2_nu)
        )
        veto_edge_only = np.where(is_white_paint, edge_veto_wp, edge_veto_non_wp)

        # Phase-reddening / linear-slope mimicry veto
        veto_phase_tilt = model_a.delta_chi2_tilted < self.min_tilted_delta_chi2

        pass_all = ~(
            veto_transits
            | veto_completeness
            | veto_low_snr
            | veto_single_band
            | veto_edge_only
            | veto_phase_tilt
        )

        return ModelCResult(
            pass_all=pass_all,
            veto_transits=veto_transits,
            veto_completeness=veto_completeness,
            veto_low_snr=veto_low_snr,
            veto_single_band=veto_single_band,
            veto_edge_only=veto_edge_only,
            veto_phase_tilt=veto_phase_tilt,
            median_core_snr=med_core_snr,
        )
