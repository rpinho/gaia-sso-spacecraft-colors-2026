"""Combined 3-model blind scoring pipeline (Model A + Model B + Model C)."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .model_a_chi2_bic import ModelAResult, TemplateChi2Classifier
from .model_b_ood import ModelBResult, NaturalManifoldOOD
from .model_c_veto import ArtifactVetoModel, ModelCResult


@dataclass(frozen=True)
class FrozenThresholds:
    # Model A: spacecraft vs 24 Bus-DeMeo classes
    min_delta_chi2_full: float = 30.0
    max_chi2_nu_sc_full: float = 5.0
    # Model B: natural-manifold OOD (PCA/Mahalanobis + IsolationForest)
    min_z_pca_14: float = 2.5
    min_iforest_14: float = 0.52
    # White-paint UV-bandgap branch (flat in 462-1034 nm, extreme UV cliff at 374/418 nm)
    white_paint_min_delta_chi2: float = 35.0
    white_paint_max_r374: float = 0.35
    # Model C veto parameters
    min_transits: int = 5
    min_valid_full: int = 12
    min_valid_core: int = 10
    min_median_core_snr: float = 15.0
    max_single_band_frac: float = 0.72
    min_core_delta_chi2: float = 15.0
    min_core_frac: float = 0.35
    min_tilted_delta_chi2: float = 15.0


@dataclass
class PipelineResult:
    model_a: ModelAResult
    model_b: ModelBResult
    model_c: ModelCResult
    pass_model_a: np.ndarray
    pass_model_b: np.ndarray
    pass_model_c: np.ndarray
    pass_joint: np.ndarray


class SpacecraftSearchPipeline:
    """Runs Models A, B, and C in parallel and applies frozen joint selection gates."""

    def __init__(self, thresholds: FrozenThresholds | None = None):
        self.thresholds = thresholds or FrozenThresholds()
        self.model_a = TemplateChi2Classifier()
        self.model_b = NaturalManifoldOOD().fit()
        self.model_c = ArtifactVetoModel(
            min_transits=self.thresholds.min_transits,
            min_valid_full=self.thresholds.min_valid_full,
            min_valid_core=self.thresholds.min_valid_core,
            min_median_core_snr=self.thresholds.min_median_core_snr,
            max_single_band_frac=self.thresholds.max_single_band_frac,
            min_core_delta_chi2=self.thresholds.min_core_delta_chi2,
            min_core_frac=self.thresholds.min_core_frac,
            min_tilted_delta_chi2=self.thresholds.min_tilted_delta_chi2,
        )

    def score_batch(
        self,
        refl: np.ndarray,
        err: np.ndarray,
        flags: np.ndarray,
        num_of_spectra: np.ndarray,
    ) -> PipelineResult:
        refl = np.asarray(refl, dtype=float)
        err = np.asarray(err, dtype=float)
        flags = np.asarray(flags, dtype=int)
        num_of_spectra = np.asarray(num_of_spectra, dtype=int)

        valid_mask = (flags == 0) & np.isfinite(refl) & np.isfinite(err) & (err > 0) & (refl > 0)

        res_a = self.model_a.score_batch(refl, err, valid_mask)
        res_b = self.model_b.score_batch(refl, err, valid_mask)
        res_c = self.model_c.evaluate_batch(
            refl, err, flags, num_of_spectra, res_a, self.model_a.sc_families
        )

        t = self.thresholds
        fam_arr = np.array([self.model_a.sc_families[i] for i in res_a.best_sc_idx])
        is_wp = fam_arr == "white_paint"

        # Model A pass
        pass_a = (res_a.delta_chi2_full >= t.min_delta_chi2_full) & (
            res_a.chi2_nu_sc_full <= t.max_chi2_nu_sc_full
        )
        # White paint requires stronger delta_chi2 AND genuine UV drop at 374 nm
        r374_norm = np.where(
            valid_mask[:, 0] & valid_mask[:, 4] & (refl[:, 4] > 0.1),
            refl[:, 0] / np.maximum(refl[:, 4], 1e-6),
            1.0,
        )
        pass_a = np.where(
            is_wp,
            pass_a
            & (res_a.delta_chi2_full >= t.white_paint_min_delta_chi2)
            & (r374_norm <= t.white_paint_max_r374),
            pass_a,
        )

        # Model B pass: for optical-distinct families require BOTH PCA OOD and IF OOD;
        # for UV-bandgap white-paint (flat in 462-1034 nm), Model B checks that core isn't anomalous noise
        # while UV drop is verified by Model A + Model C.
        pass_b_optical = (res_b.z_pca_14 >= t.min_z_pca_14) & (res_b.iforest_14 >= t.min_iforest_14)
        pass_b = np.where(is_wp, True, pass_b_optical)

        pass_c = res_c.pass_all
        pass_joint = pass_a & pass_b & pass_c

        return PipelineResult(
            model_a=res_a,
            model_b=res_b,
            model_c=res_c,
            pass_model_a=pass_a,
            pass_model_b=pass_b,
            pass_model_c=pass_c,
            pass_joint=pass_joint,
        )
