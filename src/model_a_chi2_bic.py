"""Model A: Template-ratio chi2/BIC classifier (spacecraft materials vs 24 Bus-DeMeo classes).

Vectorized across batches of N spectra (shape [N, 16]) for fast sweeps on M4.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .templates import (
    CORE_IDX,
    FULL_IDX,
    GAIA_WAVELENGTHS_NM,
    UV_IDX,
    load_busdemeo_templates,
    load_spacecraft_templates,
)


@dataclass
class ModelAResult:
    best_sc_idx: np.ndarray          # (N,) int
    best_nat_idx: np.ndarray         # (N,) int
    chi2_sc_full: np.ndarray         # (N,) float
    chi2_nat_full: np.ndarray        # (N,) float
    delta_chi2_full: np.ndarray      # (N,) float = chi2_nat_full - chi2_sc_full
    delta_bic_full: np.ndarray       # (N,) float
    chi2_nu_sc_full: np.ndarray      # (N,) float
    chi2_sc_core: np.ndarray         # (N,) float (462..946 nm)
    chi2_nat_core: np.ndarray        # (N,) float (462..946 nm)
    delta_chi2_core: np.ndarray      # (N,) float
    chi2_nu_sc_core: np.ndarray      # (N,) float
    delta_chi2_tilted: np.ndarray    # (N,) float (vs phase-reddened Bus-DeMeo)
    max_single_band_frac: np.ndarray # (N,) float (fraction of delta_chi2_full from top band)
    n_valid_full: np.ndarray         # (N,) int
    n_valid_core: np.ndarray         # (N,) int


class TemplateChi2Classifier:
    """Model A: compares 12 lab spacecraft templates against 24 Bus-DeMeo asteroid classes."""

    def __init__(
        self,
        sigma_sys: float = 0.015,
        uv_nat_extra_sigma: tuple[float, float] = (0.06, 0.03),
        max_phase_tilt_per_um: float = 0.30,
    ):
        self.sigma_sys = float(sigma_sys)
        self.uv_nat_extra_sigma = uv_nat_extra_sigma
        self.max_phase_tilt_per_um = float(max_phase_tilt_per_um)

        self.nat_names, self.nat_templates, self.nat_stds = load_busdemeo_templates()
        base_names, base_fams, base_templates, self.benchmarks = load_spacecraft_templates()

        # Add 4 canonical 50/50 spacecraft-bus composites built strictly from the lab templates
        idx_map = {n: i for i, n in enumerate(base_names)}
        composites = [
            ("Composite_Kapton_Solar", "composite", [("VDA_Kapton_25um", 0.5), ("BRDF_SolarCell_NewCover", 0.5)]),
            ("Composite_Kapton_WhitePaint", "composite", [("VDA_Kapton_25um", 0.5), ("USGS_TiO2_WhitePaint", 0.5)]),
            ("Composite_WhitePaint_Al", "white_paint", [("USGS_TiO2_WhitePaint", 0.75), ("BRDF_Spacecraft_Aluminum", 0.25)]),
            ("Composite_Solar_Al", "composite", [("BRDF_SolarCell_Cover", 0.5), ("BRDF_Spacecraft_Aluminum", 0.5)]),
        ]
        comp_arrs = []
        comp_names = []
        comp_fams = []
        for cname, cfam, parts in composites:
            arr = np.zeros(16, dtype=float)
            for tname, w in parts:
                arr += w * base_templates[idx_map[tname]]
            arr /= arr[4]
            comp_arrs.append(arr)
            comp_names.append(cname)
            comp_fams.append(cfam)

        self.sc_names = base_names + comp_names
        self.sc_families = base_fams + comp_fams
        self.sc_templates = np.vstack([base_templates, np.array(comp_arrs)])

        # Precompute wavelength offset in microns from 550 nm for linear phase-reddening tilt
        self.dl_um = (GAIA_WAVELENGTHS_NM - 550.0) / 1000.0
        # Build discrete phase-reddened natural template bank (-max_tilt .. +max_tilt in 9 steps)
        tilts = np.linspace(-self.max_phase_tilt_per_um, self.max_phase_tilt_per_um, 9)
        tilted_list = []
        for t in self.nat_templates:
            for beta in tilts:
                mod = np.maximum(0.05, t * (1.0 + beta * self.dl_um))
                tilted_list.append(mod)
        self.nat_tilted_templates = np.array(tilted_list, dtype=float)

    def _fit_bank(
        self,
        refl: np.ndarray,      # (N, B)
        inv_var: np.ndarray,   # (N, B), 0 where invalid
        bank: np.ndarray,      # (K, B)
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Optimal scale-factor weighted least squares for all N spectra vs K templates.

        Returns:
            min_chi2: (N,)
            best_idx: (N,)
            best_resid2_weighted: (N, B) per-band chi2 contribution of best template
        """
        # Numerator: sum_b inv_var[n,b] * refl[n,b] * bank[k,b] -> (N, K)
        wr = np.ascontiguousarray(inv_var * refl)  # (N, B)
        bank_c = np.ascontiguousarray(bank)
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            num = np.einsum("nb,kb->nk", wr, bank_c)    # (N, K)
            den = np.einsum("nb,kb->nk", inv_var, bank_c ** 2)  # (N, K)
        alpha = np.where(den > 0, num / np.maximum(den, 1e-30), 1.0)
        alpha = np.clip(alpha, 0.2, 5.0)

        # chi2(n, k) = sum_b inv_var[n,b] * (refl[n,b] - alpha[n,k]*bank[k,b])^2
        # Expand: sum(w*r^2) - 2*alpha*num + alpha^2*den
        wr2 = np.sum(wr * refl, axis=1, keepdims=True)  # (N, 1)
        chi2 = wr2 - 2.0 * alpha * num + (alpha ** 2) * den
        chi2 = np.maximum(chi2, 0.0)

        best_idx = np.argmin(chi2, axis=1)
        min_chi2 = chi2[np.arange(len(refl)), best_idx]

        # Per-band weighted squared residual for best template
        best_alpha = alpha[np.arange(len(refl)), best_idx][:, None]
        best_t = bank[best_idx]  # (N, B)
        resid2_w = inv_var * ((refl - best_alpha * best_t) ** 2)
        return min_chi2, best_idx, resid2_w

    def score_batch(
        self,
        refl: np.ndarray,
        err: np.ndarray,
        valid_mask: np.ndarray,
    ) -> ModelAResult:
        """Score a batch of N spectra (shape [N, 16])."""
        refl = np.asarray(refl, dtype=float)
        err = np.asarray(err, dtype=float)
        valid_mask = np.asarray(valid_mask, dtype=bool)
        if refl.ndim == 1:
            refl = refl[None, :]
            err = err[None, :]
            valid_mask = valid_mask[None, :]

        N = refl.shape[0]
        clean_r = np.where(valid_mask & np.isfinite(refl), refl, 0.0)
        clean_e = np.where(valid_mask & np.isfinite(err) & (err > 0), err, 1e6)
        eff_mask = valid_mask & np.isfinite(refl) & np.isfinite(err) & (err > 0)

        # Measurement + systematic floor variance (same for spacecraft and natural)
        var_sc = clean_e ** 2 + self.sigma_sys ** 2
        # For natural Bus-DeMeo UV bands (374, 418 nm), include extrapolation floor
        var_nat = var_sc.copy()
        var_nat[:, UV_IDX[0]] += self.uv_nat_extra_sigma[0] ** 2
        var_nat[:, UV_IDX[1]] += self.uv_nat_extra_sigma[1] ** 2

        inv_var_sc = np.where(eff_mask, 1.0 / var_sc, 0.0)
        inv_var_nat = np.where(eff_mask, 1.0 / var_nat, 0.0)

        # Full 16-band fit
        chi2_sc_full, best_sc_idx, resid2_sc = self._fit_bank(clean_r, inv_var_sc, self.sc_templates)
        chi2_nat_full, best_nat_idx, resid2_nat = self._fit_bank(clean_r, inv_var_nat, self.nat_templates)
        delta_chi2_full = chi2_nat_full - chi2_sc_full

        # Per-band contribution to delta_chi2_full (catches single-band glitches!)
        band_delta = resid2_nat - resid2_sc  # (N, 16)
        max_band_delta = np.max(band_delta, axis=1)
        max_single_band_frac = np.where(
            delta_chi2_full > 1e-6,
            max_band_delta / np.maximum(delta_chi2_full, 1e-6),
            0.0,
        )

        # Core 12-band fit (462..946 nm, immune to UV & >950 nm RP scatter)
        r_core = clean_r[:, CORE_IDX]
        iv_core = inv_var_sc[:, CORE_IDX]
        chi2_sc_core, _, _ = self._fit_bank(r_core, iv_core, self.sc_templates[:, CORE_IDX])
        chi2_nat_core, _, _ = self._fit_bank(r_core, iv_core, self.nat_templates[:, CORE_IDX])
        delta_chi2_core = chi2_nat_core - chi2_sc_core

        # Phase-reddened / tilted natural template bank on full 16 bands
        chi2_nat_tilted, _, _ = self._fit_bank(clean_r, inv_var_nat, self.nat_tilted_templates)
        delta_chi2_tilted = chi2_nat_tilted - chi2_sc_full

        n_valid_full = np.sum(eff_mask, axis=1).astype(int)
        n_valid_core = np.sum(eff_mask[:, CORE_IDX], axis=1).astype(int)
        dof_full = np.maximum(n_valid_full - 1, 1)
        dof_core = np.maximum(n_valid_core - 1, 1)

        # Equal free parameters (1 scale factor) -> delta_BIC = delta_chi2
        delta_bic_full = delta_chi2_full.copy()

        return ModelAResult(
            best_sc_idx=best_sc_idx,
            best_nat_idx=best_nat_idx,
            chi2_sc_full=chi2_sc_full,
            chi2_nat_full=chi2_nat_full,
            delta_chi2_full=delta_chi2_full,
            delta_bic_full=delta_bic_full,
            chi2_nu_sc_full=chi2_sc_full / dof_full,
            chi2_sc_core=chi2_sc_core,
            chi2_nat_core=chi2_nat_core,
            delta_chi2_core=delta_chi2_core,
            chi2_nu_sc_core=chi2_sc_core / dof_core,
            delta_chi2_tilted=delta_chi2_tilted,
            max_single_band_frac=max_single_band_frac,
            n_valid_full=n_valid_full,
            n_valid_core=n_valid_core,
        )
